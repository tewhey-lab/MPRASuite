"""`mprasuite compare-methods`: MPRAmodel, mpralm and MPRAnalyze side by side."""

from __future__ import annotations

import itertools
import logging
from collections.abc import Mapping
from dataclasses import dataclass
from pathlib import Path

import click
import numpy as np
import pandas as pd

from .. import __version__, deseq, dumps_json, rcompat
from . import read_summary, read_table

log = logging.getLogger(__name__)
OWN = "MPRAmodel"
OTHERS = {"mpralm": "mpralm", "mpranalyze": "MPRAnalyze"}  # as in file names, and as written
SKEW_FDR = 0.1


@dataclass(frozen=True)
class Kind:
    """One of the two questions that are asked of every method."""

    name: str
    question: str
    estimate: str  # column of the tables of the other methods


ACTIVITY = Kind("activity", "active", "log2FoldChange")
SKEW = Kind("skew", "with skew", "Log2Skew")


def read_own(results: Path, library: str, cell: str, date: str, glm_suffix: str) -> dict[str, pd.DataFrame]:
    """Estimate, error and p-value of MPRAmodel, by ID, and error, p-value and FDR of the hold-out, which the old method does not have."""
    activity = read_table(results / f"{library}_{cell}_{date}.out").set_index("ID")
    activity = activity.loc[~activity.index.duplicated(keep="first")]
    tables = {"activity": pd.DataFrame({
        "estimate": activity["log2FoldChange"], "se": activity["lfcSE"], "pvalue": activity["pvalue"], "se_holdout": activity.get("lfcSE_holdout", np.nan),
        "pvalue_holdout": activity.get("pvalue_holdout", np.nan), "fdr_holdout": activity.get("padj_holdout", np.nan)})}  # fmt: skip
    skew = results / f"{library}_{cell}_{glm_suffix}_{date}.out"
    if skew.is_file():
        table = read_table(skew).set_index("ID")
        table = table.loc[~table.index.duplicated(keep="first")]
        tables["skew"] = pd.DataFrame({
            "estimate": table["Log2Skew"], "se": table["Skew_SE"], "pvalue": 10 ** -table["Skew_logP"], "se_holdout": table.get("Skew_SE_holdout", np.nan),
            "pvalue_holdout": 10 ** -table.get("Skew_logP_holdout", np.nan), "fdr_holdout": 10 ** -table.get("Skew_logFDR_holdout", np.nan)})  # fmt: skip
    return tables


def read_other(folder: Path, library: str, cell: str, method: str, kind: Kind) -> pd.DataFrame | None:
    path = folder / f"{library}_{cell}.{method}.{kind.name}.tsv"
    if not path.is_file():
        return None
    table = read_table(path).set_index("ID")
    table = table.loc[~table.index.duplicated(keep="first")]
    return pd.DataFrame({"estimate": table[kind.estimate], "se": table.get("se", np.nan), "pvalue": table["pvalue"]})


def _fdr(p: pd.Series, tests: pd.Series, correction: str = "BH") -> pd.Series:
    """Adjusted p-values over all tests that have a p-value. A test counts once, however many names it has."""
    p, first = p.reindex(tests.index).to_numpy(dtype=float), ~tests.duplicated().to_numpy()
    fdr, once = np.full(len(p), np.nan), first & np.isfinite(p)
    method = "bonferroni" if correction == "BF" else "BH"
    fdr[once] = deseq.p_adjust(p[once], method=method)
    return pd.Series(fdr, tests.index).groupby(tests).transform("max")


def _called(fdr: pd.Series, size: pd.Series, level: float, fold: float) -> pd.Series:
    """Tests that a method calls: its FDR reaches `level` and, where `fold` is given, its estimate that many doublings."""
    passed = fdr <= level
    return passed & (size.abs() >= fold) if fold > 0 else passed


def side_by_side(tables: Mapping[str, pd.DataFrame], tests: pd.Series, level: float, fold: float = 0.0) -> pd.DataFrame:
    """One line per ID, with estimate, FDR and verdict of each method.

    `tests` says which test an ID belongs to: several names can stand for the same oligos. A test counts once for the FDR,
    which is computed over all tests of the method in the same way for all. `fold`, for activity, is the smallest |log2 fold
    change| of a call, asked of every method alike, so that `called_by` means what the model's own `oligos_active` means."""
    joined = {}
    for method, table in tables.items():
        table = table.reindex(tests.index)
        joined |= {f"{method}_log2": table["estimate"], f"{method}_se": table["se"], f"{method}_p": table["pvalue"],
                   f"{method}_FDR": _fdr(table["pvalue"], tests)}  # fmt: skip
    out = pd.DataFrame(joined, index=tests.index)
    called = pd.DataFrame({method: _called(out[f"{method}_FDR"], out[f"{method}_log2"], level, fold) for method in tables})
    out["called_by"] = called.apply(lambda row: ",".join(m for m, yes in row.items() if yes) or "none", axis=1)
    return out


def agreement(table: pd.DataFrame, tests: pd.Series, level: float, fold: float = 0.0) -> dict:
    """How many each method calls, and how far each two of them agree. No numbers of calls for a method that gave no p-value at all."""
    table = table[~tests.duplicated()]
    methods = [c.removesuffix("_FDR") for c in table if c.endswith("_FDR")]
    called = {m: _called(table[f"{m}_FDR"], table[f"{m}_log2"], level, fold).to_numpy() for m in methods}
    tested = {m: int(table[f"{m}_FDR"].notna().sum()) for m in methods}
    pairs = []
    for a, b in itertools.combinations(methods, 2):
        x, y = table[f"{a}_log2"].to_numpy(), table[f"{b}_log2"].to_numpy()
        known = np.isfinite(x) & np.isfinite(y)
        x, y = x[known], y[known]
        in_a, in_b = called[a][known], called[b][known]
        both = in_a & in_b
        number = lambda mask, comparable=tested[a] > 0 and tested[b] > 0: int(mask.sum()) if comparable else None
        sx, sy = (float(np.std(x)), float(np.std(y))) if len(x) > 2 else (0.0, 0.0)
        r = float(np.corrcoef(x, y)[0, 1]) if sx > 0 and sy > 0 else np.nan
        pairs.append({
            "a": a, "b": b, "compared": int(known.sum()),
            "pearson_r": _rounded(r) if np.isfinite(r) else None,
            # of the line through the middle of both, not of b on a: neither of them is the truth
            "slope_b_to_a": _rounded(sy / sx) if sx > 0 and np.isfinite(sy / sx) else None,
            "called_by_both": number(both), "only_a": number(in_a & ~in_b), "only_b": number(in_b & ~in_a),
            "called_by_both_in_opposite_directions": number(both & (np.sign(x) != np.sign(y))),
        })  # fmt: skip
    return {"tested": tested, "called": {m: int(called[m].sum()) if tested[m] else None for m in methods}, "pairs": pairs}


def fdr_of_active(
    pvalues: Mapping[str, Mapping[str, pd.Series]],
    tests: Mapping[str, pd.Series],
    alleles: pd.DataFrame,
    level: float,
    correction: str = "BH",
    effects: Mapping[str, Mapping[str, pd.Series]] | None = None,
    fold: float = 0.0,
) -> pd.DataFrame:
    """The FDR of the skew among the variants with an active allele, by variant and method; NaN for the others. As the column Skew_logFDR_act of the model.

    Both by the p-values of the method itself: {method: {"activity": by oligo, "skew": by variant}}. An oligo is active up to an adjusted p-value of `level`
    under `correction` and, where `fold` is given, with an activity of at least that many doublings: `effects` holds those, laid out like `pvalues`. The same
    rule for every method, so that what differs between the columns is the test and not the gate; a method without an activity estimate keeps the p-value alone.
    `alleles` has the oligos `ref` and `alt` of each variant, with the names of `tests["activity"]`. Methods without p-values for one of the two are left out."""
    out, variants = {}, tests["skew"].index
    ref, alt = (alleles[allele].reindex(variants) for allele in ("ref", "alt"))
    for method, p in pvalues.items():
        if {"activity", "skew"} - p.keys() or not all(values.notna().any() for values in p.values()):
            continue
        passed = _fdr(p["activity"], tests["activity"], correction) <= level
        if fold > 0 and (size := (effects or {}).get(method, {}).get("activity")) is not None:
            passed &= size.reindex(passed.index).abs() >= fold
        active = passed.groupby(tests["activity"]).any()
        either = np.logical_or(*(active.reindex(allele, fill_value=False).to_numpy() for allele in (ref, alt)))
        out[method] = _fdr(p["skew"].reindex(variants).where(either), tests["skew"])
    return pd.DataFrame(out, index=variants)


def emvars(fdr: pd.DataFrame, holdout: pd.Series) -> dict[str, dict]:
    """{method: {"called": number of emVars, "supported": how many of these the barcodes support}}

    An emVar is a variant with a significant skew of which at least one allele is active: `fdr` is that of `fdr_of_active`. Every name of a variant counts.
    `holdout` is the FDR of the skew by the hold-out p-values; if it is nowhere known, nothing is known about the support."""
    supported, known = (holdout.reindex(fdr.index) <= SKEW_FDR).to_numpy(), holdout.notna().any()
    called = {method: (fdr[method] <= SKEW_FDR).to_numpy() for method in fdr}
    return {method: {"called": int(yes.sum()), "supported": int((yes & supported).sum()) if known else None} for method, yes in called.items()}


def missing_results(tested: Mapping[str, int], kind: str, cell: str) -> list[str]:
    """A message for each other method that has no p-value for more than a tenth of the tests of the model."""
    messages, most = [], tested.get(OWN) or max(tested.values())
    for method, number in tested.items():
        if method == OWN or number >= 0.9 * most:
            continue
        reason = {
            ("MPRAnalyze", "activity"): "it needs three negative controls or more, see --neg_ctrl",
            ("MPRAnalyze", "skew"): "an allele has too few groups of barcodes, see --mpranalyze_pools and --mpranalyze_replicates in docs/USAGE.md",
        }.get((method, kind), "it needs 10 plasmid reads in every replicate")
        messages.append(f"{cell}: {method} has a p-value for {number:,} of {most:,} {'oligos' if kind == 'activity' else 'variants'}; {reason}")
    return messages


def _rounded(value: float) -> float:
    return round(float(value), 4)


# --- figure ----------------------------------------------------------------------------------------


def plot(tables: Mapping[tuple[str, str], pd.DataFrame], level: Mapping[str, float], found: Mapping[str, dict] | None = None,
         fold: Mapping[str, float] | None = None):  # fmt: skip
    """The number of emVars of each method, and MPRAmodel against each other method: one row per cell type, one column per question and method.

    `fold` must be the one `side_by_side` and `agreement` were given, or the colours and the counts in the legend
    disagree with the tables and the JSON of the same run."""
    from matplotlib.lines import Line2D

    from ..model.plots import BLUE, GREY, INK, MUTED, ORANGE, _figure, _labels  # matplotlib is slow to import

    panels = {}
    for (cell, kind), table in tables.items():
        for method in OTHERS.values():
            both = [f"{OWN}_log2", f"{method}_log2"]
            # a method can lack results, and with --glm false the model has no skew
            if set(both) <= set(table) and len(rows := table.dropna(subset=both)):
                panels[cell, kind, method] = rows
    colors = np.array([GREY, BLUE, ORANGE, "#00b894"])
    cells = list(dict.fromkeys(cell for cell, _ in tables))
    columns = [(kind, method) for kind in (ACTIVITY, SKEW) for method in OTHERS.values() if any((cell, kind.name, method) in panels for cell in cells)]
    counted = int(bool(found) and any(found.values()))
    number = counted + max(1, len(columns))
    figure, axes = _figure(3.3 * number + 0.4, 3.2 * len(cells) + 0.5, len(cells), number)
    if counted:
        for ax, cell in zip(axes[:, 0], cells):
            _emvar_bars(ax, cell, found.get(cell, {}))
        axes = axes[:, 1:]
    if not columns:
        axes[0, 0].set_title("No result of another method to compare with", loc="left", fontsize=9, color=INK)
        for ax in axes.flat[1:]:
            ax.set_visible(False)
    for row, cell in zip(axes, cells):
        for ax, (kind, method) in zip(row, columns):
            table = panels.get((cell, kind.name, method))
            if table is None:
                ax.set_visible(False)
                continue
            x, y = table[f"{OWN}_log2"].to_numpy(dtype=float), table[f"{method}_log2"].to_numpy(dtype=float)
            finite = np.isfinite(x) & np.isfinite(y)
            if not finite.any():
                ax.set_visible(False)
                continue
            x, y = x[finite], y[finite]
            smallest = (fold or {}).get(kind.name, 0.0)
            own, other = (_called(table[f"{m}_FDR"], table[f"{m}_log2"], level[kind.name], smallest).to_numpy()[finite]
                          for m in (OWN, method))  # fmt: skip
            limits = np.quantile(np.concatenate([x, y]), [0.0005, 0.9995]) + (-0.3, 0.3)
            verdict = np.select([own & other, own, other], [1, 2, 3], 0)
            # those that nobody calls first, the others in random order, so that no color hides another
            order = np.lexsort((np.random.default_rng(0).random(len(x)), verdict > 0))
            ax.scatter(x[order], y[order], s=np.where(verdict > 0, 5, 2)[order], c=colors[verdict[order]], alpha=0.5, linewidths=0, rasterized=True)
            handles = [Line2D([], [], linestyle="", marker="o", markersize=4, color=color, label=f"{label} {(verdict == i).sum():,}")
                       for i, (label, color) in enumerate(zip(("neither", "both", f"only {OWN}", f"only {method}"), colors))]  # fmt: skip
            ax.axline((0, 0), slope=1, color=MUTED, linewidth=1, dashes=(6, 4))
            ax.set(xlim=limits, ylim=limits)
            r = float(np.corrcoef(x, y)[0, 1]) if len(x) > 2 and np.std(x) > 0 and np.std(y) > 0 else np.nan
            unit = "activity (log2FC)" if kind is ACTIVITY else "allelic skew (log2)"
            r_text = f"r = {r:.3f}" if np.isfinite(r) else "r = N/A"
            ax.set_title(f"{cell}, {kind.name}: {r_text}", loc="left", fontsize=9, weight="bold", color=INK)
            _labels(ax, f"{OWN} {unit}", f"{method} {unit}")
            if table[f"{method}_FDR"].isna().all():
                ax.set_title(f"{cell}, {kind.name}: {r_text} (no p-values from {method})", loc="left", fontsize=9, weight="bold", color=INK)
                continue
            floor = f" and |log2FC| ≥ {smallest:g}" if kind is ACTIVITY and smallest > 0 else ""
            legend_title = (
                f"Active, FDR ≤ {level[kind.name]:.0%}{floor}" if kind is ACTIVITY
                else f"All-variant skew, FDR ≤ {level[kind.name]:.0%}"
            )
            ax.legend(handles=handles, loc="upper left", fontsize=7, frameon=False, labelcolor=INK, handletextpad=0.1, borderaxespad=0.1,
                      title=legend_title, title_fontsize=7, alignment="left")  # fmt: skip
    return figure


def _emvar_bars(ax, cell: str, counts: Mapping[str, dict]) -> None:
    """How many emVars each method calls, and how many of these the barcodes support."""
    from ..model.plots import GREY, INK, MUTED

    if not counts:
        ax.set_visible(False)
        return
    ax.set_title(f"{cell}: emVars", loc="left", fontsize=9, weight="bold", color=INK)
    known = any(n["supported"] is not None for n in counts.values())
    for place, n in enumerate(counts.values()):
        ax.barh(place, n["called"], height=0.45, color="#d0d0d0" if known else GREY, label=None if place else "Replicate-only")
        if known:
            ax.barh(place, n["supported"], height=0.45, color=MUTED, label=None if place else "Barcode-supported")
        ax.annotate(f"{n['called']:,}" + (f" ({n['supported']:,})" if known else ""), (n["called"], place), xytext=(3, 0), textcoords="offset points",
                    va="center", fontsize=7, color=INK)  # fmt: skip
    ax.set_yticks(range(len(counts)), counts, fontsize=8, color=INK)
    ax.set(ylim=(len(counts) - 0.1, -0.5), xlim=(0, 1.5 * max(1, *(n["called"] for n in counts.values()))))
    ax.grid(axis="x", color="#e7e7e7", linewidth=0.6)
    ax.grid(axis="y", visible=False)
    ax.spines[["top", "right"]].set_visible(False)
    ax.tick_params(axis="y", length=0)
    ax.tick_params(axis="x", length=3, colors=MUTED, labelsize=7.5)
    ax.set_xlabel("emVars (FDR ≤ 10%, ≥1 active allele)", fontsize=8, color=MUTED)
    if known:
        handles, labels = ax.get_legend_handles_labels()
        ax.legend(handles[::-1], labels[::-1], loc="lower right", ncols=1, fontsize=7, frameon=False, labelcolor=INK, handlelength=1, borderaxespad=0.2)


@click.command("compare-methods")
@click.option("--model-summary", required=True, type=click.Path(exists=True, dir_okay=False), help="{id}.model.json of the model step.")
@click.option("--model-results", required=True, type=click.Path(exists=True, file_okay=False, path_type=Path),
              help="results/ of the model step.")
@click.option("--others", required=True, type=click.Path(exists=True, file_okay=False, path_type=Path),
              help="Folder with the tables of mpralm.R and mpranalyze.R.")
@click.option("--oligos", required=True, type=click.Path(exists=True, dir_okay=False), help="{id}.oligos.tsv.gz of `mprasuite export`.")
@click.option("--variants", required=True, type=click.Path(exists=True, dir_okay=False), help="{id}.variants.tsv.gz of `mprasuite export`.")
@click.option("--outdir", default=".", type=click.Path(file_okay=False, path_type=Path))
@click.option("--plots/--no-plots", default=True, show_default=True)
def compare_methods(model_summary, model_results, others, oligos, variants, outdir, plots):
    """Put the results of MPRAmodel, mpralm and MPRAnalyze side by side."""
    logging.basicConfig(level=logging.INFO, format="%(message)s")
    try:
        model = read_summary(model_summary)
        level = {"activity": model["options"]["cutoff"], "skew": SKEW_FDR}
        # the floor on the effect applies to activity only; a skew is called on its FDR alone, as before
        fold = {"activity": float(model["options"].get("activity_fold", 0.0)), "skew": 0.0}
        tests = rows_of_the_model(model, model_results, {
            "activity": read_table(oligos, dtype=str).set_index("ID")["oligo"],
            "skew": read_table(variants, dtype=str).set_index("ID")["variant"],
        })  # fmt: skip
        joined = join(model, model_results, others, tests, level, fold)
        alleles = read_table(variants, dtype=str).set_index("ID")
        found = {cell: with_active_allele(model, model_results, joined, cell, tests, alleles, level["activity"]) for cell in model["cell_types"]}
    except (ValueError, OSError) as exc:
        raise click.ClickException(str(exc)) from exc
    library = model["id"]
    outdir.mkdir(parents=True, exist_ok=True)
    cells = {cell: {} for cell, _ in joined}
    for (cell, kind), table in joined.items():
        rcompat.write_table(outdir / f"{library}_{cell}_{kind}_methods.tsv", table.reset_index())
        cells[cell][kind] = agreement(table, tests[kind], level[kind], fold[kind])
    known = {method for kinds in cells.values() for result in kinds.values() for method in result["tested"]}
    warnings = [text for cell, kinds in cells.items() for kind, result in kinds.items() for text in missing_results(result["tested"], kind, cell)]
    for text in warnings:
        log.warning(text)
    summary = {
        "id": library, "preset": model["preset"], "methods": [m for m in (OWN, *OTHERS.values()) if m in known],
        "fdr": level, "cell_types": cells, "emvars": found, "warnings": warnings, "versions": {"mprasuite": __version__},
    }  # fmt: skip
    with rcompat.complete_file(outdir / f"{library}.methods.json") as partial:
        partial.write_text(dumps_json(summary))
    if plots:
        figure = plot({(cell, kind): table[~tests[kind].duplicated()] for (cell, kind), table in joined.items()}, level, found, fold)
        for suffix in ("png", "pdf"):
            figure.savefig(outdir / f"{library}.methods.{suffix}", facecolor="white")


def glm_suffix(model: Mapping) -> str:
    return model["options"]["glm_suffix"] + ("_paired" if model["options"]["paired"] else "")


def rows_of_the_model(model: Mapping, results: Path, tests: Mapping[str, pd.Series]) -> dict[str, pd.Series]:
    """`tests` with the rows of the tables of the model, in their order. Oligos and variants without counts are among them, each as a test of its own."""
    own = read_own(results, model["id"], next(iter(model["cell_types"])), model["date"], glm_suffix(model))
    out = {}
    for kind, known in tests.items():
        IDs = own[kind].index.drop_duplicates() if kind in own else known.index
        others = IDs.difference(known.index)
        out[kind] = pd.concat([known, pd.Series([f"{ID} without counts" for ID in others], others, dtype=object)]).reindex(IDs)
    return out


def with_active_allele(model: Mapping, results: Path, joined: Mapping, cell: str, tests: Mapping, alleles: pd.DataFrame, level: float) -> dict[str, dict]:
    """Adds the FDR among the variants with an active allele to the table of the skew in one cell type, for every method, and p-value and FDR of the hold-out
    of the model. Returns the numbers of emVars. Nothing if the model has no skew."""
    own = read_own(results, model["id"], cell, model["date"], glm_suffix(model))
    if "skew" not in own or (cell, "skew") not in joined:
        return {}
    pvalues = {OWN: {kind: table["pvalue"] for kind, table in own.items()}}
    effects = {OWN: {kind: table["estimate"] for kind, table in own.items()}}
    for method in OTHERS.values():
        pvalues[method] = {kind: joined[cell, kind][f"{method}_p"] for kind in ("activity", "skew") if f"{method}_p" in joined.get((cell, kind), ())}
        effects[method] = {kind: joined[cell, kind][f"{method}_log2"] for kind in ("activity", "skew") if f"{method}_log2" in joined.get((cell, kind), ())}
    fdr = fdr_of_active(pvalues, tests, alleles, level, correction=model["options"].get("correction", "BH"),
                        effects=effects, fold=float(model["options"].get("activity_fold", 0.0)))  # fmt: skip
    table = joined[cell, "skew"]
    for column in [c for c in table if c.endswith("_FDR")]:
        table.insert(table.columns.get_loc(column) + 1, f"{column}_act", fdr.get(column.removesuffix("_FDR"), np.nan))
    holdout = own["skew"].reindex(table.index)
    if holdout["fdr_holdout"].notna().any():
        table[f"{OWN}_p_holdout"], table[f"{OWN}_FDR_holdout"] = holdout["pvalue_holdout"], holdout["fdr_holdout"]
    return emvars(fdr, own["skew"]["fdr_holdout"])


def join(model: Mapping, results: Path, others: Path, tests: Mapping, level: Mapping, fold: Mapping) -> dict[tuple[str, str], pd.DataFrame]:
    """The table of `side_by_side` for every cell type and question that another method has answered."""
    joined = {}
    for cell in model["cell_types"]:
        own = read_own(results, model["id"], cell, model["date"], glm_suffix(model))
        for kind in (ACTIVITY, SKEW):
            tables = {OWN: own.get(kind.name)}
            tables |= {name: read_other(others, model["id"], cell, method, kind) for method, name in OTHERS.items()}
            tables = {name: table for name, table in tables.items() if table is not None}
            if tables.keys() - {OWN}:
                joined[cell, kind.name] = side_by_side(tables, tests[kind.name], level[kind.name], fold[kind.name])
    if not joined:
        raise ValueError(f"no tables of mpralm or MPRAnalyze for {model['id']} in {others}")
    return joined
