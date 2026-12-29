"""`mprasuite qc-match`: one figure and one JSON file that show how good a barcode-oligo dictionary is.

Everything is computed from the small files `mprasuite match` writes next to the dictionary.
"""

from __future__ import annotations

import csv
import json
from pathlib import Path

import click
import numpy as np
import pandas as pd
from matplotlib import rc_context
from matplotlib.figure import Figure
from matplotlib.ticker import NullLocator

from .. import rcompat
from ..checks import BARCODES_OF_BOTH_ALLELES, FEW_EXACT, WELL_READ_BARCODES
from .cli import STEM

# An oligo is well covered with more barcodes than this
BARCODES_PER_OLIGO = 10
# An even library has most oligos within this factor of the mean number of reads
EVENNESS = 5

BLUE, ORANGE, GREEN, GREY = "#0072B2", "#E69F00", "#009E73", "#C4C4C4"
LIGHT_BLUE = "#8FBFDD"
INK, MUTED = "#191919", "#666666"
OUTCOMES = {"assigned": ("Assigned (1 oligo)", BLUE), "conflicting": ("Ambiguous (>1 oligo)", ORANGE),
            "unassigned": ("Unassigned", GREY)}


@click.command("qc-match")
@click.option("--match-dir", required=True, type=click.Path(exists=True, file_okay=False, path_type=Path),
              help="Output directory of `mprasuite match`")
@click.option("--id", "library", required=True, help="The --id given to `mprasuite match`")
@click.option("--preseq", type=click.Path(exists=True, dir_okay=False, path_type=Path),
              help="Curve written by `preseq lc_extrap`, drawn into the figure")
@click.option("--attributes", type=click.Path(exists=True, dir_okay=False, path_type=Path),
              help="Table of oligo attributes, as for `mprasuite model`: compares the numbers of barcodes of the two alleles")
@click.option("--outdir", required=True, type=click.Path(file_okay=False, path_type=Path))
def qc_match(match_dir, library, preseq, attributes, outdir):
    """Draw read and barcode accounting, coverage per oligo and complexity; write the numbers as JSON, and a list of odd oligos."""
    path = match_dir / f"{library}.match.json"
    try:
        summary = json.loads(path.read_text())
        totals = summary["dictionary"]
        path = match_dir / f"{STEM.format(id=library)}.plothist"
        oligos = _table(path, ["oligo", "barcodes", "reads"])
        if len(oligos) != totals["oligos_covered"]:
            raise ValueError(f"{len(oligos)} oligos instead of the {totals['oligos_covered']} in {library}.match.json")
        path = match_dir / f"{STEM.format(id=library)}.hist"
        depth = _table(path, ["reads", "barcodes"])
        if (n := depth["barcodes"].sum()) != totals["barcodes"]:
            raise ValueError(f"{n} barcodes instead of the {totals['barcodes']} in {library}.match.json")
        path = match_dir / f"{library}.match_oligos.tsv.gz"
        table = None
        if path.is_file():  # results of older versions have none
            table = pd.read_csv(path, sep="\t", keep_default_na=False, quoting=csv.QUOTE_NONE, dtype={"oligo": str, "other_sequence": str})
            if len(table) != summary["reference_oligos"]:
                raise ValueError(f"{len(table)} oligos instead of the {summary['reference_oligos']} in {library}.match.json")
        path = preseq
        curve = pd.read_csv(preseq, sep="\t") if preseq else None
        if curve is not None and len(curve):
            needed = {"TOTAL_READS", "EXPECTED_DISTINCT", "LOWER_0.95CI", "UPPER_0.95CI"}
            if missing_cols := sorted(needed - set(curve.columns)):
                raise ValueError(f"preseq table is missing column(s): {', '.join(missing_cols)}")
    except (OSError, EOFError, KeyError, ValueError) as e:
        raise click.ClickException(f"{path}: {e}") from None
    missing = summary["reference_oligos"] - len(oligos)
    barcodes = np.concatenate([oligos["barcodes"].to_numpy(np.int64), np.zeros(missing, np.int64)])
    reads = np.concatenate([oligos["reads"].to_numpy(np.int64), np.zeros(missing, np.int64)])

    report = metrics(library, summary, barcodes, reads, depth)
    outdir.mkdir(parents=True, exist_ok=True)
    if table is not None:
        pairs = problem = None
        if attributes:
            # The model decides whether it can use this table. The quality control must not stop a run because of it, whatever is wrong
            try:
                pairs = allele_pairs(table["oligo"], attributes, library)
            except Exception as e:  # noqa: BLE001
                problem = str(e) or type(e).__name__
            else:
                if not len(pairs):
                    pairs, problem = None, f"{attributes.name} has no variant with a reference and an alternative allele in this library"
            if problem:
                click.echo(f"{library}: the alleles are not compared: {problem}", err=True)
        report["odd_oligos"], odd = odd_oligos(table, pairs, summary["options"]["tag"] == "cs")
        report["odd_oligos"]["alleles_not_compared"] = problem
        with rcompat.complete_file(outdir / f"{library}.odd_oligos.tsv") as partial:
            odd.to_csv(partial, sep="\t", index=False)
    with rc_context({"font.size": 8, "font.sans-serif": ["Arial", "Helvetica", "DejaVu Sans"], "pdf.fonttype": 42}):
        figure = draw(library, summary, report, barcodes, reads, depth, curve)
        for suffix in ("pdf", "png"):
            figure.savefig(outdir / f"{library}.match_qc.{suffix}", dpi=150)
    with rcompat.complete_file(outdir / f"{library}.match_qc.json") as partial:
        partial.write_text(json.dumps(report, indent=2, allow_nan=False) + "\n")


def _table(path: Path, names: list[str]) -> pd.DataFrame:
    table = pd.read_csv(path, sep="\t", names=names, keep_default_na=False, quoting=csv.QUOTE_NONE)
    return table.astype({name: np.int64 for name in names if name != "oligo"})


def allele_pairs(oligos: pd.Series, attributes: Path, library: str) -> np.ndarray:
    """Rows of the two oligos of each variant in a list of all oligos of the reference: reference and alternative allele."""
    from ..model.inputs import member_ids, read_attributes
    from ..model.skew import pair_alleles

    row = {name: i for i, oligo in enumerate(oligos) for name in member_ids(oligo)}
    table = read_attributes(attributes, "", "", library, legacy=False, errors=False)
    pairs = pair_alleles(table, table["ID"].map(row).fillna(-1).to_numpy(dtype=int))
    tested, _ = pairs.distinct(np.flatnonzero(pairs.complete & (pairs.ref != pairs.alt)))
    return np.column_stack([pairs.ref[tested], pairs.alt[tested]])


def odd_oligos(table: pd.DataFrame, pairs: np.ndarray | None, sequences: bool = True) -> tuple[dict, pd.DataFrame]:
    """Oligos without a barcode, those of which hardly any barcode shows exactly the sequence, and alleles with far fewer barcodes than the other
    one: numbers and a list. `sequences`: the table knows the commonest other sequence, for which it needs cs strings."""
    well_read = table["barcodes_5_reads"]
    judged = well_read >= WELL_READ_BARCODES
    without = table["barcodes"] == 0
    inexact = judged & (table["exact"] < FEW_EXACT * well_read)
    one_other = inexact & (table["other_barcodes"] > 0.5 * well_read) & (table["other_barcodes"] > 2)
    numbers = {"judged": int(judged.sum()), "too_few_barcodes": int((~judged).sum()), "without_barcode": int(without.sum()), "inexact": int(inexact.sum()),
               "one_other_sequence": int(one_other.sum()) if sequences else None, "uneven": None}  # fmt: skip
    columns = ["barcodes", "barcodes_2_reads", "barcodes_5_reads", "exact", "other_sequence", "other_barcodes"]
    reasons = np.select([one_other, inexact, without], ["most barcodes show one other sequence", "hardly any barcode shows the sequence", "no barcode"], "")
    found = table[["oligo"]].assign(why=reasons).join(table[columns])
    uneven = np.zeros((0, 2), dtype=int)
    if pairs is not None:
        barcodes = table["barcodes_2_reads"].to_numpy()[pairs]
        more, fewer = barcodes.max(axis=1), barcodes.min(axis=1)
        enough = more + fewer >= BARCODES_OF_BOTH_ALLELES  # one of them alone would favour uneven pairs
        chosen = enough & (more > 2 * fewer)
        numbers["uneven"] = {"variants": len(pairs), "judged": int(enough.sum()), "uneven": int(chosen.sum())}
        weak = barcodes[chosen].argmin(axis=1)
        every = np.arange(len(weak))
        uneven = np.column_stack([pairs[chosen][every, weak], pairs[chosen][every, 1 - weak]])
    alleles = found.iloc[uneven[:, 0]].assign(why="fewer than half the barcodes of the other allele", other_allele=table["oligo"].to_numpy()[uneven[:, 1]],
                                              other_allele_barcodes_2_reads=table["barcodes_2_reads"].to_numpy()[uneven[:, 1]])  # fmt: skip
    order = ["most barcodes show one other sequence", "hardly any barcode shows the sequence", "no barcode"]
    lists = [found[reasons == why].sort_values("oligo") for why in order] + [alleles]
    whole = pd.concat(lists, ignore_index=True).reindex(columns=["oligo", "why", *columns, "other_allele", "other_allele_barcodes_2_reads"])
    whole = whole.astype({"other_barcodes": "Int64", "other_allele_barcodes_2_reads": "Int64"})
    whole.loc[whole["other_barcodes"] == 0, "other_barcodes"] = pd.NA
    return numbers, whole


def metrics(library: str, summary: dict, barcodes: np.ndarray, reads: np.ndarray, depth: pd.DataFrame) -> dict:
    counts, totals = summary["reads"], summary["dictionary"]
    n_reads = int((depth["reads"] * depth["barcodes"]).sum())
    once = int(depth.loc[depth["reads"] == 1, "barcodes"].sum())
    mean = reads.mean() if len(reads) else 0
    even = (reads >= mean / EVENNESS) & (reads <= mean * EVENNESS) if mean else np.zeros(len(reads), bool)

    def share(part, whole):
        return round(part / whole, 4) if whole else 0.0

    return {
        "id": library,
        "oligos": len(barcodes),
        "oligos_without_barcode": int((barcodes == 0).sum()),
        "thresholds": {"barcodes_per_oligo": BARCODES_PER_OLIGO, "evenness_factor": EVENNESS},
        "merged_fraction": share(counts["merged"], counts["pairs"]),
        "extracted_fraction": share(counts["extracted"], counts["merged"]),
        "cut_by_position_fraction": share(counts["cut_by_position"], counts["merged"]),
        "matched_fraction": share(counts["within_error"], counts["extracted"]),
        "assigned_barcode_fraction": share(totals["barcodes_assigned"], totals["barcodes"]),
        "assigned_read_fraction": share(totals["reads_assigned"], n_reads),
        "barcodes_per_oligo": {
            "median": float(np.median(barcodes)) if len(barcodes) else 0.0,
            "mean": round(float(barcodes.mean()), 2) if len(barcodes) else 0.0,
            "fraction_above_threshold": share(int((barcodes > BARCODES_PER_OLIGO).sum()), len(barcodes)),
        },
        "reads_per_oligo": {"mean": round(float(mean), 2), "fraction_even": share(int(even.sum()), len(reads))},
        # Good's estimate: the chance that one more read shows a barcode not seen before
        "chance_of_new_barcode": share(once, n_reads),
        # Chao's lower bound for all barcodes in the library
        "estimated_barcodes_at_least": _chao1(depth),
        "warnings": summary.get("warnings", []),
    }


def _chao1(depth: pd.DataFrame) -> int:
    n = {k: int(depth.loc[depth["reads"] == k, "barcodes"].sum()) for k in (1, 2)}
    return int(depth["barcodes"].sum() + n[1] * (n[1] - 1) / (2 * (n[2] + 1)))


def rarefaction(depth: pd.DataFrame, fractions: np.ndarray) -> np.ndarray:
    """Expected number of distinct barcodes if only a fraction of the reads had been sequenced."""
    reads, barcodes = depth["reads"].to_numpy(float), depth["barcodes"].to_numpy(float)
    return np.array([(barcodes * -np.expm1(reads * np.log1p(-min(f, 1 - 1e-15)))).sum() for f in fractions])


# --- figure ---------------------------------------------------------------------------------------


def draw(library, summary, report, barcodes, reads, depth, curve) -> Figure:
    figure = Figure(figsize=(12.2, 7.2))
    axes = figure.subplots(2, 3)
    figure.subplots_adjust(left=0.14, right=0.98, top=0.82, bottom=0.085, hspace=0.68, wspace=0.48)
    for axis in axes.flat:
        axis.spines[["top", "right"]].set_visible(False)
        axis.spines[["left", "bottom"]].set_color("#BBBBBB")
        axis.tick_params(length=3, colors=MUTED)
    _reads(axes[0, 0], summary["reads"], summary["options"]["max_error"])
    _outcomes(axes[0, 1], summary["dictionary"])
    _errors(axes[0, 2], summary["dictionary"], summary["options"]["max_error"])
    _barcodes(axes[1, 0], barcodes, report)
    _coverage(axes[1, 1], reads, report)
    _complexity(axes[1, 2], depth, report, curve)
    covered = report["oligos"] - report["oligos_without_barcode"]
    title = f"{library}: {summary['dictionary']['barcodes_assigned']:,} assigned barcodes across {covered:,} of {report['oligos']:,} oligos"
    figure.text(0.02, 0.97, title, size=12, weight="bold", color=INK, va="top")
    return figure


def _heading(axis, title, *notes):
    axis.annotate(title, (0, 1), (0, 32), "axes fraction", "offset points", color=INK, weight="bold", size=9)
    axis.annotate("\n".join(n for n in notes if n), (0, 1), (0, 29), "axes fraction", "offset points", color=MUTED, size=7.5, va="top")


def _reads(axis, counts, max_error):
    """What remains of the read pairs after each step."""
    steps = [
        ("Read pairs", "pairs"),
        ("Merged pairs", "merged"),
        ("Linker extracted", "extracted"),
        (f"Aligned (≤ {max_error * 100:g}% err)", "within_error"),
    ]
    values = [counts[key] for _, key in steps]
    top = max(values[0], 1)
    axis.barh(range(len(steps)), values, color=BLUE, height=0.62)
    any_outside = False
    for y, n in enumerate(values):
        share = f" ({n / values[0]:.1%})" if values[0] else ""
        text = f"{compact(n)}{share}"
        if n / top >= 0.42:
            axis.annotate(text, (0, y), (4, 0), "data", "offset points", color="white", size=7.5, va="center")
        else:
            any_outside = True
            axis.annotate(text, (n, y), (4, 0), "data", "offset points", color=INK, size=7.5, va="center")
    axis.set_yticks(range(len(steps)), [name for name, _ in steps], color=INK)
    axis.tick_params(axis="y", length=0)
    axis.set(ylim=(len(steps) - 0.5, -0.5), xlim=(0, top * (1.35 if any_outside else 1.02)), xticks=[])
    axis.spines["bottom"].set_visible(False)
    cut = counts["cut_by_position"]
    _heading(axis, "Read retention", "Remaining after each step", f"{compact(cut)} without linker cut by position" if cut else "")


def _outcomes(axis, totals):
    shares = {}
    for y, unit in enumerate(("barcodes", "reads")):
        values = [totals[f"{unit}_{o}"] for o in OUTCOMES]
        left, whole = 0.0, sum(values) or 1
        shares[unit] = [n / whole for n in values]
        for n, (_label, color) in zip(values, OUTCOMES.values()):
            frac = n / whole
            axis.barh(y, frac, left=left, color=color, height=0.5, edgecolor="white", linewidth=0.8)
            if frac > 0.14:
                axis.text(left + frac / 2, y, f"{frac:.1%}", ha="center", va="center", size=7.5,
                          color="white" if color != GREY else INK)
            left += frac
    from matplotlib.patches import Patch

    handles = [
        Patch(color=color, label=f"{label}: {bc:.1%} bc, {rd:.1%} reads")
        for (label, color), bc, rd in zip(OUTCOMES.values(), shares["barcodes"], shares["reads"])
    ]
    axis.set_yticks([0, 1], ["Unique barcodes", "Reads"], color=INK)
    axis.tick_params(axis="y", length=0)
    axis.set(ylim=(2.75, -0.5), xlim=(0, 1), xticks=[])
    axis.spines[["left", "bottom"]].set_visible(False)
    axis.legend(handles=handles, loc="lower left", bbox_to_anchor=(0, -0.02), ncols=1, frameon=False, fontsize=7,
                labelcolor=INK, handlelength=0.9, handleheight=0.8, labelspacing=0.35, borderpad=0)
    _heading(axis, "Barcode assignment", "Share of unique barcodes and reads")


def _errors(axis, totals, limit):
    by_error = {int(k): n for k, n in totals["assigned_by_error"].items()}
    whole = sum(by_error.values()) or 1
    top = round(limit * 1000)
    edges = np.arange(0, top + 6, 5)  # an error of one base in 200 is 5 thousandths
    values = np.zeros(len(edges))
    for error, n in by_error.items():
        values[min(int(np.ceil(error / 5)), len(edges) - 1)] += n / whole
    axis.bar(edges / 10, values, width=0.42, color=BLUE)
    cutoff_pct = limit * 100
    if cutoff_pct > 0:
        axis.axvline(cutoff_pct, color=MUTED, linewidth=0.9, dashes=(4, 3))
    axis.set_xlim(-0.35, max(cutoff_pct, 0.5) + 0.45)
    axis.yaxis.set_major_formatter(lambda v, _: f"{v:.0%}")
    axis.set_xlabel("Alignment error (% of oligo length)", color=MUTED)
    axis.set_ylabel("% of assigned barcodes", color=MUTED)
    _heading(axis, "Alignment errors", f"{values[0]:.1%} exact match (0% error); dashed: {cutoff_pct:g}% cutoff")


def _barcodes(axis, barcodes, report):
    clipped_max = _log_histogram(axis, barcodes, BLUE)
    summary = report["barcodes_per_oligo"]
    axis.axvline(np.log10(BARCODES_PER_OLIGO + 1), color=INK, linewidth=0.9, dashes=(5, 3))
    axis.set_xlabel("Barcodes per oligo", color=MUTED)
    axis.set_ylabel("Oligo density", color=MUTED)
    extra = f"; max {compact(clipped_max)}" if clipped_max is not None else ""
    _heading(axis, "Oligo coverage",
             f"Median {summary['median']:,.0f} barcodes/oligo; {report['oligos_without_barcode']:,} missing{extra}",
             f"{summary['fraction_above_threshold']:.1%} > {BARCODES_PER_OLIGO} barcodes (dashed)")


def _log_histogram(axis, values, color) -> int | None:
    """Share of oligos by value, on a logarithmic axis that starts at 0. Clips x display at p99.9 if an outlier dominates."""
    raw_max = int(values.max()) if len(values) else 1
    p999 = int(np.ceil(np.quantile(values, 0.999))) if len(values) >= 20 else raw_max
    clipped_max = raw_max if raw_max > max(2 * p999, 20) else None
    top = max(p999 if clipped_max is not None else raw_max, 1)
    edges = [0]
    while edges[-1] <= top:  # whole numbers, then steps of 12%
        edges.append(max(edges[-1] + 1, int(edges[-1] * 1.12)))
    position = np.log10(np.array(edges) + 0.5)
    shown = values[values <= top] if clipped_max is not None else values
    density = np.histogram(shown, bins=edges)[0] / np.diff(position)
    axis.fill_between(position, np.append(density, 0), step="post", color=color, linewidth=0)
    powers = [10**k for k in range(10) if 10**k <= top and (k > 0 or top <= 20)]
    ticks = [0, *powers]
    axis.set_xticks([np.log10(t + 1) for t in ticks], [compact(t) for t in ticks])
    axis.set(yticks=[], ylim=(0, None), xlim=(position[0], position[-1]))
    axis.spines["left"].set_visible(False)
    return clipped_max


def _coverage(axis, reads, report):
    mean = report["reads_per_oligo"]["mean"]
    ordered = np.sort(reads)
    y = np.arange(1, len(ordered) + 1) / max(len(ordered), 1)
    upper = 100 if (mean and len(ordered) and ordered[-1] / mean > 12) else 10
    axis.axvspan(1 / EVENNESS, EVENNESS, color="#EAF3FA", linewidth=0)
    if mean:
        axis.plot(np.maximum(ordered / mean, 1e-3), y, color=BLUE, linewidth=1.6)
    axis.set(xscale="log", xlim=(0.01, upper), ylim=(0, 1))
    ticks = [0.01, 0.1, 1, 10] + ([100] if upper == 100 else [])
    labels = ["0.01×", "0.1×", "1×", "10×"] + (["100×"] if upper == 100 else [])
    axis.set_xticks(ticks, labels)
    axis.xaxis.set_minor_locator(NullLocator())
    axis.yaxis.set_major_formatter(lambda v, _: f"{v:.0%}")
    axis.set_xlabel("Reads per oligo (fold of mean)", color=MUTED)
    axis.set_ylabel("Cumulative % of oligos", color=MUTED)
    p10, p90 = np.quantile(ordered, [0.1, 0.9]) if len(ordered) else (0, 0)
    ratio = f" (p90/p10 = {p90 / p10:.1f}×)" if p10 > 0 else ""
    _heading(axis, "Library evenness", f"Mean {mean:,.0f} reads/oligo{ratio}",
             f"{report['reads_per_oligo']['fraction_even']:.1%} within 0.2×–{EVENNESS}× mean (shaded)")


def _complexity(axis, depth, report, curve):
    total = float((depth["reads"] * depth["barcodes"]).sum())
    seen = float(depth["barcodes"].sum())
    fractions = np.linspace(0, 1, 60)
    axis.plot(fractions * total, rarefaction(depth, fractions), color=BLUE, linewidth=1.6)
    axis.plot([total], [seen], "o", color=BLUE, markersize=5)
    axis.annotate("Observed", (total, seen), (-6, 6), "data", "offset points", color=INK, size=7.5, ha="right", va="bottom")
    right = 1.25 * total
    has_curve = curve is not None and len(curve) > 0
    if has_curve:
        right = 3 * total
        c = curve[(curve["TOTAL_READS"] >= total) & (curve["TOTAL_READS"] <= right)]
        if len(c):
            axis.fill_between(c["TOTAL_READS"], c["LOWER_0.95CI"], c["UPPER_0.95CI"], color=LIGHT_BLUE, alpha=0.5,
                              linewidth=0)
            axis.plot(c["TOTAL_READS"], c["EXPECTED_DISTINCT"], color=BLUE, linewidth=1.2, dashes=(4, 2))
    axis.set(xlim=(0, right or 1), ylim=(0, None))
    for a in (axis.xaxis, axis.yaxis):
        a.set_major_formatter(lambda v, _: compact(int(v)))
    axis.set_xlabel("Total barcode reads", color=MUTED)
    axis.set_ylabel("Distinct barcodes", color=MUTED)
    sat = 1.0 - report["chance_of_new_barcode"]
    line1 = f"Saturation: {sat:.1%} ({report['chance_of_new_barcode']:.1%} new-barcode rate)"
    line2 = "Dashed: preseq extrapolation" if has_curve else ""
    _heading(axis, "Library complexity", line1, line2)


def compact(n: int) -> str:
    """950, 1,000, 12K, 3.1M, 2.5B, 1.65B"""
    if n >= 10**9:
        value = n / 10**9
        if value >= 10 or value == round(value):
            return f"{value:.0f}B"
        return f"{value:.2f}".rstrip("0").rstrip(".") + "B"
    for unit, size in (("M", 10**6), ("K", 10**4)):
        if n >= size:
            value = n / (10**3 if unit == "K" else size)
            return f"{value:.0f}{unit}" if value >= 10 or value == round(value) else f"{value:.1f}{unit}"
    return f"{n:,}"
