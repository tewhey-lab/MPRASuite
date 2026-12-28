"""RESULTS.md and the figures of run_methods.py."""

from __future__ import annotations

from pathlib import Path

import numpy as np
from matplotlib.colors import to_rgb
from matplotlib.figure import Figure
from matplotlib.ticker import FixedLocator, NullLocator
from score import LOW_PIP

V2, OLD = "MPRAmodel v2", "MPRAmodel, old method"
# The calls of version 2 that have the same FDR by the hold-out p-values, too, and the others
SUPPORTED, UNSUPPORTED = f"{V2}, supported by the barcodes", f"{V2}, not supported by the barcodes"
NOBODY = "active, but called by none"
TOGETHER = "all cell types"
# Colors that stay apart under color vision deficiency. A method has the same one in all figures; the numbers are in the tables
COLORS = {V2: "#257de0", SUPPORTED: "#f47230", OLD: "#f2a600", "mpralm": "#ee7fac", "MPRAnalyze": "#008a17", "IGVF": "#6a4ce2"}
INK, MUTED, GRID = "#191919", "#666666", "#e7e7e7"
KINDS = {"skew": "Allelic skew", "activity": "Activity"}


def percent(value) -> str:
    return "–" if value is None else f"{100 * value:.1f}%"


def table(header: list[str], rows: list[list[str]]) -> str:
    return "\n".join("| " + " | ".join(map(str, row)) + " |" for row in [header, ["---"] * len(header), *rows]) + "\n"


def known_answers(known: dict) -> list[str]:
    """{kind: {cell type: {method: score}}} as tables"""
    text = [("The noise is that of the real barcodes; the effects were planted, see `tests/comparison/datasets.py`. A fifth of the variants have a skew and a third of "
            "the oligos an activity: with fewer, a larger share of the calls would be false. *Supported by the barcodes* are calls that have the same FDR by the hold-out "
            "p-values, too; the rows on p-values and intervals are then about those of the hold-out.\n")]  # fmt: skip
    for kind, cells in known.items():
        for cell, scores in cells.items():
            methods, sizes = list(scores), list(next(iter(scores.values()))["found"])
            text.append(f"### {KINDS[kind]}, {cell}\n")
            rows = [
                ["tested", *(f"{scores[m]['tested']:,}" for m in methods)],
                ["p < 0.05 without any effect, should be 5%", *(percent(scores[m]["p_below_0.05_without_effect"]) for m in methods)],
                ["called at an FDR of 10%", *(f"{scores[m]['calls']['0.1']:,}" for m in methods)],
                ["**of these, false**, should be at most 10%", *(f"**{percent(scores[m]['false_calls']['0.1'])}**" for m in methods)],
                ["false at an FDR of 1%", *(percent(scores[m]["false_calls"]["0.01"]) for m in methods)],
                *([f"found, of true effects of {size} (log2)", *(percent(scores[m]["found"][size]) for m in methods)] for size in sizes),
                ["found, of all, if each list ends where 5% of it are false", *(percent(scores[m]["found_with_5%_false"]) for m in methods)],
                ["estimated effect / true effect", *(f"{scores[m]['slope']:.2f}" for m in methods)],
                ["95% interval holds the truth", *(percent(scores[m].get("95%_interval_holds")) for m in methods)],
            ]
            text.append(table(["", *methods], rows))
    return text


def write(summary: dict, outdir: Path) -> None:
    text = [f"# MPRAmodel, mpralm and MPRAnalyze on {summary['library']}\n", "Made with `tests/comparison/run_methods.py`.\n",
            "## Where the answer is known\n", *known_answers(summary["known"]), "## Agreement on the library as it is\n"]  # fmt: skip
    rows = []
    for cell, kinds in summary["agreement"].items():
        for kind, result in kinds.items():
            for pair in result["pairs"]:
                rows.append([cell, KINDS[kind].lower(), f"{summary['fdr'][kind]:.0%}", f"{pair['a']}, {pair['b']}", f"{pair['pearson_r']:.3f}",
                             f"{pair['slope_b_to_a']:.2f}", f"{pair['called_by_both']:,}", f"{pair['only_a']:,}", f"{pair['only_b']:,}"])  # fmt: skip
    header = ["cell type", "question", "FDR", "methods", "correlation", "ratio of effects", "called by both", "only by the first", "only by the second"]
    text.append(table(header, rows))
    text.append("## How many emVars each method calls\n")
    text.append("An emVar is a variant with a significant skew (FDR 10%, among the variants with an active allele) of which at least one allele is active (FDR "
                f"{summary['fdr']['activity']:.0%}), both by the tests of the method itself. In brackets: how many of these the barcodes support. MPRAnalyze asks if an oligo "
                "is outside the spread of the negative controls, so that far fewer oligos count as active.\n")  # fmt: skip
    methods = list(next(iter(summary["emvars"].values())))
    rows = [[cell, *(f"{n['called']:,} ({n['supported']:,})" for n in found.values())] for cell, found in summary["emvars"].items()]
    text.append(table(["cell type", *methods], rows))
    text.append("## How many of them would there be without any skew?\n")
    text.append("The barcodes of the two alleles of every variant were shuffled between them, which leaves activities, reads and outliers, but no skew. So many variants are then as "
                "significant as the emVars above. These are false calls, and their number relative to that of the emVars is an upper limit for the share of false ones among them. In "
                f"brackets: the same for the top of each list, as many as \"{SUPPORTED}\" has.\n")  # fmt: skip
    methods = list(next(iter(summary["without skew"].values())))
    rows = [[cell, *(f"{n['without skew']:,} of {n['called']:,}: {percent(share(n['without skew'], n['called']))} ({percent(share(n['in equal lists'], found[SUPPORTED]['called']))})"
                     for n in found.values())] for cell, found in summary["without skew"].items()]  # fmt: skip
    text.append(table(["cell type", *methods], rows))
    if "pip" in summary:
        text += high_and_low_pip(summary["pip"])
        if "direction" in summary:
            text += directions(summary["direction"])
        genetics_figure(summary["pip"][TOGETHER], summary.get("direction", {}).get(TOGETHER)).savefig(outdir / "genetics.png", dpi=150, facecolor="white")
    windows = {cell: found for cell, found in summary["windows"].items() if found}
    if windows:
        text.append("## Do skews repeat in the other windows of the variant?\n")
        first = next(iter(windows.values()))
        methods = list(first["methods"])
        text.append("Every window has barcodes of its own. Share of the calls with the same direction in the others; in brackets the same for the top of each list, "
                    f"as many as \"{first['equal lists']['like']}\" has.\n")  # fmt: skip
        rows = []
        for cell, found in windows.items():
            each = [found["methods"][m] for m in methods]
            rows.append([cell, *(f"{percent(x['same direction'])} of {x['calls']:,} ({percent(x['same direction in equal lists'])})" for x in each),
                         percent(found["same direction if nobody calls it"])])  # fmt: skip
        text.append(table(["cell type", *methods, "called by none"], rows))
    (outdir / "RESULTS.md").write_text("\n".join(text))
    figure(summary["known"]).savefig(outdir / "known_answers.png", dpi=150, facecolor="white")
    emvar_figure(summary["emvars"], summary["without skew"]).savefig(outdir / "emvars.png", dpi=150, facecolor="white")


def ratio(found: dict, of: str = "ratio", interval: str = "95%") -> str:
    """Of an enrichment, with its interval."""
    if found[of] is None:
        return "–"
    return f"{found[of]:.2f}" + (" ({:.2f} to {:.2f})".format(*found[interval]) if found[interval] else "")


def high_and_low_pip(pip: dict) -> list[str]:
    """{cell type: {smallest high PIP: enrichment}} as tables"""
    text = ["## Are variants with a high PIP called more often?\n",
            ("The PIP is the probability that a variant causes the association of its locus with a trait, from fine-mapping. Share of the variants with a high PIP that are "
             f"emVars, divided by that of variants with a PIP below {LOW_PIP}, with a 95% interval. Causal variants are more often in active elements, and there a method calls more, right or wrong. "
             "*Matched* compares variants with about the same activity and number of plasmid reads. With the barcodes shuffled between the alleles all calls are wrong, and the ratio should be 1.\n")]  # fmt: skip
    for level, together in pip[TOGETHER].items():
        methods, rows = list(together["methods"]), []
        for cell, levels in pip.items():
            if level not in levels:
                continue
            found = levels[level]["methods"]
            rows += [[cell, name, *(ratio(found[m][key]) for m in methods)] for name, key in (("as called", "as called"), ("matched", "matched"), ("matched, barcodes shuffled", "without skew"))]
            if cell == TOGETHER:
                rows.append([cell, f"matched, relative to \"{together['like']}\"", *(ratio(found[m]["matched"], "to like", "to like, 95%") for m in methods)])
        numbers = together["variants"]
        text += [f"PIP of {level} or more ({numbers['high']:,} variants) against less than {LOW_PIP} ({numbers['low']:,}):\n", table(["cell type", "", *methods], rows)]
    return text


def directions(direction: dict) -> list[str]:
    """{cell type: {smallest PIP: {method: calls with the direction of the known effect}}} as a table"""
    text = ["## Do the skews have the direction of the known effect?\n",
            ("Of the emVars with a known effect, for example on the expression of a gene in a tissue: how many have a skew of the same direction? Wrong calls have it half of the time. "
             "Not all right ones have it, because a variant can act differently in another cell. With 95% intervals; the number of variants is in brackets. *Equal lists*: the top of each "
             f"list, as many as \"{SUPPORTED}\" has.\n")]  # fmt: skip
    methods = list(next(iter(next(iter(direction.values())).values())))
    rows = [[cell, f"≥ {level}", name, *(share_and_interval(found[method][name]) if name in found[method] else "–" for method in methods)]
            for cell, levels in direction.items() for level, found in levels.items() for name in ("as called", "equal lists")]  # fmt: skip
    return [*text, table(["cell type", "PIP", "", *methods], rows)]


def share_and_interval(found: dict) -> str:
    if found["same direction"] is None:
        return "–"
    interval = ", {:.1f} to {:.1f}".format(*(100 * end for end in found["95%"])) if found["95%"] else ""
    return f"{percent(found['same direction'])}{interval} ({found['variants']:,})"


ENOUGH = 100  # variants with a high PIP, for the figure


def genetics_figure(enriched: dict, known: dict | None) -> Figure:
    """What genetics says about the calls in all cell types together, for the highest PIP that enough variants have: enrichment at the same activity, also for calls that are all wrong,
    and the direction of the skews."""
    level = max((level for level, found in enriched.items() if found["variants"]["high"] >= ENOUGH), key=float, default=min(enriched, key=float))
    found = enriched[level]["methods"]
    methods = list(found)
    panels = [("How much more often called,\nat the same activity", {method: found[method]["matched"] for method in methods}, "ratio", 1)]
    if known and level in known:
        panels += [(f"Skews with the direction of the known effect,\n{title}", {method: known[level][method].get(name) for method in [*methods, NOBODY]}, "same direction", 0.5)
                   for name, title in (("as called", "as called"), ("equal lists", "in lists of equal length"))]  # fmt: skip
    fig = Figure(figsize=(4.2 * len(panels) + 1, 4.8), layout="constrained")
    axes = fig.subplots(1, len(panels), sharey=True, squeeze=False)[0]
    for ax in axes[2:]:
        ax.sharex(axes[1])
    for ax, (title, shown, what, chance) in zip(axes, panels):
        for place, method in enumerate(methods):
            value, color = shown.get(method), COLORS.get(method, MUTED)
            wrong = found[method].get("without skew") if what == "ratio" else None
            if wrong and wrong["ratio"] is not None:
                ax.plot(wrong["ratio"], place, "o", color="white", markersize=7, markeredgecolor=color, markeredgewidth=1.5)
            if not value or value[what] is None:
                continue
            if value["95%"]:
                ax.plot(value["95%"], [place, place], color=color, linewidth=2, solid_capstyle="round")
            ax.plot(value[what], place, "o", color=color, markersize=8, markeredgecolor="white")
            label = f"{value[what]:.2f}" if what == "ratio" else percent(value[what])
            ax.annotate(label, (value[what], place), xytext=(0, 7), textcoords="offset points", ha="center", fontsize=8, color=INK)
        ax.axvline(chance, color=INK, linewidth=1, dashes=(5, 3), zorder=0)
        ax.set_yticks(range(len(methods)), methods, fontsize=9, color=INK)
        ax.set_ylim(len(methods) - 0.4, -0.7)
        ax.spines[["top", "right", "left"]].set_visible(False)
        ax.spines["bottom"].set_color("#c2c2c2")
        ax.tick_params(length=0, axis="both")
        ax.tick_params(axis="x", colors=MUTED, labelsize=8)
        ax.set_axisbelow(True)
        ax.grid(axis="x", color=GRID, linewidth=0.6)
        ax.set_title(title, loc="left", fontsize=10, color=INK)
        if what == "ratio":
            ax.set_xscale("log")
            ax.xaxis.set_major_locator(FixedLocator([0.25, 0.5, 0.7, 1, 1.5, 2, 3, 5, 10]))
            ax.xaxis.set_minor_locator(NullLocator())
            ax.xaxis.set_major_formatter(lambda value, _: f"{value:g}")
            ax.set_xlabel(f"PIP ≥ {level} against < {LOW_PIP}; open: barcodes shuffled, all calls wrong", fontsize=8.5, color=MUTED)
        else:
            ax.xaxis.set_major_formatter(lambda value, _: f"{100 * value:g}%")
            ax.set_xlabel(f"of the emVars with a PIP ≥ {level}; 50% is chance", fontsize=8.5, color=MUTED)
            nobody = shown.get(NOBODY)
            if nobody and nobody[what] is not None:
                ax.axvline(nobody[what], color=MUTED, linewidth=1)
                ax.annotate(NOBODY, (nobody[what], len(methods) - 0.5), xytext=(4, 0), textcoords="offset points", fontsize=7.5, color=MUTED, va="center")
    return fig


def figure(known: dict) -> Figure:
    """How many calls of each method are false, and how many true effects are in lists of equal quality, for each question and cell type."""
    methods = list(next(iter(next(iter(known.values())).values())))
    height = 0.84 / len(methods)
    inches = [0.2 * len(methods) * len(cells) + 1.1 for cells in known.values()]
    fig = Figure(figsize=(11, sum(inches) + 0.4), layout="constrained")
    for (kind, scores), row in zip(known.items(), fig.subplots(len(known), 2, squeeze=False, height_ratios=inches)):
        cells = list(scores)
        panels = [("calls at an FDR of 10% that are false", "of the calls (%)", lambda score: score["false_calls"]["0.1"]),
                  ("true effects found by lists of equal quality", "of all true effects (%), each list ending where 5% of it are false", lambda score: score["found_with_5%_false"])]  # fmt: skip
        for ax, (title, label, value) in zip(row, panels):
            shares = np.array([[100 * (value(scores[cell][m]) or 0) for m in methods] for cell in cells])
            for i, method in enumerate(methods):
                places = np.arange(len(cells)) + (i - (len(methods) - 1) / 2) * height
                ax.barh(places, shares[:, i], height=0.9 * height, color=COLORS.get(method, MUTED), label=method)
                for place, share in zip(places, shares[:, i]):
                    ax.annotate(f"{share:.0f}%", (share, place), xytext=(3, 0), textcoords="offset points", va="center", fontsize=7, color=INK,
                                bbox={"facecolor": "white", "edgecolor": "none", "pad": 0.5})  # fmt: skip
            ax.set_yticks(range(len(cells)), cells, fontsize=9.5, color=INK)
            ax.set(ylim=(len(cells) - 0.5, -0.5), xlim=(0, max(12, shares.max()) * 1.09))
            ax.spines[["top", "right"]].set_visible(False)
            ax.spines[["left", "bottom"]].set_color("#c2c2c2")
            ax.tick_params(length=0, axis="both")
            ax.tick_params(axis="x", colors=MUTED, labelsize=8)
            ax.set_axisbelow(True)
            ax.grid(axis="x", color=GRID, linewidth=0.6)
            ax.set_title(f"{KINDS[kind]}: {title}", loc="left", fontsize=10.5, color=INK)
            ax.set_xlabel(label, fontsize=8.5, color=MUTED)
        row[0].axvline(10, color=INK, linewidth=1, dashes=(5, 3))
    fig.legend(*row[0].get_legend_handles_labels(), loc="outside lower center", ncols=min(len(methods), 4 if len(methods) > 6 else 3), fontsize=9,
               frameon=False, labelcolor=INK)  # fmt: skip
    return fig


def share(part: int, whole: int) -> float | None:
    return part / whole if whole else None


def emvar_figure(emvars: dict, shuffled: dict) -> Figure:
    """Left {cell type: {method: {"called": number, "supported": number}}}, right the share of calls that are there without any skew, {cell type: {method: {"called":
    number, "without skew": number}}}."""
    cells = list(emvars)
    fig = Figure(figsize=(12, 0.21 * (len(next(iter(emvars.values()))) + 1) * len(cells) + 1.5), layout="constrained")
    left, right = fig.subplots(1, 2, sharey=True)
    handles = {}
    for ax, found in ((left, emvars), (right, shuffled)):
        methods = list(next(iter(found.values())))
        height = 0.84 / len(methods)
        for i, method in enumerate(methods):
            color = np.array(to_rgb(COLORS.get(method, MUTED)))
            for place, cell in enumerate(cells):
                n, y = found[cell][method], place + (i - (len(methods) - 1) / 2) * height
                if ax is left:
                    ax.barh(y, n["called"], height=0.9 * height, color=1 - 0.35 * (1 - color))
                    length, text = n["called"], f"{n['called']:,} ({n['supported']:,})"
                else:
                    false = share(n["without skew"], n["called"])
                    length, text = 100 * (false or 0), "–" if false is None else f"{false:.0%}"
                handles[method] = ax.barh(y, n["supported"] if ax is left else length, height=0.9 * height, color=color)
                ax.annotate(text, (length, y), xytext=(3, 0), textcoords="offset points", va="center", fontsize=7.5, color=INK,
                            bbox={"facecolor": "white", "edgecolor": "none", "pad": 0.5})  # fmt: skip
        ax.set_xlim(0, 1.17 * max(bar.get_width() for bar in ax.patches))
        ax.spines[["top", "right"]].set_visible(False)
        ax.spines[["left", "bottom"]].set_color("#c2c2c2")
        ax.tick_params(length=0, axis="both")
        ax.tick_params(axis="x", colors=MUTED, labelsize=8)
        ax.xaxis.set_major_formatter(lambda value, _: f"{value:,.0f}")
        ax.set_axisbelow(True)
        ax.grid(axis="x", color=GRID, linewidth=0.6)
    left.set_yticks(range(len(cells)), cells, fontsize=9.5, color=INK)
    left.set_ylim(len(cells) - 0.5, -0.5)
    left.set_title("emVars called by each method", loc="left", fontsize=11, color=INK)
    left.set_xlabel("skew at FDR 10% and at least one active allele; full color and in brackets: supported by the barcodes", fontsize=8, color=MUTED)
    right.set_title("How many of them would be there without any skew", loc="left", fontsize=11, color=INK)
    right.set_xlabel("% of the emVars; barcodes shuffled between the alleles. Upper limit for the share of false calls", fontsize=8, color=MUTED)
    names = [method for method in methods if method in handles]  # the right panel has all of them
    fig.legend([handles[method] for method in names], names, loc="outside lower center", ncols=3, fontsize=9, frameon=False, labelcolor=INK)
    return fig
