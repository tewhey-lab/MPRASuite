"""`mprasuite qc-count`: one figure and one JSON file that show how well an experiment was counted.

Everything is computed from the oligo-level tables of count-compile. Each replicate is one row that
runs through all panels of the figure; the first row of each cell type is the cell type as a whole.
"""

from __future__ import annotations

import csv
import json
from pathlib import Path

import click
import numpy as np
import pandas as pd
from matplotlib import rc_context
from matplotlib.colors import LinearSegmentedColormap
from matplotlib.figure import Figure
from matplotlib.patches import Patch

from .cli import DIRECTORY, shared_options, write_json
from .stats import FAILED_ALIGNMENT, GOOD, NOT_IN_DICTIONARY, SEVERAL_OLIGOS

# An oligo is well covered with more barcodes and reads than this
BARCODES_PER_OLIGO = 10
READS_PER_OLIGO = 20

# flag -> (json_key, display_label, color)
CATEGORIES = {
    GOOD: ("one oligo", "Assigned", "#0072B2"),
    SEVERAL_OLIGOS: ("several oligos", "Ambiguous (>1 oligo)", "#E69F00"),
    FAILED_ALIGNMENT: ("failed alignment", "High error / unmapped", "#009E73"),
    NOT_IN_DICTIONARY: ("not in dictionary", "Not in dictionary", "#C4C4C4"),
}
INK, MUTED = "#191919", "#666666"
REPLICATE_FILL, CELLTYPE_FILL = "#8FBFDD", "#0072B2"
CORRELATION_COLORS = LinearSegmentedColormap.from_list("blues", ["#EAF3FA", "#6AABDC", "#0072B2", "#00324F"])


@click.command("qc-count")
@click.option("--count-dir", required=True, type=DIRECTORY, help="Output directory of count-compile.")
@click.option("--id", "project", required=True, help="The --id given to count-compile.")
@click.option("--outdir", required=True, type=DIRECTORY)
@shared_options
def qc_count(count_dir, project, outdir, preset, threads):
    """Draw read categories, coverage per oligo and replicate correlation; write the numbers as JSON."""
    path = count_dir / f"{project}.count.json"
    try:
        summary = json.loads(path.read_text())
    except ValueError as error:
        raise ValueError(f"{path}: {error}") from error
    reads = read_oligo_table(count_dir / f"{project}.oligo_counts.tsv.gz")
    barcodes = read_oligo_table(count_dir / f"{project}.oligo_barcodes.tsv.gz")
    if not reads.index.equals(barcodes.index):
        raise ValueError(
            f"{project}.oligo_counts.tsv.gz and {project}.oligo_barcodes.tsv.gz in {count_dir} do not list the "
            "same oligos: one of them is incomplete, or they belong to different runs"
        )
    rows = coverage(summary["samples"], reads, barcodes)
    correlation = replicate_correlation(reads)

    outdir.mkdir(parents=True, exist_ok=True)
    title = f"{project}: {summary['counted_barcodes']:,} barcodes of {len(reads):,} oligos"
    with rc_context(
        {"font.size": 8, "font.sans-serif": ["Arial", "Helvetica", "DejaVu Sans"], "pdf.fonttype": 42}
    ):
        figure = draw(title, rows, correlation)
        for suffix in ("pdf", "png"):
            figure.savefig(outdir / f"{project}.count_qc.{suffix}", dpi=150, bbox_inches="tight")
    numbers = [{key: value for key, value in row.items() if key != "values"} for row in rows]
    report = {
        "id": project,
        "oligos": len(reads),
        "thresholds": {"barcodes_per_oligo": BARCODES_PER_OLIGO, "reads_per_oligo": READS_PER_OLIGO},
        "celltypes": [row for row in numbers if not row["replicate"]],
        "replicates": [row for row in numbers if row["replicate"]],
        "correlation": {
            "method": "Pearson correlation of log2(reads per million + 1) per oligo",
            "replicates": list(correlation.columns),
            # undefined for a replicate without counted reads
            "matrix": [
                [None if np.isnan(r) else round(r, 4) for r in row] for row in correlation.to_numpy().tolist()
            ],
        },
    }
    write_json(outdir / f"{project}.count_qc.json", report)


def read_oligo_table(path: Path) -> pd.DataFrame:
    # quotes in oligo names have no special meaning
    try:
        table = pd.read_csv(path, sep="\t", index_col="Oligo", quoting=csv.QUOTE_NONE)
    except (ValueError, EOFError) as error:
        raise ValueError(f"{path}: {error}") from error
    if table.empty:
        raise ValueError(f"{path} has no rows")
    return table


def coverage(samples: list[dict], reads: pd.DataFrame, barcodes: pd.DataFrame) -> list[dict]:
    """One entry per figure row: each cell type as a whole, followed by its replicates.

    For a cell type, barcodes are those seen in any replicate and reads are the mean of the replicates.
    """
    rows = []
    for celltype in dict.fromkeys(sample["celltype"] for sample in samples):
        members = [sample for sample in samples if sample["celltype"] == celltype]
        names = [sample["replicate"] for sample in members]
        rows.append(_row(celltype, None, members, barcodes[f"any:{celltype}"], reads[names].mean(axis=1)))
        rows += [
            _row(celltype, m["replicate"], [m], barcodes[m["replicate"]], reads[m["replicate"]])
            for m in members
        ]
    return rows


def _row(celltype, replicate, samples, barcodes: pd.Series, reads: pd.Series) -> dict:
    by_flag = {flag: sum(s["flags"].get(flag, {"reads": 0})["reads"] for s in samples) for flag in CATEGORIES}
    total = sum(tally["reads"] for s in samples for tally in s["flags"].values())
    return {
        "celltype": celltype,
        "replicate": replicate,  # None for a cell type as a whole
        "reads": total,
        "read_fractions": {CATEGORIES[flag][0]: round(n / total, 4) if total else 0.0 for flag, n in by_flag.items()},
        "barcodes_per_oligo": _describe(barcodes, BARCODES_PER_OLIGO),
        "reads_per_oligo": _describe(reads, READS_PER_OLIGO),
        "values": (barcodes.to_numpy(), reads.to_numpy()),
    }


def _describe(values: pd.Series, threshold: int) -> dict:
    above = int((values > threshold).sum())
    return {
        "median": float(values.median()),
        "mean": round(float(values.mean()), 2),
        "oligos_above_threshold": above,
        "fraction_above_threshold": round(above / len(values), 4),
    }


def replicate_correlation(reads: pd.DataFrame) -> pd.DataFrame:
    per_million = reads / reads.sum().clip(lower=1) * 1e6
    return np.log2(per_million + 1).corr()


# --- figure ---------------------------------------------------------------------------------------


def draw(title: str, rows: list[dict], correlation: pd.DataFrame) -> Figure:
    # sizes in inches; the correlation panel is square
    row_height, labels, gap, below, above = 0.22, 1.6, 0.78, 0.95, 0.85
    height = row_height * len(rows)
    figure = Figure(figsize=(labels + 2.1 + 2 * 2.5 + 3 * gap + height + 1.5, below + height + above))

    def panel(left, width, bottom=below, height=height):
        w, h = figure.get_size_inches()
        return figure.add_axes([left / w, bottom / h, width / w, height / h])

    left = labels
    axes = []
    for width in (2.1, 2.5, 2.5, height):
        axes.append(panel(left, width))
        left += width + gap
    for axis in axes:
        axis.set_ylim(len(rows) - 0.5, -0.5)
        axis.set_yticks([])
        axis.tick_params(length=0, colors=MUTED)
        axis.spines[:].set_visible(False)
    axes[0].set_yticks(range(len(rows)), [row["replicate"] or f"{row['celltype']}, all" for row in rows])
    axes[0].tick_params(axis="y", pad=38)  # leaves room for the number of reads
    for label, row in zip(axes[0].get_yticklabels(), rows):
        label.set(color=INK, weight="normal" if row["replicate"] else "bold")

    draw_categories(axes[0], rows)
    draw_distribution(
        axes[1], rows, "barcodes_per_oligo", 0, "Barcodes per oligo", f"bold: union; dashed: {BARCODES_PER_OLIGO}", BARCODES_PER_OLIGO
    )
    draw_distribution(
        axes[2], rows, "reads_per_oligo", 1, "Reads per oligo", f"bold: mean; dashed: {READS_PER_OLIGO}", READS_PER_OLIGO
    )
    image = draw_correlation(axes[3], rows, correlation)
    scale_height = min(1.2, height)
    scale = figure.colorbar(image, cax=panel(left + 0.3, 0.1, below + height - scale_height, scale_height))
    scale.outline.set_visible(False)
    scale.ax.tick_params(length=2, colors=MUTED)
    scale.set_label("Pearson r", color=MUTED, size=7.5)
    figure.text(0, 0.99, title, size=11, weight="bold", color=INK, va="top")
    return figure


def draw_categories(axis, rows):
    left = np.zeros(len(rows))
    for key, _display, color in CATEGORIES.values():
        width = np.array([row["read_fractions"][key] for row in rows])
        axis.barh(
            range(len(rows)), width, left=left, height=0.72, color=color, edgecolor="white", linewidth=0.8
        )
        left += width
    for y, row in enumerate(rows):
        number(axis, y, f"{100 * row['read_fractions'][CATEGORIES[GOOD][0]]:.0f}%")
        number(axis, y, compact(row["reads"]), left=True)
    axis.set(xlim=(0, 1), xticks=[0, 0.5, 1], xticklabels=["0", "50", "100%"])
    heading(axis, "Read assignment", "bold: sum across reps", "Assigned")
    axis.annotate("reads", (0, 1), (-6, 18), "axes fraction", "offset points", color=MUTED, size=7, ha="right")
    axis.legend(
        handles=[Patch(color=color, label=display) for _key, display, color in CATEGORIES.values()],
        loc="upper left",
        bbox_to_anchor=(0, 0, 1, -0.32 / (axis.get_position().height * axis.figure.get_figheight())),
        ncols=2,
        frameon=False,
        fontsize=6.8,
        labelcolor=MUTED,
        handlelength=0.9,
        handleheight=0.9,
        columnspacing=0.9,
        borderpad=0,
    )


def draw_distribution(axis, rows, measure, column, title, subtitle, threshold):
    """Share of oligos by value, on a logarithmic axis that starts at 0. Clips x display at p99.9 if an outlier dominates."""
    all_vals = np.concatenate([row["values"][column] for row in rows])
    raw_max = float(all_vals.max()) if len(all_vals) else 1.0
    p999 = float(np.ceil(np.quantile(all_vals, 0.999))) if len(all_vals) >= 20 else raw_max
    top = max(p999 if raw_max > max(2 * p999, 20) else raw_max, 1.0)
    edges = [0]
    while edges[-1] <= top:  # whole numbers, then steps of 12%
        edges.append(max(edges[-1] + 1, int(edges[-1] * 1.12)))
    position = np.log10(np.array(edges) + 0.5)  # the bin of n starts halfway between n - 1 and n
    for y, row in enumerate(rows):
        vals = np.rint(row["values"][column])
        shown = vals[vals <= top] if raw_max > top else vals
        density = np.histogram(shown, bins=edges)[0] / np.diff(position)
        peak = density.max()
        curve = y + 0.42 - 0.84 * (density / peak if peak > 0 else 0)
        color = REPLICATE_FILL if row["replicate"] else CELLTYPE_FILL
        axis.fill_between(
            position, np.append(curve, curve[-1]), y + 0.42, step="post", color=color, linewidth=0
        )
        median = np.log10(min(row[measure]["median"], top) + 1)
        axis.plot([median, median], [y - 0.42, y + 0.42], color=INK, linewidth=1.2, solid_capstyle="butt")
        number(axis, y, f"{100 * row[measure]['fraction_above_threshold']:.0f}%")
    axis.axvline(np.log10(threshold + 1), color=MUTED, linewidth=0.8, dashes=(5, 3), zorder=0)
    powers = [10**k for k in range(7) if 10**k <= top and (k > 0 or top <= 20)]
    ticks = [0, *powers]
    axis.set_xticks([np.log10(t + 1) for t in ticks], list(map(compact, ticks)))
    axis.tick_params(axis="x", length=2.5)
    axis.set_xlim(position[0], np.log10(top + 1) * 1.02)
    heading(axis, title, subtitle, f"> {threshold}")
    axis.set_xlabel(f"{title} (| median, ┆ {threshold})", color=MUTED, size=7)


def draw_correlation(axis, rows, correlation):
    names = [row["replicate"] for row in rows]
    matrix = np.full((len(rows), len(rows)), np.nan)  # cell type rows stay empty and separate the blocks
    shown = [i for i, name in enumerate(names) if name]
    order = [names[i] for i in shown]
    matrix[np.ix_(shown, shown)] = correlation.loc[order, order]
    lowest = min(0.9, np.floor(np.nanmin(matrix) * 10) / 10) if np.isfinite(matrix).any() else 0
    image = axis.imshow(
        matrix, cmap=CORRELATION_COLORS, vmin=lowest, vmax=1, aspect="auto", interpolation="none"
    )
    axis.set_xticks(shown, order, rotation=90)
    axis.yaxis.tick_right()
    axis.set_yticks(shown, order)
    axis.hlines(np.arange(len(rows) + 1) - 0.5, -0.5, len(rows) - 0.5, color="white", linewidth=0.8)
    axis.vlines(np.arange(len(rows) + 1) - 0.5, -0.5, len(rows) - 0.5, color="white", linewidth=0.8)
    if len(order) <= 20 and np.isfinite(matrix).any():
        rgba = image.cmap(image.norm(np.nan_to_num(matrix, nan=1.0)))[:, :, :3]
        luminance = rgba @ (0.2126, 0.7152, 0.0722)
        for i in shown:
            for j in shown:
                if np.isfinite(matrix[i, j]):
                    axis.text(
                        j, i, f"{matrix[i, j]:.2f}".replace("0.", "."),
                        ha="center", va="center", fontsize=5.5,
                        color="white" if luminance[i, j] < 0.45 else INK,
                    )
    heading(axis, "Replicate correlation", "log2(CPM + 1) per oligo", "")
    return image


def heading(axis, title, subtitle, number_title):
    points = "axes fraction", "offset points"
    axis.annotate(title, (0, 1), (0, 18), *points, color=INK, weight="bold")
    if subtitle:
        axis.annotate(subtitle, (0, 1), (0, 7), *points, color=MUTED, size=6.8)
    if number_title:
        axis.annotate(number_title, (1, 1), (30, 18), *points, color=MUTED, size=7, ha="right")


def number(axis, y, text, left=False):
    """A figure for one row, outside the panel."""
    x, offset = (0, -6) if left else (1, 30)
    points = ("axes fraction", "data"), "offset points"
    axis.annotate(text, (x, y), (offset, 0), *points, color=INK, size=7, va="center", ha="right")


def compact(n: int) -> str:
    """950, 1,000, 12K, 3M, 2.5B"""
    if n >= 10**9:
        return f"{n / 10**9:.1f}B"
    if n >= 10**6:
        return f"{n / 10**6:.0f}M"
    return f"{n / 10**3:.0f}K" if n >= 10**4 else f"{n:,}"
