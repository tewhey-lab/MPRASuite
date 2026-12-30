"""Diagnostic figures of the model stage (PNG)."""

from __future__ import annotations

import math
from pathlib import Path

import numpy as np
import pandas as pd
from matplotlib.colors import LinearSegmentedColormap
from matplotlib.figure import Figure

from .activity import Normalization, density_bandwidth, is_active, is_holdout_supported
from .inputs import PLASMID, Samples

# Blue and orange stay apart under red-green color blindness; grey is reserved for "everything else".
BLUE, ORANGE, GREY = "#257de0", "#f47230", "#a8a8a8"
INK, MUTED, GRID = "#191919", "#666666", "#e7e7e7"
BLUES = LinearSegmentedColormap.from_list("blues", ["#eef5fd", "#9dc8f7", "#338ced", "#1757ac", "#0e3d7e"])
SKEW_FDR = 0.1


def _figure(width: float, height: float, rows: int = 1, columns: int = 1) -> tuple[Figure, np.ndarray]:
    figure = Figure(figsize=(width, height), dpi=150, layout="constrained")
    axes = figure.subplots(rows, columns, squeeze=False)
    for ax in axes.flat:
        ax.spines[["top", "right"]].set_visible(False)
        ax.spines[["left", "bottom"]].set_color("#c2c2c2")
        ax.grid(color=GRID, linewidth=0.6)
        ax.set_axisbelow(True)
        ax.tick_params(colors=MUTED, labelsize=8, length=3)
    return figure, axes


def _title(ax, title: str, note: str = "", lines: int = 1) -> None:
    """Title with room for a subtitle note or legend rows below it."""
    ax.set_title(title, loc="left", fontsize=10, weight="bold", color=INK, pad=6 + 14 * lines)
    if note:
        ax.annotate(note, (0, 1), xytext=(0, 6 + 14 * (lines - 1)), xycoords="axes fraction",
                    textcoords="offset points", fontsize=8, color=MUTED)  # fmt: skip


def _labels(ax, x: str, y: str) -> None:
    ax.set_xlabel(x, fontsize=9, color=MUTED)
    ax.set_ylabel(y, fontsize=9, color=MUTED)


def _legend(ax, columns: int = 2) -> None:
    legend = ax.legend(loc="lower left", bbox_to_anchor=(-0.02, 1.0), ncols=columns, fontsize=7.5, frameon=False,
                       labelcolor=INK, handletextpad=0.25, columnspacing=0.9, borderpad=0)  # fmt: skip
    legend.set_in_layout(False)  # a long name must not shrink the axes
    for handle in legend.legend_handles:
        handle.set_alpha(1)
        if hasattr(handle, "set_sizes"):
            handle.set_sizes([24])


def _density(x: np.ndarray, grid: np.ndarray) -> np.ndarray:
    """Gaussian kernel density on an evenly spaced grid, with R's default bandwidth."""
    x = x[np.isfinite(x)]
    bandwidth = density_bandwidth(x) if len(x) > 1 else 0.05
    step = grid[1] - grid[0]
    margin = math.ceil(4 * bandwidth / step)
    edges = np.arange(-margin, len(grid) + margin + 1) * step + grid[0] - step / 2
    kernel = np.exp(-0.5 * (np.arange(-margin, margin + 1) * step / bandwidth) ** 2)
    counts = np.histogram(x, edges)[0]
    return np.convolve(counts, kernel / kernel.sum(), mode="valid") / (max(len(x), 1) * step)


def normalization_plot(activity: dict[str, pd.DataFrame], norm: Normalization, negative: np.ndarray) -> Figure:
    """Fold change distributions before and after normalization, one panel per cell type."""
    columns = min(3, len(activity))
    rows = math.ceil(len(activity) / columns)
    figure, axes = _figure(max(6.2, 4.2 * columns), 3.5 * rows, rows, columns)
    pooled = [
        v[np.isfinite(v)]
        for cell, table in activity.items()
        for v in (norm.log2fc[cell], table["log2FoldChange"].to_numpy())
    ]
    nonempty = [v for v in pooled if len(v)]
    if nonempty:
        combined = np.concatenate(nonempty)
        q01, q99 = np.quantile(combined, [0.01, 0.99])
        lo, hi = min(-3.0, math.floor(q01 - 0.5)), max(3.0, math.ceil(q99 + 0.5))
    else:
        lo, hi = -3.0, 3.0
    grid = np.linspace(lo, hi, 601)
    for ax, (cell, table) in zip(axes.flat, activity.items()):
        after = table["log2FoldChange"].to_numpy()
        ax.axvline(0, color=MUTED, linewidth=1, dashes=(6, 4))
        ax.plot(grid, _density(norm.log2fc[cell], grid), color=GREY, linewidth=1.5, label="All oligos (raw)")
        ax.plot(grid, _density(after, grid), color=BLUE, linewidth=2, label="All oligos (normalized)")
        if negative.any():
            ax.plot(grid, _density(after[negative], grid), color=ORANGE, linewidth=2,
                    label="Negative controls (normalized)")  # fmt: skip
        ax.set_ylim(bottom=0)
        ax.set_xlim(lo, hi)
        note = f"Summit shift: {-np.log2(norm.offsets[cell]):+.3f} log2" if cell in norm.offsets else ""
        _title(ax, cell, note)
        _labels(ax, "Activity: log2(RNA / DNA)", "Density")
    for ax in axes.flat[len(activity) :]:
        ax.set_visible(False)
    handles, names = axes[0, 0].get_legend_handles_labels()
    figure.legend(handles, names, loc="outside lower center", ncols=3, fontsize=8, frameon=False, labelcolor=INK)
    return figure


def activity_plot(
    table: pd.DataFrame,
    active: pd.Series,
    cell: str,
    cutoff: float,
    neg_ctrl: str,
    pos_ctrl: str,
    correction: str = "BH",
    fold: float = 0.0,
) -> Figure:
    """Activity against DNA count: active oligos on the left, controls on the right."""
    tested = table["log2FoldChange"].notna()
    absent = int((tested & (table["ctrl_mean"] == 0)).sum())  # have no place on a logarithmic axis
    shown = tested & (table["ctrl_mean"] > 0)
    table, active = table[shown], active[shown].to_numpy()
    x, y = table["ctrl_mean"].to_numpy(), table["log2FoldChange"].to_numpy()
    figure, axes = _figure(10.4, 4.9, 1, 2)
    has_holdout = "padj_holdout" in table and np.isfinite(table["padj_holdout"].to_numpy()).any()
    found = [(active, BLUE, "Active", 4, 0.35)]
    if has_holdout:
        supported = active & is_holdout_supported(table, correction, cutoff).to_numpy()
        found = [
            (supported, BLUE, "Active, barcode-supported", 4, 0.35),
            (active & ~supported, ORANGE, "Active, replicate-only", 4, 0.6),
        ]
    groups = [
        ("Inactive", found),
        (
            "Other",
            [
                ((table["ctrl_exp"] == neg_ctrl).to_numpy(), ORANGE, f"Negative: {neg_ctrl}", 9, 0.8),
                ((table["ctrl_exp"] == pos_ctrl).to_numpy(), BLUE, f"Positive: {pos_ctrl}", 14, 0.9),
            ],
        ),
    ]
    for ax, (rest_label, highlighted) in zip(axes.flat, groups):
        rest = ~np.logical_or.reduce([mask for mask, *_ in highlighted])
        ax.scatter(x[rest], y[rest], s=3, color=GREY, alpha=0.3, linewidths=0, label=f"{rest_label} ({rest.sum():,})")
        for mask, color, label, size, alpha in highlighted:
            ax.scatter(x[mask], y[mask], s=size, color=color, alpha=alpha, linewidths=0,
                       label=f"{label} ({mask.sum():,})")  # fmt: skip
        ax.axhline(0, color=MUTED, linewidth=1, dashes=(6, 4))
        for line in {1.0} | ({fold, -fold} if fold > 0 else set()):  # the floor on both sides, and the two-fold mark
            ax.axhline(line, color="#cccccc", linewidth=0.8, linestyle=":")
        ax.set_xscale("log")
        _labels(ax, "Mean normalized DNA count", "Activity: log2(RNA / DNA)")
        _legend(ax, columns=2)
    metric = "BH FDR" if correction == "BH" else "Bonferroni p"
    floor = f", |log2FC| ≥ {fold:g}" if fold > 0 else ""
    omitted = f"; {absent:,} with 0 DNA omitted" if absent else ""
    _title(axes[0, 0], f"{cell}: oligo activity", f"{metric} ≤ {cutoff:g}{floor}{omitted}", lines=3)
    _title(axes[0, 1], f"{cell}: controls", f"{absent:,} with 0 DNA omitted" if absent else "", lines=3)
    return figure


def replicate_plot(normalized: np.ndarray, samples: Samples) -> Figure:
    """Pearson correlation of log2 normalized counts between all replicates."""
    order = np.argsort([[PLASMID, *samples.cell_types].index(c) for c in samples.cells], kind="stable")
    correlation = np.corrcoef(np.log2(normalized[:, order] + 1), rowvar=False)
    n = len(order)
    size = max(4.6, 0.34 * n + 2)
    figure, axes = _figure(size + 0.9, size)
    ax = axes[0, 0]
    ax.grid(False)
    finite = np.isfinite(correlation)
    vmin = min(0.9, math.floor(float(np.nanmin(correlation)) * 10) / 10) if finite.any() else 0.0
    image = ax.imshow(correlation, cmap=BLUES, vmin=vmin, vmax=1)
    names = [samples.names[i] for i in order]
    ax.set_xticks(range(n), names, rotation=90)
    ax.set_yticks(range(n), names)
    cells_ordered = samples.cells[order]
    boundaries = list(np.flatnonzero(cells_ordered[1:] != cells_ordered[:-1]) + 0.5)
    for boundary in boundaries:
        ax.axhline(boundary, color="white", linewidth=2)
        ax.axvline(boundary, color="white", linewidth=2)
    if n <= 32 and finite.any():
        rgba = image.cmap(image.norm(np.nan_to_num(correlation, nan=1.0)))[:, :, :3]
        luminance = rgba @ (0.2126, 0.7152, 0.0722)
        fontsize = 6.5 if n <= 16 else 5.5
        for i in range(n):
            for j in range(n):
                if finite[i, j]:
                    ax.text(j, i, f"{correlation[i, j]:.2f}".replace("0.", "."), ha="center", va="center",
                            fontsize=fontsize, color="white" if luminance[i, j] < 0.45 else INK)  # fmt: skip
    _title(ax, "Replicate correlation", "Pearson r of log2(normalized count + 1)")
    bar = figure.colorbar(image, ax=ax, shrink=0.6)
    bar.outline.set_visible(False)
    bar.ax.tick_params(colors=MUTED, labelsize=8, length=2)
    bar.set_label("Pearson r", color=MUTED, fontsize=8.5)
    return figure


def skew_plot(table: pd.DataFrame, cell: str) -> Figure:
    """Allelic skew volcano; color marks emVars (variants with ≥1 active allele and significant skew), split by barcode support.

    Border arrows indicate values clipped to the axis limits (left `<`, right `>`, top `^`).
    """
    table = table[table["Skew_logP"].notna() & np.isfinite(table["Log2Skew"])]
    x, y = table["Log2Skew"].to_numpy(dtype=float), table["Skew_logP"].to_numpy(dtype=float)
    skewed = (table["Skew_logFDR_act"] >= -np.log10(SKEW_FDR)).to_numpy()
    held_out = table.get("Skew_logFDR_holdout", pd.Series(np.nan, table.index)).to_numpy(dtype=float)
    known = np.isfinite(held_out).any()
    doubtful = skewed & ~(held_out >= -np.log10(SKEW_FDR)) & known
    finite_y = y[np.isfinite(y)]
    top = max(float(finite_y.max()) * 1.1 if len(finite_y) else 0.0, 2.0)
    notable = np.abs(x[skewed | (y > 1)])
    notable = notable[np.isfinite(notable)]
    limit = max(float(np.quantile(notable, 0.999)) * 1.1 if len(notable) else 0.0, 1.0)
    left_clip = x < -limit
    right_clip = x > limit
    top_clip = (y > top) & ~left_clip & ~right_clip
    beyond = left_clip | right_clip | top_clip

    figure, axes = _figure(5.9, 5.3)
    ax = axes[0, 0]
    ax.axvline(0, color=MUTED, linewidth=1, dashes=(6, 4))
    for ref_x in (-1, 1):
        if abs(ref_x) < limit:
            ax.axvline(ref_x, color="#d8d8d8", linewidth=0.8, linestyle=":")
    if skewed.any() and np.isfinite(y[skewed]).any():
        fdr_line = float(np.nanmin(y[skewed & np.isfinite(y)]))
        if 0 < fdr_line < top:
            ax.axhline(fdr_line, color="#d8d8d8", linewidth=0.8, dashes=(4, 3))

    groups = (
        (~skewed, GREY, "Not significant", 4, 0.4),
        (doubtful, ORANGE, "emVar, replicate-only", 9, 0.7),
        (skewed & ~doubtful, BLUE, "emVar, barcode-supported" if known else "emVar", 9, 0.7),
    )
    for mask, color, label, size, alpha in groups:
        if mask is doubtful and not mask.any():
            continue
        ax.scatter(x[mask & ~beyond], y[mask & ~beyond], s=size, color=color, alpha=alpha, linewidths=0,
                   label=f"{label} ({mask.sum():,})")  # fmt: skip
        for clip_mask, marker in ((top_clip, "^"), (left_clip, "<"), (right_clip, ">")):
            m = mask & clip_mask
            if m.any():
                ax.scatter(x[m].clip(-limit, limit), y[m].clip(0, top), s=22, marker=marker, color=color,
                           linewidths=0, clip_on=False)  # fmt: skip
    if beyond.any():
        ax.scatter([], [], marker="^", color=MUTED, linewidths=0, label=f"Clipped to border ({beyond.sum():,})")
    ax.set_xlim(-limit, limit)
    # square-root y-axis keeps both the FDR cutoff region and extreme p-values legible
    ax.set_yscale("function", functions=(lambda v: np.sqrt(np.maximum(v, 0)), np.square))
    ax.set_ylim(0, top)
    ax.set_yticks([t for t in (0, 1, 5, 10, 20, 50, 100, 200, 300, 500, 1000, 2000) if t <= top])
    _title(ax, f"{cell}: allelic skew", f"emVar FDR ≤ {SKEW_FDR:g} (≥1 active allele); sqrt y-axis", lines=3)
    _labels(ax, "Allelic skew: log2(Alt / Ref)", "-log10(p) (sqrt scale)")
    _legend(ax, columns=2)
    return figure


def plot_all(
    folder: Path,
    prefix: str,
    activity: dict[str, pd.DataFrame],
    tables: dict[str, tuple[pd.DataFrame, pd.DataFrame | None]],
    normalized: np.ndarray,
    samples: Samples,
    norm: Normalization,
    negative: np.ndarray,
    neg_ctrl: str,
    pos_ctrl: str,
    correction: str,
    cutoff: float,
    fold: float = 0.0,
) -> None:
    folder.mkdir(parents=True, exist_ok=True)
    normalization_plot(activity, norm, negative).savefig(folder / f"{prefix}_normalization.png")
    replicate_plot(normalized, samples).savefig(folder / f"{prefix}_replicates.png")
    for cell, (table, skew) in tables.items():
        active = is_active(table, correction, cutoff, fold)
        figure = activity_plot(table, active, cell, cutoff, neg_ctrl, pos_ctrl, correction=correction, fold=fold)
        figure.savefig(folder / f"{prefix}_activity_{cell}.png")
        if skew is not None:
            skew_plot(skew, cell).savefig(folder / f"{prefix}_skew_{cell}.png")
