"""Diagnostic figures of the model stage (PNG)."""

from __future__ import annotations

import math
from pathlib import Path

import numpy as np
import pandas as pd
from matplotlib.colors import LinearSegmentedColormap
from matplotlib.figure import Figure

from .activity import Normalization, density_bandwidth, is_active
from .inputs import PLASMID, Samples

# Blue and orange stay apart under red-green colour blindness; grey is reserved for "everything else".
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
    """Title with room for some lines below it: a note, or the legend."""
    ax.set_title(title, loc="left", fontsize=10, color=INK, pad=6 + 14 * lines)
    ax.annotate(note, (0, 1), xytext=(0, 6), xycoords="axes fraction", textcoords="offset points",
                fontsize=8, color=MUTED)  # fmt: skip


def _labels(ax, x: str, y: str) -> None:
    ax.set_xlabel(x, fontsize=9, color=MUTED)
    ax.set_ylabel(y, fontsize=9, color=MUTED)


def _legend(ax, columns: int = 3) -> None:
    legend = ax.legend(loc="lower left", bbox_to_anchor=(-0.02, 0.99), ncols=columns, fontsize=8, frameon=False,
                       labelcolor=INK, handletextpad=0.2, columnspacing=1)  # fmt: skip
    legend.set_in_layout(False)  # a long name must not shrink the axes
    for handle in legend.legend_handles:
        handle.set_alpha(1)
        handle.set_sizes([25])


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
    """Fold change distributions before and after normalisation, one panel per cell type."""
    columns = min(3, len(activity))
    rows = math.ceil(len(activity) / columns)
    figure, axes = _figure(4.2 * columns, 3.2 * rows, rows, columns)
    grid = np.linspace(-3, 3, 601)
    for ax, (cell, table) in zip(axes.flat, activity.items()):
        after = table["log2FoldChange"].to_numpy()
        ax.axvline(0, color=MUTED, linewidth=1, dashes=(6, 4))
        ax.plot(grid, _density(norm.log2fc[cell], grid), color=GREY, linewidth=1.5, label="all, before")
        ax.plot(grid, _density(after, grid), color=BLUE, linewidth=2, label="all, normalised")
        if negative.any():
            ax.plot(grid, _density(after[negative], grid), color=ORANGE, linewidth=2,
                    label="negative controls, normalised")  # fmt: skip
        ax.set_ylim(bottom=0)
        note = f"shifted by {-np.log2(norm.offsets[cell]):+.3f}" if cell in norm.offsets else ""
        _title(ax, cell, note)
        _labels(ax, "log2(RNA / plasmid)", "density")
    for ax in axes.flat[len(activity) :]:
        ax.set_visible(False)
    handles, names = axes[0, 0].get_legend_handles_labels()
    figure.legend(handles, names, loc="outside lower center", ncols=3, fontsize=8, frameon=False, labelcolor=INK)
    return figure


def activity_plot(
    table: pd.DataFrame, active: pd.Series, cell: str, cutoff: float, neg_ctrl: str, pos_ctrl: str
) -> Figure:
    """Activity against plasmid count: active oligos on the left, controls on the right."""
    tested = table["log2FoldChange"].notna()
    absent = (tested & (table["ctrl_mean"] == 0)).sum()  # have no place on a logarithmic axis
    shown = tested & (table["ctrl_mean"] > 0)
    table, active = table[shown], active[shown].to_numpy()
    x, y = table["ctrl_mean"].to_numpy(), table["log2FoldChange"].to_numpy()
    figure, axes = _figure(10, 4.6, 1, 2)
    held_out = table.get("padj_holdout", pd.Series(np.nan, table.index)).to_numpy()
    found = [(active, BLUE, f"active, adjusted p ≤ {cutoff:g}", 4, 0.35)]
    if np.isfinite(held_out).any():
        supported = active & (held_out <= cutoff)
        found = [(supported, BLUE, f"active, adjusted p ≤ {cutoff:g}, supported by the barcodes", 4, 0.35),
                 (active & ~supported, ORANGE, f"active, adjusted p ≤ {cutoff:g}, not supported", 4, 0.6)]  # fmt: skip
    groups = [
        found,
        [
            ((table["ctrl_exp"] == neg_ctrl).to_numpy(), ORANGE, f"negative: {neg_ctrl}", 9, 0.8),
            ((table["ctrl_exp"] == pos_ctrl).to_numpy(), BLUE, f"positive: {pos_ctrl}", 14, 0.9),
        ],
    ]
    for ax, highlighted in zip(axes.flat, groups):
        rest = ~np.logical_or.reduce([mask for mask, *_ in highlighted])
        ax.scatter(x[rest], y[rest], s=3, color=GREY, alpha=0.3, linewidths=0, label=f"other ({rest.sum():,})")
        for mask, color, label, size, alpha in highlighted:
            ax.scatter(x[mask], y[mask], s=size, color=color, alpha=alpha, linewidths=0,
                       label=f"{label} ({mask.sum():,})")  # fmt: skip
        ax.axhline(0, color=MUTED, linewidth=1, dashes=(6, 4))
        ax.set_xscale("log")
        _labels(ax, "mean normalised plasmid count", "log2(RNA / plasmid)")
        _legend(ax, columns=2)
    if absent:
        axes[0, 0].set_xlabel(f"mean normalised plasmid count (not shown: {absent:,} oligos without any)")
    _title(axes[0, 0], f"{cell}: active oligos", lines=2)
    _title(axes[0, 1], f"{cell}: controls", lines=2)
    return figure


def replicate_plot(normalized: np.ndarray, samples: Samples) -> Figure:
    """Pearson correlation of log counts between all replicates."""
    order = np.argsort([[PLASMID, *samples.cell_types].index(c) for c in samples.cells], kind="stable")
    correlation = np.corrcoef(np.log10(normalized[:, order] + 1), rowvar=False)
    n = len(order)
    size = max(4.5, 0.32 * n + 2)
    figure, axes = _figure(size + 0.8, size)
    ax = axes[0, 0]
    ax.grid(False)
    image = ax.imshow(correlation, cmap=BLUES, vmin=math.floor(correlation.min() * 10) / 10, vmax=1)
    names = [samples.names[i] for i in order]
    ax.set_xticks(range(n), names, rotation=90)
    ax.set_yticks(range(n), names)
    for boundary in np.flatnonzero(samples.cells[order][1:] != samples.cells[order][:-1]) + 0.5:
        ax.axhline(boundary, color="white", linewidth=2)
        ax.axvline(boundary, color="white", linewidth=2)
    if n <= 32:
        luminance = image.cmap(image.norm(correlation))[:, :, :3] @ (0.2126, 0.7152, 0.0722)
        for i in range(n):
            for j in range(n):
                ax.text(j, i, f"{correlation[i, j]:.2f}".replace("0.", "."), ha="center", va="center", fontsize=5.5,
                        color="white" if luminance[i, j] < 0.45 else INK)  # fmt: skip
    _title(ax, "Replicate correlation", "Pearson r of log10(normalised count + 1)")
    bar = figure.colorbar(image, ax=ax, shrink=0.6)
    bar.outline.set_visible(False)
    bar.ax.tick_params(colors=MUTED, labelsize=8, length=0)
    return figure


def skew_plot(table: pd.DataFrame, cell: str) -> Figure:
    """Allelic skew volcano; colour marks variants with an active allele and a significant skew, and those of them that the barcodes do not support.

    Triangles on the border are p-values of 0 and log2 skews far beyond all others, which come from alleles with
    hardly any reads.
    """
    table = table[table["Skew_logP"].notna()]
    x, y = table["Log2Skew"].to_numpy(), table["Skew_logP"].to_numpy()
    skewed = (table["Skew_logFDR_act"] >= -np.log10(SKEW_FDR)).to_numpy()
    held_out = table.get("Skew_logFDR_holdout", pd.Series(np.nan, table.index)).to_numpy()
    known = np.isfinite(held_out).any()
    doubtful = skewed & ~(held_out >= -np.log10(SKEW_FDR)) & known
    top = max(y[np.isfinite(y)].max(initial=0) * 1.1, 2)
    notable = np.abs(x[skewed | (y > 1)])
    limit = max(np.quantile(notable, 0.999) * 1.1 if len(notable) else 0, 1)
    beyond = (np.abs(x) > limit) | (y > top)
    figure, axes = _figure(5.6, 5)
    ax = axes[0, 0]
    ax.axvline(0, color=MUTED, linewidth=1, dashes=(6, 4))
    for mask, color, label, size, alpha in (
        (~skewed, GREY, "other", 4, 0.4),
        (doubtful, ORANGE, f"skewed, FDR ≤ {SKEW_FDR:g}, not supported", 9, 0.7),
        (skewed & ~doubtful, BLUE, f"skewed, FDR ≤ {SKEW_FDR:g}" + (", supported by the barcodes" if known else ""), 9, 0.7),
    ):
        if mask is doubtful and not mask.any():
            continue
        ax.scatter(x[mask & ~beyond], y[mask & ~beyond], s=size, color=color, alpha=alpha, linewidths=0,
                   label=f"{label} ({mask.sum():,})")  # fmt: skip
        ax.scatter(x[mask & beyond].clip(-limit, limit), y[mask & beyond].clip(0, top), s=22, marker="^", color=color,
                   linewidths=0, clip_on=False)  # fmt: skip
    if beyond.any():
        ax.scatter([], [], marker="^", color=MUTED, linewidths=0, label=f"beyond the axes ({beyond.sum():,})")
    ax.set_xlim(-limit, limit)
    # the square root shows both the variants around the cutoff and the most significant ones
    ax.set_yscale("function", functions=(lambda v: np.sqrt(np.maximum(v, 0)), np.square))
    ax.set_ylim(0, top)
    ax.set_yticks([t for t in (0, 1, 5, 10, 20, 50, 100, 200, 300, 500, 1000, 2000) if t <= top])
    _title(ax, f"{cell}: allelic skew", lines=2)
    _labels(ax, "log2 skew (alternative over reference)", "-log10 p (square root scale)")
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
) -> None:
    folder.mkdir(parents=True, exist_ok=True)
    normalization_plot(activity, norm, negative).savefig(folder / f"{prefix}_normalization.png")
    replicate_plot(normalized, samples).savefig(folder / f"{prefix}_replicates.png")
    for cell, (table, skew) in tables.items():
        active = is_active(table, correction, cutoff)
        figure = activity_plot(table, active, cell, cutoff, neg_ctrl, pos_ctrl)
        figure.savefig(folder / f"{prefix}_activity_{cell}.png")
        if skew is not None:
            skew_plot(skew, cell).savefig(folder / f"{prefix}_skew_{cell}.png")
