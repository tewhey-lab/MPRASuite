"""Normalisation between cell types and oligo activity: log2 fold change of RNA over plasmid."""

from __future__ import annotations

from collections.abc import Callable, Mapping
from dataclasses import dataclass

import numpy as np
import pandas as pd
from scipy.optimize import brentq

from .. import deseq, rcompat
from .errors import Holdout, wald, wald_score
from .inputs import ACTIVITY_COLUMNS, HOLDOUT_COLUMNS, PLASMID, Samples

# Dispersion given to oligos without a single RNA read in a cell type, for which none can be
# estimated. The value is MPRAmodel's: large, so that such an oligo is never called on its plasmid counts.
UNKNOWN_DISPERSION = 10.0
OUTLIER_PVALUE = 0.001  # method "ro": oligos below this do not contribute to the size factors


@dataclass(frozen=True)
class Normalization:
    baseline: np.ndarray  # median-of-ratios size factors
    size_factors: np.ndarray  # as used by all later fits
    offsets: dict[str, float]  # factor applied to the size factors of a cell type
    log2fc: dict[str, np.ndarray]  # per cell type, before normalisation
    unstable: np.ndarray  # oligos with a fit that fell back to the general optimiser


def activity_design(samples: Samples) -> np.ndarray:
    """~ cell type, with plasmid as the reference level."""
    columns = [samples.cells == cell for cell in samples.cell_types]
    return np.column_stack([np.ones(len(samples.names)), *columns]).astype(np.float64)


def _groups(samples: Samples, cell: str) -> np.ndarray:
    """The two groups of samples that the fold change of a cell type compares."""
    return np.isin(samples.cells, (PLASMID, cell))


def measured(counts: np.ndarray, samples: Samples, cell: str) -> np.ndarray:
    """Oligos with reads in both plasmid and RNA. Without either there is no fold change."""
    return counts[:, samples.columns(PLASMID)].any(axis=1) & counts[:, samples.columns(cell)].any(axis=1)


def dispersions(
    counts: np.ndarray, size_factors: np.ndarray, design: np.ndarray, *, errors: bool, warn: Callable, threads: int = 0
) -> np.ndarray:
    """Dispersion of every row of the counts, pulled towards the trend over the mean count.

    A few oligos may not be enough to draw that trend as a curve. Then it is a constant, and `warn` is called.
    """
    try:
        return deseq.estimate_dispersions(counts, size_factors, design, threads=threads).final
    except ValueError as exc:
        if errors:  # error: DESeq2 stopped the run here
            raise
        warn(f"{exc}. The average dispersion of all {len(counts)} was used as the trend")
        return deseq.estimate_dispersions(counts, size_factors, design, fit_type="mean", threads=threads).final


def _own_dispersion(counts: np.ndarray, size_factors: np.ndarray, **options) -> np.ndarray:
    """Dispersion of every oligo among samples of one kind."""
    dispersion = dispersions(counts, size_factors, np.ones((counts.shape[1], 1)), **options)
    return np.where(np.isnan(dispersion), UNKNOWN_DISPERSION, dispersion)


def separate_fits(counts: np.ndarray, size_factors: np.ndarray, samples: Samples, cell: str, **options) -> tuple[deseq.Results, np.ndarray]:
    """Activity in one cell type: the difference between the log2 mean count of the RNA and that of the DNA, and the test of whether it is 0.

    Each comes from a fit of its own with a dispersion of its own, because RNA varies more than plasmid, and genomic DNA more than both. The
    variances of the two add up. Also returns for which oligos a regression did not converge."""
    levels = []
    for columns in (samples.columns(cell), samples.columns(PLASMID)):
        own, depth = counts[:, columns], size_factors[columns]
        fit = deseq.nbinom_wald_test(own, depth, _own_dispersion(own, depth, **options), np.ones((len(columns), 1)), threads=options["threads"])
        levels.append((fit.coefficient(0), fit.optimised))
    (rna, rna_optimised), (dna, dna_optimised) = levels
    # a square root is the same on every machine, unlike np.hypot
    return wald(rna.lfc - dna.lfc, np.sqrt(rna.se**2 + dna.se**2)), rna_optimised | dna_optimised


def is_active(activity: pd.DataFrame, correction: str, cutoff: float, fold: float = 0.0) -> pd.Series:
    """Oligos with an adjusted p-value up to the cutoff and, if `fold` is given, an activity of at least that many
    doublings in either direction.

    The p-value alone answers "is this different from zero at all", which hundreds of barcodes can resolve for a change
    of 15%: in the libraries measured it calls 0.4% to 55% of the negative controls active. A floor of one (two-fold)
    leaves 0.0% to 6.1% of them, and takes the positive controls called from a median of 93% to 84%. `fold` of 0 turns it off,
    which is what every preset of an earlier release does.
    """
    p = activity["pvalue"]
    passed = (activity["padj"] if correction == "BH" else p * p.notna().sum()) <= cutoff
    return passed & (activity["log2FoldChange"].abs() >= fold) if fold > 0 else passed


def is_holdout_supported(activity: pd.DataFrame, correction: str, cutoff: float) -> pd.Series:
    """Oligos whose leave-one-barcode-out p-value reaches the activity cutoff under `correction`."""
    p = activity.get("pvalue_holdout", pd.Series(np.nan, index=activity.index))
    if correction == "BF":
        return (p * p.notna().sum()) <= cutoff
    return activity.get("padj_holdout", pd.Series(np.nan, index=activity.index)) <= cutoff


def density_bandwidth(x: np.ndarray) -> float:
    """R's default bandwidth of a kernel density (bw.nrd0)."""
    quartiles = np.percentile(x, [25, 75])
    deviation = np.std(x, ddof=1)
    return 0.9 * (min(deviation, (quartiles[1] - quartiles[0]) / 1.34) or deviation or 1.0) * len(x) ** -0.2


def density_summit(x: np.ndarray) -> float:
    """Location of the highest peak of a Gaussian kernel density with R's default bandwidth.

    The peak is located on a grid whose step is a fixed fraction of the bandwidth and then solved for
    exactly. R's density() stretches 512 points over the range of the data instead, so that a single
    extreme fold change shifts the answer; here it only adds empty grid points.
    """
    x = np.asarray(x, dtype=np.float64)
    x = x[np.isfinite(x)]
    if len(x) < 2:
        raise ValueError(f"cannot locate the summit of the log2 fold changes of {len(x)} oligo(s)")
    bandwidth = density_bandwidth(x)
    if not (np.isfinite(bandwidth) and bandwidth > 0):
        return float(np.median(x))
    step = bandwidth / 8
    lo_val, hi_val = float(x.min()), float(x.max())
    if hi_val == lo_val:
        return lo_val
    max_bins = 1_000_000
    grid_x = x
    if (hi_val - lo_val) / step > max_bins:
        q01, q99 = np.percentile(x, [1, 99])
        inliers = x[(x >= q01 - 4 * bandwidth) & (x <= q99 + 4 * bandwidth)]
        if len(inliers) >= 2 and (inliers.max() - inliers.min()) / step <= max_bins:
            lo_val, grid_x = float(inliers.min()), inliers
        else:
            candidates = np.unique(np.quantile(x, np.linspace(0, 1, 2048)))
            start = float(candidates[np.argmax([np.exp(-0.5 * ((x - c) / bandwidth) ** 2).sum() for c in candidates])])
            grid_x = None
    if grid_x is not None:
        bins = np.bincount(np.rint((grid_x - lo_val) / step).astype(np.int64))
        kernel = np.exp(-0.5 * (np.arange(-40, 41) / 8) ** 2)
        start = lo_val + (np.argmax(np.convolve(bins, kernel)) - 40) * step

    def slope(m: float) -> float:  # derivative of the density, up to a positive constant
        d = x - m
        return float(np.sum(d * np.exp(-0.5 * (d / bandwidth) ** 2)))

    low, high = start - step, start + step
    for _ in range(1000):
        if slope(low) > 0:
            break
        low -= step
    for _ in range(1000):
        if slope(high) < 0:
            break
        high += step
    if not (slope(low) > 0 and slope(high) < 0):
        return float(start)
    return float(brentq(slope, low, high, xtol=1e-13))


def normalize(
    counts: np.ndarray,
    samples: Samples,
    negative: np.ndarray,
    annotated: np.ndarray,
    *,
    method: str = "ss",
    legacy: bool = False,
    errors: bool = False,
    recorded: Mapping[str, float] | None = None,
    skip: tuple[str, ...] = (),
    warn: Callable,
    threads: int = 0,
) -> Normalization:
    """Size factors that make cell types comparable.

    method: ss   shift each cell type so that the summit of its log2 fold changes is at 0
            ssn  the same, using negative controls only
            ro   median of ratios over oligos that are not differential in any cell type
            nc   median of ratios over negative controls
            mn   median of ratios over all oligos
    `negative` marks the negative control oligos, `annotated` those with attributes. `recorded` gives, for some
    cell types, the factor of an earlier run to use instead of computing the summit shift (ss and ssn). Cell
    types in `skip` are fitted but not normalised, which is how the earlier releases treated excluded cell types.
    """
    baseline = deseq.estimate_size_factors(counts)
    options = {"errors": errors, "warn": warn, "threads": threads}
    if legacy:  # legacy: one fit of all samples, with one dispersion for plasmid and RNA
        design = activity_design(samples)
        fit = deseq.nbinom_wald_test(counts, baseline, dispersions(counts, baseline, design, **options), design, threads=threads)

    size_factors = baseline.copy()
    offsets, log2fc = {}, {}
    unchanged, unstable = np.ones(len(counts), dtype=bool), np.zeros(len(counts), dtype=bool)
    for column, cell in enumerate(samples.cell_types, start=1):
        if cell in skip:
            continue
        if legacy:
            result, optimised = fit.coefficient(column, samples=_groups(samples, cell)), fit.optimised
        else:
            result, optimised = separate_fits(counts, baseline, samples, cell, **options)
        unstable |= optimised
        log2fc[cell] = result.lfc
        not_outlier = np.nan_to_num(result.pvalue) > OUTLIER_PVALUE
        # error: only the last cell type decided which oligos are outliers
        unchanged = not_outlier if errors else unchanged & not_outlier
        if method not in ("ss", "ssn"):
            continue
        if recorded and cell in recorded:
            offsets[cell] = float(recorded[cell])
        else:
            use = np.isfinite(result.lfc) & (negative if method == "ssn" else True)
            if legacy:
                # legacy: includes fits that did not converge, on a grid stretched by the most extreme one,
                # and the fold change of 0 that stands for oligos without counts in both groups
                summit = deseq.density_mode(result.lfc[use])
            else:
                summit = density_summit(result.lfc[use & ~optimised & measured(counts, samples, cell)])
            offsets[cell] = float(2.0**summit)
        size_factors[samples.columns(cell)] *= offsets[cell]

    if method == "ro":
        # error: oligos without attributes were left out here, though not with the other methods
        size_factors = deseq.estimate_size_factors(counts[unchanged & annotated if errors else unchanged])
    elif method == "nc":
        size_factors = deseq.estimate_size_factors(counts[negative])
    return Normalization(baseline, size_factors, offsets, log2fc, unstable)


def fit_activity(
    counts: np.ndarray,
    normalized: np.ndarray,
    samples: Samples,
    size_factors: np.ndarray,
    cell: str,
    *,
    holdout: Holdout | None = None,
    legacy: bool,
    errors: bool = False,
    warn: Callable,
    threads: int = 0,
) -> tuple[pd.DataFrame, np.ndarray]:
    """Activity of every oligo in one cell type, and which oligos' fits did not converge. The additional column
    `score` is -log10 of the p-value, exact also where that is 0.

    All oligos get the test of `separate_fits`. `holdout` says how much their activity depends on single barcodes. It goes to columns of its own
    and does not change the test.
    """
    rna, dna = samples.columns(cell), samples.columns(PLASMID)
    options = {"errors": errors, "warn": warn, "threads": threads}
    if legacy:
        # legacy: the dispersion came from the RNA replicates alone and was used for the DNA, too, in a fit of all cell types together
        dispersion = _own_dispersion(counts[:, rna], size_factors[rna], **options)
        fit = deseq.nbinom_wald_test(counts, size_factors, dispersion, activity_design(samples), threads=threads)
        result, optimised = fit.coefficient(samples.cell_types.index(cell) + 1, samples=_groups(samples, cell)), fit.optimised
    else:
        result, optimised = separate_fits(counts, size_factors, samples, cell, **options)
    if not errors:
        # error: a fold change of thousands, depending on where the optimiser stopped, or of 1
        undefined = ~measured(counts, samples, cell)
        for values in (result.lfc, result.se, result.stat, result.pvalue):
            values[undefined] = np.nan
    values = (
        rcompat.row_means(counts[:, dna]),
        rcompat.row_means(normalized[:, dna]),
        rcompat.row_means(normalized[:, rna]),
        result.lfc,
        result.se,
        result.stat,
        result.pvalue,
        deseq.p_adjust(result.pvalue, method="BH"),
    )
    table = pd.DataFrame(dict(zip(ACTIVITY_COLUMNS, values, strict=True)))
    if not legacy:
        found = [np.nan] * len(HOLDOUT_COLUMNS)
        if holdout is not None:
            p = holdout.test(result.lfc)[0]
            found = [holdout.left_of(result.lfc), np.where(np.isnan(result.lfc), np.nan, holdout.se), p, deseq.p_adjust(p, method="BH")]
        table = table.assign(**dict(zip(HOLDOUT_COLUMNS, found, strict=True)))
    return table.assign(score=wald_score(result)), optimised
