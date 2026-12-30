"""Activity of every oligo and skew of every variant, from the likelihood of each barcode.

Both alleles of a variant are fitted together, and the likelihood of each allele is kept over its activity
AND the abundance of its barcodes, rather than maximised over the abundance first. The two abundances get a
joint prior whose width is learned from the plasmid counts of all variants, which is what buys most of the
precision: the two alleles of a variant are nearly equally abundant in the pool, and a ratio of RNA to
plasmid throws that knowledge away.

    skew = log2 theta_alt - log2 theta_ref   at the maximum of the joint likelihood
    LR   = 2 log( maximum / maximum constrained to theta_alt = theta_ref )
    p    = P( chi-square with 1 d.f. > LR / (f v) )

with `f` and `v` the two factors of `calibrate.py`, both measured on this dataset.

Transcribed from `methods/run_pairs.py` of the validated prototype. The benchmark in the documentation is
only valid while the arithmetic here matches it, so `tests/golden/barcode` compares the two.
"""

from __future__ import annotations

from dataclasses import dataclass, field

import numpy as np
from scipy.stats import chi2

from . import molecules as m
from . import pairs as q
from .calibrate import KNOTS, between, by_activity, center, inflation
from .inputs import Dataset

MOST = 56  # points of THETA apart over which the curve of a skew is kept, for the optional prior
SUPPORTED = 40  # barcodes an oligo needs before its self-test counts towards the calibration


@dataclass
class Result:
    """Everything the model has to say about one cell type."""

    activity: np.ndarray  # log2, relative to the zero point, by count matrix row
    activity_se: np.ndarray
    activity_p: np.ndarray
    skew: np.ndarray  # alt minus ref, by testable pair
    skew_se: np.ndarray
    skew_p: np.ndarray
    skew_curve: np.ndarray  # log L of the skew, for the optional prior
    abundance: np.ndarray  # mean abundance of the barcodes of each oligo (log2)
    half: dict = field(default_factory=dict)  # the same from each random half of the barcodes
    summary: dict = field(default_factory=dict)


def analyse(data: Dataset, dna: m.Dna, rna: m.Rna, seed: int = 1, log=print) -> Result:
    """Fit every oligo and every pair, and calibrate the tests on the dataset itself."""
    n = data.n
    ref, alt = data.ref, data.alt
    counted = np.bincount(data.oligo, minlength=n)
    rng = np.random.default_rng(seed)
    half = rng.integers(0, 2, len(data.oligo), dtype=np.int8)

    def tables(label: np.ndarray, size: int):
        by = np.argsort(label, kind="stable")
        return q.tables(
            dna, rna, data.dna[by], data.rna[by], label[by], size,
            kind=None if data.kind is None else data.kind[by],
        )  # fmt: skip

    state: dict = {}

    def both(table, x, some, a, b):
        best, se, ratio, curve = q._pairs(
            table, table, x, x, a.astype(np.int64), b.astype(np.int64),
            dna.spread, q.TAU, state["weight"], state["prior"], MOST,
        )  # fmt: skip
        bad = ~(some[a] & some[b])
        best[bad] = se[bad] = ratio[bad] = np.nan
        curve[bad] = 0
        return best, se, ratio, curve

    curves, skews = {}, {}

    # every barcode: the estimates that are reported
    table, x, top, error, some = tables(data.oligo, n)
    one = q.single(table, x, dna.spread)
    one[~some] = 0
    abundance = np.where(some, top, np.nan)
    state["weight"] = q.difference(top, error, ref, alt, dna.spread)
    spread_of_difference = float(np.sqrt((state["weight"] * q.TAU**2).sum()))
    log(
        f"spread of the abundance of the oligos {dna.spread:.3f}; "
        f"difference of two alleles: sd {spread_of_difference:.3f}"
    )
    from .posterior import activity_prior  # a cheap EM over the curves, needed by the pair kernel

    p = activity_prior(one)
    state["prior"] = np.interp(np.arange(2 * len(m.THETA)) / 2, np.arange(len(m.THETA)), p)
    skews["all"] = both(table, x, some, ref, alt)
    curves["all"] = one
    del table

    # two random halves of the barcodes: an oligo against itself gives the self-test factor
    table, x, top, error, some = tables(data.oligo.astype(np.int64) * 2 + half, 2 * n)
    one = q.single(table, x, dna.spread)
    one[~some] = 0
    for name, i in (("half0", 0), ("half1", 1)):
        skews[name] = both(table, x, some, 2 * ref + i, 2 * alt + i)
        curves[name] = one[i::2]
    split = both(table, x, some, 2 * np.arange(n), 2 * np.arange(n) + 1)[2]
    del table

    replicates = data.replicates
    (variance_a, _), (variance_s, error_s) = between(
        data.dna, data.rna, data.dna_size, data.rna_size, data.oligo, n, half, ref, alt
    )
    log(
        f"between replicates: sd of the activity {np.sqrt(variance_a):.3f}, of the skew "
        f"{np.sqrt(variance_s):.3f} (variance {variance_s:.4f} +- {error_s:.4f}, {replicates} replicates)"
    )

    zero, factor, out = None, None, {}
    for version, curve in curves.items():
        activity, activity_se, peak = m.peak(curve)
        empty = ~curve.any(1)
        activity[empty] = activity_se[empty] = np.nan
        if zero is None:
            zero = center(activity)
            factor = inflation(np.where(counted >= SUPPORTED, split, np.nan), activity - zero)
            log(f"zero point {zero:.3f}; inflation by activity {dict(zip(KNOTS.tolist(), factor.round(2).tolist()))}")
        # the likelihood at the zero point, interpolated: the null of the activity test
        at = (zero - m.THETA[0]) * m.H
        i = int(np.clip(round(at), 1, curve.shape[1] - 2))
        f = at - i
        null = curve[:, i] + 0.5 * f * (curve[:, i + 1] - curve[:, i - 1]) + 0.5 * f * f * (
            curve[:, i + 1] - 2 * curve[:, i] + curve[:, i - 1]
        )
        activity = activity - zero
        scale = by_activity(factor, activity)
        best, se, ratio, shape = skews[version]
        pair_scale = by_activity(factor, np.fmax(activity[ref], activity[alt]))
        se2 = se**2 * pair_scale
        widened = pair_scale * np.nan_to_num(1 + variance_s / replicates / se2, nan=1.0, posinf=1.0)
        out[version] = {
            "activity": activity,
            "activity_se": activity_se * np.sqrt(scale),
            "activity_p": np.where(empty, np.nan, chi2.sf(np.maximum(2 * (peak - null), 0) / scale, 1)),
            "skew": best,
            "skew_se": np.sqrt(se2 + variance_s / replicates),
            "skew_p": chi2.sf(ratio / widened, 1),
            "skew_curve": shape / widened[:, None].astype(np.float32),
        }

    self_test = chi2.sf(split / by_activity(factor, out["all"]["activity"]), 1)
    supported = counted >= SUPPORTED
    summary = {
        "zero_point": float(zero),
        "self_test_factor": {float(k): float(v) for k, v in zip(KNOTS, factor)},
        "abundance_difference_sd": spread_of_difference,
        "between_replicate_variance": {
            "activity": float(variance_a),
            "skew": float(variance_s),
            "skew_se": float(error_s),
            "replicates": int(replicates),
        },
        "oligos": int(n),
        "barcodes": len(data.oligo),
        "pairs": len(ref),
        "dictionary_hits": float(data.dictionary_hits),
        "self_test_p_below_05": float(np.nanmean(self_test[supported] < 0.05)),
        "self_test_p_below_01": float(np.nanmean(self_test[supported] < 0.01)),
        "halves_activity_sd": float(np.nanstd(out["half0"]["activity"] - out["half1"]["activity"])),
        "halves_skew_sd": float(np.nanstd(out["half0"]["skew"] - out["half1"]["skew"])),
    }
    log(
        f"half against half: sd of the activity {summary['halves_activity_sd']:.3f}, of the skew "
        f"{summary['halves_skew_sd']:.3f}; an oligo against itself p<0.05 "
        f"{summary['self_test_p_below_05']:.4f}, p<0.01 {summary['self_test_p_below_01']:.4f}"
    )
    return Result(
        activity=out["all"]["activity"],
        activity_se=out["all"]["activity_se"],
        activity_p=out["all"]["activity_p"],
        skew=out["all"]["skew"],
        skew_se=out["all"]["skew_se"],
        skew_p=out["all"]["skew_p"],
        skew_curve=out["all"]["skew_curve"],
        abundance=abundance,
        half={name: out[name] for name in ("half0", "half1")},
        summary=summary,
    )
