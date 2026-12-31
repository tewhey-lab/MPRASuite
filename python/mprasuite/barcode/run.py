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
    # sqrt of the calibrated likelihood ratio, which is the z of the same test. Kept because a p-value below
    # about 1e-308 is 0 in double precision and cannot be turned back into a score: -log10(0) is infinite and
    # `minus_log10` caps it, flattening the top of the ranked list and letting the FDR come out larger than the
    # p-value it was computed from. With the statistic, `normal_score` gives the exact score however small the
    # p-value is, which is what `model/errors.wald_score` does for the shipped path.
    activity_z: np.ndarray
    skew: np.ndarray  # alt minus ref, by testable pair
    skew_se: np.ndarray
    skew_p: np.ndarray
    skew_z: np.ndarray
    skew_curve: np.ndarray  # log L of the skew, for the optional prior
    abundance: np.ndarray  # mean abundance of the barcodes of each oligo (log2)
    half: dict = field(default_factory=dict)  # the same from each random half of the barcodes
    summary: dict = field(default_factory=dict)


def without_a_summit(curve: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
    """Oligos with no likelihood at all, and oligos whose likelihood is still climbing at an end of THETA.

    `m.peak` clips the index it fits its parabola around to [1, n-2], so an oligo whose maximum is at an end
    of the grid gets that parabola extrapolated outwards: an activity that is an artefact of the edge, with
    an overstated likelihood ratio behind it. The two cases are told apart because they want different
    answers -- no curve is missing, an end of the grid is censored.
    """
    dead = ~curve.any(1)
    spot = curve.argmax(1)
    return dead, ~dead & ((spot == 0) | (spot == curve.shape[1] - 1))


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
    # Reviewed 31 December and left alone: the two halves of one oligo have a plasmid difference of exactly
    # zero, yet they are scored under the learned prior, which allows a non-zero one. That biases the
    # self-test downward in principle. Measured by rescoring this same split under a prior matched to its
    # own truth: 0.998 to 0.988 of the learned value on real OL26, because the EM puts 86% of its weight
    # below tau = 0.05 and the artefact vanishes there. It reaches 20-30% only on a library whose plasmid
    # really is unbalanced, so passing a narrow weight vector here is cheap insurance, not a correction.
    split = both(table, x, some, 2 * np.arange(n), 2 * np.arange(n) + 1)[2]
    del table

    replicates = data.replicates
    (variance_a, error_a), (variance_s, error_s) = between(
        data.dna, data.rna, data.dna_size, data.rna_size, data.oligo, n, half, ref, alt
    )
    # `between` returns NaN where it had too few oligos or pairs to measure anything. The tests then run without
    # that part of the error, as they did before it was measured at all, but the log has to say so: a library can
    # be large and still not reach the 200 it needs, and reporting that as a variance of 0.000 hid it completely.
    missing = [name for name, value in (("activity", variance_a), ("skew", variance_s)) if not np.isfinite(value)]
    if missing:
        log(
            f"between replicates: the {' and the '.join(missing)} variance could NOT be measured (too few oligos "
            "with both halves in every replicate, or too few active ones); the tests run without it, which makes "
            "them anticonservative by however much transfections really differ"
        )
    # Only what was measured: when one of the two is NaN the other is still worth printing, but the line
    # used to print both, so a run that had just said the skew could not be measured went on to report it
    # as "of the skew nan (variance nan +- nan)".
    told = [
        f"the {name}: sd {np.sqrt(value):.3f}, variance {value:.4f} +- {error:.4f}"
        for name, value, error in (("activity", variance_a, error_a), ("skew", variance_s, error_s))
        if np.isfinite(value)
    ]
    if told:
        log(f"between replicates, over {replicates} replicates -- " + "; ".join(told))
    widen_a, widen_s = (0.0 if not np.isfinite(v) else float(v) for v in (variance_a, variance_s))

    zero, factor, out = None, None, {}
    for version, curve in curves.items():
        activity, activity_se, peak = m.peak(curve)
        # An oligo whose likelihood is still climbing at the end of the THETA grid has no summit on it, and the
        # quadratic that `peak` fits around the clipped index then extrapolates: the activity it returns is an
        # artefact of the edge, not a measurement, and it comes with an overstated likelihood ratio. On a
        # seventh of OL26 this was 152 of 7,715 oligos, 2.0%; on the whole library it is 19 to 412 an oligo
        # table, 0.04% to 0.76%, piled up at the ends of the grid.
        #
        # Such an oligo is censored, not missing, so it keeps the end of the grid as its activity -- a true
        # statement, "at least this extreme" -- and loses its error, p-value and z instead. Reported as NaN
        # (which it was until a review on 31 December) it took two things with it that it should not: a pair
        # with one dead allele then showed a significant Log2Skew beside an allele log2FC of NaN, 12 such
        # calls across the six cell types of OL26, and `posterior.shrink` takes the mean of the two alleles'
        # activities, so every one of the ~500 one-sided pairs lost all six of its --prior columns. Masking
        # the p-value is enough to keep a dead oligo out of the active gate on its own: `results.py` asks
        # `A_logPadj >= threshold` first, and NaN fails that before the fold floor is ever reached.
        dead, edge = without_a_summit(curve)
        empty = dead | edge
        activity[dead] = np.nan
        activity[edge] = m.THETA[curve.argmax(1)[edge]]  # the end of the grid, not the parabola through it
        activity_se[empty] = np.nan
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
        # Reviewed 31 December and left alone: where the 2D summit is not concave `se` is NaN, and this
        # turns the widening into 1.0 -- dropping the between-replicate variance while still emitting a
        # p-value, on a row whose Skew_SE is NaN. 0 of 1,964 real OL26 pairs and 0 of 700 in a deep
        # simulation reach it, so it is latent. The fix is to NaN `skew_p` there instead of widening by 1.
        widened = pair_scale * np.nan_to_num(1 + widen_s / replicates / se2, nan=1.0, posinf=1.0)
        # The activity carries the between-replicate variance exactly as the skew below does. It used to be
        # measured, logged, written into the summary under "activity" -- and then dropped, while STATISTICS.md
        # said twice that it reaches the p-values. All barcodes of an oligo sit in every replicate, so they
        # cannot see what differs between transfections or donors; without this the activity test is
        # anticonservative, most of all for the deeply covered oligos whose barcode error is already small.
        activity_var = activity_se**2 * scale
        with np.errstate(all="ignore"):
            widened_a = np.where(activity_var > 0, scale * (1 + widen_a / replicates / activity_var), scale)
        out[version] = {
            "activity": activity,
            "activity_se": np.sqrt(activity_var + widen_a / replicates),
            "activity_p": np.where(empty, np.nan, chi2.sf(np.maximum(2 * (peak - null), 0) / widened_a, 1)),
            "activity_z": np.where(empty, np.nan, np.sqrt(np.maximum(2 * (peak - null), 0) / widened_a)),
            "skew": best,
            "skew_se": np.sqrt(se2 + widen_s / replicates),
            "skew_p": chi2.sf(ratio / widened, 1),
            "skew_z": np.sqrt(np.maximum(ratio / widened, 0)),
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
        activity_z=out["all"]["activity_z"],
        skew=out["all"]["skew"],
        skew_se=out["all"]["skew_se"],
        skew_p=out["all"]["skew_p"],
        skew_z=out["all"]["skew_z"],
        skew_curve=out["all"]["skew_curve"],
        abundance=abundance,
        half={name: out[name] for name in ("half0", "half1")},
        summary=summary,
    )
