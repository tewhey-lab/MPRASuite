"""The zero point of the activity scale and the two calibration factors of the barcode model.

Neither factor is a fudge: both are measured on the dataset being analysed, and both are reported in its
summary.

`f`, the self-test factor (:func:`inflation`). Split the barcodes of an oligo at random into two halves and
test the oligo against itself. There is no skew, so the likelihood ratios should follow a chi-square with one
degree of freedom. `f` is the ratio of the observed mean of min(LR, 10) to its chi-square expectation,
estimated separately by activity at ten knots and interpolated. It is applied to the activity test, to the
skew test and to the standard errors.

`v`, the between-replicate factor (:func:`between`). Barcodes cannot see what differs between transfections
or between donors, because every replicate gets the same barcodes. That variance is estimated from the data:
each replicate's deviation from the mean is taken in each of the two random halves of the barcodes
separately, and the product averaged -- what the two halves share is real, what they do not is barcode noise.

The code here is transcribed from the validated prototype (`methods/run_molecules.py`, `run_pairs.py`,
`run_sums.py`, `common.py`); `tests/golden/barcode` checks that it still gives what the prototype gave.
"""

from __future__ import annotations

import numpy as np
from scipy.stats import chi2

# activities at which the self-test factor is estimated; between them it is interpolated
KNOTS = np.array([-1.5, -0.5, 0.25, 1, 2, 3, 4, 5, 6.5, 8])


def center(activity: np.ndarray, width: float = 0.05) -> float:
    """The summit of the distribution of activities: the activity of an oligo without any.

    This is the same zero that the pipeline's default `--method ss` chooses.
    """
    x = activity[np.isfinite(activity) & (activity > -3) & (activity < 6)]
    grid = np.arange(-2, 3, 0.01)
    x = np.sort(x)
    density = np.array(
        [np.exp(-0.5 * ((x[np.searchsorted(x, g - 0.4) : np.searchsorted(x, g + 0.4)] - g) / width) ** 2).sum() for g in grid]
    )  # fmt: skip
    return float(grid[density.argmax()])


def inflation(lr: np.ndarray, u: np.ndarray, few: int = 300, floor: float = 0.2) -> np.ndarray:
    """How much larger the likelihood ratios of oligos tested against themselves are than they should be.

    By activity: the ratio of the means of min(LR, 10), interpolated between KNOTS (hat functions).
    A knot with fewer than `few` oligos borrows from its neighbours, reaching further out until it has
    `few` or has taken in the whole range.

    The top knots reach past the activities a real library holds: on a seventh of OL26 the ten knots had
    1229, 5676, 6044, 1620, 166, 49, 17, 3, 0 and 0 oligos. Two things follow, and both have bitten.

    Without any fallback a knot that no oligo reaches returned 0, and because the factor *divides* the test
    statistic that is an unbounded inflation of the p-value of every oligo above it -- measured at 2x to
    26x, and at the very top exactly p = 0, for the strongest elements in the library.

    Borrowing from the immediate neighbours alone is not enough either, which a review caught on 31 December
    and a run of full OL26 confirmed: with one hop, knot 8 took the three oligos of knot 7 and knot 9 copied
    knot 8, so both rested on three oligos. The mean of three draws of min(LR, 10) is a lottery -- under a
    true null roughly chi2_3 / 3, which is below 0.5 about a third of the time, and dividing by that doubles
    every statistic at the top of the activity range. On full OL26 the ten factors sit between 0.78 and 1.03
    in four cell types and jump to 1.20 and 1.29 at exactly those sparse knots in the other two, which is
    the same noise in the harmless direction. Hence the widening radius: on OL26 it pools the top knot down
    to about activity 1, where the factor is flat to within 0.05, so the cost of the smear is far below the
    cost of the lottery. `floor` stays as a backstop for a library too small to measure anything.
    """
    ok = np.isfinite(lr) & np.isfinite(u)
    x = np.clip(np.interp(u[ok], KNOTS, np.arange(len(KNOTS))), 0, len(KNOTS) - 1)
    i = np.minimum(x.astype(int), len(KNOTS) - 2)
    f = x - i
    y = np.minimum(lr[ok], 10) / chi2.expect(lambda v: np.minimum(v, 10), args=(1,))
    total, weight = np.zeros(len(KNOTS)), np.zeros(len(KNOTS))
    np.add.at(total, i, (1 - f) * y)
    np.add.at(total, i + 1, f * y)
    np.add.at(weight, i, 1 - f)
    np.add.at(weight, i + 1, f)
    total0, weight0 = total.copy(), weight.copy()
    for k in range(len(KNOTS)):
        radius = 0
        while weight[k] < few and radius < len(KNOTS):
            radius += 1
            near = [j for j in (k - radius, k + radius) if 0 <= j < len(KNOTS)]
            total[k] += total0[near].sum()
            weight[k] += weight0[near].sum()
    measured = weight > 0
    factor = np.divide(total, weight, out=np.ones(len(KNOTS)), where=measured)
    if measured.any():
        nearest = np.flatnonzero(measured)[np.abs(np.flatnonzero(measured)[:, None] - np.arange(len(KNOTS))).argmin(0)]
        factor = np.where(measured, factor, factor[nearest])
    return np.maximum(factor, floor)


def by_activity(factor: np.ndarray, u: np.ndarray) -> np.ndarray:
    """The self-test factor at each oligo's or variant's activity."""
    return np.interp(np.nan_to_num(u), KNOTS, factor)


def capped(dna: np.ndarray, rna: np.ndarray, oligo: np.ndarray, n: int, cap: float, rounds: int = 3) -> np.ndarray:
    """RNA counts with one barcode's share limited, so that a single dominant barcode cannot carry an oligo."""
    rna = rna.copy()
    full = rna.copy()
    for _ in range(rounds):
        with np.errstate(all="ignore"):
            ratio = np.bincount(oligo, rna, n) / np.bincount(oligo, dna, n)
        unit = np.median(full[full > 0])
        limit = cap * (ratio[oligo] * dna) + 3 * unit
        rna = np.minimum(full, limit)
    return rna


def between(
    dna: np.ndarray,
    rna: np.ndarray,
    dna_size: np.ndarray,
    rna_size: np.ndarray,
    oligo: np.ndarray,
    n: int,
    half: np.ndarray,
    ref: np.ndarray,
    alt: np.ndarray,
    least: int = 60,
) -> list[tuple[float, float]]:
    """Variance of the activity and of the skew between RNA replicates, beyond that of the barcodes.

    The deviations of each replicate from their mean are taken for both halves of the barcodes; what the
    halves share is real, so the mean of their product estimates it. The plasmid is the same in all
    replicates and drops out. Capped sums of the oligos with an activity above 1, because this is about
    transfections and donors, not about outlying barcodes. Returns (variance, its standard error) for the
    activity and for the skew; the barcodes cannot show this part of the error of a skew at all.
    """
    with np.errstate(all="ignore"):
        depth = (dna / dna_size).mean(1)
        replicates = rna.shape[1]
        counted = np.bincount(oligo, minlength=n)
        halves = []
        full = np.log2(np.bincount(oligo, (rna / rna_size).mean(1), n) / np.bincount(oligo, depth, n))
        full -= center(full)
        for h in (0, 1):
            w = half == h
            o, x = oligo[w], depth[w]
            halves.append(
                np.stack(
                    [
                        np.log2(
                            np.bincount(o, capped(x, (rna[w, j] / rna_size[j]).astype(float), o, n, 5.0), n)
                            / np.bincount(o, x, n)
                        )
                        for j in range(replicates)
                    ],
                    1,
                )
            )
    good = np.isfinite(halves[0]).all(1) & np.isfinite(halves[1]).all(1) & (counted >= least)
    active = (full > 1) & good
    pair = (np.fmax(full[ref], full[alt]) > 1) & good[ref] & good[alt]
    out = []
    # oligos that were never seen are NaN here; `pair` drops them straight afterwards
    with np.errstate(all="ignore"):
        both = (
            (halves[0][active], halves[1][active]),
            ((halves[0][alt] - halves[0][ref])[pair], (halves[1][alt] - halves[1][ref])[pair]),
        )
    for a, b in both:
        if len(a) < 200 or replicates < 2:
            # NaN, not 0.0: this is "could not be measured", and the caller says so. It used to return 0.0,
            # which the log then printed as `sd ... 0.000` -- a failure that reads as a measurement. It is not
            # a corner case: on a seventh of OL26 both branches took this path, because only 51% of oligos had
            # both halves finite in every replicate, leaving 186 active ones and 55 pairs against the 200 here.
            out.append((np.nan, np.nan))
            continue
        a, b = a - np.median(a, 0), b - np.median(b, 0)
        a = np.clip(a - a.mean(1, keepdims=True), -1, 1)
        b = np.clip(b - b.mean(1, keepdims=True), -1, 1)
        p = (a * b).sum(1) / (replicates - 1)
        out.append((max(float(p.mean()), 0.0), float(p.std() / np.sqrt(len(p)))))
    return out
