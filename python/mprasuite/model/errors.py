"""How certain a fold change is: errors and p-values of the default model."""

from __future__ import annotations

from collections.abc import Sequence
from dataclasses import dataclass

import numpy as np
from scipy.special import gammaln, log_ndtr, ndtr, stdtr

from .. import deseq, rcompat
from .inputs import PLASMID, Barcodes, Samples

TINY = 1e-300  # p-values below this are inaccurate in double precision, or 0


# --- p-values on the log scale -----------------------------------------------------------------------


def log_fdr(p: np.ndarray, among: np.ndarray | None = None) -> np.ndarray:
    """-log10 of the BH-adjusted p-values, adjusted within the rows `among`; NaN elsewhere."""
    among = np.ones(len(p), dtype=bool) if among is None else among
    out = np.full(len(p), np.nan)
    out[among] = -rcompat.log10(deseq.p_adjust(p[among], method="BH"))
    return out


def adjusted_score(p: np.ndarray, score: np.ndarray, among: np.ndarray | None = None) -> np.ndarray:
    """-log10 of the BH-adjusted p-values. `score` is -log10(p) and decides where p is too small. Adjusted within
    the rows `among`, NaN elsewhere."""
    out = log_fdr(p, among)
    rows = np.flatnonzero(~np.isnan(out))
    rows = rows[np.argsort(-score[rows], kind="stable")]
    exact = score[rows] - np.log10(len(rows) / np.arange(1, len(rows) + 1))
    exact = np.maximum.accumulate(exact[::-1])[::-1]
    tiny = out[rows] > -np.log10(TINY)
    out[rows[tiny]] = exact[tiny]
    return out


def normal_score(z: np.ndarray) -> np.ndarray:
    """-log10 of the two-sided p-value of a normal statistic, however small."""
    return -(np.log(2) + log_ndtr(-np.abs(z))) / np.log(10)


def student_score(t: np.ndarray, df: np.ndarray) -> np.ndarray:
    """-log10 of the two-sided p-value of Student's t for large t: its density times the reach of the tail."""
    t = np.abs(t)
    density = gammaln((df + 1) / 2) - gammaln(df / 2) - np.log(df * np.pi) / 2 - (df + 1) / 2 * np.log1p(t**2 / df)
    return -(np.log(2) + density + np.log(1 / t + t / df)) / np.log(10)


def wald(lfc: np.ndarray, se: np.ndarray) -> deseq.Results:
    """Two-sided test of fold changes against 0 with the normal distribution, as in DESeq2."""
    with np.errstate(divide="ignore", invalid="ignore"):
        stat = lfc / se
    return deseq.Results(lfc, se, stat, 2 * ndtr(-np.abs(stat)))


def wald_score(result: deseq.Results) -> np.ndarray:
    """-log10 of the p-values, exact also where they are too small for double precision."""
    with np.errstate(divide="ignore"):
        score = -rcompat.log10(result.pvalue)
    tiny = result.pvalue < TINY
    score[tiny] = normal_score(result.stat[tiny])
    return score


# --- barcodes -----------------------------------------------------------------------------------------


@dataclass(frozen=True)
class Holdout:
    """What happens to the activity of each oligo, or to the skew of each variant, when its barcodes are left out one at a time."""

    se: np.ndarray  # error of the log2 fold change that these changes amount to (jackknife)
    df: np.ndarray  # its degrees of freedom; 0 if the barcodes show nothing, for example because a single one has everything
    fall: np.ndarray  # largest decrease of the log2 fold change through one barcode, at most 0
    rise: np.ndarray  # largest increase, at least 0

    def __getitem__(self, rows: np.ndarray) -> Holdout:
        return Holdout(self.se[rows], self.df[rows], self.fall[rows], self.rise[rows])

    def minus(self, other: Holdout) -> Holdout:
        """For the difference of two fold changes, each with barcodes of its own. One barcode of either is left out.

        The degrees of freedom are those of Welch and Satterthwaite, for the errors as they are and for the errors that the
        numbers of barcodes lead one to expect, whichever are fewer. A few barcodes can agree by chance: their error would then
        seem negligible, and the difference as certain as the fold change with many barcodes."""
        found, expected = (self.se**2, other.se**2), (1 / (self.df + 1), 1 / (other.df + 1))
        with np.errstate(divide="ignore", invalid="ignore"):
            df = np.minimum(*((a + b) ** 2 / (a**2 / self.df + b**2 / other.df) for a, b in (found, expected)))
        df = np.where((self.df > 0) & (other.df > 0), df, 0)
        return Holdout(np.sqrt(sum(found)), df, np.minimum(self.fall, -other.rise), np.maximum(self.rise, -other.fall))

    def left_of(self, lfc: np.ndarray) -> np.ndarray:
        """The fold change without the barcode that it depends on most: the value closest to 0, or furthest on the other side of it."""
        return lfc + np.where(lfc >= 0, self.fall, self.rise)

    def test(self, lfc: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
        """The two-sided p-value of the fold change if its error is this one (Student's t), and its -log10. NaN for a single barcode."""
        with np.errstate(divide="ignore", invalid="ignore"):
            t = lfc / self.se
            p = np.where(self.df > 0, 2 * stdtr(np.maximum(self.df, 1e-9), -np.abs(t)), np.nan)
            score = -np.log10(p)
        tiny = p < TINY
        score[tiny] = student_score(t[tiny], self.df[tiny])
        return p, score


def hold_out(barcodes: Sequence[Barcodes], normalized: np.ndarray, size_factors: np.ndarray, samples: Samples, cell: str) -> Holdout | None:
    """Leaves out every barcode of every oligo in turn, for the activity in one cell type.

    Barcodes affect the counts, and all replicates have the same ones, so that replicates cannot show how much an activity depends
    on them. The activity of an oligo is the ratio of two sums over its barcodes, RNA to DNA. This says how much the ratio changes
    without each one. A few barcodes with most of the reads count for as many as they are worth in the degrees of freedom. Barcodes that
    all have the same counts, of which there are two or three at most, say nothing about the differences between barcodes, no more than a single
    one does. None if no table has all replicates of the cell type and the DNA.
    """
    groups = [samples.columns(PLASMID), samples.columns(cell)]
    table = next((t for t in barcodes if all(samples.names[i] in t.names for g in groups for i in g)), None)
    if table is None:
        return None
    columns = [[table.names.index(samples.names[i]) for i in g] for g in groups]
    totals = [normalized[:, g].mean(axis=1) for g in groups]
    oligos = len(normalized)
    squares, number, fall, rise, *concentration = np.zeros((6, oligos))
    with np.errstate(divide="ignore", invalid="ignore"):
        for rows, counts in table.parts:
            dna, rna = (
                (counts[:, c] / size_factors[g]).mean(axis=1) / total[rows]
                for c, g, total in zip(columns, groups, totals, strict=True)
            )  # the shares of each barcode in the reads of its oligo
            change = (rna - dna) / (1 - dna)  # of the ratio without this barcode, relative to the ratio
            squares += np.bincount(rows, change**2, oligos)
            number += np.bincount(rows, (dna > 0) | (rna > 0), oligos)
            for total, share in zip(concentration, (dna, rna), strict=True):
                total += np.bincount(rows, share**2, oligos)
            np.fmin.at(fall, rows, np.log2(1 - change))
            np.fmax.at(rise, rows, np.log2(1 - change))
        se = np.sqrt(squares * (number - 1) / number) / np.log(2)
        df = 1 / np.maximum(*concentration) - 1
    known = np.isfinite(se) & (df > 1e-9) & (se > 1e-9)
    return Holdout(np.where(known, se, np.nan), np.where(known, df, 0), *(np.where(known, change, np.nan) for change in (fall, rise)))
