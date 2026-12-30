"""Allelic skew: the difference in activity between the two alleles of a variant.

Column prefixes follow MPRAmodel: A is the reference allele, B the alternative allele.
"""

from __future__ import annotations

from collections.abc import Callable
from dataclasses import dataclass

import numpy as np
import pandas as pd

from .. import deseq, rcompat
from .activity import dispersions, measured
from .errors import Holdout, adjusted_score, log_fdr, wald, wald_score
from .inputs import PLASMID, Samples

MIN_MEAN_COUNT = 10  # t-test: smallest mean normalised count, plasmid and RNA, of a testable allele
HOLDOUT_COLUMNS = ["Log2Skew_holdout", "Skew_SE_holdout", "Skew_logP_holdout", "Skew_logFDR_holdout"]
_KEY = ["SNP", "window", "strand", "haplotype"]  # one variant in one oligo context
_LOCUS = ["chr", "pos", "ref_allele", "alt_allele"]
_VARIANT_COLUMNS = ["ID", "SNP", *_LOCUS, "allele", "window", "strand", "haplotype"]


@dataclass(frozen=True)
class Pairs:
    """Variants with exactly one reference and one alternative oligo, sorted by `comb`."""

    table: pd.DataFrame  # attributes of the reference oligo, preceded by the pair's key `comb`
    ref: np.ndarray  # row of the reference oligo in the count matrix, -1 if never detected
    alt: np.ndarray
    same_locus: np.ndarray  # reference and alternative oligo agree on position and alleles
    overlooked: np.ndarray  # earlier releases left the pair out: several haplotypes have the same name
    legacy_ref: np.ndarray  # as `ref` and `alt`, in the order in which the legacy t-test ran
    legacy_alt: np.ndarray
    unpaired: int  # variant keys that do not have exactly one oligo per allele
    ambiguous: int  # of these, keys that have several oligos of an allele

    @property
    def complete(self) -> np.ndarray:
        return (self.ref >= 0) & (self.alt >= 0)

    def distinct(self, pairs: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
        """`pairs` without repetitions, and for each of them its place among these.

        Oligos of identical sequence share a row of the count matrix. Pairs of the same two rows are one pair
        under several names, often a variant and the same variant on a haplotype that turns out to be the
        reference. It is tested once, and all names get the result.
        """
        rows = np.column_stack([self.ref[pairs], self.alt[pairs]])
        _, first, place = np.unique(rows, axis=0, return_index=True, return_inverse=True)
        order = np.argsort(first)
        return pairs[first[order]], np.argsort(order)[place.reshape(-1)]

    def tests(self, pairs: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
        """As `distinct`, for the method of the earlier releases: they tested every name, so that only the pairs which they
        overlooked are without repetitions. These come last."""
        overlooked = self.overlooked[pairs]
        tested, place = list(pairs[~overlooked]), np.empty(len(pairs), dtype=int)
        place[~overlooked] = np.arange(len(tested))
        known = {}
        for i, pair in enumerate(tested):
            known.setdefault((self.ref[pair], self.alt[pair]), i)
        for i in np.flatnonzero(overlooked):
            oligos = self.ref[pairs[i]], self.alt[pairs[i]]
            if oligos not in known:
                known[oligos] = len(tested)
                tested.append(pairs[i])
            place[i] = known[oligos]
        return np.array(tested, dtype=int), place

    def touching(self, rows: np.ndarray) -> np.ndarray:
        """Pairs of which at least one oligo is among `rows`, a mask over the count matrix."""
        return ((self.ref >= 0) & rows[self.ref]) | ((self.alt >= 0) & rows[self.alt])


def pair_alleles(attributes: pd.DataFrame, rows: np.ndarray, errors: bool = False) -> Pairs:
    """Match reference and alternative oligos on SNP, window, strand and haplotype.

    `rows` gives the count matrix row of each attribute row. Keys that occur more than once per allele cannot
    be paired. This happens when a variant was tested on several haplotypes that are all called "alt". Then the
    rest of the ID, e.g. "wC:Alt_1-130-R", tells them apart.
    """
    variant = attributes["allele"].isin(["ref", "alt"]).to_numpy()
    table = attributes[variant].reset_index(drop=True)
    rows = rows[variant]
    parts = [table[c].astype(object).where(table[c].notna(), "NA").astype(str) for c in _KEY]
    table["comb"] = name = parts[0].str.cat(parts[1:], sep="_")
    shared = table.groupby("comb")["comb"].transform("size").to_numpy() > 2
    if shared.any() and not errors:  # error: these variants were left out without a word
        contexts = _contexts(table.loc[shared, "ID"], table.loc[shared, "SNP"])
        table.loc[shared, "comb"] += [f"_{context}" for context in contexts]
    size = table.groupby("comb")["comb"].transform("size").to_numpy()
    twice = size == 2
    alleles = table.groupby("comb")["allele"].transform("nunique").to_numpy()
    same_allele = twice & (alleles != 2)
    if errors and same_allele.any():
        example = table.loc[same_allele, "comb"].iloc[0]
        raise ValueError(f"{example!r} has two {table.loc[same_allele, 'allele'].iloc[0]} oligos; the earlier releases "
                         "cannot process such a table")  # fmt: skip
    paired = twice & ~same_allele
    unpaired = table.loc[~paired, "comb"].nunique()
    # several oligos of an allele, or oligos of both alleles that are left over although they have the same name
    left_over = table["allele"].where(~paired).groupby(name).transform("nunique").to_numpy() == 2
    ambiguous = name[(size > 2) | same_allele | (shared & left_over)].nunique()
    table, rows, shared = table[paired].reset_index(drop=True), rows[paired], shared[paired]

    # sorted like this, every reference oligo directly follows its alternative oligo ("alt" < "ref")
    by_column = rcompat.order(*(table[c] for c in (*_KEY, "allele")))
    is_ref = (table["allele"] == "ref").to_numpy()
    by_key = rcompat.order(table["comb"])
    ref, alt = by_key[is_ref[by_key]], by_key[~is_ref[by_key]]
    same_locus = np.ones(len(ref), dtype=bool)
    for column in _LOCUS:
        a, b = (table[column].iloc[i].reset_index(drop=True) for i in (ref, alt))
        same = ((a == b) | (a.isna() & b.isna())).fillna(False).to_numpy(dtype=bool)
        if not same.all() and not errors:
            i = int(np.argmin(same))
            raise ValueError(f"{column} differs between the two alleles of {table['comb'].iloc[ref[i]]!r}: "
                             f"{a.iloc[i]} and {b.iloc[i]}")  # fmt: skip
        same_locus &= same
    return Pairs(
        table=table.loc[ref, ["comb", *_VARIANT_COLUMNS]].reset_index(drop=True),
        ref=rows[ref],
        alt=rows[alt],
        same_locus=same_locus,
        overlooked=shared[ref],
        legacy_ref=rows[by_column[1::2]],
        legacy_alt=rows[by_column[0::2]],
        unpaired=int(unpaired),
        ambiguous=int(ambiguous),
    )


def _contexts(ids: pd.Series, snps: pd.Series) -> list[str]:
    """What the IDs say beyond variant and allele: "wC:Alt_1-130-R" for "1:100:A:G:R:wC:Alt_1-130-R"."""
    rests = (oligo.removeprefix(f"{snp}:") for oligo, snp in zip(ids, snps))
    return [rest.partition(":")[2] for rest in rests]


def _at(values: np.ndarray, rows: np.ndarray) -> np.ndarray:
    """values[rows] with NaN for row -1."""
    out = np.full(len(rows), np.nan)
    out[rows >= 0] = values[rows[rows >= 0]]
    return out


def minus_log10(p: np.ndarray) -> np.ndarray:
    """-log10(p), at least 0; p-values that underflow to 0 get the largest finite score."""
    score = -rcompat.log10(p)
    score[score < 0] = 0
    finite = np.isfinite(score)
    score[score == np.inf] = score[finite].max() if finite.any() else -np.inf
    return score


def allele_activity(pairs: Pairs, activity: pd.DataFrame, tests: float, legacy: bool) -> pd.DataFrame:
    """Activity of both alleles, side by side. `tests` is the Bonferroni factor."""
    out = {}
    score = activity["score"].to_numpy()
    adjusted = adjusted_score(activity["pvalue"].to_numpy(), score)
    for allele, rows in (("A", pairs.ref), ("B", pairs.alt)):
        value = {c: _at(activity[c].to_numpy(), rows) for c in activity.columns}
        out[f"{allele}_Ctrl_Mean"] = value["ctrl_mean"]
        out[f"{allele}_Exp_Mean"] = value["exp_mean"]
        out[f"{allele}_log2FC"] = value["log2FoldChange"]
        out[f"{allele}_log2FC_SE"] = value["lfcSE"]
        if legacy:  # legacy: 0 for alleles without a p-value, and one value for all p-values too small for R
            out[f"{allele}_logP"] = np.nan_to_num(minus_log10(value["pvalue"]), nan=0.0)
            out[f"{allele}_logPadj_BH"] = minus_log10(value["padj"])
            out[f"{allele}_logPadj_BF"] = minus_log10(value["pvalue"] * tests)
        else:
            out[f"{allele}_logP"] = _at(score, rows)
            out[f"{allele}_logPadj_BH"] = _at(adjusted, rows)
            out[f"{allele}_logPadj_BF"] = (_at(score, rows) - np.log10(tests)).clip(min=0)
    return pd.DataFrame(out)


def _active(alleles: pd.DataFrame, correction: str, cutoff: float, fold: float = 0.0, strict: bool = False) -> np.ndarray:
    """Pairs with at least one active allele; only these enter the second FDR (`Skew_logFDR_act`).

    An allele is active if its adjusted activity p-value reaches the cutoff and, where `fold` is given, its activity is
    at least that many doublings in either direction. Both conditions are asked of the same allele, as in `is_active`.
    """
    threshold = -rcompat.log10([cutoff])[0]
    scores = alleles[[f"A_logPadj_{correction}", f"B_logPadj_{correction}"]].to_numpy()
    passed = (scores > threshold) if strict else (scores >= threshold)
    if fold > 0:  # NaN fails the comparison, as it fails the one on the scores
        passed = passed & (np.abs(alleles[["A_log2FC", "B_log2FC"]].to_numpy()) >= fold)
    return passed.any(axis=1)


def ttest_table(
    pairs: Pairs,
    activity: pd.DataFrame,
    normalized: np.ndarray,
    samples: Samples,
    cell: str,
    *,
    correction: str,
    cutoff: float,
    fold: float = 0.0,
    legacy: bool,
    errors: bool = False,
) -> pd.DataFrame:
    """Paired t-test across RNA replicates on log2(RNA / mean plasmid) of the two alleles."""
    rna = normalized[:, samples.columns(cell)]
    dna_mean, rna_mean = activity["ctrl_mean"].to_numpy(), activity["exp_mean"].to_numpy()
    # error: p-values were joined to the table by position, which goes wrong when sorting by the key
    # and sorting by its parts disagree (SNP names that differ only in case)
    ref, alt = (pairs.legacy_ref, pairs.legacy_alt) if errors else (pairs.ref, pairs.alt)
    testable = np.ones(len(ref), dtype=bool)
    for rows in (ref, alt):
        for mean in (dna_mean, rna_mean):
            testable &= np.nan_to_num(_at(mean, rows)) >= MIN_MEAN_COUNT

    def ratios(rows: np.ndarray) -> np.ndarray:
        values = rna[rows]
        return rcompat.log2(np.where(values == 0, 1.0, values) / dna_mean[rows][:, None])

    p = np.full(len(ref), np.nan)
    p[testable] = deseq.paired_t_test(ratios(ref[testable]), ratios(alt[testable]))[1]

    everything = np.arange(len(p))
    tested, place = pairs.tests(everything) if legacy else pairs.distinct(everything)
    alleles = allele_activity(pairs, activity, len(tested), legacy)
    out = pd.concat([pairs.table, alleles], axis=1)
    out["Log2Skew"] = out["B_log2FC"] - out["A_log2FC"]
    out["LogSkew_SE"] = np.sqrt(out["A_log2FC_SE"] ** 2 + out["B_log2FC_SE"] ** 2)
    out["Skew_logP"] = -rcompat.log10(p)
    if legacy:  # legacy: an untested variant looked like one without skew
        out["Skew_logP"] = out["Skew_logP"].fillna(0.0)
    active = _active(alleles, correction, cutoff, fold) & ~np.isnan(p)
    out["Skew_logFDR"] = log_fdr(p[tested])[place]
    out["Skew_logFDR_act"] = log_fdr(p[tested], active[tested])[place]
    return out


def glm_table(
    pairs: Pairs,
    activity: pd.DataFrame,
    counts: np.ndarray,
    size_factors: np.ndarray,
    samples: Samples,
    cell: str,
    *,
    paired: bool,
    holdout: Holdout | None = None,
    correction: str,
    cutoff: float,
    fold: float = 0.0,
    warn: Callable,
    threads: int = 0,
) -> tuple[pd.DataFrame, np.ndarray]:
    """Allelic skew: the difference between the activities of the two alleles. Its error comes from negative binomial GLMs of
    the reads of both alleles, one for the plasmid and one for the RNA, each with a dispersion of its own.

    `paired` gives every replicate its own level in these, because both alleles were measured in it. It is used for the error only: if an
    allele has no reads in some replicates, the skew of such a model is far from the difference of the activities. Every allele has its own
    barcodes, which all replicates share. `holdout` says how much the activity of each oligo depends on single ones. For the skew, this goes to
    columns of its own and does not change the test. Returns the table, sorted by ID, and which of its rows come from the
    general optimiser because a regression did not converge. Skew is NaN if an allele lacks reads in plasmid or RNA.
    """
    allowed = measured(counts, samples, cell)
    rows = np.flatnonzero(pairs.complete & allowed[pairs.ref] & allowed[pairs.alt])
    tested, names = pairs.distinct(rows)
    place = np.full(len(pairs.table), -1)
    place[rows] = names
    if not len(tested):
        warn("no variant is tested, because none has reads in plasmid and RNA for both alleles")

    # Plasmid replicates vary less than RNA replicates. One dispersion for both, as in a single fit of all samples,
    # underestimates the error of the RNA wherever there are more plasmid than RNA replicates.
    fits = []
    for columns in (samples.columns(PLASMID), samples.columns(cell)):
        reads = np.empty((len(tested), 2 * len(columns)), dtype=counts.dtype)
        reads[:, 0::2], reads[:, 1::2] = (counts[oligo[tested]][:, columns] for oligo in (pairs.ref, pairs.alt))
        fits.append(_allele_effect(reads, np.repeat(size_factors[columns], 2), paired, warn, threads))
    (plasmid, plasmid_optimised), (rna, rna_optimised) = fits
    fold_change = activity["log2FoldChange"].to_numpy()
    # a square root is the same on every machine, unlike np.hypot
    result = wald(fold_change[pairs.alt[tested]] - fold_change[pairs.ref[tested]], np.sqrt(rna.se**2 + plasmid.se**2))
    score, left = wald_score(result), [np.full(len(tested), np.nan)] * len(HOLDOUT_COLUMNS)
    if holdout is not None:
        both = holdout[pairs.alt[tested]].minus(holdout[pairs.ref[tested]])
        p, holdout_score = both.test(result.lfc)
        # Among all tested variants, not only those with an active allele. An allele counts as active more easily if chance has raised it, and then
        # it also differs from the other one: among variants with a single active allele, small p-values are too frequent
        left = [both.left_of(result.lfc), both.se, holdout_score, adjusted_score(p, holdout_score)]

    alleles = allele_activity(pairs, activity, len(pairs.distinct(np.arange(len(pairs.table)))[0]), legacy=False)
    active = _active(alleles.iloc[tested], correction, cutoff, fold)
    out = pd.concat([pairs.table, alleles], axis=1)
    out.insert(0, "ID", out.pop("ID"))
    for column, values in (
        ("Log2Skew", result.lfc),
        ("Skew_SE", result.se),
        ("skewStat", result.stat),
        ("Skew_logP", score),
        ("Skew_logFDR", adjusted_score(result.pvalue, score)),
        ("Skew_logFDR_act", adjusted_score(result.pvalue, score, active)),
        *zip(HOLDOUT_COLUMNS, left, strict=True),
    ):
        out[column] = _at(values, place)
    optimised = np.isin(place, np.flatnonzero(plasmid_optimised | rna_optimised))
    by_id = rcompat.order(out["ID"])
    return out.iloc[by_id].reset_index(drop=True), optimised[by_id]


def _allele_effect(
    reads: np.ndarray, depth: np.ndarray, paired: bool, warn: Callable, threads: int
) -> tuple[deseq.Results, np.ndarray]:
    """Alternative over reference allele in one kind of sample. Columns are s1_ref, s1_alt, s2_ref, ..."""
    if not len(reads):
        return deseq.Results(*np.empty((4, 0))), np.empty(0, dtype=bool)
    replicates = len(depth) // 2
    levels = np.repeat(np.eye(replicates), 2, axis=0)[:, 1 if paired else replicates :]
    design = np.column_stack([np.ones(2 * replicates), levels, np.tile([0.0, 1.0], replicates)])
    dispersion = dispersions(reads, depth, design, errors=False, warn=warn, threads=threads)
    fit = deseq.nbinom_wald_test(reads, depth, dispersion, design, threads=threads)
    return fit.coefficient(design.shape[1] - 1), fit.optimised
