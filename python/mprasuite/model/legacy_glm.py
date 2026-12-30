"""The allelic GLM of MPRAmodel.R, which the presets of earlier releases use, with or without its errors."""

from __future__ import annotations

from collections.abc import Callable

import numpy as np
import pandas as pd

from .. import deseq, rcompat
from .activity import dispersions
from .errors import log_fdr
from .inputs import PLASMID, Samples
from .skew import _LOCUS, Pairs, _active, allele_activity


def skew_design(dna: int, rna: int, design: str) -> tuple[np.ndarray, np.ndarray]:
    """Design matrix and skew contrast for columns s1_ref, s1_alt, s2_ref, ...; plasmid samples first.

    interaction  ~ material + allele + material:allele
    nested       ~ material + material:allele
    paired       ~ material + material:sample + material:allele, i.e. every sample has its own level;
                 needs as many plasmid as RNA replicates
    """
    is_rna = np.repeat([0.0, 1.0], [2 * dna, 2 * rna])
    is_alt = np.tile([0.0, 1.0], dna + rna)
    columns = [np.ones(2 * (dna + rna)), is_rna]
    if design == "interaction":
        columns += [is_alt, is_rna * is_alt]
        return np.column_stack(columns), np.array([0.0, 0.0, 0.0, 1.0])
    if design == "paired":
        if dna != rna:
            raise ValueError(f"the paired design needs equal replicate numbers, got {dna} plasmid and {rna} RNA")
        replicate = np.repeat(np.concatenate([np.arange(dna), np.arange(rna)]), 2)
        for k in range(1, dna):
            columns += [(1 - is_rna) * (replicate == k), is_rna * (replicate == k)]
    elif design != "nested":
        raise ValueError(f"unknown allelic design {design!r}")
    columns += [(1 - is_rna) * is_alt, is_rna * is_alt]
    contrast = np.zeros(len(columns))
    contrast[-2:] = -1.0, 1.0
    return np.column_stack(columns), contrast


def paired_replicates(
    samples: Samples, cell: str, detected_barcodes: np.ndarray | None, errors: bool = False
) -> tuple[np.ndarray, np.ndarray, list[str]]:
    """Columns of equally many plasmid and RNA replicates, and the names of those left out: the ones with the fewest
    detected barcodes.

    Error: plasmid replicates were ranked by the barcodes of the wrong samples. This dropped the first ones, or stopped
    the run if no earlier cell type had more replicates than the plasmid.
    """
    groups = [samples.columns(PLASMID), samples.columns(cell)]
    keep = min(len(g) for g in groups)
    dropped = []
    for i, group in enumerate(groups):
        surplus = len(group) - keep
        if surplus == 0:
            continue
        if i == 0 and errors:
            fewest = group[:surplus]
        elif detected_barcodes is None:
            raise ValueError(
                f"the paired model of this preset needs as many {PLASMID} as {cell} replicates ({len(groups[0])} and "
                f"{len(groups[1])} given). The {surplus} with the fewest detected barcodes would be left out, "
                "but --counts is an oligo-level table: pass the barcode-level .count table, or remove "
                "replicates from the condition file"
            )
        else:
            fewest = group[np.argsort(detected_barcodes[group], kind="stable")[:surplus]]
        dropped += [samples.names[j] for j in fewest]
        groups[i] = np.setdiff1d(group, fewest)
    return groups[0], groups[1], dropped


def legacy_glm_table(
    pairs: Pairs,
    activity: pd.DataFrame,
    counts: np.ndarray,
    size_factors: np.ndarray,
    dna: np.ndarray,
    rna: np.ndarray,
    *,
    design: str,
    correction: str,
    cutoff: float,
    fold: float = 0.0,
    detected_oligos: int,
    warn: Callable,
    errors: bool = False,
    threads: int = 0,
) -> tuple[pd.DataFrame, np.ndarray]:
    """Allelic skew from one fit of plasmid and RNA with a common dispersion.

    `dna` and `rna` are the columns of `counts` to use, `detected_oligos` is the number of oligos in the counts. Returns
    the table, sorted by ID, and which of its rows come from the general optimiser.

    Pairs that the earlier releases overlooked are tested by a second fit of all pairs. The others keep the results of a fit
    without them, which are those of the release: in DESeq2, every pair has some influence on the errors of all.
    """
    # error: pairs whose alleles disagree on position or allele text were dropped here, but not by the t-test
    use = np.flatnonzero(pairs.complete & pairs.same_locus)
    table = pairs.table.iloc[use]
    use = use[rcompat.order(*(table[c] for c in ("SNP", *_LOCUS, "window", "strand", "haplotype")))]
    columns = np.concatenate([dna, rna])
    model, contrast = skew_design(len(dna), len(rna), design)

    def fit(rows: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
        """log2 fold change, error, statistic and p-value in columns, and which fits did not converge."""
        matrix = np.empty((len(rows), 2 * len(columns)), dtype=counts.dtype)
        matrix[:, 0::2] = counts[pairs.ref[rows]][:, columns]
        matrix[:, 1::2] = counts[pairs.alt[rows]][:, columns]
        if design == "paired":  # the terms for the samples absorb their depth
            depth = np.ones(matrix.shape[1])
        elif not errors:
            depth = np.repeat(size_factors[columns], 2)
        elif design == "interaction":
            # error: the alleles of a sample were normalised like two samples, which subtracts the median skew from all
            depth = deseq.estimate_size_factors(matrix)
        else:  # error: nothing accounts for the depth of the samples
            depth = np.ones(matrix.shape[1])
        dispersion = dispersions(matrix, depth, model, errors=errors, warn=warn, threads=threads)
        wald = deseq.nbinom_wald_test(matrix, depth, dispersion, model, threads=threads)
        result = wald.coefficient(3) if design == "interaction" else wald.contrast(contrast)
        return np.column_stack([result.lfc, result.se, result.stat, result.pvalue]), wald.optimised

    tested, place = pairs.tests(use)
    before = ~pairs.overlooked[tested]
    result, optimised = np.empty((len(tested), 4)), np.empty(len(tested), dtype=bool)
    if before.any():
        result[before], optimised[before] = fit(tested[before])
    if not before.all():
        every, unstable = fit(tested)
        result[~before], optimised[~before] = every[~before], unstable[~before]
    if not errors:  # error: alleles without reads in plasmid or RNA had a skew, too
        known = activity["log2FoldChange"].notna().to_numpy()
        result[~(known[pairs.ref[tested]] & known[pairs.alt[tested]])] = np.nan
    lfc, se, stat, p = result.T

    number = len(pairs.tests(np.arange(len(pairs.table)))[0])
    if errors:
        # error: the Bonferroni factor included half of the detected oligos that are in no pair
        named = ~pairs.overlooked
        unmatched = detected_oligos - int((pairs.ref[named] >= 0).sum() + (pairs.alt[named] >= 0).sum())
        number = int(named.sum()) + unmatched / 2
    alleles = allele_activity(pairs, activity, number, legacy=True)
    out = pd.concat([pairs.table, alleles], axis=1).iloc[use].reset_index(drop=True)
    out.insert(0, "ID", out.pop("ID"))
    out["Log2Skew"], out["Skew_SE"], out["skewStat"] = lfc[place], se[place], stat[place]
    score = -rcompat.log10(p)
    out["Skew_logP"], out["Skew_logFDR"] = score[place], log_fdr(p)[place]
    # the cutoff itself was not significant, and the p-values went through a logarithm and back
    active = _active(alleles.iloc[tested], "BH" if errors else correction, cutoff, fold, strict=True)  # error: --correction was ignored
    out["Skew_logFDR_act"] = log_fdr(np.array([10.0**-value for value in score.tolist()]), active & ~np.isnan(p))[place]
    by_id = rcompat.order(out["ID"])
    return out.iloc[by_id].reset_index(drop=True), optimised[place][by_id]
