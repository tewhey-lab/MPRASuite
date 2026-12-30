"""The model's estimates as the tables the rest of the pipeline reads.

The variant table carries the same column names as the shipped tests, so that `mprasuite compare-methods`,
the report and anything else downstream work on it unchanged. Four columns are deliberately absent: the
`_holdout` ones. In version 2 a hold-out is a skew recomputed from barcodes the estimate did not use, which
answers "is one barcode carrying this". The barcode model answers that inside the likelihood instead, by
giving every barcode a learned chance of sitting on the wrong oligo and a learned effect of its own, so a
dominant barcode is bounded rather than held out. Reporting its random halves under those names would
invite a comparison that does not mean the same thing, so they are named `_half0` and `_half1`.
"""

from __future__ import annotations

import numpy as np
import pandas as pd

from ..model.errors import adjusted_score, log_fdr
from ..model.skew import _VARIANT_COLUMNS, minus_log10
from .inputs import Dataset
from .run import Result

# the shipped contract, in order, without the four `_holdout` columns
SKEW_COLUMNS = [
    "Log2Skew", "Skew_SE", "skewStat", "Skew_logP", "Skew_logFDR", "Skew_logFDR_act",
]  # fmt: skip
PRIOR_COLUMNS = ["Log2Skew_shrunk", "Skew_shrunk_SE", "Skew_lfdr", "Skew_lfsr", "Skew_below25", "Skew_below50"]


def _means(data: Dataset) -> tuple[np.ndarray, np.ndarray]:
    """Mean depth-corrected plasmid and RNA count of each oligo, as the shipped tables report them."""
    dna = np.stack([np.bincount(data.oligo, data.dna[:, j], data.n) / data.dna_size[j] for j in range(data.dna.shape[1])], 1)
    rna = np.stack([np.bincount(data.oligo, data.rna[:, j], data.n) / data.rna_size[j] for j in range(data.rna.shape[1])], 1)
    return dna.mean(1), rna.mean(1)


def activity_table(data: Dataset, result: Result, oligos: list[str]) -> pd.DataFrame:
    """One row per row of the count matrix."""
    ctrl_mean, exp_mean = _means(data)
    p = result.activity_p
    return pd.DataFrame({
        "Oligo": oligos,
        "ctrl_mean": ctrl_mean,
        "exp_mean": exp_mean,
        "barcodes": np.bincount(data.oligo, minlength=data.n),
        "abundance": result.abundance,
        "log2FoldChange": result.activity,
        "lfcSE": result.activity_se,
        "pvalue": p,
        "padj": 10.0 ** -log_fdr(np.nan_to_num(p, nan=1.0)),
    })  # fmt: skip


def skew_table(
    data: Dataset,
    result: Result,
    correction: str = "BH",
    cutoff: float = 0.01,
    fold: float = 0.0,
    prior: dict | None = None,
) -> pd.DataFrame:
    """One row per pair whose two alleles were both detected, in the shipped column order."""
    pairs = data.pairs
    ok = data.testable
    ref, alt = data.ref, data.alt
    out = pairs.table.loc[ok, ["comb", *_VARIANT_COLUMNS]].reset_index(drop=True)
    out = out[["ID", "comb", *[c for c in _VARIANT_COLUMNS if c != "ID"]]]

    ctrl_mean, exp_mean = _means(data)
    activity_p = result.activity_p
    tests = float(np.isfinite(activity_p).sum())
    score = minus_log10(activity_p)
    adjusted = adjusted_score(np.nan_to_num(activity_p, nan=1.0), score)
    for allele, rows in (("A", ref), ("B", alt)):
        out[f"{allele}_Ctrl_Mean"] = ctrl_mean[rows]
        out[f"{allele}_Exp_Mean"] = exp_mean[rows]
        out[f"{allele}_log2FC"] = result.activity[rows]
        out[f"{allele}_log2FC_SE"] = result.activity_se[rows]
        out[f"{allele}_logP"] = score[rows]
        out[f"{allele}_logPadj_BH"] = adjusted[rows]
        out[f"{allele}_logPadj_BF"] = (score[rows] - np.log10(max(tests, 1.0))).clip(min=0)

    p = result.skew_p
    tested = np.isfinite(p)
    place = np.cumsum(tested) - 1
    out["Log2Skew"] = result.skew
    out["Skew_SE"] = result.skew_se
    with np.errstate(all="ignore"):
        out["skewStat"] = result.skew / result.skew_se
    out["Skew_logP"] = minus_log10(p)
    threshold = -np.log10(cutoff)
    active = (out[[f"A_logPadj_{correction}", f"B_logPadj_{correction}"]].to_numpy() >= threshold)
    if fold > 0:
        active = active & (np.abs(out[["A_log2FC", "B_log2FC"]].to_numpy()) >= fold)
    active = active.any(axis=1)
    for column, among in (("Skew_logFDR", None), ("Skew_logFDR_act", active[tested])):
        values = np.full(len(p), np.nan)
        values[tested] = log_fdr(p[tested], among)
        out[column] = values
    del place

    for name, side in result.half.items():
        out[f"Log2Skew_{name}"] = side["skew"]
        out[f"Skew_SE_{name}"] = side["skew_se"]

    # the one assumption that can hurt: alleles whose pools really differ (see docs/STATISTICS.md)
    out["plasmid_difference"] = result.abundance[alt] - result.abundance[ref]
    if prior is not None:
        for column, values in zip(PRIOR_COLUMNS, (prior["mean"], prior["sd"], prior["lfdr"],
                                                  prior["lfsr"], prior["below25"], prior["below50"])):  # fmt: skip
            out[column] = values
    return out
