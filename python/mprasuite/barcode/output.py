"""Writing the model's tables, with the file names the rest of the pipeline expects."""

from __future__ import annotations

from pathlib import Path

import numpy as np

from .. import rcompat
from .inputs import Dataset
from .results import activity_table, skew_table
from .run import Result

METHOD = "barcode"


def write(
    outdir: Path,
    library: str,
    cell: str,
    stamp: str,
    data: Dataset,
    result: Result,
    oligos: list[str],
    correction: str = "BH",
    cutoff: float = 0.01,
    fold: float = 0.0,
    prior: dict | None = None,
) -> dict:
    """Both tables of one cell type, and what to put in the summary."""
    results = outdir / "results"
    results.mkdir(parents=True, exist_ok=True)
    activity = activity_table(data, result, oligos)
    skew = skew_table(data, result, correction, cutoff, fold, prior)
    # plain .out, as the model step writes: write_table gets its own name only when it is complete
    names = {
        "activity": results / f"{library}_{cell}_activity_{METHOD}_{stamp}.out",
        "emvar": results / f"{library}_{cell}_emVAR_{METHOD}_{stamp}.out",
    }
    for table, path in ((activity, names["activity"]), (skew, names["emvar"])):
        rcompat.write_table(path, table)

    threshold = -np.log10(cutoff)
    scores = skew[[f"A_logPadj_{correction}", f"B_logPadj_{correction}"]].to_numpy()
    active = scores >= threshold
    if fold > 0:
        active = active & (np.abs(skew[["A_log2FC", "B_log2FC"]].to_numpy()) >= fold)
    emvar = active.any(axis=1) & (skew["Skew_logFDR_act"].to_numpy() >= -np.log10(0.10))
    return {
        **result.summary,
        "files": {kind: str(path) for kind, path in names.items()},
        "oligos_tested": int(np.isfinite(result.activity_p).sum()),
        "pairs_tested": int(np.isfinite(result.skew_p).sum()),
        "skews_at_10_percent_fdr": int(np.nansum(skew["Skew_logFDR"].to_numpy() >= -np.log10(0.10))),
        "emvars": int(emvar.sum()),
    }
