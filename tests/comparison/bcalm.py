"""The statistics of IGVF: BCalm on the barcode counts of MPRAsnakeflow.

MPRAsnakeflow ends with counts and ratios. IGVF gets its p-values from a second workflow, IGVF_MPRA_quantification, whose scripts are run here
with its settings (config/config.yaml, workflow/rules). Every barcode in every replicate is an observation, log2 RNA over DNA, and
mpralm gives weights and tests. For activity, the null hypothesis is that an oligo lies within the central 95% of the negative controls.
"""

from __future__ import annotations

import csv
from dataclasses import dataclass
from pathlib import Path

import pandas as pd
from datasets import replace_if_new
from snakeflow import Snakemake

VERSION = "v0.0.8"
REPOSITORY = "https://github.com/kircherlab/IGVF_MPRA_quantification"
SNAKEFILE = Path(__file__).with_name("bcalm.smk")


@dataclass(frozen=True)
class Job:
    counts: Path  # barcode, oligo, and the DNA and RNA counts of each replicate, as MPRAsnakeflow writes them
    variants: pd.DataFrame | None = None  # ID, REF, ALT, to test for skew
    controls: pd.Series | None = None  # name of an oligo -> True for a negative control, to test for activity

    @property
    def kinds(self) -> list[str]:
        return [kind for kind, wanted in (("activity", self.controls), ("skew", self.variants)) if wanted is not None]


def run(source: Path, folder: Path, jobs: dict[str, Job], snakemake: Snakemake) -> dict[str, dict[str, pd.DataFrame]]:
    """Name of the job -> activity or skew -> estimate, standard error and p-value, by oligo or variant. The estimate of the activity is
    the distance from the mean of the negative controls, which is what the test is about."""
    folder.mkdir(parents=True, exist_ok=True)
    for name, job in jobs.items():
        counts, source_of_counts = folder / f"{name}.counts.tsv.gz", job.counts.resolve()
        if not counts.is_symlink() or counts.readlink() != source_of_counts:
            counts.unlink(missing_ok=True)
            counts.symlink_to(source_of_counts)
        if job.variants is not None:
            replace_if_new(folder / f"{name}.variants.tsv", job.variants[["ID", "REF", "ALT"]].to_csv(sep="\t", index=False))
        if job.controls is not None:
            # An oligo of the counts that has no label stops the script
            oligos = pd.read_csv(counts, sep="\t", usecols=[1], dtype=str, quoting=csv.QUOTE_NONE).iloc[:, 0].unique()
            control = job.controls.reindex(oligos, fill_value=False)
            if not control.any():
                raise SystemExit(f"{name}: no negative control has counts, so the activities cannot be tested")
            replace_if_new(folder / f"{name}.labels.tsv", control.map({True: "control", False: "test"}).to_csv(sep="\t", header=False))
    tables = {(name, kind): f"{name}.{kind}.tsv.gz" for name, job in jobs.items() for kind in job.kinds}
    snakemake.run(folder, SNAKEFILE, list(tables.values()), "--config", f"source={source}")
    found: dict = {name: {} for name in jobs}
    for (name, kind), file in tables.items():
        table = pd.read_csv(folder / file, sep="\t", dtype={"ID": str}).set_index("ID")
        estimate, error = table["logFC"], float("nan")
        if kind == "skew":
            error = table["logFC"] / table["t"]
        else:  # t is the distance from the range of the controls, which gives no error of the activity
            estimate = estimate - estimate[jobs[name].controls.reindex(table.index, fill_value=False)].mean()
        found[name][kind] = pd.DataFrame({"estimate": estimate, "se": error, "pvalue": table["P.Value"]})
    return found


def as_mprasnakeflow(counts: Path, condition: Path, cell: str) -> pd.DataFrame:
    """The barcode table that MPRAsnakeflow makes by default of these counts: the plasmid replicates are added up, and a barcode is left out
    of a replicate in which it has no plasmid or no RNA read."""
    kinds = dict(line.split("\t") for line in condition.read_text().splitlines())
    table = pd.read_csv(counts, sep="\t")
    dna = table[[name for name, kind in kinds.items() if kind == "DNA"]].sum(axis=1)
    out = pd.DataFrame({"barcode": table["Barcode"], "oligo_name": table["Oligo"]})
    rna = [name for name, kind in kinds.items() if kind == cell]
    for number, name in enumerate(rna, start=1):
        kept = (dna > 0) & (table[name] > 0)
        out[f"dna_count_{number}"] = dna.where(kept).astype("Int64")
        out[f"rna_count_{number}"] = table[name].where(kept).astype("Int64")
    return out[out.iloc[:, 2:].notna().any(axis=1)]
