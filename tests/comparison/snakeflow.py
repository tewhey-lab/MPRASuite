"""MPRAsnakeflow 0.7, the pipeline of the IGVF consortium, on the inputs of MPRASuite: its files, its settings, its results.

Two settings:

igvf        Its defaults, which IGVF has used for all its libraries. Only what the structure of the reads demands is given, as in
            docs/4_examples/plasmid_example.rst of MPRAsnakeflow, which is about a library of the same construct.
comparable  As close to version 2 of MPRASuite as its options allow.
"""

from __future__ import annotations

import csv
import gzip
import os
import re
import shutil
import subprocess
from collections import Counter, defaultdict
from dataclasses import dataclass
from pathlib import Path

import numpy as np
import pandas as pd
import pipeline  # noqa: F401  finds mprasuite in the source tree
from datasets import replace_if_new

from mprasuite.model.skew import pair_alleles

VERSION = "v0.7.2"
REPOSITORY = "https://github.com/kircherlab/MPRAsnakeflow"
LINKER = "TCTAGAGGTTCGTCGACGCGATCGCAGGAGCCGCAGTG"  # between barcode and oligo in read 1
END_ADAPTER = "AACTGGCCGCTTGACG"  # start of read 2, before the oligo


def few_errors(number: int = 10) -> str:
    """CIGARs with at most this many errors (X, I, D; M is an uncalled base), none longer than ten bases, and one or two loose bases at an end.
    Nested, because intervals like {0,10} stop mawk, the awk of many systems and of the image of MPRAsnakeflow."""
    errors = ""
    for _ in range(number):
        errors = f"(([1-9]|10)[XIDM]([0-9]+=)?{errors})?"
    return f"([12]S)?([0-9]+=)?{errors}([12]S)?"


CONFIGS = {
    "igvf": """\
    linker: {linker}
    adapters:
      REV:
        five_prime: [{adapter}]
    alignment_tool:
      split_number: {split}
      tool: bbmap                      # the default, like all that is not mentioned
      configs:
        sequence_length: {length}           # to look for oligos with the same sequence
        alignment_start: 1
    configs:
      igvf: {{}}                         # min_support 3, fraction 0.75
""",
    "comparable": """\
    linker_length: {linker_length}                  # the barcode is the first 20 bases, whatever its real length
    adapters:
      REV: [{adapter_length}]
    NGmerge:
      min_overlap: 10                  # default 20
      frac_mismatches_allowed: 0.25    # default 0.1
      min_dovetailed_overlap: 35       # default 50
    alignment_tool:
      split_number: {split}
      tool: bbmap                      # tolerates errors in the oligo, as MPRASuite does
      configs:
        # like --max_error 0.05: at most ten errors, none longer than ten bases. Default: no limit
        cigar_filter_regex: "{few_errors}"
        sequence_length: {length}
        alignment_start: 1
    configs:
      comparable:
        min_support: 1                 # one read is enough; default 3
        fraction: 0.51                 # default 0.75; reads that fit no oligo well count against a barcode here, but not in MPRASuite
""",
}
FILTERS = {
    "igvf": "igvf: {}                         # bc_threshold 10, min_dna_counts 1, min_rna_counts 1",
    # With 0 instead of 1, barcodes without RNA reads stay, but then 1 is added to every count
    "comparable": "comparable: {filter: {bc_threshold: 1, min_dna_counts: 0, min_rna_counts: 0}}",
}
FEWEST_BARCODES = {"igvf": 10, "comparable": 1}


def open_text(path: str | Path):
    return gzip.open(path, "rt") if str(path).endswith(".gz") else open(path)


def clean(name: str) -> str:
    """Parentheses are not allowed in the names of oligos: "(a;b)" becomes "a;b"."""
    return re.sub(r"[()]", "", name)


def plain(name: str) -> str:
    """Nor are dots and underscores in those of libraries and cell types."""
    return re.sub(r"[_.]", "-", name)


@dataclass(frozen=True)
class Inputs:
    folder: Path
    library: str  # as MPRAsnakeflow knows it
    plasmid: list[str]  # names of the plasmid replicates
    replicates: dict[str, list[str]]  # cell type -> names of its replicates, which are 1, 2, ... in MPRAsnakeflow

    def targets(self, setting: str) -> list[str]:
        """The files that are compared. The plots and reports of MPRAsnakeflow would take most of the time."""
        x, files = self.library, [f"results/assignment/{self.library}/assignment_barcodes.{setting}.tsv.gz"]
        for cell, replicates in self.replicates.items():
            files += [f"results/experiments/{x}/reporter_experiment.{kind}.{plain(cell)}.{x}.{setting}.all.tsv.gz" for kind in ("barcode", "oligo")]
            if len(replicates) > 1:
                files.append(f"results/experiments/{x}/variants/{x}/{setting}/{plain(cell)}.variantTable.tsv.gz")
        return files


def write_inputs(folder: Path, samplesheet: Path, library: str, reference: Path, attributes: pd.DataFrame, split: int = 1) -> Inputs:
    """Design, experiment, variants, links to the reads, and a configuration for each setting, from the inputs of MPRASuite. `attributes` as the
    model reads them."""
    (folder / "fastq").mkdir(parents=True, exist_ok=True)
    oligos = _oligos(reference)
    replace_if_new(folder / "design.fa", "".join(f">{name}\n{sequence}\n" for name, sequence in oligos.items()))
    names = list(oligos)
    row_of = {ID: row for row, name in enumerate(names) for ID in name.split(";")}
    pairs = pair_alleles(attributes, np.array([row_of.get(clean(ID), -1) for ID in attributes["ID"]]))
    table = pd.DataFrame([(clean(pairs.table["ID"][i]), names[pairs.ref[i]], names[pairs.alt[i]]) for i in np.flatnonzero(pairs.complete)],
                         columns=["ID", "REF", "ALT"])  # fmt: skip
    replace_if_new(folder / "variants.tsv", table.to_csv(sep="\t", index=False))
    print(f"{len(names):,} oligos and {len(table):,} variants for MPRAsnakeflow", flush=True)

    rows = _samples(samplesheet, library)
    source = lambda path: Path(os.path.normpath(samplesheet.resolve().parent / path))
    sources = list(dict.fromkeys(source(row[column]) for row in rows for column in ("fastq_1", "fastq_2") if row.get(column)))
    times = Counter(path.name for path in sources)

    def linked(path: str) -> Path:
        """All reads must be in one folder. Files of the same name, which two sequencing runs often have, get a number."""
        origin = source(path)
        target = folder / "fastq" / (origin.name if times[origin.name] == 1 else f"{sources.index(origin) + 1}_{origin.name}")
        if not target.is_symlink() or target.readlink() != origin:
            target.unlink(missing_ok=True)
            target.symlink_to(origin)
        return target

    reads = [[linked(row[column]) for row in rows if row["step"] == "match"] for column in ("fastq_1", "fastq_2")]
    plasmid, rna = defaultdict(list), defaultdict(lambda: defaultdict(list))
    for row in rows:
        if row["step"] == "count":
            files = plasmid if row["material"] == "DNA" else rna[row["celltype"]]
            files[row["replicate"]].append(linked(row["fastq_1"]).name)
    # Every RNA replicate needs its DNA. All plasmid files belong to all of them, and are then counted once.
    dna = ";".join(name for files in plasmid.values() for name in files)
    lines = [f"{plain(cell)},{number},{dna},{';'.join(files)}\n"
             for cell, replicates in rna.items() for number, files in enumerate(replicates.values(), start=1)]  # fmt: skip
    if len(set(map(plain, rna))) < len(rna):
        raise SystemExit(f"MPRAsnakeflow cannot tell the cell types {', '.join(rna)} apart, because it allows no dots and underscores in names")
    replace_if_new(folder / "experiment.csv", "Condition,Replicate,DNA_BC_F,RNA_BC_F\n" + "".join(lines))

    name = plain(library)
    for setting, text in CONFIGS.items():
        assignment = text.format(linker=LINKER, linker_length=len(LINKER), adapter=END_ADAPTER, adapter_length=len(END_ADAPTER), split=split,
                                 length=max(map(len, oligos.values())), few_errors=few_errors())  # fmt: skip
        replace_if_new(folder / f"{setting}.yaml", f"""\
version: "{VERSION[1:4]}"
assignments:
  {name}:
    bc_length: 20
    FWD: [{", ".join(map(str, reads[0]))}]
    REV: [{", ".join(map(str, reads[1]))}]
    design_file: {folder}/design.fa
{assignment}experiments:
  {name}:
    bc_length: 20
    data_folder: {folder}/fastq
    experiment_file: {folder}/experiment.csv
    assignments:
      {name}: {{type: config, assignment_name: {name}, assignment_config: {setting}}}
    configs:
      {FILTERS[setting]}
    variants: {{map: {folder}/variants.tsv, min_barcodes: [{FEWEST_BARCODES[setting]}]}}
""")
    return Inputs(folder, name, list(plasmid), {cell: list(replicates) for cell, replicates in rna.items()})


def _oligos(reference: Path) -> dict[str, str]:
    """Name -> sequence. MPRAsnakeflow stops at oligos with the same sequence. They get one entry with the name that MPRASuite gives it, but
    without parentheses."""
    sequences, name = {}, ""
    with open_text(reference) as fh:
        for line in fh:
            if line.startswith(">"):
                name = clean(line[1:].split()[0])
                sequences[name] = []
            elif line.strip():
                sequences[name].append(line.strip())
    names = defaultdict(list)
    for name, parts in sequences.items():
        names["".join(parts).upper()].append(name)
    return {";".join(same): sequence for sequence, same in names.items()}


def _samples(samplesheet: Path, library: str) -> list[dict[str, str]]:
    """The rows of a library. Like the pipeline, this ignores a byte order mark and spaces around values."""
    with open(samplesheet, encoding="utf-8-sig", newline="") as fh:
        rows = [{key.strip(): (value or "").strip() for key, value in row.items() if key} for row in csv.DictReader(fh)]
    rows = [row for row in rows if row["library"] == library]
    if not rows:
        raise SystemExit(f"{samplesheet} has no rows for {library}")
    for row in rows:
        if row["step"] not in ("match", "count") or (row["step"] == "count" and row["material"] not in ("DNA", "RNA")):
            raise SystemExit(f"{samplesheet}: the step must be match or count, and the material of counting reads DNA or RNA: {row}")
    return rows


def fetch(folder: Path, repository: str = REPOSITORY, version: str = VERSION) -> Path:
    if not folder.exists():
        subprocess.run(["git", "clone", "--quiet", "--depth", "1", "--branch", version, repository, str(folder)], check=True)
    return folder


@dataclass(frozen=True)
class Snakemake:
    """How to run a workflow: what it may use, and where the conda environments of its rules are."""

    cores: int
    memory: int  # MB
    conda: Path
    options: tuple[str, ...] = ()

    def run(self, folder: Path, snakefile: Path, targets: list[str], *arguments: str) -> None:
        """Makes the targets, files below `folder`."""
        if not shutil.which("snakemake"):
            raise SystemExit("This needs snakemake, version 8 or later, and conda: conda create -n snakemake -c bioconda -c conda-forge snakemake")
        folder.mkdir(parents=True, exist_ok=True)
        # An active conda environment would stand before those of the rules in the search path, and they would run the wrong python
        environment = {name: value for name, value in os.environ.items() if not name.startswith("CONDA_") or name == "CONDA_PKGS_DIRS"}
        environment |= {"CONDA_SHLVL": "0", "CONDA_REGISTER_ENVS": "false", "PYTHONDONTWRITEBYTECODE": "1"}
        command = ["snakemake", *targets, "--snakefile", str(snakefile), "--cores", str(self.cores), "--resources", f"mem_mb={self.memory}",
                   "--sdm", "conda", "--conda-prefix", str(self.conda), "--rerun-incomplete", "--quiet", "rules", *arguments, *self.options]  # fmt: skip
        with open(folder / "snakemake.log", "w") as log:
            done = subprocess.run(command, cwd=folder, env=environment, stdout=log, stderr=subprocess.STDOUT, check=False)
        if done.returncode:
            raise SystemExit(f"{snakefile} failed, see {folder / 'snakemake.log'}")


def run(source: Path, inputs: Inputs, setting: str, snakemake: Snakemake) -> Path:
    """Runs MPRAsnakeflow for the files that are compared. Returns the folder of its results."""
    folder = inputs.folder / setting
    # Rules that use a single thread by default, although they take hours for a large library
    threads = {"assignment_mapping_bbmap": 10, "assignment_hybridFWDRead_get_reads_by_cutadapt": 10, "assignment_preprocessing_adapter_remove": 8}
    snakemake.run(folder, source / "workflow/Snakefile", inputs.targets(setting), "--configfile", str(inputs.folder / f"{setting}.yaml"),
                  "--set-threads", *(f"{rule}={number}" for rule, number in threads.items()))  # fmt: skip
    return folder / "results"


@dataclass(frozen=True)
class Results:
    folder: Path
    library: str
    setting: str

    def dictionary(self) -> pd.Series:
        """Barcode -> oligo."""
        path = self.folder / f"assignment/{self.library}/assignment_barcodes.{self.setting}.tsv.gz"
        return pd.read_csv(path, sep="\t", header=None, names=["barcode", "oligo"], quoting=csv.QUOTE_NONE).set_index("barcode")["oligo"]

    def counts(self, cell: str) -> pd.DataFrame:
        """By barcode: oligo_name, dna_count_1, rna_count_1, ... NaN where the barcode was left out."""
        return _read(self.counts_file(cell)).set_index("barcode")

    def counts_file(self, cell: str) -> Path:
        return self._experiment("barcode", cell)

    def activity(self, cell: str) -> pd.Series:
        """Mean over the replicates of log2 RNA over DNA, of oligos that have enough barcodes in all of them."""
        table = _read(self._experiment("oligo", cell))
        table = table[table["n_bc"] >= FEWEST_BARCODES[self.setting]]
        return table.pivot(index="oligo_name", columns="replicate", values="log2FoldChange").dropna().mean(axis=1)

    def skew(self, cell: str) -> pd.Series:
        """By ID of the reference oligo, of variants with enough barcodes for both alleles in all replicates. The numbers of barcodes in this
        table are sums over the replicates, and the skew of an allele without barcodes is 0."""
        path = self.folder / f"experiments/{self.library}/variants/{self.library}/{self.setting}/{plain(cell)}.variantTable.tsv.gz"
        if not path.exists():  # a single replicate
            return pd.Series(dtype=float)
        table, enough = _read(path), self.activity(cell).index
        return table[table["REF"].isin(enough) & table["ALT"].isin(enough)].set_index("ID")["log2FoldChange_expression"]

    def _experiment(self, kind: str, cell: str) -> Path:
        return self.folder / f"experiments/{self.library}/reporter_experiment.{kind}.{plain(cell)}.{self.library}.{self.setting}.all.tsv.gz"


def _read(path: Path) -> pd.DataFrame:
    return pd.read_csv(path, sep="\t", quoting=csv.QUOTE_NONE)
