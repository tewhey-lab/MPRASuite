"""Compare MPRAmodel with mpralm and MPRAnalyze: on a library as it is, where the answer is known, and where nothing is to be found (datasets.py).

    run_methods.py --outdir /scratch/methods                       with the excerpt of OL26 in this folder: about five minutes
    run_methods.py --outdir /scratch/methods --library OL26 --counts K562=ENCFF118YOD.tsv,HepG2=ENCFF933XSH.tsv --attributes OL26.attributes
        --neg-ctrl Ctrl_neg --nextflow '-profile sumner,apptainer'                                      with a whole library

The pipeline itself runs the methods, so that this also tests `--mpralm` and `--mpranalyze`. Writes summary.json, RESULTS.md and two figures.
With the excerpt, the numbers must be those of expected.json; after an intended change, --accept replaces them.
"""

from __future__ import annotations

import argparse
import csv
import json
import math
import sys
from dataclasses import dataclass, fields
from pathlib import Path

import datasets
import numpy as np
import pandas as pd
import pipeline
import results
from results import NOBODY, OLD, SUPPORTED, TOGETHER, UNSUPPORTED, V2
from score import HIGH_PIP, direction, enrichment, repeats, score

from mprasuite.methods import agreement, read_table
from mprasuite.methods.agreement import ACTIVITY, OTHERS, SKEW, SKEW_FDR, glm_suffix, read_other, read_own
from mprasuite.model.inputs import member_ids, read_attributes
from mprasuite.model.skew import pair_alleles

HERE = Path(__file__).resolve().parent
EXCERPT = {"counts": {"K562": HERE / "excerpt.counts.tsv.gz"}, "attributes": HERE / "excerpt.attributes.tsv.gz", "neg_ctrl": "Ctrl_neg"}
# Name in the results -> options of the pipeline. The other methods run once, next to the first.
MODELS = {V2: ["--mpralm", "--mpranalyze"], OLD: ["--preset", "encode-2022-12"]}


@dataclass(frozen=True)
class Known:
    """A library with a known answer."""

    name: str
    kind: str  # skew or activity
    cell: str
    label: str  # in the results


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--outdir", type=Path, required=True)
    parser.add_argument("--counts", help="CELL=FILE,... barcode counts of each cell type; default: the excerpt of OL26")
    parser.add_argument("--library", help="name of the library in the results; needed with --counts")
    parser.add_argument("--condition", type=Path, help="replicate and cell type of each column; default: those called plasmid... are DNA")
    parser.add_argument("--attributes", type=Path)
    parser.add_argument("--neg-ctrl", help="project of the negative controls in the attributes")
    parser.add_argument("--pip", type=Path, 
                        help="table with the columns SNP, as in the attributes, and PIP: do the methods call variants with a high PIP more often? With a third column, effect: do their skews have its direction?")
    parser.add_argument("--nextflow", default="", help="more options of nextflow run, such as the profile")
    parser.add_argument("--seed", type=int, default=1)
    parser.add_argument("--accept", action="store_true", help="make the results the new expected.json")
    a = parser.parse_args()
    a.outdir = a.outdir.resolve()
    excerpt = a.counts is None
    if excerpt:
        a.library, counts, a.attributes, a.neg_ctrl = "excerpt", *EXCERPT.values()
    elif not (a.library and a.attributes and a.neg_ctrl):
        parser.error("--counts needs --library, --attributes and --neg-ctrl")
    else:
        counts = {cell: Path(path).resolve() for cell, path in (item.split("=") for item in a.counts.split(","))}

    if a.pip:
        library_variants(a)  # a wrong table is found before the run
    known = make_libraries(a, counts, fewer=2 if excerpt else None)
    for number, (name, options) in enumerate(MODELS.items(), start=1):
        print(f"{name}: ", end="")
        options = ["--libraries", str(a.outdir / "libraries.csv"), "--neg_ctrl", a.neg_ctrl, "--plots", "false", *options]
        pipeline.run(a.outdir / "runs" / str(number), a.outdir / "work", options, a.nextflow)
    comparisons = {cell: compared(a, cell) for cell in counts}
    summary = {"library": a.library, "seed": a.seed, "known": known_answers(a.outdir, known), "fdr": next(iter(comparisons.values()))["fdr"],
               "agreement": {cell: found["cell_types"][cell] for cell, found in comparisons.items()},
               "emvars": {cell: emvars(a, cell) for cell in counts}, "without skew": {cell: without_skew(a, cell) for cell in counts}, "windows": {cell: other_windows(a, cell) for cell in counts}}  # fmt: skip
    if a.pip:
        summary |= genetics(a, list(counts))
    (a.outdir / "summary.json").write_text(json.dumps(summary, indent=1) + "\n")
    results.write(summary, a.outdir)
    print((a.outdir / "RESULTS.md").read_text())
    return check(summary, HERE / "expected.json", a.accept) if excerpt else 0


def read_library_attributes(path: Path, neg_ctrl: str) -> pd.DataFrame:
    """The attributes as MPRASuite reads them. Without negative controls, MPRAnalyze and the statistics of IGVF would call nothing and not say why."""
    table = read_attributes(path, neg_ctrl, "", "", legacy=False, errors=False)
    if not (table["ctrl_exp"] == neg_ctrl).any():
        raise SystemExit(f"no oligo in {path} has the project {neg_ctrl!r}, the negative controls. The projects are "
                         f"{', '.join(sorted(set(table['project'])))}. Give the right one with --neg-ctrl")  # fmt: skip
    return table


def make_libraries(a, counts: dict[str, Path], fewer: int | None = None) -> list[Known]:
    """Writes the libraries with a known answer and the table of libraries for the pipeline. With `fewer`, also one with this many replicates."""
    a.outdir.mkdir(parents=True, exist_ok=True)
    attributes = read_library_attributes(a.attributes, a.neg_ctrl)
    made, rows = [], []
    for cell, path in counts.items():
        replicates = pd.read_csv(path, sep="\t", nrows=0).columns[2:]
        if a.condition:
            kinds = dict(line.split("\t") for line in a.condition.read_text().splitlines())
        else:
            kinds = {r: "DNA" if r.startswith("plasmid") else cell for r in replicates}
        condition = a.outdir / f"condition_{cell}.txt"
        datasets.replace_if_new(condition, "".join(f"{r}\t{kinds[r]}\n" for r in replicates if kinds.get(r) in ("DNA", cell)))
        rows.append((f"{a.library}-{cell}", path, condition, a.attributes.resolve()))
        reads = datasets.read(path, condition, cell)
        wanted = [("skew", datasets.with_skew, reads, ""), ("activity", datasets.with_activity, reads, "")]
        if fewer:
            wanted.append(("skew", datasets.with_skew, reads.first(fewer), f", {fewer} replicates"))
        for kind, make, some, note in wanted:
            library = Known(f"{kind}-{cell}" + (f"-{fewer}" if note else ""), kind, cell, cell + note)
            folder = a.outdir / "libraries" / library.name
            datasets.write(make(np.random.default_rng(a.seed), some), folder, cell, a.neg_ctrl)
            made.append(library)
            rows.append((library.name, *(folder / file for file in ("counts.tsv.gz", "condition.txt", "attributes.tsv"))))
        folder = a.outdir / "libraries" / f"shuffled-{cell}"
        folder.mkdir(parents=True, exist_ok=True)
        without_skew = datasets.shuffled(np.random.default_rng(a.seed), path, pairs_of(attributes, path))
        datasets.replace_if_new(folder / "counts.tsv.gz", datasets.packed(without_skew))
        rows.append((folder.name, folder / "counts.tsv.gz", condition, a.attributes.resolve()))
    with open(a.outdir / "libraries.csv", "w", newline="") as fh:
        csv.writer(fh, lineterminator="\n").writerows([("library", "counts", "condition", "attributes"), *rows])
    return made


def pairs_of(attributes: pd.DataFrame, counts: Path) -> list[tuple[str, str]]:
    """The two oligos of every variant, by the names in the count table, where oligos of identical sequence are one."""
    names = pd.read_csv(counts, sep="\t", usecols=[1], dtype=str).iloc[:, 0].unique()
    row = {ID: i for i, name in enumerate(names) for ID in member_ids(name)}
    pairs = pair_alleles(attributes, np.array([row.get(ID, -1) for ID in attributes["ID"]]))
    return [(names[ref], names[alt]) for ref, alt in zip(pairs.ref[pairs.complete], pairs.alt[pairs.complete])]


def folder_of(outdir: Path, model: str) -> Path:
    return outdir / "runs" / str(list(MODELS).index(model) + 1)


def results_of(outdir: Path, library: str, kind: str, cell: str) -> dict[str, pd.DataFrame]:
    """Estimate, error and p-value of every method, by ID."""
    found = {}
    for model in MODELS:
        folder = folder_of(outdir, model) / "results" / library
        suffix = glm_suffix(json.loads((folder / f"model/{library}.model.json").read_text()))
        table = read_own(folder / "model/results", library, cell, pipeline.DATE, suffix)[kind]
        found[model] = table[["estimate", "se", "pvalue"]]
        if model == V2:
            found[SUPPORTED] = table.drop(columns="fdr_holdout")
    folder = folder_of(outdir, V2) / "results" / library / "methods"
    question = {"activity": ACTIVITY, "skew": SKEW}[kind]
    return found | {name: read_other(folder, library, cell, method, question) for method, name in OTHERS.items()}


def known_answers(outdir: Path, libraries: list[Known]) -> dict:
    """{kind: {cell type: {method: score}}}

    Activity is scored twice, and both belong in the record because they answer different questions. By the FDR alone,
    which is each method's own test and is what tells you whether that test is honest. And with the floor on the fold
    change that `mprasuite model` is shipped with, asked of *every* method alike rather than of the model only, which
    is what the calls look like in practice. The floor is not part of any test, so it enters only the three measures
    about calling; `score` keeps it out of the rest."""
    scores = {}
    for library in libraries:
        found = results_of(outdir, library.name, library.kind, library.cell)
        truth = truth_of(outdir, library)
        cells = scores.setdefault(library.kind, {})
        cells[library.label] = {method: score(result, truth) for method, result in found.items()}
        floor = floor_of(outdir, library.name) if library.kind == "activity" else 0.0
        if floor > 0:
            label = f"{library.label}, {2 ** floor:g}-fold floor on every method"
            cells[label] = {method: score(result, truth, fold=floor) for method, result in found.items()}
    return scores


def floor_of(outdir: Path, library: str) -> float:
    """The |log2 fold change| the model asked of an active oligo, which the preset of this run decided."""
    folder = folder_of(outdir, V2) / "results" / library / "model"
    options = json.loads((folder / f"{library}.model.json").read_text())["options"]
    return float(options.get("activity_fold") or 0.0)


def truth_of(outdir: Path, library: Known) -> pd.Series:
    return pd.read_csv(outdir / "libraries" / library.name / "truth.tsv", sep="\t").set_index("ID")["truth"]


def compared(a, cell: str) -> dict:
    """What `mprasuite compare-methods` says about the library as it is."""
    library = f"{a.library}-{cell}"
    folder = folder_of(a.outdir, next(iter(MODELS))) / "results" / library / "methods"
    return json.loads((folder / f"{library}.methods.json").read_text())


@dataclass(frozen=True)
class Skews:
    """Of a library in one cell type, one row for each variant and window, and one column for each method."""

    fdr: pd.DataFrame  # among the variants with an active allele, NaN for the others: up to SKEW_FDR it is an emVar
    p: pd.DataFrame
    log2: pd.DataFrame
    holdout: pd.DataFrame  # p-value and FDR of version 2, over all variants; what has an FDR up to SKEW_FDR is supported by the barcodes
    alleles: pd.DataFrame  # mean activity and mean plasmid reads of the two

    def called(self) -> pd.DataFrame:
        """The emVars of each method, and those of version 2 that the barcodes support."""
        called = self.fdr <= SKEW_FDR
        called.insert(1, SUPPORTED, called[V2] & (self.holdout["fdr"] <= SKEW_FDR))
        return called

    def rank(self) -> pd.DataFrame:
        """The p-values, in whose order each method calls; larger than 1 for variants without an active allele. With the support of the barcodes it is the larger one of the two."""
        rank = self.p.where(self.fdr.notna(), 2).fillna(2)
        rank.insert(1, SUPPORTED, np.maximum(rank[V2], self.holdout["p"].fillna(1)))
        return rank


def skews_of(a, library: str, cell: str) -> Skews:
    table = read_table(folder_of(a.outdir, V2) / f"results/{library}/methods/{library}_{cell}_skew_methods.tsv").set_index("ID")
    columns, own = {V2: agreement.OWN}, {}
    for model in MODELS:
        folder = folder_of(a.outdir, model) / "results" / library / "model"
        suffix = glm_suffix(json.loads((folder / f"{library}.model.json").read_text()))
        own[model] = read_table(folder / f"results/{library}_{cell}_{suffix}_{pipeline.DATE}.out").set_index("ID").reindex(table.index)
        if model != V2:  # the columns that the other methods have already
            old, columns[model] = own[model], model
            table[f"{model}_p"], table[f"{model}_FDR_act"], table[f"{model}_log2"] = 10 ** -old["Skew_logP"], 10 ** -old["Skew_logFDR_act"], old["Log2Skew"]
    columns |= {name: name for name in OTHERS.values() if f"{name}_FDR_act" in table}
    fdr, p, log2 = (pd.DataFrame({name: table[f"{column}_{what}"] for name, column in columns.items()}) for what in ("FDR_act", "p", "log2"))
    alleles = {name: own[V2][[f"A_{column}", f"B_{column}"]].mean(axis=1, skipna=False) for name, column in (("activity", "log2FC"), ("plasmid", "Ctrl_Mean"))}
    return Skews(fdr, p, log2, pd.DataFrame({"p": table[f"{agreement.OWN}_p_holdout"], "fdr": table[f"{agreement.OWN}_FDR_holdout"]}), pd.DataFrame(alleles))


def emvars(a, cell: str) -> dict[str, dict]:
    """The number of emVars that each method calls in the library as it is, and how many of these the barcodes support."""
    skews = skews_of(a, f"{a.library}-{cell}", cell)
    return agreement.emvars(skews.fdr, skews.holdout["fdr"])


def without_skew(a, cell: str) -> dict[str, dict]:
    """How many emVars has the library as it is, and how many are as significant after shuffling the barcodes between the alleles? There is no skew then, so
    these are false. Their share is an upper limit for that of the false calls, because in the library not every variant is without a skew. The same for lists as long as
    that with the support of the barcodes."""
    real, shuffled = (skews_of(a, f"{name}-{cell}", cell) for name in (a.library, "shuffled"))
    called, again = real.called(), as_significant(real, shuffled)
    length, ranks, null = int(called[SUPPORTED].sum()), real.rank(), shuffled.rank()
    return {method: {"called": int(called[method].sum()), "without skew": int(again[method].sum()),
                     "in equal lists": int((null[method] <= min(ranks[method].nsmallest(length).max(), 1)).sum())} for method in called}  # fmt: skip


def as_significant(real: Skews, shuffled: Skews) -> pd.DataFrame:
    """Which variants of the shuffled library have an active allele, and a p-value as small as those that are called in the library as it is?"""
    called = real.fdr <= SKEW_FDR
    again = pd.DataFrame({method: shuffled.fdr[method].notna() & (shuffled.p[method] <= real.p[method][called[method]].max()) for method in called})
    limit = real.holdout["p"][real.holdout["fdr"] <= SKEW_FDR].max()
    again.insert(1, SUPPORTED, again[V2] & (shuffled.holdout["p"] <= limit))
    return again


@dataclass(frozen=True)
class Calls:
    """What genetics judges, one row for each test: which are called by each method, the p-values, the skews, the variant, and a group of tests in the same cell type
    with about the same activity and number of plasmid reads."""

    called: pd.DataFrame
    rank: pd.DataFrame
    skew: pd.DataFrame
    variant: pd.Series
    strata: pd.Series

    @staticmethod
    def of(called: pd.DataFrame, skews: Skews, snp: pd.Series, cell: str) -> Calls:
        extra = {UNSUPPORTED: called[V2] & ~called[SUPPORTED], NOBODY: skews.fdr[V2].notna() & ~called.any(axis=1)}
        called = called.assign(**extra)[[V2, SUPPORTED, UNSUPPORTED, *skews.fdr.columns.drop(V2), NOBODY]]
        bins = [pd.qcut(skews.alleles[column], number, labels=False, duplicates="drop").astype(str) for column, number in (("activity", 20), ("plasmid", 5))]
        return Calls(called, skews.rank(), skews.log2.assign(**dict.fromkeys((SUPPORTED, UNSUPPORTED, NOBODY), skews.log2[V2])),
                     pd.Series(skews.fdr.index.map(snp), skews.fdr.index), cell + " " + bins[0] + " " + bins[1])  # fmt: skip

    @staticmethod
    def together(parts: list[Calls]) -> Calls:
        return Calls(*(pd.concat([getattr(part, field.name) for part in parts], ignore_index=True) for field in fields(Calls)))


def genetics(a, cells: list[str]) -> dict:
    """The library as it is again, and what is known about its variants from other experiments: does each method call those with a high PIP more often than those with
    a low one, and do the skews have the direction of their effect? In all cell types together, and in each. The first question also for the shuffled library, where every
    call is wrong, so that the ratio should be 1."""
    snp = library_variants(a)
    table = pd.read_csv(a.pip, sep="\t")
    pip = table.groupby("SNP")["PIP"].max()
    real, null = {}, {}
    for cell in cells:
        skews, shuffled = (skews_of(a, f"{name}-{cell}", cell) for name in (a.library, "shuffled"))
        real[cell], null[cell] = Calls.of(skews.called(), skews, snp, cell), Calls.of(as_significant(skews, shuffled), shuffled, snp, cell)
    real, null = ({TOGETHER: Calls.together(list(calls.values()))} | calls for calls in (real, null))
    enriched = {name: enrichment(calls.called.drop(columns=NOBODY), calls.variant, pip, calls.strata, like=SUPPORTED) for name, calls in real.items()}
    for name, calls in null.items():
        for level, found in enrichment(calls.called.drop(columns=NOBODY), calls.variant, pip, calls.strata, like=SUPPORTED).items():
            for method, ratios in found["methods"].items():
                enriched[name][level]["methods"][method]["without skew"] = ratios["matched"]
    results = {"pip": enriched}
    if "effect" in table:
        effect = table.dropna(subset="effect").sort_values("PIP", ascending=False, kind="stable").drop_duplicates("SNP").set_index("SNP")["effect"]
        results["direction"] = {name: direction(calls.called, calls.rank, calls.skew, calls.variant, pip, effect, like=SUPPORTED) for name, calls in real.items()}
    return results


def library_variants(a) -> pd.Series:
    """The variant of each oligo, by ID. Ends the run if the table given with --pip has other names."""
    snp = read_library_attributes(a.attributes, a.neg_ctrl).drop_duplicates("ID").set_index("ID")["SNP"]
    known = pd.read_csv(a.pip, sep="\t")
    if missing := {"SNP", "PIP"} - set(known):
        raise SystemExit(f"{a.pip} has no column {' and '.join(sorted(missing))}")
    if not known["SNP"][known["PIP"] >= min(HIGH_PIP)].isin(snp).any():
        raise SystemExit(f"no variant of the library has a PIP of {min(HIGH_PIP)} or more in {a.pip}. The names there look like {known['SNP'].iloc[0]}, "
                         f"those in {a.attributes} like {snp[snp != 'NA'].iloc[0]}")  # fmt: skip
    return snp


def other_windows(a, cell: str) -> dict | None:
    """The library as it is again, without planted effects: do calls repeat in the other windows of a variant?"""
    attributes = read_library_attributes(a.attributes, a.neg_ctrl).set_index("ID")
    variant = attributes["SNP"] + " " + attributes["strand"] + " " + attributes["haplotype"]
    return repeats(results_of(a.outdir, f"{a.library}-{cell}", "skew", cell), variant, like=SUPPORTED)


# --- comparison with the accepted results ------------------------------------------------------------


def check(summary: dict, accepted: Path, accept: bool) -> int:
    """The exit status: 1 if the numbers are not those of the file `accepted`, which `accept` replaces."""
    if accept:
        accepted.write_text(json.dumps(summary, indent=1) + "\n")
        return 0
    different = list(differences(json.loads(accepted.read_text()), summary))
    print("\n".join(different) or f"All numbers are those of {accepted.name}.")
    return 1 if different else 0


EXACT = {"equal counts"}  # both pipelines count the same reads; there is no reason for a difference


def differences(expected, found, path: str = ""):
    """Values that differ: shares and effects, which are small numbers, by more than 0.02; larger ones by more than 5%, and more than 2."""
    if isinstance(expected, dict) and isinstance(found, dict):
        for key in expected.keys() | found.keys():
            if key not in expected or key not in found:
                yield f"{path}/{key}: only {'found' if key in found else 'expected'}"
            else:
                yield from differences(expected[key], found[key], f"{path}/{key}")
        return
    if isinstance(expected, list) and isinstance(found, list) and len(expected) == len(found):
        for i, (x, y) in enumerate(zip(expected, found)):
            yield from differences(x, y, f"{path}/{i}")
        return
    numbers = [isinstance(x, (int, float)) and not isinstance(x, bool) and math.isfinite(x) for x in (expected, found)]
    if all(numbers):
        small = isinstance(expected, float) and abs(expected) < 10
        limit = 0 if path.rsplit("/", 1)[-1] in EXACT else 0.02 if small else max(2, 0.05 * abs(expected))
        same = abs(expected - found) <= limit
    else:
        same = expected == found
    if not same:
        yield f"{path}: expected {expected}, found {found}"


if __name__ == "__main__":
    sys.exit(main())
