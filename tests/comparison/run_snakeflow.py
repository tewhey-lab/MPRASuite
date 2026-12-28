"""The same reads through MPRASuite and through MPRAsnakeflow, with the settings of IGVF and with comparable ones (snakeflow.py), and
the statistics that IGVF adds (bcalm.py).

    run_snakeflow.py --outdir /scratch/snakeflow                a simulated library with known truth: about 20 minutes with 8 CPUs, of
                                                                which most is spent on the conda environments of the first run
    run_snakeflow.py --outdir /scratch/snakeflow --library OL26 --samplesheet OL26.csv --reference oligos.fa.gz --attributes OL26.attributes
        --neg-ctrl Ctrl_neg --cores 72 --memory 300000 --split 24 --nextflow '-profile sumner,apptainer'          a real library

Needs snakemake and conda for MPRAsnakeflow, and what --nextflow asks for. Compares the dictionary, the counts of every barcode, the activity
of the oligos, the skew of the variants, and which of them are called. Writes summary.json and RESULTS.md.

Without --samplesheet, the statistics of IGVF also get the two libraries of run_methods.py in which the answer is known, and the numbers must
be those of expected_snakeflow.json; after an intended change, --accept replaces them.
"""

from __future__ import annotations

import argparse
import csv
import json
import math
import shlex
import sys
import tempfile
from pathlib import Path

import bcalm
import datasets
import numpy as np
import pandas as pd
import pipeline
import results
import snakeflow
from run_methods import EXCERPT, check, make_libraries, read_library_attributes, truth_of
from score import score
from snakeflow import clean

from mprasuite.methods.agreement import OWN, SKEW_FDR, agreement, glm_suffix, read_own, side_by_side
from mprasuite.simulate import simulate_library

HERE = Path(__file__).resolve().parent
# About 200 oligos with 100 barcodes each, sequenced as deeply as OL26: most barcodes have few reads in a replicate, or none
SIMULATED = {"seed": 24, "variants": 40, "satmut_positions": 0, "reads": 240_000, "reads_per_barcode": 12.0, "samples": "DNA:4,K562:4",
             "count_depth": 1.5, "lanes": 1, "rna_only_oligos": 0}  # fmt: skip
READS = [0, 1, 2, 4, 10, np.inf]
READ_LABELS = ["1", "2", "3-4", "5-10", "more"]


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--outdir", type=Path, required=True)
    parser.add_argument("--library", default="SIM")
    parser.add_argument("--samplesheet", type=Path, help="default: a simulated library")
    parser.add_argument("--reference", type=Path)
    parser.add_argument("--attributes", type=Path)
    parser.add_argument("--neg-ctrl", default="negCtrl", help="project of the negative controls; with --mprasuite, that of those results")
    parser.add_argument("--mprasuite", type=Path, help="results of the pipeline for these reads, <outdir>/<library>, if there are some")
    parser.add_argument("--nextflow", default="", help="more options of nextflow run, such as the profile")
    parser.add_argument("--snakeflow", type=Path, help=f"a copy of MPRAsnakeflow {snakeflow.VERSION}; default: it is downloaded")
    parser.add_argument("--quantification", type=Path, help=f"a copy of IGVF_MPRA_quantification {bcalm.VERSION}; default: it is downloaded")
    parser.add_argument("--snakemake", default="", help="more options of snakemake")
    parser.add_argument("--settings", default="igvf,comparable")
    parser.add_argument("--cores", type=int, default=8)
    parser.add_argument("--memory", type=int, default=30_000, help="MB")
    parser.add_argument("--split", type=int, default=2, help="parts of the reads that MPRAsnakeflow maps at the same time")
    parser.add_argument("--accept", action="store_true", help="make the results the new expected_snakeflow.json")
    a = parser.parse_args()
    a.outdir = a.outdir.resolve()
    a.outdir.mkdir(parents=True, exist_ok=True)

    simulated = a.samplesheet is None
    if simulated:
        a.samplesheet, a.reference, a.attributes = make_library(a.outdir / "library", a.library)
    if a.mprasuite:
        ours = a.mprasuite.resolve()
    else:
        options = ["--input", str(a.samplesheet.resolve()), "--reference", str(a.reference.resolve()), "--attributes", str(a.attributes.resolve()),
                   "--neg_ctrl", a.neg_ctrl]  # fmt: skip
        ours = pipeline.run(a.outdir / "mprasuite", a.outdir / "mprasuite/work", options, a.nextflow) / a.library
    model = json.loads((ours / f"model/{a.library}.model.json").read_text())
    attributes = read_library_attributes(a.attributes, model["options"]["neg_ctrl"])
    inputs = snakeflow.write_inputs(a.outdir / "snakeflow", a.samplesheet, a.library, a.reference, attributes, a.split)
    source = snakeflow.fetch((a.snakeflow or a.outdir / f"MPRAsnakeflow-{snakeflow.VERSION}").resolve())
    snakemake = snakeflow.Snakemake(a.cores, a.memory, a.outdir / "conda", tuple(shlex.split(a.snakemake)))
    truth = read_truth(a.outdir / "library/truth") if simulated else None
    own = Own(ours, a.library, inputs, model)
    summary, theirs = {"library": a.library, "mprasnakeflow": snakeflow.VERSION, "settings": {}}, {}
    for setting in a.settings.split(","):
        theirs[setting] = snakeflow.Results(snakeflow.run(source, inputs, setting, snakemake), inputs.library, setting)
        summary["settings"][setting] = compare(own, theirs[setting], truth)
        write(summary, a.outdir)  # after each step, because the next one can take hours
    if "igvf" in theirs:
        summary["statistics"] = statistics(a, own, theirs["igvf"], attributes, snakemake, simulated)
        write(summary, a.outdir)
    print((a.outdir / "RESULTS.md").read_text())
    return check(summary, HERE / "expected_snakeflow.json", a.accept) if simulated else 0


def write(summary: dict, outdir: Path) -> None:
    (outdir / "summary.json").write_text(json.dumps(summary, indent=1) + "\n")
    (outdir / "RESULTS.md").write_text(describe(summary))
    if summary.get("statistics", {}).get("known"):
        results.figure(summary["statistics"]["known"]).savefig(outdir / "known_answers.png", dpi=150, facecolor="white")


def make_library(folder: Path, library: str) -> tuple[Path, Path, Path]:
    """Simulated reads. Returns samplesheet, reference and attributes. Files that are there already are not written again."""
    with tempfile.TemporaryDirectory(dir=folder.parent) as new:
        simulate_library(Path(new), library_id=library, **SIMULATED)
        for file in Path(new).rglob("*"):
            target = folder / file.relative_to(new)
            if file.is_file():
                target.parent.mkdir(parents=True, exist_ok=True)
                datasets.replace_if_new(target, file.read_bytes())
    replicates = [line.split("\t") for line in (folder / "samples.tsv").read_text().splitlines()]
    rows = [(library, "match", "", "", "", f"{library}_L001_R1.fastq.gz", f"{library}_L001_R2.fastq.gz")]
    rows += [(library, "count", name, cell, material, f"counts/{name}_L001.fastq.gz", "") for name, cell, material in replicates]
    header = ("library", "step", "replicate", "celltype", "material", "fastq_1", "fastq_2")
    datasets.replace_if_new(folder / "samplesheet.csv", "".join(",".join(row) + "\n" for row in [header, *rows]))
    return folder / "samplesheet.csv", folder / f"{library}_reference.fa.gz", folder / f"{library}_attributes.tsv"


def read_truth(folder: Path) -> dict:
    barcodes = pd.read_csv(folder / "barcodes.tsv", sep="\t")
    barcodes = barcodes[(barcodes["kind"] != "homopolymer") & ~barcodes["barcode"].duplicated(keep=False)]
    return {"oligo": barcodes.set_index("barcode")["oligo"].map(snakeflow.clean),
            "activity": pd.read_csv(folder / "activity.tsv", sep="\t").set_index("ID")}  # fmt: skip


# --- comparison ------------------------------------------------------------------------------------

OTHER_TO_OWN = "MPRAsnakeflow to MPRASuite"
SAME_RULE = "the same from the barcode counts, with the same barcodes left out"


class Own:
    """What MPRASuite made of the reads, with the names of MPRAsnakeflow."""

    def __init__(self, folder: Path, library: str, inputs: snakeflow.Inputs, model: dict):
        self.folder, self.library, self.model, self.plasmid, self.replicates = folder, library, model, inputs.plasmid, inputs.replicates
        columns = {0: "barcode", 1: "oligo", 3: "reads", 4: "flag", 6: "error"}
        table = pd.read_csv(next(folder.glob("match/*.ct.parsed*")), sep="\t", header=None, usecols=list(columns), dtype=str, na_filter=False,
                            quoting=csv.QUOTE_NONE).rename(columns=columns).set_index("barcode")  # fmt: skip
        limit = json.loads((folder / f"match/{library}.match.json").read_text())["options"]["max_error"]
        one = (table["flag"] == "0") & (table["oligo"] != "*")
        good = one.copy()
        good[one] = table.loc[one, "error"].astype(float) <= limit
        self.dictionary = table.loc[good, "oligo"].map(clean)
        self.reads = table["reads"].astype(int)
        self.verdict = table["flag"].map({"0": "one oligo", "1": "several oligos", "2": "no oligo that fits well"}).where(~one | good, "no oligo that fits well")
        path = folder / f"count/{library}.count.gz"
        names = self.plasmid + [name for names in self.replicates.values() for name in names]
        counts = pd.read_csv(path if path.exists() else path.with_suffix(""), sep="\t").set_index("Barcode")
        if missing := [name for name in names if name not in counts]:
            raise SystemExit(f"{path} has no column for {', '.join(missing)} of the samplesheet")
        self.counts = counts[["Oligo", *names]].assign(Oligo=counts["Oligo"].map(clean))
        self.pairs = pd.read_csv(inputs.folder / "variants.tsv", sep="\t", dtype=str)
        self.name_of = {ID: name for name in self.counts["Oligo"].unique() for ID in name.split(";")}

    def results(self, cell: str) -> dict[str, pd.DataFrame]:
        """Estimate, error and p-value: activity by oligo of the reference, which can stand for several IDs, and skew by ID of its reference allele.
        No skew in a library without variants."""
        tables = read_own(self.folder / "model/results", self.library, cell, self.model["date"], glm_suffix(self.model))
        activity = tables["activity"]
        found = {"activity": activity.groupby(activity.index.map(lambda ID: self.name_of.get(clean(ID)))).first()}
        return found | ({"skew": tables["skew"].rename(index=clean)} if "skew" in tables and len(self.pairs) else {})

    def ratios(self, cell: str, seen_in_both: bool) -> pd.Series:
        """Mean over the replicates of log2 RNA over DNA of our counts. `seen_in_both` leaves out barcodes without reads in the plasmid or in
        the RNA replicate, as MPRAsnakeflow does by default."""
        dna, found = self.counts[self.plasmid].sum(axis=1), []
        for name in self.replicates[cell]:
            rna = self.counts[name]
            kept = (dna > 0) & (rna > 0) if seen_in_both else (dna > 0) | (rna > 0)
            found.append(log_ratio(pd.DataFrame({"dna": dna[kept], "rna": rna[kept]}).groupby(self.counts["Oligo"][kept]).sum()))
        return pd.concat(found, axis=1).dropna().mean(axis=1)


def compare(own: Own, other: snakeflow.Results, truth: dict | None) -> dict:
    dictionary = other.dictionary()
    out = {"dictionary": compare_dictionaries(own, dictionary)}
    if truth is not None:
        out["dictionary"]["truth"] = {"MPRASuite": correct(own.dictionary, truth["oligo"]), "MPRAsnakeflow": correct(dictionary, truth["oligo"])}
    out |= {"counts": {}, "activity": {}, "skew": {}}
    for cell in own.replicates:
        counts = other.counts(cell)
        out["counts"][cell] = compare_counts(own, dictionary, counts, cell)
        ours = {kind: table["estimate"] for kind, table in own.results(cell).items()}
        theirs = {"activity": other.activity(cell), "skew": other.skew(cell)}
        # Without the pseudocounts of MPRAsnakeflow, and with the barcodes that it leaves out left out of ours as well
        ratios = from_barcodes(counts), own.ratios(cell, seen_in_both=other.setting == "igvf")
        pairs = own.pairs
        same_rule = {"activity": ratios, "skew": [(x.reindex(pairs["ALT"]).to_numpy() - x.reindex(pairs["REF"])).set_axis(pairs["ID"]) for x in ratios]}
        for kind, estimate in ours.items():
            out[kind][cell] = {OTHER_TO_OWN: relation(theirs[kind], estimate), SAME_RULE: relation(*same_rule[kind])}
        if truth is not None:
            true = truth["activity"][cell]
            by_oligo = true.groupby(true.index.map(own.name_of)).first()
            true = {"activity": by_oligo, "skew": pd.Series({ID: true[ID.replace(":R:", ":A:", 1)] - true[ID] for ID in pairs["ID"]}, dtype=float)}
            for kind, estimate in ours.items():
                out[kind][cell] |= {"MPRASuite to the truth": relation(estimate, true[kind]), "MPRAsnakeflow to the truth": relation(theirs[kind], true[kind])}
    return out


def from_barcodes(counts: pd.DataFrame) -> pd.Series:
    """Mean over the replicates of log2 RNA over DNA from the barcode table of MPRAsnakeflow, computed like Own.ratios."""
    found = []
    for number in range(1, sum(c.startswith("dna_count_") for c in counts) + 1):
        columns = {f"dna_count_{number}": "dna", f"rna_count_{number}": "rna"}
        found.append(log_ratio(counts[[*columns]].rename(columns=columns).groupby(counts["oligo_name"]).sum()))
    return pd.concat(found, axis=1).dropna().mean(axis=1)


def log_ratio(sums: pd.DataFrame) -> pd.Series:
    sums = sums[(sums > 0).all(axis=1)]
    return np.log2(sums["rna"] / sums["rna"].sum()) - np.log2(sums["dna"] / sums["dna"].sum())


def statistics(a, own: Own, other: snakeflow.Results, attributes: pd.DataFrame, snakemake: snakeflow.Snakemake, known: bool) -> dict:
    """What IGVF calls on the counts of MPRAsnakeflow, next to the calls of MPRASuite; with `known`, also how much of it is right."""
    source = snakeflow.fetch((a.quantification or a.outdir / f"IGVF_MPRA_quantification-{bcalm.VERSION}").resolve(), bcalm.REPOSITORY, bcalm.VERSION)
    oligo = attributes["ID"].map(lambda ID: own.name_of.get(clean(ID)))
    controls = (attributes["ctrl_exp"] == own.model["options"]["neg_ctrl"]).groupby(oligo).any()
    variants = own.pairs if len(own.pairs) else None
    jobs = {f"{a.library}-{cell}": bcalm.Job(other.counts_file(cell), variants, controls) for cell in own.replicates}
    folder, libraries = a.outdir / "known", []
    if known:
        # The libraries of run_methods.py, which has scored the other methods on them
        libraries = make_libraries(argparse.Namespace(outdir=folder, condition=None, attributes=EXCERPT["attributes"], library="excerpt",
                                                      neg_ctrl=EXCERPT["neg_ctrl"], seed=1), EXCERPT["counts"])  # fmt: skip
        jobs |= {library.name: known_job(folder / "libraries" / library.name, library.kind, library.cell) for library in libraries}
    found = bcalm.run(source, a.outdir / "statistics", jobs, snakemake)

    out = {"workflow": bcalm.VERSION, "fdr": {"activity": own.model["options"]["cutoff"], "skew": SKEW_FDR}, "agreement": {}, "known": {}}
    for cell in own.replicates:
        ours, theirs = own.results(cell), found[f"{a.library}-{cell}"]
        out["agreement"][cell] = {}
        for kind in ours:
            index = ours[kind].index.union(theirs[kind].index)
            tests = pd.Series(range(len(index)), index)
            level = out["fdr"][kind]
            out["agreement"][cell][kind] = agreement(side_by_side({OWN: ours[kind], "IGVF": theirs[kind]}, tests, level), tests, level)
    others = json.loads((HERE / "expected.json").read_text())["known"]
    for library in libraries:
        scores = others[library.kind][library.label] | {"IGVF": score(found[library.name][library.kind], truth_of(folder, library))}
        out["known"].setdefault(library.kind, {})[library.label] = scores
    return out


def known_job(folder: Path, kind: str, cell: str) -> bcalm.Job:
    """A library with a known answer, with the counts as MPRAsnakeflow would give them to the statistics."""
    counts = folder / "mprasnakeflow.tsv.gz"
    table = bcalm.as_mprasnakeflow(folder / "counts.tsv.gz", folder / "condition.txt", cell)
    datasets.replace_if_new(counts, datasets.packed(table))
    attributes = pd.read_csv(folder / "attributes.tsv", sep="\t", dtype=str, keep_default_na=False)
    if kind == "activity":
        return bcalm.Job(counts, controls=attributes.set_index("ID")["project"] == EXCERPT["neg_ctrl"])
    ref, alt = (attributes.loc[attributes["allele"] == allele, "ID"].to_numpy() for allele in ("ref", "alt"))
    return bcalm.Job(counts, variants=pd.DataFrame({"ID": ref, "REF": ref, "ALT": alt}))


def compare_dictionaries(own: Own, theirs: pd.Series) -> dict:
    ours = own.dictionary
    both = ours.index.intersection(theirs.index)
    only_ours, only_theirs = ours.index.difference(theirs.index), theirs.index.difference(ours.index)
    reads = pd.cut(own.reads[only_ours], READS, labels=READ_LABELS).value_counts(sort=False)
    known = only_theirs.intersection(own.verdict.index)
    verdicts = own.verdict[known].value_counts().to_dict() | {"not in the dictionary": len(only_theirs) - len(known)}
    same = int((ours[both] == theirs[both]).sum())
    return {
        "barcodes": {"MPRASuite": len(ours), "MPRAsnakeflow": len(theirs)},
        "in both": len(both), "with the same oligo": same, "with another oligo": len(both) - same,
        "only in MPRASuite, by reads": {label: int(n) for label, n in reads.items()},
        "only in MPRAsnakeflow, in MPRASuite": {k: int(v) for k, v in sorted(verdicts.items())},
        "barcodes per oligo (median)": {"MPRASuite": float(ours.value_counts().median()), "MPRAsnakeflow": float(theirs.value_counts().median())},
    }  # fmt: skip


def correct(dictionary: pd.Series, truth: pd.Series) -> dict:
    """Of the barcodes that belong to one oligo, how many get it."""
    found = dictionary.reindex(truth.index)
    listed = truth != "*"  # an oligo that is not in the reference
    return {"right": _share(found[listed] == truth[listed]), "wrong": _share(found.notna() & (found != truth)), "not assigned": _share(found[listed].isna())}


def compare_counts(own: Own, dictionary: pd.Series, theirs: pd.DataFrame, cell: str) -> dict:
    """Every RNA replicate with the plasmid, for the barcodes that both dictionaries have. A barcode without a read in either is not there in any sense."""
    shared = own.counts.index.intersection(dictionary.index)
    dna, theirs = own.counts.loc[shared, own.plasmid].sum(axis=1), theirs.reindex(shared)
    with_reads = kept = equal = 0
    for number, name in enumerate(own.replicates[cell], start=1):
        rna, x = own.counts.loc[shared, name], theirs[[f"dna_count_{number}", f"rna_count_{number}"]].dropna()
        with_reads += int(((dna > 0) | (rna > 0)).sum())
        kept += len(x)
        equal += int(((x.iloc[:, 0] == dna[x.index]) & (x.iloc[:, 1] == rna[x.index])).sum())
    return {"barcodes in both": len(shared), "equal counts": _share_of(equal, kept), "left out by MPRAsnakeflow": _share_of(with_reads - kept, with_reads)}


def relation(y: pd.Series, x: pd.Series) -> dict:
    """How y depends on x, where both are known. The ratio of effects is that of the spreads, so that noise in x does not matter less than in y;
    against the truth, which has none, it is the slope."""
    both = pd.DataFrame({"x": x, "y": y}).replace([np.inf, -np.inf], np.nan).dropna()
    if len(both) < 3 or not both.std().all():
        return {"compared": len(both)}
    r = both["x"].corr(both["y"])
    return {"compared": len(both), "correlation": round(float(r), 4), "ratio of effects": round(float(both["y"].std() / both["x"].std()), 4),
            "slope": round(float(r * both["y"].std() / both["x"].std()), 4)}  # fmt: skip


def _share(mask) -> float:
    return round(float(np.mean(mask)), 4)


def _share_of(part: int, whole: int) -> float | None:
    """Rounded down, so that 1 means all of them."""
    return math.floor(1e6 * part / whole) / 1e6 if whole else None


# --- report ----------------------------------------------------------------------------------------


def describe(summary: dict) -> str:
    settings = summary["settings"]
    percent = lambda v: "–" if v is None else f"{100 * v:.1f}%"
    text = [f"# MPRASuite and MPRAsnakeflow {summary['mprasnakeflow']} on {summary['library']}\n",
            "Made with `tests/comparison/run_snakeflow.py`. `igvf`: the defaults of MPRAsnakeflow; `comparable`: as close to MPRASuite as its options allow.\n"]  # fmt: skip

    def table(header, rows):
        text.append("\n".join("| " + " | ".join(map(str, row)) + " |" for row in [header, ["---"] * len(header), *rows]) + "\n")

    text.append("## Which oligo a barcode belongs to\n")
    d = {name: result["dictionary"] for name, result in settings.items()}
    rows = [["barcodes with an oligo: MPRASuite", *(f"{x['barcodes']['MPRASuite']:,}" for x in d.values())],
            ["MPRAsnakeflow", *(f"{x['barcodes']['MPRAsnakeflow']:,}" for x in d.values())],
            ["in both", *(f"{x['in both']:,}" for x in d.values())],
            ["of these, with the same oligo", *(f"{100 * x['with the same oligo'] / x['in both']:.2f}%" for x in d.values())],
            *([f"only in MPRASuite, with {label} read{'s' * (label != '1')}", *(f"{x['only in MPRASuite, by reads'][label]:,}" for x in d.values())] for label in READ_LABELS),
            ["only in MPRAsnakeflow", *(f"{sum(x['only in MPRAsnakeflow, in MPRASuite'].values()):,}" for x in d.values())],
            ["barcodes per oligo (median): MPRASuite, MPRAsnakeflow", *("{MPRASuite:g}, {MPRAsnakeflow:g}".format(**x["barcodes per oligo (median)"]) for x in d.values())]]  # fmt: skip
    if all("truth" in x for x in d.values()):
        for name in ("MPRASuite", "MPRAsnakeflow"):
            rows.append([f"{name}: right, wrong, not assigned", *(", ".join(percent(v) for v in x["truth"][name].values()) for x in d.values())])
    table(["", *settings], rows)

    text.append("## Counts of single barcodes\n")
    rows = [[cell, label, *(percent(settings[s]["counts"][cell][label]) for s in settings)]
            for cell in next(iter(settings.values()))["counts"] for label in ("equal counts", "left out by MPRAsnakeflow")]  # fmt: skip
    table(["cell type", "", *settings], rows)

    for kind, title in (("activity", "Activity"), ("skew", "Allelic skew")):
        text.append(f"## {title}\n")
        rows = []
        for cell, relations in next(iter(settings.values()))[kind].items():
            for label in relations:
                found = [settings[s][kind][cell][label] for s in settings]
                measure = "slope" if "truth" in label else "ratio of effects"
                rows.append([cell, label, *(f"r = {x['correlation']:.3f}, {measure} {x[measure]:.2f}" if "correlation" in x else "–" for x in found)])
        table(["cell type", "", *settings], rows)
    if "statistics" in summary:
        text += describe_statistics(summary["statistics"])
    return "\n".join(text)


def describe_statistics(statistics: dict) -> list[str]:
    text = ["## Which are called\n", f"The statistics of IGVF: BCalm on the barcode counts of `igvf`, by IGVF_MPRA_quantification {statistics['workflow']}.\n"]
    rows = []
    for cell, kinds in statistics["agreement"].items():
        for kind, result in kinds.items():
            (pair,) = result["pairs"]
            rows.append([cell, results.KINDS[kind].lower(), f"{statistics['fdr'][kind]:.0%}", f"{result['tested'][OWN]:,}, {result['tested']['IGVF']:,}", f"{pair['pearson_r']:.3f}",
                         f"{pair['slope_b_to_a']:.2f}", f"{pair['called_by_both']:,}", f"{pair['only_a']:,}", f"{pair['only_b']:,}"])  # fmt: skip
    header = ["cell type", "question", "FDR", "tested by MPRASuite, by IGVF", "correlation", "ratio of effects", "called by both", "only by MPRASuite", "only by IGVF"]
    text.append(results.table(header, rows))
    if statistics["known"]:
        text += ["## Where the answer is known\n", *results.known_answers(statistics["known"])]
    return text


if __name__ == "__main__":
    sys.exit(main())
