#!/usr/bin/env python3
"""Reproduce released ENCODE results and compare them with the release.

    run_encode.py --truth DIR --outdir DIR                       every step of the four experiments, and the model step of OL41 and OL42
    run_encode.py ... --steps model --experiments ENCSR274WZF    a subset
    run_encode.py ... --barcode-prefix GAT                       check only 1/64 of each dictionary, but exactly
    run_encode.py ... --slurm                                    one SLURM job per step and library

--truth is the directory filled by fetch.py. Each step starts from released files, so a failure points at
one step:

    dictionary   dGFP reads + reference                          -> barcode-oligo dictionary
    counts       barcode reads + the released dictionary         -> count table of the cell type
    model        the released count tables of all cell types     -> activity and variant effect

One model run covers every cell type of a library, so the other cell types are compared as well.

Written to --outdir: summary.json, summary.md, reports/*.json (the full comparisons) and the results.

Verdicts. `reproduces`: meets the criterion in docs/DESIGN.md. `like a rerun`, for dictionaries: all
differences are at barcodes from reads without a linker. The old code gave such a read the linker position
of the read before it, and its FLASH2 wrote reads in the order in which its threads finished, so a rerun of
the old code differs at the same barcodes. `match --order-dependent` lists them. Everything else `differs`.
Exit status: 0 if no file differs, 1 if any does, 2 if any could not be made or compared.
"""

from __future__ import annotations

import argparse
import json
import shlex
import subprocess
import sys
import time
from concurrent.futures import ThreadPoolExecutor
from dataclasses import dataclass
from datetime import date
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path[:0] = [str(HERE), str(HERE.parent / "golden" / "pipeline")]

from fetch import read_manifest
from harness import CommandFailed, cpu_model, find_output, mprasuite

from mprasuite import __version__
from mprasuite.compare import CompareError, compare_files, read_table


@dataclass(frozen=True)
class Library:
    negative: str              # names of the control groups in the `project` attribute
    positive: str
    cells: tuple[str, ...]     # cell types of the original count table, in its order
    lanes: tuple[tuple[str, str], ...]  # read 1 and read 2 files in the order they were concatenated; none: only the model step is checked
    satmut: bool = False
    # some cell types have more replicates than the plasmid library: the paired model then leaves out those with
    # the fewest barcodes, so it needs the counts by barcode
    model_by_barcode: bool = False
    variants: str = "emVAR_glm"  # part of the names of the tables of variant effects
    rtol: float = 1e-9  # largest relative difference between two numbers


LIBRARIES = {
    "OL26": Library("Ctrl_neg", "Ctrl_exp", ("A549", "GM12878", "HepG2", "K562", "SKNSH"),
                    (("ENCFF547REB", "ENCFF262JZC"), ("ENCFF345JSM", "ENCFF471KMV"), ("ENCFF244GMO", "ENCFF697XCU"),
                     ("ENCFF716CZA", "ENCFF211JQR"))),
    # the order of the two OL31 lanes was not recorded
    "OL31": Library("ctrl_neg", "ctrl_pos", ("A549", "GM12878", "HepG2", "K562", "SKNSH"),
                    (("ENCFF722XBK", "ENCFF174BVC"), ("ENCFF462XMD", "ENCFF985ZYD")), model_by_barcode=True, variants="DE_ase"),
    "OL50": Library("ctrl_neg-Yu-ORF", "ctrl_pos", ("HepG2", "K562"), (("ENCFF902WKN", "ENCFF773QGC"),), satmut=True),
    # The model step only. One skew of OL41 SK-N-SH comes from a fit that failed, and moves the FDR of eleven others by up to 4e-5.
    # The order of the cell types is that of the original runs; another one changes the eighth digit of the activities.
    "OL41": Library("ctrl_neg", "ctrl_pos", ("SKNSH",), (), variants="DE_ase", rtol=1e-4),
    "OL41B": Library("ctrl_neg", "ctrl_pos", ("HCT116", "HepG2"), (), variants="DE_ase"),
    "OL42": Library("ctrl_neg", "ctrl_pos", ("HCT116", "HepG2", "SKNSH"), (), variants="DE_ase"),
}
EXPERIMENTS = {"ENCSR753ZRI": ("OL31", "K562"), "ENCSR274WZF": ("OL26", "K562"), "ENCSR811QES": ("OL26", "HepG2"),
               "ENCSR909JVP": ("OL50", "K562"), "ENCSR386XIB": ("OL41", "SKNSH"), "ENCSR554UKK": ("OL41B", "HepG2"),
               "ENCSR833BYO": ("OL42", "HepG2")}
STEPS = ("model", "counts", "dictionary")
RELEASED_OFFSETS = HERE / "normalization_offsets.json"  # made by derive_offsets.py
# Enough for OL50, the largest library.
SLURM = {"model": "-c 16 --mem=32G -t 4:00:00", "counts": "-c 16 --mem=160G -t 8:00:00",
         "dictionary": "-c 72 --mem=300G -t 24:00:00"}


class Release:
    """The files listed in manifest.tsv, as fetched to a directory."""

    def __init__(self, folder: Path):
        self.folder, self.rows = folder, read_manifest()

    def rows_for(self, **wanted) -> list[dict]:
        return [row for row in self.rows if all(row[k] == v for k, v in wanted.items())]

    def path(self, row: dict) -> Path:
        path = self.folder / row["library"] / f"{row['accession']}.{row['ext']}"
        if not path.exists() or path.stat().st_size != int(row["size"]):
            raise FileNotFoundError(f"{path} is missing or incomplete; run {HERE / 'fetch.py'} --dest {self.folder} "
                                    f"--accession {row['accession']}")
        return path

    def one(self, **wanted) -> tuple[Path, str]:
        rows = self.rows_for(**wanted)
        if len(rows) != 1:
            raise LookupError(f"{len(rows)} files in the manifest for {wanted}")
        return self.path(rows[0]), rows[0]["accession"]


# --- model inputs --------------------------------------------------------------------------------------


def prepare_model_inputs(library: str, release: Release, folder: Path) -> tuple[Path, Path, Path]:
    """Counts of all cell types by oligo, attributes and condition table; made once and kept. The counts by
    barcode go to barcode_counts.tsv if the model needs them."""
    import pandas as pd

    counts, attributes, condition = (folder / name for name in ("counts.tsv", "attributes.tsv", "condition.txt"))
    if condition.exists():  # written last
        return counts, attributes, condition
    folder.mkdir(parents=True, exist_ok=True)
    # the tables of one library list the same barcodes in the same order, with the same plasmid counts
    paths = [release.one(tier="counts", library=library, sample=cell)[0] for cell in LIBRARIES[library].cells]
    by_oligo, cell_of = [], {}
    with open(folder / "barcode_counts.tsv", "w") as by_barcode:
        for tables in zip(*(pd.read_csv(path, sep="\t", chunksize=2_000_000) for path in paths), strict=True):
            shared = [name for name in tables[0] if name in ("Barcode", "Oligo") or name.startswith("plasmid")]
            joint = [tables[0][shared]]
            for path, cell, table in zip(paths, LIBRARIES[library].cells, tables):
                if not table[shared].equals(tables[0][shared]):
                    raise ValueError(f"{path} does not list the barcodes and plasmid counts of {paths[0]}")
                joint.append(table.drop(columns=shared))
                cell_of |= dict.fromkeys(shared[2:], "DNA") | dict.fromkeys(joint[-1], cell)
            joint = pd.concat(joint, axis=1)
            if LIBRARIES[library].model_by_barcode:
                joint.to_csv(by_barcode, sep="\t", index=False, header=not by_oligo)
            by_oligo.append(joint.drop(columns="Barcode").groupby("Oligo").sum())
    pd.concat(by_oligo).groupby(level=0).sum().to_csv(counts, sep="\t", index_label="Oligo")

    # the attribute table is the part of any activity table before the columns MPRAmodel adds
    row = release.rows_for(tier="model", library=library, role="activity")[0]
    header, rows = read_table(release.path(row))
    n = header.index("ctrl_exp")
    attributes.write_text("".join("\t".join(line[:n]) + "\n" for line in [header, *rows]))
    condition.write_text("".join(f"{name}\t{cell}\n" for name, cell in cell_of.items()))
    return counts, attributes, condition


# --- steps: each returns (what was compared, path of the result, options of the comparison) -------------


def run_model(library: str, experiments: list[str], release: Release, outdir: Path, a) -> list[dict]:
    counts, attributes, condition = prepare_model_inputs(library, release, outdir / "inputs" / library)
    if LIBRARIES[library].model_by_barcode:
        counts = counts.with_name("barcode_counts.tsv")
    released = [row for role in ("activity", "variant") for row in release.rows_for(tier="model", library=library, role=role)]
    for row in released:
        release.path(row)  # complain before the long run, not after it
    results = outdir / "results" / f"model_{library}"
    mprasuite("model", "--preset", experiments[0], "--reproduce-errors", "--counts", counts, "--attributes", attributes, "--condition", condition,
              "--id", library, "--neg-ctrl", LIBRARIES[library].negative, "--pos-ctrl", LIBRARIES[library].positive,
              "--outdir", results, "--date", "20000101", "--no-plots", "--threads", a.threads)
    found, notes = [], other_offsets(library, json.loads((results / f"{library}.model.json").read_text()))
    for row in released:
        cell, role = row["sample"], row["role"]
        if role == "activity":
            pattern = f"{library}_{cell}_20000101.out*"
        else:
            pattern = f"{library}_{cell}_*{LIBRARIES[library].variants}*.out*"
        files = list((results / "results").glob(pattern))
        if len(files) != 1:
            raise FileNotFoundError(f"expected one file {pattern} in {results / 'results'}, found {len(files)}")
        found.append({"library": library, "cell": cell, "kind": role, "accession": row["accession"], "experiment": row["dataset"],
                      "expected": release.path(row), "actual": files[0], "notes": notes,
                      "options": {"unstable": results / f"{library}.model.json", "attributes": attributes, "rtol": LIBRARIES[library].rtol}})
    return found


def other_offsets(library: str, summary: dict) -> list[str]:
    """The normalisation factors that are not those of the release. One unit in the last place of a factor moves every
    p-value of the table, so this is the first thing to know about a table that differs."""
    recorded = json.loads(RELEASED_OFFSETS.read_text())[library]["offsets"]
    return [f"the normalisation factor of {cell} is {offset!r}, that of the release {recorded[cell]!r}"
            for cell, offset in summary["normalization_offsets"].items() if offset != recorded[cell]]


def run_counts(library: str, experiments: list[str], release: Release, outdir: Path, a) -> list[dict]:
    dictionary, _ = release.one(tier="dict", library=library)
    found, counted = [], set()
    folder = outdir / "results" / f"counts_{library}"

    def count_sample(sample):  # mostly decompression, for which a file has one thread: count several samples at once
        mprasuite("count-barcodes", "--preset", experiments[0], "--fastq", ",".join(map(str, fastqs[sample])), "--sample", sample,
                  "--outdir", folder / "barcodes", "--threads", 4)

    for experiment in experiments:
        cell = EXPERIMENTS[experiment][1]
        expected, accession = release.one(tier="counts", library=library, sample=cell)
        with open(expected) as file:
            replicates = file.readline().rstrip("\n").split("\t")[2:]
        fastqs = {sample: [release.path(row) for row in release.rows_for(tier="countfq", library=library, sample=sample)]
                  for sample in replicates}
        if missing := [sample for sample, files in fastqs.items() if not files]:
            raise LookupError(f"the manifest has no reads of {', '.join(missing)} ({library})")
        with ThreadPoolExecutor(max(1, a.threads // 4)) as pool:
            list(pool.map(count_sample, [sample for sample in replicates if sample not in counted]))
        counted |= set(replicates)
        samples = folder / f"{cell}_samples.tsv"
        samples.write_text("".join(f"{s}\t{'DNA' if s.startswith('plasmid') else cell}\t"
                                   f"{'DNA' if s.startswith('plasmid') else 'RNA'}\n" for s in replicates))
        mprasuite("count-compile", "--preset", experiment, "--reproduce-errors", "--dictionary", dictionary, "--samples", samples, "--barcodes-dir",
                  folder / "barcodes", "--id", library, "--outdir", folder / cell, "--threads", a.threads)
        # the released table also lists barcodes that were only seen in cell types that are not counted here
        found.append({"library": library, "cell": cell, "kind": "counts", "accession": accession, "experiment": experiment,
                      "expected": expected, "actual": find_output(folder / cell, f"{library}_{cell}.counts"),
                      "options": {"ignore_empty": True, "threads": a.threads}})
    return found


def run_dictionary(library: str, experiments: list[str], release: Release, outdir: Path, a) -> list[dict]:
    expected, accession = release.one(tier="dict", library=library)
    reference, _ = release.one(tier="ref", library=library)
    by_accession = {row["accession"]: row for row in release.rows}
    mates = [",".join(str(release.path(by_accession[pair[mate]])) for pair in LIBRARIES[library].lanes) for mate in (0, 1)]
    folder = outdir / "results" / f"dictionary_{library}"
    folder.mkdir(parents=True, exist_ok=True)
    order_dependent = folder / "order_dependent.txt.gz"
    options = ["--order-dependent", order_dependent]
    if LIBRARIES[library].satmut:
        options += ["--attributes", prepare_model_inputs(library, release, outdir / "inputs" / library)[1]]
    if a.barcode_prefix:
        options += ["--barcode-prefix", a.barcode_prefix]
    mprasuite("match", "--preset", experiments[0], "--reproduce-errors", "--reads1", mates[0], "--reads2", mates[1], "--reference", reference, "--id",
              library, "--outdir", folder, "--threads", a.threads, *options)
    return [{"library": library, "cell": "-", "kind": "dictionary", "accession": accession, "experiment": " ".join(experiments),
             "expected": expected, "actual": find_output(folder, f"{library}.merged.match.enh.mapped.barcode.ct.parsed"),
             "options": {"barcode_prefix": a.barcode_prefix, "order_dependent": order_dependent}}]


RUN = {"model": run_model, "counts": run_counts, "dictionary": run_dictionary}


# --- verdicts ---------------------------------------------------------------------------------------------


def largest_difference(report: dict) -> float | None:
    numbers = report.get("numbers", []) + report.get("unstable", {}).get("numbers", [])
    return max((n["max_relative_difference"] for n in numbers if n["max_relative_difference"] is not None), default=None)


def verdict_of(report: dict) -> str:
    if not report["reproduces"]:
        return "differs"
    return "like a rerun" if report["rows"].get("order_dependent") else "reproduces"


def compare_results(step: str, found: list[dict], outdir: Path) -> list[dict]:
    records = []
    for item in found:
        record = {"step": step, **{k: item[k] for k in ("experiment", "library", "cell", "kind", "accession")},
                  "expected": str(item["expected"]), "actual": str(item["actual"])}
        try:
            report = compare_files(item["kind"], item["expected"], item["actual"], **item["options"])
        except CompareError as error:
            records.append({**record, "verdict": "error", "note": str(error)})
            continue
        path = outdir / "reports" / f"{item['library']}_{item['cell']}_{item['kind']}.json".replace("_-", "")
        path.parent.mkdir(parents=True, exist_ok=True)
        path.write_text(json.dumps(report, indent=2) + "\n")
        records.append({**record, "verdict": verdict_of(report), "rows": report["rows"], "report": str(path),
                        "max_relative_difference": largest_difference(report),
                        "note": "; ".join(report["differences"][:2] + report["notes"] + item.get("notes", []))})
    return records


def run_task(step: str, library: str, experiments: list[str], release: Release, a) -> list[dict]:
    print(f"{step} {library}: started", flush=True)
    started = time.time()
    try:
        records = compare_results(step, RUN[step](library, experiments, release, a.outdir, a), a.outdir)
    except (CommandFailed, OSError, LookupError, ValueError) as error:
        records = [{"step": step, "experiment": " ".join(experiments), "library": library, "cell": "-", "kind": step,
                    "accession": "-", "verdict": "error", "note": str(error)}]
    minutes = round((time.time() - started) / 60, 1)
    print(f"{step} {library}: {', '.join(r['verdict'] for r in records)} after {minutes} min", flush=True)
    return [{**record, "minutes": minutes} for record in records]


def run_task_on_slurm(step: str, library: str, experiments: list[str], release: Release, a) -> list[dict]:
    """The same task through this script in a job of its own, whose summary is read back."""
    folder = a.outdir / "jobs" / f"{step}_{library}"
    folder.mkdir(parents=True, exist_ok=True)
    resources = shlex.split(SLURM[step]) + shlex.split(a.sbatch)
    cpus = resources[max(i for i, flag in enumerate(resources) if flag == "-c") + 1]  # the last one given counts
    command = [sys.executable, str(HERE / "run_encode.py"), "--truth", str(a.truth), "--outdir", str(folder), "--steps", step,
               "--experiments", ",".join(experiments), "--threads", cpus]
    if a.barcode_prefix:
        command += ["--barcode-prefix", a.barcode_prefix]
    done = subprocess.run(["sbatch", "--wait", "-J", f"encode_{step}_{library}", "-o", str(folder / "job.log"), *resources,
                           f"--wrap={shlex.join(command)}"], capture_output=True, text=True, check=False)
    summary = folder / "summary.json"
    if summary.exists():
        return json.loads(summary.read_text())["results"]
    return [{"step": step, "experiment": " ".join(experiments), "library": library, "cell": "-", "kind": step, "accession": "-",
             "verdict": "error", "minutes": None,
             "note": f"the job ended without a summary, see {folder / 'job.log'}: {done.stderr.strip()[-500:]}"}]


def markdown(summary: dict) -> str:
    prefix = summary["barcode_prefix"]
    columns = ["experiment", "library", "file", "accession", "verdict", "rows", "differences", "accepted",
               "largest relative difference", "minutes", "note"]
    lines = [f"""# ENCODE reproduction

mprasuite {summary["version"]}, commit {summary["commit"]}, {summary["date"]}, {summary["cpu"]}

Dictionaries are compared {f"for the barcodes that start with {prefix}" if prefix else "completely"}. Accepted differences are at
barcodes that depend on the order of the reads, which the original run did not fix.

| {" | ".join(columns)} |
| --- | --- | --- | --- | --- | ---: | ---: | ---: | ---: | ---: | --- |"""]
    for r in summary["results"]:
        rows = r.get("rows", {})
        different = sum(rows[k] for k in ("different", "only_expected", "only_actual")) if rows else ""
        largest = "" if r.get("max_relative_difference") is None else f"{r['max_relative_difference']:.1g}"
        name = r["kind"] if r["cell"] == "-" else f"{r['cell']} {r['kind']}"
        note = r.get("note", "").replace("|", "\\|").replace("\n", " ")
        cells = [r["experiment"], r["library"], name, r["accession"], r["verdict"], rows.get("expected", ""), different,
                 rows.get("order_dependent", ""), largest, r["minutes"], note[:300]]
        lines.append(f"| {' | '.join(map(str, cells))} |")
    return "\n".join(lines) + "\n"


def about_this_run(a) -> dict:
    commit = subprocess.run(["git", "-C", str(HERE), "describe", "--always", "--dirty"], capture_output=True, text=True,
                            check=False)
    return {"date": date.today().isoformat(), "version": __version__, "commit": commit.stdout.strip() or "unknown",
            "cpu": cpu_model(), "barcode_prefix": a.barcode_prefix}


def main():
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--truth", required=True, type=Path, help="directory filled by fetch.py")
    parser.add_argument("--outdir", required=True, type=Path)
    parser.add_argument("--steps", default=",".join(STEPS), help="default: %(default)s")
    parser.add_argument("--experiments", default=",".join(EXPERIMENTS), help="default: %(default)s")
    parser.add_argument("--threads", type=int, default=8)
    parser.add_argument("--barcode-prefix", default="", help="dictionary: only make and compare barcodes that start with this")
    parser.add_argument("--slurm", action="store_true", help="submit one job per step and library, and wait for them")
    parser.add_argument("--sbatch", default="", help="with --slurm: options added to those in SLURM, e.g. '-p compute -c 72'")
    parser.add_argument("--prepare-only", action="store_true", help="only write the model inputs to OUTDIR/inputs")
    a = parser.parse_args()
    a.truth, a.outdir = a.truth.resolve(), a.outdir.resolve()
    steps, experiments = a.steps.split(","), a.experiments.split(",")
    for given, known in ((steps, STEPS), (experiments, EXPERIMENTS)):
        if unknown := set(given) - set(known):
            parser.error(f"unknown: {', '.join(sorted(unknown))}; choose from {', '.join(known)}")
    if set(a.barcode_prefix) - set("ACGT"):
        parser.error(f"--barcode-prefix {a.barcode_prefix!r} is not a DNA sequence")

    release = Release(a.truth)
    libraries = {library: [e for e in experiments if EXPERIMENTS[e][0] == library]
                 for library in dict.fromkeys(EXPERIMENTS[e][0] for e in experiments)}
    a.outdir.mkdir(parents=True, exist_ok=True)
    if a.prepare_only:
        for library in libraries:
            print(*prepare_model_inputs(library, release, a.outdir / "inputs" / library), sep="\n")
        return 0
    tasks = [(step, library, members, release, a) for step in STEPS if step in steps
             for library, members in libraries.items() if step == "model" or LIBRARIES[library].lanes]
    if not tasks:
        parser.error(f"nothing to do: only the step model is checked for {', '.join(libraries)}")
    if a.slurm:
        with ThreadPoolExecutor(len(tasks)) as pool:
            results = list(pool.map(lambda task: run_task_on_slurm(*task), tasks))
    else:
        results = [run_task(*task) for task in tasks]
    records = [record for result in results for record in result]
    summary = {**about_this_run(a), "results": records}
    (a.outdir / "summary.json").write_text(json.dumps(summary, indent=2) + "\n")
    text = markdown(summary)
    (a.outdir / "summary.md").write_text(text)
    print(text)
    verdicts = {record["verdict"] for record in records}
    return 2 if "error" in verdicts else 1 if "differs" in verdicts else 0


if __name__ == "__main__":
    sys.exit(main())
