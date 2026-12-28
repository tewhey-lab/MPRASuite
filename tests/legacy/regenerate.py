#!/usr/bin/env python3
"""Make the golden data in tests/golden/pipeline by running the original code in its containers.

    regenerate.py                 run everything again and compare with the committed files (the `legacy` tier)
    regenerate.py --write         replace the committed files, e.g. after adding a micro case
    regenerate.py --only micro    one part: match, count, model or micro (repeatable)

The inputs are committed too and are only simulated when they are missing, so that improving the simulator
does not invalidate the golden data. Nothing here runs the new code: if a new command and these files
disagree, the command is wrong or needs a documented exception, never the files.
"""

from __future__ import annotations

import argparse
import hashlib
import json
import re
import shutil
import sys
import tempfile
from concurrent.futures import ThreadPoolExecutor
from datetime import date
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path[:0] = [str(HERE), str(HERE.parent / "golden" / "pipeline"), str(HERE.parents[1] / "python")]

import micro_cases
from harness import (
    DATE,
    DICTIONARY,
    GOLDEN,
    LIBRARY_ID,
    NEGATIVE,
    POSITIVE,
    ROOT,
    compare_directories,
    describe,
    open_binary,
    write_gz,
)
from mprasuite.compare import canonical_dictionary_line
from mprasuite.simulate import simulate_library

import legacy

# `plain` resembles OL26 and OL31, `satmut` resembles OL50.
MATCH_INPUTS = {
    "plain": {"seed": 26, "reads": 12_000, "reads_per_barcode": 5.0, "variants": 60, "satmut_positions": 0,
              "samples": "DNA:2,K562:2", "count_depth": 3.0, "rna_only_oligos": 0},
    "satmut": {"seed": 50, "reads": 10_000, "reads_per_barcode": 5.0, "variants": 24, "satmut_positions": 40,
               "samples": "DNA:1,K562:1", "count_depth": 1.0, "rna_only_oligos": 0},
}
MATCH_VERSIONS = {"plain": ["v1.0.0", "v1.0.2", "v1.0", "dev"], "satmut": ["v1.0.2", "v1.0", "dev"]}
COUNT_LIBRARY = "plain"
COUNT_VERSIONS = ["v1.0.0", "v1.0.2", "dev"]
# Only the count tables of these two are kept. `plain` converges everywhere; one cell type has an extra
# replicate, which the paired model drops. `satmut` has oligos without plasmid reads, which do not converge.
MODEL_INPUTS = {
    "plain": {"seed": 31, "reads": 24_000, "reads_per_barcode": 6.0, "variants": 80, "satmut_positions": 0,
              "samples": "DNA:4,K562:4,HepG2:5", "count_depth": 10.0, "rna_only_oligos": 0},
    "satmut": {"seed": 909, "reads": 24_000, "reads_per_barcode": 6.0, "variants": 24, "satmut_positions": 40,
               "samples": "DNA:3,K562:3,HepG2:3", "count_depth": 10.0, "rna_only_oligos": 3},
}
MODEL_RUNS = [  # library, model version, normalisation method; other methods keep the two main tables only
    ("plain", "1.0.3.0", "ss"), ("plain", "2022-12-paired", "ss"), ("plain", "dev", "ss"), ("satmut", "dev", "ss"),
    ("plain", "dev", "ssn"), ("plain", "dev", "ro"), ("plain", "dev", "nc"), ("plain", "dev", "mn"), ("satmut", "dev", "ssn"),
]


def keep(source: Path, target: Path):
    """Store one legacy output in a canonical form: hash-ordered rows sorted, gzipped if it is large."""
    with open_binary(source) as file:
        lines = file.readlines()
    if target.name.endswith(".ct.parsed"):
        lines = [canonical_dictionary_line(line) for line in lines]
    elif target.name.endswith((".count", ".counts")):
        lines = lines[:1] + sorted(lines[1:])
    elif target.name.endswith(".ct.plothist"):
        lines = sorted(lines)
    target.parent.mkdir(parents=True, exist_ok=True)
    if target.name.endswith((".ct.parsed", ".ct.plothist", ".count", ".counts", ".out", ".bed")):
        write_gz(target.with_name(target.name + ".gz"), b"".join(lines))
    else:
        target.write_bytes(b"".join(lines))


def concatenated(library: Path, work: Path) -> list[Path]:
    """The lanes of each mate as one file, as they were given to the WDL."""
    work.mkdir(parents=True, exist_ok=True)
    files = []
    for mate in (1, 2):
        files.append(work / f"R{mate}.fastq.gz")
        files[-1].write_bytes(b"".join(p.read_bytes() for p in sorted(library.glob(f"{LIBRARY_ID}_L*_R{mate}.fastq.gz"))))
    return files


def make_match(out: Path, work: Path, commands: dict):
    for library, options in MATCH_INPUTS.items():
        committed, source = (root / "match" / library / "input" for root in (GOLDEN, out))
        if committed.is_dir():
            shutil.copytree(committed, source)
        else:
            print(f"{committed} does not exist: simulating it")
            simulate_library(source, library_id=LIBRARY_ID, **options)
            if library != COUNT_LIBRARY:
                shutil.rmtree(source / "counts")
            for path in source.rglob("*.gz"):
                with open_binary(path) as file:
                    data = file.read()
                write_gz(path, data)  # smaller than what the simulator writes
        reads = concatenated(source, work / library)
        for version in MATCH_VERSIONS[library]:
            log = commands.setdefault(f"match/{library}/{version}", [])
            files = legacy.match(version, *reads, source / f"{LIBRARY_ID}_reference.fa.gz", LIBRARY_ID, work / library / version,
                                 attributes=source / f"{LIBRARY_ID}_attributes.tsv" if library == "satmut" else None, log=log)
            for role in ("dictionary", "plothist", "hist"):
                keep(files[role], out / "match" / library / version / files[role].name)


def make_count(out: Path, work: Path, commands: dict):
    made_now = out / "match" / COUNT_LIBRARY
    library = made_now if made_now.is_dir() else GOLDEN / "match" / COUNT_LIBRARY
    fastqs = {sample: sorted((library / "input" / "counts").glob(f"{sample}_L*.fastq.gz"))
              for sample, *_ in legacy.read_samples(library / "input" / "samples.tsv")}
    for version in COUNT_VERSIONS:
        log = commands.setdefault(f"count/{version}", [])
        dictionary = legacy.plain_copy(library / version / f"{DICTIONARY.format(LIBRARY_ID)}.gz", work / f"count_{version}")
        files = legacy.count(version, dictionary, library / "input" / "samples.tsv", fastqs, LIBRARY_ID, work / f"count_{version}",
                             log=log)
        for role, path in files.items():
            # v1.0.0 drops reads of unknown barcodes before it counts, so its log has six lines per sample; the awk
            # program that turns the log into .stats expects seven, and writes nonsense
            if not (version == "v1.0.0" and role in ("log", "stats")):
                keep(path, out / "count" / version / path.name)


def make_model(out: Path, work: Path, commands: dict):
    for library, options in MODEL_INPUTS.items():
        target, committed = out / "model" / library / "input", GOLDEN / "model" / library / "input"
        if committed.is_dir():
            shutil.copytree(committed, target)
            continue
        print(f"{committed} does not exist: simulating it")
        source, log = work / f"model_{library}", commands.setdefault(f"model/{library}/input", [])
        simulate_library(source, library_id=LIBRARY_ID, **options)
        attributes = source / f"{LIBRARY_ID}_attributes.tsv"
        found = legacy.match("dev", *concatenated(source, source / "reads"), source / f"{LIBRARY_ID}_reference.fa.gz", LIBRARY_ID,
                             source / "match", attributes=attributes if library == "satmut" else None, log=log)
        samples = legacy.read_samples(source / "samples.tsv")
        fastqs = {sample: sorted((source / "counts").glob(f"{sample}_L*.fastq.gz")) for sample, *_ in samples}
        counted = legacy.count("dev", found["dictionary"], source / "samples.tsv", fastqs, LIBRARY_ID, source / "count", log=log)
        keep(counted["count"], target / f"{LIBRARY_ID}.count")
        for path in (attributes, counted["condition"], source / "truth" / "activity.tsv", source / "truth" / "summary.json"):
            shutil.copy(path, target / path.name)

    def run(job):
        library, version, method = job
        name = version if method == "ss" else f"{version}-{method}"
        source, folder = out / "model" / library / "input", work / f"{library}_{name}"
        log = []
        results = legacy.model(version, legacy.plain_copy(source / f"{LIBRARY_ID}.count.gz", folder),
                               source / f"{LIBRARY_ID}_attributes.tsv", source / f"{LIBRARY_ID}_condition.txt", LIBRARY_ID, folder,
                               negative=NEGATIVE, positive=POSITIVE, method=method, log=log)
        for path in results:
            stable_name = re.sub(r"_20\d{6}(?=[_.])", f"_{DATE}", path.name)
            if method == "ss" or re.search(rf"_{DATE}\.out$", stable_name) and "ttest" not in stable_name:
                keep(path, out / "model" / library / name / "results" / stable_name)
        return f"model/{library}/{name}", log

    with ThreadPoolExecutor(4) as pool:
        commands.update(pool.map(run, MODEL_RUNS))


def make_micro(out: Path, work: Path, commands: dict):
    def run(case):
        folder = out / "micro" / case.name
        case.write(folder)
        log = []
        for version in legacy.VERSIONS:
            if case.parents is not None and version == "v1.0.0":
                continue  # has no saturation mode
            try:
                files = legacy.match(version, folder / "R1.fastq", folder / "R2.fastq", folder / "reference.fa", LIBRARY_ID,
                                     work / case.name / version, layout=case.layout, threads=1, log=log,
                                     attributes=folder / "attributes.tsv" if case.parents is not None else None)
            except ValueError:
                continue  # this version has no option for the layout
            text = files["dictionary"].read_bytes().splitlines(keepends=True)
            (folder / f"{version}.ct.parsed").write_bytes(b"".join(map(canonical_dictionary_line, text)))
        return f"micro/{case.name}", log[:1]

    with ThreadPoolExecutor(8) as pool:
        commands.update(pool.map(run, micro_cases.all_cases()))


PARTS = {"match": make_match, "count": make_count, "model": make_model, "micro": make_micro}


def checksums(folder: Path) -> dict[str, str]:
    """SHA-256 of the uncompressed content of every file made here. The v2 results next to them are not."""
    found = {}
    for path in sorted(path for part in PARTS for path in (folder / part).rglob("*")):
        if path.is_file():
            with open_binary(path) as file:
                found[str(path.relative_to(folder))] = hashlib.sha256(file.read()).hexdigest()
    return found


def container_versions() -> dict[str, list[str]]:
    tools = {"mpra_2.17.3": "flash2 --version | head -n 1; minimap2 --version; perl -e 'print \"perl $]\\n\"'; python --version",
             legacy.MODEL_CONTAINER: "Rscript -e 'for (p in c(\"DESeq2\", \"locfit\")) cat(p, "
                                     "as.character(packageVersion(p)), \"\\n\"); cat(R.version.string, \"\\n\")'"}
    tools["mpra_oligo_barcode"] = tools["mprasuite_v1"] = tools["mpra_2.17.3"]
    with tempfile.TemporaryDirectory() as folder:
        return {name: legacy.Container(name, Path(folder)).run(command + " 2>/dev/null || true").split("\n")[:-1]
                for name, command in tools.items()}


def main():
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--only", action="append", choices=PARTS, help="default: all parts")
    parser.add_argument("--write", action="store_true", help="replace the committed files")
    parser.add_argument("--workdir", type=Path, help="keep all intermediate files here")
    a = parser.parse_args()
    parts = [name for name in PARTS if not a.only or name in a.only]

    with tempfile.TemporaryDirectory(prefix="mprasuite_legacy_") as scratch:
        work = a.workdir or Path(scratch)
        out, commands = work / "golden", {}
        if out.exists():
            raise SystemExit(f"{out} exists already; give a new --workdir")
        for part in parts:
            print(f"running the original {part} code", flush=True)
            PARTS[part](out, work / part, commands)

        failed = {}
        for part in parts:
            if (GOLDEN / part).is_dir():
                failed |= {f"{part}/{k}": v for k, v in compare_directories(GOLDEN / part, out / part).items()}
                new = {str(p.relative_to(out)) for p in (out / part).rglob("*") if p.is_file()}
                failed |= {name: ["not in the committed data"] for name in sorted(new) if not (GOLDEN / name).exists()}
            else:
                failed[part] = ["not in the committed data"]
        print(describe(failed) if failed else "the committed golden data are reproduced")
        if not a.write:
            return 1 if failed else 0

        for part in parts:
            if (GOLDEN / part).is_dir():
                shutil.rmtree(GOLDEN / part)
            shutil.copytree(out / part, GOLDEN / part)
        path = GOLDEN / "provenance.json"
        record = json.loads(path.read_text()) if path.exists() else {"commands": {}}
        hide = {str(work.resolve()): "WORK", str(work): "WORK", str(ROOT): "REPO"}
        for key, lines in commands.items():
            for old, new in hide.items():
                lines = [line.replace(old, new) for line in lines]
            if lines:
                record["commands"][key] = lines
        record |= {"written": date.today().isoformat(), "locale": legacy.LOCALE, "containers": container_versions(),
                   "simulated": {"match": MATCH_INPUTS, "model": MODEL_INPUTS}, "sha256": checksums(GOLDEN)}
        path.write_text(json.dumps(record, indent=1, sort_keys=True) + "\n")
        size = sum(p.stat().st_size for p in GOLDEN.rglob("*") if p.is_file())
        print(f"wrote {GOLDEN}: {size / 1e6:.1f} MB")
        return 0


if __name__ == "__main__":
    sys.exit(main())
