#!/usr/bin/env python3
"""Time and memory of every step: v2, the preset of an old release with its errors, and the original code.

    run_benchmark.py --outdir DIR                      new code only, compared with baseline.json
    run_benchmark.py --outdir DIR --original           also run the original code (needs the containers)
    run_benchmark.py --outdir DIR --write-baseline     store the results as the new baseline.json

All read the same simulated library, which --reads scales; --library takes an existing directory with the
layout of `mprasuite simulate` instead, for example with reads subsampled from a real library. Every step
starts from the output of the original release's preset, so a slow step does not affect the next one.

A step is run --repeat times and the fastest run counts. Peak memory is that of the largest process. The
original code runs once, as in its workflow, except that FLASH2 has one thread (see tests/legacy/legacy.py).
If its results differ from those of the preset that repeats it, the benchmark stops.
Written to --outdir: benchmark.json and benchmark.md.

The new results are compared with the baseline only if input, threads and CPU model are the same, because
seconds mean nothing otherwise. Exit status: 0, 1 if a step needs more than --tolerance more wall time,
CPU time or memory than in the baseline, 2 on errors.
"""

from __future__ import annotations

import argparse
import json
import os
import shutil
import subprocess
import sys
import time
from datetime import date
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path[:0] = [str(HERE.parent / "golden" / "pipeline")]

from harness import (
    DATE,
    DICTIONARY,
    LIBRARY_ID,
    MATCH_VERSION,
    MODEL_VERSION,
    NEGATIVE,
    POSITIVE,
    ROOT,
    compare_output,
    cpu_model,
    environment,
    find_output,
    mprasuite,
)

from mprasuite import __version__

BASELINE = HERE / "baseline.json"
PRESET = "encode-2022-12"  # the release that the original code is run as
STEPS = ("match", "count", "model")
LIBRARY = {"seed": 1, "variants": 3000, "satmut-positions": 0, "samples": "DNA:4,K562:4", "reads-per-barcode": 6,
           "count-depth": 4, "rna-only-oligos": 0}  # options of `mprasuite simulate`
# Differences below these are noise, whatever the tolerance.
NOISE = {"wall_s": 1.0, "cpu_s": 2.0, "peak_mb": 50}


def measure(command: list, log: Path) -> dict:
    """Run a command and return wall time, CPU time and peak memory of it and all its children. The memory cannot
    come out lower than that of this program, which therefore loads no large library and simulates in another process."""
    log.parent.mkdir(parents=True, exist_ok=True)
    with open(log, "ab") as out:
        started = time.perf_counter()
        process = subprocess.Popen([sys.executable, *map(str, command)], stdout=out, stderr=out, env=environment())
        _, status, used = os.wait4(process.pid, 0)
        wall = time.perf_counter() - started
    if status:
        raise RuntimeError(f"{' '.join(map(str, command))} failed with status {os.waitstatus_to_exitcode(status)}, see {log}")
    return {"wall_s": round(wall, 2), "cpu_s": round(used.ru_utime + used.ru_stime, 2), "peak_mb": round(used.ru_maxrss / 1024)}


def add(*parts: dict) -> dict:
    """One step that consists of several commands."""
    return {"wall_s": round(sum(p["wall_s"] for p in parts), 2), "cpu_s": round(sum(p["cpu_s"] for p in parts), 2),
            "peak_mb": max(p["peak_mb"] for p in parts)}


class Library:
    """The input files, and for each step the commands of the new and the original code."""

    def __init__(self, folder: Path, outdir: Path, threads: int):
        self.folder, self.outdir, self.threads = folder, outdir, threads
        self.samples = [line.split("\t")[0] for line in (folder / "samples.tsv").read_text().splitlines()]

    def new(self, step: str, preset: str) -> dict:
        folder = self.outdir / step / preset
        shutil.rmtree(folder, ignore_errors=True)
        common = ["--preset", preset, "--outdir", folder, "--threads", self.threads]

        def run(*command):
            errors = ["--reproduce-errors"] if preset == PRESET and command[0] != "count-barcodes" else []  # like the original
            return measure(["-m", "mprasuite.cli", *command, *common, *errors], self.outdir / "logs" / f"{step}_{preset}.log")

        if step == "match":
            mates = [",".join(map(str, sorted(self.folder.glob(f"{LIBRARY_ID}_L*_R{mate}.fastq.gz")))) for mate in (1, 2)]
            return run("match", "--reads1", mates[0], "--reads2", mates[1], "--reference",
                       self.folder / f"{LIBRARY_ID}_reference.fa.gz", "--id", LIBRARY_ID)
        if step == "count":
            parts = [run("count-barcodes", "--sample", sample, "--fastq",
                         ",".join(map(str, sorted((self.folder / "counts").glob(f"{sample}_L*.fastq.gz"))))) for sample in self.samples]
            return add(*parts, run("count-compile", "--dictionary", self.dictionary(), "--samples", self.folder / "samples.tsv",
                                   "--barcodes-dir", folder, "--id", LIBRARY_ID))
        return run("model", "--counts", self.counts(), "--attributes", self.folder / f"{LIBRARY_ID}_attributes.tsv", "--condition",
                   self.condition(), "--id", LIBRARY_ID, "--neg-ctrl", NEGATIVE, "--pos-ctrl", POSITIVE, "--date", DATE, "--no-plots")

    def original(self, step: str) -> dict:
        folder = self.outdir / step / "original"
        shutil.rmtree(folder, ignore_errors=True)
        folder.mkdir(parents=True)
        command = [ROOT / "tests" / "legacy" / "legacy.py", step, "--id", LIBRARY_ID, "--outdir", folder]
        if step == "match":
            reads = [self.concatenated(mate) for mate in (1, 2)]
            command += ["--version", MATCH_VERSION[PRESET], "--reads1", reads[0], "--reads2", reads[1], "--reference",
                        self.folder / f"{LIBRARY_ID}_reference.fa.gz", "--threads", self.threads]
        elif step == "count":
            command += ["--version", MATCH_VERSION[PRESET], "--dictionary", self.dictionary(), "--samples", self.folder / "samples.tsv",
                        "--fastq-dir", self.folder / "counts"]
        else:
            command += ["--version", MODEL_VERSION[PRESET], "--counts", self.counts(), "--attributes",
                        self.folder / f"{LIBRARY_ID}_attributes.tsv", "--condition", self.condition()]
        return measure(command, self.outdir / "logs" / f"{step}_original.log")

    def concatenated(self, mate: int) -> Path:
        path = self.outdir / "input" / f"R{mate}.fastq.gz"
        if not path.exists():
            path.parent.mkdir(parents=True, exist_ok=True)
            path.write_bytes(b"".join(p.read_bytes() for p in sorted(self.folder.glob(f"{LIBRARY_ID}_L*_R{mate}.fastq.gz"))))
        return path

    # inputs of the later steps, from the old preset, whose output the original scripts can read

    def dictionary(self) -> Path:
        return self.outdir / "match" / PRESET / DICTIONARY.format(LIBRARY_ID)

    def counts(self) -> Path:
        return self.outdir / "count" / PRESET / f"{LIBRARY_ID}.count"

    def condition(self) -> Path:
        return self.outdir / "count" / PRESET / f"{LIBRARY_ID}_condition.txt"

    def differences(self, step: str) -> list[str]:
        """Between the results of the original code and of the preset that repeats it."""
        if step == "model":
            (original,) = (self.outdir / step / "original" / "results").glob(f"{LIBRARY_ID}_K562_2*.out")
            return compare_output(original, self.outdir / step / PRESET / "results" / f"{LIBRARY_ID}_K562_{DATE}.out")
        name = DICTIONARY.format(LIBRARY_ID) if step == "match" else f"{LIBRARY_ID}.count"
        return compare_output(self.outdir / step / "original" / name, find_output(self.outdir / step / PRESET, name))


def regressions(results: dict, baseline: dict, tolerance: float) -> list[str]:
    found = []
    for step, implementations in results.items():
        for name, now in implementations.items():
            before = baseline.get(step, {}).get(name)
            if before is None or name == "original":
                continue
            for what, value in now.items():
                if value > before[what] * (1 + tolerance) and value - before[what] > NOISE[what]:
                    found.append(f"{step} {name}: {what} was {before[what]:.1f}, is {value:.1f}")
    return found


def markdown(report: dict) -> str:
    lines = [f"mprasuite {report['version']}, {report['date']}, {report['setting']['threads']} threads, {report['setting']['cpu']}", "",
             "| step | implementation | wall time (s) | CPU time (s) | peak memory (MB) |", "| --- | --- | ---: | ---: | ---: |"]
    for step, implementations in report["steps"].items():
        for name, used in implementations.items():
            lines.append(f"| {step} | {name} | {used['wall_s']:.1f} | {used['cpu_s']:.1f} | {used['peak_mb']:.0f} |")
    return "\n".join(lines) + "\n"


def main():
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--outdir", required=True, type=Path)
    parser.add_argument("--reads", type=int, default=2_000_000, help="read pairs of the simulated library (default: %(default)s)")
    parser.add_argument("--library", type=Path, help="use this library instead of a simulated one; its files start with SIM_")
    parser.add_argument("--steps", default=",".join(STEPS), help="default: %(default)s")
    parser.add_argument("--threads", type=int, default=16, help="default: %(default)s")
    parser.add_argument("--repeat", type=int, default=3, help="runs of the new code; the original runs once (default: %(default)s)")
    parser.add_argument("--original", action="store_true", help="run the original code too")
    parser.add_argument("--tolerance", type=float, default=0.25, help="accepted increase over the baseline (default: %(default)s)")
    parser.add_argument("--write-baseline", action="store_true", help=f"replace {BASELINE.name}")
    a = parser.parse_args()
    steps = a.steps.split(",")
    if unknown := set(steps) - set(STEPS):
        parser.error(f"unknown steps: {', '.join(sorted(unknown))}; choose from {', '.join(STEPS)}")
    a.outdir = a.outdir.resolve()

    folder = a.library
    if folder is None:
        folder = a.outdir / f"library_{a.reads}"
        if not (folder / "truth" / "summary.json").exists():  # written last
            print(f"simulating {a.reads} read pairs", flush=True)
            mprasuite("simulate", "--outdir", folder, "--id", LIBRARY_ID, "--reads", a.reads,
                      *(text for name, value in LIBRARY.items() for text in (f"--{name}", value)))
    library, results = Library(folder.resolve(), a.outdir, a.threads), {}
    for step in STEPS:  # a step that is not asked for may still have to provide the input of the next one
        runs = [library.new(step, PRESET) for _ in range(a.repeat if step in steps else 1)]
        if step not in steps:
            continue
        results[step] = {}
        if a.original:
            results[step]["original"] = library.original(step)
            if differences := library.differences(step):
                raise RuntimeError(f"{step}: the results of the original code and of {PRESET} differ, so their times cannot be "
                                   f"compared: {'; '.join(differences[:3])}")
        results[step][PRESET] = {what: min(run[what] for run in runs) for what in runs[0]}
        runs = [library.new(step, "v2") for _ in range(a.repeat)]
        results[step]["v2"] = {what: min(run[what] for run in runs) for what in runs[0]}
        print(f"{step}: " + ", ".join(f"{name} {used['wall_s']:.1f} s" for name, used in results[step].items()), flush=True)

    setting = {"library": str(a.library.resolve()) if a.library else {"reads": a.reads, **LIBRARY}, "threads": a.threads,
               "cpu": cpu_model()}
    report = {"date": date.today().isoformat(), "version": __version__, "setting": setting, "steps": results}
    (a.outdir / "benchmark.json").write_text(json.dumps(report, indent=2) + "\n")
    (a.outdir / "benchmark.md").write_text(markdown(report))
    print(markdown(report))
    if a.write_baseline:
        BASELINE.write_text(json.dumps(report, indent=2) + "\n")
        print(f"wrote {BASELINE}")
        return 0
    baseline = json.loads(BASELINE.read_text())
    if baseline["setting"] != setting:
        changed = [k for k in setting if setting[k] != baseline["setting"][k]]
        print(f"not compared with the baseline, which was made with other settings ({', '.join(changed)}): {baseline['setting']}")
        return 0
    found = regressions(results, baseline["steps"], a.tolerance)
    print("\n".join([f"slower or larger than the baseline of {baseline['date']} by more than {a.tolerance:.0%}:", *found])
          if found else f"no step needs more than {a.tolerance:.0%} more than in the baseline of {baseline['date']}")
    return 1 if found else 0


if __name__ == "__main__":
    try:
        sys.exit(main())
    except (RuntimeError, OSError, ValueError) as error:
        print(f"error: {error}", file=sys.stderr)
        sys.exit(2)
