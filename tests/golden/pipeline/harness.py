"""Shared by the golden tests, the scripts that make golden data, the ENCODE tier and the benchmark:
run `mprasuite` commands and compare whole output directories.
"""

from __future__ import annotations

import gzip
import os
import subprocess
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[3]
GOLDEN = ROOT / "tests" / "golden" / "pipeline"
# The source tree if it was built in place by scripts/dev-build.sh, else the installed package, as in CI.
SOURCE = [str(ROOT / "python")] if any((ROOT / "python" / "mprasuite").glob("_native*")) else []
sys.path[:0] = SOURCE

from mprasuite.compare import CompareError, compare_files, open_binary

LIBRARY_ID = "SIM"
DATE = "20000101"  # in place of the date of the run in the names of model results
DICTIONARY = "{}.merged.match.enh.mapped.barcode.ct.parsed"
NEGATIVE, POSITIVE = "negCtrl", "expCtrl"

# Which original version each legacy preset stands for.
MATCH_VERSION = {"encode-2022-09": "v1.0.0", "encode-2022-12": "v1.0.0", "encode-2023-02": "v1.0.2",
                 "mprasuite-1.0": "v1.0", "mprasuite-dev": "dev"}
# The OL50 dictionary comes from a pull_barcodes.pl that was never published. All that is known to differ is that it cut
# reads without a linker at the expected place. The published script, which made the golden data, did not.
MATCH_OPTIONS = {"encode-2023-02": ["--missing-linker", "reuse-previous"]}
# The counting scripts of v1.0 and dev are the same.
COUNT_VERSION = {**MATCH_VERSION, "mprasuite-1.0": "dev"}
MODEL_VERSION = {"encode-2022-09": "1.0.3.0", "encode-2022-12": "2022-12-paired", "encode-2023-02": "dev-ssn",
                 "mprasuite-1.0": "dev", "mprasuite-dev": "dev"}


class CommandFailed(RuntimeError):
    pass


def environment() -> dict[str, str]:
    """For a process that must run the same package as this one."""
    inherited = os.environ.get("PYTHONPATH", "").split(os.pathsep)
    return {**os.environ, "PYTHONPATH": os.pathsep.join([*SOURCE, *filter(None, inherited)])}


def mprasuite(command: str, *args, cwd=None) -> subprocess.CompletedProcess:
    """Run one command from the source tree. Raises CommandFailed unless it exits with status 0."""
    argv = [sys.executable, "-m", "mprasuite.cli", command, *map(str, args)]
    done = subprocess.run(argv, capture_output=True, text=True, env=environment(), cwd=cwd, check=False)
    if done.returncode:
        raise CommandFailed(f"mprasuite {command} {' '.join(map(str, args))}\nexit status {done.returncode}\n"
                            f"{done.stdout[-2000:]}\n{done.stderr[-4000:]}")
    return done


def find_output(directory, name: str) -> Path:
    """An output that may or may not be gzipped, which depends on the preset."""
    name = name.removesuffix(".gz")
    found = [p for p in (Path(directory) / name, Path(directory) / f"{name}.gz") if p.exists()]
    if len(found) != 1:
        raise FileNotFoundError(f"expected {name} or {name}.gz in {directory}, found {len(found)}: "
                                f"{sorted(p.name for p in Path(directory).iterdir()) if Path(directory).is_dir() else 'no such directory'}")
    return found[0]


# --- the three steps, as Nextflow runs them ----------------------------------------------------------


def errors_of(preset, errors=True) -> list[str]:
    """The option that makes the preset of an earlier release repeat its errors, as the golden data of the original code need."""
    if not errors or preset == "v2":
        return []
    return ["--reproduce-errors", *(MATCH_OPTIONS.get(preset, []) if errors == "match" else [])]


def run_match(preset, library: Path, outdir, *, name=LIBRARY_ID, satmut=False, threads=2, errors=True, options=()):
    """`library` holds NAME_L001_R1.fastq.gz ..., NAME_reference.fa.gz and NAME_attributes.tsv."""
    mates = [",".join(map(str, sorted(library.glob(f"{name}_L*_R{mate}.fastq.gz")))) for mate in (1, 2)]
    attributes = ["--attributes", library / f"{name}_attributes.tsv"] if satmut else []
    return mprasuite("match", "--preset", preset, *errors_of(preset, errors and "match"), "--reads1", mates[0], "--reads2", mates[1],
                     "--reference", library / f"{name}_reference.fa.gz", "--id", name, "--outdir", outdir, "--threads", threads,
                     *attributes, *options)


def run_count(preset, dictionary, library: Path, outdir, *, name=LIBRARY_ID, threads=2, errors=True, options=()):
    """`library` holds samples.tsv and counts/SAMPLE_L001.fastq.gz ..."""
    outdir = Path(outdir)
    for sample in (line.split("\t")[0] for line in (library / "samples.tsv").read_text().splitlines()):
        lanes = ",".join(map(str, sorted((library / "counts").glob(f"{sample}_L*.fastq.gz"))))
        mprasuite("count-barcodes", "--preset", preset, "--fastq", lanes, "--sample", sample, "--outdir",
                  outdir / "barcodes", "--threads", threads, *options)
    return mprasuite("count-compile", "--preset", preset, "--dictionary", dictionary, "--samples", library / "samples.tsv",
                     "--barcodes-dir", outdir / "barcodes", "--id", name, "--outdir", outdir, "--threads", threads,
                     *errors_of(preset, errors))


def run_model(preset, counts, attributes, condition, outdir, *, name=LIBRARY_ID, threads=2, errors=True, options=()):
    return mprasuite("model", "--preset", preset, "--counts", counts, "--attributes", attributes, "--condition", condition,
                     "--id", name, "--neg-ctrl", NEGATIVE, "--pos-ctrl", POSITIVE, "--outdir", outdir, "--date", DATE,
                     "--threads", threads, "--no-plots", *errors_of(preset, errors), *options)


# --- comparison of output directories -----------------------------------------------------------------


def kind_of(name: str) -> str:
    """How a pipeline output is compared: a kind of `mprasuite compare`, or lines / sorted lines of text."""
    name = name.removesuffix(".gz")
    if name.endswith(".ct.parsed"):
        return "dictionary"
    if name.endswith((".count", ".counts")):
        return "counts"
    if name.endswith((".ct.plothist", ".ct.hist")):
        return "sorted lines"
    if name.endswith((".stats", ".log", "_condition.txt", ".tsv", ".json", ".fa", ".fastq")):
        return "lines"
    if name.endswith(("_counts.out", ".bed")):
        return "table"
    if "_emVAR" in name or "_DE_ase_" in name:
        return "variant"
    if name.endswith(".out"):
        return "activity"
    raise ValueError(f"no rule to compare {name}; add one to kind_of() in {__file__}")


def read_lines(path) -> list[str]:
    with open_binary(path) as file:
        return file.read().decode().splitlines()


def compare_output(expected, actual, **options) -> list[str]:
    """Differences between two outputs as text; empty if `actual` reproduces `expected`."""
    kind = kind_of(Path(expected).name)
    if "lines" in kind:
        e, a = read_lines(expected), read_lines(actual)
        if kind == "sorted lines":
            e, a = sorted(e), sorted(a)
        differing = [(x, y) for x, y in zip(e, a) if x != y]
        differences = [f"{len(differing)} lines differ, first {differing[0][0]!r} became {differing[0][1]!r}"] if differing else []
        return differences + ([f"{len(e)} lines expected, {len(a)} found"] if len(e) != len(a) else [])
    if kind == "dictionary" and not read_lines(expected):  # some old versions lose everything
        return [f"no rows expected, {len(read_lines(actual))} found"] if read_lines(actual) else []
    try:
        return compare_files(kind, expected, actual, **options)["differences"]
    except CompareError as error:
        return [f"cannot compare: {error}"]


def compare_directories(expected: Path, actual: Path, **options) -> dict[str, list[str]]:
    """{file: differences} for every file of `expected` that `actual` does not reproduce."""
    names = sorted(str(p.relative_to(expected)) for p in Path(expected).rglob("*") if p.is_file())
    if not names:
        raise FileNotFoundError(f"no expected files in {expected}")
    failed = {}
    for name in names:
        try:
            found = find_output((Path(actual) / name).parent, Path(name).name)
        except FileNotFoundError as error:
            failed[name] = [str(error)]
            continue
        if differences := compare_output(Path(expected) / name, found, **options):
            failed[name] = differences
    return failed


def describe(failed: dict[str, list[str]]) -> str:
    return "\n".join(f"{name}\n  " + "\n  ".join(differences) for name, differences in failed.items())


def cpu_model() -> str:
    names = [line.split(":")[1].strip() for line in Path("/proc/cpuinfo").read_text().splitlines() if line.startswith("model name")]
    return names[0] if names else "unknown CPU"


def write_gz(path: Path, data: bytes):
    """Write gzip without a time stamp, so that the same content gives the same file."""
    path.parent.mkdir(parents=True, exist_ok=True)
    with open(path, "wb") as raw, gzip.GzipFile("", "wb", compresslevel=9, fileobj=raw, mtime=0) as out:
        out.write(data)
