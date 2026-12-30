"""What would hurt most if it broke silently: results that depend on the number of threads or on how the reads
are split into files, and damaged input that is taken for a small library.
"""

import gzip
import json
import shutil
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

import pytest
from click.testing import CliRunner
from harness import (
    DICTIONARY,
    GOLDEN,
    LIBRARY_ID,
    compare_output,
    find_output,
    open_binary,
    read_lines,
    run_count,
    run_match,
    run_model,
)

from mprasuite.cli import COMMANDS, main
from mprasuite.simulate import simulate_library

PLAIN = GOLDEN / "match" / "plain"
DICTIONARY_NAME = DICTIONARY.format(LIBRARY_ID)


# --- threads and lanes ------------------------------------------------------------------------------------


def contents(folder) -> dict[str, bytes]:
    """Every file, uncompressed; of the JSON summaries only what does not state time, memory or paths."""
    found = {}
    for path in sorted(Path(folder).rglob("*")):
        if path.suffix == ".json":
            summary = json.loads(path.read_text())
            found[path.name] = json.dumps({k: v for k, v in summary.items() if k not in VOLATILE}, sort_keys=True).encode()
        elif path.is_file():
            with open_binary(path) as file:
                found[str(path.relative_to(folder))] = file.read()
    return found


# placed_from_cache and alignments: two threads may align the same sequence before either has stored the result
VOLATILE = {"seconds", "threads", "fastqs", "inputs", "dictionary_path", "placed_from_cache", "alignments"}


@pytest.fixture(scope="module")
def large(tmp_path_factory):
    """Enough reads for several batches per lane, which the golden libraries do not have."""
    folder = tmp_path_factory.mktemp("large")
    simulate_library(folder, 3, reads=50_000, variants=30, satmut_positions=10, samples="DNA:1,K562:1", count_depth=1.0)
    return folder


def test_a_task_that_was_started_twice(tmp_path):
    """If SLURM is too busy to answer, Nextflow submits a task again, and both may run in the same directory."""
    runs = {
        "match": lambda out: run_match("v2", PLAIN / "input", out),
        "count": lambda out: run_count("v2", PLAIN / "dev" / f"{DICTIONARY_NAME}.gz", PLAIN / "input", out),
        "model": lambda out: run_model("v2", *(GOLDEN / "model/plain/input" / f"{LIBRARY_ID}{name}" for name in (
            ".count.gz", "_attributes.tsv", "_condition.txt")), out),
    }  # fmt: skip
    for step, run in runs.items():
        run(tmp_path / step / "once")
        with ThreadPoolExecutor(3) as pool:
            for done in [pool.submit(run, tmp_path / step / "often") for _ in range(3)]:
                done.result()
        assert_same({"once": contents(tmp_path / step / "once"), "often": contents(tmp_path / step / "often")})


def assert_same(runs: dict):
    (first, expected), *others = runs.items()
    assert expected and any(len(data) > 1000 for data in expected.values())
    for name, found in others:
        assert found.keys() == expected.keys()
        assert [file for file in expected if found[file] != expected[file]] == [], f"threads {name} against {first}"


@pytest.mark.parametrize("preset,satmut", [("v2", True), ("encode-2022-12", False), ("mprasuite-dev", True)])
def test_match_does_not_depend_on_threads(preset, satmut, large, tmp_path):
    runs = {}
    for threads in (1, 3, 8):
        run_match(preset, large, tmp_path / str(threads), satmut=satmut, threads=threads)
        runs[threads] = contents(tmp_path / str(threads))
    assert_same(runs)


@pytest.mark.parametrize("preset", ["v2", "encode-2022-12"])
def test_count_does_not_depend_on_threads(preset, large, tmp_path):
    run_match(preset, large, tmp_path / "match")
    runs = {}
    for threads in (1, 6):
        run_count(preset, find_output(tmp_path / "match", DICTIONARY_NAME), large, tmp_path / str(threads), threads=threads)
        runs[threads] = contents(tmp_path / str(threads))
    assert_same(runs)


@pytest.mark.parametrize("preset,library", [("v2", "satmut"), ("encode-2022-12", "plain")])
def test_model_does_not_depend_on_threads(preset, library, tmp_path):
    source, runs = GOLDEN / "model" / library / "input", {}
    for threads in (1, 6):
        run_model(preset, *(source / f"{LIBRARY_ID}{name}" for name in (".count.gz", "_attributes.tsv", "_condition.txt")),
                  tmp_path / str(threads), threads=threads)
        runs[threads] = contents(tmp_path / str(threads))
    assert_same(runs)


@pytest.mark.parametrize("last_of_first_lane", [1, 2, 3])
def test_lanes_give_the_same_as_one_file(last_of_first_lane, tmp_path):
    """The old scripts read concatenated lanes. A read without linker takes the linker position of the read before it,
    which may be the last one of the lane before, or even of the lane before that."""
    case = GOLDEN / "micro" / "missing_linker"
    for mate in ("R1", "R2"):
        lines = read_lines(case / f"{mate}.fastq")
        for lane, reads in (("L001", lines[:4 * last_of_first_lane]), ("L002", lines[4 * last_of_first_lane:])):
            with gzip.open(tmp_path / f"{LIBRARY_ID}_{lane}_{mate}.fastq.gz", "wt") as file:
                file.writelines(f"{line}\n" for line in reads)
    with gzip.open(tmp_path / f"{LIBRARY_ID}_reference.fa.gz", "wb") as file:
        file.write((case / "reference.fa").read_bytes())
    run_match("encode-2022-12", tmp_path, tmp_path / "out")
    assert compare_output(case / "v1.0.0.ct.parsed", find_output(tmp_path / "out", DICTIONARY_NAME)) == []


# --- damaged input ----------------------------------------------------------------------------------------


def text(path) -> bytes:
    with open_binary(path) as file:
        return file.read()


def write(path, data: bytes):
    path.write_bytes(gzip.compress(data) if path.suffix == ".gz" else data)


# Each takes the path of a good file and damages it.
DAMAGE = {
    "is empty": lambda path: path.write_bytes(b""),
    "has no content": lambda path: write(path, b""),
    "has only one line": lambda path: write(path, text(path).split(b"\n")[0] + b"\n"),
    "ends within a line": lambda path: write(path, text(path)[:text(path).index(b"\n", len(text(path)) // 2) + 4]),
    "is cut off": lambda path: path.write_bytes(path.read_bytes()[:path.stat().st_size // 2]),  # gzip: no end mark
}
GZIPPED = list(DAMAGE)
NO_HEADER = [damage for damage in DAMAGE if damage != "has only one line"]  # one row of data is a small file, not a damaged one
PLAIN_TEXT = ["is empty", "has only one line", "ends within a line"]
STEM = DICTIONARY_NAME.removesuffix(".parsed")

# command -> (arguments, {input file: ways to damage it}, output that must not appear)
CASES = {
    "match": (["--reads1", "SIM_L001_R1.fastq.gz,SIM_L002_R1.fastq.gz", "--reads2", "SIM_L001_R2.fastq.gz,SIM_L002_R2.fastq.gz",
               "--reference", "SIM_reference.fa.gz", "--attributes", "SIM_attributes.tsv", "--legacy-method", "true", "--id", "SIM"],
              {"SIM_L002_R1.fastq.gz": GZIPPED, "SIM_L001_R2.fastq.gz": GZIPPED, "SIM_attributes.tsv": PLAIN_TEXT,
               "SIM_reference.fa.gz": ["is empty", "has no content", "has only one line", "is cut off"]}, "*.parsed*"),
    "count-barcodes": (["--fastq", "plasmid_r1_L001.fastq.gz,plasmid_r1_L002.fastq.gz", "--sample", "x"],
                       {"plasmid_r1_L002.fastq.gz": GZIPPED}, "*.barcodes.tsv.gz"),
    "count-compile": (["--dictionary", "SIM.parsed.gz", "--samples", "samples.tsv", "--barcodes-dir", "barcodes", "--id", "SIM"],
                      {"SIM.parsed.gz": NO_HEADER, "samples.tsv": ["is empty"], "barcodes/k562_r2.barcodes.tsv.gz": NO_HEADER},
                      "SIM*.count*[!l]"),  # not the .partial files, whose name says what they are
    "model": (["--counts", "SIM.count.gz", "--attributes", "model_attributes.tsv", "--condition", "SIM_condition.txt", "--id", "SIM"],
              {"SIM.count.gz": GZIPPED, "model_attributes.tsv": PLAIN_TEXT, "SIM_condition.txt": ["is empty", "has only one line"]},
              "*.out"),
    "export": (["--counts", "SIM.count.gz", "--attributes", "model_attributes.tsv", "--condition", "SIM_condition.txt", "--id", "SIM",
                "--model-summary", "SIM.model.json", "--barcodes"],
               {"SIM.count.gz": GZIPPED, "model_attributes.tsv": PLAIN_TEXT, "SIM.model.json": ["is empty", "has only one line"]}, "*.tsv*"),
    "compare-methods": (["--model-summary", "SIM.model.json", "--model-results", "results", "--others", "others", "--oligos", "SIM.oligos.tsv.gz",
                         "--variants", "SIM.variants.tsv.gz"],
                        {"SIM.model.json": ["is empty", "has only one line"], "SIM.oligos.tsv.gz": ["is empty", "has no content", "ends within a line", "is cut off"],
                         "others/SIM_K562.mpralm.activity.tsv": ["is empty", "ends within a line"]}, "*_methods.*"),
    "compare": (["--kind", "counts", "--expected", "SIM.count.gz", "--actual", "copy.count.gz"],
                {"SIM.count.gz": GZIPPED, "copy.count.gz": GZIPPED}, "nothing"),
    "qc-match": (["--match-dir", ".", "--id", "SIM"],
                 {"SIM.match.json": ["is empty", "has only one line"], f"{STEM}.plothist": ["is empty", "ends within a line"],
                  f"{STEM}.hist": ["is empty", "ends within a line"]}, "*_qc.*"),
    "qc-count": (["--count-dir", "count", "--id", "SIM"],
                 {"count/SIM.count.json": ["is empty", "has only one line"], "count/SIM.oligo_counts.tsv.gz": GZIPPED,
                  "count/SIM.oligo_barcodes.tsv.gz": GZIPPED}, "*_qc.*"),
    "report": (["--inputs", ".", "--id", "SIM"], {"SIM.match.json": ["is empty", "has only one line"]}, "*.html"),
}
NO_INPUT = {"simulate"}
# The simulated library here has about six barcodes for each oligo. The barcode model needs thirty before it
# can learn the noise of the experiment, so its undamaged run would fail for a reason of its own and these
# cases would say nothing. Its damaged inputs are covered in tests/unit/test_barcode.py, on a library drawn
# large enough, and its arithmetic in tests/golden/barcode/.
ELSEWHERE = {"barcode-model"}

# Defects that these tests have found and that are not repaired yet. The tests of a repaired one fail with
# XPASS(strict): then remove it here. {(command, file, damage): what happens}
KNOWN_DEFECTS = {}


def test_every_command_is_covered():
    assert set(CASES) | NO_INPUT | ELSEWHERE == set(COMMANDS)


@pytest.fixture(scope="module")
def inputs(tmp_path_factory):
    """One good input for every command, made with v2."""
    folder = tmp_path_factory.mktemp("inputs")
    satmut, model = GOLDEN / "match" / "satmut" / "input", GOLDEN / "model" / "plain" / "input"
    for path in [*satmut.glob("SIM*"), *model.glob("SIM*"), *(PLAIN / "input" / "counts").glob("plasmid_r1*"), PLAIN / "input" / "samples.tsv"]:
        shutil.copy(path, folder / ("model_attributes.tsv" if path == model / "SIM_attributes.tsv" else path.name))
    run_match("v2", satmut, folder, satmut=True)
    run_match("v2", PLAIN / "input", folder / "plain")
    shutil.copy(find_output(folder / "plain", DICTIONARY_NAME), folder / "SIM.parsed.gz")
    shutil.copy(folder / "SIM.count.gz", folder / "copy.count.gz")
    run_count("v2", folder / "SIM.parsed.gz", PLAIN / "input", folder / "count")
    shutil.copytree(folder / "count" / "barcodes", folder / "barcodes")
    run_model("v2", *(folder / name for name in ("SIM.count.gz", "model_attributes.tsv", "SIM_condition.txt")), folder)
    arguments = [str(folder / a) if (folder / a).exists() else a for a in CASES["export"][0]]
    assert CliRunner().invoke(main, ["export", *arguments, "--outdir", str(folder)]).exit_code == 0
    (folder / "others").mkdir()
    table = next((folder / "results").glob("SIM_K562_2*.out"))  # for this test, any table of activities will do
    shutil.copy(table, folder / "others" / "SIM_K562.mpralm.activity.tsv")
    return folder


def run(command, folder, outdir, monkeypatch):
    arguments = CASES[command][0] + ([] if command == "compare" else ["--outdir", str(outdir)])
    monkeypatch.chdir(folder)
    return CliRunner().invoke(main, [command, *arguments])


@pytest.mark.parametrize("command", CASES)
def test_the_undamaged_input_is_accepted(command, inputs, tmp_path, monkeypatch):
    """Without this, the tests below would pass for commands that fail for another reason."""
    result = run(command, inputs, tmp_path, monkeypatch)
    assert result.exit_code == 0, result.output


@pytest.mark.parametrize("command,name,damage", [
    pytest.param(*case, marks=[pytest.mark.xfail(strict=True, reason=f"{case[0]}: {KNOWN_DEFECTS[case]}")] if case in KNOWN_DEFECTS else [])
    for case in ((command, name, damage) for command, (_, files, _) in CASES.items() for name, ways in files.items() for damage in ways)])
def test_damaged_input_is_an_error(command, name, damage, inputs, tmp_path, monkeypatch):
    folder = tmp_path / "inputs"
    shutil.copytree(inputs, folder)
    DAMAGE[damage](folder / name)
    assert (folder / name).read_bytes() != (inputs / name).read_bytes()
    result = run(command, folder, tmp_path / "out", monkeypatch)
    assert isinstance(result.exception, SystemExit), f"no error, or a crash instead of a message: {result.exception!r}"
    if command == "compare" and result.exit_code == 1:
        return  # the files differ, and that is what it said
    assert result.exit_code == (2 if command == "compare" else 1), result.output
    assert Path(name).name in result.output, f"the message does not name {name}: {result.output}"
    assert not list((tmp_path / "out").rglob(CASES[command][2])), "a result was left behind"


def test_an_empty_lane_is_an_error(inputs, tmp_path, monkeypatch):
    shutil.copytree(inputs, tmp_path / "inputs")
    for mate in (1, 2):
        DAMAGE["has no content"](tmp_path / "inputs" / f"SIM_L002_R{mate}.fastq.gz")
    result = run("match", tmp_path / "inputs", tmp_path / "out", monkeypatch)
    assert result.exit_code == 1 and "SIM_L002_R" in result.output
