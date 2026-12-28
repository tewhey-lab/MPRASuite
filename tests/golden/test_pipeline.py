"""The pipeline commands against golden data.

Legacy presets must reproduce what the original code made of the same input (tests/golden/pipeline, made by
tests/legacy/regenerate.py). The v2 preset must reproduce its own reviewed results and the simulated truth.
See docs/TESTING.md for how to add a case and how to accept an intended change.

Numbers of the model must agree to a relative 1e-9. In fact nearly all agree to the last printed digit: the
new code repeats the order of additions of the BLAS kernels that the original used. It does so on every x86
processor with FMA instructions (2013 and later).
"""

import csv
import hashlib
import json
import shutil
import statistics
from collections import Counter, defaultdict

import derive_offsets
import pytest
from harness import (
    COUNT_VERSION,
    DATE,
    DICTIONARY,
    GOLDEN,
    LIBRARY_ID,
    MATCH_VERSION,
    MODEL_VERSION,
    CommandFailed,
    compare_directories,
    compare_output,
    describe,
    errors_of,
    find_output,
    mprasuite,
    open_binary,
    read_lines,
    run_count,
    run_match,
    run_model,
)
from update_v2 import PARTS, run_part

from mprasuite.compare import compare_files
from mprasuite.presets import PRESETS

CELLS = ("K562", "HepG2")
DICTIONARY_NAME = DICTIONARY.format(LIBRARY_ID)


@pytest.fixture(scope="session")
def matched(tmp_path_factory):
    """Run `match` once per preset and library; returns the output directory."""
    done = {}

    def run(preset, library):
        if (preset, library) not in done:
            outdir = tmp_path_factory.mktemp(f"match_{preset}_{library}")
            run_match(preset, GOLDEN / "match" / library / "input", outdir, satmut=library == "satmut")
            done[preset, library] = outdir
        return done[preset, library]

    return run


def test_golden_data_are_intact():
    """Golden files only change through regenerate.py, which records their checksums."""
    recorded = json.loads((GOLDEN / "provenance.json").read_text())["sha256"]
    found = {}
    for part in ("match", "count", "model", "micro"):
        for path in (GOLDEN / part).rglob("*"):
            if path.is_file():
                with open_binary(path) as file:
                    found[str(path.relative_to(GOLDEN))] = hashlib.sha256(file.read()).hexdigest()
    assert found == recorded


def test_every_preset_has_golden_data():
    """A preset promises to reproduce something, so a new one needs the results that it reproduces."""
    legacy = {name for name in PRESETS if name != "v2"}
    for versions, place in ((MATCH_VERSION, "match/plain"), (COUNT_VERSION, "count"), (MODEL_VERSION, "model/plain")):
        assert set(versions) == legacy
        for version in versions.values():
            assert any((GOLDEN / place / version).rglob("*.gz")), f"{place}/{version}"


# --- match ------------------------------------------------------------------------------------------------


@pytest.mark.parametrize("preset,library", [(preset, library) for preset, version in MATCH_VERSION.items()
                                            for library in ("plain", "satmut")
                                            if (GOLDEN / "match" / library / version).is_dir()])
def test_match_reproduces_the_original(preset, library, matched):
    failed = compare_directories(GOLDEN / "match" / library / MATCH_VERSION[preset], matched(preset, library))
    assert not failed, describe(failed)


CASES = {folder.name: json.loads((folder / "case.json").read_text()) for folder in sorted((GOLDEN / "micro").iterdir())}


def run_micro_case(name, preset, outdir, errors=True):
    folder, case = GOLDEN / "micro" / name, CASES[name]
    layout = case["layout"]
    options = [] if not case["satmut"] else ["--attributes", folder / "attributes.tsv"]
    for option, value, usual in (("--barcode-orientation", layout["orientation"], 2),
                                 ("--barcode-length", layout["barcode_length"], 20),
                                 ("--barcode-link-size", layout["link_size"], 38),
                                 ("--end-link-size", layout["end_link_size"], 16),
                                 ("--barcode-offset", layout["barcode_offset"], 0)):
        if value != usual:
            options += [option, value]
    mprasuite("match", "--preset", preset, *errors_of(preset, errors and "match"), "--reads1", folder / "R1.fastq", "--reads2", folder / "R2.fastq", "--reference",
              folder / "reference.fa", "--id", LIBRARY_ID, "--outdir", outdir, "--threads", 1, *options)
    return find_output(outdir, DICTIONARY_NAME)


MICRO_RUNS = [(name, preset) for name, case in CASES.items() if not case["not_reproduced"]
              for preset, version in MATCH_VERSION.items() if (GOLDEN / "micro" / name / f"{version}.ct.parsed").exists()]


@pytest.mark.parametrize("name,preset", MICRO_RUNS)
def test_match_quirk(name, preset, tmp_path):
    """Each micro case isolates one property of the original code; `why` in its case.json says which."""
    actual = run_micro_case(name, preset, tmp_path)
    differences = compare_output(GOLDEN / "micro" / name / f"{MATCH_VERSION[preset]}.ct.parsed", actual)
    assert not differences, f"{CASES[name]['why']}\n" + "\n".join(differences)


def check_rows(dictionary, wanted_rows, why):
    """Compare the rows of some barcodes with {barcode: {field: value}}, or None for a barcode that must not be there."""
    rows = {row[0]: row for row in (line.split("\t") for line in read_lines(dictionary))}
    columns = {"oligos": 1, "counts": 2, "reads": 3, "flag": 4, "error": 6, "cigar": 7}
    for barcode, wanted in wanted_rows.items():
        if wanted is None:
            assert barcode not in rows, f"{barcode} should have been rejected: {why}"
        else:
            assert barcode in rows, f"{barcode} is missing: {why}"
            assert {field: rows[barcode][columns[field]] for field in wanted} == wanted, why


@pytest.mark.parametrize("name", [name for name, case in CASES.items() if case["v2"]])
def test_match_v2_fixes_the_quirk(name, tmp_path):
    check_rows(run_micro_case(name, "v2", tmp_path), CASES[name]["v2"], CASES[name]["why"])


@pytest.mark.parametrize("name,preset", MICRO_RUNS)
def test_match_preset_leaves_out_the_error_and_nothing_else(name, preset, tmp_path):
    """Without --reproduce-errors: the barcodes that an error touched are right, all others are as in the original."""
    actual, corrected = run_micro_case(name, preset, tmp_path, errors=False), CASES[name]["corrected"]
    check_rows(actual, corrected, CASES[name]["why"])
    files = {"expected": GOLDEN / "micro" / name / f"{MATCH_VERSION[preset]}.ct.parsed", "actual": actual}
    for which, path in files.items():
        kept = [line for line in read_lines(path) if line.split("\t")[0] not in corrected]
        files[which] = tmp_path / f"{which}.ct.parsed"
        files[which].write_text("".join(f"{line}\n" for line in kept))
    differences = compare_output(files["expected"], files["actual"]) if files["expected"].read_text() else []
    assert not differences, "\n".join(differences)
    assert bool(files["expected"].read_text()) == bool(files["actual"].read_text())


@pytest.mark.parametrize("prefix", ["AC", "T"])  # T has the last record of the sorted file, AC does not
def test_match_barcode_prefix_gives_an_exact_slice(prefix, tmp_path):
    run_match("encode-2022-12", GOLDEN / "match" / "plain" / "input", tmp_path, options=["--barcode-prefix", prefix])
    actual = find_output(tmp_path, DICTIONARY_NAME)
    assert all(line.startswith(prefix) for line in read_lines(actual))
    report = compare_files("dictionary", GOLDEN / "match" / "plain" / "v1.0.0" / f"{DICTIONARY_NAME}.gz", actual,
                           barcode_prefix=prefix)
    assert report["reproduces"], report["differences"]


# --- count ------------------------------------------------------------------------------------------------


@pytest.mark.parametrize("preset", COUNT_VERSION)
def test_count_reproduces_the_original(preset, tmp_path):
    library = GOLDEN / "match" / "plain"
    # released as the pair of dictionary and counts of one version; the dictionary of v1.0 is its own
    run_count(preset, library / COUNT_VERSION[preset] / f"{DICTIONARY_NAME}.gz", library / "input", tmp_path)
    failed = compare_directories(GOLDEN / "count" / COUNT_VERSION[preset], tmp_path)
    assert not failed, describe(failed)


# --- model ------------------------------------------------------------------------------------------------


def model_inputs(library):
    source = GOLDEN / "model" / library / "input"
    return [source / f"{LIBRARY_ID}{suffix}" for suffix in (".count.gz", "_attributes.tsv", "_condition.txt")]


def original_model_results(preset, library, folder):
    """The results that the preset stands for, put together in `folder`. The GLM tables of the release of 2022-09 pair
    the alleles by replicate, although their name, DE_ase, is that of the unpaired design of version 1.0.3.0."""
    source = GOLDEN / "model" / library
    shutil.copytree(source / MODEL_VERSION[preset], folder)
    if preset == "encode-2022-09":
        for cell in CELLS:
            shutil.copy(source / "2022-12-paired" / "results" / f"{LIBRARY_ID}_{cell}_emVAR_glm_paired_{DATE}.out.gz",
                        folder / "results" / f"{LIBRARY_ID}_{cell}_DE_ase_{DATE}.out.gz")
    return folder


@pytest.mark.parametrize("preset,library", [(preset, library) for preset, version in MODEL_VERSION.items()
                                            for library in ("plain", "satmut")
                                            if (GOLDEN / "model" / library / version).is_dir()])
def test_model_reproduces_the_original(preset, library, tmp_path):
    run_model(preset, *model_inputs(library), tmp_path / "actual")
    failed = compare_directories(original_model_results(preset, library, tmp_path / "expected"), tmp_path / "actual")
    assert not failed, describe(failed)


def test_model_unpaired_design_of_version_1_0_3_0(tmp_path):
    run_model("encode-2022-09", *model_inputs("plain"), tmp_path, options=["--glm-design", "nested"])
    failed = compare_directories(GOLDEN / "model" / "plain" / "1.0.3.0", tmp_path)
    assert not failed, describe(failed)


@pytest.mark.parametrize("method", ["ssn", "ro", "nc", "mn"])
def test_model_normalisation_methods(method, tmp_path):
    run_model("mprasuite-dev", *model_inputs("plain"), tmp_path, options=["--method", method])
    failed = compare_directories(GOLDEN / "model" / "plain" / f"dev-{method}", tmp_path)
    assert not failed, describe(failed)


@pytest.mark.parametrize("library,error", [("plain", 0), ("satmut", 0), ("plain", 9e-16)])
def test_offsets_are_recovered_exactly_from_the_results(library, error, tmp_path, monkeypatch):
    """derive_offsets.py takes the normalisation offsets of a release from its activity tables. One unit in the last
    place would change every p-value, so the recovered number must be the one that was used, not one close to it.
    `error` is that of the first estimate, which is rarely exact for a real library."""
    counts, _, condition = model_inputs(library)
    results = GOLDEN / "model" / library / "dev" / "results"
    estimate = derive_offsets._mean_ratio
    monkeypatch.setattr(derive_offsets, "_mean_ratio", lambda *a: (estimate(*a)[0] * (1 + error), estimate(*a)[1]))
    found = derive_offsets.derive_offsets(
        *derive_offsets.read_oligo_counts(counts), dict(line.split("\t") for line in read_lines(condition)),
        {cell: results / f"{LIBRARY_ID}_{cell}_{DATE}.out.gz" for cell in CELLS})
    assert all(cell["digits_reproduced"] == 1 for cell in found.values())
    offsets = ",".join(f"{cell}={found[cell]['offset']!r}" for cell in CELLS)
    run_model("mprasuite-dev", *model_inputs(library), tmp_path / "recorded", options=["--normalization-offsets", offsets])
    run_model("mprasuite-dev", *model_inputs(library), tmp_path / "computed")
    used = {run: json.loads((tmp_path / run / f"{LIBRARY_ID}.model.json").read_text()) for run in ("recorded", "computed")}
    assert used["computed"]["normalization_offsets"] == {cell: found[cell]["offset"] for cell in CELLS}
    assert used["recorded"]["normalization_offsets"] == used["computed"]["normalization_offsets"]
    failed = compare_directories(GOLDEN / "model" / library / "dev", tmp_path / "recorded")
    assert not failed, describe(failed)


# --- the v2 preset ----------------------------------------------------------------------------------------


@pytest.mark.parametrize("part", PARTS)
def test_v2_results_are_the_reviewed_ones(part, tmp_path):
    run_part(part, tmp_path)
    failed = compare_directories(GOLDEN / "v2" / part, tmp_path)
    assert not failed, f"{describe(failed)}\nIf this change is intended, see 'Changing the results of v2' in docs/TESTING.md"


# --- simulated truth --------------------------------------------------------------------------------------


def barcode_outcomes(dictionary, truth, column="barcode") -> Counter:
    """What became of every sequenced barcode that belongs to a single oligo of the library. `column` is the barcode
    as reported by v2, or `legacy_barcode`."""
    oligos = defaultdict(set)
    with open(truth, newline="") as file:
        for row in csv.DictReader(file, delimiter="\t"):
            if int(row["reads"]):
                oligos[row[column]].add(row["oligo"])
    rows = {line.split("\t")[0]: line.split("\t") for line in read_lines(dictionary)}
    outcomes = Counter()
    for barcode, names in oligos.items():
        if len(names) == 1 and "*" not in names:
            row = rows.get(barcode)
            outcomes["absent" if row is None else "unresolved" if row[4] != "0" else
                     "right" if row[1] in names else "wrong"] += 1
    return outcomes


def fractions(outcomes) -> dict:
    return {name: outcomes[name] / outcomes.total() for name in ("right", "wrong", "unresolved", "absent")}


@pytest.mark.parametrize("version", ["v1.0.0", "v1.0.2", "v1.0", "dev"])
def test_original_code_recovers_the_truth(version):
    """Ties the simulator to the original read layout: a wrong layout would leave nothing right."""
    library = GOLDEN / "match" / "plain"
    found = fractions(barcode_outcomes(library / version / f"{DICTIONARY_NAME}.gz", library / "input" / "truth" / "barcodes.tsv",
                                       "legacy_barcode"))
    assert found["right"] > 0.85 and found["wrong"] < 0.01, found


@pytest.mark.parametrize("library,wrong", [("plain", 4), ("satmut", 4)])
def test_v2_is_more_accurate(library, wrong, matched):
    """`wrong` barcodes can come from chimeric reads, which nobody can tell from good ones. Among many similar oligos
    (satmut) the old code also took the wrong one of several near ones, 28 times."""
    truth = GOLDEN / "match" / library / "input" / "truth" / "barcodes.tsv"
    original = barcode_outcomes(GOLDEN / "match" / library / "dev" / f"{DICTIONARY_NAME}.gz", truth, "legacy_barcode")
    v2 = barcode_outcomes(find_output(matched("v2", library), DICTIONARY_NAME), truth)
    assert v2.total() == original.total() > 1500
    assert v2["wrong"] <= min(wrong, original["wrong"]) and v2["right"] > original["right"], f"v2 {v2}, dev {original}"


@pytest.mark.parametrize("library", ["plain", "satmut"])
def test_cutting_by_position_adds_no_wrong_barcode(library, matched, tmp_path):
    """Half a percent of the simulated reads are foreign sequences without a linker. Cut by position they look like a barcode and an
    oligo, but fit none of the library, so they must change nothing for any barcode that has an oligo."""
    run_match("v2", GOLDEN / "match" / library / "input", tmp_path, satmut=library == "satmut", options=["--missing-linker", "cut-by-position"])
    summaries = [json.loads((folder / f"{LIBRARY_ID}.match.json").read_text())["reads"] for folder in (matched("v2", library), tmp_path)]
    assert summaries[0]["no_linker"] == summaries[1]["cut_by_position"] > 50 and summaries[1]["no_linker"] == 0
    rows = [[line.split("\t") for line in read_lines(find_output(folder, DICTIONARY_NAME))] for folder in (matched("v2", library), tmp_path)]
    before, after = ({row[0]: row[1] for row in table if row[4] == "0"} for table in rows)
    assert before == after and len(rows[1]) > len(rows[0])


@pytest.mark.parametrize("library", ["plain", "satmut"])
def test_limits_for_a_second_oligo(library, matched, tmp_path):
    """Chimeric and misread reads give many barcodes a second oligo. Higher limits return them to the right oligo, lower ones drop more."""
    folder, found = GOLDEN / "match" / library / "input", [matched("v2", library)]
    for name, options in (("strict", ["--max-second-share", "0", "--max-similar-share", "0"]), ("wide", ["--max-second-share", "0.3", "--max-similar-share", "0.5"])):
        run_match("v2", folder, tmp_path / name, satmut=library == "satmut", options=options)
        found.append(tmp_path / name)
    today, strict, wide = (barcode_outcomes(find_output(f, DICTIONARY_NAME), folder / "truth" / "barcodes.tsv") for f in found)
    assert strict["right"] < today["right"] < wide["right"] - 20 and strict["wrong"] == today["wrong"] == wide["wrong"], (strict, today, wide)
    # what the summary says about other limits is what they give
    totals = [json.loads((f / f"{LIBRARY_ID}.match.json").read_text())["dictionary"] for f in found]
    assert totals[0]["second_oligo"] == totals[1]["second_oligo"] == totals[2]["second_oligo"]
    assert totals[0]["agreement"] == totals[1]["agreement"] == totals[2]["agreement"]
    limits = {"similar": 50, "similar_both_perfect": 30, "different": 30}
    kept = sum(n for kind, limit in limits.items() for share, n in totals[0]["second_oligo"][kind].items() if int(share) <= limit)
    # a third oligo can still be in the way, and barcodes whose main oligo has too many errors are resolved, too
    assert totals[1]["conflicts_resolved"] == 0 and abs(totals[2]["conflicts_resolved"] - kept) <= 0.05 * kept


@pytest.mark.parametrize("library", ["plain", "satmut"])
def test_v2_side_files_agree_with_the_dictionary(library, matched):
    """.plothist and .hist are summaries of the dictionary; the old .plothist left some barcodes out."""
    rows = [line.split("\t") for line in read_lines(find_output(matched("v2", library), DICTIONARY_NAME))]
    stem = DICTIONARY_NAME.removesuffix(".parsed")
    per_oligo, per_depth = defaultdict(lambda: [0, 0]), Counter()
    for row in rows:
        per_depth[row[3]] += 1
        if row[4] == "0":
            per_oligo[row[1]][0] += 1
            per_oligo[row[1]][1] += int(row[3])
    plothist = {oligo: [int(n), int(reads)] for oligo, n, reads in
                (line.split("\t") for line in read_lines(find_output(matched("v2", library), f"{stem}.plothist")))}
    assert plothist == per_oligo
    hist = dict(line.split("\t") for line in read_lines(find_output(matched("v2", library), f"{stem}.hist")))
    assert hist == {depth: str(n) for depth, n in per_depth.items()}


def test_v2_from_reads_to_variant_effects(matched, tmp_path):
    """The four commands run in sequence on each other's output and find the simulated activities."""
    library = GOLDEN / "match" / "plain" / "input"
    run_count("v2", find_output(matched("v2", "plain"), DICTIONARY_NAME), library, tmp_path / "count")
    run_model("v2", find_output(tmp_path / "count", f"{LIBRARY_ID}.oligo_counts.tsv"), library / f"{LIBRARY_ID}_attributes.tsv",
              tmp_path / "count" / f"{LIBRARY_ID}_condition.txt", tmp_path / "model")
    with open(library / "truth" / "activity.tsv", newline="") as file:
        truth = {row["ID"]: float(row["K562"]) for row in csv.DictReader(file, delimiter="\t")}
    header, *rows = [line.split("\t") for line in
                     read_lines(find_output(tmp_path / "model" / "results", f"{LIBRARY_ID}_K562_{DATE}.out"))]
    at = header.index("log2FoldChange")
    pairs = [(truth[row[0]], float(row[at])) for row in rows if row[at] not in ("NA", "")]
    assert len(pairs) > 0.9 * len(truth)
    assert statistics.correlation(*zip(*pairs)) > 0.8  # two replicates with three reads per barcode


@pytest.mark.parametrize("change,named", [
    (["--reads1", "/no/such/file.fastq.gz"], "/no/such/file.fastq.gz"),
    (["--reference", "/no/such/reference.fa"], "/no/such/reference.fa"),
])
def test_match_names_what_is_wrong(change, named, tmp_path):
    with pytest.raises(CommandFailed, match=named):  # an option given twice: the last one counts
        run_match("v2", GOLDEN / "match" / "plain" / "input", tmp_path, options=change)
