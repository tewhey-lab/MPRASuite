"""The model stage against the original R code (expected/, made by run_legacy.sh) on a small library.

The library holds the awkward cases listed in make_input.py. Text, row order, file names and missing
values must match exactly and numbers to a relative 1e-9. Logarithms may be off by an absolute 1e-9,
which is a relative 1e-9 of the fold change or p-value itself.
"""

import gzip
import itertools
import json
import math
from pathlib import Path

import pytest
from scipy.stats import false_discovery_control

from mprasuite import presets
from mprasuite.model.pipeline import run_model

HERE = Path(__file__).parent
DATE = "20000101"
RTOL = 1e-9
# DESeq2's regression does not converge for these; a general optimiser takes over (see make_input.py)
JACKPOTS = ["5:1:G:T:R:wC", "5:2:G:T:R:wC"]

# run -> attributes file, preset, options that differ from the preset, other arguments, replicate to leave out
RUNS = {
    "nested": ("several.attributes", "encode-2022-09", {"glm_design": "nested"}, {}),
    "paired": ("single.attributes", "encode-2022-12", {}, {}),
    # 3 plasmid, 4 HepG2 and 2 K562 replicates: one of HepG2 and, for K562, one of the plasmid is dropped
    "unequal": ("single.attributes", "encode-2022-12", {}, {}, "k562_r2"),
    "unpaired": ("several.attributes", "mprasuite-1.0", {}, {}),
    "bonferroni": ("single.attributes", "mprasuite-1.0", {"correction": "BF", "cutoff": 0.05}, {}),
    "exclude": ("single.attributes", "mprasuite-1.0", {}, {"exclude": ["HepG2"]}),
    **{m: ("plain.attributes" if m == "nc" else "single.attributes", "mprasuite-1.0",
           {"method": m, "ttest": False, "glm": False}, {}) for m in ("ssn", "nc", "ro", "mn")},
}  # fmt: skip
COMPLETE = ("nested", "paired", "unpaired")  # runs of which expected/ holds every file, not a selection


def run_golden(outdir, attributes, preset, overrides, arguments, without=None, errors=True, counts=HERE / "input/library.count.gz"):
    condition = outdir / "condition.txt"
    replicates = (HERE / "input/condition.txt").read_text().splitlines(keepends=True)
    condition.write_text("".join(line for line in replicates if line.split("\t")[0] not in (without or "").split(",")))
    return run_model(
        counts=[counts], attributes=HERE / "input" / attributes,
        condition=condition, library="LIB", outdir=outdir, neg_ctrl="negCtrl", pos_ctrl="expCtrl",
        options=presets.options(preset, "model", reproduce_errors=errors, **overrides), preset=preset, date=DATE, plots=False, **arguments,
    )  # fmt: skip


@pytest.fixture(scope="module", params=RUNS)
def run(request, tmp_path_factory):
    outdir = tmp_path_factory.mktemp(request.param)
    summary = run_golden(outdir, *RUNS[request.param])
    return request.param, outdir / "results", summary


def read(path):
    opener = gzip.open if path.suffix == ".gz" else open
    with opener(path, "rt") as fh:
        return [line.rstrip("\n").split("\t") for line in fh]


def number(text):
    try:
        return float(text)
    except ValueError:
        return None


def differences(expected, actual, rtol=RTOL):
    """(row key, column, expected, actual) of every field that does not reproduce."""
    header = expected[0]
    key = header.index("ID") if "ID" in header else header.index("id") if "id" in header else 0
    for want, got in zip(expected[1:], actual[1:], strict=True):
        assert len(want) == len(got)
        for column, a, b in zip(header, want, got):
            x, y = number(a), number(b)
            atol = rtol if "log" in column.lower() else 0
            if a != b and not (None not in (x, y) and math.isclose(x, y, rel_tol=rtol, abs_tol=atol)):
                yield want[key], column, a, b


def test_tables_reproduce(run):
    name, results, _ = run
    files = sorted((HERE / "expected" / name).iterdir())
    assert files
    for file in files:
        expected, actual = read(file), read(results / file.stem)
        assert actual[0] == expected[0], file.stem
        found = list(differences(expected, actual))
        assert not found, f"{file.stem}: {len(found)} fields differ, e.g. {found[:5]}"


def test_file_names(run):
    name, results, _ = run
    produced = {p.name for p in results.iterdir()}
    expected = {p.stem for p in (HERE / "expected" / name).iterdir()}
    assert expected == produced if name in COMPLETE else expected < produced


def test_summary(run):
    name, results, summary = run
    assert json.loads((results.parent / "LIB.model.json").read_text()) == summary
    assert summary["oligos"]["counted_without_attributes"] == (7 if name == "nc" else 1)
    n = summary["oligos"]["counted_without_attributes"]
    messages = [f"counted oligos without attributes: {n}. They inform the fits but are not reported"]
    if summary["variants"]:  # 9:5000:A:C, on two haplotypes
        messages.append("1 variants are not tested for skew, because several oligos have the same SNP, window, strand, "
                        "haplotype and allele. Give each haplotype its own name in the attributes")  # fmt: skip
        messages.append("this preset does not say how much a skew depends on single barcodes, as the preset v2 does. In OL26, a third to a "
                        "half of the variants called this way may be false. See docs/COMPATIBILITY.md, "
                        '"Problems that the presets keep"')  # fmt: skip
    if name in ("paired", "unequal"):
        messages.append("HepG2: replicates left out of the paired model: hepg2_r3")
    if name == "unequal":
        messages.append("K562: replicates left out of the paired model: plasmid_r1")
    assert summary["warnings"] == messages
    if name in COMPLETE:
        tables = [f"{cell}_{table}" for cell in ("HepG2", "K562") for table in ("activity", "variants")]
        lists = ["normalization", *tables]
        assert summary["unstable_oligos"] == dict.fromkeys(lists, JACKPOTS)


def test_summary_counts_the_rows_of_the_activity_table(run):
    _, results, summary = run
    for cell, numbers in summary["cell_types"].items():
        header, *rows = read(results / f"LIB_{cell}_{DATE}.out")
        adjusted = [float(row[header.index("padj")]) for row in rows if row[header.index("padj")] != "NA"]
        assert numbers["oligos_tested"] == len(adjusted) > 200
        if summary["options"]["correction"] == "BF":
            p = [float(row[header.index("pvalue")]) for row in rows if row[header.index("pvalue")] != "NA"]
            adjusted = [value * len(p) for value in p]
        assert numbers["oligos_active"] == sum(p <= summary["options"]["cutoff"] for p in adjusted) > 10


def test_unstable_activity_marks_the_variant(tmp_path):
    summary = run_golden(tmp_path, "single.attributes", "mprasuite-1.0", {"glm": False}, {})
    assert summary["unstable_oligos"]["K562_variants"] == JACKPOTS


def test_paired_design_of_the_released_ol31_files(tmp_path):
    """The September 2022 files (DE_ase) of OL31 hold the paired model; the file name does not say so."""
    run_golden(tmp_path, "single.attributes", "encode-2022-09", {"glm_design": "paired"}, {})
    for cell in ("K562", "HepG2"):
        expected = read(HERE / f"expected/paired/LIB_{cell}_emVAR_glm_paired_{DATE}.out.gz")
        actual = read(tmp_path / f"results/LIB_{cell}_DE_ase_{DATE}.out")
        assert actual[0] == expected[0]
        assert not list(differences(expected, actual))


def consistent(attributes, folder, keep=lambda line: line):
    """A copy of a golden table in which alleles agree on the position: a corrected preset stops at those that do not."""
    lines = (HERE / "input" / attributes).read_text().replace("\t778\t", "\t777\t").splitlines(keepends=True)
    path = folder / "attributes"
    path.write_text(lines[0] + "".join(map(keep, lines[1:])))
    return path


@pytest.fixture(scope="module", params=["encode-2022-12", "encode-2022-09"])
def with_and_without_errors(request, tmp_path_factory):
    """Tables of one preset, {name: {ID: {column: text}}}, with the errors of the release and without them."""
    attributes = consistent("several.attributes", tmp_path_factory.mktemp("input"))
    found = []
    for errors in (True, False):
        outdir = tmp_path_factory.mktemp("run")
        run_golden(outdir, attributes, request.param, {}, {}, errors=errors)
        tables = {}
        for path in (outdir / "results").glob("*.out"):
            header, *rows = read(path)
            if "ID" in header:
                tables[path.name] = {row[header.index("ID")]: dict(zip(header, row)) for row in rows}
        found.append((outdir / "results", tables))
    return found


# As RUNS, for expected_repaired/: what the original program gives after repaired.patch has corrected its errors
REPAIRED = {
    "paired": ("encode-2022-12", {}, {}),
    "unpaired": ("mprasuite-dev", {}, {}),
    "bonferroni": ("encode-2022-12", {"correction": "BF", "cutoff": 1e-6}, {}),
    "exclude": ("encode-2022-12", {}, {"exclude": ["HepG2"]}),
    "unequal": ("encode-2022-12", {}, {}, "k562_r2"),
    **{method: ("mprasuite-1.0", {"method": method, "ttest": False, "glm": False}, {}) for method in ("ssn", "ro", "nc")},
}


@pytest.mark.parametrize("name", REPAIRED)
def test_presets_give_what_the_repaired_program_gives(name, tmp_path):
    run_golden(tmp_path, "consistent.attributes", *REPAIRED[name], errors=False)
    files = sorted((HERE / "expected_repaired" / name).iterdir())
    assert files
    for file in files:
        expected, actual = read(file), read(tmp_path / "results" / file.stem)
        assert actual[0] == expected[0], file.stem
        found = list(differences(expected, actual))
        assert not found, f"{file.stem}: {len(found)} fields differ, e.g. {found[:5]}"


def test_variants_on_several_haplotypes(tmp_path):
    """Two haplotypes that are both called "alt" get the results that they would have with names of their own. All others keep those
    that they have without the haplotypes, except that there are more tests to adjust the p-values for."""
    run_golden(tmp_path, consistent("single.attributes", tmp_path), "encode-2022-12", {}, {}, errors=False)
    for cell in ("K562", "HepG2"):
        name = f"LIB_{cell}_emVAR_glm_paired_{DATE}.out"
        header, *rows = read(tmp_path / "results" / name)
        rows = {row[0]: dict(zip(header, row)) for row in rows}
        haplotypes = {ID for ID in rows if ":Alt_" in ID}
        assert len(haplotypes) == 2
        for run, wanted in (("named", haplotypes), ("paired", rows.keys() - haplotypes)):
            expected = {row[0]: dict(zip(header, row)) for row in read(HERE / "expected_repaired" / run / f"{name}.gz")[1:]}
            assert wanted <= expected.keys()
            for ID in wanted:
                for column in header:
                    if not is_adjusted(column) and column not in ("comb", "haplotype"):
                        want, got = number(expected[ID][column]), number(rows[ID][column])
                        assert (want is None and expected[ID][column] == rows[ID][column]) or math.isclose(want, got, rel_tol=RTOL, abs_tol=RTOL)
        # every pair of oligos is one test, whatever number of names it has
        p = {row["comb"]: 10 ** -float(row["Skew_logP"]) for row in rows.values() if row["Skew_logP"] != "NA"}
        adjusted = dict(zip(p, false_discovery_control(list(p.values()))))
        for row in rows.values():
            if row["comb"] in p:
                assert math.isclose(float(row["Skew_logFDR"]), -math.log10(adjusted[row["comb"]]), rel_tol=1e-9, abs_tol=1e-9)


@pytest.mark.parametrize("preset", ["v2", "encode-2022-12", "mprasuite-dev"])
def test_another_name_for_an_oligo_changes_nothing(preset, tmp_path):
    """A haplotype that turns out to be the reference sequence has the same oligos under two or three names. This is one test."""
    first, second = tmp_path / "one", tmp_path / "three"
    first.mkdir(), second.mkdir()
    variant = "5:32953384:C:T"
    names = {f"{variant}:{allele}:wC": [f"{variant}:{allele}:wC{rest}" for rest in ("", ":Alt_8", ":Alt_9")] for allele in "RA"}
    with gzip.open(HERE / "input/library.count.gz", "rt") as fh, gzip.open(tmp_path / "library.count.gz", "wt") as out:
        for line in fh:
            fields = line.split("\t")
            fields[1] = f"({';'.join(names[fields[1]])})" if fields[1] in names else fields[1]
            out.write("\t".join(fields))
    lines = (HERE / "input/consistent.attributes").read_text().splitlines(keepends=True)
    added = [line.replace(ID, name).replace("\tref\t210", "\talt\t210") for line in lines for ID in names
             if line.startswith(f"{ID}\t") for name in names[ID][1:]]  # fmt: skip
    assert len(added) == 4 and all(":Alt_" in line and "\talt\t210" in line for line in added)
    (tmp_path / "attributes").write_text("".join(lines + added))
    run_golden(first, "consistent.attributes", preset, {}, {}, errors=False)
    run_golden(second, tmp_path / "attributes", preset, {}, {}, errors=False, counts=tmp_path / "library.count.gz")
    tables = 0
    for path in sorted((first / "results").glob("LIB_*.out")):
        (header, *one), (same, *three) = read(path), read(second / "results" / path.name)
        if "ID" not in header:
            continue
        tables += 1
        assert header == same
        one, three = ({row[header.index("ID")]: row for row in rows} for rows in (one, three))
        added = three.keys() - one.keys()
        assert one.keys() <= three.keys() and len(added) == (2 if "emVAR" in path.name else 4)
        # the oligos have another order, which can change the last digits
        found = list(differences([header, *one.values()], [header, *(three[ID] for ID in one)], rtol=1e-6))
        assert not found, f"{path.name}: {len(found)} fields differ, e.g. {found[:5]}"
        for ID in added:
            assert three[ID][-8:] == three[ID.rpartition(":")[0]][-8:], (path.name, ID)
    assert tables == 6


def test_the_poorest_plasmid_replicate_is_left_out(tmp_path):
    """An error: the first one was, because the replicates were ranked by the barcodes of the wrong samples."""
    with gzip.open(HERE / "input/library.count.gz", "rt") as fh, gzip.open(tmp_path / "library.count.gz", "wt") as out:
        header = next(fh)
        poor = header.split("\t").index("plasmid_r2")
        out.write(header)
        for i, line in enumerate(fh):
            fields = line.split("\t")
            fields[poor] = fields[poor] if i % 2 else "0"
            out.write("\t".join(fields))
    for errors, dropped in ((True, "plasmid_r1"), (False, "plasmid_r2")):
        summary = run_golden(tmp_path, "consistent.attributes", "encode-2022-12", {"ttest": False}, {"exclude": ["HepG2"]}, "k562_r2",
                             errors=errors, counts=tmp_path / "library.count.gz")  # fmt: skip
        assert f"K562: replicates left out of the paired model: {dropped}" in summary["warnings"]


@pytest.mark.parametrize("preset", ["v2", "encode-2022-12"])
def test_variants_that_are_not_tested_are_reported(preset, tmp_path):
    """Both haplotypes of 9:5000:A:C are called "alt", and with this name of the variant, the IDs do not help."""
    attributes = consistent("single.attributes", tmp_path, lambda line: line.replace("\t9:5000:A:C\t", "\trs5000\t"))
    options = {"ttest": False, "glm": True}
    summary = run_golden(tmp_path, attributes, preset, options, {"exclude": ["HepG2"]}, errors=False)
    assert any(w.startswith("1 variants are not tested for skew, because several oligos have the same SNP") for w in summary["warnings"])


def test_two_variants_are_enough(tmp_path):
    """An error: DESeq2 cannot draw the trend of the dispersion through two variants, and the run stopped after the first table."""
    lines = (HERE / "input/consistent.attributes").read_text().splitlines(keepends=True)
    column, kept = lines[0].split("\t").index("Allele"), ("10:24150285:G:GAC:", "10:25738583:G:GAC:", "ID")
    for i, line in enumerate(lines):
        fields = line.split("\t")
        if not line.startswith(kept):
            fields[column] = "NA"
        lines[i] = "\t".join(fields)
    (tmp_path / "attributes").write_text("".join(lines))
    with pytest.raises(ValueError, match="dispersion"):
        run_golden(tmp_path, tmp_path / "attributes", "encode-2022-12", {}, {}, errors=True)
    summary = run_golden(tmp_path, tmp_path / "attributes", "encode-2022-12", {}, {}, errors=False)
    assert any(w.startswith("K562, allelic skew: ") and "average dispersion of all 2 was used" in w for w in summary["warnings"])
    header, *rows = read(tmp_path / f"results/LIB_K562_emVAR_glm_paired_{DATE}.out")
    assert len(rows) == 2 and all(number(row[header.index("Skew_SE")]) > 0 for row in rows)


def is_adjusted(column):
    return any(word in column for word in ("padj", "logPadj", "FDR"))


def test_preset_leaves_out_the_errors_and_nothing_else(with_and_without_errors):
    """Every estimate and p-value stays exactly the same, unless an error has touched it. Adjusted p-values shift a little, because
    the number of tests changes."""
    (_, before), (_, after) = with_and_without_errors
    assert before.keys() == after.keys() and len(before) == 6
    header, *rows = read(HERE / "input/library.count.gz")
    reads = {}
    for row in rows:
        for oligo in row[1].strip("()").split(";"):
            for sample, n in zip(header[2:], row[2:]):
                if (cell := sample.split("_")[0]) in ("plasmid", "k562", "hepg2"):
                    reads[oligo, cell] = reads.get((oligo, cell), 0) + int(n)
    for name, old in before.items():
        cell, new = name.split("_")[1].lower(), after[name]

        def silent(oligo, cell=cell):
            """Counted, but not in the plasmid or not in the RNA."""
            return (oligo, cell) in reads and not (reads[oligo, "plasmid"] and reads[oligo, cell])

        by_oligo = name == f"LIB_{name.split('_')[1]}_{DATE}.out"
        added = new.keys() - old.keys()
        assert old.keys() <= new.keys() and all(":Alt_" in variant for variant in added)
        assert bool(added) != by_oligo  # variants on alternative haplotypes
        changed = {ID for ID, row in old.items() if any(row[c] != new[ID][c] for c in row if not is_adjusted(c))}
        without_reads = {ID for ID in old if silent(ID) or (not by_oligo and silent(ID.replace(":R:", ":A:")))}
        swapped = {"snpa1:R:wR", "snpA1:R:wC"} if "ttest" in name or "_emVAR_2" in name else set()
        assert changed <= without_reads | swapped, name
        estimate = "log2FoldChange" if by_oligo else "Log2Skew"
        assert without_reads and all(new[ID][estimate] == "NA" for ID in without_reads), name
        if (
            not by_oligo and not swapped
        ):  # the GLM; the t-test table shows a score of 0 for variants that were not tested
            assert all(
                new[ID][column] == "NA"
                for ID in without_reads
                for column in ("Skew_SE", "Skew_logP", "Skew_logFDR")
            )
        for ID, other in zip(sorted(swapped), sorted(swapped, reverse=True)):
            assert new[ID]["Skew_logP"] == old[other]["Skew_logP"] != old[ID]["Skew_logP"]


def test_preset_without_errors_writes_a_bed_file_with_coordinates(with_and_without_errors):
    (with_errors, _), (corrected, _) = with_and_without_errors
    name = f"LIB_K562_{DATE}.bed"
    assert read(with_errors / name)[1][1:3] == ["", ""]
    header, *rows = read(corrected / name)
    assert header[0] == "#chr" and all(row[1].isdigit() and row[2].isdigit() for row in rows)


def test_alleles_that_disagree_stop_the_corrected_preset(tmp_path):
    with pytest.raises(ValueError, match="pos differs between the two alleles"):
        run_golden(tmp_path, "several.attributes", "encode-2022-12", {}, {}, errors=False)


def test_correction_decides_which_variants_are_active(tmp_path):
    """An error of the GLM table: it always took BH."""
    attributes = consistent("single.attributes", tmp_path)
    for errors, column in ((True, "BH"), (False, "BF")):
        outdir = tmp_path / column
        outdir.mkdir()
        run_golden(
            outdir, attributes, "mprasuite-dev", {"correction": "BF", "cutoff": 1e-6}, {}, errors=errors
        )
        header, *rows = read(outdir / f"results/LIB_K562_emVAR_glm_{DATE}.out")
        tested = [dict(zip(header, row)) for row in rows if row[header.index("Skew_logP")] != "NA"]
        active = {
            kind: [any((number(row[f"{a}_logPadj_{kind}"]) or 0) > 6 for a in "AB") for row in tested]
            for kind in ("BH", "BF")
        }
        assert active["BH"] != active["BF"]
        assert [row["Skew_logFDR_act"] != "NA" for row in tested] == active[column]


def test_controls_that_share_their_sequence_take_part_in_the_normalisation(tmp_path):
    """neg_00 and neg_01 are one row of the counts, "(neg_00;neg_01)". An error: no such oligo was found."""
    attributes = consistent("single.attributes", tmp_path, lambda line: line if line.startswith(("neg_00\t", "neg_01\t"))
                            else line.replace("negCtrl", "T2D"))  # fmt: skip
    with pytest.raises(ValueError, match="no oligo with counts has project 'negCtrl'"):
        run_golden(tmp_path, attributes, "mprasuite-1.0", {"method": "nc"}, {}, errors=True)
    summary = run_golden(tmp_path, attributes, "mprasuite-1.0", {"method": "nc"}, {}, errors=False)
    header, *rows = read(HERE / "input/library.count.gz")
    shared = [[int(n) for n in row[-10:]] for row in rows if row[1] == "(neg_00;neg_01)"]
    logs = {name: math.log(sum(column)) for name, column in zip(header[-10:], zip(*shared))}
    average = sum(logs.values()) / len(logs)
    for sample in summary["samples"]:  # the ratios of a single row
        assert math.isclose(sample["size_factor"], math.exp(logs[sample["name"]] - average), rel_tol=1e-9), (
            sample["name"]
        )


def test_normalisation_does_not_depend_on_the_attributes(tmp_path):
    """Method "ro" takes all oligos that differ in no cell type. An error: it left out those without attributes."""
    every_third, folder = itertools.count(), tmp_path / "fewer"
    folder.mkdir()
    tables = (consistent("single.attributes", tmp_path),
              consistent("single.attributes", folder, lambda line: line if next(every_third) % 3 else ""))  # fmt: skip
    for errors in (True, False):
        factors = [
            [sample["size_factor"] for sample in run_golden(
                tmp_path, table, "mprasuite-1.0", {"method": "ro", "ttest": False, "glm": False}, {}, errors=errors)["samples"]]
            for table in tables
        ]  # fmt: skip
        assert (factors[0] == factors[1]) != errors
