"""The driver of the ENCODE tier (tests/encode/run_encode.py) on a release of a few kilobytes, made from golden data.
It decides whether the released files are reproduced, so it must not say so when they are not."""

import json
import shutil
import sys
from dataclasses import replace

import fine_mapped
import numpy as np
import pandas as pd
import pytest
import run_encode
from harness import DATE, DICTIONARY, GOLDEN, LIBRARY_ID, open_binary, read_lines

EXPERIMENT = "ENCSR274WZF"  # real, because its name selects the preset; everything else is simulated
LANES = (("L1R1", "L1R2"), ("L2R1", "L2R2"))
MATCH, MODEL = GOLDEN / "match" / "plain", GOLDEN / "model" / "plain"


class Release:
    def __init__(self, folder):
        self.folder, self.rows = folder / LIBRARY_ID, []
        self.folder.mkdir()

    def add(self, content, tier, role, sample, accession, ext="tsv"):
        path = self.folder / f"{accession}.{ext}"
        if isinstance(content, str):
            path.write_text(content)
        else:
            shutil.copy(content, path)
        self.rows.append({"tier": tier, "library": LIBRARY_ID, "role": role, "sample": sample, "accession": accession, "ext": ext,
                          "size": str(path.stat().st_size), "dataset": EXPERIMENT})

    def edit(self, accession, change):
        """Change the text of a released file."""
        row = next(row for row in self.rows if row["accession"] == accession)
        path = self.folder / f"{accession}.{row['ext']}"
        before = path.read_text()
        path.write_text(change(before))
        assert path.read_text() != before
        row["size"] = str(path.stat().st_size)


def notes(found):
    return "\n".join(f"{name}: {record['verdict']} {record['note']}" for name, record in found.items())


def uncompressed(path):
    with open_binary(path) as file:
        return file.read().decode()


def cell_table(cell):
    """The released count table of one cell type, cut from the count table of all."""
    lines = [line.split("\t") for line in read_lines(MODEL / "input" / f"{LIBRARY_ID}.count.gz")]
    kept = [i for i, name in enumerate(lines[0]) if name in ("Barcode", "Oligo") or name.startswith(("plasmid", cell.lower()))]
    return "".join("\t".join(line[i] for i in kept) + "\n" for line in lines)


@pytest.fixture
def driver(tmp_path, monkeypatch):
    """run(steps, *options) -> (exit status, {file: record}) for the release that the test has filled."""
    release = Release(tmp_path)
    library = run_encode.Library("negCtrl", "expCtrl", ("HepG2", "K562"), LANES, model_by_barcode=True)
    monkeypatch.setattr(run_encode, "LIBRARIES", {LIBRARY_ID: library})
    monkeypatch.setattr(run_encode, "EXPERIMENTS", {EXPERIMENT: (LIBRARY_ID, "K562")})
    monkeypatch.setattr(run_encode, "read_manifest", lambda: release.rows)
    monkeypatch.setattr(run_encode, "RELEASED_OFFSETS", tmp_path / "offsets.json")

    def run(steps, *options):
        monkeypatch.setattr(sys, "argv", ["run_encode.py", "--truth", str(tmp_path), "--outdir", str(tmp_path / "out"), "--steps",
                                          steps, "--experiments", EXPERIMENT, "--threads", "2", *options])
        status = run_encode.main()
        summary = json.loads((tmp_path / "out" / "summary.json").read_text())
        table = (tmp_path / "out" / "summary.md").read_text()
        assert all(record["verdict"] in table for record in summary["results"])
        return status, {f"{r['cell']} {r['kind']}": r for r in summary["results"]}

    return release, run


@pytest.fixture
def model_release(driver, tmp_path):
    release, run = driver
    results = MODEL / "2022-12-paired" / "results"
    for cell in ("HepG2", "K562"):
        release.add(cell_table(cell), "counts", "counts", cell, f"counts{cell}")
        release.add(uncompressed(results / f"{LIBRARY_ID}_{cell}_{DATE}.out.gz"), "model", "activity", cell, f"activity{cell}")
        release.add(uncompressed(results / f"{LIBRARY_ID}_{cell}_emVAR_glm_paired_{DATE}.out.gz"), "model", "variant", cell,
                    f"variant{cell}")
    (tmp_path / "offsets.json").write_text(json.dumps({LIBRARY_ID: {"offsets": {"HepG2": 0.8, "K562": 0.7985551066850287}}}))
    return release, run


def test_model_step(model_release):
    release, run = model_release
    status, found = run("model")
    assert status == 0, notes(found)
    assert {name: record["verdict"] for name, record in found.items()} == dict.fromkeys(
        ("HepG2 activity", "K562 activity", "HepG2 variant", "K562 variant"), "reproduces")
    assert "the normalisation factor of HepG2" in found["K562 activity"]["note"]  # 0.8 is not what the release used

    release.edit("activityK562", lambda text: text.replace("\tGWAS\t", "\tother\t", 1))
    status, found = run("model")
    assert status == 1 and found["K562 activity"]["verdict"] == "differs"
    assert found["HepG2 activity"]["verdict"] == "reproduces" and "project differs in 1 rows" in found["K562 activity"]["note"]

    release.edit("countsHepG2", lambda text: text[:len(text) // 2])  # and the inputs are made anew
    shutil.rmtree(release.folder.parent / "out" / "inputs")
    status, found = run("model")
    assert status == 2 and [record["verdict"] for record in found.values()] == ["error"]


def test_library_without_reads(model_release, monkeypatch):
    """Only the model step is checked, with the tolerance of the library. If nothing else is asked for, that is an error, not a success."""
    release, run = model_release
    library = replace(run_encode.LIBRARIES[LIBRARY_ID], lanes=())
    monkeypatch.setitem(run_encode.LIBRARIES, LIBRARY_ID, library)

    def last_digits(text):
        header, first, *rows = text.splitlines(keepends=True)
        cells, at = first.split("\t"), header.rstrip("\n").split("\t").index("log2FoldChange")
        cells[at] = repr(float(cells[at]) * (1 + 1e-7))
        return "".join([header, "\t".join(cells), *rows])

    release.edit("activityK562", last_digits)
    status, found = run("model,dictionary")
    assert status == 1 and {name: record["verdict"] for name, record in found.items()} == {
        "HepG2 activity": "reproduces", "K562 activity": "differs", "HepG2 variant": "reproduces", "K562 variant": "reproduces"}  # fmt: skip
    monkeypatch.setitem(run_encode.LIBRARIES, LIBRARY_ID, replace(library, rtol=1e-6))
    status, found = run("model")
    assert status == 0, notes(found)
    with pytest.raises(SystemExit):
        run("counts,dictionary")


@pytest.fixture
def reads_release(driver):
    release, run = driver
    for lane, accessions in zip(("L001", "L002"), LANES):
        for mate, accession in zip(("R1", "R2"), accessions):
            release.add(MATCH / "input" / f"{LIBRARY_ID}_{lane}_{mate}.fastq.gz", "dictfq", "fastq", mate, accession, "fastq.gz")
    release.add(MATCH / "input" / f"{LIBRARY_ID}_reference.fa.gz", "ref", "reference", "-", "reference", "fasta.gz")
    release.add(uncompressed(MATCH / "v1.0.0" / f"{DICTIONARY.format(LIBRARY_ID)}.gz"), "dict", "dictionary", "-", "dictionary")
    release.add(uncompressed(GOLDEN / "count" / "v1.0.0" / f"{LIBRARY_ID}_K562.counts.gz"), "counts", "counts", "K562", "counts")
    for path in sorted((MATCH / "input" / "counts").glob("*.fastq.gz")):
        sample, lane = path.name.split(".")[0].rsplit("_", 1)
        release.add(path, "countfq", "fastq", sample, f"{sample}{lane}", "fastq.gz")
    return release, run


def test_dictionary_and_counts_steps(reads_release):
    release, run = reads_release
    status, found = run("counts,dictionary")
    assert status == 0, notes(found)
    assert {name: record["verdict"] for name, record in found.items()} == {"K562 counts": "reproduces", "- dictionary": "reproduces"}

    # one read more for a barcode of a read without linker, and for one of the others
    listed = set(read_lines(release.folder.parent / "out" / "results" / f"dictionary_{LIBRARY_ID}" / "order_dependent.txt.gz"))
    rows = uncompressed(release.folder / "dictionary.tsv").splitlines()
    barcodes = [row.split("\t")[0] for row in rows if "," not in row]
    dependent, ordinary = (next(b for b in barcodes if (b in listed) == wanted) for wanted in (True, False))

    def one_read_more(barcode):
        def change(text):
            line = next(line for line in text.splitlines() if line.startswith(barcode))
            cells = line.split("\t")
            return text.replace(line, "\t".join([*cells[:2], str(int(cells[2]) + 1), str(int(cells[3]) + 1), *cells[4:]]))
        return change

    release.edit("dictionary", one_read_more(dependent))
    status, found = run("dictionary")
    assert status == 0 and found["- dictionary"]["verdict"] == "like a rerun"
    assert found["- dictionary"]["rows"]["order_dependent"] == 1

    release.edit("dictionary", one_read_more(ordinary))
    status, found = run("dictionary")
    assert status == 1 and found["- dictionary"]["verdict"] == "differs" and ordinary in found["- dictionary"]["note"]
    status, found = run("dictionary", "--barcode-prefix", ordinary[:2])
    assert status == 1 and 0 < found["- dictionary"]["rows"]["expected"] < len(rows) / 8


def test_missing_file_is_an_error_before_the_run(reads_release):
    release, run = reads_release
    (release.folder / "L2R1.fastq.gz").unlink()
    status, found = run("dictionary")
    assert status == 2 and "L2R1.fastq.gz is missing or incomplete" in found["- dictionary"]["note"]


def test_fine_mapped_variants():
    """One row for each variant: the highest PIP, and the effect in the tissue with the strongest association. Rows are repeated for every cell type."""
    rows = pd.DataFrame(
        [("chr1:5:A:G", "chr1_7_A_G_b38", "GTEx", 0.2, 3.0, 0.5), ("chr1:5:A:G", "chr1_7_A_G_b38", "GTEx", 0.2, 3.0, 0.5), ("chr1:5:A:G", "chr1_7_A_G_b38", "GTEx", 0.9, -8.0, -0.4),
         ("chr1:5:A:G", None, "UKBB", 1.0, 99.0, 7.0), ("chr2:6:C:T", "chr2_8_T_C_b38", "GTEx", 0.01, 4.0, 0.1), ("chr2:6:C:T", "chr2_8_T_C_b38", "GTEx", 0.02, -4.0, -0.3),
         ("chr3:7:G:A", None, "control", np.nan, 5.0, 0.6)],
        columns=["variant", "variant_hg38", "cohort", "pip", "z", "beta_marginal"])  # fmt: skip
    table = fine_mapped.fine_mapped(rows)
    assert table.reset_index().to_numpy().tolist() == [["1:5:A:G", 0.9, -0.4], ["2:6:C:T", 0.02, pytest.approx(0.1)]]  # the alleles of the second are exchanged in hg38
    assert [*table.reset_index().columns] == ["SNP", "PIP", "effect"]


@pytest.mark.parametrize(("alleles", "in_hg38", "sign"), [
    ("A:G", "A_G", 1), ("A:G", "G_A", -1), ("A:G", "T_C", 1), ("A:G", "C_T", -1),  # the last two on the other strand
    ("A:T", "A_T", 1), ("A:T", "T_A", None), ("C:G", "G_C", None),  # exchanged, or on the other strand?
    ("CTG:C", "CTG_C", 1), ("CTG:C", "C_CTG", -1), ("A:G", "A_C", None)])  # fmt: skip
def test_alleles_of_two_genome_builds(alleles, in_hg38, sign):
    (found,) = fine_mapped.orientation(pd.Series([f"chr1:5:{alleles}"]), pd.Series([f"chr1_7_{in_hg38}_b38"]))
    assert found == sign if sign else np.isnan(found)


def test_released_files_are_described_completely():
    """Every library of the driver has the files that its steps need in the real manifest."""
    release = run_encode.Release.__new__(run_encode.Release)
    release.rows = run_encode.read_manifest()
    accessions = {row["accession"] for row in release.rows}
    offsets = json.loads(run_encode.RELEASED_OFFSETS.read_text())
    for name, library in run_encode.LIBRARIES.items():
        assert {accession for pair in library.lanes for accession in pair} <= accessions
        assert set(offsets[name]["offsets"]) == set(library.cells)
        for tier in ("dict", "ref"):
            assert len(release.rows_for(tier=tier, library=name)) == (1 if library.lanes else 0)
        for cell in library.cells:
            assert len(release.rows_for(tier="counts", library=name, sample=cell)) == 1
    for library, cell in run_encode.EXPERIMENTS.values():
        assert release.rows_for(tier="model", library=library, role="activity", sample=cell)
        assert run_encode.LIBRARIES[library].lanes == () or release.rows_for(tier="countfq", library=library, sample=f"{cell.lower()}_r1")
