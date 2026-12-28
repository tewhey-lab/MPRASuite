"""The simulator is the source of known truth, so its own claims are checked here one by one."""

import csv
import gzip
import hashlib
import json
import math
import statistics
from collections import Counter, defaultdict
from pathlib import Path

import pytest
from click.testing import CliRunner

from mprasuite.simulate import (
    BARCODE_LINKER,
    END_LINKER,
    HOMOPOLYMER_OLIGOS,
    LINKER,
    READ_ARTEFACTS,
    SATMUT_SHARED_READS,
    SHARED_BARCODE_READS,
    WINDOWS,
    parse_samples,
    revcomp,
    simulate,
    simulate_library,
)

SMALL = {"reads": 6000, "variants": 24, "satmut_positions": 6, "samples": "DNA:2,K562:2", "count_depth": 3.0}


def read_gz(path):
    with gzip.open(path, "rt") as file:
        return file.read()


def fasta(path):
    lines = read_gz(path).splitlines()
    return dict(zip((name[1:] for name in lines[::2]), lines[1::2]))


def table(path):
    with open(path, newline="") as file:
        return list(csv.DictReader(file, delimiter="\t"))


def fastq(*paths):
    """(name, comment, sequence, quality) of every read."""
    for path in paths:
        lines = read_gz(path).splitlines()
        assert len(lines) % 4 == 0 and set(lines[2::4]) == {"+"}
        for header, seq, qual in zip(lines[::4], lines[1::4], lines[3::4]):
            assert header[0] == "@" and len(seq) == len(qual)
            yield (*header[1:].split(" "), seq, qual)


def contents(folder):
    """Digest of every file, uncompressed: compressed bytes may depend on the zlib version."""
    found = {}
    for path in sorted(Path(folder).rglob("*")):
        if path.is_file():
            data = gzip.decompress(path.read_bytes()) if path.suffix == ".gz" else path.read_bytes()
            found[str(path.relative_to(folder))] = hashlib.sha256(data).hexdigest()
    return found


@pytest.fixture(scope="module")
def library(tmp_path_factory):
    folder = tmp_path_factory.mktemp("library")
    summary = simulate_library(folder, 7, **SMALL)
    return folder, summary


@pytest.fixture(scope="module")
def pairs(library):
    folder, _ = library
    mates = [list(fastq(*sorted(folder.glob(f"SIM_L*_R{mate}.fastq.gz")))) for mate in (1, 2)]
    return list(zip(*mates))


@pytest.fixture(scope="module")
def reference(library):
    return fasta(library[0] / "SIM_reference.fa.gz")


def kind_of(pair):
    return pair[0][0].split(":")[-1]


# --- determinism ------------------------------------------------------------------------------------------


def test_same_seed_same_library_other_seed_other_library(library, tmp_path):
    simulate_library(tmp_path / "again", 7, **SMALL)
    assert contents(tmp_path / "again") == contents(library[0])
    simulate_library(tmp_path / "other", 8, **SMALL)
    differing = contents(tmp_path / "other")
    assert not set(differing.values()) & set(contents(library[0]).values()) - {contents(library[0])["samples.tsv"]}


def test_content_is_the_same_everywhere(library):
    """Fails if a numpy version or a CPU gives other numbers, or if the simulator was changed. After a change
    made on purpose, put in the new value: golden data keep their own copy of their input."""
    digest = hashlib.sha256(json.dumps(contents(library[0]), sort_keys=True).encode()).hexdigest()
    assert digest == "46b95cb6c5ae8495236b345b729cd8094d8f62c53bfa9845ec94180b14ab6ccf"


def test_more_reads_do_not_change_the_oligos(library, tmp_path):
    simulate_library(tmp_path, 7, **{**SMALL, "reads": 9000})
    before, after = contents(library[0]), contents(tmp_path)
    for name in ("SIM_reference.fa.gz", "SIM_attributes.tsv", "truth/activity.tsv"):
        assert before[name] == after[name]
    assert before["SIM_L001_R1.fastq.gz"] != after["SIM_L001_R1.fastq.gz"]


# --- library ----------------------------------------------------------------------------------------------


def test_reference_holds_every_oligo_once(library, reference):
    ids = [row["ID"] for row in table(library[0] / "SIM_attributes.tsv")]
    listed = [name for entry in reference for name in (entry[1:-1].split(";") if entry[0] == "(" else [entry])]
    assert sorted(listed) == sorted(ids) and len(set(ids)) == len(ids)
    assert len(set(reference.values())) == len(reference)
    assert any(entry[0] == "(" for entry in reference), "no two oligos share a sequence"
    assert max(map(len, reference.values())) == 200 and min(map(len, reference.values())) > 190


def test_alleles_differ_at_the_variant_only(library, reference):
    sequence = {name: seq for entry, seq in reference.items() for name in entry.strip("()").split(";")}
    before = dict(WINDOWS.values())
    alleles = defaultdict(dict)
    for row in table(library[0] / "SIM_attributes.tsv"):
        if row["allele"] != "NA":
            alleles[row["SNP"], row["window"], row["haplotype"]][row["allele"]] = row
    assert len(alleles) > 24 and {window for _, window, _ in alleles} == {"left", "center", "right"}
    assert {haplotype for *_, haplotype in alleles} == {"ref", "alt"}
    indels = 0
    for (_, window, _), pair in alleles.items():
        ref, alt = (sequence[pair[allele]["ID"]] for allele in ("ref", "alt"))
        n, (r, a) = before[window], (pair["ref"]["ref_allele"], pair["ref"]["alt_allele"])
        assert ref[:n] == alt[:n] and ref[n:n + len(r)] == r and alt[n:n + len(a)] == a
        assert ref[n + len(r):] == alt[n + len(a):]
        assert max(len(ref), len(alt)) == 200
        indels += len(r) != len(a)
    assert indels > 5


def test_saturation_block_has_every_mutant_of_both_alleles(library, reference):
    sequence = {name: seq for entry, seq in reference.items() for name in entry.strip("()").split(";")}
    rows = [row for row in table(library[0] / "SIM_attributes.tsv") if row["sat_mut"] != "NA"]
    assert len(rows) == 2 * (1 + 3 * SMALL["satmut_positions"]) and len({row["sat_ref_parent"] for row in rows}) == 1
    for parent in {row["sat_ref"] for row in rows}:
        original = sequence[parent + ":m0"]
        mutants = [row for row in rows if row["sat_ref"] == parent and row["sat_mut"] != "m0"]
        for row in mutants:
            old, position, new = row["sat_mut"][1], int(row["sat_mut"][2:-1]), row["sat_mut"][-1]
            seq = sequence[row["ID"]]
            assert original[position - 1] == old and seq == original[:position - 1] + new + original[position:]
        assert len({row["sat_mut"] for row in mutants}) == 3 * SMALL["satmut_positions"]
    assert all(row["sat_ref_parent"] == "NA" for row in table(library[0] / "SIM_attributes.tsv") if row["sat_mut"] == "NA")


def test_controls_and_multiple_projects(library):
    projects = Counter(row["project"] for row in table(library[0] / "SIM_attributes.tsv"))
    assert projects["negCtrl"] == 20 and any("," in project and "expCtrl" in project for project in projects)


def test_library_without_saturation_block(tmp_path):
    simulate_library(tmp_path, 7, **{**SMALL, "satmut_positions": 0})
    rows = table(tmp_path / "SIM_attributes.tsv")
    assert "sat_mut" not in rows[0] and not any("," in row["project"] for row in rows)


# --- reads ------------------------------------------------------------------------------------------------


def test_layout_of_clean_reads(library, pairs, reference):
    """Barcode, linker, reverse complement of the oligo, end linker; the mates overlap in the middle."""
    oligos, seen = set(reference.values()), 0
    damaged = {row["barcode"] for row in table(library[0] / "truth" / "barcodes.tsv") if row["synthesis_errors"] != "0"}
    for (_, _, r1, _), (_, _, r2, _) in (pair for pair in pairs if kind_of(pair) == "clean" and pair[0][2][:20] not in damaged):
        assert len(r1) == len(r2) == 150 and r1[20:58] == LINKER
        end = revcomp(r2)
        assert end.endswith(END_LINKER)
        overlap = next(n for n in range(10, 100) if r1[-n:] == end[:n])
        oligo = revcomp((r1 + end[overlap:])[58:-16])
        assert oligo in oligos
        seen += 1
    assert seen > 300


def test_mates_and_lanes(library, pairs):
    folder, summary = library
    assert len(pairs) == SMALL["reads"] == sum(summary["read_classes"].values())
    assert all(a[0] == b[0] and a[1][0] == "1" and b[1][0] == "2" for a, b in pairs)
    assert len({a[0] for a, _ in pairs}) == len(pairs)
    sizes = [len(list(fastq(path))) for path in sorted(folder.glob("SIM_L*_R1.fastq.gz"))]
    assert sizes == [3000, 3000]


def test_every_artefact_occurs_and_looks_like_it(pairs, library):
    by_kind = defaultdict(list)
    for pair in pairs:
        by_kind[kind_of(pair)].append((pair[0][2], pair[1][2]))
    assert {kind: len(found) for kind, found in by_kind.items()} == library[1]["read_classes"]
    assert set(by_kind) == {"regular", "clean", *READ_ARTEFACTS} and min(map(len, by_kind.values())) >= 10

    def linked(r1):
        return BARCODE_LINKER in r1[16:30]

    assert not any(linked(r1) for kind in ("nolinker", "foreign") for r1, _ in by_kind[kind])
    assert sum(linked(r1) for r1, _ in by_kind["regular"]) > 0.95 * len(by_kind["regular"])
    assert all("N" in r1 + r2 for r1, r2 in by_kind["uncalled"])
    assert not any("N" in r1 + r2 for kind, found in by_kind.items() if kind != "uncalled" for r1, r2 in found)
    assert all(30 <= min(len(r1), len(r2)) < 150 for r1, r2 in by_kind["short"])


def test_qualities_state_the_error_rate(pairs, reference):
    """Compare regular reads of the linker, whose sequence is known, with it."""
    errors, expected, bases = 0, 0.0, 0
    for (_, _, r1, q1), _ in pairs:
        for base, true, quality in zip(r1[26:50], LINKER[6:30], q1[26:50]):
            if r1[20:26] == BARCODE_LINKER and "N" not in r1:
                errors, bases = errors + (base != true), bases + 1
                expected += 10 ** (-(ord(quality) - 33) / 10)
    assert bases > 100_000 and errors == pytest.approx(expected, rel=0.25)


def test_barcodes_shared_at_exact_ratios(library, pairs):
    truth = defaultdict(list)
    for row in table(library[0] / "truth" / "barcodes.tsv"):
        if row["kind"].startswith("shared"):
            truth[row["kind"], row["barcode"]].append(int(row["reads"]))
    for kind, wanted in (("shared", SHARED_BARCODE_READS), ("shared_satmut", SATMUT_SHARED_READS)):
        found = Counter(tuple(sorted(reads, reverse=True)) for (k, _), reads in truth.items() if k == kind)
        assert found == Counter({reads: 2 * n for reads, n in Counter(wanted).items()})  # without and with an error
    sequenced = Counter(r1[:20] for (_, _, r1, _), _ in (pair for pair in pairs if kind_of(pair) == "clean"))
    assert all(sequenced[barcode] == sum(reads) for (_, barcode), reads in truth.items())


def test_homopolymer_barcodes_belong_to_many_oligos(library):
    found = defaultdict(set)
    for row in table(library[0] / "truth" / "barcodes.tsv"):
        if row["kind"] == "homopolymer":
            found[row["barcode"][0]].add(row["oligo"])
    assert {base: len(oligos) for base, oligos in found.items()} == HOMOPOLYMER_OLIGOS


def test_truth_states_long_barcodes_as_the_reads_show_them(library, pairs):
    """A barcode with inserted bases: `match` and the tag reads see its first 20 bases, the old scripts saw its last."""
    rows = [row for row in table(library[0] / "truth" / "barcodes.tsv") if int(row["reads"])]
    longer = [row for row in rows if row["barcode"] != row["legacy_barcode"]]
    assert len(longer) > 3 and {row["kind"] for row in longer} == {"barcode_indel"}
    starts = {r1[:22] for (_, _, r1, _), _ in pairs}
    for row in longer:
        extra = next(n for n in (1, 2) if row["barcode"][n:] == row["legacy_barcode"][:-n])
        assert row["barcode"] + row["legacy_barcode"][-extra:] in {start[:20 + extra] for start in starts}


def test_truth_counts_the_reads(library):
    rows = table(library[0] / "truth" / "barcodes.tsv")
    assert sum(int(row["reads"]) for row in rows) == SMALL["reads"]
    kinds = Counter(row["kind"] for row in rows)
    assert {"regular", "barcode_indel", "truncated", "unlisted", "linker_error"} <= set(kinds)
    assert all((row["oligo"] == "*") == (row["kind"] == "unlisted") for row in rows)


# --- counts -----------------------------------------------------------------------------------------------


@pytest.fixture(scope="module")
def deep(tmp_path_factory):
    """Few oligos, sequenced deeply, so that activities can be read off the counts."""
    folder = tmp_path_factory.mktemp("deep")
    summary = simulate_library(folder, 11, reads=3000, reads_per_barcode=6.0, variants=12, satmut_positions=0,
                               samples="DNA:2,K562:2", count_depth=30.0, rna_only_oligos=2)
    oligo = {row["barcode"]: row["oligo"] for row in table(folder / "truth" / "barcodes.tsv") if row["kind"] == "regular"}
    totals = defaultdict(Counter)
    for sample in ("plasmid_r1", "plasmid_r2", "k562_r1", "k562_r2"):
        for _, _, seq, _ in fastq(*sorted((folder / "counts").glob(f"{sample}_L*.fastq.gz"))):
            if seq[:20] in oligo:
                totals[sample.split("_")[0]][oligo[seq[:20]]] += 1
    return folder, summary, totals


def test_counts_follow_the_simulated_activity(deep):
    folder, summary, totals = deep
    truth = {row["ID"]: float(row["K562"]) for row in table(folder / "truth" / "activity.tsv")}
    scale = sum(summary["count_reads"][f"plasmid_r{r}"] for r in (1, 2))
    pairs = [(truth[name.strip("()").split(";")[0]], math.log2(totals["k562"][name] / n))
             for name, n in totals["plasmid"].items() if n > 100 and totals["k562"][name] and scale]
    assert len(pairs) > 40
    slope, _ = statistics.linear_regression(*zip(*pairs))
    assert statistics.correlation(*zip(*pairs)) > 0.95 and slope == pytest.approx(1, abs=0.1)


def test_alleles_have_the_stated_skew(deep):
    activity = {row["ID"]: float(row["K562"]) for row in table(deep[0] / "truth" / "activity.tsv")}
    skews = [activity[name.replace(":R:w", ":A:w")] - value for name, value in activity.items() if ":R:w" in name]
    assert sum(abs(skew) < 0.1 for skew in skews) > len(skews) / 2 and max(map(abs, skews)) > 0.5


def test_some_oligos_have_no_plasmid_reads(deep):
    _, summary, totals = deep
    assert len(summary["rna_only"]) == 2
    for name in summary["rna_only"]:
        assert totals["k562"][name] > 0 and totals["plasmid"][name] == 0


def test_count_reads_have_short_reads_and_unknown_barcodes(deep):
    folder, summary, _ = deep
    reads = [seq for _, _, seq, _ in fastq(*sorted((folder / "counts").glob("k562_r1_L*.fastq.gz")))]
    assert len(reads) == summary["count_reads"]["k562_r1"]
    known = {row["barcode"] for row in table(folder / "truth" / "barcodes.tsv")}
    lengths = Counter(map(len, reads))
    assert set(lengths) == {12, 26} and lengths[12] > 10
    assert 0.02 < sum(seq[:20] not in known for seq in reads) / len(reads) < 0.3
    assert any("N" in seq for seq in reads)


def test_samples_table(library):
    lines = (library[0] / "samples.tsv").read_text().splitlines()
    assert lines == ["plasmid_r1\tDNA\tDNA", "plasmid_r2\tDNA\tDNA", "k562_r1\tK562\tRNA", "k562_r2\tK562\tRNA"]


# --- options ----------------------------------------------------------------------------------------------


@pytest.mark.parametrize("text", ["", "K562:3", "DNA:3", "DNA:0,K562:3", "DNA,K562", "DNA:3,K562:x", "DNA:3,K562:3,K562:2"])
def test_unusable_samples(text):
    with pytest.raises(ValueError, match="--samples"):
        parse_samples(text)


@pytest.mark.parametrize("options", [{"reads": 100}, {"variants": 0}, {"satmut_positions": 201}, {"lanes": 0}, {"read_length": 10},
                                     {"variants": 1}])
def test_unusable_options(options, tmp_path):
    with pytest.raises(ValueError):
        simulate_library(tmp_path, 1, **{**SMALL, **options})


def test_command_line(tmp_path):
    result = CliRunner().invoke(simulate, ["--outdir", str(tmp_path / "a"), "--seed", "7", "--reads", "6000", "--variants", "24",
                                           "--satmut-positions", "6", "--samples", "DNA:2,K562:2", "--count-depth", "3", "--id", "LIB"])
    assert result.exit_code == 0, result.output
    assert (tmp_path / "a" / "LIB_L002_R2.fastq.gz").exists()
    result = CliRunner().invoke(simulate, ["--outdir", str(tmp_path / "b"), "--seed", "7", "--samples", "K562:3"])
    assert result.exit_code == 2 and "must name DNA" in result.output
