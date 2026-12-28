"""The five measures that compare two pipelines: do they give what a few barcodes give by hand, and do they notice planted failures, each the ones that should?"""

from __future__ import annotations

import gzip
import json
import os
import subprocess
import sys
from dataclasses import dataclass
from pathlib import Path

import harness
import numpy as np
import pandas as pd
import pytest

HERE = Path(__file__).parent
sys.path.insert(0, str(HERE))

import measures
from measures import BAD, OK, UNKNOWN

from mprasuite.model.inputs import member_ids

COLUMNS = ["Barcode", "Oligo", "plasmid_r1", "plasmid_r2", "k562_r1"]
# The oligos x and y have the same sequence. B counts 20 plasmid reads
A = [("AAAA", "(x;y)", 4, 0, 2), ("AAAC", "(x;y)", 3, 1, 0), ("AAAG", "z", 2, 2, 5), ("AAAT", "z", 1, 1, 1), ("CCCC", "z", 3, 0, 7)]
B = [("AAAA", "x", 4, 0, 2), ("AAAC", "y", 3, 1, 6), ("AAAG", "z", 2, 2, 0), ("AAAT", "w", 1, 1, 1),
     ("GGGA", "w", 2, 0, 0), ("GGGC", "w", 1, 0, 0), ("GGGG", "w", 1, 1, 0), ("GGGT", "w", 0, 1, 9)]  # fmt: skip


def write(path: Path, rows, columns=COLUMNS) -> Path:
    pd.DataFrame(rows, columns=columns).to_csv(path, sep="\t", index=False)
    return path


def write_dictionary(path: Path, rows) -> Path:
    """Rows of barcode, oligos, reads and flag"""
    path.write_text("".join(f"{barcode}\t{oligos}\t{reads}\t{reads}\t{flag}\t{flag}\t0.000\t*\t*\tNA\n" for barcode, oligos, reads, flag in rows))
    return path


def by_name(result: dict) -> dict[str, dict]:
    return {line["name"]: line for line in result["measures"]}


def values(result: dict) -> dict[str, float]:
    return {name: line["value"] for name, line in by_name(result).items()}


def not_normal(result: dict) -> set[int]:
    return {line["measure"] for line in result["measures"] if line["verdict"] == BAD}


# --- by hand ---------------------------------------------------------------------------------------


@pytest.fixture
def tables(tmp_path):
    return write(tmp_path / "a", A), write(tmp_path / "b", B)


def test_barcodes_of_two_tables(tables):
    result, lists = measures.compare(*tables)
    found = values(result)
    assert found["same oligo"] == 3 / 4  # x and y are the same oligo, z and w are not
    assert found["lost"] == 6 / 20 and found["gained"] == 3 / 20
    # AAAA, AAAC and AAAG are on the same oligo, with 2, 3 and 3 counts. Only A has the RNA of AAAG, and only B that of AAAC. Where both have none, there is nothing to compare
    assert found["same counts"] == 6 / 8 and by_name(result)["same counts"]["replicates"] == {"plasmid_r1": 1, "plasmid_r2": 1, "k562_r1": 1 / 3}
    assert found["same counts: fewest"] == 1 / 3 and "k562_r1" in by_name(result)["same counts: fewest"]["what"]
    assert not_normal(result) == {6, 7, 9}
    assert result["A"]["barcodes"] == 5 and result["B"]["barcodes"] == 8
    assert lists["lost_oligos"].to_dict("records") == [{"oligo": "w", "reads_in_B": 8, "barcodes_in_B": 5, "reads_lost": 6, "barcodes_lost": 4}]
    assert lists["other_oligo"].to_dict("records") == [{"barcode": "AAAT", "oligo_in_A": "z", "oligo_in_B": "w", "reads": 2, "RNA_k562": 1}]


def test_the_dictionary_says_why_a_barcode_is_missing(tables, tmp_path):
    a = write_dictionary(tmp_path / "a.ct.parsed", [("GGGA", "w,z", 5, 1), ("GGGC", "*", 5, 2), ("GGGT", "w", 5, 0), ("AAAA", "(x;y)", 5, 0)])
    b = write_dictionary(tmp_path / "b.ct.parsed", [("CCCC", "z", 1, 2)])
    lines = by_name(measures.compare(*tables, a, b)[0])
    # GGGA, GGGC, GGGG and GGGT have 2, 1, 2 and 1 of the 20 plasmid reads
    expected = {"lost: conflict": 2 / 20, "lost: poor match": 1 / 20, "lost: not in the dictionary": 2 / 20, "lost: not counted": 1 / 20, "gained: poor match": 3 / 20}
    assert {name: line["value"] for name, line in lines.items() if line.get("of") in ("lost", "gained")} == expected
    assert all(lines[name]["barcodes"] == 1 and lines[name]["verdict"] is None for name in expected)
    only_a = by_name(measures.compare(*tables, dictionary_a=a)[0])
    assert {name for name, line in only_a.items() if line.get("of") in ("lost", "gained")} == {name for name in expected if name.startswith("lost")}


def test_barcodes_without_reads_or_with_n_are_left_out(tables, tmp_path):
    """The tables of the old pipeline also have barcodes that were only seen in other cell types."""
    others = [("AANA", "z", 90, 90, 90), ("TTTT", "z", 0, 0, 0)]
    before = measures.compare(*tables)[0]
    for a, b in ((A + others, B), (A, B + others), (A + others, B + others)):
        after = measures.compare(write(tmp_path / "a", a), write(tmp_path / "b", b))[0]
        assert after["measures"] == before["measures"] and after["B"]["barcodes"] == 8


def test_other_columns_order_and_compression_do_not_matter(tables, tmp_path):
    before = measures.compare(*tables)[0]
    table = pd.DataFrame(A[::-1], columns=COLUMNS).assign(Error="0.000", CIGAR="200=", MD="200", hepg2_r1=1)
    table["Aln_Start:Stop"] = "1:200"
    packed = tmp_path / "packed"  # the content tells that it is compressed, not the name
    packed.write_bytes(gzip.compress(table[["Barcode", "Oligo", "Error", "CIGAR", "MD", "Aln_Start:Stop", "k562_r1", "hepg2_r1", "plasmid_r2", "plasmid_r1"]].to_csv(sep="\t", index=False).encode()))
    after = measures.compare(packed, tables[1])[0]
    assert values(after) == values(before)
    assert after["left out"] == ["only A has hepg2_r1"] and before["left out"] == []


def test_the_list_of_barcodes_ends(tmp_path, monkeypatch):
    monkeypatch.setattr(measures, "LISTED", 2)
    a, b = (write(tmp_path / name, [("AAAA", name, 1, 0, 0), ("AAAC", name, 5, 0, 0), ("AAAG", name, 2, 1, 0)]) for name in "ab")
    assert measures.compare(a, b)[1]["other_oligo"]["barcode"].tolist() == ["AAAC", "AAAG"]


def test_oligos_with_the_same_sequence():
    oligos = measures.Oligos(["a", "(b;c)", "c", "(d;a)", "e(+)", "(c;f)", "b"])
    assert all(oligos.number[member] == number for number, name in enumerate(oligos.names) for member in measures.members(name))
    assert sorted(map(set, map(measures.members, oligos.names)), key=len, reverse=True) == [{"b", "c", "f"}, {"a", "d"}, {"e(+)"}]
    column = pd.Series(["(d;a)", "a", "(c;b)", "f"], dtype="category")
    first, second, third, fourth = oligos.of(column)
    assert first == second != third == fourth
    for name in ("(a;b)", "4:1:A:C:R:wC", "e(+)", "(16:1:C:G:R:wL;16:2:A:T:R:wR)"):  # as MPRASuite takes such names apart
        assert measures.members(name) == member_ids(name)


def test_dictionaries_alone(tmp_path):
    a = write_dictionary(tmp_path / "a", [("AAAA", "(x;y)", 10, 0), ("AAAC", "z", 5, 0), ("AAAG", "z", 5, 0), ("AAAT", "x,z", 4, 1), ("CCCC", "z", 6, 0), ("ANAA", "z", 99, 0)])
    b = write_dictionary(tmp_path / "b", [("AAAA", "x", 9, 0), ("AAAC", "z", 5, 0), ("AAAG", "w", 6, 0), ("AAAT", "x", 4, 0), ("GGGG", "w", 1, 0), ("TTTT", "*", 9, 2), ("ANAA", "z", 99, 0)])
    result, lists = measures.compare(dictionary_a=a, dictionary_b=b)
    lines = by_name(result)
    # B has 25 reads of barcodes with one oligo. TTTT has none, and those with N do not count
    expected = {"same oligo": 2 / 3, "lost": 5 / 25, "lost: conflict": 4 / 25, "lost: not in the dictionary": 1 / 25, "gained": 6 / 25, "gained: not in the dictionary": 6 / 25}
    assert {name: line["value"] for name, line in lines.items() if line["value"] is not None} == expected and lines["lost"]["barcodes"] == 2
    assert not_normal(result) == {6, 7}
    assert {name: line["why"] for name, line in lines.items() if line["verdict"] == UNKNOWN} == dict.fromkeys(("gained right", "lost right", "same counts", "slope"), "it takes the counts, --a and --b")
    assert lists["other_oligo"].to_dict("records") == [{"barcode": "AAAG", "oligo_in_A": "z", "oligo_in_B": "w", "reads": 6}]


@pytest.mark.parametrize("kept, known, missing", [
    (["plasmid_r1", "plasmid_r2"], {"same oligo", "lost", "gained", "same counts"}, "there is no RNA replicate in both tables"),
    (["k562_r1"], {"same oligo", "same counts"}, "there is no plasmid replicate in both tables"),
])  # fmt: skip
def test_without_rna_or_plasmid(tables, tmp_path, kept, known, missing):
    b = write(tmp_path / "b", pd.DataFrame(B, columns=COLUMNS)[["Barcode", "Oligo", *kept]], None)
    lines = by_name(measures.compare(tables[0], b, dictionary_a=write_dictionary(tmp_path / "d", [("GGGG", "w", 1, 1)]))[0])
    assert {name for name, line in lines.items() if line["value"] is not None and "of" not in line} == known
    assert {line["why"] for line in lines.values() if line["verdict"] == UNKNOWN} == {missing}
    assert {"gained right", "lost right", "slope"} <= {name for name, line in lines.items() if line["verdict"] == UNKNOWN}


def test_nothing_in_common(tmp_path):
    a, b = write(tmp_path / "a", A[:1]), write(tmp_path / "b", B[4:])
    lines = by_name(measures.compare(a, b)[0])
    assert lines["lost"]["value"] == 1 and lines["lost"]["verdict"] == BAD
    assert lines["same oligo"]["why"] == "no barcode is in both" and lines["same counts"]["why"] == "no barcode is on the same oligo in both"
    assert lines["slope"]["verdict"] == lines["correlation"]["verdict"] == UNKNOWN


def noise_free(right: int) -> tuple[list, list]:
    """60 oligos with an activity of 4 or 1, so that the mean is 2.5: 30 barcodes of each in both tables, and 12 only in A, of which `right` have the RNA of the oligo and the others that of
    the average molecule. All barcodes have 10 plasmid reads."""
    both, gained = [], []
    for oligo in range(60):
        activity = 4 if oligo % 2 else 1
        both += [(f"B{oligo}.{i}", f"o{oligo}", 10, 0, 10 * activity) for i in range(30)]
        gained += [(f"G{oligo}.{i}", f"o{oligo}", 10, 0, 10 * activity if i < right else 25) for i in range(12)]
    return both, gained


@pytest.mark.parametrize("right", [12, 9, 6, 0])
def test_share_on_the_right_oligo(tmp_path, right):
    both, gained = noise_free(right)
    more, fewer = write(tmp_path / "more", both + gained), write(tmp_path / "fewer", both)
    for name, a, b in (("gained", more, fewer), ("lost", fewer, more)):
        line = by_name(measures.compare(a, b)[0])[f"{name} right"]
        assert line["value"] == pytest.approx(right / 12, abs=0.02) and line["error"] < 0.01
        assert line["verdict"] == (None if name == "lost" else OK if right == 12 else BAD)


def test_single_barcodes_and_oligos_do_not_decide(tmp_path):
    both, gained = noise_free(9)
    line = lambda: by_name(measures.compare(write(tmp_path / "a", both + gained), write(tmp_path / "b", both))[0])["gained right"]
    # an oligo with 190 plasmid reads in both tables, which are too few to know its activity: there is no RNA by chance
    both += [(f"R{i}", "rare", 10, 0, 0) for i in range(19)]
    gained += [(f"r{i}", "rare", 10, 0, 40) for i in range(200)]
    assert line()["value"] == pytest.approx(9 / 12, abs=0.03) and line()["error"] < 0.01
    # one that really is without RNA, and a barcode that has most of the RNA
    both += [(f"S{i}", "silent", 10, 0, 0) for i in range(30)]
    gained += [(f"s{i}", "silent", 10, 0, 0) for i in range(9)] + [(f"t{i}", "silent", 10, 0, 25) for i in range(3)]
    assert line()["value"] == pytest.approx(9 / 12, abs=0.1)
    gained[0] = (*gained[0][:4], 10**7)
    assert line()["value"] == pytest.approx(9 / 12, abs=0.1)


def test_cell_types_that_tell_nothing(tmp_path):
    """In the second the RNA has nothing to do with the oligos, and the third has none at all."""
    both, gained = noise_free(9)
    random = np.random.RandomState(1)
    more = pd.DataFrame(both + gained, columns=COLUMNS)
    more = more.assign(hepg2_r1=random.poisson(random.gamma(0.2, 100, len(more))), a549_r1=0)
    result = measures.compare(write(tmp_path / "a", more, None), write(tmp_path / "b", more[: len(both)], None))[0]
    line = by_name(result)["gained right"]
    assert result["replicates"].keys() == {"DNA", "k562", "hepg2", "a549"} and line["value"] == pytest.approx(9 / 12, abs=0.03) and line["error"] < 0.02


def test_scale_of_noisy_barcodes(tmp_path):
    """With 25 noisy barcodes, the activity of an oligo is not well known, and even right barcodes seem to fit it badly. The undisputed barcodes show how badly, but only if none of them is
    judged by its own RNA."""
    random = np.random.RandomState(1)
    oligo = np.arange(400).repeat(45)
    rna = random.poisson(10 * random.gamma(0.25, 4, len(oligo)) * 2 ** random.normal(0, 0.7, 400)[oligo])
    table = pd.DataFrame({"Barcode": [f"B{i}" for i in range(len(oligo))], "Oligo": [f"o{i}" for i in oligo], "plasmid_r1": 10, "k562_r1": rna})
    a, b = write(tmp_path / "a", table, None), write(tmp_path / "b", table[np.arange(len(oligo)) % 45 < 25], None)
    line = by_name(measures.compare(a, b)[0])["gained right"]
    assert abs(line["value"] - 1) < 2 * line["error"] and line["error"] < 0.1, line


def test_when_the_gained_barcodes_are_not_judged(tmp_path):
    both, gained = noise_free(12)
    b = write(tmp_path / "b", both)
    line = lambda rows: by_name(measures.compare(write(tmp_path / "a", both + rows), b)[0])["gained right"]
    assert line(gained[:500])["verdict"] == OK
    few = line(gained[:499])
    assert few["verdict"] == UNKNOWN and few["why"] == "there are 499 barcodes, and it takes 500" and few["value"] is None
    # 720 barcodes, of which 17 have a plasmid read, and B counts 18,000
    unseen = line([(barcode, oligo, int(i < 17), 0, rna) for i, (barcode, oligo, _, _, rna) in enumerate(gained)])
    assert unseen["verdict"] == UNKNOWN and unseen["why"] == "they have 0.09% of the plasmid reads, and it takes 0.1%"
    silent = line([(barcode, oligo, dna, 0, 0) for barcode, oligo, dna, _, _ in gained])
    assert silent["verdict"] == UNKNOWN and silent["why"] == "the RNA does not tell" and silent["value"] is None
    # RNA that has nothing to do with the plasmid reads or the oligo: the estimate is vague, but it is clear that the oligos are not the right ones
    noise = line([(barcode, oligo, dna, 0, 1000 * (i % 31 == 0)) for i, (barcode, oligo, dna, _, _) in enumerate(gained)])
    assert noise["verdict"] == BAD and noise["error"] > 0.05 and noise["value"] + 2 * noise["error"] < 0.95


def test_chance_is_not_called_a_problem(tmp_path, monkeypatch):
    both, gained = noise_free(12)
    a, b = write(tmp_path / "a", both + gained), write(tmp_path / "b", both)
    chance, vague = "less than two standard errors below the limit, which can be chance", "the standard error must be below 5%"
    for value, error, verdict, why in ((0.951, 0.04, OK, None), (0.949, 0.0004, BAD, None), (0.949, 0.001, UNKNOWN, chance), (0.87, 0.039, BAD, None), (0.88, 0.04, UNKNOWN, chance),
                                       (0.99, 0.05, UNKNOWN, vague), (0.86, 0.05, UNKNOWN, vague), (0.77, 0.08, BAD, None)):  # fmt: skip
        monkeypatch.setattr(measures, "on_right_oligo", lambda *_, found=(value, error): found)
        lines = by_name(measures.compare(a, b)[0])
        line = lines["gained right"]
        assert (line["value"], line["verdict"], line.get("why")) == (value, verdict, why)


def rows_of(oligos: dict[str, tuple]) -> list[tuple]:
    """{oligo: (barcodes, counts of each)}"""
    return [(f"{oligo}{i}", oligo, *counts) for oligo, (barcodes, *counts) in oligos.items() for i in range(barcodes)]


def test_activity():
    """Four oligos with 20 plasmid reads each. In the first replicate they have 10, 20, 50 and 20 of 100 RNA reads, and in the second, which is deeper, 30, 60, 150 and none of 240."""
    table = pd.DataFrame(rows_of({"a": (10, 1, 3), "b": (10, 2, 6), "c": (10, 5, 15), "once": (10, 2, 0), "few": (9, 0, 0)}), columns=["Barcode", "Oligo", "r1", "r2"])
    oligo = table["Oligo"].map({"a": 0, "b": 1, "c": 2, "once": 3, "few": 4}).to_numpy()
    counts = {name: table[name].to_numpy() for name in ("r1", "r2")}
    found = measures.activity(measures.Table(table.index, table["Barcode"], oligo, counts, reads=np.where(oligo < 4, 2, 0)), ["r1", "r2"], 6)
    first, second = (np.log2(np.array(reads) / sum(reads) / (1 / 4)) for reads in ([10, 20, 50, 20], [30, 60, 150]))
    assert found[:3] == pytest.approx((first[:3] + second) / 2) and np.isnan(found[3:]).all()  # one replicate without RNA, too few barcodes, no barcode
    # a replicate that failed does not take the others with it
    counts["r3"] = np.zeros(len(table), dtype=int)
    failed = lambda names: measures.activity(measures.Table(table.index, table["Barcode"], oligo, counts, reads=np.where(oligo < 4, 2, 0)), names, 6)
    assert np.array_equal(failed(["r1", "r2", "r3"]), found, equal_nan=True) and np.isnan(failed(["r3"])).all()


# a is listed once for each of its projects. c2 and d2 have the sequences of c and d, and h2 and h3 that of h
ATTRIBUTES = pd.DataFrame(
    [("a", "v1", "ref"), ("b", "v1", "alt"), ("a", "v1", "ref"), ("c", "v2", "ref"), ("d", "v2", "alt"), ("e", "v3", "ref"), ("f", "v3", "alt"), ("g", "v4", "ref"), ("h", "v4", "alt"),
     ("a2", "v5", "ref"), ("i", "v6", "ref"), ("j", "v6", "alt"), ("k", "v6", "alt"), ("c2", "v7", "ref"), ("d2", "v7", "alt"), ("h2", "v8", "ref"), ("h3", "v8", "alt"), ("control", "NA", "NA")],
    columns=["ID", "SNP", "allele"]).assign(window="c", strand="fwd", haplotype="ref")  # fmt: skip


def test_variants(tmp_path):
    ratios = {"a": 1, "b": 2, "(c;c2)": 4, "(d;d2)": 4, "e": 1, "f": 8, "g": 1, "(h;h2;h3)": 1, "i": 2, "j": 2, "k": 2, "a2": 2}
    b = {oligo: (10, 2, 0, rna) for oligo, rna in ratios.items()} | {"g": (9, 2, 0, 1)}
    # The alleles of v1 differ by log2(3) instead of 1, and those of v2 by 0.32 instead of 0. f, of v3, has too few barcodes in A, and g, of v4, in B. v5 has one allele, and v6 two
    # alternative ones. v7 has the oligos of v2, and in v8 both alleles have the same oligo
    a = b | {"b": (10, 2, 0, 3), "(d;d2)": (10, 2, 0, 5), "f": (9, 2, 0, 8)}
    attributes = write(tmp_path / "attributes", ATTRIBUTES, None)
    result, lists = measures.compare(write(tmp_path / "a", rows_of(a)), write(tmp_path / "b", rows_of(b)), attributes=attributes)
    moved = by_name(result)["moved"]
    assert moved["value"] == 2 / 3 and moved["verdict"] == BAD and (moved["variants"], moved["gone"], moved["cell"]) == (3, 1, "k562")
    table = lists["moved_variants"].set_index("SNP")
    assert table.index.tolist() == ["v3", "v1"] and table.loc["v1", ["ref", "alt", "cell_type"]].tolist() == ["a", "b", "k562"]
    assert table.loc["v1", ["difference_A", "difference_B", "moved"]].tolist() == pytest.approx([np.log2(3), 1, np.log2(3) - 1])
    assert table.loc["v3", "difference_B"] == pytest.approx(3) and table.loc["v3", ["difference_A", "moved"]].isna().all()
    # the same with the old names of the columns, and without haplotypes
    old = write(tmp_path / "old", ATTRIBUTES.drop(columns="haplotype").rename(columns={"allele": "Allele"}), None)
    assert values(measures.compare(tmp_path / "a", tmp_path / "b", attributes=old)[0])["moved"] == 2 / 3
    assert by_name(measures.compare(tmp_path / "a", tmp_path / "b")[0])["moved"]["why"] == "it takes --attributes"


def test_slope(tmp_path):
    """If all ratios are squared, the slope of their logarithms is 2, and the correlation stays 1."""
    b = {"a": (10, 2, 0, 1), "b": (10, 2, 0, 2), "c": (10, 2, 0, 4)}
    a = {"a": (10, 2, 0, 1), "b": (10, 2, 0, 4), "c": (10, 2, 0, 16)}
    lines = by_name(measures.compare(write(tmp_path / "a", rows_of(a)), write(tmp_path / "b", rows_of(b)))[0])
    assert lines["slope"]["value"] == pytest.approx(2) and lines["slope"]["verdict"] == BAD and lines["slope"]["oligos"] == 3
    assert lines["correlation"]["value"] == pytest.approx(1) and lines["correlation"]["verdict"] == OK


def test_cell_types(tables, tmp_path):
    names = ["plasmid_r1", "Plasmid_2", "DNA_r1", "dna3", "K562_r10", "K562_2", "HepG2_24h_r1", "SK_N_SH_R2", "A549"]
    assert list(measures.cell_types(names, None).values()) == ["DNA"] * 4 + ["K562", "K562", "HepG2_24h", "SK_N_SH", "A549"]
    condition = tmp_path / "condition.txt"
    condition.write_text("plasmid_r1\tDNA\nk562_r1\tK562\nhepg2_r1\tHepG2\n")
    result, lists = measures.compare(*tables, condition=condition)
    assert result["replicates"] == {"DNA": ["plasmid_r1"], "K562": ["k562_r1"]} and result["left out"] == ["condition.txt does not have plasmid_r2"]
    # without plasmid_r2, GGGT has no plasmid read and AAAG has two, so that B counts 14
    assert values(result)["lost"] == 4 / 14 and lists["other_oligo"].columns[-1] == "RNA_K562"


def test_each_cell_type_is_compared(tmp_path):
    columns = [*COLUMNS, "k562_r2", "hepg2_r1"]
    b = {"a": (10, 1, 1, 1, 1, 1), "b": (10, 1, 1, 2, 2, 2), "c": (10, 1, 1, 4, 4, 4)}
    a = b | {"c": (10, 1, 1, 4, 4, 32)}
    result = measures.compare(write(tmp_path / "a", rows_of(a), columns), write(tmp_path / "b", rows_of(b), columns))[0]
    slopes = {line["cell"]: line["value"] for line in result["measures"] if line["name"] == "slope"}
    assert slopes["k562"] == pytest.approx(1) and slopes["hepg2"] == pytest.approx(2.5)  # 0, 1 and 5 against 0, 1 and 2
    assert "slope in hepg2" in measures.describe(result).splitlines()[-1] and "k562" not in measures.describe(result).splitlines()[-1]


def test_wrong_input(tables, tmp_path):
    a, b = tables
    good = pd.DataFrame(A, columns=COLUMNS)
    condition = tmp_path / "condition.txt"
    condition.write_text("other\tDNA\n")
    damaged = tmp_path / "damaged.gz"
    damaged.write_bytes(gzip.compress(a.read_bytes() * 50)[:-20])
    cases = [
        ({"a": write(tmp_path / "c", good.rename(columns={"Barcode": "Tag"}), None), "b": b}, "c is not a table of counts by barcode: it has no column Barcode"),
        ({"a": write(tmp_path / "d", good.set_axis(["Barcode", "Oligo", "p1", "p2", "k1"], axis=1), None), "b": b}, "no replicate to compare: A has p1, p2, k1, B has plasmid_r1, plasmid_r2, k562_r1$"),
        ({"a": a, "b": b, "condition": condition}, "condition.txt has none that is in both"),
        ({"a": a, "b": b, "condition": a}, "a must have two columns, replicate and cell type"),
        ({"a": write(tmp_path / "e", A + A[1:3]), "b": b}, "e has several rows for 2 barcodes, such as AAAC"),
        ({"a": write(tmp_path / "f", good.assign(k562_r1="1.5"), None), "b": b}, "cannot read .*f: "),
        ({"a": a, "b": tmp_path / "missing"}, "cannot read .*missing: "),
        ({"a": damaged, "b": b}, "cannot read .*damaged.gz: "),
        ({"a": a, "b": b, "attributes": write(tmp_path / "g", ATTRIBUTES.drop(columns=["SNP", "window"]), None)}, "g has no column SNP and window"),
        ({"a": a, "b": b, "attributes": write(tmp_path / "h", ATTRIBUTES.assign(Allele="ref"), None)}, "h has two columns for allele"),
        ({"a": a, "b": b, "condition": tmp_path / "missing"}, "cannot read .*missing: "),
        ({"a": a, "b": b, "condition": damaged}, "cannot read .*damaged.gz: "),
    ]  # fmt: skip
    for arguments, message in cases:
        with pytest.raises(SystemExit, match=message):
            measures.compare(**arguments)


# --- the command -----------------------------------------------------------------------------------


@pytest.mark.parametrize("name, value, text", [
    ("same oligo", 0.9998, "99.98%"), ("same oligo", 1, "100%"), ("same oligo", 0.99999, "99.999%"), ("same oligo", 0.99896, "99.896%"),  # not 100%, and not 99.90%, which would be normal
    ("lost", 0.0036, "0.36%"), ("lost", 0.02004, "2.004%"), ("gained", 0.000001, "0.0001%"), ("gained", 0, "0%"), ("same counts", 1 - 1e-7, "99.99999%"),
    ("slope", 1.0304, "1.0304"), ("slope", 0.98841, "0.988"), ("correlation", 0.99965, "0.9997"), ("correlation", 1 - 1e-16, "1.000"), ("moved", None, "–"),
])  # fmt: skip
def test_digits(name, value, text):
    assert measures.shown({"name": name, "value": value}) == text


def test_estimates_are_shown_with_their_error():
    assert measures.shown({"name": "gained right", "value": 0.9499, "error": 0.0123}) == "94.9% ± 1.2%"  # not 95.0%, which would be normal
    assert measures.shown({"name": "lost right", "value": 1.013, "error": 0.0123}) == "100.0% ± 1.2%"


def test_command(tables, tmp_path, capsys):
    a, b = map(str, tables)
    out = tmp_path / "new/folder"
    assert measures.main(["--a", a, "--b", b, "--out", str(out)]) == 0
    text = capsys.readouterr().out
    result = json.loads((out / "measures.json").read_text())
    assert text.startswith(measures.describe(result)) and "Not normal: same oligo, lost, same counts\n" in text
    assert text.startswith(f"A  {a}: 5 barcodes\nB  {b}: 8 barcodes\nReplicates: 2 plasmid, 1 k562\n")
    row = next(line for line in text.splitlines() if "same oligo, of 4 barcodes" in line)
    assert row.startswith(" 6  same oligo") and row.split()[-7:] == ["75.00%", "at", "least", "99.9%", *BAD.split()]
    assert {path.name for path in out.iterdir()} == {"measures.json", "lost_oligos.tsv", "other_oligo.tsv"}
    assert pd.read_csv(out / "other_oligo.tsv", sep="\t")["barcode"].tolist() == ["AAAT"]
    # --strict says it with the exit status
    assert measures.main(["--a", a, "--b", b, "--strict"]) == 1 and measures.main(["--a", a, "--b", a, "--strict"]) == 0
    assert "All that could be judged is normal." in capsys.readouterr().out
    for arguments in ([], ["--a", a], ["--a", a, "--dictionary-b", b], ["--dictionary-a", a]):
        with pytest.raises(SystemExit) as stopped:
            measures.main(arguments)
        assert stopped.value.code == 2 and "give the count tables of both pipelines (--a and --b), or both dictionaries" in capsys.readouterr().err
    with pytest.raises(SystemExit) as stopped:
        measures.main(["--a", a, "--b", b, "--out", a])
    assert stopped.value.code == 2 and f"cannot make the folder {a}" in capsys.readouterr().err


def test_script_without_the_package(tables):
    """Not everybody who compares results has MPRASuite installed."""
    code = "import runpy, sys; sys.modules['mprasuite'] = None; sys.argv = sys.argv[1:]; runpy.run_path(sys.argv[0], run_name='__main__')"
    done = subprocess.run([sys.executable, "-c", code, HERE / "measures.py", "--a", tables[0], "--b", tables[1], "--strict"], capture_output=True, text=True, check=False)
    assert done.returncode == 1 and "Not normal: same oligo, lost, same counts" in done.stdout and not done.stderr


def test_a_terminal_without_unusual_characters(tables):
    command = [sys.executable, HERE / "measures.py", "--a", tables[0], "--b", tables[1]]
    done = subprocess.run(command, capture_output=True, text=True, check=True, env=os.environ | {"PYTHONIOENCODING": "ascii"})
    assert "lost barcodes on the right oligo, by their RNA" in done.stdout and "?" in done.stdout


# --- planted failures ------------------------------------------------------------------------------

PLASMID, RNA = ([f"{name}_r{i}" for i in (1, 2, 3)] for name in ("plasmid", "k562"))


@dataclass(frozen=True)
class Experiment:
    """The counts of 60,000 barcodes for 300 variants. 40% are active, and in a quarter of these only the reference allele is. As in real experiments, some molecules are much more frequent
    than others, the RNA of a barcode varies more than its plasmid reads, and many barcodes have none. A lacks 1% of the barcodes, and B another 6%, which A gains."""

    a: pd.DataFrame
    gained: np.ndarray  # which barcodes of A does B not have?
    b: Path
    attributes: Path

    @staticmethod
    def of(seed: int, folder: Path) -> Experiment:
        random, variants, size = np.random.RandomState(seed), 300, 100  # the streams of RandomState never change
        active = random.random_sample(variants) < 0.4
        activity = np.where(active, random.normal(2, 0.5, variants), 0).repeat(2)
        activity[1::2] -= 2.5 * (active & (random.random_sample(variants) < 0.25))
        oligo = np.arange(2 * variants).repeat(size)
        n = len(oligo)
        molecules, noise = random.gamma(1.5, 1 / 1.5, n), random.gamma(4, 0.25, n)
        names = np.array([f"v{i}:{allele}" for i in range(variants) for allele in "RA"], dtype=object)
        counts = {name: random.poisson(3 * molecules) for name in PLASMID} | {name: random.poisson(molecules * noise * 2 ** activity[oligo]) for name in RNA}
        table = pd.DataFrame({"Barcode": ["".join(bases) for bases in np.array(list("ACGT"))[random.randint(0, 4, (n, 20))]], "Oligo": names[oligo], **counts})
        attributes = pd.DataFrame({"ID": names, "SNP": np.arange(variants).repeat(2), "allele": ["ref", "alt"] * variants, "window": "c", "strand": "fwd", "haplotype": "ref"})
        part = random.random_sample(n)
        seen, in_a, in_b = table[[*PLASMID, *RNA]].any(axis=1), part < 0.99, part > 0.06
        return Experiment(table[seen & in_a], ~in_b[seen & in_a], write(folder / "b", table[seen & in_b], None), write(folder / "attributes", attributes, None))


@pytest.fixture(scope="module")
def experiment(tmp_path_factory):
    return Experiment.of(6, tmp_path_factory.mktemp("experiment"))


def on_random_oligos(table: pd.DataFrame, chosen: np.ndarray, random) -> pd.DataFrame:
    oligo = table["Oligo"].to_numpy(dtype=object).copy()
    oligo[chosen] = random.permutation(oligo[chosen])
    return table.assign(Oligo=oligo)


def on_the_other_allele(table: pd.DataFrame, chosen: np.ndarray) -> pd.DataFrame:
    return table.assign(Oligo=table["Oligo"].where(~chosen, table["Oligo"].str[:-1] + table["Oligo"].str[-1].map({"R": "A", "A": "R"})))


# What each failure in A must raise, as it does in OL26, and nothing else. `part`: a random number from 0 to 1 for each barcode; `gained`: those that B does not have
PLANTED = {
    "nothing":                                         (set(),       lambda a, part, gained, random: a),
    "a fifth of the barcodes on random oligos":        ({6, 8, 10},  lambda a, part, gained, random: on_random_oligos(a, part < 1 / 5, random)),
    "a tenth of the barcodes on the other allele":     ({6, 10},     lambda a, part, gained, random: on_the_other_allele(a, part < 1 / 10)),
    "a third of the gained barcodes on random oligos": ({8},         lambda a, part, gained, random: on_random_oligos(a, gained & (part < 1 / 3), random)),
    "barcodes without RNA are dropped":                ({7, 10},     lambda a, part, gained, random: a[a[RNA].any(axis=1)]),
    "rare molecules are dropped":                      ({7},         lambda a, part, gained, random: a[a[PLASMID].sum(axis=1) > 2]),
    "a tenth of the barcodes is dropped":              ({7},         lambda a, part, gained, random: a[part >= 1 / 10]),
    "pseudocounts":                                    ({9, 10},     lambda a, part, gained, random: a.assign(**{name: a[name] + 1 for name in PLASMID + RNA})),
    "a replicate of another library":                  ({9, 10},     lambda a, part, gained, random: a.assign(k562_r2=random.permutation(a["k562_r2"]))),
}  # fmt: skip


def compare_planted(experiment: Experiment, failure: str, folder: Path) -> dict:
    random = np.random.RandomState(3)
    a = PLANTED[failure][1](experiment.a, random.random_sample(len(experiment.a)), experiment.gained, random)
    return measures.compare(write(folder / "a", a, None), experiment.b, attributes=experiment.attributes)[0]


@pytest.mark.parametrize("failure", PLANTED)
def test_planted_failures(experiment, failure, tmp_path):
    result = compare_planted(experiment, failure, tmp_path)
    assert not_normal(result) == PLANTED[failure][0], measures.describe(result)
    judged = {line["measure"] for line in result["measures"] if line["verdict"] in (OK, BAD)}
    assert judged == {6, 7, 8, 9, 10} or failure == "a replicate of another library"  # whose noise can hide which gained barcodes are right


def test_a_copy_is_normal(experiment):
    result, lists = measures.compare(experiment.b, experiment.b, attributes=experiment.attributes)
    lines = by_name(result)
    assert {name: line["verdict"] for name, line in lines.items() if line["normal"]} == {
        "same oligo": OK, "lost": OK, "gained right": UNKNOWN, "same counts": OK, "slope": OK, "correlation": OK, "moved": OK}  # fmt: skip
    assert (lines["same oligo"]["value"], lines["lost"]["value"], lines["same counts"]["value"], lines["moved"]["value"]) == (1, 0, 1, 0)
    assert lines["gained right"]["why"] == "there are 0 barcodes, and it takes 500" and not any(len(table) for table in lists.values())


def test_share_on_the_right_oligo_with_real_barcodes(tmp_path):
    """Those of the excerpt of OL26, of which B lacks a fifth. A part of these is put on other oligos, so that the answer is known."""
    random, table = np.random.RandomState(4), pd.read_csv(HERE / "excerpt.counts.tsv.gz", sep="\t")
    gained = random.random_sample(len(table)) < 0.2
    b = write(tmp_path / "b", table[~gained], None)
    for wrong in (0, 0.3, 1):
        a = on_random_oligos(table, gained & (random.random_sample(len(table)) < wrong), random)
        line = by_name(measures.compare(write(tmp_path / "a", a, None), b)[0])["gained right"]
        assert abs(line["value"] - (1 - wrong)) < max(3 * line["error"], 0.02), wrong


# --- the real pipelines ----------------------------------------------------------------------------


def test_two_versions_from_the_same_reads(tmp_path):
    """The simulated library of the golden tests: version 2 and the release of 2023, both with their own dictionary."""
    library = harness.GOLDEN / "match/plain/input"
    folders = {"v2": harness.GOLDEN / "v2/match/plain", "encode-2023-02": harness.GOLDEN / "match/plain/v1.0.2"}
    dictionaries = [harness.find_output(folder, harness.DICTIONARY.format(harness.LIBRARY_ID)) for folder in folders.values()]
    for preset, dictionary in zip(folders, dictionaries):
        harness.run_count(preset, dictionary, library, tmp_path / preset)
    for name in ("SIM.count", "SIM_K562.counts"):
        a, b = (harness.find_output(tmp_path / preset, name) for preset in folders)
        result = measures.compare(a, b, *dictionaries, library / "SIM_attributes.tsv", tmp_path / "v2/SIM_condition.txt")[0]
        lines = by_name(result)
        assert not_normal(result) == set(), measures.describe(result)
        assert lines["same oligo"]["barcodes"] > 1800 and lines["same counts"]["value"] == 1 and lines["gained"]["barcodes"] > 20
        for what in ("lost", "gained"):  # the reasons add up, and every barcode that has one oligo in the dictionary is counted
            reasons = {reason: line for reason, line in lines.items() if line.get("of") == what}
            assert sum(line["barcodes"] for line in reasons.values()) == lines[what]["barcodes"] and f"{what}: not counted" not in reasons
            assert sum(line["value"] for line in reasons.values()) == pytest.approx(lines[what]["value"])
    alone = values(measures.compare(dictionary_a=dictionaries[0], dictionary_b=dictionaries[1])[0])
    assert alone["same oligo"] == 1 and 0 < alone["lost"] < 0.02 and alone["gained"] > 0
