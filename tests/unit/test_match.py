"""`mprasuite match`, `qc-match` and `report` on small libraries whose answer is known."""

import gzip
import json
import random

import pytest
from click.testing import CliRunner

from mprasuite import presets
from mprasuite.cli import main
from mprasuite.count import qc as count_qc
from mprasuite.match import qc as match_qc

LINK = "TCTAGAGGTTCGTCGACGCGATCGCAGGAGCCGCAGTG"
END = "CGTCAAGCGGCCAGTT"
STEM = "L.merged.match.enh.mapped.barcode.ct"


def rc(seq):
    return seq.translate(str.maketrans("ACGTN", "TGCAN"))[::-1]


def bases(seed, n=200):
    r = random.Random(seed)
    return "".join(r.choice("ACGT") for _ in range(n))


def change(seq, *places):
    s = list(seq)
    for p in places:
        s[p] = "ACGT"["ACGT".index(s[p]) - 1]
    return "".join(s)


def barcode(i):
    return bases(f"barcode{i}", 20)


class Library:
    """Reads of 151 bases from fragments of barcode, linker, oligo and end linker."""

    def __init__(self, folder):
        self.folder = folder
        self.r1, self.r2, self.oligos = [], [], {}

    def oligo(self, name, seq):
        self.oligos[name] = seq
        return seq

    def add(self, code, oligo, n=1, link=LINK, end=END):
        fragment = code + link + rc(oligo) + end
        for _ in range(n):
            name = f"@M:1:{len(self.r1)}"
            self.r1.append(f"{name} 1:N:0:AC\n{fragment[:151]}\n+\n{'I' * len(fragment[:151])}\n")
            self.r2.append(f"{name} 2:N:0:AC\n{rc(fragment)[:151]}\n+\n{'I' * len(fragment[:151])}\n")

    def write(self):
        for name, reads in (("r1.fq.gz", self.r1), ("r2.fq.gz", self.r2)):
            with gzip.open(self.folder / name, "wt") as f:
                f.writelines(reads)
        reference = "".join(f">{name}\n{seq}\n" for name, seq in self.oligos.items())
        (self.folder / "oligos.fa").write_text(reference)

    def match(self, *options, out="out", reads1="r1.fq.gz", reads2="r2.fq.gz", ok=True):
        paths = {k: ",".join(str(self.folder / p) for p in v.split(",")) for k, v in (("1", reads1), ("2", reads2))}
        arguments = ["match", "--reads1", paths["1"], "--reads2", paths["2"], "--id", "L",
                     "--reference", self.folder / "oligos.fa", "--outdir", self.folder / out, *options]
        result = CliRunner().invoke(main, [str(a) for a in arguments])
        assert (result.exit_code == 0) == ok, result.output
        if not ok:
            return result.output
        rows = {}
        for path in (self.folder / out).glob(f"{STEM}.parsed*"):
            with (gzip.open if path.suffix == ".gz" else open)(path, "rt") as f:
                rows = {line.split("\t")[0]: line.rstrip("\n").split("\t") for line in f}
        return rows, json.loads((self.folder / out / "L.match.json").read_text())


@pytest.fixture
def library(tmp_path):
    lib = Library(tmp_path)
    ref = lib.oligo("snp:R", bases("locus"))
    lib.oligo("snp:A", change(ref, 100))
    lib.oligo("indel:R", bases("indel"))
    lib.oligo("indel:A", bases("indel")[:100] + bases("indel")[103:])
    for i in range(5):
        lib.oligo(f"other{i}", bases(f"other{i}"))
    return lib


def test_every_kind_of_barcode(library):
    o = library.oligos
    library.add(barcode(0), o["snp:R"], 3)
    library.add(barcode(1), o["snp:A"], 2)
    library.add(barcode(1), change(o["snp:A"], 30))
    library.add(barcode(2), o["indel:A"])
    library.add(barcode(3), o["other0"], 5)  # two molecules with the same barcode
    library.add(barcode(3), o["other1"], 4)
    library.add(barcode(4), o["other0"], 20)  # a chimera among many good reads
    library.add(barcode(4), o["other1"], 2)
    library.add(barcode(5), bases("foreign"))
    library.add(barcode(6), change(o["other2"], *range(20, 180, 8)))  # 10% errors
    library.write()
    rows, summary = library.match()
    assert rows[barcode(0)] == [barcode(0), "snp:R", "3", "3", "0", "0", "0.000", "200=", ":200", "1:200"]
    assert rows[barcode(1)][1:7] == ["snp:A", "3", "3", "0", "0", "0.000"]
    assert rows[barcode(2)][1:] == ["indel:A", "1", "1", "0", "0", "0.000", "197=", ":197", "1:197"]
    assert rows[barcode(3)][1:7] == ["other0,other1", "5,4", "9", "1", "0,0", "0.000,0.000"]
    assert rows[barcode(4)][1:7] == ["other0", "20", "22", "0", "0", "0.000"]
    assert rows[barcode(5)][1:7] == ["*", "1", "1", "2", "2", "1.000"]
    assert rows[barcode(6)][1:7] == ["other2", "1", "1", "2", "2", "0.100"]
    assert list(rows) == sorted(rows)

    d = summary["dictionary"]
    assert (d["barcodes"], d["barcodes_assigned"], d["barcodes_conflicting"], d["barcodes_unassigned"]) == (7, 4, 1, 2)
    assert (d["reads_assigned"], d["reads_conflicting"], d["reads_unassigned"]) == (29, 9, 2)
    plothist = (library.folder / "out" / f"{STEM}.plothist").read_text().splitlines()
    assert sorted(plothist) == ["indel:A\t1\t1", "other0\t1\t22", "snp:A\t1\t3", "snp:R\t1\t3"]
    assert (library.folder / "out" / f"{STEM}.hist").read_text() == "1\t3\n3\t2\n9\t1\n22\t1\n"


def test_a_read_that_fits_both_alleles_names_neither(library):
    ref, alt = library.oligos["snp:R"], library.oligos["snp:A"]
    neither = next(b for b in "ACGT" if b not in (ref[100], alt[100]))
    unclear = ref[:100] + neither + ref[101:]
    library.add(barcode(0), unclear)
    library.add(barcode(1), unclear, 3)
    library.add(barcode(1), alt)  # the clear read decides
    library.add(barcode(2), unclear)
    library.add(barcode(2), library.oligos["other0"])  # another locus: a conflict all the same
    library.add(barcode(3), unclear, 4)
    library.add(barcode(3), alt)  # too many against it: a sequencing error made this one clear
    library.add(barcode(4), unclear)
    library.add(barcode(4), change(alt, 20))  # no better than the unclear one
    library.write()
    rows, summary = library.match()
    assert rows[barcode(0)][1:] == ["*", "1", "1", "2", "2", "0.005", "*", "*", "NA"]
    assert rows[barcode(1)][1:7] == ["snp:A", "1", "4", "0", "0", "0.000"]
    assert rows[barcode(2)][4] == "1"
    assert rows[barcode(3)][1:7] == ["*", "5", "5", "2", "2", "0.005"]
    assert rows[barcode(4)][1:7] == ["*", "2", "2", "2", "2", "0.005"]
    assert summary["reads"]["ambiguous"] == 10


def test_oligos_inside_or_equal_to_others(library):
    library.oligo("whole", bases("nested"))
    library.oligo("part", bases("nested")[:199])
    library.oligo("twin1", bases("twin"))
    library.oligo("twin2", bases("twin"))
    for i in range(20):
        library.add(barcode(i), library.oligos["part"])
        library.add(barcode(100 + i), library.oligos["whole"])
        library.add(barcode(200 + i), library.oligos["twin2"])
    library.write()
    rows, summary = library.match()
    assert {rows[barcode(i)][1] for i in range(20)} == {"part"}
    assert {rows[barcode(100 + i)][1] for i in range(20)} == {"whole"}
    assert {rows[barcode(200 + i)][1] for i in range(20)} == {"(twin1;twin2)"}
    assert summary["duplicate_oligos"] == 1 and "(A;B)" in summary["warnings"][0]
    _, summary = library.match("--max-oligo", 199, out="limited")
    assert any(w.startswith("10 oligos are shorter than min_oligo or longer") for w in summary["warnings"])
    old, _ = library.match("--preset", "mprasuite-dev", out="old")
    assert {old[barcode(200 + i)][1] for i in range(20)} == {"twin1", "twin2"}  # a coin was tossed


@pytest.fixture
def two_oligos(library):
    """Ten reads of the main oligo and one to ten of another one: the other allele with an error in all of its reads (barcodes 1 to 10), the
    other allele without one (11 to 20), or an unrelated oligo (21 to 30)."""
    others = change(library.oligos["snp:A"], 150), library.oligos["snp:A"], library.oligos["other0"]
    for n in range(1, 11):
        for k, other in enumerate(others):
            library.add(barcode(10 * k + n), library.oligos["snp:R"], 10)
            library.add(barcode(10 * k + n), other, n)
    library.write()

    def most(*options, out="out"):
        """The largest number of reads of each of these oligos with which the barcode is kept."""
        rows, summary = library.match(*options, out=out)
        kept = [[n for n in range(1, 11) if rows[barcode(10 * k + n)][4] == "0"] for k in range(3)]
        assert all(found == list(range(1, len(found) + 1)) for found in kept)
        assert all(rows[barcode(10 * k + n)][1:4:2] == ["snp:R", str(10 + n)] for k in range(3) for n in kept[k])
        return tuple(map(len, kept)), summary["dictionary"]["second_oligo"]

    return most


@pytest.mark.parametrize("options,expected", [
    ((), (3, 1, 1)),
    (("--max-second-share", 0.35), (3, 3, 3)),  # 3 of 10 is all that 0.35 allows
    (("--max-second-share", 0.5), (5, 5, 5)),  # similar oligos never have a stricter limit unless it is asked for
    (("--max-second-share", 0.5, "--max-similar-share", 0.2), (2, 5, 5)),
    (("--max-similar-share", 0.5), (5, 1, 1)),
    (("--max-similar-share", 0), (0, 1, 1)),
    (("--max-second-share", 0), (3, 0, 0)),
    (("--max-second-share", 0, "--max-similar-share", 0), (0, 0, 0)),
    (("--max-second-share", 1), (9, 9, 9)),  # equal reads name no main oligo
    (("--similar-within", 0.004), (1, 1, 1)),  # one base of 200 is 0.005
    (("--similar-within", 1), (3, 1, 1)),  # both match perfectly
    (("--legacy-method", "true"), (1, 1, 1)),
    (("--preset", "mprasuite-dev"), (1, 1, 1)),
    (("--preset", "mprasuite-dev", "--max-second-share", 0.2), (2, 2, 2)),
])  # fmt: skip
def test_how_many_reads_a_second_oligo_may_have(two_oligos, options, expected):
    assert two_oligos(*options)[0] == expected


def test_the_summary_tells_what_other_limits_would_keep(two_oligos):
    """Shares of 10%, 20% ... 90% once each, and one barcode with equal reads, for all three kinds."""
    expected = {**{str(share): 1 for share in range(10, 100, 10)}, "101": 1}
    for k, options in enumerate(((), ("--max-second-share", 0.5, "--max-similar-share", 0.8))):
        assert two_oligos(*options, out=f"out{k}")[1] == {"similar": expected, "similar_both_perfect": expected, "different": expected}


def test_barcodes_without_a_good_oligo_are_not_counted_among_those_with_a_second_one(library):
    """Otherwise there could be more of them than barcodes with an oligo, or no such barcodes at all to compare with."""
    library.add(barcode(0), bases("foreign"), 20)
    library.add(barcode(0), library.oligos["snp:R"])
    library.write()
    _, summary = library.match()
    totals = summary["dictionary"]
    assert (totals["barcodes_with_conflict"], totals["barcodes_unassigned"]) == (1, 1) and not any(totals["second_oligo"].values())
    result = CliRunner().invoke(main, ["report", "--inputs", str(library.folder / "out"), "--id", "L", "--outdir", str(library.folder)])
    assert result.exit_code == 0 and "second oligo" not in (library.folder / "L.report.html").read_text()
    library.add(barcode(1), library.oligos["snp:R"], 10)
    library.add(barcode(1), bases("foreign"))
    library.write()
    _, summary = library.match(out="both")
    assert summary["dictionary"]["second_oligo"] == {"similar": {}, "similar_both_perfect": {}, "different": {"10": 1}}


def test_a_limit_for_similar_oligos_needs_a_table_in_the_old_method(library):
    library.add(barcode(0), library.oligos["other0"], 5)
    library.write()
    message = library.match("--preset", "mprasuite-dev", "--max-similar-share", 0.3, ok=False)
    assert "only a table of parents says which oligos are similar" in message


def test_mutants_have_a_rule_of_their_own_in_earlier_releases(library):
    parent = library.oligo("P", bases("parent"))
    mutants = [library.oligo(f"P:{p}", change(parent, p)) for p in range(60, 70)]
    table = ["ID\tsat_ref_parent", *(f"{o}\tP" if o.startswith("P:") else f"{o}\tNA" for o in library.oligos)]
    (library.folder / "attributes.tsv").write_text("\r\n".join(table) + "\r\n")
    library.add(barcode(0), mutants[0], 10)
    library.add(barcode(0), change(mutants[1], 150), 4)  # same parent, not perfect
    library.add(barcode(1), mutants[0], 10)
    library.add(barcode(1), mutants[1], 3)  # both perfect: two molecules
    library.add(barcode(2), library.oligos["other0"], 10)
    library.add(barcode(2), change(library.oligos["other1"], 150), 4)
    library.write()
    attributes = ("--attributes", library.folder / "attributes.tsv")

    def flags(*options, out):
        rows, _ = library.match(*options, out=out)
        return [rows[barcode(i)][4] for i in range(3)], rows

    # v2 has the same rule, but sees from the sequences who is related, and the limit is 0.3
    assert flags(out="v2")[0] == flags(*attributes, out="same")[0] == ["1", "1", "1"]
    assert flags("--max-similar-share", 0.4, out="wide")[0] == ["0", "1", "1"]
    old = (*attributes, "--legacy-method", "true")
    found, rows = flags(*old, out="rule")
    assert found == ["0", "1", "1"] and rows[barcode(0)][1:4] == ["P:60", "10", "14"]
    assert flags(*attributes, "--preset", "ENCSR909JVP", out="corrected")[0] == ["0", "1", "1"]
    # an error of the releases before 2024: they took all oligos without a parent for one family
    assert flags(*attributes, "--preset", "ENCSR909JVP", "--reproduce-errors", out="old")[0] == ["0", "1", "0"]

    # other ways to write the same table
    for k, (before, after) in enumerate((("\tNA", "\tn/a"), ("\tNA", "\t"), ("\t", "\t\""), ("ID", "\ufeffID"))):
        text = "\n".join(row.replace(before, after) + '"' * (after == '\t"') for row in table) + "\n\n"
        (library.folder / "attributes.tsv").write_text(text, encoding="utf-8")
        assert library.match(*old, out=f"same{k}")[0] == rows
    (library.folder / "attributes.tsv").write_text("\n".join([*table, "P:60\tQ"]) + "\n")
    assert "P:60 has the parent" in library.match(*old, out="x", ok=False)
    (library.folder / "attributes.tsv").write_text("\n".join(table[:-1]) + "\n")
    assert f"for example {list(library.oligos)[-1]}" in library.match(*old, out="x", ok=False)


@pytest.mark.parametrize("preset", ["v2", "mprasuite-dev", "encode-2022-12"])
def test_the_largest_error_is_still_accepted(library, preset):
    """At most 5% of the bases may be wrong: 10 of 200, but not 11."""
    oligo = library.oligo("o", bases("o"))
    library.add(barcode(1), change(oligo, *range(10, 200, 20)), 2)
    library.add(barcode(2), change(oligo, *range(10, 200, 18)), 3)
    library.write()
    rows, summary = library.match("--preset", preset)
    assert (summary["reads"]["within_error"], summary["reads"]["above_error"]) == (2, 3)
    assert rows[barcode(1)][1] == "o" and float(rows[barcode(1)][6]) == 0.05
    assert summary["dictionary"]["assigned_by_error"] == {"50": 1}


@pytest.mark.parametrize("length", [12, 21, 22, 42])
def test_barcodes_of_other_lengths(library, length):
    """The first and the last base count as much as the others."""
    code = bases("a long barcode", length)
    expected = {code: "o1", change(code, 0): "o2", change(code, length - 1): "o3"}
    for c, name in expected.items():
        library.add(c, library.oligo(name, bases(name, 150)), 2)
    library.write()
    rows, _ = library.match("--barcode-length", length)
    assert {c: row[1] for c, row in rows.items()} == expected


@pytest.mark.parametrize("option,value", [("min_sequence", 300), ("barcode_link", "AAAAAA"), ("max_oligo", 150), ("barcode_orientation", 1),
                                          ("barcode_offset", 260)])  # fmt: skip
def test_options_that_do_not_fit_the_reads_stop_the_run(library, option, value):
    library.add(barcode(0), library.oligos["other0"], 5)
    library.write()
    message = library.match(f"--{option.replace('_', '-')}", value, ok=False)
    assert "Error: L: only 0.0% of merged reads have" in message and option in message
    reads = json.loads((library.folder / "out" / "L.match.json").read_text())["reads"]
    assert reads["merged"] == 5 == reads["too_short"] + reads["no_linker"] + reads["oligo_length"]


@pytest.mark.parametrize("options,count,named", [
    (("--linker", "", "--barcode-link", "AAAAAA", "--missing-linker", "cut-by-position"), "cut_by_position", "barcode_link"),
    (("--barcode-offset", 10), "misplaced_linker", "barcode_length and barcode_offset"),
    (("--barcode-length", 12), "misplaced_linker", "barcode_length and barcode_offset"),
    (("--linker", LINK[:6] + "GATTGCCAACGTTGGCATCAAGTCTGAC" + LINK[-4:]), "only_linker_start", "linker, which must be that of this library"),
    (("--end-linker", "GGGGGGGGGGGGGGGG"), "no_end_linker", "end_linker"),
    (("--end-oligo-link", "GGGG"), "no_end_linker", "end_oligo_link and end_link_size"),
])  # fmt: skip
def test_options_that_fit_the_reads_badly_are_pointed_out(library, options, count, named):
    """These reads give a barcode and an oligo all the same, but what if all of them do so?"""
    library.add(barcode(0), library.oligos["other0"], 5)
    library.write()
    watched = "cut_by_position", "misplaced_linker", "only_linker_start", "no_end_linker"
    _, summary = library.match(out="right")
    assert [summary["reads"][c] for c in watched] == [0, 0, 0, 0] and not summary["warnings"]
    _, summary = library.match(*options)
    assert [summary["reads"][c] for c in watched] == [5 if c == count else 0 for c in watched]
    assert len(summary["warnings"]) == 1 and summary["warnings"][0].startswith("100.0% of merged reads") and named in summary["warnings"][0]


def test_a_library_without_an_end_linker(library):
    for i in range(3):
        library.add(barcode(i), library.oligos[f"other{i}"], end="")
    library.write()
    rows, summary = library.match("--end-link-size", 0)
    assert all(row[6:8] == ["0.000", "200="] for row in rows.values()) and len(rows) == 3
    assert summary["reads"]["no_end_linker"] == 0 and not summary["warnings"]


def test_the_dictionary_of_ol50_needs_attributes(library):
    library.add(barcode(0), library.oligos["other0"])
    library.write()
    _, summary = library.match("--preset", "ENCSR909JVP")
    assert any("needs them" in w for w in summary["warnings"])


def test_lanes_that_are_swapped_or_repeated(library):
    for i in range(200):
        library.add(barcode(i), library.oligos["other0"])
    library.write()
    for k in range(2):
        for name, reads in (("r1", library.r1), ("r2", library.r2)):
            (library.folder / f"{name}_{k}.fq").write_text("".join(reads[100 * k : 100 * (k + 1)]))
    for preset in ("v2", "ENCSR909JVP"):
        _, summary = library.match("--preset", preset, reads1="r1_0.fq,r2_1.fq", reads2="r2_0.fq,r1_1.fq", out=preset)
        swapped = [w for w in summary["warnings"] if "swapped" in w]
        assert len(swapped) == 1 and "r2_1.fq" in swapped[0]
        assert [lane["pairs"] for lane in summary["lanes"]] == [100, 100]
    output = library.match(reads1="r1_0.fq,r1_0.fq", reads2="r2_0.fq,r2_0.fq", out="x", ok=False)
    assert "r1_0.fq is given more than once" in output


def test_results_do_not_depend_on_threads_or_lanes(library):
    r = random.Random(1)
    names = list(library.oligos)
    for i in range(9000):  # more than one batch
        seq = library.oligos[r.choice(names)]
        library.add(barcode(r.randrange(3000)), change(seq, *r.sample(range(len(seq)), r.choice([0, 0, 1, 3]))))
    library.write()
    for k, (a, b) in enumerate(((0, 4000), (4000, 9000))):
        for name, reads in (("r1", library.r1), ("r2", library.r2)):
            (library.folder / f"{name}_{k}.fq").write_text("".join(reads[a:b]))
    one, summary = library.match("--threads", 1, out="one")
    many, _ = library.match("--threads", 7, out="many")
    lanes, _ = library.match(reads1="r1_0.fq,r1_1.fq", reads2="r2_0.fq,r2_1.fq", out="lanes")
    reverse, _ = library.match(reads1="r1_1.fq,r1_0.fq", reads2="r2_1.fq,r2_0.fq", out="reverse")
    assert one == many == lanes == reverse
    r = summary["reads"]
    assert r["pairs"] == 9000 == r["junk"] + r["not_merged"] + r["merged"]
    assert r["merged"] == r["too_short"] + r["no_linker"] + r["short_barcode"] + r["barcode_with_n"] + r["oligo_length"] + r["extracted"]
    assert r["extracted"] == r["unmapped"] + r["ambiguous"] + r["within_error"] + r["above_error"]


def test_reads_in_lower_case(library):
    for i, oligo in enumerate(library.oligos.values()):
        library.add(barcode(i), oligo, 2)
    library.write()
    for name, reads in (("r1", library.r1), ("r2", library.r2)):
        lines = "".join(reads).split("\n")
        lines[1::4] = [line.lower() for line in lines[1::4]]
        (library.folder / f"{name}.low.fq").write_text("\n".join(lines))
    rows, _ = library.match()
    assert len(rows) == len(library.oligos)
    lower, _ = library.match(reads1="r1.low.fq", reads2="r2.low.fq", out="lower")
    assert lower == rows


def test_presets_and_overrides(library):
    library.add(barcode(0), change(library.oligos["other0"], 50))
    library.write()
    rows, summary = library.match("--preset", "ENCSR274WZF")
    assert (library.folder / "out" / f"{STEM}.parsed").is_file()
    assert rows[barcode(0)][7:9] == ["50=1X149=", f"50{library.oligos['other0'][50]}149"]
    assert summary["preset"] == "encode-2022-12"
    rows, summary = library.match("--preset", "ENCSR274WZF", "--tag", "cs", "--max-error", 0.001, out="b")
    assert rows[barcode(0)][8].startswith(":50*") and rows[barcode(0)][4] == "2"
    assert "unknown preset" in library.match("--preset", "nonsense", ok=False)
    known = {o for name in presets.PRESETS for o in presets.options(name, "match")}
    assert known == set(presets.options("v2", "match")), "every preset sets the same options"


def test_reads_without_the_start_of_the_linker(library):
    """Version 2 finds the linker by its other bases. If only its ends are known, three rules are left, of which one gives the second
    read a barcode that depends on the read before it."""
    broken = "GGGAGA" + LINK[6:]
    library.add(barcode(0) + "C", library.oligos["other0"])  # 21 bases, so the linker starts one base late
    library.add(barcode(1), library.oligos["other1"], link=broken)
    library.write()
    both = sorted([barcode(0), barcode(1)])
    rows, summary = library.match()
    assert sorted(rows) == both and (summary["reads"]["no_linker"], summary["reads"]["imperfect_linker"]) == (0, 1)
    ends = "--linker", ""
    rows, summary = library.match(*ends, out="ends")
    assert list(rows) == [barcode(0)] and summary["reads"]["no_linker"] == 1
    rows, _ = library.match(*ends, "--missing-linker", "cut-by-position", out="position")
    assert sorted(rows) == both and rows[barcode(1)][1] == "other1"
    # the old scripts also stored a long barcode without its first base
    rows, _ = library.match("--preset", "mprasuite-1.0", "--reproduce-errors", out="old")
    assert sorted(rows) == sorted([barcode(0)[1:] + "C", barcode(1)[1:] + "G"])
    rows, _ = library.match("--preset", "ENCSR909JVP", "--reproduce-errors", out="ol50")
    assert sorted(rows) == sorted([barcode(0)[1:] + "C", barcode(1)])
    # both are errors, which a preset leaves out
    for preset in ("mprasuite-1.0", "ENCSR274WZF", "ENCSR909JVP"):
        assert list(library.match("--preset", preset, out=preset)[0]) == [barcode(0)]


def test_a_damaged_linker_gives_the_barcode_of_the_tag_reads_and_the_whole_oligo(library):
    molecules = [(barcode(1), "TGGAGA" + LINK[6:], END),  # two wrong bases
                 (barcode(2), "TCAGA" + LINK[6:], END),  # one missing, one too many
                 (barcode(3), "TCTTAGA" + LINK[6:], END),
                 (barcode(4)[:9], LINK, END),  # a barcode that lacks eleven bases
                 (barcode(5), LINK[:32] + "G" + LINK[32:-1] + "A", "CGAC" + END[5:])]  # errors at all ends
    for i, (code, link, end) in enumerate(molecules):
        library.add(code, library.oligos[f"other{i}"], 2, link=link, end=end)
    library.add(bases("foreign", 40), bases("other foreign"), link="")  # no linker at all
    library.write()
    rows, summary = library.match()
    assert {k: v[1] for k, v in rows.items()} == {(code + link)[:20]: f"other{i}" for i, (code, link, _) in enumerate(molecules)}
    assert all(row[6:8] == ["0.000", "200="] for row in rows.values())
    r = summary["reads"]
    assert (r["no_linker"], r["imperfect_linker"], r["extracted"]) == (1, 8, 10)


def test_cutting_by_position(library):
    """Reads that show nothing of the linker are left out, or cut where it should be."""
    library.add(barcode(0), library.oligos["snp:R"], 20)
    library.add(barcode(1), library.oligos["other1"], 3, link=bases("something else", 38))
    library.add(bases("foreign", 40), bases("other foreign"), link="")
    library.write()
    rows, summary = library.match()
    r = summary["reads"]
    assert list(rows) == [barcode(0)] and (r["no_linker"], r["cut_by_position"], r["extracted"]) == (4, 0, 20)
    rows, summary = library.match("--missing-linker", "cut-by-position", out="position")
    assert {k: v[1] for k, v in rows.items()} == {barcode(0): "snp:R", barcode(1): "other1", bases("foreign", 40)[:20]: "*"}
    assert rows[barcode(1)][6:8] == ["0.000", "200="]
    r = summary["reads"]
    assert (r["no_linker"], r["cut_by_position"], r["extracted"]) == (0, 4, 24) and not summary["warnings"]
    assert r["merged"] == r["too_short"] + r["no_linker"] + r["short_barcode"] + r["barcode_with_n"] + r["oligo_length"] + r["extracted"]
    out = library.folder / "position"
    for command in (["qc-match", "--match-dir", out, "--outdir", out], ["report", "--inputs", out, "--outdir", out]):
        result = CliRunner().invoke(main, [*map(str, command), "--id", "L"])
        assert result.exit_code == 0, result.output
    assert json.loads((out / "L.match_qc.json").read_text())["cut_by_position_fraction"] == round(4 / 24, 4)
    assert "16.7% of the merged reads have no recognisable barcode linker" in (out / "L.report.html").read_text()


def test_do_the_reads_of_a_barcode_agree(library):
    o = library.oligos
    neither = change(o["snp:R"], 100) if change(o["snp:R"], 100) not in (o["snp:R"], o["snp:A"]) else change(change(o["snp:R"], 100), 100)
    library.add(barcode(0), o["snp:R"], 5)
    library.add(barcode(1), o["snp:R"], 6)
    library.add(barcode(1), neither, 2)  # as close to both alleles
    library.add(barcode(2), o["other0"], 3)
    library.add(barcode(2), o["other1"], 2)
    library.add(barcode(3), o["other0"])
    library.add(barcode(4), bases("foreign"), 9)
    library.write()
    _, summary = library.match()
    # each read counts the same: of the other reads of its barcode, how many name the main oligo, too?
    agreeing = 5 * 4 / 4 + 6 * 5 / 7 + 3 * 2 / 4, 5 * 4 / 4 + 6 * 5 / 5 + 3 * 2 / 4
    assert summary["dictionary"]["agreement"] == {"barcodes": 3, "agreeing_barcodes": 1, "any_two_reads": round(agreeing[0] / (5 + 8 + 5), 6),
                                                  "any_two_clear_reads": round(agreeing[1] / (5 + 6 + 5), 6)}  # fmt: skip
    # the old aligner gives the unclear reads one of the two alleles, and does not say so
    _, summary = library.match("--preset", "mprasuite-1.0", out="old")
    found = summary["dictionary"]["agreement"]
    assert found["barcodes"] == 3 and found["any_two_clear_reads"] is None and found["any_two_reads"] >= round(agreeing[0] / 18, 6)


def test_one_barcode_with_many_reads_does_not_hide_the_others(library):
    o = library.oligos
    library.add(barcode(0), o["other0"], 200)
    for i in range(1, 51):
        library.add(barcode(i), o["other1"])
        library.add(barcode(i), o["other2"])
    library.write()
    _, summary = library.match()
    assert summary["dictionary"]["agreement"] == {"barcodes": 51, "agreeing_barcodes": 1, "any_two_reads": round(200 / 300, 6),
                                                  "any_two_clear_reads": round(200 / 300, 6)}  # fmt: skip


def test_odd_oligos(library):
    """other0: most barcodes show the same other base; other1: each shows something else; other2: too few barcodes; snp: uneven alleles; indel and
    other4: no barcodes."""
    o, number = library.oligos, iter(range(1000))
    for _ in range(6):
        library.add(barcode(next(number)), change(o["other0"], 50), 5)
    for i in range(3):
        library.add(barcode(next(number)), change(o["other0"], 60 + i), 5)
    library.add(barcode(next(number)), o["other0"], 5)
    for i in range(12):
        library.add(barcode(next(number)), change(o["other1"], 20 + i), 5)
    library.add(barcode(next(number)), o["other1"], 4)  # not well read
    for _ in range(9):
        library.add(barcode(next(number)), change(o["other2"], 50), 5)
    for i in range(10):
        library.add(barcode(next(number)), o["other3"] if i < 2 else change(o["other3"], 50), 5)  # a fifth is exact
    for i in range(80):
        library.add(barcode(next(number)), o["snp:R" if i < 54 else "snp:A"], 2)
    library.add(barcode(next(number)), o["snp:A"])  # a single read
    library.write()
    library.match()
    table = ["ID\tSNP\tchr\tpos\tref_allele\talt_allele\tallele\twindow\tstrand\tproject\thaplotype"]
    table += [f"{name}\t{name[:-2]}\t1\t5\tC\tT\t{'ref' if name.endswith('R') else 'alt'}\tcenter\tfwd\tx\tref" for name in o if ":" in name]
    table += [f"{name}\tNA\tNA\tNA\tNA\tNA\tNA\tNA\tfwd\tx\tNA" for name in o if ":" not in name]
    attributes = library.folder / "attributes.tsv"
    attributes.write_text("\n".join(table) + "\n")
    out = library.folder / "out"

    def qc(*options, folder=out):
        result = CliRunner().invoke(main, ["qc-match", "--match-dir", str(folder), "--outdir", str(folder), "--id", "L", *map(str, options)])
        assert result.exit_code == 0, result.output
        rows = [line.split("\t") for line in (folder / "L.odd_oligos.tsv").read_text().splitlines()]
        return json.loads((folder / "L.match_qc.json").read_text())["odd_oligos"], rows, result.output

    header = ["oligo", "why", "barcodes", "barcodes_2_reads", "barcodes_5_reads", "exact", "other_sequence", "other_barcodes", "other_allele",
              "other_allele_barcodes_2_reads"]  # fmt: skip
    numbers = {"judged": 3, "too_few_barcodes": 6, "without_barcode": 3, "inexact": 2, "one_other_sequence": 1, "alleles_not_compared": None}
    # 6 of the 10 barcodes of other0 show the same other base, and each of the 12 of other1 another one: the first in the alphabet is shown
    difference = (o["other0"][50] + change(o["other0"], 50)[50]).lower()
    expected = [header,
                ["other0", "most barcodes show one other sequence", "10", "10", "10", "1", f":50*{difference}:149 1:200", "6", "", ""],
                ["other1", "hardly any barcode shows the sequence", "13", "13", "12", "0"],
                *([name, "no barcode", "0", "0", "0", "0", "", "", "", ""] for name in ("indel:A", "indel:R", "other4"))]  # fmt: skip
    found, rows, _ = qc()
    assert found == numbers | {"uneven": None}
    assert [row[:6] if row[0] == "other1" else row for row in rows] == expected and rows[2][7] == "1"
    found, rows, _ = qc("--attributes", attributes)
    assert found == numbers | {"uneven": {"variants": 2, "judged": 1, "uneven": 1}}
    assert rows[6:] == [["snp:A", "fewer than half the barcodes of the other allele", "27", "26", "0", "0", "", "", "snp:R", "54"]]
    # a table that the model refuses does not stop the run here
    attributes.write_text("\n".join([table[0].replace("SNP", "variant"), *table[1:]]) + "\n")
    found, rows, output = qc("--attributes", attributes)
    assert found["uneven"] is None and "missing column(s) SNP" in found["alleles_not_compared"] and len(rows) == 6 and "the alleles are not compared" in output
    # MD tags do not tell insertions, so that the other sequence is unknown
    library.match("--tag", "md", out="md")
    found, rows, _ = qc(folder=library.folder / "md")
    assert found["inexact"] == 2 and found["one_other_sequence"] is None and rows[1] == ["other0", "hardly any barcode shows the sequence", "10", "10", "10", "1", "", "", "", ""]
    with gzip.open(out / "L.match_oligos.tsv.gz", "rt") as file:
        table = file.read().splitlines()
    assert table[0].split("\t")[:6] == ["oligo", "barcodes", "reads", "barcodes_2_reads", "barcodes_5_reads", "exact"] and len(table) == 1 + len(o)
    assert {row.split("\t")[0]: row.split("\t")[1:6] for row in table[1:]} == {
        "snp:R": ["54", "108", "54", "0", "0"], "snp:A": ["27", "53", "26", "0", "0"], "indel:R": ["0"] * 5, "indel:A": ["0"] * 5,
        "other0": ["10", "50", "10", "10", "1"], "other1": ["13", "64", "13", "12", "0"], "other2": ["9", "45", "9", "9", "0"],
        "other3": ["10", "50", "10", "10", "2"], "other4": ["0"] * 5}  # fmt: skip


def test_quality_control_of_unusual_input(tmp_path):
    """Oligos with numbers for names, as in many designs, and a dictionary of an older version, which has no table of the oligos."""
    library = Library(tmp_path)
    names = ["0001", "0002", "3"]
    for name in names:
        library.oligo(name, bases(name))
    for i in range(80):
        library.add(barcode(i), library.oligos["0001" if i < 60 else "0002"], 2)
    library.write()
    library.match()
    out = tmp_path / "out"
    table = ["ID\tSNP\tchr\tallele\twindow\tstrand\tproject"]
    table += [f"{name}\t17\t1\t{allele}\tcenter\tfwd\tx" for name, allele in zip(names, ("ref", "alt", "NA"))]
    (tmp_path / "attributes.tsv").write_text("\n".join(table) + "\n")
    command = [str(a) for a in ("qc-match", "--match-dir", out, "--outdir", out, "--id", "L", "--attributes", tmp_path / "attributes.tsv")]
    result = CliRunner().invoke(main, command)
    assert result.exit_code == 0, result.output
    found = json.loads((out / "L.match_qc.json").read_text())["odd_oligos"]
    assert found["uneven"] == {"variants": 1, "judged": 1, "uneven": 1} and found["without_barcode"] == 1
    rows = [line.split("\t") for line in (out / "L.odd_oligos.tsv").read_text().splitlines()[1:]]
    assert [(row[0], row[-2]) for row in rows] == [("3", ""), ("0002", "0001")]
    # tables that do not belong to the library, or are damaged, are named in the report, but do not stop the run
    others = [line.replace("000", "9") for line in table]
    twice = [f"{line}\t{'Allele' if i == 0 else line.split(chr(9))[3]}" for i, line in enumerate(table)]
    quoted = [table[0], '"' + table[1], *(line for _ in range(3000) for line in table[2:])]
    for lines, problem in ((others, "attributes.tsv has no variant with a reference and an alternative allele in this library"),
                           (twice, "two columns with the same meaning: Allele and allele"), (quoted, "Does a field begin with a quotation mark that is never closed?")):
        (tmp_path / "attributes.tsv").write_text("\n".join(lines) + "\n")
        result = CliRunner().invoke(main, command)
        assert result.exit_code == 0 and problem in result.output, result.output
        found = json.loads((out / "L.match_qc.json").read_text())["odd_oligos"]
        assert found["uneven"] is None and problem in found["alleles_not_compared"] and found["without_barcode"] == 1
    (out / "L.match_oligos.tsv.gz").unlink()
    result = CliRunner().invoke(main, command)
    assert result.exit_code == 0, result.output
    assert "odd_oligos" not in json.loads((out / "L.match_qc.json").read_text())


def test_a_library_with_other_linkers(library):
    link, end = "GATTGCCAACGTTGGCATCAAGTC", "TTGACCAGTCCA"
    for i in range(4):
        library.add(barcode(i), library.oligos[f"other{i}"], link=change(link, 1, 3) if i == 3 else link, end=end)
    library.write()
    assert "and linker (or barcode_link, if only its ends are known)" in library.match(out="ours", ok=False)
    rows, summary = library.match("--linker", link, "--end-linker", end)
    assert {k: v[1] for k, v in rows.items()} == {barcode(i): f"other{i}" for i in range(4)}
    assert all(row[6:8] == ["0.000", "200="] for row in rows.values())
    ends = ("--barcode-link", link[:6], "--oligo-link", link[-4:], "--barcode-link-size", 24, "--end-oligo-link", end[:4], "--end-link-size", 12)
    assert {k: v for k, v in zip(ends[::2], ends[1::2])} == {f"--{k.replace('_', '-')}": summary["options"][k] for k in
                                                            [part for parts in presets.LINKER_PARTS.values() for part in parts]}
    # who knows only the ends gets the reads that show them
    rows, summary = library.match(*ends, out="ends")
    assert sorted(rows) == sorted(barcode(i) for i in range(3)) and summary["options"]["linker"] == summary["options"]["end_linker"] == ""
    assert "leave out barcode_link and barcode_link_size" in library.match("--linker", link, *ends[:2], *ends[4:6], ok=False)
    assert "at least 16 bases" in library.match("--linker", "GATTGCC", ok=False)
    assert "bases of ACGT" in library.match("--linker", link.lower(), ok=False)


def test_input_that_cannot_be_right_is_refused(library):
    for i in range(4):
        library.add(barcode(i), library.oligos["other0"])
    library.write()
    (library.folder / "swapped.fq").write_text("".join(library.r2[2:] + library.r2[:2]))
    assert "not in the same order" in library.match(reads2="swapped.fq", ok=False)
    (library.folder / "short.fq").write_text("".join(library.r2[:3]))
    assert "different numbers of reads" in library.match(reads2="short.fq", ok=False)
    whole = (library.folder / "r2.fq.gz").read_bytes()
    (library.folder / "cut.fq.gz").write_bytes(whole[: len(whole) // 2])
    assert "cut.fq.gz" in library.match(reads2="cut.fq.gz", ok=False)
    assert "does not exist" in library.match(reads1="missing.fq", ok=False)
    assert "shorter than the barcode linker" in library.match("--barcode-link-size", 7, ok=False)
    assert "at least two bases of ACGT" in library.match("--barcode-link", "TCTNGA", ok=False)
    assert "at least two bases of ACGT" in library.match("--oligo-link", "A", ok=False)
    assert "check min_oligo, max_oligo and the sizes of the linkers" in library.match("--barcode-link-size", 8, ok=False)
    (library.folder / "oligos.fa").write_text(">chr1:5:G:A,T\nACGT\n")
    assert "comma" in library.match(ok=False)


def test_qc_numbers(tmp_path):
    """An oligo with 10 and one with 11 barcodes. Each has one read, but the first two."""
    library = Library(tmp_path)
    oligos = [library.oligo(name, bases(name)) for name in ("ten", "eleven")]
    for i in range(21):
        library.add(barcode(i), oligos[i > 9], 2 if i == 0 else 1)
    library.write()
    library.match()
    out = library.folder / "out"
    result = CliRunner().invoke(main, ["qc-match", "--match-dir", str(out), "--outdir", str(out), "--id", "L"])
    assert result.exit_code == 0, result.output
    qc = json.loads((out / "L.match_qc.json").read_text())
    assert (qc["oligos"], qc["oligos_without_barcode"]) == (2, 0)
    with_barcodes = qc["barcodes_per_oligo"]
    assert (with_barcodes["median"], with_barcodes["mean"], with_barcodes["fraction_above_threshold"]) == (10.5, 10.5, 0.5)
    assert qc["thresholds"]["barcodes_per_oligo"] == 10 and qc["reads_per_oligo"] == {"mean": 11, "fraction_even": 1}
    assert qc["chance_of_new_barcode"] == round(20 / 22, 4)
    assert qc["estimated_barcodes_at_least"] == 21 + 20 * 19 / (2 * 2)
    assert qc["cut_by_position_fraction"] == 0


def test_barcodes_that_depend_on_the_order_of_the_reads(library):
    """Only the errors of the old scripts cause them, so without these errors the list would always be empty."""
    library.add(barcode(0), library.oligos["other0"], 2)
    library.write()
    listed = library.folder / "listed.txt.gz"
    for options in ((), ("--preset", "ENCSR274WZF")):
        output = library.match("--order-dependent", listed, *options, ok=False)
        assert "add its --preset and --reproduce-errors" in " ".join(output.split())
    library.match("--order-dependent", listed, "--preset", "ENCSR274WZF", "--reproduce-errors")
    assert gzip.decompress(listed.read_bytes()) == b""


@pytest.mark.parametrize("module", [match_qc, count_qc])
def test_short_numbers(module):
    texts = {950: "950", 9999: "9,999", 10000: "10K", 12345: "12K", 999499: "999K", 3000000: "3M", 25000000: "25M", 2500000000: "2.5B"}
    assert {n: module.compact(n) for n in texts} == texts


def test_qc_and_report_of_a_poor_library(library):
    """No conflicts, hardly any match, oligos without barcodes: nothing may crash, and it is pointed out."""
    library.add(barcode(0), library.oligos["other0"], 2)
    for i in range(1, 9):
        library.add(barcode(i), bases(f"foreign{i}"))
    library.write()
    out = library.folder / "out"
    _, summary = library.match()
    assert "check that the reference belongs to this library" in summary["warnings"][0]
    curve = library.folder / "curve.tsv"
    curve.write_text("TOTAL_READS\tEXPECTED_DISTINCT\tLOWER_0.95CI\tUPPER_0.95CI\n0\t0\t0\t0\n20\t15\t14\t16\n")
    for command in (["qc-match", "--match-dir", out, "--outdir", out, "--preseq", curve],
                    ["report", "--inputs", out, "--outdir", out]):
        result = CliRunner().invoke(main, [*map(str, command), "--id", "L"])
        assert result.exit_code == 0, result.output
    qc = json.loads((out / "L.match_qc.json").read_text())
    assert (qc["oligos"], qc["oligos_without_barcode"]) == (9, 8)
    assert qc["assigned_barcode_fraction"] == round(1 / 9, 4)
    assert qc["chance_of_new_barcode"] == 0.8
    assert (out / "L.match_qc.pdf").stat().st_size > 0
    page = (out / "L.report.html").read_text()
    assert "Please check" in page and "data:image/png;base64," in page and "Activity" not in page
    assert CliRunner().invoke(main, ["report", "--inputs", str(library.folder), "--id", "X", "--outdir", "."]).exit_code
