"""`mprasuite compare` decides every regression test, so it is tested by damaging files: whatever is done to
a file must be reported, and what the contract calls irrelevant must not be."""

import gzip
import json
import random
from pathlib import Path

import pytest
from click.testing import CliRunner
from hypothesis import given
from hypothesis import strategies as st

from mprasuite.compare import UNSTABLE_RTOL, CompareError, canonical_dictionary_line, compare, compare_files

DATA = Path(__file__).resolve().parents[1] / "data"
PER_OLIGO = (1, 2, 5, 6, 7, 8, 9)


def lines_of(name):
    return (DATA / name).read_text().splitlines()


def write(path, lines, end="\n"):
    path.write_text("".join(line + end for line in lines))
    return path


def edit(lines, row, column, value):
    """Copy with one cell replaced; `value` may be a function of the old cell."""
    cells = lines[row].split("\t")
    cells[column] = value(cells[column]) if callable(value) else value
    return [*lines[:row], "\t".join(cells), *lines[row + 1:]]


def shuffle_oligos(line, rng):
    cells = line.split("\t")
    order = list(range(cells[1].count(",") + 1))
    rng.shuffle(order)
    for i in PER_OLIGO:
        values = cells[i].split(",")
        cells[i] = ",".join(values[k] for k in order)
    return "\t".join(cells)


DICTIONARY = lines_of("dictionary.tsv")
MULTI = next(i for i, line in enumerate(DICTIONARY) if "," in line.split("\t")[1] and "0.010,0.000" in line)
SINGLE = next(i for i, line in enumerate(DICTIONARY) if "," not in line and "\t0.005\t" in line)


def dictionary_report(tmp_path, actual, **options):
    return compare_files("dictionary", DATA / "dictionary.tsv", write(tmp_path / "actual", actual), **options)


# --- dictionary -------------------------------------------------------------------------------------------


def test_dictionary_equals_itself_in_any_oligo_order(tmp_path):
    report = dictionary_report(tmp_path, [shuffle_oligos(line, random.Random(3)) for line in DICTIONARY])
    assert report["reproduces"] and report["rows"]["equal"] == len(DICTIONARY)
    assert (tmp_path / "actual").read_text().splitlines() != DICTIONARY, "the test shuffled nothing"


DICTIONARY_DAMAGE = {
    "row lost": (DICTIONARY[:7] + DICTIONARY[8:], "only in expected"),
    "first row lost": (DICTIONARY[1:], "only in expected"),
    "last row lost": (DICTIONARY[:-1], "only in expected"),
    "row added": (sorted([*DICTIONARY, DICTIONARY[3].replace("AAAG", "AAAC", 1)]), "only in actual"),
    "row added at the end": ([*DICTIONARY, DICTIONARY[3].replace("AAAG", "TTTT", 1)], "only in actual"),
    "row twice": (sorted([*DICTIONARY, DICTIONARY[3]]), "only in actual"),
    "barcode": (edit(DICTIONARY, SINGLE, 0, lambda s: "C" + s[1:]), "only in"),
    "oligo": (edit(DICTIONARY, SINGLE, 1, "other"), "oligos differs"),
    "oligo lost from a pair": (["\t".join(c.split(",")[0] for c in line.split("\t")) if i == MULTI else line
                                for i, line in enumerate(DICTIONARY)], "oligos differs"),
    "count": (edit(DICTIONARY, SINGLE, 2, lambda s: str(int(s) + 1)), "counts differs"),
    "total": (edit(DICTIONARY, SINGLE, 3, lambda s: str(int(s) + 1)), "reads differs"),
    "flag": (edit(DICTIONARY, MULTI, 4, "0"), "flag differs"),
    "oligo flag": (edit(DICTIONARY, MULTI, 5, "0,2"), "oligo_flags differs"),
    "error": (edit(DICTIONARY, SINGLE, 6, "0.006"), "error differs"),
    "error format": (edit(DICTIONARY, SINGLE, 6, "0.0050"), "error differs"),
    "cigar": (edit(DICTIONARY, SINGLE, 7, "200="), "cigar differs"),
    "tag": (edit(DICTIONARY, SINGLE, 8, "x"), "tag differs"),
    "position": (edit(DICTIONARY, SINGLE, 9, "1:199"), "position differs"),
    # the values stay in the row but belong to the other oligo: sorting each list by itself would hide this
    "errors of a pair swapped": (edit(DICTIONARY, MULTI, 6, lambda s: ",".join(s.split(",")[::-1])), "error differs"),
    "oligos of a pair swapped": (edit(DICTIONARY, MULTI, 1, lambda s: ",".join(s.split(",")[::-1])), "counts differs"),
    "windows line ends": ([line + "\r" for line in DICTIONARY], "position differs"),
}


@pytest.mark.parametrize("damage", DICTIONARY_DAMAGE)
def test_dictionary_damage_is_reported(damage, tmp_path):
    actual, wanted = DICTIONARY_DAMAGE[damage]
    report = dictionary_report(tmp_path, actual)
    assert not report["reproduces"]
    assert any(wanted in difference for difference in report["differences"]), report["differences"]


@pytest.mark.parametrize("actual,wanted", [
    (edit(DICTIONARY, MULTI, 6, "0.000"), "do not match up"),                                 # list too short
    (edit(DICTIONARY, MULTI, 1, lambda s: ",".join([s.split(",")[0]] * 2)), "do not match up"),  # one oligo twice
    (["\t".join(line.split("\t")[:9]) for line in DICTIONARY], "expected 10 columns, found 9"),
    ([line + "\textra" for line in DICTIONARY], "expected 10 columns, found 11"),
    ([], "has no rows"),
    (["C" + line[1:] for line in DICTIONARY], "no barcode in common"),
])
def test_dictionary_that_cannot_be_compared_is_an_error(actual, wanted, tmp_path):
    with pytest.raises(CompareError, match=wanted):
        dictionary_report(tmp_path, actual)


def test_dictionary_order_of_rows_does_not_matter_but_is_noted(tmp_path):
    shuffled = random.Random(1).sample(DICTIONARY, len(DICTIONARY))
    report = dictionary_report(tmp_path, shuffled)
    assert report["reproduces"] and "actual is not sorted" in report["notes"][0]
    assert not dictionary_report(tmp_path, edit(shuffled, 20, 3, "99"))["reproduces"]


def test_dictionary_that_goes_out_of_order_at_the_very_end(tmp_path):
    actual = [*DICTIONARY[1:], DICTIONARY[0]]  # a merge that trusted the order would report two lost rows
    assert dictionary_report(tmp_path, actual)["reproduces"]


def test_missing_final_newline_is_no_difference_but_a_cut_row_is(tmp_path):
    path = write(tmp_path / "cut", DICTIONARY)
    path.write_text(path.read_text()[:-1])
    assert compare_files("dictionary", DATA / "dictionary.tsv", path)["reproduces"]
    path.write_text(path.read_text()[:-1])
    assert not compare_files("dictionary", DATA / "dictionary.tsv", path)["reproduces"]


def test_gzip_is_recognised_and_damaged_gzip_is_an_error(tmp_path):
    packed = gzip.compress((DATA / "dictionary.tsv").read_bytes())
    path = tmp_path / "no_suffix"
    path.write_bytes(packed)
    assert compare_files("dictionary", DATA / "dictionary.tsv", path)["reproduces"]
    path.write_bytes(packed[:-20])
    with pytest.raises(CompareError, match="cannot read"):
        compare_files("dictionary", DATA / "dictionary.tsv", path)


def test_barcode_prefix_selects_rows_in_both_files(tmp_path):
    prefix = DICTIONARY[-1][:9]
    n = sum(line.startswith(prefix) for line in DICTIONARY)
    assert 0 < n < len(DICTIONARY)
    for actual in (DICTIONARY, DICTIONARY[len(DICTIONARY) - n:]):  # the whole file, or made with the same prefix
        report = dictionary_report(tmp_path, actual, barcode_prefix=prefix)
        assert report["reproduces"] and report["rows"]["expected"] == report["rows"]["actual"] == n
    with pytest.raises(CompareError, match="start with TTTT"):
        dictionary_report(tmp_path, DICTIONARY, barcode_prefix="TTTT")


def barcode_of(line):
    return line.split("\t")[0]


ADDED = "ACGT" * 5 + DICTIONARY[0][20:]
ORDER_DEPENDENT = [barcode_of(DICTIONARY[7]), barcode_of(DICTIONARY[SINGLE]), barcode_of(ADDED)]  # lost, changed, new


@pytest.fixture
def three_differences(tmp_path):
    changed = edit(DICTIONARY, SINGLE, 3, "99")
    return write(tmp_path / "actual", sorted([*changed[:7], *changed[8:], ADDED]))


@pytest.mark.parametrize("packed", [False, True])
def test_differences_at_order_dependent_barcodes_are_accepted(packed, three_differences, tmp_path):
    others = [barcode_of(line) for line in DICTIONARY[::5]] + ["A" * 20, "T" * 20]  # equal, or in neither file
    listed_barcodes = sorted({*ORDER_DEPENDENT, *others})
    listed = write(tmp_path / "list", listed_barcodes)
    if packed:
        listed.write_bytes(gzip.compress(listed.read_bytes()))
    report = compare_files("dictionary", DATA / "dictionary.tsv", three_differences, order_dependent=listed)
    assert report["reproduces"] and report["rows"]["order_dependent"] == 3
    assert (report["rows"]["different"], report["rows"]["only_expected"], report["rows"]["only_actual"]) == (0, 0, 0)
    assert report["examples"]["order_dependent"] == sorted(ORDER_DEPENDENT)
    assert "3 differences were accepted" in report["notes"][0] and report["order_dependent_listed"] == len(listed_barcodes)
    result = CliRunner().invoke(compare, ["--kind", "dictionary", "--expected", str(DATA / "dictionary.tsv"), "--actual",
                                          str(three_differences), "--order-dependent", str(listed)])
    assert result.exit_code == 0 and "3 differences were accepted" in result.output


@pytest.mark.parametrize("left_out,group", [(0, "only_expected"), (1, "different"), (2, "only_actual")])
def test_only_listed_barcodes_are_accepted(left_out, group, three_differences, tmp_path):
    listed = write(tmp_path / "list", sorted(ORDER_DEPENDENT[:left_out] + ORDER_DEPENDENT[left_out + 1:]))
    report = compare_files("dictionary", DATA / "dictionary.tsv", three_differences, order_dependent=listed)
    assert not report["reproduces"] and report["rows"]["order_dependent"] == 2 and report["rows"][group] == 1
    assert len(report["differences"]) == 1 and ORDER_DEPENDENT[left_out] in report["differences"][0]


def test_unusable_list_of_order_dependent_barcodes(three_differences, tmp_path):
    def run(kind="dictionary", name="dictionary.tsv", **options):
        compare_files(kind, DATA / name, three_differences, **options)

    with pytest.raises(CompareError, match="list is not sorted"):
        run(order_dependent=write(tmp_path / "list", sorted(ORDER_DEPENDENT, reverse=True)))
    with pytest.raises(CompareError, match="cannot open .*nowhere"):
        run(order_dependent=tmp_path / "nowhere")
    for kind in ("counts", "activity"):
        with pytest.raises(CompareError, match="dictionaries"):
            run(kind, f"{kind}.tsv", order_dependent=tmp_path / "list")


names = st.lists(st.text("ACGTabc:();_*-", min_size=1, max_size=8), min_size=1, max_size=6, unique=True)


@given(oligos=names, data=st.data())
def test_canonical_line_depends_on_content_only(oligos, data):
    values = [data.draw(st.lists(st.sampled_from("0123456789"), min_size=len(oligos), max_size=len(oligos))) for _ in range(6)]
    lists = [oligos, values[0], ["7"], ["1"], *values[1:]]
    line = "\t".join(["ACGT", *(",".join(items) for items in lists)])
    order = data.draw(st.permutations(range(len(oligos))))
    moved = "\t".join(["ACGT", *(",".join(items if len(items) == 1 else [items[k] for k in order]) for items in lists)])
    canonical = canonical_dictionary_line(line.encode())
    assert canonical == canonical_dictionary_line(moved.encode())
    # the same values, but one of them moved to another oligo, are another row
    cells = line.split("\t")
    position = data.draw(st.sampled_from([2, 5, 6, 7, 8, 9]))
    given_to = cells[position].split(",")
    rotated = given_to[1:] + given_to[:1]
    cells[position] = ",".join(rotated)
    assert (canonical_dictionary_line("\t".join(cells).encode()) == canonical) == (rotated == given_to)


# --- counts -----------------------------------------------------------------------------------------------


COUNTS = lines_of("counts.tsv")
HEADER, *ROWS = COUNTS


def counts_report(tmp_path, actual, **options):
    return compare_files("counts", DATA / "counts.tsv", write(tmp_path / "actual", actual), **options)


def test_counts_in_any_row_order(tmp_path):
    assert ROWS != sorted(ROWS), "the example should be unsorted, like files written by Perl"
    assert counts_report(tmp_path, [HEADER, *sorted(ROWS)])["reproduces"]
    assert counts_report(tmp_path, [HEADER, *random.Random(2).sample(ROWS, len(ROWS))])["reproduces"]


@pytest.mark.parametrize("actual,wanted", [
    (edit(COUNTS, 5, 4, lambda s: str(int(s) + 1)), "plasmid_r3 differs for 1 barcodes"),
    (edit(COUNTS, 5, 1, "other"), "Oligo differs"),
    (edit(COUNTS, 5, 4, lambda s: s + ".0"), "plasmid_r3 differs"),
    (COUNTS[:5] + COUNTS[6:], "only in expected"),
    ([*COUNTS, COUNTS[5]], "only in actual"),
    (edit(COUNTS, 0, 4, "plasmid_r9"), "columns only in expected: plasmid_r3; columns only in actual: plasmid_r9"),
    (["\t".join(line.split("\t")[:-1]) for line in COUNTS], "columns only in expected: k562_r5"),
    (["\t".join([*line.split("\t")[:2], *line.split("\t")[:1:-1]]) for line in COUNTS], "another order"),
])
def test_counts_damage_is_reported(actual, wanted, tmp_path):
    report = counts_report(tmp_path, actual)
    assert not report["reproduces"]
    assert any(wanted in difference for difference in report["differences"]), report["differences"]


def test_counts_with_other_columns_are_still_compared_by_name(tmp_path):
    reordered = ["\t".join([*line.split("\t")[:2], *line.split("\t")[:1:-1]]) for line in COUNTS]
    assert len(counts_report(tmp_path, reordered)["differences"]) == 1  # the order, not the values
    assert len(counts_report(tmp_path, edit(reordered, 4, 3, "12345"))["differences"]) == 2


def test_rows_without_counts_can_be_ignored(tmp_path):
    empty = "\t".join(["AAAA", "oligo", *["0"] * 10])
    with_empty = write(tmp_path / "expected", [*COUNTS, empty])
    actual = write(tmp_path / "actual", COUNTS)
    assert not compare_files("counts", with_empty, actual)["reproduces"]
    report = compare_files("counts", with_empty, actual, ignore_empty=True)
    already_empty = sum(set(line.split("\t")[2:]) == {"0"} for line in ROWS)
    assert report["reproduces"] and f"{already_empty + 1} rows without any count" in report["notes"][0]
    with pytest.raises(CompareError, match="has no rows"):
        compare_files("counts", write(tmp_path / "nothing", [HEADER, empty]), actual, ignore_empty=True)


@pytest.mark.parametrize("lines,wanted", [
    ([HEADER], "has no rows"), ([], "not a count table"), (ROWS, "not a count table"),
    ([HEADER.replace("plasmid", "a").replace("k562", "b"), *ROWS], "no count column occurs in both"),
    (edit(COUNTS, 9, 11, "1\t2"), "expected 12 columns, found 13"),
])
def test_counts_that_cannot_be_compared_are_an_error(lines, wanted, tmp_path):
    with pytest.raises(CompareError, match=wanted):
        counts_report(tmp_path, lines)


# --- activity, variant and other tables -------------------------------------------------------------------


ACTIVITY, VARIANT, SATMUT = (lines_of(f"{name}.tsv") for name in ("activity", "variant", "activity_satmut"))
FIELD = {name: ACTIVITY[0].split("\t").index(name) for name in ACTIVITY[0].split("\t")}
ROW, OTHER_ROW = [i for i, line in enumerate(ACTIVITY) if i and "NA" not in line and float(line.split("\t")[-1]) > 0.1][:2]
MISSING = next(i for i, line in enumerate(ACTIVITY) if line.endswith("\tNA\tNA\tNA"))


def table_report(tmp_path, actual, kind="activity", expected=None, **options):
    expected = write(tmp_path / "expected", expected or {"activity": ACTIVITY, "variant": VARIANT}[kind])
    return compare_files(kind, expected, write(tmp_path / "actual", actual), **options)


def scaled(factor):
    return lambda text: repr(float(text) * factor)


@pytest.mark.parametrize("kind,name", [("activity", "activity.tsv"), ("activity", "activity_satmut.tsv"), ("variant", "variant.tsv"),
                                       ("table", "activity.tsv"), ("table", "counts.tsv")])
def test_table_equals_itself(kind, name):
    report = compare_files(kind, DATA / name, DATA / name)
    assert report["reproduces"] and any(n["compared"] for n in report["numbers"])


def test_tolerance_is_relative_and_exact(tmp_path):
    for column in ("ctrl_mean", "log2FoldChange", "pvalue"):
        assert table_report(tmp_path, edit(ACTIVITY, ROW, FIELD[column], scaled(1 + 9e-10)))["reproduces"]
        report = table_report(tmp_path, edit(ACTIVITY, ROW, FIELD[column], scaled(1 + 1.1e-9)))
        assert [n["column"] for n in report["numbers"] if n["beyond_tolerance"]] == [column]
        assert report["rows"]["different"] == 1
        key = ACTIVITY[ROW].split("\t")[0]
        entry = next(n for n in report["numbers"] if n["column"] == column)
        assert entry["examples"] == [key] and entry["max_relative_difference"] == pytest.approx(1.1e-9, rel=0.01)
        assert table_report(tmp_path, edit(ACTIVITY, ROW, FIELD[column], scaled(1 + 1.1e-9)), rtol=1e-8)["reproduces"]


ACTIVITY_DAMAGE = {
    "sign": (edit(ACTIVITY, ROW, FIELD["log2FoldChange"], lambda s: s[1:] if s[0] == "-" else "-" + s), "log2FoldChange: 1 of"),
    "value lost": (edit(ACTIVITY, ROW, FIELD["pvalue"], "NA"), "pvalue: 1 values are missing"),
    "value invented": (edit(ACTIVITY, MISSING, FIELD["pvalue"], "0.5"), "pvalue: 1 values are missing"),
    "infinite": (edit(ACTIVITY, ROW, FIELD["stat"], "Inf"), "stat: 1 values are missing or not finite"),
    "garbage": (edit(ACTIVITY, ROW, FIELD["stat"], "1.2.3"), "stat: 1 values are missing"),
    "zero": (edit(ACTIVITY, ROW, FIELD["stat"], "0"), "stat: 1 of"),
    "text": (edit(ACTIVITY, ROW, FIELD["window"], "Center"), "window differs in 1 rows"),
    "position is text": (edit(ACTIVITY, ROW, FIELD["pos"], lambda s: s + ".0"), "pos differs in 1 rows"),
    "renamed row": (edit(ACTIVITY, ROW, 0, "other"), "1 rows only in expected"),
    "row lost": (ACTIVITY[:4] + ACTIVITY[5:], "1 rows only in expected"),
    "row twice": ([*ACTIVITY, ACTIVITY[4]], "1 rows only in actual"),
    "rows swapped": ([*ACTIVITY[:3], ACTIVITY[4], ACTIVITY[3], *ACTIVITY[5:]], "the rows are in another order"),
    "rows sorted": ([ACTIVITY[0], *sorted(ACTIVITY[1:], reverse=True)], "the rows are in another order"),
    "column lost": (["\t".join(line.split("\t")[:-1]) for line in ACTIVITY], "columns only in expected: padj"),
    "column added": ([line + "\tx" for line in ACTIVITY], "columns only in actual: x"),
    "column renamed": ([ACTIVITY[0].replace("lfcSE", "SE"), *ACTIVITY[1:]], "columns only in expected: lfcSE"),
    "columns swapped": (["\t".join([line.split("\t")[1], line.split("\t")[0], *line.split("\t")[2:]]) for line in ACTIVITY],
                        "the columns are in another order"),
}


@pytest.mark.parametrize("damage", ACTIVITY_DAMAGE)
def test_activity_damage_is_reported(damage, tmp_path):
    actual, wanted = ACTIVITY_DAMAGE[damage]
    report = table_report(tmp_path, actual)
    assert not report["reproduces"]
    assert any(wanted in difference for difference in report["differences"]), report["differences"]


def test_number_format_does_not_matter(tmp_path):
    actual = edit(ACTIVITY, ROW, FIELD["pvalue"], lambda s: f"{float(s):.17e}")
    assert actual != ACTIVITY and table_report(tmp_path, actual)["reproduces"]


@pytest.mark.parametrize("column", [c for c in VARIANT[0].split("\t") if c[:2] in ("A_", "B_") or "kew" in c])
def test_every_variant_column_is_compared(column, tmp_path):
    at = VARIANT[0].split("\t").index(column)
    row = next(i for i, line in enumerate(VARIANT) if i and line.split("\t")[at] not in ("NA", "0"))
    report = table_report(tmp_path, edit(VARIANT, row, at, scaled(1.001)), "variant")
    assert [n["column"] for n in report["numbers"] if n["beyond_tolerance"]] == [column]


@pytest.mark.parametrize("kind,column,before,after", [
    ("activity", "padj", "0.0099999", "0.0100001"), ("activity", "padj", "0.0499999", "0.0500001"),
    ("variant", "Skew_logFDR", "1.0000001", "0.9999999"), ("variant", "A_logPadj_BH", "2.0000001", "1.9999999"),
])
def test_changed_significance_call_is_reported_whatever_the_tolerance(kind, column, before, after, tmp_path):
    table = {"activity": ACTIVITY, "variant": VARIANT}[kind]
    at = table[0].split("\t").index(column)
    report = table_report(tmp_path, edit(table, 5, at, after), kind, edit(table, 5, at, before), rtol=0.1)
    changed = [call for call in report["calls"] if call["changed"]]
    assert len(changed) == 1 and column in changed[0]["call"] and not report["reproduces"]
    assert abs(changed[0]["expected"] - changed[0]["actual"]) == 1


def unstable_file(tmp_path, content):
    path = tmp_path / "model.json"
    path.write_text(json.dumps(content))
    return path


@pytest.mark.parametrize("wrap", [lambda names: names, lambda names: {"K562": names, "HepG2": []}])
def test_unstable_rows_are_held_to_a_looser_tolerance(wrap, tmp_path):
    key = ACTIVITY[ROW].split("\t")[0]
    model = unstable_file(tmp_path, {"unstable_oligos": wrap([f"({key};twin)"])})  # as named in the count table
    actual = edit(ACTIVITY, ROW, FIELD["log2FoldChange"], scaled(1 + UNSTABLE_RTOL / 2))
    assert not table_report(tmp_path, actual)["reproduces"]
    report = table_report(tmp_path, actual, unstable=model)
    assert report["reproduces"] and report["unstable"]["rows"] == 1
    assert next(n for n in report["unstable"]["numbers"] if n["column"] == "log2FoldChange")["max_relative_difference"] > 0.04
    for damage in (scaled(1 + 2 * UNSTABLE_RTOL), "NA"):  # looser is not anything goes
        assert not table_report(tmp_path, edit(ACTIVITY, ROW, FIELD["log2FoldChange"], damage), unstable=model)["reproduces"]
    other = edit(ACTIVITY, OTHER_ROW, FIELD["ctrl_mean"], scaled(1.001))  # the other rows keep the strict one
    assert not table_report(tmp_path, other, unstable=model)["reproduces"]


def test_unstable_alternate_allele_is_found_through_the_attributes(tmp_path):
    header, row = VARIANT[0].split("\t"), VARIANT[5].split("\t")
    values = dict(zip(header, row))
    attributes = write(tmp_path / "attributes", ["ID\tSNP\twindow\tstrand\thaplotype",
                                                 "\t".join(["the alt oligo", *(values[c] for c in ("SNP", "window", "strand", "haplotype"))])])
    model = unstable_file(tmp_path, {"unstable_oligos": ["the alt oligo"]})
    actual = edit(VARIANT, 5, header.index("B_log2FC"), scaled(1.001))
    assert not table_report(tmp_path, actual, "variant", unstable=model)["reproduces"]
    assert table_report(tmp_path, actual, "variant", unstable=model, attributes=attributes)["reproduces"]


@pytest.mark.parametrize("content", [{}, [], {"unstable_oligos": 3}, {"unstable_oligos": [1]}, {"unstable_oligos": "name"}])
def test_unusable_model_json_is_an_error(content, tmp_path):
    with pytest.raises(CompareError, match="unstable_oligos"):
        table_report(tmp_path, ACTIVITY, unstable=unstable_file(tmp_path, content))


@pytest.mark.parametrize("kind,lines,wanted", [
    ("activity", ACTIVITY[:1], "has no rows"), ("activity", [], "has no rows"),
    ("activity", [ACTIVITY[0], *(f"x{line}" for line in ACTIVITY[1:])], "have no ID in common"),
    ("activity", VARIANT, "not an activity table"), ("activity", COUNTS, "need the column ID"),
    ("activity", edit(ACTIVITY, 7, 3, "1\t2"), "line 8: expected 20 columns, found 21"),
    ("table", [ACTIVITY[0].replace("SNP", "ID"), *ACTIVITY[1:]], "not unique"),
])
def test_table_that_cannot_be_compared_is_an_error(kind, lines, wanted, tmp_path):
    with pytest.raises(CompareError, match=wanted):
        table_report(tmp_path, lines, kind, expected=ACTIVITY)


def test_table_with_r_row_names(tmp_path):
    expected = ["a_r1\tb_r1", "oligo1\t1.5\t2", "oligo2\t0\t3"]
    assert table_report(tmp_path, expected, "table", expected)["reproduces"]
    report = table_report(tmp_path, ["a_r1\tb_r1", "oligo1\t1.5\t2", "oligo2\t0\t4"], "table", expected)
    assert "b_r1: 1 of 2 values differ" in report["differences"][0]


# --- command line -----------------------------------------------------------------------------------------


def run(*args):
    return CliRunner().invoke(compare, [str(a) for a in args])


@pytest.mark.parametrize("factor,status", [(1 + 9e-10, 0), (1 + 1.1e-9, 1)])
def test_default_tolerance_of_the_command(tmp_path, factor, status):
    close = write(tmp_path / "close", edit(ACTIVITY, ROW, FIELD["stat"], scaled(factor)))
    assert run("--kind", "activity", "--expected", DATA / "activity.tsv", "--actual", close).exit_code == status


def test_exit_status_and_json(tmp_path):
    same, report = DATA / "activity.tsv", tmp_path / "report.json"
    result = run("--kind", "activity", "--expected", same, "--actual", same, "--json", report)
    assert result.exit_code == 0 and "reproduces" in result.output and json.loads(report.read_text())["reproduces"] is True

    damaged = write(tmp_path / "damaged", edit(ACTIVITY, ROW, FIELD["stat"], "9"))
    result = run("--kind", "activity", "--expected", same, "--actual", damaged, "--json", report)
    assert result.exit_code == 1 and result.output.startswith("differs")
    found = json.loads(report.read_text())
    assert found["reproduces"] is False and "stat" in found["differences"][0]

    empty = write(tmp_path / "empty", [])
    result = run("--kind", "activity", "--expected", same, "--actual", empty, "--json", report)
    assert result.exit_code == 2 and str(empty) in result.stderr and "error" in json.loads(report.read_text())


@pytest.mark.parametrize("args", [
    ("--kind", "activity", "--expected", DATA / "activity.tsv", "--actual", "/no/such/file"),
    ("--kind", "dictionary", "--expected", "/no/such/file", "--actual", DATA / "dictionary.tsv"),
    ("--kind", "counts", "--expected", DATA, "--actual", DATA / "counts.tsv"),
    ("--kind", "nonsense", "--expected", DATA / "counts.tsv", "--actual", DATA / "counts.tsv"),
    ("--kind", "counts", "--expected", DATA / "counts.tsv"),
    ("--kind", "activity", "--expected", DATA / "activity.tsv", "--actual", DATA / "activity.tsv", "--rtol", "-1"),
    ("--kind", "activity", "--expected", DATA / "activity.tsv", "--actual", DATA / "activity.tsv", "--barcode-prefix", "A"),
    ("--kind", "dictionary", "--expected", DATA / "dictionary.tsv", "--actual", DATA / "dictionary.tsv", "--ignore-empty"),
    ("--kind", "dictionary", "--expected", DATA / "dictionary.tsv", "--actual", DATA / "dictionary.tsv", "--unstable", "x"),
])
def test_errors_exit_with_status_2(args):
    assert run(*args).exit_code == 2


def test_a_crash_is_not_mistaken_for_a_difference(monkeypatch):
    def crash(*args, **options):
        raise RuntimeError("defect")

    monkeypatch.setattr("mprasuite.compare._compare_tables", crash)
    result = run("--kind", "activity", "--expected", DATA / "activity.tsv", "--actual", DATA / "activity.tsv")
    assert result.exit_code == 2 and "defect" in result.stderr


def test_bed_table_is_keyed_by_id(tmp_path):
    """Inserting a BED row on an existing chromosome reports only the inserted id, not shifted rows."""
    header = "#chr\tstart\tstop\tid\tscore\tstrand\tlog2fc"
    expected = [header, "chr1\t10\t11\tvar1\t.\t+\t0.5", "chr1\t200\t201\tvar2\t.\t-\t1.2"]
    actual = [header, "chr1\t10\t11\tvar1\t.\t+\t0.5", "chr1\t50\t51\tnew_ctrl\t.\t+\t0.0", "chr1\t200\t201\tvar2\t.\t-\t1.2"]
    report = table_report(tmp_path, actual, "table", expected)
    assert not report["reproduces"]
    assert report["differences"] == ["1 rows only in actual: new_ctrl"]
    assert report["rows"]["different"] == 0


def test_compare_json_sanitizes_non_finite_values(tmp_path, monkeypatch):
    """Non-finite floats in a compare report serialize as JSON null rather than raising."""
    monkeypatch.setattr(
        "mprasuite.compare.compare_files",
        lambda *args, **options: {
            "kind": "activity", "reproduces": True,
            "rows": {"expected": 1, "actual": 1, "different": 0},
            "differences": [], "notes": [],
            "numbers": [{"column": "stat", "max_relative_difference": float("nan"), "median_relative_difference": float("inf")}],
        },
    )
    out = tmp_path / "report.json"
    result = run("--kind", "activity", "--expected", DATA / "activity.tsv", "--actual", DATA / "activity.tsv", "--json", out)
    assert result.exit_code == 0
    written = json.loads(out.read_text())
    assert written["numbers"][0]["max_relative_difference"] is None
    assert written["numbers"][0]["median_relative_difference"] is None
