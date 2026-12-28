"""R behaviours, against what R 4.1.2 made of the files in tests/golden/model/rcompat."""

import gzip
import math
import random
from pathlib import Path

import numpy as np
import pandas as pd
import pytest

from mprasuite import rcompat

GOLDEN = Path(__file__).parents[1] / "golden/model/rcompat"


def lines(name):
    return (GOLDEN / name).read_text().split("\n")[:-1]


# --- numbers ---------------------------------------------------------------------------------------


def test_format_doubles_matches_r():
    values = [float.fromhex(text) for text in lines("doubles.txt")]
    expected = lines("expected/doubles.txt")
    wrong = [(v, e, g) for v, e, g in zip(values, expected, rcompat.format_doubles(values), strict=True) if e != g]
    assert not wrong


@pytest.mark.parametrize(
    ("value", "text"),
    [
        (100000.0, "1e+05"),  # 5 characters against 6
        (123456.0, "123456"),
        (0.0001, "1e-04"),
        (0.00012, "0.00012"),  # equal width: fixed wins
        (1e15, "1e+15"),
        (0.1 + 0.2, "0.3"),
        (1 / 3, "0.333333333333333"),
        (2 / 3 * 1e-7, "6.66666666666667e-08"),
        (-0.0, "0"),
        (math.nan, "NA"),
        (-math.inf, "-Inf"),
        (1e-300, "1e-300"),
    ],
)
def test_format_doubles_by_hand(value, text):
    assert rcompat.format_doubles([value]) == [text]


def test_format_doubles_keeps_positions():
    values = [math.nan, 1.5, 0.0, math.inf, -2e-9, 7.0]
    assert rcompat.format_doubles(values) == ["NA", "1.5", "0", "Inf", "-2e-09", "7"]
    assert rcompat.format_doubles([]) == []


def test_logarithms():
    assert rcompat.log10([100.0, 0.0, math.nan]).tolist()[:2] == [2.0, -math.inf]
    assert math.isnan(rcompat.log10([math.nan])[0])
    assert rcompat.log2([[8.0, 0.5]]).tolist() == [[3.0, -1.0]]


def test_row_means_round_once():
    # in double precision 1e16 + 1 is 1e16 again and the mean would be 0
    assert rcompat.row_means(np.array([[1e16, 1.0, 1.0, -1e16]])).tolist() == [0.5]
    assert rcompat.row_means(np.array([[1, 2], [5, 5]])).tolist() == [1.5, 5.0]


# --- order -----------------------------------------------------------------------------------------


def test_order_matches_r():
    ids = lines("ids.txt")
    expected = lines("expected/ids.txt")
    assert [ids[i] for i in rcompat.order(ids)] == expected
    assert sorted(ids) != expected  # the test would not notice a plain sort otherwise


def test_factor_levels_do_not_depend_on_input_order():
    expected = lines("expected/ids.txt")
    shuffled = expected * 2
    random.Random(1).shuffle(shuffled)
    assert rcompat.factor_levels(shuffled) == expected


def test_case_decides_last():
    names = ["b", "B", "ab", "Ab", "aB", "a", "A", "a_1", "A:1", "a1"]
    assert [names[i] for i in rcompat.order(names)] == ["a", "A", "a_1", "A:1", "a1", "ab", "aB", "Ab", "b", "B"]


def test_order_of_several_columns_is_stable_with_missing_last():
    first = ["b", "a", None, "a", "b"]
    second = pd.Series([1, 10, 0, 9, 1], dtype="Int64")
    assert rcompat.order(first, second).tolist() == [3, 1, 0, 4, 2]


def test_non_ascii_identifier_is_an_error():
    with pytest.raises(ValueError, match="gène"):
        rcompat.order(["a", "gène"])


# --- tables ----------------------------------------------------------------------------------------


def test_read_delim_and_write_table_match_r(tmp_path):
    rcompat.write_table(tmp_path / "out.tsv", rcompat.read_delim(GOLDEN / "columns.tsv"))
    assert (tmp_path / "out.tsv").read_text() == (GOLDEN / "expected/columns.tsv").read_text()


def test_read_delim_without_conversion_keeps_text(tmp_path):
    path = tmp_path / "t.tsv"
    path.write_text("md-tag\t1kg\tref\n007\t0.50\tT\n\tNA\tT\n")
    table = rcompat.read_delim(path, convert=False)
    assert table.columns.tolist() == ["md-tag", "1kg", "ref"]
    assert table["md-tag"].tolist() == ["007", ""]
    assert table["1kg"].isna().tolist() == [False, True]
    assert table["ref"].tolist() == ["T", "T"]
    path.write_text("a\tb\ta\n1\t2\t3\n")
    with pytest.raises(ValueError, match="column 'a' occurs more than once"):
        rcompat.read_delim(path, convert=False)


def test_rows_that_end_early(tmp_path):
    path = tmp_path / "t.tsv"
    path.write_text("a\tb\n1\tx\n2\n")
    assert rcompat.read_delim(path)["b"].tolist() == ["x", ""]  # as in R
    with pytest.raises(ValueError, match="t.tsv, line 3: expected 2 fields, found 1"):
        rcompat.read_delim(path, convert=False)


def test_damaged_files_are_named(tmp_path):
    whole = gzip.compress("".join(f"{i}\t{i * 7919}\n" for i in range(5000)).encode())
    for name, content in (("cut.gz", whole[:-2000]), ("changed.gz", whole[:3000] + b"\0" * 50 + whole[3050:]),
                          ("not_gzip.gz", b"1\t2\n"), ("gzip_without_suffix", whole)):  # fmt: skip
        (tmp_path / name).write_bytes(content)
        with pytest.raises(ValueError, match=f"{name} is damaged or incomplete"):
            rcompat.read_delim(tmp_path / name)


def test_row_names(tmp_path):
    path = tmp_path / "r.tsv"
    rcompat.write_table(path, pd.DataFrame({"x": [1, 2], "y": [0.5, np.nan]}), row_names=["(a;b)", "c"])
    assert path.read_text() == "x\ty\n(a;b)\t1\t0.5\nc\t2\tNA\n"
    table = rcompat.read_delim(path)
    assert table.index.tolist() == ["(a;b)", "c"]
    assert table["x"].tolist() == [1, 2]


def test_gzipped_tables(tmp_path):
    (tmp_path / "t.tsv.gz").write_bytes(gzip.compress(b"x\na\n"))
    assert rcompat.read_delim(tmp_path / "t.tsv.gz")["x"].tolist() == ["a"]


def test_an_interrupted_table_does_not_get_its_name(tmp_path):
    with pytest.raises(ValueError, match="zip"):  # fewer row names than rows, found while writing
        rcompat.write_table(tmp_path / "t.tsv", pd.DataFrame({"x": range(9)}), row_names=["a", "b"])
    (left,) = tmp_path.iterdir()
    assert left.name.startswith(".t.tsv.") and left.name.endswith(".partial")


def test_type_conversion():
    def converted(*values):
        return rcompat.format_column(rcompat.type_convert(pd.Series(values)))

    assert converted("100000", " 7") == ["100000", "7"]  # integer
    assert converted("100000", "7 ") == ["1e+05", "7"]  # double, because of the trailing blank
    assert converted("-2147483648", "1") == ["-2147483648", "1"]
    assert converted("100000000000", "1") == ["1e+11", "1"]
    assert converted("T", "") == ["TRUE", "NA"]
    assert converted("T", "", "x") == ["T", "", "x"]


def test_too_many_fields_name_the_file(tmp_path):
    path = tmp_path / "bad.tsv"
    path.write_text("a\tb\n1\t2\n1\t2\t3\n")
    with pytest.raises(ValueError, match="bad.tsv.*line 3"):
        rcompat.read_delim(path)


def test_empty_file(tmp_path):
    (tmp_path / "empty.tsv").write_text("")
    with pytest.raises(ValueError, match="empty"):
        rcompat.read_delim(tmp_path / "empty.tsv")
