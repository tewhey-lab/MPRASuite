"""The barcode model: its inputs, its calibration and the shape of what it writes.

The arithmetic of the likelihood is not tested here. It was moved unchanged from the validated prototype,
and what guards it is `tests/golden/barcode/test_barcode_model.py`, which fits a simulated library end to
end, plus the comparison against the prototype's own output that the port was accepted on.
"""

from __future__ import annotations

import json
from pathlib import Path

import numpy as np
import pytest

from mprasuite.barcode import calibrate
from mprasuite.barcode.inputs import EDGES, classes, read_dictionary


def write(path: Path, rows: list[str]) -> Path:
    path.write_text("".join(row + "\n" for row in rows))
    return path


# ---- the dictionary


def test_a_barcode_is_classed_by_its_reads_in_the_dictionary(tmp_path):
    path = write(tmp_path / "d.ct.parsed", [
        "AAAA\toligo1\t1\t1\t2\t2\t0.1\t*\t*\tNA",
        "CCCC\toligo2\t5,5\t10\t2\t2\t0.1\t*\t*\tNA",
        "GGGG\toligo3\t1\t100\t2\t2\t0.1\t*\t*\tNA",
    ])  # fmt: skip
    kind, hits = read_dictionary(path, np.array(["AAAA", "CCCC", "GGGG"]))
    # EDGES = (2, 3, 4, 6, 9, 13, 21, 41, 81): 1 read -> 0, 10 reads -> 5, 100 reads -> 9
    assert kind.tolist() == [0, 5, 9]
    assert hits == 1.0
    assert classes(kind) == len(EDGES) + 1


def test_a_barcode_the_dictionary_does_not_list_is_treated_as_a_single_read(tmp_path):
    path = write(tmp_path / "d.ct.parsed", ["AAAA\toligo1\t1\t7\t2\t2\t0.1\t*\t*\tNA"])
    kind, hits = read_dictionary(path, np.array(["AAAA", "TTTT"]))
    assert kind.tolist() == [4, 0]  # 7 reads -> class 4; unknown -> class 0, as a single read
    assert hits == 0.5


def test_a_dictionary_whose_fourth_field_is_not_a_count_is_named(tmp_path):
    path = write(tmp_path / "wrong.tsv", ["AAAA\toligo1\t1\tnot_a_number\t2"])
    with pytest.raises(ValueError, match="fourth field of a dictionary"):
        read_dictionary(path, np.array(["AAAA"]))


def test_an_empty_dictionary_is_refused(tmp_path):
    with pytest.raises(ValueError, match="no usable row"):
        read_dictionary(write(tmp_path / "empty.tsv", []), np.array(["AAAA"]))


def test_without_a_dictionary_there_is_one_class():
    assert classes(None) == 1


# ---- the zero point and the two calibration factors


def test_the_zero_point_is_the_summit_not_the_mean():
    rng = np.random.default_rng(0)
    # most oligos sit at 0.5, a long tail of active ones pulls the mean up
    activity = np.concatenate([rng.normal(0.5, 0.1, 5000), rng.normal(3.0, 1.0, 2000)])
    found = calibrate.center(activity)
    assert abs(found - 0.5) < 0.1
    assert found < activity.mean() - 0.5


def test_the_self_test_factor_is_one_when_the_ratios_already_follow_chi_square():
    rng = np.random.default_rng(1)
    lr = rng.chisquare(1, 40_000)
    factor = calibrate.inflation(lr, np.zeros(len(lr)))
    # the knots near the activity of the oligos are the ones that were measured
    assert 0.9 < factor[np.argmin(np.abs(calibrate.KNOTS))] < 1.1


def test_the_self_test_factor_grows_when_the_ratios_are_too_large():
    rng = np.random.default_rng(2)
    factor = calibrate.inflation(3 * rng.chisquare(1, 40_000), np.zeros(40_000))
    assert factor[np.argmin(np.abs(calibrate.KNOTS))] > 1.5


def test_by_activity_interpolates_between_the_knots():
    factor = np.arange(len(calibrate.KNOTS), dtype=float)
    middle = calibrate.by_activity(factor, np.array([calibrate.KNOTS[3]]))
    assert middle[0] == pytest.approx(3.0)
    assert calibrate.by_activity(factor, np.array([np.nan]))[0] == pytest.approx(
        np.interp(0.0, calibrate.KNOTS, factor)
    )


def test_capping_limits_one_dominant_barcode_but_leaves_the_rest():
    oligo = np.zeros(10, dtype=np.int64)
    dna = np.ones(10)
    rna = np.ones(10)
    rna[0] = 1000.0  # one barcode carrying the whole oligo
    out = calibrate.capped(dna, rna, oligo, 1, cap=5.0)
    # the limit is a multiple of the oligo's own ratio, which the outlier itself raises, so it is not cut to
    # the others' level -- but it is brought down by most of an order of magnitude
    assert out[0] < 0.2 * rna[0]
    assert out[1:].tolist() == [1.0] * 9
    assert calibrate.capped(dna, np.ones(10), oligo, 1, cap=5.0).tolist() == [1.0] * 10


def test_the_between_replicate_variance_is_zero_with_a_single_replicate():
    n = 10
    oligo = np.repeat(np.arange(n), 100)
    rng = np.random.default_rng(3)
    dna = rng.poisson(5, (len(oligo), 2)).astype(float)
    rna = rng.poisson(5, (len(oligo), 1)).astype(float)
    half = rng.integers(0, 2, len(oligo))
    (variance, _), (skew_variance, _) = calibrate.between(
        dna, rna, np.ones(2), np.ones(1), oligo, n, half, np.array([0]), np.array([1])
    )
    assert variance == 0.0 and skew_variance == 0.0


# ---- the numba guard


def test_the_message_for_a_missing_numba_names_the_extra():
    from mprasuite.barcode import _numba

    assert "mprasuite[barcode-model]" in _numba.HINT
    assert "does not need it" in _numba.HINT


# ---- damaged and unsuitable input
#
# These stand in for the cases in tests/golden/test_robustness.py, which cannot run this command: its
# simulated library has too few barcodes per oligo. Every one of these fails while the inputs are read,
# before any fitting, so they are quick.


def inputs_for(tmp_path):
    from tests.unit.barcode_fixture import simulate, write_inputs

    return write_inputs(tmp_path / "input", simulate())


def invoke(files, **replace):
    from click.testing import CliRunner

    from mprasuite.barcode.cli import barcode_model

    paths = {**files, **replace}
    arguments = [
        "--counts", str(paths["counts"]), "--condition", str(paths["condition"]),
        "--attributes", str(paths["attributes"]), "--id", "SIM",
        "--outdir", str(paths["outdir"]), "--sample", "20000",
    ]  # fmt: skip
    if paths.get("dictionary"):
        arguments += ["--dictionary", str(paths["dictionary"])]
    return CliRunner().invoke(barcode_model, arguments)


@pytest.mark.slow
def test_an_oligo_level_count_table_is_refused_by_name(tmp_path):
    pytest.importorskip("numba")
    files = inputs_for(tmp_path)
    oligo_level = tmp_path / "oligo_counts.tsv"
    rows = ["Oligo\tplasmid_r1\tplasmid_r2\tplasmid_r3\tk562_r1\tk562_r2\tk562_r3"]
    rows += [f"v{i}_ref\t5\t5\t5\t5\t5\t5" for i in range(4)]
    write(oligo_level, rows)
    result = invoke(files, counts=oligo_level, outdir=tmp_path / "out")
    assert result.exit_code != 0
    assert "barcode-level" in str(result.output) + str(result.exception)


@pytest.mark.slow
def test_a_library_with_too_few_barcodes_an_oligo_says_so(tmp_path):
    pytest.importorskip("numba")
    from tests.unit.barcode_fixture import simulate, write_inputs

    data = simulate()
    # keep three barcodes of each oligo: far below the thirty the noise fit needs
    data["counts"] = data["counts"].groupby("Oligo", sort=False).head(3)
    files = write_inputs(tmp_path / "input", data)
    result = invoke(files, outdir=tmp_path / "out")
    assert result.exit_code != 0
    assert "30 barcodes" in str(result.output) + str(result.exception)


@pytest.mark.slow
def test_a_condition_file_for_another_cell_type_is_an_error(tmp_path):
    pytest.importorskip("numba")
    files = inputs_for(tmp_path)
    write(files["condition"], ["plasmid_r1\tDNA", "plasmid_r2\tDNA", "plasmid_r3\tDNA"])
    result = invoke(files, outdir=tmp_path / "out")
    assert result.exit_code != 0


@pytest.mark.slow
def test_a_dictionary_that_is_not_one_is_named(tmp_path):
    pytest.importorskip("numba")
    files = inputs_for(tmp_path)
    write(files["dictionary"], ["this is not a dictionary"])
    result = invoke(files, outdir=tmp_path / "out")
    assert result.exit_code != 0
    assert "dictionary" in str(result.output) + str(result.exception)


# ---- what it writes


@pytest.fixture(scope="module")
def ran(tmp_path_factory):
    """A tiny library fitted end to end, so that the tables can be looked at. Needs numba.

    Module-scoped on purpose: fitting the noise is the expensive part of this model, and every test below
    only reads what one run produced.
    """
    pytest.importorskip("numba")
    from tests.unit.barcode_fixture import simulate_and_run

    return simulate_and_run(tmp_path_factory.mktemp("barcode"))


@pytest.mark.slow
def test_the_variant_table_carries_the_shipped_column_names(ran):
    columns = list(ran["skew"].columns)
    for name in ("ID", "comb", "SNP", "A_log2FC", "B_log2FC", "A_logPadj_BH", "Log2Skew", "Skew_SE",
                 "skewStat", "Skew_logP", "Skew_logFDR", "Skew_logFDR_act"):  # fmt: skip
        assert name in columns, name


@pytest.mark.slow
def test_the_holdout_columns_are_absent_and_the_halves_are_there_instead(ran):
    columns = list(ran["skew"].columns)
    assert not [c for c in columns if c.endswith("_holdout")]
    assert "Log2Skew_half0" in columns and "Log2Skew_half1" in columns


@pytest.mark.slow
def test_the_plasmid_difference_is_reported_so_the_one_assumption_can_be_checked(ran):
    assert "plasmid_difference" in ran["skew"].columns


@pytest.mark.slow
def test_the_summary_reports_both_calibration_factors(ran):
    summary = ran["summary"]
    cell = next(iter(summary["cells"].values()))
    assert set(cell["self_test_factor"])  # one value per knot
    assert cell["between_replicate_variance"]["replicates"] == 3
    assert "zero_point" in cell


@pytest.mark.slow
def test_both_tables_are_written_and_can_be_read_back(ran):
    for kind in ("activity", "emvar"):
        path = Path(next(iter(ran["summary"]["cells"].values()))["files"][kind])
        assert path.exists() and path.suffix == ".out", path  # as the model step writes them
        assert "\t" in path.read_text().splitlines()[0]
    assert not list(Path(ran["outdir"]).rglob("*.partial*")), "an unfinished file was left behind"


@pytest.mark.slow
def test_the_summary_is_valid_json_with_the_options_it_ran_with(ran):
    text = (ran["outdir"] / "SIM.barcode_model.json").read_text()
    summary = json.loads(text)
    assert summary["method"] == "barcode model"
    assert summary["options"]["prior"] is False
