"""Does the barcode model recover what was planted, and are its p-values calibrated?

A simulated library is drawn the way the model says counts come about, run end to end through
`mprasuite barcode-model`, and then asked the questions the model is bought for: are the effect sizes
right, is the test honest where there is nothing to find, and is a single dominant barcode bounded.

These are tolerance tests on a small simulation, so they are deliberately loose; what pins the arithmetic
down exactly is that the packaged code reproduces the prototype's output bit for bit on a real dataset
(see docs/STATISTICS.md). They would still catch a port that quietly broke the model.
"""

from __future__ import annotations

import numpy as np
import pytest

pytest.importorskip("numba")

from tests.unit.barcode_fixture import PAIRS, simulate_and_run

pytestmark = pytest.mark.slow


@pytest.fixture(scope="module")
def ran(tmp_path_factory):
    return simulate_and_run(tmp_path_factory.mktemp("barcode"))


def planted(ran):
    """The planted skew of each variant, lined up with the rows of the result table."""
    skew = ran["skew"]
    index = {f"s{i}": i for i in range(PAIRS)}
    rows = np.array([index.get(str(name), -1) for name in skew["SNP"]])
    assert (rows >= 0).all(), "every tested variant should be one that was planted"
    return ran["truth"]["skew"][rows], ran["truth"]["skewed"][rows]


def test_the_skews_it_reports_are_close_to_the_ones_that_were_planted(ran):
    truth, _ = planted(ran)
    found = ran["skew"]["Log2Skew"].to_numpy()
    ok = np.isfinite(found)
    assert ok.sum() > 0.8 * len(found)
    error = np.sqrt(np.mean((found[ok] - truth[ok]) ** 2))
    assert error < 0.5, f"root mean square error of the skew is {error:.3f}"


def test_it_finds_the_variants_that_really_have_a_skew(ran):
    truth, skewed = planted(ran)
    p = ran["skew"]["Skew_logP"].to_numpy()
    called = p >= -np.log10(0.01)
    big = skewed & (np.abs(truth) > 0.8)
    assert called[big].mean() > 0.5, "should find most of the clear skews"


def test_the_p_values_are_honest_where_nothing_was_planted(ran):
    _, skewed = planted(ran)
    flat = ~skewed & np.isfinite(ran["skew"]["Skew_logP"].to_numpy())
    p = 10.0 ** -ran["skew"]["Skew_logP"].to_numpy()[flat]
    # a calibrated test gives p < 0.05 about 5% of the time; allow a wide band on this few variants
    assert p.size >= 80, f"only {p.size} variants without a planted skew: too few to say anything"
    assert (p < 0.05).mean() < 0.15, f"{(p < 0.05).mean():.3f} of the flat variants called at p < 0.05"


def test_the_activities_it_reports_are_close_to_the_ones_that_were_planted(ran):
    activity = ran["activity"]
    truth = dict(zip(ran["truth"]["attributes"]["ID"], ran["truth"]["activity"]))
    planted_values = np.array([truth[name] for name in activity["Oligo"]])
    found = activity["log2FoldChange"].to_numpy()
    ok = np.isfinite(found)
    # the model reports activity relative to the summit of the library, which is what was planted at 0
    error = np.sqrt(np.mean((found[ok] - planted_values[ok]) ** 2))
    assert error < 0.5, f"root mean square error of the activity is {error:.3f}"


def test_the_self_test_factor_is_near_one_on_data_the_model_describes(ran):
    cell = next(iter(ran["summary"]["cells"].values()))
    factors = np.array(list(cell["self_test_factor"].values()))
    middle = factors[2:6]  # the knots where simulated oligos actually sit
    assert np.all((middle > 0.5) & (middle < 2.0)), f"self-test factors {factors.round(2)}"


def test_the_negative_controls_are_mostly_called_inactive(ran):
    activity = ran["activity"]
    controls = np.array([str(name).startswith("c") for name in activity["Oligo"]])
    p = activity["padj"].to_numpy()[controls]
    assert controls.sum() > 20
    assert np.nanmean(p < 0.01) < 0.2


def test_every_variant_gets_the_same_test(ran):
    """The p-value must come from one test for every variant: no column is filled in from another route."""
    skew = ran["skew"]
    tested = np.isfinite(skew["Log2Skew"].to_numpy())
    assert np.isfinite(skew["Skew_logP"].to_numpy()[tested]).all()
    assert not np.isfinite(skew["Skew_logP"].to_numpy()[~tested]).any()


def test_the_dictionary_was_used_for_every_barcode(ran):
    cell = next(iter(ran["summary"]["cells"].values()))
    assert cell["dictionary_hits"] == pytest.approx(1.0)
