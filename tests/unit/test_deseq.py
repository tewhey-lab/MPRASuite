"""`mprasuite.deseq` against DESeq2 1.34.0, and what must hold whatever the reference says.

The reference values in tests/golden/stats come from R (see regenerate.sh there) and are matched to the last
bit; docs/NUMERICS.md explains why. To compare on complete data too, run tests/legacy/stats_oracle.R in the
directory of the counts and name its output directories:

    MPRA_STATS_ORACLE=DIR:DIR pytest tests/unit/test_deseq.py
"""

import os
import platform
from pathlib import Path

import numpy as np
import pytest

from mprasuite import deseq

GOLDEN = Path(__file__).parents[1] / "golden" / "stats"
CASES = [
    GOLDEN / name
    for name in (
        "joint",
        "joint_constant_trend",
        "joint_3_replicates",
        "cell",
        "cell_2_replicates",
        "cell_3_replicates",
        "cell_4_replicates",
        "unpaired",
        "unpaired_3_replicates",
        "nested",
        "paired",
    )
]
COMPLETE = [Path(directory) for directory in os.environ.get("MPRA_STATS_ORACLE", "").split(":") if directory]

exact = pytest.mark.skipif(
    platform.libc_ver()[0] != "glibc" or platform.machine() != "x86_64",
    reason="R took its logarithms from glibc on x86-64; other libraries round differently",
)


def read_text(path):
    header, *rows = (line.split("\t") for line in path.read_text().splitlines())
    return dict(zip(header, map(list, zip(*rows))))


def read_numbers(path):
    return {
        name: np.array([np.nan if v == "NA" else float(v) for v in values])
        for name, values in read_text(path).items()
    }


def assert_identical(label, expected, actual, last_digits=0):
    """Fail unless all numbers are the same, or within some units in the last place."""
    expected, actual = np.asarray(expected, float), np.asarray(actual, float)
    assert expected.shape == actual.shape, label
    close = np.abs(actual - expected) <= last_digits * np.spacing(np.abs(expected))
    rows = np.flatnonzero(~((expected == actual) | close | (np.isnan(expected) & np.isnan(actual))))
    if len(rows):
        first = f"row {rows[0]}: expected {expected[rows[0]]!r}, got {actual[rows[0]]!r}"
        pytest.fail(f"{label}: {len(rows)} of {len(expected)} differ, first {first}")


def options(directory):
    return dict(line.split("=", 1) for line in (directory / "run.txt").read_text().splitlines())


class Reference:
    """One run of stats_oracle.R mode=deseq: its inputs, and the tables it wrote."""

    def __init__(self, directory):
        self.directory = directory
        self.run = options(directory)
        inputs = directory.parent  # file names are relative to the directory R ran in
        rows = (inputs / self.run["counts"]).read_text().splitlines()[1:]
        self.counts = np.array([row.split("\t")[1:] for row in rows], dtype=float)
        self.samples = {name: np.array(v) for name, v in read_text(inputs / self.run["samples"]).items()}
        if "only" in self.run:
            factor, level, *first = self.run["only"].split(",")
            keep = np.flatnonzero(self.samples[factor] == level)[: int(first[0]) if first else None]
            self.counts = self.counts[:, keep]
        self.expressed = self.counts.any(axis=1)
        self.design = np.column_stack(list(self.table("design").values()))
        self.size_factors = self.table("size_factors")["size_factor"]
        self.coefficients = (directory / "coefficients.txt").read_text().splitlines()

    def table(self, name):
        return read_numbers(self.directory / f"{name}.tsv")

    def wald(self, **options):
        dispersions = self.table("wald")["dispersion"]
        return deseq.nbinom_wald_test(self.counts, self.size_factors, dispersions, self.design, **options)

    def comparisons(self, fit):
        """The tests that R wrote as results_*.tsv, by the name used there."""
        found = {}
        if "name" in self.run:
            found["name"] = fit.coefficient(self.coefficients.index(self.run["name"]))
        if "versus" in self.run:
            weights = np.zeros(len(self.coefficients))
            weights[[self.coefficients.index(name) for name in self.run["versus"].split(",")]] = 1, -1
            found["versus"] = fit.contrast(weights)
        for pair in filter(None, self.run.get("pair", "").split(";")):
            factor, level, base = pair.split(",")
            compared = np.isin(self.samples[factor], [level, base])
            found[level] = fit.coefficient(self.coefficients.index(f"{factor}_{level}_vs_{base}"), compared)
        return found


@pytest.fixture(scope="module")
def reference(request):
    return Reference(request.param)


def runs(wanted=lambda options: True):
    """Give a test each run of R whose options are `wanted`, as its argument `reference`."""
    chosen = [directory for directory in [*CASES, *COMPLETE] if wanted(options(directory))]
    names = [directory.name for directory in chosen]
    return pytest.mark.parametrize("reference", chosen, indirect=True, ids=names, scope="module")


@pytest.fixture(scope="module")
def joint():
    return Reference(GOLDEN / "joint")


# ---- against R


@exact
@runs(lambda options: "size_factors" not in options)
def test_size_factors(reference):
    assert_identical("size factors", reference.size_factors, deseq.estimate_size_factors(reference.counts))


@exact
@runs(lambda options: "dispersions" not in options)
def test_dispersions(reference):
    fit_type = reference.run.get("fit_type", "local")
    actual = deseq.estimate_dispersions(
        reference.counts, reference.size_factors, reference.design, fit_type=fit_type
    )
    for name, value in reference.table("globals").items():
        assert_identical(name, value, [getattr(actual, name)])
    for name, values in reference.table("dispersions").items():
        if name in ("gene_iterations", "map_iterations", "outlier"):
            values = np.where(reference.expressed, values, 0)
        assert_identical(name, values, getattr(actual, name))


@exact
@runs()
def test_coefficients(reference):
    expected, fit = reference.table("wald"), reference.wald()
    for name in ("iterations", "converged"):
        assert_identical(name, np.where(reference.expressed, expected[name], 0), getattr(fit, name))
    assert_identical("optimised", expected["iterations"] == 100, fit.optimised)
    # the only coefficient of ~1 is a log2(), which newer C libraries round differently once in 10,000 times
    last_digits = 1 if len(reference.coefficients) == 1 else 0
    for j, name in enumerate(reference.coefficients):
        assert_identical(name, expected[f"beta_{j}"], fit.beta[:, j], last_digits)
        assert_identical(f"error of {name}", expected[f"se_{j}"], fit.beta_se[:, j], last_digits)


@exact
@runs(lambda options: {"name", "versus", "pair"} & options.keys())
def test_results(reference):
    for label, actual in reference.comparisons(reference.wald()).items():
        expected = reference.table(f"results_{label}")
        for name in ("lfc", "se", "stat", "pvalue"):
            assert_identical(f"{label} {name}", expected[name], getattr(actual, name))
        assert_identical(f"{label} padj", expected["padj"], deseq.p_adjust(actual.pvalue))


def test_reference_rows_reach_every_special_case():
    seen = dict.fromkeys(
        [
            "no counts",
            "no counts in the groups compared",
            "failed regression",
            "dispersion outlier",
            "dispersion at the lower bound",
            "dispersion too low for the trend",
            "dispersion at the upper bound",
            "search without a step",
            "search ended by a grid",
            "prior from 1 degrees of freedom",
            "prior from 2 degrees of freedom",
            "prior from 3 degrees of freedom",
        ],
        0,
    )
    for directory in CASES:
        case = Reference(directory)
        dispersions, wald = case.table("dispersions"), case.table("wald")
        samples, coefficients = case.design.shape
        seen["no counts"] += np.sum(~case.expressed)
        seen["failed regression"] += np.sum(wald["iterations"] == 100)
        seen["dispersion outlier"] += np.nansum(dispersions["outlier"])
        seen["dispersion at the lower bound"] += np.sum(dispersions["gene_est"] == 1e-8)
        seen["dispersion too low for the trend"] += np.sum(abs(dispersions["gene_est"] - 5e-7) < 4e-7)
        seen["dispersion at the upper bound"] += np.sum(dispersions["gene_est"] == max(10, samples))
        seen["search without a step"] += np.sum(dispersions["gene_iterations"] == 1)
        seen["search ended by a grid"] += np.sum(dispersions["gene_iterations"] == 100)
        above_its_minimum = case.table("globals")["prior_var"] > 0.25
        if samples - coefficients <= 3 and above_its_minimum:
            seen[f"prior from {samples - coefficients} degrees of freedom"] += 1
        for path in directory.glob("results_*.tsv"):
            results = read_numbers(path)
            seen["no counts in the groups compared"] += np.sum(
                (results["lfc"] == 0) & (results["pvalue"] == 1)
            )
    assert all(seen.values()), seen


@pytest.mark.parametrize("method", ["BH", "bonferroni"])
def test_p_adjust(method):
    table = read_numbers(GOLDEN / "numerics" / "p_adjust.tsv")
    assert_identical(method, table[method], deseq.p_adjust(table["p"], method))


def test_density_mode():
    samples = read_text(GOLDEN / "numerics" / "density_input.tsv")
    values = np.array([np.nan if v == "NA" else float(v) for v in samples["value"]])
    modes = read_text(GOLDEN / "numerics" / "density.tsv")
    for name, mode in zip(modes["sample"], modes["mode"]):
        x = values[np.array(samples["sample"]) == name]
        assert deseq.density_mode(x) == pytest.approx(float(mode), rel=1e-14), name


def test_paired_t_test():
    table = read_numbers(GOLDEN / "numerics" / "t_test.tsv")
    a, b = (np.column_stack([table[f"{side}{j}"] for j in range(1, 6)]) for side in "ab")
    statistic, pvalue = deseq.paired_t_test(a, b)
    assert statistic.tolist() == table["statistic"].tolist() and pvalue.tolist() == table["pvalue"].tolist()


def test_paired_t_test_is_nan_where_r_stops():
    a = np.array([[1.0, 2.0, 3.0], [1.0, np.nan, np.nan], [1.0, 2.0, 4.0]])
    b = np.array([[0.0, 1.0, 2.0], [0.0, 1.0, 2.0], [0.0, 1.0, 2.0]])  # constant difference, one pair, fine
    statistic, pvalue = deseq.paired_t_test(a, b)
    assert np.isnan(statistic).tolist() == np.isnan(pvalue).tolist() == [True, True, False]


# ---- whatever the reference


@pytest.fixture(scope="module")
def simulated():
    """Counts of two groups of five samples whose parameters are known."""
    rng = np.random.default_rng(7)
    genes = 900
    effects = rng.normal(0, 1.5, genes // 6)
    # as many changes up as down: size factors are medians, so an imbalance would shift them
    lfc = np.concatenate([effects, -effects, np.zeros(genes - 2 * len(effects))])
    design = np.column_stack([np.ones(10), np.repeat([0, 1], 5)])
    size_factors = np.array([0.7, 1.4, 1.0, 0.9, 1.2, 1.1, 0.8, 1.3, 1.0, 0.75])
    base = rng.lognormal(5.5, 0.9, genes)
    dispersion = (0.03 + 2 / base) * rng.lognormal(0, 0.4, genes)
    mean = base[:, None] * 2 ** (lfc[:, None] * design[:, 1]) * size_factors
    counts = rng.negative_binomial(1 / dispersion[:, None], 1 / (1 + mean * dispersion[:, None]))
    return counts, size_factors, design, dispersion, lfc


def test_estimates_recover_the_truth(simulated):
    counts, size_factors, design, dispersion, lfc = simulated
    estimated = deseq.estimate_size_factors(counts)
    assert estimated / estimated[0] == pytest.approx(size_factors / size_factors[0], rel=0.08)
    dispersions = deseq.estimate_dispersions(counts, estimated, design)
    assert np.median(dispersions.final / dispersion) == pytest.approx(1, abs=0.2)
    assert np.std(np.log(dispersions.final / dispersion)) < np.std(np.log(dispersions.gene_est / dispersion))
    result = deseq.nbinom_wald_test(counts, estimated, dispersions.final, design).coefficient(1)
    z = (result.lfc - lfc) / result.se
    assert np.mean(z) == pytest.approx(0, abs=0.15)
    # with five replicates DESeq2 is slightly too confident
    assert 0.95 < np.std(z) < 1.2
    assert 0.03 < np.mean(result.pvalue[lfc == 0] < 0.05) < 0.1


def test_threads_do_not_change_results(joint):
    def everything(threads):
        d = deseq.estimate_dispersions(joint.counts, joint.size_factors, joint.design, threads=threads)
        fit = joint.wald(threads=threads)
        contrast = fit.contrast([0, 1, -1, 0, 0, 0])
        return [*vars(d).values(), fit.beta, fit.beta_se, fit.iterations, *vars(contrast).values()]

    alone = everything(1)
    for threads in (2, 7):
        for a, b in zip(alone, everything(threads), strict=True):
            np.testing.assert_array_equal(a, b)


@pytest.mark.parametrize("case", ["joint", "cell"])
def test_genes_without_counts_are_nan_and_do_not_matter(case):
    case = Reference(GOLDEN / case)
    some = case.counts[case.expressed]
    padded = np.insert(some, [0, 9, 9, len(some)], 0, axis=0)
    empty = ~padded.any(axis=1)

    d = deseq.estimate_dispersions(some, case.size_factors, case.design)
    with_empty = deseq.estimate_dispersions(padded, case.size_factors, case.design)
    assert with_empty.prior_var == d.prior_var
    for name in ("gene_est", "fit", "map", "final"):
        np.testing.assert_array_equal(getattr(with_empty, name)[~empty], getattr(d, name))
        assert np.isnan(getattr(with_empty, name)[empty]).all()
    assert (with_empty.base_mean[empty] == 0).all() and not with_empty.outlier[empty].any()

    fit = deseq.nbinom_wald_test(padded, case.size_factors, with_empty.final, case.design)
    result = fit.coefficient(0)
    for values in (result.lfc, result.se, result.stat, result.pvalue, fit.beta[:, 0], fit.beta_se[:, 0]):
        assert (np.isnan(values) == empty).all()
    assert not fit.converged[empty].any() and (fit.iterations[empty] == 0).all()


def test_groups_without_counts_do_not_differ(joint):
    fit = joint.wald()
    compared = np.isin(joint.samples["condition"], ["A549", "DNA"])
    silent = joint.expressed & ~joint.counts[:, compared].any(axis=1)
    assert silent.any()
    plain, aware = fit.coefficient(1), fit.coefficient(1, compared)
    for values, neutral in ((aware.lfc, 0), (aware.stat, 0), (aware.pvalue, 1)):
        assert (values[silent] == neutral).all()
    np.testing.assert_array_equal(aware.se, plain.se)
    np.testing.assert_array_equal(aware.lfc[~silent], plain.lfc[~silent])
    np.testing.assert_array_equal(aware.pvalue[~silent], plain.pvalue[~silent])


def test_contrasts_are_linear(joint):
    fit = joint.wald()
    alone, other = fit.coefficient(1), fit.coefficient(2)
    difference = fit.contrast([0, 1, -1, 0, 0, 0])
    tested = joint.expressed & ~fit.optimised & (difference.pvalue < 1)
    assert difference.lfc[tested] == pytest.approx(alone.lfc[tested] - other.lfc[tested], abs=1e-12)

    single = fit.contrast([0, 1, 0, 0, 0, 0])
    assert single.lfc[tested] == pytest.approx(alone.lfc[tested], rel=1e-12)
    assert single.se[tested] == pytest.approx(alone.se[tested], rel=1e-5)
    double = fit.contrast([0, -2, 2, 0, 0, 0])
    assert double.lfc[tested] == pytest.approx(-2 * difference.lfc[tested], rel=1e-12)
    assert double.pvalue[tested] == pytest.approx(difference.pvalue[tested], rel=1e-9)


def test_integers_and_any_memory_layout_are_accepted(joint):
    expected = deseq.estimate_size_factors(joint.counts)
    assert joint.counts.dtype == float
    for counts in (joint.counts.astype(np.int64), np.asfortranarray(joint.counts), joint.counts[::-1][::-1]):
        np.testing.assert_array_equal(deseq.estimate_size_factors(counts), expected)
    reversed_columns = deseq.estimate_size_factors(joint.counts[:, ::-1])
    assert reversed_columns[::-1] == pytest.approx(expected, rel=1e-12)


def test_p_adjust_ignores_missing_values():
    p = np.array([0.04, np.nan, 0.01, 0.03])
    assert deseq.p_adjust(p) == pytest.approx([0.04, np.nan, 0.03, 0.04], nan_ok=True)
    assert deseq.p_adjust(p, "bonferroni") == pytest.approx([0.12, np.nan, 0.03, 0.09], nan_ok=True)
    assert deseq.p_adjust([]).size == 0


# ---- errors


def change(array, at, value):
    changed = np.array(array, dtype=float)
    changed[at] = value
    return changed


@pytest.mark.parametrize(
    "changes, message",
    [
        (lambda c, s, x: (change(c, (3, 2), -1), s, x), "counts: row 3, column 2 is -1, not a count"),
        (lambda c, s, x: (change(c, (3, 2), 0.5), s, x), "counts: row 3, column 2 is 0.5, not a count"),
        (lambda c, s, x: (change(c, (3, 2), np.nan), s, x), "counts: row 3, column 2 is NaN, not a count"),
        (lambda c, s, x: (c[:0], s, x), "counts: the matrix is empty"),
        (lambda c, s, x: (c[0], s, x), "expected a matrix, got an array with 1 dimension"),
        (lambda c, s, x: (0 * c, s, x), "counts: every row is zero"),
        (lambda c, s, x: (0 * c + 100, 0 * s + 1, x), "no more than Poisson noise"),
        (lambda c, s, x: (c, s[1:], x), "size factors: 9 values for 10 samples"),
        (lambda c, s, x: (c, change(s, 4, 0), x), "size factors: value 0 of sample 4 is not positive"),
        (lambda c, s, x: (c, s, x[1:]), "design: 9 rows for 10 samples"),
        (lambda c, s, x: (c, s, np.column_stack([x, x[:, 1]])), "column 2 is a linear combination"),
        (
            lambda c, s, x: (c, s, change(x, (5, 1), np.inf)),
            "design: entry for sample 5, column 1 is not finite",
        ),
        (lambda c, s, x: (c, s, np.eye(10)), "leave no replicates"),
    ],
)
def test_dispersions_reject(simulated, changes, message):
    with pytest.raises(ValueError, match=message):
        deseq.estimate_dispersions(*changes(*simulated[:3]))


def test_other_errors_name_the_problem(simulated):
    counts, size_factors, design, dispersion, _ = simulated
    with pytest.raises(ValueError, match="fit_type must be local or mean, not .parametric."):
        deseq.estimate_dispersions(counts, size_factors, design, fit_type="parametric")
    with pytest.raises(ValueError, match="every gene has a zero count in some sample"):
        deseq.estimate_size_factors(np.eye(3))
    with pytest.raises(ValueError, match="dispersions: 899 values for 900 rows"):
        deseq.nbinom_wald_test(counts, size_factors, dispersion[1:], design)
    for value, shown in ((np.nan, "NaN"), (0, "0"), (-1, "-1")):
        with pytest.raises(ValueError, match=f"dispersions: row 4 has counts but dispersion {shown}"):
            deseq.nbinom_wald_test(counts, size_factors, change(dispersion, 4, value), design)

    fit = deseq.nbinom_wald_test(counts, size_factors, dispersion, design)
    with pytest.raises(ValueError, match="coefficient 2 does not exist; the design has 2 columns"):
        fit.coefficient(2)
    with pytest.raises(ValueError, match="samples: 3 values for 10 samples"):
        fit.coefficient(1, [True, False, True])
    with pytest.raises(ValueError, match="contrast: 3 weights for 2 coefficients"):
        fit.contrast([0, 1, -1])
    with pytest.raises(ValueError, match="contrast: every weight is zero"):
        fit.contrast([0, 0])

    with pytest.raises(ValueError, match='unknown method "holm"'):
        deseq.p_adjust([0.1], "holm")
    with pytest.raises(ValueError, match="at least 2 finite values, got 1"):
        deseq.density_mode([1.0, np.nan])
    with pytest.raises(ValueError, match="differ"):
        deseq.paired_t_test(np.ones((2, 3)), np.ones((2, 4)))
