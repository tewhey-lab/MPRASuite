"""The default model on the golden library: where it must agree with the legacy model and where not."""

import json
import re
from pathlib import Path

import numpy as np
import pandas as pd
import pytest
from click.testing import CliRunner
from scipy.stats import ttest_rel

from mprasuite import deseq
from mprasuite.model.activity import density_summit, fit_activity, measured, normalize
from mprasuite.model.cli import model
from mprasuite.model.inputs import Samples, read_condition
from mprasuite.model.legacy_glm import legacy_glm_table
from mprasuite.model.pipeline import load_library
from mprasuite.model.skew import glm_table, pair_alleles

INPUT = Path(__file__).parent / "input"
OFFSETS = "K562=1.05,HepG2=0.9"
MODEL_COLUMNS = ["DNA_mean", "ctrl_mean", "exp_mean", "log2FoldChange", "lfcSE", "stat", "pvalue", "padj"]
GLM_COLUMNS = ["Log2Skew", "Skew_SE", "skewStat", "Skew_logP", "Skew_logFDR"]


@pytest.fixture(scope="module")
def attributes(tmp_path_factory):
    """The golden attributes without the variant whose alleles disagree on the position."""
    path = tmp_path_factory.mktemp("input") / "attributes"
    path.write_text((INPUT / "several.attributes").read_text().replace("\t778\t", "\t777\t"))
    return path


def run(outdir, attributes, *arguments, condition=INPUT / "condition.txt", ok=True):
    result = CliRunner().invoke(model, [
        "--counts", str(INPUT / "library.count.gz"), "--attributes", str(attributes), "--condition", str(condition),
        "--id", "LIB", "--outdir", str(outdir), "--date", "20000101", *arguments])  # fmt: skip
    assert (result.exit_code == 0) == ok, result.output
    return result.output


def read(outdir, name):
    table = pd.read_csv(outdir / "results" / f"LIB_{name}_20000101.out", sep="\t", index_col="ID")
    assert table.index.is_unique
    return table


@pytest.fixture(scope="module")
def default(tmp_path_factory, attributes):
    outdir = tmp_path_factory.mktemp("v2")
    run(outdir, attributes)
    return outdir


@pytest.fixture(scope="module")
def same_offsets(tmp_path_factory, attributes):
    """The default and the old code with its errors, with the same normalisation and the same variants: the old code did not
    test those on alternative haplotypes, and every variant has a part in the dispersions of all."""
    tested_by_both = tmp_path_factory.mktemp("same") / "attributes"
    lines = attributes.read_text().splitlines(keepends=True)
    tested_by_both.write_text("".join(line for line in lines if ":Alt_" not in line.split("\t")[0]))
    runs = {}
    for preset in ("v2", "mprasuite-1.0"):
        runs[preset] = tmp_path_factory.mktemp(preset)
        run(runs[preset], tested_by_both, "--preset", preset, "--normalization-offsets", OFFSETS, "--no-plots",
            *(["--reproduce-errors"] if preset != "v2" else ["--unpaired"]))  # fmt: skip
    return runs["v2"], runs["mprasuite-1.0"]


@pytest.fixture(scope="module")
def by_oligo(tmp_path_factory, attributes, default):
    """From the sums over the barcodes of each oligo."""
    outdir = tmp_path_factory.mktemp("by_oligo")
    result = CliRunner().invoke(model, [
        "--counts", str(default / "results/LIB_20000101_counts.out"), "--attributes", str(attributes), "--condition", str(INPUT / "condition.txt"),
        "--id", "LIB", "--outdir", str(outdir), "--date", "20000101", "--no-plots"])  # fmt: skip
    assert result.exit_code == 0, result.output
    return outdir


def test_files(default):
    cells = ("HepG2", "K562")
    assert sorted(p.name for p in (default / "results").iterdir()) == sorted(
        ["LIB_20000101_counts.out"]
        + [f"LIB_20000101_{c}_normalized_counts.out" for c in cells]
        + [f"LIB_{c}_20000101.{e}" for c in cells for e in ("bed", "out")]
        + [f"LIB_{c}_emVAR_{t}_20000101.out" for c in cells for t in ("glm_paired", "ttest")]
    )
    plots = sorted((default / "plots").iterdir())
    assert [p.name for p in plots] == sorted(
        ["LIB_20000101_normalization.png", "LIB_20000101_replicates.png"]
        + [f"LIB_20000101_{kind}_{c}.png" for c in cells for kind in ("activity", "skew")]
    )
    assert all(p.read_bytes().startswith(b"\x89PNG") for p in plots)
    assert (default / "LIB.model.json").exists()


@pytest.fixture(scope="module")
def library(attributes):
    samples = read_condition(INPUT / "condition.txt")
    return load_library(samples, [INPUT / "library.count.gz"], attributes, "negCtrl", "expCtrl", "LIB", legacy=False, errors=False)


def test_summit_is_that_of_converged_and_measured_oligos(library):
    counts, everything = library.counts.matrix, library.rows_with(True)
    norm = normalize(counts, library.samples, everything, everything, warn=pytest.fail)
    # one fit for each kind of sample is easier than one for all, in which two do not converge
    assert not norm.unstable.any() and normalize(counts, library.samples, everything, everything, legacy=True, warn=pytest.fail).unstable.sum() == 2
    for cell in ("K562", "HepG2"):
        with_reads = measured(counts, library.samples, cell)
        assert norm.offsets[cell] == 2 ** density_summit(norm.log2fc[cell][with_reads & ~norm.unstable])


@pytest.mark.parametrize("legacy", [False, True])
def test_outliers_of_every_cell_type_are_removed(library, legacy):
    """Method "ro" must not depend on the names of the cell types, which decide their order. It used to."""
    everything = library.rows_with(True)
    factors = []
    for names in ({"K562": "K562", "HepG2": "HepG2"}, {"K562": "A562", "HepG2": "HepG2"}):
        cells = np.array([names.get(cell, cell) for cell in library.samples.cells], dtype=object)
        samples = Samples(library.samples.names, cells, sorted(names.values()))
        factors.append(normalize(library.counts.matrix, samples, everything, everything, method="ro", legacy=legacy, errors=legacy,
                                 warn=pytest.fail))  # fmt: skip
    assert np.allclose(factors[0].size_factors, factors[1].size_factors, rtol=1e-9) != legacy


def test_summit_is_at_zero_after_normalisation(default):
    for cell in ("K562", "HepG2"):
        table = read(default, cell)
        unstable = json.loads((default / "LIB.model.json").read_text())["unstable_oligos"]["normalization"]
        assert abs(density_summit(table["log2FoldChange"].drop(unstable, errors="ignore").dropna().to_numpy())) < 0.002


def test_controls_that_are_not_at_zero_are_reported(tmp_path, attributes):
    """As in a saturation mutagenesis library, where most oligos are active and the summit is not at no activity."""
    for method, hint in (("ss", "; if most oligos of the library are active, use method 'ssn'"), ("ssn", "")):
        run(tmp_path, attributes, "--method", method, "--normalization-offsets", "K562=0.5,HepG2=0.95", "--no-ttest",
            "--no-glm", "--no-plots")  # fmt: skip
        warnings = json.loads((tmp_path / "LIB.model.json").read_text())["warnings"]
        message = r"K562: the negative controls are not at zero, their median log2 fold change is \+0\.\d\d"
        assert "without attributes" in warnings[0]
        # a third warning may follow it: controls that are not at zero are also more often called active
        assert any(re.fullmatch(message + hint, text) for text in warnings[1:])


def test_activities_are_those_of_the_legacy_model(same_offsets):
    """The same counts and fold changes. Errors differ, because plasmid and RNA have a dispersion each."""
    v2, legacy = same_offsets
    for cell in ("K562", "HepG2"):
        a, b = read(v2, cell)[MODEL_COLUMNS], read(legacy, cell)[MODEL_COLUMNS]
        with_reads = (b["ctrl_mean"] > 0) & (b["exp_mean"] > 0)
        assert (a["log2FoldChange"].notna() == with_reads).all()
        a, b = a[with_reads], b[with_reads]
        pd.testing.assert_frame_equal(a.iloc[:, :3], b.iloc[:, :3], check_exact=True)
        difference = (a["log2FoldChange"] - b["log2FoldChange"]).abs()
        assert difference.median() < 0.01 and difference.quantile(0.95) < 0.05  # replicates of unequal depth have other weights
        assert not np.allclose(a["lfcSE"], b["lfcSE"], rtol=0.01) and 0.7 < (a["lfcSE"] / b["lfcSE"]).median() < 1.1


def test_variants_on_alternative_haplotypes_are_tested(default):
    """Four oligos of one variant, on two haplotypes that are both called "alt"."""
    table = read(default, "K562_emVAR_glm_paired")
    assert table.index[table.index.str.contains(":Alt_")].tolist() == ["9:5000:A:C:R:wC:Alt_1", "9:5000:A:C:R:wC:Alt_2"]


def test_two_names_of_one_pair_are_one_test(tmp_path, attributes, by_oligo):
    """On a haplotype that is the reference in truth, a variant has the same two oligos under other names."""
    named = [line.split("\t") for line in attributes.read_text().splitlines()]
    header, rows = named[0], [r for r in named[1:] if r[0].startswith("1:57061785:A:G:")]
    assert len(rows) == 2
    twins = [[row[0] + ":Alt_9-R", *row[1:]] for row in rows]
    for twin in twins:
        twin[[name.lower() for name in header].index("haplotype")] = "alt"
    table, counts = tmp_path / "attributes", tmp_path / "counts"
    table.write_text("\n".join("\t".join(r) for r in [*named, *twins]) + "\n")
    text = (by_oligo / "results/LIB_20000101_counts.out").read_text()
    for row in rows:
        text = text.replace(f"\n{row[0]}\t", f"\n({row[0]};{row[0]}:Alt_9-R)\t")
    counts.write_text(text)
    result = CliRunner().invoke(model, ["--counts", str(counts), "--attributes", str(table), "--condition",
                                        str(INPUT / "condition.txt"), "--id", "LIB", "--outdir", str(tmp_path),
                                        "--date", "20000101", "--no-plots"])  # fmt: skip
    assert result.exit_code == 0, result.output
    for test in ("ttest", "glm_paired"):
        once, twice = (read(folder, f"K562_emVAR_{test}") for folder in (by_oligo, tmp_path))
        name = "1:57061785:A:G:R:wC"
        added = twice.index.difference(once.index).tolist()
        assert added == [f"{name}:Alt_9-R"]
        numbers = once.select_dtypes("number").columns.drop("pos", errors="ignore")
        pd.testing.assert_series_equal(twice.loc[added[0], numbers], twice.loc[name, numbers], check_names=False)
        pd.testing.assert_frame_equal(twice.loc[once.index, numbers], once[numbers], rtol=1e-6)


def test_attribute_text_is_kept(default, attributes):
    given = pd.read_csv(attributes, sep="\t", dtype=str, keep_default_na=False).drop_duplicates("ID").set_index("ID")
    table = pd.read_csv(default / "results/LIB_K562_20000101.out", sep="\t", dtype=str, keep_default_na=False)
    table = table.set_index("ID").loc[given.index]
    assert table["1kg_af"].tolist() == given["1kg_af"].tolist()  # R turns 0.50 into 0.5 and blanks into NA
    assert "md-tag" in table  # R turns the name into md.tag


def test_t_test_is_joined_by_key(same_offsets):
    """Every p-value recomputed from the normalised counts of the two oligos of its own row."""
    legacy_wrong = {"snpa1:R:wR", "snpA1:R:wC"}  # names that differ only in case swapped their p-values
    for outdir, wrong in zip(same_offsets, (set(), legacy_wrong)):
        counts = pd.read_csv(outdir / "results/LIB_20000101_K562_normalized_counts.out", sep="\t", index_col=0)
        row_of = {oligo: name for name in counts.index for oligo in name.strip("()").split(";")}
        table = read(outdir, "K562_emVAR_ttest")
        tested, differs = 0, set()
        for ref, reported in table["Skew_logP"].items():
            pair = [row_of.get(ref), row_of.get(ref.replace(":R:", ":A:"))]
            if None in pair:
                continue
            plasmid = counts.loc[pair, ["plasmid_r1", "plasmid_r2", "plasmid_r3"]].mean(axis=1)
            rna = counts.loc[pair, ["k562_r1", "k562_r2", "k562_r3"]]
            if plasmid.min() < 10 or rna.mean(axis=1).min() < 10:
                continue
            ratio = np.log2(rna.replace(0, 1).div(plasmid, axis=0)).to_numpy()
            p = ttest_rel(ratio[0], ratio[1]).pvalue
            tested += 1
            if abs(10**-reported - p) > 1e-9 * p:
                differs.add(ref)
        assert tested > 80
        assert differs == wrong


def test_one_bonferroni_factor(same_offsets):
    v2, legacy = same_offsets
    column = "A_logPadj_BF"
    for outdir, same in ((v2, True), (legacy, False)):
        ttest, glm = read(outdir, "K562_emVAR_ttest"), read(outdir, "K562_emVAR_glm")
        assert np.allclose(ttest.loc[glm.index, column], glm[column], rtol=1e-12, equal_nan=True) == same
    table, activity = read(v2, "K562_emVAR_glm"), read(v2, "K562")
    pairs = len(read(v2, "K562_emVAR_ttest"))
    expected = np.maximum(-np.log10(activity.loc[table.index, "pvalue"] * pairs), 0)
    assert np.allclose(table[column], expected, rtol=1e-9, equal_nan=True)


def test_correction_and_cutoff_apply_to_the_glm(tmp_path, attributes):
    run(tmp_path, attributes, "--correction", "BF", "--cutoff", "0.05", "--activity-fold", "0", "--no-plots", "--no-ttest")
    table = read(tmp_path, "K562_emVAR_glm_paired")
    active = (table[["A_logPadj_BF", "B_logPadj_BF"]] >= -np.log10(0.05)).any(axis=1)
    assert (table["Skew_logFDR_act"].notna() == (active & table["Skew_logP"].notna())).all()
    assert active.sum() < (table[["A_logPadj_BH", "B_logPadj_BH"]] >= -np.log10(0.05)).any(axis=1).sum()
    assert not list((tmp_path / "results").glob("*ttest*"))


def test_the_fold_floor_applies_to_the_glm(tmp_path, attributes):
    """Both conditions on the same allele, and fewer pairs enter the FDR among the active ones than without the floor."""
    run(tmp_path, attributes, "--activity-fold", "1", "--no-plots", "--no-ttest")
    table = read(tmp_path, "K562_emVAR_glm_paired")
    cutoff = -np.log10(0.01)
    expected = ((table[["A_logPadj_BH", "B_logPadj_BH"]].to_numpy() >= cutoff)
                & (np.abs(table[["A_log2FC", "B_log2FC"]].to_numpy()) >= 1)).any(axis=1)  # repression counts too  # fmt: skip
    assert (table["Skew_logFDR_act"].notna() == (expected & table["Skew_logP"].notna())).all()
    without = (table[["A_logPadj_BH", "B_logPadj_BH"]] >= cutoff).any(axis=1)
    assert 0 < expected.sum() < without.sum()


def k562_skew(library, counts, *, paired=False, legacy=None, errors=False, cutoff=0.01):
    """GLM table for changed counts of the golden library: the default, or the `legacy` one of the given design, with or
    without its errors. Without variants that the old code did not test."""
    samples = library.samples
    pairs = pair_alleles(library.attributes, library.attribute_rows, errors=True)
    size_factors = deseq.estimate_size_factors(counts)
    activity, _ = fit_activity(counts, counts / size_factors, samples, size_factors, "K562", legacy=bool(legacy), errors=errors,
                               warn=pytest.fail)  # fmt: skip
    if callable(cutoff):
        cutoff = cutoff(pairs, activity)
    if legacy:
        table, _ = legacy_glm_table(pairs, activity, counts, size_factors, samples.columns("DNA"), samples.columns("K562"),
                                    design=legacy, correction="BH", cutoff=cutoff, detected_oligos=0, errors=errors,
                                    warn=pytest.fail)  # fmt: skip
    else:
        table, _ = glm_table(pairs, activity, counts, size_factors, samples, "K562", paired=paired, correction="BH",
                             cutoff=cutoff, warn=pytest.fail)  # fmt: skip
    return table.set_index("ID")


@pytest.mark.parametrize("legacy", [None, "nested"])
def test_adjusted_p_value_equal_to_the_cutoff(library, legacy):
    """An allele at the cutoff is active, as in the activity table. The legacy GLM table left it out."""
    for place in (10, 20, 30):

        def cutoff(pairs, activity, place=place):
            padj = activity["padj"].to_numpy()
            best = np.where(pairs.complete, np.fmin(padj[pairs.ref], padj[pairs.alt]), np.nan)
            chosen = np.argsort(best)[place]
            cutoff.variant = pairs.table["ID"][chosen]
            return best[chosen]

        table = k562_skew(library, library.counts.matrix, legacy=legacy, cutoff=cutoff)
        assert np.isnan(table["Skew_logFDR_act"][cutoff.variant]) == bool(legacy)


def test_skew_is_a_ratio_of_means(library):
    """With replicates of equal depth, the fits have a closed form: means of counts, and errors that add up."""
    samples, counts = library.samples, library.counts.matrix
    counts = np.rint(counts / deseq.estimate_size_factors(counts)).astype(np.int64)
    pairs = pair_alleles(library.attributes, library.attribute_rows, errors=False)
    activity, _ = fit_activity(counts, counts, samples, np.ones(len(samples.names)), "K562", legacy=False,
                               warn=pytest.fail)  # fmt: skip
    table, optimised = glm_table(pairs, activity, counts, np.ones(len(samples.names)), samples, "K562", paired=False,
                                 correction="BH", cutoff=0.01, warn=pytest.fail)  # fmt: skip
    row = {name: k for k, ids in enumerate(library.row_ids) for name in ids}
    converged = ~optimised[table["Log2Skew"].notna()]
    tested = table[table["Log2Skew"].notna()]
    ref = counts[[row[i] for i in tested["ID"]]]
    alt = counts[[row[i.replace(":R:", ":A:")] for i in tested["ID"]]]
    parts = {}
    for cell in ("DNA", "K562"):
        columns = samples.columns(cell)
        n, both = len(columns), np.stack([ref[:, columns], alt[:, columns]], axis=2).reshape(len(ref), -1)
        design = np.column_stack([np.ones(2 * n), np.tile([0, 1], n)])
        dispersion = deseq.estimate_dispersions(both, np.ones(2 * n), design).final
        means = np.stack([both[:, 0::2].mean(axis=1), both[:, 1::2].mean(axis=1)])
        parts[cell] = np.log2(means[1] / means[0]), ((1 / means + dispersion) / n).sum(axis=0) / np.log(2) ** 2
    assert len(tested) > 80
    skew, error = parts["K562"][0] - parts["DNA"][0], np.sqrt(parts["K562"][1] + parts["DNA"][1])
    assert np.allclose(tested["Log2Skew"][converged], skew[converged], atol=0.01)
    assert np.allclose(tested["Skew_SE"][converged], error[converged], rtol=0.01)


@pytest.mark.parametrize("paired", [False, True])
def test_skew_is_the_difference_of_the_activities(library, paired):
    """Also for an allele without reads in some replicates, where a paired model puts it anywhere."""
    counts = library.counts.matrix.copy()
    pairs = pair_alleles(library.attributes, library.attribute_rows, errors=True)
    silent = np.flatnonzero(pairs.complete)[0]
    counts[pairs.alt[silent], library.samples.columns("K562")] = [0, 0, 400]
    table = k562_skew(library, counts, paired=paired)
    np.testing.assert_allclose(table["Log2Skew"], table["B_log2FC"] - table["A_log2FC"], rtol=1e-12)


def test_sequencing_depth_does_not_matter(library):
    """An error of MPRAmodel 1.0.3.0: it took a replicate that was sequenced four times deeper for a very variable one."""
    deeper = library.counts.matrix.copy()
    deeper[:, library.samples.columns("K562")[0]] *= 4
    for options in ({"paired": False}, {"paired": True}, {"legacy": "nested"}, {"legacy": "nested", "errors": True}):
        before, after = (k562_skew(library, c, **options)["Skew_SE"].median() for c in (library.counts.matrix, deeper))
        assert (after < 1.1 * before) == ("errors" not in options)


@pytest.mark.parametrize("options", [{"paired": False}, {"paired": True}, {"legacy": "interaction"},
                                     {"legacy": "interaction", "errors": True}])  # fmt: skip
def test_skew_shared_by_most_variants_is_kept(library, options):
    """As in a library of motif knock-outs. An error of the old version: it normalised the two alleles of a sample separately,
    which subtracts the median skew. True effects shrink, and unaffected variants get the opposite one."""
    pairs = pair_alleles(library.attributes, library.attribute_rows, errors=True)
    changed = np.arange(len(pairs.table)) % 4 > 0
    counts = library.counts.matrix.copy()
    for column in library.samples.columns("K562"):
        counts[pairs.alt[changed & (pairs.alt >= 0)], column] *= 8
    changed = pd.Series(changed, index=pairs.table["ID"])
    # median difference to the skew before the change
    before, after = (k562_skew(library, c, **options)["Log2Skew"] for c in (library.counts.matrix, counts))
    difference = (after - before).dropna()
    unaffected, affected = difference.groupby(changed.loc[difference.index]).median()
    assert np.isclose(affected - unaffected, 3, atol=0.05)
    assert (unaffected < -2) if "errors" in options else (abs(unaffected) < 0.05)


def simulated_design(variants, replicates):
    """Samples and allele pairs of a library in which the oligos are v0:R, v0:A, v1:R, ..."""
    cells = np.repeat(list(replicates), list(replicates.values())).astype(object)
    table = pd.DataFrame({"ID": [f"v{i}:{a}" for i in range(variants) for a in "RA"], "allele": ["ref", "alt"] * variants,
                          "SNP": np.arange(variants).repeat(2).astype(str)})  # fmt: skip
    table = table.assign(chr="1", pos=1, ref_allele="A", alt_allele="G", window="c", strand="fwd", haplotype="ref")
    pairs = pair_alleles(table, np.arange(2 * variants), errors=False)
    return Samples([f"s{i}" for i in range(len(cells))], cells, [c for c in replicates if c != "DNA"]), pairs


def test_paired_removes_the_noise_that_both_alleles_share():
    """No variant has a skew, but the RNA of both alleles goes up and down together from replicate to replicate."""
    rng = np.random.default_rng(5)
    variants, errors = 400, {}
    samples, pairs = simulated_design(variants, {"DNA": 4, "K562": 4})
    together = np.exp(rng.normal(0, 0.5, (variants, 4))).repeat(2, axis=0)
    mean, dispersion = 500 * np.hstack([np.ones((2 * variants, 4)), together]), 0.01
    counts = rng.negative_binomial(1 / dispersion, 1 / (1 + mean * dispersion))
    activity, _ = fit_activity(counts, counts, samples, np.ones(8), "K562", legacy=False, warn=pytest.fail)
    for paired in (False, True):
        skew, _ = glm_table(pairs, activity, counts, np.ones(8), samples, "K562", paired=paired, correction="BH", cutoff=0.01,
                            warn=pytest.fail)  # fmt: skip
        errors[paired] = skew["Skew_SE"].median() / skew["Log2Skew"].std()
    assert errors[True] == pytest.approx(1, abs=0.15) and errors[False] > 2.5


@pytest.mark.parametrize("paired", [False, True])
def test_false_positives_with_unequal_replicates(paired):
    """RNA varies more than plasmid. The old model gave both one dispersion, which was too small for the RNA if there
    were more plasmid than RNA replicates, and called one in six variants without effect at p < 0.05."""
    rng = np.random.default_rng(3)
    variants = 1500
    samples, pairs = simulated_design(variants, {"DNA": 6, "K562": 3})
    cells = samples.cells
    dispersion = np.where(cells == "DNA", 0.005, 0.06)
    mean = 400 * rng.lognormal(0, 0.5, variants).repeat(2)
    counts = rng.negative_binomial(1 / dispersion, 1 / (1 + mean[:, None] * dispersion))
    activity, _ = fit_activity(counts, counts, samples, np.ones(9), "K562", legacy=False, warn=pytest.fail)
    skew, _ = glm_table(pairs, activity, counts, np.ones(9), samples, "K562", paired=paired, correction="BH", cutoff=0.01,
                        warn=pytest.fail)  # fmt: skip
    assert 0.03 < (10 ** -skew["Skew_logP"] < 0.05).mean() < 0.11
    if not paired:
        old, _ = legacy_glm_table(pairs, activity, counts, np.ones(9), samples.columns("DNA"), samples.columns("K562"),
                                  design="interaction", correction="BH", cutoff=0.01, detected_oligos=0, warn=pytest.fail)  # fmt: skip
        assert (10 ** -old["Skew_logP"] < 0.05).mean() > 0.15


@pytest.mark.parametrize(("per_allele", "dominating", "of_reference"), [(40, 1, 40), (8, 1, 8), (15, 20, 15), (40, 1, 2)])
def test_sets_of_barcodes_that_differ(tmp_path, per_allele, dominating, of_reference):
    """Barcodes affect the counts, and all replicates have the same ones. Half of the barcodes of an oligo play one allele, the
    other half the other. The p-values come from the replicates, which call many of these variants. The hold-out does not: neither if there
    are few barcodes, nor if one of them has `dominating` times the reads of the others, nor if one allele has two only."""
    rng = np.random.default_rng(8)
    variants, samples = 400, [f"{c}_r{i}" for c in ("plasmid", "k562") for i in (1, 2, 3)]
    oligos = [f"v{i}:{a}" for i in range(variants) for a in "RA"]
    oligo = np.repeat(np.arange(len(oligos)), per_allele)
    strength = rng.lognormal(0, 0.5, (len(oligo), 1))  # how strongly a barcode is expressed
    abundance = rng.lognormal(0, 0.5, (len(oligo), 1))
    abundance[::per_allele] *= dominating
    mean = 30 * abundance * np.hstack([np.ones((len(oligo), 3)), strength.repeat(3, axis=1)])
    noise = rng.gamma(1500, 1 / 1500, (len(oligos), 6))[oligo]
    table = pd.DataFrame(rng.poisson(mean * noise), columns=samples)
    table.insert(0, "Oligo", [oligos[i] for i in oligo])
    table.insert(0, "Barcode", [f"b{i}" for i in range(len(table))])
    table = table[(oligo % 2 == 1) | (np.arange(len(table)) % per_allele < of_reference)]
    table.to_csv(tmp_path / "counts.tsv", sep="\t", index=False)
    table.drop(columns="Barcode").groupby("Oligo").sum().to_csv(tmp_path / "by_oligo.tsv", sep="\t")
    (tmp_path / "condition.txt").write_text("".join(f"{s}\t{'DNA' if s[0] == 'p' else 'K562'}\n" for s in samples))
    pd.DataFrame({"ID": oligos, "SNP": [o[:-2] for o in oligos], "chr": 1, "pos": 1, "ref_allele": "A", "alt_allele": "G",
                  "allele": ["ref", "alt"] * variants, "window": "c", "strand": "fwd", "project": "negCtrl",
                  "haplotype": "ref"}).to_csv(tmp_path / "attributes.tsv", sep="\t", index=False)  # fmt: skip

    def results(counts):
        # no floor on the fold change: this test is about what the hold-out sees that the replicates do not, and these
        # simulated oligos have activities around half a doubling, so the floor would decide which pairs are counted
        result = CliRunner().invoke(model, [
            "--counts", str(tmp_path / counts), "--attributes", str(tmp_path / "attributes.tsv"), "--condition",
            str(tmp_path / "condition.txt"), "--id", "LIB", "--outdir", str(tmp_path / "out"), "--date", "20000101",
            "--activity-fold", "0", "--no-plots"])  # fmt: skip
        assert result.exit_code == 0, result.output
        summary = json.loads((tmp_path / "out/LIB.model.json").read_text())
        assert any("not given by barcode" in w for w in summary["warnings"]) == (counts == "by_oligo.tsv")
        return read(tmp_path / "out", "K562"), read(tmp_path / "out", "K562_emVAR_glm_paired"), summary["cell_types"]["K562"]

    activity, skew, summary = results("counts.tsv")
    for p, held_out in ((activity["pvalue"], activity["pvalue_holdout"]), (10 ** -skew["Skew_logP"], 10 ** -skew["Skew_logP_holdout"])):
        assert (p < 0.05).mean() > 0.3
        assert (held_out < 0.05).mean() < 0.08 and (held_out < 0.001).mean() < 0.008
    # supported by the barcodes is what has the same FDR by the hold-out p-values, among all that are tested
    held_out = -np.log10(deseq.p_adjust(10 ** -skew["Skew_logP_holdout"].to_numpy(), method="BH"))
    assert np.allclose(skew["Skew_logFDR_holdout"], held_out) and np.allclose(activity["padj_holdout"], deseq.p_adjust(activity["pvalue_holdout"].to_numpy(), method="BH"))
    called = skew["Skew_logFDR_act"] >= 1
    supported = called & (held_out >= 1)
    assert (summary["glm"]["skewed_at_fdr"]["0.1"], summary["glm"]["supported_by_barcodes"]["0.1"]) == (called.sum(), supported.sum())
    assert called.sum() > 50 and supported.sum() <= 1
    active = activity["padj"] <= 0.01
    assert (summary["oligos_active"], summary["active_supported_by_barcodes"]) == (active.sum(), (active & (activity["padj_holdout"] <= 0.01)).sum())
    assert active.sum() > 100 and summary["active_supported_by_barcodes"] <= 2

    # the test is the same without barcodes, only nothing is known about their part in it
    sums, skew_of_sums, summary = results("by_oligo.tsv")
    for whole, other, columns in ((activity, sums, MODEL_COLUMNS), (skew, skew_of_sums, GLM_COLUMNS)):
        pd.testing.assert_frame_equal(whole[columns], other[columns])
        assert other.filter(like="_holdout").shape[1] == 4 and other.filter(like="_holdout").isna().all(axis=None)
    assert "supported_by_barcodes" not in summary["glm"] and "active_supported_by_barcodes" not in summary


def test_skew_that_hangs_on_one_barcode(tmp_path):
    """Both alleles have 50 barcodes. In the first variant, one of them has as much RNA as all others together, and in the second all are a little higher."""
    samples = [f"{c}_r{i}" for c in ("plasmid", "k562") for i in (1, 2, 3)]
    rng = np.random.default_rng(2)
    oligos = [f"v{i}:{a}" for i in range(60) for a in "RA"]
    mean = np.full((len(oligos), 50, 6), 40.0)
    mean[1, 0, 3:] *= 50
    mean[3, :, 3:] *= 2
    table = pd.DataFrame(rng.poisson(mean).reshape(-1, 6), columns=samples)
    table.insert(0, "Oligo", np.repeat(oligos, 50))
    table.insert(0, "Barcode", [f"b{i}" for i in range(len(table))])
    table.to_csv(tmp_path / "counts.tsv", sep="\t", index=False)
    (tmp_path / "condition.txt").write_text("".join(f"{s}\t{'DNA' if s[0] == 'p' else 'K562'}\n" for s in samples))
    pd.DataFrame({"ID": oligos, "SNP": [o[:-2] for o in oligos], "chr": 1, "pos": 1, "ref_allele": "A", "alt_allele": "G",
                  "allele": ["ref", "alt"] * 60, "window": "c", "strand": "fwd", "project": "negCtrl"}).to_csv(tmp_path / "attributes.tsv", sep="\t", index=False)  # fmt: skip
    result = CliRunner().invoke(model, ["--counts", str(tmp_path / "counts.tsv"), "--attributes", str(tmp_path / "attributes.tsv"), "--condition",
                                        str(tmp_path / "condition.txt"), "--id", "LIB", "--outdir", str(tmp_path), "--date", "20000101", "--no-plots"])  # fmt: skip
    assert result.exit_code == 0, result.output
    skew, activity = read(tmp_path, "K562_emVAR_glm_paired"), read(tmp_path, "K562")
    one, many = skew.loc["v0:R"], skew.loc["v1:R"]
    for variant in (one, many):
        assert variant["Log2Skew"] == pytest.approx(1, abs=0.1) and variant["Skew_logP"] > 20
    assert abs(one["Log2Skew_holdout"]) < 0.1 and one["Skew_SE_holdout"] > 0.6 and one["Skew_logP_holdout"] < 1
    assert many["Log2Skew_holdout"] > 0.9 and many["Skew_SE_holdout"] < 0.1 and many["Skew_logP_holdout"] > 10
    assert abs(activity.loc["v0:A", "log2FoldChange_holdout"]) < 0.1 and activity.loc["v1:A", "log2FoldChange_holdout"] > 0.9


def model_of_tables(tmp_path, attributes, *options, **tables):
    """Results and summary of the model with these count tables."""
    for name, table in tables.items():
        table.to_csv(tmp_path / name, sep="\t", index=False)
    out = tmp_path / ("results_with_" + "_".join(tables))
    result = CliRunner().invoke(model, [
        "--counts", ",".join(str(tmp_path / name) for name in tables), "--attributes", str(attributes), "--condition",
        str(INPUT / "condition.txt"), "--id", "LIB", "--outdir", str(out), "--no-plots", "--date", "20000101", *options])  # fmt: skip
    assert result.exit_code == 0, result.output
    files = {f.name: pd.read_csv(f, sep="\t") for f in (out / "results").iterdir()}
    return files, json.loads((out / "LIB.model.json").read_text())


@pytest.fixture
def barcode_table():
    return pd.read_csv(INPUT / "library.count.gz", sep="\t", dtype={"Barcode": str, "Oligo": str})


def test_single_barcodes(tmp_path, attributes, barcode_table):
    """They have p-values, but nothing can be said about their barcodes. The summary says so."""
    files, summary = model_of_tables(tmp_path, attributes, single=barcode_table.drop_duplicates("Oligo"))
    table = files["LIB_K562_20000101.out"]
    assert table["pvalue"].notna().sum() > 50 and table["pvalue_holdout"].isna().all()
    message = "K562: 100% of the oligos have a single effective barcode (df = 0); holdout support cannot be evaluated for them"
    assert any(w.startswith(message) for w in summary["warnings"]), summary["warnings"]
    assert "active_supported_by_barcodes" not in summary["cell_types"]["K562"] and "supported_by_barcodes" not in summary["cell_types"]["K562"]["glm"]


def test_no_variant_can_be_tested_in_one_cell_type(tmp_path, attributes, barcode_table):
    """The alternative alleles have no RNA reads in K562. The other cell type gets its results."""
    alternative = barcode_table["Oligo"].str.contains(":A:w|:A$", regex=True)
    whole, _ = model_of_tables(tmp_path, attributes, whole=barcode_table)
    barcode_table.loc[alternative, ["k562_r1", "k562_r2", "k562_r3"]] = 0
    files, summary = model_of_tables(tmp_path, attributes, partial=barcode_table)
    k562, hepg2 = (files[f"LIB_{cell}_emVAR_glm_paired_20000101.out"] for cell in ("K562", "HepG2"))
    assert len(k562) == len(whole["LIB_K562_emVAR_glm_paired_20000101.out"]) and k562.loc[:, "Log2Skew":].isna().all(axis=None)
    assert hepg2["Skew_logP"].notna().sum() == whole["LIB_HepG2_emVAR_glm_paired_20000101.out"]["Skew_logP"].notna().sum() > 50
    assert any(w.startswith("K562, allelic skew: no variant is tested") for w in summary["warnings"])
    assert summary["cell_types"]["K562"]["glm"]["variants"] == 0 < summary["cell_types"]["HepG2"]["glm"]["variants"]
    # an oligo without RNA reads has no activity, and nothing about its barcodes either
    activity = files["LIB_K562_20000101.out"].set_index("ID")
    without = activity[activity["log2FoldChange"].isna() & (activity["DNA_mean"] > 0)]
    assert len(without) > 50 and without.filter(like="_holdout").isna().all(axis=None)


def test_fits_that_do_not_converge_are_listed(tmp_path, attributes, barcode_table):
    """One variant has RNA reads in a single replicate for each allele."""
    ref, alt = "7:15803308:A:G:R:wC", "7:15803308:A:G:A:wC"
    for oligo, reads in ((ref, [0, 7, 0]), (alt, [4000, 0, 0])):
        rows = barcode_table["Oligo"] == oligo
        barcode_table.loc[rows, ["k562_r1", "k562_r2", "k562_r3"]] = 0
        barcode_table.loc[rows.idxmax(), ["k562_r1", "k562_r2", "k562_r3"]] = reads
    _, summary = model_of_tables(tmp_path, attributes, sparse=barcode_table)
    assert ref in summary["unstable_oligos"]["K562_variants"] and ref not in summary["unstable_oligos"]["HepG2_variants"]


@pytest.mark.parametrize("second", [["k562_r1", "hepg2_r1"], ["k562_r1", "k562_r2", "k562_r3"], ["plasmid_r2", "k562_r1"]])
def test_replicates_in_different_tables(tmp_path, attributes, barcode_table, second):
    """Such as those of two sequencing runs, the plasmid being only in the first. The result is that of a single table, although
    each table has its own order and leaves out the barcodes that it has no reads of."""
    assert set(second) < set(barcode_table.columns)
    parts = {"a": barcode_table.drop(columns=second), "b": barcode_table[["Barcode", "Oligo", *second]]}
    parts = {name: part[part.iloc[:, 2:].any(axis=1)].sample(frac=1, random_state=1) for name, part in parts.items()}
    assert len(parts["b"]) < len(barcode_table)
    expected, one = model_of_tables(tmp_path, attributes, whole=barcode_table)
    found, several = model_of_tables(tmp_path, attributes, **parts)
    assert found.keys() == expected.keys()
    for name in found:
        pd.testing.assert_frame_equal(found[name], expected[name], rtol=1e-9, obj=name)
    assert several["warnings"] == one["warnings"] and several["samples"] == one["samples"]


def test_repeated_barcodes(tmp_path, attributes, barcode_table):
    """Such as in two tables, one below the other. The hold-out would take the two rows for two barcodes that agree."""
    barcode_table.to_csv(tmp_path / "whole.tsv", sep="\t", index=False)
    pd.concat([barcode_table, barcode_table[5:]]).to_csv(tmp_path / "twice.tsv", sep="\t", index=False)
    barcode, oligo = barcode_table.loc[5, ["Barcode", "Oligo"]]
    arguments = ["--attributes", str(attributes), "--condition", str(INPUT / "condition.txt"), "--id", "LIB", "--no-plots",
                 "--outdir", str(tmp_path / "out")]  # fmt: skip
    result = CliRunner().invoke(model, ["--counts", str(tmp_path / "twice.tsv"), *arguments])
    assert result.exit_code == 1
    assert f"twice.tsv: barcode {barcode} is listed more than once for {oligo}. Add up the counts" in result.output
    # to the old method only the sums matter
    assert CliRunner().invoke(model, ["--counts", str(tmp_path / "twice.tsv"), "--preset", "mprasuite-1.0", *arguments]).exit_code == 0


def test_tables_that_do_not_help(tmp_path, attributes, barcode_table):
    """One that has only replicates of a cell type that is left out, and one that is complete but by oligo."""
    hepg2 = [c for c in barcode_table if c.startswith("hepg2")]
    others = {"k562": barcode_table.drop(columns=hepg2), "hepg2": barcode_table[["Barcode", "Oligo", *hepg2]]}
    with pytest.raises(AssertionError, match=r"hepg2: no column for replicate\(s\) plasmid_r1, .*k562_r3 \(found: Barcode, Oligo, hepg2_r1"):
        model_of_tables(tmp_path, attributes, "--exclude", "HepG2", hepg2=others["hepg2"])
    by_oligo = barcode_table.drop(columns=["Barcode", "Error", "CIGAR", "cs", "Aln_Start:Stop"]).groupby("Oligo", as_index=False).sum()
    for options, tables in ((["--exclude", "HepG2"], others), ([], {"by_oligo": by_oligo, **others})):
        expected, one = model_of_tables(tmp_path, attributes, *options, whole=barcode_table)
        found, several = model_of_tables(tmp_path, attributes, *options, **tables)
        assert found.keys() == expected.keys()
        for name in found:
            pd.testing.assert_frame_equal(found[name], expected[name], rtol=1e-9, obj=name)
        assert several["warnings"] == one["warnings"] and several["samples"] == one["samples"]


def test_no_fold_change_without_reads(library):
    """The old code gave such oligos the point where its optimiser stopped, up to a fold change of thousands with a tiny
    p-value."""
    samples, counts = library.samples, library.counts.matrix.copy()
    pairs = pair_alleles(library.attributes, library.attribute_rows, errors=False)
    chosen = np.flatnonzero(pairs.complete)[:4]
    for pair, cell in zip(chosen, ("DNA", "K562", "HepG2", "none")):
        counts[pairs.ref[pair], samples.columns(cell)] = 0
    activity, _ = fit_activity(counts, counts, samples, np.ones(len(samples.names)), "K562", legacy=False,
                               warn=pytest.fail)  # fmt: skip
    table, _ = glm_table(pairs, activity, counts, np.ones(len(samples.names)), samples, "K562", paired=False,
                         correction="BH", cutoff=0.01, warn=pytest.fail)  # fmt: skip
    table = table.set_index("ID").loc[pairs.table["ID"][chosen]]
    for column in ("A_log2FC", "A_logP", "Log2Skew", "Skew_logP", "Skew_logFDR", "Skew_logFDR_act"):
        assert table[column].isna().tolist()[:2] == [True, True], column
    assert table["Log2Skew"].isna().tolist() == table["A_log2FC"].isna().tolist() == [True, True, False, False]
    assert activity["padj"].isna()[pairs.ref[chosen]].tolist() == [True, True, False, False]


def test_exclude_equals_leaving_the_replicates_out(tmp_path, attributes):
    condition = tmp_path / "condition.txt"
    lines = (INPUT / "condition.txt").read_text().splitlines(keepends=True)
    condition.write_text("".join(line for line in lines if "HepG2" not in line))
    run(tmp_path / "a", attributes, "--exclude", "HepG2", "--no-plots")
    run(tmp_path / "b", attributes, "--no-plots", condition=condition)
    a, b = (sorted((tmp_path / x / "results").iterdir()) for x in "ab")
    assert [p.name for p in a] == [p.name for p in b]
    assert all(p.read_bytes() == q.read_bytes() for p, q in zip(a, b))


def k562_only(path, *without):
    lines = [x for x in (INPUT / "condition.txt").read_text().splitlines(keepends=True) if "HepG2" not in x]
    path.write_text("".join(x for x in lines if x.split("\t")[0] not in without))
    return path


@pytest.mark.parametrize("removed", ["k562_r2", "plasmid_r2"])
def test_paired_model_uses_all_replicates(tmp_path, attributes, removed):
    larger = "plasmid" if removed.startswith("k562") else "k562"
    tables = []
    for name, missing in (("unequal", [removed]), ("equal", [removed, f"{larger}_r1"])):
        run(tmp_path / name, attributes, "--paired", "--no-plots", "--no-ttest",
            condition=k562_only(tmp_path / f"{name}.txt", *missing))  # fmt: skip
        tables.append(read(tmp_path / name, "K562_emVAR_glm_paired"))
        summary = json.loads((tmp_path / name / "LIB.model.json").read_text())
        assert summary["cell_types"]["K562"]["glm"]["dropped_replicates"] == []
    assert not np.allclose(*(t["Log2Skew"] for t in tables), equal_nan=True)


def test_paired_legacy_model_drops_the_replicate_with_the_fewest_barcodes(tmp_path, attributes):
    barcodes = (pd.read_csv(INPUT / "library.count.gz", sep="\t").filter(like="k562") > 0).sum()
    poorest = barcodes.idxmin()
    tables = []
    for name, missing in (("unequal", ["plasmid_r2"]), ("equal", ["plasmid_r2", poorest])):
        run(tmp_path / name, attributes, "--preset", "mprasuite-1.0", "--paired", "--no-plots", "--no-ttest",
            condition=k562_only(tmp_path / f"{name}.txt", *missing))  # fmt: skip
        tables.append(read(tmp_path / name, "K562_emVAR_glm_paired")[GLM_COLUMNS])
        summary = json.loads((tmp_path / name / "LIB.model.json").read_text())
        assert summary["cell_types"]["K562"]["glm"]["dropped_replicates"] == ([poorest] if name == "unequal" else [])
    pd.testing.assert_frame_equal(*tables, check_exact=True)


def test_conflicting_alleles_are_an_error(tmp_path):
    output = run(tmp_path, INPUT / "several.attributes", ok=False)
    assert "several.attributes: pos differs between the two alleles of '3:777:C:A_center_fwd_ref': 777 and 778" in output


def test_paired_legacy_model_needs_barcodes_to_choose(tmp_path, attributes, default):
    oligo_counts = default / "results/LIB_20000101_counts.out"
    result = CliRunner().invoke(model, [
        "--counts", str(oligo_counts), "--attributes", str(attributes), "--condition", str(INPUT / "condition.txt"),
        "--id", "LIB", "--outdir", str(tmp_path), "--preset", "mprasuite-1.0", "--paired"])  # fmt: skip
    assert result.exit_code == 1
    assert "3 and 4 given" in result.output and "barcode-level" in result.output


def test_oligo_and_barcode_level_counts_agree(default, by_oligo):
    """All but the columns about barcodes, which are empty."""
    for path in (by_oligo / "results").iterdir():
        whole, sums = (pd.read_csv(folder / "results" / path.name, sep="\t") for folder in (default, by_oligo))
        columns = [c for c in whole if not c.endswith("_holdout")]
        pd.testing.assert_frame_equal(whole[columns], sums[columns], check_exact=True, obj=path.name)
        assert whole.columns.tolist() == sums.columns.tolist() and sums.filter(like="_holdout").isna().all(axis=None)
