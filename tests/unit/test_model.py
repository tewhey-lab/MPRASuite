"""Data handling of the model stage; the statistics are covered by tests/golden/model."""

import gzip
import json
import math

import numpy as np
import pandas as pd
import pytest
from click.testing import CliRunner
from scipy.stats import norm
from scipy.stats import t as student

from mprasuite import deseq, presets
from mprasuite.model import activity, errors, inputs, legacy_glm, pipeline, plots, skew
from mprasuite.model.cli import model

SAMPLES = inputs.Samples(
    ["p1", "p2", "p3", "k1", "k2", "k3", "h1", "h2"],
    np.array(["DNA"] * 3 + ["K562"] * 3 + ["HepG2"] * 2, dtype=object),
    ["HepG2", "K562"],
)


def write(path, *rows):
    text = "".join("\t".join(map(str, row)) + "\n" for row in rows)
    if str(path).endswith(".gz"):
        path.write_bytes(gzip.compress(text.encode()))
    else:
        path.write_text(text)
    return path


# --- replicates ------------------------------------------------------------------------------------


def test_condition_order(tmp_path):
    path = write(tmp_path / "c.txt", ("k1", "K562"), ("p1", "DNA"), ("h1", "HepG2"), ("p2", "DNA"), ("k2", "K562"),
                 ("h2", "HepG2"), ("a1", "a549"), ("a2", "a549"))  # fmt: skip
    samples = inputs.read_condition(path)
    assert samples.names == ["k1", "p1", "h1", "p2", "k2", "h2", "a1", "a2"]  # as in the file
    assert samples.cell_types == ["a549", "HepG2", "K562"]  # as an R factor, plasmid apart
    assert samples.columns("DNA").tolist() == [1, 3]
    assert samples.without(["HepG2"]).names == ["k1", "p1", "p2", "k2", "a1", "a2"]
    assert samples.without(["HepG2"]).cell_types == ["a549", "K562"]


@pytest.mark.parametrize(
    ("rows", "message"),
    [
        ([("p1", "DNA"), ("p1", "DNA"), ("k1", "K562"), ("k2", "K562")], "listed more than once: p1"),
        ([("k1", "K562"), ("k2", "K562")], "no replicate has cell type 'DNA'"),
        ([("p1", "DNA"), ("p2", "DNA")], "only plasmid"),
        ([("p1", "DNA"), ("p2", "DNA"), ("k1", "K562")], "K562 has only one"),
        ([("p1", "DNA"), ("p2 DNA",)], "line 2"),
        ([("p1", "DNA"), ("p2", "DNA"), ("k1", "K/5"), ("k2", "K/5")], "cell type 'K/5' .* must not contain '/'"),
    ],
)
def test_condition_errors(tmp_path, rows, message):
    with pytest.raises(ValueError, match=message):
        inputs.read_condition(write(tmp_path / "c.txt", *rows))


# --- counts ----------------------------------------------------------------------------------------

TWO = inputs.Samples(["s2", "s1"], np.array(["DNA", "K562"], dtype=object), ["K562"])


@pytest.mark.parametrize("chunk", [1, 2, 100])
def test_barcode_counts_are_summed(tmp_path, monkeypatch, chunk):
    monkeypatch.setattr(inputs, "_COUNT_CHUNK", chunk)
    path = write(
        tmp_path / "x.count.gz",
        ("Barcode", "Oligo", "Error", "CIGAR", "cs", "Aln_Start:Stop", "s1", "other", "s2"),
        ("AA", "b", 0, "200M", ":200", "1:200", 1, 99, 10),
        ("CC", "a", 0, "200M", ":200", "1:200", 5, 99, 0),
        ("GG", "b", 0, "200M", ":200", "1:200", 0, 99, 20),
        ("TT", "(c;d)", 0, "200M", ":200", "1:200", 0, 99, 3),
    )
    counts = inputs.read_counts([path], TWO)
    assert counts.oligos == ["(c;d)", "a", "b"]
    assert counts.matrix.tolist() == [[3, 0], [0, 5], [30, 1]]  # columns as in the condition file
    assert counts.detected_barcodes.tolist() == [3, 2]


@pytest.mark.parametrize("header", [("s1", "s2"), ("Oligo", "s1", "s2")])
def test_oligo_counts(tmp_path, header):
    counts = inputs.read_counts([write(tmp_path / "x.out", header, ("b", 1, 2), ("A", 3, 4))], TWO)
    assert counts.oligos == ["A", "b"]
    assert counts.matrix.tolist() == [[4, 3], [2, 1]]
    assert counts.detected_barcodes is None


@pytest.mark.parametrize(
    ("rows", "message"),
    [
        ([("Oligo", "s1"), ("a", 1)], r"no column for replicate\(s\) s2"),
        ([("Name", "s1", "s2"), ("a", 1, 2)], "no 'Oligo' column"),
        ([("Oligo", "s1", "s2"), ("a", 1, 2), ("b", 1.5, 2)], "line 3, column 2: expected a count, found '1.5'"),
        ([("Oligo", "s1", "s2"), ("a", 1, "NA")], "line 2, column 3: expected a count, found 'NA'"),
        ([("Oligo", "s1", "s2"), ("a", 1, -2)], "found '-2'"),
        ([("Oligo", "s1", "s2"), ("a", 1, 2), ("a", 1, 2)], "listed more than once: a"),
        ([("Oligo", "s1", "s2")], "no data rows"),
        ([("Oligo", "s1", "s2"), ("a", 1, 0), ("b", 2, 0), ("c", 0, 5)], "s2 has reads of 1 of 3 oligos"),
    ],
)
def test_count_errors_name_the_place(tmp_path, rows, message):
    with pytest.raises(ValueError, match=message) as error:
        inputs.read_counts([write(tmp_path / "bad.tsv", *rows)], TWO)
    assert "bad.tsv" in str(error.value)


def test_tables_of_single_cell_types_are_joined(tmp_path):
    """As released by ENCODE: the plasmid counts are in each of them."""
    samples = inputs.Samples(["p1", "k1", "h1"], np.array(["DNA", "K562", "HepG2"], dtype=object), ["HepG2", "K562"])
    k562 = write(tmp_path / "k.tsv", ("Barcode", "Oligo", "p1", "k1"), ("AA", "a", 1, 5), ("CC", "a", 2, 0), ("GG", "b", 4, 7))
    hepg2 = write(tmp_path / "h.tsv", ("Barcode", "Oligo", "p1", "h1"), ("CC", "a", 2, 9), ("AA", "a", 1, 9), ("GG", "b", 4, 0),
                  ("TT", "c", 0, 3))  # fmt: skip
    counts = inputs.read_counts([k562, hepg2], samples)
    assert (counts.oligos, counts.matrix.tolist()) == (["a", "b", "c"], [[3, 5, 18], [4, 7, 0], [0, 0, 3]])
    assert counts.detected_barcodes.tolist() == [3, 2, 3]
    # without HepG2 there are no reads of c, but it is an oligo of the library, whichever table comes first
    k562_only = inputs.Samples(["p1", "k1"], np.array(["DNA", "K562"], dtype=object), ["K562"])
    for tables in ([k562, hepg2], [hepg2, k562]):
        counts = inputs.read_counts(tables, k562_only, keep_barcodes=True)
        assert (counts.oligos, counts.matrix.tolist()) == (["a", "b", "c"], [[3, 5], [4, 7], [0, 0]])
    other = write(tmp_path / "o.tsv", ("Barcode", "Oligo", "p1", "h1"), ("AA", "a", 9, 9))
    with pytest.raises(ValueError, match=r"p1 has other counts in .*k.tsv than in .*o.tsv"):
        inputs.read_counts([k562, other], samples)
    with pytest.raises(ValueError, match=r"no column for replicate\(s\) h1 \(found: Barcode, Oligo, p1, k1\)"):
        inputs.read_counts([k562], samples)


def test_byte_order_marks_are_ignored(tmp_path):
    counts, condition = tmp_path / "x.tsv", tmp_path / "c.txt"
    counts.write_text("Oligo\ts1\ts2\na\t1\t2\n", encoding="utf-8-sig")
    condition.write_text("p1\tDNA\np2\tDNA\nk1\tK562\nk2\tK562\n", encoding="utf-8-sig")
    assert inputs.read_counts([counts], TWO).oligos == ["a"]
    assert inputs.read_condition(condition).names[0] == "p1"


def test_truncated_counts_name_the_file(tmp_path):
    path = write(tmp_path / "cut.count.gz", ("Oligo", "s1", "s2"), *((f"o{i}", i, 7919 * i) for i in range(5000)))
    path.write_bytes(path.read_bytes()[:-1000])
    with pytest.raises(ValueError, match="cut.count.gz is damaged or incomplete"):
        inputs.read_counts([path], TWO)


def test_unsortable_names_name_the_file(tmp_path):
    path = write(tmp_path / "counts.tsv", ("Oligo", "s1", "s2"), ("gène", 1, 2))
    with pytest.raises(ValueError, match="counts.tsv: cannot sort 'gène'"):
        inputs.read_counts([path], TWO)


def test_member_ids():
    assert inputs.member_ids("(a:1;b:2;c)") == ["a:1", "b:2", "c"]
    assert inputs.member_ids("a;b") == ["a;b"]
    assert inputs.member_ids("oligo(1)") == ["oligo(1)"]


def test_expand_ids():
    assert pipeline.expand_ids(["(a;b)", "c"]) == [["a", "b"], ["c"]]
    with pytest.raises(ValueError, match=r"'a' occurs in several rows: \(a;b\), a"):
        pipeline.expand_ids(["(a;b)", "a"])


# --- attributes ------------------------------------------------------------------------------------

HEADER = ("ID", "SNP", "chr", "snp_pos", "ref_allele", "alt_allele", "Allele", "window", "strand", "Project")


def attributes(path, projects, legacy, **kwargs):
    rows = [(f"o{i}", f"s{i}", 1, 100 + i, "A", "G", "ref", "center", "fwd", p) for i, p in enumerate(projects)]
    options = {"neg_ctrl": "neg", "pos_ctrl": "pos", "project": "LIB", "legacy": legacy, "errors": legacy, **kwargs}
    return inputs.read_attributes(write(path, HEADER, *rows), **options)


@pytest.mark.parametrize("legacy", [True, False])
def test_column_names_are_harmonised(tmp_path, legacy):
    table = attributes(tmp_path / "a", ["T2D", "neg"], legacy)
    assert table.columns.tolist() == ["ID", "SNP", "chr", "pos", "ref_allele", "alt_allele", "allele", "window",
                                      "strand", "project", "haplotype", "ctrl_exp"]  # fmt: skip
    assert table["haplotype"].tolist() == ["NA", "NA"]


def test_alleles_that_are_all_t(tmp_path):
    row = ("s1", 1, 100, "T", "C", "ref", "center", "fwd", "T2D", "0.50")
    path = write(tmp_path / "a", (*HEADER, "md-tag"), ("o1", *row), ("o2", *row))
    for legacy, repeat, allele, name, value in ((True, True, True, "md.tag", 0.5), (True, False, "T", "md.tag", 0.5),
                                                (False, False, "T", "md-tag", "0.50")):  # fmt: skip
        table = inputs.read_attributes(path, "neg", "pos", "LIB", legacy, repeat)
        assert table["ref_allele"].tolist() == [allele] * 2 and table[name].tolist() == [value] * 2


def test_controls_with_one_project_each(tmp_path):
    projects = ["T2D", "neg", "pos", "negative"]
    for legacy in (True, False):
        assert attributes(tmp_path / "a", projects, legacy)["ctrl_exp"].tolist() == projects


def test_controls_with_several_projects(tmp_path):
    projects = ["T2D", "neg", "T2D,neg", "neg,pos", "T2D,LDL", "negative"]
    # one oligo with two projects changes the class of all others in the old model. An error: "negative" contains "neg"
    assert attributes(tmp_path / "a", projects, True)["ctrl_exp"].tolist() == [
        "LIB", "neg", "neg", "pos", "LIB", "neg"]  # fmt: skip
    assert attributes(tmp_path / "a", projects, True, errors=False)["ctrl_exp"].tolist() == [
        "LIB", "neg", "neg", "pos", "LIB", "LIB"]  # fmt: skip
    assert attributes(tmp_path / "a", projects, False)["ctrl_exp"].tolist() == [
        "T2D", "neg", "neg", "pos", "LIB", "negative"]  # fmt: skip


@pytest.mark.parametrize("legacy", [True, False])
def test_repeated_ids_join_their_projects(tmp_path, legacy):
    row = ("o1", "s1", 1, 100, "A", "G", "ref", "center", "fwd")
    path = write(tmp_path / "a", HEADER, (*row, "T2D"), ("o2", *row[1:], "neg"), (*row, "LDL"))
    table = inputs.read_attributes(path, "neg", "pos", "LIB", legacy, legacy)
    assert table["ID"].tolist() == ["o1", "o2"]
    assert table["project"].tolist() == ["T2D,LDL", "neg"]


def test_conflicting_ids(tmp_path):
    row = ("s1", 1, 100, "A", "G", "ref", "center", "fwd", "T2D")
    one = write(tmp_path / "one", HEADER, ("o1", *row), ("o1", "s2", *row[1:]))
    two = write(tmp_path / "two", HEADER, *((o, s, *row[1:]) for o in ("o1", "o2") for s in ("s1", "s2")))
    assert len(inputs.read_attributes(one, "neg", "pos", "LIB", True, True)) == 2  # slipped through
    for path, legacy in ((one, False), (two, True), (two, False)):
        with pytest.raises(ValueError, match="'o1' differs in SNP"):
            inputs.read_attributes(path, "neg", "pos", "LIB", legacy, legacy)


def test_attribute_errors(tmp_path):
    with pytest.raises(ValueError, match="missing column.* strand, project"):
        inputs.read_attributes(write(tmp_path / "a", HEADER[:-2], range(8)), "neg", "pos", "LIB", False, False)
    for name in ("", "NA"):
        rows = [(oligo, "s1", 1, 100, "A", "G", "ref", "center", "fwd", "T2D") for oligo in ("o1", name)]
        with pytest.raises(ValueError, match="data row 2 has no ID"):
            inputs.read_attributes(write(tmp_path / "a", HEADER, *rows), "neg", "pos", "LIB", False, False)
    with pytest.raises(ValueError, match="pvalue are reserved"):
        inputs.read_attributes(write(tmp_path / "a", (*HEADER, "pvalue"), range(11)), "neg", "pos", "LIB", False, False)


@pytest.mark.parametrize("legacy", [True, False])
def test_attributes_are_sorted_and_row_names_dropped(tmp_path, legacy):
    row = (1, 100, "A", "G", "ref", "center", "fwd", "T2D")
    path = write(tmp_path / "a", HEADER, ("1", "o2", "s2", *row), ("2", "O1", "s1", *row), ("3", "o1", "s1", *row))
    table = inputs.read_attributes(path, "neg", "pos", "LIB", legacy, legacy)
    assert table.index.tolist() == [0, 1, 2]
    assert table["ID"].tolist() == ["o1", "O1", "o2"]


def test_missing_controls_are_reported(tmp_path):
    table = attributes(tmp_path / "a", ["T2D", "pos"], False)
    assert pipeline.missing_controls(table, "neg", "pos") == [
        "there are no negative controls: no oligo has the project 'neg' (projects: T2D, pos)"]  # fmt: skip


# --- normalisation ---------------------------------------------------------------------------------


def test_activity_design():
    design = activity.activity_design(SAMPLES)
    assert design[:, 0].tolist() == [1] * 8
    assert design[:, 1].tolist() == [0, 0, 0, 0, 0, 0, 1, 1]  # HepG2 comes first in factor order
    assert design[:, 2].tolist() == [0, 0, 0, 1, 1, 1, 0, 0]


def brute_force_summit(x):
    q = np.subtract(*np.percentile(x, [75, 25])) / 1.34
    bandwidth = 0.9 * min(np.std(x, ddof=1), q) * len(x) ** -0.2
    grid = np.linspace(-1, 1, 20001)
    return grid[np.argmax([np.exp(-0.5 * ((x - g) / bandwidth) ** 2).sum() for g in grid])]


def test_active_oligos():
    table = pd.DataFrame({"pvalue": [0.01, 0.0025, 0.5, np.nan, 0.0024], "padj": [0.0133, 0.005, 0.5, np.nan, 0.005]})
    assert activity.is_active(table, "BH", 0.0133).tolist() == [True, True, False, False, True]
    assert activity.is_active(table, "BF", 0.01).tolist() == [False, True, False, False, True]  # 4 tests


def test_a_fold_floor_is_asked_of_the_activity_as_well():
    """The p-value alone calls a change of a few per cent active where there are enough barcodes."""
    table = pd.DataFrame({
        "pvalue": [1e-9, 1e-9, 1e-9, 1e-9, np.nan],
        "padj": [1e-8, 1e-8, 1e-8, 1e-8, np.nan],
        "log2FoldChange": [2.0, -2.0, 0.2, 1.0, 5.0],
    })  # fmt: skip
    assert activity.is_active(table, "BH", 0.01).tolist() == [True, True, True, True, False]  # no floor: every p-value
    # repression counts, the cutoff itself counts, and a change of 15% does not
    assert activity.is_active(table, "BH", 0.01, 1.0).tolist() == [True, True, False, True, False]
    assert activity.is_active(table, "BH", 0.01, 2.0).tolist() == [True, True, False, False, False]


def test_the_floor_is_off_in_every_preset_of_an_earlier_release():
    assert presets.options("v2", "model")["activity_fold"] == 1.0
    older = [name for name in presets.PRESETS if name != "v2"]
    assert older and all(presets.options(name, "model")["activity_fold"] == 0.0 for name in older)


@pytest.mark.parametrize("oligos", [1, 3, 12])
def test_too_few_oligos_for_a_trend(oligos):
    """DESeq2 stops. The new default takes one dispersion for all, and says so."""
    counts = np.random.default_rng(oligos).negative_binomial(20, 0.02, (oligos, 6)) * [[1], [40], [900]][: oligos][0]
    design, warnings = np.repeat([[1.0, 0.0], [1.0, 1.0]], 3, axis=0), []
    arguments = counts, np.ones(6), design
    with pytest.raises(ValueError, match="dispersion"):
        activity.dispersions(np.full((oligos, 6), 5), *arguments[1:], errors=True, warn=warnings.append)
    values = activity.dispersions(np.full((oligos, 6), 5), *arguments[1:], errors=False, warn=warnings.append)
    assert values.tolist() == pytest.approx([1e-8] * oligos)
    assert len(warnings) == 1 and f"average dispersion of all {oligos}" in warnings[0]


def test_dna_that_varies_more_than_the_rna():
    """Genomic DNA of a lentiviral library, compared with a plasmid pool. DNA and RNA have a dispersion of their own; the old model used that of
    the RNA for both, which made errors too large for plasmid and too small for genomic DNA."""
    rng = np.random.default_rng(5)
    samples = inputs.Samples([*"abcdef"], np.array(["DNA"] * 3 + ["K562"] * 3, dtype=object), ["K562"])
    called = {}
    for name, dispersion in (("plasmid", 0.005), ("genomic", 0.3)):
        spread = np.repeat([dispersion, 0.05], 3)
        counts = rng.negative_binomial(1 / spread, 1 / (1 + 400 * spread), (3000, 6))
        fits = [activity.fit_activity(counts, counts, samples, np.ones(6), "K562", legacy=legacy, errors=legacy, warn=pytest.fail)[0]
                for legacy in (True, False)]  # fmt: skip
        assert np.allclose(*(fit["log2FoldChange"] for fit in fits), atol=1e-3)
        assert (fits[1]["lfcSE"] < fits[0]["lfcSE"]).mean() > 0.95 if name == "plasmid" else (fits[1]["lfcSE"] > fits[0]["lfcSE"]).mean() > 0.95
        called[name] = [(fit["pvalue"] < 0.05).mean() for fit in fits]
    assert called["plasmid"][0] < 0.05 < called["plasmid"][1] < 0.1
    assert called["genomic"][0] > 0.25 and called["genomic"][1] < 0.13


def test_activity_is_a_ratio_of_means():
    """With replicates of equal depth, the fits have a closed form: means of counts, and variances that add up, each from its own dispersion."""
    rng = np.random.default_rng(6)
    samples = inputs.Samples([*"abcdefg"], np.array(["DNA"] * 4 + ["K562"] * 3, dtype=object), ["K562"])
    spread = np.repeat([0.01, 0.1], [4, 3])
    mean = rng.lognormal(6, 1, (2000, 1)) * np.repeat([1, 1.5], [4, 3])
    counts = rng.negative_binomial(1 / spread, 1 / (1 + mean * spread))
    table, optimised = activity.fit_activity(counts, counts, samples, np.ones(7), "K562", legacy=False, warn=pytest.fail)
    parts = []
    for columns in (samples.columns("DNA"), samples.columns("K562")):
        alone = counts[:, columns]
        dispersion = deseq.estimate_dispersions(alone, np.ones(len(columns)), np.ones((len(columns), 1))).final
        parts.append((np.log2(alone.mean(axis=1)), (1 / alone.mean(axis=1) + dispersion) / len(columns) / np.log(2) ** 2))
    (dna, dna_variance), (rna, rna_variance) = parts
    assert np.allclose(table["log2FoldChange"][~optimised], (rna - dna)[~optimised], atol=1e-3)
    assert np.allclose(table["lfcSE"][~optimised], np.sqrt(dna_variance + rna_variance)[~optimised], rtol=1e-3)
    assert np.allclose(table["pvalue"], 2 * norm.sf(abs(table["log2FoldChange"] / table["lfcSE"])), rtol=1e-9)
    assert table[inputs.HOLDOUT_COLUMNS].isna().all(axis=None)  # nothing is known about barcodes


def test_density_summit():
    x = np.random.default_rng(3).gumbel(-0.2, 0.3, 800)  # skewed, so that mean, median and mode differ
    assert activity.density_summit(x) == pytest.approx(brute_force_summit(x), abs=1e-4)
    assert activity.density_summit(x + 5) == pytest.approx(activity.density_summit(x) + 5, abs=1e-9)


def test_density_summit_ignores_outliers():
    x = np.random.default_rng(3).gumbel(-0.2, 0.3, 5000)
    reference = activity.density_summit(x)
    shifts = [activity.density_summit(np.append(x, outlier)) - reference for outlier in (8, 17, 30)]
    assert max(map(abs, shifts)) < 1e-4
    assert max(shifts) - min(shifts) < 1e-12  # where the outlier lies does not matter at all


def test_density_summit_of_degenerate_input():
    assert activity.density_summit(np.array([0.5, 0.5, 0.5])) == 0.5
    x = np.append(np.random.default_rng(7).normal(0.1, 0.2, 500), [1e12, np.nan, np.inf])
    assert abs(activity.density_summit(x) - 0.1) < 0.1
    with pytest.raises(ValueError, match="1 oligo"):
        activity.density_summit(np.array([0.5]))


# --- allele pairs ----------------------------------------------------------------------------------


def variants(*rows):
    """Attributes of oligos o0, o1, ... from (SNP, allele, window, pos)."""
    full = [(*row, *("center", 100)[len(row) - 2 :]) for row in rows]
    return pd.DataFrame(
        [
            {"ID": f"o{i}", "SNP": snp, "allele": allele, "window": window, "strand": "fwd", "haplotype": "ref",
             "chr": 1, "pos": pos, "ref_allele": "A", "alt_allele": "G"}
            for i, (snp, allele, window, pos) in enumerate(full)
        ]
    )  # fmt: skip


def test_pairs_are_matched_by_key():
    table = variants(("s2", "alt"), ("s1", "ref"), (None, None), ("s1", "alt"), ("s2", "ref"), ("s3", "ref"))
    pairs = skew.pair_alleles(table, np.array([10, 11, 12, 13, -1, 15]), errors=False)
    assert pairs.table["comb"].tolist() == ["s1_center_fwd_ref", "s2_center_fwd_ref"]
    assert pairs.table["ID"].tolist() == ["o1", "o4"]  # the reference oligo names the pair
    assert pairs.ref.tolist() == [11, -1]
    assert pairs.alt.tolist() == [13, 10]
    assert pairs.complete.tolist() == [True, False]
    assert (pairs.unpaired, pairs.ambiguous) == (1, 0)


def test_a_variant_on_several_haplotypes_is_paired_if_they_have_names():
    table = variants(*[("s1", a) for a in ("ref", "alt", "ref", "alt")])
    pairs = skew.pair_alleles(table, np.arange(4), errors=False)
    assert len(pairs.table) == 0
    assert (pairs.unpaired, pairs.ambiguous) == (1, 1)
    table["haplotype"] = ["h1", "h1", "h2", "h2"]
    pairs = skew.pair_alleles(table, np.arange(4), errors=False)
    assert (pairs.ref.tolist(), pairs.alt.tolist()) == ([0, 2], [1, 3])


def test_haplotypes_without_names_are_told_apart_by_the_id():
    """Oligos on the haplotypes of a neighbouring variant are all called "alt". The old code never tested them."""
    table = variants(*[("1:100:A:G", a) for a in ("ref", "alt")] * 3)
    table["haplotype"] = ["ref", "ref", "alt", "alt", "alt", "alt"]
    table["ID"] = [f"1:100:A:G:{a}:wC{rest}" for rest in ("", ":Alt_1-130-R", ":Alt_1-130-A") for a in "RA"]
    shuffled = np.array([5, 0, 3, 1, 4, 2])
    pairs = skew.pair_alleles(table.iloc[shuffled], shuffled, errors=False)
    assert pairs.table["ID"].tolist() == [f"1:100:A:G:R:wC{rest}" for rest in (":Alt_1-130-A", ":Alt_1-130-R", "")]
    assert (pairs.ref.tolist(), pairs.alt.tolist()) == ([4, 2, 0], [5, 3, 1])
    assert (pairs.unpaired, pairs.ambiguous) == (0, 0)
    pairs = skew.pair_alleles(table, np.arange(6), errors=True)
    assert (pairs.ref.tolist(), pairs.unpaired) == ([0], 1)


def test_haplotypes_that_cannot_be_told_apart_are_reported():
    """The IDs do not start with the name of the variant, so that nobody can say what in them stands for the haplotype."""
    table = variants(*[("rs5000", a) for a in ("ref", "alt")] * 3)
    table["haplotype"] = ["ref", "ref", "alt", "alt", "alt", "alt"]
    table["ID"] = [f"9:5000:A:C:{a}:wC{rest}" for rest in ("", ":Alt_1", ":Alt_2") for a in "RA"]
    pairs = skew.pair_alleles(table, np.arange(6), errors=False)
    assert (pairs.ref.tolist(), pairs.alt.tolist(), pairs.ambiguous) == ([0], [1], 1)
    # without its partner, an oligo is no pair, but there is nothing unclear about it
    table = variants(*[("1:100:A:G", a) for a in ("ref", "alt", "ref", "alt", "alt")])
    table["ID"] = [f"1:100:A:G:{name}" for name in ("R:wC:Alt_1", "A:wC:Alt_1", "R:wC:Alt_2", "A:wC:Alt_2", "A:wC:Alt_3")]
    pairs = skew.pair_alleles(table, np.arange(5), errors=False)
    assert (pairs.ref.tolist(), pairs.unpaired, pairs.ambiguous) == ([0, 2], 1, 0)


def test_legacy_t_test_order_differs_from_key_order():
    # by SNP: snpa1 before snpA1; by joined key: center before right
    table = variants(("snpa1", "ref", "right"), ("snpa1", "alt", "right"), ("snpA1", "ref"), ("snpA1", "alt"))
    pairs = skew.pair_alleles(table, np.arange(4), errors=True)
    assert pairs.table["SNP"].tolist() == ["snpA1", "snpa1"]
    assert pairs.ref.tolist() == [2, 0]
    assert pairs.legacy_ref.tolist() == [0, 2]
    assert pairs.legacy_alt.tolist() == [1, 3]


def test_two_oligos_of_the_same_allele():
    table = variants(("s1", "ref"), ("s1", "ref"), ("s2", "ref"), ("s2", "alt"))
    pairs = skew.pair_alleles(table, np.arange(4), errors=False)
    assert pairs.table["SNP"].tolist() == ["s2"]
    assert (pairs.unpaired, pairs.ambiguous) == (1, 1)
    with pytest.raises(ValueError, match="s1_center_fwd_ref.* two ref oligos"):
        skew.pair_alleles(table, np.arange(4), errors=True)


def test_alleles_that_disagree_on_the_position():
    table = variants(("s1", "ref", "center", 100), ("s1", "alt", "center", 101), ("s2", "ref"), ("s2", "alt"))
    assert skew.pair_alleles(table, np.arange(4), errors=True).same_locus.tolist() == [False, True]
    with pytest.raises(ValueError, match="pos differs between the two alleles of 's1_center_fwd_ref': 100 and 101"):
        skew.pair_alleles(table, np.arange(4), errors=False)


def score_of(z):
    """-log10 of the two-sided p-value for large z."""
    return (z**2 / 2 + math.log(z * math.sqrt(math.pi / 2)) + 1 / z**2) / math.log(10)


def test_scores_of_p_values_too_small_for_a_number():
    stat = np.array([0, -1.96, 3, -8, 37, 38, -60, 60.5, np.nan])
    p = 2 * norm.sf(abs(stat))
    assert (p[6:8] == 0).all()
    score = errors.wald_score(deseq.Results(stat, np.ones(9), stat, p))
    assert score[:5].tolist() == (-np.log10(p[:5])).tolist() and np.isnan(score[8])
    assert score[4:8] == pytest.approx([score_of(z) for z in (37, 38, 60, 60.5)], rel=1e-7)

    adjusted = errors.adjusted_score(p, score)
    assert adjusted[:5].tolist() == (-np.log10(deseq.p_adjust(p)[:5])).tolist() and np.isnan(adjusted[8])
    assert (score - adjusted)[5:8] == pytest.approx(np.log10([8 / 3, 8 / 2, 8 / 1]))
    among = np.array([1, 1, 0, 1, 0, 1, 1, 0, 1], dtype=bool)
    adjusted = errors.adjusted_score(p, score, among)
    assert np.isnan(adjusted).tolist() == [False, False, True, False, True, False, False, True, True]
    assert (score - adjusted)[5:7] == pytest.approx(np.log10([5 / 2, 5 / 1]))


def test_student_score():
    df, t = np.array([4, 30, 200.5, 1000]), np.array([1000, -30, 20, 25])
    expected = -np.log10(2 * student.sf(abs(t), df))
    assert errors.student_score(t, df) == pytest.approx(expected, rel=2e-3)
    assert errors.student_score(np.array([1e4]), np.array([200.0]))[0] > 350  # its p-value is 0


def test_hold_out_leaves_each_barcode_out_once():
    """Everything recomputed the slow way."""
    rng = np.random.default_rng(4)
    rows = np.repeat(np.arange(4), [30, 8, 3, 1])
    counts = rng.poisson(20 * rng.lognormal(0, 1, (len(rows), 1)) * [1, 2, 1, 1, 3], (len(rows), 5)).astype(np.int32)
    counts[5] = 0  # seen in another cell type only
    samples = inputs.Samples([*"abcde"], np.array(["DNA"] * 2 + ["K562"] * 3, dtype=object), ["K562"])
    size_factors = np.array([1, 2, 1, 1, 3.0])
    matrix = np.stack([np.bincount(rows, counts[:, j], 4) for j in range(5)], axis=1)
    parts = [(rows[:20], counts[:20]), (rows[20:], counts[20:])]
    found = errors.hold_out([inputs.Barcodes([*"abcde"], parts)], matrix / size_factors, size_factors, samples, "K562")
    each, changes = counts / size_factors, []
    for oligo in range(3):
        own = each[(rows == oligo) & counts.any(axis=1)]
        dna, rna = own[:, :2].mean(axis=1), own[:, 2:].mean(axis=1)
        without = np.array([np.delete(rna, i).sum() / np.delete(dna, i).sum() / (rna.sum() / dna.sum()) for i in range(len(own))])
        changes.append(np.log2(without))
        variance = (len(own) - 1) / len(own) * np.sum((without - 1) ** 2)
        assert found.se[oligo] == pytest.approx(math.sqrt(variance) / math.log(2))
        assert (found.fall[oligo], found.rise[oligo]) == pytest.approx((min(changes[-1]), max(changes[-1])))
        worth = min(x.sum() ** 2 / (x**2).sum() for x in (dna, rna))
        assert found.df[oligo] == pytest.approx(worth - 1)
    assert found.df[3] == 0 and np.isnan([found.se[3], found.fall[3], found.rise[3]]).all()

    # the difference between two oligos: one barcode of either is left out
    first, second, single = (found[np.array([i])] for i in (0, 1, 3))
    of_two = first.minus(second)
    assert of_two.se[0] == pytest.approx(math.hypot(found.se[0], found.se[1]))
    assert min(found.df[:2]) < of_two.df[0] < found.df[:2].sum()
    for difference in (0.7, -0.4):
        left = [difference + change for change in changes[0]] + [difference - change for change in changes[1]]
        assert of_two.left_of(np.array([difference]))[0] == pytest.approx(min(left) if difference > 0 else max(left))
    assert first.minus(single).df[0] == 0 and np.isnan(first.minus(single).left_of(np.array([1.0]))[0])
    # a table without the DNA, or without a replicate, cannot tell
    assert errors.hold_out([inputs.Barcodes([*"cde"], [])], matrix, size_factors, samples, "K562") is None


def test_barcodes_that_say_nothing():
    """All RNA on one of three barcodes; two or three barcodes that agree in everything; one barcode. In the last oligo they differ a little."""
    alone, equal = [[4, 4, 0, 9], [4, 4, 0, 0], [4, 4, 0, 0]], [2, 3, 5, 6]
    oligos = [alone, [equal] * 2, [equal] * 3, [equal], [equal, [2, 3, 5, 7]]]
    counts, rows = np.concatenate([np.array(oligo) for oligo in oligos]), np.repeat(np.arange(5), [len(oligo) for oligo in oligos])
    samples = inputs.Samples([*"abcd"], np.array(["DNA"] * 2 + ["K562"] * 2, dtype=object), ["K562"])
    matrix = np.stack([np.bincount(rows, counts[:, j]) for j in range(4)], axis=1)
    found = errors.hold_out([inputs.Barcodes([*"abcd"], [(rows, counts)])], matrix, np.ones(4), samples, "K562")
    assert found.df[:4].tolist() == [0] * 4 and found.df[4] == pytest.approx(1, abs=0.01)
    lfc = np.log2(matrix[:, 2:].sum(axis=1) / matrix[:, :2].sum(axis=1))
    for values in (found.se, found.fall, found.rise, found.left_of(lfc), *found.test(lfc)):
        assert np.isnan(values).tolist() == [True] * 4 + [False]


def of_barcodes(se, df):
    return errors.Holdout(np.array([se]), np.array([df]), np.array([-se]), np.array([se]))


def test_degrees_of_freedom_of_a_difference():
    """Two barcodes that agree by chance do not make the difference to an allele with 100 barcodes certain."""
    few, many, wide = (of_barcodes(se, df) for se, df in ((0.001, 1.0), (0.1, 99.0), (1.0, 99.0)))
    assert few.minus(many).df[0] == many.minus(few).df[0] == pytest.approx(1.04, abs=0.01)
    assert many.minus(many).df[0] == pytest.approx(198)
    assert many.minus(wide).df[0] == pytest.approx(99 * 1.01**2 / 1.0001)  # hardly more than those of the large error


def test_p_values_of_the_hold_out():
    lfc = np.array([1, -1, 1, 1, np.nan, 40])
    holdout = errors.Holdout(np.array([0.5, 0.5, 0.5, np.nan, 0.5, 0.1]), np.array([300, 300, 3.5, 0, 300, 2000]), *np.zeros((2, 6)))
    p, score = holdout.test(lfc)
    expected = [2 * student.sf(2, 300), 2 * student.sf(2, 300), 2 * student.sf(2, 3.5)]
    assert p[:3] == pytest.approx(expected, rel=1e-12) and score[:3] == pytest.approx(-np.log10(expected), rel=1e-12)
    assert np.isnan(p[3:5]).all() and np.isnan(score[3:5]).all()
    assert p[5] == 0 and 1500 < score[5] < 3000


@pytest.mark.parametrize("legacy", [False, True])
def test_allele_activity(legacy):
    pairs = skew.pair_alleles(variants(("s1", "ref"), ("s1", "alt"), ("s2", "ref"), ("s2", "alt")),
                              np.array([0, 1, 2, -1]), errors=False)  # fmt: skip
    stat = np.array([-50.0, 0.5, 6.0])
    pvalue = 2 * norm.sf(abs(stat))
    table = pd.DataFrame(
        {
            "ctrl_mean": [10.0, 20.0, 30.0],
            "exp_mean": [1.0, 2.0, 3.0],
            "log2FoldChange": [0.1, 0.2, 0.3],
            "lfcSE": [1.0, 1.0, 1.0],
            "stat": stat,
            "pvalue": pvalue,
            "padj": deseq.p_adjust(pvalue),
            "score": [score_of(50), -math.log10(pvalue[1]), -math.log10(pvalue[2])],
        }
    )
    out = skew.allele_activity(pairs, table, 4, legacy)
    assert out["A_Ctrl_Mean"].tolist() == [10, 30]
    score = -np.log10(pvalue[2])
    # p = 0: the old code gave it the largest finite score
    first = score if legacy else score_of(50)
    second = {"logP": 0, "logPadj_BH": math.log10(3 / 2), "logPadj_BF": math.log10(4)}
    for column, lost in second.items():
        lost_by_first = lost if legacy or column != "logPadj_BH" else math.log10(3)
        assert out[f"A_{column}"].tolist() == pytest.approx([first - lost_by_first, score - lost], abs=1e-3)
    assert out["B_logPadj_BF"][0] == 0  # 4 x 0.6 exceeds 1
    # an oligo that was never detected
    assert out["B_logP"][1] == 0 if legacy else math.isnan(out["B_logP"][1])
    assert math.isnan(out["B_logPadj_BH"][1]) and math.isnan(out["B_log2FC"][1])


def test_an_allele_at_the_cutoff_is_active():
    scores = pd.DataFrame({"A_logPadj_BH": [2.0, 1.9, np.nan], "B_logPadj_BH": [0.0, 1.9, 2.1]})
    assert skew._active(scores, "BH", 0.01).tolist() == [True, False, True]
    assert skew._active(scores, "BH", 0.01, strict=True).tolist() == [False, False, True]  # legacy


def test_the_fold_floor_and_the_cutoff_are_asked_of_the_same_allele():
    """A variant with one significant allele and a different large allele is not active: neither allele has both."""
    alleles = pd.DataFrame({
        "A_logPadj_BH": [4.0, 4.0, 0.0, 4.0],
        "B_logPadj_BH": [0.0, 0.0, 4.0, 4.0],
        "A_log2FC": [1.5, 0.1, 1.5, np.nan],
        "B_log2FC": [1.5, 1.5, 0.1, 2.0],
    })  # fmt: skip
    assert skew._active(alleles, "BH", 0.01).tolist() == [True, True, True, True]  # no floor
    assert skew._active(alleles, "BH", 0.01, 1.0).tolist() == [True, False, False, True]


# --- allelic designs -------------------------------------------------------------------------------


def test_paired_design_matches_model_matrix():
    # model.matrix(~material + material:sample.n + material:allele) of R 4.1.2 for 3 + 3 replicates
    design, contrast = legacy_glm.skew_design(3, 3, "paired")
    expected = """
        1 0 0 0 0 0 0 0
        1 0 0 0 0 0 1 0
        1 0 1 0 0 0 0 0
        1 0 1 0 0 0 1 0
        1 0 0 0 1 0 0 0
        1 0 0 0 1 0 1 0
        1 1 0 0 0 0 0 0
        1 1 0 0 0 0 0 1
        1 1 0 1 0 0 0 0
        1 1 0 1 0 0 0 1
        1 1 0 0 0 1 0 0
        1 1 0 0 0 1 0 1"""
    assert design.tolist() == [[float(v) for v in row.split()] for row in expected.split("\n")[1:]]
    assert contrast.tolist() == [0, 0, 0, 0, 0, 0, -1, 1]
    assert np.linalg.matrix_rank(design) == 8


@pytest.mark.parametrize("name", ["interaction", "nested"])
def test_unpaired_designs_estimate_the_same_skew(name):
    design, contrast = legacy_glm.skew_design(2, 3, name)
    # log means of plasmid ref, plasmid alt, RNA ref, RNA alt; the skew is (4 - 1) - (0.5 - 0)
    means = np.array([0, 0.5] * 2 + [1, 4] * 3)
    beta = np.linalg.lstsq(design, means, rcond=None)[0]
    assert contrast @ beta == pytest.approx(2.5)


def test_paired_design_needs_equal_replicates():
    with pytest.raises(ValueError, match="2 plasmid and 3 RNA"):
        legacy_glm.skew_design(2, 3, "paired")


def test_paired_legacy_replicates():
    """The poorest replicates are dropped. An error: of the plasmid, it was the first ones, whatever their barcodes."""
    detected = np.array([50, 20, 90, 5, 5, 5, 7, 3])
    dna, rna, dropped = legacy_glm.paired_replicates(SAMPLES, "HepG2", detected, errors=True)
    assert (dna.tolist(), rna.tolist(), dropped) == ([1, 2], [6, 7], ["p1"])
    dna, rna, dropped = legacy_glm.paired_replicates(SAMPLES, "HepG2", detected)
    assert (dna.tolist(), rna.tolist(), dropped) == ([0, 2], [6, 7], ["p2"])
    more_rna = inputs.Samples(SAMPLES.names, np.array(["DNA"] * 2 + ["K562"] * 6, dtype=object), ["K562"])
    dna, rna, dropped = legacy_glm.paired_replicates(more_rna, "K562", detected)
    assert (dna.tolist(), rna.tolist(), dropped) == ([0, 1], [2, 6], ["h2", "k1", "k2", "k3"])
    assert legacy_glm.paired_replicates(SAMPLES, "K562", None)[2] == []
    with pytest.raises(ValueError, match="2 and 6 given.*pass the barcode-level .count table"):
        legacy_glm.paired_replicates(more_rna, "K562", None)


# --- output, figures and command line ---------------------------------------------------------------


def test_legacy_bed_table():
    row = {"ID": "o1", "chr": 1, "strand": "rev", "project": "T2D", "log2FoldChange": 1.5, "ctrl_mean": 2.0,
           "exp_mean": 4.0, "pvalue": 0.01, "padj": 0.1, "lfcSE": 0.2}  # fmt: skip
    bed = pipeline.legacy_bed_table(pd.DataFrame([row, {**row, "strand": None, "pvalue": np.nan}]))
    assert bed.columns.tolist() == ["chr", "start", "stop", "id", "score", "strand", "log2fc", "input-count",
                                    "output-count", "log10pval", "log10fdr", "lfc-se", "project"]  # fmt: skip
    assert bed.iloc[0].tolist() == [1, "", "", "o1", ".", "-", 1.5, 2.0, 4.0, 2.0, 1.0, 0.2, "T2D"]
    assert pd.isna(bed["strand"][1]) and pd.isna(bed["log10pval"][1])
    with_span = pipeline.legacy_bed_table(pd.DataFrame([{**row, "start": 5, "stop": 9}]))
    assert with_span[["start", "stop"]].iloc[0].tolist() == [5, 9]


def test_bed_table_can_be_read_by_genome_browsers():
    columns = ["ID", "chr", "pos", "ref_allele", "strand", "pvalue"]
    rows = [("o1", 2, 101, "A", "fwd", 0.01), ("o2", "X", 7, "CAT", "rev", 0.0), ("control", "NA", "NA", "NA", "fwd", 1.0),
            ("o3", 2, 50, "NA", None, np.nan), ("o4", "chr1", 9, "-", "fwd", 1e-9)]  # fmt: skip
    table = pd.DataFrame(rows, columns=columns).assign(
        project="T2D", log2FoldChange=1.5, ctrl_mean=2.0, exp_mean=4.0, score=[2, 349.14, 0, np.nan, 9], lfcSE=0.2)  # fmt: skip
    bed = pipeline.bed_table(table, pipeline.scores_of(table))
    assert bed.columns[0] == "#chr"  # a header that is a comment
    assert bed.iloc[:, :6].values.tolist() == [
        ["chr1", 8, 9, "o4", ".", "+"], ["chr2", 49, 50, "o3", ".", "."], ["chr2", 100, 101, "o1", ".", "+"],
        ["chrX", 6, 9, "o2", ".", "-"]]  # fmt: skip
    assert bed.set_index("id")["minus-log10pval"].drop("o3").round(2).to_dict() == {"o4": 9, "o1": 2, "o2": 349.14}
    oligos = pipeline.bed_table(table.assign(start=5, stop=205), pipeline.scores_of(table))
    assert (oligos["start"] == 5).all() and (oligos["stop"] == 205).all()


def test_bed_table_preserves_controls_from_read_attributes(tmp_path):
    """read_attributes converts 'NA' to None (v2) or nullable boolean/Int64 (legacy); controls must stay in the BED."""
    rows = [
        ("ctrl1", "3:100:NA:NA", "3", "100", "NA", "NA", "NA", "NA", "fwd", "negCtrl"),
        ("nochr", "NA:100:NA:NA", "NA", "100", "NA", "NA", "NA", "NA", "fwd", "negCtrl"),
        ("var1", "1:50:AT:A", "1", "50", "AT", "A", "ref", "center", "", "GWAS"),
    ]
    path = write(tmp_path / "attrs.tsv", HEADER, *rows)
    attrs = inputs.read_attributes(path, "negCtrl", "expCtrl", "LIB", False, False)
    table = attrs.assign(log2FoldChange=0.5, ctrl_mean=10.0, exp_mean=15.0, pvalue=0.01, score=2.0, lfcSE=0.1)
    bed = pipeline.bed_table(table, pipeline.scores_of(table))
    assert bed[["#chr", "start", "stop", "id", "strand"]].values.tolist() == [
        ["chr1", 49, 51, "var1", "."],
        ["chr3", 99, 100, "ctrl1", "+"],
    ]
    # Legacy type.convert turns all-NA ref_allele/strand into pandas nullable boolean and numeric chr into Int64
    all_na_rows = [
        ("o1", "1:100:NA:NA", "1", "100", "NA", "NA", "NA", "NA", "NA", "negCtrl"),
        ("o2", "2:200:NA:NA", "2", "200", "NA", "NA", "NA", "NA", "NA", "GWAS"),
    ]
    legacy_attrs = inputs.read_attributes(write(tmp_path / "legacy.tsv", HEADER, *all_na_rows), "negCtrl", "expCtrl", "LIB", True, False)
    assert str(legacy_attrs["ref_allele"].dtype) == "boolean"
    legacy_table = legacy_attrs.assign(log2FoldChange=0.5, ctrl_mean=10.0, exp_mean=15.0, pvalue=0.01, score=2.0, lfcSE=0.1)
    legacy_bed = pipeline.bed_table(legacy_table, pipeline.scores_of(legacy_table))
    assert legacy_bed[["#chr", "start", "stop", "id", "strand"]].values.tolist() == [
        ["chr1", 99, 100, "o1", "."],
        ["chr2", 199, 200, "o2", "."],
    ]


def test_model_json_sanitizes_non_finite_values(tmp_path, monkeypatch):
    """Non-finite floats in model.json (e.g. NaN/Inf offsets) become null instead of raising."""
    real_normalize = pipeline.normalize

    def normalize_with_nan(*args, **kwargs):
        norm = real_normalize(*args, **kwargs)
        first = next(iter(norm.offsets))
        norm.offsets[first] = float("nan")
        norm.baseline[0] = float("inf")
        return norm

    monkeypatch.setattr(pipeline, "normalize", normalize_with_nan)
    counts = pd.DataFrame({
        "Barcode": [f"BC{i:03d}" for i in range(12)],
        "Oligo": ["o1", "o1", "o2", "o2", "o3", "o3", "n1", "n1", "n2", "n2", "n3", "n3"],
        "dna1": [50] * 12, "dna2": [55] * 12, "k1": [60] * 12, "k2": [65] * 12,
    })
    counts.to_csv(tmp_path / "counts.tsv", sep="\t", index=False)
    (tmp_path / "cond.txt").write_text("dna1\tDNA\ndna2\tDNA\nk1\tK562\nk2\tK562\n")
    attrs = write(tmp_path / "attrs.tsv", HEADER, *[
        (name, f"1:{100 + i}:NA:NA", "1", str(100 + i), "NA", "NA", "NA", "NA", "fwd", "negCtrl" if name.startswith("n") else "GWAS")
        for i, name in enumerate(["o1", "o2", "o3", "n1", "n2", "n3"])
    ])
    pipeline.run_model(
        counts=[tmp_path / "counts.tsv"],
        attributes=attrs,
        condition=tmp_path / "cond.txt",
        library="LIB",
        outdir=tmp_path / "out",
        neg_ctrl="negCtrl",
        pos_ctrl="expCtrl",
        options=presets.options("v2", "model", glm=False),
        preset="v2",
        date="20000101",
        plots=False,
    )
    written = json.loads((tmp_path / "out" / "LIB.model.json").read_text())
    assert written["normalization_offsets"]["K562"] is None
    assert written["samples"][0]["median_ratio_size_factor"] is None


def drawn(ax) -> np.ndarray:
    """The points in a panel, by the coordinates at which they are shown."""
    return np.concatenate([c.get_offsets() for c in ax.collections if len(c.get_offsets())])


def legend(ax) -> list[str]:
    return [text.get_text() for text in ax.get_legend().get_texts()]


def test_skew_plot_shows_every_tested_variant():
    rng = np.random.default_rng(1)
    table = pd.DataFrame({"Log2Skew": rng.normal(0, 1, 3000), "Skew_logP": rng.exponential(2, 3000)})
    table["Skew_logFDR_act"] = 0.0
    table.loc[0] = [2.0, np.inf, np.inf]  # p-value 0
    table.loc[1] = [-28.0, 5.0, 3.0]  # an estimate that did not converge
    table.loc[2] = [np.nan, np.nan, np.nan]
    ax = plots.skew_plot(table, "K562").axes[0]
    points, (left, right), (bottom, top) = drawn(ax), ax.get_xlim(), ax.get_ylim()
    assert len(points) == 2999
    assert (points[:, 0] >= left).all() and (points[:, 0] <= right).all()
    assert (points[:, 1] >= bottom).all() and (points[:, 1] <= top).all()
    assert right < 6  # the outlier does not decide the scale
    assert legend(ax)[:2] == ["Not significant (2,997)", "emVar (2)"]


def test_figures_show_what_the_barcodes_do_not_support():
    """Of ten results, four have no support, of one of them nothing is known."""
    n, held_out = 300, np.r_[np.full(6, 0.001), 0.2, 0.5, 0.9, np.nan]
    skewed = pd.DataFrame({"Log2Skew": np.linspace(-1, 1, n), "Skew_logP": np.linspace(5, 0, n), "Skew_logFDR_act": 0.0, "Skew_logFDR_holdout": 0.0})
    skewed.loc[:9, "Skew_logFDR_act"], skewed.loc[:9, "Skew_logFDR_holdout"] = 3.0, -np.log10(held_out)
    assert legend(plots.skew_plot(skewed, "K562").axes[0])[:3] == ["Not significant (290)", "emVar, replicate-only (4)", "emVar, barcode-supported (6)"]
    activity = pd.DataFrame({"ctrl_mean": 10.0, "log2FoldChange": np.linspace(-1, 1, n), "ctrl_exp": "x", "padj": 1.0, "padj_holdout": 1.0})
    activity.loc[:9, "padj"], activity.loc[:9, "padj_holdout"] = 0.001, held_out
    left = plots.activity_plot(activity, activity["padj"] <= 0.01, "K562", 0.01, "n", "p").axes[0]
    assert legend(left) == ["Inactive (290)", "Active, barcode-supported (6)", "Active, replicate-only (4)"]


def test_activity_plot_says_what_it_leaves_out():
    table = pd.DataFrame({"ctrl_mean": [0, 0, 1, 10, 100], "log2FoldChange": [5, np.nan, 0, 1, 2],
                          "ctrl_exp": list("nnnpt"), "padj": [0.001, np.nan, 0.5, 0.01, 0.001]})  # fmt: skip
    left, right = plots.activity_plot(table, table["padj"] <= 0.01, "K562", 0.01, "n", "p").axes
    assert len(drawn(left)) == len(drawn(right)) == 3
    assert legend(left) == ["Inactive (1)", "Active (2)"]
    assert legend(right) == ["Other (1)", "Negative: n (1)", "Positive: p (1)"]
    assert any("1 with 0 DNA omitted" in text.get_text() for text in left.texts)


def test_every_preset_option_can_be_set_on_the_command_line(monkeypatch, tmp_path):
    """Each option of the preset, set to something else, must reach the model."""
    chosen = {"method": "ro", "cutoff": 0.05, "correction": "BF", "activity_fold": 2.0, "ttest": False, "glm": False,
              "glm_design": "nested", "paired": False, "glm_suffix": "a", "ttest_suffix": "b", "legacy_method": True}  # fmt: skip
    default = presets.options("v2", "model")
    assert default.pop("reproduce_errors") is False  # needs a preset with errors
    assert chosen.keys() == default.keys() and not chosen.items() & default.items()
    received = {}
    monkeypatch.setattr(pipeline, "run_model", lambda **arguments: received.update(arguments))
    file = str(write(tmp_path / "file", ("x",)))
    for name, value in chosen.items():
        flag = name.replace("_", "-")
        switch = ["--unpaired"] if name == "paired" else [f"--{flag}" if value else f"--no-{flag}"]
        option = switch if isinstance(value, bool) else [f"--{flag}", str(value)]
        also = {"paired": False} if name == "glm_design" else {}  # the other designs are unpaired
        option += ["--unpaired"] * bool(also)
        result = CliRunner().invoke(model, ["--counts", file, "--attributes", file, "--condition", file, "--id", "LIB",
                                            "--outdir", str(tmp_path), *option])  # fmt: skip
        assert result.exit_code == 0, result.output
        assert received["options"] == {**default, name: value, **also, "reproduce_errors": False}


@pytest.mark.parametrize(
    ("arguments", "message"),
    [
        (["--exclude", "K562,Jurkat"], "--exclude: unknown cell type(s) Jurkat"),
        (["--exclude", "K562"], "leaves no cell type"),
        (["--normalization-offsets", "Jurkat=1.1"], "--normalization-offsets: unknown cell type(s) Jurkat"),
        (["--normalization-offsets", "K562=-1"], "factors must be positive: K562=-1.0"),
        (["--normalization-offsets", "K562=1.1", "--method", "nc"], "which method 'nc' does not use"),
        (["--normalization-offsets", "K562"], "'K562' is not of the form CELL=FACTOR"),
        (["--normalization-offsets", "K562=x"], "'K562=x' is not of the form CELL=FACTOR"),
        (["--date", "2022-12-20"], "'2022-12-20' is not of the form YYYYMMDD"),
        (["--preset", "encode-1999"], "unknown preset 'encode-1999'"),
        (["--reproduce-errors"], "reproduce_errors needs the preset of an earlier release: mprasuite-dev"),
        (["--reproduce-errors", "--preset", "ENCSR274WZF", "--no-legacy-method"], "reproduce_errors needs legacy_method"),
        (["--method", "nc"], "no oligo with counts has project 'negCtrl'"),
        (["--glm-design", "nested"], "nested is for the unpaired model: add --unpaired"),
        (["--glm-design", "paired", "--unpaired"], "--unpaired contradicts the design 'paired'"),
        (["--glm-suffix", "a/b"], "'a/b' may contain only letters"),
        (["--unpaired", "--glm-suffix", "same", "--ttest-suffix", "same"], "both have the suffix 'same'"),
        (["--glm-suffix", "x", "--ttest-suffix", "x_paired"], "both have the suffix 'x_paired'"),
    ],
)
def test_command_line_errors(tmp_path, arguments, message):
    counts = write(tmp_path / "counts", ("Oligo", "p1", "p2", "k1", "k2"), ("o0", 1, 2, 3, 4))
    condition = write(tmp_path / "condition", ("p1", "DNA"), ("p2", "DNA"), ("k1", "K562"), ("k2", "K562"))
    table = write(tmp_path / "attributes", HEADER, ("o0", "s0", 1, 1, "A", "G", "ref", "center", "fwd", "T2D"))
    result = CliRunner().invoke(model, [
        "--counts", str(counts), "--attributes", str(table), "--condition", str(condition), "--id", "LIB",
        "--outdir", str(tmp_path / "out"), *arguments])  # fmt: skip
    assert result.exit_code != 0
    assert message in " ".join(result.output.split())
    assert not (tmp_path / "out").exists()  # nothing is written before the input has been checked
