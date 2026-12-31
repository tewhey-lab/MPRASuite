"""The tools of the comparison with other methods: are the known answers right, and are the scores?"""

import json
import sys
from argparse import Namespace
from dataclasses import replace
from pathlib import Path

import numpy as np
import pandas as pd
import pytest
from matplotlib.colors import to_hex

HERE = Path(__file__).parent
sys.path.insert(0, str(HERE))

import datasets
import pipeline
import results
import run_methods
from score import direction, enrichment, repeats, score


@pytest.fixture(scope="module")
def excerpt(tmp_path_factory):
    condition = tmp_path_factory.mktemp("excerpt") / "condition.txt"
    replicates = pd.read_csv(HERE / "excerpt.counts.tsv.gz", sep="\t", nrows=0).columns[2:]
    condition.write_text("".join(f"{r}\t{'DNA' if r.startswith('plasmid') else 'K562'}\n" for r in replicates))
    return datasets.read(HERE / "excerpt.counts.tsv.gz", condition, "K562")


def test_two_halves_of_an_oligo_differ_as_planted(excerpt):
    library = datasets.with_skew(np.random.default_rng(3), excerpt, share=0.5)
    reads, skew = library.reads, library.truth
    sizes = np.bincount(reads.oligo)
    assert np.abs(sizes[::2] - sizes[1::2]).max() <= 1 and sizes.min() >= 10
    # nothing is lost but the RNA reads of the lower alleles
    before, after = (r.counts[:, ~r.rna].sum() for r in (excerpt, reads))
    assert after == before  # every oligo of the excerpt has enough barcodes
    dna, rna = reads.by_oligo(~reads.rna), reads.by_oligo(reads.rna)
    found = np.log2(rna / dna)[1::2] - np.log2(rna / dna)[::2]
    assert (skew != 0).mean() == pytest.approx(0.5, abs=0.07)
    for size in (-2, -1, 0, 1, 2):
        assert np.median(found[skew == size]) == pytest.approx(size, abs=0.15), size


def test_part_of_a_large_library(excerpt):
    library = datasets.with_skew(np.random.default_rng(3), excerpt, most=50)
    sizes = np.bincount(library.reads.oligo)
    assert len(library.truth) == 50 and len(sizes) == 100 and np.abs(sizes[::2] - sizes[1::2]).max() <= 1
    # whole oligos of the library, picked anywhere in it
    assert set(sizes[::2] + sizes[1::2]) <= set(np.bincount(excerpt.oligo))
    whole = datasets.with_skew(np.random.default_rng(3), excerpt, most=10**6).truth
    assert len(whole) > 400 and np.array_equal(whole, datasets.with_skew(np.random.default_rng(3), excerpt).truth)


def test_reads_are_taken_at_random_from_one_allele(excerpt):
    library = datasets.with_skew(np.random.default_rng(4), excerpt, share=1.0)
    rna = library.reads.by_oligo(library.reads.rna)
    # the higher allele keeps all its reads: the two together have as many as before, less what the lower one lost
    lost = excerpt.counts[:, excerpt.rna].sum() - rna.sum()
    lower = np.where(library.truth < 0, rna[1::2], rna[::2])
    assert lost == pytest.approx((lower * (2 ** np.abs(library.truth) - 1)).sum(), rel=0.03)


def test_new_oligos_are_active_as_planted(excerpt):
    library = datasets.with_activity(np.random.default_rng(5), excerpt, share=0.5)
    reads, activity = library.reads, library.truth
    rna, dna = reads.by_oligo(reads.rna), reads.by_oligo(~reads.rna)
    ratio = np.log2(rna / dna)
    ratio -= np.median(ratio[activity == 0])
    for size in (-1, 0.5, 1, 2):
        assert np.median(ratio[activity == size]) == pytest.approx(size, abs=0.15), size
    assert not (library.control & (activity != 0)).any() and library.control.sum() >= 3
    # inactive oligos have as many reads for each barcode as in the experiment, active ones fewer plasmid reads, the others fewer RNA reads
    inactive = datasets.inactive_oligos(excerpt)
    barcodes = np.bincount(excerpt.oligo)[inactive].sum()
    for reads_of, material, less in ((rna, excerpt.rna, activity < 0), (dna, ~excerpt.rna, activity > 0)):
        each = reads_of / np.bincount(reads.oligo)
        before = excerpt.by_oligo(material)[inactive].sum() / barcodes
        assert each[activity == 0].mean() == pytest.approx(before, rel=0.1) and each[less].mean() < 0.85 * before


def test_barcodes_shuffled_between_the_alleles(tmp_path):
    """Two variants share the reference oligo b. The oligo x is in no variant, and a barcode without reads is left out."""
    names = ["(a;a2)"] * 30 + ["A"] * 10 + ["b"] * 20 + ["B1"] * 20 + ["B2"] * 5 + ["x"] * 15 + ["b"]
    table = pd.DataFrame({"Barcode": [f"BC{i}" for i in range(101)], "Oligo": names, "plasmid_r1": np.r_[np.arange(1, 101), 0], "k562_r1": np.r_[np.arange(100) * 7, 0]})
    table.to_csv(tmp_path / "counts.tsv", sep="\t", index=False)
    pairs = [("b", "B1"), ("(a;a2)", "A"), ("b", "B2"), ("b", "B1")]
    new = datasets.shuffled(np.random.default_rng(1), tmp_path / "counts.tsv", pairs)
    assert new.columns.tolist() == table.columns.tolist() and new["Barcode"].is_unique
    assert new.iloc[:, 2:].equals(table.iloc[:100, 2:])  # the reads of a barcode stay together
    assert new["Oligo"].value_counts().to_dict() == {"(a;a2)": 30, "b": 20, "B1": 20, "x": 15, "A": 10, "B2": 5}
    for group, place in ((["(a;a2)", "A"], slice(0, 40)), (["b", "B1", "B2"], slice(40, 85)), (["x"], slice(85, 100))):
        assert set(new["Oligo"][place]) == set(group)
    moved = (new["Oligo"] != table["Oligo"][:100]).mean()
    assert 0.3 < moved < 0.6


def test_oligos_of_the_variants_by_their_names_in_the_counts(tmp_path):
    attributes = pd.DataFrame({"ID": ["v1R", "v1A", "v2R", "v2A", "v3R", "v3A"], "SNP": ["v1", "v1", "v2", "v2", "v3", "v3"], "allele": ["ref", "alt"] * 3,
                               "window": "c", "strand": "fwd", "haplotype": "ref", "chr": "1", "pos": "1", "ref_allele": "A", "alt_allele": "G"})  # fmt: skip
    pd.DataFrame({"Barcode": [*"abc"], "Oligo": ["(v1R;v2R)", "v2A", "v1A"], "r": 1}).to_csv(tmp_path / "counts.tsv", sep="\t", index=False)
    assert sorted(run_methods.pairs_of(attributes, tmp_path / "counts.tsv")) == [("(v1R;v2R)", "v1A"), ("(v1R;v2R)", "v2A")]  # v3 has no counts


def skews(names, holdout, **columns):
    """Of version 2 and mpralm: {what: (values of the first, of the second)}, and p-value and FDR of the hold-out."""
    frames = {what: pd.DataFrame({run_methods.V2: first, "mpralm": second}, names) for what, (first, second) in columns.items()}
    empty = pd.DataFrame(index=names)
    return run_methods.Skews(frames["fdr"], frames["p"], frames.get("log2", empty), pd.DataFrame(dict(zip(("p", "fdr"), holdout)), names), frames.get("alleles", empty))


def test_calls_without_any_skew(monkeypatch):
    """In the library, version 2 calls a, b and c up to a p-value of 0.03, and the hold-out supports a and b, up to one of 0.02. mpralm calls a only."""
    v2, none = run_methods.V2, np.nan
    real = skews([*"abcde"], ([0.001, 0.02, 0.4, 0.01, 0.5], [0.01, 0.1, 0.6, 0.09, 0.7]),
                 fdr=([0.01, 0.05, 0.1, 0.5, none], [0.01, 0.4, 0.5, 0.6, none]), p=([0.001, 0.01, 0.03, 0.2, 1e-9], [0.001, 0.04, 0.3, 0.4, 1e-9]))  # fmt: skip
    # without skew: the first is as significant in both, the second only by the replicates, the third only by the hold-out, the fourth has no active allele
    shuffled = skews([*"abcd"], ([0.02, 0.3, 0.001, 0.001], [1.0] * 4),
                     fdr=([0.9, 0.9, 0.9, none], [0.9, 0.9, 0.9, none]), p=([0.03, 0.02, 0.04, 0.001], [0.03, 0.02, 0.2, 0.001]))  # fmt: skip
    monkeypatch.setattr(run_methods, "skews_of", lambda a, library, cell: {"LIB-K562": real, "shuffled-K562": shuffled}[library])
    # lists of two: p-values up to 0.01 with version 2, 0.02 with the support of the barcodes (the larger one of the two), and 0.04 with mpralm
    assert run_methods.without_skew(Namespace(library="LIB", outdir=None), "K562") == {
        v2: {"called": 3, "without skew": 2, "in equal lists": 0}, run_methods.SUPPORTED: {"called": 2, "without skew": 1, "in equal lists": 0},
        "mpralm": {"called": 1, "without skew": 0, "in equal lists": 2}}  # fmt: skip


def test_what_is_judged_by_genetics():
    v2, supported, unsupported, nobody, names, none = run_methods.V2, run_methods.SUPPORTED, run_methods.UNSUPPORTED, run_methods.NOBODY, [*"abcd"], np.nan
    found = skews(names, ([0.002, 0.4, 0.001, 0.5], [0.01, 0.6, 0.01, 0.7]), fdr=([0.01, 0.05, 0.3, none], [none, 0.02, 0.2, 0.04]), p=([0.001, 0.01, 0.2, 1e-9], [0.03, 0.02, 0.9, 1e-4]),
                  log2=([1.0, -2.0, 3.0, 4.0], [1.5, -2.5, 3.5, 4.5]))  # fmt: skip
    found = replace(found, alleles=pd.DataFrame({"activity": [5.0, 1.0, 1.1, none], "plasmid": [10.0, 99.0, 98.0, 0.0]}, names))
    calls = run_methods.Calls.of(found.called(), found, pd.Series(["s1", "s1", "s2", "s3"], names), "K562")
    assert [*calls.called] == [v2, supported, unsupported, "mpralm", nobody]
    assert calls.called.T.to_numpy().tolist() == [[True, True, False, False], [True, False, False, False], [False, True, False, False], [False, True, False, True], [False, False, True, False]]
    assert calls.rank.T.to_numpy().tolist() == [[0.001, 0.01, 0.2, 2], [0.002, 0.4, 0.2, 2], [2, 0.02, 0.9, 1e-4]]  # the last ones have no active allele
    assert all((calls.skew[name] == found.log2["mpralm" if name == "mpralm" else v2]).all() for name in calls.called)
    assert calls.variant.tolist() == ["s1", "s1", "s2", "s3"] and calls.strata.iloc[:3].nunique() == 3 and calls.strata[:3].str.startswith("K562 ").all()
    both = run_methods.Calls.together([calls, calls])
    assert len(both.called) == len(both.strata) == 8 and both.variant.tolist() == [*calls.variant, *calls.variant] and [*both.called.index] == [*range(8)]


def test_table_of_pip_must_fit_the_library(tmp_path):
    """Otherwise the run would end after hours, with nothing."""
    def variants(text):
        (tmp_path / "pip.tsv").write_text(text)
        return run_methods.library_variants(Namespace(pip=tmp_path / "pip.tsv", attributes=HERE / "excerpt.attributes.tsv.gz", neg_ctrl="Ctrl_neg"))

    name = run_methods.read_library_attributes(HERE / "excerpt.attributes.tsv.gz", "Ctrl_neg")["SNP"].drop_duplicates().iloc[0]
    assert name in set(variants(f"SNP\tPIP\n{name}\t0.4\n"))
    for text, message in ((f"SNP\tPIP\nchr{name}\t0.4\n", "no variant of the library has a PIP of 0.1 or more.*look like chr"), (f"SNP\tPIP\n{name}\t0.04\n", "no variant of the library"),
                          (f"SNP\tpip\n{name}\t0.4\n", "has no column PIP")):  # fmt: skip
        with pytest.raises(SystemExit, match=message):
            variants(text)


def test_fewer_replicates(excerpt):
    few = excerpt.first(2)
    assert few.replicates == ["plasmid_r1", "plasmid_r2", "k562_r1", "k562_r2"] and few.rna.tolist() == [False, False, True, True]
    assert (few.counts == excerpt.counts[:, [excerpt.replicates.index(name) for name in few.replicates]]).all()


def test_libraries_can_be_read_by_the_pipeline(excerpt, tmp_path):
    for make, tests in ((datasets.with_skew, "allele"), (datasets.with_activity, "project")):
        library = make(np.random.default_rng(6), excerpt)
        datasets.write(library, tmp_path / library.kind, "K562", "Ctrl_neg")
        folder = tmp_path / library.kind
        truth, attributes = (pd.read_csv(folder / name, sep="\t", keep_default_na=False) for name in ("truth.tsv", "attributes.tsv"))
        assert truth["truth"].tolist() == library.truth.tolist() and set(truth["ID"]) <= set(attributes["ID"])
        assert attributes[tests].nunique() == 2
        counts = pd.read_csv(folder / "counts.tsv.gz", sep="\t")
        assert set(counts["Oligo"]) <= set(attributes["ID"]) and counts["Barcode"].is_unique
        assert counts.iloc[:, 2:].sum().tolist() == library.reads.counts.sum(axis=0).tolist()
        assert len((folder / "condition.txt").read_text().splitlines()) == 10


def test_the_same_library_is_not_written_again(excerpt, tmp_path):
    """Nextflow and snakemake would take it for a new one and repeat everything."""
    times = []
    for seed in (6, 6, 7):
        datasets.write(datasets.with_skew(np.random.default_rng(seed), excerpt), tmp_path, "K562", "Ctrl_neg")
        times.append({path.name: path.stat().st_mtime_ns for path in tmp_path.iterdir()})
    assert times[0] == times[1] and len(times[0]) == 4
    assert {name for name in times[1] if times[2][name] != times[1][name]} == {"counts.tsv.gz", "truth.tsv"}


def test_scores():
    """Five variants without skew and five with one of 1. At an FDR of 10%, a to f are called: a and b falsely, f in the wrong direction."""
    truth = pd.Series([0.0] * 5 + [1.0] * 5, index=list("abxyzcdefg"))
    p = pd.Series({"a": 0.001, "b": 0.04, "x": 0.5, "y": 0.6, "z": 0.9, "c": 1e-5, "d": 1e-6, "e": 0.002, "f": 0.003, "g": 0.7})
    estimate = pd.Series({"a": 0.4, "b": 0.4, "x": 0, "y": 0, "z": 0, "c": 1.2, "d": 1, "e": 1, "f": -1, "g": 0.3})
    result = pd.DataFrame({"estimate": estimate, "se": 0.2, "pvalue": p}).loc[truth.index[::-1]]
    result.loc["unknown"] = [9, 9, 1e-9]
    found = score(result, truth)
    assert found["tested"] == 10 and found["p_below_0.05_without_effect"] == 0.4
    assert found["calls"] == {"0.1": 6, "0.01": 5} and found["false_calls"] == {"0.1": 0.5, "0.01": 0.4}
    assert found["found"] == {"1.0": 0.6}
    # by p-value: d and c, then a, which is false
    assert found["found_with_5%_false"] == 0.4
    assert found["slope"] == pytest.approx(0.5 - 0.16)
    # within 1.96 standard errors: x, y, z, c, d, e
    assert found["95%_interval_holds"] == 0.6
    assert found["median_without_effect"] == 0
    # only what the hold-out calls, too: of the calls, a and d are not, so that b, c, e and f are left
    holdout = p.where(~p.index.isin(["a", "d"]), 0.9) - 0.01 * (p.index == "b")
    filtered = score(result.assign(pvalue_holdout=holdout, se_holdout=0.25), truth)
    assert filtered["calls"]["0.1"] == 4 and filtered["false_calls"]["0.1"] == 0.5 and filtered["found"] == {"1.0": 0.4}
    assert filtered["found_with_5%_false"] == 0.4  # c and e, then f
    # p-values and intervals are those of the hold-out: only b is below 0.05, and with the larger error a and b hold the truth as well
    assert filtered["p_below_0.05_without_effect"] == 0.2 and filtered["95%_interval_holds"] == 0.8
    # nothing is known about the barcodes of c
    assert score(result.assign(pvalue_holdout=holdout.drop("c"), se_holdout=0.25), truth)["calls"]["0.1"] == 3
    # A fold floor is part of the rule a method is shipped with, so it belongs in the three measures about calling.
    # a and b are called on a change of 0.4, so a floor of one doubling drops both, and with them two of the three
    # false calls. Everything that is not about calling must be the number it was.
    floored = score(result, truth, fold=1.0)
    assert floored["calls"] == {"0.1": 4, "0.01": 4} and floored["false_calls"] == {"0.1": 0.25, "0.01": 0.25}
    assert floored["found"] == {"1.0": 0.6}  # c, d and e are right and all reach the floor; f is called the wrong way
    assert {name: floored[name] for name in floored if name not in ("calls", "false_calls", "found")} == {
        name: found[name] for name in found if name not in ("calls", "false_calls", "found")
    }
    # a floor above every true effect leaves only the one oligo whose estimate overshoots it
    assert score(result, truth, fold=1.1)["calls"] == {"0.1": 1, "0.01": 1}


def test_calls_are_looked_up_in_the_other_windows():
    """Variants a, b, c and d have three, two, two windows and one. Method x calls a1, a2 and b1; y calls a1 and c1, and has a missing value."""
    ids = ["a1", "a2", "a3", "b1", "b2", "c1", "c2", "d1"]
    effects = pd.Series([1.0, 2.0, -0.5, 1.0, -1.0, 0.3, 0.2, 5.0], index=ids)
    small = {"x": {"a1", "a2", "b1", "d1"}, "y": {"a1", "c1"}}
    results = {m: pd.DataFrame({"estimate": effects * scale, "pvalue": [1e-6 if i in small[m] else 0.8 for i in ids]}, index=ids) for m, scale in (("x", 1), ("y", 0.5))}
    variant = pd.Series([i[0] for i in ids], index=ids)
    found = repeats(results, variant, like="x")
    # the others of a1 have a mean of 0.75, those of a2 0.25, of a3 1.5; b1 and b2 disagree, c1 and c2 agree; d1 has no other window
    assert found["tests"] == 7 and found["equal lists"] == {"like": "x", "length": 3}
    assert found["methods"]["x"] == {"calls": 3, "same direction": 0.6667, "same direction in equal lists": 0.6667}
    assert found["methods"]["y"]["calls"] == 2 and found["methods"]["y"]["same direction"] == 1
    # a3, b2 and c2 are called by none, and only c2 agrees with its other window
    assert found["same direction if nobody calls it"] == 0.3333
    # with a filter that a1 does not pass, y calls c1 only, and a1 is at the end of its list
    filtered = repeats(results | {"y": results["y"].assign(pvalue_holdout=[0.9 if i == "a1" else 1e-6 for i in ids])}, variant, like="y")
    assert filtered["methods"]["y"] == {"calls": 1, "same direction": 1, "same direction in equal lists": 1} and filtered["equal lists"]["length"] == 1
    results["y"].loc["c1", "pvalue"] = np.nan
    assert repeats(results, variant, like="x")["tests"] == 5  # c1 cannot be compared, and c2 has no other window then
    assert repeats(results, pd.Series(ids, index=ids), like="x") is None


def test_differences_beyond_the_tolerance():
    expected = {"a": {"calls": 100, "share": 0.31, "median": 102.0, "name": "x", "none": None}, "b": [1, 2], "equal counts": 1.0}
    assert list(run_methods.differences(expected, json.loads(json.dumps(expected)))) == []
    near = {"a": {"calls": 104, "share": 0.325, "median": 100.5, "name": "x", "none": None}, "b": [2, 3], "equal counts": 1.0}
    assert list(run_methods.differences(expected, near)) == []
    far = {"a": {"calls": 106, "share": 0.34, "median": 95.0, "name": "y", "none": 1}, "b": [1, 5], "equal counts": 0.9999}
    found = sorted(run_methods.differences(expected, far))
    assert [line.split(":")[0] for line in found] == ["/a/calls", "/a/median", "/a/name", "/a/none", "/a/share", "/b/1", "/equal counts"]
    assert list(run_methods.differences({"r": 0.99}, {"r": float("nan")})) == ["/r: expected 0.99, found nan"]
    assert list(run_methods.differences({"r": [1, 2]}, {"r": [1]})) == ["/r: expected [1, 2], found [1]"]
    assert list(run_methods.differences({"a": 1}, {"b": 1})) in (["/a: only expected", "/b: only found"], ["/b: only found", "/a: only expected"])


def test_enrichment_among_variants_with_a_high_pip():
    """100 variants with a high PIP, 20 of them above 0.5, 200 with a low one, 50 between and 30 without."""
    pip = np.r_[np.full(20, 0.8), np.full(80, 0.1), np.full(200, 0.0099), np.full(50, 0.05)]
    names = pd.Series([f"v{i}" for i in range(380)])
    called = np.r_[np.arange(100) % 2 == 0, np.arange(200) % 4 == 0, np.ones(80, bool)]  # half of the high, a quarter of the low ones
    other = np.r_[np.ones(10, bool), np.zeros(290, bool), np.ones(80, bool)]  # calls only variants above 0.5, and no low one
    more = called.copy()  # makes the same calls and ten more, five in each group
    more[[*np.flatnonzero(~called[:100])[:5], *(100 + np.flatnonzero(~called[100:300])[:5])]] = True
    calls = pd.DataFrame({"one": called, "two": other, "three": more})

    def score_of(rows, strata="all"):
        table = calls.iloc[rows].reset_index(drop=True)
        return enrichment(table, names.iloc[rows].reset_index(drop=True), pd.Series(pip, names[:350]), pd.Series(strata, table.index), like="one")

    found = score_of(np.arange(380))
    assert {level: found[level]["variants"] for level in found} == {"0.1": {"high": 100, "low": 200}, "0.5": {"high": 20, "low": 200}}  # none above 0.9
    one, two, three = (found["0.1"]["methods"][name]["as called"] for name in calls)
    assert one | {"95%": 0} == {"high": 0.5, "low": 0.25, "ratio": 2.0, "95%": 0, "to like": 1, "to like, 95%": [1, 1]}
    # the error of the logarithm of a ratio of two shares
    assert np.log(one["95%"]) == pytest.approx(np.log(2) + np.array([-1.96, 1.96]) * np.sqrt(0.5 / 0.5 / 100 + 0.75 / 0.25 / 200), abs=0.06)
    assert (two["high"], two["low"], two["ratio"], two["95%"]) == (0.1, 0, None, None) and found["0.5"]["methods"]["two"]["as called"]["high"] == 0.5
    # paired, the difference between two methods is well known
    assert three["ratio"] == 2 and three["to like"] == 1 and np.diff(np.log(three["to like, 95%"])) < 0.5 * np.diff(np.log(three["95%"]))
    # with one group for all, there is nothing to match; a second window of some variants, or of all, changes nothing, as long as it agrees with the first
    assert all(ratios["matched"] == ratios["as called"] for level in found.values() for ratios in level["methods"].values())
    assert score_of(np.r_[np.arange(380), np.arange(0, 60), np.arange(0, 60)]) == found


def test_enrichment_at_the_same_activity():
    """Nine of ten variants with a high PIP are in strong elements, and one of ten with a low one. A method that calls every second variant in strong elements and none in weak
    ones seems to prefer the former. Another one does."""
    strong = np.r_[np.arange(1000) % 10 != 0, np.arange(1000) % 10 == 0]
    high, half = np.arange(2000) < 1000, np.arange(2000) % 4 < 2
    names = pd.Series([f"v{i}" for i in range(2000)])
    calls = pd.DataFrame({"strong": strong & half, "causal": strong & np.where(high, half, np.arange(2000) % 40 == 0)})
    found = enrichment(calls, names, pd.Series(np.where(high, 0.99, 0.0), names), pd.Series(np.where(strong, "strong", "weak")), like="causal")["0.9"]["methods"]
    assert found["strong"]["as called"]["ratio"] == pytest.approx(9, abs=0.6) and found["strong"]["matched"]["ratio"] == pytest.approx(1, abs=0.07)
    assert found["causal"]["matched"]["ratio"] == pytest.approx(0.5 / 0.25, abs=0.15) and found["strong"]["matched"]["to like"] == pytest.approx(0.5, abs=0.05)
    # a group without variants of a low PIP says nothing, and is left out
    alone = pd.Series(np.where(~strong, "weak", np.where(np.arange(2000) < 500, "only high", "strong")))
    apart = enrichment(calls, names, pd.Series(np.where(high, 0.99, 0.0), names), alone, like="causal")["0.9"]["methods"]["strong"]["matched"]
    assert apart["ratio"] == pytest.approx(1, abs=0.07) and apart["95%"][0] < 1 < apart["95%"][1]


def test_direction_of_known_effects():
    """200 variants with a PIP of 0.2, 100 of 0.95 and 50 of 0.05, all with a positive effect. The first method calls every second one, and three of four of its skews are
    positive; the second calls none with a high PIP."""
    n = 350
    names = pd.Series([f"v{i}" for i in range(n)])
    pip, effect = pd.Series(np.r_[np.full(200, 0.2), np.full(100, 0.95), np.full(50, 0.05)], names), pd.Series(0.3, names)
    effect.iloc[[1, 3]] = np.nan, 0  # no effect is known, or none in either direction; neither is called
    every_second, positive = np.arange(n) % 2 == 0, np.arange(n) % 8 != 0
    calls = pd.DataFrame({"one": every_second, "two": np.r_[every_second[:200], np.zeros(150, bool)]})
    skew = pd.DataFrame({"one": np.where(positive, 0.5, -0.5), "two": np.r_[np.nan, np.nan, np.full(n - 2, 0.1)]})
    rank = pd.DataFrame({"one": np.where(positive, 0.1, 0.2)})  # its positive skews come first
    twice = lambda table: pd.concat([table, table], ignore_index=True)
    judged = lambda effect: direction(twice(calls), twice(rank), twice(skew), twice(names), pip, effect, like="two")
    found = judged(effect)
    assert list(found) == ["0.1", "0.5", "0.9"]
    counts = {(level, method): [*result["as called"].values()][:3] for level, methods in found.items() for method, result in methods.items()}
    assert counts == {("0.1", "one"): [300, 150, round(1 - 38 / 150, 3)], ("0.1", "two"): [198, 99, 1.0], ("0.5", "one"): [100, 50, 0.74], ("0.5", "two"): [0, 0, None],
                      ("0.9", "one"): [100, 50, 0.74], ("0.9", "two"): [0, 0, None]}  # fmt: skip
    # the interval is that of 50 variants, not of 100 tests
    assert found["0.9"]["one"]["as called"]["95%"] == pytest.approx(0.74 + np.array([-1.96, 1.96]) * np.sqrt(0.74 * 0.26 / 50), abs=0.02)
    # the second has 200 calls, and the first 200 of the first method are positive
    assert found["0.1"]["one"]["equal lists"]["same direction"] == 1 and "equal lists" not in found["0.1"]["two"]
    assert judged(-effect)["0.9"]["one"]["as called"]["same direction"] == 0.26
    # a variant counts once: ten more windows of one with a negative skew do not change more than its share
    more = lambda table: pd.concat([table, *([table.iloc[[200]]] * 10)], ignore_index=True)
    assert direction(more(calls), more(rank), more(skew), more(names), pip, effect, like="two")["0.9"]["one"]["as called"]["same direction"] == 0.74


def test_version_2_keeps_what_it_promises():
    """The accepted numbers themselves: whoever accepts others must not make the model worse. The p-values of the replicates promise more than they
    keep, because replicates share their barcodes; the hold-out does not."""
    known = json.loads((HERE / "expected.json").read_text())["known"]
    for kind, libraries in known.items():
        for label, found in libraries.items():
            supported = found[run_methods.SUPPORTED]
            assert supported["false_calls"]["0.1"] <= 0.1 and supported["p_below_0.05_without_effect"] <= 0.075, (kind, label)
            assert 0.92 <= supported["95%_interval_holds"] <= 0.99, (kind, label)
            assert all(0.85 <= result["slope"] <= 1.1 for result in found.values()), (kind, label)


# --- the pipeline ----------------------------------------------------------------------------------


NEXTFLOW = """\
#!/usr/bin/env python3
import json, os, pathlib, shutil, sys
pathlib.Path("calls.json").open("a").write(json.dumps({"arguments": sys.argv[1:], "mprasuite": shutil.which("mprasuite")}) + "\\n")
sys.exit("--fail" in sys.argv)
"""


def test_another_version_of_the_code_does_not_resume(tmp_path, monkeypatch):
    """Nextflow's cache does not notice a change of the source tree, nor does a conda environment that was made from it."""
    program = tmp_path / "bin/nextflow"
    program.parent.mkdir()
    program.write_text(NEXTFLOW)
    program.chmod(0o755)
    monkeypatch.setenv("PATH", str(program.parent), prepend=":")
    folder = tmp_path / "run"
    for version in ("a", "a", "b"):
        monkeypatch.setattr(pipeline, "version", lambda version=version: version)
        assert pipeline.run(folder, tmp_path / "work", ["--input", "x"], "-profile conda") == folder / "results"
    calls = [json.loads(line) for line in (folder / "calls.json").read_text().splitlines()]
    assert ["-resume" in call["arguments"] for call in calls] == [False, True, False]
    # MPRASuite is that of the source tree, whatever the profile says
    assert calls[0]["mprasuite"] == str(pipeline.ROOT / "tests/nextflow/source/mprasuite")
    assert (folder / "source.config").read_text() == "process.container = null\nprocess.conda = null\n"
    with pytest.raises(SystemExit, match=r"the pipeline failed, see .*nextflow.log"):
        pipeline.run(folder, tmp_path / "work", ["--fail"], "")


def test_version_of_the_code(tmp_path, monkeypatch):
    for name in pipeline.CODE:
        (tmp_path / name).mkdir()
    (tmp_path / "python/a.py").write_text("1")
    monkeypatch.setattr(pipeline, "ROOT", tmp_path)
    before = pipeline.version()
    (tmp_path / "python/__pycache__").mkdir()
    (tmp_path / "python/__pycache__/a.pyc").write_text("x")
    assert pipeline.version() == before
    (tmp_path / "python/a.py").write_text("2")
    assert pipeline.version() != before


def test_controls_must_have_the_right_name():
    """Without controls, MPRAnalyze and the statistics of IGVF call nothing."""
    assert run_methods.read_library_attributes(HERE / "excerpt.attributes.tsv.gz", "Ctrl_neg")["ctrl_exp"].eq("Ctrl_neg").sum() > 50
    with pytest.raises(SystemExit, match=r"no oligo in .* has the project 'negCtrl', the negative controls. The projects are .*Ctrl_neg.*--neg-ctrl"):
        run_methods.read_library_attributes(HERE / "excerpt.attributes.tsv.gz", "negCtrl")


# --- the report ------------------------------------------------------------------------------------


def rows_of(text: str, heading: str) -> list[list[str]]:
    """The cells of the table below a heading."""
    lines = text[text.index(heading) :].splitlines()[1:]
    start = next(i for i, line in enumerate(lines) if line.startswith("|"))
    table = [line for line in lines[start:]]
    return [[cell.strip() for cell in line.strip("|").split("|")] for line in table[: table.index("") if "" in table else None]]


def made_up_score(first: int) -> dict:
    """Every number is another one, so that none can stand in the wrong place."""
    n = first
    return {"tested": 1000 * n, "p_below_0.05_without_effect": n / 100, "calls": {"0.1": 100 * n, "0.01": 10 * n},
            "false_calls": {"0.1": (n + 0.1) / 100, "0.01": (n + 0.2) / 100}, "found": {"0.5": (n + 0.3) / 100, "1.0": (n + 0.4) / 100},
            "found_with_5%_false": (n + 0.5) / 100, "slope": 1 + n / 100, "95%_interval_holds": (n + 0.6) / 100}  # fmt: skip


def test_report_of_the_methods(tmp_path):
    """Every row and column of the tables that people read and copy."""
    supported = results.SUPPORTED
    pair = {"a": "one", "b": "two", "pearson_r": 0.987, "slope_b_to_a": 1.23, "called_by_both": 1111, "only_a": 22, "only_b": 33}
    window = {"tests": 9, "same direction if nobody calls it": 0.51, "equal lists": {"like": "two", "length": 7},
              "methods": {"one": {"calls": 77, "same direction": 0.9, "same direction in equal lists": 0.8},
                          "two": {"calls": 88, "same direction": 0.7, "same direction in equal lists": 0.6}}}  # fmt: skip
    summary = {"library": "LIB", "known": {"skew": {"K562": {"one": made_up_score(20), "two": made_up_score(40)}}, "activity": {"K562": {"one": made_up_score(60), "two": made_up_score(80)}}},
               "fdr": {"activity": 0.01, "skew": 0.1}, "agreement": {"K562": {"activity": {"pairs": [pair]}}}, "windows": {"K562": window, "HepG2": None},
               "emvars": {"K562": {"two": {"called": 1234, "supported": 600}}, "HepG2": {"two": {"called": 5, "supported": 0}}},
               "without skew": {"K562": {"two": {"called": 1234, "without skew": 617, "in equal lists": 90}, supported: {"called": 600, "without skew": 60, "in equal lists": 54}},
                                "HepG2": {"two": {"called": 0, "without skew": 0, "in equal lists": 0}, supported: {"called": 0, "without skew": 0, "in equal lists": 0}}}}  # fmt: skip
    enriched = {"high": 0.2, "low": 0.1, "ratio": 2.0, "95%": [1.5, 2.6], "to like": 1.0, "to like, 95%": [1.0, 1.0]}
    levels = {level: {"variants": {"high": 5, "low": 6}, "like": "two", "methods": {"two": dict.fromkeys(("as called", "matched", "without skew"), enriched)}} for level in ("0.1", "0.5")}
    results.write(summary | {"pip": {results.TOGETHER: levels}}, tmp_path)
    text = (tmp_path / "RESULTS.md").read_text()
    assert "## Are variants with a high PIP" in text and "known effect" not in text and (tmp_path / "genetics.png").exists()
    share = {"calls": 9, "variants": 8, "same direction": 0.7, "95%": [0.6, 0.8]}
    results.write(summary | {"pip": {results.TOGETHER: levels}, "direction": {results.TOGETHER: {"0.5": {"two": {"as called": share, "equal lists": share}}}}}, tmp_path)
    assert "## Do the skews have the direction" in (tmp_path / "RESULTS.md").read_text()
    results.write(summary, tmp_path)
    text = (tmp_path / "RESULTS.md").read_text()
    assert "PIP" not in text
    assert rows_of(text, "### Allelic skew, K562") == [
        ["", "one", "two"], ["---"] * 3, ["tested", "20,000", "40,000"], ["p < 0.05 without any effect, should be 5%", "20.0%", "40.0%"],
        ["called at an FDR of 10%", "2,000", "4,000"], ["**of these, false**, should be at most 10%", "**20.1%**", "**40.1%**"],
        ["false at an FDR of 1%", "20.2%", "40.2%"], ["found, of true effects of 0.5 (log2)", "20.3%", "40.3%"], ["found, of true effects of 1.0 (log2)", "20.4%", "40.4%"],
        ["found, of all, if each list ends where 5% of it are false", "20.5%", "40.5%"], ["estimated effect / true effect", "1.20", "1.40"],
        ["95% interval holds the truth", "20.6%", "40.6%"]]  # fmt: skip
    assert rows_of(text, "### Activity, K562")[2] == ["tested", "60,000", "80,000"]
    assert rows_of(text, "## Agreement on the library as it is") == [
        ["cell type", "question", "FDR", "methods", "correlation", "ratio of effects", "called by both", "only by the first", "only by the second"], ["---"] * 9,
        ["K562", "activity", "1%", "one, two", "0.987", "1.23", "1,111", "22", "33"]]  # fmt: skip
    assert rows_of(text, "## emVars called per method") == [["cell type", "two"], ["---"] * 2, ["K562", "1,234 (600)"], ["HepG2", "5 (0)"]]
    assert rows_of(text, "## Null calls under shuffled barcodes") == [
        ["cell type", "two", supported], ["---"] * 3, ["K562", "617 of 1,234: 50.0% (15.0%)", "60 of 600: 10.0% (9.0%)"], ["HepG2", "0 of 0: – (–)", "0 of 0: – (–)"]]  # fmt: skip
    assert 'as many as "two" has' in text and rows_of(text, "## Do skews repeat")[2:] == [["K562", "90.0% of 77 (80.0%)", "70.0% of 88 (60.0%)", "51.0%"]]


def test_report_of_the_enrichment():
    good = {"high": 0.2, "low": 0.1, "ratio": 2.0, "95%": [1.5, 2.6], "to like": 1.0, "to like, 95%": [0.9, 1.2]}
    none = {"high": 0.2, "low": 0.0, "ratio": None, "95%": None, "to like": None, "to like, 95%": None}
    levels = {level: {"variants": {"high": high, "low": 1679}, "like": "one",
                      "methods": {"one": {"as called": good, "matched": good | {"ratio": 1.1, "95%": None}, "without skew": good | {"ratio": 0.9}}, "rest": dict.fromkeys(("as called", "matched", "without skew"), none)}}
              for level, high in (("0.1", 689), ("0.5", 103))}  # fmt: skip
    text = "\n".join(results.high_and_low_pip({results.TOGETHER: levels, "K562": {"0.1": levels["0.1"]}}))
    assert "PIP of 0.5 or more (103 variants) against less than 0.01 (1,679)" in text
    rows = [["as called", "2.00 (1.50 to 2.60)", "–"], ["matched", "1.10", "–"], ["matched, barcodes shuffled", "0.90 (1.50 to 2.60)", "–"]]
    together = [[results.TOGETHER, *row] for row in rows] + [[results.TOGETHER, 'matched, relative to "one"', "1.00 (0.90 to 1.20)", "–"]]
    head = [["cell type", "", "one", "rest"], ["---"] * 4]
    assert rows_of(text, "PIP of 0.1 or more") == [*head, *together, *(["K562", *row] for row in rows)]
    assert rows_of(text, "PIP of 0.5 or more") == [*head, *together]  # K562 has no such variant
    # the figure has the highest PIP with 100 variants, and an open point for the shuffled barcodes
    (ax,) = results.genetics_figure(levels | {"0.9": levels["0.5"] | {"variants": {"high": 99, "low": 1679}}}, None).axes
    assert [text.get_text() for text in ax.texts] == ["1.10"] and [label.get_text() for label in ax.get_yticklabels()] == ["one", "rest"]
    assert "PIP ≥ 0.5 vs. < 0.01" in ax.get_xlabel()
    assert [(line.get_xdata()[0], to_hex(line.get_markerfacecolor())) for line in ax.lines if line.get_marker() == "o"] == [(0.9, "#ffffff"), (1.1, results.MUTED)]


def test_report_of_the_directions():
    first, second = ({"calls": 9999, "variants": n, "same direction": share, "95%": interval} for n, share, interval in ((1234, 0.744, [0.73, 0.757]), (1200, 0.75, None)))
    nothing = {"calls": 0, "variants": 0, "same direction": None, "95%": None}
    found = {"one": {"as called": first, "equal lists": second}, "rest": {"as called": nothing, "equal lists": nothing}, results.NOBODY: {"as called": second | {"same direction": 0.548}}}
    text = "\n".join(results.directions({results.TOGETHER: {"0.5": found, "0.9": found}, "K562": {"0.9": found}}))
    rows = [["as called", "74.4%, 73.0 to 75.7 (1,234)", "–", "54.8% (1,200)"], ["equal lists", "75.0% (1,200)", "–", "–"]]
    assert rows_of(text, "## Do the skews have the direction") == [
        ["cell type", "PIP", "", "one", "rest", results.NOBODY], ["---"] * 6,
        *([cell, f"≥ {level}", *row] for cell, level in ((results.TOGETHER, 0.5), (results.TOGETHER, 0.9), ("K562", 0.9)) for row in rows)]  # fmt: skip
    ratios = {key: {"ratio": None} for key in ("as called", "matched")}
    axes = results.genetics_figure({"0.9": {"variants": {"high": 5, "low": 9}, "methods": {"one": ratios, "rest": ratios}}}, {"0.9": found}).axes
    assert [[text.get_text() for text in ax.texts] for ax in axes] == [[], ["74.4%", "Active, not called"], ["75.0%"]]


def test_figure_of_the_emvars():
    """A method has the color that it has in the other figure, paler where the barcodes do not support its calls."""
    a, b, c = run_methods.V2, run_methods.SUPPORTED, "mpralm"
    shuffled = {a: {"called": 50, "without skew": 20}, b: {"called": 20, "without skew": 1}, c: {"called": 9, "without skew": 0}}
    figure = results.emvar_figure({"K562": {a: {"called": 50, "supported": 20}, c: {"called": 9, "supported": 9}}}, {"K562": shuffled})
    left, right = ([(round(bar.get_width()), to_hex(bar.get_facecolor())) for bar in ax.patches] for ax in figure.axes)
    assert left[0][0] == 50 and left[0][1] not in results.COLORS.values()
    assert left[1:] == [(20, results.COLORS[a]), (20, results.COLORS[b]), (9, left[3][1]), (9, results.COLORS[c])]
    assert right == [(40, results.COLORS[a]), (5, results.COLORS[b]), (0, results.COLORS[c])]
    assert [[text.get_text() for text in ax.texts] for ax in figure.axes] == [["50 (20)", "20", "9 (9)"], ["40%", "5%", "0%"]]
    assert [text.get_text() for text in figure.legends[0].get_texts()] == [a, b, c]
    assert {*run_methods.MODELS, run_methods.SUPPORTED, "mpralm", "MPRAnalyze", "IGVF"} == results.COLORS.keys()


def test_figure_of_the_known_answers():
    known = {"skew": {"K562": {"one": made_up_score(20), "two": made_up_score(40)}, "K562, 2 replicates": {"one": made_up_score(10), "two": made_up_score(30)}},
             "activity": {"K562": {"one": made_up_score(60), "two": made_up_score(80)}}}  # fmt: skip
    axes = results.figure(known).axes
    shown = [[text.get_text() for text in ax.texts] for ax in axes]
    # by method, then by cell type: false calls at an FDR of 10% on the left, what equal lists find on the right
    assert shown == [["20%", "10%", "40%", "30%"], ["20%", "10%", "40%", "30%"], ["60%", "80%"], ["60%", "80%"]]
    assert [label.get_text() for label in axes[0].get_yticklabels()] == ["K562", "K562, 2 replicates"]
