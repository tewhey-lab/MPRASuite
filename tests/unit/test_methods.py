"""The input of mpralm and MPRAnalyze, and the comparison of their results with those of the model."""

import json
from pathlib import Path

import numpy as np
import pandas as pd
import pytest
from click.testing import CliRunner

from mprasuite.cli import main
from mprasuite.methods import agreement, export
from mprasuite.report import render

GOLDEN = Path(__file__).parents[1] / "golden/model/input"


def run(*arguments, ok=True):
    result = CliRunner().invoke(main, [str(a) for a in arguments])
    assert (result.exit_code == 0) == ok, result.output
    return result.output


def files(outdir: Path, **others) -> list:
    """The arguments that all commands share, for the golden library unless there are `others`."""
    paths = {"counts": GOLDEN / "library.count.gz", "attributes": GOLDEN / "consistent.attributes", "condition": GOLDEN / "condition.txt"} | others
    return [*(x for name, path in paths.items() for x in (f"--{name}", path)), "--id", "LIB", "--outdir", outdir]


# --- export ----------------------------------------------------------------------------------------


@pytest.mark.parametrize(("barcodes", "groups"), [(1, 1), (9, 1), (19, 1), (20, 2), (57, 5), (100, 10), (103, 10), (5000, 10)])
def test_barcodes_are_divided_into_equal_pools(barcodes, groups):
    """Ten pools, or fewer if they would have less than ten barcodes."""
    rng = np.random.default_rng(barcodes)
    rows = np.repeat([2, 5], [40, barcodes])
    counts = rng.poisson(3, (len(rows), 4))
    row, pool, totals = export.pool(rows, counts, 10, 10)
    assert pool[row == 5].tolist() == list(range(1, groups + 1)) and pool[row == 2].tolist() == [1, 2, 3, 4]
    assert totals[row == 5].sum(axis=0).tolist() == counts[rows == 5].sum(axis=0).tolist()
    # every barcode counts once, in groups that differ by one barcode at most
    _, _, sizes = export.pool(rows, np.ones((len(rows), 1), dtype=int), 10, 10)
    assert np.ptp(sizes[row == 5]) <= 1
    again = export.pool(rows, counts, 10, 10)
    assert all((a == b).all() for a, b in zip(again, (row, pool, totals)))


def test_every_barcode_can_be_a_pool():
    row, pool, totals = export.pool(np.array([0, 0, 0, 3]), np.array([[1], [2], [4], [8]]), 3, 1)
    assert (row.tolist(), pool.tolist()) == ([0, 0, 0, 3], [1, 2, 3, 1])
    assert sorted(totals[:3, 0]) == [1, 2, 4] and totals[3, 0] == 8


@pytest.fixture(scope="module")
def exported(tmp_path_factory):
    folder = tmp_path_factory.mktemp("export")
    run("model", *files(folder), "--no-plots", "--date", "20000101")
    run("export", *files(folder), "--model-summary", folder / "LIB.model.json", "--barcodes", "--per-pool", 2)
    return folder


@pytest.mark.parametrize("cell", ["K562", "HepG2"])
def test_other_methods_get_the_counts_of_the_model(exported, cell):
    model = pd.read_csv(exported / "results/LIB_20000101_counts.out", sep="\t")
    samples = pd.read_csv(exported / f"LIB_{cell}.samples.tsv", sep="\t")
    assert samples["replicate"].tolist() == [c for c in model if c.startswith(("plasmid", cell.lower()))]
    assert samples["material"].tolist() == ["DNA" if r.startswith("plasmid") else "RNA" for r in samples["replicate"]]
    factors = {s["name"]: s["size_factor"] for s in json.loads((exported / "LIB.model.json").read_text())["samples"]}
    assert samples["size_factor"].tolist() == [factors[r] for r in samples["replicate"]]

    sums = pd.read_csv(exported / f"LIB_{cell}.sums.tsv.gz", sep="\t").set_index("oligo")
    assert sums.index.tolist() == model.index.tolist()
    assert (sums[samples["replicate"]] == model[samples["replicate"]]).all(axis=None)
    assert set(sums.index[sums["control"]]) == {"(neg_00;neg_01)", *(f"neg_{i:02d}" for i in range(2, 31))}

    pools = pd.read_csv(exported / f"LIB_{cell}.pools.tsv.gz", sep="\t")
    added = pools.groupby("oligo")[samples["replicate"].tolist()].sum()
    assert (added == sums.loc[added.index, samples["replicate"]]).all(axis=None)
    assert set(sums.index) - set(added.index) == set(sums.index[(sums[samples["replicate"]] == 0).all(axis=1)])


def test_names_lead_to_the_rows_of_the_counts(exported):
    oligos = pd.read_csv(exported / "LIB.oligos.tsv.gz", sep="\t").set_index("ID")
    assert oligos.loc["neg_00", "oligo"] == oligos.loc["neg_01", "oligo"] == "(neg_00;neg_01)" and oligos.loc["neg_00", "control"]
    assert "neg_31" not in oligos.index  # never detected
    variants = pd.read_csv(exported / "LIB.variants.tsv.gz", sep="\t").set_index("ID")
    glm = pd.read_csv(exported / "results/LIB_K562_emVAR_glm_paired_20000101.out", sep="\t")
    assert set(variants.index) <= set(glm["ID"]) and set(glm.loc[glm["Skew_logP"].notna(), "ID"]) <= set(variants.index)
    assert variants.loc["7:15803308:A:G:R:wC", ["ref", "alt"]].tolist() == ["7:15803308:A:G:R:wC", "7:15803308:A:G:A:wC"]
    # a pair of rows is one test, whatever its names are
    assert variants.groupby("variant")[["ref", "alt"]].nunique().eq(1).all(axis=None)
    assert variants.groupby(["ref", "alt"])["variant"].nunique().eq(1).all()


def test_mpranalyze_needs_single_barcodes(exported, tmp_path):
    counts = pd.read_csv(exported / "results/LIB_20000101_counts.out", sep="\t").rename_axis("Oligo").reset_index()
    counts.to_csv(tmp_path / "by_oligo.tsv", sep="\t", index=False)
    arguments = ["export", *files(tmp_path, counts=tmp_path / "by_oligo.tsv"), "--model-summary", exported / "LIB.model.json"]
    run(*arguments)
    assert (tmp_path / "LIB_K562.sums.tsv.gz").exists() and not list(tmp_path.glob("*.pools.*"))
    assert "MPRAnalyze needs the counts of every barcode" in run(*arguments, "--barcodes", ok=False)


# --- comparison ------------------------------------------------------------------------------------


def results(estimates, p):
    return pd.DataFrame({"estimate": estimates, "se": 0.1, "pvalue": p}, index=[f"v{i}" for i in range(len(p))])


def test_methods_side_by_side():
    """Four tests under five names: v3 and v4 are the same oligos."""
    tests = pd.Series([1, 2, 3, 4, 4], index=[f"v{i}" for i in range(5)])
    tables = {"MPRAmodel": results([1.0, -1.0, 0.1, 2.0, 2.0], [0.01, 0.04, 0.9, 0.001, 0.001]),
              "mpralm": results([1.1, -0.9, np.nan, -0.4, -0.4], [0.001, 0.5, np.nan, 0.03, 0.03])}  # fmt: skip
    table = agreement.side_by_side(tables, tests, 0.05)
    # Benjamini and Hochberg for 4 and for 3 tests
    assert table["MPRAmodel_FDR"].tolist() == pytest.approx([0.02, 0.16 / 3, 0.9, 0.004, 0.004])
    assert table["mpralm_FDR"].tolist() == pytest.approx([0.003, 0.5, np.nan, 0.045, 0.045], nan_ok=True)
    assert table["called_by"].tolist() == ["MPRAmodel,mpralm", "none", "none", "MPRAmodel,mpralm", "MPRAmodel,mpralm"]
    found = agreement.agreement(table, tests, 0.05)
    assert found["tested"] == {"MPRAmodel": 4, "mpralm": 3} and found["called"] == {"MPRAmodel": 2, "mpralm": 2}
    (pair,) = found["pairs"]
    x, y = [1.0, -1.0, 2.0], [1.1, -0.9, -0.4]
    assert pair == {
        "a": "MPRAmodel", "b": "mpralm", "compared": 3, "pearson_r": round(np.corrcoef(x, y)[0, 1], 4),
        "slope_b_to_a": round(np.std(y) / np.std(x), 4), "called_by_both": 2, "only_a": 0, "only_b": 0,
        "called_by_both_in_opposite_directions": 1,
    }  # fmt: skip


def test_number_of_emvars():
    """v1 and v3 have an active allele, v2 has none, and v4 is another name of v3."""
    oligos = pd.Series(["r1", "a1", "r2", "a2", "r3", "a3", "r3", "a3"], index=["R1", "A1", "R2", "A2", "R3", "A3", "R4", "A4"])
    variants = pd.Series([1, 2, 3, 3], index=["v1", "v2", "v3", "v4"])
    alleles = pd.DataFrame({"ref": ["r1", "r2", "r3", "r3"], "alt": ["a1", "a2", "a3", "a3"]}, index=variants.index)
    active = pd.Series([0.001, 0.9, 0.9, 0.8, 0.04, 0.001, 0.04, 0.001], index=oligos.index)
    skew = lambda *p: pd.Series(p, index=variants.index)
    pvalues = {
        "all": {"activity": active, "skew": skew(0.06, 0.0001, 0.04, 0.04)},
        # v2 does not help the others: over all three tests, v3 would have an FDR of 0.09
        "one": {"activity": active, "skew": skew(0.2, 0.0001, 0.06, 0.06)},
        "nothing active": {"activity": active * 0 + 1, "skew": skew(0.06, 0.0001, 0.04, 0.04)},
        "no p-values": {"activity": active * np.nan, "skew": skew(0.06, 0.0001, 0.04, 0.04)},
        "no skew": {"activity": active},
    }
    fdr = agreement.fdr_of_active(pvalues, {"activity": oligos, "skew": variants}, alleles, 0.05)
    assert fdr["all"].tolist() == pytest.approx([0.06, np.nan, 0.06, 0.06], nan_ok=True)
    assert fdr["one"].tolist() == pytest.approx([0.2, np.nan, 0.12, 0.12], nan_ok=True) and fdr["nothing active"].isna().all()
    assert agreement.emvars(fdr, skew(0.5, 0.001, 0.1, 0.1)) == {
        "all": {"called": 3, "supported": 2}, "one": {"called": 0, "supported": 0}, "nothing active": {"called": 0, "supported": 0}}  # fmt: skip
    assert agreement.emvars(fdr, skew(*[np.nan] * 4))["all"] == {"called": 3, "supported": None}


def other_methods(model: Path, outdir: Path) -> list:
    """Made-up tables: mpralm agrees with the model, MPRAnalyze has the opposite sign and no skew. Returns the arguments for the comparison."""
    others = outdir / "others"
    others.mkdir()
    summary = json.loads((model / "LIB.model.json").read_text())
    suffix = summary["options"]["glm_suffix"] + ("_paired" if summary["options"]["paired"] else "")
    for cell in summary["cell_types"]:
        activity = pd.read_csv(model / f"results/LIB_{cell}_20000101.out", sep="\t", dtype={"ID": str})[["ID", "log2FoldChange", "pvalue"]]
        # the packages know nothing of oligos without counts
        activity = activity[activity["log2FoldChange"].notna()]
        activity.to_csv(others / f"LIB_{cell}.mpralm.activity.tsv", sep="\t", index=False, na_rep="NA")
        activity.assign(log2FoldChange=-activity["log2FoldChange"]).to_csv(others / f"LIB_{cell}.mpranalyze.activity.tsv", sep="\t", index=False)
        table = pd.read_csv(model / f"results/LIB_{cell}_{suffix}_20000101.out", sep="\t", dtype={"ID": str})
        skew = pd.DataFrame({"ID": table["ID"], "Log2Skew": table["Log2Skew"], "se": table["Skew_SE"], "pvalue": 10 ** -table["Skew_logP"]})
        skew.to_csv(others / f"LIB_{cell}.mpralm.skew.tsv", sep="\t", index=False, na_rep="NA")
    return ["compare-methods", "--model-summary", model / "LIB.model.json", "--model-results", model / "results", "--others", others,
            "--oligos", model / "LIB.oligos.tsv.gz", "--variants", model / "LIB.variants.tsv.gz", "--outdir", outdir]  # fmt: skip


def comparison(outdir: Path) -> dict:
    return json.loads((outdir / "LIB.methods.json").read_text())


def test_comparison_of_a_library(exported, tmp_path):
    run(*other_methods(exported, tmp_path))
    summary = comparison(tmp_path)
    assert summary["methods"] == ["MPRAmodel", "mpralm", "MPRAnalyze"] and summary["fdr"] == {"activity": 0.01, "skew": 0.1} and not summary["warnings"]
    active = json.loads((exported / "LIB.model.json").read_text())["cell_types"]
    for cell, kinds in summary["cell_types"].items():
        pairs = {(p["a"], p["b"]): p for p in kinds["activity"]["pairs"]}
        assert pairs["MPRAmodel", "mpralm"]["pearson_r"] == 1 and pairs["MPRAmodel", "MPRAnalyze"]["pearson_r"] == -1
        called = kinds["activity"]["called"]
        # the model counts the IDs of its table, this the tests: some oligos have two names
        assert called["MPRAmodel"] == called["mpralm"] == called["MPRAnalyze"] <= active[cell]["oligos_active"] <= called["mpralm"] + 3
        assert pairs["MPRAmodel", "MPRAnalyze"]["called_by_both_in_opposite_directions"] == called["mpralm"] > 10
        assert [(p["a"], p["b"], p["only_a"], p["only_b"]) for p in kinds["skew"]["pairs"]] == [("MPRAmodel", "mpralm", 0, 0)]
        table = pd.read_csv(tmp_path / f"LIB_{cell}_skew_methods.tsv", sep="\t")
        assert table.columns.tolist() == ["ID", *(f"{m}_{c}" for m in ("MPRAmodel", "mpralm") for c in ("log2", "se", "p", "FDR", "FDR_act")), "called_by",
                                          "MPRAmodel_p_holdout", "MPRAmodel_FDR_holdout"]  # fmt: skip
        # the rows are those of the tables of the model, also of oligos without counts
        for kind, name in (("activity", ""), ("skew", "_emVAR_glm_paired")):
            model = pd.read_csv(exported / f"results/LIB_{cell}{name}_20000101.out", sep="\t")
            assert pd.read_csv(tmp_path / f"LIB_{cell}_{kind}_methods.tsv", sep="\t")["ID"].tolist() == model["ID"].tolist()
        assert model["Log2Skew"].isna().any() and table.loc[model["Log2Skew"].isna(), "called_by"].eq("none").all()
        # the emVars are those of the table of the model; mpralm has the same p-values here, and MPRAnalyze no skew
        called = model["Skew_logFDR_act"] >= 1
        own = {"called": int(called.sum()), "supported": int((called & (model["Skew_logFDR_holdout"] >= 1)).sum())}
        found = summary["emvars"][cell]
        for ours, column in (("FDR_act", "Skew_logFDR_act"), ("p_holdout", "Skew_logP_holdout"), ("FDR_holdout", "Skew_logFDR_holdout")):
            assert np.allclose(-np.log10(table[f"MPRAmodel_{ours}"]), model[column], equal_nan=True)
        assert found["MPRAmodel"] == found["mpralm"] == own and own["called"] > own["supported"] > 0 and "MPRAnalyze" not in found
    assert (tmp_path / "LIB.methods.png").stat().st_size > 10_000 and (tmp_path / "LIB.methods.pdf").exists()


def test_no_results_to_compare_with(exported, tmp_path):
    arguments = other_methods(exported, tmp_path)
    for path in (tmp_path / "others").iterdir():
        path.unlink()
    assert "no tables of mpralm or MPRAnalyze for LIB" in run(*arguments, ok=False)


def from_model_to_comparison(folder: Path, inputs: list, *options) -> dict:
    """Runs all three commands and returns the summary of the comparison."""
    run("model", *inputs, "--no-plots", "--date", "20000101", *options)
    run("export", *inputs, "--model-summary", folder / "LIB.model.json", "--barcodes")
    run(*other_methods(folder, folder))
    return comparison(folder)


def test_unpaired_model(tmp_path):
    for kinds in from_model_to_comparison(tmp_path, files(tmp_path), "--unpaired")["cell_types"].values():
        assert kinds["skew"]["pairs"][0]["pearson_r"] == 1 and kinds["skew"]["tested"]["MPRAmodel"] == kinds["skew"]["tested"]["mpralm"] > 50


def test_model_without_the_glm(exported, tmp_path):
    """The model has no skew then. mpralm has, and its table is written; the figure shows the activity."""
    model = tmp_path / "model"
    run("model", *files(model), "--no-plots", "--date", "20000101", "--no-glm")
    run("export", *files(model), "--model-summary", model / "LIB.model.json")
    arguments = other_methods(exported, tmp_path)
    run(*(model / a.relative_to(exported) if isinstance(a, Path) and a.is_relative_to(exported) else a for a in arguments))
    kinds = comparison(tmp_path)["cell_types"]["K562"]
    assert list(kinds["skew"]["tested"]) == ["mpralm"] and kinds["skew"]["pairs"] == [] and len(kinds["activity"]["pairs"]) == 3
    assert comparison(tmp_path)["emvars"] == {"HepG2": {}, "K562": {}}
    assert (tmp_path / "LIB.methods.png").exists()


def test_excluded_cell_type(tmp_path):
    """HepG2 has a replicate without reads and is left out. Its counts must not matter, nor whether they are given."""
    counts, condition = pd.read_csv(GOLDEN / "library.count.gz", sep="\t"), pd.read_csv(GOLDEN / "condition.txt", sep="\t", header=None, index_col=0)[1]
    hepg2 = condition.index[condition == "HepG2"]
    found = []
    for name, table in (("failed", counts.assign(**{hepg2[0]: 0})), ("missing", counts.drop(columns=hepg2))):
        folder = tmp_path / name
        folder.mkdir()
        table.to_csv(folder / "counts.tsv", sep="\t", index=False)
        found.append(from_model_to_comparison(folder, files(folder, counts=folder / "counts.tsv"), "--exclude", "HepG2"))
    assert found[0] == found[1] and list(found[0]["cell_types"]) == ["K562"]


def test_ids_that_are_numbers(tmp_path):
    counts = pd.read_csv(GOLDEN / "library.count.gz", sep="\t")
    attributes = pd.read_csv(GOLDEN / "consistent.attributes", sep="\t", keep_default_na=False, dtype=str)
    number = {ID: str(1000 + i) for i, ID in enumerate(attributes["ID"].unique())}
    counts["Oligo"] = counts["Oligo"].str.replace(r"[^();]+", lambda ID: number.get(ID[0], ID[0]), regex=True)
    counts.to_csv(tmp_path / "counts.tsv", sep="\t", index=False)
    attributes.assign(ID=attributes["ID"].map(number)).to_csv(tmp_path / "attributes.tsv", sep="\t", index=False)
    found = from_model_to_comparison(tmp_path, files(tmp_path, counts=tmp_path / "counts.tsv", attributes=tmp_path / "attributes.tsv"))
    assert found["cell_types"]["K562"]["activity"]["pairs"][0]["compared"] > 200


@pytest.mark.parametrize("options", [[], ["--reproduce-errors"]])
def test_attributes_that_only_the_old_method_reads(tmp_path, options):
    """Rows that end early, as R reads them. The export must follow the model, also in what it leaves out."""
    lines = (GOLDEN / "consistent.attributes").read_text().splitlines()
    lines[5] = lines[5].rsplit("\t", 1)[0]
    (tmp_path / "short.attributes").write_text("\n".join(lines) + "\n")
    found = from_model_to_comparison(tmp_path, files(tmp_path, attributes=tmp_path / "short.attributes"), "--preset", "encode-2022-12", *options)
    assert found["cell_types"]["K562"]["skew"]["pairs"][0]["compared"] > 50
    assert found["emvars"]["K562"]["MPRAmodel"]["supported"] is None


def test_method_without_p_values(exported, tmp_path):
    """MPRAnalyze gives no p-values without negative controls. That is not the same as finding nothing."""
    arguments = other_methods(exported, tmp_path)
    for path in (tmp_path / "others").glob("*.mpranalyze.activity.tsv"):
        pd.read_csv(path, sep="\t").assign(pvalue=np.nan).to_csv(path, sep="\t", index=False, na_rep="NA")
    for path in (tmp_path / "others").glob("*.mpralm.skew.tsv"):
        pd.read_csv(path, sep="\t").assign(Log2Skew=np.nan, pvalue=np.nan).to_csv(path, sep="\t", index=False, na_rep="NA")
    run(*arguments)
    summary = comparison(tmp_path)
    kinds = summary["cell_types"]["K562"]
    pair = next(p for p in kinds["activity"]["pairs"] if p["a"] == "MPRAmodel" and p["b"] == "MPRAnalyze")
    assert kinds["activity"]["called"]["MPRAnalyze"] is None and pair["pearson_r"] == -1
    assert [pair[k] for k in ("called_by_both", "only_a", "only_b", "called_by_both_in_opposite_directions")] == [None] * 4
    assert [text for text in summary["warnings"] if text.startswith("K562")] == [
        f"K562: MPRAnalyze has a p-value for 0 of {kinds['activity']['tested']['MPRAmodel']} oligos; it needs three negative controls or more, see --neg_ctrl",
        f"K562: mpralm has a p-value for 0 of {kinds['skew']['tested']['MPRAmodel']} variants; it needs 10 plasmid reads in every replicate",
    ]
    assert list(summary["emvars"]["K562"]) == ["MPRAmodel"]
    assert "no p-values" in render("LIB", {"methods": summary}, {})


def test_constant_estimates_give_null_correlation_and_valid_json():
    tests = pd.Series([1, 2, 3, 4], index=["v0", "v1", "v2", "v3"])
    tables = {"MPRAmodel": results([1.0, 1.0, 1.0, 1.0], [0.5] * 4), "mpralm": results([0.2, 0.4, 0.6, 0.8], [0.5] * 4)}
    table = agreement.side_by_side(tables, tests, 0.05)
    found = agreement.agreement(table, tests, 0.05)
    assert found["pairs"][0]["pearson_r"] is None and found["pairs"][0]["slope_b_to_a"] is None
    assert json.dumps(found, allow_nan=False)


def test_compare_methods_json_sanitizes_non_finite_values(exported, tmp_path, monkeypatch):
    """Non-finite floats in compare-methods JSON output become null instead of raising."""
    real_agreement = agreement.agreement

    def agreement_with_nan(*args, **kwargs):
        found = real_agreement(*args, **kwargs)
        if found["pairs"]:
            found["pairs"][0]["pearson_r"] = float("nan")
            found["pairs"][0]["slope_b_to_a"] = float("-inf")
        return found

    monkeypatch.setattr(agreement, "agreement", agreement_with_nan)
    run(*other_methods(exported, tmp_path))
    summary = comparison(tmp_path)
    pair = summary["cell_types"]["K562"]["activity"]["pairs"][0]
    assert pair["pearson_r"] is None and pair["slope_b_to_a"] is None
