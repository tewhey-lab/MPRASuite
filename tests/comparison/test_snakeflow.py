"""The tools of the comparison with MPRAsnakeflow: do they give it the right input, and do they count what they say?"""

import json
import sys
from pathlib import Path

import numpy as np
import pandas as pd
import pytest

HERE = Path(__file__).parent
sys.path.insert(0, str(HERE))

import bcalm
import run_snakeflow
import snakeflow
from run_methods import read_library_attributes
from test_comparison import made_up_score, rows_of

REFERENCE = {"(a;b)": "ACGT" * 5, "c": "ACGT" * 4 + "ACGG", "d": "TTTT" * 5, "e": "TTTT" * 4 + "TTTG"}
OLIGOS = ["a;b", "c", "d", "e"]
ATTRIBUTES = pd.DataFrame(
    [("a", "s1", "ref", "x"), ("b", "s9", "ref", "Ctrl"), ("c", "s1", "alt", "x"), ("d", "s2", "ref", "x"), ("e", "s2", "alt", "x"), ("f", "s3", "ref", "x"), ("g", "s3", "alt", "x")],
    columns=["ID", "SNP", "allele", "project"],
).assign(chr="1", window="center", strand="fwd")  # fmt: skip
SAMPLES = """\
library,step,replicate,celltype,material,fastq_1,fastq_2
LIB_1,match,,,,m1_R1.fq.gz,m1_R2.fq.gz
other,match,,,,x_R1.fq.gz,x_R2.fq.gz
LIB_1,match,,,,m2_R1.fq.gz,m2_R2.fq.gz
LIB_1,count,p1,DNA,DNA,p1.fq.gz,
LIB_1,count,p2,DNA,DNA,p2.fq.gz,
LIB_1,count,k1,K562,RNA,k1_L1.fq.gz,
LIB_1,count,k1,K562,RNA,k1_L2.fq.gz,
LIB_1,count,k2,K562,RNA,k2.fq.gz,
LIB_1,count,h1,HepG2,RNA,h1.fq.gz,
"""


@pytest.fixture
def inputs(tmp_path):
    (tmp_path / "reads").mkdir()
    (tmp_path / "reads/samples.csv").write_text(SAMPLES)
    (tmp_path / "reference.fa").write_text("".join(f">{name} text\n{s[:10]}\n{s[10:]}\n" for name, s in REFERENCE.items()))
    return convert(tmp_path)


def convert(folder: Path, attributes: pd.DataFrame = ATTRIBUTES, samples: str = SAMPLES) -> snakeflow.Inputs:
    attributes.to_csv(folder / "attributes.tsv", sep="\t", index=False)
    (folder / "reads/samples.csv").write_text(samples)
    table = read_library_attributes(folder / "attributes.tsv", "Ctrl")
    return snakeflow.write_inputs(folder / "work", folder / "reads/samples.csv", "LIB_1", folder / "reference.fa", table, 7)


def test_input_of_mprasnakeflow(inputs):
    folder = inputs.folder
    assert inputs.library == "LIB-1" and inputs.plasmid == ["p1", "p2"] and inputs.replicates == {"K562": ["k1", "k2"], "HepG2": ["h1"]}
    # no parentheses in names; the sequence is the same
    assert (folder / "design.fa").read_text() == "".join(f">{name}\n{s}\n" for name, s in zip(OLIGOS, REFERENCE.values()))
    # s3 has no oligos in the reference, s9 has one allele only
    assert (folder / "variants.tsv").read_text() == "ID\tREF\tALT\na\ta;b\tc\nd\td\te\n"
    # all plasmid replicates belong to every RNA replicate
    assert (folder / "experiment.csv").read_text().splitlines()[1:] == [
        "K562,1,p1.fq.gz;p2.fq.gz,k1_L1.fq.gz;k1_L2.fq.gz", "K562,2,p1.fq.gz;p2.fq.gz,k2.fq.gz", "HepG2,1,p1.fq.gz;p2.fq.gz,h1.fq.gz"]  # fmt: skip
    assert (folder / "fastq/k2.fq.gz").readlink() == folder.parent / "reads/k2.fq.gz"


def test_settings_of_mprasnakeflow(inputs):
    igvf, comparable = ((inputs.folder / f"{setting}.yaml").read_text() for setting in ("igvf", "comparable"))
    reads = inputs.folder / "fastq"
    for text in (igvf, comparable):
        assert f"FWD: [{reads}/m1_R1.fq.gz, {reads}/m2_R1.fq.gz]" in text and f"REV: [{reads}/m1_R2.fq.gz, {reads}/m2_R2.fq.gz]" in text
        assert "sequence_length: 20 " in text or "sequence_length: 20\n" in text
        assert "split_number: 7" in text and "{" not in text.replace("{}", "").replace("{0,10}", "").replace("{type:", "").replace("{map:", "").replace("{filter: {", "")
    # IGVF: the defaults, but for the structure of the reads
    for option in ("min_support:", "fraction:", "NGmerge:", "min_mapping_quality:", "cigar_filter_regex:", "filter:", "linker_length:"):
        assert option not in igvf, option
    assert "igvf: {}" in igvf and f"linker: {snakeflow.LINKER}" in igvf and len(snakeflow.LINKER) == 38
    for option in ("min_support: 1", "linker_length: 38", "min_rna_counts: 0", "min_dna_counts: 0", "bc_threshold: 1"):
        assert option in comparable, option


def test_unchanged_input_is_not_written_again(inputs):
    """Snakemake would repeat hours of work."""
    times = {path: path.lstat().st_mtime_ns for path in inputs.folder.rglob("*") if not path.is_dir()}
    convert(inputs.folder.parent)
    assert {path: path.lstat().st_mtime_ns for path in times} == times and len(times) == 5 + 10
    (inputs.folder.parent / "reference.fa").write_text(">d\nTTTA\n")
    convert(inputs.folder.parent)
    assert (inputs.folder / "design.fa").read_text() == ">d\nTTTA\n"


def test_reads_of_the_same_name_stay_apart(inputs):
    """Two sequencing runs often use the same names. With a single folder for all reads, one run would be counted twice."""
    folder = inputs.folder.parent
    convert(folder, samples=SAMPLES.replace("k1_L1.fq.gz", "run1/k1.fq.gz").replace("k1_L2.fq.gz", "run2/k1.fq.gz").replace("m2_R1.fq.gz", "run2/m1_R1.fq.gz"))
    lines = (folder / "work/experiment.csv").read_text().splitlines()
    first, second = lines[1].split(",")[3].split(";")
    assert [(folder / "work/fastq" / name).readlink() for name in (first, second)] == [folder / "reads/run1/k1.fq.gz", folder / "reads/run2/k1.fq.gz"]
    links = [path for path in (folder / "work/fastq").iterdir() if path.name in (folder / "work/igvf.yaml").read_text() and "_R1" in path.name]
    assert {path.readlink() for path in links} == {folder / "reads/m1_R1.fq.gz", folder / "reads/run2/m1_R1.fq.gz"}


def test_samplesheet_is_read_as_the_pipeline_reads_it(inputs):
    folder = inputs.folder.parent
    before = {path.name: path.read_text() for path in inputs.folder.glob("*.*")}
    spaces = "\ufeff" + SAMPLES.replace("LIB_1,count,k1,K562,RNA,k1_L2.fq.gz,", " LIB_1,count , k1,K562 ,RNA, k1_L2.fq.gz ,").replace("p2,DNA,DNA,", "p2,DNA,DNA ,")
    assert convert(folder, samples=spaces) == inputs and {path.name: path.read_text() for path in inputs.folder.glob("*.*")} == before
    for wrong in (SAMPLES.replace("k2,K562,RNA", "k2,K562,cDNA"), SAMPLES.replace("LIB_1,count,h1", "LIB_1,counting,h1")):
        with pytest.raises(SystemExit, match="the step must be match or count, and the material of counting reads DNA or RNA"):
            convert(folder, samples=wrong)
    with pytest.raises(SystemExit, match="has no rows for LIB_1"):
        convert(folder, samples=SAMPLES.replace("LIB_1", "LIB_2"))


def test_names_that_mprasnakeflow_does_not_allow(inputs):
    folder = inputs.folder.parent
    found = convert(folder, samples=SAMPLES.replace("K562", "K562_TNF.1"))
    assert list(found.replicates) == ["K562_TNF.1", "HepG2"]
    assert (folder / "work/experiment.csv").read_text().splitlines()[1].startswith("K562-TNF-1,1,")
    assert any("barcode.K562-TNF-1.LIB-1.igvf" in target for target in found.targets("igvf"))
    with pytest.raises(SystemExit, match=r"cannot tell the cell types K562_a, K562\.a, HepG2 apart"):
        convert(folder, samples=SAMPLES.replace("k2,K562", "k2,K562.a").replace("k1,K562", "k1,K562_a"))


def test_variants_are_those_of_the_model(inputs):
    """The rules for alleles, haplotypes, repeated IDs and names of columns are those of `mprasuite model`."""
    folder = inputs.folder.parent
    variants = lambda: (folder / "work/variants.tsv").read_text().splitlines()[1:]
    expected = ["a\ta;b\tc", "d\td\te"]
    assert variants() == expected
    # an ID once for each project, and columns under their old names
    twice = pd.concat([ATTRIBUTES, ATTRIBUTES.assign(project="y")]).rename(columns={"project": "Project", "allele": "Allele"})
    convert(folder, twice)
    assert variants() == expected
    # parentheses in the IDs: they are taken away everywhere
    (folder / "reference.fa").write_text("".join(f">{name.replace('d', 'd(+)').replace('e', 'e(+)')}\n{s}\n" for name, s in REFERENCE.items()))
    convert(folder, ATTRIBUTES.assign(ID=ATTRIBUTES["ID"].replace({"d": "d(+)", "e": "e(+)"})))
    assert variants() == ["a\ta;b\tc", "d+\td+\te+"]


def test_oligos_with_the_same_sequence_get_one_entry(inputs):
    """As in MPRASuite. MPRAsnakeflow would stop."""
    (inputs.folder.parent / "reference.fa").write_text(">a\nACGT\n>c\nTTTT\n>b\nACgt\n")
    convert(inputs.folder.parent)
    assert (inputs.folder / "design.fa").read_text() == ">a;b\nACGT\n>c\nTTTT\n"


# --- the comparison, on made-up results ------------------------------------------------------------


@pytest.fixture
def both(inputs):
    """100 barcodes for each of 4 oligos in MPRASuite. MPRAsnakeflow lacks those with one read, puts one on another oligo, and has one more."""
    rng = np.random.default_rng(5)
    barcodes = [f"B{i:03}" for i in range(400)]
    oligo = np.repeat(["(a;b)", "c", "d", "e"], 100)
    reads = rng.integers(1, 6, 400)
    counts = pd.DataFrame({r: rng.poisson(mean, 400) for r, mean in {"p1": 2, "p2": 2, "k1": 1.5, "k2": 1, "h1": 3}.items()})
    table = pd.DataFrame({"Barcode": barcodes, "Oligo": oligo, "Error": 0.0, "CIGAR": "x", "cs": "x", "Aln_Start:Stop": "x"}).join(counts)

    folder = inputs.folder.parent / "mprasuite"
    for name in ("match", "count", "model/results"):
        (folder / name).mkdir(parents=True)
    lines = [[b, o, "x", n, 0, "x", 0.01] for b, o, n in zip(barcodes, oligo, reads)]
    lines += [["C0", "c,d", "x", "2,2", 1, "x", "0.0,0.0"], ["C1", "d", "x", 9, 0, "x", 0.06], ["C2", "*", "x", 9, 0, "x", "-"]]
    dictionary = pd.DataFrame(lines)
    dictionary[3] = dictionary[3].replace("2,2", "4")
    dictionary.to_csv(folder / "match/LIB_1.x.ct.parsed", sep="\t", header=False, index=False)
    (folder / "match/LIB_1.match.json").write_text(json.dumps({"options": {"max_error": 0.05}}))
    table.to_csv(folder / "count/LIB_1.count.gz", sep="\t", index=False)
    model = {"date": "D", "options": {"glm_suffix": "emVAR_glm", "paired": False, "cutoff": 0.01, "neg_ctrl": "Ctrl"}}
    for cell in ("K562", "HepG2"):
        pd.DataFrame({"ID": list("abcde"), "log2FoldChange": [1, 1, 2, 0, 0.5], "lfcSE": 0.1, "pvalue": [1e-9, 1e-9, 1e-9, 0.9, 0.2]}).to_csv(folder / f"model/results/LIB_1_{cell}_D.out", sep="\t", index=False)
        pd.DataFrame({"ID": ["a", "d"], "Log2Skew": [1, 0.5], "Skew_SE": 0.1, "Skew_logP": [9, 0.1]}).to_csv(folder / f"model/results/LIB_1_{cell}_emVAR_glm_D.out", sep="\t", index=False)
    own = run_snakeflow.Own(folder, "LIB_1", inputs, model)

    results = inputs.folder / "igvf/results"
    theirs = table[["Barcode", "Oligo"]][reads > 1].assign(Oligo=lambda t: t["Oligo"].str.strip("()"))
    theirs.iloc[0, 1] = "e"
    theirs = pd.concat([theirs, pd.DataFrame({"Barcode": ["C1", "C9"], "Oligo": ["d", "d"]})])
    path = results / "assignment/LIB-1/assignment_barcodes.igvf.tsv.gz"
    path.parent.mkdir(parents=True)
    theirs.to_csv(path, sep="\t", header=False, index=False)
    (folder / "condition").write_text("p1\tDNA\np2\tDNA\nk1\tK562\nk2\tK562\nh1\tHepG2")
    experiment = results / "experiments/LIB-1"
    (experiment / "variants/LIB-1/igvf").mkdir(parents=True)
    for cell in ("K562", "HepG2"):
        given = bcalm.as_mprasnakeflow(folder / "count/LIB_1.count.gz", folder / "condition", cell)
        given["oligo_name"] = given["oligo_name"].str.strip("()")
        given.to_csv(experiment / f"reporter_experiment.barcode.{cell}.LIB-1.igvf.all.tsv.gz", sep="\t", index=False)
    return own, snakeflow.Results(results, "LIB-1", "igvf"), table, reads


def test_barcodes_without_reads_are_left_out_as_mprasnakeflow_does(tmp_path):
    counts = pd.DataFrame({"Barcode": list("ABCDE"), "Oligo": "o", "p1": [1, 0, 0, 2, 4], "p2": [2, 0, 1, 0, 0], "k1": [5, 9, 0, 0, 1], "k2": [0, 3, 0, 1, 2], "h1": 7})
    counts.to_csv(tmp_path / "counts", sep="\t", index=False)
    (tmp_path / "condition").write_text("p1\tDNA\np2\tDNA\nk1\tK562\nk2\tK562\nh1\tHepG2")
    found = bcalm.as_mprasnakeflow(tmp_path / "counts", tmp_path / "condition", "K562")
    # B has no plasmid reads, C no RNA reads
    assert found.columns.tolist() == ["barcode", "oligo_name", "dna_count_1", "rna_count_1", "dna_count_2", "rna_count_2"]
    assert found.fillna(-1).to_numpy().tolist() == [["A", "o", 3, 5, -1, -1], ["D", "o", -1, -1, 2, 1], ["E", "o", 4, 1, 4, 2]]


def test_dictionaries_are_compared(both):
    own, other, _, reads = both
    found = run_snakeflow.compare_dictionaries(own, other.dictionary())
    single = int((reads == 1).sum())
    assert found["barcodes"] == {"MPRASuite": 400, "MPRAsnakeflow": 402 - single} and found["in both"] == 400 - single
    assert found["with another oligo"] == 1 and found["with the same oligo"] == 399 - single
    assert found["only in MPRASuite, by reads"] == {"1": single, "2": 0, "3-4": 0, "5-10": 0, "more": 0}
    assert found["only in MPRAsnakeflow, in MPRASuite"] == {"no oligo that fits well": 1, "not in the dictionary": 1}


def test_counts_are_compared(both):
    own, other, table, reads = both
    found = run_snakeflow.compare_counts(own, other.dictionary(), other.counts("K562"), "K562")
    assert found["barcodes in both"] == (reads > 1).sum() and found["equal counts"] == 1
    # left out are the barcodes with a read in the plasmid or in the replicate, but not in both
    some = table[reads > 1]
    dna = some["p1"] + some["p2"] > 0
    with_reads, kept = (sum(f(dna, some[k] > 0).sum() for k in ("k1", "k2")) for f in (np.logical_or, np.logical_and))
    assert found["left out by MPRAsnakeflow"] == pytest.approx(1 - kept / with_reads, abs=1e-5) and found["left out by MPRAsnakeflow"] > 0.2
    wrong = other.counts("K562")
    listed = wrong.index.intersection(other.dictionary().index)
    wrong.loc[wrong.loc[listed, "rna_count_1"].first_valid_index(), "rna_count_1"] += 1
    assert 0.99 < run_snakeflow.compare_counts(own, other.dictionary(), wrong, "K562")["equal counts"] < 1


def test_counts_of_other_cell_types_are_not_plasmid(both, inputs):
    """The samplesheet can list some of the cell types of the results."""
    own, _, _, _ = both
    alone = snakeflow.Inputs(inputs.folder, inputs.library, inputs.plasmid, {"HepG2": ["h1"]})
    fewer = run_snakeflow.Own(own.folder, "LIB_1", alone, own.model)
    pd.testing.assert_series_equal(fewer.ratios("HepG2", True), own.ratios("HepG2", True))
    missing = snakeflow.Inputs(inputs.folder, inputs.library, ["p1", "p3"], {"HepG2": ["h1"]})
    with pytest.raises(SystemExit, match="has no column for p3 of the samplesheet"):
        run_snakeflow.Own(own.folder, "LIB_1", missing, own.model)


def test_whole_comparison(both):
    """With and without variants: MPRASuite writes no table of skews then."""
    own, other, _, _ = both
    folder = other.folder / "experiments/LIB-1"
    for cell in ("K562", "HepG2"):
        oligos = pd.DataFrame({"replicate": 1, "oligo_name": OLIGOS, "n_bc": 50, "log2FoldChange": [1.2, 0.9, 2.1, 0.1]})
        oligos.to_csv(folder / f"reporter_experiment.oligo.{cell}.LIB-1.igvf.all.tsv.gz", sep="\t", index=False)
    found = run_snakeflow.compare(own, other, None)
    assert found["counts"]["K562"]["equal counts"] == 1 and found["skew"]["K562"][run_snakeflow.OTHER_TO_OWN] == {"compared": 0}
    assert found["activity"]["HepG2"][run_snakeflow.OTHER_TO_OWN]["compared"] == 4
    own.pairs = own.pairs.iloc[:0]
    for path in own.folder.glob("model/results/*emVAR*"):
        path.unlink()
    assert run_snakeflow.compare(own, other, None)["skew"] == {}


def test_activities_agree_if_the_same_barcodes_are_left_out(both):
    own, other, table, _ = both
    theirs = run_snakeflow.from_barcodes(other.counts("K562"))
    pd.testing.assert_series_equal(theirs, own.ratios("K562", seen_in_both=True), check_names=False)
    all_barcodes = own.ratios("K562", seen_in_both=False)
    assert (np.abs(all_barcodes - theirs) > 0.01).any()
    # by hand, for one oligo and with all barcodes
    of_c, dna = table["Oligo"] == "c", table["p1"] + table["p2"]
    expected = np.mean([np.log2((table[k][of_c].sum() / table[k].sum()) / (dna[of_c].sum() / dna.sum())) for k in ("k1", "k2")])
    assert all_barcodes["c"] == pytest.approx(expected)


def test_tables_of_mprasnakeflow(both):
    _, other, _, _ = both
    folder = other.folder / "experiments/LIB-1"
    oligos = pd.DataFrame({"replicate": [1, 2] * 4, "oligo_name": np.repeat(OLIGOS, 2), "n_bc": [50, 60, 50, 9, 50, 50, 10, 10],
                           "log2FoldChange": [1, 2, 3, 3, 0.5, 0.5, -1, 0]})  # fmt: skip
    oligos.to_csv(folder / "reporter_experiment.oligo.K562.LIB-1.igvf.all.tsv.gz", sep="\t", index=False)
    # c has only 9 barcodes in one replicate
    assert other.activity("K562").to_dict() == {"a;b": 1.5, "d": 0.5, "e": -0.5}
    # the numbers of barcodes in the table of variants are sums over the replicates: 59 for c
    variants = pd.DataFrame({"ID": ["a", "d", "x"], "REF": ["a;b", "d", "d"], "ALT": ["c", "e", "gone"], "n_bc_REF": [110, 100, 100], "n_bc_ALT": [59, 20, 0],
                             "log2FoldChange_expression": [0.7, 5, 0]})  # fmt: skip
    variants.to_csv(folder / "variants/LIB-1/igvf/K562.variantTable.tsv.gz", sep="\t", index=False)
    assert other.skew("K562").to_dict() == {"d": 5}
    assert other.skew("HepG2").empty  # one replicate: MPRAsnakeflow makes no such table


def test_relation():
    x = pd.Series([0.0, 1, 2, 3, 9, np.nan], index=list("abcdef"))
    y = pd.Series([1.0, 3, 5, 7, np.inf, 1], index=list("abcdef"))
    assert run_snakeflow.relation(y, x) == {"compared": 4, "correlation": 1.0, "ratio of effects": 2.0, "slope": 2.0}
    assert run_snakeflow.relation(y[:2], x) == {"compared": 2}


# --- the statistics of IGVF ------------------------------------------------------------------------

SNAKEMAKE = '''\
#!/usr/bin/env python3
"""Stands in for snakemake: makes the files that are asked for."""
import gzip, pathlib, sys
targets = [a for a in sys.argv[1:sys.argv.index("--snakefile")]]
for target in targets:
    name, kind, *_ = target.split(".")
    needed = [f"{name}.counts.tsv.gz", f"{name}.{'variants' if kind == 'skew' else 'labels'}.tsv"]
    missing = [n for n in needed if not pathlib.Path(n).exists()]
    if missing or name == "bad":
        sys.exit(f"missing: {missing}")
    text = pathlib.Path(needed[1]).read_text()
    with gzip.open(target, "wt") as fh:
        fh.write("ID\\tlogFC\\tt\\tP.Value\\n" + "".join(f"{line.split(chr(9))[0]}\\t{i}\\t4\\t0.01\\n" for i, line in enumerate(text.splitlines()[kind == "skew":], 2)))
'''


def test_statistics_of_igvf(tmp_path, monkeypatch):
    program = tmp_path / "bin/snakemake"
    program.parent.mkdir()
    program.write_text(SNAKEMAKE)
    program.chmod(0o755)
    monkeypatch.setenv("PATH", str(program.parent), prepend=":")
    counts, others = tmp_path / "counts.gz", tmp_path / "others.gz"
    # MPRAsnakeflow can have counts of oligos that MPRASuite has not, here o3
    pd.DataFrame({"barcode": list("ABCD"), "oligo_name": ["o1", "o2", "o1", "o3"]}).to_csv(counts, sep="\t", index=False)
    pd.DataFrame({"barcode": ["A"], "oligo_name": ["o2"]}).to_csv(others, sep="\t", index=False)
    variants = pd.DataFrame({"ID": ["v1", "v2"], "REF": ["r1", "r2"], "ALT": ["a1", "a2"]})
    controls = pd.Series({"o1": True, "o2": False, "without counts": True})
    jobs = {"both": bcalm.Job(counts, variants, controls), "one": bcalm.Job(counts, variants)}
    folder, snakemake = tmp_path / "statistics", snakeflow.Snakemake(2, 1000, tmp_path / "conda")
    found = bcalm.run(Path("source"), folder, jobs, snakemake)
    assert (folder / "both.labels.tsv").read_text() == "o1\tcontrol\no2\ttest\no3\ttest\n"
    assert {name: list(tables) for name, tables in found.items()} == {"both": ["activity", "skew"], "one": ["skew"]}
    assert found["one"]["skew"].loc["v2"].to_dict() == {"estimate": 3, "se": 0.75, "pvalue": 0.01}
    # activities are distances from the controls, and t gives no error for them
    assert found["both"]["activity"]["estimate"].to_dict() == {"o1": 0, "o2": 1, "o3": 2} and found["both"]["activity"]["se"].isna().all()
    # the same folder again, for another library
    bcalm.run(Path("source"), folder, {"one": bcalm.Job(others, variants)}, snakemake)
    assert (folder / "one.counts.tsv.gz").readlink() == others
    with pytest.raises(SystemExit, match="no negative control has counts"):
        bcalm.run(Path("source"), folder, {"one": bcalm.Job(others, None, controls)}, snakemake)
    with pytest.raises(SystemExit, match=r"bcalm.smk failed, see .*snakemake.log"):
        bcalm.run(Path("source"), folder, {"bad": jobs["one"]}, snakemake)


# --- the report ------------------------------------------------------------------------------------


def test_report():
    """Every row and column: the numbers are all different, so that none can stand in the wrong place."""
    relation = lambda r, ratio, slope: {"compared": 9, "correlation": r, "ratio of effects": ratio, "slope": slope}
    dictionary = {"barcodes": {"MPRASuite": 1001, "MPRAsnakeflow": 1002}, "in both": 1000, "with the same oligo": 999, "with another oligo": 1,
                  "only in MPRASuite, by reads": {"1": 11, "2": 12, "3-4": 13, "5-10": 14, "more": 15}, "only in MPRAsnakeflow, in MPRASuite": {"x": 20, "y": 30},
                  "barcodes per oligo (median)": {"MPRASuite": 101.0, "MPRAsnakeflow": 67.5},
                  "truth": {"MPRASuite": {"right": 0.91, "wrong": 0.01, "not assigned": 0.08}, "MPRAsnakeflow": {"right": 0.81, "wrong": 0.02, "not assigned": 0.17}}}  # fmt: skip
    kinds = {kind: {"K562": {run_snakeflow.OTHER_TO_OWN: relation(0.9, 0.8, first), "MPRASuite to the truth": relation(0.7, 0.6, first + 0.1)}} for kind, first in (("activity", 0.5), ("skew", 0.2))}
    settings = {"igvf": {"dictionary": dictionary, "counts": {"K562": {"barcodes in both": 5, "equal counts": 1.0, "left out by MPRAsnakeflow": 0.285}}} | kinds}
    pair = {"a": "MPRAmodel", "b": "IGVF", "pearson_r": 0.987, "slope_b_to_a": 1.23, "called_by_both": 1111, "only_a": 22, "only_b": 33}
    statistics = {"workflow": "v9", "fdr": {"activity": 0.01, "skew": 0.1}, "agreement": {"K562": {"skew": {"tested": {"MPRAmodel": 501, "IGVF": 502}, "pairs": [pair]}}},
                  "known": {"skew": {"K562": {"one": made_up_score(20), "IGVF": made_up_score(40)}}}}  # fmt: skip
    text = run_snakeflow.describe({"library": "LIB", "mprasnakeflow": "v0", "settings": settings, "statistics": statistics})
    assert rows_of(text, "## Which oligo a barcode belongs to")[2:] == [
        ["barcodes with an oligo: MPRASuite", "1,001"], ["MPRAsnakeflow", "1,002"], ["in both", "1,000"], ["of these, with the same oligo", "99.90%"],
        ["only in MPRASuite, with 1 read", "11"], ["only in MPRASuite, with 2 reads", "12"], ["only in MPRASuite, with 3-4 reads", "13"],
        ["only in MPRASuite, with 5-10 reads", "14"], ["only in MPRASuite, with more reads", "15"], ["only in MPRAsnakeflow", "50"],
        ["barcodes per oligo (median): MPRASuite, MPRAsnakeflow", "101, 67.5"],
        ["MPRASuite: right, wrong, not assigned", "91.0%, 1.0%, 8.0%"], ["MPRAsnakeflow: right, wrong, not assigned", "81.0%, 2.0%, 17.0%"]]  # fmt: skip
    assert rows_of(text, "## Counts of single barcodes")[2:] == [["K562", "equal counts", "100.0%"], ["K562", "left out by MPRAsnakeflow", "28.5%"]]
    # against the truth, which has no error, the slope counts; between two results the ratio of their spreads
    assert rows_of(text, "## Activity")[2:] == [["K562", "MPRAsnakeflow to MPRASuite", "r = 0.900, ratio of effects 0.80"], ["K562", "MPRASuite to the truth", "r = 0.700, slope 0.60"]]
    assert rows_of(text, "## Allelic skew")[3][2] == "r = 0.700, slope 0.30"
    assert rows_of(text, "## Which are called")[2:] == [["K562", "allelic skew", "10%", "501, 502", "0.987", "1.23", "1,111", "22", "33"]]
    assert rows_of(text, "### Allelic skew, K562")[2] == ["tested", "20,000", "40,000"]
    assert "Where the answer is known" not in run_snakeflow.describe({"library": "LIB", "mprasnakeflow": "v0", "settings": settings, "statistics": statistics | {"known": {}}})


# --- the accepted results --------------------------------------------------------------------------


def test_both_pipelines_match_and_count_alike():
    """Whoever accepts other numbers must not hide a difference in matching or counting, which there is no reason for."""
    summary = json.loads((HERE / "expected_snakeflow.json").read_text())
    for setting, result in summary["settings"].items():
        dictionary = result["dictionary"]
        assert dictionary["with the same oligo"] / dictionary["in both"] >= 0.999, setting
        assert result["counts"]["K562"]["equal counts"] == 1, setting
        for kind, least in (("activity", 0.99), ("skew", 0.95)):
            found = result[kind]["K562"][run_snakeflow.SAME_RULE]
            assert found["correlation"] >= least and found["ratio of effects"] == pytest.approx(1, abs=0.1), (setting, kind)
