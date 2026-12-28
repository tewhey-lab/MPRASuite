#!/usr/bin/env python3
"""What the p-values and the hold-out are worth, for docs/COMPATIBILITY.md, from released ENCODE files.

    python tests/encode/barcode_evidence.py --truth DIR halves OL26 K562
        Split the barcodes of every oligo at random into two halves and compare them like the two alleles of a variant.
        Every difference that is called is false. Add --unpaired to test the unpaired model.
    python tests/encode/barcode_evidence.py --truth DIR shuffled OL26 K562
        Shuffle the barcodes of every variant between its alleles. How many are then as significant as the calls in the real library?
    python tests/encode/barcode_evidence.py --truth DIR power OL26 K562
        How many skews of a given size would be supported by the barcodes, with 10 to 200 barcodes for each allele? In oligos with an activity (log2) of 2;
        give another one with --activity. OL41, OL41B and OL42, too.
    python tests/encode/barcode_evidence.py --truth DIR libraries --outdir DIR
        Variants that OL26 and OL31 share, each with its own barcodes: do calls in one library show up in the other?

DIR is filled by fetch.py. Each takes a few minutes and up to 6 GB of memory.
"""

import argparse
import tempfile
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.sparse import coo_array
from scipy.sparse.csgraph import connected_components

from mprasuite.deseq import p_adjust
from mprasuite.model.activity import fit_activity, normalize
from mprasuite.model.errors import hold_out
from mprasuite.model.inputs import PLASMID, Barcodes, Samples, read_counts
from mprasuite.model.pipeline import load_library, run_model
from mprasuite.model.skew import Pairs, glm_table, pair_alleles
from mprasuite.presets import options

# cell type -> accessions of the count table and of the released variant effects
LIBRARIES = {
    "OL26": {"A549": ("ENCFF170ZCE", "ENCFF023ITH"), "GM12878": ("ENCFF612QAE", None), "HepG2": ("ENCFF933XSH", "ENCFF797YQL"),
             "K562": ("ENCFF118YOD", "ENCFF262PXE"), "SKNSH": ("ENCFF330UMC", "ENCFF465ICY")},
    "OL31": {"A549": ("ENCFF307HBZ", "ENCFF514YKU"), "GM12878": ("ENCFF359KJL", "ENCFF133LIK"),
             "HepG2": ("ENCFF035HKU", "ENCFF629BDS"), "K562": ("ENCFF759PPO", "ENCFF793IQS"),
             "SKNSH": ("ENCFF771HPB", "ENCFF153VGD")},
    "OL41": {"SKNSH": ("ENCFF440YVF", "ENCFF471LFG")},
    "OL41B": {"HCT116": ("ENCFF476FXK", "ENCFF320QAF"), "HepG2": ("ENCFF927USI", "ENCFF810EGX")},
    "OL42": {"HCT116": ("ENCFF792IHA", "ENCFF142YIU"), "HepG2": ("ENCFF112HAT", "ENCFF592VHT"), "SKNSH": ("ENCFF742ENC", "ENCFF796IFY")},
}  # fmt: skip
# an activity table, whose first columns are the attributes, and the names of the controls
ATTRIBUTES = {"OL26": ("ENCFF106TMP", "Ctrl_neg", "Ctrl_exp"), "OL31": ("ENCFF842RUM", "ctrl_neg", "ctrl_pos"), "OL41": ("ENCFF094EUR", "ctrl_neg", "ctrl_pos"),
              "OL41B": ("ENCFF734CRQ", "ctrl_neg", "ctrl_pos"), "OL42": ("ENCFF539GVZ", "ctrl_neg", "ctrl_pos")}  # fmt: skip
SHARED = ("OL26", "OL31")  # have variants in common


def samples_of(tables: dict[str, Path]) -> Samples:
    """Replicates from the headers of the count tables."""
    cells = {}
    for cell, path in tables.items():
        header = pd.read_csv(path, sep="\t", nrows=0).columns
        cells |= {name: "DNA" if name.startswith("plasmid") else cell for name in header if name[-3:-1] == "_r"}
    return Samples(list(cells), np.array(list(cells.values()), dtype=object), sorted(tables, key=str.lower))


def supported(skew: pd.DataFrame) -> pd.Series:
    """What has the same FDR of 10% by the hold-out p-values."""
    return skew["Skew_logFDR_holdout"] >= 1


def modelled(parts: list, oligos: int, pairs: Pairs, samples: Samples, cell: str, paired: bool = True) -> pd.DataFrame:
    """The allelic skew by the default model. `parts` are rows of the count matrix and counts of the barcodes."""
    matrix = np.zeros((oligos, len(samples.names)), dtype=np.int64)
    for rows, counts in parts:
        for j in range(len(samples.names)):
            matrix[:, j] += np.bincount(rows, counts[:, j], oligos).astype(np.int64)
    everything = np.ones(oligos, dtype=bool)
    size_factors = normalize(matrix, samples, everything, everything, warn=print).size_factors
    holdout = hold_out([Barcodes(samples.names, parts)], matrix / size_factors, size_factors, samples, cell)
    activity, _ = fit_activity(matrix, matrix / size_factors, samples, size_factors, cell, holdout=holdout, legacy=False, warn=print)
    return glm_table(pairs, activity, matrix, size_factors, samples, cell, paired=paired, holdout=holdout, correction="BH", cutoff=0.01, warn=print)[0]


def halves(truth: Path, library: str, cell: str, paired: bool, seed: int = 1) -> None:
    path = truth / library / f"{LIBRARIES[library][cell][0]}.tsv"
    samples = samples_of({cell: path})
    whole = read_counts([path], samples, keep_barcodes=True)
    rng, oligos = np.random.default_rng(seed), len(whole.oligos)
    # row 2 i and 2 i + 1 of the new count matrix are the halves of oligo i
    parts = [(2 * rows + rng.integers(0, 2, len(rows), dtype=np.int32), counts) for rows, counts in in_order(whole.barcodes[0], samples)]
    ids = [f"{i}:{allele}" for i in range(oligos) for allele in ("ref", "alt")]
    table = pd.DataFrame({"ID": ids, "SNP": np.arange(oligos).repeat(2).astype(str), "allele": ["ref", "alt"] * oligos})
    table = table.assign(chr="1", pos=1, ref_allele="A", alt_allele="G", window="c", strand="fwd", haplotype="ref")
    skew = modelled(parts, 2 * oligos, pair_alleles(table, np.arange(2 * oligos)), samples, cell, paired)
    print(f"{library} {cell}: {skew['Skew_logP'].notna().sum()} pairs of halves")
    for name, column in (("of all", "Skew_logFDR"), ("of those with an active half", "Skew_logFDR_act")):
        called = skew[column] >= 1
        print(f"  called at an FDR of 10%, {name}: {called.sum()}, supported by the barcodes: {(called & supported(skew)).sum()}")
    for name in ("Skew_logP", "Skew_logP_holdout"):
        p = 10 ** -skew[name].dropna()
        print(f"  {name}: p < 0.05 in {(p < 0.05).mean():.1%}, p < 0.01 in {(p < 0.01).mean():.2%}, smallest FDR {p_adjust(p).min():.2g}")


def in_order(barcodes: Barcodes, samples: Samples) -> list[tuple[np.ndarray, np.ndarray]]:
    """The parts of a table of barcodes with the replicates in the order of `samples`."""
    columns = [barcodes.names.index(name) for name in samples.names]
    return [(rows, counts[:, columns]) for rows, counts in barcodes.parts]


def write_attributes(truth: Path, library: str, folder: Path) -> tuple[Path, str, str]:
    """The attributes, which are the first columns of an activity table, and the names of the controls."""
    accession, neg_ctrl, pos_ctrl = ATTRIBUTES[library]
    table = pd.read_csv(truth / library / f"{accession}.tsv", sep="\t", dtype=str, keep_default_na=False)
    table.iloc[:, :11].to_csv(folder / "attributes.tsv", sep="\t", index=False)
    return folder / "attributes.tsv", neg_ctrl, pos_ctrl


def shuffled(truth: Path, library: str, cell: str, seed: int = 1) -> None:
    path = truth / library / f"{LIBRARIES[library][cell][0]}.tsv"
    samples = samples_of({cell: path})
    with tempfile.TemporaryDirectory() as folder:
        data = load_library(samples, [path], *write_attributes(truth, library, Path(folder)), library, False, False, True)
    pairs, oligos = pair_alleles(data.attributes, data.attribute_rows), len(data.counts.oligos)
    parts = in_order(data.counts.barcodes[0], samples)
    real = modelled(parts, oligos, pairs, samples, cell)
    # variants that share an oligo are connected, and the barcodes of all their alleles are shuffled together
    ref, alt = pairs.ref[pairs.complete], pairs.alt[pairs.complete]
    group = connected_components(coo_array((np.ones(len(ref)), (ref, alt)), shape=(oligos, oligos)), directed=False)[1]
    rows, counts = (np.concatenate(arrays) for arrays in zip(*parts))
    seen = counts.any(axis=1)
    rows, counts = rows[seen], counts[seen]
    before, after = np.argsort(group[rows], kind="stable"), np.lexsort((np.random.default_rng(seed).random(len(rows)), group[rows]))
    new = np.empty_like(rows)
    new[before] = rows[after]
    null = modelled([(new, counts)], oligos, pairs, samples, cell)
    called, held_out = real["Skew_logFDR_act"] >= 1, supported(real)
    again = null["Skew_logFDR_act"].notna() & (null["Skew_logP"] >= real["Skew_logP"][called].min())
    both = again & (null["Skew_logP_holdout"] >= real["Skew_logP_holdout"][held_out].min())
    print(f"{library} {cell}: called {called.sum()}, without any skew {again.sum()} = {again.sum() / called.sum():.1%}; supported by the barcodes "
          f"{(called & held_out).sum()}, without any skew {both.sum()} = {both.sum() / (called & held_out).sum():.1%}")  # fmt: skip


def power(truth: Path, library: str, cell: str, level: float, seed: int = 1, tests: int = 8000) -> None:
    path = truth / library / f"{LIBRARIES[library][cell][0]}.tsv"
    samples = samples_of({cell: path})
    with tempfile.TemporaryDirectory() as folder:
        data = load_library(samples, [path], *write_attributes(truth, library, Path(folder)), library, False, False, True)
    parts, oligos = in_order(data.counts.barcodes[0], samples), len(data.counts.oligos)
    real = modelled(parts, oligos, pair_alleles(data.attributes, data.attribute_rows), samples, cell)
    limit = real["Skew_logP_holdout"][supported(real)].min()
    # barcodes with reads, of oligos with about this activity that have at least 50 of them
    rows, counts = (np.concatenate(arrays) for arrays in zip(*parts))
    rows, counts = rows[counts.any(axis=1)], counts[counts.any(axis=1)]
    matrix = np.stack([np.bincount(rows, column, oligos) for column in counts.T], axis=1).astype(np.int64)
    everything = np.ones(oligos, dtype=bool)
    size_factors = normalize(matrix, samples, everything, everything, warn=print).size_factors
    dna, rna = samples.columns(PLASMID), samples.columns(cell)

    def activity(matrix: np.ndarray) -> np.ndarray:
        with np.errstate(divide="ignore", invalid="ignore"):
            return np.log2((matrix / size_factors)[:, rna].mean(axis=1) / (matrix / size_factors)[:, dna].mean(axis=1))

    number = np.bincount(rows, minlength=oligos)
    pool = counts[((np.abs(activity(matrix) - level) < 0.1) & (number >= 50))[rows]]
    print(f"{library} {cell}: {len(pool)} barcodes of oligos with an activity of {level:g}, with {pool[:, dna].mean():.1f} DNA and {pool[:, rna].mean():.1f} RNA reads per replicate; "
          f"supported from a hold-out p-value of {10**-limit:.2g}")  # fmt: skip
    rng = np.random.default_rng(seed)
    for n in (10, 20, 30, 50, 100, 200):
        rows = np.repeat(np.arange(2 * tests), n)
        counts = pool[rng.integers(0, len(pool), len(rows))]
        matrix = np.stack([np.bincount(rows, column, 2 * tests) for column in counts.T], axis=1)
        holdout = hold_out([Barcodes(samples.names, [(rows, counts)])], matrix / size_factors, size_factors, samples, cell)
        first, second = np.arange(tests), np.arange(tests, 2 * tests)
        difference, skew = holdout[second].minus(holdout[first]), activity(matrix)[second] - activity(matrix)[first]
        shares = [(difference.test(skew + np.log2(fold))[1] >= limit).mean() for fold in (1, 1.5, 2, 4)]
        print(f"  {n:3d} barcodes per allele: " + ", ".join(f"{f}-fold {s:.1%}" for f, s in zip((1, 1.5, 2, 4), shares)), flush=True)


def read_variants(path: Path) -> pd.DataFrame:
    return pd.read_csv(path, sep="\t", index_col="ID", low_memory=False)


def libraries(truth: Path, outdir: Path) -> None:
    released, new = {}, {}
    for library in SHARED:
        folder, cells = truth / library, LIBRARIES[library]
        tables = {cell: folder / f"{counts}.tsv" for cell, (counts, _) in cells.items()}
        samples = samples_of(tables)
        inputs = outdir / library
        inputs.mkdir(parents=True, exist_ok=True)
        (inputs / "condition.txt").write_text("".join(f"{n}\t{c}\n" for n, c in zip(samples.names, samples.cells)))
        attributes, neg_ctrl, pos_ctrl = write_attributes(truth, library, inputs)
        run_model(counts=list(tables.values()), attributes=attributes, condition=inputs / "condition.txt",
                  library=library, outdir=inputs, neg_ctrl=neg_ctrl, pos_ctrl=pos_ctrl, preset="v2", date="20000101",
                  options=options("v2", "model"), plots=False)  # fmt: skip
        for cell, (_, variants) in cells.items():
            new[library, cell] = read_variants(inputs / f"results/{library}_{cell}_emVAR_glm_paired_20000101.out")
            if variants:
                released[library, cell] = read_variants(folder / f"{variants}.tsv")
    rows = []
    for (library, cell), here in released.items():
        there = new["OL31" if library == "OL26" else "OL26", cell]
        shared = here.index.intersection(there.index)
        here, there, v2 = here.loc[shared], there.loc[shared], new[library, cell].loc[shared]
        released_call, call = here["Skew_logFDR_act"] >= 1, v2["Skew_logFDR_act"] >= 1
        rows.append(pd.DataFrame({
            "calls": np.select([call & supported(v2), call, released_call], ["v2, supported by the barcodes", "v2, not supported", "released, not v2"], "never called"),
            "here": v2["Log2Skew"], "there": there["Log2Skew"], "p": 10 ** -there["Skew_logP"]}))  # fmt: skip
    table = pd.concat(rows).dropna()
    print(f"{table.index.nunique()} variants in both libraries")
    for calls, group in table.groupby("calls"):
        same = np.sign(group["here"]) == np.sign(group["there"])
        print(f"{calls}: {len(group)} ({group.index.nunique()} different variants), same direction in the other library {same.mean():.1%}, also p < 0.05 there "
              f"{(same & (group['p'] < 0.05)).mean():.1%}, correlation {group['here'].corr(group['there']):.2f}")  # fmt: skip


def main():
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--truth", required=True, type=Path, help="directory filled by fetch.py")
    commands = parser.add_subparsers(dest="command", required=True)
    for name in ("halves", "shuffled", "power"):
        one = commands.add_parser(name)
        one.add_argument("library", choices=LIBRARIES)
        one.add_argument("cell")
        if name == "halves":
            one.add_argument("--unpaired", action="store_true", help="as with --unpaired of the model")
        if name == "power":
            one.add_argument("--activity", type=float, default=2, help="log2, of the allele without the skew; default: %(default)s")
    commands.add_parser("libraries").add_argument("--outdir", required=True, type=Path)
    a = parser.parse_args()
    if a.command == "halves":
        halves(a.truth, a.library, a.cell, not a.unpaired)
    elif a.command == "shuffled":
        shuffled(a.truth, a.library, a.cell)
    elif a.command == "power":
        power(a.truth, a.library, a.cell, a.activity)
    else:
        libraries(a.truth, a.outdir)


if __name__ == "__main__":
    main()
