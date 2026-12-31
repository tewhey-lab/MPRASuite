"""A small simulated library, fitted end to end by `mprasuite barcode-model`.

Small enough to run in a test, large enough that the EM has something to learn: the RNA fit needs oligos
with at least thirty barcodes, so there is no useful smaller version. Counts are drawn the way the model
says they come about -- a Poisson number of molecules, each amplified -- which is what lets the test ask
whether the planted activities and skews come back, not only whether the code runs.
"""

from __future__ import annotations

import gzip
import json
from pathlib import Path

import numpy as np
import pandas as pd

# Sized so that the calibration runs, not only the part that is cheap. `calibrate.between` wants 60 barcodes
# on an oligo and 200 active oligos before it will measure anything; with the 110 pairs and 44 barcodes this
# had before, it returned "could not be measured" on every run here, so the path that carries the
# between-replicate variance into the activity test was never executed at all.
#
# Its *skew* half needs 200 pairs with an active allele, which at a realistic active share of a third would
# take about 570 variants and roughly triple what is already the slowest test in the suite. That half is
# covered directly instead, in `tests/unit/test_barcode.py`, on arrays built for it.
PAIRS = 360  # variants; each has a reference and an alternative oligo
CONTROLS = 120  # negative controls, so that there is something inactive to centre on
BARCODES = 64  # per oligo
PLASMID, RNA = 3, 3  # replicates


def simulate(seed: int = 7) -> dict:
    """Counts of every barcode, plus the activity and skew each oligo was given."""
    rng = np.random.default_rng(seed)
    oligos = []
    for i in range(PAIRS):
        for allele in ("ref", "alt"):
            oligos.append({"ID": f"v{i}_{allele}", "SNP": f"s{i}", "allele": allele, "project": "T2D"})
    for i in range(CONTROLS):
        oligos.append({"ID": f"c{i}", "SNP": "NA", "allele": "ref", "project": "neg"})
    table = pd.DataFrame(oligos)

    # a third of the variants sit in an active element; a third of those have a real skew
    activity = np.zeros(len(table))
    skew = np.zeros(PAIRS)
    active = rng.random(PAIRS) < 0.35
    skewed = active & (rng.random(PAIRS) < 0.4)
    skew[skewed] = rng.normal(0, 1.1, skewed.sum())
    for i in range(PAIRS):
        base = rng.normal(2.2, 0.6) if active[i] else rng.normal(0, 0.25)
        activity[2 * i] = base - skew[i] / 2
        activity[2 * i + 1] = base + skew[i] / 2
    activity[2 * PAIRS :] = 0.0  # the negative controls really are null, so the test of them means something

    rows = []
    # How much of each oligo is in the pool. The two alleles of a variant are built from the same
    # oligonucleotide pool and come out nearly equally abundant -- about 0.06 log2 apart in OL26. The model
    # relies on that, so a simulation that drew the two independently would be testing it against data no
    # library produces, and its p-values would come out too small exactly as docs/STATISTICS.md says.
    abundance = np.empty(len(table))
    for i in range(PAIRS):
        shared, apart = rng.normal(0, 0.45), rng.normal(0, 0.06)
        abundance[2 * i], abundance[2 * i + 1] = shared - apart / 2, shared + apart / 2
    abundance[2 * PAIRS :] = rng.normal(0, 0.45, CONTROLS)
    for row in range(len(table)):
        effect = rng.normal(0, 0.3, BARCODES)  # the effect of each barcode
        amount = 2.0 ** (abundance[row] + effect)
        dna = rng.poisson(4.0 * amount[:, None], (BARCODES, PLASMID)) * rng.integers(1, 4, (BARCODES, PLASMID))
        rate = amount * 2.0 ** activity[row]
        rna = rng.poisson(3.0 * rate[:, None], (BARCODES, RNA)) * rng.integers(1, 4, (BARCODES, RNA))
        for b in range(BARCODES):
            rows.append([f"BC{row:05d}{b:03d}", table["ID"][row], *dna[b], *rna[b]])
    columns = ["Barcode", "Oligo"] + [f"plasmid_r{i + 1}" for i in range(PLASMID)] + [f"k562_r{i + 1}" for i in range(RNA)]
    counts = pd.DataFrame(rows, columns=columns)
    counts = counts[counts[columns[2:]].to_numpy().any(axis=1)]
    return {"counts": counts, "attributes": table, "activity": activity, "skew": skew, "skewed": skewed}


def write_inputs(outdir: Path, data: dict) -> dict:
    """The three files the command takes, and a dictionary for the barcode classes."""
    outdir.mkdir(parents=True, exist_ok=True)
    counts = outdir / "SIM.count.gz"
    with gzip.open(counts, "wt") as handle:
        data["counts"].to_csv(handle, sep="\t", index=False)

    condition = outdir / "SIM_condition.txt"
    lines = [f"plasmid_r{i + 1}\tDNA" for i in range(PLASMID)] + [f"k562_r{i + 1}\tK562" for i in range(RNA)]
    condition.write_text("\n".join(lines) + "\n")

    attributes = outdir / "SIM_attributes.tsv"
    table = data["attributes"]
    # the two alleles of a variant must agree on chr, pos and the alleles, or they are not a pair
    row = np.arange(len(table))
    position = np.where(row < 2 * PAIRS, 100 + row // 2, 100 + PAIRS + (row - 2 * PAIRS))
    pd.DataFrame({
        "ID": table["ID"], "SNP": table["SNP"], "chr": 1, "snp_pos": position,
        "ref_allele": "A", "alt_allele": "G", "Allele": table["allele"], "window": "center",
        "strand": "fwd", "Project": table["project"],
    }).to_csv(attributes, sep="\t", index=False)  # fmt: skip

    # the fourth field is the reads a barcode had in the dictionary
    rng = np.random.default_rng(11)
    dictionary = outdir / "SIM.ct.parsed"
    names = data["counts"]["Barcode"].to_numpy()
    reads = rng.integers(1, 60, len(names))
    with open(dictionary, "w") as handle:
        handle.writelines(f"{name}\tx\t{count}\t{count}\t2\t2\t0.1\t*\t*\tNA\n" for name, count in zip(names, reads))
    return {"counts": counts, "condition": condition, "attributes": attributes, "dictionary": dictionary}


def simulate_and_run(tmp_path: Path, prior: bool = False) -> dict:
    """Run the command on a simulated library and read back what it wrote."""
    from click.testing import CliRunner

    from mprasuite.barcode.cli import barcode_model

    data = simulate()
    files = write_inputs(tmp_path / "input", data)
    outdir = tmp_path / "out"
    arguments = [
        "--counts", str(files["counts"]),
        "--condition", str(files["condition"]),
        "--attributes", str(files["attributes"]),
        "--dictionary", str(files["dictionary"]),
        "--id", "SIM", "--outdir", str(outdir),
        "--fit-cache", str(tmp_path / "fits"),
        "--sample", "20000", "--neg-ctrl", "neg", "--pos-ctrl", "pos",
    ]  # fmt: skip
    if prior:
        arguments.append("--prior")
    result = CliRunner().invoke(barcode_model, arguments, catch_exceptions=False)
    assert result.exit_code == 0, result.output
    summary = json.loads((outdir / "SIM.barcode_model.json").read_text())
    tables = {}
    for kind in ("activity", "emvar"):
        path = next(iter(summary["cells"].values()))["files"][kind]
        tables["skew" if kind == "emvar" else kind] = pd.read_csv(path, sep="\t")
    return {**tables, "summary": summary, "outdir": outdir, "truth": data, "output": result.output}
