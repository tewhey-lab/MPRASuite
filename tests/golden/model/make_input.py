#!/usr/bin/env python3
"""Write the input of the golden model tests: a small library with every awkward case we know of.

    python make_input.py        writes input/{library.count.gz, *.attributes, condition.txt}

The files are committed; rerun only to change the cases, then regenerate expected/ with run_legacy.sh.
"""

import gzip
from pathlib import Path

import numpy as np

OUT = Path(__file__).parent / "input"
SAMPLES = {
    "plasmid_r1": "DNA", "plasmid_r2": "DNA", "plasmid_r3": "DNA",
    "k562_r1": "K562", "k562_r2": "K562", "k562_r3": "K562",
    "hepg2_r1": "HepG2", "hepg2_r2": "HepG2", "hepg2_r3": "HepG2", "hepg2_r4": "HepG2",
}  # fmt: skip
HEADER = ["ID", "SNP", "chr", "snp_pos", "ref_allele", "alt_allele", "Allele", "window", "strand", "Project",
          "Haplotype", "md-tag", "1kg_af"]  # fmt: skip

rng = np.random.default_rng(753)
attributes, oligos = [], {}  # oligos: name in the count table -> {cell type: activity, factor}


def add(oligo, snp, chrom, pos, ref, alt, allele, window, project, haplotype="ref", log2fc=None, **zero):
    """One attributes row and one oligo. `zero` lists cell types without a single read."""
    frequency = ["0.50", "1e-05", "NA", "", "0.1234567890123456"][rng.integers(5)]
    attributes.append([oligo, snp, chrom, pos, ref, alt, allele, window, "fwd", project, haplotype, "210", frequency])
    active = rng.random() < 0.25
    base = rng.normal(0, 0.12) + (rng.gamma(2, 0.8) if active else 0) if log2fc is None else log2fc
    oligos[oligo] = {"K562": base, "HepG2": base + rng.normal(0, 0.3 if active else 0.05), "zero": zero.get("zero", ())}
    return base


def variant(snp, chrom, pos, ref, alt, window="center", project="T2D", haplotype="ref", suffix="", **kwargs):
    code = {"center": "wC", "left": "wL", "right": "wR"}[window]
    base = add(f"{snp}:R:{code}{suffix}", snp, chrom, pos, ref, alt, "ref", window, project, haplotype)
    skew = rng.normal(0, 0.8) if rng.random() < 0.3 else rng.normal(0, 0.05)
    add(f"{snp}:A:{code}{suffix}", snp, chrom, kwargs.pop("alt_pos", pos), ref, alt, "alt", window, project, haplotype,
        log2fc=base + skew, **kwargs)  # fmt: skip


for i in range(66):
    chrom = str(rng.choice([*range(1, 23), "X"]))
    pos = int(rng.integers(1_000_000, 90_000_000))
    ref, alt = rng.choice([("A", "G"), ("C", "T"), ("G", "GAC"), ("TCA", "T")])
    project = ["T2D", "T2D", "LIPID", "T2D,LIPID"][rng.integers(4)]
    variant(f"{chrom}:{pos}:{ref}:{alt}", chrom, pos, ref, alt, project=project)
for i in range(8):
    pos = int(rng.integers(1_000_000, 90_000_000))
    for window in ("left", "center", "right"):
        variant(f"7:{pos}:G:C", "7", pos, "G", "C", window)
# a variant tested on two alternative haplotypes: four oligos share one key and cannot be paired
for suffix in (":Alt_1", ":Alt_2"):
    variant("9:5000:A:C", "9", 5000, "A", "C", haplotype="alt", suffix=suffix)
# names that differ only in case: sorting by SNP and sorting by the joined key disagree
variant("snpa1", "2", 200, "A", "G", "right")
variant("snpA1", "2", 100, "A", "G", "center")
# alleles that disagree on the position
variant("3:777:C:A", "3", 777, "C", "A", alt_pos=778)
# oligos without reads in some or all cell types
variant("4:1:C:A", "4", 1, "C", "A", zero=("DNA", "K562"))  # no skew can be estimated in K562
variant("4:2:C:A", "4", 2, "C", "A", zero=("K562",))
variant("4:3:C:A", "4", 3, "C", "A", zero=("DNA", "K562", "HepG2"))
variant("4:4:C:A", "4", 4, "C", "A")
variant("4:5:C:A", "4", 5, "C", "A")
for allele in "RA":
    oligos[f"4:4:C:A:{allele}:wC"]["zero"] = ("DNA", "K562")
for i in range(32):
    add(f"neg_{i:02d}", "NA", "NA", "NA", "NA", "NA", "NA", "NA", "negCtrl", "NA", log2fc=rng.normal(0, 0.1))
for i in range(10):
    add(f"pos_{i:02d}", "NA", "NA", "NA", "NA", "NA", "NA", "NA", "expCtrl" if i else "expCtrl,T2D", "NA",
        log2fc=rng.uniform(2, 5))  # fmt: skip

# never detected
del oligos["4:5:C:A:A:wC"], oligos["neg_31"]
# identical sequences are one oligo in the counts
for a, b in (("neg_00", "neg_01"), ("7:%s", None), ("pos_01", "pos_02")):
    if b is None:
        a, b = [o for o in oligos if o.startswith("7:") and o.endswith(":R:wL")][:2]
    oligos[f"({a};{b})"] = oligos.pop(a)
    del oligos[b]
# in the counts but not in the attributes
oligos["contaminant"] = {"K562": 0.0, "HepG2": 0.0, "zero": ()}

# Oligos of which one RNA replicate has nearly all reads: DESeq2's regression does not converge. The counts of the
# reference alleles are those of 16:295795:T:C:A:wL and 11:19255665:A:G:R:wL in OL26. The second has no plasmid
# reads, so its fold change is extreme and stretches the grid on which the old model looks for the summit.
JACKPOTS = {
    "5:1:G:T:R:wC": [15, 29, 34, 153, 0, 0, 31, 31, 52, 31],
    "5:1:G:T:A:wC": [18, 25, 30, 17, 12, 14, 31, 35, 48, 29],
    "5:2:G:T:R:wC": [0, 0, 0, 0, 0, 282, 0, 6, 0, 18],
    "5:2:G:T:A:wC": [21, 30, 27, 25, 14, 31, 19, 40, 22, 33],
}
for oligo in JACKPOTS:
    snp, allele = oligo[:7], {"R": "ref", "A": "alt"}[oligo[8]]
    attributes.append([oligo, snp, "5", int(snp[2]), "G", "T", allele, "center", "fwd", "T2D", "ref", "210", "NA"])

OUT.mkdir(exist_ok=True)
with open(OUT / "condition.txt", "w") as fh:
    fh.writelines(f"{name}\t{cell}\n" for name, cell in SAMPLES.items())

# several.attributes: oligos in several projects, one of them listed once per project
rows = [r for r in attributes]
i = next(i for i, r in enumerate(rows) if r[9] == "T2D,LIPID")
rows[i : i + 1] = [[*rows[i][:9], p, *rows[i][10:]] for p in ("T2D", "LIPID")]
with open(OUT / "several.attributes", "w") as fh:
    fh.writelines("\t".join(map(str, r)) + "\n" for r in [HEADER, *rows])
# single.attributes: one project each, extra columns that the BED file uses
with open(OUT / "single.attributes", "w") as fh:
    fh.write("\t".join([*HEADER, "start", "stop"]) + "\n")
    for r in attributes:
        span = ["", ""] if r[3] == "NA" else [r[3] - 100, r[3] + 100]
        fh.write("\t".join(map(str, [*r[:9], r[9].split(",")[0], *r[10:], *span])) + "\n")

# plain.attributes: only oligos with their own row in the counts. The original normalisation method "nc"
# stops with an error when a negative control was never counted or shares its row with another oligo.
with open(OUT / "single.attributes") as fh, open(OUT / "plain.attributes", "w") as out:
    out.write(next(fh))
    out.writelines(line for line in fh if line.split("\t")[0] in {*oligos, *JACKPOTS})

# consistent.attributes: without what the original program cannot process as it should. Alleles agree on their position, and
# there are no variants on two haplotypes that are both called "alt". In named.attributes, these have names of their own.
rows = [line.split("\t") for line in (OUT / "single.attributes").read_text().replace("\t778\t", "\t777\t").splitlines()]
haplotype = rows[0].index("Haplotype")
with open(OUT / "consistent.attributes", "w") as consistent, open(OUT / "named.attributes", "w") as named:
    for row in rows:
        if ":Alt_" in row[0]:
            row[haplotype] = row[0].rpartition(":")[2]
        else:
            consistent.write("\t".join(row) + "\n")
        named.write("\t".join(row) + "\n")

depth = {s: d for s, d in zip(SAMPLES, (1.0, 1.3, 0.8, 1.1, 0.7, 1.4, 0.9, 1.2, 0.35, 1.0))}
names = list(oligos)
rng.shuffle(names)
with open(OUT / "library.count.gz", "wb") as raw, gzip.GzipFile(fileobj=raw, mode="wb", mtime=0) as fh:
    fh.write(("\t".join(["Barcode", "Oligo", "Error", "CIGAR", "cs", "Aln_Start:Stop", *SAMPLES]) + "\n").encode())
    for name in names:
        oligo = oligos[name]
        abundance = rng.lognormal(3.2, 0.9)
        for _ in range(rng.integers(3, 9)):
            share = rng.lognormal(0, 0.6)
            counts = []
            for sample, cell in SAMPLES.items():
                noise = rng.gamma(1 / 0.02, 0.02) if cell == "DNA" else rng.gamma(1 / 0.15, 0.15)
                mean = abundance * share * depth[sample] * 2 ** oligo.get(cell, 0) * noise
                counts.append(0 if cell in oligo["zero"] else rng.poisson(mean))
            barcode = "".join(rng.choice(list("ACGT"), 20))
            fh.write(("\t".join([barcode, name, "0", "200M", ":200", "1:200", *map(str, counts)]) + "\n").encode())
    for barcode, (name, counts) in zip(("A" * 20, "C" * 20, "G" * 20, "T" * 20), JACKPOTS.items()):
        fh.write(("\t".join([barcode, name, "0", "200M", ":200", "1:200", *map(str, counts)]) + "\n").encode())
