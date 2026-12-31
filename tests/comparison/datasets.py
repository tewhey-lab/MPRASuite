"""Libraries with a known answer, made from the barcodes of a real one.

`skew`      Every oligo becomes a variant, or 60,000 of them in a larger library: its barcodes are divided at random between a reference and an
            alternative allele. Both have the same sequence, so there is no skew. In every fifth variant, RNA reads of one allele are taken
            away at random, which gives a known skew.
`activity`  Barcodes of inactive oligos are dealt out at random to new oligos, which therefore all have the same activity, zero. Some of
            these then lose RNA reads at random, which makes them less active to a known degree, and others plasmid reads, which makes them
            more active. One in ten of the inactive ones is a negative control.

`shuffled`  The library as it is, but the barcodes of the two alleles of each variant are shuffled between them. Activities, numbers of barcodes and reads
            stay, and no skew is left. What passes the p-value of the real calls here is a false one.

The noise is that of the experiment: barcodes that are always high or low, single barcodes with most of the reads, differences between
replicates. No model of the noise is involved, which could favour the method that uses the same one. Alleles and oligos without an effect keep
all their reads: fewer would harm the methods most that need reads for every barcode.
"""

from __future__ import annotations

import gzip
import io
from dataclasses import dataclass, replace
from pathlib import Path

import numpy as np
import pandas as pd

COLUMNS = ["ID", "SNP", "chr", "pos", "ref_allele", "alt_allele", "allele", "window", "strand", "project", "haplotype"]
TESTED = "tested"
SKEWS = (0.25, 0.5, 1.0, 2.0)  # log2, in either direction
# log2. 1.5 is here because the v2 activity floor is one doubling: without a planted effect between the
# floor and 2.0, the only moderate level is 1.0, which sits exactly on it, and whether an oligo is called
# there is decided by which side of the floor the estimate lands on rather than by the test. 1.5 is in
# both directions because the floor is |log2FoldChange| >= fold, so the repressive side needs a level
# above it too; before this, no planted repression cleared the floor at all.
ACTIVITIES = (-1.5, -1.0, -0.5, 0.5, 1.0, 1.5, 2.0)  # log2


@dataclass(frozen=True)
class Reads:
    """Counts of the barcodes of the plasmid and one cell type."""

    oligo: np.ndarray  # number of the oligo of each barcode
    counts: np.ndarray  # barcodes x replicates
    replicates: list[str]
    rna: np.ndarray  # True for replicates of the cell type, False for plasmid

    def thinned(self, rng, effect: np.ndarray, plasmid: bool = False) -> Reads:
        """Gives each barcode a log2 `effect` on RNA over DNA, by taking away RNA reads where it is negative. Where it is positive, plasmid
        reads are taken away, but only if `plasmid`."""
        counts = self.counts.copy()
        counts[:, self.rna] = rng.binomial(counts[:, self.rna], 2.0 ** np.minimum(effect, 0)[:, None])
        if plasmid:
            counts[:, ~self.rna] = rng.binomial(counts[:, ~self.rna], 2.0 ** -np.maximum(effect, 0)[:, None])
        return replace(self, counts=counts)

    def first(self, number: int) -> Reads:
        """Only the first replicates of the plasmid and of the cell type."""
        chosen = np.concatenate([np.flatnonzero(self.rna == rna)[:number] for rna in (False, True)])
        return Reads(self.oligo, self.counts[:, chosen], [self.replicates[i] for i in chosen], self.rna[chosen])

    def by_oligo(self, material: np.ndarray) -> np.ndarray:
        return np.bincount(self.oligo, self.counts[:, material].sum(axis=1))


@dataclass(frozen=True)
class Library:
    """Reads of a library with a known answer. A variant has the oligos 2i (reference allele) and 2i + 1 (alternative)."""

    kind: str
    reads: Reads
    truth: np.ndarray  # log2 activity of each oligo, or log2 skew of each variant
    control: np.ndarray | None = None


def read(counts: str | Path, condition: str | Path, cell: str) -> Reads:
    kinds = dict(line.split("\t") for line in Path(condition).read_text().splitlines())
    replicates = [name for name, kind in kinds.items() if kind in ("DNA", cell)]
    table = pd.read_csv(counts, sep="\t", usecols=["Oligo", *replicates], dtype=dict.fromkeys(replicates, np.int32))
    codes, _ = pd.factorize(table["Oligo"])
    return Reads(codes, table[replicates].to_numpy(), replicates, np.array([kinds[r] == cell for r in replicates]))


def with_skew(rng, reads: Reads, share: float = 0.2, fewest: int = 10, most: int = 60_000) -> Library:
    """`share` of the variants have a skew. Alleles have at least `fewest` barcodes."""
    enough = np.bincount(reads.oligo) >= 2 * fewest
    if enough.sum() > most:
        enough[rng.permutation(np.flatnonzero(enough))[most:]] = False
    kept = enough[reads.oligo]
    variant = (np.cumsum(enough) - 1)[reads.oligo[kept]]
    # equal halves: every other barcode of a random order within the oligo
    order = np.lexsort((rng.random(len(variant)), variant))
    place = np.arange(len(variant)) - np.searchsorted(variant[order], variant[order])
    alternative = np.empty(len(variant), dtype=int)
    alternative[order] = place % 2
    skew = np.zeros(enough.sum())
    chosen = rng.random(len(skew)) < share
    skew[chosen] = rng.choice(SKEWS, chosen.sum()) * rng.choice([-1, 1], chosen.sum())
    # the allele that is to be lower loses reads
    effect = np.where(alternative == (skew[variant] < 0), -np.abs(skew[variant]), 0.0)
    halves = replace(reads, oligo=2 * variant + alternative, counts=reads.counts[kept])
    return Library("skew", halves.thinned(rng, effect), skew)


def inactive_oligos(reads: Reads, fewest: int = 10, width: float = 0.25) -> np.ndarray:
    """Oligos near the peak of the distribution of activities, which is where the inactive ones are."""
    rna, dna = reads.by_oligo(reads.rna), reads.by_oligo(~reads.rna)
    usable = (np.bincount(reads.oligo) >= fewest) & (rna > 0) & (dna > 0)
    ratio = np.full(len(usable), np.nan)
    ratio[usable] = np.log2(rna[usable] / dna[usable])
    values = np.sort(ratio[usable])
    part = max(1, len(values) // 4)  # the narrowest interval with a quarter of the oligos
    start = np.argmin(values[part:] - values[:-part])
    return usable & (np.abs(ratio - np.median(values[start : start + part])) < width)


def with_activity(rng, reads: Reads, share: float = 0.3, fewest: int = 10, most: int = 20_000) -> Library:
    """`share` of the oligos are active. The new oligos have as many barcodes as the inactive ones have."""
    inactive = inactive_oligos(reads, fewest)
    pool = rng.permutation(np.flatnonzero(inactive[reads.oligo]))
    sizes = rng.choice(np.bincount(reads.oligo)[inactive], most)
    sizes = sizes[np.cumsum(sizes) <= len(pool)]
    oligo = np.repeat(np.arange(len(sizes)), sizes)
    activity = np.zeros(len(sizes))
    active = rng.random(len(sizes)) < share
    activity[active] = rng.choice(ACTIVITIES, active.sum())
    control = ~active & (rng.random(len(sizes)) < 0.1)
    dealt = replace(reads, oligo=oligo, counts=reads.counts[pool[: len(oligo)]])
    return Library("activity", dealt.thinned(rng, activity[oligo], plasmid=True), activity, control)


def shuffled(rng, counts: str | Path, pairs: list[tuple[str, str]]) -> pd.DataFrame:
    """The table `counts` with the barcodes of the oligos in `pairs`, by the names that they have in it, shuffled between the two. Every oligo keeps its
    number of barcodes with reads. An oligo that is in several pairs connects them, and the barcodes of all are shuffled together."""
    table = pd.read_csv(counts, sep="\t")
    barcode, oligo = table.columns[:2]
    table = table[table.iloc[:, 2:].any(axis=1)].reset_index(drop=True)
    group = {}
    for ref, alt in pairs:
        first, second = group.setdefault(ref, [ref]), group.setdefault(alt, [alt])
        if first is not second:
            first += second
            group |= dict.fromkeys(second, first)
    number = {name: i for i, names in enumerate({id(names): names for names in group.values()}.values()) for name in names}
    of = table[oligo].map(number).to_numpy(dtype=float)
    rows = np.flatnonzero(~np.isnan(of))
    labels = table[oligo].to_numpy(dtype=object)
    before, after = rows[np.argsort(of[rows], kind="stable")], rows[np.lexsort((rng.random(len(rows)), of[rows]))]
    new = labels.copy()
    new[before] = labels[after]
    return table.assign(**{oligo: new, barcode: np.arange(1, len(table) + 1)})


def replace_if_new(path: Path, content: str | bytes) -> None:
    """Leaves a file alone that has this content already: the workflows would repeat hours of work on one that looks new."""
    content = content.encode() if isinstance(content, str) else content
    if not path.exists() or path.read_bytes() != content:
        path.write_bytes(content)


def packed(table: pd.DataFrame) -> bytes:
    """A compressed table, without the time, so that equal tables give equal files."""
    out = io.BytesIO()
    with gzip.GzipFile(fileobj=out, mode="wb", compresslevel=1, mtime=0) as fh:
        table.to_csv(fh, sep="\t", index=False)
    return out.getvalue()


def write(library: Library, folder: Path, cell: str, neg_ctrl: str) -> None:
    """counts.tsv.gz, attributes.tsv, condition.txt for the pipeline, and truth.tsv."""
    folder.mkdir(parents=True, exist_ok=True)
    reads, n = library.reads, len(library.truth)
    number = np.arange(n)
    if library.kind == "activity":
        ids = [f"o{i}" for i in number]
        attributes = {"ID": ids, "SNP": ids, "pos": 1000 + number, "project": np.where(library.control, neg_ctrl, TESTED)}
        truth = {"ID": ids, "truth": library.truth}
    else:
        attributes = {"ID": [f"v{i}:{allele}" for i in number for allele in "RA"], "SNP": [f"v{i}" for i in number.repeat(2)],
                      "pos": 1000 + number.repeat(2), "ref_allele": "A", "alt_allele": "G", "allele": ["ref", "alt"] * n,
                      "project": TESTED, "haplotype": "ref"}  # fmt: skip
        truth = {"ID": [f"v{i}:R" for i in number], "truth": library.truth}
    table = pd.DataFrame({**dict.fromkeys(COLUMNS, "NA"), "chr": "1", "window": "center", "strand": "fwd", **attributes}, columns=COLUMNS)
    replace_if_new(folder / "attributes.tsv", table.to_csv(sep="\t", index=False))
    replace_if_new(folder / "truth.tsv", pd.DataFrame(truth).to_csv(sep="\t", index=False))
    replace_if_new(folder / "condition.txt", "".join(f"{r}\t{cell if rna else 'DNA'}\n" for r, rna in zip(reads.replicates, reads.rna)))
    seen = reads.counts.any(axis=1)
    counts = pd.DataFrame(reads.counts[seen], columns=reads.replicates)
    counts.insert(0, "Oligo", pd.Categorical.from_codes(reads.oligo[seen], table["ID"]))
    counts.insert(0, "Barcode", np.arange(1, len(counts) + 1))
    replace_if_new(folder / "counts.tsv.gz", packed(counts))
