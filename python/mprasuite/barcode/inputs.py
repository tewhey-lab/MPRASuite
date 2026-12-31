"""From the pipeline's own files to the arrays the barcode model works on.

The model needs what the shipped tests do not: the counts of every barcode, rather than their sum over the
oligo, and the reads each barcode has in the barcode-oligo dictionary. The counts come from the same
barcode-level `.count` table the model step already reads; the dictionary is optional, and without it every
barcode is put in one class, which costs the model the part of its accuracy that comes from knowing which
barcodes are thinly covered or likely to sit on the wrong oligo.
"""

from __future__ import annotations

from dataclasses import dataclass
from pathlib import Path

import numpy as np

from .. import rcompat
from ..model.activity import normalize
from ..model.inputs import PLASMID
from ..model.pipeline import Library
from ..model.skew import Pairs, pair_alleles

# Classes of barcodes by their reads in the dictionary: 1 (or unknown), 2, 3, 4-5, 6-8, 9-12, 13-20, 21-40,
# 41-80, more. The dictionary is sequenced before the last growth of the library in E. coli: its reads say
# roughly how much of a barcode is in the final pool, and barcodes with few reads sit on the wrong oligo
# more often. The model uses this only as a class label, never as a count.
EDGES = (2, 3, 4, 6, 9, 13, 21, 41, 81)


@dataclass
class Dataset:
    """One cell type: every barcode with its plasmid and RNA counts, and the pairs of alleles to test."""

    cell: str
    oligo: np.ndarray  # row of the count matrix for each barcode, sorted
    dna: np.ndarray  # barcodes x plasmid replicates
    rna: np.ndarray  # barcodes x RNA replicates of this cell type
    dna_size: np.ndarray  # size factor of each plasmid replicate
    rna_size: np.ndarray  # size factor of each RNA replicate
    n: int  # rows of the count matrix
    ref: np.ndarray  # count matrix row of the reference allele of each testable pair
    alt: np.ndarray
    pairs: Pairs  # every pair the attributes define, in the pipeline's own form
    testable: np.ndarray  # pairs whose two alleles were both detected; `ref` and `alt` are these
    kind: np.ndarray | None = None  # class of each barcode by its dictionary reads
    dictionary_hits: float = float("nan")  # share of barcodes the dictionary had reads for

    @property
    def replicates(self) -> int:
        return self.rna.shape[1]


def read_dictionary(path: str | Path, barcodes: np.ndarray) -> tuple[np.ndarray, float]:
    """The class of each barcode from its total reads in a `.ct.parsed` dictionary.

    The file has no header: the barcode is the first field and its total reads the fourth. Barcodes the
    dictionary does not list keep class 0, the same as those with a single read, which is what they are
    closest to. Returns the classes and the share of barcodes that were found.
    """
    reads: dict[str, int] = {}
    with rcompat.open_text(path) as handle:
        for number, line in enumerate(handle, start=1):
            fields = line.rstrip("\r\n").split("\t")
            if len(fields) < 4:
                continue
            try:
                reads[fields[0]] = int(fields[3])
            except ValueError as exc:
                raise ValueError(
                    f"{path}, line {number}: the fourth field of a dictionary is the number of reads, "
                    f"found {fields[3]!r}. Is this a .ct.parsed file?"
                ) from exc
    if not reads:
        raise ValueError(f"{path}: no usable row; a dictionary has the barcode first and its reads fourth")
    found = np.array([reads.get(str(b), 0) for b in barcodes], dtype=np.int64)
    kind = np.searchsorted(EDGES, found, side="right").astype(np.int64)
    return kind, float((found > 0).mean())


def classes(kind: np.ndarray | None) -> int:
    return 1 if kind is None else len(EDGES) + 1


def build(library: Library, cell: str, dictionary: str | Path | None = None, warn=None) -> Dataset:
    """The arrays of one cell type, from the library the model step has already read.

    `library` must have been loaded with barcodes and, for a dictionary, their sequences.
    """
    samples, counts = library.samples, library.counts
    if not counts.barcodes:
        raise ValueError(
            "the barcode model needs a barcode-level count table, with the columns Barcode and Oligo; "
            "the table given has one row per oligo, whose barcodes cannot be recovered"
        )
    n = len(counts.oligos)
    # Reviewed 31 December, REAL and not yet fixed: only the first table is read, and then every replicate
    # is looked up in it, so a library whose cell types arrive in separate --counts files (the ENCODE
    # layout) stops with "'<replicate>' is not in list". Needs the barcode tables joined on the barcode
    # text before the columns are ordered, which is more than a comment's worth of change.
    table = counts.barcodes[0]
    order = [table.names.index(name) for name in samples.names]
    rows, values = (np.concatenate(x) for x in zip(*((r, c[:, order]) for r, c in table.parts)))
    texts = np.concatenate(table.texts) if table.texts is not None else None

    # a barcode with no read anywhere carries nothing; the likelihood is conditioned on having been seen
    # Reviewed 31 December and left alone: this spans every cell type, so a barcode seen only in another
    # one is kept here. The likelihood re-filters, so no *value* changes, but `counted` (and with it the
    # 40- and 60-barcode gates) and the length of the random `half` vector do, which moves every p-value
    # stochastically. Only barcodes with no plasmid read can differ between cell types: 0.46% on OL26.
    # Before narrowing it to `cell`: this is also what makes `dna` and `dna_size` the same whichever cell
    # type is built, which is what lets `fits.py` learn the plasmid noise once per library rather than once
    # per cell type. Narrow it and those two fits stop being a property of the library, so they must be
    # keyed by cell type in the same change, or the cache starts depending on which cell type ran first.
    seen = values.any(axis=1)
    rows, values = rows[seen], values[seen]
    if texts is not None:
        texts = texts[seen]
    by = np.argsort(rows, kind="stable")
    rows, values = rows[by], values[by].astype(np.int32)
    if texts is not None:
        texts = texts[by]

    matrix = np.stack([np.bincount(rows, values[:, j], n) for j in range(len(samples.names))], axis=1).astype(np.int64)
    every = np.ones(n, dtype=bool)
    size = normalize(matrix, samples, every, every, warn=warn or (lambda _: None)).size_factors
    dna_columns, rna_columns = samples.columns(PLASMID), samples.columns(cell)
    if not len(rna_columns):
        raise ValueError(f"no replicate of cell type {cell!r} in the condition file")
    if not len(dna_columns):
        raise ValueError(f"no plasmid replicate in the condition file (cell type {PLASMID!r})")

    kind, hits = None, float("nan")
    if dictionary is not None:
        if texts is None:
            raise ValueError("the barcode sequences were not kept, so the dictionary cannot be looked up")
        kind, hits = read_dictionary(dictionary, texts)

    pairs = pair_alleles(library.attributes, library.attribute_rows)
    ok = pairs.complete
    return Dataset(
        cell=cell,
        oligo=rows.astype(np.int64),
        dna=values[:, dna_columns],
        rna=values[:, rna_columns],
        dna_size=size[dna_columns],
        rna_size=size[rna_columns],
        n=n,
        ref=np.asarray(pairs.ref[ok], dtype=np.int64),
        alt=np.asarray(pairs.alt[ok], dtype=np.int64),
        pairs=pairs,
        testable=ok,
        kind=kind,
        dictionary_hits=hits,
    )
