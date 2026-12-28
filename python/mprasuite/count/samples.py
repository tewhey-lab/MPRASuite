"""Sample sheets: the replicates of an experiment, their cell types, and which are plasmid (DNA)."""

from __future__ import annotations

import re
from dataclasses import dataclass, replace
from pathlib import Path

# Names become file names, column names and shell arguments. They are never altered, so names that R
# would change on reading (293T_r1, K562-r1) are safe here.
_NAME = re.compile(r"[A-Za-z0-9][A-Za-z0-9._+-]*")
_TABLE_COLUMNS = {"Barcode", "Oligo", "Error", "CIGAR", "MD", "cs"}


@dataclass(frozen=True)
class Sample:
    """One replicate."""

    replicate: str
    celltype: str  # "DNA" for plasmid
    material: str  # "DNA" or "RNA"
    fastqs: tuple[str, ...] = ()  # only known from the four-column layout


def read_samples(path: str | Path) -> list[Sample]:
    """Read a tab-separated sample sheet and return its replicates in file order.

    Two layouts are accepted, each with or without a header:

        replicate  celltype  material          one row per replicate
        fastq  replicate  celltype  material   the old acc_id file, one row per FASTQ file
    """
    samples: dict[str, Sample] = {}
    fastqs: set[str] = set()
    width = 0
    with open(path, encoding="utf-8-sig") as sheet:  # Excel may add a byte-order mark
        for number, line in enumerate(sheet, start=1):
            row = line.rstrip("\n").split("\t")
            is_header = not width and row[-1].lower() == "material"
            if not line.strip() or is_header:
                continue
            width = width or len(row)
            try:
                sample = _parse(row, width)
                known = samples.get(sample.replicate)
                if known:
                    sample = _add_file(known, sample)
                if repeated := fastqs.intersection(row[: width - 3]):
                    raise ValueError(f"{repeated.pop()} is listed twice")
            except ValueError as error:
                raise ValueError(f"{path}, line {number}: {error}") from None
            fastqs.update(row[: width - 3])
            samples[sample.replicate] = sample
    if not samples:
        raise ValueError(f"{path}: no samples")
    if not any(sample.material == "DNA" for sample in samples.values()):
        raise ValueError(f"{path}: no DNA (plasmid) replicate")
    return list(samples.values())


def _parse(row: list[str], width: int) -> Sample:
    if len(row) != width or width not in (3, 4):
        raise ValueError(
            f"found {len(row)} tab-separated columns; expected replicate, celltype, material, "
            "or fastq, replicate, celltype, material, the same on every line"
        )
    *fastq, replicate, celltype, material = row
    for what, name in (("replicate", replicate), ("cell type", celltype)):
        if not _NAME.fullmatch(name):
            raise ValueError(f"{what} {name!r}: use only letters, digits and . _ + - in names")
    if replicate in _TABLE_COLUMNS:
        raise ValueError(f"{replicate!r} cannot be a replicate name; it is a column of the count table")
    if material not in ("DNA", "RNA"):
        raise ValueError(f"material {material!r} of {replicate} is neither DNA nor RNA")
    if (material == "DNA") != (celltype == "DNA"):
        raise ValueError(
            f"{replicate} has cell type {celltype} and material {material}; "
            "plasmid replicates, and only those, have DNA as both"
        )
    return Sample(replicate, celltype, material, tuple(fastq))


def _add_file(known: Sample, row: Sample) -> Sample:
    """Merge a further acc_id row of a replicate into it."""
    if not row.fastqs:
        raise ValueError(f"replicate {row.replicate} is listed twice")
    if (row.celltype, row.material) != (known.celltype, known.material):
        raise ValueError(
            f"{row.replicate} is {row.celltype} {row.material} here but "
            f"{known.celltype} {known.material} above"
        )
    return replace(known, fastqs=known.fastqs + row.fastqs)
