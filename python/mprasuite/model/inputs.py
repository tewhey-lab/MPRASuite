"""Read and check the three model inputs: replicates, counts and oligo attributes."""

from __future__ import annotations

from collections.abc import Sequence
from contextlib import contextmanager
from dataclasses import dataclass
from pathlib import Path

import numpy as np
import pandas as pd

from .. import rcompat

PLASMID = "DNA"  # cell type that marks plasmid replicates in the condition file
_COUNT_CHUNK = 4_000_000  # barcode rows held in memory at once
_SAMPLE = 1000  # oligos that are searched for repeated barcodes; a table appended to another repeats most of them


@contextmanager
def named(path):
    """Put the file at fault in front of the message of a ValueError."""
    try:
        yield
    except ValueError as exc:
        raise ValueError(f"{path}: {exc}") from exc


@dataclass(frozen=True)
class Samples:
    """Replicates in the order of the condition file, which is the column order of every count matrix."""

    names: list[str]
    cells: np.ndarray  # cell type of each replicate, PLASMID for plasmid
    cell_types: list[str]  # cell types other than plasmid, in the order of an R factor

    def columns(self, cell: str) -> np.ndarray:
        return np.flatnonzero(self.cells == cell)

    def without(self, excluded: Sequence[str]) -> Samples:
        keep = ~np.isin(self.cells, list(excluded))
        return Samples(
            [n for n, k in zip(self.names, keep) if k],
            self.cells[keep],
            [c for c in self.cell_types if c not in excluded],
        )


@dataclass(frozen=True)
class Barcodes:
    """The barcodes of one table, in the pieces in which it was read."""

    names: list[str]  # replicates that the table has
    parts: list[tuple[np.ndarray, np.ndarray]]  # row in the count matrix of each barcode's oligo, and its counts
    texts: list[np.ndarray] | None = None  # the barcode of each row, only when it was asked for


@dataclass(frozen=True)
class Counts:
    oligos: list[str]  # sorted; "(a;b)" stands for oligos with identical sequence
    matrix: np.ndarray  # oligos x samples, int64
    detected_barcodes: np.ndarray | None  # barcodes with a count per sample; None for oligo-level input
    barcodes: list[Barcodes]  # empty for oligo-level input, or if they were not to be kept


@rcompat.names_damaged_file
def read_condition(path: str | Path) -> Samples:
    """Two tab-separated columns without header: replicate, cell type."""
    names, cells = [], []
    with rcompat.open_text(path) as fh:
        for number, line in enumerate(fh, start=1):
            if not line.strip():
                continue
            fields = line.rstrip("\r\n").split("\t")
            if len(fields) != 2 or not all(f.strip() for f in fields):
                raise ValueError(f"{path}, line {number}: expected 'replicate<TAB>cell type', found {line!r}")
            names.append(fields[0].strip())
            cells.append(fields[1].strip())
    duplicates = sorted({n for n in names if names.count(n) > 1})
    if duplicates:
        raise ValueError(f"{path}: replicate listed more than once: {', '.join(duplicates)}")
    slashed = next((c for c in cells if "/" in c), None)
    if slashed:
        raise ValueError(f"{path}: cell type {slashed!r} is part of file names and must not contain '/'")
    with named(path):
        levels = rcompat.factor_levels(cells)
    if PLASMID not in levels:
        raise ValueError(f"{path}: no replicate has cell type {PLASMID!r} (found: {', '.join(levels) or 'none'})")
    cell_types = [c for c in levels if c != PLASMID]
    if not cell_types:
        raise ValueError(f"{path}: only plasmid replicates listed, nothing to model")
    single = [c for c in levels if cells.count(c) < 2]
    if single:
        raise ValueError(f"{path}: at least 2 replicates are needed, but {', '.join(single)} has only one")
    return Samples(names, np.array(cells, dtype=object), cell_types)


def read_counts(
    paths: Sequence[str | Path], samples: Samples, keep_barcodes: bool = False, keep_texts: bool = False
) -> Counts:
    """Oligo x sample counts from barcode-level .count tables or oligo-level tables.

    Barcode-level tables have the columns Barcode and Oligo; oligo-level tables have either an Oligo
    column or, as written by R, oligo names without a header field. Columns that are not in the
    condition file are ignored. Several tables, such as those of the cell types on the ENCODE portal, are joined.
    All oligos of all tables are kept, also those without a read in the samples of the condition file.

    `keep_texts` also keeps the barcode of each row, which the barcode model needs to look its reads up in
    the dictionary. The barcodes are read either way; this only stops them being thrown away.
    """
    together = ", ".join(map(str, paths))
    headers = {path: rcompat.table_header(path)[0] for path in paths}
    found = dict.fromkeys(column for header in headers.values() for column in header)
    if missing := [name for name in samples.names if name not in found]:
        raise ValueError(f"{together}: no column for replicate(s) {', '.join(missing)} (found: {', '.join(found)})")
    # a table may have no replicate that is needed, such as that of a cell type which is left out
    paths = [path for path in paths if set(samples.names) & set(headers[path])]
    # the errors need the plasmid and all replicates of a cell type side by side for each barcode
    split = keep_barcodes and not _complete(samples, [h for path in paths if "Barcode" in (h := headers[path])])
    tables = {path: _read_table(path, samples, keep_barcodes, split or keep_texts) for path in paths}
    columns, detected = {}, {}
    for name in samples.names:
        holding = [path for path, (table, *_) in tables.items() if name in table]
        columns[name] = tables[holding[0]][0][name]
        detected[name] = next((numbers for path in holding if (numbers := tables[path][1])), None)
        for path in holding[1:]:
            if not columns[name].sub(tables[path][0][name], fill_value=0).eq(0).all():
                raise ValueError(f"{name} has other counts in {holding[0]} than in {path}")
    # an oligo without reads in a cell type may be missing from its table
    oligos = dict.fromkeys(oligo for table, *_ in tables.values() for oligo in table.index)
    table = pd.concat(columns, axis=1).reindex(list(oligos)).fillna(0).astype(np.int64) if len(tables) > 1 else tables[paths[0]][0]
    names = table.index.tolist()
    with named(together):
        position = rcompat.order(names)
    matrix = table[samples.names].to_numpy()[position]
    if not (matrix > 0).all(axis=1).any():
        with_reads = (matrix > 0).sum(axis=0)
        fewest = int(np.argmin(with_reads))
        raise ValueError(f"{together}: no oligo has reads in all replicates, so they cannot be normalised. "
                         f"{samples.names[fewest]} has reads of {with_reads[fewest]} of {len(matrix)} oligos")
    by_barcode = all(d is not None for d in detected.values())
    names = [names[i] for i in position]
    row_of = {name: row for row, name in enumerate(names)}
    barcodes, keys = [], []
    for table, _, oligos, parts in tables.values():
        rows = np.array([row_of[oligo] for oligo in oligos], dtype=np.int32)
        if parts:
            texts = [key for *_, key in parts] if keep_texts else None
            barcodes.append(Barcodes(table.columns.tolist(), [(rows[codes], values) for codes, values, _ in parts], texts))
            if split:
                keys.extend(key for *_, key in parts)
    return Counts(
        names,
        matrix,
        np.array([detected[name][name] for name in samples.names]) if by_barcode else None,
        [_join(barcodes, keys, keep_texts)] if split and barcodes else barcodes,
    )


def _complete(samples: Samples, headers: list[list[str]]) -> bool:
    """Whether every cell type has a table with all of its replicates and all of the plasmid."""
    needed = ([samples.names[i] for g in (PLASMID, cell) for i in samples.columns(g)] for cell in samples.cell_types)
    return all(any(set(names) <= set(header) for header in headers) for names in needed)


def _join(tables: list[Barcodes], barcode_texts: list[np.ndarray], keep_texts: bool = False) -> Barcodes:
    """One table from several, joined by exact (oligo row, barcode); missing rows had no reads there."""
    names = list(dict.fromkeys(name for table in tables for name in table.names))
    all_rows = np.concatenate([row for table in tables for row, _ in table.parts])
    encoded = [np.char.encode(np.asarray(chunk, dtype=str), "utf-8") for chunk in barcode_texts]
    width = max((arr.dtype.itemsize for arr in encoded), default=1) or 1
    keys = np.empty(len(all_rows), dtype=[("row", np.int32), ("bc", f"S{width}")])
    keys["row"] = all_rows
    start = 0
    for arr in encoded:
        keys["bc"][start : start + len(arr)] = arr
        start += len(arr)
    unique, position = np.unique(keys, return_inverse=True)
    rows = unique["row"].copy()
    counts = np.zeros((len(unique), len(names)), dtype=np.int32)
    start = 0
    for table in tables:
        columns = [names.index(name) for name in table.names]
        for row, values in table.parts:
            at = position[start : start + len(row)]
            counts[at[:, None], columns] = values
            start += len(row)
    return Barcodes(names, [(rows, counts)], [np.char.decode(unique["bc"], "utf-8")] if keep_texts else None)


@rcompat.names_damaged_file
def _read_table(path: str | Path, samples: Samples, keep_barcodes: bool, with_keys: bool):
    """Counts by oligo of the replicates that the table has; in how many barcodes each was detected; and if the barcodes
    are to be kept, the oligos, and for each chunk of the table the numbers of its oligos, its counts and, if asked for,
    a key that stands for the barcode and its oligo in every table."""
    header, row_names = rcompat.table_header(path)
    columns = ["Oligo", *header] if row_names else header
    if "Oligo" not in columns:
        raise ValueError(f"{path}: no 'Oligo' column (found: {', '.join(header)})")
    names = [n for n in samples.names if n in columns]
    repeated = sorted({n for n in names if columns.count(n) > 1})
    if repeated:
        raise ValueError(f"{path}: column(s) {', '.join(repeated)} occur more than once")

    positions = [columns.index(n) for n in ("Oligo", *names)]
    by_barcode = "Barcode" in columns
    keep_barcodes = keep_barcodes and by_barcode
    text = positions[:1] + ([columns.index("Barcode")] if keep_barcodes else [])
    detected = np.zeros(len(names), dtype=np.int64)
    parts, numbers, barcodes, sample = [], {}, [], []
    reader = pd.read_csv(path, sep="\t", header=None, skiprows=1, usecols=[*text, *positions[1:]], quotechar='"',
                         na_filter=False, chunksize=_COUNT_CHUNK,
                         dtype={**dict.fromkeys(positions[1:], np.int64), **dict.fromkeys(text, str)})  # fmt: skip
    try:
        for chunk in reader:
            values = chunk[positions[1:]]
            if (values < 0).any(axis=None):
                raise ValueError("negative count")
            detected += (values > 0).sum(axis=0).to_numpy()
            if keep_barcodes:
                codes, oligos = pd.factorize(chunk[positions[0]])
                rows = np.array([numbers.setdefault(oligo, len(numbers)) for oligo in oligos], dtype=np.int32)[codes]
                key = chunk[text[1]].to_numpy() if with_keys else None
                barcodes.append((rows, values.to_numpy(dtype=np.int32), key))
                few = rows < _SAMPLE
                sample.append(pd.DataFrame({"oligo": rows[few], "barcode": chunk[text[1]][few].to_numpy()}))
            parts.append(values.groupby(chunk[positions[0]], sort=False).sum() if by_barcode
                         else values.set_axis(chunk[positions[0]]))  # fmt: skip
    except ValueError as exc:
        raise ValueError(f"{path}: {_first_bad_count(path, positions) or exc}") from exc
    if sample and (repeated := (rows := pd.concat(sample)).duplicated()).any():
        oligo, barcode = rows[repeated.to_numpy()].iloc[0]
        raise ValueError(f"{path}: barcode {barcode} is listed more than once for {list(numbers)[oligo]}. Add up the counts of "
                         "each barcode first: the errors take every row for a barcode of its own")  # fmt: skip
    table = pd.concat(parts)
    if by_barcode:
        table = table.groupby(level=0, sort=False).sum()
    elif table.index.has_duplicates:
        examples = table.index[table.index.duplicated()].unique()[:5]
        raise ValueError(f"{path}: oligo(s) listed more than once: {', '.join(examples)}")
    return table.set_axis(names, axis=1), dict(zip(names, detected.tolist())) if by_barcode else None, numbers, barcodes


def _hash(texts) -> np.ndarray:
    return pd.util.hash_array(np.asarray(texts, dtype=object), categorize=False)


def _first_bad_count(path, positions: list[int]) -> str | None:
    """Name the first field that is not a count, for the error message."""
    with rcompat.open_text(path) as fh:
        next(fh)
        for number, line in enumerate(fh, start=2):
            fields = line.rstrip("\r\n").split("\t")
            for p in positions[1:]:
                if p >= len(fields) or not fields[p].isdigit():
                    found = repr(fields[p]) if p < len(fields) else "a missing field"
                    return f"line {number}, column {p + 1}: expected a count, found {found}"
    return None


def member_ids(oligo: str) -> list[str]:
    """'(a;b)' names oligos with identical sequence; the model treats them as one, the tables list each."""
    if not (oligo.endswith(")") and "(" in oligo):
        return [oligo]
    inner = oligo[1:-1] if oligo.startswith("(") else oligo
    return [m for m in inner.split(";") if m]


# --- attributes ------------------------------------------------------------------------------------

_RENAMED = {"Haplotype": "haplotype", "Project": "project", "Allele": "allele", "snp_pos": "pos"}
_REQUIRED = ["ID", "SNP", "chr", "allele", "window", "strand", "project"]
_OPTIONAL = ["haplotype", "ref_allele", "alt_allele", "pos"]  # filled with "NA" when absent
ACTIVITY_COLUMNS = ["DNA_mean", "ctrl_mean", "exp_mean", "log2FoldChange", "lfcSE", "stat", "pvalue", "padj"]
HOLDOUT_COLUMNS = ["log2FoldChange_holdout", "lfcSE_holdout", "pvalue_holdout", "padj_holdout"]  # not with the old method


def read_attributes(
    path: str | Path, neg_ctrl: str, pos_ctrl: str, project: str, legacy: bool, errors: bool
) -> pd.DataFrame:
    """Oligo attributes, sorted by ID, with the additional column `ctrl_exp` that singles out the controls."""
    # error: R took a column of alleles that are all T for logical values, and wrote TRUE
    table = rcompat.read_delim(path, convert=legacy, logical=errors).reset_index(drop=True)
    table = table.rename(columns={old: new for old, new in _RENAMED.items() if old in table.columns})
    if repeated := sorted({c for c in table.columns if list(table.columns).count(c) > 1}):
        old = {new: old for old, new in _RENAMED.items()}
        raise ValueError(f"{path}: two columns with the same meaning: {', '.join(f'{old[c]} and {c}' for c in repeated)}")
    missing = [c for c in _REQUIRED if c not in table.columns]
    if missing:
        raise ValueError(f"{path}: missing column(s) {', '.join(missing)} (found: {', '.join(table.columns)})")
    clash = [c for c in (*ACTIVITY_COLUMNS, *HOLDOUT_COLUMNS, "ctrl_exp") if c in table.columns]
    if clash:
        raise ValueError(f"{path}: column name(s) {', '.join(clash)} are reserved for model output")
    without_id = table["ID"].isna() | (table["ID"] == "")
    if without_id.any():
        raise ValueError(f"{path}: data row {int(np.argmax(without_id)) + 1} has no ID")
    for column in _OPTIONAL:
        if column not in table.columns:
            table[column] = "NA"
    table["ID"] = table["ID"].astype(str)
    table["project"] = table["project"].astype(object).where(table["project"].notna(), "NA").astype(str)
    table = _merge_repeated_ids(path, table, errors)
    table["ctrl_exp"] = _control_class(table["project"], neg_ctrl, pos_ctrl, project, legacy, errors)
    with named(path):
        return table.iloc[rcompat.order(table["ID"])].reset_index(drop=True)


def _merge_repeated_ids(path, table: pd.DataFrame, errors: bool) -> pd.DataFrame:
    """An ID may be listed once per project; its projects are joined with commas."""
    if not table["ID"].duplicated().any():
        return table
    join_projects = ",".join if errors else (lambda s: ",".join(dict.fromkeys(s)))
    joined = table.groupby("ID", sort=False)["project"].agg(join_projects)
    table["project"] = table["ID"].map(joined)
    table = table.drop_duplicates(ignore_index=True)
    conflicts = table.loc[table["ID"].duplicated(), "ID"].unique()
    # error: a single conflicting ID slipped through the check and is reported once per row
    if len(conflicts) > (1 if errors else 0):
        first = table[table["ID"] == conflicts[0]]
        differing = [c for c in table.columns if first[c].nunique(dropna=False) > 1]
        raise ValueError(
            f"{path}: {len(conflicts)} ID(s) are listed with different attributes, e.g. {conflicts[0]!r} "
            f"differs in {', '.join(differing)}"
        )
    return table


def _control_class(
    projects: pd.Series, neg_ctrl: str, pos_ctrl: str, project: str, legacy: bool, errors: bool
) -> pd.Series:
    """The project of each oligo, or the library name for oligos that belong to several projects."""
    if legacy:
        # legacy: one oligo with two projects switches every oligo to coarse classes, controls and others
        second = projects.str.partition(",")[2]
        if rcompat.type_convert(second).isna().any():
            return projects
        result = pd.Series(project, index=projects.index, dtype=object)
        for control in (neg_ctrl, pos_ctrl):
            # error: the name was looked for anywhere in the text, so that "ctrl_neg" also found "ctrl_neg_shuffled"
            member = projects.str.contains(control) if errors else projects.map(lambda p, c=control: c in p.split(","))
            result[member] = control
        return result

    def classify(text: str) -> str:
        members = text.split(",")
        for control in (pos_ctrl, neg_ctrl):
            if control in members:
                return control
        return text if len(members) == 1 else project

    return projects.map({text: classify(text) for text in projects.unique()})
