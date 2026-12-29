"""`mprasuite compare`: does a result file reproduce a reference file?

This implements "What 'reproduces' means" in docs/DESIGN.md and is the only comparison the test suite uses.

    dictionary   same barcodes; per barcode the same oligos, counts, flags, error, CIGAR, tag, position.
                 The order of the oligos within a barcode is ignored: Perl printed them in hash order.
                 Differences at barcodes that `mprasuite match --order-dependent` lists can be accepted.
    counts       same columns, barcodes, oligos and counts. The order of the rows is ignored, likewise.
    activity     same columns, rows, row order and text; numbers within a relative tolerance; same
    variant      significance calls.
    table        like activity, for any table with a header. A column is numeric if every value is.

Dictionaries and count tables are streamed, so files larger than memory are fine. A comparison that
compares nothing is an error, never a pass.
"""

from __future__ import annotations

import gzip
import json
import math
import shutil
import subprocess
import sys
import tempfile
import traceback
from contextlib import closing
from pathlib import Path
from statistics import median

import click

from . import dumps_json

DICTIONARY_FIELDS = ("barcode", "oligos", "counts", "reads", "flag", "oligo_flags", "error", "cigar", "tag", "position")
_PER_OLIGO = (1, 2, 5, 6, 7, 8, 9)  # comma-separated lists, one value per oligo, all in the same order

NUMBERS = {
    "activity": ("DNA_mean", "ctrl_mean", "exp_mean", "log2FoldChange", "lfcSE", "stat", "pvalue", "padj",
                 "log2FoldChange_holdout", "lfcSE_holdout", "pvalue_holdout", "padj_holdout"),
    "variant": (
        *(f"{allele}_{name}" for allele in "AB"
          for name in ("Ctrl_Mean", "Exp_Mean", "log2FC", "log2FC_SE", "logP", "logPadj_BH", "logPadj_BF")),
        "Log2Skew", "Skew_SE", "LogSkew_SE", "skewStat", "Skew_logP", "Skew_logFDR", "Skew_logFDR_act",
        "Log2Skew_holdout", "Skew_SE_holdout", "Skew_logP_holdout", "Skew_logFDR_holdout",
    ),
}
# Significance calls that must not change: (column, false discovery rate). Variant tables hold -log10(FDR).
CALLS = {
    "activity": [("padj", 0.01), ("padj", 0.05)],
    "variant": [("A_logPadj_BH", 0.01), ("B_logPadj_BH", 0.01), ("Skew_logFDR", 0.05), ("Skew_logFDR", 0.1),
                ("Skew_logFDR_act", 0.05), ("Skew_logFDR_act", 0.1)],
}
KINDS = ("dictionary", "counts", "activity", "variant", "table")
# Between two CPU types the original container moved p-values of optimiser-fallback rows by 7% and their
# log2 fold changes by 0.1% (OL26, 11:19255665:A:G:R:wL).
UNSTABLE_RTOL = 0.1


class CompareError(ValueError):
    """The files cannot be compared."""


class _NotSorted(Exception):
    pass


def open_binary(path):
    """Open a plain or gzipped file, recognised by content."""
    file = open(path, "rb")  # noqa: SIM115
    if file.peek(2)[:2] == b"\x1f\x8b":
        file.close()
        return gzip.open(path, "rb")
    return file


# --- dictionaries and count tables: a merge of two files sorted by their first column ---------------


def _oligo_records(fields: list[bytes], path, line: bytes) -> dict[bytes, tuple]:
    lists = [fields[i].split(b",") for i in _PER_OLIGO]
    records = {values[0]: values[1:] for values in zip(*lists)}
    if any(len(values) != len(records) for values in lists):
        raise CompareError(f"{path}: the lists of oligos, counts, flags, error, CIGAR, tag and position do not "
                           f"match up in this row: {line[:200].decode(errors='replace').rstrip()}")
    return records


def canonical_dictionary_line(line: bytes) -> bytes:
    """The same dictionary row with its oligos in byte order."""
    fields = line.rstrip(b"\n").split(b"\t")
    if b"," in fields[1]:
        records = sorted((oligo, *values) for oligo, values in _oligo_records(fields, "dictionary", line).items())
        for i, values in zip(_PER_OLIGO, zip(*records)):
            fields[i] = b",".join(values)
    return b"\t".join(fields) + b"\n"


class _KeyedFile:
    """A dictionary (known `fields`, no header) or count table (with header) read as lines sorted by key."""

    def __init__(self, path, label, fields=None, prefix="", ignore_empty=False):
        self.path, self.label, self.prefix, self.ignore_empty = path, label, prefix.encode(), ignore_empty
        self.sorted_copy = None
        self.rows = self.empty = 0
        self.has_header = fields is None
        if self.has_header:
            with self._open() as file:
                fields = file.readline().rstrip(b"\r\n").decode(errors="replace").split("\t")
            if fields[0] not in ("Barcode", "Oligo"):
                raise CompareError(f"{path}: not a count table, the first column is {fields[0]!r}")
        self.fields = list(fields)
        self.columns = None  # indices to select, when the two files have different columns
        annotation = ("Barcode", "Oligo", "Error", "CIGAR", "MD", "cs", "Aln_Start:Stop")
        self.count_columns = [i for i, name in enumerate(self.fields) if name not in annotation]

    def _open(self):
        try:
            return open_binary(self.path)
        except OSError as error:
            raise CompareError(f"cannot open {self.path}: {error.strerror}") from error

    def split(self, line: bytes) -> list[bytes]:
        fields = line.rstrip(b"\n").split(b"\t")
        if len(fields) != len(self.fields):
            raise CompareError(f"{self.path}: expected {len(self.fields)} columns, found {len(fields)} in this row: "
                               f"{line[:200].decode(errors='replace').rstrip()}")
        return fields if self.columns is None else [fields[i] for i in self.columns]

    def lines(self):
        """Yield the selected lines. Raises _NotSorted at the first line that is out of order."""
        self.rows = self.empty = 0
        with self._open() if self.sorted_copy is None else open(self.sorted_copy, "rb") as file:
            if self.has_header and self.sorted_copy is None:
                file.readline()
            previous, prefix, select = b"", self.prefix, bool(self.prefix or self.ignore_empty)
            for line in file:
                if line < previous and _key(line) < _key(previous):
                    raise _NotSorted
                previous = line
                if select:
                    if not line.startswith(prefix):
                        continue
                    if self.ignore_empty and self._is_empty(line):
                        self.empty += 1
                        continue
                self.rows += 1
                yield line

    def _is_empty(self, line: bytes) -> bool:
        fields = line.rstrip(b"\n").split(b"\t")
        cols = self.count_columns if self.columns is None else [i for i in self.columns if i in self.count_columns]
        return all(fields[i] == b"0" for i in cols)

    def is_sorted(self) -> bool:
        try:
            for _ in self.lines():
                pass
        except _NotSorted:
            return False
        return True

    def sort(self, scratch: Path, threads: int):
        """Make a copy sorted by the first column in byte order, through GNU sort."""
        program = shutil.which("sort")
        if program is None:
            raise CompareError("the program sort is needed to compare files that are not sorted by barcode")
        copy = scratch / self.label
        command = [program, "-t", "\t", "-k1,1", "-S", "2G", f"--parallel={threads}", "-T", str(scratch)]
        with self._open() as file, open(copy, "wb") as out:
            if self.has_header:
                file.readline()
            process = subprocess.Popen(command, stdin=subprocess.PIPE, stdout=out, env={"LC_ALL": "C"})
            try:
                shutil.copyfileobj(file, process.stdin, 1 << 20)
                process.stdin.close()
            except BrokenPipeError:
                pass  # sort has stopped; its exit status says so
            if process.wait():
                raise CompareError(f"cannot sort {self.path} in {scratch}: sort exited with status {process.returncode}")
        self.sorted_copy = copy


def _key(line: bytes) -> bytes:
    return line.rstrip(b"\n").split(b"\t", 1)[0]


class _OrderDependent:
    """The sorted list of barcodes that depend on the order of the reads. Asked for keys in ascending order, it
    reads along and holds one line at a time: the list of OL50 has 12 million."""

    def __init__(self, path):
        self.path, self.barcode, self.listed = path, b"", 0
        try:
            self._file = open_binary(path) if path else None
        except OSError as error:
            raise CompareError(f"cannot open {path}: {error.strerror}") from error

    def _advance(self) -> bool:
        line = self._file.readline() if self._file else b""
        if not line:
            return False
        previous, self.barcode = self.barcode, line.rstrip(b"\r\n")
        self.listed += 1
        if self.barcode < previous:
            raise CompareError(f"{self.path} is not sorted: {self.barcode.decode(errors='replace')} comes after "
                               f"{previous.decode(errors='replace')}")
        return True

    def __contains__(self, key: bytes) -> bool:
        while self.barcode < key and self._advance():
            pass
        return self.barcode == key

    def total(self) -> int:
        """Number of barcodes in the list, all of which are in order."""
        while self._advance():
            pass
        return self.listed

    def close(self):
        if self._file:
            self._file.close()


def _different_dictionary_fields(expected: _KeyedFile, actual: _KeyedFile, e: bytes, a: bytes) -> list[str]:
    e_fields, a_fields = expected.split(e), actual.split(a)
    names = [DICTIONARY_FIELDS[i] for i in (3, 4) if e_fields[i] != a_fields[i]]
    e_records, a_records = _oligo_records(e_fields, expected.path, e), _oligo_records(a_fields, actual.path, a)
    if e_records.keys() != a_records.keys():
        names.append("oligos")
    for position, i in enumerate(_PER_OLIGO[1:]):
        if any(values[position] != a_records[oligo][position] for oligo, values in e_records.items() if oligo in a_records):
            names.append(DICTIONARY_FIELDS[i])
    return names


def _different_count_fields(expected: _KeyedFile, actual: _KeyedFile, e: bytes, a: bytes) -> list[str]:
    names = expected.fields if expected.columns is None else [expected.fields[i] for i in expected.columns]
    return [name for name, x, y in zip(names, expected.split(e), actual.split(a)) if x != y]


def _merge(expected: _KeyedFile, actual: _KeyedFile, different_fields, examples: int, order_dependent) -> dict:
    """Walk through both files at once. Lines that are byte-identical, nearly all of them, take the short way."""
    equal = common = 0
    keys = {"different": [], "only_expected": [], "only_actual": [], "order_dependent": []}
    counts = dict.fromkeys(keys, 0)
    fields: dict[str, dict] = {}
    same_columns = expected.columns is None

    def record(group, key):
        counts[group] += 1
        if len(keys[group]) < examples:
            keys[group].append(key.decode(errors="replace"))

    with (closing(expected.lines()) as e_lines, closing(actual.lines()) as a_lines,
          closing(_OrderDependent(order_dependent)) as accepted):
        e, a = next(e_lines, None), next(a_lines, None)
        while e is not None or a is not None:
            if same_columns and e == a:
                equal += 1
                common += 1
                e, a = next(e_lines, None), next(a_lines, None)
                continue
            e_key, a_key = e and _key(e), a and _key(a)
            if a is None or (e is not None and e_key < a_key):
                record("order_dependent" if e_key in accepted else "only_expected", e_key)
                e = next(e_lines, None)
            elif e is None or a_key < e_key:
                record("order_dependent" if a_key in accepted else "only_actual", a_key)
                a = next(a_lines, None)
            else:
                common += 1
                names = different_fields(expected, actual, e, a)
                if not names:
                    equal += 1
                elif e_key in accepted:
                    record("order_dependent", e_key)
                else:
                    record("different", e_key)
                    for name in names:
                        entry = fields.setdefault(name, {"rows": 0, "examples": []})
                        entry["rows"] += 1
                        if len(entry["examples"]) < examples:
                            entry["examples"].append(e_key.decode(errors="replace"))
                e, a = next(e_lines, None), next(a_lines, None)
        listed = accepted.total()
    return {
        "order_dependent_listed": listed,
        "rows": {"expected": expected.rows, "actual": actual.rows, "common": common, "equal": equal, **counts},
        "fields": fields,
        "examples": {group: found for group, found in keys.items() if group != "different"},
    }


def _compare_keyed(kind, expected, actual, *, examples, threads, prefix, ignore_empty, order_dependent) -> dict:
    fields = DICTIONARY_FIELDS if kind == "dictionary" else None
    files = [_KeyedFile(path, label, fields, prefix, ignore_empty)
             for path, label in ((expected, "expected"), (actual, "actual"))]
    differences, notes = [], []
    if files[0].fields != files[1].fields:
        shared = [name for name in files[0].fields if name in files[1].fields]
        if shared[:1] != files[0].fields[:1] or not set(shared) - {"Barcode", "Oligo"}:
            raise CompareError(f"no count column occurs in both files: {', '.join(files[0].fields)} and "
                               f"{', '.join(files[1].fields)}")
        differences.append(_column_difference(files[0].fields, files[1].fields))
        for file in files:
            file.columns = [file.fields.index(name) for name in shared]

    compare_rows = _different_dictionary_fields if kind == "dictionary" else _different_count_fields
    try:
        with tempfile.TemporaryDirectory(prefix="mprasuite_compare_") as scratch:
            try:
                report = _merge(*files, compare_rows, examples, order_dependent)
            except _NotSorted:
                for file in files:
                    if not file.is_sorted():
                        file.sort(Path(scratch), threads)
                        if kind == "dictionary":
                            notes.append(f"{file.label} is not sorted by barcode; the order of its rows was ignored")
                report = _merge(*files, compare_rows, examples, order_dependent)
    except (OSError, EOFError) as error:  # gzip reports damage as either
        raise CompareError(f"cannot read {expected} or {actual}: {error}") from error

    rows = report["rows"]
    where = f" with barcodes that start with {prefix}" if prefix else ""
    for file in files:
        if not file.rows:
            raise CompareError(f"nothing to compare: {file.path} has no rows{where}")
        if file.empty:
            notes.append(f"{file.empty} rows without any count were ignored in {file.label}")
    if not rows["common"]:
        raise CompareError(f"nothing to compare: {expected} and {actual} have no barcode in common{where}")
    if n := rows["order_dependent"]:
        notes.append(f"{n} differences were accepted because the barcode is among the {report['order_dependent_listed']} "
                     f"that depend on the order of the reads: {_list(report['examples']['order_dependent'], n)}")
    for side in ("expected", "actual"):
        if n := rows[f"only_{side}"]:
            differences.append(f"{n} barcodes only in {side}: {_list(report['examples'][f'only_{side}'], n)}")
    for name, entry in report["fields"].items():
        differences.append(f"{name} differs for {entry['rows']} barcodes: {_list(entry['examples'], entry['rows'])}")
    return {**report, "differences": differences, "notes": notes}


# --- model tables -----------------------------------------------------------------------------------


def read_table(path) -> tuple[list[str], list[list[str]]]:
    """Header and rows of a tab-separated table, as text. R's unnamed row-name column is called row.names."""
    try:
        with open_binary(path) as file:
            lines = file.read().decode().split("\n")
    except (OSError, EOFError, UnicodeDecodeError) as error:
        raise CompareError(f"cannot read {path}: {error}") from error
    if lines[-1] == "":
        lines.pop()
    if len(lines) < 2:
        raise CompareError(f"nothing to compare: {path} has no rows")
    header, rows = lines[0].split("\t"), [line.split("\t") for line in lines[1:]]
    if len(rows[0]) == len(header) + 1:
        header.insert(0, "row.names")
    if len(set(header)) != len(header):
        raise CompareError(f"{path}: column names are not unique: {', '.join(header)}")
    for number, row in enumerate(rows, start=2):
        if len(row) != len(header):
            raise CompareError(f"{path}, line {number}: expected {len(header)} columns, found {len(row)}")
    return header, rows


def _number(text: str) -> float:
    try:
        return float(text)
    except ValueError:
        return math.nan  # NA, or no number at all


def _is_numeric(values) -> bool:
    known = {text for text in values if text not in ("NA", "NaN", "")}
    return bool(known) and not any(math.isnan(_number(text)) for text in known)


def load_unstable(path) -> set[str]:
    """Oligos listed as `unstable_oligos` in a model.json: a list, or lists by cell type."""
    try:
        listed = json.loads(Path(path).read_text())["unstable_oligos"]
    except (OSError, ValueError, KeyError, TypeError) as error:
        raise CompareError(f"cannot read unstable_oligos from {path}: {error!r}") from error
    if isinstance(listed, dict):
        listed = [oligo for oligos in listed.values() for oligo in oligos]
    if not isinstance(listed, list) or not all(isinstance(oligo, str) for oligo in listed):
        raise CompareError(f"{path}: unstable_oligos must be a list of oligo names, or one list per cell type")
    # "(id1;id2)" is one physical oligo that is reported as two rows
    return {name for oligo in listed for name in oligo.removeprefix("(").removesuffix(")").split(";")}


def _numbers_report(name, pairs, rtol, examples, changed: set) -> dict:
    """`pairs` holds (key, expected text, actual text) for every row. Adds the keys that differ to `changed`."""
    differences, unmatched = [], []
    for key, e, a in pairs:
        x, y = _number(e), _number(a)
        if math.isfinite(x) and math.isfinite(y):
            differences.append((abs(x - y) / max(abs(x), abs(y)) if x != y else 0.0, key))
        elif e != a:
            unmatched.append(key)
    beyond = sorted((d for d in differences if d[0] > rtol), reverse=True)
    changed.update(key for _, key in beyond)
    changed.update(unmatched)
    return {
        "column": name, "compared": len(differences), "beyond_tolerance": len(beyond),
        "max_relative_difference": max((d for d, _ in differences), default=None),
        "median_relative_difference": median(d for d, _ in differences) if differences else None,
        "missing_in_one": len(unmatched),
        "examples": [key for _, key in beyond[:examples]] + unmatched[:examples],
    }


def _calls_report(kind, columns, keys, e_columns, a_columns, examples) -> list[dict]:
    reports = []
    for column, fdr in CALLS.get(kind, []):
        if column not in columns:
            continue
        n_expected = n_actual = 0
        changed = []
        for key, *texts in zip(keys, e_columns[column], a_columns[column]):
            values = map(_number, texts)  # comparisons with a missing value are false
            e, a = (value > -math.log10(fdr) if kind == "variant" else value < fdr for value in values)
            n_expected, n_actual = n_expected + e, n_actual + a
            if e != a:
                changed.append(key)
        reports.append({"call": f"{column} at FDR {fdr}", "expected": n_expected, "actual": n_actual,
                        "changed": len(changed), "examples": changed[:examples]})
    return reports


def _compare_tables(kind, expected, actual, *, rtol, unstable, unstable_rtol, attributes, examples) -> dict:
    (e_header, e_rows), (a_header, a_rows) = read_table(expected), read_table(actual)
    differences = []
    if e_header != a_header:
        differences.append(_column_difference(e_header, a_header))
    columns = [name for name in e_header if name in a_header]
    key = "ID" if kind in NUMBERS else ("id" if "id" in columns else e_header[0])
    if key not in columns:
        raise CompareError(f"both files need the column {key}; {actual} has {', '.join(a_header)}")
    if kind in NUMBERS and not set(columns) & set(NUMBERS[kind]):
        raise CompareError(f"not an {kind} table: {expected} and {actual} share none of {', '.join(NUMBERS[kind])}")

    e_index, a_index = _index_rows(e_header, e_rows, key), _index_rows(a_header, a_rows, key)
    shared = [row_key for row_key in e_index if row_key in a_index]
    if not shared:
        raise CompareError(f"nothing to compare: {expected} and {actual} have no {key} in common")
    only = {"expected": [k for k in e_index if k not in a_index], "actual": [k for k in a_index if k not in e_index]}
    for side, missing in only.items():
        if missing:
            differences.append(f"{len(missing)} rows only in {side}: {_list([k[0] for k in missing[:examples]], len(missing))}")
    in_actual = [row_key for row_key in a_index if row_key in e_index]
    moved = next((e[0] for e, a in zip(shared, in_actual) if e != a), None)
    if moved is not None:
        differences.append(f"the rows are in another order, from {moved} on")

    e_columns = {c: [e_index[k][e_header.index(c)] for k in shared] for c in columns}
    a_columns = {c: [a_index[k][a_header.index(c)] for k in shared] for c in columns}
    keys = [row_key[0] for row_key in shared]
    numeric = [c for c in columns if (c in NUMBERS[kind] if kind in NUMBERS else c != key and _is_numeric(e_columns[c]))]
    loose = _unstable_rows(kind, keys, e_columns, unstable, attributes)

    report = {
        "rows": {"expected": len(e_rows), "actual": len(a_rows), "compared": len(shared),
                 "only_expected": len(only["expected"]), "only_actual": len(only["actual"])},
        "text": {}, "numbers": [], "calls": [],
    }
    different = set()
    for column in columns:
        if column in numeric:
            continue
        changed = [k for k, e, a in zip(keys, e_columns[column], a_columns[column]) if e != a]
        if changed:
            different.update(changed)
            report["text"][column] = {"rows": len(changed), "examples": changed[:examples]}
            differences.append(f"{column} differs in {len(changed)} rows: {_list(changed, len(changed))}")

    groups = [(report, [not x for x in loose], rtol, "")]
    if any(loose):
        report["unstable"] = {"rows": sum(loose), "rtol": unstable_rtol, "numbers": [], "calls": []}
        groups.append((report["unstable"], loose, unstable_rtol, " in unstable rows"))
    for target, selected, tolerance, where in groups:
        def pick(values, selected=selected):
            return [value for value, keep in zip(values, selected) if keep]

        subset = pick(keys)
        for column in numeric:
            entry = _numbers_report(column, zip(subset, pick(e_columns[column]), pick(a_columns[column])), tolerance,
                                    examples, different)
            target["numbers"].append(entry)
            if n := entry["beyond_tolerance"]:
                differences.append(f"{column}{where}: {n} of {entry['compared']} values differ by more than {tolerance:g}, "
                                   f"at most by {entry['max_relative_difference']:.2g}: {_list(entry['examples'][:min(n, examples)], n)}")
            if n := entry["missing_in_one"]:
                differences.append(f"{column}{where}: {n} values are missing or not finite in one file only: "
                                   f"{_list(entry['examples'][-min(n, examples):], n)}")
        target["calls"] = _calls_report(kind, columns, subset, {c: pick(e_columns[c]) for c in numeric},
                                        {c: pick(a_columns[c]) for c in numeric}, examples)
        for call in target["calls"]:
            if call["changed"] and not where:
                differences.append(f"{call['call']}: {call['changed']} calls changed: {_list(call['examples'], call['changed'])}")
    report["rows"]["different"] = len(different)
    return {**report, "differences": differences, "notes": []}


def _index_rows(header, rows, key) -> dict[tuple[str, int], list[str]]:
    """Rows by (key, how often the key was seen before), in file order."""
    at, seen, index = header.index(key), {}, {}
    for row in rows:
        n = seen.get(row[at], 0)
        seen[row[at]] = n + 1
        index[row[at], n] = row
    return index


def _unstable_rows(kind, keys, columns, unstable, attributes) -> list[bool]:
    if kind == "variant" and unstable and attributes:
        # a variant row is named after the reference oligo; find the rows of unstable alternate oligos
        header, rows = read_table(attributes)
        try:
            required = [header.index(name) for name in ("ID", "SNP", "window", "strand")]
        except ValueError as error:
            raise CompareError(f"{attributes}: {error} (columns: {', '.join(header)})") from error
        hap = header.index("haplotype") if "haplotype" in header else (header.index("Haplotype") if "Haplotype" in header else None)
        variants = {
            "_".join([*(row[i] for i in required[1:]), row[hap] if hap is not None else "NA"])
            for row in rows
            if row[required[0]] in unstable
        }
        return [key in unstable or comb in variants for key, comb in zip(keys, columns.get("comb", keys))]
    return [key in unstable for key in keys]


# --- reporting --------------------------------------------------------------------------------------


def _list(examples, total) -> str:
    shown = examples[:3]
    return ", ".join(shown) + (", ..." if total > len(shown) else "")


def _column_difference(expected, actual) -> str:
    missing, extra = [c for c in expected if c not in actual], [c for c in actual if c not in expected]
    if not missing and not extra:
        return f"the columns are in another order: {', '.join(actual)}"
    return "; ".join(f"columns only in {side}: {', '.join(names)}"
                     for side, names in (("expected", missing), ("actual", extra)) if names)


def compare_files(kind, expected, actual, *, rtol=1e-9, unstable=None, unstable_rtol=UNSTABLE_RTOL, attributes=None,
                  barcode_prefix="", ignore_empty=False, order_dependent=None, examples=10, threads=1) -> dict:
    """Compare two files and return a report. `report["reproduces"]` is the answer, `report["differences"]`
    says why not. Raises CompareError when the files cannot be compared."""
    if kind not in KINDS:
        raise CompareError(f"unknown kind {kind!r}; choose one of: {', '.join(KINDS)}")
    if not rtol >= 0 or not unstable_rtol >= 0:
        raise CompareError(f"tolerances must not be negative: rtol {rtol}, unstable_rtol {unstable_rtol}")
    if kind in ("dictionary", "counts"):
        if unstable:
            raise CompareError(f"unstable oligos have no meaning for {kind} files")
        if ignore_empty and kind == "dictionary":
            raise CompareError("a dictionary has no rows without counts to ignore")
        if order_dependent and kind != "dictionary":
            raise CompareError("the order of the reads matters for dictionaries only, not for count tables")
        report = _compare_keyed(kind, expected, actual, examples=examples, threads=threads, prefix=barcode_prefix,
                                ignore_empty=ignore_empty, order_dependent=order_dependent)
    else:
        if barcode_prefix or ignore_empty or order_dependent:
            raise CompareError(f"rows can only be selected by barcode or count in dictionaries and count tables, not in {kind} files")
        report = _compare_tables(kind, expected, actual, rtol=rtol, unstable=load_unstable(unstable) if unstable else set(),
                                 unstable_rtol=unstable_rtol, attributes=attributes, examples=examples)
        report["rtol"] = rtol
    return {"kind": kind, "expected": str(expected), "actual": str(actual),
            "reproduces": not report["differences"], **report}


@click.command()
@click.option("--kind", required=True, type=click.Choice(KINDS))
@click.option("--expected", required=True, type=click.Path(path_type=Path), help="Reference file, plain or gzipped.")
@click.option("--actual", required=True, type=click.Path(path_type=Path), help="File to check, plain or gzipped.")
@click.option("--rtol", default=1e-9, show_default=True, help="Largest relative difference between two numbers.")
@click.option("--unstable", type=click.Path(path_type=Path),
              help="A model.json; the oligos under unstable_oligos are held to --unstable-rtol and reported separately.")
@click.option("--unstable-rtol", default=UNSTABLE_RTOL, show_default=True)
@click.option("--attributes", type=click.Path(path_type=Path),
              help="Attribute table, to find the variant rows of unstable alternate-allele oligos.")
@click.option("--barcode-prefix", default="", help="Compare only barcodes that start with this sequence.")
@click.option("--ignore-empty", is_flag=True,
              help="Ignore count-table rows without any count, which a table of fewer samples does not have.")
@click.option("--order-dependent", type=click.Path(path_type=Path),
              help="List from `mprasuite match --order-dependent`: accept differences at these barcodes of a dictionary.")
@click.option("--examples", default=10, show_default=True, help="Keys listed for each kind of difference.")
@click.option("--threads", default=1, show_default=True, help="For sorting count tables.")
@click.option("--json", "json_path", type=click.Path(path_type=Path), help="Write the full report here.")
def compare(kind, expected, actual, json_path, **options):
    """Check that a result reproduces a reference. Exit status: 0 it does, 1 it differs, 2 error."""
    try:
        report = compare_files(kind, expected, actual, **options)
    except Exception as error:  # noqa: BLE001 - a crash must not look like "differs"
        if not isinstance(error, CompareError):
            traceback.print_exc()
        report = {"kind": kind, "expected": str(expected), "actual": str(actual), "reproduces": False, "error": str(error)}
    if json_path:
        json_path.write_text(dumps_json(report))
    if "error" in report:
        click.echo(f"error: {report['error']}", err=True)
        sys.exit(2)
    rows = report["rows"]
    verdict = "reproduces" if report["reproduces"] else "differs"
    click.echo(f"{verdict}: {rows['expected']} rows expected, {rows['actual']} found, {rows['different']} different")
    for line in report["differences"]:
        click.echo(f"  {line}")
    for line in report["notes"]:
        click.echo(f"  note: {line}")
    if "unstable" in report:
        click.echo(f"  note: {report['unstable']['rows']} unstable rows were held to {options['unstable_rtol']:g}")
    sys.exit(0 if report["reproduces"] else 1)
