"""The parts of R's behaviour that decide what the released model files look like.

* `format_doubles` / `write_table`: `write.table(quote=FALSE)`, i.e. up to 15 significant digits in
  whichever of fixed and scientific notation is shorter.
* `collation_keys` / `order` / `factor_levels`: string order as `order()`, `factor()`, `merge()` and
  `aggregate()` see it.
* `read_delim`: column types, missing values and column names as `read.delim()` produces them.
* `row_means`, `log10`, `log2`: same rounding as R, so that printed digits agree.

Everything was checked against R 4.1.2 (the container that made the ENCODE files).
"""

from __future__ import annotations

import csv
import functools
import gzip
import math
import re
import secrets
import zlib
from collections.abc import Iterable, Sequence
from contextlib import contextmanager
from pathlib import Path

import numpy as np
import pandas as pd

from . import _native

DIGITS = 15  # write.table prints with R_print.digits = DBL_DIG

# --- numbers ---------------------------------------------------------------------------------------

# R's table of powers of ten holds double literals, so 1e23 and above are not exact
_POW10 = np.array([float(f"1e{k}") for k in range(28)], dtype=np.longdouble)


def _decimal_shape(r: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
    """R's scientific(): for r > 0 return (significant digits <= 15, digits left of the decimal point).

    A port of R's src/main/format.c. The 15-digit integer is formed in long double, as R does, because
    that decides how many trailing zeros are dropped when a value lies next to a rounding boundary.
    """
    power = np.floor(np.log10(r)).astype(np.int64) - DIGITS + 1
    scaled = r.astype(np.longdouble)
    table = np.abs(power) <= 27
    up, down = table & (power < 0), table & (power > 0)
    scaled[up] *= _POW10[-power[up]]
    scaled[down] /= _POW10[power[down]]
    extreme = ~table
    if extreme.any():
        # Two-step scaling avoids 10^|p| overflow on platforms where longdouble is 64-bit IEEE-754
        half = power[extreme] // 2
        rest = power[extreme] - half
        scaled[extreme] /= np.power(np.longdouble(10), half.astype(np.longdouble))
        scaled[extreme] /= np.power(np.longdouble(10), rest.astype(np.longdouble))
    low = scaled < _POW10[DIGITS - 1]
    scaled[low] *= 10
    power[low] -= 1

    digits = np.rint(scaled).astype(np.int64)
    significant = np.full(len(r), DIGITS)
    for _ in range(DIGITS):
        trailing_zero = digits % 10 == 0
        if not trailing_zero.any():
            break
        significant[trailing_zero] -= 1
        digits = np.where(trailing_zero, digits // 10, 1)
    carried = significant == 0  # 9.999...e k rounded up to 1e(k+1)
    significant[carried] = 1
    power[carried] += 1
    exponent = power + DIGITS - 1

    # a value just below a power of ten needs one digit less in fixed than in scientific notation
    decimals = np.clip(DIGITS - exponent, 0, 27)
    boundary = np.zeros(len(r))
    inside = (exponent > 0) & (exponent <= 27)
    boundary[inside] = (_POW10[exponent[inside]] - 0.5 / _POW10[decimals[inside]].astype(float)).astype(float)
    left = exponent + 1 - (inside & (r < boundary))
    return significant, left


def format_doubles(values, na: str = "NA") -> list[str]:
    """Text that R's write.table prints for each double. NaN and NA are both written as `na`."""
    x = np.asarray(values, dtype=np.float64)
    out = np.full(len(x), "0", dtype=object)
    out[np.isnan(x)] = na
    out[x == np.inf] = "Inf"
    out[x == -np.inf] = "-Inf"
    todo = np.flatnonzero(np.isfinite(x) & (x != 0))
    if len(todo) == 0:
        return out.tolist()
    v = x[todo]
    significant, left = _decimal_shape(np.abs(v))
    decimals = np.maximum(significant - left, 0)
    fixed_width = np.maximum(left, 1) + decimals + (decimals > 0)
    exponent_digits = np.where((left > 100) | (left <= -99), 3, 2)
    scientific_width = significant + (significant > 1) + 2 + exponent_digits
    # number of decimals in fixed notation, or minus the number of significant digits in scientific
    layout = np.where(fixed_width <= scientific_width, decimals, -significant)
    formats = {n: f"%.{n}f" if n >= 0 else f"%.{-n - 1}e" for n in np.unique(layout).tolist()}
    out[todo] = [formats[n] % value for n, value in zip(layout.tolist(), v.tolist())]
    return out.tolist()


def log10(values) -> np.ndarray:
    """log10 of the C library, as R uses; numpy's vectorised version differs in the last bit."""
    x = np.asarray(values, dtype=np.float64)
    out = np.full(x.shape, np.nan)
    out[x == 0] = -np.inf
    positive = x > 0
    out[positive] = [math.log10(v) for v in x[positive].tolist()]
    return out


def log2(values) -> np.ndarray:
    """log2 as in the C library that R used; newer versions of the library round some values differently."""
    x = np.asarray(values, dtype=np.float64)
    return _native.stats_log2(x.ravel()).reshape(x.shape)


def row_means(matrix) -> np.ndarray:
    """rowMeans(): columns are accumulated in long double and rounded once."""
    matrix = np.asarray(matrix)
    total = np.zeros(matrix.shape[0], dtype=np.longdouble)
    for column in matrix.T:
        total += column
    return (total / matrix.shape[1]).astype(np.float64)


# --- string order ----------------------------------------------------------------------------------

# R compares strings with ICU in an en_US.UTF-8 session. For ASCII that is: punctuation, digits and
# letters in the order below, case ignored; between strings that differ only in case, the first
# difference decides and lower case comes first. ICU 66 (R 4.1.2) and 74 (R 4.3.2) agree.
_ICU_ASCII = "\t\n\x0b\x0c\r _-,;:!?.'\"()[]{}@*/\\&#%`^+<=>|~$0123456789abcdefghijklmnopqrstuvwxyz"
_PRIMARY = {ord(c): chr(i) for i, c in enumerate(_ICU_ASCII, start=1)}
_PRIMARY |= {ord(c.upper()): _PRIMARY[ord(c)] for c in _ICU_ASCII if c.isalpha()}
_CASE = {i: "1" if chr(i).isupper() else "0" for i in range(128)}
_NOT_COLLATABLE = re.compile(f"[^{re.escape(_ICU_ASCII)}A-Z]")


def collation_keys(strings: Iterable[str]) -> list[str]:
    """Keys whose code point order is R's order of the ASCII `strings`."""
    keys = []
    for s in strings:
        if _NOT_COLLATABLE.search(s):
            raise ValueError(f"cannot sort {s!r}: only printable ASCII is supported in identifiers")
        keys.append(f"{s.translate(_PRIMARY)}\0{s.translate(_CASE)}")
    return keys


def _ranks(column) -> np.ndarray:
    """Integer ranks of a key column; missing values rank last."""
    column = pd.Series(column)
    missing = column.isna().to_numpy()
    if pd.api.types.is_numeric_dtype(column) or pd.api.types.is_bool_dtype(column):
        codes, uniques = pd.factorize(column, sort=True)
    else:
        codes, uniques = pd.factorize(column)
        keys = collation_keys(uniques)
        rank = np.empty(len(uniques), dtype=np.int64)
        rank[sorted(range(len(uniques)), key=keys.__getitem__)] = np.arange(len(uniques))
        codes = rank[codes] if len(uniques) else codes
    return np.where(missing, len(uniques), codes)


def order(*columns) -> np.ndarray:
    """R's order(): row positions sorted by the first column, ties by the next; stable; NA last."""
    return np.lexsort([_ranks(c) for c in reversed(columns)])


def factor_levels(strings: Iterable[str]) -> list[str]:
    """Levels of factor(strings)."""
    unique = list(dict.fromkeys(strings))
    return [unique[i] for i in order(unique)]


# --- tables ----------------------------------------------------------------------------------------

_RESERVED = {
    "if", "else", "repeat", "while", "function", "for", "next", "break", "TRUE", "FALSE", "NULL",
    "Inf", "NaN", "NA", "NA_integer_", "NA_real_", "NA_character_", "NA_complex_", "in",
}  # fmt: skip


def _make_name(name: str) -> str:
    starts_well = name[:1].isalpha() or (name[:1] == "." and not name[1:2].isdigit())
    name = "".join(c if c.isalnum() or c in "._" else "." for c in name)
    if not starts_well:
        name = "X" + name
    return name + "." if name in _RESERVED else name


def make_names(names: Sequence[str]) -> list[str]:
    """make.names(names, unique = TRUE), which read.delim applies to column names."""
    out = [_make_name(name) for name in names]
    used, seen, suffix = set(out), set(), {}
    for i, name in enumerate(out):
        if name not in seen:
            seen.add(name)
            continue
        n = suffix.get(name, 1)
        while f"{name}.{n}" in used:
            n += 1
        out[i] = f"{name}.{n}"
        used.add(out[i])
        suffix[name] = n + 1
    return out


_INTEGER = re.compile(r"\s*[+-]?[0-9]+")  # with a trailing blank it is a double to R
_REAL = re.compile(r"\s*[+-]?(?:[0-9]+\.?[0-9]*|\.[0-9]+)(?:[eE][+-]?[0-9]+)?\s*")
_REAL_WORDS = {"NA": np.nan, "NaN": np.nan, "Inf": np.inf, "+Inf": np.inf, "-Inf": -np.inf}


def type_convert(text: pd.Series, logical: bool = True) -> pd.Series:
    """type.convert(as.is = TRUE): logical, integer, double or character, whichever fits first.

    A blank field is missing in the first three types and stays blank in a character column. Without `logical`, T and F are
    text.
    Hexadecimal and complex numbers, which R also recognises, are left as text.
    """
    unique = pd.Series(text.unique(), dtype=object)
    values = [v for v in unique if v != "NA" and v.strip()]
    if all(logical and v in ("T", "F", "TRUE", "FALSE") for v in values):
        # an entirely empty column is logical too, and prints as NA
        mapping = {v: v in ("T", "TRUE") for v in values}
        dtype = "boolean"
    elif all(_INTEGER.fullmatch(v) and abs(int(v)) < 2**31 for v in values):
        mapping, dtype = {v: int(v) for v in values}, "Int64"
    elif all(_REAL.fullmatch(v) or v.strip() in _REAL_WORDS for v in values):
        mapping = {v: _REAL_WORDS[v.strip()] if v.strip() in _REAL_WORDS else float(v) for v in values}
        dtype = "float64"
    else:
        return text.where(text != "NA", None)
    return text.map(mapping).astype(dtype)


def open_text(path):
    """Open a possibly gzipped text file for reading. Excel may have put a byte-order mark in front."""
    if str(path).endswith(".gz"):
        return gzip.open(path, "rt", encoding="utf-8-sig", newline="")
    return open(path, encoding="utf-8-sig", newline="")


@contextmanager
def complete_file(path: str | Path):
    """The name under which to write `path`. It gets its final name when the block ends without an error. The name is a
    different one each time: a workflow on a busy cluster may start a task twice in the same directory."""
    path = Path(path)
    partial = path.with_name(f".{path.name}.{secrets.token_hex(8)}.partial")
    try:
        yield partial
        partial.replace(path)
    except BaseException:
        partial.unlink(missing_ok=True)
        raise


def names_damaged_file(read):
    """Decorator for functions that read the file given as first argument: say which file cannot be decoded."""

    @functools.wraps(read)
    def wrapper(path, *args, **kwargs):
        try:
            return read(path, *args, **kwargs)
        except (EOFError, zlib.error, gzip.BadGzipFile, UnicodeDecodeError) as exc:
            raise ValueError(f"{path} is damaged or incomplete: {exc}") from exc

    return wrapper


@names_damaged_file
def table_header(path) -> tuple[list[str], bool]:
    """Column names of a tab-separated table, and whether its first column holds unnamed row names."""
    with open_text(path) as fh:
        lines = csv.reader(fh, delimiter="\t")
        names = [n.strip() for n in next(lines, [])]
        first_row = next((row for row in lines if row), [])
    if not first_row:
        raise ValueError(f"{path}: {'no data rows' if names else 'file is empty'}")
    return names, len(first_row) == len(names) + 1


def _check_field_numbers(path, width: int) -> None:
    with open_text(path) as fh:
        rows = csv.reader(fh, delimiter="\t")
        next(rows)
        for row in rows:
            if row and len(row) != width:
                raise ValueError(f"{path}, line {rows.line_num}: expected {width} fields, found {len(row)}")


@names_damaged_file
def read_delim(path, *, convert: bool = True, logical: bool = True) -> pd.DataFrame:
    """read.delim(path, stringsAsFactors = FALSE); row names, if any, become the index. `logical`: see `type_convert`.

    With `convert=False` fields and column names are kept as written, only "NA" is missing, and a row that
    ends early is an error. R fills it with blank fields.
    """
    try:
        names, row_names = table_header(path)
        width = len(names) + row_names
        if not convert:
            _check_field_numbers(path, width)
    except csv.Error as exc:  # after a single quotation mark, the rest of the file is one field
        raise ValueError(f"{path}: {exc}. Does a field begin with a quotation mark that is never closed?") from exc
    try:
        table = pd.read_csv(path, sep="\t", header=None, skiprows=1, names=range(width), index_col=False,
                            dtype=str, keep_default_na=False, na_values=[], quotechar='"')  # fmt: skip
    except pd.errors.ParserError as exc:  # a row with more fields than the header
        raise ValueError(f"{path}: {exc}") from exc
    table = table.fillna("")
    if row_names:
        table = table.set_index(0)
        if table.index.has_duplicates:
            raise ValueError(f"{path}: row name {table.index[table.index.duplicated()][0]!r} occurs more than once")
    if not convert and len(set(names)) != len(names):
        raise ValueError(f"{path}: column {next(n for n in names if names.count(n) > 1)!r} occurs more than once")
    table.columns = make_names(names) if convert else names
    for i, name in enumerate(table.columns):
        column = table.iloc[:, i]
        table[name] = type_convert(column, logical) if convert else column.where(column != "NA", None)
    return table


def format_column(column) -> list[str]:
    """Text of one data frame column as write.table(quote = FALSE) prints it."""
    column = pd.Series(column)
    if pd.api.types.is_float_dtype(column):
        return format_doubles(column.to_numpy(dtype=np.float64, na_value=np.nan))
    if pd.api.types.is_bool_dtype(column):
        text = np.where(column.fillna(False).to_numpy(dtype=bool), "TRUE", "FALSE").tolist()
    elif pd.api.types.is_integer_dtype(column):
        text = [str(v) for v in column.fillna(0).tolist()]
    else:
        text = [str(v) for v in column.tolist()]
    for i in np.flatnonzero(column.isna()):
        text[i] = "NA"
    return text


def write_table(path: str | Path, table: pd.DataFrame, row_names: Sequence[str] | None = None) -> None:
    """write.table(quote = FALSE, sep = "\\t"); with row names the header has one field less."""
    columns = [format_column(table.iloc[:, i]) for i in range(table.shape[1])]
    if row_names is not None:
        columns.insert(0, row_names)
    with complete_file(path) as partial, open(partial, "w", encoding="utf-8", newline="") as fh:
        fh.write("\t".join(table.columns) + "\n")
        fh.writelines("\t".join(row) + "\n" for row in zip(*columns, strict=True))
