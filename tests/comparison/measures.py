"""Do two pipelines, or two versions of one, get the same result from the same reads? Five measures on their barcode counts and dictionaries, each with the range that is normal.

    python tests/comparison/measures.py --a NEW.count.gz --b OLD.count.gz [--dictionary-a NEW.ct.parsed.gz --dictionary-b OLD.ct.parsed.gz]
        [--attributes FILE] [--condition FILE] [--out FOLDER] [--strict]

A is the pipeline to be judged, B the existing one. The tables have a row for each barcode, with the columns Barcode and Oligo and one for each replicate, as written by
`mprasuite count-compile` and by the old pipeline, and as released on ENCODE; plain or gzipped.

     6  same oligo    Do the barcodes that both have sit on the same oligo?
     7  lost, gained  How many plasmid reads belong to barcodes that only one of the two has? With the dictionaries: why?
     8  right         Do the gained barcodes sit on the right oligo? Their RNA tells, which no pipeline looks at when it makes its dictionary.
     9  same counts   Does a barcode have the same counts in both?
    10  same result   Do log2(RNA/plasmid) of the oligos, and the difference between the two alleles of a variant, stay the same?

Prints a table: "ok" is what two good pipelines give, "look at this" is not. With --out, writes the same as measures.json, and lists of what lies behind the numbers.
docs/TESTING.md explains the measures. Errors that both pipelines share show in none of them. Needs numpy and pandas; MPRASuite itself need not be installed.
"""

from __future__ import annotations

import argparse
import json
import re
import sys
import zlib
from collections.abc import Iterable
from dataclasses import dataclass
from pathlib import Path

import numpy as np
import pandas as pd

OK, BAD, UNKNOWN = "ok", "look at this", "not judged"
# What two good pipelines give: the lowest and the highest value, and how the table says it
NORMAL = {
    "same oligo":   (0.999, 1,      "at least 99.9%"),
    "lost":         (0,     0.02,   "at most 2%"),
    "gained right": (0.95,  np.inf, "at least 95%"),  # an estimate, which can come out above 100%
    "same counts":  (1,     1,      "100%"),
    "slope":        (0.97,  1.03,   "0.97 to 1.03"),
    "correlation":  (0.99,  np.inf, "at least 0.99"),
    "moved":        (0,     0.01,   "at most 1%"),
}  # fmt: skip
PLASMID = "DNA"  # its cell type in a condition file
NOT_COUNTS = {"Barcode", "Oligo", "Error", "CIGAR", "MD", "cs", "Aln_Start:Stop"}  # all other columns are replicates
VARIANT = ["SNP", "window", "strand", "haplotype"]  # the same for its two alleles
FEWEST_BARCODES = 10  # of an oligo, for its log2(RNA/plasmid)
MOVED = 0.5  # log2
LISTED = 10_000  # barcodes on another oligo, at most


# --- input -----------------------------------------------------------------------------------------


@dataclass(frozen=True)
class Table:
    """The barcodes of one pipeline that have an oligo."""

    key: pd.Index  # see checked
    barcode: pd.Series
    oligo: np.ndarray  # its number, see Oligos
    counts: dict[str, np.ndarray]  # by replicate; empty without count tables
    reads: np.ndarray  # plasmid reads, all replicates together; without count tables, the reads in the dictionary


class Oligos:
    """Numbers for the oligos, the same in both tables. Oligos with the same sequence are one: version 2 calls it (A;B), the old pipeline A or B."""

    def __init__(self, names: Iterable[str]):
        group: dict[str, list[str]] = {}
        for first, *others in map(members, names):
            ids = group.setdefault(first, [first])
            for other in others:
                more = group.setdefault(other, [other])
                if more is not ids:
                    ids += more
                    group |= dict.fromkeys(more, ids)
        groups = list({id(ids): ids for ids in group.values()}.values())
        self.names = np.array([ids[0] if len(ids) == 1 else f"({';'.join(ids)})" for ids in groups], dtype=object)
        self.number = {name: number for number, ids in enumerate(groups) for name in ids}

    def of(self, column: pd.Series) -> np.ndarray:
        """The numbers of a categorical column of names."""
        return np.array([self.number[members(name)[0]] for name in column.cat.categories], dtype=np.int32)[column.cat.codes]


def members(name: str) -> list[str]:
    """The oligos behind a name: A and B for (A;B)."""
    return name[1:-1].split(";") if name.startswith("(") and name.endswith(")") else [name]


def read(path: Path, **options) -> pd.DataFrame:
    try:
        with open(path, "rb") as file:
            packed = file.read(2) == b"\x1f\x8b"
        return pd.read_csv(path, sep="\t", na_filter=False, compression="gzip" if packed else None, **options)
    except (OSError, EOFError, ValueError, zlib.error) as error:
        raise SystemExit(f"cannot read {path}: {error}") from error


def shared_replicates(a: Path, b: Path, condition: Path | None) -> tuple[dict[str, list[str]], list[str]]:
    """The replicates that both tables have, by cell type, with DNA for the plasmid; and messages about all others."""
    found = {side: replicates_of(path) for side, path in (("A", a), ("B", b))}
    names = [name for name in found["A"] if name in found["B"]]
    kinds = cell_types(names, condition)
    if not kinds:
        raise SystemExit(f"no replicate to compare: A has {', '.join(found['A'])}, B has {', '.join(found['B'])}" + (f", and {condition} has none that is in both" if names else ""))
    messages = [f"only {side} has {', '.join(others)}" for side in "AB" if (others := [name for name in found[side] if name not in names])]
    if others := [name for name in names if name not in kinds]:
        messages.append(f"{condition.name} does not have {', '.join(others)}")
    return {cell: [name for name in kinds if kinds[name] == cell] for cell in dict.fromkeys(kinds.values())}, messages


def replicates_of(path: Path) -> list[str]:
    columns = read(path, nrows=0).columns
    if missing := {"Barcode", "Oligo"} - set(columns):
        raise SystemExit(f"{path} is not a table of counts by barcode: it has no column {' and '.join(sorted(missing))}")
    return [name for name in columns if name not in NOT_COUNTS]


def cell_types(names: list[str], condition: Path | None) -> dict[str, str]:
    """The cell type of each replicate. Without a condition file, plasmid_r1 and DNA_1 are plasmid, and k562_r1 and k562_2 belong to k562."""
    if condition is None:
        return {name: PLASMID if name.lower().startswith(("plasmid", "dna")) else re.sub(r"(.+)_[rR]?\d+.*", r"\1", name) for name in names}
    try:
        rows = [line.split("\t") for line in condition.read_text(encoding="utf-8").splitlines() if line.strip()]
    except (OSError, UnicodeDecodeError) as error:
        raise SystemExit(f"cannot read {condition}: {error}") from error
    if any(len(row) != 2 for row in rows):
        raise SystemExit(f"{condition} must have two columns, replicate and cell type, with a tab between them")
    kinds = {name.strip(): cell.strip() for name, cell in rows}
    return {name: kinds[name] for name in names if name in kinds}


def read_counts(path: Path, cells: dict[str, list[str]]) -> pd.DataFrame:
    """The barcodes with a read in one of the replicates. Tables of the old pipeline also list those that were only seen in other cell types."""
    names = [name for group in cells.values() for name in group]
    table = read(path, usecols=["Barcode", "Oligo", *names], dtype={"Barcode": str, "Oligo": "category", **dict.fromkeys(names, np.int32)})
    return checked(path, table[(table[names] > 0).any(axis=1)])


def read_dictionary(path: Path, with_oligos: bool) -> pd.DataFrame:
    """The barcodes with their flag: 0 for one oligo, 1 for several, 2 if none fits well. `with_oligos`: also the oligo, and the reads."""
    columns = {0: "Barcode", 4: "flag"} | ({1: "Oligo", 3: "reads"} if with_oligos else {})
    kinds = {0: str, 1: str, 3: np.int64, 4: np.int8}
    return checked(path, read(path, header=None, usecols=list(columns), dtype={number: kinds[number] for number in columns}).rename(columns=columns))


def checked(path: Path, table: pd.DataFrame) -> pd.DataFrame:
    """Without the barcodes that have an N. The index is a 64-bit number for each barcode, because numbers are found much faster than text; that any two of 40 million barcodes
    get the same one has a chance of 1 in 20,000."""
    table = table[~table["Barcode"].str.contains("N", regex=False)]
    table = table.set_index(pd.Index(pd.util.hash_array(table["Barcode"].to_numpy(dtype=object), categorize=False)))
    if (twice := table.index.duplicated()).any():
        raise SystemExit(f"{path} has several rows for {twice.sum():,} barcodes, such as {table['Barcode'].iloc[twice.argmax()]}")
    return table


class Both:
    """The barcodes of A and B side by side, as numbers of the rows of each. `cells`: the replicates that both have, by cell type."""

    def __init__(self, a: Table, b: Table, oligos: Oligos, cells: dict[str, list[str]]):
        self.a, self.b, self.oligos, self.number, self.cells = a, b, oligos, len(oligos.names), cells
        self.rna = {cell: names for cell, names in cells.items() if cell != PLASMID}
        place = b.key.get_indexer(a.key)
        self.in_a, self.only_a = np.flatnonzero(place >= 0), np.flatnonzero(place < 0)
        self.in_b = place[self.in_a]  # the same barcodes as in_a
        alone = np.ones(len(b.key), dtype=bool)
        alone[self.in_b] = False
        self.only_b = np.flatnonzero(alone)
        self.same = a.oligo[self.in_a] == b.oligo[self.in_b]


# --- the measures ----------------------------------------------------------------------------------


def line(measure: int, name: str, what: str, value: float | None, why: str = "", **more) -> dict:
    """One line of the result. `why` says why there is no value, or none to be trusted. A line that is a detail of another one has its name as `of`."""
    known = value is not None and np.isfinite(value)
    low, high, normal = NORMAL.get(name, (None, None, None))
    verdict = UNKNOWN if why or not known else None if normal is None else OK if low <= value <= high else BAD
    return {"measure": measure, "name": name, "what": what, "value": float(value) if known else None, "normal": normal, "verdict": verdict} | ({"why": why} if why else {}) | more


def share(part: float, whole: float) -> float | None:
    return float(part / whole) if whole else None


def same_oligo(both: Both) -> dict:
    n = len(both.same)
    return line(6, "same oligo", f"same oligo, of {n:,} barcodes that both have", share(both.same.sum(), n), "" if n else "no barcode is in both", barcodes=n)


# By the flag in the dictionary of the pipeline that lacks a barcode, which is -1 here if the barcode is not there
REASONS = {1: ("conflict", "several oligos (conflict)"), 2: ("poor match", "no oligo fits well (poor match)"), -1: ("not in the dictionary", "missing"),
           0: ("not counted", "one oligo, but not in the counts")}  # fmt: skip


def lost_and_gained(both: Both, kind: str, dictionaries: dict[str, pd.DataFrame], why: str) -> list[dict]:
    """`kind`: of the reads. The dictionary of the pipeline that lacks a barcode tells the reason, if it was given."""
    lines, whole = [], both.b.reads.sum()
    for name, table, rows, has, lacks in (("lost", both.b, both.only_b, "B", "A"), ("gained", both.a, both.only_a, "A", "B")):
        reads = table.reads[rows]
        lines.append(line(7, name, f"{name}: {kind} reads of {len(rows):,} barcodes that only {has} has", share(reads.sum(), whole), why, barcodes=len(rows)))
        if lacks in dictionaries and not why:
            flags = dictionaries[lacks]["flag"]
            place = flags.index.get_indexer(table.key[rows])
            flag = np.where(place >= 0, flags.to_numpy()[place], -1)
            for number, (reason, what) in REASONS.items():
                if (chosen := flag == number).any():
                    lines.append(line(7, f"{name}: {reason}", f"in the dictionary of {lacks}: {what}", share(reads[chosen].sum(), whole), of=name, barcodes=int(chosen.sum())))
    return lines


GROUPS = 50  # of oligos: the standard error comes from what happens to the result without each of them
FEWEST_READS = 200  # in the plasmid, of the undisputed barcodes of an oligo, so that its activity is known
MOST_RNA = 30  # times what the plasmid reads let expect; what a barcode has beyond that does not count
TO_JUDGE = {"barcodes": 500, "reads": 0.001, "error": 0.05}  # at least, at least, and below


def right_by_rna(both: Both, why: str) -> list[dict]:
    """Of the gained barcodes, for which there is a normal range, and of the lost ones. Barcodes that a pipeline leaves out because of their RNA cannot be judged by it."""
    lines, whole = [], both.b.reads.sum()
    for name, table, rows, undisputed in (("gained", both.a, both.only_a, both.in_a[both.same]), ("lost", both.b, both.only_b, both.in_b[both.same])):
        value, error, reason = None, None, why
        if not reason and len(rows) < TO_JUDGE["barcodes"]:
            reason = f"there are {len(rows):,} barcodes, and it takes {TO_JUDGE['barcodes']}"
        if not reason:
            value, error = on_right_oligo(both, table, rows, undisputed)
            limit = NORMAL["gained right"][0]
            if not np.isfinite([value, error]).all():
                value, error, reason = None, None, "the RNA does not tell"
            elif (reads := table.reads[rows].sum() / whole) < TO_JUDGE["reads"]:
                reason = f"they have {reads:.2%} of the plasmid reads, and it takes {TO_JUDGE['reads']:.1%}"
            elif name == "gained" and value + 2 * error < limit:
                pass  # clearly too few, however large the error is
            elif error >= TO_JUDGE["error"]:
                reason = f"the standard error must be below {TO_JUDGE['error']:.0%}"
            elif name == "gained" and value < limit:
                reason = "less than two standard errors below the limit, which can be chance"
        lines.append(line(8, f"{name} right", f"{name} barcodes on the right oligo, by their RNA", value, reason, error=error))
    return lines


def on_right_oligo(both: Both, table: Table, rows: np.ndarray, undisputed: np.ndarray) -> tuple[float, float]:
    """The share of the barcodes `rows` that sit on the right oligo, and its standard error. The RNA tells, which no pipeline looks at when it makes its dictionary.

    A barcode on the right oligo has the RNA per plasmid read of that oligo (its activity), and one on a wrong oligo on average that of the library. So over many barcodes
        RNA = f * (share * activity + (1 - share) * mean activity) * plasmid
    where f is a factor that all of them have in common; misread copies of barcodes, for example, are more frequent among RNA reads. Share and f follow from two sums over the
    barcodes, one weighted by the activity and one not. With sums instead of ratios of single barcodes, noise in the plasmid reads does no harm.

    The activity comes from the `undisputed` barcodes, which have the oligo in both pipelines, always without the barcode in question. They also give the scale: 1 is the result
    for them, and 0 that for the barcodes `rows` if their oligos are dealt out among them at random."""
    plasmid, *rna = (at_one_depth([table.counts[name] for name in names]) for names in (both.cells[PLASMID], *both.rna.values()))
    found = np.array([shares(table.oligo, plasmid, reads, rows, undisputed, both.number) for reads in rna])
    found = found[np.isfinite(found).all(axis=1)]
    if not len(found):
        return np.nan, np.nan
    weight = 1 / np.maximum(standard_error(found[:, 1:]), 1e-4) ** 2
    together = weight @ found / weight.sum()  # the cell types have the barcodes in common, so that the error must come from the sum
    return float(together[0]), float(standard_error(together[1:]))


def shares(oligo: np.ndarray, plasmid: np.ndarray, rna: np.ndarray, rows: np.ndarray, undisputed: np.ndarray, number: int) -> np.ndarray:
    """What on_right_oligo explains, in one cell type: the share, and the same without each group of oligos. `number`: of oligos."""
    of_oligo = [np.bincount(oligo[undisputed], reads[undisputed], number) for reads in (plasmid, rna)]
    mean = share(of_oligo[1].sum(), of_oligo[0].sum()) or np.nan

    def solve(barcodes: np.ndarray, on: np.ndarray, own: int = 0) -> np.ndarray:
        """As if the barcodes were on the oligos `on`. With `own`, they are undisputed ones."""
        x, y = plasmid[barcodes], rna[barcodes]
        others = of_oligo[0][on] - own * x, of_oligo[1][on] - own * y
        some = (x + y > 0) & (others[0] >= FEWEST_READS)
        x, y, activity = x[some], y[some], np.maximum(others[1][some] / others[0][some], mean / 20)
        y = np.minimum(y, MOST_RNA * np.maximum(activity, mean) * (x + 1))
        weight = 1 / (activity * (activity + mean))
        terms = (activity * y, mean * y, activity**2 * x, activity * mean * x, mean**2 * x)
        sums = np.array([np.bincount(on[some] % GROUPS, weight * term, GROUPS) for term in terms])
        total = sums.sum(axis=1)
        ay, my, aa, am, mm = np.column_stack([total, total[:, None] - sums])
        # The solution of ay = right * aa + wrong * am and my = right * am + wrong * mm, but for a factor that right and wrong have in common
        right, wrong = ay * mm - my * am, my * aa - ay * am
        return right / (right + wrong)

    with np.errstate(divide="ignore", invalid="ignore"):
        random = np.random.default_rng(1)
        one, zero = solve(undisputed, oligo[undisputed], own=1)[0], np.mean([solve(rows, random.permutation(oligo[rows]))[0] for _ in range(10)])
        return (solve(rows, oligo[rows]) - zero) / (one - zero)


def at_one_depth(counts: list[np.ndarray]) -> np.ndarray:
    """The sum of replicates, after they were brought to the same number of reads."""
    depth = np.array([column.sum(dtype=np.int64) for column in counts])
    return sum((column * (depth[depth > 0].mean() / n) for column, n in zip(counts, depth) if n), np.zeros(len(counts[0])))


def standard_error(without: np.ndarray) -> np.ndarray:
    """The jackknife: from results that each lack one group."""
    return np.sqrt((without.shape[-1] - 1) * without.var(axis=-1))


def same_counts(both: Both, why: str) -> list[dict]:
    in_a, in_b = both.in_a[both.same], both.in_b[both.same]
    equal, some = {}, {}
    for name in both.a.counts:
        x, y = both.a.counts[name][in_a], both.b.counts[name][in_b]
        seen = (x > 0) | (y > 0)
        equal[name], some[name] = int(((x == y) & seen).sum()), int(seen.sum())
    n, by_replicate = sum(some.values()), {name: share(equal[name], some[name]) for name in some}
    what = f"same counts, of {n:,} for the same barcode and oligo" if n else "same counts"
    lines = [line(9, "same counts", what, share(sum(equal.values()), n), why or ("" if n else "no barcode is on the same oligo in both"), counts=n, replicates=by_replicate)]
    if n and lines[0]["value"] < 1:
        worst = min((name for name in some if some[name]), key=by_replicate.get)
        lines.append(line(9, "same counts: fewest", f"fewest in {worst}", by_replicate[worst], of="same counts"))
    return lines


def same_result(both: Both, cell: str, pairs: pd.DataFrame | None) -> tuple[list[dict], pd.DataFrame | None]:
    """Also returns the variants that B can measure, with their difference between the alleles in both."""
    a, b = (activity(table, both.cells[cell], both.number) for table in (both.a, both.b))
    known = np.isfinite(a) & np.isfinite(b)
    n, slope, correlation = int(known.sum()), None, None
    if n > 2 and a[known].std() and b[known].std():
        slope, correlation = np.polyfit(b[known], a[known], 1)[0], np.corrcoef(b[known], a[known])[0, 1]
    why = "" if slope is not None else f"it takes 3 oligos with {FEWEST_BARCODES} barcodes in both"
    lines = [line(10, "slope", f"{cell}, log2(RNA/plasmid) of {n:,} oligos: slope of A against B", slope, why, cell=cell, oligos=n),
             line(10, "correlation", f"{cell}, the same: correlation", correlation, why, cell=cell)]  # fmt: skip
    if pairs is None:
        return [*lines, line(10, "moved", f"{cell}, variants whose difference between the alleles moved by over {MOVED}", None, "it takes --attributes", cell=cell)], None
    ref, alt = pairs["ref"].to_numpy(), pairs["alt"].to_numpy()
    variants = pairs.assign(ref=both.oligos.names[ref], alt=both.oligos.names[alt], cell_type=cell, difference_A=a[alt] - a[ref], difference_B=b[alt] - b[ref])
    variants = variants[variants["difference_B"].notna()].assign(moved=lambda t: (t["difference_A"] - t["difference_B"]).abs())
    n, gone = len(variants), int(variants["moved"].isna().sum())
    moved = share((variants["moved"] > MOVED).sum() + gone, n)
    lines.append(line(10, "moved", f"{cell}, {n:,} variants: difference between the alleles moved by over {MOVED}, or gone", moved, "" if n else "no variant has enough barcodes in B",
                      cell=cell, variants=n, gone=gone))  # fmt: skip
    return lines, variants


def activity(table: Table, names: list[str], number: int) -> np.ndarray:
    """log2(RNA/plasmid) of each oligo: the reads of its barcodes as a share of all that are counted, mean over the RNA replicates `names`, but for those without any reads.
    NaN with too few barcodes."""
    x, values = np.bincount(table.oligo, table.reads, number), []
    for rna in (table.counts[name] for name in names):
        if not rna.any():
            continue
        y, barcodes = np.bincount(table.oligo, rna, number), np.bincount(table.oligo, (table.reads > 0) | (rna > 0), number)
        with np.errstate(divide="ignore", invalid="ignore"):
            ratio = np.log2(y / y.sum()) - np.log2(x / x.sum())
        values.append(np.where((barcodes >= FEWEST_BARCODES) & (x > 0) & (y > 0), ratio, np.nan))
    return np.mean(values, axis=0) if values else np.full(number, np.nan)


def allele_pairs(path: Path, oligos: Oligos) -> pd.DataFrame:
    """The variants with one reference and one alternative oligo, as numbers of oligos. Two oligos count once, also if several variants have them."""
    table = read(path, dtype=str).rename(columns={"Haplotype": "haplotype", "Allele": "allele"})
    if table.columns.has_duplicates:
        raise SystemExit(f"{path} has two columns for {' and '.join(sorted(set(table.columns[table.columns.duplicated()])))}")
    if missing := {"ID", "allele", *VARIANT} - {"haplotype"} - set(table):
        raise SystemExit(f"{path} has no column {' and '.join(sorted(missing))}")
    if "haplotype" not in table:
        table["haplotype"] = "NA"
    table = table.drop_duplicates("ID").assign(oligo=lambda t: np.array([oligos.number.get(members(name)[0], -1) for name in t["ID"]], dtype=np.int64))
    alleles = {allele: table[table["allele"] == allele].drop_duplicates(VARIANT, keep=False).set_index(VARIANT)["oligo"] for allele in ("ref", "alt")}
    pairs = pd.concat(alleles, axis=1, join="inner").reset_index()
    return pairs[(pairs["ref"] >= 0) & (pairs["alt"] >= 0) & (pairs["ref"] != pairs["alt"])].drop_duplicates(["ref", "alt"])


# --- everything together ---------------------------------------------------------------------------


def compare(a: Path | None = None, b: Path | None = None, dictionary_a: Path | None = None, dictionary_b: Path | None = None,
            attributes: Path | None = None, condition: Path | None = None) -> tuple[dict, dict[str, pd.DataFrame]]:  # fmt: skip
    """The content of measures.json, and the lists. Takes two count tables, two dictionaries, or both."""
    dictionaries = {side: read_dictionary(path, with_oligos=not a) for side, path in (("A", dictionary_a), ("B", dictionary_b)) if path}
    if a:
        cells, messages = shared_replicates(a, b, condition)
        frames = [read_counts(path, cells) for path in (a, b)]
        why = "" if len(cells) > 1 and PLASMID in cells else f"there is no {'RNA' if PLASMID in cells else 'plasmid'} replicate in both tables"
    else:
        cells, messages, why = {}, [], "it takes the counts, --a and --b"
        frames = [table[table["flag"] == 0].astype({"Oligo": "category"}) for table in dictionaries.values()]
    oligos = Oligos(name for frame in frames for name in frame["Oligo"].cat.categories)
    names = [name for group in cells.values() for name in group]
    tables = []
    for frame in frames:
        counts = {name: frame[name].to_numpy() for name in names}
        reads = sum((counts[name] for name in cells.get(PLASMID, [])), np.zeros(len(frame), np.int64)) if a else frame["reads"].to_numpy()
        tables.append(Table(frame.index, frame["Barcode"], oligos.of(frame["Oligo"]), counts, reads))
    both = Both(*tables, oligos, cells)

    lines = [same_oligo(both), *lost_and_gained(both, "plasmid" if a else "dictionary", dictionaries, why if a and PLASMID not in cells else "")]
    lines += [*right_by_rna(both, why), *same_counts(both, "" if a else why)]
    lists = {"lost_oligos": lost_oligos(both), "other_oligo": other_oligo(both)}
    if why:
        lines.append(line(10, "slope", "log2(RNA/plasmid) of the oligos: slope of A against B", None, why))
    else:
        pairs = allele_pairs(attributes, oligos) if attributes else None
        results = [same_result(both, cell, pairs) for cell in both.rna]
        lines += [x for some, _ in results for x in some]
        if attributes:
            variants = pd.concat([variants for _, variants in results])
            lists["moved_variants"] = variants[~(variants["moved"] <= MOVED)].sort_values("moved", ascending=False, na_position="first")
    files = {"A": (a, dictionary_a), "B": (b, dictionary_b)}
    about = {side: {"files": [str(path) for path in files[side] if path], "barcodes": len(table.key)} for side, table in zip("AB", tables)}
    return about | {"replicates": cells, "left out": messages, "measures": lines}, lists


def lost_oligos(both: Both) -> pd.DataFrame:
    """The oligos that lose barcodes, first the one that loses the most reads."""
    b, table = both.b, pd.DataFrame({"oligo": both.oligos.names})
    for what, rows in (("in_B", slice(None)), ("lost", both.only_b)):
        table[f"reads_{what}"] = np.bincount(b.oligo[rows], b.reads[rows], both.number).astype(np.int64)
        table[f"barcodes_{what}"] = np.bincount(b.oligo[rows], minlength=both.number)
    return table[table["barcodes_lost"] > 0].sort_values(["reads_lost", "barcodes_lost"], ascending=False)


def other_oligo(both: Both) -> pd.DataFrame:
    """The barcodes on another oligo, with their reads in B; first those with the most."""
    a, b, names = both.a, both.b, both.oligos.names
    in_a, in_b = both.in_a[~both.same], both.in_b[~both.same]
    order = np.argsort(-b.reads[in_b], kind="stable")[:LISTED]
    in_a, in_b = in_a[order], in_b[order]
    table = pd.DataFrame({"barcode": b.barcode.iloc[in_b].to_numpy(), "oligo_in_A": names[a.oligo[in_a]], "oligo_in_B": names[b.oligo[in_b]], "reads": b.reads[in_b]})
    return table.assign(**{f"RNA_{cell}": sum(b.counts[name][in_b] for name in replicates) for cell, replicates in both.rna.items()})


def shown(line: dict) -> str:
    """The value as text, with enough digits to see on which side of its limit it is, and that it is not quite 0 or 1."""
    if line["value"] is None:
        return "–"
    if line.get("error") is not None:  # an estimate, which can come out a little above 1; rounded down, so that it does not look better than it is
        return f"{np.floor(1000 * min(max(line['value'], 0), 1)) / 10:.1f}% ± {line['error']:.1%}"
    value, percent, (low, high, _) = round(line["value"], 9), line["name"] not in ("slope", "correlation"), NORMAL.get(line["name"], (0, 1, None))
    if percent and value in (0, 1):
        return f"{value:.0%}"
    tells = lambda short: (low <= short <= high) == (low <= value <= high) and (short in (0, 1)) == (value in (0, 1))
    digits = next(n for n in range(4 if percent else 3, 10) if tells(round(value, n)))
    return f"{value:.{digits - 2}%}" if percent else f"{value:.{digits}f}"


def describe(result: dict) -> str:
    text = [f"{side}  {', '.join(result[side]['files'])}: {result[side]['barcodes']:,} barcodes" for side in "AB"]
    if result["replicates"]:
        text.append("Replicates: " + ", ".join(f"{len(names)} {'plasmid' if cell == PLASMID else cell}" for cell, names in result["replicates"].items()))
    text += [f"Left out: {message}" for message in result["left out"]]
    rows, before = [("", "", "value", "normal", "")], None
    for x in result["measures"]:
        rows.append((str(x["measure"]) if x["measure"] != before else "", "  " * ("of" in x) + x["what"], shown(x), x["normal"] or "", ": ".join(filter(None, (x["verdict"], x.get("why"))))))
        before = x["measure"]
    a, b, c, d = (max(len(row[i]) for row in rows) for i in range(4))
    text += ["", *(f"{row[0]:>{a}}  {row[1]:<{b}}  {row[2]:<{c}}  {row[3]:<{d}}  {row[4]}".rstrip() for row in rows)]
    bad = [f"{x['name']} in {x['cell']}" if "cell" in x else x["name"] for x in result["measures"] if x["verdict"] == BAD]
    return "\n".join([*text, "", f"Not normal: {', '.join(bad)}" if bad else "All that could be judged is normal."])


def main(arguments: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    for side, pipeline in (("a", "the pipeline to be judged"), ("b", "the existing pipeline")):
        parser.add_argument(f"--{side}", type=Path, metavar="FILE", help=f"counts by barcode of {pipeline}")
        parser.add_argument(f"--dictionary-{side}", type=Path, metavar="FILE", help="its dictionary (.ct.parsed)")
    parser.add_argument("--attributes", type=Path, metavar="FILE", help="attributes of the oligos, which tell the two alleles of a variant")
    parser.add_argument("--condition", type=Path, metavar="FILE", help="replicate and cell type, DNA for plasmid, without a header; default: by the names of the replicates")
    parser.add_argument("--out", type=Path, metavar="FOLDER", help="write measures.json and the lists")
    parser.add_argument("--strict", action="store_true", help="exit with status 1 if there is something to look at")
    o = parser.parse_args(arguments)
    if bool(o.a) != bool(o.b) or not (o.a or (o.dictionary_a and o.dictionary_b)):
        parser.error("give the count tables of both pipelines (--a and --b), or both dictionaries")
    if o.out:
        try:
            o.out.mkdir(parents=True, exist_ok=True)
        except OSError as error:
            parser.error(f"cannot make the folder {o.out}: {error.strerror}")
    result, lists = compare(o.a, o.b, o.dictionary_a, o.dictionary_b, o.attributes, o.condition)
    sys.stdout.reconfigure(errors="replace")  # not every terminal can show ± and –
    print(describe(result))
    if o.out:
        (o.out / "measures.json").write_text(json.dumps(result, indent=1, allow_nan=False) + "\n")
        for name, table in lists.items():
            table.to_csv(o.out / f"{name}.tsv", sep="\t", index=False, float_format="%.4f")
        print(f"Written to {o.out}: measures.json, {', '.join(f'{name}.tsv' for name in lists)}")
    return int(o.strict and any(line["verdict"] == BAD for line in result["measures"]))


if __name__ == "__main__":
    sys.exit(main())
