#!/usr/bin/env python3
"""Recover the normalisation offsets of an MPRAmodel run from its released files.

MPRAmodel multiplies the DESeq2 size factors of each cell type by 2^(mode of its log2 fold changes). The
mode is read off a 512-point grid spanned by the most extreme fold changes, so it carries their rounding
errors into every reported value. `mprasuite model` finds the same factors as the original runs, to the last
bit. This script recovers them from the released files without computing any fold change, as an independent
check and for tables of runs whose factor cannot be recomputed (`--normalization-offsets`).

The factor follows from the released files alone. The table of a cell type has exp_mean, the mean of its
normalised counts, and

    offset = mean(count / DESeq2 size factor) / exp_mean        for every oligo

That gives it to about 1e-15, which is not enough: the search for a dispersion stops at a tolerance, and
one unit in the last place of the factor decides on which side of it some oligo falls, which shifts the
dispersion trend and every p-value (by up to 1e-3 for OL26 K562). So all numbers next to it are tried, and
the one that gives the most means with exactly the 15 printed digits is taken. The original factor gives
all of them, its neighbours only about 95%.

The same ratio for the plasmid samples (ctrl_mean), whose size factors are not touched, must be 1. If it
is not, the counts or their samples are not those of the original run.

    derive_offsets.py --counts F --condition F K562=activity.tsv HepG2=activity.tsv
    derive_offsets.py --truth DIR --workdir DIR [--write]      check or rewrite normalization_offsets.json
"""

from __future__ import annotations

import argparse
import json
import sys
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path[:0] = [str(HERE), str(HERE.parent / "golden" / "pipeline")]

import harness  # noqa: F401  puts the package on the path

from mprasuite import deseq
from mprasuite.compare import read_table


def read_oligo_counts(path) -> tuple[list[str], list[str], np.ndarray]:
    """Oligos, samples and counts of an oligo- or barcode-level count table."""
    header, rows = read_table(path)
    annotation = {"row.names", "Barcode", "Oligo", "Error", "CIGAR", "MD", "cs", "Aln_Start:Stop", "Aln_Start.Stop"}
    used = [i for i, name in enumerate(header) if name not in annotation]
    at = header.index("Oligo") if "Oligo" in header else 0
    oligos = sorted({row[at] for row in rows})
    index = {oligo: i for i, oligo in enumerate(oligos)}
    counts = np.zeros((len(oligos), len(used)))
    np.add.at(counts, [index[row[at]] for row in rows], np.array([[row[i] for i in used] for row in rows], dtype=float))
    return oligos, [header[i] for i in used], counts


def _mean_ratio(counts: np.ndarray, factors: np.ndarray, reported: np.ndarray) -> tuple[float, float]:
    """Mean normalised count over reported mean: the median over all oligos that have counts, and the largest relative
    deviation from it."""
    used = np.isfinite(reported) & (reported > 0)
    if used.sum() < 10:
        raise ValueError(f"only {used.sum()} oligos with counts")
    ratio = (counts[used] / factors).mean(axis=1) / reported[used]
    middle = float(np.median(ratio))
    return middle, float(np.abs(ratio / middle - 1).max())


def _reproduced(counts: np.ndarray, factors: np.ndarray, reported: np.ndarray) -> float:
    """Fraction of the reported means that are reproduced to the last digit. Like R's rowMeans, which adds
    in extended precision, and write.table, which prints 15 digits."""
    means = ((counts / factors).astype(np.longdouble).sum(axis=1) / counts.shape[1]).astype(float)
    return float(np.mean([float(f"{x:.15g}") == y for x, y in zip(means, reported)]))


def _exact(estimate: float, counts: np.ndarray, factors: np.ndarray, reported: np.ndarray, ulps=16) -> tuple[float, float]:
    """The number within `ulps` of the estimate that reproduces most of the reported means, and how many."""
    candidates = [estimate + k * np.spacing(estimate) for k in range(-ulps, ulps + 1)]
    best, offset = max((_reproduced(counts, factors * c, reported), c) for c in candidates)
    return float(offset), best


def derive_offsets(oligos, samples, counts, cell_of: dict[str, str], activity: dict[str, Path]) -> dict[str, dict]:
    """{cell: {"offset", "digits_reproduced", "plasmid_error"}}: the factor, the fraction of the reported means
    it reproduces to the last digit, and the relative error of the plasmid means, which should be about 1e-14."""
    factors = deseq.estimate_size_factors(counts)
    # "(id1;id2)" in the count table is one row per id in the activity table
    row_of = {name: i for i, oligo in enumerate(oligos) for name in oligo.removeprefix("(").removesuffix(")").split(";")}
    result = {}
    for cell, path in activity.items():
        header, rows = read_table(path)
        name, *means = (header.index(column) for column in ("ID", "ctrl_mean", "exp_mean"))
        rows = [row for row in rows if row[name] in row_of and row[means[1]] != "NA"]
        used, groups = counts[[row_of[row[name]] for row in rows]], []
        for column, wanted in zip(means, ("DNA", cell)):
            members = [i for i, sample in enumerate(samples) if cell_of[sample] == wanted]
            if not members:
                raise ValueError(f"no sample of {wanted} in the count table; it has {', '.join(samples)}")
            groups.append((used[:, members], factors[members], np.array([float(row[column]) for row in rows])))

        plasmid, spread = _mean_ratio(*groups[0])
        plasmid_error = max(abs(plasmid - 1), spread)
        if plasmid_error > 1e-9:
            raise ValueError(f"{path}: the plasmid means are not those of these counts (ratio {plasmid!r}, spread "
                             f"{spread:.1e}); some samples or oligos of the original run are missing or extra")
        estimate, _ = _mean_ratio(*groups[1])
        offset, reproduced = _exact(estimate, *groups[1])
        result[cell] = {"offset": offset, "digits_reproduced": reproduced, "plasmid_error": plasmid_error}
    return result


def check_recorded(truth: Path, workdir: Path, write: bool) -> int:
    """Derive the offsets of every library of run_encode.py again and compare them with the recorded ones."""
    from run_encode import LIBRARIES, Release, prepare_model_inputs

    path = HERE / "normalization_offsets.json"
    recorded, release, unchanged = json.loads(path.read_text()), Release(truth), True
    for library in LIBRARIES:
        counts, _, condition = prepare_model_inputs(library, release, workdir / "inputs" / library)
        cell_of = dict(line.split("\t") for line in condition.read_text().splitlines())
        activity = {row["sample"]: release.path(row) for row in release.rows_for(tier="model", library=library, role="activity")}
        offsets = recorded[library]["offsets"]
        for cell, found in derive_offsets(*read_oligo_counts(counts), cell_of, activity).items():
            same = found["offset"] == offsets.get(cell)
            print(f"{library} {cell}: {found['offset']!r} reproduces {found['digits_reproduced']:.3%} of the means, "
                  f"{'as recorded' if same else f'recorded: {offsets.get(cell)!r}'}")
            unchanged &= same
            offsets[cell] = found["offset"]
    if write:
        path.write_text(json.dumps(recorded, indent=2) + "\n")
    return 0 if write or unchanged else 1


def main():
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--counts", help="joint counts of all cell types, by oligo or by barcode")
    parser.add_argument("--condition", help="replicate<TAB>celltype, no header")
    parser.add_argument("activity", nargs="*", metavar="CELL=FILE", help="activity table of each cell type")
    parser.add_argument("--truth", type=Path, help="directory filled by fetch.py")
    parser.add_argument("--workdir", type=Path, help="with --truth: where the model inputs are kept")
    parser.add_argument("--write", action="store_true", help="with --truth: update normalization_offsets.json")
    a = parser.parse_args()
    try:
        if a.truth and a.workdir:
            return check_recorded(a.truth, a.workdir, a.write)
        if not (a.counts and a.condition and a.activity):
            parser.error("give --counts, --condition and CELL=FILE, or --truth and --workdir")
        cell_of = dict(line.split("\t")[:2] for line in Path(a.condition).read_text().splitlines())
        found = derive_offsets(*read_oligo_counts(a.counts), cell_of, dict(item.split("=", 1) for item in a.activity))
    except (ValueError, OSError) as error:
        raise SystemExit(f"error: {error}") from error
    print(json.dumps(found, indent=2))
    print("--normalization-offsets", ",".join(f"{cell}={values['offset']!r}" for cell, values in found.items()), file=sys.stderr)
    return 0


if __name__ == "__main__":
    sys.exit(main())
