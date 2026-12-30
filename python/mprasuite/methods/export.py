"""`mprasuite export`: the counts in the form that mpralm and MPRAnalyze need.

Both get what `mprasuite model` uses: the same oligos, variants, replicates, controls and size factors. For a library OL26 with a
cell type K562:

    OL26.oligos.tsv.gz          every oligo ID, and the row of the counts that it belongs to; oligos of identical sequence share one
    OL26.variants.tsv.gz        every variant ID, the number of its test, and the rows of its two alleles
    OL26_K562.samples.tsv       the replicates of plasmid and cell type, their size factors and their detected barcodes
    OL26_K562.sums.tsv.gz       counts of each row, summed over its barcodes, for mpralm
    OL26_K562.pools.tsv.gz      counts of each row, summed over groups of its barcodes, for MPRAnalyze
"""

from __future__ import annotations

import gzip
import logging
from collections.abc import Sequence
from pathlib import Path

import click
import numpy as np
import pandas as pd

from .. import rcompat
from ..model.cli import _files
from ..model.inputs import PLASMID, Barcodes, read_condition
from ..model.pipeline import Library, load_library
from ..model.skew import Pairs, pair_alleles
from . import read_summary

log = logging.getLogger(__name__)
_SEED = 20261224  # for the division into pools: the same library always gives the same files


def barcodes_of(tables: Sequence[Barcodes], names: Sequence[str]) -> tuple[np.ndarray, np.ndarray]:
    """The row in the count matrix and the counts of every barcode that was seen in the replicates `names`, sorted by row."""
    table = next((t for t in tables if set(names) <= set(t.names)), None)
    if table is None:
        raise ValueError("MPRAnalyze needs the counts of every barcode, but the table has only their sums for each oligo")
    columns = [table.names.index(name) for name in names]
    rows = np.concatenate([rows for rows, _ in table.parts])
    counts = np.concatenate([values[:, columns] for _, values in table.parts])
    seen = counts.any(axis=1)
    order = np.argsort(rows[seen], kind="stable")
    return rows[seen][order], counts[seen][order]


def pool(rows: np.ndarray, counts: np.ndarray, pools: int, fewest: int) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    """Divide the barcodes of every oligo at random into `pools` groups of equal size, or into fewer, so that each has at least `fewest`
    barcodes, and add up their counts. `rows` must be sorted. Returns the row and the number of every group, and its counts."""
    order = np.lexsort((np.random.default_rng(_SEED).random(len(rows)), rows))  # the rows stay sorted
    place = np.arange(len(rows)) - np.searchsorted(rows, rows)
    groups = np.clip(np.bincount(rows)[rows] // fewest, 1, pools)
    key = rows.astype(np.int64) * pools + place % groups
    found, group = np.unique(key, return_inverse=True)
    totals = np.column_stack([np.bincount(group, column) for column in counts[order].T]).astype(np.int64)
    return found // pools, found % pools + 1, totals


def _write(path: Path, table: pd.DataFrame) -> None:
    with rcompat.complete_file(path) as partial:
        if path.suffix != ".gz":
            table.to_csv(partial, sep="\t", index=False, na_rep="NA")
            return
        # without a time stamp, so that the same content is the same file
        with open(partial, "wb") as raw, gzip.GzipFile("", "wb", compresslevel=4, fileobj=raw, mtime=0) as fh:
            table.to_csv(fh, sep="\t", index=False, na_rep="NA")


def names_of(data: Library, pairs: Pairs, neg_ctrl: str) -> tuple[pd.DataFrame, pd.DataFrame]:
    """The tables that lead from IDs to rows of the counts, and to the tests of variants."""
    counted = data.attribute_rows >= 0
    rows = np.array(data.counts.oligos, dtype=object)
    oligos = pd.DataFrame({
        "ID": data.attributes["ID"][counted],
        "oligo": rows[data.attribute_rows[counted]],
        "control": (data.attributes["ctrl_exp"] == neg_ctrl)[counted],
    })  # fmt: skip
    complete = np.flatnonzero(pairs.complete)
    tested, place = pairs.distinct(complete)
    variants = pd.DataFrame({
        "ID": pairs.table["ID"].to_numpy()[complete],
        "variant": place + 1,
        "ref": rows[pairs.ref[tested][place]],
        "alt": rows[pairs.alt[tested][place]],
    })  # fmt: skip
    return oligos, variants


@click.command("export")
@click.option("--counts", required=True, callback=_files, metavar="FILE[,FILE...]", help="As for `mprasuite model`.")
@click.option("--attributes", required=True, type=click.Path(exists=True, dir_okay=False), help="As for `mprasuite model`.")
@click.option("--condition", required=True, type=click.Path(exists=True, dir_okay=False), help="As for `mprasuite model`.")
@click.option("--id", "library", required=True, help="Library name, used in all file names.")
@click.option("--outdir", default=".", type=click.Path(file_okay=False))
@click.option("--model-summary", required=True, type=click.Path(exists=True, dir_okay=False),
              help="{id}.model.json of the model step, for its size factors, controls and cell types.")
@click.option("--barcodes/--no-barcodes", "by_barcode", default=False, show_default=True, help="Also write the pools, for MPRAnalyze.")
@click.option("--pools", default=10, show_default=True, type=click.IntRange(0),
              help="Groups into which the barcodes of an oligo are divided. 0: one for every barcode")
@click.option("--per-pool", default=10, show_default=True, type=click.IntRange(1),
              help="Fewest barcodes in a group; oligos with few barcodes get fewer groups.")
def export(counts, attributes, condition, library, outdir, model_summary, by_barcode, pools, per_pool):
    """Write the counts in the form that mpralm and MPRAnalyze need."""
    logging.basicConfig(level=logging.INFO, format="%(message)s")
    outdir = Path(outdir)
    outdir.mkdir(parents=True, exist_ok=True)
    try:
        summary = read_summary(model_summary)
        options = summary["options"]
        samples, neg_ctrl, errors = read_condition(condition), options["neg_ctrl"], options["reproduce_errors"]
        if not errors:  # as in the model
            samples = samples.without(options["exclude"])
        data = load_library(samples, counts, attributes, neg_ctrl, options["pos_ctrl"], library, options["legacy_method"], errors, by_barcode)
        pairs = pair_alleles(data.attributes, data.attribute_rows, errors)
        oligos, variants = names_of(data, pairs, neg_ctrl)
        _write(outdir / f"{library}.oligos.tsv.gz", oligos)
        _write(outdir / f"{library}.variants.tsv.gz", variants)
        size_factors = {sample["name"]: sample["size_factor"] for sample in summary["samples"]}
        # mpralm needs one plasmid column per RNA column and drops the surplus; this says which to keep
        detected = {sample["name"]: sample.get("detected_barcodes") for sample in summary["samples"]}
        rows = pd.DataFrame({"oligo": data.counts.oligos, "control": data.rows_with(data.attributes["ctrl_exp"] == neg_ctrl)})
        for cell in summary["cell_types"]:
            columns = [i for group in (PLASMID, cell) for i in samples.columns(group)]
            names = [samples.names[i] for i in columns]
            missing_sf = [name for name in names if name not in size_factors]
            if missing_sf:
                raise ValueError(f"{model_summary} has no size factor for replicate(s): {', '.join(missing_sf)}")
            _write(outdir / f"{library}_{cell}.samples.tsv", pd.DataFrame({
                "replicate": names,
                "material": ["DNA" if samples.cells[i] == PLASMID else "RNA" for i in columns],
                "size_factor": [size_factors[name] for name in names],
                "detected_barcodes": [detected.get(name) for name in names],
            }))  # fmt: skip
            sums = pd.DataFrame(data.counts.matrix[:, columns], columns=names)
            _write(outdir / f"{library}_{cell}.sums.tsv.gz", pd.concat([rows, sums], axis=1))
            if by_barcode:
                row, values = barcodes_of(data.counts.barcodes, names)
                if len(row):
                    # as many groups as an oligo has barcodes at most, if every barcode is to be one
                    row, number, values = pool(row, values, pools or int(np.bincount(row).max()), per_pool if pools else 1)
                    table = pd.DataFrame({"oligo": np.array(data.counts.oligos, dtype=object)[row], "pool": number})
                    pools_df = pd.concat([table, pd.DataFrame(values, columns=names)], axis=1)
                else:
                    pools_df = pd.DataFrame(columns=["oligo", "pool", *names])
                _write(outdir / f"{library}_{cell}.pools.tsv.gz", pools_df)
            log.info("%s: %d oligos, %d variants", cell, len(rows), variants["variant"].nunique())
    except (ValueError, OSError) as exc:
        raise click.ClickException(str(exc)) from exc
