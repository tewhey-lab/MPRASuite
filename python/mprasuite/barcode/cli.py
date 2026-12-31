"""`mprasuite barcode-model`: activity and skew from the likelihood of every single barcode."""

from __future__ import annotations

import time
from datetime import date as date_type
from pathlib import Path

import click
import numpy as np

from .. import dumps_json, presets, rcompat


def _files(ctx, param, value):
    if value is None:
        return None
    paths = [Path(p) for p in str(value).split(",") if p]
    for path in paths:
        if not path.is_file():
            raise click.BadParameter(f"{path} is not a file")
    return paths


@click.command("barcode-model")
@click.option("--counts", required=True, callback=_files, metavar="FILE[,FILE...]",
              help="Barcode-level count table(s): the columns Barcode, Oligo and one per replicate.")  # fmt: skip
@click.option("--attributes", required=True, type=click.Path(exists=True, dir_okay=False),
              help="Oligo attributes, as for `mprasuite model`.")  # fmt: skip
@click.option("--condition", required=True, type=click.Path(exists=True, dir_okay=False),
              help="Replicate and cell type, one pair per line.")  # fmt: skip
@click.option("--id", "library", required=True, help="Library name, used in all file names.")
@click.option("--outdir", required=True, type=click.Path(file_okay=False))
@click.option("--dictionary", type=click.Path(exists=True, dir_okay=False),
              help="Barcode-oligo dictionary (.ct.parsed). Without it every barcode is put in one class, "
                   "which costs the model the accuracy it gets from knowing which barcodes are thin.")  # fmt: skip
@click.option("--neg-ctrl", default="negCtrl", show_default=True, help="Project of the negative controls.")
@click.option("--pos-ctrl", default="expCtrl", show_default=True, help="Project of the positive controls.")
@click.option("--fit-cache", type=click.Path(file_okay=False),
              help="Where to keep the learned noise of the library and the experiment, the expensive part. "
                   "Reused by later runs of the same library. The fits are seeded, so a run that finds a "
                   "cache gives what the same run with an empty one gives; the pipeline still points this "
                   "at the task's own directory, so no pipeline run inherits another's.")  # fmt: skip
@click.option("--refit", is_flag=True, help="Learn the noise again even if the cache has it.")
@click.option("--prior/--no-prior", default=False, show_default=True,
              help="Also give shrunk skews from a prior learned on the data (empirical Bayes). "
                   "For estimation only: the p-values stay the likelihood-ratio ones.")  # fmt: skip
@click.option("--cutoff", type=click.FloatRange(0, 1, min_open=True), default=0.01, show_default=True,
              help="Adjusted activity p-value at which an allele counts as active, for Skew_logFDR_act.")  # fmt: skip
@click.option("--correction", type=click.Choice(["BH", "BF"]), default="BH", show_default=True)
@click.option("--activity-fold", type=click.FloatRange(min=0), default=None, show_default="the preset's",
              help="Doublings of activity an allele needs as well; 0 turns the floor off. The same floor "
                   "`mprasuite model` uses, so that the two methods call the same alleles active.")  # fmt: skip
@click.option("--exclude", default="", help="Cell types to leave out, comma-separated.")
@click.option("--sample", type=click.IntRange(min=1000), default=500_000, show_default=True,
              help="Barcodes drawn when the noise is learned.")  # fmt: skip
@click.option("--seed", type=int, default=1, show_default=True, help="For the two random halves.")
@click.option("--date", help="Date in file names, YYYYMMDD.  [default: today]")
@click.option("--preset", default="v2", show_default=True,
              help="Named behaviour or ENCODE accession. No released file was made with this method, so the "
                   "preset only decides --activity-fold here and is recorded with the results.")  # fmt: skip
@click.option("--threads", type=click.IntRange(min=0), default=0, show_default="all cores")
def barcode_model(counts, attributes, condition, library, outdir, dictionary, neg_ctrl, pos_ctrl, fit_cache,
                  refit, prior, cutoff, correction, activity_fold, exclude, sample, seed, date, preset, threads):
    """Activity and allelic skew from a likelihood for every single barcode.

    This is the slow, accurate option: hours of CPU for a dataset where `mprasuite model` takes seconds. It
    buys more precise effect sizes and p-values that are calibrated on the data itself, and it bounds the
    influence of a single dominant barcode inside the likelihood rather than flagging it afterwards. It
    does not rank functional variants much better -- see docs/STATISTICS.md.

    It needs a barcode-level count table, not the oligo-level one, and numba:
    `pip install 'mprasuite[barcode-model]'`.
    """
    # imported here, not at the top, so that `mprasuite --help` works without numba installed
    from ._numba import njit  # noqa: F401  -- its one job is to fail with an instruction if numba is missing

    if threads:
        import numba

        # A scheduler may give the task more CPUs than numba is willing to use; asking for more raises.
        numba.set_num_threads(min(threads, numba.config.NUMBA_DEFAULT_NUM_THREADS))
    from ..model.inputs import read_condition
    from ..model.pipeline import load_library
    from .fits import fit
    from .inputs import build
    from .output import write
    from .run import analyse

    started = time.time()
    out = Path(outdir)
    out.mkdir(parents=True, exist_ok=True)
    stamp = date or date_type.today().strftime("%Y%m%d")
    if not (len(stamp) == 8 and stamp.isdigit()):
        raise click.BadParameter(f"{stamp!r} is not of the form YYYYMMDD", param_hint="--date")
    try:
        preset = presets.resolve(preset)
        if activity_fold is None:
            activity_fold = presets.options(preset, "model")["activity_fold"]
    except ValueError as exc:
        raise click.ClickException(str(exc)) from exc
    samples = read_condition(condition)
    left_out = [c.strip() for c in exclude.split(",") if c.strip()]
    if left_out:
        samples = samples.without(left_out)
    data = load_library(samples, counts, Path(attributes), neg_ctrl, pos_ctrl, library,
                        legacy=False, errors=False, barcodes=True, texts=dictionary is not None)  # fmt: skip

    summaries = {}
    for cell in samples.cell_types:
        click.echo(f"== {library} {cell}")
        dataset = build(data, cell, dictionary, warn=lambda message: click.echo(f"  {message}", err=True))
        if dictionary is not None and dataset.dictionary_hits < 0.5:
            click.echo(
                f"  warning: the dictionary has reads for only {dataset.dictionary_hits:.1%} of the barcodes. "
                "Is it the dictionary of this library?",
                err=True,
            )
        dna_fit, rna_fit = fit(
            dataset, Path(fit_cache) if fit_cache else None, f"{library}_{cell}", library,
            sample=sample, refit=refit, log=lambda message: click.echo(f"  {message}"),
        )  # fmt: skip
        result = analyse(dataset, dna_fit, rna_fit, seed=seed, log=lambda message: click.echo(f"  {message}"))
        shrunk = None
        if prior:
            from .posterior import shrink

            shrunk = shrink(dataset, result, log=lambda message: click.echo(f"  {message}"))
        summaries[cell] = write(out, library, cell, stamp, dataset, result, data.counts.oligos,
                                correction, cutoff, activity_fold, shrunk)  # fmt: skip

    summary = {
        "library": library,
        "date": stamp,
        "method": "barcode model",
        "preset": preset,
        "options": {
            "dictionary": str(dictionary) if dictionary else None,
            "prior": bool(prior),
            "correction": correction,
            "cutoff": cutoff,
            "activity_fold": activity_fold,
            "seed": seed,
            "sample": sample,
        },
        "cells": summaries,
        "seconds": round(time.time() - started, 1),
    }
    path = out / f"{library}.barcode_model.json"
    with rcompat.complete_file(path) as partial:
        Path(partial).write_text(dumps_json(_plain(summary)))
    click.echo(f"wrote {path} ({summary['seconds']:.0f} s)")


def _plain(value):
    """Arrays to lists, so that `dumps_json` sees only what it sanitizes.

    It writes `null` for a value that is not finite, where `json.dumps` would write the token `NaN`, which is
    not JSON and which every reader of these files would choke on. `v` is NaN on a library too small to measure
    it, so this is reachable."""
    if isinstance(value, np.ndarray):
        return value.tolist()
    if isinstance(value, dict):
        return {name: _plain(item) for name, item in value.items()}
    if isinstance(value, (list, tuple)):
        return [_plain(item) for item in value]
    return value
