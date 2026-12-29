"""`mprasuite count-barcodes` and `mprasuite count-compile`."""

from __future__ import annotations

import functools
import json
from collections import Counter
from pathlib import Path

import click

from .. import __version__, _native, presets, rcompat
from .samples import Sample, read_samples
from .stats import log_text, stats_text

INPUT_FILE = click.Path(exists=True, dir_okay=False, path_type=Path)
DIRECTORY = click.Path(file_okay=False, path_type=Path)


def shared_options(command):
    """Add --preset, passed on under its canonical name, and --threads; report bad input as one line."""

    @click.option("--preset", default="v2", show_default=True, help="Named behaviour or ENCODE accession.")
    @click.option("--threads", type=click.IntRange(min=0), default=0, help="0 (default): all available CPUs.")
    @functools.wraps(command)
    def run(preset, **arguments):
        try:
            command(preset=presets.resolve(preset), **arguments)
        except (ValueError, RuntimeError, OSError) as error:
            raise click.ClickException(str(error)) from error

    return run


def preset_options(preset: str, overrides: dict) -> dict:
    """The options a command has, as set by the preset or given explicitly."""
    options = presets.options(preset, "count", **overrides)
    return {name: options[name] for name in overrides}


def write_json(path: Path, content: dict) -> None:
    with rcompat.complete_file(path) as partial:
        partial.write_text(json.dumps(content, indent=2, allow_nan=False) + "\n")


@click.command("count-barcodes")
@click.option("--fastq", required=True, help="FASTQ files of the replicate, comma-separated; plain or gzip.")
@click.option("--sample", required=True, help="Replicate name, as in the sample sheet.")
@click.option("--outdir", required=True, type=DIRECTORY)
@click.option(
    "--barcode-orientation",
    type=click.IntRange(1, 2),
    help="2: reads start with the barcode as written in the dictionary; 1: with its reverse complement. "
    "In match, the option of this name says which read of a pair has the barcode, so the values can differ.",
)
@click.option("--barcode-length", type=click.IntRange(min=1), help="Bases, as in the dictionary.")
@click.option("--barcode-offset", type=click.IntRange(min=0), help="Bases sequenced before the barcode.")
@shared_options
def count_barcodes(fastq, sample, outdir, preset, threads, **overrides):
    """Count the barcodes of one replicate. No dictionary is needed.

    Options without a default are set by the preset.
    """
    options = preset_options(preset, overrides)
    fastqs = fastq.split(",")
    if repeated := [name for name, n in Counter(fastqs).items() if n > 1]:
        raise ValueError(f"--fastq lists {', '.join(repeated)} more than once")
    outdir.mkdir(parents=True, exist_ok=True)
    request = {
        "fastqs": fastqs,
        "output": str(outdir / f"{sample}.barcodes.tsv.gz"),
        "orientation": options["barcode_orientation"],
        "offset": options["barcode_offset"],
        "length": options["barcode_length"],
        "threads": threads,
    }
    summary = json.loads(_native.count_barcodes(json.dumps(request)))
    about = {"version": __version__, "preset": preset, "options": options, "sample": sample, "fastqs": fastqs}
    write_json(outdir / f"{sample}.barcodes.json", about | summary)


@click.command("count-compile")
@click.option("--dictionary", required=True, type=INPUT_FILE, help="Barcode-oligo dictionary (.ct.parsed).")
@click.option(
    "--samples", "sheet", required=True, type=INPUT_FILE, help="Sample sheet, or an old acc_id file."
)
@click.option("--barcodes-dir", required=True, type=DIRECTORY, help="Output directory of count-barcodes.")
@click.option("--id", "project", required=True, help="Prefix of the output files.")
@click.option("--outdir", required=True, type=DIRECTORY)
@click.option("--write-tags", is_flag=True, help="Also write the old .tag files, one per replicate.")
@click.option(
    "--max-error", type=click.FloatRange(0, 1), help="Highest oligo error rate of a counted barcode."
)
@click.option(
    "--legacy-stats/--no-legacy-stats",
    default=None,
    help="File layouts of the old pipeline: .stats without a header; .counts with the columns in the order "
    "of the sample sheet and with rows for barcodes that only other cell types have.",
)
@click.option(
    "--reproduce-errors",
    is_flag=True,
    help="With the preset of an earlier release: also its wrong numbers in .stats.",
)
@click.option("--gzip/--no-gzip", default=None, help="Compress the barcode-level tables.")
@shared_options
def count_compile(dictionary, sheet, barcodes_dir, project, outdir, write_tags, preset, threads, **overrides):
    """Join the barcode counts of all replicates with the dictionary and write the count tables.

    Options without a default are set by the preset.
    """
    options = preset_options(preset, overrides)
    legacy = options["legacy_stats"]
    gz = ".gz" if options["gzip"] else ""
    samples = read_samples(sheet)
    barcodes = [barcodes_dir / f"{sample.replicate}.barcodes.tsv.gz" for sample in samples]
    if missing := [str(path) for path in barcodes if not path.is_file()]:
        raise ValueError(f"no barcode counts for replicates of {sheet}: {', '.join(missing)} not found")

    outdir.mkdir(parents=True, exist_ok=True)
    celltypes = list(dict.fromkeys(sample.celltype for sample in samples))
    request = {
        "dictionary": str(dictionary),
        "max_error": options["max_error"],
        "replicates": [{"name": s.replicate, "barcodes": str(path)} for s, path in zip(samples, barcodes)],
        "cells": [
            {"name": cell, "replicates": [i for i, sample in enumerate(samples) if sample.celltype == cell]}
            for cell in celltypes
        ],
        "plasmid": celltypes.index("DNA") if "DNA" in celltypes else None,
        "count_table": str(outdir / f"{project}.count{gz}"),
        "cell_tables": [
            {
                "path": str(outdir / f"{project}_{cell}.counts{gz}"),
                "columns": cell_table_columns(samples, cell, legacy),
            }
            for cell in celltypes
            if cell != "DNA"
        ],
        "keep_empty_rows": legacy,
        "oligo_counts": str(outdir / f"{project}.oligo_counts.tsv.gz"),
        "oligo_barcodes": str(outdir / f"{project}.oligo_barcodes.tsv.gz"),
        "tags": [str(outdir / f"{sample.replicate}.tag{gz}") for sample in samples] if write_tags else [],
        "threads": threads,
    }
    summary = json.loads(_native.compile_counts(json.dumps(request)))
    replicates = summary.pop("replicates")
    stats, warnings = stats_text(replicates, project, legacy, options["reproduce_errors"])
    warnings += check_dictionary(summary, replicates, options["max_error"])

    conditions = "".join(f"{sample.replicate}\t{sample.celltype}\n" for sample in samples)
    (outdir / f"{project}_condition.txt").write_text(conditions)
    (outdir / f"{project}.log").write_text(log_text(replicates))
    (outdir / f"{project}.stats").write_text(stats)
    about = {"version": __version__, "preset": preset, "options": options, "id": project}
    about["dictionary"] = str(dictionary)
    per_sample = [
        {"replicate": sample.replicate, "celltype": sample.celltype, "material": sample.material}
        | {"flags": counted["flags"], "counted": counted["counted"]}
        for sample, counted in zip(samples, replicates)
    ]
    write_json(
        outdir / f"{project}.count.json", about | summary | {"samples": per_sample, "warnings": warnings}
    )
    for warning in warnings:
        click.echo(f"Warning: {warning}", err=True)


def cell_table_columns(samples: list[Sample], celltype: str, legacy: bool) -> list[int]:
    """Plasmid replicates, then those of the cell type. The old pipeline kept the sample sheet order."""
    columns = [i for i, sample in enumerate(samples) if sample.celltype in ("DNA", celltype)]
    return columns if legacy else sorted(columns, key=lambda i: samples[i].celltype != "DNA")


def check_dictionary(summary: dict, replicates: list[dict], max_error: float) -> list[str]:
    """Warnings about the dictionary; an error if it does not belong to these reads at all."""
    counted = {}
    for replicate in replicates:
        reads = sum(tally["reads"] for tally in replicate["flags"].values())
        counted[replicate["name"]] = replicate["counted"]["reads"] / reads if reads else 0.0
    # 85 to 90% in the ENCODE libraries. When their reads are taken in the wrong orientation, 0.002% are
    # still counted, because a few barcodes match by chance.
    if max(counted.values()) < 0.001:
        raise ValueError(
            "under 0.1% of the reads of every replicate have a barcode that the dictionary assigns to an oligo; "
            "check the --barcode-orientation (it need not be that of match), --barcode-length and "
            "--barcode-offset given to count-barcodes, and that the dictionary is of this library"
        )
    warnings = []
    if low := [f"{name} {share:.1%}" for name, share in counted.items() if share < 0.5]:
        warnings.append(f"less than half of the reads are counted: {', '.join(low)}")
    if n := summary["duplicate_rows"]:
        warnings.append(
            f"{n} dictionary rows are for barcodes listed again further down; the last row is used"
        )
    if n := summary["good_above_max_error"]:
        warnings.append(
            f"{n} barcodes flagged as good have an error rate over {max_error} and are not counted"
        )
    return warnings
