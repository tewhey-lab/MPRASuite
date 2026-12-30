"""`mprasuite model`."""

from __future__ import annotations

import datetime
import logging
import re
from pathlib import Path

import click

from .. import presets


def _cells(_ctx, _param, value: str | None) -> list[str]:
    return [c for c in (value or "").split(",") if c]


def _files(_ctx, _param, value: str) -> list[Path]:
    paths = [Path(p.strip()) for p in value.split(",")]
    for path in paths:
        if not path.is_file():
            raise click.BadParameter(f"{path} does not exist")
    return paths


def _offsets(_ctx, _param, value: str | None) -> dict[str, float]:
    offsets = {}
    for item in _cells(None, None, value):
        cell, _, factor = item.rpartition("=")
        try:
            offsets[cell] = float(factor)
        except ValueError:
            cell = ""
        if not cell:
            raise click.BadParameter(f"{item!r} is not of the form CELL=FACTOR")
    return offsets


def _file_name_part(_ctx, _param, value: str | None) -> str | None:
    if value is not None and not re.fullmatch(r"[A-Za-z0-9._-]+", value):
        raise click.BadParameter(f"{value!r} may contain only letters, digits, dot, underscore and hyphen")
    return value


def _check_design(options: dict, given: dict) -> None:
    """Refuse a design option that another option would silently override."""
    if options["paired"] and given["glm_design"] not in (None, "paired"):
        raise click.UsageError(f"--glm-design {given['glm_design']} is for the unpaired model: add --unpaired")
    if given["paired"] is False and options["glm_design"] == "paired":
        raise click.UsageError("--unpaired contradicts the design 'paired': add --glm-design interaction or nested")


@click.command()
@click.option("--counts", required=True, callback=_files, metavar="FILE[,FILE...]",
              help="Barcode-level .count table or oligo-level table, or several with different cell types or replicates.")
@click.option("--attributes", required=True, type=click.Path(exists=True, dir_okay=False),
              help="Table with ID, SNP, chr, pos, ref_allele, alt_allele, allele, window, strand, project, haplotype.")
@click.option("--condition", required=True, type=click.Path(exists=True, dir_okay=False),
              help="Replicate and cell type per line, no header; plasmid replicates have cell type DNA.")
@click.option("--id", "library", required=True, help="Library name, used in all file names.")
@click.option("--outdir", required=True, type=click.Path(file_okay=False))
@click.option("--neg-ctrl", default="negCtrl", show_default=True, help="Project of the negative controls.")
@click.option("--pos-ctrl", default="expCtrl", show_default=True, help="Project of the positive controls.")
@click.option("--method", type=click.Choice(["ss", "ssn", "ro", "nc", "mn"]),
              help="Normalisation: summit shift, summit shift of negative controls, remove outliers, "
                   "negative controls, median ratio.")
@click.option("--cutoff", type=click.FloatRange(0, 1, min_open=True), help="Adjusted p-value for activity.")
@click.option("--correction", type=click.Choice(["BH", "BF"]), help="Correction for the activity cutoff.")
@click.option("--activity-fold", type=click.FloatRange(min=0),
              help="Smallest |log2 fold change| of an active allele, asked of the same allele as the cutoff. "
                   "0 turns the floor off, as in the presets of earlier releases.")
@click.option("--ttest/--no-ttest", default=None, help="Test allelic skew with a paired t-test.")
@click.option("--glm/--no-glm", default=None, help="Test allelic skew with a negative binomial GLM.")
@click.option("--paired/--unpaired", default=None,
              help="Compare the two alleles within each replicate in the GLM; adds '_paired' to its file name.")
@click.option("--glm-design", type=click.Choice(["interaction", "nested", "paired"]),
              help="Terms of the GLM if not --paired. interaction: material + allele + material:allele. nested: "
                   "material + material:allele. paired: for presets that do not pair the alleles; does so, but leaves "
                   "'_paired' out of the file name.")
@click.option("--glm-suffix", callback=_file_name_part, help="Part of the file name of the GLM tables.")
@click.option("--ttest-suffix", callback=_file_name_part, help="Part of the file name of the t-test tables.")
@click.option("--legacy-method/--no-legacy-method", default=None, help="The statistics of MPRAmodel.R.")
@click.option("--reproduce-errors", is_flag=True,
              help="With the preset of an earlier release: also its errors, as in the released files.")
@click.option("--exclude", callback=_cells, help="Cell types to leave out, comma-separated.")
@click.option("--normalization-offsets", "offsets", callback=_offsets, metavar="CELL=FACTOR,...",
              help="Size factor multipliers of an earlier run, used instead of computing the summit shift.")
@click.option("--plots/--no-plots", default=True, show_default=True)
@click.option("--date", help="Date in file names, YYYYMMDD.  [default: today]")
@click.option("--preset", default="v2", show_default=True)
@click.option("--threads", type=click.IntRange(min=0), default=0, show_default="all cores")
def model(counts, attributes, condition, library, outdir, neg_ctrl, pos_ctrl, exclude, offsets, plots, date, preset,
          threads, **given):  # fmt: skip
    """Model oligo activity and allelic skew.

    The options from --method to --legacy-method default to the values of the preset.
    """
    from .pipeline import run_model

    logging.basicConfig(level=logging.INFO, format="%(message)s")
    date = date or datetime.date.today().strftime("%Y%m%d")
    if not (len(date) == 8 and date.isdigit()):
        raise click.BadParameter(f"{date!r} is not of the form YYYYMMDD", param_hint="--date")
    try:
        options = presets.options(preset, "model", **given)
        _check_design(options, given)
        run_model(
            counts=counts, attributes=attributes, condition=condition, library=library, outdir=outdir,
            neg_ctrl=neg_ctrl, pos_ctrl=pos_ctrl, options=options, preset=presets.resolve(preset), date=date,
            exclude=exclude, offsets=offsets, plots=plots, threads=threads,
        )  # fmt: skip
    except (ValueError, OSError) as exc:
        raise click.ClickException(str(exc)) from exc
