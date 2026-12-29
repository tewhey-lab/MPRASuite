"""`mprasuite match`: paired reads and oligo sequences -> barcode-oligo dictionary."""

from __future__ import annotations

import json
from pathlib import Path

import click

from .. import __version__, presets, rcompat

STEM = "{id}.merged.match.enh.mapped.barcode.ct"

# preset options that can be set on the command line: name -> (type, help)
_OPTIONS = {
    "barcode_orientation": (click.IntRange(1, 2), "2: barcode starts the merged read; 1: it ends its reverse complement"),
    "barcode_length": (click.IntRange(1, 42), "Barcode length"),
    "barcode_offset": (click.IntRange(0), "Bases before the barcode"),
    "linker": (str, "All bases between barcode and oligo. If only its ends are known, give the next options instead"),
    "end_linker": (str, "All bases after the oligo"),
    "barcode_link": (str, "Linker sequence next to the barcode"),
    "oligo_link": (str, "Linker sequence next to the oligo"),
    "end_oligo_link": (str, "Sequence following the oligo"),
    "barcode_link_size": (click.IntRange(1), "Bases between barcode and oligo"),
    "end_link_size": (click.IntRange(0), "Bases after the oligo"),
    "min_sequence": (click.IntRange(1), "Shortest merged read to use"),
    "min_oligo": (click.IntRange(1), "Shortest oligo to accept"),
    "max_oligo": (click.IntRange(1), "Longest oligo to accept"),
    "read_length": (click.FloatRange(1), "FLASH2 -r"),
    "fragment_length": (click.FloatRange(1), "FLASH2 -f"),
    "fragment_sd": (click.FloatRange(0), "FLASH2 -s"),
    "min_overlap": (click.IntRange(1), "FLASH2 -m"),
    "max_error": (click.FloatRange(0, 1), "Largest alignment error of an accepted read"),
    "max_second_share": (click.FloatRange(0, 1), "A barcode is kept if no second oligo has more than this share of the reads of the main one"),
    "max_similar_share": (click.FloatRange(0, 1), "The same for one that is similar to the main one, such as the other allele, if not both match perfectly"),
    "similar_within": (click.FloatRange(0, 1), "Oligos are similar if at most this fraction of their bases differs"),
    "missing_linker": (click.Choice(["reject", "cut-by-position", "reuse-previous"]),
                       "Reads without a linker: leave them out, or cut them where it should be. reuse-previous is an old error"),
    "aligner": (click.Choice(["exact-first", "minimap2-2.17"]), "How oligo sequences are placed"),
    "tag": (click.Choice(["cs", "md"]), "Alignment tag in column 9"),
    "legacy_method": (bool, "The rules of the old scripts for linkers, and for which oligos are similar"),
    "na_parents_are_one_family": (bool, "With attributes: treat all oligos without a parent as related"),
    "gzip": (bool, "Compress the dictionary"),
}


def _paths(_ctx, _param, value):
    if not value:
        return []
    paths = [Path(p) for p in value.split(",")]
    for p in paths:
        if not p.is_file():
            raise click.BadParameter(f"{p} does not exist")
    return paths


# why a merged read is rejected -> the options that decide it
_REASONS = {
    "too_short": "min_sequence, the shortest merged read to use",
    "no_linker": "barcode_orientation, barcode_length, barcode_offset and linker (or barcode_link, if only its ends are known)",
    "short_barcode": "barcode_length and barcode_offset",
    "barcode_with_n": "the quality of the reads",
    "oligo_length": "min_oligo, max_oligo and the sizes of the linkers",
}


# accepted in single reads, but strange in most of them: something that looks like a barcode and an oligo is cut out in any case
_ODDITIES = {
    "cut_by_position": ("have no barcode linker and were kept all the same (missing_linker)", _REASONS["no_linker"]),
    "misplaced_linker": ("have the linker more than two bases from its place", "barcode_length and barcode_offset"),
    "only_linker_start": ("show only the start of the linker", "linker, which must be that of this library"),
    "no_end_linker": ("do not end with the end linker", "end_linker (or end_oligo_link and end_link_size)"),
}


def _is_hopeless(reads: dict) -> bool:
    """Hardly any read pair gives a barcode and an oligo: the options cannot be those of this library."""
    return reads["extracted"] + reads["outside_prefix"] < 0.05 * reads["pairs"]


def _warnings(summary: dict, reads1: list[str]) -> list[str]:
    """Signs that the input or the options are wrong. A good library passes all of them easily."""
    reads = summary["reads"]
    checks = [
        ("pairs", "merged", "read pairs overlap",
         "check that read 1 and read 2 belong together and that the reads are long enough"),
        ("merged", "extracted", "merged reads have a barcode, linkers and an oligo of the right length",
         f"check {_REASONS[max(_REASONS, key=reads.get)]}"),
        ("extracted", "within_error", "extracted oligos match the reference",
         "check that the reference belongs to this library"),
    ]
    out = []
    for whole, part, what, advice in checks:
        n = reads[whole] - (reads["outside_prefix"] if part == "extracted" else 0)
        if n and reads[part] < 0.5 * n:
            out.append(f"only {reads[part] / n:.1%} of {what}; {advice}")
    for count, (what, advice) in _ODDITIES.items():
        if (n := reads[count]) > 0.5 * reads["merged"]:
            out.append(f"{n / reads['merged']:.1%} of merged reads {what}; check {advice}")
    shares = [lane["within_error"] / lane["pairs"] if lane["pairs"] else 0 for lane in summary["lanes"]]
    for file, share in zip(reads1, shares):
        if share < 0.5 * max(shares):
            out.append(f"only {share:.1%} of the read pairs of {file} match an oligo, against {max(shares):.1%} in another "
                       "lane; are its read 1 and read 2 swapped, or is it from another library?")  # fmt: skip
    if n := summary["oligos_outside_limits"]:
        out.append(f"{n} oligos are shorter than min_oligo or longer than max_oligo, so their reads are rejected")
    if n := summary["duplicate_oligos"]:
        out.append(f"{n} oligos have the same sequence as another one; they share an entry named (A;B)")
    return out


@click.command(context_settings={"show_default": True})
@click.option("--reads1", required=True, callback=_paths, help="Read 1 FASTQ files, one per lane, comma-separated")
@click.option("--reads2", required=True, callback=_paths, help="Read 2 FASTQ files in the same order")
@click.option("--reference", required=True, type=click.Path(exists=True, dir_okay=False), help="Oligo FASTA")
@click.option("--attributes", type=click.Path(exists=True, dir_okay=False),
              help="Saturation mutagenesis with the rule of earlier releases for second oligos: table with ID and sat_ref_parent")
@click.option("--id", "library", required=True, help="Library name, used in file names")
@click.option("--outdir", default=".", type=click.Path(file_okay=False))
@click.option("--preset", default="v2", help="Named behaviour or ENCODE accession")
@click.option("--reproduce-errors", is_flag=True,
              help="With the preset of an earlier release: also its errors, as in the released files")
@click.option("--threads", default=0, type=click.IntRange(0), help="0: all available")
@click.option("--barcode-prefix", default="", help="Only report barcodes starting with this sequence (for testing)")
@click.option("--order-dependent", type=click.Path(dir_okay=False),
              help="With --reproduce-errors: list the barcodes that depend on read order, which threaded runs did not fix")
@click.option("--max-pairs", default=0, type=click.IntRange(0), help="Stop after about this many pairs per lane")
@click.option("--cache-entries", default=30_000_000, type=click.IntRange(0),
              help="Imperfect oligo sequences to remember; about 500 bytes each")
def match(reads1, reads2, reference, attributes, library, outdir, preset, threads, barcode_prefix,
          order_dependent, max_pairs, cache_entries, **overrides):
    """Match barcodes to oligos from paired reads."""
    from .. import _native

    files = [p.resolve() for p in (*reads1, *reads2)]
    if repeated := next((p for p in files if files.count(p) > 1), None):
        raise click.UsageError(f"{repeated} is given more than once")
    try:
        options = presets.options(preset, "match", **overrides)
    except ValueError as e:
        raise click.UsageError(str(e)) from None
    if options["legacy_method"] and not attributes and overrides["max_similar_share"] is not None:
        raise click.UsageError("--max-similar-share: in the old method, only a table of parents says which oligos are similar; add --attributes "
                               "or leave out this option")  # fmt: skip
    if order_dependent and options["missing_linker"] != "reuse-previous":
        raise click.UsageError("--order-dependent is for the errors of an earlier release (missing_linker=reuse-previous): "
                               "add its --preset and --reproduce-errors. Otherwise no barcode depends on the order of the reads")  # fmt: skip
    outdir = Path(outdir)
    outdir.mkdir(parents=True, exist_ok=True)
    stem = str(outdir / STEM.format(id=library))
    gzip = options.pop("gzip")
    outputs = {
        "dictionary": stem + (".parsed.gz" if gzip else ".parsed"),
        "plothist": stem + ".plothist",
        "hist": stem + ".hist",
        "oligos": str(outdir / f"{library}.match_oligos.tsv.gz"),
    }
    request = {
        "reads1": [str(p) for p in reads1], "reads2": [str(p) for p in reads2],
        "reference": reference, "attributes": attributes, "threads": threads,
        "barcode_prefix": barcode_prefix, "order_dependent": order_dependent, "max_pairs": max_pairs,
        "cache_entries": cache_entries,
        **outputs, **options,
    }
    if attributes and not options["legacy_method"]:
        click.echo(f"{library}: the attributes are not used: v2 sees from the sequences which oligos are similar", err=True)
    try:
        summary = json.loads(_native.run_match(json.dumps(request)))
    except RuntimeError as e:
        raise click.ClickException(str(e)) from None
    warnings = _warnings(summary, request["reads1"])
    if presets.resolve(preset) == "encode-2023-02" and not attributes:
        warnings.append("without attributes (--attributes, in the workflow --satmut_attributes) this is not treated as a "
                        "saturation mutagenesis library. The released dictionary of ENCSR909JVP needs them, see "
                        "docs/MIGRATION.md")  # fmt: skip
    report = {
        "library": library,
        "preset": presets.resolve(preset),
        "version": __version__,
        "options": {**options, "gzip": gzip, "attributes": attributes},
        "inputs": {k: request[k] for k in ("reads1", "reads2", "reference")},
        "warnings": warnings,
        **summary,
    }
    with rcompat.complete_file(outdir / f"{library}.match.json") as partial:
        partial.write_text(json.dumps(report, indent=2, allow_nan=False) + "\n")
    d = summary["dictionary"]
    click.echo(
        f"{library}: {summary['reads']['pairs']:,} pairs, {d['barcodes']:,} barcodes, "
        f"{d['barcodes_assigned']:,} assigned to {d['oligos_covered']:,} of {summary['reference_oligos']:,} oligos "
        f"({summary['seconds']:.0f} s)",
        err=True,
    )
    if summary["reads"]["pairs"] == 0:
        raise click.ClickException(f"{library}: no read pairs found in input FASTQ files")
    if _is_hopeless(summary["reads"]):
        raise click.ClickException(f"{library}: {'; '.join(warnings)}")
    for w in warnings:
        click.echo(f"{library}: warning: {w}", err=True)


for _name, (_type, _help) in reversed(_OPTIONS.items()):
    match = click.option("--" + _name.replace("_", "-"), type=_type, default=None, show_default=False,
                         help=f"{_help} [default: from preset]")(match)
