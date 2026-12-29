"""`mprasuite report`: one self-contained HTML page per library from the summaries of the steps."""

from __future__ import annotations

import base64
import json
from pathlib import Path

import click
from jinja2 import Environment, PackageLoader

from . import __version__, rcompat
from .checks import five_checks

STEPS = ("match", "match_qc", "count", "count_qc", "model", "methods")
FIGURES = ("match_qc", "count_qc", "methods")


@click.command()
@click.option("--inputs", required=True, type=click.Path(exists=True, file_okay=False, path_type=Path),
              help="Directory with the .json summaries, and the QC/model figures as .png, of one or more steps")
@click.option("--id", "library", required=True)
@click.option("--outdir", required=True, type=click.Path(file_okay=False, path_type=Path))
def report(inputs, library, outdir):
    """Write {id}.report.html."""
    data = {}
    for step in STEPS:
        path = inputs / f"{library}.{step}.json"
        if path.is_file():
            try:
                data[step] = json.loads(path.read_text())
            except ValueError as e:
                raise click.ClickException(f"{path} is not valid JSON: {e}") from None
    if not data:
        raise click.ClickException(f"no summary of {library} in {inputs}; expected for example {library}.match.json")
    images = {step: inputs / f"{library}.{step}.png" for step in FIGURES}
    figures = {k: base64.b64encode(p.read_bytes()).decode() for k, p in images.items() if p.is_file()}
    model_plots = _collect_model_plots(inputs, library, data.get("model"))
    outdir.mkdir(parents=True, exist_ok=True)
    with rcompat.complete_file(outdir / f"{library}.report.html") as partial:
        partial.write_text(render(library, data, figures, model_plots=model_plots))


def _collect_model_plots(inputs: Path, library: str, model: dict | None) -> dict:
    """Base64-encoded PNG figures written by `mprasuite model`, if present in `inputs`."""
    if not model:
        return {}
    date = model.get("date", "")
    prefix = f"{library}_{date}" if date else library
    found: dict = {}
    for kind in ("normalization", "replicates"):
        path = inputs / f"{prefix}_{kind}.png"
        if path.is_file():
            found[kind] = base64.b64encode(path.read_bytes()).decode()
    cells = {}
    for cell in model.get("cell_types", {}):
        cell_imgs = {}
        for kind in ("activity", "skew"):
            path = inputs / f"{prefix}_{kind}_{cell}.png"
            if path.is_file():
                cell_imgs[kind] = base64.b64encode(path.read_bytes()).decode()
        if cell_imgs:
            cells[cell] = cell_imgs
    if cells:
        found["cells"] = cells
    return found


def render(library: str, data: dict, figures: dict, model_plots: dict | None = None) -> str:
    env = Environment(loader=PackageLoader("mprasuite"), autoescape=True, trim_blocks=True, lstrip_blocks=True)
    env.filters |= {
        "n": lambda v: "–" if v is None else f"{v:,.0f}",
        "pct": lambda v: "–" if v is None else f"{v:.1%}",
        "pct0": lambda v: f"{100 * v:.3g}%",
        "pct2": lambda v: f"{v:.2%}",
    }
    warnings = [(step, w) for step in ("match", "count", "model", "methods") for w in data.get(step, {}).get("warnings", [])]
    checks = five_checks(*(data.get(step) for step in ("match", "match_qc", "count")))
    return env.get_template("report.html.j2").render(
        library=library, version=__version__, warnings=warnings, figures=figures, model_plots=model_plots or {},
        replicates=_replicates(data), unstable=_unstable(data.get("model", {})), second_oligos=_second_oligos(data),
        checks=checks, losses=_losses(data), **{step: data.get(step) for step in STEPS},
    )


# Why read pairs of the dictionary are lost, in the order of the steps -> the counts of match
_LOSSES = {
    "Read 1 and read 2 do not merge": ("junk", "not_merged"),
    "No linker found": ("no_linker",),
    "N in the barcode, or barcode or oligo of the wrong length": ("too_short", "short_barcode", "barcode_with_n", "oligo_length"),
    "Barcode outside of barcode_prefix": ("outside_prefix",),
    "No alignment to any oligo": ("unmapped",),
    "Too many errors": ("above_error",),
    "Fits several oligos equally well": ("ambiguous",),
    "Matches one oligo": ("within_error",),
}


def _losses(data: dict) -> list[tuple]:
    match = data.get("match", {})
    reads = match.get("reads", {})
    if "within_error" not in reads:
        return []
    rows = [(label, sum(reads.get(count, 0) for count in counts)) for label, counts in _LOSSES.items()]
    # the old aligner takes one of several equally good oligos and does not say so
    optional = {"Barcode outside of barcode_prefix"} | ({"Fits several oligos equally well"} if match["options"].get("aligner") == "minimap2-2.17" else set())
    return [(label, n) for label, n in rows if n or label not in optional]


# Reads of the second oligo in percent of those of the main one, up to and including. 101 stands for equal reads
_SHARES = {"up to 10%": 10, "10% to 20%": 20, "20% to 30%": 30, "30% to 50%": 50, "50% to 99%": 100, "as many": 101}


def _second_oligos(data: dict) -> list[tuple]:
    """Barcodes with a second oligo by the reads of that one: label, and the numbers if it is similar to the main one, if besides both match
    perfectly, and if it is different."""
    found = data.get("match", {}).get("dictionary", {}).get("second_oligo") or {}
    rows, below = [], 0
    for label, top in _SHARES.items():
        numbers = [sum(n for share, n in found.get(kind, {}).items() if below < int(share) <= top)
                   for kind in ("similar", "similar_both_perfect", "different")]  # fmt: skip
        rows.append((label, numbers))
        below = top
    return rows if any(any(numbers) for _, numbers in rows) else []


def _replicates(data: dict) -> list[dict]:
    """Reads of each sample: the share that is counted, and why the others are not: several oligos, a poor match, no such barcode."""
    rows = []
    for s in data.get("count", {}).get("samples", []):
        reads = sum(f["reads"] for f in s["flags"].values())
        by_flag = {flag: s["flags"].get(flag, {"reads": 0})["reads"] for flag in ("1", "-")}
        poor = reads - s["counted"]["reads"] - sum(by_flag.values())
        parts = (s["counted"]["reads"], by_flag["1"], poor, by_flag["-"])
        rows.append(s | {"reads": reads, "fractions": [n / reads if reads else None for n in parts]})
    return rows


def _unstable(model: dict) -> int:
    return len({oligo for oligos in model.get("unstable_oligos", {}).values() for oligo in oligos})
