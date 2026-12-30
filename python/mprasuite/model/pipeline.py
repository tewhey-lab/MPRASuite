"""The model stage from input files to result tables, plots and summary."""

from __future__ import annotations

import logging
import platform
import shutil
from collections.abc import Mapping, Sequence
from dataclasses import dataclass
from pathlib import Path

import numpy as np
import pandas as pd
import scipy

from .. import __version__, dumps_json, rcompat
from .activity import Normalization, fit_activity, is_active, is_holdout_supported, measured, normalize
from .errors import adjusted_score, hold_out
from .inputs import (
    ACTIVITY_COLUMNS,
    HOLDOUT_COLUMNS,
    PLASMID,
    Counts,
    Samples,
    member_ids,
    named,
    read_attributes,
    read_condition,
    read_counts,
)
from .legacy_glm import legacy_glm_table, paired_replicates
from .skew import glm_table, pair_alleles, ttest_table

log = logging.getLogger(__name__)

SKEW_FDR_LEVELS = (0.1, 0.05, 0.01)  # counted in the summary; the tables hold the FDR itself
# Median log2 fold change of the negative controls that calls for a warning. It was below 0.25 in all cell types of
# OL26, OL31 and OL50, except for OL50 with method "ss": most of its oligos are active, which moved it to -1.1.
MAX_CONTROL_MEDIAN = 0.5
# Share of the negative controls that may be called active before the run says so. With the default cutoff and a floor
# of one doubling it was 0% to 5.7% in the fourteen datasets measured (OL26, OL41, OL42, their pooled K562 library,
# OL12 and OLJR); without the floor it reached 55%.
MAX_CONTROL_SHARE = 0.10


@dataclass(frozen=True)
class Library:
    """The inputs, joined. A row of the count matrix may stand for several oligos of identical sequence."""

    samples: Samples
    counts: Counts
    attributes: pd.DataFrame  # sorted by ID
    attribute_rows: np.ndarray  # count matrix row of each line of `attributes`, -1 if never detected
    row_ids: list[list[str]]  # oligo IDs of each count matrix row

    def rows_with(self, condition) -> np.ndarray:
        """Count matrix rows that have an attributes line for which `condition` holds."""
        mask = np.zeros(len(self.row_ids), dtype=bool)
        mask[self.attribute_rows[(self.attribute_rows >= 0) & np.asarray(condition, dtype=bool)]] = True
        return mask

    def by_oligo(self, values: pd.DataFrame) -> pd.DataFrame:
        """A table by row of the count matrix as one by line of `attributes`; NA for oligos never detected."""
        rows = np.where(self.attribute_rows >= 0, self.attribute_rows, len(values))
        return values.reindex(rows).reset_index(drop=True)

    def ids_of(self, rows: np.ndarray) -> list[str]:
        return [name for row in np.flatnonzero(rows) for name in self.row_ids[row]]


def run_model(
    *,
    counts: Sequence[str | Path],
    attributes: str | Path,
    condition: str | Path,
    library: str,
    outdir: str | Path,
    neg_ctrl: str,
    pos_ctrl: str,
    options: Mapping,
    preset: str,
    date: str,
    exclude: Sequence[str] = (),
    offsets: Mapping[str, float] | None = None,
    plots: bool = True,
    threads: int = 0,
) -> dict:
    """Run the model and write results/, plots/ and {library}.model.json. Returns the summary."""
    legacy, errors, method = options["legacy_method"], options["reproduce_errors"], options["method"]
    design = "paired" if options["paired"] else options["glm_design"]
    glm_suffix, ttest_suffix = options["glm_suffix"] + ("_paired" if options["paired"] else ""), options["ttest_suffix"]
    if options["glm"] and options["ttest"] and glm_suffix == ttest_suffix:
        raise ValueError(f"the t-test and GLM tables need different file names, both have the suffix {glm_suffix!r}")
    offsets = dict(offsets or {})
    samples = read_condition(condition)
    _check_cell_types(samples.cell_types, exclude, offsets, method)
    warnings = []

    def warn(message: str) -> None:
        log.warning(message)
        warnings.append(message)

    reported = [c for c in samples.cell_types if c not in exclude]
    if not errors:  # error: excluded cell types still took part in the joint fits
        samples = samples.without(exclude)

    data = load_library(samples, counts, attributes, neg_ctrl, pos_ctrl, library, legacy, errors, barcodes=not legacy)
    for message in missing_controls(data.attributes, neg_ctrl, pos_ctrl):
        warn(message)
    detected_oligos = sum(map(len, data.row_ids))
    without_attributes = detected_oligos - int(data.attributes.loc[data.attribute_rows >= 0, "ID"].nunique())
    if without_attributes:
        warn(f"counted oligos without attributes: {without_attributes}. They inform the fits but are not reported")
    allelic = options["ttest"] or options["glm"]
    if allelic:
        with named(attributes):
            pairs = pair_alleles(data.attributes, data.attribute_rows, errors)
        log.info("%d variants have one oligo per allele; %d others are not tested for skew", len(pairs.table),
                 pairs.unpaired)  # fmt: skip
        if pairs.ambiguous:
            warn(f"{pairs.ambiguous} variants are not tested for skew, because several oligos have the same SNP, window, "
                 "strand, haplotype and allele. Give each haplotype its own name in the attributes")  # fmt: skip
        labels = sorted(set(data.attributes["allele"].dropna()) - {"ref", "alt", "NA", ""})
        if labels:
            warn(f"alleles are called 'ref' and 'alt'; oligos with allele {', '.join(map(str, labels[:5]))} are not "
                 "tested for skew")  # fmt: skip
        allelic = pairs.complete.any()
        if len(pairs.table) and not allelic:
            warn("no variant has counts for both alleles, so none is tested for skew")
    if allelic and legacy:
        warn("this preset does not say how much a skew depends on single barcodes, as the preset v2 does. In OL26, a third to a half of "
             "the variants called this way may be false. See docs/COMPATIBILITY.md, \"Problems that the presets keep\"")  # fmt: skip
    if allelic and options["glm"] and design == "paired" and legacy:  # may fail, so before anything is computed
        for cell in reported:
            paired_replicates(samples, cell, data.counts.detected_barcodes, errors)
    annotated, negative = data.rows_with(True), data.rows_with(data.attributes["ctrl_exp"] == neg_ctrl)
    if errors:
        # error: oligos were looked up by row name, which fails for those that share a row, "(a;b)"
        alone = np.array([ids == [name] for ids, name in zip(data.row_ids, data.counts.oligos)])
        annotated, negative = annotated & alone, negative & alone
    if method in ("ssn", "nc") and not negative.any():
        raise ValueError(f"method {method!r} needs negative controls, but no oligo with counts has project "
                         f"{neg_ctrl!r}")  # fmt: skip

    log.info("normalising %d oligos in %d samples (%s)", *data.counts.matrix.shape, method)
    norm = normalize(data.counts.matrix, samples, negative, annotated, method=method, legacy=legacy, errors=errors,
                     recorded=offsets, skip=tuple(exclude), threads=threads,
                     warn=lambda m: warn(f"normalisation: {m}"))  # fmt: skip
    normalized = data.counts.matrix / norm.size_factors

    out = Path(outdir)
    results = out / "results"
    results.mkdir(parents=True, exist_ok=True)
    _write_counts(results, f"{library}_{date}", data, normalized, reported)

    cells, activities, tables = {}, {}, {}
    unstable = {"normalization": data.ids_of(norm.unstable)}
    for cell in reported:
        log.info("%s: activity", cell)
        holdout = None
        if not legacy:
            holdout = hold_out(data.counts.barcodes, normalized, norm.size_factors, samples, cell)
            if holdout is None:
                warn(f"{cell}: the counts are not given by barcode, so it is not known how much the results depend on single barcodes. "
                     "The columns that end in _holdout are empty")  # fmt: skip
            elif (single := (holdout.df == 0)[measured(data.counts.matrix, samples, cell)].mean()) > 0.5:
                warn(f"{cell}: {single:.0%} of the oligos have a single effective barcode (df = 0); holdout support cannot be evaluated for them")
        activity, cell_unstable = fit_activity(
            data.counts.matrix, normalized, samples, norm.size_factors, cell, holdout=holdout,
            legacy=legacy, errors=errors, threads=threads, warn=lambda m, cell=cell: warn(f"{cell}, activity: {m}"),
        )  # fmt: skip
        table = activity_table(data, activity)
        rcompat.write_table(results / f"{library}_{cell}_{date}.out", table)
        rcompat.write_table(results / f"{library}_{cell}_{date}.bed", legacy_bed_table(table) if errors
                            else bed_table(table, data.by_oligo(scores_of(activity))))  # fmt: skip
        unstable[f"{cell}_activity"] = data.ids_of(cell_unstable)
        control_median = activity["log2FoldChange"][negative].median()
        if abs(control_median) > MAX_CONTROL_MEDIAN:
            hint = "" if method in ("ssn", "nc") else "; if most oligos of the library are active, use method 'ssn'"
            warn(f"{cell}: the negative controls are not at zero, their median log2 fold change is "
                 f"{control_median:+.2f}{hint}")  # fmt: skip
        fold = options["activity_fold"]
        active = is_active(table, options["correction"], options["cutoff"], fold)
        cells[cell] = {"oligos_tested": int(table["pvalue"].notna().sum()), "oligos_active": int(active.sum())}
        # what the activity call lets through where nothing should be active: the number to look at before trusting a cutoff.
        # On the reported table, not on `negative`, which indexes the rows of the count matrix instead of the IDs.
        if (controls := int((table["ctrl_exp"] == neg_ctrl).sum())):
            cells[cell] |= {"negative_controls": controls,
                            "negative_controls_active": int((active & (table["ctrl_exp"] == neg_ctrl)).sum())}  # fmt: skip
            share = cells[cell]["negative_controls_active"] / controls
            if share > MAX_CONTROL_SHARE:
                warn(f"{cell}: {share:.0%} of the {controls} negative controls are active. Raise --activity-fold "
                     f"(now {fold:g}) or lower --cutoff; see docs/STATISTICS.md")  # fmt: skip
        if not legacy and table["padj_holdout"].notna().any():
            supported = active & is_holdout_supported(table, options["correction"], options["cutoff"])
            cells[cell]["active_supported_by_barcodes"] = int(supported.sum())
        limits = {"correction": options["correction"], "cutoff": options["cutoff"], "fold": fold}
        skew, unstable_variants = None, set()
        if allelic:
            unstable_variants.update(pairs.table.loc[pairs.touching(cell_unstable), "ID"])
        if allelic and options["ttest"]:
            ttest = ttest_table(pairs, activity, normalized, samples, cell, **limits, legacy=legacy, errors=errors)
            rcompat.write_table(results / f"{library}_{cell}_{ttest_suffix}_{date}.out", ttest)
            cells[cell]["ttest"] = _skew_summary(ttest)
        if allelic and options["glm"]:
            log.info("%s: allelic skew (%s)", cell, design)
            dna, rna, dropped = samples.columns(PLASMID), samples.columns(cell), []
            if legacy and design == "paired":
                dna, rna, dropped = paired_replicates(samples, cell, data.counts.detected_barcodes, errors)
                if dropped:
                    warn(f"{cell}: replicates left out of the paired model: {', '.join(dropped)}")
            if legacy:
                skew, skew_unstable = legacy_glm_table(
                    pairs, activity, data.counts.matrix, norm.size_factors, dna, rna, design=design, **limits,
                    detected_oligos=detected_oligos, errors=errors, warn=lambda m, cell=cell: warn(f"{cell}, allelic skew: {m}"),
                    threads=threads,
                )  # fmt: skip
            else:
                skew, skew_unstable = glm_table(
                    pairs, activity, data.counts.matrix, norm.size_factors, samples, cell, paired=design == "paired",
                    holdout=holdout, **limits, warn=lambda m, cell=cell: warn(f"{cell}, allelic skew: {m}"), threads=threads,
                )  # fmt: skip
            rcompat.write_table(results / f"{library}_{cell}_{glm_suffix}_{date}.out", skew)
            cells[cell]["glm"] = {**_skew_summary(skew), "dropped_replicates": dropped}
            unstable_variants.update(skew.loc[skew_unstable, "ID"])
        unstable[f"{cell}_variants"] = sorted(unstable_variants)
        activities[cell], tables[cell] = activity, (table, skew)

    if plots:
        from .plots import plot_all  # matplotlib is slow to import

        plot_all(out / "plots", f"{library}_{date}", activities, tables, normalized, samples, norm, negative,
                 neg_ctrl, pos_ctrl, options["correction"], options["cutoff"], options["activity_fold"])  # fmt: skip

    summary = {
        "id": library,
        "date": date,
        "preset": preset,
        "options": {**options, "glm_design": design, "exclude": list(exclude), "neg_ctrl": neg_ctrl,
                    "pos_ctrl": pos_ctrl},
        "inputs": {"counts": ",".join(map(str, counts)), "attributes": str(attributes), "condition": str(condition)},
        "versions": {"mprasuite": __version__, "python": platform.python_version(), "numpy": np.__version__,
                     "pandas": pd.__version__, "scipy": scipy.__version__},
        "samples": _sample_summary(samples, norm, data.counts.detected_barcodes),
        "normalization_offsets": norm.offsets,
        "recorded_offsets": offsets,
        "oligos": {
            "attributes": len(data.attributes),
            "with_counts": int((data.attribute_rows >= 0).sum()),
            "counted_without_attributes": without_attributes,
        },
        "variants": {"pairs": len(pairs.table), "not_paired": pairs.unpaired} if allelic else {},
        "cell_types": cells,
        "warnings": warnings,
        # rows of the activity and variant tables for which the regression failed and a general optimiser took
        # over: less reliable, and different on other computers when made with R
        "unstable_oligos": unstable,
    }  # fmt: skip
    with rcompat.complete_file(out / f"{library}.model.json") as partial:
        partial.write_text(dumps_json(summary))
    return summary


def _check_cell_types(cell_types, exclude, offsets, method) -> None:
    for option, cells in (("--exclude", exclude), ("--normalization-offsets", offsets)):
        unknown = [c for c in cells if c not in cell_types]
        if unknown:
            raise ValueError(f"{option}: unknown cell type(s) {', '.join(unknown)} (condition file has: "
                             f"{', '.join(cell_types)})")  # fmt: skip
    if set(exclude) >= set(cell_types):
        raise ValueError("--exclude leaves no cell type to model")
    if offsets and method not in ("ss", "ssn"):
        raise ValueError(f"--normalization-offsets replaces the summit shift, which method {method!r} does not use")
    invalid = [f"{c}={v}" for c, v in offsets.items() if not (np.isfinite(v) and v > 0)]
    if invalid:
        raise ValueError(f"--normalization-offsets: factors must be positive: {', '.join(invalid)}")


# --- input -----------------------------------------------------------------------------------------


def load_library(
    samples, counts, attributes, neg_ctrl, pos_ctrl, library, legacy, errors, barcodes=False, texts=False
) -> Library:
    data = read_counts(counts, samples, barcodes, texts)
    table = read_attributes(attributes, neg_ctrl, pos_ctrl, library, legacy, errors)
    with named(", ".join(map(str, counts))):
        row_ids = expand_ids(data.oligos)
    row_of = {name: row for row, ids in enumerate(row_ids) for name in ids}
    rows = np.array([row_of.get(name, -1) for name in table["ID"]])
    return Library(samples, data, table, rows, row_ids)


def missing_controls(attributes: pd.DataFrame, neg_ctrl: str, pos_ctrl: str) -> list[str]:
    """A message for each kind of control that no oligo belongs to."""
    projects = ", ".join(sorted(set(",".join(attributes["project"].unique()).split(","))))
    return [
        f"there are no {kind} controls: no oligo has the project {name!r} (projects: {projects})"
        for kind, name in (("negative", neg_ctrl), ("positive", pos_ctrl))
        if not (attributes["ctrl_exp"] == name).any()
    ]


def expand_ids(oligos: Sequence[str]) -> list[list[str]]:
    """Oligo IDs behind each row name; an ID must not occur in two rows."""
    row_ids = [member_ids(oligo) for oligo in oligos]
    seen = {}
    for oligo, ids in zip(oligos, row_ids):
        for name in ids:
            if name in seen:
                raise ValueError(f"oligo {name!r} occurs in several rows: {seen[name]}, {oligo}")
            seen[name] = oligo
    return row_ids


# --- output ----------------------------------------------------------------------------------------


def _write_counts(results: Path, prefix: str, data: Library, normalized: np.ndarray, cells: list[str]) -> None:
    names = data.samples.names
    rcompat.write_table(results / f"{prefix}_counts.out", pd.DataFrame(data.counts.matrix, columns=names),
                        data.counts.oligos)  # fmt: skip
    # one file per cell type for compatibility; they are identical and hold all samples
    paths = [results / f"{prefix}_{cell}_normalized_counts.out" for cell in cells]
    rcompat.write_table(paths[0], pd.DataFrame(normalized, columns=names), data.counts.oligos)
    for path in paths[1:]:
        with rcompat.complete_file(path) as partial:
            shutil.copyfile(paths[0], partial)


def activity_table(data: Library, activity: pd.DataFrame) -> pd.DataFrame:
    """Attributes and activity of every oligo, sorted by ID; no activity (NA) if it was never detected."""
    columns = ACTIVITY_COLUMNS + [column for column in HOLDOUT_COLUMNS if column in activity]
    return pd.concat([data.attributes, data.by_oligo(activity[columns])], axis=1)


def scores_of(activity: pd.DataFrame) -> pd.DataFrame:
    score = activity["score"].to_numpy()
    return pd.DataFrame({"minus-log10pval": score, "minus-log10fdr": adjusted_score(activity["pvalue"].to_numpy(), score)})


def _bed_values(activity: pd.DataFrame) -> dict[str, pd.Series]:
    return {
        "log2fc": activity["log2FoldChange"],
        "input-count": activity["ctrl_mean"],
        "output-count": activity["exp_mean"],
    }


def legacy_bed_table(activity: pd.DataFrame) -> pd.DataFrame:
    """Without coordinates and with a header line, no program can read this as BED."""
    blank = pd.Series("", index=activity.index)
    return pd.DataFrame(
        {"chr": activity["chr"], "start": activity.get("start", blank), "stop": activity.get("stop", blank),
         "id": activity["ID"], "score": ".", "strand": activity["strand"].replace({"fwd": "+", "rev": "-"}),
         **_bed_values(activity), "log10pval": -rcompat.log10(activity["pvalue"]),
         "log10fdr": -rcompat.log10(activity["padj"]), "lfc-se": activity["lfcSE"], "project": activity["project"]}
    )  # fmt: skip


_MISSING_BED = {"", "-", "NA", "nan", "NaN", "None", "<NA>"}


def _bed_text(series: pd.Series, default: str = "") -> tuple[pd.Series, pd.Series]:
    missing = series.isna()
    text = series.astype(object).where(~missing, default).astype(str).str.strip()
    return text, missing


def bed_table(activity: pd.DataFrame, scores: pd.DataFrame) -> pd.DataFrame:
    """Activity in BED format, by position. Shows the oligos if their start and stop are among the attributes,
    otherwise the variants. Oligos without a position are left out."""
    if {"start", "stop"} <= set(activity.columns):
        start, stop = (pd.to_numeric(activity[c], errors="coerce") for c in ("start", "stop"))
    else:
        start = pd.to_numeric(activity["pos"], errors="coerce") - 1  # BED counts from 0
        allele, allele_missing = _bed_text(activity["ref_allele"])
        length = allele.str.len().where(~allele_missing & ~allele.isin(_MISSING_BED), 1)
        stop = start + length
    strand, strand_missing = _bed_text(activity["strand"], ".")
    strand = strand.replace({"fwd": "+", "rev": "-"})
    strand = strand.where(~strand_missing & ~strand.isin(_MISSING_BED - {"-"}), ".")
    chr_text, chr_missing = _bed_text(activity["chr"])
    valid_chr = ~chr_missing & ~chr_text.isin(_MISSING_BED)
    chromosome = chr_text.where(chr_text.str.startswith("chr"), "chr" + chr_text)
    table = pd.DataFrame(
        {"#chr": chromosome, "start": start, "stop": stop, "id": activity["ID"], "score": ".", "strand": strand,
         **_bed_values(activity), **scores, "lfc-se": activity["lfcSE"], "project": activity["project"]}
    )  # fmt: skip
    known = valid_chr & start.notna() & stop.notna() & (start >= 0) & (stop >= start)
    table = table[known].astype({"start": np.int64, "stop": np.int64})
    return table.sort_values(["#chr", "start", "stop"], kind="stable")


def _sample_summary(samples: Samples, norm: Normalization, detected_barcodes: np.ndarray | None) -> list[dict]:
    return [
        {
            "name": name,
            "cell_type": str(samples.cells[i]),
            "size_factor": float(norm.size_factors[i]),
            "median_ratio_size_factor": float(norm.baseline[i]),
            "detected_barcodes": None if detected_barcodes is None else int(detected_barcodes[i]),
        }
        for i, name in enumerate(samples.names)
    ]


def _skew_summary(table: pd.DataFrame) -> dict:
    """Numbers of variants. Those with a skew are supported by the barcodes if the hold-out p-values give them the same FDR."""
    fdr = table["Skew_logFDR_act"]
    skewed = {str(level): fdr >= -np.log10(level) for level in SKEW_FDR_LEVELS}
    out = {
        "variants": int(table["Skew_logFDR"].notna().sum()),
        "variants_with_active_allele": int(fdr.notna().sum()),
        "skewed_at_fdr": {level: int(rows.sum()) for level, rows in skewed.items()},
    }
    if (holdout := table.get("Skew_logFDR_holdout")) is not None and holdout.notna().any():
        out["supported_by_barcodes"] = {str(level): int((skewed[str(level)] & (holdout >= -np.log10(level))).sum()) for level in SKEW_FDR_LEVELS}
    return out
