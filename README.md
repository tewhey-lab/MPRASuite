# MPRASuite

MPRASuite is a pipeline for analyzing Massively Parallel Reporter Assay (MPRA) data, from raw FASTQ reads through barcode–oligo association, tag counting, and statistical calling of regulatory activity and allelic skew.

| Step | Purpose | Key outputs |
| --- | --- | --- |
| **match** | Associate barcodes with oligo sequences from paired-end library sequencing | Barcode–oligo dictionary (`.ct.parsed.gz`), match QC report |
| **count** | Count barcode tags across plasmid DNA and RNA replicates | Per-barcode and per-oligo count tables, count QC report |
| **model** | Estimate oligo activity (RNA/DNA) and test allelic skew (emVars) | Activity tables, allelic skew tables (paired NB GLM and t-test), BED tracks, plots |

You can run the full pipeline or any individual step via Nextflow, or invoke each stage directly from the `mprasuite` CLI.

![Overview of an MPRA experiment](legacy/graphics/mpra_image.jpeg)

## Quick Start

**Requirements:** Nextflow ≥ 25.04 (Java 17+) and either Conda, Apptainer/Singularity, Docker, or a local install (Python ≥ 3.11 and Rust ≥ 1.87).

```bash
git clone https://github.com/tewhey-lab/MPRASuite.git
cd MPRASuite

# Smoke test on a small simulated library (~1 min after environment setup)
nextflow run main.nf -profile test,conda

# Full run on SLURM
nextflow run main.nf -profile slurm,conda \
    --input samplesheet.csv \
    --reference oligos.fa.gz \
    --attributes OL111.attributes \
    --outdir results
```

> **Containers:** No prebuilt container image is published yet. To run with `-profile apptainer` or `-profile docker`, build the image locally first (see [containers/README.md](containers/README.md)) and pass `-with-apptainer /path/to/mprasuite.sif`.

Start inspecting results with `<outdir>/<library>/<library>.report.html`, which summarizes all completed steps and runs [five automated QC checks](docs/USAGE.md#five-checks). Full details on samplesheet formatting, legacy `acc_id` lists, parameters, outputs, and SLURM/Sumner2 configuration are in [docs/USAGE.md](docs/USAGE.md).

### Standalone CLI

Each step can also be run directly without Nextflow (for example, `mprasuite match --help`):

```bash
pip install .
mprasuite --help
```

## What Changed in v2

Version 2 replaces the legacy Cromwell/WDL, Perl, and R pipeline (kept unchanged in `legacy/` for reference and regression testing):

* **Nextflow + Python + Rust architecture:** Eliminates intermediate FASTQ/SAM copies, cuts matching runtime from hours to minutes (e.g., ~7 min for 330M OL26 read pairs on 72 CPUs), and produces deterministic outputs independent of thread count.
* **Matching and modeling fixes:** Aligns the full barcode linker sequence, uses exact-first alignment so oligos contained inside longer sequences and saturation-mutagenesis relatives are resolved accurately, tests variants on alternative haplotypes, fits separate dispersions for DNA and RNA, and pairs alleles by replicate by default.
* **A floor on what counts as active:** with hundreds of barcodes per oligo, a p-value alone calls a 15% change significant — in the fourteen datasets measured it called 0.4% to 55% of the *negative controls* active. Version 2 therefore also requires two-fold activity in either direction (`--activity_fold`, default 1; `0` turns it off, and every preset of an earlier release uses `0`). See [docs/STATISTICS.md](docs/STATISTICS.md#activity).
* **Barcode-level support (`*_holdout`):** Replicates from the same plasmid pool share the same barcodes, so standard replicate-based tests over-call allelic skew when a single outlier barcode dominates an allele. Version 2 keeps the same replicate-based test for every oligo and variant and adds leave-one-barcode-out jackknife columns (`*_holdout`) so you can separate consistent calls from single-barcode artifacts. For selecting variants for experimental follow-up, filter on both `Skew_logFDR_act >= 1` and `Skew_logFDR_holdout >= 1` (FDR ≤ 10%). See [docs/COMPATIBILITY.md](docs/COMPATIBILITY.md#variant-effects) for benchmarks.

## Reproducing Earlier Releases

Use `--preset` to match the alignment and statistical methods of an earlier release. Preset names include `mprasuite-1.0`, `mprasuite-dev`, `encode-2022-09`, `encode-2022-12`, `encode-2023-02`, and ENCODE experiment accessions (such as `ENCSR274WZF`, `ENCSR753ZRI`, `ENCSR811QES`, and `ENCSR909JVP`):

```bash
nextflow run main.nf --preset ENCSR274WZF ...
```

By default, a preset uses the earlier release's method while fixing known software bugs. Add `--reproduce_errors` to re-enable those bugs and reproduce released ENCODE activity and variant tables byte-for-byte from the released counts. See [docs/COMPATIBILITY.md](docs/COMPATIBILITY.md) for the full error list and reproduction accuracy, and [docs/MIGRATION.md](docs/MIGRATION.md) for mapping old Cromwell/WDL configs and scripts to v2.

## Comparing Against Other Methods

Pass `--mpralm` and/or `--mpranalyze` to run the Bioconductor `mpra` (`mpralm`) and `MPRAnalyze` packages on the same count matrices and size factors alongside `mprasuite model`, producing side-by-side comparison tables and plots. See [docs/METHODS.md](docs/METHODS.md) for benchmarks comparing MPRASuite against `mpralm`, `MPRAnalyze`, and IGVF's `MPRAsnakeflow`.

## The barcode model

Every test above works from counts summed over an oligo. `--barcode_model` adds an option that writes a likelihood for **every single barcode** instead, treating a count as a small number of molecules times a random amplification — so a count of 0 becomes an informative observation rather than a missing value, and a single dominant barcode is bounded inside the likelihood rather than flagged afterwards. On fourteen datasets it cuts the error of a skew in active elements by a fifth to a quarter (0.23 → 0.17 log2, or 0.14 with `--barcode_model_prior`), and its p-values are calibrated on the dataset itself. It does **not** rank functional variants much better, so it is worth its cost when effect sizes matter, not for ranking alone.

It is off by default, needs barcode-level counts, and needs numba, which is not installed with the package:

```bash
pip install 'mprasuite[barcode-model]'
```

Expect hours of CPU for the first cell type of a library — the noise fits are the expensive part and are cached per library, after which further cell types take minutes. See [docs/STATISTICS.md](docs/STATISTICS.md#the-barcode-model) for the model, the measurements, and the assumptions that can break it.

## Documentation

| Guide | Contents |
| --- | --- |
| [docs/USAGE.md](docs/USAGE.md) | Inputs, samplesheet format, parameters, outputs, QC checks, and cluster setup |
| [docs/MIGRATION.md](docs/MIGRATION.md) | Translating legacy Cromwell/WDL configs, scripts, and outputs to v2 |
| [docs/COMPATIBILITY.md](docs/COMPATIBILITY.md) | Release presets, bug fixes, ENCODE reproduction benchmarks, and v2 changes |
| [docs/STATISTICS.md](docs/STATISTICS.md) | Every statistical test in detail: activity, allelic skew, normalisation, multiple testing, the barcode hold-out, the barcode model, and how `mpralm` and `MPRAnalyze` differ |
| [docs/METHODS.md](docs/METHODS.md) | Benchmarks against `mpralm`, `MPRAnalyze`, and `MPRAsnakeflow` |
| [docs/AUDIT.md](docs/AUDIT.md) | Step-by-step audit of bugs and bottlenecks in the v1 pipeline |
| [docs/TESTING.md](docs/TESTING.md) | Test tiers, adding regression tests, and pipeline-to-pipeline comparison |
| [docs/NUMERICS.md](docs/NUMERICS.md) | How the Rust statistics engine matches DESeq2 numerically |
| [docs/DESIGN.md](docs/DESIGN.md) | Codebase architecture and inter-step file contracts |

## Repository Layout

```text
main.nf, workflows/, subworkflows/, modules/, conf/   Nextflow DSL2 workflow and configs
python/mprasuite/                                     CLI, modeling, QC, plots, HTML reports
bin/                                                  R wrappers for mpralm and MPRAnalyze
rust/                                                 Rust crates for matching, counting, and NB GLM stats
containers/                                           Dockerfile, Apptainer definition, Conda env
tests/                                                Unit, golden, Nextflow, comparison, and ENCODE tests
legacy/                                               Archived v1 WDL/Perl/R pipeline (reference for tests)
```

## Citation

If you use MPRASuite, please cite:

* [Tewhey et al., *Cell* (2016)](https://www.cell.com/fulltext/S0092-8674%2816%2930421-4)
* [Siraj et al. (2024)](https://pubmed.ncbi.nlm.nih.gov/38766054/)

## License

Apache 2.0 — see [LICENSE](LICENSE). `rust/vendor/minimap2-2.17` contains unmodified minimap2 source code by Heng Li under the MIT license, used for legacy presets and alignment of reads without an exact oligo match.
