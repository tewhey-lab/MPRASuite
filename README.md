# MPRASuite

MPRASuite analyses massively parallel reporter assays (MPRA). It takes sequencing reads to the activity of every tested
sequence and the allelic skew of every tested variant.

| step | question it answers | main result |
| --- | --- | --- |
| **match** | Which oligo does each barcode belong to? | barcode–oligo dictionary |
| **count** | How often was each barcode seen in plasmid and RNA? | barcode and oligo counts per replicate |
| **model** | Which oligos drive expression, and do the two alleles of a variant differ? | activity and variant-effect tables |

The steps run together or alone, as a Nextflow workflow or as plain commands.

![Overview of an MPRA experiment](legacy/graphics/mpra_image.jpeg)

## Quick start

    git clone https://github.com/tewhey-lab/MPRASuite && cd MPRASuite
    nextflow run main.nf -profile test,conda          # a small simulated library, a few minutes

    nextflow run main.nf -profile slurm,conda \
        --input samplesheet.csv --reference oligos.fa.gz --attributes OL111.attributes --outdir results

[docs/USAGE.md](docs/USAGE.md) explains the samplesheet, all options and the output files. The HTML report of each library,
`<library>.report.html`, is a good place to start reading results. It begins with [five checks](docs/USAGE.md#five-checks) of the run itself.

Every step is also a command, for example `mprasuite match --help`. Install it with `pip install .` (needs Python 3.11 or
later and a Rust compiler).

## Results made with earlier versions

Version 2 replaces the Cromwell/WDL, Perl and R pipeline, and corrects a number of errors. Dictionaries, counts and activities
stay close to earlier ones. About as many variants are called skewed, but **only a third to a half of these calls are supported by the barcodes**. Many of the others rest on
a chance difference between the barcodes of the two alleles, often on a single one. Supported calls repeat in an independent library, the others mostly do not
([evidence](docs/COMPATIBILITY.md#variant-effects)). New columns say how much each result depends on single barcodes.

`--preset` brings back the method of an earlier release, and accepts ENCODE accessions:

    nextflow run main.nf --preset ENCSR274WZF ...

This gives the results of ENCSR753ZRI, ENCSR274WZF, ENCSR811QES and ENCSR909JVP without the errors of the old programs: from the same counts,
fold changes and p-values are identical, except where an error had touched them. With `--reproduce_errors` in addition, the released activity
and variant effect files come out byte for byte. [docs/COMPATIBILITY.md](docs/COMPATIBILITY.md) lists the errors, says how closely each
kind of file is reproduced, and what differs between versions and why.
[docs/MIGRATION.md](docs/MIGRATION.md) translates old commands, settings and file names, and shows how to get the released tables
from the files on the ENCODE portal.

## Other methods

`--mpralm` and `--mpranalyze` also analyse the counts with these two R packages and put the results next to those of MPRASuite.
[docs/METHODS.md](docs/METHODS.md) compares all three where the answer is known, and the whole pipeline with MPRAsnakeflow, the one of the IGVF consortium.

## Documentation

| | |
| --- | --- |
| [USAGE](docs/USAGE.md) | running the workflow: inputs, options, outputs, resources |
| [MIGRATION](docs/MIGRATION.md) | coming from the Cromwell version |
| [COMPATIBILITY](docs/COMPATIBILITY.md) | presets, the errors of earlier releases, and how closely released data are reproduced |
| [METHODS](docs/METHODS.md) | results next to those of mpralm, MPRAnalyze and MPRAsnakeflow |
| [AUDIT](docs/AUDIT.md) | the errors and bottlenecks found in the old pipeline, step by step |
| [TESTING](docs/TESTING.md) | the test tiers, and how to add a test or accept a change |
| [NUMERICS](docs/NUMERICS.md) | how the statistics follow DESeq2, and to what precision |
| [DESIGN](docs/DESIGN.md) | structure of the code and the interfaces between its parts |

## Repository

    main.nf, workflows/, subworkflows/, modules/, conf/    the Nextflow workflow
    python/mprasuite/                                      commands, modelling, quality control, reports
    bin/                                                   scripts that run mpralm and MPRAnalyze
    rust/                                                  matching, counting and statistics engines
    tests/                                                 see docs/TESTING.md
    legacy/                                                the previous pipeline, unchanged, as a reference for tests

## Citation

The approach is described in Tewhey et al., *Cell* 2016
([article](https://www.cell.com/fulltext/S0092-8674%2816%2930421-4)) and Siraj et al., 2024
([PubMed](https://pubmed.ncbi.nlm.nih.gov/38766054/)).

## Licence

Apache 2.0, see [LICENSE](LICENSE). `rust/vendor/minimap2-2.17` is minimap2 by Heng Li under the MIT licence; it is used only
to reproduce earlier results and to align reads that match no oligo exactly.
