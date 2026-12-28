# Design

For people who change the code. It says what the parts are, which agreements hold between them, and why some things are
the way they are.

## Goals

1. Replace Cromwell/WDL, Perl and R by Nextflow and Python, with Rust where speed matters.
2. By default, do the right thing: the errors listed in [AUDIT.md](AUDIT.md) are corrected.
3. On request, do the old thing: presets are the methods of earlier releases, and with `--reproduce_errors` they give the released
   ENCODE results exactly, see [COMPATIBILITY.md](COMPATIBILITY.md).
4. Make every behaviour testable, see [TESTING.md](TESTING.md).

## Parts

    main.nf, workflows/, subworkflows/, modules/, conf/    Nextflow: inputs, order of steps, resources. No analysis.
    python/mprasuite/
        cli.py                one entry point, commands are imported when used
        presets.py            the only place where the behaviour of a release is defined
        match/ count/ model/  one package per step
        methods/              counts for mpralm and MPRAnalyze, and their results next to those of the model
        deseq.py rcompat.py   statistics engine for Python; R's sorting and number formatting
        report.py compare.py simulate.py
    bin/                      R scripts that run mpralm and MPRAnalyze
    rust/
        mpra-core/            matching and counting
        mpra-stats/           negative binomial models that follow DESeq2, see NUMERICS.md
        mpra-py/              Python bindings, module mprasuite._native, one file per area
        vendor/minimap2-2.17  unmodified C sources (MIT licence)
    tests/                    unit, golden, workflow and ENCODE tests; legacy/frozen holds the scripts behind the releases
    legacy/                   the previous pipeline, unchanged

## How a step is built

Nextflow calls commands, never functions. A command reads files, writes files, and does nothing else, so each can be run and
tested alone. Every command

* takes `--preset NAME` where behaviour differs between releases; explicit options override the preset;
* writes a JSON summary with its options, inputs, version and warnings. `mprasuite report` and the quality figures read
  these summaries, not the large files;
* ends with an error that names the file, row or option at fault. Doubtful input is refused, unusual results are warnings;
* gives results that do not depend on the number of threads;
* writes a file under its final name only when it is complete.

Python handles options, tables and figures. Rust gets one JSON request, or arrays, does everything per read or per oligo in
parallel, and returns a JSON summary, or arrays.

### Files between steps

| from | file | content |
| --- | --- | --- |
| `match` | `<id>.merged.match.enh.mapped.barcode.ct.parsed[.gz]` | the dictionary: barcode, oligos, reads of each, all reads, flag (0 good, 1 several oligos, 2 no good match), flags of each, error, CIGAR, tag, position |
| `count-barcodes` | `<replicate>.barcodes.tsv.gz` | barcode and reads, sorted; needs no dictionary, so a new dictionary only costs a new `count-compile` |
| `count-compile` | `<id>.count[.gz]` | barcode, oligo, its error, CIGAR, tag and position, reads per replicate |
| | `<id>.oligo_counts.tsv.gz` | the same summed over barcodes |
| `model` | `<id>_<cell>_<date>.out` | activity |
| | `<id>_<cell>_emVAR_glm_paired_<date>.out` | variant effects; `emVAR_glm` if the alleles are not paired |

Names and columns are those of the previous pipeline. New columns come after the old ones.

## Presets

A preset is a set of option values in `presets.py`. Code must ask for an option (`legacy_method`), never for the name of a
preset. To support another old release, add a preset; if it needs a behaviour that no option describes, add an option and a
test that shows the difference.

Two collective options keep apart what the old programs were meant to do and what went wrong in them. `legacy_method` stands for their rules
and statistics. `reproduce_errors` adds their errors, and no preset sets it. In the code, a comment that starts with `error:` marks each
one. A new finding about an old release belongs to `reproduce_errors` only if the old program did something that its own authors cannot
have wanted. Anything a user might choose independently has an option of its own.

## What "reproduces" means

Files of the previous pipeline contain accidental order: Perl printed hashes in random order, and FLASH2 wrote reads in the
order in which threads finished. Two files are therefore compared by content:

| file | the same when |
| --- | --- |
| dictionary | same barcodes, and for each the same oligos, counts, flags, error, CIGAR, tag and position, in any order of the oligos |
| counts | same barcodes, oligos and counts |
| activity, variant effect | same rows in the same order, same text, numbers within a relative 1e-9, same significance calls |

`mprasuite compare` implements this and every test tier uses it. A comparison of nothing is an error, not a success.

## Decisions

**minimap2 is linked, not called.** The old results depend on its tie-breaking, down to a hash of the read name. The small C
layer in `rust/mpra-core/csrc` maps one read and also reports whether the name mattered. If it did not, the result holds for every
read with the same sequence, and is computed once.

**By default, reads are not assigned by minimap2.** It is good at finding gaps but knows nothing about a library in which
thousands of oligos differ by one base. It places reads on one representative per family; `rust/mpra-core/src/nearest.rs`
then finds the closest member, or that there are several.

**The whole linker is aligned.** Every read has 38 known bases between barcode and oligo. The old scripts look for the first six and the last four of them, which loses reads with an error there, and
cannot tell a damaged linker from none. `rust/mpra-core/src/extract.rs` aligns the whole linker, unless both of its ends are perfect and where they should be. If it is not found, the old rule is tried, so that no read is lost that the old rule would keep. In the alignment, matching bases have to count for something:
by the number of errors alone, GCAGGTG instead of GCAGTG could be a base too many, or one that is missing before an oligo that starts with TG. Where the oligo of a barcode is known from
other reads, the start of the oligo is right in 97.8% (OL26), 98.6% (OL31) and 99.6% (OL50) of the reads with an imperfect linker, by the ends alone in 96.4%, 97.5% and 99.1%.

**A second oligo.** The old scripts drop a barcode if another oligo has more than a tenth of the reads of its main one. Only in saturation mutagenesis, a mutant of the same parent may have a half, unless both match
perfectly. `v2` uses this rule in all libraries, with 30% instead of a half (`Resolver` in `rust/mpra-core/src/dictionary.rs`). It sees from the sequences which oligos are similar, so that no table of parents is needed, and alleles
are treated like mutants. A read of a similar oligo is mostly a misread one, that of an unrelated oligo a real molecule: with two reads against one, the RNA is on the side of the main oligo in 97% and 68% of
the barcodes (OL50). That two perfect matches are taken for two molecules is a choice for clean data. By the RNA, the main oligo is the right one in most of these barcodes, too. A sliding scale by similarity would be no better: the two
oligos of a barcode differ in at most 10 bases or in more than 60, with fewer than 0.3% of the cases in between.

**No intermediate read files.** The old matching step wrote seven copies of all reads. Now a thread takes a batch of read pairs
from FASTQ to dictionary entries in memory. What is worth keeping is in the summary.

**The statistics are our own code.** DESeq2 would bring R and Bioconductor into every installation. The part MPRAmodel uses is
small, and owning it makes results identical on every computer, which they were not. [NUMERICS.md](NUMERICS.md) explains what
had to be followed exactly.

**What `v2` does with that engine is not DESeq2's advice.** DESeq2 expects one library per sample and one dispersion per gene. Here
plasmid and RNA are fitted separately, because their noise differs. The model of earlier versions is in
`python/mprasuite/model/legacy_glm.py`, apart from the rest.

**One test for every oligo and variant, and the barcodes next to it.** Replicates share their barcodes, so a test from replicates is too sure of
itself. Taking the larger of two errors would mend that, but then a p-value would mean one thing in one row and something else in the next.
Instead, what depends on single barcodes has columns of its own (`_holdout`), and the summary, the report and the figures of the model say how many calls the
barcodes support: those with the same false discovery rate by the hold-out. It is not a test to use alone, because it does not notice differences between
replicates. Its rate is computed over all variants, not only over those with an active allele: which allele counts as active depends on the same reads, and among variants with a single
active allele small p-values are too frequent. `python/mprasuite/model/errors.py` computes the hold-out, from counts by barcode; this is why the workflow gives the model those.
[COMPATIBILITY.md](COMPATIBILITY.md#variant-effects) has the evidence.

**mpralm and MPRAnalyze stay outside.** They run as the published R packages, each in a container or environment of its own, and only on
request, so that MPRASuite itself needs no R. `mprasuite export` gives them the oligos, variants, replicates and size factors that the model used,
with the same code: what differs in the results is then the method. The scripts in `bin/` set the packages up as their authors
advise. Where these data need something else, the script says why. [METHODS.md](METHODS.md) has the reasons in full, and the results.

**MPRAsnakeflow is only part of the tests.** It is a pipeline of its own. `tests/comparison/` gives it the same reads and compares.

**The date in file names** is kept because downstream scripts of the lab expect it. Set it with `--date` where runs must be
comparable.
