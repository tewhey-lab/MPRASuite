# Testing

The tests answer three questions about every change:

* Do the presets of earlier releases still give the results of those releases, exactly with `--reproduce-errors`, and without it
  everywhere except where an error had touched them?
* Do the results of `v2` change, and if so, is that intended and closer to the truth?
* How do they compare with those of other methods and of another pipeline, where the truth is known and where it is not?

    scripts/test.sh quick      # while working
    scripts/test.sh golden     # before a commit

## Tiers

| tier | what is compared | needs | time with 16 CPUs |
| --- | --- | --- | --- |
| `quick` | Rust and Python functions with worked examples, R output and simple reference implementations | a build | half a minute |
| `golden` | every command with results of the original code, with the reviewed results of `v2`, and with simulated truth | a build | 1 minute |
| `workflow` | the Nextflow workflow: which command is called with what | nextflow, nf-test | a few minutes |
| `methods` | the model with mpralm and MPRAnalyze, on data with a known answer and on a library as it is | a build, nextflow, and containers or conda for the R packages | 5 minutes |
| `snakeflow` | all steps with MPRAsnakeflow and the statistics of IGVF, on a simulated library | a build, nextflow, snakemake, conda; 12 GB for environments | 10 minutes, and half an hour more the first time |
| `legacy` | the original code with the golden data that it made earlier | containers of the original code | 3 minutes |
| `encode-lite` | `model` with the released activity and variant effect files, from the released counts | 30 GB of downloads, 16 GB of memory | 20 minutes |
| `encode-full` | all steps with the released files, from the released reads | 482 GB of downloads, 300 GB of memory | 1 to 2 hours on a cluster |

`quick`, `golden`, `workflow` and `methods` run for every pull request and for pushes to `main` and `dev`, see `.github/workflows/ci.yml`.
`snakeflow` runs there when it is started by hand. The others need data or programs that a continuous-integration service does not have.

Arguments after the tier go to the program that does the work. For example `scripts/test.sh golden -k quirk -x` runs only the
micro cases and stops at the first failure.

## How results are compared

    mprasuite compare --kind dictionary --expected old.ct.parsed --actual new.ct.parsed.gz --json report.json

All tiers use this command, and it is just as useful for two runs of your own. [DESIGN.md](DESIGN.md#what-reproduces-means)
defines when two files are the same. The exit status is 0 if they are, 1 if they differ, and 2 if they cannot be compared. The
message lists what differs, for how many rows, and the first of them.

## What to do when a test fails

| test | meaning |
| --- | --- |
| `test_*_reproduces_the_original`, `test_match_quirk` | A preset with `--reproduce-errors` no longer gives the results of its release. **The code is wrong, never the golden data.** For a micro case, `why` in its `case.json` says which behaviour it isolates. |
| `test_match_preset_leaves_out_the_error_and_nothing_else`, `test_preset_leaves_out_the_errors_and_nothing_else` | Without `--reproduce-errors`, a preset repeats an error, or changes something that no error touched. For a micro case, `corrected` in its `case.json` says what is right. |
| `test_presets_give_what_the_repaired_program_gives` | The same for the model. The expected tables come from the original program with its errors repaired, see `tests/golden/model/repaired.patch`. |
| `test_v2_results_are_the_reviewed_ones` | The results of `v2` have changed. If you did not mean to change them, the code is wrong. If you did, see [below](#changing-the-results-of-v2). |
| `test_match_v2_fixes_the_quirk`, `test_v2_is_more_accurate`, `test_v2_from_reads_to_variant_effects` | `v2` disagrees with what is known about the input. These do not depend on earlier results. |
| `test_golden_data_are_intact` | A golden file was edited or lost. Restore it with git. |
| `test_damaged_input_is_an_error` with `XPASS(strict)` | A known defect has been repaired. Remove it from `KNOWN_DEFECTS` in `tests/golden/test_robustness.py`. |
| "expected ..., found ..." of the tier `methods` or `snakeflow` | MPRASuite gives other results or hands other counts to the other methods, or one of those programs has changed. See [below](#comparison-with-other-methods). |
| `test_both_pipelines_match_and_count_alike` | The numbers accepted for the tier `snakeflow` say that MPRASuite and MPRAsnakeflow assign or count barcodes differently. There is no reason for that. |
| `test_content_is_the_same_everywhere` | The simulator gives another library for the same seed. If that is intended, put in the new checksum. Golden data have their own copy of their input and are not affected. |

## Adding a test

**A bug or surprise in matching: a micro case.** This is usually the best test. `tests/legacy/micro_cases.py` builds inputs of
a few reads, each for one property. Add yours there:

    new("linker_error", "One wrong base in TCTAGA. The old scripts treat the read as having no linker; v2 accepts it.",
        v2={b[0]: {"oligos": "oligoA", "counts": "2", "flag": "0", "error": "0.000"}},
        ).add(b[0], A).add(b[0], A, linker=substitute(LINKER, 3))

`v2` is what the default preset must report. If the case shows an error of the old scripts, `corrected` is what their presets must report
without it; every barcode that it does not mention must stay as in the original. Work both out by hand from the input: copied from a run,
they prove nothing. Then let
the original versions process it, which needs the containers:

    MPRASUITE_CONTAINERS=DIR scripts/test.sh legacy --only micro --write

The run lists all differences from the committed files. There should be none except your new case.

**Another command, option or error message.** Put a small worked example in the test file of the component in `tests/unit`. Say
what the result must be and why, rather than that it must be what it was.

**A new preset.** Add it to `MATCH_VERSION`, `COUNT_VERSION` and `MODEL_VERSION` in `tests/golden/pipeline/harness.py`, and the
version of the original code to `tests/legacy/legacy.py`. `test_every_preset_has_golden_data` fails until there are results to
reproduce.

**A larger or different library.** `mprasuite simulate` makes one with known truth: oligos, barcodes, activities and allelic
skews, with the errors of real libraries. The same seed always gives the same files.

Check that a new test can fail: break the code on purpose and run it.

## Changing the results of v2

1. Look at the change:

       python tests/golden/pipeline/update_v2.py --dry-run

2. Convince yourself that the new results are better. The simulated truth is next to every input, in `input/truth/` or
   `activity.tsv`. The tests that compare with it must pass without being relaxed. After a change of `match` or `count`, also run a whole library
   before and after it, and [compare the two](#comparing-two-pipelines).
3. Accept it, with a reason that will still make sense in two years:

       python tests/golden/pipeline/update_v2.py --reason "accept one error in the barcode linker"

4. Commit the new files together with the code. The reason and the list of differences are in
   `tests/golden/pipeline/v2/CHANGES.md`, for the reviewer and for the release notes. Shorten the list to what matters.

The results of the original code never change this way. They are made by the original code only, and `provenance.json` has the
commands, versions and checksums. Two components have more of them, with scripts that write the files again:
`tests/golden/model/run_legacy.sh` and `tests/golden/stats/regenerate.sh`. After running one, `git diff` must be empty. If a preset deliberately does something else than the original, mark the micro case with
`not_reproduced` and the reason.

## Comparison with other methods

    export COMPARISON_OUTDIR=/scratch/comparison
    scripts/test.sh methods --nextflow '-profile conda'

`tests/comparison/run_methods.py` runs the pipeline with `--mpralm --mpranalyze`, and with the preset of OL26, on four libraries:

* an excerpt of the released OL26 counts in K562, 200 variants and 60 negative controls, as it is;
* the same barcodes with a **known skew**: those of each oligo are divided at random into two "alleles". There is no difference between them,
  except where RNA reads were taken away from one of them. Once more with two replicates only, the fewest that the model accepts;
* the same barcodes with a **known activity**: those of inactive oligos are dealt out to new oligos. Some then lose RNA reads, which makes them less active,
  and others plasmid reads;
* the same variants with their barcodes **shuffled** between the two alleles: numbers of barcodes, reads and outliers are the real ones, but no variant has a skew.

The command `mprasuite` is that of the source tree, whatever the profile says; containers and conda environments are for the R packages only. Run
`scripts/dev-build.sh` first if the Rust code has changed. A second run resumes the first one only if the code is the same.

So the noise is that of a real experiment, but it is known which calls are right. `RESULTS.md` says for each method how many of its calls are
false, which true effects it finds, and whether its errors are right. `v2` has two columns: all its calls, and those that the
barcodes support. Because a method that calls more also finds more, it also says how many true effects each finds in
a list of which 5% are false. The share of false calls depends on how many variants have a skew, here a fifth. In a real library nobody knows; the shuffled barcodes say how many
there are at most. The numbers must be those of `tests/comparison/expected.json`, up to a small
tolerance. After an intended change, or with a new version of a package, read `RESULTS.md` and accept them with `--accept`.

`RESULTS.md` also has the number of emVars that each method calls in the library as it is, and how many are as significant after shuffling. `emvars.png` shows both.

If the variants were tested in several sequence windows, as in a whole library, there is a third view that needs no planted effects: do the calls of a method have the same
direction in the other windows, which have barcodes of their own?

The same with a whole library, here for two cell types; with 27,000 variants it takes 45 minutes on a cluster:

    scripts/test.sh methods --library OL26 --attributes OL26.attributes --neg-ctrl Ctrl_neg \
        --counts K562=ENCFF118YOD.tsv,HepG2=ENCFF933XSH.tsv --nextflow '-profile sumner,apptainer' --pip pip.tsv

`--pip` adds evidence from genetics. If the variants were fine-mapped, each has a probability of causing the association of its locus with a trait (PIP). The file has the columns `SNP`, as in the
attributes, and `PIP`. Does a method call variants with a high PIP more often than those with a low one? This says something about the calls only if the cell
type matters for the trait, and needs many variants: with a few hundred of high PIP, the intervals are wide. Causal variants are more often in active elements, and there a method calls more, right or wrong.
So look at the rows *matched*, which compare variants with about the same activity and number of plasmid reads. With the barcodes shuffled, where all calls are wrong, they should be 1. If the file also has a
column `effect`, positive where the alternative allele raises the trait, such as the expression of a gene, the results say how many skews have its direction. Half of the wrong ones do. `genetics.png` shows both.

**OL41 and OL42 are the best libraries for this.** They have 74,000 variants with a PIP of 0.1 or more for the expression of a gene, 16,000 of them with 0.9 or more. A change of the statistics should not lower these numbers, which
METHODS.md has for all methods:

    scripts/test.sh encode-lite --experiments ENCSR386XIB,ENCSR833BYO,ENCSR554UKK      # fetches the counts, and checks the presets on them
    python tests/encode/fine_mapped.py --truth $ENCODE_TRUTH                           # PIP and effect of each variant, from the data of Siraj et al.
    scripts/test.sh methods --library OL42 --attributes $ENCODE_OUTDIR/inputs/OL42/attributes.tsv --neg-ctrl ctrl_neg --pip $ENCODE_TRUTH/fine_mapped.tsv.gz \
        --counts HepG2=$ENCODE_TRUTH/OL42/ENCFF112HAT.tsv,SKNSH=$ENCODE_TRUTH/OL42/ENCFF742ENC.tsv,HCT116=$ENCODE_TRUTH/OL42/ENCFF792IHA.tsv --nextflow '-profile sumner,apptainer'

### MPRAsnakeflow

    scripts/test.sh snakeflow --cores 16

`tests/comparison/run_snakeflow.py` takes the same reads through MPRASuite and through [MPRAsnakeflow](https://github.com/kircherlab/MPRAsnakeflow),
the pipeline of the IGVF consortium, with two settings (`snakeflow.py`):

* `igvf`: its defaults, followed by the statistics that IGVF uses, BCalm on single barcodes (`bcalm.py`);
* `comparable`: as close to `v2` as its options allow.

It compares which oligo each barcode gets, the counts of every barcode, activity, skew, and which oligos and variants are called. The cell types are those of
the samplesheet, and the negative controls those of the model. Without further
arguments the reads are simulated, so that the truth is known, and the numbers must be those of `expected_snakeflow.json`. BCalm also gets the two libraries of the tier
`methods` with a known answer. The versions of MPRAsnakeflow and of the statistics are fixed in `snakeflow.py` and `bcalm.py`; to try a new one, change it there
and look at what moves.

A real library, here from results of the pipeline that exist already; OL26 takes three hours with 64 CPUs for each setting:

    scripts/test.sh snakeflow --library OL26 --samplesheet OL26.csv --reference oligos.fa.gz --attributes OL26.attributes --neg-ctrl Ctrl_neg \
        --mprasuite results/OL26 --cores 64 --memory 240000 --split 30

[METHODS.md](METHODS.md) has the results of both comparisons for OL26 and explains them.

## Comparing two pipelines

Two pipelines have processed the same reads, or two versions of one pipeline, or one version with other options. The results are not identical. Does it matter?
`tests/comparison/measures.py` answers with five measures and says for each what is normal. They compare the dictionaries, which say which oligo a barcode belongs to, and the reads of each barcode.
Use the script before you replace results that others work with, and after a change of `match` or `count`.
([`mprasuite compare`](#how-results-are-compared) asks something else: are two files the same?)

    python tests/comparison/measures.py --a new/OL26_K562.counts.gz --b old/OL26_K562.counts.gz \
        --dictionary-a new/OL26.merged.match.enh.mapped.barcode.ct.parsed.gz --dictionary-b old/OL26.merged.match.enh.mapped.barcode.ct.parsed.gz \
        --attributes OL26.attributes --out comparison

A is the pipeline to be judged, B the existing one.

| option | |
| --- | --- |
| `--a`, `--b` | counts with one row for each barcode: `<id>.count.gz` or `<id>_<cell>.counts.gz`, the same files of the old pipeline, or a table from ENCODE |
| `--dictionary-a`, `--dictionary-b` | the dictionaries, `.ct.parsed`. The one of A tells why it lacks barcodes that B has, and the other way round. Both can be left out |
| `--attributes` | the attributes of the oligos. They tell which two oligos are the alleles of a variant |
| `--condition` | replicate and cell type of each column, as in `<id>_condition.txt`, with `DNA` for the plasmid. Without it, columns that start with `plasmid` or `DNA` are plasmid, and `k562_r1` and `k562_r2` are replicates of `k562` |
| `--out` | a folder for the results and for [lists of what lies behind them](#the-lists) |
| `--strict` | exit status 1 if a value is not normal, for use in scripts. A measure that cannot be judged does not count |

The script needs Python with numpy and pandas, but not MPRASuite itself. It compares replicates that have the same name in both tables, and says which ones it leaves out. Barcodes with an N, and barcodes
without a read in these replicates, are left out as well. OL26 takes 3 to 6 minutes and 12 GB of memory with one cell type, and 17 GB with all five.

### The five measures

They have the numbers 6 to 10. Numbers 1 to 5 are the [five checks](USAGE.md#five-checks) that every run makes by itself.

| | measure | normal |
| --- | --- | --- |
| 6 | **Same oligo.** Both pipelines have a barcode. Do they give it the same oligo? | in at least 99.9% |
| 7 | **Lost.** Some barcodes are only in B. How many of the plasmid reads that B counts do they have? | at most 2% |
| | **Gained.** The same for barcodes that are only in A | no limit, see 8 |
| 8 | **Right.** Are the gained barcodes on the right oligo? | at least 95% are |
| 9 | **Same counts.** Both give a barcode the same oligo. Does it have the same number of reads in each replicate? | in 100% |
| 10 | **Same result.** The log2 of RNA over plasmid reads is computed for each oligo, from both tables in the same way. The slope of A against B | 0.97 to 1.03 |
| | The correlation of A and B | at least 0.99 |
| | Variants whose difference between the two alleles changes by more than 0.5, or that A can no longer measure | at most 1% |

**6.** Oligos with the same sequence count as one. `v2` calls them `(A;B)`, and the old pipeline calls a barcode of theirs A or B.

**7.** With the dictionary of A, the output says why A does not have the lost barcodes:

* *several oligos (conflict)*: A has seen reads of more than one oligo with this barcode.
* *no oligo fits well (poor match)*: the reads of the barcode are too different from every oligo.
* *missing*: the barcode is not in the dictionary at all. Its reads were left out earlier, for example because the linker was not found.
* *one oligo, but not in the counts*: the dictionary is fine, but the counting has left the barcode out. Is there a filter? Does the table belong to this dictionary?

**8.** Here the RNA is the judge, because no pipeline looks at the RNA when it makes its dictionary. A barcode on the right oligo gives as much RNA for each plasmid read as the other barcodes of this oligo.
A barcode on a wrong oligo gives as much as the average barcode of the library. One barcode alone proves nothing, but many together show how large the share of right ones is.
What is right is learned from the barcodes that both pipelines give the same oligo.

The number after ± is the standard error. The true share is mostly within twice this distance. An estimate above 100% is shown as 100%.
The gained barcodes are judged only if there are at least 500 of them, with at least 0.1% of the plasmid reads. A value below 95% is only called a problem if the distance is more than two standard errors, because a smaller
one can be chance. And a value above 95% is only "ok" if the standard error is below 5%. Otherwise the output says "not judged" and why.
The line for the lost barcodes has no limit. If most of them were on the right oligo, A has lost good data. It means nothing if A leaves out barcodes because of their RNA, for example those that have none.

**10.** The reads of all barcodes of an oligo are added up, divided by all reads of the replicate, and averaged over the RNA replicates. Oligos with fewer than 10 barcodes are left out.
This is not the model of MPRASuite, and says nothing about p-values. In a library with few barcodes for each oligo, some oligos fall below 10 barcodes in one table only. Then more than 1% of the variants can be gone
although nothing is wrong. The list of variants shows it.

**Without counts.** Two dictionaries are enough for measures 6 and 7, for example before the RNA is sequenced. Lost and gained are then shares of the reads in the dictionary:

    python tests/comparison/measures.py --dictionary-a new/OL26.merged.match.enh.mapped.barcode.ct.parsed.gz --dictionary-b old/OL26.merged.match.enh.mapped.barcode.ct.parsed.gz

Tables without RNA have no measures 8 and 10. The output says what is missing.

### An example

`v2` against the released result of the old pipeline, for OL26 in K562, with the command above:

    A  new/OL26_K562.counts.gz, new/OL26.merged.match.enh.mapped.barcode.ct.parsed.gz: 15,464,290 barcodes
    B  old/OL26_K562.counts.gz, old/OL26.merged.match.enh.mapped.barcode.ct.parsed.gz: 15,274,614 barcodes
    Replicates: 5 plasmid, 5 k562

                                                                                          value         normal
     6  same oligo, of 15,264,833 barcodes that both have                                 99.99%        at least 99.9%  ok
     7  lost: plasmid reads of 9,781 barcodes that only B has                             0.04%         at most 2%      ok
          in the dictionary of A: several oligos (conflict)                               0.01%
          in the dictionary of A: no oligo fits well (poor match)                         0.03%
          in the dictionary of A: missing                                                 0.0002%
        gained: plasmid reads of 199,457 barcodes that only A has                         1.15%
          in the dictionary of B: several oligos (conflict)                               0.74%
          in the dictionary of B: no oligo fits well (poor match)                         0.05%
          in the dictionary of B: missing                                                 0.36%
     8  gained barcodes on the right oligo, by their RNA                                  99.6% ± 0.5%  at least 95%    ok
        lost barcodes on the right oligo, by their RNA                                    97.2% ± 1.6%                  not judged: they have 0.04% of the plasmid reads, and it takes 0.1%
     9  same counts, of 70,609,251 for the same barcode and oligo                         100%          100%            ok
    10  k562, log2(RNA/plasmid) of 53,215 oligos: slope of A against B                    0.999         0.97 to 1.03    ok
        k562, the same: correlation                                                       0.9996        at least 0.99   ok
        k562, 25,939 variants: difference between the alleles moved by over 0.5, or gone  0.10%         at most 1%      ok

    All that could be judged is normal.
    Written to comparison: measures.json, lost_oligos.tsv, other_oligo.tsv, moved_variants.tsv

Everything is normal. `v2` lacks barcodes with 0.04% of the plasmid reads. It has others with 1.15%, of which the old pipeline took two thirds for conflicts. By their RNA, the gained barcodes are on the
right oligos.

### What a problem looks like

These problems were made on purpose, in `v2` with all reads of OL26, and compared with the released result:

| problem in A | not normal | |
| --- | --- | --- |
| a tenth of the barcodes on random oligos | 6, 8, 10 | same oligo 90%, gained barcodes right 89%, slope 0.89 |
| a tenth of the barcodes on the other allele of the variant | 6, 10 | same oligo 90%, 1.7% of the variants moved. The slope is normal |
| PCR has joined barcodes to wrong oligos, in a tenth of the read pairs | 7, 8, 10 | 8% lost, nearly all as conflicts; gained barcodes right 72% |
| no limit for the number of errors in an oligo | 8 | 6.8% gained, 93% of them right |
| a tenth of the variants missing in the reference | 6, 7, 10 | 9% lost, nearly all as poor matches; 10% of the variants gone |
| one oligo in 50 with a wrong base in the reference | 10 | 4% of the variants moved or gone; 1.9% lost, just within the normal range |
| dictionary from one of four lanes | 7, 10 | 6% lost, nearly all missing in the dictionary |
| barcodes with fewer than three reads left out of the dictionary | 7 | 2.2% lost |
| barcodes without RNA left out | 7, 10 | 10% lost, nearly all with one oligo in the dictionary, but not in the counts; slope 0.92 |
| 1 added to every count | 9, 10 | no count is the same, slope 0.69 |
| the reads of one RNA replicate mixed up | 9, 10 | 88% of the counts are the same, and in that replicate 4% |

### The lists

`--out` writes the table as `measures.json`, with a little more detail, and lists that show where to look:

| file | rows |
| --- | --- |
| `lost_oligos.tsv` | oligos that lose barcodes: their plasmid reads and barcodes in B, and how many of these A does not have. First the oligo that loses most reads |
| `other_oligo.tsv` | barcodes on another oligo, with both oligos and their plasmid and RNA reads in B. First those with most plasmid reads, 10,000 at most |
| `moved_variants.tsv` | the variants that measure 10 counts: difference between the alleles in A and in B. First those that are gone, which have no value for A |

### What the measures cannot see

**Errors that both pipelines share.** All five measures are normal if both pipelines

* leave out the same barcodes, or put them on the same wrong oligo,
* use the same reference, and it has a wrong sequence or lacks an oligo,
* count the same wrong file, or a sample under a wrong name.

So "ok" means: as good as the existing pipeline. It does not mean: right. Also look at the report of the run. And if the two pipelines differ, only measure 8 says which one is right.

## Reproducing the ENCODE files

    export ENCODE_TRUTH=/scratch/encode ENCODE_OUTDIR=/scratch/encode_runs
    scripts/test.sh encode-lite
    scripts/test.sh encode-full --slurm --barcode-prefix ACGT

Missing files are downloaded first and verified. Each step starts from released files, so that a difference points at one
step. The result is a table, `summary.md`; the last one is in [tests/encode/RESULTS.md](../tests/encode/RESULTS.md). To run less,
add for example `--steps counts --experiments ENCSR274WZF`.

`--barcode-prefix ACGT` makes and compares only the barcodes that start with ACGT. This is an exact check of 1/256 of a
dictionary and needs less time and memory. The whole dictionaries of OL26 and OL31 take 15 minutes each with 72 CPUs. For OL50,
which has 300,000 near-identical oligos, even 1/256 takes one and a half hours with the old aligner.

Dictionaries get the verdict `like a rerun` if every difference is at a barcode that depended on the order of the reads in the
original run, see [COMPATIBILITY.md](COMPATIBILITY.md#dictionaries-regenerated-from-fastq). `reproduces` is used if there is no
difference at all.

The model step is also checked for OL41 and OL42, with six cell types. Their K562 experiment is left out, because its count table in ENCODE is not complete, see
[COMPATIBILITY.md](COMPATIBILITY.md#ol41-and-ol42).

`tests/encode/normalization_offsets.json` has the normalisation factors of the released files, recovered from the files
themselves by `derive_offsets.py`. The driver does not need them. It mentions them if a run used other factors, because that
alone changes every number of a table.

## Before a release

    scripts/test.sh quick
    scripts/test.sh golden --no-skips
    scripts/test.sh workflow
    scripts/test.sh methods
    scripts/test.sh snakeflow
    scripts/test.sh legacy
    scripts/test.sh encode-full --slurm

* `--no-skips` makes a skipped test a failure: nothing may be missing. `KNOWN_DEFECTS` in `tests/golden/test_robustness.py`
  must be empty.
* All rows of the ENCODE table must say `reproduces`, or `like a rerun` for dictionaries. Replace `tests/encode/RESULTS.md` with
  the new `summary.md`.
* Read `tests/golden/pipeline/v2/CHANGES.md` since the last release. Everything in it belongs in the release notes.
* If `match` or `count` has changed, [compare](#comparing-two-pipelines) the results of a whole library with those of the last release.
* Run the benchmark on the machine type of its baseline.

## Speed and memory

    python tests/benchmark/run_benchmark.py --outdir /scratch/benchmark                # compare with the baseline
    python tests/benchmark/run_benchmark.py --outdir /scratch/benchmark --original     # and with the original code

This runs every step on a simulated library and compares wall time, CPU time and peak memory with
`tests/benchmark/baseline.json`. More than 25% above the baseline counts as a regression. Times are only compared if the
processor, the number of threads and the library are those of the baseline. Use `--write-baseline` after a deliberate change.

## Test data

All files together stay below 12 MB, so that a clone stays small. Compress tables with `gzip -n`, take the smallest library that
shows the effect, and prefer a micro case to a library.
