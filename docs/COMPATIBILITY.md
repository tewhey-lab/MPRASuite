# Earlier releases and version 2

Every command and the workflow take `--preset`. The default, `v2`, is the current method. The other presets are the methods of earlier
releases: their aligner, their rules and their statistics, but not their errors.

| you want | use |
| --- | --- |
| a new analysis | nothing, or `--preset v2` |
| results that can be compared with a release | `--preset ENCSR274WZF` |
| the released files themselves, errors included | `--preset ENCSR274WZF --reproduce_errors` (in the commands `--reproduce-errors`) |

| preset | method of | ENCODE accession, also accepted as the preset name |
| --- | --- | --- |
| `encode-2022-09` | OL31 | ENCSR753ZRI (K562), ENCSR222QJT (HepG2), ENCSR505LQA (SK-N-SH), ENCSR645XWQ (A549), ENCSR410EJE (GM12878) |
| | OL41 | ENCSR554UKK (HepG2), ENCSR386XIB (SK-N-SH), ENCSR443ZPY (HCT116) |
| | OL42 | ENCSR833BYO (HepG2), ENCSR579QGV (SK-N-SH), ENCSR873QHK (HCT116) |
| | OL41 and OL42 together | ENCSR971PLA (K562) |
| `encode-2022-12` | OL26 | ENCSR274WZF (K562), ENCSR811QES (HepG2), ENCSR856SQG (SK-N-SH), ENCSR888DPV (A549), ENCSR587IBO (GM12878) |
| `encode-2023-02` | OL50, saturation mutagenesis | ENCSR909JVP (K562), ENCSR694VUM (HepG2) |
| `mprasuite-1.0` | GitHub release v1.0 | |
| `mprasuite-dev` | development version of November 2025 | |

For OL41 and OL42 only the model step was checked, starting from the released counts.

A preset only sets options. Any of them can be overridden, for example `--preset ENCSR274WZF --tag cs`.

## Errors that the presets leave out

`--reproduce_errors` brings all of them back.

| step | error | releases | effect |
| --- | --- | --- | --- |
| match | Reads without the barcode linker were rejected, but also kept: cut where the linker of the read before was, in OL50 where it should have been | up to 1.0 | about 1% of the reads. The result depends on the order of the reads |
| match | Barcodes of 21 or 22 bases were stored without their first bases, whereas counting reads the first 20 | all | 0.4% to 0.6% of the reads could never be counted |
| match | If the end of the linker was not recognised, the oligo started four bases early | all | 0.5% of the reads, with an alignment error of 2% that is not theirs |
| match | Chimeric reads counted once for each oligo that a part of them comes from | all | some barcodes looked ambiguous |
| match | Wrong bases at the ends of a read counted twice in its error: as clipped from the read, and as missing from the oligo | all | 948 barcodes in OL26 and 473 in OL31 failed only for that reason |
| match | Barcodes with uncalled bases became barcodes of their own | all | 0.8% (OL26) and 1.2% (OL31) of the barcodes in the dictionary, nearly all with a single read |
| match | Oligos without a parent counted as mutants of one parent | up to 1.0.2 | about a thousand barcodes of control oligos in OL50 |
| match | The last read of the file got the alignment of the read before it; in fragments shorter than the reads, FLASH2 used the base qualities of the wrong positions; `.plothist` left out barcodes whose conflict had been resolved | all | negligible in these libraries |
| count | `.stats` counted 3 matched reads too many and left the project empty | all | that file only |
| model | **Variants on alternative haplotypes were not tested** | all | 440 names per cell type in OL26, 3,326 in OL31 |
| model | **Oligos without reads in plasmid or RNA had a fold change,** and their variants a skew. Some were "active" | all | up to 1.5% of the oligos of a cell type, see the table below. Now NA |
| model | The t-test could show the p-value of another variant | all | nearly all rows of tables made between 9 June and 18 July 2022. Since then only variants whose names differ in nothing but upper and lower case |
| model | The unpaired GLM took the sequencing depth for a property of each allele, which subtracts the median skew from all variants, or ignored it (`--glm_design nested`) | all | none in the ENCODE files, which are paired |
| model | If plasmid and RNA have different numbers of replicates, the paired GLM left out the first plasmid replicates instead of the poorest | all | none in these libraries |
| model | The name of a control was looked for anywhere in the project; controls that share their sequence with another oligo had no part in the normalisation; excluded cell types still had; method `ro` considered the last cell type only; `--correction` had no effect on the GLM table | all | none in these libraries |
| model | The Bonferroni factor of the GLM table included half of the oligos that are in no pair of alleles | all | `A_logPadj_BF` and `B_logPadj_BF` are too small by 0.009 in OL26 and 0.014 in OL31, all rows |
| model | With two or three variants the run stopped after the t-test table of the first cell type | all | none in these libraries |
| model | `.bed` files had no coordinates. A column of alleles that are all T was written as TRUE | all | those files |

Attributes that contradict themselves were accepted. Now the run stops and names the oligos.

What this changes in the released tables, starting from the released counts:

| | activity tables | variant effect tables |
| --- | --- | --- |
| rows whose fold change, error or p-value differs | OL26 0.1% to 0.3%, OL31 0.3% to 1.5%, OL50 below 0.1% | OL26 0.2% to 0.4%, OL31 0.4% to 2.1% |
| of these, oligos or variants without reads, now NA | all | all |
| fold changes, errors, statistics and p-values of all other rows | identical | identical |
| rows added | none | 440 or 3,326 variants on alternative haplotypes |
| adjusted p-values of most rows, because the number of tests changes | -log10 moves by at most 0.007 | by at most 0.06 |
| `A_logPadj_BF`, `B_logPadj_BF` | | all rows move by 0.009 in OL26, 0.014 in OL31 |
| released calls that are still called | OL26 92,021 of 92,033, OL31 58,974 of 59,067, OL50 468,700 of 468,723 | OL26 15,388 of 15,394, OL31 8,880 of 8,907 |
| all calls now | OL26 92,037, OL31 59,012, OL50 468,703 | OL26 15,706, OL31 10,108, with the added variants |

If the reads are matched again, the dictionary changes as well:

| barcodes of the released dictionary | OL26 | OL31 | OL50, those that start with ACGT |
| --- | --- | --- | --- |
| same oligo or oligos, same verdict | 97.7% | 97.2% | 97.7% |
| no longer there | 2.2%, of which 0.8% with an uncalled base | 2.7%, of which 1.2% | 2.1%, hardly any of them |
| assigned to another oligo | 169 barcodes | 122 | 118 |
| new barcodes, as a share of the released ones | 0.4% | 0.4% | 0.5% |

What this means for the results, from the raw reads of OL26 to the variants: the activities correlate with the released ones at r = 0.9996 to
0.9997 in all four cell types. 14,912 of the 15,394 released calls stay (96.9%), and 408 are new. These are calls close to the threshold, which
change with a few barcodes. To avoid it, start from the released dictionary (`--dictionary`), or from the released counts.

## Problems that the presets keep

They belong to the old methods. Correcting them would change the results as a whole, which is what `v2` is for.

* **Nothing shows how much a result depends on single barcodes.** A third to a half of the variants called in OL26 may be false, see
  [below](#variant-effects).
* **The aligner loses oligos that are part of a longer one.** 36 oligos in OL26 and 141 in OL31 have about a tenth of their barcodes. In saturation
  mutagenesis it does not look at all relatives of an oligo: 5.8% of the barcodes of mutants go to the wrong mutant in simulated reads.
* **Plasmid and RNA share one dispersion** in the GLM. With fewer RNA than plasmid replicates, too much is called.
* **The paired GLM** gives a skew far from the difference of the two activities if an allele has no reads in some replicates: by more
  than twofold for 4% of the variants in OL31 HepG2.
* **The zero point** of the fold changes is read off a coarse grid, and is wrong by up to 0.03.
* **Reads that fit two oligos equally well** go to one of them, chosen by a hash of the read name: about 0.1% of the barcodes of a library
  of ref/alt pairs.
* **The error of the activity** comes from the RNA replicates and is used for the DNA as well. Plasmid varies less than RNA, but genomic DNA
  of a lentiviral library can vary more, and then too much is active.
* **P-values below 1e-308** are zero in R. Then `Skew_logP` is `Inf`, and `A_logP` and `B_logP` show the largest value of the other rows.

## What the presets change

### match

| option | `v2` | `mprasuite-*` | `encode-*` |
| --- | --- | --- | --- |
| `aligner` | exact-first | minimap2-2.17 | minimap2-2.17 |
| `linker`, `end_linker` | complete | only their ends are known | only their ends are known |
| `legacy_method` | no | yes | yes |
| `max_similar_share` | 0.3 | 0.5 | 0.5 |
| `tag` (column 9) | cs | cs | md; cs for OL50 |
| `fragment_sd` | 25 | 25 | 20 |
| `gzip` | yes | no | no |
| with `--reproduce_errors`: `missing_linker` | | reuse-previous in 1.0, reject in dev | reuse-previous; cut-by-position for OL50 |
| with `--reproduce_errors`: `na_parents_are_one_family` | | no | yes |

`missing_linker`: the OL50 dictionary was made by a version of the script that was never published. The released barcodes show that
it cut reads without a linker where the linker should have been.

`aligner`: `minimap2-2.17` is the original program with its original settings, linked into MPRASuite. It breaks ties
between equally good oligos by a hash of the read name, and in families of many similar oligos it does not look at all of
them. `exact-first` finds the oligo that is closest over its whole length, and says so when there are several.
A barcode whose reads fit several oligos equally well is then listed with `*` instead of a name, and with the error of the best
fit. An error of 1.000 means that nothing matched at all.

`legacy_method` stands for these rules:

* **Linker.** Its first six bases must be perfect, and start within two bases of their place. `v2` [aligns the whole linker](USAGE.md#the-linkers).
* **End of the linker.** It is recognised by its first and last base, or by its first perfect occurrence, even if the right one comes later.
* **Unclear reads.** A read that matches no oligo well, or several, counts as evidence for whichever was reported. In `v2`
  it only counts against a barcode if it comes from another locus.
* **Identical oligos.** Their reads are shared out at random. `v2` gives them one entry, `(A;B)`.
* **Similar oligos** [may have more reads](USAGE.md#barcodes-with-a-second-oligo) in a barcode of another one than unrelated oligos. In the old scripts this holds only in saturation mutagenesis, for mutants of the same parent, which a table
  names. An oligo with several parents is related to another one only if all of them agree. `v2` compares the sequences, in all libraries.

### count

`legacy_stats` (`v2`: no, all others: yes) writes the `.stats` file without a header, lists the replicates of the `.counts` files in the order
of the sample sheet instead of DNA first, and gives every barcode of the library a row in each of them, also those not seen in that cell
type. The counts are the same. `v2` compresses the tables (`gzip`), the others do not.

### model

| option | `v2` | `mprasuite-*` | OL31 | OL26 | OL50 |
| --- | --- | --- | --- | --- | --- |
| `method` | ss | ss | ss | ss | ssn |
| smallest fold change of an active oligo (`activity_fold`) | 1 | 0 | 0 | 0 | 0 |
| alleles paired by replicate (`paired`) | yes | no | yes | yes | no |
| `legacy_method` | no | yes | yes | yes | yes |
| variant files, GLM and t-test | `emVAR_glm_paired`, `emVAR_ttest` | `emVAR_glm`, `emVAR_ttest` | `DE_ase`, `emVAR` | as `v2` | as `mprasuite-*` |
| hold-out columns | yes | no | no | no | no |

`legacy_method` stands for:

* **Zero point.** The summit of the fold changes is read off a coarse grid, and includes failed fits.
* **One fit for plasmid and RNA**, with one dispersion: that of the RNA replicates for the activity, that of all samples for the skew. If the
  numbers of replicates differ, the paired model leaves some out.
* **Skew** is the coefficient of that fit, not the difference of the two activities.
* **Variants that were not tested** have a p-value of 1 in the t-test table.
* **The cutoff** itself does not count as significant in the GLM table.
* **Controls.** As soon as one oligo belongs to two projects, `ctrl_exp` tells only controls from all others.
* **Column names** are changed as R does it, for example `md-tag` to `md.tag`.

Two things that the old programs did are never repeated: the random order of the names of an ambiguous barcode (they are sorted by number
of reads, then by error), and the empty output for a library with a single matching read.

## How close the results are

This section is about `--reproduce_errors`, and shows that the presets really are the old methods. "Identical" means what `mprasuite
compare` tests: the same barcodes, and for each the same oligos, read counts, flags, error, CIGAR, tag and position. See
[DESIGN.md](DESIGN.md) for the definition for each kind of file.

### Dictionaries, regenerated from FASTQ

| library | released file | barcodes compared | identical | different | of these explained by read order |
| --- | --- | --- | --- | --- | --- |
| OL26 | ENCFF322QMI | 22,674,565 (all) | 99.9589% | 9,319 | all |
| OL31 | ENCFF145MGE | 17,366,930 (all) | 99.9959% | 713 | all |
| OL50 | ENCFF658STL | 415,344 (all that start with ACGT) | 100% | 0 | |

The rest of OL26 and OL31 cannot be regenerated, not even by the original software. The differing barcodes come from reads
without a linker, which were cut at the position found in the read before. The original runs used FLASH2 with 25 or 30 threads,
which writes reads in the order in which threads happen to finish. `mprasuite match --order-dependent FILE` lists the barcodes
that such reads can give, and every difference is on that list. OL50 is reproduced exactly because its version of the script did
not do this. All reads were used, but only the barcodes that start with ACGT, because the old alignment of the whole library
would take about ten days on one node.

The lab ran the original code twice on the OL26 reads, in January and April 2022. Those two dictionaries are identical for
99.9573% of the barcodes. So the regenerated file is as close to the released one as a rerun of the original is.

With one FLASH2 thread the order is fixed, and the comparison is exact: for the first million read pairs of OL26, all
921,496 rows are identical to the output of the original scripts.

How much does this matter? OL26 was run through the whole workflow from the reads of all five cell types. Starting from the dictionary made from
the reads instead of the released one, 37 of 16,076,330 rows of the count tables differ, no count does, and all 15,394 variant
calls are the same. Four of 92,033 active oligos change.

**To reproduce released counts, activities or variant effects exactly, start from the released dictionary.**

### Counts, from FASTQ and the released dictionary

Every barcode, oligo and count of the released tables is reproduced.

| library | released file | rows | |
| --- | --- | --- | --- |
| OL26, all five cell types | ENCFF118YOD, ENCFF933XSH, ENCFF170ZCE, ENCFF612QAE, ENCFF330UMC | 5 × 16,076,330 | all identical (three of them from reads in the archive of the lab; the test tier has those of K562 and HepG2) |
| OL31 K562 | ENCFF759PPO | 12,133,265 | 11,727,785 identical |
| OL50 K562 | ENCFF769XOF | 53,517,306 | 51,696,091 identical |

The other rows of OL31 and OL50 are barcodes without a single plasmid or K562 read. They are in the released tables because they
were seen in another cell type, whose reads were not part of this comparison.

### Activity and variant effects, from the released counts

All 20 released tables of OL26, OL31 and OL50, activity in eleven cell types and variant effects in nine, are reproduced byte for
byte, on every processor tried. So are all other files that the lab kept from these versions for OL26, 123 in total: normalised counts, t-tests,
unpaired tests (`--paired false`, or `--glm_design nested` for September 2022), and an analysis with WTC11 cells from February 2023. This needs the count tables of all cell types of the library, because they were modelled
together. [MIGRATION.md](MIGRATION.md#from-the-files-on-the-encode-portal) has the commands. Three settings are not obvious from
the released files:

* **OL31** was modelled with alleles paired by replicate, although the file names do not say `paired`. The preset does this. With
  six RNA and five plasmid replicates, the replicate with the fewest barcodes is left out.
* **OL50** was normalised with method `ssn` and negative controls `ctrl_neg-Yu-ORF`. The preset sets the method; the control
  label has to be given with `--neg-ctrl`.
* **OL26** uses the control labels `Ctrl_neg` and `Ctrl_exp`.

#### OL41 and OL42

These two libraries of eQTL variants were analysed with the method of September 2022, too. `--preset encode-2022-09 --reproduce_errors` gives their released tables from the released counts:

* **OL41 and OL42 in HepG2 and HCT116, OL42 in SK-N-SH**: all ten tables are identical byte for byte. The cell types must have the order of the original run, HCT116, HepG2, SK-N-SH. With another one, the activities differ in the
  eighth digit, because one failed fit depends on it.
* **OL41 SK-N-SH**: the activity table is identical. In the variant table, one skew differs by less than 0.1%, because its fit failed, and with it the FDR of eleven others in the fifth digit. All calls are the same.
* **K562, both libraries together** (ENCSR971PLA): the count table in ENCODE, ENCFF703OIL, is not complete. For replicate 1 it has the reads of one of two sequencing runs (ENCFF044ENJ), 121 of 506 million. The released
  activities and variant effects were made from both. From the table as it is, 93% of the released calls of a skew come out again. With the reads of the other run (ENCFF308ZJZ) added it is 99.7%, and half
  of the skews are equal to five digits or more. Small differences remain, because the dictionary that was used for both libraries together is not in ENCODE.

ENCSR753ZRI also has two bed and two bigBed files (ENCFF876SMW, ENCFF246FNH, ENCFF105GPJ, ENCFF228EUC). The pipeline never made
them. They hold the reference alleles of the activity table with coordinates added.

## What changes with `v2`

### Dictionaries

For OL26, 88% of the barcodes have the same oligo in the released dictionary and in `v2`, 7% cannot be used in either, and 0.5% have an oligo only in `v2`. The others:

| released | `v2` | barcodes | why |
| --- | --- | --- | --- |
| ambiguous | failed | 3.1% | no read matches any oligo well, so there is nothing to disagree about |
| assigned | not in the dictionary | 1.2% | an N in the barcode, or a barcode of 21 or 22 bases, which `v2` lists under its first 20 |
| ambiguous | assigned | 0.6% | the contradicting reads were poor, or fitted both alleles |
| assigned | failed | 0.2% | the reads fit two oligos equally well; the old assignment was a coin toss |
| assigned | another oligo | 0.01% | the new oligo has fewer errors |

On simulated reads, where the truth is known:

| barcodes of | | right | wrong | not assigned |
| --- | --- | --- | --- | --- |
| ref/alt pairs and controls | old | 93.6% | 0.17% | 6.3% |
| | `v2` | 93.8% | 0.09% | 6.1% |
| saturation mutagenesis | old | 77.8% | 5.84% | 16.4% |
| | `v2` | 78.6% | 0.21% | 21.2% |

In a saturation library, a molecule with a synthesis error besides its mutation is as close to one mutant as to another. Its
barcode cannot be assigned, and `v2` says so. Before, such barcodes made up most of the wrong ones.

The placement of single reads was also compared with an alignment to every oligo of the library, without any shortcut
(`rust/mpra-core/tests/exhaustive.rs`). Of 10,000 OL26 reads and
3,000 OL50 reads that match no oligo exactly, 99.9% were placed as this alignment says, and none on an oligo that is not the
closest.

`v2` measures closeness over the whole oligo. A substitution counts 6 and a gap 5 plus its length, so that one long gap, which is
one event, is preferred to several separate errors. The error rate that decides whether a match is accepted is still the share
of wrong bases. At the ends of a read, the old scripts counted them twice.

### Activity

Plasmid and RNA are fitted separately, each with a dispersion of its own. The old method used that of the RNA for both. Plasmid varies less, so the
errors are smaller now. Fold changes stay the same, except that the zero point of each cell type moves by up to 0.03. The rest differs by less than 0.012 for
99% of the oligos, and by more only with few reads.

| active oligos, all cell types together | old method | `v2` | active in both | `v2`, supported by the barcodes |
| --- | --- | --- | --- | --- |
| OL26 | 95,338 | 112,819 | 95,260 | 95,968 |
| OL31 | 59,067 | 80,500 | 58,953 | 64,050 |

Oligos without a read in plasmid or RNA have no activity (NA). *Supported by the barcodes* is explained in the next section.

**What counts as active also changed.** In `v2` an oligo must reach two-fold in either direction as well as the cutoff (`--activity_fold`,
default 1). The numbers in the table above are from before that floor, so they are the counts with `--activity_fold 0`; with the default
they are smaller. The floor is 0 in every preset of an earlier release, so no reproduced release is affected. The reason is in
[STATISTICS.md](STATISTICS.md#activity): with the p-value alone, 0.4% to 55% of the negative controls of the datasets measured come out
active.

### Variant effects

The alleles are paired by replicate, as in the releases of OL26 and OL31. The skew is always the difference of the two activities. Every variant gets
the same test, from the differences between replicates. The number of calls at an FDR of 10% is a little lower in OL26 and a quarter higher in OL31:

| all cell types together | released | `v2` | called by both | `v2`, supported by the barcodes |
| --- | --- | --- | --- | --- |
| OL26 | 15,802 | 15,201 | 13,620 | 6,908 |
| OL31 | 8,907 | 11,101 | 7,536 | 3,809 |

The first column contains OL26 GM12878, whose results were not released, as the preset with `--reproduce_errors` gives them: 3,305 active oligos
and 408 variants. The released files of OL26 have 92,033 and 15,394. Of the new calls, 300 in OL26 and 1,310 in OL31 are variants on alternative haplotypes,
which the released tables leave out.

**In most cell types a third to a half of the calls may be false, and `v2` shows which calls are supported.** Every allele has its own barcodes, and barcodes
affect the counts. All replicates are made from the same plasmid pool and share these barcodes, so a chance difference between two sets of barcodes comes out the
same in every replicate. A test that looks at replicates only takes it for skew, whether it is DESeq2, the t-test, or mpralm. So `v2` also leaves out each barcode in turn.
What that changes is in columns of its own, the hold-out columns, and does not affect the test. [USAGE.md](USAGE.md#how-much-a-result-depends-on-single-barcodes) describes them.
A call is *supported by the barcodes* if it has the same FDR by the hold-out p-values as well.

The hold-out does not replace the test. It sees differences between barcodes, but none between replicates, so that it must be used together with the p-value from the replicates.

Four checks show what the calls and the hold-out are worth.

**No skew at all, real numbers of barcodes.** The barcodes of every variant are shuffled between its two alleles, which keeps their number and removes every skew. What
still passes the p-values of the real calls would be called without any skew. This is the largest possible share of false calls: it is reached if no variant has a skew.

| at an FDR of 10% | called | of these, at most this many false | supported | of these, at most this many false |
| --- | --- | --- | --- | --- |
| OL26 K562 | 5,182 | 51% | 2,297 | 8% |
| OL26 SK-N-SH | 3,666 | 46% | 1,629 | 8% |
| OL26 HepG2 | 3,072 | 32% | 1,623 | 8% |
| OL26 A549 | 3,051 | 49% | 1,231 | 7% |
| OL26 GM12878 | 647 | 55% | 140 | 4% |
| OL31 K562 | 4,300 | 52% | 1,528 | 7% |
| OL31 SK-N-SH | 2,883 | 54% | 920 | 6% |
| OL31 A549 | 2,033 | 52% | 644 | 8% |
| OL31 HepG2 | 1,549 | 39% | 621 | 5% |
| OL31 GM12878 | 667 | 57% | 110 | 11% |

Each cell type was modelled alone here, which changes a few calls. *Called* are variants with an active allele, by `Skew_logFDR_act`. The numbers are from one random shuffle. Another one, in [METHODS.md](METHODS.md#without-any-skew),
differs by up to two points, and in GM12878 with its 140 supported calls by five. There, the method of earlier releases has 33% to 56%.

**No variant at all.** The barcodes of every oligo are split at random into two halves, which are then compared like two alleles. Whatever is called is wrong.

| 53,000 to 57,000 pairs of halves each | p < 0.05 by the replicates, should be 5% | p < 0.05 by the hold-out | called at an FDR of 10% | of these, supported |
| --- | --- | --- | --- | --- |
| OL26 K562 | 11.0% | 4.6% | 2,853 | 0 |
| OL31 K562 | 10.9% | 4.5% | 2,254 | 0 |
| OL26 A549 | 8.8% | 4.7% | 1,549 | 0 |
| OL26 SK-N-SH | 9.0% | 4.3% | 1,497 | 0 |
| OL31 SK-N-SH | 6.9% | 4.5% | 1,346 | 0 |
| the other five together | 5.2% to 10.9% | 4.0% to 5.4% | 2,259 | 0 |

**Other barcodes.** 1,129 variants were tested in both libraries, each with its own barcodes. What was called in one library is looked up in the same cell
type of the other. A variant counts once for each cell type and library:

| in one library | number | different variants | same direction in the other library | also p < 0.05 there | correlation of the skews |
| --- | --- | --- | --- | --- | --- |
| called by `v2`, supported | 1,052 | 263 | 96.7% | 85.8% | 0.97 |
| called by `v2`, not supported | 637 | 421 | 63.1% | 26.5% | 0.32 |
| released, but not called by `v2` | 170 | 147 | 60.6% | 21.2% | 0.10 |
| never called | 8,199 | 1,090 | 54.1% | 8.7% | 0.04 |

**Genetics.** Fine-mapping says which variants are likely to be causal. Variants with a high probability should be called more often than those with a low one. They are, and clearly
more often among the supported calls than among the others. [METHODS.md](METHODS.md) has the numbers, also for the old method, mpralm and MPRAnalyze, and tests with planted skews.

`tests/encode/barcode_evidence.py` computes the first three tables, and the last one of this section, from the released files.

**What the calls without support are.** There are 8,293 in OL26, of two kinds. Most variants of OL26 were tested in three sequence windows, each with barcodes of its own,
which shows what they are worth:

| OL26 | number | median skew | same direction in the other windows |
| --- | --- | --- | --- |
| supported by the barcodes | 6,908 | 1.46-fold | 88.3% |
| not supported, one barcode has more than 10% of the RNA of an allele | 4,321 | 1.53-fold | 53.2% |
| not supported, others | 3,972 | 1.26-fold | 68.9% |
| never called | 116,709 | 1.10-fold | 53.1% |

* In the first kind, that one barcode has typically 54 times the RNA that its plasmid reads predict, mostly in every replicate and in several cell types. Without it, less than
  a third of the skew is left. Hardly any of these calls are real. They include 860 of the 871 unsupported calls above two-fold.
* The second kind are small skews. About a third are real, but too small to stand out from the noise between barcodes.

**For a longer list,** accept a higher FDR in both columns:

| OL26, all cell types together | calls | same direction in the other windows |
| --- | --- | --- |
| released, FDR 10% | 15,802 | 73.0% |
| `v2`, supported, FDR 10% | 6,908 | 88.3% |
| `v2`, supported, FDR 20% | 9,055 | 84.6% |
| `v2`, supported, FDR 30% | 11,157 | 81.3% |

**The number of barcodes decides what can be found.** This many skews would be supported in oligos with a fourfold activity, with barcodes drawn from the real libraries:

| skew | barcodes per allele | 10 | 20 | 30 | 50 | 100 | 200 |
| --- | --- | --- | --- | --- | --- | --- | --- |
| two-fold | OL26 K562 | 9% | 37% | 63% | 88% | 96% | 97% |
| | OL26 A549 | 4% | 25% | 50% | 80% | 94% | 93% |
| | OL26 SK-N-SH | 4% | 23% | 46% | 79% | 96% | 98% |
| | OL26 HepG2 | 3% | 20% | 42% | 74% | 98% | 100% |
| | OL26 GM12878 | 0% | 1% | 3% | 12% | 43% | 84% |
| | OL31 K562 | 4% | 26% | 52% | 84% | 96% | 97% |
| | OL31 HepG2 | 0% | 2% | 6% | 19% | 62% | 96% |
| | OL41 HepG2 | 3% | 30% | 65% | 94% | 99% | 99% |
| | OL42 HepG2 | 5% | 29% | 56% | 87% | 99% | 100% |
| | OL42 SK-N-SH | 2% | 11% | 25% | 55% | 89% | 95% |
| 1.5-fold | OL26 K562 | 2% | 9% | 18% | 40% | 75% | 91% |
| | OL26 HepG2 | 1% | 5% | 9% | 23% | 58% | 92% |
| | OL41 HepG2 | 0% | 6% | 17% | 45% | 88% | 98% |
| | OL42 HepG2 | 1% | 6% | 15% | 34% | 73% | 97% |

In most of these cell types a two-fold skew takes about 50 barcodes per allele, and one of 1.5-fold 100 to 200. Where few variants have a skew, as in GM12878 and in HepG2 of OL31, a call needs a smaller p-value and more barcodes. Oligos without
activity have fewer RNA reads and need about twice as many. The median number of barcodes per oligo is 244 in OL26, 185 in OL31, 51 in OL41 and 123 in OL42. With two plasmid reads per barcode and replicate, OL26 has the fewest.

Other differences are small:

* Plasmid and RNA have their own dispersions here, too. This matters if their numbers of replicates differ. With five plasmid and two RNA
  replicates of OL26 HepG2, and alleles that are not paired, the old method calls 3,275 pairs of halves, and `v2` 211. With paired alleles, the old
  method leaves out three plasmid replicates. `v2` uses them all.
* If an allele has no reads in some replicates, the coefficient of the old paired GLM can be far from the difference of the two activities. In OL31 HepG2 the two
  differ by more than twofold for 1,091 variants.
* Variants on alternative haplotypes are tested: 440 more names per cell type in OL26, 3,326 in OL31. A haplotype with the reference
  allele of the neighbour is often the normal oligo under another name, so that only 227 and 2,649 of them are new pairs of oligos.
  Pairs with several names are tested once.
