# Other methods and MPRAsnakeflow

How the results of MPRASuite compare with those of [mpralm](https://doi.org/10.1186/s12864-019-5556-x), of
[MPRAnalyze](https://doi.org/10.1186/s13059-019-1787-z), and of [MPRAsnakeflow](https://doi.org/10.1101/gr.281462.125), the pipeline of the IGVF
consortium. The numbers are from OL26, a plasmid library with 27,000 pairs of alleles, a median of 244 barcodes per oligo, and one to
two reads per barcode and replicate, and for the comparison with genetics from OL41 and OL42. [TESTING.md](TESTING.md#comparison-with-other-methods) says how to repeat the comparisons.
[STATISTICS.md](STATISTICS.md) describes each test itself — the model behind it, its null hypothesis, and what it can and cannot see.

## In short

* **The methods agree on the size of effects, not on which are significant.** In four of five cell types the activities correlate with those of `v2` at 0.99 or more, and the
  skews at 0.89 or more. GM12878, with few RNA reads, is lower.
* **A test that looks at replicates only calls too many skews on these data,** because all replicates share their barcodes. With the barcodes shuffled between the alleles, so that there is no skew at all, there are
  33% to 54% as many calls as in the real library with `v2`, 33% to 56% with the method of earlier releases, 21% to 54% with mpralm, and 24% to 64% with MPRAnalyze, although a stated false
  discovery rate (FDR) of 10% promises no more than a tenth.
* **The hold-out of `v2` says which of them to trust.** With the support of the barcodes it is 6% to 9%.
* **The hold-out is strict.** Of the calls without the support of the barcodes, at least 23% (OL26) to 36% (OL42) are real, too. With few barcodes per oligo it costs more.
* **Genetics agrees.** At the same activity, variants that are likely to be causal are twice as frequent as others among the calls with the support of the barcodes, 1.4 times as frequent among all calls of `v2`, and
  no more frequent among those without support (OL42).
* **MPRAsnakeflow matches and counts like MPRASuite.** In all of OL26, 99.99% of the barcodes that both assign get the same oligo, and all counts are equal.
* **With its default settings the activities differ**, because it leaves out every barcode without an RNA read in a replicate. Here that is most
  of them. The correlation with the activities of `v2` is 0.80 to 0.92, and 0.47 in GM12878. If all barcodes are kept, and the activities computed from the barcode counts, it is 0.995 or more.

## How mpralm and MPRAnalyze are run

`--mpralm` and `--mpranalyze` give both packages the oligos, variants, replicates and size factors of the model, with the counts added up in the way that each needs.
The scripts are `bin/mpralm.R` and `bin/mpranalyze.R`.

| | mpralm (mpra 1.32.0) | MPRAnalyze 1.28.0 |
| --- | --- | --- |
| counts | sums over the barcodes of an oligo | activity: the same sums. Skew: sums over 10 random groups of barcodes, or fewer, so that each has 10 or more |
| why | rounding after its normalisation turns 42% of the RNA counts above 0 of single barcodes into 0 | it leaves out counts of 0, and 58% of the RNA counts of single barcodes are 0; with every barcode on its own, a variant with 100 barcodes per allele takes a minute, one with 300 takes 45 |
| plasmid | replicates paired with the RNA replicates by number. Pooled plasmid would hide the noise of the plasmid, and more calls would be false | all replicates |
| depth | size factors of the model, so that an activity of 0 is that of most oligos. With total reads, 0 lies 1.5 (log2) above them in K562 | the same |
| activity | mean over the replicates, moderated t-test | `analyzeQuantification`, `testEmpirical` against the negative controls |
| skew | `corr_groups`, the replicate as block | `analyzeComparative`, plasmid `~ barcode`, RNA `~ allele`, `testLrt` |
| left out | oligos with fewer than 10 plasmid reads in a replicate | groups with reads in a single plasmid replicate |

The tests do not ask the same question, nor see the same noise:

| | active means | noise comes from |
| --- | --- | --- |
| MPRASuite `v2` | not the activity of most oligos, which is 0 | replicates; for the hold-out columns, the differences between barcodes |
| mpralm | the same | replicates |
| MPRAnalyze | outside the *spread* of the negative controls, which calls far fewer oligos | every count, as if each were independent of the others |

For skew, all three ask whether the two alleles differ.

## Where the answer is known

The barcodes of each oligo in OL26 were divided at random into two "alleles". Both have the same sequence, so there is no skew, except where RNA reads were
taken away from one of them: a known skew. In the same way, barcodes of inactive oligos were dealt out to new oligos, some of which were then made active. The noise stays that of
the experiment.

Share of the calls at a stated FDR of 10% that are false:

| | K562 | A549 | HepG2 | SK-N-SH | GM12878 |
| --- | --- | --- | --- | --- | --- |
| **allelic skew** | | | | | |
| `v2` | 30% | 23% | 18% | 26% | 26% |
| `v2`, supported by the barcodes | 6% | 6% | 6% | 6% | 6% |
| method of earlier releases | 34% | 26% | 22% | 31% | 31% |
| mpralm | 34% | 21% | 12% | 22% | 5% |
| MPRAnalyze | 22% | 18% | 21% | 22% | 45% |
| MPRAnalyze, `--mpranalyze_replicates summed` | 9% | 8% | 14% | 16% | 56% |
| **activity** | | | | | |
| `v2` | 21% | 16% | 18% | 19% | 15% |
| `v2`, supported by the barcodes | 7% | 7% | 6% | 6% | 7% |
| method of earlier releases | 19% | 8% | 7% | 10% | 2% |
| mpralm | 20% | 12% | 12% | 15% | 9% |
| MPRAnalyze | 15% | 15% | 12% | 15% | 13% |

*Supported by the barcodes* means the same FDR by the hold-out p-values, too, see [USAGE.md](USAGE.md#how-much-a-result-depends-on-single-barcodes). A fifth of the variants have a skew here, and a third of
the oligos are active. With fewer, a larger share of the calls would be false; the next section has the real library.

For activity, `v2` has more false calls than the method of earlier releases. That one took the plasmid to be as noisy as the RNA, which it is not. The errors were too large, and this
happened to make up for some of the noise of the barcodes.

The support costs few of the large skews. In four cell types, 75% to 85% of the true two-fold skews are called with it, against 80% to 90% without it, and 31% to 50% of the 1.4-fold ones, against
41% to 59%. In GM12878 it is 22% against 32%, and 4% against 10%.

A method that calls more also finds more. To compare them fairly, cut each list where 5% of it are false, and see how many of the true skews are in it:

| | K562 | A549 | HepG2 | SK-N-SH | GM12878 |
| --- | --- | --- | --- | --- | --- |
| `v2` | 8% | 10% | 45% | 5% | 14% |
| `v2`, supported by the barcodes | 60% | 58% | 51% | 51% | 22% |
| method of earlier releases | 9% | 18% | 45% | 13% | 16% |
| mpralm | 17% | 23% | 45% | 19% | 20% |
| MPRAnalyze | 57% | 58% | 54% | 53% | 32% |

So **here MPRAnalyze puts the variants in as good an order as `v2` with the support of the barcodes**, in GM12878 in a better one; only its p-values are too small. The tests from replicates put
variants with a single dominant barcode on top. For activity all methods find about the same, 88% to 97% of the true effects, and 58% to 69% in GM12878.
All get the size of the effects right: 0.93 to 1.00 of the planted skew, and the planted activity to within 1%.

**Why the p-values are too small.** Every allele has its own barcodes, and a barcode has an effect of its own on the RNA. All replicates come
from the same plasmid pool, so a barcode that is high by chance is high in all of them. The replicates then agree on a difference that has nothing to do with the
allele. `v2`, the method of earlier releases and mpralm see the replicates only. MPRAnalyze looks at barcodes, but takes the counts of one barcode in five replicates for five independent ones. In simulated
libraries without such lasting effects, mpralm and MPRAnalyze keep to the stated rate: 7% of the skews of mpralm are false, and 9% of those of MPRAnalyze; with them, 31% and 28%.
[COMPATIBILITY.md](COMPATIBILITY.md#variant-effects) has more evidence. The published comparisons that we know of do not test for
this: the simulation of [BCalm](https://doi.org/10.1186/s12859-025-06065-9) draws every count of a barcode independently, and that of
[mpralm](https://doi.org/10.1186/s12864-019-5556-x) works on sums over barcodes.

MPRAnalyze has a second reason: it assumes that plasmid and RNA vary equally. In GM12878 the RNA of a group of barcodes varies 20 times as much between replicates as its plasmid
(squared coefficient of variation, beyond what the number of reads explains), in K562 1.5 times. That is why so many of its calls in GM12878 are false.

`--mpranalyze_replicates summed` adds up the RNA replicates before the skew test, so that a barcode counts once. This takes care of the first reason but not of the second: it helps in four
cell types and harms in GM12878. It also finds less, in K562 34% instead of 64% of the skews of 0.5 (log2). The default is the usual way of running the package.

## Without any skew

How many calls would there be in the real library, if no variant had a skew? The barcodes of every variant were shuffled between its two alleles. This keeps the number of barcodes, the reads and the outliers,
and removes every skew. EmVars, that is, variants with a skew and an active allele, that are then as significant as those in the library, relative to the number of these, in brackets:

| | K562 | A549 | HepG2 | SK-N-SH | GM12878 |
| --- | --- | --- | --- | --- | --- |
| `v2` | 52% (5,182) | 49% (3,051) | 33% (3,072) | 46% (3,666) | 54% (647) |
| `v2`, supported by the barcodes | 6% (2,297) | 7% (1,231) | 8% (1,623) | 8% (1,629) | 9% (140) |
| method of earlier releases | 56% (5,746) | 51% (3,021) | 33% (3,072) | 49% (3,906) | 36% (406) |
| mpralm | 54% (5,270) | 49% (2,236) | 26% (1,804) | 46% (2,821) | 21% (148) |
| MPRAnalyze | 29% (2,387) | 29% (1,618) | 24% (1,439) | 31% (1,469) | 64% (763) |

These are upper limits for the share of false calls. They are higher than above, because in the real library fewer than a fifth of the variants have a skew that can be found.

A shorter list has fewer false calls with any method. If every method calls as many emVars as `v2` does with the support of the barcodes (for MPRAnalyze this is most of its list, because it calls few oligos active):

| | K562 | A549 | HepG2 | SK-N-SH | GM12878 |
| --- | --- | --- | --- | --- | --- |
| `v2` | 38% | 37% | 14% | 31% | 26% |
| `v2`, supported by the barcodes | 7% | 7% | 8% | 9% | 9% |
| method of earlier releases | 37% | 36% | 14% | 31% | 17% |
| mpralm | 45% | 45% | 22% | 39% | 21% |
| MPRAnalyze | 27% | 17% | 32% | 36% | 15% |

## OL26 as it is

| | K562 | A549 | HepG2 | SK-N-SH | GM12878 |
| --- | --- | --- | --- | --- | --- |
| **allelic skew**, called at an FDR of 10%: `v2` | 4,903 | 2,674 | 2,741 | 3,440 | 498 |
| of these, supported by the barcodes | 2,325 | 1,256 | 1,636 | 1,656 | 143 |
| mpralm | 5,263 | 1,978 | 1,482 | 2,579 | 47 |
| MPRAnalyze | 4,398 | 2,141 | 2,873 | 3,147 | 2,496 |
| correlation of the skews with those of `v2`: mpralm; MPRAnalyze | 1.00; 0.92 | 0.99; 0.91 | 0.95; 0.91 | 0.98; 0.89 | 0.87; 0.78 |
| **activity**, called at an FDR of 1%: `v2` | 30,910 | 21,233 | 27,064 | 29,156 | 5,213 |
| of these, supported by the barcodes | 26,048 | 18,012 | 23,271 | 24,810 | 3,975 |
| mpralm | 29,238 | 17,495 | 22,629 | 25,878 | 1,961 |
| MPRAnalyze | 9,503 | 7,873 | 6,648 | 6,622 | 3,786 |
| correlation of the activities with those of `v2`: mpralm; MPRAnalyze | 1.00; 1.00 | 1.00; 0.99 | 0.99; 0.99 | 1.00; 0.99 | 0.91; 0.92 |

Every number on this page was measured before version 2 asked an active oligo to reach two-fold as well as the cutoff (`--activity_fold`, default 1). They are therefore the counts with
`--activity_fold 0`, and with the default both the activity counts and the emVar counts of `v2` are smaller — [STATISTICS.md](STATISTICS.md#activity) has what the floor costs and buys. The
comparison itself is unaffected, because the floor is applied to every method alike in the comparison tables.

An *emVar* is a variant with a significant skew of which at least one allele is active, both by the tests of the method itself. The FDR of the skew is then that among the variants
with an active allele, as in `Skew_logFDR_act`:

![Left: emVars called by each method in five cell types of OL26. In all cell types together, v2 calls 15,618, of which the barcodes support 6,920; the method of earlier releases 16,151 and 6,703,
mpralm 12,279 and 6,076, MPRAnalyze 7,676 and 4,245. Right: the share of them that would be there without any skew, as in the table above](images/emvars_OL26.png)

But for GM12878, MPRAnalyze has the fewest emVars although it calls many skews, because its test for activity is a different one, see above. In every cell type, the methods differ less in the emVars that
the barcodes support than in the others.

What is true is not known here, but most variants of OL26 were tested in three sequence windows, each with oligos and barcodes of its own. A real skew should usually have the same
direction in the other windows. Of the variants that no method calls, 51% to 54% have, not much more than by chance. Of the called ones (in brackets: of as many variants from
the top of each list as `v2` calls with the support of the barcodes):

| | K562 | A549 | HepG2 | SK-N-SH | GM12878 |
| --- | --- | --- | --- | --- | --- |
| `v2` | 71% (78%) | 73% (80%) | 79% (86%) | 74% (80%) | 66% (86%) |
| `v2`, supported by the barcodes | 88% | 89% | 87% | 89% | 92% |
| method of earlier releases | 70% (79%) | 72% (80%) | 77% (85%) | 73% (80%) | 64% (83%) |
| mpralm | 69% (75%) | 73% (77%) | 82% (81%) | 74% (77%) | 91% (81%) |
| MPRAnalyze | 76% (87%) | 79% (88%) | 78% (85%) | 77% (87%) | 56% (80%) |

This matters, because the hold-out looks for just the noise that the libraries with planted effects have. Here nothing is planted, and nothing is assumed about barcodes. The result is the same: calls that the
barcodes support repeat most often, and at equal numbers those of MPRAnalyze repeat nearly as often. Only in GM12878, with 143 calls that the barcodes support, they do not.

## What genetics says about the calls

OL41 and OL42 hold variants that change the expression of a gene in a human tissue (GTEx). Fine-mapping gives for each the probability that it is the cause (PIP). The variants with a high PIP should be
emVars more often than those with a low one, and their skews should have the direction of the effect on the gene. Three cell types of each library, HepG2, SK-N-SH and HCT116, all together; OL41 | OL42:

| | emVars | there without any skew | the same in lists of equal length | how much more often called with a PIP of 0.9 or more than below 0.01, at the same activity | direction of the known effect |
| --- | --- | --- | --- | --- | --- |
| `v2` | 38,703 \| 44,991 | 52% \| 38% | 22% \| 17% | 1.33 \| 1.39 | 59% \| 65% |
| `v2`, supported by the barcodes | 9,814 \| 20,731 | **6% \| 7%** | **6% \| 7%** | **1.73 \| 1.97** | **64% \| 73%** |
| `v2`, not supported by the barcodes | 28,889 \| 24,260 | 67% \| 64% | | 1.19 \| 1.02 | 57% \| 61% |
| method of earlier releases | 38,391 \| 44,322 | 53% \| 38% | 23% \| 17% | 1.30 \| 1.41 | 59% \| 66% |
| mpralm | 24,910 \| 26,718 | 43% \| 28% | 26% \| 24% | 1.45 \| 1.83 | 60% \| 69% |
| MPRAnalyze | 15,529 \| 25,401 | 37% \| 26% | 20% \| 17% | 1.55 \| 1.63 | 63% \| 70% |

![OL42, for each method: how much more often it calls variants with a PIP of 0.9 or more than those below 0.01, at the same activity, with intervals, and the same for shuffled barcodes, which is close to 1; and the
share of the skews with the direction of the known effect, as called and in lists of equal length](images/genetics_OL42.png)

* **The calls that the barcodes support are the better ones.** By every measure, they are at least level with those of any other method, and far better than those without support. Of the variants that are active but called by no method, 52% and 54% have the direction of the known effect.
* **At the same activity.** Causal variants are more often in active elements: in OL42, 49% of those with a high PIP have an allele with at least twofold activity in one of the cell types, against 30% of those with a low one.
  Active elements have more calls, right or wrong. Without taking this into account the ratios are higher, in OL42 3.4 for the supported calls and 3.2 for MPRAnalyze, whose test calls only strong oligos active.
  With the barcodes shuffled, so that every call is wrong, they are 0.8 to 1.1 at the same activity.
* **The support also gives the better order.** In lists of equal length, 17% to 26% of the calls of the other tests would be there without any skew, instead of 6% and 7%. In the direction of the effect, lists of equal length do not differ.
* **The support is strict: it costs true skews.** At least a third of the calls without it are real in both libraries, and at least 23% in OL26. These are the calls beyond those that shuffled barcodes explain. Asking for the support
  loses half of the real emVars in OL41, which has a median of 51 barcodes per oligo, a third in OL42 with 123, and a quarter in OL26 with 244.

The K562 experiment with both libraries together gives the same picture: 1.77 for supported calls, 1.48 for MPRAnalyze, 1.36 for mpralm, 1.31 for the method of earlier releases, 1.29 for `v2`, and 1.05 for calls without support. It is not in
the table, because its counts had to be completed with reads that the table in ENCODE lacks, see [COMPATIBILITY.md](COMPATIBILITY.md#ol41-and-ol42).

In OL26, the same can be asked with PIPs for type 2 diabetes ([Mahajan et al.](https://doi.org/10.1038/s41588-018-0241-6)). It has few such variants. With a PIP of 0.5 or more (103 variants) the ratios at the same activity are
1.50 (1.02 to 2.00) for supported calls, 1.2 to 1.3 for all other methods, and 0.93 for calls without support. With a PIP of 0.1 or more (689 variants) no method stands out, 1.11 to 1.16.

## MPRAsnakeflow

Version 0.7.2, with two settings (`tests/comparison/snakeflow.py`):

| | `igvf` | `comparable` |
| --- | --- | --- |
| what it is | the defaults, with which IGVF made the counts of all 18 released experiments and 9 of their 14 dictionaries | as close to `v2` as the options allow |
| barcode | exactly 20 bases before the linker | the first 20 bases, as in the tag reads |
| overlap of the read pair | 20 bases or more, up to 10% mismatches | 10 or more, up to 25% |
| alignment | bbmap, MAPQ 30 | also at most ten errors, none over ten bases |
| reads per barcode | 3 or more, 75% of them on one oligo | 1 or more, 51% |
| counts | only barcodes with a plasmid and an RNA read in the replicate | all barcodes, but 1 is added to every count |
| barcodes per oligo | 10 or more | 1 or more |
| plasmid replicates | added up, and used for every RNA replicate, as in their example with this construct | the same |
| p-values | none in MPRAsnakeflow. IGVF adds [BCalm](https://doi.org/10.1186/s12859-025-06065-9): mpralm with every barcode in every replicate as an observation | none |

All of OL26, from the reads. MPRASuite is `v2` of 24 December 2026. Since then it aligns [the whole linker](USAGE.md#the-linkers) and accepts more reads of a [similar second oligo](USAGE.md#barcodes-with-a-second-oligo),
which adds 0.5% to its barcodes; the numbers below would hardly change:

| | `igvf` | `comparable` |
| --- | --- | --- |
| barcodes with an oligo; MPRASuite has 20,098,778 | 15,735,609 | 19,966,242 |
| in both | 14,962,600 | 19,699,386 |
| of these, with another oligo | 1,028 | 838 |
| barcodes per oligo, median; MPRASuite has 349 | 276 | 348 |
| counts of these barcodes in plasmid and RNA | all equal | all equal |
| left out, of the barcodes with reads in a replicate | 57% to 93% | none |
| **activity**: correlation with `v2` in K562, A549, HepG2, SK-N-SH, GM12878 | 0.92, 0.85, 0.84, 0.80, 0.47 | 0.96, 0.96, 0.97, 0.95, 0.81 |
| size of the effects, relative to `v2` | 0.71, 0.70, 0.52, 0.57, 0.55 | 0.73, 0.80, 0.77, 0.74, 0.63 |
| correlation if both are computed in the same way from the barcode counts | 0.97 to 0.99 | 0.995 to 0.999 |
| **skew**: correlation with `v2` | 0.86, 0.81, 0.75, 0.73, 0.61 | 0.82, 0.86, 0.85, 0.83, 0.82 |
| size of the effects, relative to `v2` | 0.90, 0.89, 0.72, 0.80, 0.88 | 0.56, 0.60, 0.58, 0.54, 0.40 |
| correlation if both are computed in the same way from the barcode counts | 0.92 to 0.93 | 0.98 to 0.99 |

Of the barcodes that only MPRASuite has with the setting `igvf`, 85% have one or two reads, and that setting asks for three. Most of the others have a barcode that is not exactly 20 bases long, or read pairs
that do not merge with at most 10% mismatches in an overlap of 28 bases. The barcodes that only `igvf` has are mostly molecules with more than 5% errors, which MPRASuite leaves out.

**Barcodes without RNA reads.** In a replicate of OL26, 53% to 96% of the barcodes with plasmid reads have no RNA read. By default MPRAsnakeflow leaves them out, with their plasmid reads.
A weak oligo loses more barcodes than a strong one, so that it looks stronger, and all activities move together. The rule does little harm if every barcode has many
reads. If not, set `min_dna_counts` and `min_rna_counts` to 0. Then 1 is added to every barcode in the table of oligos, which shrinks the effects as well.
Sums from the barcode table have neither problem: they agree with MPRASuite.

**The statistics of IGVF** start from the same table, and so inherit the rule. On the libraries with a known answer (3,000 variants), they called 694 skews in K562 and 659 in HepG2 at
an FDR of 10%, of which 39% and 27% were false, and gave 0.45 and 0.87 of the true size of the effects. All of OL26, where each table takes three (GM12878) to nine and a half hours:

| | K562 | A549 | HepG2 | SK-N-SH | GM12878 |
| --- | --- | --- | --- | --- | --- |
| **active** oligos at an FDR of 1%, IGVF | 2,953 | 1,394 | 1,211 | 1,200 | 31 |
| the same question, with the estimates of `v2` | 4,532 | 4,584 | 4,601 | 4,389 | 1,604 |
| positive controls among them, IGVF and `v2` | 70%, 73% | 69%, 85% | 68%, 73% | 68%, 75% | 0%, 82% |
| **skews** at an FDR of 10%, IGVF | 4,773 | 2,323 | 2,149 | 1,724 | 70 |
| `v2`, in brackets those that the barcodes support | 4,899 (2,322) | 2,673 (1,256) | 2,737 (1,634) | 3,436 (1,654) | 498 (143) |
| in both, in brackets those that the barcodes support | 2,366 (1,754) | 1,052 (806) | 982 (831) | 910 (729) | 23 (22) |
| correlation of the skews with `v2` | 0.58 | 0.48 | 0.43 | 0.44 | 0.33 |

Active means something else there: significantly above the 97.5th percentile of the negative controls, where `v2` compares with most oligos and calls 5,119 (GM12878) to 30,311 (K562). With the same question,
nearly all active oligos of IGVF (97% or more) are also active in `v2`, which finds 1.5 to 4 times as many, and 52 times as many in GM12878, the cell type with the fewest RNA reads.

OL31 can tell whose skews are right: it has 1,170 of the pairs of OL26 with other barcodes. In active elements, the skews of IGVF correlate with those of OL31 at 0.89, those of `v2` at 0.95, and their
error is 0.37 instead of 0.21 (log2). Of the called skews, 83% have the same direction in OL31 (`v2` 84%, supported by the barcodes 96%). As a false call has it in half of the cases, about a third of the calls are
false, in `v2` as well, and less than a tenth of the supported ones. The direction of the effect on expression is also seen less clearly (58% against 64%, where 50% is chance).

## Which to use

* For a list of variants to follow up, the calls of `v2` that the barcodes support: `Skew_logFDR_act` and `Skew_logFDR_holdout` of at least 1.
* To compare with published results of mpralm or MPRAnalyze, run them with the options above, and look at the effects first. If a variant is significant in one method
  only, look at its barcodes.
* Counts of MPRAsnakeflow and MPRASuite can be used for each other, if all barcodes are kept.
* When the size of an effect matters — comparing two libraries, or measuring how much a variant does rather than whether it does anything —
  `--barcode_model` is the option worth its cost: a fifth to a quarter less error on skews in active elements, and p-values calibrated on the
  dataset. It does not put functional variants in a better order, so for ranking alone it is not worth the CPU hours.
  [STATISTICS.md](STATISTICS.md#the-barcode-model) has the model, the measurements and the assumptions that can break it.

All of this comes from plasmid libraries. Lentiviral ones, with more reads per barcode and DNA from the same cells, were not tried.
