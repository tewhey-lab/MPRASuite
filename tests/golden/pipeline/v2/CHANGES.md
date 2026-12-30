## 2026-12-23 First results of the v2 preset

Reviewed against the simulated truth next to each input.

* match: what becomes of the barcodes that belong to one oligo, with the development version of November 2025 in brackets

  | library | barcodes | right oligo | wrong oligo | unresolved | absent |
  | --- | ---: | ---: | ---: | ---: | ---: |
  | plain | 2062 | 1939 (1916) | 3 (4) | 95 (112) | 25 (30) |
  | satmut | 1690 | 1536 (1525) | 3 (28) | 130 (110) | 21 (27) |

  The wrong ones come from chimeric reads, or from errors that make a sequence look like another oligo. Unresolved barcodes have
  chimeric reads, or errors that leave two oligos equally likely. Absent ones have a sequencing error in the barcode itself, or no
  oligo of acceptable length.
* count: identical to an independent recount of the reads.
* model: the slope of the fold changes against the simulated ones is 0.99 to 1.01, their standard errors are right to 30%, 746 of
  759 active oligos and none of 573 inactive ones are called active. `satmut` is normalised by its negative controls
  (`--method ssn`), because most of its oligos are active.

## 2026-12-23 match: a gap costs 5 plus its length, so that one long gap is preferred to several separate errors, and reads that no oligo fits well are listed as undecided (*) if several fit equally. No barcode changes between right, wrong and unresolved against the simulated truth. model: variants on alternative haplotypes are tested; the .bed file has coordinates.

based on commit 6787048

* match/plain/SIM.merged.match.enh.mapped.barcode.ct.parsed.gz: oligos differs for 33 barcodes: ACAACCGGTTCAGAATATCC, ACAGGGTAGGAAATTAAACG, ACCGGCCCCGCTTCTGTTTG, ...; counts differs for 4 barcodes: AGTCAGAGCGCATAGGCGTG, GCCTCCCTTCTGAGCGTGTG, GCTAGTTAAATAGCATTAGG, ...
* match/satmut/SIM.merged.match.enh.mapped.barcode.ct.parsed.gz: oligos differs for 29 barcodes: AAGTAACTTGTAAAAGCACT, AATCCGTGCCGTACTGCTGA, ACACCTTATTCATATAGACT, ...
* model/*/results/*.bed.gz: other columns: `#chr`, `start` and `stop` have values, `minus-log10pval` and `minus-log10fdr` got their right names

## 2026-12-23 model: errors that hold

* Allelic skew: both alleles of a sample have the same sequencing depth, and plasmid and RNA are fitted separately, each with its
  own dispersion.
* Errors and p-values are those of the less certain of two views: the variation between replicates (normal distribution), and that
  between the barcodes of an oligo (leaving out one at a time, Student's t with degrees of freedom from the numbers of barcodes).
  *Replaced by "one test for every oligo and variant" on 2026-12-24, see below.*
* The skew is the difference of the two activities, for the paired model too.
* No fold change without reads in both plasmid and RNA. All variants are listed, NA (not 0) if they could not be tested.
* p-values below 1e-300 have exact scores.

Fold changes and skews stay as they were, except for sequencing depth. The errors change for a quarter of the oligos. Reviewed
against the simulated activities: slope 0.99 to 1.01; the deviation of the skew from the truth, in units of its error, has a
standard deviation of 0.94 to 1.01; none of 418 comparisons without skew is called at an FDR of 10%.

## 2026-12-23 match: the oligo starts after the AGTG closest to its place, with one error at most

Before, it was the first one, and with an error in AGTG any four bases from A to G. One read in twenty with such an error lost up to
four bases. One barcode of each library gets an alignment without the missing bases; no assignment changes.

## 2026-12-24 match: wrong bases at the end of a read count once in the error. They counted twice, as clipped from the read and as missing from the oligo, so that a chimeric read could have an error above 1. No barcode changes between right, wrong and unresolved.

based on commit 6787048

* match/plain/SIM.merged.match.enh.mapped.barcode.ct.parsed.gz: error differs for 21 barcodes: AAATGGGATAACGCTTGGAG, AAGTTGTACTGTCCGCCACT, ACAACCGGTTCAGAATATCC, ...
* match/satmut/SIM.merged.match.enh.mapped.barcode.ct.parsed.gz: error differs for 8 barcodes: ACACCTTATTCATATAGACT, CCTCCTCTGATGACATAAAG, CGGACCGTACGGCACAGGCA, ...; oligos differs for 1 barcodes: GTAGACTTGCTCCGAGGAGT

## 2026-12-24 model: alleles paired by default, one test for every oligo and variant, hold-out columns

* The alleles are compared within each replicate by default. The file is now called `..._emVAR_glm_paired_...`.
* Errors and p-values of all oligos and variants come from the replicates, never from the barcodes. How much a result depends on single
  barcodes is in columns of its own: `log2FoldChange_holdout`, `lfcSE_holdout`, `pvalue_holdout`, `padj_holdout`, and `Log2Skew_holdout`,
  `Skew_SE_holdout`, `Skew_logP_holdout`, `Skew_logFDR_holdout`.
* The activity comes from separate fits of plasmid and RNA, each with its own dispersion, as the skew already did. This also gives the zero point, which
  moves by 0.001 in `plain` and 0.01 in `satmut`.

Reviewed against the simulated activities: slope 0.99 to 1.01. The deviation of the skew from the truth, in units of its error, has a standard
deviation of 0.95 to 1.07. Of 150 comparisons without skew, two are called at an FDR of 10%, one of them with the support of its barcodes.
## 2026-12-26 find the linker by all of its bases, and the end of the oligo by the whole end linker. Real reads with a damaged linker are kept; nothing else changes

based on commit 6787048

* match/plain/SIM.merged.match.enh.mapped.barcode.ct.hist.gz: 4 lines differ, first '23\t5' became '23\t4'
* match/plain/SIM.merged.match.enh.mapped.barcode.ct.parsed.gz: reads differs for 2 barcodes: AAGGTCGAGTCCGATGGGAT, GCCCACTTGCTGTTAAGCGG; counts differs for 2 barcodes: AAGGTCGAGTCCGATGGGAT, GCCCACTTGCTGTTAAGCGG
* match/plain/SIM.merged.match.enh.mapped.barcode.ct.plothist.gz: 2 lines differ, first '13:70669513:NA:NA\t7\t46' became '13:70669513:NA:NA\t7\t47'
* match/satmut/SIM.merged.match.enh.mapped.barcode.ct.hist.gz: 2 lines differ, first '17\t6' became '17\t5'
* match/satmut/SIM.merged.match.enh.mapped.barcode.ct.parsed.gz: reads differs for 1 barcodes: CCCTACATCGGACACTTTAT; counts differs for 1 barcodes: CCCTACATCGGACACTTTAT
* match/satmut/SIM.merged.match.enh.mapped.barcode.ct.plothist.gz: 1 lines differ, first '15:87866158:C:CA:A:wL\t8\t30' became '15:87866158:C:CA:A:wL\t8\t31'

## 2026-12-28 a second oligo that is similar to the main one may have up to 30% of its reads if not both match perfectly, in all libraries. In saturation mutagenesis it was 50%

based on commit 6787048

* match/plain/SIM.merged.match.enh.mapped.barcode.ct.parsed.gz: flag differs for 1 barcodes: ATGTATGATCCGATCCATAT; oligos differs for 1 barcodes: ATGTATGATCCGATCCATAT
* match/plain/SIM.merged.match.enh.mapped.barcode.ct.plothist.gz: 1 lines differ, first '(2:175982994:G:T:R:wL;2:175983094:C:G:R:wR)\t7\t49' became '(2:175982994:G:T:R:wL;2:175983094:C:G:R:wR)\t8\t56'
* match/satmut/SIM.merged.match.enh.mapped.barcode.ct.parsed.gz: flag differs for 4 barcodes: AACGTTCATCACGTTTAAGT, CACATCGGGCAACTCTTGAC, GACCTTGTCATGCGTAGGGT, ...; oligos differs for 4 barcodes: AACGTTCATCACGTTTAAGT, CACATCGGGCAACTCTTGAC, GACCTTGTCATGCGTAGGGT, ...
* match/satmut/SIM.merged.match.enh.mapped.barcode.ct.plothist.gz: 4 lines differ, first '9:16017829:G:C:A:wC:mT120A\t13\t53' became '9:16017829:G:C:A:wC:mT120A\t12\t49'

## 2026-12-29 Fix bed_table dropping oligos with ref_allele = NA

based on commit b4cd681

* model/plain/results/SIM_HepG2_20000101.bed.gz: 28 rows only in actual: 1:38562427:NA:NA, 1:116560135:NA:NA, 10:199895447:NA:NA, ...
* model/plain/results/SIM_K562_20000101.bed.gz: 28 rows only in actual: 1:38562427:NA:NA, 1:116560135:NA:NA, 10:199895447:NA:NA, ...
* model/satmut/results/SIM_HepG2_20000101.bed.gz: 28 rows only in actual: 10:31621397:NA:NA, 10:32196642:NA:NA, 10:71290543:NA:NA, ...
* model/satmut/results/SIM_K562_20000101.bed.gz: 28 rows only in actual: 10:31621397:NA:NA, 10:32196642:NA:NA, 10:71290543:NA:NA, ...

## 2026-12-30 an allele must reach two-fold activity as well as the cutoff to count as active (--activity-fold, default 1), so fewer pairs enter Skew_logFDR_act, the FDR among the variants with an active allele. Only that column moves. With the p-value alone, 0.4% to 55% of the negative controls of 14 real datasets are active; with the floor, 0.0% to 6.1%, while positive controls fall from a median of 88% to 80%. On this simulated library the floor raises the precision of the calls from 0.75 to 0.83 in K562 and from 0.86 to 0.92 in HepG2, and costs 2 and 1 true calls

based on commit f458fee

* model/plain/results/SIM_HepG2_emVAR_glm_paired_20000101.out.gz: Skew_logFDR_act: 56 of 61 values differ by more than 1e-09, at most by 0.36: 9:42132578:G:T:R:wC, 8:118380236:T:C:R:wR, 6:64653095:A:G:R:wL, ...; Skew_logFDR_act: 16 values are missing or not finite in one file only: 1:177439452:TG:T:R:wC, 1:177439452:TG:T:R:wR, 1:70308020:A:T:R:wC, ...; Skew_logFDR_act at FDR 0.05: 2 calls changed: 13:191837554:C:G:R:wC, 9:44016201:T:C:R:wC; Skew_logFDR_act at FDR 0.1: 2 calls changed: 13:191837554:C:G:R:wC, 2:138836536:C:A:R:wR
* model/plain/results/SIM_HepG2_emVAR_ttest_20000101.out.gz: Skew_logFDR_act: 56 of 57 values differ by more than 1e-09, at most by 0.13: 9:42132578:G:T:R:wL, 6:115885204:AAGA:A:R:wC, 9:42132578:G:T:R:wC, ...; Skew_logFDR_act: 16 values are missing or not finite in one file only: 1:177439452:TG:T:R:wC, 1:177439452:TG:T:R:wR, 1:70308020:A:T:R:wC, ...; Skew_logFDR_act at FDR 0.05: 1 calls changed: 13:191837554:C:G:R:wC; Skew_logFDR_act at FDR 0.1: 3 calls changed: 12:168454196:C:G:R:wC, 12:189369411:C:A:R:wR, 13:191837554:C:G:R:wC
* model/plain/results/SIM_K562_emVAR_glm_paired_20000101.out.gz: Skew_logFDR_act: 58 of 61 values differ by more than 1e-09, at most by 0.85: 6:64653195:T:C:R:wR, 6:64653095:A:G:R:wR, 5:141604697:C:T:R:wC, ...; Skew_logFDR_act: 21 values are missing or not finite in one file only: 1:177439452:TG:T:R:wC, 1:177439452:TG:T:R:wR, 13:168245736:T:A:R:wL, ...; Skew_logFDR_act at FDR 0.05: 2 calls changed: 13:191837554:C:G:R:wL, 13:191837554:C:G:R:wR; Skew_logFDR_act at FDR 0.1: 4 calls changed: 13:168245736:T:A:R:wL, 13:168245836:T:G:R:wR, 13:191837554:C:G:R:wL, ...
* model/plain/results/SIM_K562_emVAR_ttest_20000101.out.gz: Skew_logFDR_act: 57 of 57 values differ by more than 1e-09, at most by 0.24: 6:64653095:A:G:R:wR, 6:187951948:G:A:R:wR, 5:141604697:C:T:R:wC, ...; Skew_logFDR_act: 20 values are missing or not finite in one file only: 1:177439452:TG:T:R:wC, 1:177439452:TG:T:R:wR, 13:168245736:T:A:R:wL, ...; Skew_logFDR_act at FDR 0.05: 1 calls changed: 13:168245836:T:G:R:wR; Skew_logFDR_act at FDR 0.1: 3 calls changed: 13:168245836:T:G:R:wR, 13:191837554:C:G:R:wL, 13:191837554:C:G:R:wR
* model/satmut/results/SIM_HepG2_emVAR_glm_paired_20000101.out.gz: Skew_logFDR_act: 17 of 20 values differ by more than 1e-09, at most by 0.083: 19:128608885:T:C:R:wC, 3:28280622:T:A:R:wL, 3:28280522:A:C:R:wR, ...; Skew_logFDR_act: 2 values are missing or not finite in one file only: 2:155183106:A:C:R:wL, 4:165825779:A:G:R:wC; Skew_logFDR_act at FDR 0.05: 1 calls changed: 4:165825779:A:G:R:wC; Skew_logFDR_act at FDR 0.1: 1 calls changed: 4:165825779:A:G:R:wC
* model/satmut/results/SIM_HepG2_emVAR_ttest_20000101.out.gz: Skew_logFDR_act: 19 of 20 values differ by more than 1e-09, at most by 0.088: 2:162070302:A:G:R:wC, 9:109188046:AGGC:A:R:wC, 22:147912765:T:G:R:wC, ...; Skew_logFDR_act: 2 values are missing or not finite in one file only: 2:155183106:A:C:R:wL, 4:165825779:A:G:R:wC
* model/satmut/results/SIM_K562_emVAR_glm_paired_20000101.out.gz: Skew_logFDR_act: 16 of 18 values differ by more than 1e-09, at most by 0.13: 3:28280522:A:C:R:wC, 19:128608885:T:C:R:wC, 19:128608985:A:C:R:wC, ...; Skew_logFDR_act: 4 values are missing or not finite in one file only: 19:128608885:T:C:R:wR, 2:155183006:G:C:R:wR, 2:162070302:A:G:R:wC, ...; Skew_logFDR_act at FDR 0.1: 1 calls changed: 2:155183006:G:C:R:wR
* model/satmut/results/SIM_K562_emVAR_ttest_20000101.out.gz: Skew_logFDR_act: 12 of 18 values differ by more than 1e-09, at most by 0.089: 3:28280522:A:C:R:wR, 3:28280522:A:C:R:wC, 3:28280622:T:C:R:wR, ...; Skew_logFDR_act: 4 values are missing or not finite in one file only: 19:128608885:T:C:R:wR, 2:155183006:G:C:R:wR, 2:162070302:A:G:R:wC, ...; Skew_logFDR_act at FDR 0.05: 2 calls changed: 3:8211882:GGC:G:R:wC, 9:109188046:AGGC:A:R:wR

