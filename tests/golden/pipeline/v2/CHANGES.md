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

* model/plain/results/SIM_HepG2_20000101.bed.gz: 28 rows only in actual: chr1, chr1, chr10, ...; id differs in 224 rows: chr1, chr1, chr1, ...; project differs in 26 rows: chr1, chr1, chr12, ...; start: 73 of 398 values differ by more than 1e-09, at most by 0.91: chr15, chr5, chr18, ...; stop: 73 of 398 values differ by more than 1e-09, at most by 0.91: chr15, chr5, chr18, ...; log2fc: 212 of 382 values differ by more than 1e-09, at most by 2: chr19, chr12, chr15, ...; log2fc: 12 values are missing or not finite in one file only: chr15, chr15, chr6, ...; input-count: 212 of 382 values differ by more than 1e-09, at most by 0.97: chr18, chr18, chr1, ...; input-count: 12 values are missing or not finite in one file only: chr15, chr15, chr6, ...; output-count: 212 of 382 values differ by more than 1e-09, at most by 0.97: chr6, chr19, chr4, ...; output-count: 12 values are missing or not finite in one file only: chr15, chr15, chr6, ...; minus-log10pval: 212 of 382 values differ by more than 1e-09, at most by 1: chr15, chr5, chr19, ...; minus-log10pval: 12 values are missing or not finite in one file only: chr15, chr15, chr6, ...; minus-log10fdr: 212 of 382 values differ by more than 1e-09, at most by 1: chr5, chr15, chr5, ...; minus-log10fdr: 12 values are missing or not finite in one file only: chr15, chr15, chr6, ...; lfc-se: 212 of 382 values differ by more than 1e-09, at most by 0.74: chr18, chr18, chr6, ...; lfc-se: 12 values are missing or not finite in one file only: chr15, chr15, chr6, ...
* model/plain/results/SIM_K562_20000101.bed.gz: 28 rows only in actual: chr1, chr1, chr10, ...; id differs in 224 rows: chr1, chr1, chr1, ...; project differs in 26 rows: chr1, chr1, chr12, ...; start: 73 of 398 values differ by more than 1e-09, at most by 0.91: chr15, chr5, chr18, ...; stop: 73 of 398 values differ by more than 1e-09, at most by 0.91: chr15, chr5, chr18, ...; log2fc: 212 of 382 values differ by more than 1e-09, at most by 2: chr13, chr15, chr18, ...; log2fc: 12 values are missing or not finite in one file only: chr15, chr15, chr6, ...; input-count: 212 of 382 values differ by more than 1e-09, at most by 0.97: chr18, chr18, chr1, ...; input-count: 12 values are missing or not finite in one file only: chr15, chr15, chr6, ...; output-count: 212 of 382 values differ by more than 1e-09, at most by 0.99: chr1, chr4, chr6, ...; output-count: 12 values are missing or not finite in one file only: chr15, chr15, chr6, ...; minus-log10pval: 212 of 382 values differ by more than 1e-09, at most by 1: chr15, chr1, chr12, ...; minus-log10pval: 12 values are missing or not finite in one file only: chr15, chr15, chr6, ...; minus-log10fdr: 211 of 382 values differ by more than 1e-09, at most by 1: chr12, chr1, chr15, ...; minus-log10fdr: 12 values are missing or not finite in one file only: chr15, chr15, chr6, ...; lfc-se: 212 of 382 values differ by more than 1e-09, at most by 0.77: chr5, chr5, chr18, ...; lfc-se: 12 values are missing or not finite in one file only: chr15, chr15, chr6, ...
* model/satmut/results/SIM_HepG2_20000101.bed.gz: 28 rows only in actual: chr10, chr10, chr10, ...; id differs in 76 rows: chr17, chr17, chr19, ...; project differs in 13 rows: chr17, chr19, chr19, ...; start: 25 of 122 values differ by more than 1e-09, at most by 0.62: chr5, chr4, chr19, ...; stop: 25 of 122 values differ by more than 1e-09, at most by 0.62: chr5, chr4, chr19, ...; log2fc: 64 of 110 values differ by more than 1e-09, at most by 1.8: chr19, chr5, chr19, ...; log2fc: 11 values are missing or not finite in one file only: chr19, chr19, chr19, ...; input-count: 68 of 115 values differ by more than 1e-09, at most by 1: chr5, chr5, chr5, ...; input-count: 7 values are missing or not finite in one file only: chr19, chr19, chr19, ...; output-count: 69 of 115 values differ by more than 1e-09, at most by 0.99: chr22, chr22, chr17, ...; output-count: 7 values are missing or not finite in one file only: chr19, chr19, chr19, ...; minus-log10pval: 64 of 110 values differ by more than 1e-09, at most by 1: chr22, chr5, chr2, ...; minus-log10pval: 11 values are missing or not finite in one file only: chr19, chr19, chr19, ...; minus-log10fdr: 64 of 110 values differ by more than 1e-09, at most by 1: chr22, chr2, chr5, ...; minus-log10fdr: 11 values are missing or not finite in one file only: chr19, chr19, chr19, ...; lfc-se: 64 of 110 values differ by more than 1e-09, at most by 0.87: chr22, chr19, chr19, ...; lfc-se: 11 values are missing or not finite in one file only: chr19, chr19, chr19, ...
* model/satmut/results/SIM_K562_20000101.bed.gz: 28 rows only in actual: chr10, chr10, chr10, ...; id differs in 76 rows: chr17, chr17, chr19, ...; project differs in 13 rows: chr17, chr19, chr19, ...; start: 25 of 122 values differ by more than 1e-09, at most by 0.62: chr5, chr4, chr19, ...; stop: 25 of 122 values differ by more than 1e-09, at most by 0.62: chr5, chr4, chr19, ...; log2fc: 64 of 110 values differ by more than 1e-09, at most by 1.9: chr5, chr2, chr4, ...; log2fc: 11 values are missing or not finite in one file only: chr19, chr19, chr19, ...; input-count: 68 of 115 values differ by more than 1e-09, at most by 1: chr5, chr5, chr5, ...; input-count: 7 values are missing or not finite in one file only: chr19, chr19, chr19, ...; output-count: 69 of 115 values differ by more than 1e-09, at most by 1: chr22, chr22, chr17, ...; output-count: 7 values are missing or not finite in one file only: chr19, chr19, chr19, ...; minus-log10pval: 64 of 110 values differ by more than 1e-09, at most by 1: chr17, chr22, chr9, ...; minus-log10pval: 11 values are missing or not finite in one file only: chr19, chr19, chr19, ...; minus-log10fdr: 64 of 110 values differ by more than 1e-09, at most by 1: chr17, chr22, chr9, ...; minus-log10fdr: 11 values are missing or not finite in one file only: chr19, chr19, chr19, ...; lfc-se: 64 of 110 values differ by more than 1e-09, at most by 0.74: chr22, chr19, chr19, ...; lfc-se: 11 values are missing or not finite in one file only: chr19, chr19, chr19, ...

