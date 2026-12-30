# The statistical tests

Where every p-value, error and FDR in the output tables comes from: the model behind it, what its null hypothesis actually says,
which rows it is adjusted over, and what it can and cannot see. The last two sections do the same for
[mpralm](https://bioconductor.org/packages/mpra) and [MPRAnalyze](https://bioconductor.org/packages/MPRAnalyze), which the pipeline can
run on the same counts with `--mpralm` and `--mpranalyze`.

[METHODS.md](METHODS.md) has the benchmarks — which method calls what, and how much of it is real. This file is about the tests
themselves. [USAGE.md](USAGE.md#activity) lists the columns, [NUMERICS.md](NUMERICS.md) how the engine reproduces DESeq2 to the last digit,
and [COMPATIBILITY.md](COMPATIBILITY.md) what each preset of an earlier release changes.

## Contents

* [What is being tested](#what-is-being-tested)
* [Before any test: depth and normalisation](#before-any-test-depth-and-normalisation)
* [Dispersion](#dispersion)
* [Activity](#activity)
* [Activity, the method of earlier releases](#activity-the-method-of-earlier-releases)
* [Variant effect: the negative binomial GLM](#variant-effect-the-negative-binomial-glm)
* [Variant effect: the paired t-test](#variant-effect-the-paired-t-test)
* [Variant effect, the method of earlier releases](#variant-effect-the-method-of-earlier-releases)
* [Multiple testing](#multiple-testing)
* [Very small p-values](#very-small-p-values)
* [What counts as an emVar](#what-counts-as-an-emvar)
* [The hold-out: leaving out one barcode at a time](#the-hold-out-leaving-out-one-barcode-at-a-time)
* [mpralm](#mpralm)
* [MPRAnalyze](#mpranalyze)
* [Side by side](#side-by-side)

## What is being tested

An oligo is present in the library on many **barcodes**. Each barcode is sequenced in every **plasmid replicate** (the input DNA, which
says how much of the oligo went in) and in every **RNA replicate** of a cell type (which says how much came out). The counting step adds
the barcodes of an oligo up, so the model starts from one number per oligo and sample.

Two questions are asked of these numbers:

**Activity.** Is this oligo transcribed more, or less, than it was put in? The estimate is `log2FoldChange`, log2 of RNA over DNA after
normalisation. The test asks whether it differs from 0.

**Variant effect, or allelic skew.** A variant contributes two oligos that differ in one position, the reference allele (`A` in the
tables) and the alternative one (`B`). `Log2Skew` is `B_log2FC - A_log2FC`. The test asks whether it differs from 0.

One fact shapes every test below. **All replicates are made from the same plasmid pool and therefore carry the same barcodes**, and each
allele has barcodes of its own. A barcode that happens to be transcribed well is transcribed well in every replicate. The replicates then
agree on a difference that has nothing to do with the allele, and a test that sees only replicates will call it certain. All the p-values
below see only replicates. The `_holdout` columns, described near the end, are the separate measurement that does see barcodes; they do
not change any test.

## Before any test: depth and normalisation

Samples differ in sequencing depth, and cell types differ in how much RNA was recovered. Two layers of scaling handle this.

**Size factors.** `estimate_size_factors` is DESeq2's median of ratios: for each sample, the median over oligos of its count divided by the
geometric mean of that oligo across all samples, using only oligos counted in every sample. These go into the GLMs as offsets and into the
`ctrl_mean` and `exp_mean` columns, and they are reported per sample in `<id>.model.json` as `median_ratio_size_factor`.

**Where zero is.** Median-of-ratios alone puts an activity of 0 where an oligo's share of the RNA equals its share of the plasmid,
averaged over the whole table, plasmid and RNA samples alike. That is rarely the zero anyone means. `--method`
chooses what 0 should mean, by multiplying the size factors of each cell type by one further factor (reported as `size_factor` in the
summary, and as `offsets` in the model):

| `--method` | zero is |
| --- | --- |
| `ss` (default) | the summit of the library's own distribution of log2 fold changes, so that the most common oligo has an activity of 0 |
| `ssn` | the same summit, computed from the negative controls only |
| `ro` | median of ratios over oligos that are not differential in any cell type (two-sided p above 0.001) |
| `nc` | median of ratios over the negative controls |
| `mn` | median of ratios over all oligos, that is, no second factor |

The summit is the maximum of a Gaussian kernel density with R's default bandwidth (`bw.nrd0`). It is located on a grid whose step is a
fixed fraction of the bandwidth and then solved exactly, so one extreme fold change cannot move it; R's `density()` spreads 512 points over
the range of the data, where one outlier can. Fold changes that did not converge, and oligos without reads in both plasmid and RNA, are
left out of it.

This choice is not cosmetic. It decides what "active" means, because the activity test is a test against 0. With `ss`, an oligo is active
if it differs from the typical oligo of this library. If most oligos of the library are active — saturation mutagenesis, for instance — the
summit sits on the active oligos and `ssn` is the right choice; the summary warns when the negative controls end up far from zero.
`--normalization-offsets CELL=FACTOR` reuses the factors of an earlier run instead of recomputing them, which is how a new cell type is
added to an existing release without moving the old ones.

## Dispersion

Counts of the same oligo across replicates vary more than a Poisson allows. Every negative binomial fit below therefore needs a dispersion
per oligo, and all of them get it the same way, following `DESeq2::estimateDispersions(fitType="local")`:

1. a maximum-likelihood dispersion per oligo from its own counts under the design given;
2. a trend fitted over the mean normalised count, locally weighted, giving an expected dispersion at that count;
3. the oligo's estimate shrunk towards the trend under a log-normal prior whose variance is estimated from the robust spread of
   `log(estimate / trend)` across oligos;
4. an oligo whose own estimate is more than two of those standard deviations above the trend, on the log scale, is treated as a dispersion
   outlier and keeps that estimate rather than being shrunk towards a trend it does not follow.

With too few oligos for a curve the trend becomes a constant, the average of all oligos, and the run warns. Under `--reproduce_errors`
nothing is caught and the run stops where DESeq2 stopped. An oligo without a single read in the group being fitted has no estimate; it gets
a dispersion of 10, MPRAmodel's value, which is large enough that it can never be called, and in version 2 its activity is NA in any case.

**Separate dispersions for DNA and RNA.** Plasmid replicates are a dilution series of one pool and vary little; RNA replicates vary much
more. Version 2 therefore never estimates one dispersion for both. Every test below fits the plasmid samples and the RNA samples apart,
each with a dispersion of its own, and adds the two variances. The method of earlier releases used a single dispersion, taken from the RNA
replicates, for both kinds of sample; its errors are too large, which made activity calls conservative and happened to mask some of the
barcode noise in the skew — see [METHODS.md](METHODS.md).

## Activity

Default in version 2 (`--no-legacy-method`), one row per oligo in `<id>_<cell>_<date>.out`.

**Model.** Two negative binomial GLMs, both with an intercept only and the size factors as offsets:

```
RNA replicates of this cell type:  log(mu_j) = b_RNA + log(s_j)
plasmid replicates:                log(mu_j) = b_DNA + log(s_j)
```

Each is fitted over all oligos at once with its own dispersion per oligo, as above.

**Estimate.** `log2FoldChange = b_RNA - b_DNA`, the difference of the two log2 mean levels.

**Error.** `lfcSE = sqrt(SE(b_RNA)^2 + SE(b_DNA)^2)`. The two fits are independent, so the variances add. (A plain square root, not
`hypot`, so the result is the same on every machine.)

**Test.** `stat = log2FoldChange / lfcSE`, and `pvalue` is the two-sided normal tail of it — a Wald test, as in DESeq2. The null is that
the oligo's activity equals 0 on the scale that the normalisation set.

**Adjustment.** `padj` is Benjamini-Hochberg over every oligo in this cell type that has a p-value. `--cutoff` (default 0.01) is the
threshold, and `--correction` chooses `BH` (default) or `BF`, plain Bonferroni over the same oligos.

**Missing values.** An oligo without a read in either the plasmid or the RNA has no fold change: `log2FoldChange`, `lfcSE`, `stat` and
`pvalue` are all NA. (DESeq2's contrast rule would instead give such an oligo a fold change of 0 and a p-value of 1, which reads as a
confident "no effect"; under `--reproduce_errors` that behaviour comes back, because the released tables have it.)

**A caution.** With hundreds of barcodes per oligo the test has enough power to resolve a 15% change, and many negative controls have one.
`padj` answers "is this different from zero at all", not "is this interesting". Combine it with a smallest fold change of your own
choosing, and check how many of your negative controls pass it. The pipeline deliberately does not impose such a threshold, because the
right one depends on the library.

## Activity, the method of earlier releases

`--legacy-method`, and every preset named after an older release. One DESeq2 fit over all samples at once:

```
~ cell type,  plasmid as the reference level
```

The dispersion comes from the RNA replicates alone and is used for the plasmid samples too. `log2FoldChange` is the coefficient of the cell
type, tested with DESeq2's contrast machinery; the Wald statistic and p-value are DESeq2's. The `_holdout` columns are not produced.

Two consequences: the plasmid is assumed to be as noisy as the RNA, so errors are too large and fewer oligos pass the cutoff; and every
cell type influences every other through the shared dispersion fit, so adding a cell type changes the old ones.

## Variant effect: the negative binomial GLM

Default in version 2, `<id>_<cell>_emVAR_glm_paired_<date>.out`. One row per variant that has exactly one reference and one alternative
oligo.

**Pairing.** Oligos are matched on SNP, window, strand and haplotype. A key that occurs more than twice cannot be paired on those four
fields alone — this happens when a variant was tested on several haplotypes that are all called `alt` — so the rest of the oligo ID is
appended to the key and the pairs are recovered. Earlier releases dropped these silently; `unpaired` and `ambiguous` in the summary count
what is left over. Two pairs that point at the same two rows of the count matrix (identical oligo sequences, two names) are **tested once**
and both names get the result, which also means they count once in the FDR.

**Estimate.** `Log2Skew = B_log2FC - A_log2FC`, taken straight from the activity table. The skew is therefore always exactly the difference
of the two activities printed in the same row.

**Error.** Two negative binomial GLMs over the counts of both alleles, one on the plasmid samples and one on the RNA samples, each with its
own dispersion. With `--paired` (the default) each replicate gets a level of its own, because both alleles were measured in it:

```
log(mu_rj) = intercept + replicate_j + allele_r + log(s_j)
```

`Skew_SE = sqrt(SE_RNA(allele)^2 + SE_plasmid(allele)^2)`.

**Why the estimate and the error come from different places.** Pairing the alleles within a replicate removes everything the two share —
transfection efficiency, harvest, library depth — which is the reason to do an MPRA with both alleles in the same tube at all. But if an
allele has no reads in some replicates, the allele coefficient of such a model runs far away from the difference of the two activities, and
the two numbers in the row would contradict each other. So the paired model is used for the error, where it belongs, and the estimate stays
the difference of the activities.

**Test.** `skewStat = Log2Skew / Skew_SE`, and `Skew_logP` is minus log10 of the two-sided normal p-value of it.

**Other designs.** `--unpaired` drops the replicate levels, leaving intercept and allele. In version 2 that is the only alternative:
`--glm-design interaction` and `nested` name the designs of earlier releases and reach the same unpaired model here, because version 2
always fits the plasmid and the RNA apart and there is no `material` term left to interact with. The two designs differ only under
`--legacy-method`, below. Pairing is a change of version 2 and is the default.

**Missing values.** A variant is tested only if both alleles have reads in the plasmid and in the RNA of this cell type. Otherwise every
skew column is NA.

## Variant effect: the paired t-test

Also written by default, `<id>_<cell>_emVAR_ttest_<date>.out`. MPRAmodel ran it alongside its GLM, and so does version 2. For each allele
and each RNA replicate `r`:

```
ratio_r = log2( normalised RNA_r / mean normalised plasmid )
```

with a count of 0 replaced by 1 before the logarithm, as in MPRAmodel. R's `t.test(ref, alt, paired=TRUE)` across the RNA replicates gives
`Skew_logP`. An allele needs a mean of at least 10 normalised reads in both the plasmid and the RNA, in addition to the usual pairing
requirements; otherwise the p-value is NA.

The table carries `LogSkew_SE` instead of `Skew_SE`, has no `skewStat`, and has no hold-out columns. Note the asymmetry: `LogSkew_SE` is
the error of the difference of the two activities and does include the plasmid, but the **p-value does not** — the plasmid enters the
ratios only as one fixed mean, so plasmid noise is invisible to the test. The GLM above is the better test for that reason, and the t-test
is kept for comparison with the earlier releases.

## Variant effect, the method of earlier releases

One fit of plasmid and RNA samples together with a common dispersion, over the counts of both alleles. `--glm-design` picks the terms:

| design | terms | used by |
| --- | --- | --- |
| `interaction` | `material + allele + material:allele` | `mprasuite-dev`, `mprasuite-1.0`, `encode-2023-02` |
| `nested` | `material + material:allele` | MPRAmodel v1.0.3.0; no shipped preset, reachable with `--glm-design nested` |
| `paired` | `material + material:sample + material:allele` | `encode-2022-09` and `encode-2022-12` |

The skew is the interaction coefficient, or the contrast between the two allele terms. With the paired design the sample terms absorb the
depth and no size factors are applied; it also needs equally many plasmid and RNA replicates, so surplus ones — those with the fewest
detected barcodes — are dropped and named in the summary as `dropped_replicates`. The comparison against the activity cutoff is strict
(`>` rather than `>=`), because the released code compared logarithms. Under `--reproduce_errors` several further quirks of the released
tables come back, among them a Bonferroni factor that counted half of the unpaired oligos;
[COMPATIBILITY.md](COMPATIBILITY.md) lists them all.

## Multiple testing

Which rows an adjustment runs over matters as much as the method, so each one is stated exactly. All of them use Benjamini-Hochberg as R's
`p.adjust` implements it: NA is kept as NA and is not counted as a test.

| column | adjusted over |
| --- | --- |
| `padj` (activity) | every oligo in this cell type with a p-value |
| `padj_holdout` | the same oligos, using the hold-out p-values |
| `Skew_logFDR` | every distinct variant pair tested in this cell type |
| `Skew_logFDR_act` | only those tested pairs with at least one active allele; NA for the rest |
| `Skew_logFDR_holdout` | every distinct tested pair, using the hold-out p-values |
| `<method>_FDR`, `<method>_FDR_act` in the comparison tables | the tests of that method, on the same two bases |

`Skew_logFDR_act` is the one to use for emVars. The question an emVar asks is only meaningful for a variant whose oligos do something at
all, so the correction should run over the variants where that question was asked, not over every pair in the library. `Skew_logFDR` is
the stricter, unconditional version and is kept for comparison. The number of variants entering the restricted adjustment is reported as
`variants_with_active_allele`.

Two Bonferroni details in the variant tables are easy to misread. `A_logPadj_BF` and `B_logPadj_BF` are the **activity** p-values of each
allele, multiplied by the number of distinct variant tests in that table — not by the number of oligos, which is what `padj` in the
activity table is adjusted over. This follows MPRAmodel and is kept for compatibility, so do not compare `A_logPadj_BF` with the activity
table's `padj` directly. `A_logPadj_BH` is the ordinary activity BH value and does match.

## Very small p-values

An MPRA with hundreds of barcodes produces Wald statistics that send p-values far below what a double can hold. Rather than letting them
collapse to 0 and then to `inf` or to one shared value, the tables carry `-log10(p)` directly and the pipeline computes the tail exactly
where it has to:

* below 1e-300, `-log10(p)` is recomputed from the statistic itself, through the log of the normal (or Student) tail, so the ordering of
  the strongest calls is preserved rather than flattened;
* the Benjamini-Hochberg step is then done on that logarithmic scale — rank, `score + log10(rank/n)`, and a running maximum from the
  smallest score upwards, which is the monotone step of BH written for logs — and only for the entries that underflowed; everything else
  keeps the ordinary value;
* `-log10(p)` is never allowed below 0, and a p-value that genuinely underflows in the legacy path gets the largest finite score in the
  table rather than infinity.

This is why `Skew_logP` and `Skew_logFDR` can be large finite numbers rather than `inf`, and why the top of a ranked list is meaningful.
When reading somebody else's released table, check what their equivalent columns do with infinity before ranking on them: a released
`-log10` column holding `inf` is a strongest call, and a filter that treats non-finite values as missing will push exactly those rows to
the bottom.

## What counts as an emVar

An emVar is a variant with a significant skew of which at least one allele is active. The pipeline's own rule, as implemented:

* **active**: `A_logPadj_BH` or `B_logPadj_BH` at least `-log10(--cutoff)`, that is a BH-adjusted activity p-value of at most 0.01 by
  default, on either allele. **There is no fold-change requirement.** With `--correction BF` the Bonferroni columns are used instead, and
  because their factor is the number of variant tests rather than the number of oligos, the gate is then looser here than the same cutoff
  applied to the activity table would be.
* **skew**: `Skew_logFDR_act` at least 1, an FDR of 10% among the variants with an active allele.
* **recommended for follow-up**: additionally `Skew_logFDR_holdout` at least 1, see the next section.

Two things to know when comparing an emVar list with a published one. Many published analyses add a minimum fold change to the activity
gate, often two-fold, which removes the many small but very certain activities that hundreds of barcodes make significant; and some adjust
the skew FDR over all tested pairs rather than over the active ones, which is `Skew_logFDR` here, not `Skew_logFDR_act`. Either difference
changes the emVar list more than the choice of skew test does. Whether this pipeline should require two-fold activity by default is open;
at present it does not, and the fold change is in the table for you to threshold.

The same caution applies when comparing *methods*: an emVar call is an activity call and a skew call, so letting each method use its own
activity test compares the activity tests, not the skew tests. Hold one stage fixed across methods and vary the other.

## The hold-out: leaving out one barcode at a time

Everything above sees only how replicates differ, and replicates share their barcodes. If one allele happens to carry a few very strong
barcodes, every replicate reports the same skew and every test above reports certainty. So the model also leaves out each barcode in turn.
**This does not change any test**; it goes to columns of its own (`log2FoldChange_holdout`, `lfcSE_holdout`, `pvalue_holdout`,
`padj_holdout` for activity; `Log2Skew_holdout`, `Skew_SE_holdout`, `Skew_logP_holdout`, `Skew_logFDR_holdout` for skew).

For an oligo, write `d_b` and `r_b` for the share of the oligo's normalised plasmid and RNA signal that barcode `b` carries. Removing `b`
changes the RNA/DNA ratio by a factor whose relative size is `c_b = (r_b - d_b) / (1 - d_b)`. From these:

* **error** — the delete-one jackknife, `sqrt( sum_b c_b^2 * (n-1)/n ) / ln 2` over the `n` barcodes with any read, on the log2 scale;
* **degrees of freedom** — `1 / max(sum_b d_b^2, sum_b r_b^2) - 1`, the effective number of barcodes minus one. This is the inverse of a
  concentration index: a hundred equal barcodes give 99, and a hundred barcodes of which one holds most of the reads give close to 0. A few
  barcodes with most of the signal therefore count for as few as they are worth;
* **value** — `log2FoldChange_holdout` is the fold change without the single barcode it depends on most: the value closest to 0, or
  furthest past 0 on the other side;
* **test** — Student's t with that error and those degrees of freedom, two-sided.

For a skew, the two alleles have different barcodes, so the two jackknives are combined: errors add in quadrature, and the degrees of
freedom are the smaller of two Welch-Satterthwaite values — one from the errors as observed, one from the errors that the numbers of
barcodes would lead one to expect. The second guards against a handful of barcodes that agree by chance and would otherwise make a skew
look as certain as one measured on hundreds.

The columns are NA when nothing can be known: a single barcode holds all the reads of an allele, or the two or three that exist have
identical counts. They are empty for oligo-level count tables, which have no barcodes, and for the presets of earlier releases.

**How to use them.** Together with the ordinary FDR, never alone — the hold-out works on sums over replicates and cannot see replicates
disagreeing, so an allele with RNA reads in one replicate only can have a tiny hold-out p-value. And the support is strict: it costs
real calls, a quarter to a half of them depending on how many barcodes an oligo has. Use the supported calls to pick variants for further
experiments; use all calls, with the supported share stated, when comparing groups of variants. [METHODS.md](METHODS.md) quantifies both
sides of that trade.

## mpralm

`--mpralm` runs the Bioconductor package `mpra` (1.32.0, Myint et al. 2019, [doi:10.1186/s12864-019-5556-x](https://doi.org/10.1186/s12864-019-5556-x))
on the same counts through `bin/mpralm.R`.

**What the package does.** It works on log ratios, not on counts. For each element and replicate it forms `log2(RNA + 1) - log2(DNA + 1)`,
then builds precision weights the way voom does: fit the design once by least squares, take each element's residual standard deviation,
regress its square root on the mean `log2(DNA + 1)` with a lowess curve (span 0.4), and give observation `(i, j)` the weight
`1 / curve(log2(DNA_ij + 1))^4`. The weighted linear model is then fitted by limma's `lmFit`, and `eBayes` shrinks each element's residual
variance towards the trend over all elements, which is what turns the ordinary t into a moderated t with extra prior degrees of freedom.
For the skew, `model_type = "corr_groups"` adds `duplicateCorrelation`: one consensus within-block correlation estimated over all variants,
with the replicate as the block, so that the two alleles measured in the same replicate are not treated as independent.

**How the pipeline runs it.** Counts are the per-oligo sums; barcode-level input is not used, because mpralm's own normalisation rounds,
and in these libraries that would turn 42% of the non-zero single-barcode RNA counts into zeros. Plasmid replicates are paired with RNA
replicates by number, and if there are fewer plasmid replicates they are recycled across the RNA ones, with a message; pooling the plasmid
instead would hide plasmid noise and produce more false calls. The counts are divided by the model's size factors before mpralm sees them,
and `normalize = FALSE` keeps the package from rescaling, so that an activity of 0 means the same thing as everywhere else in the pipeline
— note that the package's `+ 1` is then a pseudo-count on the normalised scale, not on raw reads. Oligos need at least 10 raw plasmid
reads in every plasmid replicate and at least one RNA read. Activity is the intercept of a design with one column; skew is the second
coefficient of `~ allele` with the replicate as the block, falling back to `indep_groups` with fewer than three RNA replicates. Standard
errors are reported as `stdev.unscaled * sqrt(s2.post)`, the moderated error, and FDR is BH over the tests of that run.

**How it differs from the pipeline's GLM.** The same null, the same replicates as the unit of replication, and in practice very similar
effect sizes — in four of five OL26 cell types the activities correlate at 0.99 or better. The differences are that mpralm models log ratios with
mean-variance weights instead of counts with a negative binomial, borrows strength across elements through `eBayes` where the pipeline
borrows it only through the dispersion trend, and handles the pairing of alleles through one consensus correlation rather than per-replicate
terms. Like the pipeline's default test it sees only replicates, and it has no hold-out: with the barcodes of OL26 shuffled between alleles,
so that no variant has a skew at all, it still calls 21% to 54% as many emVars as in the real data.

## MPRAnalyze

`--mpranalyze` runs MPRAnalyze (1.28.0, Ashuach et al. 2019, [doi:10.1186/s13059-019-1787-z](https://doi.org/10.1186/s13059-019-1787-z))
through `bin/mpranalyze.R`.

**What the package does.** It is the only one of the three that models counts at barcode level, with a joint DNA/RNA likelihood (its
default `gamma.pois` model). Plasmid counts are modelled as Gamma with a shape parameter and a rate set by the DNA design and the depth
factor. RNA counts are then negative binomial with mean `estimated DNA level x alpha x depth` and with **size taken from the DNA's Gamma
shape**. `alpha`, the exponentiated RNA coefficient, is the transcription rate, and `log2(alpha)` is what the pipeline reports as the
activity.

* *Activity*: `analyzeQuantification` with `~ 1` on both sides gives one `alpha` per oligo. The test is `testEmpirical`, which is not a
  test against 0 at all: it computes `(log2 alpha - median of the negative controls) / mad(negative controls)` and reads that off a normal,
  two-sided. The null is therefore "this oligo is one of the negative controls", so it calls far fewer oligos active than a test against
  zero, and it needs more than two negative controls to produce any p-value.
* *Skew*: `analyzeComparative` fits the RNA with `~ allele` and again with `~ 1`, and `testLrt` compares them by likelihood ratio on a
  chi-square with the difference in parameters as degrees of freedom. `logFC` is a natural logarithm and is converted here. A test with
  fewer than one degree of freedom is set to NA rather than reported as 0 or 1.

**How the pipeline runs it.** A Gamma density is zero at zero, so counts of 0 cannot be used — and more than half of single-barcode RNA
counts in these libraries are 0. Barcodes are therefore added up into groups, by default 10 per oligo with at least 10 barcodes each
(`--mpranalyze_pools`, or `--pools` and `--per-pool` on `mprasuite export`); with one barcode per observation a variant with 300 barcodes
takes about 45 minutes. All plasmid replicates are used, with the model's size factors as depth factors. A group needs reads in at least
two plasmid replicates, or in the only one if there is just one, because MPRAnalyze will otherwise silently give it another group's
plasmid level. The plasmid design is `~ barcode` where that is
identifiable and `~ allele` otherwise; the replicate has no term in the plasmid design, because plasmid and RNA replicates do not belong
together. FDR is BH over all variants. Expect about one CPU second per variant.

**How it differs from the pipeline's GLM.** Three things, and all of them matter:

1. *The activity null is different.* Against the spread of the negative controls rather than against zero, which is why its activity calls
   are so much rarer and why its emVar counts are low even when its skew list is long. Any comparison of emVar lists has to take this into
   account or it will be comparing activity tests.
2. *It sees barcodes, but counts each one several times.* A group of barcodes in five replicates is five independent observations to the
   likelihood. A group that is consistently high contributes its evidence five times over, which is exactly the lasting barcode effect
   described at the top. `--mpranalyze_replicates summed` adds up the RNA replicates first so that a group counts once; this helps in four
   of five OL26 cell types and costs sensitivity.
3. *It ties the two variances together.* The RNA's negative binomial size parameter is the plasmid's Gamma shape, so plasmid and RNA are
   assumed to be equally over-dispersed. They are not: in GM12878 a group of barcodes varies about 20 times as much in RNA as in plasmid
   beyond what the read counts explain, and in K562 about 1.5 times. That is why so many of its GM12878 calls are false.

Set against that, on the OL26 libraries with known answers MPRAnalyze puts variants in about as good an *order* as the pipeline's
barcode-supported calls do — it is the p-values, not the ranking, that are too small. See [METHODS.md](METHODS.md).

## Side by side

| | MPRASuite `v2` | MPRASuite, earlier releases | mpralm | MPRAnalyze |
| --- | --- | --- | --- | --- |
| data the test sees | per-oligo counts | per-oligo counts | per-oligo log ratios | counts of groups of barcodes |
| likelihood | negative binomial, DNA and RNA fitted apart | negative binomial, one fit, one dispersion | normal on log ratios, voom-style weights | Gamma for DNA, negative binomial for RNA, one joint fit |
| activity estimate | `b_RNA - b_DNA` | coefficient of the cell type | mean log ratio over replicates | `log2(alpha)` |
| activity null | 0, where the normalisation put it | the same | the same | the negative controls' own spread |
| activity test | Wald, normal | Wald, normal | moderated t (`eBayes`) | MAD score against the controls, normal |
| skew estimate | difference of the two activities | interaction or contrast coefficient | coefficient of `~ allele` | RNA coefficient of `~ allele` |
| skew error from | two GLMs, plasmid and RNA apart, replicate as a block | one GLM, shared dispersion | moderated t with a consensus block correlation | the joint likelihood |
| skew test | Wald, normal | Wald, normal | moderated t | likelihood ratio, chi-square |
| alleles paired within a replicate | yes, by default | `encode-2022-09` and `encode-2022-12`, else with `--paired` | yes, as one consensus correlation | no |
| plasmid noise in the p-value | yes | yes, but with the RNA's dispersion | yes | yes |
| sees differences between barcodes | only in the `_holdout` columns | no | no | yes, but a group counts again in every replicate |
| multiple testing | BH; for emVars over the active pairs | BH | BH | BH |

The row for plasmid noise describes the default GLM; the pipeline's t-test table is the exception, where the plasmid enters the error but
not the p-value. Otherwise the ordinary p-values of all four methods rest on replicates that share their barcodes, which is why all four
call more variants than are real on these libraries, and why the `_holdout` columns exist. The numbers behind that statement, for shuffled barcodes, planted effects,
repeated sequence windows and fine-mapped variants, are in [METHODS.md](METHODS.md).
