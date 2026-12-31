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
* [The barcode model](#the-barcode-model)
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

**The floor on the effect.** `--activity-fold` (default 1, that is two-fold) is the smallest `|log2FoldChange|` of an oligo that counts as
active, asked of the same oligo as the cutoff. It matters more than the correction does. Across fourteen datasets — OL26 in five cell
types, OL41 and OL42 in three each, their pooled K562 library, OL12 and OLJR — the p-value alone calls 0.4% to 55.4% of the negative
controls active, median 33.6%; with a floor of one doubling that becomes 0.0% to 6.1%, median 4.2%, while the share of positive controls
called falls only from a median of 92.7% to 84.0%. The floor applies in both directions, so an element that halves expression is active.
`--activity-fold 0` turns it off, which is what every preset of an earlier release does, so nothing about reproducing a release changes.

**Missing values.** An oligo without a read in either the plasmid or the RNA has no fold change: `log2FoldChange`, `lfcSE`, `stat` and
`pvalue` are all NA. (DESeq2's contrast rule would instead give such an oligo a fold change of 0 and a p-value of 1, which reads as a
confident "no effect"; under `--reproduce_errors` that behaviour comes back, because the released tables have it.)

**A caution.** With hundreds of barcodes per oligo the test has enough power to resolve a 15% change, and many negative controls have one.
`padj` answers "is this different from zero at all", not "is this interesting", which is what the floor above is for. The summary reports
`negative_controls` and `negative_controls_active` for every cell type, and the run warns when more than a tenth of them come out active:
that is the number to look at before trusting a threshold in your own library.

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

* **active**: on the same allele, `A_logPadj_BH` or `B_logPadj_BH` at least `-log10(--cutoff)` — a BH-adjusted activity p-value of at most
  0.01 by default — **and** `|A_log2FC|` or `|B_log2FC|` at least `--activity-fold`, two-fold by default. With `--correction BF` the
  Bonferroni columns are used instead, and because their factor is the number of variant tests rather than the number of oligos, that part
  of the gate is then looser here than the same cutoff applied to the activity table would be.
* **skew**: `Skew_logFDR_act` at least 1, an FDR of 10% among the variants with an active allele.
* **recommended for follow-up**: additionally `Skew_logFDR_holdout` at least 1, see the next section.

The floor is new in version 2 and is the part of the gate that does the work; the section on activity above has what it costs and what it
buys. Every preset of an earlier release sets it to 0, so emVar lists reproduced from a release are unaffected.

One more thing to know when comparing an emVar list with a published one: analyses differ in whether the skew FDR is taken over all tested
pairs or over the active ones, which is `Skew_logFDR` here against `Skew_logFDR_act`. That difference changes the list more than the choice
of skew test does.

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
and in these libraries that would turn 42% of the non-zero single-barcode RNA counts into zeros. `MPRASet` pairs each plasmid column with
one RNA column, so the two counts must match: where there are **more plasmid replicates the surplus is dropped**, fewest detected barcodes
first, and where there are fewer each serves several RNA replicates. Both are reported in the log. Adding the surplus into another column
instead would leave one column resting on more plasmid depth than its neighbours while the design treats them as exchangeable, and pooling
the plasmid altogether would hide plasmid noise and produce more false calls. The counts are divided by the model's size factors before
mpralm sees them, and `normalize = FALSE` keeps the package from rescaling, so that an activity of 0 means the same thing as everywhere else
in the pipeline — note that the package's `+ 1` is then a pseudo-count on the normalised scale, not on raw reads. Oligos need at least one
RNA read and at least `--mpralm_min_dna` raw plasmid reads (default 10, `--min-dna` to the script) in every plasmid replicate that is used. Activity is the intercept of a design with one column; skew is the second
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

## The barcode model

Everything above works from counts summed over an oligo. `--barcode_model` adds an option that does not: it writes a likelihood for every
single barcode, and the activity of an oligo and the skew of a variant follow from those. It is off by default and changes no default of the
model step. [USAGE.md](USAGE.md#the-barcode-model) says how to run it.

### Why a model of single barcodes

Three facts about these libraries drive the construction.

**A count is a small number of molecules times a random amplification.** In K562 of OL26 a barcode has about 4.5 plasmid molecules summed
over all replicates, and about 2 RNA molecules in an inactive oligo, 8 in one with four-fold activity. About half of all molecules give one
read and a quarter give two. A count of 0 is then not a missing value, it is the observation "no molecule was drawn", and it carries as much
information as a count of 3. Every method that sums barcodes, or that drops zeros, throws this away — and in K562, 58% of the RNA and 49% of
the plasmid counts of single barcodes are zero.

**The two alleles of a variant are nearly equally abundant in the plasmid pool.** Their true difference has a standard deviation of about
0.05 log2 in OL26, while the plasmid counts of an allele pin that allele down only to 0.1–0.3. A ratio of RNA to plasmid takes that noise
straight into the skew. A model that knows the two abundances are nearly equal can weigh the counts against that knowledge instead of
dividing by them. This is where most of the extra precision comes from, and it is also the one assumption that can hurt.

**All replicates share their barcodes, and every allele has its own.** This is the same fact the `_holdout` columns exist for. Here it is
handled inside the likelihood: a barcode is one observation with an effect of its own that all replicates share, not one observation per
replicate.

### The generative model

A barcode *b* belongs to an oligo and to a class *c* given by its read count in the dictionary — 1, 2, 3, 4–5, 6–8, 9–12, 13–20, 21–40,
41–80, more. The class stands in for two things at once: how much of the barcode is likely to be in the final pool, and how likely it is to
have been assigned to the wrong oligo.

| step | model |
| --- | --- |
| amount in the plasmid pool | `log2 λ = h + g`; `h` the abundance of this oligo's barcodes, normal with spread σ; `g` drawn from `G_c` |
| molecules in plasmid replicate *r* | `Poisson(n_r · λ)` |
| reads of each plasmid molecule | drawn from `a_r(1), a_r(2), …` |
| molecules in RNA replicate *s* | `Poisson(m_s · θ · λ · e)`; **θ the activity**, `e` the barcode's own effect from `F`; with probability δ the barcode gives no RNA at all |
| reads of each RNA molecule | drawn from `b_s(1), b_s(2), …` |
| wrong pair | with probability `w_c` the barcode sits on another oligo, whose activity is drawn from `P` |

`G`, `F`, `a`, `b`, `n`, `m`, `w`, `δ` and σ have **no assumed shape**. They are non-parametric distributions on grids, learned by EM
from the dataset itself: the plasmid parts once per library, the RNA parts once per cell type, because amplification, transfection and depth
differ. This is the expensive part, and it is cached.

`P` is non-parametric too but is **not** learned by EM: it is the smoothed histogram of the oligo activities the run has at that point,
weighted by barcode count, computed by `molecules.distribution` and held fixed while the rest is fitted (`fits.fit` passes it in, and
`fit_rna` sets `fit.wrong` from it and never updates it). It is a plug-in, not an estimate — which is the right shape for it, since a
barcode on the wrong oligo lands on an oligo drawn from the library, and that distribution is observed rather than latent.

With everything unknown about the barcode integrated out:

    q(x)    = δ · [no RNA read] + Σ_e F(e) · Π_s P(RNA reads in s | m_s · x · e)

    l(θ,h)  = Σ_λ G_c(λ|h) · Π_r P(plasmid reads in r | n_r · λ) · [ (1 − w_c)·q(θλ) + w_c·Σ_θ' P(θ')·q(θ'λ) ]
              ÷ P(the barcode has any read at all | θ, h)

The division in the last line is not decoration. A barcode is in the count table only because some sample saw it, so the likelihood has to be
conditioned on that; without it every oligo would be pushed upwards, because the chance of being seen at all grows with activity.

For one oligo, `L(θ,h) = Normal(h; 0, σ) · Π_b l_b(θ,h)`, with `h` integrated out against the library's own spread. Because of `w_c` and `F`,
no single barcode can move `log L` by more than a few units. A real barcode with 22 plasmid and 4,623 RNA reads has a curve that is **flat**
over the whole range where its oligo's other barcodes speak, because at that point the wrong-pair and barcode-effect terms explain it better
than any activity does. That is bounded influence, and it is a property of the model rather than a filter.

### One variant

Both alleles are fitted together, and each allele's likelihood is kept over **both** θ and the abundance `h`, not maximised over `h` first.
The two abundances get a joint prior: their mean is normal with the library's spread, and their difference is a mixture of normals of nine
widths from 0.02 to 1.0 log2, whose weights are learned by EM from the plasmid counts of all variants in the dataset.

    skew = log2 θ_alt − log2 θ_ref   at the maximum of the joint likelihood
    LR   = 2 · log( maximum / maximum constrained to θ_alt = θ_ref )
    p    = P( χ² with 1 d.f. > LR / (f · v) )

### The two calibration factors

Neither is a fudge: both are measured on the dataset being analysed, and both are reported in its summary.

**`f`, the self-test factor.** Split the barcodes of an oligo at random into two halves and test the oligo against itself. There is no skew,
so the likelihood ratios should follow χ² with one degree of freedom. `f` is the ratio of the observed mean of `min(LR, 10)` to its χ²
expectation, estimated separately by activity at ten knots and interpolated. In K562 of OL26 it is 0.89 to 0.97, so the raw test is already
slightly conservative and the correction is small. The same factor is applied to the activity test and to the standard errors.

**`v`, the between-replicate factor.** Barcodes cannot see what differs between transfections or between donors, because every replicate gets
the same barcodes. That variance is estimated from the data: take each replicate's deviation from the mean, in each of the two random halves
of the barcodes separately, and average their product — what the two halves share is real, what they do not is barcode noise. It enters as
`v = 1 + (variance between replicates / replicates) / error²`, and the reported standard error becomes `sqrt(f·error² + variance/replicates)`.

### The optional prior

`--barcode_model_prior` adds empirical Bayes on top of the likelihood curves. A skew is zero with some probability, or normal around zero with
one of ten widths from 0.06 to 2.3 log2. The weights depend on the activity of the variant — variants in active elements have a real skew far
more often — and are learned by EM from all variants of the dataset. It gives the posterior mean (`Log2Skew_shrunk`, the best single number),
its standard deviation, `Skew_lfdr` (the chance there is no skew at all), `Skew_lfsr` (the chance the sign is wrong), and the chance the true
skew is below 0.25 or 0.5 log2. **The prior is for estimation, not for calling**: the p-values stay the likelihood-ratio ones, so that the
same test is applied to every variant.

### What it costs and what it buys

Measured on 14 datasets — OL26 in five cell types, OL41 and OL42 in three each, the pooled K562 library, and an autoimmune library in Jurkat
and in primary T cells from five donors — with the measures fixed before the first result. One library is judged by a second, independently
built one, never by a split of itself.

| | `v2` | `v2`, barcode-supported | mpralm | MPRAnalyze | barcode model | with prior |
| --- | --- | --- | --- | --- | --- | --- |
| error of a skew in active elements (log2), OL41 judged by OL42 | 0.23 | 0.23 | 0.24 | 0.23 | **0.17** | **0.14** |
| the same, OL26 judged by OL31 | | | | | **0.19** | **0.15** |
| p < 0.001 where there is nothing to find, found over expected | 19 | 0.6 | 13 | 7 | **0.8** | |
| skews at 10% FDR, mean of the 14 datasets | 7,877 | 3,282 | 4,850 | 6,211 | **5,393** | |
| share of them that shuffled barcodes explain | 43% | 7% | 37% | 33% | **10.5%** | |
| direction of the eQTL (PIP ≥ 0.9), best 5,000 per dataset | 75% | 76% | 74% | 76% | 76% | 76% |

In short: skews of active elements are a fifth to a quarter more precise, more than a third with the prior; the p-values are right, 0.92 to
1.12 times the expected number at p < 0.01 for every class of barcode number, activity, plasmid depth and dataset; and it finds about 43% more
skews at the same quality. It also needs fewer replicates: with two RNA replicates it finds 2,120 skews in K562 of OL26, where a ratio of sums
finds 1,422 and needs all five to reach 2,356.

It does **not** rank functional variants much better. Over all variants its skews give the direction of the eQTL a little more often (59.4%
against 58.6–58.8%), but among the best 5,000 of each dataset it is level with the other methods. The extra skews it finds are smaller
(median 0.48 against 0.77 log2). The limit there is probably biology, not statistics.

One variant makes the difference to MPRAnalyze concrete. At 14:68351707:T:A in K562, one barcode carries most of the RNA of one allele:
MPRAnalyze gives +0.33 (p = 0.04), the model 0.00 ± 0.09, and `v2` +1.61 (p = 7 × 10⁻²⁹). Of the 437 variants in which one barcode holds 40%
or more of an allele's RNA, MPRAnalyze calls 24%, the model 7% and `v2` 87% at a 10% FDR. In active elements the skews of MPRAnalyze and of
the model correlate at 0.98, so this is about which calls survive, not about the size of effects.

### What it takes for granted, and where it fails

* **The two alleles are about equally abundant in the pool.** For a variant whose alleles really differ by 0.3 log2 or more, the p-value
  becomes too small. *How* much too small is not settled, and the honest range is wide. This pipeline's own simulation put p < 0.001
  without a skew at 2 to 3 times the nominal rate, and 5 to 8 times in active elements. Two later reviews, scoring a planted difference
  against the abundance-difference prior that OL26 itself fits, put it an order of magnitude higher — 40 to 85 times at
  |difference| = 0.3, which falls in the band from about 0.2 to 0.5 log2 where the learned prior is too narrow to absorb the difference
  and still too close to zero for its tail to rescue it. Neither number has been reproduced here against the other, so take 5 to 8 as a
  lower bound rather than a measurement. Such variants are uncommon: 3.0% of OL26's pairs, pooled over its six cell types, report a
  `plasmid_difference` above 0.3 log2, and 0.6% above 0.5.

  On OL26 itself the pairs with the largest `plasmid_difference` are *not* over-represented among the strongest calls — the share with
  p < 0.001 falls from 5.2% at |difference| < 0.1 to 1.2% at 0.5 to 1.0 across the six cell types. That is not evidence of calibration:
  the true skew of a real variant is unknown, and power falls with imbalance, which pushes the same way. It does mean the failure is not
  visible as a pile-up at the top of a real list. The output carries `plasmid_difference` so that any call can be checked against it.
* **All barcodes of an oligo have the same activity,** apart from the learned effect `F` and the learned wrong-pair share.
* **RNA replicates are independent samples.** Two replicates split from one transfection are one replicate as far as the between-replicate
  variance is concerned, and the model has no way to be told so: `--exclude` drops whole cell types, not individual replicates. Leave the
  surplus replicate out of the condition file instead.
* **The dictionary read count is informative about the final pool.** It is only approximate, since the library is grown once more in *E. coli*
  after the dictionary is sequenced; the model uses it only as a class label, never as a count.
* Overgrown plasmids break the first assumption badly. In one T cell library, 2,899 barcodes have 300 or more plasmid reads against a median
  of 8, and their RNA does not follow their oligo.

### How it differs from the shipped tests

| | MPRASuite `v2` | barcode model |
| --- | --- | --- |
| unit of observation | per-oligo counts, one per sample | every barcode, with all its replicates at once |
| what carries the noise | differences between replicates | molecules and amplification, learned; replicate differences added as `v` |
| counts of 0 | summed away | used, as the informative observation they are |
| a dominant barcode | passes into the estimate; only `_holdout` reveals it | bounded by `w_c` and `F` inside the likelihood |
| the plasmid of two alleles | divided out, each allele on its own | given a joint prior whose width is learned |
| test | Wald on the difference of two activities | likelihood ratio, χ² calibrated by `f` and `v` |
| runs on | the oligo table | the barcode table plus dictionary counts |

The implementation is `python/mprasuite/barcode/`. Its `molecules.py` and `pairs.py` are moved unchanged from the research prototype the
numbers above were measured with, so that the two can be compared line for line; `tests/golden/barcode/` checks the model end to end on a
simulated library, and the port was accepted on reproducing the prototype's output on a real dataset to the last bit.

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
call more variants than are real on these libraries, and why the `_holdout` columns exist. [The barcode model](#the-barcode-model) is the
one option here that does not share that weakness, because it measures the between-replicate variance and puts it into the p-value; its own
comparison with `v2` is in that section. The numbers behind that statement, for shuffled barcodes, planted effects,
repeated sequence windows and fine-mapped variants, are in [METHODS.md](METHODS.md).
