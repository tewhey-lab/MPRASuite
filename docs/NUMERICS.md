# How the statistics engine matches DESeq2

`mprasuite.deseq`, written in Rust in `rust/mpra-stats`, computes what MPRAmodel asks of DESeq2 1.34.0: size factors,
dispersions around a local trend, negative binomial Wald tests and contrasts. It gives the same numbers as the R
container of the legacy pipeline, nearly always to the last bit. This page explains why that takes more than the right
formulas, what can still differ, and what to observe when changing the code.

## Why every step is repeated

DESeq2 finds the dispersion of an oligo with an uphill search that ends when a step raises the log likelihood by less
than 1e-6. The result is not the maximum but the place where this search, from this starting value, stopped. One step
more or less changes it by up to 2e-4 of its value.

The estimates of all oligos then determine one trend, and the trend enters the final dispersion of each. So if rounding
makes a few searches take another step, every result changes a little. A normalisation factor that was off by one unit
in the last place moved 53,775 of the 54,680 rows of the OL26 K562 activity table by more than 1e-9, and changed four
calls.

A better optimiser would therefore not reproduce earlier results. The engine takes the same steps as DESeq2 and adds up
the same numbers in the same order.

## The steps

| step | in DESeq2 | here | what makes the result |
| --- | --- | --- | --- |
| size factors | `estimateSizeFactors` | `lib.rs` | median ratio over the oligos counted in every sample |
| starting values | `roughDispEstimate`, `momentsDispEstimate` | `dispersion.rs` | the smaller of the two, from 1e-8 to the number of samples (at least 10) |
| expected counts | `linearModelMuNormalized`, `fitNbinomGLMs` | `dispersion.rs` | group means if every group has its own coefficient, otherwise a regression; at least 0.5 |
| dispersion per oligo | `fitDisp` | `dispersion.rs` | rules for the step length; a grid of 20 points, refined once, if the search stops at its first step or needs 100 |
| trend | `locfit` | `trend.rs` | fitted at a few points and interpolated between them; oligos below 1e-6 are left out. `v2` uses the average, DESeq2's `fitType="mean"`, if there are too few oligos for that |
| spread around the trend | `estimateDispersionsPriorVar` | `dispersion.rs` | from the median absolute deviation; with 3 or fewer residual degrees of freedom by simulation with R's random numbers (`random.rs`) and `loess` (`loess.rs`); at least 0.25 |
| final dispersion | `fitDisp` with a prior | `dispersion.rs` | the same search; oligos more than 2 SD above the trend keep their own estimate |
| coefficients | `fitBeta` | `glm.rs` | weighted least squares until the deviance changes by less than 1e-8, with a very weak penalty |
| if that diverges | `optim(method = "L-BFGS-B")` | `lbfgsb.rs` | see [below](#where-r-does-not-agree-with-itself) |
| tests | `results` | `wald.rs` | fold change 0 and p = 1 if the groups compared have no counts |

`statistics.rs` has `density()` (the summit shift needs the position of its maximum), `p.adjust()` and `t.test()`.

Some oddities are repeated on purpose, with a comment in the code. Two examples: DESeq2 starts `optim` from values on
the natural log scale although it works in log2 units, and `density()` before R 4.4 places its kernel 0.1% too narrowly.

## What decides the last digits

**Long sums.** R adds up `sum`, `mean`, `rowMeans` and `var` with 64 instead of 53 significant bits. `extended.rs` does
this on any processor.

**Matrix products.** R leaves them to OpenBLAS, which adds in a different order on every type of processor, and splits
large matrices by the number of threads. `blas.rs` and `lapack.rs` follow OpenBLAS 0.3.8 for processors with AVX-512
(Skylake) and four threads. Those are the settings under which the released files come out. R itself gives other numbers
under other settings, here for the paired allelic model of OL26 A549 (26,500 pairs):

| R with | searches with another number of steps | final dispersions that change by more than 1e-9 |
| --- | --- | --- |
| 16 threads instead of 4 | 2 | 339 |
| 1 thread instead of 4 | 27 | 1,489 |
| Haswell instead of Skylake code | 32 | 25,468 |

**Logarithms and powers.** `log`, `exp` and `pow` come from the C library. Versions 2.31, 2.34 and 2.39 of glibc
returned the same values for a million arguments each. They differ for `log1p`, once in 4000 calls, and for `log2`, so the engine has its
own of both. `lgamma`, `digamma` and the normal and negative binomial distributions follow R's own code (`special.rs`). Student's t is
the incomplete beta function by Algorithm 708, in the order of operations that R uses (`student.rs`).

The compiler does not reorder arithmetic, so neither its version nor the number of threads changes a result. Use
`mul_add`, which rounds once, only where the original does, and `power()` for powers with a constant.

## How closely the results agree

* **Against R**, on 24 complete data sets, 34 million values: all intermediate and final values are identical. Ten of the data sets
  come from OL26. The other 14 played no part in the development: OL31, OL50 with 297,209 oligos, and designs with 2, 3, 4
  and 10 replicates. For Student's t, 100,000 p-values with 1 to 100 degrees of freedom are identical, too.
* **Against ENCODE**: with the model on top, the 20 activity and variant effect files released for OL26, OL31 and OL50
  are reproduced byte for byte, and so are 123 files of the lab's own analyses of OL26 in 2022 and 2023, with t-tests.
* **Between computers**: the same on Xeon Gold 6150 and 6342 and with glibc 2.34 and 2.39. Other systems than Linux on
  x86-64 have not been tried.
* **Time**: 1.2 s for the joint model of OL26 (54,140 oligos, 30 samples) on 16 threads, 9.6 s on one.

## Where R does not agree with itself

For some oligos the regression diverges: 25 in the joint model of OL26, 795 with the noisier WTC11 cells. All of them
have a zero next to a sizeable count in the same group. The regression starts from the mean of log(count + 0.1), which
the zero pulls far down, and the first step then overshoots. DESeq2 hands such oligos to a general optimiser, which
stops when its objective improves by less than 2e-9, typically 1e-4 short of the maximum. Where exactly depends on
rounding.

Two runs of the original pipeline with the OpenBLAS code for different processors differ in log2 fold change by up to
9e-5 for these oligos, and by 0.015 for the only one without any plasmid count (`11:19255665:A:G:R:wL`, near 17), whose
fold change has no finite maximum. That one also affects the others: the old method looks for the summit of all fold
changes on a grid of 512 points between the most extreme ones. When the oligo moves, so do the grid, the normalisation
derived from it, and every result by 1e-10 to 1e-7. The default mode leaves these oligos out of the summit.

The engine returns the values of the legacy container for these oligos too, on every computer. They remain
approximations. `WaldFit.optimised` marks them, and `mprasuite model` lists them as `unstable_oligos`; with `--unstable`,
`mprasuite compare` allows them a larger tolerance. A normalisation from another computer can be passed on
(`--normalization-offsets`); the released files need none.

## Tests

| command | what it compares with R | time |
| --- | --- | --- |
| `cargo test -p mpra-stats` | matrix kernels, special functions, random numbers, optimiser, trend | 1 s |
| `pytest tests/unit/test_deseq.py` | whole models of 130 to 220 oligos chosen to cover every special case | 2 s |
| `MPRA_STATS_ORACLE=DIR pytest tests/unit/test_deseq.py` | also a complete data set, after `tests/legacy/stats_oracle.R` has written R's values to `DIR` | minutes |

`tests/golden/stats/regenerate.sh` recomputes the reference values in the R container; it needs a processor with
AVX-512.

Most tolerances are zero on purpose. If such a test fails after a change, do not raise the tolerance. Find the first
quantity that differs, in the order of the table of steps: the cause is there, and the rest are consequences.

## Changing the engine

* The presets and the default mode share this code. A change to any number changes released results, so add new
  behaviour as a new function, or as an argument whose default is the present behaviour.
* A new experimental design needs no code. Any model matrix of full rank works; 22 coefficients and 40 samples have been
  compared with R. From 40 coefficients on, the order of additions is no longer that of OpenBLAS.
* Another kind of trend (parametric, mean) belongs next to `Trend`, to be chosen in `dispersion::estimate`. The steps
  before and after it stay as they are.
* Not included, because MPRAmodel does not use them: replacement of outlier counts, Cook's distances, independent
  filtering, shrunken fold changes, observation weights, likelihood ratio tests.
* To follow a later version of DESeq2 or R, run the oracle in that version's container first, and see which step
  changes.
