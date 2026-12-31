"""The barcode model: a likelihood for every single barcode, from which activity and skew follow.

Three facts about these libraries drive the construction. A count is a small number of molecules times a
random amplification, so a count of 0 is not a missing value but the observation "no molecule was drawn".
The two alleles of a variant are nearly equally abundant in the plasmid pool, so dividing RNA by plasmid
throws away what the pool already tells us. And all replicates share their barcodes, so a barcode is one
observation with an effect of its own, not one observation per replicate.

Everything the model needs -- the amounts, the reads per molecule, the effect of a barcode, the share of
barcodes on the wrong oligo -- is learned from the dataset by EM, with no assumed shape. The two
calibration factors are measured on the dataset too and reported with the result.

This subpackage needs numba, which the rest of MPRASuite does not:
`pip install 'mprasuite[barcode-model]'`. Importing it without numba raises an ImportError that says so.

    from mprasuite.barcode import build, fit, analyse

See `docs/STATISTICS.md` for what it does and does not buy, and `mprasuite barcode-model --help` to run it.

Reviewed on 31 December, inside `molecules.py` and `pairs.py`, and deliberately not changed
--------------------------------------------------------------------------------------------
Those two files are the research prototype moved here with nothing altered but their imports, so that the
two copies can be diffed line for line and the acceptance result -- the packaged code reproducing the
prototype bit for bit on 14.2M barcodes of OL26 -- keeps meaning something. A comment in them would break
that, so the findings about them live here. Each was checked against the code and against a run on a seventh
of real OL26 (7,715 oligos, 2,026,357 barcodes); the measurement is given so the next reader need not repeat
it, and knows what a "fix" would cost.

Real, and left alone:

* `fit_rna` freezes `total_rate` at its round-0 value for every outer round. The adjacent comment says why --
  the scale of F and that of the rates are not separately identifiable -- so this is a constraint, not a slip.
* `P(theta')` is never updated by EM: `fit_rna` sets `fit.wrong` from what it was passed, `_rna_step`
  accumulates `others`, and nothing writes it back. It is still derived from the data each round -- the
  smoothed histogram of the activities known so far -- but it is a plug-in, not an estimate. This was a
  real error in `docs/STATISTICS.md`, which listed `P` among the distributions learned by EM; corrected
  on 31 December after a second review pointed at it.
* `fit.share` omits the `w1 * w0 / total` term, biasing the wrong-oligo share down by a factor of (1 - dead).
  `dead` is 0.0007 on OL26, so this is below the noise.
* `fit_dna` line 224, `rate = rate / scale * scale`, is a literal no-op.
* `peak` computes `top` from an unclipped `shift`. Where the summit is interior |shift| <= 0.5 and the clip
  can never bind, so the reviewer's route to it is wrong; but the index is clipped to [1, n-2], so an oligo
  whose likelihood still climbs at a THETA edge gets an unbounded extrapolation. That is 0.04% to 0.76% of
  the oligos of a full OL26 cell type (2.0% on the seventh first measured). `run.analyse` handles it rather
  than touching this file: such an oligo keeps the end of the grid as its activity, which is honest
  censoring, and loses its error, p-value and z instead.
* Barcodes above 1024 (DNA) or 4096 (RNA) are dropped from the nuisance fit without conditioning on the
  truncation. Under 0.01% of barcodes, and scoring still reaches counts up to 131,072.

Raised, and measured to be harmless on these libraries -- in two cases only after the first reason given
here turned out to be wrong, so read the measurement rather than the verdict:

* The switch from the FFT PMF to a Gamma density does not fire where P(y = 0) still matters -- but not for
  the reason first given here, which a second review corrected on 31 December. The condition is
  `mu * g1 + 8 * sqrt(mu * g2) < NFFT / 2` with `NFFT = 8192`, and on an over-amplified replicate the
  binding term is the eight standard deviations, not the mean, so the switch *can* arrive at a modest
  number of molecules. What matters is `mu` in molecules, not `mu * g1` in reads, because P(y = 0) is
  exp(-mu). Measured on OL26's own fits: the switch arrives at mu = 38 to 200 molecules depending on the
  replicate -- GM12878 replicate 3, the most amplified at 32 reads a molecule, is the earliest at 38 --
  where P(y = 0) is between 3e-17 and 1e-87. Benign here with a wide margin. A library amplified to about
  70 reads a molecule would reach it near mu = 11, where P(y = 0) is 2e-5, which is no longer negligible;
  check this before trusting the zero cell on one of those.
* FFT wrap-around in `new_jumps` is reachable in principle; the posterior mass in the wrapping region of
  OL26 is 2.9e-32, and 7.5e-30 of what the step actually sums.
* The `broad` floor does not integrate to 1. Of `(1 - 1e-4) * out + 1e-4 * broad`, only the first factor is
  multiplicative and cancels; the second is an additive term that does not, and is not meant to -- it is
  the floor that stops one barcode moving `log L` without bound. It does not depend on `mu`, and it carries
  a weight of 1e-4, so what it leaves is a relative shift of that order, below everything else noted here.
"""

from __future__ import annotations

__all__ = ["analyse", "build", "fit", "shrink", "write"]


def __getattr__(name):
    """Imported on use, so that a missing numba is an error only for whoever asks for the model."""
    if name == "build":
        from .inputs import build

        return build
    if name == "fit":
        from .fits import fit

        return fit
    if name == "analyse":
        from .run import analyse

        return analyse
    if name == "shrink":
        from .posterior import shrink

        return shrink
    if name == "write":
        from .output import write

        return write
    raise AttributeError(f"module {__name__!r} has no attribute {name!r}")
