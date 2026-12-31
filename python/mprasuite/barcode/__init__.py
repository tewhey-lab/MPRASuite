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
* `P(theta')` is never updated by EM: `others` is accumulated and then only summed. It is still derived from
  the data each round, but `docs/STATISTICS.md` overstates it by saying everything is learned by EM.
* `fit.share` omits the `w1 * w0 / total` term, biasing the wrong-oligo share down by a factor of (1 - dead).
  `dead` is 0.0007 on OL26, so this is below the noise.
* `fit_dna` line 224, `rate = rate / scale * scale`, is a literal no-op.
* `peak` computes `top` from an unclipped `shift`. Where the summit is interior |shift| <= 0.5 and the clip
  can never bind, so the reviewer's route to it is wrong; but the index is clipped to [1, n-2], so an oligo
  whose likelihood still climbs at a THETA edge gets an unbounded extrapolation. That is 2.0% of OL26, and
  `run.analyse` now refuses to report an activity for those rather than touching this file.
* Barcodes above 1024 (DNA) or 4096 (RNA) are dropped from the nuisance fit without conditioning on the
  truncation. Under 0.01% of barcodes, and scoring still reaches counts up to 131,072.

Checked and found NOT to be problems, despite being raised:

* The switch from the FFT PMF to a Gamma density at y = 0 cannot fire at low mu: it also requires mu < 200,
  and jumps are capped, so the mean count must exceed 50 (RNA) or 207 (DNA) before it triggers.
* FFT wrap-around in `new_jumps` is reachable in principle; the posterior mass in the wrapping region of
  OL26 is 2.9e-32, and 7.5e-30 of what the step actually sums.
* The `broad` floor does not integrate to 1, but the same constant multiplies every mu and cancels in every
  ratio and in the EM.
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
