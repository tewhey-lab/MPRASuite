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
