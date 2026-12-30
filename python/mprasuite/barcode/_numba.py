"""numba, with a message that says what to install when it is missing.

The barcode model is the one part of MPRASuite that needs numba: its likelihood is a loop over every
barcode of every oligo, which is why it is an optional extra rather than a dependency of the package.
Everything else, including the shipped activity and skew tests, runs without it.
"""

from __future__ import annotations

HINT = (
    "The barcode model needs numba, which is not installed.\n"
    "Install it with one of:\n"
    "    pip install 'mprasuite[barcode-model]'\n"
    "    conda install -c conda-forge numba\n"
    "The rest of MPRASuite, including `mprasuite model`, does not need it."
)

try:
    from numba import njit, prange
except ImportError as exc:  # pragma: no cover - the message is what is tested
    raise ImportError(HINT) from exc

__all__ = ["njit", "prange"]
