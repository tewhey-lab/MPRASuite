"""Reference values for the matrix kernels in rust/mpra-stats (blas.rs, lapack.rs), from the original library.

    OPENBLAS_CORETYPE=SkylakeX OPENBLAS_NUM_THREADS=4 python openblas.py ROOT > openblas.tsv

ROOT is the unpacked file system of the legacy pipeline's R container (OpenBLAS 0.3.8). Needs four cores with
AVX-512. The inputs come from `entry` and `vector`, which golden_tests.rs repeats.
"""

import ctypes
import sys
from pathlib import Path

import numpy as np

libraries = Path(sys.argv[1]) / "usr/lib/x86_64-linux-gnu"
for dependency in ("libquadmath.so.0", "libgfortran.so.5"):
    ctypes.CDLL(str(libraries / dependency), mode=ctypes.RTLD_GLOBAL)
blas = ctypes.CDLL(str(libraries / "openblas-pthread/libopenblasp-r0.3.8.so"))
blas.openblas_get_corename.restype = ctypes.c_char_p
blas.ddot_.restype = blas.dnrm2_.restype = ctypes.c_double
settings = (blas.openblas_get_corename(), blas.openblas_get_num_threads())
if settings != (b"SkylakeX", 4):
    sys.exit(f"OpenBLAS runs with {settings}, not with the SkylakeX kernels and 4 threads")


def entry(i, j):
    return ((31 * i * i + 57 * j * j + 13 * i * j + 37 * i + 101 * j) % 211 - 105) / 64


def vector(n, seed):
    return np.array([entry(i, seed) / (i + 3) for i in range(n)])


def matrix(rows, cols):
    return np.array([[entry(i, j) for j in range(cols)] for i in range(rows)], order="F")


def call(name, *arguments):
    """Call a Fortran routine, which takes everything by reference."""

    def reference(value):
        if isinstance(value, np.ndarray):
            return ctypes.c_void_p(value.ctypes.data)
        if isinstance(value, bytes):
            return value
        return ctypes.byref(ctypes.c_double(value) if isinstance(value, float) else ctypes.c_int(value))

    return getattr(blas, name + "_")(*map(reference, arguments))


def write(kernel, size, values):
    for index, value in enumerate(np.ravel(values)):
        print(kernel, size, index, f"{value:.17g}", sep="\t")


def edge(a):
    """First column and diagonal."""
    return np.concatenate([a[:, 0], np.diag(a)])


print("kernel", "size", "index", "value", sep="\t")
for n in (1, 3, 4, 7, 8, 15, 16, 17, 31, 32, 50, 67):
    x, y = vector(n, 1), vector(n, 2)
    write("dot", n, call("ddot", n, x, 1, y, 1))
    write("dot_strided", n, call("ddot", n, vector(5 * n, 1), 5, vector(3 * n, 2), 3))
    write("norm", n, call("dnrm2", n, x, 1))
for rows in (4, 5, 6, 7, 20, 23):
    for cols in (1, 2, 3, 4, 7):
        a = np.asfortranarray(vector(rows * cols, 3).reshape(rows, cols, order="F"))
        y = vector(cols, 4)
        call("dgemv", b"T", rows, cols, 1.0, a, rows, vector(rows, 5), 1, 1.0, y, 1)
        write("add_transposed_times", 100 * rows + cols, y)
        y = vector(rows, 6)
        call("dgemv", b"N", rows, cols, -1.0, a, rows, vector(cols, 7), 1, 1.0, y, 1)
        write("add_times", 100 * rows + cols, y)
# long enough to be split between threads
rows, cols = 3111, 3
a = np.asfortranarray(vector(rows * cols, 3).reshape(rows, cols, order="F"))
y = np.zeros(rows)
call("dgemv", b"N", rows, cols, 1.0, a, rows, vector(cols, 7), 1, 1.0, y, 1)
write("threaded_times", rows, y[[*range(775, 779), *range(1554, 1557), *range(2331, 2335), 3110]])

for p in (5, 6, 7, 8, 9, 12, 16, 17, 24, 39):
    x = matrix(p + 9, p)
    weights = np.array([1 + 29 * i % 17 for i in range(p + 9)]) / 8
    s = np.asfortranarray(x.T @ (x * weights[:, None]))  # exact
    pivots, info = np.zeros(p, np.int32), np.zeros(1, np.int32)

    lu = s.copy(order="F")
    call("dgetrf", p, p, lu, p, pivots, info)
    determinant = lu[0, 0]
    for i in range(1, p):
        determinant *= lu[i, i]
    swaps = np.count_nonzero(pivots != np.arange(1, p + 1))
    write("determinant", p, -determinant if swaps % 2 else determinant)

    solution = np.eye(p, order="F")
    call("dgesv", p, p, s.copy(order="F"), p, pivots, solution, p, info)
    write("solve", p, edge(solution))

    inverse = s.copy(order="F")
    call("dpotrf", b"L", p, inverse, p, info)
    assert info[0] == 0, f"matrix of size {p} is not positive definite"
    call("dpotri", b"L", p, inverse, p, info)
    write("inverse", p, edge(inverse))

    q, tau, work = x.copy(order="F"), np.zeros(p), np.zeros(4096)
    call("dgeqrf", p + 9, p, q, p + 9, tau, work, len(work), info)
    write("qr_r", p, np.concatenate([np.diag(q), q[:p, p - 1]]))
    call("dorgqr", p + 9, p, p, q, p + 9, tau, work, len(work), info)
    write("qr_q", p, q[:, p - 1])
