//! BLAS kernels in the operation order of OpenBLAS 0.3.8 for AVX-512 Skylake processors with four threads.
//!
//! DESeq2's dispersion search stops at a tolerance, and which side of it a gene falls on depends on the last
//! bits of its fitted counts and Cox-Reid term. Those come from this library (it is the one in the container
//! that produced the ENCODE files), so textbook loops take a different number of steps for about one gene in
//! three hundred and shift the dispersion trend of all genes by 1e-9 to 1e-7. The loops here and in `lapack`
//! add the same numbers in the same order. Processor and number of threads are those that reproduce every
//! digit of the OL26 activity files. The order is exact for matrices with fewer than 40 columns; beyond that
//! only rounding differs.
//!
//! Matrices are column-major slices with a leading dimension, as in BLAS.

use crate::extended::Extended;

/// OpenBLAS splits matrices by the number of threads, which changes the order of additions. This is not the
/// number of threads used here.
pub const THREADS: usize = 4;

/// a * b + c with one rounding.
#[inline(always)]
fn fma(a: f64, b: f64, c: f64) -> f64 {
    a.mul_add(b, c)
}

/// ddot of contiguous vectors.
pub fn dot(x: &[f64], y: &[f64]) -> f64 {
    let n = x.len();
    let (by_32, by_16) = (n & !31, n & !15);
    let mut total = 0.0;
    if by_16 > 0 {
        let mut wide = [[0.0; 8]; 4];
        for i in (0..by_32).step_by(32) {
            for (a, lanes) in wide.iter_mut().enumerate() {
                for (l, sum) in lanes.iter_mut().enumerate() {
                    let at = i + 8 * a + l;
                    *sum = fma(x[at], y[at], *sum);
                }
            }
        }
        let mut sums = wide.map(|lanes| std::array::from_fn::<f64, 4, _>(|l| lanes[l] + lanes[l + 4]));
        for i in (by_32..by_16).step_by(16) {
            for (a, lanes) in sums.iter_mut().enumerate() {
                for (l, sum) in lanes.iter_mut().enumerate() {
                    let at = i + 4 * a + l;
                    *sum = fma(x[at], y[at], *sum);
                }
            }
        }
        let lane = |l: usize| sums[0][l] + sums[1][l] + sums[2][l] + sums[3][l];
        total = (lane(0) + lane(2)) + (lane(1) + lane(3));
    }
    for i in by_16..n {
        total = fma(y[i], x[i], total);
    }
    total
}

/// ddot of vectors with strides, `n` terms starting at the beginning of each slice.
pub fn dot_strided(n: usize, x: &[f64], step_x: usize, y: &[f64], step_y: usize) -> f64 {
    let term = |i: usize| (y[i * step_y], x[i * step_x]);
    let by_4 = n & !3;
    let (mut even, mut odd) = (0.0, 0.0);
    for i in (0..by_4).step_by(4) {
        let pair = |first: usize| {
            let ((a, b), (c, d)) = (term(first), term(first + 2));
            fma(a, b, c * d)
        };
        even += pair(i);
        odd += pair(i + 1);
    }
    for i in by_4..n {
        let (a, b) = term(i);
        even = fma(a, b, even);
    }
    even + odd
}

/// daxpy: y += factor * x.
#[inline]
pub fn add_scaled(y: &mut [f64], factor: f64, x: &[f64]) {
    for (y, x) in y.iter_mut().zip(x) {
        *y = fma(factor, *x, *y);
    }
}

/// dnrm2, computed in x87 extended precision.
pub fn norm(x: &[f64]) -> f64 {
    let mut sums = [Extended::default(); 4];
    let by_8 = x.len() & !7;
    for (i, &x) in x.iter().enumerate() {
        let sum = &mut sums[if i < by_8 { i % 4 } else { 0 }];
        *sum = *sum + Extended::from(x) * Extended::from(x);
    }
    let [a, b, c, d] = sums;
    (d + (b + (c + a))).sqrt().to_f64()
}

/// dgemv 'T' with a unit factor: y += a' x, where `a` has as many rows as `x`.
pub fn add_transposed_times(a: &[f64], lda: usize, x: &[f64], y: &mut [f64]) {
    let (m, n) = (x.len(), y.len());
    let by_4 = m & !3;
    for (j, y) in y.iter_mut().enumerate() {
        let column = &a[j * lda..j * lda + m];
        // columns are taken by four, then a pair, then a single one, each with its own kernel
        let mut lanes = [0.0; 4];
        if j < n & !3 {
            for i in 0..by_4 {
                lanes[i % 4] = fma(column[i], x[i], lanes[i % 4]);
            }
        } else if j < n & !1 {
            for i in 0..by_4 {
                lanes[i % 2] += column[i] * x[i];
            }
        } else {
            for i in 0..by_4 {
                lanes[i % 4] += column[i] * x[i];
            }
        }
        *y += (lanes[0] + lanes[2]) + (lanes[1] + lanes[3]);
        let (c, x) = (&column[by_4..], &x[by_4..]);
        match c.len() {
            0 => {}
            1 => *y = fma(c[0], x[0], *y),
            2 => *y += fma(c[0], x[0], c[1] * x[1]),
            _ => *y += fma(c[2], x[2], fma(c[0], x[0], c[1] * x[1])),
        }
    }
}

/// dgemv 'N' with a unit factor of either `sign`: y += sign * a x, `a` having as many rows as `y`.
pub fn add_times(sign: f64, a: &[f64], lda: usize, x: &[f64], y: &mut [f64]) {
    let by_4 = y.len() & !3;
    for (i, y) in y.iter_mut().enumerate() {
        *y = add_row_times(sign, |j| a[j * lda + i], x, *y, i < by_4);
    }
}

/// One element of dgemv 'N', y + sign * row . x. Rows go through a vectorised kernel in blocks of four; the
/// last one to three go through a scalar loop that adds in another order.
#[inline]
pub fn add_row_times(sign: f64, row: impl Fn(usize) -> f64, x: &[f64], mut y: f64, in_block: bool) -> f64 {
    let n = x.len();
    if !in_block {
        return fma(sign, (0..n).fold(0.0, |sum, j| fma(row(j), x[j], sum)), y);
    }
    let pair = |j: usize| fma(row(j), x[j], row(j + 1) * x[j + 1]);
    let mut j = 0;
    while j + 4 <= n {
        y = fma(fma(row(j + 3), x[j + 3], fma(row(j + 2), x[j + 2], pair(j))), sign, y);
        j += 4;
    }
    if j + 2 <= n {
        y = fma(pair(j), sign, y);
        j += 2;
    }
    if j < n {
        y += row(j) * (x[j] * sign);
    }
    y
}

/// Whether dgemv 'N' handles a row of a `rows` x `cols` matrix in a block of four. Every thread takes a run
/// of rows if the matrix is large, and the last one to three rows of each run are left over.
pub fn in_block(row: usize, rows: usize, cols: usize) -> bool {
    let threads = if rows * cols < 9216 { 1 } else { THREADS };
    let (mut start, mut width) = (0, 0);
    for threads_left in (1..=threads).rev() {
        start += width;
        width = (rows - start).div_ceil(threads_left);
        if row < start + width {
            break;
        }
    }
    row - start < width & !3
}
