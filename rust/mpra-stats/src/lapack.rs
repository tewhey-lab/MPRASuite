//! LAPACK factorisations of small matrices, in the operation order of OpenBLAS 0.3.8 (see `blas`).

use crate::blas::{add_scaled, add_times, add_transposed_times, dot, dot_strided, norm, THREADS};
use crate::linalg::Matrix;

/// Solve r x = b in place for upper triangular `r`, as dtrsm does for each of several right-hand sides:
/// blocks of rows from the bottom up, multiplying by reciprocal pivots.
pub fn solve_upper_many(r: &Matrix, b: &mut [f64]) {
    let n = r.rows;
    let mut solved = n; // rows from here on are done
    for size in block_sizes(n).into_iter().rev() {
        let first = solved - size;
        for i in first..solved {
            if solved < n {
                b[i] -= (solved..n).fold(0.0, |sum, k| r[(i, k)].mul_add(b[k], sum));
            }
        }
        for i in (first..solved).rev() {
            b[i] *= 1.0 / r[(i, i)];
            let x = b[i];
            for k in first..i {
                b[k] = (-x).mul_add(r[(k, i)], b[k]);
            }
        }
        solved = first;
    }
}

/// Solve r x = b in place for upper triangular `r`, as dtrsv does for a single right-hand side.
pub fn solve_upper(r: &Matrix, b: &mut [f64]) {
    for j in (0..r.rows).rev() {
        b[j] /= r[(j, j)];
        let (above, solved) = b.split_at_mut(j);
        add_scaled(above, -solved[0], &r.col(j)[..j]);
    }
}

/// Sizes of the row blocks of a triangular solve, top to bottom: sixteens, then the powers of two of the rest.
fn block_sizes(n: usize) -> Vec<usize> {
    let mut sizes = vec![16; n / 16];
    sizes.extend([8, 4, 2, 1].into_iter().filter(|size| n & size != 0));
    sizes
}

/// Determinant through an LU factorisation with partial pivoting; overwrites `a`.
pub fn lu_determinant(a: &mut Matrix) -> f64 {
    let n = a.rows;
    let mut pivots = vec![0; n];
    lu(a, 0, n, &mut pivots);
    let product = (1..n).fold(a[(0, 0)], |product, i| product * a[(i, i)]);
    let exchanges = (0..n).filter(|&i| pivots[i] != i).count();
    if exchanges.is_multiple_of(2) {
        product
    } else {
        -product
    }
}

/// Half of `n` rounded up to an even number, the size of the first block when a matrix is split.
fn half(n: usize) -> usize {
    (n / 2).div_ceil(2) * 2
}

/// Factorise columns `first..last` of `a` from row `first` down (dgetrf): half of them recursively, the rest
/// in smaller blocks.
fn lu(a: &mut Matrix, first: usize, last: usize, pivots: &mut [usize]) {
    let n = a.rows;
    let mut size = half(last - first);
    if size <= 2 {
        return lu_panel(a, first, last, pivots);
    }
    let (mut start, mut end) = (first, first + size);
    lu(a, start, end, pivots);
    while end < last {
        for j in end..last {
            exchange_rows(a.col_mut(j), pivots, start, end);
            let (left, column) = a.split_before(j);
            solve_unit_lower(left, n, start, end, column);
            for i in end..n {
                column[i] -= (start..end).fold(0.0, |sum, k| left[k * n + i].mul_add(column[k], sum));
            }
        }
        size = next_block(last - start, size);
        (start, end) = (end, last.min(end + size));
        lu_panel(a, start, end, pivots);
        for j in first..start {
            exchange_rows(a.col_mut(j), pivots, start, end);
        }
    }
}

/// Exchange each of the rows `first..last` with its pivot, in order (dlaswp).
fn exchange_rows(column: &mut [f64], pivots: &[usize], first: usize, last: usize) {
    for (row, &pivot) in pivots.iter().enumerate().take(last).skip(first) {
        column.swap(row, pivot);
    }
}

/// Size of the block after one of `size` columns that starts `left` columns before the end: as many as one
/// thread can factorise, in OpenBLAS's estimate, while the others update the remaining columns.
fn next_block(left: usize, size: usize) -> usize {
    let share = 1.0 - (1.0 - 1.0 / THREADS as f64).sqrt();
    let columns = ((left + size) as f64 * share) as usize;
    ((columns + 2) / 2 * 2).min(size)
}

/// Solve l x = b in place over rows `start..end`, with the unit lower triangular `l` below the diagonal of
/// the `n`-row matrix `a`; dtrsm.
fn solve_unit_lower(a: &[f64], n: usize, start: usize, end: usize, b: &mut [f64]) {
    let mut done = start;
    for size in block_sizes(end - start) {
        for i in done..done + size {
            b[i] -= (start..done).fold(0.0, |sum, k| a[k * n + i].mul_add(b[k], sum));
        }
        for k in done..done + size {
            for i in k + 1..done + size {
                b[i] = (-b[k]).mul_add(a[k * n + i], b[i]);
            }
        }
        done += size;
    }
}

/// Solve a x = b for several right-hand sides, in place (dgesv).
pub fn solve_many(mut a: Matrix, b: &mut Matrix) {
    let n = a.rows;
    let mut pivots = vec![0; n];
    lu(&mut a, 0, n, &mut pivots);
    for j in 0..b.cols {
        let column = b.col_mut(j);
        exchange_rows(column, &pivots, 0, n);
        solve_unit_lower(a.data(), n, 0, n, column);
        solve_upper_many(&a, column);
    }
}

/// Unblocked left-looking factorisation, dgetf2.
fn lu_panel(a: &mut Matrix, first: usize, last: usize, pivots: &mut [usize]) {
    let n = a.rows;
    for j in first..last {
        exchange_rows(a.col_mut(j), pivots, first, j);
        let (left, column) = a.split_before(j);
        let left = &left[first * n..];
        let done = j - first;
        for i in 1..done {
            column[first + i] -= dot_strided(i, &left[first + i..], n, &column[first..], 1);
        }
        let (above, below) = column.split_at_mut(j);
        if done > 0 {
            add_times(-1.0, &left[j..], n, &above[first..], below);
        }
        let pivot = (j..n).fold(j, |best, i| if below[i - j].abs() > below[best - j].abs() { i } else { best });
        pivots[j] = pivot;
        let value = below[pivot - j];
        if value == 0.0 {
            continue;
        }
        for k in first..=j {
            a.col_mut(k).swap(j, pivot);
        }
        for x in &mut a.col_mut(j)[j + 1..] {
            *x *= 1.0 / value;
        }
    }
}

/// Replace a symmetric positive definite matrix by its inverse through a Cholesky factorisation (dpotrf and
/// dpotri on the lower triangle). Returns false, leaving garbage, when it is not positive definite.
pub fn invert_positive_definite(a: &mut Matrix) -> bool {
    let n = a.rows;
    if !cholesky(a, 0, n) {
        return false;
    }
    invert_lower(a);
    multiply_by_transpose(a, 0, n);
    for j in 1..n {
        for i in 0..j {
            a[(i, j)] = a[(j, i)];
        }
    }
    true
}

/// Factorise the diagonal block `first..last` into l l', overwriting its lower triangle by l; dpotrf.
fn cholesky(a: &mut Matrix, first: usize, last: usize) -> bool {
    if last - first <= 8 {
        return cholesky_panel(a, first, last);
    }
    for start in (first..last).step_by(half(last - first)) {
        let end = last.min(start + half(last - first));
        if !cholesky(a, start, end) {
            return false;
        }
        for i in end..last {
            for left in (start..end).step_by(2) {
                let right = end.min(left + 2);
                for j in left..right {
                    a[(i, j)] -= (start..left).fold(0.0, |sum, k| a[(i, k)].mul_add(a[(j, k)], sum));
                }
                for j in left..right {
                    a[(i, j)] *= 1.0 / a[(j, j)];
                    for k in j + 1..right {
                        a[(i, k)] = (-a[(i, j)]).mul_add(a[(k, j)], a[(i, k)]);
                    }
                }
            }
        }
        for j in end..last {
            for i in j..last {
                a[(i, j)] -= (start..end).fold(0.0, |sum, k| a[(i, k)].mul_add(a[(j, k)], sum));
            }
        }
    }
    true
}

/// Unblocked left-looking Cholesky factorisation, dpotf2.
fn cholesky_panel(a: &mut Matrix, first: usize, last: usize) -> bool {
    let n = a.rows;
    let mut row = vec![0.0; last - first];
    for j in first..last {
        let done = j - first;
        let (left, column) = a.split_before(j);
        let left = &left[first * n..];
        if done > 0 {
            column[j] -= dot_strided(done, &left[j..], n, &left[j..], n);
        }
        if column[j].is_nan() || column[j] <= 0.0 {
            return false;
        }
        column[j] = column[j].sqrt();
        let pivot = column[j];
        if j + 1 < last {
            for k in 0..done {
                row[k] = left[k * n + j];
            }
            if done > 0 {
                subtract_columns(&left[j + 1..], n, &row[..done], &mut column[j + 1..last]);
            }
            for x in &mut column[j + 1..last] {
                *x *= 1.0 / pivot;
            }
        }
    }
    true
}

/// Invert a lower triangular matrix in place, dtrti2.
fn invert_lower(a: &mut Matrix) {
    let n = a.rows;
    for j in (0..n).rev() {
        a[(j, j)] = 1.0 / a[(j, j)];
        let inverse_pivot = a[(j, j)];
        for i in (j + 1..n).rev() {
            let (column, right) = a.split_after(j);
            let factor = &right[(i - j - 1) * n..(i - j) * n];
            let x = column[i];
            add_scaled(&mut column[i + 1..], x, &factor[i + 1..]);
            column[i] = x * factor[i];
        }
        for x in &mut a.col_mut(j)[j + 1..] {
            *x *= -inverse_pivot;
        }
    }
}

/// Replace the lower triangular diagonal block l in `first..last` by the lower triangle of l'l; dlauum.
fn multiply_by_transpose(a: &mut Matrix, first: usize, last: usize) {
    if last - first <= 4 {
        return multiply_panel_by_transpose(a, first, last);
    }
    for start in (first..last).step_by(half(last - first)) {
        let end = last.min(start + half(last - first));
        for j in first..start {
            for i in j..start {
                a[(i, j)] += (start..end).fold(0.0, |sum, k| a[(k, i)].mul_add(a[(k, j)], sum));
            }
        }
        for j in first..start {
            for i in start..end {
                a[(i, j)] = (i..end).fold(0.0, |sum, k| a[(k, i)].mul_add(a[(k, j)], sum));
            }
        }
        multiply_by_transpose(a, start, end);
    }
}

/// Unblocked version, dlauu2.
fn multiply_panel_by_transpose(a: &mut Matrix, first: usize, last: usize) {
    let n = a.rows;
    let mut row = vec![0.0; last - first];
    for i in first..last {
        let done = i - first;
        let diagonal = a[(i, i)];
        for k in first..=i {
            a[(i, k)] *= diagonal;
        }
        if i + 1 < last {
            let below = a.col(i)[i + 1..last].to_vec();
            a[(i, i)] += dot(&below, &below);
            if done > 0 {
                for k in 0..done {
                    row[k] = a[(i, first + k)];
                }
                add_transposed_times(&a.data()[first * n + i + 1..], n, &below, &mut row[..done]);
                for k in 0..done {
                    a[(i, first + k)] = row[k];
                }
            }
        }
    }
}

/// y -= a x for a row vector `x` that dgemv reads with a stride, which makes it treat the last one to three
/// columns one at a time.
fn subtract_columns(a: &[f64], lda: usize, x: &[f64], y: &mut [f64]) {
    let by_4 = x.len() & !3;
    let vectorised = y.len() & !3;
    let (top, bottom) = y.split_at_mut(vectorised);
    if by_4 > 0 {
        add_times(-1.0, a, lda, &x[..by_4], top);
    }
    for (j, x) in x.iter().enumerate().skip(by_4) {
        add_times(-1.0, &a[j * lda..], lda, std::slice::from_ref(x), top);
    }
    for (i, y) in bottom.iter_mut().enumerate() {
        let row = vectorised + i;
        *y -= x.iter().enumerate().fold(0.0, |sum, (j, x)| a[j * lda + row].mul_add(*x, sum));
    }
}

/// Thin QR factorisation (dgeqr2 and dorg2r), reusing its storage between calls.
pub struct Householder {
    pub q: Matrix,
    pub r: Matrix,
    tau: Vec<f64>,
    projections: Vec<f64>,
}

impl Householder {
    pub fn new(rows: usize, cols: usize) -> Householder {
        Householder {
            q: Matrix::zeros(rows, cols),
            r: Matrix::zeros(cols, cols),
            tau: vec![0.0; cols],
            projections: vec![0.0; cols],
        }
    }

    /// Factorise the matrix that the caller has written into `q`.
    pub fn factorise(&mut self) {
        let n = self.q.cols;
        for i in 0..n {
            let (head, tail) = self.q.col_mut(i)[i..].split_at_mut(1);
            let (alpha, length) = (head[0], norm(tail));
            self.tau[i] = 0.0;
            if length != 0.0 {
                let beta = -hypotenuse(alpha, length).copysign(alpha);
                self.tau[i] = (beta - alpha) / beta;
                let factor = 1.0 / (alpha - beta);
                for x in tail {
                    *x *= factor;
                }
                head[0] = beta;
            }
            let diagonal = std::mem::replace(&mut self.q[(i, i)], 1.0);
            self.reflect_later_columns(i);
            self.q[(i, i)] = diagonal;
        }
        for j in 0..n {
            for i in 0..=j {
                self.r[(i, j)] = self.q[(i, j)];
            }
        }
        for i in (0..n).rev() {
            self.q[(i, i)] = 1.0;
            self.reflect_later_columns(i);
            let tau = self.tau[i];
            for x in &mut self.q.col_mut(i)[i + 1..] {
                *x *= -tau;
            }
            self.q[(i, i)] = 1.0 - tau;
            self.q.col_mut(i)[..i].fill(0.0);
        }
    }

    /// Apply reflector `i`, stored in column `i` from the diagonal down, to the later columns (dlarf).
    fn reflect_later_columns(&mut self, i: usize) {
        let (rows, cols) = (self.q.rows, self.q.cols);
        let tau = self.tau[i];
        if tau == 0.0 {
            return;
        }
        let (reflector, later) = self.q.split_after(i);
        let used = reflector.iter().rposition(|&v| v != 0.0).expect("starts with 1") + 1;
        let reflector = &reflector[i..used];
        let touched = (0..cols - i - 1).rev().find(|&j| later[j * rows..][i..used].iter().any(|&x| x != 0.0));
        let Some(last) = touched else { return };
        let projections = &mut self.projections[..=last];
        projections.fill(0.0);
        add_transposed_times(&later[i..], rows, reflector, projections);
        for (j, projection) in projections.iter().enumerate() {
            add_scaled(&mut later[j * rows..][i..used], -tau * projection, reflector);
        }
    }
}

/// dlapy2.
fn hypotenuse(x: f64, y: f64) -> f64 {
    let (large, small) = (x.abs().max(y.abs()), x.abs().min(y.abs()));
    if small == 0.0 {
        large
    } else {
        let ratio = small / large;
        large * (1.0 + ratio * ratio).sqrt()
    }
}
