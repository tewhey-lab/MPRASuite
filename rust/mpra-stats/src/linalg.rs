//! A small column-major matrix and the operations of R and Armadillo on it.

use anyhow::{bail, Result};

use crate::blas::{add_scaled, dot, norm};
use crate::lapack;

#[derive(Clone, Debug, PartialEq)]
pub struct Matrix {
    pub rows: usize,
    pub cols: usize,
    data: Vec<f64>,
}

impl std::ops::Index<(usize, usize)> for Matrix {
    type Output = f64;
    #[inline]
    fn index(&self, (row, col): (usize, usize)) -> &f64 {
        &self.data[col * self.rows + row]
    }
}

impl std::ops::IndexMut<(usize, usize)> for Matrix {
    #[inline]
    fn index_mut(&mut self, (row, col): (usize, usize)) -> &mut f64 {
        &mut self.data[col * self.rows + row]
    }
}

impl Matrix {
    pub fn zeros(rows: usize, cols: usize) -> Matrix {
        Matrix { rows, cols, data: vec![0.0; rows * cols] }
    }

    pub fn from_fn(rows: usize, cols: usize, value: impl Fn(usize, usize) -> f64) -> Matrix {
        let mut matrix = Matrix::zeros(rows, cols);
        for col in 0..cols {
            for row in 0..rows {
                matrix[(row, col)] = value(row, col);
            }
        }
        matrix
    }

    /// All elements, column by column.
    pub fn data(&self) -> &[f64] {
        &self.data
    }

    pub fn col(&self, col: usize) -> &[f64] {
        &self.data[col * self.rows..(col + 1) * self.rows]
    }

    pub fn col_mut(&mut self, col: usize) -> &mut [f64] {
        &mut self.data[col * self.rows..(col + 1) * self.rows]
    }

    /// The columns before `col`, and `col` itself.
    pub fn split_before(&mut self, col: usize) -> (&[f64], &mut [f64]) {
        let (left, right) = self.data.split_at_mut(col * self.rows);
        (left, &mut right[..self.rows])
    }

    /// Column `col`, and the columns after it.
    pub fn split_after(&mut self, col: usize) -> (&mut [f64], &mut [f64]) {
        let (left, right) = self.data.split_at_mut((col + 1) * self.rows);
        (&mut left[col * self.rows..], right)
    }

    pub fn fill(&mut self, value: f64) {
        self.data.fill(value);
    }

    /// Matrix product (dgemm): every element accumulated in order with fused multiply-adds.
    pub fn times(&self, other: &Matrix) -> Matrix {
        assert_eq!(self.cols, other.rows);
        Matrix::from_fn(self.rows, other.cols, |i, j| {
            (0..self.cols).fold(0.0, |sum, k| self[(i, k)].mul_add(other[(k, j)], sum))
        })
    }
}

/// Product of square matrices as Armadillo computes it: written out up to 4 x 4, dgemm otherwise.
pub fn square_product(a: &Matrix, b: &Matrix) -> Matrix {
    if a.rows > 4 {
        return a.times(b);
    }
    Matrix::from_fn(a.rows, a.rows, |i, j| (0..a.rows).fold(0.0, |sum, k| sum + a[(i, k)] * b[(k, j)]))
}

/// Orthogonal factorisation of a full-rank matrix as R's `qr()`, `qr.Q()` and `qr.R()` give it (LINPACK
/// dqrdc2 and dqrsl).
pub struct Qr {
    pub q: Matrix,
    pub r: Matrix,
}

impl Qr {
    /// Fails when a column is a linear combination of the ones before it, judged by R's tolerance of 1e-7.
    pub fn new(matrix: &Matrix) -> Result<Qr> {
        const TOLERANCE: f64 = 1e-7;
        let (n, p) = (matrix.rows, matrix.cols);
        if n < p {
            bail!("more columns ({p}) than rows ({n})");
        }
        let mut a = matrix.clone();
        let mut r = Matrix::zeros(p, p);
        for l in 0..p {
            let original = norm(matrix.col(l));
            let length = norm(&a.col(l)[l..]);
            if original == 0.0 {
                bail!("column {l} is zero for every sample");
            }
            if length < TOLERANCE * original {
                bail!("column {l} is a linear combination of the columns before it");
            }
            for i in 0..l {
                r[(i, l)] = a[(i, l)];
            }
            if l == n - 1 {
                r[(l, l)] = a[(l, l)];
                a[(l, l)] = 0.0; // a single remaining row needs no reflection
                break;
            }
            let length = if a[(l, l)] < 0.0 { -length } else { length };
            r[(l, l)] = -length;
            let (reflector, later) = a.split_after(l);
            let reflector = &mut reflector[l..];
            for x in reflector.iter_mut() {
                *x *= 1.0 / length;
            }
            reflector[0] += 1.0;
            for column in later.chunks_mut(n) {
                reflect(reflector, &mut column[l..]);
            }
        }
        let mut q = Matrix::from_fn(n, p, |i, j| f64::from(u8::from(i == j)));
        for j in 0..p {
            for l in (0..p).rev().filter(|&l| a[(l, l)] != 0.0) {
                reflect(&a.col(l)[l..], &mut q.col_mut(j)[l..]);
            }
        }
        Ok(Qr { q, r })
    }
}

/// Householder reflection whose vector has its scale factor in front.
fn reflect(reflector: &[f64], column: &mut [f64]) {
    let t = -dot(reflector, column) / reflector[0];
    add_scaled(column, t, reflector);
}

/// Least-squares coefficients for a full-rank design given by its columns, equilibrated first.
pub fn least_squares(columns: &[Vec<f64>], response: &[f64]) -> Vec<f64> {
    let scale: Vec<f64> = columns.iter().map(|c| norm(c)).collect();
    let design = Matrix::from_fn(response.len(), columns.len(), |i, j| columns[j][i] / scale[j]);
    let qr = Qr::new(&design).expect("local design has full rank");
    let mut solution: Vec<f64> = (0..columns.len()).map(|j| dot(qr.q.col(j), response)).collect();
    lapack::solve_upper(&qr.r, &mut solution);
    solution.iter().zip(&scale).map(|(x, s)| x / s).collect()
}

/// R's `solve(a)` (LAPACK dgesv).
pub fn solve(a: &Matrix) -> Matrix {
    let mut inverse = Matrix::from_fn(a.rows, a.rows, |i, j| f64::from(u8::from(i == j)));
    lapack::solve_many(a.clone(), &mut inverse);
    inverse
}

/// Bounds outside which Armadillo distrusts its closed forms for matrices up to 4 x 4.
const SMALLEST_DETERMINANT: f64 = f64::EPSILON;
const LARGEST_DETERMINANT: f64 = 1.0 / f64::EPSILON;

/// Determinant as Armadillo computes it: closed form up to 4 x 4, LU factorisation otherwise.
pub fn determinant(a: &Matrix) -> f64 {
    if a.rows <= 4 {
        let value = small_determinant(a);
        if value.abs() > SMALLEST_DETERMINANT && value.abs() < LARGEST_DETERMINANT {
            return value;
        }
    }
    lapack::lu_determinant(&mut a.clone())
}

fn small_determinant(a: &Matrix) -> f64 {
    let x = |i, j| a[(i, j)];
    match a.rows {
        1 => x(0, 0),
        2 => x(0, 0) * x(1, 1) - x(0, 1) * x(1, 0),
        3 => {
            x(0, 0) * (x(2, 2) * x(1, 1) - x(2, 1) * x(1, 2)) - x(1, 0) * (x(2, 2) * x(0, 1) - x(2, 1) * x(0, 2))
                + x(2, 0) * (x(1, 2) * x(0, 1) - x(1, 1) * x(0, 2))
        }
        _ => {
            // (columns of rows 0 and 1, columns of rows 2 and 3, sign), in Armadillo's order of addition
            const TERMS: [([usize; 2], [usize; 2], f64); 24] = [
                ([3, 2], [1, 0], 1.0),
                ([2, 3], [1, 0], -1.0),
                ([3, 1], [2, 0], -1.0),
                ([1, 3], [2, 0], 1.0),
                ([2, 1], [3, 0], 1.0),
                ([1, 2], [3, 0], -1.0),
                ([3, 2], [0, 1], -1.0),
                ([2, 3], [0, 1], 1.0),
                ([3, 0], [2, 1], 1.0),
                ([0, 3], [2, 1], -1.0),
                ([2, 0], [3, 1], -1.0),
                ([0, 2], [3, 1], 1.0),
                ([3, 1], [0, 2], 1.0),
                ([1, 3], [0, 2], -1.0),
                ([3, 0], [1, 2], -1.0),
                ([0, 3], [1, 2], 1.0),
                ([1, 0], [3, 2], 1.0),
                ([0, 1], [3, 2], -1.0),
                ([2, 1], [0, 3], -1.0),
                ([1, 2], [0, 3], 1.0),
                ([2, 0], [1, 3], 1.0),
                ([0, 2], [1, 3], -1.0),
                ([1, 0], [2, 3], -1.0),
                ([0, 1], [2, 3], 1.0),
            ];
            TERMS.iter().fold(0.0, |sum, (upper, lower, sign)| {
                sum + sign * ((x(0, upper[0]) * x(1, upper[1])) * (x(2, lower[0]) * x(3, lower[1])))
            })
        }
    }
}

/// Inverse of a symmetric positive definite matrix as Armadillo computes it: closed form up to 4 x 4 when
/// that is accurate, Cholesky factorisation otherwise.
pub fn inverse(a: &Matrix) -> Matrix {
    if let Some(inverse) = small_inverse(a) {
        return inverse;
    }
    let mut inverse = a.clone();
    if lapack::invert_positive_definite(&mut inverse) {
        inverse
    } else {
        // singular to working precision; NaN stops the fit instead of returning a wrong number
        Matrix::from_fn(a.rows, a.rows, |_, _| f64::NAN)
    }
}

fn small_inverse(a: &Matrix) -> Option<Matrix> {
    let n = a.rows;
    if n > 4 {
        return None;
    }
    if n == 1 {
        return Some(Matrix::from_fn(1, 1, |_, _| 1.0 / a[(0, 0)]));
    }
    let determinant = small_determinant(a);
    if determinant.abs() < SMALLEST_DETERMINANT || determinant.abs() > LARGEST_DETERMINANT {
        return None;
    }
    let inverse = Matrix::from_fn(n, n, |i, j| cofactor(a, j, i) / determinant);
    let check = (0..n).fold(0.0, |sum, k| sum + a[(0, k)] * inverse[(k, 0)]);
    (n == 2 || (1.0 - check).abs() < 1e-10).then_some(inverse)
}

/// Signed minor of a 2 x 2 to 4 x 4 matrix.
fn cofactor(a: &Matrix, row: usize, col: usize) -> f64 {
    const OTHERS: [[usize; 3]; 4] = [[1, 2, 3], [0, 2, 3], [0, 1, 3], [0, 1, 2]];
    /// Columns taken from the three remaining rows, in Armadillo's order of addition.
    const TERMS: [([usize; 3], f64); 6] =
        [([1, 2, 0], 1.0), ([2, 1, 0], -1.0), ([2, 0, 1], 1.0), ([0, 2, 1], -1.0), ([1, 0, 2], -1.0), ([0, 1, 2], 1.0)];
    let (rows, cols) = (OTHERS[row], OTHERS[col]);
    let x = |i: usize, j: usize| a[(rows[i], cols[j])];
    let minor = match a.rows {
        2 => x(0, 0),
        3 => x(0, 0) * x(1, 1) - x(0, 1) * x(1, 0),
        _ => TERMS.iter().fold(0.0, |sum, (j, sign)| sum + sign * (x(0, j[0]) * x(1, j[1]) * x(2, j[2]))),
    };
    if (row + col) % 2 == 1 {
        -minor
    } else {
        minor
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    /// Numbers between -1 and 1; which ones does not matter.
    fn some_matrix(size: usize, state: &mut u64) -> Matrix {
        let mut matrix = Matrix::zeros(size, size);
        for i in 0..size * size {
            *state = state.wrapping_mul(6364136223846793005).wrapping_add(1442695040888963407);
            matrix[(i / size, i % size)] = (*state >> 33) as f64 / (1u64 << 30) as f64 - 1.0;
        }
        matrix
    }

    /// The closed forms decide the last digits of old results. Each of their terms must be right.
    #[test]
    fn closed_forms_agree_with_factorisations() {
        let mut state = 1;
        for size in 1..=4 {
            for _ in 0..50 {
                let a = some_matrix(size, &mut state);
                let (closed, factorised) = (small_determinant(&a), lapack::lu_determinant(&mut a.clone()));
                assert!((closed - factorised).abs() < 1e-12, "{closed} and {factorised} for {a:?}");

                let positive = Matrix::from_fn(size, size, |i, j| {
                    (0..size).map(|k| a[(i, k)] * a[(j, k)]).sum::<f64>() + if i == j { 1.0 } else { 0.0 }
                });
                let closed = small_inverse(&positive).expect("a matrix far from singular");
                let mut factorised = positive.clone();
                assert!(lapack::invert_positive_definite(&mut factorised));
                for (x, y) in closed.data().iter().zip(factorised.data()) {
                    assert!((x - y).abs() < 1e-12, "{x} and {y} for {positive:?}");
                }
            }
        }
    }
}
