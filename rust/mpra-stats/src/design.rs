//! A model matrix with the quantities that do not depend on the gene.

use anyhow::{bail, ensure, Context, Result};

use crate::linalg::{Matrix, Qr};

pub struct Design {
    /// Samples x coefficients.
    pub matrix: Matrix,
    /// Non-zero entries of each sample's row.
    pub rows: Vec<Vec<(usize, f64)>>,
    /// Orthogonal factorisation of `matrix`.
    pub qr: Qr,
    /// Number of distinct rows, i.e. of experimental groups.
    groups: usize,
}

impl Design {
    pub fn new(matrix: Matrix) -> Result<Design> {
        for (row, col) in (0..matrix.rows).flat_map(|i| (0..matrix.cols).map(move |j| (i, j))) {
            ensure!(matrix[(row, col)].is_finite(), "design: entry for sample {row}, column {col} is not finite");
        }
        ensure!(matrix.cols > 0, "design: no columns");
        let qr = Qr::new(&matrix).context("design: the model matrix is not of full rank")?;
        let rows = (0..matrix.rows)
            .map(|i| (0..matrix.cols).map(|j| (j, matrix[(i, j)])).filter(|&(_, value)| value != 0.0).collect())
            .collect::<Vec<Vec<(usize, f64)>>>();
        let mut distinct: Vec<Vec<u64>> =
            (0..matrix.rows).map(|i| (0..matrix.cols).map(|j| (matrix[(i, j)] + 0.0).to_bits()).collect()).collect();
        distinct.sort();
        distinct.dedup();
        Ok(Design { groups: distinct.len(), matrix, rows, qr })
    }

    pub fn samples(&self) -> usize {
        self.matrix.rows
    }

    pub fn coefficients(&self) -> usize {
        self.matrix.cols
    }

    /// Residual degrees of freedom; an error when nothing is left to estimate a dispersion from.
    pub fn residual_df(&self) -> Result<usize> {
        let (m, p) = (self.samples(), self.coefficients());
        if m <= p {
            bail!("design: {m} samples and {p} coefficients leave no replicates to estimate the dispersion");
        }
        Ok(m - p)
    }

    /// Whether every group has its own mean, so that fitted means are group means.
    pub fn is_group_means(&self) -> bool {
        self.groups == self.coefficients()
    }

    pub fn is_intercept_only(&self) -> bool {
        self.coefficients() == 1 && self.matrix.col(0).iter().all(|&x| x == 1.0)
    }
}
