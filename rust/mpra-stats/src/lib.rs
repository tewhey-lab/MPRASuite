//! The parts of DESeq2 1.34.0 that MPRAmodel uses, reimplemented so that they reproduce its numbers: median
//! ratio size factors, dispersions with a local trend, the negative binomial Wald test, and the pieces of R
//! underneath them.
//!
//! Estimates here come from iterative searches that stop at a tolerance. Results agree with R only if the
//! same steps are taken, so constants, starting values and even the order of additions are part of the
//! method and should not be tidied up without rerunning `tests/legacy/stats_oracle.R`. `docs/NUMERICS.md`
//! has the details.

mod blas;
mod design;
mod dispersion;
mod extended;
mod glm;
#[cfg(test)]
mod golden_tests;
mod lapack;
mod lbfgsb;
mod linalg;
mod loess;
mod log2;
mod random;
pub mod special;
pub mod statistics;
mod student;
mod trend;
mod wald;

use anyhow::{bail, ensure, Result};

pub use design::Design;
pub use dispersion::{estimate as estimate_dispersions, Dispersions, FitType};
pub use linalg::Matrix;
pub use log2::log2;
pub use wald::{Results, WaldFit};

/// Run `work` on its own pool of `threads` threads, 0 meaning one per available core. Results do not depend
/// on the number of threads.
pub fn with_threads<T: Send>(threads: usize, work: impl FnOnce() -> Result<T> + Send) -> Result<T> {
    rayon::ThreadPoolBuilder::new().num_threads(threads).build()?.install(work)
}

/// Counts, genes in rows, stored row by row.
pub struct Counts<'a> {
    values: &'a [f64],
    pub genes: usize,
    pub samples: usize,
}

impl<'a> Counts<'a> {
    pub fn new(values: &'a [f64], genes: usize, samples: usize) -> Result<Counts<'a>> {
        ensure!(values.len() == genes * samples, "counts: expected {genes} x {samples} values, got {}", values.len());
        ensure!(genes > 0 && samples > 0, "counts: the matrix is empty ({genes} x {samples})");
        if let Some(at) = values.iter().position(|v| !(v.is_finite() && *v >= 0.0 && v.fract() == 0.0)) {
            bail!("counts: row {}, column {} is {}, not a count", at / samples, at % samples, values[at]);
        }
        Ok(Counts { values, genes, samples })
    }

    pub fn row(&self, gene: usize) -> &[f64] {
        &self.values[gene * self.samples..(gene + 1) * self.samples]
    }

    fn normalised<'b>(&'b self, gene: usize, size_factors: &'b [f64]) -> impl ExactSizeIterator<Item = f64> + 'b {
        self.row(gene).iter().zip(size_factors).map(|(y, s)| y / s)
    }

    /// Error unless there is one positive size factor per sample.
    pub fn check_size_factors(&self, size_factors: &[f64]) -> Result<()> {
        let (n, m) = (size_factors.len(), self.samples);
        ensure!(n == m, "size factors: {n} values for {m} samples");
        if let Some(i) = size_factors.iter().position(|s| !(s.is_finite() && *s > 0.0)) {
            bail!("size factors: value {} of sample {i} is not positive", size_factors[i]);
        }
        Ok(())
    }
}

/// Mean and variance of the normalised counts, and the genes that have any count.
struct RowSummary {
    base_mean: Vec<f64>,
    base_var: Vec<f64>,
    expressed: Vec<usize>,
}

impl RowSummary {
    fn new(counts: &Counts, size_factors: &[f64]) -> RowSummary {
        let mut summary = RowSummary { base_mean: Vec::new(), base_var: Vec::new(), expressed: Vec::new() };
        for gene in 0..counts.genes {
            let mean = extended::row_mean(counts.normalised(gene, size_factors));
            let squares = extended::sum(counts.normalised(gene, size_factors).map(|y| (y - mean) * (y - mean)));
            summary.base_mean.push(mean);
            summary.base_var.push(squares / (counts.samples - 1) as f64);
            if counts.row(gene).iter().any(|&y| y > 0.0) {
                summary.expressed.push(gene);
            }
        }
        summary
    }
}

/// Median-of-ratios size factors (Anders and Huber, 2010) from the genes counted in every sample.
pub fn estimate_size_factors(counts: &Counts) -> Result<Vec<f64>> {
    let log_means: Vec<(usize, f64)> = (0..counts.genes)
        .map(|gene| (gene, extended::row_mean(counts.row(gene).iter().map(|y| y.ln()))))
        .filter(|(_, mean)| mean.is_finite())
        .collect();
    ensure!(!log_means.is_empty(), "size factors: every gene has a zero count in some sample");
    Ok((0..counts.samples)
        .map(|sample| {
            let mut ratios: Vec<f64> =
                log_means.iter().map(|&(gene, mean)| counts.row(gene)[sample].ln() - mean).collect();
            statistics::median(&mut ratios).exp()
        })
        .collect())
}
