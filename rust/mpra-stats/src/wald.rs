//! DESeq2's `nbinomWaldTest()` without a prior on the coefficients, and `results()` without outlier
//! replacement, Cook's distance or independent filtering.

use anyhow::{ensure, Result};
use rayon::prelude::*;

use crate::design::Design;
use crate::glm;
use crate::special::pnorm_upper;
use crate::Counts;

/// Fitted coefficients on the log2 scale, one row per gene; NaN for genes without counts.
pub struct WaldFit {
    design: Design,
    size_factors: Vec<f64>,
    dispersions: Vec<f64>,
    /// Genes x samples, whether the count is zero.
    zero: Vec<bool>,
    pub beta: Vec<f64>,
    pub beta_se: Vec<f64>,
    /// 0 for genes without counts.
    pub iterations: Vec<u32>,
    /// Whether the coefficients converged; false for genes without counts.
    pub converged: Vec<bool>,
    /// Genes whose regression diverged and whose coefficients come from the L-BFGS-B fallback. It stops
    /// about 1e-4 short of the maximum, so the numbers that R gives for them change with the processor.
    pub optimised: Vec<bool>,
}

/// One comparison per gene.
pub struct Results {
    pub lfc: Vec<f64>,
    pub se: Vec<f64>,
    pub stat: Vec<f64>,
    pub pvalue: Vec<f64>,
}

impl WaldFit {
    pub fn new(counts: &Counts, size_factors: &[f64], dispersions: &[f64], design: Design) -> Result<WaldFit> {
        let (n, p) = (counts.genes, design.coefficients());
        let expressed: Vec<usize> = (0..n).filter(|&gene| counts.row(gene).iter().any(|&y| y > 0.0)).collect();
        for &gene in &expressed {
            let value = dispersions[gene];
            ensure!(value.is_finite() && value > 0.0, "dispersions: row {gene} has counts but dispersion {value}");
        }
        let used: Vec<f64> = expressed.iter().map(|&gene| dispersions[gene]).collect();
        let fits = glm::fit(counts, &expressed, size_factors, &used, &design);

        let mut result = WaldFit {
            design,
            size_factors: size_factors.to_vec(),
            dispersions: dispersions.to_vec(),
            zero: (0..n).flat_map(|gene| counts.row(gene).iter().map(|&y| y == 0.0)).collect(),
            beta: vec![f64::NAN; n * p],
            beta_se: vec![f64::NAN; n * p],
            iterations: vec![0; n],
            converged: vec![false; n],
            optimised: vec![false; n],
        };
        for (gene, fit) in expressed.into_iter().zip(fits) {
            result.beta[gene * p..(gene + 1) * p].copy_from_slice(&fit.beta);
            result.beta_se[gene * p..(gene + 1) * p].copy_from_slice(&fit.se);
            result.iterations[gene] = fit.iterations;
            result.converged[gene] = fit.converged;
            result.optimised[gene] = fit.optimised;
        }
        Ok(result)
    }

    pub fn coefficients(&self) -> usize {
        self.design.coefficients()
    }

    /// Test of one coefficient. `compared` marks the samples of the two groups when the coefficient is the
    /// difference between them.
    pub fn coefficient(&self, index: usize, compared: Option<&[bool]>) -> Result<Results> {
        let p = self.coefficients();
        ensure!(index < p, "coefficient {index} does not exist; the design has {p} columns");
        let column = |values: &[f64]| values.iter().skip(index).step_by(p).copied().collect::<Vec<_>>();
        let mut results = Results::new(column(&self.beta), column(&self.beta_se));
        if let Some(samples) = compared {
            let m = self.size_factors.len();
            ensure!(samples.len() == m, "samples: {} values for {m} samples", samples.len());
            self.neutralise_empty(&mut results, samples);
        }
        Ok(results)
    }

    /// Test of a linear combination of coefficients.
    pub fn contrast(&self, weights: &[f64]) -> Result<Results> {
        let p = self.coefficients();
        ensure!(weights.len() == p, "contrast: {} weights for {p} coefficients", weights.len());
        ensure!(weights.iter().any(|&w| w != 0.0), "contrast: every weight is zero");
        ensure!(weights.iter().all(|w| w.is_finite()), "contrast: weights must be finite");
        let (lfc, se) = (0..self.iterations.len())
            .into_par_iter()
            .map(|gene| {
                if self.iterations[gene] == 0 {
                    return (f64::NAN, f64::NAN);
                }
                let beta = &self.beta[gene * p..(gene + 1) * p];
                glm::contrast(beta, &self.size_factors, self.dispersions[gene], &self.design, weights)
            })
            .unzip();
        let mut results = Results::new(lfc, se);
        if weights.iter().any(|&w| w > 0.0) && weights.iter().any(|&w| w < 0.0) {
            // samples to which the coefficients in the contrast contribute
            let involved: Vec<f64> = weights.iter().map(|&w| f64::from(u8::from(w != 0.0))).collect();
            let samples: Vec<bool> = self
                .design
                .rows
                .iter()
                .map(|row| row.iter().map(|&(j, x)| x * involved[j]).sum::<f64>() != 0.0)
                .collect();
            self.neutralise_empty(&mut results, &samples);
        }
        Ok(results)
    }

    /// Genes with counts elsewhere but none in `samples` get log2 fold change 0 and p-value 1; the standard
    /// error keeps its fitted value.
    fn neutralise_empty(&self, results: &mut Results, samples: &[bool]) {
        for (gene, zero) in self.zero.chunks(samples.len()).enumerate() {
            let empty = zero.iter().zip(samples).all(|(&zero, &compared)| zero || !compared);
            if empty && self.iterations[gene] > 0 {
                results.lfc[gene] = 0.0;
                results.stat[gene] = 0.0;
                results.pvalue[gene] = 1.0;
            }
        }
    }
}

impl Results {
    fn new(lfc: Vec<f64>, se: Vec<f64>) -> Results {
        let stat: Vec<f64> = lfc.iter().zip(&se).map(|(lfc, se)| lfc / se).collect();
        let pvalue = stat.iter().map(|z| 2.0 * pnorm_upper(z.abs())).collect();
        Results { lfc, se, stat, pvalue }
    }
}
