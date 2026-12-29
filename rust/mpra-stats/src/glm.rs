//! Negative binomial regression of one gene at a time with a log link: DESeq2's `fitNbinomGLMs` with its
//! default wide prior, i.e. iteratively reweighted least squares with a small ridge penalty, and L-BFGS-B
//! for the genes on which that fails.

use rayon::prelude::*;

use crate::blas::{add_times, add_transposed_times};
use crate::design::Design;
use crate::extended::{row_mean, sum};
use crate::lapack::{solve_upper, solve_upper_many, Householder};
use crate::lbfgsb;
use crate::linalg::{inverse, solve, square_product, Matrix};
use crate::log2::log2;
use crate::special::{ln_dnbinom_mu, ln_dnorm, power};
use crate::Counts;

/// Prior precision of every coefficient on the log2 scale (a standard deviation of 1000).
const RIDGE_LOG2: f64 = 1e-6;
/// `log2(exp(1))`.
pub const LOG2_E: f64 = std::f64::consts::LOG2_E;
const MAX_ITERATIONS: u32 = 100;
const TOLERANCE: f64 = 1e-8;
/// Lower bound of a fitted count.
pub const MIN_MU: f64 = 0.5;
/// Coefficients beyond this value count as diverged (natural log in the regression, log2 in the optimiser).
const LARGE: f64 = 30.0;

fn ridge() -> f64 {
    let ln2 = std::f64::consts::LN_2;
    RIDGE_LOG2 / (ln2 * ln2)
}

/// Fit of one gene, coefficients on the log2 scale.
pub struct GeneFit {
    pub beta: Vec<f64>,
    pub se: Vec<f64>,
    pub mu: Vec<f64>,
    pub iterations: u32,
    pub converged: bool,
    /// Whether the regression failed and the coefficients come from L-BFGS-B.
    pub optimised: bool,
}

/// Fit the genes `rows`, with one dispersion each.
pub fn fit(
    counts: &Counts, rows: &[usize], size_factors: &[f64], dispersions: &[f64], design: &Design,
) -> Vec<GeneFit> {
    let start = Start::new(design);
    rows.par_iter()
        .zip(dispersions)
        .map_init(
            || Regression::new(design, size_factors),
            |regression, (&row, &dispersion)| {
                let y = counts.row(row);
                if design.is_intercept_only() {
                    return mean_only(y, size_factors, dispersion);
                }
                let first = start.beta(y, size_factors);
                regression.fit(y, dispersion, &first)
            },
        )
        .collect()
}

/// Closed form for the design `~ 1`.
fn mean_only(y: &[f64], size_factors: &[f64], dispersion: f64) -> GeneFit {
    let beta = log2(row_mean(y.iter().zip(size_factors).map(|(y, s)| y / s)));
    let mu: Vec<f64> = size_factors.iter().map(|s| s * power(2.0, beta)).collect();
    let information = sum(mu.iter().map(|&mu| variance_weight(mu, dispersion)));
    let se = LOG2_E * power(information, -1.0).sqrt();
    GeneFit { beta: vec![beta], se: vec![se], mu, iterations: 1, converged: true, optimised: false }
}

/// (mu^-1 + dispersion)^-1, the weight of an observation on the log scale, as DESeq2's R code writes it.
fn variance_weight(mu: f64, dispersion: f64) -> f64 {
    power(power(mu, -1.0) + dispersion, -1.0)
}

/// x beta.
fn linear_predictor(x: &Matrix, beta: &[f64], eta: &mut [f64]) {
    eta.fill(0.0);
    add_times(1.0, x.data(), x.rows, beta, eta);
}

/// Starting values: least squares on log(normalised count + 0.1).
struct Start<'a> {
    q: &'a Matrix,
    r: &'a Matrix,
}

impl<'a> Start<'a> {
    fn new(design: &'a Design) -> Start<'a> {
        Start { q: &design.qr.q, r: &design.qr.r }
    }

    /// On the natural log scale.
    fn beta(&self, y: &[f64], size_factors: &[f64]) -> Vec<f64> {
        let logs: Vec<f64> = y.iter().zip(size_factors).map(|(y, s)| (y / s + 0.1).ln()).collect();
        let mut beta: Vec<f64> = (0..self.q.cols)
            .map(|j| self.q.col(j).iter().zip(&logs).fold(0.0, |sum, (q, y)| q.mul_add(*y, sum)))
            .collect();
        solve_upper_many(self.r, &mut beta);
        beta
    }
}

struct Regression<'a> {
    design: &'a Design,
    size_factors: &'a [f64],
    ridge: f64,
    qr: Householder,
    mu: Vec<f64>,
    eta: Vec<f64>,
    weights: Vec<f64>,
    /// Weighted working response, followed by zeros for the ridge rows.
    response: Vec<f64>,
}

impl<'a> Regression<'a> {
    fn new(design: &'a Design, size_factors: &'a [f64]) -> Regression<'a> {
        let (m, p) = (design.samples(), design.coefficients());
        Regression {
            design,
            size_factors,
            ridge: ridge(),
            qr: Householder::new(m + p, p),
            mu: vec![0.0; m],
            eta: vec![0.0; m],
            weights: vec![0.0; m],
            response: vec![0.0; m + p],
        }
    }

    fn fit(&mut self, y: &[f64], dispersion: f64, start: &[f64]) -> GeneFit {
        let (beta, iterations) = self.iterate(y, dispersion, start);
        let covariance = self.covariance(dispersion);
        let variances: Vec<f64> = (0..beta.len()).map(|j| covariance[(j, j)]).collect();
        let converged = iterations < MAX_ITERATIONS;
        let stable = !beta.iter().any(|b| b.is_nan());
        if !converged || !stable || variances.iter().any(|&v| v <= 0.0) {
            return self.optimise(y, dispersion, &beta, start, iterations);
        }
        GeneFit {
            mu: self.fitted(&beta),
            beta: beta.iter().map(|b| LOG2_E * b).collect(),
            se: variances.iter().map(|v| LOG2_E * v.max(0.0).sqrt()).collect(),
            iterations,
            converged,
            optimised: false,
        }
    }

    /// Fitted counts for natural-log coefficients. R multiplies all genes at once (dgemm), so the terms are
    /// added in another order than within the iterations.
    fn fitted(&self, beta: &[f64]) -> Vec<f64> {
        let x = &self.design.matrix;
        self.size_factors
            .iter()
            .enumerate()
            .map(|(i, s)| s * beta.iter().enumerate().fold(0.0, |sum, (j, b)| x[(i, j)].mul_add(*b, sum)).exp())
            .collect()
    }

    /// Set the bounded fitted counts for natural-log coefficients `beta`.
    fn set_mu(&mut self, beta: &[f64]) {
        linear_predictor(&self.design.matrix, beta, &mut self.eta);
        for ((mu, eta), s) in self.mu.iter_mut().zip(&self.eta).zip(self.size_factors) {
            let v = s * eta.exp();
            *mu = if v < MIN_MU { MIN_MU } else { v };
        }
    }

    /// Reweighted least squares: natural-log coefficients and the number of iterations, which is the maximum
    /// when a coefficient diverged.
    fn iterate(&mut self, y: &[f64], dispersion: f64, start: &[f64]) -> (Vec<f64>, u32) {
        let (m, p) = (self.design.samples(), self.design.coefficients());
        let mut beta = start.to_vec();
        self.set_mu(&beta);
        let mut old_deviance = 0.0;
        for iteration in 1..=MAX_ITERATIONS {
            for i in 0..m {
                let mu = self.mu[i];
                let root = (mu / (1.0 + dispersion * mu)).sqrt();
                self.weights[i] = root;
                self.response[i] = ((mu / self.size_factors[i]).ln() + (y[i] - mu) / mu) * root;
            }
            for j in 0..p {
                let column = self.qr.q.col_mut(j);
                for (i, x) in self.design.matrix.col(j).iter().enumerate() {
                    column[i] = x * self.weights[i];
                }
                column[m..].fill(0.0);
                column[m + j] = self.ridge.sqrt();
            }
            self.qr.factorise();
            beta.fill(0.0);
            add_transposed_times(self.qr.q.data(), m + p, &self.response, &mut beta);
            solve_upper(&self.qr.r, &mut beta);
            if beta.iter().any(|b| b.is_nan() || b.abs() > LARGE) {
                return (beta, MAX_ITERATIONS);
            }
            self.set_mu(&beta);
            let size = 1.0 / dispersion;
            let deviance = y.iter().zip(&self.mu).fold(0.0, |sum, (&y, &mu)| sum + -2.0 * ln_dnbinom_mu(y, size, mu));
            let change = (deviance - old_deviance).abs() / (deviance.abs() + 0.1);
            if change.is_nan() {
                return (beta, MAX_ITERATIONS);
            }
            if iteration > 1 && change < TOLERANCE {
                return (beta, iteration);
            }
            old_deviance = deviance;
        }
        (beta, MAX_ITERATIONS)
    }

    /// Sandwich covariance of the natural-log coefficients at the current fitted counts.
    fn covariance(&self, dispersion: f64) -> Matrix {
        let weights: Vec<f64> = self.mu.iter().map(|mu| mu / (1.0 + dispersion * mu)).collect();
        sandwich(self.design, &weights, self.ridge)
    }

    /// Maximise the posterior directly, starting from the regression's coefficients unless they diverged.
    fn optimise(&self, y: &[f64], dispersion: f64, regression: &[f64], start: &[f64], iterations: u32) -> GeneFit {
        let matrix = &self.design.matrix;
        let log2: Vec<f64> = regression.iter().map(|b| LOG2_E * b).collect();
        let usable = log2.iter().all(|b| b.abs() < LARGE);
        // DESeq2 passes the natural-log starting values on unconverted
        let first = if usable { &log2 } else { start };
        let size = 1.0 / dispersion;
        let prior_sd = (1.0 / RIDGE_LOG2).sqrt();
        let mut eta = vec![0.0; y.len()];
        let mut objective = |beta: &[f64]| {
            linear_predictor(matrix, beta, &mut eta);
            let likelihood = sum(y
                .iter()
                .zip(&eta)
                .zip(self.size_factors)
                .map(|((&y, &eta), s)| ln_dnbinom_mu(y, size, s * power(2.0, eta))));
            let prior = sum(beta.iter().map(|&b| ln_dnorm(b, prior_sd)));
            let value = -(likelihood + prior);
            if value.is_finite() {
                value
            } else {
                1e300
            }
        };
        let solution = lbfgsb::minimise(first, -LARGE, LARGE, &mut objective);

        linear_predictor(matrix, &solution.x, &mut eta);
        let mu: Vec<f64> = eta.iter().zip(self.size_factors).map(|(eta, s)| s * power(2.0, *eta)).collect();
        let weights: Vec<f64> = mu.iter().map(|mu| variance_weight(mu.max(MIN_MU), dispersion)).collect();
        let (information, penalised) = information(self.design, &weights, self.ridge);
        let bread = solve(&penalised);
        let covariance = bread.times(&information).times(&bread);
        GeneFit {
            se: (0..solution.x.len()).map(|j| LOG2_E * covariance[(j, j)].max(0.0).sqrt()).collect(),
            beta: solution.x,
            mu,
            iterations,
            converged: solution.converged,
            optimised: true,
        }
    }
}

/// X'WX without and with the ridge penalty on its diagonal.
fn information(design: &Design, weights: &[f64], ridge: f64) -> (Matrix, Matrix) {
    let information = weighted_cross_product(design, weights);
    let mut penalised = information.clone();
    for j in 0..penalised.cols {
        penalised[(j, j)] += ridge;
    }
    (information, penalised)
}

/// (X'WX + ridge)^-1 X'WX (X'WX + ridge)^-1.
fn sandwich(design: &Design, weights: &[f64], ridge: f64) -> Matrix {
    let (information, penalised) = information(design, weights, ridge);
    let bread = inverse(&penalised);
    square_product(&square_product(&bread, &information), &bread)
}

/// X' diag(weights) X.
pub fn weighted_cross_product(design: &Design, weights: &[f64]) -> Matrix {
    let mut product = Matrix::zeros(design.coefficients(), design.coefficients());
    add_weighted_cross_product(design, weights, &mut product);
    product
}

/// Accumulate X' diag(weights) X sample by sample, skipping zeros of X. A single column goes through dgemv,
/// which adds in another order.
pub fn add_weighted_cross_product(design: &Design, weights: &[f64], product: &mut Matrix) {
    if design.coefficients() == 1 {
        let x = design.matrix.col(0);
        let scaled: Vec<f64> = x.iter().zip(weights).map(|(x, w)| x * w).collect();
        return add_transposed_times(&scaled, x.len(), x, product.col_mut(0));
    }
    for (row, &weight) in design.rows.iter().zip(weights) {
        for &(j, xj) in row {
            let scaled = xj * weight;
            for &(i, xi) in row {
                let entry = &mut product[(i, j)];
                *entry = if xi == 1.0 { *entry + scaled } else { xi.mul_add(scaled, *entry) };
            }
        }
    }
}

/// Estimate and standard error (log2 scale) of the linear combination `contrast` of fitted coefficients:
/// DESeq2's `getContrast`.
pub fn contrast(beta: &[f64], size_factors: &[f64], dispersion: f64, design: &Design, contrast: &[f64]) -> (f64, f64) {
    let natural: Vec<f64> = beta.iter().map(|b| std::f64::consts::LN_2 * b).collect();
    let mut eta = vec![0.0; size_factors.len()];
    linear_predictor(&design.matrix, &natural, &mut eta);
    let weights: Vec<f64> = eta
        .iter()
        .zip(size_factors)
        .map(|(eta, s)| {
            let mu = (s * eta.exp()).max(MIN_MU);
            mu / (1.0 + dispersion * mu)
        })
        .collect();
    let covariance = sandwich(design, &weights, ridge());
    let dot = |a: &[f64], b: &[f64]| a.iter().zip(b).fold(0.0, |sum, (x, y)| sum + x * y);
    let half: Vec<f64> = (0..contrast.len()).map(|j| dot(contrast, covariance.col(j))).collect();
    (LOG2_E * dot(contrast, &natural), LOG2_E * dot(&half, contrast).sqrt())
}
