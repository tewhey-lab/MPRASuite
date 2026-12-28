//! Negative binomial dispersions: gene-wise estimates, their trend over the mean, and maximum a posteriori
//! estimates around the trend, as DESeq2's `estimateDispersions(fitType = "local")` or `"mean"` obtains them.

use anyhow::{bail, ensure, Result};
use rayon::prelude::*;

use crate::blas::{add_row_times, in_block};
use crate::design::Design;
use crate::extended::{mean, sum};
use crate::glm;
use crate::linalg::{determinant, inverse, solve, Matrix};
use crate::loess::Loess;
use crate::random::RRandom;
use crate::special::{digamma, lgamma, power, trigamma};
use crate::statistics::{mad, sequence};
use crate::trend::Trend;
use crate::{Counts, RowSummary};

const MIN_DISPERSION: f64 = 1e-8;
/// Estimates below this value are ignored when fitting the trend and the prior.
const USABLE: f64 = 100.0 * MIN_DISPERSION;
const MAX_ITERATIONS: u32 = 100;
/// Genes this many standard deviations above the trend keep their own estimate.
const OUTLIER_SD: f64 = 2.0;
const MIN_PRIOR_VARIANCE: f64 = 0.25;

/// The trend of the dispersion over the mean.
#[derive(Clone, Copy, PartialEq, Eq)]
pub enum FitType {
    /// A smooth curve. An error if there are too few genes for one.
    Local,
    /// The same value everywhere, the average of the gene-wise estimates.
    Mean,
}

/// Dispersion estimates; the per-gene vectors are NaN (false for `outlier`) for genes without counts.
pub struct Dispersions {
    pub base_mean: Vec<f64>,
    pub base_var: Vec<f64>,
    pub gene_est: Vec<f64>,
    pub gene_iterations: Vec<u32>,
    pub fit: Vec<f64>,
    pub map: Vec<f64>,
    pub map_iterations: Vec<u32>,
    pub final_: Vec<f64>,
    pub outlier: Vec<bool>,
    /// Variance of the log-normal prior around the trend.
    pub prior_var: f64,
    /// Squared median absolute deviation of the log gene-wise estimates around the trend.
    pub var_log_disp_ests: f64,
}

pub fn estimate(counts: &Counts, size_factors: &[f64], design: &Design, fit_type: FitType) -> Result<Dispersions> {
    let residual_df = design.residual_df()?;
    let summary = RowSummary::new(counts, size_factors);
    let genes = &summary.expressed;
    ensure!(!genes.is_empty(), "counts: every row is zero");
    let max_dispersion = (counts.samples as f64).max(10.0);

    // gene-wise estimates
    let start = starting_values(counts, size_factors, design, &summary, max_dispersion);
    let mu = fitted_counts(counts, size_factors, design, genes, &start);
    let samples = counts.samples;
    let estimates: Vec<(f64, u32)> = (0..genes.len())
        .into_par_iter()
        .map_init(
            || Scratch::new(design),
            |scratch, g| {
                let mut likelihood = Posterior {
                    y: counts.row(genes[g]),
                    mu: &mu[g * samples..(g + 1) * samples],
                    prior: None,
                    scratch,
                };
                gene_estimate(&mut likelihood, start[g], max_dispersion)
            },
        )
        .collect();
    let gene_est: Vec<f64> = estimates.iter().map(|e| e.0).collect();

    let fit = match fit_type {
        FitType::Local => {
            let means: Vec<f64> = genes.iter().map(|&row| summary.base_mean[row]).collect();
            smooth_trend(&means, &gene_est)?
        }
        FitType::Mean => vec![average(&gene_est); genes.len()],
    };

    // spread around the trend and the part of it that is not sampling noise
    let residuals: Vec<f64> =
        (0..genes.len()).filter(|&g| gene_est[g] >= USABLE).map(|g| gene_est[g].ln() - fit[g].ln()).collect();
    let spread = if residuals.is_empty() { 0.0 } else { mad(&residuals) };
    let var_log_disp_ests = spread * spread;
    let prior_var = prior_variance(&residuals, var_log_disp_ests, residual_df);

    // maximum a posteriori estimates
    let maps: Vec<(f64, u32)> = (0..genes.len())
        .into_par_iter()
        .map_init(
            || Scratch::new(design),
            |scratch, g| {
                let prior = Some((fit[g].ln(), prior_var));
                let mut posterior =
                    Posterior { y: counts.row(genes[g]), mu: &mu[g * samples..(g + 1) * samples], prior, scratch };
                let first = if gene_est[g] > 0.1 * fit[g] { gene_est[g] } else { fit[g] };
                map_estimate(&mut posterior, first, max_dispersion)
            },
        )
        .collect();

    let limit = OUTLIER_SD * var_log_disp_ests.sqrt();
    let n = counts.genes;
    let mut result = Dispersions {
        gene_est: vec![f64::NAN; n],
        gene_iterations: vec![0; n],
        fit: vec![f64::NAN; n],
        map: vec![f64::NAN; n],
        map_iterations: vec![0; n],
        final_: vec![f64::NAN; n],
        outlier: vec![false; n],
        prior_var,
        var_log_disp_ests,
        base_mean: summary.base_mean,
        base_var: summary.base_var,
    };
    for (g, &row) in genes.iter().enumerate() {
        let outlier = gene_est[g].ln() > fit[g].ln() + limit;
        result.gene_est[row] = gene_est[g];
        result.gene_iterations[row] = estimates[g].1;
        result.fit[row] = fit[g];
        result.map[row] = maps[g].0;
        result.map_iterations[row] = maps[g].1;
        result.final_[row] = if outlier { gene_est[g] } else { maps[g].0 };
        result.outlier[row] = outlier;
    }
    Ok(result)
}

/// Local regression of the log dispersions on the log means.
fn smooth_trend(means: &[f64], gene_est: &[f64]) -> Result<Vec<f64>> {
    let usable: Vec<usize> = (0..means.len()).filter(|&g| gene_est[g] > USABLE).collect();
    if usable.is_empty() {
        bail!(
            "dispersions: every gene-wise estimate is at the lower bound; the counts vary no more than Poisson noise"
        );
    }
    let log_means: Vec<f64> = means.iter().map(|mean| mean.ln()).collect();
    let trend = Trend::fit(
        &usable.iter().map(|&g| log_means[g]).collect::<Vec<_>>(),
        &usable.iter().map(|&g| gene_est[g].ln()).collect::<Vec<_>>(),
        &usable.iter().map(|&g| means[g]).collect::<Vec<_>>(),
    )?;
    Ok(log_means.iter().map(|&x| trend.predict(x).exp()).collect())
}

/// Average without the highest and lowest thousandth and without values at the lower bound, or that bound if all are.
fn average(gene_est: &[f64]) -> f64 {
    let mut usable: Vec<f64> = gene_est.iter().copied().filter(|&d| d > 10.0 * MIN_DISPERSION).collect();
    usable.sort_unstable_by(f64::total_cmp);
    let extreme = (usable.len() as f64 * 0.001) as usize;
    match &usable[extreme..usable.len() - extreme] {
        [] => MIN_DISPERSION,
        rest => mean(rest),
    }
}

/// The smaller of two moment estimates, one per expressed gene, within the allowed range.
fn starting_values(
    counts: &Counts, size_factors: &[f64], design: &Design, summary: &RowSummary, max_dispersion: f64,
) -> Vec<f64> {
    let inverse_size = mean(&size_factors.iter().map(|s| 1.0 / s).collect::<Vec<_>>());
    let residual_df = (design.samples() - design.coefficients()) as f64;
    let fit = GroupFit::new(design, summary.expressed.len());
    summary
        .expressed
        .par_iter()
        .enumerate()
        .map(|(g, &row)| {
            let y: Vec<f64> = counts.normalised(row, size_factors).collect();
            let fitted = fit.fitted(&y, g);
            let excess = sum(y.iter().zip(&fitted).map(|(y, mu)| {
                let mu = mu.max(1.0);
                ((y - mu) * (y - mu) - mu) / (mu * mu)
            }));
            let rough = (excess / residual_df).max(0.0);
            let (mean, variance) = (summary.base_mean[row], summary.base_var[row]);
            let moments = (variance - inverse_size * mean) / (mean * mean);
            rough.min(moments).max(MIN_DISPERSION).min(max_dispersion)
        })
        .collect()
}

/// Least-squares fits of the normalised counts, as the matrix products (y Q) (X R^-1)' that R evaluates for
/// all genes at once.
struct GroupFit<'a> {
    q: &'a Matrix,
    back: Matrix,
    genes: usize,
}

impl GroupFit<'_> {
    fn new(design: &Design, genes: usize) -> GroupFit<'_> {
        GroupFit { q: &design.qr.q, back: design.matrix.times(&solve(&design.qr.r)), genes }
    }

    /// Fitted values of the `gene`-th gene.
    fn fitted(&self, y: &[f64], gene: usize) -> Vec<f64> {
        let q = self.q;
        let scores: Vec<f64> = if q.cols == 1 {
            // a product with a single column goes through dgemv, whose arithmetic depends on the row
            vec![add_row_times(1.0, |j| y[j], q.col(0), 0.0, in_block(gene, self.genes, y.len()))]
        } else {
            (0..q.cols).map(|j| y.iter().zip(q.col(j)).fold(0.0, |sum, (y, q)| y.mul_add(*q, sum))).collect()
        };
        (0..y.len())
            .map(|i| scores.iter().enumerate().fold(0.0, |sum, (k, s)| s.mul_add(self.back[(i, k)], sum)))
            .collect()
    }
}

/// Expected counts of the expressed genes (row-major) at which the dispersions are estimated.
fn fitted_counts(
    counts: &Counts, size_factors: &[f64], design: &Design, genes: &[usize], dispersions: &[f64],
) -> Vec<f64> {
    let bounded = |mu: f64| if mu < glm::MIN_MU { glm::MIN_MU } else { mu };
    if design.is_group_means() {
        let fit = GroupFit::new(design, genes.len());
        let rows: Vec<Vec<f64>> = genes
            .par_iter()
            .enumerate()
            .map(|(g, &row)| {
                let y: Vec<f64> = counts.normalised(row, size_factors).collect();
                fit.fitted(&y, g).iter().zip(size_factors).map(|(mu, s)| bounded(mu * s)).collect()
            })
            .collect();
        rows.concat()
    } else {
        glm::fit(counts, genes, size_factors, dispersions, design)
            .into_iter()
            .flat_map(|gene| gene.mu.into_iter().map(bounded))
            .collect()
    }
}

/// Working space of one thread.
struct Scratch<'a> {
    design: &'a Design,
    weights: Vec<f64>,
    slopes: Vec<f64>,
    information: Matrix,
    information_slope: Matrix,
}

impl<'a> Scratch<'a> {
    fn new(design: &'a Design) -> Scratch<'a> {
        let (m, p) = (design.samples(), design.coefficients());
        Scratch {
            design,
            weights: vec![0.0; m],
            slopes: vec![0.0; m],
            information: Matrix::zeros(p, p),
            information_slope: Matrix::zeros(p, p),
        }
    }
}

/// Cox-Reid adjusted log likelihood of one gene as a function of the log dispersion, plus the log-normal
/// prior (mean, variance) if there is one.
struct Posterior<'a, 'b> {
    y: &'a [f64],
    mu: &'a [f64],
    prior: Option<(f64, f64)>,
    scratch: &'a mut Scratch<'b>,
}

impl Posterior<'_, '_> {
    fn value(&mut self, log_dispersion: f64) -> f64 {
        let dispersion = log_dispersion.exp();
        let work = &mut *self.scratch;
        for (weight, mu) in work.weights.iter_mut().zip(self.mu) {
            *weight = 1.0 / (1.0 / mu + dispersion);
        }
        work.information.fill(0.0);
        glm::add_weighted_cross_product(work.design, &work.weights, &mut work.information);
        let adjustment = -0.5 * determinant(&work.information).ln();

        let size = 1.0 / dispersion;
        let lgamma_size = lgamma(size);
        let likelihood = self.y.iter().zip(self.mu).fold(0.0, |sum, (y, mu)| {
            sum + (lgamma(y + size) - lgamma_size - y * (mu + size).ln() - size * (1.0 + mu * dispersion).ln())
        });
        let prior = self.prior.map_or(0.0, |(mean, variance)| {
            let distance = log_dispersion - mean;
            -0.5 * (distance * distance) / variance
        });
        likelihood + prior + adjustment
    }

    /// Derivative with respect to the log dispersion.
    fn slope(&mut self, log_dispersion: f64) -> f64 {
        let dispersion = log_dispersion.exp();
        let work = &mut *self.scratch;
        for ((weight, slope), mu) in work.weights.iter_mut().zip(&mut work.slopes).zip(self.mu) {
            let variance = 1.0 / mu + dispersion;
            *weight = 1.0 / variance;
            *slope = -power(variance, -2.0);
        }
        work.information.fill(0.0);
        glm::add_weighted_cross_product(work.design, &work.weights, &mut work.information);
        work.information_slope.fill(0.0);
        glm::add_weighted_cross_product(work.design, &work.slopes, &mut work.information_slope);
        let volume = determinant(&work.information);
        let volume_slope = volume * trace_of_product(&inverse(&work.information), &work.information_slope);
        let adjustment = -0.5 * volume_slope / volume;

        let size = 1.0 / dispersion;
        let digamma_size = digamma(size);
        let total = self.y.iter().zip(self.mu).fold(0.0, |sum, (y, mu)| {
            let excess = mu * dispersion;
            sum + (digamma_size + (1.0 + excess).ln() - excess * (1.0 / (1.0 + excess)) - digamma(y + size)
                + y * (1.0 / (mu + size)))
        });
        let likelihood = 1.0 / (dispersion * dispersion) * total;
        let prior = self.prior.map_or(0.0, |(mean, variance)| -(log_dispersion - mean) / variance);
        (likelihood + adjustment) * dispersion + prior
    }

    /// Maximiser over a grid of 20 log dispersions, refined once by a second grid.
    fn grid_maximum(&mut self, max_dispersion: f64) -> f64 {
        const POINTS: usize = 20;
        let mut best_of = |grid: Vec<f64>| {
            let mut best = (f64::NEG_INFINITY, grid[0]);
            for at in grid {
                let value = self.value(at);
                if value > best.0 {
                    best = (value, at);
                }
            }
            best.1
        };
        let coarse = sequence(MIN_DISPERSION.ln(), max_dispersion.ln(), POINTS);
        let step = coarse[1] - coarse[0];
        let centre = best_of(coarse);
        best_of(sequence(centre - step, centre + step, POINTS)).exp()
    }
}

/// tr(a b), summed over odd and even columns separately like Armadillo.
fn trace_of_product(a: &Matrix, b: &Matrix) -> f64 {
    let mut sums = [0.0; 2];
    for k in 0..a.rows {
        for i in 0..a.cols {
            sums[i % 2] += a[(k, i)] * b[(i, k)];
        }
    }
    sums[0] + sums[1]
}

struct Ascent {
    log_dispersion: f64,
    iterations: u32,
    first_value: f64,
    last_value: f64,
}

/// Gradient ascent on the log dispersion with backtracking (Armijo's rule).
fn ascend(posterior: &mut Posterior, start: f64) -> Ascent {
    const SUFFICIENT: f64 = 1.0e-4;
    const TOLERANCE: f64 = 1e-6;
    const LOWEST: f64 = -30.0;
    const HIGHEST: f64 = 10.0;
    let too_small = (MIN_DISPERSION / 10.0).ln();

    let mut at = start;
    let mut value = posterior.value(at);
    let mut slope = posterior.slope(at);
    let first_value = value;
    let mut step = 1.0;
    let mut accepted = 0;
    let mut iterations = 0;
    while iterations < MAX_ITERATIONS {
        iterations += 1;
        let proposal = at + step * slope;
        if proposal < LOWEST {
            step = (LOWEST - at) / slope;
        }
        if proposal > HIGHEST {
            step = (HIGHEST - at) / slope;
        }
        let proposal = at + step * slope;
        let proposed_value = posterior.value(proposal);
        // written with negated values like DESeq2, which minimises
        if -proposed_value <= -value - step * SUFFICIENT * (slope * slope) {
            accepted += 1;
            at = proposal;
            let gain = proposed_value - value;
            if gain < TOLERANCE {
                value = proposed_value;
                break;
            }
            if at < too_small {
                break;
            }
            value = proposed_value;
            slope = posterior.slope(at);
            step = f64::min(step * 1.1, 1.0);
            if accepted % 5 == 0 {
                step /= 2.0;
            }
        } else {
            step /= 2.0;
        }
    }
    Ascent { log_dispersion: at, iterations, first_value, last_value: value }
}

/// Maximum likelihood estimate and the number of iterations.
fn gene_estimate(likelihood: &mut Posterior, start: f64, max_dispersion: f64) -> (f64, u32) {
    let search = ascend(likelihood, start.ln());
    let no_gain = search.last_value < search.first_value + search.first_value.abs() / 1e6;
    let mut estimate = if no_gain { start } else { search.log_dispersion.exp().min(max_dispersion) };
    let settled = search.iterations < MAX_ITERATIONS && search.iterations != 1;
    if !settled && estimate > MIN_DISPERSION * 10.0 {
        estimate = likelihood.grid_maximum(max_dispersion);
    }
    (estimate.max(MIN_DISPERSION).min(max_dispersion), search.iterations)
}

fn map_estimate(posterior: &mut Posterior, start: f64, max_dispersion: f64) -> (f64, u32) {
    let search = ascend(posterior, start.ln());
    let estimate = if search.iterations < MAX_ITERATIONS {
        search.log_dispersion.exp()
    } else {
        posterior.grid_maximum(max_dispersion)
    };
    (estimate.max(MIN_DISPERSION).min(max_dispersion), search.iterations)
}

/// Variance of the prior: the observed spread around the trend less the sampling variance of a log
/// chi-squared variable. With three or fewer residual degrees of freedom that distribution is too skewed for
/// a robust spread, and the variance is matched by simulation instead.
fn prior_variance(residuals: &[f64], spread: f64, residual_df: usize) -> f64 {
    let df = residual_df as f64;
    let variance = if residuals.is_empty() {
        0.0
    } else if residual_df <= 3 {
        simulated_prior_variance(residuals, df)
    } else {
        spread - trigamma(df / 2.0)
    };
    variance.max(MIN_PRIOR_VARIANCE)
}

/// The variance on a grid from 0 to 8 for which log chi-squared noise plus a normal deviate comes closest to
/// the observed residuals, judged by the smoothed Kullback-Leibler divergence between histograms.
fn simulated_prior_variance(residuals: &[f64], df: f64) -> f64 {
    const DRAWS: usize = 10_000;
    let observed = histogram_density(residuals);
    let variances = sequence(0.0, 8.0, 200);
    let mut random = RRandom::new(2);
    let divergences: Vec<f64> = variances
        .iter()
        .map(|variance| {
            let sd = variance.sqrt();
            let chi_squared: Vec<f64> = (0..DRAWS).map(|_| random.chi_squared(df)).collect();
            let draws: Vec<f64> = chi_squared
                .iter()
                .map(|x| x.ln() + if sd == 0.0 { 0.0 } else { 0.0 + sd * random.normal() } - df.ln())
                .collect();
            let simulated = histogram_density(&draws);
            let small = observed.iter().chain(&simulated).copied().filter(|&d| d > 0.0).fold(f64::INFINITY, f64::min);
            sum(observed.iter().zip(&simulated).map(|(o, s)| o * ((o + small).ln() - (s + small).ln())))
        })
        .collect();
    let smooth = Loess::new(&variances, &divergences, 0.2);
    let mut best = (f64::INFINITY, 0.0);
    for variance in sequence(0.0, 8.0, 1000) {
        let divergence = smooth.predict(variance);
        if divergence < best.0 {
            best = (divergence, variance);
        }
    }
    best.1
}

/// `hist(x, breaks = -20:20 / 2)$density` of the values inside (-10, 10).
fn histogram_density(values: &[f64]) -> [f64; 40] {
    const WIDTH: f64 = 0.5;
    /// Values this close above a break count as lying on it, as in `hist()`.
    const FUZZ: f64 = 1e-7 * WIDTH;
    let mut counts = [0u32; 40];
    let mut n = 0u32;
    for &x in values.iter().filter(|&&x| x > -10.0 && x < 10.0) {
        // cells are closed on the right
        let cell = (1..40).filter(|&i| x > (i as f64 - 20.0) * WIDTH + FUZZ).count();
        counts[cell] += 1;
        n += 1;
    }
    counts.map(|count| f64::from(count) / (f64::from(n) * WIDTH))
}
