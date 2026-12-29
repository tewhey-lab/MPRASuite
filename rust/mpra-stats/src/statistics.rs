//! Summary statistics and tests with R's conventions.

use anyhow::{bail, Result};

use crate::extended::{mean, variance};
use crate::special::dnorm;
use crate::student::t_two_sided;

/// R's `seq(from, to, length.out = n)` for n >= 2.
pub fn sequence(from: f64, to: f64, n: usize) -> Vec<f64> {
    let step = (to - from) / (n - 1) as f64;
    (0..n)
        .map(|i| {
            if i == 0 {
                from
            } else if i == n - 1 {
                to
            } else {
                from + i as f64 * step
            }
        })
        .collect()
}

/// Order statistics `rank` and `rank + 1` (0-based; the second is absent at the end).
fn neighbours(values: &mut [f64], rank: usize) -> (f64, Option<f64>) {
    let (_, &mut low, above) = values.select_nth_unstable_by(rank, f64::total_cmp);
    (low, above.iter().copied().min_by(f64::total_cmp))
}

/// Median; reorders `values`, which must not be empty.
pub fn median(values: &mut [f64]) -> f64 {
    let n = values.len();
    let (low, high) = neighbours(values, (n - 1) / 2);
    match high {
        Some(high) if n.is_multiple_of(2) => (low + high) / 2.0,
        _ => low,
    }
}

/// R's `mad()`: median absolute deviation scaled to the standard deviation of a normal distribution.
pub fn mad(values: &[f64]) -> f64 {
    let centre = median(&mut values.to_vec());
    1.4826 * median(&mut values.iter().map(|x| (x - centre).abs()).collect::<Vec<_>>())
}

/// R's `quantile(values, probability)`, type 7; reorders `values`.
fn quantile(values: &mut [f64], probability: f64) -> f64 {
    let index = (values.len() - 1) as f64 * probability;
    let fraction = 1.0 + index - (1.0 + index).floor();
    let (low, high) = neighbours(values, index.floor() as usize);
    match high {
        Some(high) if fraction > 0.0 && high != low => (1.0 - fraction) * low + fraction * high,
        _ => low,
    }
}

/// Rule-of-thumb kernel bandwidth, R's `bw.nrd0()`.
fn bandwidth(values: &[f64]) -> f64 {
    let sd = variance(values).sqrt();
    let mut work = values.to_vec();
    let spread = quantile(&mut work, 0.75) - quantile(&mut work, 0.25);
    let mut scale = sd.min(spread / 1.34);
    if scale == 0.0 {
        scale = [sd, values[0].abs()].into_iter().find(|&s| s != 0.0).unwrap_or(1.0);
    }
    0.9 * scale * (values.len() as f64).powf(-0.2)
}

/// Location of the maximum of R's `density(values, na.rm = TRUE)`: a Gaussian kernel estimate on 512 points
/// from 3 bandwidths below the smallest to 3 above the largest value.
///
/// Like R, values are binned linearly onto 512 bins and the binned estimate is interpolated, so the result
/// lies on R's grid. R convolves by FFT; the direct sum used here differs from it only by rounding.
pub fn density_mode(values: &[f64]) -> Result<f64> {
    const POINTS: usize = 512;
    let finite: Vec<f64> = values.iter().copied().filter(|x| x.is_finite()).collect();
    if finite.len() < 2 {
        bail!("density needs at least 2 finite values, got {}", finite.len());
    }
    let bw = bandwidth(&finite);
    let from = finite.iter().copied().fold(f64::INFINITY, f64::min) - 3.0 * bw;
    let to = finite.iter().copied().fold(f64::NEG_INFINITY, f64::max) + 3.0 * bw;
    let (low, high) = (from - 4.0 * bw, to + 4.0 * bw);

    let weight = 1.0 / finite.len() as f64;
    let bin_width = (high - low) / (POINTS - 1) as f64;
    if !(bin_width.is_finite() && bin_width > 0.0) {
        return Ok(finite[0]);
    }
    let mut bins = [0.0; POINTS];
    for x in &finite {
        let position = (x - low) / bin_width;
        if position < 0.0 {
            bins[0] += weight;
            continue;
        }
        let bin = position.floor();
        let fraction = position - bin;
        let bin = bin as usize;
        if bin < POINTS - 1 {
            bins[bin] += (1.0 - fraction) * weight;
            bins[bin + 1] += fraction * weight;
        } else if bin == POINTS - 1 {
            bins[bin] += weight;
        }
    }

    // R spaces the kernel by 2 (high - low) / 1023, not by the bin width
    let distances = sequence(0.0, 2.0 * (high - low), 2 * POINTS);
    let kernel: Vec<f64> = distances[..POINTS].iter().map(|&d| dnorm(d, bw)).collect();
    let density: Vec<f64> =
        (0..POINTS).map(|i| bins.iter().enumerate().map(|(j, mass)| mass * kernel[i.abs_diff(j)]).sum()).collect();

    let grid = sequence(low, high, POINTS);
    let mut best = (f64::NEG_INFINITY, from);
    for x in sequence(from, to, POINTS) {
        let right = grid.partition_point(|&g| g < x).clamp(1, POINTS - 1);
        let left = right - 1;
        let share = (x - grid[left]) / (grid[right] - grid[left]);
        let height = density[left] + (density[right] - density[left]) * share;
        if height > best.0 {
            best = (height, x);
        }
    }
    Ok(best.1)
}

/// Multiple-testing correction.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Adjustment {
    BenjaminiHochberg,
    Bonferroni,
}

/// R's `p.adjust()`: NaN stays NaN and does not count as a test.
pub fn p_adjust(pvalues: &[f64], method: Adjustment) -> Vec<f64> {
    let mut adjusted = pvalues.to_vec();
    let mut tested: Vec<usize> = (0..pvalues.len()).filter(|&i| !pvalues[i].is_nan()).collect();
    let n = tested.len() as f64;
    match method {
        Adjustment::Bonferroni => {
            for i in tested {
                adjusted[i] = (n * pvalues[i]).min(1.0);
            }
        }
        Adjustment::BenjaminiHochberg => {
            tested.sort_by(|&a, &b| pvalues[b].total_cmp(&pvalues[a]));
            let mut smallest = 1.0;
            for (above, i) in tested.into_iter().enumerate() {
                let rank = n - above as f64;
                smallest = f64::min(smallest, n / rank * pvalues[i]);
                adjusted[i] = smallest;
            }
        }
    }
    adjusted
}

/// R's `t.test(a, b, paired = TRUE)`: (statistic, two-sided p-value).
///
/// Pairs with a NaN are dropped. NaN is returned where R stops with an error: fewer than two pairs, or
/// differences that are constant to machine precision.
pub fn paired_t_test(a: &[f64], b: &[f64]) -> (f64, f64) {
    let differences: Vec<f64> =
        a.iter().zip(b).filter(|(x, y)| !x.is_nan() && !y.is_nan()).map(|(x, y)| x - y).collect();
    let n = differences.len();
    if n < 2 {
        return (f64::NAN, f64::NAN);
    }
    let centre = mean(&differences);
    let error = (variance(&differences) / n as f64).sqrt();
    if error.is_nan() || error < 10.0 * f64::EPSILON * centre.abs() {
        return (f64::NAN, f64::NAN);
    }
    let statistic = centre / error;
    (statistic, t_two_sided(statistic, n as u32 - 1))
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn density_mode_handles_extreme_outlier_and_constant_values() {
        let mut values = vec![0.0; 100];
        values[99] = 1e20;
        let mode = density_mode(&values).unwrap();
        assert!(mode.is_finite());

        let constant = vec![1.5; 10];
        // 512-point grid puts 1.5 halfway between bins 255 and 256 (~0.005 off)
        assert!((density_mode(&constant).unwrap() - 1.5).abs() < 0.01);
    }
}
