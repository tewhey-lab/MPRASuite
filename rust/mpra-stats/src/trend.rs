//! The dispersion trend: `locfit(log(dispersion) ~ log(mean), weights = mean)` and its `predict()`.
//!
//! locfit (Loader, 1999) fits a local quadratic at the vertices of an adaptive tree and interpolates between
//! them with cubics, after removing a global quadratic fit that is added back to every prediction. The
//! defaults DESeq2 relies on are nearest-neighbour bandwidth 0.7, the tricube kernel and `cut = 0.8`.

use anyhow::{bail, Result};

const NEAREST: f64 = 0.7;
const CUT: f64 = 0.8;
/// locfit's own limit for these settings, `2 * (5 / NEAREST / CUT + 1)`.
const MAX_VERTICES: usize = 19;

/// A fit point: value and slope of the local fit minus the global quadratic, and the bandwidth used.
#[derive(Clone, Copy, Debug)]
struct Vertex {
    x: f64,
    value: f64,
    slope: f64,
    bandwidth: f64,
}

enum Cell {
    Leaf,
    Split { middle: usize, low: Box<Cell>, high: Box<Cell> },
}

/// Coefficients of a + b (x - centre) + c (x - centre)^2 / 2.
struct Quadratic {
    centre: f64,
    coefficients: [f64; 3],
}

pub struct Trend {
    vertices: Vec<Vertex>,
    tree: Cell,
    global: Quadratic,
}

impl Trend {
    /// `x`, `y` and `weights` in data order; the order of summation follows it.
    pub fn fit(x: &[f64], y: &[f64], weights: &[f64]) -> Result<Trend> {
        let data = Data { x, y, weights };
        let (mut weight, mut centre) = (0.0, 0.0);
        for (x, w) in x.iter().zip(weights) {
            weight += w;
            centre += x * w;
        }
        centre /= weight;
        let everything: Vec<(usize, f64)> = (0..x.len()).map(|i| (i, 1.0)).collect();
        let global = Quadratic { centre, coefficients: data.quadratic(centre, &everything) };

        let (mut low, mut high) = (x[0], x[0]);
        for &x in x {
            low = low.min(x);
            high = high.max(x);
        }
        let mut vertices = vec![data.vertex(low, &global)?, data.vertex(high, &global)?];
        let tree = grow(&data, &global, &mut vertices, (0, 1), (low, high), high - low)?;
        Ok(Trend { vertices, tree, global })
    }

    pub fn predict(&self, x: f64) -> f64 {
        let (mut left, mut right) = (0, 1);
        let mut cell = &self.tree;
        while let Cell::Split { middle, low, high } = cell {
            let (a, b) = (self.vertices[left].x, self.vertices[right].x);
            if 2.0 * (x - a) < b - a {
                right = *middle;
                cell = low;
            } else {
                left = *middle;
                cell = high;
            }
        }
        interpolate(x, &self.vertices[left], &self.vertices[right]) + self.global.at(x)
    }
}

impl Quadratic {
    fn at(&self, x: f64) -> f64 {
        let offset = x - self.centre;
        let [a, b, c] = self.coefficients;
        a + b * offset + c * (offset * offset / 2.0)
    }

    fn slope_at(&self, x: f64) -> f64 {
        let [_, b, c] = self.coefficients;
        b + c * (x - self.centre)
    }
}

struct Data<'a> {
    x: &'a [f64],
    y: &'a [f64],
    weights: &'a [f64],
}

impl Data<'_> {
    fn vertex(&self, at: f64, global: &Quadratic) -> Result<Vertex> {
        let n = self.x.len();
        let mut distances: Vec<f64> = self.x.iter().map(|x| (x - at).abs()).collect();
        let nearest = (n as f64 * NEAREST + 1e-12) as usize;
        let bandwidth =
            if nearest == 0 { 0.0 } else { *distances.select_nth_unstable_by(nearest - 1, f64::total_cmp).1 };
        let mut window = Vec::with_capacity(n);
        for (i, x) in self.x.iter().enumerate() {
            let distance = (x - at).abs();
            let kernel = if bandwidth == 0.0 {
                f64::from(u8::from(distance == 0.0))
            } else {
                let u = distance / bandwidth;
                if u > 1.0 {
                    0.0
                } else {
                    let v = 1.0 - u * u * u;
                    v * v * v
                }
            };
            if kernel > 0.0 {
                window.push((i, kernel));
            }
        }
        if window.is_empty() {
            bail!("dispersion trend: no gene near log mean {at} has a usable dispersion estimate");
        }
        let [value, slope, _] = self.quadratic(at, &window);
        Ok(Vertex { x: at, value: value - global.at(at), slope: slope - global.slope_at(at), bandwidth })
    }

    /// Weighted least-squares quadratic centred at `centre` over (index, kernel weight) pairs.
    ///
    /// One Newton step from the weighted mean, solved through the eigenvalues of the correlation form of the
    /// normal equations, so that a degenerate window yields the minimum-norm fit instead of failing.
    fn quadratic(&self, centre: f64, window: &[(usize, f64)]) -> [f64; 3] {
        let basis = |i: usize| {
            let offset = self.x[i] - centre;
            [1.0, offset, offset * offset / 2.0]
        };
        let (mut total, mut weighted) = (0.0, 0.0);
        for &(i, kernel) in window {
            weighted += kernel * (self.weights[i] * self.y[i]);
            total += kernel * self.weights[i];
        }
        let start = weighted / total;

        let mut gradient = [0.0; 3];
        let mut normal = [[0.0; 3]; 3];
        for &(i, kernel) in window {
            let row = basis(i);
            let slope = self.weights[i] * (self.y[i] - start);
            let weight = kernel * self.weights[i];
            for j in 0..3 {
                gradient[j] += row[j] * kernel * slope;
                for k in 0..3 {
                    normal[j][k] += weight * row[j] * row[k];
                }
            }
        }
        let step = solve_symmetric(normal, gradient);
        [start + step[0], step[1], step[2]]
    }
}

/// Fit at the midpoint of a cell while the cell is wide compared with the bandwidths at its ends.
fn grow(
    data: &Data, global: &Quadratic, vertices: &mut Vec<Vertex>, (left, right): (usize, usize),
    (low, high): (f64, f64), range: f64,
) -> Result<Cell> {
    let bandwidths = [vertices[left].bandwidth, vertices[right].bandwidth];
    let relative_width = match bandwidths.into_iter().filter(|&h| h > 0.0).min_by(f64::total_cmp) {
        Some(bandwidth) => (high - low) / bandwidth,
        None => 2.0 * (high - low) / range, // most of the data share one value
    };
    if relative_width.is_nan() || relative_width <= CUT {
        return Ok(Cell::Leaf);
    }
    if vertices.len() == MAX_VERTICES {
        bail!("dispersion trend: more than {MAX_VERTICES} fit points needed; the mean counts are too unevenly spread");
    }
    let middle = vertices.len();
    vertices.push(data.vertex((vertices[left].x + vertices[right].x) / 2.0, global)?);
    let centre = (high + low) / 2.0;
    let below = grow(data, global, vertices, (left, middle), (low, centre), range)?;
    let above = grow(data, global, vertices, (middle, right), (centre, high), range)?;
    Ok(Cell::Split { middle, low: Box::new(below), high: Box::new(above) })
}

/// Cubic Hermite interpolation, linear beyond the ends.
fn interpolate(x: f64, left: &Vertex, right: &Vertex) -> f64 {
    let width = right.x - left.x;
    if width == 0.0 {
        return left.value;
    }
    let h = (x - left.x) / width;
    let (phi0, phi1, psi0, psi1) = if h < 0.0 {
        (1.0, 0.0, h, 0.0)
    } else if h > 1.0 {
        (0.0, 1.0, 0.0, h - 1.0)
    } else {
        let phi1 = h * h * (3.0 - 2.0 * h);
        (1.0 - phi1, phi1, h * (1.0 - h) * (1.0 - h), h * h * (h - 1.0))
    };
    phi0 * left.value + phi1 * right.value + psi0 * width * left.slope + psi1 * width * right.slope
}

/// Solve `a x = b` for a symmetric positive semi-definite 3 x 3 matrix by Jacobi rotations of its
/// correlation form. `b` has no component along directions with a relative eigenvalue below 1e-8, so they
/// are left alone.
fn solve_symmetric(mut a: [[f64; 3]; 3], b: [f64; 3]) -> [f64; 3] {
    let scale = [0, 1, 2].map(|i| if a[i][i] <= 0.0 { 0.0 } else { 1.0 / a[i][i].sqrt() });
    for i in 0..3 {
        for j in 0..3 {
            a[i][j] *= scale[i] * scale[j];
        }
    }
    let mut vectors = [[1.0, 0.0, 0.0], [0.0, 1.0, 0.0], [0.0, 0.0, 1.0]];
    for _sweep in 0..20 {
        let mut rotated = false;
        for (i, j) in [(0, 1), (0, 2), (1, 2)] {
            if a[i][j] * a[i][j] <= 1.0e-15 * (a[i][i] * a[j][j]).abs() {
                continue;
            }
            rotated = true;
            let mut c = (a[j][j] - a[i][i]) / 2.0;
            let mut s = -a[i][j];
            let r = (c * c + s * s).sqrt();
            c /= r;
            s = ((1.0 - c) / 2.0).sqrt() * if s > 0.0 { 1.0 } else { -1.0 };
            c = ((1.0 + c) / 2.0).sqrt();
            for k in 0..3 {
                let (u, v) = (a[i][k], a[j][k]);
                a[i][k] = u * c + v * s;
                a[j][k] = v * c - u * s;
            }
            for row in a.iter_mut().chain(vectors.iter_mut()) {
                let (u, v) = (row[i], row[j]);
                row[i] = u * c + v * s;
                row[j] = v * c - u * s;
            }
            a[i][j] = 0.0;
            a[j][i] = 0.0;
        }
        if !rotated {
            break;
        }
    }
    let smallest = 1.0e-8 * a[0][0].max(a[1][1]).max(a[2][2]);
    let mut projected = [0.0; 3];
    for i in 0..3 {
        for j in 0..3 {
            projected[i] += vectors[j][i] * (b[j] * scale[j]);
        }
    }
    for i in 0..3 {
        if a[i][i] > smallest {
            projected[i] /= a[i][i];
        }
    }
    let mut solution = [0.0; 3];
    for i in 0..3 {
        for j in 0..3 {
            solution[i] += vectors[i][j] * projected[j];
        }
        solution[i] *= scale[i];
    }
    solution
}
