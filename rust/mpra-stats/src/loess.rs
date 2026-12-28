//! One-dimensional local quadratic regression as R's `loess(y ~ x, span)` computes it by default: exact fits
//! at the vertices of a k-d tree and cubic Hermite interpolation between them (Cleveland and Grosse, 1991).

use crate::linalg::least_squares;

/// `control$cell`: a cell is split while it holds more than `n * span * CELL` points.
const CELL: f64 = 0.2;

struct Vertex {
    x: f64,
    value: f64,
    slope: f64,
}

pub struct Loess {
    /// In increasing order of x.
    vertices: Vec<Vertex>,
}

impl Loess {
    /// Fit `y` on strictly increasing `x`.
    pub fn new(x: &[f64], y: &[f64], span: f64) -> Loess {
        assert!(x.windows(2).all(|pair| pair[0] < pair[1]), "loess: x must be strictly increasing");
        let n = x.len();
        let (first, last) = (x[0], x[n - 1]);
        let margin = 0.005 * (last - first).max(1e-10 * first.abs().max(last.abs()) + 1e-30);
        let largest_leaf = (n as f64 * (span * CELL)).floor() as usize;

        let mut positions = vec![first - margin];
        split(x, 1, n, largest_leaf, &mut positions);
        positions.push(last + margin);

        let neighbours = n.min((n as f64 * span + 1e-5).floor() as usize);
        let vertices = positions
            .into_iter()
            .map(|at| {
                let (value, slope) = local_quadratic(x, y, at, neighbours, span);
                Vertex { x: at, value, slope }
            })
            .collect();
        Loess { vertices }
    }

    pub fn predict(&self, x: f64) -> f64 {
        // a point on a vertex belongs to the cell on its left
        let right = self.vertices.partition_point(|v| v.x < x).clamp(1, self.vertices.len() - 1);
        let (left, right) = (&self.vertices[right - 1], &self.vertices[right]);
        let width = right.x - left.x;
        let h = (x - left.x) / width;
        let phi0 = (1.0 - h) * (1.0 - h) * (1.0 + 2.0 * h);
        let phi1 = h * h * (3.0 - 2.0 * h);
        let psi0 = h * ((1.0 - h) * (1.0 - h));
        let psi1 = h * h * (h - 1.0);
        phi0 * left.value + phi1 * right.value + (psi0 * left.slope + psi1 * right.slope) * width
    }
}

/// Cut the points `first..=last` (1-based) at their median until cells are small, collecting the cuts in order.
fn split(x: &[f64], first: usize, last: usize, largest_leaf: usize, cuts: &mut Vec<f64>) {
    if last - first < largest_leaf {
        return;
    }
    let middle = (first + last) / 2;
    split(x, first, middle, largest_leaf, cuts);
    cuts.push(x[middle - 1]);
    split(x, middle + 1, last, largest_leaf, cuts);
}

/// Value and slope at `at` of the tricube-weighted quadratic through the nearest `neighbours` points.
fn local_quadratic(x: &[f64], y: &[f64], at: f64, neighbours: usize, span: f64) -> (f64, f64) {
    let mut squared: Vec<f64> = x.iter().map(|x| (x - at) * (x - at)).collect();
    let (_, &mut farthest, _) = squared.select_nth_unstable_by(neighbours - 1, f64::total_cmp);
    let radius = farthest * span.max(1.0);

    let (mut columns, mut response) = ([Vec::new(), Vec::new(), Vec::new()], Vec::new());
    for (x, y) in x.iter().zip(y) {
        let offset = x - at;
        let distance = offset * offset;
        if distance >= radius {
            continue; // weight zero
        }
        let relative = (distance / radius).sqrt();
        let cube = 1.0 - relative * relative * relative;
        let weight = (cube * cube * cube).sqrt();
        columns[0].push(weight);
        columns[1].push(weight * offset);
        columns[2].push(weight * distance);
        response.push(weight * y);
    }
    let fit = least_squares(&columns, &response);
    (fit[0], fit[1])
}
