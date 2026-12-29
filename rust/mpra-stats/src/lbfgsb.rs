//! Limited-memory BFGS in a box, as `optim(method = "L-BFGS-B")` runs it in R with default controls and
//! numerical gradients.
//!
//! This is version 2.3 of the algorithm of Byrd, Lu, Nocedal and Zhu (1995) with the line search of More and
//! Thuente (MINPACK-2). Every variable has the same finite lower and upper bound. Operations follow the order
//! of R's C code, because the iterates of flat likelihoods depend on rounding.
//!
//! Matrix names follow the paper: S and Y hold the last steps and gradient changes, theta scales the initial
//! Hessian, and the compact representation needs S'Y, S'S and two small Cholesky factors.

use crate::blas::{add_scaled, dot};

/// `control$lmm`: number of corrections kept.
const MEMORY: usize = 5;
/// `control$maxit`.
const MAX_ITERATIONS: usize = 100;
/// `control$factr` times the machine precision: relative decrease of the objective that ends the search.
const TOLERANCE: f64 = 1e7 * f64::EPSILON;
/// `control$ndeps`: step of the central differences.
const DIFFERENCE_STEP: f64 = 1e-3;
const MAX_LINE_SEARCH_STEPS: usize = 20;

pub struct Solution {
    pub x: Vec<f64>,
    /// `optim()$convergence == 0`.
    pub converged: bool,
}

/// Minimise `objective`, which must return finite values, over `lower <= x[i] <= upper`.
pub fn minimise(start: &[f64], lower: f64, upper: f64, mut objective: impl FnMut(&[f64]) -> f64) -> Solution {
    let n = start.len();
    let mut x: Vec<f64> = start.iter().map(|v| v.clamp(lower, upper)).collect();
    let mut f = objective(&x);
    let mut g = gradient(&mut x, lower, upper, &mut objective);
    if projected_gradient_norm(&x, &g, lower, upper) <= 0.0 {
        return Solution { x, converged: true };
    }
    let mut memory = Memory::new(n);
    let mut search = LineSearch::default();
    let mut iteration = 0;
    loop {
        let Ok(target) = memory.propose(&x, &g, lower, upper, iteration) else {
            memory.reset(); // a small factorisation failed: restart from steepest descent
            continue;
        };
        let mut direction: Vec<f64> = target.iter().zip(&x).map(|(z, x)| z - x).collect();

        // line search along the direction
        let (x_old, f_old, g_old) = (x.clone(), f, g.clone());
        let squared_length = dot(&direction, &direction);
        let longest = if iteration == 0 { 1.0 } else { longest_step(&x, &direction, lower, upper) };
        let slope_old = dot(&g, &direction);
        let mut slope = slope_old;
        let mut step = 1.0;
        let mut accepted = false;
        if slope_old < 0.0 {
            search.start(f, slope_old, step, longest);
            for _ in 0..MAX_LINE_SEARCH_STEPS {
                if step == 1.0 {
                    x.copy_from_slice(&target);
                } else {
                    for i in 0..n {
                        x[i] = step * direction[i] + x_old[i];
                    }
                }
                f = objective(&x);
                g = gradient(&mut x, lower, upper, &mut objective);
                slope = dot(&g, &direction);
                if search.accepts(f, slope, &mut step) {
                    accepted = true;
                    break;
                }
            }
        }
        if !accepted {
            (x, f, g) = (x_old, f_old, g_old);
            if memory.len == 0 {
                return Solution { x, converged: false };
            }
            memory.reset();
            continue;
        }

        iteration += 1;
        if iteration > MAX_ITERATIONS {
            return Solution { x, converged: false };
        }
        if projected_gradient_norm(&x, &g, lower, upper) <= 0.0
            || f_old - f <= TOLERANCE * f_old.abs().max(f.abs()).max(1.0)
        {
            return Solution { x, converged: true };
        }

        let change: Vec<f64> = g.iter().zip(&g_old).map(|(new, old)| new - old).collect();
        let (curvature, decrease) = if step == 1.0 {
            (slope - slope_old, -slope_old)
        } else {
            for d in &mut direction {
                *d *= step;
            }
            ((slope - slope_old) * step, -slope_old * step)
        };
        if curvature <= f64::EPSILON * decrease {
            memory.updated = false;
            continue;
        }
        let squared_step = if step == 1.0 { squared_length } else { step * step * squared_length };
        if memory.update(&direction, &change, curvature, squared_step).is_err() {
            memory.reset();
        }
    }
}

/// Central differences; a point outside the box is moved onto its boundary.
fn gradient(x: &mut [f64], lower: f64, upper: f64, objective: &mut impl FnMut(&[f64]) -> f64) -> Vec<f64> {
    (0..x.len())
        .map(|i| {
            let centre = x[i];
            let (mut above, mut up) = (centre + DIFFERENCE_STEP, DIFFERENCE_STEP);
            if above > upper {
                above = upper;
                up = above - centre;
            }
            x[i] = above;
            let f_above = objective(x);
            let (mut below, mut down) = (centre - DIFFERENCE_STEP, DIFFERENCE_STEP);
            if below < lower {
                below = lower;
                down = centre - below;
            }
            x[i] = below;
            let f_below = objective(x);
            x[i] = centre;
            (f_above - f_below) / (up + down)
        })
        .collect()
}

fn projected_gradient_norm(x: &[f64], g: &[f64], lower: f64, upper: f64) -> f64 {
    x.iter().zip(g).fold(0.0, |norm, (&x, &g)| {
        let projected = if g < 0.0 { g.max(x - upper) } else { g.min(x - lower) };
        f64::max(norm, projected.abs())
    })
}

/// Longest step along `direction` that stays in the box; never below 1, because x + direction lies in it up
/// to rounding.
fn longest_step(x: &[f64], direction: &[f64], lower: f64, upper: f64) -> f64 {
    let mut longest: f64 = 1e10;
    for (&x, &d) in x.iter().zip(direction) {
        let room = if d < 0.0 { lower - x } else { upper - x };
        if d != 0.0 && (d * longest).abs() > room.abs() {
            longest = room / d;
        }
    }
    longest.max(1.0)
}

/// A small matrix factorisation or triangular solve failed.
struct Singular;

/// Square matrix with a fixed capacity, addressed as `m[column][row]`.
type Block<const SIZE: usize> = [[f64; SIZE]; SIZE];
const PAIRS: usize = 2 * MEMORY;

/// Cholesky factor R of a = R'R for the leading `n` x `n` block from `at`, upper triangle (LINPACK dpofa with
/// R's relative tolerance).
fn cholesky<const SIZE: usize>(a: &mut Block<SIZE>, at: usize, n: usize) -> Result<(), Singular> {
    for j in at..at + n {
        let mut squares = 0.0;
        for k in at..j {
            let t = (a[j][k] - dot(&a[k][at..k], &a[j][at..k])) / a[k][k];
            a[j][k] = t;
            squares += t * t;
        }
        let rest = a[j][j] - squares;
        if rest <= 1e-14 * a[j][j].abs() {
            return Err(Singular);
        }
        a[j][j] = rest.sqrt();
    }
    Ok(())
}

/// Solve R'x = b in place.
fn solve_transposed<const SIZE: usize>(r: &Block<SIZE>, b: &mut [f64]) -> Result<(), Singular> {
    check_diagonal(r, b.len())?;
    for j in 0..b.len() {
        b[j] = (b[j] - dot(&r[j][..j], &b[..j])) / r[j][j];
    }
    Ok(())
}

/// Solve R x = b in place.
fn solve_upper<const SIZE: usize>(r: &Block<SIZE>, b: &mut [f64]) -> Result<(), Singular> {
    check_diagonal(r, b.len())?;
    for j in (0..b.len()).rev() {
        b[j] /= r[j][j];
        let (above, solved) = b.split_at_mut(j);
        add_scaled(above, -solved[0], &r[j][..j]);
    }
    Ok(())
}

fn check_diagonal<const SIZE: usize>(r: &Block<SIZE>, n: usize) -> Result<(), Singular> {
    if (0..n).any(|i| r[i][i] == 0.0) {
        Err(Singular)
    } else {
        Ok(())
    }
}

/// The BFGS matrix B in compact form, and the partition of the variables at the last Cauchy point.
struct Memory {
    n: usize,
    len: usize,
    theta: f64,
    /// Steps and gradient changes, oldest first.
    steps: Vec<Vec<f64>>,
    changes: Vec<Vec<f64>>,
    /// S'Y below and on the diagonal, S'S above and on it: `sy[column][row]`.
    sy: Block<MEMORY>,
    ss: Block<MEMORY>,
    /// Cholesky factor of theta S'S + L D^-1 L'.
    middle: Block<MEMORY>,
    /// Inner products over free and bound variables that make up the subspace matrix, kept between
    /// iterations and corrected for variables that change sides.
    products: Block<PAIRS>,
    /// Factorised subspace matrix K.
    subspace: Block<PAIRS>,
    updates: usize,
    updated: bool,
    free: Vec<usize>,
    bound: Vec<usize>,
}

impl Memory {
    fn new(n: usize) -> Memory {
        Memory {
            n,
            len: 0,
            theta: 1.0,
            steps: Vec::new(),
            changes: Vec::new(),
            sy: [[0.0; MEMORY]; MEMORY],
            ss: [[0.0; MEMORY]; MEMORY],
            middle: [[0.0; MEMORY]; MEMORY],
            products: [[0.0; PAIRS]; PAIRS],
            subspace: [[0.0; PAIRS]; PAIRS],
            updates: 0,
            updated: false,
            free: (0..n).collect(),
            bound: Vec::new(),
        }
    }

    fn reset(&mut self) {
        self.len = 0;
        self.theta = 1.0;
        self.steps.clear();
        self.changes.clear();
        self.updates = 0;
        self.updated = false;
    }

    /// Minimiser of the quadratic model: the generalised Cauchy point, improved over the free variables.
    fn propose(
        &mut self, x: &[f64], g: &[f64], lower: f64, upper: f64, iteration: usize,
    ) -> Result<Vec<f64>, Singular> {
        let CauchyPoint { x: mut target, at_bound, projection } = self.cauchy_point(x, g, lower, upper)?;
        let (entering, leaving) = self.partition(&at_bound, iteration);
        if self.free.is_empty() || self.len == 0 {
            return Ok(target);
        }
        if self.updated || !entering.is_empty() || !leaving.is_empty() {
            self.factorise_subspace(&entering, &leaving)?;
        }
        self.minimise_subspace(x, g, lower, upper, &mut target, &projection)?;
        Ok(target)
    }

    /// First local minimiser of the model along the projected gradient direction.
    fn cauchy_point(&self, x: &[f64], g: &[f64], lower: f64, upper: f64) -> Result<CauchyPoint, Singular> {
        let len = self.len;
        let mut at_bound = vec![false; self.n];
        let mut direction = vec![0.0; self.n];
        let mut p = vec![0.0; 2 * len]; // W'd
        let mut c = vec![0.0; 2 * len]; // W'(target - x)
        let mut target = x.to_vec();
        let mut f1 = 0.0;
        let mut breaks: Vec<(f64, usize)> = Vec::with_capacity(self.n);
        for i in 0..self.n {
            let descent = -g[i];
            let (below, above) = (x[i] - lower, upper - x[i]);
            at_bound[i] = if below <= 0.0 { descent <= 0.0 } else { above <= 0.0 && descent >= 0.0 };
            if at_bound[i] || descent == 0.0 {
                continue;
            }
            direction[i] = descent;
            f1 -= descent * descent;
            for j in 0..len {
                p[j] += self.changes[j][i] * descent;
                p[len + j] += self.steps[j][i] * descent;
            }
            breaks.push(if descent < 0.0 { (below / -descent, i) } else { (above / descent, i) });
        }
        if self.theta != 1.0 {
            for v in &mut p[len..] {
                *v *= self.theta;
            }
        }
        if breaks.is_empty() {
            return Ok(CauchyPoint { x: target, at_bound, projection: c });
        }
        let mut f2 = -self.theta * f1;
        let smallest_f2 = f64::EPSILON * f2;
        if len > 0 {
            f2 -= dot(&self.middle_product(&p)?, &p);
        }
        let mut to_minimum = -f1 / f2;
        let mut travelled = 0.0;
        let mut position = 0.0;
        let all_can_be_bound = breaks.len() == self.n;
        let mut queue = BreakQueue::new(breaks);
        let mut row = vec![0.0; 2 * len];
        while let Some((next, i)) = queue.pop() {
            let length = next - position;
            position = next;
            if to_minimum < length {
                break;
            }
            // variable i reaches its bound before the minimum
            travelled += length;
            let speed = std::mem::replace(&mut direction[i], 0.0);
            target[i] = if speed > 0.0 { upper } else { lower };
            let shift = target[i] - x[i];
            at_bound[i] = true;
            if queue.is_empty() && all_can_be_bound {
                add_scaled(&mut c, length, &p);
                return Ok(CauchyPoint { x: target, at_bound, projection: c });
            }
            let speed2 = speed * speed;
            f1 += length * f2 + speed2 - self.theta * speed * shift;
            f2 -= self.theta * speed2;
            if len > 0 {
                add_scaled(&mut c, length, &p);
                for j in 0..len {
                    row[j] = self.changes[j][i];
                    row[len + j] = self.theta * self.steps[j][i];
                }
                let v = self.middle_product(&row)?;
                let (with_c, with_p, with_row) = (dot(&c, &v), dot(&p, &v), dot(&row, &v));
                add_scaled(&mut p, -speed, &row);
                f1 += speed * with_c;
                f2 += 2.0 * speed * with_p - speed2 * with_row;
            }
            f2 = f2.max(smallest_f2);
            to_minimum = if queue.is_empty() { 0.0 } else { -f1 / f2 };
        }
        let last = to_minimum.max(0.0);
        travelled += last;
        add_scaled(&mut target, travelled, &direction);
        add_scaled(&mut c, last, &p);
        Ok(CauchyPoint { x: target, at_bound, projection: c })
    }

    /// Product of the 2 len x 2 len middle matrix of the compact form with `v`.
    fn middle_product(&self, v: &[f64]) -> Result<Vec<f64>, Singular> {
        let len = self.len;
        let mut p = vec![0.0; 2 * len];
        if len == 0 {
            return Ok(p);
        }
        let sy = |row: usize, col: usize| self.sy[col][row];
        p[len] = v[len];
        for i in 1..len {
            let sum = (0..i).fold(0.0, |sum, k| sum + sy(i, k) * v[k] / sy(k, k));
            p[len + i] = v[len + i] + sum;
        }
        solve_transposed(&self.middle, &mut p[len..])?;
        for i in 0..len {
            p[i] = v[i] / sy(i, i).sqrt();
        }
        solve_upper(&self.middle, &mut p[len..])?;
        for i in 0..len {
            p[i] = -p[i] / sy(i, i).sqrt();
            p[i] += (i + 1..len).fold(0.0, |sum, k| sum + sy(k, i) * p[len + k] / sy(i, i));
        }
        Ok(p)
    }

    /// Split the variables by their status at the Cauchy point; returns those that became free and those
    /// that became bound.
    fn partition(&mut self, at_bound: &[bool], iteration: usize) -> (Vec<usize>, Vec<usize>) {
        let (mut entering, mut leaving) = (Vec::new(), Vec::new());
        if iteration > 0 {
            leaving = self.free.iter().rev().copied().filter(|&i| at_bound[i]).collect();
            entering = self.bound.iter().copied().filter(|&i| !at_bound[i]).collect();
        }
        self.free = (0..self.n).filter(|&i| !at_bound[i]).collect();
        self.bound = (0..self.n).rev().filter(|&i| at_bound[i]).collect();
        (entering, leaving)
    }

    /// Form and factorise the indefinite matrix K of the subspace problem.
    fn factorise_subspace(&mut self, entering: &[usize], leaving: &[usize]) -> Result<(), Singular> {
        const M: usize = MEMORY;
        let len = self.len;
        let (steps, changes) = (&self.steps, &self.changes);
        let over = |set: &[usize], a: &[f64], b: &[f64]| set.iter().fold(0.0, |sum, &k| sum + a[k] * b[k]);
        let products = &mut self.products;
        let old = if self.updated {
            if self.updates > M {
                for j in 0..M - 1 {
                    for i in j..M - 1 {
                        products[j][i] = products[j + 1][i + 1];
                        products[M + j][M + i] = products[M + j + 1][M + i + 1];
                    }
                    for i in 0..M - 1 {
                        products[j][M + i] = products[j + 1][M + i + 1];
                    }
                }
            }
            let last = len - 1;
            for j in 0..len {
                products[j][last] = over(&self.free, &changes[last], &changes[j]);
                products[M + j][M + last] = over(&self.bound, &steps[last], &steps[j]);
                products[j][M + last] = over(&self.bound, &steps[last], &changes[j]);
            }
            for i in 0..len {
                products[last][M + i] = over(&self.free, &steps[i], &changes[last]);
            }
            last
        } else {
            len
        };
        for i in 0..old {
            for j in 0..=i {
                products[j][i] =
                    products[j][i] + over(entering, &changes[i], &changes[j]) - over(leaving, &changes[i], &changes[j]);
                products[M + j][M + i] =
                    products[M + j][M + i] - over(entering, &steps[i], &steps[j]) + over(leaving, &steps[i], &steps[j]);
            }
        }
        for i in 0..old {
            for j in 0..old {
                let gained = over(entering, &steps[i], &changes[j]);
                let lost = over(leaving, &steps[i], &changes[j]);
                products[j][M + i] += if i <= j { gained - lost } else { -gained + lost };
            }
        }

        let k = &mut self.subspace;
        for i in 0..len {
            for j in 0..=i {
                k[i][j] = products[j][i] / self.theta;
                k[len + i][len + j] = products[M + j][M + i] * self.theta;
            }
            for j in 0..i {
                k[len + i][j] = -products[j][M + i];
            }
            for j in i..len {
                k[len + i][j] = products[j][M + i];
            }
            k[i][i] += self.sy[i][i];
        }
        cholesky(k, 0, len)?;
        let factor = *k;
        for column in &mut k[len..2 * len] {
            solve_transposed(&factor, &mut column[..len])?;
        }
        for i in len..2 * len {
            for j in i..2 * len {
                k[j][i] += dot(&k[i][..len], &k[j][..len]);
            }
        }
        cholesky(k, len, len)
    }

    /// Newton step over the free variables from the Cauchy point, cut back to the box.
    fn minimise_subspace(
        &self, x: &[f64], g: &[f64], lower: f64, upper: f64, target: &mut [f64], projection: &[f64],
    ) -> Result<(), Singular> {
        let (len, theta) = (self.len, self.theta);
        let mut d: Vec<f64> = self.free.iter().map(|&k| -theta * (target[k] - x[k]) - g[k]).collect();
        let p = self.middle_product(projection)?;
        for j in 0..len {
            let (a1, a2) = (p[j], theta * p[len + j]);
            for (d, &k) in d.iter_mut().zip(&self.free) {
                *d += self.changes[j][k] * a1 + self.steps[j][k] * a2;
            }
        }

        let mut w = vec![0.0; 2 * len];
        for j in 0..len {
            let (mut by_change, mut by_step) = (0.0, 0.0);
            for (d, &k) in d.iter().zip(&self.free) {
                by_change += self.changes[j][k] * d;
                by_step += self.steps[j][k] * d;
            }
            w[j] = by_change;
            w[len + j] = theta * by_step;
        }
        solve_transposed(&self.subspace, &mut w)?;
        for v in &mut w[..len] {
            *v = -*v;
        }
        solve_upper(&self.subspace, &mut w)?;
        for j in 0..len {
            for (d, &k) in d.iter_mut().zip(&self.free) {
                *d += self.changes[j][k] * w[j] / theta + self.steps[j][k] * w[len + j];
            }
        }
        for d in &mut d {
            *d /= theta;
        }

        let mut fraction = 1.0;
        let mut blocking = None;
        for (i, (&d, &k)) in d.iter().zip(&self.free).enumerate() {
            let room = if d < 0.0 { lower - target[k] } else { upper - target[k] };
            let limit = if d == 0.0 {
                1.0
            } else if (d < 0.0 && room >= 0.0) || (d > 0.0 && room <= 0.0) {
                0.0
            } else if (d * fraction).abs() > room.abs() {
                room / d
            } else {
                fraction
            };
            if limit < fraction {
                fraction = limit;
                blocking = Some(i);
            }
        }
        if let Some(i) = blocking {
            target[self.free[i]] = if d[i] > 0.0 { upper } else { lower };
            d[i] = 0.0;
        }
        for (d, &k) in d.iter().zip(&self.free) {
            target[k] += fraction * d;
        }
        Ok(())
    }

    /// Append a step and gradient change with `curvature` = step . change.
    fn update(&mut self, step: &[f64], change: &[f64], curvature: f64, squared_step: f64) -> Result<(), Singular> {
        self.updated = true;
        self.updates += 1;
        if self.updates <= MEMORY {
            self.len = self.updates;
        } else {
            self.steps.remove(0);
            self.changes.remove(0);
            for j in 0..MEMORY - 1 {
                for i in 0..=j {
                    self.ss[j][i] = self.ss[j + 1][i + 1];
                }
                for i in j..MEMORY - 1 {
                    self.sy[j][i] = self.sy[j + 1][i + 1];
                }
            }
        }
        self.steps.push(step.to_vec());
        self.changes.push(change.to_vec());
        self.theta = dot(change, change) / curvature;
        let last = self.len - 1;
        for j in 0..last {
            self.sy[j][last] = dot(step, &self.changes[j]);
            self.ss[last][j] = dot(&self.steps[j], step);
        }
        self.ss[last][last] = squared_step;
        self.sy[last][last] = curvature;

        // Cholesky factor of theta S'S + L D^-1 L'
        for j in 0..self.len {
            for i in 0..=j {
                let sum = (0..i).fold(0.0, |sum, k| sum + self.sy[k][i] * self.sy[k][j] / self.sy[k][k]);
                self.middle[j][i] = sum + self.theta * self.ss[j][i];
            }
        }
        cholesky(&mut self.middle, 0, self.len)
    }
}

struct CauchyPoint {
    x: Vec<f64>,
    at_bound: Vec<bool>,
    /// W'(x_cauchy - x).
    projection: Vec<f64>,
}

/// Breakpoints in increasing order: the smallest first, the rest from a heap built only when needed.
struct BreakQueue {
    items: Vec<(f64, usize)>,
    popped: usize,
    smallest: usize,
}

impl BreakQueue {
    fn new(items: Vec<(f64, usize)>) -> BreakQueue {
        let smallest = (1..items.len()).fold(0, |best, i| if items[i].0 < items[best].0 { i } else { best });
        BreakQueue { items, popped: 0, smallest }
    }

    fn is_empty(&self) -> bool {
        self.items.is_empty()
    }

    fn pop(&mut self) -> Option<(f64, usize)> {
        if self.items.is_empty() {
            return None;
        }
        self.popped += 1;
        if self.popped == 1 {
            return Some(self.items.swap_remove(self.smallest));
        }
        if self.popped == 2 {
            for k in 1..self.items.len() {
                self.sift_up(k);
            }
        }
        self.remove_root()
    }

    fn sift_up(&mut self, mut i: usize) {
        while i > 0 {
            let parent = (i - 1) / 2;
            if self.items[i].0 >= self.items[parent].0 {
                break;
            }
            self.items.swap(i, parent);
            i = parent;
        }
    }

    fn remove_root(&mut self) -> Option<(f64, usize)> {
        let root = self.items.swap_remove(0);
        let mut i = 0;
        loop {
            let mut child = 2 * i + 1;
            if child >= self.items.len() {
                break;
            }
            if child + 1 < self.items.len() && self.items[child + 1].0 < self.items[child].0 {
                child += 1;
            }
            if self.items[child].0 >= self.items[i].0 {
                break;
            }
            self.items.swap(i, child);
            i = child;
        }
        Some(root)
    }
}

/// Step length, objective and slope at one point of the line search.
#[derive(Clone, Copy, Default)]
struct Point {
    step: f64,
    f: f64,
    slope: f64,
}

/// Search for a step with sufficient decrease and small slope (More and Thuente, 1994).
#[derive(Default)]
struct LineSearch {
    bracketed: bool,
    first_stage: bool,
    f0: f64,
    slope0: f64,
    /// End points of the interval of uncertainty; `best` has the smallest objective so far.
    best: Point,
    other: Point,
    min: f64,
    max: f64,
    width: f64,
    previous_width: f64,
    longest: f64,
}

const DECREASE: f64 = 1e-3;
const CURVATURE: f64 = 0.9;
const INTERVAL: f64 = 0.1;

impl LineSearch {
    fn start(&mut self, f: f64, slope: f64, step: f64, longest: f64) {
        let origin = Point { step: 0.0, f, slope };
        *self = LineSearch {
            bracketed: false,
            first_stage: true,
            f0: f,
            slope0: slope,
            best: origin,
            other: origin,
            min: 0.0,
            max: step + step * 4.0,
            width: longest,
            previous_width: longest / 0.5,
            longest,
        };
    }

    /// Whether the search ends at `step`, where the objective is `f`; otherwise `step` becomes the next trial.
    fn accepts(&mut self, f: f64, slope: f64, step: &mut f64) -> bool {
        let slope_test = DECREASE * self.slope0;
        let f_test = self.f0 + *step * slope_test;
        if self.first_stage && f <= f_test && slope >= 0.0 {
            self.first_stage = false;
        }
        let out_of_room = self.bracketed && (*step <= self.min || *step >= self.max);
        let too_narrow = self.bracketed && self.max - self.min <= INTERVAL * self.max;
        let at_longest = *step == self.longest && f <= f_test && slope <= slope_test;
        let at_shortest = *step == 0.0 && (f > f_test || slope >= slope_test);
        let converged = f <= f_test && slope.abs() <= CURVATURE * -self.slope0;
        if out_of_room || too_narrow || at_longest || at_shortest || converged {
            return true;
        }

        let here = Point { step: *step, f, slope };
        if self.first_stage && f <= self.best.f && f > f_test {
            // use the objective minus the required decrease until a lower value is found
            let lowered = |p: Point| Point { step: p.step, f: p.f - p.step * slope_test, slope: p.slope - slope_test };
            let raised = |p: Point| Point { step: p.step, f: p.f + p.step * slope_test, slope: p.slope + slope_test };
            self.best = lowered(self.best);
            self.other = lowered(self.other);
            *step = self.next_step(lowered(here));
            self.best = raised(self.best);
            self.other = raised(self.other);
        } else {
            *step = self.next_step(here);
        }
        if self.bracketed {
            if (self.other.step - self.best.step).abs() >= self.previous_width * 0.66 {
                *step = self.best.step + (self.other.step - self.best.step) * 0.5;
            }
            self.previous_width = self.width;
            self.width = (self.other.step - self.best.step).abs();
            self.min = self.best.step.min(self.other.step);
            self.max = self.best.step.max(self.other.step);
        } else {
            self.min = *step + (*step - self.best.step) * 1.1;
            self.max = *step + (*step - self.best.step) * 4.0;
        }
        *step = step.clamp(0.0, self.longest);
        if self.bracketed && (*step <= self.min || *step >= self.max || self.max - self.min <= INTERVAL * self.max) {
            *step = self.best.step;
        }
        false
    }

    /// Safeguarded cubic or quadratic step from `here`, and update of the interval of uncertainty.
    fn next_step(&mut self, here: Point) -> f64 {
        let (best, other) = (self.best, self.other);
        let sign = here.slope * (best.slope / best.slope.abs());
        let towards_best = best.step - here.step;
        let secant = here.step + here.slope / (here.slope - best.slope) * towards_best;
        // theta, scale and discriminant of the cubic through `here` and another point
        let cubic = |drop: f64, span: f64, slope: f64| {
            let theta = drop * 3.0 / span + slope + here.slope;
            let scale = theta.abs().max(slope.abs()).max(here.slope.abs());
            let relative = theta / scale;
            (theta, scale, relative * relative - slope / scale * (here.slope / scale))
        };
        let from_best = || cubic(best.f - here.f, here.step - best.step, best.slope);
        let next;
        if here.f > best.f {
            let (theta, scale, discriminant) = from_best();
            let mut gamma = scale * discriminant.max(0.0).sqrt();
            if here.step < best.step {
                gamma = -gamma;
            }
            let p = gamma - best.slope + theta;
            let q = gamma - best.slope + gamma + here.slope;
            let by_cubic = best.step + p / q * (here.step - best.step);
            let by_quadratic = best.step
                + best.slope / ((best.f - here.f) / (here.step - best.step) + best.slope) / 2.0
                    * (here.step - best.step);
            next = if (by_cubic - best.step).abs() < (by_quadratic - best.step).abs() {
                by_cubic
            } else {
                by_cubic + (by_quadratic - by_cubic) / 2.0
            };
            self.bracketed = true;
        } else if sign < 0.0 {
            let (theta, scale, discriminant) = from_best();
            let mut gamma = scale * discriminant.max(0.0).sqrt();
            if here.step > best.step {
                gamma = -gamma;
            }
            let p = gamma - here.slope + theta;
            let q = gamma - here.slope + gamma + best.slope;
            let by_cubic = here.step + p / q * towards_best;
            next = if (by_cubic - here.step).abs() > (secant - here.step).abs() { by_cubic } else { secant };
            self.bracketed = true;
        } else if here.slope.abs() < best.slope.abs() {
            let (theta, scale, discriminant) = from_best();
            let mut gamma = if discriminant < 0.0 { 0.0 } else { scale * discriminant.sqrt() };
            if here.step > best.step {
                gamma = -gamma;
            }
            let p = gamma - here.slope + theta;
            let q = gamma + (best.slope - here.slope) + gamma;
            let r = p / q;
            let by_cubic = if r < 0.0 && gamma != 0.0 {
                here.step + r * towards_best
            } else if here.step > best.step {
                self.max
            } else {
                self.min
            };
            let cubic_is_closer = (by_cubic - here.step).abs() < (secant - here.step).abs();
            if self.bracketed {
                let chosen = if cubic_is_closer { by_cubic } else { secant };
                let limit = here.step + (other.step - here.step) * 0.66;
                next = if here.step > best.step { limit.min(chosen) } else { limit.max(chosen) };
            } else {
                let cubic_is_farther = (by_cubic - here.step).abs() > (secant - here.step).abs();
                let chosen = if cubic_is_farther { by_cubic } else { secant };
                next = self.max.min(chosen).max(self.min);
            }
        } else if self.bracketed {
            let (theta, scale, discriminant) = cubic(here.f - other.f, other.step - here.step, other.slope);
            let mut gamma = scale * discriminant.max(0.0).sqrt();
            if here.step > other.step {
                gamma = -gamma;
            }
            let p = gamma - here.slope + theta;
            let q = gamma - here.slope + gamma + other.slope;
            next = here.step + p / q * (other.step - here.step);
        } else {
            next = if here.step > best.step { self.max } else { self.min };
        }

        if here.f > best.f {
            self.other = here;
        } else {
            if sign < 0.0 {
                self.other = best;
            }
            self.best = here;
        }
        next
    }
}
