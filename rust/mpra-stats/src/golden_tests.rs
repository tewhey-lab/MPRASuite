//! Private numerics against R 4.1.2 and its OpenBLAS, whose values are in `tests/golden/stats` along with the
//! scripts that computed them. Whole models are compared by `tests/unit/test_deseq.py`.
//!
//! A tolerance of 0 asks for identical bits. These hold with glibc, whose logarithms and exponentials R used.

use crate::blas;
use crate::extended;
use crate::lapack;
use crate::lbfgsb;
use crate::linalg::Matrix;
use crate::loess::Loess;
use crate::log2::log2;
use crate::random::RRandom;
use crate::special::*;
use crate::statistics::*;
use crate::student::t_two_sided;
use crate::trend::Trend;

struct Table {
    header: Vec<String>,
    rows: Vec<Vec<String>>,
}

impl Table {
    fn read(name: &str) -> Table {
        let path = format!("{}/../../tests/golden/stats/{name}.tsv", env!("CARGO_MANIFEST_DIR"));
        let text = std::fs::read_to_string(&path).unwrap_or_else(|e| panic!("{path}: {e}"));
        let mut lines = text.lines().map(|line| line.split('\t').map(String::from).collect::<Vec<_>>());
        Table { header: lines.next().unwrap(), rows: lines.collect() }
    }

    fn text(&self, column: &str) -> Vec<&str> {
        let j = self.header.iter().position(|name| name == column).unwrap_or_else(|| panic!("no column {column}"));
        self.rows.iter().map(|row| row[j].as_str()).collect()
    }

    fn numbers(&self, column: &str) -> Vec<f64> {
        self.text(column).into_iter().map(|v| if v == "NA" { f64::NAN } else { v.parse().unwrap() }).collect()
    }
}

/// Largest relative difference; NaN and infinity must match exactly.
#[track_caller]
fn assert_close(label: &str, expected: &[f64], actual: &[f64], tolerance: f64) {
    assert_eq!(expected.len(), actual.len(), "{label}: length");
    let mut identical = 0;
    let mut worst: f64 = 0.0;
    for (i, (&e, &a)) in expected.iter().zip(actual).enumerate() {
        if e == a || (e.is_nan() && a.is_nan()) {
            identical += 1;
            continue;
        }
        let error = ((a - e) / e).abs();
        assert!(error <= tolerance, "{label}[{i}]: expected {e:e}, got {a:e} (relative error {error:e})");
        worst = worst.max(error);
    }
    println!("{label}: {identical} of {} identical, largest relative error {worst:e}", expected.len());
}

#[test]
fn gamma_functions() {
    let table = Table::read("numerics/gamma");
    let x = table.numbers("x");
    let apply = |f: fn(f64) -> f64| x.iter().map(|&x| f(x)).collect::<Vec<_>>();
    assert_close("lgamma", &table.numbers("lgamma"), &apply(lgamma), 0.0);
    assert_close("digamma", &table.numbers("digamma"), &apply(digamma), 0.0);
    assert_close("trigamma", &table.numbers("trigamma"), &apply(trigamma), 2e-15);
}

#[test]
fn logarithm_of_one_plus_x() {
    let table = Table::read("numerics/log1p");
    let logarithms: Vec<f64> = table.numbers("x").into_iter().map(ln_1p).collect();
    assert_close("log1p", &table.numbers("log1p"), &logarithms, 0.0);
    assert_eq!(ln_1p(-1.0), f64::NEG_INFINITY);
}

#[test]
fn base_2_logarithm() {
    let table = Table::read("numerics/log2");
    let logarithms: Vec<f64> = table.numbers("x").into_iter().map(log2).collect();
    assert_close("log2", &table.numbers("log2"), &logarithms, 0.0);
    assert_eq!((log2(0.0), log2(f64::INFINITY)), (f64::NEG_INFINITY, f64::INFINITY));
    assert!(log2(-1.0).is_nan() && log2(f64::NAN).is_nan());
    assert_eq!(log2(2f64.powi(-1074)), -1074.0);
}

#[test]
fn normal_distribution() {
    let table = Table::read("numerics/pnorm");
    let upper: Vec<f64> = table.numbers("z").into_iter().map(pnorm_upper).collect();
    assert_close("pnorm", &table.numbers("upper"), &upper, 0.0);
    let table = Table::read("numerics/qnorm");
    let q: Vec<f64> = table.numbers("p").into_iter().map(qnorm).collect();
    assert_close("qnorm", &table.numbers("q"), &q, 0.0);
}

#[test]
fn negative_binomial_density() {
    let table = Table::read("numerics/dnbinom");
    let (x, size, mu) = (table.numbers("x"), table.numbers("size"), table.numbers("mu"));
    let density: Vec<f64> = (0..x.len()).map(|i| ln_dnbinom_mu(x[i], size[i], mu[i])).collect();
    assert_close("dnbinom", &table.numbers("log_density"), &density, 0.0);
}

#[test]
fn student_t() {
    let table = Table::read("numerics/pt");
    let (t, df) = (table.numbers("t"), table.numbers("df"));
    let lower: Vec<f64> = t.iter().zip(&df).map(|(&t, &df)| t_two_sided(t, df as u32) / 2.0).collect();
    assert_close("pt", &table.numbers("lower"), &lower, 0.0);
}

#[test]
fn random_streams() {
    let table = Table::read("numerics/random");
    let (df, index) = (table.numbers("df"), table.numbers("index"));
    let (mut chi_squared, mut normal) = (Vec::new(), Vec::new());
    for wanted_df in 1..=3 {
        let mut random = RRandom::new(2);
        for block in 0..3 {
            let chi: Vec<f64> = (0..10_000).map(|_| random.chi_squared(f64::from(wanted_df))).collect();
            let sd = (f64::from(block) / 3.0).sqrt();
            let draws: Vec<f64> = (0..10_000).map(|_| if sd == 0.0 { 0.0 } else { sd * random.normal() }).collect();
            for i in (0..df.len()).filter(|&i| df[i] == f64::from(wanted_df)).skip(block as usize * 11).take(11) {
                chi_squared.push(chi[index[i] as usize]);
                normal.push(draws[index[i] as usize]);
            }
        }
    }
    assert_close("rchisq", &table.numbers("chisq"), &chi_squared, 0.0);
    assert_close("rnorm", &table.numbers("normal"), &normal, 0.0);
}

#[test]
fn loess_predictions() {
    let table = Table::read("numerics/loess");
    let grid = sequence(0.0, 8.0, 200);
    let y: Vec<f64> = grid.iter().map(|x| (x - 3.1) * (x - 3.1) / 10.0 + 0.05 * (17.0 * x).sin()).collect();
    let fit = Loess::new(&grid, &y, 0.2);
    let fitted: Vec<f64> = table.numbers("x").into_iter().map(|x| fit.predict(x)).collect();
    assert_close("loess", &table.numbers("fitted"), &fitted, 1e-12);
}

#[test]
fn density_modes() {
    let (input, table) = (Table::read("numerics/density_input"), Table::read("numerics/density"));
    let (names, values) = (input.text("sample"), input.numbers("value"));
    let modes: Vec<f64> = table
        .text("sample")
        .into_iter()
        .map(|wanted| {
            let sample: Vec<f64> =
                names.iter().zip(&values).filter(|(name, _)| **name == wanted).map(|(_, &v)| v).collect();
            density_mode(&sample).unwrap()
        })
        .collect();
    assert_close("density", &table.numbers("mode"), &modes, 1e-14);
}

#[test]
fn multiple_testing() {
    let table = Table::read("numerics/p_adjust");
    let p = table.numbers("p");
    assert_close("BH", &table.numbers("BH"), &p_adjust(&p, Adjustment::BenjaminiHochberg), 0.0);
    assert_close("bonferroni", &table.numbers("bonferroni"), &p_adjust(&p, Adjustment::Bonferroni), 0.0);
}

#[test]
fn paired_t_tests() {
    let table = Table::read("numerics/t_test");
    let columns = |prefix: &str| (1..=5).map(|j| table.numbers(&format!("{prefix}{j}"))).collect::<Vec<_>>();
    let (a, b) = (columns("a"), columns("b"));
    let row = |m: &[Vec<f64>], i: usize| m.iter().map(|column| column[i]).collect::<Vec<_>>();
    let (statistic, pvalue): (Vec<f64>, Vec<f64>) =
        (0..table.rows.len()).map(|i| paired_t_test(&row(&a, i), &row(&b, i))).unzip();
    assert_close("t statistic", &table.numbers("statistic"), &statistic, 0.0);
    assert_close("t p-value", &table.numbers("pvalue"), &pvalue, 0.0);
}

#[test]
fn bounded_optimisation() {
    let table = Table::read("numerics/optim");
    let (problem, expected) = (table.text("problem"), table.numbers("x"));
    let of = |name: &str| (0..expected.len()).filter(|&i| problem[i] == name).map(|i| expected[i]).collect::<Vec<_>>();
    let mut rosenbrock = |x: &[f64]| {
        let (a, b) = (x[1] - x[0] * x[0], 1.0 - x[0]);
        100.0 * (a * a) + b * b
    };
    let free = lbfgsb::minimise(&[-1.2, 1.0], -30.0, 30.0, &mut rosenbrock);
    let mut chained = |x: &[f64]| {
        extended::sum((0..x.len()).map(|i| {
            let before = if i == 0 { 1.0 } else { x[i - 1] };
            let distance = x[i] - before * before;
            (if i == 0 { 1.0 } else { 4.0 }) * (distance * distance)
        }))
    };
    let bounded = lbfgsb::minimise(&[3.0; 25], 2.0, 4.0, &mut chained);
    let mut bowl = |x: &[f64]| {
        let term = |x: f64, d: f64| 0.01 * (d * d) + 1e-4 * ((x * x) * (x * x));
        extended::sum([term(x[0], x[0] - 3.0), term(x[1], x[1] + 2.0)])
    };
    let flat = lbfgsb::minimise(&[0.0, 0.0], -30.0, 30.0, &mut bowl);
    assert!(free.converged && bounded.converged && flat.converged);
    assert_close("without active bounds", &of("free"), &free.x, 0.0);
    assert_close("with active bounds", &of("bounded"), &bounded.x, 0.0);
    assert_close("short first step", &of("flat"), &flat.x, 0.0);
}

#[test]
fn dispersion_trend() {
    let genes = Table::read("joint/dispersions");
    let (mean, estimate) = (genes.numbers("base_mean"), genes.numbers("gene_est"));
    let usable: Vec<usize> = (0..mean.len()).filter(|&g| estimate[g] > 1e-6).collect();
    let trend = Trend::fit(
        &usable.iter().map(|&g| mean[g].ln()).collect::<Vec<_>>(),
        &usable.iter().map(|&g| estimate[g].ln()).collect::<Vec<_>>(),
        &usable.iter().map(|&g| mean[g]).collect::<Vec<_>>(),
    )
    .unwrap();
    let vertices = Table::read("joint/trend_vertices");
    let at_vertices: Vec<f64> = vertices.numbers("log_mean").into_iter().map(|x| trend.predict(x)).collect();
    assert_close("trend", &vertices.numbers("log_dispersion"), &at_vertices, 0.0);
}

/// The inputs of `openblas.py`.
fn entry(i: usize, j: usize) -> f64 {
    ((31 * i * i + 57 * j * j + 13 * i * j + 37 * i + 101 * j) % 211) as f64 / 64.0 - 105.0 / 64.0
}

fn vector(n: usize, seed: usize) -> Vec<f64> {
    (0..n).map(|i| entry(i, seed) / (i + 3) as f64).collect()
}

/// First column and diagonal.
fn edge(a: &Matrix) -> Vec<f64> {
    a.col(0).iter().copied().chain((0..a.cols).map(|j| a[(j, j)])).collect()
}

#[test]
fn matrix_kernels() {
    let table = Table::read("openblas");
    let (kernel, size, value) = (table.text("kernel"), table.numbers("size"), table.numbers("value"));
    let check = |name: &str, wanted: usize, actual: &[f64]| {
        let expected: Vec<f64> =
            (0..value.len()).filter(|&i| kernel[i] == name && size[i] == wanted as f64).map(|i| value[i]).collect();
        assert!(!expected.is_empty(), "no reference for {name} {wanted}");
        assert_close(&format!("{name} {wanted}"), &expected, actual, 0.0);
    };
    for n in [1, 3, 4, 7, 8, 15, 16, 17, 31, 32, 50, 67] {
        let (x, y) = (vector(n, 1), vector(n, 2));
        check("dot", n, &[blas::dot(&x, &y)]);
        check("dot_strided", n, &[blas::dot_strided(n, &vector(5 * n, 1), 5, &vector(3 * n, 2), 3)]);
        check("norm", n, &[blas::norm(&x)]);
    }
    for rows in [4, 5, 6, 7, 20, 23] {
        for cols in [1, 2, 3, 4, 7] {
            let a = vector(rows * cols, 3);
            let mut y = vector(cols, 4);
            blas::add_transposed_times(&a, rows, &vector(rows, 5), &mut y);
            check("add_transposed_times", 100 * rows + cols, &y);
            let mut y = vector(rows, 6);
            blas::add_times(-1.0, &a, rows, &vector(cols, 7), &mut y);
            check("add_times", 100 * rows + cols, &y);
        }
    }
    let (rows, cols) = (3111, 3);
    let (a, x) = (vector(rows * cols, 3), vector(cols, 7));
    let product: Vec<f64> = (775..779)
        .chain(1554..1557)
        .chain(2331..2335)
        .chain([3110])
        .map(|i| blas::add_row_times(1.0, |j| a[j * rows + i], &x, 0.0, blas::in_block(i, rows, cols)))
        .collect();
    check("threaded_times", rows, &product);

    for p in [5, 6, 7, 8, 9, 12, 16, 17, 24, 39] {
        let x = Matrix::from_fn(p + 9, p, entry);
        let s = Matrix::from_fn(p, p, |i, j| {
            (0..p + 9).map(|k| x[(k, i)] * x[(k, j)] * (1 + 29 * k % 17) as f64 / 8.0).sum()
            // exact
        });
        check("determinant", p, &[lapack::lu_determinant(&mut s.clone())]);
        let mut solution = Matrix::from_fn(p, p, |i, j| f64::from(u8::from(i == j)));
        lapack::solve_many(s.clone(), &mut solution);
        check("solve", p, &edge(&solution));
        let mut inverse = s.clone();
        assert!(lapack::invert_positive_definite(&mut inverse));
        check("inverse", p, &edge(&inverse));
        let mut qr = lapack::Householder::new(p + 9, p);
        qr.q = x;
        qr.factorise();
        let r: Vec<f64> = (0..p).map(|j| qr.r[(j, j)]).chain(qr.r.col(p - 1).iter().copied()).collect();
        check("qr_r", p, &r);
        check("qr_q", p, qr.q.col(p - 1));
    }
}

#[test]
fn indefinite_matrix_has_no_cholesky_factor() {
    let mut a = Matrix::from_fn(5, 5, |i, j| if i == j { 1.0 } else { 2.0 });
    assert!(!lapack::invert_positive_definite(&mut a));
}

#[test]
fn median_and_mad_of_even_and_odd_samples() {
    assert_eq!(median(&mut [3.0, 1.0, 2.0]), 2.0);
    assert_eq!(median(&mut [4.0, 1.0, 2.0, 3.0]), 2.5);
    assert_eq!(mad(&[1.0, 2.0, 3.0, 4.0, 100.0]), 1.4826);
    assert_eq!(extended::mean(&[1.0, 2.0]), 1.5);
}
