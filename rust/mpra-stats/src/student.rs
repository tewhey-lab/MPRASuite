//! P-values of Student's t as R's `pt` computes them, to the last bit.
//!
//! They are values of the incomplete beta function with 1/2 as one of its parameters. R evaluates it with Algorithm 708 of
//! Didonato and Morris (ACM Trans. Math. Softw. 18, 1992), of which only the parts for such a parameter are here. The order of
//! the operations is R's and part of the method. Structure and coefficients come from the C version of the algorithm in
//! SciPy 1.14, Copyright (C) 2024 SciPy developers, under the licence in `THIRD-PARTY.txt`.
#![allow(clippy::excessive_precision)] // coefficients are quoted with the digits of their source

use crate::special::{ln_1p, power};

/// Relative size of the last term of a sum.
const TOLERANCE: f64 = 1e-15;
const SQRT_PI: f64 = 1.772_453_850_905_516_027_298_167_483_341;

/// Two-sided p-value P(|T| >= |t|) of Student's t with `df` >= 1 degrees of freedom: `2 * pt(-abs(t), df)`.
pub fn t_two_sided(t: f64, df: u32) -> f64 {
    let n = f64::from(df);
    if t.is_nan() {
        t
    } else if t == 0.0 {
        1.0
    } else if t.is_infinite() {
        0.0
    } else if n > t * t {
        incomplete_beta(0.5, n / 2.0, t * t / (n + t * t)).1
    } else {
        incomplete_beta(n / 2.0, 0.5, 1.0 / (1.0 + t / n * t)).0
    }
}

fn complement(p: f64) -> f64 {
    0.5 - p + 0.5
}

/// I_x(a, b) and 1 - I_x(a, b). One of `a` and `b` is 1/2, the other at least that.
fn incomplete_beta(a: f64, b: f64, x: f64) -> (f64, f64) {
    let y = complement(x);
    if y == 0.0 {
        return (1.0, 0.0);
    }
    let swapped = x > 0.5;
    let (a, b, x, y) = if swapped { (b, a, y, x) } else { (a, b, x, y) };
    let (lower, upper) = if b <= 1.0 || (x < 0.1 && power(x * b, a) <= 0.7) {
        let p = power_series(a, b, x);
        (p, complement(p))
    } else {
        let q = if x >= 0.29 {
            power_series(b, a, y)
        } else if b > 15.0 {
            expansion(b, y, x, 0.0)
        } else {
            expansion(b + 20.0, y, x, first_20_terms(b, y, x))
        };
        (complement(q), q)
    };
    if swapped {
        (upper, lower)
    } else {
        (lower, upper)
    }
}

/// I_x(a, b) as a power series in x.
fn power_series(a: f64, b: f64, x: f64) -> f64 {
    let large = a.max(b);
    // x^a / (a Beta(a, b))
    let factor = if large <= 1.0 {
        let gammas = (inverse_gamma(a) + 1.0) * (inverse_gamma(b) + 1.0) / inverse_gamma_of_sum(a + b);
        power(x, a) * (gammas * (b / (a + b)))
    } else if large < 8.0 {
        let (ln_gammas, numerator, denominator) = reduced_beta(large);
        (a * x.ln() - ln_gammas).exp() * (0.5 / a) * numerator / denominator
    } else {
        0.5 / a * (a * x.ln() - (ln_gamma_three_halves() + ln_gamma_ratio(large))).exp()
    };
    if factor == 0.0 {
        return factor;
    }
    let (mut n, mut coefficient, mut sum) = (0.0, 1.0, 0.0);
    loop {
        n += 1.0;
        coefficient *= (0.5 - b / n + 0.5) * x;
        let term = coefficient / (a + n);
        sum += term;
        if term.abs() <= TOLERANCE / a {
            return factor * (a * sum + 1.0);
        }
    }
}

/// I_x(a, 1/2) - I_x(a + 20, 1/2) for a > 1, where y = 1 - x is at most 3/8.
fn first_20_terms(a: f64, x: f64, y: f64) -> f64 {
    let exponent = a * ln_1p_rational(-y) + 0.5 * y.ln();
    // x^a y^(1/2) / Beta(a, 1/2)
    let factor = if a >= 8.0 {
        0.5 * (exponent - (ln_gamma_three_halves() + ln_gamma_ratio(a))).exp()
    } else {
        let (ln_gammas, numerator, denominator) = reduced_beta(a);
        0.5 * (exponent - ln_gammas).exp() * numerator / denominator
    };
    let (mut term, mut sum) = (1.0, 1.0);
    for i in 0..19 {
        let i = f64::from(i);
        term *= (a + 0.5 + i) / (a + 1.0 + i) * x;
        sum += term;
        if term <= TOLERANCE * sum {
            break;
        }
    }
    factor / a * sum
}

/// `so_far` + I_x(a, 1/2) by the asymptotic expansion for a >= 15, where y = 1 - x is at most 3/8.
fn expansion(a: f64, x: f64, y: f64, so_far: f64) -> f64 {
    debug_assert!(x > y);
    let nu = a + (0.5 - 1.0) * 0.5;
    let ln_x = ln_1p_rational(-y);
    let z = -nu * ln_x;
    let ln_r = 0.5f64.ln() + ln_1p(inverse_gamma(0.5)) + 0.5 * z.ln() + nu * ln_x;
    let ln_factor = ln_r - (ln_gamma_ratio(a) + 0.5 * nu.ln());
    let scaled_so_far = if so_far == 0.0 { 0.0 } else { (so_far.ln() - ln_factor).exp() };

    let root = z.sqrt();
    let mut j = if z < 0.25 { complement(erf(root)) * (-ln_r).exp() } else { scaled_erfc(root) / root * SQRT_PI };
    let (v, square) = (0.25 / (nu * nu), ln_x * 0.25 * ln_x);
    let (mut sum, mut t, mut cn, mut n2) = (j, 1.0, 1.0, 0.0);
    let (mut c, mut d) = ([0.0; 30], [0.0; 30]);
    for n in 0..30 {
        let b = 0.5 + n2;
        j = (b * (b + 1.0) * j + (z + b + 1.0) * t) * v;
        n2 += 2.0;
        t *= square;
        cn /= n2 * (n2 + 1.0);
        c[n] = cn;
        let order = (n + 1) as f64;
        let (mut s, mut coefficient) = (0.0, 0.5 - order);
        for i in 0..n {
            s += coefficient * c[i] * d[n - 1 - i];
            coefficient += 0.5;
        }
        d[n] = -0.5 * cn + s / order;
        let term = d[n] * j;
        sum += term;
        if term.abs() <= 15.0 * TOLERANCE * (sum + scaled_so_far) {
            break;
        }
    }
    so_far + ln_factor.exp() * sum
}

/// Parts of 1 / Beta(1/2, b) for 1 < b < 8, by recurrence down to b <= 1.
fn reduced_beta(mut b: f64) -> (f64, f64, f64) {
    let mut ln_gammas = ln_gamma_three_halves();
    let steps = (b - 1.0) as u32;
    if steps >= 1 {
        let mut product = 1.0;
        for _ in 0..steps {
            b -= 1.0;
            product *= b / (0.5 + b);
        }
        ln_gammas += product.ln();
    }
    b -= 1.0;
    (ln_gammas, inverse_gamma(b) + 1.0, inverse_gamma_of_sum(0.5 + b))
}

/// 1 / Gamma(sum + 1), or for sums above 1 the same from the argument below.
fn inverse_gamma_of_sum(sum: f64) -> f64 {
    if sum > 1.0 {
        (inverse_gamma(sum - 1.0) + 1.0) / sum
    } else {
        inverse_gamma(sum) + 1.0
    }
}

/// 1 / Gamma(a + 1) - 1 for -1/2 <= a <= 3/2.
fn inverse_gamma(a: f64) -> f64 {
    const P: [f64; 7] = [
        0.577215664901533,
        -0.409078193005776,
        -0.230975380857675,
        0.0597275330452234,
        0.0076696818164949,
        -0.00514889771323592,
        5.89597428611429e-4,
    ];
    const Q: [f64; 5] = [1.0, 0.427569613095214, 0.158451672430138, 0.0261132021441447, 0.00423244297896961];
    const R: [f64; 9] = [
        -0.422784335098468,
        -0.771330383816272,
        -0.244757765222226,
        0.118378989872749,
        9.30357293360349e-4,
        -0.0118290993445146,
        0.00223047661158249,
        2.66505979058923e-4,
        -1.32674909766242e-4,
    ];
    const S: [f64; 3] = [1.0, 0.273076135303957, 0.0559398236957378];
    let above = a - 0.5;
    let t = if above > 0.0 { above - 0.5 } else { a };
    if t == 0.0 {
        0.0
    } else if t < 0.0 {
        let w = polynomial(&R, t) / polynomial(&S, t);
        if above > 0.0 {
            t * w / a
        } else {
            a * (w + 0.5 + 0.5)
        }
    } else {
        let w = polynomial(&P, t) / polynomial(&Q, t);
        if above > 0.0 {
            t / a * (w - 0.5 - 0.5)
        } else {
            a * w
        }
    }
}

/// ln Gamma(3/2)
fn ln_gamma_three_halves() -> f64 {
    const P: [f64; 7] = [
        0.577215664901533,
        0.844203922187225,
        -0.168860593646662,
        -0.780427615533591,
        -0.402055799310489,
        -0.0673562214325671,
        -0.00271935708322958,
    ];
    const Q: [f64; 7] = [
        1.0,
        2.88743195473681,
        3.12755088914843,
        1.56875193295039,
        0.361951990101499,
        0.0325038868253937,
        6.67465618796164e-4,
    ];
    -0.5 * (polynomial(&P, 0.5) / polynomial(&Q, 0.5))
}

/// ln(Gamma(b) / Gamma(b + 1/2)) for b >= 8.
fn ln_gamma_ratio(b: f64) -> f64 {
    const C: [f64; 6] = [
        0.0833333333333333,
        -0.00277777777760991,
        7.9365066682539e-4,
        -5.9520293135187e-4,
        8.37308034031215e-4,
        -0.00165322962780713,
    ];
    let h = 0.5 / b;
    let (c, x) = (h / (1.0 + h), 1.0 / (1.0 + h));
    let square = x * x;
    // (1 - x^n) / (1 - x) for n = 1, 3, ... 11
    let mut sums = [1.0; 6];
    for i in 1..6 {
        sums[i] = if i == 1 { x + square + 1.0 } else { x + square * sums[i - 1] + 1.0 };
    }
    let inverse = 1.0 / b;
    let t = inverse * inverse;
    let mut w = C[5] * sums[5];
    for i in (1..5).rev() {
        w = w * t + C[i] * sums[i];
    }
    w = (w * t + C[0]) * (c / b);
    let (u, v) = (b * ln_1p_rational(h), 0.5 * (b.ln() - 1.0));
    if u > v {
        w - v - u
    } else {
        w - u - v
    }
}

/// ln(1 + a) by a rational function near 0. R uses it here, and its other version elsewhere.
fn ln_1p_rational(a: f64) -> f64 {
    const P: [f64; 4] = [1.0, -1.29418923021993, 0.405303492862024, -0.0178874546012214];
    const Q: [f64; 4] = [1.0, -1.62752256355323, 0.747811014037616, -0.0845104217945565];
    if a.abs() > 0.375 {
        return (1.0 + a).ln();
    }
    let t = a / (a + 2.0);
    let square = t * t;
    t * 2.0 * (polynomial(&P, square) / polynomial(&Q, square))
}

/// The error function for 0 <= x <= 1/2.
fn erf(x: f64) -> f64 {
    const A: [f64; 5] =
        [0.128379167095513, 0.0479137145607681, 0.0323076579225834, -0.00133733772997339, 7.7105849500132e-5];
    const B: [f64; 4] = [1.0, 0.375795757275549, 0.0538971687740286, 0.00301048631703895];
    let square = x * x;
    x * ((polynomial(&A, square) + 1.0) / polynomial(&B, square))
}

/// exp(x^2) erfc(x) for x >= 1/2.
fn scaled_erfc(x: f64) -> f64 {
    const P: [f64; 8] = [
        300.459261020162,
        451.918953711873,
        339.320816734344,
        152.98928504694,
        43.1622272220567,
        7.21175825088309,
        0.564195517478974,
        -1.36864857382717e-7,
    ];
    const Q: [f64; 8] = [
        300.459260956983,
        790.950925327898,
        931.35409485061,
        638.980264465631,
        277.585444743988,
        77.0001529352295,
        12.7827273196294,
        1.0,
    ];
    const R: [f64; 5] = [0.282094791773523, 4.6580782871847, 21.3688200555087, 26.2370141675169, 2.10144126479064];
    const S: [f64; 5] = [1.0, 18.0124575948747, 99.0191814623914, 187.11481179959, 94.153775055546];
    const C: f64 = 0.564189583547756;
    if x <= 0.5 {
        return complement(erf(x)) * (x * x).exp();
    }
    if x <= 4.0 {
        return polynomial(&P, x) / polynomial(&Q, x);
    }
    let t = 1.0 / (x * x);
    (C - t * polynomial(&R, t) / polynomial(&S, t)) / x
}

/// By Horner's rule; the constant comes first.
fn polynomial(coefficients: &[f64], x: f64) -> f64 {
    coefficients.iter().rev().copied().reduce(|value, c| value * x + c).unwrap_or(0.0)
}
