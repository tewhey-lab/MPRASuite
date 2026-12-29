//! Sums in x87 extended precision.
//!
//! On x86-64, R accumulates `sum()`, `mean()`, `rowSums()`, `rowMeans()` and `var()` in a C `long double`
//! with a 64-bit significand and rounds once at the end. The last bit matters here: the dispersion line
//! search and the L-BFGS-B fallback decide where to stop by comparing such sums.

/// A number with a 64-bit significand, stored as `hi + lo` where `hi` is the value rounded to `f64`.
#[derive(Clone, Copy, Debug, Default, PartialEq)]
pub struct Extended {
    hi: f64,
    lo: f64,
}

/// `a + b` as the rounded sum and its exact error.
#[inline]
fn two_sum(a: f64, b: f64) -> (f64, f64) {
    let sum = a + b;
    let b_part = sum - a;
    (sum, (a - (sum - b_part)) + (b - b_part))
}

/// Round `head + tail + rest` to a 64-bit significand, ties to even. `|tail| <= ulp(head) / 2`, and `rest`
/// is so small that it only decides ties.
#[inline]
fn round(head: f64, tail: f64, rest: f64) -> Extended {
    const EXPONENT_BIAS: i64 = 1023;
    if !head.is_finite() || head == 0.0 {
        return Extended { hi: head, lo: 0.0 };
    }
    let bits = head.to_bits();
    let mut exponent = ((bits >> 52) & 0x7ff) as i64 - EXPONENT_BIAS;
    let below = if tail != 0.0 { tail } else { rest };
    if bits & ((1 << 52) - 1) == 0 && below != 0.0 && (below < 0.0) == (head > 0.0) {
        exponent -= 1; // head is a power of two and the value lies just below it
    }
    if exponent - 63 <= -EXPONENT_BIAS {
        return Extended { hi: head, lo: tail };
    }
    let unit = f64::from_bits(((exponent - 63 + EXPONENT_BIAS) as u64) << 52);
    let scaled = tail / unit;
    let mut units = scaled.round_ties_even();
    if (scaled - units).abs() == 0.5 && rest != 0.0 {
        units = if rest > 0.0 { scaled.ceil() } else { scaled.floor() };
    }
    let (hi, lo) = two_sum(head, units * unit);
    Extended { hi, lo }
}

impl From<f64> for Extended {
    fn from(value: f64) -> Self {
        Extended { hi: value, lo: 0.0 }
    }
}

impl std::ops::Neg for Extended {
    type Output = Extended;
    fn neg(self) -> Extended {
        Extended { hi: -self.hi, lo: -self.lo }
    }
}

impl std::ops::Add for Extended {
    type Output = Extended;
    #[inline]
    fn add(self, other: Extended) -> Extended {
        let (high, high_error) = two_sum(self.hi, other.hi);
        if !high.is_finite() {
            return high.into();
        }
        let (low, low_error) = two_sum(self.lo, other.lo);
        let (middle, middle_error) = two_sum(high_error, low);
        let (head, tail) = two_sum(high, middle);
        round(head, tail, middle_error + low_error)
    }
}

impl std::ops::Mul for Extended {
    type Output = Extended;
    fn mul(self, other: Extended) -> Extended {
        let product = self.hi * other.hi;
        if !product.is_finite() {
            return product.into();
        }
        let error = self.hi.mul_add(other.hi, -product);
        let (cross, cross_error) = two_sum(self.hi * other.lo, self.lo * other.hi);
        let (middle, middle_error) = two_sum(error, cross);
        let (head, tail) = two_sum(product, middle);
        round(head, tail, middle_error + cross_error + self.lo * other.lo)
    }
}

impl std::ops::Div<f64> for Extended {
    type Output = Extended;
    fn div(self, divisor: f64) -> Extended {
        let first = self.hi / divisor;
        if !first.is_finite() {
            return first.into();
        }
        let remainder = (-first).mul_add(divisor, self.hi) + self.lo;
        let second = remainder / divisor;
        let rest = (-second).mul_add(divisor, remainder) / divisor;
        let (head, tail) = two_sum(first, second);
        round(head, tail, rest)
    }
}

impl Extended {
    pub fn to_f64(self) -> f64 {
        self.hi
    }

    pub fn sqrt(self) -> Extended {
        let root = self.hi.sqrt();
        if root == 0.0 || !root.is_finite() {
            return root.into();
        }
        let correction = ((-root).mul_add(root, self.hi) + self.lo) / (2.0 * root);
        let (head, tail) = two_sum(root, correction);
        round(head, tail, -correction * correction / (2.0 * root))
    }

    fn accumulate(values: impl IntoIterator<Item = f64>) -> Extended {
        values.into_iter().fold(Extended::default(), |sum, value| sum + value.into())
    }
}

/// R's `sum()` and one row of `rowSums()`.
pub fn sum(values: impl IntoIterator<Item = f64>) -> f64 {
    Extended::accumulate(values).to_f64()
}

/// One row of R's `rowMeans()`: a single pass, unlike `mean()`.
pub fn row_mean(values: impl ExactSizeIterator<Item = f64>) -> f64 {
    let n = values.len() as f64;
    (Extended::accumulate(values) / n).to_f64()
}

/// R's `mean()`: a second pass adds the mean residual.
pub fn mean(values: &[f64]) -> f64 {
    let n = values.len() as f64;
    let first = Extended::accumulate(values.iter().copied()) / n;
    let residual = values.iter().fold(Extended::default(), |sum, &x| sum + (Extended::from(x) + -first));
    (first + residual / n).to_f64()
}

/// R's `var()` of a vector with at least two values.
pub fn variance(values: &[f64]) -> f64 {
    let centre = Extended::from(mean(values));
    let squares = values.iter().fold(Extended::default(), |sum, &x| {
        let deviation = Extended::from(x) + -centre;
        sum + deviation * deviation
    });
    (squares / (values.len() - 1) as f64).to_f64()
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn keeps_bits_that_f64_loses() {
        // 1 + 2^-60 is representable with 64 bits, 1 + 2^-70 is not
        assert_eq!(sum([1.0, 2f64.powi(-60), -1.0]), 2f64.powi(-60));
        assert_eq!(sum([1.0, 2f64.powi(-70), -1.0]), 0.0);
        assert_eq!(1.0 + 2f64.powi(-60) - 1.0, 0.0);
    }

    #[test]
    fn rounds_ties_to_even_at_64_bits() {
        let unit = 2f64.powi(-63); // spacing of 64-bit numbers in [1, 2)
        assert_eq!(sum([1.0, 0.5 * unit, -1.0]), 0.0);
        assert_eq!(sum([1.0 + 0.0, unit, 0.5 * unit, -1.0]), 2.0 * unit);
        // just below a power of two the spacing halves
        assert_eq!(sum([1.0, -0.5 * unit, -1.0]), -0.5 * unit);
    }

    #[test]
    fn mean_of_equal_values_is_exact() {
        assert_eq!(mean(&[0.1; 7]), 0.1);
        assert_eq!(variance(&[0.1; 7]), 0.0);
    }

    #[test]
    fn infinities_propagate() {
        assert_eq!(row_mean([f64::NEG_INFINITY, 1.0, 2.0].into_iter()), f64::NEG_INFINITY);
    }
}
