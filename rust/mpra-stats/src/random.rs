//! R's default random number streams: Mersenne Twister, inversion normals, and the Ahrens-Dieter
//! exponential and gamma generators. DESeq2 draws from them after `set.seed(2)`, so the exact sequence is
//! part of its result.

use crate::special::qnorm;

const N: usize = 624;
const M: usize = 397;

pub struct RRandom {
    state: [u32; N],
    next: usize,
}

impl RRandom {
    /// `set.seed(seed)`.
    pub fn new(seed: u32) -> Self {
        let mut value = seed;
        let mut scramble = || {
            value = value.wrapping_mul(69069).wrapping_add(1);
            value
        };
        // 50 warm-up steps, then one word that R overwrites with the stream position
        for _ in 0..51 {
            scramble();
        }
        let state = std::array::from_fn(|_| scramble());
        RRandom { state, next: N }
    }

    fn refill(&mut self) {
        for k in 0..N {
            let joined = (self.state[k] & 0x8000_0000) | (self.state[(k + 1) % N] & 0x7fff_ffff);
            let twist = if joined & 1 == 1 { 0x9908_b0df } else { 0 };
            self.state[k] = self.state[(k + M) % N] ^ (joined >> 1) ^ twist;
        }
        self.next = 0;
    }

    /// `unif_rand()`: uniform on the open interval (0, 1).
    pub fn uniform(&mut self) -> f64 {
        const HALF_STEP: f64 = 0.5 * 2.328306437080797e-10;
        if self.next == N {
            self.refill();
        }
        let mut y = self.state[self.next];
        self.next += 1;
        y ^= y >> 11;
        y ^= (y << 7) & 0x9d2c_5680;
        y ^= (y << 15) & 0xefc6_0000;
        y ^= y >> 18;
        let value = f64::from(y) * 2.3283064365386963e-10;
        value.clamp(HALF_STEP, 1.0 - HALF_STEP)
    }

    /// `norm_rand()`: standard normal by inversion of a 53-bit uniform.
    pub fn normal(&mut self) -> f64 {
        const BIG: f64 = 134_217_728.0; // 2^27
        let high = (BIG * self.uniform()).trunc();
        let u = high + self.uniform();
        qnorm(u / BIG)
    }

    /// `exp_rand()`: standard exponential (Ahrens and Dieter, 1972).
    pub fn exponential(&mut self) -> f64 {
        // cumulative sums of log(2)^k / k!
        const Q: [f64; 16] = [
            std::f64::consts::LN_2,
            0.9333736875190459,
            0.9888777961838675,
            0.998495925291496,
            0.9998292811061389,
            0.9999833164100727,
            0.9999985691438767,
            0.9999998906925558,
            0.9999999924734159,
            0.9999999995283275,
            0.9999999999728814,
            0.9999999999985598,
            0.999999999999929,
            0.9999999999999968,
            0.9999999999999999,
            1.0000000000000000,
        ];
        let mut whole = 0.0;
        let mut u = self.uniform();
        loop {
            u += u;
            if u > 1.0 {
                break;
            }
            whole += Q[0];
        }
        u -= 1.0;
        if u <= Q[0] {
            return whole + u;
        }
        let mut smallest = self.uniform();
        for bound in &Q[1..] {
            smallest = smallest.min(self.uniform());
            if u <= *bound {
                break;
            }
        }
        whole + smallest * Q[0]
    }

    /// `rchisq(1, df)`, a gamma deviate with shape df / 2 and scale 2.
    pub fn chi_squared(&mut self, df: f64) -> f64 {
        let shape = df / 2.0;
        2.0 * if shape < 1.0 { self.gamma_below_1(shape) } else { self.gamma_root(shape).powi(2) }
    }

    /// Algorithm GS of Ahrens and Dieter (1974), 0 < shape < 1.
    fn gamma_below_1(&mut self, shape: f64) -> f64 {
        const INVERSE_E: f64 = 0.36787944117144233;
        let e = 1.0 + INVERSE_E * shape;
        loop {
            let p = e * self.uniform();
            if p >= 1.0 {
                let x = -((e - p) / shape).ln();
                if self.exponential() >= (1.0 - shape) * x.ln() {
                    return x;
                }
            } else {
                let x = (p.ln() / shape).exp();
                if self.exponential() >= x {
                    return x;
                }
            }
        }
    }

    /// Algorithm GD of Ahrens and Dieter (1982), shape >= 1. Returns the square root of the deviate.
    fn gamma_root(&mut self, shape: f64) -> f64 {
        const SQRT_32: f64 = 5.656854;
        let s2 = shape - 0.5;
        let s = s2.sqrt();
        let d = SQRT_32 - s * 12.0;

        let mut t = self.normal();
        let x = s + 0.5 * t;
        if t >= 0.0 {
            return x;
        }
        let u = self.uniform();
        if d * u <= t * t * t {
            return x;
        }

        let r = 1.0 / shape;
        let q0 =
            ((((((2.424e-4 * r + 2.4511e-4) * r + -7.388e-5) * r + 0.00144121) * r + 0.00801191) * r + 0.02083148) * r
                + 0.04166669)
                * r;
        let (b, si, c) = if shape <= 3.686 {
            (0.463 + s + 0.178 * s2, 1.235, 0.195 / s - 0.079 + 0.16 * s)
        } else if shape <= 13.022 {
            (1.654 + 0.0076 * s2, 1.68 / s + 0.275, 0.062 / s + 0.024)
        } else {
            (1.77, 0.75, 0.1515 / s)
        };
        let quotient = |t: f64| {
            let v = t / (s + s);
            if v.abs() <= 0.25 {
                q0 + 0.5
                    * t
                    * t
                    * ((((((0.1233795 * v + -0.1367177) * v + 0.1423657) * v + -0.1662921) * v + 0.2000062) * v
                        + -0.250003)
                        * v
                        + 0.3333333)
                    * v
            } else {
                q0 - s * t + 0.25 * t * t + (s2 + s2) * (1.0 + v).ln()
            }
        };
        if x > 0.0 && (1.0 - u).ln() <= quotient(t) {
            return x;
        }
        loop {
            let e = self.exponential();
            let u = self.uniform();
            let u = u + u - 1.0;
            t = if u < 0.0 { b - si * e } else { b + si * e };
            if t >= -0.71874483771719 {
                let q = quotient(t);
                if q > 0.0 && c * u.abs() <= q.exp_m1() * (e - 0.5 * t * t).exp() {
                    return s + 0.5 * t;
                }
            }
        }
    }
}
