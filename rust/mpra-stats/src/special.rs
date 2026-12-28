//! Special functions evaluated with the same series, coefficients and operation order as R's nmath, so that
//! results agree with R to the last bit wherever the platform's `log`, `exp` and `pow` do.
#![allow(clippy::excessive_precision)] // constants are quoted with the digits of their sources

const LN_SQRT_2PI: f64 = 0.918_938_533_204_672_741_780_329_736_406;
const LN_2PI: f64 = 1.837_877_066_409_345_483_560_659_472_811;
const FRAC_1_SQRT_2PI: f64 = 0.398_942_280_401_432_677_939_946_059_934;

/// R's `x ^ y`, the C library's `pow`. The arguments are hidden from the compiler, which would replace cases
/// such as 2^y or x^-1 by functions that round differently.
pub fn power(x: f64, y: f64) -> f64 {
    std::hint::black_box(x).powf(std::hint::black_box(y))
}

/// log(1 + x) by the method of fdlibm: 1 + x = 2^k (1 + f), and a polynomial for log(1 + f).
///
/// The C library's function is not used because newer versions of glibc round it differently, once in 4000
/// calls, which is enough to change the coefficients of genes whose regression fails.
pub fn ln_1p(x: f64) -> f64 {
    const LN2_HIGH: f64 = 6.931_471_803_691_238_164_90e-1;
    const LN2_LOW: f64 = 1.908_214_929_270_587_700_02e-10;
    const P: [f64; 7] = [
        6.666_666_666_666_735_130e-1,
        3.999_999_999_940_941_908e-1,
        2.857_142_874_366_239_149e-1,
        2.222_219_843_214_978_396e-1,
        1.818_357_216_161_805_012e-1,
        1.531_383_769_920_937_332e-1,
        1.479_819_860_511_658_591e-1,
    ];
    if x <= -1.0 || x.is_nan() {
        return x.ln_1p();
    }
    if x.abs() < 2f64.powi(-29) {
        return if x.abs() < 2f64.powi(-54) { x } else { x - x * x * 0.5 };
    }
    // the exponent k, f, and what the sum 1 + x lost to rounding, relative to it
    let (mut k, mut f, mut lost) = (0.0, x, 0.0);
    if !(-0.292_893_409_729_003_9..0.414_213_657_379_150_4).contains(&x) {
        let sum = 1.0 + x;
        let exponent = (sum.to_bits() >> 52) as i32 - 1023;
        lost = (if exponent > 0 { 1.0 - (sum - x) } else { x - (sum - 1.0) }) / sum;
        let mantissa = sum / 2f64.powi(exponent);
        (k, f) = if mantissa < 1.414_213_180_541_992_2 {
            (f64::from(exponent), mantissa - 1.0)
        } else {
            (f64::from(exponent + 1), mantissa / 2.0 - 1.0)
        };
    }
    let half_square = 0.5 * f * f;
    let correction = k * LN2_LOW + lost;
    if k != 0.0 && (-3.0 * 2f64.powi(-21)..2f64.powi(-20)).contains(&f) {
        if f == 0.0 {
            return k * LN2_HIGH + correction;
        }
        let rest = half_square * (1.0 - 0.666_666_666_666_666_66 * f);
        return k * LN2_HIGH - ((rest - correction) - f);
    }
    let s = f / (2.0 + f);
    let z = s * s;
    let z2 = z * z;
    let z4 = z2 * z2;
    let series = z * P[0] + z2 * (P[1] + z * P[2]) + z4 * (P[3] + z * P[4]) + z4 * z2 * (P[5] + z * P[6]);
    if k == 0.0 {
        f - (half_square - s * (half_square + series))
    } else {
        k * LN2_HIGH - ((half_square - (s * (half_square + series) + correction)) - f)
    }
}

/// Clenshaw evaluation of a Chebyshev series on [-1, 1].
#[inline]
fn chebyshev(x: f64, coefficients: &[f64]) -> f64 {
    let twice_x = x * 2.0;
    let (mut b0, mut b1, mut b2) = (0.0, 0.0, 0.0);
    for &coefficient in coefficients.iter().rev() {
        b2 = b1;
        b1 = b0;
        b0 = twice_x * b1 - b2 + coefficient;
    }
    (b0 - b2) * 0.5
}

/// Gamma function for 0 < x <= 10 (Fullerton's series for gamma(1 + y), 0 <= y < 1, SLATEC).
fn gamma_up_to_10(x: f64) -> f64 {
    const SERIES: [f64; 22] = [
        0.857_119_559_098_933_142_192_006_239_994_2e-2,
        0.441_538_132_484_100_675_719_131_577_165_2e-2,
        0.568_504_368_159_936_337_863_266_458_878_9e-1,
        -0.421_983_539_641_856_050_101_250_018_662_4e-2,
        0.132_680_818_121_246_022_058_400_679_635_2e-2,
        -0.189_302_452_979_888_043_252_394_702_388_6e-3,
        0.360_692_532_744_124_525_657_808_221_722_5e-4,
        -0.605_676_190_446_086_421_848_554_829_036_5e-5,
        0.105_582_954_630_228_334_473_182_350_909_3e-5,
        -0.181_196_736_554_238_404_829_185_589_116_6e-6,
        0.311_772_496_471_532_227_779_025_459_316_9e-7,
        -0.535_421_963_901_968_714_087_408_102_434_7e-8,
        0.919_327_551_985_958_894_688_778_682_594e-9,
        -0.157_794_128_028_833_976_176_742_327_395_3e-9,
        0.270_798_062_293_495_454_326_654_043_308_9e-10,
        -0.464_681_865_382_573_014_408_166_105_893_3e-11,
        0.797_335_019_200_741_965_646_076_717_535_9e-12,
        -0.136_807_820_983_091_602_579_949_917_230_9e-12,
        0.234_731_948_656_380_065_723_347_177_168_8e-13,
        -0.402_743_261_494_906_693_276_657_053_469_9e-14,
        0.691_005_174_737_210_091_213_833_697_525_7e-15,
        -0.118_558_450_022_199_290_705_238_712_619_2e-15,
    ];
    let whole = x as i32;
    let fraction = x - f64::from(whole);
    let mut value = chebyshev(fraction * 2.0 - 1.0, &SERIES) + 0.9375;
    if whole == 0 {
        value /= x;
    }
    for i in 1..whole {
        value *= fraction + f64::from(i);
    }
    value
}

/// log(gamma(x)) - ((x - 0.5) * log(x) - x + log(sqrt(2 pi))) for x >= 10.
fn lgamma_correction(x: f64) -> f64 {
    const SERIES: [f64; 5] = [
        0.166_638_948_045_186_324_720_572_965_082_2,
        -0.138_494_817_606_756_384_073_298_605_913_5e-4,
        0.981_082_564_692_472_942_615_717_154_748_7e-8,
        -0.180_912_947_557_249_419_426_330_626_671_9e-10,
        0.622_109_804_189_260_522_712_601_554_341_6e-13,
    ];
    if x < 94_906_265.624_251_56 {
        let ratio = 10.0 / x;
        chebyshev(ratio * ratio * 2.0 - 1.0, &SERIES) / x
    } else {
        1.0 / (x * 12.0)
    }
}

/// log(gamma(x)) for x > 0.
pub fn lgamma(x: f64) -> f64 {
    if x < 1e-306 {
        -x.ln()
    } else if x <= 10.0 {
        gamma_up_to_10(x).ln()
    } else if x > 1e17 {
        x * (x.ln() - 1.0)
    } else if x > 4_934_720.0 {
        LN_SQRT_2PI + (x - 0.5) * x.ln() - x
    } else {
        LN_SQRT_2PI + (x - 0.5) * x.ln() - x + lgamma_correction(x)
    }
}

/// Bernoulli numbers B2, B4, ...
const BERNOULLI: [f64; 20] = [
    1.666_666_666_666_666_67e-01,
    -3.333_333_333_333_333_33e-02,
    2.380_952_380_952_380_95e-02,
    -3.333_333_333_333_333_33e-02,
    7.575_757_575_757_575_76e-02,
    -2.531_135_531_135_531_14e-01,
    1.166_666_666_666_666_67e+00,
    -7.092_156_862_745_098_04e+00,
    5.497_117_794_486_215_54e+01,
    -5.291_242_424_242_424_24e+02,
    6.192_123_188_405_797_10e+03,
    -8.658_025_311_355_311_36e+04,
    1.425_517_166_666_666_67e+06,
    -2.729_823_106_781_609_20e+07,
    6.015_808_739_006_423_68e+08,
    -1.511_631_576_709_215_69e+10,
    4.296_146_430_611_666_67e+11,
    -1.371_165_520_508_833_28e+13,
    4.883_323_189_735_931_67e+14,
    -1.929_657_934_194_006_81e+16,
];
const HALF_EPSILON: f64 = f64::EPSILON * 0.5;

/// Asymptotic series shared by digamma (`order` 0) and trigamma (`order` 1); Amos, TOMS algorithm 610.
fn polygamma_series(x: f64, order: f64) -> f64 {
    let inverse_square = 1.0 / (x * x);
    let smallest = HALF_EPSILON * (0.5 / x);
    let mut term = (order + 1.0) * (0.5 * inverse_square);
    let mut sum = term * BERNOULLI[0];
    if sum.abs() < smallest {
        return sum;
    }
    let mut k = 2.0;
    for bernoulli in &BERNOULLI[1..] {
        term = term * ((k + order + 1.0) / (k + 1.0)) * ((k + order) / (k + 2.0)) * inverse_square;
        let next = term * bernoulli;
        if next.abs() < smallest {
            break;
        }
        sum += next;
        k += 2.0;
    }
    sum
}

/// Digamma function for x > 0.
pub fn digamma(x: f64) -> f64 {
    const SERIES_FROM: f64 = 9.0;
    let ln_x = x.ln();
    if x * ln_x > 1.0 / (2.0 * f64::EPSILON) {
        return ln_x;
    }
    if x < HALF_EPSILON {
        return -1.0 / x;
    }
    let steps = if x < SERIES_FROM { SERIES_FROM - x.trunc() } else { 0.0 };
    let shifted = x + steps;
    let ln_shifted = if steps > 0.0 { shifted.ln() } else { ln_x };
    let mut sum = polygamma_series(shifted, 0.0) + 0.5 / shifted;
    let steps = steps as i32;
    for i in 1..=steps {
        sum += 1.0 / (x + f64::from(steps - i));
    }
    -(sum - ln_shifted)
}

/// Trigamma function for x > 0.
pub fn trigamma(x: f64) -> f64 {
    const SERIES_FROM: f64 = 10.0;
    if x > 1.0 / (2.0 * f64::EPSILON) {
        return (-x.ln()).exp();
    }
    if x < HALF_EPSILON {
        return 1.0 / (x * x);
    }
    let steps = if x < SERIES_FROM { SERIES_FROM - x.trunc() } else { 0.0 };
    let shifted = x + steps;
    let mut sum = (polygamma_series(shifted, 1.0) + (0.5 / shifted + 1.0)) * (-shifted.ln()).exp();
    for i in (0..steps as i32).rev() {
        sum += power(x + f64::from(i), -2.0);
    }
    sum
}

/// log(n!) - log(sqrt(2 pi n) (n / e)^n), the error of Stirling's formula (Loader, 2000).
fn stirling_error(n: f64) -> f64 {
    const HALVES: [f64; 31] = [
        0.0,
        0.153_426_409_720_027_345_291_384_8,
        0.081_061_466_795_327_258_219_670_2,
        0.054_814_121_051_917_653_896_139_0,
        0.041_340_695_955_409_294_093_822_1,
        0.033_162_873_519_936_287_485_110_48,
        0.027_677_925_684_998_339_148_789_29,
        0.023_746_163_656_297_495_971_329_20,
        0.020_790_672_103_765_093_111_522_77,
        0.018_488_450_532_673_185_230_779_34,
        0.016_644_691_189_821_192_163_194_87,
        0.015_134_973_221_917_378_873_512_55,
        0.013_876_128_823_070_747_998_745_73,
        0.012_810_465_242_920_226_924_249_86,
        0.011_896_709_945_891_770_095_055_72,
        0.011_104_559_758_206_917_326_629_91,
        0.010_411_265_261_972_096_497_478_567,
        0.009_799_416_126_158_803_298_389_475,
        0.009_255_462_182_712_732_917_728_637,
        0.008_768_700_134_139_385_462_952_823,
        0.008_330_563_433_362_871_256_469_318,
        0.007_934_114_564_314_020_547_248_100,
        0.007_573_675_487_951_840_794_972_024,
        0.007_244_554_301_320_383_179_543_912,
        0.006_942_840_107_209_529_865_664_152,
        0.006_665_247_032_707_682_442_354_394,
        0.006_408_994_188_004_207_068_439_631,
        0.006_171_712_263_039_457_647_532_867,
        0.005_951_370_112_758_847_735_624_416,
        0.005_746_216_513_010_115_682_023_589,
        0.005_554_733_551_962_801_371_038_690,
    ];
    const S0: f64 = 0.083_333_333_333_333_333_333; // 1/12
    const S1: f64 = 0.002_777_777_777_777_777_777_78; // 1/360
    const S2: f64 = 0.000_793_650_793_650_793_650_793_65; // 1/1260
    const S3: f64 = 0.000_595_238_095_238_095_238_095_238; // 1/1680
    const S4: f64 = 0.000_841_750_841_750_841_750_841_750_8; // 1/1188
    if n <= 15.0 {
        let twice = n + n;
        if twice == twice.trunc() {
            return HALVES[twice as usize];
        }
        return lgamma(n + 1.0) - (n + 0.5) * n.ln() + n - LN_SQRT_2PI;
    }
    let square = n * n;
    if n > 500.0 {
        (S0 - S1 / square) / n
    } else if n > 80.0 {
        (S0 - (S1 - S2 / square) / square) / n
    } else if n > 35.0 {
        (S0 - (S1 - (S2 - S3 / square) / square) / square) / n
    } else {
        (S0 - (S1 - (S2 - (S3 - S4 / square) / square) / square) / square) / n
    }
}

/// x log(x / mean) + mean - x without cancellation near x = mean (Loader, 2000).
fn deviance_part(x: f64, mean: f64) -> f64 {
    if (x - mean).abs() < 0.1 * (x + mean) {
        let mut v = (x - mean) / (x + mean);
        let mut sum = (x - mean) * v;
        if sum.abs() < f64::MIN_POSITIVE {
            return sum;
        }
        let mut term = 2.0 * x * v;
        v *= v;
        for j in 1..1000 {
            term *= v;
            let previous = sum;
            sum += term / f64::from((j << 1) + 1);
            if sum == previous {
                return sum;
            }
        }
    }
    x * (x / mean).ln() + mean - x
}

/// log of the binomial density for 0 < x < n, with p + q = 1.
fn ln_binomial(x: f64, n: f64, p: f64, q: f64) -> f64 {
    let core = stirling_error(n)
        - stirling_error(x)
        - stirling_error(n - x)
        - deviance_part(x, n * p)
        - deviance_part(n - x, n * q);
    core - 0.5 * (LN_2PI + x.ln() + ln_1p(-x / n))
}

/// log P(X = x) for a negative binomial with mean `mu` > 0 and finite `size` = 1 / dispersion > 0.
pub fn ln_dnbinom_mu(x: f64, size: f64, mu: f64) -> f64 {
    if x == 0.0 {
        let ratio = if size < mu { (size / (size + mu)).ln() } else { ln_1p(-mu / (size + mu)) };
        return size * ratio;
    }
    if x < 1e-10 * size {
        let ln_ratio = if size < mu { (size / (1.0 + size / mu)).ln() } else { (mu / (1.0 + mu / size)).ln() };
        return x * ln_ratio - mu - lgamma(x + 1.0) + ln_1p(x * (x - 1.0) / (2.0 * size));
    }
    let ln_p = if x < size { ln_1p(-x / (size + x)) } else { (size / (size + x)).ln() };
    ln_p + ln_binomial(size, x + size, size / (size + mu), mu / (size + mu))
}

/// log density of N(0, sd^2).
pub fn ln_dnorm(x: f64, sd: f64) -> f64 {
    let z = (x / sd).abs();
    -(LN_SQRT_2PI + 0.5 * z * z + sd.ln())
}

/// Density of N(0, sd^2).
pub fn dnorm(x: f64, sd: f64) -> f64 {
    let z = (x / sd).abs();
    if z < 5.0 {
        return FRAC_1_SQRT_2PI * (-0.5 * z * z).exp() / sd;
    }
    // split z so that the square of the leading part is exact
    let lead = (z * 65536.0).round() / 65536.0;
    let rest = z - lead;
    FRAC_1_SQRT_2PI / sd * ((-0.5 * lead * lead).exp() * ((-0.5 * rest - lead) * rest).exp())
}

/// Standard normal upper tail P(Z > z) (Cody, 1969).
pub fn pnorm_upper(z: f64) -> f64 {
    const A: [f64; 5] = [
        2.235_252_035_460_683_928_7,
        161.028_231_068_555_878_81,
        1_067.689_485_460_370_958_2,
        18_154.981_253_343_561_249,
        0.065_682_337_918_207_449_113,
    ];
    const B: [f64; 4] =
        [47.202_581_904_688_241_87, 976.098_551_737_776_693_22, 10_260.932_208_618_978_205, 45_507.789_335_026_729_956];
    const C: [f64; 9] = [
        0.398_941_512_088_134_667_64,
        8.883_149_794_388_375_941_2,
        93.506_656_132_177_855_979,
        597.270_276_394_800_262_26,
        2_494.537_585_290_372_671_1,
        6_848.190_450_536_282_332_6,
        11_602.651_437_647_350_124,
        9_842.714_838_383_978_021_8,
        1.076_557_677_372_019_231_7e-8,
    ];
    const D: [f64; 8] = [
        22.266_688_044_328_115_691,
        235.387_901_782_624_998_61,
        1_519.377_599_407_554_805,
        6_485.558_298_266_760_755,
        18_615.571_640_885_098_091,
        34_900.952_721_145_977_266,
        38_912.003_286_093_271_411,
        19_685.429_676_859_990_727,
    ];
    const P: [f64; 6] = [
        0.215_898_534_057_956_99,
        0.127_401_161_160_247_363_9,
        0.022_235_277_870_649_807,
        0.001_421_619_193_227_893_466,
        2.911_287_495_116_879_2e-5,
        0.023_073_441_764_940_173_03,
    ];
    const Q: [f64; 5] = [
        1.284_260_096_144_911_21,
        0.468_238_212_480_865_118,
        0.065_988_137_868_928_551_5,
        0.003_782_396_332_027_582_44,
        7.297_515_550_839_662_05e-5,
    ];
    if z.is_nan() {
        return z;
    }
    let y = z.abs();
    if y <= 0.674_489_75 {
        let (mut numerator, mut denominator) = (0.0, 0.0);
        if y > HALF_EPSILON {
            let square = z * z;
            numerator = A[4] * square;
            denominator = square;
            for i in 0..3 {
                numerator = (numerator + A[i]) * square;
                denominator = (denominator + B[i]) * square;
            }
        }
        return 0.5 - z * (numerator + A[3]) / (denominator + B[3]);
    }
    let scaled = if y <= 32f64.sqrt() {
        let mut numerator = C[8] * y;
        let mut denominator = y;
        for i in 0..7 {
            numerator = (numerator + C[i]) * y;
            denominator = (denominator + D[i]) * y;
        }
        (numerator + C[7]) / (denominator + D[7])
    } else if y < 37.5193 {
        let inverse_square = 1.0 / (z * z);
        let mut numerator = P[5] * inverse_square;
        let mut denominator = inverse_square;
        for i in 0..4 {
            numerator = (numerator + P[i]) * inverse_square;
            denominator = (denominator + Q[i]) * inverse_square;
        }
        let tail = inverse_square * (numerator + P[4]) / (denominator + Q[4]);
        (FRAC_1_SQRT_2PI - tail) / y
    } else {
        0.0
    };
    // exp(-y^2 / 2) with the leading part of y squared exactly
    let lead = (y * 16.0).trunc() / 16.0;
    let rest = (y - lead) * (y + lead);
    let tail = (-lead * (lead * 0.5)).exp() * (-(rest * 0.5)).exp() * scaled;
    if z > 0.0 {
        tail
    } else {
        1.0 - tail
    }
}

/// Polynomial with `coefficients` from the highest power down (Horner's scheme).
fn polynomial(x: f64, coefficients: &[f64]) -> f64 {
    coefficients.iter().fold(0.0, |sum, c| sum * x + c)
}

/// Standard normal quantile for 0 < p < 1 (Wichura, 1988, algorithm AS 241).
pub fn qnorm(p: f64) -> f64 {
    // numerator and denominator for the centre, the shoulders and the far tails
    const CENTRE: [[f64; 8]; 2] = [
        [
            2509.0809287301226727,
            33430.575583588128105,
            67265.770927008700853,
            45921.953931549871457,
            13731.693765509461125,
            1971.5909503065514427,
            133.14166789178437745,
            3.387132872796366608,
        ],
        [
            5226.495278852854561,
            28729.085735721942674,
            39307.89580009271061,
            21213.794301586595867,
            5394.1960214247511077,
            687.1870074920579083,
            42.313330701600911252,
            1.0,
        ],
    ];
    const SHOULDER: [[f64; 8]; 2] = [
        [
            7.7454501427834140764e-4,
            0.0227238449892691845833,
            0.24178072517745061177,
            1.27045825245236838258,
            3.64784832476320460504,
            5.7694972214606914055,
            4.6303378461565452959,
            1.42343711074968357734,
        ],
        [
            1.05075007164441684324e-9,
            5.475938084995344946e-4,
            0.0151986665636164571966,
            0.14810397642748007459,
            0.68976733498510000455,
            1.6763848301838038494,
            2.05319162663775882187,
            1.0,
        ],
    ];
    const TAIL: [[f64; 8]; 2] = [
        [
            2.01033439929228813265e-7,
            2.71155556874348757815e-5,
            0.0012426609473880784386,
            0.026532189526576123093,
            0.29656057182850489123,
            1.7848265399172913358,
            5.4637849111641143699,
            6.6579046435011037772,
        ],
        [
            2.04426310338993978564e-15,
            1.4215117583164458887e-7,
            1.8463183175100546818e-5,
            7.868691311456132591e-4,
            0.0148753612908506148525,
            0.13692988092273580531,
            0.59983220655588793769,
            1.0,
        ],
    ];
    let ratio =
        |[numerator, denominator]: &[[f64; 8]; 2], x: f64| polynomial(x, numerator) / polynomial(x, denominator);
    let q = p - 0.5;
    if q.abs() <= 0.425 {
        let r = 0.180625 - q * q;
        return q * polynomial(r, &CENTRE[0]) / polynomial(r, &CENTRE[1]);
    }
    let tail = if q > 0.0 { 0.5 - p + 0.5 } else { p };
    let r = (-tail.ln()).sqrt();
    let value = if r <= 5.0 { ratio(&SHOULDER, r - 1.6) } else { ratio(&TAIL, r - 5.0) };
    if q < 0.0 {
        -value
    } else {
        value
    }
}
