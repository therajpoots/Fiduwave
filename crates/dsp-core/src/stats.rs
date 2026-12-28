//! Statistics (X16, H3, M8): descriptive measures, special functions and distributions,
//! parametric and rank tests, effect sizes, multiple-comparison corrections, agreement
//! (Bland–Altman, Lin's CCC, ICC, Cohen's kappa) and simple regression.
//!
//! Everything is written against the textbook definitions used by SciPy (`scipy.stats`) so that
//! the same inputs give the same numbers; see `reference-tests/`.

use crate::ByValue;
use crate::{DspError, DspResult};
use serde::{Deserialize, Serialize};
use std::f64::consts::PI;

// ---------------------------------------------------------------------------------------------
// Descriptive statistics
// ---------------------------------------------------------------------------------------------

pub fn mean(x: &[f64]) -> f64 {
    if x.is_empty() { f64::NAN } else { x.iter().sum::<f64>() / x.len() as f64 }
}

/// Variance with `ddof` delta degrees of freedom (NumPy `var(x, ddof)`).
pub fn variance(x: &[f64], ddof: usize) -> f64 {
    if x.len() <= ddof {
        return f64::NAN;
    }
    let m = mean(x);
    x.iter().map(|v| (v - m) * (v - m)).sum::<f64>() / (x.len() - ddof) as f64
}

pub fn std(x: &[f64], ddof: usize) -> f64 {
    variance(x, ddof).sqrt()
}

pub fn rms(x: &[f64]) -> f64 {
    if x.is_empty() { f64::NAN } else { (x.iter().map(|v| v * v).sum::<f64>() / x.len() as f64).sqrt() }
}

pub fn min(x: &[f64]) -> f64 {
    x.iter().copied().fold(f64::INFINITY, f64::min)
}

pub fn max(x: &[f64]) -> f64 {
    x.iter().copied().fold(f64::NEG_INFINITY, f64::max)
}

fn sorted(x: &[f64]) -> Vec<f64> {
    let mut v: Vec<f64> = x.iter().copied().filter(|a| a.is_finite()).collect();
    v.sort_by(|a, b| a.total_cmp(b));
    v
}

/// Percentile `p` in 0..=100 with linear interpolation (NumPy default). Non-finite values are
/// ignored. Uses selection instead of a full sort, so one percentile costs O(n).
pub fn percentile(x: &[f64], p: f64) -> f64 {
    let mut v: Vec<f64> = x.iter().copied().filter(|a| a.is_finite()).collect();
    percentile_in_place(&mut v, p)
}

/// `percentile` on a buffer of finite values that may be reordered (no allocation).
pub fn percentile_in_place(v: &mut [f64], p: f64) -> f64 {
    if v.is_empty() {
        return f64::NAN;
    }
    let pos = (p / 100.0).clamp(0.0, 1.0) * (v.len() - 1) as f64;
    let lo = pos.floor() as usize;
    let hi = pos.ceil() as usize;
    let (_, lo_value, above) = v.select_nth_unstable_by(lo, |a, b| a.by_value(b));
    let lo_value = *lo_value;
    if hi == lo || above.is_empty() {
        return lo_value;
    }
    // the next order statistic is the smallest element of the upper partition
    let hi_value = above.iter().copied().fold(f64::INFINITY, f64::min);
    lo_value + (hi_value - lo_value) * (pos - lo as f64)
}

pub fn median(x: &[f64]) -> f64 {
    percentile(x, 50.0)
}

/// Median absolute deviation (unscaled).
pub fn mad(x: &[f64]) -> f64 {
    let m = median(x);
    let dev: Vec<f64> = x.iter().map(|v| (v - m).abs()).collect();
    median(&dev)
}

pub fn iqr(x: &[f64]) -> f64 {
    percentile(x, 75.0) - percentile(x, 25.0)
}

/// Fisher–Pearson skewness (SciPy `skew(bias=True)`).
pub fn skewness(x: &[f64]) -> f64 {
    let n = x.len() as f64;
    if n < 3.0 {
        return f64::NAN;
    }
    let m = mean(x);
    let m2 = x.iter().map(|v| (v - m).powi(2)).sum::<f64>() / n;
    let m3 = x.iter().map(|v| (v - m).powi(3)).sum::<f64>() / n;
    if m2 <= 0.0 { 0.0 } else { m3 / m2.powf(1.5) }
}

/// Excess kurtosis (SciPy `kurtosis(fisher=True, bias=True)`).
pub fn kurtosis(x: &[f64]) -> f64 {
    let n = x.len() as f64;
    if n < 4.0 {
        return f64::NAN;
    }
    let m = mean(x);
    let m2 = x.iter().map(|v| (v - m).powi(2)).sum::<f64>() / n;
    let m4 = x.iter().map(|v| (v - m).powi(4)).sum::<f64>() / n;
    if m2 <= 0.0 { 0.0 } else { m4 / (m2 * m2) - 3.0 }
}

/// Number of sign changes of the mean-removed signal.
pub fn zero_crossings(x: &[f64]) -> usize {
    let m = mean(x);
    x.windows(2).filter(|w| (w[0] - m) * (w[1] - m) < 0.0).count()
}

pub fn zscore(x: &[f64]) -> Vec<f64> {
    let m = mean(x);
    let s = std(x, 0);
    x.iter().map(|v| if s > 0.0 { (v - m) / s } else { 0.0 }).collect()
}

/// Robust z-score `(x - median) / (1.4826 MAD)`.
pub fn robust_zscore(x: &[f64]) -> Vec<f64> {
    let m = median(x);
    let s = 1.4826 * mad(x);
    x.iter().map(|v| if s > 0.0 { (v - m) / s } else { 0.0 }).collect()
}

/// Indices of outliers beyond `k` × IQR from the quartiles (Tukey fences, k = 1.5 by default).
pub fn outliers_iqr(x: &[f64], k: f64) -> Vec<usize> {
    let q1 = percentile(x, 25.0);
    let q3 = percentile(x, 75.0);
    let r = q3 - q1;
    x.iter().enumerate().filter(|(_, v)| **v < q1 - k * r || **v > q3 + k * r).map(|(i, _)| i).collect()
}

#[derive(Debug, Clone, PartialEq, Serialize, Deserialize, Default)]
pub struct Describe {
    pub n: usize,
    pub mean: f64,
    pub std: f64,
    pub min: f64,
    pub q1: f64,
    pub median: f64,
    pub q3: f64,
    pub max: f64,
    pub skewness: f64,
    pub kurtosis: f64,
    pub rms: f64,
    pub mad: f64,
}

pub fn describe(x: &[f64]) -> Describe {
    Describe {
        n: x.len(),
        mean: mean(x),
        std: std(x, 1),
        min: min(x),
        q1: percentile(x, 25.0),
        median: median(x),
        q3: percentile(x, 75.0),
        max: max(x),
        skewness: skewness(x),
        kurtosis: kurtosis(x),
        rms: rms(x),
        mad: mad(x),
    }
}

/// Histogram with `bins` equal-width bins over `[lo, hi]` (NumPy `histogram`): returns bin edges
/// (`bins + 1`) and counts.
pub fn histogram(x: &[f64], bins: usize, range: Option<(f64, f64)>) -> (Vec<f64>, Vec<usize>) {
    let bins = bins.max(1);
    let (lo, hi) = range.unwrap_or_else(|| (min(x), max(x)));
    let (lo, hi) = if hi > lo { (lo, hi) } else { (lo - 0.5, hi + 0.5) };
    let width = (hi - lo) / bins as f64;
    let edges: Vec<f64> = (0..=bins).map(|i| lo + i as f64 * width).collect();
    let mut counts = vec![0usize; bins];
    for &v in x {
        if v.is_finite() && v >= lo && v <= hi {
            let mut b = ((v - lo) / width).floor() as usize;
            if b >= bins {
                b = bins - 1;
            }
            counts[b] += 1;
        }
    }
    (edges, counts)
}

// ---------------------------------------------------------------------------------------------
// Special functions and distributions
// ---------------------------------------------------------------------------------------------

/// ln Γ(x) by the Lanczos approximation (g = 7, n = 9), accurate to about 1e-15.
pub fn ln_gamma(x: f64) -> f64 {
    const COEF: [f64; 9] = [
        0.999_999_999_999_809_9,
        676.520_368_121_885_1,
        -1_259.139_216_722_402_8,
        771.323_428_777_653_1,
        -176.615_029_162_140_6,
        12.507_343_278_686_905,
        -0.138_571_095_265_720_12,
        9.984_369_578_019_572e-6,
        1.505_632_735_149_311_6e-7,
    ];
    if x < 0.5 {
        // reflection
        return (PI / (PI * x).sin()).ln() - ln_gamma(1.0 - x);
    }
    let x = x - 1.0;
    let mut a = COEF[0];
    let t = x + 7.5;
    for (i, c) in COEF.iter().enumerate().skip(1) {
        a += c / (x + i as f64);
    }
    0.5 * (2.0 * PI).ln() + (x + 0.5) * t.ln() - t + a.ln()
}

/// Error function (Abramowitz & Stegun 7.1.26 refined by a series/continued fraction; |err| < 1e-14).
pub fn erf(x: f64) -> f64 {
    if x.is_nan() {
        return f64::NAN;
    }
    let ax = x.abs();
    let r = if ax < 2.5 {
        // Maclaurin series
        let mut sum = ax;
        let mut term = ax;
        let x2 = ax * ax;
        let mut k = 0.0;
        loop {
            k += 1.0;
            term *= -x2 / k;
            let add = term / (2.0 * k + 1.0);
            sum += add;
            if add.abs() < 1e-17 * sum.abs() || k > 200.0 {
                break;
            }
        }
        2.0 / PI.sqrt() * sum
    } else {
        // continued fraction for erfc
        1.0 - erfc_cf(ax)
    };
    if x < 0.0 { -r } else { r }
}

fn erfc_cf(x: f64) -> f64 {
    // Lentz continued fraction: erfc(x) = exp(-x²)/√π · 1/(x + 1/2/(x + 1/(x + 3/2/(x + ...))))
    let mut f = x;
    let mut c = x;
    let mut d = 0.0;
    let tiny = 1e-300;
    for k in 1..300 {
        let a = k as f64 / 2.0;
        d = x + a * d;
        if d.abs() < tiny {
            d = tiny;
        }
        c = x + a / c;
        if c.abs() < tiny {
            c = tiny;
        }
        d = 1.0 / d;
        let delta = c * d;
        f *= delta;
        if (delta - 1.0).abs() < 1e-16 {
            break;
        }
    }
    (-x * x).exp() / PI.sqrt() / f
}

pub fn erfc(x: f64) -> f64 {
    if x > 2.5 { erfc_cf(x) } else { 1.0 - erf(x) }
}

/// Standard normal CDF.
pub fn normal_cdf(z: f64) -> f64 {
    0.5 * erfc(-z / 2f64.sqrt())
}

/// Standard normal quantile (Acklam's algorithm with one Newton refinement).
pub fn normal_ppf(p: f64) -> f64 {
    if !(0.0..=1.0).contains(&p) {
        return f64::NAN;
    }
    if p == 0.0 {
        return f64::NEG_INFINITY;
    }
    if p == 1.0 {
        return f64::INFINITY;
    }
    const A: [f64; 6] =
        [-3.969683028665376e+01, 2.209460984245205e+02, -2.759285104469687e+02, 1.383577518672690e+02, -3.066479806614716e+01, 2.506628277459239e+00];
    const B: [f64; 5] = [-5.447609879822406e+01, 1.615858368580409e+02, -1.556989798598866e+02, 6.680131188771972e+01, -1.328068155288572e+01];
    const C: [f64; 6] = [
        -7.784894002430293e-03,
        -3.223964580411365e-01,
        -2.400758277161838e+00,
        -2.549732539343734e+00,
        4.374664141464968e+00,
        2.938163982698783e+00,
    ];
    const D: [f64; 4] = [7.784695709041462e-03, 3.224671290700398e-01, 2.445134137142996e+00, 3.754408661907416e+00];
    let plow = 0.02425;
    let x = if p < plow {
        let q = (-2.0 * p.ln()).sqrt();
        (((((C[0] * q + C[1]) * q + C[2]) * q + C[3]) * q + C[4]) * q + C[5]) / ((((D[0] * q + D[1]) * q + D[2]) * q + D[3]) * q + 1.0)
    } else if p <= 1.0 - plow {
        let q = p - 0.5;
        let r = q * q;
        (((((A[0] * r + A[1]) * r + A[2]) * r + A[3]) * r + A[4]) * r + A[5]) * q
            / (((((B[0] * r + B[1]) * r + B[2]) * r + B[3]) * r + B[4]) * r + 1.0)
    } else {
        let q = (-2.0 * (1.0 - p).ln()).sqrt();
        -(((((C[0] * q + C[1]) * q + C[2]) * q + C[3]) * q + C[4]) * q + C[5]) / ((((D[0] * q + D[1]) * q + D[2]) * q + D[3]) * q + 1.0)
    };
    // Newton step
    let e = normal_cdf(x) - p;
    let u = e * (2.0 * PI).sqrt() * (x * x / 2.0).exp();
    x - u / (1.0 + x * u / 2.0)
}

/// Regularised lower incomplete gamma P(a, x).
pub fn gamma_p(a: f64, x: f64) -> f64 {
    if x <= 0.0 {
        return 0.0;
    }
    if x < a + 1.0 {
        // series
        let mut sum = 1.0 / a;
        let mut term = sum;
        let mut n = a;
        for _ in 0..1000 {
            n += 1.0;
            term *= x / n;
            sum += term;
            if term.abs() < sum.abs() * 1e-16 {
                break;
            }
        }
        sum * (-x + a * x.ln() - ln_gamma(a)).exp()
    } else {
        1.0 - gamma_q_cf(a, x)
    }
}

fn gamma_q_cf(a: f64, x: f64) -> f64 {
    let tiny = 1e-300;
    let mut b = x + 1.0 - a;
    let mut c = 1.0 / tiny;
    let mut d = 1.0 / b;
    let mut h = d;
    for i in 1..1000 {
        let an = -(i as f64) * (i as f64 - a);
        b += 2.0;
        d = an * d + b;
        if d.abs() < tiny {
            d = tiny;
        }
        c = b + an / c;
        if c.abs() < tiny {
            c = tiny;
        }
        d = 1.0 / d;
        let del = d * c;
        h *= del;
        if (del - 1.0).abs() < 1e-16 {
            break;
        }
    }
    (-x + a * x.ln() - ln_gamma(a)).exp() * h
}

/// Regularised incomplete beta I_x(a, b) by the continued fraction (Numerical Recipes `betai`).
pub fn beta_inc(a: f64, b: f64, x: f64) -> f64 {
    if x <= 0.0 {
        return 0.0;
    }
    if x >= 1.0 {
        return 1.0;
    }
    let bt = (ln_gamma(a + b) - ln_gamma(a) - ln_gamma(b) + a * x.ln() + b * (1.0 - x).ln()).exp();
    if x < (a + 1.0) / (a + b + 2.0) { bt * beta_cf(a, b, x) / a } else { 1.0 - bt * beta_cf(b, a, 1.0 - x) / b }
}

fn beta_cf(a: f64, b: f64, x: f64) -> f64 {
    let tiny = 1e-300;
    let qab = a + b;
    let qap = a + 1.0;
    let qam = a - 1.0;
    let mut c = 1.0;
    let mut d = 1.0 - qab * x / qap;
    if d.abs() < tiny {
        d = tiny;
    }
    d = 1.0 / d;
    let mut h = d;
    for m in 1..1000 {
        let m = m as f64;
        let m2 = 2.0 * m;
        let aa = m * (b - m) * x / ((qam + m2) * (a + m2));
        d = 1.0 + aa * d;
        if d.abs() < tiny {
            d = tiny;
        }
        c = 1.0 + aa / c;
        if c.abs() < tiny {
            c = tiny;
        }
        d = 1.0 / d;
        h *= d * c;
        let aa = -(a + m) * (qab + m) * x / ((a + m2) * (qap + m2));
        d = 1.0 + aa * d;
        if d.abs() < tiny {
            d = tiny;
        }
        c = 1.0 + aa / c;
        if c.abs() < tiny {
            c = tiny;
        }
        d = 1.0 / d;
        let del = d * c;
        h *= del;
        if (del - 1.0).abs() < 1e-16 {
            break;
        }
    }
    h
}

/// Student t CDF with `df` degrees of freedom.
pub fn t_cdf(t: f64, df: f64) -> f64 {
    if df <= 0.0 {
        return f64::NAN;
    }
    let x = df / (df + t * t);
    let p = 0.5 * beta_inc(df / 2.0, 0.5, x);
    if t >= 0.0 { 1.0 - p } else { p }
}

/// Two-sided p-value of a t statistic.
pub fn t_sf2(t: f64, df: f64) -> f64 {
    2.0 * (1.0 - t_cdf(t.abs(), df))
}

/// Student t quantile by bisection on `t_cdf`.
pub fn t_ppf(p: f64, df: f64) -> f64 {
    if !(0.0..=1.0).contains(&p) {
        return f64::NAN;
    }
    let (mut lo, mut hi) = (-1e3, 1e3);
    for _ in 0..200 {
        let mid = 0.5 * (lo + hi);
        if t_cdf(mid, df) < p { lo = mid } else { hi = mid }
    }
    0.5 * (lo + hi)
}

pub fn chi2_cdf(x: f64, df: f64) -> f64 {
    gamma_p(df / 2.0, x / 2.0)
}

pub fn f_cdf(f: f64, d1: f64, d2: f64) -> f64 {
    if f <= 0.0 {
        return 0.0;
    }
    beta_inc(d1 / 2.0, d2 / 2.0, d1 * f / (d1 * f + d2))
}

// ---------------------------------------------------------------------------------------------
// Correlation and regression
// ---------------------------------------------------------------------------------------------

pub fn covariance(x: &[f64], y: &[f64], ddof: usize) -> f64 {
    let n = x.len().min(y.len());
    if n <= ddof {
        return f64::NAN;
    }
    let mx = mean(&x[..n]);
    let my = mean(&y[..n]);
    x.iter().zip(y).map(|(a, b)| (a - mx) * (b - my)).sum::<f64>() / (n - ddof) as f64
}

#[derive(Debug, Clone, Copy, PartialEq, Serialize, Deserialize, Default)]
pub struct Correlation {
    pub r: f64,
    pub p_value: f64,
    pub n: usize,
}

/// Pearson correlation with the t-distribution p-value (SciPy `pearsonr`).
pub fn pearson(x: &[f64], y: &[f64]) -> Correlation {
    let n = x.len().min(y.len());
    if n < 3 {
        return Correlation { r: f64::NAN, p_value: f64::NAN, n };
    }
    let mx = mean(&x[..n]);
    let my = mean(&y[..n]);
    let mut sxy = 0.0;
    let mut sxx = 0.0;
    let mut syy = 0.0;
    for i in 0..n {
        let dx = x[i] - mx;
        let dy = y[i] - my;
        sxy += dx * dy;
        sxx += dx * dx;
        syy += dy * dy;
    }
    let r = if sxx > 0.0 && syy > 0.0 { (sxy / (sxx * syy).sqrt()).clamp(-1.0, 1.0) } else { f64::NAN };
    let df = (n - 2) as f64;
    let t = r * (df / (1.0 - r * r).max(1e-300)).sqrt();
    let p = if r.abs() >= 1.0 { 0.0 } else { t_sf2(t, df) };
    Correlation { r, p_value: p, n }
}

/// Average ranks (ties share the mean rank), 1-based.
pub fn rankdata(x: &[f64]) -> Vec<f64> {
    let mut idx: Vec<usize> = (0..x.len()).collect();
    idx.sort_by(|a, b| x[*a].by_value(&x[*b]));
    let mut ranks = vec![0.0; x.len()];
    let mut i = 0;
    while i < idx.len() {
        let mut j = i;
        while j + 1 < idx.len() && x[idx[j + 1]] == x[idx[i]] {
            j += 1;
        }
        let r = (i + j) as f64 / 2.0 + 1.0;
        for k in i..=j {
            ranks[idx[k]] = r;
        }
        i = j + 1;
    }
    ranks
}

/// Spearman rank correlation (SciPy `spearmanr`).
pub fn spearman(x: &[f64], y: &[f64]) -> Correlation {
    let n = x.len().min(y.len());
    pearson(&rankdata(&x[..n]), &rankdata(&y[..n]))
}

#[derive(Debug, Clone, Copy, PartialEq, Serialize, Deserialize, Default)]
pub struct LinearFit {
    pub slope: f64,
    pub intercept: f64,
    pub r: f64,
    pub r_squared: f64,
    pub p_value: f64,
    pub stderr_slope: f64,
    pub stderr_intercept: f64,
    pub n: usize,
}

/// Ordinary least squares straight line (SciPy `linregress`).
pub fn linregress(x: &[f64], y: &[f64]) -> LinearFit {
    let n = x.len().min(y.len());
    if n < 2 {
        return LinearFit { n, ..Default::default() };
    }
    let mx = mean(&x[..n]);
    let my = mean(&y[..n]);
    let mut sxy = 0.0;
    let mut sxx = 0.0;
    let mut syy = 0.0;
    for i in 0..n {
        let dx = x[i] - mx;
        let dy = y[i] - my;
        sxy += dx * dy;
        sxx += dx * dx;
        syy += dy * dy;
    }
    let slope = if sxx > 0.0 { sxy / sxx } else { 0.0 };
    let intercept = my - slope * mx;
    let r = if sxx > 0.0 && syy > 0.0 { (sxy / (sxx * syy).sqrt()).clamp(-1.0, 1.0) } else { 0.0 };
    let df = n as f64 - 2.0;
    let resid_var = if df > 0.0 { (syy - slope * sxy).max(0.0) / df } else { 0.0 };
    let stderr_slope = if sxx > 0.0 { (resid_var / sxx).sqrt() } else { f64::NAN };
    let stderr_intercept = if sxx > 0.0 { (resid_var * (1.0 / n as f64 + mx * mx / sxx)).sqrt() } else { f64::NAN };
    let t = if stderr_slope > 0.0 { slope / stderr_slope } else { f64::INFINITY };
    let p = if df > 0.0 { t_sf2(t, df) } else { f64::NAN };
    LinearFit { slope, intercept, r, r_squared: r * r, p_value: p, stderr_slope, stderr_intercept, n }
}

// ---------------------------------------------------------------------------------------------
// Hypothesis tests
// ---------------------------------------------------------------------------------------------

#[derive(Debug, Clone, Copy, PartialEq, Serialize, Deserialize, Default)]
pub struct TestResult {
    pub statistic: f64,
    pub p_value: f64,
    pub df: f64,
    /// Effect size: Cohen's d for t-tests, rank-biserial r for rank tests, η² for ANOVA.
    pub effect_size: f64,
    pub n1: usize,
    pub n2: usize,
}

/// One-sample t-test against `mu` (SciPy `ttest_1samp`).
pub fn ttest_1samp(x: &[f64], mu: f64) -> DspResult<TestResult> {
    if x.len() < 2 {
        return Err(DspError::TooShort { needed: 2, got: x.len() });
    }
    let n = x.len() as f64;
    let m = mean(x);
    let s = std(x, 1);
    let t = (m - mu) / (s / n.sqrt());
    let df = n - 1.0;
    Ok(TestResult { statistic: t, p_value: t_sf2(t, df), df, effect_size: (m - mu) / s, n1: x.len(), n2: 0 })
}

/// Paired t-test (SciPy `ttest_rel`).
pub fn ttest_paired(x: &[f64], y: &[f64]) -> DspResult<TestResult> {
    let n = x.len().min(y.len());
    let d: Vec<f64> = (0..n).map(|i| x[i] - y[i]).collect();
    let mut r = ttest_1samp(&d, 0.0)?;
    r.n2 = n;
    Ok(r)
}

/// Independent two-sample t-test. `equal_var = false` gives Welch's test (SciPy `ttest_ind`).
pub fn ttest_ind(x: &[f64], y: &[f64], equal_var: bool) -> DspResult<TestResult> {
    if x.len() < 2 || y.len() < 2 {
        return Err(DspError::TooShort { needed: 2, got: x.len().min(y.len()) });
    }
    let (n1, n2) = (x.len() as f64, y.len() as f64);
    let (m1, m2) = (mean(x), mean(y));
    let (v1, v2) = (variance(x, 1), variance(y, 1));
    let (t, df, pooled_sd) = if equal_var {
        let sp2 = ((n1 - 1.0) * v1 + (n2 - 1.0) * v2) / (n1 + n2 - 2.0);
        ((m1 - m2) / (sp2 * (1.0 / n1 + 1.0 / n2)).sqrt(), n1 + n2 - 2.0, sp2.sqrt())
    } else {
        let se2 = v1 / n1 + v2 / n2;
        let df = se2 * se2 / ((v1 / n1).powi(2) / (n1 - 1.0) + (v2 / n2).powi(2) / (n2 - 1.0));
        ((m1 - m2) / se2.sqrt(), df, (((n1 - 1.0) * v1 + (n2 - 1.0) * v2) / (n1 + n2 - 2.0)).sqrt())
    };
    Ok(TestResult { statistic: t, p_value: t_sf2(t, df), df, effect_size: (m1 - m2) / pooled_sd, n1: x.len(), n2: y.len() })
}

/// Hedges' g: Cohen's d with the small-sample correction.
pub fn hedges_g(d: f64, n1: usize, n2: usize) -> f64 {
    let df = (n1 + n2) as f64 - 2.0;
    d * (1.0 - 3.0 / (4.0 * df - 1.0))
}

/// Mann–Whitney U with the normal approximation, tie and continuity corrections
/// (SciPy `mannwhitneyu(alternative='two-sided', method='asymptotic')`).
pub fn mann_whitney_u(x: &[f64], y: &[f64]) -> DspResult<TestResult> {
    if x.is_empty() || y.is_empty() {
        return Err(DspError::TooShort { needed: 1, got: 0 });
    }
    let n1 = x.len() as f64;
    let n2 = y.len() as f64;
    let mut all: Vec<f64> = x.to_vec();
    all.extend_from_slice(y);
    let ranks = rankdata(&all);
    let r1: f64 = ranks[..x.len()].iter().sum();
    let u1 = r1 - n1 * (n1 + 1.0) / 2.0;
    let u2 = n1 * n2 - u1;
    let u = u1.max(u2);
    // tie correction
    let mut s = sorted(&all);
    let mut tie_term = 0.0;
    let mut i = 0;
    while i < s.len() {
        let mut j = i;
        while j + 1 < s.len() && s[j + 1] == s[i] {
            j += 1;
        }
        let t = (j - i + 1) as f64;
        tie_term += t * t * t - t;
        i = j + 1;
    }
    s.clear();
    let n = n1 + n2;
    let mu = n1 * n2 / 2.0;
    let sigma = (n1 * n2 / 12.0 * ((n + 1.0) - tie_term / (n * (n - 1.0)))).sqrt();
    let z = if sigma > 0.0 { (u - mu - 0.5) / sigma } else { 0.0 };
    let p = (2.0 * (1.0 - normal_cdf(z))).min(1.0);
    let rank_biserial = 1.0 - 2.0 * u2 / (n1 * n2);
    Ok(TestResult { statistic: u1, p_value: p, df: f64::NAN, effect_size: rank_biserial, n1: x.len(), n2: y.len() })
}

/// Wilcoxon signed-rank test with the normal approximation and tie correction
/// (SciPy `wilcoxon(zero_method='wilcox', correction=False, mode='approx')`).
pub fn wilcoxon(x: &[f64], y: &[f64]) -> DspResult<TestResult> {
    let n = x.len().min(y.len());
    let d: Vec<f64> = (0..n).map(|i| x[i] - y[i]).filter(|v| *v != 0.0).collect();
    if d.len() < 2 {
        return Err(DspError::TooShort { needed: 2, got: d.len() });
    }
    let absd: Vec<f64> = d.iter().map(|v| v.abs()).collect();
    let ranks = rankdata(&absd);
    let r_plus: f64 = d.iter().zip(&ranks).filter(|(v, _)| **v > 0.0).map(|(_, r)| r).sum();
    let r_minus: f64 = d.iter().zip(&ranks).filter(|(v, _)| **v < 0.0).map(|(_, r)| r).sum();
    let t = r_plus.min(r_minus);
    let nn = d.len() as f64;
    let mu = nn * (nn + 1.0) / 4.0;
    let mut s = sorted(&absd);
    let mut tie_term = 0.0;
    let mut i = 0;
    while i < s.len() {
        let mut j = i;
        while j + 1 < s.len() && s[j + 1] == s[i] {
            j += 1;
        }
        let tt = (j - i + 1) as f64;
        tie_term += tt * tt * tt - tt;
        i = j + 1;
    }
    s.clear();
    let sigma = (nn * (nn + 1.0) * (2.0 * nn + 1.0) / 24.0 - tie_term / 48.0).sqrt();
    let z = if sigma > 0.0 { (t - mu) / sigma } else { 0.0 };
    let p = (2.0 * normal_cdf(-z.abs())).min(1.0);
    let effect = (r_plus - r_minus) / (nn * (nn + 1.0) / 2.0);
    Ok(TestResult { statistic: t, p_value: p, df: f64::NAN, effect_size: effect, n1: n, n2: n })
}

/// One-way ANOVA (SciPy `f_oneway`); effect size η².
pub fn anova_oneway(groups: &[&[f64]]) -> DspResult<TestResult> {
    let k = groups.len();
    if k < 2 || groups.iter().any(|g| g.len() < 2) {
        return Err(DspError::InvalidArgument("ANOVA needs at least two groups with two values each".into()));
    }
    let all: Vec<f64> = groups.iter().flat_map(|g| g.iter().copied()).collect();
    let grand = mean(&all);
    let n = all.len() as f64;
    let ss_between: f64 = groups.iter().map(|g| g.len() as f64 * (mean(g) - grand).powi(2)).sum();
    let ss_within: f64 = groups
        .iter()
        .map(|g| {
            let m = mean(g);
            g.iter().map(|v| (v - m).powi(2)).sum::<f64>()
        })
        .sum();
    let df1 = (k - 1) as f64;
    let df2 = n - k as f64;
    let f = (ss_between / df1) / (ss_within / df2);
    let p = 1.0 - f_cdf(f, df1, df2);
    Ok(TestResult { statistic: f, p_value: p, df: df1, effect_size: ss_between / (ss_between + ss_within), n1: all.len(), n2: k })
}

/// Kruskal–Wallis H test with tie correction (SciPy `kruskal`).
pub fn kruskal(groups: &[&[f64]]) -> DspResult<TestResult> {
    let k = groups.len();
    if k < 2 || groups.iter().any(|g| g.is_empty()) {
        return Err(DspError::InvalidArgument("Kruskal–Wallis needs at least two non-empty groups".into()));
    }
    let all: Vec<f64> = groups.iter().flat_map(|g| g.iter().copied()).collect();
    let ranks = rankdata(&all);
    let n = all.len() as f64;
    let mut h = 0.0;
    let mut offset = 0;
    for g in groups {
        let r: f64 = ranks[offset..offset + g.len()].iter().sum();
        h += r * r / g.len() as f64;
        offset += g.len();
    }
    h = 12.0 / (n * (n + 1.0)) * h - 3.0 * (n + 1.0);
    let s = sorted(&all);
    let mut tie_term = 0.0;
    let mut i = 0;
    while i < s.len() {
        let mut j = i;
        while j + 1 < s.len() && s[j + 1] == s[i] {
            j += 1;
        }
        let t = (j - i + 1) as f64;
        tie_term += t * t * t - t;
        i = j + 1;
    }
    let corr = 1.0 - tie_term / (n * n * n - n);
    if corr > 0.0 {
        h /= corr;
    }
    let df = (k - 1) as f64;
    Ok(TestResult { statistic: h, p_value: 1.0 - chi2_cdf(h, df), df, effect_size: (h - df) / (n - k as f64), n1: all.len(), n2: k })
}

/// Shapiro–Wilk is long; this is the D'Agostino K² normality test (SciPy `normaltest`).
pub fn normaltest(x: &[f64]) -> DspResult<TestResult> {
    let n = x.len() as f64;
    if n < 8.0 {
        return Err(DspError::TooShort { needed: 8, got: x.len() });
    }
    // skewness z (D'Agostino 1970)
    let b1 = skewness(x);
    let y = b1 * ((n + 1.0) * (n + 3.0) / (6.0 * (n - 2.0))).sqrt();
    let beta2 = 3.0 * (n * n + 27.0 * n - 70.0) * (n + 1.0) * (n + 3.0) / ((n - 2.0) * (n + 5.0) * (n + 7.0) * (n + 9.0));
    let w2 = -1.0 + (2.0 * (beta2 - 1.0)).sqrt();
    let delta = 1.0 / (0.5 * w2.ln()).sqrt();
    let alpha = (2.0 / (w2 - 1.0)).sqrt();
    let y = if y == 0.0 { 1e-300 } else { y };
    let z1 = delta * (y / alpha + ((y / alpha).powi(2) + 1.0).sqrt()).ln();
    // kurtosis z (Anscombe & Glynn 1983)
    let b2 = kurtosis(x) + 3.0;
    let e = 3.0 * (n - 1.0) / (n + 1.0);
    let var_b2 = 24.0 * n * (n - 2.0) * (n - 3.0) / ((n + 1.0) * (n + 1.0) * (n + 3.0) * (n + 5.0));
    let xx = (b2 - e) / var_b2.sqrt();
    let sqrt_beta1 = 6.0 * (n * n - 5.0 * n + 2.0) / ((n + 7.0) * (n + 9.0)) * (6.0 * (n + 3.0) * (n + 5.0) / (n * (n - 2.0) * (n - 3.0))).sqrt();
    let a = 6.0 + 8.0 / sqrt_beta1 * (2.0 / sqrt_beta1 + (1.0 + 4.0 / (sqrt_beta1 * sqrt_beta1)).sqrt());
    let term = (1.0 - 2.0 / a) / (1.0 + xx * (2.0 / (a - 4.0)).sqrt());
    let z2 = ((1.0 - 2.0 / (9.0 * a)) - term.cbrt()) / (2.0 / (9.0 * a)).sqrt();
    let k2 = z1 * z1 + z2 * z2;
    Ok(TestResult { statistic: k2, p_value: 1.0 - chi2_cdf(k2, 2.0), df: 2.0, effect_size: f64::NAN, n1: x.len(), n2: 0 })
}

// ---------------------------------------------------------------------------------------------
// Multiple comparisons
// ---------------------------------------------------------------------------------------------

#[derive(Debug, Clone, Copy, PartialEq, Eq, Serialize, Deserialize)]
#[serde(rename_all = "snake_case")]
pub enum Correction {
    None,
    Bonferroni,
    Holm,
    /// Benjamini–Hochberg false discovery rate.
    Fdr,
}

impl Correction {
    pub fn parse(s: &str) -> Option<Correction> {
        match s.trim().to_ascii_lowercase().as_str() {
            "none" => Some(Correction::None),
            "bonferroni" => Some(Correction::Bonferroni),
            "holm" => Some(Correction::Holm),
            "fdr" | "fdr_bh" | "benjamini-hochberg" | "bh" => Some(Correction::Fdr),
            _ => None,
        }
    }
}

/// Adjusted p-values (statsmodels `multipletests` conventions).
pub fn adjust_p(p: &[f64], method: Correction) -> Vec<f64> {
    let m = p.len();
    if m == 0 {
        return Vec::new();
    }
    let mut order: Vec<usize> = (0..m).collect();
    order.sort_by(|a, b| p[*a].by_value(&p[*b]));
    let mut adj = vec![0.0; m];
    match method {
        Correction::None => return p.to_vec(),
        Correction::Bonferroni => {
            for i in 0..m {
                adj[i] = (p[i] * m as f64).min(1.0);
            }
        }
        Correction::Holm => {
            let mut running = 0.0f64;
            for (rank, &i) in order.iter().enumerate() {
                let v = (p[i] * (m - rank) as f64).min(1.0);
                running = running.max(v);
                adj[i] = running;
            }
        }
        Correction::Fdr => {
            let mut running = 1.0f64;
            for (rank, &i) in order.iter().enumerate().rev() {
                let v = (p[i] * m as f64 / (rank + 1) as f64).min(1.0);
                running = running.min(v);
                adj[i] = running;
            }
        }
    }
    adj
}

// ---------------------------------------------------------------------------------------------
// Agreement (M8, H3)
// ---------------------------------------------------------------------------------------------

#[derive(Debug, Clone, PartialEq, Serialize, Deserialize, Default)]
pub struct BlandAltman {
    pub n: usize,
    pub bias: f64,
    pub sd: f64,
    pub loa_low: f64,
    pub loa_high: f64,
    /// 95% confidence interval of the bias.
    pub bias_ci: (f64, f64),
    /// Slope of difference against mean (proportional bias) and its p-value.
    pub proportional_slope: f64,
    pub proportional_p: f64,
    pub means: Vec<f64>,
    pub differences: Vec<f64>,
}

/// Bland–Altman analysis of two methods measuring the same quantity.
pub fn bland_altman(a: &[f64], b: &[f64]) -> DspResult<BlandAltman> {
    let n = a.len().min(b.len());
    if n < 3 {
        return Err(DspError::TooShort { needed: 3, got: n });
    }
    let means: Vec<f64> = (0..n).map(|i| 0.5 * (a[i] + b[i])).collect();
    let diffs: Vec<f64> = (0..n).map(|i| a[i] - b[i]).collect();
    let bias = mean(&diffs);
    let sd = std(&diffs, 1);
    let t = t_ppf(0.975, n as f64 - 1.0);
    let se = sd / (n as f64).sqrt();
    let fit = linregress(&means, &diffs);
    Ok(BlandAltman {
        n,
        bias,
        sd,
        loa_low: bias - 1.96 * sd,
        loa_high: bias + 1.96 * sd,
        bias_ci: (bias - t * se, bias + t * se),
        proportional_slope: fit.slope,
        proportional_p: fit.p_value,
        means,
        differences: diffs,
    })
}

/// Lin's concordance correlation coefficient.
pub fn concordance_ccc(a: &[f64], b: &[f64]) -> f64 {
    let n = a.len().min(b.len());
    if n < 2 {
        return f64::NAN;
    }
    let (ma, mb) = (mean(&a[..n]), mean(&b[..n]));
    let (va, vb) = (variance(&a[..n], 0), variance(&b[..n], 0));
    let cov = covariance(&a[..n], &b[..n], 0);
    2.0 * cov / (va + vb + (ma - mb).powi(2))
}

/// Intraclass correlation ICC(2,1): two-way random effects, absolute agreement, single rater.
/// `ratings[subject][rater]`.
pub fn icc_2_1(ratings: &[Vec<f64>]) -> f64 {
    let n = ratings.len();
    if n < 2 {
        return f64::NAN;
    }
    let k = ratings[0].len();
    if k < 2 || ratings.iter().any(|r| r.len() != k) {
        return f64::NAN;
    }
    let all: Vec<f64> = ratings.iter().flat_map(|r| r.iter().copied()).collect();
    let grand = mean(&all);
    let row_means: Vec<f64> = ratings.iter().map(|r| mean(r)).collect();
    let col_means: Vec<f64> = (0..k).map(|j| mean(&ratings.iter().map(|r| r[j]).collect::<Vec<_>>())).collect();
    let ss_rows: f64 = row_means.iter().map(|m| k as f64 * (m - grand).powi(2)).sum();
    let ss_cols: f64 = col_means.iter().map(|m| n as f64 * (m - grand).powi(2)).sum();
    let ss_total: f64 = all.iter().map(|v| (v - grand).powi(2)).sum();
    let ss_err = ss_total - ss_rows - ss_cols;
    let msr = ss_rows / (n - 1) as f64;
    let msc = ss_cols / (k - 1) as f64;
    let mse = ss_err / ((n - 1) * (k - 1)) as f64;
    (msr - mse) / (msr + (k - 1) as f64 * mse + k as f64 * (msc - mse) / n as f64)
}

/// Cohen's kappa for two raters over integer class labels.
pub fn cohen_kappa(a: &[usize], b: &[usize]) -> f64 {
    let n = a.len().min(b.len());
    if n == 0 {
        return f64::NAN;
    }
    let classes = a.iter().chain(b.iter()).copied().max().unwrap_or(0) + 1;
    let mut table = vec![vec![0.0; classes]; classes];
    for i in 0..n {
        table[a[i]][b[i]] += 1.0;
    }
    let total = n as f64;
    let po: f64 = (0..classes).map(|c| table[c][c]).sum::<f64>() / total;
    let pe: f64 = (0..classes)
        .map(|c| {
            let row: f64 = table[c].iter().sum();
            let col: f64 = (0..classes).map(|r| table[r][c]).sum();
            row * col / (total * total)
        })
        .sum();
    if (1.0 - pe).abs() < 1e-12 { 1.0 } else { (po - pe) / (1.0 - pe) }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn selection_percentile_matches_the_sorted_definition() {
        let mut state = 12345u64;
        let x: Vec<f64> = (0..1001)
            .map(|_| {
                state = state.wrapping_mul(6364136223846793005).wrapping_add(1442695040888963407);
                ((state >> 11) as f64 / (1u64 << 53) as f64 - 0.5) * 7.0
            })
            .collect();
        let mut v = x.clone();
        v.sort_by(|a, b| a.total_cmp(b));
        for p in [0.0, 2.5, 25.0, 50.0, 73.3, 97.5, 100.0] {
            let pos = p / 100.0 * (v.len() - 1) as f64;
            let (lo, hi) = (pos.floor() as usize, pos.ceil() as usize);
            let expected = v[lo] + (v[hi] - v[lo]) * (pos - lo as f64);
            assert!((percentile(&x, p) - expected).abs() < 1e-12, "p = {p}");
        }
        assert_eq!(median(&[3.0, f64::NAN, 1.0, 2.0]), 2.0);
        assert!((median(&[4.0, 1.0, 3.0, 2.0]) - 2.5).abs() < 1e-12);
    }

    #[test]
    fn special_functions() {
        assert!((ln_gamma(5.0) - 24f64.ln()).abs() < 1e-12);
        assert!((ln_gamma(0.5) - PI.sqrt().ln()).abs() < 1e-12);
        assert!((erf(0.5) - 0.5204998778130465).abs() < 1e-14);
        assert!((erf(3.0) - 0.9999779095030014).abs() < 1e-14);
        assert!((normal_cdf(1.959963984540054) - 0.975).abs() < 1e-12);
        assert!((normal_ppf(0.975) - 1.959963984540054).abs() < 1e-9);
        assert!((beta_inc(2.0, 3.0, 0.4) - 0.5248).abs() < 1e-12);
        assert!((t_cdf(2.0, 10.0) - 0.9633059826146299).abs() < 1e-10);
        assert!((chi2_cdf(3.0, 2.0) - (1.0 - (-1.5f64).exp())).abs() < 1e-12);
        assert!((f_cdf(2.0, 3.0, 10.0) - 0.8219925926248245).abs() < 1e-10);
    }

    #[test]
    fn descriptive_matches_numpy() {
        let x = [2.0, 4.0, 4.0, 4.0, 5.0, 5.0, 7.0, 9.0];
        assert!((mean(&x) - 5.0).abs() < 1e-12);
        assert!((std(&x, 0) - 2.0).abs() < 1e-12);
        assert!((percentile(&x, 25.0) - 4.0).abs() < 1e-12);
        assert!((percentile(&x, 90.0) - 7.6).abs() < 1e-12);
        assert!((skewness(&x) - 0.6562500000000001).abs() < 1e-12);
        assert!((kurtosis(&x) - (-0.21875)).abs() < 1e-12);
        let (edges, counts) = histogram(&x, 4, None);
        assert_eq!(edges.len(), 5);
        assert_eq!(counts, vec![1, 5, 1, 1]);
    }

    #[test]
    fn t_tests_match_scipy() {
        let a = [5.1, 4.9, 6.2, 5.8, 6.0, 5.5, 5.3, 6.1];
        let b = [4.8, 5.0, 5.1, 4.7, 5.2, 4.9, 5.0, 4.6];
        let r = ttest_ind(&a, &b, false).unwrap();
        // scipy.stats.ttest_ind(a, b, equal_var=False): t=3.76332, p=0.0041459, df=9.3789
        assert!((r.statistic - 3.7633204281805797).abs() < 1e-9, "{}", r.statistic);
        assert!((r.p_value - 0.004145889564401275).abs() < 1e-9, "{}", r.p_value);
        assert!((r.df - 9.378893349141892).abs() < 1e-9);
        let p = ttest_paired(&a, &b).unwrap();
        assert!(p.p_value < 0.05);
        let one = ttest_1samp(&a, 5.0).unwrap();
        assert!((one.statistic - 3.569625885346298).abs() < 1e-9, "{}", one.statistic);
        assert!((one.p_value - 0.009101473008820858).abs() < 1e-9, "{}", one.p_value);
    }

    #[test]
    fn rank_tests() {
        let a = [1.0, 2.0, 3.0, 4.0, 5.0, 6.0, 7.0, 8.0];
        let b = [5.5, 6.5, 7.5, 8.5, 9.5, 10.5, 11.5, 12.5];
        let r = mann_whitney_u(&a, &b).unwrap();
        assert!((r.statistic - 6.0).abs() < 1e-12);
        assert!((r.p_value - 0.007405533340500268).abs() < 1e-9, "{}", r.p_value);
        assert_eq!(rankdata(&[10.0, 20.0, 20.0, 30.0]), vec![1.0, 2.5, 2.5, 4.0]);
        let w = wilcoxon(&a, &b).unwrap();
        assert!((w.statistic - 0.0).abs() < 1e-12);
        assert!((w.p_value - 0.0046777349810472576).abs() < 1e-9, "{}", w.p_value);
        let s = spearman(&a, &b);
        assert!((s.r - 1.0).abs() < 1e-12);
    }

    #[test]
    fn corrections() {
        let p = [0.01, 0.04, 0.03, 0.2];
        let b = adjust_p(&p, Correction::Bonferroni);
        assert!((b[0] - 0.04).abs() < 1e-12);
        let h = adjust_p(&p, Correction::Holm);
        assert!((h[0] - 0.04).abs() < 1e-12 && (h[1] - 0.09).abs() < 1e-12 && (h[2] - 0.09).abs() < 1e-12 && (h[3] - 0.2).abs() < 1e-12);
        let f = adjust_p(&p, Correction::Fdr);
        assert!((f[0] - 0.04).abs() < 1e-12 && (f[1] - 0.053333333333333).abs() < 1e-9);
    }

    #[test]
    fn agreement() {
        let a = [10.0, 12.0, 14.0, 16.0, 18.0, 20.0];
        let b = [10.5, 11.5, 14.5, 15.5, 18.5, 19.5];
        let ba = bland_altman(&a, &b).unwrap();
        assert!(ba.bias.abs() < 1e-12);
        assert!((ba.sd - 0.5477225575051661).abs() < 1e-12);
        let ccc = concordance_ccc(&a, &b);
        assert!(ccc > 0.98 && ccc <= 1.0);
        let k = cohen_kappa(&[0, 1, 1, 0, 2, 2], &[0, 1, 1, 0, 2, 1]);
        assert!((k - 0.75).abs() < 1e-12, "{k}");
        let icc = icc_2_1(&[
            vec![9.0, 2.0, 5.0, 8.0],
            vec![6.0, 1.0, 3.0, 2.0],
            vec![8.0, 4.0, 6.0, 8.0],
            vec![7.0, 1.0, 2.0, 6.0],
            vec![10.0, 5.0, 6.0, 9.0],
            vec![6.0, 2.0, 4.0, 7.0],
        ]);
        // Shrout & Fleiss 1979 example: ICC(2,1) = 0.29
        assert!((icc - 0.29).abs() < 0.01, "{icc}");
    }

    #[test]
    fn anova_and_regression() {
        let g1 = [1.0, 2.0, 3.0, 4.0];
        let g2 = [2.0, 3.0, 4.0, 5.0];
        let g3 = [6.0, 7.0, 8.0, 9.0];
        let a = anova_oneway(&[&g1, &g2, &g3]).unwrap();
        assert!((a.statistic - 16.8).abs() < 1e-9);
        assert!((a.p_value - 0.0009156892095688853).abs() < 1e-9, "{}", a.p_value);
        let k = kruskal(&[&g1, &g2, &g3]).unwrap();
        assert!((k.statistic - 7.939045936395763).abs() < 1e-9);
        assert!((k.p_value - 0.018882438510726615).abs() < 1e-9, "{}", k.p_value);
        let nt = normaltest(&[5.1, 4.9, 6.2, 5.8, 6.0, 5.5, 5.3, 6.1, 4.4, 7.0]).unwrap();
        assert!((nt.statistic - 0.12874342370752456).abs() < 1e-6, "{}", nt.statistic);
        assert!((nt.p_value - 0.9376563967474228).abs() < 1e-6, "{}", nt.p_value);
        let x = [1.0, 2.0, 3.0, 4.0, 5.0];
        let y = [2.1, 3.9, 6.2, 7.8, 10.1];
        let f = linregress(&x, &y);
        assert!((f.slope - 2.0).abs() < 0.05);
        assert!(f.r_squared > 0.99);
    }
}
