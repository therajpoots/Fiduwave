//! Probability distributions (MATLAB `fitdist`, `pdf`, `cdf`, `icdf`, `random`, `mle`), kernel
//! density (`ksdensity`), resampling (`bootstrp`, `bootci`, `jackknife`), multivariate normal
//! samples (`mvnrnd`), quantile plots (`qqplot`, `probplot`) and descriptive extras (`moment`,
//! `geomean`, `harmmean`, `trimmean`, `mode`, `tabulate`, `histcounts` bin rules).

use crate::ByValue;
use crate::stats::{beta_inc, gamma_p, ln_gamma, normal_cdf, normal_ppf};
use crate::{DspError, DspResult};
use serde::{Deserialize, Serialize};
use std::f64::consts::PI;

/// Small deterministic random generator (SplitMix64) so that every run is reproducible.
#[derive(Debug, Clone)]
pub struct Rng {
    state: u64,
}

impl Rng {
    pub fn new(seed: u64) -> Rng {
        Rng { state: seed ^ 0x9E37_79B9_7F4A_7C15 }
    }
    pub fn next_u64(&mut self) -> u64 {
        self.state = self.state.wrapping_add(0x9E37_79B9_7F4A_7C15);
        let mut z = self.state;
        z = (z ^ (z >> 30)).wrapping_mul(0xBF58_476D_1CE4_E5B9);
        z = (z ^ (z >> 27)).wrapping_mul(0x94D0_49BB_1331_11EB);
        z ^ (z >> 31)
    }
    /// Uniform in (0, 1).
    pub fn uniform(&mut self) -> f64 {
        ((self.next_u64() >> 11) as f64 + 0.5) / (1u64 << 53) as f64
    }
    /// Standard normal by Box–Muller.
    pub fn normal(&mut self) -> f64 {
        let u1 = self.uniform();
        let u2 = self.uniform();
        (-2.0 * u1.ln()).sqrt() * (2.0 * PI * u2).cos()
    }
    pub fn below(&mut self, n: usize) -> usize {
        (self.next_u64() % n.max(1) as u64) as usize
    }
    /// Gamma(shape, 1) by Marsaglia–Tsang.
    pub fn gamma(&mut self, shape: f64) -> f64 {
        if shape < 1.0 {
            let u = self.uniform();
            return self.gamma(shape + 1.0) * u.powf(1.0 / shape);
        }
        let d = shape - 1.0 / 3.0;
        let c = 1.0 / (9.0 * d).sqrt();
        loop {
            let x = self.normal();
            let v = (1.0 + c * x).powi(3);
            if v <= 0.0 {
                continue;
            }
            let u = self.uniform();
            if u.ln() < 0.5 * x * x + d - d * v + d * v.ln() {
                return d * v;
            }
        }
    }
    pub fn poisson(&mut self, lambda: f64) -> f64 {
        if lambda > 50.0 {
            return (lambda + lambda.sqrt() * self.normal()).round().max(0.0);
        }
        let l = (-lambda).exp();
        let mut k = 0.0;
        let mut p = 1.0;
        loop {
            p *= self.uniform();
            if p <= l {
                return k;
            }
            k += 1.0;
        }
    }
}

pub fn digamma(x: f64) -> f64 {
    let mut x = x;
    let mut result = 0.0;
    while x < 6.0 {
        result -= 1.0 / x;
        x += 1.0;
    }
    let inv = 1.0 / x;
    let inv2 = inv * inv;
    result + x.ln() - 0.5 * inv - inv2 * (1.0 / 12.0 - inv2 * (1.0 / 120.0 - inv2 * (1.0 / 252.0 - inv2 * (1.0 / 240.0 - inv2 / 132.0))))
}

pub fn trigamma(x: f64) -> f64 {
    let mut x = x;
    let mut result = 0.0;
    while x < 6.0 {
        result += 1.0 / (x * x);
        x += 1.0;
    }
    let inv = 1.0 / x;
    let inv2 = inv * inv;
    result + inv + 0.5 * inv2 + inv * inv2 * (1.0 / 6.0 - inv2 * (1.0 / 30.0 - inv2 * (1.0 / 42.0 - inv2 / 30.0)))
}

#[derive(Debug, Clone, Copy, PartialEq, Serialize, Deserialize)]
#[serde(tag = "family", rename_all = "snake_case")]
pub enum Distribution {
    Normal { mu: f64, sigma: f64 },
    Lognormal { mu: f64, sigma: f64 },
    Exponential { mu: f64 },
    Gamma { a: f64, b: f64 },
    Weibull { a: f64, b: f64 },
    Beta { a: f64, b: f64 },
    Poisson { lambda: f64 },
    Uniform { a: f64, b: f64 },
    Rayleigh { b: f64 },
    Logistic { mu: f64, s: f64 },
    Binomial { n: u32, p: f64 },
}

pub const FAMILIES: [&str; 11] =
    ["normal", "lognormal", "exponential", "gamma", "weibull", "beta", "poisson", "uniform", "rayleigh", "logistic", "binomial"];

impl Distribution {
    pub fn family(&self) -> &'static str {
        match self {
            Distribution::Normal { .. } => "normal",
            Distribution::Lognormal { .. } => "lognormal",
            Distribution::Exponential { .. } => "exponential",
            Distribution::Gamma { .. } => "gamma",
            Distribution::Weibull { .. } => "weibull",
            Distribution::Beta { .. } => "beta",
            Distribution::Poisson { .. } => "poisson",
            Distribution::Uniform { .. } => "uniform",
            Distribution::Rayleigh { .. } => "rayleigh",
            Distribution::Logistic { .. } => "logistic",
            Distribution::Binomial { .. } => "binomial",
        }
    }

    pub fn parameters(&self) -> Vec<(&'static str, f64)> {
        match *self {
            Distribution::Normal { mu, sigma } => vec![("mu", mu), ("sigma", sigma)],
            Distribution::Lognormal { mu, sigma } => vec![("mu", mu), ("sigma", sigma)],
            Distribution::Exponential { mu } => vec![("mu", mu)],
            Distribution::Gamma { a, b } => vec![("a", a), ("b", b)],
            Distribution::Weibull { a, b } => vec![("a", a), ("b", b)],
            Distribution::Beta { a, b } => vec![("a", a), ("b", b)],
            Distribution::Poisson { lambda } => vec![("lambda", lambda)],
            Distribution::Uniform { a, b } => vec![("a", a), ("b", b)],
            Distribution::Rayleigh { b } => vec![("b", b)],
            Distribution::Logistic { mu, s } => vec![("mu", mu), ("s", s)],
            Distribution::Binomial { n, p } => vec![("n", n as f64), ("p", p)],
        }
    }

    pub fn is_discrete(&self) -> bool {
        matches!(self, Distribution::Poisson { .. } | Distribution::Binomial { .. })
    }

    pub fn pdf(&self, x: f64) -> f64 {
        match *self {
            Distribution::Normal { mu, sigma } => (-(x - mu).powi(2) / (2.0 * sigma * sigma)).exp() / (sigma * (2.0 * PI).sqrt()),
            Distribution::Lognormal { mu, sigma } => {
                if x <= 0.0 {
                    0.0
                } else {
                    (-(x.ln() - mu).powi(2) / (2.0 * sigma * sigma)).exp() / (x * sigma * (2.0 * PI).sqrt())
                }
            }
            Distribution::Exponential { mu } => {
                if x < 0.0 {
                    0.0
                } else {
                    (-x / mu).exp() / mu
                }
            }
            Distribution::Gamma { a, b } => {
                if x < 0.0 {
                    0.0
                } else if x == 0.0 {
                    if a < 1.0 {
                        f64::INFINITY
                    } else if a == 1.0 {
                        1.0 / b
                    } else {
                        0.0
                    }
                } else {
                    ((a - 1.0) * x.ln() - x / b - ln_gamma(a) - a * b.ln()).exp()
                }
            }
            Distribution::Weibull { a, b } => {
                if x < 0.0 {
                    0.0
                } else {
                    (b / a) * (x / a).powf(b - 1.0) * (-(x / a).powf(b)).exp()
                }
            }
            Distribution::Beta { a, b } => {
                if !(0.0..=1.0).contains(&x) {
                    0.0
                } else {
                    ((a - 1.0) * x.ln() + (b - 1.0) * (1.0 - x).ln() + ln_gamma(a + b) - ln_gamma(a) - ln_gamma(b)).exp()
                }
            }
            Distribution::Poisson { lambda } => {
                let k = x.round();
                if k < 0.0 || (x - k).abs() > 1e-9 { 0.0 } else { (k * lambda.ln() - lambda - ln_gamma(k + 1.0)).exp() }
            }
            Distribution::Uniform { a, b } => {
                if x < a || x > b {
                    0.0
                } else {
                    1.0 / (b - a)
                }
            }
            Distribution::Rayleigh { b } => {
                if x < 0.0 {
                    0.0
                } else {
                    x / (b * b) * (-x * x / (2.0 * b * b)).exp()
                }
            }
            Distribution::Logistic { mu, s } => {
                let e = (-(x - mu) / s).exp();
                e / (s * (1.0 + e).powi(2))
            }
            Distribution::Binomial { n, p } => {
                let k = x.round();
                if k < 0.0 || k > n as f64 || (x - k).abs() > 1e-9 {
                    0.0
                } else {
                    let nf = n as f64;
                    (ln_gamma(nf + 1.0) - ln_gamma(k + 1.0) - ln_gamma(nf - k + 1.0) + k * p.ln() + (nf - k) * (1.0 - p).ln()).exp()
                }
            }
        }
    }

    pub fn cdf(&self, x: f64) -> f64 {
        match *self {
            Distribution::Normal { mu, sigma } => normal_cdf((x - mu) / sigma),
            Distribution::Lognormal { mu, sigma } => {
                if x <= 0.0 {
                    0.0
                } else {
                    normal_cdf((x.ln() - mu) / sigma)
                }
            }
            Distribution::Exponential { mu } => {
                if x < 0.0 {
                    0.0
                } else {
                    1.0 - (-x / mu).exp()
                }
            }
            Distribution::Gamma { a, b } => {
                if x <= 0.0 {
                    0.0
                } else {
                    gamma_p(a, x / b)
                }
            }
            Distribution::Weibull { a, b } => {
                if x <= 0.0 {
                    0.0
                } else {
                    1.0 - (-(x / a).powf(b)).exp()
                }
            }
            Distribution::Beta { a, b } => {
                if x <= 0.0 {
                    0.0
                } else if x >= 1.0 {
                    1.0
                } else {
                    beta_inc(a, b, x)
                }
            }
            Distribution::Poisson { lambda } => {
                let k = x.floor();
                if k < 0.0 { 0.0 } else { 1.0 - gamma_p(k + 1.0, lambda) }
            }
            Distribution::Uniform { a, b } => ((x - a) / (b - a)).clamp(0.0, 1.0),
            Distribution::Rayleigh { b } => {
                if x <= 0.0 {
                    0.0
                } else {
                    1.0 - (-x * x / (2.0 * b * b)).exp()
                }
            }
            Distribution::Logistic { mu, s } => 1.0 / (1.0 + (-(x - mu) / s).exp()),
            Distribution::Binomial { n, p } => {
                let k = x.floor();
                if k < 0.0 {
                    0.0
                } else if k >= n as f64 {
                    1.0
                } else {
                    1.0 - beta_inc(k + 1.0, n as f64 - k, p)
                }
            }
        }
    }

    /// Inverse CDF (quantile). Closed forms where they exist, otherwise bisection on the CDF.
    pub fn icdf(&self, p: f64) -> f64 {
        if !(0.0..=1.0).contains(&p) {
            return f64::NAN;
        }
        match *self {
            Distribution::Normal { mu, sigma } => mu + sigma * normal_ppf(p),
            Distribution::Lognormal { mu, sigma } => (mu + sigma * normal_ppf(p)).exp(),
            Distribution::Exponential { mu } => -mu * (1.0 - p).ln(),
            Distribution::Weibull { a, b } => a * (-(1.0 - p).ln()).powf(1.0 / b),
            Distribution::Uniform { a, b } => a + p * (b - a),
            Distribution::Rayleigh { b } => b * (-2.0 * (1.0 - p).ln()).sqrt(),
            Distribution::Logistic { mu, s } => mu + s * (p / (1.0 - p)).ln(),
            Distribution::Poisson { .. } | Distribution::Binomial { .. } => {
                let mut k = 0.0;
                let upper = match *self {
                    Distribution::Binomial { n, .. } => n as f64,
                    _ => 1e9,
                };
                while self.cdf(k) < p - 1e-12 && k < upper {
                    k += 1.0;
                }
                k
            }
            Distribution::Gamma { .. } | Distribution::Beta { .. } => {
                let (mut lo, mut hi) = match *self {
                    Distribution::Beta { .. } => (0.0, 1.0),
                    Distribution::Gamma { a, b } => (0.0, (a * b + 10.0 * (a.sqrt() * b + b)).max(1.0)),
                    _ => unreachable!(),
                };
                if let Distribution::Gamma { .. } = *self {
                    while self.cdf(hi) < p && hi < 1e12 {
                        hi *= 2.0;
                    }
                }
                for _ in 0..200 {
                    let mid = 0.5 * (lo + hi);
                    if self.cdf(mid) < p {
                        lo = mid;
                    } else {
                        hi = mid;
                    }
                    if hi - lo < 1e-12 * (1.0 + hi.abs()) {
                        break;
                    }
                }
                0.5 * (lo + hi)
            }
        }
    }

    pub fn mean(&self) -> f64 {
        match *self {
            Distribution::Normal { mu, .. } => mu,
            Distribution::Lognormal { mu, sigma } => (mu + sigma * sigma / 2.0).exp(),
            Distribution::Exponential { mu } => mu,
            Distribution::Gamma { a, b } => a * b,
            Distribution::Weibull { a, b } => a * (ln_gamma(1.0 + 1.0 / b)).exp(),
            Distribution::Beta { a, b } => a / (a + b),
            Distribution::Poisson { lambda } => lambda,
            Distribution::Uniform { a, b } => 0.5 * (a + b),
            Distribution::Rayleigh { b } => b * (PI / 2.0).sqrt(),
            Distribution::Logistic { mu, .. } => mu,
            Distribution::Binomial { n, p } => n as f64 * p,
        }
    }

    pub fn variance(&self) -> f64 {
        match *self {
            Distribution::Normal { sigma, .. } => sigma * sigma,
            Distribution::Lognormal { mu, sigma } => ((sigma * sigma).exp() - 1.0) * (2.0 * mu + sigma * sigma).exp(),
            Distribution::Exponential { mu } => mu * mu,
            Distribution::Gamma { a, b } => a * b * b,
            Distribution::Weibull { a, b } => a * a * ((ln_gamma(1.0 + 2.0 / b)).exp() - (ln_gamma(1.0 + 1.0 / b)).exp().powi(2)),
            Distribution::Beta { a, b } => a * b / ((a + b).powi(2) * (a + b + 1.0)),
            Distribution::Poisson { lambda } => lambda,
            Distribution::Uniform { a, b } => (b - a).powi(2) / 12.0,
            Distribution::Rayleigh { b } => (4.0 - PI) / 2.0 * b * b,
            Distribution::Logistic { s, .. } => s * s * PI * PI / 3.0,
            Distribution::Binomial { n, p } => n as f64 * p * (1.0 - p),
        }
    }

    pub fn random(&self, rng: &mut Rng, n: usize) -> Vec<f64> {
        (0..n)
            .map(|_| match *self {
                Distribution::Normal { mu, sigma } => mu + sigma * rng.normal(),
                Distribution::Lognormal { mu, sigma } => (mu + sigma * rng.normal()).exp(),
                Distribution::Exponential { mu } => -mu * rng.uniform().ln(),
                Distribution::Gamma { a, b } => b * rng.gamma(a),
                Distribution::Weibull { a, b } => a * (-rng.uniform().ln()).powf(1.0 / b),
                Distribution::Beta { a, b } => {
                    let x = rng.gamma(a);
                    let y = rng.gamma(b);
                    x / (x + y)
                }
                Distribution::Poisson { lambda } => rng.poisson(lambda),
                Distribution::Uniform { a, b } => a + (b - a) * rng.uniform(),
                Distribution::Rayleigh { b } => b * (-2.0 * rng.uniform().ln()).sqrt(),
                Distribution::Logistic { mu, s } => {
                    let u = rng.uniform();
                    mu + s * (u / (1.0 - u)).ln()
                }
                Distribution::Binomial { n, p } => (0..n).filter(|_| rng.uniform() < p).count() as f64,
            })
            .collect()
    }

    pub fn log_likelihood(&self, x: &[f64]) -> f64 {
        x.iter().map(|&v| self.pdf(v).max(1e-300).ln()).sum()
    }

    pub fn n_parameters(&self) -> usize {
        self.parameters().len()
    }

    /// Maximum-likelihood fit (`fitdist`/`mle`). Closed forms where they exist; Newton iterations
    /// for the gamma and Weibull shapes; method of moments followed by Newton steps for the beta.
    pub fn fit(family: &str, x: &[f64]) -> DspResult<Distribution> {
        let n = x.len();
        if n < 2 {
            return Err(DspError::TooShort { needed: 2, got: n });
        }
        let nf = n as f64;
        let mean = x.iter().sum::<f64>() / nf;
        let var = x.iter().map(|v| (v - mean).powi(2)).sum::<f64>() / nf;
        let positive = |name: &str| -> DspResult<()> {
            if x.iter().any(|v| *v <= 0.0) {
                Err(DspError::InvalidArgument(format!("the {name} distribution needs strictly positive data")))
            } else {
                Ok(())
            }
        };
        let d = match family.trim().to_ascii_lowercase().as_str() {
            "normal" | "gaussian" => Distribution::Normal { mu: mean, sigma: (var * nf / (nf - 1.0)).sqrt() },
            "lognormal" => {
                positive("lognormal")?;
                let logs: Vec<f64> = x.iter().map(|v| v.ln()).collect();
                let m = logs.iter().sum::<f64>() / nf;
                let s = (logs.iter().map(|v| (v - m).powi(2)).sum::<f64>() / (nf - 1.0)).sqrt();
                Distribution::Lognormal { mu: m, sigma: s }
            }
            "exponential" | "exp" => Distribution::Exponential { mu: mean },
            "gamma" => {
                positive("gamma")?;
                let log_mean = x.iter().map(|v| v.ln()).sum::<f64>() / nf;
                let s = mean.ln() - log_mean;
                let mut a = (3.0 - s + ((s - 3.0).powi(2) + 24.0 * s).sqrt()) / (12.0 * s);
                for _ in 0..50 {
                    let step = (a.ln() - digamma(a) - s) / (1.0 / a - trigamma(a));
                    a -= step;
                    if a <= 0.0 {
                        a = 1e-3;
                    }
                    if step.abs() < 1e-12 {
                        break;
                    }
                }
                Distribution::Gamma { a, b: mean / a }
            }
            "weibull" | "wbl" => {
                positive("weibull")?;
                let logs: Vec<f64> = x.iter().map(|v| v.ln()).collect();
                let mut b = 1.0;
                for _ in 0..100 {
                    let xb: Vec<f64> = x.iter().map(|v| v.powf(b)).collect();
                    let s0: f64 = xb.iter().sum();
                    let s1: f64 = xb.iter().zip(&logs).map(|(p, l)| p * l).sum();
                    let s2: f64 = xb.iter().zip(&logs).map(|(p, l)| p * l * l).sum();
                    let lmean = logs.iter().sum::<f64>() / nf;
                    let f = s1 / s0 - 1.0 / b - lmean;
                    let df = (s2 * s0 - s1 * s1) / (s0 * s0) + 1.0 / (b * b);
                    let step = f / df;
                    b -= step;
                    if b <= 0.0 {
                        b = 1e-3;
                    }
                    if step.abs() < 1e-12 {
                        break;
                    }
                }
                let a = (x.iter().map(|v| v.powf(b)).sum::<f64>() / nf).powf(1.0 / b);
                Distribution::Weibull { a, b }
            }
            "beta" => {
                if x.iter().any(|v| *v <= 0.0 || *v >= 1.0) {
                    return Err(DspError::InvalidArgument("the beta distribution needs data strictly inside (0, 1)".into()));
                }
                let common = mean * (1.0 - mean) / var.max(1e-12) - 1.0;
                let mut a = (mean * common).max(1e-3);
                let mut b = ((1.0 - mean) * common).max(1e-3);
                let lx = x.iter().map(|v| v.ln()).sum::<f64>() / nf;
                let l1x = x.iter().map(|v| (1.0 - v).ln()).sum::<f64>() / nf;
                for _ in 0..100 {
                    let g1 = digamma(a + b) - digamma(a) + lx;
                    let g2 = digamma(a + b) - digamma(b) + l1x;
                    let tab = trigamma(a + b);
                    let h11 = tab - trigamma(a);
                    let h22 = tab - trigamma(b);
                    let h12 = tab;
                    let det = h11 * h22 - h12 * h12;
                    if det.abs() < 1e-300 {
                        break;
                    }
                    let da = (h22 * g1 - h12 * g2) / det;
                    let db = (h11 * g2 - h12 * g1) / det;
                    a = (a - da).max(1e-4);
                    b = (b - db).max(1e-4);
                    if da.abs() + db.abs() < 1e-10 {
                        break;
                    }
                }
                Distribution::Beta { a, b }
            }
            "poisson" => Distribution::Poisson { lambda: mean },
            "uniform" => {
                let lo = x.iter().copied().fold(f64::INFINITY, f64::min);
                let hi = x.iter().copied().fold(f64::NEG_INFINITY, f64::max);
                Distribution::Uniform { a: lo, b: hi }
            }
            "rayleigh" => Distribution::Rayleigh { b: (x.iter().map(|v| v * v).sum::<f64>() / (2.0 * nf)).sqrt() },
            "logistic" => Distribution::Logistic { mu: mean, s: (3.0 * var).sqrt() / PI },
            "binomial" => {
                let n_trials = x.iter().copied().fold(0.0, f64::max).round().max(1.0) as u32;
                Distribution::Binomial { n: n_trials, p: (mean / n_trials as f64).clamp(0.0, 1.0) }
            }
            other => return Err(DspError::InvalidArgument(format!("unknown distribution family '{other}'"))),
        };
        Ok(d)
    }

    /// Akaike and Bayesian information criteria for this fit.
    pub fn information_criteria(&self, x: &[f64]) -> (f64, f64) {
        let ll = self.log_likelihood(x);
        let k = self.n_parameters() as f64;
        (2.0 * k - 2.0 * ll, k * (x.len() as f64).ln() - 2.0 * ll)
    }
}

/// Kernel density estimate at `points` (`ksdensity`): Gaussian kernel, Silverman bandwidth unless given.
pub fn ksdensity(x: &[f64], points: &[f64], bandwidth: Option<f64>) -> DspResult<(Vec<f64>, f64)> {
    let n = x.len();
    if n < 2 {
        return Err(DspError::TooShort { needed: 2, got: n });
    }
    let nf = n as f64;
    let mean = x.iter().sum::<f64>() / nf;
    let sd = (x.iter().map(|v| (v - mean).powi(2)).sum::<f64>() / (nf - 1.0)).sqrt();
    let iqr = crate::stats::iqr(x);
    let spread = if iqr > 0.0 { sd.min(iqr / 1.349) } else { sd };
    let h = bandwidth.unwrap_or(0.9 * spread * nf.powf(-0.2)).max(1e-12);
    let norm = nf * h * (2.0 * PI).sqrt();
    if points.is_empty() {
        return Ok((Vec::new(), h));
    }
    // Long inputs: bin the samples on a fine grid (bin width at most h / 20) and evaluate the kernel
    // from the bin centres; the error is below 1e-4 of the peak density. Short inputs: exact sum.
    let (lo, hi) = x.iter().fold((f64::INFINITY, f64::NEG_INFINITY), |(lo, hi), &v| (lo.min(v), hi.max(v)));
    let n_bins = ((hi - lo) / (h / 20.0)).ceil().clamp(1.0, (1u32 << 20) as f64) as usize;
    let use_bins = n * points.len() > 2_000_000 && n > 4 * n_bins && hi > lo;
    let dens: Vec<f64> = if use_bins {
        let width = (hi - lo) / n_bins as f64;
        let mut weights = vec![0.0f64; n_bins];
        for &v in x {
            let b = (((v - lo) / width) as usize).min(n_bins - 1);
            weights[b] += 1.0;
        }
        let centres: Vec<f64> = (0..n_bins).map(|b| lo + (b as f64 + 0.5) * width).collect();
        let reach = (8.0 * h / width).ceil() as i64;
        points
            .iter()
            .map(|&p| {
                let centre_bin = ((p - lo) / width).floor() as i64;
                let first = (centre_bin - reach).clamp(0, n_bins as i64 - 1) as usize;
                let last = (centre_bin + reach).clamp(0, n_bins as i64 - 1) as usize;
                let mut sum = 0.0;
                for b in first..=last {
                    if weights[b] > 0.0 {
                        sum += weights[b] * (-(p - centres[b]).powi(2) / (2.0 * h * h)).exp();
                    }
                }
                sum / norm
            })
            .collect()
    } else {
        points.iter().map(|&p| x.iter().map(|&xi| (-(p - xi).powi(2) / (2.0 * h * h)).exp()).sum::<f64>() / norm).collect()
    };
    Ok((dens, h))
}

/// Default evaluation grid for a density: 100 points over the data range widened by three bandwidths.
pub fn density_grid(x: &[f64], bandwidth: f64, n_points: usize) -> Vec<f64> {
    let lo = x.iter().copied().fold(f64::INFINITY, f64::min) - 3.0 * bandwidth;
    let hi = x.iter().copied().fold(f64::NEG_INFINITY, f64::max) + 3.0 * bandwidth;
    let n = n_points.max(2);
    (0..n).map(|i| lo + (hi - lo) * i as f64 / (n - 1) as f64).collect()
}

/// Bootstrap replicates of a statistic (`bootstrp`) and the percentile confidence interval (`bootci`).
/// Replicates are drawn in parallel; replicate `b` uses its own stream derived from `seed`, so the
/// result is the same whatever the thread count.
pub fn bootstrap(x: &[f64], n_boot: usize, seed: u64, alpha: f64, statistic: &(dyn Fn(&[f64]) -> f64 + Sync)) -> DspResult<(Vec<f64>, (f64, f64))> {
    use rayon::prelude::*;
    let n = x.len();
    if n < 2 {
        return Err(DspError::TooShort { needed: 2, got: n });
    }
    let stats: Vec<f64> = (0..n_boot.max(1) as u64)
        .into_par_iter()
        .map_init(
            || vec![0.0; n],
            |sample, b| {
                let mut rng = Rng::new(seed ^ (b + 1).wrapping_mul(0x9E37_79B9_7F4A_7C15));
                for s in sample.iter_mut() {
                    *s = x[rng.below(n)];
                }
                statistic(sample)
            },
        )
        .collect();
    let lo = crate::stats::percentile(&stats, 100.0 * alpha / 2.0);
    let hi = crate::stats::percentile(&stats, 100.0 * (1.0 - alpha / 2.0));
    Ok((stats, (lo, hi)))
}

/// Above this many samples the jackknife leaves out one of `JACKKNIFE_GROUPS` contiguous groups at
/// a time (the grouped, or delete-d, jackknife) instead of one sample at a time.
pub const JACKKNIFE_MAX_LEAVE_ONE: usize = 2000;
pub const JACKKNIFE_GROUPS: usize = 500;

/// Jackknife estimate of bias and standard error of a statistic. Up to `JACKKNIFE_MAX_LEAVE_ONE`
/// samples this is the classic leave-one-out jackknife; longer inputs use the grouped jackknife
/// with `JACKKNIFE_GROUPS` groups, where the group count takes the place of `n` in the formulas.
/// Returns (bias, standard error, the leave-one-out or leave-one-group-out replicates).
pub fn jackknife(x: &[f64], statistic: &(dyn Fn(&[f64]) -> f64 + Sync)) -> DspResult<(f64, f64, Vec<f64>)> {
    use rayon::prelude::*;
    let n = x.len();
    if n < 3 {
        return Err(DspError::TooShort { needed: 3, got: n });
    }
    let full = statistic(x);
    let groups = if n <= JACKKNIFE_MAX_LEAVE_ONE { n } else { JACKKNIFE_GROUPS };
    let replicates: Vec<f64> = (0..groups)
        .into_par_iter()
        .map(|g| {
            let start = g * n / groups;
            let end = (g + 1) * n / groups;
            let mut sub = Vec::with_capacity(n - (end - start));
            sub.extend_from_slice(&x[..start]);
            sub.extend_from_slice(&x[end..]);
            statistic(&sub)
        })
        .collect();
    let gf = groups as f64;
    let mean = replicates.iter().sum::<f64>() / gf;
    let bias = (gf - 1.0) * (mean - full);
    let se = ((gf - 1.0) / gf * replicates.iter().map(|v| (v - mean).powi(2)).sum::<f64>()).sqrt();
    Ok((bias, se, replicates))
}

/// Multivariate normal samples (`mvnrnd`): rows are observations.
pub fn mvnrnd(mu: &[f64], cov: &crate::linalg::Mat, n: usize, seed: u64) -> DspResult<Vec<Vec<f64>>> {
    let d = mu.len();
    if cov.rows != d || cov.cols != d {
        return Err(DspError::InvalidArgument("mvnrnd needs a d × d covariance".into()));
    }
    let l = crate::matrix::cholesky(cov)?;
    let mut rng = Rng::new(seed);
    Ok((0..n)
        .map(|_| {
            let z: Vec<f64> = (0..d).map(|_| rng.normal()).collect();
            (0..d).map(|i| mu[i] + (0..=i).map(|k| l.get(i, k) * z[k]).sum::<f64>()).collect()
        })
        .collect())
}

/// Points for a quantile–quantile plot against a distribution (`qqplot`, `probplot`): returns
/// (theoretical quantiles, sorted data). Plotting positions are (i − 0.5)/n.
pub fn qq_points(x: &[f64], reference: &Distribution) -> (Vec<f64>, Vec<f64>) {
    let mut sorted = x.to_vec();
    sorted.sort_by(|a, b| a.by_value(b));
    let n = sorted.len() as f64;
    let theoretical: Vec<f64> = (0..sorted.len()).map(|i| reference.icdf((i as f64 + 0.5) / n)).collect();
    (theoretical, sorted)
}

/// Central moment of order k (`moment`).
pub fn moment(x: &[f64], k: u32) -> f64 {
    let n = x.len() as f64;
    let m = x.iter().sum::<f64>() / n;
    x.iter().map(|v| (v - m).powi(k as i32)).sum::<f64>() / n
}

pub fn geomean(x: &[f64]) -> f64 {
    if x.iter().any(|v| *v <= 0.0) {
        return f64::NAN;
    }
    (x.iter().map(|v| v.ln()).sum::<f64>() / x.len() as f64).exp()
}

pub fn harmmean(x: &[f64]) -> f64 {
    x.len() as f64 / x.iter().map(|v| 1.0 / v).sum::<f64>()
}

/// Mean after discarding `percent` % of the data (half from each end).
pub fn trimmean(x: &[f64], percent: f64) -> f64 {
    let mut s = x.to_vec();
    s.sort_by(|a, b| a.by_value(b));
    let n = s.len();
    let k = ((n as f64 * percent / 200.0).round() as usize).min(n / 2);
    let kept = &s[k..n - k];
    if kept.is_empty() { f64::NAN } else { kept.iter().sum::<f64>() / kept.len() as f64 }
}

/// Most frequent value (`mode`); ties resolve to the smallest value.
pub fn mode(x: &[f64]) -> f64 {
    let mut s = x.to_vec();
    s.sort_by(|a, b| a.by_value(b));
    let mut best = (f64::NAN, 0usize);
    let mut i = 0;
    while i < s.len() {
        let mut j = i;
        while j < s.len() && s[j] == s[i] {
            j += 1;
        }
        if j - i > best.1 {
            best = (s[i], j - i);
        }
        i = j;
    }
    best.0
}

/// Unique values with counts and percentages (`tabulate`).
pub fn tabulate(x: &[f64]) -> Vec<(f64, usize, f64)> {
    let mut s = x.to_vec();
    s.sort_by(|a, b| a.by_value(b));
    let mut out = Vec::new();
    let mut i = 0;
    while i < s.len() {
        let mut j = i;
        while j < s.len() && s[j] == s[i] {
            j += 1;
        }
        out.push((s[i], j - i, 100.0 * (j - i) as f64 / x.len() as f64));
        i = j;
    }
    out
}

/// Automatic bin count (`histcounts` BinMethod): "auto" (Scott), "scott", "fd", "sturges", "sqrt".
pub fn bin_count(x: &[f64], method: &str) -> usize {
    let n = x.len().max(1) as f64;
    let lo = x.iter().copied().fold(f64::INFINITY, f64::min);
    let hi = x.iter().copied().fold(f64::NEG_INFINITY, f64::max);
    let range = (hi - lo).max(1e-300);
    let width = match method.trim().to_ascii_lowercase().as_str() {
        "sturges" => return ((n.log2()).ceil() as usize + 1).max(1),
        "sqrt" => return (n.sqrt().ceil() as usize).max(1),
        "fd" | "freedman" => 2.0 * crate::stats::iqr(x) * n.powf(-1.0 / 3.0),
        _ => 3.5 * crate::stats::std(x, 1) * n.powf(-1.0 / 3.0),
    };
    if width > 0.0 { ((range / width).ceil() as usize).clamp(1, 1000) } else { 10 }
}

/// Histogram counts with the bin edges (`histcounts`), optionally normalised: "count", "probability", "pdf".
pub fn histcounts(x: &[f64], bins: usize, normalization: &str) -> (Vec<f64>, Vec<f64>) {
    let (edges, counts) = crate::stats::histogram(x, bins.max(1), None);
    let n = x.len().max(1) as f64;
    let width = if edges.len() > 1 { edges[1] - edges[0] } else { 1.0 };
    let values: Vec<f64> = counts
        .iter()
        .map(|&c| match normalization.trim().to_ascii_lowercase().as_str() {
            "probability" => c as f64 / n,
            "pdf" => c as f64 / (n * width),
            _ => c as f64,
        })
        .collect();
    (edges, values)
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn pdf_cdf_icdf_consistency() {
        let dists = [
            Distribution::Normal { mu: 1.0, sigma: 2.0 },
            Distribution::Lognormal { mu: 0.2, sigma: 0.5 },
            Distribution::Exponential { mu: 3.0 },
            Distribution::Gamma { a: 2.5, b: 1.5 },
            Distribution::Weibull { a: 2.0, b: 1.5 },
            Distribution::Beta { a: 2.0, b: 3.0 },
            Distribution::Uniform { a: -1.0, b: 3.0 },
            Distribution::Rayleigh { b: 1.3 },
            Distribution::Logistic { mu: 0.5, s: 0.8 },
        ];
        for d in dists {
            for p in [0.05, 0.3, 0.5, 0.8, 0.95] {
                let x = d.icdf(p);
                let back = d.cdf(x);
                assert!((back - p).abs() < 1e-6, "{d:?} p={p} x={x} cdf={back}");
                // numerical derivative of the cdf ≈ pdf
                let h = 1e-5 * (1.0 + x.abs());
                let num = (d.cdf(x + h) - d.cdf(x - h)) / (2.0 * h);
                assert!((num - d.pdf(x)).abs() < 1e-3 * (1.0 + d.pdf(x)), "{d:?} pdf {} vs {}", d.pdf(x), num);
            }
        }
        let p = Distribution::Poisson { lambda: 3.0 };
        let total: f64 = (0..40).map(|k| p.pdf(k as f64)).sum();
        assert!((total - 1.0).abs() < 1e-9);
        assert!((p.cdf(4.0) - (0..=4).map(|k| p.pdf(k as f64)).sum::<f64>()).abs() < 1e-9);
        let b = Distribution::Binomial { n: 10, p: 0.3 };
        assert!((b.cdf(3.0) - (0..=3).map(|k| b.pdf(k as f64)).sum::<f64>()).abs() < 1e-9);
    }

    #[test]
    fn fits_recover_parameters() {
        let mut rng = Rng::new(3);
        let g = Distribution::Gamma { a: 3.0, b: 2.0 };
        let x = g.random(&mut rng, 4000);
        let f = Distribution::fit("gamma", &x).unwrap();
        if let Distribution::Gamma { a, b } = f {
            assert!((a - 3.0).abs() < 0.3 && (b - 2.0).abs() < 0.3, "{f:?}");
        }
        let w = Distribution::Weibull { a: 2.0, b: 1.5 };
        let x = w.random(&mut rng, 4000);
        let f = Distribution::fit("weibull", &x).unwrap();
        if let Distribution::Weibull { a, b } = f {
            assert!((a - 2.0).abs() < 0.1 && (b - 1.5).abs() < 0.1, "{f:?}");
        }
        let be = Distribution::Beta { a: 2.0, b: 5.0 };
        let x = be.random(&mut rng, 4000);
        let f = Distribution::fit("beta", &x).unwrap();
        if let Distribution::Beta { a, b } = f {
            assert!((a - 2.0).abs() < 0.3 && (b - 5.0).abs() < 0.6, "{f:?}");
        }
        let n = Distribution::Normal { mu: 1.0, sigma: 2.0 };
        let x = n.random(&mut rng, 4000);
        let f = Distribution::fit("normal", &x).unwrap();
        if let Distribution::Normal { mu, sigma } = f {
            assert!((mu - 1.0).abs() < 0.1 && (sigma - 2.0).abs() < 0.1);
        }
        let (aic, bic) = f.information_criteria(&x);
        assert!(bic > aic);
    }

    #[test]
    fn density_bootstrap_jackknife() {
        let mut rng = Rng::new(9);
        let x = Distribution::Normal { mu: 0.0, sigma: 1.0 }.random(&mut rng, 500);
        let (dens, h) = ksdensity(&x, &[0.0, 1.0, 2.0], None).unwrap();
        assert!(h > 0.1 && h < 0.6);
        assert!((dens[0] - 0.399).abs() < 0.08 && dens[0] > dens[1] && dens[1] > dens[2]);
        let mean = |v: &[f64]| v.iter().sum::<f64>() / v.len() as f64;
        // binned kernel density on a long input agrees with the exact sum
        let mut state = 7u64;
        let long: Vec<f64> = (0..60_000)
            .map(|_| {
                state = state.wrapping_mul(6364136223846793005).wrapping_add(1442695040888963407);
                let u = (state >> 11) as f64 / (1u64 << 53) as f64;
                state = state.wrapping_mul(6364136223846793005).wrapping_add(1442695040888963407);
                let v = (state >> 11) as f64 / (1u64 << 53) as f64;
                (-2.0 * u.max(1e-12).ln()).sqrt() * (2.0 * PI * v).cos()
            })
            .collect();
        let grid: Vec<f64> = (0..100).map(|i| -4.0 + 8.0 * i as f64 / 99.0).collect();
        let (binned, h) = ksdensity(&long, &grid, None).unwrap();
        let exact: Vec<f64> = grid
            .iter()
            .map(|&p| long.iter().map(|&xi| (-(p - xi).powi(2) / (2.0 * h * h)).exp()).sum::<f64>() / (60_000.0 * h * (2.0 * PI).sqrt()))
            .collect();
        let worst = binned.iter().zip(&exact).map(|(a, b)| (a - b).abs()).fold(0.0, f64::max);
        assert!(worst < 1e-4, "binned kernel density differs by {worst}");
        let (stats, (lo, hi)) = bootstrap(&x, 500, 1, 0.05, &mean).unwrap();
        assert_eq!(stats.len(), 500);
        assert!(lo < 0.0 && hi > 0.0 && hi - lo < 0.3, "{lo} {hi}");
        let (bias, se, _) = jackknife(&x, &mean).unwrap();
        assert!(bias.abs() < 1e-9 && (se - 1.0 / 500f64.sqrt()).abs() < 0.01);
        // grouped jackknife on a long input: the mean is unbiased and its standard error is sd / sqrt(n)
        let mut state = 99u64;
        let long: Vec<f64> = (0..20_000)
            .map(|_| {
                state = state.wrapping_mul(6364136223846793005).wrapping_add(1442695040888963407);
                (state >> 11) as f64 / (1u64 << 53) as f64
            })
            .collect();
        let (bias_long, se_long, replicates) = jackknife(&long, &mean).unwrap();
        assert_eq!(replicates.len(), JACKKNIFE_GROUPS);
        let sd = crate::stats::std(&long, 1);
        assert!(bias_long.abs() < 1e-9, "{bias_long}");
        assert!((se_long - sd / 20_000f64.sqrt()).abs() < 0.2 * sd / 20_000f64.sqrt(), "{se_long} vs {}", sd / 20_000f64.sqrt());
        let cov = crate::linalg::Mat::from_rows(&[vec![1.0, 0.5], vec![0.5, 2.0]]);
        let samples = mvnrnd(&[0.0, 1.0], &cov, 2000, 4).unwrap();
        let m1 = samples.iter().map(|r| r[1]).sum::<f64>() / 2000.0;
        assert!((m1 - 1.0).abs() < 0.1);
        assert_eq!(bin_count(&x, "sturges"), 10);
        assert!((trimmean(&[1.0, 2.0, 3.0, 4.0, 100.0], 40.0) - 3.0).abs() < 1e-12);
        assert_eq!(mode(&[1.0, 2.0, 2.0, 3.0, 3.0, 3.0]), 3.0);
        assert!((geomean(&[1.0, 4.0]) - 2.0).abs() < 1e-12 && (harmmean(&[1.0, 4.0]) - 1.6).abs() < 1e-12);
        assert!((digamma(1.0) + 0.5772156649).abs() < 1e-8);
    }
}
