//! Curve fitting: polynomial least squares and Levenberg–Marquardt nonlinear least squares for the
//! MATLAB Curve Fitting Toolbox library (exp1/exp2, gauss1–8, sin1–8, power1/power2, rational,
//! Weibull, fourier1–8, logistic) and for any user expression with parameters `p0 … p9`
//! (`expr.rs`), with robust weighting (LAR, bisquare), parameter bounds, confidence bounds and
//! goodness-of-fit statistics.

use crate::ByValue;
use crate::expr::{Env, Expr};
use crate::linalg::{Mat, solve};
use crate::smooth::{polyfit, polyval};
use crate::spectral::{rfft, rfftfreq};
use crate::{DspError, DspResult};
use serde::{Deserialize, Serialize};
use std::f64::consts::PI;

#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
#[serde(rename_all = "snake_case")]
pub enum Model {
    /// y = Σ c_k t^k
    Polynomial { degree: usize },
    /// y = a·exp(b·t) + c
    Exponential,
    /// y = a·exp(b·t) + c·exp(d·t)  (MATLAB `exp2`)
    Exponential2,
    /// y = a·exp(−(t−μ)²/(2σ²)) + c
    Gaussian,
    /// y = Σ_k a_k·exp(−((t − b_k)/c_k)²)  (MATLAB `gaussN`)
    GaussianSum { n: usize },
    /// y = a·sin(2π f t + φ) + c
    Sine,
    /// y = Σ_k a_k·sin(b_k t + c_k)  (MATLAB `sinN`)
    SineSum { n: usize },
    /// y = a·t^b  (MATLAB `power1`)
    Power1,
    /// y = a·t^b + c  (MATLAB `power2`)
    Power,
    /// y = (p_1 t^m + … + p_{m+1}) / (t^n + q_1 t^{n−1} + … + q_n)  (MATLAB `ratMN`)
    Rational { num_degree: usize, den_degree: usize },
    /// y = a·b·t^(b−1)·exp(−a·t^b)  (MATLAB `weibull`)
    Weibull,
    /// y = a0 + Σ_k a_k cos(k w t) + b_k sin(k w t)  (MATLAB `fourierN`)
    Fourier { n: usize },
    /// y = L / (1 + exp(−k (t − t0))) + c
    Logistic,
    /// Any expression in `t` with parameters p0..p9.
    Custom { expression: String, n_params: usize },
}

impl Model {
    /// Library names: polynomial/polyN, exp1, exp2, gauss1–8, sin1–8, power1, power2, ratMN,
    /// weibull, fourier1–8, logistic.
    pub fn parse(name: &str, degree: usize) -> Option<Model> {
        let name = name.trim().to_ascii_lowercase();
        let number = |prefix: &str| -> Option<usize> { name.strip_prefix(prefix).and_then(|t| t.parse::<usize>().ok()) };
        match name.as_str() {
            "polynomial" | "poly" | "linear" => return Some(Model::Polynomial { degree }),
            "exponential" | "exp" | "exp1" => return Some(Model::Exponential),
            "exp2" | "exponential2" => return Some(Model::Exponential2),
            "gaussian" | "gauss" => return Some(Model::Gaussian),
            "sine" | "sin" | "sinusoid" => return Some(Model::Sine),
            "power" | "power_law" | "power2" => return Some(Model::Power),
            "power1" => return Some(Model::Power1),
            "logistic" | "sigmoid" => return Some(Model::Logistic),
            "weibull" => return Some(Model::Weibull),
            "rational" => return Some(Model::Rational { num_degree: degree.max(1), den_degree: degree.max(1) }),
            _ => {}
        }
        if let Some(n) = number("poly") {
            return Some(Model::Polynomial { degree: n });
        }
        if let Some(n) = number("gauss") {
            return (1..=8).contains(&n).then_some(Model::GaussianSum { n });
        }
        if let Some(n) = number("sin") {
            return (1..=8).contains(&n).then_some(Model::SineSum { n });
        }
        if let Some(n) = number("fourier") {
            return (1..=8).contains(&n).then_some(Model::Fourier { n });
        }
        if let Some(rest) = name.strip_prefix("rat") {
            let digits: Vec<usize> = rest.chars().filter_map(|c| c.to_digit(10).map(|d| d as usize)).collect();
            if digits.len() == 2 {
                return Some(Model::Rational { num_degree: digits[0], den_degree: digits[1] });
            }
        }
        None
    }

    /// Names accepted by `parse`, for help texts and menus.
    pub const LIBRARY: [&'static str; 20] = [
        "polynomial",
        "exp1",
        "exp2",
        "gauss1",
        "gauss2",
        "gauss3",
        "sin1",
        "sin2",
        "sin3",
        "power1",
        "power2",
        "rat11",
        "rat21",
        "rat22",
        "weibull",
        "fourier1",
        "fourier2",
        "fourier3",
        "logistic",
        "custom",
    ];

    pub fn param_names(&self) -> Vec<String> {
        match self {
            Model::Polynomial { degree } => (0..=*degree).map(|k| format!("c{k}")).collect(),
            Model::Exponential => vec!["a".into(), "b".into(), "c".into()],
            Model::Exponential2 => vec!["a".into(), "b".into(), "c".into(), "d".into()],
            Model::Gaussian => vec!["a".into(), "mu".into(), "sigma".into(), "c".into()],
            Model::GaussianSum { n } => (1..=*n).flat_map(|k| [format!("a{k}"), format!("b{k}"), format!("c{k}")]).collect(),
            Model::Sine => vec!["a".into(), "f".into(), "phi".into(), "c".into()],
            Model::SineSum { n } => (1..=*n).flat_map(|k| [format!("a{k}"), format!("b{k}"), format!("c{k}")]).collect(),
            Model::Power1 => vec!["a".into(), "b".into()],
            Model::Power => vec!["a".into(), "b".into(), "c".into()],
            Model::Rational { num_degree, den_degree } => {
                (1..=num_degree + 1).map(|k| format!("p{k}")).chain((1..=*den_degree).map(|k| format!("q{k}"))).collect()
            }
            Model::Weibull => vec!["a".into(), "b".into()],
            Model::Fourier { n } => {
                let mut v = vec!["a0".to_string()];
                for k in 1..=*n {
                    v.push(format!("a{k}"));
                    v.push(format!("b{k}"));
                }
                v.push("w".into());
                v
            }
            Model::Logistic => vec!["L".into(), "k".into(), "t0".into(), "c".into()],
            Model::Custom { n_params, .. } => (0..*n_params).map(|k| format!("p{k}")).collect(),
        }
    }

    pub fn formula(&self) -> String {
        match self {
            Model::Polynomial { degree } => format!("y = c0 + c1·t + … + c{degree}·t^{degree}"),
            Model::Exponential => "y = a·exp(b·t) + c".into(),
            Model::Exponential2 => "y = a·exp(b·t) + c·exp(d·t)".into(),
            Model::Gaussian => "y = a·exp(−(t−mu)²/(2·sigma²)) + c".into(),
            Model::GaussianSum { n } => format!("y = Σ_{{k=1..{n}}} a_k·exp(−((t−b_k)/c_k)²)"),
            Model::Sine => "y = a·sin(2π·f·t + phi) + c".into(),
            Model::SineSum { n } => format!("y = Σ_{{k=1..{n}}} a_k·sin(b_k·t + c_k)"),
            Model::Power1 => "y = a·t^b".into(),
            Model::Power => "y = a·t^b + c".into(),
            Model::Rational { num_degree, den_degree } => format!(
                "y = (p1·t^{num_degree} + … + p{}) / (t^{den_degree} + q1·t^{} + … + q{den_degree})",
                num_degree + 1,
                den_degree.saturating_sub(1)
            ),
            Model::Weibull => "y = a·b·t^(b−1)·exp(−a·t^b)".into(),
            Model::Fourier { n } => format!("y = a0 + Σ_{{k=1..{n}}} a_k·cos(k·w·t) + b_k·sin(k·w·t)"),
            Model::Logistic => "y = L/(1 + exp(−k·(t − t0))) + c".into(),
            Model::Custom { expression, .. } => format!("y = {expression}"),
        }
    }

    fn is_linear(&self) -> bool {
        matches!(self, Model::Polynomial { .. })
    }
}

/// Robust weighting scheme (MATLAB `Robust` option).
#[derive(Debug, Clone, Copy, PartialEq, Eq, Serialize, Deserialize, Default)]
#[serde(rename_all = "snake_case")]
pub enum Robust {
    #[default]
    Off,
    /// Least absolute residuals.
    Lar,
    /// Tukey bisquare weights (tuning 4.685).
    Bisquare,
}

impl Robust {
    pub fn parse(s: &str) -> Option<Robust> {
        match s.trim().to_ascii_lowercase().as_str() {
            "off" | "none" | "" => Some(Robust::Off),
            "lar" => Some(Robust::Lar),
            "bisquare" => Some(Robust::Bisquare),
            _ => None,
        }
    }
}

#[derive(Debug, Clone, PartialEq, Serialize, Deserialize, Default)]
pub struct FitOptions {
    pub initial: Option<Vec<f64>>,
    pub lower: Option<Vec<f64>>,
    pub upper: Option<Vec<f64>>,
    pub robust: Robust,
    pub max_iter: usize,
    /// Confidence level for the bounds (0.95).
    pub confidence: f64,
}

impl FitOptions {
    pub fn new() -> FitOptions {
        FitOptions { initial: None, lower: None, upper: None, robust: Robust::Off, max_iter: 200, confidence: 0.95 }
    }
}

#[derive(Debug, Clone, PartialEq, Serialize, Deserialize, Default)]
pub struct FitResult {
    pub params: Vec<f64>,
    pub param_names: Vec<String>,
    pub fitted: Vec<f64>,
    pub residuals: Vec<f64>,
    pub r_squared: f64,
    pub rmse: f64,
    pub n_iter: usize,
    pub converged: bool,
    pub formula: String,
    #[serde(default)]
    pub sse: f64,
    #[serde(default)]
    pub adjusted_r_squared: f64,
    #[serde(default)]
    pub dfe: f64,
    #[serde(default)]
    pub standard_errors: Vec<f64>,
    /// Confidence bounds of each parameter.
    #[serde(default)]
    pub confidence_intervals: Vec<(f64, f64)>,
    /// Bounds of the fitted curve (mean response) at every data point.
    #[serde(default)]
    pub fitted_bounds: Vec<(f64, f64)>,
    /// Bounds for a new observation at every data point.
    #[serde(default)]
    pub prediction_bounds: Vec<(f64, f64)>,
    /// Robust weights (all ones when robust fitting is off).
    #[serde(default)]
    pub weights: Vec<f64>,
}

struct ModelFn<'a> {
    model: &'a Model,
    expr: Option<Expr>,
}

impl ModelFn<'_> {
    fn eval(&self, p: &[f64], t: f64) -> f64 {
        match self.model {
            Model::Polynomial { .. } => {
                let mut acc = 0.0;
                for c in p.iter().rev() {
                    acc = acc * t + c;
                }
                acc
            }
            Model::Exponential => p[0] * (p[1] * t).exp() + p[2],
            Model::Exponential2 => p[0] * (p[1] * t).exp() + p[2] * (p[3] * t).exp(),
            Model::Gaussian => p[0] * (-(t - p[1]).powi(2) / (2.0 * p[2] * p[2])).exp() + p[3],
            Model::GaussianSum { n } => (0..*n).map(|k| p[3 * k] * (-((t - p[3 * k + 1]) / p[3 * k + 2]).powi(2)).exp()).sum(),
            Model::Sine => p[0] * (2.0 * PI * p[1] * t + p[2]).sin() + p[3],
            Model::SineSum { n } => (0..*n).map(|k| p[3 * k] * (p[3 * k + 1] * t + p[3 * k + 2]).sin()).sum(),
            Model::Power1 => p[0] * t.abs().powf(p[1]),
            Model::Power => p[0] * t.abs().powf(p[1]) + p[2],
            Model::Rational { num_degree, den_degree } => {
                let num = p[..=*num_degree].iter().fold(0.0, |acc, c| acc * t + c);
                let den = std::iter::once(&1.0).chain(p[num_degree + 1..num_degree + 1 + den_degree].iter()).fold(0.0, |acc, c| acc * t + c);
                num / den
            }
            Model::Weibull => {
                if t <= 0.0 {
                    0.0
                } else {
                    p[0] * p[1] * t.powf(p[1] - 1.0) * (-p[0] * t.powf(p[1])).exp()
                }
            }
            Model::Fourier { n } => {
                let w = p[2 * n + 1];
                p[0] + (1..=*n).map(|k| p[2 * k - 1] * (k as f64 * w * t).cos() + p[2 * k] * (k as f64 * w * t).sin()).sum::<f64>()
            }
            Model::Logistic => p[0] / (1.0 + (-p[1] * (t - p[2])).exp()) + p[3],
            Model::Custom { .. } => {
                let mut env = Env::new();
                env.insert("t", t);
                let names = ["p0", "p1", "p2", "p3", "p4", "p5", "p6", "p7", "p8", "p9"];
                for (i, v) in p.iter().enumerate().take(10) {
                    env.insert(names[i], *v);
                }
                self.expr.as_ref().and_then(|e| e.eval(&env).ok()).unwrap_or(f64::NAN)
            }
        }
    }
}

/// Dominant spectral peaks of `y` on the grid `t`: (frequency Hz, amplitude, phase), strongest first.
fn spectral_peaks(t: &[f64], y: &[f64], count: usize) -> Vec<(f64, f64, f64)> {
    let n = t.len();
    let ymean = y.iter().sum::<f64>() / n as f64;
    let detr: Vec<f64> = y.iter().map(|v| v - ymean).collect();
    let spec = rfft(&detr);
    let dt = if n > 1 { (t[n - 1] - t[0]) / (n as f64 - 1.0) } else { 1.0 };
    let freqs = rfftfreq(n, 1.0 / dt);
    let mags: Vec<f64> = spec.iter().map(|c| c.norm()).collect();
    let mut peaks: Vec<(usize, f64)> =
        (1..mags.len().saturating_sub(1)).filter(|&k| mags[k] >= mags[k - 1] && mags[k] >= mags[k + 1]).map(|k| (k, mags[k])).collect();
    peaks.sort_by(|a, b| b.1.by_value(&a.1));
    let mut out: Vec<(f64, f64, f64)> =
        peaks.iter().take(count).map(|&(k, m)| (freqs[k], 2.0 * m / n as f64, spec[k].im.atan2(spec[k].re) + PI / 2.0)).collect();
    while out.len() < count {
        let k = out.len() + 1;
        out.push((
            k as f64 / (t[n - 1] - t[0]).max(1e-9),
            (y.iter().copied().fold(f64::NEG_INFINITY, f64::max) - y.iter().copied().fold(f64::INFINITY, f64::min)) / 4.0,
            0.0,
        ));
    }
    out
}

fn initial_guess(model: &Model, t: &[f64], y: &[f64]) -> Vec<f64> {
    let n = t.len();
    let ymin = y.iter().copied().fold(f64::INFINITY, f64::min);
    let ymax = y.iter().copied().fold(f64::NEG_INFINITY, f64::max);
    let ymean = y.iter().sum::<f64>() / n as f64;
    let tmin = t[0];
    let tmax = t[n - 1];
    let span = (tmax - tmin).max(1e-9);
    match model {
        Model::Polynomial { degree } => polyfit(t, y, *degree),
        Model::Exponential => {
            let c = ymin - 0.05 * (ymax - ymin).abs() - 1e-12;
            let logs: Vec<f64> = y.iter().map(|v| (v - c).max(1e-12).ln()).collect();
            let coef = polyfit(t, &logs, 1);
            vec![coef[0].exp(), coef[1], c]
        }
        Model::Exponential2 => {
            let single = initial_guess(&Model::Exponential, t, y);
            vec![single[0] * 0.7, single[1], single[0] * 0.3 + single[2].abs() * 0.1, single[1] * 0.2]
        }
        Model::Gaussian => {
            let (imax, _) = y.iter().enumerate().fold((0, f64::NEG_INFINITY), |acc, (i, v)| if *v > acc.1 { (i, *v) } else { acc });
            vec![ymax - ymin, t[imax], span / 6.0, ymin]
        }
        Model::GaussianSum { n: count } => {
            // the `count` largest local maxima separated by at least span/(4 count)
            let smooth = crate::smooth::moving_average(y, (n / 20).max(1));
            let mut candidates: Vec<(usize, f64)> =
                (1..n.saturating_sub(1)).filter(|&i| smooth[i] >= smooth[i - 1] && smooth[i] >= smooth[i + 1]).map(|i| (i, smooth[i])).collect();
            candidates.sort_by(|a, b| b.1.by_value(&a.1));
            let min_sep = span / (4.0 * *count as f64);
            let mut chosen: Vec<usize> = Vec::new();
            for (i, _) in candidates {
                if chosen.iter().all(|&j| (t[i] - t[j]).abs() >= min_sep) {
                    chosen.push(i);
                }
                if chosen.len() == *count {
                    break;
                }
            }
            let mut p = Vec::new();
            for k in 0..*count {
                let (centre, amp) = match chosen.get(k) {
                    Some(&i) => (t[i], y[i] - ymin.min(0.0)),
                    None => (tmin + span * (k as f64 + 0.5) / *count as f64, (ymax - ymin) / 2.0),
                };
                p.extend([amp.max(1e-6), centre, span / (4.0 * *count as f64)]);
            }
            p
        }
        Model::Sine => {
            let peak = spectral_peaks(t, y, 1)[0];
            vec![peak.1.max(1e-9), peak.0, peak.2, ymean]
        }
        Model::SineSum { n: count } => spectral_peaks(t, y, *count).into_iter().flat_map(|(f, a, ph)| [a, 2.0 * PI * f, ph]).collect(),
        Model::Power1 => {
            let pairs: Vec<(f64, f64)> = t.iter().zip(y).filter(|(tt, v)| **tt > 0.0 && **v > 0.0).map(|(tt, v)| (tt.ln(), v.ln())).collect();
            if pairs.len() >= 2 {
                let lt: Vec<f64> = pairs.iter().map(|p| p.0).collect();
                let ly: Vec<f64> = pairs.iter().map(|p| p.1).collect();
                let coef = polyfit(&lt, &ly, 1);
                vec![coef[0].exp(), coef[1]]
            } else {
                vec![1.0, 1.0]
            }
        }
        Model::Power => {
            let c = ymin - 1e-9;
            let pairs: Vec<(f64, f64)> = t.iter().zip(y).filter(|(tt, _)| **tt > 0.0).map(|(tt, v)| (tt.ln(), (v - c).max(1e-12).ln())).collect();
            if pairs.len() >= 2 {
                let lt: Vec<f64> = pairs.iter().map(|p| p.0).collect();
                let ly: Vec<f64> = pairs.iter().map(|p| p.1).collect();
                let coef = polyfit(&lt, &ly, 1);
                vec![coef[0].exp(), coef[1], c]
            } else {
                vec![1.0, 1.0, 0.0]
            }
        }
        Model::Rational { num_degree, den_degree } => {
            // linearised least squares: Σ p_j t^(m−j) − y Σ q_k t^(n−k) = y t^n
            let m = *num_degree;
            let d = *den_degree;
            let cols = m + 1 + d;
            let mut a = Mat::zeros(n, cols);
            let mut rhs = vec![0.0; n];
            for i in 0..n {
                for j in 0..=m {
                    a.set(i, j, t[i].powi((m - j) as i32));
                }
                for k in 1..=d {
                    a.set(i, m + k, -y[i] * t[i].powi((d - k) as i32));
                }
                rhs[i] = y[i] * t[i].powi(d as i32);
            }
            crate::linalg::lstsq(&a, &rhs).unwrap_or_else(|_| vec![1.0; cols])
        }
        Model::Weibull => {
            let tm = t.iter().filter(|v| **v > 0.0).sum::<f64>() / n.max(1) as f64;
            vec![1.0 / tm.max(1e-9), 1.5]
        }
        Model::Fourier { n: count } => {
            let peak = spectral_peaks(t, y, 1)[0];
            let w = 2.0 * PI * peak.0;
            // linear least squares for the coefficients at this w
            let cols = 2 * count + 1;
            let mut a = Mat::zeros(n, cols);
            for i in 0..n {
                a.set(i, 0, 1.0);
                for k in 1..=*count {
                    a.set(i, 2 * k - 1, (k as f64 * w * t[i]).cos());
                    a.set(i, 2 * k, (k as f64 * w * t[i]).sin());
                }
            }
            let mut p = crate::linalg::lstsq(&a, y).unwrap_or_else(|_| vec![0.0; cols]);
            p.push(w);
            p
        }
        Model::Logistic => vec![ymax - ymin, 4.0 / span, 0.5 * (tmin + tmax), ymin],
        Model::Custom { n_params, .. } => vec![1.0; *n_params],
    }
}

fn clamp_params(p: &mut [f64], lower: Option<&Vec<f64>>, upper: Option<&Vec<f64>>) {
    if let Some(lo) = lower {
        for (v, l) in p.iter_mut().zip(lo) {
            if *v < *l {
                *v = *l;
            }
        }
    }
    if let Some(hi) = upper {
        for (v, h) in p.iter_mut().zip(hi) {
            if *v > *h {
                *v = *h;
            }
        }
    }
}

/// Weighted Levenberg–Marquardt on residuals √w·(f(p, t) − y). Returns (params, iterations, converged).
fn levenberg_marquardt(
    f: &ModelFn,
    t: &[f64],
    y: &[f64],
    w: &[f64],
    p0: Vec<f64>,
    max_iter: usize,
    lower: Option<&Vec<f64>>,
    upper: Option<&Vec<f64>>,
) -> (Vec<f64>, usize, bool) {
    let n = t.len();
    let np = p0.len();
    let sw: Vec<f64> = w.iter().map(|v| v.max(0.0).sqrt()).collect();
    let residual = |p: &[f64]| -> Vec<f64> { (0..n).map(|i| sw[i] * (f.eval(p, t[i]) - y[i])).collect() };
    let sse = |r: &[f64]| -> f64 { r.iter().map(|v| v * v).sum() };
    let mut p = p0;
    clamp_params(&mut p, lower, upper);
    let mut r = residual(&p);
    let mut cost = sse(&r);
    let mut lambda = 1e-3;
    let mut converged = false;
    let mut n_iter = 0;
    for it in 0..max_iter {
        n_iter = it + 1;
        let mut jac = Mat::zeros(n, np);
        for j in 0..np {
            let h = 1e-6 * p[j].abs().max(1e-3);
            let mut pp = p.clone();
            pp[j] += h;
            let mut pm = p.clone();
            pm[j] -= h;
            let rp = residual(&pp);
            let rm = residual(&pm);
            for i in 0..n {
                jac.set(i, j, (rp[i] - rm[i]) / (2.0 * h));
            }
        }
        let mut jtj = Mat::zeros(np, np);
        let mut jtr = vec![0.0; np];
        for a in 0..np {
            for b in 0..np {
                let mut s = 0.0;
                for i in 0..n {
                    s += jac.get(i, a) * jac.get(i, b);
                }
                jtj.set(a, b, s);
            }
            jtr[a] = -(0..n).map(|i| jac.get(i, a) * r[i]).sum::<f64>();
        }
        let mut improved = false;
        for _ in 0..12 {
            let mut m = jtj.clone();
            for a in 0..np {
                m.set(a, a, m.get(a, a) * (1.0 + lambda) + 1e-12);
            }
            let delta = match solve(&m, &jtr) {
                Ok(d) => d,
                Err(_) => {
                    lambda *= 10.0;
                    continue;
                }
            };
            let mut cand: Vec<f64> = p.iter().zip(&delta).map(|(a, d)| a + d).collect();
            clamp_params(&mut cand, lower, upper);
            let rc = residual(&cand);
            let cc = sse(&rc);
            if cc.is_finite() && cc < cost {
                let rel = (cost - cc) / cost.max(1e-300);
                let step = cand.iter().zip(&p).map(|(a, b)| (a - b).abs()).fold(0.0, f64::max);
                p = cand;
                r = rc;
                cost = cc;
                lambda = (lambda / 10.0).max(1e-12);
                improved = true;
                if rel < 1e-12 || step < 1e-10 {
                    converged = true;
                }
                break;
            } else {
                lambda *= 10.0;
            }
        }
        if converged || !improved {
            converged = converged || (!improved && cost.is_finite());
            break;
        }
    }
    (p, n_iter, converged)
}

/// Fit `model` to `(t, y)` by Levenberg–Marquardt with a numeric Jacobian. `initial` overrides
/// the automatic starting values when given.
pub fn fit(model: &Model, t: &[f64], y: &[f64], initial: Option<&[f64]>, max_iter: usize) -> DspResult<FitResult> {
    let mut options = FitOptions::new();
    options.initial = initial.map(|v| v.to_vec());
    options.max_iter = max_iter;
    fit_with(model, t, y, &options)
}

/// Fit with robust weighting, bounds and confidence bounds (`fit` with `fitoptions`).
pub fn fit_with(model: &Model, t: &[f64], y: &[f64], options: &FitOptions) -> DspResult<FitResult> {
    let n = t.len().min(y.len());
    let names = model.param_names();
    let np = names.len();
    if n < np + 1 {
        return Err(DspError::TooShort { needed: np + 1, got: n });
    }
    let t = &t[..n];
    let y = &y[..n];
    let expr = match model {
        Model::Custom { expression, .. } => Some(crate::expr::parse(expression)?),
        _ => None,
    };
    let f = ModelFn { model, expr };
    let mut p = options.initial.clone().unwrap_or_else(|| initial_guess(model, t, y));
    p.resize(np, 1.0);
    let max_iter = options.max_iter.max(1);
    let mut weights = vec![1.0; n];
    let mut n_iter = 0;
    let mut converged = true;
    let rounds = if options.robust == Robust::Off { 1 } else { 20 };
    for round in 0..rounds {
        if model.is_linear() && options.robust == Robust::Off && options.lower.is_none() && options.upper.is_none() {
            p = polyfit(t, y, np - 1);
            n_iter = 1;
        } else if model.is_linear() {
            // weighted polynomial fit by LM is exact in one step; keep the general path
            let (pp, it, conv) = levenberg_marquardt(&f, t, y, &weights, p.clone(), max_iter, options.lower.as_ref(), options.upper.as_ref());
            p = pp;
            n_iter += it;
            converged = conv;
        } else {
            let (pp, it, conv) = levenberg_marquardt(&f, t, y, &weights, p.clone(), max_iter, options.lower.as_ref(), options.upper.as_ref());
            p = pp;
            n_iter += it;
            converged = conv;
        }
        if options.robust == Robust::Off {
            break;
        }
        let residuals: Vec<f64> = (0..n).map(|i| y[i] - f.eval(&p, t[i])).collect();
        let mut abs: Vec<f64> = residuals.iter().map(|v| v.abs()).collect();
        abs.sort_by(|a, b| a.total_cmp(b));
        let mad = abs[abs.len() / 2];
        let scale = (mad / 0.6745).max(1e-12 * (1.0 + abs[abs.len() - 1]));
        let new_weights: Vec<f64> = residuals
            .iter()
            .map(|r| match options.robust {
                Robust::Lar => 1.0 / (r.abs()).max(1e-3 * scale),
                Robust::Bisquare => {
                    let u = r / (4.685 * scale);
                    if u.abs() < 1.0 { (1.0 - u * u).powi(2) } else { 0.0 }
                }
                Robust::Off => 1.0,
            })
            .collect();
        let change = new_weights.iter().zip(&weights).map(|(a, b)| (a - b).abs()).fold(0.0, f64::max);
        weights = new_weights;
        if change < 1e-6 && round > 0 {
            break;
        }
    }
    let fitted: Vec<f64> = (0..n).map(|i| f.eval(&p, t[i])).collect();
    let residuals: Vec<f64> = (0..n).map(|i| y[i] - fitted[i]).collect();
    let wsum: f64 = weights.iter().sum::<f64>().max(1e-300);
    let ymean = y.iter().zip(&weights).map(|(v, w)| v * w).sum::<f64>() / wsum;
    let ss_tot: f64 = y.iter().zip(&weights).map(|(v, w)| w * (v - ymean).powi(2)).sum();
    let sse: f64 = residuals.iter().zip(&weights).map(|(r, w)| w * r * r).sum();
    let r_squared = if ss_tot > 0.0 { 1.0 - sse / ss_tot } else { 1.0 };
    let dfe = (n as f64 - np as f64).max(1.0);
    let adjusted = 1.0 - (1.0 - r_squared) * (n as f64 - 1.0) / dfe;
    let sigma2 = sse / dfe;
    // Jacobian of the model at the solution for the covariance and bounds
    let mut jac = Mat::zeros(n, np);
    for j in 0..np {
        let h = 1e-6 * p[j].abs().max(1e-3);
        let mut pp = p.clone();
        pp[j] += h;
        let mut pm = p.clone();
        pm[j] -= h;
        for i in 0..n {
            jac.set(i, j, (f.eval(&pp, t[i]) - f.eval(&pm, t[i])) / (2.0 * h));
        }
    }
    let mut jtwj = Mat::zeros(np, np);
    for a in 0..np {
        for b in 0..np {
            let s: f64 = (0..n).map(|i| weights[i] * jac.get(i, a) * jac.get(i, b)).sum();
            jtwj.set(a, b, s);
        }
    }
    let tcrit = crate::stats::t_ppf(0.5 + options.confidence.clamp(0.5, 0.9999) / 2.0, dfe);
    let (standard_errors, confidence_intervals, fitted_bounds, prediction_bounds) = match crate::linalg::inverse(&jtwj) {
        Ok(mut cov) => {
            cov.scale(sigma2);
            let se: Vec<f64> = (0..np).map(|j| cov.get(j, j).max(0.0).sqrt()).collect();
            let ci: Vec<(f64, f64)> = (0..np).map(|j| (p[j] - tcrit * se[j], p[j] + tcrit * se[j])).collect();
            let mut fb = Vec::with_capacity(n);
            let mut pb = Vec::with_capacity(n);
            for i in 0..n {
                let row: Vec<f64> = (0..np).map(|j| jac.get(i, j)).collect();
                let var: f64 = (0..np).map(|a| (0..np).map(|b| row[a] * cov.get(a, b) * row[b]).sum::<f64>()).sum::<f64>().max(0.0);
                fb.push((fitted[i] - tcrit * var.sqrt(), fitted[i] + tcrit * var.sqrt()));
                pb.push((fitted[i] - tcrit * (var + sigma2).sqrt(), fitted[i] + tcrit * (var + sigma2).sqrt()));
            }
            (se, ci, fb, pb)
        }
        Err(_) => (vec![f64::NAN; np], vec![(f64::NAN, f64::NAN); np], Vec::new(), Vec::new()),
    };
    Ok(FitResult {
        params: p,
        param_names: names,
        fitted,
        residuals,
        r_squared,
        rmse: sigma2.sqrt(),
        n_iter,
        converged,
        formula: model.formula(),
        sse,
        adjusted_r_squared: adjusted,
        dfe,
        standard_errors,
        confidence_intervals,
        fitted_bounds,
        prediction_bounds,
        weights,
    })
}

/// Evaluate a fitted model at new points.
pub fn evaluate(model: &Model, params: &[f64], t: &[f64]) -> DspResult<Vec<f64>> {
    let expr = match model {
        Model::Custom { expression, .. } => Some(crate::expr::parse(expression)?),
        _ => None,
    };
    let f = ModelFn { model, expr };
    Ok(t.iter().map(|&v| f.eval(params, v)).collect())
}

/// Convenience: polynomial fit returning coefficients lowest order first (NumPy `polyfit` reversed).
pub fn polynomial(t: &[f64], y: &[f64], degree: usize) -> Vec<f64> {
    polyfit(t, y, degree)
}

pub fn polynomial_eval(coeffs: &[f64], t: f64) -> f64 {
    polyval(coeffs, t)
}

#[cfg(test)]
mod tests {
    use super::*;

    fn grid(n: usize, t0: f64, t1: f64) -> Vec<f64> {
        (0..n).map(|i| t0 + (t1 - t0) * i as f64 / (n - 1) as f64).collect()
    }

    #[test]
    fn exponential_decay() {
        let t = grid(100, 0.0, 5.0);
        let y: Vec<f64> = t.iter().map(|x| 2.0 * (-0.8 * x).exp() + 0.5).collect();
        let r = fit(&Model::Exponential, &t, &y, None, 200).unwrap();
        assert!((r.params[0] - 2.0).abs() < 1e-5 && (r.params[1] + 0.8).abs() < 1e-5 && (r.params[2] - 0.5).abs() < 1e-5, "{:?}", r.params);
        assert!(r.r_squared > 0.999999);
        assert_eq!(r.confidence_intervals.len(), 3);
        assert!(r.fitted_bounds.len() == 100 && r.prediction_bounds[0].0 <= r.fitted_bounds[0].0);
    }

    #[test]
    fn gaussian_and_sine_and_logistic() {
        let t = grid(200, -3.0, 3.0);
        let y: Vec<f64> = t.iter().map(|x| 1.5 * (-(x - 0.4).powi(2) / (2.0 * 0.7 * 0.7)).exp() + 0.1).collect();
        let r = fit(&Model::Gaussian, &t, &y, None, 200).unwrap();
        assert!((r.params[1] - 0.4).abs() < 1e-5 && (r.params[2].abs() - 0.7).abs() < 1e-5, "{:?}", r.params);
        let t = grid(400, 0.0, 2.0);
        let y: Vec<f64> = t.iter().map(|x| 0.8 * (2.0 * PI * 3.0 * x + 0.5).sin() + 0.2).collect();
        let r = fit(&Model::Sine, &t, &y, None, 300).unwrap();
        assert!(r.r_squared > 0.9999, "{:?} r2 {}", r.params, r.r_squared);
        assert!((r.params[1] - 3.0).abs() < 1e-4);
        let t = grid(100, 0.0, 10.0);
        let y: Vec<f64> = t.iter().map(|x| 3.0 / (1.0 + (-1.2 * (x - 5.0)).exp()) + 1.0).collect();
        let r = fit(&Model::Logistic, &t, &y, None, 300).unwrap();
        assert!((r.params[2] - 5.0).abs() < 1e-4 && (r.params[1] - 1.2).abs() < 1e-4, "{:?}", r.params);
    }

    #[test]
    fn library_models() {
        let t = grid(300, 0.0, 10.0);
        let y: Vec<f64> = t.iter().map(|x| 2.0 * (-(x - 3.0) * (x - 3.0) / 0.5).exp() + 1.0 * (-(x - 7.0) * (x - 7.0) / 1.0).exp()).collect();
        let r = fit(&Model::parse("gauss2", 0).unwrap(), &t, &y, None, 300).unwrap();
        assert!(r.r_squared > 0.9999, "gauss2 {:?} r2 {}", r.params, r.r_squared);
        let y: Vec<f64> = t.iter().map(|x| 1.0 * (2.0 * x + 0.3).sin() + 0.5 * (5.0 * x + 1.0).sin()).collect();
        let r = fit(&Model::parse("sin2", 0).unwrap(), &t, &y, None, 400).unwrap();
        assert!(r.r_squared > 0.999, "sin2 {:?} r2 {}", r.params, r.r_squared);
        let y: Vec<f64> = t.iter().map(|x| 1.0 + 0.5 * (1.5 * x).cos() + 0.25 * (3.0 * x).sin()).collect();
        let r = fit(&Model::parse("fourier2", 0).unwrap(), &t, &y, None, 300).unwrap();
        assert!(r.r_squared > 0.9999 && (r.params[5] - 1.5).abs() < 1e-3, "fourier2 {:?}", r.params);
        let tp = grid(100, 0.1, 5.0);
        let y: Vec<f64> = tp.iter().map(|x| 3.0 * x.powf(0.5)).collect();
        let r = fit(&Model::Power1, &tp, &y, None, 200).unwrap();
        assert!((r.params[0] - 3.0).abs() < 1e-4 && (r.params[1] - 0.5).abs() < 1e-4);
        let y: Vec<f64> = tp.iter().map(|x| (2.0 * x + 1.0) / (x + 3.0)).collect();
        let r = fit(&Model::parse("rat11", 0).unwrap(), &tp, &y, None, 200).unwrap();
        assert!(r.r_squared > 0.999999, "rat11 {:?}", r.params);
        let y: Vec<f64> = tp.iter().map(|x| 2.0 * 1.5 * x.powf(0.5) * (-2.0 * x.powf(1.5)).exp()).collect();
        let r = fit(&Model::Weibull, &tp, &y, None, 300).unwrap();
        assert!((r.params[0] - 2.0).abs() < 1e-3 && (r.params[1] - 1.5).abs() < 1e-3, "weibull {:?}", r.params);
        let y: Vec<f64> = t.iter().map(|x| 3.0 * (-0.5 * x).exp() + 1.0 * (-0.05 * x).exp()).collect();
        let r = fit(&Model::Exponential2, &t, &y, None, 500).unwrap();
        assert!(r.r_squared > 0.99999, "exp2 {:?} r2 {}", r.params, r.r_squared);
    }

    #[test]
    fn robust_fit_and_bounds() {
        let t = grid(60, 0.0, 6.0);
        let mut y: Vec<f64> = t.iter().map(|x| 2.0 * (-0.5 * x).exp() + 0.3).collect();
        y[10] += 3.0;
        y[40] -= 2.0;
        let mut options = FitOptions::new();
        options.robust = Robust::Bisquare;
        let r = fit_with(&Model::Exponential, &t, &y, &options).unwrap();
        assert!((r.params[0] - 2.0).abs() < 0.02 && (r.params[1] + 0.5).abs() < 0.02, "{:?}", r.params);
        assert!(r.weights[10] < 0.05 && r.weights[40] < 0.05);
        options.robust = Robust::Lar;
        let r = fit_with(&Model::Exponential, &t, &y, &options).unwrap();
        assert!((r.params[0] - 2.0).abs() < 0.05, "lar {:?}", r.params);
        let mut bounded = FitOptions::new();
        bounded.lower = Some(vec![0.0, -0.3, 0.0]);
        bounded.upper = Some(vec![10.0, 0.0, 1.0]);
        let r = fit_with(&Model::Exponential, &t, &y, &bounded).unwrap();
        assert!(r.params[1] >= -0.3 - 1e-12, "{:?}", r.params);
    }

    #[test]
    fn custom_expression() {
        let t = grid(50, 0.0, 1.0);
        let y: Vec<f64> = t.iter().map(|x| 2.0 * x * x + 3.0 * x.cos()).collect();
        let m = Model::Custom { expression: "p0*t^2 + p1*cos(t)".into(), n_params: 2 };
        let r = fit(&m, &t, &y, None, 100).unwrap();
        assert!((r.params[0] - 2.0).abs() < 1e-6 && (r.params[1] - 3.0).abs() < 1e-6, "{:?}", r.params);
        let p = fit(&Model::Polynomial { degree: 2 }, &t, &y, None, 10).unwrap();
        assert_eq!(p.params.len(), 3);
        assert!(p.adjusted_r_squared <= p.r_squared);
        let ev = evaluate(&m, &r.params, &[0.5]).unwrap();
        assert!((ev[0] - (0.5 + 3.0 * 0.5f64.cos())).abs() < 1e-5);
    }
}
