//! Adaptive filters (X13): LMS, NLMS, RLS, a scalar and a constant-velocity Kalman filter, and a
//! Wiener FIR solved from correlations. Also the single-input forms that need no second sensor:
//! the adaptive line enhancer (reference = delayed input) and Widrow's adaptive mains canceller
//! (reference = sine and cosine at the mains frequency).

use crate::linalg::{Mat, solve};
use crate::{DspError, DspResult};
use serde::{Deserialize, Serialize};
use std::f64::consts::PI;

#[derive(Debug, Clone, Copy, PartialEq, Eq, Serialize, Deserialize)]
#[serde(rename_all = "snake_case")]
pub enum Algorithm {
    Lms,
    Nlms,
    Rls,
}

impl Algorithm {
    pub fn parse(s: &str) -> Option<Algorithm> {
        match s.trim().to_ascii_lowercase().as_str() {
            "lms" => Some(Algorithm::Lms),
            "nlms" => Some(Algorithm::Nlms),
            "rls" => Some(Algorithm::Rls),
            _ => None,
        }
    }
    pub fn name(&self) -> &'static str {
        match self {
            Algorithm::Lms => "LMS",
            Algorithm::Nlms => "NLMS",
            Algorithm::Rls => "RLS",
        }
    }
}

#[derive(Debug, Clone, PartialEq, Serialize, Deserialize, Default)]
pub struct AdaptiveResult {
    /// Error signal e = d − y: the cleaned signal in noise cancelling.
    pub error: Vec<f64>,
    /// Filter output y: the estimate of the interference (or of the signal for prediction).
    pub estimate: Vec<f64>,
    /// Final weights.
    pub weights: Vec<f64>,
    /// Mean squared error over the last quarter of the data.
    pub final_mse: f64,
}

/// Run an adaptive FIR filter with `reference` as the input and `desired` as the target.
/// `mu` is the LMS/NLMS step size; `forgetting` (0.9–1) is the RLS forgetting factor.
pub fn adaptive_filter(desired: &[f64], reference: &[f64], taps: usize, algorithm: Algorithm, mu: f64, forgetting: f64) -> DspResult<AdaptiveResult> {
    adaptive_filter_with(desired, reference, taps, algorithm, mu, forgetting, 1e-9)
}

/// The same with a chosen regularisation of NLMS. `floor` is added to the reference power, so the
/// filter does not chase the noise of a sensor that is at rest.
pub fn adaptive_filter_with(
    desired: &[f64],
    reference: &[f64],
    taps: usize,
    algorithm: Algorithm,
    mu: f64,
    forgetting: f64,
    floor: f64,
) -> DspResult<AdaptiveResult> {
    let n = desired.len().min(reference.len());
    if taps == 0 || n < taps + 1 {
        return Err(DspError::TooShort { needed: taps + 1, got: n });
    }
    let mut w = vec![0.0; taps];
    let mut error = vec![0.0; n];
    let mut estimate = vec![0.0; n];
    let mut p = Mat::identity(taps);
    p.scale(100.0);
    let mut x = vec![0.0; taps];
    for i in 0..n {
        for k in (1..taps).rev() {
            x[k] = x[k - 1];
        }
        x[0] = reference[i];
        let y: f64 = w.iter().zip(&x).map(|(a, b)| a * b).sum();
        let e = desired[i] - y;
        estimate[i] = y;
        error[i] = e;
        match algorithm {
            Algorithm::Lms => {
                for k in 0..taps {
                    w[k] += mu * e * x[k];
                }
            }
            Algorithm::Nlms => {
                let power: f64 = x.iter().map(|v| v * v).sum::<f64>() + floor.max(1e-300);
                for k in 0..taps {
                    w[k] += mu * e * x[k] / power;
                }
            }
            Algorithm::Rls => {
                let lam = forgetting.clamp(0.5, 1.0);
                let px = p.mul_vec(&x);
                let denom = lam + x.iter().zip(&px).map(|(a, b)| a * b).sum::<f64>();
                let k_gain: Vec<f64> = px.iter().map(|v| v / denom).collect();
                for k in 0..taps {
                    w[k] += k_gain[k] * e;
                }
                // P = (P - k xᵀ P) / λ
                let xtp: Vec<f64> = (0..taps).map(|j| (0..taps).map(|i| x[i] * p.get(i, j)).sum()).collect();
                for r in 0..taps {
                    for c in 0..taps {
                        let v = (p.get(r, c) - k_gain[r] * xtp[c]) / lam;
                        p.set(r, c, v);
                    }
                }
            }
        }
    }
    let tail = &error[n - n / 4..];
    let final_mse = tail.iter().map(|v| v * v).sum::<f64>() / tail.len().max(1) as f64;
    Ok(AdaptiveResult { error, estimate, weights: w, final_mse })
}

/// Adaptive line enhancer: predicts the periodic part of `x` from its own delayed copy.
/// `error` is the broadband remainder, `estimate` the enhanced periodic component.
pub fn line_enhancer(x: &[f64], delay: usize, taps: usize, algorithm: Algorithm, mu: f64, forgetting: f64) -> DspResult<AdaptiveResult> {
    let delay = delay.max(1);
    if x.len() <= delay {
        return Err(DspError::TooShort { needed: delay + 1, got: x.len() });
    }
    let reference: Vec<f64> = std::iter::repeat_n(0.0, delay).chain(x.iter().copied()).take(x.len()).collect();
    adaptive_filter(x, &reference, taps, algorithm, mu, forgetting)
}

/// Widrow's adaptive mains canceller: two weights on a sine and a cosine at `mains_hz`
/// (plus optional harmonics) track the amplitude and phase of the hum. Returns the cleaned signal.
pub fn adaptive_mains_cancel(x: &[f64], fs: f64, mains_hz: f64, harmonics: usize, mu: f64) -> DspResult<Vec<f64>> {
    if fs <= 0.0 || mains_hz <= 0.0 || mains_hz >= fs / 2.0 {
        return Err(DspError::InvalidArgument("mains frequency must be below half the sampling rate".into()));
    }
    let h = harmonics.max(1);
    let mut w = vec![0.0; 2 * h];
    let mut out = Vec::with_capacity(x.len());
    for (i, &v) in x.iter().enumerate() {
        let t = i as f64 / fs;
        let mut refs = Vec::with_capacity(2 * h);
        for k in 1..=h {
            let ph = 2.0 * PI * mains_hz * k as f64 * t;
            refs.push(ph.sin());
            refs.push(ph.cos());
        }
        let y: f64 = w.iter().zip(&refs).map(|(a, b)| a * b).sum();
        let e = v - y;
        for k in 0..2 * h {
            w[k] += 2.0 * mu * e * refs[k];
        }
        out.push(e);
    }
    Ok(out)
}

#[derive(Debug, Clone, PartialEq, Serialize, Deserialize, Default)]
pub struct KalmanResult {
    pub level: Vec<f64>,
    pub trend: Vec<f64>,
    pub variance: Vec<f64>,
}

/// Scalar Kalman smoother for a slowly varying level: random-walk state with process variance
/// `q` and measurement variance `r`.
pub fn kalman_level(x: &[f64], q: f64, r: f64) -> KalmanResult {
    let mut level = Vec::with_capacity(x.len());
    let mut var = Vec::with_capacity(x.len());
    let mut m = x.first().copied().unwrap_or(0.0);
    let mut p = r.max(1e-12);
    for &z in x {
        p += q;
        let k = p / (p + r);
        m += k * (z - m);
        p *= 1.0 - k;
        level.push(m);
        var.push(p);
    }
    KalmanResult { level, trend: vec![0.0; x.len()], variance: var }
}

/// Constant-velocity Kalman filter (state = level and slope per sample).
pub fn kalman_constant_velocity(x: &[f64], q: f64, r: f64) -> KalmanResult {
    let n = x.len();
    let mut level = Vec::with_capacity(n);
    let mut trend = Vec::with_capacity(n);
    let mut var = Vec::with_capacity(n);
    let mut s = [x.first().copied().unwrap_or(0.0), 0.0];
    let mut p = [[r.max(1e-12), 0.0], [0.0, r.max(1e-12)]];
    for &z in x {
        // predict: s = F s, P = F P Fᵀ + Q  with F = [[1,1],[0,1]], Q = q·[[1/4,1/2],[1/2,1]]
        let s_pred = [s[0] + s[1], s[1]];
        let p00 = p[0][0] + 2.0 * p[0][1] + p[1][1] + q * 0.25;
        let p01 = p[0][1] + p[1][1] + q * 0.5;
        let p11 = p[1][1] + q;
        // update with H = [1, 0]
        let sk = p00 + r;
        let k0 = p00 / sk;
        let k1 = p01 / sk;
        let innov = z - s_pred[0];
        s = [s_pred[0] + k0 * innov, s_pred[1] + k1 * innov];
        p = [[(1.0 - k0) * p00, (1.0 - k0) * p01], [p01 - k1 * p00, p11 - k1 * p01]];
        level.push(s[0]);
        trend.push(s[1]);
        var.push(p[0][0]);
    }
    KalmanResult { level, trend, variance: var }
}

/// FIR Wiener filter of length `taps` estimating `desired` from `reference`, solved from the
/// autocorrelation of the reference and the cross-correlation (Wiener–Hopf equations).
pub fn wiener_fir(desired: &[f64], reference: &[f64], taps: usize) -> DspResult<AdaptiveResult> {
    let n = desired.len().min(reference.len());
    if taps == 0 || n < 4 * taps {
        return Err(DspError::TooShort { needed: 4 * taps, got: n });
    }
    let r: Vec<f64> = (0..taps).map(|lag| (0..n - lag).map(|i| reference[i] * reference[i + lag]).sum::<f64>() / n as f64).collect();
    let p: Vec<f64> = (0..taps).map(|lag| (lag..n).map(|i| desired[i] * reference[i - lag]).sum::<f64>() / n as f64).collect();
    let mut toeplitz = Mat::zeros(taps, taps);
    for i in 0..taps {
        for j in 0..taps {
            toeplitz.set(i, j, r[i.abs_diff(j)]);
        }
    }
    toeplitz.set(0, 0, toeplitz.get(0, 0) + 1e-12);
    let w = solve(&toeplitz, &p)?;
    let mut estimate = vec![0.0; n];
    let mut error = vec![0.0; n];
    for i in 0..n {
        let mut y = 0.0;
        for k in 0..taps.min(i + 1) {
            y += w[k] * reference[i - k];
        }
        estimate[i] = y;
        error[i] = desired[i] - y;
    }
    let tail = &error[n - n / 4..];
    let final_mse = tail.iter().map(|v| v * v).sum::<f64>() / tail.len().max(1) as f64;
    Ok(AdaptiveResult { error, estimate, weights: w, final_mse })
}

#[cfg(test)]
mod tests {
    use super::*;

    fn noisy_sine(n: usize) -> (Vec<f64>, Vec<f64>, Vec<f64>) {
        let mut rng = 5u64;
        let mut noise = Vec::with_capacity(n);
        for _ in 0..n {
            rng = rng.wrapping_mul(6364136223846793005).wrapping_add(1442695040888963407);
            noise.push((rng >> 11) as f64 / (1u64 << 53) as f64 - 0.5);
        }
        let clean: Vec<f64> = (0..n).map(|i| (2.0 * PI * i as f64 / 50.0).sin()).collect();
        // interference = filtered noise reaching the primary sensor
        let interference: Vec<f64> = (0..n).map(|i| 0.8 * noise[i] + (if i > 0 { 0.4 * noise[i - 1] } else { 0.0 })).collect();
        let primary: Vec<f64> = (0..n).map(|i| clean[i] + interference[i]).collect();
        (primary, noise, clean)
    }

    #[test]
    fn lms_nlms_rls_cancel_correlated_noise() {
        let (primary, reference, clean) = noisy_sine(6000);
        for (alg, mu) in [(Algorithm::Lms, 0.02), (Algorithm::Nlms, 0.005), (Algorithm::Rls, 0.0)] {
            let r = adaptive_filter(&primary, &reference, 4, alg, mu, 0.999).unwrap();
            let tail = 4000..6000;
            let before: f64 = tail.clone().map(|i| (primary[i] - clean[i]).powi(2)).sum();
            let after: f64 = tail.map(|i| (r.error[i] - clean[i]).powi(2)).sum();
            assert!(after < 0.08 * before, "{:?}: before {before} after {after}", alg);
            assert!((r.weights[0] - 0.8).abs() < 0.1 && (r.weights[1] - 0.4).abs() < 0.1, "{:?} {:?}", alg, r.weights);
        }
        let w = wiener_fir(&primary, &reference, 4).unwrap();
        assert!((w.weights[0] - 0.8).abs() < 0.05 && (w.weights[1] - 0.4).abs() < 0.05, "{:?}", w.weights);
    }

    #[test]
    fn mains_canceller_removes_hum() {
        let fs = 500.0;
        let n = 5000;
        let clean: Vec<f64> = (0..n).map(|i| (2.0 * PI * 1.0 * i as f64 / fs).sin()).collect();
        let x: Vec<f64> = (0..n).map(|i| clean[i] + 0.5 * (2.0 * PI * 50.0 * i as f64 / fs + 0.7).sin()).collect();
        let y = adaptive_mains_cancel(&x, fs, 50.0, 1, 0.01).unwrap();
        let err: f64 = (3000..n).map(|i| (y[i] - clean[i]).powi(2)).sum::<f64>() / 2000.0;
        assert!(err < 1e-3, "{err}");
    }

    #[test]
    fn kalman_tracks_a_ramp() {
        let x: Vec<f64> = (0..200).map(|i| 0.1 * i as f64).collect();
        let k = kalman_constant_velocity(&x, 1e-4, 0.01);
        assert!((k.level[199] - 19.9).abs() < 0.2, "{}", k.level[199]);
        assert!((k.trend[199] - 0.1).abs() < 0.02, "{}", k.trend[199]);
        let l = kalman_level(&vec![1.0; 100], 1e-3, 0.1);
        assert!((l.level[99] - 1.0).abs() < 1e-9);
    }

    #[test]
    fn line_enhancer_runs() {
        let x: Vec<f64> = (0..2000).map(|i| (2.0 * PI * i as f64 / 40.0).sin()).collect();
        let r = line_enhancer(&x, 1, 8, Algorithm::Nlms, 0.5, 1.0).unwrap();
        let tail: f64 = r.error[1500..].iter().map(|v| v * v).sum::<f64>() / 500.0;
        assert!(tail < 1e-3, "{tail}");
    }
}
