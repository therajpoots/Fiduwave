//! Baseline (slow drift) estimation and removal.

use crate::iir::{FilterKind, IirDesign, design, sosfiltfilt};
use crate::smooth::{moving_median, polyfit, polyval};
use crate::{DspError, DspResult};
use serde::{Deserialize, Serialize};

#[derive(Clone, Copy, Debug, PartialEq, Serialize, Deserialize)]
#[serde(rename_all = "snake_case")]
pub enum BaselineMethod {
    /// Zero-phase Butterworth high-pass at `cutoff_hz`.
    Highpass { cutoff_hz: f64, order: usize },
    /// Least-squares polynomial of this degree over the whole signal.
    Polynomial { degree: usize },
    /// Two cascaded moving medians (200 ms then 600 ms is the classic ECG choice).
    MovingMedian { window_s: f64 },
}

impl BaselineMethod {
    pub fn name(&self) -> &'static str {
        match self {
            BaselineMethod::Highpass { .. } => "highpass",
            BaselineMethod::Polynomial { .. } => "polynomial",
            BaselineMethod::MovingMedian { .. } => "moving_median",
        }
    }
}

/// Estimate the baseline of `x`.
pub fn estimate(x: &[f64], fs: f64, method: BaselineMethod) -> DspResult<Vec<f64>> {
    match method {
        BaselineMethod::Highpass { cutoff_hz, order } => {
            let sos = design(FilterKind::Highpass, IirDesign::Butterworth, order, &[cutoff_hz], fs)?;
            let hp = sosfiltfilt(&sos, x)?;
            Ok(x.iter().zip(&hp).map(|(a, b)| a - b).collect())
        }
        BaselineMethod::Polynomial { degree } => {
            if x.len() < degree + 2 {
                return Err(DspError::TooShort { needed: degree + 2, got: x.len() });
            }
            // centre and scale time to [-1, 1] for conditioning
            let n = x.len() as f64;
            let t: Vec<f64> = (0..x.len()).map(|i| 2.0 * i as f64 / (n - 1.0) - 1.0).collect();
            let coeffs = polyfit(&t, x, degree);
            Ok(t.iter().map(|&ti| polyval(&coeffs, ti)).collect())
        }
        BaselineMethod::MovingMedian { window_s } => {
            let w1 = ((window_s * fs).round() as usize).max(3) | 1;
            let w2 = ((3.0 * window_s * fs).round() as usize).max(3) | 1;
            let first = moving_median(x, w1);
            Ok(moving_median(&first, w2))
        }
    }
}

/// Remove the baseline: `x - estimate(x)`.
pub fn remove(x: &[f64], fs: f64, method: BaselineMethod) -> DspResult<Vec<f64>> {
    let b = estimate(x, fs, method)?;
    Ok(x.iter().zip(&b).map(|(a, b)| a - b).collect())
}

#[cfg(test)]
mod tests {
    use super::*;
    use std::f64::consts::PI;

    #[test]
    fn polynomial_removes_quadratic_drift() {
        let fs = 100.0;
        let x: Vec<f64> = (0..1000)
            .map(|i| {
                let t = i as f64 / fs;
                0.3 * t * t - 0.5 * t + (2.0 * PI * 5.0 * t).sin()
            })
            .collect();
        let y = remove(&x, fs, BaselineMethod::Polynomial { degree: 2 }).unwrap();
        let err: f64 = y.iter().enumerate().map(|(i, v)| (v - (2.0 * PI * 5.0 * i as f64 / fs).sin()).abs()).fold(0.0, f64::max);
        // a finite sine is not exactly orthogonal to a quadratic, so a small residual remains
        assert!(err < 0.05, "err {err}");
        let pure: Vec<f64> = (0..1000).map(|i| 0.3 * (i as f64 / fs).powi(2) - 0.5 * i as f64 / fs).collect();
        let r = remove(&pure, fs, BaselineMethod::Polynomial { degree: 2 }).unwrap();
        assert!(r.iter().all(|v| v.abs() < 1e-8));
    }

    #[test]
    fn highpass_removes_offset() {
        let fs = 250.0;
        let x: Vec<f64> = (0..5000).map(|i| 10.0 + (2.0 * PI * 5.0 * i as f64 / fs).sin()).collect();
        let y = remove(&x, fs, BaselineMethod::Highpass { cutoff_hz: 0.5, order: 2 }).unwrap();
        let m = crate::mean(&y[500..4500]);
        assert!(m.abs() < 0.05, "mean {m}");
    }
}
