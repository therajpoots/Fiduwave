//! Detector scoring against reference beats (E9): sensitivity, PPV, F1 at a tolerance,
//! and beat-timing error, following the spirit of Porr & Macfarlane (2024).

use serde::{Deserialize, Serialize};

#[derive(Debug, Clone, PartialEq, Serialize, Deserialize, Default)]
pub struct Score {
    pub tolerance_ms: f64,
    pub n_reference: usize,
    pub n_detected: usize,
    pub true_positive: usize,
    pub false_positive: usize,
    pub false_negative: usize,
    pub sensitivity: f64,
    pub ppv: f64,
    pub f1: f64,
    /// Mean of (detected − reference) for matched beats, in ms.
    pub timing_bias_ms: f64,
    pub timing_sd_ms: f64,
    pub timing_rms_ms: f64,
}

/// Greedy one-to-one matching in time order within ± tolerance.
pub fn score(reference_s: &[f64], detected_s: &[f64], tolerance_ms: f64) -> Score {
    let tol = tolerance_ms / 1000.0;
    let mut i = 0;
    let mut j = 0;
    let mut tp = 0;
    let mut errors: Vec<f64> = Vec::new();
    let mut fp = 0;
    let mut fn_ = 0;
    while i < reference_s.len() && j < detected_s.len() {
        let d = detected_s[j] - reference_s[i];
        if d.abs() <= tol {
            tp += 1;
            errors.push(d * 1000.0);
            i += 1;
            j += 1;
        } else if d < 0.0 {
            fp += 1;
            j += 1;
        } else {
            fn_ += 1;
            i += 1;
        }
    }
    fn_ += reference_s.len() - i;
    fp += detected_s.len() - j;
    let se = if tp + fn_ > 0 { tp as f64 / (tp + fn_) as f64 } else { 0.0 };
    let ppv = if tp + fp > 0 { tp as f64 / (tp + fp) as f64 } else { 0.0 };
    let f1 = if se + ppv > 0.0 { 2.0 * se * ppv / (se + ppv) } else { 0.0 };
    let n = errors.len() as f64;
    let bias = if n > 0.0 { errors.iter().sum::<f64>() / n } else { 0.0 };
    let sd = if n > 1.0 { (errors.iter().map(|e| (e - bias).powi(2)).sum::<f64>() / (n - 1.0)).sqrt() } else { 0.0 };
    let rms = if n > 0.0 { (errors.iter().map(|e| e * e).sum::<f64>() / n).sqrt() } else { 0.0 };
    Score {
        tolerance_ms,
        n_reference: reference_s.len(),
        n_detected: detected_s.len(),
        true_positive: tp,
        false_positive: fp,
        false_negative: fn_,
        sensitivity: se,
        ppv,
        f1,
        timing_bias_ms: bias,
        timing_sd_ms: sd,
        timing_rms_ms: rms,
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn scoring_counts() {
        let reference = [1.0, 2.0, 3.0, 4.0];
        let detected = [1.01, 2.5, 3.0, 4.02, 5.0];
        let s = score(&reference, &detected, 50.0);
        assert_eq!(s.true_positive, 3);
        assert_eq!(s.false_positive, 2);
        assert_eq!(s.false_negative, 1);
        assert!((s.sensitivity - 0.75).abs() < 1e-12);
        assert!((s.ppv - 0.6).abs() < 1e-12);
    }
}
