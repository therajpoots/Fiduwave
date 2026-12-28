//! Surface EMG: envelope, RMS, onset detection and median frequency.

use fiduwave_dsp::DspResult;
use fiduwave_dsp::fir::Window;
use fiduwave_dsp::iir::{FilterKind, butter, sosfiltfilt};
use fiduwave_dsp::spectral::{Detrend, Scaling, welch};
use serde::{Deserialize, Serialize};

/// Linear envelope: full-wave rectification followed by a zero-phase Butterworth low-pass.
pub fn envelope(emg: &[f64], fs: f64, cutoff_hz: f64, order: usize) -> DspResult<Vec<f64>> {
    let rect: Vec<f64> = emg.iter().map(|v| v.abs()).collect();
    let sos = butter(order, FilterKind::Lowpass, &[cutoff_hz], fs)?;
    sosfiltfilt(&sos, &rect)
}

/// Moving RMS with a centred window.
pub fn rms(emg: &[f64], fs: f64, window_s: f64) -> Vec<f64> {
    let w = ((window_s * fs).round() as usize).max(1);
    let n = emg.len();
    let half = w / 2;
    let mut prefix = vec![0.0; n + 1];
    for i in 0..n {
        prefix[i + 1] = prefix[i] + emg[i] * emg[i];
    }
    (0..n)
        .map(|i| {
            let a = i.saturating_sub(half);
            let b = (i + half + 1).min(n);
            ((prefix[b] - prefix[a]) / (b - a) as f64).sqrt()
        })
        .collect()
}

#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct OnsetParams {
    /// Threshold = baseline mean + k × baseline SD.
    pub k_sd: f64,
    /// Seconds at the start treated as rest baseline.
    pub baseline_s: f64,
    pub min_duration_s: f64,
    /// The threshold is never below this fraction of the envelope maximum (filters ringing lobes).
    pub min_fraction_of_max: f64,
    /// Active segments separated by less than this are merged.
    pub merge_gap_s: f64,
}

impl Default for OnsetParams {
    fn default() -> Self {
        OnsetParams { k_sd: 3.0, baseline_s: 0.5, min_duration_s: 0.05, min_fraction_of_max: 0.1, merge_gap_s: 0.05 }
    }
}

/// Onsets and offsets (seconds) of muscle activity from an envelope.
pub fn onsets(env: &[f64], fs: f64, p: &OnsetParams) -> Vec<(f64, f64)> {
    let nb = ((p.baseline_s * fs) as usize).max(1).min(env.len());
    let base = &env[..nb];
    let m = base.iter().sum::<f64>() / nb as f64;
    let sd = (base.iter().map(|v| (v - m).powi(2)).sum::<f64>() / nb as f64).sqrt();
    let env_max = env.iter().cloned().fold(f64::NEG_INFINITY, f64::max);
    let thr = (m + p.k_sd * sd).max(p.min_fraction_of_max * env_max);
    let min_len = (p.min_duration_s * fs) as usize;
    let mut out: Vec<(f64, f64)> = Vec::new();
    let mut i = 0;
    while i < env.len() {
        if env[i] > thr {
            let start = i;
            while i < env.len() && env[i] > thr {
                i += 1;
            }
            let (a, b) = (start as f64 / fs, i as f64 / fs);
            if let Some(last) = out.last_mut() {
                if a - last.1 < p.merge_gap_s {
                    last.1 = b;
                    continue;
                }
            }
            out.push((a, b));
        } else {
            i += 1;
        }
    }
    out.retain(|(a, b)| ((b - a) * fs) as usize >= min_len);
    out
}

/// Median frequency of the power spectrum (Welch) of a segment.
pub fn median_frequency(emg: &[f64], fs: f64) -> Option<f64> {
    let nperseg = (fs as usize).max(64).min(emg.len());
    let s = welch(emg, fs, Window::Hann, nperseg, None, None, Detrend::Constant, Scaling::Density).ok()?;
    let total: f64 = s.power.iter().sum();
    if total <= 0.0 {
        return None;
    }
    let mut acc = 0.0;
    for (f, p) in s.freqs_hz.iter().zip(&s.power) {
        acc += p;
        if acc >= total / 2.0 {
            return Some(*f);
        }
    }
    None
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::synth::{EmgParams, synthetic_emg};

    #[test]
    fn finds_bursts() {
        let p = EmgParams { duration_s: 12.0, ..Default::default() };
        let (sig, truth) = synthetic_emg(&p);
        let env = envelope(&sig, p.fs, 6.0, 4).unwrap();
        let found = onsets(&env, p.fs, &OnsetParams::default());
        assert_eq!(found.len(), truth.len(), "found {:?}", found);
        for ((a, _), (ta, _)) in found.iter().zip(&truth) {
            assert!((a - ta).abs() < 0.15, "onset {a} vs {ta}");
        }
        let mf = median_frequency(&sig[1000..2000], p.fs).unwrap();
        assert!(mf > 50.0 && mf < 300.0, "median frequency {mf}");
    }
}
