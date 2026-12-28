//! PPG pulse detection (Elgendi et al. 2013 two-moving-average method) and pulse-rate variability.

use fiduwave_dsp::DspResult;
use fiduwave_dsp::iir::{FilterKind, butter, sosfiltfilt};
use fiduwave_dsp::peaks::argmax_in;
use fiduwave_dsp::smooth::moving_average;
use serde::{Deserialize, Serialize};

#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct PpgParams {
    pub low_hz: f64,
    pub high_hz: f64,
    pub order: usize,
    pub peak_window_ms: f64,
    pub beat_window_ms: f64,
    pub beta: f64,
}

impl Default for PpgParams {
    fn default() -> Self {
        PpgParams { low_hz: 0.5, high_hz: 8.0, order: 2, peak_window_ms: 111.0, beat_window_ms: 667.0, beta: 0.02 }
    }
}

/// Systolic peak indices.
pub fn detect_pulses(ppg: &[f64], fs: f64, p: &PpgParams) -> DspResult<Vec<usize>> {
    let sos = butter(p.order, FilterKind::Bandpass, &[p.low_hz, p.high_hz.min(fs * 0.45)], fs)?;
    let filtered = sosfiltfilt(&sos, ppg)?;
    let clipped: Vec<f64> = filtered.iter().map(|v| if *v > 0.0 { v * v } else { 0.0 }).collect();
    let w1 = ((p.peak_window_ms / 1000.0 * fs).round() as usize).max(1) | 1;
    let w2 = ((p.beat_window_ms / 1000.0 * fs).round() as usize).max(1) | 1;
    let ma_peak = moving_average(&clipped, w1);
    let ma_beat = moving_average(&clipped, w2);
    let z_mean = clipped.iter().sum::<f64>() / clipped.len().max(1) as f64;
    let alpha = p.beta * z_mean;
    let n = clipped.len();
    let mut peaks = Vec::new();
    let mut i = 0;
    while i < n {
        if ma_peak[i] > ma_beat[i] + alpha {
            let start = i;
            while i < n && ma_peak[i] > ma_beat[i] + alpha {
                i += 1;
            }
            let end = i;
            // a pulse that the edge of the recording cuts off has no top
            let top = argmax_in(&filtered, start, end.saturating_sub(1));
            if end - start >= w1 && top > 0 && top + 1 < n {
                peaks.push(top);
            }
        } else {
            i += 1;
        }
    }
    // the second hill of a pulse whose top the edge cut off looks like a small pulse of its own
    if peaks.len() > 4 {
        let usual = fiduwave_dsp::stats::median(&peaks.iter().map(|&i| filtered[i]).collect::<Vec<_>>());
        let edge = (0.6 * fs) as usize;
        if peaks[0] < edge && filtered[peaks[0]] < 0.5 * usual {
            peaks.remove(0);
        }
        let last = peaks[peaks.len() - 1];
        if last + edge >= n && filtered[last] < 0.5 * usual {
            peaks.pop();
        }
    }
    Ok(peaks)
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::synth::{PpgParams as SynthParams, synthetic_ppg};

    #[test]
    fn finds_synthetic_pulses() {
        let fs = 100.0;
        let (sig, truth) = synthetic_ppg(&SynthParams { duration_s: 60.0, fs, ..Default::default() });
        let det = detect_pulses(&sig, fs, &PpgParams::default()).unwrap();
        let tol = (0.08 * fs) as usize;
        let matched = truth.iter().filter(|&&t| det.iter().any(|&d| d.abs_diff(t) <= tol)).count();
        let se = matched as f64 / truth.len() as f64;
        assert!(se > 0.95, "sensitivity {se} ({} detected of {})", det.len(), truth.len());
        // a recording that starts or ends in the middle of a pulse: no mark on the cut
        for cut in (0..80).step_by(4) {
            let part = &sig[truth[10] - 20 + cut..truth[30] + cut];
            let det = detect_pulses(part, fs, &PpgParams::default()).unwrap();
            assert!(det[0] > 0 && det[det.len() - 1] + 1 < part.len(), "{cut}: {det:?}");
            assert!(det.windows(2).all(|w| w[1] - w[0] > 65), "{cut}: {det:?}");
        }
    }
}
