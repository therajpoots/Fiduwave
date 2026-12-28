//! PPG pack extensions: pulse morphology (foot, systolic peak, dicrotic notch, rise time,
//! width, augmentation and reflection indices), per-pulse quality, SpO2 from red/infrared
//! ratio-of-ratios, and pulse transit / arrival time against ECG R peaks.

use fiduwave_dsp::iir::{FilterKind, butter, sosfiltfilt};
use fiduwave_dsp::peaks::argmax_in;
use fiduwave_dsp::stats;
use serde::{Deserialize, Serialize};
use std::collections::BTreeMap;

#[derive(Debug, Clone, PartialEq, Serialize, Deserialize, Default)]
pub struct Pulse {
    pub foot: usize,
    pub peak: usize,
    pub notch: Option<usize>,
    pub diastolic_peak: Option<usize>,
    /// Height of the peak above the resting level before the pulse.
    pub amplitude: f64,
    pub rise_time_s: f64,
    /// Width at half the amplitude, seconds.
    pub width_half_s: f64,
    /// Augmentation index: height of the second peak relative to the amplitude.
    pub augmentation_index: f64,
    /// Reflection index: height of the notch relative to the amplitude.
    pub reflection_index: f64,
    /// Correlation with the mean pulse (0–1).
    pub template_corr: f64,
}

/// The foot of a pulse by intersecting tangents, and the resting level before it: the line through the
/// steepest point of the rise meets that level at the foot. The lowest sample alone would lie anywhere on
/// a flat stretch between two pulses, and the signal at the foot is already on its way up.
fn foot_before(ppg: &[f64], fs: f64, from: usize, peak: usize) -> (usize, f64) {
    let reach = ((0.02 * fs) as usize).max(1);
    let start = from.max(peak.saturating_sub((0.6 * fs) as usize)).max(reach);
    let slope = |j: usize| (ppg[(j + reach).min(ppg.len() - 1)] - ppg[j - reach]) / (2 * reach) as f64;
    let steep = (start..peak.max(start + 1)).max_by(|a, b| slope(*a).total_cmp(&slope(*b))).unwrap_or(start);
    let level = ppg[start.min(steep)..=steep].iter().copied().fold(f64::INFINITY, f64::min);
    let rise = slope(steep);
    if rise <= 0.0 {
        return (from, level);
    }
    (((steep as f64 - (ppg[steep] - level) / rise).round().max(from as f64) as usize).min(steep), level)
}

/// Morphology of every pulse given systolic peak indices. All landmarks are read from the signal
/// below 10 Hz, because noise would put a false notch right behind every peak. The dicrotic notch is
/// the first local minimum within 0.4 s after the peak, or the sharpest bend when there is none.
pub fn pulses(ppg: &[f64], fs: f64, peaks: &[usize]) -> Vec<Pulse> {
    let n = ppg.len();
    let mut out = Vec::new();
    if peaks.len() < 3 {
        return out;
    }
    let calm = butter(2, FilterKind::Lowpass, &[(10.0f64).min(0.4 * fs)], fs).and_then(|sos| sosfiltfilt(&sos, ppg)).unwrap_or_else(|_| ppg.to_vec());
    let x = calm.as_slice();
    let (feet, levels): (Vec<usize>, Vec<f64>) = peaks.windows(2).map(|w| foot_before(x, fs, w[0], w[1])).unzip();
    // the typical pulse: the median of all, foot on foot, over most of a period
    let beats: Vec<f64> = feet.windows(2).map(|w| (w[1] - w[0]) as f64).collect();
    let len = if beats.is_empty() { fs as usize } else { ((0.85 * stats::median(&beats)) as usize).clamp(4, (1.5 * fs) as usize) };
    let whole: Vec<usize> = feet.iter().copied().filter(|f| f + len <= n).collect();
    let tmpl: Vec<f64> = (0..len).map(|k| stats::median(&whole.iter().map(|f| x[f + k] - x[*f]).collect::<Vec<_>>())).collect();
    for i in 1..peaks.len() {
        let (foot, level) = (feet[i - 1], levels[i - 1]);
        let peak = peaks[i];
        if peak <= foot || peak + 2 >= n {
            continue;
        }
        let amplitude = x[peak] - level;
        if amplitude <= 0.0 {
            continue;
        }
        let rise = (peak - foot) as f64 / fs;
        let end = (peak + (0.4 * fs) as usize).min(n - 2);
        let mut notch = (peak + 2..end).find(|&j| x[j] < x[j - 1] && x[j] <= x[j + 1]);
        if notch.is_none() && end > peak + 4 {
            let bend = |j: usize| x[j + 1] - 2.0 * x[j] + x[j - 1];
            notch = (peak + 2..end).max_by(|a, b| bend(*a).total_cmp(&bend(*b)));
        }
        let diastolic_peak = notch.and_then(|nt| {
            let e = (nt + (0.3 * fs) as usize).min(n - 1);
            if e > nt + 2 {
                let m = argmax_in(x, nt, e);
                if m > nt && m < e - 1 { Some(m) } else { None }
            } else {
                None
            }
        });
        let half = level + 0.5 * amplitude;
        let mut a = peak;
        while a > foot && x[a] > half {
            a -= 1;
        }
        let next_foot = if i < feet.len() { feet[i] } else { n - 1 };
        let mut b = peak;
        while b < next_foot && x[b] > half {
            b += 1;
        }
        let aix = diastolic_peak.map(|d| (x[d] - level) / amplitude).unwrap_or(f64::NAN);
        let ri = notch.map(|nt| (x[nt] - level) / amplitude).unwrap_or(f64::NAN);
        let corr = if foot + len <= n { stats::pearson(&x[foot..foot + len], &tmpl).r } else { f64::NAN };
        out.push(Pulse {
            foot,
            peak,
            notch,
            diastolic_peak,
            amplitude,
            rise_time_s: rise,
            width_half_s: (b - a) as f64 / fs,
            augmentation_index: aix,
            reflection_index: ri,
            template_corr: corr,
        });
    }
    out
}

pub fn morphology_summary(pulses: &[Pulse], fs: f64) -> BTreeMap<String, f64> {
    let mut m = BTreeMap::new();
    let get = |f: &dyn Fn(&Pulse) -> f64| -> Vec<f64> { pulses.iter().map(f).filter(|v| v.is_finite()).collect() };
    let amps = get(&|p| p.amplitude);
    let rise = get(&|p| p.rise_time_s);
    let width = get(&|p| p.width_half_s);
    let aix = get(&|p| p.augmentation_index);
    let ri = get(&|p| p.reflection_index);
    let corr = get(&|p| p.template_corr);
    let mean_or_nan = |v: &[f64]| if v.is_empty() { f64::NAN } else { stats::mean(v) };
    m.insert("n_pulses".into(), pulses.len() as f64);
    m.insert("mean_amplitude".into(), mean_or_nan(&amps));
    m.insert("amplitude_cv".into(), if amps.len() > 1 { stats::std(&amps, 1) / stats::mean(&amps) } else { f64::NAN });
    m.insert("mean_rise_time_s".into(), mean_or_nan(&rise));
    m.insert("mean_width_half_s".into(), mean_or_nan(&width));
    m.insert("augmentation_index".into(), mean_or_nan(&aix));
    m.insert("reflection_index".into(), mean_or_nan(&ri));
    m.insert("notch_detected_pct".into(), 100.0 * pulses.iter().filter(|p| p.notch.is_some()).count() as f64 / pulses.len().max(1) as f64);
    m.insert("template_corr_mean".into(), mean_or_nan(&corr));
    m.insert("good_pulses_pct".into(), 100.0 * corr.iter().filter(|c| **c > 0.85).count() as f64 / corr.len().max(1) as f64);
    let _ = fs;
    m
}

/// SpO2 by the ratio of ratios `R = (AC_red/DC_red) / (AC_ir/DC_ir)` in windows of `window_s`,
/// with the linear calibration `SpO2 = a − b·R` (defaults a = 110, b = 25; device-specific
/// calibration must be supplied for real use). Returns `(times_s, spo2_pct, r_values)`.
pub fn spo2(red: &[f64], ir: &[f64], fs: f64, window_s: f64, a: f64, b: f64) -> (Vec<f64>, Vec<f64>, Vec<f64>) {
    let n = red.len().min(ir.len());
    let w = ((window_s * fs) as usize).max(4);
    let mut times = Vec::new();
    let mut spo2 = Vec::new();
    let mut rs = Vec::new();
    let mut i = 0;
    while i + w <= n {
        let (r_seg, ir_seg) = (&red[i..i + w], &ir[i..i + w]);
        let dc_r = stats::mean(r_seg).abs();
        let dc_i = stats::mean(ir_seg).abs();
        let ac_r = stats::max(r_seg) - stats::min(r_seg);
        let ac_i = stats::max(ir_seg) - stats::min(ir_seg);
        if dc_r > 0.0 && dc_i > 0.0 && ac_i > 0.0 {
            let r = (ac_r / dc_r) / (ac_i / dc_i);
            times.push((i + w / 2) as f64 / fs);
            rs.push(r);
            spo2.push((a - b * r).clamp(0.0, 100.0));
        }
        i += w / 2;
    }
    (times, spo2, rs)
}

/// Pulse arrival time: for each R peak (seconds) the pulse that follows it, given as `(foot, peak)`
/// in seconds. Foot and peak always belong to the same pulse. Returns
/// `(times_s, delay_to_foot_s, delay_to_peak_s)`.
pub fn pulse_arrival_time(r_peaks_s: &[f64], pulses: &[(f64, f64)], max_delay_s: f64) -> (Vec<f64>, Vec<f64>, Vec<f64>) {
    let (mut times, mut to_foot, mut to_peak) = (Vec::new(), Vec::new(), Vec::new());
    for &r in r_peaks_s {
        let next = pulses.partition_point(|p| p.0 <= r + 0.05);
        if let Some(p) = pulses.get(next).filter(|p| p.0 < r + max_delay_s && p.1 > p.0) {
            times.push(r);
            to_foot.push(p.0 - r);
            to_peak.push(p.1 - r);
        }
    }
    (times, to_foot, to_peak)
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::synth::{PpgParams, synthetic_ppg};

    #[test]
    fn morphology_of_synthetic_pulses() {
        let p = PpgParams { duration_s: 60.0, fs: 100.0, noise: 0.005, ..Default::default() };
        let (ppg, peaks) = synthetic_ppg(&p);
        let pulses = pulses(&ppg, 100.0, &peaks);
        assert!(pulses.len() > 50, "{}", pulses.len());
        let m = morphology_summary(&pulses, 100.0);
        assert!(m["notch_detected_pct"] > 80.0, "{m:?}");
        assert!(m["mean_rise_time_s"] > 0.1 && m["mean_rise_time_s"] < 0.5, "{m:?}");
        assert!(m["good_pulses_pct"] > 70.0, "{m:?}");
        // SpO2 sanity: identical red/IR → R = 1 → a − b
        let (_, s, _) = spo2(&ppg, &ppg, 100.0, 4.0, 110.0, 25.0);
        assert!(s.iter().all(|v| (v - 85.0).abs() < 1e-9));
    }

    /// The model pulse is a hill of 0.07 s and a second one of 35% after 0.28 s: its foot, notch and
    /// second peak follow from the formula, and noise must not move them.
    #[test]
    fn landmarks_are_right_in_noise() {
        let (ppg, peaks) = synthetic_ppg(&PpgParams { duration_s: 90.0, fs: 250.0, noise: 0.02, ..Default::default() });
        let found = pulses(&ppg, 250.0, &peaks);
        let mean = |f: &dyn Fn(&Pulse) -> f64| stats::mean(&found.iter().map(f).collect::<Vec<_>>());
        assert!((mean(&|p| p.rise_time_s) - 0.14).abs() < 0.015, "{}", mean(&|p| p.rise_time_s));
        assert!((mean(&|p| p.augmentation_index) - 0.35).abs() < 0.04, "{}", mean(&|p| p.augmentation_index));
        assert!((mean(&|p| p.reflection_index) - 0.217).abs() < 0.04, "{}", mean(&|p| p.reflection_index));
        assert!((mean(&|p| (p.notch.unwrap() - p.peak) as f64 / 250.0) - 0.165).abs() < 0.02);
        let m = morphology_summary(&found, 250.0);
        assert!(m["good_pulses_pct"] > 97.0 && m["template_corr_mean"] > 0.98, "{m:?}");
    }

    #[test]
    fn the_delay_from_the_heart_to_the_wrist() {
        let r: Vec<f64> = (0..20).map(|i| 1.0 + 0.8 * i as f64).collect();
        let pulses: Vec<(f64, f64)> = r.iter().map(|t| (t + 0.2, t + 0.36)).collect();
        let (t, foot, peak) = pulse_arrival_time(&r, &pulses, 0.6);
        assert_eq!(t.len(), 20);
        assert!(foot.iter().all(|d| (d - 0.2).abs() < 1e-9) && peak.iter().all(|d| (d - 0.36).abs() < 1e-9));
        // a heartbeat without a pulse is left out
        let (t, _, _) = pulse_arrival_time(&r, &pulses[..15], 0.6);
        assert_eq!(t.len(), 15);
    }
}
