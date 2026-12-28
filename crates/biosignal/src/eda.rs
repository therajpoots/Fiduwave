//! EDA pack: tonic/phasic decomposition (high-pass or smoothed-median methods), skin conductance
//! response detection with onset/peak/amplitude/rise/recovery, event-related SCR and simple
//! artifact checks.

use fiduwave_dsp::iir::{FilterKind, butter, sosfiltfilt};
use fiduwave_dsp::peaks::{PeakOptions, find_peaks};
use fiduwave_dsp::smooth::{moving_average, moving_median};
use fiduwave_dsp::stats;
use fiduwave_dsp::{DspError, DspResult};
use serde::{Deserialize, Serialize};
use std::collections::BTreeMap;

#[derive(Debug, Clone, Copy, PartialEq, Eq, Serialize, Deserialize)]
#[serde(rename_all = "snake_case")]
pub enum TonicMethod {
    /// Phasic = high-pass 0.05 Hz (Butterworth, zero phase); tonic = the remainder.
    Highpass,
    /// Tonic = running median (default 8 s) smoothed by a moving average; phasic = EDA − tonic.
    SmoothMedian,
}

impl TonicMethod {
    pub fn parse(s: &str) -> Option<TonicMethod> {
        match s.trim().to_ascii_lowercase().as_str() {
            "highpass" | "high_pass" => Some(TonicMethod::Highpass),
            "smooth_median" | "median" => Some(TonicMethod::SmoothMedian),
            _ => None,
        }
    }
}

/// Returns `(tonic, phasic)`.
pub fn decompose(eda: &[f64], fs: f64, method: TonicMethod, cutoff_hz: f64, median_s: f64) -> DspResult<(Vec<f64>, Vec<f64>)> {
    if eda.len() < (4.0 * fs) as usize {
        return Err(DspError::TooShort { needed: (4.0 * fs) as usize, got: eda.len() });
    }
    match method {
        TonicMethod::Highpass => {
            let sos = butter(2, FilterKind::Highpass, &[cutoff_hz.max(0.001)], fs)?;
            let phasic = sosfiltfilt(&sos, eda)?;
            let tonic: Vec<f64> = eda.iter().zip(&phasic).map(|(a, b)| a - b).collect();
            Ok((tonic, phasic))
        }
        TonicMethod::SmoothMedian => {
            let w = ((median_s * fs).round() as usize).max(3) | 1;
            let med = moving_median(eda, w);
            let tonic = moving_average(&med, ((fs * 2.0) as usize).max(1));
            let phasic: Vec<f64> = eda.iter().zip(&tonic).map(|(a, b)| a - b).collect();
            Ok((tonic, phasic))
        }
    }
}

#[derive(Debug, Clone, PartialEq, Serialize, Deserialize, Default)]
pub struct Scr {
    pub onset_s: f64,
    pub peak_s: f64,
    pub amplitude: f64,
    pub rise_time_s: f64,
    /// Time from the peak to 50% recovery (NaN when not reached).
    pub half_recovery_s: f64,
}

/// Skin conductance responses from the phasic signal: the signal is smoothed with a 0.25-s moving
/// average, peaks with prominence ≥ `min_amplitude` (µS) at least `min_distance_s` apart are kept,
/// and the onset is the last point before the peak where the rise has not yet reached 10% of the
/// amplitude.
pub fn detect_scr(phasic: &[f64], fs: f64, min_amplitude: f64, min_distance_s: f64) -> Vec<Scr> {
    let sm = moving_average(phasic, ((0.25 * fs) as usize).max(1));
    let opts = PeakOptions { min_distance: Some(((min_distance_s * fs) as usize).max(1)), min_prominence: Some(min_amplitude), ..Default::default() };
    let peaks = find_peaks(&sm, &opts);
    let mut out = Vec::new();
    for &p in &peaks {
        // trough: minimum within the previous 10 s
        let back = p.saturating_sub((10.0 * fs) as usize);
        let trough = (back..=p).min_by(|a, b| sm[*a].total_cmp(&sm[*b])).unwrap_or(p);
        let amplitude = sm[p] - sm[trough];
        if amplitude < min_amplitude {
            continue;
        }
        let mut onset = trough;
        for i in trough..p {
            if sm[i] - sm[trough] >= 0.1 * amplitude {
                onset = i;
                break;
            }
        }
        let half = sm[trough] + 0.5 * amplitude;
        let mut half_rec = f64::NAN;
        for i in p..(p + (20.0 * fs) as usize).min(sm.len()) {
            if sm[i] <= half {
                half_rec = (i - p) as f64 / fs;
                break;
            }
        }
        out.push(Scr {
            onset_s: onset as f64 / fs,
            peak_s: p as f64 / fs,
            amplitude,
            rise_time_s: (p - onset) as f64 / fs,
            half_recovery_s: half_rec,
        });
    }
    out
}

/// Summary of detected SCRs and tonic level.
pub fn summary(tonic: &[f64], scrs: &[Scr], duration_s: f64) -> BTreeMap<String, f64> {
    let mut m = BTreeMap::new();
    m.insert("scr_count".into(), scrs.len() as f64);
    m.insert("scr_per_min".into(), scrs.len() as f64 / (duration_s / 60.0).max(1e-9));
    let amps: Vec<f64> = scrs.iter().map(|s| s.amplitude).collect();
    m.insert("scr_mean_amplitude".into(), if amps.is_empty() { 0.0 } else { stats::mean(&amps) });
    m.insert("scr_max_amplitude".into(), if amps.is_empty() { 0.0 } else { stats::max(&amps) });
    let rises: Vec<f64> = scrs.iter().map(|s| s.rise_time_s).collect();
    m.insert("scr_mean_rise_s".into(), if rises.is_empty() { f64::NAN } else { stats::mean(&rises) });
    m.insert("scl_mean".into(), stats::mean(tonic));
    m.insert("scl_min".into(), stats::min(tonic));
    m.insert("scl_max".into(), stats::max(tonic));
    m.insert("scl_slope_per_min".into(), {
        let t: Vec<f64> = (0..tonic.len()).map(|i| i as f64 / tonic.len().max(1) as f64 * duration_s / 60.0).collect();
        stats::linregress(&t, tonic).slope
    });
    m
}

/// Event-related SCR: the largest SCR with onset between `window_s.0` and `window_s.1` after each
/// event. Returns amplitude per event (0 when none) and the response rate.
pub fn event_related(scrs: &[Scr], event_times_s: &[f64], window_s: (f64, f64)) -> (Vec<f64>, f64) {
    let amps: Vec<f64> = event_times_s
        .iter()
        .map(|&e| scrs.iter().filter(|s| s.onset_s >= e + window_s.0 && s.onset_s <= e + window_s.1).map(|s| s.amplitude).fold(0.0, f64::max))
        .collect();
    let rate = if amps.is_empty() { 0.0 } else { amps.iter().filter(|a| **a > 0.0).count() as f64 / amps.len() as f64 };
    (amps, rate)
}

/// Simple artifact checks for EDA: values outside the physiological range, rapid drops
/// (electrode detachment) and flat segments. Returns `(fraction_bad, reasons)`.
pub fn artifacts(eda: &[f64], fs: f64) -> (f64, Vec<(f64, f64, String)>) {
    let mut bad = vec![false; eda.len()];
    let mut reasons = Vec::new();
    let w = ((fs * 1.0) as usize).max(2);
    let mut i = 0;
    while i + w <= eda.len() {
        let seg = &eda[i..i + w];
        let reason = if seg.iter().any(|v| *v < 0.01 || *v > 60.0) {
            Some("out of range (0.01–60 µS)")
        } else if (seg[w - 1] - seg[0]).abs() > 2.0 {
            Some("rapid jump > 2 µS/s")
        } else if stats::std(seg, 0) < 1e-6 && i > 0 {
            Some("flat")
        } else {
            None
        };
        if let Some(r) = reason {
            for b in bad.iter_mut().skip(i).take(w) {
                *b = true;
            }
            reasons.push((i as f64 / fs, w as f64 / fs, r.to_string()));
        }
        i += w;
    }
    (bad.iter().filter(|b| **b).count() as f64 / eda.len().max(1) as f64, reasons)
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn finds_synthetic_scrs() {
        let fs = 32.0;
        let (eda, truth) = crate::synth::synthetic_eda(120.0, fs, 15.0, 2);
        for method in [TonicMethod::Highpass, TonicMethod::SmoothMedian] {
            let (tonic, phasic) = decompose(&eda, fs, method, 0.05, 8.0).unwrap();
            let scrs = detect_scr(&phasic, fs, 0.02, 1.0);
            let found = truth.iter().filter(|t| scrs.iter().any(|s| (s.onset_s - **t).abs() < 2.5)).count();
            assert!(found as f64 >= 0.7 * truth.len() as f64, "{:?} found {found} of {} ({} detected)", method, truth.len(), scrs.len());
            let m = summary(&tonic, &scrs, 120.0);
            assert!(m["scr_count"] > 0.0);
        }
    }
}
