//! Respiration pack: breath detection, rate and depth, breath-by-breath timing, apnoea events,
//! and respiration derived from PPG or ECG amplitude/frequency modulation.

use fiduwave_dsp::iir::{FilterKind, butter, sosfiltfilt};
use fiduwave_dsp::peaks::{PeakOptions, find_peaks};
use fiduwave_dsp::stats;
use fiduwave_dsp::{DspError, DspResult};
use serde::{Deserialize, Serialize};
use std::collections::BTreeMap;

#[derive(Debug, Clone, PartialEq, Serialize, Deserialize, Default)]
pub struct Breaths {
    /// Peak (end-inspiration) sample indices.
    pub peaks: Vec<usize>,
    /// Trough (end-expiration) indices between peaks.
    pub troughs: Vec<usize>,
    pub rate_bpm: f64,
    pub rate_spectral_bpm: f64,
    pub mean_amplitude: f64,
    pub amplitude_cv: f64,
    /// Breath-to-breath interval variability (SD of intervals, s).
    pub interval_sd_s: f64,
    pub mean_ti_s: f64,
    pub mean_te_s: f64,
    pub filtered: Vec<f64>,
}

/// Detect breaths in a respiration signal (belt, airflow, impedance): band-pass 0.05–1 Hz, peaks at
/// least `min_breath_s` apart with prominence ≥ `prominence_fraction` of the signal SD.
pub fn breaths(resp: &[f64], fs: f64, min_breath_s: f64, prominence_fraction: f64) -> DspResult<Breaths> {
    if resp.len() < (10.0 * fs) as usize {
        return Err(DspError::TooShort { needed: (10.0 * fs) as usize, got: resp.len() });
    }
    let sos = butter(2, FilterKind::Bandpass, &[0.05, (1.0f64).min(0.45 * fs)], fs)?;
    let f = sosfiltfilt(&sos, resp)?;
    let sd = stats::std(&f, 0);
    let opts = PeakOptions {
        min_distance: Some(((min_breath_s * fs) as usize).max(1)),
        min_prominence: Some(prominence_fraction * sd),
        ..Default::default()
    };
    let peaks = find_peaks(&f, &opts);
    let neg: Vec<f64> = f.iter().map(|v| -v).collect();
    let mut troughs = Vec::new();
    for w in peaks.windows(2) {
        let i = fiduwave_dsp::peaks::argmax_in(&neg, w[0], w[1]);
        troughs.push(i);
    }
    let intervals: Vec<f64> = peaks.windows(2).map(|w| (w[1] - w[0]) as f64 / fs).collect();
    let rate = if intervals.is_empty() { f64::NAN } else { 60.0 / stats::mean(&intervals) };
    let spectral =
        fiduwave_dsp::spectral::dominant_frequency(&f, fs, 0.05, 1.0, ((60.0 * fs) as usize).min(f.len())).map(|v| v * 60.0).unwrap_or(f64::NAN);
    let amps: Vec<f64> = peaks.windows(2).zip(&troughs).map(|(w, &t)| f[w[0]] - f[t]).collect();
    let mut ti = Vec::new();
    let mut te = Vec::new();
    for (k, w) in peaks.windows(2).enumerate() {
        let t = troughs[k];
        te.push((t - w[0]) as f64 / fs);
        ti.push((w[1] - t) as f64 / fs);
    }
    Ok(Breaths {
        rate_bpm: rate,
        rate_spectral_bpm: spectral,
        mean_amplitude: if amps.is_empty() { f64::NAN } else { stats::mean(&amps) },
        amplitude_cv: if amps.len() > 1 { stats::std(&amps, 1) / stats::mean(&amps) } else { f64::NAN },
        interval_sd_s: if intervals.len() > 1 { stats::std(&intervals, 1) } else { f64::NAN },
        mean_ti_s: if ti.is_empty() { f64::NAN } else { stats::mean(&ti) },
        mean_te_s: if te.is_empty() { f64::NAN } else { stats::mean(&te) },
        peaks,
        troughs,
        filtered: f,
    })
}

/// Instantaneous respiratory rate (breaths/min) per sample, interpolated between breaths.
pub fn rate_signal(peaks: &[usize], fs: f64, n: usize) -> Vec<f64> {
    crate::ecg_more::heart_rate_signal(peaks, fs, n)
}

/// Apnoea-like events: gaps between breaths longer than `max_gap_s`, or stretches where the
/// breathing amplitude falls below `amplitude_fraction` of the median amplitude for ≥ `max_gap_s`.
/// Returns `(start_s, duration_s, kind)`.
pub fn apnoea_events(b: &Breaths, fs: f64, max_gap_s: f64, amplitude_fraction: f64) -> Vec<(f64, f64, String)> {
    let mut out = Vec::new();
    for w in b.peaks.windows(2) {
        let gap = (w[1] - w[0]) as f64 / fs;
        if gap > max_gap_s {
            out.push((w[0] as f64 / fs, gap, "no breath detected".into()));
        }
    }
    let amps: Vec<f64> = b.peaks.windows(2).zip(&b.troughs).map(|(w, &t)| b.filtered[w[0]] - b.filtered[t]).collect();
    if amps.len() > 4 {
        let med = stats::median(&amps);
        let mut start: Option<usize> = None;
        for (k, a) in amps.iter().enumerate() {
            let low = *a < amplitude_fraction * med;
            match (low, start) {
                (true, None) => start = Some(k),
                (false, Some(s)) => {
                    let dur = (b.peaks[k] - b.peaks[s]) as f64 / fs;
                    if dur >= max_gap_s {
                        out.push((b.peaks[s] as f64 / fs, dur, "shallow breathing".into()));
                    }
                    start = None;
                }
                _ => {}
            }
        }
    }
    out.sort_by(|a, b| a.0.total_cmp(&b.0));
    out
}

/// Summary numbers for a report.
pub fn summary(b: &Breaths, duration_s: f64) -> BTreeMap<String, f64> {
    let mut m = BTreeMap::new();
    m.insert("n_breaths".into(), b.peaks.len() as f64);
    m.insert("rate_bpm".into(), b.rate_bpm);
    m.insert("rate_spectral_bpm".into(), b.rate_spectral_bpm);
    m.insert("mean_amplitude".into(), b.mean_amplitude);
    m.insert("amplitude_cv".into(), b.amplitude_cv);
    m.insert("interval_sd_s".into(), b.interval_sd_s);
    m.insert("mean_ti_s".into(), b.mean_ti_s);
    m.insert("mean_te_s".into(), b.mean_te_s);
    m.insert("ti_te_ratio".into(), b.mean_ti_s / b.mean_te_s);
    m.insert("duration_s".into(), duration_s);
    m
}

/// Respiration derived from a pulse-type signal (PPG or ECG) by amplitude modulation of the
/// beat peaks (AM), frequency modulation (FM, from beat intervals) or baseline wander (BW).
/// Returns a regularly sampled respiratory waveform at 4 Hz and the dominant rate in breaths/min.
pub fn derived_from_beats(x: &[f64], fs: f64, beats: &[usize], method: &str) -> Option<(Vec<f64>, f64, f64)> {
    if beats.len() < 6 {
        return None;
    }
    // where beats were left out, the time between two marks is not the length of one beat
    let usual = stats::median(&beats.windows(2).map(|w| (w[1] - w[0]) as f64).collect::<Vec<_>>());
    let pairs: Vec<&[usize]> = beats.windows(2).filter(|w| ((w[1] - w[0]) as f64) < 1.6 * usual).collect();
    let (t, y): (Vec<f64>, Vec<f64>) = match method {
        "fm" => (pairs.iter().map(|w| w[1] as f64 / fs).collect(), pairs.iter().map(|w| (w[1] - w[0]) as f64 / fs).collect()),
        "bw" => {
            // baseline: mean of each beat-to-beat segment
            let t: Vec<f64> = pairs.iter().map(|w| 0.5 * (w[0] + w[1]) as f64 / fs).collect();
            let y: Vec<f64> = pairs.iter().map(|w| x[w[0]..w[1]].iter().sum::<f64>() / (w[1] - w[0]) as f64).collect();
            (t, y)
        }
        _ => (beats.iter().map(|&b| b as f64 / fs).collect(), beats.iter().map(|&b| x[b]).collect()),
    };
    if t.len() < 4 {
        return None;
    }
    let fs_out = 4.0;
    let n = ((t[t.len() - 1] - t[0]) * fs_out) as usize;
    if n < 40 {
        return None;
    }
    let xq: Vec<f64> = (0..n).map(|i| t[0] + i as f64 / fs_out).collect();
    let yq = fiduwave_dsp::interp::pchip(&t, &y, &xq).ok()?;
    let d = fiduwave_dsp::detrend_linear(&yq);
    let sos = butter(2, FilterKind::Bandpass, &[0.1, 0.7], fs_out).ok()?;
    let r = sosfiltfilt(&sos, &d).ok()?;
    let rate = fiduwave_dsp::spectral::dominant_frequency(&r, fs_out, 0.1, 0.7, r.len().min(240)).map(|f| f * 60.0)?;
    Some((r, fs_out, rate))
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn detects_breaths_and_rate() {
        let fs = 50.0;
        let r = crate::synth::synthetic_respiration(120.0, fs, 0.25, 1);
        let b = breaths(&r, fs, 1.0, 0.3).unwrap();
        assert!((b.rate_bpm - 15.0).abs() < 1.5, "{}", b.rate_bpm);
        assert!((b.rate_spectral_bpm - 15.0).abs() < 1.5, "{}", b.rate_spectral_bpm);
        assert!(b.peaks.len() > 25);
        let ev = apnoea_events(&b, fs, 10.0, 0.3);
        assert!(ev.is_empty(), "{ev:?}");
        let s = summary(&b, 120.0);
        assert!(s["ti_te_ratio"] > 0.3);
    }
}
