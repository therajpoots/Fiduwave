//! EEG pack: band powers, Hjorth parameters, re-referencing, epochs and ERPs, aperiodic (1/f)
//! fit, microstates, bad-channel detection, spectral edge frequency, sleep spindles and slow waves,
//! and automatic flagging of ICA artifact components.

use fiduwave_dsp::fir::Window;
use fiduwave_dsp::iir::{FilterKind, butter, sosfiltfilt};
use fiduwave_dsp::linalg::kmeans;
use fiduwave_dsp::nonlinear::hjorth;
use fiduwave_dsp::spectral::{Detrend, Scaling, Spectrum, welch};
use fiduwave_dsp::stats;
use fiduwave_dsp::{DspError, DspResult};
use serde::{Deserialize, Serialize};
use std::collections::BTreeMap;

/// Standard EEG bands (Hz).
pub const BANDS: [(&str, f64, f64); 6] =
    [("delta", 0.5, 4.0), ("theta", 4.0, 8.0), ("alpha", 8.0, 13.0), ("beta", 13.0, 30.0), ("gamma", 30.0, 45.0), ("high_gamma", 45.0, 80.0)];

/// Absolute and relative band powers, plus the common ratios, from a Welch spectrum.
pub fn band_powers(spec: &Spectrum, total_lo: f64, total_hi: f64) -> BTreeMap<String, f64> {
    let mut out = BTreeMap::new();
    let total = spec.band_power(total_lo, total_hi).max(1e-300);
    for (name, lo, hi) in BANDS {
        if hi > total_hi + 1e-9 {
            continue;
        }
        let p = spec.band_power(lo, hi);
        out.insert(format!("{name}_abs"), p);
        out.insert(format!("{name}_rel"), p / total);
    }
    out.insert("total_power".into(), total);
    if let (Some(t), Some(b)) = (out.get("theta_abs").copied(), out.get("beta_abs").copied()) {
        out.insert("theta_beta_ratio".into(), t / b.max(1e-300));
    }
    if let (Some(a), Some(b)) = (out.get("alpha_abs").copied(), out.get("beta_abs").copied()) {
        out.insert("alpha_beta_ratio".into(), a / b.max(1e-300));
    }
    if let (Some(d), Some(a)) = (out.get("delta_abs").copied(), out.get("alpha_abs").copied()) {
        out.insert("delta_alpha_ratio".into(), d / a.max(1e-300));
    }
    if let Some(f) = spec.peak_frequency(7.0, 14.0) {
        out.insert("alpha_peak_hz".into(), f);
    }
    out
}

/// Spectral edge frequency below which `fraction` (e.g. 0.95) of the power in `[lo, hi]` lies.
pub fn spectral_edge(spec: &Spectrum, lo: f64, hi: f64, fraction: f64) -> f64 {
    let total = spec.band_power(lo, hi);
    let mut acc = 0.0;
    for i in 1..spec.freqs_hz.len() {
        let (f0, f1) = (spec.freqs_hz[i - 1], spec.freqs_hz[i]);
        if f1 < lo || f0 > hi {
            continue;
        }
        acc += 0.5 * (spec.power[i - 1] + spec.power[i]) * (f1 - f0);
        if acc >= fraction * total {
            return f1;
        }
    }
    hi
}

/// Hjorth activity, mobility and complexity.
pub fn hjorth_parameters(x: &[f64]) -> (f64, f64, f64) {
    hjorth(x)
}

/// Common average reference: subtract the mean across channels at every sample.
pub fn common_average_reference(channels: &[Vec<f64>]) -> Vec<Vec<f64>> {
    let n = channels.iter().map(|c| c.len()).min().unwrap_or(0);
    let k = channels.len().max(1) as f64;
    let mean: Vec<f64> = (0..n).map(|t| channels.iter().map(|c| c[t]).sum::<f64>() / k).collect();
    channels.iter().map(|c| (0..n).map(|t| c[t] - mean[t]).collect()).collect()
}

/// Re-reference every channel to one reference channel (or the mean of two, e.g. mastoids).
pub fn rereference(channels: &[Vec<f64>], reference: &[&[f64]]) -> Vec<Vec<f64>> {
    let n = channels.iter().map(|c| c.len()).min().unwrap_or(0);
    let k = reference.len().max(1) as f64;
    let r: Vec<f64> = (0..n).map(|t| reference.iter().map(|c| c[t]).sum::<f64>() / k).collect();
    channels.iter().map(|c| (0..n).map(|t| c[t] - r[t]).collect()).collect()
}

#[derive(Debug, Clone, PartialEq, Serialize, Deserialize, Default)]
pub struct Erp {
    pub t_s: Vec<f64>,
    pub average: Vec<f64>,
    pub sem: Vec<f64>,
    pub epochs: Vec<Vec<f64>>,
    pub n_rejected: usize,
    pub n_used: usize,
}

/// Event-locked epochs with baseline correction and amplitude rejection, averaged to an ERP.
pub fn erp(x: &[f64], fs: f64, event_times_s: &[f64], before_s: f64, after_s: f64, baseline_s: f64, reject_uv: Option<f64>) -> DspResult<Erp> {
    let before = (before_s * fs).round() as usize;
    let after = (after_s * fs).round() as usize;
    if before == 0 || after == 0 {
        return Err(DspError::InvalidArgument(format!(
            "at {fs} samples per second there is no sample before or after the event within this time; make the window longer"
        )));
    }
    let base = ((baseline_s * fs).round() as usize).min(before).max(1);
    let len = before + after;
    let mut epochs = Vec::new();
    let mut rejected = 0;
    for &t in event_times_s {
        let c = (t * fs).round();
        if c < before as f64 || c as usize + after > x.len() {
            continue;
        }
        let c = c as usize;
        let mut e: Vec<f64> = x[c - before..c + after].to_vec();
        let b = e[before - base..before].iter().sum::<f64>() / base as f64;
        for v in &mut e {
            *v -= b;
        }
        if let Some(thr) = reject_uv {
            if e.iter().any(|v| v.abs() > thr) {
                rejected += 1;
                continue;
            }
        }
        epochs.push(e);
    }
    if epochs.is_empty() {
        return Err(DspError::InvalidArgument("no usable epochs".into()));
    }
    let n = epochs.len() as f64;
    let average: Vec<f64> = (0..len).map(|i| epochs.iter().map(|e| e[i]).sum::<f64>() / n).collect();
    let sem: Vec<f64> = (0..len)
        .map(|i| {
            let col: Vec<f64> = epochs.iter().map(|e| e[i]).collect();
            stats::std(&col, 1) / n.sqrt()
        })
        .collect();
    let t_s: Vec<f64> = (0..len).map(|i| (i as f64 - before as f64) / fs).collect();
    Ok(Erp { t_s, average, sem, n_used: epochs.len(), epochs, n_rejected: rejected })
}

#[derive(Debug, Clone, PartialEq, Serialize, Deserialize, Default)]
pub struct Aperiodic {
    pub offset: f64,
    pub exponent: f64,
    pub r_squared: f64,
    /// Peaks above the aperiodic fit: (centre_hz, power_above_fit_log10, bandwidth_hz).
    pub peaks: Vec<(f64, f64, f64)>,
    pub fit_log10: Vec<f64>,
}

/// Aperiodic (1/f) component in the spirit of FOOOF (Donoghue et al. 2020), fixed mode:
/// `log10 P(f) = offset − exponent · log10 f`, fitted robustly by excluding bins far above the
/// first fit, then peaks are read from the residual.
pub fn aperiodic_fit(spec: &Spectrum, lo: f64, hi: f64) -> DspResult<Aperiodic> {
    let idx: Vec<usize> =
        (0..spec.freqs_hz.len()).filter(|&i| spec.freqs_hz[i] >= lo.max(1e-6) && spec.freqs_hz[i] <= hi && spec.power[i] > 0.0).collect();
    if idx.len() < 8 {
        return Err(DspError::TooShort { needed: 8, got: idx.len() });
    }
    let lf: Vec<f64> = idx.iter().map(|&i| spec.freqs_hz[i].log10()).collect();
    let lp: Vec<f64> = idx.iter().map(|&i| spec.power[i].log10()).collect();
    let fit1 = stats::linregress(&lf, &lp);
    // robust refit on bins below the first fit + a small margin (peaks are excluded)
    let resid: Vec<f64> = (0..lf.len()).map(|i| lp[i] - (fit1.intercept + fit1.slope * lf[i])).collect();
    let thr = stats::percentile(&resid, 40.0);
    let keep: Vec<usize> = (0..lf.len()).filter(|&i| resid[i] <= thr.max(0.0)).collect();
    let fit = if keep.len() >= 4 {
        stats::linregress(&keep.iter().map(|&i| lf[i]).collect::<Vec<_>>(), &keep.iter().map(|&i| lp[i]).collect::<Vec<_>>())
    } else {
        fit1
    };
    let fit_log10: Vec<f64> = lf.iter().map(|f| fit.intercept + fit.slope * f).collect();
    let resid: Vec<f64> = (0..lf.len()).map(|i| lp[i] - fit_log10[i]).collect();
    let sd = stats::std(&resid, 1);
    let mut peaks = Vec::new();
    let mut i = 1;
    while i + 1 < resid.len() {
        if resid[i] > resid[i - 1] && resid[i] >= resid[i + 1] && resid[i] > 2.0 * sd {
            let half = resid[i] / 2.0;
            let mut a = i;
            while a > 0 && resid[a] > half {
                a -= 1;
            }
            let mut b = i;
            while b + 1 < resid.len() && resid[b] > half {
                b += 1;
            }
            peaks.push((spec.freqs_hz[idx[i]], resid[i], spec.freqs_hz[idx[b]] - spec.freqs_hz[idx[a]]));
        }
        i += 1;
    }
    Ok(Aperiodic { offset: fit.intercept, exponent: -fit.slope, r_squared: fit.r_squared, peaks, fit_log10 })
}

#[derive(Debug, Clone, PartialEq, Serialize, Deserialize, Default)]
pub struct Microstates {
    /// Template maps (k × channels), unit length.
    pub templates: Vec<Vec<f64>>,
    /// Label per sample (−1 = unassigned).
    pub labels: Vec<i32>,
    pub gfp: Vec<f64>,
    pub explained_variance: f64,
    pub mean_duration_ms: Vec<f64>,
    pub coverage: Vec<f64>,
}

/// EEG microstates: polarity-invariant k-means on the maps at global-field-power peaks, then
/// back-fitting every sample to the best template (Pascual-Marqui et al. 1995).
pub fn microstates(channels: &[Vec<f64>], fs: f64, k: usize, seed: u64) -> DspResult<Microstates> {
    let nch = channels.len();
    let n = channels.iter().map(|c| c.len()).min().unwrap_or(0);
    if nch < 4 || n < 100 {
        return Err(DspError::InvalidArgument("microstates need at least 4 channels and 100 samples".into()));
    }
    let car = common_average_reference(channels);
    let gfp: Vec<f64> = (0..n).map(|t| (car.iter().map(|c| c[t] * c[t]).sum::<f64>() / nch as f64).sqrt()).collect();
    let peaks = fiduwave_dsp::peaks::find_peaks(&gfp, &fiduwave_dsp::peaks::PeakOptions { min_distance: Some(2), ..Default::default() });
    let maps: Vec<Vec<f64>> = peaks
        .iter()
        .map(|&t| {
            let m: Vec<f64> = car.iter().map(|c| c[t]).collect();
            let norm = m.iter().map(|v| v * v).sum::<f64>().sqrt().max(1e-12);
            m.iter().map(|v| v / norm).collect()
        })
        .collect();
    if maps.len() < k * 5 {
        return Err(DspError::TooShort { needed: k * 5, got: maps.len() });
    }
    let km = kmeans(&maps, k, 100, seed, true)?;
    let templates: Vec<Vec<f64>> = km
        .centroids
        .iter()
        .map(|c| {
            let norm = c.iter().map(|v| v * v).sum::<f64>().sqrt().max(1e-12);
            c.iter().map(|v| v / norm).collect()
        })
        .collect();
    let mut labels = vec![-1i32; n];
    let mut explained = 0.0;
    let mut total = 0.0;
    for t in 0..n {
        let m: Vec<f64> = car.iter().map(|c| c[t]).collect();
        let norm = m.iter().map(|v| v * v).sum::<f64>().sqrt();
        if norm <= 1e-12 {
            continue;
        }
        let mut best = (0usize, 0.0f64);
        for (i, tpl) in templates.iter().enumerate() {
            let c = m.iter().zip(tpl).map(|(a, b)| a * b).sum::<f64>().abs() / norm;
            if c > best.1 {
                best = (i, c);
            }
        }
        labels[t] = best.0 as i32;
        explained += (best.1 * gfp[t]).powi(2);
        total += gfp[t] * gfp[t];
    }
    let mut durations = vec![Vec::new(); k];
    let mut coverage = vec![0usize; k];
    let mut run_start = 0;
    for t in 1..=n {
        if t == n || labels[t] != labels[run_start] {
            if labels[run_start] >= 0 {
                durations[labels[run_start] as usize].push((t - run_start) as f64 / fs * 1000.0);
                coverage[labels[run_start] as usize] += t - run_start;
            }
            run_start = t;
        }
    }
    Ok(Microstates {
        templates,
        labels,
        gfp,
        explained_variance: if total > 0.0 { explained / total } else { 0.0 },
        mean_duration_ms: durations.iter().map(|d| if d.is_empty() { 0.0 } else { stats::mean(d) }).collect(),
        coverage: coverage.iter().map(|c| *c as f64 / n as f64).collect(),
    })
}

/// Bad-channel flags: variance far from the median (robust z > `z_thr`), flat channels, or
/// low correlation with the other channels (< `corr_thr`). Returns `(flags, reasons)`.
pub fn bad_channels(channels: &[Vec<f64>], z_thr: f64, corr_thr: f64) -> (Vec<bool>, Vec<String>) {
    let k = channels.len();
    let vars: Vec<f64> = channels.iter().map(|c| stats::variance(c, 0).max(0.0).ln().max(-50.0)).collect();
    let z = stats::robust_zscore(&vars);
    let mut flags = vec![false; k];
    let mut reasons = vec![String::new(); k];
    for i in 0..k {
        if stats::variance(&channels[i], 0) < 1e-12 {
            flags[i] = true;
            reasons[i] = "flat".into();
            continue;
        }
        if z[i].abs() > z_thr {
            flags[i] = true;
            reasons[i] = if z[i] > 0.0 { "high variance".into() } else { "low variance".into() };
            continue;
        }
        if k >= 3 {
            let mut best = 0.0f64;
            for j in 0..k {
                if i != j {
                    best = best.max(stats::pearson(&channels[i], &channels[j]).r.abs());
                }
            }
            if best < corr_thr {
                flags[i] = true;
                reasons[i] = "uncorrelated".into();
            }
        }
    }
    (flags, reasons)
}

/// Sleep spindles: sigma-band (11–16 Hz) envelope above `thr_sd` SDs of its own level for
/// 0.5–3 s. Returns `(start_s, duration_s, peak_frequency_hz)` per event.
pub fn spindles(x: &[f64], fs: f64, thr_sd: f64) -> DspResult<Vec<(f64, f64, f64)>> {
    let sos = butter(4, FilterKind::Bandpass, &[11.0, (16.0f64).min(0.45 * fs)], fs)?;
    let sigma = sosfiltfilt(&sos, x)?;
    let env = fiduwave_dsp::transforms::envelope(&sigma);
    let env = fiduwave_dsp::smooth::moving_average(&env, ((0.1 * fs) as usize).max(1));
    let thr = stats::mean(&env) + thr_sd * stats::std(&env, 0);
    let mut out = Vec::new();
    let mut start: Option<usize> = None;
    for i in 0..env.len() {
        let above = env[i] > thr;
        match (above, start) {
            (true, None) => start = Some(i),
            (false, Some(s)) => {
                let dur = (i - s) as f64 / fs;
                if (0.5..=3.0).contains(&dur) {
                    let seg = &sigma[s..i];
                    let f = fiduwave_dsp::spectral::dominant_frequency(seg, fs, 10.0, 17.0, seg.len()).unwrap_or(13.0);
                    out.push((s as f64 / fs, dur, f));
                }
                start = None;
            }
            _ => {}
        }
    }
    Ok(out)
}

/// Slow waves: negative half-waves of the 0.5–2 Hz signal with amplitude below `min_amp`
/// (signal units, e.g. −40 µV) lasting 0.25–1 s. Returns `(time_of_trough_s, amplitude)`.
pub fn slow_waves(x: &[f64], fs: f64, min_amp: f64) -> DspResult<Vec<(f64, f64)>> {
    let sos = butter(2, FilterKind::Bandpass, &[0.5, 2.0], fs)?;
    let sw = sosfiltfilt(&sos, x)?;
    let mut out = Vec::new();
    let mut i = 1;
    while i < sw.len() {
        if sw[i - 1] >= 0.0 && sw[i] < 0.0 {
            let start = i;
            let mut j = i;
            while j < sw.len() && sw[j] < 0.0 {
                j += 1;
            }
            let dur = (j - start) as f64 / fs;
            if (0.25..=1.0).contains(&dur) {
                let trough = (start..j).min_by(|a, b| sw[*a].total_cmp(&sw[*b])).unwrap();
                if sw[trough] <= -min_amp.abs() {
                    out.push((trough as f64 / fs, sw[trough]));
                }
            }
            i = j.max(i + 1);
        } else {
            i += 1;
        }
    }
    Ok(out)
}

/// Heuristic artifact flags for ICA components: slow waves that all point the same way (blinks), a
/// few moments far above all others (electrode pops), or mostly high frequencies (muscle). Brain
/// activity that swells and calms down also has a high kurtosis, but it swings both ways and has no
/// moment that stands alone.
pub fn flag_artifact_components(sources: &[Vec<f64>], fs: f64) -> Vec<(bool, String, f64)> {
    sources
        .iter()
        .map(|s| {
            let k = stats::kurtosis(s);
            let lean = stats::skewness(s).abs();
            let (mean, sd) = (stats::mean(s), stats::std(s, 0).max(1e-300));
            let top = s.iter().map(|v| ((v - mean) / sd).abs()).fold(0.0, f64::max);
            let spec = welch(s, fs, Window::Hann, ((2.0 * fs) as usize).min(s.len()), None, None, Detrend::Constant, Scaling::Density).ok();
            let (lowf, highf) = match &spec {
                Some(sp) => (
                    sp.band_power(0.5, 3.0) / sp.band_power(0.5, fs / 2.0 - 1.0).max(1e-300),
                    sp.band_power(30.0, (fs / 2.0 - 1.0).max(31.0)) / sp.band_power(0.5, fs / 2.0 - 1.0).max(1e-300),
                ),
                None => (0.0, 0.0),
            };
            if k > 5.0 && lowf > 0.5 && lean > 1.2 {
                (true, "blink-like (slow waves to one side)".into(), k)
            } else if k > 8.0 && top > 8.0 {
                (true, "spiky (single moments far above the rest)".into(), k)
            } else if highf > 0.6 {
                (true, "muscle-like (high-frequency dominant)".into(), k)
            } else {
                (false, "kept".into(), k)
            }
        })
        .collect()
}

#[cfg(test)]
mod tests {
    use super::*;
    use std::f64::consts::PI;

    #[test]
    fn band_powers_and_aperiodic() {
        let fs = 250.0;
        let mut rng = crate::Rng::new(5);
        // 1/f noise approximated by integrated white noise + alpha tone
        let mut acc = 0.0;
        let x: Vec<f64> = (0..25000)
            .map(|i| {
                acc = 0.98 * acc + rng.normal();
                acc + 3.0 * (2.0 * PI * 10.0 * i as f64 / fs).sin()
            })
            .collect();
        let spec = welch(&x, fs, Window::Hann, 1000, None, None, Detrend::Constant, Scaling::Density).unwrap();
        let bp = band_powers(&spec, 0.5, 45.0);
        assert!(bp["alpha_rel"] > bp["beta_rel"], "{bp:?}");
        assert!((bp["alpha_peak_hz"] - 10.0).abs() < 0.5);
        let ap = aperiodic_fit(&spec, 1.0, 40.0).unwrap();
        assert!(ap.exponent > 0.3, "{}", ap.exponent);
        assert!(ap.peaks.iter().any(|p| (p.0 - 10.0).abs() < 1.0), "{:?}", ap.peaks);
        assert!(spectral_edge(&spec, 0.5, 45.0, 0.95) > spectral_edge(&spec, 0.5, 45.0, 0.5));
    }

    #[test]
    fn erp_and_microstates() {
        let fs = 200.0;
        let n = 20000;
        let mut rng = crate::Rng::new(7);
        let events: Vec<f64> = (1..90).map(|k| k as f64 * 1.1).collect();
        let mut x: Vec<f64> = (0..n).map(|_| rng.normal()).collect();
        for &e in &events {
            let c = (e * fs) as usize;
            for k in 0..40 {
                if c + 20 + k < n {
                    x[c + 20 + k] += 5.0 * (PI * k as f64 / 40.0).sin();
                }
            }
        }
        let r = erp(&x, fs, &events, 0.1, 0.4, 0.1, Some(50.0)).unwrap();
        let peak_t = r.t_s[r.average.iter().enumerate().max_by(|a, b| a.1.total_cmp(b.1)).unwrap().0];
        assert!((peak_t - 0.2).abs() < 0.05, "{peak_t}");
        // microstates: 4 channels with two alternating topographies
        let ch: Vec<Vec<f64>> = (0..4)
            .map(|c| {
                (0..4000)
                    .map(|t| {
                        let state = (t / 50) % 2;
                        let map = if state == 0 { [1.0, -1.0, 0.5, -0.5] } else { [0.3, 0.3, -1.0, -1.0] };
                        map[c] * (2.0 * PI * 10.0 * t as f64 / fs).sin() + 0.05 * rng.normal()
                    })
                    .collect()
            })
            .collect();
        let ms = microstates(&ch, fs, 2, 1).unwrap();
        assert!(ms.explained_variance > 0.8, "{}", ms.explained_variance);
        let (flags, _) = bad_channels(&ch, 3.0, 0.1);
        assert!(flags.iter().all(|f| !f));
    }
}
