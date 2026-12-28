//! ECG: Pan–Tompkins QRS detection, beat refinement, signal quality index,
//! ECG-derived respiration and template (average) beats.

use fiduwave_dsp::DspResult;
use fiduwave_dsp::fir::Window;
use fiduwave_dsp::iir::{FilterKind, butter, sosfiltfilt};
use fiduwave_dsp::peaks::argmax_in;
use fiduwave_dsp::smooth::moving_average_causal;
use fiduwave_dsp::spectral::{Detrend, Scaling, welch};
use fiduwave_signal_model::{QualityLabel, QualityStrip};
use serde::{Deserialize, Serialize};

/// Parameters of the Pan–Tompkins detector. Defaults follow Pan & Tompkins (1985).
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct PanTompkinsParams {
    pub low_hz: f64,
    pub high_hz: f64,
    pub filter_order: usize,
    pub integration_ms: f64,
    pub refractory_ms: f64,
    /// Candidates closer than this to the previous beat are checked for T-wave slope.
    pub t_wave_ms: f64,
    /// Search-back factor on the average RR (1.66 in the original).
    pub search_back_factor: f64,
}

impl Default for PanTompkinsParams {
    fn default() -> Self {
        PanTompkinsParams {
            low_hz: 5.0,
            high_hz: 15.0,
            filter_order: 3,
            integration_ms: 150.0,
            refractory_ms: 200.0,
            t_wave_ms: 360.0,
            search_back_factor: 1.66,
        }
    }
}

#[derive(Debug, Clone, PartialEq, Serialize, Deserialize, Default)]
pub struct Detection {
    /// Sample indices of the refined R peaks.
    pub peaks: Vec<usize>,
    /// Peaks recovered by search-back.
    pub searchback_peaks: Vec<usize>,
    /// Polarity of the QRS (+1 or −1) that was assumed when refining.
    pub polarity: f64,
}

/// Band-pass (zero-phase), five-point derivative, squaring and moving-window integration.
pub fn preprocess(ecg: &[f64], fs: f64, p: &PanTompkinsParams) -> DspResult<(Vec<f64>, Vec<f64>)> {
    let nyq = fs / 2.0;
    let high = p.high_hz.min(nyq * 0.95);
    let sos = butter(p.filter_order, FilterKind::Bandpass, &[p.low_hz, high], fs)?;
    let filtered = sosfiltfilt(&sos, ecg)?;
    let n = filtered.len();
    let mut deriv = vec![0.0; n];
    for i in 2..n.saturating_sub(2) {
        deriv[i] = (2.0 * filtered[i + 2] + filtered[i + 1] - filtered[i - 1] - 2.0 * filtered[i - 2]) / 8.0 * fs;
    }
    let squared: Vec<f64> = deriv.iter().map(|v| v * v).collect();
    let win = ((p.integration_ms / 1000.0 * fs).round() as usize).max(1);
    let integrated = moving_average_causal(&squared, win);
    Ok((filtered, integrated))
}

/// Sign of the dominant QRS deflection in the band-passed signal.
pub fn polarity(filtered: &[f64]) -> f64 {
    let n = filtered.len();
    if n == 0 {
        return 1.0;
    }
    let m = filtered.iter().sum::<f64>() / n as f64;
    let m3 = filtered.iter().map(|v| (v - m).powi(3)).sum::<f64>() / n as f64;
    if m3 < 0.0 { -1.0 } else { 1.0 }
}

/// Pan–Tompkins QRS detection.
pub fn pan_tompkins(ecg: &[f64], fs: f64, p: &PanTompkinsParams) -> DspResult<Detection> {
    let (filtered, integrated) = preprocess(ecg, fs, p)?;
    let n = integrated.len();
    let refractory = (p.refractory_ms / 1000.0 * fs).round() as usize;
    let t_wave = (p.t_wave_ms / 1000.0 * fs).round() as usize;
    let search_window = ((p.integration_ms / 1000.0 * fs).round() as usize).max(1);
    let pol = polarity(&filtered);
    let signed: Vec<f64> = filtered.iter().map(|v| v * pol).collect();

    // initial thresholds from the first two seconds (learning phase)
    let learn = (2.0 * fs) as usize;
    let learn = learn.min(n);
    let max_learn = integrated[..learn].iter().cloned().fold(0.0, f64::max);
    let mean_learn = integrated[..learn].iter().sum::<f64>() / learn.max(1) as f64;
    let mut spki = 0.25 * max_learn;
    let mut npki = 0.5 * mean_learn;
    let mut threshold1 = npki + 0.25 * (spki - npki);
    let mut threshold2 = 0.5 * threshold1;

    let mut qrs: Vec<usize> = Vec::new(); // peaks in the integrated signal
    let mut qrs_slopes: Vec<f64> = Vec::new();
    let mut searchback: Vec<usize> = Vec::new();
    let mut candidates: Vec<usize> = Vec::new(); // all local maxima
    let mut rr_recent: Vec<f64> = Vec::new();

    let slope_at = |i: usize| -> f64 {
        let a = i.saturating_sub(search_window);
        let b = (i + 1).min(n);
        signed[a..b].windows(2).map(|w| (w[1] - w[0]).abs()).fold(0.0, f64::max)
    };

    let mut i = 1;
    while i + 1 < n {
        if integrated[i] > integrated[i - 1] && integrated[i] >= integrated[i + 1] {
            let peak = i;
            candidates.push(peak);
            let since_last = qrs.last().map(|&q| peak - q).unwrap_or(usize::MAX);
            let mut is_qrs = false;
            if integrated[peak] > threshold1 && since_last > refractory {
                is_qrs = true;
                // T-wave discrimination: a close candidate with a much smaller slope is a T wave
                if since_last < t_wave {
                    if let Some(&prev_slope) = qrs_slopes.last() {
                        if slope_at(peak) < 0.5 * prev_slope {
                            is_qrs = false;
                        }
                    }
                }
            }
            if is_qrs {
                qrs.push(peak);
                qrs_slopes.push(slope_at(peak));
                spki = 0.125 * integrated[peak] + 0.875 * spki;
                if qrs.len() >= 2 {
                    rr_recent.push((qrs[qrs.len() - 1] - qrs[qrs.len() - 2]) as f64);
                    if rr_recent.len() > 8 {
                        rr_recent.remove(0);
                    }
                }
                // search back when the latest RR is too long
                if rr_recent.len() >= 2 {
                    let rr_avg = rr_recent.iter().sum::<f64>() / rr_recent.len() as f64;
                    let last_rr = *rr_recent.last().unwrap();
                    if last_rr > p.search_back_factor * rr_avg {
                        let prev = qrs[qrs.len() - 2];
                        let cur = qrs[qrs.len() - 1];
                        let mut best: Option<usize> = None;
                        for &c in candidates.iter().rev() {
                            if c <= prev + refractory {
                                break;
                            }
                            if c + refractory < cur && integrated[c] > threshold2 {
                                if best.map(|b| integrated[c] > integrated[b]).unwrap_or(true) {
                                    best = Some(c);
                                }
                            }
                        }
                        if let Some(b) = best {
                            qrs.insert(qrs.len() - 1, b);
                            qrs_slopes.insert(qrs_slopes.len() - 1, slope_at(b));
                            searchback.push(b);
                            spki = 0.25 * integrated[b] + 0.75 * spki;
                            rr_recent.pop();
                            rr_recent.push((b - prev) as f64);
                            rr_recent.push((cur - b) as f64);
                            if rr_recent.len() > 8 {
                                rr_recent.remove(0);
                            }
                        }
                    }
                }
            } else if since_last > refractory {
                npki = 0.125 * integrated[peak] + 0.875 * npki;
            }
            threshold1 = npki + 0.25 * (spki - npki);
            threshold2 = 0.5 * threshold1;
        }
        i += 1;
    }

    // refine: R peak = maximum of the signed band-passed ECG within the integration window before the MWI peak
    let mut peaks: Vec<usize> = qrs
        .iter()
        .map(|&q| {
            let a = q.saturating_sub(search_window);
            let b = (q + search_window / 3).min(n - 1);
            argmax_in(&signed, a, b)
        })
        .collect();
    peaks.sort_unstable();
    peaks.dedup();
    // enforce refractory after refinement
    let mut cleaned: Vec<usize> = Vec::with_capacity(peaks.len());
    for p_idx in peaks {
        if let Some(&last) = cleaned.last() {
            if p_idx - last < refractory {
                if signed[p_idx] > signed[last] {
                    *cleaned.last_mut().unwrap() = p_idx;
                }
                continue;
            }
        }
        cleaned.push(p_idx);
    }
    let searchback_refined: Vec<usize> =
        searchback.iter().map(|&q| argmax_in(&signed, q.saturating_sub(search_window), (q + search_window / 3).min(n - 1))).collect();
    Ok(Detection { peaks: cleaned, searchback_peaks: searchback_refined, polarity: pol })
}

/// Average beat around the R peaks (template), `before_s` and `after_s` around each peak.
pub fn template_beat(ecg: &[f64], fs: f64, peaks: &[usize], before_s: f64, after_s: f64) -> (Vec<f64>, Vec<f64>, usize) {
    let before = (before_s * fs).round() as usize;
    let after = (after_s * fs).round() as usize;
    let len = before + after;
    let mut acc = vec![0.0; len];
    let mut count = 0usize;
    for &p in peaks {
        if p >= before && p + after <= ecg.len() {
            for k in 0..len {
                acc[k] += ecg[p - before + k];
            }
            count += 1;
        }
    }
    if count > 0 {
        for v in acc.iter_mut() {
            *v /= count as f64;
        }
    }
    let t: Vec<f64> = (0..len).map(|k| (k as f64 - before as f64) / fs).collect();
    (t, acc, count)
}

#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct SqiParams {
    pub window_s: f64,
    pub good_threshold: f64,
    pub fair_threshold: f64,
}

impl Default for SqiParams {
    fn default() -> Self {
        SqiParams { window_s: 5.0, good_threshold: 0.7, fair_threshold: 0.4 }
    }
}

/// How well every beat looks like the median beat of the whole recording.
struct BeatShapes {
    places: Vec<usize>,
    corr: Vec<f64>,
    /// Peak-to-peak size of the median beat.
    size: f64,
    before: usize,
    after: usize,
}

fn beat_shapes(filtered: &[f64], peaks: &[usize], fs: f64) -> Option<BeatShapes> {
    let (before, after) = ((0.1 * fs) as usize, (0.15 * fs) as usize);
    let len = before + after;
    let places: Vec<usize> = peaks.iter().copied().filter(|&p| p >= before && p + after <= filtered.len()).collect();
    if places.len() < 3 || len < 8 {
        return None;
    }
    // a few hundred beats spread over the recording give the same median as all of them
    let stride = places.len().div_ceil(600);
    let mut column = Vec::new();
    let template: Vec<f64> = (0..len)
        .map(|k| {
            column.clear();
            column.extend(places.iter().step_by(stride).map(|p| filtered[p - before + k]));
            fiduwave_dsp::stats::percentile_in_place(&mut column, 50.0)
        })
        .collect();
    let size = fiduwave_dsp::stats::max(&template) - fiduwave_dsp::stats::min(&template);
    if !(size > 0.0) {
        return None;
    }
    let corr = places
        .iter()
        .map(|&p| fiduwave_dsp::stats::pearson(&filtered[p - before..p + after], &template).r)
        .map(|r| if r.is_finite() { r } else { 0.0 })
        .collect();
    Some(BeatShapes { places, corr, size, before, after })
}

/// ECG signal quality per window from two questions: do the beats look like the average beat of
/// the recording (template matching, Orphanidou et al. 2015), and is the signal calm between the
/// beats? The worse answer counts. Flat and missing windows score zero, clipping costs most of
/// the score. A window needs no noise-free reference, but rare wide beats lower its score too.
pub fn quality_strip(ecg: &[f64], fs: f64, p: &SqiParams) -> QualityStrip {
    let w = ((p.window_s * fs).round() as usize).max(8);
    let n_windows = ecg.len() / w;
    let global_max = ecg.iter().copied().fold(f64::NEG_INFINITY, f64::max);
    let global_min = ecg.iter().copied().fold(f64::INFINITY, f64::min);
    let global_range = (global_max - global_min).max(1e-12);
    let complete: Vec<f64> = ecg.iter().map(|v| if v.is_finite() { *v } else { 0.0 }).collect();
    let filtered = butter(2, FilterKind::Bandpass, &[0.5, 40.0f64.min(0.45 * fs)], fs)
        .and_then(|sos| sosfiltfilt(&sos, &complete))
        .unwrap_or_else(|_| complete.clone());
    let peaks = pan_tompkins(&complete, fs, &PanTompkinsParams::default()).map(|d| d.peaks).unwrap_or_default();
    let shapes = beat_shapes(&filtered, &peaks, fs);
    let typical_rr =
        if peaks.len() > 2 { fiduwave_dsp::stats::median(&peaks.windows(2).map(|b| (b[1] - b[0]) as f64).collect::<Vec<_>>()) } else { fs };
    let mut scores = Vec::with_capacity(n_windows);
    let mut labels = Vec::with_capacity(n_windows);
    for k in 0..n_windows {
        let (from, to) = (k * w, (k + 1) * w);
        let seg = &ecg[from..to];
        let m = seg.iter().sum::<f64>() / w as f64;
        let sd = (seg.iter().map(|v| (v - m).powi(2)).sum::<f64>() / w as f64).sqrt();
        if seg.iter().any(|v| !v.is_finite()) || sd < 1e-9 * global_range {
            scores.push(0.0);
            labels.push(QualityLabel::Missing);
            continue;
        }
        let mut score = match &shapes {
            None => 0.0,
            Some(s) => {
                let first = s.places.partition_point(|b| *b + s.after <= from);
                let near = &s.places[first..s.places.partition_point(|b| *b < to + s.before)];
                let mut beat = vec![false; w];
                for &b in near {
                    let (a, e) = ((b - s.before).max(from) - from, (b + s.after).min(to) - from);
                    beat[a..e].fill(true);
                }
                let calm: Vec<f64> = filtered[from..to].iter().zip(&beat).filter(|(_, b)| !**b).map(|(v, _)| *v).collect();
                let calm: &[f64] = if calm.len() * 10 > w { &calm } else { &filtered[from..to] };
                let noise = fiduwave_dsp::stats::std(calm, 0) / s.size;
                let calmness = ((0.35 - noise) / 0.2).clamp(0.0, 1.0);
                let inside: Vec<f64> = (first..first + near.len()).filter(|i| (from..to).contains(&s.places[*i])).map(|i| s.corr[i]).collect();
                let likeness = if !inside.is_empty() {
                    ((fiduwave_dsp::stats::percentile(&inside, 65.0) - 0.6) / 0.3).clamp(0.0, 1.0)
                } else if (w as f64) < 1.5 * typical_rr {
                    1.0
                } else {
                    0.0
                };
                likeness.min(calmness)
            }
        };
        let clipped = seg.iter().filter(|v| (**v - global_max).abs() < 1e-3 * global_range || (**v - global_min).abs() < 1e-3 * global_range).count();
        if clipped as f64 / w as f64 > 0.02 {
            score *= 0.3;
        }
        scores.push(score);
        labels.push(if score >= p.good_threshold {
            QualityLabel::Good
        } else if score >= p.fair_threshold {
            QualityLabel::Fair
        } else {
            QualityLabel::Poor
        });
    }
    QualityStrip { window_s: w as f64 / fs, scores, labels }
}

/// ECG-derived respiration: the R-peak height, which rises and falls with every breath because the
/// chest turns the heart and moves the electrodes, interpolated at 4 Hz. Returns the dominant
/// frequency in 0.08–0.8 Hz (breaths per second), the times and the interpolated series. The
/// frequency is NaN when no rhythm stands out: slow drift, or beats of changing shape, also move the
/// heights, and their strongest frequency is not a breathing rate.
pub fn derived_respiration(ecg: &[f64], fs: f64, peaks: &[usize]) -> Option<(f64, Vec<f64>, Vec<f64>)> {
    if peaks.len() < 8 {
        return None;
    }
    let t: Vec<f64> = peaks.iter().map(|&p| p as f64 / fs).collect();
    let amp: Vec<f64> = peaks.iter().map(|&p| ecg[p]).collect();
    let fi = 4.0;
    let grid: Vec<f64> = {
        let n = ((t[t.len() - 1] - t[0]) * fi).floor() as usize + 1;
        (0..n).map(|i| t[0] + i as f64 / fi).collect()
    };
    let series = fiduwave_dsp::interp::pchip(&t, &amp, &grid).ok()?;
    let nperseg = (fi * 60.0).min(series.len() as f64) as usize;
    let spec = welch(&series, fi, Window::Hann, nperseg.max(16), None, None, Detrend::Linear, Scaling::Density).ok()?;
    let (low, high) = (0.08, 0.8);
    let f = spec.peak_frequency(low, high)?;
    let step = fi / nperseg.max(16) as f64;
    let near = 2.5 * step.max(0.01);
    let share = spec.band_power(f - near, f + near) / spec.band_power(low, high).max(1e-300);
    let clear = f > low + 1.5 * step && f < high - 1.5 * step && share > 0.3;
    Some((if clear { f } else { f64::NAN }, grid, series))
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::synth::{EcgParams, synthetic_ecg};

    #[test]
    fn detects_synthetic_beats() {
        let fs = 250.0;
        let s = synthetic_ecg(&EcgParams { duration_s: 60.0, fs, hr_bpm: 70.0, noise_mv: 0.02, ..Default::default() });
        let det = pan_tompkins(&s.ecg, fs, &PanTompkinsParams::default()).unwrap();
        let truth = &s.r_peaks_idx;
        let tol = (0.05 * fs) as usize;
        let mut matched = 0;
        for &t in truth {
            if det.peaks.iter().any(|&p| p.abs_diff(t) <= tol) {
                matched += 1;
            }
        }
        let se = matched as f64 / truth.len() as f64;
        let ppv = matched as f64 / det.peaks.len().max(1) as f64;
        assert!(se > 0.97, "sensitivity {se}");
        assert!(ppv > 0.97, "ppv {ppv}");
    }

    #[test]
    fn quality_flags_flatline_and_noise() {
        let fs = 250.0;
        let s = synthetic_ecg(&EcgParams { duration_s: 30.0, fs, hr_bpm: 60.0, noise_mv: 0.01, ..Default::default() });
        let mut ecg = s.ecg.clone();
        for v in ecg.iter_mut().skip(2500).take(1250) {
            *v = 0.0;
        }
        let q = quality_strip(&ecg, fs, &SqiParams::default());
        assert_eq!(q.labels.len(), 6);
        assert_eq!(q.labels[2], QualityLabel::Missing);
        assert!(q.labels.iter().enumerate().all(|(i, l)| i == 2 || *l == QualityLabel::Good), "{q:?}");
        // muscle noise as strong as the heartbeats in the fourth window
        let mut noisy = s.ecg.clone();
        let mut rng = crate::Rng::new(4);
        for v in noisy.iter_mut().skip(3750).take(1250) {
            *v += rng.normal();
        }
        let q = quality_strip(&noisy, fs, &SqiParams::default());
        assert_eq!(q.labels[3], QualityLabel::Poor, "{q:?}");
        assert_eq!(q.labels.iter().filter(|l| **l == QualityLabel::Good).count(), 5, "{q:?}");
    }
}
