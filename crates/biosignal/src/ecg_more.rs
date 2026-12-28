//! ECG pack extensions: Hamilton–Tompkins and Elgendi QRS detectors, resting heart rate, heart
//! rate recovery, interval measurements from the template beat (QRS width, QT/QTc, PR, ST level),
//! beat classification by RR pattern and morphology, an arrhythmia screen for research use, and
//! an instantaneous heart-rate signal.

use crate::ecg::{Detection, template_beat};
use fiduwave_dsp::iir::{FilterKind, butter, sosfiltfilt};
use fiduwave_dsp::peaks::argmax_in;
use fiduwave_dsp::smooth::moving_average_causal;
use fiduwave_dsp::{DspError, DspResult};
use serde::{Deserialize, Serialize};
use std::collections::BTreeMap;

fn refine(ecg: &[f64], approx: &[usize], fs: f64, window_ms: f64, pol: f64) -> Vec<usize> {
    let w = ((window_ms / 1000.0 * fs).round() as usize).max(1);
    let signed: Vec<f64> = ecg.iter().map(|v| v * pol).collect();
    let mut out: Vec<usize> = approx.iter().map(|&p| argmax_in(&signed, p.saturating_sub(w), (p + w + 1).min(ecg.len()))).collect();
    out.sort_unstable();
    out.dedup();
    // a heart cannot beat twice within 200 ms: of two marks that moved together the higher one stays
    let refractory = (0.2 * fs).round() as usize;
    let mut kept: Vec<usize> = Vec::with_capacity(out.len());
    for p in out {
        match kept.last_mut() {
            Some(last) if p - *last < refractory => {
                if signed[p] > signed[*last] {
                    *last = p;
                }
            }
            _ => kept.push(p),
        }
    }
    kept
}

/// Hamilton & Tompkins (1986) detector: band-pass 8–16 Hz, absolute derivative, 80 ms moving
/// average, and the published decision rules. A peak needs to be the largest within 200 ms; within
/// 360 ms of a beat it also needs half of that beat's slope, or it counts as a T wave; the
/// threshold lies between the means of the last eight beats and of the last eight noise peaks; and
/// after 1.5 mean intervals without a beat the largest peak above half the threshold is taken.
pub fn hamilton(ecg: &[f64], fs: f64) -> DspResult<Detection> {
    let nyq = fs / 2.0;
    let sos = butter(2, FilterKind::Bandpass, &[8.0, (16.0f64).min(0.9 * nyq)], fs)?;
    let filt = sosfiltfilt(&sos, ecg)?;
    let n = filt.len();
    if n < (fs * 2.0) as usize {
        return Err(DspError::TooShort { needed: (fs * 2.0) as usize, got: n });
    }
    let slope: Vec<f64> = (0..n).map(|i| if i == 0 { 0.0 } else { (filt[i] - filt[i - 1]).abs() * fs }).collect();
    let w = ((0.08 * fs).round() as usize).max(1);
    let ma = moving_average_causal(&slope, w);
    let refractory = ((0.2 * fs).round() as usize).max(1);
    let candidates = fiduwave_dsp::peaks::find_peaks(&ma, &fiduwave_dsp::peaks::PeakOptions { min_distance: Some(refractory), ..Default::default() });
    let slope_of = |c: usize| slope[c.saturating_sub(w)..=c].iter().copied().fold(0.0, f64::max);
    let last_eight = |v: &[f64]| {
        let tail = &v[v.len().saturating_sub(8)..];
        tail.iter().sum::<f64>() / tail.len().max(1) as f64
    };
    // the first beat heights come from the largest peak of each of the first eight seconds
    let second = fs as usize;
    let mut beats: Vec<f64> = ma.chunks_exact(second.max(1)).take(8).map(|c| c.iter().copied().fold(0.0, f64::max)).collect();
    let mut noise: Vec<f64> = vec![0.0];
    let mut intervals: Vec<f64> = Vec::new();
    let mut peaks: Vec<usize> = Vec::new();
    let mut searchback: Vec<usize> = Vec::new();
    let mut last_slope = 0.0;
    // small peaks since the last beat, for the search back
    let mut waiting: Vec<usize> = Vec::new();
    let threshold = |beats: &[f64], noise: &[f64]| {
        let (q, m) = (last_eight(beats), last_eight(noise));
        m + 0.3125 * (q - m)
    };
    let not_t_wave = (0.36 * fs) as usize;
    for c in candidates {
        while let (Some(&last), false) = (peaks.last(), intervals.is_empty()) {
            if (c - last) as f64 <= 1.5 * last_eight(&intervals) {
                break;
            }
            let limit = 0.5 * threshold(&beats, &noise);
            let best = waiting.iter().copied().filter(|k| *k >= last + not_t_wave && ma[*k] > limit).max_by(|a, b| ma[*a].total_cmp(&ma[*b]));
            let Some(best) = best else { break };
            intervals.push((best - last) as f64);
            peaks.push(best);
            searchback.push(best);
            beats.push(ma[best]);
            last_slope = slope_of(best);
            waiting.retain(|k| *k > best);
        }
        let s = slope_of(c);
        if peaks.last().is_some_and(|l| c - l < not_t_wave) && s < 0.5 * last_slope {
            continue;
        }
        if ma[c] > threshold(&beats, &noise) {
            if let Some(&last) = peaks.last() {
                intervals.push((c - last) as f64);
            }
            peaks.push(c);
            beats.push(ma[c]);
            last_slope = s;
            waiting.clear();
        } else {
            noise.push(ma[c]);
            waiting.push(c);
        }
    }
    let pol = crate::ecg::polarity(&filt);
    // the averaging window looks back 80 ms: the R peak lies under it
    let centre = |v: &[usize]| v.iter().map(|p| p.saturating_sub(w / 2)).collect::<Vec<_>>();
    let refined = refine(ecg, &centre(&peaks), fs, 60.0, pol);
    let sb = refine(ecg, &centre(&searchback), fs, 60.0, pol);
    Ok(Detection { peaks: refined, searchback_peaks: sb, polarity: pol })
}

/// Elgendi et al. (2010) two-moving-average detector: band-pass 8–20 Hz, squaring, a QRS-width
/// moving average (97 ms) compared with a beat-width moving average (611 ms) plus an offset.
pub fn elgendi(ecg: &[f64], fs: f64) -> DspResult<Detection> {
    let nyq = fs / 2.0;
    let sos = butter(3, FilterKind::Bandpass, &[8.0, (20.0f64).min(0.9 * nyq)], fs)?;
    let filt = sosfiltfilt(&sos, ecg)?;
    let n = filt.len();
    if n < (fs * 2.0) as usize {
        return Err(DspError::TooShort { needed: (fs * 2.0) as usize, got: n });
    }
    let sq: Vec<f64> = filt.iter().map(|v| if *v > 0.0 { v * v } else { 0.0 }).collect();
    let w1 = ((0.097 * fs).round() as usize).max(1);
    let w2 = ((0.611 * fs).round() as usize).max(w1 + 1);
    let ma_qrs = centred_mean(&sq, w1);
    let ma_beat = centred_mean(&sq, w2);
    let z = sq.iter().sum::<f64>() / n as f64;
    let beta = 0.08;
    let alpha = beta * z;
    let mut blocks: Vec<(usize, usize)> = Vec::new();
    let mut start: Option<usize> = None;
    for i in 0..n {
        let thr = ma_beat[i] + alpha;
        if ma_qrs[i] > thr {
            if start.is_none() {
                start = Some(i);
            }
        } else if let Some(s) = start {
            if i - s >= w1 {
                blocks.push((s, i));
            }
            start = None;
        }
    }
    let mut peaks: Vec<usize> = blocks.iter().map(|(a, b)| argmax_in(&filt, *a, *b)).collect();
    // refractory 200 ms: keep the larger of two close peaks
    let refractory = (0.2 * fs).round() as usize;
    let mut i = 1;
    while i < peaks.len() {
        if peaks[i] - peaks[i - 1] < refractory {
            if filt[peaks[i]] > filt[peaks[i - 1]] {
                peaks.remove(i - 1);
            } else {
                peaks.remove(i);
            }
        } else {
            i += 1;
        }
    }
    let pol = crate::ecg::polarity(&filt);
    let refined = refine(ecg, &peaks, fs, 60.0, pol);
    Ok(Detection { peaks: refined, searchback_peaks: Vec::new(), polarity: pol })
}

fn centred_mean(x: &[f64], w: usize) -> Vec<f64> {
    let n = x.len();
    let half = w / 2;
    let mut cum = vec![0.0; n + 1];
    for i in 0..n {
        cum[i + 1] = cum[i] + x[i];
    }
    (0..n)
        .map(|i| {
            let a = i.saturating_sub(half);
            let b = (i + w - half).min(n);
            (cum[b] - cum[a]) / (b - a) as f64
        })
        .collect()
}

/// Instantaneous heart rate (bpm) at every sample, linearly interpolated between beats.
pub fn heart_rate_signal(peaks: &[usize], fs: f64, n: usize) -> Vec<f64> {
    let mut out = vec![f64::NAN; n];
    if peaks.len() < 2 {
        return out;
    }
    let t: Vec<f64> = peaks.windows(2).map(|w| 0.5 * (w[0] + w[1]) as f64 / fs).collect();
    let hr: Vec<f64> = peaks.windows(2).map(|w| 60.0 * fs / (w[1] - w[0]) as f64).collect();
    let xq: Vec<f64> = (0..n).map(|i| i as f64 / fs).collect();
    if let Ok(v) = fiduwave_dsp::interp::linear(&t, &hr, &xq) {
        for i in 0..n {
            let tt = xq[i];
            out[i] = if tt < t[0] {
                hr[0]
            } else if tt > t[t.len() - 1] {
                hr[hr.len() - 1]
            } else {
                v[i]
            };
        }
    }
    out
}

#[derive(Debug, Clone, PartialEq, Serialize, Deserialize, Default)]
pub struct RestingHr {
    /// Lowest mean heart rate over any `window_s` window (bpm).
    pub lowest_window_bpm: f64,
    /// Time of that window's start, seconds.
    pub lowest_window_start_s: f64,
    /// 5th percentile of the beat-to-beat heart rate (bpm).
    pub percentile5_bpm: f64,
    pub mean_bpm: f64,
    pub median_bpm: f64,
    pub n_windows: usize,
}

/// Resting heart rate estimates from beat times (seconds). `window_s` is usually 300 s
/// (5 min); for short recordings it is reduced to the recording length.
pub fn resting_heart_rate(beat_times_s: &[f64], window_s: f64) -> Option<RestingHr> {
    if beat_times_s.len() < 3 {
        return None;
    }
    let rr: Vec<f64> = beat_times_s.windows(2).map(|w| w[1] - w[0]).filter(|v| *v > 0.2 && *v < 3.0).collect();
    if rr.len() < 2 {
        return None;
    }
    let hr: Vec<f64> = rr.iter().map(|r| 60.0 / r).collect();
    let total = beat_times_s[beat_times_s.len() - 1] - beat_times_s[0];
    let window = window_s.min(total).max(10.0);
    let step = (window / 4.0).max(5.0);
    let mut best = (f64::INFINITY, 0.0);
    let mut n_windows = 0;
    let mut start = beat_times_s[0];
    while start + window <= beat_times_s[beat_times_s.len() - 1] + 1e-9 {
        let beats = beat_times_s.iter().filter(|t| **t >= start && **t <= start + window).count();
        if beats >= 5 {
            let bpm = (beats as f64 - 1.0) / window * 60.0;
            n_windows += 1;
            if bpm < best.0 {
                best = (bpm, start);
            }
        }
        start += step;
    }
    if n_windows == 0 {
        best = (fiduwave_dsp::stats::mean(&hr), beat_times_s[0]);
        n_windows = 1;
    }
    Some(RestingHr {
        lowest_window_bpm: best.0,
        lowest_window_start_s: best.1,
        percentile5_bpm: fiduwave_dsp::stats::percentile(&hr, 5.0),
        mean_bpm: fiduwave_dsp::stats::mean(&hr),
        median_bpm: fiduwave_dsp::stats::median(&hr),
        n_windows,
    })
}

/// Heart-rate recovery: peak HR (bpm, 10-s average) and the drop one and two minutes after the
/// peak (or after `end_exercise_s` when given).
pub fn heart_rate_recovery(peaks: &[usize], fs: f64, end_exercise_s: Option<f64>) -> Option<(f64, f64, f64)> {
    let n = peaks.last().copied()? + 1;
    let hr = heart_rate_signal(peaks, fs, n);
    let ten = (10.0 * fs) as usize;
    let mut sums = Vec::with_capacity(n + 1);
    sums.push(0.0);
    for v in &hr {
        sums.push(sums[sums.len() - 1] + v);
    }
    let smooth: Vec<f64> = (0..n)
        .map(|i| {
            let (a, b) = (i.saturating_sub(ten / 2), (i + ten / 2).max(i + 1).min(n));
            (sums[b] - sums[a]) / (b - a) as f64
        })
        .collect();
    let peak_idx = match end_exercise_s {
        Some(t) => ((t * fs) as usize).min(n - 1),
        None => (0..n).filter(|i| smooth[*i].is_finite()).max_by(|a, b| smooth[*a].total_cmp(&smooth[*b]))?,
    };
    let peak = smooth[peak_idx];
    let at = |s: f64| -> Option<f64> {
        let i = peak_idx + (s * fs) as usize;
        if i < n { Some(smooth[i]) } else { None }
    };
    let one = at(60.0).map(|v| peak - v).unwrap_or(f64::NAN);
    let two = at(120.0).map(|v| peak - v).unwrap_or(f64::NAN);
    Some((peak, one, two))
}

#[derive(Debug, Clone, PartialEq, Serialize, Deserialize, Default)]
pub struct Intervals {
    pub qrs_ms: f64,
    pub qt_ms: f64,
    pub qtc_bazett_ms: f64,
    pub qtc_fridericia_ms: f64,
    pub pr_ms: f64,
    /// ST level 80 ms after J point relative to the PR segment, in signal units.
    pub st_level: f64,
    pub mean_rr_ms: f64,
    pub n_beats: usize,
    /// Template beat time axis and values.
    pub template_t: Vec<f64>,
    pub template: Vec<f64>,
}

/// Interval measurements from the average beat. Uses slope thresholds on the template, so it
/// needs a wide-band ECG (0.05–40 Hz or wider; rule ECG-001).
pub fn intervals(ecg: &[f64], fs: f64, peaks: &[usize]) -> Option<Intervals> {
    if peaks.len() < 3 {
        return None;
    }
    let (t, tmpl, count) = template_beat(ecg, fs, peaks, 0.30, 0.50);
    if count < 3 {
        return None;
    }
    let r = (0.30 * fs).round() as usize;
    let n = tmpl.len();
    let slope: Vec<f64> = (0..n).map(|i| if i == 0 || i + 1 >= n { 0.0 } else { (tmpl[i + 1] - tmpl[i - 1]) * fs / 2.0 }).collect();
    let max_slope = slope[r.saturating_sub((0.06 * fs) as usize)..(r + (0.06 * fs) as usize).min(n)].iter().map(|v| v.abs()).fold(0.0, f64::max);
    let thr = 0.1 * max_slope.max(1e-12);
    // QRS onset: walk back from R until slope stays below threshold for 10 ms
    let hold = ((0.01 * fs) as usize).max(1);
    let mut onset = r;
    let mut quiet = 0;
    for i in (0..r).rev() {
        if slope[i].abs() < thr {
            quiet += 1
        } else {
            quiet = 0
        }
        if quiet >= hold {
            onset = i + hold;
            break;
        }
        onset = i;
    }
    let mut offset = r;
    quiet = 0;
    for i in r..n {
        if slope[i].abs() < thr {
            quiet += 1
        } else {
            quiet = 0
        }
        if quiet >= hold {
            offset = i - hold;
            break;
        }
        offset = i;
    }
    let qrs_ms = (offset as f64 - onset as f64) / fs * 1000.0;
    // T end: after the T peak (largest |deflection| 150–400 ms after R), the tangent method
    let t_search_a = (r + (0.15 * fs) as usize).min(n - 1);
    let t_search_b = (r + (0.45 * fs) as usize).min(n - 1);
    let baseline = tmpl[onset.saturating_sub((0.04 * fs) as usize)..onset.max(1)].iter().sum::<f64>()
        / onset.saturating_sub(onset.saturating_sub((0.04 * fs) as usize)).max(1) as f64;
    let t_peak = (t_search_a..t_search_b).max_by(|a, b| (tmpl[*a] - baseline).abs().total_cmp(&(tmpl[*b] - baseline).abs())).unwrap_or(t_search_a);
    let (mut steep_i, mut steep) = (t_peak, 0.0);
    for i in t_peak..(t_peak + (0.12 * fs) as usize).min(n - 1) {
        if slope[i].abs() > steep {
            steep = slope[i].abs();
            steep_i = i;
        }
    }
    let t_end = if steep > 0.0 {
        let s = slope[steep_i];
        // tangent intersects the baseline: x = i + (baseline - y)/s
        let x = steep_i as f64 + (baseline - tmpl[steep_i]) / s;
        x.clamp(t_peak as f64, (n - 1) as f64)
    } else {
        t_peak as f64
    };
    let qt_ms = (t_end - onset as f64) / fs * 1000.0;
    let rr_s: Vec<f64> = peaks.windows(2).map(|w| (w[1] - w[0]) as f64 / fs).collect();
    let mean_rr = rr_s.iter().sum::<f64>() / rr_s.len() as f64;
    let qtc_b = qt_ms / mean_rr.sqrt();
    let qtc_f = qt_ms / mean_rr.cbrt();
    // P onset: largest hump 80–250 ms before QRS onset
    let p_a = onset.saturating_sub((0.25 * fs) as usize);
    let p_b = onset.saturating_sub((0.05 * fs) as usize).max(p_a + 1);
    let p_peak = (p_a..p_b).max_by(|a, b| (tmpl[*a] - baseline).total_cmp(&(tmpl[*b] - baseline))).unwrap_or(p_a);
    let p_amp = tmpl[p_peak] - baseline;
    let mut p_onset = p_peak;
    for i in (p_a..p_peak).rev() {
        if (tmpl[i] - baseline).abs() < 0.1 * p_amp.abs() {
            p_onset = i;
            break;
        }
        p_onset = i;
    }
    let pr_ms = if p_amp.abs() > 1e-12 { (onset as f64 - p_onset as f64) / fs * 1000.0 } else { f64::NAN };
    let j80 = (offset + (0.08 * fs) as usize).min(n - 1);
    let st_level = tmpl[j80] - baseline;
    Some(Intervals {
        qrs_ms,
        qt_ms,
        qtc_bazett_ms: qtc_b,
        qtc_fridericia_ms: qtc_f,
        pr_ms,
        st_level,
        mean_rr_ms: mean_rr * 1000.0,
        n_beats: count,
        template_t: t,
        template: tmpl,
    })
}

#[derive(Debug, Clone, Copy, PartialEq, Eq, Serialize, Deserialize)]
#[serde(rename_all = "snake_case")]
pub enum BeatClass {
    Normal,
    Premature,
    /// Premature with a compensatory pause and a different shape: ventricular-like.
    PrematureWide,
    Late,
    Unknown,
}

impl BeatClass {
    pub fn as_str(&self) -> &'static str {
        match self {
            BeatClass::Normal => "N",
            BeatClass::Premature => "premature",
            BeatClass::PrematureWide => "premature_wide",
            BeatClass::Late => "late",
            BeatClass::Unknown => "?",
        }
    }
}

/// Classify beats from the RR pattern and the correlation with the template beat.
/// Research screening only; it is not a diagnosis.
pub fn classify_beats(ecg: &[f64], fs: f64, peaks: &[usize]) -> Vec<BeatClass> {
    let n = peaks.len();
    if n < 4 {
        return vec![BeatClass::Unknown; n];
    }
    let (_, tmpl, _) = template_beat(ecg, fs, peaks, 0.10, 0.15);
    let before = (0.10 * fs).round() as usize;
    let after = (0.15 * fs).round() as usize;
    let rr: Vec<f64> = peaks.windows(2).map(|w| (w[1] - w[0]) as f64 / fs).collect();
    let mut out = vec![BeatClass::Unknown; n];
    for i in 1..n - 1 {
        let prev_rr = rr[i - 1];
        let next_rr = rr[i];
        // local reference RR: median of the surrounding 8 intervals
        let a = i.saturating_sub(4);
        let b = (i + 4).min(rr.len());
        let local = fiduwave_dsp::stats::median(&rr[a..b]);
        let corr = if peaks[i] >= before && peaks[i] + after <= ecg.len() {
            let seg = &ecg[peaks[i] - before..peaks[i] + after];
            fiduwave_dsp::stats::pearson(seg, &tmpl).r
        } else {
            1.0
        };
        out[i] = if prev_rr < 0.8 * local && next_rr > 1.15 * local && corr < 0.8 {
            BeatClass::PrematureWide
        } else if prev_rr < 0.8 * local {
            BeatClass::Premature
        } else if prev_rr > 1.5 * local {
            BeatClass::Late
        } else {
            BeatClass::Normal
        };
    }
    out
}

/// Arrhythmia screen for research use: irregularity statistics, ectopic burden, pauses,
/// bradycardia/tachycardia fractions. Returns named numbers; no diagnosis is made.
pub fn arrhythmia_screen(ecg: &[f64], fs: f64, peaks: &[usize]) -> BTreeMap<String, f64> {
    let mut m = BTreeMap::new();
    if peaks.len() < 4 {
        return m;
    }
    let rr: Vec<f64> = peaks.windows(2).map(|w| (w[1] - w[0]) as f64 / fs).collect();
    let hr: Vec<f64> = rr.iter().map(|r| 60.0 / r).collect();
    let n = rr.len() as f64;
    let diffs: Vec<f64> = rr.windows(2).map(|w| w[1] - w[0]).collect();
    let rmssd = (diffs.iter().map(|d| d * d).sum::<f64>() / diffs.len().max(1) as f64).sqrt();
    let mean_rr = rr.iter().sum::<f64>() / n;
    let cv = fiduwave_dsp::stats::std(&rr, 1) / mean_rr;
    // turning point ratio (random series ≈ 2/3)
    let turning = rr.windows(3).filter(|w| (w[1] > w[0] && w[1] > w[2]) || (w[1] < w[0] && w[1] < w[2])).count() as f64 / (n - 2.0).max(1.0);
    let classes = classify_beats(ecg, fs, peaks);
    let premature = classes.iter().filter(|c| matches!(c, BeatClass::Premature | BeatClass::PrematureWide)).count() as f64;
    let wide = classes.iter().filter(|c| matches!(c, BeatClass::PrematureWide)).count() as f64;
    let pauses = rr.iter().filter(|r| **r > 2.0).count() as f64;
    m.insert("irregularity_rmssd_ms".into(), rmssd * 1000.0);
    m.insert("irregularity_cv".into(), cv);
    m.insert("turning_point_ratio".into(), turning);
    m.insert("shannon_entropy_rr".into(), fiduwave_dsp::nonlinear::shannon_entropy(&rr, 16));
    m.insert("premature_beats_pct".into(), 100.0 * premature / n);
    m.insert("wide_premature_beats_pct".into(), 100.0 * wide / n);
    m.insert("pauses_over_2s".into(), pauses);
    m.insert("bradycardia_pct".into(), 100.0 * hr.iter().filter(|h| **h < 50.0).count() as f64 / n);
    m.insert("tachycardia_pct".into(), 100.0 * hr.iter().filter(|h| **h > 100.0).count() as f64 / n);
    // the extremes over five beats in a row: a single wrong mark must not decide them
    let run = rr.len().min(5);
    let over_run: Vec<f64> = rr.windows(run).map(|w| 60.0 * run as f64 / w.iter().sum::<f64>()).collect();
    m.insert("max_hr_bpm".into(), over_run.iter().copied().fold(0.0, f64::max));
    m.insert("min_hr_bpm".into(), over_run.iter().copied().fold(f64::INFINITY, f64::min));
    // AF evidence score: irregular (CV > 0.1), random (TPR near 0.67) and no dominant RR
    let af_like = if cv > 0.1 && (turning - 0.667).abs() < 0.15 { 1.0 } else { 0.0 };
    m.insert("af_like_irregularity".into(), af_like);
    m
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::synth::{EcgParams, synthetic_ecg};

    #[test]
    fn hamilton_and_elgendi_find_synthetic_beats() {
        let p = EcgParams { duration_s: 60.0, fs: 250.0, noise_mv: 0.02, ..Default::default() };
        let s = synthetic_ecg(&p);
        for det in [hamilton(&s.ecg, 250.0).unwrap(), elgendi(&s.ecg, 250.0).unwrap()] {
            assert!(det.peaks.windows(2).all(|w| w[1] - w[0] >= 50), "two beats within 200 ms");
            let truth: Vec<f64> = s.r_peaks_idx.iter().map(|&i| i as f64 / 250.0).collect();
            let found: Vec<f64> = det.peaks.iter().map(|&i| i as f64 / 250.0).collect();
            let score = crate::bench::score(&truth, &found, 50.0);
            assert!(score.sensitivity > 0.97 && score.ppv > 0.97, "{score:?}");
        }
    }

    #[test]
    fn rhr_intervals_and_screen() {
        let p = EcgParams { duration_s: 120.0, fs: 250.0, noise_mv: 0.01, ..Default::default() };
        let s = synthetic_ecg(&p);
        let times: Vec<f64> = s.r_peaks_idx.iter().map(|&i| i as f64 / 250.0).collect();
        let r = resting_heart_rate(&times, 60.0).unwrap();
        assert!(r.lowest_window_bpm > 40.0 && r.lowest_window_bpm < 120.0);
        let iv = intervals(&s.ecg, 250.0, &s.r_peaks_idx).unwrap();
        assert!(iv.qrs_ms > 40.0 && iv.qrs_ms < 160.0, "{}", iv.qrs_ms);
        assert!(iv.qt_ms > 250.0 && iv.qt_ms < 500.0, "{}", iv.qt_ms);
        let m = arrhythmia_screen(&s.ecg, 250.0, &s.r_peaks_idx);
        assert!(m["premature_beats_pct"] < 5.0, "{m:?}");
        let hr = heart_rate_signal(&s.r_peaks_idx, 250.0, s.ecg.len());
        assert!(hr[5000] > 40.0 && hr[5000] < 120.0);
        let rec = heart_rate_recovery(&s.r_peaks_idx, 250.0, None).unwrap();
        assert!(rec.0 > 40.0);
    }
}
