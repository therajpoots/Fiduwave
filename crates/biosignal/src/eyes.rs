//! Eyes: blinks, saccades and fixations from electrodes or from an eye tracker, and the size of the
//! pupil.

use fiduwave_dsp::iir::{FilterKind, butter, sosfiltfilt};
use fiduwave_dsp::peaks::{PeakOptions, crossings, find_peaks, prominences};
use fiduwave_dsp::{DspError, DspResult, smooth, stats};

#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Blink {
    pub peak: usize,
    pub start_s: f64,
    pub end_s: f64,
    /// Height above the level around it.
    pub height: f64,
}

/// The level of a signal without its short events: a running median, made at a low rate and put back
/// on the original samples.
fn slow_level(x: &[f64], fs: f64, window_s: f64) -> Vec<f64> {
    let step = ((fs / 25.0) as usize).max(1);
    let few: Vec<f64> = x.chunks(step).map(stats::median).collect();
    let level = smooth::moving_median(&few, ((window_s * fs / step as f64) as usize).max(3));
    (0..x.len())
        .map(|i| {
            let at = ((i as f64 - 0.5 * (step as f64 - 1.0)) / step as f64).clamp(0.0, (level.len() - 1) as f64);
            let k = (at as usize).min(level.len().saturating_sub(2));
            let next = level.get(k + 1).copied().unwrap_or(level[k]);
            level[k] + (at - k as f64) * (next - level[k])
        })
        .collect()
}

/// The usual height of a blink among hills of all kinds: the largest hills belong together as long as
/// the next one reaches a third of their median. One or two far larger ones are artifacts.
fn usual_height(heights: &[f64]) -> f64 {
    let mut sorted = heights.to_vec();
    sorted.sort_by(|a, b| b.total_cmp(a));
    let mut start = 0;
    for i in 1..sorted.len() {
        if sorted[i] < 0.35 * stats::median(&sorted[start..i]) {
            if i - start >= 3 {
                return stats::median(&sorted[start..i]);
            }
            start = i;
        }
    }
    stats::median(&sorted[start..])
}

/// Blinks in a vertical EOG or a frontal EEG channel: single hills `k` robust standard deviations
/// high that last as long as a blink. The sign of the hills does not matter. Returns the blinks and
/// the signal without its slow level.
pub fn blinks(x: &[f64], fs: f64, k: f64, min_ms: f64, max_ms: f64) -> DspResult<(Vec<Blink>, Vec<f64>)> {
    if x.len() < (3.0 * fs) as usize {
        return Err(DspError::TooShort { needed: (3.0 * fs) as usize, got: x.len() });
    }
    let calm = if fs > 30.0 { sosfiltfilt(&butter(3, FilterKind::Lowpass, &[10.0], fs)?, x)? } else { x.to_vec() };
    let level = slow_level(&calm, fs, 2.0);
    let mut y: Vec<f64> = calm.iter().zip(&level).map(|(a, b)| a - b).collect();
    if stats::percentile(&y, 99.5) < -stats::percentile(&y, 0.5) {
        y.iter_mut().for_each(|v| *v = -*v);
    }
    // half of the samples lie below the median of the absolute values, blinks or not
    let noise = stats::median(&y.iter().map(|v| v.abs()).collect::<Vec<_>>()) / 0.6745;
    let options = PeakOptions {
        min_height: Some(k * noise),
        min_distance: Some(((0.15 * fs) as usize).max(1)),
        wlen: Some((2.0 * fs) as usize),
        ..Default::default()
    };
    let peaks = find_peaks(&y, &options);
    let heights = prominences(&y, &peaks, options.wlen);
    let usual = usual_height(&heights);
    let half: Vec<f64> = peaks.iter().zip(&heights).map(|(p, h)| y[*p] - 0.5 * h).collect();
    let found = peaks
        .iter()
        .zip(crossings(&y, &peaks, &half))
        .zip(&heights)
        .filter(|((_, (a, b)), h)| (min_ms..=max_ms).contains(&(1000.0 * (b - a) / fs)) && **h > 0.35 * usual)
        .map(|((p, (a, b)), h)| Blink { peak: *p, start_s: a / fs, end_s: b / fs, height: *h })
        .collect();
    Ok((found, y))
}

#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Saccade {
    pub start: usize,
    pub end: usize,
    pub amplitude: f64,
    pub peak_speed: f64,
    /// Direction in degrees: 0 to the right, 90 up.
    pub direction: f64,
}

/// Saccades by their speed (Engbert & Kliegl 2003): faster than `lambda` times the median-based
/// spread of the speed, for at least `min_ms`. `y` may be missing. Speeds are in units per second.
pub fn saccades(x: &[f64], y: Option<&[f64]>, fs: f64, lambda: f64, min_ms: f64, join_ms: f64) -> DspResult<(Vec<Saccade>, Vec<f64>)> {
    let n = y.map_or(x.len(), |y| y.len().min(x.len()));
    // the mean slope over about 12 ms; at 500 samples a second these are the five points of the paper
    let k = ((0.004 * fs).round() as usize).max(2);
    if n < 20 * k {
        return Err(DspError::TooShort { needed: 20 * k, got: n });
    }
    let speed = |v: &[f64]| -> Vec<f64> {
        (0..n)
            .map(|i| if i < k || i + k >= n { 0.0 } else { (1..=k).map(|j| v[i + j] - v[i - j]).sum::<f64>() * fs / (k * (k + 1)) as f64 })
            .collect()
    };
    let spread = |v: &[f64]| {
        let squares: Vec<f64> = v.iter().map(|a| a * a).collect();
        (stats::median(&squares) - stats::median(v).powi(2)).max(1e-300).sqrt()
    };
    let vx = speed(x);
    let vy = y.map(speed);
    let (ex, ey) = (lambda * spread(&vx), vy.as_ref().map_or(1.0, |v| lambda * spread(v)));
    let fast = |i: usize| (vx[i] / ex).powi(2) + vy.as_ref().map_or(0.0, |v| (v[i] / ey).powi(2)) > 1.0;
    let mut runs: Vec<(usize, usize)> = Vec::new();
    let mut i = 0;
    while i < n {
        if !fast(i) {
            i += 1;
            continue;
        }
        let start = i;
        while i < n && fast(i) {
            i += 1;
        }
        match runs.last_mut() {
            Some(last) if 1000.0 * (start - last.1) as f64 / fs < join_ms => last.1 = i,
            _ => runs.push((start, i)),
        }
    }
    let speeds: Vec<f64> = (0..n).map(|i| vx[i].hypot(vy.as_ref().map_or(0.0, |v| v[i]))).collect();
    let found = runs
        .into_iter()
        .filter(|(a, b)| 1000.0 * (b - a) as f64 / fs >= min_ms)
        .map(|(a, b)| {
            let end = b.min(n - 1);
            let (dx, dy) = (x[end] - x[a], y.map_or(0.0, |y| y[end] - y[a]));
            Saccade {
                start: a,
                end,
                amplitude: dx.hypot(dy),
                peak_speed: speeds[a..b].iter().copied().fold(0.0, f64::max),
                direction: dy.atan2(dx).to_degrees(),
            }
        })
        .collect();
    Ok((found, speeds))
}

/// The pupil without blinks: samples that are missing, zero or change faster than a pupil can
/// (Kret & Sjak-Shie 2019) are taken out with 50 ms around them; gaps up to `max_gap_s` are bridged.
/// Returns the signal (longer gaps stay empty) and the share of valid samples.
pub fn clean_pupil(x: &[f64], fs: f64, k_mad: f64, max_gap_s: f64) -> (Vec<f64>, f64) {
    let n = x.len();
    let mut good: Vec<bool> = x.iter().map(|v| v.is_finite() && *v > 0.0).collect();
    let slope = |i: usize| -> Option<f64> {
        let step = |a: usize, b: usize| (good[a] && good[b]).then(|| (x[b] - x[a]).abs() * fs);
        let left = i.checked_sub(1).and_then(|h| step(h, i));
        let right = (i + 1 < n).then(|| step(i, i + 1)).flatten();
        match (left, right) {
            (Some(a), Some(b)) => Some(a.max(b)),
            (a, b) => a.or(b),
        }
    };
    let slopes: Vec<Option<f64>> = (0..n).map(slope).collect();
    let known: Vec<f64> = slopes.iter().flatten().copied().collect();
    let middle = stats::median(&known);
    let limit = middle + k_mad * stats::median(&known.iter().map(|v| (v - middle).abs()).collect::<Vec<_>>());
    for i in 0..n {
        if slopes[i].is_some_and(|s| s > limit && limit > 0.0) {
            good[i] = false;
        }
    }
    let room = (0.05 * fs).round() as usize;
    let bad: Vec<usize> = (0..n).filter(|i| !good[*i]).collect();
    for i in bad {
        good[i.saturating_sub(room)..(i + room + 1).min(n)].fill(false);
    }
    let valid = good.iter().filter(|g| **g).count() as f64 / n.max(1) as f64;
    let mut out: Vec<f64> = x.iter().zip(&good).map(|(v, g)| if *g { *v } else { f64::NAN }).collect();
    let mut last: Option<usize> = None;
    for i in 0..n {
        if !good[i] {
            continue;
        }
        if let Some(l) = last.filter(|l| i - l > 1 && (i - l) as f64 / fs <= max_gap_s) {
            for j in l + 1..i {
                out[j] = out[l] + (out[i] - out[l]) * (j - l) as f64 / (i - l) as f64;
            }
        }
        last = Some(i);
    }
    (out, valid)
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::demo::{DemoOptions, recording};

    #[test]
    fn blinks_and_saccades_of_the_electrodes() {
        let rec = recording("eyes", &DemoOptions::default()).unwrap();
        let vertical = rec.channel("EOG vertical").unwrap();
        let truth: Vec<f64> = rec.events.iter().filter(|e| e.label == "blink").map(|e| e.time_s).collect();
        let (found, _) = blinks(&vertical.data, vertical.fs, 5.0, 50.0, 500.0).unwrap();
        let hit = truth.iter().filter(|t| found.iter().any(|b| (b.peak as f64 / vertical.fs - **t).abs() < 0.2)).count();
        assert_eq!((hit, found.len()), (truth.len(), truth.len()), "{found:?}");
        let (gx, gy) = (rec.channel("Gaze x").unwrap(), rec.channel("Gaze y").unwrap());
        let jumps: Vec<f64> = rec.events.iter().filter(|e| e.label == "target jumps").map(|e| e.time_s).collect();
        let (s, _) = saccades(&gx.data, Some(&gy.data), gx.fs, 6.0, 12.0, 20.0).unwrap();
        let large: Vec<&Saccade> = s.iter().filter(|s| s.amplitude > 3.0).collect();
        assert_eq!(large.len(), jumps.len(), "{large:?}");
        for (s, t) in large.iter().zip(&jumps) {
            let late = s.start as f64 / gx.fs - t;
            assert!((0.12..0.3).contains(&late), "the eye follows after {late} s");
            // the main sequence: a jump of 10 degrees reaches some 300 to 450 degrees a second
            assert!(s.peak_speed > 80.0 && s.peak_speed < 700.0, "{s:?}");
        }
    }

    /// The five-point slope of the paper: v = (x2 + x1 - x-1 - x-2) / (6 dt).
    #[test]
    fn a_ramp_has_its_slope() {
        let fs = 500.0;
        let mut x = vec![0.0; 1000];
        for (i, v) in x.iter_mut().enumerate() {
            *v = 1e-4 * ((i * 37) % 11) as f64 + if i < 500 { 0.0 } else { ((i - 500) as f64 / fs * 200.0).min(8.0) };
        }
        let (s, speed) = saccades(&x, None, fs, 6.0, 12.0, 20.0).unwrap();
        assert_eq!(s.len(), 1);
        assert!((s[0].amplitude - 8.0).abs() < 0.1 && (speed[510] - 200.0).abs() < 1.0 && s[0].direction.abs() < 1.0);
    }

    #[test]
    fn the_pupil_without_blinks() {
        let rec = recording("pupil", &DemoOptions::default()).unwrap();
        let ch = &rec.channels[0];
        let blinked = ch.data.iter().filter(|v| **v <= 0.0).count() as f64 / ch.len() as f64;
        let (clean, valid) = clean_pupil(&ch.data, ch.fs, 16.0, 0.6);
        assert!(blinked > 0.005 && valid > 0.85 && valid < 1.0 - blinked, "{blinked} {valid}");
        assert!(clean.iter().all(|v| v.is_finite() && *v > 2.0 && *v < 7.0));
        // an empty stretch of two seconds stays empty
        let mut long = ch.data.clone();
        let two = (2.0 * ch.fs) as usize;
        long[1000..1000 + two].fill(0.0);
        assert!(clean_pupil(&long, ch.fs, 16.0, 0.6).0[1000 + two / 2].is_nan());
    }
}
