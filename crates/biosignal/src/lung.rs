//! Lung-sound pack: crackle detection (short explosive transients), wheeze detection
//! (narrow-band ridges lasting ≥ 80 ms, after the CORSA definitions), respiratory-phase
//! segmentation from the sound envelope and a recording-quality summary.

use fiduwave_dsp::iir::{FilterKind, butter, sosfiltfilt};
use fiduwave_dsp::peaks::{PeakOptions, find_peaks};
use fiduwave_dsp::psd::stft;
use fiduwave_dsp::stats;
use fiduwave_dsp::{DspError, DspResult};
use std::collections::BTreeMap;

#[derive(Debug, Clone, PartialEq)]
pub struct Crackle {
    pub time_s: f64,
    pub duration_ms: f64,
    pub peak_frequency_hz: f64,
    pub amplitude: f64,
}

/// Crackles: band-pass 100–2000 Hz, 2-ms RMS envelope, and peaks that stand `k` times above the
/// median envelope of the 0.2 s around them. The duration is the width at half the peak, so a
/// crackle is measured the same way in silence and on top of breath noise. Fine crackles are
/// shorter (< 10 ms) and higher pitched than coarse ones.
pub fn crackles(x: &[f64], fs: f64, k: f64) -> DspResult<Vec<Crackle>> {
    if fs < 3999.0 {
        return Err(DspError::InvalidArgument("crackle detection needs at least 4 kHz sampling".into()));
    }
    let sos = butter(4, FilterKind::Bandpass, &[100.0, (2000.0f64).min(0.45 * fs)], fs)?;
    let b = sosfiltfilt(&sos, x)?;
    let sq: Vec<f64> = b.iter().map(|v| v * v).collect();
    let env: Vec<f64> = fiduwave_dsp::smooth::moving_average(&sq, ((0.002 * fs) as usize).max(3) | 1).iter().map(|v| v.max(0.0).sqrt()).collect();
    let around = fiduwave_dsp::smooth::moving_median(&env, ((0.2 * fs) as usize) | 1);
    let floor = (0.05 * stats::median(&env)).max(1e-12);
    let ratio: Vec<f64> = env.iter().zip(&around).map(|(e, m)| e / m.max(floor)).collect();
    let opts = PeakOptions { min_height: Some(k), min_distance: Some(((0.015 * fs) as usize).max(1)), ..Default::default() };
    let mut out = Vec::new();
    for p in find_peaks(&ratio, &opts) {
        let half = 0.5 * env[p];
        let start = (0..p).rev().find(|i| env[*i] <= half).unwrap_or(0);
        let end = (p..env.len()).find(|i| env[*i] <= half).unwrap_or(env.len() - 1);
        let duration_ms = (end - start) as f64 / fs * 1000.0;
        if duration_ms > 20.0 {
            // long swellings are breath noise or a tone, not a click
            continue;
        }
        let from = start.saturating_sub((0.002 * fs) as usize);
        let to = (end + (0.006 * fs) as usize).min(b.len());
        let pf = fiduwave_dsp::spectral::dominant_frequency(&b[from..to], fs, 100.0, 2000.0, (to - from).max(8)).unwrap_or(f64::NAN);
        out.push(Crackle { time_s: start as f64 / fs, duration_ms, peak_frequency_hz: pf, amplitude: env[p] });
    }
    Ok(out)
}

#[derive(Debug, Clone, PartialEq)]
pub struct Wheeze {
    pub start_s: f64,
    pub duration_s: f64,
    pub frequency_hz: f64,
}

/// Wheezes: narrow peaks between 100 and 1600 Hz in a spectrogram of 64-ms frames that stand
/// `peak_ratio` times above the median power of the 250 Hz on either side, followed from frame to
/// frame (short interruptions are bridged) for at least `min_duration_s`. Overtones that sound
/// together with their fundamental count as one wheeze.
pub fn wheezes(x: &[f64], fs: f64, peak_ratio: f64, min_duration_s: f64) -> DspResult<Vec<Wheeze>> {
    let nperseg = ((0.064 * fs) as usize).max(64);
    let hop = nperseg / 4;
    let (times, freqs, frames) = stft(x, fs, fiduwave_dsp::fir::Window::Hann, nperseg, nperseg - hop)?;
    if frames.is_empty() || freqs.len() < 8 {
        return Ok(Vec::new());
    }
    let df = freqs[1] - freqs[0];
    let lo = freqs.iter().position(|f| *f >= 100.0).unwrap_or(1).max(1);
    let hi = freqs.iter().position(|f| *f > 1600.0).unwrap_or(freqs.len()).min(freqs.len() - 1);
    let half = ((250.0 / df).round() as usize).max(3);
    let guard = ((40.0 / df).round() as usize).max(2);
    struct Track {
        bins: Vec<usize>,
        at: Vec<usize>,
    }
    let mut done: Vec<Track> = Vec::new();
    let mut active: Vec<Track> = Vec::new();
    for (t, frame) in frames.iter().enumerate() {
        let p: Vec<f64> = frame.iter().map(|c| c.norm_sqr()).collect();
        let mut found: Vec<usize> = (lo..hi)
            .filter(|&k| p[k] >= p[k - 1] && p[k] > p[k + 1])
            .filter(|&k| {
                // above both sides: at the edge of a band-pass only one side is quiet
                let (below, above) =
                    (&p[k.saturating_sub(half)..k.saturating_sub(guard)], &p[(k + guard + 1).min(p.len())..(k + half + 1).min(p.len())]);
                let level = [below, above].into_iter().filter(|side| !side.is_empty()).map(stats::median).fold(0.0, f64::max);
                p[k] > peak_ratio * level.max(1e-300)
            })
            .collect();
        for track in &mut active {
            let last = track.bins[track.bins.len() - 1];
            if let Some(i) = (0..found.len()).min_by_key(|i| found[*i].abs_diff(last)).filter(|i| found[*i].abs_diff(last) <= 2) {
                track.bins.push(found.swap_remove(i));
                track.at.push(t);
            }
        }
        active.extend(found.into_iter().map(|k| Track { bins: vec![k], at: vec![t] }));
        let (still, ended): (Vec<Track>, Vec<Track>) = active.into_iter().partition(|track| t - track.at[track.at.len() - 1] <= 3);
        active = still;
        done.extend(ended);
    }
    done.extend(active);
    let dt = hop as f64 / fs;
    let mut out: Vec<Wheeze> = done
        .iter()
        .filter_map(|track| {
            let (first, last) = (track.at[0], track.at[track.at.len() - 1]);
            let length = last - first + 1;
            let duration_s = length as f64 * dt;
            let bins: Vec<f64> = track.bins.iter().map(|k| freqs[*k]).collect();
            (duration_s >= min_duration_s && track.at.len() as f64 >= 0.7 * length as f64).then(|| Wheeze {
                start_s: (times[first] - 0.5 * dt).max(0.0),
                duration_s,
                frequency_hz: stats::median(&bins),
            })
        })
        .collect();
    out.sort_by(|a, b| a.frequency_hz.total_cmp(&b.frequency_hz));
    let mut fundamentals: Vec<Wheeze> = Vec::new();
    for w in out {
        let overtone = fundamentals.iter().any(|f| {
            let together = (w.start_s + w.duration_s).min(f.start_s + f.duration_s) - w.start_s.max(f.start_s);
            let times = w.frequency_hz / f.frequency_hz;
            together > 0.5 * w.duration_s && times > 1.5 && (times - times.round()).abs() * f.frequency_hz < 2.0 * df
        });
        if !overtone {
            fundamentals.push(w);
        }
    }
    fundamentals.sort_by(|a, b| a.start_s.total_cmp(&b.start_s));
    Ok(fundamentals)
}

/// Breaths from the loudness of the sound: returns `(start_s, end_s)` of every breath and the rate
/// per minute. Breathing in and out give two hills in the loudness; the period with which the whole
/// pattern repeats (autocorrelation) tells them apart from two breaths.
pub fn breath_cycles(x: &[f64], fs: f64) -> DspResult<(Vec<(f64, f64)>, f64)> {
    let sos = butter(4, FilterKind::Bandpass, &[100.0, (1000.0f64).min(0.45 * fs)], fs)?;
    let b = sosfiltfilt(&sos, x)?;
    let step = ((fs / 50.0) as usize).max(1);
    let rate = fs / step as f64;
    let power: Vec<f64> = b.chunks_exact(step).map(|c| c.iter().map(|v| v * v).sum::<f64>() / step as f64).collect();
    if (power.len() as f64) < 6.0 * rate {
        return Err(DspError::TooShort { needed: (6.0 * fs) as usize, got: x.len() });
    }
    // the median takes out clicks, which are loud but no breath
    let calm = fiduwave_dsp::smooth::moving_median(&power, 11);
    let env = fiduwave_dsp::smooth::moving_average(&calm.iter().map(|v| v.max(0.0).sqrt()).collect::<Vec<_>>(), ((0.3 * rate) as usize) | 1);
    let n = env.len();
    let (lo, hi) = ((1.2 * rate) as usize, ((12.0 * rate) as usize).min(2 * n / 3));
    let mean = stats::mean(&env);
    let centred: Vec<f64> = env.iter().map(|v| v - mean).collect();
    let lagged = |k: usize| centred[..n - k].iter().zip(&centred[k..]).map(|(a, b)| a * b).sum::<f64>() / (n - k) as f64;
    let total = lagged(0).max(1e-300);
    let ac: Vec<f64> = (0..=hi).map(|k| lagged(k) / total).collect();
    let tops: Vec<usize> = (lo.max(1)..hi).filter(|&k| ac[k] > ac[k - 1] && ac[k] >= ac[k + 1]).collect();
    let best = tops.iter().map(|&k| ac[k]).fold(0.0, f64::max);
    let period = tops
        .into_iter()
        .find(|&k| ac[k] >= 0.85 * best && best > 0.15)
        .ok_or_else(|| DspError::InvalidArgument("no regular breathing found in the loudness of the sound".into()))?;
    let loud = stats::percentile(&env, 95.0);
    let hills =
        find_peaks(&env, &PeakOptions { min_height: Some(0.35 * loud), min_distance: Some((0.2 * period as f64) as usize), ..Default::default() });
    let p = period as f64;
    let near = |place: f64, reach: f64| {
        let weight = |h: usize| env[h] * (1.0 - (h as f64 - place).abs() / p);
        hills.iter().copied().filter(|h| (*h as f64 - place).abs() <= reach * p).max_by(|a, b| weight(*a).total_cmp(&weight(*b)))
    };
    // a wheeze can make a breath out louder than the breath in, so the loudest hill proves nothing: the
    // right one is loud again one and two periods before and after
    let regular = |h: usize| {
        let around: Vec<f64> = (-2..=2)
            .map(|k| h as f64 + k as f64 * p)
            .filter(|x| (0.0..n as f64).contains(x))
            .map(|x| near(x, 0.15).map_or(0.0, |o| env[o]))
            .collect();
        stats::mean(&around)
    };
    let first = hills
        .iter()
        .copied()
        .max_by(|a, b| regular(*a).total_cmp(&regular(*b)))
        .ok_or_else(|| DspError::InvalidArgument("no breath is loud enough".into()))?;
    let mut peaks = vec![first];
    for direction in [1.0, -1.0] {
        let mut place = first as f64 + direction * p;
        while (-0.35 * p..n as f64 + 0.35 * p).contains(&place) {
            if let Some(h) = near(place, 0.35).filter(|h| !peaks.contains(h)) {
                peaks.push(h);
                place = h as f64;
            }
            place += direction * p;
        }
    }
    peaks.sort_unstable();
    let mut starts: Vec<usize> = Vec::new();
    for &p in &peaks {
        // the quietest moment before the loudest one is the pause between two breaths
        let from = p.saturating_sub((0.8 * period as f64) as usize).max(starts.last().copied().unwrap_or(0));
        let quiet = env[from..=p].iter().copied().fold(f64::INFINITY, f64::min);
        let limit = quiet + 0.1 * (env[p] - quiet);
        starts.push((from..=p).rev().find(|i| env[*i] <= limit).unwrap_or(from));
    }
    let seconds = |i: usize| i as f64 / rate;
    let cycles: Vec<(f64, f64)> =
        starts.iter().enumerate().map(|(i, &a)| (seconds(a), starts.get(i + 1).map_or(seconds((a + period).min(n)), |&b| seconds(b)))).collect();
    let lengths: Vec<f64> = starts.windows(2).map(|w| seconds(w[1] - w[0])).collect();
    let typical = if lengths.is_empty() { seconds(period) } else { stats::median(&lengths) };
    Ok((cycles, 60.0 / typical))
}

pub fn summary(crackles: &[Crackle], wheezes: &[Wheeze], duration_s: f64) -> BTreeMap<String, f64> {
    let mut m = BTreeMap::new();
    m.insert("crackle_count".into(), crackles.len() as f64);
    m.insert("crackles_per_min".into(), crackles.len() as f64 / (duration_s / 60.0).max(1e-9));
    m.insert("fine_crackles_pct".into(), 100.0 * crackles.iter().filter(|c| c.duration_ms < 10.0).count() as f64 / crackles.len().max(1) as f64);
    m.insert("wheeze_count".into(), wheezes.len() as f64);
    // two tones at once are one stretch of time
    let mut spans: Vec<(f64, f64)> = wheezes.iter().map(|w| (w.start_s, w.start_s + w.duration_s)).collect();
    spans.sort_by(|a, b| a.0.total_cmp(&b.0));
    let (heard, _) =
        spans.iter().fold((0.0, 0.0f64), |(sum, until), (from, to)| (sum + (to.min(duration_s) - from.max(until)).max(0.0), until.max(*to)));
    m.insert("wheeze_time_pct".into(), 100.0 * heard / duration_s.max(1e-9));
    let wf: Vec<f64> = wheezes.iter().map(|w| w.frequency_hz).collect();
    m.insert("wheeze_mean_frequency_hz".into(), if wf.is_empty() { f64::NAN } else { stats::mean(&wf) });
    m
}

#[cfg(test)]
mod tests {
    use super::*;
    use std::f64::consts::PI;

    #[test]
    fn synthetic_crackles_and_wheezes() {
        let fs = 8000.0;
        let n = 80000;
        let mut rng = crate::Rng::new(9);
        let mut x: Vec<f64> = (0..n).map(|_| 0.01 * rng.normal()).collect();
        // breathing noise modulation
        for i in 0..n {
            x[i] *= 1.0 + 0.8 * (2.0 * PI * 0.25 * i as f64 / fs).sin();
        }
        // 5 crackles: 6-ms damped bursts at 600 Hz
        let times = [1.0, 2.5, 4.0, 6.2, 8.1];
        for &t in &times {
            let s = (t * fs) as usize;
            for k in 0..48 {
                x[s + k] += 0.5 * (-(k as f64) / 12.0).exp() * (2.0 * PI * 600.0 * k as f64 / fs).sin();
            }
        }
        // one wheeze: 400 Hz tone for 0.3 s at 5 s
        for i in 40000..42400 {
            x[i] += 0.1 * (2.0 * PI * 400.0 * i as f64 / fs).sin();
        }
        let c = crackles(&x, fs, 4.0).unwrap();
        let found = times.iter().filter(|t| c.iter().any(|cr| (cr.time_s - **t).abs() < 0.01)).count();
        assert!(found >= 4, "found {found}: {c:?}");
        let w = wheezes(&x, fs, 20.0, 0.08).unwrap();
        assert!(w.iter().any(|ww| (ww.frequency_hz - 400.0).abs() < 60.0 && ww.duration_s > 0.2), "{w:?}");
        let s = summary(&c, &w, 10.0);
        assert!(s["wheeze_count"] >= 1.0);
    }

    /// The test recording has 6 breaths, 14 crackles and 2 wheezes at known places.
    #[test]
    fn the_demo_recording_is_counted_right() {
        let rec = crate::demo::recording("lungs", &Default::default()).unwrap();
        let (x, fs) = (&rec.channels[0].data, rec.channels[0].fs);
        let truth = |label: &str| rec.events.iter().filter(|e| e.label == label).map(|e| e.time_s).collect::<Vec<_>>();
        let c = crackles(x, fs, 4.0).unwrap();
        let hits = truth("crackle").iter().filter(|t| c.iter().any(|f| (f.time_s - **t).abs() < 0.012)).count();
        assert!(hits >= 13 && c.len() <= hits + 1, "{hits} of 14 found, {} marked", c.len());
        assert!(c.iter().all(|f| f.duration_ms < 10.0));
        let w = wheezes(x, fs, 20.0, 0.08).unwrap();
        assert_eq!(w.len(), 2, "{w:?}");
        for (found, t) in w.iter().zip(truth("wheeze")) {
            assert!((found.start_s - t).abs() < 0.15 && (found.frequency_hz - 420.0).abs() < 16.0 && found.duration_s > 0.5, "{found:?}");
        }
        // the edge of a filter is not a wheeze
        let narrow = sosfiltfilt(&butter(4, FilterKind::Bandpass, &[80.0, 1500.0], fs).unwrap(), x).unwrap();
        assert_eq!(wheezes(&narrow, fs, 20.0, 0.08).unwrap().len(), 2);
        let (breaths, rate) = breath_cycles(x, fs).unwrap();
        assert_eq!(breaths.len(), 6, "{breaths:?}");
        assert!((rate - 60.0 / 3.8).abs() < 0.8, "{rate}");
        for (found, t) in breaths.iter().zip(truth("inhale")) {
            assert!((found.0 - t).abs() < 0.35, "{found:?} for {t}");
        }
    }
}
