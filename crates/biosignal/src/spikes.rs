//! Nerve cells: spikes of electrodes outside or inside the cells (detection, sorting into units, the
//! statistics of a train, the answer to an event) and high-frequency oscillations of electrodes
//! inside the brain.

use fiduwave_dsp::iir::{FilterKind, butter, sosfiltfilt};
use fiduwave_dsp::{DspError, DspResult, cluster, linalg, stats};
use std::collections::BTreeMap;

/// Which side of zero counts as a spike.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum Side {
    Negative,
    Positive,
    Both,
}

impl Side {
    pub fn parse(s: &str) -> Side {
        match s {
            "positive" => Side::Positive,
            "both" => Side::Both,
            _ => Side::Negative,
        }
    }
}

#[derive(Debug, Clone, PartialEq, Default)]
pub struct Spikes {
    pub peaks: Vec<usize>,
    /// Standard deviation of the noise, from the median, so that the spikes do not raise it.
    pub noise: f64,
    pub threshold: f64,
    pub filtered: Vec<f64>,
}

/// Spikes that cross `k` times the noise level (Quiroga, Nadasdy & Ben-Shaul 2004):
/// `threshold = k * median(|x|) / 0.6745` on the band-passed signal.
pub fn detect(x: &[f64], fs: f64, band: Option<(f64, f64)>, k: f64, side: Side, dead_time_s: f64) -> DspResult<Spikes> {
    if x.len() < 64 {
        return Err(DspError::TooShort { needed: 64, got: x.len() });
    }
    let filtered = match band {
        Some((lo, hi)) => sosfiltfilt(&butter(3, FilterKind::Bandpass, &[lo, hi.min(0.45 * fs)], fs)?, x)?,
        None => x.to_vec(),
    };
    let noise = stats::median(&filtered.iter().map(|v| v.abs()).collect::<Vec<_>>()) / 0.6745;
    let threshold = k * noise;
    let height = |i: usize| match side {
        Side::Negative => -filtered[i],
        Side::Positive => filtered[i],
        Side::Both => filtered[i].abs(),
    };
    let dead = ((dead_time_s * fs).round() as usize).max(1);
    let mut peaks = Vec::new();
    let mut i = 0;
    while noise > 0.0 && i < filtered.len() {
        if height(i) <= threshold {
            i += 1;
            continue;
        }
        // the extreme point of this spike lies within the dead time
        let end = (i + dead).min(filtered.len());
        let top = (i..end).fold(i, |best, j| if height(j) > height(best) { j } else { best });
        peaks.push(top);
        i = (top + dead).max(i + 1);
    }
    Ok(Spikes { peaks, noise, threshold, filtered })
}

/// The shape of every spike that lies wholly inside the signal, with its place in the list of peaks.
pub fn waveforms(x: &[f64], peaks: &[usize], before: usize, after: usize) -> (Vec<usize>, Vec<Vec<f64>>) {
    peaks.iter().enumerate().filter(|(_, p)| **p >= before && **p + after < x.len()).map(|(k, p)| (k, x[p - before..=p + after].to_vec())).unzip()
}

#[derive(Debug, Clone, PartialEq, Default)]
pub struct Units {
    /// The unit of every spike; unit 0 has the largest spikes.
    pub labels: Vec<usize>,
    pub count: usize,
    pub mean: Vec<Vec<f64>>,
    pub sd: Vec<Vec<f64>>,
    /// The first principal components of every spike.
    pub features: Vec<Vec<f64>>,
    /// Mean silhouette, 1 for clearly separate units and about 0 for one cloud. NaN for one unit.
    pub separation: f64,
}

/// A silhouette below this says that the shapes form one cloud.
const ONE_CLOUD: f64 = 0.45;

/// Sort spikes into units by their shape: principal components, then clusters (k-means from several
/// starts). With `units == 0` the number with the best silhouette is taken, or one when no split is
/// clear.
pub fn sort(waves: &[Vec<f64>], units: usize, n_features: usize, seed: u64) -> DspResult<Units> {
    if waves.len() < 12 {
        return Err(DspError::InvalidArgument(format!("sorting needs at least 12 whole spikes; there are {}", waves.len())));
    }
    let width = waves[0].len();
    let by_time: Vec<Vec<f64>> = (0..width).map(|j| waves.iter().map(|w| w[j]).collect()).collect();
    let pca = linalg::pca(&by_time, n_features.clamp(2, width))?;
    let features: Vec<Vec<f64>> = (0..waves.len()).map(|i| pca.scores.iter().map(|s| s[i]).collect()).collect();
    let best_of = |k: usize| -> DspResult<Vec<usize>> {
        let mut best: Option<linalg::KMeans> = None;
        for start in 0..8 {
            let r = linalg::kmeans(&features, k, 200, seed + start, false)?;
            if best.as_ref().is_none_or(|b| r.inertia < b.inertia) {
                best = Some(r);
            }
        }
        Ok(best.unwrap().labels)
    };
    // the silhouette compares every pair, so a long train is judged by an even sample of it
    let step = waves.len().div_ceil(800);
    let judge = |labels: &[usize]| {
        let some: Vec<Vec<f64>> = features.iter().step_by(step).cloned().collect();
        let theirs: Vec<usize> = labels.iter().step_by(step).copied().collect();
        stats::mean(&cluster::silhouette(&some, &theirs))
    };
    let (mut labels, mut separation) = (vec![0; waves.len()], f64::NAN);
    if units >= 2 {
        labels = best_of(units)?;
        separation = judge(&labels);
    } else if units == 0 {
        for k in 2..=6.min(waves.len() / 5) {
            let l = best_of(k)?;
            let s = judge(&l);
            if s > ONE_CLOUD && (separation.is_nan() || s > separation + 0.02) {
                (labels, separation) = (l, s);
            }
        }
    }
    let count = labels.iter().max().map_or(1, |m| m + 1);
    let shape = |k: usize| -> (Vec<f64>, Vec<f64>) {
        let own: Vec<&Vec<f64>> = waves.iter().zip(&labels).filter(|(_, l)| **l == k).map(|(w, _)| w).collect();
        (0..width)
            .map(|j| own.iter().map(|w| w[j]).collect::<Vec<f64>>())
            .map(|v| (stats::mean(&v), if v.len() > 1 { stats::std(&v, 1) } else { 0.0 }))
            .unzip()
    };
    let shapes: Vec<(Vec<f64>, Vec<f64>)> = (0..count).map(shape).collect();
    let size = |k: usize| shapes[k].0.iter().fold(0.0f64, |m, v| m.max(v.abs()));
    let mut order: Vec<usize> = (0..count).collect();
    order.sort_by(|a, b| size(*b).total_cmp(&size(*a)));
    let mut place = vec![0; count];
    for (new, old) in order.iter().enumerate() {
        place[*old] = new;
    }
    Ok(Units {
        labels: labels.iter().map(|l| place[*l]).collect(),
        count,
        mean: order.iter().map(|k| shapes[*k].0.clone()).collect(),
        sd: order.iter().map(|k| shapes[*k].1.clone()).collect(),
        features,
        separation,
    })
}

/// The statistics of a spike train: rate, intervals, regularity, bursts and spikes that come too
/// soon after another one to be from the same cell.
pub fn train(t_s: &[f64], duration_s: f64, refractory_ms: f64, burst_ms: f64, window_s: f64) -> BTreeMap<String, f64> {
    let gaps: Vec<f64> = t_s.windows(2).map(|w| 1000.0 * (w[1] - w[0])).collect();
    let mut m = BTreeMap::new();
    let mut put = |key: &str, v: f64| {
        m.insert(key.to_string(), v);
    };
    let n = gaps.len() as f64;
    put("n_spikes", t_s.len() as f64);
    put("rate_hz", t_s.len() as f64 / duration_s.max(1e-9));
    put("isi_mean_ms", stats::mean(&gaps));
    put("isi_median_ms", stats::median(&gaps));
    put("isi_cv", stats::std(&gaps, 1) / stats::mean(&gaps));
    // local measures do not mind when the rate drifts (Holt et al. 1996; Shinomoto et al. 2003)
    let pairs: Vec<(f64, f64)> = gaps.windows(2).map(|w| (w[0], w[1])).filter(|(a, b)| a + b > 0.0).collect();
    put("isi_cv2", stats::mean(&pairs.iter().map(|(a, b)| 2.0 * (b - a).abs() / (a + b)).collect::<Vec<_>>()));
    put("local_variation", stats::mean(&pairs.iter().map(|(a, b)| 3.0 * ((a - b) / (a + b)).powi(2)).collect::<Vec<_>>()));
    put("refractory_violations_pct", 100.0 * gaps.iter().filter(|g| **g < refractory_ms).count() as f64 / n.max(1.0));
    // a burst is a run of at least three spikes with short gaps
    let (mut in_bursts, mut bursts, mut run) = (0usize, 0usize, 0usize);
    for g in gaps.iter().copied().chain([f64::INFINITY]) {
        if g < burst_ms {
            run += 1;
        } else {
            if run >= 2 {
                bursts += 1;
                in_bursts += run + 1;
            }
            run = 0;
        }
    }
    put("n_bursts", bursts as f64);
    put("spikes_in_bursts_pct", 100.0 * in_bursts as f64 / (t_s.len() as f64).max(1.0));
    let windows = (duration_s / window_s.max(1e-9)) as usize;
    let mut counts = vec![0.0; windows];
    for t in t_s {
        if let Some(c) = counts.get_mut((t / window_s) as usize) {
            *c += 1.0;
        }
    }
    put("fano_factor", if windows >= 2 { stats::variance(&counts, 1) / stats::mean(&counts) } else { f64::NAN });
    m
}

/// How often a spike follows another one after a certain time: lags in ms and the rate there in Hz.
pub fn autocorrelogram(t_s: &[f64], bin_ms: f64, longest_ms: f64) -> (Vec<f64>, Vec<f64>) {
    let bins = (longest_ms / bin_ms).round().max(1.0) as usize;
    let mut counts = vec![0.0; bins];
    for (i, a) in t_s.iter().enumerate() {
        for b in &t_s[i + 1..] {
            let k = (1000.0 * (b - a) / bin_ms) as usize;
            if k >= bins {
                break;
            }
            counts[k] += 1.0;
        }
    }
    let per = t_s.len().max(1) as f64 * bin_ms / 1000.0;
    let right: Vec<f64> = counts.iter().map(|c| c / per).collect();
    let lags: Vec<f64> = (0..bins).map(|k| (k as f64 + 0.5) * bin_ms).collect();
    (lags.iter().rev().map(|l| -l).chain(lags.iter().copied()).collect(), right.iter().rev().chain(&right).copied().collect())
}

#[derive(Debug, Clone, PartialEq, Default)]
pub struct Psth {
    /// Middle of every bin, seconds from the event.
    pub centre_s: Vec<f64>,
    pub rate_hz: Vec<f64>,
    /// Spike times around every event, for the raster.
    pub trials: Vec<Vec<f64>>,
    pub before_hz: f64,
    pub before_sd: f64,
    pub peak_hz: f64,
    pub peak_s: f64,
    /// Start of the first two bins in a row above the usual rate plus three standard deviations.
    pub latency_s: Option<f64>,
}

/// The firing rate around events (peri-stimulus time histogram) with one row of spikes per event.
pub fn psth(spikes_s: &[f64], events_s: &[f64], before_s: f64, after_s: f64, bin_s: f64) -> Psth {
    let bins = ((before_s + after_s) / bin_s).round().max(1.0) as usize;
    let trials: Vec<Vec<f64>> = events_s
        .iter()
        .map(|e| {
            let from = spikes_s.partition_point(|t| *t < e - before_s);
            spikes_s[from..].iter().map(|t| t - e).take_while(|t| *t < after_s).collect()
        })
        .collect();
    let mut counts = vec![0.0; bins];
    for t in trials.iter().flatten() {
        counts[(((t + before_s) / bin_s) as usize).min(bins - 1)] += 1.0;
    }
    let per = trials.len().max(1) as f64 * bin_s;
    let rate_hz: Vec<f64> = counts.iter().map(|c| c / per).collect();
    let centre_s: Vec<f64> = (0..bins).map(|k| (k as f64 + 0.5) * bin_s - before_s).collect();
    let zero = centre_s.partition_point(|c| *c < 0.0);
    let (before, after) = rate_hz.split_at(zero);
    let (before_hz, before_sd) = (stats::mean(before), if before.len() > 1 { stats::std(before, 1) } else { 0.0 });
    let top = (0..after.len()).fold(0, |best, k| if after[k] > after[best] { k } else { best });
    let high = before_hz + 3.0 * before_sd.max(1.0 / per);
    let latency_s = after.windows(2).position(|w| w[0] > high && w[1] > high).map(|k| centre_s[zero + k] - 0.5 * bin_s);
    Psth {
        before_hz,
        before_sd,
        peak_hz: after.get(top).copied().unwrap_or(f64::NAN),
        peak_s: centre_s.get(zero + top).copied().unwrap_or(f64::NAN),
        latency_s,
        centre_s,
        rate_hz,
        trials,
    }
}

/// A short burst of fast waves of electrodes inside the brain.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Ripple {
    pub start_s: f64,
    pub end_s: f64,
    pub frequency_hz: f64,
    /// Root mean square of the filtered signal inside the event.
    pub strength: f64,
}

#[derive(Debug, Clone, Copy, PartialEq)]
pub struct RippleParams {
    pub low_hz: f64,
    pub high_hz: f64,
    /// Standard deviations of the running RMS above its mean.
    pub k_sd: f64,
    pub min_ms: f64,
    pub join_ms: f64,
    /// So many peaks of the rectified signal must rise above its mean plus three SD.
    pub min_peaks: usize,
}

impl Default for RippleParams {
    fn default() -> Self {
        RippleParams { low_hz: 80.0, high_hz: 500.0, k_sd: 5.0, min_ms: 6.0, join_ms: 10.0, min_peaks: 6 }
    }
}

/// High-frequency oscillations (Staba et al. 2002): the RMS over 3 ms of the band-passed signal rises
/// above its mean by `k_sd` standard deviations for at least `min_ms`, with enough single waves.
pub fn ripples(x: &[f64], fs: f64, p: &RippleParams) -> DspResult<(Vec<Ripple>, Vec<f64>)> {
    let top = p.high_hz.min(0.45 * fs);
    if fs < 2.5 * p.low_hz || top <= p.low_hz {
        return Err(DspError::InvalidArgument(format!(
            "waves of {} Hz need at least {} samples a second; this signal has {}",
            p.low_hz,
            5.0 * p.low_hz,
            fs
        )));
    }
    let f = sosfiltfilt(&butter(4, FilterKind::Bandpass, &[p.low_hz, top], fs)?, x)?;
    let strength = crate::emg::rms(&f, fs, 0.003);
    let (mean, sd) = (stats::mean(&strength), stats::std(&strength, 0));
    let level = mean + p.k_sd * sd;
    let mut runs: Vec<(usize, usize)> = Vec::new();
    let mut i = 0;
    while i < f.len() {
        if strength[i] <= level {
            i += 1;
            continue;
        }
        let start = i;
        while i < f.len() && strength[i] > level {
            i += 1;
        }
        match runs.last_mut() {
            Some(last) if ((start - last.1) as f64) < p.join_ms / 1000.0 * fs => last.1 = i,
            _ => runs.push((start, i)),
        }
    }
    let rectified: Vec<f64> = f.iter().map(|v| v.abs()).collect();
    let high = stats::mean(&rectified) + 3.0 * stats::std(&rectified, 0);
    let found = runs
        .into_iter()
        .filter(|(a, b)| (b - a) as f64 >= p.min_ms / 1000.0 * fs)
        .filter(|(a, b)| {
            (a.max(&1) + 0..(*b).min(f.len() - 1))
                .filter(|i| rectified[*i] > high && rectified[*i] >= rectified[i - 1] && rectified[*i] > rectified[i + 1])
                .count()
                >= p.min_peaks
        })
        .map(|(a, b)| {
            let part = &f[a..b];
            let turns: Vec<f64> =
                (1..part.len()).filter(|i| part[i - 1] < 0.0 && part[*i] >= 0.0).map(|i| i as f64 - part[i] / (part[i] - part[i - 1])).collect();
            let frequency_hz = if turns.len() >= 2 { (turns.len() - 1) as f64 * fs / (turns[turns.len() - 1] - turns[0]) } else { f64::NAN };
            Ripple { start_s: a as f64 / fs, end_s: b as f64 / fs, frequency_hz, strength: stats::rms(part) }
        })
        .collect();
    Ok((found, f))
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::Rng;
    use crate::demo::{DemoOptions, recording};

    #[test]
    fn spikes_of_two_cells_are_found_and_kept_apart() {
        let rec = recording("spikes", &DemoOptions::default()).unwrap();
        let ch = &rec.channels[0];
        let found = detect(&ch.data, ch.fs, Some((300.0, 3000.0)), 4.5, Side::Negative, 0.001).unwrap();
        let truth: Vec<(f64, usize)> =
            rec.events.iter().filter_map(|e| e.label.strip_prefix("cell ").map(|c| (e.time_s, if c == "A" { 0 } else { 1 }))).collect();
        let (which, waves) = waveforms(&found.filtered, &found.peaks, 10, 24);
        let units = sort(&waves, 0, 3, 1).unwrap();
        assert_eq!(units.count, 2, "separation {}", units.separation);
        let (mut hit, mut right) = (0, 0);
        for (t, cell) in &truth {
            if let Some(k) = which.iter().position(|k| (found.peaks[*k] as f64 / ch.fs - t).abs() < 0.0008) {
                hit += 1;
                right += usize::from(units.labels[k] == *cell);
            }
        }
        // two spikes at the same moment are seen as one
        assert!(hit as f64 > 0.95 * truth.len() as f64, "{hit} of {}", truth.len());
        assert!(right as f64 > 0.97 * hit as f64, "{right} of {hit}");
        assert!((found.peaks.len() as f64) < 1.03 * truth.len() as f64, "{} found, {} are there", found.peaks.len(), truth.len());
    }

    /// The noise level does not rise with the number of spikes, unlike the standard deviation.
    #[test]
    fn the_noise_level_ignores_the_spikes() {
        let mut rng = Rng::new(4);
        let mut x: Vec<f64> = (0..60_000).map(|_| 2.0 * rng.normal()).collect();
        for k in 0..600 {
            x[100 * k + 50] -= 60.0;
        }
        let s = detect(&x, 30_000.0, None, 5.0, Side::Negative, 0.001).unwrap();
        assert!((s.noise - 2.0).abs() < 0.1, "{}", s.noise);
        assert_eq!(s.peaks.len(), 600);
        assert!(stats::std(&x, 0) > 5.0);
    }

    /// Random spikes: CV, CV2 and Fano factor are 1. A clock: all are 0.
    #[test]
    fn the_regularity_of_known_trains() {
        let mut rng = Rng::new(9);
        let mut t = 0.0;
        let random: Vec<f64> = std::iter::from_fn(|| {
            t -= 0.05 * rng.uniform().max(1e-12).ln();
            (t < 1000.0).then_some(t)
        })
        .collect();
        let m = train(&random, 1000.0, 2.0, 10.0, 1.0);
        for key in ["isi_cv", "isi_cv2", "local_variation", "fano_factor"] {
            assert!((m[key] - 1.0).abs() < 0.12, "{key} {}", m[key]);
        }
        assert!((m["rate_hz"] - 20.0).abs() < 0.6);
        let clock: Vec<f64> = (0..5000).map(|i| 0.02 * i as f64 + 0.001).collect();
        let m = train(&clock, 100.0, 2.0, 10.0, 1.0);
        assert!(m["isi_cv"] < 1e-6 && m["fano_factor"] < 1e-3 && (m["isi_mean_ms"] - 20.0).abs() < 1e-6);
        assert_eq!((m["n_bursts"], m["refractory_violations_pct"]), (0.0, 0.0));
        let (lags, rate) = autocorrelogram(&clock, 1.0, 50.0);
        let top = (50..100).max_by(|a, b| rate[*a].total_cmp(&rate[*b])).unwrap();
        assert!((lags[top].abs() - 20.0).abs() < 1.0 || (lags[top].abs() - 40.0).abs() < 1.0);
    }

    #[test]
    fn a_cell_that_answers_40_ms_after_the_light() {
        let mut rng = Rng::new(3);
        let events: Vec<f64> = (0..100).map(|k| 1.0 + 2.0 * k as f64).collect();
        let mut spikes = Vec::new();
        for i in 0..202_000 {
            let t = i as f64 * 0.001;
            let since = events.iter().map(|e| t - e).find(|d| (0.0..1.0).contains(d)).unwrap_or(-1.0);
            let rate = if (0.04..0.14).contains(&since) { 80.0 } else { 5.0 };
            if rng.uniform() < rate * 0.001 {
                spikes.push(t);
            }
        }
        let p = psth(&spikes, &events, 0.5, 0.5, 0.01);
        assert_eq!(p.trials.len(), 100);
        assert!((p.before_hz - 5.0).abs() < 1.0 && (p.latency_s.unwrap() - 0.04).abs() < 0.011, "{} {:?}", p.before_hz, p.latency_s);
        assert!(p.peak_hz > 60.0 && (0.04..0.14).contains(&p.peak_s));
    }

    #[test]
    fn ripples_are_found_with_their_frequency() {
        let rec = recording("ripples", &DemoOptions::default()).unwrap();
        let ch = &rec.channels[0];
        let (found, _) = ripples(&ch.data, ch.fs, &RippleParams::default()).unwrap();
        let truth: Vec<f64> = rec.events.iter().filter(|e| e.label == "ripple").map(|e| e.time_s).collect();
        let hit = truth.iter().filter(|t| found.iter().any(|r| r.start_s - 0.02 < **t + 0.03 && r.end_s + 0.02 > **t)).count();
        assert!(hit as f64 >= 0.9 * truth.len() as f64, "{hit} of {}", truth.len());
        assert!(found.len() <= truth.len() + 2, "{} found, {} are there", found.len(), truth.len());
        let middle = stats::median(&found.iter().map(|r| r.frequency_hz).collect::<Vec<_>>());
        assert!((middle - 180.0).abs() < 12.0, "{middle}");
    }
}
