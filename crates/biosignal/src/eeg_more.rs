//! More EEG: rhythms after an event, peaks of an averaged response, burst suppression, and the two
//! classic methods of brain-computer interfaces: common spatial patterns for imagined movement and
//! canonical correlation for flicker.

use fiduwave_dsp::iir::{FilterKind, butter, sosfiltfilt};
use fiduwave_dsp::linalg::{Mat, symmetric_eigen};
use fiduwave_dsp::{Complex64, DspError, DspResult, cluster, stats};
use rustfft::FftPlanner;
use std::f64::consts::PI;

/// Power and phase of the rhythms around events.
#[derive(Debug, Clone, PartialEq, Default)]
pub struct Rhythms {
    pub t_s: Vec<f64>,
    pub freqs_hz: Vec<f64>,
    /// Change of the power against the time before the event in dB: `ersp[frequency][time]`.
    pub ersp: Vec<Vec<f64>>,
    /// Agreement of the phase between the trials, 0 to 1.
    pub itc: Vec<Vec<f64>>,
    pub n_trials: usize,
    /// Agreement that chance reaches in one of a hundred cases.
    pub itc_limit: f64,
}

#[derive(Debug, Clone, Copy, PartialEq)]
pub struct RhythmParams {
    pub before_s: f64,
    pub after_s: f64,
    /// The part before the event that counts as rest, seconds from the event.
    pub rest: (f64, f64),
    pub low_hz: f64,
    pub high_hz: f64,
    pub n_freqs: usize,
    /// Waves in a wavelet: more give finer frequencies and coarser times.
    pub cycles: f64,
}

/// Event-related spectral perturbation and inter-trial coherence (Makeig 1993; Tallon-Baudry et al.
/// 1996) with Morlet wavelets.
pub fn rhythms(x: &[f64], fs: f64, events_s: &[f64], p: &RhythmParams) -> DspResult<Rhythms> {
    if p.high_hz >= 0.5 * fs || p.low_hz <= 0.0 || p.high_hz <= p.low_hz {
        return Err(DspError::InvalidArgument(format!("the frequencies must lie between 0 and {} Hz", 0.5 * fs)));
    }
    let freqs: Vec<f64> = (0..p.n_freqs.max(2)).map(|k| p.low_hz * (p.high_hz / p.low_hz).powf(k as f64 / (p.n_freqs.max(2) - 1) as f64)).collect();
    // the wavelet of the lowest frequency reaches farthest: so much more is cut out at both ends
    let room = (3.0 * p.cycles / (2.0 * PI * p.low_hz) * fs).ceil() as usize;
    let (before, after) = ((p.before_s * fs).round() as usize, (p.after_s * fs).round() as usize);
    let width = before + after + 1;
    // the fastest wave needs only a part of the samples of a quick recording: the way back from the
    // spectrum gives every `thin`-th of them and is shorter by as much
    let top = p.high_hz * (1.0 + 5.0 / p.cycles);
    let mut thin = 1;
    while 0.5 * fs / (2 * thin) as f64 >= top && 2 * thin < width {
        thin *= 2;
    }
    let room = room.next_multiple_of(thin);
    let long = (width + 2 * room).next_power_of_two();
    let short = long / thin;
    // about 200 points in time are enough for a picture
    let step = (width / 200 / thin).max(1) * thin;
    let places: Vec<usize> = (0..width).step_by(step).collect();
    let mut planner = FftPlanner::<f64>::new();
    let (forward, backward) = (planner.plan_fft_forward(long), planner.plan_fft_inverse(short));
    let mut power = vec![vec![0.0; places.len()]; freqs.len()];
    let mut phase = vec![vec![Complex64::new(0.0, 0.0); places.len()]; freqs.len()];
    let mut trials = 0;
    for t in events_s {
        let at = (t * fs).round();
        if at < before as f64 || at as usize + after >= x.len() {
            continue;
        }
        let start = at as usize - before;
        // what lies outside the recording is mirrored
        let sample = |i: i64| -> f64 {
            let n = x.len() as i64;
            let k = if i < 0 {
                -i
            } else if i >= n {
                2 * n - 2 - i
            } else {
                i
            };
            x[k.clamp(0, n - 1) as usize]
        };
        let part: Vec<f64> = (0..width + 2 * room).map(|i| sample(start as i64 - room as i64 + i as i64)).collect();
        let mean = stats::mean(&part);
        let mut spectrum: Vec<Complex64> = part.iter().map(|v| Complex64::new(v - mean, 0.0)).collect();
        spectrum.resize(long, Complex64::new(0.0, 0.0));
        forward.process(&mut spectrum);
        for (k, f) in freqs.iter().enumerate() {
            let sigma = f / p.cycles;
            let mut z: Vec<Complex64> = spectrum
                .iter()
                .take(short)
                .enumerate()
                .map(|(i, c)| {
                    let hz = i as f64 * fs / long as f64;
                    if i > short / 2 { Complex64::new(0.0, 0.0) } else { c * (2.0 / long as f64 * (-0.5 * ((hz - f) / sigma).powi(2)).exp()) }
                })
                .collect();
            backward.process(&mut z);
            for (j, i) in places.iter().enumerate() {
                let v = z[(room + i) / thin];
                power[k][j] += v.norm_sqr();
                phase[k][j] += v / v.norm().max(1e-300);
            }
        }
        trials += 1;
    }
    if trials == 0 {
        return Err(DspError::InvalidArgument("no event has enough signal around it".into()));
    }
    let t_s: Vec<f64> = places.iter().map(|i| (*i as f64 - before as f64) / fs).collect();
    let rest: Vec<usize> = (0..t_s.len()).filter(|j| (p.rest.0 - 1e-9..=p.rest.1 + 1e-9).contains(&t_s[*j])).collect();
    if rest.is_empty() {
        return Err(DspError::InvalidArgument("the time of rest lies outside the time before the event".into()));
    }
    let ersp = power
        .iter()
        .map(|row| {
            let usual = rest.iter().map(|j| row[*j]).sum::<f64>() / rest.len() as f64;
            row.iter().map(|v| 10.0 * (v / usual.max(1e-300)).max(1e-300).log10()).collect()
        })
        .collect();
    let itc = phase.iter().map(|row| row.iter().map(|c| c.norm() / trials as f64).collect()).collect();
    Ok(Rhythms { t_s, freqs_hz: freqs, ersp, itc, n_trials: trials, itc_limit: (-(0.01f64).ln() / trials as f64).sqrt().min(1.0) })
}

/// A peak of an averaged response inside its window.
#[derive(Debug, Clone, PartialEq)]
pub struct Component {
    pub name: String,
    pub from_s: f64,
    pub to_s: f64,
    pub upwards: bool,
    pub peak: f64,
    pub peak_s: f64,
    /// Mean over the window, which noise moves less than the peak.
    pub mean: f64,
    /// Where half of the area of the window is reached.
    pub half_area_s: f64,
}

/// Read windows such as `N1 0.08-0.15 -, P3 0.25-0.5 +`.
pub fn component_windows(text: &str) -> DspResult<Vec<(String, f64, f64, bool)>> {
    text.split([',', ';'])
        .map(str::trim)
        .filter(|s| !s.is_empty())
        .map(|item| {
            let wrong =
                || DspError::InvalidArgument(format!("'{item}' is no window; write a name, two times in seconds and a sign, such as P3 0.25-0.5 +"));
            let words: Vec<&str> = item.split([' ', ':']).filter(|w| !w.is_empty()).collect();
            let [name, range, rest @ ..] = words.as_slice() else { return Err(wrong()) };
            let (a, b) = range.split_once('-').ok_or_else(wrong)?;
            let (a, b): (f64, f64) = (a.parse().map_err(|_| wrong())?, b.parse().map_err(|_| wrong())?);
            let upwards = match rest.first().copied() {
                Some("+") => true,
                Some("-") => false,
                // N1 goes down and P3 goes up
                None => !name.to_uppercase().starts_with('N'),
                Some(_) => return Err(wrong()),
            };
            if b > a { Ok((name.to_string(), a, b, upwards)) } else { Err(wrong()) }
        })
        .collect()
}

pub fn components(average: &[f64], fs: f64, start_s: f64, windows: &[(String, f64, f64, bool)]) -> DspResult<Vec<Component>> {
    windows
        .iter()
        .map(|(name, a, b, upwards)| {
            let index = |t: f64| ((t - start_s) * fs).round();
            let (i, j) = (index(*a), index(*b));
            if i < 0.0 || j as usize >= average.len() || j - i < 2.0 {
                return Err(DspError::InvalidArgument(format!("the window of {name} lies outside the response")));
            }
            let (i, j) = (i as usize, j as usize);
            let sign = if *upwards { 1.0 } else { -1.0 };
            let part = &average[i..=j];
            let top = (0..part.len()).fold(0, |best, k| if sign * part[k] > sign * part[best] { k } else { best });
            let area: Vec<f64> = part.iter().map(|v| (sign * v).max(0.0)).collect();
            let half = 0.5 * area.iter().sum::<f64>();
            let mut sum = 0.0;
            let middle = area
                .iter()
                .position(|v| {
                    sum += v;
                    sum >= half && half > 0.0
                })
                .unwrap_or(top);
            Ok(Component {
                name: name.clone(),
                from_s: *a,
                to_s: *b,
                upwards: *upwards,
                peak: part[top],
                peak_s: start_s + (i + top) as f64 / fs,
                mean: stats::mean(part),
                half_area_s: start_s + (i + middle) as f64 / fs,
            })
        })
        .collect()
}

/// Burst suppression: stretches of at least `min_s` in which the filtered signal stays within
/// `limit` of zero. Returns them and the suppression ratio (percent) in windows of `window_s`.
pub fn suppression(x: &[f64], fs: f64, limit: f64, min_s: f64, window_s: f64) -> DspResult<(Vec<(f64, f64)>, Vec<f64>)> {
    if x.len() < (2.0 * window_s * fs) as usize {
        return Err(DspError::TooShort { needed: (2.0 * window_s * fs) as usize, got: x.len() });
    }
    let y = sosfiltfilt(&butter(3, FilterKind::Bandpass, &[0.5, (30.0f64).min(0.45 * fs)], fs)?, x)?;
    let mut flat: Vec<(usize, usize)> = Vec::new();
    let mut i = 0;
    while i < y.len() {
        if y[i].abs() > limit {
            i += 1;
            continue;
        }
        let start = i;
        while i < y.len() && y[i].abs() <= limit {
            i += 1;
        }
        if (i - start) as f64 >= min_s * fs {
            flat.push((start, i));
        }
    }
    let mut is_flat = vec![false; y.len()];
    for (a, b) in &flat {
        is_flat[*a..*b].fill(true);
    }
    let width = ((window_s * fs) as usize).max(1);
    let ratio =
        is_flat.chunks(width).filter(|c| c.len() * 2 >= width).map(|c| 100.0 * c.iter().filter(|f| **f).count() as f64 / c.len() as f64).collect();
    Ok((flat.into_iter().map(|(a, b)| (a as f64 / fs, b as f64 / fs)).collect(), ratio))
}

/// Filters that make the power of one class large and that of the other small.
#[derive(Debug, Clone, PartialEq, Default)]
pub struct Patterns {
    /// One filter in each row; the first belong to class A, the last to class B.
    pub filters: Vec<Vec<f64>>,
    /// How each source shows at the electrodes.
    pub patterns: Vec<Vec<f64>>,
    /// Share of class A in the power behind each filter.
    pub shares: Vec<f64>,
    /// Log of the power behind each filter, for every trial.
    pub features: Vec<Vec<f64>>,
    /// Share of right answers for trials that neither the filters nor the classifier had seen.
    pub accuracy_pct: f64,
    /// What guessing reaches in one of twenty cases.
    pub chance_pct: f64,
    pub n_a: usize,
    pub n_b: usize,
}

type Trial = Vec<Vec<f64>>;

fn trial_covariance(t: &Trial) -> Mat {
    let n = t.len();
    let mut c = Mat::zeros(n, n);
    let mut trace = 0.0;
    for i in 0..n {
        for j in i..n {
            let v: f64 = t[i].iter().zip(&t[j]).map(|(a, b)| a * b).sum();
            c.set(i, j, v);
            c.set(j, i, v);
        }
        trace += c.get(i, i);
    }
    c.scale(1.0 / trace.max(1e-300));
    c
}

/// The filters of common spatial patterns (Ramoser, Müller-Gerking & Pfurtscheller 2000): `pairs` from
/// each end. Returns filters, patterns and the share of class A.
fn spatial_filters(trials: &[&Trial], is_a: &[bool], pairs: usize) -> DspResult<(Vec<Vec<f64>>, Vec<Vec<f64>>, Vec<f64>)> {
    let n = trials[0].len();
    let mean = |a: bool| {
        let own: Vec<Mat> = trials.iter().zip(is_a).filter(|(_, c)| **c == a).map(|(t, _)| trial_covariance(t)).collect();
        let mut m = Mat::zeros(n, n);
        for c in &own {
            m.data.iter_mut().zip(&c.data).for_each(|(x, y)| *x += y / own.len() as f64);
        }
        m
    };
    let (a, b) = (mean(true), mean(false));
    let mut both = a.clone();
    both.data.iter_mut().zip(&b.data).for_each(|(x, y)| *x += y);
    let (values, vectors) = symmetric_eigen(&both)?;
    // directions without power (after an average reference, for example) carry nothing
    let kept: Vec<usize> = (0..n).filter(|k| values[*k] > 1e-9 * values[0]).collect();
    let white: Vec<Vec<f64>> = kept.iter().map(|k| (0..n).map(|i| vectors.get(i, *k) / values[*k].sqrt()).collect()).collect();
    let white = Mat::from_rows(&white);
    let turned = white.matmul(&a)?.matmul(&white.transpose())?;
    let (shares, inner) = symmetric_eigen(&turned)?;
    let all = inner.transpose().matmul(&white)?;
    let m = kept.len();
    let pairs = pairs.clamp(1, (m / 2).max(1));
    let chosen: Vec<usize> = (0..pairs).chain(m - pairs..m).collect();
    let filters: Vec<Vec<f64>> = chosen.iter().map(|k| all.row(*k).to_vec()).collect();
    // the pattern of a filter is the covariance of its source with the electrodes
    let patterns = filters.iter().map(|w| both.mul_vec(w)).collect();
    Ok((filters, patterns, chosen.iter().map(|k| shares[*k]).collect()))
}

fn log_powers(t: &Trial, filters: &[Vec<f64>]) -> Vec<f64> {
    let powers: Vec<f64> = filters
        .iter()
        .map(|w| {
            let n = t[0].len();
            (0..n).map(|i| w.iter().zip(t).map(|(a, x)| a * x[i]).sum::<f64>().powi(2)).sum::<f64>() / n as f64
        })
        .collect();
    let sum: f64 = powers.iter().sum();
    powers.iter().map(|p| (p / sum.max(1e-300)).max(1e-300).ln()).collect()
}

/// Common spatial patterns of two kinds of trials with an honest test: in each of `folds` rounds the
/// filters and the classifier (LDA) are made without the trials that they are tested on.
/// `trials[k][channel]` are band-passed samples.
pub fn common_patterns(trials: &[Trial], is_a: &[bool], pairs: usize, folds: usize) -> DspResult<Patterns> {
    let (n_a, n_b) = (is_a.iter().filter(|a| **a).count(), is_a.iter().filter(|a| !**a).count());
    if n_a < 4 || n_b < 4 {
        return Err(DspError::InvalidArgument(format!("each kind needs at least four trials; there are {n_a} and {n_b}")));
    }
    if trials[0].len() < 2 {
        return Err(DspError::InvalidArgument("spatial patterns need at least two channels".into()));
    }
    // the kinds are spread evenly over the rounds, in the order of the recording
    let folds = folds.clamp(2, n_a.min(n_b));
    let (mut a, mut b) = (0, 0);
    let round: Vec<usize> = is_a
        .iter()
        .map(|is_a| {
            let k = if *is_a { &mut a } else { &mut b };
            *k += 1;
            (*k - 1) % folds
        })
        .collect();
    let mut right = 0;
    for f in 0..folds {
        let learn: Vec<usize> = (0..trials.len()).filter(|k| round[*k] != f).collect();
        let kinds: Vec<bool> = learn.iter().map(|k| is_a[*k]).collect();
        let (filters, _, _) = spatial_filters(&learn.iter().map(|k| &trials[*k]).collect::<Vec<_>>(), &kinds, pairs)?;
        let points: Vec<Vec<f64>> = learn.iter().map(|k| log_powers(&trials[*k], &filters)).collect();
        // the powers add up to one, so the last of them says nothing new
        let short = |v: &[f64]| v[..v.len() - 1].to_vec();
        let model =
            cluster::fit_lda(&points.iter().map(|p| short(p)).collect::<Vec<_>>(), &kinds.iter().map(|k| usize::from(*k)).collect::<Vec<_>>())?;
        right += (0..trials.len())
            .filter(|k| round[*k] == f)
            .filter(|k| (model.predict(&short(&log_powers(&trials[*k], &filters))) == 1) == is_a[*k])
            .count();
    }
    let n = trials.len();
    let (filters, patterns, shares) = spatial_filters(&trials.iter().collect::<Vec<_>>(), is_a, pairs)?;
    // smallest number of right answers that guessing reaches in fewer than one of twenty cases
    let guess = n_a.max(n_b) as f64 / n as f64;
    let more_than = |k: usize| stats::beta_inc(k as f64 + 1.0, (n - k) as f64, guess);
    let limit = (0..n).find(|k| more_than(*k) < 0.05).unwrap_or(n);
    Ok(Patterns {
        features: trials.iter().map(|t| log_powers(t, &filters)).collect(),
        filters,
        patterns,
        shares,
        accuracy_pct: 100.0 * right as f64 / n as f64,
        chance_pct: 100.0 * limit as f64 / n as f64,
        n_a,
        n_b,
    })
}

/// The best correlation between any mix of the channels and any mix of sine and cosine waves of a
/// flicker and its harmonics (Lin et al. 2006), for each candidate frequency.
pub fn flicker(channels: &[&[f64]], fs: f64, candidates_hz: &[f64], harmonics: usize) -> DspResult<Vec<f64>> {
    let n = channels.iter().map(|c| c.len()).min().unwrap_or(0);
    if channels.is_empty() || n < 4 * (channels.len() + 2 * harmonics) {
        return Err(DspError::TooShort { needed: 4 * (channels.len() + 2 * harmonics), got: n });
    }
    let centred = |x: &[f64]| -> Vec<f64> { fiduwave_dsp::detrend_linear(x) };
    let x: Vec<Vec<f64>> = channels.iter().map(|c| centred(&c[..n])).collect();
    let product = |a: &[Vec<f64>], b: &[Vec<f64>]| -> Mat {
        Mat::from_rows(&a.iter().map(|p| b.iter().map(|q| p.iter().zip(q).map(|(u, v)| u * v).sum::<f64>()).collect()).collect::<Vec<Vec<f64>>>())
    };
    // the inverse square root makes the channels independent
    let whiten = |c: &Mat| -> DspResult<Mat> {
        let (values, vectors) = symmetric_eigen(c)?;
        let rows: Vec<Vec<f64>> = (0..c.rows)
            .filter(|k| values[*k] > 1e-10 * values[0])
            .map(|k| (0..c.rows).map(|i| vectors.get(i, k) / values[k].sqrt()).collect())
            .collect();
        Ok(Mat::from_rows(&rows))
    };
    let scale = 1.0 / product(&x, &x).data.iter().fold(1e-300f64, |m, v| m.max(v.abs()));
    let mut cxx = product(&x, &x);
    cxx.scale(scale);
    let wx = whiten(&cxx)?;
    candidates_hz
        .iter()
        .map(|f| {
            let waves: Vec<Vec<f64>> = (1..=harmonics)
                .filter(|h| *h as f64 * f < 0.5 * fs)
                .flat_map(|h| {
                    let w = 2.0 * PI * h as f64 * f / fs;
                    [(0..n).map(|i| (w * i as f64).sin()).collect::<Vec<f64>>(), (0..n).map(|i| (w * i as f64).cos()).collect()]
                })
                .map(|v| centred(&v))
                .collect();
            if waves.is_empty() {
                return Ok(f64::NAN);
            }
            let wy = whiten(&product(&waves, &waves))?;
            let mut cxy = product(&x, &waves);
            cxy.scale(scale.sqrt());
            let m = wx.matmul(&cxy)?.matmul(&wy.transpose())?;
            let square = if m.rows <= m.cols { m.matmul(&m.transpose())? } else { m.transpose().matmul(&m)? };
            Ok(symmetric_eigen(&square)?.0[0].clamp(0.0, 1.0).sqrt())
        })
        .collect()
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::Rng;
    use crate::demo::{DemoOptions, recording};

    /// A 10 Hz burst 0.3 s after every event, always with the same phase; 25 Hz comes with any phase.
    #[test]
    fn rhythms_after_an_event() {
        let mut rng = Rng::new(3);
        let fs = 250.0;
        let events: Vec<f64> = (0..60).map(|k| 2.0 + 3.0 * k as f64).collect();
        let mut x: Vec<f64> = (0..46_000).map(|_| rng.normal()).collect();
        for e in &events {
            let any = 2.0 * PI * rng.uniform();
            for i in 0..100 {
                let (at, t) = ((e * fs) as usize + 75 + i, i as f64 / fs);
                let shape = (PI * i as f64 / 100.0).sin();
                x[at] += shape * (3.0 * (2.0 * PI * 10.0 * t).sin() + 3.0 * (2.0 * PI * 25.0 * t + any).sin());
            }
        }
        let p = RhythmParams { before_s: 0.6, after_s: 1.2, rest: (-0.5, -0.1), low_hz: 5.0, high_hz: 40.0, n_freqs: 25, cycles: 6.0 };
        let r = rhythms(&x, fs, &events, &p).unwrap();
        assert_eq!(r.n_trials, 60);
        let at = |f: f64, t: f64| (r.freqs_hz.partition_point(|v| *v < f).min(24), r.t_s.partition_point(|v| *v < t));
        let (ten, later) = at(10.0, 0.5);
        let (fast, _) = at(25.0, 0.5);
        assert!(r.ersp[ten][later] > 6.0 && r.ersp[fast][later] > 5.0, "{} {}", r.ersp[ten][later], r.ersp[fast][later]);
        assert!(r.itc[ten][later] > 0.85 && r.itc[fast][later] < 2.0 * r.itc_limit, "{} {}", r.itc[ten][later], r.itc[fast][later]);
        let (_, rest) = at(10.0, -0.3);
        assert!(r.ersp[ten][rest].abs() < 2.0 && r.itc[ten][rest] < 0.4);
    }

    #[test]
    fn components_of_an_oddball() {
        let rec = recording("oddball", &DemoOptions::default()).unwrap();
        let pz = rec.channel("Pz").unwrap();
        let of = |label: &str| -> Vec<Component> {
            let events: Vec<f64> = rec.events.iter().filter(|e| e.label == label).map(|e| e.time_s).collect();
            let r = crate::eeg::erp(&pz.data, pz.fs, &events, 0.2, 0.8, 0.2, None).unwrap();
            components(&r.average, pz.fs, -0.2, &component_windows("N1 0.07-0.15 -, P3 0.25-0.5 +").unwrap()).unwrap()
        };
        let (rare, usual) = (of("target"), of("standard"));
        // the model: 9 µV at 360 ms for rare tones only
        assert!((rare[1].peak - 9.0).abs() < 2.5 && (rare[1].peak_s - 0.36).abs() < 0.04, "{:?}", rare[1]);
        assert!(usual[1].mean < 2.0 && rare[1].mean > 3.0, "{} {}", usual[1].mean, rare[1].mean);
        assert!(usual[0].peak < -1.0 && !usual[0].upwards);
        for wrong in ["P3", "P3 0.5-0.2", "P3 a-b", "P3 0.2-0.5 x"] {
            assert!(component_windows(wrong).is_err(), "{wrong}");
        }
    }

    #[test]
    fn suppression_has_its_share() {
        let mut rng = Rng::new(2);
        let fs = 100.0;
        // three of every five seconds are nearly flat
        let x: Vec<f64> = (0..30_000)
            .map(|i| if i % 500 < 200 { 40.0 * (2.0 * PI * 3.0 * i as f64 / fs).sin() + 10.0 * rng.normal() } else { 0.5 * rng.normal() })
            .collect();
        let (flat, ratio) = suppression(&x, fs, 5.0, 0.5, 60.0).unwrap();
        assert!((flat.len() as i64 - 60).abs() <= 1, "{}", flat.len());
        assert_eq!(ratio.len(), 5);
        assert!(ratio.iter().all(|r| (r - 57.0).abs() < 6.0), "{ratio:?}");
    }

    #[test]
    fn imagined_movement_is_told_apart() {
        let rec = recording("motor_imagery", &DemoOptions::default()).unwrap();
        let fs = rec.channels[0].fs;
        let band = |x: &[f64]| sosfiltfilt(&butter(4, FilterKind::Bandpass, &[8.0, 30.0], fs).unwrap(), x).unwrap();
        let clean: Vec<Vec<f64>> = rec.channels.iter().map(|c| band(&c.data)).collect();
        let marks: Vec<(f64, bool)> =
            rec.events.iter().filter(|e| e.label.ends_with("hand")).map(|e| (e.time_s, e.label.starts_with("left"))).collect();
        let cut = |t: f64| -> Trial { clean.iter().map(|c| c[((t + 0.5) * fs) as usize..((t + 3.5) * fs) as usize].to_vec()).collect() };
        let trials: Vec<Trial> = marks.iter().map(|m| cut(m.0)).collect();
        let kinds: Vec<bool> = marks.iter().map(|m| m.1).collect();
        let p = common_patterns(&trials, &kinds, 1, 5).unwrap();
        assert!(p.accuracy_pct > 85.0 && p.accuracy_pct > p.chance_pct, "{} {}", p.accuracy_pct, p.chance_pct);
        // the patterns lie over the hand areas of both sides
        let strongest = |w: &[f64]| rec.channels[(0..w.len()).max_by(|a, b| w[*a].abs().total_cmp(&w[*b].abs())).unwrap()].name.clone();
        let two = [strongest(&p.patterns[0]), strongest(&p.patterns[1])];
        assert!(two.contains(&"C3".to_string()) && two.contains(&"C4".to_string()), "{two:?}");
        // with shuffled labels nothing is left
        let mixed: Vec<bool> = (0..kinds.len()).map(|k| (k / 2) % 2 == 0).collect();
        let q = common_patterns(&trials, &mixed, 1, 5).unwrap();
        assert!(q.accuracy_pct < p.accuracy_pct - 15.0, "{}", q.accuracy_pct);
    }

    #[test]
    fn a_flicker_is_recognised() {
        let mut rng = Rng::new(7);
        let fs = 250.0;
        for truth in [8.0, 10.0, 12.0, 15.0] {
            let make = |rng: &mut Rng, size: f64| -> Vec<f64> {
                (0..1000)
                    .map(|i| {
                        size * (2.0 * PI * truth * i as f64 / fs + 0.4).sin()
                            + 0.3 * size * (4.0 * PI * truth * i as f64 / fs).sin()
                            + 2.0 * rng.normal()
                    })
                    .collect()
            };
            let (o1, o2, cz) = (make(&mut rng, 1.0), make(&mut rng, 0.8), make(&mut rng, 0.1));
            let r = flicker(&[&o1, &o2, &cz], fs, &[8.0, 10.0, 12.0, 15.0], 2).unwrap();
            let best = (0..4).max_by(|a, b| r[*a].total_cmp(&r[*b])).unwrap();
            assert_eq!([8.0, 10.0, 12.0, 15.0][best], truth, "{r:?}");
            assert!(r[best] > 0.3 && r[best] <= 1.0);
        }
        // a perfect wave correlates perfectly
        let pure: Vec<f64> = (0..1000).map(|i| (2.0 * PI * 12.0 * i as f64 / fs + 1.0).sin()).collect();
        assert!((flicker(&[&pure], fs, &[12.0], 1).unwrap()[0] - 1.0).abs() < 1e-6);
    }
}
