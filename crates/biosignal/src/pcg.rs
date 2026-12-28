//! Phonocardiogram pack: Shannon-energy envelope, S1/S2 segmentation by the systole/diastole
//! duration rule, heart rate and timing, and murmur energy features for research screening.

use fiduwave_dsp::iir::{FilterKind, butter, sosfiltfilt};
use fiduwave_dsp::stats;
use fiduwave_dsp::{DspError, DspResult};
use std::collections::BTreeMap;

/// Normalised average Shannon energy envelope (Liang et al. 1997) at the input rate.
pub fn shannon_envelope(x: &[f64], fs: f64, window_s: f64) -> DspResult<Vec<f64>> {
    let sos = butter(4, FilterKind::Bandpass, &[25.0, (400.0f64).min(0.45 * fs)], fs)?;
    let b = sosfiltfilt(&sos, x)?;
    let mx = b.iter().map(|v| v.abs()).fold(0.0, f64::max).max(1e-12);
    let e: Vec<f64> = b
        .iter()
        .map(|v| {
            let a = (v / mx).powi(2);
            if a > 0.0 { -a * a.ln() } else { 0.0 }
        })
        .collect();
    let env = fiduwave_dsp::smooth::moving_average(&e, ((window_s * fs) as usize).max(4));
    let m = stats::mean(&env);
    let s = stats::std(&env, 0).max(1e-12);
    Ok(env.iter().map(|v| (v - m) / s).collect())
}

#[derive(Debug, Clone, PartialEq, Default)]
pub struct HeartSounds {
    pub s1: Vec<usize>,
    pub s2: Vec<usize>,
    pub heart_rate_bpm: f64,
    pub mean_systole_s: f64,
    pub mean_diastole_s: f64,
    /// How much the loudness of one beat is like that of the next, 0 to 1.
    pub periodicity: f64,
    /// Beats of the rhythm, also those whose sounds were too soft to mark.
    pub beats: usize,
    pub envelope: Vec<f64>,
}

/// A stethoscope that rubs on the skin gives clicks far louder than the heart. Every half second whose
/// loudest moment is more than three times the usual one loses that swing (Schmidt et al. 2010).
pub fn remove_clicks(x: &[f64], fs: f64) -> Vec<f64> {
    let mut y = x.to_vec();
    let width = ((0.5 * fs) as usize).max(1);
    let parts = y.len() / width;
    if parts < 3 {
        return y;
    }
    let top_of = |y: &[f64], k: usize| y[k * width..(k + 1) * width].iter().fold(0.0f64, |m, v| m.max(v.abs()));
    let mut tops: Vec<f64> = (0..parts).map(|k| top_of(&y, k)).collect();
    for _ in 0..20 * parts {
        let k = (0..parts).max_by(|a, b| tops[*a].total_cmp(&tops[*b])).unwrap();
        if tops[k] <= 3.0 * stats::median(&tops) {
            break;
        }
        let part = &mut y[k * width..(k + 1) * width];
        let top = (0..width).max_by(|a, b| part[*a].abs().total_cmp(&part[*b].abs())).unwrap();
        // from one passage through zero to the next
        let same_side = |i: usize| part[i] * part[top] > 0.0;
        let from = (0..top).rev().find(|i| !same_side(*i)).map_or(0, |i| i + 1);
        let to = (top..width).find(|i| !same_side(*i)).unwrap_or(width);
        part[from..to].fill(0.0);
        tops[k] = top_of(&y, k);
    }
    y
}

/// S1/S2 detection. The loudness of the sound, 200 values a second, repeats with every heartbeat: the
/// lag at which it is most like itself is the length of a beat. The chain of sounds that keeps closest
/// to that rhythm gives one sound of every beat, the average beat shows where the other one lies, and
/// the shorter of the two pauses is the systole.
pub fn s1_s2(x: &[f64], fs: f64, threshold_sd: f64) -> DspResult<HeartSounds> {
    if (x.len() as f64) < 3.0 * fs {
        return Err(DspError::TooShort { needed: (3.0 * fs) as usize, got: x.len() });
    }
    let sos = butter(4, FilterKind::Bandpass, &[25.0, (400.0f64).min(0.45 * fs)], fs)?;
    let calm = remove_clicks(&sosfiltfilt(&sos, x)?, fs);
    let power: Vec<f64> = calm.iter().map(|v| v * v).collect();
    let step = ((fs / 200.0).round() as usize).max(1);
    let rate = fs / step as f64;
    let energy: Vec<f64> = fiduwave_dsp::smooth::moving_average(&power, ((0.03 * fs) as usize).max(1)).into_iter().step_by(step).collect();
    let loudest = energy.iter().copied().fold(0.0, f64::max);
    if loudest <= 0.0 {
        return Err(DspError::InvalidArgument("the recording is silent".into()));
    }
    // a logarithm makes soft and loud beats alike; breathing and handling change the level slowly
    let quiet = stats::percentile(&energy, 20.0) + 1e-12 * loudest;
    let level: Vec<f64> = energy.iter().map(|e| (e + quiet).ln()).collect();
    let slow = fiduwave_dsp::smooth::moving_average(&level, ((2.0 * rate) as usize) | 1);
    let above: Vec<f64> = level.iter().zip(&slow).map(|(v, s)| v - s).collect();
    let size = stats::std(&above, 0);
    if size <= 1e-9 {
        return Err(DspError::InvalidArgument("the loudness never changes: these are no heart sounds".into()));
    }
    let env: Vec<f64> = above.iter().map(|v| v / size).collect();
    let n = env.len();

    let (shortest, longest) = ((0.3 * rate) as usize, ((2.0 * rate) as usize).min(n / 2));
    let alike: Vec<f64> =
        (0..(3 * longest + 1).min(n - 1)).map(|lag| fiduwave_dsp::linalg::dot(&env[..n - lag], &env[lag..]) / (n - lag) as f64).collect();
    // a true beat is alike after one, two and three beats; rates far from 75 a minute need more proof
    let proof = |lag: usize| -> f64 {
        let there: Vec<f64> = (1..=3).filter_map(|k| alike.get(k * lag).copied()).collect();
        let away = (60.0 * rate / lag as f64 / 75.0).ln() / 0.55;
        stats::mean(&there) * (-0.5 * away * away).exp()
    };
    let tops: Vec<(usize, f64)> = (shortest.max(1)..longest)
        .filter(|&l| alike[l] >= alike[l - 1] && alike[l] >= alike[l + 1])
        .map(|l| (l, proof(l)))
        .filter(|(_, p)| *p > 0.0)
        .collect();
    let best = tops.iter().map(|t| t.1).fold(0.0, f64::max);
    // of two that fit as well the shorter one: two beats are alike after two beats, too
    let period = tops
        .iter()
        .find(|t| t.1 >= 0.85 * best)
        .map(|t| t.0)
        .ok_or_else(|| DspError::InvalidArgument("no rhythm was found that a heart could have".into()))?;

    // the chain with the loudest sounds and the steadiest steps
    let steps: Vec<(usize, f64)> = (period / 2..=(17 * period) / 10).map(|s| (s, 30.0 * (s as f64 / period as f64).ln().powi(2))).collect();
    let (mut gain, mut before) = (env.clone(), vec![usize::MAX; n]);
    for t in 0..n {
        let mut most = 0.0;
        for (s, cost) in &steps {
            if *s > t {
                break;
            }
            let g = gain[t - s] - cost;
            if g > most {
                most = g;
                before[t] = t - s;
            }
        }
        gain[t] += most;
    }
    let mut at = (n - period.min(n)..n).max_by(|a, b| gain[*a].total_cmp(&gain[*b])).unwrap();
    let mut chain = vec![at];
    while before[at] != usize::MAX {
        at = before[at];
        chain.push(at);
    }
    chain.reverse();

    // how loud it is on average so long after, and so long before, the sounds of the chain
    let (near, far) =
        ((0.15 * rate) as usize, ((0.62 * rate) as usize).min(period.saturating_sub((0.15 * rate) as usize)).max((0.15 * rate) as usize + 1));
    let average = |ahead: bool, d: usize| {
        let all: Vec<f64> =
            chain.iter().filter_map(|&t| if ahead { env.get(t + d) } else { t.checked_sub(d).and_then(|k| env.get(k)) }.copied()).collect();
        if all.is_empty() { f64::NEG_INFINITY } else { stats::mean(&all) }
    };
    let loudest_at = |ahead: bool| (near..far).map(|d| (d, average(ahead, d))).max_by(|a, b| a.1.total_cmp(&b.1)).unwrap();
    let (after, earlier) = (loudest_at(true), loudest_at(false));
    // the systole takes about 0.31 s at 70 beats a minute and less in a fast heart
    let systole = rate * (0.40 - 0.0013 * 60.0 * rate / period as f64);
    let doubt = |(d, height): (usize, f64)| (d as f64 - systole).abs() - 0.04 * rate * height;
    let chain_is_s1 = doubt(after) <= doubt(earlier);
    let reach = (0.07 * rate) as usize;
    let other_of = |t: usize| -> Option<usize> {
        let middle = if chain_is_s1 { t + after.0 } else { t.checked_sub(earlier.0)? };
        let (a, b) = (middle.saturating_sub(reach), (middle + reach + 1).min(n));
        (a..b).max_by(|p, q| env[*p].total_cmp(&env[*q])).filter(|p| env[*p] > threshold_sd)
    };
    let others: Vec<usize> = chain.iter().filter_map(|&t| other_of(t)).collect();
    let heard: Vec<usize> = chain.iter().copied().filter(|&t| env[t] > threshold_sd).collect();
    let (s1, s2) = if chain_is_s1 { (heard, others) } else { (others, heard) };

    // back to the full rate: every mark moves to the strongest 40 ms of plain energy nearby
    let loud = fiduwave_dsp::smooth::moving_average(&power, ((0.04 * fs) as usize).max(3) | 1);
    let nearby = ((0.045 * fs) as usize).max(1);
    let centre = |t: usize| {
        let p = (t * step).min(loud.len() - 1);
        fiduwave_dsp::peaks::argmax_in(&loud, p.saturating_sub(nearby), (p + nearby + 1).min(loud.len()))
    };
    let [s1, s2] = [s1, s2].map(|marks| {
        let mut moved: Vec<usize> = marks.into_iter().map(centre).collect();
        moved.dedup();
        moved
    });
    // pauses between a sound and the next one of the other kind, if that belongs to the same beat
    let pauses = |from: &[usize], to: &[usize]| -> f64 {
        let all: Vec<f64> =
            from.iter().filter_map(|a| to.iter().find(|b| *b > a).map(|b| (b - a) as f64 / fs)).filter(|d| *d < period as f64 / rate).collect();
        if all.is_empty() { f64::NAN } else { stats::median(&all) }
    };
    let beats: Vec<f64> = chain.windows(2).map(|w| (w[1] - w[0]) as f64 / rate).collect();
    Ok(HeartSounds {
        heart_rate_bpm: 60.0 / if beats.is_empty() { period as f64 / rate } else { stats::median(&beats) },
        mean_systole_s: pauses(&s1, &s2),
        mean_diastole_s: pauses(&s2, &s1),
        periodicity: alike[period],
        beats: chain.len(),
        s1,
        s2,
        envelope: shannon_envelope(x, fs, 0.02)?,
    })
}

/// Murmur-oriented features for research screening (not a diagnosis): energy of the 25–400 Hz
/// band within systole and diastole relative to the energy of S1, and the spectral centroid of
/// systole. The sounds themselves last about 0.1 s and are left out of both pauses.
pub fn murmur_features(x: &[f64], fs: f64, hs: &HeartSounds) -> BTreeMap<String, f64> {
    let mut m = BTreeMap::new();
    let sos = match butter(4, FilterKind::Bandpass, &[25.0, (400.0f64).min(0.45 * fs)], fs) {
        Ok(s) => s,
        Err(_) => return m,
    };
    let b = match sosfiltfilt(&sos, x) {
        Ok(v) => v,
        Err(_) => return m,
    };
    let of = |seconds: f64| (seconds * fs) as usize;
    let (after_s1, before_s2, after_s2, before_s1) = (of(0.075), of(0.055), of(0.06), of(0.08));
    let energy =
        |a: usize, c: usize| -> f64 { if c > a && c <= b.len() { b[a..c].iter().map(|v| v * v).sum::<f64>() / (c - a) as f64 } else { 0.0 } };
    let mut sys_e = Vec::new();
    let mut dia_e = Vec::new();
    let mut sound_e = Vec::new();
    let mut centroids = Vec::new();
    let freqs_len = (0.2 * fs) as usize;
    for &a in &hs.s1 {
        if let Some(&c) = hs.s2.iter().find(|&&c| c > a) {
            sound_e.push(energy(a.saturating_sub(of(0.025)), a + of(0.025)));
            let (ms, me) = (a + after_s1, c.saturating_sub(before_s2));
            if me > ms + 8 {
                sys_e.push(energy(ms, me));
                let seg = &b[ms..me.min(ms + freqs_len.max(16))];
                if let Ok(sp) =
                    fiduwave_dsp::spectral::periodogram(seg, fs, fiduwave_dsp::spectral::Detrend::Constant, fiduwave_dsp::spectral::Scaling::Density)
                {
                    centroids.push(fiduwave_dsp::features::spectral_shape(&sp.freqs_hz, &sp.power).centroid_hz);
                }
            }
            if let Some(&n1) = hs.s1.iter().find(|&&n| n > c) {
                let (ds, de) = (c + after_s2, n1.saturating_sub(before_s1));
                if de > ds + 8 {
                    dia_e.push(energy(ds, de));
                }
            }
        }
    }
    let mean_or_nan = |v: &[f64]| if v.is_empty() { f64::NAN } else { stats::mean(v) };
    let se = mean_or_nan(&sound_e).max(1e-300);
    m.insert("systolic_energy_ratio".into(), mean_or_nan(&sys_e) / se);
    m.insert("diastolic_energy_ratio".into(), mean_or_nan(&dia_e) / se);
    m.insert("systolic_centroid_hz".into(), mean_or_nan(&centroids));
    m.insert("heart_rate_bpm".into(), hs.heart_rate_bpm);
    m.insert("systole_s".into(), hs.mean_systole_s);
    m.insert("diastole_s".into(), hs.mean_diastole_s);
    m.insert("periodicity".into(), hs.periodicity);
    m.insert("n_s1".into(), hs.s1.len() as f64);
    m.insert("n_s2".into(), hs.s2.len() as f64);
    m
}

#[cfg(test)]
mod tests {
    use super::*;
    use std::f64::consts::PI;

    #[test]
    fn segments_synthetic_heart_sounds() {
        let fs = 2000.0;
        let n = 40000; // 20 s
        let mut rng = crate::Rng::new(4);
        let mut x: Vec<f64> = (0..n).map(|_| 0.005 * rng.normal()).collect();
        let mut t = 0.3;
        let mut truth_s1 = Vec::new();
        while t < 19.5 {
            for (off, f, amp) in [(0.0, 50.0, 1.0), (0.32, 80.0, 0.7)] {
                let s = ((t + off) * fs) as usize;
                for k in 0..(0.08 * fs) as usize {
                    let w = (PI * k as f64 / (0.08 * fs)).sin();
                    x[s + k] += amp * w * (2.0 * PI * f * k as f64 / fs).sin();
                }
            }
            truth_s1.push(t);
            t += 0.85;
        }
        let hs = s1_s2(&x, fs, 0.5).unwrap();
        assert!((hs.heart_rate_bpm - 60.0 / 0.85).abs() < 3.0, "{}", hs.heart_rate_bpm);
        assert!((hs.mean_systole_s - 0.32).abs() < 0.006, "{}", hs.mean_systole_s);
        let found = truth_s1.iter().filter(|t| hs.s1.iter().any(|&s| (s as f64 / fs - **t - 0.04).abs() < 0.06)).count();
        assert!(found as f64 > 0.8 * truth_s1.len() as f64, "{found} of {}", truth_s1.len());
        let m = murmur_features(&x, fs, &hs);
        assert!(m["systolic_energy_ratio"] < 0.02, "{m:?}");
    }

    /// The demo heart gets a murmur between S1 and S2 after ten seconds; the sounds stay where they are.
    #[test]
    fn a_murmur_shows_in_systole_only() {
        let rec = crate::demo::recording("heart", &crate::demo::DemoOptions::default()).unwrap();
        let ch = &rec.channels[0];
        let half = ch.data.len() / 2;
        let of = |x: &[f64]| {
            let hs = s1_s2(x, ch.fs, 0.5).unwrap();
            murmur_features(x, ch.fs, &hs)
        };
        let (calm, murmur) = (of(&ch.data[..half]), of(&ch.data[half..]));
        for m in [&calm, &murmur] {
            assert!((m["systole_s"] - 0.31).abs() < 0.006, "{m:?}");
            assert!((m["heart_rate_bpm"] - 70.0).abs() < 3.0, "{m:?}");
        }
        assert!(murmur["systolic_energy_ratio"] > 5.0 * calm["systolic_energy_ratio"], "{calm:?} {murmur:?}");
        assert!(murmur["diastolic_energy_ratio"] < 2.0 * calm["diastolic_energy_ratio"], "{calm:?} {murmur:?}");
        assert!(murmur["systolic_centroid_hz"] > 120.0, "{murmur:?}");
    }
}
