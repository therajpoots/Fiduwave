//! More EMG: activity over the cycles of a movement, the speed along the muscle fibres, needle
//! recordings, and the answer of a muscle to a stimulus of its nerve.

use fiduwave_dsp::{DspError, DspResult, coupling, stats};

/// The Teager-Kaiser energy: large where amplitude and frequency rise together, which makes the start
/// of a contraction stand out (Li, Zhou & Aruin 2007; Solnik et al. 2010).
pub fn teager_kaiser(x: &[f64]) -> Vec<f64> {
    let n = x.len();
    let mut out: Vec<f64> = (0..n).map(|i| if i == 0 || i + 1 >= n { 0.0 } else { x[i] * x[i] - x[i - 1] * x[i + 1] }).collect();
    if n > 2 {
        (out[0], out[n - 1]) = (out[1], out[n - 2]);
    }
    out
}

/// Activity over the movement cycle, 0 to 100 percent.
#[derive(Debug, Clone, PartialEq, Default)]
pub struct Cycles {
    pub percent: Vec<f64>,
    pub mean: Vec<f64>,
    pub sd: Vec<f64>,
    /// One row for each cycle.
    pub rows: Vec<Vec<f64>>,
    /// 0 when all cycles are alike, about 1 when they have nothing in common (Hershler & Milner 1978).
    pub variance_ratio: f64,
    /// Where the mean is above half of its range, as percent of the cycle.
    pub active_pct: f64,
}

/// Cut an envelope at the starts of the cycles and stretch every cycle to 101 points. Cycles much
/// longer or shorter than the usual one are left out: a start was missed or the person has stopped.
pub fn cycles(envelope: &[f64], fs: f64, starts_s: &[f64]) -> DspResult<Cycles> {
    let long: Vec<f64> = starts_s.windows(2).map(|w| w[1] - w[0]).collect();
    let usual = stats::median(&long);
    let value = |t: f64| -> f64 {
        let p = (t * fs).clamp(0.0, (envelope.len() - 1) as f64);
        let k = (p as usize).min(envelope.len().saturating_sub(2));
        envelope[k] + (p - k as f64) * (envelope[k + 1] - envelope[k])
    };
    let rows: Vec<Vec<f64>> = starts_s
        .windows(2)
        .filter(|w| ((w[1] - w[0]) / usual - 1.0).abs() < 0.35 && w[0] >= 0.0 && w[1] * fs <= envelope.len() as f64)
        .map(|w| (0..=100).map(|p| value(w[0] + (w[1] - w[0]) * p as f64 / 100.0)).collect())
        .collect();
    if rows.len() < 2 {
        return Err(DspError::InvalidArgument("at least two whole cycles are needed".into()));
    }
    let column = |p: usize| rows.iter().map(|r| r[p]).collect::<Vec<f64>>();
    let mean: Vec<f64> = (0..=100).map(|p| stats::mean(&column(p))).collect();
    let sd = (0..=100).map(|p| stats::std(&column(p), 1)).collect();
    let (n, k) = (rows.len() as f64, 101.0);
    let grand = stats::mean(&mean);
    let within: f64 = rows.iter().map(|r| r.iter().zip(&mean).map(|(v, m)| (v - m).powi(2)).sum::<f64>()).sum::<f64>() / (k * (n - 1.0));
    let all: f64 = rows.iter().flatten().map(|v| (v - grand).powi(2)).sum::<f64>() / (n * k - 1.0);
    let level = 0.5 * (stats::max(&mean) + stats::min(&mean));
    let active_pct = mean.iter().filter(|v| **v > level).count() as f64 / 1.01;
    Ok(Cycles { percent: (0..=100).map(f64::from).collect(), mean, sd, rows, variance_ratio: within / all.max(1e-300), active_pct })
}

/// The time that the potentials need from one electrode to the next, and their speed.
#[derive(Debug, Clone, PartialEq, Default)]
pub struct Conduction {
    pub delay_ms: f64,
    pub speed_m_per_s: f64,
    pub correlation: f64,
    pub lags_ms: Vec<f64>,
    pub curve: Vec<f64>,
}

/// Delay between two electrodes along the fibres by the top of their correlation, found between the
/// samples with a parabola.
pub fn conduction(a: &[f64], b: &[f64], fs: f64, distance_mm: f64, longest_ms: f64) -> DspResult<Conduction> {
    let most = ((longest_ms / 1000.0 * fs).ceil() as usize).max(2);
    let (lags, r, _) = coupling::lagged_correlation(a, b, most)?;
    let top = (0..r.len()).fold(0, |best, i| if r[i] > r[best] { i } else { best });
    let shift = if top > 0 && top + 1 < r.len() {
        let bend = r[top - 1] - 2.0 * r[top] + r[top + 1];
        if bend < 0.0 { (0.5 * (r[top - 1] - r[top + 1]) / bend).clamp(-0.5, 0.5) } else { 0.0 }
    } else {
        0.0
    };
    let delay_ms = 1000.0 * (lags[top] as f64 + shift) / fs;
    let speed_m_per_s = if delay_ms.abs() > 1e-6 { distance_mm / delay_ms.abs() } else { f64::NAN };
    Ok(Conduction { delay_ms, speed_m_per_s, correlation: r[top], lags_ms: lags.iter().map(|l| 1000.0 * *l as f64 / fs).collect(), curve: r })
}

/// Turns and amplitudes of a needle EMG (Willison 1964).
#[derive(Debug, Clone, PartialEq, Default)]
pub struct Turns {
    pub places: Vec<usize>,
    pub per_s: f64,
    /// Mean change from one turn to the next.
    pub amplitude: f64,
}

/// A turn is a change of direction after which the signal moves by at least `limit`.
pub fn turns(x: &[f64], fs: f64, limit: f64) -> Turns {
    let mut places: Vec<usize> = Vec::new();
    let mut up: Option<bool> = None;
    let mut far = 0;
    for (i, v) in x.iter().enumerate() {
        match up {
            None => {
                if (v - x[0]).abs() >= limit {
                    up = Some(*v > x[0]);
                    far = i;
                }
            }
            Some(rising) => {
                if (rising && *v > x[far]) || (!rising && *v < x[far]) {
                    far = i;
                } else if (x[far] - v).abs() >= limit {
                    places.push(far);
                    (up, far) = (Some(!rising), i);
                }
            }
        }
    }
    let steps: Vec<f64> = places.windows(2).map(|w| (x[w[1]] - x[w[0]]).abs()).collect();
    Turns { per_s: places.len() as f64 / (x.len() as f64 / fs).max(1e-9), amplitude: stats::mean(&steps), places }
}

/// One wave of a muscle after a stimulus.
#[derive(Debug, Clone, Copy, PartialEq, Default)]
pub struct Response {
    /// First moment at which the wave leaves the noise.
    pub onset_ms: f64,
    pub peak_ms: f64,
    pub peak_to_peak: f64,
    /// Area under the rectified wave, in signal units times milliseconds.
    pub area: f64,
}

/// The wave between `from_ms` and `to_ms` of an average that starts `before_ms` before the stimulus.
/// Without a wave above the noise the times are NaN.
pub fn response(average: &[f64], fs: f64, before_ms: f64, from_ms: f64, to_ms: f64) -> DspResult<Response> {
    let index = |ms: f64| ((ms + before_ms) / 1000.0 * fs).round() as usize;
    let (a, b) = (index(from_ms), index(to_ms));
    if from_ms + before_ms < 0.0 || b >= average.len() || b < a + 2 {
        return Err(DspError::InvalidArgument(format!("the window of {from_ms} to {to_ms} ms lies outside the averaged response")));
    }
    // noise: what is there before the stimulus, without the last millisecond
    let calm = &average[..index(-1.0).clamp(2, average.len())];
    let level = stats::mean(calm);
    let noise = stats::std(calm, 1);
    let part: Vec<f64> = average[a..=b].iter().map(|v| v - level).collect();
    let top = (0..part.len()).fold(0, |best, i| if part[i].abs() > part[best].abs() { i } else { best });
    let time = |i: usize| from_ms + 1000.0 * i as f64 / fs;
    let limit = (4.0 * noise).max(0.05 * part[top].abs());
    let seen = part[top].abs() > 5.0 * noise;
    // the wave may pass zero on its way: its start is the first moment that stays above the limit
    let steady = ((0.0004 * fs) as usize).max(1);
    let onset = (0..=top).find(|i| part[*i..(i + steady).min(part.len())].iter().all(|v| v.abs() >= limit)).unwrap_or(top);
    Ok(Response {
        onset_ms: if seen { time(onset) } else { f64::NAN },
        peak_ms: if seen { time(top) } else { f64::NAN },
        peak_to_peak: stats::max(&part) - stats::min(&part),
        area: part.iter().map(|v| v.abs()).sum::<f64>() * 1000.0 / fs,
    })
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::Rng;
    use crate::demo::{DemoOptions, recording};
    use std::f64::consts::PI;

    /// For a sine the energy is the square of amplitude times sin(w), at every sample.
    #[test]
    fn the_energy_of_a_sine() {
        let w = 2.0 * PI * 50.0 / 1000.0;
        let x: Vec<f64> = (0..500).map(|i| 3.0 * (w * i as f64 + 0.3).sin()).collect();
        assert!(teager_kaiser(&x).iter().all(|v| (v - (3.0 * w.sin()).powi(2)).abs() < 1e-9));
        assert_eq!(teager_kaiser(&[1.0]), [0.0]);
    }

    #[test]
    fn activity_over_the_steps_of_a_walk() {
        let rec = recording("gait", &DemoOptions::default()).unwrap();
        let of = |name: &str| rec.channel(name).unwrap();
        let starts: Vec<f64> = rec.events.iter().filter(|e| e.label == "right heel strike").map(|e| e.time_s).collect();
        let curve = |name: &str| {
            let ch = of(name);
            cycles(&crate::emg::envelope(&ch.data, ch.fs, 8.0, 4).unwrap(), ch.fs, &starts).unwrap()
        };
        let top = |c: &Cycles| (0..101).max_by(|a, b| c.mean[*a].total_cmp(&c.mean[*b])).unwrap();
        // the calf pushes off at about 45% of the cycle; the shin lifts the foot around the heel strike
        let (calf, shin) = (curve("Calf (gastrocnemius)"), curve("Shin (tibialis anterior)"));
        assert!((36..54).contains(&top(&calf)), "{}", top(&calf));
        assert!(top(&shin) < 15 || top(&shin) > 90, "{}", top(&shin));
        assert!(calf.variance_ratio < 0.4 && calf.rows.len() > 15 && calf.active_pct < 45.0, "{} {}", calf.variance_ratio, calf.active_pct);
    }

    #[test]
    fn four_metres_a_second_along_the_fibres() {
        let mut rng = Rng::new(5);
        let fs = 2048.0;
        // a band of noise that arrives 2.5 ms later at an electrode 10 mm away
        let waves: Vec<(f64, f64, f64)> = (0..120).map(|_| (20.0 + 180.0 * rng.uniform(), 2.0 * PI * rng.uniform(), rng.normal())).collect();
        let make = |late: f64, rng: &mut Rng| -> Vec<f64> {
            (0..4096)
                .map(|i| waves.iter().map(|(f, p, a)| a * (2.0 * PI * f * (i as f64 / fs - late) + p).sin()).sum::<f64>() + 0.5 * rng.normal())
                .collect()
        };
        let (a, b) = (make(0.0, &mut rng), make(0.0025, &mut rng));
        let c = conduction(&a, &b, fs, 10.0, 10.0).unwrap();
        assert!((c.speed_m_per_s - 4.0).abs() < 0.1 && c.correlation > 0.95, "{} m/s, r {}", c.speed_m_per_s, c.correlation);
    }

    #[test]
    fn turns_of_a_known_zigzag() {
        // 0.2 mV up and down, 50 times a second, with small shivers that do not count
        let x: Vec<f64> = (0..10_000)
            .map(|i| 0.1 * (2.0 * PI * 50.0 * i as f64 / 10_000.0).sin() + 0.01 * (2.0 * PI * 2000.0 * i as f64 / 10_000.0).sin())
            .collect();
        let t = turns(&x, 10_000.0, 0.1);
        assert!((t.per_s - 100.0).abs() < 2.0 && (t.amplitude - 0.22).abs() < 0.01, "{} {}", t.per_s, t.amplitude);
    }

    #[test]
    fn the_two_waves_of_a_stimulated_nerve() {
        let rec = recording("nerve", &DemoOptions::default()).unwrap();
        let ch = &rec.channels[0];
        let events: Vec<f64> = rec.events.iter().filter(|e| e.label == "stimulus").map(|e| e.time_s).collect();
        let r = crate::eeg::erp(&ch.data, ch.fs, &events, 0.02, 0.08, 0.015, None).unwrap();
        let (m, h) = (response(&r.average, ch.fs, 20.0, 3.0, 20.0).unwrap(), response(&r.average, ch.fs, 20.0, 25.0, 50.0).unwrap());
        // the model: the direct wave starts after 5 ms, the reflex after 30 ms with 40% of its height
        assert!((m.onset_ms - 5.0).abs() < 1.0 && (h.onset_ms - 30.0).abs() < 1.5, "{} {}", m.onset_ms, h.onset_ms);
        assert!((h.peak_to_peak / m.peak_to_peak - 0.4).abs() < 0.05, "{}", h.peak_to_peak / m.peak_to_peak);
        assert!(m.peak_ms > m.onset_ms && response(&r.average, ch.fs, 20.0, 50.0, 200.0).is_err());
        let empty = response(&r.average, ch.fs, 20.0, 62.0, 78.0).unwrap();
        assert!(empty.onset_ms.is_nan());
    }
}
