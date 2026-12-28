//! Sleep and the rhythm of the day: the summary of a hypnogram, sleep from the movement of the wrist,
//! and the 24-hour rhythm of any long recording.

use fiduwave_dsp::linalg::{Mat, lstsq};
use fiduwave_dsp::{DspError, DspResult, stats};
use std::collections::BTreeMap;
use std::f64::consts::PI;

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum Stage {
    Wake,
    N1,
    N2,
    N3,
    Rem,
    /// Movement, or not scored.
    Unknown,
}

impl Stage {
    pub const NAMES: [(Stage, &'static str); 5] =
        [(Stage::Wake, "wake"), (Stage::N1, "N1"), (Stage::N2, "N2"), (Stage::N3, "N3"), (Stage::Rem, "REM")];

    /// From a label such as "Sleep stage N2", "Sleep stage 3", "SLEEP-REM", "W" or "wake".
    /// `None` when the label says nothing about sleep.
    pub fn parse(label: &str) -> Option<Stage> {
        let text = label.trim().to_lowercase();
        let tail =
            text.strip_prefix("sleep stage").or_else(|| text.strip_prefix("sleep-")).or_else(|| text.strip_prefix("stage")).unwrap_or(&text).trim();
        match tail {
            "w" | "wake" | "awake" | "s0" | "0" => Some(Stage::Wake),
            "1" | "n1" | "s1" => Some(Stage::N1),
            "2" | "n2" | "s2" => Some(Stage::N2),
            // the old stages 3 and 4 are one stage today (AASM)
            "3" | "4" | "n3" | "n4" | "s3" | "s4" => Some(Stage::N3),
            "r" | "rem" => Some(Stage::Rem),
            "?" | "m" | "mt" | "movement time" | "unknown" | "unscored" if text != tail || text == "movement time" => Some(Stage::Unknown),
            _ => None,
        }
    }

    /// From a number: 0 wake, 1 to 3 (and 4) sleep, 5 REM.
    pub fn from_code(code: f64) -> Stage {
        match code.round() as i64 {
            0 => Stage::Wake,
            1 => Stage::N1,
            2 => Stage::N2,
            3 | 4 => Stage::N3,
            5 => Stage::Rem,
            _ => Stage::Unknown,
        }
    }

    pub fn is_sleep(self) -> bool {
        matches!(self, Stage::N1 | Stage::N2 | Stage::N3 | Stage::Rem)
    }

    /// The height in a hypnogram: wake on top, then REM, N1, N2, N3.
    pub fn height(self) -> f64 {
        match self {
            Stage::Wake => 4.0,
            Stage::Rem => 3.0,
            Stage::N1 => 2.0,
            Stage::N2 => 1.0,
            Stage::N3 => 0.0,
            Stage::Unknown => f64::NAN,
        }
    }
}

/// The numbers of a night (definitions of the AASM manual), from lights out to lights on: the whole
/// list of epochs.
pub fn night(stages: &[Stage], epoch_s: f64) -> BTreeMap<String, f64> {
    let minutes = |n: usize| n as f64 * epoch_s / 60.0;
    let mut m = BTreeMap::new();
    let mut put = |key: &str, v: f64| {
        m.insert(key.to_string(), v);
    };
    let asleep = stages.iter().filter(|s| s.is_sleep()).count();
    let first = stages.iter().position(|s| s.is_sleep());
    let last = stages.iter().rposition(|s| s.is_sleep());
    put("time_in_bed_min", minutes(stages.len()));
    put("total_sleep_min", minutes(asleep));
    put("sleep_efficiency_pct", 100.0 * asleep as f64 / stages.len().max(1) as f64);
    put("sleep_latency_min", first.map_or(f64::NAN, minutes));
    let rem = first.and_then(|f| stages[f..].iter().position(|s| *s == Stage::Rem));
    put("rem_latency_min", rem.map_or(f64::NAN, minutes));
    let (mut awake, mut wakings) = (0, 0);
    if let (Some(a), Some(b)) = (first, last) {
        // awake after falling asleep, up to the end of the recording
        awake = stages[a..].iter().filter(|s| **s == Stage::Wake).count();
        wakings = stages[a..=b].windows(2).filter(|w| w[0].is_sleep() && w[1] == Stage::Wake).count();
    }
    put("wake_after_onset_min", minutes(awake));
    put("awakenings", wakings as f64);
    for (stage, key) in [(Stage::N1, "n1_pct"), (Stage::N2, "n2_pct"), (Stage::N3, "n3_pct"), (Stage::Rem, "rem_pct")] {
        put(key, 100.0 * stages.iter().filter(|s| **s == stage).count() as f64 / asleep.max(1) as f64);
    }
    let shifts = stages.windows(2).filter(|w| w[0] != w[1]).count();
    put("stage_shifts_per_h", shifts as f64 / (minutes(asleep) / 60.0).max(1e-9));
    // REM sleep that comes again after less than 15 minutes belongs to the same period
    let pause = (15.0 * 60.0 / epoch_s) as usize;
    let (mut periods, mut before): (usize, Option<usize>) = (0, None);
    for (i, s) in stages.iter().enumerate().filter(|(_, s)| **s == Stage::Rem) {
        let _ = s;
        if before.is_none_or(|b| i - b > pause) {
            periods += 1;
        }
        before = Some(i);
    }
    put("rem_periods", periods as f64);
    m
}

/// The night within all epochs of a recording: from the first scored epoch to one past the last. Longer
/// pauses without a stage than `pause` epochs part the recording, and the part with the most sleep counts;
/// nobody scores the hours before lights out.
pub fn scored_night(stages: &[Stage], pause: usize) -> Option<(usize, usize)> {
    let mut parts: Vec<(usize, usize)> = Vec::new();
    for (i, _) in stages.iter().enumerate().filter(|(_, s)| **s != Stage::Unknown) {
        match parts.last_mut() {
            Some((_, end)) if i - *end <= pause => *end = i + 1,
            _ => parts.push((i, i + 1)),
        }
    }
    let sleep = |(a, b): &(usize, usize)| stages[*a..*b].iter().filter(|s| s.is_sleep()).count();
    // the first of equal parts
    parts.into_iter().rev().max_by_key(|p| (sleep(p), p.1 - p.0))
}

/// Asleep or awake for every minute by the weighted activity around it (Cole, Kripke et al. 1992, the
/// weights for the largest 10-second count of each minute).
pub fn cole_kripke(counts: &[f64]) -> Vec<bool> {
    const WEIGHTS: [(i64, f64); 7] = [(-4, 404.0), (-3, 598.0), (-2, 326.0), (-1, 441.0), (0, 1408.0), (1, 508.0), (2, 350.0)];
    let at = |i: i64| usize::try_from(i).ok().and_then(|i| counts.get(i)).copied().unwrap_or(0.0);
    (0..counts.len() as i64).map(|i| 1e-5 * WEIGHTS.iter().map(|(d, w)| w * at(i + d)).sum::<f64>() < 1.0).collect()
}

/// Asleep or awake for every minute (Sadeh, Sharkey & Carskadon 1994).
pub fn sadeh(counts: &[f64]) -> Vec<bool> {
    let n = counts.len() as i64;
    let part = |a: i64, b: i64| &counts[a.max(0) as usize..=b.min(n - 1) as usize];
    (0..n)
        .map(|i| {
            let around: Vec<f64> = part(i - 5, i + 5).iter().map(|c| c.min(300.0)).collect();
            let before: Vec<f64> = part(i - 5, i).iter().map(|c| c.min(300.0)).collect();
            let some = around.iter().filter(|c| (50.0..100.0).contains(*c)).count() as f64;
            let spread = if before.len() > 1 { stats::std(&before, 1) } else { 0.0 };
            7.601 - 0.065 * stats::mean(&around) - 1.08 * some - 0.056 * spread - 0.703 * (counts[i as usize].min(300.0) + 1.0).ln() >= 0.0
        })
        .collect()
}

/// The longest stretch of sleep in which no waking lasts longer than `pause` epochs: first and one past
/// the last epoch of sleep.
pub fn main_sleep(asleep: &[bool], pause: usize) -> Option<(usize, usize)> {
    let mut best: Option<(usize, usize)> = None;
    let mut now: Option<(usize, usize)> = None;
    for (i, _) in asleep.iter().enumerate().filter(|(_, s)| **s) {
        now = match now {
            Some((a, b)) if i - b <= pause => Some((a, i + 1)),
            _ => Some((i, i + 1)),
        };
        if best.is_none_or(|(a, b)| now.unwrap().1 - now.unwrap().0 > b - a) {
            best = now;
        }
    }
    best
}

/// A cosine of a known period fitted to a long recording.
#[derive(Debug, Clone, PartialEq, Default)]
pub struct Cosinor {
    /// Mean level of the curve, half of its swing, and the hour of its top.
    pub mesor: f64,
    pub amplitude: f64,
    pub peak_h: f64,
    pub r_squared: f64,
    /// Chance of such a fit without any rhythm.
    pub p: f64,
    pub fitted: Vec<f64>,
}

/// Least squares of `mesor + amplitude * cos(2 pi (t - peak) / period)`, times in hours.
pub fn cosinor(t_h: &[f64], y: &[f64], period_h: f64) -> DspResult<Cosinor> {
    let known: Vec<usize> = (0..t_h.len().min(y.len())).filter(|i| y[*i].is_finite()).collect();
    if known.len() < 6 {
        return Err(DspError::TooShort { needed: 6, got: known.len() });
    }
    let w = 2.0 * PI / period_h;
    let rows: Vec<Vec<f64>> = known.iter().map(|i| vec![1.0, (w * t_h[*i]).cos(), (w * t_h[*i]).sin()]).collect();
    let values: Vec<f64> = known.iter().map(|i| y[*i]).collect();
    let b = lstsq(&Mat::from_rows(&rows), &values)?;
    let curve = |t: f64| b[0] + b[1] * (w * t).cos() + b[2] * (w * t).sin();
    let mean = stats::mean(&values);
    let all: f64 = values.iter().map(|v| (v - mean).powi(2)).sum();
    let left: f64 = known.iter().zip(&values).map(|(i, v)| (v - curve(t_h[*i])).powi(2)).sum();
    let free = known.len() as f64 - 3.0;
    let f = ((all - left) / 2.0) / (left / free).max(1e-300);
    Ok(Cosinor {
        mesor: b[0],
        amplitude: b[1].hypot(b[2]),
        peak_h: (b[2].atan2(b[1]) / w).rem_euclid(period_h),
        r_squared: 1.0 - left / all.max(1e-300),
        p: 1.0 - stats::f_cdf(f, 2.0, free),
        fitted: t_h.iter().map(|t| curve(*t)).collect(),
    })
}

/// The rhythm of rest and activity without assuming a cosine (Witting et al. 1990; van Someren et al.
/// 1999).
#[derive(Debug, Clone, PartialEq, Default)]
pub struct Rhythm {
    /// How much the days resemble each other: 0 to 1.
    pub stability: f64,
    /// How often rest and activity change within a day: about 0 for a smooth wave, 2 for noise.
    pub variability: f64,
    /// Mean activity and start (hour of the day) of the five quietest and the ten most active hours.
    pub l5: f64,
    pub l5_h: f64,
    pub m10: f64,
    pub m10_h: f64,
    /// (M10 - L5) / (M10 + L5)
    pub relative_amplitude: f64,
    /// The average day.
    pub hours: Vec<f64>,
    pub profile: Vec<f64>,
}

/// `start_h` is the hour of the day of the first value.
pub fn rhythm(x: &[f64], epoch_s: f64, start_h: f64) -> DspResult<Rhythm> {
    let per_hour = (3600.0 / epoch_s).round() as usize;
    let days = x.len() as f64 / (24 * per_hour.max(1)) as f64;
    if per_hour == 0 || days < 2.0 {
        return Err(DspError::InvalidArgument(format!("the rhythm of rest and activity needs at least two days; this recording has {days:.1}")));
    }
    let hourly: Vec<f64> = x
        .chunks(per_hour)
        .filter(|c| c.len() * 2 >= per_hour)
        .map(|c| stats::mean(&c.iter().copied().filter(|v| v.is_finite()).collect::<Vec<_>>()))
        .collect();
    let whole = hourly.len() / 24 * 24;
    let h = &hourly[..whole];
    let mean = stats::mean(h);
    let by_hour: Vec<f64> = (0..24).map(|k| stats::mean(&h.iter().skip(k).step_by(24).copied().collect::<Vec<_>>())).collect();
    let all: f64 = h.iter().map(|v| (v - mean).powi(2)).sum();
    let n = h.len() as f64;
    let stability = n * by_hour.iter().map(|v| (v - mean).powi(2)).sum::<f64>() / (24.0 * all.max(1e-300));
    let variability = n * h.windows(2).map(|w| (w[1] - w[0]).powi(2)).sum::<f64>() / ((n - 1.0) * all.max(1e-300));
    let per_day = 24 * per_hour;
    let profile: Vec<f64> =
        (0..per_day).map(|k| stats::mean(&x.iter().skip(k).step_by(per_day).copied().filter(|v| v.is_finite()).collect::<Vec<_>>())).collect();
    let window = |hours: usize, lowest: bool| -> (f64, f64) {
        let width = hours * per_hour;
        let mut sum: f64 = profile[..width].iter().sum();
        let mut best = (sum, 0);
        for k in 1..per_day {
            sum += profile[(k + width - 1) % per_day] - profile[k - 1];
            if (sum < best.0) == lowest && sum != best.0 {
                best = (sum, k);
            }
        }
        (best.0 / width as f64, (start_h + best.1 as f64 / per_hour as f64).rem_euclid(24.0))
    };
    let ((l5, l5_h), (m10, m10_h)) = (window(5, true), window(10, false));
    // the average day from midnight to midnight
    let shift = ((24.0 - start_h.rem_euclid(24.0)) * per_hour as f64).round() as usize % per_day;
    let turned: Vec<f64> = (0..per_day).map(|k| profile[(k + shift) % per_day]).collect();
    Ok(Rhythm {
        stability,
        variability,
        l5,
        l5_h,
        m10,
        m10_h,
        relative_amplitude: (m10 - l5) / (m10 + l5).max(1e-300),
        hours: (0..per_day).map(|k| k as f64 / per_hour as f64).collect(),
        profile: turned,
    })
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::Rng;
    use crate::demo::{DemoOptions, recording};

    #[test]
    fn labels_of_many_programs() {
        for (label, stage) in [
            ("Sleep stage W", Stage::Wake),
            ("Sleep stage 4", Stage::N3),
            ("Sleep stage R", Stage::Rem),
            ("N2", Stage::N2),
            ("REM", Stage::Rem),
            ("Sleep stage ?", Stage::Unknown),
            ("wake", Stage::Wake),
            ("SLEEP-S1", Stage::N1),
        ] {
            assert_eq!(Stage::parse(label), Some(stage), "{label}");
        }
        for other in ["Lights off", "apnea", "Movement", "beat"] {
            assert_eq!(Stage::parse(other), None, "{other}");
        }
    }

    /// Ten minutes awake, then 80 of sleep with five awake in the middle, then ten awake.
    #[test]
    fn a_night_on_paper() {
        let mut s = vec![Stage::Wake; 20];
        s.extend(vec![Stage::N1; 10]);
        s.extend(vec![Stage::N2; 60]);
        s.extend(vec![Stage::Wake; 10]);
        s.extend(vec![Stage::N3; 50]);
        s.extend(vec![Stage::Rem; 40]);
        s.extend(vec![Stage::Wake; 20]);
        let m = night(&s, 30.0);
        for (key, truth) in [
            ("time_in_bed_min", 105.0),
            ("total_sleep_min", 80.0),
            ("sleep_latency_min", 10.0),
            ("rem_latency_min", 65.0),
            ("wake_after_onset_min", 15.0),
            ("awakenings", 1.0),
            ("rem_pct", 25.0),
            ("n1_pct", 6.25),
            ("rem_periods", 1.0),
        ] {
            assert!((m[key] - truth).abs() < 1e-9, "{key} {}", m[key]);
        }
        assert!((m["sleep_efficiency_pct"] - 100.0 * 80.0 / 105.0).abs() < 1e-9);
    }

    #[test]
    fn the_night_is_the_scored_part_with_the_most_sleep() {
        let of = |parts: &[(Stage, usize)]| parts.iter().flat_map(|(s, n)| vec![*s; *n]).collect::<Vec<Stage>>();
        use Stage::{N2, Rem, Unknown, Wake};
        // one epoch at the start of the tape, hours without a score, then the night with a short pause
        let all = of(&[(Wake, 1), (Unknown, 300), (Wake, 20), (N2, 100), (Unknown, 30), (Rem, 50), (Wake, 5), (Unknown, 80)]);
        assert_eq!(scored_night(&all, 120), Some((301, 506)));
        assert_eq!(scored_night(&of(&[(Unknown, 9)]), 120), None);
        assert_eq!(scored_night(&of(&[(N2, 9)]), 120), Some((0, 9)));
    }

    #[test]
    fn sleep_of_the_wrist() {
        // by hand: only the present minute counts 1408, so the limit is 100000 / 1408 = 71.02 counts
        let mut c = vec![0.0; 21];
        c[10] = 71.0;
        assert!(cole_kripke(&c)[10]);
        c[10] = 72.0;
        assert!(!cole_kripke(&c)[10] && cole_kripke(&c)[0]);
        assert!(sadeh(&vec![0.0; 30]).iter().all(|s| *s) && sadeh(&vec![200.0; 30]).iter().all(|s| !*s));
        let rec = recording("actigraphy", &DemoOptions::default()).unwrap();
        let ch = &rec.channels[0];
        // seven nights of eight hours
        for asleep in [cole_kripke(&ch.data), sadeh(&ch.data)] {
            let share = asleep.iter().filter(|s| **s).count() as f64 / asleep.len() as f64;
            assert!((share - 1.0 / 3.0).abs() < 0.04, "{share}");
        }
        let (a, b) = main_sleep(&cole_kripke(&ch.data), 30).unwrap();
        assert!(((b - a) as f64 / 60.0 - 8.0).abs() < 1.2, "{} h", (b - a) as f64 / 60.0);
    }

    #[test]
    fn a_cosine_and_noise() {
        let mut rng = Rng::new(8);
        let t: Vec<f64> = (0..288).map(|i| i as f64 / 6.0).collect();
        let y: Vec<f64> = t.iter().map(|t| 36.8 + 0.4 * (2.0 * PI * (t - 17.0) / 24.0).cos() + 0.05 * rng.normal()).collect();
        let c = cosinor(&t, &y, 24.0).unwrap();
        assert!(
            (c.mesor - 36.8).abs() < 0.01 && (c.amplitude - 0.4).abs() < 0.015 && (c.peak_h - 17.0).abs() < 0.2 && c.r_squared > 0.95 && c.p < 1e-6
        );
        let none: Vec<f64> = t.iter().map(|_| rng.normal()).collect();
        assert!(cosinor(&t, &none, 24.0).unwrap().p > 0.01);
        assert!(cosinor(&t[..4], &y[..4], 24.0).is_err());
    }

    #[test]
    fn rest_and_activity_of_a_week() {
        let rec = recording("actigraphy", &DemoOptions::default()).unwrap();
        let ch = &rec.channels[0];
        let r = rhythm(&ch.data, 60.0, 12.0).unwrap();
        // the model sleeps from 23 to 7 o'clock
        assert!(r.stability > 0.6 && r.variability < 1.0 && r.relative_amplitude > 0.8, "{} {} {}", r.stability, r.variability, r.relative_amplitude);
        assert!((23.0..24.0).contains(&r.l5_h) || r.l5_h < 2.5, "{}", r.l5_h);
        assert_eq!(r.profile.len(), 1440);
        // noise without days: the hours are all alike
        let mut rng = Rng::new(1);
        let noise: Vec<f64> = (0..10_080).map(|_| rng.uniform()).collect();
        let n = rhythm(&noise, 60.0, 0.0).unwrap();
        assert!(n.stability < 0.35 && (n.variability - 2.0).abs() < 0.4, "{} {}", n.stability, n.variability);
        assert!(rhythm(&noise[..1500], 60.0, 0.0).is_err());
    }
}
