//! Synchronisation of independently clocked devices.
//!
//! All methods estimate a clock model `t_b = offset + (1 + skew) · t_a` between device A and
//! device B, and report the residual timing error as the sync uncertainty (D6). Each stream keeps
//! its native sampling rate; the model is applied only when a common grid is needed (D5).

use fiduwave_dsp::interp::{Interpolation, interpolate};
use fiduwave_signal_model::{Channel, mean, std_sample};
use serde::{Deserialize, Serialize};

#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct ClockModel {
    /// Seconds to add to device-A time to get device-B time at t_a = 0.
    pub offset_s: f64,
    /// Relative rate error of clock A versus clock B (dimensionless); skew_ppm = 1e6 × skew.
    pub skew: f64,
    /// RMS of the residuals after the fit, in seconds (the sync uncertainty, D6).
    pub residual_rms_s: f64,
    /// Largest absolute residual, in seconds.
    pub residual_max_s: f64,
    pub n_pairs: usize,
    pub method: String,
    /// Paired times (device A, device B) behind the fit, for plots; not part of a record.
    #[serde(skip)]
    pub pairs: Vec<(f64, f64)>,
}

impl ClockModel {
    /// What is left of every pair after the fit: (device-A time, error in seconds).
    pub fn residuals(&self) -> Vec<(f64, f64)> {
        self.pairs.iter().map(|(a, b)| (*a, b - self.a_to_b(*a))).collect()
    }

    /// The time from one paired beat to the next on each device, both on the clock of device A:
    /// (time, interval of A, interval of B) in seconds. Pairs with a lost beat between them are left out.
    pub fn intervals(&self) -> Vec<(f64, f64, f64)> {
        let mut gaps: Vec<f64> = self.pairs.windows(2).map(|w| w[1].0 - w[0].0).collect();
        if gaps.is_empty() {
            return Vec::new();
        }
        gaps.sort_by(f64::total_cmp);
        let usual = gaps[gaps.len() / 2];
        self.pairs
            .windows(2)
            .filter(|w| w[1].0 - w[0].0 < 1.6 * usual)
            .map(|w| (w[1].0, w[1].0 - w[0].0, self.b_to_a(w[1].1) - self.b_to_a(w[0].1)))
            .collect()
    }

    pub fn skew_ppm(&self) -> f64 {
        1e6 * self.skew
    }

    /// Map a device-A time to device-B time.
    pub fn a_to_b(&self, t_a: f64) -> f64 {
        self.offset_s + (1.0 + self.skew) * t_a
    }

    pub fn b_to_a(&self, t_b: f64) -> f64 {
        (t_b - self.offset_s) / (1.0 + self.skew)
    }

    /// Drift accumulated over a recording of this length, in seconds.
    pub fn drift_over(&self, duration_s: f64) -> f64 {
        self.skew * duration_s
    }
}

/// D1: shared clock. Both devices carry absolute timestamps; the model is the offset between
/// their first samples (no skew can be estimated from one pair).
pub fn shared_clock(start_a_s: f64, start_b_s: f64) -> ClockModel {
    ClockModel {
        offset_s: start_b_s - start_a_s,
        skew: 0.0,
        residual_rms_s: 0.0,
        residual_max_s: 0.0,
        n_pairs: 1,
        method: "shared_clock".into(),
        pairs: Vec::new(),
    }
}

/// D2 / D4: least-squares fit of `t_b = a + b · t_a` through paired event times.
pub fn fit_pairs(t_a: &[f64], t_b: &[f64], method: &str) -> Result<ClockModel, String> {
    if t_a.len() != t_b.len() {
        return Err("event lists must have the same length".into());
    }
    let n = t_a.len();
    if n == 0 {
        return Err("no event pairs".into());
    }
    if n == 1 {
        return Ok(ClockModel {
            offset_s: t_b[0] - t_a[0],
            skew: 0.0,
            residual_rms_s: 0.0,
            residual_max_s: 0.0,
            n_pairs: 1,
            method: method.into(),
            pairs: vec![(t_a[0], t_b[0])],
        });
    }
    let ma = mean(t_a);
    let mb = mean(t_b);
    let mut sxy = 0.0;
    let mut sxx = 0.0;
    for (a, b) in t_a.iter().zip(t_b) {
        sxy += (a - ma) * (b - mb);
        sxx += (a - ma) * (a - ma);
    }
    let slope = if sxx > 0.0 { sxy / sxx } else { 1.0 };
    let offset = mb - slope * ma;
    let residuals: Vec<f64> = t_a.iter().zip(t_b).map(|(a, b)| b - (offset + slope * a)).collect();
    let rms = (residuals.iter().map(|r| r * r).sum::<f64>() / n as f64).sqrt();
    let max = residuals.iter().map(|r| r.abs()).fold(0.0, f64::max);
    Ok(ClockModel {
        offset_s: offset,
        skew: slope - 1.0,
        residual_rms_s: rms,
        residual_max_s: max,
        n_pairs: n,
        method: method.into(),
        pairs: t_a.iter().copied().zip(t_b.iter().copied()).collect(),
    })
}

/// D2: event alignment when both devices logged the same triggers in order.
pub fn align_events(t_a: &[f64], t_b: &[f64]) -> Result<ClockModel, String> {
    fit_pairs(t_a, t_b, "events")
}

/// Cross-correlation of two series on a common grid; returns the lag (in samples of the grid)
/// of the maximum normalised correlation, searching ±`max_lag`.
fn best_lag(x: &[f64], y: &[f64], max_lag: usize) -> (i64, f64) {
    let n = x.len().min(y.len());
    let mx = mean(&x[..n]);
    let my = mean(&y[..n]);
    let mut best = (0i64, f64::NEG_INFINITY);
    for lag in -(max_lag as i64)..=(max_lag as i64) {
        let mut num = 0.0;
        let mut dx = 0.0;
        let mut dy = 0.0;
        let mut count = 0;
        for i in 0..n {
            let j = i as i64 + lag;
            if j < 0 || j >= n as i64 {
                continue;
            }
            let a = x[i] - mx;
            let b = y[j as usize] - my;
            num += a * b;
            dx += a * a;
            dy += b * b;
            count += 1;
        }
        if count < 8 {
            continue;
        }
        let r = num / (dx * dy).sqrt().max(1e-300);
        if r > best.1 {
            best = (lag, r);
        }
    }
    best
}

/// D3: align two cardiac devices through their beat/pulse times (R19-style).
///
/// 1. Interpolate both interval tachograms on a 4 Hz grid and cross-correlate to find the coarse offset.
/// 2. Pair each beat of A with the nearest beat of B after shifting, within `pair_window_s`.
/// 3. Fit offset and skew by least squares over the pairs (drift over the whole recording, D4).
pub fn align_heartbeats(beats_a_s: &[f64], beats_b_s: &[f64], max_offset_s: f64, pair_window_s: f64) -> Result<ClockModel, String> {
    if beats_a_s.len() < 10 || beats_b_s.len() < 10 {
        return Err("need at least 10 beats on each device".into());
    }
    let fi = 4.0;
    let tach = |b: &[f64]| -> (Vec<f64>, Vec<f64>) {
        let t: Vec<f64> = b[1..].to_vec();
        let rr: Vec<f64> = b.windows(2).map(|w| w[1] - w[0]).collect();
        (t, rr)
    };
    let (ta, ra) = tach(beats_a_s);
    let (tb, rb) = tach(beats_b_s);
    let t0 = ta[0].min(tb[0]);
    let t1 = ta[ta.len() - 1].max(tb[tb.len() - 1]);
    let n = ((t1 - t0) * fi) as usize + 1;
    let grid: Vec<f64> = (0..n).map(|i| t0 + i as f64 / fi).collect();
    let clamp_grid = |t: &[f64], grid: &[f64]| -> Vec<f64> { grid.iter().map(|g| g.clamp(t[0], t[t.len() - 1])).collect() };
    let ga = interpolate(&ta, &ra, &clamp_grid(&ta, &grid), Interpolation::Linear).map_err(|e| e.to_string())?;
    let gb = interpolate(&tb, &rb, &clamp_grid(&tb, &grid), Interpolation::Linear).map_err(|e| e.to_string())?;
    let max_lag = (max_offset_s * fi) as usize;
    let (lag, corr) = best_lag(&ga, &gb, max_lag);
    if corr < 0.3 {
        return Err(format!("the beat-interval patterns do not match (correlation {corr:.2}); are these the same heart?"));
    }
    // positive lag means B's pattern occurs later: t_b ≈ t_a + lag/fi
    let coarse = lag as f64 / fi;
    let mut pa = Vec::new();
    let mut pb = Vec::new();
    for &a in beats_a_s {
        let target = a + coarse;
        let idx = beats_b_s.partition_point(|&b| b < target);
        let cands = [idx.checked_sub(1), Some(idx)];
        let mut best: Option<f64> = None;
        for c in cands.into_iter().flatten() {
            if let Some(&b) = beats_b_s.get(c) {
                if (b - target).abs() <= pair_window_s && best.map(|bb: f64| (b - target).abs() < (bb - target).abs()).unwrap_or(true) {
                    best = Some(b);
                }
            }
        }
        if let Some(b) = best {
            pa.push(a);
            pb.push(b);
        }
    }
    if pa.len() < 10 {
        return Err("too few beat pairs after the coarse alignment".into());
    }
    let mut model = fit_pairs(&pa, &pb, "heartbeats")?;
    // robust refinement: drop pairs beyond 3 × RMS and refit
    let rms = model.residual_rms_s.max(1e-6);
    let keep: Vec<(f64, f64)> = pa.iter().zip(&pb).filter(|(a, b)| (**b - model.a_to_b(**a)).abs() <= 3.0 * rms).map(|(a, b)| (*a, *b)).collect();
    if keep.len() >= 10 {
        let (ka, kb): (Vec<f64>, Vec<f64>) = keep.into_iter().unzip();
        model = fit_pairs(&ka, &kb, "heartbeats")?;
    }
    Ok(model)
}

/// D4: piecewise drift check: fit the model in windows and report how much the offset changes.
pub fn drift_profile(t_a: &[f64], t_b: &[f64], window_s: f64) -> Vec<(f64, f64)> {
    let mut out = Vec::new();
    if t_a.is_empty() {
        return out;
    }
    let start = t_a[0];
    let end = t_a[t_a.len() - 1];
    let mut w0 = start;
    while w0 < end {
        let idx: Vec<usize> = (0..t_a.len()).filter(|&i| t_a[i] >= w0 && t_a[i] < w0 + window_s).collect();
        if idx.len() >= 3 {
            let offs: Vec<f64> = idx.iter().map(|&i| t_b[i] - t_a[i]).collect();
            out.push((w0 + window_s / 2.0, mean(&offs)));
        }
        w0 += window_s;
    }
    out
}

/// D5: resample channel B onto channel A's time base using the clock model. Where device B did
/// not record, the samples are missing (NaN): nothing is invented at the ends.
pub fn resample_onto(a: &Channel, b: &Channel, model: &ClockModel) -> Result<Channel, String> {
    if b.len() < 2 {
        return Err("the second signal is too short".into());
    }
    // a faster device B is low-passed first, so that nothing folds back
    let smooth;
    let samples: &[f64] = if b.fs > 1.05 * a.fs {
        let sos = fiduwave_dsp::iir::butter(6, fiduwave_dsp::iir::FilterKind::Lowpass, &[0.45 * a.fs], b.fs).map_err(|e| e.to_string())?;
        smooth = fiduwave_dsp::iir::sosfiltfilt(&sos, &b.data).map_err(|e| e.to_string())?;
        &smooth
    } else {
        &b.data
    };
    let tb: Vec<f64> = (0..b.len()).map(|i| b.time_of(i)).collect();
    let (first, last) = (tb[0], tb[tb.len() - 1]);
    let wanted: Vec<f64> = (0..a.len()).map(|i| model.a_to_b(a.time_of(i))).collect();
    let inside: Vec<f64> = wanted.iter().map(|t| t.clamp(first, last)).collect();
    let mut data = interpolate(&tb, samples, &inside, Interpolation::Linear).map_err(|e| e.to_string())?;
    for (v, t) in data.iter_mut().zip(&wanted) {
        if *t < first || *t > last {
            *v = f64::NAN;
        }
    }
    Ok(Channel { name: format!("{} (aligned)", b.name), signal_type: b.signal_type, unit: b.unit, fs: a.fs, start_s: a.start_s, data })
}

/// Required timing precision by analysis class (D7).
#[derive(Debug, Clone, Copy, PartialEq, Eq, Serialize, Deserialize)]
#[serde(rename_all = "snake_case")]
pub enum AnalysisClass {
    PulseTransitTime,
    EventRelatedAverage,
    BeatToBeatComparison,
    HrvWindow,
    MinuteAverages,
    HourlyAverages,
}

impl AnalysisClass {
    pub fn required_precision_s(&self) -> f64 {
        match self {
            AnalysisClass::PulseTransitTime => 0.002,
            AnalysisClass::EventRelatedAverage => 0.010,
            AnalysisClass::BeatToBeatComparison => 0.050,
            AnalysisClass::HrvWindow => 1.0,
            AnalysisClass::MinuteAverages => 10.0,
            AnalysisClass::HourlyAverages => 60.0,
        }
    }

    pub fn label(&self) -> &'static str {
        match self {
            AnalysisClass::PulseTransitTime => "pulse transit time",
            AnalysisClass::EventRelatedAverage => "event-related averages",
            AnalysisClass::BeatToBeatComparison => "beat-to-beat comparison",
            AnalysisClass::HrvWindow => "HRV windows",
            AnalysisClass::MinuteAverages => "minute averages",
            AnalysisClass::HourlyAverages => "hourly averages",
        }
    }
}

#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct Sufficiency {
    pub analysis: AnalysisClass,
    pub required_s: f64,
    pub achieved_s: f64,
    pub sufficient: bool,
    pub message: String,
}

/// D7: is the achieved timing error small enough for the chosen analysis?
pub fn sufficiency(model: &ClockModel, duration_s: f64, analysis: AnalysisClass) -> Sufficiency {
    let required = analysis.required_precision_s();
    // uncertainty = residual plus any uncorrected drift over the recording when skew was not estimable
    let achieved = if model.n_pairs <= 1 { model.residual_rms_s.max(1e-4 * duration_s) } else { model.residual_rms_s };
    let sufficient = achieved <= required;
    let message = if sufficient {
        format!("Timing error ±{} ms is within the {} ms needed for {}.", fmt_ms(achieved), fmt_ms(required), analysis.label())
    } else {
        format!("Timing error ±{} ms is too large for {} (needs {} ms).", fmt_ms(achieved), analysis.label(), fmt_ms(required))
    };
    Sufficiency { analysis, required_s: required, achieved_s: achieved, sufficient, message }
}

fn fmt_ms(s: f64) -> String {
    fiduwave_signal_model_fmt(s * 1000.0)
}

fn fiduwave_signal_model_fmt(v: f64) -> String {
    if (v - v.round()).abs() < 1e-9 { format!("{}", v.round() as i64) } else { format!("{v:.2}") }
}

/// Sync-related timing jitter statistics of a stream's own timestamps (for the report).
pub fn timestamp_jitter(t_s: &[f64]) -> Option<f64> {
    if t_s.len() < 3 {
        return None;
    }
    let d: Vec<f64> = t_s.windows(2).map(|w| w[1] - w[0]).collect();
    Some(std_sample(&d))
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn event_fit_recovers_offset_and_skew() {
        let ta: Vec<f64> = (0..50).map(|i| i as f64 * 7.3).collect();
        let tb: Vec<f64> = ta.iter().map(|t| 12.5 + 1.00002 * t).collect();
        let m = align_events(&ta, &tb).unwrap();
        assert!((m.offset_s - 12.5).abs() < 1e-9);
        assert!((m.skew_ppm() - 20.0).abs() < 1e-6);
        assert!(m.residual_rms_s < 1e-12);
    }

    #[test]
    fn heartbeat_alignment_finds_offset_and_drift() {
        let mut rng = fiduwave_biosignal_rng(3);
        let mut beats_a = Vec::new();
        let mut t = 0.0;
        while t < 600.0 {
            t += 0.8 + 0.06 * (2.0 * std::f64::consts::PI * 0.1 * t).sin() + 0.02 * rng.normal();
            beats_a.push(t);
        }
        let offset = 37.3;
        let skew = 50e-6;
        let beats_b: Vec<f64> = beats_a.iter().map(|b| offset + (1.0 + skew) * b + 0.001 * rng.normal()).collect();
        let m = align_heartbeats(&beats_a, &beats_b, 60.0, 0.3).unwrap();
        assert!((m.offset_s - offset).abs() < 0.01, "offset {}", m.offset_s);
        assert!((m.skew_ppm() - 50.0).abs() < 5.0, "skew {}", m.skew_ppm());
        assert!(m.residual_rms_s < 0.005, "rms {}", m.residual_rms_s);
        // the pattern of long and short beats is the same on both devices
        let pattern = m.intervals();
        assert!(pattern.len() > 700 && pattern.iter().all(|(_, a, b)| (a - b).abs() < 0.008), "{}", pattern.len());
        let s = sufficiency(&m, 600.0, AnalysisClass::EventRelatedAverage);
        assert!(s.sufficient, "{}", s.message);
        let s = sufficiency(&m, 600.0, AnalysisClass::PulseTransitTime);
        assert!(!s.sufficient || m.residual_rms_s <= 0.002);
    }

    #[test]
    fn the_aligned_channel_lies_on_the_first_clock() {
        use fiduwave_signal_model::{SignalType, Unit};
        let wave = |t: f64| (2.0 * std::f64::consts::PI * 0.5 * t).sin();
        let a = Channel::new("a", SignalType::Ecg, Unit::Au, 100.0, (0..2000).map(|i| wave(i as f64 / 100.0)).collect());
        // device B starts 3 s later and has its own time axis
        let b = Channel::new("b", SignalType::Ppg, Unit::Au, 250.0, (0..4000).map(|i| wave(3.0 + i as f64 / 250.0)).collect());
        let model = fit_pairs(&[3.0, 10.0, 18.0], &[0.0, 7.0, 15.0], "events").unwrap();
        assert_eq!(model.residuals().len(), 3);
        let y = resample_onto(&a, &b, &model).unwrap();
        assert_eq!(y.len(), a.len());
        assert!(y.data[..299].iter().all(|v| v.is_nan()) && y.data[1901..].iter().all(|v| v.is_nan()));
        assert!((310..1890).all(|i| (y.data[i] - a.data[i]).abs() < 0.01));
    }

    /// tiny deterministic generator for the test (no dependency on the biosignal crate)
    struct Lcg(u64);
    impl Lcg {
        fn normal(&mut self) -> f64 {
            let mut s = 0.0;
            for _ in 0..12 {
                self.0 = self.0.wrapping_mul(6364136223846793005).wrapping_add(1442695040888963407);
                s += (self.0 >> 11) as f64 / (1u64 << 53) as f64;
            }
            s - 6.0
        }
    }
    fn fiduwave_biosignal_rng(seed: u64) -> Lcg {
        Lcg(seed)
    }
}
