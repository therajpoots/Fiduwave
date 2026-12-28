//! Slow signals of the metabolism: glucose under the skin over days, and the slow waves of the stomach.

use fiduwave_dsp::fir::Window;
use fiduwave_dsp::iir::{FilterKind, butter, sosfiltfilt};
use fiduwave_dsp::spectral::{Detrend, Scaling, Spectrum, welch};
use fiduwave_dsp::{DspError, DspResult, stats};
use std::collections::BTreeMap;

/// The numbers of continuous glucose monitoring, all from values in mg/dL (consensus of 2019; risk
/// indices: Kovatchev et al. 1997; indicator of the HbA1c: Bergenstal et al. 2018).
pub fn glucose(x: &[f64], interval_min: f64) -> DspResult<BTreeMap<String, f64>> {
    let known: Vec<f64> = x.iter().copied().filter(|v| v.is_finite() && *v > 0.0).collect();
    if known.len() < 24 {
        return Err(DspError::TooShort { needed: 24, got: known.len() });
    }
    let n = known.len() as f64;
    let share = |lo: f64, hi: f64| 100.0 * known.iter().filter(|v| **v >= lo && **v < hi).count() as f64 / n;
    let mean = stats::mean(&known);
    let sd = stats::std(&known, 1);
    let risk = |v: f64| 1.509 * (v.ln().powf(1.084) - 5.381);
    let part = |low: bool| known.iter().map(|v| risk(*v)).filter(|f| (*f < 0.0) == low).map(|f| 22.77 * f * f).sum::<f64>() / n;
    let mut m = BTreeMap::new();
    let mut put = |key: &str, v: f64| {
        m.insert(key.to_string(), v);
    };
    put("mean_glucose", mean);
    put("sd_glucose", sd);
    put("cv_pct", 100.0 * sd / mean);
    put("gmi_pct", 3.31 + 0.02392 * mean);
    put("time_in_range_pct", share(70.0, 180.0 + 1e-9));
    put("time_below_70_pct", share(0.0, 70.0));
    put("time_below_54_pct", share(0.0, 54.0));
    put("time_above_180_pct", share(180.0 + 1e-9, f64::INFINITY));
    put("time_above_250_pct", share(250.0 + 1e-9, f64::INFINITY));
    put("low_risk_index", part(true));
    put("high_risk_index", part(false));
    put("mage", mage(&known, sd));
    put("days", x.len() as f64 * interval_min / 1440.0);
    put("data_available_pct", 100.0 * n / x.len() as f64);
    Ok(m)
}

/// Mean of the glucose swings that are larger than one standard deviation (Service et al. 1970): the
/// turning points of the signal without its smaller movements.
fn mage(x: &[f64], sd: f64) -> f64 {
    let mut swings = Vec::new();
    // the last turning point, the extreme point since then, and the direction
    let (mut turn, mut far) = (x[0], x[0]);
    let mut up: Option<bool> = None;
    for v in x {
        match up {
            None => {
                if (v - turn).abs() > sd {
                    up = Some(*v > turn);
                    far = *v;
                }
            }
            Some(rising) => {
                if (rising && *v > far) || (!rising && *v < far) {
                    far = *v;
                } else if (far - v).abs() > sd {
                    swings.push((far - turn).abs());
                    (turn, far, up) = (far, *v, Some(!rising));
                }
            }
        }
    }
    stats::mean(&swings)
}

/// The average day: for every quarter of an hour the 5th, 25th, 50th, 75th and 95th percentile of all
/// days. `start_h` is the hour of the day of the first value. Returns the hours and the five curves.
pub fn average_day(x: &[f64], interval_min: f64, start_h: f64) -> (Vec<f64>, [Vec<f64>; 5]) {
    const PARTS: usize = 96;
    let mut parts: Vec<Vec<f64>> = vec![Vec::new(); PARTS];
    for (i, v) in x.iter().enumerate().filter(|(_, v)| v.is_finite()) {
        let hour = (start_h + i as f64 * interval_min / 60.0).rem_euclid(24.0);
        parts[((hour * 4.0) as usize).min(PARTS - 1)].push(*v);
    }
    let hours = (0..PARTS).map(|k| (k as f64 + 0.5) / 4.0).collect();
    (hours, [5.0, 25.0, 50.0, 75.0, 95.0].map(|p| parts.iter().map(|v| if v.is_empty() { f64::NAN } else { stats::percentile(v, p) }).collect()))
}

/// The slow waves of the stomach in an electrogastrogram.
#[derive(Debug, Clone, PartialEq, Default)]
pub struct Stomach {
    /// Dominant frequency of the whole recording in cycles a minute.
    pub dominant_cpm: f64,
    /// Share of the windows with a normal (2 to 4), slow and fast rhythm, in percent.
    pub normal_pct: f64,
    pub slow_pct: f64,
    pub fast_pct: f64,
    /// Standard deviation over mean of the dominant frequency of the windows, in percent.
    pub instability_pct: f64,
    pub spectrum: Spectrum,
    pub window_s: Vec<f64>,
    pub window_cpm: Vec<f64>,
}

/// Dominant frequency between 0.5 and 9 cycles a minute, for all of the signal and in windows of
/// `window_min` minutes, each half over the one before.
pub fn stomach(x: &[f64], fs: f64, window_min: f64) -> DspResult<Stomach> {
    let width = (window_min * 60.0 * fs) as usize;
    if x.len() < width.max(16) {
        return Err(DspError::TooShort { needed: width.max(16), got: x.len() });
    }
    // brought down to two samples a second: 9 cycles a minute are 0.15 Hz
    let step = ((fs / 2.0) as usize).max(1);
    let calm = if step > 1 { sosfiltfilt(&butter(3, FilterKind::Lowpass, &[0.4], fs)?, x)? } else { x.to_vec() };
    let y: Vec<f64> = calm.iter().step_by(step).copied().collect();
    let fy = fs / step as f64;
    let width = (window_min * 60.0 * fy) as usize;
    let top = |part: &[f64]| -> DspResult<(f64, Spectrum)> {
        let s = welch(part, fy, Window::Hann, width.min(part.len()), None, Some(8 * width), Detrend::Linear, Scaling::Density)?;
        Ok((60.0 * s.peak_frequency(0.5 / 60.0, 9.0 / 60.0).unwrap_or(f64::NAN), s))
    };
    let (dominant_cpm, spectrum) = top(&y)?;
    let (mut window_s, mut window_cpm) = (Vec::new(), Vec::new());
    let mut a = 0;
    while a + width <= y.len() {
        window_cpm.push(top(&y[a..a + width])?.0);
        window_s.push((a as f64 + 0.5 * width as f64) / fy);
        a += (width / 2).max(1);
    }
    let share = |lo: f64, hi: f64| 100.0 * window_cpm.iter().filter(|c| **c >= lo && **c < hi).count() as f64 / window_cpm.len() as f64;
    let spread = if window_cpm.len() > 1 { stats::std(&window_cpm, 1) } else { 0.0 };
    Ok(Stomach {
        dominant_cpm,
        normal_pct: share(2.0, 4.0),
        slow_pct: share(0.0, 2.0),
        fast_pct: share(4.0, 100.0),
        instability_pct: 100.0 * spread / stats::mean(&window_cpm),
        spectrum,
        window_s,
        window_cpm,
    })
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::demo::{DemoOptions, recording};

    #[test]
    fn glucose_numbers_by_hand() {
        // a quarter each at 60, 100, 200 and 300 mg/dL
        let x: Vec<f64> = (0..400).map(|i| [60.0, 100.0, 200.0, 300.0][i / 100]).collect();
        let m = glucose(&x, 5.0).unwrap();
        for (key, truth) in [
            ("mean_glucose", 165.0),
            ("time_in_range_pct", 25.0),
            ("time_below_70_pct", 25.0),
            ("time_below_54_pct", 0.0),
            ("time_above_180_pct", 50.0),
            ("time_above_250_pct", 25.0),
            ("data_available_pct", 100.0),
        ] {
            assert!((m[key] - truth).abs() < 1e-9, "{key} {}", m[key]);
        }
        // an A1C of about 7 belongs to a mean of 154 mg/dL
        assert!((m["gmi_pct"] - 7.2568).abs() < 1e-4);
        // the risk is zero at 112.5 mg/dL
        let level = glucose(&vec![112.517; 100], 5.0).unwrap();
        assert!(level["low_risk_index"] < 1e-4 && level["high_risk_index"] < 1e-4);
    }

    #[test]
    fn swings_and_the_average_day() {
        // swings of 100 mg/dL every six hours with small steps on them
        let x: Vec<f64> =
            (0..2016).map(|i| 140.0 + 50.0 * (2.0 * std::f64::consts::PI * i as f64 / 72.0).sin() + f64::from(u8::from(i % 2 == 0))).collect();
        let m = glucose(&x, 5.0).unwrap();
        assert!((m["mage"] - 100.0).abs() < 2.5, "{}", m["mage"]);
        let (hours, bands) = average_day(&x, 5.0, 6.0);
        assert_eq!((hours.len(), bands[2].len()), (96, 96));
        assert!((0..96).all(|k| bands[0][k] <= bands[2][k] && bands[2][k] <= bands[4][k]));
        let rec = recording("glucose", &DemoOptions::default()).unwrap();
        let m = glucose(&rec.channels[0].data, 5.0).unwrap();
        assert!(
            (m["days"] - 14.0).abs() < 0.1 && m["time_in_range_pct"] > 55.0 && m["time_below_70_pct"] > 0.5 && m["data_available_pct"] > 90.0,
            "{m:?}"
        );
    }

    #[test]
    fn three_waves_a_minute() {
        let rec = recording("stomach", &DemoOptions::default()).unwrap();
        let ch = &rec.channels[0];
        let s = stomach(&ch.data, ch.fs, 4.0).unwrap();
        assert!((s.dominant_cpm - 3.0).abs() < 0.12, "{}", s.dominant_cpm);
        assert!(s.normal_pct > 70.0 && s.fast_pct > 0.0, "{} {}", s.normal_pct, s.fast_pct);
    }
}
