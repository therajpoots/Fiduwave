//! Breath in numbers with units: volumes from a flow meter, the forced breath of a lung function test,
//! the carbon dioxide of every breath, and falls of the oxygen saturation.

use fiduwave_dsp::{DspError, DspResult, stats};

#[derive(Debug, Clone, Copy, PartialEq, Default)]
pub struct Breath {
    pub start_s: f64,
    /// Seconds of breathing in and out.
    pub ti_s: f64,
    pub te_s: f64,
    /// Litres in and out.
    pub inhaled_l: f64,
    pub exhaled_l: f64,
    /// Largest flow in and out in litres a second.
    pub peak_in: f64,
    pub peak_out: f64,
}

/// Add up a flow to a volume (trapezoidal rule).
pub fn volume(flow: &[f64], fs: f64) -> Vec<f64> {
    let mut sum = 0.0;
    (0..flow.len())
        .map(|i| {
            if i > 0 {
                sum += 0.5 * (flow[i - 1] + flow[i]) / fs;
            }
            sum
        })
        .collect()
}

/// Breaths in a flow in litres a second, positive while breathing in. A breath starts where the flow
/// rises above `level` of its usual peak and ends before the next one; halts and shivers around zero
/// are not breaths.
pub fn breaths(flow: &[f64], fs: f64, level: f64) -> DspResult<Vec<Breath>> {
    if flow.len() < (5.0 * fs) as usize {
        return Err(DspError::TooShort { needed: (5.0 * fs) as usize, got: flow.len() });
    }
    let (up, down) = (level * stats::percentile(flow, 97.0).max(0.0), level * stats::percentile(flow, 3.0).min(0.0));
    if up <= 0.0 || down >= 0.0 {
        return Err(DspError::InvalidArgument("the flow never changes its direction; is this a volume?".into()));
    }
    // the last zero before a phase belongs to its start
    let mut turns: Vec<(usize, bool)> = Vec::new();
    let mut inside: Option<bool> = None;
    let mut zero = 0;
    for i in 1..flow.len() {
        if (flow[i - 1] > 0.0) != (flow[i] > 0.0) {
            zero = i;
        }
        let now = if flow[i] > up {
            Some(true)
        } else if flow[i] < down {
            Some(false)
        } else {
            None
        };
        if now.is_some() && now != inside {
            if inside.is_some() {
                turns.push((zero, now == Some(true)));
            }
            inside = now;
        }
    }
    let sum = |a: usize, b: usize| flow[a..b].iter().sum::<f64>() / fs;
    let first = turns.iter().position(|t| t.1).unwrap_or(turns.len());
    Ok(turns[first..]
        .windows(3)
        .step_by(2)
        .map(|w| {
            let (a, b, c) = (w[0].0, w[1].0, w[2].0);
            Breath {
                start_s: a as f64 / fs,
                ti_s: (b - a) as f64 / fs,
                te_s: (c - b) as f64 / fs,
                inhaled_l: sum(a, b),
                exhaled_l: -sum(b, c),
                peak_in: stats::max(&flow[a..b]),
                peak_out: -stats::min(&flow[b..c]),
            }
        })
        .collect())
}

/// A forced breath out after a full breath in.
#[derive(Debug, Clone, PartialEq, Default)]
pub struct Spirometry {
    /// Everything that comes out, and what comes out in the first second.
    pub fvc_l: f64,
    pub fev1_l: f64,
    pub peak_flow: f64,
    /// Mean flow over the middle half of the volume.
    pub fef25_75: f64,
    pub forced_time_s: f64,
    /// Volume that was out before the start of the time count.
    pub back_extrapolated_l: f64,
    /// Volume in the last second.
    pub last_second_l: f64,
    pub start_ok: bool,
    pub end_ok: bool,
    /// From the start of the time count: seconds, litres out, flow out.
    pub t_s: Vec<f64>,
    pub volume: Vec<f64>,
    pub flow: Vec<f64>,
}

/// Lung function from the flow of a forced breath, positive while breathing out. The start of the time
/// is found by back-extrapolation, and the two acceptability limits are those of the ATS and ERS
/// statement of 2019: at most 5% of the FVC or 0.1 L before the start, and less than 25 mL in the last
/// second or 15 s of breathing out.
pub fn spirometry(flow: &[f64], fs: f64) -> DspResult<Spirometry> {
    if flow.len() < fs as usize {
        return Err(DspError::TooShort { needed: fs as usize, got: flow.len() });
    }
    let top = (0..flow.len()).fold(0, |best, i| if flow[i] > flow[best] { i } else { best });
    let peak = flow[top];
    if peak < 0.2 {
        return Err(DspError::InvalidArgument(
            "there is no forced breath out; the flow must be positive while breathing out and in litres a second".into(),
        ));
    }
    let start = (0..top).rev().find(|i| flow[*i] <= 0.0).map_or(0, |i| i + 1);
    // the breath out ends where the person breathes in again; a flow of nearly zero is its plateau
    let inwards = -(0.01 * peak).max(0.05);
    let end = (top..flow.len()).find(|i| flow[*i] < inwards).unwrap_or(flow.len());
    let out = volume(&flow[start..end], fs);
    let fvc = stats::max(&out);
    // the steepest part of the volume, extended back to zero volume, gives the start of the time
    let zero = (top - start) as f64 / fs - out[top - start] / peak;
    let at = |t: f64| -> f64 {
        let p = ((t * fs).max(0.0)).min((out.len() - 1) as f64);
        let k = (p as usize).min(out.len().saturating_sub(2));
        out[k] + (p - k as f64) * (out[k + 1] - out[k])
    };
    let reach = |v: f64| -> f64 {
        let k = out.partition_point(|o| *o < v).clamp(1, out.len() - 1);
        (k as f64 - (out[k] - v) / (out[k] - out[k - 1]).max(1e-12)) / fs
    };
    let forced = out.len() as f64 / fs - zero;
    let before = at(zero);
    let last_second = fvc - at(out.len() as f64 / fs - 1.0);
    Ok(Spirometry {
        fvc_l: fvc,
        fev1_l: at(zero + 1.0),
        peak_flow: peak,
        fef25_75: 0.5 * fvc / (reach(0.75 * fvc) - reach(0.25 * fvc)).max(1e-9),
        forced_time_s: forced,
        back_extrapolated_l: before,
        last_second_l: last_second,
        start_ok: before < (0.05 * fvc).max(0.1),
        end_ok: last_second < 0.025 || forced >= 15.0,
        t_s: (0..out.len()).map(|i| i as f64 / fs - zero).collect(),
        volume: out,
        flow: flow[start..end].to_vec(),
    })
}

/// The carbon dioxide of one breath out.
#[derive(Debug, Clone, Copy, PartialEq, Default)]
pub struct Exhaled {
    pub start: usize,
    pub end: usize,
    /// Largest value at the end of the breath out, and the lowest of the breath in before it.
    pub end_tidal: f64,
    pub inspired: f64,
    /// Slope of the plateau per second: steep when the airways are narrow.
    pub plateau_slope: f64,
}

/// Breaths in a capnogram: between two breaths in, the CO2 rises to a plateau.
pub fn capnogram(co2: &[f64], fs: f64, min_breath_s: f64) -> DspResult<Vec<Exhaled>> {
    if co2.len() < (5.0 * fs) as usize {
        return Err(DspError::TooShort { needed: (5.0 * fs) as usize, got: co2.len() });
    }
    let (low, high) = (stats::percentile(co2, 2.0), stats::percentile(co2, 95.0));
    let size = high - low;
    if size <= 0.0 {
        return Err(DspError::InvalidArgument("the CO2 does not change".into()));
    }
    // two levels, so that noise at one of them makes no breaths
    let (rise, fall) = (low + 0.5 * size, low + 0.35 * size);
    let mut runs: Vec<(usize, usize)> = Vec::new();
    let mut start: Option<usize> = (co2[0] > rise).then_some(usize::MAX);
    for (i, v) in co2.iter().enumerate() {
        match start {
            None if *v > rise => start = Some(i),
            Some(s) if *v < fall => {
                // a breath that began before the recording is not whole
                if s != usize::MAX && (i - s) as f64 / fs > 0.3 * min_breath_s {
                    runs.push((s, i));
                }
                start = None;
            }
            _ => {}
        }
    }
    Ok(runs
        .iter()
        .enumerate()
        .map(|(k, &(a, b))| {
            let before = if k == 0 { 0 } else { runs[k - 1].1 };
            let width = b - a;
            let (from, to) = (a + (0.4 * width as f64) as usize, a + (0.85 * width as f64) as usize);
            let t: Vec<f64> = (from..to).map(|i| i as f64 / fs).collect();
            let plateau_slope = if t.len() > 3 { stats::linregress(&t, &co2[from..to]).slope } else { f64::NAN };
            Exhaled {
                start: a,
                end: b,
                end_tidal: stats::max(&co2[a + width / 2..b]),
                inspired: stats::min(&co2[before..a.max(before + 1)]),
                plateau_slope,
            }
        })
        .collect())
}

/// A fall of the oxygen saturation.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Fall {
    pub start_s: f64,
    pub lowest_s: f64,
    pub end_s: f64,
    pub from: f64,
    pub to: f64,
}

/// Falls by at least `drop` percent points that need between 10 s and `longest_s` and recover by at
/// least two thirds of the drop: the turning points of the signal, without its small steps.
pub fn desaturations(spo2: &[f64], fs: f64, drop: f64, longest_s: f64) -> Vec<Fall> {
    let mut falls = Vec::new();
    let valid = |v: f64| v.is_finite() && (50.0..=100.0).contains(&v);
    let mut top: Option<(usize, f64)> = None;
    let mut low: Option<(usize, f64)> = None;
    for (i, v) in spo2.iter().copied().enumerate() {
        if !valid(v) {
            continue;
        }
        let Some((_, high)) = top else {
            top = Some((i, v));
            continue;
        };
        match low {
            None if v >= high => top = Some((i, v)),
            None if high - v >= drop => low = Some((i, v)),
            None => {}
            Some((_, deep)) if v < deep => low = Some((i, v)),
            Some((at, deep)) if v - deep >= (2.0 / 3.0 * drop).max(1.0) => {
                let (from, high) = top.unwrap();
                let long = (at - from) as f64 / fs;
                // a slow drift over many minutes is no event
                if (10.0..=longest_s).contains(&long) {
                    falls.push(Fall { start_s: from as f64 / fs, lowest_s: at as f64 / fs, end_s: i as f64 / fs, from: high, to: deep });
                }
                (top, low) = (Some((i, v)), None);
            }
            Some(_) => {}
        }
        // an old high value is no longer the level from which the saturation falls
        if low.is_none() && top.is_some_and(|(at, _)| (i - at) as f64 / fs > longest_s) {
            top = Some((i, v));
        }
    }
    falls
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::demo::{DemoOptions, recording};
    use std::f64::consts::PI;

    #[test]
    fn a_sine_breath_has_a_known_volume() {
        let fs = 100.0;
        // half a litre in two seconds: the mean of half a sine is 2 / pi of its top
        let top = 0.5 / 2.0 * PI / 2.0;
        let flow: Vec<f64> = (0..6000).map(|i| top * (2.0 * PI * 0.25 * i as f64 / fs - 0.5).sin()).collect();
        let b = breaths(&flow, fs, 0.1).unwrap();
        assert_eq!(b.len(), 14);
        for b in &b {
            assert!(
                (b.inhaled_l - 0.5).abs() < 0.01 && (b.exhaled_l - 0.5).abs() < 0.01 && (b.ti_s - 2.0).abs() < 0.03 && (b.peak_in - top).abs() < 0.01,
                "{b:?}"
            );
        }
        assert!((volume(&vec![1.0; 101], 100.0)[100] - 1.0).abs() < 1e-9);
    }

    /// An exponential breath out has closed formulas for everything.
    #[test]
    fn a_forced_breath_of_an_ideal_lung() {
        let rec = recording("spirometry", &DemoOptions::default()).unwrap();
        let flow = rec.channel("Flow").unwrap();
        let s = spirometry(&flow.data, flow.fs).unwrap();
        // the model: 4.8 L with a time constant of 0.55 s
        assert!((s.fvc_l - 4.8).abs() < 0.08, "FVC {}", s.fvc_l);
        let truth = 4.8 * (1.0 - (-1.0f64 / 0.55).exp());
        assert!((s.fev1_l - truth).abs() < 0.12, "FEV1 {} {truth}", s.fev1_l);
        assert!((s.fef25_75 - 2.4 / (0.55 * 3f64.ln())).abs() < 0.3, "{}", s.fef25_75);
        assert!(s.start_ok && s.end_ok && s.back_extrapolated_l > 0.0, "{} {}", s.back_extrapolated_l, s.last_second_l);
        // a person who stops after a second has not emptied the lungs
        let peak = (0..flow.data.len()).max_by(|a, b| flow.data[*a].total_cmp(&flow.data[*b])).unwrap();
        let mut early = flow.data.clone();
        early[peak + flow.fs as usize..].fill(-1.0);
        let cut = spirometry(&early, flow.fs).unwrap();
        assert!(!cut.end_ok && cut.fvc_l < 4.4);
    }

    #[test]
    fn end_tidal_co2_of_a_known_model() {
        let rec = recording("capnogram", &DemoOptions::default()).unwrap();
        let ch = rec.channel("CO2").unwrap();
        let b = capnogram(&ch.data, ch.fs, 1.0).unwrap();
        let minutes = ch.duration_s() / 60.0;
        assert!((b.len() as f64 / minutes - 14.0).abs() < 0.8, "{}", b.len() as f64 / minutes);
        let mean = stats::mean(&b.iter().map(|b| b.end_tidal).collect::<Vec<_>>());
        assert!((mean - 38.0).abs() < 0.6, "{mean}");
        assert!(b.iter().all(|b| b.inspired < 1.5 && b.plateau_slope > 0.0 && b.plateau_slope < 4.0));
    }

    #[test]
    fn falls_of_the_saturation() {
        let rec = recording("night_oxygen", &DemoOptions::default()).unwrap();
        let ch = rec.channel("SpO2").unwrap();
        let truth = rec.events.iter().filter(|e| e.label == "desaturation").count();
        let found = desaturations(&ch.data, ch.fs, 3.0, 120.0);
        assert!((found.len() as i64 - truth as i64).abs() <= 1, "{} of {truth}", found.len());
        assert!(found.iter().all(|f| f.from - f.to >= 3.0 && f.lowest_s > f.start_s && f.end_s > f.lowest_s));
        // a steady signal with steps of one percent has none
        let calm: Vec<f64> = (0..3600).map(|i| 96.0 + f64::from(u8::from((i / 40) % 2 == 0))).collect();
        assert!(desaturations(&calm, 1.0, 3.0, 120.0).is_empty());
    }
}
