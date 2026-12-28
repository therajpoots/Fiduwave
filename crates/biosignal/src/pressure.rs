//! Blood pressure and flow: beats of an arterial pressure, the shape of its wave, the reflex that
//! holds it steady, impedance cardiography, and the cuff on the upper arm.

use fiduwave_dsp::fir::Window;
use fiduwave_dsp::iir::{FilterKind, butter, sosfiltfilt};
use fiduwave_dsp::{DspError, DspResult, interp, psd, stats};

#[derive(Debug, Clone, Copy, PartialEq, Default)]
pub struct Beat {
    /// Lowest point before the upstroke, top of the wave, and the next lowest point.
    pub foot: usize,
    pub top: usize,
    pub next: usize,
    pub systolic: f64,
    pub diastolic: f64,
    /// Mean over the whole beat, not a formula of the other two.
    pub mean: f64,
}

/// Every whole beat of an arterial pressure wave.
pub fn beats(x: &[f64], fs: f64) -> DspResult<Vec<Beat>> {
    let tops = crate::ppg::detect_pulses(x, fs, &Default::default())?;
    let smooth = if fs > 50.0 { sosfiltfilt(&butter(2, FilterKind::Lowpass, &[20.0], fs)?, x)? } else { x.to_vec() };
    let usual = stats::median(&tops.windows(2).map(|w| (w[1] - w[0]) as f64).collect::<Vec<_>>());
    if !usual.is_finite() {
        return Err(DspError::InvalidArgument("no pulse waves found".into()));
    }
    let back = (0.6 * usual) as usize;
    let near = ((0.06 * fs) as usize).max(1);
    let marks: Vec<(usize, usize)> = tops
        .iter()
        .map(|&t| {
            // the detector looks at a filtered wave: go to the real top, then down to the foot
            let around = t.saturating_sub(near)..(t + near + 1).min(x.len());
            let top = around.fold(t, |best, i| if smooth[i] > smooth[best] { i } else { best });
            let foot = (top.saturating_sub(back)..top).fold(top, |best, i| if smooth[i] <= smooth[best] { i } else { best });
            (foot, top)
        })
        .collect();
    Ok(marks
        .windows(2)
        .filter(|w| w[0].0 < w[0].1 && w[0].1 < w[1].0)
        .filter(|w| ((w[1].0 - w[0].0) as f64) < 1.8 * usual)
        .map(|w| Beat {
            foot: w[0].0,
            top: w[0].1,
            next: w[1].0,
            systolic: smooth[w[0].1],
            diastolic: smooth[w[0].0],
            mean: stats::mean(&x[w[0].0..w[1].0]),
        })
        .collect())
}

#[derive(Debug, Clone, PartialEq, Default)]
pub struct Wave {
    /// The average beat from foot to foot.
    pub t_s: Vec<f64>,
    pub wave: Vec<f64>,
    pub n_beats: usize,
    pub top_s: f64,
    /// Where the valve closes: the notch, or the bend in its place.
    pub notch_s: f64,
    pub notch_level: f64,
    /// Steepest rise, per second.
    pub steepest: f64,
    /// (mean - diastolic) / (systolic - diastolic): about a third at the arm.
    pub form_factor: f64,
    /// Area of the pause of the heart over the area of its beat, in percent.
    pub supply_demand_pct: f64,
    /// Time constant of the fall of the pressure in the pause.
    pub decay_s: f64,
}

/// The average pulse wave and what its shape tells.
pub fn wave(x: &[f64], fs: f64, beats: &[Beat]) -> DspResult<Wave> {
    if beats.len() < 3 {
        return Err(DspError::InvalidArgument("the average wave needs at least three whole beats".into()));
    }
    let long = stats::median(&beats.iter().map(|b| (b.next - b.foot) as f64).collect::<Vec<_>>()) as usize;
    let good: Vec<&Beat> = beats.iter().filter(|b| b.foot + long < x.len() && ((b.next - b.foot) as f64 / long as f64 - 1.0).abs() < 0.25).collect();
    if good.is_empty() {
        return Err(DspError::InvalidArgument("the beats are too different to be averaged".into()));
    }
    let wave: Vec<f64> = (0..=long).map(|i| good.iter().map(|b| x[b.foot + i]).sum::<f64>() / good.len() as f64).collect();
    let smooth = if fs > 60.0 && wave.len() > 24 { sosfiltfilt(&butter(2, FilterKind::Lowpass, &[25.0], fs)?, &wave)? } else { wave.clone() };
    let top = (0..smooth.len()).fold(0, |best, i| if smooth[i] > smooth[best] { i } else { best });
    let slope = |i: usize| (smooth[i + 1] - smooth[i - 1]) * fs / 2.0;
    let bend = |i: usize| smooth[i + 1] - 2.0 * smooth[i] + smooth[i - 1];
    // the notch turns the fall upwards: the strongest upward bend within 0.35 s after the top
    let (from, to) = (top + ((0.05 * fs) as usize).max(1), (top + (0.35 * fs) as usize).min(smooth.len().saturating_sub(2)));
    let notch = (from..to).max_by(|a, b| bend(*a).total_cmp(&bend(*b))).unwrap_or(top);
    let (low, high) = (smooth[0], smooth[top]);
    let area = |a: usize, b: usize| (a..b).map(|i| 0.5 * (wave[i] + wave[i + 1])).sum::<f64>();
    // the fall after the notch as an exponential towards zero flow; its slope on a log scale
    let tail: (Vec<f64>, Vec<f64>) =
        (notch + (0.08 * fs) as usize..wave.len()).filter(|i| wave[*i] > 0.0).map(|i| (i as f64 / fs, wave[i].ln())).unzip();
    let fall = if tail.0.len() > 4 { stats::linregress(&tail.0, &tail.1).slope } else { f64::NAN };
    Ok(Wave {
        t_s: (0..wave.len()).map(|i| i as f64 / fs).collect(),
        n_beats: good.len(),
        top_s: top as f64 / fs,
        notch_s: notch as f64 / fs,
        notch_level: smooth[notch],
        steepest: (1..top.max(2)).map(slope).fold(f64::NEG_INFINITY, f64::max),
        form_factor: (stats::mean(&wave[..long]) - low) / (high - low).max(1e-12),
        supply_demand_pct: 100.0 * area(notch, wave.len() - 1) / area(0, notch).max(1e-12),
        decay_s: if fall < 0.0 { -1.0 / fall } else { f64::NAN },
        wave,
    })
}

/// A run of beats in which the pressure and the next intervals rise or fall together.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Ramp {
    pub first: usize,
    pub beats: usize,
    pub rises: bool,
    /// Milliseconds of interval for each mmHg.
    pub slope: f64,
    pub r: f64,
}

#[derive(Debug, Clone, Copy, PartialEq)]
pub struct ReflexParams {
    pub min_beats: usize,
    pub min_mmhg: f64,
    pub min_ms: f64,
    pub min_r: f64,
    /// The interval answers so many beats later.
    pub lag: usize,
    pub min_coherence: f64,
}

impl Default for ReflexParams {
    fn default() -> Self {
        ReflexParams { min_beats: 3, min_mmhg: 1.0, min_ms: 4.0, min_r: 0.85, lag: 0, min_coherence: 0.5 }
    }
}

#[derive(Debug, Clone, PartialEq, Default)]
pub struct Reflex {
    pub ramps: Vec<Ramp>,
    /// Runs of rising or falling pressure, answered or not.
    pub pressure_ramps: usize,
    /// Mean slope of the answered runs.
    pub sensitivity: f64,
    pub up: f64,
    pub down: f64,
    /// Answered runs in percent of all runs.
    pub effectiveness_pct: f64,
    /// Square root of the ratio of the powers, for slow (0.04 to 0.15 Hz) and fast rhythms.
    pub alpha_low: f64,
    pub alpha_high: f64,
    pub coherence_low: f64,
    pub coherence_high: f64,
}

/// The baroreflex without drugs: runs of beats (Bertinieri et al. 1985; effectiveness: Di Rienzo et
/// al. 2001) and the ratio of the spectra. `systolic[i]` belongs to the beat at `t_s[i]`, and
/// `interval_ms[i]` is the time from this beat to the next one.
pub fn reflex(t_s: &[f64], systolic: &[f64], interval_ms: &[f64], p: &ReflexParams) -> DspResult<Reflex> {
    let n = t_s.len().min(systolic.len()).min(interval_ms.len());
    if n < 20 {
        return Err(DspError::InvalidArgument(format!("the reflex needs at least 20 beats; there are {n}")));
    }
    let mut out = Reflex::default();
    for rises in [true, false] {
        let sign = if rises { 1.0 } else { -1.0 };
        let mut i = 0;
        while i + 1 < n {
            let mut j = i;
            while j + 1 < n && sign * (systolic[j + 1] - systolic[j]) >= p.min_mmhg {
                j += 1;
            }
            if j - i + 1 >= p.min_beats.max(2) {
                out.pressure_ramps += 1;
                // the longest part of the run in which the intervals follow
                let follows = |k: usize| k + 1 + p.lag < n && sign * (interval_ms[k + 1 + p.lag] - interval_ms[k + p.lag]) >= p.min_ms;
                let (mut best, mut a) = ((0, 0), i);
                while a < j {
                    let mut b = a;
                    while b < j && follows(b) {
                        b += 1;
                    }
                    if b - a > best.1 - best.0 {
                        best = (a, b);
                    }
                    a = b.max(a + 1);
                }
                let (a, b) = best;
                if b - a + 1 >= p.min_beats.max(2) {
                    let fit = stats::linregress(&systolic[a..=b], &interval_ms[a + p.lag..=b + p.lag]);
                    if fit.r >= p.min_r {
                        out.ramps.push(Ramp { first: a, beats: b - a + 1, rises, slope: fit.slope, r: fit.r });
                    }
                }
            }
            i = j.max(i + 1);
        }
    }
    out.ramps.sort_by_key(|r| r.first);
    let mean = |up: Option<bool>| stats::mean(&out.ramps.iter().filter(|r| up.is_none_or(|u| r.rises == u)).map(|r| r.slope).collect::<Vec<_>>());
    (out.sensitivity, out.up, out.down) = (mean(None), mean(Some(true)), mean(Some(false)));
    out.effectiveness_pct = 100.0 * out.ramps.len() as f64 / (out.pressure_ramps as f64).max(1.0);
    let nan = f64::NAN;
    (out.alpha_low, out.alpha_high, out.coherence_low, out.coherence_high) = (nan, nan, nan, nan);
    // both series on an even grid of four values a second, compared in windows of 100 s
    let long = t_s[n - 1] - t_s[0];
    if long >= 120.0 {
        let grid: Vec<f64> = (0..(4.0 * long) as usize).map(|i| t_s[0] + i as f64 / 4.0).collect();
        let (a, b) = (interp::cubic_spline(&t_s[..n], &systolic[..n], &grid)?, interp::cubic_spline(&t_s[..n], &interval_ms[..n], &grid)?);
        let (f, pa, pb, cross) = psd::welch_cross(&a, &b, 4.0, Window::Hann, 256.min(grid.len()))?;
        let band = |lo: f64, hi: f64| -> (f64, f64) {
            let inside: Vec<usize> = (0..f.len()).filter(|k| f[*k] >= lo && f[*k] < hi).collect();
            let coherence = |k: &usize| cross[*k].norm_sqr() / (pa[*k] * pb[*k]).max(1e-300);
            let mean = stats::mean(&inside.iter().map(coherence).collect::<Vec<_>>());
            let linked: Vec<usize> = inside.into_iter().filter(|k| coherence(k) >= p.min_coherence).collect();
            let sum = |v: &[f64]| linked.iter().map(|k| v[*k]).sum::<f64>();
            (if linked.is_empty() { nan } else { (sum(&pb) / sum(&pa)).sqrt() }, mean)
        };
        (out.alpha_low, out.coherence_low) = band(0.04, 0.15);
        (out.alpha_high, out.coherence_high) = band(0.15, 0.4);
    }
    Ok(out)
}

#[derive(Debug, Clone, PartialEq, Default)]
pub struct Impedance {
    /// Seconds from the R peak, the average of dZ/dt and of the ECG around it.
    pub t_s: Vec<f64>,
    pub slope: Vec<f64>,
    pub ecg: Vec<f64>,
    /// Opening of the valve, fastest flow, closing of the valve.
    pub b_s: f64,
    pub c_s: f64,
    pub x_s: f64,
    /// Height of C above B.
    pub c_height: f64,
    pub n_beats: usize,
}

/// The average impedance cardiogram around the R peaks with its three landmarks. `how` places B:
/// `bend` (strongest upward bend before C), `zero` (where the wave leaves zero for the last time) or
/// `lozano` (from the time between R and C, Lozano et al. 2007).
pub fn impedance(dzdt: &[f64], ecg: Option<&[f64]>, fs: f64, r_peaks: &[usize], how: &str) -> DspResult<Impedance> {
    let (before, after) = ((0.1 * fs).round() as usize, (0.6 * fs).round() as usize);
    let whole: Vec<usize> = r_peaks.iter().copied().filter(|r| *r >= before && r + after < dzdt.len()).collect();
    if whole.len() < 3 {
        return Err(DspError::InvalidArgument("the average needs at least three heartbeats".into()));
    }
    let average = |x: &[f64]| -> Vec<f64> {
        (0..=before + after).map(|i| whole.iter().filter_map(|r| x.get(r - before + i)).sum::<f64>() / whole.len() as f64).collect()
    };
    let raw = average(dzdt);
    let slope = if fs > 90.0 { sosfiltfilt(&butter(2, FilterKind::Lowpass, &[40.0], fs)?, &raw)? } else { raw };
    let at = |s: f64| (before as f64 + s * fs).round() as usize;
    let c = (at(0.05)..at(0.32).min(slope.len())).fold(at(0.05), |best, i| if slope[i] > slope[best] { i } else { best });
    let b = match how {
        "zero" => (at(0.0)..c).rev().find(|i| slope[*i] <= 0.05 * slope[c]).unwrap_or(at(0.0)),
        "lozano" => {
            let rc = 1000.0 * (c as f64 - before as f64) / fs;
            at(((1.233 * rc - 0.0032 * rc * rc - 31.59) / 1000.0).max(0.0)).min(c)
        }
        _ => {
            // the second derivative over 8 ms, so that noise does not decide
            let w = ((0.008 * fs) as usize).max(1);
            let bend = |i: usize| slope[i + w] - 2.0 * slope[i] + slope[i - w];
            (c.saturating_sub((0.15 * fs) as usize).max(w)..c.saturating_sub(w)).max_by(|a, b| bend(*a).total_cmp(&bend(*b))).unwrap_or(c)
        }
    };
    let last = slope.len() - 1;
    let x = (((c as f64 + 0.12 * fs) as usize).min(last)..=((c as f64 + 0.36 * fs) as usize).min(last))
        .fold(last.min((c as f64 + 0.12 * fs) as usize), |best, i| if slope[i] < slope[best] { i } else { best });
    let seconds = |i: usize| (i as f64 - before as f64) / fs;
    Ok(Impedance {
        t_s: (0..slope.len()).map(seconds).collect(),
        b_s: seconds(b),
        c_s: seconds(c),
        x_s: seconds(x),
        c_height: slope[c] - slope[b],
        n_beats: whole.len(),
        ecg: ecg.map(average).unwrap_or_default(),
        slope,
    })
}

/// Stroke volume in millilitres after Kubicek et al. (1966): `rho * (L / Z0)² * LVET * dZ/dt_max`,
/// with the resistivity of blood in ohm cm, the distance of the electrodes in cm and the impedances in
/// ohm.
pub fn stroke_volume(rho: f64, distance_cm: f64, z0: f64, lvet_s: f64, slope_max: f64) -> f64 {
    rho * (distance_cm / z0).powi(2) * lvet_s * slope_max
}

#[derive(Debug, Clone, PartialEq, Default)]
pub struct Cuff {
    pub systolic: f64,
    pub diastolic: f64,
    pub mean: f64,
    /// Pressure in the cuff and size of the pulses in it, while it empties.
    pub pressure: Vec<f64>,
    pub size: Vec<f64>,
}

/// The oscillometric method of automatic cuffs: the pulses in the cuff are largest at the mean
/// pressure; the other two lie where they have fallen to fixed shares of it.
pub fn cuff(x: &[f64], fs: f64, systolic_share: f64, diastolic_share: f64) -> DspResult<Cuff> {
    if x.len() < (10.0 * fs) as usize {
        return Err(DspError::TooShort { needed: (10.0 * fs) as usize, got: x.len() });
    }
    let slow = sosfiltfilt(&butter(2, FilterKind::Lowpass, &[0.4], fs)?, x)?;
    let pulses = sosfiltfilt(&butter(2, FilterKind::Bandpass, &[0.7, (8.0f64).min(0.45 * fs)], fs)?, x)?;
    // only while the cuff empties
    let start = (0..slow.len()).fold(0, |best, i| if slow[i] > slow[best] { i } else { best });
    let tops =
        fiduwave_dsp::peaks::find_peaks(&pulses, &fiduwave_dsp::peaks::PeakOptions { min_distance: Some((0.4 * fs) as usize), ..Default::default() });
    let mut pairs: Vec<(f64, f64)> = tops
        .windows(2)
        .filter(|w| w[0] > start + (1.0 * fs) as usize && w[1] + (0.5 * fs) as usize <= x.len())
        .map(|w| (slow[w[0]], pulses[w[0]] - pulses[w[0]..w[1]].iter().copied().fold(f64::INFINITY, f64::min)))
        .collect();
    pairs.sort_by(|a, b| b.0.total_cmp(&a.0));
    if pairs.len() < 8 {
        return Err(DspError::InvalidArgument("fewer than eight pulses while the cuff empties".into()));
    }
    let pressure: Vec<f64> = pairs.iter().map(|p| p.0).collect();
    let size = fiduwave_dsp::smooth::moving_average(&pairs.iter().map(|p| p.1).collect::<Vec<_>>(), 5);
    let top = (0..size.len()).fold(0, |best, i| if size[i] > size[best] { i } else { best });
    // from the largest pulse outwards to the first one below the share
    let cross = |places: &mut dyn Iterator<Item = usize>, share: f64| -> f64 {
        let level = share * size[top];
        let mut last = top;
        for i in places {
            if size[i] < level {
                let u = (size[last] - level) / (size[last] - size[i]).max(1e-12);
                return pressure[last] + u * (pressure[i] - pressure[last]);
            }
            last = i;
        }
        f64::NAN
    };
    let systolic = cross(&mut (0..top).rev(), systolic_share);
    let diastolic = cross(&mut (top + 1..size.len()), diastolic_share);
    Ok(Cuff { systolic, diastolic, mean: pressure[top], pressure, size })
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::Rng;
    use crate::demo::{DemoOptions, recording};

    #[test]
    fn beats_and_reflex_of_a_known_circulation() {
        let rec = recording("pressure", &DemoOptions::default()).unwrap();
        let ch = rec.channel("Arterial pressure").unwrap();
        let b = beats(&ch.data, ch.fs).unwrap();
        let mean = |f: fn(&Beat) -> f64| stats::mean(&b.iter().map(f).collect::<Vec<_>>());
        // the model: 120 over 78 mmHg
        assert!((mean(|b| b.systolic) - 120.0).abs() < 2.0, "{}", mean(|b| b.systolic));
        assert!((mean(|b| b.diastolic) - 78.0).abs() < 2.0, "{}", mean(|b| b.diastolic));
        assert!(mean(|b| b.mean) > 88.0 && mean(|b| b.mean) < 104.0, "{}", mean(|b| b.mean));
        let w = wave(&ch.data, ch.fs, &b).unwrap();
        assert!(
            w.top_s < w.notch_s && (0.22..0.40).contains(&w.notch_s) && (0.25..0.55).contains(&w.form_factor),
            "{} {} {}",
            w.top_s,
            w.notch_s,
            w.form_factor
        );
        assert!(w.steepest > 400.0 && w.steepest < 2500.0, "{}", w.steepest);
        let t: Vec<f64> = b.iter().map(|b| b.top as f64 / ch.fs).collect();
        let s: Vec<f64> = b.iter().map(|b| b.systolic).collect();
        let interval: Vec<f64> = b.iter().map(|b| 1000.0 * (b.next - b.foot) as f64 / ch.fs).collect();
        let r = reflex(&t, &s, &interval, &ReflexParams::default()).unwrap();
        // the model answers with 12 ms for each mmHg
        assert!(r.ramps.len() >= 8 && (r.sensitivity - 12.0).abs() < 3.0, "{} runs, {} ms/mmHg", r.ramps.len(), r.sensitivity);
        assert!((r.alpha_low - 12.0).abs() < 3.0 && r.coherence_low > 0.6, "{} {}", r.alpha_low, r.coherence_low);
    }

    /// Series made by a rule give back the rule; without a link the reflex is not effective.
    #[test]
    fn the_reflex_of_two_series() {
        let mut rng = Rng::new(6);
        let (mut t, mut now) = (Vec::new(), 0.0);
        let (mut s, mut linked, mut free) = (Vec::new(), Vec::new(), Vec::new());
        for _ in 0..500 {
            let p = 120.0 + 6.0 * (2.0 * std::f64::consts::PI * 0.1 * now).sin() + 0.2 * rng.normal();
            let rr = 850.0 + 10.0 * (p - 120.0) + 1.0 * rng.normal();
            t.push(now);
            s.push(p);
            linked.push(rr);
            free.push(850.0 + 30.0 * rng.normal());
            now += rr / 1000.0;
        }
        let p = ReflexParams::default();
        let a = reflex(&t, &s, &linked, &p).unwrap();
        assert!(
            (a.sensitivity - 10.0).abs() < 0.6 && a.effectiveness_pct > 80.0 && (a.alpha_low - 10.0).abs() < 0.6,
            "{} {} {}",
            a.sensitivity,
            a.effectiveness_pct,
            a.alpha_low
        );
        // chance makes some runs as well, which is why the effectiveness and the coherence matter
        let b = reflex(&t, &s, &free, &p).unwrap();
        assert!(
            b.effectiveness_pct < 0.6 * a.effectiveness_pct && b.coherence_low < 0.4 && a.coherence_low > 0.9,
            "{} {}",
            b.effectiveness_pct,
            b.coherence_low
        );
    }

    #[test]
    fn landmarks_of_the_impedance() {
        let rec = recording("impedance", &DemoOptions::default()).unwrap();
        let (ecg, dz) = (rec.channel("ECG").unwrap(), rec.channel("dZ/dt").unwrap());
        let r = crate::ecg::pan_tompkins(&ecg.data, ecg.fs, &Default::default()).unwrap().peaks;
        let i = impedance(&dz.data, Some(&ecg.data), dz.fs, &r, "bend").unwrap();
        // the model opens the valve 70 ms after R and closes it 290 ms later
        assert!((i.b_s - 0.070).abs() < 0.012, "B {}", i.b_s);
        assert!((i.x_s - 0.360).abs() < 0.015, "X {}", i.x_s);
        assert!(i.c_s > 0.12 && i.c_s < 0.2 && (i.c_height - 1.5).abs() < 0.25, "C {} {}", i.c_s, i.c_height);
        for how in ["zero", "lozano"] {
            let other = impedance(&dz.data, None, dz.fs, &r, how).unwrap();
            assert!((other.b_s - 0.070).abs() < 0.04, "{how} {}", other.b_s);
        }
        // 135 ohm cm * (30 / 25)² * 0.29 s * 1.5 ohm/s = 84.6 ml
        assert!((stroke_volume(135.0, 30.0, 25.0, 0.29, 1.5) - 84.564).abs() < 0.01);
    }

    #[test]
    fn a_cuff_of_known_pressure() {
        let rec = recording("cuff", &DemoOptions::default()).unwrap();
        let ch = &rec.channels[0];
        let c = cuff(&ch.data, ch.fs, 0.55, 0.82).unwrap();
        assert!(
            (c.mean - 93.0).abs() < 4.0 && (c.systolic - 120.0).abs() < 5.0 && (c.diastolic - 80.0).abs() < 5.0,
            "{} {} {}",
            c.systolic,
            c.mean,
            c.diastolic
        );
    }
}
