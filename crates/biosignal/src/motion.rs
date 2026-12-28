//! Movement: how strongly and how often the body moves, steps and the quality of walking, tremor,
//! posture, balance on a force plate, and jumps. Accelerations are in g.

use fiduwave_dsp::fir::Window;
use fiduwave_dsp::iir::{FilterKind, butter, sosfiltfilt};
use fiduwave_dsp::peaks::{PeakOptions, find_peaks};
use fiduwave_dsp::spectral::{Detrend, Scaling, Spectrum, welch};
use fiduwave_dsp::{DspError, DspResult, stats};
use std::f64::consts::PI;

/// The standard gravity in m/s².
pub const GRAVITY: f64 = 9.80665;

/// Length of the acceleration vector; it does not depend on how the sensor is turned.
pub fn magnitude(axes: &[&[f64]]) -> Vec<f64> {
    let n = axes.iter().map(|a| a.len()).min().unwrap_or(0);
    (0..n).map(|i| axes.iter().map(|a| a[i] * a[i]).sum::<f64>().sqrt()).collect()
}

/// ENMO: what is left of the magnitude above the one g of gravity (van Hees et al. 2013).
pub fn enmo(magnitude: &[f64]) -> Vec<f64> {
    magnitude.iter().map(|v| (v - 1.0).max(0.0)).collect()
}

/// Stretches of movement: the standard deviation within a second is above `level` for at least
/// `min_s`; breaks shorter than 1.5 s do not count. As sample ranges.
pub fn bouts(x: &[f64], fs: f64, level: f64, min_s: f64) -> Vec<(usize, usize)> {
    let half = ((0.5 * fs) as usize).max(1);
    let (mut sum, mut squares) = (vec![0.0], vec![0.0]);
    for v in x {
        sum.push(sum[sum.len() - 1] + v);
        squares.push(squares[squares.len() - 1] + v * v);
    }
    let moves = |i: usize| {
        let (a, b) = (i.saturating_sub(half), (i + half + 1).min(x.len()));
        let n = (b - a) as f64;
        let mean = (sum[b] - sum[a]) / n;
        ((squares[b] - squares[a]) / n - mean * mean).max(0.0).sqrt() > level
    };
    let mut out: Vec<(usize, usize)> = Vec::new();
    let mut i = 0;
    while i < x.len() {
        if !moves(i) {
            i += 1;
            continue;
        }
        let start = i;
        while i < x.len() && moves(i) {
            i += 1;
        }
        match out.last_mut() {
            Some(last) if ((start - last.1) as f64) < 1.5 * fs => last.1 = i,
            _ => out.push((start, i)),
        }
    }
    out.retain(|(a, b)| (b - a) as f64 >= min_s * fs);
    out
}

#[derive(Debug, Clone, PartialEq, Default)]
pub struct Steps {
    pub peaks: Vec<usize>,
    pub bouts: Vec<(usize, usize)>,
    pub filtered: Vec<f64>,
}

/// Steps in the length of the acceleration, or in its vertical axis: one hill of the band-passed
/// signal for every step, inside stretches of movement.
pub fn steps(acc: &[f64], fs: f64, low_hz: f64, high_hz: f64, min_step_s: f64, min_height: f64) -> DspResult<Steps> {
    if acc.len() < (3.0 * fs) as usize {
        return Err(DspError::TooShort { needed: (3.0 * fs) as usize, got: acc.len() });
    }
    let filtered = sosfiltfilt(&butter(2, FilterKind::Bandpass, &[low_hz, high_hz.min(0.45 * fs)], fs)?, acc)?;
    let bouts = bouts(&filtered, fs, 0.5 * min_height, 2.0);
    let options = PeakOptions { min_distance: Some(((min_step_s * fs) as usize).max(1)), min_prominence: Some(min_height), ..Default::default() };
    let mut peaks = Vec::new();
    for &(a, b) in &bouts {
        let part = &filtered[a..b];
        let mut own = find_peaks(part, &options);
        // the small second hill of a step is no step: compare with the usual one of this stretch
        let usual = stats::median(&own.iter().map(|p| part[*p]).collect::<Vec<_>>());
        own.retain(|p| part[*p] > 0.4 * usual);
        peaks.extend(own.into_iter().map(|p| p + a));
    }
    Ok(Steps { peaks, bouts, filtered })
}

#[derive(Debug, Clone, PartialEq, Default)]
pub struct Gait {
    pub step_s: f64,
    pub stride_s: f64,
    /// Similarity of one step to the next, and of one stride to the next: 1 is perfect.
    pub step_regularity: f64,
    pub stride_regularity: f64,
    /// Left against right: step regularity divided by stride regularity.
    pub symmetry: f64,
    /// Even against odd harmonics of the stride: high for smooth walking.
    pub harmonic_ratio: f64,
    pub n_strides: usize,
    pub lags_s: Vec<f64>,
    pub autocorrelation: Vec<f64>,
}

/// Regularity and symmetry of walking from the vertical acceleration of the trunk, by its unbiased
/// autocorrelation (Moe-Nilssen & Helbostad 2004), and the harmonic ratio of the strides.
pub fn gait(acc: &[f64], fs: f64) -> DspResult<Gait> {
    if acc.len() < (6.0 * fs) as usize {
        return Err(DspError::TooShort { needed: (6.0 * fs) as usize, got: acc.len() });
    }
    let mean = stats::mean(acc);
    let raw: Vec<f64> = acc.iter().map(|v| v - mean).collect();
    let x = sosfiltfilt(&butter(4, FilterKind::Lowpass, &[(20.0f64).min(0.45 * fs)], fs)?, &raw)?;
    // the strongest rhythm of the vertical axis is that of the steps
    let spectrum = welch(&x, fs, Window::Hann, ((8.0 * fs) as usize).min(x.len()), None, None, Detrend::Constant, Scaling::Density)?;
    let step_hz = spectrum.peak_frequency(0.8, 3.5).ok_or_else(|| DspError::InvalidArgument("there is no rhythm of steps in this signal".into()))?;
    let longest = ((3.2 / step_hz * fs) as usize).min(x.len() / 2);
    let zero = x.iter().map(|v| v * v).sum::<f64>() / x.len() as f64;
    if zero <= 0.0 {
        return Err(DspError::InvalidArgument("the signal does not move".into()));
    }
    let autocorrelation: Vec<f64> =
        (0..=longest).map(|m| x[m..].iter().zip(&x).map(|(a, b)| a * b).sum::<f64>() / ((x.len() - m) as f64 * zero)).collect();
    let top = |around: f64, room: f64| -> (f64, f64) {
        let (a, b) = ((((around * (1.0 - room)) * fs) as usize).max(1), ((around * (1.0 + room) * fs) as usize).min(longest - 1));
        let k = (a..=b).fold(a, |best, k| if autocorrelation[k] > autocorrelation[best] { k } else { best });
        // between the samples: the top of a parabola through three of them
        let (l, c, r) = (autocorrelation[k - 1], autocorrelation[k], autocorrelation[k + 1]);
        let bend = l - 2.0 * c + r;
        let shift = if bend < 0.0 { (0.5 * (l - r) / bend).clamp(-0.5, 0.5) } else { 0.0 };
        ((k as f64 + shift) / fs, c)
    };
    let (step_s, step_regularity) = top(1.0 / step_hz, 0.25);
    let (stride_s, stride_regularity) = top(2.0 / step_hz, 0.15);
    // harmonics of the stride frequency are whole bins of a window of one stride
    let width = (stride_s * fs).round() as usize;
    let ratios: Vec<f64> = x
        .chunks_exact(width.max(8))
        .map(|s| {
            let size = |k: usize| {
                let (mut re, mut im) = (0.0, 0.0);
                for (i, v) in s.iter().enumerate() {
                    let phase = 2.0 * PI * (k * i) as f64 / s.len() as f64;
                    re += v * phase.cos();
                    im += v * phase.sin();
                }
                re.hypot(im)
            };
            let sum = |first: usize| (first..=20).step_by(2).filter(|k| 2 * k < s.len()).map(size).sum::<f64>();
            sum(2) / sum(1).max(1e-12)
        })
        .collect();
    let lags_s = (0..=longest).map(|m| m as f64 / fs).collect();
    Ok(Gait {
        step_s,
        stride_s,
        step_regularity,
        stride_regularity,
        symmetry: step_regularity / stride_regularity,
        harmonic_ratio: stats::mean(&ratios),
        n_strides: ratios.len(),
        lags_s,
        autocorrelation,
    })
}

/// Mean of the movement in every epoch, in thousandths of g.
pub fn epochs_mg(enmo_g: &[f64], fs: f64, epoch_s: f64) -> Vec<f64> {
    let width = ((epoch_s * fs).round() as usize).max(1);
    enmo_g.chunks_exact(width).map(|c| 1000.0 * stats::mean(c)).collect()
}

/// Minutes at rest, in light, moderate and vigorous movement.
pub fn minutes_by_level(epochs: &[f64], epoch_s: f64, cuts: [f64; 3]) -> [f64; 4] {
    let mut minutes = [0.0; 4];
    for v in epochs.iter().filter(|v| v.is_finite()) {
        minutes[cuts.iter().filter(|c| *v >= **c).count()] += epoch_s / 60.0;
    }
    minutes
}

#[derive(Debug, Clone, PartialEq, Default)]
pub struct Tremor {
    pub peak_hz: f64,
    /// RMS of the acceleration within 1 Hz of the peak.
    pub rms_g: f64,
    /// Share of this rhythm in all movement between 2 and 20 Hz.
    pub share: f64,
    /// Width of the peak at half its height: narrow for a regular tremor.
    pub width_hz: f64,
    /// How far the hand moves to each side.
    pub amplitude_mm: f64,
    pub spectrum: Spectrum,
}

/// The rhythm of a tremor: the strongest frequency between `low_hz` and `high_hz` in the added
/// spectra of all axes.
pub fn tremor(axes: &[&[f64]], fs: f64, low_hz: f64, high_hz: f64, window_s: f64) -> DspResult<Tremor> {
    let n = axes.iter().map(|a| a.len()).min().unwrap_or(0);
    let width = (window_s * fs) as usize;
    if n < width.max(32) {
        return Err(DspError::TooShort { needed: width.max(32), got: n });
    }
    if high_hz >= 0.5 * fs {
        return Err(DspError::InvalidArgument(format!("a tremor of {high_hz} Hz needs more than {} samples a second", 2.0 * high_hz)));
    }
    let mut spectrum: Option<Spectrum> = None;
    for a in axes {
        let s = welch(&a[..n], fs, Window::Hann, width, None, Some(4 * width), Detrend::Linear, Scaling::Density)?;
        match &mut spectrum {
            Some(sum) => sum.power.iter_mut().zip(&s.power).for_each(|(a, b)| *a += b),
            None => spectrum = Some(s),
        }
    }
    let spectrum = spectrum.ok_or_else(|| DspError::InvalidArgument("no axes".into()))?;
    let peak_hz = spectrum.peak_frequency(low_hz, high_hz).ok_or_else(|| DspError::InvalidArgument("the band is empty".into()))?;
    let at = spectrum.freqs_hz.partition_point(|f| *f < peak_hz - 1e-9);
    let half = 0.5 * spectrum.power[at];
    let left = (0..at).rev().find(|k| spectrum.power[*k] < half).map_or(0.0, |k| spectrum.freqs_hz[k]);
    let right = (at..spectrum.power.len()).find(|k| spectrum.power[*k] < half).map_or(0.5 * fs, |k| spectrum.freqs_hz[k]);
    let own = spectrum.band_power(peak_hz - 1.0, peak_hz + 1.0);
    let all = spectrum.band_power(2.0, (20.0f64).min(0.49 * fs));
    let rms_g = own.sqrt();
    Ok(Tremor {
        peak_hz,
        rms_g,
        share: (own / all.max(1e-300)).min(1.0),
        width_hz: right - left,
        amplitude_mm: 1000.0 * rms_g * 2f64.sqrt() * GRAVITY / (2.0 * PI * peak_hz).powi(2),
        spectrum,
    })
}

#[derive(Debug, Clone, PartialEq, Default)]
pub struct Posture {
    pub pitch_deg: Vec<f64>,
    pub roll_deg: Vec<f64>,
    /// Angle to the posture of the first seconds.
    pub lean_deg: Vec<f64>,
}

/// How the sensor is tilted, from the direction of gravity below `cutoff_hz`.
pub fn posture(x: &[f64], y: &[f64], z: &[f64], fs: f64, cutoff_hz: f64, reference_s: f64) -> DspResult<Posture> {
    let sos = butter(2, FilterKind::Lowpass, &[cutoff_hz], fs)?;
    let slow = [sosfiltfilt(&sos, x)?, sosfiltfilt(&sos, y)?, sosfiltfilt(&sos, z)?];
    let first = ((reference_s * fs) as usize).clamp(1, x.len());
    let start: Vec<f64> = slow.iter().map(|a| stats::mean(&a[..first])).collect();
    let long = start.iter().map(|v| v * v).sum::<f64>().sqrt().max(1e-12);
    let mut out = Posture::default();
    for i in 0..x.len() {
        let (a, b, c) = (slow[0][i], slow[1][i], slow[2][i]);
        out.pitch_deg.push((-a).atan2(b.hypot(c)).to_degrees());
        out.roll_deg.push(b.atan2(c).to_degrees());
        let size = (a * a + b * b + c * c).sqrt().max(1e-12);
        out.lean_deg.push(((a * start[0] + b * start[1] + c * start[2]) / (size * long)).clamp(-1.0, 1.0).acos().to_degrees());
    }
    Ok(out)
}

#[derive(Debug, Clone, PartialEq, Default)]
pub struct Sway {
    pub path_mm: f64,
    pub speed_mm_per_s: f64,
    pub rms_side_mm: f64,
    pub rms_front_mm: f64,
    pub range_side_mm: f64,
    pub range_front_mm: f64,
    /// The ellipse that holds 95 of 100 points.
    pub area_mm2: f64,
    pub half_axes_mm: (f64, f64),
    /// Direction of the long axis, 0 along the side axis.
    pub angle_deg: f64,
    pub centre_mm: (f64, f64),
    pub mean_frequency_hz: f64,
    pub side: Vec<f64>,
    pub front: Vec<f64>,
}

/// Balance from the centre of pressure: sideways and front to back, in mm (Prieto et al. 1996).
pub fn sway(side: &[f64], front: &[f64], fs: f64, cutoff_hz: f64) -> DspResult<Sway> {
    let n = side.len().min(front.len());
    if n < (5.0 * fs) as usize {
        return Err(DspError::TooShort { needed: (5.0 * fs) as usize, got: n });
    }
    let sos = butter(4, FilterKind::Lowpass, &[cutoff_hz.min(0.45 * fs)], fs)?;
    let (side, front) = (sosfiltfilt(&sos, &side[..n])?, sosfiltfilt(&sos, &front[..n])?);
    let centre_mm = (stats::mean(&side), stats::mean(&front));
    let path_mm: f64 = (1..n).map(|i| (side[i] - side[i - 1]).hypot(front[i] - front[i - 1])).sum();
    let duration = (n - 1) as f64 / fs;
    let distance = (0..n).map(|i| (side[i] - centre_mm.0).hypot(front[i] - centre_mm.1)).sum::<f64>() / n as f64;
    let (sx, sy, sxy) = (stats::variance(&side, 1), stats::variance(&front, 1), stats::covariance(&side, &front, 1));
    // the F distribution with 2 and n - 2 degrees of freedom has a closed quantile
    let free = (n - 2) as f64;
    let f95 = 0.5 * free * (0.05f64.powf(-2.0 / free) - 1.0);
    let spread = ((sx - sy).powi(2) + 4.0 * sxy * sxy).sqrt();
    let (long, short) = (0.5 * (sx + sy + spread), (0.5 * (sx + sy - spread)).max(0.0));
    let half_axes_mm = ((2.0 * f95 * long).sqrt(), (2.0 * f95 * short).sqrt());
    let range = |v: &[f64]| stats::max(v) - stats::min(v);
    Ok(Sway {
        path_mm,
        speed_mm_per_s: path_mm / duration,
        rms_side_mm: stats::std(&side, 0),
        rms_front_mm: stats::std(&front, 0),
        range_side_mm: range(&side),
        range_front_mm: range(&front),
        area_mm2: PI * half_axes_mm.0 * half_axes_mm.1,
        half_axes_mm,
        angle_deg: 0.5 * (2.0 * sxy).atan2(sx - sy).to_degrees(),
        centre_mm,
        mean_frequency_hz: path_mm / duration / (2.0 * PI * distance.max(1e-12)),
        side,
        front,
    })
}

#[derive(Debug, Clone, PartialEq, Default)]
pub struct Jump {
    pub weight_n: f64,
    pub mass_kg: f64,
    pub start_s: f64,
    pub takeoff_s: f64,
    pub landing_s: f64,
    /// Height from the push against the ground, and from the time in the air.
    pub height_impulse_cm: f64,
    pub height_flight_cm: f64,
    pub takeoff_speed: f64,
    pub peak_force_n: f64,
    pub peak_power_w: f64,
    /// Upward speed of the body until it leaves the ground.
    pub speed: Vec<f64>,
}

/// A vertical jump on a force plate that starts from standing still. The push gives the speed at
/// take-off (impulse and momentum); the time in the air gives the height a second way.
pub fn jump(force_n: &[f64], fs: f64, still_s: f64) -> DspResult<Jump> {
    let still = ((still_s * fs) as usize).max(8);
    if force_n.len() < 3 * still {
        return Err(DspError::TooShort { needed: 3 * still, got: force_n.len() });
    }
    let weight = stats::mean(&force_n[..still]);
    let shake = stats::std(&force_n[..still], 1);
    let wrong = |s: &str| DspError::InvalidArgument(s.into());
    if weight < 50.0 {
        return Err(wrong("the first second must be quiet standing on the plate"));
    }
    let empty = 0.05 * weight;
    let takeoff = (still..force_n.len()).find(|i| force_n[*i] < empty).ok_or_else(|| wrong("the person never leaves the plate"))?;
    let landing = (takeoff..force_n.len()).find(|i| force_n[*i] > empty).ok_or_else(|| wrong("the recording ends in the air"))?;
    // the movement begins where the force leaves its usual range; a little earlier it was still there
    let onset = (still..takeoff).find(|i| (force_n[*i] - weight).abs() > (5.0 * shake).max(0.02 * weight)).unwrap_or(still);
    let start = onset.saturating_sub((0.03 * fs) as usize);
    let mass = weight / GRAVITY;
    let mut speed = vec![0.0; force_n.len()];
    for i in start + 1..takeoff {
        speed[i] = speed[i - 1] + 0.5 * (force_n[i] + force_n[i - 1] - 2.0 * weight) / (mass * fs);
    }
    let takeoff_speed = speed[takeoff - 1];
    let air = (landing - takeoff) as f64 / fs;
    Ok(Jump {
        weight_n: weight,
        mass_kg: mass,
        start_s: start as f64 / fs,
        takeoff_s: takeoff as f64 / fs,
        landing_s: landing as f64 / fs,
        height_impulse_cm: 100.0 * takeoff_speed.max(0.0).powi(2) / (2.0 * GRAVITY),
        height_flight_cm: 100.0 * GRAVITY * air * air / 8.0,
        takeoff_speed,
        peak_force_n: stats::max(&force_n[start..takeoff]),
        peak_power_w: (start..takeoff).map(|i| force_n[i] * speed[i]).fold(0.0, f64::max),
        speed,
    })
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::Rng;
    use crate::demo::{DemoOptions, recording};

    #[test]
    fn steps_and_gait_of_a_known_walk() {
        let rec = recording("gait", &DemoOptions::default()).unwrap();
        let vertical = rec.channel("Trunk up").unwrap();
        let walk = rec.events.iter().find(|e| e.label == "walking").unwrap();
        let (from, to) = (walk.time_s, walk.time_s + walk.duration_s.unwrap());
        let truth: Vec<f64> = rec.events.iter().filter(|e| e.label.ends_with("heel strike")).map(|e| e.time_s).collect();
        let found = steps(&vertical.data, vertical.fs, 0.7, 3.0, 0.3, 0.05).unwrap();
        assert!((found.peaks.len() as f64 - truth.len() as f64).abs() <= 2.0, "{} of {}", found.peaks.len(), truth.len());
        assert_eq!(found.bouts.len(), 1);
        let part = vertical.slice(from + 1.0, to - 1.0);
        let g = gait(&part.data, part.fs).unwrap();
        let usual = (truth[truth.len() - 2] - truth[2]) / (truth.len() - 4) as f64;
        assert!((g.step_s - usual).abs() < 0.02 && (g.stride_s - 2.0 * usual).abs() < 0.03, "{} {} {usual}", g.step_s, g.stride_s);
        // the model walks with a weak right leg
        assert!(g.stride_regularity > 0.8 && g.symmetry < 0.95 && g.symmetry > 0.5, "{} {}", g.stride_regularity, g.symmetry);
    }

    /// Walking with equal steps is symmetric and has a high harmonic ratio; a limp lowers both.
    #[test]
    fn a_limp_lowers_symmetry_and_harmonic_ratio() {
        let fs = 100.0;
        let walk = |limp: f64| -> Vec<f64> {
            (0..3000).map(|i| 2.0 * PI * 1.8 * i as f64 / fs).map(|p| 0.3 * p.sin() + 0.1 * (2.0 * p).sin() + limp * (0.5 * p).sin()).collect()
        };
        let (even, limping) = (gait(&walk(0.02), fs).unwrap(), gait(&walk(0.15), fs).unwrap());
        assert!((even.symmetry - 1.0).abs() < 0.03 && (even.stride_regularity - 1.0).abs() < 0.03);
        assert!(limping.symmetry < 0.75 && limping.stride_regularity > 0.97, "{}", limping.symmetry);
        assert!(even.harmonic_ratio > 3.0 * limping.harmonic_ratio);
        assert!((even.step_s - 1.0 / 1.8).abs() < 0.005);
    }

    #[test]
    fn a_tremor_of_five_hertz() {
        let mut rng = Rng::new(2);
        let fs = 100.0;
        // the hand moves 2 mm to each side, five times a second
        let peak = 0.002 * (2.0 * PI * 5.0f64).powi(2) / GRAVITY;
        let x: Vec<f64> = (0..3000).map(|i| peak * (2.0 * PI * 5.0 * i as f64 / fs).sin() + 0.002 * rng.normal()).collect();
        let y: Vec<f64> = (0..3000).map(|_| 0.002 * rng.normal()).collect();
        let t = tremor(&[&x, &y], fs, 3.0, 12.0, 4.0).unwrap();
        assert!(
            (t.peak_hz - 5.0).abs() < 0.05 && (t.amplitude_mm - 2.0).abs() < 0.05 && t.share > 0.95,
            "{} {} {}",
            t.peak_hz,
            t.amplitude_mm,
            t.share
        );
        assert!(t.width_hz < 0.6);
    }

    #[test]
    fn activity_and_posture() {
        let fs = 50.0;
        // one g is rest; 0.2 g more for one of five minutes
        let size: Vec<f64> = (0..15_000).map(|i| if (3000..6000).contains(&i) { 1.2 } else { 1.0 }).collect();
        let e = epochs_mg(&enmo(&size), fs, 5.0);
        assert_eq!(e.len(), 60);
        let m = minutes_by_level(&e, 5.0, [45.0, 100.0, 430.0]);
        assert!((m[0] - 4.0).abs() < 0.1 && (m[2] - 1.0).abs() < 0.1, "{m:?}");
        // the body leans by 30 degrees after ten seconds
        let turn = |i: usize| if i < 500 { 0.0 } else { 30f64.to_radians() };
        let x: Vec<f64> = (0..1000).map(|i| -turn(i).sin()).collect();
        let z: Vec<f64> = (0..1000).map(|i| turn(i).cos()).collect();
        let p = posture(&x, &vec![0.0; 1000], &z, fs, 0.5, 5.0).unwrap();
        assert!((p.pitch_deg[900] - 30.0).abs() < 0.2 && (p.lean_deg[900] - 30.0).abs() < 0.2 && p.lean_deg[100].abs() < 0.5);
    }

    /// 95 of 100 points of a normal cloud lie inside the ellipse, whatever its direction.
    #[test]
    fn the_ellipse_holds_95_percent() {
        let mut rng = Rng::new(5);
        let (mut a, mut b) = (Vec::new(), Vec::new());
        for _ in 0..20_000 {
            let (u, v) = (6.0 * rng.normal(), 2.0 * rng.normal());
            a.push(10.0 + 0.8 * u - 0.6 * v);
            b.push(-5.0 + 0.6 * u + 0.8 * v);
        }
        let s = sway(&a, &b, 100.0, 45.0).unwrap();
        let turn = s.angle_deg.to_radians();
        let inside = (0..a.len()).filter(|i| {
            let (x, y) = (s.side[*i] - s.centre_mm.0, s.front[*i] - s.centre_mm.1);
            let (u, v) = (x * turn.cos() + y * turn.sin(), y * turn.cos() - x * turn.sin());
            (u / s.half_axes_mm.0).powi(2) + (v / s.half_axes_mm.1).powi(2) <= 1.0
        });
        assert!((inside.count() as f64 / a.len() as f64 - 0.95).abs() < 0.01);
        assert!((s.angle_deg - 36.87).abs() < 1.0 && (s.half_axes_mm.0 / s.half_axes_mm.1 - 3.0).abs() < 0.15);
    }

    #[test]
    fn a_circle_has_a_known_path() {
        let fs = 100.0;
        let round = |f: fn(f64) -> f64| -> Vec<f64> { (0..=2000).map(|i| 10.0 * f(2.0 * PI * 0.25 * i as f64 / fs)).collect() };
        let s = sway(&round(f64::cos), &round(f64::sin), fs, 10.0).unwrap();
        assert!((s.path_mm - 5.0 * 2.0 * PI * 10.0).abs() < 1.0, "{}", s.path_mm);
        assert!((s.mean_frequency_hz - 0.25).abs() < 0.01 && (s.range_side_mm - 20.0).abs() < 0.1);
    }

    #[test]
    fn a_jump_of_known_height() {
        let rec = recording("jump", &DemoOptions::default()).unwrap();
        let force = rec.channel("Force").unwrap();
        let j = jump(&force.data, force.fs, 1.0).unwrap();
        // the model flies 30 cm high
        assert!((j.height_impulse_cm - 30.0).abs() < 1.0, "{}", j.height_impulse_cm);
        assert!((j.height_flight_cm - 30.0).abs() < 1.0, "{}", j.height_flight_cm);
        assert!((j.mass_kg - 70.0).abs() < 0.3 && j.peak_force_n > 1.5 * j.weight_n && j.peak_power_w > 1500.0, "{j:?}");
    }
}
