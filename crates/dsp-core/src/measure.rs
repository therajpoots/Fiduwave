//! Signal measurements in the spirit of the MATLAB Signal Processing Toolbox measurement family:
//! levels (`peak2peak`, `peak2rms`, `rms`, `rssq`), pulse and transition metrics (`statelevels`,
//! `risetime`, `falltime`, `slewrate`, `overshoot`, `undershoot`, `settlingtime`, `pulsewidth`,
//! `pulseperiod`, `dutycycle`, `midcross`), spectral measures (`meanfreq`, `medfreq`, `obw`,
//! `powerbw`, `enbw`, `snr`, `sinad`, `thd`, `sfdr`, `toi`), change detection (`cusum`,
//! `findchangepts`), alignment (`finddelay`, `alignsignals`, `dtw`, `edr`, `findsignal`),
//! envelopes and time–frequency descriptors (`instbw`, `pentropy`, `pkurtosis`, `tfridge`).

use crate::fir::{Window, window_symmetric};
use crate::interp::natural_spline;
use crate::psd::stft;
use crate::spectral::{Spectrum, rfft, rfftfreq};
use crate::stats;
use crate::transforms::{analytic_signal, cross_correlation};
use crate::{DspError, DspResult};

// ---------------------------------------------------------------------------------------------
// levels

pub fn peak2peak(x: &[f64]) -> f64 {
    stats::max(x) - stats::min(x)
}

pub fn rssq(x: &[f64]) -> f64 {
    x.iter().map(|v| v * v).sum::<f64>().sqrt()
}

/// Ratio of the largest absolute value to the RMS (MATLAB `peak2rms`).
pub fn peak2rms(x: &[f64]) -> f64 {
    let r = stats::rms(x);
    if r > 0.0 { x.iter().fold(0.0f64, |m, v| m.max(v.abs())) / r } else { f64::NAN }
}

pub fn crest_factor_db(x: &[f64]) -> f64 {
    20.0 * peak2rms(x).max(1e-300).log10()
}

// ---------------------------------------------------------------------------------------------
// state levels and transitions

/// Low and high state levels of a bilevel waveform: the modes of the lower and upper halves of a
/// 100-bin histogram, as MATLAB `statelevels` (histogram mode method).
pub fn statelevels(x: &[f64]) -> (f64, f64) {
    let (lo, hi) = (stats::min(x), stats::max(x));
    if !(hi > lo) {
        return (lo, hi);
    }
    let bins = 100usize;
    let (edges, counts) = stats::histogram(x, bins, Some((lo, hi)));
    let centre = |i: usize| 0.5 * (edges[i] + edges[i + 1]);
    let half = bins / 2;
    let lower = (0..half).max_by_key(|&i| counts[i]).unwrap_or(0);
    let upper = (half..bins).max_by_key(|&i| counts[i]).unwrap_or(bins - 1);
    (centre(lower), centre(upper))
}

/// One transition between the two states.
#[derive(Debug, Clone, PartialEq)]
pub struct Transition {
    /// `true` for a rising edge.
    pub rising: bool,
    /// Time (s) of the crossing of the middle reference level (`midcross`).
    pub mid_s: f64,
    /// Time between the lower and upper reference crossings (`risetime` / `falltime`), s.
    pub duration_s: f64,
    /// Slew rate in units per second.
    pub slew_rate: f64,
    /// Largest deviation beyond the final state after the transition, % of the state separation.
    pub overshoot_pct: f64,
    /// Largest deviation back towards the initial state after the transition, % of the separation.
    pub undershoot_pct: f64,
    /// Time from the mid crossing until the signal stays within the tolerance of the final state, s.
    pub settling_s: f64,
}

/// Every transition of a bilevel waveform with the 10/50/90% (configurable) reference levels.
/// `tolerance_pct` is the settling band (MATLAB default 2%), `aberration_factor` the length of the
/// post-transition region searched for over/undershoot in transition durations (MATLAB default 3).
pub fn transitions(x: &[f64], fs: f64, ref_pct: (f64, f64, f64), tolerance_pct: f64, aberration_factor: f64) -> Vec<Transition> {
    let n = x.len();
    if n < 3 {
        return Vec::new();
    }
    let (s1, s2) = statelevels(x);
    let sep = s2 - s1;
    if !(sep > 0.0) {
        return Vec::new();
    }
    let level = |p: f64| s1 + p / 100.0 * sep;
    let (lo, mid, hi) = (level(ref_pct.0), level(ref_pct.1), level(ref_pct.2));
    let cross_time = |i: usize, lvl: f64| -> f64 {
        // linear interpolation between samples i and i+1
        let (a, b) = (x[i], x[i + 1]);
        let f = if (b - a).abs() > 0.0 { (lvl - a) / (b - a) } else { 0.0 };
        (i as f64 + f.clamp(0.0, 1.0)) / fs
    };
    let mut out = Vec::new();
    let mut i = 0usize;
    while i + 1 < n {
        let rising = x[i] < mid && x[i + 1] >= mid;
        let falling = x[i] > mid && x[i + 1] <= mid;
        if !(rising || falling) {
            i += 1;
            continue;
        }
        let mid_s = cross_time(i, mid);
        // walk back to the lower (rising) / upper (falling) reference and forward to the other
        let (first, last) = if rising { (lo, hi) } else { (hi, lo) };
        let mut a = i;
        while a > 0 && (if rising { x[a] > first } else { x[a] < first }) {
            a -= 1;
        }
        let mut b = i + 1;
        while b + 1 < n && (if rising { x[b] < last } else { x[b] > last }) {
            b += 1;
        }
        let t_first = cross_time(a, first);
        let t_last = cross_time(b.saturating_sub(1).max(a), last);
        let duration = (t_last - t_first).max(1.0 / fs);
        let slew = (last - first) / duration;
        // aberration region after the transition
        let region_end = ((b as f64 + aberration_factor * duration * fs) as usize).min(n - 1);
        let (final_state, initial_state) = if rising { (s2, s1) } else { (s1, s2) };
        let mut over = 0.0f64;
        let mut under = 0.0f64;
        for &v in &x[b..=region_end] {
            let beyond = if rising { v - final_state } else { final_state - v };
            let back = if rising { final_state - v } else { v - final_state };
            over = over.max(beyond);
            under = under.max(back);
        }
        let _ = initial_state;
        // settling: last sample outside the tolerance band before the next transition
        let tol = tolerance_pct / 100.0 * sep;
        let mut next = b;
        while next + 1 < n && (if rising { x[next + 1] > mid } else { x[next + 1] < mid }) {
            next += 1;
        }
        let mut settle_idx = b;
        for k in b..=next {
            if (x[k] - final_state).abs() > tol {
                settle_idx = k;
            }
        }
        let settling = (settle_idx as f64 / fs - mid_s).max(0.0);
        out.push(Transition {
            rising,
            mid_s,
            duration_s: duration,
            slew_rate: slew,
            overshoot_pct: 100.0 * over / sep,
            undershoot_pct: 100.0 * under / sep,
            settling_s: settling,
        });
        i = b.max(i + 1);
    }
    out
}

/// Pulse metrics from the transitions: widths (rising to next falling mid crossing), periods
/// (rising to rising) and duty cycles.
pub struct PulseMetrics {
    pub widths_s: Vec<f64>,
    pub periods_s: Vec<f64>,
    pub duty_cycles: Vec<f64>,
}

pub fn pulse_metrics(tr: &[Transition]) -> PulseMetrics {
    let rising: Vec<f64> = tr.iter().filter(|t| t.rising).map(|t| t.mid_s).collect();
    let falling: Vec<f64> = tr.iter().filter(|t| !t.rising).map(|t| t.mid_s).collect();
    let mut widths = Vec::new();
    for r in &rising {
        if let Some(f) = falling.iter().find(|f| **f > *r) {
            widths.push(f - r);
        }
    }
    let periods: Vec<f64> = rising.windows(2).map(|w| w[1] - w[0]).collect();
    let duty: Vec<f64> = widths.iter().zip(&periods).map(|(w, p)| if *p > 0.0 { w / p } else { f64::NAN }).collect();
    PulseMetrics { widths_s: widths, periods_s: periods, duty_cycles: duty }
}

// ---------------------------------------------------------------------------------------------
// spectral measures

/// Periodogram with a Kaiser window (β = 38, as MATLAB's harmonic measurements use) in power
/// units per bin (not density), so that sums over bins are powers.
pub fn measurement_periodogram(x: &[f64], fs: f64) -> DspResult<Spectrum> {
    let n = x.len();
    if n < 8 {
        return Err(DspError::TooShort { needed: 8, got: n });
    }
    let w = window_symmetric(Window::Kaiser { beta: 38.0 }, n);
    let sw: f64 = w.iter().sum();
    let xw: Vec<f64> = x.iter().zip(&w).map(|(a, b)| a * b).collect();
    let spec = rfft(&xw);
    let freqs = rfftfreq(n, fs);
    let scale = 1.0 / (sw * sw);
    let mut power: Vec<f64> = spec.iter().map(|c| c.norm_sqr() * scale).collect();
    // one-sided: double everything except DC and Nyquist
    for (i, p) in power.iter_mut().enumerate() {
        if i != 0 && !(n % 2 == 0 && i == n / 2) {
            *p *= 2.0;
        }
    }
    Ok(Spectrum { freqs_hz: freqs, power, resolution_hz: fs / n as f64, n_segments: 1 })
}

pub fn meanfreq(freqs: &[f64], power: &[f64]) -> f64 {
    let total: f64 = power.iter().sum();
    if total <= 0.0 {
        return f64::NAN;
    }
    freqs.iter().zip(power).map(|(f, p)| f * p).sum::<f64>() / total
}

/// The frequency below which the power `below` lies, interpolated inside the bin.
fn frequency_with_power_below(freqs: &[f64], power: &[f64], below: f64) -> f64 {
    let mut sum = 0.0;
    for (i, p) in power.iter().enumerate() {
        if sum + p >= below {
            if i == 0 {
                return freqs[0];
            }
            let part = (below - sum) / p.max(1e-300);
            return freqs[i - 1] + part * (freqs[i] - freqs[i - 1]);
        }
        sum += p;
    }
    freqs[freqs.len() - 1]
}

pub fn medfreq(freqs: &[f64], power: &[f64]) -> f64 {
    let total: f64 = power.iter().sum();
    if total <= 0.0 { f64::NAN } else { frequency_with_power_below(freqs, power, 0.5 * total) }
}

/// A range of frequencies and the power inside it.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Band {
    pub low: f64,
    pub high: f64,
    pub power: f64,
}

impl Band {
    pub fn width(&self) -> f64 {
        self.high - self.low
    }

    fn around(freqs: &[f64], power: &[f64], low: f64, high: f64) -> Band {
        Band { low, high, power: freqs.iter().zip(power).filter(|(f, _)| (low..=high).contains(*f)).map(|(_, p)| p).sum() }
    }

    const NONE: Band = Band { low: f64::NAN, high: f64::NAN, power: 0.0 };
}

/// Occupied bandwidth: the middle range that holds `fraction` (0.99 by default) of the power.
pub fn obw(freqs: &[f64], power: &[f64], fraction: f64) -> Band {
    let total: f64 = power.iter().sum();
    if total <= 0.0 || freqs.len() < 2 {
        return Band::NONE;
    }
    let tail = 0.5 * (1.0 - fraction) * total;
    Band::around(freqs, power, frequency_with_power_below(freqs, power, tail), frequency_with_power_below(freqs, power, total - tail))
}

/// The range around the strongest frequency in which the power stays above `drop_db` below it
/// (3 dB: half the power).
pub fn powerbw(freqs: &[f64], power: &[f64], drop_db: f64) -> Band {
    if freqs.len() < 2 {
        return Band::NONE;
    }
    let k = (0..power.len()).max_by(|a, b| power[*a].total_cmp(&power[*b])).unwrap_or(0);
    let thr = power[k] * 10f64.powf(-drop_db / 10.0);
    let interp = |i: usize, j: usize| -> f64 {
        // frequency where the power crosses thr between bins i (above) and j (below)
        let (pi, pj) = (power[i], power[j]);
        if (pi - pj).abs() < 1e-300 {
            return freqs[j];
        }
        freqs[i] + (freqs[j] - freqs[i]) * (pi - thr) / (pi - pj)
    };
    let mut lo = freqs[0];
    let mut i = k;
    while i > 0 {
        if power[i - 1] < thr {
            lo = interp(i, i - 1);
            break;
        }
        i -= 1;
    }
    let mut hi = freqs[freqs.len() - 1];
    let mut j = k;
    while j + 1 < power.len() {
        if power[j + 1] < thr {
            hi = interp(j, j + 1);
            break;
        }
        j += 1;
    }
    Band::around(freqs, power, lo, hi)
}

/// Equivalent noise bandwidth of a window in bins (`N Σw² / (Σw)²`); multiply by fs/N for Hz.
pub fn enbw_bins(w: &[f64]) -> f64 {
    let s: f64 = w.iter().sum();
    let s2: f64 = w.iter().map(|v| v * v).sum();
    w.len() as f64 * s2 / (s * s)
}

/// Indices of the main lobe around bin `k`: outwards until the power rises again.
fn lobe(power: &[f64], k: usize) -> (usize, usize) {
    let mut a = k;
    while a > 0 && power[a - 1] <= power[a] {
        a -= 1;
    }
    let mut b = k;
    while b + 1 < power.len() && power[b + 1] <= power[b] {
        b += 1;
    }
    (a, b)
}

/// Harmonic analysis of a periodic signal (MATLAB `thd`, `snr`, `sinad`, `sfdr`).
#[derive(Debug, Clone, PartialEq)]
pub struct HarmonicAnalysis {
    pub fundamental_hz: f64,
    pub fundamental_power: f64,
    /// Powers of harmonics 2..=n_harmonics (0 when outside the spectrum).
    pub harmonic_powers: Vec<f64>,
    pub harmonic_frequencies_hz: Vec<f64>,
    pub noise_power: f64,
    pub thd_db: f64,
    pub snr_db: f64,
    pub sinad_db: f64,
    pub sfdr_db: f64,
    pub spur_hz: f64,
}

pub fn harmonics(x: &[f64], fs: f64, n_harmonics: usize) -> DspResult<HarmonicAnalysis> {
    let spec = measurement_periodogram(x, fs)?;
    let (freqs, power) = (&spec.freqs_hz, &spec.power);
    let n = power.len();
    if n < 4 {
        return Err(DspError::TooShort { needed: 4, got: n });
    }
    // remove DC lobe from consideration
    let (_, dc_end) = lobe(power, 0);
    let k0 =
        (dc_end + 1..n).max_by(|a, b| power[*a].total_cmp(&power[*b])).ok_or(DspError::InvalidArgument("no spectral content beyond DC".into()))?;
    let mut used = vec![false; n];
    for i in 0..=dc_end {
        used[i] = true;
    }
    let (fa, fb) = lobe(power, k0);
    let f_power: f64 = power[fa..=fb].iter().sum();
    for i in fa..=fb {
        used[i] = true;
    }
    // refine the fundamental frequency by the power-weighted centroid of its lobe
    let f0 = freqs[fa..=fb].iter().zip(&power[fa..=fb]).map(|(f, p)| f * p).sum::<f64>() / f_power.max(1e-300);
    let mut h_powers = Vec::new();
    let mut h_freqs = Vec::new();
    let df = spec.resolution_hz;
    for h in 2..=n_harmonics.max(2) {
        let fh = f0 * h as f64;
        if fh >= freqs[n - 1] {
            h_powers.push(0.0);
            h_freqs.push(fh);
            continue;
        }
        let kh = ((fh / df).round() as usize).min(n - 1);
        // the strongest bin within ±2 bins of the expected harmonic
        let k = (kh.saturating_sub(2)..=(kh + 2).min(n - 1)).max_by(|a, b| power[*a].total_cmp(&power[*b])).unwrap();
        let (a, b) = lobe(power, k);
        let p: f64 = (a..=b).filter(|i| !used[*i]).map(|i| power[i]).sum();
        for i in a..=b {
            used[i] = true;
        }
        h_powers.push(p);
        h_freqs.push(freqs[k]);
    }
    let noise: f64 = (0..n).filter(|i| !used[*i]).map(|i| power[i]).sum();
    let harm: f64 = h_powers.iter().sum();
    let db = |r: f64| 10.0 * r.max(1e-300).log10();
    // spurious: the strongest local maximum (with its lobe) that is neither DC nor the
    // fundamental; harmonics count as spurs
    let mut spur = 0.0f64;
    let mut spur_hz = f64::NAN;
    for k in (dc_end + 1)..n {
        let is_max = (k == 0 || power[k] >= power[k - 1]) && (k + 1 >= n || power[k] >= power[k + 1]);
        if !is_max || (fa <= k && k <= fb) {
            continue;
        }
        let (a, b) = lobe(power, k);
        let p: f64 = power[a..=b].iter().sum();
        if p > spur {
            spur = p;
            spur_hz = freqs[k];
        }
    }
    Ok(HarmonicAnalysis {
        fundamental_hz: f0,
        fundamental_power: f_power,
        harmonic_powers: h_powers,
        harmonic_frequencies_hz: h_freqs,
        noise_power: noise,
        thd_db: db(harm / f_power.max(1e-300)),
        snr_db: db(f_power / noise.max(1e-300)),
        sinad_db: db(f_power / (noise + harm).max(1e-300)),
        sfdr_db: db(f_power / spur.max(1e-300)),
        spur_hz,
    })
}

/// SNR of a signal given the noise separately: 20·log10(rms(signal)/rms(noise)).
pub fn snr_with_noise_db(signal: &[f64], noise: &[f64]) -> f64 {
    20.0 * (stats::rms(signal) / stats::rms(noise).max(1e-300)).log10()
}

/// Third-order intercept point from a two-tone test: (f1, f2, IM3 power ratio, OIP3 in dB re the tone power).
pub fn toi(x: &[f64], fs: f64) -> DspResult<(f64, f64, f64, f64)> {
    let spec = measurement_periodogram(x, fs)?;
    let (freqs, power) = (&spec.freqs_hz, &spec.power);
    let n = power.len();
    let (_, dc_end) = lobe(power, 0);
    let mut lobes: Vec<(usize, usize, f64)> = Vec::new();
    let mut i = dc_end + 1;
    while i < n {
        let (a, b) = lobe(power, i);
        lobes.push((a, b, power[a..=b].iter().sum()));
        i = b + 1;
    }
    lobes.sort_by(|p, q| q.2.total_cmp(&p.2));
    if lobes.len() < 2 {
        return Err(DspError::InvalidArgument("two tones are needed".into()));
    }
    let peak_of = |l: &(usize, usize, f64)| freqs[(l.0..=l.1).max_by(|u, v| power[*u].total_cmp(&power[*v])).unwrap()];
    let (t1, t2) = (lobes[0], lobes[1]);
    let (f1, f2) = (peak_of(&t1).min(peak_of(&t2)), peak_of(&t1).max(peak_of(&t2)));
    let im = [2.0 * f1 - f2, 2.0 * f2 - f1];
    let df = spec.resolution_hz;
    let mut im_power = 0.0f64;
    for f in im {
        if f > 0.0 && f < freqs[n - 1] {
            let k = (f / df).round() as usize;
            let (a, b) = lobe(power, k.min(n - 1));
            im_power = im_power.max(power[a..=b].iter().sum());
        }
    }
    let tone = 0.5 * (t1.2 + t2.2);
    let db = |r: f64| 10.0 * r.max(1e-300).log10();
    let tone_db = db(tone);
    let oip3 = tone_db + 0.5 * (tone_db - db(im_power));
    Ok((f1, f2, im_power / tone.max(1e-300), oip3))
}

// ---------------------------------------------------------------------------------------------
// change detection

/// Tabular CUSUM (MATLAB `cusum`): upper and lower sums with control limit `climit` (in standard
/// deviations), minimum detectable shift `mshift` (in SDs); the target mean and SD default to the
/// first 25 samples. Returns (upper alarms, lower alarms, upper sum, lower sum).
pub fn cusum(x: &[f64], climit: f64, mshift: f64, target: Option<(f64, f64)>) -> (Vec<usize>, Vec<usize>, Vec<f64>, Vec<f64>) {
    let n = x.len();
    let (tmean, tdev) = target.unwrap_or_else(|| {
        let head = &x[..n.min(25)];
        (stats::mean(head), stats::std(head, 1).max(1e-300))
    });
    let k = 0.5 * mshift * tdev;
    let h = climit * tdev;
    let mut up = vec![0.0; n];
    let mut low = vec![0.0; n];
    let mut ua = Vec::new();
    let mut la = Vec::new();
    let (mut su, mut sl) = (0.0f64, 0.0f64);
    for (i, &v) in x.iter().enumerate() {
        su = (su + v - tmean - k).max(0.0);
        sl = (sl + v - tmean + k).min(0.0);
        up[i] = su;
        low[i] = sl;
        if su > h {
            ua.push(i);
        }
        if sl < -h {
            la.push(i);
        }
    }
    (ua, la, up, low)
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum ChangeStatistic {
    Mean,
    Rms,
    Std,
    Linear,
}

impl ChangeStatistic {
    pub fn parse(s: &str) -> Option<ChangeStatistic> {
        match s.trim().to_ascii_lowercase().as_str() {
            "mean" => Some(ChangeStatistic::Mean),
            "rms" => Some(ChangeStatistic::Rms),
            "std" | "variance" => Some(ChangeStatistic::Std),
            "linear" | "slope" => Some(ChangeStatistic::Linear),
            _ => None,
        }
    }
}

/// Prefix sums that give the residual cost of any segment in O(1) (MATLAB `findchangepts`
/// statistics: mean, rms, std, linear).
struct SegmentCosts {
    stat: ChangeStatistic,
    sx: Vec<f64>,
    sxx: Vec<f64>,
    stx: Vec<f64>,
}

impl SegmentCosts {
    fn new(x: &[f64], stat: ChangeStatistic) -> Self {
        let n = x.len();
        let mut sx = vec![0.0; n + 1];
        let mut sxx = vec![0.0; n + 1];
        let mut stx = vec![0.0; n + 1];
        for (i, &v) in x.iter().enumerate() {
            sx[i + 1] = sx[i] + v;
            sxx[i + 1] = sxx[i] + v * v;
            stx[i + 1] = stx[i] + i as f64 * v;
        }
        SegmentCosts { stat, sx, sxx, stx }
    }

    /// Cost of the segment `a..b`.
    fn cost(&self, a: usize, b: usize) -> f64 {
        let n = (b - a) as f64;
        if n < 2.0 {
            return 0.0;
        }
        let sum = self.sx[b] - self.sx[a];
        let sum_sq = self.sxx[b] - self.sxx[a];
        match self.stat {
            ChangeStatistic::Mean => (sum_sq - sum * sum / n).max(0.0),
            ChangeStatistic::Rms => sum_sq,
            ChangeStatistic::Std => {
                let var = ((sum_sq - sum * sum / n) / n).max(1e-300);
                n * var.ln()
            }
            ChangeStatistic::Linear => {
                // least-squares line on t = a..b (closed form from the prefix sums)
                let (a_f, b_f) = (a as f64, b as f64);
                let st = (b_f * (b_f - 1.0) - a_f * (a_f - 1.0)) / 2.0;
                let stt = ((b_f - 1.0) * b_f * (2.0 * b_f - 1.0) - (a_f - 1.0) * a_f * (2.0 * a_f - 1.0)) / 6.0;
                let stx = self.stx[b] - self.stx[a];
                let denom = n * stt - st * st;
                if denom.abs() < 1e-300 {
                    return (sum_sq - sum * sum / n).max(0.0);
                }
                let slope = (n * stx - st * sum) / denom;
                let intercept = (sum - slope * st) / n;
                // residual sum of squares: Σ(x - c - m t)²
                (sum_sq - 2.0 * intercept * sum - 2.0 * slope * stx + n * intercept * intercept + 2.0 * intercept * slope * st + slope * slope * stt)
                    .max(0.0)
            }
        }
    }
}

/// Change points by binary segmentation (MATLAB `findchangepts`): either the `max_changes` most
/// significant points, or every split that lowers the residual by more than `min_threshold`.
/// Returns the indices where a new segment starts, sorted. Every split is evaluated from prefix
/// sums, so a search costs O(n) per change point however long the recording.
pub fn findchangepts(x: &[f64], stat: ChangeStatistic, max_changes: Option<usize>, min_threshold: Option<f64>, min_distance: usize) -> Vec<usize> {
    let n = x.len();
    let min_d = min_distance.max(2);
    if n < 2 * min_d {
        return Vec::new();
    }
    let costs = SegmentCosts::new(x, stat);
    let mut segments: Vec<(usize, usize)> = vec![(0, n)];
    // best split of each segment, cached until the segment is split
    let best_split = |a: usize, b: usize| -> Option<(usize, f64)> {
        if b - a < 2 * min_d {
            return None;
        }
        let whole = costs.cost(a, b);
        let mut best: Option<(usize, f64)> = None;
        for s in (a + min_d)..=(b - min_d) {
            let gain = whole - costs.cost(a, s) - costs.cost(s, b);
            if best.map(|bst| gain > bst.1).unwrap_or(true) {
                best = Some((s, gain));
            }
        }
        best
    };
    let mut candidates: Vec<Option<(usize, f64)>> = vec![best_split(0, n)];
    let mut found: Vec<(usize, f64)> = Vec::new();
    let max_k = max_changes.unwrap_or(usize::MAX);
    loop {
        if found.len() >= max_k {
            break;
        }
        let mut best: Option<(usize, f64, usize)> = None; // (split, gain, segment index)
        for (si, c) in candidates.iter().enumerate() {
            if let Some((s, gain)) = c {
                if best.map(|bst| *gain > bst.1).unwrap_or(true) {
                    best = Some((*s, *gain, si));
                }
            }
        }
        let Some((s, gain, si)) = best else { break };
        if let Some(thr) = min_threshold {
            if gain <= thr {
                break;
            }
        } else if max_changes.is_none() {
            break;
        }
        let (a, b) = segments[si];
        segments[si] = (a, s);
        segments.push((s, b));
        candidates[si] = best_split(a, s);
        candidates.push(best_split(s, b));
        found.push((s, gain));
    }
    let mut idx: Vec<usize> = found.into_iter().map(|(s, _)| s).collect();
    idx.sort_unstable();
    idx
}

// ---------------------------------------------------------------------------------------------
// alignment

/// Delay of `y` relative to `x` in samples (positive: `y` lags `x`), from the cross-correlation
/// peak (MATLAB `finddelay`).
pub fn finddelay(x: &[f64], y: &[f64], max_lag: usize) -> i64 {
    let (lags, c) = cross_correlation(x, y, max_lag);
    let k = (0..c.len()).max_by(|a, b| c[*a].abs().total_cmp(&c[*b].abs())).unwrap_or(0);
    lags[k]
}

/// Shift `y` by `delay` samples (positive delay: `y` is advanced) so that it aligns with `x`;
/// the shifted signal is zero-padded (MATLAB `alignsignals`).
pub fn alignsignals(y: &[f64], delay: i64) -> Vec<f64> {
    let n = y.len();
    let mut out = vec![0.0; n];
    for i in 0..n {
        let j = i as i64 + delay;
        if j >= 0 && (j as usize) < n {
            out[i] = y[j as usize];
        }
    }
    out
}

/// Dynamic time warping distance (absolute differences) with an optional Sakoe–Chiba band; returns
/// the distance and the warping path as (i, j) pairs.
pub fn dtw(x: &[f64], y: &[f64], radius: Option<usize>) -> (f64, Vec<(usize, usize)>) {
    let (n, m) = (x.len(), y.len());
    if n == 0 || m == 0 {
        return (f64::NAN, Vec::new());
    }
    let r = radius.unwrap_or(n.max(m));
    let mut d = vec![f64::INFINITY; (n + 1) * (m + 1)];
    let idx = |i: usize, j: usize| i * (m + 1) + j;
    d[idx(0, 0)] = 0.0;
    for i in 1..=n {
        let jc = ((i as f64) * m as f64 / n as f64) as usize;
        let j0 = jc.saturating_sub(r).max(1);
        let j1 = (jc + r).min(m);
        for j in j0..=j1 {
            let cost = (x[i - 1] - y[j - 1]).abs();
            let best = d[idx(i - 1, j)].min(d[idx(i, j - 1)]).min(d[idx(i - 1, j - 1)]);
            d[idx(i, j)] = cost + best;
        }
    }
    let dist = d[idx(n, m)];
    // backtrack
    let mut path = Vec::new();
    let (mut i, mut j) = (n, m);
    while i > 0 && j > 0 {
        path.push((i - 1, j - 1));
        let (a, b, c) = (d[idx(i - 1, j - 1)], d[idx(i - 1, j)], d[idx(i, j - 1)]);
        if a <= b && a <= c {
            i -= 1;
            j -= 1;
        } else if b <= c {
            i -= 1;
        } else {
            j -= 1;
        }
    }
    path.reverse();
    (dist, path)
}

/// Edit distance on real sequences: elements within `tolerance` match (cost 0), otherwise an
/// insertion, deletion or substitution costs 1 (MATLAB `edr`).
pub fn edr(x: &[f64], y: &[f64], tolerance: f64) -> usize {
    let (n, m) = (x.len(), y.len());
    let mut prev: Vec<usize> = (0..=m).collect();
    let mut cur = vec![0usize; m + 1];
    for i in 1..=n {
        cur[0] = i;
        for j in 1..=m {
            let sub = if (x[i - 1] - y[j - 1]).abs() <= tolerance { 0 } else { 1 };
            cur[j] = (prev[j - 1] + sub).min(prev[j] + 1).min(cur[j - 1] + 1);
        }
        std::mem::swap(&mut prev, &mut cur);
    }
    prev[m]
}

/// Occurrences of a template in a signal by normalised cross-correlation above `threshold`
/// (0–1); returns (start index, correlation) pairs, strongest first, non-overlapping.
pub fn findsignal(data: &[f64], template: &[f64], threshold: f64) -> Vec<(usize, f64)> {
    let (n, m) = (data.len(), template.len());
    if m == 0 || n < m {
        return Vec::new();
    }
    let tm = stats::mean(template);
    let tc: Vec<f64> = template.iter().map(|v| v - tm).collect();
    let tn = tc.iter().map(|v| v * v).sum::<f64>().sqrt().max(1e-300);
    let mut scores: Vec<(usize, f64)> = (0..=n - m)
        .map(|s| {
            let seg = &data[s..s + m];
            let sm = stats::mean(seg);
            let num: f64 = seg.iter().zip(&tc).map(|(v, t)| (v - sm) * t).sum();
            let den = seg.iter().map(|v| (v - sm).powi(2)).sum::<f64>().sqrt().max(1e-300) * tn;
            (s, num / den)
        })
        .filter(|(_, c)| *c >= threshold)
        .collect();
    scores.sort_by(|a, b| b.1.total_cmp(&a.1));
    let mut out: Vec<(usize, f64)> = Vec::new();
    for (s, c) in scores {
        if out.iter().all(|(t, _)| (*t as i64 - s as i64).unsigned_abs() as usize >= m) {
            out.push((s, c));
        }
    }
    out
}

// ---------------------------------------------------------------------------------------------
// envelopes

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum EnvelopeMethod {
    Analytic,
    Rms,
    Peak,
}

impl EnvelopeMethod {
    pub fn parse(s: &str) -> Option<EnvelopeMethod> {
        match s.trim().to_ascii_lowercase().as_str() {
            "analytic" | "hilbert" => Some(EnvelopeMethod::Analytic),
            "rms" => Some(EnvelopeMethod::Rms),
            "peak" => Some(EnvelopeMethod::Peak),
            _ => None,
        }
    }
}

/// Upper and lower envelopes (MATLAB `envelope`): analytic (Hilbert magnitude around the mean),
/// moving RMS of length `n`, or splines through the local maxima/minima at least `n` apart.
pub fn envelopes(x: &[f64], method: EnvelopeMethod, n: usize) -> DspResult<(Vec<f64>, Vec<f64>)> {
    let len = x.len();
    if len < 4 {
        return Err(DspError::TooShort { needed: 4, got: len });
    }
    let m = stats::mean(x);
    match method {
        EnvelopeMethod::Analytic => {
            let centred: Vec<f64> = x.iter().map(|v| v - m).collect();
            let a = analytic_signal(&centred);
            let env: Vec<f64> = a.iter().map(|c| c.norm()).collect();
            Ok((env.iter().map(|e| m + e).collect(), env.iter().map(|e| m - e).collect()))
        }
        EnvelopeMethod::Rms => {
            let w = n.max(1);
            let sq: Vec<f64> = x.iter().map(|v| (v - m) * (v - m)).collect();
            let r: Vec<f64> = crate::smooth::moving_average(&sq, w).iter().map(|v| v.sqrt()).collect();
            Ok((r.iter().map(|e| m + e).collect(), r.iter().map(|e| m - e).collect()))
        }
        EnvelopeMethod::Peak => {
            let sep = n.max(1);
            let pick = |sign: f64| -> Vec<usize> {
                let s: Vec<f64> = x.iter().map(|v| sign * v).collect();
                let opts = crate::peaks::PeakOptions { min_distance: Some(sep), ..Default::default() };
                let mut p = crate::peaks::find_peaks(&s, &opts);
                if p.first() != Some(&0) {
                    p.insert(0, 0);
                }
                if p.last() != Some(&(len - 1)) {
                    p.push(len - 1);
                }
                p
            };
            let t: Vec<f64> = (0..len).map(|i| i as f64).collect();
            let spline_through = |idx: &[usize]| -> DspResult<Vec<f64>> {
                let xs: Vec<f64> = idx.iter().map(|i| *i as f64).collect();
                let ys: Vec<f64> = idx.iter().map(|i| x[*i]).collect();
                natural_spline(&xs, &ys, &t)
            };
            Ok((spline_through(&pick(1.0))?, spline_through(&pick(-1.0))?))
        }
    }
}

// ---------------------------------------------------------------------------------------------
// time–frequency descriptors

/// Per-frame instantaneous frequency (power-weighted mean) and bandwidth (power-weighted spread)
/// from a spectrogram (MATLAB `instfreq` / `instbw` with the spectrogram method).
pub fn inst_freq_bw(x: &[f64], fs: f64, nperseg: usize, noverlap: usize) -> DspResult<(Vec<f64>, Vec<f64>, Vec<f64>)> {
    let (times, freqs, frames) = stft(x, fs, Window::Kaiser { beta: 10.0 }, nperseg, noverlap)?;
    let mut ifreq = Vec::with_capacity(frames.len());
    let mut ibw = Vec::with_capacity(frames.len());
    for fr in &frames {
        let p: Vec<f64> = fr.iter().map(|c| c.norm_sqr()).collect();
        let total: f64 = p.iter().sum();
        if total <= 0.0 {
            ifreq.push(f64::NAN);
            ibw.push(f64::NAN);
            continue;
        }
        let mf = freqs.iter().zip(&p).map(|(f, q)| f * q).sum::<f64>() / total;
        let var = freqs.iter().zip(&p).map(|(f, q)| (f - mf).powi(2) * q).sum::<f64>() / total;
        ifreq.push(mf);
        ibw.push(var.sqrt());
    }
    Ok((times, ifreq, ibw))
}

/// Spectral entropy per frame, normalised to 0–1 (MATLAB `pentropy`).
pub fn pentropy(x: &[f64], fs: f64, nperseg: usize, noverlap: usize) -> DspResult<(Vec<f64>, Vec<f64>)> {
    let (times, _freqs, frames) = stft(x, fs, Window::Hann, nperseg, noverlap)?;
    let out: Vec<f64> = frames
        .iter()
        .map(|fr| {
            let p: Vec<f64> = fr.iter().map(|c| c.norm_sqr()).collect();
            let total: f64 = p.iter().sum();
            if total <= 0.0 {
                return f64::NAN;
            }
            let h: f64 = p
                .iter()
                .filter(|v| **v > 0.0)
                .map(|v| {
                    let q = v / total;
                    -q * q.ln()
                })
                .sum();
            h / (p.len() as f64).ln()
        })
        .collect();
    Ok((times, out))
}

/// Spectral kurtosis per frequency bin across the frames of a spectrogram (MATLAB `pkurtosis`).
pub fn pkurtosis(x: &[f64], fs: f64, nperseg: usize, noverlap: usize) -> DspResult<(Vec<f64>, Vec<f64>)> {
    let (_times, freqs, frames) = stft(x, fs, Window::Hann, nperseg, noverlap)?;
    if frames.len() < 4 {
        return Err(DspError::TooShort { needed: 4 * nperseg, got: x.len() });
    }
    let nf = freqs.len();
    let mut sk = vec![0.0; nf];
    for (k, s) in sk.iter_mut().enumerate() {
        let m2 = frames.iter().map(|fr| fr[k].norm_sqr()).sum::<f64>() / frames.len() as f64;
        let m4 = frames.iter().map(|fr| fr[k].norm_sqr().powi(2)).sum::<f64>() / frames.len() as f64;
        *s = if m2 > 0.0 { m4 / (m2 * m2) - 2.0 } else { f64::NAN };
    }
    Ok((freqs, sk))
}

/// Maximum-energy ridge through a time–frequency matrix (rows = frequencies, columns = time) with a
/// penalty on frequency jumps between columns (MATLAB `tfridge`); returns the row index per column.
/// `data` grows with the energy: its logarithm makes the penalty independent of the unit.
pub fn tfridge(rows: usize, cols: usize, data: &[f64], penalty: f64) -> Vec<usize> {
    if rows == 0 || cols == 0 || data.len() < rows * cols {
        return Vec::new();
    }
    let at = |r: usize, c: usize| data[r * cols + c];
    let mut score = vec![0.0f64; rows];
    let mut back = vec![0usize; rows * cols];
    for r in 0..rows {
        score[r] = at(r, 0);
    }
    for c in 1..cols {
        let mut next = vec![f64::NEG_INFINITY; rows];
        for r in 0..rows {
            let mut best = f64::NEG_INFINITY;
            let mut arg = r;
            for q in 0..rows {
                let s = score[q] - penalty * (q as f64 - r as f64).powi(2);
                if s > best {
                    best = s;
                    arg = q;
                }
            }
            next[r] = best + at(r, c);
            back[r * cols + c] = arg;
        }
        score = next;
    }
    let mut r = (0..rows).max_by(|a, b| score[*a].total_cmp(&score[*b])).unwrap_or(0);
    let mut ridge = vec![0usize; cols];
    for c in (0..cols).rev() {
        ridge[c] = r;
        if c > 0 {
            r = back[r * cols + c];
        }
    }
    ridge
}

#[cfg(test)]
mod tests {
    use super::*;
    use std::f64::consts::PI;

    #[test]
    fn levels_and_pulse_metrics() {
        let fs = 1000.0;
        // 0/1 square wave at 10 Hz, 30% duty, with a short rise
        let n = 2000;
        let x: Vec<f64> = (0..n)
            .map(|i| {
                let t = (i as f64 / fs) % 0.1;
                if t < 0.03 { 1.0 } else { 0.0 }
            })
            .collect();
        let (lo, hi) = statelevels(&x);
        assert!(lo.abs() < 0.02 && (hi - 1.0).abs() < 0.02, "{lo} {hi}");
        let tr = transitions(&x, fs, (10.0, 50.0, 90.0), 2.0, 3.0);
        let pm = pulse_metrics(&tr);
        assert!(pm.widths_s.len() >= 18, "{}", pm.widths_s.len());
        let w = stats::median(&pm.widths_s);
        let p = stats::median(&pm.periods_s);
        assert!((w - 0.03).abs() < 0.002, "{w}");
        assert!((p - 0.1).abs() < 0.002, "{p}");
        assert!((stats::median(&pm.duty_cycles) - 0.3).abs() < 0.02);
        assert!((peak2peak(&x) - 1.0).abs() < 1e-12);
    }

    #[test]
    fn harmonic_measures_on_distorted_sine() {
        let fs = 8000.0;
        let n = 8000;
        let x: Vec<f64> = (0..n)
            .map(|i| {
                let t = i as f64 / fs;
                (2.0 * PI * 100.0 * t).sin() + 0.01 * (2.0 * PI * 300.0 * t).sin()
            })
            .collect();
        let h = harmonics(&x, fs, 6).unwrap();
        assert!((h.fundamental_hz - 100.0).abs() < 0.5, "{}", h.fundamental_hz);
        // third harmonic at -40 dB → THD ≈ -40 dB
        assert!((h.thd_db + 40.0).abs() < 0.5, "thd {}", h.thd_db);
        assert!(h.snr_db > 60.0, "snr {}", h.snr_db);
        assert!((h.sfdr_db - 40.0).abs() < 0.5, "sfdr {}", h.sfdr_db);
        let spec = measurement_periodogram(&x, fs).unwrap();
        assert!((meanfreq(&spec.freqs_hz, &spec.power) - 100.02).abs() < 0.1);
        assert!((medfreq(&spec.freqs_hz, &spec.power) - 100.0).abs() < 1.0);
        let half = powerbw(&spec.freqs_hz, &spec.power, 3.0);
        assert!(half.low < 100.0 && half.high > 100.0 && half.width() < 5.0, "{half:?}");
        let most = obw(&spec.freqs_hz, &spec.power, 0.99);
        assert!(most.low <= 100.0 && most.high >= 100.0);
    }

    #[test]
    fn occupied_bandwidth_of_a_flat_band() {
        // equal power at 20 ... 119 Hz: 99% of it lies between 20 and 119, half a per cent off each end
        let freqs: Vec<f64> = (0..200).map(|f| f as f64).collect();
        let power: Vec<f64> = freqs.iter().map(|f| if (20.0..120.0).contains(f) { 2.0 } else { 0.0 }).collect();
        let band = obw(&freqs, &power, 0.99);
        assert!((band.low - 19.5).abs() < 1e-9 && (band.high - 118.5).abs() < 1e-9, "{band:?}");
        assert!((band.width() - 99.0).abs() < 1e-9 && (band.power - 198.0).abs() < 1e-9, "{band:?}");
        assert!((medfreq(&freqs, &power) - 69.0).abs() < 1e-9);
        let half = powerbw(&freqs, &power, 3.0);
        assert!(half.low > 19.0 && half.low <= 20.0 && half.high >= 119.0 && half.high < 120.0, "{half:?}");
    }

    #[test]
    fn change_points_and_cusum() {
        let mut x = vec![0.0; 100];
        x.extend(vec![3.0; 100]);
        x.extend(vec![-1.0; 100]);
        for (i, v) in x.iter_mut().enumerate() {
            *v += 0.05 * ((i * 7919) % 13) as f64 / 13.0;
        }
        let cp = findchangepts(&x, ChangeStatistic::Mean, Some(2), None, 5);
        assert_eq!(cp.len(), 2);
        assert!((cp[0] as i64 - 100).abs() <= 1 && (cp[1] as i64 - 200).abs() <= 1, "{cp:?}");
        let (ua, _, _, _) = cusum(&x, 5.0, 1.0, Some((0.0, 0.1)));
        assert!(!ua.is_empty() && ua[0] >= 100 && ua[0] < 110, "{:?}", &ua[..3.min(ua.len())]);
    }

    #[test]
    fn delay_dtw_and_edr() {
        let x: Vec<f64> = (0..200).map(|i| ((i as f64) * 0.1).sin()).collect();
        let mut y = vec![0.0; 7];
        y.extend_from_slice(&x[..193]);
        assert_eq!(finddelay(&x, &y, 50), 7);
        let aligned = alignsignals(&y, 7);
        assert!((aligned[10] - x[10]).abs() < 1e-12);
        let (d, path) = dtw(&x[..50], &x[..50], None);
        assert!(d.abs() < 1e-12 && path.len() == 50);
        assert_eq!(edr(&[1.0, 2.0, 3.0], &[1.0, 2.5, 3.0], 0.1), 1);
        let hits = findsignal(&y, &x[20..60], 0.99);
        assert!(hits.iter().any(|(s, _)| *s == 27), "{hits:?}");
    }

    #[test]
    fn envelopes_of_am_signal() {
        let fs = 1000.0;
        let x: Vec<f64> = (0..2000)
            .map(|i| {
                let t = i as f64 / fs;
                (1.0 + 0.5 * (2.0 * PI * 2.0 * t).sin()) * (2.0 * PI * 50.0 * t).sin()
            })
            .collect();
        let (up, _lo) = envelopes(&x, EnvelopeMethod::Analytic, 0).unwrap();
        let expected: Vec<f64> = (0..2000).map(|i| 1.0 + 0.5 * (2.0 * PI * 2.0 * i as f64 / fs).sin()).collect();
        let err = up[100..1900].iter().zip(&expected[100..1900]).map(|(a, b)| (a - b).abs()).fold(0.0, f64::max);
        assert!(err < 0.05, "{err}");
        let (pu, _) = envelopes(&x, EnvelopeMethod::Peak, 10).unwrap();
        let err2 = pu[100..1900].iter().zip(&expected[100..1900]).map(|(a, b)| (a - b).abs()).fold(0.0, f64::max);
        assert!(err2 < 0.08, "{err2}");
    }

    #[test]
    fn ridge_follows_chirp() {
        let fs = 1000.0;
        let x: Vec<f64> = (0..4000)
            .map(|i| {
                let t = i as f64 / fs;
                (2.0 * PI * (20.0 * t + 25.0 * t * t)).sin()
            })
            .collect();
        let (times, freqs, frames) = stft(&x, fs, Window::Hann, 256, 192).unwrap();
        let rows = freqs.len();
        let cols = frames.len();
        let mut data = vec![0.0; rows * cols];
        for (c, fr) in frames.iter().enumerate() {
            for r in 0..rows {
                data[r * cols + c] = fr[r].norm_sqr();
            }
        }
        let ridge = tfridge(rows, cols, &data, 0.1);
        for (c, r) in ridge.iter().enumerate() {
            let expected = 20.0 + 50.0 * times[c];
            assert!((freqs[*r] - expected).abs() < 8.0, "t {} f {} exp {}", times[c], freqs[*r], expected);
        }
        let (_, pe) = pentropy(&x, fs, 256, 192).unwrap();
        assert!(pe.iter().all(|v| *v > 0.0 && *v < 0.6));
    }
}
