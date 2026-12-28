//! Waveform generation, modulation and multirate helpers (MATLAB `diric`, `gauspuls`,
//! `gmonopuls`, `pulstran`, `rectpuls`, `tripuls`, `vco`, coloured noise, `modulate`, `demod`,
//! `decimate`, `interp`, `upsample`, `downsample`).

use crate::iir::{FilterKind, IirDesign, design, sosfiltfilt};
use crate::spectral::{irfft, rfft};
use crate::transforms::{analytic_signal, instantaneous_phase_frequency};
use crate::{DspError, DspResult};
use std::f64::consts::PI;

/// Dirichlet (periodic sinc) function `sin(n x / 2) / (n sin(x / 2))` (`diric`).
pub fn diric(x: f64, n: usize) -> f64 {
    let n = n.max(1) as f64;
    let s = (x / 2.0).sin();
    if s.abs() < 1e-12 {
        // limit: ±1 depending on the period
        let k = ((x / (2.0 * PI)).round()) as i64;
        if n as i64 % 2 == 1 || k % 2 == 0 { 1.0 } else { -1.0 }
    } else {
        (n * x / 2.0).sin() / (n * s)
    }
}

/// Gaussian-modulated sinusoidal pulse (`gauspuls`) at times `t` (s): centre frequency `fc`,
/// fractional bandwidth `bw` at `bwr` dB (e.g. 0.5 at −6 dB).
pub fn gauspuls(t: &[f64], fc: f64, bw: f64, bwr_db: f64) -> Vec<f64> {
    let r = 10f64.powf(bwr_db / 20.0);
    let a = -(PI * fc * bw).powi(2) / (4.0 * r.ln());
    t.iter().map(|&ti| (-a * ti * ti).exp() * (2.0 * PI * fc * ti).cos()).collect()
}

/// Gaussian monopulse (`gmonopuls`) with centre frequency `fc`.
pub fn gmonopuls(t: &[f64], fc: f64) -> Vec<f64> {
    t.iter().map(|&ti| 2.0 * std::f64::consts::E.sqrt() * fc * ti * (-2.0 * (PI * fc * ti).powi(2)).exp()).collect()
}

/// Rectangular pulse of width `w` centred at zero (`rectpuls`).
pub fn rectpuls(t: &[f64], w: f64) -> Vec<f64> {
    t.iter().map(|&ti| if ti >= -w / 2.0 && ti < w / 2.0 { 1.0 } else { 0.0 }).collect()
}

/// Triangular pulse of width `w` and skew `s` (−1..1) centred at zero (`tripuls`).
pub fn tripuls(t: &[f64], w: f64, skew: f64) -> Vec<f64> {
    let s = skew.clamp(-1.0, 1.0);
    let peak = s * w / 2.0;
    t.iter()
        .map(|&ti| {
            if ti < -w / 2.0 || ti > w / 2.0 {
                0.0
            } else if ti <= peak {
                (ti + w / 2.0) / (peak + w / 2.0).max(1e-12)
            } else {
                (w / 2.0 - ti) / (w / 2.0 - peak).max(1e-12)
            }
        })
        .collect()
}

#[derive(Debug, Clone, Copy, PartialEq)]
pub enum PulseShape {
    Rect { width: f64 },
    Tri { width: f64, skew: f64 },
    Gauss { fc: f64, bw: f64 },
    Sinc { bandwidth: f64 },
}

/// Pulse train (`pulstran`): the pulse shape repeated at the delays `d` with optional gains.
pub fn pulstran(t: &[f64], delays: &[f64], gains: Option<&[f64]>, shape: PulseShape) -> Vec<f64> {
    let mut out = vec![0.0; t.len()];
    for (i, d) in delays.iter().enumerate() {
        let g = gains.and_then(|v| v.get(i).copied()).unwrap_or(1.0);
        let shifted: Vec<f64> = t.iter().map(|ti| ti - d).collect();
        let pulse = match shape {
            PulseShape::Rect { width } => rectpuls(&shifted, width),
            PulseShape::Tri { width, skew } => tripuls(&shifted, width, skew),
            PulseShape::Gauss { fc, bw } => gauspuls(&shifted, fc, bw, -6.0),
            PulseShape::Sinc { bandwidth } => shifted.iter().map(|x| crate::sinc(bandwidth * x)).collect(),
        };
        for (o, p) in out.iter_mut().zip(&pulse) {
            *o += g * p;
        }
    }
    out
}

/// Voltage-controlled oscillator (`vco`): the input (−1..1) sweeps the frequency between
/// `f_min` and `f_max` Hz; returns a unit-amplitude cosine.
pub fn vco(x: &[f64], f_min: f64, f_max: f64, fs: f64) -> Vec<f64> {
    let mut phase: f64 = 0.0;
    x.iter()
        .map(|&v| {
            let f = f_min + (v.clamp(-1.0, 1.0) + 1.0) / 2.0 * (f_max - f_min);
            let y = phase.cos();
            phase += 2.0 * PI * f / fs;
            y
        })
        .collect()
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum NoiseColor {
    White,
    Pink,
    Brown,
    Blue,
    Violet,
}

impl NoiseColor {
    pub fn parse(s: &str) -> Option<NoiseColor> {
        match s.trim().to_ascii_lowercase().as_str() {
            "white" => Some(NoiseColor::White),
            "pink" | "1/f" => Some(NoiseColor::Pink),
            "brown" | "brownian" | "red" => Some(NoiseColor::Brown),
            "blue" | "azure" => Some(NoiseColor::Blue),
            "violet" | "purple" => Some(NoiseColor::Violet),
            _ => None,
        }
    }
}

/// Coloured Gaussian noise of unit variance by spectral shaping of white noise (`f^-1`, `f^-2`,
/// `f^+1`, `f^+2` power spectra for pink, brown, blue, violet).
pub fn colored_noise(n: usize, color: NoiseColor, seed: u64) -> Vec<f64> {
    let mut state = seed.wrapping_mul(6364136223846793005).wrapping_add(1442695040888963407) | 1;
    let mut normal = || {
        let mut s = 0.0;
        for _ in 0..12 {
            state = state.wrapping_mul(6364136223846793005).wrapping_add(1442695040888963407);
            s += (state >> 11) as f64 / (1u64 << 53) as f64;
        }
        s - 6.0
    };
    let white: Vec<f64> = (0..n).map(|_| normal()).collect();
    if color == NoiseColor::White || n < 4 {
        return white;
    }
    let exponent = match color {
        NoiseColor::Pink => -0.5,
        NoiseColor::Brown => -1.0,
        NoiseColor::Blue => 0.5,
        NoiseColor::Violet => 1.0,
        NoiseColor::White => 0.0,
    };
    let mut spec = rfft(&white);
    for (k, c) in spec.iter_mut().enumerate() {
        let f = if k == 0 { 0.5 } else { k as f64 };
        *c *= f.powf(exponent);
    }
    spec[0] = crate::Complex64::new(0.0, 0.0);
    let mut y = irfft(&spec, n);
    let m = crate::stats::mean(&y);
    let s = crate::stats::std(&y, 0).max(1e-300);
    y.iter_mut().for_each(|v| *v = (*v - m) / s);
    y
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum Modulation {
    /// Double-sideband with carrier (`'am'`).
    Am,
    /// Double-sideband suppressed carrier (`'amdsb-sc'`).
    AmSc,
    /// Single sideband (upper) via the Hilbert transform (`'amssb'`).
    Ssb,
    Fm,
    Pm,
}

impl Modulation {
    pub fn parse(s: &str) -> Option<Modulation> {
        match s.trim().to_ascii_lowercase().as_str() {
            "am" | "amdsb-tc" | "amdsb_tc" => Some(Modulation::Am),
            "amdsb-sc" | "amdsb_sc" | "dsb-sc" | "dsb" => Some(Modulation::AmSc),
            "amssb" | "ssb" => Some(Modulation::Ssb),
            "fm" => Some(Modulation::Fm),
            "pm" => Some(Modulation::Pm),
            _ => None,
        }
    }
}

/// Modulates a message onto a carrier `fc` (`modulate`): `opt` is the AM carrier offset, the FM
/// frequency deviation constant (Hz per unit) or the PM phase deviation (rad per unit).
pub fn modulate(x: &[f64], fc: f64, fs: f64, method: Modulation, opt: f64) -> Vec<f64> {
    let n = x.len();
    let t = |i: usize| i as f64 / fs;
    match method {
        Modulation::Am => x.iter().enumerate().map(|(i, v)| (v + opt) * (2.0 * PI * fc * t(i)).cos()).collect(),
        Modulation::AmSc => x.iter().enumerate().map(|(i, v)| v * (2.0 * PI * fc * t(i)).cos()).collect(),
        Modulation::Ssb => {
            let a = analytic_signal(x);
            (0..n).map(|i| x[i] * (2.0 * PI * fc * t(i)).cos() - a[i].im * (2.0 * PI * fc * t(i)).sin()).collect()
        }
        Modulation::Fm => {
            let mut phase: f64 = 0.0;
            x.iter()
                .enumerate()
                .map(|(i, v)| {
                    let y = (2.0 * PI * fc * t(i) + phase).cos();
                    phase += 2.0 * PI * opt * v / fs;
                    y
                })
                .collect()
        }
        Modulation::Pm => x.iter().enumerate().map(|(i, v)| (2.0 * PI * fc * t(i) + opt * v).cos()).collect(),
    }
}

/// Demodulates a carrier (`demod`): AM by the envelope (minus the carrier offset), DSB-SC and SSB
/// coherently with a low-pass at `fc`, FM by the instantaneous frequency, PM by the phase.
pub fn demodulate(y: &[f64], fc: f64, fs: f64, method: Modulation, opt: f64) -> DspResult<Vec<f64>> {
    let n = y.len();
    if n < 8 {
        return Err(DspError::TooShort { needed: 8, got: n });
    }
    let t = |i: usize| i as f64 / fs;
    let lowpass = |v: Vec<f64>| -> DspResult<Vec<f64>> {
        let cutoff = (fc * 0.8).min(0.45 * fs);
        let sos = design(FilterKind::Lowpass, IirDesign::Butterworth, 4, &[cutoff], fs)?;
        sosfiltfilt(&sos, &v)
    };
    match method {
        Modulation::Am => {
            let env: Vec<f64> = analytic_signal(y).iter().map(|c| c.norm()).collect();
            Ok(env.iter().map(|e| e - opt).collect())
        }
        Modulation::AmSc | Modulation::Ssb => {
            let prod: Vec<f64> = (0..n).map(|i| 2.0 * y[i] * (2.0 * PI * fc * t(i)).cos()).collect();
            lowpass(prod)
        }
        Modulation::Fm => {
            let (_, ifreq) = instantaneous_phase_frequency(y, fs);
            Ok(ifreq.iter().map(|f| (f - fc) / opt.max(1e-12)).collect())
        }
        Modulation::Pm => {
            let (phase, _) = instantaneous_phase_frequency(y, fs);
            Ok((0..n).map(|i| (phase[i] - 2.0 * PI * fc * t(i)) / opt.max(1e-12)).collect())
        }
    }
}

// ---------------------------------------------------------------------------------------------
// multirate

/// Decimation by an integer factor with an anti-aliasing filter (MATLAB `decimate`): a Chebyshev
/// type I low-pass of order 8 at 0.8·fs/(2r) applied forwards and backwards, or a 30-tap FIR.
pub fn decimate(x: &[f64], r: usize, fir: bool, fs: f64) -> DspResult<Vec<f64>> {
    if r == 0 {
        return Err(DspError::InvalidArgument("the decimation factor must be ≥ 1".into()));
    }
    if r == 1 {
        return Ok(x.to_vec());
    }
    let cutoff = 0.8 * fs / (2.0 * r as f64);
    let filtered = if fir {
        let h = crate::fir::firwin(31, FilterKind::Lowpass, &[cutoff], crate::fir::Window::Hamming, fs)?;
        crate::fir::filter_zero_phase_fir(&h, x)?
    } else {
        let sos = design(FilterKind::Lowpass, IirDesign::Chebyshev1 { ripple_db: 0.05 }, 8, &[cutoff], fs)?;
        sosfiltfilt(&sos, x)?
    };
    Ok(filtered.iter().step_by(r).copied().collect())
}

/// Interpolation by an integer factor (MATLAB `interp`): zero insertion followed by a band-limited
/// interpolation FIR (`intfilt`) with cutoff `alpha`.
pub fn interp(x: &[f64], l: usize, alpha: f64) -> DspResult<Vec<f64>> {
    if l == 0 {
        return Err(DspError::InvalidArgument("the interpolation factor must be ≥ 1".into()));
    }
    if l == 1 {
        return Ok(x.to_vec());
    }
    let h = crate::sysid::intfilt(l, 4, alpha)?;
    let up = upsample(x, l, 0);
    let y = crate::fir::lfilter_fir(&h, &up);
    // compensate the filter delay
    let delay = h.len() / 2;
    let mut out = vec![0.0; x.len() * l];
    for i in 0..out.len() {
        if i + delay < y.len() {
            out[i] = y[i + delay];
        }
    }
    Ok(out)
}

/// Zero insertion (`upsample`): `n − 1` zeros after every sample, starting at `phase`.
pub fn upsample(x: &[f64], n: usize, phase: usize) -> Vec<f64> {
    let n = n.max(1);
    let mut out = vec![0.0; x.len() * n];
    for (i, v) in x.iter().enumerate() {
        out[i * n + phase.min(n - 1)] = *v;
    }
    out
}

/// Sample picking without filtering (`downsample`): every `n`-th sample starting at `phase`.
pub fn downsample(x: &[f64], n: usize, phase: usize) -> Vec<f64> {
    let n = n.max(1);
    x.iter().skip(phase.min(n - 1)).step_by(n).copied().collect()
}

// ---------------------------------------------------------------------------------------------
// DSP System Toolbox style multirate blocks: CIC, multistage decimation, Farrow delay, NCO

/// Cascaded integrator–comb decimator (DSP System Toolbox `dsp.CICDecimator`): `sections`
/// integrators at the input rate, decimation by `r`, then `sections` combs with differential
/// delay `m`. The gain (R·M)^N is normalised away so that a constant input stays constant.
pub fn cic_decimate(x: &[f64], r: usize, m: usize, sections: usize) -> DspResult<Vec<f64>> {
    if r == 0 || m == 0 || sections == 0 {
        return Err(DspError::InvalidArgument("CIC needs rate ≥ 1, differential delay ≥ 1 and at least one section".into()));
    }
    // integrators (running at the input rate)
    let mut y: Vec<f64> = x.to_vec();
    for _ in 0..sections {
        let mut acc = 0.0;
        for v in y.iter_mut() {
            acc += *v;
            *v = acc;
        }
    }
    // decimate
    let mut z: Vec<f64> = y.iter().step_by(r).copied().collect();
    // combs (running at the low rate)
    for _ in 0..sections {
        let mut delayed = vec![0.0; m];
        let mut pos = 0;
        for v in z.iter_mut() {
            let out = *v - delayed[pos];
            delayed[pos] = *v;
            pos = (pos + 1) % m;
            *v = out;
        }
    }
    let gain = ((r * m) as f64).powi(sections as i32);
    z.iter_mut().for_each(|v| *v /= gain);
    Ok(z)
}

/// Magnitude response of a CIC decimator at frequency `f_hz` (input rate `fs`), in dB relative to DC.
pub fn cic_response_db(f_hz: f64, fs: f64, r: usize, m: usize, sections: usize) -> f64 {
    let w = std::f64::consts::PI * f_hz / fs;
    let rm = (r * m) as f64;
    let mag = if w.abs() < 1e-12 { 1.0 } else { ((rm * w).sin() / (rm * w.sin())).abs() };
    20.0 * mag.powi(sections as i32).max(1e-300).log10()
}

/// Factorises a decimation factor into stages, largest first (multistage decimator design rule of
/// thumb: biggest reduction first keeps the later filters short).
pub fn decimation_stages(factor: usize) -> Vec<usize> {
    let mut remaining = factor.max(1);
    let mut stages = Vec::new();
    let mut p = 2;
    while remaining > 1 {
        while remaining % p == 0 {
            stages.push(p);
            remaining /= p;
        }
        p += 1;
        if p * p > remaining && remaining > 1 {
            stages.push(remaining);
            break;
        }
    }
    stages.sort_unstable_by(|a, b| b.cmp(a));
    stages
}

/// Multistage decimation (`designMultistageDecimator` + `dsp.FIRDecimator` chain): the factor is
/// split into prime stages, each with its own anti-alias FIR, which needs far fewer taps than a
/// single-stage filter at the full rate. Returns the output and the stage factors used.
pub fn multistage_decimate(x: &[f64], factor: usize, fs: f64) -> DspResult<(Vec<f64>, Vec<usize>)> {
    let stages = decimation_stages(factor);
    let mut y = x.to_vec();
    let mut rate = fs;
    for &r in &stages {
        y = decimate(&y, r, true, rate)?;
        rate /= r as f64;
    }
    Ok((y, stages))
}

/// Fractional delay with a third-order Lagrange interpolator in Farrow form
/// (`dsp.VariableFractionalDelay`): `delay` in samples, any non-negative real value. The integer
/// part is a plain shift; the fractional part μ ∈ [0, 1) is applied with the four Farrow
/// polynomial branches evaluated at μ by Horner's rule.
pub fn farrow_fractional_delay(x: &[f64], delay: f64) -> DspResult<Vec<f64>> {
    if !(delay >= 0.0) || !delay.is_finite() {
        return Err(DspError::InvalidArgument("the delay must be a finite number of samples ≥ 0".into()));
    }
    let int_part = delay.floor() as usize;
    let mu = delay - delay.floor();
    // third-order Lagrange coefficients for a delay of (1 + μ) samples around the centre tap
    let d = mu + 1.0;
    let c0 = -(d - 1.0) * (d - 2.0) * (d - 3.0) / 6.0;
    let c1 = d * (d - 2.0) * (d - 3.0) / 2.0;
    let c2 = -d * (d - 1.0) * (d - 3.0) / 2.0;
    let c3 = d * (d - 1.0) * (d - 2.0) / 6.0;
    let n = x.len();
    let mut out = vec![0.0; n];
    for i in 0..n {
        // output i uses inputs i − int_part + 1 … i − int_part − 2 (one sample of look-ahead)
        let base = i as isize - int_part as isize;
        let tap = |k: isize| -> f64 {
            let idx = base + 1 - k;
            if idx >= 0 && (idx as usize) < n { x[idx as usize] } else { 0.0 }
        };
        out[i] = c0 * tap(0) + c1 * tap(1) + c2 * tap(2) + c3 * tap(3);
    }
    Ok(out)
}

/// Numerically controlled oscillator (`dsp.NCO`): a phase accumulator with `accumulator_bits`
/// bits advanced by the integer increment nearest to `f_hz`, optionally quantised to
/// `phase_bits` before the sine lookup and dithered. Returns the sine and the actual frequency.
pub fn nco(n: usize, fs: f64, f_hz: f64, phase_offset_rad: f64, accumulator_bits: u32, phase_bits: u32, dither: bool, seed: u64) -> (Vec<f64>, f64) {
    let acc_bits = accumulator_bits.clamp(2, 62);
    let modulus = 1u64 << acc_bits;
    let increment = ((f_hz / fs) * modulus as f64).round().rem_euclid(modulus as f64) as u64;
    let actual_hz = increment as f64 / modulus as f64 * fs;
    let offset = ((phase_offset_rad / (2.0 * std::f64::consts::PI)) * modulus as f64).round().rem_euclid(modulus as f64) as u64;
    let phase_bits = phase_bits.clamp(1, acc_bits);
    let drop = acc_bits - phase_bits;
    let mut rng = seed.wrapping_mul(0x9E37_79B9_7F4A_7C15) | 1;
    let mut acc: u64 = 0;
    let mut out = Vec::with_capacity(n);
    for _ in 0..n {
        let mut phase = (acc + offset) % modulus;
        if dither && drop > 0 {
            rng ^= rng << 13;
            rng ^= rng >> 7;
            rng ^= rng << 17;
            phase = (phase + (rng & ((1u64 << drop) - 1))) % modulus;
        }
        let quantised = phase >> drop;
        let angle = 2.0 * std::f64::consts::PI * quantised as f64 / (1u64 << phase_bits) as f64;
        out.push(angle.sin());
        acc = (acc + increment) % modulus;
    }
    (out, actual_hz)
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn pulses_and_dirichlet() {
        assert!((diric(0.0, 5) - 1.0).abs() < 1e-12);
        assert!((diric(2.0 * PI, 6) + 1.0).abs() < 1e-12);
        let t: Vec<f64> = (-50..=50).map(|i| i as f64 * 0.01).collect();
        let g = gauspuls(&t, 10.0, 0.5, -6.0);
        assert!((g[50] - 1.0).abs() < 1e-12 && g[0].abs() < 1e-3);
        let r = rectpuls(&t, 0.2);
        assert_eq!(r.iter().filter(|v| **v == 1.0).count(), 20);
        let tr = tripuls(&t, 0.4, 0.0);
        assert!((tr[50] - 1.0).abs() < 1e-12 && (tr[40] - 0.5).abs() < 1e-9);
        let train = pulstran(&t, &[-0.3, 0.0, 0.3], None, PulseShape::Rect { width: 0.1 });
        assert_eq!(train.iter().filter(|v| **v == 1.0).count(), 30);
        let m = gmonopuls(&t, 5.0);
        assert!(m[50].abs() < 1e-12 && m[60] > 0.0 && m[40] < 0.0);
    }

    #[test]
    fn modulation_round_trips() {
        let fs = 8000.0;
        let msg: Vec<f64> = (0..8000).map(|i| (2.0 * PI * 5.0 * i as f64 / fs).sin()).collect();
        let fm = modulate(&msg, 1000.0, fs, Modulation::Fm, 200.0);
        let back = demodulate(&fm, 1000.0, fs, Modulation::Fm, 200.0).unwrap();
        let err = msg[200..7800].iter().zip(&back[200..7800]).map(|(a, b)| (a - b).abs()).fold(0.0, f64::max);
        assert!(err < 0.05, "fm {err}");
        let am = modulate(&msg, 1000.0, fs, Modulation::Am, 1.5);
        let back = demodulate(&am, 1000.0, fs, Modulation::Am, 1.5).unwrap();
        let err = msg[200..7800].iter().zip(&back[200..7800]).map(|(a, b)| (a - b).abs()).fold(0.0, f64::max);
        assert!(err < 0.05, "am {err}");
        let sc = modulate(&msg, 1000.0, fs, Modulation::AmSc, 0.0);
        let back = demodulate(&sc, 1000.0, fs, Modulation::AmSc, 0.0).unwrap();
        let err = msg[400..7600].iter().zip(&back[400..7600]).map(|(a, b)| (a - b).abs()).fold(0.0, f64::max);
        assert!(err < 0.05, "dsb-sc {err}");
        let pm = modulate(&msg, 1000.0, fs, Modulation::Pm, 0.8);
        let back = demodulate(&pm, 1000.0, fs, Modulation::Pm, 0.8).unwrap();
        let err = msg[200..7800].iter().zip(&back[200..7800]).map(|(a, b)| (a - b).abs()).fold(0.0, f64::max);
        assert!(err < 0.05, "pm {err}");
        let v = vco(&msg, 100.0, 300.0, fs);
        assert!(v.iter().all(|y| y.abs() <= 1.0));
        let pink = colored_noise(4096, NoiseColor::Pink, 3);
        assert!((crate::stats::std(&pink, 0) - 1.0).abs() < 1e-9);
    }

    #[test]
    fn multirate() {
        let fs = 1000.0;
        let x: Vec<f64> = (0..2000).map(|i| (2.0 * PI * 20.0 * i as f64 / fs).sin()).collect();
        let d = decimate(&x, 4, false, fs).unwrap();
        assert_eq!(d.len(), 500);
        let expected: Vec<f64> = (0..500).map(|i| (2.0 * PI * 20.0 * (4 * i) as f64 / fs).sin()).collect();
        let err = d[20..480].iter().zip(&expected[20..480]).map(|(a, b)| (a - b).abs()).fold(0.0, f64::max);
        assert!(err < 0.02, "decimate {err}");
        let dfir = decimate(&x, 4, true, fs).unwrap();
        assert_eq!(dfir.len(), 500);
        let up = interp(&d, 4, 0.5).unwrap();
        assert_eq!(up.len(), 2000);
        let err = up[100..1900].iter().zip(&x[100..1900]).map(|(a, b)| (a - b).abs()).fold(0.0, f64::max);
        assert!(err < 0.05, "interp {err}");
        assert_eq!(upsample(&[1.0, 2.0], 3, 1), vec![0.0, 1.0, 0.0, 0.0, 2.0, 0.0]);
        assert_eq!(downsample(&[1.0, 2.0, 3.0, 4.0, 5.0], 2, 1), vec![2.0, 4.0]);
    }

    #[test]
    fn cic_multistage_farrow_and_nco() {
        let x: Vec<f64> = vec![1.0; 400];
        let y = cic_decimate(&x, 8, 1, 3).unwrap();
        assert_eq!(y.len(), 50);
        assert!((y[49] - 1.0).abs() < 1e-9, "CIC steady state {}", y[49]);
        assert!(cic_response_db(0.0, 1000.0, 8, 1, 3).abs() < 1e-9);
        assert!(cic_response_db(125.0, 1000.0, 8, 1, 3) < -60.0, "first null");
        assert_eq!(decimation_stages(12), vec![3, 2, 2]);
        assert_eq!(decimation_stages(7), vec![7]);
        let fs = 1000.0;
        let tone: Vec<f64> = (0..4000).map(|i| (2.0 * std::f64::consts::PI * 5.0 * i as f64 / fs).sin()).collect();
        let (y, stages) = multistage_decimate(&tone, 20, fs).unwrap();
        assert_eq!(stages, vec![5, 2, 2]);
        assert_eq!(y.len(), 200);
        let expect: Vec<f64> = (0..200).map(|i| (2.0 * std::f64::consts::PI * 5.0 * i as f64 / 50.0).sin()).collect();
        let err = y[20..180].iter().zip(&expect[20..180]).map(|(a, b)| (a - b).abs()).fold(0.0, f64::max);
        assert!(err < 0.02, "multistage error {err}");
        let ramp: Vec<f64> = (0..50).map(|i| i as f64).collect();
        let d = farrow_fractional_delay(&ramp, 2.25).unwrap();
        assert!((d[20] - 17.75).abs() < 1e-9, "fractional delay of a ramp {}", d[20]);
        let (s, actual) = nco(1000, 1000.0, 50.0, 0.0, 32, 16, false, 1);
        assert!((actual - 50.0).abs() < 1e-6);
        assert!((s[5] - (2.0 * std::f64::consts::PI * 50.0 * 5.0 / 1000.0).sin()).abs() < 1e-3);
    }
}
