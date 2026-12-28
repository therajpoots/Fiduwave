//! Transforms: FFT spectra (magnitude/phase), DCT, Hilbert/analytic signal, cepstrum,
//! z-transform evaluation, transfer functions, pole–zero analysis and polynomial roots.

use crate::fir::{Window, window_periodic};
use crate::iir::Sos;
use crate::spectral::{irfft, rfft, rfftfreq};
use crate::{Complex64, DspError, DspResult};
use serde::{Deserialize, Serialize};
use std::f64::consts::PI;

/// Full complex FFT spectrum of a real signal (one-sided): frequency, magnitude, phase (rad), power.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize, Default)]
pub struct FftSpectrum {
    pub freqs_hz: Vec<f64>,
    pub magnitude: Vec<f64>,
    pub phase_rad: Vec<f64>,
    pub phase_unwrapped_rad: Vec<f64>,
    pub power: Vec<f64>,
    pub n: usize,
}

/// One-sided FFT of `x` with an optional window; magnitude is scaled so that a sinusoid of
/// amplitude A shows a peak of height A (amplitude spectrum).
pub fn fft_spectrum(x: &[f64], fs: f64, window: Option<Window>, nfft: Option<usize>) -> DspResult<FftSpectrum> {
    if x.len() < 2 {
        return Err(DspError::TooShort { needed: 2, got: x.len() });
    }
    let n = x.len();
    let nfft = nfft.unwrap_or(n).max(n);
    let win = window.map(|w| window_periodic(w, n)).unwrap_or_else(|| vec![1.0; n]);
    let wsum: f64 = win.iter().sum();
    let mut buf: Vec<f64> = x.iter().zip(&win).map(|(a, w)| a * w).collect();
    buf.resize(nfft, 0.0);
    let spec = rfft(&buf);
    let freqs = rfftfreq(nfft, fs);
    let mut magnitude = Vec::with_capacity(spec.len());
    let mut phase = Vec::with_capacity(spec.len());
    let mut power = Vec::with_capacity(spec.len());
    for (k, c) in spec.iter().enumerate() {
        let mut m = 2.0 * c.norm() / wsum;
        if k == 0 || (nfft % 2 == 0 && k == spec.len() - 1) {
            m /= 2.0;
        }
        magnitude.push(m);
        phase.push(c.arg());
        power.push(m * m / 2.0);
    }
    Ok(FftSpectrum { freqs_hz: freqs, phase_unwrapped_rad: unwrap_phase(&phase), magnitude, phase_rad: phase, power, n })
}

/// Unwrap a phase sequence (NumPy `unwrap`).
pub fn unwrap_phase(p: &[f64]) -> Vec<f64> {
    let mut out = Vec::with_capacity(p.len());
    let mut offset = 0.0;
    for (i, &v) in p.iter().enumerate() {
        if i > 0 {
            let d = v - p[i - 1];
            if d > PI {
                offset -= 2.0 * PI;
            } else if d < -PI {
                offset += 2.0 * PI;
            }
        }
        out.push(v + offset);
    }
    out
}

/// DCT-II with orthonormal scaling (SciPy `dct(x, type=2, norm='ortho')`), computed through one
/// FFT of the same length (Makhoul 1980): `v = [x0, x2, x4, …, x5, x3, x1]`, `V = FFT(v)`,
/// `C_k = Re(V_k e^{-iπk/2n})`, so a one-hour recording costs milliseconds instead of hours.
pub fn dct2(x: &[f64]) -> Vec<f64> {
    let n = x.len();
    if n == 0 {
        return Vec::new();
    }
    let mut v: Vec<Complex64> = vec![Complex64::new(0.0, 0.0); n];
    for i in 0..n {
        let dst = if i % 2 == 0 { i / 2 } else { n - 1 - i / 2 };
        v[dst] = Complex64::new(x[i], 0.0);
    }
    let mut planner = rustfft::FftPlanner::<f64>::new();
    planner.plan_fft_forward(n).process(&mut v);
    (0..n)
        .map(|k| {
            let twiddle = Complex64::from_polar(1.0, -PI * k as f64 / (2.0 * n as f64));
            let s = (v[k] * twiddle).re;
            let scale = if k == 0 { (1.0 / n as f64).sqrt() } else { (2.0 / n as f64).sqrt() };
            s * scale
        })
        .collect()
}

/// Inverse of `dct2` (DCT-III, orthonormal), through one inverse FFT of the same length.
pub fn idct2(c: &[f64]) -> Vec<f64> {
    let n = c.len();
    if n == 0 {
        return Vec::new();
    }
    // unnormalised half-coefficients s_k = C_k / 2, with s_n = 0
    let s = |k: usize| -> f64 {
        if k >= n {
            0.0
        } else if k == 0 {
            c[0] / (1.0 / n as f64).sqrt()
        } else {
            c[k] / (2.0 / n as f64).sqrt()
        }
    };
    let mut v: Vec<Complex64> = (0..n)
        .map(|k| {
            let w = Complex64::new(s(k), -s(n - k));
            w * Complex64::from_polar(1.0, PI * k as f64 / (2.0 * n as f64))
        })
        .collect();
    let mut planner = rustfft::FftPlanner::<f64>::new();
    planner.plan_fft_inverse(n).process(&mut v);
    let mut x = vec![0.0; n];
    for i in 0..n {
        let src = if i % 2 == 0 { i / 2 } else { n - 1 - i / 2 };
        x[i] = v[src].re / n as f64;
    }
    x
}

#[cfg(test)]
fn dct2_direct(x: &[f64]) -> Vec<f64> {
    let n = x.len();
    (0..n)
        .map(|k| {
            let s: f64 = x.iter().enumerate().map(|(i, v)| v * (PI * (i as f64 + 0.5) * k as f64 / n as f64).cos()).sum();
            s * if k == 0 { (1.0 / n as f64).sqrt() } else { (2.0 / n as f64).sqrt() }
        })
        .collect()
}

/// Analytic signal via the FFT (SciPy `hilbert`).
pub fn analytic_signal(x: &[f64]) -> Vec<Complex64> {
    let n = x.len();
    if n == 0 {
        return Vec::new();
    }
    let mut planner = rustfft::FftPlanner::<f64>::new();
    let fft = planner.plan_fft_forward(n);
    let mut buf: Vec<Complex64> = x.iter().map(|&v| Complex64::new(v, 0.0)).collect();
    fft.process(&mut buf);
    let half = n / 2;
    for (k, c) in buf.iter_mut().enumerate() {
        let h = if k == 0 || (n % 2 == 0 && k == half) {
            1.0
        } else if k < half || (n % 2 == 1 && k <= half) {
            2.0
        } else {
            0.0
        };
        *c *= h;
    }
    let ifft = planner.plan_fft_inverse(n);
    ifft.process(&mut buf);
    buf.iter().map(|c| c / n as f64).collect()
}

/// Hilbert envelope |analytic signal|.
pub fn envelope(x: &[f64]) -> Vec<f64> {
    analytic_signal(x).iter().map(|c| c.norm()).collect()
}

/// Instantaneous phase (unwrapped) and frequency in Hz.
pub fn instantaneous_phase_frequency(x: &[f64], fs: f64) -> (Vec<f64>, Vec<f64>) {
    phase_frequency_of_analytic(&analytic_signal(x), fs)
}

/// Unwrapped phase and instantaneous frequency (Hz) of an analytic signal already computed.
pub fn phase_frequency_of_analytic(a: &[Complex64], fs: f64) -> (Vec<f64>, Vec<f64>) {
    let phase: Vec<f64> = a.iter().map(|c| c.arg()).collect();
    let unwrapped = unwrap_phase(&phase);
    let mut freq = Vec::with_capacity(a.len());
    for i in 0..unwrapped.len() {
        let d = if i == 0 { if unwrapped.len() > 1 { unwrapped[1] - unwrapped[0] } else { 0.0 } } else { unwrapped[i] - unwrapped[i - 1] };
        freq.push(d * fs / (2.0 * PI));
    }
    (unwrapped, freq)
}

/// Real cepstrum: IFFT(log|FFT(x)|).
pub fn real_cepstrum(x: &[f64]) -> Vec<f64> {
    let n = x.len();
    if n == 0 {
        return Vec::new();
    }
    let spec = rfft(x);
    let logmag: Vec<Complex64> = spec.iter().map(|c| Complex64::new(c.norm().max(1e-300).ln(), 0.0)).collect();
    irfft(&logmag, n)
}

/// Evaluate a rational transfer function `B(z)/A(z)` (coefficients in z^-1) at complex `z` values.
pub fn eval_tf(b: &[f64], a: &[f64], z: &[Complex64]) -> Vec<Complex64> {
    z.iter()
        .map(|&zz| {
            let zinv = Complex64::new(1.0, 0.0) / zz;
            let num = b.iter().fold((Complex64::new(0.0, 0.0), Complex64::new(1.0, 0.0)), |(acc, p), &c| (acc + p * c, p * zinv)).0;
            let den = a.iter().fold((Complex64::new(0.0, 0.0), Complex64::new(1.0, 0.0)), |(acc, p), &c| (acc + p * c, p * zinv)).0;
            num / den
        })
        .collect()
}

/// Frequency response of `B(z)/A(z)` at frequencies in Hz.
pub fn freqz_ba(b: &[f64], a: &[f64], freqs_hz: &[f64], fs: f64) -> Vec<Complex64> {
    let z: Vec<Complex64> = freqs_hz.iter().map(|f| Complex64::new(0.0, 2.0 * PI * f / fs).exp()).collect();
    eval_tf(b, a, &z)
}

/// Group delay in samples of a cascade: the sum over its sections.
pub fn group_delay(sos: &Sos, freqs_hz: &[f64], fs: f64) -> Vec<f64> {
    let mut total = vec![0.0; freqs_hz.len()];
    for s in &sos.sections {
        // zero coefficients at the end change nothing
        let trim = |v: &[f64]| v[..v.iter().rposition(|x| *x != 0.0).map_or(1, |i| i + 1)].to_vec();
        for (sum, d) in total.iter_mut().zip(group_delay_ba(&trim(&s[..3]), &trim(&s[3..]), freqs_hz, fs)) {
            *sum += d;
        }
    }
    total
}

/// Roots of a real polynomial with coefficients in descending powers (`roots`): the eigenvalues of
/// the balanced companion matrix. Complex roots are exact conjugate pairs.
pub fn polynomial_roots(coeffs: &[f64]) -> Vec<Complex64> {
    let mut c: Vec<f64> = coeffs.iter().copied().skip_while(|v| *v == 0.0).collect();
    if c.len() < 2 {
        return Vec::new();
    }
    // trailing zeros are roots at the origin
    let mut at_origin = 0;
    while c.len() > 1 && *c.last().unwrap() == 0.0 {
        c.pop();
        at_origin += 1;
    }
    let n = c.len() - 1;
    let a: Vec<f64> = c[1..].iter().map(|v| v / c[0]).collect();
    let mut roots = match n {
        0 => Vec::new(),
        1 => vec![Complex64::new(-a[0], 0.0)],
        2 => {
            // the stable quadratic formula keeps double roots exact
            let half = -a[0] / 2.0;
            let disc = half * half - a[1];
            if disc < 0.0 {
                let im = (-disc).sqrt();
                vec![Complex64::new(half, im), Complex64::new(half, -im)]
            } else {
                let big = half + if half >= 0.0 { disc.sqrt() } else { -disc.sqrt() };
                let small = if big != 0.0 { a[1] / big } else { 0.0 };
                vec![Complex64::new(big, 0.0), Complex64::new(small, 0.0)]
            }
        }
        _ => {
            let mut m = crate::linalg::Mat::zeros(n, n);
            for (j, v) in a.iter().enumerate() {
                m.set(0, j, -v);
            }
            for i in 1..n {
                m.set(i, i - 1, 1.0);
            }
            crate::matrix::eigenvalues(&m).unwrap_or_default()
        }
    };
    roots.extend(std::iter::repeat_n(Complex64::new(0.0, 0.0), at_origin));
    roots
}

/// Group delay in samples of `B(z)/A(z)` (coefficients in z^-1), without differentiating a phase:
/// the ratio of the ramped to the plain polynomial of `b * reverse(a)` (Smith; MATLAB `grpdelay`).
pub fn group_delay_ba(b: &[f64], a: &[f64], freqs_hz: &[f64], fs: f64) -> Vec<f64> {
    let reversed: Vec<f64> = a.iter().rev().copied().collect();
    let c = convolve(b, &reversed);
    let largest = c.iter().map(|v| v.abs()).sum::<f64>();
    freqs_hz
        .iter()
        .map(|f| {
            let w = 2.0 * PI * f / fs;
            let (mut plain, mut ramp) = (Complex64::new(0.0, 0.0), Complex64::new(0.0, 0.0));
            for (k, v) in c.iter().enumerate() {
                let e = Complex64::from_polar(*v, -w * k as f64);
                plain += e;
                ramp += e * k as f64;
            }
            // a zero on the unit circle has no group delay; MATLAB reports 0 there too
            if plain.norm() <= 1e-12 * largest { 0.0 } else { (ramp / plain).re - (a.len() as f64 - 1.0) }
        })
        .collect()
}

/// Zeros and poles of a cascade of second-order sections (z-plane).
pub fn sos_zeros_poles(sos: &Sos) -> (Vec<Complex64>, Vec<Complex64>) {
    let mut zeros = Vec::new();
    let mut poles = Vec::new();
    for s in &sos.sections {
        zeros.extend(polynomial_roots(&[s[0], s[1], s[2]]));
        poles.extend(polynomial_roots(&[s[3], s[4], s[5]]));
    }
    (zeros, poles)
}

/// Multiply all sections into one numerator/denominator pair (for display and export; not for filtering).
pub fn sos_to_ba(sos: &Sos) -> (Vec<f64>, Vec<f64>) {
    let mut b = vec![1.0];
    let mut a = vec![1.0];
    for s in &sos.sections {
        b = convolve(&b, &[s[0], s[1], s[2]]);
        a = convolve(&a, &[s[3], s[4], s[5]]);
    }
    (b, a)
}

/// Full linear convolution.
/// Direct-form II transposed IIR/FIR filtering with transfer-function coefficients (`filter(b, a, x)`).
pub fn lfilter_ba(b: &[f64], a: &[f64], x: &[f64]) -> Vec<f64> {
    let a0 = a.first().copied().unwrap_or(1.0);
    let n = b.len().max(a.len());
    let bn: Vec<f64> = (0..n).map(|i| b.get(i).copied().unwrap_or(0.0) / a0).collect();
    let an: Vec<f64> = (0..n).map(|i| a.get(i).copied().unwrap_or(0.0) / a0).collect();
    let mut z = vec![0.0; n.max(2)];
    let mut out = Vec::with_capacity(x.len());
    for &xn in x {
        let yn = bn[0] * xn + z[0];
        for i in 1..n {
            z[i - 1] = bn[i] * xn + if i < n { z[i] } else { 0.0 } - an[i] * yn;
        }
        if n >= 1 {
            z[n - 1] = 0.0;
        }
        if n == 1 {
            z[0] = 0.0;
        }
        out.push(yn);
    }
    out
}

/// Direct-form II transposed filtering with an initial state `zi` (length `max(len(b), len(a)) - 1`);
/// returns the output and the final state (SciPy `lfilter` with `zi`).
pub fn lfilter_ba_state(b: &[f64], a: &[f64], x: &[f64], zi: &[f64]) -> (Vec<f64>, Vec<f64>) {
    let a0 = a.first().copied().unwrap_or(1.0);
    let n = b.len().max(a.len()).max(1);
    let bn: Vec<f64> = (0..n).map(|i| b.get(i).copied().unwrap_or(0.0) / a0).collect();
    let an: Vec<f64> = (0..n).map(|i| a.get(i).copied().unwrap_or(0.0) / a0).collect();
    let order = n - 1;
    let mut z: Vec<f64> = (0..order).map(|i| zi.get(i).copied().unwrap_or(0.0)).collect();
    let mut out = Vec::with_capacity(x.len());
    for &xn in x {
        let yn = bn[0] * xn + z.first().copied().unwrap_or(0.0);
        for i in 0..order {
            let next = if i + 1 < order { z[i + 1] } else { 0.0 };
            z[i] = bn[i + 1] * xn + next - an[i + 1] * yn;
        }
        out.push(yn);
    }
    (out, z)
}

/// Steady-state initial conditions of a filter for a unit step input (SciPy `lfilter_zi`),
/// used by `filtfilt_ba` so that the edges of the signal do not ring.
pub fn lfilter_zi(b: &[f64], a: &[f64]) -> DspResult<Vec<f64>> {
    let a0 = a.first().copied().unwrap_or(1.0);
    if a0 == 0.0 {
        return Err(DspError::InvalidArgument("a[0] must not be zero".into()));
    }
    let n = b.len().max(a.len());
    let bn: Vec<f64> = (0..n).map(|i| b.get(i).copied().unwrap_or(0.0) / a0).collect();
    let an: Vec<f64> = (0..n).map(|i| a.get(i).copied().unwrap_or(0.0) / a0).collect();
    let order = n - 1;
    if order == 0 {
        return Ok(Vec::new());
    }
    // (I - companion(a)^T) zi = b[1:] - a[1:] b[0]
    let mut m = crate::linalg::Mat::zeros(order, order);
    for i in 0..order {
        for j in 0..order {
            let companion_t = if j == 0 {
                -an[i + 1]
            } else if i + 1 == j {
                1.0
            } else {
                0.0
            };
            m.set(i, j, (if i == j { 1.0 } else { 0.0 }) - companion_t);
        }
    }
    let rhs: Vec<f64> = (0..order).map(|i| bn[i + 1] - an[i + 1] * bn[0]).collect();
    crate::linalg::solve(&m, &rhs)
}

/// Zero-phase forward-backward filtering with transfer-function coefficients, odd padding of
/// `3 * max(len(a), len(b))` samples and steady-state initial conditions (SciPy `filtfilt`,
/// MATLAB `filtfilt(b, a, x)`).
pub fn filtfilt_ba(b: &[f64], a: &[f64], x: &[f64]) -> DspResult<Vec<f64>> {
    let ntaps = b.len().max(a.len());
    let edge = 3 * ntaps;
    if x.len() <= edge {
        return Err(DspError::TooShort { needed: edge + 1, got: x.len() });
    }
    let ext = crate::iir::odd_ext(x, edge);
    let zi = lfilter_zi(b, a)?;
    let x0 = ext[0];
    let zi0: Vec<f64> = zi.iter().map(|z| z * x0).collect();
    let (y, _) = lfilter_ba_state(b, a, &ext, &zi0);
    let y_last = *y.last().unwrap_or(&0.0);
    let zi1: Vec<f64> = zi.iter().map(|z| z * y_last).collect();
    let rev: Vec<f64> = y.iter().rev().copied().collect();
    let (y2, _) = lfilter_ba_state(b, a, &rev, &zi1);
    let mut out: Vec<f64> = y2.iter().rev().copied().collect();
    out = out[edge..out.len() - edge].to_vec();
    Ok(out)
}

/// Full linear convolution. Short kernels use the direct sum; when the product of the two lengths
/// passes a few million the convolution goes through zero-padded FFTs instead.
pub fn convolve(x: &[f64], h: &[f64]) -> Vec<f64> {
    if x.is_empty() || h.is_empty() {
        return Vec::new();
    }
    let out_len = x.len() + h.len() - 1;
    if (x.len() as f64) * (h.len() as f64) < 4e6 {
        let mut out = vec![0.0; out_len];
        for (i, xi) in x.iter().enumerate() {
            for (j, hj) in h.iter().enumerate() {
                out[i + j] += xi * hj;
            }
        }
        return out;
    }
    let size = out_len.next_power_of_two();
    let mut planner = rustfft::FftPlanner::<f64>::new();
    let fft = planner.plan_fft_forward(size);
    let mut xf: Vec<Complex64> = x.iter().map(|v| Complex64::new(*v, 0.0)).collect();
    xf.resize(size, Complex64::new(0.0, 0.0));
    let mut hf: Vec<Complex64> = h.iter().map(|v| Complex64::new(*v, 0.0)).collect();
    hf.resize(size, Complex64::new(0.0, 0.0));
    fft.process(&mut xf);
    fft.process(&mut hf);
    for (a, b) in xf.iter_mut().zip(&hf) {
        *a *= *b;
    }
    planner.plan_fft_inverse(size).process(&mut xf);
    xf[..out_len].iter().map(|c| c.re / size as f64).collect()
}

/// Cross-correlation `r[k] = Σ x[n] y[n+k]` for lags −max..=max, normalised to [−1, 1].
/// Raw cross-correlation sums Σ x[i] y[i + lag] for lags -max_lag..=max_lag, by FFT when the
/// direct sum would be slow (n × lags above a few million operations).
fn correlation_sums(x: &[f64], y: &[f64], max_lag: usize) -> Vec<f64> {
    let n = x.len().min(y.len());
    let lags = 2 * max_lag + 1;
    if (n as f64) * (lags as f64) < 4e6 {
        return (-(max_lag as i64)..=(max_lag as i64))
            .map(|lag| {
                let mut s = 0.0;
                for i in 0..n {
                    let j = i as i64 + lag;
                    if j >= 0 && (j as usize) < n {
                        s += x[i] * y[j as usize];
                    }
                }
                s
            })
            .collect();
    }
    // linear correlation through zero-padded FFTs: c[lag] = Σ_i x[i] y[i + lag]
    let size = (n + max_lag).next_power_of_two() * 2;
    let mut planner = rustfft::FftPlanner::<f64>::new();
    let fft = planner.plan_fft_forward(size);
    let ifft = planner.plan_fft_inverse(size);
    let mut xf: Vec<Complex64> = x[..n].iter().map(|v| Complex64::new(*v, 0.0)).collect();
    xf.resize(size, Complex64::new(0.0, 0.0));
    let mut yf: Vec<Complex64> = y[..n].iter().map(|v| Complex64::new(*v, 0.0)).collect();
    yf.resize(size, Complex64::new(0.0, 0.0));
    fft.process(&mut xf);
    fft.process(&mut yf);
    let mut prod: Vec<Complex64> = xf.iter().zip(&yf).map(|(a, b)| a.conj() * b).collect();
    ifft.process(&mut prod);
    let scale = 1.0 / size as f64;
    (-(max_lag as i64)..=(max_lag as i64))
        .map(|lag| {
            let idx = if lag >= 0 { lag as usize } else { size - (-lag) as usize };
            prod[idx].re * scale
        })
        .collect()
}

pub fn cross_correlation(x: &[f64], y: &[f64], max_lag: usize) -> (Vec<i64>, Vec<f64>) {
    let n = x.len().min(y.len());
    let mx = crate::mean(&x[..n]);
    let my = crate::mean(&y[..n]);
    let xc: Vec<f64> = x[..n].iter().map(|v| v - mx).collect();
    let yc: Vec<f64> = y[..n].iter().map(|v| v - my).collect();
    let sx: f64 = xc.iter().map(|v| v * v).sum::<f64>().sqrt();
    let sy: f64 = yc.iter().map(|v| v * v).sum::<f64>().sqrt();
    let sums = correlation_sums(&xc, &yc, max_lag);
    let lags: Vec<i64> = (-(max_lag as i64)..=(max_lag as i64)).collect();
    let r: Vec<f64> = sums.iter().map(|s| if sx * sy > 0.0 { s / (sx * sy) } else { 0.0 }).collect();
    (lags, r)
}

/// Autocorrelation for lags 0..=max_lag (biased, normalised so that r[0] = 1).
pub fn autocorrelation(x: &[f64], max_lag: usize) -> Vec<f64> {
    let n = x.len();
    let m = crate::mean(x);
    let xc: Vec<f64> = x.iter().map(|v| v - m).collect();
    let denom: f64 = xc.iter().map(|v| v * v).sum::<f64>().max(1e-300);
    let max_lag = max_lag.min(n.saturating_sub(1));
    let sums = correlation_sums(&xc, &xc, max_lag);
    sums[max_lag..].iter().map(|s| s / denom).collect()
}

/// Numerical derivative (central differences, forward/backward at the ends), per second.
pub fn derivative(x: &[f64], fs: f64) -> Vec<f64> {
    let n = x.len();
    (0..n)
        .map(|i| {
            if n < 2 {
                0.0
            } else if i == 0 {
                (x[1] - x[0]) * fs
            } else if i == n - 1 {
                (x[n - 1] - x[n - 2]) * fs
            } else {
                (x[i + 1] - x[i - 1]) * fs / 2.0
            }
        })
        .collect()
}

/// Cumulative trapezoid integral, in units·s.
pub fn integrate(x: &[f64], fs: f64) -> Vec<f64> {
    let mut acc = 0.0;
    let mut out = Vec::with_capacity(x.len());
    for i in 0..x.len() {
        if i > 0 {
            acc += 0.5 * (x[i] + x[i - 1]) / fs;
        }
        out.push(acc);
    }
    out
}

#[cfg(test)]
mod tests {
    use super::*;

    /// `filtfilt_ba` (direct form with steady-state initial conditions) agrees with the
    /// second-order-section version of the same Butterworth filter.
    #[test]
    fn filtfilt_ba_matches_sosfiltfilt() {
        let fs = 250.0;
        let sos = crate::iir::design(crate::iir::FilterKind::Bandpass, crate::iir::IirDesign::Butterworth, 4, &[0.5, 40.0], fs).unwrap();
        let (b, a) = sos_to_ba(&sos);
        let x: Vec<f64> = (0..2000)
            .map(|i| {
                (2.0 * PI * 7.0 * i as f64 / fs).sin() + 0.3 * (2.0 * PI * 0.1 * i as f64 / fs).sin() + 0.2 * (2.0 * PI * 90.0 * i as f64 / fs).sin()
            })
            .collect();
        let y1 = filtfilt_ba(&b, &a, &x).unwrap();
        let y2 = crate::iir::sosfiltfilt(&sos, &x).unwrap();
        let max_diff = y1.iter().zip(&y2).map(|(p, q)| (p - q).abs()).fold(0.0, f64::max);
        assert!(max_diff < 1e-6, "max difference {max_diff}");
        // the 7 Hz component passes with unit gain and no phase shift in the middle of the signal
        let mid = 1000;
        let expected = (2.0 * PI * 7.0 * mid as f64 / fs).sin();
        assert!((y1[mid] - expected).abs() < 0.05, "{} vs {expected}", y1[mid]);
    }

    #[test]
    fn fft_dct_matches_the_direct_sum_and_inverts() {
        for n in [1usize, 2, 3, 7, 8, 101, 256] {
            let x: Vec<f64> = (0..n).map(|i| ((i as f64 * 0.7).sin() * 3.0 + (i as f64 * 0.11).cos()).powi(2) - 1.0).collect();
            let fast = dct2(&x);
            let direct = dct2_direct(&x);
            for (a, b) in fast.iter().zip(&direct) {
                assert!((a - b).abs() < 1e-9, "n = {n}: {a} vs {b}");
            }
            let back = idct2(&fast);
            for (a, b) in back.iter().zip(&x) {
                assert!((a - b).abs() < 1e-9, "n = {n}: inverse {a} vs {b}");
            }
        }
    }

    #[test]
    fn fft_convolution_matches_the_direct_sum() {
        let x: Vec<f64> = (0..3000).map(|i| (i as f64 * 0.013).sin()).collect();
        let h: Vec<f64> = (0..2000).map(|i| (-(i as f64) / 300.0).exp()).collect();
        let fast = convolve(&x, &h);
        let mut direct = vec![0.0; x.len() + h.len() - 1];
        for (i, xi) in x.iter().enumerate() {
            for (j, hj) in h.iter().enumerate() {
                direct[i + j] += xi * hj;
            }
        }
        assert_eq!(fast.len(), direct.len());
        let worst = fast.iter().zip(&direct).map(|(a, b)| (a - b).abs()).fold(0.0, f64::max);
        assert!(worst < 1e-8, "fft convolution differs by {worst}");
    }

    #[test]
    fn fft_amplitude_spectrum_peak() {
        let fs = 1000.0;
        let x: Vec<f64> = (0..1000).map(|i| 3.0 * (2.0 * PI * 50.0 * i as f64 / fs).sin()).collect();
        let s = fft_spectrum(&x, fs, None, None).unwrap();
        let k = s.magnitude.iter().enumerate().max_by(|a, b| a.1.total_cmp(b.1)).unwrap().0;
        assert_eq!(s.freqs_hz[k], 50.0);
        assert!((s.magnitude[k] - 3.0).abs() < 1e-9);
    }

    #[test]
    fn dct_roundtrip_and_hilbert_envelope() {
        let x: Vec<f64> = (0..64).map(|i| (i as f64 * 0.37).sin()).collect();
        let y = idct2(&dct2(&x));
        for (a, b) in x.iter().zip(&y) {
            assert!((a - b).abs() < 1e-10);
        }
        let fs = 500.0;
        let s: Vec<f64> = (0..2000).map(|i| (2.0 * PI * 20.0 * i as f64 / fs).sin() * 2.0).collect();
        let env = envelope(&s);
        let mid = &env[200..1800];
        assert!(mid.iter().all(|v| (v - 2.0).abs() < 0.02));
        let (_, f) = instantaneous_phase_frequency(&s, fs);
        assert!((crate::mean(&f[200..1800]) - 20.0).abs() < 0.05);
    }

    #[test]
    fn roots_and_zplane() {
        let r = polynomial_roots(&[1.0, -3.0, 2.0]); // (z-1)(z-2)
        let mut re: Vec<f64> = r.iter().map(|c| c.re).collect();
        re.sort_by(|a, b| a.total_cmp(b));
        assert!((re[0] - 1.0).abs() < 1e-9 && (re[1] - 2.0).abs() < 1e-9);
        let sos = crate::iir::butter(4, crate::iir::FilterKind::Lowpass, &[40.0], 360.0).unwrap();
        let (z, p) = sos_zeros_poles(&sos);
        assert_eq!(z.len(), 4);
        assert_eq!(p.len(), 4);
        assert!(p.iter().all(|c| c.norm() < 1.0), "poles must be inside the unit circle");
        assert!(z.iter().all(|c| (c.re + 1.0).abs() < 1e-6));
    }

    #[test]
    fn cepstrum_finds_pitch_period() {
        let fs = 8000.0;
        let f0 = 125.0;
        let x: Vec<f64> = (0..2048)
            .map(|i| {
                let t = i as f64 / fs;
                (1..=10).map(|h| (2.0 * PI * f0 * h as f64 * t).sin() / h as f64).sum::<f64>()
            })
            .collect();
        let c = real_cepstrum(&x);
        let lo = (fs / 400.0) as usize;
        let hi = (fs / 60.0) as usize;
        let q = (lo..hi).max_by(|a, b| c[*a].total_cmp(&c[*b])).unwrap();
        assert!(((fs / q as f64) - f0).abs() < 3.0, "pitch {}", fs / q as f64);
    }
}
