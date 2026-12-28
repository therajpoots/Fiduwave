//! Fourier analysis: real FFT, periodogram, Welch, STFT spectrogram and band powers.

use crate::fir::{Window, window_periodic};
use crate::{Complex64, DspError, DspResult, detrend_constant, detrend_linear};
use rustfft::FftPlanner;
use serde::{Deserialize, Serialize};

#[derive(Clone, Copy, Debug, PartialEq, Eq, Serialize, Deserialize)]
#[serde(rename_all = "snake_case")]
pub enum Detrend {
    None,
    Constant,
    Linear,
}

#[derive(Clone, Copy, Debug, PartialEq, Eq, Serialize, Deserialize)]
#[serde(rename_all = "snake_case")]
pub enum Scaling {
    /// Power spectral density, units²/Hz (SciPy `scaling='density'`).
    Density,
    /// Power spectrum, units² (SciPy `scaling='spectrum'`).
    Spectrum,
}

/// A one-sided spectrum.
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize, Default)]
pub struct Spectrum {
    pub freqs_hz: Vec<f64>,
    pub power: Vec<f64>,
    /// Frequency step between bins.
    pub resolution_hz: f64,
    pub n_segments: usize,
}

impl Spectrum {
    /// Integrated power in `[low, high]` by the trapezoid rule, as NeuroKit2 and most HRV tools do.
    pub fn band_power(&self, low_hz: f64, high_hz: f64) -> f64 {
        band_power_trapz(&self.freqs_hz, &self.power, low_hz, high_hz)
    }

    /// Frequency of the highest power inside a band.
    pub fn peak_frequency(&self, low_hz: f64, high_hz: f64) -> Option<f64> {
        let mut best: Option<(f64, f64)> = None;
        for (f, p) in self.freqs_hz.iter().zip(&self.power) {
            if *f >= low_hz && *f <= high_hz && best.map(|b| *p > b.1).unwrap_or(true) {
                best = Some((*f, *p));
            }
        }
        best.map(|b| b.0)
    }
}

/// Real-input FFT, returning the `n/2 + 1` non-negative frequency bins.
pub fn rfft(x: &[f64]) -> Vec<Complex64> {
    let n = x.len();
    if n == 0 {
        return Vec::new();
    }
    let mut planner = FftPlanner::<f64>::new();
    let fft = planner.plan_fft_forward(n);
    let mut buf: Vec<Complex64> = x.iter().map(|&v| Complex64::new(v, 0.0)).collect();
    fft.process(&mut buf);
    buf.truncate(n / 2 + 1);
    buf
}

/// Inverse of `rfft` for a signal of length `n`.
pub fn irfft(spec: &[Complex64], n: usize) -> Vec<f64> {
    if n == 0 {
        return Vec::new();
    }
    let mut full: Vec<Complex64> = Vec::with_capacity(n);
    full.extend_from_slice(&spec[..(n / 2 + 1).min(spec.len())]);
    while full.len() < n / 2 + 1 {
        full.push(Complex64::new(0.0, 0.0));
    }
    for k in (1..n.div_ceil(2)).rev() {
        full.push(full[k].conj());
    }
    full.truncate(n);
    let mut planner = FftPlanner::<f64>::new();
    let ifft = planner.plan_fft_inverse(n);
    ifft.process(&mut full);
    full.iter().map(|c| c.re / n as f64).collect()
}

/// Bin frequencies of `rfft` (NumPy `rfftfreq`).
pub fn rfftfreq(n: usize, fs: f64) -> Vec<f64> {
    (0..n / 2 + 1).map(|k| k as f64 * fs / n as f64).collect()
}

/// Power spectrum of one windowed segment with SciPy scaling.
fn segment_power(seg: &[f64], win: &[f64], fs: f64, nfft: usize, scaling: Scaling, detrend: Detrend) -> Vec<f64> {
    let d = match detrend {
        Detrend::None => seg.to_vec(),
        Detrend::Constant => detrend_constant(seg),
        Detrend::Linear => detrend_linear(seg),
    };
    let mut buf: Vec<f64> = d.iter().zip(win).map(|(a, w)| a * w).collect();
    buf.resize(nfft, 0.0);
    let spec = rfft(&buf);
    let scale = match scaling {
        Scaling::Density => 1.0 / (fs * win.iter().map(|w| w * w).sum::<f64>()),
        Scaling::Spectrum => 1.0 / win.iter().sum::<f64>().powi(2),
    };
    let n_bins = spec.len();
    spec.iter()
        .enumerate()
        .map(|(k, c)| {
            let mut p = c.norm_sqr() * scale;
            let is_dc = k == 0;
            let is_nyq = nfft % 2 == 0 && k == n_bins - 1;
            if !is_dc && !is_nyq {
                p *= 2.0;
            }
            p
        })
        .collect()
}

/// Periodogram with a boxcar window (SciPy `periodogram(x, fs, detrend='constant', scaling='density')`).
pub fn periodogram(x: &[f64], fs: f64, detrend: Detrend, scaling: Scaling) -> DspResult<Spectrum> {
    if x.len() < 2 {
        return Err(DspError::TooShort { needed: 2, got: x.len() });
    }
    let n = x.len();
    let win = vec![1.0; n];
    let power = segment_power(x, &win, fs, n, scaling, detrend);
    Ok(Spectrum { freqs_hz: rfftfreq(n, fs), power, resolution_hz: fs / n as f64, n_segments: 1 })
}

/// Welch's method (SciPy `welch(x, fs, window, nperseg, noverlap, nfft, detrend, scaling, average='mean')`).
///
/// `noverlap = None` means `nperseg / 2`; `nfft = None` means `nperseg`. If the signal is shorter than
/// `nperseg`, `nperseg` is reduced to the signal length, as SciPy does.
pub fn welch(
    x: &[f64],
    fs: f64,
    window: Window,
    nperseg: usize,
    noverlap: Option<usize>,
    nfft: Option<usize>,
    detrend: Detrend,
    scaling: Scaling,
) -> DspResult<Spectrum> {
    if x.len() < 2 {
        return Err(DspError::TooShort { needed: 2, got: x.len() });
    }
    let nperseg = nperseg.min(x.len()).max(1);
    let noverlap = noverlap.unwrap_or(nperseg / 2);
    if noverlap >= nperseg {
        return Err(DspError::InvalidArgument("noverlap must be less than nperseg".into()));
    }
    let nfft = nfft.unwrap_or(nperseg).max(nperseg);
    let win = window_periodic(window, nperseg);
    let step = nperseg - noverlap;
    let n_segments = (x.len() - noverlap) / step;
    let n_bins = nfft / 2 + 1;
    let mut acc = vec![0.0; n_bins];
    for s in 0..n_segments {
        let seg = &x[s * step..s * step + nperseg];
        let p = segment_power(seg, &win, fs, nfft, scaling, detrend);
        for (a, v) in acc.iter_mut().zip(p) {
            *a += v;
        }
    }
    for a in acc.iter_mut() {
        *a /= n_segments.max(1) as f64;
    }
    Ok(Spectrum { freqs_hz: rfftfreq(nfft, fs), power: acc, resolution_hz: fs / nfft as f64, n_segments })
}

/// Short-time Fourier transform magnitude² (spectrogram) with a periodic Hann window.
/// Returns (times_s, freqs_hz, power[time][freq]).
pub fn spectrogram(x: &[f64], fs: f64, nperseg: usize, noverlap: usize) -> DspResult<(Vec<f64>, Vec<f64>, Vec<Vec<f64>>)> {
    if x.len() < nperseg || nperseg == 0 {
        return Err(DspError::TooShort { needed: nperseg, got: x.len() });
    }
    if noverlap >= nperseg {
        return Err(DspError::InvalidArgument("noverlap must be less than nperseg".into()));
    }
    let win = window_periodic(Window::Hann, nperseg);
    let step = nperseg - noverlap;
    let n_segments = (x.len() - noverlap) / step;
    let mut times = Vec::with_capacity(n_segments);
    let mut rows = Vec::with_capacity(n_segments);
    for s in 0..n_segments {
        let start = s * step;
        let seg = &x[start..start + nperseg];
        rows.push(segment_power(seg, &win, fs, nperseg, Scaling::Density, Detrend::Constant));
        times.push((start as f64 + nperseg as f64 / 2.0) / fs);
    }
    Ok((times, rfftfreq(nperseg, fs), rows))
}

/// Trapezoid integration of `power` over `[low, high]` using the bins inside the band
/// (NeuroKit2 `signal_power` convention).
pub fn band_power_trapz(freqs: &[f64], power: &[f64], low_hz: f64, high_hz: f64) -> f64 {
    let idx: Vec<usize> = (0..freqs.len()).filter(|&i| freqs[i] >= low_hz && freqs[i] < high_hz).collect();
    if idx.len() < 2 {
        return 0.0;
    }
    let mut total = 0.0;
    for w in idx.windows(2) {
        let (i, j) = (w[0], w[1]);
        total += 0.5 * (power[i] + power[j]) * (freqs[j] - freqs[i]);
    }
    total
}

/// Rectangle-rule band power (sum of bins × resolution), the Kubios-style alternative.
pub fn band_power_rect(freqs: &[f64], power: &[f64], low_hz: f64, high_hz: f64, resolution_hz: f64) -> f64 {
    freqs.iter().zip(power).filter(|(f, _)| **f >= low_hz && **f < high_hz).map(|(_, p)| p * resolution_hz).sum()
}

/// Dominant frequency in `[low, high]` of a Welch spectrum of `x`.
pub fn dominant_frequency(x: &[f64], fs: f64, low_hz: f64, high_hz: f64, nperseg: usize) -> Option<f64> {
    let s = welch(x, fs, Window::Hann, nperseg, None, None, Detrend::Constant, Scaling::Density).ok()?;
    s.peak_frequency(low_hz, high_hz)
}

#[cfg(test)]
mod tests {
    use super::*;
    use std::f64::consts::PI;

    #[test]
    fn rfft_roundtrip() {
        let x: Vec<f64> = (0..64).map(|i| (i as f64 * 0.3).sin() + 0.1 * i as f64).collect();
        let s = rfft(&x);
        let y = irfft(&s, x.len());
        for (a, b) in x.iter().zip(&y) {
            assert!((a - b).abs() < 1e-10);
        }
    }

    #[test]
    fn welch_finds_the_tone_and_conserves_power() {
        let fs = 100.0;
        let amp = 2.0;
        let x: Vec<f64> = (0..4000).map(|i| amp * (2.0 * PI * 10.0 * i as f64 / fs).sin()).collect();
        let s = welch(&x, fs, Window::Hann, 256, None, None, Detrend::Constant, Scaling::Density).unwrap();
        assert_eq!(s.peak_frequency(0.0, 50.0), Some(10.15625));
        // total power ≈ amp²/2
        let total = band_power_trapz(&s.freqs_hz, &s.power, 0.0, 50.0);
        assert!((total - amp * amp / 2.0).abs() < 0.05, "total {total}");
    }

    #[test]
    fn periodogram_resolution() {
        let x: Vec<f64> = (0..200).map(|i| (i as f64).cos()).collect();
        let s = periodogram(&x, 100.0, Detrend::Constant, Scaling::Density).unwrap();
        assert_eq!(s.freqs_hz.len(), 101);
        assert!((s.resolution_hz - 0.5).abs() < 1e-12);
    }
}
