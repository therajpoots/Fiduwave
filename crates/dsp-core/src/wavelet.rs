//! Wavelets.
//!
//! * Continuous wavelet transform (Morlet, Ricker, generalised Morse, bump) with complex
//!   coefficients, inverse (band-limited least squares), wavelet coherence and wavelet
//!   synchrosqueezing.
//! * Discrete wavelet families computed, not tabulated: Daubechies `db1`–`db20` by spectral
//!   factorisation of the half-band polynomial (the SciPy `daub` algorithm), symlets `sym2`–`sym20`
//!   by the least-asymmetric root selection, Cohen–Daubechies–Feauveau spline biorthogonal
//!   wavelets `bior1.1`–`bior3.9` plus the 9/7 `bior4.4` (and their reverse `rbio` forms), and
//!   coiflets `coif1`–`coif3` from the published tables (checked for orthonormality in tests).
//! * DWT with the MATLAB/PyWavelets extension modes (periodic, symmetric, reflect, zero, constant,
//!   smooth, antisymmetric), multilevel decomposition and reconstruction, single-component
//!   reconstruction, denoising with the four MATLAB threshold rules, MODWT/MRA, SWT, wavelet
//!   packets with best-basis selection and entropies, the cascade algorithm (`wavefun`), centre
//!   frequencies and 2-D transforms for images.

use crate::{Complex64, DspError, DspResult};
use rayon::prelude::*;
use rustfft::FftPlanner;
use serde::{Deserialize, Deserializer, Serialize, Serializer};
use std::collections::HashMap;
use std::f64::consts::{FRAC_1_SQRT_2, PI, SQRT_2};
use std::sync::{Arc, Mutex, OnceLock};

// ---------------------------------------------------------------------------------------------
// Continuous wavelets

#[derive(Debug, Clone, Copy, PartialEq, Eq, Serialize, Deserialize)]
#[serde(rename_all = "snake_case")]
pub enum CwtWavelet {
    /// Complex Morlet with centre frequency ω0 = 6 (good time–frequency balance).
    Morlet,
    /// Mexican hat (Ricker), real.
    Ricker,
    /// Generalised Morse wavelet with γ = 3, β = 20 (MATLAB's default, time-bandwidth 60).
    Morse,
    /// Bump wavelet (μ = 5, σ = 0.6), narrow in frequency.
    Bump,
}

impl CwtWavelet {
    pub const ALL: [CwtWavelet; 4] = [CwtWavelet::Morlet, CwtWavelet::Ricker, CwtWavelet::Morse, CwtWavelet::Bump];

    pub fn parse(s: &str) -> Option<CwtWavelet> {
        match s.trim().to_ascii_lowercase().as_str() {
            "morlet" | "cmor" | "amor" => Some(CwtWavelet::Morlet),
            "ricker" | "mexican_hat" | "mexh" => Some(CwtWavelet::Ricker),
            "morse" => Some(CwtWavelet::Morse),
            "bump" => Some(CwtWavelet::Bump),
            _ => None,
        }
    }

    pub fn name(&self) -> &'static str {
        match self {
            CwtWavelet::Morlet => "morlet",
            CwtWavelet::Ricker => "ricker",
            CwtWavelet::Morse => "morse",
            CwtWavelet::Bump => "bump",
        }
    }

    /// Centre frequency in cycles per unit scale (frequency = fc · fs / scale).
    pub fn centre_frequency(&self) -> f64 {
        match self {
            CwtWavelet::Morlet => 6.0 / (2.0 * PI),
            CwtWavelet::Ricker => 0.25,
            CwtWavelet::Morse => MORSE_PEAK / (2.0 * PI),
            CwtWavelet::Bump => BUMP_MU / (2.0 * PI),
        }
    }

    /// True when the wavelet is analytic (zero for negative frequencies).
    pub fn is_analytic(&self) -> bool {
        !matches!(self, CwtWavelet::Ricker)
    }

    /// Unnormalised frequency response ψ̂(sω) as a function of the scaled angular frequency.
    fn response(&self, sw: f64) -> f64 {
        match self {
            CwtWavelet::Morlet => {
                if sw > 0.0 {
                    PI.powf(-0.25) * (-(sw - 6.0).powi(2) / 2.0).exp()
                } else {
                    0.0
                }
            }
            CwtWavelet::Ricker => {
                let s2 = sw * sw;
                2.0 / (3.0f64.sqrt() * PI.powf(0.25)) * s2 * (-s2 / 2.0).exp()
            }
            CwtWavelet::Morse => {
                if sw > 0.0 {
                    MORSE_AMPLITUDE * sw.powf(MORSE_BETA) * (-sw.powf(MORSE_GAMMA)).exp()
                } else {
                    0.0
                }
            }
            CwtWavelet::Bump => {
                let u = (sw - BUMP_MU) / BUMP_SIGMA;
                if u.abs() < 1.0 { (1.0 - 1.0 / (1.0 - u * u)).exp() } else { 0.0 }
            }
        }
    }

    /// Time-domain samples ψ(t) of the mother wavelet on a grid (`morlet`, `mexihat`, `morsewavf`...).
    /// Complex wavelets return their real and imaginary parts.
    pub fn samples(&self, t: &[f64]) -> Vec<Complex64> {
        match self {
            CwtWavelet::Morlet => t.iter().map(|&t| Complex64::from_polar(PI.powf(-0.25) * (-t * t / 2.0).exp(), 6.0 * t)).collect(),
            CwtWavelet::Ricker => {
                t.iter().map(|&t| Complex64::new(2.0 / (3.0f64.sqrt() * PI.powf(0.25)) * (1.0 - t * t) * (-t * t / 2.0).exp(), 0.0)).collect()
            }
            CwtWavelet::Morse | CwtWavelet::Bump => {
                // numerical inverse Fourier transform of the frequency response
                let n = 4096;
                let dw = 0.02;
                t.iter()
                    .map(|&t| {
                        let mut acc = Complex64::new(0.0, 0.0);
                        for k in 0..n {
                            let w = k as f64 * dw;
                            acc += Complex64::from_polar(self.response(w), w * t);
                        }
                        acc * (dw / (2.0 * PI))
                    })
                    .collect()
            }
        }
    }
}

const MORSE_GAMMA: f64 = 3.0;
const MORSE_BETA: f64 = 20.0;
/// Peak angular frequency (β/γ)^(1/γ) of the Morse wavelet.
const MORSE_PEAK: f64 = 1.882_072_057_762_057; // (20/3)^(1/3)
/// Amplitude 2 (e γ / β)^(β/γ) so that the peak of ψ̂ is 2.
const MORSE_AMPLITUDE: f64 = 0.005_053_608_589_613_847; // 2 (e·3/20)^(20/3), checked in tests
const BUMP_MU: f64 = 5.0;
const BUMP_SIGMA: f64 = 0.6;

/// A scalogram: rows = frequencies (descending), columns = time.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize, Default)]
pub struct Scalogram {
    pub freqs_hz: Vec<f64>,
    pub times_s: Vec<f64>,
    /// Row-major magnitude (|coefficient|), `freqs.len() × times.len()`.
    pub magnitude: Vec<f64>,
}

impl Scalogram {
    pub fn at(&self, fi: usize, ti: usize) -> f64 {
        self.magnitude[fi * self.times_s.len() + ti]
    }
}

/// Complex CWT coefficients at every sample: rows = frequencies (descending), columns = time.
#[derive(Debug, Clone)]
pub struct CwtCoeffs {
    pub wavelet: CwtWavelet,
    pub fs: f64,
    pub freqs_hz: Vec<f64>,
    /// Scale of each row in seconds.
    pub scales_s: Vec<f64>,
    pub n_samples: usize,
    /// Row-major, `freqs.len() × n_samples`.
    pub coeffs: Vec<Complex64>,
    /// Mean removed before the transform (added back by `icwt` when asked).
    pub mean: f64,
}

impl CwtCoeffs {
    pub fn at(&self, fi: usize, ti: usize) -> Complex64 {
        self.coeffs[fi * self.n_samples + ti]
    }
    pub fn row(&self, fi: usize) -> &[Complex64] {
        &self.coeffs[fi * self.n_samples..(fi + 1) * self.n_samples]
    }
    /// Magnitude scalogram, decimated in time by `step`.
    pub fn scalogram(&self, step: usize) -> Scalogram {
        let step = step.max(1);
        let times: Vec<f64> = (0..self.n_samples).step_by(step).map(|i| i as f64 / self.fs).collect();
        let mut magnitude = Vec::with_capacity(self.freqs_hz.len() * times.len());
        for fi in 0..self.freqs_hz.len() {
            let row = self.row(fi);
            for i in (0..self.n_samples).step_by(step) {
                magnitude.push(row[i].norm());
            }
        }
        Scalogram { freqs_hz: self.freqs_hz.clone(), times_s: times, magnitude }
    }
    /// Cone of influence: for each frequency the e-folding time (seconds) at the edges beyond
    /// which coefficients are affected by the ends of the recording (`cwt` COI output).
    pub fn cone_of_influence(&self) -> Vec<f64> {
        self.scales_s.iter().map(|s| SQRT_2 * s).collect()
    }
}

fn next_pow2(n: usize) -> usize {
    let mut p = 1;
    while p < n {
        p <<= 1;
    }
    p
}

/// Log-spaced frequencies from `f_max` down to `f_min` (`n_freqs` rows).
pub fn log_frequencies(f_min: f64, f_max: f64, n_freqs: usize) -> Vec<f64> {
    let n_freqs = n_freqs.max(2);
    (0..n_freqs).map(|i| f_max * (f_min / f_max).powf(i as f64 / (n_freqs - 1) as f64)).collect()
}

/// Number of frequencies for a given number of voices per octave (MATLAB `VoicesPerOctave`).
pub fn n_freqs_for_voices(f_min: f64, f_max: f64, voices_per_octave: usize) -> usize {
    let octaves = (f_max / f_min).log2().max(0.0);
    ((octaves * voices_per_octave.max(1) as f64).round() as usize + 1).max(2)
}

/// Continuous wavelet transform with complex coefficients at every sample, computed in the
/// frequency domain (Torrence & Compo 1998). Each scaled wavelet is normalised to unit energy.
pub fn cwt_complex(x: &[f64], fs: f64, wavelet: CwtWavelet, f_min: f64, f_max: f64, n_freqs: usize) -> DspResult<CwtCoeffs> {
    let n = x.len();
    if n < 8 {
        return Err(DspError::TooShort { needed: 8, got: n });
    }
    let (freqs, scales) = cwt_setup(fs, wavelet, f_min, f_max, n_freqs)?;
    let rows = scales.len();
    let mean = crate::mean(x);
    let per_chunk = cwt_engine(
        &[x],
        fs,
        wavelet,
        &scales,
        false,
        |chunk| Vec::with_capacity(rows * chunk.len),
        |chunk, _, w, _, state: &mut Vec<Complex64>| state.extend_from_slice(&w[0][chunk.pad..chunk.pad + chunk.len]),
        |chunk, state| (chunk.start, chunk.len, state),
    )?;
    let mut coeffs = vec![Complex64::new(0.0, 0.0); rows * n];
    for (start, len, data) in &per_chunk {
        for fi in 0..rows {
            coeffs[fi * n + start..fi * n + start + len].copy_from_slice(&data[fi * len..(fi + 1) * len]);
        }
    }
    Ok(CwtCoeffs { wavelet, fs, freqs_hz: freqs, scales_s: scales, n_samples: n, coeffs, mean })
}

fn fft_angular_frequencies(nfft: usize, fs: f64) -> Vec<f64> {
    (0..nfft)
        .map(|k| {
            let kk = if k <= nfft / 2 { k as f64 } else { k as f64 - nfft as f64 };
            2.0 * PI * kk * fs / nfft as f64
        })
        .collect()
}

/// ψ̂(sω_k) normalised to unit energy on the FFT grid (Σ|ψ̂|² = nfft).
// ---------------------------------------------------------------------------------------------
// Chunked, parallel CWT engine (overlap-save): bounded memory for long recordings, all cores used

/// One chunk of the signal handled by the CWT engine: samples `start .. start + len` with `pad`
/// samples of real context on both sides (zeros beyond the ends of the recording).
#[derive(Debug, Clone, Copy)]
pub struct CwtChunk {
    pub start: usize,
    pub len: usize,
    pub pad: usize,
    pub fs: f64,
}

impl CwtChunk {
    /// Length of the padded rows handed to the row callback.
    pub fn padded_len(&self) -> usize {
        self.len + 2 * self.pad
    }
}

/// Largest chunk length processed in one piece; longer signals are cut into overlapping chunks.
const CWT_SINGLE_CHUNK_MAX: usize = 32_768;
const CWT_CHUNK_LEN: usize = 8_192;
/// Context kept on each side of a chunk, in multiples of the largest scale (in samples): the
/// Morlet envelope is e^(-12.5) ≈ 4e-6 at five scales, the other wavelets decay at least as fast.
const CWT_PAD_SCALES: f64 = 5.0;

/// Runs the CWT of one or more signals of equal length over the given scales, chunk by chunk and in
/// parallel. For every chunk, `init` makes a per-chunk state, `row` is called once per scale with
/// the padded coefficient rows of every signal (and of the derivative wavelet when `derivative` is
/// set), and `finish` turns the state into the chunk's result. Results come back in chunk order.
/// Memory per thread is one state plus a few FFT buffers, whatever the recording length.
pub fn cwt_engine<S, T, I, R, F>(
    signals: &[&[f64]],
    fs: f64,
    wavelet: CwtWavelet,
    scales: &[f64],
    derivative: bool,
    init: I,
    row: R,
    finish: F,
) -> DspResult<Vec<T>>
where
    S: Send,
    T: Send,
    I: Fn(&CwtChunk) -> S + Sync,
    R: Fn(&CwtChunk, usize, &[&[Complex64]], Option<&[&[Complex64]]>, &mut S) + Sync,
    F: Fn(&CwtChunk, S) -> T + Sync,
{
    let n = signals.first().map(|s| s.len()).unwrap_or(0);
    if signals.is_empty() || n < 8 {
        return Err(DspError::TooShort { needed: 8, got: n });
    }
    if signals.iter().any(|s| s.len() != n) {
        return Err(DspError::InvalidArgument("all signals must have the same length".into()));
    }
    let means: Vec<f64> = signals.iter().map(|s| crate::mean(s)).collect();
    let s_max_samples = scales.iter().cloned().fold(0.0, f64::max) * fs;
    let (chunk_len, pad) = if n <= CWT_SINGLE_CHUNK_MAX {
        (n, 0usize)
    } else {
        let pad = ((CWT_PAD_SCALES * s_max_samples).ceil() as usize).max(32).min(n);
        (CWT_CHUNK_LEN.max(2 * pad), pad)
    };
    let nfft = if pad == 0 { next_pow2(2 * n) } else { next_pow2(chunk_len + 2 * pad) };
    let mut planner = FftPlanner::<f64>::new();
    let fft = planner.plan_fft_forward(nfft);
    let ifft = planner.plan_fft_inverse(nfft);
    let omega = fft_angular_frequencies(nfft, fs);
    // wavelet spectra of every scale, shared by all chunks
    let psi: Vec<Vec<f64>> = scales.par_iter().map(|&scale| scaled_response(wavelet, scale, &omega)).collect();
    let chunks: Vec<CwtChunk> = (0..n).step_by(chunk_len).map(|start| CwtChunk { start, len: chunk_len.min(n - start), pad, fs }).collect();
    let inv = 1.0 / nfft as f64;
    let results: Vec<T> = chunks
        .par_iter()
        .map(|chunk| {
            let padded = chunk.padded_len();
            // spectra of the padded segments of every signal
            let spectra: Vec<Vec<Complex64>> = signals
                .iter()
                .zip(&means)
                .map(|(x, &mean)| {
                    let mut buf = vec![Complex64::new(0.0, 0.0); nfft];
                    for i in 0..padded {
                        let t = chunk.start as isize + i as isize - chunk.pad as isize;
                        if t >= 0 && (t as usize) < n {
                            buf[i] = Complex64::new(x[t as usize] - mean, 0.0);
                        }
                    }
                    fft.process(&mut buf);
                    buf
                })
                .collect();
            let mut state = init(chunk);
            let mut rows: Vec<Vec<Complex64>> = vec![vec![Complex64::new(0.0, 0.0); padded]; signals.len()];
            let mut drows: Vec<Vec<Complex64>> = if derivative { vec![vec![Complex64::new(0.0, 0.0); padded]; signals.len()] } else { Vec::new() };
            let mut y = vec![Complex64::new(0.0, 0.0); nfft];
            for (si, p) in psi.iter().enumerate() {
                for (k, xf) in spectra.iter().enumerate() {
                    for (yk, (xk, &pk)) in y.iter_mut().zip(xf.iter().zip(p)) {
                        *yk = xk * pk;
                    }
                    ifft.process(&mut y);
                    for (dst, v) in rows[k].iter_mut().zip(&y) {
                        *dst = v * inv;
                    }
                    if derivative {
                        for (yk, ((xk, &pk), &w)) in y.iter_mut().zip(xf.iter().zip(p).zip(&omega)) {
                            *yk = xk * Complex64::new(0.0, w * pk);
                        }
                        ifft.process(&mut y);
                        for (dst, v) in drows[k].iter_mut().zip(&y) {
                            *dst = v * inv;
                        }
                    }
                }
                let row_refs: Vec<&[Complex64]> = rows.iter().map(|r| r.as_slice()).collect();
                let drow_refs: Vec<&[Complex64]> = drows.iter().map(|r| r.as_slice()).collect();
                row(chunk, si, &row_refs, if derivative { Some(&drow_refs) } else { None }, &mut state);
            }
            finish(chunk, state)
        })
        .collect();
    Ok(results)
}

/// Complex coefficients on a time grid decimated by `step` (every `step`-th sample), rows =
/// frequencies (descending). This is what the display blocks need; memory is rows × columns.
#[derive(Debug, Clone)]
pub struct CwtGrid {
    pub wavelet: CwtWavelet,
    pub fs: f64,
    pub freqs_hz: Vec<f64>,
    pub scales_s: Vec<f64>,
    pub times_s: Vec<f64>,
    /// Row-major, `freqs.len() × times.len()`.
    pub coeffs: Vec<Complex64>,
}

impl CwtGrid {
    pub fn at(&self, fi: usize, ti: usize) -> Complex64 {
        self.coeffs[fi * self.times_s.len() + ti]
    }
    pub fn scalogram(&self) -> Scalogram {
        Scalogram { freqs_hz: self.freqs_hz.clone(), times_s: self.times_s.clone(), magnitude: self.coeffs.iter().map(|v| v.norm()).collect() }
    }
    pub fn cone_of_influence(&self) -> Vec<f64> {
        self.scales_s.iter().map(|s| SQRT_2 * s).collect()
    }
}

fn cwt_setup(fs: f64, wavelet: CwtWavelet, f_min: f64, f_max: f64, n_freqs: usize) -> DspResult<(Vec<f64>, Vec<f64>)> {
    if !(f_min > 0.0 && f_max > f_min && f_max <= fs / 2.0) {
        return Err(DspError::InvalidArgument(format!("frequencies must satisfy 0 < {f_min} < {f_max} <= {}", fs / 2.0)));
    }
    let freqs = log_frequencies(f_min, f_max, n_freqs);
    let scales: Vec<f64> = freqs.iter().map(|f| wavelet.centre_frequency() / f).collect();
    Ok((freqs, scales))
}

/// Columns of the global grid (multiples of `step`) that fall inside a chunk: (global index, padded row index).
fn grid_columns(chunk: &CwtChunk, step: usize) -> Vec<(usize, usize)> {
    let step = step.max(1);
    let first = chunk.start.div_ceil(step) * step;
    (first..chunk.start + chunk.len).step_by(step).map(|t| (t, t - chunk.start + chunk.pad)).collect()
}

/// CWT coefficients on a decimated time grid (`step` samples between columns), computed chunk by
/// chunk in parallel: the whole-recording cost of `cwt_complex` without its memory.
pub fn cwt_grid(x: &[f64], fs: f64, wavelet: CwtWavelet, f_min: f64, f_max: f64, n_freqs: usize, step: usize) -> DspResult<CwtGrid> {
    let (freqs, scales) = cwt_setup(fs, wavelet, f_min, f_max, n_freqs)?;
    let step = step.max(1);
    let rows = scales.len();
    let per_chunk = cwt_engine(
        &[x],
        fs,
        wavelet,
        &scales,
        false,
        |chunk| {
            let cols = grid_columns(chunk, step);
            let capacity = rows * cols.len();
            (cols, Vec::with_capacity(capacity))
        },
        |_, _, w, _, state: &mut (Vec<(usize, usize)>, Vec<Complex64>)| {
            for &(_, i) in &state.0 {
                state.1.push(w[0][i]);
            }
        },
        |_, state| state,
    )?;
    let n_cols: usize = per_chunk.iter().map(|(c, _)| c.len()).sum();
    let mut times = Vec::with_capacity(n_cols);
    let mut coeffs = vec![Complex64::new(0.0, 0.0); rows * n_cols];
    let mut offset = 0;
    for (cols, data) in &per_chunk {
        for (t, _) in cols {
            times.push(*t as f64 / fs);
        }
        for fi in 0..rows {
            for (k, _) in cols.iter().enumerate() {
                coeffs[fi * n_cols + offset + k] = data[fi * cols.len() + k];
            }
        }
        offset += cols.len();
    }
    Ok(CwtGrid { wavelet, fs, freqs_hz: freqs, scales_s: scales, times_s: times, coeffs })
}

/// Wavelet synchrosqueezed transform on a decimated time grid (MATLAB `wsst`): the Morlet CWT is
/// reassigned to the instantaneous frequency of every coefficient at full time resolution inside
/// each chunk, and the columns at multiples of `step` are kept.
pub fn wsst_grid(x: &[f64], fs: f64, f_min: f64, f_max: f64, n_freqs: usize, step: usize) -> DspResult<Scalogram> {
    let wavelet = CwtWavelet::Morlet;
    let (freqs, scales) = cwt_setup(fs, wavelet, f_min, f_max, n_freqs)?;
    let rows = scales.len();
    let log_f: Vec<f64> = freqs.iter().map(|f| f.ln()).collect();
    let dlog = if rows > 1 { (log_f[0] - log_f[rows - 1]) / (rows - 1) as f64 } else { 1.0 };
    let step = step.max(1);
    // a small-amplitude floor relative to the signal: coefficients below it are not reassigned
    let rms = (x.iter().map(|v| v * v).sum::<f64>() / x.len().max(1) as f64).sqrt().max(1e-300);
    let threshold = 1e-8 * rms;
    let per_chunk = cwt_engine(
        &[x],
        fs,
        wavelet,
        &scales,
        true,
        |chunk| {
            let cols = grid_columns(chunk, step);
            (cols.clone(), vec![Complex64::new(0.0, 0.0); rows * cols.len()])
        },
        |_, _, w, dw, state: &mut (Vec<(usize, usize)>, Vec<Complex64>)| {
            let (cols, acc) = state;
            let dw = dw.expect("derivative rows");
            let n_cols = cols.len();
            for (k, &(_, i)) in cols.iter().enumerate() {
                let c = w[0][i];
                if c.norm() < threshold {
                    continue;
                }
                let f_inst = (dw[0][i] / c).im / (2.0 * PI);
                if !(f_inst > 0.0) {
                    continue;
                }
                let bin = ((log_f[0] - f_inst.ln()) / dlog).round();
                if bin < 0.0 || bin >= rows as f64 {
                    continue;
                }
                acc[(bin as usize) * n_cols + k] += c;
            }
        },
        |_, state| state,
    )?;
    let n_cols: usize = per_chunk.iter().map(|(c, _)| c.len()).sum();
    let mut times = Vec::with_capacity(n_cols);
    let mut magnitude = vec![0.0; rows * n_cols];
    let mut offset = 0;
    for (cols, acc) in &per_chunk {
        for (t, _) in cols {
            times.push(*t as f64 / fs);
        }
        for fi in 0..rows {
            for k in 0..cols.len() {
                magnitude[fi * n_cols + offset + k] = acc[fi * cols.len() + k].norm();
            }
        }
        offset += cols.len();
    }
    Ok(Scalogram { freqs_hz: freqs, times_s: times, magnitude })
}

/// Wavelet coherence and phase difference on a decimated time grid (MATLAB `wcoherence`): Morlet
/// cross-spectrum smoothed over time (Gaussian, one scale) and over 0.6 octaves of scale, chunked and
/// parallel. Returns (frequencies, times, coherence, phase) with rows = frequencies.
pub fn wcoherence_grid(
    x: &[f64],
    y: &[f64],
    fs: f64,
    f_min: f64,
    f_max: f64,
    n_freqs: usize,
    step: usize,
) -> DspResult<(Vec<f64>, Vec<f64>, Vec<f64>, Vec<f64>)> {
    if x.len() != y.len() {
        return Err(DspError::InvalidArgument("wcoherence needs two signals of the same length".into()));
    }
    let wavelet = CwtWavelet::Morlet;
    let (freqs, scales) = cwt_setup(fs, wavelet, f_min, f_max, n_freqs)?;
    let rows = scales.len();
    let step = step.max(1);
    let dj = if rows > 1 { (f_max / f_min).log2() / (rows - 1) as f64 } else { 1.0 };
    let half = (0.3 / dj).round() as usize;
    struct State {
        cols: Vec<(usize, usize)>,
        sxx: Vec<f64>,
        syy: Vec<f64>,
        sxy: Vec<Complex64>,
    }
    let per_chunk = cwt_engine(
        &[x, y],
        fs,
        wavelet,
        &scales,
        false,
        |chunk| {
            let cols = grid_columns(chunk, step);
            let n = rows * cols.len();
            State { cols, sxx: vec![0.0; n], syy: vec![0.0; n], sxy: vec![Complex64::new(0.0, 0.0); n] }
        },
        |_, fi, w, _, state: &mut State| {
            let scale_samples = scales[fi] * fs;
            let inv_s = 1.0 / scales[fi];
            let (rx, ry) = (w[0], w[1]);
            let pxx: Vec<f64> = rx.iter().map(|v| v.norm_sqr() * inv_s).collect();
            let pyy: Vec<f64> = ry.iter().map(|v| v.norm_sqr() * inv_s).collect();
            let re: Vec<f64> = rx.iter().zip(ry).map(|(a, b)| (a * b.conj()).re * inv_s).collect();
            let im: Vec<f64> = rx.iter().zip(ry).map(|(a, b)| (a * b.conj()).im * inv_s).collect();
            let gxx = gaussian_smooth(&pxx, scale_samples);
            let gyy = gaussian_smooth(&pyy, scale_samples);
            let gre = gaussian_smooth(&re, scale_samples);
            let gim = gaussian_smooth(&im, scale_samples);
            let n_cols = state.cols.len();
            for (k, &(_, i)) in state.cols.iter().enumerate() {
                state.sxx[fi * n_cols + k] = gxx[i];
                state.syy[fi * n_cols + k] = gyy[i];
                state.sxy[fi * n_cols + k] = Complex64::new(gre[i], gim[i]);
            }
        },
        |_, state| {
            // smoothing across scales (boxcar of 0.6 octaves), then coherence and phase
            let n_cols = state.cols.len();
            let mut coherence = vec![0.0; rows * n_cols];
            let mut phase = vec![0.0; rows * n_cols];
            for fi in 0..rows {
                let lo = fi.saturating_sub(half);
                let hi = (fi + half).min(rows - 1);
                let count = (hi - lo + 1) as f64;
                for k in 0..n_cols {
                    let mut a = 0.0;
                    let mut b = 0.0;
                    let mut c = Complex64::new(0.0, 0.0);
                    for r in lo..=hi {
                        a += state.sxx[r * n_cols + k];
                        b += state.syy[r * n_cols + k];
                        c += state.sxy[r * n_cols + k];
                    }
                    a /= count;
                    b /= count;
                    c /= count;
                    let denom = a * b;
                    coherence[fi * n_cols + k] = if denom > 1e-300 { (c.norm_sqr() / denom).min(1.0) } else { 0.0 };
                    phase[fi * n_cols + k] = c.arg();
                }
            }
            (state.cols, coherence, phase)
        },
    )?;
    let n_cols: usize = per_chunk.iter().map(|(c, _, _)| c.len()).sum();
    let mut times = Vec::with_capacity(n_cols);
    let mut coherence = vec![0.0; rows * n_cols];
    let mut phase = vec![0.0; rows * n_cols];
    let mut offset = 0;
    for (cols, coh, ph) in &per_chunk {
        for (t, _) in cols {
            times.push(*t as f64 / fs);
        }
        for fi in 0..rows {
            for k in 0..cols.len() {
                coherence[fi * n_cols + offset + k] = coh[fi * cols.len() + k];
                phase[fi * n_cols + offset + k] = ph[fi * cols.len() + k];
            }
        }
        offset += cols.len();
    }
    Ok((freqs, times, coherence, phase))
}

fn scaled_response(wavelet: CwtWavelet, scale: f64, omega: &[f64]) -> Vec<f64> {
    let mut psi: Vec<f64> = omega.iter().map(|&w| wavelet.response(scale * w)).collect();
    let energy: f64 = psi.iter().map(|v| v * v).sum();
    if energy > 0.0 {
        let norm = (omega.len() as f64 / energy).sqrt();
        psi.iter_mut().for_each(|v| *v *= norm);
    }
    psi
}

/// Continuous wavelet transform at log-spaced frequencies `f_min..f_max` (`n_freqs` rows),
/// returning magnitudes decimated in time by `step` for display.
pub fn cwt(x: &[f64], fs: f64, wavelet: CwtWavelet, f_min: f64, f_max: f64, n_freqs: usize, step: usize) -> DspResult<Scalogram> {
    Ok(cwt_grid(x, fs, wavelet, f_min, f_max, n_freqs, step)?.scalogram())
}

/// Inverse CWT (`icwt`): band-limited least-squares inversion in the frequency domain, so
/// the part of the signal covered by the analysed frequencies is recovered exactly. With `band`
/// only rows inside `(f_lo, f_hi)` are used, which gives a wavelet band-pass reconstruction.
/// `add_mean` restores the mean removed by the forward transform.
pub fn icwt(c: &CwtCoeffs, band: Option<(f64, f64)>, add_mean: bool) -> Vec<f64> {
    let n = c.n_samples;
    let nfft = next_pow2(2 * n);
    let mut planner = FftPlanner::<f64>::new();
    let fft = planner.plan_fft_forward(nfft);
    let ifft = planner.plan_fft_inverse(nfft);
    let omega = fft_angular_frequencies(nfft, c.fs);
    let mut numerator = vec![Complex64::new(0.0, 0.0); nfft];
    let mut denominator = vec![0.0; nfft];
    for (fi, &scale) in c.scales_s.iter().enumerate() {
        if let Some((lo, hi)) = band {
            let f = c.freqs_hz[fi];
            if f < lo || f > hi {
                continue;
            }
        }
        let psi = scaled_response(c.wavelet, scale, &omega);
        let mut w: Vec<Complex64> = c.row(fi).to_vec();
        w.resize(nfft, Complex64::new(0.0, 0.0));
        fft.process(&mut w);
        for k in 0..nfft {
            numerator[k] += w[k] * psi[k];
            denominator[k] += psi[k] * psi[k];
        }
    }
    let d_max = denominator.iter().cloned().fold(0.0, f64::max);
    let floor = 1e-3 * d_max;
    let mut xf: Vec<Complex64> =
        numerator.iter().zip(&denominator).map(|(num, &den)| if den > floor { num / den } else { Complex64::new(0.0, 0.0) }).collect();
    ifft.process(&mut xf);
    let gain = if c.wavelet.is_analytic() { 2.0 } else { 1.0 } / nfft as f64;
    let offset = if add_mean { c.mean } else { 0.0 };
    xf.iter().take(n).map(|v| v.re * gain + offset).collect()
}

/// Wavelet coherence (`wcoherence`): rows = frequencies, columns = time. Returns the coherence
/// (0–1) and the phase difference (radians, y relative to x) after smoothing in time (Gaussian
/// of width equal to the scale) and across scales (boxcar of 0.6 octaves), as in Grinsted et al. 2004.
pub fn wcoherence(x: &[f64], y: &[f64], fs: f64, f_min: f64, f_max: f64, n_freqs: usize) -> DspResult<(CwtCoeffs, Vec<f64>, Vec<f64>)> {
    let (_, _, coherence, phase) = wcoherence_grid(x, y, fs, f_min, f_max, n_freqs, 1)?;
    let wx = cwt_complex(x, fs, CwtWavelet::Morlet, f_min, f_max, n_freqs)?;
    Ok((wx, coherence, phase))
}

/// Gaussian smoothing along time with standard deviation `sigma` samples (FFT convolution).
fn gaussian_smooth(x: &[f64], sigma: f64) -> Vec<f64> {
    let n = x.len();
    if sigma < 0.5 || n < 2 {
        return x.to_vec();
    }
    // a wide window sees no difference between the samples and the averages of short pieces
    let piece = (sigma / 24.0) as usize;
    if piece > 1 {
        // a last piece that is not full counts less, as the zeros behind the end do
        let coarse: Vec<f64> = x.chunks(piece).map(|c| c.iter().sum::<f64>() / piece as f64).collect();
        let smooth = gaussian_smooth(&coarse, sigma / piece as f64);
        let last = smooth.len() - 1;
        return (0..n)
            .map(|i| {
                // before the middle of the first piece and behind that of the last the line goes on
                let at = (i as f64 + 0.5) / piece as f64 - 0.5;
                let k = (at.max(0.0) as usize).min(last.saturating_sub(1));
                let f = at - k as f64;
                smooth[k] * (1.0 - f) + smooth[(k + 1).min(last)] * f
            })
            .collect();
    }
    let half = ((3.0 * sigma).ceil() as usize).min(n);
    let kernel: Vec<f64> = (0..=2 * half).map(|i| (-(i as f64 - half as f64).powi(2) / (2.0 * sigma * sigma)).exp()).collect();
    let ksum: f64 = kernel.iter().sum();
    let mut padded = x.to_vec();
    padded.extend(std::iter::repeat_n(0.0, half));
    let full = crate::filtana::fftfilt(&kernel, &padded);
    (0..n).map(|i| full[i + half] / ksum).collect()
}

/// Wavelet synchrosqueezed transform (`wsst`): the CWT energy is reassigned to the instantaneous
/// frequency estimated from the phase derivative, which sharpens ridges. Rows = frequencies
/// (same log-spaced grid as `cwt`), columns = time; values are magnitudes.
pub fn wsst(x: &[f64], fs: f64, f_min: f64, f_max: f64, n_freqs: usize) -> DspResult<Scalogram> {
    wsst_grid(x, fs, f_min, f_max, n_freqs, 1)
}

/// Scale → frequency (`scal2frq`): `fc / (scale · dt)`.
pub fn scal2frq(scale: f64, centre_frequency: f64, fs: f64) -> f64 {
    centre_frequency * fs / scale
}

// ---------------------------------------------------------------------------------------------
// Discrete wavelet families

#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash)]
pub enum Wavelet {
    Haar,
    /// Daubechies `dbN`, N = 2..=20 (db1 is Haar).
    Db(u8),
    /// Symlet `symN`, N = 2..=20.
    Sym(u8),
    /// Coiflet `coifN`, N = 1..=5.
    Coif(u8),
    /// Biorthogonal spline `biorNr.Nd` (1.1 1.3 1.5 2.2 2.4 2.6 2.8 3.1 3.3 3.5 3.7 3.9), the 9/7 `bior4.4`
    /// and the tabulated `bior5.5` and `bior6.8`.
    Bior(u8, u8),
    /// Reverse biorthogonal `rbioNr.Nd`: analysis and synthesis filters swapped.
    Rbio(u8, u8),
    /// Discrete Meyer wavelet: the 62-tap FIR approximation used by MATLAB and PyWavelets (`dmey`).
    Dmey,
    /// Fejér-Korovkin filters `fkN`, N in {4, 6, 8, 14, 18, 22} (Nielsen 2001): orthogonal filters
    /// closest to the ideal sinc lowpass for their length, as shipped by MATLAB.
    Fk(u8),
}

pub const FK_ORDERS: [u8; 6] = [4, 6, 8, 14, 18, 22];

pub const BIOR_ORDERS: [(u8, u8); 15] =
    [(1, 1), (1, 3), (1, 5), (2, 2), (2, 4), (2, 6), (2, 8), (3, 1), (3, 3), (3, 5), (3, 7), (3, 9), (4, 4), (5, 5), (6, 8)];

impl Wavelet {
    pub const DB_MAX: u8 = 20;
    pub const SYM_MAX: u8 = 20;
    pub const COIF_MAX: u8 = 5;

    /// Every supported wavelet name, in display order.
    pub fn all_names() -> Vec<String> {
        let mut names = vec!["haar".to_string()];
        names.extend((2..=Self::DB_MAX).map(|n| format!("db{n}")));
        names.extend((2..=Self::SYM_MAX).map(|n| format!("sym{n}")));
        names.extend((1..=Self::COIF_MAX).map(|n| format!("coif{n}")));
        names.extend(BIOR_ORDERS.iter().map(|(r, d)| format!("bior{r}.{d}")));
        names.extend(BIOR_ORDERS.iter().map(|(r, d)| format!("rbio{r}.{d}")));
        names.push("dmey".to_string());
        names.extend(FK_ORDERS.iter().map(|n| format!("fk{n}")));
        names
    }

    pub fn parse(s: &str) -> Option<Wavelet> {
        let s = s.trim().to_ascii_lowercase();
        if s == "haar" || s == "db1" || s == "sym1" {
            return Some(Wavelet::Haar);
        }
        if s == "dmey" || s == "meyer" {
            return Some(Wavelet::Dmey);
        }
        let number = |prefix: &str| -> Option<u8> { s.strip_prefix(prefix).and_then(|t| t.parse::<u8>().ok()) };
        if let Some(n) = number("db") {
            return (2..=Self::DB_MAX).contains(&n).then_some(Wavelet::Db(n));
        }
        if let Some(n) = number("sym") {
            return (2..=Self::SYM_MAX).contains(&n).then_some(Wavelet::Sym(n));
        }
        if let Some(n) = number("coif") {
            return (1..=Self::COIF_MAX).contains(&n).then_some(Wavelet::Coif(n));
        }
        if let Some(n) = number("fk") {
            return FK_ORDERS.contains(&n).then_some(Wavelet::Fk(n));
        }
        let pair = |prefix: &str| -> Option<(u8, u8)> {
            let rest = s.strip_prefix(prefix)?;
            let (a, b) = rest.split_once('.')?;
            Some((a.parse().ok()?, b.parse().ok()?))
        };
        if let Some(p) = pair("bior") {
            return BIOR_ORDERS.contains(&p).then_some(Wavelet::Bior(p.0, p.1));
        }
        if let Some(p) = pair("rbio") {
            return BIOR_ORDERS.contains(&p).then_some(Wavelet::Rbio(p.0, p.1));
        }
        None
    }

    pub fn name(&self) -> String {
        match self {
            Wavelet::Haar => "haar".into(),
            Wavelet::Db(n) => format!("db{n}"),
            Wavelet::Sym(n) => format!("sym{n}"),
            Wavelet::Coif(n) => format!("coif{n}"),
            Wavelet::Bior(r, d) => format!("bior{r}.{d}"),
            Wavelet::Rbio(r, d) => format!("rbio{r}.{d}"),
            Wavelet::Dmey => "dmey".into(),
            Wavelet::Fk(n) => format!("fk{n}"),
        }
    }

    pub fn is_orthogonal(&self) -> bool {
        !matches!(self, Wavelet::Bior(..) | Wavelet::Rbio(..))
    }

    /// Number of vanishing moments of the analysis wavelet (0 for the Meyer approximation, whose
    /// wavelet is band-limited rather than polynomial-cancelling).
    pub fn vanishing_moments(&self) -> usize {
        match self {
            Wavelet::Haar => 1,
            Wavelet::Db(n) | Wavelet::Sym(n) => *n as usize,
            Wavelet::Coif(n) => 2 * *n as usize,
            Wavelet::Bior(_, d) => *d as usize,
            Wavelet::Rbio(r, _) => *r as usize,
            Wavelet::Dmey => 0,
            // the Fejér-Korovkin design trades vanishing moments for frequency localisation
            Wavelet::Fk(_) => 1,
        }
    }

    /// The four filters (cached after the first computation).
    pub fn filters(&self) -> Arc<FilterBank> {
        static CACHE: OnceLock<Mutex<HashMap<Wavelet, Arc<FilterBank>>>> = OnceLock::new();
        let cache = CACHE.get_or_init(|| Mutex::new(HashMap::new()));
        if let Some(b) = cache.lock().ok().and_then(|m| m.get(self).cloned()) {
            return b;
        }
        let bank = Arc::new(compute_bank(*self));
        if let Ok(mut m) = cache.lock() {
            m.insert(*self, bank.clone());
        }
        bank
    }

    /// Reconstruction low-pass filter (scaling filter). For orthogonal wavelets it is the
    /// orthonormal scaling filter; for biorthogonal ones the synthesis low-pass.
    pub fn scaling_filter(&self) -> Vec<f64> {
        self.filters().rec_lo.clone()
    }

    pub fn filter_length(&self) -> usize {
        self.filters().len()
    }
}

impl Serialize for Wavelet {
    fn serialize<S: Serializer>(&self, serializer: S) -> Result<S::Ok, S::Error> {
        serializer.serialize_str(&self.name())
    }
}

impl<'de> Deserialize<'de> for Wavelet {
    fn deserialize<D: Deserializer<'de>>(deserializer: D) -> Result<Self, D::Error> {
        let s = String::deserialize(deserializer)?;
        Wavelet::parse(&s).ok_or_else(|| serde::de::Error::custom(format!("unknown wavelet '{s}'")))
    }
}

/// Analysis and synthesis filters of equal (even) length, PyWavelets/MATLAB orientation.
#[derive(Debug, Clone, PartialEq)]
pub struct FilterBank {
    pub dec_lo: Vec<f64>,
    pub dec_hi: Vec<f64>,
    pub rec_lo: Vec<f64>,
    pub rec_hi: Vec<f64>,
}

impl FilterBank {
    pub fn len(&self) -> usize {
        self.dec_lo.len()
    }
    pub fn is_empty(&self) -> bool {
        self.dec_lo.is_empty()
    }

    /// Bank of an orthogonal wavelet from its scaling (reconstruction low-pass) filter.
    pub fn orthogonal(rec_lo: Vec<f64>) -> FilterBank {
        let f = rec_lo.len();
        let dec_lo: Vec<f64> = rec_lo.iter().rev().copied().collect();
        let dec_hi: Vec<f64> = (0..f).map(|n| if n % 2 == 0 { -rec_lo[n] } else { rec_lo[n] }).collect();
        let rec_hi: Vec<f64> = (0..f).map(|n| if n % 2 == 0 { dec_lo[n] } else { -dec_lo[n] }).collect();
        FilterBank { dec_lo, dec_hi, rec_lo, rec_hi }
    }

    /// Bank of a biorthogonal wavelet from its two low-pass filters (already padded and aligned).
    pub fn biorthogonal(dec_lo: Vec<f64>, rec_lo: Vec<f64>) -> FilterBank {
        let f = dec_lo.len();
        let dec_hi: Vec<f64> = (0..f).map(|n| if n % 2 == 0 { -rec_lo[n] } else { rec_lo[n] }).collect();
        let rec_hi: Vec<f64> = (0..f).map(|n| if n % 2 == 0 { dec_lo[n] } else { -dec_lo[n] }).collect();
        FilterBank { dec_lo, dec_hi, rec_lo, rec_hi }
    }

    pub fn swapped(&self) -> FilterBank {
        FilterBank::biorthogonal(self.rec_lo.iter().rev().copied().collect(), self.dec_lo.iter().rev().copied().collect())
    }
}

fn compute_bank(w: Wavelet) -> FilterBank {
    match w {
        Wavelet::Haar => FilterBank::orthogonal(vec![FRAC_1_SQRT_2, FRAC_1_SQRT_2]),
        Wavelet::Db(n) => FilterBank::orthogonal(daubechies_filter(n as usize)),
        Wavelet::Sym(n) => FilterBank::orthogonal(symlet_filter(n as usize)),
        Wavelet::Coif(n) => FilterBank::orthogonal(coiflet_filter(n as usize)),
        Wavelet::Bior(r, d) => bior_bank(r as usize, d as usize),
        Wavelet::Rbio(r, d) => bior_bank(r as usize, d as usize).swapped(),
        Wavelet::Dmey => FilterBank::orthogonal(DMEY_SCALING.to_vec()),
        Wavelet::Fk(n) => FilterBank::orthogonal(fejer_korovkin_filter(n as usize)),
    }
}

/// Fejér-Korovkin scaling filters (reconstruction orientation), the values MATLAB's `wfilters`
/// returns for fk4 … fk22.
pub fn fejer_korovkin_filter(n: usize) -> Vec<f64> {
    match n {
        4 => FK4.to_vec(),
        6 => FK6.to_vec(),
        8 => FK8.to_vec(),
        14 => FK14.to_vec(),
        18 => FK18.to_vec(),
        _ => FK22.to_vec(),
    }
}

const FK4: [f64; 4] = [0.6539275555697653, 0.7532724928394876, 0.05317922877905983, -0.04616571481521773];

const FK6: [f64; 6] = [0.42791503242231016, 0.8129196431369072, 0.3563695110701871, -0.14643868127257706, -0.07717775740697011, 0.04062581442323791];

const FK8: [f64; 8] = [
    0.34923811186380005,
    0.7826836203840652,
    0.47526513507947105,
    -0.09968332845057322,
    -0.15997809743403002,
    0.043106668106516206,
    0.042581631677581805,
    -0.019000178853735904,
];

const FK14: [f64; 14] = [
    0.26037176929139555,
    0.6868914772395978,
    0.61155465395951,
    0.05142165414211901,
    -0.24561392816219155,
    -0.04857533908585522,
    0.1242825609215128,
    0.022226739622463063,
    -0.06399737303914159,
    -0.005074372549972841,
    0.029779711590378947,
    -0.0032974791527087145,
    -0.009270613374448225,
    0.003514100970435954,
];

const FK18: [f64; 18] = [
    0.22145151943603478,
    0.6335563639152353,
    0.6509831067841185,
    0.14234517892596557,
    -0.2461979800493989,
    -0.11362255154922184,
    0.12784845075735216,
    0.07070292322194538,
    -0.0752406228087068,
    -0.03972386789549205,
    0.045936604485891715,
    0.018695400679162633,
    -0.026632495643560083,
    -0.006157329255229695,
    0.013639313249151358,
    -0.000326360842339043,
    -0.004679884925355529,
    0.001635793887541841,
];

const FK22: [f64; 22] = [
    0.19389610779631125,
    0.5894521908887861,
    0.6700849628872521,
    0.21562984909589777,
    -0.22802885579566193,
    -0.16446571529687115,
    0.11154914369787786,
    0.11015526489790436,
    -0.06608451679874279,
    -0.07184168189863326,
    0.043542367599171634,
    0.04477521219914818,
    -0.029742880699434163,
    -0.025970873099505923,
    0.0202844860996141,
    0.012964249399753365,
    -0.012885990599754852,
    -0.0048384325999079525,
    0.007173803199863523,
    0.0003612855999931268,
    -0.002676991599949072,
    0.0008805773999832476,
];

fn binomial(n: usize, k: usize) -> f64 {
    let k = k.min(n - k);
    let mut r = 1.0;
    for i in 0..k {
        r = r * (n - i) as f64 / (i + 1) as f64;
    }
    r
}

fn poly_mul(a: &[f64], b: &[f64]) -> Vec<f64> {
    let mut out = vec![0.0; a.len() + b.len() - 1];
    for (i, &ai) in a.iter().enumerate() {
        for (j, &bj) in b.iter().enumerate() {
            out[i + j] += ai * bj;
        }
    }
    out
}

fn poly_mul_c(a: &[Complex64], b: &[Complex64]) -> Vec<Complex64> {
    let mut out = vec![Complex64::new(0.0, 0.0); a.len() + b.len() - 1];
    for (i, &ai) in a.iter().enumerate() {
        for (j, &bj) in b.iter().enumerate() {
            out[i + j] += ai * bj;
        }
    }
    out
}

/// Roots of the Daubechies half-band polynomial P(y) = Σ_{k<p} C(p−1+k, k) y^k.
fn halfband_roots(p: usize) -> Vec<Complex64> {
    let coeffs_desc: Vec<f64> = (0..p).rev().map(|k| binomial(p - 1 + k, k)).collect();
    crate::transforms::polynomial_roots(&coeffs_desc)
}

/// The two z-roots that correspond to y = sin²(ω/2): z + 1/z = 2 − 4y.
fn z_pair(y: Complex64) -> (Complex64, Complex64) {
    let part = 4.0 * y * (y - 1.0);
    let constant = 1.0 - 2.0 * y;
    let root = part.sqrt();
    (constant + root, constant - root)
}

/// Scaling filter from a chosen set of z-roots: √2-normalised (1+z)^p Π(z − z_k), reversed.
fn scaling_from_roots(p: usize, zs: &[Complex64]) -> Vec<f64> {
    let mut q = vec![Complex64::new(1.0, 0.0)];
    for &z in zs {
        q = poly_mul_c(&q, &[Complex64::new(1.0, 0.0), -z]);
    }
    let q_real: Vec<f64> = q.iter().map(|v| v.re).collect();
    let mut c = vec![1.0];
    for _ in 0..p {
        c = poly_mul(&c, &[1.0, 1.0]);
    }
    let mut h = poly_mul(&c, &q_real);
    let s: f64 = h.iter().sum();
    h.iter_mut().for_each(|v| *v *= SQRT_2 / s);
    h.reverse();
    h
}

/// Daubechies scaling filter of order p (2p taps), minimum phase (SciPy `daub`).
pub fn daubechies_filter(p: usize) -> Vec<f64> {
    if p <= 1 {
        return vec![FRAC_1_SQRT_2, FRAC_1_SQRT_2];
    }
    let zs: Vec<Complex64> = halfband_roots(p)
        .into_iter()
        .map(|y| {
            let (z1, z2) = z_pair(y);
            if z1.norm() < 1.0 { z2 } else { z1 }
        })
        .collect();
    scaling_from_roots(p, &zs)
}

/// Maximum deviation of the unwrapped phase of `h` from a straight line over 0..0.85π.
fn phase_nonlinearity(h: &[f64]) -> f64 {
    let grid = 256;
    let mut phases = Vec::with_capacity(grid);
    let mut ws = Vec::with_capacity(grid);
    let mut prev = 0.0;
    for i in 0..grid {
        let w = 0.85 * PI * i as f64 / (grid - 1) as f64;
        let mut acc = Complex64::new(0.0, 0.0);
        for (n, &hn) in h.iter().enumerate() {
            acc += Complex64::from_polar(hn, -w * n as f64);
        }
        let mut ph = acc.arg();
        if i > 0 {
            while ph - prev > PI {
                ph -= 2.0 * PI;
            }
            while ph - prev < -PI {
                ph += 2.0 * PI;
            }
        }
        prev = ph;
        phases.push(ph);
        ws.push(w);
    }
    // least-squares line
    let n = grid as f64;
    let sw: f64 = ws.iter().sum();
    let sp: f64 = phases.iter().sum();
    let sww: f64 = ws.iter().map(|w| w * w).sum();
    let swp: f64 = ws.iter().zip(&phases).map(|(w, p)| w * p).sum();
    let slope = (n * swp - sw * sp) / (n * sww - sw * sw);
    let intercept = (sp - slope * sw) / n;
    ws.iter().zip(&phases).map(|(w, p)| (p - (slope * w + intercept)).abs()).fold(0.0, f64::max)
}

/// Symlet scaling filter: the least-asymmetric choice among the 2^g root selections.
pub fn symlet_filter(p: usize) -> Vec<f64> {
    if p <= 3 {
        return daubechies_filter(p);
    }
    let roots = halfband_roots(p);
    let mut used = vec![false; roots.len()];
    // each group offers two alternatives (inside/outside the unit circle), real coefficients kept
    let mut groups: Vec<[Vec<Complex64>; 2]> = Vec::new();
    for i in 0..roots.len() {
        if used[i] {
            continue;
        }
        used[i] = true;
        let y = roots[i];
        let (z1, z2) = z_pair(y);
        if y.im.abs() < 1e-9 * (1.0 + y.re.abs()) {
            groups.push([vec![z1], vec![z2]]);
        } else {
            // partner: closest unused root to the conjugate
            let mut best = None;
            for j in 0..roots.len() {
                if !used[j] {
                    let d = (roots[j] - y.conj()).norm();
                    if best.map(|(_, bd)| d < bd).unwrap_or(true) {
                        best = Some((j, d));
                    }
                }
            }
            if let Some((j, _)) = best {
                used[j] = true;
            }
            groups.push([vec![z1, z1.conj()], vec![z2, z2.conj()]]);
        }
    }
    let g = groups.len();
    let mut best: Option<(f64, Vec<f64>)> = None;
    for mask in 0..(1usize << g) {
        let mut zs = Vec::new();
        for (k, group) in groups.iter().enumerate() {
            zs.extend(group[(mask >> k) & 1].iter().copied());
        }
        let h = scaling_from_roots(p, &zs);
        let score = phase_nonlinearity(&h);
        if best.as_ref().map(|(s, _)| score < s - 1e-9).unwrap_or(true) {
            best = Some((score, h));
        }
    }
    best.map(|(_, h)| h).unwrap_or_else(|| daubechies_filter(p))
}

/// Coiflet scaling filters (published tables, orthonormality verified in tests).
pub fn coiflet_filter(n: usize) -> Vec<f64> {
    if n >= 4 {
        // coif4 and coif5: Hatano's tables (as shipped by PyWavelets and MATLAB), stored divided by √2.
        let table: &[f64] = if n == 4 { &COIF4_TABLE } else { &COIF5_TABLE };
        return table.iter().map(|v| v * SQRT_2).collect();
    }
    let dec_lo: Vec<f64> = match n {
        1 => vec![-0.01565572813546454, -0.0727326195128539, 0.38486484686420286, 0.8525720202122554, 0.3378976624578092, -0.0727326195128539],
        2 => vec![
            -0.0007205494453645122,
            -0.0018232088707029932,
            0.0056114348193944995,
            0.023680171946334084,
            -0.0594344186464569,
            -0.0764885990783064,
            0.41700518442169254,
            0.8127236354455423,
            0.3861100668211622,
            -0.06737255472196302,
            -0.04146493678175915,
            0.016387336463522112,
        ],
        _ => vec![
            -3.459977283621256e-05,
            -7.098330313814125e-05,
            0.0004662169601128863,
            0.0011175187708906016,
            -0.0025745176887502236,
            -0.00900797613666158,
            0.015880544863615904,
            0.03455502757306163,
            -0.08230192710688598,
            -0.07179982161931202,
            0.42848347637761874,
            0.7937772226256206,
            0.4051769024096169,
            -0.06112339000267287,
            -0.0657719112818555,
            0.023452696141836267,
            0.007782596427325418,
            -0.003793512864491014,
        ],
    };
    dec_lo.into_iter().rev().collect()
}

/// coif4 reconstruction low-pass divided by √2 (24 taps).
const COIF4_TABLE: [f64; 24] = [
    0.0006309612114309468,
    -0.0011522251437699736,
    -0.005194525163470323,
    0.011362461483264823,
    0.018867238569563058,
    -0.057464241901927185,
    -0.03965265296244914,
    0.29366740501610067,
    0.5531264550395493,
    0.3071573096678857,
    -0.04711273752389572,
    -0.06803811467802057,
    0.02781363695846951,
    0.017735831422703085,
    -0.010756316155087249,
    -0.004001010844950535,
    0.0026526649135305,
    0.0008955939276952844,
    -0.0004165001950941709,
    -0.0001838296167136254,
    4.408022661597207e-05,
    2.208284691230833e-05,
    -2.3049191626765045e-06,
    -1.2621791799946222e-06,
];

/// coif5 reconstruction low-pass divided by √2 (30 taps).
const COIF5_TABLE: [f64; 30] = [
    -0.00014996452283459502,
    0.00025355275235803345,
    0.0015402867259952224,
    -0.002941078164035693,
    -0.007164112349410053,
    0.016552183306492888,
    0.01991901719798432,
    -0.06499837825472325,
    -0.03680255347446874,
    0.29809590145871917,
    0.5475082713540367,
    0.30970025907842036,
    -0.04386731482823616,
    -0.07464442013283971,
    0.029194692775280737,
    0.023104572277066842,
    -0.013971292686382005,
    -0.006476749751505861,
    0.004781116799130658,
    0.001719383484385504,
    -0.0011749479344135376,
    -0.0004508222400696236,
    0.00021344579750862916,
    9.924691139873534e-05,
    -2.9146843886221307e-05,
    -1.5040317981976858e-05,
    2.616809660013118e-06,
    1.4575029213551632e-06,
    -1.1481996499029798e-07,
    -6.791060677322356e-08,
];

/// Discrete Meyer FIR scaling filter (62 taps), reconstruction orientation.
const DMEY_SCALING: [f64; 62] = [
    -1.009999956941423e-12,
    8.519459636796214e-09,
    -1.111944952595278e-08,
    -1.0798819539621958e-08,
    6.066975741351135e-08,
    -1.0866516536735883e-07,
    8.200680650386481e-08,
    1.1783004497663934e-07,
    -5.506340565252278e-07,
    1.1307947017916706e-06,
    -1.489549216497156e-06,
    7.367572885903746e-07,
    3.20544191334478e-06,
    -1.6312699734552807e-05,
    6.554305930575149e-05,
    -0.0006011502343516092,
    -0.002704672124643725,
    0.002202534100911002,
    0.006045814097323304,
    -0.006387718318497156,
    -0.011061496392513451,
    0.015270015130934803,
    0.017423434103729693,
    -0.03213079399021176,
    -0.024348745906078023,
    0.0637390243228016,
    0.030655091960824263,
    -0.13284520043622938,
    -0.035087555656258346,
    0.44459300275757724,
    0.7445855923188063,
    0.44459300275757724,
    -0.035087555656258346,
    -0.13284520043622938,
    0.030655091960824263,
    0.0637390243228016,
    -0.024348745906078023,
    -0.03213079399021176,
    0.017423434103729693,
    0.015270015130934803,
    -0.011061496392513451,
    -0.006387718318497156,
    0.006045814097323304,
    0.002202534100911002,
    -0.002704672124643725,
    -0.0006011502343516092,
    6.554305930575149e-05,
    -1.6312699734552807e-05,
    3.20544191334478e-06,
    7.367572885903746e-07,
    -1.489549216497156e-06,
    1.1307947017916706e-06,
    -5.506340565252278e-07,
    1.1783004497663934e-07,
    8.200680650386481e-08,
    -1.0866516536735883e-07,
    6.066975741351135e-08,
    -1.0798819539621958e-08,
    -1.111944952595278e-08,
    8.519459636796214e-09,
    -1.009999956941423e-12,
    0.0,
];

/// `bior5.5`: tabulated synthesis (reconstruction) low-pass, 12 taps, PyWavelets alignment.
const BIOR55_REC: [f64; 12] = [
    0.013456709459118716,
    -0.002694966880111507,
    -0.13670658466432914,
    -0.09350469740093886,
    0.47680326579848425,
    0.8995061097486484,
    0.47680326579848425,
    -0.09350469740093886,
    -0.13670658466432914,
    -0.002694966880111507,
    0.013456709459118716,
    0.0,
];

/// `bior5.5`: tabulated analysis low-pass as stored by PyWavelets (reversed before use).
const BIOR55_DEC: [f64; 12] = [
    0.0,
    0.03968708834740544,
    0.007948108637240322,
    -0.05446378846823691,
    0.34560528195603346,
    0.7366601814282105,
    0.34560528195603346,
    -0.05446378846823691,
    0.007948108637240322,
    0.03968708834740544,
    0.0,
    0.0,
];

/// `bior6.8`: tabulated synthesis low-pass, 18 taps.
const BIOR68_REC: [f64; 18] = [
    0.0,
    0.0,
    0.0,
    0.014426282505624435,
    0.014467504896790148,
    -0.07872200106262882,
    -0.04036797903033992,
    0.41784910915027457,
    0.7589077294536541,
    0.41784910915027457,
    -0.04036797903033992,
    -0.07872200106262882,
    0.014467504896790148,
    0.014426282505624435,
    0.0,
    0.0,
    0.0,
    0.0,
];

/// `bior6.8`: tabulated analysis low-pass (reversed before use).
const BIOR68_DEC: [f64; 18] = [
    0.0019088317364812906,
    -0.0019142861290887667,
    -0.016990639867602342,
    0.01193456527972926,
    0.04973290349094079,
    -0.07726317316720414,
    -0.09405920349573646,
    0.4207962846098268,
    0.8259229974584023,
    0.4207962846098268,
    -0.09405920349573646,
    -0.07726317316720414,
    0.04973290349094079,
    0.01193456527972926,
    -0.016990639867602342,
    -0.0019142861290887667,
    0.0019088317364812906,
    0.0,
];

/// Symmetric filter placed into a zero-padded vector of length `len` with its centre at `centre`
/// (even-length filters use their left-centre tap).
fn pad_centre(f: &[f64], len: usize, centre: usize) -> Vec<f64> {
    let m = f.len();
    let offset = if m % 2 == 1 { centre - m / 2 } else { centre + 1 - m / 2 };
    let mut out = vec![0.0; len];
    out[offset..offset + m].copy_from_slice(f);
    out
}

/// Binomial (B-spline) low-pass ((1+z⁻¹)/2)^order, √2-normalised.
fn spline_filter(order: usize) -> Vec<f64> {
    (0..=order).map(|k| binomial(order, k) / 2f64.powi(order as i32) * SQRT_2).collect()
}

/// Half-band polynomial P_ℓ(y) expressed as a symmetric filter in z (y = (2 − z − z⁻¹)/4).
fn halfband_symmetric(ell: usize) -> Vec<f64> {
    let y = [-0.25, 0.5, -0.25];
    let mut p = vec![1.0];
    let mut ypow = vec![1.0];
    for k in 1..ell {
        ypow = poly_mul(&ypow, &y);
        let coeff = binomial(ell - 1 + k, k);
        let mut next = vec![0.0; ypow.len()];
        let off = (ypow.len() - p.len()) / 2;
        for (i, v) in p.iter().enumerate() {
            next[off + i] += v;
        }
        for (i, v) in ypow.iter().enumerate() {
            next[i] += coeff * v;
        }
        p = next;
    }
    p
}

fn bior_bank(nr: usize, nd: usize) -> FilterBank {
    if (nr, nd) == (5, 5) || (nr, nd) == (6, 8) {
        let (rec, dec): (&[f64], &[f64]) = if nr == 5 { (&BIOR55_REC, &BIOR55_DEC) } else { (&BIOR68_REC, &BIOR68_DEC) };
        return FilterBank::biorthogonal(dec.iter().rev().copied().collect(), rec.to_vec());
    }
    let (rec_raw, dec_raw) = if (nr, nd) == (4, 4) {
        cdf_97()
    } else {
        let rec = spline_filter(nr);
        let dec: Vec<f64> = poly_mul(&spline_filter(nd), &halfband_symmetric((nr + nd) / 2)).iter().map(|v| v).copied().collect();
        // spline_filter(nd) already carries √2; the half-band polynomial has unit DC gain
        (rec, dec)
    };
    let mut len = rec_raw.len().max(dec_raw.len());
    if len % 2 == 1 {
        len += 1;
    }
    let (rec_lo, dec_lo) = if rec_raw.len() % 2 == 1 {
        (pad_centre(&rec_raw, len, len / 2 - 1), pad_centre(&dec_raw, len, len / 2))
    } else {
        (pad_centre(&rec_raw, len, len / 2 - 1), pad_centre(&dec_raw, len, len / 2 - 1))
    };
    FilterBank::biorthogonal(dec_lo, rec_lo)
}

/// The CDF 9/7 pair (`bior4.4`): the degree-3 half-band remainder is split between the two
/// filters, the real root to the 7-tap synthesis filter and the complex pair to the 9-tap analysis filter.
fn cdf_97() -> (Vec<f64>, Vec<f64>) {
    let roots = halfband_roots(4);
    let y_minus = |c: Complex64| -> Vec<Complex64> { vec![Complex64::new(-0.25, 0.0), Complex64::new(0.5, 0.0) - c, Complex64::new(-0.25, 0.0)] };
    let spline4: Vec<f64> = (0..=4).map(|k| binomial(4, k) / 16.0).collect();
    let real_root = roots.iter().copied().find(|r| r.im.abs() < 1e-9).unwrap_or(Complex64::new(-0.342, 0.0));
    let complex: Vec<Complex64> = roots.iter().copied().filter(|r| r.im.abs() >= 1e-9).collect();
    let f7_factor: Vec<f64> = y_minus(real_root).iter().map(|v| v.re).collect();
    let mut f7 = poly_mul(&spline4, &f7_factor);
    let s7: f64 = f7.iter().sum();
    f7.iter_mut().for_each(|v| *v *= SQRT_2 / s7);
    let quad = poly_mul_c(&y_minus(complex[0]), &y_minus(complex[1]));
    let quad_real: Vec<f64> = quad.iter().map(|v| v.re).collect();
    let mut f9 = poly_mul(&spline4, &quad_real);
    let s9: f64 = f9.iter().sum();
    f9.iter_mut().for_each(|v| *v *= SQRT_2 / s9);
    (f7, f9)
}

// ---------------------------------------------------------------------------------------------
// Extension modes and single-level transforms

/// Signal extension at the borders (MATLAB `dwtmode`, PyWavelets `mode`).
#[derive(Debug, Clone, Copy, PartialEq, Eq, Serialize, Deserialize, Default)]
#[serde(rename_all = "snake_case")]
pub enum Extension {
    /// Periodic with the signal length rounded up to even: the most compact representation (`per`).
    #[default]
    Periodic,
    /// Half-point symmetric: … x1 x0 | x0 x1 … (`sym`, `symh`).
    Symmetric,
    /// Whole-point symmetric: … x2 x1 | x0 x1 … (`symw`, `reflect`).
    Reflect,
    /// Zero padding (`zpd`).
    Zero,
    /// Repeat the end samples (`sp0`).
    Constant,
    /// Continue the first derivative (`sp1`).
    Smooth,
    /// Half-point antisymmetric (`asym`).
    Antisymmetric,
    /// Plain periodic without the even-length trick (`ppd`): like `Symmetric` sizes.
    PeriodicPadded,
}

impl Extension {
    pub const ALL: [Extension; 8] = [
        Extension::Periodic,
        Extension::Symmetric,
        Extension::Reflect,
        Extension::Zero,
        Extension::Constant,
        Extension::Smooth,
        Extension::Antisymmetric,
        Extension::PeriodicPadded,
    ];

    pub fn parse(s: &str) -> Option<Extension> {
        match s.trim().to_ascii_lowercase().as_str() {
            "per" | "periodic" | "periodization" | "periodisation" => Some(Extension::Periodic),
            "sym" | "symh" | "symmetric" => Some(Extension::Symmetric),
            "symw" | "reflect" => Some(Extension::Reflect),
            "zpd" | "zero" | "zeros" => Some(Extension::Zero),
            "sp0" | "constant" => Some(Extension::Constant),
            "sp1" | "smooth" => Some(Extension::Smooth),
            "asym" | "asymh" | "antisymmetric" => Some(Extension::Antisymmetric),
            "ppd" | "periodic_padded" => Some(Extension::PeriodicPadded),
            _ => None,
        }
    }

    pub fn name(&self) -> &'static str {
        match self {
            Extension::Periodic => "per",
            Extension::Symmetric => "sym",
            Extension::Reflect => "symw",
            Extension::Zero => "zpd",
            Extension::Constant => "sp0",
            Extension::Smooth => "sp1",
            Extension::Antisymmetric => "asym",
            Extension::PeriodicPadded => "ppd",
        }
    }

    /// Sample `k` of the extended signal (k may be negative or ≥ n).
    pub fn sample(&self, x: &[f64], k: i64) -> f64 {
        let n = x.len() as i64;
        if n == 0 {
            return 0.0;
        }
        if (0..n).contains(&k) {
            return x[k as usize];
        }
        match self {
            Extension::Zero => 0.0,
            Extension::Periodic | Extension::PeriodicPadded => x[k.rem_euclid(n) as usize],
            Extension::Symmetric => {
                let period = 2 * n;
                let mut kk = k.rem_euclid(period);
                if kk >= n {
                    kk = period - 1 - kk;
                }
                x[kk as usize]
            }
            Extension::Reflect => {
                if n == 1 {
                    return x[0];
                }
                let period = 2 * n - 2;
                let mut kk = k.rem_euclid(period);
                if kk >= n {
                    kk = period - kk;
                }
                x[kk as usize]
            }
            Extension::Constant => {
                if k < 0 {
                    x[0]
                } else {
                    x[(n - 1) as usize]
                }
            }
            Extension::Smooth => {
                if n == 1 {
                    return x[0];
                }
                if k < 0 {
                    x[0] + (x[0] - x[1]) * (-k) as f64
                } else {
                    x[(n - 1) as usize] + (x[(n - 1) as usize] - x[(n - 2) as usize]) * (k - n + 1) as f64
                }
            }
            Extension::Antisymmetric => {
                let period = 2 * n;
                let mut kk = k.rem_euclid(period);
                let mut sign = 1.0;
                if kk >= n {
                    kk = period - 1 - kk;
                    sign = -1.0;
                }
                sign * x[kk as usize]
            }
        }
    }
}

/// Extend a signal by `left` and `right` samples (`wextend`).
pub fn wextend(x: &[f64], mode: Extension, left: usize, right: usize) -> Vec<f64> {
    (-(left as i64)..(x.len() + right) as i64).map(|k| mode.sample(x, k)).collect()
}

/// Number of coefficients one DWT level produces from `n` samples.
pub fn dwt_coeff_len(n: usize, filter_len: usize, mode: Extension) -> usize {
    match mode {
        Extension::Periodic => n.div_ceil(2),
        _ => (n + filter_len - 1) / 2,
    }
}

/// One level of the DWT: approximation and detail coefficients.
pub fn dwt(x: &[f64], bank: &FilterBank, mode: Extension) -> (Vec<f64>, Vec<f64>) {
    let f = bank.len();
    match mode {
        Extension::Periodic => {
            let mut xe = x.to_vec();
            if xe.len() % 2 == 1 {
                xe.push(*x.last().unwrap_or(&0.0));
            }
            let n = xe.len();
            let half = n / 2;
            let mut ca = vec![0.0; half];
            let mut cd = vec![0.0; half];
            for i in 0..half {
                let mut sa = 0.0;
                let mut sd = 0.0;
                for j in 0..f {
                    let k = (2 * i as i64 + 1 + (f / 2) as i64 - j as i64).rem_euclid(n as i64) as usize;
                    sa += bank.dec_lo[j] * xe[k];
                    sd += bank.dec_hi[j] * xe[k];
                }
                ca[i] = sa;
                cd[i] = sd;
            }
            (ca, cd)
        }
        _ => {
            let n_out = dwt_coeff_len(x.len(), f, mode);
            let mut ca = vec![0.0; n_out];
            let mut cd = vec![0.0; n_out];
            for i in 0..n_out {
                let mut sa = 0.0;
                let mut sd = 0.0;
                for j in 0..f {
                    let v = mode.sample(x, 2 * i as i64 + 1 - j as i64);
                    sa += bank.dec_lo[j] * v;
                    sd += bank.dec_hi[j] * v;
                }
                ca[i] = sa;
                cd[i] = sd;
            }
            (ca, cd)
        }
    }
}

/// Inverse of one DWT level, cropped to `n_out` samples. Missing details are treated as zero.
pub fn idwt(ca: &[f64], cd: &[f64], bank: &FilterBank, mode: Extension, n_out: usize) -> Vec<f64> {
    let f = bank.len();
    let nc = ca.len().max(cd.len());
    let get = |v: &[f64], i: usize| if i < v.len() { v[i] } else { 0.0 };
    match mode {
        Extension::Periodic => {
            let n = 2 * nc;
            let mut out = vec![0.0; n];
            for i in 0..nc {
                let a = get(ca, i);
                let d = get(cd, i);
                for j in 0..f {
                    let k = (2 * i as i64 + 1 + (f / 2) as i64 - j as i64).rem_euclid(n as i64) as usize;
                    out[k] += bank.rec_lo[f - 1 - j] * a + bank.rec_hi[f - 1 - j] * d;
                }
            }
            out.truncate(n_out);
            out
        }
        _ => {
            let total = (2 * nc + 2).saturating_sub(f);
            let mut out = vec![0.0; total.max(n_out)];
            for i in 0..nc {
                let a = get(ca, i);
                let d = get(cd, i);
                for j in 0..f {
                    // out[k] with k = 2i + j − (f − 2)
                    let k = 2 * i as i64 + j as i64 - (f as i64 - 2);
                    if k >= 0 && (k as usize) < out.len() {
                        out[k as usize] += a * bank.rec_lo[j] + d * bank.rec_hi[j];
                    }
                }
            }
            out.truncate(n_out);
            out
        }
    }
}

// ---------------------------------------------------------------------------------------------
// Multilevel DWT

/// Multilevel DWT coefficients: `details[0]` is the finest level.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct DwtCoeffs {
    pub wavelet: Wavelet,
    #[serde(default)]
    pub mode: Extension,
    pub approximation: Vec<f64>,
    pub details: Vec<Vec<f64>>,
    /// Signal length at the input of each level (`lengths[0]` is the original length).
    pub lengths: Vec<usize>,
}

impl DwtCoeffs {
    pub fn levels(&self) -> usize {
        self.details.len()
    }
    /// Detail coefficients of level `level` (1 = finest), as MATLAB `detcoef`.
    pub fn detail(&self, level: usize) -> Option<&[f64]> {
        self.details.get(level.checked_sub(1)?).map(|v| v.as_slice())
    }
    /// All coefficients concatenated coarsest first (MATLAB `wavedec` layout `[cA_J, cD_J, …, cD_1]`) with the bookkeeping vector.
    pub fn flatten(&self) -> (Vec<f64>, Vec<usize>) {
        let mut out = self.approximation.clone();
        let mut book = vec![self.approximation.len()];
        for d in self.details.iter().rev() {
            out.extend_from_slice(d);
            book.push(d.len());
        }
        book.push(self.lengths[0]);
        (out, book)
    }
}

/// Largest useful decomposition level (MATLAB `wmaxlev`).
pub fn max_level(n: usize, w: Wavelet) -> usize {
    let l = w.filter_length();
    if n < l {
        return 0;
    }
    ((n as f64 / (l as f64 - 1.0)).log2().floor() as usize).max(1)
}

/// Multilevel decomposition with periodic extension (compact, orthogonal).
pub fn wavedec(x: &[f64], w: Wavelet, levels: usize) -> DspResult<DwtCoeffs> {
    wavedec_mode(x, w, levels, Extension::Periodic)
}

/// Multilevel decomposition (`wavedec`) with a chosen extension mode.
pub fn wavedec_mode(x: &[f64], w: Wavelet, levels: usize, mode: Extension) -> DspResult<DwtCoeffs> {
    if x.len() < 4 {
        return Err(DspError::TooShort { needed: 4, got: x.len() });
    }
    let levels = levels.clamp(1, max_level(x.len(), w).max(1));
    let bank = w.filters();
    let mut cur = x.to_vec();
    let mut details = Vec::new();
    let mut lengths = Vec::new();
    for _ in 0..levels {
        lengths.push(cur.len());
        let (ca, cd) = dwt(&cur, &bank, mode);
        details.push(cd);
        cur = ca;
    }
    Ok(DwtCoeffs { wavelet: w, mode, approximation: cur, details, lengths })
}

/// Multilevel reconstruction (`waverec`).
pub fn waverec(c: &DwtCoeffs) -> Vec<f64> {
    let bank = c.wavelet.filters();
    let mut cur = c.approximation.clone();
    for (level, cd) in c.details.iter().enumerate().rev() {
        cur = idwt(&cur, cd, &bank, c.mode, c.lengths[level]);
    }
    cur
}

/// Which part of a decomposition to reconstruct on its own.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum Component {
    Approximation,
    /// Detail level, 1 = finest.
    Detail(usize),
}

/// Reconstruct a single component at the original sampling rate (`wrcoef`).
pub fn reconstruct_component(c: &DwtCoeffs, component: Component) -> Vec<f64> {
    let mut only = c.clone();
    match component {
        Component::Approximation => only.details.iter_mut().for_each(|d| d.iter_mut().for_each(|v| *v = 0.0)),
        Component::Detail(level) => {
            only.approximation.iter_mut().for_each(|v| *v = 0.0);
            for (j, d) in only.details.iter_mut().enumerate() {
                if j + 1 != level {
                    d.iter_mut().for_each(|v| *v = 0.0);
                }
            }
        }
    }
    waverec(&only)
}

/// Approximation coefficients at a shallower level than the decomposition (`appcoef`).
pub fn appcoef(c: &DwtCoeffs, level: usize) -> Vec<f64> {
    let bank = c.wavelet.filters();
    let mut cur = c.approximation.clone();
    let total = c.details.len();
    for lvl in (level..total).rev() {
        cur = idwt(&cur, &c.details[lvl], &bank, c.mode, c.lengths[lvl]);
    }
    cur
}

/// Energy per level (details finest→coarsest, then approximation), as fractions of the total.
pub fn energy_by_level(c: &DwtCoeffs) -> Vec<f64> {
    let mut e: Vec<f64> = c.details.iter().map(|d| d.iter().map(|v| v * v).sum::<f64>()).collect();
    e.push(c.approximation.iter().map(|v| v * v).sum::<f64>());
    let total: f64 = e.iter().sum::<f64>().max(1e-300);
    e.iter().map(|v| v / total).collect()
}

// ---------------------------------------------------------------------------------------------
// Thresholding and denoising

/// Threshold selection rule (MATLAB `thselect`).
#[derive(Debug, Clone, Copy, PartialEq, Eq, Serialize, Deserialize)]
#[serde(rename_all = "snake_case")]
pub enum ThresholdRule {
    /// Universal threshold √(2 ln n) (`sqtwolog`).
    Universal,
    /// Stein's unbiased risk estimate (`rigrsure`).
    Rigrsure,
    /// Heuristic mix of the two (`heursure`).
    Heursure,
    /// Minimax (`minimaxi`).
    Minimaxi,
    /// BayesShrink (MATLAB `wdenoise` method "Bayes"): per level, σ²/σ_x with
    /// σ_x² = max(var(d) − σ², 0); all coefficients are removed when the level looks like pure noise.
    Bayes,
}

impl ThresholdRule {
    pub fn parse(s: &str) -> Option<ThresholdRule> {
        match s.trim().to_ascii_lowercase().as_str() {
            "universal" | "sqtwolog" | "visushrink" => Some(ThresholdRule::Universal),
            "rigrsure" | "sure" => Some(ThresholdRule::Rigrsure),
            "heursure" => Some(ThresholdRule::Heursure),
            "minimaxi" | "minimax" => Some(ThresholdRule::Minimaxi),
            "bayes" | "bayesshrink" => Some(ThresholdRule::Bayes),
            _ => None,
        }
    }
    pub fn name(&self) -> &'static str {
        match self {
            ThresholdRule::Universal => "sqtwolog",
            ThresholdRule::Rigrsure => "rigrsure",
            ThresholdRule::Heursure => "heursure",
            ThresholdRule::Minimaxi => "minimaxi",
            ThresholdRule::Bayes => "bayes",
        }
    }
}

/// How the noise level is estimated across levels (MATLAB `wden` SCAL).
#[derive(Debug, Clone, Copy, PartialEq, Eq, Serialize, Deserialize)]
#[serde(rename_all = "snake_case")]
pub enum NoiseScale {
    /// No rescaling: unit noise assumed (`one`).
    One,
    /// One estimate from the finest detail level (`sln`).
    Sln,
    /// One estimate per level (`mln`).
    Mln,
}

impl NoiseScale {
    pub fn parse(s: &str) -> Option<NoiseScale> {
        match s.trim().to_ascii_lowercase().as_str() {
            "one" => Some(NoiseScale::One),
            "sln" | "single" => Some(NoiseScale::Sln),
            "mln" | "multi" | "level" => Some(NoiseScale::Mln),
            _ => None,
        }
    }
}

/// Hard or soft thresholding of one value (`wthresh`).
pub fn wthresh(v: f64, t: f64, soft: bool) -> f64 {
    if soft {
        if v > t {
            v - t
        } else if v < -t {
            v + t
        } else {
            0.0
        }
    } else if v.abs() > t {
        v
    } else {
        0.0
    }
}

/// Robust noise standard deviation from coefficients: median(|d|)/0.6745 (`wnoisest`).
pub fn wnoisest(d: &[f64]) -> f64 {
    if d.is_empty() {
        return 0.0;
    }
    let mut abs: Vec<f64> = d.iter().map(|v| v.abs()).collect();
    abs.sort_by(|a, b| a.total_cmp(b));
    let m = abs.len();
    let median = if m % 2 == 1 { abs[m / 2] } else { 0.5 * (abs[m / 2 - 1] + abs[m / 2]) };
    median / 0.6745
}

/// Threshold for unit-variance noise coefficients (`thselect`).
pub fn thselect(coeffs: &[f64], rule: ThresholdRule) -> f64 {
    let n = coeffs.len();
    if n == 0 {
        return 0.0;
    }
    let nf = n as f64;
    let universal = (2.0 * nf.ln()).sqrt();
    match rule {
        ThresholdRule::Universal => universal,
        ThresholdRule::Minimaxi => {
            if n <= 32 {
                0.0
            } else {
                0.3936 + 0.1829 * (nf.ln() / 2f64.ln())
            }
        }
        ThresholdRule::Rigrsure => sure_threshold(coeffs),
        ThresholdRule::Heursure => {
            let energy: f64 = coeffs.iter().map(|v| v * v).sum::<f64>() / nf - 1.0;
            let crit = (nf.ln() / 2f64.ln()).powf(1.5) / nf.sqrt();
            if energy < crit { universal } else { sure_threshold(coeffs).min(universal) }
        }
        ThresholdRule::Bayes => {
            // coefficients are already scaled to unit noise variance
            let var_y: f64 = coeffs.iter().map(|v| v * v).sum::<f64>() / nf;
            let sigma_x = (var_y - 1.0).max(0.0).sqrt();
            if sigma_x > 0.0 { 1.0 / sigma_x } else { coeffs.iter().map(|v| v.abs()).fold(0.0, f64::max) }
        }
    }
}

/// Stein's unbiased risk threshold: minimises the SURE risk over the candidate set |coeffs|.
fn sure_threshold(coeffs: &[f64]) -> f64 {
    let n = coeffs.len();
    let mut sq: Vec<f64> = coeffs.iter().map(|v| v * v).collect();
    sq.sort_by(|a, b| a.total_cmp(b));
    let mut cumulative = 0.0;
    let mut best = (f64::INFINITY, 0.0);
    for (k, &s) in sq.iter().enumerate() {
        cumulative += s;
        // risk(t) = n − 2·#(|x| ≤ t) + Σ min(x², t²), with t² = s and #(≤) = k + 1
        let risk = n as f64 - 2.0 * (k + 1) as f64 + cumulative + (n - k - 1) as f64 * s;
        if risk < best.0 {
            best = (risk, s.sqrt());
        }
    }
    best.1
}

/// Wavelet denoising (`wden`): threshold every detail level with the chosen rule, hard or soft,
/// and the chosen noise scaling. `threshold_scale` multiplies the selected threshold (1 = MATLAB).
pub fn wden(
    x: &[f64],
    w: Wavelet,
    levels: usize,
    mode: Extension,
    rule: ThresholdRule,
    soft: bool,
    noise: NoiseScale,
    threshold_scale: f64,
) -> DspResult<(Vec<f64>, Vec<f64>)> {
    let mut c = wavedec_mode(x, w, levels, mode)?;
    let sigma_finest = wnoisest(&c.details[0]);
    let mut thresholds = Vec::with_capacity(c.details.len());
    for d in c.details.iter_mut() {
        let sigma = match noise {
            NoiseScale::One => 1.0,
            NoiseScale::Sln => sigma_finest,
            NoiseScale::Mln => wnoisest(d),
        };
        let t = if sigma > 0.0 {
            let normalised: Vec<f64> = d.iter().map(|v| v / sigma).collect();
            sigma * thselect(&normalised, rule) * threshold_scale
        } else {
            0.0
        };
        thresholds.push(t);
        for v in d.iter_mut() {
            *v = wthresh(*v, t, soft);
        }
    }
    Ok((waverec(&c), thresholds))
}

/// Wavelet denoising with the universal threshold σ√(2 ln n), σ from the finest detail MAD
/// (soft thresholding, periodic extension). Kept for the existing blocks.
pub fn denoise(x: &[f64], w: Wavelet, levels: usize, threshold_scale: f64) -> DspResult<Vec<f64>> {
    wden(x, w, levels, Extension::Periodic, ThresholdRule::Universal, true, NoiseScale::Sln, threshold_scale).map(|(y, _)| y)
}

/// Remove the baseline by zeroing the approximation coefficients at the given level.
pub fn remove_baseline(x: &[f64], w: Wavelet, levels: usize) -> DspResult<Vec<f64>> {
    let mut c = wavedec(x, w, levels)?;
    for v in c.approximation.iter_mut() {
        *v = 0.0;
    }
    Ok(waverec(&c))
}

// ---------------------------------------------------------------------------------------------
// Entropy (wentropy)

#[derive(Debug, Clone, Copy, PartialEq)]
pub enum Entropy {
    Shannon,
    LogEnergy,
    Threshold(f64),
    Sure(f64),
    Norm(f64),
}

impl Entropy {
    pub fn parse(name: &str, parameter: f64) -> Option<Entropy> {
        match name.trim().to_ascii_lowercase().as_str() {
            "shannon" => Some(Entropy::Shannon),
            "log_energy" | "logenergy" | "log energy" => Some(Entropy::LogEnergy),
            "threshold" => Some(Entropy::Threshold(parameter)),
            "sure" => Some(Entropy::Sure(parameter)),
            "norm" => Some(Entropy::Norm(parameter)),
            _ => None,
        }
    }
}

/// Additive entropy of a coefficient vector (MATLAB `wentropy` conventions).
pub fn wentropy(s: &[f64], kind: Entropy) -> f64 {
    match kind {
        Entropy::Shannon => -s.iter().filter(|v| **v != 0.0).map(|v| v * v * (v * v).ln()).sum::<f64>(),
        Entropy::LogEnergy => s.iter().filter(|v| **v != 0.0).map(|v| (v * v).ln()).sum::<f64>(),
        Entropy::Threshold(p) => s.iter().filter(|v| v.abs() > p).count() as f64,
        Entropy::Sure(p) => {
            let n = s.len() as f64;
            let below = s.iter().filter(|v| v.abs() <= p).count() as f64;
            n - below + s.iter().map(|v| (v * v).min(p * p)).sum::<f64>()
        }
        Entropy::Norm(p) => s.iter().map(|v| v.abs().powf(p)).sum::<f64>(),
    }
}

// ---------------------------------------------------------------------------------------------
// MODWT, SWT

/// Maximal-overlap DWT (`modwt`, Percival & Walden): `levels + 1` rows of length n,
/// wavelet coefficients W1..WJ (finest first) then the scaling coefficients VJ. Orthogonal wavelets only.
pub fn modwt(x: &[f64], w: Wavelet, levels: usize) -> DspResult<Vec<Vec<f64>>> {
    if !w.is_orthogonal() {
        return Err(DspError::InvalidArgument("modwt needs an orthogonal wavelet (db, sym, coif, haar)".into()));
    }
    let n = x.len();
    if n < 4 {
        return Err(DspError::TooShort { needed: 4, got: n });
    }
    let bank = w.filters();
    let f = bank.len();
    let levels = levels.max(1).min(((n as f64).log2().floor() as usize).max(1));
    let g: Vec<f64> = bank.dec_lo.iter().map(|v| v / SQRT_2).collect();
    let h: Vec<f64> = bank.dec_hi.iter().map(|v| v / SQRT_2).collect();
    let mut v_prev = x.to_vec();
    let mut rows = Vec::with_capacity(levels + 1);
    for j in 1..=levels {
        let stride = 1i64 << (j - 1);
        let mut wj = vec![0.0; n];
        let mut vj = vec![0.0; n];
        for t in 0..n {
            let mut sw = 0.0;
            let mut sv = 0.0;
            for l in 0..f {
                let idx = (t as i64 - stride * l as i64).rem_euclid(n as i64) as usize;
                sw += h[l] * v_prev[idx];
                sv += g[l] * v_prev[idx];
            }
            wj[t] = sw;
            vj[t] = sv;
        }
        rows.push(wj);
        v_prev = vj;
    }
    rows.push(v_prev);
    Ok(rows)
}

/// Inverse MODWT (`imodwt`).
pub fn imodwt(rows: &[Vec<f64>], w: Wavelet) -> DspResult<Vec<f64>> {
    if rows.len() < 2 {
        return Err(DspError::InvalidArgument("imodwt needs at least one wavelet row and the scaling row".into()));
    }
    let bank = w.filters();
    let f = bank.len();
    let g: Vec<f64> = bank.dec_lo.iter().map(|v| v / SQRT_2).collect();
    let h: Vec<f64> = bank.dec_hi.iter().map(|v| v / SQRT_2).collect();
    let levels = rows.len() - 1;
    let n = rows[0].len();
    let mut v = rows[levels].clone();
    for j in (1..=levels).rev() {
        let stride = 1i64 << (j - 1);
        let wj = &rows[j - 1];
        let mut prev = vec![0.0; n];
        for t in 0..n {
            let mut s = 0.0;
            for l in 0..f {
                let idx = (t as i64 + stride * l as i64).rem_euclid(n as i64) as usize;
                s += h[l] * wj[idx] + g[l] * v[idx];
            }
            prev[t] = s;
        }
        v = prev;
    }
    Ok(v)
}

/// Multiresolution analysis from the MODWT (`modwtmra`): details D1..DJ then the smooth SJ,
/// each at the original rate and zero-phase aligned; they sum to the signal.
pub fn modwtmra(rows: &[Vec<f64>], w: Wavelet) -> DspResult<Vec<Vec<f64>>> {
    let levels = rows.len().saturating_sub(1);
    let mut out = Vec::with_capacity(rows.len());
    for keep in 0..rows.len() {
        let only: Vec<Vec<f64>> = rows.iter().enumerate().map(|(i, r)| if i == keep { r.clone() } else { vec![0.0; r.len()] }).collect();
        out.push(imodwt(&only, w)?);
    }
    let _ = levels;
    Ok(out)
}

/// Wavelet variance per level from MODWT coefficients (`modwtvar`, unbiased: boundary
/// coefficients excluded when enough remain).
pub fn modwtvar(rows: &[Vec<f64>], filter_len: usize) -> Vec<f64> {
    let levels = rows.len().saturating_sub(1);
    (0..levels)
        .map(|j| {
            let row = &rows[j];
            let lj = ((1usize << (j + 1)) - 1) * (filter_len - 1) + 1;
            let usable: Vec<f64> = if row.len() > lj + 4 { row[lj - 1..].to_vec() } else { row.clone() };
            usable.iter().map(|v| v * v).sum::<f64>() / usable.len().max(1) as f64
        })
        .collect()
}

/// Stationary wavelet transform (`swt`): undecimated coefficients with the standard (√2-summing)
/// filters, so level j equals the MODWT scaled by 2^(j/2). Any length is accepted (periodic extension).
pub fn swt(x: &[f64], w: Wavelet, levels: usize) -> DspResult<Vec<Vec<f64>>> {
    let mut rows = modwt(x, w, levels)?;
    let j_max = rows.len() - 1;
    for (j, row) in rows.iter_mut().enumerate() {
        let level = if j == j_max { j_max } else { j + 1 };
        let gain = SQRT_2.powi(level as i32);
        row.iter_mut().for_each(|v| *v *= gain);
    }
    Ok(rows)
}

/// Inverse stationary wavelet transform (`iswt`).
pub fn iswt(rows: &[Vec<f64>], w: Wavelet) -> DspResult<Vec<f64>> {
    let j_max = rows.len().saturating_sub(1);
    let scaled: Vec<Vec<f64>> = rows
        .iter()
        .enumerate()
        .map(|(j, row)| {
            let level = if j == j_max { j_max } else { j + 1 };
            let gain = SQRT_2.powi(level as i32);
            row.iter().map(|v| v / gain).collect()
        })
        .collect();
    imodwt(&scaled, w)
}

// ---------------------------------------------------------------------------------------------
// Wavelet packets

/// A full wavelet packet tree to `depth` levels (`wpdec`). Node (level, position) in natural
/// order is stored at index `2^level − 1 + position`.
#[derive(Debug, Clone)]
pub struct PacketTree {
    pub wavelet: Wavelet,
    pub mode: Extension,
    pub depth: usize,
    pub nodes: Vec<Vec<f64>>,
    pub n_samples: usize,
}

impl PacketTree {
    pub fn index(level: usize, position: usize) -> usize {
        (1usize << level) - 1 + position
    }
    pub fn node(&self, level: usize, position: usize) -> &[f64] {
        &self.nodes[Self::index(level, position)]
    }
    /// Frequency (sequency) order of the leaves of `level`: the natural position that occupies
    /// each frequency slot from low to high (Gray-code ordering).
    pub fn frequency_order(level: usize) -> Vec<usize> {
        let n = 1usize << level;
        (0..n).map(|k| k ^ (k >> 1)).collect()
    }
    /// Frequency band (Hz) of node (level, position) in natural order.
    pub fn band_hz(level: usize, position: usize, fs: f64) -> (f64, f64) {
        let n = 1usize << level;
        let order = Self::frequency_order(level);
        let slot = order.iter().position(|&p| p == position).unwrap_or(position);
        let width = fs / 2.0 / n as f64;
        (slot as f64 * width, (slot + 1) as f64 * width)
    }
}

pub fn wpdec(x: &[f64], w: Wavelet, depth: usize, mode: Extension) -> DspResult<PacketTree> {
    if x.len() < 4 {
        return Err(DspError::TooShort { needed: 4, got: x.len() });
    }
    let depth = depth.clamp(1, max_level(x.len(), w).max(1));
    let bank = w.filters();
    let total = (1usize << (depth + 1)) - 1;
    let mut nodes: Vec<Vec<f64>> = vec![Vec::new(); total];
    nodes[0] = x.to_vec();
    for level in 0..depth {
        for position in 0..(1usize << level) {
            let parent = PacketTree::index(level, position);
            let (lo, hi) = dwt(&nodes[parent], &bank, mode);
            nodes[PacketTree::index(level + 1, 2 * position)] = lo;
            nodes[PacketTree::index(level + 1, 2 * position + 1)] = hi;
        }
    }
    Ok(PacketTree { wavelet: w, mode, depth, nodes, n_samples: x.len() })
}

/// Reconstruct the signal from a set of nodes (level, position); other nodes are treated as zero
/// (`wprec`/`wprcoef`). Passing all leaves of one level returns the original signal.
pub fn wprec(tree: &PacketTree, keep: &[(usize, usize)]) -> Vec<f64> {
    let bank = tree.wavelet.filters();
    let total = tree.nodes.len();
    let mut work: Vec<Option<Vec<f64>>> = vec![None; total];
    for &(level, position) in keep {
        if level <= tree.depth {
            let idx = PacketTree::index(level, position);
            if idx < total {
                work[idx] = Some(tree.nodes[idx].clone());
            }
        }
    }
    for level in (0..tree.depth).rev() {
        for position in 0..(1usize << level) {
            let parent = PacketTree::index(level, position);
            let left = PacketTree::index(level + 1, 2 * position);
            let right = PacketTree::index(level + 1, 2 * position + 1);
            if work[left].is_none() && work[right].is_none() {
                continue;
            }
            let n_out = tree.nodes[parent].len();
            let zeros = vec![0.0; tree.nodes[left].len()];
            let rec = idwt(work[left].as_deref().unwrap_or(&zeros), work[right].as_deref().unwrap_or(&zeros), &bank, tree.mode, n_out);
            match &mut work[parent] {
                Some(existing) => existing.iter_mut().zip(&rec).for_each(|(a, b)| *a += b),
                None => work[parent] = Some(rec),
            }
        }
    }
    work[0].take().unwrap_or_else(|| vec![0.0; tree.n_samples])
}

/// Best basis (Coifman–Wickerhauser) for an additive entropy: the selected nodes (level, position).
pub fn best_basis(tree: &PacketTree, entropy: Entropy) -> Vec<(usize, usize)> {
    let total = tree.nodes.len();
    let mut cost: Vec<f64> = tree.nodes.iter().map(|n| wentropy(n, entropy)).collect();
    let mut keep_self = vec![true; total];
    for level in (0..tree.depth).rev() {
        for position in 0..(1usize << level) {
            let parent = PacketTree::index(level, position);
            let left = PacketTree::index(level + 1, 2 * position);
            let right = PacketTree::index(level + 1, 2 * position + 1);
            let children = cost[left] + cost[right];
            if children < cost[parent] {
                cost[parent] = children;
                keep_self[parent] = false;
            }
        }
    }
    let mut out = Vec::new();
    let mut stack = vec![(0usize, 0usize)];
    while let Some((level, position)) = stack.pop() {
        let idx = PacketTree::index(level, position);
        if keep_self[idx] || level == tree.depth {
            out.push((level, position));
        } else {
            stack.push((level + 1, 2 * position + 1));
            stack.push((level + 1, 2 * position));
        }
    }
    out.sort();
    out
}

// ---------------------------------------------------------------------------------------------
// Wavelet functions and centre frequencies

/// Scaling and wavelet functions by the cascade algorithm (`wavefun`): returns (phi, psi, x)
/// sampled on a grid of spacing 2^-iterations over the filter support. For biorthogonal wavelets
/// the synthesis functions are returned.
pub fn wavefun(w: Wavelet, iterations: usize) -> (Vec<f64>, Vec<f64>, Vec<f64>) {
    let bank = w.filters();
    let iterations = iterations.clamp(1, 12);
    let upsample_conv = |v: &[f64], filter: &[f64]| -> Vec<f64> {
        let mut out = vec![0.0; 2 * v.len() - 1 + filter.len() - 1];
        for (i, &a) in v.iter().enumerate() {
            for (j, &f) in filter.iter().enumerate() {
                out[2 * i + j] += a * f;
            }
        }
        out
    };
    let mut phi = vec![1.0];
    let mut psi = upsample_conv(&[1.0], &bank.rec_hi);
    phi = upsample_conv(&phi, &bank.rec_lo);
    for _ in 1..iterations {
        phi = upsample_conv(&phi, &bank.rec_lo);
        psi = upsample_conv(&psi, &bank.rec_lo);
    }
    let gain = SQRT_2.powi(iterations as i32);
    phi.iter_mut().for_each(|v| *v *= gain);
    psi.iter_mut().for_each(|v| *v *= gain);
    let step = 1.0 / (1u64 << iterations) as f64;
    let x: Vec<f64> = (0..phi.len()).map(|i| i as f64 * step).collect();
    (phi, psi, x)
}

/// Centre frequency of a discrete wavelet in cycles per unit of its own time axis (`centfrq`):
/// the peak of the wavelet function's spectrum.
pub fn centfrq(w: Wavelet) -> f64 {
    // MATLAB evaluates the FFT of ψ on its own support without zero padding, so the result is a
    // multiple of 1/support (db2 → 2/3, db4 → 5/7, haar → 1).
    let iterations = 8;
    let (_, psi, _) = wavefun(w, iterations);
    let nfft = psi.len();
    let mut planner = FftPlanner::<f64>::new();
    let fft = planner.plan_fft_forward(nfft);
    let mut buf: Vec<Complex64> = psi.iter().map(|v| Complex64::new(*v, 0.0)).collect();
    fft.process(&mut buf);
    let (best, _) = buf.iter().take(nfft / 2).enumerate().fold((0, 0.0), |acc, (k, v)| if v.norm() > acc.1 { (k, v.norm()) } else { acc });
    let sample_rate = (1u64 << iterations) as f64;
    best as f64 * sample_rate / nfft as f64
}

/// Centre frequency of a continuous wavelet (cycles per unit scale).
pub fn centfrq_cwt(w: CwtWavelet) -> f64 {
    w.centre_frequency()
}

// ---------------------------------------------------------------------------------------------
// Test signals (wnoise)

/// Donoho–Johnstone test signals (`wnoise`): blocks, bumps, heavisine, doppler, quadchirp, mishmash.
pub fn wnoise(kind: &str, n: usize) -> Option<Vec<f64>> {
    let t: Vec<f64> = (0..n).map(|i| (i as f64 + 0.5) / n as f64).collect();
    let out = match kind.trim().to_ascii_lowercase().as_str() {
        "blocks" => {
            let pos = [0.1, 0.13, 0.15, 0.23, 0.25, 0.4, 0.44, 0.65, 0.76, 0.78, 0.81];
            let hgt = [4.0, -5.0, 3.0, -4.0, 5.0, -4.2, 2.1, 4.3, -3.1, 2.1, -4.2];
            t.iter().map(|&ti| pos.iter().zip(&hgt).map(|(p, h)| h * (1.0 + (ti - p).signum()) / 2.0).sum()).collect()
        }
        "bumps" => {
            let pos = [0.1, 0.13, 0.15, 0.23, 0.25, 0.4, 0.44, 0.65, 0.76, 0.78, 0.81];
            let hgt = [4.0, 5.0, 3.0, 4.0, 5.0, 4.2, 2.1, 4.3, 3.1, 5.1, 4.2];
            let wth = [0.005, 0.005, 0.006, 0.01, 0.01, 0.03, 0.01, 0.01, 0.005, 0.008, 0.005];
            t.iter().map(|&ti| pos.iter().zip(&hgt).zip(&wth).map(|((p, h), w)| h / (1.0 + ((ti - p) / w).abs()).powi(4)).sum()).collect()
        }
        "heavisine" | "heavy sine" => t.iter().map(|&ti| 4.0 * (4.0 * PI * ti).sin() - (ti - 0.3).signum() - (0.72 - ti).signum()).collect(),
        "doppler" => t.iter().map(|&ti| (ti * (1.0 - ti)).sqrt() * (2.0 * PI * 1.05 / (ti + 0.05)).sin()).collect(),
        "quadchirp" => t.iter().map(|&ti| (PI / 3.0 * ti * ti * n as f64).sin()).collect(),
        "mishmash" => t
            .iter()
            .map(|&ti| {
                (PI / 3.0 * ti * ti * n as f64).sin() + (PI * ti * n as f64).sin() + (ti * (1.0 - ti)).sqrt() * (2.0 * PI * 1.05 / (ti + 0.05)).sin()
            })
            .collect(),
        _ => return None,
    };
    Some(out)
}

// ---------------------------------------------------------------------------------------------
// 2-D transforms (images)

/// One level of the 2-D DWT (`dwt2`): rows then columns. Returns (LL, LH, HL, HH) each of
/// `rows2 × cols2`, row-major, plus the sub-band size.
pub fn dwt2(data: &[f64], rows: usize, cols: usize, w: Wavelet, mode: Extension) -> ((Vec<f64>, Vec<f64>, Vec<f64>, Vec<f64>), (usize, usize)) {
    let bank = w.filters();
    let f = bank.len();
    let cols2 = dwt_coeff_len(cols, f, mode);
    let rows2 = dwt_coeff_len(rows, f, mode);
    // rows: each row → (L, H) of length cols2
    let mut low = vec![0.0; rows * cols2];
    let mut high = vec![0.0; rows * cols2];
    for r in 0..rows {
        let (l, h) = dwt(&data[r * cols..(r + 1) * cols], &bank, mode);
        low[r * cols2..(r + 1) * cols2].copy_from_slice(&l);
        high[r * cols2..(r + 1) * cols2].copy_from_slice(&h);
    }
    let transform_columns = |m: &[f64]| -> (Vec<f64>, Vec<f64>) {
        let mut a = vec![0.0; rows2 * cols2];
        let mut d = vec![0.0; rows2 * cols2];
        let mut column = vec![0.0; rows];
        for c in 0..cols2 {
            for r in 0..rows {
                column[r] = m[r * cols2 + c];
            }
            let (l, h) = dwt(&column, &bank, mode);
            for r in 0..rows2 {
                a[r * cols2 + c] = l[r];
                d[r * cols2 + c] = h[r];
            }
        }
        (a, d)
    };
    let (ll, lh) = transform_columns(&low);
    let (hl, hh) = transform_columns(&high);
    ((ll, lh, hl, hh), (rows2, cols2))
}

/// Inverse of `dwt2` (`idwt2`) to a `rows × cols` image.
pub fn idwt2(bands: (&[f64], &[f64], &[f64], &[f64]), sub: (usize, usize), rows: usize, cols: usize, w: Wavelet, mode: Extension) -> Vec<f64> {
    let bank = w.filters();
    let (rows2, cols2) = sub;
    let (ll, lh, hl, hh) = bands;
    let inverse_columns = |a: &[f64], d: &[f64]| -> Vec<f64> {
        let mut out = vec![0.0; rows * cols2];
        let mut ca = vec![0.0; rows2];
        let mut cd = vec![0.0; rows2];
        for c in 0..cols2 {
            for r in 0..rows2 {
                ca[r] = a[r * cols2 + c];
                cd[r] = d[r * cols2 + c];
            }
            let col = idwt(&ca, &cd, &bank, mode, rows);
            for r in 0..rows {
                out[r * cols2 + c] = col[r];
            }
        }
        out
    };
    let low = inverse_columns(ll, lh);
    let high = inverse_columns(hl, hh);
    let mut out = vec![0.0; rows * cols];
    for r in 0..rows {
        let row = idwt(&low[r * cols2..(r + 1) * cols2], &high[r * cols2..(r + 1) * cols2], &bank, mode, cols);
        out[r * cols..(r + 1) * cols].copy_from_slice(&row);
    }
    out
}

/// Multilevel 2-D decomposition (`wavedec2`).
#[derive(Debug, Clone)]
pub struct Dwt2Coeffs {
    pub wavelet: Wavelet,
    pub mode: Extension,
    pub ll: Vec<f64>,
    pub ll_size: (usize, usize),
    /// Finest first: (LH, HL, HH, sub-band size, parent size).
    pub details: Vec<(Vec<f64>, Vec<f64>, Vec<f64>, (usize, usize), (usize, usize))>,
}

pub fn wavedec2(data: &[f64], rows: usize, cols: usize, w: Wavelet, levels: usize, mode: Extension) -> DspResult<Dwt2Coeffs> {
    if rows < 2 || cols < 2 || data.len() != rows * cols {
        return Err(DspError::InvalidArgument("wavedec2 needs a matrix of at least 2 × 2".into()));
    }
    let levels = levels.clamp(1, max_level(rows.min(cols), w).max(1));
    let mut cur = data.to_vec();
    let mut size = (rows, cols);
    let mut details = Vec::new();
    for _ in 0..levels {
        let ((ll, lh, hl, hh), sub) = dwt2(&cur, size.0, size.1, w, mode);
        details.push((lh, hl, hh, sub, size));
        cur = ll;
        size = sub;
    }
    Ok(Dwt2Coeffs { wavelet: w, mode, ll: cur, ll_size: size, details })
}

pub fn waverec2(c: &Dwt2Coeffs) -> Vec<f64> {
    let mut cur = c.ll.clone();
    for (lh, hl, hh, sub, parent) in c.details.iter().rev() {
        cur = idwt2((&cur, lh, hl, hh), *sub, parent.0, parent.1, c.wavelet, c.mode);
    }
    cur
}

/// 2-D wavelet denoising (`wdenoise2`): BayesShrink soft threshold per sub-band, noise from the
/// finest HH band. Returns the denoised image and the estimated noise standard deviation.
pub fn wdenoise2(data: &[f64], rows: usize, cols: usize, w: Wavelet, levels: usize, mode: Extension) -> DspResult<(Vec<f64>, f64)> {
    let mut c = wavedec2(data, rows, cols, w, levels, mode)?;
    let sigma = wnoisest(&c.details[0].2);
    for (lh, hl, hh, _, _) in c.details.iter_mut() {
        for band in [lh, hl, hh] {
            let var_y = band.iter().map(|v| v * v).sum::<f64>() / band.len().max(1) as f64;
            let sigma_x = (var_y - sigma * sigma).max(0.0).sqrt();
            let t = if sigma_x > 0.0 { sigma * sigma / sigma_x } else { band.iter().map(|v| v.abs()).fold(0.0, f64::max) };
            band.iter_mut().for_each(|v| *v = wthresh(*v, t, true));
        }
    }
    Ok((waverec2(&c), sigma))
}

#[cfg(test)]
mod tests {
    use super::*;

    fn test_signal(n: usize) -> Vec<f64> {
        (0..n).map(|i| (i as f64 * 0.21).sin() + 0.3 * (i as f64 * 1.7).cos() + 0.01 * i as f64).collect()
    }

    fn max_abs_diff(a: &[f64], b: &[f64]) -> f64 {
        a.iter().zip(b).map(|(x, y)| (x - y).abs()).fold(0.0, f64::max)
    }

    #[test]
    fn daubechies_filters_match_tables() {
        let db2 = daubechies_filter(2);
        let expected = [0.4829629131445341, 0.8365163037378079, 0.2241438680420134, -0.1294095225512604];
        assert!(max_abs_diff(&db2, &expected) < 1e-12);
        let db4 = daubechies_filter(4);
        let expected4 = [
            0.2303778133088964,
            0.7148465705529154,
            0.6308807679298587,
            -0.0279837694168599,
            -0.1870348117190931,
            0.0308413818355607,
            0.0328830116668852,
            -0.0105974017850690,
        ];
        assert!(max_abs_diff(&db4, &expected4) < 1e-12, "{db4:?}");
    }

    #[test]
    fn symlets_match_tables() {
        let sym5 = symlet_filter(5);
        let expected = [
            0.019538882735286728,
            -0.021101834024758855,
            -0.17532808990845047,
            0.016602105764522319,
            0.63397896345821,
            0.72340769040242,
            0.1993975339773936,
            -0.039134249302383094,
            0.029519490925774643,
            0.027333068345077982,
        ];
        let reversed: Vec<f64> = expected.iter().rev().copied().collect();
        assert!(max_abs_diff(&sym5, &expected) < 1e-9 || max_abs_diff(&sym5, &reversed) < 1e-9, "{sym5:?}");
        let sym8 = symlet_filter(8);
        let expected8 = [
            -0.0033824159510061256,
            -0.0005421323317911481,
            0.03169508781149298,
            0.007607487324917605,
            -0.1432942383508097,
            -0.061273359067658524,
            0.4813596512583722,
            0.7771857517005235,
            0.3644418948353314,
            -0.05194583810770904,
            -0.027219029917056003,
            0.049137179673607506,
            0.003808752013890615,
            -0.01495225833704823,
            -0.0003029205147213668,
            0.0018899503327594609,
        ];
        let reversed8: Vec<f64> = expected8.iter().rev().copied().collect();
        assert!(max_abs_diff(&sym8, &expected8) < 1e-9 || max_abs_diff(&sym8, &reversed8) < 1e-9, "{sym8:?}");
    }

    #[test]
    fn cdf97_matches_known_coefficients() {
        let (f7, f9) = cdf_97();
        assert!((f9[4] - 0.852698679).abs() < 1e-8 && (f9[3] - 0.377402855).abs() < 1e-8 && (f9[0] - 0.037828455).abs() < 1e-8, "{f9:?}");
        assert!((f7[3] - 0.788485616).abs() < 1e-8 && (f7[0] + 0.064538882).abs() < 1e-8, "{f7:?}");
    }

    #[test]
    fn orthogonal_filters_are_orthonormal() {
        let mut names = vec!["haar".to_string()];
        names.extend((2..=Wavelet::DB_MAX).map(|n| format!("db{n}")));
        names.extend((2..=Wavelet::SYM_MAX).map(|n| format!("sym{n}")));
        names.extend((1..=Wavelet::COIF_MAX).map(|n| format!("coif{n}")));
        names.extend(FK_ORDERS.iter().map(|n| format!("fk{n}")));
        for name in names {
            let w = Wavelet::parse(&name).unwrap();
            let h = w.scaling_filter();
            let l = h.len();
            let s: f64 = h.iter().sum();
            let e: f64 = h.iter().map(|v| v * v).sum();
            assert!((s - SQRT_2).abs() < 1e-8, "{name} sum {s}");
            assert!((e - 1.0).abs() < 1e-8, "{name} energy {e}");
            for k in 1..l / 2 {
                let dot: f64 = (0..l - 2 * k).map(|n| h[n] * h[n + 2 * k]).sum();
                assert!(dot.abs() < 1e-8, "{name} shift {k} dot {dot}");
            }
        }
    }

    #[test]
    fn perfect_reconstruction_all_families_and_modes() {
        let names = [
            "haar", "db2", "db4", "db9", "sym4", "sym7", "coif1", "coif2", "coif3", "coif4", "coif5", "bior1.3", "bior2.2", "bior3.5", "bior4.4",
            "bior5.5", "bior6.8", "rbio2.4", "rbio4.4", "rbio5.5", "rbio6.8", "fk4", "fk8", "fk22",
        ];
        for name in names {
            let w = Wavelet::parse(name).unwrap();
            for n in [64usize, 65, 101] {
                let x = test_signal(n);
                for mode in Extension::ALL {
                    let c = wavedec_mode(&x, w, 3, mode).unwrap();
                    let y = waverec(&c);
                    assert_eq!(y.len(), n, "{name} {mode:?} length");
                    let err = max_abs_diff(&x, &y);
                    // MATLAB's published Fejér-Korovkin tables are orthonormal only to about 2e-9
                    // (fk8); the values are kept as published so that they match MATLAB exactly
                    let tolerance = if name.starts_with("fk") { 1e-7 } else { 1e-9 };
                    assert!(err < tolerance, "{name} n={n} {mode:?} reconstruction error {err}");
                }
            }
        }
        // the discrete Meyer filter is an FIR approximation: reconstruction is close, not exact
        let x = test_signal(256);
        let c = wavedec_mode(&x, Wavelet::Dmey, 2, Extension::Symmetric).unwrap();
        let y = waverec(&c);
        let err = max_abs_diff(&x, &y);
        assert!(err < 2e-2, "dmey reconstruction error {err}");
        let h = Wavelet::Dmey.scaling_filter();
        assert_eq!(h.len(), 62);
        assert!((h.iter().sum::<f64>() - SQRT_2).abs() < 1e-6);
    }

    #[test]
    fn components_sum_to_signal() {
        let x = test_signal(300);
        let c = wavedec_mode(&x, Wavelet::Sym(4), 4, Extension::Symmetric).unwrap();
        let mut sum = reconstruct_component(&c, Component::Approximation);
        for level in 1..=4 {
            let d = reconstruct_component(&c, Component::Detail(level));
            sum.iter_mut().zip(&d).for_each(|(a, b)| *a += b);
        }
        assert!(max_abs_diff(&x, &sum) < 1e-9);
        let a1 = appcoef(&c, 1);
        let (ca1, _) = dwt(&x, &Wavelet::Sym(4).filters(), Extension::Symmetric);
        assert!(max_abs_diff(&a1, &ca1) < 1e-9);
    }

    #[test]
    fn denoising_rules_reduce_noise() {
        let mut rng = 7u64;
        let mut noise = || {
            rng = rng.wrapping_mul(6364136223846793005).wrapping_add(1442695040888963407);
            ((rng >> 11) as f64 / (1u64 << 53) as f64 - 0.5) * 0.6
        };
        let clean = wnoise("heavisine", 2048).unwrap();
        let noisy: Vec<f64> = clean.iter().map(|v| v + noise()).collect();
        let e_before: f64 = clean.iter().zip(&noisy).map(|(a, b)| (a - b).powi(2)).sum();
        for rule in [ThresholdRule::Universal, ThresholdRule::Rigrsure, ThresholdRule::Heursure, ThresholdRule::Minimaxi, ThresholdRule::Bayes] {
            let (den, thresholds) = wden(&noisy, Wavelet::Sym(8), 5, Extension::Symmetric, rule, true, NoiseScale::Sln, 1.0).unwrap();
            let e_after: f64 = clean.iter().zip(&den).map(|(a, b)| (a - b).powi(2)).sum();
            assert!(e_after < 0.5 * e_before, "{rule:?} before {e_before} after {e_after} thresholds {thresholds:?}");
        }
        let den = denoise(&noisy, Wavelet::Db(4), 5, 1.0).unwrap();
        let e_after: f64 = clean.iter().zip(&den).map(|(a, b)| (a - b).powi(2)).sum();
        assert!(e_after < 0.5 * e_before);
    }

    #[test]
    fn modwt_swt_round_trip_and_mra() {
        let x = test_signal(150);
        for w in [Wavelet::Haar, Wavelet::Db(4), Wavelet::Sym(6), Wavelet::Coif(2)] {
            let rows = modwt(&x, w, 4).unwrap();
            assert_eq!(rows.len(), 5);
            let y = imodwt(&rows, w).unwrap();
            assert!(max_abs_diff(&x, &y) < 1e-9, "{w:?} modwt error {}", max_abs_diff(&x, &y));
            let mra = modwtmra(&rows, w).unwrap();
            let sum: Vec<f64> = (0..x.len()).map(|t| mra.iter().map(|r| r[t]).sum()).collect();
            assert!(max_abs_diff(&x, &sum) < 1e-9);
            let s = swt(&x, w, 3).unwrap();
            let back = iswt(&s, w).unwrap();
            assert!(max_abs_diff(&x, &back) < 1e-9);
        }
        // energy preservation of the MODWT
        let rows = modwt(&x, Wavelet::Db(2), 3).unwrap();
        let e_x: f64 = x.iter().map(|v| v * v).sum();
        let e_w: f64 = rows.iter().flatten().map(|v| v * v).sum();
        assert!((e_x - e_w).abs() < 1e-6 * e_x, "{e_x} vs {e_w}");
    }

    #[test]
    fn wavelet_packets_reconstruct_and_select() {
        let x = test_signal(256);
        for mode in [Extension::Periodic, Extension::Symmetric] {
            let tree = wpdec(&x, Wavelet::Db(3), 3, mode).unwrap();
            let leaves: Vec<(usize, usize)> = (0..8).map(|p| (3, p)).collect();
            let y = wprec(&tree, &leaves);
            assert!(max_abs_diff(&x, &y) < 1e-9, "{mode:?} packet error {}", max_abs_diff(&x, &y));
            let basis = best_basis(&tree, Entropy::Shannon);
            let z = wprec(&tree, &basis);
            assert!(max_abs_diff(&x, &z) < 1e-9, "best basis {basis:?}");
        }
        assert_eq!(PacketTree::frequency_order(2), vec![0, 1, 3, 2]);
    }

    #[test]
    fn wavefun_and_centre_frequency() {
        let (phi, psi, x) = wavefun(Wavelet::Db(2), 6);
        assert_eq!(phi.len(), x.len());
        let integral: f64 = phi.iter().sum::<f64>() / 64.0;
        assert!((integral - 1.0).abs() < 1e-6, "∫φ = {integral}");
        let psi_sum: f64 = psi.iter().sum::<f64>() / 64.0;
        assert!(psi_sum.abs() < 1e-6);
        let fc = centfrq(Wavelet::Db(2));
        assert!((fc - 0.6667).abs() < 0.01, "db2 centre frequency {fc}");
        let fc4 = centfrq(Wavelet::Db(4));
        assert!((fc4 - 0.7143).abs() < 0.01, "db4 centre frequency {fc4}");
        let fc_haar = centfrq(Wavelet::Haar);
        assert!((fc_haar - 0.9961).abs() < 0.01, "haar centre frequency {fc_haar}");
    }

    #[test]
    fn cwt_peaks_at_the_tone_frequency_and_inverts() {
        let fs = 200.0;
        let x: Vec<f64> = (0..2000).map(|i| (2.0 * PI * 10.0 * i as f64 / fs).sin()).collect();
        for w in CwtWavelet::ALL {
            let s = cwt(&x, fs, w, 2.0, 50.0, 60, 4).unwrap();
            let mid = s.times_s.len() / 2;
            let best = (0..s.freqs_hz.len()).max_by(|a, b| s.at(*a, mid).total_cmp(&s.at(*b, mid))).unwrap();
            assert!((s.freqs_hz[best] - 10.0).abs() < 1.0, "{w:?} peak at {}", s.freqs_hz[best]);
        }
        let c = cwt_complex(&x, fs, CwtWavelet::Morlet, 2.0, 50.0, 60).unwrap();
        let y = icwt(&c, None, true);
        let err: f64 =
            x[200..1800].iter().zip(&y[200..1800]).map(|(a, b)| (a - b).powi(2)).sum::<f64>() / x[200..1800].iter().map(|v| v * v).sum::<f64>();
        assert!(err < 1e-3, "icwt relative error {err}");
        let band = icwt(&c, Some((20.0, 50.0)), false);
        let band_energy: f64 = band[200..1800].iter().map(|v| v * v).sum();
        assert!(band_energy < 1e-3 * x.iter().map(|v| v * v).sum::<f64>(), "band-pass should remove the 10 Hz tone");
        let morse = cwt_complex(&x, fs, CwtWavelet::Morse, 2.0, 50.0, 60).unwrap();
        let ym = icwt(&morse, None, true);
        let err_m: f64 =
            x[200..1800].iter().zip(&ym[200..1800]).map(|(a, b)| (a - b).powi(2)).sum::<f64>() / x[200..1800].iter().map(|v| v * v).sum::<f64>();
        assert!(err_m < 1e-3, "morse icwt relative error {err_m}");
    }

    #[test]
    fn chunked_cwt_matches_the_direct_transform() {
        // 60 000 samples force the overlap-save path; compare with the single-chunk result of a
        // short excerpt far from the ends (the engine keeps real context on both sides of a chunk)
        let fs = 200.0;
        let n: usize = 60_000;
        let x: Vec<f64> = (0..n)
            .map(|i| {
                let t = i as f64 / fs;
                (2.0 * PI * 3.0 * t).sin() + 0.5 * (2.0 * PI * (10.0 + 5.0 * (0.01 * t).sin()) * t).cos()
            })
            .collect();
        let grid = cwt_grid(&x, fs, CwtWavelet::Morlet, 1.0, 40.0, 30, 7).unwrap();
        assert_eq!(grid.times_s.len(), n.div_ceil(7));
        let direct = cwt_complex(&x[20_000..40_000], fs, CwtWavelet::Morlet, 1.0, 40.0, 30).unwrap();
        let mut worst = 0.0f64;
        for fi in 0..grid.freqs_hz.len() {
            for (ti, t) in grid.times_s.iter().enumerate() {
                let g = (t * fs).round() as usize;
                if g < 24_000 || g >= 36_000 {
                    continue;
                }
                let d = direct.at(fi, g - 20_000);
                worst = worst.max((grid.at(fi, ti) - d).norm());
            }
        }
        assert!(worst < 1e-4, "chunked vs direct: {worst}");
        let s = wsst_grid(&x, fs, 1.0, 40.0, 60, 5).unwrap();
        let mid = s.times_s.len() / 2;
        let best = (0..s.freqs_hz.len()).max_by(|a, b| s.at(*a, mid).total_cmp(&s.at(*b, mid))).unwrap();
        assert!((s.freqs_hz[best] - 3.0).abs() < 0.3 || (s.freqs_hz[best] - 10.0).abs() < 5.5, "ridge at {}", s.freqs_hz[best]);
        let (f, t, coh, _) = wcoherence_grid(&x, &x, fs, 1.0, 40.0, 30, 11).unwrap();
        assert_eq!(coh.len(), f.len() * t.len());
        let row = f.iter().position(|v| (v - 3.0).abs() < 0.4).unwrap();
        assert!(coh[row * t.len() + t.len() / 2] > 0.99);
    }

    #[test]
    fn morse_amplitude_constant() {
        let expected = 2.0 * (std::f64::consts::E * MORSE_GAMMA / MORSE_BETA).powf(MORSE_BETA / MORSE_GAMMA);
        assert!((MORSE_AMPLITUDE - expected).abs() < 1e-9, "{MORSE_AMPLITUDE} vs {expected}");
        assert!((MORSE_PEAK - (MORSE_BETA / MORSE_GAMMA).powf(1.0 / MORSE_GAMMA)).abs() < 1e-12);
    }

    #[test]
    fn coherence_is_high_for_shared_tone() {
        let fs = 100.0;
        let n = 1500;
        let mut rng = 11u64;
        let mut noise = || {
            rng = rng.wrapping_mul(6364136223846793005).wrapping_add(1442695040888963407);
            ((rng >> 11) as f64 / (1u64 << 53) as f64 - 0.5) * 0.4
        };
        let x: Vec<f64> = (0..n).map(|i| (2.0 * PI * 5.0 * i as f64 / fs).sin() + noise()).collect();
        let y: Vec<f64> = (0..n).map(|i| (2.0 * PI * 5.0 * i as f64 / fs + 1.0).sin() + noise()).collect();
        let (c, coh, phase) = wcoherence(&x, &y, fs, 1.0, 20.0, 40).unwrap();
        let row = c.freqs_hz.iter().position(|f| (f - 5.0).abs() < 0.3).unwrap();
        let mid = n / 2;
        assert!(coh[row * n + mid] > 0.9, "coherence {}", coh[row * n + mid]);
        let ph = phase[row * n + mid];
        assert!((ph.abs() - 1.0).abs() < 0.3, "phase {ph}");
        let far = c.freqs_hz.iter().position(|f| (f - 15.0).abs() < 0.5).unwrap();
        assert!(coh[far * n + mid] < 0.9);
    }

    #[test]
    fn synchrosqueezing_concentrates_energy() {
        let fs = 200.0;
        let x: Vec<f64> = (0..2000).map(|i| (2.0 * PI * 10.0 * i as f64 / fs).sin()).collect();
        let s = wsst(&x, fs, 2.0, 50.0, 80).unwrap();
        let mid = 1000;
        let best = (0..s.freqs_hz.len()).max_by(|a, b| s.at(*a, mid).total_cmp(&s.at(*b, mid))).unwrap();
        assert!((s.freqs_hz[best] - 10.0).abs() < 0.6, "peak at {}", s.freqs_hz[best]);
        let total: f64 = (0..s.freqs_hz.len()).map(|r| s.at(r, mid)).sum();
        let near: f64 = (0..s.freqs_hz.len()).filter(|r| (s.freqs_hz[*r] - 10.0).abs() < 1.0).map(|r| s.at(r, mid)).sum();
        assert!(near > 0.9 * total, "near {near} total {total}");
    }

    #[test]
    fn two_dimensional_round_trip() {
        let rows = 17;
        let cols = 23;
        let img: Vec<f64> = (0..rows * cols).map(|i| ((i % cols) as f64 * 0.3).sin() + ((i / cols) as f64 * 0.5).cos()).collect();
        for w in [Wavelet::Haar, Wavelet::Db(3), Wavelet::Bior(2, 2)] {
            for mode in [Extension::Periodic, Extension::Symmetric] {
                let c = wavedec2(&img, rows, cols, w, 2, mode).unwrap();
                let back = waverec2(&c);
                assert!(max_abs_diff(&img, &back) < 1e-9, "{w:?} {mode:?}");
            }
        }
        let (den, sigma) = wdenoise2(&img, rows, cols, Wavelet::Db(2), 2, Extension::Symmetric).unwrap();
        assert_eq!(den.len(), img.len());
        assert!(sigma >= 0.0);
    }

    #[test]
    fn names_parse_round_trip() {
        for name in Wavelet::all_names() {
            let w = Wavelet::parse(&name).unwrap();
            assert_eq!(w.name(), name);
            let json = serde_json::to_string(&w).unwrap();
            let back: Wavelet = serde_json::from_str(&json).unwrap();
            assert_eq!(back, w);
        }
        assert_eq!(Wavelet::parse("db1"), Some(Wavelet::Haar));
        assert_eq!(Extension::parse("sym"), Some(Extension::Symmetric));
    }

    #[test]
    fn smoothing_pieces_is_as_good_as_smoothing_samples() {
        let x: Vec<f64> = (0..6000).map(|i| 1.0 + (0.004 * i as f64).sin() + ((i * 7919) % 101) as f64 / 101.0).collect();
        for sigma in [60.0f64, 200.0, 900.0] {
            let fast = gaussian_smooth(&x, sigma);
            for i in (0..x.len()).step_by(173) {
                let half = (3.0 * sigma).ceil() as i64;
                let weight = |d: i64| (-(d as f64).powi(2) / (2.0 * sigma * sigma)).exp();
                let all: f64 = (-half..=half).map(weight).sum();
                let direct: f64 =
                    (-half..=half).filter_map(|d| x.get((i as i64 + d) as usize).filter(|_| i as i64 + d >= 0).map(|v| v * weight(d))).sum::<f64>()
                        / all;
                assert!((fast[i] - direct).abs() < 0.01 * direct, "{sigma} at {i}: {} {direct}", fast[i]);
            }
        }
    }
}
