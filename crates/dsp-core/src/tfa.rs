//! Transforms and time–frequency analysis beyond the basics (MATLAB `czt`, `goertzel`, `cceps`,
//! `icceps`, `fft2`/`ifft2`, `hht`, `wvd`/`xwvd`, `fsst`/`ifsst`, `tfestimate`, `xspectrogram`,
//! `pmusic`/`peig`/`rootmusic`/`rooteig`, `pcov`/`pmcov`, `spectralentropy`).

use crate::fir::{Window, window_symmetric};
use crate::linalg::{Mat, symmetric_eigen};
use crate::psd::{ar_spectrum, stft, welch_cross};
use crate::spectral::{Spectrum, rfft};
use crate::transforms::{analytic_signal, polynomial_roots, unwrap_phase};
use crate::{Complex64, DspError, DspResult};
use rustfft::FftPlanner;
use std::f64::consts::PI;

fn fft_complex(x: &mut [Complex64], inverse: bool) {
    let mut planner = FftPlanner::<f64>::new();
    let fft = if inverse { planner.plan_fft_inverse(x.len()) } else { planner.plan_fft_forward(x.len()) };
    fft.process(x);
    if inverse {
        let n = x.len() as f64;
        x.iter_mut().for_each(|v| *v /= n);
    }
}

// ---------------------------------------------------------------------------------------------
// chirp z-transform and Goertzel

/// Chirp z-transform (`czt`): `m` points on the contour `a·w^(-k)` via Bluestein's algorithm.
/// With `w = exp(-2πj/m)` and `a = 1` it equals the DFT; a smaller arc zooms into a band.
pub fn czt(x: &[f64], m: usize, w: Complex64, a: Complex64) -> Vec<Complex64> {
    let n = x.len();
    if n == 0 || m == 0 {
        return Vec::new();
    }
    let l = (n + m - 1).next_power_of_two();
    // chirp
    let chirp = |k: i64| -> Complex64 { w.powf(0.5 * (k * k) as f64) };
    let mut y = vec![Complex64::new(0.0, 0.0); l];
    for (k, xv) in x.iter().enumerate() {
        y[k] = Complex64::new(*xv, 0.0) * a.powf(-(k as f64)) * chirp(k as i64);
    }
    let mut v = vec![Complex64::new(0.0, 0.0); l];
    for k in 0..m {
        v[k] = 1.0 / chirp(k as i64);
    }
    for k in 1..n {
        v[l - k] = 1.0 / chirp(k as i64);
    }
    fft_complex(&mut y, false);
    fft_complex(&mut v, false);
    let mut prod: Vec<Complex64> = y.iter().zip(&v).map(|(p, q)| p * q).collect();
    fft_complex(&mut prod, true);
    (0..m).map(|k| prod[k] * chirp(k as i64)).collect()
}

/// Zoomed spectrum over `[f0, f1]` Hz with `m` points by the chirp z-transform: (frequencies, magnitudes).
pub fn czt_zoom(x: &[f64], fs: f64, f0: f64, f1: f64, m: usize) -> (Vec<f64>, Vec<f64>) {
    let w = Complex64::from_polar(1.0, -2.0 * PI * (f1 - f0) / (fs * (m.max(2) as f64 - 1.0)));
    let a = Complex64::from_polar(1.0, 2.0 * PI * f0 / fs);
    let z = czt(x, m, w, a);
    let freqs: Vec<f64> = (0..m).map(|k| f0 + (f1 - f0) * k as f64 / (m.max(2) as f64 - 1.0)).collect();
    (freqs, z.iter().map(|c| c.norm()).collect())
}

/// Goertzel algorithm: the DFT value at one frequency (`goertzel`), as a complex number.
pub fn goertzel(x: &[f64], freq_hz: f64, fs: f64) -> Complex64 {
    let n = x.len() as f64;
    let w = 2.0 * PI * freq_hz / fs;
    let coeff = 2.0 * w.cos();
    let (mut s1, mut s2) = (0.0, 0.0);
    for &v in x {
        let s0 = v + coeff * s1 - s2;
        s2 = s1;
        s1 = s0;
    }
    // one extra zero-input step gives X(ω) exactly at bin frequencies
    let s0 = coeff * s1 - s2;
    let _ = n;
    Complex64::new(s0 - s1 * w.cos(), s1 * w.sin())
}

// ---------------------------------------------------------------------------------------------
// complex cepstrum

/// Complex cepstrum (`cceps`): returns the cepstrum and the number of samples of linear phase
/// removed (needed by `icceps`).
pub fn cceps(x: &[f64]) -> (Vec<f64>, i64) {
    let n = x.len();
    let mut spec: Vec<Complex64> = x.iter().map(|v| Complex64::new(*v, 0.0)).collect();
    fft_complex(&mut spec, false);
    let phase = unwrap_phase(&spec.iter().map(|c| c.im.atan2(c.re)).collect::<Vec<_>>());
    // remove the linear phase component (an integer number of samples of delay)
    let half = n / 2;
    let nd = (phase[half] / PI).round() as i64;
    let mut logspec: Vec<Complex64> = spec
        .iter()
        .enumerate()
        .map(|(k, c)| Complex64::new(c.norm().max(1e-300).ln(), phase[k] - PI * nd as f64 * k as f64 / half.max(1) as f64))
        .collect();
    fft_complex(&mut logspec, true);
    (logspec.iter().map(|c| c.re).collect(), nd)
}

/// Inverse complex cepstrum (`icceps`) with the delay returned by `cceps`.
pub fn icceps(c: &[f64], nd: i64) -> Vec<f64> {
    let n = c.len();
    let mut spec: Vec<Complex64> = c.iter().map(|v| Complex64::new(*v, 0.0)).collect();
    fft_complex(&mut spec, false);
    let half = n / 2;
    let mut out: Vec<Complex64> =
        spec.iter().enumerate().map(|(k, lc)| Complex64::from_polar(lc.re.exp(), lc.im + PI * nd as f64 * k as f64 / half.max(1) as f64)).collect();
    fft_complex(&mut out, true);
    out.iter().map(|v| v.re).collect()
}

// ---------------------------------------------------------------------------------------------
// 2-D FFT

/// 2-D DFT of a row-major real matrix (`fft2`): returns complex coefficients row-major.
pub fn fft2(data: &[f64], rows: usize, cols: usize) -> Vec<Complex64> {
    let mut out: Vec<Complex64> = data.iter().map(|v| Complex64::new(*v, 0.0)).collect();
    fft2_inplace(&mut out, rows, cols, false);
    out
}

/// Inverse 2-D DFT (`ifft2`), real part of the result.
pub fn ifft2(spec: &[Complex64], rows: usize, cols: usize) -> Vec<f64> {
    let mut out = spec.to_vec();
    fft2_inplace(&mut out, rows, cols, true);
    out.iter().map(|c| c.re).collect()
}

fn fft2_inplace(m: &mut [Complex64], rows: usize, cols: usize, inverse: bool) {
    let mut planner = FftPlanner::<f64>::new();
    let fr = if inverse { planner.plan_fft_inverse(cols) } else { planner.plan_fft_forward(cols) };
    let fc = if inverse { planner.plan_fft_inverse(rows) } else { planner.plan_fft_forward(rows) };
    for r in 0..rows {
        fr.process(&mut m[r * cols..(r + 1) * cols]);
    }
    let mut col = vec![Complex64::new(0.0, 0.0); rows];
    for c in 0..cols {
        for r in 0..rows {
            col[r] = m[r * cols + c];
        }
        fc.process(&mut col);
        for r in 0..rows {
            m[r * cols + c] = col[r];
        }
    }
    if inverse {
        let scale = 1.0 / (rows * cols) as f64;
        m.iter_mut().for_each(|v| *v *= scale);
    }
}

/// Shifts the zero frequency to the centre of a 2-D spectrum (`fftshift`).
pub fn fftshift2<T: Clone>(m: &[T], rows: usize, cols: usize) -> Vec<T> {
    let mut out = m.to_vec();
    for r in 0..rows {
        for c in 0..cols {
            let (rr, cc) = ((r + rows / 2) % rows, (c + cols / 2) % cols);
            out[rr * cols + cc] = m[r * cols + c].clone();
        }
    }
    out
}

// ---------------------------------------------------------------------------------------------
// Hilbert–Huang and Wigner–Ville

/// Hilbert–Huang spectrum (`hht`): EMD, then each IMF's instantaneous frequency and amplitude
/// accumulated into a time–frequency matrix of `n_freq` bins up to `f_max` Hz. Returns
/// (frequency axis, matrix row-major [freq][time], per-IMF instantaneous frequencies).
pub fn hht(x: &[f64], fs: f64, n_freq: usize, f_max: f64, max_imfs: usize) -> DspResult<(Vec<f64>, Vec<f64>, Vec<Vec<f64>>)> {
    let emd = crate::decomp::emd(x, max_imfs, 100, 0.2)?;
    let n = x.len();
    let nf = n_freq.max(2);
    let f_max = if f_max > 0.0 { f_max } else { fs / 2.0 };
    let freqs: Vec<f64> = (0..nf).map(|k| (k as f64 + 0.5) * f_max / nf as f64).collect();
    let mut matrix = vec![0.0; nf * n];
    let mut inst = Vec::new();
    for imf in &emd.imfs {
        let a = analytic_signal(imf);
        let amp: Vec<f64> = a.iter().map(|c| c.norm()).collect();
        let (_, ifreq) = crate::transforms::instantaneous_phase_frequency(imf, fs);
        for t in 0..n {
            let f = ifreq[t];
            if f.is_finite() && f >= 0.0 && f < f_max {
                let k = ((f / f_max) * nf as f64) as usize;
                matrix[k.min(nf - 1) * n + t] += amp[t] * amp[t];
            }
        }
        inst.push(ifreq);
    }
    Ok((freqs, matrix, inst))
}

/// Discrete Wigner–Ville distribution of a real signal (`wvd`): analytic signal, instantaneous
/// autocorrelation per time sample, FFT over lag. Returns (freqs, matrix [freq][time]) with
/// `n_fft` frequency bins; the signal is limited to 4096 samples (crop or decimate longer ones).
pub fn wvd(x: &[f64], fs: f64, n_fft: usize) -> DspResult<(Vec<f64>, Vec<f64>)> {
    xwvd(x, x, fs, n_fft)
}

/// Cross Wigner–Ville distribution of two signals (`xwvd`), magnitude.
pub fn xwvd(x: &[f64], y: &[f64], fs: f64, n_fft: usize) -> DspResult<(Vec<f64>, Vec<f64>)> {
    let n = x.len().min(y.len());
    if n < 8 {
        return Err(DspError::TooShort { needed: 8, got: n });
    }
    if n > 4096 {
        return Err(DspError::InvalidArgument("the Wigner–Ville distribution is limited to 4096 samples; crop or decimate first".into()));
    }
    let zx = analytic_signal(&x[..n]);
    let zy = analytic_signal(&y[..n]);
    let nf = n_fft.max(16);
    let half = nf / 2;
    let mut out = vec![0.0; half * n];
    let mut buf = vec![Complex64::new(0.0, 0.0); nf];
    for t in 0..n {
        buf.iter_mut().for_each(|v| *v = Complex64::new(0.0, 0.0));
        let lmax = t.min(n - 1 - t).min(half - 1);
        for m in 0..=lmax {
            let v = zx[t + m] * zy[t - m].conj();
            buf[m] = v;
            if m > 0 {
                buf[nf - m] = zx[t - m] * zy[t + m].conj();
            }
        }
        fft_complex(&mut buf, false);
        for k in 0..half {
            // the lag-domain product covers 2m, so the frequency axis spans fs/2 over nf/2 bins
            out[k * n + t] = 2.0 * buf[k].re.abs() / fs;
        }
    }
    let freqs: Vec<f64> = (0..half).map(|k| k as f64 * fs / (2.0 * half as f64)).collect();
    Ok((freqs, out))
}

// ---------------------------------------------------------------------------------------------
// Fourier synchrosqueezing

/// Fourier synchrosqueezed transform (`fsst`): STFT with a Kaiser window and its derivative; each
/// coefficient is moved to the bin of its instantaneous frequency. Returns (times, freqs,
/// squeezed magnitudes [freq][time], the STFT frames) so that `ifsst` can invert it.
pub struct Sst {
    pub times: Vec<f64>,
    pub freqs: Vec<f64>,
    /// Squeezed complex coefficients, row-major [freq][time], phase referenced to the window centre.
    pub coeffs: Vec<Complex64>,
    pub nperseg: usize,
    pub hop: usize,
    /// Window value at its centre (needed to invert).
    pub window_centre: f64,
}

pub fn fsst(x: &[f64], fs: f64, nperseg: usize, noverlap: usize) -> DspResult<Sst> {
    let n = x.len();
    if n < nperseg || nperseg < 8 {
        return Err(DspError::TooShort { needed: nperseg.max(8), got: n });
    }
    let hop = nperseg - noverlap.min(nperseg - 1);
    let window = window_symmetric(Window::Kaiser { beta: 10.0 }, nperseg);
    // derivative of the window (central differences, in samples)
    let dwindow: Vec<f64> = (0..nperseg)
        .map(|i| {
            let a = if i > 0 { window[i - 1] } else { 0.0 };
            let b = if i + 1 < nperseg { window[i + 1] } else { 0.0 };
            0.5 * (b - a)
        })
        .collect();
    let nf = nperseg / 2 + 1;
    let centre = nperseg / 2;
    let freqs: Vec<f64> = (0..nf).map(|k| k as f64 * fs / nperseg as f64).collect();
    let n_frames = (n - nperseg) / hop + 1;
    let times: Vec<f64> = (0..n_frames).map(|f| (f * hop + centre) as f64 / fs).collect();
    let mut coeffs = vec![Complex64::new(0.0, 0.0); nf * n_frames];
    let df = fs / nperseg as f64;
    for (fi, t0) in (0..n_frames).map(|f| (f, f * hop)) {
        let seg = &x[t0..t0 + nperseg];
        let xw: Vec<f64> = seg.iter().zip(&window).map(|(a, b)| a * b).collect();
        let xd: Vec<f64> = seg.iter().zip(&dwindow).map(|(a, b)| a * b).collect();
        let sw = rfft(&xw);
        let sd = rfft(&xd);
        for k in 0..nf {
            let s = sw[k];
            if s.norm() < 1e-9 {
                continue;
            }
            // instantaneous frequency estimate: f_k - Im(S_dg / S_g) · fs / (2π)
            let shift = (sd[k] / s).im * fs / (2.0 * PI);
            let f_inst = freqs[k] + shift;
            if !f_inst.is_finite() {
                continue;
            }
            let kk = (f_inst / df).round();
            if kk >= 0.0 && (kk as usize) < nf {
                // phase referenced to the window centre: multiply by e^{j 2π k c / N}
                let centred = s * Complex64::from_polar(1.0, 2.0 * PI * k as f64 * centre as f64 / nperseg as f64);
                coeffs[kk as usize * n_frames + fi] += centred;
            }
        }
    }
    Ok(Sst { times, freqs, coeffs, nperseg, hop, window_centre: window[centre] })
}

/// Inverse of the synchrosqueezed transform (`ifsst`): the signal at each frame centre is the sum of
/// the squeezed coefficients over frequency (optionally only within a band) divided by N·g(centre).
/// Use a hop of one sample (`noverlap = nperseg − 1`) to recover every sample.
pub fn ifsst(sst: &Sst, band: Option<(f64, f64)>) -> Vec<f64> {
    let n_frames = sst.times.len();
    let nf = sst.freqs.len();
    let scale = 1.0 / (sst.nperseg as f64 * sst.window_centre.max(1e-12));
    (0..n_frames)
        .map(|fi| {
            let mut sum = 0.0;
            for k in 0..nf {
                if let Some((lo, hi)) = band {
                    if sst.freqs[k] < lo || sst.freqs[k] > hi {
                        continue;
                    }
                }
                let c = sst.coeffs[k * n_frames + fi];
                // one-sided spectrum: DC and Nyquist once, the others twice (real part)
                let weight = if k == 0 || (sst.nperseg % 2 == 0 && k == nf - 1) { 1.0 } else { 2.0 };
                sum += weight * c.re;
            }
            sum * scale
        })
        .collect()
}

// ---------------------------------------------------------------------------------------------
// transfer-function estimate and cross spectrogram

/// Transfer-function estimate H1 = Pyx / Pxx between input `x` and output `y` (`tfestimate`):
/// (frequencies, magnitude, phase in radians, coherence).
pub fn tfestimate(x: &[f64], y: &[f64], fs: f64, window: Window, nperseg: usize) -> DspResult<(Vec<f64>, Vec<f64>, Vec<f64>, Vec<f64>)> {
    let (freqs, pxx, pyy, pxy) = welch_cross(x, y, fs, window, nperseg)?;
    let h: Vec<Complex64> = pxy.iter().zip(&pxx).map(|(c, p)| c / p.max(1e-300)).collect();
    let mag: Vec<f64> = h.iter().map(|c| c.norm()).collect();
    let phase = unwrap_phase(&h.iter().map(|c| c.im.atan2(c.re)).collect::<Vec<_>>());
    let coh: Vec<f64> = pxy.iter().zip(pxx.iter().zip(&pyy)).map(|(c, (a, b))| c.norm_sqr() / (a * b).max(1e-300)).collect();
    Ok((freqs, mag, phase, coh))
}

/// Cross spectrogram magnitude |X(t,f) · Y*(t,f)| (`xspectrogram`): (times, freqs, matrix [freq][time]).
pub fn xspectrogram(x: &[f64], y: &[f64], fs: f64, nperseg: usize, noverlap: usize) -> DspResult<(Vec<f64>, Vec<f64>, Vec<f64>)> {
    let n = x.len().min(y.len());
    let (times, freqs, fx) = stft(&x[..n], fs, Window::Hann, nperseg, noverlap)?;
    let (_, _, fy) = stft(&y[..n], fs, Window::Hann, nperseg, noverlap)?;
    let nf = freqs.len();
    let nt = fx.len().min(fy.len());
    let mut out = vec![0.0; nf * nt];
    for t in 0..nt {
        for k in 0..nf {
            out[k * nt + t] = (fx[t][k] * fy[t][k].conj()).norm();
        }
    }
    Ok((times[..nt].to_vec(), freqs, out))
}

// ---------------------------------------------------------------------------------------------
// subspace spectral estimation

/// Noise-subspace eigenvectors (and eigenvalues) of the `m × m` autocorrelation matrix for `p`
/// sinusoidal components (`2p` complex exponentials for real signals).
fn noise_subspace(x: &[f64], p: usize, m: usize) -> DspResult<(Vec<Vec<f64>>, Vec<f64>)> {
    let n = x.len();
    if m <= 2 * p || n < 2 * m {
        return Err(DspError::InvalidArgument(
            "the subspace order must exceed 2 × components and the signal must be longer than twice the order".into(),
        ));
    }
    let r = crate::sysid::autocorr_biased(x, m - 1);
    let mut rm = Mat::zeros(m, m);
    for i in 0..m {
        for j in 0..m {
            rm.set(i, j, r[(i as i64 - j as i64).unsigned_abs() as usize]);
        }
    }
    let (vals, vecs) = symmetric_eigen(&rm)?;
    // sort ascending by eigenvalue; the smallest m - 2p span the noise subspace
    let mut idx: Vec<usize> = (0..m).collect();
    idx.sort_by(|a, b| vals[*a].total_cmp(&vals[*b]));
    let noise: Vec<Vec<f64>> = idx.iter().take(m - 2 * p).map(|&k| (0..m).map(|i| vecs.get(i, k)).collect()).collect();
    let lam: Vec<f64> = idx.iter().take(m - 2 * p).map(|&k| vals[k]).collect();
    Ok((noise, lam))
}

/// MUSIC (`pmusic`) or eigenvector-method (`peig`) pseudospectrum of a signal with `p` sinusoids,
/// subspace order `m`, on `n_freq` frequencies up to fs/2.
pub fn pseudospectrum(x: &[f64], fs: f64, p: usize, m: usize, n_freq: usize, eigenvector_weighting: bool) -> DspResult<Spectrum> {
    let (noise, lam) = noise_subspace(x, p, m)?;
    let nf = n_freq.max(16);
    let freqs: Vec<f64> = (0..nf).map(|k| k as f64 * fs / (2.0 * nf as f64)).collect();
    let power: Vec<f64> = freqs
        .iter()
        .map(|f| {
            let w = 2.0 * PI * f / fs;
            let mut denom = 0.0;
            for (vec, l) in noise.iter().zip(&lam) {
                let proj: Complex64 = vec.iter().enumerate().map(|(k, v)| v * Complex64::from_polar(1.0, -(k as f64) * w)).sum();
                let weight = if eigenvector_weighting { 1.0 / l.max(1e-12) } else { 1.0 };
                denom += weight * proj.norm_sqr();
            }
            1.0 / denom.max(1e-300)
        })
        .collect();
    Ok(Spectrum { freqs_hz: freqs, power, resolution_hz: fs / (2.0 * nf as f64), n_segments: 1 })
}

/// Root-MUSIC / root-eigenvector frequency estimates (`rootmusic`, `rooteig`) in Hz.
pub fn root_frequencies(x: &[f64], fs: f64, p: usize, m: usize, eigenvector_weighting: bool) -> DspResult<Vec<f64>> {
    let (noise, lam) = noise_subspace(x, p, m)?;
    // D(z) = Σ_k w_k V_k(z) V_k(1/z): coefficients of the sum of autocorrelations of the eigenvectors
    let mut d = vec![0.0; 2 * m - 1];
    for (vec, l) in noise.iter().zip(&lam) {
        let weight = if eigenvector_weighting { 1.0 / l.max(1e-12) } else { 1.0 };
        for i in 0..m {
            for j in 0..m {
                d[i + (m - 1 - j)] += weight * vec[i] * vec[j];
            }
        }
    }
    let roots = polynomial_roots(&d);
    // roots inside the unit circle closest to it, positive frequencies
    let mut inside: Vec<Complex64> = roots.into_iter().filter(|r| r.norm() <= 1.0 + 1e-9 && r.im >= -1e-9).collect();
    inside.sort_by(|a, b| (1.0 - a.norm()).total_cmp(&(1.0 - b.norm())));
    let mut f: Vec<f64> = inside.iter().take(p).map(|r| r.arg().abs() * fs / (2.0 * PI)).collect();
    f.sort_by(|a, b| a.total_cmp(b));
    Ok(f)
}

/// AR spectrum by the covariance or modified covariance method (`pcov`, `pmcov`).
pub fn covariance_spectrum(x: &[f64], fs: f64, order: usize, modified: bool, n_freq: usize) -> DspResult<Spectrum> {
    let (a, var) = crate::sysid::ar_covariance(x, order, modified)?;
    Ok(ar_spectrum(&a, var, fs, n_freq))
}

/// Normalised spectral entropy (0–1) of a signal from its Welch spectrum (`spectralentropy`).
pub fn spectral_entropy(x: &[f64], fs: f64, nperseg: usize) -> DspResult<f64> {
    let spec = crate::spectral::welch(
        x,
        fs,
        Window::Hann,
        nperseg.min(x.len()),
        None,
        None,
        crate::spectral::Detrend::Constant,
        crate::spectral::Scaling::Density,
    )?;
    let total: f64 = spec.power.iter().sum();
    if total <= 0.0 {
        return Ok(f64::NAN);
    }
    let h: f64 = spec
        .power
        .iter()
        .filter(|v| **v > 0.0)
        .map(|v| {
            let q = v / total;
            -q * q.ln()
        })
        .sum();
    Ok(h / (spec.power.len() as f64).ln())
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn czt_equals_dft_on_the_unit_circle() {
        let x: Vec<f64> = (0..64).map(|i| ((i as f64) * 0.3).sin() + 0.5 * ((i as f64) * 1.1).cos()).collect();
        let m = 64;
        let w = Complex64::from_polar(1.0, -2.0 * PI / m as f64);
        let z = czt(&x, m, w, Complex64::new(1.0, 0.0));
        let spec = rfft(&x);
        for k in 0..=32 {
            assert!((z[k] - spec[k]).norm() < 1e-8, "bin {k}: {} vs {}", z[k], spec[k]);
        }
        let g = goertzel(&x, 3.0, 64.0);
        assert!((g - spec[3]).norm() < 1e-8, "{g} vs {}", spec[3]);
        let (f, mag) = czt_zoom(&x, 64.0, 2.0, 4.0, 9);
        assert!((f[4] - 3.0).abs() < 1e-12 && (mag[4] - spec[3].norm()).abs() < 1e-8);
    }

    #[test]
    fn complex_cepstrum_round_trip_and_fft2() {
        let x: Vec<f64> = (0..128).map(|i| 1.0 + 0.6 * ((i as f64) * 0.2).sin() + 0.2 * ((i as f64) * 0.9).cos()).collect();
        let (c, nd) = cceps(&x);
        let y = icceps(&c, nd);
        for (a, b) in x.iter().zip(&y) {
            assert!((a - b).abs() < 1e-8, "{a} {b}");
        }
        let img: Vec<f64> = (0..16).flat_map(|r| (0..16).map(move |c| ((r as f64) * 0.5).cos() + ((c as f64) * 0.7).sin())).collect();
        let spec = fft2(&img, 16, 16);
        let back = ifft2(&spec, 16, 16);
        for (a, b) in img.iter().zip(&back) {
            assert!((a - b).abs() < 1e-9);
        }
        assert!((spec[0].re - img.iter().sum::<f64>()).abs() < 1e-9);
    }

    #[test]
    fn synchrosqueezing_concentrates_a_chirp_and_inverts() {
        let fs = 1000.0;
        let x: Vec<f64> = (0..2000)
            .map(|i| {
                let t = i as f64 / fs;
                (2.0 * PI * (50.0 * t + 20.0 * t * t)).sin()
            })
            .collect();
        let sst = fsst(&x, fs, 128, 127).unwrap();
        // at each frame the energy should sit near the instantaneous frequency 50 + 40 t
        let nt = sst.times.len();
        let nf = sst.freqs.len();
        let mut errs = Vec::new();
        for fi in (2..nt - 2).step_by(50) {
            let k = (0..nf).max_by(|a, b| sst.coeffs[a * nt + fi].norm().total_cmp(&sst.coeffs[b * nt + fi].norm())).unwrap();
            errs.push((sst.freqs[k] - (50.0 + 40.0 * sst.times[fi])).abs());
        }
        let med = crate::stats::median(&errs);
        assert!(med < 8.0, "median frequency error {med}");
        // inverse at the frame centres (hop 1): y[fi] ≈ x[fi + 64]
        let y = ifsst(&sst, None);
        let num: f64 = (0..nt).map(|fi| (x[fi + 64] - y[fi]).powi(2)).sum();
        let den: f64 = (0..nt).map(|fi| x[fi + 64].powi(2)).sum();
        assert!(num / den < 1e-6, "reconstruction error {}", num / den);
        // band-limited inverse keeps the chirp (all its energy is inside 40–140 Hz)
        let yb = ifsst(&sst, Some((40.0, 140.0)));
        let numb: f64 = (0..nt).map(|fi| (x[fi + 64] - yb[fi]).powi(2)).sum();
        assert!(numb / den < 0.05, "band reconstruction error {}", numb / den);
    }

    #[test]
    fn music_finds_two_tones() {
        let fs = 1000.0;
        let x: Vec<f64> = (0..2000)
            .map(|i| {
                let t = i as f64 / fs;
                (2.0 * PI * 100.0 * t).sin() + 0.7 * (2.0 * PI * 230.0 * t).cos() + 0.05 * (((i * 7919) % 101) as f64 / 101.0 - 0.5)
            })
            .collect();
        let f = root_frequencies(&x, fs, 2, 12, false).unwrap();
        assert!((f[0] - 100.0).abs() < 2.0 && (f[1] - 230.0).abs() < 2.0, "{f:?}");
        let ps = pseudospectrum(&x, fs, 2, 12, 500, true).unwrap();
        let k = (0..ps.power.len()).max_by(|a, b| ps.power[*a].total_cmp(&ps.power[*b])).unwrap();
        assert!((ps.freqs_hz[k] - 100.0).abs() < 3.0 || (ps.freqs_hz[k] - 230.0).abs() < 3.0, "{}", ps.freqs_hz[k]);
        let cs = covariance_spectrum(&x, fs, 8, true, 512).unwrap();
        let kc = (0..cs.power.len()).max_by(|a, b| cs.power[*a].total_cmp(&cs.power[*b])).unwrap();
        assert!((cs.freqs_hz[kc] - 100.0).abs() < 5.0 || (cs.freqs_hz[kc] - 230.0).abs() < 5.0);
        let (freqs, mag, _phase, coh) = tfestimate(&x, &x, fs, Window::Hann, 256).unwrap();
        assert!(freqs.len() == mag.len() && (mag[20] - 1.0).abs() < 1e-6 && (coh[20] - 1.0).abs() < 1e-6);
        let (wf, wm) = wvd(&x[..512], fs, 256).unwrap();
        assert_eq!(wm.len(), wf.len() * 512);
        let (_, _, xs) = xspectrogram(&x, &x, fs, 128, 64).unwrap();
        assert!(xs.iter().all(|v| v.is_finite()));
        let se = spectral_entropy(&x, fs, 256).unwrap();
        assert!(se > 0.0 && se < 0.7, "{se}");
    }
}
