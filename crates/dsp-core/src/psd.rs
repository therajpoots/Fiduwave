//! More spectral estimators (X8, X15): multitaper (DPSS and sine tapers), autoregressive spectra
//! (Burg, Yule–Walker), the Lomb–Scargle periodogram for unevenly sampled data (RR series),
//! cross-spectral density, magnitude-squared coherence and a complex STFT.

use crate::fir::{Window, window_periodic};
use crate::linalg::{levinson, tridiagonal_top_eigenpairs};
use crate::spectral::{Spectrum, rfft, rfftfreq};
use crate::{Complex64, DspError, DspResult, detrend_constant};
use serde::{Deserialize, Serialize};
use std::f64::consts::PI;

/// Discrete prolate spheroidal sequences (Slepian tapers) of length `n` with time-bandwidth
/// product `nw`, the first `k` orders (SciPy `windows.dpss(n, nw, k)`), each unit energy.
pub fn dpss(n: usize, nw: f64, k: usize) -> DspResult<Vec<Vec<f64>>> {
    if n < 4 || k == 0 || nw <= 0.0 || nw >= n as f64 / 2.0 {
        return Err(DspError::InvalidArgument("dpss: need n ≥ 4, k ≥ 1 and 0 < NW < n/2".into()));
    }
    let w = nw / n as f64;
    let cos_w = (2.0 * PI * w).cos();
    let diag: Vec<f64> = (0..n).map(|i| ((n as f64 - 1.0 - 2.0 * i as f64) / 2.0).powi(2) * cos_w).collect();
    let off: Vec<f64> = (1..n).map(|i| i as f64 * (n - i) as f64 / 2.0).collect();
    let pairs = tridiagonal_top_eigenpairs(&diag, &off, k)?;
    let mut out = Vec::with_capacity(k);
    for (order, (_, mut v)) in pairs.into_iter().enumerate() {
        // sign convention as SciPy: even orders have positive mean, odd orders positive first-half slope
        let flip = if order % 2 == 0 { v.iter().sum::<f64>() < 0.0 } else { (0..n / 2).map(|i| v[i] * (n / 2 - i) as f64).sum::<f64>() < 0.0 };
        if flip {
            for x in &mut v {
                *x = -*x;
            }
        }
        let norm = v.iter().map(|x| x * x).sum::<f64>().sqrt();
        for x in &mut v {
            *x /= norm;
        }
        out.push(v);
    }
    Ok(out)
}

/// Sine tapers (Riedel & Sidorenko 1995): `v_k[t] = sqrt(2/(n+1)) sin(π (k+1)(t+1)/(n+1))`.
pub fn sine_tapers(n: usize, k: usize) -> Vec<Vec<f64>> {
    (0..k)
        .map(|j| (0..n).map(|t| (2.0 / (n as f64 + 1.0)).sqrt() * (PI * (j + 1) as f64 * (t + 1) as f64 / (n as f64 + 1.0)).sin()).collect())
        .collect()
}

/// Multitaper PSD estimate (density scaling). `tapers` are unit-energy; the estimates are averaged.
pub fn multitaper(x: &[f64], fs: f64, tapers: &[Vec<f64>], nfft: Option<usize>) -> DspResult<Spectrum> {
    let n = x.len();
    if n < 4 || tapers.is_empty() || tapers.iter().any(|t| t.len() != n) {
        return Err(DspError::InvalidArgument("multitaper: tapers must match the signal length".into()));
    }
    let nfft = nfft.unwrap_or(n).max(n);
    let d = detrend_constant(x);
    let n_bins = nfft / 2 + 1;
    let mut acc = vec![0.0; n_bins];
    for taper in tapers {
        let mut buf: Vec<f64> = d.iter().zip(taper).map(|(a, w)| a * w).collect();
        buf.resize(nfft, 0.0);
        let spec = rfft(&buf);
        for (k, c) in spec.iter().enumerate() {
            let mut p = c.norm_sqr() / fs;
            let is_nyq = nfft % 2 == 0 && k == n_bins - 1;
            if k != 0 && !is_nyq {
                p *= 2.0;
            }
            acc[k] += p;
        }
    }
    for a in &mut acc {
        *a /= tapers.len() as f64;
    }
    Ok(Spectrum { freqs_hz: rfftfreq(nfft, fs), power: acc, resolution_hz: fs / nfft as f64, n_segments: tapers.len() })
}

/// Burg's method for AR coefficients: returns `(a, sigma2)` with `a[0] = 1`.
pub fn burg(x: &[f64], order: usize) -> DspResult<(Vec<f64>, f64)> {
    let n = x.len();
    if order == 0 || n <= order + 1 {
        return Err(DspError::TooShort { needed: order + 2, got: n });
    }
    let mut f = x.to_vec();
    let mut b = x.to_vec();
    let mut a = vec![1.0];
    let mut err = x.iter().map(|v| v * v).sum::<f64>() / n as f64;
    for m in 1..=order {
        let mut num = 0.0;
        let mut den = 0.0;
        for i in m..n {
            num += f[i] * b[i - 1];
            den += f[i] * f[i] + b[i - 1] * b[i - 1];
        }
        let k = if den > 0.0 { -2.0 * num / den } else { 0.0 };
        let mut a_new = vec![0.0; m + 1];
        a_new[0] = 1.0;
        for i in 1..m {
            a_new[i] = a[i] + k * a[m - i];
        }
        a_new[m] = k;
        a = a_new;
        err *= 1.0 - k * k;
        let mut f_new = f.clone();
        let mut b_new = b.clone();
        for i in m..n {
            f_new[i] = f[i] + k * b[i - 1];
            b_new[i] = b[i - 1] + k * f[i];
        }
        f = f_new;
        b = b_new;
    }
    Ok((a, err))
}

/// Yule–Walker AR coefficients via the biased autocorrelation and Levinson recursion.
pub fn yule_walker(x: &[f64], order: usize) -> DspResult<(Vec<f64>, f64)> {
    let n = x.len();
    if order == 0 || n <= order + 1 {
        return Err(DspError::TooShort { needed: order + 2, got: n });
    }
    let d = detrend_constant(x);
    let r: Vec<f64> = (0..=order).map(|lag| (0..n - lag).map(|i| d[i] * d[i + lag]).sum::<f64>() / n as f64).collect();
    let (a, err, _) = levinson(&r, order)?;
    Ok((a, err))
}

/// PSD of an AR model `sigma2 / |A(e^{jw})|²` on `n_freqs` bins up to Nyquist (density scaling,
/// one-sided).
pub fn ar_spectrum(a: &[f64], sigma2: f64, fs: f64, n_freqs: usize) -> Spectrum {
    let n_freqs = n_freqs.max(2);
    let freqs: Vec<f64> = (0..n_freqs).map(|k| k as f64 * fs / (2.0 * (n_freqs - 1) as f64)).collect();
    let power: Vec<f64> = freqs
        .iter()
        .map(|f| {
            let w = 2.0 * PI * f / fs;
            let mut den = Complex64::new(0.0, 0.0);
            for (k, ak) in a.iter().enumerate() {
                den += Complex64::from_polar(*ak, -w * k as f64);
            }
            2.0 * sigma2 / fs / den.norm_sqr().max(1e-300)
        })
        .collect();
    Spectrum { freqs_hz: freqs, power, resolution_hz: fs / (2.0 * (n_freqs - 1) as f64), n_segments: 1 }
}

/// Lomb–Scargle periodogram of unevenly sampled data (`t` in seconds), with the floating-mean
/// phase shift τ (Scargle 1982). With `normalise_psd` the power is scaled to `units²/Hz` so that
/// it matches the periodogram/Welch density for evenly sampled data; otherwise the classic
/// variance-normalised power is returned.
pub fn lomb_scargle(t: &[f64], y: &[f64], freqs_hz: &[f64], normalise_psd: bool) -> DspResult<Spectrum> {
    let n = t.len().min(y.len());
    if n < 4 {
        return Err(DspError::TooShort { needed: 4, got: n });
    }
    let ym = y[..n].iter().sum::<f64>() / n as f64;
    let yc: Vec<f64> = y[..n].iter().map(|v| v - ym).collect();
    let var = yc.iter().map(|v| v * v).sum::<f64>() / (n as f64 - 1.0);
    // from one regular sample to the next the phase turns by the same angle: no sine is needed then
    let dt = (t[n - 1] - t[0]) / (n as f64 - 1.0);
    let regular = (0..n).all(|i| (t[i] - t[0] - i as f64 * dt).abs() < 1e-7 * dt.abs());
    let mut power = Vec::with_capacity(freqs_hz.len());
    for &f in freqs_hz {
        if f <= 0.0 {
            power.push(0.0);
            continue;
        }
        let w = 2.0 * PI * f;
        let turn = Complex64::from_polar(1.0, w * dt);
        let mut at = Complex64::new(1.0, 0.0);
        // sums over the samples with the phase counted from the first one
        let (mut yc_c, mut yc_s, mut cc, mut ss, mut cs) = (0.0, 0.0, 0.0, 0.0, 0.0);
        for i in 0..n {
            if !regular || i % 512 == 0 {
                at = Complex64::from_polar(1.0, w * (t[i] - t[0]));
            }
            let (c, s) = (at.re, at.im);
            yc_c += yc[i] * c;
            yc_s += yc[i] * s;
            cc += c * c;
            ss += s * s;
            cs += c * s;
            at *= turn;
        }
        // the shift that makes sine and cosine independent of each other
        let theta = 0.5 * (2.0 * cs).atan2(cc - ss);
        let (st, ct) = theta.sin_cos();
        let xc = yc_c * ct + yc_s * st;
        let xs = yc_s * ct - yc_c * st;
        let c2 = cc * ct * ct + 2.0 * cs * ct * st + ss * st * st;
        let s2 = ss * ct * ct - 2.0 * cs * ct * st + cc * st * st;
        let p = 0.5 * (xc * xc / c2.max(1e-300) + xs * xs / s2.max(1e-300));
        // density scaling: for even sampling P ≈ |X(f)|²/n, and the one-sided periodogram density is
        // 2|X|²/(fs·n), so P_psd = 2P/fs_eff with fs_eff the mean sampling rate
        let fs_eff = (n as f64 - 1.0) / (t[n - 1] - t[0]).max(1e-300);
        power.push(if normalise_psd { 2.0 * p / fs_eff } else { p / var.max(1e-300) });
    }
    let res = if freqs_hz.len() > 1 { freqs_hz[1] - freqs_hz[0] } else { 0.0 };
    Ok(Spectrum { freqs_hz: freqs_hz.to_vec(), power, resolution_hz: res, n_segments: 1 })
}

/// Cross-spectral density and auto-spectra by Welch's method (SciPy `csd`), with a periodic window
/// and 50% overlap. Returns `(freqs, Pxx, Pyy, Pxy)`.
pub fn welch_cross(x: &[f64], y: &[f64], fs: f64, window: Window, nperseg: usize) -> DspResult<(Vec<f64>, Vec<f64>, Vec<f64>, Vec<Complex64>)> {
    let n = x.len().min(y.len());
    if n < 4 {
        return Err(DspError::TooShort { needed: 4, got: n });
    }
    let nperseg = nperseg.max(2).min(n);
    let noverlap = nperseg / 2;
    let step = nperseg - noverlap;
    let win = window_periodic(window, nperseg);
    let scale = 1.0 / (fs * win.iter().map(|w| w * w).sum::<f64>());
    let n_bins = nperseg / 2 + 1;
    let n_seg = (n - noverlap) / step;
    let mut pxx = vec![0.0; n_bins];
    let mut pyy = vec![0.0; n_bins];
    let mut pxy = vec![Complex64::new(0.0, 0.0); n_bins];
    for s in 0..n_seg {
        let xs = detrend_constant(&x[s * step..s * step + nperseg]);
        let ys = detrend_constant(&y[s * step..s * step + nperseg]);
        let xw: Vec<f64> = xs.iter().zip(&win).map(|(a, w)| a * w).collect();
        let yw: Vec<f64> = ys.iter().zip(&win).map(|(a, w)| a * w).collect();
        let fx = rfft(&xw);
        let fy = rfft(&yw);
        for k in 0..n_bins {
            let mut m = scale;
            let is_nyq = nperseg % 2 == 0 && k == n_bins - 1;
            if k != 0 && !is_nyq {
                m *= 2.0;
            }
            pxx[k] += fx[k].norm_sqr() * m;
            pyy[k] += fy[k].norm_sqr() * m;
            pxy[k] += fx[k].conj() * fy[k] * m;
        }
    }
    let ns = n_seg.max(1) as f64;
    for k in 0..n_bins {
        pxx[k] /= ns;
        pyy[k] /= ns;
        pxy[k] /= ns;
    }
    Ok((rfftfreq(nperseg, fs), pxx, pyy, pxy))
}

#[derive(Debug, Clone, PartialEq, Serialize, Deserialize, Default)]
pub struct Coherence {
    pub freqs_hz: Vec<f64>,
    /// Magnitude-squared coherence in 0..=1.
    pub coherence: Vec<f64>,
    /// Cross-spectrum phase in radians (y relative to x).
    pub phase: Vec<f64>,
    pub n_segments: usize,
}

/// Magnitude-squared coherence (SciPy `coherence`) plus the cross-spectral phase.
pub fn coherence(x: &[f64], y: &[f64], fs: f64, window: Window, nperseg: usize) -> DspResult<Coherence> {
    let (freqs, pxx, pyy, pxy) = welch_cross(x, y, fs, window, nperseg)?;
    let n = x.len().min(y.len());
    let nperseg = nperseg.max(2).min(n);
    let n_segments = (n - nperseg / 2) / (nperseg - nperseg / 2);
    let coh: Vec<f64> = (0..freqs.len()).map(|k| pxy[k].norm_sqr() / (pxx[k] * pyy[k]).max(1e-300)).collect();
    let phase: Vec<f64> = pxy.iter().map(|c| c.im.atan2(c.re)).collect();
    Ok(Coherence { freqs_hz: freqs, coherence: coh, phase, n_segments })
}

/// Complex short-time Fourier transform with a periodic window. Returns
/// `(times_s, freqs_hz, frames[time][freq])`.
pub fn stft(x: &[f64], fs: f64, window: Window, nperseg: usize, noverlap: usize) -> DspResult<(Vec<f64>, Vec<f64>, Vec<Vec<Complex64>>)> {
    if nperseg == 0 || x.len() < nperseg {
        return Err(DspError::TooShort { needed: nperseg, got: x.len() });
    }
    if noverlap >= nperseg {
        return Err(DspError::InvalidArgument("noverlap must be less than nperseg".into()));
    }
    let win = window_periodic(window, nperseg);
    let step = nperseg - noverlap;
    let n_frames = (x.len() - noverlap) / step;
    let mut frames = Vec::with_capacity(n_frames);
    let mut times = Vec::with_capacity(n_frames);
    for f in 0..n_frames {
        let seg: Vec<f64> = x[f * step..f * step + nperseg].iter().zip(&win).map(|(a, w)| a * w).collect();
        frames.push(rfft(&seg));
        times.push((f * step) as f64 / fs + nperseg as f64 / (2.0 * fs));
    }
    Ok((times, rfftfreq(nperseg, fs), frames))
}

/// Inverse STFT by overlap-add with the same window (works with Hann at 50% or 75% overlap).
pub fn istft(frames: &[Vec<Complex64>], window: Window, nperseg: usize, noverlap: usize, n_out: usize) -> Vec<f64> {
    let win = window_periodic(window, nperseg);
    let step = nperseg - noverlap;
    let total = (frames.len().saturating_sub(1)) * step + nperseg;
    let mut out = vec![0.0; total];
    let mut norm = vec![0.0; total];
    for (f, frame) in frames.iter().enumerate() {
        let seg = crate::spectral::irfft(frame, nperseg);
        for i in 0..nperseg {
            out[f * step + i] += seg[i] * win[i];
            norm[f * step + i] += win[i] * win[i];
        }
    }
    for i in 0..total {
        if norm[i] > 1e-9 {
            out[i] /= norm[i];
        }
    }
    out.truncate(n_out);
    out
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn dpss_are_orthonormal_and_concentrated() {
        let t = dpss(128, 3.0, 5).unwrap();
        for i in 0..5 {
            for j in 0..5 {
                let dot: f64 = t[i].iter().zip(&t[j]).map(|(a, b)| a * b).sum();
                let want = if i == j { 1.0 } else { 0.0 };
                assert!((dot - want).abs() < 1e-8, "{i},{j}: {dot}");
            }
        }
        // the first taper is positive and bell shaped
        assert!(t[0].iter().all(|v| *v > -1e-12));
        assert!(t[0][64] > t[0][10]);
        // scipy.signal.windows.dpss(128, 3, 1)[0]: centre 0.16262882241832927, [10] 0.0036311271687047503
        assert!((t[0][64] - 0.16262882241832927).abs() < 1e-9, "{}", t[0][64]);
        assert!((t[0][10] - 0.0036311271687047503).abs() < 1e-9, "{}", t[0][10]);
    }

    #[test]
    fn multitaper_finds_tone() {
        let fs = 200.0;
        let x: Vec<f64> = (0..1000).map(|i| (2.0 * PI * 25.0 * i as f64 / fs).sin()).collect();
        let tapers = dpss(1000, 4.0, 7).unwrap();
        let s = multitaper(&x, fs, &tapers, None).unwrap();
        let peak = s.peak_frequency(1.0, 99.0).unwrap();
        assert!((peak - 25.0).abs() < 0.5, "{peak}");
        let s2 = multitaper(&x, fs, &sine_tapers(1000, 5), None).unwrap();
        assert!((s2.peak_frequency(1.0, 99.0).unwrap() - 25.0).abs() < 0.5);
    }

    #[test]
    fn burg_and_yule_walker_recover_ar2() {
        let n = 8000;
        let mut rng = 3u64;
        let mut x = vec![0.0; n];
        for i in 2..n {
            rng = rng.wrapping_mul(6364136223846793005).wrapping_add(1442695040888963407);
            let e = (rng >> 11) as f64 / (1u64 << 53) as f64 - 0.5;
            x[i] = 1.2 * x[i - 1] - 0.6 * x[i - 2] + e;
        }
        let (a, _) = burg(&x, 2).unwrap();
        assert!((a[1] + 1.2).abs() < 0.03 && (a[2] - 0.6).abs() < 0.03, "{a:?}");
        let (b, _) = yule_walker(&x, 2).unwrap();
        assert!((b[1] + 1.2).abs() < 0.05 && (b[2] - 0.6).abs() < 0.05, "{b:?}");
        let spec = ar_spectrum(&a, 1.0, 100.0, 256);
        let peak = spec.peak_frequency(1.0, 49.0).unwrap();
        // AR(2) resonance at acos(1.2/(2*sqrt(0.6)))/(2π)·fs ≈ 11.0 Hz
        assert!((peak - 11.0).abs() < 1.5, "{peak}");
    }

    #[test]
    fn coherence_of_shared_tone() {
        let fs = 100.0;
        let n = 4000;
        let mut rng = 9u64;
        let mut noise = || {
            rng = rng.wrapping_mul(6364136223846793005).wrapping_add(1442695040888963407);
            (rng >> 11) as f64 / (1u64 << 53) as f64 - 0.5
        };
        let x: Vec<f64> = (0..n).map(|i| (2.0 * PI * 10.0 * i as f64 / fs).sin() + 0.3 * noise()).collect();
        let y: Vec<f64> = (0..n).map(|i| (2.0 * PI * 10.0 * i as f64 / fs + 1.0).sin() + 0.3 * noise()).collect();
        let c = coherence(&x, &y, fs, Window::Hann, 256).unwrap();
        let k10 = c.freqs_hz.iter().position(|f| (f - 10.0).abs() < 0.2).unwrap();
        assert!(c.coherence[k10] > 0.95, "{}", c.coherence[k10]);
        assert!((c.phase[k10] - 1.0).abs() < 0.1, "{}", c.phase[k10]);
        let k30 = c.freqs_hz.iter().position(|f| (f - 30.0).abs() < 0.2).unwrap();
        assert!(c.coherence[k30] < 0.3);
    }

    #[test]
    fn lomb_scargle_on_uneven_samples() {
        let mut rng = 1u64;
        let mut t = Vec::new();
        let mut cur = 0.0;
        while cur < 300.0 {
            rng = rng.wrapping_mul(6364136223846793005).wrapping_add(1442695040888963407);
            cur += 0.8 + 0.4 * ((rng >> 11) as f64 / (1u64 << 53) as f64);
            t.push(cur);
        }
        let y: Vec<f64> = t.iter().map(|ti| (2.0 * PI * 0.1 * ti).sin()).collect();
        let freqs: Vec<f64> = (1..200).map(|k| k as f64 * 0.0025).collect();
        let s = lomb_scargle(&t, &y, &freqs, false).unwrap();
        let peak = s.peak_frequency(0.01, 0.5).unwrap();
        assert!((peak - 0.1).abs() < 0.005, "{peak}");
    }

    #[test]
    fn stft_round_trip() {
        let x: Vec<f64> = (0..1000).map(|i| (i as f64 * 0.07).sin() + 0.2 * (i as f64 * 0.31).cos()).collect();
        let (_, _, frames) = stft(&x, 100.0, Window::Hann, 64, 48).unwrap();
        let y = istft(&frames, Window::Hann, 64, 48, 1000);
        let err = x[64..900].iter().zip(&y[64..900]).map(|(a, b)| (a - b).abs()).fold(0.0, f64::max);
        assert!(err < 1e-9, "{err}");
    }

    #[test]
    fn lomb_scargle_is_the_same_with_and_without_the_short_way() {
        let regular: Vec<f64> = (0..900).map(|i| 3.0 + i as f64 * 0.25).collect();
        let uneven: Vec<f64> = regular.iter().enumerate().map(|(i, t)| t + 0.04 * ((i * 7919) % 13) as f64 / 13.0).collect();
        let freqs: Vec<f64> = (1..60).map(|k| 0.03 * k as f64).collect();
        for t in [regular, uneven] {
            let y: Vec<f64> = t.iter().map(|t| (2.0 * PI * 0.3 * t).sin() + 0.4 * (2.0 * PI * 1.1 * t).cos() + 7.0).collect();
            let fast = lomb_scargle(&t, &y, &freqs, false).unwrap();
            let m = y.iter().sum::<f64>() / y.len() as f64;
            let var = y.iter().map(|v| (v - m).powi(2)).sum::<f64>() / (y.len() as f64 - 1.0);
            for (f, p) in freqs.iter().zip(&fast.power) {
                let w = 2.0 * PI * f;
                let sum = |g: &dyn Fn(f64, f64) -> f64| t.iter().zip(&y).map(|(t, v)| g(*t, v - m)).sum::<f64>();
                let tau = sum(&|t, _| (2.0 * w * t).sin()).atan2(sum(&|t, _| (2.0 * w * t).cos())) / (2.0 * w);
                let (c, s) = (sum(&|t, v| v * (w * (t - tau)).cos()), sum(&|t, v| v * (w * (t - tau)).sin()));
                let (cc, ss) = (sum(&|t, _| (w * (t - tau)).cos().powi(2)), sum(&|t, _| (w * (t - tau)).sin().powi(2)));
                let direct = 0.5 * (c * c / cc + s * s / ss) / var;
                assert!((p - direct).abs() < 1e-7 * (1.0 + direct), "{f} Hz: {p} {direct}");
            }
        }
    }
}
