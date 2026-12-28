//! Frame-based audio and speech features: framing, mel filter bank and MFCC, spectral shape
//! descriptors, zero-crossing rate and energy, pitch (autocorrelation and YIN), LPC and formants,
//! energy-based voice activity detection and spectral-subtraction denoising.

use crate::fir::{Window, window_periodic};
use crate::linalg::levinson;
use crate::spectral::{irfft, rfft};
use crate::transforms::{dct2, polynomial_roots};
use crate::{DspError, DspResult};
use serde::{Deserialize, Serialize};
use std::f64::consts::PI;

/// Split into frames of `frame_len` samples every `hop` samples (no padding).
pub fn frames(x: &[f64], frame_len: usize, hop: usize) -> Vec<&[f64]> {
    if frame_len == 0 || hop == 0 || x.len() < frame_len {
        return Vec::new();
    }
    (0..=(x.len() - frame_len) / hop).map(|i| &x[i * hop..i * hop + frame_len]).collect()
}

pub fn frame_times(n: usize, frame_len: usize, hop: usize, fs: f64) -> Vec<f64> {
    if frame_len == 0 || hop == 0 || n < frame_len {
        return Vec::new();
    }
    (0..=(n - frame_len) / hop).map(|i| (i * hop) as f64 / fs + frame_len as f64 / (2.0 * fs)).collect()
}

pub fn hz_to_mel(f: f64) -> f64 {
    2595.0 * (1.0 + f / 700.0).log10()
}

pub fn mel_to_hz(m: f64) -> f64 {
    700.0 * (10f64.powf(m / 2595.0) - 1.0)
}

/// Triangular mel filter bank (HTK mel scale) as `n_mels` rows over `nfft/2 + 1` bins.
pub fn mel_filterbank(n_mels: usize, nfft: usize, fs: f64, fmin: f64, fmax: f64) -> Vec<Vec<f64>> {
    let n_bins = nfft / 2 + 1;
    let fmax = fmax.min(fs / 2.0);
    let m_lo = hz_to_mel(fmin);
    let m_hi = hz_to_mel(fmax);
    let centres: Vec<f64> = (0..n_mels + 2).map(|i| mel_to_hz(m_lo + (m_hi - m_lo) * i as f64 / (n_mels + 1) as f64)).collect();
    let bin_hz = fs / nfft as f64;
    let mut bank = vec![vec![0.0; n_bins]; n_mels];
    for m in 0..n_mels {
        let (f0, f1, f2) = (centres[m], centres[m + 1], centres[m + 2]);
        for k in 0..n_bins {
            let f = k as f64 * bin_hz;
            let v = if f >= f0 && f <= f1 {
                (f - f0) / (f1 - f0).max(1e-12)
            } else if f > f1 && f <= f2 {
                (f2 - f) / (f2 - f1).max(1e-12)
            } else {
                0.0
            };
            bank[m][k] = v;
        }
    }
    bank
}

/// Log-mel spectrogram: `(times_s, mel_centres_hz, log_power[frame][mel])`.
pub fn mel_spectrogram(
    x: &[f64],
    fs: f64,
    frame_len: usize,
    hop: usize,
    n_mels: usize,
    fmin: f64,
    fmax: f64,
) -> DspResult<(Vec<f64>, Vec<f64>, Vec<Vec<f64>>)> {
    let frs = frames(x, frame_len, hop);
    if frs.is_empty() {
        return Err(DspError::TooShort { needed: frame_len, got: x.len() });
    }
    let bank = mel_filterbank(n_mels, frame_len, fs, fmin, fmax);
    let win = window_periodic(Window::Hann, frame_len);
    let mut out = Vec::with_capacity(frs.len());
    for fr in &frs {
        let seg: Vec<f64> = fr.iter().zip(&win).map(|(a, w)| a * w).collect();
        let spec = rfft(&seg);
        let power: Vec<f64> = spec.iter().map(|c| c.norm_sqr()).collect();
        let mel: Vec<f64> = bank.iter().map(|row| (row.iter().zip(&power).map(|(a, b)| a * b).sum::<f64>() + 1e-12).ln()).collect();
        out.push(mel);
    }
    let m_lo = hz_to_mel(fmin);
    let m_hi = hz_to_mel(fmax.min(fs / 2.0));
    let centres: Vec<f64> = (1..=n_mels).map(|i| mel_to_hz(m_lo + (m_hi - m_lo) * i as f64 / (n_mels + 1) as f64)).collect();
    Ok((frame_times(x.len(), frame_len, hop, fs), centres, out))
}

/// MFCCs: DCT-II (orthonormal) of the log-mel energies, first `n_mfcc` coefficients per frame.
pub fn mfcc(x: &[f64], fs: f64, frame_len: usize, hop: usize, n_mels: usize, n_mfcc: usize) -> DspResult<(Vec<f64>, Vec<Vec<f64>>)> {
    let (times, _, logmel) = mel_spectrogram(x, fs, frame_len, hop, n_mels, 0.0, fs / 2.0)?;
    let n_mfcc = n_mfcc.min(n_mels);
    let coeffs: Vec<Vec<f64>> = logmel
        .iter()
        .map(|row| {
            let d = dct2(row);
            // orthonormal scaling
            let n = row.len() as f64;
            d.iter().enumerate().take(n_mfcc).map(|(k, v)| if k == 0 { v * (1.0 / n).sqrt() } else { v * (2.0 / n).sqrt() }).collect()
        })
        .collect();
    Ok((times, coeffs))
}

#[derive(Debug, Clone, Copy, PartialEq, Serialize, Deserialize, Default)]
pub struct SpectralShape {
    pub centroid_hz: f64,
    pub bandwidth_hz: f64,
    pub rolloff_hz: f64,
    pub flatness: f64,
    pub crest: f64,
    pub entropy: f64,
    pub peak_hz: f64,
}

/// Shape descriptors of one power spectrum (`rolloff` at 85% of the energy).
pub fn spectral_shape(freqs_hz: &[f64], power: &[f64]) -> SpectralShape {
    let total: f64 = power.iter().sum::<f64>().max(1e-300);
    let centroid = freqs_hz.iter().zip(power).map(|(f, p)| f * p).sum::<f64>() / total;
    let bandwidth = (freqs_hz.iter().zip(power).map(|(f, p)| (f - centroid).powi(2) * p).sum::<f64>() / total).sqrt();
    let mut acc = 0.0;
    let mut rolloff = freqs_hz.last().copied().unwrap_or(0.0);
    for (f, p) in freqs_hz.iter().zip(power) {
        acc += p;
        if acc >= 0.85 * total {
            rolloff = *f;
            break;
        }
    }
    let n = power.len().max(1) as f64;
    let geo = (power.iter().map(|p| (p + 1e-300).ln()).sum::<f64>() / n).exp();
    let arith = total / n;
    let flatness = geo / arith.max(1e-300);
    let peak = power.iter().copied().fold(0.0, f64::max);
    let crest = peak / arith.max(1e-300);
    let entropy = -power.iter().map(|p| p / total).filter(|v| *v > 0.0).map(|v| v * v.ln()).sum::<f64>() / n.ln().max(1e-300);
    let peak_hz = freqs_hz.iter().zip(power).fold((0.0, 0.0), |b, (f, p)| if *p > b.1 { (*f, *p) } else { b }).0;
    SpectralShape { centroid_hz: centroid, bandwidth_hz: bandwidth, rolloff_hz: rolloff, flatness, crest, entropy, peak_hz }
}

/// Spectral flux between successive frames (L2 norm of positive magnitude differences).
pub fn spectral_flux(x: &[f64], frame_len: usize, hop: usize) -> Vec<f64> {
    let frs = frames(x, frame_len, hop);
    let win = window_periodic(Window::Hann, frame_len);
    let mut prev: Option<Vec<f64>> = None;
    let mut out = Vec::new();
    for fr in frs {
        let seg: Vec<f64> = fr.iter().zip(&win).map(|(a, w)| a * w).collect();
        let mag: Vec<f64> = rfft(&seg).iter().map(|c| c.norm()).collect();
        if let Some(p) = &prev {
            out.push(mag.iter().zip(p).map(|(a, b)| (a - b).max(0.0).powi(2)).sum::<f64>().sqrt());
        } else {
            out.push(0.0);
        }
        prev = Some(mag);
    }
    out
}

pub fn zero_crossing_rate(x: &[f64], frame_len: usize, hop: usize) -> Vec<f64> {
    frames(x, frame_len, hop)
        .iter()
        .map(|fr| fr.windows(2).filter(|w| (w[0] >= 0.0) != (w[1] >= 0.0)).count() as f64 / (frame_len.max(2) - 1) as f64)
        .collect()
}

pub fn short_time_energy(x: &[f64], frame_len: usize, hop: usize) -> Vec<f64> {
    frames(x, frame_len, hop).iter().map(|fr| fr.iter().map(|v| v * v).sum::<f64>() / frame_len as f64).collect()
}

/// RMS level in dBFS (full scale = 1).
pub fn rms_dbfs(x: &[f64]) -> f64 {
    let r = crate::stats::rms(x);
    20.0 * r.max(1e-12).log10()
}

/// Pitch of one frame by the normalised autocorrelation peak within `[fmin, fmax]`.
/// Returns `(f0_hz, clarity)`; clarity near 1 means a clean periodic frame.
pub fn pitch_autocorr(frame: &[f64], fs: f64, fmin: f64, fmax: f64) -> (f64, f64) {
    let n = frame.len();
    let m = frame.iter().sum::<f64>() / n.max(1) as f64;
    let d: Vec<f64> = frame.iter().map(|v| v - m).collect();
    let lag_min = (fs / fmax).floor().max(1.0) as usize;
    let lag_max = ((fs / fmin).ceil() as usize).min(n.saturating_sub(2));
    if lag_max <= lag_min {
        return (f64::NAN, 0.0);
    }
    let r0: f64 = d.iter().map(|v| v * v).sum::<f64>().max(1e-300);
    let mut best = (0usize, f64::NEG_INFINITY);
    let mut prev = f64::NEG_INFINITY;
    let mut rising = false;
    for lag in lag_min..=lag_max {
        let r: f64 = (0..n - lag).map(|i| d[i] * d[i + lag]).sum::<f64>() / r0;
        if r > prev {
            rising = true;
        } else if rising && prev > best.1 {
            best = (lag - 1, prev);
            rising = false;
        }
        prev = r;
    }
    if best.0 == 0 {
        return (f64::NAN, 0.0);
    }
    // parabolic refinement
    let lag = best.0;
    let rr = |l: usize| -> f64 { (0..n - l).map(|i| d[i] * d[i + l]).sum::<f64>() / r0 };
    let (a, b, c) = (rr(lag - 1), rr(lag), rr(lag + 1));
    let denom = a - 2.0 * b + c;
    let delta = if denom.abs() > 1e-12 { 0.5 * (a - c) / denom } else { 0.0 };
    (fs / (lag as f64 + delta), best.1.clamp(0.0, 1.0))
}

/// Pitch of one frame by YIN (de Cheveigné & Kawahara 2002) with the absolute threshold.
pub fn pitch_yin(frame: &[f64], fs: f64, fmin: f64, fmax: f64, threshold: f64) -> (f64, f64) {
    let n = frame.len();
    let w = n / 2;
    if w < 4 {
        return (f64::NAN, 0.0);
    }
    let tau_min = (fs / fmax).floor().max(1.0) as usize;
    let tau_max = ((fs / fmin).ceil() as usize).min(w - 1);
    if tau_max <= tau_min {
        return (f64::NAN, 0.0);
    }
    let mut d = vec![0.0; tau_max + 1];
    for (tau, dt) in d.iter_mut().enumerate().skip(1) {
        *dt = (0..w).map(|j| (frame[j] - frame[j + tau]).powi(2)).sum();
    }
    let mut cmnd = vec![1.0; tau_max + 1];
    let mut running = 0.0;
    for tau in 1..=tau_max {
        running += d[tau];
        cmnd[tau] = if running > 0.0 { d[tau] * tau as f64 / running } else { 1.0 };
    }
    let mut tau_sel = None;
    for tau in tau_min..=tau_max {
        if cmnd[tau] < threshold {
            let mut t = tau;
            while t + 1 <= tau_max && cmnd[t + 1] < cmnd[t] {
                t += 1;
            }
            tau_sel = Some(t);
            break;
        }
    }
    let tau = match tau_sel {
        Some(t) => t,
        None => (tau_min..=tau_max).min_by(|a, b| cmnd[*a].total_cmp(&cmnd[*b])).unwrap(),
    };
    let (a, b, c) = (cmnd[tau.saturating_sub(1).max(1)], cmnd[tau], cmnd[(tau + 1).min(tau_max)]);
    let denom = a - 2.0 * b + c;
    let delta = if denom.abs() > 1e-12 { 0.5 * (a - c) / denom } else { 0.0 };
    (fs / (tau as f64 + delta), (1.0 - cmnd[tau]).clamp(0.0, 1.0))
}

#[derive(Debug, Clone, Copy, PartialEq, Eq, Serialize, Deserialize)]
#[serde(rename_all = "snake_case")]
pub enum PitchMethod {
    Autocorrelation,
    Yin,
}

/// Frame-wise pitch track: `(times_s, f0_hz (NaN when unvoiced), confidence)`.
pub fn pitch_track(
    x: &[f64],
    fs: f64,
    frame_len: usize,
    hop: usize,
    fmin: f64,
    fmax: f64,
    method: PitchMethod,
    voiced_threshold: f64,
) -> (Vec<f64>, Vec<f64>, Vec<f64>) {
    let times = frame_times(x.len(), frame_len, hop, fs);
    let mut f0 = Vec::with_capacity(times.len());
    let mut conf = Vec::with_capacity(times.len());
    for fr in frames(x, frame_len, hop) {
        let (f, c) = match method {
            PitchMethod::Autocorrelation => pitch_autocorr(fr, fs, fmin, fmax),
            PitchMethod::Yin => pitch_yin(fr, fs, fmin, fmax, 0.15),
        };
        let voiced = c >= voiced_threshold && f.is_finite();
        f0.push(if voiced { f } else { f64::NAN });
        conf.push(c);
    }
    drop_octave_jumps(&mut f0);
    (times, f0, conf)
}

/// A voice cannot double or halve its pitch for one or two frames. Where the track leaves the median
/// of its voiced neighbours by more than a third for so short a time, the frame lies on the edge of a
/// sound and its period was read wrongly: it counts as unvoiced.
fn drop_octave_jumps(f0: &mut [f64]) {
    let raw = f0.to_vec();
    for (i, value) in f0.iter_mut().enumerate().filter(|(_, v)| v.is_finite()) {
        let near: Vec<f64> = raw[i.saturating_sub(4)..(i + 5).min(raw.len())].iter().copied().filter(|v| v.is_finite()).collect();
        let usual = crate::stats::median(&near);
        if near.len() >= 5 && (*value > 1.34 * usual || *value < usual / 1.34) {
            *value = f64::NAN;
        }
    }
}

/// Linear prediction coefficients (autocorrelation method), `a[0] = 1`.
pub fn lpc(frame: &[f64], order: usize) -> DspResult<Vec<f64>> {
    let n = frame.len();
    if n <= order + 1 {
        return Err(DspError::TooShort { needed: order + 2, got: n });
    }
    let win = window_periodic(Window::Hamming, n);
    let w: Vec<f64> = frame.iter().zip(&win).map(|(a, b)| a * b).collect();
    let r: Vec<f64> = (0..=order).map(|lag| (0..n - lag).map(|i| w[i] * w[i + lag]).sum()).collect();
    if r[0] <= 0.0 {
        return Err(DspError::InvalidArgument("silent frame".into()));
    }
    let (a, _, _) = levinson(&r, order)?;
    Ok(a)
}

/// LPC spectral envelope `1/|A(e^{jw})|²` on `n_freqs` bins.
pub fn lpc_envelope(a: &[f64], gain: f64, fs: f64, n_freqs: usize) -> (Vec<f64>, Vec<f64>) {
    let s = crate::psd::ar_spectrum(a, gain, fs, n_freqs);
    (s.freqs_hz, s.power)
}

/// Formant frequencies (Hz) from the LPC polynomial roots with bandwidth below `max_bw_hz`.
pub fn formants(a: &[f64], fs: f64, max_bw_hz: f64) -> Vec<(f64, f64)> {
    let roots = polynomial_roots(a);
    let mut out: Vec<(f64, f64)> = roots
        .iter()
        .filter(|r| r.im > 0.0)
        .map(|r| {
            let freq = r.im.atan2(r.re) * fs / (2.0 * PI);
            let bw = -0.5 * fs / PI * r.norm().max(1e-300).ln();
            (freq, bw)
        })
        .filter(|(f, bw)| *f > 90.0 && *bw < max_bw_hz)
        .collect();
    out.sort_by(|a, b| a.0.total_cmp(&b.0));
    out
}

/// Does the sound repeat itself 60 to 500 times a second, as a voice does? Five places are asked.
fn has_a_pitch(x: &[f64], fs: f64) -> bool {
    let width = (0.06 * fs) as usize;
    if width < 32 || x.len() < 2 * width {
        return false;
    }
    let sings = |k: usize| {
        let start = (x.len() - width) * k / 4;
        let mean = crate::stats::mean(&x[start..start + width]);
        let frame: Vec<f64> = x[start..start + width].iter().map(|v| v - mean).collect();
        let own = crate::linalg::dot(&frame, &frame);
        let alike = |lag: usize| crate::linalg::dot(&frame[..width - lag], &frame[lag..]) / own.max(1e-300) * width as f64 / (width - lag) as f64;
        ((fs / 500.0) as usize..(fs / 60.0) as usize).filter(|lag| *lag > 0 && 2 * *lag < width).any(|lag| alike(lag) > 0.6)
    };
    (0..5).filter(|k| sings(*k)).count() >= 3
}

/// Energy-based voice/sound activity: frames whose RMS in dB is more than `margin_db` above the
/// estimated noise floor (the 10th percentile of frame levels). A vowel that is held from the first to
/// the last moment has no such floor: a steady sound with a pitch is active as a whole. Returns
/// per-frame flags and merged active segments in seconds.
pub fn activity_energy(x: &[f64], fs: f64, frame_len: usize, hop: usize, margin_db: f64, min_duration_s: f64) -> (Vec<bool>, Vec<(f64, f64)>) {
    let e = short_time_energy(x, frame_len, hop);
    let db: Vec<f64> = e.iter().map(|v| 10.0 * v.max(1e-20).log10()).collect();
    let (floor, loud) = (crate::stats::percentile(&db, 10.0), crate::stats::percentile(&db, 95.0));
    let threshold = if loud - floor < margin_db && has_a_pitch(x, fs) { loud - 2.0 * margin_db } else { floor + margin_db };
    let flags: Vec<bool> = db.iter().map(|v| *v > threshold).collect();
    let mut segs = Vec::new();
    let mut start: Option<usize> = None;
    for (i, f) in flags.iter().enumerate() {
        match (f, start) {
            (true, None) => start = Some(i),
            (false, Some(s)) => {
                segs.push((s, i));
                start = None;
            }
            _ => {}
        }
    }
    if let Some(s) = start {
        segs.push((s, flags.len()));
    }
    let to_s = |i: usize| i as f64 * hop as f64 / fs;
    let segs: Vec<(f64, f64)> =
        segs.into_iter().map(|(a, b)| (to_s(a), to_s(b) + frame_len as f64 / fs)).filter(|(a, b)| b - a >= min_duration_s).collect();
    (flags, segs)
}

/// Spectral subtraction (Boll 1979) with over-subtraction `alpha` and spectral floor `beta`.
/// The noise magnitude spectrum is the mean of the `noise_frames` quietest frames. Analysis and
/// synthesis use a sine window at 50% overlap (perfect reconstruction when nothing is changed).
pub fn spectral_subtraction(x: &[f64], frame_len: usize, noise_frames: usize, alpha: f64, beta: f64) -> DspResult<Vec<f64>> {
    let frame_len = (frame_len.max(8) / 2) * 2;
    let hop = frame_len / 2;
    if x.len() < frame_len {
        return Err(DspError::TooShort { needed: frame_len, got: x.len() });
    }
    // pad half a frame at both ends so every original sample is covered by two frames
    let mut padded = vec![0.0; hop];
    padded.extend_from_slice(x);
    padded.extend(std::iter::repeat_n(0.0, hop + (hop - (x.len() % hop)) % hop));
    let frs = frames(&padded, frame_len, hop);
    let win: Vec<f64> = (0..frame_len).map(|i| (PI * (i as f64 + 0.5) / frame_len as f64).sin()).collect();
    let specs: Vec<Vec<crate::Complex64>> = frs.iter().map(|fr| rfft(&fr.iter().zip(&win).map(|(a, w)| a * w).collect::<Vec<_>>())).collect();
    let n_bins = specs[0].len();
    let energies: Vec<f64> = specs.iter().map(|s| s.iter().map(|c| c.norm_sqr()).sum::<f64>()).collect();
    let mut order: Vec<usize> = (0..specs.len()).collect();
    order.sort_by(|a, b| energies[*a].total_cmp(&energies[*b]));
    let chosen: Vec<usize> = order.into_iter().take(noise_frames.max(1)).collect();
    let mut noise = vec![0.0; n_bins];
    for &i in &chosen {
        for k in 0..n_bins {
            noise[k] += specs[i][k].norm();
        }
    }
    for v in &mut noise {
        *v /= chosen.len() as f64;
    }
    let total = (frs.len() - 1) * hop + frame_len;
    let mut out = vec![0.0; total];
    for (f, spec) in specs.iter().enumerate() {
        let cleaned: Vec<crate::Complex64> = spec
            .iter()
            .enumerate()
            .map(|(k, c)| {
                let mag = c.norm();
                let sub = (mag - alpha * noise[k]).max(beta * mag);
                if mag > 0.0 { c * (sub / mag) } else { *c }
            })
            .collect();
        let seg = irfft(&cleaned, frame_len);
        for i in 0..frame_len {
            out[f * hop + i] += seg[i] * win[i];
        }
    }
    Ok(out[hop..hop + x.len()].to_vec())
}

/// Signal-to-noise estimate in dB from the loudest and quietest 10% of frames.
pub fn snr_estimate_db(x: &[f64], frame_len: usize) -> f64 {
    let e = short_time_energy(x, frame_len, frame_len / 2);
    if e.len() < 10 {
        return f64::NAN;
    }
    let hi = crate::stats::percentile(&e, 90.0);
    let lo = crate::stats::percentile(&e, 10.0).max(1e-20);
    10.0 * (hi / lo).log10()
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn mel_scale_round_trip_and_bank_shape() {
        assert!((mel_to_hz(hz_to_mel(1000.0)) - 1000.0).abs() < 1e-9);
        let bank = mel_filterbank(20, 512, 16000.0, 0.0, 8000.0);
        assert_eq!(bank.len(), 20);
        assert_eq!(bank[0].len(), 257);
        for row in &bank {
            assert!(row.iter().copied().fold(0.0, f64::max) > 0.0);
        }
    }

    #[test]
    fn pitch_of_a_tone() {
        let fs = 8000.0;
        let frame: Vec<f64> = (0..1024).map(|i| (2.0 * PI * 220.0 * i as f64 / fs).sin() + 0.3 * (2.0 * PI * 440.0 * i as f64 / fs).sin()).collect();
        let (f, c) = pitch_autocorr(&frame, fs, 60.0, 500.0);
        assert!((f - 220.0).abs() < 2.0, "{f}");
        assert!(c > 0.9);
        let (fy, cy) = pitch_yin(&frame, fs, 60.0, 500.0, 0.15);
        assert!((fy - 220.0).abs() < 2.0, "{fy}");
        assert!(cy > 0.9);
    }

    #[test]
    fn mfcc_and_shape() {
        let fs = 8000.0;
        let x: Vec<f64> = (0..8000).map(|i| (2.0 * PI * 300.0 * i as f64 / fs).sin()).collect();
        let (t, c) = mfcc(&x, fs, 256, 128, 26, 13).unwrap();
        assert_eq!(t.len(), c.len());
        assert_eq!(c[0].len(), 13);
        let spec = crate::spectral::periodogram(&x, fs, crate::spectral::Detrend::Constant, crate::spectral::Scaling::Density).unwrap();
        let sh = spectral_shape(&spec.freqs_hz, &spec.power);
        assert!((sh.centroid_hz - 300.0).abs() < 5.0, "{}", sh.centroid_hz);
        assert!(sh.flatness < 0.01);
        assert!((sh.peak_hz - 300.0).abs() < 1.0);
    }

    #[test]
    fn formants_of_synthetic_vowel() {
        // two-resonance all-pole model: resonances at 700 and 1200 Hz
        let fs = 8000.0;
        let mut a = vec![1.0];
        for (f, bw) in [(700.0, 60.0), (1200.0, 80.0)] {
            let r = (-PI * bw / fs).exp();
            let th = 2.0 * PI * f / fs;
            a = crate::transforms::convolve(&a, &[1.0, -2.0 * r * th.cos(), r * r]);
        }
        // excite with impulses
        let mut x = vec![0.0; 4000];
        for i in 0..4000 {
            let mut v = if i % 80 == 0 { 1.0 } else { 0.0 };
            for k in 1..a.len() {
                if i >= k {
                    v -= a[k] * x[i - k];
                }
            }
            x[i] = v;
        }
        let coef = lpc(&x[1000..2024], 8).unwrap();
        let fm = formants(&coef, fs, 400.0);
        assert!(fm.len() >= 2, "{fm:?}");
        assert!((fm[0].0 - 700.0).abs() < 40.0 && (fm[1].0 - 1200.0).abs() < 40.0, "{fm:?}");
    }

    #[test]
    fn activity_and_subtraction() {
        let fs = 8000.0;
        let mut rng = 1u64;
        let mut noise = || {
            rng = rng.wrapping_mul(6364136223846793005).wrapping_add(1442695040888963407);
            ((rng >> 11) as f64 / (1u64 << 53) as f64 - 0.5) * 0.05
        };
        let x: Vec<f64> = (0..16000)
            .map(|i| {
                let tone = if (4000..8000).contains(&i) { (2.0 * PI * 400.0 * i as f64 / fs).sin() } else { 0.0 };
                tone + noise()
            })
            .collect();
        let (_, segs) = activity_energy(&x, fs, 256, 128, 10.0, 0.1);
        assert_eq!(segs.len(), 1, "{segs:?}");
        assert!((segs[0].0 - 0.5).abs() < 0.05 && (segs[0].1 - 1.0).abs() < 0.05, "{segs:?}");
        let y = spectral_subtraction(&x, 512, 10, 2.0, 0.02).unwrap();
        let noise_before: f64 = x[..3500].iter().map(|v| v * v).sum();
        let noise_after: f64 = y[..3500].iter().map(|v| v * v).sum();
        assert!(noise_after < 0.3 * noise_before, "{noise_before} {noise_after}");
        assert!(snr_estimate_db(&x, 256) > 20.0);
        // a vowel held all the time is active all the time, a steady hiss is not
        let vowel: Vec<f64> = (0..16000)
            .map(|i| (1..8).map(|k| (2.0 * PI * 130.0 * k as f64 * i as f64 / fs).sin() / k as f64).sum::<f64>() * 0.2 + 0.1 * noise())
            .collect();
        let (flags, segs) = activity_energy(&vowel, fs, 256, 128, 10.0, 0.1);
        assert!(flags.iter().all(|f| *f) && segs.len() == 1, "{segs:?}");
        let hiss: Vec<f64> = (0..16000).map(|_| noise()).collect();
        assert!(activity_energy(&hiss, fs, 256, 128, 10.0, 0.1).1.is_empty());
    }
}
