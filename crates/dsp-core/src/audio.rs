//! Audio Toolbox equivalents: gammatone/ERB and bark filter banks, GTCC, delta features,
//! spectral descriptors (skewness, kurtosis, entropy, crest, slope, decrease, flatness, rolloff),
//! pitch by PEF / cepstrum / LHS / SRH, harmonic ratio, ITU-R BS.1770 integrated loudness with
//! K-weighting, A/C weighting, octave and third-octave band levels, and a phase vocoder for time
//! stretching and pitch shifting.

use crate::features::frames;
use crate::spectral::{irfft, rfft, rfftfreq};
use crate::transforms::lfilter_ba;
use crate::{Complex64, DspError, DspResult};
use std::f64::consts::PI;

// ---------------------------------------------------------------------------------------------
// Auditory scales and filter banks

pub fn hz_to_erb(f: f64) -> f64 {
    21.4 * (1.0 + 0.00437 * f).log10()
}

pub fn erb_to_hz(e: f64) -> f64 {
    (10f64.powf(e / 21.4) - 1.0) / 0.00437
}

/// Equivalent rectangular bandwidth at `f` (Glasberg & Moore).
pub fn erb_bandwidth(f: f64) -> f64 {
    24.7 * (4.37 * f / 1000.0 + 1.0)
}

pub fn hz_to_bark(f: f64) -> f64 {
    13.0 * (0.00076 * f).atan() + 3.5 * ((f / 7500.0).powi(2)).atan()
}

/// Centre frequencies spaced evenly on the ERB scale between `f_lo` and `f_hi`.
pub fn erb_centre_frequencies(n: usize, f_lo: f64, f_hi: f64) -> Vec<f64> {
    let (lo, hi) = (hz_to_erb(f_lo), hz_to_erb(f_hi));
    (0..n.max(1)).map(|i| erb_to_hz(lo + (hi - lo) * i as f64 / (n.max(2) - 1) as f64)).collect()
}

/// Fourth-order gammatone filter as a cascade of four first-order complex sections
/// (Slaney 1993 "ERB gammatone"); returns the real band-pass output.
pub fn gammatone_filter(x: &[f64], fs: f64, fc: f64) -> Vec<f64> {
    let b = 1.019 * erb_bandwidth(fc);
    let decay = (-2.0 * PI * b / fs).exp();
    let omega = 2.0 * PI * fc / fs;
    // complex one-pole applied four times on the baseband-shifted signal
    let mut state = [Complex64::new(0.0, 0.0); 4];
    let gain = (1.0 - decay).powi(4);
    let mut out = Vec::with_capacity(x.len());
    for (n, &v) in x.iter().enumerate() {
        let shift = Complex64::from_polar(1.0, -omega * n as f64);
        let mut sample = Complex64::new(v, 0.0) * shift;
        for s in state.iter_mut() {
            *s = sample + *s * decay;
            sample = *s;
        }
        let back = sample * Complex64::from_polar(1.0, omega * n as f64);
        out.push(2.0 * gain * back.re);
    }
    out
}

/// Gammatone filter bank outputs (`gammatoneFilterBank`): one row per centre frequency.
pub fn gammatone_bank(x: &[f64], fs: f64, n_bands: usize, f_lo: f64, f_hi: f64) -> (Vec<f64>, Vec<Vec<f64>>) {
    let centres = erb_centre_frequencies(n_bands, f_lo, f_hi.min(fs / 2.0 * 0.95));
    let rows = centres.iter().map(|&fc| gammatone_filter(x, fs, fc)).collect();
    (centres, rows)
}

/// Triangular filter bank on an arbitrary scale (bark or ERB), weights over the FFT bins of `nfft`.
pub fn triangular_bank(
    scale_to: fn(f64) -> f64,
    scale_from: &dyn Fn(f64) -> f64,
    n_bands: usize,
    nfft: usize,
    fs: f64,
    f_lo: f64,
    f_hi: f64,
) -> (Vec<f64>, Vec<Vec<f64>>) {
    let n_bins = nfft / 2 + 1;
    let lo = scale_to(f_lo);
    let hi = scale_to(f_hi);
    let edges: Vec<f64> = (0..n_bands + 2).map(|i| scale_from(lo + (hi - lo) * i as f64 / (n_bands + 1) as f64)).collect();
    let bin_freq: Vec<f64> = (0..n_bins).map(|k| k as f64 * fs / nfft as f64).collect();
    let mut bank = Vec::with_capacity(n_bands);
    for b in 0..n_bands {
        let (l, c, r) = (edges[b], edges[b + 1], edges[b + 2]);
        bank.push(
            bin_freq
                .iter()
                .map(|&f| {
                    if f >= l && f <= c {
                        (f - l) / (c - l).max(1e-9)
                    } else if f > c && f <= r {
                        (r - f) / (r - c).max(1e-9)
                    } else {
                        0.0
                    }
                })
                .collect(),
        );
    }
    (edges[1..=n_bands].to_vec(), bank)
}

fn bark_to_hz(b: f64) -> f64 {
    // numerical inverse of hz_to_bark by bisection
    let (mut lo, mut hi) = (0.0, 20000.0);
    for _ in 0..60 {
        let mid = 0.5 * (lo + hi);
        if hz_to_bark(mid) < b {
            lo = mid;
        } else {
            hi = mid;
        }
    }
    0.5 * (lo + hi)
}

pub fn bark_bank(n_bands: usize, nfft: usize, fs: f64, f_lo: f64, f_hi: f64) -> (Vec<f64>, Vec<Vec<f64>>) {
    triangular_bank(hz_to_bark, &bark_to_hz, n_bands, nfft, fs, f_lo, f_hi)
}

pub fn erb_bank(n_bands: usize, nfft: usize, fs: f64, f_lo: f64, f_hi: f64) -> (Vec<f64>, Vec<Vec<f64>>) {
    triangular_bank(hz_to_erb, &erb_to_hz, n_bands, nfft, fs, f_lo, f_hi)
}

/// Gammatone cepstral coefficients (`gtcc`): log band energies of the gammatone bank per frame,
/// decorrelated by a DCT-II. Returns (frame times, coefficient rows).
pub fn gtcc(x: &[f64], fs: f64, frame_len: usize, hop: usize, n_bands: usize, n_coeffs: usize) -> DspResult<(Vec<f64>, Vec<Vec<f64>>)> {
    if x.len() < frame_len || frame_len == 0 {
        return Err(DspError::TooShort { needed: frame_len, got: x.len() });
    }
    let (_, bands) = gammatone_bank(x, fs, n_bands, 50.0, fs / 2.0 * 0.9);
    let times = crate::features::frame_times(x.len(), frame_len, hop, fs);
    let n_frames = times.len();
    let mut out = Vec::with_capacity(n_frames);
    for f in 0..n_frames {
        let start = f * hop;
        let energies: Vec<f64> =
            bands.iter().map(|b| (b[start..start + frame_len].iter().map(|v| v * v).sum::<f64>() / frame_len as f64).max(1e-20).ln()).collect();
        let dct = crate::transforms::dct2(&energies);
        out.push(dct.into_iter().take(n_coeffs).collect());
    }
    Ok((times, out))
}

/// Delta features by the regression formula over ±`width` frames (`audioDelta`).
pub fn deltas(features: &[Vec<f64>], width: usize) -> Vec<Vec<f64>> {
    let n = features.len();
    if n == 0 {
        return Vec::new();
    }
    let d = features[0].len();
    let width = width.max(1);
    let denom: f64 = 2.0 * (1..=width).map(|k| (k * k) as f64).sum::<f64>();
    (0..n)
        .map(|t| {
            (0..d)
                .map(|j| {
                    (1..=width)
                        .map(|k| {
                            let plus = features[(t + k).min(n - 1)][j];
                            let minus = features[t.saturating_sub(k)][j];
                            k as f64 * (plus - minus)
                        })
                        .sum::<f64>()
                        / denom
                })
                .collect()
        })
        .collect()
}

// ---------------------------------------------------------------------------------------------
// Spectral descriptors

/// Spectral descriptors of one magnitude spectrum (`spectralSkewness`, `spectralKurtosis`,
/// `spectralEntropy`, `spectralCrest`, `spectralSlope`, `spectralDecrease`, `spectralFlatness`,
/// `spectralRolloff`, `spectralSpread`, `spectralCentroid`).
#[derive(Debug, Clone, Copy, PartialEq, Default)]
pub struct SpectralDescriptors {
    pub centroid_hz: f64,
    pub spread_hz: f64,
    pub skewness: f64,
    pub kurtosis: f64,
    pub entropy: f64,
    pub crest: f64,
    pub slope: f64,
    pub decrease: f64,
    pub flatness: f64,
    pub rolloff_hz: f64,
}

pub fn spectral_descriptors(freqs: &[f64], magnitude: &[f64], rolloff_fraction: f64) -> SpectralDescriptors {
    let n = freqs.len().min(magnitude.len());
    if n < 2 {
        return SpectralDescriptors::default();
    }
    let s: Vec<f64> = magnitude[..n].iter().map(|v| v.max(0.0)).collect();
    let total: f64 = s.iter().sum::<f64>().max(1e-300);
    let centroid: f64 = freqs.iter().zip(&s).map(|(f, m)| f * m).sum::<f64>() / total;
    let spread = (freqs.iter().zip(&s).map(|(f, m)| (f - centroid).powi(2) * m).sum::<f64>() / total).sqrt();
    let skewness = freqs.iter().zip(&s).map(|(f, m)| (f - centroid).powi(3) * m).sum::<f64>() / (total * spread.powi(3).max(1e-300));
    let kurtosis = freqs.iter().zip(&s).map(|(f, m)| (f - centroid).powi(4) * m).sum::<f64>() / (total * spread.powi(4).max(1e-300));
    let p: Vec<f64> = s.iter().map(|m| m / total).collect();
    let entropy = -p.iter().filter(|v| **v > 0.0).map(|v| v * v.ln()).sum::<f64>() / (n as f64).ln();
    let peak = s.iter().copied().fold(0.0, f64::max);
    let crest = peak / (total / n as f64);
    let fmean = freqs.iter().sum::<f64>() / n as f64;
    let mmean = total / n as f64;
    let slope = freqs.iter().zip(&s).map(|(f, m)| (f - fmean) * (m - mmean)).sum::<f64>()
        / freqs.iter().map(|f| (f - fmean).powi(2)).sum::<f64>().max(1e-300);
    let decrease = (1..n).map(|k| (s[k] - s[0]) / k as f64).sum::<f64>() / s[1..].iter().sum::<f64>().max(1e-300);
    let geo = (s.iter().map(|m| m.max(1e-20).ln()).sum::<f64>() / n as f64).exp();
    let flatness = geo / (total / n as f64);
    let target = rolloff_fraction.clamp(0.0, 1.0) * total;
    let mut acc = 0.0;
    let mut rolloff = freqs[n - 1];
    for k in 0..n {
        acc += s[k];
        if acc >= target {
            rolloff = freqs[k];
            break;
        }
    }
    SpectralDescriptors {
        centroid_hz: centroid,
        spread_hz: spread,
        skewness,
        kurtosis,
        entropy,
        crest,
        slope,
        decrease,
        flatness,
        rolloff_hz: rolloff,
    }
}

/// Frame-wise descriptors: (frame times, one descriptor set per frame).
pub fn spectral_descriptor_track(x: &[f64], fs: f64, frame_len: usize, hop: usize) -> DspResult<(Vec<f64>, Vec<SpectralDescriptors>)> {
    if x.len() < frame_len || frame_len == 0 {
        return Err(DspError::TooShort { needed: frame_len, got: x.len() });
    }
    let window = crate::fir::window_periodic(crate::fir::Window::Hann, frame_len);
    let freqs = rfftfreq(frame_len, fs);
    let times = crate::features::frame_times(x.len(), frame_len, hop, fs);
    let descriptors = frames(x, frame_len, hop)
        .iter()
        .map(|fr| {
            let w: Vec<f64> = fr.iter().zip(&window).map(|(a, b)| a * b).collect();
            let mag: Vec<f64> = rfft(&w).iter().map(|c| c.norm()).collect();
            spectral_descriptors(&freqs, &mag, 0.85)
        })
        .collect();
    Ok((times, descriptors))
}

// ---------------------------------------------------------------------------------------------
// Pitch and harmonicity

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum PitchEstimator {
    /// Pitch estimation filter (Gonzalez & Brookes, harmonic comb on the log-spectrum).
    Pef,
    /// Cepstral peak.
    Cep,
    /// Log-harmonic summation.
    Lhs,
    /// Summation of residual harmonics (LPC residual).
    Srh,
}

impl PitchEstimator {
    pub fn parse(s: &str) -> Option<PitchEstimator> {
        match s.trim().to_ascii_lowercase().as_str() {
            "pef" => Some(PitchEstimator::Pef),
            "cep" | "cepstrum" => Some(PitchEstimator::Cep),
            "lhs" => Some(PitchEstimator::Lhs),
            "srh" => Some(PitchEstimator::Srh),
            _ => None,
        }
    }
}

fn frame_spectrum(frame: &[f64], nfft: usize) -> Vec<f64> {
    let window = crate::fir::window_periodic(crate::fir::Window::Hann, frame.len());
    let mut w: Vec<f64> = frame.iter().zip(&window).map(|(a, b)| a * b).collect();
    w.resize(nfft, 0.0);
    rfft(&w).iter().map(|c| c.norm()).collect()
}

/// Pitch of one frame by the chosen estimator (Hz, 0 when nothing is found).
pub fn pitch_frame(frame: &[f64], fs: f64, fmin: f64, fmax: f64, method: PitchEstimator) -> f64 {
    let n = frame.len();
    if n < 16 {
        return 0.0;
    }
    let nfft = (n * 4).next_power_of_two();
    let df = fs / nfft as f64;
    match method {
        PitchEstimator::Cep => {
            let mag = frame_spectrum(frame, nfft);
            let log_mag: Vec<f64> = mag.iter().map(|m| m.max(1e-12).ln()).collect();
            let full: Vec<Complex64> = log_mag.iter().map(|v| Complex64::new(*v, 0.0)).collect();
            let cep = irfft(&full, nfft);
            let (lo, hi) = ((fs / fmax) as usize, ((fs / fmin) as usize).min(nfft / 2));
            if lo >= hi {
                return 0.0;
            }
            let best = (lo..hi).max_by(|a, b| cep[*a].total_cmp(&cep[*b])).unwrap();
            fs / best as f64
        }
        PitchEstimator::Lhs | PitchEstimator::Pef => {
            let mag = frame_spectrum(frame, nfft);
            // floor at −40 dB below the peak so that missing harmonics do not dominate the sum
            let floor = mag.iter().copied().fold(0.0, f64::max).max(1e-12) * 1e-2;
            let log_mag: Vec<f64> = mag.iter().map(|m| m.max(floor).ln()).collect();
            let harmonics = 5;
            let mut best = (0.0, f64::NEG_INFINITY);
            let mut f = fmin;
            while f <= fmax {
                let mut score = 0.0;
                for h in 1..=harmonics {
                    let bin = (h as f64 * f / df).round() as usize;
                    if bin < log_mag.len() {
                        score += if method == PitchEstimator::Pef { log_mag[bin] / h as f64 } else { log_mag[bin] };
                    }
                }
                if score > best.1 {
                    best = (f, score);
                }
                f *= 1.005;
            }
            best.0
        }
        PitchEstimator::Srh => {
            let order = (2.0 + fs / 1000.0).round() as usize;
            let a = match crate::features::lpc(frame, order) {
                Ok(a) => a,
                Err(_) => return 0.0,
            };
            let residual = lfilter_ba(&a, &[1.0], frame);
            let mag = frame_spectrum(&residual, nfft);
            let harmonics = 5;
            let mut best = (0.0, f64::NEG_INFINITY);
            let mut f = fmin;
            while f <= fmax {
                let mut score = 0.0;
                for h in 1..=harmonics {
                    let bin = (h as f64 * f / df).round() as usize;
                    if bin < mag.len() {
                        score += mag[bin];
                    }
                    if h > 1 {
                        let between = ((h as f64 - 0.5) * f / df).round() as usize;
                        if between < mag.len() {
                            score -= mag[between];
                        }
                    }
                }
                if score > best.1 {
                    best = (f, score);
                }
                f *= 1.005;
            }
            best.0
        }
    }
}

/// Pitch track with the chosen estimator (`pitch(..., 'Method', ...)`): (times, f0 Hz).
pub fn pitch_track(x: &[f64], fs: f64, frame_len: usize, hop: usize, fmin: f64, fmax: f64, method: PitchEstimator) -> (Vec<f64>, Vec<f64>) {
    let times = crate::features::frame_times(x.len(), frame_len, hop, fs);
    let f0 = frames(x, frame_len, hop).iter().map(|fr| pitch_frame(fr, fs, fmin, fmax, method)).collect();
    (times, f0)
}

/// Harmonic ratio of each frame (`harmonicRatio`): the maximum normalised autocorrelation
/// within the pitch lag range.
pub fn harmonic_ratio(x: &[f64], fs: f64, frame_len: usize, hop: usize) -> (Vec<f64>, Vec<f64>) {
    let times = crate::features::frame_times(x.len(), frame_len, hop, fs);
    let lag_min = (fs / 1000.0).max(1.0) as usize;
    let lag_max = ((fs / 40.0) as usize).min(frame_len / 2);
    let values = frames(x, frame_len, hop)
        .iter()
        .map(|fr| {
            let energy: f64 = fr.iter().map(|v| v * v).sum::<f64>().max(1e-300);
            (lag_min..lag_max.max(lag_min + 1))
                .map(|lag| {
                    let num: f64 = (0..fr.len() - lag).map(|i| fr[i] * fr[i + lag]).sum();
                    let den = (energy * fr[lag..].iter().map(|v| v * v).sum::<f64>()).sqrt().max(1e-300);
                    num / den
                })
                .fold(0.0, f64::max)
                .clamp(0.0, 1.0)
        })
        .collect();
    (times, values)
}

// ---------------------------------------------------------------------------------------------
// Loudness and weighting

/// Bilinear-transformed analog prototype into digital (b, a) for the weighting filters.
fn bilinear(b_s: &[f64], a_s: &[f64], fs: f64) -> (Vec<f64>, Vec<f64>) {
    // substitute s = 2 fs (1 − z⁻¹)/(1 + z⁻¹) using polynomial arithmetic
    let n = b_s.len().max(a_s.len());
    let k = 2.0 * fs;
    let pad = |p: &[f64]| -> Vec<f64> {
        let mut v = vec![0.0; n - p.len()];
        v.extend_from_slice(p);
        v
    };
    let (b_s, a_s) = (pad(b_s), pad(a_s));
    let poly_pow = |coeffs: &[f64]| -> Vec<f64> {
        // Σ c_i s^(n−1−i) with s = k (1 − z⁻¹)/(1 + z⁻¹): multiply by (1 + z⁻¹)^(n−1)
        let mut out = vec![0.0; n];
        for (i, &c) in coeffs.iter().enumerate() {
            let power = n - 1 - i;
            let mut term = vec![c * k.powi(power as i32)];
            for _ in 0..power {
                term = crate::transforms::convolve(&term, &[1.0, -1.0]);
            }
            for _ in 0..(n - 1 - power) {
                term = crate::transforms::convolve(&term, &[1.0, 1.0]);
            }
            for (j, v) in term.iter().enumerate() {
                out[j] += v;
            }
        }
        out
    };
    let b = poly_pow(&b_s);
    let a = poly_pow(&a_s);
    let a0 = a[0];
    (b.iter().map(|v| v / a0).collect(), a.iter().map(|v| v / a0).collect())
}

/// A-weighting filter coefficients (IEC 61672) for the sampling rate.
pub fn a_weighting(fs: f64) -> (Vec<f64>, Vec<f64>) {
    let f1 = 20.598997;
    let f2 = 107.65265;
    let f3 = 737.86223;
    let f4 = 12194.217;
    let a1000 = 1.9997;
    let w1 = 2.0 * PI * f1;
    let w2 = 2.0 * PI * f2;
    let w3 = 2.0 * PI * f3;
    let w4 = 2.0 * PI * f4;
    let num = vec![(w4 * w4) * 10f64.powf(a1000 / 20.0), 0.0, 0.0, 0.0, 0.0];
    let mut den = crate::transforms::convolve(&[1.0, 4.0 * PI * f4, w4 * w4], &[1.0, 4.0 * PI * f1, w1 * w1]);
    den = crate::transforms::convolve(&den, &[1.0, w3]);
    den = crate::transforms::convolve(&den, &[1.0, w2]);
    bilinear(&num, &den, fs)
}

/// C-weighting filter coefficients (IEC 61672).
pub fn c_weighting(fs: f64) -> (Vec<f64>, Vec<f64>) {
    let f1 = 20.598997;
    let f4 = 12194.217;
    let c1000 = 0.0619;
    let w1 = 2.0 * PI * f1;
    let w4 = 2.0 * PI * f4;
    let num = vec![(w4 * w4) * 10f64.powf(c1000 / 20.0), 0.0, 0.0];
    let den = crate::transforms::convolve(&[1.0, 4.0 * PI * f4, w4 * w4], &[1.0, 4.0 * PI * f1, w1 * w1]);
    bilinear(&num, &den, fs)
}

/// Analog magnitude response of the A or C weighting at `f` Hz (IEC 61672), exact.
pub fn weighting_response_db(kind: &str, f: f64) -> f64 {
    let f2 = f * f;
    let (f1, f2c, f3, f4) = (20.598997f64, 107.65265f64, 737.86223f64, 12194.217f64);
    match kind.trim().to_ascii_uppercase().as_str() {
        "C" => {
            let r = (f4 * f4 * f2) / ((f2 + f1 * f1) * (f2 + f4 * f4));
            20.0 * r.max(1e-30).log10() + 0.0619
        }
        _ => {
            let r = (f4 * f4 * f2 * f2) / ((f2 + f1 * f1) * ((f2 + f2c * f2c) * (f2 + f3 * f3)).sqrt() * (f2 + f4 * f4));
            20.0 * r.max(1e-30).log10() + 2.0
        }
    }
}

/// Apply the exact A or C weighting magnitude in the frequency domain (zero phase), which
/// avoids the bilinear warping of the IIR version near the Nyquist frequency.
pub fn apply_weighting_fft(x: &[f64], fs: f64, kind: &str) -> Vec<f64> {
    let n = x.len();
    if n < 2 {
        return x.to_vec();
    }
    let mut spec = rfft(x);
    let freqs = rfftfreq(n, fs);
    for (c, f) in spec.iter_mut().zip(&freqs) {
        let gain = if *f > 0.0 { 10f64.powf(weighting_response_db(kind, *f) / 20.0) } else { 0.0 };
        *c *= gain;
    }
    irfft(&spec, n)
}

/// K-weighting (ITU-R BS.1770): shelving stage followed by the RLB high-pass, designed for `fs`.
pub fn k_weighting(fs: f64) -> (Vec<f64>, Vec<f64>) {
    // stage 1: high shelf, f0 = 1681.97 Hz, Q = 0.7072, gain +3.9998 dB
    let f0 = 1681.974450955533;
    let g = 3.999843853973347;
    let q = 0.7071752369554196;
    let k = (PI * f0 / fs).tan();
    let vh = 10f64.powf(g / 20.0);
    let vb = vh.powf(0.4996667741545416);
    let a0 = 1.0 + k / q + k * k;
    let b_shelf = [(vh + vb * k / q + k * k) / a0, 2.0 * (k * k - vh) / a0, (vh - vb * k / q + k * k) / a0];
    let a_shelf = [1.0, 2.0 * (k * k - 1.0) / a0, (1.0 - k / q + k * k) / a0];
    // stage 2: high-pass, f0 = 38.135 Hz, Q = 0.5003
    let f0 = 38.13547087602444;
    let q = 0.5003270373238773;
    let k = (PI * f0 / fs).tan();
    let a0 = 1.0 + k / q + k * k;
    let b_hp = [1.0 / a0, -2.0 / a0, 1.0 / a0];
    let a_hp = [1.0, 2.0 * (k * k - 1.0) / a0, (1.0 - k / q + k * k) / a0];
    (crate::transforms::convolve(&b_shelf, &b_hp), crate::transforms::convolve(&a_shelf, &a_hp))
}

/// Integrated loudness in LUFS (ITU-R BS.1770-4) with the absolute (−70 LUFS) and relative
/// (−10 LU) gates, plus the short-term loudness track (3 s) and loudness range (EBU R128).
#[derive(Debug, Clone, PartialEq, Default)]
pub struct Loudness {
    pub integrated_lufs: f64,
    pub loudness_range_lu: f64,
    pub momentary_times_s: Vec<f64>,
    pub momentary_lufs: Vec<f64>,
    pub short_term_lufs: Vec<f64>,
    pub true_peak_dbtp: f64,
}

pub fn integrated_loudness(channels: &[Vec<f64>], fs: f64) -> DspResult<Loudness> {
    let n = channels.iter().map(|c| c.len()).min().unwrap_or(0);
    let block = (0.4 * fs) as usize;
    if channels.is_empty() || n < block {
        return Err(DspError::TooShort { needed: block, got: n });
    }
    let (b, a) = k_weighting(fs);
    let weights = [1.0, 1.0, 1.0, 1.41, 1.41];
    let filtered: Vec<Vec<f64>> = channels.iter().map(|c| lfilter_ba(&b, &a, &c[..n])).collect();
    let hop = block / 4;
    let n_blocks = (n - block) / hop + 1;
    let mut momentary = Vec::with_capacity(n_blocks);
    let mut times = Vec::with_capacity(n_blocks);
    let mut powers = Vec::with_capacity(n_blocks);
    for i in 0..n_blocks {
        let start = i * hop;
        let power: f64 = filtered
            .iter()
            .enumerate()
            .map(|(ch, f)| weights[ch.min(4)] * f[start..start + block].iter().map(|v| v * v).sum::<f64>() / block as f64)
            .sum();
        powers.push(power);
        momentary.push(-0.691 + 10.0 * power.max(1e-20).log10());
        times.push((start + block / 2) as f64 / fs);
    }
    let gated_abs: Vec<f64> = powers.iter().zip(&momentary).filter(|(_, l)| **l > -70.0).map(|(p, _)| *p).collect();
    if gated_abs.is_empty() {
        return Ok(Loudness { integrated_lufs: f64::NEG_INFINITY, ..Default::default() });
    }
    let mean_abs = gated_abs.iter().sum::<f64>() / gated_abs.len() as f64;
    let relative_gate = -0.691 + 10.0 * mean_abs.log10() - 10.0;
    let gated: Vec<f64> = powers.iter().zip(&momentary).filter(|(_, l)| **l > relative_gate.max(-70.0)).map(|(p, _)| *p).collect();
    let integrated = if gated.is_empty() { f64::NEG_INFINITY } else { -0.691 + 10.0 * (gated.iter().sum::<f64>() / gated.len() as f64).log10() };
    // short-term (3 s window, 1 s hop... use the same hop) loudness
    let st_block = (3.0 * fs) as usize;
    let mut short_term = Vec::new();
    if n >= st_block {
        let st_hop = hop;
        let n_st = (n - st_block) / st_hop + 1;
        for i in 0..n_st {
            let start = i * st_hop;
            let power: f64 = filtered
                .iter()
                .enumerate()
                .map(|(ch, f)| weights[ch.min(4)] * f[start..start + st_block].iter().map(|v| v * v).sum::<f64>() / st_block as f64)
                .sum();
            short_term.push(-0.691 + 10.0 * power.max(1e-20).log10());
        }
    }
    // loudness range: 10th to 95th percentile of short-term values above the relative gate (−20 LU)
    let lra = {
        let abs_gated: Vec<f64> = short_term.iter().copied().filter(|l| *l > -70.0).collect();
        if abs_gated.len() < 2 {
            0.0
        } else {
            let mean_p = abs_gated.iter().map(|l| 10f64.powf((l + 0.691) / 10.0)).sum::<f64>() / abs_gated.len() as f64;
            let gate = -0.691 + 10.0 * mean_p.log10() - 20.0;
            let kept: Vec<f64> = abs_gated.into_iter().filter(|l| *l > gate).collect();
            if kept.len() < 2 { 0.0 } else { crate::stats::percentile(&kept, 95.0) - crate::stats::percentile(&kept, 10.0) }
        }
    };
    // true peak: 4× oversampled peak
    let mut true_peak: f64 = 0.0;
    for c in channels {
        let up = crate::resample::resample_poly(&c[..n], 4, 1).unwrap_or_else(|_| c[..n].to_vec());
        true_peak = true_peak.max(up.iter().map(|v| v.abs()).fold(0.0, f64::max));
    }
    Ok(Loudness {
        integrated_lufs: integrated,
        loudness_range_lu: lra,
        momentary_times_s: times,
        momentary_lufs: momentary,
        short_term_lufs: short_term,
        true_peak_dbtp: 20.0 * true_peak.max(1e-12).log10(),
    })
}

/// Band levels (dB) in octave (`fraction` = 1) or third-octave (`fraction` = 3) bands with
/// IEC 61260 nominal centre frequencies, from the power spectrum of the whole signal.
pub fn octave_band_levels(x: &[f64], fs: f64, fraction: usize) -> (Vec<f64>, Vec<f64>) {
    let fraction = if fraction == 3 { 3.0 } else { 1.0 };
    let spec = rfft(x);
    let n = x.len();
    let freqs = rfftfreq(n, fs);
    let power: Vec<f64> = spec.iter().map(|c| c.norm_sqr() / (n as f64 * n as f64)).collect();
    let mut centres = Vec::new();
    let mut levels = Vec::new();
    let ratio = 2f64.powf(1.0 / fraction);
    let mut k = -20.0;
    while k <= 20.0 {
        let fc = 1000.0 * 2f64.powf(k / fraction);
        if fc > fs / 2.0 {
            break;
        }
        if fc >= 20.0 {
            let lo = fc / ratio.sqrt();
            let hi = fc * ratio.sqrt();
            let band_power: f64 = freqs.iter().zip(&power).filter(|(f, _)| **f >= lo && **f < hi).map(|(_, p)| 2.0 * p).sum();
            centres.push(fc);
            levels.push(10.0 * band_power.max(1e-20).log10());
        }
        k += 1.0;
    }
    (centres, levels)
}

// ---------------------------------------------------------------------------------------------
// Phase vocoder

/// Time-stretch by `factor` (> 1 slows down) with a phase vocoder (`stretchAudio`).
pub fn stretch_audio(x: &[f64], factor: f64, frame_len: usize) -> DspResult<Vec<f64>> {
    let frame_len = frame_len.max(64).next_power_of_two();
    if x.len() < frame_len * 2 {
        return Err(DspError::TooShort { needed: frame_len * 2, got: x.len() });
    }
    let hop_syn = frame_len / 4;
    let hop_ana = (hop_syn as f64 / factor).max(1.0);
    let window = crate::fir::window_periodic(crate::fir::Window::Hann, frame_len);
    let bins = frame_len / 2 + 1;
    let expected: Vec<f64> = (0..bins).map(|k| 2.0 * PI * k as f64 * hop_ana / frame_len as f64).collect();
    let n_frames = ((x.len() - frame_len) as f64 / hop_ana).floor() as usize + 1;
    let out_len = (n_frames - 1) * hop_syn + frame_len;
    let mut out = vec![0.0; out_len];
    let mut norm = vec![0.0; out_len];
    let mut last_phase = vec![0.0; bins];
    let mut acc_phase = vec![0.0; bins];
    for f in 0..n_frames {
        let start = (f as f64 * hop_ana).round() as usize;
        let start = start.min(x.len() - frame_len);
        let seg: Vec<f64> = x[start..start + frame_len].iter().zip(&window).map(|(a, b)| a * b).collect();
        let spec = rfft(&seg);
        let mut syn = vec![Complex64::new(0.0, 0.0); bins];
        for k in 0..bins {
            let phase = spec[k].arg();
            let mut delta = phase - last_phase[k] - expected[k];
            delta -= 2.0 * PI * (delta / (2.0 * PI)).round();
            let true_freq = expected[k] + delta;
            acc_phase[k] += true_freq * hop_syn as f64 / hop_ana;
            last_phase[k] = phase;
            syn[k] = Complex64::from_polar(spec[k].norm(), acc_phase[k]);
        }
        let frame = irfft(&syn, frame_len);
        let pos = f * hop_syn;
        for i in 0..frame_len {
            out[pos + i] += frame[i] * window[i];
            norm[pos + i] += window[i] * window[i];
        }
    }
    Ok(out.iter().zip(&norm).map(|(v, n)| if *n > 1e-6 { v / n } else { *v }).collect())
}

/// Pitch shift by `semitones` (`shiftPitch`): time-stretch then resample back to the original length.
pub fn shift_pitch(x: &[f64], semitones: f64, frame_len: usize) -> DspResult<Vec<f64>> {
    let ratio = 2f64.powf(semitones / 12.0);
    let stretched = stretch_audio(x, ratio, frame_len)?;
    let xq: Vec<f64> = (0..x.len()).map(|i| i as f64 * ratio).collect();
    let xs: Vec<f64> = (0..stretched.len()).map(|i| i as f64).collect();
    let mut out = crate::interp::linear(&xs, &stretched, &xq.iter().map(|v| v.min(xs[xs.len() - 1])).collect::<Vec<_>>())?;
    out.truncate(x.len());
    Ok(out)
}

#[cfg(test)]
mod tests {
    use super::*;

    fn tone(fs: f64, f: f64, n: usize) -> Vec<f64> {
        (0..n).map(|i| (2.0 * PI * f * i as f64 / fs).sin()).collect()
    }

    #[test]
    fn gammatone_bank_selects_its_band() {
        let fs = 8000.0;
        let x = tone(fs, 1000.0, 4000);
        let (centres, rows) = gammatone_bank(&x, fs, 16, 100.0, 3500.0);
        let energies: Vec<f64> = rows.iter().map(|r| r[1000..].iter().map(|v| v * v).sum::<f64>()).collect();
        let best = (0..centres.len()).max_by(|a, b| energies[*a].total_cmp(&energies[*b])).unwrap();
        assert!((centres[best] - 1000.0).abs() < 250.0, "best centre {}", centres[best]);
        let (t, c) = gtcc(&x, fs, 512, 256, 20, 13).unwrap();
        assert_eq!(t.len(), c.len());
        assert_eq!(c[0].len(), 13);
        let d = deltas(&c, 2);
        assert_eq!(d.len(), c.len());
        let (bark_centres, bark) = bark_bank(12, 512, fs, 50.0, 3800.0);
        assert_eq!(bark_centres.len(), 12);
        assert!(bark.iter().all(|row| row.iter().cloned().fold(0.0, f64::max) > 0.0));
    }

    #[test]
    fn descriptors_and_pitch() {
        let fs = 8000.0;
        let freqs = rfftfreq(512, fs);
        let flat = vec![1.0; freqs.len()];
        let d = spectral_descriptors(&freqs, &flat, 0.85);
        assert!((d.flatness - 1.0).abs() < 1e-9 && (d.entropy - 1.0).abs() < 1e-9 && (d.crest - 1.0).abs() < 1e-9);
        let x: Vec<f64> = (0..8000)
            .map(|i| {
                let t = i as f64 / fs;
                (2.0 * PI * 150.0 * t).sin() + 0.5 * (2.0 * PI * 300.0 * t).sin() + 0.3 * (2.0 * PI * 450.0 * t).sin()
            })
            .collect();
        for m in [PitchEstimator::Pef, PitchEstimator::Cep, PitchEstimator::Lhs, PitchEstimator::Srh] {
            let f0 = pitch_frame(&x[..1024], fs, 60.0, 400.0, m);
            assert!((f0 - 150.0).abs() < 8.0, "{m:?} f0 {f0}");
        }
        let (_, hr) = harmonic_ratio(&x, fs, 1024, 512);
        assert!(hr.iter().all(|v| *v > 0.9), "{hr:?}");
        let (times, track) = spectral_descriptor_track(&x, fs, 512, 256).unwrap();
        assert_eq!(times.len(), track.len());
        assert!(track[3].centroid_hz > 100.0 && track[3].centroid_hz < 600.0);
    }

    #[test]
    fn weighting_filters_and_loudness() {
        let fs = 48000.0;
        let (b, a) = a_weighting(fs);
        let resp = crate::transforms::freqz_ba(&b, &a, &[1000.0, 100.0, 10000.0], fs);
        let db: Vec<f64> = resp.iter().map(|c| 20.0 * c.norm().log10()).collect();
        assert!(db[0].abs() < 0.3, "A at 1 kHz {}", db[0]);
        assert!((db[1] + 19.1).abs() < 1.0, "A at 100 Hz {}", db[1]);
        assert!((db[2] + 2.5).abs() < 2.0, "A at 10 kHz {} (bilinear warping)", db[2]);
        assert!((weighting_response_db("A", 10000.0) + 2.5).abs() < 0.1 && (weighting_response_db("A", 1000.0)).abs() < 0.05);
        assert!((weighting_response_db("C", 31.5) + 3.0).abs() < 0.1);
        let weighted = apply_weighting_fft(&tone(fs, 100.0, 48000), fs, "A");
        let gain = (weighted[10000..40000].iter().map(|v| v * v).sum::<f64>() / 30000.0).sqrt() * 2f64.sqrt();
        assert!((20.0 * gain.log10() + 19.1).abs() < 0.3, "FFT A-weighting at 100 Hz {}", 20.0 * gain.log10());
        let (b, a) = c_weighting(fs);
        let resp = crate::transforms::freqz_ba(&b, &a, &[1000.0, 31.5], fs);
        assert!((20.0 * resp[0].norm().log10()).abs() < 0.3);
        assert!((20.0 * resp[1].norm().log10() + 3.0).abs() < 1.0);
        let (b, a) = k_weighting(fs);
        let resp = crate::transforms::freqz_ba(&b, &a, &[1000.0, 100.0], fs);
        let k_1k = 20.0 * resp[0].norm().log10();
        assert!((k_1k - 0.691).abs() < 0.15, "K at 1 kHz {k_1k}");
        // −20 dBFS 1 kHz sine must read about −23 LUFS (BS.1770 reference: 0 dBFS → −3.01 LUFS)
        let amp = 10f64.powf(-20.0 / 20.0);
        let x: Vec<f64> = (0..(5.0 * fs) as usize).map(|i| amp * (2.0 * PI * 1000.0 * i as f64 / fs).sin()).collect();
        let l = integrated_loudness(&[x], fs).unwrap();
        assert!((l.integrated_lufs + 23.0).abs() < 0.3, "integrated {}", l.integrated_lufs);
        assert!((l.true_peak_dbtp + 20.0).abs() < 0.3, "true peak {}", l.true_peak_dbtp);
        let (centres, levels) = octave_band_levels(&tone(8000.0, 1000.0, 8000), 8000.0, 1);
        let best = (0..centres.len()).max_by(|a, b| levels[*a].total_cmp(&levels[*b])).unwrap();
        assert!((centres[best] - 1000.0).abs() < 1.0);
    }

    #[test]
    fn phase_vocoder_keeps_pitch_and_changes_length() {
        let fs = 8000.0;
        let x = tone(fs, 440.0, 8000);
        let y = stretch_audio(&x, 1.5, 1024).unwrap();
        assert!((y.len() as f64 / x.len() as f64 - 1.5).abs() < 0.1, "{}", y.len());
        let spec = crate::transforms::fft_spectrum(&y[2000..6096], fs, None, None).unwrap();
        let best = (1..spec.magnitude.len()).max_by(|a, b| spec.magnitude[*a].total_cmp(&spec.magnitude[*b])).unwrap();
        assert!((spec.freqs_hz[best] - 440.0).abs() < 5.0, "stretched pitch {}", spec.freqs_hz[best]);
        let z = shift_pitch(&x, 12.0, 1024).unwrap();
        assert_eq!(z.len(), x.len());
        let spec = crate::transforms::fft_spectrum(&z[1000..5096], fs, None, None).unwrap();
        let best = (1..spec.magnitude.len()).max_by(|a, b| spec.magnitude[*a].total_cmp(&spec.magnitude[*b])).unwrap();
        assert!((spec.freqs_hz[best] - 880.0).abs() < 10.0, "shifted pitch {}", spec.freqs_hz[best]);
    }
}
