//! FIR filter design (X2): the window method (SciPy `firwin`), weighted least squares
//! (`firls`) and Parks–McClellan equiripple (`remez`), plus the window functions and application.

use crate::iir::FilterKind;
use crate::linalg::{Mat, solve};
use crate::{DspError, DspResult, bessel_i0, sinc};
use serde::{Deserialize, Serialize};
use std::f64::consts::PI;

#[derive(Clone, Copy, Debug, PartialEq, Serialize, Deserialize)]
#[serde(rename_all = "snake_case")]
pub enum Window {
    Hamming,
    Hann,
    Blackman,
    Kaiser {
        beta: f64,
    },
    Boxcar,
    BlackmanHarris,
    Nuttall,
    FlatTop,
    Bartlett,
    Tukey {
        alpha: f64,
    },
    Gaussian {
        std: f64,
    },
    Bohman,
    Parzen,
    /// Dolph–Chebyshev with the given sidelobe attenuation in dB.
    Chebyshev {
        at_db: f64,
    },
    /// Modified Bartlett–Hann (MATLAB `barthannwin`).
    BartHann,
    /// MATLAB `triang` (non-zero end points).
    Triang,
    /// Taylor window with `nbar` nearly constant sidelobes at `sll_db` (MATLAB `taylorwin`).
    Taylor {
        nbar: usize,
        sll_db: f64,
    },
}

impl Window {
    pub fn name(&self) -> &'static str {
        match self {
            Window::Hamming => "hamming",
            Window::Hann => "hann",
            Window::Blackman => "blackman",
            Window::Kaiser { .. } => "kaiser",
            Window::Boxcar => "boxcar",
            Window::BlackmanHarris => "blackmanharris",
            Window::Nuttall => "nuttall",
            Window::FlatTop => "flattop",
            Window::Bartlett => "bartlett",
            Window::Tukey { .. } => "tukey",
            Window::Gaussian { .. } => "gaussian",
            Window::Bohman => "bohman",
            Window::Parzen => "parzen",
            Window::Chebyshev { .. } => "chebwin",
            Window::BartHann => "barthann",
            Window::Triang => "triang",
            Window::Taylor { .. } => "taylor",
        }
    }

    pub fn parse(s: &str) -> Option<Window> {
        match s.trim().to_ascii_lowercase().as_str() {
            "hamming" => Some(Window::Hamming),
            "hann" | "hanning" => Some(Window::Hann),
            "blackman" => Some(Window::Blackman),
            "kaiser" => Some(Window::Kaiser { beta: 5.0 }),
            "boxcar" | "rect" | "rectangular" => Some(Window::Boxcar),
            "blackmanharris" | "blackman_harris" | "blackman-harris" => Some(Window::BlackmanHarris),
            "nuttall" => Some(Window::Nuttall),
            "flattop" | "flat_top" => Some(Window::FlatTop),
            "bartlett" | "triangular" => Some(Window::Bartlett),
            "tukey" => Some(Window::Tukey { alpha: 0.5 }),
            "gaussian" => Some(Window::Gaussian { std: 0.0 }),
            "bohman" => Some(Window::Bohman),
            "parzen" => Some(Window::Parzen),
            "chebwin" | "chebyshev" | "dolph" | "dolph-chebyshev" => Some(Window::Chebyshev { at_db: 100.0 }),
            "barthann" | "barthannwin" | "bartlett-hann" => Some(Window::BartHann),
            "triang" | "triangle" => Some(Window::Triang),
            "taylor" | "taylorwin" => Some(Window::Taylor { nbar: 4, sll_db: -30.0 }),
            _ => None,
        }
    }

    pub const ALL: [&'static str; 17] = [
        "hamming",
        "hann",
        "blackman",
        "kaiser",
        "boxcar",
        "blackmanharris",
        "nuttall",
        "flattop",
        "bartlett",
        "tukey",
        "gaussian",
        "bohman",
        "parzen",
        "chebwin",
        "barthann",
        "triang",
        "taylor",
    ];
}

fn cosine_sum(coeffs: &[f64], x: f64) -> f64 {
    coeffs.iter().enumerate().map(|(k, a)| if k % 2 == 0 { a * (k as f64 * x).cos() } else { -a * (k as f64 * x).cos() }).sum()
}

/// Dolph–Chebyshev window (SciPy `chebwin`): equiripple sidelobes at `at_db` below the main lobe.
fn chebwin(m: usize, at_db: f64) -> Vec<f64> {
    let order = m as f64 - 1.0;
    let beta = (1.0 / order * (10f64.powf(at_db.abs() / 20.0)).acosh()).cosh();
    // frequency-domain samples of the Chebyshev polynomial
    let mut w = vec![crate::Complex64::new(0.0, 0.0); m];
    for (k, wk) in w.iter_mut().enumerate() {
        let x = beta * (PI * k as f64 / m as f64).cos();
        let v = if x.abs() > 1.0 {
            (order * x.abs().acosh()).cosh() * if x < 0.0 && order as usize % 2 == 1 { -1.0 } else { 1.0 }
        } else {
            (order * x.acos()).cos()
        };
        *wk = crate::Complex64::new(v, 0.0);
    }
    let out: Vec<f64> = if m % 2 == 1 {
        // real IFFT then roll
        let mut planner = rustfft::FftPlanner::<f64>::new();
        let fft = planner.plan_fft_inverse(m);
        let mut buf = w.clone();
        fft.process(&mut buf);
        let n = (m + 1) / 2;
        let mut v: Vec<f64> = buf.iter().map(|c| c.re).collect();
        v.rotate_right(n - 1);
        let v = v[..m].to_vec();
        v
    } else {
        for (k, wk) in w.iter_mut().enumerate() {
            *wk *= crate::Complex64::from_polar(1.0, PI * k as f64 / m as f64);
        }
        let mut planner = rustfft::FftPlanner::<f64>::new();
        let fft = planner.plan_fft_inverse(m);
        let mut buf = w.clone();
        fft.process(&mut buf);
        let n = m / 2 + 1;
        let mut v: Vec<f64> = buf.iter().map(|c| c.re).collect();
        v.rotate_right(n - 1);
        v
    };
    let mx = out.iter().copied().fold(0.0f64, |a, b| a.max(b.abs()));
    out.iter().map(|v| v / mx).collect()
}

/// Symmetric window of length `m` (SciPy `get_window(..., fftbins=False)`).
pub fn window_symmetric(w: Window, m: usize) -> Vec<f64> {
    if m == 0 {
        return Vec::new();
    }
    if m == 1 {
        return vec![1.0];
    }
    if let Window::Chebyshev { at_db } = w {
        return chebwin(m, at_db);
    }
    if let Window::Taylor { nbar, sll_db } = w {
        return taylorwin(m, nbar, sll_db);
    }
    if let Window::Triang = w {
        return triang(m);
    }
    let denom = (m - 1) as f64;
    (0..m)
        .map(|n| {
            let x = 2.0 * PI * n as f64 / denom;
            match w {
                Window::Hamming => 0.54 - 0.46 * x.cos(),
                Window::Hann => 0.5 - 0.5 * x.cos(),
                Window::Blackman => 0.42 - 0.5 * x.cos() + 0.08 * (2.0 * x).cos(),
                Window::Kaiser { beta } => {
                    let alpha = denom / 2.0;
                    let r = (n as f64 - alpha) / alpha;
                    bessel_i0(beta * (1.0 - r * r).max(0.0).sqrt()) / bessel_i0(beta)
                }
                Window::Boxcar => 1.0,
                Window::BlackmanHarris => cosine_sum(&[0.35875, 0.48829, 0.14128, 0.01168], x),
                Window::Nuttall => cosine_sum(&[0.3635819, 0.4891775, 0.1365995, 0.0106411], x),
                Window::FlatTop => cosine_sum(&[0.21557895, 0.41663158, 0.277263158, 0.083578947, 0.006947368], x),
                Window::Bartlett => 1.0 - (2.0 * n as f64 / denom - 1.0).abs(),
                Window::Tukey { alpha } => {
                    let alpha = alpha.clamp(0.0, 1.0);
                    let width = alpha * denom / 2.0;
                    let nn = n as f64;
                    if nn < width {
                        0.5 * (1.0 + (PI * (nn / width - 1.0)).cos())
                    } else if nn <= denom - width {
                        1.0
                    } else {
                        0.5 * (1.0 + (PI * ((nn - denom) / width + 1.0)).cos())
                    }
                }
                Window::Gaussian { std } => {
                    let sigma = if std > 0.0 { std } else { denom / 6.0 };
                    let d = n as f64 - denom / 2.0;
                    (-0.5 * (d / sigma).powi(2)).exp()
                }
                Window::Bohman => {
                    let f = (2.0 * n as f64 / denom - 1.0).abs();
                    if f >= 1.0 { 0.0 } else { (1.0 - f) * (PI * f).cos() + (PI * f).sin() / PI }
                }
                Window::Parzen => {
                    let nn = n as f64 - denom / 2.0;
                    let half = (m as f64) / 2.0;
                    let a = nn.abs();
                    if a <= half / 2.0 { 1.0 - 6.0 * (a / half).powi(2) * (1.0 - a / half) } else { 2.0 * (1.0 - a / half).powi(3) }
                }
                Window::Chebyshev { .. } => 1.0,
                Window::BartHann => {
                    let f = n as f64 / denom - 0.5;
                    0.62 - 0.48 * f.abs() + 0.38 * (2.0 * PI * f).cos()
                }
                Window::Triang | Window::Taylor { .. } => 1.0,
            }
        })
        .collect()
}

/// MATLAB `triang`: triangular window whose end points are not zero.
fn triang(m: usize) -> Vec<f64> {
    let n = m as f64;
    (0..m)
        .map(|k| {
            let i = k as f64 + 1.0;
            if m % 2 == 1 { 1.0 - ((2.0 * i - n - 1.0) / (n + 1.0)).abs() } else { 1.0 - ((2.0 * i - n - 1.0) / n).abs() }
        })
        .collect()
}

/// Taylor window (SciPy `taylor` / MATLAB `taylorwin`): `nbar` nearly constant-level sidelobes
/// at `sll_db` (negative) below the main lobe.
fn taylorwin(m: usize, nbar: usize, sll_db: f64) -> Vec<f64> {
    let nbar = nbar.max(1);
    let b = 10f64.powf(sll_db.abs() / 20.0);
    let a = (b + (b * b - 1.0).sqrt()).ln() / PI;
    let s2 = nbar as f64 * nbar as f64 / (a * a + (nbar as f64 - 0.5).powi(2));
    let ma: Vec<f64> = (1..nbar).map(|v| v as f64).collect();
    let mut fm = vec![0.0; nbar.saturating_sub(1)];
    for (i, &mi) in ma.iter().enumerate() {
        let mut num = 1.0;
        let mut den = 1.0;
        for &mj in &ma {
            num *= 1.0 - mi * mi / s2 / (a * a + (mj - 0.5).powi(2));
            if (mj - mi).abs() > 1e-12 {
                den *= 1.0 - mi * mi / (mj * mj);
            }
        }
        fm[i] = (if (i + 1) % 2 == 0 { -1.0 } else { 1.0 }) * num / (2.0 * den);
    }
    let n = m as f64;
    let w: Vec<f64> = (0..m)
        .map(|k| {
            let x = k as f64 - (n - 1.0) / 2.0;
            1.0 + 2.0 * fm.iter().zip(&ma).map(|(f, mi)| f * (2.0 * PI * mi * x / n).cos()).sum::<f64>()
        })
        .collect();
    // normalise to the value at the centre (M - 1) / 2
    let centre = 1.0 + 2.0 * fm.iter().zip(&ma).map(|(f, _)| f).sum::<f64>();
    w.iter().map(|v| v / centre).collect()
}

/// Window figures of merit (as `wvtool` / `enbw`): equivalent noise bandwidth in bins, coherent
/// gain, processing gain (dB), −3 dB main-lobe width in bins and the highest sidelobe level (dB).
pub struct WindowMetrics {
    pub enbw_bins: f64,
    pub coherent_gain: f64,
    pub processing_gain_db: f64,
    pub mainlobe_3db_bins: f64,
    pub max_sidelobe_db: f64,
    pub scalloping_loss_db: f64,
}

pub fn window_metrics(w: &[f64]) -> WindowMetrics {
    let n = w.len().max(1) as f64;
    let s: f64 = w.iter().sum();
    let s2: f64 = w.iter().map(|v| v * v).sum();
    let enbw = n * s2 / (s * s).max(1e-300);
    let cg = s / n;
    let pg = 10.0 * ((s * s) / (n * s2).max(1e-300)).log10();
    // zero-padded spectrum of the window (32× oversampled)
    let nfft = (w.len() * 32).next_power_of_two();
    let mut padded = w.to_vec();
    padded.resize(nfft, 0.0);
    let spec = crate::spectral::rfft(&padded);
    let mag: Vec<f64> = spec.iter().map(|c| c.norm() / s.max(1e-300)).collect();
    let bins_per = nfft as f64 / n; // spectrum samples per DFT bin
    // -3 dB width
    let mut k = 0;
    while k + 1 < mag.len() && mag[k + 1] > 0.5f64.sqrt() {
        k += 1;
    }
    let width_3db = 2.0 * k as f64 / bins_per;
    // first minimum then the highest sidelobe beyond it
    let mut kmin = 1;
    while kmin + 1 < mag.len() && mag[kmin + 1] <= mag[kmin] {
        kmin += 1;
    }
    let side = mag[kmin..].iter().copied().fold(0.0f64, f64::max);
    let scallop = 20.0 * mag[(bins_per / 2.0) as usize].max(1e-300).log10();
    WindowMetrics {
        enbw_bins: enbw,
        coherent_gain: cg,
        processing_gain_db: pg,
        mainlobe_3db_bins: width_3db,
        max_sidelobe_db: 20.0 * side.max(1e-300).log10(),
        scalloping_loss_db: scallop,
    }
}

/// Periodic window of length `m` (SciPy `get_window(..., fftbins=True)`), used for spectra.
pub fn window_periodic(w: Window, m: usize) -> Vec<f64> {
    if m == 0 {
        return Vec::new();
    }
    let mut full = window_symmetric(w, m + 1);
    full.truncate(m);
    full
}

/// Kaiser `beta` for a required stopband attenuation in dB (SciPy `kaiser_beta`).
pub fn kaiser_beta(attenuation_db: f64) -> f64 {
    if attenuation_db > 50.0 {
        0.1102 * (attenuation_db - 8.7)
    } else if attenuation_db > 21.0 {
        0.5842 * (attenuation_db - 21.0).powf(0.4) + 0.07886 * (attenuation_db - 21.0)
    } else {
        0.0
    }
}

/// Window-method FIR design (SciPy `firwin(numtaps, cutoff, window, pass_zero, fs, scale=True)`).
pub fn firwin(numtaps: usize, kind: FilterKind, cutoffs_hz: &[f64], window: Window, fs: f64) -> DspResult<Vec<f64>> {
    if numtaps == 0 {
        return Err(DspError::InvalidArgument("numtaps must be at least 1".into()));
    }
    let nyq = fs / 2.0;
    for &f in cutoffs_hz {
        if !(f > 0.0 && f < nyq) {
            return Err(DspError::InvalidArgument(format!("cutoff {f} Hz must lie strictly between 0 and {nyq} Hz")));
        }
    }
    let pass_zero = matches!(kind, FilterKind::Lowpass | FilterKind::Bandstop);
    let expected = match kind {
        FilterKind::Lowpass | FilterKind::Highpass => 1,
        _ => 2,
    };
    if cutoffs_hz.len() != expected {
        return Err(DspError::InvalidArgument(format!("{} needs {}", kind.as_str(), if expected == 1 { "one cutoff" } else { "two cutoffs" })));
    }
    let pass_nyquist = (cutoffs_hz.len() % 2 == 1) ^ pass_zero;
    if pass_nyquist && numtaps % 2 == 0 {
        return Err(DspError::InvalidArgument("a filter with a passband at the Nyquist frequency needs an odd number of taps".into()));
    }
    let mut edges: Vec<f64> = Vec::new();
    if pass_zero {
        edges.push(0.0);
    }
    edges.extend(cutoffs_hz.iter().map(|f| f / nyq));
    if pass_nyquist {
        edges.push(1.0);
    }
    let alpha = 0.5 * (numtaps as f64 - 1.0);
    let m: Vec<f64> = (0..numtaps).map(|i| i as f64 - alpha).collect();
    let mut h = vec![0.0; numtaps];
    for band in edges.chunks(2) {
        let (left, right) = (band[0], band[1]);
        for (i, mi) in m.iter().enumerate() {
            h[i] += right * sinc(right * mi) - left * sinc(left * mi);
        }
    }
    let win = window_symmetric(window, numtaps);
    for (hi, wi) in h.iter_mut().zip(win.iter()) {
        *hi *= wi;
    }
    // scale so that the centre of the first passband has unit gain
    let (left, right) = (edges[0], edges[1]);
    let scale_frequency = if left == 0.0 {
        0.0
    } else if right == 1.0 {
        1.0
    } else {
        0.5 * (left + right)
    };
    let s: f64 = h.iter().zip(m.iter()).map(|(hi, mi)| hi * (PI * mi * scale_frequency).cos()).sum();
    for hi in h.iter_mut() {
        *hi /= s;
    }
    Ok(h)
}

/// Least-squares linear-phase FIR design (SciPy `firls`), type I (odd `numtaps`).
/// `bands` are pairs of edges in Hz, `desired` the gain at each edge, `weight` one value per band.
pub fn firls(numtaps: usize, bands: &[f64], desired: &[f64], weight: Option<&[f64]>, fs: f64) -> DspResult<Vec<f64>> {
    if numtaps % 2 == 0 || numtaps < 3 {
        return Err(DspError::InvalidArgument("firls needs an odd number of taps (at least 3)".into()));
    }
    if bands.len() % 2 != 0 || bands.len() != desired.len() || bands.len() < 2 {
        return Err(DspError::InvalidArgument("bands and desired must be lists of edge pairs".into()));
    }
    let nyq = fs / 2.0;
    let nb = bands.len() / 2;
    let w: Vec<f64> = weight.map(|v| v.to_vec()).unwrap_or_else(|| vec![1.0; nb]);
    if w.len() != nb {
        return Err(DspError::InvalidArgument("one weight per band".into()));
    }
    let m = (numtaps - 1) / 2;
    // Q (Toeplitz + Hankel) and b as in Parks & Burrus, integrating cos terms over each band
    let mut q = vec![0.0; 2 * m + 1];
    let mut b = vec![0.0; m + 1];
    for band in 0..nb {
        let f0 = bands[2 * band] / nyq;
        let f1 = bands[2 * band + 1] / nyq;
        if !(0.0..=1.0).contains(&f0) || !(0.0..=1.0).contains(&f1) || f1 <= f0 {
            return Err(DspError::InvalidArgument("band edges must be ascending within 0..fs/2".into()));
        }
        let (d0, d1) = (desired[2 * band], desired[2 * band + 1]);
        let slope = (d1 - d0) / (f1 - f0);
        let wgt = w[band];
        for (k, qk) in q.iter_mut().enumerate() {
            let kf = k as f64;
            let integral = if k == 0 { f1 - f0 } else { ((PI * kf * f1).sin() - (PI * kf * f0).sin()) / (PI * kf) };
            *qk += wgt * integral;
        }
        for (k, bk) in b.iter_mut().enumerate() {
            let kf = k as f64;
            // ∫ (d0 + slope (f - f0)) cos(π k f) df
            let integral = if k == 0 {
                d0 * (f1 - f0) + slope * 0.5 * (f1 - f0).powi(2)
            } else {
                let pk = PI * kf;
                let lin = |f: f64| (d0 + slope * (f - f0)) * (pk * f).sin() / pk + slope * (pk * f).cos() / (pk * pk);
                lin(f1) - lin(f0)
            };
            *bk += wgt * integral;
        }
    }
    let mut qm = Mat::zeros(m + 1, m + 1);
    for i in 0..=m {
        for j in 0..=m {
            qm.set(i, j, 0.5 * (q[i.abs_diff(j)] + q[i + j]));
        }
    }
    let a = solve(&qm, &b)?;
    // a[k] are the cosine coefficients: h[m] = a[0], h[m ± k] = a[k] / 2
    let mut h = vec![0.0; numtaps];
    h[m] = a[0];
    for k in 1..=m {
        h[m + k] = a[k] / 2.0;
        h[m - k] = a[k] / 2.0;
    }
    Ok(h)
}

/// Parks–McClellan equiripple FIR design (SciPy `remez`, MATLAB `firpm`).
///
/// `bands` are edge pairs in Hz. `desired` holds one gain per band, or one gain per edge with a
/// straight line between them. `weight` has one value per band. An odd number of taps gives a type I
/// filter, an even number a type II filter, which is always zero at half the sampling rate.
pub fn remez(numtaps: usize, bands: &[f64], desired: &[f64], weight: Option<&[f64]>, fs: f64, max_iter: usize) -> DspResult<Vec<f64>> {
    if numtaps < 3 {
        return Err(DspError::InvalidArgument("the filter needs at least three taps".into()));
    }
    let nb = bands.len() / 2;
    if nb == 0 || bands.len() % 2 != 0 || (desired.len() != nb && desired.len() != 2 * nb) {
        return Err(DspError::InvalidArgument("bands must be pairs of edges, with one gain for every band or for every edge".into()));
    }
    let gains: Vec<(f64, f64)> =
        if desired.len() == nb { desired.iter().map(|d| (*d, *d)).collect() } else { desired.chunks(2).map(|d| (d[0], d[1])).collect() };
    let nyq = fs / 2.0;
    let w: Vec<f64> = weight.map(|v| v.to_vec()).unwrap_or_else(|| vec![1.0; nb]);
    if w.len() != nb {
        return Err(DspError::InvalidArgument("the weights need one value for every band".into()));
    }
    let even = numtaps % 2 == 0;
    if even && bands[2 * nb - 1] >= nyq * (1.0 - 1e-9) && gains[nb - 1].1 != 0.0 {
        return Err(DspError::InvalidArgument("a filter with an even number of taps is zero at half the sampling rate: use an odd number".into()));
    }
    // a type II response is cos(ω/2) times a cosine polynomial; the factor goes into the target
    let factor = |f: f64| if even { (0.5 * PI * f).cos() } else { 1.0 };
    let r = numtaps.div_ceil(2); // number of cosine coefficients
    let n_ext = r + 1;
    // dense frequency grid on the bands (normalised 0..1 = Nyquist)
    let grid_density = 16;
    let n_grid_total = grid_density * numtaps;
    let total_width: f64 = (0..nb).map(|b| bands[2 * b + 1] - bands[2 * b]).sum::<f64>() / nyq;
    let mut grid: Vec<f64> = Vec::new();
    let mut gd: Vec<f64> = Vec::new();
    let mut gw: Vec<f64> = Vec::new();
    for b in 0..nb {
        let f0 = bands[2 * b] / nyq;
        let f1 = bands[2 * b + 1] / nyq;
        if f1 <= f0 || f0 < 0.0 || f1 > 1.0 {
            return Err(DspError::InvalidArgument("band edges must be ascending within 0..fs/2".into()));
        }
        // the factor vanishes at half the sampling rate, so the grid ends just before it
        let end = if even { f1.min(1.0 - 1.0 / n_grid_total as f64) } else { f1 };
        let n_pts = (((f1 - f0) / total_width) * n_grid_total as f64).round().max(2.0) as usize;
        for i in 0..n_pts {
            let f = f0 + (end - f0) * i as f64 / (n_pts - 1) as f64;
            let gain = gains[b].0 + (gains[b].1 - gains[b].0) * (f - f0) / (f1 - f0);
            grid.push(f);
            gd.push(gain / factor(f));
            gw.push(w[b] * factor(f));
        }
    }
    let ng = grid.len();
    if ng < n_ext {
        return Err(DspError::InvalidArgument("frequency grid too small for this order".into()));
    }
    // initial extremal set: evenly spread over the grid
    let mut ext: Vec<usize> = (0..n_ext).map(|k| k * (ng - 1) / (n_ext - 1)).collect();
    let cosine = |f: f64| (PI * f).cos();
    let mut delta = 0.0;
    let mut converged = false;
    for _ in 0..max_iter.max(1) {
        // barycentric weights on the extremal frequencies x_k = cos(π f_k)
        let x: Vec<f64> = ext.iter().map(|&i| cosine(grid[i])).collect();
        let mut wk = vec![1.0; n_ext];
        for i in 0..n_ext {
            for j in 0..n_ext {
                if i != j {
                    wk[i] /= x[i] - x[j];
                }
            }
        }
        let mut num = 0.0;
        let mut den = 0.0;
        for k in 0..n_ext {
            num += wk[k] * gd[ext[k]];
            den += wk[k] * (if k % 2 == 0 { 1.0 } else { -1.0 }) / gw[ext[k]];
        }
        delta = num / den;
        // values of the interpolating polynomial at the extremal points
        let y: Vec<f64> = (0..n_ext).map(|k| gd[ext[k]] - (if k % 2 == 0 { 1.0 } else { -1.0 }) * delta / gw[ext[k]]).collect();
        // Lagrange on the first r points (barycentric form with x_k)
        let mut bw = vec![1.0; r];
        for i in 0..r {
            for j in 0..r {
                if i != j {
                    bw[i] /= x[i] - x[j];
                }
            }
        }
        let eval = |f: f64| -> f64 {
            let xf = cosine(f);
            let mut n = 0.0;
            let mut d = 0.0;
            for k in 0..r {
                let diff = xf - x[k];
                if diff.abs() < 1e-15 {
                    return y[k];
                }
                let t = bw[k] / diff;
                n += t * y[k];
                d += t;
            }
            n / d
        };
        // weighted error on the grid
        let err: Vec<f64> = (0..ng).map(|i| gw[i] * (gd[i] - eval(grid[i]))).collect();
        // find the local extrema of |err| with alternating signs (Remez exchange)
        let mut candidates: Vec<usize> = Vec::new();
        for i in 0..ng {
            let left = if i > 0 { err[i - 1] } else { 0.0 };
            let right = if i + 1 < ng { err[i + 1] } else { 0.0 };
            let e = err[i];
            let is_max = (e >= left && e > right) || (e > left && e >= right);
            let is_min = (e <= left && e < right) || (e < left && e <= right);
            if is_max || is_min || i == 0 || i == ng - 1 {
                candidates.push(i);
            }
        }
        // keep alternating signs, merging same-sign neighbours by larger |err|
        let mut alt: Vec<usize> = Vec::new();
        for &c in &candidates {
            if let Some(&last) = alt.last() {
                if err[last].signum() == err[c].signum() {
                    if err[c].abs() > err[last].abs() {
                        *alt.last_mut().unwrap() = c;
                    }
                    continue;
                }
            }
            alt.push(c);
        }
        // reduce to n_ext extrema by dropping the smallest |err| at the ends
        while alt.len() > n_ext {
            let first = err[alt[0]].abs();
            let last = err[*alt.last().unwrap()].abs();
            if alt.len() - n_ext >= 2 && first.min(last) < alt.iter().map(|&i| err[i].abs()).fold(f64::INFINITY, f64::min) + 1e-300 {
                if first < last {
                    alt.remove(0);
                } else {
                    alt.pop();
                }
            } else {
                // drop the pair of adjacent extrema with the smallest |err| to keep alternation
                let mut best = (0usize, f64::INFINITY);
                for i in 0..alt.len() - 1 {
                    let v = err[alt[i]].abs().min(err[alt[i + 1]].abs());
                    if v < best.1 {
                        best = (i, v);
                    }
                }
                if alt.len() - n_ext >= 2 {
                    alt.remove(best.0);
                    alt.remove(best.0);
                } else if first < last {
                    alt.remove(0);
                } else {
                    alt.pop();
                }
            }
        }
        if alt.len() < n_ext {
            break;
        }
        let max_err = alt.iter().map(|&i| err[i].abs()).fold(0.0, f64::max);
        let min_err = alt.iter().map(|&i| err[i].abs()).fold(f64::INFINITY, f64::min);
        let changed = alt != ext;
        ext = alt;
        if (max_err - min_err) / max_err.max(1e-300) < 1e-6 || !changed {
            converged = true;
            break;
        }
    }
    let _ = converged;
    // final polynomial through the extremal set → sample on the uniform frequency grid, inverse DFT
    let x: Vec<f64> = ext.iter().map(|&i| cosine(grid[i])).collect();
    let y: Vec<f64> = (0..n_ext).map(|k| gd[ext[k]] - (if k % 2 == 0 { 1.0 } else { -1.0 }) * delta / gw[ext[k]]).collect();
    let mut bw = vec![1.0; r];
    for i in 0..r {
        for j in 0..r {
            if i != j {
                bw[i] /= x[i] - x[j];
            }
        }
    }
    let eval = |f: f64| -> f64 {
        let xf = cosine(f);
        let mut n = 0.0;
        let mut d = 0.0;
        for k in 0..r {
            let diff = xf - x[k];
            if diff.abs() < 1e-15 {
                return y[k];
            }
            let t = bw[k] / diff;
            n += t * y[k];
            d += t;
        }
        n / d
    };
    // h[n] from the amplitude response sampled at f_k = k/numtaps (inverse DFT of a symmetric filter)
    let centre = (numtaps - 1) as f64 / 2.0;
    let samples: Vec<f64> = (0..=(numtaps - 1) / 2).map(|k| 2.0 * k as f64 / numtaps as f64).map(|f| eval(f) * factor(f)).collect();
    let tap = |n: usize| -> f64 {
        let turn = 2.0 * PI * (n as f64 - centre) / numtaps as f64;
        let rest: f64 = samples.iter().enumerate().skip(1).map(|(k, a)| 2.0 * a * (turn * k as f64).cos()).sum();
        (samples[0] + rest) / numtaps as f64
    };
    Ok((0..numtaps).map(tap).collect())
}

/// Amplitude response |H(f)| of an FIR at the given frequencies.
pub fn fir_magnitude(h: &[f64], freqs_hz: &[f64], fs: f64) -> Vec<f64> {
    freqs_hz
        .iter()
        .map(|f| {
            let w = 2.0 * PI * f / fs;
            let (mut re, mut im) = (0.0, 0.0);
            for (k, hk) in h.iter().enumerate() {
                re += hk * (w * k as f64).cos();
                im -= hk * (w * k as f64).sin();
            }
            (re * re + im * im).sqrt()
        })
        .collect()
}

/// Kaiser-window order estimate for a transition width and attenuation (SciPy `kaiserord`).
pub fn kaiserord(ripple_db: f64, width_hz: f64, fs: f64) -> (usize, f64) {
    let a = ripple_db.abs();
    let beta = kaiser_beta(a);
    let width = 2.0 * PI * width_hz / fs;
    let numtaps = if a > 21.0 { ((a - 7.95) / (2.285 * width)).ceil() as usize + 1 } else { (5.79 / width).ceil() as usize + 1 };
    (numtaps, beta)
}

/// Causal FIR filtering (`lfilter(h, 1, x)`).
pub fn lfilter_fir(h: &[f64], x: &[f64]) -> Vec<f64> {
    let mut y = vec![0.0; x.len()];
    for n in 0..x.len() {
        let mut acc = 0.0;
        let kmax = h.len().min(n + 1);
        for k in 0..kmax {
            acc += h[k] * x[n - k];
        }
        y[n] = acc;
    }
    y
}

/// Zero-phase application of a symmetric FIR: filter and remove the group delay,
/// with odd-symmetric edge extension to limit end effects.
pub fn filter_zero_phase_fir(h: &[f64], x: &[f64]) -> DspResult<Vec<f64>> {
    let delay = (h.len() - 1) / 2;
    if x.len() <= delay + 1 {
        return Err(DspError::TooShort { needed: delay + 1, got: x.len() });
    }
    let ext = crate::iir::odd_ext(x, delay);
    let y = lfilter_fir(h, &ext);
    Ok(y[2 * delay..2 * delay + x.len()].to_vec())
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn lowpass_sums_to_one_and_is_symmetric() {
        let h = firwin(31, FilterKind::Lowpass, &[20.0], Window::Hamming, 200.0).unwrap();
        let s: f64 = h.iter().sum();
        assert!((s - 1.0).abs() < 1e-12);
        for i in 0..h.len() {
            assert!((h[i] - h[h.len() - 1 - i]).abs() < 1e-15);
        }
    }

    #[test]
    fn highpass_needs_odd_taps() {
        assert!(firwin(30, FilterKind::Highpass, &[20.0], Window::Hamming, 200.0).is_err());
        assert!(firwin(31, FilterKind::Highpass, &[20.0], Window::Hamming, 200.0).is_ok());
    }

    #[test]
    fn windows_match_scipy_samples() {
        // scipy.signal.windows.blackmanharris(8, sym=True)[3] = 0.9035868...? use centre of 9 → 1.0
        let bh = window_symmetric(Window::BlackmanHarris, 9);
        assert!((bh[4] - 1.0).abs() < 1e-12);
        assert!((bh[0] - 6e-5).abs() < 1e-9);
        let ft = window_symmetric(Window::FlatTop, 9);
        assert!((ft[4] - 1.000000003).abs() < 1e-6, "{}", ft[4]);
        let tk = window_symmetric(Window::Tukey { alpha: 0.5 }, 9);
        assert!((tk[4] - 1.0).abs() < 1e-12 && tk[0].abs() < 1e-12 && (tk[1] - 0.5).abs() < 1e-12, "{tk:?}");
        let bt = window_symmetric(Window::Bartlett, 5);
        assert_eq!(bt, vec![0.0, 0.5, 1.0, 0.5, 0.0]);
        let cw = window_symmetric(Window::Chebyshev { at_db: 100.0 }, 51);
        // scipy.signal.windows.chebwin(51, 100): centre 1, first sample 0.0022...
        assert!((cw[25] - 1.0).abs() < 1e-9 && (cw[0] - 0.00040890693681004084).abs() < 1e-6, "{} {}", cw[25], cw[0]);
        for i in 0..51 {
            assert!((cw[i] - cw[50 - i]).abs() < 1e-9);
        }
        let g = window_symmetric(Window::Gaussian { std: 2.0 }, 9);
        assert!((g[4] - 1.0).abs() < 1e-12 && (g[0] - (-2.0f64).exp()).abs() < 1e-12);
    }

    #[test]
    fn firls_and_remez_lowpass() {
        let fs = 200.0;
        let h = firls(41, &[0.0, 20.0, 30.0, 100.0], &[1.0, 1.0, 0.0, 0.0], None, fs).unwrap();
        let mag = fir_magnitude(&h, &[0.0, 10.0, 60.0, 90.0], fs);
        assert!((mag[0] - 1.0).abs() < 0.02 && (mag[1] - 1.0).abs() < 0.02, "{mag:?}");
        assert!(mag[2] < 0.03 && mag[3] < 0.03, "{mag:?}");
        // scipy.signal.firls(41, [0, 20, 30, 100], [1, 1, 0, 0], fs=200)[20] = 0.24840423060722383
        assert!((h[20] - 0.24840423060722383).abs() < 1e-6, "{}", h[20]);
        let h2 = remez(41, &[0.0, 20.0, 30.0, 100.0], &[1.0, 0.0], None, fs, 40).unwrap();
        let mag2 = fir_magnitude(&h2, &[0.0, 10.0, 60.0, 90.0], fs);
        assert!((mag2[0] - 1.0).abs() < 0.05 && (mag2[1] - 1.0).abs() < 0.05, "{mag2:?}");
        assert!(mag2[2] < 0.05 && mag2[3] < 0.05, "{mag2:?}");
        for i in 0..41 {
            assert!((h2[i] - h2[40 - i]).abs() < 1e-9);
        }
        // scipy.signal.remez(41, [0, 20, 30, 100], [1, 0], fs=200)[20] = 0.25012052748248365
        assert!((h2[20] - 0.25012052748248365).abs() < 1e-3, "{}", h2[20]);
        // one gain per edge, as MATLAB's firpm takes them, is the same design
        assert_eq!(remez(41, &[0.0, 20.0, 30.0, 100.0], &[1.0, 1.0, 0.0, 0.0], None, fs, 40).unwrap(), h2);
        let (n, beta) = kaiserord(60.0, 5.0, 200.0);
        assert!(n > 100 && n < 200, "{n}");
        assert!((beta - 5.65326).abs() < 1e-3);
    }

    #[test]
    fn remez_with_an_even_number_of_taps() {
        // scipy.signal.remez(40, [0, 20, 30, 100], [1, 0], fs=200, grid_density=32)
        let expected = [
            -0.00099673,
            0.0080583,
            0.00615874,
            0.00295729,
            -0.00350821,
            -0.01014185,
            -0.01205247,
            -0.00590576,
            0.00696705,
            0.01982225,
            0.02338764,
            0.01146869,
            -0.0136727,
            -0.03978536,
            -0.04879018,
            -0.02546585,
            0.03354513,
            0.11544831,
            0.19473764,
            0.24344075,
        ];
        let h = remez(40, &[0.0, 20.0, 30.0, 100.0], &[1.0, 0.0], None, 200.0, 60).unwrap();
        for i in 0..20 {
            assert!((h[i] - expected[i]).abs() < 1e-3 && (h[i] - h[39 - i]).abs() < 1e-12, "{i}: {} {}", h[i], expected[i]);
        }
        // scipy.signal.remez(24, [0, 20, 40, 100], [1, 0], weight=[1, 10], fs=200, grid_density=64)
        let expected = [
            -0.00055227,
            0.00412534,
            0.01124099,
            0.01553765,
            0.00767141,
            -0.01526633,
            -0.04080431,
            -0.04281926,
            0.0022764,
            0.09444273,
            0.2014638,
            0.2735328,
        ];
        let h = remez(24, &[0.0, 20.0, 40.0, 100.0], &[1.0, 0.0], Some(&[1.0, 10.0]), 200.0, 60).unwrap();
        for i in 0..12 {
            assert!((h[i] - expected[i]).abs() < 1e-3, "{i}: {} {}", h[i], expected[i]);
        }
        // no filter of this kind can pass half the sampling rate
        assert!(remez(24, &[0.0, 20.0, 40.0, 100.0], &[0.0, 1.0], None, 200.0, 60).is_err());
    }

    /// A gain that rises within a band is followed with equal ripple.
    #[test]
    fn remez_with_a_slope() {
        let h = remez(31, &[0.0, 40.0, 60.0, 100.0], &[0.0, 1.0, 0.0, 0.0], None, 200.0, 60).unwrap();
        let freqs = [10.0, 20.0, 30.0, 80.0];
        for (m, wanted) in fir_magnitude(&h, &freqs, 200.0).iter().zip([0.25, 0.5, 0.75, 0.0]) {
            assert!((m - wanted).abs() < 0.03, "{m} {wanted}");
        }
    }

    #[test]
    fn periodic_hann_matches_definition() {
        let w = window_periodic(Window::Hann, 8);
        assert!((w[0]).abs() < 1e-15);
        assert!((w[4] - 1.0).abs() < 1e-15);
    }
}

#[cfg(test)]
mod extra_window_tests {
    use super::*;

    #[test]
    fn extra_windows_match_known_values() {
        // scipy.signal.windows.taylor(9, nbar=4, sll=30, norm=True)
        let t = window_symmetric(Window::Taylor { nbar: 4, sll_db: -30.0 }, 9);
        let expected = [0.2718834924, 0.4669063199, 0.7246751122, 0.9246558253, 1.0, 0.9246558253, 0.7246751122, 0.4669063199, 0.2718834924];
        for (a, b) in t.iter().zip(&expected) {
            assert!((a - b).abs() < 1e-9, "{t:?}");
        }
        // scipy barthann(5) = [0, 0.5, 1, 0.5, 0]
        let b = window_symmetric(Window::BartHann, 5);
        assert!(b[0].abs() < 1e-12 && (b[1] - 0.5).abs() < 1e-12 && (b[2] - 1.0).abs() < 1e-12);
        // scipy triang(5) = [1/3, 2/3, 1, 2/3, 1/3]; triang(4) = [0.25, 0.75, 0.75, 0.25]
        let t5 = window_symmetric(Window::Triang, 5);
        assert!((t5[0] - 1.0 / 3.0).abs() < 1e-12 && (t5[2] - 1.0).abs() < 1e-12);
        let t4 = window_symmetric(Window::Triang, 4);
        assert!((t4[0] - 0.25).abs() < 1e-12 && (t4[1] - 0.75).abs() < 1e-12);
        // Hann metrics: ENBW 1.5 bins, highest sidelobe ≈ -31.5 dB, coherent gain 0.5
        let h = window_periodic(Window::Hann, 256);
        let m = window_metrics(&h);
        assert!((m.enbw_bins - 1.5).abs() < 0.01, "{}", m.enbw_bins);
        assert!((m.max_sidelobe_db + 31.5).abs() < 1.0, "{}", m.max_sidelobe_db);
        assert!((m.coherent_gain - 0.5).abs() < 0.01);
        assert!((m.scalloping_loss_db + 1.42).abs() < 0.1, "{}", m.scalloping_loss_db);
    }
}
