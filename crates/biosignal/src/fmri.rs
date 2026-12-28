//! fMRI / MRI signal pack. The NIfTI importer (crate `fiduwave-io`) turns a 4-D volume into
//! region time series (channels). This module processes those BOLD series: detrending and
//! band-pass, motion metrics (framewise displacement, DVARS), scrubbing, ALFF/fALFF, a GLM with
//! the canonical HRF, seed-based correlation, and relaxometry fits (T2*, T1). It also provides
//! 2-D k-space reconstruction (inverse FFT) for raw MR data.

use fiduwave_dsp::fit::{Model, fit};
use fiduwave_dsp::iir::{FilterKind, butter, sosfiltfilt};
use fiduwave_dsp::stats;
use fiduwave_dsp::{Complex64, DspError, DspResult};
use std::collections::BTreeMap;

/// Standard BOLD preprocessing: linear detrend, optional band-pass (0.01–0.1 Hz by default),
/// optional regression of nuisance series (global signal, motion parameters).
pub fn preprocess(bold: &[f64], tr_s: f64, band: Option<(f64, f64)>, nuisance: &[&[f64]]) -> DspResult<Vec<f64>> {
    let fs = 1.0 / tr_s;
    let mut x = fiduwave_dsp::detrend_linear(bold);
    if !nuisance.is_empty() {
        let n = x.len();
        let mut design = fiduwave_dsp::linalg::Mat::zeros(n, nuisance.len() + 1);
        for i in 0..n {
            design.set(i, 0, 1.0);
            for (j, r) in nuisance.iter().enumerate() {
                design.set(i, j + 1, r.get(i).copied().unwrap_or(0.0));
            }
        }
        let beta = fiduwave_dsp::linalg::lstsq(&design, &x)?;
        let fitted = design.mul_vec(&beta);
        x = x.iter().zip(&fitted).map(|(a, b)| a - b).collect();
    }
    if let Some((lo, hi)) = band {
        let hi = hi.min(0.45 * fs);
        if lo > 0.0 && hi > lo {
            let sos = butter(2, FilterKind::Bandpass, &[lo, hi], fs)?;
            x = sosfiltfilt(&sos, &x)?;
        } else if hi > 0.0 {
            let sos = butter(2, FilterKind::Lowpass, &[hi], fs)?;
            x = sosfiltfilt(&sos, &x)?;
        }
    }
    Ok(x)
}

/// Framewise displacement (Power et al. 2012) from six motion parameters (3 translations in mm,
/// 3 rotations in radians converted on a 50 mm sphere).
pub fn framewise_displacement(params: &[Vec<f64>]) -> Vec<f64> {
    let n = params.iter().map(|p| p.len()).min().unwrap_or(0);
    (0..n)
        .map(|i| {
            if i == 0 {
                return 0.0;
            }
            let mut fd = 0.0;
            for (k, p) in params.iter().enumerate().take(6) {
                let d = (p[i] - p[i - 1]).abs();
                fd += if k < 3 { d } else { d * 50.0 };
            }
            fd
        })
        .collect()
}

/// DVARS: RMS of the temporal derivative across the given region series at every volume.
pub fn dvars(series: &[Vec<f64>]) -> Vec<f64> {
    let n = series.iter().map(|s| s.len()).min().unwrap_or(0);
    (0..n)
        .map(|i| if i == 0 { 0.0 } else { (series.iter().map(|s| (s[i] - s[i - 1]).powi(2)).sum::<f64>() / series.len().max(1) as f64).sqrt() })
        .collect()
}

/// Volumes to censor: FD > `fd_thr` (and one volume before/after when `expand`).
pub fn scrub_mask(fd: &[f64], fd_thr: f64, expand: bool) -> Vec<bool> {
    let n = fd.len();
    let mut bad = vec![false; n];
    for i in 0..n {
        if fd[i] > fd_thr {
            bad[i] = true;
            if expand {
                if i > 0 {
                    bad[i - 1] = true;
                }
                if i + 1 < n {
                    bad[i + 1] = true;
                }
            }
        }
    }
    bad
}

/// ALFF (amplitude of low-frequency fluctuations, 0.01–0.08 Hz) and fALFF (ratio to the total
/// amplitude up to Nyquist), from the periodogram of the detrended series.
pub fn alff(bold: &[f64], tr_s: f64, lo: f64, hi: f64) -> DspResult<(f64, f64)> {
    let fs = 1.0 / tr_s;
    let spec = fiduwave_dsp::spectral::periodogram(bold, fs, fiduwave_dsp::spectral::Detrend::Linear, fiduwave_dsp::spectral::Scaling::Density)?;
    let amp: Vec<f64> = spec.power.iter().map(|p| p.sqrt()).collect();
    let in_band: Vec<f64> = spec.freqs_hz.iter().zip(&amp).filter(|(f, _)| **f >= lo && **f <= hi).map(|(_, a)| *a).collect();
    let total: f64 = amp.iter().skip(1).sum();
    let a = if in_band.is_empty() { f64::NAN } else { stats::mean(&in_band) };
    let f = if total > 0.0 { in_band.iter().sum::<f64>() / total } else { f64::NAN };
    Ok((a, f))
}

/// GLM of a BOLD series against task onsets (uses the fNIRS canonical HRF at 1/TR).
pub fn glm(bold: &[f64], tr_s: f64, conditions: &[(String, Vec<f64>)], duration_s: f64) -> DspResult<(BTreeMap<String, f64>, f64)> {
    crate::fnirs::glm(bold, 1.0 / tr_s, conditions, duration_s)
}

/// Seed correlation of one series with every other region: Pearson r and Fisher z.
pub fn seed_correlation(seed: &[f64], regions: &[Vec<f64>]) -> Vec<(f64, f64)> {
    regions
        .iter()
        .map(|r| {
            let c = stats::pearson(seed, r).r;
            (c, 0.5 * ((1.0 + c) / (1.0 - c)).max(1e-12).ln())
        })
        .collect()
}

/// T2* decay fit `S(TE) = S0 · exp(−TE/T2*)` from multi-echo signal values; returns `(S0, T2*, R²)`.
pub fn t2star_fit(te_ms: &[f64], signal: &[f64]) -> DspResult<(f64, f64, f64)> {
    let r = fit(&Model::Exponential, te_ms, signal, None, 200)?;
    let t2 = -1.0 / r.params[1];
    Ok((r.params[0], t2, r.r_squared))
}

/// T1 recovery fit `S(TI) = |S0 · (1 − 2 exp(−TI/T1))|` (inversion recovery); returns `(S0, T1, R²)`.
pub fn t1_fit(ti_ms: &[f64], signal: &[f64]) -> DspResult<(f64, f64, f64)> {
    let m = Model::Custom { expression: "abs(p0 * (1 - 2*exp(-t/p1)))".into(), n_params: 2 };
    let s0 = stats::max(signal);
    let t1 = stats::median(ti_ms);
    let r = fit(&m, ti_ms, signal, Some(&[s0, t1]), 300)?;
    Ok((r.params[0], r.params[1], r.r_squared))
}

/// 2-D inverse FFT of a k-space matrix (row-major complex samples) → magnitude image, with the
/// fftshift convention (k-space centre in the middle).
pub fn kspace_to_image(kspace: &[Complex64], rows: usize, cols: usize) -> DspResult<Vec<f64>> {
    if kspace.len() != rows * cols || rows == 0 || cols == 0 {
        return Err(DspError::InvalidArgument("k-space size does not match rows × cols".into()));
    }
    let mut planner = rustfft::FftPlanner::<f64>::new();
    let mut data: Vec<Complex64> = kspace.to_vec();
    // ifftshift: move the centre to the origin
    let mut shifted = vec![Complex64::new(0.0, 0.0); rows * cols];
    for r in 0..rows {
        for c in 0..cols {
            let rr = (r + rows / 2) % rows;
            let cc = (c + cols / 2) % cols;
            shifted[rr * cols + cc] = data[r * cols + c];
        }
    }
    data = shifted;
    let fft_cols = planner.plan_fft_inverse(cols);
    for r in 0..rows {
        fft_cols.process(&mut data[r * cols..(r + 1) * cols]);
    }
    let fft_rows = planner.plan_fft_inverse(rows);
    let mut col = vec![Complex64::new(0.0, 0.0); rows];
    for c in 0..cols {
        for r in 0..rows {
            col[r] = data[r * cols + c];
        }
        fft_rows.process(&mut col);
        for r in 0..rows {
            data[r * cols + c] = col[r];
        }
    }
    // fftshift the image so the object sits in the centre
    let mut img = vec![0.0; rows * cols];
    let scale = 1.0 / (rows * cols) as f64;
    for r in 0..rows {
        for c in 0..cols {
            let rr = (r + rows / 2) % rows;
            let cc = (c + cols / 2) % cols;
            img[rr * cols + cc] = data[r * cols + c].norm() * scale;
        }
    }
    Ok(img)
}

/// Forward 2-D FFT of an image to k-space (for testing and for simulated acquisitions).
pub fn image_to_kspace(image: &[f64], rows: usize, cols: usize) -> DspResult<Vec<Complex64>> {
    if image.len() != rows * cols {
        return Err(DspError::InvalidArgument("image size does not match rows × cols".into()));
    }
    let mut planner = rustfft::FftPlanner::<f64>::new();
    let mut data = vec![Complex64::new(0.0, 0.0); rows * cols];
    for r in 0..rows {
        for c in 0..cols {
            let rr = (r + rows / 2) % rows;
            let cc = (c + cols / 2) % cols;
            data[rr * cols + cc] = Complex64::new(image[r * cols + c], 0.0);
        }
    }
    let fft_cols = planner.plan_fft_forward(cols);
    for r in 0..rows {
        fft_cols.process(&mut data[r * cols..(r + 1) * cols]);
    }
    let fft_rows = planner.plan_fft_forward(rows);
    let mut col = vec![Complex64::new(0.0, 0.0); rows];
    for c in 0..cols {
        for r in 0..rows {
            col[r] = data[r * cols + c];
        }
        fft_rows.process(&mut col);
        for r in 0..rows {
            data[r * cols + c] = col[r];
        }
    }
    let mut out = vec![Complex64::new(0.0, 0.0); rows * cols];
    for r in 0..rows {
        for c in 0..cols {
            let rr = (r + rows / 2) % rows;
            let cc = (c + cols / 2) % cols;
            out[rr * cols + cc] = data[r * cols + c];
        }
    }
    Ok(out)
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn kspace_round_trip_and_fits() {
        let (rows, cols) = (16, 12);
        let img: Vec<f64> = (0..rows * cols)
            .map(|i| {
                let (r, c) = (i / cols, i % cols);
                if (r as i64 - 8).abs() < 4 && (c as i64 - 6).abs() < 3 { 1.0 } else { 0.1 }
            })
            .collect();
        let k = image_to_kspace(&img, rows, cols).unwrap();
        let back = kspace_to_image(&k, rows, cols).unwrap();
        for (a, b) in img.iter().zip(&back) {
            assert!((a - b).abs() < 1e-9);
        }
        let te: [f64; 6] = [5.0, 10.0, 20.0, 30.0, 45.0, 60.0];
        let s: Vec<f64> = te.iter().map(|t| 100.0 * (-t / 25.0).exp()).collect();
        let (_, t2, r2) = t2star_fit(&te, &s).unwrap();
        assert!((t2 - 25.0).abs() < 0.5 && r2 > 0.999, "{t2}");
        let ti: [f64; 7] = [50.0, 100.0, 200.0, 400.0, 800.0, 1600.0, 3200.0];
        let s1: Vec<f64> = ti.iter().map(|t| (80.0 * (1.0 - 2.0 * (-t / 900.0).exp())).abs()).collect();
        let (_, t1, _) = t1_fit(&ti, &s1).unwrap();
        assert!((t1 - 900.0).abs() < 20.0, "{t1}");
        let fd = framewise_displacement(&[vec![0.0, 0.1, 0.1], vec![0.0; 3], vec![0.0; 3], vec![0.0, 0.0, 0.01], vec![0.0; 3], vec![0.0; 3]]);
        assert!((fd[1] - 0.1).abs() < 1e-12 && (fd[2] - 0.5).abs() < 1e-12);
        let bold: Vec<f64> = (0..300).map(|i| (2.0 * std::f64::consts::PI * 0.05 * i as f64 * 2.0).sin() + 0.01 * i as f64).collect();
        let p = preprocess(&bold, 2.0, Some((0.01, 0.1)), &[]).unwrap();
        assert_eq!(p.len(), 300);
        let (a, f) = alff(&bold, 2.0, 0.01, 0.08).unwrap();
        assert!(a > 0.0 && f > 0.5, "{a} {f}");
    }
}
