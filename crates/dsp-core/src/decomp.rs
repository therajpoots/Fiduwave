//! Signal decomposition (X12): empirical mode decomposition (EMD), ensemble EMD, variational mode
//! decomposition (VMD) and non-negative matrix factorisation (NMF). PCA and ICA live in `linalg`.

use crate::interp::cubic_spline;
use crate::linalg::{Mat, dot};
use crate::{Complex64, DspError, DspResult};
use serde::{Deserialize, Serialize};
use std::f64::consts::PI;

fn local_extrema(x: &[f64]) -> (Vec<usize>, Vec<usize>) {
    let mut maxima = Vec::new();
    let mut minima = Vec::new();
    for i in 1..x.len().saturating_sub(1) {
        if x[i] > x[i - 1] && x[i] >= x[i + 1] {
            maxima.push(i);
        } else if x[i] < x[i - 1] && x[i] <= x[i + 1] {
            minima.push(i);
        }
    }
    (maxima, minima)
}

/// Cubic-spline envelope through the extrema, with one mirrored extremum beyond each end to
/// limit edge effects (the spline extrapolates over the remaining samples).
fn envelope(x: &[f64], idx: &[usize]) -> Option<Vec<f64>> {
    if idx.len() < 2 {
        return None;
    }
    let n = x.len();
    let mut xs: Vec<f64> = Vec::with_capacity(idx.len() + 2);
    let mut ys: Vec<f64> = Vec::with_capacity(idx.len() + 2);
    let (i0, i1) = (idx[0] as f64, idx[1] as f64);
    xs.push(i0 - (i1 - i0));
    ys.push(x[idx[1]]);
    for &i in idx {
        xs.push(i as f64);
        ys.push(x[i]);
    }
    let (j0, j1) = (idx[idx.len() - 2] as f64, idx[idx.len() - 1] as f64);
    xs.push(j1 + (j1 - j0));
    ys.push(x[idx[idx.len() - 2]]);
    let q: Vec<f64> = (0..n).map(|i| i as f64).collect();
    cubic_spline(&xs, &ys, &q).ok()
}

#[derive(Debug, Clone, PartialEq, Serialize, Deserialize, Default)]
pub struct Emd {
    /// Intrinsic mode functions, highest frequency first.
    pub imfs: Vec<Vec<f64>>,
    pub residual: Vec<f64>,
}

/// Empirical mode decomposition. Sifting stops when the relative change between two sifts,
/// `sum((h_prev - h)^2) / sum(h_prev^2)`, drops below `sd_threshold` (the Cauchy-type criterion
/// MATLAB calls `SiftRelativeTolerance`, default 0.2), or after `max_sift` sifts.
pub fn emd(x: &[f64], max_imfs: usize, max_sift: usize, sd_threshold: f64) -> DspResult<Emd> {
    if x.len() < 16 {
        return Err(DspError::TooShort { needed: 16, got: x.len() });
    }
    let mut residual = x.to_vec();
    let mut imfs = Vec::new();
    for _ in 0..max_imfs.max(1) {
        let (mx, mn) = local_extrema(&residual);
        if mx.len() + mn.len() < 4 {
            break;
        }
        let mut h = residual.clone();
        for _ in 0..max_sift.max(1) {
            let (mx, mn) = local_extrema(&h);
            // the two envelopes are independent: build them side by side
            let (upper, lower) = rayon::join(|| envelope(&h, &mx), || envelope(&h, &mn));
            let (Some(upper), Some(lower)) = (upper, lower) else { break };
            let mut change = 0.0;
            let mut energy = 0.0;
            for ((value, up), low) in h.iter_mut().zip(&upper).zip(&lower) {
                let mean = 0.5 * (up + low);
                change += mean * mean;
                energy += *value * *value;
                *value -= mean;
            }
            if change <= sd_threshold * energy {
                break;
            }
        }
        residual = residual.iter().zip(&h).map(|(a, b)| a - b).collect();
        imfs.push(h);
        // stop when the residual is monotonic
        let (mx, mn) = local_extrema(&residual);
        if mx.len() + mn.len() < 2 {
            break;
        }
    }
    Ok(Emd { imfs, residual })
}

/// Ensemble EMD (Wu & Huang 2009): EMD of `n_ensemble` noisy copies, averaged per IMF index.
pub fn eemd(x: &[f64], noise_std_fraction: f64, n_ensemble: usize, max_imfs: usize, seed: u64) -> DspResult<Emd> {
    let sd = crate::stats::std(x, 0) * noise_std_fraction;
    let mut rng = seed.wrapping_mul(6364136223846793005).wrapping_add(1442695040888963407);
    let mut gauss = || {
        // Box–Muller
        rng = rng.wrapping_mul(6364136223846793005).wrapping_add(1442695040888963407);
        let u1 = ((rng >> 11) as f64 / (1u64 << 53) as f64).max(1e-12);
        rng = rng.wrapping_mul(6364136223846793005).wrapping_add(1442695040888963407);
        let u2 = (rng >> 11) as f64 / (1u64 << 53) as f64;
        (-2.0 * u1.ln()).sqrt() * (2.0 * PI * u2).cos()
    };
    let mut acc: Vec<Vec<f64>> = vec![vec![0.0; x.len()]; max_imfs];
    let mut counts = vec![0usize; max_imfs];
    let mut residual = vec![0.0; x.len()];
    for _ in 0..n_ensemble.max(1) {
        let noisy: Vec<f64> = x.iter().map(|v| v + sd * gauss()).collect();
        let e = emd(&noisy, max_imfs, 50, 0.2)?;
        for (k, imf) in e.imfs.iter().enumerate() {
            for i in 0..x.len() {
                acc[k][i] += imf[i];
            }
            counts[k] += 1;
        }
        for i in 0..x.len() {
            residual[i] += e.residual[i];
        }
    }
    let imfs: Vec<Vec<f64>> = acc.into_iter().zip(counts).filter(|(_, c)| *c > 0).map(|(v, c)| v.iter().map(|a| a / c as f64).collect()).collect();
    let residual: Vec<f64> = residual.iter().map(|v| v / n_ensemble.max(1) as f64).collect();
    Ok(Emd { imfs, residual })
}

#[derive(Debug, Clone, PartialEq, Serialize, Deserialize, Default)]
pub struct Vmd {
    pub modes: Vec<Vec<f64>>,
    /// Centre frequency of each mode in Hz.
    pub centre_hz: Vec<f64>,
    pub n_iter: usize,
}

/// Variational mode decomposition (Dragomiretskiy & Zosso 2014) with `k` modes, bandwidth
/// constraint `alpha`, Lagrangian step `tau` (0 = no exact reconstruction), DC mode optional.
pub fn vmd(x: &[f64], fs: f64, k: usize, alpha: f64, tau: f64, dc: bool, tol: f64, max_iter: usize) -> DspResult<Vmd> {
    let n = x.len();
    if n < 16 || k == 0 {
        return Err(DspError::TooShort { needed: 16, got: n });
    }
    // the limit at which the search ends is meant for a signal of about one, so the signal is brought
    // to that size and the modes back to theirs
    let size = crate::stats::rms(x);
    if size > 0.0 && size.is_finite() && (size - 1.0).abs() > 1e-12 {
        let mut v = vmd(&x.iter().map(|v| v / size).collect::<Vec<_>>(), fs, k, alpha, tau, dc, tol, max_iter)?;
        v.modes.iter_mut().flatten().for_each(|v| *v *= size);
        return Ok(v);
    }
    // mirror extension
    let half = n / 2;
    let mut ext: Vec<f64> = Vec::with_capacity(2 * n);
    ext.extend(x[..half].iter().rev());
    ext.extend_from_slice(x);
    ext.extend(x[n - (n - half)..].iter().rev());
    let t = ext.len();
    let full: Vec<Complex64> = {
        let mut planner = rustfft::FftPlanner::<f64>::new();
        let fft = planner.plan_fft_forward(t);
        let mut buf: Vec<Complex64> = ext.iter().map(|v| Complex64::new(*v, 0.0)).collect();
        fft.process(&mut buf);
        buf
    };
    // one-sided spectrum (positive frequencies) with frequency axis in cycles/sample centred form
    let freqs: Vec<f64> = (0..t).map(|i| (i as f64 / t as f64) - 0.5).collect();
    let mut f_hat: Vec<Complex64> = full.clone();
    f_hat.rotate_right(t / 2); // fftshift
    for i in 0..t / 2 {
        f_hat[i] = Complex64::new(0.0, 0.0);
    }
    // only the positive half of the spectrum carries energy (the negative half of f_hat is zero), so
    // the iteration works on t/2 bins; the mode spectra are rebuilt by conjugate symmetry below.
    // The mode spectra are stored interleaved (bin-major: index = bin * k + mode) so that one pass
    // over the bins updates every mode with the running sum held in a register, and the pass is
    // split into chunks that run on all cores. Within a bin the modes are updated in order, exactly
    // as in the reference algorithm, so the result is the same as the sequential form.
    let lo = t / 2;
    let bins = t - lo;
    let zero = Complex64::new(0.0, 0.0);
    let mut u_pos = vec![zero; bins * k];
    let mut omega: Vec<f64> = (0..k).map(|i| if dc && i == 0 { 0.0 } else { 0.5 / k as f64 * (i as f64 + 0.5) }).collect();
    let mut lambda = vec![zero; bins];
    let mut sum_uk: Vec<Complex64> = vec![zero; bins];
    let mut n_iter = 0;
    let mut u_diff = tol + 1.0;
    let f_pos = &f_hat[lo..];
    let w_pos = &freqs[lo..];
    const CHUNK: usize = 2048;
    // one chunk of bins: update every mode at every bin, then the multiplier; returns per mode
    // (squared change, sum of w |u|^2, sum of |u|^2)
    let sweep = |first_bin: usize, u: &mut [Complex64], s: &mut [Complex64], lam: &mut [Complex64], omega: &[f64]| -> Vec<(f64, f64, f64)> {
        let mut acc = vec![(0.0, 0.0, 0.0); k];
        for (j, (s_i, lam_i)) in s.iter_mut().zip(lam.iter_mut()).enumerate() {
            let i = first_bin + j;
            let w = w_pos[i];
            let target = f_pos[i] - *lam_i / 2.0;
            let mut running = *s_i;
            let row = &mut u[j * k..(j + 1) * k];
            for (kk, u_i) in row.iter_mut().enumerate() {
                running -= *u_i;
                let d = w - omega[kk];
                let new = (target - running) / (1.0 + alpha * d * d);
                let p = new.norm_sqr();
                let a = &mut acc[kk];
                a.0 += (new - *u_i).norm_sqr();
                a.1 += w * p;
                a.2 += p;
                *u_i = new;
                running += new;
            }
            *s_i = running;
            *lam_i += tau * (running - f_pos[i]);
        }
        acc
    };
    let parallel = bins >= 16_384;
    while u_diff > tol && n_iter < max_iter {
        n_iter += 1;
        let totals: Vec<(f64, f64, f64)> = if parallel {
            use rayon::prelude::*;
            u_pos
                .par_chunks_mut(CHUNK * k)
                .zip(sum_uk.par_chunks_mut(CHUNK))
                .zip(lambda.par_chunks_mut(CHUNK))
                .enumerate()
                .map(|(c, ((u, s), lam))| sweep(c * CHUNK, u, s, lam, &omega))
                .reduce(
                    || vec![(0.0, 0.0, 0.0); k],
                    |mut a, b| {
                        for (x, y) in a.iter_mut().zip(&b) {
                            x.0 += y.0;
                            x.1 += y.1;
                            x.2 += y.2;
                        }
                        a
                    },
                )
        } else {
            let mut totals = vec![(0.0, 0.0, 0.0); k];
            for (c, ((u, s), lam)) in u_pos.chunks_mut(CHUNK * k).zip(sum_uk.chunks_mut(CHUNK)).zip(lambda.chunks_mut(CHUNK)).enumerate() {
                for (x, y) in totals.iter_mut().zip(sweep(c * CHUNK, u, s, lam, &omega)) {
                    x.0 += y.0;
                    x.1 += y.1;
                    x.2 += y.2;
                }
            }
            totals
        };
        u_diff = totals.iter().map(|a| a.0).sum::<f64>() / t as f64;
        for (kk, (_, num, den)) in totals.iter().enumerate() {
            if !(dc && kk == 0) && *den > 0.0 {
                omega[kk] = num / den;
            }
        }
    }
    // reconstruct modes: full spectrum by conjugate symmetry, inverse FFT, remove the mirrors
    let mut modes = Vec::with_capacity(k);
    for kk in 0..k {
        let mut spec = vec![zero; t];
        for i in 0..bins {
            spec[lo + i] = u_pos[i * k + kk];
        }
        for i in 1..t / 2 {
            spec[i] = spec[t - i].conj();
        }
        spec[0] = spec[t - 1].conj();
        spec.rotate_left(t / 2);
        let mut planner = rustfft::FftPlanner::<f64>::new();
        let ifft = planner.plan_fft_inverse(t);
        let mut buf = spec;
        ifft.process(&mut buf);
        let mode: Vec<f64> = buf[half..half + n].iter().map(|c| c.re / t as f64).collect();
        modes.push(mode);
    }
    let centre_hz: Vec<f64> = omega.iter().map(|w| w * fs).collect();
    let mut order: Vec<usize> = (0..k).collect();
    order.sort_by(|a, b| centre_hz[*a].total_cmp(&centre_hz[*b]));
    Ok(Vmd { modes: order.iter().map(|&i| modes[i].clone()).collect(), centre_hz: order.iter().map(|&i| centre_hz[i]).collect(), n_iter })
}

#[derive(Debug, Clone, PartialEq, Serialize, Deserialize, Default)]
pub struct Nmf {
    /// W (rows × k)
    pub basis: Mat,
    /// H (k × cols)
    pub activations: Mat,
    pub error: f64,
    pub n_iter: usize,
}

/// Non-negative matrix factorisation `V ≈ W H` by multiplicative updates (Lee & Seung 2001,
/// Frobenius norm). Negative entries of `v` are clipped to zero.
pub fn nmf(v: &Mat, k: usize, max_iter: usize, tol: f64, seed: u64) -> DspResult<Nmf> {
    let (rows, cols) = (v.rows, v.cols);
    if rows == 0 || cols == 0 || k == 0 || k > rows.min(cols) {
        return Err(DspError::InvalidArgument("NMF needs 1 ≤ k ≤ min(rows, cols)".into()));
    }
    let mut vv = v.clone();
    for e in &mut vv.data {
        *e = e.max(0.0);
    }
    let mut rng = seed.wrapping_mul(6364136223846793005).wrapping_add(1442695040888963407);
    let mut rand = || {
        rng = rng.wrapping_mul(6364136223846793005).wrapping_add(1442695040888963407);
        (rng >> 11) as f64 / (1u64 << 53) as f64 + 0.1
    };
    let mean = vv.data.iter().sum::<f64>() / (rows * cols) as f64;
    let scale = if mean > 0.0 { (mean / k as f64).sqrt() } else { 1e-6 };
    let mut w = Mat::zeros(rows, k);
    let mut h = Mat::zeros(k, cols);
    for e in &mut w.data {
        *e = rand() * scale;
    }
    for e in &mut h.data {
        *e = rand() * scale;
    }
    // small enough to matter only where everything is zero, also for a signal in volts
    let eps = 1e-12 * scale * scale;
    let whole = dot(&vv.data, &vv.data).max(1e-300);
    let mut prev_err = f64::INFINITY;
    let mut n_iter = 0;
    for it in 0..max_iter.max(1) {
        n_iter = it + 1;
        // H ← H ⊙ (Wᵀ V) / (Wᵀ W H): the small product WᵀW comes first
        let wt = w.transpose();
        let wtv = wt.matmul(&vv)?;
        let wtwh = wt.matmul(&w)?.matmul(&h)?;
        for ((h, up), down) in h.data.iter_mut().zip(&wtv.data).zip(&wtwh.data) {
            *h *= up / (down + eps);
        }
        // W ← W ⊙ (V Hᵀ) / (W H Hᵀ)
        let (mut vht, mut hht) = (Mat::zeros(rows, k), Mat::zeros(k, k));
        for c in 0..k {
            for r in 0..rows {
                vht.set(r, c, dot(vv.row(r), h.row(c)));
            }
            for r in 0..k {
                hht.set(r, c, dot(h.row(r), h.row(c)));
            }
        }
        let whht = w.matmul(&hht)?;
        for ((w, up), down) in w.data.iter_mut().zip(&vht.data).zip(&whht.data) {
            *w *= up / (down + eps);
        }
        // |V - WH|² = |V|² - 2 Σ W ⊙ VHᵀ + Σ WᵀW ⊙ HHᵀ needs no product as large as V
        let wtw = w.transpose().matmul(&w)?;
        let err = ((whole - 2.0 * dot(&w.data, &vht.data) + dot(&wtw.data, &hht.data)).max(0.0) / whole).sqrt();
        if (prev_err - err).abs() < tol {
            break;
        }
        prev_err = err;
    }
    let recon = w.matmul(&h)?;
    let error = (recon.data.iter().zip(&vv.data).map(|(a, b)| (a - b).powi(2)).sum::<f64>() / whole).sqrt();
    Ok(Nmf { basis: w, activations: h, error, n_iter })
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn emd_separates_fast_from_slow() {
        let n = 2000;
        let fast: Vec<f64> = (0..n).map(|i| (2.0 * PI * i as f64 / 40.0).sin()).collect();
        let slow: Vec<f64> = (0..n).map(|i| 2.0 * (2.0 * PI * i as f64 / 600.0).sin()).collect();
        let x: Vec<f64> = (0..n).map(|i| fast[i] + slow[i]).collect();
        let e = emd(&x, 6, 100, 0.2).unwrap();
        assert!(e.imfs.len() >= 2, "{}", e.imfs.len());
        let corr = |a: &[f64], b: &[f64]| crate::stats::pearson(a, b).r;
        assert!(corr(&e.imfs[0][200..1800], &fast[200..1800]) > 0.95, "{}", corr(&e.imfs[0], &fast));
        let rest: Vec<f64> = (0..n).map(|i| x[i] - e.imfs[0][i]).collect();
        assert!(corr(&rest[200..1800], &slow[200..1800]) > 0.95);
    }

    #[test]
    fn vmd_finds_two_tones() {
        let fs = 1000.0;
        let n = 2000;
        let x: Vec<f64> = (0..n).map(|i| (2.0 * PI * 20.0 * i as f64 / fs).sin() + 0.5 * (2.0 * PI * 120.0 * i as f64 / fs).cos()).collect();
        let v = vmd(&x, fs, 2, 2000.0, 0.0, false, 1e-7, 500).unwrap();
        assert!((v.centre_hz[0] - 20.0).abs() < 3.0 && (v.centre_hz[1] - 120.0).abs() < 3.0, "{:?}", v.centre_hz);
        let recon: Vec<f64> = (0..n).map(|i| v.modes[0][i] + v.modes[1][i]).collect();
        let err: f64 = (200..1800).map(|i| (recon[i] - x[i]).powi(2)).sum::<f64>() / 1600.0;
        assert!(err < 0.01, "{err}");
    }

    #[test]
    fn nmf_reconstructs_low_rank_matrix() {
        let w = Mat::from_rows(&[vec![1.0, 0.0], vec![0.5, 0.5], vec![0.0, 1.0], vec![0.2, 0.8]]);
        let h = Mat::from_rows(&[vec![1.0, 2.0, 0.0, 1.0, 3.0], vec![0.0, 1.0, 2.0, 1.0, 0.5]]);
        let v = w.matmul(&h).unwrap();
        let r = nmf(&v, 2, 2000, 1e-10, 3).unwrap();
        assert!(r.error < 1e-3, "{}", r.error);
        let eemd_res = eemd(&(0..300).map(|i| (i as f64 * 0.2).sin() + (i as f64 * 0.02).sin()).collect::<Vec<_>>(), 0.1, 4, 4, 1).unwrap();
        assert!(!eemd_res.imfs.is_empty());
    }
}
