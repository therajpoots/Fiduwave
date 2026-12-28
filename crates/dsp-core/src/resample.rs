//! Resampling: rational-rate polyphase resampling with an anti-aliasing FIR
//! (SciPy `resample_poly` with its default Kaiser(5.0) window) and
//! irregular-to-regular gridding by interpolation.

use crate::fir::{Window, firwin};
use crate::iir::FilterKind;
use crate::interp::{Interpolation, interpolate};
use crate::{DspError, DspResult};

fn gcd(a: usize, b: usize) -> usize {
    if b == 0 { a } else { gcd(b, a % b) }
}

fn output_len(len_h: usize, in_len: usize, up: usize, down: usize) -> usize {
    ((in_len - 1) * up + len_h - 1) / down + 1
}

/// Upsample by zero insertion, FIR filter, then decimate (SciPy `upfirdn`).
pub fn upfirdn(h: &[f64], x: &[f64], up: usize, down: usize) -> Vec<f64> {
    if x.is_empty() || h.is_empty() {
        return Vec::new();
    }
    let n_out = output_len(h.len(), x.len(), up, down);
    let mut y = Vec::with_capacity(n_out);
    for j in 0..n_out {
        let n = j * down;
        let mut acc = 0.0;
        // taps k with (n - k) divisible by up and 0 <= (n-k)/up < len(x)
        let mut k = n % up;
        let k_min = if n >= up * (x.len() - 1) { n - up * (x.len() - 1) } else { 0 };
        while k <= n && k < h.len() {
            if k >= k_min {
                let xi = (n - k) / up;
                acc += h[k] * x[xi];
            }
            k += up;
        }
        y.push(acc);
    }
    y
}

/// Resample `x` by the rational factor `up/down` with anti-aliasing (SciPy `resample_poly`, Kaiser β = 5).
pub fn resample_poly(x: &[f64], up: usize, down: usize) -> DspResult<Vec<f64>> {
    if up == 0 || down == 0 {
        return Err(DspError::InvalidArgument("up and down must be positive".into()));
    }
    let g = gcd(up, down);
    let (up, down) = (up / g, down / g);
    if up == 1 && down == 1 {
        return Ok(x.to_vec());
    }
    if x.is_empty() {
        return Ok(Vec::new());
    }
    let n_in = x.len();
    let n_out = {
        let full = n_in * up;
        full / down + usize::from(full % down != 0)
    };
    let max_rate = up.max(down);
    let f_c = 1.0 / max_rate as f64; // relative to Nyquist
    let half_len = 10 * max_rate;
    // firwin with fs = 2 (nyq = 1): cutoff f_c * 1.0
    let mut h = firwin(2 * half_len + 1, FilterKind::Lowpass, &[f_c], Window::Kaiser { beta: 5.0 }, 2.0)?;
    for v in h.iter_mut() {
        *v *= up as f64;
    }
    let n_pre_pad = down - half_len % down;
    let mut n_post_pad = 0;
    let n_pre_remove = (half_len + n_pre_pad) / down;
    while output_len(h.len() + n_pre_pad + n_post_pad, n_in, up, down) < n_out + n_pre_remove {
        n_post_pad += 1;
    }
    let mut hp = vec![0.0; n_pre_pad];
    hp.extend_from_slice(&h);
    hp.extend(std::iter::repeat_n(0.0, n_post_pad));
    let y = upfirdn(&hp, x, up, down);
    let end = (n_pre_remove + n_out).min(y.len());
    Ok(y[n_pre_remove..end].to_vec())
}

/// Resample from `fs_in` to `fs_out` Hz. Rates are converted to a rational factor with
/// a tolerance of 1e-9, which covers every practical device rate.
pub fn resample_to_rate(x: &[f64], fs_in: f64, fs_out: f64) -> DspResult<Vec<f64>> {
    if fs_in <= 0.0 || fs_out <= 0.0 {
        return Err(DspError::InvalidArgument("sampling rates must be positive".into()));
    }
    let (up, down) = rational_ratio(fs_out, fs_in)?;
    resample_poly(x, up, down)
}

/// Smallest integers `up/down ≈ num/den` within 1e-9 (continued fractions), capped at 10 000.
pub fn rational_ratio(num: f64, den: f64) -> DspResult<(usize, usize)> {
    let target = num / den;
    let mut best = (1usize, 1usize);
    let mut best_err = f64::INFINITY;
    let (mut h0, mut h1, mut k0, mut k1) = (0i64, 1i64, 1i64, 0i64);
    let mut xr = target;
    for _ in 0..64 {
        let a = xr.floor();
        let h2 = a as i64 * h1 + h0;
        let k2 = a as i64 * k1 + k0;
        if h2 > 10_000 || k2 > 10_000 {
            break;
        }
        let err = (h2 as f64 / k2 as f64 - target).abs();
        if err < best_err {
            best_err = err;
            best = (h2 as usize, k2 as usize);
        }
        if err < 1e-9 {
            break;
        }
        let frac = xr - a;
        if frac.abs() < 1e-15 {
            break;
        }
        xr = 1.0 / frac;
        h0 = h1;
        h1 = h2;
        k0 = k1;
        k1 = k2;
    }
    if best_err > 1e-6 {
        return Err(DspError::InvalidArgument(format!("cannot express the rate ratio {target} as a small fraction")));
    }
    Ok(best)
}

/// Put irregularly sampled points onto a regular grid at `fs_out` Hz.
pub fn regularise(t_s: &[f64], y: &[f64], fs_out: f64, method: Interpolation) -> DspResult<(Vec<f64>, Vec<f64>)> {
    if t_s.len() != y.len() || t_s.len() < 2 {
        return Err(DspError::TooShort { needed: 2, got: t_s.len() });
    }
    let t0 = t_s[0];
    let t1 = t_s[t_s.len() - 1];
    let n = ((t1 - t0) * fs_out).floor() as usize + 1;
    let grid: Vec<f64> = (0..n).map(|i| t0 + i as f64 / fs_out).collect();
    let v = interpolate(t_s, y, &grid, method)?;
    Ok((grid, v))
}

#[cfg(test)]
mod tests {
    use super::*;
    use std::f64::consts::PI;

    #[test]
    fn ratio_detection() {
        assert_eq!(rational_ratio(250.0, 360.0).unwrap(), (25, 36));
        assert_eq!(rational_ratio(500.0, 250.0).unwrap(), (2, 1));
        assert_eq!(rational_ratio(128.0, 1000.0).unwrap(), (16, 125));
    }

    #[test]
    fn downsampling_keeps_a_slow_sine() {
        let fs = 360.0;
        let x: Vec<f64> = (0..3600).map(|i| (2.0 * PI * 5.0 * i as f64 / fs).sin()).collect();
        let y = resample_to_rate(&x, fs, 250.0).unwrap();
        assert_eq!(y.len(), 2500);
        let mut err: f64 = 0.0;
        for (i, v) in y.iter().enumerate().skip(50).take(2400) {
            let expect = (2.0 * PI * 5.0 * i as f64 / 250.0).sin();
            err = err.max((v - expect).abs());
        }
        assert!(err < 1e-3, "max error {err}");
    }

    #[test]
    fn upfirdn_identity() {
        let x = vec![1.0, 2.0, 3.0];
        let y = upfirdn(&[1.0], &x, 1, 1);
        assert_eq!(y, x);
    }
}
