//! Smoothing: moving average, moving median (SciPy `medfilt`), Savitzky–Golay and Gaussian.

use crate::ByValue;
use crate::{DspError, DspResult};

/// Centred moving average with the window truncated at the edges (same length as the input).
pub fn moving_average(x: &[f64], window: usize) -> Vec<f64> {
    let n = x.len();
    if n == 0 || window <= 1 {
        return x.to_vec();
    }
    let half_left = (window - 1) / 2;
    let half_right = window / 2;
    let mut prefix = vec![0.0; n + 1];
    for i in 0..n {
        prefix[i + 1] = prefix[i] + x[i];
    }
    (0..n)
        .map(|i| {
            let a = i.saturating_sub(half_left);
            let b = (i + half_right + 1).min(n);
            (prefix[b] - prefix[a]) / (b - a) as f64
        })
        .collect()
}

/// Causal moving average (the integration window of Pan–Tompkins), same length as the input.
pub fn moving_average_causal(x: &[f64], window: usize) -> Vec<f64> {
    let n = x.len();
    let w = window.max(1);
    let mut out = Vec::with_capacity(n);
    let mut acc = 0.0;
    for i in 0..n {
        acc += x[i];
        if i >= w {
            acc -= x[i - w];
        }
        out.push(acc / w as f64);
    }
    out
}

fn median_of(buf: &mut [f64]) -> f64 {
    buf.sort_by(|a, b| a.by_value(b));
    let n = buf.len();
    if n % 2 == 1 { buf[n / 2] } else { 0.5 * (buf[n / 2 - 1] + buf[n / 2]) }
}

/// Median filter with zero padding at the edges (SciPy `medfilt`, odd `kernel_size`).
pub fn medfilt(x: &[f64], kernel_size: usize) -> DspResult<Vec<f64>> {
    if kernel_size % 2 == 0 || kernel_size == 0 {
        return Err(DspError::InvalidArgument("kernel size must be odd".into()));
    }
    let n = x.len();
    let half = kernel_size / 2;
    let mut buf = vec![0.0; kernel_size];
    Ok((0..n)
        .map(|i| {
            for (k, slot) in buf.iter_mut().enumerate() {
                let j = i as i64 + k as i64 - half as i64;
                *slot = if j < 0 || j >= n as i64 { 0.0 } else { x[j as usize] };
            }
            median_of(&mut buf)
        })
        .collect())
}

/// Moving median with the window truncated at the edges (no zero padding), for baseline estimates.
pub fn moving_median(x: &[f64], window: usize) -> Vec<f64> {
    let n = x.len();
    if n == 0 || window <= 1 {
        return x.to_vec();
    }
    let half = window / 2;
    // sliding sorted window: one binary-search insert and one removal per sample instead of a
    // fresh selection of every window (the window is truncated at both ends of the signal, as
    // before)
    let key = |v: f64| if v.is_nan() { f64::INFINITY } else { v };
    let mut sorted: Vec<f64> = Vec::with_capacity(window + 1);
    let mut a = 0usize;
    let mut b = 0usize;
    let mut out = Vec::with_capacity(n);
    for i in 0..n {
        let na = i.saturating_sub(half);
        let nb = (i + half + 1).min(n);
        while b < nb {
            let v = key(x[b]);
            let pos = sorted.partition_point(|s| *s < v);
            sorted.insert(pos, v);
            b += 1;
        }
        while a < na {
            let v = key(x[a]);
            let pos = sorted.partition_point(|s| *s < v);
            sorted.remove(pos);
            a += 1;
        }
        let m = sorted.len();
        out.push(if m % 2 == 1 { sorted[m / 2] } else { 0.5 * (sorted[m / 2 - 1] + sorted[m / 2]) });
    }
    out
}

/// Solve a small symmetric positive-definite system by Gaussian elimination with partial pivoting.
fn solve(mut a: Vec<Vec<f64>>, mut b: Vec<f64>) -> Vec<f64> {
    let n = b.len();
    for col in 0..n {
        let mut piv = col;
        for r in col + 1..n {
            if a[r][col].abs() > a[piv][col].abs() {
                piv = r;
            }
        }
        a.swap(col, piv);
        b.swap(col, piv);
        let d = a[col][col];
        if d == 0.0 {
            continue;
        }
        for r in col + 1..n {
            let f = a[r][col] / d;
            if f != 0.0 {
                for k in col..n {
                    a[r][k] -= f * a[col][k];
                }
                b[r] -= f * b[col];
            }
        }
    }
    let mut x = vec![0.0; n];
    for r in (0..n).rev() {
        let mut s = b[r];
        for k in r + 1..n {
            s -= a[r][k] * x[k];
        }
        x[r] = if a[r][r] != 0.0 { s / a[r][r] } else { 0.0 };
    }
    x
}

/// Least-squares polynomial fit `y ≈ Σ c_j t^j` (coefficients in ascending power order).
pub fn polyfit(t: &[f64], y: &[f64], degree: usize) -> Vec<f64> {
    let m = degree + 1;
    let mut ata = vec![vec![0.0; m]; m];
    let mut aty = vec![0.0; m];
    for (&ti, &yi) in t.iter().zip(y) {
        let mut powers = vec![1.0; m];
        for j in 1..m {
            powers[j] = powers[j - 1] * ti;
        }
        for j in 0..m {
            aty[j] += powers[j] * yi;
            for k in 0..m {
                ata[j][k] += powers[j] * powers[k];
            }
        }
    }
    solve(ata, aty)
}

pub fn polyval(coeffs: &[f64], t: f64) -> f64 {
    coeffs.iter().rev().fold(0.0, |acc, c| acc * t + c)
}

/// Savitzky–Golay convolution coefficients for smoothing (`deriv = 0`), SciPy `savgol_coeffs`.
pub fn savgol_coeffs(window_length: usize, polyorder: usize) -> DspResult<Vec<f64>> {
    if window_length % 2 == 0 || window_length == 0 {
        return Err(DspError::InvalidArgument("window length must be odd".into()));
    }
    if polyorder >= window_length {
        return Err(DspError::InvalidArgument("polyorder must be less than window length".into()));
    }
    let half = (window_length / 2) as f64;
    let t: Vec<f64> = (0..window_length).map(|i| i as f64 - half).collect();
    // The smoothing coefficient for sample i is the weight of y_i in the fitted value at t = 0:
    // c_i = e_0^T (A^T A)^{-1} A^T e_i.
    let m = polyorder + 1;
    let mut ata = vec![vec![0.0; m]; m];
    for &ti in &t {
        let mut powers = vec![1.0; m];
        for j in 1..m {
            powers[j] = powers[j - 1] * ti;
        }
        for j in 0..m {
            for k in 0..m {
                ata[j][k] += powers[j] * powers[k];
            }
        }
    }
    let mut e0 = vec![0.0; m];
    e0[0] = 1.0;
    let row = solve(ata, e0); // (A^T A)^{-1} e_0
    Ok(t.iter()
        .map(|&ti| {
            let mut p = 1.0;
            let mut acc = 0.0;
            for r in &row {
                acc += r * p;
                p *= ti;
            }
            acc
        })
        .collect())
}

/// Savitzky–Golay smoothing with polynomial-fitted edges (SciPy `savgol_filter(..., mode='interp')`).
pub fn savgol_filter(x: &[f64], window_length: usize, polyorder: usize) -> DspResult<Vec<f64>> {
    let c = savgol_coeffs(window_length, polyorder)?;
    let n = x.len();
    if n < window_length {
        return Err(DspError::TooShort { needed: window_length, got: n });
    }
    let half = window_length / 2;
    let mut y = vec![0.0; n];
    for i in half..n - half {
        let mut acc = 0.0;
        for (k, ck) in c.iter().enumerate() {
            acc += ck * x[i + k - half];
        }
        y[i] = acc;
    }
    // edges: fit a polynomial to the first/last window and evaluate it
    let t: Vec<f64> = (0..window_length).map(|i| i as f64).collect();
    let head = polyfit(&t, &x[..window_length], polyorder);
    for i in 0..half {
        y[i] = polyval(&head, i as f64);
    }
    let tail = polyfit(&t, &x[n - window_length..], polyorder);
    for i in 0..half {
        y[n - half + i] = polyval(&tail, (half + 1 + i) as f64);
    }
    Ok(y)
}

/// Gaussian smoothing (SciPy `ndimage.gaussian_filter1d(sigma, truncate=4, mode='reflect')`).
pub fn gaussian_filter1d(x: &[f64], sigma: f64) -> Vec<f64> {
    let n = x.len();
    if n == 0 || sigma <= 0.0 {
        return x.to_vec();
    }
    let radius = (4.0 * sigma + 0.5) as usize;
    let mut w: Vec<f64> = (0..=2 * radius)
        .map(|i| {
            let d = i as f64 - radius as f64;
            (-0.5 * d * d / (sigma * sigma)).exp()
        })
        .collect();
    let s: f64 = w.iter().sum();
    for v in w.iter_mut() {
        *v /= s;
    }
    let reflect = |j: i64| -> f64 {
        // mode 'reflect': (d c b a | a b c d | d c b a)
        let len = n as i64;
        let mut k = j;
        loop {
            if k < 0 {
                k = -k - 1;
            } else if k >= len {
                k = 2 * len - k - 1;
            } else {
                break;
            }
        }
        x[k as usize]
    };
    (0..n)
        .map(|i| {
            let mut acc = 0.0;
            for (k, wk) in w.iter().enumerate() {
                acc += wk * reflect(i as i64 + k as i64 - radius as i64);
            }
            acc
        })
        .collect()
}

/// Exponentially weighted moving average with smoothing factor `alpha` in (0, 1].
pub fn ewma(x: &[f64], alpha: f64) -> Vec<f64> {
    let a = alpha.clamp(1e-6, 1.0);
    let mut out = Vec::with_capacity(x.len());
    let mut s = x.first().copied().unwrap_or(0.0);
    for &v in x {
        s = a * v + (1.0 - a) * s;
        out.push(s);
    }
    out
}

/// Hampel outlier filter: samples farther than `n_sigma` × 1.4826·MAD from the local median in a
/// window of `2·half + 1` samples are replaced by that median. Returns the filtered signal and
/// the indices that were replaced.
pub fn hampel(x: &[f64], half: usize, n_sigma: f64) -> (Vec<f64>, Vec<usize>) {
    let n = x.len();
    let mut out = x.to_vec();
    let mut replaced = Vec::new();
    // one window that stays sorted while it moves
    let mut w: Vec<f64> = Vec::with_capacity(2 * half + 2);
    let (mut a, mut b) = (0, 0);
    for i in 0..n {
        while b < (i + half + 1).min(n) {
            w.insert(w.partition_point(|v| *v < x[b]), x[b]);
            b += 1;
        }
        while a < i.saturating_sub(half) {
            w.remove(w.partition_point(|v| *v < x[a]));
            a += 1;
        }
        let med = w[w.len() / 2];
        // the deviations grow from the median outwards on both sides: walk until half of them are passed
        let (mut left, mut right) = (w.len() / 2, w.len() / 2);
        let mut dev = 0.0;
        for _ in 0..=w.len() / 2 {
            let below = if left > 0 { med - w[left - 1] } else { f64::INFINITY };
            let above = if right < w.len() { w[right] - med } else { f64::INFINITY };
            if below < above {
                dev = below;
                left -= 1;
            } else {
                dev = above;
                right += 1;
            }
        }
        let mad = 1.4826 * dev;
        if (x[i] - med).abs() > n_sigma * mad.max(1e-12) {
            out[i] = med;
            replaced.push(i);
        }
    }
    (out, replaced)
}

/// Locally weighted regression (LOWESS, Cleveland 1979) with a tricube kernel over a fraction
/// `frac` of the points and `iterations` robustness steps. Returns the smoothed values at `x`.
pub fn lowess(x: &[f64], y: &[f64], frac: f64, iterations: usize) -> Vec<f64> {
    let n = x.len().min(y.len());
    if n < 3 {
        return y[..n].to_vec();
    }
    let r = ((frac.clamp(0.01, 1.0) * n as f64).ceil() as usize).max(2).min(n);
    let mut yest = vec![0.0; n];
    let mut delta = vec![1.0; n];
    // along a rising axis the nearest neighbours stand next to each other: a window that moves on
    let rising = x[..n].windows(2).all(|w| w[0] <= w[1]);
    for _ in 0..iterations.max(1) {
        let mut a = 0;
        for i in 0..n {
            // distance to the r-th nearest neighbour, and where the neighbours are
            let (h, near) = if rising {
                while a + r < n && x[a + r] - x[i] < x[i] - x[a] {
                    a += 1;
                }
                let h = (x[i] - x[a]).max(x[a + r - 1] - x[i]);
                (h.max(1e-12), a..a + r)
            } else {
                let mut d: Vec<f64> = (0..n).map(|j| (x[j] - x[i]).abs()).collect();
                d.sort_unstable_by(f64::total_cmp);
                (d[r - 1].max(1e-12), 0..n)
            };
            let mut s_w = 0.0;
            let mut s_wx = 0.0;
            let mut s_wy = 0.0;
            let mut s_wxx = 0.0;
            let mut s_wxy = 0.0;
            for j in near {
                let u = ((x[j] - x[i]) / h).abs();
                if u >= 1.0 {
                    continue;
                }
                let w = (1.0 - u * u * u).powi(3) * delta[j];
                s_w += w;
                s_wx += w * x[j];
                s_wy += w * y[j];
                s_wxx += w * x[j] * x[j];
                s_wxy += w * x[j] * y[j];
            }
            let det = s_w * s_wxx - s_wx * s_wx;
            yest[i] = if det.abs() > 1e-300 {
                let b = (s_w * s_wxy - s_wx * s_wy) / det;
                let a = (s_wy - b * s_wx) / s_w;
                a + b * x[i]
            } else if s_w > 0.0 {
                s_wy / s_w
            } else {
                y[i]
            };
        }
        // robustness weights from the residuals
        let mut res: Vec<f64> = (0..n).map(|i| (y[i] - yest[i]).abs()).collect();
        let mut sorted = res.clone();
        sorted.sort_by(|a, b| a.total_cmp(b));
        let s = sorted[n / 2].max(1e-12);
        for i in 0..n {
            let u = res[i] / (6.0 * s);
            delta[i] = if u >= 1.0 { 0.0 } else { (1.0 - u * u).powi(2) };
        }
        res.clear();
    }
    yest
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn moving_average_constant_signal() {
        let y = moving_average(&[2.0; 10], 5);
        assert!(y.iter().all(|v| (v - 2.0).abs() < 1e-12));
    }

    #[test]
    fn medfilt_zero_pads() {
        let y = medfilt(&[5.0, 5.0, 5.0], 3).unwrap();
        assert_eq!(y, vec![5.0, 5.0, 5.0]);
        let y = medfilt(&[1.0, 9.0, 1.0, 1.0], 3).unwrap();
        assert_eq!(y, vec![1.0, 1.0, 1.0, 1.0]);
    }

    #[test]
    fn savgol_reproduces_polynomials() {
        let x: Vec<f64> = (0..50).map(|i| 0.5 * (i as f64).powi(2) - 3.0 * i as f64 + 1.0).collect();
        let y = savgol_filter(&x, 11, 2).unwrap();
        for (a, b) in x.iter().zip(&y) {
            assert!((a - b).abs() < 1e-8, "{a} vs {b}");
        }
        let c = savgol_coeffs(5, 2).unwrap();
        let expect = [-3.0 / 35.0, 12.0 / 35.0, 17.0 / 35.0, 12.0 / 35.0, -3.0 / 35.0];
        for (a, b) in c.iter().zip(expect.iter()) {
            assert!((a - b).abs() < 1e-12);
        }
    }

    #[test]
    fn gaussian_preserves_constant() {
        let y = gaussian_filter1d(&[3.0; 20], 2.0);
        assert!(y.iter().all(|v| (v - 3.0).abs() < 1e-12));
    }

    #[test]
    fn moving_windows_give_what_sorting_every_window_gives() {
        let x: Vec<f64> = (0..400).map(|i| (0.1 * i as f64).sin() + if i % 37 == 0 { 8.0 } else { 0.1 * ((i * 7919) % 11) as f64 }).collect();
        for half in [1, 4, 25] {
            let (cleaned, replaced) = hampel(&x, half, 3.0);
            for i in 0..x.len() {
                let mut w = x[i.saturating_sub(half)..(i + half + 1).min(x.len())].to_vec();
                w.sort_by(f64::total_cmp);
                let med = w[w.len() / 2];
                let mut dev: Vec<f64> = w.iter().map(|v| (v - med).abs()).collect();
                dev.sort_by(f64::total_cmp);
                let out = (x[i] - med).abs() > 3.0 * (1.4826 * dev[dev.len() / 2]).max(1e-12);
                assert_eq!((cleaned[i], replaced.contains(&i)), (if out { med } else { x[i] }, out), "{half}: {i}");
            }
        }
        // the short way along a rising axis and the long way for a shuffled one
        let t: Vec<f64> = (0..160).map(|i| i as f64 + 0.3 * ((i * 31) % 7) as f64 / 7.0).collect();
        let y: Vec<f64> = t.iter().enumerate().map(|(i, v)| (0.05 * v).sin() + 0.2 * ((i * 7919) % 11) as f64 / 11.0).collect();
        let rising = lowess(&t, &y, 0.3, 3);
        let order: Vec<usize> = (0..160).map(|i| (i * 57) % 160).collect();
        let shuffled = lowess(&order.iter().map(|i| t[*i]).collect::<Vec<_>>(), &order.iter().map(|i| y[*i]).collect::<Vec<_>>(), 0.3, 3);
        for (k, i) in order.iter().enumerate() {
            assert!((shuffled[k] - rising[*i]).abs() < 1e-9);
        }
    }
}
