//! Coupling measures between two signals (X15): correlation with lag, phase locking value,
//! phase lag index, phase-amplitude coupling (modulation index), mutual information, transfer
//! entropy and bivariate Granger causality.

use crate::linalg::{Mat, dot, lstsq};
use crate::stats::f_cdf;
use crate::transforms::analytic_signal;
use crate::{DspError, DspResult};
use serde::{Deserialize, Serialize};
use std::f64::consts::PI;

/// Pearson correlation at every lag in `-max_lag..=max_lag` (positive lag = y lags x).
/// Returns `(lags, r)` and the lag of maximum |r|.
pub fn lagged_correlation(x: &[f64], y: &[f64], max_lag: usize) -> DspResult<(Vec<i64>, Vec<f64>, i64)> {
    let n = x.len().min(y.len());
    if n < max_lag + 3 {
        return Err(DspError::TooShort { needed: max_lag + 3, got: n });
    }
    // every product comes from one convolution, every mean and variance from running sums
    let centred = |v: &[f64]| {
        let m = crate::stats::mean(&v[..n]);
        v[..n].iter().map(|a| a - m).collect::<Vec<f64>>()
    };
    let (x, y) = (centred(x), centred(y));
    let running = |v: &[f64], f: fn(f64) -> f64| {
        let mut sums = Vec::with_capacity(n + 1);
        let mut total = 0.0;
        sums.push(0.0);
        for a in v {
            total += f(*a);
            sums.push(total);
        }
        sums
    };
    let (sx, sy) = (running(&x, |a| a), running(&y, |a| a));
    let (sxx, syy) = (running(&x, |a| a * a), running(&y, |a| a * a));
    let backwards: Vec<f64> = x.iter().rev().copied().collect();
    let products = crate::transforms::convolve(&y, &backwards);
    let mut lags = Vec::with_capacity(2 * max_lag + 1);
    let mut r = Vec::with_capacity(2 * max_lag + 1);
    for lag in -(max_lag as i64)..=(max_lag as i64) {
        let l = lag.unsigned_abs() as usize;
        let m = (n - l) as f64;
        // the parts of x and y that lie on each other
        let ((xa, xb), (ya, yb)) = if lag >= 0 { ((0, n - l), (l, n)) } else { ((l, n), (0, n - l)) };
        let part = |sums: &[f64], a: usize, b: usize| sums[b] - sums[a];
        let (mx, my) = (part(&sx, xa, xb) / m, part(&sy, ya, yb) / m);
        let vx = (part(&sxx, xa, xb) - m * mx * mx).max(0.0);
        let vy = (part(&syy, ya, yb) - m * my * my).max(0.0);
        let cross = products[(n as i64 - 1 + lag) as usize] - m * mx * my;
        lags.push(lag);
        // a constant part has no correlation with anything
        let size = (vx * vy).sqrt();
        r.push(if size > 1e-12 * (sxx[n] * syy[n]).sqrt() { (cross / size).clamp(-1.0, 1.0) } else { f64::NAN });
    }
    let best = (0..r.len()).filter(|i| r[*i].is_finite()).max_by(|a, b| r[*a].abs().total_cmp(&r[*b].abs())).map(|i| lags[i]).unwrap_or(0);
    Ok((lags, r, best))
}

/// Instantaneous phases via the analytic signal (the input must be narrow-band, rule GEN-009).
pub fn phases(x: &[f64]) -> Vec<f64> {
    analytic_signal(x).iter().map(|c| c.im.atan2(c.re)).collect()
}

/// The phase of a narrow-band signal as points on a circle. Many channels are compared in pairs, and
/// each needs this only once.
pub struct Turning {
    cos: Vec<f64>,
    sin: Vec<f64>,
}

impl Turning {
    pub fn new(x: &[f64]) -> Turning {
        let (cos, sin) = analytic_signal(x)
            .iter()
            .map(|c| {
                let size = c.norm();
                if size > 0.0 { (c.re / size, c.im / size) } else { (1.0, 0.0) }
            })
            .unzip();
        Turning { cos, sin }
    }

    /// Phase locking value `|mean(exp(i(φx − φy)))|`.
    pub fn locking(&self, other: &Turning) -> f64 {
        let n = self.cos.len().min(other.cos.len());
        if n == 0 {
            return f64::NAN;
        }
        let re = dot(&self.cos, &other.cos) + dot(&self.sin, &other.sin);
        let im = dot(&self.sin, &other.cos) - dot(&self.cos, &other.sin);
        re.hypot(im) / n as f64
    }

    /// Phase lag index `|mean(sign(sin(φx − φy)))|` (Stam 2007), insensitive to zero-lag mixing.
    pub fn lag_index(&self, other: &Turning) -> f64 {
        let n = self.cos.len().min(other.cos.len());
        if n == 0 {
            return f64::NAN;
        }
        let ahead: f64 = (0..n).map(|i| (self.sin[i] * other.cos[i] - self.cos[i] * other.sin[i]).signum()).sum();
        (ahead / n as f64).abs()
    }
}

/// Phase locking value `|mean(exp(i(φx − φy)))|`.
pub fn phase_locking_value(x: &[f64], y: &[f64]) -> f64 {
    Turning::new(x).locking(&Turning::new(y))
}

/// Phase lag index `|mean(sign(sin(φx − φy)))|` (Stam 2007), insensitive to zero-lag mixing.
pub fn phase_lag_index(x: &[f64], y: &[f64]) -> f64 {
    Turning::new(x).lag_index(&Turning::new(y))
}

/// Phase-amplitude coupling by the modulation index of Tort et al. 2010: the phase of
/// `slow` (narrow-band) binned into `n_bins`, the mean amplitude envelope of `fast` per bin, and
/// the KL divergence of that distribution from uniform divided by `ln(n_bins)`.
pub fn modulation_index(slow: &[f64], fast: &[f64], n_bins: usize) -> DspResult<(f64, Vec<f64>)> {
    let n = slow.len().min(fast.len());
    let n_bins = n_bins.max(4);
    if n < 10 * n_bins {
        return Err(DspError::TooShort { needed: 10 * n_bins, got: n });
    }
    let ph = phases(&slow[..n]);
    let amp: Vec<f64> = analytic_signal(&fast[..n]).iter().map(|c| c.norm()).collect();
    let mut sums = vec![0.0; n_bins];
    let mut counts = vec![0usize; n_bins];
    for i in 0..n {
        let b = (((ph[i] + PI) / (2.0 * PI)) * n_bins as f64).floor() as usize;
        let b = b.min(n_bins - 1);
        sums[b] += amp[i];
        counts[b] += 1;
    }
    let means: Vec<f64> = (0..n_bins).map(|b| if counts[b] > 0 { sums[b] / counts[b] as f64 } else { 0.0 }).collect();
    let total: f64 = means.iter().sum::<f64>().max(1e-300);
    let p: Vec<f64> = means.iter().map(|m| m / total).collect();
    let entropy: f64 = -p.iter().filter(|v| **v > 0.0).map(|v| v * v.ln()).sum::<f64>();
    let mi = ((n_bins as f64).ln() - entropy) / (n_bins as f64).ln();
    Ok((mi, means))
}

fn bin_index(v: f64, lo: f64, hi: f64, bins: usize) -> usize {
    if hi <= lo {
        return 0;
    }
    (((v - lo) / (hi - lo) * bins as f64).floor() as usize).min(bins - 1)
}

/// Mutual information in bits from a 2-D histogram with `bins` × `bins` cells.
pub fn mutual_information(x: &[f64], y: &[f64], bins: usize) -> f64 {
    let n = x.len().min(y.len());
    let bins = bins.max(2);
    if n == 0 {
        return f64::NAN;
    }
    let (xl, xh) = (crate::stats::min(&x[..n]), crate::stats::max(&x[..n]));
    let (yl, yh) = (crate::stats::min(&y[..n]), crate::stats::max(&y[..n]));
    let mut joint = vec![0.0; bins * bins];
    for i in 0..n {
        joint[bin_index(x[i], xl, xh, bins) * bins + bin_index(y[i], yl, yh, bins)] += 1.0;
    }
    let total = n as f64;
    let px: Vec<f64> = (0..bins).map(|a| (0..bins).map(|b| joint[a * bins + b]).sum::<f64>() / total).collect();
    let py: Vec<f64> = (0..bins).map(|b| (0..bins).map(|a| joint[a * bins + b]).sum::<f64>() / total).collect();
    let mut mi = 0.0;
    for a in 0..bins {
        for b in 0..bins {
            let pxy = joint[a * bins + b] / total;
            if pxy > 0.0 {
                mi += pxy * (pxy / (px[a] * py[b])).log2();
            }
        }
    }
    mi
}

/// Transfer entropy from `source` to `target` in bits (Schreiber 2000) with history length 1 and
/// `bins` amplitude bins: `TE = Σ p(t+1, t, s) log p(t+1 | t, s) / p(t+1 | t)`.
pub fn transfer_entropy(source: &[f64], target: &[f64], bins: usize, lag: usize) -> f64 {
    let n = source.len().min(target.len());
    let bins = bins.max(2);
    let lag = lag.max(1);
    if n <= lag + 1 {
        return f64::NAN;
    }
    let (sl, sh) = (crate::stats::min(&source[..n]), crate::stats::max(&source[..n]));
    let (tl, th) = (crate::stats::min(&target[..n]), crate::stats::max(&target[..n]));
    let b3 = bins * bins * bins;
    let mut c3 = vec![0.0f64; b3]; // (t_next, t_now, s_now)
    let mut c_tt = vec![0.0f64; bins * bins]; // (t_next, t_now)
    let mut c_ts = vec![0.0f64; bins * bins]; // (t_now, s_now)
    let mut c_t = vec![0.0f64; bins];
    let mut total = 0.0f64;
    for i in lag..n - 1 {
        let tn = bin_index(target[i + 1], tl, th, bins);
        let tc = bin_index(target[i], tl, th, bins);
        let sc = bin_index(source[i + 1 - lag], sl, sh, bins);
        c3[(tn * bins + tc) * bins + sc] += 1.0;
        c_tt[tn * bins + tc] += 1.0;
        c_ts[tc * bins + sc] += 1.0;
        c_t[tc] += 1.0;
        total += 1.0;
    }
    let mut te = 0.0f64;
    for tn in 0..bins {
        for tc in 0..bins {
            for sc in 0..bins {
                let p3 = c3[(tn * bins + tc) * bins + sc];
                if p3 > 0.0 {
                    let num = p3 / c_ts[tc * bins + sc];
                    let den = c_tt[tn * bins + tc] / c_t[tc];
                    te += p3 / total * (num / den).log2();
                }
            }
        }
    }
    te
}

#[derive(Debug, Clone, PartialEq, Serialize, Deserialize, Default)]
pub struct Granger {
    /// F statistic for "x Granger-causes y".
    pub f_x_to_y: f64,
    pub p_x_to_y: f64,
    pub f_y_to_x: f64,
    pub p_y_to_x: f64,
    pub order: usize,
    /// log(var_restricted / var_full), the Geweke-style causality strength.
    pub strength_x_to_y: f64,
    pub strength_y_to_x: f64,
}

fn ar_residual_variance(target: &[f64], regressors: &[&[f64]], order: usize) -> DspResult<f64> {
    let n = target.len();
    let rows = n - order;
    let cols = 1 + order * regressors.len();
    let mut a = Mat::zeros(rows, cols);
    let mut b = vec![0.0; rows];
    for i in 0..rows {
        let t = i + order;
        a.set(i, 0, 1.0);
        for (r, reg) in regressors.iter().enumerate() {
            for k in 1..=order {
                a.set(i, 1 + r * order + (k - 1), reg[t - k]);
            }
        }
        b[i] = target[t];
    }
    let coef = lstsq(&a, &b)?;
    let mut sse = 0.0;
    for i in 0..rows {
        let pred: f64 = a.row(i).iter().zip(&coef).map(|(x, c)| x * c).sum();
        sse += (b[i] - pred).powi(2);
    }
    Ok(sse / rows as f64)
}

/// Bivariate Granger causality with VAR order `order` (F-test of the restricted vs full model).
/// Both signals should be stationary; filtering before this test distorts it (rule GEN-012).
pub fn granger(x: &[f64], y: &[f64], order: usize) -> DspResult<Granger> {
    let n = x.len().min(y.len());
    let order = order.max(1);
    if n < 10 * order + 10 {
        return Err(DspError::TooShort { needed: 10 * order + 10, got: n });
    }
    if x[..n] == y[..n] {
        return Err(DspError::InvalidArgument("both signals are the same; a signal cannot be the cause of itself".into()));
    }
    // the unit of a signal must not matter: both are brought to the same size first
    let same_size = |v: &[f64]| {
        let sd = crate::stats::std(v, 0).max(1e-300);
        v.iter().map(|x| x / sd).collect::<Vec<f64>>()
    };
    let (x, y) = (&same_size(&x[..n])[..], &same_size(&y[..n])[..]);
    let rows = (n - order) as f64;
    let var_y_r = ar_residual_variance(y, &[y], order)?;
    let var_y_f = ar_residual_variance(y, &[y, x], order)?;
    let var_x_r = ar_residual_variance(x, &[x], order)?;
    let var_x_f = ar_residual_variance(x, &[x, y], order)?;
    let df2 = rows - (2 * order + 1) as f64;
    let f_xy = ((var_y_r - var_y_f) / order as f64) / (var_y_f / df2).max(1e-300);
    let f_yx = ((var_x_r - var_x_f) / order as f64) / (var_x_f / df2).max(1e-300);
    Ok(Granger {
        f_x_to_y: f_xy,
        p_x_to_y: 1.0 - f_cdf(f_xy.max(0.0), order as f64, df2),
        f_y_to_x: f_yx,
        p_y_to_x: 1.0 - f_cdf(f_yx.max(0.0), order as f64, df2),
        order,
        strength_x_to_y: (var_y_r / var_y_f.max(1e-300)).ln().max(0.0),
        strength_y_to_x: (var_x_r / var_x_f.max(1e-300)).ln().max(0.0),
    })
}

#[cfg(test)]
mod tests {
    use super::*;

    fn lcg(seed: &mut u64) -> f64 {
        *seed = seed.wrapping_mul(6364136223846793005).wrapping_add(1442695040888963407);
        (*seed >> 11) as f64 / (1u64 << 53) as f64 - 0.5
    }

    #[test]
    fn lag_and_plv() {
        let n = 2000;
        let x: Vec<f64> = (0..n).map(|i| (2.0 * PI * i as f64 / 100.0).sin()).collect();
        let y: Vec<f64> = (0..n).map(|i| (2.0 * PI * (i as f64 - 7.0) / 100.0).sin()).collect();
        let (_, _, best) = lagged_correlation(&x, &y, 20).unwrap();
        assert_eq!(best, 7);
        assert!((phase_locking_value(&x, &y) - 1.0).abs() < 1e-3);
        let mut seed = 2u64;
        let z: Vec<f64> = (0..n).map(|_| lcg(&mut seed)).collect();
        assert!(phase_locking_value(&x, &z) < 0.2);
    }

    #[test]
    fn modulation_index_detects_coupling() {
        let fs = 500.0;
        let n = 20000;
        let slow: Vec<f64> = (0..n).map(|i| (2.0 * PI * 6.0 * i as f64 / fs).sin()).collect();
        // fast amplitude modulated by the slow phase
        let fast: Vec<f64> = (0..n).map(|i| (1.0 + 0.8 * slow[i]) * (2.0 * PI * 60.0 * i as f64 / fs).sin()).collect();
        let (mi, _) = modulation_index(&slow, &fast, 18).unwrap();
        let uncoupled: Vec<f64> = (0..n).map(|i| (2.0 * PI * 60.0 * i as f64 / fs).sin()).collect();
        let (mi0, _) = modulation_index(&slow, &uncoupled, 18).unwrap();
        assert!(mi > 0.02 && mi0 < 0.002, "{mi} {mi0}");
    }

    #[test]
    fn granger_direction() {
        let n = 3000;
        let mut seed = 4u64;
        let mut x = vec![0.0; n];
        let mut y = vec![0.0; n];
        for i in 2..n {
            x[i] = 0.5 * x[i - 1] + lcg(&mut seed);
            y[i] = 0.3 * y[i - 1] + 0.8 * x[i - 1] + lcg(&mut seed);
        }
        let g = granger(&x, &y, 2).unwrap();
        assert!(g.p_x_to_y < 1e-6, "{g:?}");
        assert!(g.p_y_to_x > 0.01, "{g:?}");
        let te_xy = transfer_entropy(&x, &y, 6, 1);
        let te_yx = transfer_entropy(&y, &x, 6, 1);
        assert!(te_xy > te_yx, "{te_xy} {te_yx}");
        let mi = mutual_information(&x, &x, 8);
        assert!(mi > 1.5);
    }

    #[test]
    fn every_lag_is_a_plain_correlation() {
        let x: Vec<f64> = (0..700).map(|i| (0.07 * i as f64).sin() + 0.3 * ((i * 7919) % 101) as f64 / 101.0 + 5.0).collect();
        let y: Vec<f64> = (0..700).map(|i| (0.07 * (i as f64 - 9.0)).sin() + 0.2 * ((i * 104729) % 97) as f64 / 97.0 - 3.0).collect();
        let (lags, r, best) = lagged_correlation(&x, &y, 40).unwrap();
        assert_eq!((lags.len(), best), (81, 9));
        for (lag, r) in lags.iter().zip(&r) {
            let l = lag.unsigned_abs() as usize;
            let direct = if *lag >= 0 { crate::stats::pearson(&x[..700 - l], &y[l..]).r } else { crate::stats::pearson(&x[l..], &y[..700 - l]).r };
            assert!((r - direct).abs() < 1e-10, "lag {lag}: {r} {direct}");
        }
    }
}
