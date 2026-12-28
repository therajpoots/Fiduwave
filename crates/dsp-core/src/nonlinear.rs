//! Nonlinear and complexity measures: entropies, detrended fluctuation analysis, Hurst exponent,
//! fractal dimensions, Hjorth parameters, Lempel–Ziv complexity, multiscale entropy and basic
//! recurrence quantification.

use crate::ByValue;
use crate::{DspError, DspResult};
use fiduwave_stats_lite::{mean, std_sample};

mod fiduwave_stats_lite {
    pub fn mean(x: &[f64]) -> f64 {
        if x.is_empty() { f64::NAN } else { x.iter().sum::<f64>() / x.len() as f64 }
    }
    pub fn std_sample(x: &[f64]) -> f64 {
        if x.len() < 2 {
            return f64::NAN;
        }
        let m = mean(x);
        (x.iter().map(|v| (v - m) * (v - m)).sum::<f64>() / (x.len() as f64 - 1.0)).sqrt()
    }
}

/// For each of the first `starts` pieces of `m` values: how many others differ from it nowhere by more
/// than `r`. The pieces are sorted by their first value, so that each is held only against those that
/// begin alike: a night of heartbeats takes a second instead of minutes.
fn alike(x: &[f64], m: usize, starts: usize, r: f64) -> Vec<usize> {
    use rayon::prelude::*;
    let mut order: Vec<usize> = (0..starts).collect();
    order.sort_by(|a, b| x[*a].total_cmp(&x[*b]));
    let sorted: Vec<Vec<f64>> = (0..m).map(|k| order.iter().map(|i| x[i + k]).collect()).collect();
    let first = &sorted[0];
    let found: Vec<usize> = (0..starts)
        .into_par_iter()
        .with_min_len(256)
        .map(|a| {
            let from = first.partition_point(|v| *v < first[a] - r);
            let to = first.partition_point(|v| *v <= first[a] + r).max(from);
            (from..to).filter(|&b| b != a && sorted.iter().all(|s| (s[a] - s[b]).abs() <= r)).count()
        })
        .collect();
    let mut out = vec![0; starts];
    for (count, place) in found.into_iter().zip(order) {
        out[place] = count;
    }
    out
}

/// Sample entropy (Richman & Moorman 2000); `r` is absolute.
pub fn sample_entropy(x: &[f64], m: usize, r: f64) -> f64 {
    let n = x.len();
    if m == 0 || n <= m + 1 {
        return f64::NAN;
    }
    // templates of length m and m+1 over the same n-m starting points
    let count = |mm: usize| alike(x, mm, n - m, r).iter().sum::<usize>() as f64;
    let b = count(m);
    let a = count(m + 1);
    if a == 0.0 || b == 0.0 { f64::NAN } else { -(a / b).ln() }
}

/// Approximate entropy (Pincus 1991); `r` is absolute. Every piece counts itself, too.
pub fn approximate_entropy(x: &[f64], m: usize, r: f64) -> f64 {
    let n = x.len();
    if m == 0 || n <= m + 1 {
        return f64::NAN;
    }
    let phi = |mm: usize| -> f64 {
        let starts = n - mm + 1;
        alike(x, mm, starts, r).iter().map(|c| ((c + 1) as f64 / starts as f64).ln()).sum::<f64>() / starts as f64
    };
    phi(m) - phi(m + 1)
}

/// Permutation entropy (Bandt & Pompe 2002), normalised to [0, 1].
pub fn permutation_entropy(x: &[f64], order: usize, delay: usize) -> f64 {
    let n = x.len();
    let order = order.max(2);
    let delay = delay.max(1);
    if n < (order - 1) * delay + 1 {
        return f64::NAN;
    }
    let mut counts: std::collections::HashMap<Vec<u8>, usize> = std::collections::HashMap::new();
    let total = n - (order - 1) * delay;
    for i in 0..total {
        let mut idx: Vec<usize> = (0..order).collect();
        idx.sort_by(|&a, &b| x[i + a * delay].by_value(&x[i + b * delay]));
        *counts.entry(idx.iter().map(|&v| v as u8).collect()).or_insert(0) += 1;
    }
    let mut h = 0.0;
    for &c in counts.values() {
        let p = c as f64 / total as f64;
        h -= p * p.ln();
    }
    let max = ((1..=order).product::<usize>() as f64).ln();
    if max > 0.0 { h / max } else { 0.0 }
}

/// Shannon entropy of a histogram with `bins` bins, normalised to [0, 1].
pub fn shannon_entropy(x: &[f64], bins: usize) -> f64 {
    let bins = bins.max(2);
    let (mn, mx) = x.iter().fold((f64::INFINITY, f64::NEG_INFINITY), |(a, b), &v| (a.min(v), b.max(v)));
    if !(mx > mn) || x.is_empty() {
        return 0.0;
    }
    let mut counts = vec![0usize; bins];
    for &v in x {
        let b = (((v - mn) / (mx - mn)) * bins as f64).floor().clamp(0.0, bins as f64 - 1.0) as usize;
        counts[b] += 1;
    }
    let n = x.len() as f64;
    let h: f64 = counts
        .iter()
        .filter(|&&c| c > 0)
        .map(|&c| {
            let p = c as f64 / n;
            -p * p.ln()
        })
        .sum();
    h / (bins as f64).ln()
}

/// Spectral entropy of a power spectrum (normalised to [0, 1]).
pub fn spectral_entropy(power: &[f64]) -> f64 {
    let total: f64 = power.iter().filter(|p| p.is_finite() && **p > 0.0).sum();
    if total <= 0.0 || power.len() < 2 {
        return f64::NAN;
    }
    let h: f64 = power
        .iter()
        .filter(|p| **p > 0.0)
        .map(|p| {
            let q = p / total;
            -q * q.ln()
        })
        .sum();
    h / (power.len() as f64).ln()
}

/// Detrended fluctuation analysis: returns (α over all scales, α1 for 4–16, α2 for 16–64, scales, F(n)).
pub fn dfa(x: &[f64], min_scale: usize, max_scale: usize) -> DspResult<(f64, f64, f64, Vec<f64>, Vec<f64>)> {
    let n = x.len();
    if n < 64 {
        return Err(DspError::TooShort { needed: 64, got: n });
    }
    let m = mean(x);
    let mut profile = Vec::with_capacity(n);
    let mut acc = 0.0;
    for v in x {
        acc += v - m;
        profile.push(acc);
    }
    let max_scale = max_scale.min(n / 4).max(min_scale + 1);
    let mut scales = Vec::new();
    let mut s = min_scale.max(4) as f64;
    while (s as usize) <= max_scale {
        scales.push(s.round() as usize);
        s *= 1.2;
    }
    scales.dedup();
    let mut fs = Vec::new();
    for &sc in &scales {
        let n_boxes = n / sc;
        let mut sum = 0.0;
        for b in 0..n_boxes {
            let seg = &profile[b * sc..(b + 1) * sc];
            let t: Vec<f64> = (0..sc).map(|i| i as f64).collect();
            let c = crate::smooth::polyfit(&t, seg, 1);
            let rms: f64 = seg.iter().enumerate().map(|(i, v)| (v - (c[0] + c[1] * i as f64)).powi(2)).sum::<f64>() / sc as f64;
            sum += rms;
        }
        fs.push((sum / n_boxes.max(1) as f64).sqrt());
    }
    let fit = |lo: usize, hi: usize| -> f64 {
        let pts: Vec<(f64, f64)> =
            scales.iter().zip(&fs).filter(|(s, f)| **s >= lo && **s <= hi && **f > 0.0).map(|(s, f)| ((*s as f64).ln(), f.ln())).collect();
        if pts.len() < 2 {
            return f64::NAN;
        }
        let xs: Vec<f64> = pts.iter().map(|p| p.0).collect();
        let ys: Vec<f64> = pts.iter().map(|p| p.1).collect();
        crate::smooth::polyfit(&xs, &ys, 1)[1]
    };
    let alpha = fit(0, usize::MAX);
    let alpha1 = fit(4, 16);
    let alpha2 = fit(16, 64);
    Ok((alpha, alpha1, alpha2, scales.iter().map(|s| *s as f64).collect(), fs))
}

/// Hurst exponent by rescaled range analysis.
pub fn hurst_rs(x: &[f64]) -> f64 {
    let n = x.len();
    if n < 32 {
        return f64::NAN;
    }
    let mut sizes = Vec::new();
    let mut s = 8usize;
    while s <= n / 2 {
        sizes.push(s);
        s *= 2;
    }
    let mut lx = Vec::new();
    let mut ly = Vec::new();
    for &sz in &sizes {
        let k = n / sz;
        let mut rs_sum = 0.0;
        let mut cnt = 0;
        for b in 0..k {
            let seg = &x[b * sz..(b + 1) * sz];
            let m = mean(seg);
            let mut cum = 0.0;
            let (mut mn, mut mx) = (f64::INFINITY, f64::NEG_INFINITY);
            for v in seg {
                cum += v - m;
                mn = mn.min(cum);
                mx = mx.max(cum);
            }
            let sd = (seg.iter().map(|v| (v - m).powi(2)).sum::<f64>() / sz as f64).sqrt();
            if sd > 0.0 {
                rs_sum += (mx - mn) / sd;
                cnt += 1;
            }
        }
        if cnt > 0 {
            lx.push((sz as f64).ln());
            ly.push((rs_sum / cnt as f64).ln());
        }
    }
    if lx.len() < 2 {
        return f64::NAN;
    }
    crate::smooth::polyfit(&lx, &ly, 1)[1]
}

/// Higuchi fractal dimension.
pub fn higuchi_fd(x: &[f64], k_max: usize) -> f64 {
    let n = x.len();
    if n < 16 {
        return f64::NAN;
    }
    let mut lk = Vec::new();
    let mut lx = Vec::new();
    for k in 1..=k_max.max(2) {
        let mut lm_sum = 0.0;
        for m in 0..k {
            let mut len = 0.0;
            let mut cnt = 0;
            let mut i = m + k;
            while i < n {
                len += (x[i] - x[i - k]).abs();
                cnt += 1;
                i += k;
            }
            if cnt > 0 {
                let norm = (n as f64 - 1.0) / (cnt as f64 * k as f64);
                lm_sum += len * norm / k as f64;
            }
        }
        let lk_val = lm_sum / k as f64;
        if lk_val > 0.0 {
            lk.push(lk_val.ln());
            lx.push((1.0 / k as f64).ln());
        }
    }
    if lx.len() < 2 {
        return f64::NAN;
    }
    crate::smooth::polyfit(&lx, &lk, 1)[1]
}

/// Petrosian fractal dimension.
pub fn petrosian_fd(x: &[f64]) -> f64 {
    let n = x.len();
    if n < 3 {
        return f64::NAN;
    }
    let d: Vec<f64> = x.windows(2).map(|w| w[1] - w[0]).collect();
    let n_delta = d.windows(2).filter(|w| (w[0] > 0.0) != (w[1] > 0.0)).count() as f64;
    let nf = n as f64;
    nf.log10() / (nf.log10() + (nf / (nf + 0.4 * n_delta)).log10())
}

/// Katz fractal dimension.
pub fn katz_fd(x: &[f64]) -> f64 {
    let n = x.len();
    if n < 3 {
        return f64::NAN;
    }
    let dists: Vec<f64> = x.windows(2).map(|w| (w[1] - w[0]).abs()).collect();
    let l: f64 = dists.iter().sum();
    let a = l / dists.len() as f64;
    let d = x.iter().enumerate().map(|(i, v)| ((i as f64).powi(2) + (v - x[0]).powi(2)).sqrt()).fold(0.0, f64::max);
    if a <= 0.0 || d <= 0.0 {
        return f64::NAN;
    }
    (l / a).log10() / ((d / a).log10() + (l / a).log10())
}

/// Hjorth parameters: activity (variance), mobility, complexity.
pub fn hjorth(x: &[f64]) -> (f64, f64, f64) {
    if x.len() < 3 {
        return (f64::NAN, f64::NAN, f64::NAN);
    }
    let d1: Vec<f64> = x.windows(2).map(|w| w[1] - w[0]).collect();
    let d2: Vec<f64> = d1.windows(2).map(|w| w[1] - w[0]).collect();
    let var = |v: &[f64]| -> f64 {
        let m = mean(v);
        v.iter().map(|a| (a - m).powi(2)).sum::<f64>() / v.len() as f64
    };
    let a0 = var(x);
    let a1 = var(&d1);
    let a2 = var(&d2);
    let mobility = (a1 / a0).sqrt();
    let complexity = (a2 / a1).sqrt() / mobility;
    (a0, mobility, complexity)
}

/// Lempel–Ziv complexity of the binary sequence `x > median`, normalised by n / log2(n).
pub fn lempel_ziv(x: &[f64]) -> f64 {
    let n = x.len();
    if n < 8 {
        return f64::NAN;
    }
    let med = fiduwave_median(x);
    let s: Vec<u8> = x.iter().map(|v| u8::from(*v > med)).collect();
    let mut i = 0;
    let mut c = 0;
    while i < n {
        let mut l = 1;
        loop {
            if i + l > n {
                break;
            }
            let sub = &s[i..i + l];
            let found = (0..i).any(|j| j + l <= i + l - 1 && &s[j..j + l] == sub);
            if found {
                l += 1;
            } else {
                break;
            }
        }
        c += 1;
        i += l;
    }
    c as f64 / (n as f64 / (n as f64).log2())
}

fn fiduwave_median(x: &[f64]) -> f64 {
    let mut v: Vec<f64> = x.to_vec();
    v.sort_by(|a, b| a.by_value(b));
    let n = v.len();
    if n % 2 == 1 { v[n / 2] } else { 0.5 * (v[n / 2 - 1] + v[n / 2]) }
}

/// Multiscale (coarse-grained) sample entropy for scales 1..=max_scale.
pub fn multiscale_entropy(x: &[f64], m: usize, r_fraction: f64, max_scale: usize) -> Vec<f64> {
    let r = r_fraction * std_sample(x);
    (1..=max_scale.max(1))
        .map(|scale| {
            let coarse: Vec<f64> = x.chunks_exact(scale).map(|c| mean(c)).collect();
            if coarse.len() < 10 * (m + 1) { f64::NAN } else { sample_entropy(&coarse, m, r) }
        })
        .collect()
}

/// Basic recurrence quantification: recurrence rate, determinism and mean diagonal line length
/// (embedding `m`, delay `tau`, radius as a fraction of the SD; `n` is capped for speed).
pub fn recurrence_quantification(x: &[f64], m: usize, tau: usize, radius_fraction: f64, max_points: usize) -> (f64, f64, f64) {
    let n_full = x.len();
    if n_full < 50 {
        return (f64::NAN, f64::NAN, f64::NAN);
    }
    let step = n_full.div_ceil(max_points.max(50));
    let xs: Vec<f64> = x.iter().step_by(step).copied().collect();
    let n = xs.len();
    let m = m.max(1);
    let tau = tau.max(1);
    if n < (m - 1) * tau + 10 {
        return (f64::NAN, f64::NAN, f64::NAN);
    }
    let nv = n - (m - 1) * tau;
    let r = radius_fraction * std_sample(&xs);
    let dist = |i: usize, j: usize| -> f64 {
        let mut d = 0.0f64;
        for k in 0..m {
            d = d.max((xs[i + k * tau] - xs[j + k * tau]).abs());
        }
        d
    };
    let mut rec = vec![false; nv * nv];
    let mut count = 0usize;
    for i in 0..nv {
        for j in 0..nv {
            let v = dist(i, j) <= r;
            rec[i * nv + j] = v;
            if v && i != j {
                count += 1;
            }
        }
    }
    let rr = count as f64 / (nv * nv - nv) as f64;
    // diagonal lines (excluding the main diagonal), min length 2
    let mut in_lines = 0usize;
    let mut line_lengths: Vec<usize> = Vec::new();
    for d in 1..nv {
        let mut run = 0usize;
        for i in 0..nv - d {
            if rec[i * nv + i + d] {
                run += 1;
            } else {
                if run >= 2 {
                    in_lines += run;
                    line_lengths.push(run);
                }
                run = 0;
            }
        }
        if run >= 2 {
            in_lines += run;
            line_lengths.push(run);
        }
    }
    let upper = count / 2;
    let det = if upper > 0 { in_lines as f64 / upper as f64 } else { f64::NAN };
    let mean_line = if line_lengths.is_empty() { f64::NAN } else { line_lengths.iter().sum::<usize>() as f64 / line_lengths.len() as f64 };
    (rr, det.min(1.0), mean_line)
}

#[cfg(test)]
mod tests {
    use super::*;

    fn lcg(seed: &mut u64) -> f64 {
        *seed = seed.wrapping_mul(6364136223846793005).wrapping_add(1442695040888963407);
        (*seed >> 11) as f64 / (1u64 << 53) as f64
    }

    #[test]
    fn entropies_order_regular_vs_random() {
        let regular: Vec<f64> = (0..400).map(|i| (i as f64 * 0.3).sin()).collect();
        let mut s = 5u64;
        let random: Vec<f64> = (0..400).map(|_| lcg(&mut s)).collect();
        let r = 0.2 * std_sample(&regular);
        assert!(sample_entropy(&regular, 2, r) < sample_entropy(&random, 2, 0.2 * std_sample(&random)));
        assert!(approximate_entropy(&regular, 2, r) < approximate_entropy(&random, 2, 0.2 * std_sample(&random)));
        assert!(permutation_entropy(&regular, 3, 1) < permutation_entropy(&random, 3, 1));
        assert!(lempel_ziv(&regular) < lempel_ziv(&random));
    }

    /// The quick count gives what holding every piece against every other gives.
    #[test]
    fn entropies_follow_their_definition() {
        let mut s = 9u64;
        for (n, whole) in [(60, false), (300, true), (301, false)] {
            // whole numbers as heartbeats have them: many differences are exactly `r`
            let x: Vec<f64> = (0..n).map(|_| if whole { (lcg(&mut s) * 12.0).floor() } else { lcg(&mut s) * 12.0 }).collect();
            for (m, r) in [(1, 1.0), (2, 2.0), (3, 2.5)] {
                let near = |mm: usize, i: usize, j: usize| (0..mm).all(|k| (x[i + k] - x[j + k]).abs() <= r);
                let pairs = |mm: usize| (0..n - m).map(|i| (0..n - m).filter(|&j| j != i && near(mm, i, j)).count()).sum::<usize>() as f64;
                assert_eq!(sample_entropy(&x, m, r), -(pairs(m + 1) / pairs(m)).ln());
                let phi = |mm: usize| {
                    let starts = n - mm + 1;
                    (0..starts).map(|i| ((0..starts).filter(|&j| near(mm, i, j)).count() as f64 / starts as f64).ln()).sum::<f64>() / starts as f64
                };
                assert!((approximate_entropy(&x, m, r) - (phi(m) - phi(m + 1))).abs() < 1e-12);
            }
        }
    }

    #[test]
    fn dfa_of_white_noise_is_about_half() {
        let mut s = 11u64;
        let noise: Vec<f64> = (0..4000).map(|_| lcg(&mut s) - 0.5).collect();
        let (alpha, _, _, _, _) = dfa(&noise, 4, 256).unwrap();
        assert!((alpha - 0.5).abs() < 0.12, "alpha {alpha}");
        let mut acc = 0.0;
        let walk: Vec<f64> = noise
            .iter()
            .map(|v| {
                acc += v;
                acc
            })
            .collect();
        let (alpha_w, _, _, _, _) = dfa(&walk, 4, 256).unwrap();
        assert!((alpha_w - 1.5).abs() < 0.2, "alpha walk {alpha_w}");
    }

    #[test]
    fn hjorth_and_fractal_run() {
        let x: Vec<f64> = (0..500).map(|i| (i as f64 * 0.1).sin()).collect();
        let (a, m, c) = hjorth(&x);
        assert!(a > 0.0 && m > 0.0 && c > 0.0);
        assert!(higuchi_fd(&x, 10) > 0.9 && higuchi_fd(&x, 10) < 2.1);
        assert!(petrosian_fd(&x) > 0.9);
        assert!(katz_fd(&x).is_finite());
        let (rr, det, _) = recurrence_quantification(&x, 3, 1, 0.2, 300);
        assert!(rr > 0.0 && det > 0.5, "rr {rr} det {det}");
        let mse = multiscale_entropy(&x, 2, 0.2, 3);
        assert_eq!(mse.len(), 3);
    }
}
