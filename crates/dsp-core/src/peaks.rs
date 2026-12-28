//! Peak detection (SciPy `find_peaks` with `height`, `distance` and `prominence`).

use crate::ByValue;
use serde::{Deserialize, Serialize};

#[derive(Clone, Debug, PartialEq, Serialize, Deserialize, Default)]
pub struct PeakOptions {
    /// Minimum peak height (absolute).
    pub min_height: Option<f64>,
    /// Minimum distance between peaks, in samples.
    pub min_distance: Option<usize>,
    /// Minimum prominence.
    pub min_prominence: Option<f64>,
    /// Window length in samples for the prominence search (SciPy `wlen`).
    pub wlen: Option<usize>,
}

/// Local maxima with plateau handling (SciPy `_local_maxima_1d`): returns the midpoint of each plateau.
pub fn local_maxima(x: &[f64]) -> Vec<usize> {
    let n = x.len();
    let mut out = Vec::new();
    if n < 3 {
        return out;
    }
    let mut i = 1;
    let i_max = n - 1;
    while i < i_max {
        if x[i - 1] < x[i] {
            let mut i_ahead = i + 1;
            while i_ahead < i_max && x[i_ahead] == x[i] {
                i_ahead += 1;
            }
            if x[i_ahead] < x[i] {
                out.push((i + i_ahead - 1) / 2);
                i = i_ahead;
            }
        }
        i += 1;
    }
    out
}

/// Prominences of the given peaks (SciPy `peak_prominences`).
pub fn prominences(x: &[f64], peaks: &[usize], wlen: Option<usize>) -> Vec<f64> {
    let n = x.len();
    peaks
        .iter()
        .map(|&p| {
            let (mut i_min, mut i_max) = (0usize, n - 1);
            if let Some(w) = wlen {
                if w >= 2 {
                    let half = w / 2;
                    i_min = p.saturating_sub(half).max(0);
                    i_max = (p + half).min(n - 1);
                }
            }
            let height = x[p];
            let mut left_min = height;
            let mut i = p;
            while i > i_min && x[i] <= height {
                if x[i] < left_min {
                    left_min = x[i];
                }
                i -= 1;
            }
            if x[i] <= height && x[i] < left_min {
                left_min = x[i];
            }
            let mut right_min = height;
            let mut i = p;
            while i < i_max && x[i] <= height {
                if x[i] < right_min {
                    right_min = x[i];
                }
                i += 1;
            }
            if x[i] <= height && x[i] < right_min {
                right_min = x[i];
            }
            height - left_min.max(right_min)
        })
        .collect()
}

/// Where the signal falls to a level on both sides of every peak, in samples with a fraction
/// (linear interpolation). With `level = height - prominence / 2` the distance between both places is
/// the width of SciPy `peak_widths` and of MATLAB `findpeaks`.
pub fn crossings(x: &[f64], peaks: &[usize], levels: &[f64]) -> Vec<(f64, f64)> {
    let last = x.len().saturating_sub(1);
    peaks
        .iter()
        .zip(levels)
        .map(|(&p, &level)| {
            let between = |low: usize, high: usize| if x[high] != x[low] { (level - x[low]) / (x[high] - x[low]) } else { 0.0 };
            let mut l = p;
            while l > 0 && x[l] > level {
                l -= 1;
            }
            let left = if x[l] < level && l < p { l as f64 + between(l, l + 1) } else { l as f64 };
            let mut r = p;
            while r < last && x[r] > level {
                r += 1;
            }
            let right = if x[r] < level && r > p { r as f64 - between(r, r - 1) } else { r as f64 };
            (left, right)
        })
        .collect()
}

/// Keep peaks at least `distance` apart, preferring higher ones (SciPy `_select_by_peak_distance`).
pub fn select_by_distance(peaks: &[usize], priority: &[f64], distance: usize) -> Vec<bool> {
    let n = peaks.len();
    let mut keep = vec![true; n];
    let mut order: Vec<usize> = (0..n).collect();
    order.sort_by(|&a, &b| priority[a].by_value(&priority[b]));
    for &j in order.iter().rev() {
        if !keep[j] {
            continue;
        }
        let mut k = j as i64 - 1;
        while k >= 0 && peaks[j] - peaks[k as usize] < distance {
            keep[k as usize] = false;
            k -= 1;
        }
        let mut k = j + 1;
        while k < n && peaks[k] - peaks[j] < distance {
            keep[k] = false;
            k += 1;
        }
    }
    keep
}

/// SciPy `find_peaks` for the supported options (height → distance → prominence, in SciPy's order).
pub fn find_peaks(x: &[f64], opts: &PeakOptions) -> Vec<usize> {
    let mut peaks = local_maxima(x);
    if let Some(h) = opts.min_height {
        peaks.retain(|&p| x[p] >= h);
    }
    if let Some(d) = opts.min_distance {
        if d > 1 && !peaks.is_empty() {
            let prio: Vec<f64> = peaks.iter().map(|&p| x[p]).collect();
            let keep = select_by_distance(&peaks, &prio, d);
            peaks = peaks.iter().zip(keep).filter(|(_, k)| *k).map(|(p, _)| *p).collect();
        }
    }
    if let Some(pm) = opts.min_prominence {
        if !peaks.is_empty() {
            let prom = prominences(x, &peaks, opts.wlen);
            peaks = peaks.iter().zip(prom).filter(|(_, pr)| *pr >= pm).map(|(p, _)| *p).collect();
        }
    }
    peaks
}

/// Index of the maximum of `x[a..b]` (inclusive bounds clamped to the signal).
pub fn argmax_in(x: &[f64], a: usize, b: usize) -> usize {
    let b = b.min(x.len().saturating_sub(1));
    let a = a.min(b);
    let mut best = a;
    for i in a..=b {
        if x[i] > x[best] {
            best = i;
        }
    }
    best
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn plateau_midpoint() {
        let x = [0.0, 1.0, 1.0, 1.0, 0.0, 2.0, 0.0];
        assert_eq!(local_maxima(&x), vec![2, 5]);
    }

    #[test]
    fn prominence_and_distance() {
        let x = [0.0, 3.0, 0.0, 1.0, 0.0, 5.0, 0.5, 2.0, 0.0];
        let p = local_maxima(&x);
        assert_eq!(p, vec![1, 3, 5, 7]);
        let pr = prominences(&x, &p, None);
        assert_eq!(pr, vec![3.0, 1.0, 5.0, 1.5]);
        // SciPy: peak_widths(x, [1, 3, 5, 7], rel_height=0.5)[0] = [1, 1, 1.0555..., 0.875]
        let half: Vec<f64> = p.iter().zip(&pr).map(|(i, h)| x[*i] - 0.5 * h).collect();
        let widths: Vec<f64> = crossings(&x, &p, &half).iter().map(|(a, b)| b - a).collect();
        for (found, truth) in widths.iter().zip([1.0, 1.0, 1.0555555555555556, 0.875]) {
            assert!((found - truth).abs() < 1e-12, "{widths:?}");
        }
        let sel = find_peaks(&x, &PeakOptions { min_distance: Some(3), ..Default::default() });
        assert_eq!(sel, vec![1, 5]);
        let sel = find_peaks(&x, &PeakOptions { min_prominence: Some(1.2), ..Default::default() });
        assert_eq!(sel, vec![1, 5, 7]);
    }
}
