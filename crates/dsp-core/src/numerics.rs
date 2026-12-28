//! Numerical utilities (MATLAB `polyder`, `polyint`, `polyval`, `gradient`, `del2`, `cumsum`,
//! `cumprod`, `cummax`, `cummin`, `mov*` statistics, `isoutlier`, `filloutliers`, `interp2`,
//! `normalize`, `rescale`, `trapz`, `cumtrapz`, `discretize`, `diff`).
//!
//! Polynomials are coefficient vectors in **descending** powers, as in MATLAB.

use crate::{DspError, DspResult};
use serde::{Deserialize, Serialize};

// ---------------------------------------------------------------------------------------------
// Polynomials (descending powers)

pub fn polyval_desc(p: &[f64], x: f64) -> f64 {
    p.iter().fold(0.0, |acc, c| acc * x + c)
}

pub fn polyder(p: &[f64]) -> Vec<f64> {
    let n = p.len();
    if n <= 1 {
        return vec![0.0];
    }
    (0..n - 1).map(|i| p[i] * (n - 1 - i) as f64).collect()
}

/// Integral with integration constant `k` (`polyint`).
pub fn polyint(p: &[f64], k: f64) -> Vec<f64> {
    let n = p.len();
    let mut out: Vec<f64> = (0..n).map(|i| p[i] / (n - i) as f64).collect();
    out.push(k);
    out
}

pub fn polyadd(a: &[f64], b: &[f64]) -> Vec<f64> {
    let n = a.len().max(b.len());
    let mut out = vec![0.0; n];
    for (i, v) in a.iter().enumerate() {
        out[n - a.len() + i] += v;
    }
    for (i, v) in b.iter().enumerate() {
        out[n - b.len() + i] += v;
    }
    out
}

pub fn polymul(a: &[f64], b: &[f64]) -> Vec<f64> {
    crate::transforms::convolve(a, b)
}

/// Scales the roots of a polynomial by `alpha` (`polyscale`): coefficient of z^k is multiplied
/// by alpha^k, so p(z) becomes p(z/alpha) up to a constant. Coefficients in descending powers.
pub fn polyscale(p: &[f64], alpha: f64) -> Vec<f64> {
    let n = p.len();
    (0..n).map(|i| p[i] * alpha.powi((n - 1 - i) as i32)).collect()
}

/// Polynomial from roots (`poly`), real coefficients.
pub fn poly_from_real_roots(roots: &[f64]) -> Vec<f64> {
    let mut p = vec![1.0];
    for r in roots {
        p = polymul(&p, &[1.0, -r]);
    }
    p
}

// ---------------------------------------------------------------------------------------------
// Calculus on samples

/// Central-difference gradient with spacing `h` (`gradient`), one-sided at the ends.
pub fn gradient(y: &[f64], h: f64) -> Vec<f64> {
    let n = y.len();
    if n < 2 {
        return vec![0.0; n];
    }
    (0..n)
        .map(|i| {
            if i == 0 {
                (y[1] - y[0]) / h
            } else if i == n - 1 {
                (y[n - 1] - y[n - 2]) / h
            } else {
                (y[i + 1] - y[i - 1]) / (2.0 * h)
            }
        })
        .collect()
}

/// Discrete Laplacian / 4 in one dimension (`del2`), linearly extrapolated at the ends.
pub fn del2(y: &[f64], h: f64) -> Vec<f64> {
    let n = y.len();
    if n < 3 {
        return vec![0.0; n];
    }
    let mut out: Vec<f64> = (0..n).map(|i| if i == 0 || i == n - 1 { 0.0 } else { (y[i + 1] - 2.0 * y[i] + y[i - 1]) / (4.0 * h * h) }).collect();
    out[0] = 2.0 * out[1] - out[2];
    out[n - 1] = 2.0 * out[n - 2] - out[n - 3];
    out
}

pub fn diff(y: &[f64], order: usize) -> Vec<f64> {
    let mut cur = y.to_vec();
    for _ in 0..order.max(1) {
        if cur.len() < 2 {
            return Vec::new();
        }
        cur = cur.windows(2).map(|w| w[1] - w[0]).collect();
    }
    cur
}

pub fn cumsum(y: &[f64]) -> Vec<f64> {
    let mut acc = 0.0;
    y.iter()
        .map(|v| {
            acc += v;
            acc
        })
        .collect()
}

pub fn cumprod(y: &[f64]) -> Vec<f64> {
    let mut acc = 1.0;
    y.iter()
        .map(|v| {
            acc *= v;
            acc
        })
        .collect()
}

pub fn cummax(y: &[f64]) -> Vec<f64> {
    let mut acc = f64::NEG_INFINITY;
    y.iter()
        .map(|v| {
            acc = acc.max(*v);
            acc
        })
        .collect()
}

pub fn cummin(y: &[f64]) -> Vec<f64> {
    let mut acc = f64::INFINITY;
    y.iter()
        .map(|v| {
            acc = acc.min(*v);
            acc
        })
        .collect()
}

/// Trapezoidal integral with spacing `h` (`trapz`).
pub fn trapz(y: &[f64], h: f64) -> f64 {
    y.windows(2).map(|w| 0.5 * (w[0] + w[1]) * h).sum()
}

pub fn cumtrapz(y: &[f64], h: f64) -> Vec<f64> {
    let mut acc = 0.0;
    let mut out = Vec::with_capacity(y.len());
    for (i, v) in y.iter().enumerate() {
        if i > 0 {
            acc += 0.5 * (y[i - 1] + v) * h;
        }
        out.push(acc);
    }
    out
}

// ---------------------------------------------------------------------------------------------
// Moving statistics (MATLAB endpoint rule "shrink": the window is truncated at the ends)

#[derive(Debug, Clone, Copy, PartialEq, Eq, Serialize, Deserialize)]
#[serde(rename_all = "snake_case")]
pub enum MovingStat {
    Mean,
    Median,
    Std,
    Var,
    Max,
    Min,
    Sum,
    Mad,
    Range,
    Rms,
}

impl MovingStat {
    pub fn parse(s: &str) -> Option<MovingStat> {
        match s.trim().to_ascii_lowercase().as_str() {
            "mean" | "movmean" => Some(MovingStat::Mean),
            "median" | "movmedian" => Some(MovingStat::Median),
            "std" | "movstd" => Some(MovingStat::Std),
            "var" | "movvar" => Some(MovingStat::Var),
            "max" | "movmax" => Some(MovingStat::Max),
            "min" | "movmin" => Some(MovingStat::Min),
            "sum" | "movsum" => Some(MovingStat::Sum),
            "mad" | "movmad" => Some(MovingStat::Mad),
            "range" | "movrange" => Some(MovingStat::Range),
            "rms" | "movrms" => Some(MovingStat::Rms),
            _ => None,
        }
    }
    pub const ALL: [MovingStat; 10] = [
        MovingStat::Mean,
        MovingStat::Median,
        MovingStat::Std,
        MovingStat::Var,
        MovingStat::Max,
        MovingStat::Min,
        MovingStat::Sum,
        MovingStat::Mad,
        MovingStat::Range,
        MovingStat::Rms,
    ];
}

/// Moving statistic over a centred window of `window` samples (`movmean`, `movmedian`, …).
/// Even windows take one more sample on the left, as MATLAB does.
pub fn moving(y: &[f64], window: usize, stat: MovingStat) -> Vec<f64> {
    let window = window.max(1);
    moving_over(y, window / 2, (window - 1) / 2, stat)
}

/// Moving statistic over `before` samples before and `after` samples after each one. How long it takes
/// does not depend on the length of the window; only the median absolute deviation looks at every
/// window anew.
pub fn moving_over(y: &[f64], before: usize, after: usize, stat: MovingStat) -> Vec<f64> {
    let n = y.len();
    let window = before.saturating_add(after).saturating_add(1);
    let ends = |i: usize| (i.saturating_sub(before), i.saturating_add(after).min(n - 1) + 1);
    let length = |i: usize| (ends(i).1 - ends(i).0) as f64;
    let sums = |square: bool| over_windows(n, window, ends, |i| if square { y[i] * y[i] } else { y[i] }, |a, b| a + b);
    let top = || over_windows(n, window, ends, |i| y[i], f64::max);
    let bottom = || over_windows(n, window, ends, |i| y[i], f64::min);
    match stat {
        MovingStat::Sum => sums(false),
        MovingStat::Mean => sums(false).into_iter().enumerate().map(|(i, s)| s / length(i)).collect(),
        MovingStat::Rms => sums(true).into_iter().enumerate().map(|(i, s)| (s / length(i)).sqrt()).collect(),
        MovingStat::Max => top(),
        MovingStat::Min => bottom(),
        MovingStat::Range => top().into_iter().zip(bottom()).map(|(a, b)| a - b).collect(),
        MovingStat::Std | MovingStat::Var => {
            // count, mean and squared distance from it: joined this way nothing is lost by taking
            // large numbers from each other (Chan, Golub and LeVeque 1983)
            let join = |a: [f64; 3], b: [f64; 3]| {
                let (m, apart) = (a[0] + b[0], b[1] - a[1]);
                [m, a[1] + apart * b[0] / m, a[2] + b[2] + apart * apart * a[0] * b[0] / m]
            };
            let spread = over_windows(n, window, ends, |i| [1.0, y[i], 0.0], join);
            let variance = spread.into_iter().map(|[m, _, squares]| if m < 2.0 { 0.0 } else { squares / (m - 1.0) });
            if stat == MovingStat::Std { variance.map(f64::sqrt).collect() } else { variance.collect() }
        }
        MovingStat::Median if y.iter().all(|v| !v.is_nan()) => {
            // the window stays sorted: a sample goes in, another one goes out
            let mut sorted: Vec<f64> = Vec::with_capacity(window.min(n) + 1);
            let (mut a, mut b) = (0, 0);
            (0..n)
                .map(|i| {
                    let (from, to) = ends(i);
                    while b < to {
                        sorted.insert(sorted.partition_point(|s| *s < y[b]), y[b]);
                        b += 1;
                    }
                    while a < from {
                        sorted.remove(sorted.partition_point(|s| *s < y[a]));
                        a += 1;
                    }
                    let m = sorted.len();
                    if m % 2 == 1 { sorted[m / 2] } else { 0.5 * (sorted[m / 2 - 1] + sorted[m / 2]) }
                })
                .collect()
        }
        MovingStat::Median => (0..n).map(|i| crate::stats::median(&y[ends(i).0..ends(i).1])).collect(),
        MovingStat::Mad => (0..n).map(|i| crate::stats::mad(&y[ends(i).0..ends(i).1])).collect(),
    }
}

/// What an operation gives over every window (van Herk 1992; Gil and Werman 1993). In blocks as long as
/// the window everything is gathered once forwards and once backwards; each window is then the end of
/// one block and the start of the next. Nothing is ever taken away again, so no rounding is left over.
fn over_windows<T: Copy>(
    n: usize,
    window: usize,
    ends: impl Fn(usize) -> (usize, usize),
    one: impl Fn(usize) -> T,
    join: impl Fn(T, T) -> T,
) -> Vec<T> {
    let mut forward: Vec<T> = Vec::with_capacity(n);
    for i in 0..n {
        let v = one(i);
        forward.push(if i % window == 0 { v } else { join(forward[i - 1], v) });
    }
    let mut backward: Vec<T> = (0..n).map(&one).collect();
    for i in (1..n).rev() {
        if i % window != 0 {
            backward[i - 1] = join(backward[i - 1], backward[i]);
        }
    }
    (0..n)
        .map(|i| {
            let (from, to) = ends(i);
            let last = to - 1;
            if from / window != last / window {
                join(backward[from], forward[last])
            } else if from % window == 0 {
                forward[last]
            } else {
                backward[from]
            }
        })
        .collect()
}

// ---------------------------------------------------------------------------------------------
// Outliers

#[derive(Debug, Clone, Copy, PartialEq, Serialize, Deserialize)]
#[serde(rename_all = "snake_case")]
pub enum OutlierMethod {
    /// Scaled MAD: |x − median| > factor · 1.4826 · MAD (MATLAB default, factor 3).
    Median,
    /// |x − mean| > factor · std.
    Mean,
    /// Outside the quartiles by factor · IQR (1.5).
    Quartiles,
    /// Grubbs' test at the given alpha, repeated.
    Grubbs,
    /// Generalised extreme studentised deviate with at most `max_outliers`.
    Gesd,
    /// Scaled MAD in a moving window of `window` samples.
    MovMedian,
    /// Mean/std in a moving window.
    MovMean,
}

impl OutlierMethod {
    pub fn parse(s: &str) -> Option<OutlierMethod> {
        match s.trim().to_ascii_lowercase().as_str() {
            "median" | "mad" => Some(OutlierMethod::Median),
            "mean" | "std" => Some(OutlierMethod::Mean),
            "quartiles" | "iqr" => Some(OutlierMethod::Quartiles),
            "grubbs" => Some(OutlierMethod::Grubbs),
            "gesd" => Some(OutlierMethod::Gesd),
            "movmedian" => Some(OutlierMethod::MovMedian),
            "movmean" => Some(OutlierMethod::MovMean),
            _ => None,
        }
    }
}

/// Outlier flags (`isoutlier`). `factor` is the threshold multiplier (3 for median/mean, 1.5 for
/// quartiles), `window` the moving-window length, `alpha` the Grubbs/GESD level, `max_outliers` the GESD limit.
pub fn isoutlier(x: &[f64], method: OutlierMethod, factor: f64, window: usize, alpha: f64, max_outliers: usize) -> Vec<bool> {
    let n = x.len();
    match method {
        OutlierMethod::Median => {
            let med = crate::stats::median(x);
            let smad = 1.4826 * crate::stats::mad(x);
            x.iter().map(|v| (v - med).abs() > factor * smad).collect()
        }
        OutlierMethod::Mean => {
            let m = crate::stats::mean(x);
            let s = crate::stats::std(x, 1);
            x.iter().map(|v| (v - m).abs() > factor * s).collect()
        }
        OutlierMethod::Quartiles => {
            let q1 = crate::stats::percentile(x, 25.0);
            let q3 = crate::stats::percentile(x, 75.0);
            let iqr = q3 - q1;
            x.iter().map(|v| *v < q1 - factor * iqr || *v > q3 + factor * iqr).collect()
        }
        OutlierMethod::MovMedian => {
            let med = moving(x, window, MovingStat::Median);
            let mad = moving(x, window, MovingStat::Mad);
            (0..n).map(|i| (x[i] - med[i]).abs() > factor * 1.4826 * mad[i]).collect()
        }
        OutlierMethod::MovMean => {
            let m = moving(x, window, MovingStat::Mean);
            let s = moving(x, window, MovingStat::Std);
            (0..n).map(|i| (x[i] - m[i]).abs() > factor * s[i]).collect()
        }
        OutlierMethod::Grubbs => {
            let mut flags = vec![false; n];
            let mut remaining: Vec<usize> = (0..n).collect();
            while remaining.len() > 2 {
                let vals: Vec<f64> = remaining.iter().map(|&i| x[i]).collect();
                let m = crate::stats::mean(&vals);
                let s = crate::stats::std(&vals, 1);
                if s == 0.0 {
                    break;
                }
                let (pos, g) =
                    remaining.iter().enumerate().map(|(k, &i)| (k, (x[i] - m).abs() / s)).fold((0, 0.0), |acc, v| if v.1 > acc.1 { v } else { acc });
                let nn = remaining.len() as f64;
                let t = crate::stats::t_ppf(1.0 - alpha / (2.0 * nn), nn - 2.0);
                let crit = (nn - 1.0) / nn.sqrt() * (t * t / (nn - 2.0 + t * t)).sqrt();
                if g > crit {
                    flags[remaining[pos]] = true;
                    remaining.remove(pos);
                } else {
                    break;
                }
            }
            flags
        }
        OutlierMethod::Gesd => {
            let mut flags = vec![false; n];
            let mut remaining: Vec<usize> = (0..n).collect();
            let mut removed: Vec<usize> = Vec::new();
            let mut last_significant = 0;
            let limit = max_outliers.max(1).min(n.saturating_sub(2));
            for step in 1..=limit {
                if remaining.len() < 3 {
                    break;
                }
                let vals: Vec<f64> = remaining.iter().map(|&i| x[i]).collect();
                let m = crate::stats::mean(&vals);
                let s = crate::stats::std(&vals, 1);
                if s == 0.0 {
                    break;
                }
                let (pos, r) =
                    remaining.iter().enumerate().map(|(k, &i)| (k, (x[i] - m).abs() / s)).fold((0, 0.0), |acc, v| if v.1 > acc.1 { v } else { acc });
                let nn = n as f64 - step as f64 + 1.0;
                let p = 1.0 - alpha / (2.0 * nn);
                let t = crate::stats::t_ppf(p, nn - 2.0);
                let lambda = (nn - 1.0) * t / ((nn - 2.0 + t * t) * nn).sqrt();
                removed.push(remaining[pos]);
                remaining.remove(pos);
                if r > lambda {
                    last_significant = step;
                }
            }
            for &i in removed.iter().take(last_significant) {
                flags[i] = true;
            }
            flags
        }
    }
}

#[derive(Debug, Clone, Copy, PartialEq, Eq, Serialize, Deserialize)]
#[serde(rename_all = "snake_case")]
pub enum FillMethod {
    Linear,
    Pchip,
    Nearest,
    Previous,
    Next,
    /// Replace by the centre value of the detection method (median or mean).
    Center,
    /// Clip to the detection thresholds (nearest non-outlier neighbour value here).
    Clip,
}

impl FillMethod {
    pub fn parse(s: &str) -> Option<FillMethod> {
        match s.trim().to_ascii_lowercase().as_str() {
            "linear" => Some(FillMethod::Linear),
            "pchip" | "spline" => Some(FillMethod::Pchip),
            "nearest" => Some(FillMethod::Nearest),
            "previous" => Some(FillMethod::Previous),
            "next" => Some(FillMethod::Next),
            "center" | "centre" => Some(FillMethod::Center),
            "clip" => Some(FillMethod::Clip),
            _ => None,
        }
    }
}

/// Replace flagged samples (`filloutliers`, also `fillmissing` when flags mark NaNs).
pub fn fill_flagged(x: &[f64], flags: &[bool], method: FillMethod) -> DspResult<Vec<f64>> {
    let n = x.len();
    let keep: Vec<usize> = (0..n).filter(|&i| !flags[i]).collect();
    if keep.len() < 2 {
        return Err(DspError::InvalidArgument("not enough good samples to fill from".into()));
    }
    let kx: Vec<f64> = keep.iter().map(|&i| i as f64).collect();
    let ky: Vec<f64> = keep.iter().map(|&i| x[i]).collect();
    let xq: Vec<f64> = (0..n).map(|i| i as f64).collect();
    let filled = match method {
        FillMethod::Linear => crate::interp::linear(&kx, &ky, &xq)?,
        FillMethod::Pchip => crate::interp::pchip(&kx, &ky, &xq)?,
        FillMethod::Nearest | FillMethod::Clip => crate::interp::nearest(&kx, &ky, &xq)?,
        FillMethod::Previous => crate::interp::previous(&kx, &ky, &xq)?,
        FillMethod::Next => crate::interp::next(&kx, &ky, &xq)?,
        FillMethod::Center => {
            let c = crate::stats::median(&ky);
            vec![c; n]
        }
    };
    Ok((0..n).map(|i| if flags[i] { filled[i] } else { x[i] }).collect())
}

// ---------------------------------------------------------------------------------------------
// Scaling

#[derive(Debug, Clone, Copy, PartialEq, Eq, Serialize, Deserialize)]
#[serde(rename_all = "snake_case")]
pub enum NormalizeMethod {
    ZScore,
    Range,
    Center,
    Scale,
    Norm,
    MedianIqr,
    MaxAbs,
}

impl NormalizeMethod {
    pub fn parse(s: &str) -> Option<NormalizeMethod> {
        match s.trim().to_ascii_lowercase().as_str() {
            "zscore" | "z" | "standard" => Some(NormalizeMethod::ZScore),
            "range" | "minmax" => Some(NormalizeMethod::Range),
            "center" | "centre" | "demean" => Some(NormalizeMethod::Center),
            "scale" => Some(NormalizeMethod::Scale),
            "norm" | "unit" => Some(NormalizeMethod::Norm),
            "medianiqr" | "robust" => Some(NormalizeMethod::MedianIqr),
            "maxabs" => Some(NormalizeMethod::MaxAbs),
            _ => None,
        }
    }
}

/// `normalize` with the MATLAB methods; range maps onto [lo, hi].
pub fn normalize(x: &[f64], method: NormalizeMethod, lo: f64, hi: f64) -> Vec<f64> {
    match method {
        NormalizeMethod::ZScore => crate::stats::zscore(x),
        NormalizeMethod::Range => rescale(x, lo, hi),
        NormalizeMethod::Center => crate::detrend_constant(x),
        NormalizeMethod::Scale => {
            let s = crate::stats::std(x, 1).max(1e-300);
            x.iter().map(|v| v / s).collect()
        }
        NormalizeMethod::Norm => {
            let n = x.iter().map(|v| v * v).sum::<f64>().sqrt().max(1e-300);
            x.iter().map(|v| v / n).collect()
        }
        NormalizeMethod::MedianIqr => {
            let m = crate::stats::median(x);
            let i = crate::stats::iqr(x).max(1e-300);
            x.iter().map(|v| (v - m) / i).collect()
        }
        NormalizeMethod::MaxAbs => {
            let m = x.iter().map(|v| v.abs()).fold(0.0, f64::max).max(1e-300);
            x.iter().map(|v| v / m).collect()
        }
    }
}

pub fn rescale(x: &[f64], lo: f64, hi: f64) -> Vec<f64> {
    let min = x.iter().copied().fold(f64::INFINITY, f64::min);
    let max = x.iter().copied().fold(f64::NEG_INFINITY, f64::max);
    let span = (max - min).max(1e-300);
    x.iter().map(|v| lo + (v - min) / span * (hi - lo)).collect()
}

/// Bin index of every value given edges (`discretize`), `None` outside the edges.
pub fn discretize(x: &[f64], edges: &[f64]) -> Vec<Option<usize>> {
    x.iter()
        .map(|v| {
            if edges.len() < 2 || *v < edges[0] || *v > edges[edges.len() - 1] {
                None
            } else {
                Some(
                    edges
                        .windows(2)
                        .position(|w| *v >= w[0] && (*v < w[1] || (*v == w[1] && w[1] == edges[edges.len() - 1])))
                        .unwrap_or(edges.len() - 2),
                )
            }
        })
        .collect()
}

// ---------------------------------------------------------------------------------------------
// 2-D interpolation

/// Bilinear or nearest interpolation of a row-major grid `z` (rows × cols) defined on
/// `x` (columns) and `y` (rows) at query points (`interp2`). Outside the grid returns NaN.
pub fn interp2(x: &[f64], y: &[f64], z: &[f64], xq: &[f64], yq: &[f64], nearest: bool) -> DspResult<Vec<f64>> {
    let (rows, cols) = (y.len(), x.len());
    if rows < 2 || cols < 2 || z.len() != rows * cols {
        return Err(DspError::InvalidArgument("interp2 needs a grid of at least 2 × 2".into()));
    }
    let locate = |grid: &[f64], v: f64| -> Option<(usize, f64)> {
        if v < grid[0] || v > grid[grid.len() - 1] {
            return None;
        }
        let i = grid.partition_point(|g| *g <= v).saturating_sub(1).min(grid.len() - 2);
        let t = (v - grid[i]) / (grid[i + 1] - grid[i]);
        Some((i, t))
    };
    Ok(xq
        .iter()
        .zip(yq)
        .map(|(&qx, &qy)| match (locate(x, qx), locate(y, qy)) {
            (Some((i, tx)), Some((j, ty))) => {
                if nearest {
                    let ii = if tx < 0.5 { i } else { i + 1 };
                    let jj = if ty < 0.5 { j } else { j + 1 };
                    z[jj * cols + ii]
                } else {
                    let z00 = z[j * cols + i];
                    let z01 = z[j * cols + i + 1];
                    let z10 = z[(j + 1) * cols + i];
                    let z11 = z[(j + 1) * cols + i + 1];
                    (1.0 - ty) * ((1.0 - tx) * z00 + tx * z01) + ty * ((1.0 - tx) * z10 + tx * z11)
                }
            }
            _ => f64::NAN,
        })
        .collect())
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn polynomial_calculus() {
        let p = [3.0, 2.0, 1.0]; // 3x² + 2x + 1
        assert_eq!(polyder(&p), vec![6.0, 2.0]);
        assert_eq!(polyint(&[6.0, 2.0], 1.0), vec![3.0, 2.0, 1.0]);
        assert_eq!(polyval_desc(&p, 2.0), 17.0);
        assert_eq!(poly_from_real_roots(&[1.0, 2.0]), vec![1.0, -3.0, 2.0]);
        assert_eq!(polyadd(&[1.0, 1.0], &[1.0, 0.0, 0.0]), vec![1.0, 1.0, 1.0]);
    }

    #[test]
    fn sample_calculus_and_cumulative() {
        let y: Vec<f64> = (0..11).map(|i| (i as f64 * 0.1).powi(2)).collect();
        let g = gradient(&y, 0.1);
        assert!((g[5] - 1.0).abs() < 1e-9);
        let l = del2(&y, 0.1);
        assert!((l[5] - 0.5).abs() < 1e-9);
        assert_eq!(cumsum(&[1.0, 2.0, 3.0]), vec![1.0, 3.0, 6.0]);
        assert_eq!(cumprod(&[1.0, 2.0, 3.0]), vec![1.0, 2.0, 6.0]);
        assert_eq!(cummax(&[1.0, 3.0, 2.0]), vec![1.0, 3.0, 3.0]);
        assert_eq!(cummin(&[3.0, 1.0, 2.0]), vec![3.0, 1.0, 1.0]);
        assert!((trapz(&y, 0.1) - 1.0 / 3.0).abs() < 2e-3);
        assert_eq!(diff(&[1.0, 4.0, 9.0], 2), vec![2.0]);
    }

    #[test]
    fn moving_statistics_and_outliers() {
        let x = [1.0, 2.0, 3.0, 4.0, 5.0];
        assert_eq!(moving(&x, 3, MovingStat::Mean), vec![1.5, 2.0, 3.0, 4.0, 4.5]);
        assert_eq!(moving(&x, 4, MovingStat::Sum)[2], 1.0 + 2.0 + 3.0 + 4.0);
        assert_eq!(moving(&x, 3, MovingStat::Max), vec![2.0, 3.0, 4.0, 5.0, 5.0]);
        let mut y: Vec<f64> = (0..50).map(|i| (i as f64 * 0.3).sin()).collect();
        y[20] = 25.0;
        y[35] = -30.0;
        for method in [
            OutlierMethod::Median,
            OutlierMethod::Mean,
            OutlierMethod::Quartiles,
            OutlierMethod::Grubbs,
            OutlierMethod::Gesd,
            OutlierMethod::MovMedian,
        ] {
            let factor = if method == OutlierMethod::Quartiles { 1.5 } else { 3.0 };
            let flags = isoutlier(&y, method, factor, 9, 0.05, 5);
            assert!(flags[20] && flags[35], "{method:?} {flags:?}");
            assert!(flags.iter().filter(|f| **f).count() <= 4, "{method:?}");
        }
        let flags = isoutlier(&y, OutlierMethod::Median, 3.0, 0, 0.05, 0);
        let filled = fill_flagged(&y, &flags, FillMethod::Linear).unwrap();
        assert!((filled[20] - 0.5 * (y[19] + y[21])).abs() < 1e-12);
        let n = normalize(&y, NormalizeMethod::Range, 0.0, 1.0);
        assert!((n.iter().copied().fold(f64::NEG_INFINITY, f64::max) - 1.0).abs() < 1e-12);
        assert_eq!(discretize(&[0.5, 1.5, 3.0], &[0.0, 1.0, 2.0, 3.0]), vec![Some(0), Some(1), Some(2)]);
    }

    /// The quick way gives what looking at every window gives, for short and long windows, for windows
    /// longer than the signal and with large numbers far from zero.
    #[test]
    fn quick_moving_statistics_are_exact() {
        let y: Vec<f64> = (0..211).map(|i| 1e5 + (i as f64 * 0.7).sin() * (1.0 + (i % 17) as f64) + f64::from(i == 90) * 400.0).collect();
        let n = y.len();
        for (before, after) in [(0, 0), (1, 1), (2, 1), (0, 5), (7, 0), (24, 25), (100, 60), (500, 500), (usize::MAX, usize::MAX)] {
            for stat in MovingStat::ALL {
                let quick = moving_over(&y, before, after, stat);
                for i in 0..n {
                    let seg = &y[i.saturating_sub(before)..i.saturating_add(after).min(n - 1) + 1];
                    let m = seg.len() as f64;
                    let mean = seg.iter().sum::<f64>() / m;
                    let variance = if seg.len() < 2 { 0.0 } else { seg.iter().map(|v| (v - mean).powi(2)).sum::<f64>() / (m - 1.0) };
                    let (top, bottom) = (seg.iter().copied().fold(f64::NEG_INFINITY, f64::max), seg.iter().copied().fold(f64::INFINITY, f64::min));
                    let plain = match stat {
                        MovingStat::Mean => mean,
                        MovingStat::Sum => m * mean,
                        MovingStat::Rms => (seg.iter().map(|v| v * v).sum::<f64>() / m).sqrt(),
                        MovingStat::Var => variance,
                        MovingStat::Std => variance.sqrt(),
                        MovingStat::Max => top,
                        MovingStat::Min => bottom,
                        MovingStat::Range => top - bottom,
                        MovingStat::Median => crate::stats::median(seg),
                        MovingStat::Mad => crate::stats::mad(seg),
                    };
                    assert!(
                        (quick[i] - plain).abs() <= 1e-9 * plain.abs().max(1.0),
                        "{stat:?} {before} {after} at {i}: {} and not {plain}",
                        quick[i]
                    );
                }
            }
        }
        assert!(moving_over(&[], 3, 3, MovingStat::Std).is_empty());
        let gap = moving_over(&[1.0, 2.0, f64::NAN, 4.0, 5.0, 6.0], 1, 1, MovingStat::Mean);
        assert!(gap[0] == 1.5 && gap[1..4].iter().all(|v| v.is_nan()) && gap[4] == 5.0);
    }

    #[test]
    fn bilinear_interpolation() {
        let x = [0.0, 1.0, 2.0];
        let y = [0.0, 1.0];
        let z = [0.0, 1.0, 2.0, 10.0, 11.0, 12.0];
        let v = interp2(&x, &y, &z, &[0.5, 1.5], &[0.5, 0.0], false).unwrap();
        assert!((v[0] - 5.5).abs() < 1e-12 && (v[1] - 1.5).abs() < 1e-12);
        let nn = interp2(&x, &y, &z, &[0.4], &[0.6], true).unwrap();
        assert_eq!(nn[0], 10.0);
        assert!(interp2(&x, &y, &z, &[5.0], &[0.0], false).unwrap()[0].is_nan());
    }
}
