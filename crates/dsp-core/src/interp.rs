//! Interpolation of irregular samples: nearest, previous/next (zero-order hold), linear, monotone
//! cubic (PCHIP, as SciPy `PchipInterpolator`), cubic spline (not-a-knot as SciPy `CubicSpline`,
//! or natural), Akima (SciPy `Akima1DInterpolator`), Lagrange polynomial and Whittaker–Shannon sinc.

use crate::linalg::solve_tridiagonal;
use crate::{DspError, DspResult};
use serde::{Deserialize, Serialize};

#[derive(Clone, Copy, Debug, PartialEq, Eq, Serialize, Deserialize)]
#[serde(rename_all = "snake_case")]
pub enum Interpolation {
    Nearest,
    Previous,
    Next,
    Linear,
    /// Shape-preserving piecewise cubic (Fritsch–Carlson), NeuroKit2's "monotone_cubic".
    MonotoneCubic,
    /// Cubic spline with not-a-knot end conditions (SciPy `CubicSpline` default).
    CubicSpline,
    /// Cubic spline with zero second derivative at the ends.
    NaturalSpline,
    Akima,
    /// One global polynomial through all knots (only sensible for a handful of points).
    Lagrange,
    /// Band-limited sinc interpolation; assumes the knots are evenly spaced.
    Sinc,
}

impl Interpolation {
    pub fn parse(s: &str) -> Option<Interpolation> {
        match s.trim().to_ascii_lowercase().as_str() {
            "nearest" => Some(Interpolation::Nearest),
            "previous" | "zoh" | "hold" => Some(Interpolation::Previous),
            "next" => Some(Interpolation::Next),
            "linear" => Some(Interpolation::Linear),
            "monotone_cubic" | "pchip" => Some(Interpolation::MonotoneCubic),
            "cubic_spline" | "spline" | "cubic" | "not_a_knot" => Some(Interpolation::CubicSpline),
            "natural_spline" | "natural" => Some(Interpolation::NaturalSpline),
            "akima" => Some(Interpolation::Akima),
            "lagrange" | "polynomial" => Some(Interpolation::Lagrange),
            "sinc" | "whittaker" | "shannon" => Some(Interpolation::Sinc),
            _ => None,
        }
    }

    pub fn name(&self) -> &'static str {
        match self {
            Interpolation::Nearest => "nearest",
            Interpolation::Previous => "previous",
            Interpolation::Next => "next",
            Interpolation::Linear => "linear",
            Interpolation::MonotoneCubic => "monotone_cubic",
            Interpolation::CubicSpline => "cubic_spline",
            Interpolation::NaturalSpline => "natural_spline",
            Interpolation::Akima => "akima",
            Interpolation::Lagrange => "lagrange",
            Interpolation::Sinc => "sinc",
        }
    }

    pub const ALL: [&'static str; 10] =
        ["nearest", "previous", "next", "linear", "monotone_cubic", "cubic_spline", "natural_spline", "akima", "lagrange", "sinc"];
}

fn check_knots(x: &[f64], y: &[f64]) -> DspResult<()> {
    if x.len() != y.len() {
        return Err(DspError::InvalidArgument("x and y must have the same length".into()));
    }
    if x.len() < 2 {
        return Err(DspError::TooShort { needed: 2, got: x.len() });
    }
    for w in x.windows(2) {
        if !(w[1] > w[0]) {
            return Err(DspError::InvalidArgument("x must be strictly increasing".into()));
        }
    }
    Ok(())
}

/// Index of the interval containing `xi` (clamped to the valid range).
fn locate(x: &[f64], xi: f64) -> usize {
    let n = x.len();
    if xi <= x[0] {
        return 0;
    }
    if xi >= x[n - 1] {
        return n - 2;
    }
    let mut lo = 0;
    let mut hi = n - 1;
    while hi - lo > 1 {
        let mid = (lo + hi) / 2;
        if x[mid] <= xi { lo = mid } else { hi = mid }
    }
    lo
}

pub fn linear(x: &[f64], y: &[f64], xq: &[f64]) -> DspResult<Vec<f64>> {
    check_knots(x, y)?;
    Ok(xq
        .iter()
        .map(|&q| {
            let i = locate(x, q);
            let t = (q - x[i]) / (x[i + 1] - x[i]);
            y[i] + t * (y[i + 1] - y[i])
        })
        .collect())
}

fn sign(v: f64) -> f64 {
    if v > 0.0 {
        1.0
    } else if v < 0.0 {
        -1.0
    } else {
        0.0
    }
}

fn edge_case(h0: f64, h1: f64, m0: f64, m1: f64) -> f64 {
    let d = ((2.0 * h0 + h1) * m0 - h0 * m1) / (h0 + h1);
    if sign(d) != sign(m0) {
        0.0
    } else if sign(m0) != sign(m1) && d.abs() > 3.0 * m0.abs() {
        3.0 * m0
    } else {
        d
    }
}

/// PCHIP derivatives at the knots (SciPy `PchipInterpolator._find_derivatives`).
pub fn pchip_derivatives(x: &[f64], y: &[f64]) -> Vec<f64> {
    let n = x.len();
    let hk: Vec<f64> = x.windows(2).map(|w| w[1] - w[0]).collect();
    let mk: Vec<f64> = (0..n - 1).map(|i| (y[i + 1] - y[i]) / hk[i]).collect();
    if n == 2 {
        return vec![mk[0], mk[0]];
    }
    let mut dk = vec![0.0; n];
    for i in 1..n - 1 {
        let (m_prev, m_next) = (mk[i - 1], mk[i]);
        let condition = sign(m_prev) != sign(m_next) || m_next == 0.0 || m_prev == 0.0;
        if condition {
            dk[i] = 0.0;
        } else {
            let w1 = 2.0 * hk[i] + hk[i - 1];
            let w2 = hk[i] + 2.0 * hk[i - 1];
            let whmean = (w1 / m_prev + w2 / m_next) / (w1 + w2);
            dk[i] = 1.0 / whmean;
        }
    }
    dk[0] = edge_case(hk[0], hk[1], mk[0], mk[1]);
    dk[n - 1] = edge_case(hk[n - 2], hk[n - 3], mk[n - 2], mk[n - 3]);
    dk
}

pub fn pchip(x: &[f64], y: &[f64], xq: &[f64]) -> DspResult<Vec<f64>> {
    check_knots(x, y)?;
    if x.len() == 2 {
        return linear(x, y, xq);
    }
    let d = pchip_derivatives(x, y);
    Ok(xq
        .iter()
        .map(|&q| {
            let i = locate(x, q);
            let h = x[i + 1] - x[i];
            let t = (q - x[i]) / h;
            let t2 = t * t;
            let t3 = t2 * t;
            let h00 = 2.0 * t3 - 3.0 * t2 + 1.0;
            let h10 = t3 - 2.0 * t2 + t;
            let h01 = -2.0 * t3 + 3.0 * t2;
            let h11 = t3 - t2;
            h00 * y[i] + h10 * h * d[i] + h01 * y[i + 1] + h11 * h * d[i + 1]
        })
        .collect())
}

pub fn nearest(x: &[f64], y: &[f64], xq: &[f64]) -> DspResult<Vec<f64>> {
    check_knots(x, y)?;
    Ok(xq
        .iter()
        .map(|&q| {
            let i = locate(x, q);
            if (q - x[i]).abs() <= (x[i + 1] - q).abs() { y[i] } else { y[i + 1] }
        })
        .collect())
}

pub fn previous(x: &[f64], y: &[f64], xq: &[f64]) -> DspResult<Vec<f64>> {
    check_knots(x, y)?;
    Ok(xq
        .iter()
        .map(|&q| {
            let i = locate(x, q);
            if q >= x[i + 1] { y[i + 1] } else { y[i] }
        })
        .collect())
}

pub fn next(x: &[f64], y: &[f64], xq: &[f64]) -> DspResult<Vec<f64>> {
    check_knots(x, y)?;
    Ok(xq
        .iter()
        .map(|&q| {
            let i = locate(x, q);
            if q <= x[i] { y[i] } else { y[i + 1] }
        })
        .collect())
}

/// Second derivatives `M` of a cubic spline at the knots. `natural` uses M[0] = M[n-1] = 0,
/// otherwise the not-a-knot conditions (third derivative continuous at x[1] and x[n-2]).
fn spline_second_derivatives(x: &[f64], y: &[f64], natural: bool) -> DspResult<Vec<f64>> {
    let n = x.len();
    let h: Vec<f64> = x.windows(2).map(|w| w[1] - w[0]).collect();
    // banded storage: lower (i, i-1), diag (i, i), upper (i, i+1), upper2 (i, i+2)
    let mut lower = vec![0.0; n];
    let mut diag = vec![0.0; n];
    let mut upper = vec![0.0; n];
    let mut upper2 = vec![0.0; n];
    let mut rhs = vec![0.0; n];
    for i in 1..n - 1 {
        lower[i] = h[i - 1];
        diag[i] = 2.0 * (h[i - 1] + h[i]);
        upper[i] = h[i];
        rhs[i] = 6.0 * ((y[i + 1] - y[i]) / h[i] - (y[i] - y[i - 1]) / h[i - 1]);
    }
    if natural || n < 4 {
        diag[0] = 1.0;
        diag[n - 1] = 1.0;
    } else {
        // not-a-knot at the start: h1 M0 - (h0 + h1) M1 + h0 M2 = 0 (three entries in row 0)
        diag[0] = h[1];
        upper[0] = -(h[0] + h[1]);
        upper2[0] = h[0];
        // not-a-knot at the end: h[n-2] M[n-3] - (h[n-3] + h[n-2]) M[n-2] + h[n-3] M[n-1] = 0;
        // its M[n-3] entry is removed by subtracting (h[n-2] / h[n-3]) × row n-2, which keeps the
        // system tridiagonal without changing its solution
        let f = h[n - 2] / h[n - 3];
        lower[n - 1] = -(h[n - 3] + h[n - 2]) - f * diag[n - 2];
        diag[n - 1] = h[n - 3] - f * upper[n - 2];
        rhs[n - 1] = -f * rhs[n - 2];
    }
    solve_tridiagonal(&lower, &diag, &upper, &upper2, &rhs)
}

fn spline_eval(x: &[f64], y: &[f64], m: &[f64], xq: &[f64]) -> Vec<f64> {
    let eval = |q: f64| {
        let i = locate(x, q);
        let h = x[i + 1] - x[i];
        let a = (x[i + 1] - q) / h;
        let b = (q - x[i]) / h;
        a * y[i] + b * y[i + 1] + ((a * a * a - a) * m[i] + (b * b * b - b) * m[i + 1]) * h * h / 6.0
    };
    // long query grids (whole recordings) are evaluated on all cores
    if xq.len() >= 20_000 {
        use rayon::prelude::*;
        xq.par_iter().map(|&q| eval(q)).collect()
    } else {
        xq.iter().map(|&q| eval(q)).collect()
    }
}

/// Cubic spline interpolation (not-a-knot, as SciPy `CubicSpline`).
pub fn cubic_spline(x: &[f64], y: &[f64], xq: &[f64]) -> DspResult<Vec<f64>> {
    check_knots(x, y)?;
    if x.len() < 3 {
        return linear(x, y, xq);
    }
    if x.len() == 3 {
        // not-a-knot with three points is the parabola through them
        return lagrange(x, y, xq);
    }
    let m = spline_second_derivatives(x, y, false)?;
    Ok(spline_eval(x, y, &m, xq))
}

/// Natural cubic spline (zero curvature at the ends).
pub fn natural_spline(x: &[f64], y: &[f64], xq: &[f64]) -> DspResult<Vec<f64>> {
    check_knots(x, y)?;
    if x.len() < 3 {
        return linear(x, y, xq);
    }
    let m = spline_second_derivatives(x, y, true)?;
    Ok(spline_eval(x, y, &m, xq))
}

/// Akima's 1970 interpolant (SciPy `Akima1DInterpolator`).
pub fn akima(x: &[f64], y: &[f64], xq: &[f64]) -> DspResult<Vec<f64>> {
    check_knots(x, y)?;
    let n = x.len();
    if n < 3 {
        return linear(x, y, xq);
    }
    // slopes with two extrapolated values at each end
    let mut m = vec![0.0; n + 3];
    for i in 0..n - 1 {
        m[i + 2] = (y[i + 1] - y[i]) / (x[i + 1] - x[i]);
    }
    m[1] = 2.0 * m[2] - m[3];
    m[0] = 2.0 * m[1] - m[2];
    m[n + 1] = 2.0 * m[n] - m[n - 1];
    m[n + 2] = 2.0 * m[n + 1] - m[n];
    let mut t = vec![0.0; n];
    for i in 0..n {
        let w1 = (m[i + 3] - m[i + 2]).abs();
        let w2 = (m[i + 1] - m[i]).abs();
        t[i] = if w1 + w2 == 0.0 { 0.5 * (m[i + 1] + m[i + 2]) } else { (w1 * m[i + 1] + w2 * m[i + 2]) / (w1 + w2) };
    }
    Ok(xq
        .iter()
        .map(|&q| {
            let i = locate(x, q);
            let h = x[i + 1] - x[i];
            let s = (q - x[i]) / h;
            let s2 = s * s;
            let s3 = s2 * s;
            let h00 = 2.0 * s3 - 3.0 * s2 + 1.0;
            let h10 = s3 - 2.0 * s2 + s;
            let h01 = -2.0 * s3 + 3.0 * s2;
            let h11 = s3 - s2;
            h00 * y[i] + h10 * h * t[i] + h01 * y[i + 1] + h11 * h * t[i + 1]
        })
        .collect())
}

/// Lagrange polynomial through all knots (barycentric form).
pub fn lagrange(x: &[f64], y: &[f64], xq: &[f64]) -> DspResult<Vec<f64>> {
    check_knots(x, y)?;
    let n = x.len();
    if n > 40 {
        return Err(DspError::InvalidArgument("Lagrange interpolation through more than 40 points is numerically unstable; use a spline".into()));
    }
    let mut w = vec![1.0; n];
    for j in 0..n {
        for k in 0..n {
            if k != j {
                w[j] /= x[j] - x[k];
            }
        }
    }
    Ok(xq
        .iter()
        .map(|&q| {
            if let Some(j) = x.iter().position(|v| *v == q) {
                return y[j];
            }
            let mut num = 0.0;
            let mut den = 0.0;
            for j in 0..n {
                let t = w[j] / (q - x[j]);
                num += t * y[j];
                den += t;
            }
            num / den
        })
        .collect())
}

/// Number of knots on each side used by [`sinc_interp`] (Lanczos window).
pub const SINC_HALF_WIDTH: usize = 64;

/// Whittaker–Shannon reconstruction `Σ y[k] sinc((q − x[k]) / Δ)` for evenly spaced knots,
/// windowed to the nearest `SINC_HALF_WIDTH` knots on each side with a Lanczos taper so that the
/// cost is linear in the number of query points (the full sum would be O(n·m)).
pub fn sinc_interp(x: &[f64], y: &[f64], xq: &[f64]) -> DspResult<Vec<f64>> {
    check_knots(x, y)?;
    let n = x.len();
    let dt = (x[n - 1] - x[0]) / (n as f64 - 1.0);
    let half = SINC_HALF_WIDTH as f64;
    Ok(xq
        .iter()
        .map(|&q| {
            let centre = ((q - x[0]) / dt).round();
            let k0 = (centre - half).max(0.0) as usize;
            let k1 = ((centre + half) as usize).min(n - 1);
            (k0..=k1)
                .map(|k| {
                    let u = (q - x[k]) / dt;
                    y[k] * crate::sinc(u) * crate::sinc(u / half)
                })
                .sum()
        })
        .collect())
}

pub fn interpolate(x: &[f64], y: &[f64], xq: &[f64], method: Interpolation) -> DspResult<Vec<f64>> {
    match method {
        Interpolation::Nearest => nearest(x, y, xq),
        Interpolation::Previous => previous(x, y, xq),
        Interpolation::Next => next(x, y, xq),
        Interpolation::Linear => linear(x, y, xq),
        Interpolation::MonotoneCubic => pchip(x, y, xq),
        Interpolation::CubicSpline => cubic_spline(x, y, xq),
        Interpolation::NaturalSpline => natural_spline(x, y, xq),
        Interpolation::Akima => akima(x, y, xq),
        Interpolation::Lagrange => lagrange(x, y, xq),
        Interpolation::Sinc => sinc_interp(x, y, xq),
    }
}

// ---------------------------------------------------------------------------------------------
// Smoothing spline (csaps)

/// Solve a symmetric positive-definite pentadiagonal system (diagonal `d`, first off-diagonal
/// `e`, second off-diagonal `f`) by banded Cholesky.
fn solve_banded_spd(d: &[f64], e: &[f64], f: &[f64], rhs: &[f64]) -> DspResult<Vec<f64>> {
    let n = d.len();
    let mut l0 = vec![0.0; n]; // diagonal of L
    let mut l1 = vec![0.0; n]; // L[i+1][i]
    let mut l2 = vec![0.0; n]; // L[i+2][i]
    for i in 0..n {
        let mut v = d[i];
        if i >= 1 {
            v -= l1[i - 1] * l1[i - 1];
        }
        if i >= 2 {
            v -= l2[i - 2] * l2[i - 2];
        }
        if v <= 0.0 {
            return Err(DspError::InvalidArgument("smoothing spline system is not positive definite".into()));
        }
        l0[i] = v.sqrt();
        if i + 1 < n {
            let mut s = e[i];
            if i >= 1 {
                s -= l1[i - 1] * l2[i - 1];
            }
            l1[i] = s / l0[i];
        }
        if i + 2 < n {
            l2[i] = f[i] / l0[i];
        }
    }
    // forward substitution L z = rhs
    let mut z = vec![0.0; n];
    for i in 0..n {
        let mut s = rhs[i];
        if i >= 1 {
            s -= l1[i - 1] * z[i - 1];
        }
        if i >= 2 {
            s -= l2[i - 2] * z[i - 2];
        }
        z[i] = s / l0[i];
    }
    // back substitution Lᵀ x = z
    let mut x = vec![0.0; n];
    for i in (0..n).rev() {
        let mut s = z[i];
        if i + 1 < n {
            s -= l1[i] * x[i + 1];
        }
        if i + 2 < n {
            s -= l2[i] * x[i + 2];
        }
        x[i] = s / l0[i];
    }
    Ok(x)
}

/// A fitted smoothing spline: knot values and second derivatives.
#[derive(Debug, Clone, PartialEq)]
pub struct SmoothingSpline {
    pub x: Vec<f64>,
    pub values: Vec<f64>,
    pub second_derivatives: Vec<f64>,
    pub p: f64,
}

impl SmoothingSpline {
    pub fn eval(&self, xq: &[f64]) -> Vec<f64> {
        let n = self.x.len();
        xq.iter()
            .map(|&q| {
                let i = self.x.partition_point(|v| *v <= q).clamp(1, n - 1) - 1;
                let h = self.x[i + 1] - self.x[i];
                let a = self.x[i + 1] - q;
                let b = q - self.x[i];
                let (g0, g1) = (self.values[i], self.values[i + 1]);
                let (m0, m1) = (self.second_derivatives[i], self.second_derivatives[i + 1]);
                m0 * a * a * a / (6.0 * h) + m1 * b * b * b / (6.0 * h) + (g0 / h - m0 * h / 6.0) * a + (g1 / h - m1 * h / 6.0) * b
            })
            .collect()
    }
}

/// Cubic smoothing spline (`csaps`): minimises p·Σw(y − s)² + (1 − p)·∫s''². `p = None` picks the
/// value that balances the two terms. `weights = None` means equal weights.
pub fn csaps(x: &[f64], y: &[f64], p: Option<f64>, weights: Option<&[f64]>) -> DspResult<SmoothingSpline> {
    let n = x.len().min(y.len());
    if n < 3 {
        return Err(DspError::TooShort { needed: 3, got: n });
    }
    if x.windows(2).any(|w| w[1] <= w[0]) {
        return Err(DspError::InvalidArgument("csaps needs strictly increasing x".into()));
    }
    let w: Vec<f64> = weights.map(|v| v[..n].iter().map(|a| a.max(1e-12)).collect()).unwrap_or_else(|| vec![1.0; n]);
    let h: Vec<f64> = x.windows(2).map(|v| v[1] - v[0]).collect();
    let m = n - 2;
    // R: tridiagonal (h_i + h_{i+1})/3, h_{i+1}/6
    let r_diag: Vec<f64> = (0..m).map(|i| (h[i] + h[i + 1]) / 3.0).collect();
    let r_off: Vec<f64> = (0..m.saturating_sub(1)).map(|i| h[i + 1] / 6.0).collect();
    // QᵀW⁻¹Q: pentadiagonal; column i of Q has entries at rows i, i+1, i+2: 1/h_i, −(1/h_i + 1/h_{i+1}), 1/h_{i+1}
    let q_col = |i: usize| -> [f64; 3] { [1.0 / h[i], -(1.0 / h[i] + 1.0 / h[i + 1]), 1.0 / h[i + 1]] };
    let mut qq_diag = vec![0.0; m];
    let mut qq_off1 = vec![0.0; m.saturating_sub(1)];
    let mut qq_off2 = vec![0.0; m.saturating_sub(2)];
    for i in 0..m {
        let qi = q_col(i);
        qq_diag[i] = (0..3).map(|k| qi[k] * qi[k] / w[i + k]).sum();
        if i + 1 < m {
            let qj = q_col(i + 1);
            qq_off1[i] = qi[1] * qj[0] / w[i + 1] + qi[2] * qj[1] / w[i + 2];
        }
        if i + 2 < m {
            let qj = q_col(i + 2);
            qq_off2[i] = qi[2] * qj[0] / w[i + 2];
        }
    }
    let p = p
        .unwrap_or_else(|| {
            let tr_r: f64 = r_diag.iter().sum();
            let tr_q: f64 = qq_diag.iter().sum();
            1.0 / (1.0 + tr_r / (6.0 * tr_q))
        })
        .clamp(0.0, 1.0);
    let qty: Vec<f64> = (0..m)
        .map(|i| {
            let qi = q_col(i);
            qi[0] * y[i] + qi[1] * y[i + 1] + qi[2] * y[i + 2]
        })
        .collect();
    let d: Vec<f64> = (0..m).map(|i| p * r_diag[i] + (1.0 - p) * qq_diag[i]).collect();
    let e: Vec<f64> = (0..m.saturating_sub(1)).map(|i| p * r_off[i] + (1.0 - p) * qq_off1[i]).collect();
    let f: Vec<f64> = (0..m.saturating_sub(2)).map(|i| (1.0 - p) * qq_off2[i]).collect();
    let rhs: Vec<f64> = qty.iter().map(|v| p * v).collect();
    let gamma = solve_banded_spd(&d, &e, &f, &rhs)?;
    // g = y − ((1 − p)/p) W⁻¹ Q γ
    let factor = if p > 0.0 { (1.0 - p) / p } else { 0.0 };
    let mut values = y[..n].to_vec();
    if p > 0.0 {
        for i in 0..m {
            let qi = q_col(i);
            for k in 0..3 {
                values[i + k] -= factor * qi[k] * gamma[i] / w[i + k];
            }
        }
    } else {
        // p = 0: the least-squares straight line
        let coef = crate::smooth::polyfit(&x[..n], &y[..n], 1);
        values = x[..n].iter().map(|v| coef[0] + coef[1] * v).collect();
    }
    let mut second = vec![0.0; n];
    second[1..n - 1].copy_from_slice(&gamma);
    Ok(SmoothingSpline { x: x[..n].to_vec(), values, second_derivatives: second, p })
}

/// The smoothing spline whose stiffness predicts left-out points best. Every second point is left
/// out, once the even and once the odd ones; the stiffness with the smallest error is then used for
/// all points. It adapts to the noise, where the rule of `csaps` only looks at the spacing.
pub fn csaps_cross_validated(x: &[f64], y: &[f64]) -> DspResult<SmoothingSpline> {
    let n = x.len().min(y.len());
    if n < 12 {
        return csaps(x, y, None, None);
    }
    let half = |odd: usize| -> (Vec<f64>, Vec<f64>) { (0..n).filter(|i| i % 2 == odd).map(|i| (x[i], y[i])).unzip() };
    let halves = [half(0), half(1)];
    // `stiffness` is (1 - p) / p; half the points need half of it for the same curve
    let error = |stiffness: f64| -> f64 {
        let mut sum = 0.0;
        for (use_, test) in [(0, 1), (1, 0)] {
            let (xs, ys) = &halves[use_];
            let Ok(s) = csaps(xs, ys, Some(1.0 / (1.0 + 0.5 * stiffness)), None) else { return f64::INFINITY };
            let (xt, yt) = &halves[test];
            // no guess beyond the first and the last point
            let inside: Vec<usize> = (0..xt.len()).filter(|i| xt[*i] >= xs[0] && xt[*i] <= xs[xs.len() - 1]).collect();
            let guess = s.eval(&inside.iter().map(|i| xt[*i]).collect::<Vec<_>>());
            sum += inside.iter().zip(&guess).map(|(i, g)| (yt[*i] - g).powi(2)).sum::<f64>();
        }
        sum
    };
    let spacing = (x[n - 1] - x[0]) / (n - 1) as f64;
    let mut best = (0.0, f64::INFINITY);
    // whole powers of ten first, then finer steps around the best one
    for (centre, step, count) in [(5.0, 1.0, 8i32), (f64::NAN, 0.2, 4)] {
        let centre = if centre.is_nan() { best.0 } else { centre };
        for k in -count..=count {
            let power = centre + step * k as f64;
            let e = error(spacing.powi(3) * 10f64.powf(power));
            if e < best.1 {
                best = (power, e);
            }
        }
    }
    let stiffness = spacing.powi(3) * 10f64.powf(best.0);
    csaps(x, y, Some(1.0 / (1.0 + stiffness)), None)
}

#[cfg(test)]
mod tests {
    use super::*;

    /// The chosen stiffness removes noise and keeps the curve.
    #[test]
    fn cross_validation_finds_a_smooth_curve() {
        let x: Vec<f64> = (0..400).map(|i| 0.05 * i as f64).collect();
        let truth: Vec<f64> = x.iter().map(|t| 2.0 + 3.0 * (-t / 4.0).exp()).collect();
        // independent noise from a linear congruential sequence, spread about 0.2
        let mut state = 12345u64;
        let mut noise = || {
            state = state.wrapping_mul(6364136223846793005).wrapping_add(1442695040888963407);
            0.7 * ((state >> 33) as f64 / (1u64 << 31) as f64 - 0.5)
        };
        let y: Vec<f64> = truth.iter().map(|v| v + noise()).collect();
        let rms = |a: &[f64]| (a.iter().zip(&truth).map(|(p, q)| (p - q).powi(2)).sum::<f64>() / a.len() as f64).sqrt();
        let s = csaps_cross_validated(&x, &y).unwrap();
        assert!(rms(&s.eval(&x)) < 0.25 * rms(&y), "{} {}", rms(&s.eval(&x)), rms(&y));
        // without noise the curve goes through the points
        let s = csaps_cross_validated(&x, &truth).unwrap();
        assert!(rms(&s.eval(&x)) < 1e-4);
    }

    #[test]
    fn linear_midpoints() {
        let y = linear(&[0.0, 1.0, 2.0], &[0.0, 10.0, 0.0], &[0.5, 1.5]).unwrap();
        assert_eq!(y, vec![5.0, 5.0]);
    }

    #[test]
    fn pchip_passes_through_knots_and_is_monotone() {
        let x = [0.0, 1.0, 2.0, 3.0, 4.0];
        let y = [0.0, 1.0, 1.0, 2.0, 5.0];
        let v = pchip(&x, &y, &x).unwrap();
        for (a, b) in v.iter().zip(&y) {
            assert!((a - b).abs() < 1e-12);
        }
        let q: Vec<f64> = (0..400).map(|i| i as f64 / 100.0).collect();
        let v = pchip(&x, &y, &q).unwrap();
        for w in v.windows(2) {
            assert!(w[1] >= w[0] - 1e-12);
        }
    }

    #[test]
    fn splines_match_scipy() {
        let x = [0.0, 1.0, 2.5, 3.0, 4.2, 5.0];
        let y = [0.0, 0.8, -0.3, 1.1, 2.0, 0.5];
        let q = [0.5, 1.7, 2.9, 3.6, 4.9];
        // scipy.interpolate.CubicSpline(x, y)(q)  (not-a-knot)
        let want = [1.0418693693693695, -0.3000392792792792, 0.8117774774774772, 2.1077912162162167, 0.7568675957207198];
        let got = cubic_spline(&x, &y, &q).unwrap();
        for (g, w) in got.iter().zip(want) {
            assert!((g - w).abs() < 1e-9, "{g} vs {w}");
        }
        // scipy.interpolate.Akima1DInterpolator(x, y)(q)
        let want_akima = [0.5538377192982455, 0.23616263293893647, 0.8629334524970889, 1.8537328229360388, 0.8041093958890362];
        let got = akima(&x, &y, &q).unwrap();
        for (g, w) in got.iter().zip(want_akima) {
            assert!((g - w).abs() < 1e-9, "akima {g} vs {w}");
        }
        // scipy.interpolate.CubicSpline(x, y, bc_type='natural')(q)
        let want_nat = [0.6512868170176438, -0.13293708130441206, 0.806098254600645, 2.136673306772909, 0.7246610433266922];
        let got = natural_spline(&x, &y, &q).unwrap();
        for (g, w) in got.iter().zip(want_nat) {
            assert!((g - w).abs() < 1e-9, "natural {g} vs {w}");
        }
        let l = lagrange(&[0.0, 1.0, 2.0], &[1.0, 3.0, 9.0], &[1.5]).unwrap();
        assert!((l[0] - 5.5).abs() < 1e-12); // y = 2x² + 1 → 5.5
        let n = nearest(&[0.0, 1.0, 2.0], &[5.0, 6.0, 7.0], &[0.4, 0.6, 1.9]).unwrap();
        assert_eq!(n, vec![5.0, 6.0, 7.0]);
        let p = previous(&[0.0, 1.0, 2.0], &[5.0, 6.0, 7.0], &[0.4, 1.0, 1.9]).unwrap();
        assert_eq!(p, vec![5.0, 6.0, 6.0]);
        let xs: Vec<f64> = (0..64).map(|i| i as f64 / 32.0).collect();
        let ys: Vec<f64> = xs.iter().map(|t| (2.0 * std::f64::consts::PI * 2.0 * t).sin()).collect();
        let si = sinc_interp(&xs, &ys, &[0.515]).unwrap();
        assert!((si[0] - (2.0 * std::f64::consts::PI * 2.0 * 0.515).sin()).abs() < 1e-2, "{}", si[0]);
    }

    #[test]
    fn smoothing_spline_interpolates_and_smooths() {
        let x: Vec<f64> = (0..60).map(|i| i as f64 * 0.1).collect();
        let clean: Vec<f64> = x.iter().map(|v| (v * 1.3).sin()).collect();
        let mut noisy = clean.clone();
        for (i, v) in noisy.iter_mut().enumerate() {
            *v += 0.1 * ((i * 7919) % 13) as f64 / 13.0 - 0.05;
        }
        let s1 = csaps(&x, &noisy, Some(1.0), None).unwrap();
        let back = s1.eval(&x);
        assert!(x.iter().zip(&back).zip(&noisy).all(|((_, b), n)| (b - n).abs() < 1e-9), "p = 1 must interpolate");
        let s0 = csaps(&x, &noisy, Some(0.0), None).unwrap();
        let line = s0.eval(&x);
        let coef = crate::smooth::polyfit(&x, &noisy, 1);
        assert!((line[10] - (coef[0] + coef[1] * x[10])).abs() < 1e-9, "p = 0 must be the least-squares line");
        let s = csaps(&x, &noisy, Some(0.995), None).unwrap();
        let smooth = s.eval(&x);
        let err_noisy: f64 = noisy.iter().zip(&clean).map(|(a, b)| (a - b).powi(2)).sum();
        let err_smooth: f64 = smooth.iter().zip(&clean).map(|(a, b)| (a - b).powi(2)).sum();
        assert!(err_smooth < 0.5 * err_noisy, "noisy {err_noisy} smooth {err_smooth}");
        let auto = csaps(&x, &noisy, None, None).unwrap();
        assert!(auto.p > 0.0 && auto.p < 1.0);
        let mid = s.eval(&[0.55]);
        assert!((mid[0] - (0.55f64 * 1.3).sin()).abs() < 0.1);
    }
}
