//! Small dense linear algebra for the engine: solving, least squares, symmetric eigenproblems,
//! PCA, FastICA, Levinson–Durbin recursion, k-means and tridiagonal eigenpairs (for DPSS tapers).
//!
//! Matrices are row-major `Mat { rows, cols, data }`. Sizes are "number of channels" small, so
//! simple O(n³) algorithms are used deliberately: they are easy to audit against the textbook.

use crate::ByValue;
use crate::{DspError, DspResult};
use serde::{Deserialize, Serialize};

/// Sum of the products of two lists. Eight sums run beside each other, which processors do at once.
pub fn dot(a: &[f64], b: &[f64]) -> f64 {
    let n = a.len().min(b.len());
    let (a, b) = (&a[..n], &b[..n]);
    let mut lanes = [0.0; 8];
    let (whole_a, rest_a) = a.split_at(n - n % 8);
    let (whole_b, rest_b) = b.split_at(n - n % 8);
    for (x, y) in whole_a.chunks_exact(8).zip(whole_b.chunks_exact(8)) {
        for k in 0..8 {
            lanes[k] += x[k] * y[k];
        }
    }
    lanes.iter().sum::<f64>() + rest_a.iter().zip(rest_b).map(|(x, y)| x * y).sum::<f64>()
}

/// Add `f` times `x` to `y`.
pub fn axpy(f: f64, x: &[f64], y: &mut [f64]) {
    for (y, x) in y.iter_mut().zip(x) {
        *y += f * x;
    }
}

/// Turn two columns (or rows) in the plane that they span.
pub(crate) fn rotate(a: &mut [f64], b: &mut [f64], c: f64, s: f64) {
    for (x, y) in a.iter_mut().zip(b) {
        (*x, *y) = (c * *x - s * *y, s * *x + c * *y);
    }
}

#[derive(Debug, Clone, PartialEq, Serialize, Deserialize, Default)]
pub struct Mat {
    pub rows: usize,
    pub cols: usize,
    pub data: Vec<f64>,
}

impl Mat {
    pub fn zeros(rows: usize, cols: usize) -> Mat {
        Mat { rows, cols, data: vec![0.0; rows * cols] }
    }

    pub fn identity(n: usize) -> Mat {
        let mut m = Mat::zeros(n, n);
        for i in 0..n {
            m.set(i, i, 1.0);
        }
        m
    }

    /// Build from rows; all rows must have the same length.
    pub fn from_rows(rows: &[Vec<f64>]) -> Mat {
        let r = rows.len();
        let c = rows.first().map(|v| v.len()).unwrap_or(0);
        let mut data = Vec::with_capacity(r * c);
        for row in rows {
            data.extend(row.iter().copied().chain(std::iter::repeat(0.0)).take(c));
        }
        Mat { rows: r, cols: c, data }
    }

    /// Channels as columns: `channels[j]` becomes column `j` (observations × variables).
    pub fn from_columns(columns: &[Vec<f64>]) -> Mat {
        let c = columns.len();
        let r = columns.iter().map(|v| v.len()).min().unwrap_or(0);
        let mut m = Mat::zeros(r, c);
        for (j, col) in columns.iter().enumerate() {
            for i in 0..r {
                m.set(i, j, col[i]);
            }
        }
        m
    }

    #[inline]
    pub fn get(&self, i: usize, j: usize) -> f64 {
        self.data[i * self.cols + j]
    }

    #[inline]
    pub fn set(&mut self, i: usize, j: usize, v: f64) {
        self.data[i * self.cols + j] = v;
    }

    pub fn row(&self, i: usize) -> &[f64] {
        &self.data[i * self.cols..(i + 1) * self.cols]
    }

    pub fn column(&self, j: usize) -> Vec<f64> {
        (0..self.rows).map(|i| self.get(i, j)).collect()
    }

    pub fn transpose(&self) -> Mat {
        let mut t = Mat::zeros(self.cols, self.rows);
        for i in 0..self.rows {
            for j in 0..self.cols {
                t.set(j, i, self.get(i, j));
            }
        }
        t
    }

    pub fn matmul(&self, other: &Mat) -> DspResult<Mat> {
        if self.cols != other.rows {
            return Err(DspError::InvalidArgument(format!("matmul shape mismatch {}x{} · {}x{}", self.rows, self.cols, other.rows, other.cols)));
        }
        let mut out = Mat::zeros(self.rows, other.cols);
        if other.cols == 0 {
            return Ok(out);
        }
        for (i, line) in out.data.chunks_exact_mut(other.cols).enumerate() {
            for (k, a) in self.row(i).iter().enumerate() {
                if *a != 0.0 {
                    axpy(*a, other.row(k), line);
                }
            }
        }
        Ok(out)
    }

    pub fn mul_vec(&self, v: &[f64]) -> Vec<f64> {
        (0..self.rows).map(|i| dot(self.row(i), v)).collect()
    }

    /// Two different rows at once, for changing them together.
    pub(crate) fn two_rows(&mut self, p: usize, q: usize) -> (&mut [f64], &mut [f64]) {
        debug_assert!(p < q);
        let (head, tail) = self.data.split_at_mut(q * self.cols);
        (&mut head[p * self.cols..(p + 1) * self.cols], &mut tail[..self.cols])
    }

    pub fn scale(&mut self, s: f64) {
        for v in &mut self.data {
            *v *= s;
        }
    }

    pub fn frobenius(&self) -> f64 {
        self.data.iter().map(|v| v * v).sum::<f64>().sqrt()
    }
}

/// Solve `A x = b` by Gaussian elimination with partial pivoting.
pub fn solve(a: &Mat, b: &[f64]) -> DspResult<Vec<f64>> {
    let n = a.rows;
    if a.cols != n || b.len() != n {
        return Err(DspError::InvalidArgument("solve needs a square matrix and a matching vector".into()));
    }
    let mut m = a.clone();
    let mut x = b.to_vec();
    for col in 0..n {
        let mut piv = col;
        for r in col + 1..n {
            if m.get(r, col).abs() > m.get(piv, col).abs() {
                piv = r;
            }
        }
        if m.get(piv, col).abs() < 1e-300 {
            return Err(DspError::InvalidArgument("matrix is singular".into()));
        }
        if piv != col {
            for j in 0..n {
                let t = m.get(col, j);
                m.set(col, j, m.get(piv, j));
                m.set(piv, j, t);
            }
            x.swap(col, piv);
        }
        let d = m.get(col, col);
        for r in col + 1..n {
            let f = m.get(r, col) / d;
            if f == 0.0 {
                continue;
            }
            for j in col..n {
                let v = m.get(r, j) - f * m.get(col, j);
                m.set(r, j, v);
            }
            x[r] -= f * x[col];
        }
    }
    for i in (0..n).rev() {
        let mut s = x[i];
        for j in i + 1..n {
            s -= m.get(i, j) * x[j];
        }
        x[i] = s / m.get(i, i);
    }
    Ok(x)
}

pub fn inverse(a: &Mat) -> DspResult<Mat> {
    let n = a.rows;
    let mut out = Mat::zeros(n, n);
    for j in 0..n {
        let mut e = vec![0.0; n];
        e[j] = 1.0;
        let col = solve(a, &e)?;
        for i in 0..n {
            out.set(i, j, col[i]);
        }
    }
    Ok(out)
}

/// Least squares `min ‖A x − b‖` by Householder QR (A is m×n with m ≥ n).
pub fn lstsq(a: &Mat, b: &[f64]) -> DspResult<Vec<f64>> {
    let (m, n) = (a.rows, a.cols);
    if b.len() != m || m < n {
        return Err(DspError::InvalidArgument("lstsq needs more observations than unknowns".into()));
    }
    let mut r = a.clone();
    let mut y = b.to_vec();
    for k in 0..n {
        let mut norm = 0.0;
        for i in k..m {
            norm += r.get(i, k) * r.get(i, k);
        }
        let norm = norm.sqrt();
        if norm == 0.0 {
            continue;
        }
        let alpha = if r.get(k, k) > 0.0 { -norm } else { norm };
        let mut v: Vec<f64> = (0..m).map(|i| if i < k { 0.0 } else { r.get(i, k) }).collect();
        v[k] -= alpha;
        let vnorm2: f64 = v.iter().map(|x| x * x).sum();
        if vnorm2 == 0.0 {
            continue;
        }
        for j in k..n {
            let dot: f64 = (k..m).map(|i| v[i] * r.get(i, j)).sum();
            let f = 2.0 * dot / vnorm2;
            for i in k..m {
                let val = r.get(i, j) - f * v[i];
                r.set(i, j, val);
            }
        }
        let dot: f64 = (k..m).map(|i| v[i] * y[i]).sum();
        let f = 2.0 * dot / vnorm2;
        for i in k..m {
            y[i] -= f * v[i];
        }
    }
    let mut x = vec![0.0; n];
    for i in (0..n).rev() {
        let mut s = y[i];
        for j in i + 1..n {
            s -= r.get(i, j) * x[j];
        }
        let d = r.get(i, i);
        x[i] = if d.abs() < 1e-300 { 0.0 } else { s / d };
    }
    Ok(x)
}

/// Eigen-decomposition of a symmetric matrix by cyclic Jacobi rotations.
/// Returns eigenvalues in descending order and the matching eigenvectors as columns.
pub fn symmetric_eigen(a: &Mat) -> DspResult<(Vec<f64>, Mat)> {
    let n = a.rows;
    if a.cols != n {
        return Err(DspError::InvalidArgument("eigen needs a square matrix".into()));
    }
    if !a.frobenius().is_finite() {
        return Err(DspError::InvalidArgument("eigen needs finite numbers: the matrix holds missing or infinite values".into()));
    }
    let mut m = a.clone();
    // the eigenvectors, one in each row
    let mut v = Mat::identity(n);
    // what counts as nothing depends on the size of the matrix: a signal in volts has covariances of
    // 1e-12 and is no less a signal than one in microvolts
    let nothing = 1e-16 * a.frobenius();
    for _sweep in 0..100 {
        let mut turned = false;
        for p in 0..n {
            for q in p + 1..n {
                let apq = m.get(p, q);
                if !(apq.abs() > nothing) {
                    continue;
                }
                turned = true;
                let (app, aqq) = (m.get(p, p), m.get(q, q));
                let theta = (aqq - app) / (2.0 * apq);
                let t = theta.signum() / (theta.abs() + (theta * theta + 1.0).sqrt());
                let t = if theta == 0.0 { 1.0 } else { t };
                let c = 1.0 / (t * t + 1.0).sqrt();
                let s = t * c;
                // both rows are turned and, because the matrix stays symmetric, copied to the columns
                let (row_p, row_q) = m.two_rows(p, q);
                rotate(row_p, row_q, c, s);
                for k in 0..n {
                    m.data[k * n + p] = m.data[p * n + k];
                    m.data[k * n + q] = m.data[q * n + k];
                }
                m.set(p, p, app - t * apq);
                m.set(q, q, aqq + t * apq);
                m.set(p, q, 0.0);
                m.set(q, p, 0.0);
                let (vector_p, vector_q) = v.two_rows(p, q);
                rotate(vector_p, vector_q, c, s);
            }
        }
        if !turned {
            break;
        }
    }
    let mut order: Vec<usize> = (0..n).collect();
    order.sort_by(|a, b| m.get(*b, *b).by_value(&m.get(*a, *a)));
    let values: Vec<f64> = order.iter().map(|&i| m.get(i, i)).collect();
    let mut vectors = Mat::zeros(n, n);
    for (newj, &oldj) in order.iter().enumerate() {
        for i in 0..n {
            vectors.set(i, newj, v.get(oldj, i));
        }
    }
    Ok((values, vectors))
}

/// Covariance matrix of channels (variables), each a vector of observations (ddof = 1).
pub fn covariance_matrix(channels: &[Vec<f64>]) -> Mat {
    let k = channels.len();
    let n = channels.iter().map(|c| c.len()).min().unwrap_or(0);
    let centred: Vec<Vec<f64>> = channels
        .iter()
        .map(|c| {
            let mean = c[..n].iter().sum::<f64>() / n.max(1) as f64;
            c[..n].iter().map(|v| v - mean).collect()
        })
        .collect();
    let mut cov = Mat::zeros(k, k);
    for i in 0..k {
        for j in i..k {
            let v = dot(&centred[i], &centred[j]) / (n.max(2) - 1) as f64;
            cov.set(i, j, v);
            cov.set(j, i, v);
        }
    }
    cov
}

/// Correlation matrix of channels.
pub fn correlation_matrix(channels: &[Vec<f64>]) -> Mat {
    let cov = covariance_matrix(channels);
    let k = cov.rows;
    let mut out = Mat::zeros(k, k);
    for i in 0..k {
        for j in 0..k {
            let d = (cov.get(i, i) * cov.get(j, j)).sqrt();
            out.set(i, j, if d > 0.0 { cov.get(i, j) / d } else { 0.0 });
        }
    }
    out
}

#[derive(Debug, Clone, PartialEq, Serialize, Deserialize, Default)]
pub struct Pca {
    /// Loadings: `components.get(i, c)` is channel i's weight in component c.
    pub components: Mat,
    pub explained_variance: Vec<f64>,
    pub explained_ratio: Vec<f64>,
    /// Component scores (time courses), one vector per component.
    pub scores: Vec<Vec<f64>>,
    pub means: Vec<f64>,
}

/// The channels, each without its mean and times its weight, added up.
fn weighted_sum(channels: &[Vec<f64>], means: &[f64], weights: &[f64], n: usize) -> Vec<f64> {
    let shift: f64 = means.iter().zip(weights).map(|(m, w)| m * w).sum();
    let mut out = vec![-shift; n];
    for (c, w) in channels.iter().zip(weights) {
        axpy(*w, &c[..n], &mut out);
    }
    out
}

/// Principal component analysis of channels (each a vector of samples).
pub fn pca(channels: &[Vec<f64>], n_components: usize) -> DspResult<Pca> {
    if channels.len() < 2 {
        return Err(DspError::InvalidArgument("PCA needs at least two channels".into()));
    }
    let n = channels.iter().map(|c| c.len()).min().unwrap_or(0);
    let means: Vec<f64> = channels.iter().map(|c| c[..n].iter().sum::<f64>() / n.max(1) as f64).collect();
    let cov = covariance_matrix(channels);
    let (values, vectors) = symmetric_eigen(&cov)?;
    let total: f64 = values.iter().map(|v| v.max(0.0)).sum::<f64>().max(1e-300);
    let nc = n_components.max(1).min(channels.len());
    let mut scores = Vec::with_capacity(nc);
    for c in 0..nc {
        scores.push(weighted_sum(channels, &means, &vectors.column(c), n));
    }
    Ok(Pca {
        components: vectors,
        explained_variance: values.clone(),
        explained_ratio: values.iter().map(|v| v.max(0.0) / total).collect(),
        scores,
        means,
    })
}

#[derive(Debug, Clone, PartialEq, Serialize, Deserialize, Default)]
pub struct Ica {
    /// Unmixing matrix W (components × channels): S = W · X.
    pub unmixing: Mat,
    /// Mixing matrix A (channels × components): X ≈ A · S.
    pub mixing: Mat,
    pub sources: Vec<Vec<f64>>,
    pub n_iter: usize,
    pub converged: bool,
}

/// FastICA with symmetric decorrelation and the `logcosh` contrast (g = tanh), as scikit-learn
/// `FastICA(algorithm='parallel', fun='logcosh', whiten='unit-variance')` with a fixed start. Every
/// source points up in the channel in which it is strongest.
pub fn fastica(channels: &[Vec<f64>], n_components: usize, max_iter: usize, tol: f64, seed: u64) -> DspResult<Ica> {
    let k = channels.len();
    if k < 2 {
        return Err(DspError::InvalidArgument("ICA needs at least two channels".into()));
    }
    let n = channels.iter().map(|c| c.len()).min().unwrap_or(0);
    if n < 10 * k {
        return Err(DspError::TooShort { needed: 10 * k, got: n });
    }
    let nc = n_components.clamp(1, k);
    let means: Vec<f64> = channels.iter().map(|c| c[..n].iter().sum::<f64>() / n as f64).collect();
    // whitening via PCA
    let cov = covariance_matrix(channels);
    let (values, vectors) = symmetric_eigen(&cov)?;
    let mut whitening = Mat::zeros(nc, k); // K: nc × k
    for c in 0..nc {
        let scale = 1.0 / values[c].max(1e-12 * values[0]).max(1e-300).sqrt();
        for i in 0..k {
            whitening.set(c, i, vectors.get(i, c) * scale);
        }
    }
    // whitened data, one row per moment; 20 000 moments spread over the recording are enough to
    // find the directions, which are then applied to every sample
    let stride = n.div_ceil(20_000);
    let used = n.div_ceil(stride);
    let mut z = Vec::with_capacity(used * nc);
    for t in (0..n).step_by(stride) {
        for c in 0..nc {
            z.push((0..k).map(|i| whitening.get(c, i) * (channels[i][t] - means[i])).sum::<f64>());
        }
    }
    // random start (LCG) then symmetric orthogonalisation
    let mut rng = seed.wrapping_mul(6364136223846793005).wrapping_add(1442695040888963407);
    let mut w = Mat::zeros(nc, nc);
    for v in &mut w.data {
        rng = rng.wrapping_mul(6364136223846793005).wrapping_add(1442695040888963407);
        *v = (rng >> 11) as f64 / (1u64 << 53) as f64 - 0.5;
    }
    w = sym_decorrelate(&w)?;
    let mut converged = false;
    let mut it = 0;
    while it < max_iter {
        it += 1;
        // g = tanh(w·z), g' = 1 - tanh²
        let mut w_new = Mat::zeros(nc, nc);
        for c in 0..nc {
            let wc = w.row(c).to_vec();
            let mut gsum = vec![0.0; nc];
            let mut gprime = 0.0;
            for row in z.chunks_exact(nc) {
                let u: f64 = wc.iter().zip(row).map(|(a, b)| a * b).sum();
                let g = u.tanh();
                gprime += 1.0 - g * g;
                for (sum, v) in gsum.iter_mut().zip(row) {
                    *sum += v * g;
                }
            }
            for j in 0..nc {
                w_new.set(c, j, gsum[j] / used as f64 - gprime / used as f64 * wc[j]);
            }
        }
        let w_new = sym_decorrelate(&w_new)?;
        // convergence: max |diag(W_new Wᵀ)| - 1
        let mut lim = 0.0f64;
        for c in 0..nc {
            let dot: f64 = (0..nc).map(|j| w_new.get(c, j) * w.get(c, j)).sum();
            lim = lim.max((dot.abs() - 1.0).abs());
        }
        w = w_new;
        if lim < tol {
            converged = true;
            break;
        }
    }
    let mut unmixing = w.matmul(&whitening)?; // nc × k
    // the sign of a source is free: it is chosen so that the source points up where it is strongest
    let wwt = unmixing.matmul(&unmixing.transpose())?;
    let first = unmixing.transpose().matmul(&inverse(&wwt)?)?;
    for c in 0..nc {
        let strongest = (0..k).map(|i| first.get(i, c)).fold(0.0f64, |m, v| if v.abs() > m.abs() { v } else { m });
        if strongest < 0.0 {
            for i in 0..k {
                unmixing.set(c, i, -unmixing.get(c, i));
            }
        }
    }
    let sources: Vec<Vec<f64>> = (0..nc).map(|c| weighted_sum(channels, &means, unmixing.row(c), n)).collect();
    // mixing = pseudo-inverse of unmixing: A = Wᵀ (W Wᵀ)⁻¹
    let wt = unmixing.transpose();
    let wwt = unmixing.matmul(&wt)?;
    let mixing = wt.matmul(&inverse(&wwt)?)?;
    Ok(Ica { unmixing, mixing, sources, n_iter: it, converged })
}

/// W ← (W Wᵀ)^(-1/2) W
fn sym_decorrelate(w: &Mat) -> DspResult<Mat> {
    let wwt = w.matmul(&w.transpose())?;
    let (values, vectors) = symmetric_eigen(&wwt)?;
    let n = w.rows;
    let mut inv_sqrt = Mat::zeros(n, n);
    for i in 0..n {
        for j in 0..n {
            let mut s = 0.0;
            for c in 0..n {
                s += vectors.get(i, c) * vectors.get(j, c) / values[c].max(1e-12).sqrt();
            }
            inv_sqrt.set(i, j, s);
        }
    }
    inv_sqrt.matmul(w)
}

/// Levinson–Durbin recursion on autocorrelation `r[0..=order]`.
/// Returns the AR coefficients `a` (length order+1, a[0] = 1, model x[n] = -Σ a[k] x[n-k] + e),
/// the prediction error power and the reflection coefficients.
pub fn levinson(r: &[f64], order: usize) -> DspResult<(Vec<f64>, f64, Vec<f64>)> {
    if r.len() < order + 1 || r[0] <= 0.0 {
        return Err(DspError::InvalidArgument("Levinson needs r[0..=order] with r[0] > 0".into()));
    }
    let mut a = vec![0.0; order + 1];
    a[0] = 1.0;
    let mut err = r[0];
    let mut refl = Vec::with_capacity(order);
    for m in 1..=order {
        let mut acc = r[m];
        for k in 1..m {
            acc += a[k] * r[m - k];
        }
        let km = -acc / err;
        refl.push(km);
        let prev = a.clone();
        for k in 1..m {
            a[k] = prev[k] + km * prev[m - k];
        }
        a[m] = km;
        err *= 1.0 - km * km;
        if err <= 0.0 {
            err = 1e-300;
        }
    }
    Ok((a, err, refl))
}

#[derive(Debug, Clone, PartialEq, Serialize, Deserialize, Default)]
pub struct KMeans {
    pub centroids: Vec<Vec<f64>>,
    pub labels: Vec<usize>,
    pub inertia: f64,
    pub n_iter: usize,
}

/// k-means++ seeding followed by Lloyd iterations. With `polarity_invariant`, a point and its
/// negative are treated as the same cluster (EEG microstates).
pub fn kmeans(points: &[Vec<f64>], k: usize, max_iter: usize, seed: u64, polarity_invariant: bool) -> DspResult<KMeans> {
    let n = points.len();
    if n == 0 || k == 0 || k > n {
        return Err(DspError::InvalidArgument("k-means needs 1 ≤ k ≤ number of points".into()));
    }
    if points.iter().flatten().any(|v| !v.is_finite()) {
        return Err(DspError::InvalidArgument("k-means needs a number for every feature of every point; some are missing".into()));
    }
    let dist = |a: &[f64], b: &[f64]| -> f64 {
        let d: f64 = a.iter().zip(b).map(|(x, y)| (x - y) * (x - y)).sum();
        if polarity_invariant {
            let d2: f64 = a.iter().zip(b).map(|(x, y)| (x + y) * (x + y)).sum();
            d.min(d2)
        } else {
            d
        }
    };
    let mut rng = seed.wrapping_mul(6364136223846793005).wrapping_add(1442695040888963407);
    let mut next = || {
        rng = rng.wrapping_mul(6364136223846793005).wrapping_add(1442695040888963407);
        (rng >> 11) as f64 / (1u64 << 53) as f64
    };
    let mut centroids: Vec<Vec<f64>> = vec![points[(next() * n as f64) as usize % n].clone()];
    while centroids.len() < k {
        let d2: Vec<f64> = points.iter().map(|p| centroids.iter().map(|c| dist(p, c)).fold(f64::INFINITY, f64::min)).collect();
        let total: f64 = d2.iter().sum();
        let mut r = next() * total;
        let mut chosen = n - 1;
        for (i, d) in d2.iter().enumerate() {
            if r <= *d {
                chosen = i;
                break;
            }
            r -= d;
        }
        centroids.push(points[chosen].clone());
    }
    let mut labels = vec![0usize; n];
    let mut n_iter = 0;
    for it in 0..max_iter {
        n_iter = it + 1;
        let mut changed = false;
        for (i, p) in points.iter().enumerate() {
            let best = (0..k).min_by(|a, b| dist(p, &centroids[*a]).total_cmp(&dist(p, &centroids[*b]))).unwrap();
            if labels[i] != best {
                labels[i] = best;
                changed = true;
            }
        }
        let dim = points[0].len();
        let mut sums = vec![vec![0.0; dim]; k];
        let mut counts = vec![0usize; k];
        for (i, p) in points.iter().enumerate() {
            let c = labels[i];
            let flip = polarity_invariant && p.iter().zip(&centroids[c]).map(|(x, y)| x * y).sum::<f64>() < 0.0;
            for d in 0..dim {
                sums[c][d] += if flip { -p[d] } else { p[d] };
            }
            counts[c] += 1;
        }
        for c in 0..k {
            if counts[c] > 0 {
                for d in 0..dim {
                    centroids[c][d] = sums[c][d] / counts[c] as f64;
                }
            }
        }
        if !changed && it > 0 {
            break;
        }
    }
    let inertia: f64 = points.iter().enumerate().map(|(i, p)| dist(p, &centroids[labels[i]])).sum();
    Ok(KMeans { centroids, labels, inertia, n_iter })
}

/// The `k` largest eigenpairs of a symmetric tridiagonal matrix (diagonal `d`, off-diagonal `e`)
/// by Sturm-sequence bisection and inverse iteration. Eigenvectors are unit length.
pub fn tridiagonal_top_eigenpairs(d: &[f64], e: &[f64], k: usize) -> DspResult<Vec<(f64, Vec<f64>)>> {
    let n = d.len();
    if n == 0 || e.len() + 1 != n || k == 0 || k > n {
        return Err(DspError::InvalidArgument("tridiagonal eigen: bad sizes".into()));
    }
    // Gershgorin bounds
    let mut lo = f64::INFINITY;
    let mut hi = f64::NEG_INFINITY;
    for i in 0..n {
        let r = (if i > 0 { e[i - 1].abs() } else { 0.0 }) + (if i + 1 < n { e[i].abs() } else { 0.0 });
        lo = lo.min(d[i] - r);
        hi = hi.max(d[i] + r);
    }
    // number of eigenvalues < x
    let count_below = |x: f64| -> usize {
        let mut cnt = 0;
        let mut q = d[0] - x;
        if q < 0.0 {
            cnt += 1;
        }
        for i in 1..n {
            let denom = if q.abs() < 1e-300 { 1e-300 } else { q };
            q = d[i] - x - e[i - 1] * e[i - 1] / denom;
            if q < 0.0 {
                cnt += 1;
            }
        }
        cnt
    };
    let mut out = Vec::with_capacity(k);
    for idx in 0..k {
        // the (n - idx)-th smallest eigenvalue: count_below(x) >= n - idx
        let target = n - idx;
        let (mut a, mut b) = (lo - 1e-9, hi + 1e-9);
        for _ in 0..200 {
            let mid = 0.5 * (a + b);
            if count_below(mid) >= target {
                b = mid
            } else {
                a = mid
            }
            if (b - a).abs() < 1e-14 * (1.0 + mid.abs()) {
                break;
            }
        }
        let lambda = 0.5 * (a + b);
        // inverse iteration: (T - λI) v = v_prev
        let shift = lambda + 1e-10 * (1.0 + lambda.abs());
        let mut v: Vec<f64> = (0..n).map(|i| 1.0 + 0.1 * ((i * 7 + idx) % 13) as f64).collect();
        for _ in 0..6 {
            // Thomas algorithm
            let mut c = vec![0.0; n];
            let mut dd = vec![0.0; n];
            let b0 = d[0] - shift;
            let b0 = if b0.abs() < 1e-300 { 1e-300 } else { b0 };
            c[0] = if n > 1 { e[0] / b0 } else { 0.0 };
            dd[0] = v[0] / b0;
            for i in 1..n {
                let denom = (d[i] - shift) - e[i - 1] * c[i - 1];
                let denom = if denom.abs() < 1e-300 { 1e-300 } else { denom };
                c[i] = if i + 1 < n { e[i] / denom } else { 0.0 };
                dd[i] = (v[i] - e[i - 1] * dd[i - 1]) / denom;
            }
            let mut x = vec![0.0; n];
            x[n - 1] = dd[n - 1];
            for i in (0..n - 1).rev() {
                x[i] = dd[i] - c[i] * x[i + 1];
            }
            let norm = x.iter().map(|a| a * a).sum::<f64>().sqrt().max(1e-300);
            v = x.iter().map(|a| a / norm).collect();
        }
        // orthogonalise against earlier vectors (degenerate eigenvalues)
        for (_, u) in &out {
            let u: &Vec<f64> = u;
            let dot: f64 = v.iter().zip(u).map(|(a, b)| a * b).sum();
            for i in 0..n {
                v[i] -= dot * u[i];
            }
        }
        let norm = v.iter().map(|a| a * a).sum::<f64>().sqrt().max(1e-300);
        for a in &mut v {
            *a /= norm;
        }
        out.push((lambda, v));
    }
    Ok(out)
}

/// Solves a tridiagonal system with partial pivoting in O(n) time and memory.
/// `lower[i]` is the entry at (i, i-1) (`lower[0]` unused), `diag[i]` at (i, i), `upper[i]` at
/// (i, i+1) and `upper2[i]` at (i, i+2) (both unused past the end). The second upper diagonal
/// lets a row carry three entries, which the not-a-knot spline condition needs.
pub fn solve_tridiagonal(lower: &[f64], diag: &[f64], upper: &[f64], upper2: &[f64], rhs: &[f64]) -> DspResult<Vec<f64>> {
    let n = diag.len();
    if n == 0 || lower.len() != n || upper.len() != n || upper2.len() != n || rhs.len() != n {
        return Err(DspError::InvalidArgument("tridiagonal system: inconsistent sizes".into()));
    }
    let mut l = lower.to_vec();
    let mut d = diag.to_vec();
    let mut u1 = upper.to_vec();
    let mut u2 = upper2.to_vec();
    let mut r = rhs.to_vec();
    for i in 0..n - 1 {
        // row i holds (d, u1, u2) at columns i, i+1, i+2; row i+1 holds (l, d, u1) at i, i+1, i+2
        if l[i + 1].abs() > d[i].abs() {
            let (pd, pu1, pu2, pr) = (d[i], u1[i], u2[i], r[i]);
            d[i] = l[i + 1];
            u1[i] = d[i + 1];
            u2[i] = u1[i + 1];
            r[i] = r[i + 1];
            l[i + 1] = pd;
            d[i + 1] = pu1;
            u1[i + 1] = pu2;
            r[i + 1] = pr;
        }
        if d[i] == 0.0 {
            return Err(DspError::InvalidArgument("tridiagonal system is singular".into()));
        }
        let f = l[i + 1] / d[i];
        l[i + 1] = 0.0;
        d[i + 1] -= f * u1[i];
        u1[i + 1] -= f * u2[i];
        r[i + 1] -= f * r[i];
    }
    if d[n - 1] == 0.0 {
        return Err(DspError::InvalidArgument("tridiagonal system is singular".into()));
    }
    let mut x = vec![0.0; n];
    for i in (0..n).rev() {
        let mut acc = r[i];
        if i + 1 < n {
            acc -= u1[i] * x[i + 1];
        }
        if i + 2 < n {
            acc -= u2[i] * x[i + 2];
        }
        x[i] = acc / d[i];
    }
    Ok(x)
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn solve_and_lstsq() {
        let a = Mat::from_rows(&[vec![4.0, 1.0], vec![2.0, 3.0]]);
        let x = solve(&a, &[1.0, 2.0]).unwrap();
        assert!((x[0] - 0.1).abs() < 1e-12 && (x[1] - 0.6).abs() < 1e-12);
        let inv = inverse(&a).unwrap();
        let id = a.matmul(&inv).unwrap();
        assert!((id.get(0, 0) - 1.0).abs() < 1e-12 && id.get(0, 1).abs() < 1e-12);
        // overdetermined line fit y = 2x + 1
        let rows: Vec<Vec<f64>> = (0..10).map(|i| vec![1.0, i as f64]).collect();
        let y: Vec<f64> = (0..10).map(|i| 1.0 + 2.0 * i as f64).collect();
        let c = lstsq(&Mat::from_rows(&rows), &y).unwrap();
        assert!((c[0] - 1.0).abs() < 1e-10 && (c[1] - 2.0).abs() < 1e-10);
    }

    /// A signal in volts gives the same components as one in microvolts.
    #[test]
    fn eigenvectors_do_not_depend_on_the_unit() {
        let base: Vec<Vec<f64>> = (0..6)
            .map(|c| (0..400).map(|t| ((t * (c + 2)) as f64 * 0.013).sin() + 0.4 * ((t * 7 + c) as f64 * 0.05).cos() * c as f64).collect())
            .collect();
        let small: Vec<Vec<f64>> = base.iter().map(|c| c.iter().map(|v| v * 1e-7).collect()).collect();
        let (values, vectors) = symmetric_eigen(&covariance_matrix(&base)).unwrap();
        let (tiny_values, tiny_vectors) = symmetric_eigen(&covariance_matrix(&small)).unwrap();
        for c in 0..6 {
            assert!((tiny_values[c] * 1e14 - values[c]).abs() < 1e-9 * values[0]);
            let along: f64 = (0..6).map(|i| vectors.get(i, c) * tiny_vectors.get(i, c)).sum();
            assert!(along.abs() > 1.0 - 1e-6, "component {c}: {along}");
        }
        let (a, b) = (fastica(&base, 3, 400, 1e-6, 1).unwrap(), fastica(&small, 3, 400, 1e-6, 1).unwrap());
        for (x, y) in a.sources.iter().zip(&b.sources) {
            assert!(dot(x, y).abs() / (dot(x, x) * dot(y, y)).sqrt() > 0.999);
        }
    }

    #[test]
    fn eigen_symmetric() {
        let a = Mat::from_rows(&[vec![2.0, 1.0, 0.0], vec![1.0, 2.0, 1.0], vec![0.0, 1.0, 2.0]]);
        let (vals, vecs) = symmetric_eigen(&a).unwrap();
        let expect = [2.0 + 2f64.sqrt(), 2.0, 2.0 - 2f64.sqrt()];
        for (v, e) in vals.iter().zip(expect) {
            assert!((v - e).abs() < 1e-10, "{v} vs {e}");
        }
        // A v = λ v
        for c in 0..3 {
            let v = vecs.column(c);
            let av = a.mul_vec(&v);
            for i in 0..3 {
                assert!((av[i] - vals[c] * v[i]).abs() < 1e-9);
            }
        }
    }

    #[test]
    fn pca_finds_the_dominant_direction() {
        let n = 500;
        let s: Vec<f64> = (0..n).map(|i| (i as f64 * 0.05).sin()).collect();
        let ch1: Vec<f64> = s.iter().map(|v| 3.0 * v).collect();
        let ch2: Vec<f64> = s.iter().map(|v| 4.0 * v).collect();
        let p = pca(&[ch1, ch2], 2).unwrap();
        assert!(p.explained_ratio[0] > 0.999);
        let w = p.components.column(0);
        assert!((w[0].abs() / w[1].abs() - 0.75).abs() < 1e-6);
    }

    #[test]
    fn ica_separates_two_sources() {
        let n = 4000;
        let s1: Vec<f64> = (0..n).map(|i| (i as f64 * 0.013).sin()).collect();
        let s2: Vec<f64> = (0..n).map(|i| ((i % 97) as f64 / 97.0) - 0.5).collect();
        let x1: Vec<f64> = (0..n).map(|i| 0.8 * s1[i] + 0.3 * s2[i]).collect();
        let x2: Vec<f64> = (0..n).map(|i| 0.2 * s1[i] + 0.9 * s2[i]).collect();
        let ica = fastica(&[x1, x2], 2, 300, 1e-6, 3).unwrap();
        assert!(ica.converged, "iterations {}", ica.n_iter);
        // each recovered source should correlate ~1 with one true source
        let corr = |a: &[f64], b: &[f64]| -> f64 {
            let ma = a.iter().sum::<f64>() / a.len() as f64;
            let mb = b.iter().sum::<f64>() / b.len() as f64;
            let num: f64 = a.iter().zip(b).map(|(x, y)| (x - ma) * (y - mb)).sum();
            let da: f64 = a.iter().map(|x| (x - ma).powi(2)).sum::<f64>().sqrt();
            let db: f64 = b.iter().map(|y| (y - mb).powi(2)).sum::<f64>().sqrt();
            (num / (da * db)).abs()
        };
        let c = [corr(&ica.sources[0], &s1), corr(&ica.sources[0], &s2), corr(&ica.sources[1], &s1), corr(&ica.sources[1], &s2)];
        let best0 = c[0].max(c[1]);
        let best1 = c[2].max(c[3]);
        assert!(best0 > 0.98 && best1 > 0.98, "{c:?}");
    }

    #[test]
    fn levinson_recovers_ar_coefficients() {
        // AR(2): x[n] = 0.75 x[n-1] - 0.5 x[n-2] + e  → a = [1, -0.75, 0.5]
        let n = 20000;
        let mut rng = 11u64;
        let mut x = vec![0.0; n];
        for i in 2..n {
            rng = rng.wrapping_mul(6364136223846793005).wrapping_add(1442695040888963407);
            let e = (rng >> 11) as f64 / (1u64 << 53) as f64 - 0.5;
            x[i] = 0.75 * x[i - 1] - 0.5 * x[i - 2] + e;
        }
        let r: Vec<f64> = (0..3).map(|lag| (0..n - lag).map(|i| x[i] * x[i + lag]).sum::<f64>() / n as f64).collect();
        let (a, _, _) = levinson(&r, 2).unwrap();
        assert!((a[1] + 0.75).abs() < 0.03 && (a[2] - 0.5).abs() < 0.03, "{a:?}");
    }

    #[test]
    fn kmeans_two_blobs() {
        let mut pts = Vec::new();
        for i in 0..20 {
            pts.push(vec![0.0 + 0.01 * i as f64, 0.0]);
            pts.push(vec![5.0 + 0.01 * i as f64, 5.0]);
        }
        let km = kmeans(&pts, 2, 50, 1, false).unwrap();
        assert_ne!(km.labels[0], km.labels[1]);
        assert_eq!(km.labels[0], km.labels[2]);
    }

    #[test]
    fn tridiagonal_eigen_matches_dense() {
        let d = vec![2.0, 3.0, 4.0, 5.0, 6.0];
        let e = vec![1.0, 0.5, 0.25, 0.125];
        let top = tridiagonal_top_eigenpairs(&d, &e, 3).unwrap();
        let mut dense = Mat::zeros(5, 5);
        for i in 0..5 {
            dense.set(i, i, d[i]);
            if i + 1 < 5 {
                dense.set(i, i + 1, e[i]);
                dense.set(i + 1, i, e[i]);
            }
        }
        let (vals, _) = symmetric_eigen(&dense).unwrap();
        for i in 0..3 {
            assert!((top[i].0 - vals[i]).abs() < 1e-9, "{} vs {}", top[i].0, vals[i]);
            let av = dense.mul_vec(&top[i].1);
            for j in 0..5 {
                assert!((av[j] - top[i].0 * top[i].1[j]).abs() < 1e-7);
            }
        }
    }
}
