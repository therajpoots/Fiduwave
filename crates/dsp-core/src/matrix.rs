//! Matrix decompositions and norms for the "matrix" blocks (MATLAB `svd`, `qr`, `lu`, `chol`,
//! `det`, `rank`, `pinv`, `norm`, `cond`, `eig`, `trace`, `kron`, `null`, `orth`, `expm`).
//!
//! Matrices are small (channels × channels, design matrices) so plain O(n³) algorithms are used:
//! one-sided Jacobi for the SVD, Householder QR, LU with partial pivoting, Cholesky, and
//! eigenvalues of a general matrix from the Hessenberg QR iteration (real Schur form).

use crate::ByValue;
use crate::linalg::{Mat, axpy, dot, rotate};
use crate::{Complex64, DspError, DspResult};

/// Singular value decomposition `A = U Σ Vᵀ` (thin: U is rows × k, Σ has k = min(rows, cols) values, V is cols × k).
#[derive(Debug, Clone, PartialEq)]
pub struct Svd {
    pub u: Mat,
    pub singular_values: Vec<f64>,
    pub v: Mat,
}

/// One-sided Jacobi SVD. Singular values are returned in descending order.
///
/// A tall matrix is first brought to a small triangle by reflections (`A = Q R`); the columns of the
/// transposed triangle are then turned until they stand at right angles to each other, which takes few
/// rounds (Drmač and Veselić 2008).
pub fn svd(a: &Mat) -> DspResult<Svd> {
    if a.rows == 0 || a.cols == 0 {
        return Err(DspError::InvalidArgument("svd needs a non-empty matrix".into()));
    }
    if a.data.iter().any(|v| !v.is_finite()) {
        return Err(DspError::InvalidArgument("svd needs finite numbers: the matrix holds missing or infinite values".into()));
    }
    // the taller way round, as a list of columns
    let transposed = a.rows < a.cols;
    let mut columns: Vec<Vec<f64>> =
        if transposed { (0..a.rows).map(|i| a.row(i).to_vec()).collect() } else { (0..a.cols).map(|j| a.column(j)).collect() };
    let (m, n) = (a.rows.max(a.cols), a.rows.min(a.cols));
    let mut mirrors: Vec<(Vec<f64>, f64)> = Vec::with_capacity(n);
    for k in 0..n {
        let mut mirror = columns[k][k..].to_vec();
        let length = dot(&mirror, &mirror).sqrt();
        mirror[0] += if mirror[0] > 0.0 { length } else { -length };
        let squared = dot(&mirror, &mirror);
        if squared > 0.0 {
            for column in &mut columns[k..] {
                let f = -2.0 * dot(&mirror, &column[k..]) / squared;
                axpy(f, &mirror, &mut column[k..]);
            }
        }
        mirrors.push((mirror, squared));
    }
    // the rows of R; `turns` gathers what is done to them
    let mut work = Mat::zeros(n, n);
    for (j, column) in columns.iter().enumerate() {
        for i in 0..=j {
            work.set(i, j, column[i]);
        }
    }
    let mut turns = Mat::identity(n);
    let nothing = 1e-32 * dot(&work.data, &work.data);
    for _sweep in 0..60 {
        let mut turned = false;
        for p in 0..n {
            for q in p + 1..n {
                let (row_p, row_q) = work.two_rows(p, q);
                let (alpha, beta, gamma) = (dot(row_p, row_p), dot(row_q, row_q), dot(row_p, row_q));
                if gamma.abs() <= 1e-15 * (alpha * beta).sqrt() || gamma.abs() <= nothing {
                    continue;
                }
                turned = true;
                let zeta = (beta - alpha) / (2.0 * gamma);
                let t = if zeta == 0.0 { 1.0 } else { zeta.signum() / (zeta.abs() + (1.0 + zeta * zeta).sqrt()) };
                let c = 1.0 / (1.0 + t * t).sqrt();
                rotate(row_p, row_q, c, c * t);
                let (turn_p, turn_q) = turns.two_rows(p, q);
                rotate(turn_p, turn_q, c, c * t);
            }
        }
        if !turned {
            break;
        }
    }
    let lengths: Vec<f64> = (0..n).map(|j| dot(work.row(j), work.row(j)).sqrt()).collect();
    let mut order: Vec<usize> = (0..n).collect();
    order.sort_by(|a, b| lengths[*b].by_value(&lengths[*a]));
    let sigma: Vec<f64> = order.iter().map(|&j| lengths[j]).collect();
    // right side: the turned rows at length one. Where nothing is left any direction at a right angle
    // to the others will do.
    let floor = 1e-15 * sigma[0];
    let mut right: Vec<Vec<f64>> = Vec::with_capacity(n);
    for (&old, &s) in order.iter().zip(&sigma) {
        if s > floor {
            right.push(work.row(old).iter().map(|v| v / s).collect());
        } else {
            let free = (0..n).find_map(|candidate| {
                let mut direction: Vec<f64> = (0..n).map(|i| f64::from(i == candidate)).collect();
                for _ in 0..2 {
                    for r in &right {
                        axpy(-dot(&direction, r), r, &mut direction);
                    }
                }
                let length = dot(&direction, &direction).sqrt();
                (length > 0.5 / (n as f64).sqrt()).then(|| direction.iter().map(|v| v / length).collect::<Vec<f64>>())
            });
            right.push(free.unwrap_or_else(|| vec![0.0; n]));
        }
    }
    // left side: the turns, taken back through the reflections
    let left: Vec<Vec<f64>> = order
        .iter()
        .map(|&old| {
            let mut column = turns.row(old).to_vec();
            column.resize(m, 0.0);
            for (k, (mirror, squared)) in mirrors.iter().enumerate().rev() {
                if *squared > 0.0 {
                    let f = -2.0 * dot(mirror, &column[k..]) / squared;
                    axpy(f, mirror, &mut column[k..]);
                }
            }
            column
        })
        .collect();
    let (left, right) = (Mat::from_columns(&left), Mat::from_columns(&right));
    Ok(if transposed { Svd { u: right, singular_values: sigma, v: left } } else { Svd { u: left, singular_values: sigma, v: right } })
}

/// Householder QR: `A = Q R` with Q rows × rows orthogonal and R rows × cols upper triangular.
pub fn qr(a: &Mat) -> (Mat, Mat) {
    let (m, n) = (a.rows, a.cols);
    let mut r = a.clone();
    let mut q = Mat::identity(m);
    for k in 0..n.min(m.saturating_sub(1)) {
        let mut norm = 0.0;
        for i in k..m {
            norm += r.get(i, k).powi(2);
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
        // R ← (I − 2vvᵀ/vᵀv) R, row by row
        let mut along = vec![0.0; n];
        for i in k..m {
            axpy(v[i], r.row(i), &mut along);
        }
        for i in k..m {
            axpy(-2.0 * v[i] / vnorm2, &along, &mut r.data[i * n..(i + 1) * n]);
        }
        // Q ← Q (I − 2vvᵀ/vᵀv)
        for i in 0..m {
            let line = &mut q.data[i * m + k..(i + 1) * m];
            axpy(-2.0 * dot(line, &v[k..]) / vnorm2, &v[k..], line);
        }
    }
    for i in 0..m {
        for j in 0..n.min(i) {
            r.set(i, j, 0.0);
        }
    }
    (q, r)
}

/// LU decomposition with partial pivoting: `P A = L U`. Returns (L, U, permutation, sign).
pub fn lu(a: &Mat) -> DspResult<(Mat, Mat, Vec<usize>, f64)> {
    let n = a.rows;
    if a.cols != n {
        return Err(DspError::InvalidArgument("lu needs a square matrix".into()));
    }
    let mut u = a.clone();
    let mut l = Mat::identity(n);
    let mut perm: Vec<usize> = (0..n).collect();
    let mut sign = 1.0;
    for k in 0..n {
        let mut piv = k;
        for i in k + 1..n {
            if u.get(i, k).abs() > u.get(piv, k).abs() {
                piv = i;
            }
        }
        if piv != k {
            for j in 0..n {
                let t = u.get(k, j);
                u.set(k, j, u.get(piv, j));
                u.set(piv, j, t);
            }
            for j in 0..k {
                let t = l.get(k, j);
                l.set(k, j, l.get(piv, j));
                l.set(piv, j, t);
            }
            perm.swap(k, piv);
            sign = -sign;
        }
        let d = u.get(k, k);
        if d.abs() < 1e-300 {
            continue;
        }
        for i in k + 1..n {
            let f = u.get(i, k) / d;
            l.set(i, k, f);
            for j in k..n {
                let v = u.get(i, j) - f * u.get(k, j);
                u.set(i, j, v);
            }
        }
    }
    Ok((l, u, perm, sign))
}

/// Determinant through the LU decomposition.
pub fn det(a: &Mat) -> DspResult<f64> {
    let (_, u, _, sign) = lu(a)?;
    Ok(sign * (0..a.rows).map(|i| u.get(i, i)).product::<f64>())
}

/// Cholesky factor `L` (lower) with `A = L Lᵀ`; fails when the matrix is not positive definite.
pub fn cholesky(a: &Mat) -> DspResult<Mat> {
    let n = a.rows;
    if a.cols != n {
        return Err(DspError::InvalidArgument("chol needs a square matrix".into()));
    }
    let mut l = Mat::zeros(n, n);
    for i in 0..n {
        for j in 0..=i {
            let mut s = a.get(i, j);
            for k in 0..j {
                s -= l.get(i, k) * l.get(j, k);
            }
            if i == j {
                if s <= 0.0 {
                    return Err(DspError::InvalidArgument("matrix is not positive definite".into()));
                }
                l.set(i, j, s.sqrt());
            } else {
                l.set(i, j, s / l.get(j, j));
            }
        }
    }
    Ok(l)
}

/// Numerical rank from the singular values (tolerance `max(size) · σ_max · ε`).
pub fn rank(a: &Mat) -> DspResult<usize> {
    let s = svd(a)?;
    let tol = a.rows.max(a.cols) as f64 * s.singular_values.first().copied().unwrap_or(0.0) * f64::EPSILON;
    Ok(s.singular_values.iter().filter(|v| **v > tol).count())
}

/// Moore–Penrose pseudo-inverse through the SVD.
pub fn pinv(a: &Mat) -> DspResult<Mat> {
    let s = svd(a)?;
    let tol = a.rows.max(a.cols) as f64 * s.singular_values.first().copied().unwrap_or(0.0) * f64::EPSILON;
    let k = s.singular_values.len();
    let mut out = Mat::zeros(a.cols, a.rows);
    for i in 0..a.cols {
        for j in 0..a.rows {
            let mut acc = 0.0;
            for l in 0..k {
                let sv = s.singular_values[l];
                if sv > tol {
                    acc += s.v.get(i, l) * s.u.get(j, l) / sv;
                }
            }
            out.set(i, j, acc);
        }
    }
    Ok(out)
}

/// Matrix norms: `"1"`, `"2"`, `"inf"`, `"fro"`.
pub fn norm(a: &Mat, kind: &str) -> DspResult<f64> {
    match kind.trim().to_ascii_lowercase().as_str() {
        "1" | "one" => Ok((0..a.cols).map(|j| (0..a.rows).map(|i| a.get(i, j).abs()).sum::<f64>()).fold(0.0, f64::max)),
        "inf" | "infinity" => Ok((0..a.rows).map(|i| a.row(i).iter().map(|v| v.abs()).sum::<f64>()).fold(0.0, f64::max)),
        "fro" | "frobenius" | "f" => Ok(a.frobenius()),
        "2" | "two" | "spectral" => Ok(svd(a)?.singular_values.first().copied().unwrap_or(0.0)),
        other => Err(DspError::InvalidArgument(format!("unknown norm '{other}'"))),
    }
}

/// 2-norm condition number σ_max / σ_min.
pub fn cond(a: &Mat) -> DspResult<f64> {
    let s = svd(a)?;
    let max = s.singular_values.first().copied().unwrap_or(0.0);
    let min = s.singular_values.last().copied().unwrap_or(0.0);
    Ok(if min > 0.0 { max / min } else { f64::INFINITY })
}

pub fn trace(a: &Mat) -> f64 {
    (0..a.rows.min(a.cols)).map(|i| a.get(i, i)).sum()
}

/// Kronecker product.
pub fn kron(a: &Mat, b: &Mat) -> Mat {
    let mut out = Mat::zeros(a.rows * b.rows, a.cols * b.cols);
    for i in 0..a.rows {
        for j in 0..a.cols {
            let s = a.get(i, j);
            for k in 0..b.rows {
                for l in 0..b.cols {
                    out.set(i * b.rows + k, j * b.cols + l, s * b.get(k, l));
                }
            }
        }
    }
    out
}

/// Orthonormal basis of the null space (columns), from the SVD.
pub fn null_space(a: &Mat) -> DspResult<Mat> {
    let full = svd_square_v(a)?;
    let r = rank(a)?;
    let n = a.cols;
    let mut out = Mat::zeros(n, n - r);
    for j in r..n {
        for i in 0..n {
            out.set(i, j - r, full.get(i, j));
        }
    }
    Ok(out)
}

/// Orthonormal basis of the range (columns), from the SVD.
pub fn orth(a: &Mat) -> DspResult<Mat> {
    let s = svd(a)?;
    let r = rank(a)?;
    let mut out = Mat::zeros(a.rows, r);
    for j in 0..r {
        for i in 0..a.rows {
            out.set(i, j, s.u.get(i, j));
        }
    }
    Ok(out)
}

/// Full V (cols × cols) of the SVD, with the null-space directions completed by Gram–Schmidt.
fn svd_square_v(a: &Mat) -> DspResult<Mat> {
    let s = svd(a)?;
    let n = a.cols;
    let k = s.v.cols;
    let mut v = Mat::zeros(n, n);
    for j in 0..k.min(n) {
        for i in 0..n {
            v.set(i, j, s.v.get(i, j));
        }
    }
    let mut filled = k.min(n);
    let mut candidate = 0;
    while filled < n && candidate < n {
        let mut col: Vec<f64> = (0..n).map(|i| if i == candidate { 1.0 } else { 0.0 }).collect();
        for j in 0..filled {
            let dot: f64 = (0..n).map(|i| col[i] * v.get(i, j)).sum();
            for i in 0..n {
                col[i] -= dot * v.get(i, j);
            }
        }
        let norm = col.iter().map(|x| x * x).sum::<f64>().sqrt();
        if norm > 1e-8 {
            for i in 0..n {
                v.set(i, filled, col[i] / norm);
            }
            filled += 1;
        }
        candidate += 1;
    }
    Ok(v)
}

/// Eigenvalues of a general real square matrix: Hessenberg reduction followed by the shifted
/// QR iteration (real Schur form). Complex pairs are returned as conjugates.
pub fn eigenvalues(a: &Mat) -> DspResult<Vec<Complex64>> {
    let n = a.rows;
    if a.cols != n {
        return Err(DspError::InvalidArgument("eig needs a square matrix".into()));
    }
    if n == 0 {
        return Ok(Vec::new());
    }
    // symmetric matrices: the Jacobi method is unconditionally convergent
    let symmetric = (0..n).all(|i| (0..n).all(|j| (a.get(i, j) - a.get(j, i)).abs() <= 1e-12 * (1.0 + a.get(i, j).abs())));
    if symmetric {
        let (values, _) = crate::linalg::symmetric_eigen(a)?;
        return Ok(values.into_iter().map(|v| Complex64::new(v, 0.0)).collect());
    }
    let mut h = a.clone();
    balance(&mut h);
    let mut h = hessenberg(&h);
    schur_eigenvalues(&mut h)
}

/// Scale rows and columns by powers of two until their norms are alike (EISPACK `balanc`): no
/// rounding error, and much better eigenvalues for companion matrices.
fn balance(a: &mut Mat) {
    let n = a.rows;
    for _ in 0..100 {
        let mut done = true;
        for i in 0..n {
            let mut c = 0.0;
            let mut r = 0.0;
            for j in 0..n {
                if j != i {
                    c += a.get(j, i).abs();
                    r += a.get(i, j).abs();
                }
            }
            if c == 0.0 || r == 0.0 || !c.is_finite() || !r.is_finite() {
                continue;
            }
            let s = c + r;
            let mut f = 1.0;
            while c < r / 2.0 {
                f *= 2.0;
                c *= 4.0;
            }
            while c > r * 2.0 {
                f /= 2.0;
                c /= 4.0;
            }
            if (c + r) / f < 0.95 * s {
                done = false;
                for j in 0..n {
                    a.set(i, j, a.get(i, j) / f);
                }
                for j in 0..n {
                    a.set(j, i, a.get(j, i) * f);
                }
            }
        }
        if done {
            break;
        }
    }
}

/// Francis double-shift QR iteration on an upper Hessenberg matrix (EISPACK `hqr`). Complex
/// eigenvalues come out as exact conjugate pairs.
fn schur_eigenvalues(h: &mut Mat) -> DspResult<Vec<Complex64>> {
    let n = h.rows;
    let mut w = vec![Complex64::new(0.0, 0.0); n];
    let sign = |a: f64, b: f64| if b >= 0.0 { a.abs() } else { -a.abs() };
    let mut norm = 0.0;
    for i in 0..n {
        for j in i.saturating_sub(1)..n {
            norm += h.get(i, j).abs();
        }
    }
    let mut end = n as isize - 1;
    let mut shifted = 0.0;
    while end >= 0 {
        let nn = end as usize;
        let mut its = 0;
        loop {
            let mut l = nn;
            while l >= 1 {
                let mut s = h.get(l - 1, l - 1).abs() + h.get(l, l).abs();
                if s == 0.0 {
                    s = norm;
                }
                if h.get(l, l - 1).abs() <= f64::EPSILON * s {
                    h.set(l, l - 1, 0.0);
                    break;
                }
                l -= 1;
            }
            let mut x = h.get(nn, nn);
            if l == nn {
                w[nn] = Complex64::new(x + shifted, 0.0);
                end -= 1;
                break;
            }
            let mut y = h.get(nn - 1, nn - 1);
            let mut ww = h.get(nn, nn - 1) * h.get(nn - 1, nn);
            if l == nn - 1 {
                let p = 0.5 * (y - x);
                let q = p * p + ww;
                let z = q.abs().sqrt();
                let x = x + shifted;
                if q >= 0.0 {
                    let z = p + sign(z, p);
                    w[nn - 1] = Complex64::new(x + z, 0.0);
                    w[nn] = Complex64::new(if z != 0.0 { x - ww / z } else { x + z }, 0.0);
                } else {
                    w[nn - 1] = Complex64::new(x + p, z);
                    w[nn] = Complex64::new(x + p, -z);
                }
                end -= 2;
                break;
            }
            if its == 90 {
                return Err(DspError::InvalidArgument("eigenvalue iteration did not converge".into()));
            }
            if its > 0 && its % 10 == 0 {
                shifted += x;
                for i in 0..=nn {
                    h.set(i, i, h.get(i, i) - x);
                }
                let s = h.get(nn, nn - 1).abs() + h.get(nn - 1, nn - 2).abs();
                x = 0.75 * s;
                y = x;
                ww = -0.4375 * s * s;
            }
            its += 1;
            let (mut p, mut q, mut r);
            let mut m = nn - 2;
            loop {
                let z = h.get(m, m);
                let (rr, ss) = (x - z, y - z);
                p = (rr * ss - ww) / h.get(m + 1, m) + h.get(m, m + 1);
                q = h.get(m + 1, m + 1) - z - rr - ss;
                r = h.get(m + 2, m + 1);
                let s = p.abs() + q.abs() + r.abs();
                p /= s;
                q /= s;
                r /= s;
                if m == l {
                    break;
                }
                let u = h.get(m, m - 1).abs() * (q.abs() + r.abs());
                let v = p.abs() * (h.get(m - 1, m - 1).abs() + z.abs() + h.get(m + 1, m + 1).abs());
                if u <= f64::EPSILON * v {
                    break;
                }
                m -= 1;
            }
            for i in m + 2..=nn {
                h.set(i, i - 2, 0.0);
                if i != m + 2 {
                    h.set(i, i - 3, 0.0);
                }
            }
            for k in m..nn {
                if k != m {
                    p = h.get(k, k - 1);
                    q = h.get(k + 1, k - 1);
                    r = if k != nn - 1 { h.get(k + 2, k - 1) } else { 0.0 };
                    x = p.abs() + q.abs() + r.abs();
                    if x != 0.0 {
                        p /= x;
                        q /= x;
                        r /= x;
                    }
                }
                let s = sign((p * p + q * q + r * r).sqrt(), p);
                if s == 0.0 {
                    continue;
                }
                if k == m {
                    if l != m {
                        h.set(k, k - 1, -h.get(k, k - 1));
                    }
                } else {
                    h.set(k, k - 1, -s * x);
                }
                p += s;
                x = p / s;
                y = q / s;
                let z = r / s;
                q /= p;
                r /= p;
                for j in k..=nn {
                    let mut t = h.get(k, j) + q * h.get(k + 1, j);
                    if k != nn - 1 {
                        t += r * h.get(k + 2, j);
                        h.set(k + 2, j, h.get(k + 2, j) - t * z);
                    }
                    h.set(k + 1, j, h.get(k + 1, j) - t * y);
                    h.set(k, j, h.get(k, j) - t * x);
                }
                for i in l..=nn.min(k + 3) {
                    let mut t = x * h.get(i, k) + y * h.get(i, k + 1);
                    if k != nn - 1 {
                        t += z * h.get(i, k + 2);
                        h.set(i, k + 2, h.get(i, k + 2) - t * r);
                    }
                    h.set(i, k + 1, h.get(i, k + 1) - t * q);
                    h.set(i, k, h.get(i, k) - t);
                }
            }
        }
    }
    Ok(w)
}

/// Upper Hessenberg form by Householder reflections (similar to `a`).
fn hessenberg(a: &Mat) -> Mat {
    let n = a.rows;
    let mut h = a.clone();
    for k in 0..n.saturating_sub(2) {
        let mut norm = 0.0;
        for i in k + 1..n {
            norm += h.get(i, k).powi(2);
        }
        let norm = norm.sqrt();
        if norm == 0.0 {
            continue;
        }
        let alpha = if h.get(k + 1, k) > 0.0 { -norm } else { norm };
        let mut v: Vec<f64> = (0..n).map(|i| if i <= k { 0.0 } else { h.get(i, k) }).collect();
        v[k + 1] -= alpha;
        let vnorm2: f64 = v.iter().map(|x| x * x).sum();
        if vnorm2 == 0.0 {
            continue;
        }
        for j in 0..n {
            let dot: f64 = (k + 1..n).map(|i| v[i] * h.get(i, j)).sum();
            let f = 2.0 * dot / vnorm2;
            for i in k + 1..n {
                let val = h.get(i, j) - f * v[i];
                h.set(i, j, val);
            }
        }
        for i in 0..n {
            let dot: f64 = (k + 1..n).map(|j| h.get(i, j) * v[j]).sum();
            let f = 2.0 * dot / vnorm2;
            for j in k + 1..n {
                let val = h.get(i, j) - f * v[j];
                h.set(i, j, val);
            }
        }
    }
    h
}

/// Matrix exponential by scaling and squaring with a degree-12 Taylor series.
pub fn expm(a: &Mat) -> DspResult<Mat> {
    let n = a.rows;
    if a.cols != n {
        return Err(DspError::InvalidArgument("expm needs a square matrix".into()));
    }
    let norm1 = norm(a, "1")?;
    let squarings = if norm1 > 0.5 { (norm1 / 0.5).log2().ceil().max(0.0) as usize } else { 0 };
    let mut scaled = a.clone();
    scaled.scale(1.0 / 2f64.powi(squarings as i32));
    let mut result = Mat::identity(n);
    let mut term = Mat::identity(n);
    for k in 1..=12 {
        term = term.matmul(&scaled)?;
        term.scale(1.0 / k as f64);
        for i in 0..n * n {
            result.data[i] += term.data[i];
        }
    }
    for _ in 0..squarings {
        result = result.matmul(&result)?;
    }
    Ok(result)
}

#[cfg(test)]
mod tests {
    use super::*;

    fn close(a: &Mat, b: &Mat, tol: f64) -> bool {
        a.rows == b.rows && a.cols == b.cols && a.data.iter().zip(&b.data).all(|(x, y)| (x - y).abs() < tol)
    }

    #[test]
    fn svd_reconstructs_and_orders() {
        let a = Mat::from_rows(&[vec![3.0, 1.0, 2.0], vec![1.0, 4.0, 0.5], vec![2.0, 0.5, 5.0], vec![1.0, 1.0, 1.0]]);
        let s = svd(&a).unwrap();
        assert!(s.singular_values.windows(2).all(|w| w[0] >= w[1]));
        let mut sigma = Mat::zeros(3, 3);
        for i in 0..3 {
            sigma.set(i, i, s.singular_values[i]);
        }
        let rec = s.u.matmul(&sigma).unwrap().matmul(&s.v.transpose()).unwrap();
        assert!(close(&rec, &a, 1e-9));
        let utu = s.u.transpose().matmul(&s.u).unwrap();
        assert!(close(&utu, &Mat::identity(3), 1e-9));
        let wide = a.transpose();
        let sw = svd(&wide).unwrap();
        assert!((sw.singular_values[0] - s.singular_values[0]).abs() < 1e-9);
    }

    /// Tall, wide, square, of poor rank, all zero, in volts: the parts always give the matrix back and
    /// their columns stand at right angles.
    #[test]
    fn svd_of_every_shape() {
        let mut rng = crate::distributions::Rng::new(5);
        let mut random = |rows: usize, cols: usize| Mat { rows, cols, data: (0..rows * cols).map(|_| rng.normal()).collect() };
        let (thin, broad) = (random(20, 2), random(2, 11));
        let mut volts = random(9, 6);
        volts.scale(1e-9);
        let mut empty_column = random(8, 5);
        for i in 0..8 {
            empty_column.set(i, 2, 0.0);
        }
        let all = [
            random(40, 7),
            random(7, 40),
            random(30, 30),
            thin.matmul(&broad).unwrap(),
            broad.transpose().matmul(&thin.transpose()).unwrap(),
            volts,
            empty_column,
            Mat::zeros(5, 3),
            random(1, 1),
            random(1, 6),
            random(6, 1),
        ];
        for a in &all {
            let s = svd(a).unwrap();
            let k = a.rows.min(a.cols);
            assert!(s.u.rows == a.rows && s.u.cols == k && s.v.rows == a.cols && s.v.cols == k);
            let mut sigma = Mat::zeros(k, k);
            for i in 0..k {
                sigma.set(i, i, s.singular_values[i]);
            }
            let rec = s.u.matmul(&sigma).unwrap().matmul(&s.v.transpose()).unwrap();
            assert!(close(&rec, a, 1e-12 * a.frobenius().max(1e-300)), "{} x {}", a.rows, a.cols);
            for side in [&s.u, &s.v] {
                assert!(close(&side.transpose().matmul(side).unwrap(), &Mat::identity(k), 1e-10), "{} x {}: {side:?}", a.rows, a.cols);
            }
        }
        assert!(svd(&Mat { rows: 1, cols: 2, data: vec![1.0, f64::NAN] }).is_err());
    }

    #[test]
    fn qr_lu_chol_det_rank() {
        let a = Mat::from_rows(&[vec![4.0, 1.0, 2.0], vec![1.0, 3.0, 0.0], vec![2.0, 0.0, 5.0]]);
        let (q, r) = qr(&a);
        assert!(close(&q.matmul(&r).unwrap(), &a, 1e-9));
        assert!(close(&q.transpose().matmul(&q).unwrap(), &Mat::identity(3), 1e-9));
        let (l, u, perm, _) = lu(&a).unwrap();
        let lu_prod = l.matmul(&u).unwrap();
        for i in 0..3 {
            for j in 0..3 {
                assert!((lu_prod.get(i, j) - a.get(perm[i], j)).abs() < 1e-9);
            }
        }
        let d = det(&a).unwrap();
        assert!((d - 43.0).abs() < 1e-9, "det {d}");
        let c = cholesky(&a).unwrap();
        assert!(close(&c.matmul(&c.transpose()).unwrap(), &a, 1e-9));
        assert_eq!(rank(&a).unwrap(), 3);
        let singular = Mat::from_rows(&[vec![1.0, 2.0], vec![2.0, 4.0]]);
        assert_eq!(rank(&singular).unwrap(), 1);
        let p = pinv(&singular).unwrap();
        let apa = singular.matmul(&p).unwrap().matmul(&singular).unwrap();
        assert!(close(&apa, &singular, 1e-9));
        assert!((norm(&a, "fro").unwrap() - a.frobenius()).abs() < 1e-12);
        assert!(cond(&a).unwrap() > 1.0);
        let ns = null_space(&singular).unwrap();
        assert_eq!(ns.cols, 1);
        let prod = singular.mul_vec(&ns.column(0));
        assert!(prod.iter().all(|v| v.abs() < 1e-9));
    }

    #[test]
    fn eigenvalues_of_general_matrices() {
        let a = Mat::from_rows(&[vec![2.0, 0.0, 0.0], vec![0.0, 3.0, 4.0], vec![0.0, -4.0, 3.0]]);
        let mut e = eigenvalues(&a).unwrap();
        e.sort_by(|x, y| x.re.total_cmp(&y.re).then(x.im.total_cmp(&y.im)));
        assert!((e[0].re - 2.0).abs() < 1e-9 && e[0].im.abs() < 1e-9);
        assert!((e[1].re - 3.0).abs() < 1e-9 && (e[1].im.abs() - 4.0).abs() < 1e-9, "{e:?}");
        let b = Mat::from_rows(&[vec![1.0, 2.0, 3.0, 4.0], vec![0.5, 1.5, 2.5, 3.5], vec![2.0, 1.0, 0.0, 1.0], vec![1.0, 1.0, 1.0, 1.0]]);
        let e = eigenvalues(&b).unwrap();
        let sum: Complex64 = e.iter().sum();
        assert!((sum.re - trace(&b)).abs() < 1e-8 && sum.im.abs() < 1e-8, "{e:?}");
        let prod: Complex64 = e.iter().product();
        assert!((prod.re - det(&b).unwrap()).abs() < 1e-6, "{prod} vs {}", det(&b).unwrap());
    }

    #[test]
    fn expm_of_rotation_generator() {
        let a = Mat::from_rows(&[vec![0.0, -1.0], vec![1.0, 0.0]]);
        let mut scaled = a.clone();
        scaled.scale(std::f64::consts::FRAC_PI_2);
        let e = expm(&scaled).unwrap();
        assert!((e.get(0, 0)).abs() < 1e-9 && (e.get(0, 1) + 1.0).abs() < 1e-9 && (e.get(1, 0) - 1.0).abs() < 1e-9);
        let k = kron(&Mat::identity(2), &a);
        assert_eq!(k.rows, 4);
    }
}
