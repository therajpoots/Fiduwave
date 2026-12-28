//! Filter designs that complete the MATLAB Signal Processing / DSP System set: maximally flat FIR
//! and generalized Butterworth IIR (`maxflat`), constrained least-squares FIR (`fircls`, `fircls1`),
//! complex / nonlinear-phase equiripple FIR by linear programming (`cfirpm`), and allpass tools
//! (sections from poles, coupled-allpass decomposition `tf2ca`, group-delay equalisation
//! `iirgrpdelay`).

use crate::linalg::Mat;
use crate::optim::{nelder_mead, nnls};
use crate::transforms::polynomial_roots;
use crate::{Complex64, DspError, DspResult};
use std::f64::consts::PI;

fn poly_mul(a: &[f64], b: &[f64]) -> Vec<f64> {
    let mut out = vec![0.0; a.len() + b.len() - 1];
    for (i, &ai) in a.iter().enumerate() {
        for (j, &bj) in b.iter().enumerate() {
            out[i + j] += ai * bj;
        }
    }
    out
}

fn binomial(n: usize, k: usize) -> f64 {
    let k = k.min(n - k);
    let mut r = 1.0;
    for i in 0..k {
        r = r * (n - i) as f64 / (i + 1) as f64;
    }
    r
}

/// Frequency response of b/a (coefficients of z⁻ᵏ) at the normalised frequency `w` in radians.
fn response(b: &[f64], a: &[f64], w: f64) -> Complex64 {
    let eval = |p: &[f64]| p.iter().enumerate().fold(Complex64::new(0.0, 0.0), |acc, (k, &c)| acc + Complex64::from_polar(c, -(k as f64) * w));
    eval(b) / eval(a)
}

// ---------------------------------------------------------------------------------------------
// maxflat

/// Maximally flat symmetric FIR lowpass (MATLAB `maxflat(n, 'sym', wn)`): Herrmann's half-band
/// construction with `k` zeros at z = -1 and `l` flatness terms at DC, 2(k + l) - 2 … taps chosen
/// so that the order is at most `order` and the half-power frequency is nearest to `wn`
/// (normalised, 1 = Nyquist). Returns the coefficients (symmetric, odd length).
pub fn maxflat_fir(order: usize, wn: f64) -> DspResult<Vec<f64>> {
    if !(wn > 0.0 && wn < 1.0) {
        return Err(DspError::InvalidArgument("the cutoff must lie between 0 and 1 (Nyquist)".into()));
    }
    if order < 2 {
        return Err(DspError::InvalidArgument("the order must be at least 2".into()));
    }
    // H(ω) = (cos²(ω/2))^k Σ_{m<l} C(k-1+m, m) sin^{2m}(ω/2); degree 2(k + l - 1)
    let total = order / 2 + 1; // k + l
    let mut best: Option<(f64, Vec<f64>)> = None;
    for k in 1..total {
        let l = total - k;
        // half-power frequency of this (k, l) pair by bisection on the closed form
        let mag = |w: f64| -> f64 {
            let c2 = (w / 2.0).cos().powi(2);
            let s2 = (w / 2.0).sin().powi(2);
            let mut sum = 0.0;
            for m in 0..l {
                sum += binomial(k - 1 + m, m) * s2.powi(m as i32);
            }
            c2.powi(k as i32) * sum
        };
        let (mut lo, mut hi) = (0.0, PI);
        for _ in 0..60 {
            let mid = 0.5 * (lo + hi);
            if mag(mid) > 0.5 { lo = mid } else { hi = mid }
        }
        let wc = 0.5 * (lo + hi) / PI;
        let err = (wc - wn).abs();
        if best.as_ref().map(|(e, _)| err < *e).unwrap_or(true) {
            // coefficients: expand in z. cos²(ω/2) = (2 + z + z⁻¹)/4, sin²(ω/2) = (2 - z - z⁻¹)/4
            let c2 = [0.25, 0.5, 0.25];
            let s2 = [-0.25, 0.5, -0.25];
            let mut h = vec![1.0];
            for _ in 0..k {
                h = poly_mul(&h, &c2);
            }
            let mut sum: Vec<f64> = vec![0.0; 2 * (l - 1) + 1];
            let mut s_pow = vec![1.0];
            for m in 0..l {
                let coeff = binomial(k - 1 + m, m);
                let off = (sum.len() - s_pow.len()) / 2;
                for (i, v) in s_pow.iter().enumerate() {
                    sum[off + i] += coeff * v;
                }
                s_pow = poly_mul(&s_pow, &s2);
            }
            h = poly_mul(&h, &sum);
            best = Some((err, h));
        }
    }
    Ok(best.map(|(_, h)| h).unwrap_or_default())
}

/// Generalized Butterworth lowpass (MATLAB `maxflat(nb, na, wn)`, Selesnick and Burrus 1998):
/// `nb` zeros at z = -1, `na` poles, |H|² = (1 - x)^nb / D(x) with x = sin²(ω/2) and
/// D(x) = T(x) + c x^na, where T is the degree na - 1 Taylor polynomial of (1 - x)^nb (maximal
/// flatness at DC) and c places the half-power point at `wn` (normalised, 1 = Nyquist). With
/// nb = na this is the classical Butterworth filter. Returns (b, a).
pub fn maxflat_iir(nb: usize, na: usize, wn: f64) -> DspResult<(Vec<f64>, Vec<f64>)> {
    if !(wn > 0.0 && wn < 1.0) {
        return Err(DspError::InvalidArgument("the cutoff must lie between 0 and 1 (Nyquist)".into()));
    }
    if nb == 0 || na == 0 {
        return Err(DspError::InvalidArgument("maxflat needs at least one zero and one pole".into()));
    }
    let x_c = (wn * PI / 2.0).sin().powi(2);
    // T(x): Taylor polynomial of (1 - x)^nb truncated to degree na - 1
    let t_coeffs: Vec<f64> = (0..na).map(|k| if k > nb { 0.0 } else { binomial(nb, k) * if k % 2 == 1 { -1.0 } else { 1.0 } }).collect();
    let t_at = |x: f64| t_coeffs.iter().enumerate().map(|(k, c)| c * x.powi(k as i32)).sum::<f64>();
    let c = (2.0 * (1.0 - x_c).powi(nb as i32) - t_at(x_c)) / x_c.powi(na as i32);
    let mut d_coeffs = t_coeffs.clone();
    d_coeffs.push(c);
    // |H|² must stay within 0..1 on the whole band for a valid (stable, bounded) design
    let valid = (0..=200).all(|i| {
        let x = i as f64 / 200.0;
        let d: f64 = d_coeffs.iter().enumerate().map(|(k, v)| v * x.powi(k as i32)).sum();
        let num = (1.0 - x).powi(nb as i32);
        d > 0.0 && num <= d * (1.0 + 1e-9)
    });
    if !valid || !c.is_finite() {
        return Err(DspError::InvalidArgument(format!(
            "no maximally flat filter with {nb} zeros and {na} poles cuts at {wn}: lower the cutoff, use fewer zeros or more poles"
        )));
    }
    // D as a symmetric polynomial in z through x = (2 - z - z⁻¹)/4, then its stable spectral factor
    let x_poly = [-0.25, 0.5, -0.25];
    let mut d_sym: Vec<f64> = vec![0.0; 2 * na + 1];
    let mut x_pow = vec![1.0];
    for (k, coeff) in d_coeffs.iter().enumerate() {
        let off = (d_sym.len() - x_pow.len()) / 2;
        for (i, v) in x_pow.iter().enumerate() {
            d_sym[off + i] += coeff * v;
        }
        if k + 1 <= na {
            x_pow = poly_mul(&x_pow, &x_poly);
        }
    }
    let roots = polynomial_roots(&d_sym);
    let inside: Vec<Complex64> = roots.into_iter().filter(|r| r.norm() < 1.0).collect();
    if inside.len() != na {
        return Err(DspError::InvalidArgument(format!("spectral factorisation found {} stable poles for {na}", inside.len())));
    }
    let mut a = crate::filtana::poly_from_roots(&inside);
    let a0 = a[0];
    a.iter_mut().for_each(|v| *v /= a0);
    let mut b = vec![1.0];
    for _ in 0..nb {
        b = poly_mul(&b, &[1.0, 1.0]);
    }
    let gain = a.iter().sum::<f64>() / b.iter().sum::<f64>();
    b.iter_mut().for_each(|v| *v *= gain);
    Ok((b, a))
}

// ---------------------------------------------------------------------------------------------
// fircls: constrained least squares (Lawson–Hanson LSI through NNLS)

/// One band of a constrained least-squares design: normalised edges (1 = Nyquist), desired
/// amplitude and the upper / lower bounds the response must respect inside the band.
#[derive(Debug, Clone, Copy)]
pub struct ClsBand {
    pub low: f64,
    pub high: f64,
    pub desired: f64,
    pub upper: f64,
    pub lower: f64,
}

/// Linear-phase FIR of `order` (length order + 1, symmetric) that minimises the least-squares
/// error to the desired amplitudes while keeping the response inside every band's bounds
/// (MATLAB `fircls`). The constrained problem is solved exactly as an LSI through NNLS
/// (Lawson and Hanson, chapter 23). Bands that touch with different levels are separated by the
/// narrowest transition (a multiple of 1/order on each side) for which the bounds can be met, so no
/// transition band has to be specified. Returns the coefficients.
pub fn fircls(order: usize, bands: &[ClsBand]) -> DspResult<Vec<f64>> {
    if order < 2 || order % 2 != 0 {
        return Err(DspError::InvalidArgument("fircls needs an even order (type I linear phase)".into()));
    }
    if bands.is_empty() {
        return Err(DspError::InvalidArgument("fircls needs at least one band".into()));
    }
    let mut gap = 1.0 / order as f64;
    let mut last_err = None;
    while gap < 0.3 {
        match fircls_with_gap(order, bands, gap) {
            Ok(h) => return Ok(h),
            Err(e) => last_err = Some(e),
        }
        gap *= 1.25;
    }
    Err(last_err.unwrap_or_else(|| DspError::InvalidArgument("the constraints cannot be met at this order".into())))
}

fn fircls_with_gap(order: usize, bands: &[ClsBand], gap: f64) -> DspResult<Vec<f64>> {
    let m = order / 2; // amplitude A(ω) = c0 + 2 Σ c_k cos(kω)
    let n_coef = m + 1;
    let grid: usize = (32 * n_coef).clamp(128, 2048);
    // bands that touch with different levels get the transition gap on each side, as the
    // constraints cannot hold on both sides of a step at the same frequency
    let mut edges: Vec<(f64, f64)> = bands.iter().map(|b| (b.low.clamp(0.0, 1.0), b.high.clamp(0.0, 1.0))).collect();
    for i in 0..bands.len() {
        for j in 0..bands.len() {
            if i != j && (bands[i].high - bands[j].low).abs() < 1e-9 && (bands[i].desired - bands[j].desired).abs() > 1e-9 {
                edges[i].1 = (edges[i].1 - gap).max(edges[i].0);
                edges[j].0 = (edges[j].0 + gap).min(edges[j].1);
            }
        }
    }
    // least-squares part over all bands
    let mut rows_a: Vec<Vec<f64>> = Vec::new();
    let mut rhs: Vec<f64> = Vec::new();
    let mut cons: Vec<(Vec<f64>, f64)> = Vec::new(); // g·c ≥ h
    for (band, &(lo, hi)) in bands.iter().zip(&edges) {
        if hi <= lo {
            continue;
        }
        let points = ((hi - lo) * grid as f64).ceil() as usize + 2;
        for i in 0..points {
            let f = lo + (hi - lo) * i as f64 / (points - 1) as f64;
            let w = PI * f;
            let row: Vec<f64> = (0..n_coef).map(|k| if k == 0 { 1.0 } else { 2.0 * (k as f64 * w).cos() }).collect();
            rows_a.push(row.clone());
            rhs.push(band.desired);
            // upper bound: -row·c ≥ -upper ; lower bound: row·c ≥ lower
            cons.push((row.iter().map(|v| -v).collect(), -band.upper));
            cons.push((row, band.lower));
        }
    }
    let c = lsi(&rows_a, &rhs, &cons)?;
    // full symmetric impulse response
    let mut h = vec![0.0; order + 1];
    h[m] = c[0];
    for k in 1..=m {
        h[m + k] = c[k];
        h[m - k] = c[k];
    }
    Ok(h)
}

/// Lowpass constrained least squares (`fircls1`): passband ripple `dp` and stopband ripple `ds`
/// around a cutoff `wn` (normalised, 1 = Nyquist).
pub fn fircls1(order: usize, wn: f64, dp: f64, ds: f64) -> DspResult<Vec<f64>> {
    let bands = [
        ClsBand { low: 0.0, high: wn, desired: 1.0, upper: 1.0 + dp, lower: 1.0 - dp },
        ClsBand { low: wn, high: 1.0, desired: 0.0, upper: ds, lower: -ds },
    ];
    fircls(order, &bands)
}

/// Least squares with linear inequality constraints: min ‖A c - b‖ subject to G c ≥ h, by the
/// LSI → LDP → NNLS chain of Lawson and Hanson.
fn lsi(a_rows: &[Vec<f64>], b: &[f64], constraints: &[(Vec<f64>, f64)]) -> DspResult<Vec<f64>> {
    let n = a_rows.first().map(|r| r.len()).unwrap_or(0);
    let a = Mat::from_rows(a_rows);
    // orthogonal decomposition A = Q R (R upper triangular n × n); LSI → LDP in z = R c - Qᵀ b
    let (q, r) = crate::matrix::qr(&a);
    let mut qtb = vec![0.0; n];
    for j in 0..n {
        let mut s = 0.0;
        for i in 0..a.rows {
            s += q.get(i, j) * b[i];
        }
        qtb[j] = s;
    }
    // R⁻¹ by back substitution on the identity
    let mut rinv = Mat::zeros(n, n);
    for col in 0..n {
        for i in (0..n).rev() {
            let mut s = if i == col { 1.0 } else { 0.0 };
            for k in i + 1..n {
                s -= r.get(i, k) * rinv.get(k, col);
            }
            let d = r.get(i, i);
            if d.abs() < 1e-14 {
                return Err(DspError::InvalidArgument("the design grid is rank deficient; raise the order or widen the bands".into()));
            }
            rinv.set(i, col, s / d);
        }
    }
    // constraints in z: G c ≥ h with c = R⁻¹ (z + Qᵀb) → (G R⁻¹) z ≥ h - G R⁻¹ Qᵀb
    let mut g2: Vec<Vec<f64>> = Vec::with_capacity(constraints.len());
    let mut h2: Vec<f64> = Vec::with_capacity(constraints.len());
    for (g, h) in constraints {
        let gr: Vec<f64> = (0..n).map(|j| (0..n).map(|i| g[i] * rinv.get(i, j)).sum()).collect();
        let shift: f64 = gr.iter().zip(&qtb).map(|(x, y)| x * y).sum();
        g2.push(gr);
        h2.push(h - shift);
    }
    // LDP: min ‖z‖ s.t. G2 z ≥ h2  ⇔ NNLS on E = [G2ᵀ; h2ᵀ] (n+1 × m), f = e_{n+1}
    let m = g2.len();
    let mut e = Mat::zeros(n + 1, m);
    for (j, row) in g2.iter().enumerate() {
        for i in 0..n {
            e.set(i, j, row[i]);
        }
        e.set(n, j, h2[j]);
    }
    let mut f = vec![0.0; n + 1];
    f[n] = 1.0;
    let u = nnls(&e, &f, 20 * m.max(n))?;
    let mut res = vec![0.0; n + 1];
    for i in 0..=n {
        let mut s = -f[i];
        for j in 0..m {
            s += e.get(i, j) * u[j];
        }
        res[i] = s;
    }
    if res[n].abs() < 1e-12 {
        return Err(DspError::InvalidArgument("the constraints cannot all be met at this order; relax the ripple or raise the order".into()));
    }
    let z: Vec<f64> = (0..n).map(|i| -res[i] / res[n]).collect();
    // back to c
    let mut c = vec![0.0; n];
    for i in 0..n {
        c[i] = (0..n).map(|j| rinv.get(i, j) * (z[j] + qtb[j])).sum();
    }
    Ok(c)
}

// ---------------------------------------------------------------------------------------------
// cfirpm: complex equiripple by linear programming

/// A band of a complex design: normalised edges in -1..1 (negative frequencies allowed, 1 =
/// Nyquist), desired complex response at the band edges (interpolated linearly) and a weight.
#[derive(Debug, Clone, Copy)]
pub struct ComplexBand {
    pub low: f64,
    pub high: f64,
    pub desired_low: Complex64,
    pub desired_high: Complex64,
    pub weight: f64,
}

/// Complex-coefficient, possibly nonlinear-phase FIR of `order` that minimises the maximum
/// weighted error |W(ω)(H(ω) - D(ω))| on a dense grid (MATLAB `cfirpm`), by Lawson's
/// iteratively reweighted least squares: every pass solves a weighted complex least-squares fit
/// and moves weight onto the frequencies with the largest error, which converges to the
/// Chebyshev (equiripple) solution. Returns the complex coefficients h[0..=order].
pub fn cfirpm(order: usize, bands: &[ComplexBand]) -> DspResult<Vec<Complex64>> {
    if bands.is_empty() {
        return Err(DspError::InvalidArgument("cfirpm needs at least one band".into()));
    }
    let n = order + 1;
    let grid_total: usize = (16 * n).clamp(128, 2048);
    // grid: (ω, D, W)
    let mut grid: Vec<(f64, Complex64, f64)> = Vec::new();
    for band in bands {
        let span = band.high - band.low;
        if span <= 0.0 {
            continue;
        }
        let points = ((span / 2.0) * grid_total as f64).ceil() as usize + 2;
        for i in 0..points {
            let t = i as f64 / (points - 1) as f64;
            let w = PI * (band.low + span * t);
            let d = band.desired_low + (band.desired_high - band.desired_low) * t;
            grid.push((w, d, band.weight.max(1e-9)));
        }
    }
    let m = grid.len();
    if m < n {
        return Err(DspError::InvalidArgument("the bands are too narrow for this order".into()));
    }
    // basis e^{-jkω} at every grid point
    let basis: Vec<Vec<Complex64>> = grid.iter().map(|(w, _, _)| (0..n).map(|k| Complex64::from_polar(1.0, -(k as f64) * w)).collect()).collect();
    let mut q = vec![1.0 / m as f64; m];
    let mut h = vec![Complex64::new(0.0, 0.0); n];
    let mut last_max = f64::INFINITY;
    for _ in 0..200 {
        // weighted complex least squares: minimise Σ q_i W_i² |Σ h_k b_ik - D_i|² (normal equations)
        let mut gram = vec![vec![Complex64::new(0.0, 0.0); n]; n];
        let mut rhs = vec![Complex64::new(0.0, 0.0); n];
        for (i, (_, d, wgt)) in grid.iter().enumerate() {
            let weight = q[i] * wgt * wgt;
            let b = &basis[i];
            for r in 0..n {
                let br = b[r].conj() * weight;
                rhs[r] += br * d;
                for c in 0..n {
                    gram[r][c] += br * b[c];
                }
            }
        }
        h = solve_complex(gram, rhs)?;
        let errors: Vec<f64> = grid
            .iter()
            .enumerate()
            .map(|(i, (_, d, wgt))| {
                let resp = basis[i].iter().zip(&h).fold(Complex64::new(0.0, 0.0), |acc, (b, c)| acc + b * c);
                wgt * (resp - d).norm()
            })
            .collect();
        let max_err = errors.iter().cloned().fold(0.0, f64::max);
        let total: f64 = q.iter().zip(&errors).map(|(a, b)| a * b).sum();
        if total <= 1e-300 {
            break;
        }
        for (qi, e) in q.iter_mut().zip(&errors) {
            *qi = *qi * e / total;
        }
        if (last_max - max_err).abs() < 1e-7 * max_err.max(1e-12) {
            break;
        }
        last_max = max_err;
    }
    Ok(h)
}

/// Gaussian elimination with partial pivoting on a complex Hermitian system.
fn solve_complex(mut a: Vec<Vec<Complex64>>, mut b: Vec<Complex64>) -> DspResult<Vec<Complex64>> {
    let n = b.len();
    for col in 0..n {
        let pivot = (col..n).max_by(|x, y| a[*x][col].norm().total_cmp(&a[*y][col].norm())).unwrap();
        if a[pivot][col].norm() < 1e-14 {
            return Err(DspError::InvalidArgument("the design grid is rank deficient".into()));
        }
        a.swap(col, pivot);
        b.swap(col, pivot);
        for r in col + 1..n {
            let f = a[r][col] / a[col][col];
            if f.norm() == 0.0 {
                continue;
            }
            for c in col..n {
                let v = a[col][c];
                a[r][c] -= f * v;
            }
            let v = b[col];
            b[r] -= f * v;
        }
    }
    let mut x = vec![Complex64::new(0.0, 0.0); n];
    for r in (0..n).rev() {
        let mut s = b[r];
        for c in r + 1..n {
            s -= a[r][c] * x[c];
        }
        x[r] = s / a[r][r];
    }
    Ok(x)
}

// ---------------------------------------------------------------------------------------------
// allpass tools

/// Cascade of first- and second-order allpass sections from pole positions (radius, angle in
/// radians); a real pole uses a first-order section. Returns (b, a) of the product (`dsp.AllpassFilter`
/// built from `allpass` sections).
pub fn allpass_from_poles(poles: &[(f64, f64)]) -> DspResult<(Vec<f64>, Vec<f64>)> {
    let mut b = vec![1.0];
    let mut a = vec![1.0];
    for &(r, theta) in poles {
        if !(r.abs() < 1.0) {
            return Err(DspError::InvalidArgument(format!("pole radius {r} is not inside the unit circle")));
        }
        // a numerically real pole (tiny angle from the root finder) is a first-order section
        if theta.abs() < 1e-7 || (theta.abs() - PI).abs() < 1e-7 {
            let p = if theta.abs() < 1e-7 { r } else { -r };
            // first order: (-p + z⁻¹) / (1 - p z⁻¹)
            b = poly_mul(&b, &[-p, 1.0]);
            a = poly_mul(&a, &[1.0, -p]);
        } else {
            // second order: (r² - 2 r cosθ z⁻¹ + z⁻²) / (1 - 2 r cosθ z⁻¹ + r² z⁻²)
            let c = 2.0 * r * theta.cos();
            b = poly_mul(&b, &[r * r, -c, 1.0]);
            a = poly_mul(&a, &[1.0, -c, r * r]);
        }
    }
    Ok((b, a))
}

/// Coupled-allpass decomposition (`tf2ca`) of an odd-order lowpass with poles on the Butterworth /
/// Chebyshev / elliptic pattern: H(z) = ½ (A1(z) + A2(z)) where the poles alternate between the two
/// allpass branches in order of increasing angle. Returns ((b1, a1), (b2, a2)) and the maximum
/// deviation |½(A1 + A2) - H| on a frequency grid, which is ~0 when the decomposition is exact.
pub fn tf2ca(b: &[f64], a: &[f64]) -> DspResult<((Vec<f64>, Vec<f64>), (Vec<f64>, Vec<f64>), f64)> {
    // common trailing zeros (padding from second-order sections) are a cancelled delay
    let (mut b, mut a) = (b.to_vec(), a.to_vec());
    while b.len() > 1 && a.len() > 1 && b.last() == Some(&0.0) && a.last() == Some(&0.0) {
        b.pop();
        a.pop();
    }
    let (b, a) = (b.as_slice(), a.as_slice());
    let poles: Vec<Complex64> = polynomial_roots(a).into_iter().filter(|p| p.norm() > 1e-12).collect();
    if poles.iter().any(|p| p.norm() >= 1.0) {
        return Err(DspError::InvalidArgument("tf2ca needs a stable filter".into()));
    }
    // group poles: real ones and conjugate pairs with non-negative angle, sorted by angle
    let mut groups: Vec<(f64, f64)> = Vec::new();
    for p in &poles {
        if p.im >= -1e-9 {
            groups.push((p.norm(), p.arg().abs()));
        }
    }
    groups.sort_by(|x, y| x.1.total_cmp(&y.1));
    let (mut g1, mut g2) = (Vec::new(), Vec::new());
    for (i, g) in groups.iter().enumerate() {
        if i % 2 == 0 { g1.push(*g) } else { g2.push(*g) }
    }
    let (b1, a1) = allpass_from_poles(&g1)?;
    let (b2, a2) = allpass_from_poles(&g2)?;
    let mut worst = 0.0f64;
    for i in 0..256 {
        let w = PI * (i as f64 + 0.5) / 256.0;
        let h = response(b, a, w);
        let sum = 0.5 * (response(&b1, &a1, w) + response(&b2, &a2, w));
        worst = worst.max((h - sum).norm());
    }
    Ok(((b1, a1), (b2, a2), worst))
}

/// Group delay (samples) of b/a at normalised frequency w (radians).
fn group_delay(b: &[f64], a: &[f64], w: f64) -> f64 {
    let gd_part = |p: &[f64]| -> f64 {
        // -d/dω arg P(e^{jω}) = Re( Σ k p_k e^{-jkω} / Σ p_k e^{-jkω} )
        let mut num = Complex64::new(0.0, 0.0);
        let mut den = Complex64::new(0.0, 0.0);
        for (k, &pk) in p.iter().enumerate() {
            let e = Complex64::from_polar(pk, -(k as f64) * w);
            num += e * k as f64;
            den += e;
        }
        if den.norm() < 1e-300 { 0.0 } else { (num / den).re }
    };
    gd_part(b) - gd_part(a)
}

/// Group-delay equaliser (`iirgrpdelay`): `sections` second-order allpass sections whose pole radii
/// and angles are optimised (Nelder–Mead) so that the group delay of `filter + equaliser` is as flat
/// as possible over the band `band` (normalised, 1 = Nyquist). Returns (b, a) of the equaliser, the
/// peak-to-peak group delay before and after, in samples.
pub fn iirgrpdelay(b: &[f64], a: &[f64], sections: usize, band: (f64, f64)) -> DspResult<(Vec<f64>, Vec<f64>, f64, f64)> {
    let sections = sections.max(1);
    let grid: Vec<f64> = (0..128).map(|i| PI * (band.0 + (band.1 - band.0) * (i as f64 + 0.5) / 128.0)).collect();
    let base: Vec<f64> = grid.iter().map(|&w| group_delay(b, a, w)).collect();
    let ripple = |gd: &[f64]| gd.iter().cloned().fold(f64::NEG_INFINITY, f64::max) - gd.iter().cloned().fold(f64::INFINITY, f64::min);
    let before = ripple(&base);
    let objective = |x: &[f64]| -> f64 {
        let poles: Vec<(f64, f64)> = (0..sections).map(|k| ((x[2 * k]).tanh() * 0.98, PI * (0.5 + 0.5 * (x[2 * k + 1]).tanh()))).collect();
        let Ok((eb, ea)) = allpass_from_poles(&poles) else { return 1e9 };
        let total: Vec<f64> = grid.iter().zip(&base).map(|(&w, &g)| g + group_delay(&eb, &ea, w)).collect();
        ripple(&total)
    };
    // start the sections spread across the band
    let mut x0 = Vec::with_capacity(2 * sections);
    for k in 0..sections {
        x0.push(1.0); // radius tanh(1)·0.98 ≈ 0.75
        let angle = band.0 + (band.1 - band.0) * (k as f64 + 0.5) / sections as f64;
        x0.push((2.0 * angle - 1.0).clamp(-0.99, 0.99).atanh());
    }
    let r = nelder_mead(&objective, &x0, 1e-6, 1e-8, 4000);
    let poles: Vec<(f64, f64)> = (0..sections).map(|k| ((r.x[2 * k]).tanh() * 0.98, PI * (0.5 + 0.5 * (r.x[2 * k + 1]).tanh()))).collect();
    let (eb, ea) = allpass_from_poles(&poles)?;
    Ok((eb, ea, before, r.value))
}

#[cfg(test)]
mod tests {
    use super::*;

    fn mag(b: &[f64], a: &[f64], f: f64) -> f64 {
        response(b, a, PI * f).norm()
    }

    #[test]
    fn maxflat_designs_are_flat_and_cut_where_asked() {
        let h = maxflat_fir(10, 0.4).unwrap();
        assert_eq!(h.len() % 2, 1);
        let sum: f64 = h.iter().sum();
        assert!((sum - 1.0).abs() < 1e-9, "DC gain {sum}");
        assert!(mag(&h, &[1.0], 0.02) > 0.999 && mag(&h, &[1.0], 0.95) < 0.02);
        let wc = (0..1000).map(|i| i as f64 / 1000.0).find(|&f| mag(&h, &[1.0], f) < 0.5f64.sqrt()).unwrap();
        assert!((wc - 0.4).abs() < 0.12, "half-power at {wc}");
        // IIR with nb = na = 4 is a Butterworth filter: compare with the direct design
        let (b, a) = maxflat_iir(4, 4, 0.3).unwrap();
        let sos = crate::iir::design(crate::iir::FilterKind::Lowpass, crate::iir::IirDesign::Butterworth, 4, &[0.15], 1.0).unwrap();
        let (bb, ba) = crate::filtana::sos2tf(&sos);
        for f in [0.05, 0.2, 0.3, 0.5, 0.8] {
            assert!((mag(&b, &a, f) - mag(&bb, &ba, f)).abs() < 1e-6, "f={f}: {} vs {}", mag(&b, &a, f), mag(&bb, &ba, f));
        }
        // more zeros than poles: still unit at DC, -3 dB at the cutoff, zero at Nyquist
        let (b, a) = maxflat_iir(6, 3, 0.2).unwrap();
        assert!(
            (mag(&b, &a, 0.0) - 1.0).abs() < 1e-9 && (mag(&b, &a, 0.2) - 0.5f64.sqrt()).abs() < 1e-6 && mag(&b, &a, 1.0) < 1e-9,
            "{} {} {}",
            mag(&b, &a, 0.0),
            mag(&b, &a, 0.2),
            mag(&b, &a, 1.0)
        );
        assert!(polynomial_roots(&a).iter().all(|p| p.norm() < 1.0));
        assert!(maxflat_iir(6, 3, 0.5).is_err(), "a cutoff too high for the zero/pole split is refused");
    }

    #[test]
    fn constrained_least_squares_respects_its_bounds() {
        let h = fircls1(54, 0.3, 0.02, 0.008).unwrap();
        assert_eq!(h.len(), 55);
        // the automatic transition is 2/order on each side for these bounds
        let gap = 2.0 / 54.0 + 1e-9;
        for i in 0..=300 {
            let f = i as f64 / 300.0;
            let m = mag(&h, &[1.0], f);
            // bounds hold on the design grid; between grid points the overshoot is below 5e-4
            if f <= 0.3 - gap {
                assert!(m <= 1.0 + 0.02 + 5e-4 && m >= 1.0 - 0.02 - 5e-4, "passband f={f} m={m}");
            } else if f >= 0.3 + gap {
                assert!(m <= 0.008 + 5e-4, "stopband f={f} m={m}");
            }
        }
        let bands = [
            ClsBand { low: 0.0, high: 0.2, desired: 0.0, upper: 0.01, lower: -0.01 },
            ClsBand { low: 0.3, high: 0.6, desired: 1.0, upper: 1.03, lower: 0.97 },
            ClsBand { low: 0.7, high: 1.0, desired: 0.0, upper: 0.01, lower: -0.01 },
        ];
        let h = fircls(40, &bands).unwrap();
        assert!((mag(&h, &[1.0], 0.45) - 1.0).abs() < 0.03 && mag(&h, &[1.0], 0.1) < 0.011 && mag(&h, &[1.0], 0.85) < 0.011);
    }

    #[test]
    fn complex_equiripple_designs_a_one_sided_filter() {
        // positive frequencies only: a complex (analytic) bandpass over 0.1..0.5
        let one = Complex64::new(1.0, 0.0);
        let zero = Complex64::new(0.0, 0.0);
        let bands = [
            ComplexBand { low: -1.0, high: -0.1, desired_low: zero, desired_high: zero, weight: 1.0 },
            ComplexBand { low: 0.1, high: 0.5, desired_low: one, desired_high: one, weight: 1.0 },
            ComplexBand { low: 0.7, high: 1.0, desired_low: zero, desired_high: zero, weight: 1.0 },
        ];
        let h = cfirpm(40, &bands).unwrap();
        assert_eq!(h.len(), 41);
        let resp = |f: f64| -> f64 {
            let w = PI * f;
            h.iter().enumerate().fold(Complex64::new(0.0, 0.0), |acc, (k, c)| acc + c * Complex64::from_polar(1.0, -(k as f64) * w)).norm()
        };
        assert!((resp(0.3) - 1.0).abs() < 0.1, "passband {}", resp(0.3));
        assert!(resp(-0.3) < 0.15 && resp(0.8) < 0.15, "stopbands {} {}", resp(-0.3), resp(0.8));
    }

    #[test]
    fn allpass_sections_decompose_and_equalise() {
        let (b, a) = allpass_from_poles(&[(0.5, 1.0), (0.3, 0.0)]).unwrap();
        for f in [0.1, 0.4, 0.9] {
            assert!((mag(&b, &a, f) - 1.0).abs() < 1e-9);
        }
        let sos = crate::iir::design(crate::iir::FilterKind::Lowpass, crate::iir::IirDesign::Butterworth, 5, &[0.2], 1.0).unwrap();
        let (bb, ba) = crate::filtana::sos2tf(&sos);
        let (_, _, worst) = tf2ca(&bb, &ba).unwrap();
        assert!(worst < 1e-6, "coupled allpass deviation {worst}");
        let (_, _, before, after) = iirgrpdelay(&bb, &ba, 2, (0.0, 0.35)).unwrap();
        assert!(after < before, "group delay ripple {before} -> {after}");
    }
}
