//! Filter analysis and representation conversions (MATLAB `tf2zpk`, `zpk2tf`, `tf2sos`,
//! `sos2tf`, `zp2sos`, `sos2zp`, `tf2ss`, `ss2tf`, `tf2latc`, `latc2tf`, `latcfilt`, `residuez`,
//! `isminphase`, `ismaxphase`, `islinphase`, `isallpass`, `filtord`, `filternorm`, `phasedelay`,
//! `freqs`, `fftfilt`, `deconv`, `cconv`, `conv2`, `xcov`, `xcorr2`, `corrmtx`, `convmtx`).

use crate::iir::{Sos, Zpk, zpk2sos};
use crate::linalg::Mat;
use crate::spectral::{irfft, rfft};
use crate::transforms::{freqz_ba, polynomial_roots, sos_to_ba, sos_zeros_poles, unwrap_phase};
use crate::{Complex64, DspError, DspResult};

/// Real polynomial coefficients (descending powers) from complex roots; conjugate pairs give real
/// coefficients, tiny imaginary parts are dropped.
pub fn poly_from_roots(roots: &[Complex64]) -> Vec<f64> {
    let mut p: Vec<Complex64> = vec![Complex64::new(1.0, 0.0)];
    for r in roots {
        let mut next = vec![Complex64::new(0.0, 0.0); p.len() + 1];
        for (i, c) in p.iter().enumerate() {
            next[i] += *c;
            next[i + 1] -= *c * *r;
        }
        p = next;
    }
    p.iter().map(|c| c.re).collect()
}

/// Zeros, poles and gain of a transfer function (`tf2zpk`).
pub fn tf2zpk(b: &[f64], a: &[f64]) -> DspResult<Zpk> {
    let b: Vec<f64> = trim_leading(b);
    let a: Vec<f64> = trim_leading(a);
    if a.is_empty() || b.is_empty() {
        return Err(DspError::InvalidArgument("empty polynomial".into()));
    }
    let k = b[0] / a[0];
    Ok(Zpk { z: polynomial_roots(&b), p: polynomial_roots(&a), k })
}

fn trim_leading(v: &[f64]) -> Vec<f64> {
    let t: Vec<f64> = v.iter().copied().skip_while(|x| *x == 0.0).collect();
    if t.is_empty() { vec![0.0] } else { t }
}

/// Transfer function from zeros, poles and gain (`zpk2tf`).
pub fn zpk2tf(zpk: &Zpk) -> (Vec<f64>, Vec<f64>) {
    let mut b = poly_from_roots(&zpk.z);
    b.iter_mut().for_each(|v| *v *= zpk.k);
    (b, poly_from_roots(&zpk.p))
}

/// Second-order sections from a transfer function (`tf2sos`).
pub fn tf2sos(b: &[f64], a: &[f64]) -> DspResult<Sos> {
    zpk2sos(&tf2zpk(b, a)?)
}

/// Transfer function from second-order sections (`sos2tf`).
pub fn sos2tf(sos: &Sos) -> (Vec<f64>, Vec<f64>) {
    sos_to_ba(sos)
}

/// Zeros, poles and gain from second-order sections (`sos2zp`).
pub fn sos2zp(sos: &Sos) -> Zpk {
    let (z, p) = sos_zeros_poles(sos);
    let k = sos.sections.iter().map(|s| s[0]).product();
    Zpk { z, p, k }
}

/// Controllable canonical state space (A, B, C, D) from a transfer function (`tf2ss`).
pub fn tf2ss(b: &[f64], a: &[f64]) -> DspResult<(Mat, Vec<f64>, Vec<f64>, f64)> {
    let a = trim_leading(a);
    let n = a.len() - 1;
    let a0 = a[0];
    let an: Vec<f64> = a.iter().map(|v| v / a0).collect();
    // pad b to the length of a
    let mut bn = vec![0.0; a.len()];
    let b = trim_leading(b);
    if b.len() > a.len() {
        return Err(DspError::InvalidArgument("the numerator order must not exceed the denominator order for a proper state space".into()));
    }
    let offset = a.len() - b.len();
    for (i, v) in b.iter().enumerate() {
        bn[offset + i] = v / a0;
    }
    let d = bn[0];
    if n == 0 {
        return Ok((Mat::zeros(0, 0), Vec::new(), Vec::new(), d));
    }
    let mut am = Mat::zeros(n, n);
    for j in 0..n {
        am.set(0, j, -an[j + 1]);
    }
    for i in 1..n {
        am.set(i, i - 1, 1.0);
    }
    let mut bv = vec![0.0; n];
    bv[0] = 1.0;
    let cv: Vec<f64> = (0..n).map(|j| bn[j + 1] - an[j + 1] * d).collect();
    Ok((am, bv, cv, d))
}

/// Transfer function from a single-input single-output state space (`ss2tf`), by the
/// Faddeev–LeVerrier characteristic polynomial.
pub fn ss2tf(a: &Mat, b: &[f64], c: &[f64], d: f64) -> DspResult<(Vec<f64>, Vec<f64>)> {
    let n = a.rows;
    if a.cols != n || b.len() != n || c.len() != n {
        return Err(DspError::InvalidArgument("ss2tf needs a square A with matching B and C".into()));
    }
    // den = det(sI - A) = s^n + c1 s^(n-1) + ... ; M_k adjugate recursion
    let mut den = vec![1.0];
    let mut m = Mat::identity(n);
    let mut num_terms: Vec<f64> = vec![0.0; n + 1];
    num_terms[0] = d;
    for k in 1..=n {
        // numerator coefficient of s^(n-k): c^T M_{k-1} b + d * den_k
        let cmb: f64 = (0..n).map(|i| c[i] * (0..n).map(|j| m.get(i, j) * b[j]).sum::<f64>()).sum();
        let am = mat_mul(a, &m);
        let trace: f64 = (0..n).map(|i| am.get(i, i)).sum();
        let ck = -trace / k as f64;
        den.push(ck);
        num_terms[k] = cmb + d * ck;
        // M_k = A M_{k-1} + c_k I
        let mut next = am;
        for i in 0..n {
            let v = next.get(i, i) + ck;
            next.set(i, i, v);
        }
        m = next;
    }
    Ok((num_terms, den))
}

fn mat_mul(a: &Mat, b: &Mat) -> Mat {
    let mut out = Mat::zeros(a.rows, b.cols);
    for i in 0..a.rows {
        for j in 0..b.cols {
            let mut s = 0.0;
            for k in 0..a.cols {
                s += a.get(i, k) * b.get(k, j);
            }
            out.set(i, j, s);
        }
    }
    out
}

/// Lattice (reflection) and ladder coefficients of an IIR filter (`tf2latc`); for an all-pole
/// filter the ladder is empty.
pub fn tf2latc(b: &[f64], a: &[f64]) -> DspResult<(Vec<f64>, Vec<f64>)> {
    let a = trim_leading(a);
    let an: Vec<f64> = a.iter().map(|v| v / a[0]).collect();
    let bn: Vec<f64> = b.iter().map(|v| v / a[0]).collect();
    let k = crate::sysid::poly2rc(&an)?;
    let p = an.len() - 1;
    if bn.len() == 1 {
        return Ok((k, vec![bn[0]]));
    }
    // ladder: v_m from the backward recursion with the lower-order polynomials
    let mut polys: Vec<Vec<f64>> = vec![an.clone()];
    let mut cur = an.clone();
    for m in (1..=p).rev() {
        let km = cur[m];
        let prev: Vec<f64> = (0..m).map(|i| (cur[i] - km * cur[m - i]) / (1.0 - km * km)).collect();
        polys.push(prev.clone());
        cur = prev;
    }
    polys.reverse(); // polys[m] = A_m
    let mut bcur = bn.clone();
    bcur.resize(p + 1, 0.0);
    let mut v = vec![0.0; p + 1];
    for m in (0..=p).rev() {
        v[m] = bcur[m];
        // subtract v_m * reversed A_m
        let am = &polys[m];
        for i in 0..=m {
            bcur[i] -= v[m] * am[m - i];
        }
    }
    Ok((k, v))
}

/// Transfer function from lattice and ladder coefficients (`latc2tf`).
pub fn latc2tf(k: &[f64], v: &[f64]) -> (Vec<f64>, Vec<f64>) {
    let a = crate::sysid::rc2poly(k);
    let p = k.len();
    let mut b = vec![0.0; p + 1];
    // A_m polynomials by step-up
    let mut cur = vec![1.0];
    let mut polys = vec![cur.clone()];
    for (m, &km) in k.iter().enumerate() {
        let mut next = vec![0.0; m + 2];
        next[0] = 1.0;
        for i in 1..=m {
            next[i] = cur[i] + km * cur[m + 1 - i];
        }
        next[m + 1] = km;
        cur = next;
        polys.push(cur.clone());
    }
    for (m, vm) in v.iter().enumerate().take(p + 1) {
        let am = &polys[m];
        for i in 0..=m {
            b[i] += vm * am[m - i];
        }
    }
    (b, a)
}

/// Lattice-ladder filtering (`latcfilt`): IIR when `v` is non-empty, all-zero FIR lattice otherwise.
pub fn latcfilt(k: &[f64], v: &[f64], x: &[f64]) -> Vec<f64> {
    if v.is_empty() {
        // FIR lattice: f_m = f_{m-1} + k_m g_{m-1}[n-1]; g_m = k_m f_{m-1} + g_{m-1}[n-1]
        let p = k.len();
        let mut g_prev = vec![0.0; p + 1];
        let mut out = Vec::with_capacity(x.len());
        for &xn in x {
            let mut f = xn;
            let mut g = vec![0.0; p + 1];
            g[0] = xn;
            for m in 1..=p {
                let f_new = f + k[m - 1] * g_prev[m - 1];
                g[m] = k[m - 1] * f + g_prev[m - 1];
                f = f_new;
            }
            out.push(f);
            g_prev = g;
        }
        out
    } else {
        let (b, a) = latc2tf(k, v);
        crate::transforms::lfilter_ba(&b, &a, x)
    }
}

/// Partial-fraction expansion in z⁻¹ (`residuez`): residues, poles and direct terms, for distinct
/// poles (repeated poles are reported as an error).
pub fn residuez(b: &[f64], a: &[f64]) -> DspResult<(Vec<Complex64>, Vec<Complex64>, Vec<f64>)> {
    let a = trim_leading(a);
    let a0 = a[0];
    let an: Vec<f64> = a.iter().map(|v| v / a0).collect();
    let bn: Vec<f64> = b.iter().map(|v| v / a0).collect();
    let na = an.len() - 1;
    // direct terms when the numerator order ≥ denominator order: polynomial division in z⁻¹
    let (direct, rem) = if bn.len() > na && na > 0 { deconv_z(&bn, &an) } else { (Vec::new(), bn.clone()) };
    let poles = polynomial_roots(&an);
    for (i, p) in poles.iter().enumerate() {
        for q in &poles[i + 1..] {
            if (p - q).norm() < 1e-7 * p.norm().max(1.0) {
                return Err(DspError::InvalidArgument("repeated poles: residuez supports distinct poles only".into()));
            }
        }
    }
    let eval_w = |c: &[f64], w: Complex64| -> Complex64 { c.iter().enumerate().map(|(i, &ci)| ci * w.powu(i as u32)).sum() };
    let residues: Vec<Complex64> = poles
        .iter()
        .enumerate()
        .map(|(i, p)| {
            let w = 1.0 / p;
            let mut denom = Complex64::new(1.0, 0.0);
            for (j, q) in poles.iter().enumerate() {
                if j != i {
                    denom *= 1.0 - q * w;
                }
            }
            eval_w(&rem, w) / denom
        })
        .collect();
    Ok((residues, poles, direct))
}

/// Polynomial division in ascending powers (z⁻¹ representation): returns (quotient, remainder)
/// with the remainder of degree < deg(a).
fn deconv_z(b: &[f64], a: &[f64]) -> (Vec<f64>, Vec<f64>) {
    // work in descending powers by reversing
    let bd: Vec<f64> = b.iter().rev().copied().collect();
    let ad: Vec<f64> = a.iter().rev().copied().collect();
    let (q, r) = deconv(&bd, &ad);
    (q.into_iter().rev().collect(), r.into_iter().rev().collect())
}

/// Polynomial long division (`deconv`): `y = conv(h, q) + r`.
pub fn deconv(y: &[f64], h: &[f64]) -> (Vec<f64>, Vec<f64>) {
    let h = trim_leading(h);
    if y.len() < h.len() || h[0] == 0.0 {
        return (vec![0.0], y.to_vec());
    }
    let mut r = y.to_vec();
    let nq = y.len() - h.len() + 1;
    let mut q = vec![0.0; nq];
    for i in 0..nq {
        let coef = r[i] / h[0];
        q[i] = coef;
        for (j, hj) in h.iter().enumerate() {
            r[i + j] -= coef * hj;
        }
    }
    (q, r)
}

/// Circular convolution of length `n` (`cconv`).
pub fn cconv(a: &[f64], b: &[f64], n: usize) -> Vec<f64> {
    let n = n.max(1);
    let wrap = |v: &[f64]| -> Vec<f64> {
        let mut out = vec![0.0; n];
        for (i, x) in v.iter().enumerate() {
            out[i % n] += x;
        }
        out
    };
    let (fa, fb) = (rfft(&wrap(a)), rfft(&wrap(b)));
    let prod: Vec<Complex64> = fa.iter().zip(&fb).map(|(x, y)| x * y).collect();
    irfft(&prod, n)
}

/// FFT-based FIR filtering by overlap-add (`fftfilt`); same output as `lfilter_fir`.
pub fn fftfilt(h: &[f64], x: &[f64]) -> Vec<f64> {
    let (m, n) = (h.len(), x.len());
    if m == 0 || n == 0 {
        return Vec::new();
    }
    // a short signal fits into one piece
    let block = (8 * m).next_power_of_two().max(256).min(n);
    let nfft = (block + m - 1).next_power_of_two();
    let seg = nfft - m + 1;
    let mut hp = h.to_vec();
    hp.resize(nfft, 0.0);
    let hf = rfft(&hp);
    let mut out = vec![0.0; n + m - 1];
    let mut start = 0;
    while start < n {
        let end = (start + seg).min(n);
        let mut xp = x[start..end].to_vec();
        xp.resize(nfft, 0.0);
        let xf = rfft(&xp);
        let prod: Vec<Complex64> = xf.iter().zip(&hf).map(|(a, b)| a * b).collect();
        let y = irfft(&prod, nfft);
        for (i, v) in y.iter().enumerate().take(end - start + m - 1) {
            if start + i < out.len() {
                out[start + i] += v;
            }
        }
        start = end;
    }
    out.truncate(n);
    out
}

/// 2-D full convolution of row-major matrices (`conv2`).
pub fn conv2(a: &[f64], (ar, ac): (usize, usize), b: &[f64], (br, bc): (usize, usize)) -> (Vec<f64>, (usize, usize)) {
    let (or, oc) = (ar + br - 1, ac + bc - 1);
    let mut out = vec![0.0; or * oc];
    for i in 0..ar {
        for j in 0..ac {
            let v = a[i * ac + j];
            if v == 0.0 {
                continue;
            }
            for p in 0..br {
                for q in 0..bc {
                    out[(i + p) * oc + (j + q)] += v * b[p * bc + q];
                }
            }
        }
    }
    (out, (or, oc))
}

/// 2-D cross-correlation (full) of row-major matrices (`xcorr2`).
pub fn xcorr2(a: &[f64], (ar, ac): (usize, usize), b: &[f64], (br, bc): (usize, usize)) -> (Vec<f64>, (usize, usize)) {
    // correlation = convolution with the flipped kernel
    let flipped: Vec<f64> = (0..br).rev().flat_map(|p| (0..bc).rev().map(move |q| (p, q))).map(|(p, q)| b[p * bc + q]).collect();
    conv2(a, (ar, ac), &flipped, (br, bc))
}

/// Cross-covariance (`xcov`): cross-correlation of the mean-removed signals.
pub fn xcov(x: &[f64], y: &[f64], max_lag: usize) -> (Vec<i64>, Vec<f64>) {
    let (mx, my) = (crate::stats::mean(x), crate::stats::mean(y));
    let xc: Vec<f64> = x.iter().map(|v| v - mx).collect();
    let yc: Vec<f64> = y.iter().map(|v| v - my).collect();
    crate::transforms::cross_correlation(&xc, &yc, max_lag)
}

/// Data matrix for correlation estimates (`corrmtx`, autocorrelation method): rows are windows of
/// `m + 1` samples with zero padding at both ends, scaled by 1/√n.
pub fn corrmtx(x: &[f64], m: usize) -> Mat {
    let n = x.len();
    let rows = n + m;
    let mut out = Mat::zeros(rows, m + 1);
    let scale = 1.0 / (n as f64).sqrt();
    for r in 0..rows {
        for c in 0..=m {
            if r >= c && r - c < n {
                out.set(r, c, x[r - c] * scale);
            }
        }
    }
    out
}

/// Convolution matrix (`convmtx`): `conv(h, x) == convmtx(h, len(x)) · x`.
pub fn convmtx(h: &[f64], n: usize) -> Mat {
    let m = h.len();
    let mut out = Mat::zeros(m + n - 1, n);
    for c in 0..n {
        for (i, hv) in h.iter().enumerate() {
            out.set(c + i, c, *hv);
        }
    }
    out
}

/// Minimum phase: all zeros inside the unit circle (`isminphase`).
pub fn is_minimum_phase(b: &[f64]) -> bool {
    polynomial_roots(b).iter().all(|z| z.norm() < 1.0 + 1e-9)
}

/// Maximum phase: all zeros outside the unit circle (`ismaxphase`).
pub fn is_maximum_phase(b: &[f64]) -> bool {
    let z = polynomial_roots(b);
    !z.is_empty() && z.iter().all(|z| z.norm() > 1.0 - 1e-9)
}

/// Linear phase: FIR with symmetric or antisymmetric coefficients (`islinphase`).
pub fn is_linear_phase(b: &[f64], a: &[f64]) -> bool {
    let a = trim_leading(a);
    if a.len() != 1 {
        return false;
    }
    let n = b.len();
    let sym = (0..n).all(|i| (b[i] - b[n - 1 - i]).abs() < 1e-9);
    let anti = (0..n).all(|i| (b[i] + b[n - 1 - i]).abs() < 1e-9);
    sym || anti
}

/// All-pass: the numerator is the reversed denominator up to a gain (`isallpass`).
pub fn is_allpass(b: &[f64], a: &[f64]) -> bool {
    let a = trim_leading(a);
    let b = trim_leading(b);
    if a.len() != b.len() || a.is_empty() {
        return false;
    }
    let n = a.len();
    let g = b[0] / a[n - 1];
    (0..n).all(|i| (b[i] - g * a[n - 1 - i]).abs() < 1e-9 * (1.0 + a[n - 1 - i].abs()))
}

/// Filter order (`filtord`): the larger polynomial degree after trimming zeros.
pub fn filtord(b: &[f64], a: &[f64]) -> usize {
    let trim = |v: &[f64]| -> usize {
        let t: Vec<f64> = v.iter().copied().skip_while(|x| *x == 0.0).collect();
        let mut t2 = t.clone();
        while t2.len() > 1 && *t2.last().unwrap() == 0.0 {
            t2.pop();
        }
        t2.len().saturating_sub(1)
    };
    trim(b).max(trim(a))
}

/// 2-norm (energy of the impulse response) and ∞-norm (peak magnitude) of a filter (`filternorm`).
pub fn filternorm(b: &[f64], a: &[f64], fs: f64) -> (f64, f64) {
    let mut impulse = vec![0.0; 8192];
    impulse[0] = 1.0;
    let h = crate::transforms::lfilter_ba(b, a, &impulse);
    let l2 = h.iter().map(|v| v * v).sum::<f64>().sqrt();
    let freqs: Vec<f64> = (0..2048).map(|k| k as f64 * fs / 4096.0).collect();
    let linf = freqz_ba(b, a, &freqs, fs).iter().map(|c| c.norm()).fold(0.0, f64::max);
    (l2, linf)
}

/// Phase delay −φ(ω)/ω in samples at the given frequencies (`phasedelay`).
pub fn phasedelay(b: &[f64], a: &[f64], freqs_hz: &[f64], fs: f64) -> Vec<f64> {
    let h = freqz_ba(b, a, freqs_hz, fs);
    let phase = unwrap_phase(&h.iter().map(|c| c.im.atan2(c.re)).collect::<Vec<_>>());
    freqs_hz
        .iter()
        .zip(&phase)
        .map(|(f, p)| {
            let w = 2.0 * std::f64::consts::PI * f / fs;
            if w.abs() < 1e-12 { f64::NAN } else { -p / w }
        })
        .collect()
}

/// Analog frequency response of `b(s)/a(s)` (descending powers of s) at angular frequencies `w` (`freqs`).
pub fn freqs(b: &[f64], a: &[f64], w: &[f64]) -> Vec<Complex64> {
    w.iter()
        .map(|&wi| {
            let s = Complex64::new(0.0, wi);
            let num = b.iter().fold(Complex64::new(0.0, 0.0), |acc, &c| acc * s + c);
            let den = a.iter().fold(Complex64::new(0.0, 0.0), |acc, &c| acc * s + c);
            num / den
        })
        .collect()
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn conversions_round_trip() {
        let b = [0.2, 0.3, 0.1];
        let a = [1.0, -0.9, 0.4];
        let zpk = tf2zpk(&b, &a).unwrap();
        let (b2, a2) = zpk2tf(&zpk);
        for (x, y) in b.iter().zip(&b2) {
            assert!((x - y).abs() < 1e-9, "{b2:?}");
        }
        for (x, y) in a.iter().zip(&a2) {
            assert!((x - y).abs() < 1e-9, "{a2:?}");
        }
        let sos = tf2sos(&b, &a).unwrap();
        let (b3, a3) = sos2tf(&sos);
        for (x, y) in b.iter().zip(&b3) {
            assert!((x - y).abs() < 1e-9);
        }
        for (x, y) in a.iter().zip(&a3) {
            assert!((x - y).abs() < 1e-9);
        }
        let (am, bv, cv, d) = tf2ss(&b, &a).unwrap();
        let (num, den) = ss2tf(&am, &bv, &cv, d).unwrap();
        for (x, y) in a.iter().zip(&den) {
            assert!((x - y).abs() < 1e-9, "{den:?}");
        }
        for (x, y) in b.iter().zip(&num) {
            assert!((x - y).abs() < 1e-9, "{num:?}");
        }
        let (k, v) = tf2latc(&b, &a).unwrap();
        let (b4, a4) = latc2tf(&k, &v);
        for (x, y) in b.iter().zip(&b4) {
            assert!((x - y).abs() < 1e-9, "{b4:?}");
        }
        for (x, y) in a.iter().zip(&a4) {
            assert!((x - y).abs() < 1e-9, "{a4:?}");
        }
        let x: Vec<f64> = (0..50).map(|i| ((i as f64) * 0.37).sin()).collect();
        let y1 = latcfilt(&k, &v, &x);
        let y2 = crate::transforms::lfilter_ba(&b, &a, &x);
        for (p, q) in y1.iter().zip(&y2) {
            assert!((p - q).abs() < 1e-9);
        }
        // FIR lattice
        let kf = crate::sysid::poly2rc(&[1.0, 0.5, 0.2]).unwrap();
        let yf = latcfilt(&kf, &[], &x);
        let yd = crate::transforms::lfilter_ba(&[1.0, 0.5, 0.2], &[1.0], &x);
        for (p, q) in yf.iter().zip(&yd) {
            assert!((p - q).abs() < 1e-9, "{p} {q}");
        }
    }

    #[test]
    fn residues_deconv_and_norms() {
        // H(z) = 1 / ((1 - 0.5 z^-1)(1 + 0.25 z^-1)) → residues 2/3 and 1/3
        let a = [1.0, -0.25, -0.125];
        let (r, p, direct) = residuez(&[1.0], &a).unwrap();
        assert!(direct.is_empty());
        let mut pairs: Vec<(f64, f64)> = p.iter().zip(&r).map(|(p, r)| (p.re, r.re)).collect();
        pairs.sort_by(|x, y| x.0.total_cmp(&y.0));
        assert!((pairs[0].0 + 0.25).abs() < 1e-9 && (pairs[0].1 - 1.0 / 3.0).abs() < 1e-9, "{pairs:?}");
        assert!((pairs[1].0 - 0.5).abs() < 1e-9 && (pairs[1].1 - 2.0 / 3.0).abs() < 1e-9, "{pairs:?}");
        let (q, rem) = deconv(&[1.0, 5.0, 6.0], &[1.0, 2.0]);
        assert!((q[0] - 1.0).abs() < 1e-12 && (q[1] - 3.0).abs() < 1e-12 && rem.iter().all(|v| v.abs() < 1e-12));
        let c = cconv(&[1.0, 2.0, 3.0], &[1.0, 1.0], 3);
        assert!((c[0] - 4.0).abs() < 1e-9 && (c[1] - 3.0).abs() < 1e-9 && (c[2] - 5.0).abs() < 1e-9, "{c:?}");
        let h = [0.25, 0.5, 0.25];
        let x: Vec<f64> = (0..1000).map(|i| (i as f64 * 0.05).sin()).collect();
        let y1 = fftfilt(&h, &x);
        let y2 = crate::fir::lfilter_fir(&h, &x);
        for (p, q) in y1.iter().zip(&y2) {
            assert!((p - q).abs() < 1e-9);
        }
        assert!(is_linear_phase(&h, &[1.0]) && is_minimum_phase(&[1.0, 0.5]) && !is_minimum_phase(&[1.0, 2.0]) && is_maximum_phase(&[1.0, 2.0]));
        assert!(is_allpass(&[0.5, 1.0], &[1.0, 0.5]));
        assert_eq!(filtord(&[1.0, 2.0, 0.0], &[1.0]), 1);
        let (l2, linf) = filternorm(&[1.0], &[1.0, -0.5], 2.0);
        assert!((l2 - (1.0f64 / 0.75).sqrt()).abs() < 1e-6 && (linf - 2.0).abs() < 1e-3, "{l2} {linf}");
        let (c2, (r2, cc2)) = conv2(&[1.0, 2.0, 3.0, 4.0], (2, 2), &[1.0, 1.0, 1.0, 1.0], (2, 2));
        assert_eq!((r2, cc2), (3, 3));
        assert!((c2[4] - 10.0).abs() < 1e-12);
        let fr = freqs(&[1.0], &[1.0, 1.0], &[0.0, 1.0]);
        assert!((fr[0].norm() - 1.0).abs() < 1e-12 && (fr[1].norm() - 1.0 / 2f64.sqrt()).abs() < 1e-12);
    }
}
