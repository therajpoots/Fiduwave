//! IIR filter design and application in second-order sections (SOS).
//!
//! The design path is the same as SciPy's `iirfilter(..., output='sos')`:
//! analog prototype → frequency transform → bilinear transform → `zpk2sos` with
//! "nearest" pairing. `sosfilt`, `sosfilt_zi` and `sosfiltfilt` reproduce SciPy's
//! algorithms including the odd-symmetric padding of `sosfiltfilt`.

use crate::ByValue;
use crate::{Complex64, DspError, DspResult};
use serde::{Deserialize, Serialize};
use std::f64::consts::PI;

#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash, Serialize, Deserialize)]
#[serde(rename_all = "snake_case")]
pub enum FilterKind {
    Lowpass,
    Highpass,
    Bandpass,
    Bandstop,
}

impl FilterKind {
    pub fn as_str(&self) -> &'static str {
        match self {
            FilterKind::Lowpass => "lowpass",
            FilterKind::Highpass => "highpass",
            FilterKind::Bandpass => "bandpass",
            FilterKind::Bandstop => "bandstop",
        }
    }

    pub fn parse(s: &str) -> Option<FilterKind> {
        match s.trim().to_ascii_lowercase().as_str() {
            "lowpass" | "low" | "lp" => Some(FilterKind::Lowpass),
            "highpass" | "high" | "hp" => Some(FilterKind::Highpass),
            "bandpass" | "band" | "bp" => Some(FilterKind::Bandpass),
            "bandstop" | "stop" | "bs" | "notch" => Some(FilterKind::Bandstop),
            _ => None,
        }
    }
}

#[derive(Clone, Copy, Debug, PartialEq, Serialize, Deserialize)]
#[serde(rename_all = "snake_case")]
pub enum IirDesign {
    Butterworth,
    /// Chebyshev type I with passband ripple in dB.
    Chebyshev1 {
        ripple_db: f64,
    },
    /// Chebyshev type II with stopband attenuation in dB.
    Chebyshev2 {
        stop_db: f64,
    },
    /// Elliptic (Cauer) with passband ripple and stopband attenuation in dB.
    Elliptic {
        ripple_db: f64,
        stop_db: f64,
    },
    /// Bessel–Thomson, phase-normalised as SciPy's default (`norm='phase'`).
    Bessel,
}

impl IirDesign {
    pub fn name(&self) -> &'static str {
        match self {
            IirDesign::Butterworth => "butterworth",
            IirDesign::Chebyshev1 { .. } => "chebyshev1",
            IirDesign::Chebyshev2 { .. } => "chebyshev2",
            IirDesign::Elliptic { .. } => "elliptic",
            IirDesign::Bessel => "bessel",
        }
    }

    /// Build from the names used in pipeline files.
    pub fn from_params(name: &str, ripple_db: f64, stop_db: f64) -> IirDesign {
        match name.trim().to_ascii_lowercase().as_str() {
            "chebyshev1" | "cheby1" => IirDesign::Chebyshev1 { ripple_db },
            "chebyshev2" | "cheby2" => IirDesign::Chebyshev2 { stop_db },
            "elliptic" | "ellip" | "cauer" => IirDesign::Elliptic { ripple_db, stop_db },
            "bessel" => IirDesign::Bessel,
            _ => IirDesign::Butterworth,
        }
    }

    /// SciPy `ftype` name for Python export.
    pub fn scipy_ftype(&self) -> &'static str {
        match self {
            IirDesign::Butterworth => "butter",
            IirDesign::Chebyshev1 { .. } => "cheby1",
            IirDesign::Chebyshev2 { .. } => "cheby2",
            IirDesign::Elliptic { .. } => "ellip",
            IirDesign::Bessel => "bessel",
        }
    }
}

/// Second-order sections `[b0, b1, b2, a0, a1, a2]`, `a0 == 1`.
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize, Default)]
pub struct Sos {
    pub sections: Vec<[f64; 6]>,
}

impl Sos {
    pub fn n_sections(&self) -> usize {
        self.sections.len()
    }

    /// DC gain of the whole cascade.
    pub fn dc_gain(&self) -> f64 {
        self.sections.iter().map(|s| (s[0] + s[1] + s[2]) / (s[3] + s[4] + s[5])).product()
    }
}

/// Zeros, poles and gain.
#[derive(Clone, Debug)]
pub struct Zpk {
    pub z: Vec<Complex64>,
    pub p: Vec<Complex64>,
    pub k: f64,
}

fn c(re: f64, im: f64) -> Complex64 {
    Complex64::new(re, im)
}

fn prod_neg(v: &[Complex64]) -> Complex64 {
    v.iter().fold(c(1.0, 0.0), |acc, x| acc * (-x))
}

/// Butterworth analog lowpass prototype (SciPy `buttap`).
pub fn butter_prototype(n: usize) -> Zpk {
    let mut p = Vec::with_capacity(n);
    let mut m = -(n as i64) + 1;
    while m < n as i64 {
        let ang = PI * m as f64 / (2.0 * n as f64);
        p.push(-Complex64::new(0.0, ang).exp());
        m += 2;
    }
    Zpk { z: Vec::new(), p, k: 1.0 }
}

/// Chebyshev type I analog lowpass prototype (SciPy `cheb1ap`).
pub fn cheby1_prototype(n: usize, rp_db: f64) -> Zpk {
    let eps = (10f64.powf(0.1 * rp_db) - 1.0).sqrt();
    let mu = (1.0 / n as f64) * (1.0 / eps).asinh();
    let mut p = Vec::with_capacity(n);
    let mut m = -(n as i64) + 1;
    while m < n as i64 {
        let theta = PI * m as f64 / (2.0 * n as f64);
        // -sinh(mu + i theta)
        let s = Complex64::new(mu, theta).sinh();
        p.push(-s);
        m += 2;
    }
    let mut k = prod_neg(&p).re;
    if n % 2 == 0 {
        k /= (1.0 + eps * eps).sqrt();
    }
    Zpk { z: Vec::new(), p, k }
}

/// Chebyshev type II analog lowpass prototype (SciPy `cheb2ap`).
pub fn cheby2_prototype(n: usize, rs_db: f64) -> Zpk {
    let de = 1.0 / (10f64.powf(0.1 * rs_db) - 1.0).sqrt();
    let mu = (1.0 / de).asinh() / n as f64;
    let mut m: Vec<i64> = Vec::new();
    if n % 2 == 1 {
        let mut i = -(n as i64) + 1;
        while i < 0 {
            m.push(i);
            i += 2;
        }
        let mut i = 2;
        while i < n as i64 {
            m.push(i);
            i += 2;
        }
    } else {
        let mut i = -(n as i64) + 1;
        while i < n as i64 {
            m.push(i);
            i += 2;
        }
    }
    let z: Vec<Complex64> = m
        .iter()
        .map(|&mi| {
            let s = (mi as f64 * PI / (2.0 * n as f64)).sin();
            -(c(0.0, 1.0) / c(s, 0.0)).conj()
        })
        .collect();
    let mut p = Vec::with_capacity(n);
    let mut i = -(n as i64) + 1;
    while i < n as i64 {
        let ang = PI * i as f64 / (2.0 * n as f64);
        let pp = -Complex64::new(0.0, ang).exp();
        let warped = c(mu.sinh() * pp.re, mu.cosh() * pp.im);
        p.push(c(1.0, 0.0) / warped);
        i += 2;
    }
    let k = (prod_neg(&p) / prod_neg(&z)).re;
    Zpk { z, p, k }
}

// ---------------------------------------------------------------------------------------------
// Elliptic functions (for the elliptic prototype), as in SciPy / Cephes
// ---------------------------------------------------------------------------------------------

fn agm(a0: f64, b0: f64) -> f64 {
    let (mut a, mut b) = (a0, b0);
    for _ in 0..60 {
        let an = 0.5 * (a + b);
        let bn = (a * b).sqrt();
        if (an - bn).abs() <= 1e-16 * an.abs() {
            return an;
        }
        a = an;
        b = bn;
    }
    a
}

/// Complete elliptic integral of the first kind K(m) (parameter m = k²).
pub fn ellipk(m: f64) -> f64 {
    if m >= 1.0 {
        return f64::INFINITY;
    }
    PI / (2.0 * agm(1.0, (1.0 - m).sqrt()))
}

/// K(1 − p), computed accurately for small `p`.
pub fn ellipkm1(p: f64) -> f64 {
    if p <= 0.0 {
        return f64::INFINITY;
    }
    PI / (2.0 * agm(1.0, p.sqrt()))
}

/// Jacobi elliptic functions `(sn, cn, dn)` of real `u` with parameter `m` (Cephes `ellpj`).
pub fn ellipj(u: f64, m: f64) -> (f64, f64, f64) {
    if m < 1e-9 {
        let t = u.sin();
        let b = u.cos();
        let ai = 0.25 * m * (u - t * b);
        return (t - ai * b, b + ai * t, 1.0 - 0.5 * m * t * t);
    }
    if m >= 0.9999999999 {
        let ai = 0.25 * (1.0 - m);
        let b = u.cosh();
        let t = u.tanh();
        let phi = 1.0 / b;
        let twon = b * u.sinh();
        let sn = t + ai * (twon - u) / (b * b);
        let ai2 = ai * t * phi;
        let cn = phi - ai2 * (twon - u);
        let dn = phi + ai2 * (twon + u);
        return (sn, cn, dn);
    }
    let mut a = [0.0f64; 9];
    let mut cc = [0.0f64; 9];
    a[0] = 1.0;
    let mut b = (1.0 - m).sqrt();
    cc[0] = m.sqrt();
    let mut twon = 1.0;
    let mut i = 0;
    while (cc[i] / a[i]).abs() > 1.1e-16 {
        if i > 7 {
            break;
        }
        let ai = a[i];
        i += 1;
        cc[i] = 0.5 * (ai - b);
        let t = (ai * b).sqrt();
        a[i] = 0.5 * (ai + b);
        b = t;
        twon *= 2.0;
    }
    let mut phi = twon * a[i] * u;
    let mut bb = phi;
    while i > 0 {
        let t = cc[i] * phi.sin() / a[i];
        bb = phi;
        phi = 0.5 * (t.asin() + phi);
        i -= 1;
    }
    let sn = phi.sin();
    let cn = phi.cos();
    let dnfac = (phi - bb).cos();
    let dn = if dnfac.abs() < 0.1 { (1.0 - m * sn * sn).sqrt() } else { cn / dnfac };
    (sn, cn, dn)
}

/// Inverse Jacobi sn for complex `w` (SciPy `_arc_jac_sn`, Landen transformation).
fn arc_jac_sn(w: Complex64, m: f64) -> Complex64 {
    let complement = |kx: Complex64| -> Complex64 { ((Complex64::new(1.0, 0.0) - kx) * (Complex64::new(1.0, 0.0) + kx)).sqrt() };
    let k = m.sqrt();
    if k >= 1.0 {
        return w.atanh();
    }
    let mut ks = vec![k];
    for _ in 0..12 {
        let k_ = *ks.last().unwrap();
        if k_ == 0.0 {
            break;
        }
        let k_p = ((1.0 - k_) * (1.0 + k_)).sqrt();
        let next = (1.0 - k_p) / (1.0 + k_p);
        ks.push(next);
        if next == 0.0 {
            break;
        }
    }
    let big_k = ks[1..].iter().fold(1.0, |acc, v| acc * (1.0 + v)) * PI / 2.0;
    let mut wn = w;
    for i in 0..ks.len() - 1 {
        let kn = ks[i];
        let knext = ks[i + 1];
        wn = 2.0 * wn / ((1.0 + knext) * (Complex64::new(1.0, 0.0) + complement(kn * wn)));
    }
    let u = 2.0 / PI * wn.asin();
    big_k * u
}

/// Real inverse sc with complementary modulus: solve `w = sc(z, 1 − m)`.
fn arc_jac_sc1(w: f64, m: f64) -> f64 {
    arc_jac_sn(Complex64::new(0.0, w), m).im
}

/// Elliptic (Cauer) analog lowpass prototype (SciPy `ellipap`): `rp` dB passband ripple,
/// `rs` dB stopband attenuation.
pub fn ellip_prototype(n: usize, rp_db: f64, rs_db: f64) -> DspResult<Zpk> {
    if rp_db <= 0.0 || rs_db <= rp_db {
        return Err(DspError::InvalidArgument("elliptic design needs 0 < passband ripple < stopband attenuation (dB)".into()));
    }
    if n == 1 {
        let p = -(1.0 / (10f64.powf(0.1 * rp_db) - 1.0)).sqrt();
        return Ok(Zpk { z: Vec::new(), p: vec![c(p, 0.0)], k: -p });
    }
    let eps_sq = 10f64.powf(0.1 * rp_db) - 1.0;
    let eps = eps_sq.sqrt();
    let ck1_sq = eps_sq / (10f64.powf(0.1 * rs_db) - 1.0);
    if ck1_sq <= 0.0 || (1.0 - ck1_sq).abs() < 1e-15 {
        return Err(DspError::InvalidArgument("cannot design an elliptic filter with these ripple values".into()));
    }
    let val0 = ellipk(ck1_sq);
    let val1 = ellipkm1(ck1_sq);
    let krat = n as f64 * val0 / val1;
    // solve K(m)/K(1-m) = krat for m in (0, 1); the ratio increases monotonically with m
    let ratio = |m: f64| ellipk(m) / ellipkm1(m);
    let (mut lo, mut hi) = (1e-300f64, 1.0 - 1e-16);
    for _ in 0..400 {
        let mid = 0.5 * (lo + hi);
        if ratio(mid) < krat {
            lo = mid
        } else {
            hi = mid
        }
        if hi - lo < 1e-17 * hi {
            break;
        }
    }
    let m = 0.5 * (lo + hi);
    let capk = ellipk(m);
    let mut j: Vec<f64> = Vec::new();
    let mut jj = (1 - n % 2) as f64;
    while jj < n as f64 {
        j.push(jj);
        jj += 2.0;
    }
    let mut s = Vec::new();
    let mut cv = Vec::new();
    let mut dv = Vec::new();
    for &ji in &j {
        let (sn, cn, dn) = ellipj(ji * capk / n as f64, m);
        s.push(sn);
        cv.push(cn);
        dv.push(dn);
    }
    let mut z: Vec<Complex64> = s.iter().filter(|v| v.abs() > 2.2e-16).map(|v| c(0.0, 1.0 / (m.sqrt() * v))).collect();
    let conj: Vec<Complex64> = z.iter().map(|v| v.conj()).collect();
    z.extend(conj);
    let r = arc_jac_sc1(1.0 / eps, ck1_sq);
    let v0 = capk * r / (n as f64 * val0);
    let (sv, cvv, dvv) = ellipj(v0, 1.0 - m);
    let mut p: Vec<Complex64> = (0..j.len())
        .map(|i| {
            let num = c(cv[i] * dv[i] * sv * cvv, s[i] * dvv);
            let den = 1.0 - (dv[i] * sv).powi(2);
            -num / den
        })
        .collect();
    if n % 2 == 1 {
        let norm: f64 = p.iter().map(|v| v.norm_sqr()).sum::<f64>().sqrt();
        let newp: Vec<Complex64> = p.iter().filter(|v| v.im.abs() > 2.2e-16 * norm).map(|v| v.conj()).collect();
        p.extend(newp);
    } else {
        let conj: Vec<Complex64> = p.iter().map(|v| v.conj()).collect();
        p.extend(conj);
    }
    let mut k = (prod_neg(&p) / prod_neg(&z)).re;
    if n % 2 == 0 {
        k /= (1.0 + eps_sq).sqrt();
    }
    Ok(Zpk { z, p, k })
}

/// Bessel–Thomson analog lowpass prototype (SciPy `besselap(N, norm='phase')`): the poles are the
/// roots of the reverse Bessel polynomial, scaled so the phase response reaches half its maximum
/// at 1 rad/s; the DC gain is 1.
pub fn bessel_prototype(n: usize) -> DspResult<Zpk> {
    if n == 0 || n > 25 {
        return Err(DspError::InvalidArgument("Bessel order must be between 1 and 25".into()));
    }
    // θ_N(s) = Σ a_k s^k with a_k = (2N−k)! / (2^(N−k) k! (N−k)!)
    let ln_fact = |x: usize| -> f64 { (1..=x).map(|i| (i as f64).ln()).sum() };
    let mut coeffs_desc: Vec<f64> = Vec::with_capacity(n + 1);
    for k in (0..=n).rev() {
        let ln_a = ln_fact(2 * n - k) - (n - k) as f64 * 2f64.ln() - ln_fact(k) - ln_fact(n - k);
        coeffs_desc.push(ln_a.exp().round());
    }
    let mut p = crate::transforms::polynomial_roots(&coeffs_desc);
    // Newton polish on the exact polynomial (coefficients are exact integers up to N = 25)
    let eval = |z: Complex64| -> Complex64 { coeffs_desc.iter().fold(c(0.0, 0.0), |acc, &ci| acc * z + ci) };
    let deriv = |z: Complex64| -> Complex64 {
        let mut acc = c(0.0, 0.0);
        for (i, &ci) in coeffs_desc.iter().enumerate().take(n) {
            acc = acc * z + ci * (n - i) as f64;
        }
        acc
    };
    for r in p.iter_mut() {
        for _ in 0..20 {
            let d = deriv(*r);
            if d.norm() == 0.0 {
                break;
            }
            let step = eval(*r) / d;
            *r -= step;
            if step.norm() < 1e-17 * r.norm() {
                break;
            }
        }
    }
    // enforce exact conjugate symmetry: keep real roots and the upper half-plane roots, mirror the rest
    let mut sym: Vec<Complex64> = Vec::with_capacity(n);
    for r in &p {
        if r.im.abs() < 1e-10 * r.norm() {
            sym.push(c(r.re, 0.0));
        } else if r.im > 0.0 {
            sym.push(*r);
            sym.push(r.conj());
        }
    }
    if sym.len() == n {
        p = sym;
    }
    let a_last = coeffs_desc[n];
    let scale = 10f64.powf(-a_last.log10() / n as f64);
    for r in p.iter_mut() {
        *r *= scale;
    }
    Ok(Zpk { z: Vec::new(), p, k: 1.0 })
}

fn relative_degree(zpk: &Zpk) -> usize {
    zpk.p.len().saturating_sub(zpk.z.len())
}

pub fn lp2lp(zpk: &Zpk, wo: f64) -> Zpk {
    let degree = relative_degree(zpk);
    Zpk { z: zpk.z.iter().map(|z| z * wo).collect(), p: zpk.p.iter().map(|p| p * wo).collect(), k: zpk.k * wo.powi(degree as i32) }
}

pub fn lp2hp(zpk: &Zpk, wo: f64) -> Zpk {
    let degree = relative_degree(zpk);
    let mut z: Vec<Complex64> = zpk.z.iter().map(|z| c(wo, 0.0) / z).collect();
    let p: Vec<Complex64> = zpk.p.iter().map(|p| c(wo, 0.0) / p).collect();
    z.extend(std::iter::repeat_n(c(0.0, 0.0), degree));
    let k = zpk.k * (prod_neg(&zpk.z) / prod_neg(&zpk.p)).re;
    Zpk { z, p, k }
}

fn shift_pairs(v: &[Complex64], wo: f64) -> Vec<Complex64> {
    let wo2 = c(wo * wo, 0.0);
    let plus: Vec<Complex64> = v.iter().map(|x| x + (x * x - wo2).sqrt()).collect();
    let minus: Vec<Complex64> = v.iter().map(|x| x - (x * x - wo2).sqrt()).collect();
    let mut out = plus;
    out.extend(minus);
    out
}

pub fn lp2bp(zpk: &Zpk, wo: f64, bw: f64) -> Zpk {
    let degree = relative_degree(zpk);
    let z_lp: Vec<Complex64> = zpk.z.iter().map(|z| z * (bw / 2.0)).collect();
    let p_lp: Vec<Complex64> = zpk.p.iter().map(|p| p * (bw / 2.0)).collect();
    let mut z = shift_pairs(&z_lp, wo);
    let p = shift_pairs(&p_lp, wo);
    z.extend(std::iter::repeat_n(c(0.0, 0.0), degree));
    Zpk { z, p, k: zpk.k * bw.powi(degree as i32) }
}

pub fn lp2bs(zpk: &Zpk, wo: f64, bw: f64) -> Zpk {
    let degree = relative_degree(zpk);
    let z_hp: Vec<Complex64> = zpk.z.iter().map(|z| c(bw / 2.0, 0.0) / z).collect();
    let p_hp: Vec<Complex64> = zpk.p.iter().map(|p| c(bw / 2.0, 0.0) / p).collect();
    let mut z = shift_pairs(&z_hp, wo);
    let p = shift_pairs(&p_hp, wo);
    z.extend(std::iter::repeat_n(c(0.0, wo), degree));
    z.extend(std::iter::repeat_n(c(0.0, -wo), degree));
    let k = zpk.k * (prod_neg(&zpk.z) / prod_neg(&zpk.p)).re;
    Zpk { z, p, k }
}

/// Bilinear transform with sampling rate `fs` (SciPy `bilinear_zpk`).
pub fn bilinear(zpk: &Zpk, fs: f64) -> Zpk {
    let degree = relative_degree(zpk);
    let fs2 = c(2.0 * fs, 0.0);
    let mut z: Vec<Complex64> = zpk.z.iter().map(|z| (fs2 + z) / (fs2 - z)).collect();
    let p: Vec<Complex64> = zpk.p.iter().map(|p| (fs2 + p) / (fs2 - p)).collect();
    z.extend(std::iter::repeat_n(c(-1.0, 0.0), degree));
    let num = zpk.z.iter().fold(c(1.0, 0.0), |acc, z| acc * (fs2 - z));
    let den = zpk.p.iter().fold(c(1.0, 0.0), |acc, p| acc * (fs2 - p));
    Zpk { z, p, k: zpk.k * (num / den).re }
}

/// Split a list into conjugate pairs (positive-imaginary representative) and reals (SciPy `_cplxreal`).
fn cplxreal(v: &[Complex64]) -> DspResult<(Vec<Complex64>, Vec<f64>)> {
    if v.is_empty() {
        return Ok((Vec::new(), Vec::new()));
    }
    let tol = 100.0 * f64::EPSILON;
    let mut sorted = v.to_vec();
    sorted.sort_by(|a, b| a.re.by_value(&b.re).then(a.im.abs().by_value(&b.im.abs())));
    let mut reals = Vec::new();
    let mut complex = Vec::new();
    for x in &sorted {
        if x.im.abs() <= tol * x.norm() {
            reals.push(x.re);
        } else {
            complex.push(*x);
        }
    }
    if complex.is_empty() {
        return Ok((Vec::new(), reals));
    }
    let mut zp: Vec<Complex64> = complex.iter().filter(|x| x.im > 0.0).copied().collect();
    let mut zn: Vec<Complex64> = complex.iter().filter(|x| x.im < 0.0).copied().collect();
    if zp.len() != zn.len() {
        return Err(DspError::InvalidArgument("array contains complex value with no matching conjugate".into()));
    }
    let n = zp.len();
    let mut i = 0;
    while i < n {
        let mut j = i + 1;
        while j < n && (zp[j].re - zp[j - 1].re) <= tol * zp[j - 1].norm() {
            j += 1;
        }
        zp[i..j].sort_by(|a, b| a.im.abs().by_value(&b.im.abs()));
        zn[i..j].sort_by(|a, b| a.im.abs().by_value(&b.im.abs()));
        i = j;
    }
    for (a, b) in zp.iter().zip(zn.iter()) {
        if (a - b.conj()).norm() > tol * b.norm() {
            return Err(DspError::InvalidArgument("array contains complex value with no matching conjugate".into()));
        }
    }
    let zc: Vec<Complex64> = zp.iter().zip(zn.iter()).map(|(a, b)| (a + b.conj()) / 2.0).collect();
    Ok((zc, reals))
}

fn is_real(x: &Complex64) -> bool {
    x.im == 0.0
}

#[derive(Clone, Copy, PartialEq, Eq)]
enum Which {
    Real,
    Complex,
    Any,
}

/// SciPy `_nearest_real_complex_idx`.
fn nearest_idx(from: &[Complex64], to: Complex64, which: Which) -> usize {
    let mut order: Vec<usize> = (0..from.len()).collect();
    order.sort_by(|&a, &b| (from[a] - to).norm().by_value(&(from[b] - to).norm()));
    match which {
        Which::Any => order[0],
        Which::Real => *order.iter().find(|&&i| is_real(&from[i])).expect("no real value available"),
        Which::Complex => *order.iter().find(|&&i| !is_real(&from[i])).expect("no complex value available"),
    }
}

/// Second-order section from up to two zeros and two poles (SciPy `_single_zpksos`).
fn single_section(z: &[Complex64], p: &[Complex64]) -> [f64; 6] {
    fn poly(r: &[Complex64]) -> Vec<f64> {
        match r.len() {
            0 => vec![1.0],
            1 => vec![1.0, -r[0].re],
            _ => {
                if r[0].im != 0.0 || r[1].im != 0.0 {
                    // conjugate pair
                    vec![1.0, -2.0 * r[0].re, r[0].norm_sqr()]
                } else {
                    vec![1.0, -(r[0].re + r[1].re), r[0].re * r[1].re]
                }
            }
        }
    }
    let b = poly(z);
    let a = poly(p);
    let mut sos = [0.0; 6];
    for (i, v) in b.iter().enumerate() {
        sos[3 - b.len() + i] = *v;
    }
    for (i, v) in a.iter().enumerate() {
        sos[6 - a.len() + i] = *v;
    }
    sos
}

/// Convert zeros/poles/gain to second-order sections with SciPy's "nearest" pairing.
pub fn zpk2sos(zpk: &Zpk) -> DspResult<Sos> {
    if zpk.z.is_empty() && zpk.p.is_empty() {
        return Ok(Sos { sections: vec![[zpk.k, 0.0, 0.0, 1.0, 0.0, 0.0]] });
    }
    let mut p = zpk.p.clone();
    let mut z = zpk.z.clone();
    if z.len() > p.len() {
        p.extend(std::iter::repeat_n(c(0.0, 0.0), z.len() - p.len()));
    }
    if p.len() > z.len() {
        z.extend(std::iter::repeat_n(c(0.0, 0.0), p.len() - z.len()));
    }
    let n_sections = (p.len().max(z.len()) + 1) / 2;
    if p.len() % 2 == 1 {
        p.push(c(0.0, 0.0));
        z.push(c(0.0, 0.0));
    }
    let (zc, zr) = cplxreal(&z)?;
    let (pc, pr) = cplxreal(&p)?;
    let mut z: Vec<Complex64> = zc;
    z.extend(zr.iter().map(|r| c(*r, 0.0)));
    let mut p: Vec<Complex64> = pc;
    p.extend(pr.iter().map(|r| c(*r, 0.0)));

    let mut sos: Vec<[f64; 6]> = Vec::with_capacity(n_sections);
    for _ in 0..n_sections {
        // the pole closest to the unit circle
        let mut p1_idx = 0;
        let mut best = f64::INFINITY;
        for (i, pp) in p.iter().enumerate() {
            let d = (1.0 - pp.norm()).abs();
            if d < best {
                best = d;
                p1_idx = i;
            }
        }
        let p1 = p.remove(p1_idx);
        let n_real_p = p.iter().filter(|x| is_real(x)).count();
        let n_real_z = z.iter().filter(|x| is_real(x)).count();

        if is_real(&p1) && n_real_p == 0 {
            // last remaining real pole
            let z1_idx = nearest_idx(&z, p1, Which::Real);
            let z1 = z.remove(z1_idx);
            sos.push(single_section(&[z1, c(0.0, 0.0)], &[p1, c(0.0, 0.0)]));
        } else if p.len() + 1 == z.len() && !is_real(&p1) && n_real_p == 1 && n_real_z == 1 {
            // one real pole and one real zero left: must pair with a complex zero
            let z1_idx = nearest_idx(&z, p1, Which::Complex);
            let z1 = z.remove(z1_idx);
            sos.push(single_section(&[z1, z1.conj()], &[p1, p1.conj()]));
        } else {
            let p2 = if is_real(&p1) {
                let mut best_i = None;
                let mut best_d = f64::INFINITY;
                for (i, pp) in p.iter().enumerate() {
                    if is_real(pp) {
                        let d = (pp.norm() - p1.norm()).abs();
                        if d < best_d {
                            best_d = d;
                            best_i = Some(i);
                        }
                    }
                }
                let i = best_i.expect("a real pole must be available");
                p.remove(i)
            } else {
                p1.conj()
            };
            if !z.is_empty() {
                let z1_idx = nearest_idx(&z, p1, Which::Any);
                let z1 = z.remove(z1_idx);
                if !is_real(&z1) {
                    sos.push(single_section(&[z1, z1.conj()], &[p1, p2]));
                } else if !z.is_empty() {
                    let z2_idx = nearest_idx(&z, p1, Which::Real);
                    let z2 = z.remove(z2_idx);
                    sos.push(single_section(&[z1, z2], &[p1, p2]));
                } else {
                    sos.push(single_section(&[z1], &[p1, p2]));
                }
            } else {
                sos.push(single_section(&[], &[p1, p2]));
            }
        }
    }
    if !p.is_empty() || !z.is_empty() {
        return Err(DspError::InvalidArgument("zpk2sos: poles and zeros were not all consumed".into()));
    }
    sos.reverse();
    for v in sos[0].iter_mut().take(3) {
        *v *= zpk.k;
    }
    Ok(Sos { sections: sos })
}

/// Design a digital IIR filter as second-order sections (SciPy `iirfilter(..., fs=fs, output='sos')`).
///
/// `cutoffs_hz` holds one value for low/high-pass and two ascending values for band filters.
pub fn design(kind: FilterKind, design: IirDesign, order: usize, cutoffs_hz: &[f64], fs: f64) -> DspResult<Sos> {
    if order == 0 {
        return Err(DspError::InvalidArgument("filter order must be at least 1".into()));
    }
    if fs <= 0.0 {
        return Err(DspError::InvalidArgument("sampling rate must be positive".into()));
    }
    let expected = match kind {
        FilterKind::Lowpass | FilterKind::Highpass => 1,
        FilterKind::Bandpass | FilterKind::Bandstop => 2,
    };
    if cutoffs_hz.len() != expected {
        return Err(DspError::InvalidArgument(format!("{} needs {} cutoff frequency(ies), got {}", kind.as_str(), expected, cutoffs_hz.len())));
    }
    let nyq = fs / 2.0;
    for &f in cutoffs_hz {
        if !(f > 0.0 && f < nyq) {
            return Err(DspError::InvalidArgument(format!("cutoff {f} Hz must lie strictly between 0 and the Nyquist frequency {nyq} Hz")));
        }
    }
    if expected == 2 && cutoffs_hz[0] >= cutoffs_hz[1] {
        return Err(DspError::InvalidArgument("band edges must be ascending".into()));
    }
    let proto = match design {
        IirDesign::Butterworth => butter_prototype(order),
        IirDesign::Chebyshev1 { ripple_db } => cheby1_prototype(order, ripple_db),
        IirDesign::Chebyshev2 { stop_db } => cheby2_prototype(order, stop_db),
        IirDesign::Elliptic { ripple_db, stop_db } => ellip_prototype(order, ripple_db, stop_db)?,
        IirDesign::Bessel => bessel_prototype(order)?,
    };
    // Normalised to Nyquist, then pre-warped with the internal fs = 2.
    let warped: Vec<f64> = cutoffs_hz.iter().map(|f| 4.0 * (PI * (f / nyq) / 2.0).tan()).collect();
    let analog = match kind {
        FilterKind::Lowpass => lp2lp(&proto, warped[0]),
        FilterKind::Highpass => lp2hp(&proto, warped[0]),
        FilterKind::Bandpass => {
            let bw = warped[1] - warped[0];
            let wo = (warped[0] * warped[1]).sqrt();
            lp2bp(&proto, wo, bw)
        }
        FilterKind::Bandstop => {
            let bw = warped[1] - warped[0];
            let wo = (warped[0] * warped[1]).sqrt();
            lp2bs(&proto, wo, bw)
        }
    };
    let digital = bilinear(&analog, 2.0);
    zpk2sos(&digital)
}

/// Butterworth shortcut.
pub fn butter(order: usize, kind: FilterKind, cutoffs_hz: &[f64], fs: f64) -> DspResult<Sos> {
    design(kind, IirDesign::Butterworth, order, cutoffs_hz, fs)
}

/// The order of the final transfer function: band filters double the prototype order (rule GEN-004).
pub fn true_order(kind: FilterKind, order: usize, zero_phase: bool) -> usize {
    let base = match kind {
        FilterKind::Lowpass | FilterKind::Highpass => order,
        FilterKind::Bandpass | FilterKind::Bandstop => 2 * order,
    };
    if zero_phase { 2 * base } else { base }
}

/// Second-order IIR notch (SciPy `iirnotch(w0, Q, fs)`), returned as one section.
pub fn iirnotch(w0_hz: f64, q: f64, fs: f64) -> DspResult<Sos> {
    let nyq = fs / 2.0;
    if !(w0_hz > 0.0 && w0_hz < nyq) {
        return Err(DspError::InvalidArgument(format!("notch frequency {w0_hz} Hz must be between 0 and {nyq} Hz")));
    }
    if q <= 0.0 {
        return Err(DspError::InvalidArgument("notch quality factor must be positive".into()));
    }
    let w0 = w0_hz / nyq;
    let bw = w0 / q * PI;
    let w0 = w0 * PI;
    let gb = 1.0 / 2f64.sqrt();
    let beta = ((1.0 - gb * gb).sqrt() / gb) * (bw / 2.0).tan();
    let gain = 1.0 / (1.0 + beta);
    let b = [gain, -2.0 * gain * w0.cos(), gain];
    let a = [1.0, -2.0 * gain * w0.cos(), 2.0 * gain - 1.0];
    Ok(Sos { sections: vec![[b[0], b[1], b[2], a[0], a[1], a[2]]] })
}

/// Apply the cascade (direct form II transposed), starting from zero state.
pub fn sosfilt(sos: &Sos, x: &[f64]) -> Vec<f64> {
    let mut zi = vec![[0.0f64; 2]; sos.sections.len()];
    sosfilt_with_state(sos, x, &mut zi)
}

/// Apply the cascade with explicit state `zi` (updated in place, as SciPy `sosfilt(..., zi=)`).
pub fn sosfilt_with_state(sos: &Sos, x: &[f64], zi: &mut [[f64; 2]]) -> Vec<f64> {
    let mut y = Vec::with_capacity(x.len());
    for &xn in x {
        let mut cur = xn;
        for (s, state) in sos.sections.iter().zip(zi.iter_mut()) {
            let x_n = cur;
            cur = s[0] * x_n + state[0];
            state[0] = s[1] * x_n - s[4] * cur + state[1];
            state[1] = s[2] * x_n - s[5] * cur;
        }
        y.push(cur);
    }
    y
}

/// Initial conditions for a step response starting at steady state (SciPy `sosfilt_zi`).
pub fn sosfilt_zi(sos: &Sos) -> Vec<[f64; 2]> {
    let mut zi = Vec::with_capacity(sos.sections.len());
    let mut scale = 1.0;
    for s in &sos.sections {
        let (b0, b1, b2, a0, a1, a2) = (s[0], s[1], s[2], s[3], s[4], s[5]);
        let (b0, b1, b2, a1, a2) = (b0 / a0, b1 / a0, b2 / a0, a1 / a0, a2 / a0);
        let bb0 = b1 - a1 * b0;
        let bb1 = b2 - a2 * b0;
        let det = 1.0 + a1 + a2;
        let z0 = (bb0 + bb1) / det;
        let z1 = ((1.0 + a1) * bb1 - a2 * bb0) / det;
        zi.push([scale * z0, scale * z1]);
        scale *= (b0 + b1 + b2) / (1.0 + a1 + a2);
    }
    zi
}

/// Zero-phase forward–backward filtering with odd-symmetric padding (SciPy `sosfiltfilt`).
pub fn sosfiltfilt(sos: &Sos, x: &[f64]) -> DspResult<Vec<f64>> {
    let n_sections = sos.sections.len();
    let mut ntaps = 2 * n_sections + 1;
    let zeros_b2 = sos.sections.iter().filter(|s| s[2] == 0.0).count();
    let zeros_a2 = sos.sections.iter().filter(|s| s[5] == 0.0).count();
    ntaps -= zeros_b2.min(zeros_a2);
    let edge = ntaps * 3;
    if x.len() <= edge {
        return Err(DspError::TooShort { needed: edge, got: x.len() });
    }
    let ext = odd_ext(x, edge);
    let zi = sosfilt_zi(sos);
    let x0 = ext[0];
    let mut state: Vec<[f64; 2]> = zi.iter().map(|z| [z[0] * x0, z[1] * x0]).collect();
    let y = sosfilt_with_state(sos, &ext, &mut state);
    let y0 = *y.last().unwrap();
    let mut state: Vec<[f64; 2]> = zi.iter().map(|z| [z[0] * y0, z[1] * y0]).collect();
    let rev: Vec<f64> = y.iter().rev().copied().collect();
    let y2 = sosfilt_with_state(sos, &rev, &mut state);
    let mut out: Vec<f64> = y2.iter().rev().copied().collect();
    if edge > 0 {
        out = out[edge..out.len() - edge].to_vec();
    }
    Ok(out)
}

/// Odd extension used by `filtfilt` (SciPy `odd_ext`).
pub fn odd_ext(x: &[f64], n: usize) -> Vec<f64> {
    if n == 0 {
        return x.to_vec();
    }
    let len = x.len();
    let mut out = Vec::with_capacity(len + 2 * n);
    let left_end = x[0];
    for i in (1..=n).rev() {
        out.push(2.0 * left_end - x[i]);
    }
    out.extend_from_slice(x);
    let right_end = x[len - 1];
    for i in 1..=n {
        out.push(2.0 * right_end - x[len - 1 - i]);
    }
    out
}

/// Complex frequency response of the cascade at the given frequencies in Hz (SciPy `sosfreqz`).
pub fn sosfreqz(sos: &Sos, freqs_hz: &[f64], fs: f64) -> Vec<Complex64> {
    freqs_hz
        .iter()
        .map(|&f| {
            let w = 2.0 * PI * f / fs;
            let z1 = Complex64::new(0.0, -w).exp();
            let z2 = z1 * z1;
            sos.sections.iter().fold(c(1.0, 0.0), |acc, s| {
                let num = c(s[0], 0.0) + c(s[1], 0.0) * z1 + c(s[2], 0.0) * z2;
                let den = c(s[3], 0.0) + c(s[4], 0.0) * z1 + c(s[5], 0.0) * z2;
                acc * num / den
            })
        })
        .collect()
}

/// Magnitude response in dB.
pub fn magnitude_db(sos: &Sos, freqs_hz: &[f64], fs: f64) -> Vec<f64> {
    sosfreqz(sos, freqs_hz, fs).iter().map(|h| 20.0 * h.norm().max(1e-300).log10()).collect()
}

/// Impulse response of length `n`.
pub fn impulse_response(sos: &Sos, n: usize) -> Vec<f64> {
    let mut x = vec![0.0; n];
    if n > 0 {
        x[0] = 1.0;
    }
    sosfilt(sos, &x)
}

/// Step response of length `n`.
pub fn step_response(sos: &Sos, n: usize) -> Vec<f64> {
    sosfilt(sos, &vec![1.0; n])
}

/// Suggest a Butterworth order from passband/stopband edges and the allowed losses
/// (the `buttord` formula with pre-warped frequencies). Returns `None` when the request is impossible.
pub fn butter_order_suggestion(wp_hz: f64, ws_hz: f64, gpass_db: f64, gstop_db: f64, fs: f64) -> Option<usize> {
    let nyq = fs / 2.0;
    if !(wp_hz > 0.0 && ws_hz > 0.0 && wp_hz < nyq && ws_hz < nyq && (wp_hz - ws_hz).abs() > 0.0) {
        return None;
    }
    let warp = |f: f64| (PI * f / nyq / 2.0).tan();
    let (wp, ws) = (warp(wp_hz), warp(ws_hz));
    let nat = if ws > wp { ws / wp } else { wp / ws };
    let gpass = 10f64.powf(0.1 * gpass_db) - 1.0;
    let gstop = 10f64.powf(0.1 * gstop_db) - 1.0;
    if gpass <= 0.0 || gstop <= 0.0 || nat <= 1.0 {
        return None;
    }
    let n = ((gstop / gpass).log10() / (2.0 * nat.log10())).ceil();
    Some(n.max(1.0) as usize)
}

#[cfg(test)]
mod tests {
    use super::*;

    fn sorted_c(mut v: Vec<Complex64>) -> Vec<Complex64> {
        v.sort_by(|a, b| (a.re, a.im).partial_cmp(&(b.re, b.im)).unwrap());
        v
    }

    #[test]
    fn elliptic_prototype_matches_scipy() {
        let zpk = ellip_prototype(4, 1.0, 40.0).unwrap();
        let z = sorted_c(zpk.z.clone());
        let p = sorted_c(zpk.p.clone());
        let ez = [(0.0, -3.5252874329960013), (0.0, -1.6095504012251538), (0.0, 1.6095504012251538), (0.0, 3.5252874329960013)];
        let ep = [
            (-0.3642905958734215, -0.4786027676406498),
            (-0.3642905958734215, 0.4786027676406498),
            (-0.10528126462117136, -0.9937108112087721),
            (-0.10528126462117136, 0.9937108112087721),
        ];
        for (got, want) in z.iter().zip(ez) {
            assert!((got.re - want.0).abs() < 1e-9 && (got.im - want.1).abs() < 1e-9, "zero {got} vs {want:?}");
        }
        for (got, want) in p.iter().zip(ep) {
            assert!((got.re - want.0).abs() < 1e-9 && (got.im - want.1).abs() < 1e-9, "pole {got} vs {want:?}");
        }
        assert!((zpk.k - 0.010000000000000005).abs() < 1e-9, "k {}", zpk.k);
        let zpk5 = ellip_prototype(5, 1.0, 40.0).unwrap();
        assert_eq!(zpk5.p.len(), 5);
        assert_eq!(zpk5.z.len(), 4);
        let real_pole = zpk5.p.iter().find(|v| v.im == 0.0).unwrap();
        assert!((real_pole.re + 0.38534434027560877).abs() < 1e-9, "{real_pole}");
        assert!((zpk5.k - 0.046972299357506825).abs() < 1e-9);
        // full digital design equals scipy.signal.ellip(4, 1, 40, 30, fs=250, output='sos')
        let sos = design(FilterKind::Lowpass, IirDesign::Elliptic { ripple_db: 1.0, stop_db: 40.0 }, 4, &[30.0], 250.0).unwrap();
        let expect = [
            [0.02485434894567972, 0.01598669316104778, 0.02485434894567973, 1.0, -1.4024774274834768, 0.5711108825762516],
            [1.0, -0.8447315704140443, 1.0, 1.0, -1.3605452495253527, 0.8655251230758367],
        ];
        for (s, e) in sos.sections.iter().zip(expect) {
            for i in 0..6 {
                assert!((s[i] - e[i]).abs() < 1e-8, "{:?} vs {:?}", s, e);
            }
        }
    }

    #[test]
    fn bessel_prototype_matches_scipy() {
        let zpk = bessel_prototype(4).unwrap();
        let p = sorted_c(zpk.p.clone());
        let ep = [
            (-0.9047587967882447, -0.27091873300387453),
            (-0.9047587967882447, 0.27091873300387453),
            (-0.6572111716718827, -0.830161435004873),
            (-0.6572111716718827, 0.830161435004873),
        ];
        for (got, want) in p.iter().zip(ep) {
            assert!((got.re - want.0).abs() < 1e-10 && (got.im - want.1).abs() < 1e-10, "pole {got} vs {want:?}");
        }
        let zpk8 = bessel_prototype(8).unwrap();
        let p8 = sorted_c(zpk8.p.clone());
        assert!((p8[0].re + 0.909683154665291).abs() < 1e-9 && (p8[0].im + 0.1412437976671423).abs() < 1e-9, "{}", p8[0]);
        assert!((p8[6].re + 0.4621740412532124).abs() < 1e-9 && (p8[6].im + 1.0343886811269012).abs() < 1e-9, "{}", p8[6]);
        let sos = design(FilterKind::Lowpass, IirDesign::Bessel, 4, &[20.0], 250.0).unwrap();
        let expect = [
            [0.00202125235222579, 0.00404250470445158, 0.00202125235222579, 1.0, -1.2356463302901728, 0.39004511445940004],
            [1.0, 2.0, 1.0, 1.0, -1.3123106943742646, 0.5217685460641237],
        ];
        for (s, e) in sos.sections.iter().zip(expect) {
            for i in 0..6 {
                assert!((s[i] - e[i]).abs() < 1e-9, "{:?} vs {:?}", s, e);
            }
        }
        assert!((sos.dc_gain() - 1.0).abs() < 1e-9);
    }

    #[test]
    fn elliptic_functions() {
        assert!((ellipk(0.0) - PI / 2.0).abs() < 1e-15);
        assert!((ellipk(0.5) - 1.8540746773013719).abs() < 1e-14);
        let (sn, cn, dn) = ellipj(0.7, 0.3);
        // scipy.special.ellipj(0.7, 0.3)
        assert!(
            (sn - 0.6323047763108646).abs() < 1e-12 && (cn - 0.7747197363269297).abs() < 1e-12 && (dn - 0.9381136396814302).abs() < 1e-12,
            "{sn} {cn} {dn}"
        );
    }

    #[test]
    fn butterworth_lowpass_dc_gain_is_one() {
        let sos = butter(4, FilterKind::Lowpass, &[40.0], 360.0).unwrap();
        assert_eq!(sos.n_sections(), 2);
        assert!((sos.dc_gain() - 1.0).abs() < 1e-12);
        let h = magnitude_db(&sos, &[40.0], 360.0);
        assert!((h[0] + 3.0103).abs() < 0.01, "cutoff attenuation {}", h[0]);
    }

    #[test]
    fn butterworth_bandpass_shape() {
        let sos = butter(4, FilterKind::Bandpass, &[0.5, 40.0], 360.0).unwrap();
        assert_eq!(sos.n_sections(), 4);
        let h = magnitude_db(&sos, &[0.5, 10.0, 40.0, 0.01, 170.0], 360.0);
        assert!((h[0] + 3.01).abs() < 0.05);
        assert!(h[1].abs() < 0.01);
        assert!((h[2] + 3.01).abs() < 0.05);
        assert!(h[3] < -40.0);
        assert!(h[4] < -40.0);
    }

    #[test]
    fn chebyshev_designs_run() {
        let s1 = design(FilterKind::Lowpass, IirDesign::Chebyshev1 { ripple_db: 1.0 }, 5, &[30.0], 250.0).unwrap();
        assert_eq!(s1.n_sections(), 3);
        let s2 = design(FilterKind::Highpass, IirDesign::Chebyshev2 { stop_db: 40.0 }, 4, &[1.0], 250.0).unwrap();
        assert_eq!(s2.n_sections(), 2);
        let h = magnitude_db(&s2, &[0.1, 50.0], 250.0);
        assert!(h[0] < -39.0);
        assert!(h[1].abs() < 0.5);
    }

    #[test]
    fn filtfilt_preserves_a_slow_sine() {
        let fs = 250.0;
        let x: Vec<f64> = (0..2500).map(|i| (2.0 * PI * 1.0 * i as f64 / fs).sin()).collect();
        let sos = butter(4, FilterKind::Lowpass, &[20.0], fs).unwrap();
        let y = sosfiltfilt(&sos, &x).unwrap();
        let err = x.iter().zip(&y).map(|(a, b)| (a - b).abs()).fold(0.0, f64::max);
        assert!(err < 1e-2, "max error {err}");
        let interior = x[200..2300].iter().zip(&y[200..2300]).map(|(a, b)| (a - b).abs()).fold(0.0, f64::max);
        assert!(interior < 1e-6, "interior error {interior}");
    }

    #[test]
    fn rejects_cutoff_at_or_above_nyquist() {
        assert!(butter(2, FilterKind::Lowpass, &[125.0], 250.0).is_err());
        assert!(butter(2, FilterKind::Lowpass, &[130.0], 250.0).is_err());
    }

    #[test]
    fn notch_attenuates_mains() {
        let sos = iirnotch(50.0, 30.0, 500.0).unwrap();
        let h = magnitude_db(&sos, &[50.0, 10.0, 100.0], 500.0);
        assert!(h[0] < -40.0);
        assert!(h[1].abs() < 0.5);
        assert!(h[2].abs() < 0.5);
    }

    #[test]
    fn order_suggestion() {
        assert_eq!(butter_order_suggestion(40.0, 60.0, 3.0, 40.0, 360.0), Some(10));
    }
}
