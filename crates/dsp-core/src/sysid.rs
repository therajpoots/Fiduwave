//! Parametric modelling, linear-prediction conversions and extra filter designs (MATLAB
//! `aryule`/`arburg`/`arcov`/`armcov`, `ac2poly`/`poly2ac`/`ac2rc`/`rc2ac`/`poly2rc`/`rc2poly`/
//! `rc2is`/`is2rc`/`rc2lar`/`lar2rc`/`schurrc`/`rlevinson`, `prony`, `stmcb`, `invfreqz`,
//! `invfreqs`, `yulewalk`, `fir2`, `buttord`/`cheb1ord`/`cheb2ord`/`ellipord`, `firpmord`,
//! `gaussdesign`, `rcosdesign`, `intfilt`, `firhalfband`, `iirpeak`).

use crate::fir::{Window, window_symmetric};
use crate::iir::{FilterKind, ellipk, ellipkm1};
use crate::linalg::{Mat, levinson, lstsq};
use crate::spectral::{irfft, rfft};
use crate::transforms::{convolve, polynomial_roots};
use crate::{Complex64, DspError, DspResult};
use std::f64::consts::PI;

// ---------------------------------------------------------------------------------------------
// autoregressive model fits

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum ArMethod {
    YuleWalker,
    Burg,
    Covariance,
    ModifiedCovariance,
}

impl ArMethod {
    pub fn parse(s: &str) -> Option<ArMethod> {
        match s.trim().to_ascii_lowercase().as_str() {
            "yule_walker" | "yulewalker" | "aryule" | "yule" => Some(ArMethod::YuleWalker),
            "burg" | "arburg" => Some(ArMethod::Burg),
            "covariance" | "cov" | "arcov" => Some(ArMethod::Covariance),
            "modified_covariance" | "mcov" | "armcov" => Some(ArMethod::ModifiedCovariance),
            _ => None,
        }
    }
}

/// Biased autocorrelation r[0..=lag].
pub fn autocorr_biased(x: &[f64], max_lag: usize) -> Vec<f64> {
    let n = x.len();
    (0..=max_lag).map(|k| if k >= n { 0.0 } else { x.iter().zip(&x[k..]).map(|(a, b)| a * b).sum::<f64>() / n as f64 }).collect()
}

/// Covariance-method AR fit (least squares on the forward prediction error) and the modified
/// covariance method (forward and backward errors together). Returns (a with a[0] = 1, variance).
pub fn ar_covariance(x: &[f64], order: usize, modified: bool) -> DspResult<(Vec<f64>, f64)> {
    let n = x.len();
    if order == 0 || n <= 2 * order + 1 {
        return Err(DspError::TooShort { needed: 2 * order + 2, got: n });
    }
    let rows_f = n - order;
    let rows = if modified { 2 * rows_f } else { rows_f };
    let mut m = Mat::zeros(rows, order);
    let mut rhs = vec![0.0; rows];
    for t in order..n {
        let r = t - order;
        for i in 0..order {
            m.set(r, i, x[t - 1 - i]);
        }
        rhs[r] = -x[t];
        if modified {
            // backward prediction: x[t-order] from x[t-order+1..=t]
            let rb = rows_f + r;
            for i in 0..order {
                m.set(rb, i, x[t - order + 1 + i]);
            }
            rhs[rb] = -x[t - order];
        }
    }
    let coef = lstsq(&m, &rhs)?;
    let mut a = Vec::with_capacity(order + 1);
    a.push(1.0);
    a.extend_from_slice(&coef);
    // residual variance
    let mut err = 0.0;
    for t in order..n {
        let pred: f64 = (0..order).map(|i| a[i + 1] * x[t - 1 - i]).sum();
        err += (x[t] + pred).powi(2);
    }
    Ok((a, err / rows_f as f64))
}

/// AR model by the chosen method: (a, variance). Yule–Walker and Burg use the existing `psd` code.
pub fn ar_fit(x: &[f64], order: usize, method: ArMethod) -> DspResult<(Vec<f64>, f64)> {
    match method {
        ArMethod::YuleWalker => crate::psd::yule_walker(x, order),
        ArMethod::Burg => crate::psd::burg(x, order),
        ArMethod::Covariance => ar_covariance(x, order, false),
        ArMethod::ModifiedCovariance => ar_covariance(x, order, true),
    }
}

// ---------------------------------------------------------------------------------------------
// linear-prediction conversions

/// Prediction polynomial and final error from an autocorrelation sequence (`ac2poly`).
pub fn ac2poly(r: &[f64]) -> DspResult<(Vec<f64>, f64)> {
    let (a, e, _) = levinson(r, r.len() - 1)?;
    Ok((a, e))
}

/// Reflection coefficients from an autocorrelation sequence (`ac2rc`).
pub fn ac2rc(r: &[f64]) -> DspResult<(Vec<f64>, f64)> {
    let (_, _, k) = levinson(r, r.len() - 1)?;
    Ok((k, r[0]))
}

/// Reflection coefficients from a prediction polynomial by the step-down recursion (`poly2rc`).
pub fn poly2rc(a: &[f64]) -> DspResult<Vec<f64>> {
    if a.is_empty() || a[0] == 0.0 {
        return Err(DspError::InvalidArgument("a[0] must be nonzero".into()));
    }
    let mut cur: Vec<f64> = a.iter().map(|v| v / a[0]).collect();
    let p = cur.len() - 1;
    let mut k = vec![0.0; p];
    for m in (1..=p).rev() {
        let km = cur[m];
        k[m - 1] = km;
        if (1.0 - km * km).abs() < 1e-14 {
            return Err(DspError::InvalidArgument("reflection coefficient of magnitude 1: the polynomial has a root on the unit circle".into()));
        }
        let prev: Vec<f64> = (0..m).map(|i| (cur[i] - km * cur[m - i]) / (1.0 - km * km)).collect();
        cur = prev;
    }
    Ok(k)
}

/// Prediction polynomial from reflection coefficients by the step-up recursion (`rc2poly`).
pub fn rc2poly(k: &[f64]) -> Vec<f64> {
    let mut a = vec![1.0];
    for (m, &km) in k.iter().enumerate() {
        let mut next = vec![0.0; m + 2];
        next[0] = 1.0;
        for i in 1..=m {
            next[i] = a[i] + km * a[m + 1 - i];
        }
        next[m + 1] = km;
        a = next;
    }
    a
}

/// Autocorrelation sequence from a prediction polynomial and the final prediction error
/// (`poly2ac`, via reverse Levinson `rlevinson`).
pub fn poly2ac(a: &[f64], efinal: f64) -> DspResult<Vec<f64>> {
    let k = poly2rc(a)?;
    let p = k.len();
    // r0 from the error: e_p = r0 Π (1 - k_i²)
    let prod: f64 = k.iter().map(|v| 1.0 - v * v).product();
    let r0 = efinal / prod.max(1e-300);
    let mut r = vec![0.0; p + 1];
    r[0] = r0;
    // forward Levinson with the known reflection coefficients to generate r[m]
    let mut acur = vec![1.0];
    let mut e = r0;
    for m in 1..=p {
        // r[m] = -(k_m e_{m-1} + Σ_{i=1}^{m-1} a^{(m-1)}_i r[m-i])
        let s: f64 = (1..m).map(|i| acur[i] * r[m - i]).sum();
        r[m] = -(k[m - 1] * e + s);
        let mut next = vec![0.0; m + 1];
        next[0] = 1.0;
        for i in 1..m {
            next[i] = acur[i] + k[m - 1] * acur[m - i];
        }
        next[m] = k[m - 1];
        acur = next;
        e *= 1.0 - k[m - 1] * k[m - 1];
    }
    Ok(r)
}

/// Autocorrelation from reflection coefficients and r0 (`rc2ac`).
pub fn rc2ac(k: &[f64], r0: f64) -> DspResult<Vec<f64>> {
    let a = rc2poly(k);
    let prod: f64 = k.iter().map(|v| 1.0 - v * v).product();
    poly2ac(&a, r0 * prod)
}

pub fn rc2is(k: &[f64]) -> Vec<f64> {
    k.iter().map(|v| 2.0 / PI * v.clamp(-1.0, 1.0).asin()).collect()
}

pub fn is2rc(is: &[f64]) -> Vec<f64> {
    is.iter().map(|v| (PI / 2.0 * v).sin()).collect()
}

pub fn rc2lar(k: &[f64]) -> Vec<f64> {
    k.iter().map(|v| ((1.0 + v) / (1.0 - v)).ln()).collect()
}

pub fn lar2rc(g: &[f64]) -> Vec<f64> {
    g.iter().map(|v| (v / 2.0).tanh()).collect()
}

/// Reflection coefficients by the Schur algorithm (`schurrc`), with the prediction error.
pub fn schurrc(r: &[f64]) -> DspResult<(Vec<f64>, f64)> {
    let p = r.len().saturating_sub(1);
    if p == 0 || r[0] <= 0.0 {
        return Err(DspError::InvalidArgument("the autocorrelation needs r[0] > 0 and at least two lags".into()));
    }
    // generators: g = [r1 .. rp], h = [r0 .. r(p-1)]
    let mut g: Vec<f64> = r[1..].to_vec();
    let mut h: Vec<f64> = r[..p].to_vec();
    let mut k = Vec::with_capacity(p);
    for _ in 0..p {
        let km = -g[0] / h[0];
        k.push(km);
        let new_g: Vec<f64> = (0..g.len().saturating_sub(1)).map(|i| g[i + 1] + km * h[i + 1]).collect();
        let new_h: Vec<f64> = (0..g.len()).map(|i| h[i] + km * g[i]).collect();
        g = new_g;
        h = new_h;
        if g.is_empty() {
            break;
        }
    }
    Ok((k, h[0]))
}

// ---------------------------------------------------------------------------------------------
// system identification from impulse and frequency responses

/// Prony's method: a transfer function with `nb` numerator and `na` denominator coefficients
/// matching the first samples of an impulse response exactly (least squares beyond).
pub fn prony(h: &[f64], nb: usize, na: usize) -> DspResult<(Vec<f64>, Vec<f64>)> {
    let n = h.len();
    if n < nb + na + 2 {
        return Err(DspError::TooShort { needed: nb + na + 2, got: n });
    }
    // denominator from rows nb+1..n: Σ_{i=1}^{na} a_i h[t-i] = -h[t]
    let rows = n - nb - 1;
    let mut m = Mat::zeros(rows, na);
    let mut rhs = vec![0.0; rows];
    for (r, t) in (nb + 1..n).enumerate() {
        for i in 0..na {
            m.set(r, i, if t >= i + 1 { h[t - 1 - i] } else { 0.0 });
        }
        rhs[r] = -h[t];
    }
    let coef = if na > 0 { lstsq(&m, &rhs)? } else { Vec::new() };
    let mut a = vec![1.0];
    a.extend(coef);
    let full = convolve(&h[..=nb.min(n - 1)], &a);
    let b: Vec<f64> = full.iter().take(nb + 1).copied().collect();
    Ok((b, a))
}

/// Steiglitz–McBride iteration refining a Prony fit of an impulse (or input/output) response.
pub fn stmcb(h: &[f64], nb: usize, na: usize, iterations: usize) -> DspResult<(Vec<f64>, Vec<f64>)> {
    let (mut b, mut a) = prony(h, nb, na)?;
    let n = h.len();
    let mut impulse = vec![0.0; n];
    impulse[0] = 1.0;
    for _ in 0..iterations {
        // prefilter the output and the impulse by 1/A(z)
        let hf = crate::transforms::lfilter_ba(&[1.0], &a, h);
        let uf = crate::transforms::lfilter_ba(&[1.0], &a, &impulse);
        // least squares: hf[t] ≈ Σ b_j uf[t-j] - Σ a_i hf[t-i]
        let rows = n;
        let mut m = Mat::zeros(rows, nb + 1 + na);
        let mut rhs = vec![0.0; rows];
        for t in 0..n {
            for j in 0..=nb {
                m.set(t, j, if t >= j { uf[t - j] } else { 0.0 });
            }
            for i in 1..=na {
                m.set(t, nb + i, if t >= i { -hf[t - i] } else { 0.0 });
            }
            rhs[t] = hf[t];
        }
        let coef = lstsq(&m, &rhs)?;
        b = coef[..=nb].to_vec();
        a = std::iter::once(1.0).chain(coef[nb + 1..].iter().copied()).collect();
        if !a.iter().all(|v| v.is_finite()) {
            return Err(DspError::InvalidArgument("Steiglitz–McBride diverged".into()));
        }
    }
    Ok((b, a))
}

/// Least-squares fit of a discrete transfer function to a complex frequency response (Levi's
/// linearisation, with `iterations` of Sanathanan–Koerner reweighting; MATLAB `invfreqz`).
pub fn invfreqz(h: &[Complex64], w_rad: &[f64], nb: usize, na: usize, iterations: usize) -> DspResult<(Vec<f64>, Vec<f64>)> {
    if h.len() != w_rad.len() || h.len() < nb + na + 1 {
        return Err(DspError::InvalidArgument("invfreqz needs at least nb + na + 1 response points".into()));
    }
    let n = h.len();
    let mut a_prev: Vec<f64> = vec![1.0];
    let mut result = (vec![0.0; nb + 1], vec![1.0; 1]);
    for _ in 0..=iterations {
        // unknowns: b_0..b_nb, a_1..a_na; equations (real and imaginary): B(w) - H(w)(A(w) - 1) = H(w)
        let mut m = Mat::zeros(2 * n, nb + 1 + na);
        let mut rhs = vec![0.0; 2 * n];
        for (i, (&hw, &w)) in h.iter().zip(w_rad).enumerate() {
            let weight = if a_prev.len() > 1 { 1.0 / eval_poly_z(&a_prev, w).norm().max(1e-9) } else { 1.0 };
            for j in 0..=nb {
                let z = Complex64::from_polar(1.0, -(j as f64) * w) * weight;
                m.set(i, j, z.re);
                m.set(n + i, j, z.im);
            }
            for k in 1..=na {
                let z = -hw * Complex64::from_polar(1.0, -(k as f64) * w) * weight;
                m.set(i, nb + k, z.re);
                m.set(n + i, nb + k, z.im);
            }
            let target = hw * weight;
            rhs[i] = target.re;
            rhs[n + i] = target.im;
        }
        let coef = lstsq(&m, &rhs)?;
        let b = coef[..=nb].to_vec();
        let a: Vec<f64> = std::iter::once(1.0).chain(coef[nb + 1..].iter().copied()).collect();
        a_prev = a.clone();
        result = (b, a);
    }
    Ok(result)
}

fn eval_poly_z(a: &[f64], w: f64) -> Complex64 {
    a.iter().enumerate().map(|(k, &c)| c * Complex64::from_polar(1.0, -(k as f64) * w)).sum()
}

/// Least-squares fit of an analog transfer function (coefficients in descending powers of s) to
/// a complex frequency response at angular frequencies `w` (MATLAB `invfreqs`).
pub fn invfreqs(h: &[Complex64], w: &[f64], nb: usize, na: usize) -> DspResult<(Vec<f64>, Vec<f64>)> {
    if h.len() != w.len() || h.len() < nb + na + 1 {
        return Err(DspError::InvalidArgument("invfreqs needs at least nb + na + 1 response points".into()));
    }
    let n = h.len();
    // unknowns b_0..b_nb (powers s^nb..s^0) and a_1..a_na (a_0 = 1 for s^na): B(s) - H (A(s) - s^na) = H s^na
    let mut m = Mat::zeros(2 * n, nb + 1 + na);
    let mut rhs = vec![0.0; 2 * n];
    let scale = w.iter().copied().fold(0.0f64, f64::max).max(1e-12);
    for (i, (&hw, &wi)) in h.iter().zip(w).enumerate() {
        let s = Complex64::new(0.0, wi / scale);
        for j in 0..=nb {
            let z = s.powu((nb - j) as u32);
            m.set(i, j, z.re);
            m.set(n + i, j, z.im);
        }
        for k in 1..=na {
            let z = -hw * s.powu((na - k) as u32);
            m.set(i, nb + k, z.re);
            m.set(n + i, nb + k, z.im);
        }
        let target = hw * s.powu(na as u32);
        rhs[i] = target.re;
        rhs[n + i] = target.im;
    }
    let coef = lstsq(&m, &rhs)?;
    // undo the frequency scaling: coefficient of s^k was fitted for (s/scale)^k
    let b: Vec<f64> = (0..=nb).map(|j| coef[j] / scale.powi((nb - j) as i32)).collect();
    let a: Vec<f64> = (0..=na).map(|k| if k == 0 { 1.0 } else { coef[nb + k] } / scale.powi((na - k) as i32)).collect();
    Ok((b, a))
}

/// Recursive filter fit to a desired magnitude response given on a normalised frequency grid
/// `f` (0–1, 1 = Nyquist) with magnitudes `m` (MATLAB `yulewalk`): denominator by the modified
/// Yule–Walker equations, numerator from the minimum-phase impulse response.
pub fn yulewalk(order: usize, f: &[f64], m: &[f64]) -> DspResult<(Vec<f64>, Vec<f64>)> {
    if f.len() != m.len() || f.len() < 2 || order == 0 {
        return Err(DspError::InvalidArgument("yulewalk needs matching f and m vectors and order ≥ 1".into()));
    }
    let npt = 512usize;
    // desired magnitude on a uniform grid
    let grid: Vec<f64> = (0..=npt).map(|i| i as f64 / npt as f64).collect();
    let mag: Vec<f64> = grid.iter().map(|g| interp_desired(f, m, *g)).collect();
    // autocorrelation of the desired PSD (|H|²) and the Levinson denominator
    let psd: Vec<Complex64> = mag.iter().map(|v| Complex64::new(v * v, 0.0)).collect();
    let r = irfft(&psd, 2 * npt);
    let (a, _, _) = levinson(&r[..=order], order)?;
    // minimum-phase impulse response of the desired magnitude via the real cepstrum
    let full_mag: Vec<f64> = {
        let mut v = mag.clone();
        for i in (1..npt).rev() {
            v.push(mag[i]);
        }
        v
    };
    let cep = real_cepstrum_from_magnitude(&full_mag);
    let n = cep.len();
    let mut fold = vec![0.0; n];
    fold[0] = cep[0];
    for i in 1..n / 2 {
        fold[i] = 2.0 * cep[i];
    }
    fold[n / 2] = cep[n / 2];
    let spec_fold = rfft(&fold);
    let hmin: Vec<Complex64> = spec_fold.iter().map(|c| c.exp()).collect();
    // numerator by least squares in the frequency domain with the denominator fixed:
    // B(w) ≈ H_min(w) · A(w) on the design grid (real and imaginary parts stacked)
    let nf = hmin.len();
    let mut m = Mat::zeros(2 * nf, order + 1);
    let mut rhs = vec![0.0; 2 * nf];
    for (i, hm) in hmin.iter().enumerate() {
        let w = PI * i as f64 / (nf as f64 - 1.0);
        let aw: Complex64 = a.iter().enumerate().map(|(k, &c)| c * Complex64::from_polar(1.0, -(k as f64) * w)).sum();
        let target = hm * aw;
        for k in 0..=order {
            let e = Complex64::from_polar(1.0, -(k as f64) * w);
            m.set(i, k, e.re);
            m.set(nf + i, k, e.im);
        }
        rhs[i] = target.re;
        rhs[nf + i] = target.im;
    }
    let b = lstsq(&m, &rhs)?;
    Ok((b, a))
}

/// Real cepstrum of a magnitude response given on the full FFT grid (length n).
fn real_cepstrum_from_magnitude(mag: &[f64]) -> Vec<f64> {
    let n = mag.len();
    let half = n / 2;
    // a -60 dB floor keeps the cepstrum well conditioned where the desired magnitude is zero
    let logm: Vec<Complex64> = (0..=half).map(|i| Complex64::new(mag[i].max(1e-3).ln(), 0.0)).collect();
    irfft(&logm, n)
}

// ---------------------------------------------------------------------------------------------
// FIR designs

/// Piecewise-linear interpolation of a desired response given at breakpoints `f` (sorted 0–1).
fn interp_desired(f: &[f64], m: &[f64], g: f64) -> f64 {
    if g <= f[0] {
        return m[0];
    }
    for i in 1..f.len() {
        if g <= f[i] {
            let span = f[i] - f[i - 1];
            if span <= 0.0 {
                return m[i];
            }
            let t = (g - f[i - 1]) / span;
            return m[i - 1] + t * (m[i] - m[i - 1]);
        }
    }
    m[m.len() - 1]
}

/// Frequency-sampling FIR design (`fir2`): `f` normalised 0–1, `m` desired magnitudes, Hamming window.
pub fn fir2(numtaps: usize, f: &[f64], m: &[f64], window: Window) -> DspResult<Vec<f64>> {
    if numtaps < 2 || f.len() != m.len() || f.len() < 2 {
        return Err(DspError::InvalidArgument("fir2 needs numtaps ≥ 2 and matching f/m with at least two points".into()));
    }
    let npt = 512usize.max(numtaps.next_power_of_two());
    let grid: Vec<f64> = (0..=npt).map(|i| i as f64 / npt as f64).collect();
    let mag: Vec<f64> = grid.iter().map(|g| interp_desired(f, m, *g)).collect();
    // linear phase: delay of (numtaps-1)/2
    let delay = (numtaps as f64 - 1.0) / 2.0;
    let spec: Vec<Complex64> = mag.iter().enumerate().map(|(i, v)| Complex64::from_polar(*v, -PI * delay * i as f64 / npt as f64)).collect();
    let h = irfft(&spec, 2 * npt);
    let w = window_symmetric(window, numtaps);
    Ok((0..numtaps).map(|i| h[i] * w[i]).collect())
}

/// Kaiser's estimate of the equiripple order for a transition of `width_hz` and ripples
/// (`firpmord`-style): (numtaps, weights) with weights = 1/δ for each band.
pub fn firpmord(width_hz: f64, delta_pass: f64, delta_stop: f64, fs: f64) -> usize {
    let df = width_hz / fs;
    let n = (-10.0 * (delta_pass * delta_stop).log10() - 13.0) / (14.6 * df);
    (n.ceil().max(3.0) as usize) | 1
}

/// Gaussian pulse-shaping FIR (`gaussdesign`): bandwidth–symbol-time product `bt`, `span`
/// symbols, `sps` samples per symbol; coefficients sum to one.
pub fn gaussdesign(bt: f64, span: usize, sps: usize) -> DspResult<Vec<f64>> {
    if bt <= 0.0 || span == 0 || sps == 0 {
        return Err(DspError::InvalidArgument("gaussdesign needs bt > 0, span ≥ 1, sps ≥ 1".into()));
    }
    let n = span * sps + 1;
    let sigma = (2f64.ln()).sqrt() / (2.0 * PI * bt);
    let mid = (n as f64 - 1.0) / 2.0;
    let mut h: Vec<f64> = (0..n)
        .map(|i| {
            let t = (i as f64 - mid) / sps as f64;
            (-t * t / (2.0 * sigma * sigma)).exp()
        })
        .collect();
    let s: f64 = h.iter().sum();
    h.iter_mut().for_each(|v| *v /= s);
    Ok(h)
}

/// Raised-cosine (`normal`) or root-raised-cosine (`sqrt`) pulse (`rcosdesign`), unit energy.
pub fn rcosdesign(beta: f64, span: usize, sps: usize, sqrt_shape: bool) -> DspResult<Vec<f64>> {
    if !(0.0..=1.0).contains(&beta) || span == 0 || sps == 0 {
        return Err(DspError::InvalidArgument("rcosdesign needs 0 ≤ beta ≤ 1, span ≥ 1, sps ≥ 1".into()));
    }
    let n = span * sps + 1;
    let mid = (n as f64 - 1.0) / 2.0;
    let mut h = vec![0.0; n];
    for (i, v) in h.iter_mut().enumerate() {
        let t = (i as f64 - mid) / sps as f64; // in symbol periods
        *v = if sqrt_shape {
            if t.abs() < 1e-9 {
                1.0 - beta + 4.0 * beta / PI
            } else if beta > 0.0 && (t.abs() - 1.0 / (4.0 * beta)).abs() < 1e-9 {
                beta / 2f64.sqrt() * ((1.0 + 2.0 / PI) * (PI / (4.0 * beta)).sin() + (1.0 - 2.0 / PI) * (PI / (4.0 * beta)).cos())
            } else {
                let num = (PI * t * (1.0 - beta)).sin() + 4.0 * beta * t * (PI * t * (1.0 + beta)).cos();
                let den = PI * t * (1.0 - (4.0 * beta * t).powi(2));
                num / den
            }
        } else if beta > 0.0 && (t.abs() - 1.0 / (2.0 * beta)).abs() < 1e-9 {
            PI / 4.0 * crate::sinc(1.0 / (2.0 * beta))
        } else {
            crate::sinc(t) * (PI * beta * t).cos() / (1.0 - (2.0 * beta * t).powi(2))
        };
    }
    let energy: f64 = h.iter().map(|v| v * v).sum::<f64>().sqrt();
    h.iter_mut().for_each(|v| *v /= energy.max(1e-300));
    Ok(h)
}

/// Band-limited interpolation FIR for an upsampling factor `l` (`intfilt`-style): a windowed sinc
/// of `2·l·p − 1` taps with gain `l` and cutoff `alpha·fs/(2l)`.
pub fn intfilt(l: usize, p: usize, alpha: f64) -> DspResult<Vec<f64>> {
    if l == 0 || p == 0 || !(0.0 < alpha && alpha <= 1.0) {
        return Err(DspError::InvalidArgument("intfilt needs l ≥ 1, p ≥ 1 and 0 < alpha ≤ 1".into()));
    }
    let n = 2 * l * p - 1;
    let mid = (n as f64 - 1.0) / 2.0;
    let w = window_symmetric(Window::Kaiser { beta: 6.0 }, n);
    Ok((0..n)
        .map(|i| {
            let t = (i as f64 - mid) / l as f64;
            alpha * crate::sinc(alpha * t) * w[i]
        })
        .collect())
}

/// Half-band FIR (`firhalfband`): odd length, cutoff fs/4, Kaiser window.
pub fn firhalfband(numtaps: usize, beta: f64) -> Vec<f64> {
    let n = numtaps | 1;
    let mid = (n / 2) as f64;
    let w = window_symmetric(Window::Kaiser { beta }, n);
    (0..n)
        .map(|i| {
            let t = i as f64 - mid;
            0.5 * crate::sinc(0.5 * t) * w[i]
        })
        .collect()
}

/// Second-order peaking (resonator) filter, the complement of `iirnotch` (`iirpeak`): (b, a).
pub fn iirpeak(w0_hz: f64, q: f64, fs: f64) -> DspResult<(Vec<f64>, Vec<f64>)> {
    if !(w0_hz > 0.0 && w0_hz < fs / 2.0) || q <= 0.0 {
        return Err(DspError::InvalidArgument("iirpeak needs 0 < f0 < fs/2 and Q > 0".into()));
    }
    let w0 = 2.0 * PI * w0_hz / fs;
    let bw = w0 / q;
    let gb = 1.0 / 2f64.sqrt();
    let beta = ((1.0 - gb * gb).sqrt() / gb) * (bw / 2.0).tan();
    let gain = 1.0 / (1.0 + beta);
    let b = vec![1.0 - gain, 0.0, -(1.0 - gain)];
    let a = vec![1.0, -2.0 * gain * w0.cos(), 2.0 * gain - 1.0];
    Ok((b, a))
}

// ---------------------------------------------------------------------------------------------
// order estimation for IIR designs (digital, as SciPy `buttord` & co.)

fn band_nat(kind: FilterKind, wp: &[f64], ws: &[f64], fs: f64) -> DspResult<f64> {
    let warp = |f: f64| (PI * f / fs).tan();
    let (p, s): (Vec<f64>, Vec<f64>) = (wp.iter().map(|v| warp(*v)).collect(), ws.iter().map(|v| warp(*v)).collect());
    Ok(match kind {
        FilterKind::Lowpass => s[0] / p[0],
        FilterKind::Highpass => p[0] / s[0],
        FilterKind::Bandpass => {
            if p.len() < 2 || s.len() < 2 {
                return Err(DspError::InvalidArgument("band-pass order estimation needs two passband and two stopband edges".into()));
            }
            let n0 = ((s[0] * s[0] - p[0] * p[1]) / (s[0] * (p[0] - p[1]))).abs();
            let n1 = ((s[1] * s[1] - p[0] * p[1]) / (s[1] * (p[0] - p[1]))).abs();
            n0.min(n1)
        }
        FilterKind::Bandstop => {
            if p.len() < 2 || s.len() < 2 {
                return Err(DspError::InvalidArgument("band-stop order estimation needs two passband and two stopband edges".into()));
            }
            let n0 = ((s[0] * (p[0] - p[1])) / (s[0] * s[0] - p[0] * p[1])).abs();
            let n1 = ((s[1] * (p[0] - p[1])) / (s[1] * s[1] - p[0] * p[1])).abs();
            n0.min(n1)
        }
    })
}

/// Minimum order of a Butterworth / Chebyshev I / Chebyshev II / elliptic filter meeting `rp` dB
/// passband ripple and `rs` dB stopband attenuation (MATLAB `buttord`, `cheb1ord`, `cheb2ord`,
/// `ellipord`). `design` is one of "butterworth", "chebyshev1", "chebyshev2", "elliptic".
pub fn filter_order(design: &str, kind: FilterKind, wp_hz: &[f64], ws_hz: &[f64], rp_db: f64, rs_db: f64, fs: f64) -> DspResult<usize> {
    if wp_hz.is_empty() || ws_hz.is_empty() || rp_db <= 0.0 || rs_db <= rp_db {
        return Err(DspError::InvalidArgument("order estimation needs band edges, rp > 0 and rs > rp".into()));
    }
    let nat = band_nat(kind, wp_hz, ws_hz, fs)?;
    if nat <= 1.0 {
        return Err(DspError::InvalidArgument("the stopband edge must lie beyond the passband edge".into()));
    }
    let gpass = 10f64.powf(0.1 * rp_db);
    let gstop = 10f64.powf(0.1 * rs_db);
    let order = match design.trim().to_ascii_lowercase().as_str() {
        "butterworth" | "butter" => (((gstop - 1.0) / (gpass - 1.0)).log10() / (2.0 * nat.log10())).ceil(),
        "chebyshev1" | "cheby1" | "chebyshev2" | "cheby2" => (((gstop - 1.0) / (gpass - 1.0)).sqrt().acosh() / nat.acosh()).ceil(),
        "elliptic" | "ellip" | "cauer" => {
            let arg1 = ((gpass - 1.0) / (gstop - 1.0)).sqrt();
            let arg0 = 1.0 / nat;
            let d0 = (ellipk(arg0 * arg0), ellipkm1(arg0 * arg0));
            let d1 = (ellipk(arg1 * arg1), ellipkm1(arg1 * arg1));
            (d0.0 * d1.1 / (d0.1 * d1.0)).ceil()
        }
        other => return Err(DspError::InvalidArgument(format!("unknown design '{other}'"))),
    };
    Ok(order.max(1.0) as usize)
}

/// Stabilises a polynomial by reflecting roots outside the unit circle inside (`polystab`).
pub fn polystab(a: &[f64]) -> Vec<f64> {
    let roots = polynomial_roots(a);
    let fixed: Vec<Complex64> = roots.into_iter().map(|r| if r.norm() > 1.0 { 1.0 / r.conj() } else { r }).collect();
    let mut poly = crate::filtana::poly_from_roots(&fixed);
    let scale = a[0];
    poly.iter_mut().for_each(|v| *v *= scale);
    poly
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn lpc_conversions_round_trip() {
        let r = [1.0, 0.7, 0.4, 0.1];
        let (a, e) = ac2poly(&r).unwrap();
        let k = poly2rc(&a).unwrap();
        let a2 = rc2poly(&k);
        for (x, y) in a.iter().zip(&a2) {
            assert!((x - y).abs() < 1e-12);
        }
        let r2 = poly2ac(&a, e).unwrap();
        for (x, y) in r.iter().zip(&r2) {
            assert!((x - y).abs() < 1e-9, "{r:?} vs {r2:?}");
        }
        let (k2, _) = ac2rc(&r).unwrap();
        for (x, y) in k.iter().zip(&k2) {
            assert!((x - y).abs() < 1e-12);
        }
        let (ks, _) = schurrc(&r).unwrap();
        for (x, y) in k.iter().zip(&ks) {
            assert!((x - y).abs() < 1e-9, "schur {ks:?} vs {k:?}");
        }
        let is = rc2is(&k);
        let back = is2rc(&is);
        for (x, y) in k.iter().zip(&back) {
            assert!((x - y).abs() < 1e-12);
        }
        let lar = rc2lar(&k);
        let back = lar2rc(&lar);
        for (x, y) in k.iter().zip(&back) {
            assert!((x - y).abs() < 1e-12);
        }
    }

    #[test]
    fn prony_and_stmcb_recover_a_second_order_system() {
        let b = [1.0, 0.5];
        let a = [1.0, -1.2, 0.5];
        let mut impulse = vec![0.0; 64];
        impulse[0] = 1.0;
        let h = crate::transforms::lfilter_ba(&b, &a, &impulse);
        let (bp, ap) = prony(&h, 1, 2).unwrap();
        for (x, y) in ap.iter().zip(&a) {
            assert!((x - y).abs() < 1e-9, "{ap:?}");
        }
        for (x, y) in bp.iter().zip(&b) {
            assert!((x - y).abs() < 1e-9, "{bp:?}");
        }
        let (bs, as_) = stmcb(&h, 1, 2, 5).unwrap();
        for (x, y) in as_.iter().zip(&a) {
            assert!((x - y).abs() < 1e-6, "{as_:?}");
        }
        assert!((bs[0] - 1.0).abs() < 1e-6);
    }

    #[test]
    fn invfreqz_fits_a_known_response() {
        let b = [0.3, 0.2];
        let a = [1.0, -0.6];
        let w: Vec<f64> = (1..60).map(|i| i as f64 * PI / 64.0).collect();
        let h: Vec<Complex64> = w.iter().map(|&wi| eval_poly_z(&b, wi) / eval_poly_z(&a, wi)).collect();
        let (bf, af) = invfreqz(&h, &w, 1, 1, 2).unwrap();
        assert!((bf[0] - 0.3).abs() < 1e-8 && (bf[1] - 0.2).abs() < 1e-8, "{bf:?}");
        assert!((af[1] + 0.6).abs() < 1e-8, "{af:?}");
    }

    #[test]
    fn covariance_ar_fits_an_ar2_process() {
        let a_true = [1.0, -1.5, 0.7];
        let mut state: u64 = 7;
        let mut rng = move || {
            // sum of 12 uniforms minus 6 ≈ standard normal
            let mut s = 0.0;
            for _ in 0..12 {
                state = state.wrapping_mul(6364136223846793005).wrapping_add(1442695040888963407);
                s += (state >> 11) as f64 / (1u64 << 53) as f64;
            }
            s - 6.0
        };
        let mut x = vec![0.0; 4000];
        for t in 2..x.len() {
            x[t] = 1.5 * x[t - 1] - 0.7 * x[t - 2] + rng();
        }
        for method in [ArMethod::Covariance, ArMethod::ModifiedCovariance, ArMethod::Burg, ArMethod::YuleWalker] {
            let (a, var) = ar_fit(&x, 2, method).unwrap();
            assert!((a[1] - a_true[1]).abs() < 0.05 && (a[2] - a_true[2]).abs() < 0.05, "{method:?} {a:?}");
            assert!((var - 1.0).abs() < 0.15, "{method:?} var {var}");
        }
    }

    #[test]
    fn orders_match_scipy() {
        // scipy.signal.buttord(0.2, 0.3, 3, 40) -> 11 ; cheb1ord -> 6 ; cheb2ord -> 6 ; ellipord -> 4 (fs = 2)
        assert_eq!(filter_order("butterworth", FilterKind::Lowpass, &[0.2], &[0.3], 3.0, 40.0, 2.0).unwrap(), 11);
        assert_eq!(filter_order("chebyshev1", FilterKind::Lowpass, &[0.2], &[0.3], 3.0, 40.0, 2.0).unwrap(), 6);
        assert_eq!(filter_order("chebyshev2", FilterKind::Lowpass, &[0.2], &[0.3], 3.0, 40.0, 2.0).unwrap(), 6);
        assert_eq!(filter_order("elliptic", FilterKind::Lowpass, &[0.2], &[0.3], 3.0, 40.0, 2.0).unwrap(), 4);
        // bandpass: buttord([0.2 0.5], [0.1 0.6], 3, 40) -> 9, cheb1ord -> 5, ellipord -> 4
        assert_eq!(filter_order("butterworth", FilterKind::Bandpass, &[0.2, 0.5], &[0.1, 0.6], 3.0, 40.0, 2.0).unwrap(), 9);
        assert_eq!(filter_order("chebyshev1", FilterKind::Bandpass, &[0.2, 0.5], &[0.1, 0.6], 3.0, 40.0, 2.0).unwrap(), 5);
        assert_eq!(filter_order("elliptic", FilterKind::Bandpass, &[0.2, 0.5], &[0.1, 0.6], 3.0, 40.0, 2.0).unwrap(), 4);
    }

    #[test]
    fn pulse_shaping_and_fir2() {
        let h = rcosdesign(0.25, 6, 4, true).unwrap();
        assert_eq!(h.len(), 25);
        let e: f64 = h.iter().map(|v| v * v).sum();
        assert!((e - 1.0).abs() < 1e-9);
        let g = gaussdesign(0.3, 4, 8).unwrap();
        assert!((g.iter().sum::<f64>() - 1.0).abs() < 1e-12 && g.len() == 33);
        let f = fir2(31, &[0.0, 0.3, 0.4, 1.0], &[1.0, 1.0, 0.0, 0.0], Window::Hamming).unwrap();
        let mag = crate::fir::fir_magnitude(&f, &[0.05, 0.45], 2.0);
        assert!(mag[0] > 0.9 && mag[1] < 0.1, "{mag:?}");
        let (b, a) = iirpeak(50.0, 30.0, 1000.0).unwrap();
        let h50 = crate::transforms::freqz_ba(&b, &a, &[50.0, 10.0], 1000.0);
        assert!((h50[0].norm() - 1.0).abs() < 1e-6 && h50[1].norm() < 0.2);
        let (by, ay) = yulewalk(8, &[0.0, 0.3, 0.4, 1.0], &[1.0, 1.0, 0.0, 0.0]).unwrap();
        let hy = crate::transforms::freqz_ba(&by, &ay, &[0.1, 0.9], 2.0);
        assert!(hy[0].norm() > 0.7 && hy[1].norm() < 0.3, "{:?}", hy.iter().map(|c| c.norm()).collect::<Vec<_>>());
        let n = firpmord(100.0, 0.01, 0.001, 8000.0);
        assert!(n > 100 && n % 2 == 1, "{n}");
    }
}
