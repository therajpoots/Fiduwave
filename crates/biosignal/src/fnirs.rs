//! fNIRS pack: optical density, the modified Beer–Lambert law (HbO/HbR), scalp coupling index,
//! motion-artifact correction (spike detection + spline interpolation), short-channel regression,
//! block averaging and a GLM with the canonical haemodynamic response function.

use fiduwave_dsp::iir::{FilterKind, butter, sosfiltfilt};
use fiduwave_dsp::linalg::{Mat, lstsq};
use fiduwave_dsp::stats;
use fiduwave_dsp::{DspError, DspResult};
use std::collections::BTreeMap;

/// Optical density change `OD = −ln(I / mean(I))`.
pub fn optical_density(intensity: &[f64]) -> Vec<f64> {
    let m = stats::mean(intensity).max(1e-300);
    intensity.iter().map(|i| -(i.max(1e-300) / m).ln()).collect()
}

/// Molar extinction coefficients of HbO and HbR in 1/(mM·cm), base 10, from 650 to 950 nm every
/// 10 nm as tabulated by Prahl (Oregon Medical Laser Center, 1998); linear in between. Wavelengths
/// outside take the nearest end.
pub fn extinction(wavelength_nm: f64) -> (f64, f64) {
    const FIRST: f64 = 650.0;
    const STEP: f64 = 10.0;
    const TABLE: [(f64, f64); 31] = [
        (0.3680, 3.75012),
        (0.3196, 3.22656),
        (0.2940, 2.79512),
        (0.2776, 2.40792),
        (0.2760, 2.05196),
        (0.2900, 1.79428),
        (0.3140, 1.54048),
        (0.3480, 1.32588),
        (0.3900, 1.10220),
        (0.4460, 1.11588),
        (0.5180, 1.40524),
        (0.5860, 1.54852),
        (0.6500, 1.31188),
        (0.7100, 1.07544),
        (0.7560, 0.89080),
        (0.8160, 0.76172),
        (0.8640, 0.71708),
        (0.9160, 0.69376),
        (0.9740, 0.69304),
        (1.0220, 0.69236),
        (1.0580, 0.69132),
        (1.0920, 0.69432),
        (1.1280, 0.70584),
        (1.1540, 0.72644),
        (1.1780, 0.74360),
        (1.1980, 0.76184),
        (1.2140, 0.77456),
        (1.2240, 0.77736),
        (1.2220, 0.76384),
        (1.2140, 0.69344),
        (1.2040, 0.60224),
    ];
    let at = ((wavelength_nm - FIRST) / STEP).clamp(0.0, (TABLE.len() - 1) as f64);
    let k = (at as usize).min(TABLE.len() - 2);
    let t = at - k as f64;
    (TABLE[k].0 + t * (TABLE[k + 1].0 - TABLE[k].0), TABLE[k].1 + t * (TABLE[k + 1].1 - TABLE[k].1))
}

/// Modified Beer–Lambert law for two wavelengths: returns `(HbO, HbR)` in µM from changes of optical
/// density, the distance between source and detector in cm, and differential path-length factors.
/// The optical density uses the natural logarithm and the coefficients are made for base 10, hence
/// the factor ln 10.
pub fn mbll(od1: &[f64], od2: &[f64], wl1_nm: f64, wl2_nm: f64, distance_cm: f64, dpf1: f64, dpf2: f64) -> DspResult<(Vec<f64>, Vec<f64>)> {
    let n = od1.len().min(od2.len());
    if n == 0 || distance_cm <= 0.0 {
        return Err(DspError::InvalidArgument("MBLL needs two OD series and a positive distance".into()));
    }
    let natural = |(o, r): (f64, f64)| (o * std::f64::consts::LN_10, r * std::f64::consts::LN_10);
    let (e1_hbo, e1_hbr) = natural(extinction(wl1_nm));
    let (e2_hbo, e2_hbr) = natural(extinction(wl2_nm));
    // [OD1/(d·DPF1); OD2/(d·DPF2)] = E · [HbO; HbR] (mM) → invert the 2×2
    let det = e1_hbo * e2_hbr - e1_hbr * e2_hbo;
    if det.abs() < 1e-12 {
        return Err(DspError::InvalidArgument("wavelengths too similar to separate HbO and HbR".into()));
    }
    let mut hbo = Vec::with_capacity(n);
    let mut hbr = Vec::with_capacity(n);
    for i in 0..n {
        let a1 = od1[i] / (distance_cm * dpf1);
        let a2 = od2[i] / (distance_cm * dpf2);
        let o = (e2_hbr * a1 - e1_hbr * a2) / det;
        let r = (-e2_hbo * a1 + e1_hbo * a2) / det;
        hbo.push(o * 1000.0); // mM → µM
        hbr.push(r * 1000.0);
    }
    Ok((hbo, hbr))
}

/// Scalp coupling index (Pollonini et al. 2014): correlation of the cardiac band (0.5–2.5 Hz)
/// between the two wavelengths; values below about 0.75 indicate poor optode coupling.
pub fn scalp_coupling_index(i1: &[f64], i2: &[f64], fs: f64) -> DspResult<f64> {
    let sos = butter(2, FilterKind::Bandpass, &[0.5, (2.5f64).min(0.45 * fs)], fs)?;
    let a = sosfiltfilt(&sos, i1)?;
    let b = sosfiltfilt(&sos, i2)?;
    Ok(stats::pearson(&a, &b).r)
}

/// Motion-artifact correction: samples where the moving SD (window `window_s`) exceeds
/// `sd_thr` × its median are replaced by a cubic-spline interpolation over the gap, plus the
/// gaps are reported `(start_s, end_s)`.
pub fn motion_correct(x: &[f64], fs: f64, window_s: f64, sd_thr: f64) -> (Vec<f64>, Vec<(f64, f64)>) {
    let n = x.len();
    let w = ((window_s * fs) as usize).max(3);
    let msd = fiduwave_dsp::numerics::moving_over(x, w / 2, w / 2, fiduwave_dsp::numerics::MovingStat::Std);
    let thr = sd_thr * stats::median(&msd).max(1e-12);
    let bad: Vec<bool> = msd.iter().map(|v| *v > thr).collect();
    let mut gaps = Vec::new();
    let mut i = 0;
    while i < n {
        if bad[i] {
            let s = i;
            while i < n && bad[i] {
                i += 1;
            }
            gaps.push((s, i));
        } else {
            i += 1;
        }
    }
    let good_x: Vec<f64> = (0..n).filter(|i| !bad[*i]).map(|i| i as f64).collect();
    let good_y: Vec<f64> = (0..n).filter(|i| !bad[*i]).map(|i| x[i]).collect();
    let mut out = x.to_vec();
    if good_x.len() >= 4 {
        let q: Vec<f64> = (0..n).map(|i| i as f64).collect();
        if let Ok(v) = fiduwave_dsp::interp::pchip(&good_x, &good_y, &q) {
            for i in 0..n {
                if bad[i] {
                    out[i] = v[i];
                }
            }
        }
    }
    (out, gaps.iter().map(|(a, b)| (*a as f64 / fs, *b as f64 / fs)).collect())
}

/// Short-channel regression: remove the scaled short-separation signal from the long channel.
pub fn short_channel_regression(long: &[f64], short: &[f64]) -> (Vec<f64>, f64) {
    let n = long.len().min(short.len());
    let beta = stats::covariance(&long[..n], &short[..n], 0) / stats::variance(&short[..n], 0).max(1e-300);
    ((0..n).map(|i| long[i] - beta * short[i]).collect(), beta)
}

/// Canonical double-gamma HRF (Glover 1999 / SPM defaults) sampled at `fs` for `duration_s`.
pub fn canonical_hrf(fs: f64, duration_s: f64) -> Vec<f64> {
    let n = (duration_s * fs) as usize;
    let g =
        |t: f64, a: f64, b: f64| -> f64 { if t <= 0.0 { 0.0 } else { t.powf(a - 1.0) * (-t / b).exp() / (stats::ln_gamma(a).exp() * b.powf(a)) } };
    let h: Vec<f64> = (0..n)
        .map(|i| {
            let t = i as f64 / fs;
            g(t, 6.0, 1.0) - g(t, 16.0, 1.0) / 6.0
        })
        .collect();
    let mx = h.iter().copied().fold(0.0, f64::max).max(1e-12);
    h.iter().map(|v| v / mx).collect()
}

/// Block average around event onsets with baseline correction: `(t_s, mean, sem, n)`.
pub fn block_average(x: &[f64], fs: f64, onsets_s: &[f64], before_s: f64, after_s: f64) -> DspResult<(Vec<f64>, Vec<f64>, Vec<f64>, usize)> {
    let e = crate::eeg::erp(x, fs, onsets_s, before_s, after_s, before_s, None)?;
    Ok((e.t_s, e.average, e.sem, e.n_used))
}

/// GLM with one regressor per condition (boxcar of `duration_s` convolved with the canonical HRF)
/// plus a constant and a linear drift. Returns `beta`, `t` per condition and R². Every regressor has
/// its highest point at one, so `beta` is the height of the fitted response in the unit of the signal.
///
/// Neighbouring samples of a blood signal are alike, so plain least squares gives t values that are
/// far too large. The errors are therefore described by an autoregressive model, which is taken out
/// of the signal and of the regressors before the final fit (prewhitening as in Barker et al. 2013,
/// without their robust weights).
pub fn glm(x: &[f64], fs: f64, conditions: &[(String, Vec<f64>)], duration_s: f64) -> DspResult<(BTreeMap<String, f64>, f64)> {
    let n = x.len();
    let k = conditions.len();
    if n < 20 || k == 0 {
        return Err(DspError::InvalidArgument("GLM needs data and at least one condition".into()));
    }
    let hrf = canonical_hrf(fs, 30.0);
    if hrf.len() < 5 {
        return Err(DspError::InvalidArgument("the answer of the blood lasts about 30 s; one sample every 6 s is the least that can show it".into()));
    }
    let mut design = Mat::zeros(n, k + 2);
    for (c, (_, onsets)) in conditions.iter().enumerate() {
        let mut box_car = vec![0.0; n];
        for &o in onsets {
            let a = (o * fs).max(0.0) as usize;
            let b = ((o + duration_s) * fs).max(0.0) as usize;
            for v in box_car.iter_mut().take(b.min(n)).skip(a.min(n)) {
                *v = 1.0;
            }
        }
        let reg = fiduwave_dsp::transforms::convolve(&box_car, &hrf);
        let top = reg[..n].iter().fold(0.0, |m: f64, v| m.max(v.abs()));
        for i in 0..n {
            design.set(i, c, if top > 0.0 { reg[i] / top } else { 0.0 });
        }
    }
    for i in 0..n {
        design.set(i, k, 1.0);
        design.set(i, k + 1, i as f64 / n as f64 - 0.5);
    }
    let mean = stats::mean(x);
    let ss_tot: f64 = x.iter().map(|v| (v - mean).powi(2)).sum();
    let residual = |beta: &[f64]| -> Vec<f64> { design.mul_vec(beta).iter().zip(x).map(|(fitted, v)| v - fitted).collect() };
    let squares = |r: &[f64]| r.iter().map(|v| v * v).sum::<f64>();

    let mut beta = lstsq(&design, x)?;
    let (mut white_design, mut white_x) = (design.clone(), x.to_vec());
    // two seconds of memory, at least four samples
    let order = ((2.0 * fs).round() as usize).clamp(4, 20).min(n / 10);
    for _ in 0..3 {
        let r = residual(&beta);
        if squares(&r) <= 1e-18 * ss_tot {
            break;
        }
        let (ar, _) = fiduwave_dsp::psd::yule_walker(&r, order)?;
        white_x = (order..n).map(|i| (0..=order).map(|j| ar[j] * x[i - j]).sum()).collect();
        white_design = Mat::zeros(n - order, k + 2);
        for i in order..n {
            for c in 0..k + 2 {
                white_design.set(i - order, c, (0..=order).map(|j| ar[j] * design.get(i - j, c)).sum());
            }
        }
        beta = lstsq(&white_design, &white_x)?;
    }
    let left: Vec<f64> = white_design.mul_vec(&beta).iter().zip(&white_x).map(|(fitted, v)| v - fitted).collect();
    let sigma2 = squares(&left) / white_x.len().saturating_sub(k + 2).max(1) as f64;
    // (XᵀX)⁻¹ diagonal for t statistics
    let inv = fiduwave_dsp::linalg::inverse(&white_design.transpose().matmul(&white_design)?)?;
    let mut out = BTreeMap::new();
    for (c, (name, _)) in conditions.iter().enumerate() {
        let se = (sigma2 * inv.get(c, c)).sqrt().max(1e-300);
        out.insert(format!("beta_{name}"), beta[c]);
        out.insert(format!("t_{name}"), beta[c] / se);
    }
    Ok((out, 1.0 - squares(&residual(&beta)) / ss_tot.max(1e-300)))
}

#[cfg(test)]
mod tests {
    use super::*;

    /// Slow noise without any response must rarely look like one. Least squares without a model of
    /// the noise calls it significant in about half of the cases.
    #[test]
    fn slow_noise_is_not_a_response() {
        let mut rng = crate::Rng::new(9);
        let onsets: Vec<f64> = (0..6).map(|k| 30.0 + 60.0 * k as f64).collect();
        let runs = 200;
        let mut found = 0;
        for _ in 0..runs {
            let mut state = 0.0;
            let x: Vec<f64> = (0..200)
                .map(|_| {
                    state = 0.85 * state + rng.normal();
                    state
                })
                .collect();
            let (m, _) = glm(&x, 0.5, &[("task".into(), onsets.clone())], 20.0).unwrap();
            found += usize::from(m["t_task"].abs() > 1.97);
        }
        assert!(found <= runs / 8, "{found} of {runs}");
    }

    /// Light through 18 cm of tissue (3 cm apart, path-length factor 6) loses the base-10 absorbance
    /// e·c·L. A rise of 2 µM HbO and a fall of 0.5 µM HbR must come back from the measured light.
    #[test]
    fn haemoglobin_comes_back_from_the_light() {
        let (oxy, deoxy) = (|i: usize| 0.002 * (0.1 * i as f64).sin(), |i: usize| -0.0005 * (0.1 * i as f64).sin());
        // Prahl's coefficients at 760 and 850 nm in 1/(mM cm)
        let light = |e_oxy: f64, e_deoxy: f64| -> Vec<f64> {
            (0..630).map(|i| 1.7 * 10f64.powf(-(e_oxy * oxy(i) + e_deoxy * deoxy(i)) * 3.0 * 6.0)).collect()
        };
        let (red, infrared) = (optical_density(&light(0.586, 1.54852)), optical_density(&light(1.058, 0.69132)));
        let (hbo, hbr) = mbll(&red, &infrared, 760.0, 850.0, 3.0, 6.0, 6.0).unwrap();
        let swing = |x: &[f64]| 0.5 * (x.iter().copied().fold(f64::MIN, f64::max) - x.iter().copied().fold(f64::MAX, f64::min));
        assert!((swing(&hbo) - 2.0).abs() < 0.01, "{}", swing(&hbo));
        assert!((swing(&hbr) - 0.5).abs() < 0.01, "{}", swing(&hbr));
        assert!(stats::pearson(&hbo, &hbr).r < -0.999);
        // between two entries of the table, and beyond its end
        assert!((extinction(805.0).0 - 0.840).abs() < 1e-9 && extinction(2000.0) == extinction(950.0));
    }

    #[test]
    fn mbll_and_glm() {
        let fs = 10.0;
        let n = 3000;
        let hrf = canonical_hrf(fs, 30.0);
        let onsets: Vec<f64> = (0..10).map(|k| 20.0 + k as f64 * 28.0).collect();
        let mut rng = crate::Rng::new(2);
        let mut box_car = vec![0.0; n];
        for &o in &onsets {
            for i in (o * fs) as usize..((o + 10.0) * fs) as usize {
                box_car[i] = 1.0;
            }
        }
        let reg = fiduwave_dsp::transforms::convolve(&box_car, &hrf);
        let top = reg.iter().copied().fold(0.0, f64::max);
        let hbo: Vec<f64> = (0..n).map(|i| 2.0 * reg[i] / top + 0.3 * rng.normal()).collect();
        let (b, r2) = glm(&hbo, fs, &[("task".into(), onsets.clone())], 10.0).unwrap();
        assert!((b["beta_task"] - 2.0).abs() < 0.2, "{b:?}");
        assert!(b["t_task"] > 10.0 && r2 > 0.5);
        let od1: Vec<f64> = (0..100).map(|i| 0.01 * (i as f64 * 0.1).sin()).collect();
        let od2: Vec<f64> = (0..100).map(|i| 0.008 * (i as f64 * 0.1).sin()).collect();
        let (o, r) = mbll(&od1, &od2, 760.0, 850.0, 3.0, 6.0, 6.0).unwrap();
        assert_eq!(o.len(), 100);
        assert!(o.iter().zip(&r).all(|(a, b)| a.is_finite() && b.is_finite()));
        let (fixed, gaps) = motion_correct(
            &{
                let mut v = od1.clone();
                v[50] += 1.0;
                v[51] += 1.0;
                v
            },
            fs,
            1.0,
            5.0,
        );
        assert!(!gaps.is_empty());
        assert!((fixed[50] - od1[50]).abs() < 0.01);
        let sci = scalp_coupling_index(
            &(0..500).map(|i| (i as f64 * 0.6).sin()).collect::<Vec<_>>(),
            &(0..500).map(|i| (i as f64 * 0.6).sin() * 0.5).collect::<Vec<_>>(),
            10.0,
        )
        .unwrap();
        assert!(sci > 0.99);
    }
}
