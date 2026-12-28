//! Control System Toolbox equivalents for transfer functions (MATLAB `tf`, `bode`, `nyquist`,
//! `nichols`, `margin`, `lsim`, `step`, `impulse`, `rlocus`, `c2d`, `d2c`, `damp`, `dcgain`,
//! `pole`, `zero`, `minreal`, `series`, `parallel`, `feedback`, `isstable`).
//!
//! A transfer function is `num(s)/den(s)` (continuous) or `num(z)/den(z)` (discrete) with
//! coefficients in descending powers, as in MATLAB.

use crate::transforms::polynomial_roots;
use crate::{Complex64, DspError, DspResult};
use serde::{Deserialize, Serialize};
use std::f64::consts::PI;

#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct TransferFunction {
    /// Numerator coefficients, descending powers.
    pub num: Vec<f64>,
    /// Denominator coefficients, descending powers.
    pub den: Vec<f64>,
    /// Sampling period in seconds; `None` for a continuous-time system.
    pub ts: Option<f64>,
}

fn trim_leading(p: &[f64]) -> Vec<f64> {
    let v: Vec<f64> = p.iter().copied().skip_while(|c| c.abs() < 1e-300).collect();
    if v.is_empty() { vec![0.0] } else { v }
}

fn poly_eval_c(p: &[f64], x: Complex64) -> Complex64 {
    p.iter().fold(Complex64::new(0.0, 0.0), |acc, c| acc * x + c)
}

fn poly_from_roots_real(roots: &[Complex64]) -> Vec<f64> {
    crate::filtana::poly_from_roots(roots)
}

impl TransferFunction {
    pub fn new(num: Vec<f64>, den: Vec<f64>, ts: Option<f64>) -> DspResult<TransferFunction> {
        let den = trim_leading(&den);
        if den.iter().all(|c| *c == 0.0) {
            return Err(DspError::InvalidArgument("the denominator must not be zero".into()));
        }
        let scale = den[0];
        let num = trim_leading(&num).iter().map(|c| c / scale).collect();
        let den = den.iter().map(|c| c / scale).collect();
        Ok(TransferFunction { num, den, ts })
    }

    pub fn is_discrete(&self) -> bool {
        self.ts.is_some()
    }

    pub fn poles(&self) -> Vec<Complex64> {
        polynomial_roots(&self.den)
    }

    pub fn zeros(&self) -> Vec<Complex64> {
        if self.num.len() < 2 { Vec::new() } else { polynomial_roots(&self.num) }
    }

    /// Frequency response H(jω) (continuous) or H(e^{jωT}) (discrete) at angular frequencies ω (rad/s).
    pub fn response(&self, omega: &[f64]) -> Vec<Complex64> {
        omega
            .iter()
            .map(|&w| {
                let x = match self.ts {
                    None => Complex64::new(0.0, w),
                    Some(t) => Complex64::from_polar(1.0, w * t),
                };
                let d = poly_eval_c(&self.den, x);
                if d.norm() < 1e-300 { Complex64::new(f64::INFINITY, 0.0) } else { poly_eval_c(&self.num, x) / d }
            })
            .collect()
    }

    /// Steady-state gain (`dcgain`): H(0) or H(1).
    pub fn dc_gain(&self) -> f64 {
        let x = if self.is_discrete() { Complex64::new(1.0, 0.0) } else { Complex64::new(0.0, 0.0) };
        let d = poly_eval_c(&self.den, x);
        if d.norm() < 1e-300 { f64::INFINITY } else { (poly_eval_c(&self.num, x) / d).re }
    }

    /// Stability: all poles in the left half-plane or inside the unit circle.
    pub fn is_stable(&self) -> bool {
        let poles = self.poles();
        match self.ts {
            None => poles.iter().all(|p| p.re < 0.0),
            Some(_) => poles.iter().all(|p| p.norm() < 1.0),
        }
    }

    /// Natural frequencies (rad/s), damping ratios and time constants of the poles (`damp`).
    pub fn damp(&self) -> Vec<(Complex64, f64, f64, f64)> {
        self.poles()
            .into_iter()
            .map(|p| {
                let s = match self.ts {
                    None => p,
                    Some(t) => {
                        // equivalent continuous pole
                        if p.norm() < 1e-300 { Complex64::new(f64::NEG_INFINITY, 0.0) } else { p.ln() / t }
                    }
                };
                let wn = s.norm();
                let zeta = if wn > 0.0 { -s.re / wn } else { 1.0 };
                let tau = if s.re.abs() > 0.0 { 1.0 / s.re.abs() } else { f64::INFINITY };
                (p, wn, zeta, tau)
            })
            .collect()
    }

    /// Remove pole–zero pairs closer than `tol` (`minreal`).
    pub fn minreal(&self, tol: f64) -> TransferFunction {
        let mut zeros = self.zeros();
        let mut poles = self.poles();
        let mut i = 0;
        while i < zeros.len() {
            if let Some(j) = poles.iter().position(|p| (p - zeros[i]).norm() < tol) {
                poles.remove(j);
                zeros.remove(i);
            } else {
                i += 1;
            }
        }
        let gain = self.num[0];
        let mut num = poly_from_roots_real(&zeros);
        num.iter_mut().for_each(|c| *c *= gain);
        let den = poly_from_roots_real(&poles);
        TransferFunction::new(num, den, self.ts).unwrap_or_else(|_| self.clone())
    }

    /// Series connection `self · other`.
    pub fn series(&self, other: &TransferFunction) -> DspResult<TransferFunction> {
        if self.ts != other.ts {
            return Err(DspError::InvalidArgument("systems must share the sampling time".into()));
        }
        TransferFunction::new(crate::transforms::convolve(&self.num, &other.num), crate::transforms::convolve(&self.den, &other.den), self.ts)
    }

    /// Parallel connection `self + other`.
    pub fn parallel(&self, other: &TransferFunction) -> DspResult<TransferFunction> {
        if self.ts != other.ts {
            return Err(DspError::InvalidArgument("systems must share the sampling time".into()));
        }
        let a = crate::transforms::convolve(&self.num, &other.den);
        let b = crate::transforms::convolve(&other.num, &self.den);
        TransferFunction::new(crate::numerics::polyadd(&a, &b), crate::transforms::convolve(&self.den, &other.den), self.ts)
    }

    /// Negative feedback loop with `other` in the feedback path: `self / (1 + self·other)`.
    pub fn feedback(&self, other: &TransferFunction, positive: bool) -> DspResult<TransferFunction> {
        if self.ts != other.ts {
            return Err(DspError::InvalidArgument("systems must share the sampling time".into()));
        }
        let num = crate::transforms::convolve(&self.num, &other.den);
        let dd = crate::transforms::convolve(&self.den, &other.den);
        let nn = crate::transforms::convolve(&self.num, &other.num);
        let signed: Vec<f64> = if positive { nn.iter().map(|v| -v).collect() } else { nn };
        TransferFunction::new(num, crate::numerics::polyadd(&dd, &signed), self.ts)
    }

    /// Discretise with Tustin (bilinear) or zero-order hold (`c2d`).
    pub fn c2d(&self, ts: f64, method: &str) -> DspResult<TransferFunction> {
        if self.is_discrete() {
            return Err(DspError::InvalidArgument("c2d needs a continuous-time system".into()));
        }
        match method.trim().to_ascii_lowercase().as_str() {
            "zoh" => self.c2d_zoh(ts),
            _ => {
                // s = (2/T)(z − 1)/(z + 1)
                let n = self.num.len().max(self.den.len());
                let k = 2.0 / ts;
                let transform = |p: &[f64]| -> Vec<f64> {
                    let mut out = vec![0.0; n];
                    let pad = n - p.len();
                    for (i, &c) in p.iter().enumerate() {
                        let power = n - 1 - (i + pad);
                        let mut term = vec![c * k.powi(power as i32)];
                        for _ in 0..power {
                            term = crate::transforms::convolve(&term, &[1.0, -1.0]);
                        }
                        for _ in 0..(n - 1 - power) {
                            term = crate::transforms::convolve(&term, &[1.0, 1.0]);
                        }
                        for (j, v) in term.iter().enumerate() {
                            out[j] += v;
                        }
                    }
                    out
                };
                TransferFunction::new(transform(&self.num), transform(&self.den), Some(ts))
            }
        }
    }

    fn c2d_zoh(&self, ts: f64) -> DspResult<TransferFunction> {
        // via state space: Ad = e^{A T}, Bd = A⁻¹(Ad − I)B (integral form when singular)
        let (a, b, c, d) = crate::filtana::tf2ss(&self.num, &self.den)?;
        let n = a.rows;
        if n == 0 {
            return TransferFunction::new(vec![d], vec![1.0], Some(ts));
        }
        // augmented matrix exponential [[A, B],[0, 0]] gives Ad and Bd together
        let mut aug = crate::linalg::Mat::zeros(n + 1, n + 1);
        for i in 0..n {
            for j in 0..n {
                aug.set(i, j, a.get(i, j) * ts);
            }
            aug.set(i, n, b[i] * ts);
        }
        let e = crate::matrix::expm(&aug)?;
        let mut ad = crate::linalg::Mat::zeros(n, n);
        let mut bd = vec![0.0; n];
        for i in 0..n {
            for j in 0..n {
                ad.set(i, j, e.get(i, j));
            }
            bd[i] = e.get(i, n);
        }
        let (num, den) = crate::filtana::ss2tf(&ad, &bd, &c, d)?;
        TransferFunction::new(num, den, Some(ts))
    }

    /// Continuous equivalent by the inverse bilinear transform (`d2c`, Tustin).
    pub fn d2c(&self) -> DspResult<TransferFunction> {
        let ts = self.ts.ok_or_else(|| DspError::InvalidArgument("d2c needs a discrete-time system".into()))?;
        // z = (1 + sT/2)/(1 − sT/2)
        let n = self.num.len().max(self.den.len());
        let transform = |p: &[f64]| -> Vec<f64> {
            let mut out = vec![0.0; n];
            let pad = n - p.len();
            for (i, &c) in p.iter().enumerate() {
                let power = n - 1 - (i + pad);
                let mut term = vec![c];
                for _ in 0..power {
                    term = crate::transforms::convolve(&term, &[ts / 2.0, 1.0]);
                }
                for _ in 0..(n - 1 - power) {
                    term = crate::transforms::convolve(&term, &[-ts / 2.0, 1.0]);
                }
                for (j, v) in term.iter().enumerate() {
                    out[j] += v;
                }
            }
            out
        };
        TransferFunction::new(transform(&self.num), transform(&self.den), None)
    }

    /// Time response to an arbitrary input (`lsim`) on a uniform grid with step `dt`
    /// (continuous systems are discretised by ZOH first).
    pub fn lsim(&self, u: &[f64], dt: f64) -> DspResult<Vec<f64>> {
        let discrete = match self.ts {
            Some(_) => self.clone(),
            None => self.c2d_zoh(dt)?,
        };
        // descending-power polynomials: align the numerator to the denominator so that
        // coefficient k multiplies z^-k in the difference equation
        let mut num = vec![0.0; discrete.den.len().saturating_sub(discrete.num.len())];
        num.extend_from_slice(&discrete.num);
        let y = crate::transforms::lfilter_ba(&num, &discrete.den, u);
        Ok(y)
    }

    /// Step response (`step`): (times, output).
    pub fn step(&self, t_end: f64, n_points: usize) -> DspResult<(Vec<f64>, Vec<f64>)> {
        let n = n_points.max(2);
        let dt = match self.ts {
            Some(t) => t,
            None => t_end / (n - 1) as f64,
        };
        let count = match self.ts {
            Some(t) => ((t_end / t).floor() as usize + 1).max(2),
            None => n,
        };
        let u = vec![1.0; count];
        let y = self.lsim(&u, dt)?;
        Ok(((0..count).map(|i| i as f64 * dt).collect(), y))
    }

    /// Impulse response (`impulse`): a unit impulse of area 1 (continuous: 1/dt at t = 0).
    pub fn impulse(&self, t_end: f64, n_points: usize) -> DspResult<(Vec<f64>, Vec<f64>)> {
        let n = n_points.max(2);
        let dt = match self.ts {
            Some(t) => t,
            None => t_end / (n - 1) as f64,
        };
        let count = match self.ts {
            Some(t) => ((t_end / t).floor() as usize + 1).max(2),
            None => n,
        };
        let mut u = vec![0.0; count];
        u[0] = if self.is_discrete() { 1.0 } else { 1.0 / dt };
        let y = self.lsim(&u, dt)?;
        Ok(((0..count).map(|i| i as f64 * dt).collect(), y))
    }

    /// Default logarithmic frequency grid (rad/s) from the pole/zero spread.
    pub fn default_frequencies(&self, n: usize) -> Vec<f64> {
        let mut magnitudes: Vec<f64> =
            self.poles().iter().chain(self.zeros().iter()).map(|c| c.norm()).filter(|m| *m > 1e-9 && m.is_finite()).collect();
        if let Some(t) = self.ts {
            magnitudes = self.damp().iter().map(|d| d.1).filter(|m| *m > 1e-9 && m.is_finite()).collect();
            let nyq = PI / t;
            let lo = magnitudes.iter().copied().fold(nyq / 1000.0, f64::min) / 10.0;
            return (0..n).map(|i| lo * (nyq / lo).powf(i as f64 / (n - 1) as f64)).collect();
        }
        let (lo, hi) = if magnitudes.is_empty() {
            (0.1, 100.0)
        } else {
            (magnitudes.iter().copied().fold(f64::INFINITY, f64::min) / 10.0, magnitudes.iter().copied().fold(0.0, f64::max) * 10.0)
        };
        (0..n.max(2)).map(|i| lo * (hi / lo).powf(i as f64 / (n.max(2) - 1) as f64)).collect()
    }

    /// Bode data: magnitude in dB and unwrapped phase in degrees.
    pub fn bode(&self, omega: &[f64]) -> (Vec<f64>, Vec<f64>) {
        let h = self.response(omega);
        let mag: Vec<f64> = h.iter().map(|c| 20.0 * c.norm().max(1e-300).log10()).collect();
        let phase_rad: Vec<f64> = h.iter().map(|c| c.arg()).collect();
        let unwrapped = crate::transforms::unwrap_phase(&phase_rad);
        (mag, unwrapped.iter().map(|p| p.to_degrees()).collect())
    }

    /// Gain margin (dB), phase margin (degrees) and their crossover frequencies (`margin`).
    pub fn margin(&self) -> (f64, f64, f64, f64) {
        let omega = self.default_frequencies(4000);
        let h = self.response(&omega);
        let mag: Vec<f64> = h.iter().map(|c| c.norm()).collect();
        let phase = crate::transforms::unwrap_phase(&h.iter().map(|c| c.arg()).collect::<Vec<_>>());
        // phase crossover: phase crosses −180° → gain margin
        let mut gm = f64::INFINITY;
        let mut w_gm = f64::NAN;
        for i in 1..omega.len() {
            let (p0, p1) = (phase[i - 1] + PI, phase[i] + PI);
            if p0 * p1 <= 0.0 && p0 != p1 {
                let t = p0 / (p0 - p1);
                let w = omega[i - 1] + t * (omega[i] - omega[i - 1]);
                let m = mag[i - 1] + t * (mag[i] - mag[i - 1]);
                let candidate = -20.0 * m.max(1e-300).log10();
                if candidate < gm {
                    gm = candidate;
                    w_gm = w;
                }
            }
        }
        // gain crossover: |H| crosses 1 → phase margin
        let mut pm = f64::INFINITY;
        let mut w_pm = f64::NAN;
        for i in 1..omega.len() {
            let (m0, m1) = (mag[i - 1] - 1.0, mag[i] - 1.0);
            if m0 * m1 <= 0.0 && m0 != m1 {
                let t = m0 / (m0 - m1);
                let w = omega[i - 1] + t * (omega[i] - omega[i - 1]);
                let p = phase[i - 1] + t * (phase[i] - phase[i - 1]);
                let candidate = (p.to_degrees() + 180.0).rem_euclid(360.0);
                let candidate = if candidate > 180.0 { candidate - 360.0 } else { candidate };
                if candidate.abs() < pm.abs() {
                    pm = candidate;
                    w_pm = w;
                }
            }
        }
        (gm, pm, w_gm, w_pm)
    }

    /// Root locus (`rlocus`): closed-loop poles of `1 + k·H = 0` for each gain.
    pub fn rlocus(&self, gains: &[f64]) -> Vec<(f64, Vec<Complex64>)> {
        gains
            .iter()
            .map(|&k| {
                let scaled: Vec<f64> = self.num.iter().map(|c| c * k).collect();
                let closed = crate::numerics::polyadd(&self.den, &scaled);
                (k, polynomial_roots(&closed))
            })
            .collect()
    }

    /// Default root-locus gains (log-spaced 0..1000 with 0 first).
    pub fn default_gains(n: usize) -> Vec<f64> {
        let mut g = vec![0.0];
        g.extend((0..n.max(2)).map(|i| 1e-3 * (1e6f64).powf(i as f64 / (n.max(2) - 1) as f64)));
        g
    }
}

/// Nichols chart data: (phase degrees, magnitude dB) pairs.
pub fn nichols(tf: &TransferFunction, omega: &[f64]) -> Vec<(f64, f64)> {
    let (mag, phase) = tf.bode(omega);
    phase.into_iter().zip(mag).collect()
}

/// Nyquist data: real and imaginary parts of H for positive frequencies.
pub fn nyquist(tf: &TransferFunction, omega: &[f64]) -> Vec<(f64, f64)> {
    tf.response(omega).iter().map(|c| (c.re, c.im)).collect()
}

/// Second-order prototype `wn² / (s² + 2ζwn s + wn²)`.
pub fn second_order(wn: f64, zeta: f64) -> TransferFunction {
    TransferFunction::new(vec![wn * wn], vec![1.0, 2.0 * zeta * wn, wn * wn], None).unwrap()
}

/// Step-response characteristics (`stepinfo`): rise time 10–90%, settling time (2%), overshoot %, peak, peak time.
pub fn stepinfo(t: &[f64], y: &[f64]) -> (f64, f64, f64, f64, f64) {
    let n = t.len().min(y.len());
    if n < 3 {
        return (f64::NAN, f64::NAN, f64::NAN, f64::NAN, f64::NAN);
    }
    let final_value = y[n - 1];
    let (peak_idx, peak) = y.iter().enumerate().fold((0, f64::NEG_INFINITY), |acc, (i, v)| if *v > acc.1 { (i, *v) } else { acc });
    let overshoot = if final_value.abs() > 0.0 { ((peak - final_value) / final_value.abs() * 100.0).max(0.0) } else { 0.0 };
    let cross = |level: f64| -> f64 {
        for i in 1..n {
            if (y[i - 1] - level) * (y[i] - level) <= 0.0 && y[i] != y[i - 1] {
                let f = (level - y[i - 1]) / (y[i] - y[i - 1]);
                return t[i - 1] + f * (t[i] - t[i - 1]);
            }
        }
        f64::NAN
    };
    let rise = cross(0.9 * final_value) - cross(0.1 * final_value);
    let mut settle = t[n - 1];
    for i in (0..n).rev() {
        if (y[i] - final_value).abs() > 0.02 * final_value.abs() {
            settle = if i + 1 < n { t[i + 1] } else { t[n - 1] };
            break;
        }
        if i == 0 {
            settle = t[0];
        }
    }
    (rise, settle, overshoot, peak, t[peak_idx])
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn second_order_characteristics() {
        let g = second_order(2.0, 0.3);
        let d = g.damp();
        assert!(d.iter().all(|(_, wn, zeta, _)| (wn - 2.0).abs() < 1e-9 && (zeta - 0.3).abs() < 1e-9));
        assert!((g.dc_gain() - 1.0).abs() < 1e-12 && g.is_stable());
        let (t, y) = g.step(15.0, 3000).unwrap();
        let (rise, settle, overshoot, _, _) = stepinfo(&t, &y);
        let expected_overshoot = 100.0 * (-PI * 0.3 / (1.0 - 0.09f64).sqrt()).exp();
        assert!((overshoot - expected_overshoot).abs() < 1.0, "overshoot {overshoot} vs {expected_overshoot}");
        assert!(rise > 0.3 && rise < 1.2 && settle > 4.0 && settle < 8.0, "rise {rise} settle {settle}");
        let omega = g.default_frequencies(200);
        let (mag, phase) = g.bode(&omega);
        assert!(mag[0].abs() < 0.1 && phase[0].abs() < 5.0, "{} {}", mag[0], phase[0]);
        assert!(phase[phase.len() - 1] < -170.0 && mag[mag.len() - 1] < -30.0);
    }

    #[test]
    fn margins_and_root_locus() {
        // L(s) = 10 / (s (s+1)(s+5)): known gain margin 30/10 → 9.54 dB
        let l = TransferFunction::new(vec![10.0], vec![1.0, 6.0, 5.0, 0.0], None).unwrap();
        let (gm, pm, w_gm, _) = l.margin();
        assert!((gm - 9.54).abs() < 0.1, "gain margin {gm}");
        assert!((w_gm - 5f64.sqrt()).abs() < 0.05, "phase crossover {w_gm}");
        assert!(pm > 20.0 && pm < 40.0, "phase margin {pm}");
        let locus = l.rlocus(&[0.0, 3.0, 10.0]);
        assert!(locus[0].1.iter().any(|p| p.norm() < 1e-6));
        // at k = 3 the gain is 30 → marginal stability: poles on the imaginary axis
        assert!(locus[1].1.iter().any(|p| p.re.abs() < 1e-6 && (p.im.abs() - 5f64.sqrt()).abs() < 1e-6), "{:?}", locus[1].1);
        let closed = l.feedback(&TransferFunction::new(vec![1.0], vec![1.0], None).unwrap(), false).unwrap();
        assert!(closed.is_stable());
    }

    #[test]
    fn discretisation_round_trip_and_connections() {
        let g = TransferFunction::new(vec![1.0], vec![1.0, 1.0], None).unwrap();
        let gz = g.c2d(0.1, "tustin").unwrap();
        assert!(gz.is_discrete() && gz.is_stable());
        let back = gz.d2c().unwrap();
        assert!((back.num[back.num.len() - 1] - 1.0).abs() < 1e-9 && (back.den[1] - 1.0).abs() < 1e-9, "{back:?}");
        let zoh = g.c2d(0.1, "zoh").unwrap();
        let expected_pole = (-0.1f64).exp();
        assert!((zoh.poles()[0].re - expected_pole).abs() < 1e-9, "{:?}", zoh.poles());
        assert!((zoh.dc_gain() - 1.0).abs() < 1e-9);
        let (_, y) = g.step(5.0, 501).unwrap();
        assert!((y[500] - (1.0 - (-5f64).exp())).abs() < 1e-6, "{}", y[500]);
        let s = g.series(&g).unwrap();
        assert_eq!(s.den.len(), 3);
        let p = g.parallel(&g).unwrap();
        assert!((p.dc_gain() - 2.0).abs() < 1e-12);
        let cancel = TransferFunction::new(vec![1.0, 2.0], vec![1.0, 3.0, 2.0], None).unwrap();
        let m = cancel.minreal(1e-6);
        assert_eq!(m.den.len(), 2);
        assert!((m.poles()[0].re + 1.0).abs() < 1e-9);
        let ny = nyquist(&g, &[1.0]);
        assert!((ny[0].0 - 0.5).abs() < 1e-12 && (ny[0].1 + 0.5).abs() < 1e-12);
        assert_eq!(nichols(&g, &[1.0, 2.0]).len(), 2);
    }
}
