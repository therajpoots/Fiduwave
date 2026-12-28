//! Synthetic signals with known ground truth (I5): ECG (McSharry dynamical model),
//! PPG, EMG bursts, EDA with skin-conductance responses and respiration.

use crate::Rng;
use serde::{Deserialize, Serialize};
use std::f64::consts::PI;

#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct EcgParams {
    pub duration_s: f64,
    pub fs: f64,
    pub hr_bpm: f64,
    /// Standard deviation of the RR intervals in seconds (set by LF/HF modulation).
    pub lf_amplitude_s: f64,
    pub hf_amplitude_s: f64,
    pub respiration_hz: f64,
    pub noise_mv: f64,
    pub baseline_wander_mv: f64,
    pub mains_hz: Option<f64>,
    pub mains_mv: f64,
    pub seed: u64,
    /// Fraction of beats replaced by premature ectopic beats (0 = none).
    pub ectopic_fraction: f64,
}

impl Default for EcgParams {
    fn default() -> Self {
        EcgParams {
            duration_s: 300.0,
            fs: 250.0,
            hr_bpm: 70.0,
            lf_amplitude_s: 0.03,
            hf_amplitude_s: 0.04,
            respiration_hz: 0.25,
            noise_mv: 0.02,
            baseline_wander_mv: 0.1,
            mains_hz: None,
            mains_mv: 0.0,
            seed: 1,
            ectopic_fraction: 0.0,
        }
    }
}

#[derive(Debug, Clone, PartialEq, Serialize, Deserialize, Default)]
pub struct SyntheticEcg {
    pub ecg: Vec<f64>,
    pub fs: f64,
    pub r_peaks_idx: Vec<usize>,
    pub rr_ms: Vec<f64>,
    pub ectopic_idx: Vec<usize>,
}

/// RR interval sequence with LF (0.1 Hz) and HF (respiratory) modulation.
pub(crate) fn rr_sequence(p: &EcgParams, rng: &mut Rng) -> (Vec<f64>, Vec<bool>) {
    let mean_rr = 60.0 / p.hr_bpm;
    let n = (p.duration_s / mean_rr * 1.3) as usize + 10;
    let mut rr = Vec::with_capacity(n);
    let mut ectopic = Vec::with_capacity(n);
    let mut t = 0.0;
    let mut i = 0;
    while t < p.duration_s + 2.0 * mean_rr {
        let lf = p.lf_amplitude_s * (2.0 * PI * 0.1 * t).sin();
        let hf = p.hf_amplitude_s * (2.0 * PI * p.respiration_hz * t).sin();
        let mut v = (mean_rr + lf + hf + 0.005 * rng.normal()).max(0.3);
        let mut is_ectopic = false;
        if p.ectopic_fraction > 0.0 && rng.uniform() < p.ectopic_fraction && i > 2 {
            v *= 0.6; // premature beat
            is_ectopic = true;
        }
        rr.push(v);
        ectopic.push(is_ectopic);
        t += v;
        i += 1;
    }
    (rr, ectopic)
}

/// McSharry, Clifford, Tarassenko & Smith (2003) dynamical ECG model, integrated with RK4 at `fs`.
pub fn synthetic_ecg(p: &EcgParams) -> SyntheticEcg {
    let mut rng = Rng::new(p.seed);
    let (rr, ectopic_flags) = rr_sequence(p, &mut rng);
    let theta_i = [-PI / 3.0, -PI / 12.0, 0.0, PI / 12.0, PI / 2.0];
    let a_i = [1.2, -5.0, 30.0, -7.5, 0.75];
    let b_i = [0.25, 0.1, 0.1, 0.1, 0.4];
    let n = (p.duration_s * p.fs) as usize;
    let dt = 1.0 / p.fs;
    // start in the pause between two beats, not on top of an R wave
    let mut x = -1.0;
    let mut y = 0.0;
    let mut z = 0.0;
    let mut ecg = Vec::with_capacity(n);
    let mut peaks = Vec::new();
    let mut ectopic_idx = Vec::new();
    let mut beat = 0usize;
    let mut omega = 2.0 * PI / rr[0];
    let mut prev_theta = (y as f64).atan2(x);
    let z0 = |t: f64| 0.005 * (2.0 * PI * p.respiration_hz * t).sin();
    let deriv = |x: f64, y: f64, z: f64, t: f64, omega: f64| -> (f64, f64, f64) {
        let alpha = 1.0 - (x * x + y * y).sqrt();
        let theta = y.atan2(x);
        let dx = alpha * x - omega * y;
        let dy = alpha * y + omega * x;
        let mut dz = 0.0;
        for k in 0..5 {
            let mut dtheta = theta - theta_i[k];
            dtheta = (dtheta + PI).rem_euclid(2.0 * PI) - PI;
            dz -= a_i[k] * dtheta * (-dtheta * dtheta / (2.0 * b_i[k] * b_i[k])).exp();
        }
        dz -= z - z0(t);
        (dx, dy, dz)
    };
    for i in 0..n {
        let t = i as f64 * dt;
        let (k1x, k1y, k1z) = deriv(x, y, z, t, omega);
        let (k2x, k2y, k2z) = deriv(x + 0.5 * dt * k1x, y + 0.5 * dt * k1y, z + 0.5 * dt * k1z, t + 0.5 * dt, omega);
        let (k3x, k3y, k3z) = deriv(x + 0.5 * dt * k2x, y + 0.5 * dt * k2y, z + 0.5 * dt * k2z, t + 0.5 * dt, omega);
        let (k4x, k4y, k4z) = deriv(x + dt * k3x, y + dt * k3y, z + dt * k3z, t + dt, omega);
        x += dt / 6.0 * (k1x + 2.0 * k2x + 2.0 * k3x + k4x);
        y += dt / 6.0 * (k1y + 2.0 * k2y + 2.0 * k3y + k4y);
        z += dt / 6.0 * (k1z + 2.0 * k2z + 2.0 * k3z + k4z);
        let theta = y.atan2(x);
        // R peak when the phase crosses 0 upward
        if prev_theta < 0.0 && theta >= 0.0 && i > 0 {
            peaks.push(i);
            if ectopic_flags.get(beat).copied().unwrap_or(false) {
                ectopic_idx.push(i);
            }
            beat += 1;
            if beat < rr.len() {
                omega = 2.0 * PI / rr[beat];
            }
        }
        prev_theta = theta;
        ecg.push(z);
    }
    // scale to about 1 mV R amplitude and add noise, wander and hum
    let zmax = ecg.iter().cloned().fold(f64::NEG_INFINITY, f64::max);
    let zmin = ecg.iter().cloned().fold(f64::INFINITY, f64::min);
    let scale = if zmax > zmin { 1.6 / (zmax - zmin) } else { 1.0 };
    let rest = -zmin * scale - 0.4;
    for (i, v) in ecg.iter_mut().enumerate() {
        let t = i as f64 * dt;
        // breathing turns the heart a little (the beats grow and shrink) and moves the electrodes (the
        // baseline sways); the skin adds a drift that is slower still
        let breath = (2.0 * PI * p.respiration_hz * t).sin();
        *v = rest + *v * scale * (1.0 + 0.05 * breath);
        *v += p.noise_mv * rng.normal();
        *v += p.baseline_wander_mv * (0.8 * breath + 0.4 * (2.0 * PI * 0.03 * t).sin());
        if let Some(mh) = p.mains_hz {
            *v += p.mains_mv * (2.0 * PI * mh * t).sin();
        }
    }
    let rr_ms: Vec<f64> = peaks.windows(2).map(|w| (w[1] - w[0]) as f64 / p.fs * 1000.0).collect();
    SyntheticEcg { ecg, fs: p.fs, r_peaks_idx: peaks, rr_ms, ectopic_idx }
}

#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct PpgParams {
    pub duration_s: f64,
    pub fs: f64,
    pub hr_bpm: f64,
    pub hrv_s: f64,
    pub noise: f64,
    pub seed: u64,
}

impl Default for PpgParams {
    fn default() -> Self {
        PpgParams { duration_s: 120.0, fs: 100.0, hr_bpm: 72.0, hrv_s: 0.03, noise: 0.02, seed: 2 }
    }
}

/// PPG as a train of double-Gaussian pulses (systolic peak + dicrotic notch) with ground-truth pulse peaks.
pub fn synthetic_ppg(p: &PpgParams) -> (Vec<f64>, Vec<usize>) {
    let mut rng = Rng::new(p.seed);
    let n = (p.duration_s * p.fs) as usize;
    let mut sig = vec![0.0; n];
    let mut peaks = Vec::new();
    let mut t_beat = 0.5;
    while t_beat < p.duration_s {
        let rr = (60.0 / p.hr_bpm + p.hrv_s * rng.normal()).max(0.3);
        let c = (t_beat * p.fs) as usize;
        if c < n {
            peaks.push(c);
        }
        let start = ((t_beat - 0.3) * p.fs).max(0.0) as usize;
        let end = (((t_beat + 0.8) * p.fs) as usize).min(n);
        for i in start..end {
            let dt = i as f64 / p.fs - t_beat;
            sig[i] += (-(dt * dt) / (2.0 * 0.07f64.powi(2))).exp() + 0.35 * (-((dt - 0.28).powi(2)) / (2.0 * 0.09f64.powi(2))).exp();
        }
        t_beat += rr;
    }
    for v in sig.iter_mut() {
        *v += p.noise * rng.normal();
    }
    (sig, peaks)
}

#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct EmgParams {
    pub duration_s: f64,
    pub fs: f64,
    pub burst_on_s: f64,
    pub burst_off_s: f64,
    pub amplitude_mv: f64,
    pub noise_mv: f64,
    /// Share by which all frequencies have fallen at the end, as in a muscle that tires.
    pub fatigue: f64,
    pub seed: u64,
}

impl Default for EmgParams {
    fn default() -> Self {
        EmgParams { duration_s: 20.0, fs: 1000.0, burst_on_s: 1.0, burst_off_s: 1.5, amplitude_mv: 0.5, noise_mv: 0.01, fatigue: 0.0, seed: 3 }
    }
}

/// Surface-EMG-like bursts: noise with the spectrum of a muscle under the skin (most power between
/// 40 and 160 Hz), gated on and off; returns onsets/offsets in seconds.
pub fn synthetic_emg(p: &EmgParams) -> (Vec<f64>, Vec<(f64, f64)>) {
    use fiduwave_dsp::iir::{FilterKind, butter, sosfilt};
    let mut rng = Rng::new(p.seed);
    let n = (p.duration_s * p.fs) as usize;
    let raw: Vec<f64> = (0..n + 4).map(|_| rng.normal()).collect();
    let (rise, fall) = (butter(1, FilterKind::Highpass, &[60.0], p.fs).unwrap(), butter(1, FilterKind::Lowpass, &[120.0], p.fs).unwrap());
    let shaped = sosfilt(&fall, &sosfilt(&fall, &sosfilt(&rise, &raw)));
    let sd = fiduwave_dsp::stats::std(&shaped, 0).max(1e-12);
    // a tired muscle: the same noise, played more and more slowly
    let mut at: f64 = 1.0;
    let band: Vec<f64> = (0..n)
        .map(|i| {
            let (k, u) = (at as usize, at.fract());
            let [a, b, c, d] = [k - 1, k, k + 1, k + 2].map(|j| shaped.get(j).copied().unwrap_or(0.0));
            at += 1.0 - p.fatigue * i as f64 / n as f64;
            (b + 0.5 * u * (c - a + u * (2.0 * a - 5.0 * b + 4.0 * c - d + u * (3.0 * (b - c) + d - a)))) / sd
        })
        .collect();
    let mut sig = vec![0.0; n];
    let mut bursts = Vec::new();
    let mut t = 1.0;
    while t + p.burst_on_s < p.duration_s {
        bursts.push((t, t + p.burst_on_s));
        let a = (t * p.fs) as usize;
        let b = ((t + p.burst_on_s) * p.fs) as usize;
        for i in a..b.min(n) {
            // smooth ramp at the burst edges
            let ramp = (((i - a) as f64 / (0.05 * p.fs)).min(1.0)).min(((b - i) as f64 / (0.05 * p.fs)).min(1.0));
            sig[i] = p.amplitude_mv * band[i] * ramp;
        }
        t += p.burst_on_s + p.burst_off_s;
    }
    for (i, v) in sig.iter_mut().enumerate() {
        *v += p.noise_mv * band[i] * 0.5 + p.noise_mv * 0.2 * rng.normal();
    }
    (sig, bursts)
}

/// EDA: tonic level with slow drift plus skin-conductance responses at given times; returns the SCR times.
pub fn synthetic_eda(duration_s: f64, fs: f64, scr_every_s: f64, seed: u64) -> (Vec<f64>, Vec<f64>) {
    let mut rng = Rng::new(seed);
    let n = (duration_s * fs) as usize;
    let mut sig: Vec<f64> = (0..n).map(|i| 5.0 + 0.3 * (2.0 * PI * 0.005 * i as f64 / fs).sin()).collect();
    let mut scrs = Vec::new();
    let mut t = 5.0;
    while t < duration_s - 10.0 {
        scrs.push(t);
        let start = (t * fs) as usize;
        for i in start..n {
            let dt = (i - start) as f64 / fs;
            sig[i] += 0.5 * (1.0 - (-dt / 0.75).exp()) * (-dt / 4.0).exp();
        }
        t += scr_every_s + 2.0 * rng.normal().abs();
    }
    for v in sig.iter_mut() {
        *v += 0.005 * rng.normal();
    }
    (sig, scrs)
}

/// Respiration: a sinusoid with slowly varying rate and amplitude.
pub fn synthetic_respiration(duration_s: f64, fs: f64, rate_hz: f64, seed: u64) -> Vec<f64> {
    let mut rng = Rng::new(seed);
    let n = (duration_s * fs) as usize;
    let mut phase = 0.0;
    (0..n)
        .map(|i| {
            let t = i as f64 / fs;
            let rate = rate_hz * (1.0 + 0.1 * (2.0 * PI * 0.01 * t).sin());
            phase += 2.0 * PI * rate / fs;
            phase.sin() * (1.0 + 0.1 * (2.0 * PI * 0.02 * t).sin()) + 0.02 * rng.normal()
        })
        .collect()
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn ecg_has_expected_beat_count_and_amplitude() {
        let s = synthetic_ecg(&EcgParams { duration_s: 60.0, fs: 250.0, hr_bpm: 60.0, noise_mv: 0.0, ..Default::default() });
        assert_eq!(s.ecg.len(), 15000);
        assert!((s.r_peaks_idx.len() as i64 - 60).abs() <= 2, "beats {}", s.r_peaks_idx.len());
        let mx = s.ecg.iter().cloned().fold(f64::NEG_INFINITY, f64::max);
        assert!(mx > 0.9 && mx < 1.4);
        // R peaks sit at local maxima of the clean signal (within 2 samples)
        for &p in s.r_peaks_idx.iter().skip(1).take(10) {
            let local = fiduwave_dsp::peaks::argmax_in(&s.ecg, p - 10, p + 10);
            assert!(local.abs_diff(p) <= 2, "peak {p} vs local max {local}");
        }
    }

    #[test]
    fn deterministic() {
        let a = synthetic_ecg(&EcgParams { duration_s: 10.0, ..Default::default() });
        let b = synthetic_ecg(&EcgParams { duration_s: 10.0, ..Default::default() });
        assert_eq!(a.ecg, b.ecg);
    }
}
