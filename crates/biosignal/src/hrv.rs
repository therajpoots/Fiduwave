//! Heart rate variability: RR series, artifact cleaning, time, frequency and nonlinear measures,
//! and a rhythm estimate for the validity rules.

use fiduwave_dsp::fir::Window;
use fiduwave_dsp::interp::{Interpolation, interpolate};
use fiduwave_dsp::spectral::{Detrend, Scaling, Spectrum, welch};
use fiduwave_dsp::{DspError, DspResult};
use fiduwave_signal_model::{Rhythm, mean, median, std_sample};
use serde::{Deserialize, Serialize};
use std::collections::BTreeMap;

/// Beat-to-beat intervals with their times (time of the second beat of each pair).
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize, Default)]
pub struct RrSeries {
    pub t_s: Vec<f64>,
    pub rr_ms: Vec<f64>,
    /// Percentage of intervals flagged as artifacts by the cleaning step.
    pub corrected_pct: f64,
    pub n_removed: usize,
    pub n_interpolated: usize,
    pub rhythm: Rhythm,
    /// Duration covered by the series in seconds.
    pub duration_s: f64,
}

impl RrSeries {
    pub fn from_peaks(peaks: &[usize], fs: f64) -> RrSeries {
        let mut t_s = Vec::new();
        let mut rr_ms = Vec::new();
        for w in peaks.windows(2) {
            t_s.push(w[1] as f64 / fs);
            rr_ms.push((w[1] - w[0]) as f64 / fs * 1000.0);
        }
        let duration = if peaks.len() >= 2 { (peaks[peaks.len() - 1] - peaks[0]) as f64 / fs } else { 0.0 };
        RrSeries { t_s, rr_ms, corrected_pct: 0.0, n_removed: 0, n_interpolated: 0, rhythm: Rhythm::Unknown, duration_s: duration }
    }

    pub fn from_intervals(rr_ms: &[f64]) -> RrSeries {
        let mut t = 0.0;
        let mut t_s = Vec::with_capacity(rr_ms.len());
        for &rr in rr_ms {
            t += rr / 1000.0;
            t_s.push(t);
        }
        RrSeries { t_s, rr_ms: rr_ms.to_vec(), duration_s: t, ..Default::default() }
    }

    pub fn len(&self) -> usize {
        self.rr_ms.len()
    }

    pub fn is_empty(&self) -> bool {
        self.rr_ms.is_empty()
    }
}

#[derive(Debug, Clone, Copy, PartialEq, Eq, Serialize, Deserialize)]
#[serde(rename_all = "snake_case")]
pub enum ArtifactDetection {
    /// Interval differs by more than `threshold` (fraction) from the previous one (Malik rule, 0.2).
    Malik,
    /// Interval differs from the local median (11 beats) by more than `threshold` seconds (Kubios-style, 0.25 s).
    LocalMedian,
    /// Physiological limits only (300–2000 ms).
    LimitsOnly,
}

#[derive(Debug, Clone, Copy, PartialEq, Eq, Serialize, Deserialize)]
#[serde(rename_all = "snake_case")]
pub enum Correction {
    Interpolate,
    Remove,
    None,
}

#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct CleanParams {
    pub detection: ArtifactDetection,
    pub threshold: f64,
    pub correction: Correction,
    pub min_rr_ms: f64,
    pub max_rr_ms: f64,
}

impl Default for CleanParams {
    fn default() -> Self {
        CleanParams {
            detection: ArtifactDetection::LocalMedian,
            threshold: 0.25,
            correction: Correction::Interpolate,
            min_rr_ms: 300.0,
            max_rr_ms: 2000.0,
        }
    }
}

/// Flag artifacts; returns a boolean mask (true = artifact).
pub fn flag_artifacts(rr: &RrSeries, p: &CleanParams) -> Vec<bool> {
    let n = rr.len();
    let mut flags = vec![false; n];
    for i in 0..n {
        if rr.rr_ms[i] < p.min_rr_ms || rr.rr_ms[i] > p.max_rr_ms || !rr.rr_ms[i].is_finite() {
            flags[i] = true;
        }
    }
    match p.detection {
        ArtifactDetection::LimitsOnly => {}
        ArtifactDetection::Malik => {
            for i in 1..n {
                let prev = rr.rr_ms[i - 1];
                if prev > 0.0 && (rr.rr_ms[i] - prev).abs() > p.threshold * prev {
                    flags[i] = true;
                }
            }
        }
        ArtifactDetection::LocalMedian => {
            let half = 5;
            for i in 0..n {
                let a = i.saturating_sub(half);
                let b = (i + half + 1).min(n);
                let local: Vec<f64> = rr.rr_ms[a..b].iter().copied().filter(|v| v.is_finite()).collect();
                let med = median(&local);
                if (rr.rr_ms[i] - med).abs() > p.threshold * 1000.0 {
                    flags[i] = true;
                }
            }
        }
    }
    flags
}

/// Clean the series, recording what was changed (C2, ECG-013).
pub fn clean(rr: &RrSeries, p: &CleanParams) -> DspResult<RrSeries> {
    let flags = flag_artifacts(rr, p);
    let n_flagged = flags.iter().filter(|f| **f).count();
    let pct = if rr.is_empty() { 0.0 } else { 100.0 * n_flagged as f64 / rr.len() as f64 };
    let mut out = rr.clone();
    out.corrected_pct = pct;
    match p.correction {
        Correction::None => {}
        Correction::Remove => {
            out.t_s = rr.t_s.iter().zip(&flags).filter(|(_, f)| !**f).map(|(t, _)| *t).collect();
            out.rr_ms = rr.rr_ms.iter().zip(&flags).filter(|(_, f)| !**f).map(|(v, _)| *v).collect();
            out.n_removed = n_flagged;
        }
        Correction::Interpolate => {
            let good_t: Vec<f64> = rr.t_s.iter().zip(&flags).filter(|(_, f)| !**f).map(|(t, _)| *t).collect();
            let good_v: Vec<f64> = rr.rr_ms.iter().zip(&flags).filter(|(_, f)| !**f).map(|(v, _)| *v).collect();
            if good_t.len() < 2 {
                return Err(DspError::TooShort { needed: 2, got: good_t.len() });
            }
            let bad_t: Vec<f64> = rr.t_s.iter().zip(&flags).filter(|(_, f)| **f).map(|(t, _)| *t).collect();
            if !bad_t.is_empty() {
                let filled = interpolate(&good_t, &good_v, &bad_t, Interpolation::MonotoneCubic)?;
                let mut k = 0;
                for i in 0..rr.len() {
                    if flags[i] {
                        out.rr_ms[i] = filled[k];
                        k += 1;
                    }
                }
            }
            out.n_interpolated = n_flagged;
        }
    }
    Ok(out)
}

/// Time-domain HRV (NeuroKit2 / Kubios definitions; SDNN with ddof = 1).
pub fn time_domain(rr: &RrSeries) -> BTreeMap<String, f64> {
    let x = &rr.rr_ms;
    let mut out = BTreeMap::new();
    if x.len() < 2 {
        return out;
    }
    let diff: Vec<f64> = x.windows(2).map(|w| w[1] - w[0]).collect();
    let rmssd = (diff.iter().map(|d| d * d).sum::<f64>() / diff.len() as f64).sqrt();
    let nn50 = diff.iter().filter(|d| d.abs() > 50.0).count();
    let nn20 = diff.iter().filter(|d| d.abs() > 20.0).count();
    out.insert("mean_rr".into(), mean(x));
    out.insert("median_rr".into(), median(x));
    out.insert("sdnn".into(), std_sample(x));
    out.insert("rmssd".into(), rmssd);
    out.insert("sdsd".into(), std_sample(&diff));
    out.insert("pnn50".into(), 100.0 * nn50 as f64 / diff.len() as f64);
    out.insert("pnn20".into(), 100.0 * nn20 as f64 / diff.len() as f64);
    out.insert("cvnn".into(), std_sample(x) / mean(x));
    out.insert("mean_hr".into(), mean(&x.iter().map(|v| 60000.0 / v).collect::<Vec<_>>()));
    out.insert("min_rr".into(), x.iter().cloned().fold(f64::INFINITY, f64::min));
    out.insert("max_rr".into(), x.iter().cloned().fold(f64::NEG_INFINITY, f64::max));
    out.insert("n_intervals".into(), x.len() as f64);
    out
}

#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct FrequencyParams {
    pub interpolation_hz: f64,
    pub interpolation: Interpolation,
    pub welch_window_s: f64,
    pub detrend: Detrend,
    pub ulf: (f64, f64),
    pub vlf: (f64, f64),
    pub lf: (f64, f64),
    pub hf: (f64, f64),
    pub include_ulf: bool,
}

impl Default for FrequencyParams {
    fn default() -> Self {
        FrequencyParams {
            interpolation_hz: 4.0,
            interpolation: Interpolation::MonotoneCubic,
            welch_window_s: 120.0,
            detrend: Detrend::Constant,
            ulf: (0.0, 0.0033),
            vlf: (0.0033, 0.04),
            lf: (0.04, 0.15),
            hf: (0.15, 0.4),
            include_ulf: false,
        }
    }
}

/// Frequency-domain HRV: interpolate, remove the mean, Welch PSD, integrate bands (trapezoid).
pub fn frequency_domain(rr: &RrSeries, p: &FrequencyParams) -> DspResult<(BTreeMap<String, f64>, Spectrum)> {
    if rr.len() < 4 {
        return Err(DspError::TooShort { needed: 4, got: rr.len() });
    }
    let fi = p.interpolation_hz;
    let t0 = rr.t_s[0];
    let t1 = rr.t_s[rr.len() - 1];
    let n = ((t1 - t0) * fi).floor() as usize;
    if n < 8 {
        return Err(DspError::TooShort { needed: 8, got: n });
    }
    let grid: Vec<f64> = (0..n).map(|i| t0 + i as f64 / fi).collect();
    let series = interpolate(&rr.t_s, &rr.rr_ms, &grid, p.interpolation)?;
    let m = mean(&series);
    let series: Vec<f64> = series.iter().map(|v| v - m).collect();
    let nperseg = ((p.welch_window_s * fi).round() as usize).max(8).min(series.len());
    let spec = welch(&series, fi, Window::Hann, nperseg, Some(nperseg / 2), None, p.detrend, Scaling::Density)?;
    let mut out = BTreeMap::new();
    let vlf = spec.band_power(p.vlf.0, p.vlf.1);
    let lf = spec.band_power(p.lf.0, p.lf.1);
    let hf = spec.band_power(p.hf.0, p.hf.1);
    if p.include_ulf {
        out.insert("ulf".into(), spec.band_power(p.ulf.0, p.ulf.1));
    }
    out.insert("vlf".into(), vlf);
    out.insert("lf".into(), lf);
    out.insert("hf".into(), hf);
    out.insert("lf_hf".into(), if hf > 0.0 { lf / hf } else { f64::NAN });
    out.insert("lf_nu".into(), if lf + hf > 0.0 { 100.0 * lf / (lf + hf) } else { f64::NAN });
    out.insert("hf_nu".into(), if lf + hf > 0.0 { 100.0 * hf / (lf + hf) } else { f64::NAN });
    out.insert("total_power".into(), vlf + lf + hf + if p.include_ulf { out["ulf"] } else { 0.0 });
    if let Some(f) = spec.peak_frequency(p.lf.0, p.lf.1) {
        out.insert("lf_peak_hz".into(), f);
    }
    if let Some(f) = spec.peak_frequency(p.hf.0, p.hf.1) {
        out.insert("hf_peak_hz".into(), f);
    }
    out.insert("frequency_resolution_hz".into(), spec.resolution_hz);
    Ok((out, spec))
}

#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct NonlinearParams {
    pub sampen_m: usize,
    /// Tolerance as a fraction of the sample standard deviation.
    pub sampen_r: f64,
}

impl Default for NonlinearParams {
    fn default() -> Self {
        NonlinearParams { sampen_m: 2, sampen_r: 0.2 }
    }
}

/// Sample entropy (Richman & Moorman) with Chebyshev distance.
pub fn sample_entropy(x: &[f64], m: usize, r: f64) -> f64 {
    fiduwave_dsp::nonlinear::sample_entropy(x, m, r)
}

/// Nonlinear HRV: Poincaré SD1/SD2 and sample entropy.
pub fn nonlinear(rr: &RrSeries, p: &NonlinearParams) -> BTreeMap<String, f64> {
    let x = &rr.rr_ms;
    let mut out = BTreeMap::new();
    if x.len() < 3 {
        return out;
    }
    let diff: Vec<f64> = x.windows(2).map(|w| w[1] - w[0]).collect();
    let var_diff = std_sample(&diff).powi(2);
    let var_rr = std_sample(x).powi(2);
    let sd1 = (var_diff / 2.0).sqrt();
    let sd2 = (2.0 * var_rr - var_diff / 2.0).max(0.0).sqrt();
    out.insert("sd1".into(), sd1);
    out.insert("sd2".into(), sd2);
    out.insert("sd1_sd2".into(), if sd2 > 0.0 { sd1 / sd2 } else { f64::NAN });
    out.insert("ellipse_area".into(), std::f64::consts::PI * sd1 * sd2);
    let r = p.sampen_r * std_sample(x);
    out.insert("sampen".into(), sample_entropy(x, p.sampen_m, r));
    out.insert("sampen_m".into(), p.sampen_m as f64);
    out.insert("sampen_r_fraction".into(), p.sampen_r);
    out
}

/// Rhythm estimate for rule ECG-003.
///
/// Uses rhythm annotations when `af_intervals` overlap the series; otherwise an RR-irregularity
/// heuristic (normalised RMSSD and Shannon entropy of the RR histogram, after Dash et al. 2009)
/// and the ectopic fraction from the Malik rule.
pub fn estimate_rhythm(rr: &RrSeries, af_intervals: &[(f64, f64)]) -> (Rhythm, BTreeMap<String, f64>) {
    let mut facts = BTreeMap::new();
    if rr.len() < 10 {
        return (Rhythm::Unknown, facts);
    }
    let t0 = rr.t_s[0];
    let t1 = rr.t_s[rr.len() - 1];
    let af_overlap: f64 = af_intervals.iter().map(|&(a, b)| (b.min(t1) - a.max(t0)).max(0.0)).sum();
    let af_fraction = af_overlap / (t1 - t0).max(1e-9);
    facts.insert("annotated_af_fraction".into(), af_fraction);
    let malik = flag_artifacts(rr, &CleanParams { detection: ArtifactDetection::Malik, threshold: 0.2, ..Default::default() });
    let ectopic_fraction = malik.iter().filter(|f| **f).count() as f64 / rr.len() as f64;
    facts.insert("ectopic_fraction".into(), ectopic_fraction);
    let x = &rr.rr_ms;
    let diff: Vec<f64> = x.windows(2).map(|w| w[1] - w[0]).collect();
    let rmssd = (diff.iter().map(|d| d * d).sum::<f64>() / diff.len() as f64).sqrt();
    let n_rmssd = rmssd / mean(x);
    facts.insert("normalised_rmssd".into(), n_rmssd);
    // Shannon entropy of a 16-bin histogram of RR (normalised to 0..1)
    let (mn, mx) = (x.iter().cloned().fold(f64::INFINITY, f64::min), x.iter().cloned().fold(f64::NEG_INFINITY, f64::max));
    let mut hist = [0usize; 16];
    for v in x {
        let b = if mx > mn { (((v - mn) / (mx - mn)) * 16.0).floor().clamp(0.0, 15.0) as usize } else { 0 };
        hist[b] += 1;
    }
    let n = x.len() as f64;
    let entropy: f64 = hist
        .iter()
        .filter(|&&c| c > 0)
        .map(|&c| {
            let p = c as f64 / n;
            -p * p.ln()
        })
        .sum::<f64>()
        / 16f64.ln();
    facts.insert("rr_shannon_entropy".into(), entropy);
    let rhythm = if af_fraction > 0.1 {
        Rhythm::AtrialFibrillationSuspected
    } else if n_rmssd > 0.1 && entropy > 0.7 {
        Rhythm::AtrialFibrillationSuspected
    } else if ectopic_fraction > 0.2 {
        Rhythm::FrequentEctopy
    } else {
        Rhythm::Sinus
    };
    (rhythm, facts)
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn time_domain_definitions() {
        let rr = RrSeries::from_intervals(&[800.0, 820.0, 790.0, 900.0, 810.0]);
        let td = time_domain(&rr);
        let diffs = [20.0f64, -30.0, 110.0, -90.0];
        let rmssd = (diffs.iter().map(|d| d * d).sum::<f64>() / 4.0).sqrt();
        assert!((td["rmssd"] - rmssd).abs() < 1e-12);
        assert!((td["pnn50"] - 50.0).abs() < 1e-12);
        assert!((td["mean_rr"] - 824.0).abs() < 1e-12);
    }

    #[test]
    fn cleaning_interpolates_outliers() {
        let mut v = vec![800.0; 40];
        v[20] = 1500.0;
        let rr = RrSeries::from_intervals(&v);
        let c = clean(&rr, &CleanParams::default()).unwrap();
        assert!((c.rr_ms[20] - 800.0).abs() < 1e-9);
        assert!((c.corrected_pct - 2.5).abs() < 1e-9);
    }

    #[test]
    fn sampen_of_regular_series_is_low() {
        let x: Vec<f64> = (0..200).map(|i| ((i % 4) as f64) * 10.0).collect();
        let s = sample_entropy(&x, 2, 0.2 * std_sample(&x));
        assert!(s < 0.1, "sampen {s}");
    }

    #[test]
    fn rhythm_heuristic_flags_irregular_series() {
        let mut rng = crate::Rng::new(5);
        let regular: Vec<f64> = (0..120).map(|i| 850.0 + 20.0 * ((i as f64) * 0.3).sin() + 3.0 * rng.normal()).collect();
        let (r, _) = estimate_rhythm(&RrSeries::from_intervals(&regular), &[]);
        assert_eq!(r, Rhythm::Sinus);
        let irregular: Vec<f64> = (0..120).map(|_| 500.0 + 500.0 * rng.uniform()).collect();
        let (r, _) = estimate_rhythm(&RrSeries::from_intervals(&irregular), &[]);
        assert_eq!(r, Rhythm::AtrialFibrillationSuspected);
    }
}
