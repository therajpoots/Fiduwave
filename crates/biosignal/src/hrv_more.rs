//! HRV pack extensions: geometric measures (triangular index, TINN), extended nonlinear
//! measures (DFA α1/α2, ApEn, permutation entropy, Lempel–Ziv, multiscale entropy), time-varying
//! HRV, long-term (24 h) measures, Lomb–Scargle spectral HRV and respiratory sinus arrhythmia.

use crate::hrv::RrSeries;
use fiduwave_dsp::nonlinear;
use fiduwave_dsp::psd::lomb_scargle;
use fiduwave_dsp::spectral::Spectrum;
use fiduwave_dsp::stats;
use fiduwave_dsp::{DspError, DspResult};
use std::collections::BTreeMap;

/// HRV triangular index and TINN from the RR histogram with 1/128 s (7.8125 ms) bins, as in
/// the Task Force (1996) definitions.
pub fn geometric(rr: &RrSeries) -> BTreeMap<String, f64> {
    let mut out = BTreeMap::new();
    let x = &rr.rr_ms;
    if x.len() < 20 {
        return out;
    }
    let bin = 1000.0 / 128.0;
    let lo = (stats::min(x) / bin).floor() * bin;
    let hi = (stats::max(x) / bin).ceil() * bin;
    let n_bins = (((hi - lo) / bin).round() as usize).max(1);
    let (edges, counts) = stats::histogram(x, n_bins, Some((lo, hi)));
    let peak = counts.iter().copied().max().unwrap_or(1) as f64;
    out.insert("triangular_index".into(), x.len() as f64 / peak.max(1.0));
    // TINN: baseline width of the triangle fitted by least squares to the histogram
    let peak_idx = counts.iter().enumerate().max_by_key(|(_, c)| **c).map(|(i, _)| i).unwrap_or(0);
    let centres: Vec<f64> = (0..n_bins).map(|i| 0.5 * (edges[i] + edges[i + 1])).collect();
    let xp = centres[peak_idx];
    let mut best = (f64::INFINITY, lo, hi);
    for m_i in 0..peak_idx {
        for n_i in peak_idx + 1..n_bins {
            let (m, nn) = (centres[m_i], centres[n_i]);
            let mut err = 0.0;
            for i in 0..n_bins {
                let c = centres[i];
                let tri = if c <= m || c >= nn {
                    0.0
                } else if c <= xp {
                    peak * (c - m) / (xp - m)
                } else {
                    peak * (nn - c) / (nn - xp)
                };
                err += (counts[i] as f64 - tri).powi(2);
            }
            if err < best.0 {
                best = (err, m, nn);
            }
        }
    }
    out.insert("tinn_ms".into(), best.2 - best.1);
    out.insert("histogram_bins".into(), n_bins as f64);
    out
}

/// Extended nonlinear HRV measures.
pub fn nonlinear_extended(rr: &RrSeries) -> BTreeMap<String, f64> {
    let mut out = BTreeMap::new();
    let x = &rr.rr_ms;
    if x.len() < 50 {
        return out;
    }
    let sd = stats::std(x, 1);
    if let Ok((alpha, a1, a2, _, _)) = nonlinear::dfa(x, 4, (x.len() / 4).max(16)) {
        out.insert("dfa_alpha".into(), alpha);
        out.insert("dfa_alpha1".into(), a1);
        out.insert("dfa_alpha2".into(), a2);
    }
    out.insert("apen".into(), nonlinear::approximate_entropy(x, 2, 0.2 * sd));
    out.insert("sampen".into(), nonlinear::sample_entropy(x, 2, 0.2 * sd));
    out.insert("permutation_entropy".into(), nonlinear::permutation_entropy(x, 3, 1));
    out.insert("shannon_entropy".into(), nonlinear::shannon_entropy(x, 16));
    out.insert("lempel_ziv".into(), nonlinear::lempel_ziv(x));
    out.insert("hurst".into(), nonlinear::hurst_rs(x));
    out.insert("higuchi_fd".into(), nonlinear::higuchi_fd(x, 10));
    let (dl, lam, _) = nonlinear::recurrence_quantification(x, 3, 1, 0.2, 1500);
    out.insert("rqa_determinism".into(), dl);
    out.insert("rqa_laminarity".into(), lam);
    out
}

/// Multiscale entropy curve (Costa et al. 2002) for scales 1..=max_scale.
pub fn multiscale_entropy(rr: &RrSeries, max_scale: usize) -> Vec<f64> {
    nonlinear::multiscale_entropy(&rr.rr_ms, 2, 0.15, max_scale)
}

/// Time-varying HRV in sliding windows: `(window_centre_s, rmssd_ms, sdnn_ms, mean_hr_bpm, pnn50)`.
pub fn time_varying(rr: &RrSeries, window_s: f64, step_s: f64) -> Vec<(f64, f64, f64, f64, f64)> {
    let mut out = Vec::new();
    if rr.t_s.is_empty() {
        return out;
    }
    let end = rr.t_s[rr.t_s.len() - 1];
    let mut start = rr.t_s[0];
    while start + window_s <= end + 1e-9 {
        let idx: Vec<usize> = (0..rr.len()).filter(|&i| rr.t_s[i] >= start && rr.t_s[i] < start + window_s).collect();
        if idx.len() >= 5 {
            let seg: Vec<f64> = idx.iter().map(|&i| rr.rr_ms[i]).collect();
            let d: Vec<f64> = seg.windows(2).map(|w| w[1] - w[0]).collect();
            let rmssd = (d.iter().map(|v| v * v).sum::<f64>() / d.len().max(1) as f64).sqrt();
            let pnn50 = 100.0 * d.iter().filter(|v| v.abs() > 50.0).count() as f64 / d.len().max(1) as f64;
            out.push((start + window_s / 2.0, rmssd, stats::std(&seg, 1), 60000.0 / stats::mean(&seg), pnn50));
        }
        start += step_s.max(1.0);
    }
    out
}

/// Long-term measures for recordings of hours: SDANN and SDNN index over 5-min segments, plus
/// ULF/VLF power from the Lomb–Scargle periodogram of the full series.
pub fn long_term(rr: &RrSeries) -> DspResult<BTreeMap<String, f64>> {
    let mut out = BTreeMap::new();
    let duration = rr.t_s.last().copied().unwrap_or(0.0) - rr.t_s.first().copied().unwrap_or(0.0);
    if duration < 1800.0 {
        return Err(DspError::InvalidArgument("long-term HRV needs at least 30 minutes".into()));
    }
    let tv = time_varying(rr, 300.0, 300.0);
    let means: Vec<f64> = tv.iter().map(|w| 60000.0 / w.3).collect();
    let sdnns: Vec<f64> = tv.iter().map(|w| w.2).collect();
    out.insert("sdann_ms".into(), stats::std(&means, 1));
    out.insert("sdnn_index_ms".into(), stats::mean(&sdnns));
    out.insert("n_5min_segments".into(), tv.len() as f64);
    let (facts, _) = spectral_lomb(rr, 0.0001, 0.5, 0.0001)?;
    for k in ["ulf_power", "vlf_power", "lf_power", "hf_power"] {
        if let Some(v) = facts.get(k) {
            out.insert(k.into(), *v);
        }
    }
    out.insert("duration_h".into(), duration / 3600.0);
    Ok(out)
}

/// Spectral HRV without resampling: Lomb–Scargle periodogram of the RR series.
/// Returns band powers (ms²) and the spectrum.
pub fn spectral_lomb(rr: &RrSeries, f_min: f64, f_max: f64, df: f64) -> DspResult<(BTreeMap<String, f64>, Spectrum)> {
    if rr.len() < 10 {
        return Err(DspError::TooShort { needed: 10, got: rr.len() });
    }
    let n = ((f_max - f_min) / df).ceil() as usize;
    let freqs: Vec<f64> = (0..=n).map(|k| f_min + k as f64 * df).filter(|f| *f > 0.0).collect();
    let spec = lomb_scargle(&rr.t_s, &rr.rr_ms, &freqs, true)?;
    let mut out = BTreeMap::new();
    let bands = [("ulf_power", 0.0, 0.003), ("vlf_power", 0.003, 0.04), ("lf_power", 0.04, 0.15), ("hf_power", 0.15, 0.4)];
    let mut total = 0.0;
    for (name, lo, hi) in bands {
        let p = spec.band_power(lo, hi);
        out.insert(name.into(), p);
        total += p;
    }
    let lf = out["lf_power"];
    let hf = out["hf_power"];
    out.insert("total_power".into(), total);
    out.insert("lf_hf".into(), if hf > 0.0 { lf / hf } else { f64::NAN });
    out.insert("lf_nu".into(), 100.0 * lf / (lf + hf).max(1e-300));
    out.insert("hf_nu".into(), 100.0 * hf / (lf + hf).max(1e-300));
    if let Some(f) = spec.peak_frequency(0.15, 0.4) {
        out.insert("hf_peak_hz".into(), f);
    }
    Ok((out, spec))
}

/// Respiratory sinus arrhythmia by the peak–valley method: for each breath (from the respiration
/// signal's breath cycles), the longest minus the shortest RR interval. Returns the mean P–V RSA
/// in ms and the number of breaths used.
pub fn rsa_peak_valley(rr: &RrSeries, resp: &[f64], resp_fs: f64) -> Option<(f64, usize)> {
    let opts = fiduwave_dsp::peaks::PeakOptions {
        min_distance: Some((resp_fs * 1.5) as usize),
        min_prominence: Some(0.1 * stats::std(resp, 0)),
        ..Default::default()
    };
    let peaks = fiduwave_dsp::peaks::find_peaks(resp, &opts);
    if peaks.len() < 3 {
        return None;
    }
    let mut vals = Vec::new();
    for w in peaks.windows(2) {
        let (t0, t1) = (w[0] as f64 / resp_fs, w[1] as f64 / resp_fs);
        let seg: Vec<f64> = (0..rr.len()).filter(|&i| rr.t_s[i] >= t0 && rr.t_s[i] < t1).map(|i| rr.rr_ms[i]).collect();
        if seg.len() >= 2 {
            vals.push(stats::max(&seg) - stats::min(&seg));
        }
    }
    if vals.is_empty() { None } else { Some((stats::mean(&vals), vals.len())) }
}

#[cfg(test)]
mod tests {
    use super::*;

    fn series(n: usize) -> RrSeries {
        let mut rng = crate::Rng::new(3);
        let rr: Vec<f64> = (0..n).map(|i| 850.0 + 40.0 * (i as f64 * 0.3).sin() + 10.0 * rng.normal()).collect();
        RrSeries::from_intervals(&rr)
    }

    #[test]
    fn geometric_and_nonlinear() {
        let rr = series(600);
        let g = geometric(&rr);
        assert!(g["triangular_index"] > 2.0 && g["tinn_ms"] > 20.0, "{g:?}");
        let nl = nonlinear_extended(&rr);
        assert!(nl["sampen"] > 0.0 && nl["dfa_alpha1"] > 0.0, "{nl:?}");
        let mse = multiscale_entropy(&rr, 5);
        assert_eq!(mse.len(), 5);
        let tv = time_varying(&rr, 60.0, 30.0);
        assert!(tv.len() > 5);
        let (f, spec) = spectral_lomb(&rr, 0.003, 0.5, 0.002).unwrap();
        assert!(f["hf_power"] > 0.0 && spec.freqs_hz.len() > 100);
    }
}
