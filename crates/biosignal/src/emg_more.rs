//! EMG pack extensions: time- and frequency-domain feature sets, fatigue (median-frequency
//! slope), MVC normalisation, co-contraction index, ECG removal by template subtraction and
//! muscle synergies by NMF.

use fiduwave_dsp::decomp::nmf;
use fiduwave_dsp::fir::Window;
use fiduwave_dsp::linalg::Mat;
use fiduwave_dsp::spectral::{Detrend, Scaling, welch};
use fiduwave_dsp::stats;
use fiduwave_dsp::{DspError, DspResult};
use std::collections::BTreeMap;

/// Classic sEMG features of one window (Phinyomark et al. 2012 naming).
pub fn features(x: &[f64], fs: f64) -> BTreeMap<String, f64> {
    let mut m = BTreeMap::new();
    let n = x.len().max(1) as f64;
    let mav = x.iter().map(|v| v.abs()).sum::<f64>() / n;
    let rms = stats::rms(x);
    let wl: f64 = x.windows(2).map(|w| (w[1] - w[0]).abs()).sum();
    let thr = 0.01 * rms.max(1e-12);
    let zc = x.windows(2).filter(|w| (w[0] * w[1] < 0.0) && (w[0] - w[1]).abs() >= thr).count() as f64;
    let ssc = x.windows(3).filter(|w| (w[1] - w[0]) * (w[1] - w[2]) >= thr * thr).count() as f64;
    let wamp = x.windows(2).filter(|w| (w[0] - w[1]).abs() >= 5.0 * thr).count() as f64;
    m.insert("mav".into(), mav);
    m.insert("rms".into(), rms);
    m.insert("iemg".into(), mav * n);
    m.insert("waveform_length".into(), wl);
    m.insert("zero_crossings".into(), zc);
    m.insert("slope_sign_changes".into(), ssc);
    m.insert("willison_amplitude".into(), wamp);
    m.insert("variance".into(), stats::variance(x, 0));
    m.insert("kurtosis".into(), stats::kurtosis(x));
    if let Ok(spec) = welch(x, fs, Window::Hann, (x.len() / 4).clamp(64, 1024), None, None, Detrend::Constant, Scaling::Density) {
        let total: f64 = spec.power.iter().sum::<f64>().max(1e-300);
        let mnf = spec.freqs_hz.iter().zip(&spec.power).map(|(f, p)| f * p).sum::<f64>() / total;
        let mut acc = 0.0;
        let mut mdf = 0.0;
        for (f, p) in spec.freqs_hz.iter().zip(&spec.power) {
            acc += p;
            if acc >= 0.5 * total {
                mdf = *f;
                break;
            }
        }
        m.insert("mean_frequency_hz".into(), mnf);
        m.insert("median_frequency_hz".into(), mdf);
        m.insert("peak_frequency_hz".into(), spec.peak_frequency(5.0, fs / 2.0).unwrap_or(f64::NAN));
        m.insert("power_20_450_hz".into(), spec.band_power(20.0, (450.0f64).min(fs / 2.0)));
    }
    m
}

/// Features in sliding windows: `(window_centre_s, feature_map)`.
pub fn features_over_time(x: &[f64], fs: f64, window_s: f64, step_s: f64) -> Vec<(f64, BTreeMap<String, f64>)> {
    let w = ((window_s * fs) as usize).max(16);
    let s = ((step_s * fs) as usize).max(1);
    let mut out = Vec::new();
    let mut i = 0;
    while i + w <= x.len() {
        out.push(((i + w / 2) as f64 / fs, features(&x[i..i + w], fs)));
        i += s;
    }
    out
}

/// Fatigue: linear slope of the median frequency over time (Hz per minute) during a contraction,
/// from windows of `window_s`. Returns `(times_s, mdf_hz, slope_hz_per_min, r)`.
pub fn fatigue(x: &[f64], fs: f64, window_s: f64) -> DspResult<(Vec<f64>, Vec<f64>, f64, f64)> {
    let fo = features_over_time(x, fs, window_s, window_s / 2.0);
    if fo.len() < 4 {
        return Err(DspError::TooShort { needed: (4.0 * window_s * fs) as usize, got: x.len() });
    }
    let t: Vec<f64> = fo.iter().map(|f| f.0).collect();
    let mdf: Vec<f64> = fo.iter().map(|f| f.1.get("median_frequency_hz").copied().unwrap_or(f64::NAN)).collect();
    let fit = stats::linregress(&t, &mdf);
    Ok((t, mdf, fit.slope * 60.0, fit.r))
}

/// Normalise an envelope to a maximum voluntary contraction value, or to the peak of a reference
/// segment (`mvc_value` = None → use the 99th percentile of the envelope itself, reported as such).
pub fn normalise_mvc(env: &[f64], mvc_value: Option<f64>) -> (Vec<f64>, f64, &'static str) {
    let (reference, how) = match mvc_value {
        Some(v) if v > 0.0 => (v, "supplied MVC value"),
        _ => (stats::percentile(env, 99.0), "99th percentile of this recording (not a true MVC)"),
    };
    (env.iter().map(|v| 100.0 * v / reference.max(1e-300)).collect(), reference, how)
}

/// Co-contraction index of two normalised envelopes (Rudolph et al. 2000):
/// `CCI = mean( (lower/higher) · (lower + higher) )`, plus the simple overlap fraction
/// `mean(2·min/(a+b))`.
pub fn cocontraction(a: &[f64], b: &[f64]) -> (f64, f64) {
    let n = a.len().min(b.len());
    if n == 0 {
        return (f64::NAN, f64::NAN);
    }
    let mut cci = 0.0;
    let mut overlap = 0.0;
    for i in 0..n {
        let (lo, hi) = if a[i] < b[i] { (a[i], b[i]) } else { (b[i], a[i]) };
        if hi > 0.0 {
            cci += lo / hi * (lo + hi);
            overlap += 2.0 * lo / (lo + hi);
        }
    }
    (cci / n as f64, overlap / n as f64)
}

/// Remove ECG contamination by subtracting the average QRS-locked template around each R peak
/// (the peaks come from a simultaneous ECG or from the EMG itself). Returns the cleaned EMG and
/// the removed template.
pub fn remove_ecg_template(emg: &[f64], fs: f64, r_peaks: &[usize], before_s: f64, after_s: f64) -> (Vec<f64>, Vec<f64>) {
    let (_, tmpl, _) = crate::ecg::template_beat(emg, fs, r_peaks, before_s, after_s);
    let before = (before_s * fs).round() as usize;
    let mut out = emg.to_vec();
    for &p in r_peaks {
        if p >= before && p - before + tmpl.len() <= out.len() {
            // scale the template to the local beat by least squares
            let seg = &emg[p - before..p - before + tmpl.len()];
            let num: f64 = seg.iter().zip(&tmpl).map(|(a, b)| a * b).sum();
            let den: f64 = tmpl.iter().map(|b| b * b).sum::<f64>().max(1e-300);
            let g = (num / den).clamp(0.0, 3.0);
            for k in 0..tmpl.len() {
                out[p - before + k] -= g * tmpl[k];
            }
        }
    }
    (out, tmpl)
}

/// Muscle synergies by NMF on the envelopes of several muscles (rows = muscles, columns =
/// samples). Returns the synergy weights (muscles × k), activations (k × samples) and the
/// variance accounted for.
pub fn synergies(envelopes: &[Vec<f64>], k: usize) -> DspResult<(Mat, Mat, f64)> {
    let v = Mat::from_rows(envelopes);
    let r = nmf(&v, k, 500, 1e-8, 7)?;
    let recon = r.basis.matmul(&r.activations)?;
    let mut ss_res = 0.0;
    let mut ss_tot = 0.0;
    let mean = v.data.iter().sum::<f64>() / v.data.len().max(1) as f64;
    for (a, b) in v.data.iter().zip(&recon.data) {
        ss_res += (a - b).powi(2);
        ss_tot += (a - mean).powi(2);
    }
    Ok((r.basis, r.activations, 1.0 - ss_res / ss_tot.max(1e-300)))
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::synth::{EmgParams, synthetic_emg};

    #[test]
    fn features_and_fatigue_run() {
        let p = EmgParams { duration_s: 20.0, fs: 1000.0, ..Default::default() };
        let (emg, _) = synthetic_emg(&p);
        let f = features(&emg, 1000.0);
        assert!(f["rms"] > 0.0 && f["median_frequency_hz"] > 20.0, "{f:?}");
        let (t, mdf, _, _) = fatigue(&emg, 1000.0, 2.0).unwrap();
        assert_eq!(t.len(), mdf.len());
        // a muscle that tires by a third loses about a third of its median frequency
        let (tired, _) = synthetic_emg(&EmgParams { duration_s: 60.0, burst_off_s: 0.0, fatigue: 0.33, ..Default::default() });
        let median = |x: &[f64]| features(x, 1000.0)["median_frequency_hz"];
        let (first, last) = (median(&tired[2000..12000]), median(&tired[49000..59000]));
        assert!((70.0..120.0).contains(&first) && (0.62..0.82).contains(&(last / first)), "{first} Hz, then {last} Hz");
        let a: Vec<f64> = (0..100).map(|i| (i as f64 / 10.0).sin().abs()).collect();
        let b: Vec<f64> = (0..100).map(|i| (i as f64 / 10.0 + 0.5).cos().abs()).collect();
        let (cci, ov) = cocontraction(&a, &b);
        assert!(cci > 0.0 && ov > 0.0 && ov <= 1.0);
        let (w, h, vaf) = synergies(&[a.clone(), b.clone(), a.iter().zip(&b).map(|(x, y)| x + y).collect()], 2).unwrap();
        assert_eq!(w.rows, 3);
        assert_eq!(h.rows, 2);
        assert!(vaf > 0.9, "{vaf}");
    }
}
