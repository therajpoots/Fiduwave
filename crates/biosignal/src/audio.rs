//! Audio and speech pack: frame features, pitch with jitter/shimmer, formant tracks, voice
//! activity, loudness and spectral-subtraction denoising. Built on `fiduwave_dsp::features`.

use fiduwave_dsp::features::{self, PitchMethod};
use fiduwave_dsp::stats;
use fiduwave_dsp::{DspError, DspResult};
use std::collections::BTreeMap;

/// Frame-wise features: `(times_s, rms_db, zcr, centroid_hz, flatness, rolloff_hz, flux)`.
pub fn frame_features(x: &[f64], fs: f64, frame_s: f64, hop_s: f64) -> DspResult<(Vec<f64>, Vec<Vec<f64>>, Vec<&'static str>)> {
    let frame = ((frame_s * fs) as usize).max(32);
    let hop = ((hop_s * fs) as usize).max(1);
    let frs = features::frames(x, frame, hop);
    if frs.is_empty() {
        return Err(DspError::TooShort { needed: frame, got: x.len() });
    }
    let times = features::frame_times(x.len(), frame, hop, fs);
    let zcr = features::zero_crossing_rate(x, frame, hop);
    let flux = features::spectral_flux(x, frame, hop);
    let win = fiduwave_dsp::fir::window_periodic(fiduwave_dsp::fir::Window::Hann, frame);
    let freqs = fiduwave_dsp::spectral::rfftfreq(frame, fs);
    let mut rows = Vec::with_capacity(frs.len());
    for (i, fr) in frs.iter().enumerate() {
        let seg: Vec<f64> = fr.iter().zip(&win).map(|(a, w)| a * w).collect();
        let power: Vec<f64> = fiduwave_dsp::spectral::rfft(&seg).iter().map(|c| c.norm_sqr()).collect();
        let sh = features::spectral_shape(&freqs, &power);
        rows.push(vec![features::rms_dbfs(fr), zcr[i], sh.centroid_hz, sh.flatness, sh.rolloff_hz, flux[i]]);
    }
    Ok((times, rows, vec!["rms_db", "zero_crossing_rate", "spectral_centroid_hz", "spectral_flatness", "spectral_rolloff_hz", "spectral_flux"]))
}

/// Pitch track with voicing statistics, jitter (relative period perturbation) and shimmer
/// (relative amplitude perturbation) computed from consecutive voiced frames.
pub fn pitch(x: &[f64], fs: f64, frame_s: f64, hop_s: f64, fmin: f64, fmax: f64, method: PitchMethod) -> (Vec<f64>, Vec<f64>, BTreeMap<String, f64>) {
    let frame = ((frame_s * fs) as usize).max(64);
    let hop = ((hop_s * fs) as usize).max(1);
    let (times, f0, conf) = features::pitch_track(x, fs, frame, hop, fmin, fmax, method, 0.5);
    let voiced: Vec<f64> = f0.iter().copied().filter(|v| v.is_finite()).collect();
    let mut m = BTreeMap::new();
    m.insert("voiced_fraction".into(), voiced.len() as f64 / f0.len().max(1) as f64);
    if !voiced.is_empty() {
        m.insert("f0_mean_hz".into(), stats::mean(&voiced));
        m.insert("f0_median_hz".into(), stats::median(&voiced));
        m.insert("f0_sd_hz".into(), stats::std(&voiced, 1));
        m.insert("f0_min_hz".into(), stats::min(&voiced));
        m.insert("f0_max_hz".into(), stats::max(&voiced));
        // jitter from periods of consecutive voiced frames
        let periods: Vec<f64> = f0
            .windows(2)
            .filter(|w| w[0].is_finite() && w[1].is_finite())
            .map(|w| (1.0 / w[1] - 1.0 / w[0]).abs() / (0.5 * (1.0 / w[0] + 1.0 / w[1])))
            .collect();
        if !periods.is_empty() {
            m.insert("jitter_pct".into(), 100.0 * stats::mean(&periods));
        }
        let frs = features::frames(x, frame, hop);
        let amps: Vec<f64> =
            frs.iter().enumerate().map(|(i, fr)| if f0[i].is_finite() { fr.iter().map(|v| v.abs()).fold(0.0, f64::max) } else { f64::NAN }).collect();
        let shim: Vec<f64> = amps
            .windows(2)
            .filter(|w| w[0].is_finite() && w[1].is_finite() && w[0] > 0.0)
            .map(|w| (w[1] - w[0]).abs() / (0.5 * (w[0] + w[1])))
            .collect();
        if !shim.is_empty() {
            m.insert("shimmer_pct".into(), 100.0 * stats::mean(&shim));
        }
        m.insert("mean_confidence".into(), stats::mean(&conf));
    }
    (times, f0, m)
}

/// Formant tracks F1–F3 by linear prediction. The sound is first brought to twice `highest_hz`, so
/// that the model spends its poles on the formants, and the fall of a voice towards high tones is
/// evened out from 50 Hz upwards (without that the model puts a false formant near the pitch).
/// The order is 2 plus the rate in kHz. Frames 35 dB below the loudest one give NaN.
pub fn formant_tracks(x: &[f64], fs: f64, frame_s: f64, hop_s: f64, highest_hz: f64) -> (Vec<f64>, Vec<Vec<f64>>) {
    let slower = if fs > 2.05 * highest_hz { fiduwave_dsp::resample::resample_to_rate(x, fs, 2.0 * highest_hz).ok() } else { None };
    let (x, fs) = match &slower {
        Some(y) => (y.as_slice(), 2.0 * highest_hz),
        None => (x, fs),
    };
    let keep = (-2.0 * std::f64::consts::PI * 50.0 / fs).exp();
    let bright: Vec<f64> = (0..x.len()).map(|i| if i == 0 { x[0] } else { x[i] - keep * x[i - 1] }).collect();
    let frame = ((frame_s * fs) as usize).max(64);
    let hop = ((hop_s * fs).round() as usize).max(1);
    let order = (2.0 + fs / 1000.0).round() as usize;
    let times = features::frame_times(x.len(), frame, hop, fs);
    let energy = |fr: &[f64]| fr.iter().map(|v| v * v).sum::<f64>() / fr.len() as f64;
    let loudest = features::frames(x, frame, hop).into_iter().map(energy).fold(0.0, f64::max);
    let quiet = (loudest * 10f64.powf(-3.5)).max(1e-14);
    let mut tracks = vec![Vec::new(); 3];
    for (fr, plain) in features::frames(&bright, frame, hop).into_iter().zip(features::frames(x, frame, hop)) {
        let fm =
            if energy(plain) > quiet { features::lpc(fr, order).map(|a| features::formants(&a, fs, 400.0)).unwrap_or_default() } else { Vec::new() };
        for k in 0..3 {
            tracks[k].push(fm.get(k).map(|f| f.0).unwrap_or(f64::NAN));
        }
    }
    (times, tracks)
}

/// Loudness summary.
pub fn loudness(x: &[f64], fs: f64) -> BTreeMap<String, f64> {
    let mut m = BTreeMap::new();
    let peak = x.iter().map(|v| v.abs()).fold(0.0, f64::max);
    let rms = stats::rms(x);
    m.insert("rms_dbfs".into(), 20.0 * rms.max(1e-12).log10());
    m.insert("peak_dbfs".into(), 20.0 * peak.max(1e-12).log10());
    m.insert("crest_factor_db".into(), 20.0 * (peak / rms.max(1e-12)).max(1e-12).log10());
    m.insert("clipped_samples_pct".into(), 100.0 * x.iter().filter(|v| v.abs() >= 0.999).count() as f64 / x.len().max(1) as f64);
    m.insert("snr_estimate_db".into(), features::snr_estimate_db(x, ((0.03 * fs) as usize).max(64)));
    m.insert("duration_s".into(), x.len() as f64 / fs);
    m
}

/// Voice/sound activity segments.
pub fn activity(x: &[f64], fs: f64, margin_db: f64, min_duration_s: f64) -> (Vec<(f64, f64)>, f64) {
    let frame = ((0.03 * fs) as usize).max(64);
    let (flags, segs) = features::activity_energy(x, fs, frame, frame / 2, margin_db, min_duration_s);
    let active = flags.iter().filter(|f| **f).count() as f64 / flags.len().max(1) as f64;
    (segs, active)
}

#[cfg(test)]
mod tests {
    use super::*;
    use std::f64::consts::PI;

    #[test]
    fn pitch_and_features_of_a_vowel_like_tone() {
        let fs = 16000.0;
        let x: Vec<f64> = (0..32000)
            .map(|i| {
                let t = i as f64 / fs;
                0.5 * (2.0 * PI * 150.0 * t).sin() + 0.2 * (2.0 * PI * 300.0 * t).sin() + 0.1 * (2.0 * PI * 450.0 * t).sin()
            })
            .collect();
        let (_, f0, m) = pitch(&x, fs, 0.04, 0.01, 60.0, 500.0, PitchMethod::Yin);
        let voiced: Vec<f64> = f0.iter().copied().filter(|v| v.is_finite()).collect();
        assert!(!voiced.is_empty());
        assert!((m["f0_median_hz"] - 150.0).abs() < 3.0, "{m:?}");
        assert!(m["jitter_pct"] < 1.0, "{m:?}");
        let (t, rows, names) = frame_features(&x, fs, 0.03, 0.01).unwrap();
        assert_eq!(t.len(), rows.len());
        assert_eq!(names.len(), rows[0].len());
        let l = loudness(&x, fs);
        assert!(l["peak_dbfs"] < 0.0 && l["rms_dbfs"] < l["peak_dbfs"]);
    }

    /// The vowels of the test recording are made from known resonances and a known pitch.
    #[test]
    fn vowels_are_measured_as_they_were_made() {
        let rec = crate::demo::recording("speech", &crate::demo::DemoOptions::default()).unwrap();
        let ch = &rec.channels[0];
        let (times, tracks) = formant_tracks(&ch.data, ch.fs, 0.03, 0.01, 5000.0);
        let (pitch_times, f0, m) = pitch(&ch.data, ch.fs, 0.04, 0.01, 60.0, 500.0, PitchMethod::Yin);
        // no octave errors at the edges of the vowels
        assert!(m["f0_min_hz"] > 110.0 && m["f0_max_hz"] < 145.0, "{m:?}");
        assert!(m["jitter_pct"] < 0.5, "{m:?}");
        let middle = |t: &[f64], y: &[f64], start: f64| {
            let inside: Vec<f64> =
                t.iter().zip(y).filter(|(t, v)| **t > start + 0.2 && **t < start + 0.7 && v.is_finite()).map(|(_, v)| *v).collect();
            assert!(inside.len() > 35, "{}", inside.len());
            stats::median(&inside)
        };
        for (event, base, f1, f2, f3) in
            [("vowel a", 118.0, 730.0, 1090.0, 2440.0), ("vowel i", 128.0, 270.0, 2290.0, 3010.0), ("vowel u", 122.0, 300.0, 870.0, 2240.0)]
        {
            let start = rec.events.iter().find(|e| e.label == event).unwrap().time_s;
            for (track, truth, tolerance) in [(0, f1, 60.0), (1, f2, 60.0), (2, f3, 110.0)] {
                let found = middle(&times, &tracks[track], start);
                assert!((found - truth).abs() < tolerance, "{event} F{}: {found} instead of {truth}", track + 1);
            }
            let found = middle(&pitch_times, &f0, start);
            assert!(found > base && found < 1.08 * base, "{event}: {found}");
        }
        // the pauses hold no formants
        let pause = times.iter().zip(&tracks[0]).filter(|(t, _)| (1.3..1.45).contains(*t)).all(|(_, v)| v.is_nan());
        assert!(pause);
    }
}
