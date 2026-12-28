//! Ground-truth checks: MIT-BIH beat annotations for the detector and NumPy-definition fixtures for HRV.

use fiduwave_biosignal::bench::score;
use fiduwave_biosignal::ecg::{PanTompkinsParams, pan_tompkins};
use fiduwave_biosignal::hrv::{FrequencyParams, NonlinearParams, RrSeries, frequency_domain, nonlinear, time_domain};
use fiduwave_io::wfdb;
use std::path::PathBuf;

fn root() -> PathBuf {
    PathBuf::from(env!("CARGO_MANIFEST_DIR")).join("../..")
}

fn mitdb_scores(record: &str, tolerance_ms: f64) -> Option<fiduwave_biosignal::bench::Score> {
    let hea = root().join("sample-data/mitdb").join(format!("{record}.hea"));
    if !hea.exists() {
        eprintln!("skipping {record}: file not present");
        return None;
    }
    let rec = wfdb::read(&hea).unwrap();
    let ch = &rec.channels[0];
    let det = pan_tompkins(&ch.data, ch.fs, &PanTompkinsParams::default()).unwrap();
    let detected: Vec<f64> = det.peaks.iter().map(|&p| p as f64 / ch.fs).collect();
    let reference: Vec<f64> =
        rec.events.iter().filter(|e| e.label.chars().next().map(wfdb::is_beat_symbol).unwrap_or(false)).map(|e| e.time_s).collect();
    let s = score(&reference, &detected, tolerance_ms);
    eprintln!(
        "{record}: ref {} det {} Se {:.4} PPV {:.4} F1 {:.4} bias {:.1} ms sd {:.1} ms (tol {tolerance_ms} ms)",
        s.n_reference, s.n_detected, s.sensitivity, s.ppv, s.f1, s.timing_bias_ms, s.timing_sd_ms
    );
    Some(s)
}

#[test]
fn mitdb_100_clean_record() {
    if let Some(s) = mitdb_scores("100", 150.0) {
        assert_eq!(s.n_reference, 2273, "record 100 has 2273 beat annotations");
        assert!(s.sensitivity >= 0.99, "sensitivity {}", s.sensitivity);
        assert!(s.ppv >= 0.99, "ppv {}", s.ppv);
        assert!(s.timing_sd_ms < 15.0, "timing sd {}", s.timing_sd_ms);
    }
}

#[test]
fn mitdb_101_clean_record() {
    if let Some(s) = mitdb_scores("101", 150.0) {
        assert!(s.sensitivity >= 0.99, "sensitivity {}", s.sensitivity);
        assert!(s.ppv >= 0.98, "ppv {}", s.ppv);
    }
}

#[test]
fn mitdb_noisy_records_are_reported() {
    for rec in ["105", "201", "203"] {
        if let Some(s) = mitdb_scores(rec, 150.0) {
            assert!(s.sensitivity >= 0.85, "{rec} sensitivity {}", s.sensitivity);
            assert!(s.ppv >= 0.80, "{rec} ppv {}", s.ppv);
        }
    }
}

#[test]
fn mitdb_tight_tolerance_jitter() {
    if let Some(s) = mitdb_scores("100", 25.0) {
        assert!(s.f1 >= 0.95, "F1 at 25 ms {}", s.f1);
    }
}

#[test]
fn hrv_matches_numpy_definitions() {
    let path = root().join("reference-tests/fixtures/hrv.json");
    let fx: serde_json::Value = serde_json::from_str(&std::fs::read_to_string(path).unwrap()).unwrap();
    let rr: Vec<f64> = fx["rr_ms"].as_array().unwrap().iter().map(|v| v.as_f64().unwrap()).collect();
    let series = RrSeries::from_intervals(&rr);
    let td = time_domain(&series);
    for key in ["mean_rr", "sdnn", "rmssd", "pnn50", "mean_hr", "sdsd", "cvnn"] {
        let e = fx["time_domain"][key].as_f64().unwrap();
        let g = td[key];
        assert!((g - e).abs() <= 1e-9 * e.abs().max(1.0), "{key}: {g} vs {e}");
    }
    let nl = nonlinear(&series, &NonlinearParams::default());
    for (key, fkey) in [("sd1", "sd1"), ("sd2", "sd2"), ("sampen", "sampen_m2_r0p2sd")] {
        let e = fx["nonlinear"][fkey].as_f64().unwrap();
        let g = nl[key];
        assert!((g - e).abs() <= 1e-9 * e.abs().max(1.0), "{key}: {g} vs {e}");
    }
    let (fd, _) = frequency_domain(&series, &FrequencyParams::default()).unwrap();
    for key in ["vlf", "lf", "hf", "lf_hf", "lf_nu", "hf_nu", "lf_peak_hz", "hf_peak_hz"] {
        let e = fx["frequency_domain"][key].as_f64().unwrap();
        let g = fd[key];
        assert!((g - e).abs() <= 1e-7 * e.abs().max(1.0), "{key}: {g} vs {e}");
    }
}
