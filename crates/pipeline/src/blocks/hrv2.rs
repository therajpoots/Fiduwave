//! HRV pack extensions: geometric, extended nonlinear, multiscale entropy, time-varying HRV,
//! long-term (24 h) measures, Lomb–Scargle spectral HRV and respiratory sinus arrhythmia.

use super::{multi_output, scalars_output, simple, simple_with_facts};
use crate::{BlockDef, Category, ParamDef, RunInput, Scalar, StepOutput, Value};
use fiduwave_biosignal::hrv::RrSeries;
use fiduwave_biosignal::hrv_more;
use fiduwave_signal_model::{Channel, DataKind, Params, ParamsExt, SignalFacts, SignalType, Unit};
use std::collections::BTreeMap;

fn rr_of(input: &RunInput) -> Result<RrSeries, String> {
    match input.value {
        Value::Rr(r) => Ok(r.clone()),
        Value::Peaks { idx, fs, .. } => Ok(RrSeries::from_peaks(idx, *fs)),
        other => Err(format!("this block needs RR intervals or beats, got {}", other.summary())),
    }
}

fn run_geometric(input: &RunInput, _p: &Params) -> Result<StepOutput, String> {
    let rr = rr_of(input)?;
    let m = hrv_more::geometric(&rr);
    if m.is_empty() {
        return Err("needs at least 20 intervals".into());
    }
    Ok(scalars_output(input, "hrv.geometric", "", &m))
}

fn run_nonlinear_ext(input: &RunInput, _p: &Params) -> Result<StepOutput, String> {
    let rr = rr_of(input)?;
    let m = hrv_more::nonlinear_extended(&rr);
    if m.is_empty() {
        return Err("needs at least 50 intervals".into());
    }
    Ok(scalars_output(input, "hrv.nonlinear_extended", "", &m))
}

fn run_mse(input: &RunInput, p: &Params) -> Result<StepOutput, String> {
    let rr = rr_of(input)?;
    let scales = p.usize_or("max_scale", 10).clamp(1, 40);
    let e = hrv_more::multiscale_entropy(&rr, scales);
    let valid: Vec<f64> = e.iter().copied().filter(|v| v.is_finite()).collect();
    let mut facts = input.facts.clone();
    facts.kind = DataKind::Scalars;
    let mut out = StepOutput::new(
        Value::Waveform { t_s: (1..=e.len()).map(|s| s as f64).collect(), y: e.clone(), unit: Unit::Au, name: "multiscale entropy".into() },
        facts,
    );
    out.scalars.insert("complexity_index".into(), Scalar::new(valid.iter().sum(), "", "hrv.mse.out.complexity_index"));
    out.scalars.insert("entropy_scale1".into(), Scalar::new(e.first().copied().unwrap_or(f64::NAN), "", "hrv.mse.out.entropy_scale1"));
    Ok(out)
}

fn run_time_varying(input: &RunInput, p: &Params) -> Result<StepOutput, String> {
    let rr = rr_of(input)?;
    let w = p.f64_or("window_s", 120.0);
    let step = p.f64_or("step_s", 30.0);
    let tv = hrv_more::time_varying(&rr, w, step);
    if tv.len() < 2 {
        return Err("recording too short for two windows".into());
    }
    let fs = 1.0 / step;
    let t0 = tv[0].0;
    let mk = |name: &str, unit: Unit, f: &dyn Fn(&(f64, f64, f64, f64, f64)) -> f64| {
        let mut c = Channel::new(name.to_string(), SignalType::RrIntervals, unit, fs, tv.iter().map(f).collect());
        c.start_s = t0;
        c
    };
    let chans = vec![
        mk("RMSSD (ms)", Unit::Millisecond, &|v| v.1),
        mk("SDNN (ms)", Unit::Millisecond, &|v| v.2),
        mk("mean HR (bpm)", Unit::BeatsPerMinute, &|v| v.3),
        mk("pNN50 (%)", Unit::Percent, &|v| v.4),
    ];
    let mut out = multi_output(input, chans);
    let rmssd: Vec<f64> = tv.iter().map(|v| v.1).collect();
    out.scalars.insert("rmssd_min".into(), Scalar::new(fiduwave_dsp::stats::min(&rmssd), "ms", "hrv.time_varying.out.rmssd_min"));
    out.scalars.insert("rmssd_max".into(), Scalar::new(fiduwave_dsp::stats::max(&rmssd), "ms", "hrv.time_varying.out.rmssd_max"));
    out.scalars.insert("n_windows".into(), Scalar::new(tv.len() as f64, "", "hrv.time_varying.out.n_windows"));
    Ok(out)
}

fn run_long_term(input: &RunInput, _p: &Params) -> Result<StepOutput, String> {
    let rr = rr_of(input)?;
    let m = hrv_more::long_term(&rr).map_err(|e| e.to_string())?;
    Ok(scalars_output(input, "hrv.long_term", "", &m))
}

fn run_lomb(input: &RunInput, p: &Params) -> Result<StepOutput, String> {
    let rr = rr_of(input)?;
    let (m, spec) = hrv_more::spectral_lomb(&rr, p.f64_or("f_min_hz", 0.003), p.f64_or("f_max_hz", 0.5), p.f64_or("resolution_hz", 0.001))
        .map_err(|e| e.to_string())?;
    let mut out = scalars_output(input, "hrv.frequency_lomb", "ms²", &m)
        .with_unit("", |key| ["lf_hf", "hf_peak_hz"].contains(&key))
        .with_unit("n.u.", |key| key.ends_with("_nu"));
    out.extra = Some(Value::Spectrum(spec));
    out.dynamic.duration_s = Some(rr.duration_s);
    out.dynamic.n_intervals = Some(rr.len());
    Ok(out)
}

fn run_rsa(input: &RunInput, p: &Params) -> Result<StepOutput, String> {
    let rr = rr_of(input)?;
    let resp = input.second_signal(p)?;
    let (rsa, n) = hrv_more::rsa_peak_valley(&rr, &resp.data, resp.fs).ok_or("could not find breaths in the respiration signal")?;
    let mut m = BTreeMap::new();
    m.insert("rsa_peak_valley_ms".into(), rsa);
    m.insert("n_breaths".into(), n as f64);
    m.insert("ln_rsa".into(), rsa.max(1e-9).ln());
    Ok(scalars_output(input, "hrv.rsa", "", &m))
}

fn multi_facts(f: &SignalFacts, _p: &Params) -> SignalFacts {
    let mut g = f.clone();
    g.kind = DataKind::Multi;
    g
}

pub fn blocks() -> Vec<BlockDef> {
    vec![
        simple(
            "hrv.geometric",
            "Geometric HRV (triangular index, TINN)",
            Category::Hrv,
            "Task Force ESC/NASPE 1996",
            DataKind::RrIntervals,
            DataKind::Scalars,
            vec![],
            vec!["triangular_index", "tinn_ms", "histogram_bins"],
            vec!["ECG-003"],
            run_geometric,
        ),
        simple(
            "hrv.nonlinear_extended",
            "Nonlinear HRV (DFA, entropies, fractal)",
            Category::Hrv,
            "Peng et al. 1995; Richman & Moorman 2000; Bandt & Pompe 2002",
            DataKind::RrIntervals,
            DataKind::Scalars,
            vec![],
            vec![
                "dfa_alpha",
                "dfa_alpha1",
                "dfa_alpha2",
                "apen",
                "sampen",
                "permutation_entropy",
                "shannon_entropy",
                "lempel_ziv",
                "hurst",
                "higuchi_fd",
                "rqa_determinism",
                "rqa_laminarity",
            ],
            vec!["ECG-003", "GEN-011"],
            run_nonlinear_ext,
        ),
        simple(
            "hrv.mse",
            "Multiscale entropy",
            Category::Hrv,
            "Costa, Goldberger & Peng 2002",
            DataKind::RrIntervals,
            DataKind::Scalars,
            vec![ParamDef::int("max_scale", 10, &[5, 20], 1, 40)],
            vec!["complexity_index", "entropy_scale1"],
            vec!["GEN-011"],
            run_mse,
        ),
        simple_with_facts(
            "hrv.time_varying",
            "Time-varying HRV",
            Category::Hrv,
            "none",
            DataKind::RrIntervals,
            DataKind::Multi,
            vec![ParamDef::num("window_s", 120.0, &[60.0, 300.0], 10.0, 86400.0), ParamDef::num("step_s", 30.0, &[], 1.0, 86400.0)],
            vec!["rmssd_min", "rmssd_max", "n_windows"],
            vec!["ECG-006"],
            multi_facts,
            run_time_varying,
        ),
        simple(
            "hrv.long_term",
            "Long-term HRV (SDANN, ULF)",
            Category::Hrv,
            "Task Force ESC/NASPE 1996",
            DataKind::RrIntervals,
            DataKind::Scalars,
            vec![],
            vec!["sdann_ms", "sdnn_index_ms", "n_5min_segments", "ulf_power", "vlf_power", "lf_power", "hf_power", "duration_h"],
            vec!["ECG-005"],
            run_long_term,
        ),
        simple(
            "hrv.frequency_lomb",
            "Frequency-domain HRV (Lomb–Scargle)",
            Category::Hrv,
            "Lomb 1976; Scargle 1982; Clifford & Tarassenko 2005",
            DataKind::RrIntervals,
            DataKind::Scalars,
            vec![
                ParamDef::num("f_min_hz", 0.003, &[], 0.0, 1.0),
                ParamDef::num("f_max_hz", 0.5, &[], 0.01, 2.0),
                ParamDef::num("resolution_hz", 0.001, &[0.002], 1e-5, 0.1),
            ],
            vec!["ulf_power", "vlf_power", "lf_power", "hf_power", "total_power", "lf_hf", "lf_nu", "hf_nu", "hf_peak_hz"],
            vec!["ECG-003", "ECG-004", "ECG-007", "ECG-008"],
            run_lomb,
        ),
        simple(
            "hrv.rsa",
            "Respiratory sinus arrhythmia (peak–valley)",
            Category::Hrv,
            "Grossman, van Beek & Wientjes 1990",
            DataKind::RrIntervals,
            DataKind::Scalars,
            vec![ParamDef::step_ref("second_input"), ParamDef::channel_ref("other_channel")],
            vec!["rsa_peak_valley_ms", "n_breaths", "ln_rsa"],
            vec!["ECG-007"],
            run_rsa,
        ),
    ]
}
