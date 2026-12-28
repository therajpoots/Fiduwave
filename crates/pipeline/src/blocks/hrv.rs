//! HRV blocks: RR cleaning, time, frequency and nonlinear domains.

use super::{fmt, py, show};
use crate::value::Scalar;
use crate::{BlockDef, Category, ParamDef, RunInput, StepOutput, Value};
use fiduwave_biosignal::hrv::{
    ArtifactDetection, CleanParams, Correction, FrequencyParams, NonlinearParams, RrSeries, clean, frequency_domain, nonlinear, time_domain,
};
use fiduwave_dsp::interp::Interpolation;
use fiduwave_dsp::spectral::Detrend;
use fiduwave_rules::DynamicFacts;
use fiduwave_signal_model::{DataKind, Params, ParamsExt, SignalFacts, SignalType};
use std::collections::BTreeMap;

/// RR series from either an `Rr` value or a `Peaks` value.
fn rr_input(i: &RunInput) -> Result<RrSeries, String> {
    match i.value {
        Value::Rr(r) => Ok(r.clone()),
        Value::Peaks { idx, fs, .. } => Ok(RrSeries::from_peaks(idx, *fs)),
        Value::Refused { reason } => Err(format!("upstream result was refused: {reason}")),
        _ => Err("HRV blocks need beat intervals (from R-peak or pulse detection)".into()),
    }
}

fn label_prefix(facts: &SignalFacts) -> &'static str {
    if facts.signal_type == SignalType::Ppg { "PRV " } else { "" }
}

fn scalars_from(map: &BTreeMap<String, f64>, block: &str, units: &[(&str, &str)], prefix: &str) -> BTreeMap<String, Scalar> {
    map.iter()
        .map(|(k, v)| {
            let unit = units.iter().find(|(n, _)| n == k).map(|(_, u)| *u).unwrap_or("");
            let mut s = Scalar::new(*v, unit, format!("{block}.out.{k}"));
            s.label = format!("{prefix}{k}");
            (k.clone(), s)
        })
        .collect()
}

fn dyn_from_rr(rr: &RrSeries, facts_in: &SignalFacts) -> DynamicFacts {
    DynamicFacts {
        duration_s: Some(rr.duration_s),
        n_intervals: Some(rr.len()),
        corrected_pct: Some(rr.corrected_pct),
        kept_pct: facts_in.kept_pct,
        rhythm: Some(rr.rhythm),
        breathing_hz: facts_in.breathing_hz,
        ..Default::default()
    }
}

fn run_clean(i: &RunInput, p: &Params) -> Result<StepOutput, String> {
    let mut rr = rr_input(i)?;
    rr.rhythm = i.facts.rhythm;
    let detection = match p.str_or("detection", "local_median") {
        "malik" => ArtifactDetection::Malik,
        "limits_only" => ArtifactDetection::LimitsOnly,
        _ => ArtifactDetection::LocalMedian,
    };
    let correction = match p.str_or("correction", "interpolate") {
        "remove" => Correction::Remove,
        "none" => Correction::None,
        _ => Correction::Interpolate,
    };
    let cp = CleanParams {
        detection,
        threshold: p.f64_or("threshold", 0.25),
        correction,
        min_rr_ms: p.f64_or("min_rr_ms", 300.0),
        max_rr_ms: p.f64_or("max_rr_ms", 2000.0),
    };
    let before_min = rr.rr_ms.iter().cloned().reduce(f64::min);
    let before_max = rr.rr_ms.iter().cloned().reduce(f64::max);
    let cleaned = clean(&rr, &cp).map_err(|e| e.to_string())?;
    let mut facts = i.facts.clone();
    facts.kind = DataKind::RrIntervals;
    facts.corrected_beats_pct = Some(cleaned.corrected_pct);
    facts.n_intervals = Some(cleaned.len());
    facts.duration_s = cleaned.duration_s;
    let mut dynamic = dyn_from_rr(&cleaned, i.facts);
    dynamic.rr_min_ms = before_min;
    dynamic.rr_max_ms = before_max;
    let mut scalars = BTreeMap::new();
    scalars.insert("corrected_pct".into(), Scalar::new(cleaned.corrected_pct, "%", "hrv.clean.out.corrected_pct"));
    scalars.insert("n_intervals".into(), Scalar::new(cleaned.len() as f64, "intervals", "hrv.clean.out.n_intervals"));
    Ok(StepOutput {
        value: Value::Rr(cleaned),
        scalars,
        facts,
        dynamic,
        events: Vec::new(),
        extra: None,
        quality: None,
        text: None,
        plots: Vec::new(),
    })
}

fn run_time(i: &RunInput, _p: &Params) -> Result<StepOutput, String> {
    let rr = rr_input(i)?;
    let td = time_domain(&rr);
    let units = [
        ("mean_rr", "ms"),
        ("median_rr", "ms"),
        ("sdnn", "ms"),
        ("rmssd", "ms"),
        ("sdsd", "ms"),
        ("pnn50", "%"),
        ("pnn20", "%"),
        ("cvnn", ""),
        ("mean_hr", "bpm"),
        ("min_rr", "ms"),
        ("max_rr", "ms"),
        ("n_intervals", ""),
    ];
    let scalars = scalars_from(&td, "hrv.time_domain", &units, label_prefix(i.facts));
    let mut facts = i.facts.clone();
    facts.kind = DataKind::Scalars;
    let dynamic = dyn_from_rr(&rr, i.facts);
    Ok(StepOutput {
        value: Value::Scalars(scalars.clone()),
        scalars,
        facts,
        dynamic,
        events: Vec::new(),
        extra: None,
        quality: None,
        text: None,
        plots: Vec::new(),
    })
}

fn freq_params(p: &Params) -> FrequencyParams {
    FrequencyParams {
        interpolation_hz: p.f64_or("interpolation_hz", 4.0),
        interpolation: Interpolation::parse(p.str_or("interpolation", "monotone_cubic")).unwrap_or(Interpolation::MonotoneCubic),
        welch_window_s: p.f64_or("welch_window_s", 120.0),
        detrend: if p.str_or("detrend", "constant") == "linear" { Detrend::Linear } else { Detrend::Constant },
        include_ulf: p.bool_or("include_ulf", false),
        ..Default::default()
    }
}

fn run_freq(i: &RunInput, p: &Params) -> Result<StepOutput, String> {
    let rr = rr_input(i)?;
    let (fd, spec) = frequency_domain(&rr, &freq_params(p)).map_err(|e| e.to_string())?;
    let units = [
        ("ulf", "ms²"),
        ("vlf", "ms²"),
        ("lf", "ms²"),
        ("hf", "ms²"),
        ("lf_hf", ""),
        ("lf_nu", "n.u."),
        ("hf_nu", "n.u."),
        ("total_power", "ms²"),
        ("lf_peak_hz", "Hz"),
        ("hf_peak_hz", "Hz"),
        ("frequency_resolution_hz", "Hz"),
    ];
    let scalars = scalars_from(&fd, "hrv.frequency_domain", &units, label_prefix(i.facts));
    let mut facts = i.facts.clone();
    facts.kind = DataKind::Scalars;
    let dynamic = dyn_from_rr(&rr, i.facts);
    Ok(StepOutput {
        value: Value::Scalars(scalars.clone()),
        scalars,
        facts,
        dynamic,
        events: Vec::new(),
        extra: Some(Value::Spectrum(spec)),
        quality: None,
        text: None,
        plots: Vec::new(),
    })
}

fn run_nonlinear(i: &RunInput, p: &Params) -> Result<StepOutput, String> {
    let rr = rr_input(i)?;
    let nl = nonlinear(&rr, &NonlinearParams { sampen_m: p.usize_or("sampen_m", 2), sampen_r: p.f64_or("sampen_r", 0.2) });
    let units = [("sd1", "ms"), ("sd2", "ms"), ("sd1_sd2", ""), ("ellipse_area", "ms²"), ("sampen", ""), ("sampen_m", ""), ("sampen_r_fraction", "")];
    let scalars = scalars_from(&nl, "hrv.nonlinear", &units, label_prefix(i.facts));
    let mut facts = i.facts.clone();
    facts.kind = DataKind::Scalars;
    let dynamic = dyn_from_rr(&rr, i.facts);
    Ok(StepOutput {
        value: Value::Scalars(scalars.clone()),
        scalars,
        facts,
        dynamic,
        events: Vec::new(),
        extra: None,
        quality: None,
        text: None,
        plots: Vec::new(),
    })
}

fn rr_facts(f: &SignalFacts) -> SignalFacts {
    let mut g = f.clone();
    g.kind = DataKind::RrIntervals;
    g
}

fn scalar_facts(f: &SignalFacts) -> SignalFacts {
    let mut g = f.clone();
    g.kind = DataKind::Scalars;
    g
}

pub fn blocks() -> Vec<BlockDef> {
    vec![
        BlockDef {
            id: "hrv.clean",
            name: "RR artifact correction",
            category: Category::Hrv,
            citation: "Malik et al. 1989; Lipponen & Tarvainen 2019 (Kubios)",
            input: DataKind::Peaks,
            output: DataKind::RrIntervals,
            params: vec![
                ParamDef::choice("detection", "local_median", &["malik", "limits_only"], &["local_median", "malik", "limits_only"]),
                ParamDef::num("threshold", 0.25, &[0.15, 0.35], 0.01, 1.0),
                ParamDef::choice("correction", "interpolate", &["remove"], &["interpolate", "remove", "none"]),
                ParamDef::num("min_rr_ms", 300.0, &[], 100.0, 1000.0).advanced(),
                ParamDef::num("max_rr_ms", 2000.0, &[], 1000.0, 5000.0).advanced(),
            ],
            outputs: vec!["corrected_pct", "n_intervals"],
            rules: vec!["ECG-012"],
            guarantees: |f, _| rr_facts(f),
            run: run_clean,
            python: |p, _i, o| {
                format!(
                    "{o} = fw_clean_rr(rr_ms, rr_t, detection={}, threshold={}, correction={}, min_rr_ms={}, max_rr_ms={})\nrr_ms, rr_t, corrected_pct = {o}",
                    py(p, "detection"),
                    py(p, "threshold"),
                    py(p, "correction"),
                    py(p, "min_rr_ms"),
                    py(p, "max_rr_ms")
                )
            },
            methods: |p, _| {
                format!(
                    "RR intervals outside {}–{} ms or deviating from the local median by more than {} s ({} rule) were flagged and {}; the percentage of corrected intervals is reported.",
                    show(p, "min_rr_ms"),
                    show(p, "max_rr_ms"),
                    show(p, "threshold"),
                    show(p, "detection").replace('_', " "),
                    match p.str_or("correction", "interpolate") {
                        "remove" => "removed",
                        "none" => "left in place",
                        _ => "replaced by monotone cubic interpolation",
                    }
                )
            },
        },
        BlockDef {
            id: "hrv.time_domain",
            name: "Time-domain HRV",
            category: Category::Hrv,
            citation: "Task Force ESC/NASPE 1996",
            input: DataKind::RrIntervals,
            output: DataKind::Scalars,
            params: vec![],
            outputs: vec!["rmssd", "sdnn", "mean_hr", "mean_rr", "pnn50", "median_rr", "sdsd", "pnn20", "cvnn", "min_rr", "max_rr", "n_intervals"],
            rules: vec!["ECG-003", "ECG-006", "ECG-010", "ECG-013", "ECG-015", "ECG-018"],
            guarantees: |f, _| scalar_facts(f),
            run: run_time,
            python: |_, _, o| format!("{o} = fw_hrv_time(rr_ms)"),
            methods: |_, f| {
                format!("Time-domain HRV (mean RR, SDNN with n−1, RMSSD, pNN50, pNN20) was computed on {} s of intervals.", fmt(f.duration_s))
            },
        },
        BlockDef {
            id: "hrv.frequency_domain",
            name: "Frequency-domain HRV",
            category: Category::Hrv,
            citation: "Task Force ESC/NASPE 1996",
            input: DataKind::RrIntervals,
            output: DataKind::Scalars,
            params: vec![
                ParamDef::num("interpolation_hz", 4.0, &[2.0, 8.0], 0.1, 100.0),
                ParamDef::choice("interpolation", "monotone_cubic", &["linear"], &["monotone_cubic", "linear"]).advanced(),
                ParamDef::num("welch_window_s", 120.0, &[60.0, 300.0], 4.0, 86400.0),
                ParamDef::choice("detrend", "constant", &["linear"], &["constant", "linear"]).advanced(),
                ParamDef::boolean("include_ulf", false, &[]).advanced(),
            ],
            outputs: vec!["lf", "hf", "lf_hf", "lf_nu", "hf_nu", "vlf", "ulf", "total_power", "lf_peak_hz", "hf_peak_hz", "frequency_resolution_hz"],
            rules: vec![
                "GEN-008", "ECG-003", "ECG-004", "ECG-005", "ECG-007", "ECG-008", "ECG-010", "ECG-011", "ECG-013", "ECG-016", "ECG-018", "ECG-020",
            ],
            guarantees: |f, _| scalar_facts(f),
            run: run_freq,
            python: |p, _, o| {
                format!(
                    "{o} = fw_hrv_frequency(rr_ms, rr_t, interpolation_hz={}, interpolation={}, welch_window_s={}, detrend={})",
                    py(p, "interpolation_hz"),
                    py(p, "interpolation"),
                    py(p, "welch_window_s"),
                    py(p, "detrend")
                )
            },
            methods: |p, _| {
                format!(
                    "For frequency-domain HRV the RR series was interpolated at {} Hz ({}), {} detrended, and its power spectral density estimated by Welch's method (Hann window, {} s segments, 50% overlap); VLF (0.0033–0.04 Hz), LF (0.04–0.15 Hz) and HF (0.15–0.40 Hz) powers were integrated by the trapezoid rule.",
                    show(p, "interpolation_hz"),
                    show(p, "interpolation").replace('_', " "),
                    show(p, "detrend"),
                    show(p, "welch_window_s")
                )
            },
        },
        BlockDef {
            id: "hrv.nonlinear",
            name: "Nonlinear HRV",
            category: Category::Hrv,
            citation: "Richman & Moorman 2000; Brennan et al. 2001 (Poincaré)",
            input: DataKind::RrIntervals,
            output: DataKind::Scalars,
            params: vec![ParamDef::int("sampen_m", 2, &[], 1, 5).advanced(), ParamDef::num("sampen_r", 0.2, &[0.15, 0.25], 0.05, 1.0)],
            outputs: vec!["sd1", "sd2", "sd1_sd2", "ellipse_area", "sampen", "sampen_m", "sampen_r_fraction"],
            rules: vec!["GEN-011", "ECG-003", "ECG-010", "ECG-013", "ECG-015", "ECG-018"],
            guarantees: |f, _| scalar_facts(f),
            run: run_nonlinear,
            python: |p, _, o| format!("{o} = fw_hrv_nonlinear(rr_ms, m={}, r_fraction={})", py(p, "sampen_m"), py(p, "sampen_r")),
            methods: |p, _| {
                format!("Poincaré SD1 and SD2 and sample entropy (m = {}, r = {} × SD) were computed.", show(p, "sampen_m"), show(p, "sampen_r"))
            },
        },
    ]
}
