//! ECG blocks: R-peak detection, quality, template beat and ECG-derived respiration.

use super::{facts_from_channel, fmt, py, show};
use crate::value::Scalar;
use crate::{BlockDef, Category, ParamDef, RunInput, StepOutput, Value};
use fiduwave_biosignal::ecg::{PanTompkinsParams, SqiParams, derived_respiration, pan_tompkins, quality_strip, template_beat};
use fiduwave_biosignal::hrv::{RrSeries, estimate_rhythm};
use fiduwave_rules::DynamicFacts;
use fiduwave_signal_model::{Channel, DataKind, Event, EventSource, Params, ParamsExt, SignalFacts, SignalType};
use std::collections::BTreeMap;

/// Rate of the breathing signal made from the heights of the R peaks.
const EDR_HZ: f64 = 4.0;

fn pt_params(p: &Params) -> PanTompkinsParams {
    PanTompkinsParams {
        low_hz: p.f64_or("low_hz", 5.0),
        high_hz: p.f64_or("high_hz", 15.0),
        filter_order: p.usize_or("filter_order", 3),
        integration_ms: p.f64_or("integration_ms", 150.0),
        refractory_ms: p.f64_or("refractory_ms", 200.0),
        t_wave_ms: p.f64_or("t_wave_ms", 360.0),
        search_back_factor: 1.66,
    }
}

fn run_rpeaks(i: &RunInput, p: &Params) -> Result<StepOutput, String> {
    let ch = i.value.as_signal().ok_or("R-peak detection needs a sampled ECG")?;
    let det = pan_tompkins(&ch.data, ch.fs, &pt_params(p)).map_err(|e| e.to_string())?;
    let t_s: Vec<f64> = det.peaks.iter().map(|&k| ch.time_of(k)).collect();
    let rr = RrSeries::from_peaks(&det.peaks, ch.fs);
    let (rhythm, rfacts) = estimate_rhythm(&rr, &i.recording.af_intervals());
    let mut scalars = BTreeMap::new();
    let mean_hr = if rr.is_empty() { f64::NAN } else { 60000.0 / (rr.rr_ms.iter().sum::<f64>() / rr.len() as f64) };
    scalars.insert("n_beats".into(), Scalar::new(det.peaks.len() as f64, "beats", "ecg.rpeaks.out.n_beats"));
    scalars.insert("mean_hr".into(), Scalar::new(mean_hr, "bpm", "ecg.rpeaks.out.mean_hr"));
    scalars.insert("n_searchback".into(), Scalar::new(det.searchback_peaks.len() as f64, "beats", "ecg.rpeaks.out.n_searchback"));
    let events: Vec<Event> = t_s
        .iter()
        .map(|&t| Event { time_s: t, label: "R".into(), duration_s: None, channel: None, source: EventSource::Detector("ecg.rpeaks".into()) })
        .collect();
    let mut facts = i.facts.clone();
    facts.kind = DataKind::Peaks;
    facts.rhythm = rhythm;
    facts.n_intervals = Some(rr.len());
    let dynamic = DynamicFacts {
        duration_s: Some(rr.duration_s),
        n_intervals: Some(rr.len()),
        rhythm: Some(rhythm),
        rr_min_ms: rr.rr_ms.iter().cloned().reduce(f64::min),
        rr_max_ms: rr.rr_ms.iter().cloned().reduce(f64::max),
        ectopic_fraction: rfacts.get("ectopic_fraction").copied(),
        ..Default::default()
    };
    Ok(StepOutput {
        value: Value::Peaks { idx: det.peaks, fs: ch.fs, t_s },
        scalars,
        facts,
        dynamic,
        events,
        extra: Some(Value::Rr(rr)),
        quality: None,
        text: None,
        plots: Vec::new(),
    })
}

fn run_quality(i: &RunInput, p: &Params) -> Result<StepOutput, String> {
    let ch = i.value.as_signal().ok_or("quality scoring needs a sampled ECG")?;
    let strip = quality_strip(
        &ch.data,
        ch.fs,
        &SqiParams {
            window_s: p.f64_or("window_s", 5.0),
            good_threshold: p.f64_or("good_threshold", 0.7),
            fair_threshold: p.f64_or("fair_threshold", 0.4),
        },
    );
    let kept = strip.kept_percent();
    let mean_score = if strip.scores.is_empty() { f64::NAN } else { strip.scores.iter().sum::<f64>() / strip.scores.len() as f64 };
    let mut facts = i.facts.clone();
    facts.kept_pct = Some(kept);
    let mut out = StepOutput::signal(ch.clone(), facts);
    out.scalars.insert("kept_pct".into(), Scalar::new(kept, "%", "ecg.quality.out.kept_pct"));
    out.scalars.insert("mean_score".into(), Scalar::new(mean_score, "", "ecg.quality.out.mean_score"));
    out.dynamic.kept_pct = Some(kept);
    out.quality = Some(strip);
    Ok(out)
}

fn run_template(i: &RunInput, p: &Params) -> Result<StepOutput, String> {
    let (idx, fs) = i.value.as_peaks().ok_or("the average beat needs R peaks as input")?;
    let ecg = i.source_signal.ok_or("the average beat needs the ECG that produced the peaks")?;
    let (t, y, n) = template_beat(&ecg.data, fs, idx, p.f64_or("before_s", 0.25), p.f64_or("after_s", 0.45));
    let r_amp = y.iter().cloned().fold(f64::NEG_INFINITY, f64::max);
    let t_amp = t.iter().zip(&y).filter(|(tt, _)| **tt >= 0.15 && **tt <= 0.4).map(|(_, v)| v.abs()).fold(0.0, f64::max);
    let unit = ecg.unit.symbol();
    let mut scalars = BTreeMap::new();
    scalars.insert("n_beats_averaged".into(), Scalar::new(n as f64, "beats", "ecg.template_beat.out.n_beats_averaged"));
    scalars.insert("r_amplitude".into(), Scalar::new(r_amp, unit, "ecg.template_beat.out.r_amplitude"));
    scalars.insert("t_amplitude".into(), Scalar::new(t_amp, unit, "ecg.template_beat.out.t_amplitude"));
    let mut facts = i.facts.clone();
    facts.kind = DataKind::Scalars;
    Ok(StepOutput {
        value: Value::Waveform { t_s: t, y, unit: ecg.unit, name: "average beat".into() },
        scalars,
        facts,
        dynamic: DynamicFacts::default(),
        events: Vec::new(),
        extra: None,
        quality: None,
        text: None,
        plots: Vec::new(),
    })
}

fn run_respiration(i: &RunInput, _p: &Params) -> Result<StepOutput, String> {
    let (idx, fs) = i.value.as_peaks().ok_or("ECG-derived respiration needs R peaks as input")?;
    let ecg = i.source_signal.ok_or("ECG-derived respiration needs the ECG that produced the peaks")?;
    let mut scalars = BTreeMap::new();
    let mut facts = i.facts.clone();
    facts.kind = DataKind::Scalars;
    let mut dynamic = DynamicFacts::default();
    let mut text = None;
    let value = match derived_respiration(&ecg.data, fs, idx) {
        Some((f, t, series)) => {
            scalars.insert("breathing_hz".into(), Scalar::new(f, "Hz", "ecg.respiration.out.breathing_hz"));
            scalars.insert("breaths_per_min".into(), Scalar::new(f * 60.0, "breaths/min", "ecg.respiration.out.breaths_per_min"));
            let mut wave = Channel::new("breathing from the ECG", SignalType::Respiration, ecg.unit, EDR_HZ, series);
            wave.start_s = ecg.start_s + t[0];
            facts = facts_from_channel(&facts, &wave);
            if f.is_finite() {
                facts.breathing_hz = Some(f);
                dynamic.breathing_hz = Some(f);
            } else {
                text = Some("No breathing rhythm stands out in the heights of the R peaks, so no breathing rate is given.".to_string());
            }
            Value::Signal(wave)
        }
        None => Value::Refused { reason: "too few beats to estimate breathing".into() },
    };
    Ok(StepOutput { value, scalars, facts, dynamic, events: Vec::new(), extra: None, quality: None, text, plots: Vec::new() })
}

pub fn blocks() -> Vec<BlockDef> {
    vec![
        BlockDef {
            id: "ecg.rpeaks",
            name: "R-peak detection (Pan–Tompkins)",
            category: Category::Ecg,
            citation: "Pan & Tompkins 1985, IEEE Trans Biomed Eng 32:230–236",
            input: DataKind::Samples,
            output: DataKind::Peaks,
            params: vec![
                ParamDef::num("low_hz", 5.0, &[], 0.5, 40.0).advanced(),
                ParamDef::num("high_hz", 15.0, &[], 5.0, 60.0).advanced(),
                ParamDef::int("filter_order", 3, &[1, 2], 1, 6).advanced(),
                ParamDef::num("integration_ms", 150.0, &[120.0, 180.0], 40.0, 400.0),
                ParamDef::num("refractory_ms", 200.0, &[250.0], 50.0, 1000.0),
                ParamDef::num("t_wave_ms", 360.0, &[], 200.0, 600.0).advanced(),
            ],
            outputs: vec!["n_beats", "mean_hr", "n_searchback"],
            rules: vec!["ECG-009", "ECG-014", "ECG-017"],
            guarantees: |f, _| {
                let mut g = f.clone();
                g.kind = DataKind::Peaks;
                g
            },
            run: run_rpeaks,
            python: |p, i, o| {
                format!(
                    "{o} = fw_pan_tompkins({i}, fs, low_hz={}, high_hz={}, order={}, integration_ms={}, refractory_ms={}, t_wave_ms={})\nrr_ms = np.diff({o}) / fs * 1000.0\nrr_t = {o}[1:] / fs",
                    py(p, "low_hz"),
                    py(p, "high_hz"),
                    py(p, "filter_order"),
                    py(p, "integration_ms"),
                    py(p, "refractory_ms"),
                    py(p, "t_wave_ms")
                )
            },
            methods: |p, f| {
                format!(
                    "R peaks were detected with a Pan–Tompkins algorithm ({}–{} Hz zero-phase band-pass, derivative, squaring, {} ms moving-window integration, adaptive thresholds with search-back, {} ms refractory period) on the {} Hz ECG, and refined to the maximum of the band-passed signal.",
                    show(p, "low_hz"),
                    show(p, "high_hz"),
                    show(p, "integration_ms"),
                    show(p, "refractory_ms"),
                    fmt(f.fs)
                )
            },
        },
        BlockDef {
            id: "ecg.quality",
            name: "ECG signal quality",
            category: Category::Ecg,
            citation: "Orphanidou et al. 2015, IEEE J Biomed Health Inform 19:832-838",
            input: DataKind::Samples,
            output: DataKind::Samples,
            params: vec![
                ParamDef::num("window_s", 5.0, &[2.0, 10.0], 1.0, 60.0),
                ParamDef::num("good_threshold", 0.7, &[0.6, 0.8], 0.0, 1.0).advanced(),
                ParamDef::num("fair_threshold", 0.4, &[0.3, 0.5], 0.0, 1.0).advanced(),
            ],
            outputs: vec!["kept_pct", "mean_score"],
            rules: vec![],
            guarantees: |f, _| f.clone(),
            run: run_quality,
            python: |p, i, o| {
                format!(
                    "{o} = {i}  # quality scoring is reported, it does not change the samples\nkept_pct = fw_ecg_kept_percent({i}, fs, window_s={}, fair_threshold={})",
                    py(p, "window_s"),
                    py(p, "fair_threshold")
                )
            },
            methods: |p, _| {
                format!(
                    "Signal quality was scored in {} s windows by template matching (likeness of each beat to the median beat) and by the noise between the beats relative to their height, with flatline and clipping checks; the percentage of usable windows is reported with every result.",
                    show(p, "window_s")
                )
            },
        },
        BlockDef {
            id: "ecg.template_beat",
            name: "Average beat",
            category: Category::Ecg,
            citation: "none",
            input: DataKind::Peaks,
            output: DataKind::Scalars,
            params: vec![ParamDef::num("before_s", 0.25, &[0.2, 0.3], 0.05, 1.0), ParamDef::num("after_s", 0.45, &[0.4, 0.5], 0.05, 1.5)],
            outputs: vec!["n_beats_averaged", "r_amplitude", "t_amplitude"],
            rules: vec!["ECG-001", "ECG-019"],
            guarantees: |f, _| {
                let mut g = f.clone();
                g.kind = DataKind::Scalars;
                g
            },
            run: run_template,
            python: |p, i, o| format!("{o} = fw_template_beat(ecg_for_peaks, {i}, fs, before_s={}, after_s={})", py(p, "before_s"), py(p, "after_s")),
            methods: |p, _| {
                format!("An average beat was formed from {} s before to {} s after each R peak.", show(p, "before_s"), show(p, "after_s"))
            },
        },
        BlockDef {
            id: "ecg.respiration",
            name: "Breathing from the ECG",
            category: Category::Ecg,
            citation: "Moody et al. 1985 (ECG-derived respiration)",
            input: DataKind::Peaks,
            output: DataKind::Samples,
            params: vec![],
            outputs: vec!["breathing_hz", "breaths_per_min"],
            rules: vec![],
            guarantees: |f, _| {
                let mut g = f.clone();
                g.kind = DataKind::Samples;
                g.signal_type = SignalType::Respiration;
                g.fs = EDR_HZ;
                g
            },
            run: run_respiration,
            python: |_, i, o| format!("{o}, breathing_hz = fw_edr(ecg_for_peaks, {i}, fs)  # 4 samples per second"),
            methods: |_, _| {
                "Breathing frequency was estimated from the R-peak amplitude series (ECG-derived respiration, interpolated at 4 Hz, Welch spectrum peak in 0.08–0.8 Hz that holds at least 30% of the power there) and checked against the HF band.".to_string()
            },
        },
    ]
}

/// PPG and ECG peaks share the Peaks value; this tells HRV blocks which label to use.
pub fn is_pulse_source(facts: &SignalFacts) -> bool {
    facts.signal_type == SignalType::Ppg
}
