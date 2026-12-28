//! Respiration pack: breath detection and rate, breath-by-breath features, apnoea events.

use super::{new_signal, scalars_output, simple, simple_with_facts};
use crate::{BlockDef, Category, ParamDef, RunInput, Scalar, StepOutput, Value};
use fiduwave_biosignal::resp;
use fiduwave_signal_model::{Channel, DataKind, Event, EventSource, Params, ParamsExt, SignalFacts, SignalType, Unit};

fn run_breaths(input: &RunInput, p: &Params) -> Result<StepOutput, String> {
    let ch = input.signal()?;
    let b = resp::breaths(&ch.data, ch.fs, p.f64_or("min_breath_s", 1.0), p.f64_or("prominence_fraction", 0.3)).map_err(|e| e.to_string())?;
    let t_s: Vec<f64> = b.peaks.iter().map(|&i| ch.time_of(i)).collect();
    let mut facts = input.facts.clone();
    facts.kind = DataKind::Peaks;
    facts.breathing_hz = Some(b.rate_bpm / 60.0);
    let m = resp::summary(&b, ch.duration_s());
    let mut out = StepOutput::new(Value::Peaks { idx: b.peaks.clone(), fs: ch.fs, t_s: t_s.clone() }, facts).with_scalars("resp.breaths", "", &m);
    out.events = t_s
        .iter()
        .map(|t| Event { time_s: *t, label: "breath".into(), duration_s: None, channel: None, source: EventSource::Detector("resp.breaths".into()) })
        .collect();
    out.dynamic.breathing_hz = Some(b.rate_bpm / 60.0);
    let mut filt = ch.clone();
    filt.data = b.filtered.clone();
    out.extra = Some(Value::Signal(filt));
    Ok(out)
}

fn run_rate_signal(input: &RunInput, p: &Params) -> Result<StepOutput, String> {
    let (peaks, fs, src) = match input.value {
        Value::Peaks { idx, fs, .. } => (idx.clone(), *fs, input.source_signal.cloned().ok_or("no upstream signal")?),
        other => return Err(format!("needs detected breaths, got {}", other.summary())),
    };
    let r = resp::rate_signal(&peaks, fs, src.len());
    let smooth_s = p.f64_or("smooth_s", 10.0);
    let data = if smooth_s > 0.0 { fiduwave_dsp::smooth::moving_average(&r, ((smooth_s * fs) as usize).max(1)) } else { r };
    let mut ch = Channel::new("respiratory rate".to_string(), SignalType::Respiration, Unit::BreathsPerMinute, fs, data);
    ch.start_s = src.start_s;
    let valid: Vec<f64> = ch.data.iter().copied().filter(|v| v.is_finite()).collect();
    let mut out = new_signal(input, ch);
    out.scalars.insert("mean_rate_bpm".into(), Scalar::new(fiduwave_dsp::stats::mean(&valid), "breaths/min", "resp.rate_signal.out.mean_rate_bpm"));
    Ok(out)
}

fn run_apnoea(input: &RunInput, p: &Params) -> Result<StepOutput, String> {
    let src = input.source_signal.cloned().ok_or("no upstream respiration signal")?;
    let b = resp::breaths(&src.data, src.fs, p.f64_or("min_breath_s", 1.0), 0.3).map_err(|e| e.to_string())?;
    let ev = resp::apnoea_events(&b, src.fs, p.f64_or("max_gap_s", 10.0), p.f64_or("amplitude_fraction", 0.3));
    let events: Vec<Event> = ev
        .iter()
        .map(|(t, d, k)| Event {
            time_s: *t,
            label: format!("apnoea-like: {k}"),
            duration_s: Some(*d),
            channel: None,
            source: EventSource::Detector("resp.apnoea".into()),
        })
        .collect();
    let total: f64 = ev.iter().map(|e| e.1).sum();
    let mut m = std::collections::BTreeMap::new();
    m.insert("n_events".into(), ev.len() as f64);
    m.insert("events_per_hour".into(), ev.len() as f64 / (src.duration_s() / 3600.0).max(1e-9));
    m.insert("total_event_time_s".into(), total);
    m.insert("longest_event_s".into(), ev.iter().map(|e| e.1).fold(0.0, f64::max));
    Ok(scalars_output(input, "resp.apnoea", "", &m)
        .with_events(events)
        .with_text("Research screening only: events are pauses or shallow stretches in the breathing signal, not a clinical diagnosis."))
}

fn peaks_facts(f: &SignalFacts, _p: &Params) -> SignalFacts {
    let mut g = f.clone();
    g.kind = DataKind::Peaks;
    g
}

fn samples_facts(f: &SignalFacts, _p: &Params) -> SignalFacts {
    let mut g = f.clone();
    g.kind = DataKind::Samples;
    g
}

pub fn blocks() -> Vec<BlockDef> {
    vec![
        simple_with_facts(
            "resp.breaths",
            "Breath detection & rate",
            Category::Respiration,
            "none",
            DataKind::Samples,
            DataKind::Peaks,
            vec![ParamDef::num("min_breath_s", 1.0, &[0.8, 1.5], 0.2, 30.0), ParamDef::num("prominence_fraction", 0.3, &[0.2, 0.5], 0.01, 5.0)],
            vec![
                "n_breaths",
                "rate_bpm",
                "rate_spectral_bpm",
                "mean_amplitude",
                "amplitude_cv",
                "interval_sd_s",
                "mean_ti_s",
                "mean_te_s",
                "ti_te_ratio",
                "duration_s",
            ],
            vec![],
            peaks_facts,
            run_breaths,
        ),
        simple_with_facts(
            "resp.rate_signal",
            "Respiratory rate signal",
            Category::Respiration,
            "none",
            DataKind::Peaks,
            DataKind::Samples,
            vec![ParamDef::num("smooth_s", 10.0, &[], 0.0, 600.0)],
            vec!["mean_rate_bpm"],
            vec![],
            samples_facts,
            run_rate_signal,
        ),
        simple(
            "resp.apnoea",
            "Apnoea-like events (research)",
            Category::Respiration,
            "none",
            DataKind::Peaks,
            DataKind::Scalars,
            vec![
                ParamDef::num("max_gap_s", 10.0, &[8.0, 15.0], 2.0, 120.0),
                ParamDef::num("amplitude_fraction", 0.3, &[], 0.01, 1.0),
                ParamDef::num("min_breath_s", 1.0, &[], 0.2, 30.0).advanced(),
            ],
            vec!["n_events", "events_per_hour", "total_event_time_s", "longest_event_s"],
            vec![],
            run_apnoea,
        ),
    ]
}
