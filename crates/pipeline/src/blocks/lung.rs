//! Lung-sound pack: crackles, wheezes, breath cycles from the sound envelope.

use super::{scalars_output, simple};
use crate::{BlockDef, Category, ParamDef, RunInput, StepOutput};
use fiduwave_biosignal::lung;
use fiduwave_signal_model::{DataKind, Event, EventSource, Params, ParamsExt};
use std::collections::BTreeMap;

fn run_adventitious(input: &RunInput, p: &Params) -> Result<StepOutput, String> {
    let ch = input.signal()?;
    let crackles = lung::crackles(&ch.data, ch.fs, p.f64_or("crackle_threshold", 4.0)).map_err(|e| e.to_string())?;
    let wheezes =
        lung::wheezes(&ch.data, ch.fs, p.f64_or("wheeze_peak_ratio", 20.0), p.f64_or("wheeze_min_duration_s", 0.08)).map_err(|e| e.to_string())?;
    let m = lung::summary(&crackles, &wheezes, ch.duration_s());
    let mut events: Vec<Event> = crackles
        .iter()
        .map(|c| Event {
            time_s: ch.start_s + c.time_s,
            label: format!("crackle {:.0} Hz {:.1} ms", c.peak_frequency_hz, c.duration_ms),
            duration_s: Some(c.duration_ms / 1000.0),
            channel: None,
            source: EventSource::Detector("lung.adventitious".into()),
        })
        .collect();
    events.extend(wheezes.iter().map(|w| Event {
        time_s: ch.start_s + w.start_s,
        label: format!("wheeze {:.0} Hz", w.frequency_hz),
        duration_s: Some(w.duration_s),
        channel: None,
        source: EventSource::Detector("lung.adventitious".into()),
    }));
    Ok(scalars_output(input, "lung.adventitious", "", &m)
        .with_events(events)
        .with_text("Research screening only (CORSA-style definitions). Counts depend on recording quality; this is not a diagnosis."))
}

fn run_breath_cycles(input: &RunInput, _p: &Params) -> Result<StepOutput, String> {
    let ch = input.signal()?;
    let (cycles, rate) = lung::breath_cycles(&ch.data, ch.fs).map_err(|e| e.to_string())?;
    let events: Vec<Event> = cycles
        .iter()
        .map(|(a, b)| Event {
            time_s: ch.start_s + a,
            label: "breath cycle".into(),
            duration_s: Some(b - a),
            channel: None,
            source: EventSource::Detector("lung.breath_cycles".into()),
        })
        .collect();
    let mut m = BTreeMap::new();
    m.insert("n_cycles".into(), cycles.len() as f64);
    m.insert("rate_bpm".into(), rate);
    m.insert("mean_cycle_s".into(), if cycles.is_empty() { f64::NAN } else { cycles.iter().map(|c| c.1 - c.0).sum::<f64>() / cycles.len() as f64 });
    let mut out = scalars_output(input, "lung.breath_cycles", "", &m).with_events(events);
    out.dynamic.breathing_hz = Some(rate / 60.0);
    Ok(out)
}

pub fn blocks() -> Vec<BlockDef> {
    vec![
        simple(
            "lung.adventitious",
            "Crackles & wheezes",
            Category::LungSound,
            "Sovijärvi et al. 2000 (CORSA)",
            DataKind::Samples,
            DataKind::Scalars,
            vec![
                ParamDef::num("crackle_threshold", 4.0, &[3.0, 6.0], 1.0, 50.0),
                ParamDef::num("wheeze_peak_ratio", 20.0, &[10.0, 40.0], 2.0, 500.0),
                ParamDef::num("wheeze_min_duration_s", 0.08, &[0.1], 0.02, 2.0),
            ],
            vec!["crackle_count", "crackles_per_min", "fine_crackles_pct", "wheeze_count", "wheeze_time_pct", "wheeze_mean_frequency_hz"],
            vec!["AUD-001"],
            run_adventitious,
        ),
        simple(
            "lung.breath_cycles",
            "Breath cycles from sound",
            Category::LungSound,
            "none",
            DataKind::Samples,
            DataKind::Scalars,
            vec![],
            vec!["n_cycles", "rate_bpm", "mean_cycle_s"],
            vec!["AUD-001"],
            run_breath_cycles,
        ),
    ]
}
