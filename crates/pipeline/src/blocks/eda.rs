//! EDA pack: tonic/phasic decomposition, SCR detection, event-related SCR, artifact checks.

use super::{multi_output, scalars_output, simple, simple_with_facts};
use crate::{BlockDef, Category, ParamDef, RunInput, Scalar, StepOutput, Value};
use fiduwave_biosignal::eda::{self, TonicMethod};
use fiduwave_signal_model::{Channel, DataKind, Dimension, Event, EventSource, Params, ParamsExt, SignalFacts, Unit};
use std::collections::BTreeMap;

fn decompose(ch: &Channel, p: &Params) -> Result<(Vec<f64>, Vec<f64>), String> {
    let method = TonicMethod::parse(p.str_or("method", "smooth_median")).ok_or("unknown method")?;
    eda::decompose(&ch.data, ch.fs, method, p.f64_or("cutoff_hz", 0.05), p.f64_or("median_s", 8.0)).map_err(|e| e.to_string())
}

fn run_decompose(input: &RunInput, p: &Params) -> Result<StepOutput, String> {
    let ch = input.signal()?;
    let (tonic, phasic) = decompose(ch, p)?;
    let mut t = ch.clone();
    t.data = tonic.clone();
    t.name = format!("{} tonic (SCL)", ch.name);
    let mut ph = ch.clone();
    ph.data = phasic;
    ph.name = format!("{} phasic", ch.name);
    let mut out = multi_output(input, vec![t, ph]);
    out.scalars.insert("scl_mean".into(), Scalar::new(fiduwave_dsp::stats::mean(&tonic), ch.unit.symbol(), "eda.decompose.out.scl_mean"));
    Ok(out)
}

/// The smallest response that counts, written in microsiemens.
fn least_response(ch: &Channel, p: &Params) -> Result<f64, String> {
    is_conductance(ch)?;
    Ok(super::limit_in(ch.unit, p.f64_or("min_amplitude", 0.02), Unit::Microsiemens))
}

fn is_conductance(ch: &Channel) -> Result<(), String> {
    super::measured_as(
        ch,
        &[Dimension::Conductance],
        "the conductance of the skin in microsiemens; 'Convert units / apply gain' turns the volts of a sensor into it",
    )
}

fn run_scr(input: &RunInput, p: &Params) -> Result<StepOutput, String> {
    let ch = input.signal()?;
    let (tonic, phasic) = decompose(ch, p)?;
    let scrs = eda::detect_scr(&phasic, ch.fs, least_response(ch, p)?, p.f64_or("min_distance_s", 1.0));
    let m = eda::summary(&tonic, &scrs, ch.duration_s());
    let events: Vec<Event> = scrs
        .iter()
        .map(|s| Event {
            time_s: ch.start_s + s.onset_s,
            label: format!("SCR {}", super::told_in(ch.unit, s.amplitude, Unit::Microsiemens, 3)),
            duration_s: Some(s.rise_time_s),
            channel: None,
            source: EventSource::Detector("eda.scr".into()),
        })
        .collect();
    let in_unit = |key: &str| key.ends_with("_amplitude") || ["scl_mean", "scl_min", "scl_max"].contains(&key);
    let per_minute = format!("{}/min", ch.unit.symbol());
    let mut out = scalars_output(input, "eda.scr", "", &m)
        .with_unit(ch.unit.symbol(), in_unit)
        .with_unit(&per_minute, |key| key == "scl_slope_per_min")
        .with_events(events);
    let mut ph = ch.clone();
    ph.data = phasic;
    ph.name = format!("{} phasic", ch.name);
    out.extra = Some(Value::Signal(ph));
    Ok(out)
}

fn run_event_related(input: &RunInput, p: &Params) -> Result<StepOutput, String> {
    let ch = input.signal()?;
    let (_, phasic) = decompose(ch, p)?;
    let scrs = eda::detect_scr(&phasic, ch.fs, least_response(ch, p)?, 1.0);
    let times: Vec<f64> = super::event_times(input, p.str_or("event_label", "")).iter().map(|t| t - ch.start_s).collect();
    if times.is_empty() {
        return Err("no events found".into());
    }
    let (amps, rate) = eda::event_related(&scrs, &times, (p.f64_or("window_start_s", 1.0), p.f64_or("window_end_s", 4.0)));
    let mut m = BTreeMap::new();
    m.insert("n_events".into(), times.len() as f64);
    m.insert("response_rate".into(), rate);
    let responded: Vec<f64> = amps.iter().copied().filter(|a| *a > 0.0).collect();
    m.insert("mean_amplitude_responded".into(), if responded.is_empty() { 0.0 } else { fiduwave_dsp::stats::mean(&responded) });
    m.insert("mean_amplitude_all".into(), fiduwave_dsp::stats::mean(&amps));
    let mut out = scalars_output(input, "eda.event_related", "", &m).with_unit(ch.unit.symbol(), |key| key.starts_with("mean_amplitude"));
    out.extra = Some(Value::Waveform { t_s: times.clone(), y: amps, unit: ch.unit, name: "SCR amplitude per event".into() });
    Ok(out)
}

fn run_artifacts(input: &RunInput, _p: &Params) -> Result<StepOutput, String> {
    let ch = input.signal()?;
    is_conductance(ch)?;
    let k = ch.unit.conversion_factor(Unit::Microsiemens).unwrap_or(1.0);
    let (frac, reasons) = eda::artifacts(&ch.data.iter().map(|v| k * v).collect::<Vec<_>>(), ch.fs);
    let events: Vec<Event> = reasons
        .iter()
        .map(|(t, d, r)| Event {
            time_s: ch.start_s + t,
            label: format!("EDA artifact: {r}"),
            duration_s: Some(*d),
            channel: None,
            source: EventSource::Detector("eda.artifacts".into()),
        })
        .collect();
    let mut m = BTreeMap::new();
    m.insert("bad_fraction".into(), frac);
    m.insert("n_segments".into(), reasons.len() as f64);
    let mut out = scalars_output(input, "eda.artifacts", "", &m).with_events(events);
    out.dynamic.kept_pct = Some(100.0 * (1.0 - frac));
    Ok(out)
}

fn multi_facts(f: &SignalFacts, _p: &Params) -> SignalFacts {
    let mut g = f.clone();
    g.kind = DataKind::Multi;
    g
}

pub fn blocks() -> Vec<BlockDef> {
    let method = || {
        vec![
            ParamDef::choice("method", "smooth_median", &["highpass"], &["smooth_median", "highpass"]),
            ParamDef::num("cutoff_hz", 0.05, &[0.03, 0.1], 0.001, 2.0).advanced(),
            ParamDef::num("median_s", 8.0, &[4.0, 16.0], 0.5, 120.0).advanced(),
        ]
    };
    vec![
        simple_with_facts(
            "eda.decompose",
            "Tonic / phasic decomposition",
            Category::Eda,
            "Boucsein 2012; NeuroKit2 'smoothmedian'",
            DataKind::Samples,
            DataKind::Multi,
            method(),
            vec!["scl_mean"],
            vec![],
            multi_facts,
            run_decompose,
        ),
        simple(
            "eda.scr",
            "Skin conductance responses",
            Category::Eda,
            "Boucsein 2012; Society for Psychophysiological Research 2012",
            DataKind::Samples,
            DataKind::Scalars,
            [method(), vec![ParamDef::num("min_amplitude", 0.02, &[0.01, 0.05], 0.001, 10.0), ParamDef::num("min_distance_s", 1.0, &[], 0.1, 60.0)]]
                .concat(),
            vec![
                "scr_count",
                "scr_per_min",
                "scr_mean_amplitude",
                "scr_max_amplitude",
                "scr_mean_rise_s",
                "scl_mean",
                "scl_min",
                "scl_max",
                "scl_slope_per_min",
            ],
            vec![],
            run_scr,
        ),
        simple(
            "eda.event_related",
            "Event-related SCR",
            Category::Eda,
            "Boucsein 2012",
            DataKind::Samples,
            DataKind::Scalars,
            [
                method(),
                vec![
                    ParamDef::text("event_label", ""),
                    ParamDef::num("window_start_s", 1.0, &[], 0.0, 30.0),
                    ParamDef::num("window_end_s", 4.0, &[3.0, 5.0], 0.1, 60.0),
                    ParamDef::num("min_amplitude", 0.02, &[0.01], 0.001, 10.0),
                ],
            ]
            .concat(),
            vec!["n_events", "response_rate", "mean_amplitude_responded", "mean_amplitude_all"],
            vec![],
            run_event_related,
        ),
        simple(
            "eda.artifacts",
            "EDA artifact check",
            Category::Eda,
            "Bari et al. 2026 (EDA artifacts review)",
            DataKind::Samples,
            DataKind::Scalars,
            vec![],
            vec!["bad_fraction", "n_segments"],
            vec![],
            run_artifacts,
        ),
    ]
}
