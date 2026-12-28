//! Heart-sound (phonocardiogram) pack: Shannon envelope, S1/S2 segmentation, murmur features.

use super::{alert, derived_signal, simple, simple_with_facts};
use crate::{BlockDef, Category, ParamDef, RunInput, Scalar, StepOutput, Value};
use fiduwave_biosignal::pcg;
use fiduwave_signal_model::{DataKind, Event, EventSource, Params, ParamsExt, SignalFacts, Unit};

fn run_envelope(input: &RunInput, p: &Params) -> Result<StepOutput, String> {
    let ch = input.signal()?;
    let env = pcg::shannon_envelope(&ch.data, ch.fs, p.f64_or("window_s", 0.02)).map_err(|e| e.to_string())?;
    let mut out = derived_signal(input, env, "Shannon envelope")?;
    if let Value::Signal(c) = &mut out.value {
        c.unit = Unit::Au;
    }
    Ok(out)
}

fn run_s1s2(input: &RunInput, p: &Params) -> Result<StepOutput, String> {
    let ch = input.signal()?;
    let hs = pcg::s1_s2(&ch.data, ch.fs, p.f64_or("threshold_sd", 0.5)).map_err(|e| e.to_string())?;
    let mut events: Vec<Event> = hs
        .s1
        .iter()
        .map(|&i| Event {
            time_s: ch.time_of(i),
            label: "S1".into(),
            duration_s: None,
            channel: None,
            source: EventSource::Detector("pcg.s1s2".into()),
        })
        .collect();
    events.extend(hs.s2.iter().map(|&i| Event {
        time_s: ch.time_of(i),
        label: "S2".into(),
        duration_s: None,
        channel: None,
        source: EventSource::Detector("pcg.s1s2".into()),
    }));
    events.sort_by(|a, b| a.time_s.total_cmp(&b.time_s));
    let m = pcg::murmur_features(&ch.data, ch.fs, &hs);
    let mut facts = input.facts.clone();
    facts.kind = DataKind::Peaks;
    let t_s: Vec<f64> = hs.s1.iter().map(|&i| ch.time_of(i)).collect();
    let mut out = StepOutput::new(Value::Peaks { idx: hs.s1.clone(), fs: ch.fs, t_s }, facts).with_events(events).with_scalars("pcg.s1s2", "", &m);
    out.scalars.insert("n_s1".into(), Scalar::new(hs.s1.len() as f64, "", "pcg.s1s2.out.n_s1"));
    out.scalars.insert("n_s2".into(), Scalar::new(hs.s2.len() as f64, "", "pcg.s1s2.out.n_s2"));
    let marked = hs.s1.len().min(hs.s2.len());
    if hs.periodicity < 0.12 || 2 * marked < hs.beats {
        let message =
            format!("One beat is only {:.0}% like the next, and {marked} of {} beats have both sounds.", 100.0 * hs.periodicity.max(0.0), hs.beats);
        out.dynamic.alerts.push(alert(
            "PCG-001",
            message,
            "Listen to the recording and look at the marks; take a stretch without speech, movement and rubbing.",
        ));
    }
    let mut env = ch.clone();
    env.data = hs.envelope.clone();
    env.unit = Unit::Au;
    env.name = format!("{} envelope", ch.name);
    out.extra = Some(Value::Signal(env));
    Ok(out.with_text("Research screening only: S1/S2 timing and energy ratios are not a diagnosis."))
}

fn peaks_facts(f: &SignalFacts, _p: &Params) -> SignalFacts {
    let mut g = f.clone();
    g.kind = DataKind::Peaks;
    g
}

pub fn blocks() -> Vec<BlockDef> {
    vec![
        simple(
            "pcg.envelope",
            "Shannon energy envelope",
            Category::HeartSound,
            "Liang, Lukkarinen & Hartimo 1997",
            DataKind::Samples,
            DataKind::Samples,
            vec![ParamDef::num("window_s", 0.02, &[0.01, 0.04], 0.001, 1.0)],
            vec![],
            vec!["AUD-001"],
            run_envelope,
        ),
        simple_with_facts(
            "pcg.s1s2",
            "S1/S2 segmentation & murmur features",
            Category::HeartSound,
            "Schmidt et al. 2010 (clicks, rhythm from the envelope); Springer et al. 2016 (concepts)",
            DataKind::Samples,
            DataKind::Peaks,
            vec![ParamDef::num("threshold_sd", 0.5, &[0.3, 0.8], -2.0, 5.0)],
            vec![
                "heart_rate_bpm",
                "systole_s",
                "diastole_s",
                "systolic_energy_ratio",
                "diastolic_energy_ratio",
                "systolic_centroid_hz",
                "periodicity",
                "n_s1",
                "n_s2",
            ],
            vec!["AUD-001", "PCG-001"],
            peaks_facts,
            run_s1s2,
        ),
    ]
}
