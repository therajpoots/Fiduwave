//! Breath in litres and percent: tidal volumes, the lung function test, the CO2 of every breath and
//! falls of the oxygen saturation.

use super::charts::Chart;
use super::{alert, new_signal, scalars_output, simple_with_facts};
use crate::value::palette_color;
use crate::{BlockDef, Category, ParamDef, RunInput, StepOutput, Value};
use fiduwave_biosignal::breath;
use fiduwave_dsp::stats;
use fiduwave_signal_model::{Channel, DataKind, Dimension, Event, EventSource, Params, ParamsExt, SignalFacts, SignalType, Unit};
use std::collections::BTreeMap;

/// The flow in litres a second with the wanted sign: made from a volume when that was recorded.
fn flow_of(ch: &Channel, positive_is: &str, wanted: &str) -> Vec<f64> {
    let sign = if positive_is == wanted { 1.0 } else { -1.0 };
    if ch.unit == Unit::Litre {
        let last = ch.len().saturating_sub(1);
        return (0..ch.len())
            .map(|i| {
                sign * (ch.data[(i + 1).min(last)] - ch.data[i.saturating_sub(1)]) * ch.fs / ((i + 1).min(last) - i.saturating_sub(1)).max(1) as f64
            })
            .collect();
    }
    ch.data.iter().map(|v| sign * v).collect()
}

fn run_volumes(input: &RunInput, p: &Params) -> Result<StepOutput, String> {
    let ch = input.signal()?;
    let flow = flow_of(ch, p.str_or("positive_is", "in"), "in");
    let b = breath::breaths(&flow, ch.fs, p.f64_or("level", 0.1)).map_err(|e| e.to_string())?;
    if b.is_empty() {
        return Err("no whole breath was found".into());
    }
    let mean = |f: fn(&breath::Breath) -> f64| stats::mean(&b.iter().map(f).collect::<Vec<_>>());
    let (inhaled, exhaled) = (mean(|b| b.inhaled_l), mean(|b| b.exhaled_l));
    let rate = 60.0 / mean(|b| b.ti_s + b.te_s);
    let mut m = BTreeMap::new();
    m.insert("tidal_volume".into(), 0.5 * (inhaled + exhaled));
    m.insert("minute_ventilation".into(), 0.5 * (inhaled + exhaled) * rate);
    m.insert("breaths_per_min".into(), rate);
    m.insert("ti_s".into(), mean(|b| b.ti_s));
    m.insert("te_s".into(), mean(|b| b.te_s));
    m.insert("duty_cycle_pct".into(), 100.0 * mean(|b| b.ti_s / (b.ti_s + b.te_s)));
    m.insert("peak_flow_in".into(), mean(|b| b.peak_in));
    m.insert("peak_flow_out".into(), mean(|b| b.peak_out));
    let leak = 100.0 * (inhaled - exhaled) / inhaled.max(1e-9);
    m.insert("leak_pct".into(), leak);
    m.insert("n_breaths".into(), b.len() as f64);
    // the volume starts at zero with every breath, so a small error of the flow cannot add up
    let sum = breath::volume(&flow, ch.fs);
    let starts: Vec<usize> = b.iter().map(|b| (b.start_s * ch.fs).round() as usize).collect();
    let data: Vec<f64> = (0..sum.len())
        .map(|i| sum[i] - starts.partition_point(|s| *s <= i).checked_sub(1).map_or(sum[starts[0].min(sum.len() - 1)], |k| sum[starts[k]]))
        .collect();
    let mut c = Channel::new("volume of the lungs".to_string(), SignalType::Airflow, Unit::Litre, ch.fs, data);
    c.start_s = ch.start_s;
    let mut out = new_signal(input, c)
        .with_scalars("resp.volumes", "", &m)
        .with_unit("L", |k| k == "tidal_volume")
        .with_unit("L/min", |k| k == "minute_ventilation")
        .with_unit("L/s", |k| k.starts_with("peak_flow"))
        .with_unit("breaths/min", |k| k == "breaths_per_min");
    out.events = b
        .iter()
        .map(|b| Event {
            time_s: ch.start_s + b.start_s,
            label: "breath".into(),
            duration_s: Some(b.ti_s),
            channel: None,
            source: EventSource::Detector("resp.volumes".into()),
        })
        .collect();
    if leak.abs() > 15.0 {
        out.dynamic.alerts.push(alert(
            "RSP-003",
            format!(
                "{} {}% more air goes in than comes out.",
                if leak > 0.0 { "On average" } else { "There is a loss of the other sign:" },
                super::fmt(leak)
            ),
            "Look for a leak at the mouthpiece, or set the zero of the flow meter again.",
        ));
    }
    let t: Vec<f64> = b.iter().map(|b| ch.start_s + b.start_s).collect();
    Chart::new("Air of every breath", "time (s)", "L").stem("breathed in", &t, &b.iter().map(|b| b.inhaled_l).collect::<Vec<_>>()).draw(&mut out);
    Ok(out)
}

fn run_spirometry(input: &RunInput, p: &Params) -> Result<StepOutput, String> {
    let ch = input.signal()?;
    let flow = flow_of(ch, p.str_or("positive_is", "out"), "out");
    let s = breath::spirometry(&flow, ch.fs).map_err(|e| e.to_string())?;
    let mut m = BTreeMap::new();
    m.insert("fev1".into(), s.fev1_l);
    m.insert("fvc".into(), s.fvc_l);
    m.insert("fev1_fvc_pct".into(), 100.0 * s.fev1_l / s.fvc_l);
    m.insert("peak_flow".into(), s.peak_flow);
    m.insert("fef25_75".into(), s.fef25_75);
    m.insert("forced_time_s".into(), s.forced_time_s);
    m.insert("back_extrapolated_ml".into(), 1000.0 * s.back_extrapolated_l);
    m.insert("last_second_ml".into(), 1000.0 * s.last_second_l);
    m.insert("start_ok".into(), f64::from(u8::from(s.start_ok)));
    m.insert("end_ok".into(), f64::from(u8::from(s.end_ok)));
    let mut out = scalars_output(input, "resp.spirometry", "", &m)
        .with_unit("L", |k| k == "fev1" || k == "fvc")
        .with_unit("L/s", |k| k == "peak_flow" || k == "fef25_75")
        .with_unit("ml", |k| k.ends_with("_ml"));
    if !s.start_ok {
        out.dynamic.alerts.push(alert(
            "RSP-004",
            format!(
                "The breath out began slowly: {} ml were out before its start, more than 5% of the FVC and more than 100 ml.",
                super::fmt(1000.0 * s.back_extrapolated_l)
            ),
            "Repeat the test; the person must blow at once and as hard as possible.",
        ));
    }
    if !s.end_ok {
        out.dynamic.alerts.push(alert(
            "RSP-004",
            format!(
                "The lungs were not empty: {} ml came out in the last second, and the breath took {} s.",
                super::fmt(1000.0 * s.last_second_l),
                super::fmt(s.forced_time_s)
            ),
            "Repeat the test and let the person go on until nothing comes out for a second; the FVC is too small otherwise.",
        ));
    }
    Chart::new("Flow and volume", "volume out (L)", "flow out (L/s)").panel(1, 2, 1).line("", &s.volume, &s.flow).draw(&mut out);
    Chart::new("Volume over time", "time (s)", "L")
        .panel(1, 2, 2)
        .line("", &s.t_s, &s.volume)
        .points("first second", &[1.0], &[s.fev1_l], palette_color("matlab", 1), 8.0)
        .across(s.fvc_l, "FVC")
        .upright(1.0, "")
        .draw(&mut out);
    out.extra = Some(Value::Waveform { t_s: s.t_s, y: s.volume, unit: Unit::Litre, name: "volume of the forced breath".into() });
    Ok(out)
}

fn run_capnogram(input: &RunInput, p: &Params) -> Result<StepOutput, String> {
    let ch = input.signal()?;
    let b = breath::capnogram(&ch.data, ch.fs, p.f64_or("min_breath_s", 1.0)).map_err(|e| e.to_string())?;
    if b.is_empty() {
        return Err("no whole breath out was found".into());
    }
    let column = |f: fn(&breath::Exhaled) -> f64| b.iter().map(f).collect::<Vec<f64>>();
    let last = column(|b| b.end_tidal);
    let gaps: Vec<f64> = b.windows(2).map(|w| (w[1].start - w[0].start) as f64 / ch.fs).collect();
    let mut m = BTreeMap::new();
    m.insert("end_tidal".into(), stats::mean(&last));
    m.insert("end_tidal_sd".into(), if last.len() > 1 { stats::std(&last, 1) } else { f64::NAN });
    m.insert("inspired".into(), stats::mean(&column(|b| b.inspired)));
    m.insert("plateau_slope".into(), stats::median(&column(|b| b.plateau_slope)));
    m.insert("breaths_per_min".into(), 60.0 / stats::median(&gaps));
    m.insert("n_breaths".into(), b.len() as f64);
    let unit = ch.unit.symbol();
    let idx: Vec<usize> = b
        .iter()
        .map(|b| (b.start + (b.end - b.start) / 2..b.end).fold(b.start, |best, i| if ch.data[i] >= ch.data[best] { i } else { best }))
        .collect();
    let mut facts = input.facts.clone();
    facts.kind = DataKind::Peaks;
    facts.breathing_hz = Some(1.0 / stats::median(&gaps));
    let mut out = StepOutput::new(Value::Peaks { t_s: idx.iter().map(|i| ch.time_of(*i)).collect(), idx: idx.clone(), fs: ch.fs }, facts)
        .with_scalars("resp.capnogram", "", &m)
        .with_unit(unit, |k| ["end_tidal", "end_tidal_sd", "inspired"].contains(&k))
        .with_unit(&format!("{unit}/s"), |k| k == "plateau_slope")
        .with_unit("breaths/min", |k| k == "breaths_per_min");
    out.dynamic.breathing_hz = Some(1.0 / stats::median(&gaps));
    let t: Vec<f64> = idx.iter().map(|i| ch.time_of(*i)).collect();
    Chart::new("CO2 at the end of every breath", "time (s)", unit).line("", &t, &last).across(stats::mean(&last), "mean").draw(&mut out);
    Ok(out)
}

fn run_oxygen(input: &RunInput, p: &Params) -> Result<StepOutput, String> {
    let ch = input.signal()?;
    super::measured_as(ch, &[Dimension::Ratio], "an oxygen saturation in percent")?;
    let drop = p.f64_or("drop_pct", 3.0);
    // a saturation from 0 to 1 is a fraction
    let scale = if ch.unit != Unit::Percent && stats::max(&ch.data) <= 1.5 { 100.0 } else { 1.0 };
    let x: Vec<f64> = ch.data.iter().map(|v| v * scale).collect();
    let valid: Vec<f64> = x.iter().copied().filter(|v| v.is_finite() && (50.0..=100.0).contains(v)).collect();
    if valid.len() < 10 {
        return Err("there are no values between 50 and 100%; is this an oxygen saturation?".into());
    }
    let falls = breath::desaturations(&x, ch.fs, drop, p.f64_or("longest_s", 120.0));
    let hours = valid.len() as f64 / ch.fs / 3600.0;
    let below = |limit: f64| 100.0 * valid.iter().filter(|v| **v < limit).count() as f64 / valid.len() as f64;
    let mut m = BTreeMap::new();
    m.insert("events_per_hour".into(), falls.len() as f64 / hours);
    m.insert("n_events".into(), falls.len() as f64);
    m.insert("mean_saturation".into(), stats::mean(&valid));
    m.insert("lowest_saturation".into(), stats::min(&valid));
    m.insert("time_below_90_pct".into(), below(90.0));
    m.insert("mean_drop".into(), stats::mean(&falls.iter().map(|f| f.from - f.to).collect::<Vec<_>>()));
    m.insert("valid_pct".into(), 100.0 * valid.len() as f64 / x.len() as f64);
    let mut out =
        scalars_output(input, "resp.desaturation", "", &m).with_unit("%", |k| ["mean_saturation", "lowest_saturation", "mean_drop"].contains(&k));
    out.events = falls
        .iter()
        .map(|f| Event {
            time_s: ch.start_s + f.start_s,
            label: format!("falls by {}%", super::fmt(f.from - f.to)),
            duration_s: Some(f.end_s - f.start_s),
            channel: None,
            source: EventSource::Detector("resp.desaturation".into()),
        })
        .collect();
    let t: Vec<f64> = (0..x.len()).map(|i| ch.time_of(i) / 60.0).collect();
    let (fx, fy): (Vec<f64>, Vec<f64>) = falls.iter().map(|f| ((ch.start_s + f.lowest_s) / 60.0, f.to)).unzip();
    Chart::new("Oxygen saturation", "time (min)", "%")
        .panel(1, 2, 1)
        .coloured("saturation", &t, &x, palette_color("matlab", 0), 1.2)
        .points("lowest points", &fx, &fy, palette_color("matlab", 1), 5.0)
        .across(90.0, "90%")
        .draw(&mut out);
    let levels: Vec<f64> = (0..=30).map(|k| 100.0 - k as f64).collect();
    Chart::new("Time below each level", "saturation (%)", "% of the time")
        .panel(1, 2, 2)
        .line("", &levels, &levels.iter().map(|l| below(*l)).collect::<Vec<_>>())
        .draw(&mut out);
    out.text =
        Some(format!("Falls of at least {}%, for research. A diagnosis of sleep apnoea needs a sleep laboratory and a physician.", super::fmt(drop)));
    Ok(out)
}

pub fn blocks() -> Vec<BlockDef> {
    let numbers = |f: &SignalFacts, _: &Params| SignalFacts { kind: DataKind::Scalars, ..f.clone() };
    let peaks = |f: &SignalFacts, _: &Params| SignalFacts { kind: DataKind::Peaks, ..f.clone() };
    let volume =
        |f: &SignalFacts, _: &Params| SignalFacts { kind: DataKind::Samples, signal_type: SignalType::Airflow, unit: Unit::Litre, ..f.clone() };
    vec![
        simple_with_facts(
            "resp.volumes",
            "Tidal volume and ventilation",
            Category::Respiration,
            "none",
            DataKind::Samples,
            DataKind::Samples,
            vec![ParamDef::choice("positive_is", "in", &[], &["in", "out"]), ParamDef::num("level", 0.1, &[0.05, 0.2], 0.0, 0.9)],
            vec![
                "tidal_volume",
                "minute_ventilation",
                "breaths_per_min",
                "ti_s",
                "te_s",
                "duty_cycle_pct",
                "peak_flow_in",
                "peak_flow_out",
                "leak_pct",
                "n_breaths",
            ],
            vec!["RSP-002", "RSP-003"],
            volume,
            run_volumes,
        ),
        simple_with_facts(
            "resp.spirometry",
            "Lung function test (FEV1, FVC)",
            Category::Respiration,
            "Graham et al. 2019 (ATS and ERS)",
            DataKind::Samples,
            DataKind::Scalars,
            vec![ParamDef::choice("positive_is", "out", &[], &["out", "in"])],
            vec![
                "fev1",
                "fvc",
                "fev1_fvc_pct",
                "peak_flow",
                "fef25_75",
                "forced_time_s",
                "back_extrapolated_ml",
                "last_second_ml",
                "start_ok",
                "end_ok",
            ],
            vec!["RSP-002", "RSP-004"],
            numbers,
            run_spirometry,
        ),
        simple_with_facts(
            "resp.capnogram",
            "CO2 of every breath (capnogram)",
            Category::Respiration,
            "Bhavani-Shankar et al. 1995",
            DataKind::Samples,
            DataKind::Peaks,
            vec![ParamDef::num("min_breath_s", 1.0, &[0.7, 1.5], 0.1, 30.0)],
            vec!["end_tidal", "end_tidal_sd", "inspired", "plateau_slope", "breaths_per_min", "n_breaths"],
            vec![],
            peaks,
            run_capnogram,
        ),
        simple_with_facts(
            "resp.desaturation",
            "Oxygen falls (desaturations)",
            Category::Respiration,
            "Berry et al. 2012 (AASM)",
            DataKind::Samples,
            DataKind::Scalars,
            vec![ParamDef::num("drop_pct", 3.0, &[4.0], 1.0, 20.0), ParamDef::num("longest_s", 120.0, &[90.0], 10.0, 900.0)],
            vec!["events_per_hour", "n_events", "mean_saturation", "lowest_saturation", "time_below_90_pct", "mean_drop", "valid_pct"],
            vec!["RSP-005"],
            numbers,
            run_oxygen,
        ),
    ]
}
