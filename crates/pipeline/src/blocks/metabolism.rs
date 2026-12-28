//! Slow signals of the metabolism: glucose over days and the slow waves of the stomach.

use super::charts::Chart;
use super::{alert, scalars_output, simple_with_facts, start_hour};
use crate::value::palette_color;
use crate::{BlockDef, Category, ParamDef, RunInput, StepOutput, Value};
use fiduwave_biosignal::metabolic;
use fiduwave_dsp::stats;
use fiduwave_signal_model::{DataKind, Params, ParamsExt, SignalFacts, Unit};
use std::collections::BTreeMap;

fn run_glucose(input: &RunInput, p: &Params) -> Result<StepOutput, String> {
    let ch = input.signal()?;
    let k = ch.unit.conversion_factor(Unit::MilligramPerDecilitre).unwrap_or(1.0);
    let x: Vec<f64> = ch.data.iter().map(|v| v * k).collect();
    let step = 1.0 / ch.fs / 60.0;
    let m = metabolic::glucose(&x, step).map_err(|e| e.to_string())?;
    let mut out = scalars_output(input, "glucose.metrics", "", &m)
        .with_unit("mg/dL", |k| ["mean_glucose", "sd_glucose", "mage"].contains(&k))
        .with_unit("days", |k| k == "days");
    let there = m["data_available_pct"];
    if there < 70.0 {
        out.dynamic.alerts.push(alert(
            "GLU-001",
            format!("Only {there:.0}% of the values are there; at least 70% of 14 days are needed for numbers that stand for the usual days."),
            "Wear the sensor longer, or report the numbers only for the days with data.",
        ));
    }
    let hour = start_hour(input, p);
    let (hours, bands) = metabolic::average_day(&x, step, hour.unwrap_or(0.0));
    let color = palette_color("matlab", 0);
    Chart::new("The average day", if hour.is_some() { "hour of the day" } else { "hours from the start" }, "mg/dL")
        .band("5 to 95 of 100 days", &hours, &bands[0], &bands[4], color)
        .band("25 to 75", &hours, &bands[1], &bands[3], color)
        .coloured("median", &hours, &bands[2], color, 2.4)
        .across(70.0, "70")
        .across(180.0, "180")
        .x_range(0.0, 24.0)
        .draw(&mut out);
    if ch.unit == Unit::MillimolePerLitre {
        out.text = Some("The values were changed from mmol/L to mg/dL (times 18.02), because the formulas are written for them.".into());
    }
    Ok(out)
}

fn run_stomach(input: &RunInput, p: &Params) -> Result<StepOutput, String> {
    let ch = input.signal()?;
    let s = metabolic::stomach(&ch.data, ch.fs, p.f64_or("window_min", 4.0)).map_err(|e| e.to_string())?;
    let mut m = BTreeMap::new();
    m.insert("dominant_cpm".into(), s.dominant_cpm);
    m.insert("normal_pct".into(), s.normal_pct);
    m.insert("slow_pct".into(), s.slow_pct);
    m.insert("fast_pct".into(), s.fast_pct);
    m.insert("instability_pct".into(), s.instability_pct);
    let mut out = scalars_output(input, "stomach.rhythm", "", &m).with_unit("waves/min", |k| k == "dominant_cpm");
    let t: Vec<f64> = s.window_s.iter().map(|t| (ch.start_s + t) / 60.0).collect();
    Chart::new("The rhythm over time", "time (min)", "waves a minute")
        .panel(1, 2, 1)
        .line("", &t, &s.window_cpm)
        .across(2.0, "")
        .across(4.0, "normal is 2 to 4")
        .y_range(0.0, stats::max(&s.window_cpm).max(5.0) + 1.0)
        .draw(&mut out);
    let cpm: Vec<f64> = s.spectrum.freqs_hz.iter().map(|f| 60.0 * f).collect();
    let shown = cpm.partition_point(|c| *c <= 12.0);
    Chart::new("All of the recording", "waves a minute", "power")
        .panel(1, 2, 2)
        .line("", &cpm[..shown], &s.spectrum.power[..shown])
        .upright(s.dominant_cpm, &super::fmt(s.dominant_cpm))
        .draw(&mut out);
    out.extra = Some(Value::Spectrum(s.spectrum));
    Ok(out)
}

pub fn blocks() -> Vec<BlockDef> {
    let numbers = |f: &SignalFacts, _: &Params| SignalFacts { kind: DataKind::Scalars, ..f.clone() };
    vec![
        simple_with_facts(
            "glucose.metrics",
            "Glucose: time in range, variability",
            Category::Metabolism,
            "Battelino et al. 2019; Kovatchev et al. 1997; Bergenstal et al. 2018",
            DataKind::Samples,
            DataKind::Scalars,
            vec![ParamDef::num("start_hour", -1.0, &[], -1.0, 24.0)],
            vec![
                "time_in_range_pct",
                "time_below_70_pct",
                "time_below_54_pct",
                "time_above_180_pct",
                "time_above_250_pct",
                "mean_glucose",
                "gmi_pct",
                "sd_glucose",
                "cv_pct",
                "mage",
                "low_risk_index",
                "high_risk_index",
                "days",
                "data_available_pct",
            ],
            vec!["GLU-001", "GLU-002"],
            numbers,
            run_glucose,
        ),
        simple_with_facts(
            "stomach.rhythm",
            "Slow waves of the stomach (EGG)",
            Category::Metabolism,
            "Yin & Chen 2013",
            DataKind::Samples,
            DataKind::Scalars,
            vec![ParamDef::num("window_min", 4.0, &[2.0, 5.0], 0.5, 60.0)],
            vec!["dominant_cpm", "normal_pct", "slow_pct", "fast_pct", "instability_pct"],
            vec!["GLU-003"],
            numbers,
            run_stomach,
        ),
    ]
}
