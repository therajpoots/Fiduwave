//! Blood pressure and flow: beats, the pulse wave, the baroreflex, impedance cardiography and the cuff.

use super::charts::Chart;
use super::{alert, scalars_output, simple_with_facts};
use crate::value::palette_color;
use crate::{BlockDef, Category, ParamDef, RunInput, Scalar, StepOutput, Value};
use fiduwave_biosignal::pressure::{self, ReflexParams};
use fiduwave_dsp::stats;
use fiduwave_signal_model::{Channel, DataKind, Params, ParamsExt, SignalFacts, SignalType, Unit};
use std::collections::BTreeMap;

/// The pressure in mmHg, whatever its unit; without a unit it is taken as mmHg.
fn in_mmhg(ch: &Channel) -> Result<Vec<f64>, String> {
    match ch.unit.conversion_factor(Unit::MmHg) {
        Some(k) => Ok(ch.data.iter().map(|v| v * k).collect()),
        None if ch.unit == Unit::Au => Ok(ch.data.clone()),
        None => Err(format!("needs a blood pressure, but '{}' is in {}", ch.name, ch.unit.symbol())),
    }
}

fn run_beats(input: &RunInput, _p: &Params) -> Result<StepOutput, String> {
    let ch = input.signal()?;
    let x = in_mmhg(ch)?;
    let beats = pressure::beats(&x, ch.fs).map_err(|e| e.to_string())?;
    if beats.is_empty() {
        return Err("no whole beat was found".into());
    }
    let column = |f: fn(&pressure::Beat) -> f64| beats.iter().map(f).collect::<Vec<f64>>();
    let (high, low, mean) = (column(|b| b.systolic), column(|b| b.diastolic), column(|b| b.mean));
    let long: Vec<f64> = beats.iter().map(|b| (b.next - b.foot) as f64 / ch.fs).collect();
    let mut m = BTreeMap::new();
    m.insert("systolic".into(), stats::mean(&high));
    m.insert("diastolic".into(), stats::mean(&low));
    m.insert("mean_pressure".into(), stats::mean(&mean));
    m.insert("pulse_pressure".into(), stats::mean(&high) - stats::mean(&low));
    m.insert("systolic_sd".into(), if high.len() > 1 { stats::std(&high, 1) } else { f64::NAN });
    m.insert("pulse_rate_bpm".into(), 60.0 / stats::mean(&long));
    m.insert("n_beats".into(), beats.len() as f64);
    let mut facts = input.facts.clone();
    facts.kind = DataKind::Peaks;
    let idx: Vec<usize> = beats.iter().map(|b| b.top).collect();
    let mut out = StepOutput::new(Value::Peaks { t_s: idx.iter().map(|i| ch.time_of(*i)).collect(), idx, fs: ch.fs }, facts)
        .with_scalars("bp.beats", "", &m)
        .with_unit("mmHg", |k| ["systolic", "diastolic", "mean_pressure", "pulse_pressure", "systolic_sd"].contains(&k));
    let t: Vec<f64> = beats.iter().map(|b| ch.time_of(b.top)).collect();
    Chart::new("Pressure of every beat", "time (s)", "mmHg")
        .coloured("systolic", &t, &high, palette_color("matlab", 1), 1.8)
        .coloured("mean", &t, &mean, palette_color("matlab", 2), 1.8)
        .coloured("diastolic", &t, &low, palette_color("matlab", 0), 1.8)
        .draw(&mut out);
    let wrong = beats.iter().filter(|b| b.systolic - b.diastolic < 10.0 || b.systolic > 300.0 || b.diastolic < 10.0).count();
    if wrong * 10 > beats.len() {
        out.dynamic.alerts.push(alert(
            "BPR-004",
            format!("{wrong} of {} beats have a pressure that no arm shows (a pulse below 10 mmHg, or values outside 10 to 300 mmHg).", beats.len()),
            "Check the calibration, flush the catheter, or cut out the stretches in which the sensor was reset.",
        ));
    }
    if ch.unit == Unit::Au {
        out.text = Some("The recording names no unit; its values were taken as mmHg.".into());
    }
    Ok(out)
}

fn run_wave(input: &RunInput, _p: &Params) -> Result<StepOutput, String> {
    let ch = input.signal()?;
    let x = in_mmhg(ch)?;
    let beats = pressure::beats(&x, ch.fs).map_err(|e| e.to_string())?;
    let w = pressure::wave(&x, ch.fs, &beats).map_err(|e| e.to_string())?;
    let mut m = BTreeMap::new();
    m.insert("rise_time_ms".into(), 1000.0 * w.top_s);
    m.insert("ejection_time_ms".into(), 1000.0 * w.notch_s);
    m.insert("notch_pressure".into(), w.notch_level);
    m.insert("steepest_rise".into(), w.steepest);
    m.insert("form_factor".into(), w.form_factor);
    m.insert("supply_demand_pct".into(), w.supply_demand_pct);
    m.insert("decay_time_s".into(), w.decay_s);
    m.insert("n_beats".into(), w.n_beats as f64);
    let mut out =
        scalars_output(input, "bp.waveform", "", &m).with_unit("mmHg", |k| k == "notch_pressure").with_unit("mmHg/s", |k| k == "steepest_rise");
    let low = w.wave.iter().copied().fold(f64::INFINITY, f64::min);
    let top = (w.top_s * ch.fs).round() as usize;
    Chart::new(&format!("Mean of {} beats", w.n_beats), "time from the foot (s)", "mmHg")
        .coloured("", &w.t_s, &w.wave, palette_color("matlab", 1), 2.4)
        .points("top", &[w.top_s], &[w.wave[top.min(w.wave.len() - 1)]], palette_color("matlab", 2), 8.0)
        .points("notch", &[w.notch_s], &[w.notch_level], palette_color("matlab", 0), 8.0)
        .upright(w.notch_s, "valve closes")
        .y_range(low - 5.0, w.wave.iter().copied().fold(f64::NEG_INFINITY, f64::max) + 5.0)
        .draw(&mut out);
    out.extra = Some(Value::Waveform { t_s: w.t_s, y: w.wave, unit: Unit::MmHg, name: "average pulse wave".into() });
    Ok(out)
}

/// Heartbeats of the second input: R peaks as they are, or found in an ECG.
fn heartbeats(input: &RunInput, p: &Params) -> Result<Option<Vec<f64>>, String> {
    let in_ecg = |c: &Channel| -> Result<Vec<f64>, String> {
        Ok(fiduwave_biosignal::ecg::pan_tompkins(&c.data, c.fs, &Default::default())
            .map_err(|e| e.to_string())?
            .peaks
            .iter()
            .map(|i| c.time_of(*i))
            .collect())
    };
    if let Some(Value::Peaks { t_s, .. }) = input.second {
        return Ok(Some(t_s.clone()));
    }
    if input.second.is_some() || !p.str_or("other_channel", "").is_empty() {
        return in_ecg(&input.second_signal(p)?).map(Some);
    }
    input.recording.channel_of_type(SignalType::Ecg).map(in_ecg).transpose()
}

fn run_reflex(input: &RunInput, p: &Params) -> Result<StepOutput, String> {
    let ch = input.signal()?;
    let x = in_mmhg(ch)?;
    let beats = pressure::beats(&x, ch.fs).map_err(|e| e.to_string())?;
    let hearts = heartbeats(input, p)?;
    // each pressure wave belongs to the heartbeat just before its foot, and to the interval that starts there
    let (mut t, mut s, mut interval) = (Vec::new(), Vec::new(), Vec::new());
    for b in &beats {
        let foot = ch.time_of(b.foot);
        let long = match &hearts {
            Some(r) => {
                let k = r.partition_point(|t| *t <= foot);
                let Some((a, b)) = k.checked_sub(1).and_then(|k| Some((r[k], *r.get(k + 1)?))) else { continue };
                if foot - a > 0.6 {
                    continue;
                }
                b - a
            }
            None => (b.next - b.foot) as f64 / ch.fs,
        };
        if (0.3..2.5).contains(&long) {
            t.push(foot);
            s.push(b.systolic);
            interval.push(1000.0 * long);
        }
    }
    let params = ReflexParams {
        min_beats: p.usize_or("min_beats", 3),
        min_mmhg: p.f64_or("min_mmhg", 1.0),
        min_ms: p.f64_or("min_ms", 4.0),
        min_r: p.f64_or("min_r", 0.85),
        lag: p.usize_or("lag_beats", 0),
        min_coherence: p.f64_or("min_coherence", 0.5),
    };
    let r = pressure::reflex(&t, &s, &interval, &params).map_err(|e| e.to_string())?;
    let mut m = BTreeMap::new();
    m.insert("sensitivity".into(), r.sensitivity);
    m.insert("sensitivity_up".into(), r.up);
    m.insert("sensitivity_down".into(), r.down);
    m.insert("n_sequences".into(), r.ramps.len() as f64);
    m.insert("effectiveness_pct".into(), r.effectiveness_pct);
    m.insert("alpha_low".into(), r.alpha_low);
    m.insert("alpha_high".into(), r.alpha_high);
    m.insert("coherence_low".into(), r.coherence_low);
    m.insert("coherence_high".into(), r.coherence_high);
    let mut out = scalars_output(input, "bp.baroreflex", "", &m).with_unit("ms/mmHg", |k| k.starts_with("sensitivity") || k.starts_with("alpha"));
    if r.ramps.len() < 5 {
        let found = if r.ramps.is_empty() {
            "The pressure and the heartbeat intervals never rise or fall together for three beats, so there is nothing to measure the reflex from. A pacemaker or an irregular rhythm does that too.".to_string()
        } else {
            format!("Only {} in the whole recording; their mean slope says little.", fiduwave_help::count(r.ramps.len(), "sequence"))
        };
        out.dynamic.alerts.push(alert(
            "BPR-002",
            found,
            "Record at least five minutes at rest, or use the spectral value when its coherence is above 0.5.",
        ));
    }
    let mut chart = Chart::new("Runs of beats in which both change together", "systolic pressure (mmHg)", "heartbeat interval (ms)").panel(1, 2, 1);
    for (rises, name) in [(true, "pressure rises"), (false, "pressure falls")] {
        let (px, py): (Vec<f64>, Vec<f64>) = r
            .ramps
            .iter()
            .filter(|a| a.rises == rises)
            .flat_map(|a| (a.first..a.first + a.beats).map(|i| (s[i], interval[i + params.lag])).chain([(f64::NAN, f64::NAN)]))
            .unzip();
        chart = chart.coloured(name, &px, &py, palette_color("matlab", usize::from(rises)), 1.6);
    }
    chart.draw(&mut out);
    let (mean_s, mean_i) = (stats::mean(&s), stats::mean(&interval));
    let of = |v: &[f64], mean: f64| -> Vec<f64> {
        let sd = stats::std(v, 0).max(1e-12);
        v.iter().map(|x| (x - mean) / sd).collect()
    };
    Chart::new("Both over time", "time (s)", "standard deviations")
        .panel(1, 2, 2)
        .coloured("pressure", &t, &of(&s, mean_s), palette_color("matlab", 1), 1.4)
        .coloured("interval", &t, &of(&interval, mean_i), palette_color("matlab", 0), 1.4)
        .draw(&mut out);
    out.text = Some(if hearts.is_some() {
        "The intervals come from the ECG.".into()
    } else {
        "There is no ECG, so the intervals come from the pressure waves; their timing is a little less exact.".to_string()
    });
    Ok(out)
}

fn run_impedance(input: &RunInput, p: &Params) -> Result<StepOutput, String> {
    let ch = input.signal()?;
    let hearts = heartbeats(input, p)?.ok_or("needs the heartbeats: connect R peaks as the second input, or name the ECG channel")?;
    // the slope as it is, or made from the impedance; the wave points up when the impedance falls
    let slope: Vec<f64> = match ch.unit {
        Unit::Ohm => (0..ch.len()).map(|i| -(ch.data[(i + 1).min(ch.len() - 1)] - ch.data[i.saturating_sub(1)]) * ch.fs / 2.0).collect(),
        Unit::OhmPerSecond | Unit::Au => ch.data.clone(),
        other => return Err(format!("needs dZ/dt in Ω/s or Z in Ω, but '{}' is in {}", ch.name, other.symbol())),
    };
    let r: Vec<usize> = hearts.iter().map(|t| ((t - ch.start_s) * ch.fs).round().max(0.0) as usize).collect();
    let ecg = input.recording.channel_of_type(SignalType::Ecg).filter(|c| (c.fs - ch.fs).abs() < 1e-9);
    let i = pressure::impedance(&slope, ecg.map(|c| c.data.as_slice()), ch.fs, &r, p.str_or("b_point", "bend")).map_err(|e| e.to_string())?;
    let rate = 60.0 / stats::median(&hearts.windows(2).map(|w| w[1] - w[0]).collect::<Vec<_>>());
    let (lvet, pep) = (i.x_s - i.b_s, i.b_s + p.f64_or("q_to_r_ms", 40.0) / 1000.0);
    let base = match p.f64_or("z0_ohm", 0.0) {
        z if z > 0.0 => Some(z),
        _ => input.recording.channels.iter().find(|c| c.signal_type == SignalType::Impedance && c.unit == Unit::Ohm).map(|c| stats::mean(&c.data)),
    };
    let mut m = BTreeMap::new();
    m.insert("pep_ms".into(), 1000.0 * pep);
    m.insert("lvet_ms".into(), 1000.0 * lvet);
    m.insert("pep_lvet_ratio".into(), pep / lvet);
    m.insert("b_ms".into(), 1000.0 * i.b_s);
    m.insert("c_ms".into(), 1000.0 * i.c_s);
    m.insert("x_ms".into(), 1000.0 * i.x_s);
    m.insert("c_height".into(), i.c_height);
    m.insert("heart_rate_bpm".into(), rate);
    m.insert("n_beats".into(), i.n_beats as f64);
    let mut text = "No base impedance is known, so there is no stroke volume: record Z0, or enter it in 'z0_ohm'.".to_string();
    if let Some(z0) = base {
        let volume = pressure::stroke_volume(p.f64_or("blood_ohm_cm", 135.0), p.f64_or("distance_cm", 30.0), z0, lvet, i.c_height);
        m.insert("stroke_volume_ml".into(), volume);
        m.insert("cardiac_output".into(), volume * rate / 1000.0);
        text = format!(
            "Stroke volume after Kubicek with a base impedance of {} Ω and electrodes {} cm apart.",
            super::fmt(z0),
            super::fmt(p.f64_or("distance_cm", 30.0))
        );
    }
    let mut out = scalars_output(input, "icg.beats", "", &m)
        .with_unit("Ω/s", |k| k == "c_height")
        .with_unit("ml", |k| k == "stroke_volume_ml")
        .with_unit("L/min", |k| k == "cardiac_output");
    if !(0.15..0.5).contains(&lvet) || !(0.04..0.2).contains(&pep) {
        out.dynamic.alerts.push(alert(
            "BPR-005",
            format!(
                "The heart would push for {} ms after a preparation of {} ms; usual are 200 to 400 ms after 60 to 150 ms.",
                super::fmt(1000.0 * lvet),
                super::fmt(1000.0 * pep)
            ),
            "Look at the average wave: one of the points B or X lies in the wrong place. Try the other rule for B.",
        ));
    }
    let at = |s: f64| i.slope[(((s - i.t_s[0]) * ch.fs).round() as usize).min(i.slope.len() - 1)];
    let mut wave = Chart::new(&format!("Mean of {} beats", i.n_beats), "", "dZ/dt (Ω/s)").panel(2, 1, 1).coloured(
        "",
        &i.t_s,
        &i.slope,
        palette_color("matlab", 0),
        2.4,
    );
    for (name, s, k) in [("B", i.b_s, 4), ("C", i.c_s, 2), ("X", i.x_s, 1)] {
        wave = wave.points(name, &[s], &[at(s)], palette_color("matlab", k), 8.0);
    }
    wave.upright(i.b_s, "valve opens").upright(i.x_s, "valve closes").draw(&mut out);
    if !i.ecg.is_empty() {
        Chart::new("ECG", "time from the R peak (s)", ecg.map_or("", |c| c.unit.symbol()))
            .panel(2, 1, 2)
            .coloured("", &i.t_s, &i.ecg, palette_color("matlab", 1), 1.8)
            .upright(i.b_s, "")
            .upright(i.x_s, "")
            .draw(&mut out);
    }
    out.text = Some(text);
    Ok(out)
}

fn run_cuff(input: &RunInput, p: &Params) -> Result<StepOutput, String> {
    let ch = input.signal()?;
    let (high, low) = (p.f64_or("systolic_share", 0.55), p.f64_or("diastolic_share", 0.82));
    let c = pressure::cuff(&in_mmhg(ch)?, ch.fs, high, low).map_err(|e| e.to_string())?;
    let mut out = scalars_output(input, "bp.cuff", "", &BTreeMap::new());
    for (key, v) in [("systolic", c.systolic), ("mean_pressure", c.mean), ("diastolic", c.diastolic), ("largest_pulse", stats::max(&c.size))] {
        out.scalars.insert(key.into(), Scalar::new(v, "mmHg", format!("bp.cuff.out.{key}")));
    }
    out.value = Value::Scalars(out.scalars.clone());
    let mut chart = Chart::new("Pulses in the cuff", "pressure of the cuff (mmHg)", "size of the pulse (mmHg)")
        .line("", &c.pressure, &c.size)
        .upright(c.mean, "mean");
    if c.systolic.is_finite() {
        chart = chart.upright(c.systolic, "systolic");
    }
    if c.diastolic.is_finite() {
        chart = chart.upright(c.diastolic, "diastolic");
    }
    chart.draw(&mut out);
    if c.systolic.is_nan() || c.diastolic.is_nan() {
        out.text =
            Some("The pulses never fall to the chosen share on one side: the cuff was not pumped high enough, or was opened too early.".into());
    }
    Ok(out)
}

pub fn blocks() -> Vec<BlockDef> {
    let peaks = |f: &SignalFacts, _: &Params| SignalFacts { kind: DataKind::Peaks, ..f.clone() };
    let numbers = |f: &SignalFacts, _: &Params| SignalFacts { kind: DataKind::Scalars, ..f.clone() };
    vec![
        simple_with_facts(
            "bp.beats",
            "Pressure of every beat",
            Category::Circulation,
            "none",
            DataKind::Samples,
            DataKind::Peaks,
            vec![],
            vec!["systolic", "diastolic", "mean_pressure", "pulse_pressure", "systolic_sd", "pulse_rate_bpm", "n_beats"],
            vec!["BPR-004"],
            peaks,
            run_beats,
        ),
        simple_with_facts(
            "bp.waveform",
            "Shape of the pressure wave",
            Category::Circulation,
            "Nichols, O'Rourke & Vlachopoulos, McDonald's Blood Flow in Arteries",
            DataKind::Samples,
            DataKind::Scalars,
            vec![],
            vec![
                "rise_time_ms",
                "ejection_time_ms",
                "notch_pressure",
                "steepest_rise",
                "form_factor",
                "supply_demand_pct",
                "decay_time_s",
                "n_beats",
            ],
            vec!["BPR-001"],
            numbers,
            run_wave,
        ),
        simple_with_facts(
            "bp.baroreflex",
            "Baroreflex sensitivity",
            Category::Circulation,
            "Bertinieri et al. 1985; Di Rienzo et al. 2001; Laude et al. 2004",
            DataKind::Samples,
            DataKind::Scalars,
            vec![
                ParamDef::step_ref("second_input"),
                ParamDef::channel_ref("other_channel"),
                ParamDef::int("min_beats", 3, &[4], 2, 20),
                ParamDef::num("min_mmhg", 1.0, &[0.5], 0.0, 20.0),
                ParamDef::num("min_ms", 4.0, &[2.0, 6.0], 0.0, 100.0),
                ParamDef::num("min_r", 0.85, &[0.8, 0.9], 0.0, 1.0),
                ParamDef::int("lag_beats", 0, &[1], 0, 5),
                ParamDef::num("min_coherence", 0.5, &[], 0.0, 1.0).advanced(),
            ],
            vec![
                "sensitivity",
                "sensitivity_up",
                "sensitivity_down",
                "n_sequences",
                "effectiveness_pct",
                "alpha_low",
                "alpha_high",
                "coherence_low",
                "coherence_high",
            ],
            vec!["BPR-002"],
            numbers,
            run_reflex,
        ),
        simple_with_facts(
            "icg.beats",
            "Impedance cardiography (PEP, LVET, stroke volume)",
            Category::Circulation,
            "Kubicek et al. 1966; Lozano et al. 2007",
            DataKind::Samples,
            DataKind::Scalars,
            vec![
                ParamDef::step_ref("second_input"),
                ParamDef::channel_ref("other_channel"),
                ParamDef::choice("b_point", "bend", &["zero"], &["bend", "zero", "lozano"]),
                ParamDef::num("q_to_r_ms", 40.0, &[], 0.0, 200.0),
                ParamDef::num("z0_ohm", 0.0, &[], 0.0, 500.0),
                ParamDef::num("distance_cm", 30.0, &[], 5.0, 80.0),
                ParamDef::num("blood_ohm_cm", 135.0, &[150.0], 50.0, 300.0),
            ],
            vec![
                "pep_ms",
                "lvet_ms",
                "pep_lvet_ratio",
                "stroke_volume_ml",
                "cardiac_output",
                "heart_rate_bpm",
                "b_ms",
                "c_ms",
                "x_ms",
                "c_height",
                "n_beats",
            ],
            vec!["BPR-003", "BPR-005"],
            numbers,
            run_impedance,
        ),
        simple_with_facts(
            "bp.cuff",
            "Pressure from a cuff (oscillometry)",
            Category::Circulation,
            "Geddes et al. 1982",
            DataKind::Samples,
            DataKind::Scalars,
            vec![ParamDef::num("systolic_share", 0.55, &[0.5, 0.6], 0.1, 0.95), ParamDef::num("diastolic_share", 0.82, &[0.75, 0.85], 0.1, 0.98)],
            vec!["systolic", "mean_pressure", "diastolic", "largest_pulse"],
            vec!["BPR-006"],
            numbers,
            run_cuff,
        ),
    ]
}
