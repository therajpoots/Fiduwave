//! More EMG: energy before the onset detection, activity over the movement cycle, speed along the
//! fibres, needle recordings, and the answers of a muscle to a stimulated nerve.

use super::charts::Chart;
use super::{alert, derived_signal, event_times, matrix_output, scalars_output, simple_with_facts};
use crate::value::palette_color;
use crate::{BlockDef, Category, Matrix, MatrixKind, ParamDef, RunInput, StepOutput, Value};
use fiduwave_biosignal::emg_depth;
use fiduwave_dsp::stats;
use fiduwave_signal_model::{DataKind, Params, ParamsExt, SignalFacts, Unit};
use std::collections::BTreeMap;

fn run_energy(input: &RunInput, _p: &Params) -> Result<StepOutput, String> {
    let ch = input.signal()?;
    let mut out = derived_signal(input, emg_depth::teager_kaiser(&ch.data), "energy")?;
    let unit = ch.unit.squared();
    if let Value::Signal(c) = &mut out.value {
        c.unit = unit;
    }
    out.facts.unit = unit;
    Ok(out)
}

fn run_cycles(input: &RunInput, p: &Params) -> Result<StepOutput, String> {
    let ch = input.signal()?;
    let label = p.str_or("event_label", "");
    let starts: Vec<f64> = match input.second {
        Some(Value::Peaks { t_s, .. }) => t_s.clone(),
        Some(other) => return Err(format!("the second input must be steps or other moments, got {}", other.summary())),
        None if label.is_empty() => {
            return Err(
                "name the marker that starts a cycle in 'event_label' (such as heel strike), or connect detected steps as the second input".into()
            );
        }
        None => event_times(input, label),
    };
    let every = p.usize_or("every", 1).max(1);
    let starts: Vec<f64> = starts.into_iter().step_by(every).map(|t| t - ch.start_s).collect();
    if starts.len() < 3 {
        return Err(format!("needs at least three starts of a cycle; there are {}", starts.len()));
    }
    let c = emg_depth::cycles(&ch.data, ch.fs, &starts).map_err(|e| e.to_string())?;
    let top = (0..c.mean.len()).fold(0, |best, i| if c.mean[i] > c.mean[best] { i } else { best });
    let mut m = Matrix::from_rows(MatrixKind::Epochs, c.rows.clone());
    m.x = c.percent.clone();
    m.x_label = "part of the cycle (%)".into();
    m.y_label = "cycle".into();
    m.value_label = ch.unit.symbol().into();
    let mut numbers = BTreeMap::new();
    numbers.insert("peak_at_pct".into(), top as f64);
    numbers.insert("peak_level".into(), c.mean[top]);
    numbers.insert("mean_level".into(), stats::mean(&c.mean));
    numbers.insert("active_pct".into(), c.active_pct);
    numbers.insert("variance_ratio".into(), c.variance_ratio);
    numbers.insert("n_cycles".into(), c.rows.len() as f64);
    let unit = ch.unit.symbol();
    let mut out = matrix_output(input, m).with_scalars("emg.cycles", "", &numbers).with_unit(unit, |k| k == "peak_level" || k == "mean_level");
    let (low, high): (Vec<f64>, Vec<f64>) = c.mean.iter().zip(&c.sd).map(|(m, s)| (m - s, m + s)).unzip();
    Chart::new(&format!("Mean of {} cycles", c.rows.len()), "part of the cycle (%)", unit)
        .band("one standard deviation", &c.percent, &low, &high, palette_color("matlab", 4))
        .coloured("mean", &c.percent, &c.mean, palette_color("matlab", 4), 2.4)
        .x_range(0.0, 100.0)
        .draw(&mut out);
    let left_out = starts.len() - 1 - c.rows.len();
    if left_out > 0 {
        out.text = Some(format!("{left_out} cycles were left out, because they were much longer or shorter than the others."));
    }
    Ok(out)
}

fn run_conduction(input: &RunInput, p: &Params) -> Result<StepOutput, String> {
    let a = input.signal()?;
    let b = input.second_signal(p)?;
    if (a.fs - b.fs).abs() > 1e-9 {
        return Err("both electrodes need the same sampling rate".into());
    }
    let n = a.len().min(b.len());
    let c = emg_depth::conduction(&a.data[..n], &b.data[..n], a.fs, p.f64_or("distance_mm", 10.0), p.f64_or("longest_ms", 10.0))
        .map_err(|e| e.to_string())?;
    let mut m = BTreeMap::new();
    m.insert("speed".into(), c.speed_m_per_s);
    m.insert("delay_ms".into(), c.delay_ms);
    m.insert("correlation".into(), c.correlation);
    let mut out = scalars_output(input, "emg.conduction", "", &m).with_unit("m/s", |k| k == "speed");
    if !(2.0..=8.0).contains(&c.speed_m_per_s) || c.correlation < 0.7 {
        out.dynamic.alerts.push(alert("EMG-008", format!("{} m/s with a correlation of {}: muscle fibres carry potentials at 3 to 5 m/s, and two electrodes over the same fibres agree with more than 0.7.", super::fmt(c.speed_m_per_s), super::fmt(c.correlation)), "Check the distance and the direction of the electrodes, and stay away from the zone where the nerve enters the muscle and from the tendons."));
    }
    Chart::new("Likeness of both signals for every delay", "delay (ms)", "correlation")
        .line("", &c.lags_ms, &c.curve)
        .points("best", &[c.delay_ms], &[c.correlation], palette_color("matlab", 1), 8.0)
        .draw(&mut out);
    Ok(out)
}

fn run_turns(input: &RunInput, p: &Params) -> Result<StepOutput, String> {
    let ch = input.signal()?;
    let limit = p.f64_or("min_change_uv", 100.0);
    let own = Unit::Microvolt
        .conversion_factor(ch.unit)
        .ok_or("needs a signal in volts, millivolts or microvolts: a turn is a change of at least 100 µV")?
        * limit;
    let t = emg_depth::turns(&ch.data, ch.fs, own);
    if t.places.len() < 2 {
        return Err(format!("the signal never changes by {} µV", super::fmt(limit)));
    }
    let to_uv = ch.unit.conversion_factor(Unit::Microvolt).unwrap_or(1.0);
    let mut m = BTreeMap::new();
    m.insert("turns_per_s".into(), t.per_s);
    m.insert("amplitude_per_turn".into(), t.amplitude * to_uv);
    m.insert("ratio".into(), t.per_s / (t.amplitude * to_uv));
    m.insert("n_turns".into(), t.places.len() as f64);
    let mut out = scalars_output(input, "emg.turns", "", &m).with_unit("µV", |k| k == "amplitude_per_turn");
    // half a second with its turns shows what was counted
    let middle = t.places[t.places.len() / 2];
    let (a, b) = (middle.saturating_sub((0.1 * ch.fs) as usize), (middle + (0.1 * ch.fs) as usize).min(ch.len()));
    let time: Vec<f64> = (a..b).map(|i| ch.time_of(i)).collect();
    let (x, y): (Vec<f64>, Vec<f64>) = t.places.iter().filter(|i| (a..b).contains(*i)).map(|i| (ch.time_of(*i), ch.data[*i])).unzip();
    Chart::new("A fifth of a second with its turns", "time (s)", ch.unit.symbol())
        .line("", &time, &ch.data[a..b])
        .points("turns", &x, &y, palette_color("matlab", 1), 5.0)
        .draw(&mut out);
    Ok(out)
}

fn run_evoked(input: &RunInput, p: &Params) -> Result<StepOutput, String> {
    let ch = input.signal()?;
    let label = p.str_or("event_label", "stimulus");
    let events: Vec<f64> = event_times(input, label).into_iter().map(|t| t - ch.start_s).collect();
    if events.is_empty() {
        return Err(format!("there is no event '{label}'"));
    }
    let windows = [(p.f64_or("m_from_ms", 3.0), p.f64_or("m_to_ms", 20.0)), (p.f64_or("h_from_ms", 25.0), p.f64_or("h_to_ms", 50.0))];
    let (before, after) = (20.0, windows[0].1.max(windows[1].1) + 10.0);
    let r = fiduwave_biosignal::eeg::erp(&ch.data, ch.fs, &events, before / 1000.0, after / 1000.0, 0.015, None).map_err(|e| e.to_string())?;
    let waves: Vec<emg_depth::Response> =
        windows.iter().map(|w| emg_depth::response(&r.average, ch.fs, before, w.0, w.1)).collect::<Result<_, _>>().map_err(|e| e.to_string())?;
    let mut m = BTreeMap::new();
    for (name, w) in ["m", "h"].iter().zip(&waves) {
        m.insert(format!("{name}_latency_ms"), w.onset_ms);
        m.insert(format!("{name}_amplitude"), w.peak_to_peak);
        m.insert(format!("{name}_area"), w.area);
    }
    m.insert("h_m_ratio_pct".into(), 100.0 * waves[1].peak_to_peak / waves[0].peak_to_peak);
    m.insert("n_stimuli".into(), r.n_used as f64);
    let unit = ch.unit.symbol();
    let mut out = scalars_output(input, "emg.evoked", "", &m)
        .with_unit(unit, |k| k.ends_with("_amplitude"))
        .with_unit(&format!("{unit}·ms"), |k| k.ends_with("_area"));
    let t: Vec<f64> = r.t_s.iter().map(|t| 1000.0 * t).collect();
    let (low, high): (Vec<f64>, Vec<f64>) = r.average.iter().zip(&r.sem).map(|(a, s)| (a - s, a + s)).unzip();
    let mut chart = Chart::new(&format!("Mean of {} stimuli", r.n_used), "time from the stimulus (ms)", unit)
        .band("", &t, &low, &high, palette_color("matlab", 0))
        .coloured("", &t, &r.average, palette_color("matlab", 0), 2.0)
        .upright(0.0, "stimulus");
    for (name, w) in ["M", "H"].iter().zip(&waves) {
        if w.onset_ms.is_finite() {
            chart = chart.upright(w.onset_ms, &format!("{name} {} ms", super::fmt(w.onset_ms)));
        }
    }
    chart.draw(&mut out);
    if waves[1].onset_ms.is_nan() {
        out.text = Some("There is no second wave above the noise.".into());
    }
    Ok(out)
}

pub fn blocks() -> Vec<BlockDef> {
    let numbers = |f: &SignalFacts, _: &Params| SignalFacts { kind: DataKind::Scalars, ..f.clone() };
    let map = |f: &SignalFacts, _: &Params| SignalFacts { kind: DataKind::Matrix, ..f.clone() };
    // the energy is never negative for long: it goes on like a rectified signal
    let energy = |f: &SignalFacts, _: &Params| SignalFacts { unit: f.unit.squared(), rectified: true, ..f.clone() };
    vec![
        simple_with_facts(
            "emg.energy",
            "Teager-Kaiser energy",
            Category::Emg,
            "Li, Zhou & Aruin 2007; Solnik et al. 2010",
            DataKind::Samples,
            DataKind::Samples,
            vec![],
            vec![],
            vec![],
            energy,
            run_energy,
        ),
        simple_with_facts(
            "emg.cycles",
            "Activity over the movement cycle",
            Category::Emg,
            "Hershler & Milner 1978",
            DataKind::Samples,
            DataKind::Matrix,
            vec![ParamDef::text("event_label", ""), ParamDef::step_ref("second_input"), ParamDef::int("every", 1, &[], 1, 20)],
            vec!["peak_at_pct", "peak_level", "mean_level", "active_pct", "variance_ratio", "n_cycles"],
            vec!["EMG-002", "EMG-003"],
            map,
            run_cycles,
        ),
        simple_with_facts(
            "emg.conduction",
            "Speed along the muscle fibres",
            Category::Emg,
            "Farina & Merletti 2004",
            DataKind::Samples,
            DataKind::Scalars,
            vec![
                ParamDef::step_ref("second_input"),
                ParamDef::channel_ref("other_channel"),
                ParamDef::num("distance_mm", 10.0, &[], 1.0, 200.0),
                ParamDef::num("longest_ms", 10.0, &[], 0.5, 100.0),
            ],
            vec!["speed", "delay_ms", "correlation"],
            vec!["EMG-007", "EMG-008"],
            numbers,
            run_conduction,
        ),
        simple_with_facts(
            "emg.turns",
            "Turns and amplitudes (needle EMG)",
            Category::Emg,
            "Willison 1964",
            DataKind::Samples,
            DataKind::Scalars,
            vec![ParamDef::num("min_change_uv", 100.0, &[50.0], 1.0, 5000.0)],
            vec!["turns_per_s", "amplitude_per_turn", "ratio", "n_turns"],
            vec![],
            numbers,
            run_turns,
        ),
        simple_with_facts(
            "emg.evoked",
            "Stimulated nerve (M and H wave)",
            Category::Emg,
            "Palmieri, Ingersoll & Hoffman 2004",
            DataKind::Samples,
            DataKind::Scalars,
            vec![
                ParamDef::text("event_label", "stimulus"),
                ParamDef::num("m_from_ms", 3.0, &[], 0.5, 200.0),
                ParamDef::num("m_to_ms", 20.0, &[], 1.0, 300.0),
                ParamDef::num("h_from_ms", 25.0, &[], 1.0, 300.0),
                ParamDef::num("h_to_ms", 50.0, &[], 2.0, 500.0),
            ],
            vec!["m_latency_ms", "m_amplitude", "m_area", "h_latency_ms", "h_amplitude", "h_area", "h_m_ratio_pct", "n_stimuli"],
            vec![],
            numbers,
            run_evoked,
        ),
    ]
}
