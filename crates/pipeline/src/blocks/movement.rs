//! Movement and gait: strength of movement, steps, regularity of walking, activity levels, tremor,
//! posture, balance and jumps.

use super::charts::Chart;
use super::{alert, axes_of, event_window, measured_as, multi_output, new_signal, scalars_output, sibling, simple_with_facts};
use crate::value::palette_color;
use crate::{BlockDef, Category, ParamDef, RunInput, Scalar, StepOutput, Value};
use fiduwave_biosignal::motion;
use fiduwave_dsp::stats;
use fiduwave_signal_model::{Channel, DataKind, Dimension, Event, EventSource, Params, ParamsExt, SignalFacts, SignalType, Unit};
use std::collections::BTreeMap;

/// Accelerations in g and, when their unit had to be guessed, how.
fn in_g(axes: &[Channel]) -> Result<(Vec<Vec<f64>>, Option<String>), String> {
    let first = axes.first().ok_or("no acceleration channel found")?;
    if let Some(k) = first.unit.conversion_factor(Unit::G) {
        return Ok((axes.iter().map(|a| a.data.iter().map(|v| v * k).collect()).collect(), None));
    }
    if first.unit != Unit::Au {
        return Err(format!("needs an acceleration, but '{}' is in {}", first.name, first.unit.symbol()));
    }
    // a sensor at rest measures gravity: that tells the unit of all three axes together
    let parts: Vec<&[f64]> = axes.iter().map(|a| a.data.as_slice()).collect();
    let rest = stats::median(&motion::magnitude(&parts));
    let (scale, text) = match rest {
        r if (0.7..1.4).contains(&r) || axes.len() < 3 => (1.0, "The recording names no unit; its values were taken as g."),
        r if (7.0..13.0).contains(&r) => {
            (1.0 / motion::GRAVITY, "The recording names no unit; at rest it shows about 9.8, so its values were taken as m/s².")
        }
        r if (45.0..90.0).contains(&r) => (
            1.0 / 64.0,
            "The recording names no unit; at rest it shows about 64, so its values were taken as 1/64 g, as wrist devices of Empatica write them.",
        ),
        r => {
            return Err(format!(
                "the unit of the acceleration is not known (at rest its length is {}); set it in the import settings",
                super::fmt(r)
            ));
        }
    };
    Ok((axes.iter().map(|a| a.data.iter().map(|v| v * scale).collect()).collect(), Some(text.into())))
}

/// One signal for steps and gait in g: the input as it is.
fn one_in_g(ch: &Channel) -> Result<(Vec<f64>, Option<String>), String> {
    let (mut v, text) = in_g(std::slice::from_ref(ch))?;
    Ok((v.remove(0), text))
}

fn run_strength(input: &RunInput, p: &Params) -> Result<StepOutput, String> {
    let axes = axes_of(input)?;
    let (g, text) = in_g(&axes)?;
    let parts: Vec<&[f64]> = g.iter().map(|a| a.as_slice()).collect();
    let size = motion::magnitude(&parts);
    let still = stats::median(&size);
    let (name, unit, data) = match p.str_or("measure", "magnitude") {
        "enmo" => ("movement (ENMO)", Unit::MilliG, motion::enmo(&size).into_iter().map(|v| 1000.0 * v).collect::<Vec<f64>>()),
        "dynamic" => ("movement without gravity", Unit::G, size.iter().map(|v| v - still).collect()),
        _ => ("size of the acceleration", Unit::G, size.clone()),
    };
    let moving: usize = motion::bouts(&size, axes[0].fs, 0.03, 1.0).iter().map(|(a, b)| b - a).sum();
    let mut c = Channel::new(name.to_string(), SignalType::Accelerometer, unit, axes[0].fs, data);
    c.start_s = axes[0].start_s;
    let (mean, top) = (stats::mean(&c.data), stats::max(&c.data));
    let mut out = new_signal(input, c);
    for (key, v, unit) in [
        ("mean_level", mean, unit.symbol()),
        ("peak_level", top, unit.symbol()),
        ("still_level", still, "g"),
        ("moving_pct", 100.0 * moving as f64 / size.len().max(1) as f64, "%"),
        ("n_axes", axes.len() as f64, ""),
    ] {
        out.scalars.insert(key.into(), Scalar::new(v, unit, format!("motion.strength.out.{key}")));
    }
    if axes.len() >= 3 && (still - 1.0).abs() > 0.1 {
        out.dynamic.alerts.push(alert(
            "MOT-004",
            format!("At rest the sensor shows {} g instead of 1 g, so every level is wrong by as much.", super::fmt(still)),
            "Calibrate the sensor, or check the unit of its channels.",
        ));
    }
    out.text = text.or_else(|| Some(format!("Made from {}.", axes.iter().map(|a| a.name.as_str()).collect::<Vec<_>>().join(", "))));
    Ok(out)
}

fn run_steps(input: &RunInput, p: &Params) -> Result<StepOutput, String> {
    let ch = input.signal()?;
    let (acc, text) = one_in_g(ch)?;
    let s =
        motion::steps(&acc, ch.fs, p.f64_or("low_hz", 0.7), p.f64_or("high_hz", 3.0), p.f64_or("min_step_s", 0.3), p.f64_or("min_height_g", 0.05))
            .map_err(|e| e.to_string())?;
    // times between steps, but not across a stop
    let gaps: Vec<f64> = s.peaks.windows(2).map(|w| (w[1] - w[0]) as f64 / ch.fs).filter(|g| *g < 1.5).collect();
    let walking: f64 = gaps.iter().sum();
    let mut m = BTreeMap::new();
    m.insert("n_steps".into(), s.peaks.len() as f64);
    m.insert("cadence_per_min".into(), 60.0 / stats::mean(&gaps));
    m.insert("walking_time_s".into(), walking);
    m.insert("step_time_ms".into(), 1000.0 * stats::mean(&gaps));
    m.insert("step_time_cv_pct".into(), 100.0 * stats::std(&gaps, 1) / stats::mean(&gaps));
    m.insert("n_bouts".into(), s.bouts.len() as f64);
    let mut facts = input.facts.clone();
    facts.kind = DataKind::Peaks;
    let mut out = StepOutput::new(Value::Peaks { t_s: s.peaks.iter().map(|i| ch.time_of(*i)).collect(), idx: s.peaks, fs: ch.fs }, facts)
        .with_scalars("motion.steps", "", &m)
        .with_unit("steps/min", |k| k == "cadence_per_min");
    out.events = s
        .bouts
        .iter()
        .map(|(a, b)| Event {
            time_s: ch.time_of(*a),
            label: "moves".into(),
            duration_s: Some((b - a) as f64 / ch.fs),
            channel: None,
            source: EventSource::Detector("motion.steps".into()),
        })
        .collect();
    let mut c = ch.clone();
    c.data = s.filtered;
    out.extra = Some(Value::Signal(c));
    out.text = text;
    Ok(out)
}

fn run_gait(input: &RunInput, p: &Params) -> Result<StepOutput, String> {
    let ch = input.signal()?;
    let (acc, mut text) = one_in_g(ch)?;
    let label = p.str_or("event_label", "");
    let (from, to) = match event_window(input, label, ch) {
        Some(w) => w,
        None if !label.is_empty() => return Err(format!("there is no event '{label}' with a duration")),
        None => motion::bouts(&acc, ch.fs, 0.03, 4.0)
            .into_iter()
            .max_by_key(|(a, b)| b - a)
            .ok_or("there is no stretch of walking of at least four seconds")?,
    };
    // the first and last steps are not yet, or no longer, steady walking
    let trim = (p.f64_or("trim_s", 1.0) * ch.fs) as usize;
    let part = &acc[(from + trim).min(to)..to.saturating_sub(trim).max((from + trim).min(to))];
    let g = motion::gait(part, ch.fs).map_err(|e| e.to_string())?;
    let mut m = BTreeMap::new();
    m.insert("step_regularity".into(), g.step_regularity);
    m.insert("stride_regularity".into(), g.stride_regularity);
    m.insert("symmetry".into(), g.symmetry);
    m.insert("harmonic_ratio".into(), g.harmonic_ratio);
    m.insert("step_time_ms".into(), 1000.0 * g.step_s);
    m.insert("stride_time_ms".into(), 1000.0 * g.stride_s);
    m.insert("cadence_per_min".into(), 60.0 / g.step_s);
    m.insert("n_strides".into(), g.n_strides as f64);
    let mut out = scalars_output(input, "motion.gait", "", &m).with_unit("steps/min", |k| k == "cadence_per_min");
    if g.n_strides < 10 {
        out.dynamic.alerts.push(alert(
            "MOT-003",
            format!("Only {} strides were compared; the regularity of so few changes from walk to walk.", g.n_strides),
            "Record at least ten strides of steady walking.",
        ));
    }
    Chart::new("How much the walk resembles itself later on", "time later (s)", "autocorrelation")
        .line("", &g.lags_s, &g.autocorrelation)
        .points("one step later", &[g.step_s], &[g.step_regularity], palette_color("matlab", 1), 8.0)
        .points("one stride later", &[g.stride_s], &[g.stride_regularity], palette_color("matlab", 2), 8.0)
        .across(0.0, "")
        .draw(&mut out);
    let used =
        format!("From {} to {} s.", super::fmt(ch.time_of(from) + p.f64_or("trim_s", 1.0)), super::fmt(ch.time_of(to) - p.f64_or("trim_s", 1.0)));
    text = Some(text.map_or(used.clone(), |t| format!("{used} {t}")));
    out.text = text;
    Ok(out)
}

fn run_activity(input: &RunInput, p: &Params) -> Result<StepOutput, String> {
    let axes = axes_of(input)?;
    let fs = axes[0].fs;
    // the ENMO of the step before this one, or the raw axes
    let ready = axes.len() == 1 && axes[0].unit == Unit::MilliG;
    let (enmo, text) = if ready {
        (axes[0].data.iter().map(|v| v / 1000.0).collect(), None)
    } else {
        let (g, text) = in_g(&axes)?;
        if g.len() < 3 {
            return Err("needs all three axes of the sensor, or the output of 'Movement strength' with the measure enmo".into());
        }
        (motion::enmo(&motion::magnitude(&g.iter().map(|a| a.as_slice()).collect::<Vec<_>>())), text)
    };
    let epoch = p.f64_or("epoch_s", 5.0);
    let cuts = [p.f64_or("light_mg", 45.0), p.f64_or("moderate_mg", 100.0), p.f64_or("vigorous_mg", 430.0)];
    if !(cuts[0] < cuts[1] && cuts[1] < cuts[2]) {
        return Err("the three limits must rise: light, moderate, vigorous".into());
    }
    let e = motion::epochs_mg(&enmo, fs, epoch);
    if e.is_empty() {
        return Err("the recording is shorter than one epoch".into());
    }
    let m = motion::minutes_by_level(&e, epoch, cuts);
    let mut c = Channel::new("activity".to_string(), SignalType::Activity, Unit::MilliG, 1.0 / epoch, e.clone());
    c.start_s = axes[0].start_s;
    let mut out = new_signal(input, c);
    for (key, v, unit) in [
        ("minutes_rest", m[0], "min"),
        ("minutes_light", m[1], "min"),
        ("minutes_moderate", m[2], "min"),
        ("minutes_vigorous", m[3], "min"),
        ("mean_level", stats::mean(&e), "mg"),
    ] {
        out.scalars.insert(key.into(), Scalar::new(v, unit, format!("motion.activity.out.{key}")));
    }
    let t: Vec<f64> = (0..e.len()).map(|i| (i as f64 + 0.5) * epoch / 60.0).collect();
    Chart::new("Activity", "time (min)", "mg")
        .panel(1, 2, 1)
        .stairs("", &t, &e)
        .across(cuts[0], "light")
        .across(cuts[1], "moderate")
        .across(cuts[2], "vigorous")
        .draw(&mut out);
    let mut levels = Chart::new("Minutes", "", "min").panel(1, 2, 2);
    for (k, name) in ["rest", "light", "moderate", "vigorous"].iter().enumerate() {
        levels = levels.bars(name, &[k as f64 + 1.0], &[m[k]], 0.7);
    }
    levels.x_names(&[(1.0, "rest"), (2.0, "light"), (3.0, "moderate"), (4.0, "vigorous")]).quiet().draw(&mut out);
    out.text = text;
    Ok(out)
}

fn run_tremor(input: &RunInput, p: &Params) -> Result<StepOutput, String> {
    let axes = axes_of(input)?;
    // an accelerometer, a laser that sees how fast a finger moves, or a gyroscope: with the rhythm each
    // of them tells how large the movement is
    let in_own = |unit: Unit| -> Vec<Vec<f64>> {
        let scaled = |a: &Channel| a.data.iter().map(|v| v * a.unit.conversion_factor(unit).unwrap_or(1.0)).collect();
        axes.iter().map(scaled).collect()
    };
    let (g, text, unit) = match axes[0].unit.dimension() {
        Dimension::Speed => (in_own(Unit::MetrePerSecond), None, Unit::MetrePerSecond),
        Dimension::AngularSpeed => (in_own(Unit::DegreePerSecond), None, Unit::DegreePerSecond),
        _ => {
            let (g, text) = in_g(&axes)?;
            (g, text, Unit::G)
        }
    };
    let label = p.str_or("event_label", "");
    let (from, to) = match event_window(input, label, &axes[0]) {
        Some(w) => w,
        None if !label.is_empty() => return Err(format!("there is no event '{label}' with a duration")),
        None => (0, g[0].len()),
    };
    let parts: Vec<&[f64]> = g.iter().map(|a| &a[from..to]).collect();
    let t = motion::tremor(&parts, axes[0].fs, p.f64_or("low_hz", 3.0), p.f64_or("high_hz", 12.0), p.f64_or("window_s", 4.0))
        .map_err(|e| e.to_string())?;
    let mut m = BTreeMap::new();
    m.insert("tremor_hz".into(), t.peak_hz);
    // half the way from one end of the movement to the other
    let from_speed = t.rms_g * 2f64.sqrt() / (std::f64::consts::TAU * t.peak_hz);
    match unit {
        Unit::MetrePerSecond => m.insert("amplitude_mm".into(), 1000.0 * from_speed),
        Unit::DegreePerSecond => m.insert("amplitude_deg".into(), from_speed),
        _ => m.insert("amplitude_mm".into(), t.amplitude_mm),
    };
    m.insert("tremor_rms".into(), t.rms_g);
    m.insert("tremor_share_pct".into(), 100.0 * t.share);
    m.insert("width_hz".into(), t.width_hz);
    let mut out = scalars_output(input, "motion.tremor", "", &m).with_unit(unit.symbol(), |k| k == "tremor_rms");
    let shown = t.spectrum.freqs_hz.partition_point(|f| *f <= 20.0);
    Chart::new("Rhythms of the movement", "frequency (Hz)", &format!("power ({}/Hz)", super::squared(unit)))
        .line("", &t.spectrum.freqs_hz[..shown], &t.spectrum.power[..shown])
        .upright(t.peak_hz, &format!("{} Hz", super::fmt(t.peak_hz)))
        .draw(&mut out);
    let verdict = if t.share >= 0.5 {
        "One rhythm holds most of the movement."
    } else {
        "No single rhythm stands out: less than half of the movement belongs to this frequency."
    };
    out.text = Some(text.map_or(verdict.to_string(), |t| format!("{verdict} {t}")));
    out.extra = Some(Value::Spectrum(t.spectrum));
    Ok(out)
}

fn run_posture(input: &RunInput, p: &Params) -> Result<StepOutput, String> {
    let axes = axes_of(input)?;
    if axes.len() < 3 {
        return Err("needs the three axes of the sensor".into());
    }
    let (g, text) = in_g(&axes)?;
    let r = motion::posture(&g[0], &g[1], &g[2], axes[0].fs, p.f64_or("cutoff_hz", 0.5), p.f64_or("reference_s", 5.0)).map_err(|e| e.to_string())?;
    let limit = p.f64_or("limit_deg", 20.0);
    let make = |name: &str, data: Vec<f64>| {
        let mut c = Channel::new(name.to_string(), SignalType::Accelerometer, Unit::Degree, axes[0].fs, data);
        c.start_s = axes[0].start_s;
        c
    };
    let leaning = 100.0 * r.lean_deg.iter().filter(|v| **v > limit).count() as f64 / r.lean_deg.len() as f64;
    let mut m = BTreeMap::new();
    m.insert("mean_lean_deg".into(), stats::mean(&r.lean_deg));
    m.insert("largest_lean_deg".into(), stats::max(&r.lean_deg));
    m.insert("leaning_pct".into(), leaning);
    let mut out = multi_output(input, vec![make("lean from the start", r.lean_deg), make("pitch", r.pitch_deg), make("roll", r.roll_deg)])
        .with_scalars("motion.posture", "", &m);
    out.text = text;
    Ok(out)
}

/// Does the name of a channel say that it points forwards (and not sideways)?
fn points_forwards(name: &str) -> Option<bool> {
    let lower = name.to_lowercase();
    let mut words = lower.split(|c: char| !c.is_alphanumeric());
    words.find_map(|w| match w {
        "ap" | "front" | "forward" | "forwards" | "anterior" | "anteroposterior" | "sagittal" => Some(true),
        "ml" | "side" | "sideways" | "lateral" | "mediolateral" => Some(false),
        _ => None,
    })
}

fn run_balance(input: &RunInput, p: &Params) -> Result<StepOutput, String> {
    let first = input.signal()?;
    let other = if input.second.is_some() || !p.str_or("other_channel", "").is_empty() {
        input.second_signal(p)?
    } else {
        sibling(input, first).ok_or("choose the channel of the other direction in 'other_channel'")?
    };
    let by_name = points_forwards(&first.name).or(points_forwards(&other.name).map(|o| !o));
    let forwards = match p.str_or("input_is", "auto") {
        "front" => true,
        "side" => false,
        _ => by_name.unwrap_or(false),
    };
    let guessed = p.str_or("input_is", "auto") == "auto" && by_name.is_none();
    let (side, front) = if forwards { (&other, first) } else { (first, &other) };
    for c in [side, front] {
        measured_as(c, &[Dimension::Length], "the place of the centre of pressure in millimetres")?;
    }
    let label = p.str_or("event_label", "");
    let (from, to) = match event_window(input, label, side) {
        Some(w) => w,
        None if !label.is_empty() => return Err(format!("there is no event '{label}' with a duration")),
        None => (0, side.len()),
    };
    let cut = |c: &Channel| -> Vec<f64> {
        let to_mm = c.unit.conversion_factor(Unit::Millimetre).unwrap_or(1.0);
        c.data[from.min(c.len())..to.min(c.len())].iter().map(|v| v * to_mm).collect()
    };
    let s = motion::sway(&cut(side), &cut(front), side.fs, p.f64_or("cutoff_hz", 10.0)).map_err(|e| e.to_string())?;
    let mut m = BTreeMap::new();
    m.insert("speed_mm_per_s".into(), s.speed_mm_per_s);
    m.insert("area_mm2".into(), s.area_mm2);
    m.insert("path_mm".into(), s.path_mm);
    m.insert("rms_side_mm".into(), s.rms_side_mm);
    m.insert("rms_front_mm".into(), s.rms_front_mm);
    m.insert("range_side_mm".into(), s.range_side_mm);
    m.insert("range_front_mm".into(), s.range_front_mm);
    m.insert("mean_frequency_hz".into(), s.mean_frequency_hz);
    let mut out = scalars_output(input, "motion.balance", "", &m).with_unit("mm²", |k| k == "area_mm2").with_unit("mm/s", |k| k == "speed_mm_per_s");
    let turn = s.angle_deg.to_radians();
    let (ex, ey): (Vec<f64>, Vec<f64>) = (0..=120)
        .map(|i| std::f64::consts::TAU * i as f64 / 120.0)
        .map(|a| (s.half_axes_mm.0 * a.cos(), s.half_axes_mm.1 * a.sin()))
        .map(|(u, v)| (s.centre_mm.0 + u * turn.cos() - v * turn.sin(), s.centre_mm.1 + u * turn.sin() + v * turn.cos()))
        .unzip();
    Chart::new("Path of the centre of pressure", &format!("{} (mm)", side.name), &format!("{} (mm)", front.name))
        .equal()
        .coloured("path", &s.side, &s.front, palette_color("matlab", 0), 1.0)
        .coloured("95% ellipse", &ex, &ey, palette_color("matlab", 1), 2.2)
        .draw(&mut out);
    let mut said = Vec::new();
    if side.unit.dimension() != Dimension::Length {
        said.push("The recording names no unit; its values were taken as millimetres.".to_string());
    }
    if guessed {
        said.push(format!("The names do not tell the directions, so '{}' was taken as side to side. On many force plates x points forwards: then choose front in 'input_is'.", side.name));
    }
    out.text = Some(said.join(" ")).filter(|t| !t.is_empty());
    Ok(out)
}

fn run_jump(input: &RunInput, p: &Params) -> Result<StepOutput, String> {
    let ch = input.signal()?;
    if ch.unit != Unit::Newton && ch.unit != Unit::Au {
        return Err(format!("needs a vertical force in newton, but '{}' is in {}", ch.name, ch.unit.symbol()));
    }
    let j = motion::jump(&ch.data, ch.fs, p.f64_or("still_s", 1.0)).map_err(|e| e.to_string())?;
    let mut m = BTreeMap::new();
    m.insert("height_impulse_cm".into(), j.height_impulse_cm);
    m.insert("height_flight_cm".into(), j.height_flight_cm);
    m.insert("flight_time_ms".into(), 1000.0 * (j.landing_s - j.takeoff_s));
    m.insert("takeoff_speed".into(), j.takeoff_speed);
    m.insert("peak_force".into(), j.peak_force_n);
    m.insert("peak_power".into(), j.peak_power_w);
    m.insert("push_time_ms".into(), 1000.0 * (j.takeoff_s - j.start_s));
    m.insert("mass_kg".into(), j.mass_kg);
    let mut out = scalars_output(input, "motion.jump", "", &m)
        .with_unit("m/s", |k| k == "takeoff_speed")
        .with_unit("N", |k| k == "peak_force")
        .with_unit("W", |k| k == "peak_power")
        .with_unit("kg", |k| k == "mass_kg");
    if (j.height_impulse_cm - j.height_flight_cm).abs() > 0.15 * j.height_impulse_cm.max(j.height_flight_cm) {
        let (a, b) = (super::fmt(j.height_impulse_cm), super::fmt(j.height_flight_cm));
        out.dynamic.alerts.push(alert("MOT-006", format!("The push gives {a} cm and the time in the air {b} cm. Such a difference comes from bent knees at the landing or from movement during the quiet second."), "Trust the height from the push when the person stood still first; repeat the jump otherwise."));
    }
    let (a, b) = (((j.start_s - 0.3).max(0.0) * ch.fs) as usize, (((j.landing_s + 0.5) * ch.fs) as usize).min(ch.len()));
    let t: Vec<f64> = (a..b).map(|i| ch.time_of(i)).collect();
    let leaves = ch.start_s + j.takeoff_s;
    Chart::new("Force on the ground", "", "N")
        .panel(2, 1, 1)
        .line("", &t, &ch.data[a..b])
        .across(j.weight_n, "weight")
        .upright(leaves, "take-off")
        .upright(ch.start_s + j.landing_s, "landing")
        .draw(&mut out);
    let until = ((j.takeoff_s * ch.fs) as usize).clamp(a, b);
    Chart::new("Speed of the body upwards", "time (s)", "m/s")
        .panel(2, 1, 2)
        .line("", &t[..until - a], &j.speed[a..until])
        .across(0.0, "")
        .upright(leaves, "take-off")
        .x_range(t[0], t[t.len() - 1])
        .draw(&mut out);
    Ok(out)
}

fn becomes(kind: DataKind) -> fn(&SignalFacts, &Params) -> SignalFacts {
    match kind {
        DataKind::Peaks => |f, _| SignalFacts { kind: DataKind::Peaks, ..f.clone() },
        DataKind::Scalars => |f, _| SignalFacts { kind: DataKind::Scalars, ..f.clone() },
        DataKind::Multi => |f, _| SignalFacts { kind: DataKind::Multi, unit: Unit::Degree, ..f.clone() },
        _ => |f, _| SignalFacts { kind: DataKind::Samples, signal_type: SignalType::Accelerometer, unit: Unit::G, ..f.clone() },
    }
}

fn activity_facts(f: &SignalFacts, p: &Params) -> SignalFacts {
    SignalFacts {
        kind: DataKind::Samples,
        signal_type: SignalType::Activity,
        unit: Unit::MilliG,
        fs: 1.0 / p.f64_or("epoch_s", 5.0).max(1e-9),
        ..f.clone()
    }
}

pub fn blocks() -> Vec<BlockDef> {
    vec![
        simple_with_facts(
            "motion.strength",
            "Movement strength (all axes)",
            Category::Movement,
            "van Hees et al. 2013",
            DataKind::Any,
            DataKind::Samples,
            vec![ParamDef::choice("measure", "magnitude", &[], &["magnitude", "enmo", "dynamic"])],
            vec!["mean_level", "peak_level", "still_level", "moving_pct", "n_axes"],
            vec!["MOT-004"],
            becomes(DataKind::Samples),
            run_strength,
        ),
        simple_with_facts(
            "motion.steps",
            "Steps and cadence",
            Category::Movement,
            "none",
            DataKind::Samples,
            DataKind::Peaks,
            vec![
                ParamDef::num("low_hz", 0.7, &[0.5], 0.1, 5.0),
                ParamDef::num("high_hz", 3.0, &[3.5], 1.0, 10.0),
                ParamDef::num("min_step_s", 0.3, &[0.25, 0.35], 0.05, 3.0),
                ParamDef::num("min_height_g", 0.05, &[0.03, 0.08], 0.001, 5.0),
            ],
            vec!["n_steps", "cadence_per_min", "walking_time_s", "step_time_ms", "step_time_cv_pct", "n_bouts"],
            vec!["MOT-001"],
            becomes(DataKind::Peaks),
            run_steps,
        ),
        simple_with_facts(
            "motion.gait",
            "Regularity and symmetry of walking",
            Category::Movement,
            "Moe-Nilssen & Helbostad 2004; Menz et al. 2003",
            DataKind::Samples,
            DataKind::Scalars,
            vec![ParamDef::text("event_label", ""), ParamDef::num("trim_s", 1.0, &[0.5, 2.0], 0.0, 60.0)],
            vec![
                "step_regularity",
                "stride_regularity",
                "symmetry",
                "harmonic_ratio",
                "cadence_per_min",
                "step_time_ms",
                "stride_time_ms",
                "n_strides",
            ],
            vec!["MOT-001", "MOT-003"],
            becomes(DataKind::Scalars),
            run_gait,
        ),
        simple_with_facts(
            "motion.activity",
            "Activity levels (minutes)",
            Category::Movement,
            "Hildebrand et al. 2014, 2017",
            DataKind::Any,
            DataKind::Samples,
            vec![
                ParamDef::num("epoch_s", 5.0, &[1.0, 60.0], 0.1, 3600.0),
                ParamDef::num("light_mg", 45.0, &[], 1.0, 5000.0),
                ParamDef::num("moderate_mg", 100.0, &[70.0], 1.0, 5000.0),
                ParamDef::num("vigorous_mg", 430.0, &[260.0], 1.0, 10_000.0),
            ],
            vec!["minutes_rest", "minutes_light", "minutes_moderate", "minutes_vigorous", "mean_level"],
            vec!["MOT-005"],
            activity_facts,
            run_activity,
        ),
        simple_with_facts(
            "motion.tremor",
            "Tremor (frequency, size)",
            Category::Movement,
            "Deuschl et al. 1998; Elble & McNames 2016",
            DataKind::Any,
            DataKind::Scalars,
            vec![
                ParamDef::text("event_label", ""),
                ParamDef::num("low_hz", 3.0, &[], 0.5, 30.0),
                ParamDef::num("high_hz", 12.0, &[], 2.0, 50.0),
                ParamDef::num("window_s", 4.0, &[2.0, 8.0], 0.5, 120.0),
            ],
            vec!["tremor_hz", "amplitude_mm", "amplitude_deg", "tremor_rms", "tremor_share_pct", "width_hz"],
            vec!["MOT-002"],
            becomes(DataKind::Scalars),
            run_tremor,
        ),
        simple_with_facts(
            "motion.posture",
            "Posture (lean, pitch, roll)",
            Category::Movement,
            "none",
            DataKind::Any,
            DataKind::Multi,
            vec![
                ParamDef::num("cutoff_hz", 0.5, &[0.25, 1.0], 0.01, 10.0),
                ParamDef::num("reference_s", 5.0, &[], 0.1, 600.0),
                ParamDef::num("limit_deg", 20.0, &[], 0.0, 180.0),
            ],
            vec!["mean_lean_deg", "largest_lean_deg", "leaning_pct"],
            vec![],
            becomes(DataKind::Multi),
            run_posture,
        ),
        simple_with_facts(
            "motion.balance",
            "Balance (centre of pressure)",
            Category::Movement,
            "Prieto et al. 1996",
            DataKind::Samples,
            DataKind::Scalars,
            vec![
                ParamDef::channel_ref("other_channel"),
                ParamDef::choice("input_is", "auto", &[], &["auto", "side", "front"]),
                ParamDef::text("event_label", ""),
                ParamDef::num("cutoff_hz", 10.0, &[5.0], 0.5, 200.0),
            ],
            vec!["speed_mm_per_s", "area_mm2", "path_mm", "rms_side_mm", "rms_front_mm", "range_side_mm", "range_front_mm", "mean_frequency_hz"],
            vec!["MOT-007"],
            becomes(DataKind::Scalars),
            run_balance,
        ),
        simple_with_facts(
            "motion.jump",
            "Jump height and power",
            Category::Movement,
            "Linthorne 2001",
            DataKind::Samples,
            DataKind::Scalars,
            vec![ParamDef::num("still_s", 1.0, &[0.5], 0.05, 60.0)],
            vec!["height_impulse_cm", "height_flight_cm", "flight_time_ms", "takeoff_speed", "peak_force", "peak_power", "push_time_ms", "mass_kg"],
            vec!["MOT-006"],
            becomes(DataKind::Scalars),
            run_jump,
        ),
    ]
}
