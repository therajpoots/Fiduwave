//! Eyes: blinks, saccades with fixations, and the pupil.

use super::charts::Chart;
use super::{alert, event_times, facts_from_channel, measured_as, sibling, simple_with_facts};
use crate::value::palette_color;
use crate::{BlockDef, Category, ParamDef, RunInput, Scalar, StepOutput, Value};
use fiduwave_biosignal::eyes;
use fiduwave_dsp::iir::{FilterKind, butter, sosfiltfilt};
use fiduwave_dsp::stats;
use fiduwave_signal_model::{Channel, DataKind, Dimension, Event, EventSource, Params, ParamsExt, SignalFacts, Unit};
use std::collections::BTreeMap;

fn event(time_s: f64, label: &str, duration_s: f64, block: &str) -> Event {
    Event { time_s, label: label.into(), duration_s: Some(duration_s), channel: None, source: EventSource::Detector(block.into()) }
}

fn run_blinks(input: &RunInput, p: &Params) -> Result<StepOutput, String> {
    let ch = input.signal()?;
    let (found, level) = eyes::blinks(&ch.data, ch.fs, p.f64_or("threshold_sd", 5.0), p.f64_or("min_ms", 50.0), p.f64_or("max_ms", 500.0))
        .map_err(|e| e.to_string())?;
    let mean = |f: &dyn Fn(&eyes::Blink) -> f64| stats::mean(&found.iter().map(f).collect::<Vec<_>>());
    let long = ch.duration_s();
    let mut m = BTreeMap::new();
    m.insert("n_blinks".into(), found.len() as f64);
    m.insert("blinks_per_min".into(), found.len() as f64 / (long / 60.0));
    m.insert("mean_duration_ms".into(), mean(&|b| 1000.0 * (b.end_s - b.start_s)));
    m.insert("mean_height".into(), mean(&|b| b.height));
    m.insert("closed_pct".into(), 100.0 * found.iter().map(|b| b.end_s - b.start_s).sum::<f64>() / long);
    let mut facts = input.facts.clone();
    facts.kind = DataKind::Peaks;
    let idx: Vec<usize> = found.iter().map(|b| b.peak).collect();
    let mut out = StepOutput::new(Value::Peaks { t_s: idx.iter().map(|i| ch.time_of(*i)).collect(), idx: idx.clone(), fs: ch.fs }, facts)
        .with_scalars("eye.blinks", "", &m)
        .with_unit(ch.unit.symbol(), |k| k == "mean_height");
    out.events = found.iter().map(|b| event(ch.start_s + b.start_s, "blink", b.end_s - b.start_s, "eye.blinks")).collect();
    let (before, after) = ((0.3 * ch.fs) as usize, (0.5 * ch.fs) as usize);
    let whole: Vec<&[f64]> = idx.iter().filter(|i| **i >= before && **i + after < level.len()).map(|i| &level[i - before..=i + after]).collect();
    if whole.len() >= 2 {
        let t: Vec<f64> = (0..=before + after).map(|i| (i as f64 - before as f64) / ch.fs).collect();
        let column = |i: usize| whole.iter().map(|w| w[i]).collect::<Vec<f64>>();
        let average: Vec<f64> = (0..t.len()).map(|i| stats::mean(&column(i))).collect();
        let spread: Vec<f64> = (0..t.len()).map(|i| stats::std(&column(i), 1)).collect();
        let (low, high): (Vec<f64>, Vec<f64>) = average.iter().zip(&spread).map(|(a, s)| (a - s, a + s)).unzip();
        Chart::new("The average blink", "time from its top (s)", ch.unit.symbol())
            .band("one standard deviation", &t, &low, &high, palette_color("matlab", 0))
            .coloured("mean", &t, &average, palette_color("matlab", 0), 2.2)
            .draw(&mut out);
    }
    let mut calm = ch.clone();
    calm.data = level;
    out.extra = Some(Value::Signal(calm));
    Ok(out)
}

fn run_saccades(input: &RunInput, p: &Params) -> Result<StepOutput, String> {
    let ch = input.signal()?;
    // the other direction: by name, or the other channel of the same kind
    let other: Option<Channel> =
        if input.second.is_some() || !p.str_or("other_channel", "").is_empty() { Some(input.second_signal(p)?) } else { sibling(input, ch) };
    let volts = ch.unit.conversion_factor(Unit::Microvolt);
    let per_degree = p.f64_or("uv_per_degree", 16.0);
    for c in std::iter::once(ch).chain(&other) {
        measured_as(c, &[Dimension::Angle, Dimension::Voltage], "the direction of the eyes in degrees, or their electrodes in microvolts")?;
    }
    // each direction by its own unit: electrodes in volts, a tracker in degrees
    let degrees = |c: &Channel| -> Vec<f64> {
        let scale = c.unit.conversion_factor(Unit::Microvolt).map_or(1.0, |f| f / per_degree);
        c.data.iter().map(|v| v * scale).collect()
    };
    let x = degrees(ch);
    let y = other.as_ref().filter(|o| (o.fs - ch.fs).abs() < 1e-9).map(degrees);
    let (mut found, speed) = eyes::saccades(&x, y.as_deref(), ch.fs, p.f64_or("lambda", 6.0), p.f64_or("min_ms", 12.0), p.f64_or("join_ms", 20.0))
        .map_err(|e| e.to_string())?;
    let smallest = p.f64_or("min_degrees", 0.0);
    found.retain(|s| s.amplitude >= smallest);
    let mean = |f: &dyn Fn(&eyes::Saccade) -> f64| stats::mean(&found.iter().map(f).collect::<Vec<_>>());
    // what lies between two saccades and lasts at least 60 ms is a fixation
    let fixations: Vec<(usize, usize)> =
        found.windows(2).map(|w| (w[0].end, w[1].start)).filter(|(a, b)| (*b as f64 - *a as f64) / ch.fs >= 0.06).collect();
    let mut m = BTreeMap::new();
    m.insert("n_saccades".into(), found.len() as f64);
    m.insert("saccades_per_s".into(), found.len() as f64 / ch.duration_s());
    m.insert("mean_amplitude_deg".into(), mean(&|s| s.amplitude));
    m.insert("mean_peak_speed".into(), mean(&|s| s.peak_speed));
    m.insert("mean_duration_ms".into(), mean(&|s| 1000.0 * (s.end - s.start) as f64 / ch.fs));
    m.insert("n_fixations".into(), fixations.len() as f64);
    m.insert("mean_fixation_ms".into(), stats::mean(&fixations.iter().map(|(a, b)| 1000.0 * (b - a) as f64 / ch.fs).collect::<Vec<_>>()));
    // real saccades follow the main sequence: the larger, the faster
    let (size, top): (Vec<f64>, Vec<f64>) = found.iter().filter(|s| s.amplitude > 0.0).map(|s| (s.amplitude, s.peak_speed)).unzip();
    let logs = |v: &[f64]| v.iter().map(|a| a.log10()).collect::<Vec<f64>>();
    m.insert("main_sequence_r".into(), if size.len() >= 3 { stats::pearson(&logs(&size), &logs(&top)).r } else { f64::NAN });
    let mut facts = input.facts.clone();
    facts.kind = DataKind::Peaks;
    let idx: Vec<usize> = found.iter().map(|s| s.start).collect();
    let mut out = StepOutput::new(Value::Peaks { t_s: idx.iter().map(|i| ch.time_of(*i)).collect(), idx, fs: ch.fs }, facts)
        .with_scalars("eye.saccades", "", &m)
        .with_unit("°/s", |k| k == "mean_peak_speed");
    out.events = found.iter().map(|s| event(ch.time_of(s.start), "saccade", (s.end - s.start) as f64 / ch.fs, "eye.saccades")).collect();
    if volts.is_some() {
        out.text = Some(format!(
            "Electrodes measure volts, not degrees: {per_degree} µV were taken for one degree. Measure this number for every person by looking at two points a known angle apart."
        ));
    }
    Chart::new("Main sequence", "size (degrees)", "peak speed (degrees/s)").panel(1, 2, 1).dots("", &size, &top).draw(&mut out);
    match &y {
        Some(y) => {
            let (fx, fy): (Vec<f64>, Vec<f64>) = fixations.iter().map(|(a, b)| (stats::median(&x[*a..*b]), stats::median(&y[*a..*b]))).unzip();
            Chart::new("Path of the gaze", "to the right (degrees)", "up (degrees)")
                .panel(1, 2, 2)
                .equal()
                .coloured("path", &x, y, [140, 148, 163], 0.8)
                .points("fixations", &fx, &fy, palette_color("matlab", 1), 6.0)
                .draw(&mut out);
        }
        None => {
            let long: Vec<f64> = fixations.iter().map(|(a, b)| (b - a) as f64 / ch.fs).collect();
            if long.len() >= 5 {
                Chart::new("Length of the fixations", "seconds", "share").panel(1, 2, 2).density("", &long).draw(&mut out);
            }
        }
    }
    let mut c = Channel::new("speed of the eye".to_string(), ch.signal_type, Unit::DegreePerSecond, ch.fs, speed);
    c.start_s = ch.start_s;
    out.extra = Some(Value::Signal(c));
    Ok(out)
}

fn run_pupil(input: &RunInput, p: &Params) -> Result<StepOutput, String> {
    let ch = input.signal()?;
    let (mut clean, valid) = eyes::clean_pupil(&ch.data, ch.fs, p.f64_or("speed_mad", 16.0), p.f64_or("max_gap_ms", 600.0) / 1000.0);
    let cutoff = p.f64_or("smooth_hz", 4.0);
    // longer gaps stay empty; the parts between them are smoothed one by one
    if cutoff > 0.0 && cutoff < 0.45 * ch.fs {
        let sos = butter(2, FilterKind::Lowpass, &[cutoff], ch.fs).map_err(|e| e.to_string())?;
        let mut i = 0;
        while i < clean.len() {
            let end = (i..clean.len()).find(|j| clean[*j].is_nan()).unwrap_or(clean.len());
            if end - i > 30 {
                if let Ok(y) = sosfiltfilt(&sos, &clean[i..end]) {
                    clean[i..end].copy_from_slice(&y);
                }
            }
            i = end + 1;
        }
    }
    let known: Vec<f64> = clean.iter().copied().filter(|v| v.is_finite()).collect();
    if known.is_empty() {
        return Err("the pupil was never seen: every sample is missing, zero or too fast".into());
    }
    let mut c = ch.clone();
    c.data = clean.clone();
    c.name = format!("{} without blinks", ch.name);
    let facts = facts_from_channel(input.facts, &c);
    let mut out = StepOutput::signal(c, facts);
    let unit = ch.unit.symbol();
    let mut put = |key: &str, v: f64, unit: &str| {
        out.scalars.insert(key.into(), Scalar::new(v, unit, format!("eye.pupil.out.{key}")));
    };
    put("valid_pct", 100.0 * valid, "%");
    put("mean_size", stats::mean(&known), unit);
    if valid < 0.6 {
        let share = 100.0 * (1.0 - valid);
        out.dynamic.alerts.push(alert(
            "EYE-004",
            format!("{share:.0}% of the samples had to be taken out, so the size of the pupil rests on what is left."),
            "Check the tracker and the light, or leave this recording out.",
        ));
    }
    let label = p.str_or("event_label", "");
    let events: Vec<f64> = event_times(input, label).into_iter().map(|t| t - ch.start_s).collect();
    if label.is_empty() || events.is_empty() {
        if !label.is_empty() {
            out.text = Some(format!("There is no event '{label}', so only the cleaning was done."));
        }
        return Ok(out);
    }
    let (before, after) = ((p.f64_or("before_s", 0.5) * ch.fs).round() as usize, (p.f64_or("after_s", 5.0) * ch.fs).round() as usize);
    let trials: Vec<Vec<f64>> = events
        .iter()
        .map(|t| (t * ch.fs).round())
        .filter(|i| *i >= before as f64 && *i as usize + after < clean.len())
        .map(|i| clean[i as usize - before..=i as usize + after].to_vec())
        .filter(|w| w.iter().all(|v| v.is_finite()))
        .map(|w| {
            let level = stats::mean(&w[..before.max(1)]);
            w.into_iter().map(|v| v - level).collect()
        })
        .collect();
    if trials.is_empty() {
        out.text = Some("No event has a whole stretch of valid samples around it, so there is no average response.".into());
        return Ok(out);
    }
    let t: Vec<f64> = (0..=before + after).map(|i| (i as f64 - before as f64) / ch.fs).collect();
    let column = |i: usize| trials.iter().map(|w| w[i]).collect::<Vec<f64>>();
    let average: Vec<f64> = (0..t.len()).map(|i| stats::mean(&column(i))).collect();
    let error: Vec<f64> =
        (0..t.len()).map(|i| if trials.len() > 1 { stats::std(&column(i), 1) / (trials.len() as f64).sqrt() } else { 0.0 }).collect();
    let top = (before..average.len()).fold(before, |best, i| if average[i].abs() > average[best].abs() { i } else { best });
    let start = (before..top).find(|i| average[*i].abs() > 0.1 * average[top].abs() && average[*i].signum() == average[top].signum()).unwrap_or(top);
    let mut put = |key: &str, v: f64, unit: &str| {
        out.scalars.insert(key.into(), Scalar::new(v, unit, format!("eye.pupil.out.{key}")));
    };
    put("n_events", trials.len() as f64, "");
    put("largest_change", average[top], unit);
    put("time_to_peak_ms", 1000.0 * t[top], "ms");
    put("latency_ms", 1000.0 * t[start], "ms");
    let (low, high): (Vec<f64>, Vec<f64>) = average.iter().zip(&error).map(|(a, e)| (a - e, a + e)).unzip();
    Chart::new("The answer of the pupil", "time from the event (s)", &format!("change ({unit})"))
        .band("standard error", &t, &low, &high, palette_color("matlab", 0))
        .coloured("mean", &t, &average, palette_color("matlab", 0), 2.2)
        .upright(0.0, "event")
        .draw(&mut out);
    Ok(out)
}

fn peaks(f: &SignalFacts, _p: &Params) -> SignalFacts {
    SignalFacts { kind: DataKind::Peaks, ..f.clone() }
}

pub fn blocks() -> Vec<BlockDef> {
    vec![
        simple_with_facts(
            "eye.blinks",
            "Blinks",
            Category::Eyes,
            "none",
            DataKind::Samples,
            DataKind::Peaks,
            vec![
                ParamDef::num("threshold_sd", 5.0, &[4.0, 6.0], 1.0, 50.0),
                ParamDef::num("min_ms", 50.0, &[], 5.0, 1000.0),
                ParamDef::num("max_ms", 500.0, &[400.0], 50.0, 5000.0),
            ],
            vec!["n_blinks", "blinks_per_min", "mean_duration_ms", "mean_height", "closed_pct"],
            vec![],
            peaks,
            run_blinks,
        ),
        simple_with_facts(
            "eye.saccades",
            "Saccades and fixations",
            Category::Eyes,
            "Engbert & Kliegl 2003",
            DataKind::Samples,
            DataKind::Peaks,
            vec![
                ParamDef::channel_ref("other_channel"),
                ParamDef::num("lambda", 6.0, &[5.0, 7.0], 1.0, 50.0),
                ParamDef::num("min_ms", 12.0, &[8.0, 16.0], 1.0, 200.0),
                ParamDef::num("join_ms", 20.0, &[], 0.0, 500.0).advanced(),
                ParamDef::num("min_degrees", 0.0, &[], 0.0, 90.0),
                ParamDef::num("uv_per_degree", 16.0, &[], 0.1, 1000.0),
            ],
            vec![
                "n_saccades",
                "saccades_per_s",
                "mean_amplitude_deg",
                "mean_peak_speed",
                "mean_duration_ms",
                "n_fixations",
                "mean_fixation_ms",
                "main_sequence_r",
            ],
            vec!["EYE-001", "EYE-002", "EYE-003"],
            peaks,
            run_saccades,
        ),
        simple_with_facts(
            "eye.pupil",
            "Pupil: blinks out, answer to events",
            Category::Eyes,
            "Kret & Sjak-Shie 2019",
            DataKind::Samples,
            DataKind::Samples,
            vec![
                ParamDef::text("event_label", ""),
                ParamDef::num("before_s", 0.5, &[0.2], 0.02, 60.0),
                ParamDef::num("after_s", 5.0, &[], 0.1, 120.0),
                ParamDef::num("speed_mad", 16.0, &[10.0], 1.0, 200.0).advanced(),
                ParamDef::num("max_gap_ms", 600.0, &[400.0], 10.0, 10_000.0),
                ParamDef::num("smooth_hz", 4.0, &[6.0], 0.0, 100.0),
            ],
            vec!["valid_pct", "mean_size", "largest_change", "latency_ms", "time_to_peak_ms", "n_events"],
            vec!["EYE-004"],
            |f, _| f.clone(),
            run_pupil,
        ),
    ]
}
