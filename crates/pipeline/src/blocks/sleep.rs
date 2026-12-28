//! Sleep and the rhythm of the day: hypnograms, sleep from the wrist, cosinor and rest and activity.

use super::charts::Chart;
use super::{alert, new_signal, scalars_output, simple_with_facts, start_hour};
use crate::value::palette_color;
use crate::{BlockDef, Category, ParamDef, RunInput, Scalar, StepOutput, Value};
use fiduwave_biosignal::sleep::{self, Stage};
use fiduwave_dsp::stats;
use fiduwave_signal_model::{Channel, DataKind, Event, EventSource, Params, ParamsExt, SignalFacts, SignalType, Unit};
use std::collections::BTreeMap;

/// The stages, one for each epoch, and when the first one begins: from the marks of the recording, or
/// from a channel of numbers.
fn stages(input: &RunInput, epoch_s: f64) -> Result<(Vec<Stage>, f64), String> {
    let marks: Vec<(f64, f64, Stage)> =
        input.events.iter().filter_map(|e| Some((e.time_s, e.duration_s.unwrap_or(epoch_s), Stage::parse(&e.label)?))).collect();
    if marks.len() >= 2 {
        let end = marks.iter().map(|m| m.0 + m.1).fold(0.0, f64::max);
        let start = marks.iter().map(|m| m.0).fold(f64::INFINITY, f64::min);
        let mut out = vec![Stage::Unknown; ((end - start) / epoch_s).round().max(1.0) as usize];
        for (t, long, stage) in marks {
            let a = ((t - start) / epoch_s).round() as usize;
            let b = a + (long / epoch_s).round().max(1.0) as usize;
            let last = out.len();
            out[a.min(last)..b.min(last)].fill(stage);
        }
        return Ok((out, start));
    }
    let of_type = |c: &&Channel| c.signal_type == SignalType::SleepStage;
    let ch =
        input.value.as_signal().filter(of_type).or_else(|| input.recording.channels.iter().find(of_type)).ok_or(
            "there are no sleep stages: import them as events (\"Sleep stage N2\") or as a channel of numbers (0 wake, 1 to 3 sleep, 5 REM)",
        )?;
    // one number for each epoch, whatever the rate of the channel
    let per = epoch_s * ch.fs;
    let n = (ch.len() as f64 / per).floor().max(1.0) as usize;
    Ok((
        (0..n)
            .map(|k| ch.data.get((((k as f64 + 0.5) * per) as usize).min(ch.len() - 1)).copied().map_or(Stage::Unknown, Stage::from_code))
            .collect(),
        ch.start_s,
    ))
}

fn run_night(input: &RunInput, p: &Params) -> Result<StepOutput, String> {
    let epoch = p.f64_or("epoch_s", 30.0);
    let (all, start) = stages(input, epoch)?;
    // nobody scores the time before lights out and after lights on: it is no part of the night
    let (first, end) = sleep::scored_night(&all, (3600.0 / epoch) as usize).ok_or("none of the epochs has a stage")?;
    let s = &all[first..end];
    let begins = start + first as f64 * epoch;
    let m = sleep::night(s, epoch);
    let mut out =
        scalars_output(input, "sleep.night", "", &m).with_unit("min", |k| k.ends_with("_min")).with_unit("per hour", |k| k == "stage_shifts_per_h");
    let lost = 100.0 * s.iter().filter(|s| **s == Stage::Unknown).count() as f64 / s.len() as f64;
    if lost > 5.0 {
        out.dynamic.alerts.push(alert(
            "SLP-001",
            format!("{lost:.0}% of the epochs have no stage; they count as time in bed but not as sleep."),
            "Score them, or cut the recording from lights out to lights on.",
        ));
    }
    if s.len() < all.len() {
        let minutes = |epochs: usize| super::fmt(epochs as f64 * epoch / 60.0);
        out.text = Some(format!("Not scored and left out: {} min before the night and {} min after it.", minutes(first), minutes(all.len() - end)));
    }
    let hours: Vec<f64> = (0..s.len()).map(|i| (begins + i as f64 * epoch) / 3600.0).collect();
    let height: Vec<f64> = s.iter().map(|s| s.height()).collect();
    // REM sleep stands out as a thick line, as in every sleep laboratory
    let (rx, ry): (Vec<f64>, Vec<f64>) = hours
        .iter()
        .zip(s)
        .flat_map(|(h, s)| if *s == Stage::Rem { [(*h, 3.0), (h + epoch / 3600.0, 3.0)] } else { [(f64::NAN, f64::NAN); 2] })
        .unzip();
    Chart::new("Hypnogram", "hours", "")
        .panel(2, 1, 1)
        .stairs("", &hours, &height)
        .coloured("REM", &rx, &ry, palette_color("matlab", 1), 5.0)
        .y_names(&[(0.0, "N3"), (1.0, "N2"), (2.0, "N1"), (3.0, "REM"), (4.0, "wake")])
        .y_range(-0.4, 4.4)
        .quiet()
        .draw(&mut out);
    let mut bars = Chart::new("Minutes in every stage", "", "min").panel(2, 1, 2);
    for (k, (stage, name)) in Stage::NAMES.iter().enumerate() {
        bars = bars.bars(name, &[k as f64 + 1.0], &[s.iter().filter(|x| **x == *stage).count() as f64 * epoch / 60.0], 0.7);
    }
    bars.x_names(&Stage::NAMES.iter().enumerate().map(|(k, n)| (k as f64 + 1.0, n.1)).collect::<Vec<_>>()).quiet().draw(&mut out);
    Ok(out)
}

fn run_wrist(input: &RunInput, p: &Params) -> Result<StepOutput, String> {
    let ch = input.signal()?;
    // both formulas were made for counts of one minute
    let per = 60.0 * ch.fs;
    if per < 0.999 {
        return Err(format!("needs at least one value every minute; this signal has one every {} s", super::fmt(1.0 / ch.fs)));
    }
    let scale = p.f64_or("scale", 1.0);
    let minutes = (ch.len() as f64 / per).floor() as usize;
    let counts: Vec<f64> = (0..minutes)
        .map(|k| scale * ch.data[(k as f64 * per).round() as usize..(((k + 1) as f64 * per).round() as usize).min(ch.len())].iter().sum::<f64>())
        .collect();
    if counts.len() < 60 {
        return Err("needs at least an hour of movement counts".into());
    }
    let asleep = if p.str_or("method", "cole_kripke") == "sadeh" { sleep::sadeh(&counts) } else { sleep::cole_kripke(&counts) };
    // the main sleep from noon to noon, or of every 24 hours when the time of the day is not known
    let pause = p.usize_or("pause_min", 60);
    let hour = start_hour(input, p);
    let noon = hour.map_or(0, |h| ((12.0 - h).rem_euclid(24.0) * 60.0).round() as usize);
    let mut borders: Vec<usize> = std::iter::once(0).chain((0..).map(|d| noon + d * 1440).take_while(|b| *b < counts.len())).collect();
    borders.push(counts.len());
    borders.dedup();
    let nights: Vec<(usize, usize)> = borders
        .windows(2)
        .filter_map(|w| sleep::main_sleep(&asleep[w[0]..w[1]], pause).map(|(s, e)| (w[0] + s, w[0] + e)).filter(|(s, e)| e - s >= 90))
        .collect();
    let days = counts.len().div_ceil(1440);
    let mean = |f: &dyn Fn(&(usize, usize)) -> f64| stats::mean(&nights.iter().map(f).collect::<Vec<_>>());
    let sleeps = |n: &(usize, usize)| asleep[n.0..n.1].iter().filter(|s| **s).count() as f64;
    let mut c =
        Channel::new("asleep".to_string(), SignalType::SleepStage, Unit::Au, 1.0 / 60.0, asleep.iter().map(|s| f64::from(u8::from(*s))).collect());
    c.start_s = ch.start_s;
    let mut out = new_signal(input, c);
    let mut m = BTreeMap::new();
    m.insert("sleep_h_per_night".to_string(), (mean(&|n| sleeps(n) / 60.0), "h"));
    m.insert("time_in_bed_h".into(), (mean(&|n| (n.1 - n.0) as f64 / 60.0), "h"));
    m.insert("sleep_efficiency_pct".into(), (mean(&|n| 100.0 * sleeps(n) / (n.1 - n.0) as f64), "%"));
    m.insert("wake_after_onset_min".into(), (mean(&|n| (n.1 - n.0) as f64 - sleeps(n)), "min"));
    m.insert("awakenings".into(), (mean(&|n| asleep[n.0..n.1].windows(2).filter(|w| w[0] && !w[1]).count() as f64), ""));
    m.insert("n_nights".into(), (nights.len() as f64, ""));
    if let Some(h) = hour {
        // the mean of clock times goes around midnight
        let round = |f: &dyn Fn(&(usize, usize)) -> usize| {
            let (s, c): (Vec<f64>, Vec<f64>) =
                nights.iter().map(|n| std::f64::consts::TAU * (h + f(n) as f64 / 60.0) / 24.0).map(f64::sin_cos).unzip();
            (stats::mean(&s).atan2(stats::mean(&c)) * 24.0 / std::f64::consts::TAU).rem_euclid(24.0)
        };
        m.insert("falls_asleep_at".into(), (round(&|n| n.0), "o'clock"));
        m.insert("wakes_at".into(), (round(&|n| n.1), "o'clock"));
    }
    for (key, (v, unit)) in m {
        out.scalars.insert(key.clone(), Scalar::new(v, unit, format!("sleep.wrist.out.{key}")));
    }
    out.events = nights
        .iter()
        .map(|(a, b)| Event {
            time_s: ch.start_s + 60.0 * *a as f64,
            label: "night".into(),
            duration_s: Some(60.0 * (b - a) as f64),
            channel: None,
            source: EventSource::Detector("sleep.wrist".into()),
        })
        .collect();
    // one row for each day, the usual picture of a sleep diary
    let mut rows = Vec::new();
    for d in 0..days {
        let mut row = counts[d * 1440..((d + 1) * 1440).min(counts.len())].to_vec();
        row.resize(1440, f64::NAN);
        rows.push(
            row.chunks(10).map(|c| (1.0 + stats::mean(&c.iter().copied().filter(|v| v.is_finite()).collect::<Vec<_>>())).ln()).collect::<Vec<f64>>(),
        );
    }
    let first = hour.unwrap_or(0.0);
    let mut map = crate::Matrix::from_rows(crate::MatrixKind::Epochs, rows);
    map.x = (0..map.cols).map(|k| first + k as f64 / 6.0).collect();
    map.y = (0..map.rows).map(|k| (map.rows - k) as f64).collect();
    let mut chart = Chart::new(
        "Movement of every day; the lines mark the nights",
        if hour.is_some() { "hour of the day (24 and more is after midnight)" } else { "hours from the start" },
        "day",
    )
    .over(&map)
    .colours("gray");
    for (a, b) in &nights {
        // a night that goes on in the next row is drawn in two parts
        for row in a / 1440..=(b - 1) / 1440 {
            let at = |i: usize| first + (i - row * 1440) as f64 / 60.0;
            let y = (days - row) as f64;
            chart = chart.coloured("", &[at(*a.max(&(row * 1440))), at(*b.min(&((row + 1) * 1440)))], &[y, y], palette_color("matlab", 2), 3.0);
        }
    }
    chart.draw(&mut out);
    out.text = Some("Asleep and awake are guesses from movement: lying still and awake counts as sleep.".into());
    Ok(out)
}

fn run_cosinor(input: &RunInput, p: &Params) -> Result<StepOutput, String> {
    let ch = input.signal()?;
    let period = p.f64_or("period_h", 24.0);
    let hour = start_hour(input, p);
    let step = ch.len().div_ceil(20_000).max(1);
    // long recordings are averaged first; the slow curve does not change
    let y: Vec<f64> = ch.data.chunks(step).map(|c| stats::mean(&c.iter().copied().filter(|v| v.is_finite()).collect::<Vec<_>>())).collect();
    let t: Vec<f64> = (0..y.len()).map(|i| hour.unwrap_or(0.0) + (i as f64 + 0.5) * step as f64 / ch.fs / 3600.0).collect();
    let c = sleep::cosinor(&t, &y, period).map_err(|e| e.to_string())?;
    let unit = ch.unit.symbol();
    let mut m = BTreeMap::new();
    m.insert("mesor".into(), c.mesor);
    m.insert("amplitude".into(), c.amplitude);
    m.insert("peak_hour".into(), c.peak_h);
    m.insert("r_squared".into(), c.r_squared);
    m.insert("p_value".into(), c.p);
    m.insert("days".into(), ch.duration_s() / 86_400.0);
    let mut out = scalars_output(input, "rhythm.cosinor", "", &m)
        .with_unit(unit, |k| k == "mesor" || k == "amplitude")
        .with_unit(if hour.is_some() { "o'clock" } else { "h after the start" }, |k| k == "peak_hour")
        .with_unit("days", |k| k == "days");
    Chart::new(
        &format!("A wave of {} hours", super::fmt(period)),
        if hour.is_some() { "hours from midnight of the first day" } else { "hours from the start" },
        unit,
    )
    .data("measured", &t, &y)
    .line("fitted", &t, &c.fitted)
    .across(c.mesor, "mean level")
    .draw(&mut out);
    out.extra = Some(Value::Waveform { t_s: t.iter().map(|h| 3600.0 * h).collect(), y: c.fitted, unit: ch.unit, name: "fitted wave".into() });
    Ok(out)
}

fn run_rest(input: &RunInput, p: &Params) -> Result<StepOutput, String> {
    let ch = input.signal()?;
    // at most one value a minute is needed, and whole parts of an hour
    let step = ((60.0 * ch.fs).round() as usize).max(1);
    let x: Vec<f64> = if step > 1 { ch.data.chunks(step).map(stats::mean).collect() } else { ch.data.clone() };
    let hour = start_hour(input, p);
    let r = sleep::rhythm(&x, step as f64 / ch.fs, hour.unwrap_or(0.0)).map_err(|e| e.to_string())?;
    let unit = ch.unit.symbol();
    let clock = if hour.is_some() { "o'clock" } else { "h after the start" };
    let mut m = BTreeMap::new();
    m.insert("stability".into(), r.stability);
    m.insert("variability".into(), r.variability);
    m.insert("relative_amplitude".into(), r.relative_amplitude);
    m.insert("least_active_5h".into(), r.l5);
    m.insert("least_active_start".into(), r.l5_h);
    m.insert("most_active_10h".into(), r.m10);
    m.insert("most_active_start".into(), r.m10_h);
    m.insert("days".into(), ch.duration_s() / 86_400.0);
    let mut out = scalars_output(input, "rhythm.rest_activity", "", &m)
        .with_unit(unit, |k| k == "least_active_5h" || k == "most_active_10h")
        .with_unit(clock, |k| k.ends_with("_start"))
        .with_unit("days", |k| k == "days");
    let smooth = fiduwave_dsp::smooth::moving_average(&r.profile, (r.profile.len() / 48).max(1));
    Chart::new("The average day", if hour.is_some() { "hour of the day" } else { "hours from the start" }, unit)
        .line("", &r.hours, &smooth)
        .upright(r.l5_h, "5 quiet hours start")
        .upright(r.m10_h, "10 active hours start")
        .draw(&mut out);
    Ok(out)
}

pub fn blocks() -> Vec<BlockDef> {
    let numbers = |f: &SignalFacts, _: &Params| SignalFacts { kind: DataKind::Scalars, ..f.clone() };
    let states = |f: &SignalFacts, _: &Params| SignalFacts {
        kind: DataKind::Samples,
        signal_type: SignalType::SleepStage,
        unit: Unit::Au,
        fs: 1.0 / 60.0,
        ..f.clone()
    };
    let hour = || ParamDef::num("start_hour", -1.0, &[], -1.0, 24.0);
    vec![
        simple_with_facts(
            "sleep.night",
            "Summary of a night (hypnogram)",
            Category::Sleep,
            "Berry et al., AASM manual",
            DataKind::Any,
            DataKind::Scalars,
            vec![ParamDef::num("epoch_s", 30.0, &[], 1.0, 300.0)],
            vec![
                "total_sleep_min",
                "sleep_efficiency_pct",
                "sleep_latency_min",
                "rem_latency_min",
                "wake_after_onset_min",
                "awakenings",
                "n1_pct",
                "n2_pct",
                "n3_pct",
                "rem_pct",
                "rem_periods",
                "stage_shifts_per_h",
                "time_in_bed_min",
            ],
            vec!["SLP-001", "SLP-002"],
            numbers,
            run_night,
        ),
        simple_with_facts(
            "sleep.wrist",
            "Sleep from wrist movement",
            Category::Sleep,
            "Cole et al. 1992; Sadeh et al. 1994",
            DataKind::Samples,
            DataKind::Samples,
            vec![
                ParamDef::choice("method", "cole_kripke", &["sadeh"], &["cole_kripke", "sadeh"]),
                ParamDef::num("scale", 1.0, &[], 1e-6, 1e6),
                ParamDef::int("pause_min", 60, &[30], 5, 600),
                hour(),
            ],
            vec![
                "sleep_h_per_night",
                "sleep_efficiency_pct",
                "wake_after_onset_min",
                "awakenings",
                "falls_asleep_at",
                "wakes_at",
                "time_in_bed_h",
                "n_nights",
            ],
            vec!["SLP-003"],
            states,
            run_wrist,
        ),
        simple_with_facts(
            "rhythm.cosinor",
            "Daily rhythm (cosinor)",
            Category::Sleep,
            "Cornelissen 2014",
            DataKind::Samples,
            DataKind::Scalars,
            vec![ParamDef::num("period_h", 24.0, &[23.5, 24.5], 0.05, 1000.0), hour()],
            vec!["mesor", "amplitude", "peak_hour", "r_squared", "p_value", "days"],
            vec!["SLP-004"],
            numbers,
            run_cosinor,
        ),
        simple_with_facts(
            "rhythm.rest_activity",
            "Rest and activity (IS, IV, L5, M10)",
            Category::Sleep,
            "Witting et al. 1990; van Someren et al. 1999",
            DataKind::Samples,
            DataKind::Scalars,
            vec![hour()],
            vec![
                "stability",
                "variability",
                "relative_amplitude",
                "least_active_5h",
                "least_active_start",
                "most_active_10h",
                "most_active_start",
                "days",
            ],
            vec!["SLP-005"],
            numbers,
            run_rest,
        ),
    ]
}
