//! More EEG: maps of the scalp, rhythms after an event, peaks of a response, burst suppression, and two
//! methods of brain-computer interfaces.

use super::charts::Chart;
use super::{alert, event_times, matrix_output, new_signal, number_list, scalars_output, simple_with_facts};
use crate::value::palette_color;
use crate::{BlockDef, Category, Matrix, MatrixKind, ParamDef, RunInput, Scalar, StepOutput, Value};
use fiduwave_biosignal::{eeg_more, montage};
use fiduwave_dsp::fir::Window;
use fiduwave_dsp::iir::{FilterKind, butter, sosfiltfilt};
use fiduwave_dsp::spectral::{Detrend, Scaling, welch};
use fiduwave_dsp::stats;
use fiduwave_signal_model::{Channel, DataKind, Event, EventSource, Params, ParamsExt, SignalFacts, SignalType};
use std::collections::BTreeMap;

/// The channels of the cap: those of the step before, or all EEG channels of the recording that go
/// with the input.
fn cap(input: &RunInput) -> Result<Vec<Channel>, String> {
    let all: Vec<Channel> = match input.value {
        Value::Multi(v) => v.clone(),
        Value::Signal(c) => {
            let same = |x: &&Channel| x.signal_type == c.signal_type && (x.fs - c.fs).abs() < 1e-9 && x.len() == c.len();
            input.recording.channels.iter().filter(same).cloned().collect()
        }
        other => return Err(format!("needs several EEG channels, got {}", other.summary())),
    };
    if all.len() < 2 {
        return Err("needs several EEG channels; put 'All channels' before this step".into());
    }
    Ok(all)
}

/// The channels whose place on the head is known, with that place.
fn placed(channels: Vec<Channel>) -> Result<Vec<(Channel, montage::Point)>, String> {
    let known: Vec<(Channel, montage::Point)> =
        channels.into_iter().filter_map(|c| montage::electrode(&c.name).and_then(|n| montage::position_of(&n)).map(|p| (c, p))).collect();
    if known.len() < 4 {
        return Err(format!(
            "a map needs at least four electrodes with names of the 10-20 system (Fp1, Cz, O2 ...); {}",
            if known.is_empty() { "none was found".to_string() } else { format!("only {} have one", known.len()) }
        ));
    }
    Ok(known)
}

/// A map of the scalp from one value for each electrode.
fn scalp(names: &[String], places: &[montage::Point], values: &[f64], label: &str) -> Result<Matrix, String> {
    let s = montage::Scalp::fit(places, values, 1e-5).map_err(|e| e.to_string())?;
    let (axis, data) = s.map(81, 1.0);
    let mut m = Matrix { kind: MatrixKind::Scalp, rows: axis.len(), cols: axis.len(), data, x: axis.clone(), y: axis, ..Default::default() };
    m.x_label = "left to right".into();
    m.y_label = "back to front".into();
    m.value_label = label.into();
    m.col_labels = names.to_vec();
    Ok(m)
}

fn head_chart(title: &str, m: &Matrix) -> Chart {
    let (lo, hi) = m.min_max();
    Chart::new(title, "", "").over(m).colours(if lo < 0.0 && hi > 0.0 { "diverging" } else { "viridis" }).head(&m.col_labels)
}

fn run_topography(input: &RunInput, p: &Params) -> Result<StepOutput, String> {
    let known = placed(cap(input)?)?;
    let fs = known[0].0.fs;
    let measure = p.str_or("measure", "band_power");
    let (lo, hi) = (p.f64_or("low_hz", 8.0), p.f64_or("high_hz", 13.0));
    let label = p.str_or("event_label", "");
    let unit = known[0].0.unit;
    let events: Vec<f64> = event_times(input, label).into_iter().map(|t| t - known[0].0.start_s).collect();
    let (at, width) = (p.f64_or("time_s", 0.3), p.f64_or("width_s", 0.05));
    // a part of the recording: the stretches of the named event, or everything
    let stretches: Vec<(usize, usize)> = if label.is_empty() {
        vec![(0, known[0].0.len())]
    } else {
        input
            .events
            .iter()
            .filter(|e| e.label.to_lowercase().contains(&label.to_lowercase()))
            .filter_map(|e| Some((e.time_s, e.duration_s?)))
            .map(|(t, d)| (((t - known[0].0.start_s) * fs).max(0.0) as usize, (((t - known[0].0.start_s + d) * fs) as usize).min(known[0].0.len())))
            .filter(|(a, b)| b > a)
            .collect()
    };
    let value = |c: &Channel| -> Result<f64, String> {
        match measure {
            "response" => {
                let r =
                    fiduwave_biosignal::eeg::erp(&c.data, fs, &events, 0.2, (at + width).max(0.1) + 0.05, 0.2, None).map_err(|e| e.to_string())?;
                let inside: Vec<f64> =
                    r.t_s.iter().zip(&r.average).filter(|(t, _)| (**t - at).abs() <= 0.5 * width + 0.5 / fs).map(|(_, v)| *v).collect();
                Ok(stats::mean(&inside))
            }
            "amplitude" => Ok(stats::rms(&stretches.iter().flat_map(|(a, b)| fiduwave_dsp::detrend_constant(&c.data[*a..*b])).collect::<Vec<_>>())),
            _ => {
                let (mut own, mut all, mut weight) = (0.0, 0.0, 0.0);
                for (a, b) in &stretches {
                    let part = &c.data[*a..*b];
                    let seg = ((2.0 * fs) as usize).min(part.len()).max(8);
                    if part.len() < 8 {
                        continue;
                    }
                    let s = welch(part, fs, Window::Hann, seg, None, None, Detrend::Constant, Scaling::Density).map_err(|e| e.to_string())?;
                    let long = (b - a) as f64;
                    own += long * s.band_power(lo, hi);
                    all += long * s.band_power(1.0, 45f64.min(0.45 * fs));
                    weight += long;
                }
                Ok(if measure == "relative_power" { 100.0 * own / all.max(1e-300) } else { own / weight.max(1.0) })
            }
        }
    };
    if measure == "response" && (label.is_empty() || events.is_empty()) {
        return Err("name the event whose answer the map shall show in 'event_label'".into());
    }
    if stretches.is_empty() && measure != "response" {
        return Err(format!("there is no event '{label}' with a duration"));
    }
    if hi <= lo || hi >= 0.5 * fs {
        return Err(format!("the band must lie between 0 and {} Hz", 0.5 * fs));
    }
    let values: Vec<f64> = known.iter().map(|(c, _)| value(c)).collect::<Result<_, String>>()?;
    let names: Vec<String> = known.iter().map(|(c, _)| c.name.clone()).collect();
    let places: Vec<montage::Point> = known.iter().map(|k| k.1).collect();
    let (what, symbol) = match measure {
        "relative_power" => (format!("share of {} to {} Hz", super::fmt(lo), super::fmt(hi)), "%".to_string()),
        "amplitude" => ("amplitude".to_string(), unit.symbol().to_string()),
        "response" => (format!("{} s after '{label}'", super::fmt(at)), unit.symbol().to_string()),
        _ => (format!("power from {} to {} Hz", super::fmt(lo), super::fmt(hi)), super::squared(unit)),
    };
    let m = scalp(&names, &places, &values, &if symbol.is_empty() { what.clone() } else { format!("{what} ({symbol})") })?;
    let (top, low) = (
        (0..values.len()).max_by(|a, b| values[*a].total_cmp(&values[*b])).unwrap(),
        (0..values.len()).min_by(|a, b| values[*a].total_cmp(&values[*b])).unwrap(),
    );
    let mut out = matrix_output(input, m.clone());
    for (key, v, unit) in
        [("strongest_value", values[top], symbol.as_str()), ("weakest_value", values[low], symbol.as_str()), ("n_electrodes", names.len() as f64, "")]
    {
        out.scalars.insert(key.into(), Scalar::new(v, unit, format!("eeg.topography.out.{key}")));
    }
    out.text = Some(format!("Strongest at {}, weakest at {}.", names[top], names[low]));
    if names.len() < 16 {
        out.dynamic.alerts.push(alert(
            "EEG-007",
            format!("Only {} electrodes: most of the coloured area lies between them and is calculated, not measured.", names.len()),
            "Read the values at the electrodes; draw maps from 19 electrodes or more.",
        ));
    }
    head_chart(&what, &m).draw(&mut out);
    Ok(out)
}

fn run_rhythms(input: &RunInput, p: &Params) -> Result<StepOutput, String> {
    let ch = input.signal()?;
    let label = p.str_or("event_label", "");
    let events: Vec<f64> = event_times(input, label).into_iter().map(|t| t - ch.start_s).collect();
    if events.is_empty() {
        return Err("no events found: import markers, or name one in 'event_label'".into());
    }
    let before = p.f64_or("before_s", 0.8);
    let params = eeg_more::RhythmParams {
        before_s: before,
        after_s: p.f64_or("after_s", 1.2),
        rest: (-before, -p.f64_or("rest_until_s", 0.2)),
        low_hz: p.f64_or("low_hz", 4.0),
        high_hz: p.f64_or("high_hz", 40.0).min(0.45 * ch.fs),
        n_freqs: p.usize_or("n_freqs", 40),
        cycles: p.f64_or("cycles", 6.0),
    };
    let r = eeg_more::rhythms(&ch.data, ch.fs, &events, &params).map_err(|e| e.to_string())?;
    let make = |rows: &[Vec<f64>], label: &str| {
        let mut m = Matrix::from_rows(MatrixKind::Scalogram, rows.to_vec());
        (m.x, m.y) = (r.t_s.clone(), r.freqs_hz.clone());
        (m.x_label, m.y_label, m.value_label) = ("time from the event (s)".into(), "frequency (Hz)".into(), label.into());
        m.log_scale = true;
        m
    };
    let (power, phase) = (make(&r.ersp, "change of power (dB)"), make(&r.itc, "phase agreement"));
    let after: Vec<usize> = (0..r.t_s.len()).filter(|j| r.t_s[*j] >= 0.0).collect();
    let find = |rows: &[Vec<f64>], sign: f64| {
        (0..rows.len())
            .flat_map(|k| after.iter().map(move |j| (k, *j)))
            .max_by(|a, b| (sign * rows[a.0][a.1]).total_cmp(&(sign * rows[b.0][b.1])))
            .unwrap_or((0, 0))
    };
    let (up, down, together) = (find(&r.ersp, 1.0), find(&r.ersp, -1.0), find(&r.itc, 1.0));
    let mut m = BTreeMap::new();
    m.insert("largest_rise_db".into(), r.ersp[up.0][up.1]);
    m.insert("rise_at_hz".into(), r.freqs_hz[up.0]);
    m.insert("rise_at_ms".into(), 1000.0 * r.t_s[up.1]);
    m.insert("largest_fall_db".into(), r.ersp[down.0][down.1]);
    m.insert("fall_at_hz".into(), r.freqs_hz[down.0]);
    m.insert("fall_at_ms".into(), 1000.0 * r.t_s[down.1]);
    m.insert("largest_itc".into(), r.itc[together.0][together.1]);
    m.insert("itc_by_chance".into(), r.itc_limit);
    m.insert("n_trials".into(), r.n_trials as f64);
    let mut out = matrix_output(input, power.clone()).with_scalars("eeg.rhythms", "", &m);
    let most = power.data.iter().copied().filter(|v| v.is_finite()).fold(0.0f64, |a, v| a.max(v.abs()));
    Chart::new("Change of the power (dB)", "time from the event (s)", "frequency (Hz)")
        .panel(1, 2, 1)
        .over(&power)
        .colours("diverging")
        .colour_range(-most, most)
        .upright(0.0, "")
        .draw(&mut out);
    Chart::new("Agreement of the phase", "time from the event (s)", "frequency (Hz)")
        .panel(1, 2, 2)
        .over(&phase)
        .colours("viridis")
        .colour_range(0.0, 1.0)
        .upright(0.0, "")
        .draw(&mut out);
    out.extra = Some(Value::Matrix(phase));
    Ok(out)
}

fn run_components(input: &RunInput, p: &Params) -> Result<StepOutput, String> {
    let ch = input.signal()?;
    let windows = eeg_more::component_windows(p.str_or("windows", "N1 0.08-0.15 -, P2 0.15-0.25 +, P3 0.25-0.50 +")).map_err(|e| e.to_string())?;
    if ch.start_s >= 0.0 {
        return Err("needs an averaged response with some time before the event: connect the step 'Event-related potential'".into());
    }
    let found = eeg_more::components(&ch.data, ch.fs, ch.start_s, &windows).map_err(|e| e.to_string())?;
    let mut out = scalars_output(input, "eeg.components", "", &BTreeMap::new());
    let unit = ch.unit.symbol();
    for c in &found {
        let name: String = c.name.to_lowercase().chars().filter(|c| c.is_alphanumeric()).collect();
        for (what, v, unit) in
            [("peak", c.peak, unit), ("peak_ms", 1000.0 * c.peak_s, "ms"), ("mean", c.mean, unit), ("half_area_ms", 1000.0 * c.half_area_s, "ms")]
        {
            out.scalars.insert(format!("{name}_{what}"), Scalar::new(v, unit, format!("eeg.components.out.{what}")));
        }
    }
    out.value = Value::Scalars(out.scalars.clone());
    let t: Vec<f64> = (0..ch.len()).map(|i| 1000.0 * ch.time_of(i)).collect();
    let mut chart = Chart::new(&ch.name, "time from the event (ms)", unit)
        .coloured("", &t, &ch.data, palette_color("matlab", 0), 2.2)
        .upright(0.0, "")
        .across(0.0, "");
    for (k, c) in found.iter().enumerate() {
        let color = palette_color("matlab", k + 1);
        let inside: Vec<usize> = (0..t.len()).filter(|i| (1000.0 * c.from_s..=1000.0 * c.to_s).contains(&t[*i])).collect();
        let (x, y): (Vec<f64>, Vec<f64>) = inside.iter().map(|i| (t[*i], ch.data[*i])).unzip();
        chart = chart.band("", &x, &vec![0.0; y.len()], &y, color).points(&c.name, &[1000.0 * c.peak_s], &[c.peak], color, 8.0);
    }
    chart.draw(&mut out);
    Ok(out)
}

fn run_suppression(input: &RunInput, p: &Params) -> Result<StepOutput, String> {
    let ch = input.signal()?;
    let window = p.f64_or("window_s", 60.0);
    // the limit is written in microvolts, whatever the unit of the signal
    let limit = fiduwave_signal_model::Unit::Microvolt.conversion_factor(ch.unit).unwrap_or(1.0) * p.f64_or("limit_uv", 5.0);
    let (flat, ratio) = eeg_more::suppression(&ch.data, ch.fs, limit, p.f64_or("min_s", 0.5), window).map_err(|e| e.to_string())?;
    let total: f64 = flat.iter().map(|(a, b)| b - a).sum();
    let mut c = Channel::new("suppression ratio".to_string(), ch.signal_type, fiduwave_signal_model::Unit::Percent, 1.0 / window, ratio.clone());
    c.start_s = ch.start_s;
    let mut out = new_signal(input, c);
    let long = ch.duration_s();
    for (key, v, unit) in [
        ("suppression_ratio_pct", 100.0 * total / long, "%"),
        ("highest_ratio_pct", stats::max(&ratio), "%"),
        ("bursts_per_min", flat.len() as f64 / (long / 60.0), "per minute"),
        ("longest_flat_s", flat.iter().map(|(a, b)| b - a).fold(0.0, f64::max), "s"),
        ("n_flat", flat.len() as f64, ""),
    ] {
        out.scalars.insert(key.into(), Scalar::new(v, unit, format!("eeg.suppression.out.{key}")));
    }
    out.events = flat
        .iter()
        .map(|(a, b)| Event {
            time_s: ch.start_s + a,
            label: "flat".into(),
            duration_s: Some(b - a),
            channel: None,
            source: EventSource::Detector("eeg.suppression".into()),
        })
        .collect();
    let t: Vec<f64> = (0..ratio.len()).map(|k| (ch.start_s + (k as f64 + 0.5) * window) / 60.0).collect();
    Chart::new("Share of flat EEG", "time (min)", "%").bars("", &t, &ratio, window / 60.0).y_range(0.0, 100.0).draw(&mut out);
    Ok(out)
}

fn run_imagery(input: &RunInput, p: &Params) -> Result<StepOutput, String> {
    let channels = cap(input)?;
    let fs = channels[0].fs;
    let (a, b) = (p.str_or("class_a", "left").to_lowercase(), p.str_or("class_b", "right").to_lowercase());
    if a.is_empty() || b.is_empty() {
        return Err("name the markers of both kinds of trials in 'class_a' and 'class_b'".into());
    }
    let (lo, hi) = (p.f64_or("low_hz", 8.0), p.f64_or("high_hz", 30.0));
    let sos = butter(4, FilterKind::Bandpass, &[lo, hi.min(0.45 * fs)], fs).map_err(|e| e.to_string())?;
    let clean: Vec<Vec<f64>> = channels.iter().map(|c| sosfiltfilt(&sos, &c.data)).collect::<Result<_, _>>().map_err(|e| e.to_string())?;
    let (from, to) = (p.f64_or("from_s", 0.5), p.f64_or("to_s", 3.5));
    if to <= from {
        return Err("'to_s' must be later than 'from_s'".into());
    }
    let (mut trials, mut kinds) = (Vec::new(), Vec::new());
    let mut marks: Vec<(f64, bool)> = input
        .events
        .iter()
        .filter_map(|e| {
            let l = e.label.to_lowercase();
            if l.contains(&a) {
                Some((e.time_s, true))
            } else if l.contains(&b) {
                Some((e.time_s, false))
            } else {
                None
            }
        })
        .collect();
    marks.sort_by(|x, y| x.0.total_cmp(&y.0));
    for (t, kind) in marks {
        let start = (t - channels[0].start_s + from) * fs;
        let end = start + (to - from) * fs;
        if start >= 0.0 && (end as usize) <= clean[0].len() {
            trials.push(clean.iter().map(|c| c[start as usize..end as usize].to_vec()).collect::<Vec<_>>());
            kinds.push(kind);
        }
    }
    if trials.is_empty() {
        return Err(format!("no trials: no event holds '{a}' or '{b}' with enough signal behind it"));
    }
    let r = eeg_more::common_patterns(&trials, &kinds, p.usize_or("pairs", 2), p.usize_or("folds", 5)).map_err(|e| e.to_string())?;
    let names: Vec<String> = channels.iter().map(|c| c.name.clone()).collect();
    let mut m = Matrix::from_rows(MatrixKind::Features, r.patterns.clone());
    m.row_labels = (0..r.patterns.len())
        .map(|k| if k < r.patterns.len() / 2 { format!("{a} {}", k + 1) } else { format!("{b} {}", r.patterns.len() - k) })
        .collect();
    m.col_labels = names.clone();
    m.value_label = "weight at the electrode".into();
    let mut out = matrix_output(input, m);
    for (key, v, unit) in
        [("accuracy_pct", r.accuracy_pct, "%"), ("chance_pct", r.chance_pct, "%"), ("n_trials_a", r.n_a as f64, ""), ("n_trials_b", r.n_b as f64, "")]
    {
        out.scalars.insert(key.into(), Scalar::new(v, unit, format!("bci.motor_imagery.out.{key}")));
    }
    if r.accuracy_pct <= r.chance_pct {
        out.dynamic.alerts.push(alert(
            "EEG-010",
            format!(
                "{:.0}% right answers are not better than guessing, which reaches {:.0}% in one of twenty cases with so few trials.",
                r.accuracy_pct, r.chance_pct
            ),
            "Record more trials, look for artifacts, or try another band and time window.",
        ));
    }
    let last = r.patterns.len() - 1;
    let places: Option<Vec<montage::Point>> = names.iter().map(|n| montage::electrode(n).and_then(|n| montage::position_of(&n))).collect();
    let panels = if places.is_some() { 3 } else { 1 };
    if let Some(places) = &places {
        for (k, row, title) in [(1, 0, &a), (2, last, &b)] {
            // the sign of a pattern means nothing: the strongest place shall be positive
            let top = r.patterns[row].iter().copied().max_by(|x, y| x.abs().total_cmp(&y.abs())).unwrap_or(1.0);
            let values: Vec<f64> = r.patterns[row].iter().map(|v| v / top).collect();
            if let Ok(m) = scalp(&names, places, &values, "") {
                head_chart(&format!("Strong during '{title}'"), &m).panel(1, panels, k).draw(&mut out);
            }
        }
    }
    let mut cloud =
        Chart::new("Every trial", &format!("log power, pattern of '{a}'"), &format!("log power, pattern of '{b}'")).panel(1, panels, panels);
    for (k, name) in [(true, &a), (false, &b)] {
        let own: Vec<&Vec<f64>> = r.features.iter().zip(&kinds).filter(|(_, c)| **c == k).map(|(f, _)| f).collect();
        cloud = cloud.points(
            name,
            &own.iter().map(|f| f[0]).collect::<Vec<_>>(),
            &own.iter().map(|f| f[last]).collect::<Vec<_>>(),
            palette_color("matlab", usize::from(!k)),
            5.0,
        );
    }
    cloud.draw(&mut out);
    out.text = Some(format!("Right answers for trials that neither the filters nor the classifier had seen ({} rounds).", p.usize_or("folds", 5)));
    Ok(out)
}

fn run_flicker(input: &RunInput, p: &Params) -> Result<StepOutput, String> {
    let channels = cap(input)?;
    let fs = channels[0].fs;
    let candidates = number_list(p, "frequencies");
    if candidates.len() < 2 {
        return Err("write at least two frequencies, such as 8, 10, 12, 15".into());
    }
    // the back of the head sees the flicker; without known names all channels are used
    let back: Vec<&Channel> = channels
        .iter()
        .filter(|c| {
            montage::electrode(&c.name).is_some_and(|n| ["o1", "o2", "oz", "po3", "po4", "poz", "po7", "po8", "pz", "p3", "p4"].contains(&n.as_str()))
        })
        .collect();
    let used: Vec<&Channel> = if back.len() >= 2 { back } else { channels.iter().collect() };
    let label = p.str_or("event_label", "Hz");
    let (from, long) = (p.f64_or("from_s", 0.3), p.f64_or("window_s", 4.0));
    let wanted = label.to_lowercase();
    let trials: Vec<(f64, String)> = input
        .events
        .iter()
        .filter(|e| wanted.is_empty() || e.label.to_lowercase().contains(&wanted))
        .map(|e| (e.time_s - channels[0].start_s, e.label.clone()))
        .collect();
    let mut rows = Vec::new();
    let mut names = Vec::new();
    let (mut right, mut known) = (0, 0);
    for (t, name) in &trials {
        let (a, b) = (((t + from) * fs).max(0.0) as usize, ((t + from + long) * fs) as usize);
        if b > channels[0].len() || b < a + 16 {
            continue;
        }
        let parts: Vec<&[f64]> = used.iter().map(|c| &c.data[a..b]).collect();
        let r = eeg_more::flicker(&parts, fs, &candidates, p.usize_or("harmonics", 2)).map_err(|e| e.to_string())?;
        let best = (0..r.len()).filter(|k| r[*k].is_finite()).max_by(|x, y| r[*x].total_cmp(&r[*y])).unwrap_or(0);
        // a marker such as "12 Hz" says what the person looked at
        if let Some(truth) = name.split_whitespace().find_map(|w| w.parse::<f64>().ok()) {
            known += 1;
            right += usize::from((candidates[best] - truth).abs() < 0.26);
        }
        names.push(format!("{name}, {} s", super::fmt(*t)));
        rows.push(r);
    }
    if rows.is_empty() {
        return Err(format!("no trials: no event holds '{label}' with {} s of signal behind it", super::fmt(from + long)));
    }
    let best: Vec<f64> = rows.iter().map(|r| r.iter().copied().filter(|v| v.is_finite()).fold(0.0, f64::max)).collect();
    let mut m = Matrix::from_rows(MatrixKind::Table, rows);
    m.row_labels = names;
    m.col_labels = candidates.iter().map(|f| format!("{} Hz", super::fmt(*f))).collect();
    m.value_label = "correlation".into();
    let mut out = matrix_output(input, m);
    let accuracy = if known > 0 { 100.0 * right as f64 / known as f64 } else { f64::NAN };
    for (key, v, unit) in [
        ("accuracy_pct", accuracy, "%"),
        ("mean_correlation", stats::mean(&best), ""),
        ("n_trials", best.len() as f64, ""),
        ("n_electrodes", used.len() as f64, ""),
    ] {
        out.scalars.insert(key.into(), Scalar::new(v, unit, format!("bci.flicker.out.{key}")));
    }
    out.text = Some(format!(
        "Used the electrodes {}. {}",
        used.iter().map(|c| c.name.as_str()).collect::<Vec<_>>().join(", "),
        if known > 0 {
            format!("{right} of {known} trials were recognised as their marker says.")
        } else {
            "The markers do not name a frequency, so there is no share of right answers.".into()
        }
    ));
    Ok(out)
}

pub fn blocks() -> Vec<BlockDef> {
    let numbers = |f: &SignalFacts, _: &Params| SignalFacts { kind: DataKind::Scalars, ..f.clone() };
    let map = |f: &SignalFacts, _: &Params| SignalFacts { kind: DataKind::Matrix, ..f.clone() };
    let share = |f: &SignalFacts, p: &Params| SignalFacts {
        kind: DataKind::Samples,
        signal_type: SignalType::Eeg,
        unit: fiduwave_signal_model::Unit::Percent,
        fs: 1.0 / p.f64_or("window_s", 60.0).max(1e-9),
        ..f.clone()
    };
    vec![
        simple_with_facts(
            "eeg.topography",
            "Map of the scalp",
            Category::Eeg,
            "Perrin et al. 1989",
            DataKind::Any,
            DataKind::Matrix,
            vec![
                ParamDef::choice("measure", "band_power", &["relative_power"], &["band_power", "relative_power", "amplitude", "response"]),
                ParamDef::num("low_hz", 8.0, &[], 0.1, 500.0),
                ParamDef::num("high_hz", 13.0, &[12.0], 0.2, 500.0),
                ParamDef::text("event_label", ""),
                ParamDef::num("time_s", 0.3, &[], -5.0, 60.0),
                ParamDef::num("width_s", 0.05, &[0.02, 0.1], 0.001, 5.0),
            ],
            vec!["strongest_value", "weakest_value", "n_electrodes"],
            vec!["EEG-007"],
            map,
            run_topography,
        ),
        simple_with_facts(
            "eeg.rhythms",
            "Rhythms after an event (ERSP, ITC)",
            Category::Eeg,
            "Makeig 1993; Tallon-Baudry et al. 1996",
            DataKind::Samples,
            DataKind::Matrix,
            vec![
                ParamDef::text("event_label", ""),
                ParamDef::num("before_s", 0.8, &[0.5], 0.1, 60.0),
                ParamDef::num("after_s", 1.2, &[], 0.1, 60.0),
                ParamDef::num("rest_until_s", 0.2, &[0.1], 0.0, 60.0),
                ParamDef::num("low_hz", 4.0, &[], 0.2, 500.0),
                ParamDef::num("high_hz", 40.0, &[], 1.0, 2000.0),
                ParamDef::int("n_freqs", 40, &[], 2, 200).advanced(),
                ParamDef::num("cycles", 6.0, &[4.0, 8.0], 1.0, 50.0),
            ],
            vec![
                "largest_rise_db",
                "rise_at_hz",
                "rise_at_ms",
                "largest_fall_db",
                "fall_at_hz",
                "fall_at_ms",
                "largest_itc",
                "itc_by_chance",
                "n_trials",
            ],
            vec!["EEG-008"],
            map,
            run_rhythms,
        ),
        simple_with_facts(
            "eeg.components",
            "Peaks of a response (N1, P3 ...)",
            Category::Eeg,
            "Luck 2014, An Introduction to the Event-Related Potential Technique",
            DataKind::Samples,
            DataKind::Scalars,
            vec![ParamDef::text("windows", "N1 0.08-0.15 -, P2 0.15-0.25 +, P3 0.25-0.50 +")],
            vec!["peak", "peak_ms", "mean", "half_area_ms"],
            vec!["EEG-009"],
            numbers,
            run_components,
        ),
        simple_with_facts(
            "eeg.suppression",
            "Burst suppression",
            Category::Eeg,
            "Rampil 1998",
            DataKind::Samples,
            DataKind::Samples,
            vec![
                ParamDef::num("limit_uv", 5.0, &[3.0, 10.0], 0.1, 1000.0),
                ParamDef::num("min_s", 0.5, &[0.3], 0.05, 30.0),
                ParamDef::num("window_s", 60.0, &[30.0], 1.0, 3600.0),
            ],
            vec!["suppression_ratio_pct", "highest_ratio_pct", "bursts_per_min", "longest_flat_s", "n_flat"],
            vec![],
            share,
            run_suppression,
        ),
        simple_with_facts(
            "bci.motor_imagery",
            "Imagined movement (CSP)",
            Category::Eeg,
            "Ramoser, Müller-Gerking & Pfurtscheller 2000",
            DataKind::Any,
            DataKind::Matrix,
            vec![
                ParamDef::text("class_a", "left"),
                ParamDef::text("class_b", "right"),
                ParamDef::num("low_hz", 8.0, &[], 0.5, 200.0),
                ParamDef::num("high_hz", 30.0, &[13.0], 1.0, 400.0),
                ParamDef::num("from_s", 0.5, &[1.0], -10.0, 60.0),
                ParamDef::num("to_s", 3.5, &[3.0], 0.1, 60.0),
                ParamDef::int("pairs", 2, &[1, 3], 1, 10),
                ParamDef::int("folds", 5, &[], 2, 20),
            ],
            vec!["accuracy_pct", "chance_pct", "n_trials_a", "n_trials_b"],
            vec!["EEG-010"],
            map,
            run_imagery,
        ),
        simple_with_facts(
            "bci.flicker",
            "Flicker recognition (SSVEP, CCA)",
            Category::Eeg,
            "Lin et al. 2006",
            DataKind::Any,
            DataKind::Matrix,
            vec![
                ParamDef::text("frequencies", "8, 10, 12, 15"),
                ParamDef::text("event_label", "Hz"),
                ParamDef::num("from_s", 0.3, &[], 0.0, 60.0),
                ParamDef::num("window_s", 4.0, &[2.0, 3.0], 0.2, 120.0),
                ParamDef::int("harmonics", 2, &[1, 3], 1, 8),
            ],
            vec!["accuracy_pct", "mean_correlation", "n_trials", "n_electrodes"],
            vec![],
            map,
            run_flicker,
        ),
    ]
}
