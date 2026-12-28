//! Nerve cells: spike detection, sorting, trains and responses, and fast oscillations of electrodes
//! inside the brain.

use super::charts::Chart;
use super::{alert, event_times, matrix_output, scalars_output, simple_with_facts};
use crate::value::palette_color;
use crate::{BlockDef, Category, Matrix, MatrixKind, ParamDef, RunInput, Scalar, StepOutput, Value};
use fiduwave_biosignal::spikes::{self, RippleParams, Side};
use fiduwave_dsp::stats;
use fiduwave_signal_model::{Channel, DataKind, Event, EventSource, Params, ParamsExt, SignalFacts, Unit};
use std::collections::BTreeMap;

/// More single shapes than this make a grey area, not a picture.
const SHAPES: usize = 120;

fn band(p: &Params) -> Option<(f64, f64)> {
    let (lo, hi) = (p.f64_or("low_hz", 300.0), p.f64_or("high_hz", 3000.0));
    (lo > 0.0 && hi > lo).then_some((lo, hi))
}

/// Many curves over one axis as a single series: a gap after each of them.
fn bundle(x: &[f64], curves: &[&Vec<f64>]) -> (Vec<f64>, Vec<f64>) {
    curves.iter().flat_map(|c| x.iter().copied().zip(c.iter().copied()).chain([(f64::NAN, f64::NAN)])).unzip()
}

fn run_detect(input: &RunInput, p: &Params) -> Result<StepOutput, String> {
    let ch = input.signal()?;
    let s = spikes::detect(
        &ch.data,
        ch.fs,
        band(p),
        p.f64_or("threshold_sd", 4.5),
        Side::parse(p.str_or("side", "negative")),
        p.f64_or("dead_time_ms", 1.0) / 1000.0,
    )
    .map_err(|e| e.to_string())?;
    let heights: Vec<f64> = s.peaks.iter().map(|i| s.filtered[*i].abs()).collect();
    let mut m = BTreeMap::new();
    m.insert("n_spikes".into(), s.peaks.len() as f64);
    m.insert("rate_hz".into(), s.peaks.len() as f64 / ch.duration_s());
    m.insert("noise_level".into(), s.noise);
    m.insert("threshold_level".into(), s.threshold);
    m.insert("mean_amplitude".into(), stats::mean(&heights));
    m.insert("snr".into(), stats::mean(&heights) / s.noise);
    let mut facts = input.facts.clone();
    facts.kind = DataKind::Peaks;
    let mut out = StepOutput::new(Value::Peaks { idx: s.peaks.clone(), fs: ch.fs, t_s: s.peaks.iter().map(|i| ch.time_of(*i)).collect() }, facts)
        .with_scalars("spikes.detect", "", &m)
        .with_unit(ch.unit.symbol(), |k| ["noise_level", "threshold_level", "mean_amplitude"].contains(&k));
    let (before, after) = ((0.001 * ch.fs) as usize, (0.002 * ch.fs) as usize);
    let (_, waves) = spikes::waveforms(&s.filtered, &s.peaks, before, after);
    if !waves.is_empty() {
        let t: Vec<f64> = (0..=before + after).map(|i| 1000.0 * (i as f64 - before as f64) / ch.fs).collect();
        let some: Vec<&Vec<f64>> = waves.iter().step_by(waves.len().div_ceil(SHAPES)).collect();
        let (x, y) = bundle(&t, &some);
        let mean: Vec<f64> = (0..t.len()).map(|i| stats::mean(&waves.iter().map(|w| w[i]).collect::<Vec<_>>())).collect();
        Chart::new("Every spike and their mean", "time from the peak (ms)", ch.unit.symbol())
            .coloured("single spikes", &x, &y, [140, 148, 163], 0.7)
            .coloured("mean", &t, &mean, palette_color("matlab", 1), 2.4)
            .draw(&mut out);
    }
    let mut filtered = ch.clone();
    filtered.data = s.filtered;
    out.extra = Some(Value::Signal(filtered));
    Ok(out)
}

fn run_sort(input: &RunInput, p: &Params) -> Result<StepOutput, String> {
    let (peaks, fs) = input.value.as_peaks().ok_or_else(|| format!("needs detected spikes, got {}", input.value.summary()))?;
    let src = input.source_signal.ok_or("the signal behind the spikes is missing")?;
    // the shapes come from the same band as the detection
    let calm = spikes::detect(&src.data, fs, band(p), 1e9, Side::Both, 0.001).map_err(|e| e.to_string())?.filtered;
    let (before, after) = ((p.f64_or("before_ms", 0.5) / 1000.0 * fs) as usize, (p.f64_or("after_ms", 1.2) / 1000.0 * fs) as usize);
    let (which, waves) = spikes::waveforms(&calm, peaks, before.max(2), after.max(4));
    let units = spikes::sort(&waves, p.usize_or("units", 0), p.usize_or("features", 3), p.usize_or("seed", 1) as u64).map_err(|e| e.to_string())?;
    let t: Vec<f64> = (0..waves[0].len()).map(|i| 1000.0 * (i as f64 - before.max(2) as f64) / fs).collect();
    let mut m = Matrix::from_rows(MatrixKind::Features, units.mean.clone());
    m.x = t.clone();
    m.x_label = "time from the peak (ms)".into();
    m.y_label = "unit".into();
    m.row_labels = (1..=units.count).map(|k| format!("unit {k}")).collect();
    m.value_label = src.unit.symbol().into();
    let mut out = matrix_output(input, m);
    let mut put = |key: String, v: f64, unit: &str| {
        let general: String = key.split('_').filter(|part| part.parse::<u32>().is_err()).collect::<Vec<_>>().join("_");
        out.scalars.insert(key, Scalar::new(v, unit, format!("spikes.sort.out.{general}")));
    };
    put("n_units".into(), units.count as f64, "");
    put("separation".into(), units.separation, "");
    let mut alerts = Vec::new();
    let mut events = Vec::new();
    for k in 0..units.count {
        let times: Vec<f64> = which.iter().zip(&units.labels).filter(|(_, l)| **l == k).map(|(i, _)| src.time_of(peaks[*i])).collect();
        let early = 100.0 * times.windows(2).filter(|w| w[1] - w[0] < 0.002).count() as f64 / (times.len().max(2) - 1) as f64;
        put(format!("unit_{}_spikes", k + 1), times.len() as f64, "");
        put(format!("unit_{}_rate_hz", k + 1), times.len() as f64 / src.duration_s(), "Hz");
        put(format!("unit_{}_too_soon_pct", k + 1), early, "%");
        if early > 1.0 && times.len() >= 30 {
            alerts.push(alert(
                "SPK-002",
                format!("{early:.1}% of the intervals of unit {} are shorter than 2 ms, but a nerve cell needs that time to recover.", k + 1),
                "Ask for more units, or describe this one as several cells.",
            ));
        }
        events.extend(times.iter().map(|t| Event {
            time_s: *t,
            label: format!("unit {}", k + 1),
            duration_s: None,
            channel: None,
            source: EventSource::Detector("spikes.sort".into()),
        }));
    }
    events.sort_by(|a, b| a.time_s.total_cmp(&b.time_s));
    out.events = events;
    out.dynamic.alerts = alerts;
    let mut shapes = Chart::new("Mean shape of every unit", "time from the peak (ms)", src.unit.symbol()).panel(1, 2, 1);
    let mut cloud = Chart::new("Every spike by its shape", "first component", "second component").panel(1, 2, 2);
    for k in 0..units.count {
        let color = palette_color("matlab", k);
        let (low, high): (Vec<f64>, Vec<f64>) = units.mean[k].iter().zip(&units.sd[k]).map(|(m, s)| (m - s, m + s)).unzip();
        shapes = shapes.band("", &t, &low, &high, color).coloured(&format!("unit {}", k + 1), &t, &units.mean[k], color, 2.2);
        let own: Vec<&Vec<f64>> = units.features.iter().zip(&units.labels).filter(|(_, l)| **l == k).map(|(f, _)| f).collect();
        cloud = cloud.points(
            &format!("unit {}", k + 1),
            &own.iter().map(|f| f[0]).collect::<Vec<_>>(),
            &own.iter().map(|f| f[1]).collect::<Vec<_>>(),
            color,
            3.0,
        );
    }
    shapes.draw(&mut out);
    cloud.draw(&mut out);
    Ok(out)
}

/// The spikes of the input, or those of one unit when a label is given.
fn chosen(input: &RunInput, p: &Params) -> Result<Vec<f64>, String> {
    let unit = p.str_or("unit", "");
    let mut t = if unit.is_empty() {
        match input.value {
            Value::Peaks { t_s, .. } => t_s.clone(),
            other => return Err(format!("needs spikes, got {}", other.summary())),
        }
    } else {
        event_times(input, unit)
    };
    if t.is_empty() {
        return Err(format!("there are no spikes{}", if unit.is_empty() { String::new() } else { format!(" with the label '{unit}'") }));
    }
    t.sort_by(|a, b| a.total_cmp(b));
    Ok(t)
}

fn run_train(input: &RunInput, p: &Params) -> Result<StepOutput, String> {
    let t = chosen(input, p)?;
    if t.len() < 3 {
        return Err("a train needs at least three spikes".into());
    }
    let long = input.source_signal.map_or(t[t.len() - 1], |s| s.duration_s());
    let refractory = p.f64_or("refractory_ms", 2.0);
    let m = spikes::train(&t, long, refractory, p.f64_or("burst_ms", 10.0), p.f64_or("window_s", 1.0));
    let early = m["refractory_violations_pct"];
    let mut out = scalars_output(input, "spikes.train", "", &m);
    if early > 1.0 && t.len() >= 30 {
        out.dynamic.alerts.push(alert(
            "SPK-002",
            format!("{early:.1}% of the intervals are shorter than {refractory} ms, but a nerve cell needs that time to recover."),
            "Sort the spikes first and choose one unit here.",
        ));
    }
    let gaps: Vec<f64> = t.windows(2).map(|w| 1000.0 * (w[1] - w[0])).collect();
    let most = (3.0 * stats::median(&gaps)).clamp(20.0, 2000.0);
    let (edges, counts) = stats::histogram(&gaps, 60, Some((0.0, most)));
    let middles: Vec<f64> = edges.windows(2).map(|w| 0.5 * (w[0] + w[1])).collect();
    Chart::new("Time between spikes", "interval (ms)", "count")
        .panel(1, 2, 1)
        .bars("", &middles, &counts.iter().map(|c| *c as f64).collect::<Vec<_>>(), most / 60.0)
        .upright(refractory, "recovery time")
        .draw(&mut out);
    let (lags, rate) = spikes::autocorrelogram(&t, 1.0, 50.0);
    Chart::new("Spikes after a spike", "time from a spike (ms)", "rate (Hz)").panel(1, 2, 2).bars("", &lags, &rate, 1.0).draw(&mut out);
    Ok(out)
}

fn run_psth(input: &RunInput, p: &Params) -> Result<StepOutput, String> {
    let t = chosen(input, p)?;
    let events = event_times(input, p.str_or("event_label", ""));
    if events.is_empty() {
        return Err("no events found: name the marker of the stimulus in 'event_label'".into());
    }
    let (before, after) = (p.f64_or("before_s", 0.3), p.f64_or("after_s", 0.5));
    let r = spikes::psth(&t, &events, before, after, p.f64_or("bin_ms", 10.0) / 1000.0);
    let mut m = BTreeMap::new();
    m.insert("n_trials".into(), r.trials.len() as f64);
    m.insert("rate_before_hz".into(), r.before_hz);
    m.insert("peak_rate_hz".into(), r.peak_hz);
    m.insert("peak_time_ms".into(), 1000.0 * r.peak_s);
    m.insert("latency_ms".into(), r.latency_s.map_or(f64::NAN, |s| 1000.0 * s));
    let mut out = scalars_output(input, "spikes.psth", "", &m);
    if r.latency_s.is_none() {
        out.text = Some(
            "The rate after the event never rises above its usual level by three standard deviations for two bins in a row, so there is no latency."
                .into(),
        );
    }
    let (x, y): (Vec<f64>, Vec<f64>) = r.trials.iter().enumerate().flat_map(|(k, s)| s.iter().map(move |t| (*t, (k + 1) as f64))).unzip();
    let step = r.centre_s.get(1).map_or(0.01, |c| c - r.centre_s[0]);
    let mut raster = Chart::new("Every trial", "", "trial").panel(2, 1, 1).trace("", &x, &y).upright(0.0, "").x_range(-before, after);
    let mut rate = Chart::new("Mean rate", "time from the event (s)", "rate (Hz)")
        .panel(2, 1, 2)
        .bars("", &r.centre_s, &r.rate_hz, step)
        .across(r.before_hz, "before")
        .upright(0.0, "")
        .x_range(-before, after);
    if let Some(l) = r.latency_s {
        raster = raster.upright(l, "");
        rate = rate.upright(l, "answer");
    }
    raster.draw(&mut out);
    rate.draw(&mut out);
    Ok(out)
}

fn run_ripples(input: &RunInput, p: &Params) -> Result<StepOutput, String> {
    let ch = input.signal()?;
    let params = RippleParams {
        low_hz: p.f64_or("low_hz", 80.0),
        high_hz: p.f64_or("high_hz", 500.0),
        k_sd: p.f64_or("threshold_sd", 5.0),
        min_ms: p.f64_or("min_ms", 6.0),
        join_ms: p.f64_or("join_ms", 10.0),
        min_peaks: p.usize_or("min_peaks", 6),
    };
    let (found, filtered) = spikes::ripples(&ch.data, ch.fs, &params).map_err(|e| e.to_string())?;
    let mean = |f: &dyn Fn(&spikes::Ripple) -> f64| stats::mean(&found.iter().map(f).filter(|v| v.is_finite()).collect::<Vec<_>>());
    let mut m = BTreeMap::new();
    m.insert("n_events".into(), found.len() as f64);
    m.insert("events_per_min".into(), found.len() as f64 / (ch.duration_s() / 60.0));
    m.insert("mean_frequency_hz".into(), mean(&|r| r.frequency_hz));
    m.insert("mean_duration_ms".into(), mean(&|r| 1000.0 * (r.end_s - r.start_s)));
    m.insert("mean_strength".into(), mean(&|r| r.strength));
    // the strongest wave of every event stands for it
    let tops: Vec<usize> = found
        .iter()
        .map(|r| ((r.start_s * ch.fs) as usize, ((r.end_s * ch.fs) as usize).min(filtered.len())))
        .map(|(a, b)| (a..b).fold(a, |best, i| if filtered[i] > filtered[best] { i } else { best }))
        .collect();
    let mut facts = input.facts.clone();
    facts.kind = DataKind::Peaks;
    let mut out = StepOutput::new(Value::Peaks { idx: tops.clone(), fs: ch.fs, t_s: tops.iter().map(|i| ch.time_of(*i)).collect() }, facts)
        .with_scalars("ieeg.ripples", "", &m)
        .with_unit(ch.unit.symbol(), |k| k == "mean_strength");
    out.events = found
        .iter()
        .map(|r| Event {
            time_s: ch.start_s + r.start_s,
            label: "fast oscillation".into(),
            duration_s: Some(r.end_s - r.start_s),
            channel: None,
            source: EventSource::Detector("ieeg.ripples".into()),
        })
        .collect();
    let room = (0.06 * ch.fs) as usize;
    let (_, raw) = spikes::waveforms(&ch.data, &tops, room, room);
    let (_, fast) = spikes::waveforms(&filtered, &tops, room, room);
    if !raw.is_empty() {
        let t: Vec<f64> = (0..=2 * room).map(|i| 1000.0 * (i as f64 - room as f64) / ch.fs).collect();
        let average = |w: &[Vec<f64>]| -> Vec<f64> { (0..t.len()).map(|i| stats::mean(&w.iter().map(|v| v[i]).collect::<Vec<_>>())).collect() };
        Chart::new("Mean of the raw signal", "", ch.unit.symbol()).panel(2, 1, 1).line("", &t, &average(&raw)).draw(&mut out);
        Chart::new("Mean of the filtered signal", "time from the strongest wave (ms)", ch.unit.symbol())
            .panel(2, 1, 2)
            .line("", &t, &average(&fast))
            .draw(&mut out);
    }
    let mut c: Channel = ch.clone();
    c.data = filtered;
    out.extra = Some(Value::Signal(c));
    Ok(out)
}

fn peaks(f: &SignalFacts, _p: &Params) -> SignalFacts {
    SignalFacts { kind: DataKind::Peaks, ..f.clone() }
}

fn numbers(f: &SignalFacts, _p: &Params) -> SignalFacts {
    SignalFacts { kind: DataKind::Scalars, unit: Unit::Au, ..f.clone() }
}

fn shapes(f: &SignalFacts, _p: &Params) -> SignalFacts {
    SignalFacts { kind: DataKind::Matrix, ..f.clone() }
}

pub fn blocks() -> Vec<BlockDef> {
    let band = || [ParamDef::num("low_hz", 300.0, &[250.0, 500.0], 0.0, 20_000.0), ParamDef::num("high_hz", 3000.0, &[], 10.0, 50_000.0)];
    let [low, high] = band();
    let [low2, high2] = band();
    vec![
        simple_with_facts(
            "spikes.detect",
            "Spike detection",
            Category::Neurons,
            "Quiroga, Nadasdy & Ben-Shaul 2004",
            DataKind::Samples,
            DataKind::Peaks,
            vec![
                low,
                high,
                ParamDef::num("threshold_sd", 4.5, &[4.0, 5.0], 1.0, 50.0),
                ParamDef::choice("side", "negative", &[], &["negative", "positive", "both"]),
                ParamDef::num("dead_time_ms", 1.0, &[], 0.1, 50.0).advanced(),
            ],
            vec!["n_spikes", "rate_hz", "noise_level", "threshold_level", "mean_amplitude", "snr"],
            vec!["SPK-001"],
            peaks,
            run_detect,
        ),
        simple_with_facts(
            "spikes.sort",
            "Spike sorting into units",
            Category::Neurons,
            "Lewicki 1998; Quiroga 2012",
            DataKind::Peaks,
            DataKind::Matrix,
            vec![
                ParamDef::int("units", 0, &[], 0, 12),
                ParamDef::int("features", 3, &[2, 4], 2, 10),
                ParamDef::num("before_ms", 0.5, &[], 0.1, 5.0).advanced(),
                ParamDef::num("after_ms", 1.2, &[], 0.2, 10.0).advanced(),
                low2.advanced(),
                high2.advanced(),
                ParamDef::int("seed", 1, &[], 0, 1_000_000).advanced(),
            ],
            vec!["n_units", "separation", "unit_spikes", "unit_rate_hz", "unit_too_soon_pct"],
            vec!["SPK-002"],
            shapes,
            run_sort,
        ),
        simple_with_facts(
            "spikes.train",
            "Spike train statistics",
            Category::Neurons,
            "Holt et al. 1996; Shinomoto et al. 2003",
            DataKind::Peaks,
            DataKind::Scalars,
            vec![
                ParamDef::text("unit", ""),
                ParamDef::num("refractory_ms", 2.0, &[1.5, 3.0], 0.1, 50.0),
                ParamDef::num("burst_ms", 10.0, &[6.0, 15.0], 1.0, 500.0),
                ParamDef::num("window_s", 1.0, &[0.5, 2.0], 0.01, 600.0),
            ],
            vec![
                "rate_hz",
                "n_spikes",
                "isi_mean_ms",
                "isi_median_ms",
                "isi_cv",
                "isi_cv2",
                "local_variation",
                "fano_factor",
                "refractory_violations_pct",
                "n_bursts",
                "spikes_in_bursts_pct",
            ],
            vec!["SPK-002"],
            numbers,
            run_train,
        ),
        simple_with_facts(
            "spikes.psth",
            "Answer to an event (raster, PSTH)",
            Category::Neurons,
            "Gerstein & Kiang 1960",
            DataKind::Peaks,
            DataKind::Scalars,
            vec![
                ParamDef::text("event_label", ""),
                ParamDef::text("unit", ""),
                ParamDef::num("before_s", 0.3, &[], 0.01, 60.0),
                ParamDef::num("after_s", 0.5, &[], 0.01, 60.0),
                ParamDef::num("bin_ms", 10.0, &[5.0, 20.0], 0.1, 5000.0),
            ],
            vec!["peak_rate_hz", "latency_ms", "peak_time_ms", "rate_before_hz", "n_trials"],
            vec![],
            numbers,
            run_psth,
        ),
        simple_with_facts(
            "ieeg.ripples",
            "Fast oscillations (ripples, HFO)",
            Category::Neurons,
            "Staba et al. 2002",
            DataKind::Samples,
            DataKind::Peaks,
            vec![
                ParamDef::num("low_hz", 80.0, &[100.0], 20.0, 1000.0),
                ParamDef::num("high_hz", 500.0, &[250.0], 40.0, 5000.0),
                ParamDef::num("threshold_sd", 5.0, &[4.0, 6.0], 1.0, 50.0),
                ParamDef::num("min_ms", 6.0, &[], 1.0, 200.0).advanced(),
                ParamDef::num("join_ms", 10.0, &[], 0.0, 200.0).advanced(),
                ParamDef::int("min_peaks", 6, &[4, 8], 2, 50).advanced(),
            ],
            vec!["n_events", "events_per_min", "mean_frequency_hz", "mean_duration_ms", "mean_strength"],
            vec!["SPK-003", "SPK-004"],
            peaks,
            run_ripples,
        ),
    ]
}
