//! Quality and artifact blocks for any signal: a generic per-window quality index, artifact
//! events (clipping, flatline, jumps, saturation, mains level, off-body), a noise stress test
//! and a missing-data map.

use super::{simple, simple_with_facts};
use crate::{BlockDef, Category, ParamDef, RunInput, Scalar, StepOutput, Value};
use fiduwave_dsp::stats;
use fiduwave_signal_model::{DataKind, Event, EventSource, Params, ParamsExt, QualityLabel, QualityStrip, SignalFacts, SignalType};
use std::collections::BTreeMap;

fn run_quality_index(input: &RunInput, p: &Params) -> Result<StepOutput, String> {
    let ch = input.signal()?;
    let w = ((p.f64_or("window_s", 5.0) * ch.fs) as usize).max(8);
    let n_windows = ch.len() / w;
    if n_windows == 0 {
        return Err("signal shorter than one window".into());
    }
    let (good, fair) = (p.f64_or("good_threshold", 0.7), p.f64_or("fair_threshold", 0.4));
    let time_of = |i: usize| format!("{:.1} to {:.1} s", (i * w) as f64 / ch.fs, ((i + 1) * w) as f64 / ch.fs);
    let mut reasons: Vec<String> = Vec::new();
    let (scores, labels) = if ch.signal_type == SignalType::Ecg {
        // heartbeats say more about an ECG than any general number
        let strip = fiduwave_biosignal::ecg::quality_strip(
            &ch.data,
            ch.fs,
            &fiduwave_biosignal::ecg::SqiParams { window_s: w as f64 / ch.fs, good_threshold: good, fair_threshold: fair },
        );
        for (i, l) in strip.labels.iter().enumerate() {
            match l {
                QualityLabel::Missing => reasons.push(format!("{}: flat or missing", time_of(i))),
                QualityLabel::Poor | QualityLabel::Fair => {
                    reasons.push(format!("{}: the beats are hidden in noise or look unusual (score {:.2})", time_of(i), strip.scores[i]))
                }
                QualityLabel::Good => {}
            }
        }
        (strip.scores, strip.labels)
    } else {
        // every window is compared with the typical window of the same recording
        let finite: Vec<f64> = ch.data.iter().copied().filter(|v| v.is_finite()).collect();
        let global_max = finite.iter().map(|v| v.abs()).fold(0.0, f64::max).max(1e-12);
        let global_sd = stats::std(&finite, 0).max(1e-12);
        let measure = |seg: &[f64]| {
            let range = stats::percentile(seg, 99.5) - stats::percentile(seg, 0.5);
            let change = seg.windows(2).map(|v| (v[1] - v[0]).abs()).sum::<f64>() / seg.len() as f64;
            (range, change)
        };
        let windows: Vec<Option<(f64, f64)>> = (0..n_windows)
            .map(|i| &ch.data[i * w..(i + 1) * w])
            .map(|seg| (seg.iter().all(|v| v.is_finite()) && stats::std(seg, 0) >= 1e-6 * global_sd).then(|| measure(seg)))
            .collect();
        let typical = |f: fn(&(f64, f64)) -> f64| stats::median(&windows.iter().flatten().map(f).collect::<Vec<_>>()).max(1e-300);
        let (range, change) = (typical(|m| m.0), typical(|m| m.1));
        // muscles, speech and sweat come in bursts: there a loud window is no fault
        let bursts = matches!(
            ch.signal_type,
            SignalType::Emg
                | SignalType::Audio
                | SignalType::LungSound
                | SignalType::HeartSound
                | SignalType::Eda
                | SignalType::Accelerometer
                | SignalType::Gyroscope
                | SignalType::Unknown
        );
        let (from, over) = if bursts { (8.0, 12.0) } else { (1.8, 2.5) };
        let mut scores = Vec::with_capacity(n_windows);
        let mut labels = Vec::with_capacity(n_windows);
        for (i, m) in windows.iter().enumerate() {
            let seg = &ch.data[i * w..(i + 1) * w];
            let Some(m) = m else {
                let missing = seg.iter().any(|v| !v.is_finite());
                scores.push(0.0);
                labels.push(if missing { QualityLabel::Missing } else { QualityLabel::Poor });
                reasons.push(format!("{}: {}", time_of(i), if missing { "missing samples" } else { "flat" }));
                continue;
            };
            let mut score = 1.0f64;
            let mut why = Vec::new();
            let times = (m.0 / range).max(m.1 / change);
            if times > from {
                score *= (1.0 - (times - from) / over).max(0.0);
                why.push(format!("{times:.1} times as large or as restless as usual"));
            }
            if m.0 < 0.1 * range && !bursts {
                score *= 0.5;
                why.push("very weak, perhaps a loose sensor".into());
            }
            // samples that stay exactly at the largest value of the recording
            let stuck = seg.windows(2).filter(|v| v[0].abs() >= 0.999 * global_max && (v[1] - v[0]).abs() <= 1e-6 * global_max).count();
            if stuck as f64 > 0.005 * w as f64 {
                score *= 0.3;
                why.push("clipping".into());
            }
            scores.push(score);
            labels.push(if score >= good {
                QualityLabel::Good
            } else if score >= fair {
                QualityLabel::Fair
            } else {
                QualityLabel::Poor
            });
            if !why.is_empty() && score < good {
                reasons.push(format!("{}: {}", time_of(i), why.join(", ")));
            }
        }
        (scores, labels)
    };
    let strip = QualityStrip { window_s: w as f64 / ch.fs, scores, labels };
    let kept = strip.kept_percent();
    let mut facts = input.facts.clone();
    facts.kept_pct = Some(kept);
    let mut out = StepOutput::new(Value::Signal(ch.clone()), facts);
    out.quality = Some(strip.clone());
    out.dynamic.kept_pct = Some(kept);
    out.scalars.insert("kept_pct".into(), Scalar::new(kept, "%", "quality.index.out.kept_pct"));
    out.scalars.insert("n_windows".into(), Scalar::new(strip.labels.len() as f64, "", "quality.index.out.n_windows"));
    out.scalars.insert(
        "poor_windows".into(),
        Scalar::new(
            strip.labels.iter().filter(|l| matches!(l, QualityLabel::Poor | QualityLabel::Missing)).count() as f64,
            "",
            "quality.index.out.poor_windows",
        ),
    );
    out.extra = Some(Value::Quality(strip));
    Ok(out.with_text(if reasons.is_empty() { "no problems found".into() } else { reasons.join("\n") }))
}

fn run_artifacts(input: &RunInput, p: &Params) -> Result<StepOutput, String> {
    let ch = input.signal()?;
    let fs = ch.fs;
    let n = ch.len();
    let mut events = Vec::new();
    let global_max = ch.data.iter().map(|v| v.abs()).fold(0.0, f64::max).max(1e-12);
    let sd = stats::std(&ch.data, 0).max(1e-12);
    // flat runs. A signal in whole steps, such as an oxygen saturation in percent, stands still all the
    // time; only a run far longer than its usual ones is then an artifact
    let mut runs: Vec<f64> = vec![1.0];
    for k in 1..n {
        if (ch.data[k] - ch.data[k - 1]).abs() < 1e-9 * sd { *runs.last_mut().unwrap() += 1.0 } else { runs.push(1.0) }
    }
    let usual_run = 10 * (stats::median(&runs) as usize);
    let min_flat = ((p.f64_or("flat_min_s", 0.5) * fs) as usize).max(2).max(if usual_run > 10 { usual_run } else { 0 });
    let min_clip = if usual_run > 10 { usual_run } else { 3 };
    let mut i = 0;
    let mut counts: BTreeMap<&str, usize> = BTreeMap::new();
    while i + 1 < n {
        if (ch.data[i + 1] - ch.data[i]).abs() < 1e-9 * sd {
            let s = i;
            while i + 1 < n && (ch.data[i + 1] - ch.data[i]).abs() < 1e-9 * sd {
                i += 1;
            }
            if i - s >= min_flat {
                events.push(Event {
                    time_s: ch.time_of(s),
                    label: "artifact: flatline".into(),
                    duration_s: Some((i - s) as f64 / fs),
                    channel: None,
                    source: EventSource::Detector("quality.artifacts".into()),
                });
                *counts.entry("flatline").or_default() += 1;
            }
        }
        i += 1;
    }
    // clipping: at least 3 samples in a row that stay at the extreme without changing
    let clip_level = p.f64_or("clip_fraction", 0.99) * global_max;
    let still = 1e-6 * global_max;
    i = 0;
    while i < n {
        if ch.data[i].abs() >= clip_level {
            let s = i;
            while i < n && ch.data[i].abs() >= clip_level && (ch.data[i] - ch.data[s]).abs() <= still {
                i += 1;
            }
            if i - s >= min_clip {
                events.push(Event {
                    time_s: ch.time_of(s),
                    label: "artifact: clipping".into(),
                    duration_s: Some((i - s) as f64 / fs),
                    channel: None,
                    source: EventSource::Detector("quality.artifacts".into()),
                });
                *counts.entry("clipping").or_default() += 1;
            }
        } else {
            i += 1;
        }
    }
    // jumps: step change between consecutive 0.2 s means larger than jump_sd × sd
    let w = ((0.2 * fs) as usize).max(2);
    let jump_thr = p.f64_or("jump_sd", 5.0) * sd;
    let mut k = w;
    while k + w <= n {
        let a = stats::mean(&ch.data[k - w..k]);
        let b = stats::mean(&ch.data[k..k + w]);
        if (b - a).abs() > jump_thr {
            events.push(Event {
                time_s: ch.time_of(k),
                label: "artifact: baseline jump".into(),
                duration_s: Some(w as f64 / fs),
                channel: None,
                source: EventSource::Detector("quality.artifacts".into()),
            });
            *counts.entry("jump").or_default() += 1;
            k += w;
        }
        k += w / 2;
    }
    // spikes: |x - median| > spike_sd × robust SD for < 50 ms
    let rz = stats::robust_zscore(&ch.data);
    let thr = p.f64_or("spike_sd", 8.0);
    let mut spikes: Vec<(usize, usize, f64)> = Vec::new();
    i = 0;
    while i < n {
        if rz[i].abs() > thr {
            let s = i;
            while i < n && rz[i].abs() > thr {
                i += 1;
            }
            if (i - s) as f64 / fs < 0.05 {
                spikes.push((s, i, rz[s..i].iter().map(|v| v.abs()).fold(0.0, f64::max)));
            }
        } else {
            i += 1;
        }
    }
    // spikes that come again and again with the same height belong to the signal (heartbeats);
    // then only those far above the usual height are artifacts
    let regular = spikes.len() as f64 > 0.2 * n as f64 / fs && spikes.len() >= 8;
    let usual = if regular { stats::median(&spikes.iter().map(|s| s.2).collect::<Vec<_>>()) } else { 0.0 };
    for (s, e, _) in spikes.iter().filter(|s| s.2 > 2.0 * usual) {
        events.push(Event {
            time_s: ch.time_of(*s),
            label: "artifact: spike".into(),
            duration_s: Some((e - s) as f64 / fs),
            channel: None,
            source: EventSource::Detector("quality.artifacts".into()),
        });
        *counts.entry("spike").or_default() += 1;
    }
    events.sort_by(|a, b| a.time_s.total_cmp(&b.time_s));
    // mains contamination level: power at 50/60 Hz relative to the neighbourhood
    let mut mains_db = f64::NAN;
    if fs > 130.0 {
        if let Ok(spec) = fiduwave_dsp::spectral::welch(
            &ch.data,
            fs,
            fiduwave_dsp::fir::Window::Hann,
            ((4.0 * fs) as usize).min(n),
            None,
            None,
            fiduwave_dsp::spectral::Detrend::Constant,
            fiduwave_dsp::spectral::Scaling::Density,
        ) {
            let mains = input.recording.metadata.mains_hz.or(input.facts.mains_estimate_hz).unwrap_or(50.0);
            let peak = spec.band_power(mains - 0.5, mains + 0.5);
            let around = spec.band_power(mains - 5.0, mains - 1.0) + spec.band_power(mains + 1.0, mains + 5.0);
            mains_db = 10.0 * (peak / (around / 8.0).max(1e-300)).log10();
        }
    }
    // artifacts overlap (a clipped peak is also a spike): every moment counts once
    let (mut total_bad, mut covered_to) = (0.0, f64::NEG_INFINITY);
    for e in &events {
        let end = e.time_s + e.duration_s.unwrap_or(0.0);
        total_bad += (end - covered_to.max(e.time_s)).max(0.0);
        covered_to = covered_to.max(end);
    }
    let mut out = StepOutput::new(Value::Signal(ch.clone()), input.facts.clone()).with_events(events.clone());
    out.scalars.insert("artifact_events".into(), Scalar::new(events.len() as f64, "", "quality.artifacts.out.artifact_events"));
    out.scalars.insert(
        "artifact_time_pct".into(),
        Scalar::new(100.0 * total_bad / ch.duration_s().max(1e-9), "%", "quality.artifacts.out.artifact_time_pct"),
    );
    out.scalars.insert("mains_level_db".into(), Scalar::new(mains_db, "dB", "quality.artifacts.out.mains_level_db"));
    for (k, v) in &counts {
        out.scalars.insert(format!("n_{k}"), Scalar::new(*v as f64, "", "quality.artifacts.out.n_kind"));
    }
    let list = counts.iter().map(|(k, v)| format!("{k}: {v}")).collect::<Vec<_>>().join(", ");
    Ok(out.with_text(if list.is_empty() { "no artifacts found".into() } else { list }))
}

fn run_noise_stress(input: &RunInput, p: &Params) -> Result<StepOutput, String> {
    let ch = input.signal()?;
    let snr_db = p.f64_or("snr_db", 10.0);
    let kind = p.str_or("noise", "white");
    let seed = p.usize_or("seed", 1) as u64;
    let mut rng = fiduwave_biosignal::Rng::new(seed);
    let n = ch.len();
    let power = ch.data.iter().map(|v| v * v).sum::<f64>() / n.max(1) as f64;
    let noise_sd = (power / 10f64.powf(snr_db / 10.0)).sqrt();
    let mut noise: Vec<f64> = match kind {
        "mains" => {
            let f = input.recording.metadata.mains_hz.unwrap_or(50.0);
            (0..n).map(|i| (2.0 * std::f64::consts::PI * f * i as f64 / ch.fs).sin() * 2f64.sqrt()).collect()
        }
        "baseline" => (0..n).map(|i| (2.0 * std::f64::consts::PI * 0.3 * i as f64 / ch.fs).sin() * 2f64.sqrt()).collect(),
        "emg" => {
            let w: Vec<f64> = (0..n).map(|_| rng.normal()).collect();
            fiduwave_dsp::iir::butter(2, fiduwave_dsp::iir::FilterKind::Highpass, &[(20.0f64).min(0.4 * ch.fs)], ch.fs)
                .and_then(|s| fiduwave_dsp::iir::sosfiltfilt(&s, &w))
                .unwrap_or(w)
        }
        "motion" => (0..n)
            .map(|i| {
                let t = i as f64 / ch.fs;
                if (t % 10.0) < 1.0 { (std::f64::consts::PI * (t % 10.0)).sin() * 3.0 } else { 0.0 }
            })
            .collect(),
        _ => (0..n).map(|_| rng.normal()).collect(),
    };
    let nsd = stats::std(&noise, 0).max(1e-300);
    for v in &mut noise {
        *v *= noise_sd / nsd;
    }
    let data: Vec<f64> = ch.data.iter().zip(&noise).map(|(a, b)| a + b).collect();
    let mut out = super::derived_signal(input, data, "")?;
    out.scalars.insert("noise_sd".into(), Scalar::new(noise_sd, ch.unit.symbol(), "quality.noise_stress.out.noise_sd"));
    out.scalars.insert("snr_db".into(), Scalar::new(snr_db, "dB", "quality.noise_stress.out.snr_db"));
    Ok(out)
}

fn run_missing_map(input: &RunInput, p: &Params) -> Result<StepOutput, String> {
    let ch = input.signal()?;
    let w = ((p.f64_or("window_s", 10.0) * ch.fs) as usize).max(1);
    let n_windows = ch.len().div_ceil(w);
    let mut scores = Vec::with_capacity(n_windows);
    let mut labels = Vec::with_capacity(n_windows);
    let mut missing_total = 0usize;
    for i in 0..n_windows {
        let seg = &ch.data[i * w..((i + 1) * w).min(ch.len())];
        let missing = seg.iter().filter(|v| !v.is_finite()).count();
        missing_total += missing;
        let frac = 1.0 - missing as f64 / seg.len().max(1) as f64;
        scores.push(frac);
        labels.push(if frac >= 0.999 {
            QualityLabel::Good
        } else if frac >= 0.9 {
            QualityLabel::Fair
        } else if frac > 0.0 {
            QualityLabel::Poor
        } else {
            QualityLabel::Missing
        });
    }
    let gaps_from_file = input.recording.gaps.len();
    let strip = QualityStrip { window_s: w as f64 / ch.fs, scores, labels };
    let mut out = StepOutput::new(Value::Quality(strip.clone()), {
        let mut f = input.facts.clone();
        f.kind = DataKind::Samples;
        f
    });
    out.quality = Some(strip);
    out.scalars.insert("missing_samples".into(), Scalar::new(missing_total as f64, "", "quality.missing_map.out.missing_samples"));
    out.scalars
        .insert("missing_pct".into(), Scalar::new(100.0 * missing_total as f64 / ch.len().max(1) as f64, "%", "quality.missing_map.out.missing_pct"));
    out.scalars.insert("gaps_reported_by_file".into(), Scalar::new(gaps_from_file as f64, "", "quality.missing_map.out.gaps_reported_by_file"));
    let text = input
        .recording
        .gaps
        .iter()
        .map(|g| format!("{:.2} to {:.2} s: {}{}", g.start_s, g.end_s, g.reason.words(), if g.filled { " (filled)" } else { "" }))
        .collect::<Vec<_>>()
        .join("\n");
    Ok(out.with_text(if text.is_empty() { "no gaps recorded by the importer".into() } else { text }))
}

fn kept_facts(f: &SignalFacts, _p: &Params) -> SignalFacts {
    f.clone()
}

pub fn blocks() -> Vec<BlockDef> {
    vec![
        simple_with_facts(
            "quality.index",
            "Quality index (any signal)",
            Category::Quality,
            "Orphanidou et al. 2015 (signal quality concepts)",
            DataKind::Samples,
            DataKind::Samples,
            vec![
                ParamDef::num("window_s", 5.0, &[2.0, 10.0], 0.1, 3600.0),
                ParamDef::num("good_threshold", 0.7, &[], 0.0, 1.0).advanced(),
                ParamDef::num("fair_threshold", 0.4, &[], 0.0, 1.0).advanced(),
            ],
            vec!["kept_pct", "n_windows", "poor_windows"],
            vec![],
            kept_facts,
            run_quality_index,
        ),
        simple(
            "quality.artifacts",
            "Artifact events",
            Category::Quality,
            "none",
            DataKind::Samples,
            DataKind::Samples,
            vec![
                ParamDef::num("flat_min_s", 0.5, &[], 0.01, 600.0),
                ParamDef::num("clip_fraction", 0.99, &[], 0.5, 1.0).advanced(),
                ParamDef::num("jump_sd", 5.0, &[], 0.5, 100.0).advanced(),
                ParamDef::num("spike_sd", 8.0, &[], 1.0, 100.0).advanced(),
            ],
            vec!["artifact_events", "artifact_time_pct", "mains_level_db", "n_kind"],
            vec![],
            run_artifacts,
        ),
        simple(
            "quality.noise_stress",
            "Noise stress test (add noise)",
            Category::Quality,
            "Porr & Macfarlane 2024",
            DataKind::Samples,
            DataKind::Samples,
            vec![
                ParamDef::choice("noise", "white", &["mains", "emg", "baseline"], &["white", "mains", "emg", "baseline", "motion"]),
                ParamDef::num("snr_db", 10.0, &[0.0, 20.0], -20.0, 80.0),
                ParamDef::int("seed", 1, &[], 0, 1_000_000).advanced(),
            ],
            vec!["noise_sd", "snr_db"],
            vec![],
            run_noise_stress,
        ),
        simple(
            "quality.missing_map",
            "Missing-data map",
            Category::Quality,
            "none",
            DataKind::Samples,
            DataKind::Samples,
            vec![ParamDef::num("window_s", 10.0, &[], 0.1, 3600.0)],
            vec!["missing_samples", "missing_pct", "gaps_reported_by_file"],
            vec![],
            run_missing_map,
        ),
    ]
}
