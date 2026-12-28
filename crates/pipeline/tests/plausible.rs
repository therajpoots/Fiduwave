//! Every block runs on every kind of test recording, and no number that comes out may be impossible: a
//! probability above 1, a negative count, a frequency above half the sampling rate, an infinite value.

use fiduwave_biosignal::demo::{DemoOptions, KINDS, recording};
use fiduwave_pipeline::{Pipeline, RunOptions, Step, StepStatus, registry, run};
use fiduwave_signal_model::{DataKind, ParamValue, Recording, Unit};
use std::collections::BTreeMap;

fn step(id: &str, block: &str, input: &str) -> Step {
    Step { id: id.into(), block: block.into(), input: input.into(), enabled: true, params: Default::default() }
}

/// The steps that turn a recording into what a block takes.
fn way_to(kind: DataKind, signal: &str) -> Vec<Step> {
    let beats = match signal {
        "ppg" => "ppg.pulses",
        "respiration" => "resp.breaths",
        "heart" => "pcg.s1s2",
        "spikes" => "spikes.detect",
        "ripples" => "ieeg.ripples",
        "eyes" => "eye.saccades",
        "gait" | "movement" => "motion.steps",
        "pressure" => "bp.beats",
        "capnogram" => "resp.capnogram",
        _ => "ecg.rpeaks",
    };
    match kind {
        DataKind::Peaks => vec![step("beats", beats, "input")],
        DataKind::RrIntervals => vec![step("beats", beats, "input"), step("clean", "hrv.clean", "beats")],
        DataKind::Spectrum => vec![step("spectrum", "spectrum.welch_full", "input")],
        DataKind::Matrix => vec![step("map", "timefreq.spectrogram", "input")],
        DataKind::Filter => vec![step("filter", "filter.design_more", "input")],
        DataKind::Multi => vec![step("all", "source.all_channels", "input")],
        _ => Vec::new(),
    }
}

/// What rightly depends on the unit of the file: levels in decibels and what is made of a map in
/// decibels, likelihoods, entropies that are not normalised, tests between two channels of which only
/// one was changed, and searches that end after another number of rounds.
const DEPENDS_ON_THE_UNIT: &[&str] = &[
    "audio.",
    "image.",
    "math.matrix",
    "wavelet.image",
    "wavelet.packets",
    "stats.classify",
    "eeg.epoch_reject",
    "measure.spectral on",
    "spectrum.aperiodic on",
    "stats.distribution",
    "stats.regression",
    "stats.compare",
    "stats.posthoc",
    "stats.bland_altman",
    "stats.correlation",
    "eeg.asymmetry",
    "fnirs.",
    "decomp.ica on",
    "stats.resample",
];

/// Why a number cannot be right, if so.
fn impossible(kind: &str, block: &str, key: &str, v: f64, unit: &str, fs: f64) -> Option<&'static str> {
    // what a filter takes away can be more than what was there while it has not settled, a wavelet
    // stretched by 1 swings faster than half the sampling rate, and the phase of a slow signal on a
    // high level hardly moves, forwards or backwards
    if v.is_nan() || block == "filter.adaptive" || block == "wavelet.function" || (block == "transform.hilbert" && v.abs() < 0.01 * fs) {
        return None;
    }
    let ends = |all: &[&str]| all.iter().any(|end| key.ends_with(end));
    if v.is_infinite() && !fiduwave_pipeline::exec::CAN_BE_INFINITE.contains(&key) {
        return Some("infinite");
    }
    if ends(&["p_value", "_p"]) || key.starts_with("p_") && !key.contains("coef") {
        return (!(0.0..=1.0 + 1e-9).contains(&v)).then_some("a probability outside 0 to 1");
    }
    // ratios and relative spreads are written in percent too, and can be more than all of it
    let is_change =
        ["change", "overshoot", "undershoot", "excess", "gain", "ratio", "leak", "demand", "cv", "instability"].iter().any(|word| key.contains(word));
    // sums over a signal that is itself in percent
    let is_change = is_change || ["iemg", "rssq", "waveform_length"].contains(&key) || key.starts_with("beta_");
    if unit == "%" && !is_change && !(-1e-9..=100.0 + 1e-6).contains(&v) {
        return Some("a share outside 0 to 100%");
    }
    if ends(&["_fraction", "_rel"]) && !(-1e-9..=1.0 + 1e-9).contains(&v) {
        return Some("a share outside 0 to 1");
    }
    if (ends(&["pearson_r", "spearman_rho", "kendall_tau", "_ccc"])
        || key.contains("coherence") && !key.contains("hz")
        || ["plv", "pli", "sci"].contains(&key))
        && v.abs() > 1.0 + 1e-9
    {
        return Some("a correlation outside -1 to 1");
    }
    if ends(&["r_squared"]) && v > 1.0 + 1e-9 {
        return Some("more than everything explained");
    }
    if key.starts_with("n_") || ends(&["_count"]) {
        return (v < 0.0 || v.fract() != 0.0).then_some("not a count");
    }
    // how often a nerve cell fires in a short bin is no frequency inside the signal
    if ends(&["_hz"]) && unit == "Hz" && block != "spikes.psth" && !(-1e-9..=0.5 * fs * (1.0 + 1e-6)).contains(&v) {
        return Some("a frequency above half the sampling rate");
    }
    // whoever counts nerve cells as heartbeats gets what was asked for
    if unit == "bpm" && !matches!(kind, "spikes" | "ripples") && !(0.0..=400.0).contains(&v) {
        return Some("no heart rate");
    }
    None
}

/// How much of a test signal is enough.
fn seconds(kind: &str) -> f64 {
    match kind {
        "fmri" => 400.0,
        "speech" | "spikes" => 4.0,
        "heart" | "lungs" | "emg" | "ripples" | "nerve" | "array" | "eyes" | "gait" => 20.0,
        "night_oxygen" | "stomach" => 1200.0,
        "sleep" => 1800.0,
        "actigraphy" | "glucose" => 3.0 * 86_400.0,
        _ => 60.0,
    }
}

#[test]
fn no_number_is_impossible() {
    let mut wrong: BTreeMap<String, String> = BTreeMap::new();
    let mut ran = std::collections::BTreeSet::new();
    let recordings: Vec<(&str, Recording)> =
        KINDS.iter().map(|k| (k.0, recording(k.0, &DemoOptions { duration_s: Some(seconds(k.0)), ..Default::default() }).unwrap())).collect();
    let jobs: Vec<(&str, &Recording, &fiduwave_pipeline::BlockDef)> =
        recordings.iter().flat_map(|(k, r)| registry().iter().map(move |b| (*k, r, b))).collect();
    let next = std::sync::atomic::AtomicUsize::new(0);
    // what each worker is busy with, for a block that never ends
    let busy: Vec<std::sync::Mutex<Option<(String, std::time::Instant)>>> = (0..4).map(|_| std::sync::Mutex::new(None)).collect();
    let work = |me: usize| {
        let mut found = Vec::new();
        while let Some((kind, rec, def)) = jobs.get(next.fetch_add(1, std::sync::atomic::Ordering::Relaxed)) {
            let since = std::time::Instant::now();
            *busy[me].lock().unwrap() = Some((format!("{} on {kind}", def.id), since));
            found.push(try_block(kind, rec, def));
            // nobody waits long for a block without wondering whether the program still works
            if since.elapsed().as_secs() >= 3 {
                println!("slow: {} on {kind}, {:.0} s", def.id, since.elapsed().as_secs_f64());
            }
        }
        *busy[me].lock().unwrap() = None;
        found
    };
    let found: Vec<_> = std::thread::scope(|scope| {
        let work = &work;
        let parts: Vec<_> = (0..4).map(|me| scope.spawn(move || work(me))).collect();
        while parts.iter().any(|p| !p.is_finished()) {
            std::thread::sleep(std::time::Duration::from_millis(200));
            for entry in &busy {
                if let Some((what, since)) = &mut *entry.lock().unwrap() {
                    if since.elapsed().as_secs() >= 180 {
                        println!("NEVER ENDS: {what}");
                        std::process::exit(1);
                    }
                }
            }
        }
        parts.into_iter().flat_map(|p| p.join().unwrap()).collect()
    });
    for (block, ok, problems) in found {
        if ok {
            ran.insert(block);
        }
        for (where_, what) in problems {
            wrong.entry(where_).or_insert(what);
        }
    }
    for (at, what) in &wrong {
        println!("{at}: {what}");
    }
    let never: Vec<&str> = registry().iter().map(|b| b.id).filter(|id| !ran.contains(id)).collect();
    println!("{} of {} blocks ran; never: {never:?}", ran.len(), registry().len());
    assert!(wrong.is_empty(), "{} impossible numbers", wrong.len());
}

/// How many of one unit are one of another, also for "mV²", "(m/s²)²", "µS/min" and "mV·ms".
fn between(unit: &str, other: &str) -> Option<f64> {
    if Unit::parse(unit) != Unit::Au {
        return Unit::parse(unit).conversion_factor(Unit::parse(other));
    }
    let bare = |u: &str| u.trim_start_matches('(').trim_end_matches(')').to_string();
    ["²", "/min", "/s", "·ms", "·s"].iter().find_map(|end| {
        let k = Unit::parse(&bare(unit.strip_suffix(end)?)).conversion_factor(Unit::parse(&bare(other.strip_suffix(end)?)))?;
        Some(if *end == "²" { k * k } else { k })
    })
}

/// Volts or microvolts, g or m/s², mmHg or kPa: a file can hold a signal in any unit of its kind, and
/// the results are the same.
#[test]
fn the_unit_of_a_file_changes_no_result() {
    let another = |u: Unit| match u {
        Unit::Microvolt | Unit::Millivolt => Some(Unit::Volt),
        Unit::Microsiemens => Some(Unit::Siemens),
        Unit::G => Some(Unit::MetrePerSecondSquared),
        Unit::MmHg => Some(Unit::Kilopascal),
        Unit::MilligramPerDecilitre => Some(Unit::MillimolePerLitre),
        _ => None,
    };
    let mut pairs = Vec::new();
    for (kind, _, _) in KINDS {
        let rec = recording(
            kind,
            &DemoOptions {
                duration_s: Some(seconds(kind).min(if matches!(*kind, "sleep" | "glucose") { 86_400.0 } else { 40.0 })),
                ..Default::default()
            },
        )
        .unwrap();
        let mut other = rec.clone();
        let mut changed = false;
        for c in &mut other.channels {
            if let Some(unit) = another(c.unit) {
                c.convert_unit(unit).unwrap();
                changed = true;
            }
        }
        if changed {
            pairs.push((*kind, rec, other));
        }
    }
    let jobs: Vec<(&str, &Recording, &Recording, &'static fiduwave_pipeline::BlockDef)> =
        pairs.iter().flat_map(|(k, a, b)| registry().iter().map(move |def| (*k, a, b, def))).collect();
    let next = std::sync::atomic::AtomicUsize::new(0);
    let scales = [1e-3, 1e-6, 9.80665, 1.0 / 7.500_616_827, 1.0 / 18.0156];
    let work = || {
        let mut wrong = Vec::new();
        while let Some((kind, a, b, def)) = jobs.get(next.fetch_add(1, std::sync::atomic::Ordering::Relaxed)) {
            let numbers = |rec: &Recording| -> Result<BTreeMap<String, (f64, String)>, String> {
                let mut p = Pipeline::default();
                p.steps = way_to(def.input, kind);
                let from = p.steps.last().map(|s| s.id.clone()).unwrap_or_else(|| "input".into());
                let mut last = step("last", def.id, &from);
                for param in def.params.iter().filter(|p| p.id == "other_channel") {
                    last.params.insert(param.id.into(), ParamValue::Str(rec.channels.get(1).or(rec.channels.first()).unwrap().name.clone()));
                }
                p.steps.push(last);
                let done = run(&p, rec, None, &RunOptions::default())?;
                let step = done.record.steps.iter().find(|s| s.step_id == "last").ok_or("not run")?;
                match &step.status {
                    StepStatus::Ok => Ok(step.scalars.iter().map(|(k, s)| (k.clone(), (s.value, s.unit.clone()))).collect()),
                    other => Err(format!("{other:?}")),
                }
            };
            let at = format!("{} on {kind}", def.id);
            match (numbers(a), numbers(b)) {
                (Ok(x), Ok(y)) => {
                    for (key, (v, unit)) in &x {
                        let Some((w, other_unit)) = y.get(key) else {
                            wrong.push((format!("{at}, {key}"), "missing in the other unit".to_string()));
                            continue;
                        };
                        let factor = if unit == other_unit { Some(1.0) } else { between(unit, other_unit) };
                        let same = match factor {
                            // a delay of 1e-11 ms is rounding, a power of 1e-11 V² is not
                            Some(f) => {
                                (v * f - w).abs() <= 1e-5 * (v * f).abs().max(w.abs()) + if unit == "ms" { 1e-9 } else { 1e-300 }
                                    || (v.is_nan() && w.is_nan())
                                    || v == w
                            }
                            None => true,
                        };
                        // a number of the signal without a unit is at least the same number in another one
                        let same = same
                            || (unit.is_empty()
                                && *v != 0.0
                                && scales.iter().any(|f| {
                                    [-4.0, -3.0, -2.0, -1.0, 1.0, 2.0, 3.0, 4.0].iter().any(|p| (w / v / f64::powf(*f, *p) - 1.0).abs() < 1e-4)
                                }));
                        if !same {
                            wrong.push((format!("{at}, {key}"), format!("{v} {unit} became {w} {other_unit}")));
                        }
                    }
                }
                (Ok(_), Err(why)) | (Err(why), Ok(_)) => wrong.push((at, format!("runs in one unit only: {why}"))),
                (Err(_), Err(_)) => {}
            }
        }
        wrong
    };
    let mut wrong: BTreeMap<String, String> = std::thread::scope(|scope| {
        let parts: Vec<_> = (0..4).map(|_| scope.spawn(work)).collect();
        parts.into_iter().flat_map(|p| p.join().unwrap()).collect()
    });
    wrong.retain(|at, _| !DEPENDS_ON_THE_UNIT.iter().any(|block| at.starts_with(block)));
    for (at, what) in &wrong {
        println!("{at}: {what}");
    }
    assert!(wrong.is_empty(), "{} results depend on the unit of the file", wrong.len());
}

/// How long blocks take, one after the other: `FIDUWAVE_TIME="wavelet.cwt:spikes,decomp.eemd:sleep"`
/// with `cargo test --release --test plausible how_long -- --ignored --nocapture`.
#[test]
#[ignore]
fn how_long() {
    let wanted = std::env::var("FIDUWAVE_TIME").unwrap_or_default();
    for (id, kind) in wanted.split(',').filter_map(|w| w.trim().split_once(':')) {
        let rec = recording(kind, &DemoOptions { duration_s: Some(seconds(kind)), ..Default::default() }).unwrap();
        let def = registry().iter().find(|b| b.id == id).unwrap();
        let since = std::time::Instant::now();
        let ok = try_block(kind, &rec, def).1;
        println!("{id} on {kind}: {:.2} s{}", since.elapsed().as_secs_f64(), if ok { "" } else { " (refused)" });
    }
}

/// Hardly any samples, silence, one spike: a block may refuse them with a reason, but has no fault.
#[test]
fn strange_signals_are_refused_with_a_reason() {
    let signal = |name: &str, data: Vec<f64>| {
        let mut rec = Recording::new(name);
        for channel in ["ECG", "second", "third"] {
            rec.channels.push(fiduwave_signal_model::Channel::new(
                channel,
                fiduwave_signal_model::SignalType::Ecg,
                fiduwave_signal_model::Unit::Millivolt,
                250.0,
                data.clone(),
            ));
        }
        rec
    };
    let spike = |n: usize| (0..n).map(|i| f64::from(i == n / 2)).collect::<Vec<f64>>();
    let recordings = [
        ("one sample", signal("one", vec![1.0])),
        ("three samples", signal("three", vec![0.0, 1.0, 0.5])),
        ("30 samples", signal("30", (0..30).map(|i| (i as f64 * 0.7).sin()).collect())),
        ("silence", signal("silence", vec![0.0; 2500])),
        ("one spike", signal("spike", spike(2500))),
    ];
    let mut wrong = BTreeMap::new();
    for (kind, rec) in &recordings {
        for def in registry() {
            for (at, what) in try_block(kind, rec, def).2 {
                wrong.insert(at, what);
            }
        }
    }
    for (at, what) in &wrong {
        println!("{at}: {what}");
    }
    assert!(wrong.is_empty(), "{} faults", wrong.len());
}

/// Every choice that a setting offers works too, or says what it needs.
#[test]
fn no_choice_breaks_a_block() {
    let of = |category: fiduwave_pipeline::Category| match category.label() {
        "Audio & speech" => "speech",
        "Heart sounds" => "heart",
        "Lung sounds" => "lungs",
        "EEG" | "Statistics & agreement" | "Coupling & connectivity" | "Decomposition" => "eeg",
        "EMG" => "emg",
        "EDA" => "eda",
        "PPG" => "ppg",
        "Respiration" => "respiration",
        "fNIRS" => "fnirs",
        "fMRI / MRI" => "fmri",
        "Nerve cells" => "spikes",
        "Eyes" => "eyes",
        "Movement & gait" => "gait",
        "Blood pressure & flow" => "pressure",
        "Sleep & daily rhythm" => "actigraphy",
        "Glucose & stomach" => "glucose",
        _ => "ecg",
    };
    let recordings: BTreeMap<&str, Recording> = KINDS
        .iter()
        .map(|k| {
            (
                k.0,
                recording(
                    k.0,
                    &DemoOptions {
                        duration_s: Some(match k.0 {
                            "fmri" => 400.0,
                            "speech" | "spikes" => 4.0,
                            "actigraphy" | "glucose" => 3.0 * 86_400.0,
                            _ => 20.0,
                        }),
                        ..Default::default()
                    },
                )
                .unwrap(),
            )
        })
        .collect();
    let mut wrong = BTreeMap::new();
    let mut count = 0;
    for def in registry() {
        let kind = of(def.category);
        for param in def.params.iter().filter(|p| p.choices.len() > 1) {
            for choice in &param.choices {
                let set = [(param.id.to_string(), ParamValue::Str(choice.to_string()))];
                count += 1;
                for (at, what) in try_with(kind, &recordings[kind], def, &set).2 {
                    wrong.insert(format!("{at} with {} = {choice}", param.id), what);
                }
            }
        }
    }
    for (at, what) in &wrong {
        println!("{at}: {what}");
    }
    assert!(count > 400 && wrong.is_empty(), "{} of {count} choices are wrong", wrong.len());
}

fn try_block(kind: &str, rec: &Recording, def: &'static fiduwave_pipeline::BlockDef) -> (&'static str, bool, Vec<(String, String)>) {
    try_with(kind, rec, def, &[])
}

fn try_with(
    kind: &str,
    rec: &Recording,
    def: &'static fiduwave_pipeline::BlockDef,
    set: &[(String, ParamValue)],
) -> (&'static str, bool, Vec<(String, String)>) {
    let mut p = Pipeline::default();
    p.steps = way_to(def.input, kind);
    let from = p.steps.last().map(|s| s.id.clone()).unwrap_or_else(|| "input".into());
    let mut last = step("last", def.id, &from);
    // a block with a second signal takes the second channel, or the first once more
    for param in def.params.iter().filter(|p| p.id == "other_channel") {
        let other = rec.channels.get(1).or(rec.channels.first()).unwrap().name.clone();
        last.params.insert(param.id.into(), ParamValue::Str(other));
    }
    last.params.extend(set.iter().cloned());
    p.steps.push(last);
    let Ok(result) = run(&p, rec, None, &RunOptions::default()) else { return (def.id, false, Vec::new()) };
    let ok = result.record.steps.iter().find(|s| s.step_id == "last").is_some_and(|s| s.status == StepStatus::Ok);
    let mut problems = Vec::new();
    for done in &result.record.steps {
        if let StepStatus::Failed(why) = &done.status {
            if why.contains("a fault inside") {
                problems.push((format!("{} on {kind}", done.block_id), why.clone()));
            }
        }
    }
    for done in result.record.steps.iter().filter(|s| s.step_id == "last" || s.step_id == "beats" || s.step_id == "clean") {
        let fs = if done.facts_in.fs > 0.0 { done.facts_in.fs } else { rec.channels[0].fs };
        for (key, s) in &done.scalars {
            if let Some(why) = impossible(kind, &done.block_id, key, s.value, &s.unit, fs) {
                problems.push((format!("{} on {kind}, {key}", done.block_id), format!("{} {} is {why}", s.value, s.unit)));
            }
        }
    }
    (def.id, ok, problems)
}
