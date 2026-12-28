//! Block implementations, one module per family.

pub mod audio;
pub mod breath2;
pub(crate) mod charts;
pub mod circulation;
pub mod coupling;
pub mod decomp;
pub mod ecg;
pub mod ecg2;
pub mod eda;
pub mod eeg;
pub mod eeg2;
pub mod emg2;
pub mod emg3;
pub mod eyes;
pub mod filters;
pub mod filters2;
pub mod fmri;
pub mod fnirs;
pub mod hrv;
pub mod hrv2;
pub mod lung;
pub mod math;
pub mod metabolism;
pub mod movement;
pub mod neurons;
pub mod other;
pub mod pcg;
pub mod plots;
pub mod ppg2;
pub mod preprocess;
pub mod preprocess2;
pub mod quality;
pub mod resp;
pub mod script;
pub mod sleep;
pub mod spectrum;
pub mod stats;
pub mod timefreq;
pub mod toolbox_audio;
pub mod toolbox_control;
pub mod toolbox_image;
pub mod toolbox_math;
pub mod toolbox_measure;
pub mod toolbox_stats;
pub mod toolbox_systems;
pub mod toolbox_wavelet;
pub mod transforms;

use crate::{BlockDef, Category, ParamDef, RunInput, StepOutput, Value};
use fiduwave_signal_model::{Channel, DataKind, ParamValue, Params, SignalFacts};
use std::collections::BTreeMap;

pub fn all() -> Vec<BlockDef> {
    let mut v = Vec::new();
    v.extend(math::generators());
    v.extend(filters::blocks());
    v.extend(filters2::blocks());
    v.extend(preprocess::blocks());
    v.extend(preprocess2::blocks());
    v.extend(quality::blocks());
    v.extend(math::blocks());
    v.extend(transforms::blocks());
    v.extend(spectrum::blocks());
    v.extend(timefreq::blocks());
    v.extend(decomp::blocks());
    v.extend(stats::blocks());
    v.extend(coupling::blocks());
    v.extend(eeg::blocks());
    v.extend(eeg2::blocks());
    v.extend(neurons::blocks());
    v.extend(fnirs::blocks());
    v.extend(fmri::blocks());
    v.extend(eyes::blocks());
    v.extend(other::blocks());
    v.extend(emg2::blocks());
    v.extend(emg3::blocks());
    v.extend(movement::blocks());
    v.extend(ecg::blocks());
    v.extend(ecg2::blocks());
    v.extend(hrv::blocks());
    v.extend(hrv2::blocks());
    v.extend(ppg2::blocks());
    v.extend(circulation::blocks());
    v.extend(pcg::blocks());
    v.extend(resp::blocks());
    v.extend(breath2::blocks());
    v.extend(lung::blocks());
    v.extend(audio::blocks());
    v.extend(sleep::blocks());
    v.extend(eda::blocks());
    v.extend(metabolism::blocks());
    v.extend(plots::blocks());
    v.extend(toolbox_measure::blocks());
    v.extend(toolbox_systems::blocks());
    v.extend(toolbox_wavelet::blocks());
    v.extend(toolbox_stats::blocks());
    v.extend(toolbox_math::blocks());
    v.extend(toolbox_audio::blocks());
    v.extend(toolbox_control::blocks());
    v.extend(toolbox_image::blocks());
    v.extend(script::blocks());
    v
}

/// Compact block constructor for the toolbox and pack blocks. The Python export writes the
/// parameters as a comment (these blocks have no one-line SciPy equivalent), and the methods
/// sentence lists the parameters that were used.
#[allow(clippy::too_many_arguments)]
pub(crate) fn simple(
    id: &'static str,
    name: &'static str,
    category: Category,
    citation: &'static str,
    input: DataKind,
    output: DataKind,
    params: Vec<ParamDef>,
    outputs: Vec<&'static str>,
    rules: Vec<&'static str>,
    run: fn(&RunInput, &Params) -> Result<StepOutput, String>,
) -> BlockDef {
    BlockDef {
        id,
        name,
        category,
        citation,
        input,
        output,
        params,
        outputs,
        rules,
        guarantees: |f, _| f.clone(),
        run,
        python: generic_python,
        methods: generic_methods,
    }
}

/// Same as `simple` with an explicit `guarantees` function (blocks that change the facts).
#[allow(clippy::too_many_arguments)]
pub(crate) fn simple_with_facts(
    id: &'static str,
    name: &'static str,
    category: Category,
    citation: &'static str,
    input: DataKind,
    output: DataKind,
    params: Vec<ParamDef>,
    outputs: Vec<&'static str>,
    rules: Vec<&'static str>,
    guarantees: fn(&SignalFacts, &Params) -> SignalFacts,
    run: fn(&RunInput, &Params) -> Result<StepOutput, String>,
) -> BlockDef {
    let mut b = simple(id, name, category, citation, input, output, params, outputs, rules, run);
    b.guarantees = guarantees;
    b
}

fn generic_python(params: &Params, in_var: &str, out_var: &str) -> String {
    let args: Vec<String> = params.iter().map(|(k, v)| format!("{k}={}", v.python())).collect();
    format!(
        "# Fiduwave block with parameters: {}\n# (reproduce with the Fiduwave CLI: `fiduwave run`; no one-line SciPy equivalent)\n{out_var} = {in_var}",
        args.join(", ")
    )
}

fn generic_methods(params: &Params, _facts: &SignalFacts) -> String {
    let args: Vec<String> = params
        .iter()
        .filter(|(_, v)| !matches!(v, ParamValue::Str(s) if s.is_empty()))
        .map(|(k, v)| format!("{} = {}", k.replace('_', " "), v.display()))
        .collect();
    if args.is_empty() { "with default settings".to_string() } else { format!("with {}", args.join(", ")) }
}

/// A signal output derived from the input channel with new samples.
pub(crate) fn derived_signal(input: &RunInput, data: Vec<f64>, suffix: &str) -> Result<StepOutput, String> {
    let ch = input.signal()?;
    let mut out = ch.clone();
    out.data = data;
    if !suffix.is_empty() {
        out.name = format!("{} {}", ch.name, suffix.replace('_', " "));
    }
    let facts = facts_from_channel(input.facts, &out);
    Ok(StepOutput::signal(out, facts))
}

/// A new channel (possibly new rate/unit) as the output.
pub(crate) fn new_signal(input: &RunInput, ch: Channel) -> StepOutput {
    let facts = facts_from_channel(input.facts, &ch);
    StepOutput::signal(ch, facts)
}

/// Scalars-only output.
pub(crate) fn scalars_output(input: &RunInput, block_id: &str, unit: &str, values: &BTreeMap<String, f64>) -> StepOutput {
    let mut facts = input.facts.clone();
    facts.kind = DataKind::Scalars;
    let mut out = StepOutput::new(Value::Scalars(BTreeMap::new()), facts);
    out = out.with_scalars(block_id, unit, values);
    out.value = Value::Scalars(out.scalars.clone());
    out
}

/// Multi-channel output.
pub(crate) fn multi_output(input: &RunInput, channels: Vec<Channel>) -> StepOutput {
    let mut facts = input.facts.clone();
    if let Some(c) = channels.first() {
        facts.fs = c.fs;
        facts.duration_s = c.duration_s();
        facts.unit = c.unit;
    }
    facts.kind = DataKind::Multi;
    StepOutput::new(Value::Multi(channels), facts)
}

/// Matrix output.
pub(crate) fn matrix_output(input: &RunInput, m: crate::Matrix) -> StepOutput {
    let mut facts = input.facts.clone();
    facts.kind = DataKind::Matrix;
    StepOutput::new(Value::Matrix(m), facts)
}

/// The values that were measured: missing ones say nothing about a mean or a spread.
pub(crate) fn measured(values: Vec<f64>) -> Vec<f64> {
    values.into_iter().filter(|v| !v.is_nan()).collect()
}

/// The unit of the numbers in a value, if it is known.
pub(crate) fn unit_in(v: &crate::Value) -> Option<fiduwave_signal_model::Unit> {
    let unit = match v {
        crate::Value::Signal(c) => c.unit,
        crate::Value::Rr(_) => fiduwave_signal_model::Unit::Millisecond,
        crate::Value::Waveform { unit, .. } => *unit,
        _ => return None,
    };
    (unit != fiduwave_signal_model::Unit::Au).then_some(unit)
}

/// Values that are to be compared with others, in the unit of those: millivolts beside microvolts are
/// brought together, millivolts beside litres are refused.
pub(crate) fn in_same_unit(
    mut values: Vec<f64>,
    own: Option<fiduwave_signal_model::Unit>,
    wanted: Option<fiduwave_signal_model::Unit>,
) -> Result<Vec<f64>, String> {
    if let (Some(own), Some(wanted)) = (own, wanted) {
        let k = own
            .conversion_factor(wanted)
            .ok_or_else(|| format!("one signal is measured in {}, the other in {}: comparing them says nothing", wanted.symbol(), own.symbol()))?;
        if k != 1.0 {
            values.iter_mut().for_each(|v| *v *= k);
        }
    }
    Ok(values)
}

/// Two lists as pairs, without the pairs in which one of the two is missing.
pub(crate) fn measured_pairs(a: &[f64], b: &[f64]) -> (Vec<f64>, Vec<f64>) {
    a.iter().zip(b).filter(|(x, y)| !x.is_nan() && !y.is_nan()).map(|(x, y)| (*x, *y)).unzip()
}

/// Parse a comma/space separated list of numbers from a text parameter.
pub(crate) fn number_list(params: &Params, key: &str) -> Vec<f64> {
    params
        .get(key)
        .and_then(|v| v.as_str())
        .map(|s| s.split(|c: char| c == ',' || c == ';' || c.is_whitespace()).filter_map(|t| t.trim().parse::<f64>().ok()).collect())
        .unwrap_or_default()
}

/// A step that gives millimetres or degrees refuses a signal of which it is known that it measures
/// something else. A signal without a known unit is taken as it is.
pub(crate) fn measured_as(ch: &Channel, may_be: &[fiduwave_signal_model::Dimension], what: &str) -> Result<(), String> {
    let own = ch.unit.dimension();
    if own == fiduwave_signal_model::Dimension::Arbitrary || may_be.contains(&own) {
        return Ok(());
    }
    Err(format!("'{}' is measured in {}, but this step needs {what}", ch.name, ch.unit.symbol()))
}

/// The smallest power that is still shown in decibels: far below the strongest one, because silence
/// has no level and would stretch the scale without end.
pub(crate) fn quietest(strongest: f64) -> f64 {
    if strongest > 0.0 && strongest.is_finite() { 1e-18 * strongest } else { 1e-20 }
}

/// A limit that is written in the usual unit of its field (75 µV, 0.02 µS), in the unit of this
/// signal: files hold volts, millivolts and microvolts.
pub(crate) fn limit_in(own: fiduwave_signal_model::Unit, limit: f64, usual: fiduwave_signal_model::Unit) -> f64 {
    usual.conversion_factor(own).map_or(limit, |k| k * limit)
}

/// A value of the signal in the usual unit of its field, with that unit, for a label.
pub(crate) fn told_in(own: fiduwave_signal_model::Unit, value: f64, usual: fiduwave_signal_model::Unit, decimals: usize) -> String {
    match own.conversion_factor(usual) {
        Some(k) => format!("{:.decimals$} {}", k * value, usual.symbol()),
        None => fiduwave_help::fmt_num(value),
    }
}

/// A new sampling rate that suits a heartbeat makes hundreds of millions of samples of a signal with
/// one value a minute. That helps nobody and can fill the memory, so it is refused with a reason.
pub(crate) fn too_many_samples(ch: &Channel, target_fs: f64) -> Result<(), String> {
    let made = ch.len() as f64 / ch.fs * target_fs;
    if made <= 50e6 || made <= 4.0 * ch.len() as f64 {
        return Ok(());
    }
    let whole = |v: f64| if v >= 1e6 { format!("{:.0} million", v / 1e6) } else { format!("{v:.0}") };
    Err(format!(
        "{} Hz would make {} samples out of {}. '{}' has {} samples a second, so choose a rate near that.",
        fiduwave_help::fmt_num(target_fs),
        whole(made),
        whole(ch.len() as f64),
        ch.name,
        fiduwave_help::fmt_num(ch.fs)
    ))
}

/// Something in a result that a rule watches; the rule gives it its severity.
pub(crate) fn alert(rule: &str, message: impl Into<String>, suggestion: &str) -> fiduwave_rules::Alert {
    fiduwave_rules::Alert { rule: rule.into(), message: message.into(), suggestion: suggestion.into() }
}

/// Is this the channel of the recording as it is, and not the result of a step?
fn is_raw(input: &RunInput, ch: &Channel) -> bool {
    input
        .recording
        .channel(&ch.name)
        .is_some_and(|c| c.len() == ch.len() && c.fs == ch.fs && c.data.first() == ch.data.first() && c.data.last() == ch.data.last())
}

/// Channels that were recorded together with this one by the same sensor: the same kind, unit and
/// rate.
fn same_sensor<'a>(input: &'a RunInput, ch: &Channel) -> Vec<&'a Channel> {
    input
        .recording
        .channels
        .iter()
        .filter(|c| c.signal_type == ch.signal_type && c.unit == ch.unit && (c.fs - ch.fs).abs() < 1e-9 && c.len() == ch.len())
        .collect()
}

/// The next channel of the same sensor: the other direction of an eye or of a force plate.
pub(crate) fn sibling(input: &RunInput, ch: &Channel) -> Option<Channel> {
    if !is_raw(input, ch) {
        return None;
    }
    let all = same_sensor(input, ch);
    let place = all.iter().position(|c| c.name == ch.name)?;
    all.get(place + 1).or_else(|| place.checked_sub(1).and_then(|k| all.get(k))).map(|c| (*c).clone())
}

/// The axes of a movement sensor: the channels of the step before, or for a raw channel all axes of
/// its sensor (three at most, those whose names begin alike).
pub(crate) fn axes_of(input: &RunInput) -> Result<Vec<Channel>, String> {
    let ch = match input.value {
        Value::Multi(v) if !v.is_empty() => return Ok(v.clone()),
        Value::Signal(c) => c,
        other => return Err(format!("needs a movement signal, got {}", other.summary())),
    };
    if !is_raw(input, ch) {
        return Ok(vec![ch.clone()]);
    }
    let first = |name: &str| name.split([' ', '_', '-']).next().unwrap_or("").to_lowercase();
    let mut all = same_sensor(input, ch);
    if ch.signal_type == fiduwave_signal_model::SignalType::Unknown {
        // two channels of an unknown kind can be two hands or two days: only x, y and z make axes
        let stem = |name: &str| name.trim().to_lowercase().strip_suffix(['x', 'y', 'z']).map(str::to_string);
        let own = stem(&ch.name);
        all.retain(|c| own.is_some() && stem(&c.name) == own);
    }
    let alike: Vec<&Channel> = if all.len() > 3 { all.into_iter().filter(|c| first(&c.name) == first(&ch.name)).collect() } else { all };
    if (2..=3).contains(&alike.len()) { Ok(alike.into_iter().cloned().collect()) } else { Ok(vec![ch.clone()]) }
}

/// The first stretch marked with this label, as a range of samples of the channel.
pub(crate) fn event_window(input: &RunInput, label: &str, ch: &Channel) -> Option<(usize, usize)> {
    if label.is_empty() {
        return None;
    }
    let wanted = label.to_lowercase();
    let e = input.events.iter().find(|e| e.duration_s.is_some() && e.label.to_lowercase().contains(&wanted))?;
    let at = |t: f64| (((t - ch.start_s) * ch.fs).round().max(0.0) as usize).min(ch.len());
    let (a, b) = (at(e.time_s), at(e.time_s + e.duration_s?));
    (b > a).then_some((a, b))
}

/// The hour of the day at which the recording starts: from the parameter `start_hour`, or from the
/// recording itself ("start of the recording": "12:30") when the parameter is negative.
pub(crate) fn start_hour(input: &RunInput, p: &Params) -> Option<f64> {
    match p.get("start_hour").and_then(ParamValue::as_f64) {
        Some(h) if h >= 0.0 => Some(h),
        _ => {
            let text = input.recording.metadata.context.get("start of the recording")?;
            let mut parts = text.trim().split(':').map(|v| v.trim().parse::<f64>());
            let hour = parts.next()?.ok()?;
            Some(hour + parts.next().and_then(Result::ok).unwrap_or(0.0) / 60.0)
        }
    }
}

/// Event times (s) whose label contains `filter` (empty = all events).
pub(crate) fn event_times(input: &RunInput, filter: &str) -> Vec<f64> {
    input
        .events
        .iter()
        .filter(|e| filter.is_empty() || e.label.to_ascii_lowercase().contains(&filter.to_ascii_lowercase()))
        .map(|e| e.time_s)
        .collect()
}

/// Facts for a sampled output derived from a channel.
pub(crate) fn facts_from_channel(base: &SignalFacts, ch: &Channel) -> SignalFacts {
    SignalFacts { fs: ch.fs, duration_s: ch.duration_s(), unit: ch.unit, signal_type: ch.signal_type, ..base.clone() }
}

/// Python literal for a parameter.
pub(crate) fn py(params: &Params, key: &str) -> String {
    params.get(key).map(ParamValue::python).unwrap_or_else(|| "None".into())
}

/// Display value for methods text.
pub(crate) fn show(params: &Params, key: &str) -> String {
    params.get(key).map(ParamValue::display).unwrap_or_else(|| "?".into())
}

pub(crate) fn fmt(v: f64) -> String {
    fiduwave_help::fmt_num(v)
}

/// A power has the square of the unit of its signal: "mV²". Nothing for arbitrary units.
pub(crate) fn squared(unit: fiduwave_signal_model::Unit) -> String {
    match unit.symbol() {
        _ if unit == fiduwave_signal_model::Unit::Au => String::new(),
        composed if composed.contains('/') => format!("({composed})²"),
        plain => format!("{plain}²"),
    }
}

/// The unit all channels share, arbitrary when they differ.
pub(crate) fn common_unit(channels: &[Channel]) -> fiduwave_signal_model::Unit {
    let first = channels.first().map(|c| c.unit).unwrap_or_default();
    if channels.iter().all(|c| c.unit == first) { first } else { fiduwave_signal_model::Unit::Au }
}

/// Several numbers for a sentence: "0.5, 40".
pub(crate) fn list(values: &[f64]) -> String {
    values.iter().map(|v| fmt(*v)).collect::<Vec<_>>().join(", ")
}
