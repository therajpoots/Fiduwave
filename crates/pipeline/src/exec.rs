//! The executor: static validity check, step-by-step run with dynamic checks, run record (E1).

use crate::blocks;
use crate::file::Pipeline;
use crate::value::{Scalar, StepOutput, Value};
use crate::{RunInput, block};
use fiduwave_rules::{DynamicFacts, Finding, Override, RuleContext, Severity, apply_overrides, evaluate};
use fiduwave_signal_model::{Channel, DataKind, Params, Recording, SignalFacts, SignalType, SourceFile, Unit};
use serde::{Deserialize, Serialize};
use std::collections::BTreeMap;
use std::sync::Arc;
use std::sync::atomic::{AtomicBool, AtomicUsize, Ordering};
use std::time::Instant;

#[derive(Debug, Clone, Default)]
pub struct RunOptions {
    /// Live (real-time) mode: zero-phase filters are blocked (GEN-006). Not used by the desktop app yet.
    pub live: bool,
    /// Set from outside to end the run: it stops before its next step.
    pub stop: Option<Arc<AtomicBool>>,
    /// Counts the finished steps, for whoever waits.
    pub done: Option<Arc<AtomicUsize>>,
}

/// How the reason of a step begins that was left out because an earlier one refused to answer.
const REFUSED_BEFORE: &str = "an earlier step refused to answer: ";

/// The error of a run that was stopped from outside.
pub const STOPPED: &str = "stopped";

/// Results for which "without limit" is an answer.
pub const CAN_BE_INFINITE: [&str; 5] = ["critical_gain", "gain_margin_db", "phase_margin_deg", "dc_gain", "cond"];

impl RunOptions {
    pub fn stopped(&self) -> bool {
        self.stop.as_ref().is_some_and(|s| s.load(Ordering::Relaxed))
    }
}

#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
#[serde(tag = "state", content = "detail", rename_all = "snake_case")]
pub enum StepStatus {
    Ok,
    Disabled,
    Skipped(String),
    Refused(String),
    Failed(String),
    Blocked,
}

#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct StepRecord {
    pub step_id: String,
    pub block_id: String,
    pub block_name: String,
    pub enabled: bool,
    pub input: String,
    pub params: Params,
    pub facts_in: SignalFacts,
    pub facts_out: SignalFacts,
    pub findings: Vec<Finding>,
    pub scalars: BTreeMap<String, Scalar>,
    pub status: StepStatus,
    pub elapsed_ms: f64,
}

#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct SoftwareInfo {
    pub name: String,
    pub version: String,
    pub os: String,
    pub arch: String,
}

impl SoftwareInfo {
    pub fn current() -> SoftwareInfo {
        SoftwareInfo {
            name: "Fiduwave".into(),
            version: env!("CARGO_PKG_VERSION").into(),
            os: std::env::consts::OS.into(),
            arch: std::env::consts::ARCH.into(),
        }
    }
}

#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct RecordingInfo {
    pub id: String,
    pub source: Option<SourceFile>,
    pub channel: String,
    pub signal_type: SignalType,
    pub unit: Unit,
    pub fs: f64,
    pub n_samples: usize,
    pub duration_s: f64,
}

#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct TargetValue {
    pub key: String,
    pub label: String,
    pub value: f64,
    pub unit: String,
}

/// Full provenance of one run (E1).
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct RunRecord {
    pub started_at: String,
    pub software: SoftwareInfo,
    pub pipeline_name: String,
    pub pipeline_hash: String,
    pub pipeline_toml: String,
    pub recording: RecordingInfo,
    pub steps: Vec<StepRecord>,
    /// Every scalar output, keyed `step_id.name`.
    pub outputs: BTreeMap<String, Scalar>,
    pub target: Option<TargetValue>,
    pub kept_pct: Option<f64>,
    pub findings: Vec<Finding>,
    pub overrides: Vec<Override>,
    /// Set when the run was refused before or during execution (F9).
    pub refused: Option<String>,
    /// Why there is no main result although a step should give one: that step failed.
    #[serde(default)]
    pub missing: Option<String>,
    pub methods_text: String,
    /// `(statement, holds)` when the pipeline declares a conclusion.
    pub conclusion: Option<(String, bool)>,
    pub elapsed_ms: f64,
}

impl RunRecord {
    pub fn blocks(&self) -> Vec<&Finding> {
        self.findings.iter().filter(|f| f.severity == Severity::Block).collect()
    }
    pub fn warnings(&self) -> Vec<&Finding> {
        self.findings.iter().filter(|f| f.severity == Severity::Warn).collect()
    }
    pub fn notes(&self) -> Vec<&Finding> {
        self.findings.iter().filter(|f| f.severity == Severity::Note).collect()
    }
    pub fn to_json(&self) -> String {
        serde_json::to_string_pretty(self).unwrap_or_default()
    }

    /// The numbers of one step as `(readable name, "step_id.name", number)`, in the order in which its
    /// block names them.
    pub fn numbers_of<'a>(&self, step: &'a StepRecord) -> Vec<(String, String, &'a Scalar)> {
        let def = block(&step.block_id);
        let numbers: Vec<(&String, &Scalar)> = match def {
            Some(d) => d.in_order(&step.scalars),
            None => step.scalars.iter().collect(),
        };
        let names = crate::names_of(def, &numbers);
        let named = numbers.into_iter().zip(names).map(|((k, s), name)| (name, format!("{}.{k}", step.step_id), s));
        named.filter(|(_, key, _)| self.outputs.contains_key(key)).collect()
    }
}

/// Record plus the values of every step (for the timeline and robustness analysis).
#[derive(Debug, Clone)]
pub struct RunResult {
    pub record: RunRecord,
    pub outputs: BTreeMap<String, StepOutput>,
    pub input_channel: Channel,
}

/// Choose the input channel: explicit name, pipeline's channel, first channel of the first block's
/// expected type, or the first channel.
pub fn select_channel<'a>(pipeline: &Pipeline, recording: &'a Recording, channel: Option<&str>) -> Result<&'a Channel, String> {
    if recording.channels.is_empty() {
        return Err("the recording has no channels".into());
    }
    if let Some(name) = channel.or(pipeline.pipeline.channel.as_deref()) {
        return recording.channel(name).ok_or_else(|| {
            format!("channel '{name}' not found; available: {}", recording.channels.iter().map(|c| c.name.as_str()).collect::<Vec<_>>().join(", "))
        });
    }
    // the first step that belongs to a signal says which one, unless it picks a channel of its own
    let takes_input = |s: &crate::Step| {
        let mut now = s;
        for _ in 0..pipeline.steps.len() {
            if now.block == "source.channel" {
                return false;
            }
            match pipeline.step(&now.input) {
                Some(before) => now = before,
                None => return true,
            }
        }
        false
    };
    let first = pipeline.steps.iter().filter(|s| takes_input(s)).find(|s| !signals_of(&s.block).is_empty()).map_or("", |s| s.block.as_str());
    let best = |t: SignalType| {
        let mut all = recording.channels.iter().filter(|c| c.signal_type == t);
        all.clone().find(|c| made_for(first, c)).or_else(|| all.next())
    };
    Ok(signals_of(first).iter().find_map(|t| best(*t)).unwrap_or(&recording.channels[0]))
}

/// A force plate gives six forces and moments and the place where the weight stands. Which of them a
/// step was made for tells the unit or the name.
fn made_for(block_id: &str, c: &Channel) -> bool {
    let name = c.name.to_lowercase();
    match block_id {
        "motion.balance" => c.unit.dimension() == fiduwave_signal_model::Dimension::Length || name.starts_with("cop"),
        "motion.jump" => name.ends_with('z') || name.contains("vert"),
        _ => true,
    }
}

/// The kinds of signal a block was made for, the best one first; empty for general blocks.
pub fn signals_of(block_id: &str) -> &'static [SignalType] {
    use SignalType::*;
    match block_id {
        "resp.volumes" | "resp.spirometry" => return &[Airflow],
        "resp.capnogram" => return &[Capnogram],
        "resp.desaturation" => return &[OxygenSaturation],
        "eye.blinks" => return &[Eog, Eeg],
        "eye.saccades" => return &[Gaze, Eog],
        "eye.pupil" => return &[Pupil],
        "motion.balance" | "motion.jump" => return &[Force],
        "sleep.night" => return &[Eeg, SleepStage],
        "sleep.wrist" => return &[Activity],
        _ => {}
    }
    match block_id.split('.').next().unwrap_or("") {
        "ecg" => &[Ecg],
        "hrv" => &[RrIntervals, Ecg],
        "ppg" => &[Ppg],
        "emg" => &[Emg],
        "eeg" | "bci" => &[Eeg],
        "spikes" | "ieeg" => &[Neural],
        "eda" => &[Eda],
        "resp" => &[Respiration, Airflow],
        "motion" => &[Accelerometer],
        "bp" => &[BloodPressure],
        "icg" => &[Impedance],
        "rhythm" => &[Activity, Temperature],
        "glucose" => &[Glucose],
        "stomach" => &[Egg],
        "fnirs" => &[Fnirs],
        "fmri" => &[Bold],
        "lung" => &[LungSound],
        "pcg" => &[HeartSound],
        _ => &[],
    }
}

pub(crate) fn compatible(block_input: DataKind, facts_kind: DataKind) -> bool {
    block_input == DataKind::Any
        // what a script gives is only known once it has run
        || facts_kind == DataKind::Any
        || block_input == facts_kind
        || (block_input == DataKind::RrIntervals && facts_kind == DataKind::Peaks)
        || (block_input == DataKind::Peaks && facts_kind == DataKind::RrIntervals)
        // filtering blocks carry their filter design beside the filtered signal
        || (block_input == DataKind::Filter && facts_kind == DataKind::Samples)
}

/// Producer step id for `input` following disabled steps back to an enabled one (or "input").
fn resolve_producer(pipeline: &Pipeline, input: &str) -> String {
    let mut cur = input.to_string();
    loop {
        if cur == "input" {
            return cur;
        }
        match pipeline.step(&cur) {
            Some(s) if !s.enabled => cur = s.input.clone(),
            _ => return cur,
        }
    }
}

/// Blocks that make `needs` out of `gets`, the usual ones first: what to put before a step that
/// cannot use its input.
pub fn bridges(needs: DataKind, gets: DataKind, signal: SignalType, has_images: bool) -> Vec<&'static crate::BlockDef> {
    let usual: &[&str] = match (needs, signal) {
        (DataKind::Spectrum, _) => &["spectrum.welch_full", "spectrum.multitaper", "fft.spectrum"],
        (DataKind::Peaks | DataKind::RrIntervals, SignalType::Ecg) => &["ecg.rpeaks", "ecg.detect"],
        (DataKind::Peaks | DataKind::RrIntervals, SignalType::Ppg) => &["ppg.pulses"],
        (DataKind::Peaks | DataKind::RrIntervals, SignalType::Respiration) => &["resp.breaths"],
        (DataKind::Peaks | DataKind::RrIntervals, SignalType::HeartSound) => &["pcg.s1s2"],
        (DataKind::Peaks | DataKind::RrIntervals, SignalType::BloodPressure) => &["bp.beats"],
        (DataKind::Peaks | DataKind::RrIntervals, SignalType::Neural) => &["spikes.detect", "ieeg.ripples"],
        (DataKind::Peaks | DataKind::RrIntervals, SignalType::Accelerometer) => &["motion.steps", "peaks.general"],
        (DataKind::Peaks | DataKind::RrIntervals, SignalType::Eog | SignalType::Gaze) => &["eye.saccades", "eye.blinks"],
        (DataKind::Peaks | DataKind::RrIntervals, SignalType::Capnogram) => &["resp.capnogram"],
        (DataKind::Peaks | DataKind::RrIntervals, _) => &["peaks.general"],
        (DataKind::Matrix, _) if has_images => &["mri.slice"],
        (DataKind::Matrix, _) => &["timefreq.spectrogram", "timefreq.cwt", "math.segment"],
        (DataKind::Multi, _) => &["source.all_channels", "timefreq.dwt"],
        (DataKind::Samples, _) => &["multi.select", "ecg.heart_rate", "source.channel"],
        (DataKind::Filter, _) => &["zdomain.filter_design"],
        _ => &[],
    };
    usual.iter().filter_map(|id| block(id)).filter(|b| compatible(b.input, gets) && compatible(needs, b.output)).collect()
}

struct Plan {
    /// Why this step cannot run at all: it cannot use what its input gives.
    misfit: Option<String>,
    step_index: usize,
    producer: String,
    params: Params,
    facts_in: SignalFacts,
    facts_out: SignalFacts,
    findings: Vec<Finding>,
}

/// Static validity check (F1): propagate facts through `guarantees` and evaluate every rule.
fn plan(pipeline: &Pipeline, recording: &Recording, channel: &Channel, opts: &RunOptions) -> Result<Vec<Plan>, String> {
    pipeline.validate()?;
    let mut facts_by_step: BTreeMap<String, SignalFacts> = BTreeMap::new();
    let input_facts = channel.facts(&recording.metadata);
    let mut plans = Vec::new();
    for (index, step) in pipeline.steps.iter().enumerate() {
        let def = block(&step.block).ok_or_else(|| format!("unknown block {}", step.block))?;
        let producer = resolve_producer(pipeline, &step.input);
        let facts_in =
            if producer == "input" { input_facts.clone() } else { facts_by_step.get(&producer).cloned().unwrap_or_else(|| input_facts.clone()) };
        if !step.enabled {
            facts_by_step.insert(step.id.clone(), facts_in.clone());
            plans.push(Plan {
                misfit: None,
                step_index: index,
                producer,
                params: def.resolve_params(&step.params),
                facts_in: facts_in.clone(),
                facts_out: facts_in,
                findings: Vec::new(),
            });
            continue;
        }
        let params = def.resolve_params(&step.params);
        // the other steps run all the same; those behind this one are checked against its promise
        if !compatible(def.input, facts_in.kind) {
            let misfit = crate::file::Misfit { step: step.id.clone(), needs: def.input, from: step.input.clone(), gets: facts_in.kind };
            let kind = if def.gives_anything() {
                DataKind::Any
            } else if def.output == DataKind::Any {
                facts_in.kind
            } else {
                def.output
            };
            let facts_out = SignalFacts { kind, ..facts_in.clone() };
            facts_by_step.insert(step.id.clone(), facts_out.clone());
            plans.push(Plan { misfit: Some(misfit.reason()), step_index: index, producer, params, facts_in, facts_out, findings: Vec::new() });
            continue;
        }
        let downstream = pipeline.downstream_blocks(&step.id);
        let ctx = RuleContext {
            step_id: &step.id,
            block_id: &step.block,
            params: &params,
            input: &facts_in,
            metadata: &recording.metadata,
            downstream: &downstream,
            live: opts.live,
            dynamic: None,
        };
        let mut findings = evaluate(&ctx);
        apply_overrides(&mut findings, &pipeline.overrides);
        let mut facts_out = (def.guarantees)(&facts_in, &params);
        // a step that picks another channel goes on with the facts of that channel
        let picked = Some(step)
            .filter(|s| s.block == "source.channel")
            .and_then(|_| params.get("other_channel"))
            .and_then(|v| v.as_str())
            .and_then(|name| recording.channel(name));
        // a block that declares what it gives, gives that; the others keep the kind of the input
        if let Some(c) = picked {
            facts_out = c.facts(&recording.metadata);
        } else if def.gives_anything() {
            facts_out.kind = DataKind::Any;
        } else if def.output != DataKind::Any {
            facts_out.kind = def.output;
        }
        facts_by_step.insert(step.id.clone(), facts_out.clone());
        plans.push(Plan { misfit: None, step_index: index, producer, params, facts_in, facts_out, findings });
    }
    Ok(plans)
}

/// Static check only (no computation). Returns all findings.
pub fn check(pipeline: &Pipeline, recording: &Recording, channel: Option<&str>) -> Result<Vec<Finding>, String> {
    let ch = select_channel(pipeline, recording, channel)?;
    let plans = plan(pipeline, recording, ch, &RunOptions::default())?;
    let misfits: Vec<String> =
        plans.iter().filter_map(|p| p.misfit.as_ref().map(|why| format!("step '{}' {why}", pipeline.steps[p.step_index].id))).collect();
    if !misfits.is_empty() {
        return Err(misfits.join("; "));
    }
    Ok(plans.into_iter().flat_map(|p| p.findings).collect())
}

fn merge_dynamic(global: &DynamicFacts, local: &DynamicFacts) -> DynamicFacts {
    DynamicFacts {
        duration_s: local.duration_s.or(global.duration_s),
        n_intervals: local.n_intervals.or(global.n_intervals),
        corrected_pct: local.corrected_pct.or(global.corrected_pct),
        kept_pct: local.kept_pct.or(global.kept_pct),
        rhythm: local.rhythm.or(global.rhythm),
        breathing_hz: local.breathing_hz.or(global.breathing_hz),
        mains_estimate_hz: local.mains_estimate_hz.or(global.mains_estimate_hz),
        rr_min_ms: local.rr_min_ms.or(global.rr_min_ms),
        rr_max_ms: local.rr_max_ms.or(global.rr_max_ms),
        ectopic_fraction: local.ectopic_fraction.or(global.ectopic_fraction),
        alerts: local.alerts.clone(),
    }
}

/// A channel as it goes into a step: a curve, or a list of the times between heartbeats.
pub fn value_of(ch: &Channel) -> Value {
    if !ch.is_intervals() {
        return Value::Signal(ch.clone());
    }
    let k = ch.unit.conversion_factor(fiduwave_signal_model::Unit::Millisecond).unwrap_or(1.0);
    let intervals: Vec<f64> = ch.data.iter().filter(|v| v.is_finite()).map(|v| v * k).collect();
    let mut series = fiduwave_biosignal::hrv::RrSeries::from_intervals(&intervals);
    series.t_s.iter_mut().for_each(|t| *t += ch.start_s);
    Value::Rr(series)
}

/// Steps that may see missing samples: they repair, cut, show or count them.
const TAKES_MISSING: &[&str] = &[
    "math.fill_gaps",
    "math.crop",
    "math.outliers",
    "math.outliers_more",
    "quality.missing_map",
    "quality.index",
    "quality.artifacts",
    "multi.select",
    "preprocess.units",
    "plot.signal",
    "script.matlab",
    "eye.pupil",
    "resp.desaturation",
    "glucose.metrics",
    "rhythm.cosinor",
    "rhythm.rest_activity",
];

/// Steps that take any kind of value but calculate with every sample of it.
const NEEDS_EVERY_SAMPLE: &[&str] = &[
    "coupling.connectivity",
    "decomp.pca",
    "decomp.ica",
    "decomp.ica_clean",
    "decomp.nmf",
    "eeg.microstates",
    "eeg.bad_channels",
    "eeg.topography",
    "bci.motor_imagery",
    "bci.flicker",
    "emg.synergies",
    "motion.strength",
    "motion.activity",
    "motion.tremor",
    "motion.posture",
    "preprocess.rereference",
    "audio.loudness_bs1770",
    "stats.cluster",
    "stats.factor_analysis",
    "transform.more",
];

/// Why this input cannot be used: one missing sample would spread through a filter or a spectrum
/// and turn the result into nonsense, so the step refuses instead of guessing.
fn missing_samples(def: &crate::BlockDef, value: &Value) -> Option<String> {
    let looks_at_every_sample = def.input != crate::DataKind::Any || NEEDS_EVERY_SAMPLE.contains(&def.id);
    if !looks_at_every_sample || TAKES_MISSING.contains(&def.id) {
        return None;
    }
    let check = |c: &Channel| -> Option<String> {
        let first = c.data.iter().position(|v| !v.is_finite())?;
        let missing = c.data.iter().filter(|v| !v.is_finite()).count();
        Some(format!(
            "'{}' has {} ({:.3} s in total, the first at {:.3} s). Put 'Fill gaps (with limits)' or 'Crop in time' before this step.",
            c.name,
            fiduwave_help::count(missing, "missing sample"),
            missing as f64 / c.fs,
            c.start_s + first as f64 / c.fs
        ))
    };
    match value {
        Value::Signal(c) => check(c),
        Value::Multi(all) => all.iter().find_map(check),
        _ => None,
    }
}

/// Run a pipeline on one channel of a recording.
pub fn run(pipeline: &Pipeline, recording: &Recording, channel: Option<&str>, opts: &RunOptions) -> Result<RunResult, String> {
    let t0 = Instant::now();
    let ch = select_channel(pipeline, recording, channel)?;
    let plans = plan(pipeline, recording, ch, opts)?;
    let mut record = RunRecord {
        started_at: crate::timefmt::now_iso(),
        software: SoftwareInfo::current(),
        pipeline_name: pipeline.pipeline.name.clone(),
        pipeline_hash: pipeline.hash(),
        pipeline_toml: pipeline.to_toml(),
        recording: RecordingInfo {
            id: recording.id.clone(),
            source: recording.source.clone(),
            channel: ch.name.clone(),
            signal_type: ch.signal_type,
            unit: ch.unit,
            fs: ch.fs,
            n_samples: ch.len(),
            duration_s: ch.duration_s(),
        },
        steps: Vec::new(),
        outputs: BTreeMap::new(),
        target: None,
        kept_pct: None,
        findings: Vec::new(),
        overrides: pipeline.overrides.clone(),
        refused: None,
        missing: None,
        methods_text: String::new(),
        conclusion: None,
        elapsed_ms: 0.0,
    };

    // a rule that forbids a step on which the main result rests stops the run before any computation;
    // a side branch is refused alone, and the others give their results
    let static_blocked: Vec<&Finding> = plans.iter().flat_map(|p| p.findings.iter()).filter(|f| f.blocks_run()).collect();
    if static_blocked.iter().any(|f| pipeline.main_rests_on(&f.step_id)) {
        let reasons: Vec<String> = static_blocked.iter().map(|f| format!("{} ({}): {}", f.rule_id, f.step_id, f.message)).collect();
        record.refused = Some(format!("blocked before running: {}", reasons.join(" | ")));
        for p in &plans {
            let step = &pipeline.steps[p.step_index];
            let def = block(&step.block).unwrap();
            record.steps.push(StepRecord {
                step_id: step.id.clone(),
                block_id: step.block.clone(),
                block_name: def.name.into(),
                enabled: step.enabled,
                input: step.input.clone(),
                params: p.params.clone(),
                facts_in: p.facts_in.clone(),
                facts_out: p.facts_out.clone(),
                findings: p.findings.clone(),
                scalars: BTreeMap::new(),
                status: if step.enabled { StepStatus::Blocked } else { StepStatus::Disabled },
                elapsed_ms: 0.0,
            });
            record.findings.extend(p.findings.iter().cloned());
        }
        record.methods_text = crate::methods::paragraph(pipeline, &record);
        record.elapsed_ms = t0.elapsed().as_secs_f64() * 1000.0;
        return Ok(RunResult { record, outputs: BTreeMap::new(), input_channel: ch.clone() });
    }

    let mut outputs: BTreeMap<String, StepOutput> = BTreeMap::new();
    let mut global_dynamic = DynamicFacts::default();
    // mains estimate from the raw input for GEN-010
    if let Some(g) = fiduwave_io::guess::guess_mains_hz(recording) {
        global_dynamic.mains_estimate_hz = Some(g.value);
    }
    let input_facts = ch.facts(&recording.metadata);

    for p in &plans {
        if opts.stopped() {
            return Err(STOPPED.into());
        }
        if let Some(done) = &opts.done {
            done.store(p.step_index, Ordering::Relaxed);
        }
        let step = &pipeline.steps[p.step_index];
        let def = block(&step.block).unwrap();
        let mut rec = StepRecord {
            step_id: step.id.clone(),
            block_id: step.block.clone(),
            block_name: def.name.into(),
            enabled: step.enabled,
            input: step.input.clone(),
            params: p.params.clone(),
            facts_in: p.facts_in.clone(),
            facts_out: p.facts_out.clone(),
            findings: p.findings.clone(),
            scalars: BTreeMap::new(),
            status: StepStatus::Ok,
            elapsed_ms: 0.0,
        };
        if !step.enabled {
            rec.status = StepStatus::Disabled;
            record.steps.push(rec);
            continue;
        }
        if let Some(why) = &p.misfit {
            rec.status = StepStatus::Failed(why.clone());
            record.steps.push(rec);
            continue;
        }
        let ts = Instant::now();
        // input value
        let (value, facts_in): (Value, SignalFacts) = if p.producer == "input" {
            (value_of(ch), input_facts.clone())
        } else {
            match outputs.get(&p.producer) {
                // a block that wants a filter design takes the design that a filtering block
                // carries beside its filtered signal (its `extra`)
                Some(o) if def.input == DataKind::Filter && !matches!(o.value, Value::Filter(_)) && matches!(o.extra, Some(Value::Filter(_))) => {
                    (o.extra.clone().unwrap(), o.facts.clone())
                }
                Some(o) => (o.value.clone(), o.facts.clone()),
                None => {
                    rec.status = StepStatus::Skipped(format!("input step '{}' produced nothing", p.producer));
                    record.steps.push(rec);
                    continue;
                }
            }
        };
        if let Value::Refused { reason } = &value {
            rec.status = StepStatus::Skipped(format!("{REFUSED_BEFORE}{reason}"));
            record.steps.push(rec);
            continue;
        }
        // nearest upstream sampled signal
        let source_signal: Option<Channel> = {
            let mut cur = p.producer.clone();
            let mut found: Option<Channel> = None;
            loop {
                if cur == "input" {
                    // behind a list of intervals there is no curve that a step could look at
                    found = (!ch.is_intervals()).then(|| ch.clone());
                    break;
                }
                if let Some(o) = outputs.get(&cur) {
                    if let Value::Signal(c) = &o.value {
                        found = Some(c.clone());
                        break;
                    }
                }
                match pipeline.step(&cur) {
                    Some(s) => cur = resolve_producer(pipeline, &s.input),
                    None => break,
                }
            }
            found
        };
        let mut facts_in = facts_in;
        facts_in.kept_pct = facts_in.kept_pct.or(global_dynamic.kept_pct);
        facts_in.breathing_hz = facts_in.breathing_hz.or(global_dynamic.breathing_hz);
        facts_in.mains_estimate_hz = global_dynamic.mains_estimate_hz;
        // second input: another step's output named by the `second_input` parameter
        let second_id = p.params.get("second_input").and_then(|v| v.as_str()).unwrap_or("").to_string();
        let second_value: Option<Value> = if second_id.is_empty() {
            None
        } else if second_id == "input" {
            Some(value_of(ch))
        } else {
            match outputs.get(&second_id) {
                Some(o) => Some(o.value.clone()),
                None => {
                    rec.status = StepStatus::Skipped(format!(
                        "second input '{second_id}' has not produced a value (it must be an enabled step before this one)"
                    ));
                    record.steps.push(rec);
                    continue;
                }
            }
        };
        // the plan knew only what the steps before promise; now the true input is there, and the rules
        // look at it once more
        let downstream = pipeline.downstream_blocks(&step.id);
        let ctx = RuleContext {
            step_id: &step.id,
            block_id: &step.block,
            params: &p.params,
            input: &facts_in,
            metadata: &recording.metadata,
            downstream: &downstream,
            live: opts.live,
            dynamic: None,
        };
        rec.findings = evaluate(&ctx);
        apply_overrides(&mut rec.findings, &pipeline.overrides);
        rec.facts_in = facts_in.clone();
        let refused: Vec<String> = rec.findings.iter().filter(|f| f.blocks_run()).map(|f| format!("{}: {}", f.rule_id, f.message)).collect();
        if !refused.is_empty() {
            let reason = refused.join(" | ");
            rec.status = StepStatus::Refused(reason.clone());
            outputs.insert(step.id.clone(), StepOutput::new(Value::Refused { reason }, facts_in));
            record.steps.push(rec);
            continue;
        }
        let mut known_events: Vec<fiduwave_signal_model::Event> = recording.events.clone();
        for o in outputs.values() {
            known_events.extend(o.events.iter().cloned());
        }
        let input = RunInput {
            value: &value,
            facts: &facts_in,
            recording,
            source_signal: source_signal.as_ref(),
            second: second_value.as_ref(),
            from: [&step.input, &second_id],
            events: &known_events,
        };
        if let Some(reason) = missing_samples(def, &value).or_else(|| second_value.as_ref().and_then(|v| missing_samples(def, v))) {
            rec.status = StepStatus::Refused(reason.clone());
            rec.elapsed_ms = ts.elapsed().as_secs_f64() * 1000.0;
            outputs.insert(step.id.clone(), StepOutput::new(Value::Refused { reason }, facts_in.clone()));
            record.steps.push(rec);
            continue;
        }
        // a fault inside one block must not take the program or the other steps with it
        let outcome = std::panic::catch_unwind(std::panic::AssertUnwindSafe(|| (def.run)(&input, &p.params))).unwrap_or_else(|fault| {
            let what = fault.downcast_ref::<String>().map(String::as_str).or_else(|| fault.downcast_ref::<&str>().copied()).unwrap_or("no details");
            Err(format!("a fault inside this block stopped it ({what}). Please report it with your settings."))
        });
        match outcome {
            Err(e) => {
                rec.status = StepStatus::Failed(e);
                rec.elapsed_ms = ts.elapsed().as_secs_f64() * 1000.0;
                record.steps.push(rec);
            }
            Ok(mut out) => {
                out.facts.kind = out.value.kind();
                let of_value = if let Value::Scalars(m) = &mut out.value { Some(m) } else { None };
                for (key, s) in std::iter::once(&mut out.scalars).chain(of_value).flatten() {
                    if s.unit.is_empty() {
                        s.unit = crate::unit_from_signal(def.id, key, &value, &p.params).unwrap_or_else(|| crate::unit_of(key, &s.help_id).into());
                    }
                    // the level of silence or the largest of no values is no number; the gain of an
                    // integrator is
                    if s.value.is_infinite() && !CAN_BE_INFINITE.contains(&key.as_str()) {
                        s.value = f64::NAN;
                    }
                }
                // a figure that an analysis step draws of its own result carries the name of the step
                for axes in out.plots.iter_mut().filter(|a| a.figure.is_empty()) {
                    axes.figure = format!("{}: {}", def.name.split(" (").next().unwrap_or(def.name), step.id);
                }
                // dynamic rules
                let merged = merge_dynamic(&global_dynamic, &out.dynamic);
                let ctx = RuleContext {
                    step_id: &step.id,
                    block_id: &step.block,
                    params: &p.params,
                    input: &facts_in,
                    metadata: &recording.metadata,
                    downstream: &downstream,
                    live: opts.live,
                    dynamic: Some(&merged),
                };
                let mut dyn_findings = evaluate(&ctx);
                apply_overrides(&mut dyn_findings, &pipeline.overrides);
                let refused: Vec<String> = dyn_findings.iter().filter(|f| f.blocks_run()).map(|f| format!("{}: {}", f.rule_id, f.message)).collect();
                rec.findings.extend(dyn_findings);
                global_dynamic = merged;
                if !refused.is_empty() {
                    let reason = refused.join(" | ");
                    out.value = Value::Refused { reason: reason.clone() };
                    out.scalars.clear();
                    out.plots.clear();
                    rec.status = StepStatus::Refused(reason);
                } else {
                    rec.scalars = out.scalars.clone();
                    for (k, s) in &out.scalars {
                        record.outputs.insert(format!("{}.{}", step.id, k), s.clone());
                    }
                }
                rec.facts_out = out.facts.clone();
                rec.elapsed_ms = ts.elapsed().as_secs_f64() * 1000.0;
                record.steps.push(rec);
                outputs.insert(step.id.clone(), out);
            }
        }
    }
    record.findings = record.steps.iter().flat_map(|s| s.findings.iter().cloned()).collect();
    record.kept_pct = global_dynamic.kept_pct;
    // the main result: the one that was chosen, else the first number of the step the pipeline leads
    // to; only a script may turn out to give no numbers at all
    let chosen = pipeline.pipeline.target.as_deref();
    let done = |id: &str| record.steps.iter().find(|s| s.step_id == id);
    let failed = |s: &StepRecord| {
        matches!(&s.status, StepStatus::Failed(_)) || matches!(&s.status, StepStatus::Skipped(why) if !why.starts_with(REFUSED_BEFORE))
    };
    let main = match chosen {
        Some(t) => t.split('.').next().and_then(done),
        // a refusal is an answer; a step that failed is not, and another one may stand for the run
        None => {
            let steps: Vec<&StepRecord> = pipeline
                .main_steps()
                .into_iter()
                .filter_map(|s| done(&s.id))
                .filter(|s| s.status != StepStatus::Ok || !s.scalars.is_empty())
                .collect();
            steps.iter().find(|s| !failed(s)).or(steps.first()).copied()
        }
    };
    if let Some(done) = main {
        let first = || {
            let numbers = crate::block(&done.block_id)?.in_order(&done.scalars);
            let best = numbers
                .iter()
                .find(|(k, v)| crate::is_result(k) && v.value.is_finite())
                .or_else(|| numbers.iter().find(|(_, v)| v.value.is_finite()))?;
            Some(format!("{}.{}", done.step_id, best.0))
        };
        let key = chosen.map(str::to_string).or_else(first);
        match (key.and_then(|k| record.outputs.get_key_value(&k)), &done.status) {
            (Some((k, s)), _) => record.target = Some(TargetValue { key: k.clone(), label: s.label.clone(), value: s.value, unit: s.unit.clone() }),
            (None, StepStatus::Refused(r)) => record.refused = Some(r.clone()),
            (None, StepStatus::Skipped(why)) if why.starts_with(REFUSED_BEFORE) => record.refused = Some(why[REFUSED_BEFORE.len()..].to_string()),
            (None, StepStatus::Failed(why) | StepStatus::Skipped(why)) => {
                record.missing = Some(format!("step '{}' ({}): {why}", done.step_id, done.block_name))
            }
            (None, _) => {}
        }
    }
    if let Some(c) = &pipeline.conclusion {
        if let Some(s) = record.outputs.get(&c.output) {
            record.conclusion = Some((c.text(), c.holds(s.value)));
        }
    }
    record.methods_text = crate::methods::paragraph(pipeline, &record);
    record.elapsed_ms = t0.elapsed().as_secs_f64() * 1000.0;
    Ok(RunResult { record, outputs, input_channel: ch.clone() })
}

/// Live-value variables for help templates of a step (L3).
pub fn help_vars(block_id: &str, params: &Params, facts: &SignalFacts) -> std::collections::HashMap<String, String> {
    let mut v: Vec<(String, String)> = blocks::filters::help_vars(block_id, params, facts);
    v.push(("duration_s".into(), fiduwave_help::fmt_num(facts.duration_s)));
    v.push(("n_intervals".into(), facts.n_intervals.map(|n| n.to_string()).unwrap_or_else(|| "?".into())));
    v.push(("corrected_pct".into(), facts.corrected_beats_pct.map(fiduwave_help::fmt_num).unwrap_or_else(|| "?".into())));
    v.push(("breathing_hz".into(), facts.breathing_hz.map(fiduwave_help::fmt_num).unwrap_or_else(|| "?".into())));
    v.push(("breaths_per_min".into(), facts.breathing_hz.map(|b| fiduwave_help::fmt_num(b * 60.0)).unwrap_or_else(|| "?".into())));
    let fs = facts.fs;
    if let Some(w) = params.get("window_s").and_then(|p| p.as_f64()) {
        v.push(("window_samples".into(), ((w * fs).round() as i64).to_string()));
        v.push(("resolution_hz".into(), fiduwave_help::fmt_num(1.0 / w)));
    }
    if let Some(w) = params.get("welch_window_s").and_then(|p| p.as_f64()) {
        v.push(("resolution_hz".into(), fiduwave_help::fmt_num(1.0 / w)));
    }
    if let Some(o) = params.get("overlap").and_then(|p| p.as_f64()) {
        v.push(("overlap_pct".into(), fiduwave_help::fmt_num(100.0 * o)));
    }
    v.into_iter().collect()
}
