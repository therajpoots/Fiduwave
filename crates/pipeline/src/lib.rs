//! Pipelines: blocks, pipeline files, the executor with validity checks, run records,
//! Python export, methods text and shipped templates.

pub mod blocks;
pub use fiduwave_dsp::colormap;
pub mod exec;
pub mod export;
pub mod file;
mod fit;
pub mod methods;
pub mod script_figures;
pub mod templates;
pub mod timefmt;
pub mod value;

pub use exec::{RunOptions, RunRecord, RunResult, STOPPED, StepRecord, StepStatus, bridges, check, run, select_channel, signals_of};
pub use file::{Conclusion, Misfit, Pipeline, PipelineMeta, Step};
pub use value::{
    Figure, FilterDesign, Matrix, MatrixKind, PlotAxes, PlotSeries, PlotStyle, Scalar, SeriesKind, StepOutput, Ticks, Value, decimate_series,
};

pub use fiduwave_signal_model::DataKind;
use fiduwave_signal_model::{ParamValue, Params, Recording, SignalFacts};
use std::sync::OnceLock;

#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash)]
pub enum Category {
    Filter,
    Preprocess,
    Spectrum,
    Transform,
    TimeFrequency,
    Decomposition,
    Math,
    Generator,
    Statistics,
    Coupling,
    Quality,
    Ecg,
    Hrv,
    Ppg,
    Emg,
    Eeg,
    Eda,
    Respiration,
    Audio,
    LungSound,
    HeartSound,
    Fnirs,
    Fmri,
    Neurons,
    Eyes,
    Movement,
    Circulation,
    Sleep,
    Metabolism,
    Plot,
    Measure,
    Wavelet,
    Control,
    Image,
    Script,
    General,
}

impl Category {
    /// In the order of the lists: general tools, then the body from the brain to the metabolism.
    pub const ALL: [Category; 36] = [
        Category::Generator,
        Category::Filter,
        Category::Preprocess,
        Category::Quality,
        Category::Math,
        Category::Transform,
        Category::Spectrum,
        Category::TimeFrequency,
        Category::Decomposition,
        Category::Statistics,
        Category::Coupling,
        Category::Eeg,
        Category::Neurons,
        Category::Fnirs,
        Category::Fmri,
        Category::Eyes,
        Category::Emg,
        Category::Movement,
        Category::Ecg,
        Category::Hrv,
        Category::Ppg,
        Category::Circulation,
        Category::HeartSound,
        Category::Respiration,
        Category::LungSound,
        Category::Audio,
        Category::Sleep,
        Category::Eda,
        Category::Metabolism,
        Category::Plot,
        Category::Measure,
        Category::Wavelet,
        Category::Control,
        Category::Image,
        Category::Script,
        Category::General,
    ];

    pub fn label(&self) -> &'static str {
        match self {
            Category::Filter => "Filters",
            Category::Preprocess => "Preprocessing",
            Category::Spectrum => "Spectra",
            Category::Transform => "Transforms & z-domain",
            Category::TimeFrequency => "Time and frequency",
            Category::Decomposition => "Decomposition",
            Category::Math => "Math & interpolation",
            Category::Generator => "Signal generators",
            Category::Statistics => "Statistics & agreement",
            Category::Coupling => "Coupling & connectivity",
            Category::Quality => "Quality & artifacts",
            Category::Ecg => "ECG",
            Category::Hrv => "HRV",
            Category::Ppg => "PPG",
            Category::Emg => "EMG",
            Category::Eeg => "EEG",
            Category::Eda => "EDA",
            Category::Respiration => "Respiration",
            Category::Audio => "Audio & speech",
            Category::LungSound => "Lung sounds",
            Category::HeartSound => "Heart sounds (PCG)",
            Category::Fnirs => "fNIRS",
            Category::Fmri => "fMRI / MRI",
            Category::Neurons => "Nerve cells",
            Category::Eyes => "Eyes",
            Category::Movement => "Movement & gait",
            Category::Circulation => "Blood pressure & flow",
            Category::Sleep => "Sleep & daily rhythm",
            Category::Metabolism => "Glucose & stomach",
            Category::Plot => "Figures & plots",
            Category::Measure => "Measurements",
            Category::Wavelet => "Wavelets",
            Category::Control => "Control systems",
            Category::Image => "Image (MRI slices)",
            Category::Script => "MATLAB script",
            Category::General => "General",
        }
    }

    /// Which workflow tab (section 10 of the catalogue) a block belongs to.
    pub fn tab(&self) -> &'static str {
        match self {
            Category::Filter | Category::Preprocess | Category::Quality => "Clean",
            Category::Generator => "Import",
            _ => "Analyse",
        }
    }
}

/// How a parameter is edited and validated.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Default)]
pub enum ParamKind {
    #[default]
    Number,
    Choice,
    /// Free text (an expression, a list of numbers).
    Text,
    /// The id of another step whose output is a second input.
    StepRef,
    /// The name of another channel of the recording.
    ChannelRef,
    /// A file path on disk (source blocks).
    Path,
}

/// One parameter of a block: default, defensible alternatives (F2) and bounds.
#[derive(Debug, Clone)]
pub struct ParamDef {
    pub id: &'static str,
    pub default: ParamValue,
    pub alternatives: Vec<ParamValue>,
    pub min: Option<f64>,
    pub max: Option<f64>,
    /// Allowed string values; empty for numeric parameters.
    pub choices: Vec<&'static str>,
    /// Hidden in guided mode.
    pub advanced: bool,
    pub kind: ParamKind,
}

impl ParamDef {
    pub fn num(id: &'static str, default: f64, alternatives: &[f64], min: f64, max: f64) -> ParamDef {
        ParamDef {
            id,
            default: ParamValue::Float(default),
            alternatives: alternatives.iter().map(|v| ParamValue::Float(*v)).collect(),
            min: Some(min),
            max: Some(max),
            choices: Vec::new(),
            advanced: false,
            kind: ParamKind::Number,
        }
    }
    pub fn int(id: &'static str, default: i64, alternatives: &[i64], min: i64, max: i64) -> ParamDef {
        ParamDef {
            id,
            default: ParamValue::Int(default),
            alternatives: alternatives.iter().map(|v| ParamValue::Int(*v)).collect(),
            min: Some(min as f64),
            max: Some(max as f64),
            choices: Vec::new(),
            advanced: false,
            kind: ParamKind::Number,
        }
    }
    pub fn boolean(id: &'static str, default: bool, alternatives: &[bool]) -> ParamDef {
        ParamDef {
            id,
            default: ParamValue::Bool(default),
            alternatives: alternatives.iter().map(|v| ParamValue::Bool(*v)).collect(),
            min: None,
            max: None,
            choices: Vec::new(),
            advanced: false,
            kind: ParamKind::Number,
        }
    }
    pub fn choice(id: &'static str, default: &'static str, alternatives: &[&'static str], choices: &[&'static str]) -> ParamDef {
        ParamDef {
            id,
            default: ParamValue::Str(default.into()),
            alternatives: alternatives.iter().map(|v| ParamValue::Str((*v).into())).collect(),
            min: None,
            max: None,
            choices: choices.to_vec(),
            advanced: false,
            kind: ParamKind::Choice,
        }
    }
    /// Free text such as an expression or a comma-separated list.
    pub fn text(id: &'static str, default: &'static str) -> ParamDef {
        ParamDef {
            id,
            default: ParamValue::Str(default.into()),
            alternatives: Vec::new(),
            min: None,
            max: None,
            choices: Vec::new(),
            advanced: false,
            kind: ParamKind::Text,
        }
    }
    /// A second input: the id of another step (empty = none).
    pub fn step_ref(id: &'static str) -> ParamDef {
        ParamDef {
            id,
            default: ParamValue::Str(String::new()),
            alternatives: Vec::new(),
            min: None,
            max: None,
            choices: Vec::new(),
            advanced: false,
            kind: ParamKind::StepRef,
        }
    }
    /// Another channel of the recording by name (empty = none / automatic).
    pub fn channel_ref(id: &'static str) -> ParamDef {
        ParamDef {
            id,
            default: ParamValue::Str(String::new()),
            alternatives: Vec::new(),
            min: None,
            max: None,
            choices: Vec::new(),
            advanced: false,
            kind: ParamKind::ChannelRef,
        }
    }
    pub fn path(id: &'static str) -> ParamDef {
        ParamDef {
            id,
            default: ParamValue::Str(String::new()),
            alternatives: Vec::new(),
            min: None,
            max: None,
            choices: Vec::new(),
            advanced: false,
            kind: ParamKind::Path,
        }
    }
    pub fn advanced(mut self) -> ParamDef {
        self.advanced = true;
        self
    }

    /// The unit that the end of the id names: `cutoff_hz` is in Hz. Empty for a plain number.
    pub fn unit(&self) -> &'static str {
        const UNITS: [(&str, &str); 14] = [
            ("_hz", "Hz"),
            ("_fs", "Hz"),
            ("_ms", "ms"),
            ("_s", "s"),
            ("_db", "dB"),
            ("_mm", "mm"),
            ("_cm", "cm"),
            ("_nm", "nm"),
            ("_pct", "%"),
            ("_percent", "%"),
            ("_deg", "°"),
            ("_pt", "pt"),
            ("_lufs", "LUFS"),
            ("_sd", "SD"),
        ];
        let number = self.kind == ParamKind::Number && !matches!(self.default, ParamValue::Bool(_));
        UNITS.iter().find(|(end, _)| number && self.id.ends_with(end)).map_or("", |(_, unit)| unit)
    }
}

/// What a block receives when it runs.
pub struct RunInput<'a> {
    pub value: &'a Value,
    pub facts: &'a SignalFacts,
    pub recording: &'a Recording,
    /// The nearest upstream sampled signal (the detector output needs the ECG, for example).
    pub source_signal: Option<&'a fiduwave_signal_model::Channel>,
    /// The output of the step named by the block's `second_input` parameter, when set.
    pub second: Option<&'a Value>,
    /// The names of the steps that gave the two inputs.
    pub from: [&'a str; 2],
    /// Events known so far (file events plus those produced upstream).
    pub events: &'a [fiduwave_signal_model::Event],
}

impl RunInput<'_> {
    /// The input as a sampled signal, or a clear error.
    pub fn signal(&self) -> Result<&fiduwave_signal_model::Channel, String> {
        self.value.as_signal().ok_or_else(|| format!("this block needs a sampled signal, but received {}", self.value.summary()))
    }

    /// The second input as a sampled signal: the `second_input` step, else the `other_channel`
    /// of the recording, else an error naming both options.
    pub fn second_signal(&self, params: &Params) -> Result<fiduwave_signal_model::Channel, String> {
        if let Some(v) = self.second {
            if let Some(c) = v.as_signal() {
                return Ok(c.clone());
            }
            return Err(format!("the second input must be a signal, but it is {}", v.summary()));
        }
        let name = params.get("other_channel").and_then(|v| v.as_str()).unwrap_or("");
        if !name.is_empty() {
            return self.recording.channel(name).cloned().ok_or_else(|| format!("channel '{name}' is not in the recording"));
        }
        Err("choose a second input: set 'second_input' to another step, or 'other_channel' to a channel of the recording".into())
    }

    /// Channels of the recording matching a type, or all channels when `t` is `None`.
    pub fn channels_of(&self, t: Option<fiduwave_signal_model::SignalType>) -> Vec<fiduwave_signal_model::Channel> {
        self.recording.channels.iter().filter(|c| t.map(|tt| c.signal_type == tt).unwrap_or(true)).cloned().collect()
    }
}

/// The names of the results of a step. Several numbers may share one explanation (formant 1, 2, 3):
/// then the part of the key that differs tells them apart. A script names its numbers itself. Units
/// are left out, because they stand beside the values.
pub fn names_of(def: Option<&BlockDef>, scalars: &[(&String, &Scalar)]) -> Vec<String> {
    let entry = |s: &Scalar| fiduwave_help::HelpRegistry::builtin().get(&s.help_id);
    let own_names = def.is_some_and(|d| d.category == Category::Script);
    scalars
        .iter()
        .map(|(key, s)| {
            let Some(e) = entry(s).filter(|_| !own_names) else { return key.replace('_', " ") };
            let name = fiduwave_help::plain_name(&e.name, &s.unit);
            let family: Vec<&str> = scalars.iter().filter(|(_, other)| entry(other).is_some_and(|o| o.id == e.id)).map(|(k, _)| k.as_str()).collect();
            if family.len() > 1 { format!("{name}: {}", distinct_part(key, &family)) } else { name.to_string() }
        })
        .collect()
}

/// The words of a key that its family does not share: `2` for `formant_2_hz` beside `formant_1_hz`.
fn distinct_part(key: &str, family: &[&str]) -> String {
    let words: Vec<&str> = key.split('_').collect();
    let others: Vec<Vec<&str>> = family.iter().map(|k| k.split('_').collect()).collect();
    let same_start = (0..words.len()).take_while(|i| others.iter().all(|o| o.get(*i) == Some(&words[*i]))).count();
    let same_end = (1..=words.len() - same_start.min(words.len()))
        .take_while(|i| others.iter().all(|o| o.len() >= *i && o[o.len() - i] == words[words.len() - i]))
        .count();
    let part = &words[same_start..words.len() - same_end];
    if part.is_empty() { key.replace('_', " ") } else { part.join(" ") }
}

/// Numbers that are measured in the unit of the signal that went in: the mean of a group, the slope of
/// a trend, the variance of a wavelet level.
pub(crate) fn unit_from_signal(block: &str, key: &str, input: &Value, params: &fiduwave_signal_model::Params) -> Option<String> {
    use fiduwave_signal_model::{ParamsExt, Unit};
    let unit = match input {
        Value::Signal(c) => c.unit,
        Value::Rr(_) => Unit::Millisecond,
        Value::Waveform { unit, .. } => *unit,
        Value::Multi(all) => all.first().map(|c| c.unit).filter(|u| all.iter().all(|c| c.unit == *u))?,
        _ => return None,
    };
    if unit == Unit::Au {
        return None;
    }
    let starts = |all: &[&str]| all.iter().any(|start| key.starts_with(start));
    // what stands behind the unit, if this number has the unit of the signal at all
    let ending = match block {
        "fmri.alff" if key == "alff" => "",
        "fmri.motion" if key == "dvars_mean" => "",
        "fmri.glm" | "fnirs.glm" if starts(&["beta_"]) => "",
        "resp.breaths" if key == "mean_amplitude" => "",
        "measure.transitions" if starts(&["slewrate_"]) => "/s",
        "stats.anova" if key.ends_with("_mean") => "",
        "stats.bland_altman" if starts(&["bias", "loa_", "sd_of"]) => "",
        "stats.describe_more" if ["harmmean", "mode", "range", "trimmean", "geomean"].contains(&key) => "",
        "stats.distribution" if key == "mean" || starts(&["icdf_", "kernel_"]) => "",
        "stats.distribution" if key == "variance" => "²",
        "stats.posthoc" if starts(&["diff_"]) => "",
        "stats.regression" if key == "rmse" => "",
        "stats.resample" if ["mean", "median", "std", "rms", "iqr", "mad", "trimmean"].contains(&params.str_or("statistic", "mean")) => "",
        "stats.trend" if key == "intercept" => "",
        "stats.trend" if key == "slope_per_min" => "/min",
        "stats.trend" if ["slope_per_s", "stderr_slope"].contains(&key) => "/s",
        "emg.features" if key == "power_20_450_hz" => "²",
        "filter.adaptive" if key == "final_mse" => "²",
        "measure.spectral" if key == "obw_power" => "²",
        "spectrum.ar" if key == "prediction_error" => "²",
        "sysid.ar_model" if key == "noise_variance" => "²",
        "wavelet.modwt" if starts(&["variance_level"]) => "²",
        _ => return None,
    };
    Some(if ending == "²" { blocks::squared(unit) } else { format!("{}{ending}", unit.symbol()) })
}

/// The unit of a number whose step did not state it: from its name, such as "Mean RR (ms)", else from
/// the end of its key.
pub(crate) fn unit_of(key: &str, help_id: &str) -> &'static str {
    // the longer ends stand first
    const UNITS: [(&str, &str); 20] = [
        ("_cm", "cm"),
        ("_hz_per_s", "Hz/s"),
        ("_hz_per_min", "Hz/min"),
        ("_per_s", "per second"),
        ("_per_min", "per minute"),
        ("_hz", "Hz"),
        ("_ms", "ms"),
        ("_s", "s"),
        ("_pct", "%"),
        ("_db", "dB"),
        ("_bpm", "bpm"),
        ("_rad", "rad"),
        ("_deg", "°"),
        ("_um", "µM"),
        ("_uv", "µV"),
        ("_mm", "mm"),
        ("_samples", "samples"),
        ("_bits", "bits"),
        ("_dbfs", "dBFS"),
        ("_lufs", "LUFS"),
    ];
    const ONLY_IN_NAMES: [&str; 7] = ["rad/s", "breaths/min", "n.u.", "h", "LU", "dBTP", "pixels"];
    let name = fiduwave_help::HelpRegistry::builtin().get(help_id).map_or("", |e| e.name.as_str());
    let said = name.strip_suffix(')').and_then(|n| n.rsplit_once(" (")).map_or("", |(_, unit)| unit);
    let known = UNITS.iter().map(|(_, unit)| *unit).chain(ONLY_IN_NAMES).find(|unit| *unit == said);
    // a share of the power between two frequencies is no frequency, and "SCRs per minute" says it all;
    // the % in a name can be a limit ("below 90%"), so a share always shows its own
    let by_end = || {
        UNITS
            .iter()
            .find(|(end, _)| key.ends_with(end) && !key.starts_with("power_"))
            .map(|(_, unit)| *unit)
            .filter(|unit| *unit == "%" || !name.contains(unit))
    };
    known.or_else(by_end).unwrap_or("")
}

/// Does this number say something about the signal, and not only about the work of the step?
pub(crate) fn is_result(output: &str) -> bool {
    const ABOUT_THE_WORK: [&str; 28] = [
        "n",
        "n_samples",
        "n_channels",
        "n_frames",
        "n_windows",
        "n_segments",
        "n_frequencies",
        "n_nodes",
        "n_coefficients",
        "rows",
        "cols",
        "keep_fraction",
        "levels",
        "max_level",
        "order",
        "true_order",
        "max_pole_radius",
        "dc_gain",
        "stable",
        "converged",
        "iterations",
        "evaluations",
        "taps",
        "filter_length",
        "resolution_hz",
        "time_resolution_s",
        "frequency_resolution_hz",
        "nuisance_regressors",
    ];
    !ABOUT_THE_WORK.contains(&output)
}

/// A processing block: data plus one executor.
pub struct BlockDef {
    pub id: &'static str,
    pub name: &'static str,
    pub category: Category,
    pub citation: &'static str,
    pub input: DataKind,
    pub output: DataKind,
    pub params: Vec<ParamDef>,
    /// Scalar output names (help ids are `<block>.out.<name>`).
    pub outputs: Vec<&'static str>,
    /// Rule ids this block is subject to (documentation; the engine decides by block id).
    pub rules: Vec<&'static str>,
    pub guarantees: fn(&SignalFacts, &Params) -> SignalFacts,
    pub run: fn(&RunInput, &Params) -> Result<StepOutput, String>,
    pub python: fn(&Params, &str, &str) -> String,
    pub methods: fn(&Params, &SignalFacts) -> String,
}

impl BlockDef {
    /// The name without its list of methods: "Optimisation" for "Optimisation (Nelder-Mead, Brent, BFGS)".
    pub fn title(&self) -> &'static str {
        match self.name.split_once(" (") {
            Some((short, list)) if list.contains(',') || list.contains(" / ") => short,
            _ => self.name,
        }
    }

    /// The numbers of a step in the order of its definition: the important ones come first.
    pub fn in_order<'a>(&self, scalars: &'a std::collections::BTreeMap<String, Scalar>) -> Vec<(&'a String, &'a Scalar)> {
        // numbers such as `p0` share the explanation, and with it the place, of `parameter`
        let place = |k: &str, v: &Scalar| {
            let shared = v.help_id.rsplit('.').next().unwrap_or("");
            self.outputs.iter().position(|o| *o == k).or_else(|| self.outputs.iter().position(|o| *o == shared)).unwrap_or(usize::MAX)
        };
        let mut all: Vec<_> = scalars.iter().collect();
        all.sort_by_key(|(k, v)| place(k, v));
        all
    }

    /// Is the kind of the result only known once the step has run? True for scripts; a plot hands
    /// on what it got.
    pub fn gives_anything(&self) -> bool {
        self.output == DataKind::Any && self.category != Category::Plot
    }

    /// Does the result have a time axis of its own? True for signals that the step makes itself and
    /// for the answer of a system or a shape: they do not belong beside the recording.
    pub fn starts_anew(&self) -> bool {
        const SHAPES: [&str; 9] = [
            "zdomain.impulse_step",
            "control.analyze",
            "wavelet.function",
            "measure.window_metrics",
            "math.ode",
            "transform.cepstrum",
            "fnirs.hrf",
            "filter.analyze",
            "filter.design_more",
        ];
        (self.category == Category::Generator && !self.id.starts_with("source.")) || SHAPES.contains(&self.id)
    }

    pub fn param(&self, id: &str) -> Option<&ParamDef> {
        self.params.iter().find(|p| p.id == id)
    }

    /// Defaults merged with the user's values; unknown keys are kept (reported by `validate_params`).
    pub fn resolve_params(&self, user: &Params) -> Params {
        let mut out = Params::new();
        for p in &self.params {
            out.insert(p.id.to_string(), user.get(p.id).cloned().unwrap_or_else(|| p.default.clone()));
        }
        for (k, v) in user {
            out.entry(k.clone()).or_insert_with(|| v.clone());
        }
        out
    }

    /// Unknown parameters, out-of-range numbers and invalid choices.
    pub fn validate_params(&self, params: &Params) -> Vec<String> {
        let mut errs = Vec::new();
        for (k, v) in params {
            match self.param(k) {
                None => errs.push(format!("{}: unknown parameter '{k}'", self.id)),
                Some(def) => {
                    if !def.choices.is_empty() {
                        match v.as_str() {
                            Some(s) if def.choices.contains(&s) => {}
                            _ => errs.push(format!("{}.{k}: must be one of {}", self.id, def.choices.join(", "))),
                        }
                    } else if matches!(def.kind, ParamKind::Text | ParamKind::StepRef | ParamKind::ChannelRef | ParamKind::Path) {
                        // any string is allowed; the block reports problems when it runs
                    } else if let Some(x) = v.as_f64() {
                        if let Some(mn) = def.min {
                            if x < mn {
                                errs.push(format!("{}.{k}: {x} is below the minimum {mn}", self.id));
                            }
                        }
                        if let Some(mx) = def.max {
                            if x > mx {
                                errs.push(format!("{}.{k}: {x} is above the maximum {mx}", self.id));
                            }
                        }
                    }
                }
            }
        }
        errs
    }
}

/// All blocks.
pub fn registry() -> &'static [BlockDef] {
    static REG: OnceLock<Vec<BlockDef>> = OnceLock::new();
    REG.get_or_init(blocks::all)
}

pub fn block(id: &str) -> Option<&'static BlockDef> {
    registry().iter().find(|b| b.id == id)
}

/// Every help id the pipeline layer requires (blocks, parameters, outputs, rules) for the L8 check.
pub fn required_help_ids() -> Vec<String> {
    let mut ids = Vec::new();
    for b in registry() {
        ids.push(b.id.to_string());
        for p in &b.params {
            ids.push(format!("{}.{}", b.id, p.id));
        }
        for o in &b.outputs {
            ids.push(format!("{}.out.{}", b.id, o));
        }
    }
    for r in fiduwave_rules::library::RULES {
        ids.push(format!("rule.{}", r.id));
    }
    ids
}

#[cfg(test)]
mod tests {
    use super::*;

    /// L8: the build fails when a block, parameter, output or rule has no help text.
    #[test]
    fn every_block_parameter_output_and_rule_has_help() {
        let reg = fiduwave_help::HelpRegistry::builtin();
        let required = required_help_ids();
        let missing = reg.missing(required.iter().map(|s| s.as_str()));
        assert!(missing.is_empty(), "help texts missing for: {missing:?}");
    }

    #[test]
    fn block_ids_unique_and_defaults_valid() {
        let mut ids: Vec<&str> = registry().iter().map(|b| b.id).collect();
        ids.sort_unstable();
        ids.dedup();
        assert_eq!(ids.len(), registry().len());
        for b in registry() {
            for r in &b.rules {
                assert!(fiduwave_rules::library::find(r).is_some(), "{} names the rule {r}, which does not exist", b.id);
            }
            let p = b.resolve_params(&Params::new());
            let errs = b.validate_params(&p);
            assert!(errs.is_empty(), "{}: {errs:?}", b.id);
            for pd in &b.params {
                for alt in &pd.alternatives {
                    let mut one = Params::new();
                    one.insert(pd.id.into(), alt.clone());
                    let errs = b.validate_params(&one);
                    assert!(errs.is_empty(), "{}.{} alternative {alt:?}: {errs:?}", b.id, pd.id);
                }
            }
        }
    }
}
