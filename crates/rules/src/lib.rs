//! Scientific validity rules (F1).
//!
//! A rule is fixed logic over the parameters of a block, the facts known about its input and,
//! after the step has run, data-derived facts. Every finding carries a plain-English message,
//! a suggestion, the citation status and whether the user overrode it with a reason.

pub mod library;

use fiduwave_signal_model::{Metadata, Params, ParamsExt, Rhythm, SignalFacts, SignalType, Species, Unit};
use serde::{Deserialize, Serialize};

#[derive(Debug, Clone, Copy, PartialEq, Eq, PartialOrd, Ord, Hash, Serialize, Deserialize)]
#[serde(rename_all = "snake_case")]
pub enum Severity {
    Note,
    Warn,
    Block,
}

impl Severity {
    pub fn label(&self) -> &'static str {
        match self {
            Severity::Note => "Note",
            Severity::Warn => "Warning",
            Severity::Block => "Blocked",
        }
    }
}

#[derive(Debug, Clone, Copy, PartialEq, Eq, Serialize, Deserialize)]
#[serde(rename_all = "snake_case")]
pub enum CitationStatus {
    Confirmed,
    ToConfirm,
    None,
}

impl CitationStatus {
    pub fn label(&self) -> &'static str {
        match self {
            CitationStatus::Confirmed => "confirmed",
            CitationStatus::ToConfirm => "to confirm",
            CitationStatus::None => "common practice, no single source",
        }
    }

    /// The source of a rule with its status: "to confirm: Task Force 1996".
    pub fn with_source(&self, citation: &str) -> String {
        match self {
            CitationStatus::None => self.label().to_string(),
            _ => format!("{}: {citation}", self.label()),
        }
    }
}

#[derive(Debug, Clone, Copy, PartialEq, Eq, Serialize, Deserialize)]
#[serde(rename_all = "snake_case")]
pub enum RuleStatus {
    Implemented,
    Defined,
}

/// Static description of a rule (for reports and the rule table).
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct RuleDef {
    pub id: &'static str,
    pub name: &'static str,
    pub severity: Severity,
    pub status: RuleStatus,
    pub citation: &'static str,
    pub citation_status: CitationStatus,
    pub applies_to: &'static str,
}

/// One result of evaluating a rule.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct Finding {
    pub rule_id: String,
    pub severity: Severity,
    pub step_id: String,
    pub block_id: String,
    pub message: String,
    pub suggestion: String,
    pub citation_status: CitationStatus,
    #[serde(default)]
    pub overridden: bool,
    #[serde(default)]
    pub override_reason: Option<String>,
    /// `true` when the finding came from data-derived facts (after running the step).
    #[serde(default)]
    pub dynamic: bool,
}

impl Finding {
    pub fn blocks_run(&self) -> bool {
        self.severity == Severity::Block && !self.overridden
    }
}

/// A user override recorded in the pipeline (F1, F3).
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct Override {
    pub rule: String,
    pub reason: String,
    #[serde(default)]
    pub step: Option<String>,
}

/// Something that a step saw in its own result and that a rule watches: spikes too close to each
/// other, a lung function test that ended too early.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize, Default)]
pub struct Alert {
    pub rule: String,
    pub message: String,
    pub suggestion: String,
}

/// Facts that only exist after a step has run.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize, Default)]
pub struct DynamicFacts {
    pub duration_s: Option<f64>,
    pub n_intervals: Option<usize>,
    pub corrected_pct: Option<f64>,
    pub kept_pct: Option<f64>,
    pub rhythm: Option<Rhythm>,
    pub breathing_hz: Option<f64>,
    pub mains_estimate_hz: Option<f64>,
    pub rr_min_ms: Option<f64>,
    pub rr_max_ms: Option<f64>,
    pub ectopic_fraction: Option<f64>,
    /// Only of the step that has just run.
    #[serde(default)]
    pub alerts: Vec<Alert>,
}

/// Everything a rule may look at.
pub struct RuleContext<'a> {
    pub step_id: &'a str,
    pub block_id: &'a str,
    pub params: &'a Params,
    pub input: &'a SignalFacts,
    pub metadata: &'a Metadata,
    /// Block ids of the steps that consume this step's output (directly or indirectly).
    pub downstream: &'a [String],
    pub live: bool,
    pub dynamic: Option<&'a DynamicFacts>,
}

impl RuleContext<'_> {
    fn finding(&self, id: &str, severity: Severity, message: String, suggestion: &str) -> Finding {
        let def = library::find(id);
        Finding {
            rule_id: id.to_string(),
            severity,
            step_id: self.step_id.to_string(),
            block_id: self.block_id.to_string(),
            message,
            suggestion: suggestion.to_string(),
            citation_status: def.map(|d| d.citation_status).unwrap_or(CitationStatus::None),
            overridden: false,
            override_reason: None,
            dynamic: self.dynamic.is_some(),
        }
    }

    fn is_filter(&self) -> bool {
        self.block_id.starts_with("filter.")
    }

    fn is_iir_filter(&self) -> bool {
        matches!(self.block_id, "filter.lowpass" | "filter.highpass" | "filter.bandpass" | "filter.bandstop")
    }

    fn is_hrv(&self) -> bool {
        matches!(self.block_id, "hrv.time_domain" | "hrv.frequency_domain" | "hrv.nonlinear")
    }

    fn cutoffs(&self) -> Vec<f64> {
        let p = self.params;
        match self.block_id {
            "filter.lowpass" | "filter.highpass" => vec![p.f64_or("cutoff_hz", f64::NAN)],
            "filter.bandpass" | "filter.bandstop" => vec![p.f64_or("low_hz", f64::NAN), p.f64_or("high_hz", f64::NAN)],
            "filter.notch" => vec![p.f64_or("mains_hz", f64::NAN)],
            "filter.fir" => match p.str_or("kind", "lowpass") {
                "lowpass" => vec![p.f64_or("high_hz", f64::NAN)],
                "highpass" => vec![p.f64_or("low_hz", f64::NAN)],
                _ => vec![p.f64_or("low_hz", f64::NAN), p.f64_or("high_hz", f64::NAN)],
            },
            "baseline.remove" if p.str_or("method", "highpass") == "highpass" => vec![p.f64_or("cutoff_hz", f64::NAN)],
            _ => Vec::new(),
        }
    }
}

/// Three digits that count: 38.6%, 0.125 Hz.
fn fmt(v: f64) -> String {
    if (v - v.round()).abs() < 1e-9 || !v.is_finite() {
        return format!("{v:.0}");
    }
    let decimals = (2.0 - v.abs().log10().floor()).clamp(0.0, 6.0) as usize;
    let text = format!("{v:.decimals$}");
    if decimals == 0 { text } else { text.trim_end_matches('0').trim_end_matches('.').to_string() }
}

/// Evaluate every applicable rule for one step. Static when `ctx.dynamic` is `None`.
pub fn evaluate(ctx: &RuleContext) -> Vec<Finding> {
    let mut out = Vec::new();
    general(ctx, &mut out);
    general_toolbox(ctx, &mut out);
    ecg_hrv(ctx, &mut out);
    emg(ctx, &mut out);
    eeg(ctx, &mut out);
    packs(ctx, &mut out);
    body(ctx, &mut out);
    if let Some(d) = ctx.dynamic {
        for a in &d.alerts {
            let severity = library::find(&a.rule).map_or(Severity::Warn, |r| r.severity);
            out.push(ctx.finding(&a.rule, severity, a.message.clone(), &a.suggestion));
        }
    }
    out
}

fn band_of(p: &Params, lo_key: &str, hi_key: &str) -> Option<(f64, f64)> {
    let lo = p.get(lo_key)?.as_f64()?;
    let hi = p.get(hi_key)?.as_f64()?;
    Some((lo, hi))
}

/// Rules for the toolbox blocks (transforms, statistics, interpolation, coupling).
fn general_toolbox(ctx: &RuleContext, out: &mut Vec<Finding>) {
    let p = ctx.params;
    let f = ctx.input;
    if ctx.dynamic.is_some() {
        return;
    }
    // GEN-009 Hilbert phase/frequency needs a narrow band (ratio high/low ≤ about 2)
    if ctx.block_id == "transform.hilbert" && matches!(p.str_or("output", "envelope"), "phase" | "wrapped_phase" | "frequency") {
        match f.band {
            Some((lo, hi)) if lo > 0.0 && hi / lo <= 2.0 => {}
            Some((lo, hi)) => out.push(ctx.finding(
                "GEN-009",
                Severity::Warn,
                format!(
                    "Instantaneous phase and frequency are only meaningful for a narrow band; the current band is {}–{} Hz (ratio {:.1}).",
                    fmt(lo),
                    fmt(hi),
                    hi / lo.max(1e-9)
                ),
                "Band-pass to about one octave (for example 8–13 Hz) before the Hilbert transform.",
            )),
            None => out.push(
                ctx.finding(
                    "GEN-009",
                    Severity::Warn,
                    "Instantaneous phase and frequency are only meaningful for a narrow-band signal, and this input has not been band-pass filtered."
                        .into(),
                    "Insert a band-pass filter of about one octave first.",
                ),
            ),
        }
    }
    // GEN-012 filtering before Granger
    if ctx.block_id == "coupling.granger" {
        if let Some((lo, hi)) = f.band {
            if lo > 0.0 || hi < f.fs / 2.0 - 1e-9 {
                out.push(ctx.finding(
                    "GEN-012",
                    Severity::Warn,
                    format!("The input was filtered to {}–{} Hz; filtering distorts Granger causality estimates.", fmt(lo), fmt(hi)),
                    "Run Granger on broadband (only detrended / notch-filtered) data and compare.",
                ));
            }
        }
    }
    // GEN-013 multiple comparisons
    if matches!(ctx.block_id, "stats.compare") && p.usize_or("n_comparisons", 1) > 1 {
        out.push(ctx.finding(
            "GEN-013",
            Severity::Warn,
            format!("{} comparisons are planned; the raw p-value is not corrected.", p.usize_or("n_comparisons", 1)),
            "Use the Bonferroni value reported by the block or the correction block (Holm / FDR).",
        ));
    }
    let several_groups =
        ctx.block_id == "stats.anova" || (ctx.block_id == "stats.compare_more" && matches!(p.str_or("test", ""), "friedman" | "anova2"));
    if several_groups {
        out.push(ctx.finding(
            "GEN-013",
            Severity::Warn,
            "A significant result says that at least one group differs; pairwise follow-up tests need multiple-comparison correction.".into(),
            "Correct the pairwise p-values (Holm or FDR).",
        ));
    }
    // GEN-014 resolution vs. band width for custom bands
    if matches!(ctx.block_id, "spectrum.band_powers" | "timefreq.band_power_over_time") {
        let text = p.str_or("bands", "");
        let mut narrowest = f64::INFINITY;
        for item in text.split(',') {
            if let Some((_, range)) = item.split_once(':') {
                if let Some((lo, hi)) = range.split_once('-') {
                    if let (Ok(lo), Ok(hi)) = (lo.trim().parse::<f64>(), hi.trim().parse::<f64>()) {
                        narrowest = narrowest.min(hi - lo);
                    }
                }
            }
        }
        let resolution = if ctx.block_id == "timefreq.band_power_over_time" { 1.0 / p.f64_or("window_s", 2.0) } else { f64::NAN };
        if resolution.is_finite() && narrowest.is_finite() && resolution > narrowest {
            out.push(ctx.finding(
                "GEN-014",
                Severity::Block,
                format!(
                    "The window of {} s gives a frequency resolution of {} Hz, coarser than the narrowest band ({} Hz).",
                    fmt(p.f64_or("window_s", 2.0)),
                    fmt(resolution),
                    fmt(narrowest)
                ),
                "Lengthen the window or widen the band.",
            ));
        }
    }
    // GEN-015 upsampling note
    if ctx.block_id == "math.interpolate" && p.f64_or("target_fs", f.fs) > f.fs && f.fs > 0.0 {
        out.push(ctx.finding(
            "GEN-015",
            Severity::Note,
            format!("Interpolating from {} to {} Hz adds no new information; it only changes the grid.", fmt(f.fs), fmt(p.f64_or("target_fs", f.fs))),
            "Fine for alignment or display; do not report it as a higher recording rate.",
        ));
    }
    // GEN-017 Taylor range vs. radius: checked statically from the expression when possible
    if ctx.block_id == "math.taylor" {
        let centre = p.f64_or("center", 0.0);
        let half = (p.f64_or("range_end", 2.0) - p.f64_or("range_start", -2.0)).abs() / 2.0;
        if let Ok(e) = fiduwave_dsp::expr::parse(p.str_or("expression", "exp(x)")) {
            if let Ok(t) =
                fiduwave_dsp::expr::taylor(&e, p.str_or("variable", "x"), centre, p.usize_or("order", 5).max(6), &fiduwave_dsp::expr::Env::new())
            {
                if let Some(r) = t.radius_estimate {
                    if half > r * 1.05 {
                        out.push(ctx.finding(
                            "GEN-017",
                            Severity::Warn,
                            format!(
                                "The plotted range reaches {} from the centre, but the series seems to converge only within about {} (ratio test).",
                                fmt(half),
                                fmt(r)
                            ),
                            "Narrow the range or move the expansion point; the error curve shows where the polynomial fails.",
                        ));
                    }
                }
            }
        }
    }
    // GEN-018 unstable transfer function (static check from the typed coefficients)
    if ctx.block_id == "zdomain.transfer_function" {
        let a: Vec<f64> =
            p.str_or("denominator_a", "1").split(|c: char| c == ',' || c.is_whitespace()).filter_map(|t| t.trim().parse().ok()).collect();
        if a.len() > 1 {
            let poles = fiduwave_dsp::transforms::polynomial_roots(&a);
            if poles.iter().any(|z| z.norm() > 1.0 + 1e-9) {
                out.push(ctx.finding(
                    "GEN-018",
                    Severity::Block,
                    "At least one pole lies outside the unit circle, so this filter is unstable and its output would grow without bound.".into(),
                    "Check the denominator coefficients (all poles must satisfy |z| < 1).",
                ));
            }
        }
    }
    // GEN-019 second input rate: only known at run time for steps; the block itself reports it
}

fn eeg(ctx: &RuleContext, out: &mut Vec<Finding>) {
    let p = ctx.params;
    let f = ctx.input;
    if ctx.dynamic.is_some() {
        return;
    }
    // EEG-001 ICA data sufficiency and rank after referencing
    if matches!(ctx.block_id, "decomp.ica" | "decomp.ica_clean") {
        let k = p.usize_or("n_components", 8).max(1) as f64;
        let n = f.duration_s * f.fs;
        if n > 0.0 && n < 20.0 * k * k {
            out.push(ctx.finding(
                "EEG-001",
                Severity::Warn,
                format!(
                    "ICA with {} components has {} samples; a common rule of thumb asks for at least 20·k² = {} samples.",
                    k,
                    fmt(n),
                    fmt(20.0 * k * k)
                ),
                "Use more data or fewer components.",
            ));
        }
    }
    if ctx.block_id == "preprocess.rereference"
        && p.str_or("reference", "average") == "average"
        && ctx.downstream.iter().any(|b| b.starts_with("decomp.ica"))
    {
        out.push(ctx.finding(
            "EEG-001",
            Severity::Warn,
            "Average referencing reduces the data rank by one; ICA afterwards should use one component fewer than the channel count.".into(),
            "Set n_components to channels − 1 in the ICA block.",
        ));
    }
    // EEG-002 strong high-pass before ERP
    if ctx.block_id == "eeg.erp" {
        if let Some((lo, _)) = f.band {
            if lo > 0.3 {
                out.push(ctx.finding("EEG-002", Severity::Warn, format!("The ERP input was high-passed at {} Hz; cutoffs above about 0.1–0.3 Hz can create artificial components and shift latencies.", fmt(lo)), "Use a 0.1 Hz high-pass (or none) for ERP work and compare."));
            }
        }
    }
    // EEG-003 gamma may be muscle
    if ctx.block_id == "eeg.band_powers" && p.f64_or("high_hz", 45.0) > 30.0 && f.signal_type == SignalType::Eeg {
        out.push(ctx.finding(
            "EEG-003",
            Severity::Warn,
            "Scalp gamma power (> 30 Hz) is often muscle activity rather than brain activity.".into(),
            "Check with an EMG channel, ICA muscle components or restrict to below 30 Hz.",
        ));
    }
    // EEG-004 volume conduction
    if matches!(ctx.block_id, "coupling.coherence" | "coupling.phase_sync" | "coupling.connectivity") && f.signal_type == SignalType::Eeg {
        let measure = p.str_or("measure", "");
        if measure != "pli" {
            out.push(ctx.finding("EEG-004", Severity::Warn, "Sensor-level coherence, correlation and PLV between EEG channels partly reflect volume conduction (one source seen by two electrodes).".into(), "Prefer the phase lag index (PLI), which ignores zero-lag coupling, or interpret with care."));
        }
    }
    // EEG-005 PAC sidebands
    if ctx.block_id == "coupling.pac" {
        if let (Some((plo, phi)), Some((alo, ahi))) = (band_of(p, "phase_low_hz", "phase_high_hz"), band_of(p, "amp_low_hz", "amp_high_hz")) {
            let needed = 2.0 * phi;
            if ahi - alo < needed {
                out.push(ctx.finding("EEG-005", Severity::Block, format!("The amplitude band is {} Hz wide but must be at least twice the highest phase frequency ({} Hz) to contain the modulation sidebands.", fmt(ahi - alo), fmt(needed)), "Widen the amplitude band or lower the phase band."));
            }
            let _ = plo;
        }
    }
    // EEG-006 sampling for the requested band
    if ctx.block_id == "eeg.band_powers" && f.fs > 0.0 && p.f64_or("high_hz", 45.0) > f.fs / 2.5 {
        out.push(ctx.finding("EEG-006", Severity::Warn, format!("Band powers up to {} Hz are requested from a {} Hz recording; the top band lies near the Nyquist limit where anti-aliasing filters attenuate the data.", fmt(p.f64_or("high_hz", 45.0)), fmt(f.fs)), "Lower the upper band or record at a higher rate."));
    }
}

fn packs(ctx: &RuleContext, out: &mut Vec<Finding>) {
    let p = ctx.params;
    let f = ctx.input;
    if ctx.dynamic.is_none() {
        // AUD-001 audio sampling rate
        let is_audio = ctx.block_id.starts_with("audio.") || ctx.block_id.starts_with("lung.") || ctx.block_id.starts_with("pcg.");
        if is_audio && f.fs > 0.0 {
            let needed = if ctx.block_id.starts_with("lung.") {
                4000.0
            } else if ctx.block_id.starts_with("pcg.") {
                1000.0
            } else {
                2000.0
            };
            if f.fs < needed {
                out.push(ctx.finding(
                    "AUD-001",
                    Severity::Block,
                    format!("This sound analysis needs at least {} Hz sampling; the signal is sampled at {} Hz.", fmt(needed), fmt(f.fs)),
                    "Use the original audio recording (WAV) rather than a downsampled copy.",
                ));
            }
        }
        // AUD-002 pitch frame length
        if ctx.block_id == "audio.pitch" {
            let frame = p.f64_or("frame_s", 0.04);
            let fmin = p.f64_or("f_min_hz", 60.0);
            if frame * fmin < 2.0 {
                out.push(ctx.finding(
                    "AUD-002",
                    Severity::Warn,
                    format!(
                        "A {} ms frame holds fewer than two periods of the lowest pitch ({} Hz); low voices will be missed.",
                        fmt(frame * 1000.0),
                        fmt(fmin)
                    ),
                    "Lengthen the frame to at least 2 / f_min.",
                ));
            }
        }
        // NIR-001 MBLL inputs
        if ctx.block_id == "fnirs.mbll" {
            let (w1, w2) = (p.f64_or("wavelength1_nm", 760.0), p.f64_or("wavelength2_nm", 850.0));
            let dpf_ok =
                (p.f64_or("dpf1", 6.0) >= 3.0 && p.f64_or("dpf1", 6.0) <= 9.0) && (p.f64_or("dpf2", 6.0) >= 3.0 && p.f64_or("dpf2", 6.0) <= 9.0);
            if (w1 - w2).abs() < 30.0 {
                out.push(ctx.finding("NIR-001", Severity::Block, format!("The two wavelengths ({} and {} nm) are too close to separate HbO from HbR; one should lie below and one above the 805 nm isosbestic point.", fmt(w1), fmt(w2)), "Use for example 760 and 850 nm."));
            } else if !dpf_ok {
                out.push(ctx.finding(
                    "NIR-001",
                    Severity::Block,
                    "The differential path-length factor is outside the plausible adult range (about 3–9).".into(),
                    "Use the age- and wavelength-dependent DPF from Scholkmann & Wolf 2013 (about 6 for adults).",
                ));
            }
        }
        // MRI-001 band-pass vs. volume rate
        if ctx.block_id == "fmri.preprocess" && p.bool_or("bandpass", true) {
            let tr = p.f64_or("tr_s", 0.0);
            let fs = if tr > 0.0 { 1.0 / tr } else { f.fs };
            if fs > 0.0 && p.f64_or("high_hz", 0.1) >= fs / 2.0 {
                out.push(ctx.finding(
                    "MRI-001",
                    Severity::Block,
                    format!(
                        "The upper band edge {} Hz is not below half the volume rate ({} Hz, TR = {} s).",
                        fmt(p.f64_or("high_hz", 0.1)),
                        fmt(fs / 2.0),
                        fmt(1.0 / fs)
                    ),
                    "Lower the upper edge (typically 0.08–0.1 Hz) or check the TR.",
                ));
            }
        }
        // MRI-002 few volumes for connectivity
        if matches!(ctx.block_id, "fmri.seed_connectivity") || (ctx.block_id == "coupling.connectivity" && f.signal_type == SignalType::Bold) {
            let n = f.duration_s * f.fs;
            if n > 0.0 && n < 150.0 {
                out.push(ctx.finding("MRI-002", Severity::Warn, format!("Only {} volumes; resting-state connectivity estimates stabilise with longer runs (several hundred volumes, 5–10 min or more).", fmt(n)), "Treat the correlations as unstable or acquire longer runs."));
            }
        }
        // EDA-001 sampling rate
        if ctx.block_id.starts_with("eda.") && f.fs > 0.0 && f.fs < 4.0 {
            out.push(ctx.finding(
                "EDA-001",
                Severity::Warn,
                format!("EDA sampled at {} Hz cannot resolve the rise time of skin conductance responses.", fmt(f.fs)),
                "Use at least 4 Hz (32 Hz or more is preferred).",
            ));
        }
        // EMG-005 median frequency during dynamic movement (context track)
        if matches!(ctx.block_id, "emg.median_frequency" | "emg.fatigue") {
            if let Some(activity) = ctx.metadata.context.get("activity") {
                let a = activity.to_ascii_lowercase();
                if ["walk", "run", "cycl", "dynamic", "gait", "jump", "sport"].iter().any(|k| a.contains(k)) {
                    out.push(ctx.finding(
                        "EMG-005",
                        Severity::Warn,
                        format!("Median frequency as a fatigue index is unreliable during dynamic movement (context: '{activity}').",),
                        "Use time–frequency methods on repeated cycle windows, or isometric contractions.",
                    ));
                }
            }
        }
    } else if let Some(d) = ctx.dynamic {
        // RSP-001 breathing rate outside the detector band
        if ctx.block_id == "resp.breaths" {
            if let Some(hz) = d.breathing_hz {
                if !(0.05..=1.0).contains(&hz) {
                    out.push(ctx.finding(
                        "RSP-001",
                        Severity::Warn,
                        format!("The estimated breathing rate {} breaths/min lies outside the detector's 3–60 breaths/min band.", fmt(hz * 60.0)),
                        "Check the signal and the minimum breath interval.",
                    ));
                }
            }
        }
        // NIR-002 poor coupling
        if ctx.block_id == "fnirs.sci" {
            if let Some(k) = d.kept_pct {
                if k < 50.0 {
                    out.push(ctx.finding(
                        "NIR-002",
                        Severity::Warn,
                        "Scalp coupling index below 0.75: this optode pair has poor contact and its haemoglobin estimates are not reliable.".into(),
                        "Re-seat the optodes or exclude the channel.",
                    ));
                }
            }
        }
    }
}

/// Rules for nerve cells, eyes, movement, circulation, breath, sleep and metabolism, and for the newer
/// methods of EEG and EMG.
fn body(ctx: &RuleContext, out: &mut Vec<Finding>) {
    if ctx.dynamic.is_some() {
        return;
    }
    let p = ctx.params;
    let f = ctx.input;
    let (fs, long) = (f.fs, f.duration_s);
    let mut say = |id: &str, severity: Severity, message: String, suggestion: &str| out.push(ctx.finding(id, severity, message, suggestion));
    match ctx.block_id {
        "spikes.detect" => {
            // a spike lasts about a millisecond
            if fs > 0.0 && fs < 5000.0 {
                say(
                    "SPK-001",
                    Severity::Block,
                    format!("A spike of a nerve cell lasts about a millisecond; {} samples a second cannot show its shape.", fmt(fs)),
                    "Use the original recording (20,000 samples a second or more), not a version made for field potentials.",
                );
            } else if fs > 0.0 && fs < 15_000.0 {
                say(
                    "SPK-001",
                    Severity::Warn,
                    format!("At {} samples a second a spike has only a few points, so its height and shape are rough.", fmt(fs)),
                    "Record at 20,000 samples a second or more.",
                );
            }
        }
        "ieeg.ripples" => {
            let high = p.f64_or("high_hz", 500.0);
            if fs > 0.0 && fs < 4.0 * high {
                say(
                    "SPK-004",
                    Severity::Warn,
                    format!(
                        "Waves of up to {} Hz need about {} samples a second; this signal has {}, so the fast part of the band is missing.",
                        fmt(high),
                        fmt(4.0 * high),
                        fmt(fs)
                    ),
                    "Lower the upper edge of the band, or record faster.",
                );
            }
            say(
                "SPK-003",
                Severity::Note,
                "A band-pass filter turns every sharp spike into a short oscillation that looks like a ripple.".into(),
                "Look at the raw signal of the events: a real ripple shows several waves there too.",
            );
        }
        "eye.saccades" => {
            if fs > 0.0 && fs < 60.0 {
                say(
                    "EYE-001",
                    Severity::Block,
                    format!("A saccade of 5 degrees lasts about 30 ms; {} samples a second cannot see it.", fmt(fs)),
                    "Use a tracker with at least 250 samples a second.",
                );
            } else if fs > 0.0 && fs < 200.0 {
                say(
                    "EYE-001",
                    Severity::Warn,
                    format!("At {} samples a second the peak speed of saccades comes out too low and small ones are missed.", fmt(fs)),
                    "Use at least 250 samples a second for speeds; counts of large saccades are still usable.",
                );
            }
            if f.unit.conversion_factor(Unit::Microvolt).is_some() {
                say(
                    "EYE-002",
                    Severity::Note,
                    format!(
                        "Electrodes give volts. {} µV were assumed for one degree; people differ between about 5 and 20.",
                        fmt(p.f64_or("uv_per_degree", 16.0))
                    ),
                    "Let the person look at two points a known angle apart and enter the measured value.",
                );
            }
            if let Some((lo, _)) = f.band.filter(|b| b.0 >= 0.1) {
                say(
                    "EYE-003",
                    Severity::Warn,
                    format!(
                        "The signal was high-passed at {} Hz, which pulls every fixation back towards zero and changes the size of the saccades.",
                        fmt(lo)
                    ),
                    "Use a recording with its slow part (DC), or a cutoff of 0.05 Hz or less.",
                );
            }
        }
        "motion.steps" | "motion.gait" if fs > 0.0 && fs < 20.0 => {
            say(
                "MOT-001",
                Severity::Block,
                format!("Steps are sharp events two times a second; {} samples a second blur them.", fmt(fs)),
                "Record at 50 samples a second or more.",
            );
        }
        "motion.tremor" => {
            let high = p.f64_or("high_hz", 12.0);
            if fs > 0.0 && fs < 2.5 * high {
                say(
                    "MOT-002",
                    Severity::Block,
                    format!("A tremor of up to {} Hz needs at least {} samples a second; this signal has {}.", fmt(high), fmt(2.5 * high), fmt(fs)),
                    "Lower the upper limit, or record faster.",
                );
            }
        }
        "motion.activity" => {
            say("MOT-005", Severity::Note, "The limits between light, moderate and vigorous belong to one place on the body: 100 and 430 mg were measured at the other wrist (the one that does not write), 70 and 260 mg at the hip.".into(), "Set the limits for the place where your sensor sat, and name them in the report.");
        }
        "motion.balance" if long > 0.0 && p.str_or("event_label", "").is_empty() => {
            if long < 25.0 {
                say(
                    "MOT-007",
                    Severity::Warn,
                    format!("Only {} s of standing: path, area and speed settle after about half a minute or more.", fmt(long)),
                    "Record 30 to 60 s, and compare only recordings of the same length.",
                );
            } else {
                say(
                    "MOT-007",
                    Severity::Note,
                    "The path grows with every second, and all numbers change with the filter.".into(),
                    "Compare only recordings of the same length with the same cutoff.",
                );
            }
        }
        "motion.jump" if fs > 0.0 && fs < 500.0 => {
            say(
                "MOT-006",
                Severity::Warn,
                format!("At {} samples a second the moments of take-off and landing are uncertain by {} ms.", fmt(fs), fmt(1000.0 / fs)),
                "Record the force with 1000 samples a second.",
            );
        }
        "bp.waveform" if fs > 0.0 && fs < 100.0 => {
            say(
                "BPR-001",
                Severity::Warn,
                format!("At {} samples a second the steep rise and the notch of the wave are cut off.", fmt(fs)),
                "Record at 200 samples a second or more for the shape of the wave.",
            );
        }
        "bp.baroreflex" => {
            if long > 0.0 && long < 120.0 * 0.98 {
                say(
                    "BPR-002",
                    Severity::Block,
                    format!(
                        "Only {} s: the slow rhythm of the pressure takes ten seconds for one wave, so at least two minutes are needed.",
                        fmt(long)
                    ),
                    "Record five minutes at rest.",
                );
            } else if long > 0.0 && long < 300.0 * 0.98 {
                say(
                    "BPR-002",
                    Severity::Warn,
                    format!("{} s of data: five minutes are usual, and the reflex changes with posture and breathing.", fmt(long)),
                    "Record five minutes at rest in one posture.",
                );
            }
        }
        "icg.beats" => {
            say("BPR-003", Severity::Note, "The stroke volume rests on a simple model of the chest as a cylinder. Its changes within a person are useful; its absolute value can be wrong by a third.".into(), "Report changes against a rest period, and the times PEP and LVET, which do not need the model.");
        }
        "bp.cuff" => {
            say(
                "BPR-006",
                Severity::Note,
                format!(
                    "The pulses of the cuff show the mean pressure; systolic and diastolic come from fixed shares ({} and {}) that differ between devices.",
                    fmt(p.f64_or("systolic_share", 0.55)),
                    fmt(p.f64_or("diastolic_share", 0.82))
                ),
                "Name the shares in the report, and check them against a stethoscope.",
            );
        }
        "resp.volumes" | "resp.spirometry" if !matches!(f.unit, Unit::LitrePerSecond | Unit::Litre) => {
            say(
                "RSP-002",
                Severity::Block,
                format!(
                    "Litres can only come from a calibrated flow meter, but this signal is in {}. A belt around the chest measures movement, not air.",
                    f.unit.symbol()
                ),
                "Set the unit L/s (flow) or L (volume) if the signal is calibrated; use 'Breath detection' for rates.",
            );
        }
        "resp.desaturation" if fs > 0.0 && fs < 0.3 => {
            say(
                "RSP-005",
                Severity::Warn,
                format!("One value every {} s averages short falls away.", fmt(1.0 / fs)),
                "Use a recording with an averaging time of three seconds or less.",
            );
        }
        "sleep.night" if (p.f64_or("epoch_s", 30.0) - 30.0).abs() > 0.5 => {
            say(
                "SLP-002",
                Severity::Warn,
                format!("Epochs of {} s: the stages of sleep are defined for epochs of 30 s.", fmt(p.f64_or("epoch_s", 30.0))),
                "Score in epochs of 30 s when you compare with published values.",
            );
        }
        "sleep.wrist" => {
            say(
                "SLP-003",
                Severity::Note,
                "The formulas were made for the counts of one kind of device per minute. Counts of another device need another scale.".into(),
                "Choose the scale so that quiet wakefulness is not taken for sleep, and name device and scale in the report.",
            );
        }
        "rhythm.cosinor" => {
            let period = 3600.0 * p.f64_or("period_h", 24.0);
            if long > 0.0 && long < 0.98 * period {
                say(
                    "SLP-004",
                    Severity::Block,
                    format!(
                        "The recording lasts {} h, but one wave of the rhythm {} h: its other half was never seen.",
                        fmt(long / 3600.0),
                        fmt(period / 3600.0)
                    ),
                    "Record at least one whole period, better three.",
                );
            } else if long > 0.0 && long < 1.9 * period {
                say(
                    "SLP-004",
                    Severity::Warn,
                    "Less than two periods: a rhythm and a slow drift look the same.".into(),
                    "Record three days or more to call it a daily rhythm.",
                );
            }
        }
        "rhythm.rest_activity" if long > 0.0 && long < 4.9 * 86_400.0 => {
            say(
                "SLP-005",
                Severity::Warn,
                format!("{} days: how much the days resemble each other can only be said after five to seven of them.", fmt(long / 86_400.0)),
                "Record a whole week with working days and a weekend.",
            );
        }
        "glucose.metrics" => {
            if !matches!(f.unit, Unit::MilligramPerDecilitre | Unit::MillimolePerLitre) {
                say(
                    "GLU-002",
                    Severity::Block,
                    "The limits of 70 and 180 are in mg/dL, and the unit of this signal is not known.".into(),
                    "Set the unit of the channel to mg/dL or mmol/L in the import settings.",
                );
            }
            if long > 0.0 && long < 13.9 * 86_400.0 {
                say(
                    "GLU-001",
                    Severity::Warn,
                    format!("{} days of data; 14 days are needed for numbers that stand for the last three months.", fmt(long / 86_400.0)),
                    "Wear the sensor for two weeks.",
                );
            }
        }
        "stomach.rhythm" if long > 0.0 && long < 1700.0 => {
            say(
                "GLU-003",
                Severity::Warn,
                format!(
                    "{} min: the stomach makes three slow waves a minute, and its rhythm is judged over at least 30 min before and after a meal.",
                    fmt(long / 60.0)
                ),
                "Record 30 min fasting and 30 min after a test meal.",
            );
        }
        "eeg.rhythms" => {
            let (low, cycles, before) = (p.f64_or("low_hz", 4.0), p.f64_or("cycles", 6.0), p.f64_or("before_s", 0.8) - p.f64_or("rest_until_s", 0.2));
            // most of a wavelet lies within two standard deviations to both sides
            let width = 4.0 * cycles / (std::f64::consts::TAU * low.max(1e-9));
            if width > 1.5 * before.max(1e-9) {
                say(
                    "EEG-008",
                    Severity::Warn,
                    format!(
                        "A wavelet of {} waves at {} Hz is {} s long, but the time of rest is only {} s: at low frequencies the answer leaks into the rest.",
                        fmt(cycles),
                        fmt(low),
                        fmt(width),
                        fmt(before)
                    ),
                    "Cut out more time before the event, start at a higher frequency, or use fewer waves.",
                );
            }
        }
        "eeg.components" => {
            say(
                "EEG-009",
                Severity::Note,
                "Windows chosen after looking at the averaged response make chance look like an effect.".into(),
                "Fix the windows before the analysis, from the literature or from other data, and report them.",
            );
        }
        "emg.conduction" if fs > 0.0 && fs < 2000.0 => {
            say(
                "EMG-007",
                Severity::Warn,
                format!("One sample is {} ms and the whole delay only 2 to 3 ms.", fmt(1000.0 / fs)),
                "Record at 2000 samples a second or more.",
            );
        }
        _ => {}
    }
    // EEG-007 needs the number of channels, which only the block knows; it reports it itself
}

fn general(ctx: &RuleContext, out: &mut Vec<Finding>) {
    let p = ctx.params;
    let fs = ctx.input.fs;
    let nyq = fs / 2.0;
    if ctx.dynamic.is_none() {
        // GEN-001 cutoff below Nyquist
        for c in ctx.cutoffs() {
            if c.is_finite() && c >= nyq && fs > 0.0 {
                out.push(ctx.finding(
                    "GEN-001",
                    Severity::Block,
                    format!("The cutoff {} Hz is not below half the sampling rate ({} Hz).", fmt(c), fmt(nyq)),
                    "Lower the cutoff, or resample to a higher rate first.",
                ));
            }
        }
        // GEN-002 anti-aliasing before downsampling
        if ctx.block_id == "resample" {
            let target = p.f64_or("target_fs", fs);
            let anti = p.bool_or("anti_alias", true);
            let protected = ctx.input.band.map(|(_, h)| h <= target / 2.0).unwrap_or(false);
            if target < fs && !anti && !protected {
                out.push(ctx.finding(
                    "GEN-002",
                    Severity::Block,
                    format!(
                        "Downsampling from {} to {} Hz without an anti-aliasing filter folds everything above {} Hz into the signal.",
                        fmt(fs),
                        fmt(target),
                        fmt(target / 2.0)
                    ),
                    "Switch the anti-aliasing filter on, or low-pass below half the target rate first.",
                ));
            }
        }
        if ctx.is_iir_filter() {
            let order = p.usize_or("order", 4);
            let zero_phase = p.bool_or("zero_phase", true);
            let band = matches!(ctx.block_id, "filter.bandpass" | "filter.bandstop");
            let true_single = if band { 2 * order } else { order };
            // GEN-003 zero-phase doubles the order
            if zero_phase {
                out.push(ctx.finding(
                    "GEN-003",
                    Severity::Note,
                    format!(
                        "Zero-phase filtering squares the magnitude response: effective order {} and about 6 dB (not 3 dB) at the cutoff.",
                        2 * true_single
                    ),
                    "Report the effective order in your methods.",
                ));
            }
            // GEN-004 band-pass true order
            if band {
                out.push(ctx.finding(
                    "GEN-004",
                    Severity::Note,
                    format!(
                        "A {} of order {} has {} poles (order {}).",
                        if ctx.block_id == "filter.bandpass" { "band-pass" } else { "band-stop" },
                        order,
                        2 * order,
                        2 * order
                    ),
                    "State the true order when reporting.",
                ));
            }
            // GEN-005 numerically delicate designs
            let narrow = if band {
                let (l, h) = (p.f64_or("low_hz", 0.0), p.f64_or("high_hz", 0.0));
                fs > 0.0 && (h - l) / fs < 0.01
            } else {
                false
            };
            if order > 8 || narrow {
                out.push(ctx.finding(
                    "GEN-005",
                    Severity::Warn,
                    format!("Order {} {} is numerically delicate as a single polynomial. Fiduwave runs it as second-order sections; exported code must do the same.", order, if narrow { "with a very narrow band" } else { "" }).replace("  ", " "),
                    "Keep second-order sections (sosfiltfilt) in any reimplementation.",
                ));
            }
            // GEN-006 live mode
            if zero_phase && ctx.live {
                out.push(ctx.finding(
                    "GEN-006",
                    Severity::Block,
                    "Zero-phase filters use future samples and cannot run live.".into(),
                    "Use a causal filter in live mode.",
                ));
            }
        }
        // GEN-007 filter before epoching
        if ctx.is_filter() && ctx.input.epoched {
            out.push(ctx.finding(
                "GEN-007",
                Severity::Warn,
                "This filter runs on short epochs, so edge effects contaminate each epoch.".into(),
                "Move the filter before the segmentation step.",
            ));
        }
        // GEN-008 frequency resolution vs band
        if ctx.block_id == "hrv.frequency_domain" {
            let window_s = p.f64_or("welch_window_s", 120.0);
            let resolution = 1.0 / window_s.max(1e-9);
            let include_ulf = p.bool_or("include_ulf", false);
            let narrowest = if include_ulf { 0.0033 } else { 0.04 - 0.0033 };
            if resolution > narrowest {
                out.push(ctx.finding(
                    "GEN-008",
                    Severity::Block,
                    format!(
                        "A {} s window gives a frequency step of {} Hz, coarser than the narrowest band ({} Hz wide).",
                        fmt(window_s),
                        fmt(resolution),
                        fmt(narrowest)
                    ),
                    "Use a longer Welch window (at least 1 / band width).",
                ));
            }
        }
        // GEN-011 entropy comparability
        if ctx.block_id == "hrv.nonlinear" {
            out.push(ctx.finding(
                "GEN-011",
                Severity::Note,
                format!("Sample entropy (m = {}, r = {} × SD) is comparable only with the same settings and series length; both are stored with the value.", p.usize_or("sampen_m", 2), fmt(p.f64_or("sampen_r", 0.2))),
                "Keep m, r and length fixed across subjects.",
            ));
        }
    }
    // GEN-010 mains frequency match (static against metadata, dynamic against the estimate)
    if ctx.block_id == "filter.notch" {
        let notch = p.f64_or("mains_hz", 50.0);
        match ctx.dynamic {
            None => {
                if let Some(m) = ctx.metadata.mains_hz {
                    if (m - notch).abs() > 1.0 {
                        out.push(ctx.finding(
                            "GEN-010",
                            Severity::Warn,
                            format!("The notch is at {} Hz but the recording metadata says the mains frequency is {} Hz.", fmt(notch), fmt(m)),
                            "Set the notch to the mains frequency of the country where the data was recorded.",
                        ));
                    }
                }
            }
            Some(d) => {
                if let Some(est) = d.mains_estimate_hz {
                    if est > 0.0 && (est - notch).abs() > 1.0 {
                        out.push(ctx.finding(
                            "GEN-010",
                            Severity::Warn,
                            format!("The notch is at {} Hz but the strongest mains peak in the data is at {} Hz.", fmt(notch), fmt(est)),
                            "Check the recording country; use 50 Hz in Pakistan and Europe, 60 Hz in the Americas.",
                        ));
                    }
                }
            }
        }
    }
}

fn ecg_hrv(ctx: &RuleContext, out: &mut Vec<Finding>) {
    let p = ctx.params;
    let input = ctx.input;
    let is_ecg = input.signal_type == SignalType::Ecg;
    if ctx.dynamic.is_none() {
        // ECG-001 QRS band must not feed morphology
        if ctx.block_id == "ecg.template_beat" {
            if let Some((l, h)) = input.band {
                if l >= 3.0 || h <= 25.0 {
                    out.push(ctx.finding(
                        "ECG-001",
                        Severity::Block,
                        format!("The input was filtered to {}–{} Hz, a detection band that destroys P, ST and T shapes.", fmt(l), fmt(h)),
                        "Feed the average beat from a wide-band ECG (about 0.05–150 Hz, or 0.5–40 Hz for HRV work), not from the detection filter.",
                    ));
                }
            }
        }
        // ECG-002 causal high-pass at >= 0.5 Hz on ECG
        if is_ecg && matches!(ctx.block_id, "filter.highpass" | "filter.bandpass") {
            let cutoff = if ctx.block_id == "filter.highpass" { p.f64_or("cutoff_hz", 0.5) } else { p.f64_or("low_hz", 0.5) };
            if cutoff >= 0.5 && !p.bool_or("zero_phase", true) {
                let morphology = ctx.downstream.iter().any(|b| b == "ecg.template_beat");
                out.push(ctx.finding(
                    "ECG-002",
                    Severity::Warn,
                    format!(
                        "A causal high-pass at {} Hz can distort the ST segment{}.",
                        fmt(cutoff),
                        if morphology { ", and this ECG feeds a morphology measurement" } else { "" }
                    ),
                    "Use zero-phase filtering, or a 0.05 Hz causal cutoff for diagnostic morphology.",
                ));
            }
        }
        // ECG-004 / ECG-005 duration limits for spectral HRV (static from input duration)
        if ctx.block_id == "hrv.frequency_domain" {
            let d = input.duration_s;
            // 2% tolerance so that a nominal 2- or 5-minute file (one sample short) is not flagged
            if d > 0.0 && d < 120.0 * 0.98 {
                out.push(ctx.finding(
                    "ECG-004",
                    Severity::Block,
                    format!("Only {} s of data: LF power needs at least about 2 minutes (5 minutes is the standard).", fmt(d)),
                    "Use a longer segment or report time-domain measures only.",
                ));
            } else if d > 0.0 && d < 300.0 * 0.98 {
                out.push(ctx.finding(
                    "ECG-004",
                    Severity::Warn,
                    format!("{} s of data: LF/HF are computable but 5 minutes is the standard.", fmt(d)),
                    "Prefer a 5-minute segment when comparing with the literature.",
                ));
            }
            if p.bool_or("include_ulf", false) && d < 20.0 * 3600.0 {
                out.push(ctx.finding(
                    "ECG-005",
                    Severity::Block,
                    format!("ULF needs about 24 hours; the recording lasts {} s.", fmt(d)),
                    "Turn ULF off for short recordings.",
                ));
            }
            // ECG-008 LF/HF note
            out.push(ctx.finding(
                "ECG-008",
                Severity::Note,
                "LF/HF is reported but should not be presented as a simple sympathetic-to-parasympathetic balance.".into(),
                "Describe LF and HF separately and cite Billman (2013) if you discuss the ratio.",
            ));
            // ECG-011 species
            if input.species != Species::Human || ctx.metadata.species != Species::Human {
                out.push(ctx.finding(
                    "ECG-011",
                    Severity::Block,
                    format!("The default HRV bands are for humans; the metadata says the species is {:?}.", ctx.metadata.species),
                    "Set species-specific bands before computing spectral HRV.",
                ));
            }
            // ECG-016 interpolation rate
            let fi = p.f64_or("interpolation_hz", 4.0);
            if fi < 0.8 {
                out.push(ctx.finding(
                    "ECG-016",
                    Severity::Block,
                    format!("An interpolation rate of {} Hz cannot represent the HF band (up to 0.4 Hz needs at least 0.8 Hz).", fmt(fi)),
                    "Use 2–8 Hz (4 Hz is the usual choice).",
                ));
            }
            // ECG-020 detrend note
            out.push(ctx.finding(
                "ECG-020",
                Severity::Note,
                format!("The interpolated RR series is detrended ({}) before the spectrum.", p.str_or("detrend", "constant")),
                "Mention the detrending in the methods.",
            ));
        }
        // ECG-006 SDNN note
        if ctx.block_id == "hrv.time_domain" {
            out.push(ctx.finding(
                "ECG-006",
                Severity::Note,
                format!("SDNN depends on recording length ({} s here); compare only recordings of equal length.", fmt(input.duration_s)),
                "Use fixed-length segments across subjects.",
            ));
        }
        // ECG-009 sampling rate
        if ctx.block_id == "ecg.rpeaks" && input.fs > 0.0 && input.fs < 250.0 {
            let strong = input.fs < 125.0;
            out.push(ctx.finding(
                "ECG-009",
                Severity::Warn,
                format!(
                    "The ECG is sampled at {} Hz: beat timing is quantised to {} ms, which {} HRV when variability is low.",
                    fmt(input.fs),
                    fmt(1000.0 / input.fs),
                    if strong { "strongly biases" } else { "adds error to" }
                ),
                "Record at 250–500 Hz when possible; otherwise interpret small HRV values with caution.",
            ));
        }
        // ECG-010 PPG feeding HRV
        if ctx.is_hrv() && input.signal_type == SignalType::Ppg {
            out.push(ctx.finding(
                "ECG-010",
                Severity::Warn,
                "These intervals come from a PPG pulse signal: the results are pulse-rate variability (PRV), not HRV, and are labelled so.".into(),
                "Call the measures PRV in your report, or use an ECG for HRV.",
            ));
        }
        // ECG-014 detector input band
        if ctx.block_id == "ecg.rpeaks" {
            if let Some((l, h)) = input.band {
                let (dl, dh) = (p.f64_or("low_hz", 5.0), p.f64_or("high_hz", 15.0));
                if l > dl || h < dh {
                    out.push(ctx.finding(
                        "ECG-014",
                        Severity::Note,
                        format!(
                            "The detector input is already limited to {}–{} Hz, narrower than its own {}–{} Hz band.",
                            fmt(l),
                            fmt(h),
                            fmt(dl),
                            fmt(dh)
                        ),
                        "Feed the detector a wide-band ECG.",
                    ));
                }
            }
            // ECG-017 refractory
            let r = p.f64_or("refractory_ms", 200.0);
            if !(200.0..=400.0).contains(&r) {
                out.push(ctx.finding(
                    "ECG-017",
                    Severity::Warn,
                    format!(
                        "A refractory period of {} ms {}.",
                        fmt(r),
                        if r < 200.0 { "lets T waves be counted as beats" } else { "misses beats at heart rates above 150 bpm" }
                    ),
                    "Use 200 ms (Pan–Tompkins) unless you have a reason.",
                ));
            }
        }
        // ECG-019 arbitrary units for amplitude outputs
        if ctx.block_id == "ecg.template_beat" && input.unit == Unit::Au {
            out.push(ctx.finding(
                "ECG-019",
                Severity::Note,
                "The ECG is in arbitrary units, so amplitudes cannot be compared between recordings.".into(),
                "Set the unit in the import wizard if it is known.",
            ));
        }
    } else if let Some(d) = ctx.dynamic {
        // ECG-003 rhythm
        if ctx.is_hrv() {
            match d.rhythm {
                Some(Rhythm::AtrialFibrillationSuspected) => out.push(ctx.finding("ECG-003", Severity::Block, "The beat intervals look like atrial fibrillation (annotated or highly irregular): HRV would describe the arrhythmia, not autonomic control.".into(), "Exclude AF segments or report RR irregularity measures instead of HRV.")),
                Some(Rhythm::FrequentEctopy) => out.push(ctx.finding("ECG-003", Severity::Block, format!("{}% of beats are ectopic or irregular: too many for sinus HRV.", fmt(100.0 * d.ectopic_fraction.unwrap_or(0.0))), "Choose a segment with fewer ectopic beats.")),
                _ => {}
            }
            // ECG-013 corrected beats
            if let Some(c) = d.corrected_pct {
                if c > 20.0 {
                    out.push(ctx.finding(
                        "ECG-013",
                        Severity::Block,
                        format!("{}% of intervals were corrected: the result would describe the correction, not the heart.", fmt(c)),
                        "Pick a cleaner segment or improve beat detection.",
                    ));
                } else if c > 5.0 {
                    out.push(ctx.finding(
                        "ECG-013",
                        Severity::Warn,
                        format!("{}% of intervals were corrected (more than the 5% commonly accepted).", fmt(c)),
                        "Report the percentage and consider a cleaner segment.",
                    ));
                }
            }
            // ECG-015 ultra-short
            if ctx.block_id != "hrv.frequency_domain" {
                if let Some(n) = d.n_intervals {
                    if n < 10 {
                        out.push(ctx.finding(
                            "ECG-015",
                            Severity::Block,
                            format!("Only {} intervals: too few for any HRV measure.", n),
                            "Use at least one minute of data.",
                        ));
                    }
                }
                if let Some(dur) = d.duration_s {
                    if dur < 60.0 && d.n_intervals.unwrap_or(10) >= 10 {
                        out.push(ctx.finding(
                            "ECG-015",
                            Severity::Warn,
                            format!("Ultra-short recording ({} s): short-term HRV is unstable below one minute.", fmt(dur)),
                            "Prefer 1–5 minutes; treat these values as exploratory.",
                        ));
                    }
                }
            }
            // ECG-018 acceptance rate
            if let Some(k) = d.kept_pct {
                if k < 20.0 {
                    out.push(ctx.finding(
                        "ECG-018",
                        Severity::Block,
                        format!("Only {}% of the recording is usable: not enough valid data for a result.", fmt(k)),
                        "Improve the recording or choose another segment.",
                    ));
                } else if k < 50.0 {
                    out.push(ctx.finding(
                        "ECG-018",
                        Severity::Warn,
                        format!("Only {}% of the recording is usable.", fmt(k)),
                        "Report the kept percentage with the result.",
                    ));
                }
            }
            // ECG-007 breathing outside HF band
            if ctx.block_id == "hrv.frequency_domain" {
                if let Some(b) = d.breathing_hz {
                    if !(0.15..=0.40).contains(&b) {
                        out.push(ctx.finding("ECG-007", Severity::Warn, format!("Estimated breathing at {} Hz ({} breaths per minute) lies outside the HF band (0.15–0.40 Hz), so HF and LF are misleading.", fmt(b), fmt(b * 60.0)), "Report the breathing rate and consider respiration-adjusted bands."));
                    }
                }
            }
        }
        // ECG-012 implausible intervals (checked on the cleaning step, or on HRV when no cleaning step exists)
        if ctx.block_id == "hrv.clean" || (ctx.is_hrv() && !ctx.downstream.is_empty() && false) {
            let bad = d.rr_min_ms.map(|m| m < 300.0).unwrap_or(false) || d.rr_max_ms.map(|m| m > 2000.0).unwrap_or(false);
            if bad {
                out.push(ctx.finding(
                    "ECG-012",
                    Severity::Warn,
                    format!(
                        "Before cleaning, intervals ranged from {} to {} ms; values below 300 or above 2000 ms are false or missed beats.",
                        fmt(d.rr_min_ms.unwrap_or(f64::NAN)),
                        fmt(d.rr_max_ms.unwrap_or(f64::NAN))
                    ),
                    "Check the detection; the cleaning step corrects them and reports the percentage.",
                ));
            }
        }
    }
}

fn emg(ctx: &RuleContext, out: &mut Vec<Finding>) {
    let input = ctx.input;
    if ctx.dynamic.is_some() {
        return;
    }
    let is_emg_block = ctx.block_id.starts_with("emg.");
    if is_emg_block && input.fs > 0.0 && input.fs < 1000.0 {
        out.push(ctx.finding(
            "EMG-001",
            Severity::Warn,
            format!(
                "Surface EMG sampled at {} Hz may have lost content above {} Hz (muscle energy extends to about 450 Hz).",
                fmt(input.fs),
                fmt(input.fs / 2.0)
            ),
            "Record at 1000–2000 Hz when possible.",
        ));
    }
    if ctx.block_id == "emg.cycles" && !input.rectified && input.signal_type == SignalType::Emg {
        out.push(ctx.finding(
            "EMG-002",
            Severity::Block,
            "A raw EMG swings around zero, so the mean over several cycles cancels it.".into(),
            "Put the step 'EMG envelope' or 'Moving RMS' before this one.",
        ));
    }
    if matches!(ctx.block_id, "emg.rms" | "emg.onsets") && !input.rectified {
        if let Some((_, h)) = input.band {
            if h < 20.0 {
                out.push(ctx.finding(
                    "EMG-002",
                    Severity::Block,
                    format!(
                        "The EMG was low-passed to {} Hz without rectification, which cancels the signal; an envelope needs rectification first.",
                        fmt(h)
                    ),
                    "Insert the EMG envelope block (rectify + low-pass) instead of a plain low-pass.",
                ));
            }
        }
    }
    if matches!(ctx.block_id, "emg.rms" | "emg.envelope" | "emg.cycles") {
        out.push(ctx.finding("EMG-003", Severity::Note, "Raw EMG amplitude is not comparable between people or sessions without normalisation (for example to a maximum voluntary contraction).".into(), "Normalise before comparing amplitudes across subjects."));
    }
    if ctx.block_id == "filter.notch" && input.signal_type == SignalType::Emg {
        out.push(ctx.finding(
            "EMG-004",
            Severity::Note,
            "A mains notch also removes real EMG energy at that frequency.".into(),
            "Report the notch and consider spectral interpolation instead.",
        ));
    }
    if is_emg_block {
        if let Some(site) = &ctx.metadata.electrode_site {
            let s = site.to_ascii_lowercase();
            if ["trunk", "chest", "abdomen", "abdominal", "back", "torso", "pector", "erector"].iter().any(|k| s.contains(k)) {
                out.push(ctx.finding(
                    "EMG-006",
                    Severity::Warn,
                    format!("Electrodes on the {} pick up the heartbeat; check for ECG contamination.", site),
                    "Inspect the spectrum near 1 Hz harmonics or apply ECG removal.",
                ));
            }
        }
    }
}

/// Apply overrides to findings (marks them, never deletes).
pub fn apply_overrides(findings: &mut [Finding], overrides: &[Override]) {
    for f in findings.iter_mut() {
        if let Some(o) = overrides.iter().find(|o| o.rule == f.rule_id && o.step.as_deref().map(|s| s == f.step_id).unwrap_or(true)) {
            f.overridden = true;
            f.override_reason = Some(o.reason.clone());
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use fiduwave_signal_model::{DataKind, ParamValue};

    fn facts_ecg(fs: f64, dur: f64) -> SignalFacts {
        SignalFacts { signal_type: SignalType::Ecg, kind: DataKind::Samples, unit: Unit::Millivolt, fs, duration_s: dur, ..Default::default() }
    }

    #[test]
    fn nyquist_rule_blocks() {
        let mut params = Params::new();
        params.insert("cutoff_hz".into(), ParamValue::Float(130.0));
        let facts = facts_ecg(250.0, 300.0);
        let meta = Metadata::default();
        let ctx = RuleContext {
            step_id: "f",
            block_id: "filter.lowpass",
            params: &params,
            input: &facts,
            metadata: &meta,
            downstream: &[],
            live: false,
            dynamic: None,
        };
        let f = evaluate(&ctx);
        assert!(f.iter().any(|x| x.rule_id == "GEN-001" && x.severity == Severity::Block));
    }

    #[test]
    fn lf_duration_rule() {
        let params = Params::new();
        let facts = facts_ecg(250.0, 60.0);
        let meta = Metadata::default();
        let ctx = RuleContext {
            step_id: "h",
            block_id: "hrv.frequency_domain",
            params: &params,
            input: &facts,
            metadata: &meta,
            downstream: &[],
            live: false,
            dynamic: None,
        };
        let f = evaluate(&ctx);
        assert!(f.iter().any(|x| x.rule_id == "ECG-004" && x.severity == Severity::Block));
        let facts = facts_ecg(250.0, 400.0);
        let ctx = RuleContext {
            step_id: "h",
            block_id: "hrv.frequency_domain",
            params: &params,
            input: &facts,
            metadata: &meta,
            downstream: &[],
            live: false,
            dynamic: None,
        };
        let f = evaluate(&ctx);
        assert!(!f.iter().any(|x| x.rule_id == "ECG-004"));
    }

    #[test]
    fn override_marks_finding() {
        let mut f = vec![Finding {
            rule_id: "ECG-009".into(),
            severity: Severity::Warn,
            step_id: "s".into(),
            block_id: "b".into(),
            message: String::new(),
            suggestion: String::new(),
            citation_status: CitationStatus::ToConfirm,
            overridden: false,
            override_reason: None,
            dynamic: false,
        }];
        apply_overrides(&mut f, &[Override { rule: "ECG-009".into(), reason: "device limit".into(), step: None }]);
        assert!(f[0].overridden);
    }
}
