//! Methods paragraph (E5): fixed sentences per block filled with the parameters that actually ran.

use crate::block;
use crate::exec::{RunRecord, StepStatus};
use crate::file::Pipeline;
use fiduwave_help::fmt_num;

pub fn paragraph(pipeline: &Pipeline, record: &RunRecord) -> String {
    let mut parts: Vec<String> = Vec::new();
    let r = &record.recording;
    parts.push(format!(
        "Signals were processed with {} {} ({}, {}), an offline Rust application. The {}channel '{}' ({} Hz, {} s, {}) was analysed with the pipeline '{}' (hash {}).",
        record.software.name,
        record.software.version,
        record.software.os,
        record.software.arch,
        if r.signal_type == fiduwave_signal_model::SignalType::Unknown { String::new() } else { format!("{} ", r.signal_type.name()) },
        r.channel,
        fmt_num(r.fs),
        fmt_num(r.duration_s),
        r.unit.symbol(),
        pipeline.pipeline.name,
        &record.pipeline_hash[..12.min(record.pipeline_hash.len())]
    ));
    for s in &record.steps {
        if !s.enabled || matches!(s.status, StepStatus::Disabled) {
            continue;
        }
        if let Some(def) = block(&s.block_id) {
            let text = (def.methods)(&s.params, &s.facts_in);
            match &s.status {
                StepStatus::Refused(reason) => parts.push(format!("{text} This result was refused: {reason}")),
                StepStatus::Failed(e) => parts.push(format!("{text} (This step failed: {e}.)")),
                _ => parts.push(text),
            }
        }
    }
    if let Some(k) = record.kept_pct {
        parts.push(format!("{}% of the recording passed the quality screening.", fmt_num(k)));
    }
    let corrected: Vec<String> =
        record.outputs.iter().filter(|(k, _)| k.ends_with(".corrected_pct")).map(|(_, v)| format!("{}%", fmt_num(v.value))).collect();
    if !corrected.is_empty() {
        parts.push(format!("The share of corrected beat intervals was {}.", corrected.join(", ")));
    }
    let overrides: Vec<String> = record.overrides.iter().map(|o| format!("{} ({})", o.rule, o.reason)).collect();
    if !overrides.is_empty() {
        parts.push(format!("The following validity rules were overridden with a stated reason: {}.", overrides.join("; ")));
    }
    let warns: Vec<String> = record
        .findings
        .iter()
        .filter(|f| f.severity == fiduwave_rules::Severity::Warn)
        .map(|f| f.rule_id.clone())
        .collect::<std::collections::BTreeSet<_>>()
        .into_iter()
        .collect();
    if !warns.is_empty() {
        parts.push(format!("Validity warnings raised: {}.", warns.join(", ")));
    }
    parts.join(" ")
}
