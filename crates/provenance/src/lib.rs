//! Trust card (F3), Markdown/JSON reports and the reproducibility folder (E1, E5, E7).

pub mod figures;
use fiduwave_help::{HelpLevel, HelpRegistry, count, fmt_num, fmt_value, with_unit};
use fiduwave_pipeline::{Pipeline, RunRecord, StepStatus, block, export, names_of};
use fiduwave_robustness::{RobustnessReport, Verdict};
use fiduwave_rules::{Finding, Severity};
pub use figures::{figure_svg, write_figures};
use serde::{Deserialize, Serialize};
use std::path::Path;

/// How the one-line summary ends before the robustness test.
pub const NOT_TESTED: &str = " | robustness not tested";

/// Optional synchronisation error carried into the card (D6).
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct SyncSummary {
    pub method: String,
    pub offset_s: f64,
    pub skew_ppm: f64,
    pub uncertainty_s: f64,
}

#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct TrustCard {
    pub result_label: String,
    pub result_key: Option<String>,
    pub value: Option<f64>,
    pub unit: String,
    pub refused: Option<String>,
    /// Why there is no main result, when the step that should give it failed.
    #[serde(default)]
    pub missing: Option<String>,
    pub range: Option<(f64, f64)>,
    pub median: Option<f64>,
    pub n_variants: usize,
    pub n_variants_refused: usize,
    pub verdict: Verdict,
    pub stability_statement: Option<String>,
    pub kept_pct: Option<f64>,
    pub corrected_pct: Option<f64>,
    pub n_blocks: usize,
    pub n_warnings: usize,
    pub n_notes: usize,
    pub findings: Vec<Finding>,
    pub overrides: Vec<fiduwave_rules::Override>,
    pub sync: Option<SyncSummary>,
    pub most_sensitive: Vec<(String, f64)>,
}

/// The name people know for an output such as `td.rmssd`: RMSSD.
pub fn output_name(record: &RunRecord, key: &str) -> Option<String> {
    let (step, output) = key.split_once('.')?;
    let done = record.steps.iter().find(|s| s.step_id == step)?;
    let numbers: Vec<_> = done.scalars.iter().collect();
    let place = numbers.iter().position(|(k, _)| *k == output)?;
    Some(names_of(block(&done.block_id), &numbers).swap_remove(place))
}

impl TrustCard {
    pub fn build(record: &RunRecord, robustness: Option<&RobustnessReport>, sync: Option<SyncSummary>) -> TrustCard {
        let target = record.target.as_ref();
        let named = |statement: &str| match statement.split_once(' ') {
            Some((key, rest)) => format!("{} {rest}", output_name(record, key).unwrap_or_else(|| key.to_string())),
            None => statement.to_string(),
        };
        let corrected = record.outputs.iter().find(|(k, _)| k.ends_with(".corrected_pct")).map(|(_, v)| v.value);
        let mut findings = record.findings.clone();
        findings.sort_by(|a, b| b.severity.cmp(&a.severity).then(a.rule_id.cmp(&b.rule_id)));
        TrustCard {
            result_label: target
                .map(|t| output_name(record, &t.key).unwrap_or_else(|| t.label.replace('_', " ")))
                .unwrap_or_else(|| "no main result".into()),
            result_key: target.map(|t| t.key.clone()),
            value: target.map(|t| t.value),
            unit: target.map(|t| t.unit.clone()).unwrap_or_default(),
            refused: record.refused.clone(),
            missing: record.missing.clone(),
            range: robustness.and_then(|r| Some((r.min?, r.max?))),
            median: robustness.and_then(|r| r.median),
            n_variants: robustness.map(|r| r.n_variants).unwrap_or(0),
            n_variants_refused: robustness.map(|r| r.n_refused).unwrap_or(0),
            verdict: robustness.map(|r| r.verdict()).unwrap_or(Verdict::Unknown),
            stability_statement: robustness
                .and_then(|r| r.stability.as_ref().map(|s| format!("{} holds in {} of {} variants", named(&s.statement), s.holds_in, s.out_of))),
            kept_pct: record.kept_pct,
            corrected_pct: corrected,
            n_blocks: findings.iter().filter(|f| f.severity == Severity::Block).count(),
            n_warnings: findings.iter().filter(|f| f.severity == Severity::Warn).count(),
            n_notes: findings.iter().filter(|f| f.severity == Severity::Note).count(),
            findings,
            overrides: record.overrides.clone(),
            sync,
            most_sensitive: robustness
                .map(|r| r.sensitivity.iter().take(3).map(|s| (format!("{}.{}", s.step, s.param), s.max_abs_change)).collect())
                .unwrap_or_default(),
        }
    }

    /// The verdict and what it is about.
    pub fn verdict_text(&self) -> String {
        self.verdict.about(self.stability_statement.is_some())
    }

    /// One-line summary for the trust bar.
    pub fn bar_text(&self) -> String {
        match (&self.refused, self.value) {
            (Some(r), _) => format!("REFUSED: {r}"),
            (None, Some(v)) => {
                let mut s = format!("{} {}", self.result_label, with_unit(fmt_num(v), &self.unit));
                if let Some((lo, hi)) = self.range {
                    s.push_str(&format!(" | range {} to {}", fmt_num(lo), fmt_num(hi)));
                }
                let is_that = self.result_key.as_ref().is_some_and(|key| key.ends_with(".kept_pct"));
                if let Some(k) = self.kept_pct.filter(|_| !is_that) {
                    s.push_str(&format!(" | kept {}%", fmt_num(k)));
                }
                if self.n_warnings > 0 {
                    s.push_str(&format!(" | {}", fiduwave_help::count(self.n_warnings, "warning")));
                }
                s.push_str(&if self.verdict == Verdict::Unknown { NOT_TESTED.to_string() } else { format!(" | {}", self.verdict_text()) });
                s
            }
            (None, None) => {
                let why = self.missing.as_ref().map(|m| format!(": {m}")).unwrap_or_default();
                let kept = self.kept_pct.map(|k| format!(" | kept {}%", fmt_num(k))).unwrap_or_default();
                format!("no main result{why}{kept}")
            }
        }
    }

    pub fn to_markdown(&self) -> String {
        let help = HelpRegistry::builtin();
        let mut s = String::new();
        s.push_str("## Trust card\n\n");
        s.push_str("| Item | Value |\n|---|---|\n");
        let result = match (self.value, &self.refused, &self.missing) {
            (Some(v), _, _) => format!("**{}** = {}", self.result_label, with_unit(fmt_num(v), &self.unit)),
            (None, Some(_), _) => format!("**{}**: refused", self.result_label),
            (None, None, Some(why)) => format!("none: {why}"),
            (None, None, None) => "none".into(),
        };
        s.push_str(&format!("| Result | {result} |\n"));
        if let Some(r) = &self.refused {
            s.push_str(&format!("| Refused | {r} |\n"));
        }
        if let Some((lo, hi)) = self.range {
            s.push_str(&format!(
                "| Range across {} alternative settings | {} to {} (median {}) |\n",
                self.n_variants,
                fmt_num(lo),
                with_unit(fmt_num(hi), &self.unit),
                self.median.map(fmt_num).unwrap_or_default()
            ));
        }
        s.push_str(&format!("| Verdict | {} |\n", self.verdict_text()));
        if let Some(st) = &self.stability_statement {
            s.push_str(&format!("| Conclusion | {st} |\n"));
        }
        if let Some(k) = self.kept_pct {
            s.push_str(&format!("| Data kept | {}% |\n", fmt_num(k)));
        }
        if let Some(c) = self.corrected_pct {
            s.push_str(&format!("| Beats corrected | {}% |\n", fmt_num(c)));
        }
        if let Some(sy) = &self.sync {
            s.push_str(&format!(
                "| Sync | {} offset {} s, skew {} ppm, ± {} s |\n",
                sy.method,
                fmt_num(sy.offset_s),
                fmt_num(sy.skew_ppm),
                fmt_num(sy.uncertainty_s)
            ));
        }
        s.push_str(&format!("| Rules | {} blocked, {}, {} |\n", self.n_blocks, count(self.n_warnings, "warning"), count(self.n_notes, "note")));
        if !self.most_sensitive.is_empty() {
            let items: Vec<String> = self.most_sensitive.iter().map(|(k, v)| format!("{k} (±{})", with_unit(fmt_num(*v), &self.unit))).collect();
            s.push_str(&format!("| Most sensitive settings | {} |\n", items.join(", ")));
        }
        if !self.findings.is_empty() {
            s.push_str("\n### Findings\n\n");
            for f in &self.findings {
                let name = help.get(&format!("rule.{}", f.rule_id)).map(|e| e.name.clone()).unwrap_or_default();
                s.push_str(&format!(
                    "- **{}** {} ({}, step `{}`){}: {} _{}_\n",
                    f.severity.label(),
                    f.rule_id,
                    name,
                    f.step_id,
                    if f.overridden { format!(", overridden: {}", f.override_reason.clone().unwrap_or_default()) } else { String::new() },
                    f.message,
                    f.suggestion
                ));
            }
        }
        if !self.overrides.is_empty() {
            s.push_str("\n### Overrides\n\n");
            for o in &self.overrides {
                s.push_str(&format!("- {}: {}\n", o.rule, o.reason));
            }
        }
        s
    }
}

/// Full Markdown report.
pub fn report_markdown(pipeline: &Pipeline, record: &RunRecord, robustness: Option<&RobustnessReport>, card: &TrustCard) -> String {
    let help = HelpRegistry::builtin();
    let mut s = String::new();
    s.push_str(&format!("# Fiduwave report: {}\n\n", pipeline.pipeline.name));
    let time = record.started_at.replace('T', " ").replace('Z', " UTC");
    s.push_str(&format!(
        "Run at {time} with {} {} ({} {}).\n\n",
        record.software.name, record.software.version, record.software.os, record.software.arch
    ));
    let r = &record.recording;
    s.push_str("## Recording\n\n");
    s.push_str(&format!(
        "- Id: `{}`\n- Channel: {} ({}, {} Hz, {} samples, {} s, {})\n",
        r.id,
        r.channel,
        r.signal_type.name(),
        fmt_num(r.fs),
        r.n_samples,
        fmt_num(r.duration_s),
        r.unit.symbol()
    ));
    if let Some(src) = &r.source {
        s.push_str(&format!("- Source file: `{}` ({} bytes, BLAKE3 `{}`)\n", src.path, src.bytes, src.blake3));
    }
    s.push_str(&format!("- Pipeline hash: `{}`\n\n", record.pipeline_hash));
    s.push_str(&card.to_markdown());
    s.push_str("\n## Results\n");
    for step in &record.steps {
        let numbers = record.numbers_of(step);
        if numbers.is_empty() {
            continue;
        }
        s.push_str(&format!("\n### {} (step `{}`)\n\n| Result | Value | Meaning | Key |\n|---|---|---|---|\n", step.block_name, step.step_id));
        for (name, key, v) in numbers {
            let what = help.render(&v.help_id, &std::collections::HashMap::new(), HelpLevel::Researcher).map(|h| h.what).unwrap_or_default();
            s.push_str(&format!("| {name} | {} | {what} | `{key}` |\n", with_unit(fmt_value(&key, v.value), &v.unit)));
        }
    }
    s.push_str("\n## Steps\n\n| Step | Block | Status | Parameters | Time |\n|---|---|---|---|---|\n");
    for st in &record.steps {
        let status = match &st.status {
            StepStatus::Ok => "ok".to_string(),
            StepStatus::Disabled => "disabled".into(),
            StepStatus::Skipped(r) => format!("skipped: {r}"),
            StepStatus::Refused(r) => format!("refused: {r}"),
            StepStatus::Failed(r) => format!("failed: {r}"),
            StepStatus::Blocked => "blocked".into(),
        };
        let params: Vec<String> = st.params.iter().map(|(k, v)| format!("{k}={}", v.display())).collect();
        s.push_str(&format!("| {} | {} | {} | {} | {} ms |\n", st.step_id, st.block_name, status, params.join(", "), fmt_num(st.elapsed_ms)));
    }
    if let Some(rb) = robustness {
        s.push_str("\n## Robustness\n\n");
        s.push_str(&format!(
            "Target `{}`: baseline {}, {} variants ({} refused), range {} to {}, relative range {}%.\n\n",
            rb.target,
            with_unit(rb.baseline.map(fmt_num).unwrap_or_default(), &rb.unit),
            rb.n_variants,
            rb.n_refused,
            rb.min.map(fmt_num).unwrap_or_default(),
            rb.max.map(fmt_num).unwrap_or_default(),
            rb.relative_range_pct.map(fmt_num).unwrap_or_else(|| "n/a".into())
        ));
        s.push_str("| Setting | Largest change | Relative | Values |\n|---|---|---|---|\n");
        for sv in &rb.sensitivity {
            let vals: Vec<String> = sv.values.iter().map(|(l, v)| format!("{l} → {}", fmt_num(*v))).collect();
            s.push_str(&format!(
                "| {}.{} | {} | {}% | {} |\n",
                sv.step,
                sv.param,
                with_unit(fmt_num(sv.max_abs_change), &rb.unit),
                fmt_num(sv.max_rel_change_pct),
                vals.join("; ")
            ));
        }
        s.push_str("\n| Variant | Value |\n|---|---|\n");
        for v in &rb.results {
            s.push_str(&format!(
                "| {} | {} |\n",
                v.label,
                v.value.map(fmt_num).unwrap_or_else(|| format!("refused: {}", v.refused.clone().unwrap_or_default()))
            ));
        }
    }
    s.push_str("\n## Methods (draft paragraph)\n\n");
    s.push_str(&record.methods_text);
    s.push_str("\n\n## Rule citation status\n\nRules marked *to confirm* encode standard practice but their citation has not yet been verified against the primary source.\n\n");
    let mut seen = std::collections::BTreeSet::new();
    for f in &record.findings {
        if seen.insert(f.rule_id.clone()) {
            if let Some(def) = fiduwave_rules::library::find(&f.rule_id) {
                s.push_str(&format!("- {}: {} ({})\n", def.id, def.name, def.citation_status.with_source(def.citation)));
            }
        }
    }
    s
}

/// Write the reproducibility folder (E7): report, record, card, methods, pipeline and Python script.
pub fn write_report_folder(
    dir: &Path,
    pipeline: &Pipeline,
    record: &RunRecord,
    robustness: Option<&RobustnessReport>,
    sync: Option<SyncSummary>,
) -> Result<Vec<std::path::PathBuf>, String> {
    std::fs::create_dir_all(dir).map_err(|e| format!("{}: {e}", dir.display()))?;
    let card = TrustCard::build(record, robustness, sync);
    let mut written = Vec::new();
    let mut put = |name: &str, content: String| -> Result<(), String> {
        let p = dir.join(name);
        std::fs::write(&p, content).map_err(|e| format!("{}: {e}", p.display()))?;
        written.push(p);
        Ok(())
    };
    put("report.md", report_markdown(pipeline, record, robustness, &card))?;
    put("run-record.json", record.to_json())?;
    put("trust-card.json", serde_json::to_string_pretty(&card).unwrap_or_default())?;
    put("methods.txt", record.methods_text.clone())?;
    put("pipeline.toml", pipeline.to_toml())?;
    put("repeat_analysis.py", export::python_script(pipeline, Some(record)))?;
    if let Some(rb) = robustness {
        put("robustness.json", serde_json::to_string_pretty(rb).unwrap_or_default())?;
    }
    Ok(written)
}

/// Batch summary table (B10): one row per file.
pub fn batch_csv(rows: &[(String, Result<RunRecord, String>)]) -> String {
    let mut keys: Vec<String> = Vec::new();
    for (_, r) in rows {
        if let Ok(rec) = r {
            for k in rec.outputs.keys() {
                if !keys.contains(k) {
                    keys.push(k.clone());
                }
            }
        }
    }
    let mut s = String::from("file,status,kept_pct,blocks,warnings");
    for k in &keys {
        s.push(',');
        s.push_str(k);
    }
    s.push('\n');
    for (file, r) in rows {
        match r {
            Ok(rec) => {
                s.push_str(&format!(
                    "{file},{},{},{},{}",
                    rec.refused.as_deref().map(|_| "refused").unwrap_or("ok"),
                    rec.kept_pct.map(|k| format!("{k:.1}")).unwrap_or_default(),
                    rec.blocks().len(),
                    rec.warnings().len()
                ));
                for k in &keys {
                    s.push(',');
                    if let Some(v) = rec.outputs.get(k) {
                        s.push_str(&format!("{}", v.value));
                    }
                }
            }
            Err(e) => s.push_str(&format!("{file},error: {},,,", e.replace(',', ";"))),
        }
        s.push('\n');
    }
    s
}

#[cfg(test)]
mod tests {
    use super::*;
    use fiduwave_biosignal::synth::{EcgParams, synthetic_ecg};
    use fiduwave_pipeline::{RunOptions, run, templates};
    use fiduwave_signal_model::{Channel, Recording, SignalType, Unit};

    #[test]
    fn card_and_report_render() {
        let s = synthetic_ecg(&EcgParams { duration_s: 200.0, fs: 250.0, ..Default::default() });
        let mut rec = Recording::new("s");
        rec.channels.push(Channel::new("ECG", SignalType::Ecg, Unit::Millivolt, 250.0, s.ecg));
        let p = templates::load("hrv_short_term").unwrap();
        let r = run(&p, &rec, None, &RunOptions::default()).unwrap();
        let card = TrustCard::build(&r.record, None, None);
        assert!(card.bar_text().starts_with("RMSSD "), "{}", card.bar_text());
        let md = report_markdown(&p, &r.record, None, &card);
        assert!(md.contains("## Trust card"));
        assert!(md.contains("Pan–Tompkins"));
        let dir = std::env::temp_dir().join("fiduwave_report_test");
        let files = write_report_folder(&dir, &p, &r.record, None, None).unwrap();
        assert_eq!(files.len(), 6);
        std::fs::remove_dir_all(&dir).ok();
    }
}
