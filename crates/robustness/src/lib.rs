//! Robustness (F2): rerun the pipeline with every defensible alternative setting declared by the
//! blocks, report the range of the target result, rank the parameters by their influence (F5),
//! sample a representative subset when the full factorial is too large (F6), and test whether a
//! stated conclusion survives (F4).

use fiduwave_biosignal::Rng;
use fiduwave_pipeline::{Pipeline, RunOptions, STOPPED, block, run};
use fiduwave_signal_model::{ParamValue, Recording};
use rayon::prelude::*;
use serde::{Deserialize, Serialize};
use std::collections::BTreeMap;
use std::sync::atomic::Ordering;

#[derive(Debug, Clone, Copy, PartialEq, Serialize, Deserialize)]
#[serde(rename_all = "snake_case")]
pub enum Strategy {
    /// Change one parameter at a time (default; number of variants = number of alternatives).
    OneAtATime,
    /// Every combination, sampled down to `max_variants` with a fixed seed when larger (F6).
    Factorial { max_variants: usize, seed: u64 },
}

impl Default for Strategy {
    fn default() -> Self {
        Strategy::OneAtATime
    }
}

#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct Change {
    pub step: String,
    pub param: String,
    pub value: ParamValue,
}

#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct Variant {
    pub label: String,
    pub changes: Vec<Change>,
}

/// Every (step, param, alternative) triple available in the pipeline.
pub fn alternatives(pipeline: &Pipeline) -> Vec<Change> {
    let mut out = Vec::new();
    for step in pipeline.steps.iter().filter(|s| s.enabled) {
        if let Some(def) = block(&step.block) {
            let resolved = def.resolve_params(&step.params);
            for p in &def.params {
                for alt in &p.alternatives {
                    if resolved.get(p.id) != Some(alt) {
                        out.push(Change { step: step.id.clone(), param: p.id.to_string(), value: alt.clone() });
                    }
                }
            }
        }
    }
    out
}

/// Build the variant list for a strategy.
pub fn variants(pipeline: &Pipeline, strategy: Strategy) -> Vec<Variant> {
    let alts = alternatives(pipeline);
    match strategy {
        Strategy::OneAtATime => {
            alts.iter().map(|c| Variant { label: format!("{}.{} = {}", c.step, c.param, c.value.display()), changes: vec![c.clone()] }).collect()
        }
        Strategy::Factorial { max_variants, seed } => {
            // group alternatives per (step, param); each group also keeps "unchanged"
            let mut groups: Vec<(String, String, Vec<Option<ParamValue>>)> = Vec::new();
            for c in &alts {
                match groups.iter_mut().find(|g| g.0 == c.step && g.1 == c.param) {
                    Some(g) => g.2.push(Some(c.value.clone())),
                    None => groups.push((c.step.clone(), c.param.clone(), vec![None, Some(c.value.clone())])),
                }
            }
            // forty settings have more combinations than a number can count
            let total = groups.iter().fold(1usize, |all, g| all.saturating_mul(g.2.len()));
            let mut picks: Vec<usize> = if total <= max_variants.max(1) {
                (1..total).collect()
            } else {
                let mut rng = Rng::new(seed);
                let mut chosen = Vec::new();
                while chosen.len() < max_variants {
                    let k = 1 + (rng.uniform() * (total - 1) as f64) as usize;
                    if !chosen.contains(&k) {
                        chosen.push(k);
                    }
                }
                chosen.sort_unstable();
                chosen
            };
            picks.dedup();
            picks
                .into_iter()
                .filter_map(|mut k| {
                    let mut changes = Vec::new();
                    for g in &groups {
                        let n = g.2.len();
                        let idx = k % n;
                        k /= n;
                        if let Some(v) = &g.2[idx] {
                            changes.push(Change { step: g.0.clone(), param: g.1.clone(), value: v.clone() });
                        }
                    }
                    if changes.is_empty() {
                        None
                    } else {
                        let label = changes.iter().map(|c| format!("{}.{}={}", c.step, c.param, c.value.display())).collect::<Vec<_>>().join(", ");
                        Some(Variant { label, changes })
                    }
                })
                .collect()
        }
    }
}

pub fn apply(pipeline: &Pipeline, variant: &Variant) -> Pipeline {
    let mut p = pipeline.clone();
    for c in &variant.changes {
        if let Some(s) = p.step_mut(&c.step) {
            s.params.insert(c.param.clone(), c.value.clone());
        }
    }
    p
}

#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct VariantResult {
    pub label: String,
    pub changes: Vec<Change>,
    pub value: Option<f64>,
    pub refused: Option<String>,
    pub outputs: BTreeMap<String, f64>,
    pub conclusion_holds: Option<bool>,
}

#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct Sensitivity {
    pub step: String,
    pub param: String,
    pub max_abs_change: f64,
    pub max_rel_change_pct: f64,
    pub values: Vec<(String, f64)>,
}

#[derive(Debug, Clone, Copy, PartialEq, Eq, Serialize, Deserialize)]
#[serde(rename_all = "snake_case")]
pub enum Verdict {
    Stable,
    MostlyStable,
    Unstable,
    Unknown,
}

impl Verdict {
    pub fn label(&self) -> &'static str {
        match self {
            Verdict::Stable => "stable",
            Verdict::MostlyStable => "mostly stable",
            Verdict::Unstable => "unstable",
            Verdict::Unknown => "not tested",
        }
    }

    /// "conclusion stable" or, without a conclusion, "result stable".
    pub fn about(&self, conclusion: bool) -> String {
        match (self, conclusion) {
            (Verdict::Unknown, _) => self.label().to_string(),
            (_, true) => format!("conclusion {}", self.label()),
            (_, false) => format!("result {}", self.label()),
        }
    }
}

#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct Stability {
    pub statement: String,
    pub holds_in: usize,
    pub out_of: usize,
    pub verdict: Verdict,
}

#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct RobustnessReport {
    pub target: String,
    pub unit: String,
    pub baseline: Option<f64>,
    pub strategy: Strategy,
    pub n_variants: usize,
    pub n_with_value: usize,
    pub n_refused: usize,
    pub min: Option<f64>,
    pub median: Option<f64>,
    pub max: Option<f64>,
    pub results: Vec<VariantResult>,
    pub sensitivity: Vec<Sensitivity>,
    pub stability: Option<Stability>,
    /// Verdict on the number itself when no conclusion is declared: relative range of the value.
    pub range_verdict: Verdict,
    pub relative_range_pct: Option<f64>,
}

impl RobustnessReport {
    pub fn verdict(&self) -> Verdict {
        self.stability.as_ref().map(|s| s.verdict).unwrap_or(self.range_verdict)
    }

    /// The verdict and what it is about: a conclusion can hold although the number moves.
    pub fn verdict_text(&self) -> String {
        self.verdict().about(self.stability.is_some())
    }
}

/// Run every variant (in parallel) and summarise.
pub fn analyse(pipeline: &Pipeline, recording: &Recording, channel: Option<&str>, strategy: Strategy) -> Result<RobustnessReport, String> {
    analyse_with(pipeline, recording, channel, strategy, &RunOptions::default())
}

/// The same for someone who waits: `opts.done` counts the finished variants, `opts.stop` ends the test.
pub fn analyse_with(
    pipeline: &Pipeline,
    recording: &Recording,
    channel: Option<&str>,
    strategy: Strategy,
    opts: &RunOptions,
) -> Result<RobustnessReport, String> {
    // the steps inside the variants are not counted, only the variants
    let each = RunOptions { done: None, ..opts.clone() };
    let base = run(pipeline, recording, channel, &each)?;
    // every variant is asked for the same number, also when nobody has chosen one
    let main = || base.record.target.as_ref().map(|t| t.key.clone());
    let missing = || {
        base.record
            .refused
            .as_ref()
            .or(base.record.missing.as_ref())
            .map_or("the pipeline gives no number that could be tested".to_string(), |why| format!("there is no result to test: {why}"))
    };
    let target = pipeline.pipeline.target.clone().or_else(main).ok_or_else(missing)?;
    let mut pipeline = pipeline.clone();
    pipeline.pipeline.target = Some(target.clone());
    let baseline = base.record.outputs.get(&target).map(|s| s.value);
    let unit = base.record.outputs.get(&target).map(|s| s.unit.clone()).unwrap_or_default();
    let vars = variants(&pipeline, strategy);
    let results: Vec<VariantResult> = vars
        .par_iter()
        .map(|v| {
            let p = apply(&pipeline, v);
            let result = run(&p, recording, channel, &each);
            if let Some(done) = &opts.done {
                done.fetch_add(1, Ordering::Relaxed);
            }
            match result {
                Ok(r) => {
                    let value = r.record.outputs.get(&target).map(|s| s.value);
                    VariantResult {
                        label: v.label.clone(),
                        changes: v.changes.clone(),
                        value,
                        refused: if value.is_none() {
                            r.record.refused.clone().or_else(|| r.record.missing.clone()).or_else(|| Some("target not produced".into()))
                        } else {
                            None
                        },
                        outputs: r.record.outputs.iter().map(|(k, s)| (k.clone(), s.value)).collect(),
                        conclusion_holds: r.record.conclusion.as_ref().map(|c| c.1),
                    }
                }
                Err(e) => VariantResult {
                    label: v.label.clone(),
                    changes: v.changes.clone(),
                    value: None,
                    refused: Some(e),
                    outputs: BTreeMap::new(),
                    conclusion_holds: None,
                },
            }
        })
        .collect();
    if opts.stopped() {
        return Err(STOPPED.into());
    }
    let mut values: Vec<f64> = results.iter().filter_map(|r| r.value).filter(|v| v.is_finite()).collect();
    if let Some(b) = baseline {
        values.push(b);
    }
    values.sort_by(|a, b| a.total_cmp(b));
    let (min, median, max) = if values.is_empty() {
        (None, None, None)
    } else {
        let n = values.len();
        let med = if n % 2 == 1 { values[n / 2] } else { 0.5 * (values[n / 2 - 1] + values[n / 2]) };
        (Some(values[0]), Some(med), Some(values[n - 1]))
    };
    // sensitivity per (step, param): max |value - baseline| over its alternatives (one-at-a-time results only)
    let mut sens: Vec<Sensitivity> = Vec::new();
    if let Some(b) = baseline {
        for r in results.iter().filter(|r| r.changes.len() == 1) {
            let c = &r.changes[0];
            let entry = match sens.iter_mut().find(|s| s.step == c.step && s.param == c.param) {
                Some(e) => e,
                None => {
                    sens.push(Sensitivity {
                        step: c.step.clone(),
                        param: c.param.clone(),
                        max_abs_change: 0.0,
                        max_rel_change_pct: 0.0,
                        values: Vec::new(),
                    });
                    sens.last_mut().unwrap()
                }
            };
            if let Some(v) = r.value {
                let d = (v - b).abs();
                entry.values.push((c.value.display(), v));
                if d > entry.max_abs_change {
                    entry.max_abs_change = d;
                    entry.max_rel_change_pct = if b != 0.0 { 100.0 * d / b.abs() } else { f64::NAN };
                }
            } else {
                entry.values.push((format!("{} (refused)", c.value.display()), f64::NAN));
            }
        }
        sens.sort_by(|a, b| b.max_abs_change.total_cmp(&a.max_abs_change));
    }
    let stability = pipeline.conclusion.as_ref().map(|c| {
        let tested: Vec<bool> = results.iter().filter_map(|r| r.conclusion_holds).chain(base.record.conclusion.as_ref().map(|c| c.1)).collect();
        let holds = tested.iter().filter(|h| **h).count();
        let n = tested.len();
        let verdict = if n == 0 {
            Verdict::Unknown
        } else if holds == n {
            Verdict::Stable
        } else if holds as f64 / n as f64 >= 0.8 {
            Verdict::MostlyStable
        } else {
            Verdict::Unstable
        };
        Stability { statement: c.text(), holds_in: holds, out_of: n, verdict }
    });
    let relative_range_pct = match (min, max, baseline) {
        (Some(lo), Some(hi), Some(b)) if b != 0.0 => Some(100.0 * (hi - lo) / b.abs()),
        _ => None,
    };
    let range_verdict = match relative_range_pct {
        None => Verdict::Unknown,
        Some(r) if r < 10.0 => Verdict::Stable,
        Some(r) if r < 25.0 => Verdict::MostlyStable,
        Some(_) => Verdict::Unstable,
    };
    let n_refused = results.iter().filter(|r| r.value.is_none()).count();
    Ok(RobustnessReport {
        target,
        unit,
        baseline,
        strategy,
        n_variants: results.len(),
        n_with_value: results.len() - n_refused,
        n_refused,
        min,
        median,
        max,
        results,
        sensitivity: sens,
        stability,
        range_verdict,
        relative_range_pct,
    })
}

#[cfg(test)]
mod tests {
    use super::*;
    use fiduwave_biosignal::synth::{EcgParams, synthetic_ecg};
    use fiduwave_pipeline::templates;
    use fiduwave_signal_model::{Channel, SignalType, Unit};

    fn rec() -> Recording {
        let s = synthetic_ecg(&EcgParams { duration_s: 300.0, fs: 250.0, ..Default::default() });
        let mut r = Recording::new("s");
        r.channels.push(Channel::new("ECG", SignalType::Ecg, Unit::Millivolt, 250.0, s.ecg));
        r
    }

    #[test]
    fn one_at_a_time_variants_cover_alternatives() {
        let p = templates::load("hrv_short_term").unwrap();
        let v = variants(&p, Strategy::OneAtATime);
        assert!(v.len() >= 15, "only {} variants", v.len());
        let f = variants(&p, Strategy::Factorial { max_variants: 20, seed: 1 });
        assert_eq!(f.len(), 20);
        let f2 = variants(&p, Strategy::Factorial { max_variants: 20, seed: 1 });
        assert_eq!(f, f2, "sampling must be deterministic");
    }

    #[test]
    fn analysis_reports_range_and_stability() {
        let p = templates::load("hrv_short_term").unwrap();
        let r = analyse(&p, &rec(), None, Strategy::OneAtATime).unwrap();
        assert!(r.baseline.is_some());
        assert!(r.min.unwrap() <= r.baseline.unwrap() && r.baseline.unwrap() <= r.max.unwrap());
        assert!(!r.sensitivity.is_empty());
        let st = r.stability.unwrap();
        assert_eq!(st.verdict, Verdict::Stable, "{st:?}");
    }

    #[test]
    fn every_variant_is_asked_for_the_same_number() {
        let mut p = templates::load("hrv_short_term").unwrap();
        p.pipeline.target = None;
        p.conclusion = None;
        p.steps.retain(|s| !["fd", "nl"].contains(&s.id.as_str()));
        let r = analyse(&p, &rec(), None, Strategy::OneAtATime).unwrap();
        assert_eq!((r.target.as_str(), r.n_refused), ("td.rmssd", 0));
        p.steps.truncate(1);
        assert_eq!(analyse(&p, &rec(), None, Strategy::OneAtATime), Err("the pipeline gives no number that could be tested".to_string()));
    }

    #[test]
    fn it_counts_its_variants_and_can_be_stopped() {
        use std::sync::Arc;
        use std::sync::atomic::{AtomicBool, AtomicUsize};
        let p = templates::load("hrv_short_term").unwrap();
        let done = Arc::new(AtomicUsize::new(0));
        let stop = Arc::new(AtomicBool::new(false));
        let opts = RunOptions { stop: Some(stop.clone()), done: Some(done.clone()), ..Default::default() };
        let r = analyse_with(&p, &rec(), None, Strategy::OneAtATime, &opts).unwrap();
        assert_eq!(done.load(Ordering::Relaxed), r.n_variants);
        stop.store(true, Ordering::Relaxed);
        assert_eq!(analyse_with(&p, &rec(), None, Strategy::OneAtATime, &opts), Err(STOPPED.to_string()));
    }
}
