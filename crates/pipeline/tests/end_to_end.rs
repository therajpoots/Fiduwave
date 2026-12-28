//! End-to-end: the HRV template on a public record, synthetic ground truth, and the planted-error suite.

use fiduwave_biosignal::synth::{EcgParams, synthetic_ecg};
use fiduwave_pipeline::{Pipeline, RunOptions, StepStatus, run, templates};
use fiduwave_rules::Severity;
use fiduwave_signal_model::{Channel, ParamValue, Recording, SignalType, Species, Unit};
use std::path::PathBuf;

fn root() -> PathBuf {
    PathBuf::from(env!("CARGO_MANIFEST_DIR")).join("../..")
}

fn synthetic_recording(duration_s: f64, fs: f64) -> Recording {
    let s = synthetic_ecg(&EcgParams { duration_s, fs, hr_bpm: 68.0, noise_mv: 0.02, ..Default::default() });
    let mut rec = Recording::new("synthetic");
    rec.channels.push(Channel::new("ECG", SignalType::Ecg, Unit::Millivolt, fs, s.ecg));
    rec
}

fn mitdb_100_five_minutes() -> Option<Recording> {
    let hea = root().join("sample-data/mitdb/100.hea");
    if !hea.exists() {
        return None;
    }
    let mut rec = fiduwave_io::wfdb::read(&hea).unwrap();
    let ch = rec.channels[0].slice(0.0, 300.0);
    rec.channels = vec![ch];
    Some(rec)
}

#[test]
fn hrv_template_runs_on_mitdb_100_without_blocks() {
    let Some(rec) = mitdb_100_five_minutes() else { return };
    let p = templates::load("hrv_short_term").unwrap();
    let r = run(&p, &rec, None, &RunOptions::default()).unwrap();
    assert!(r.record.refused.is_none(), "refused: {:?}", r.record.refused);
    for s in &r.record.steps {
        assert!(matches!(s.status, StepStatus::Ok), "{} {:?}", s.step_id, s.status);
    }
    let blocks: Vec<_> = r.record.findings.iter().filter(|f| f.severity == Severity::Block).collect();
    assert!(blocks.is_empty(), "unexpected blocks on a correct pipeline: {blocks:?}");
    let rmssd = r.record.outputs["td.rmssd"].value;
    assert!(rmssd > 5.0 && rmssd < 200.0, "rmssd {rmssd}");
    assert!(r.record.target.as_ref().unwrap().value == rmssd);
    assert!(r.record.kept_pct.unwrap() > 80.0, "kept {:?}", r.record.kept_pct);
    assert!(r.record.outputs.contains_key("fd.lf"));
    assert!(r.record.conclusion.as_ref().unwrap().1, "conclusion should hold");
    assert!(r.record.methods_text.contains("Pan–Tompkins"));
    eprintln!("mitdb 100: RMSSD {rmssd:.2} ms, kept {:.1}%, {} findings", r.record.kept_pct.unwrap(), r.record.findings.len());
}

/// A pipeline that somebody builds step by step names no main result; there is one all the same.
#[test]
fn a_run_without_a_chosen_result_still_has_one() {
    let rec = synthetic_recording(60.0, 250.0);
    let mut p = templates::load("hrv_short_term").unwrap();
    p.pipeline.target = None;
    let slow = p.step("fd").unwrap().clone();
    p.steps.retain(|s| !["fd", "nl", "resp"].contains(&s.id.as_str()));
    let main = |p: &Pipeline| run(p, &rec, None, &RunOptions::default()).unwrap().record;
    let r = main(&p);
    assert_eq!(r.target.as_ref().map(|t| (t.key.as_str(), t.value)), Some(("td.rmssd", r.outputs["td.rmssd"].value)));
    // one minute is too short for the slow rhythms: the run is refused and has no number
    p.steps.push(slow);
    let r = main(&p);
    assert!(r.refused.is_some() && r.target.is_none(), "{:?}", r.target);
    // a filter alone gives nothing to judge
    p.steps.truncate(1);
    assert!(main(&p).target.is_none());
}

#[test]
fn hrv_template_recovers_synthetic_truth() {
    let fs = 250.0;
    let s = synthetic_ecg(&EcgParams { duration_s: 300.0, fs, hr_bpm: 68.0, noise_mv: 0.02, ..Default::default() });
    let truth_rmssd = {
        let d: Vec<f64> = s.rr_ms.windows(2).map(|w| w[1] - w[0]).collect();
        (d.iter().map(|x| x * x).sum::<f64>() / d.len() as f64).sqrt()
    };
    let mut rec = Recording::new("synthetic");
    rec.channels.push(Channel::new("ECG", SignalType::Ecg, Unit::Millivolt, fs, s.ecg.clone()));
    let p = templates::load("hrv_short_term").unwrap();
    let r = run(&p, &rec, None, &RunOptions::default()).unwrap();
    let rmssd = r.record.outputs["td.rmssd"].value;
    let rel = (rmssd - truth_rmssd).abs() / truth_rmssd;
    assert!(rel < 0.1, "rmssd {rmssd} vs truth {truth_rmssd} (rel {rel})");
    let n = r.record.outputs["peaks.n_beats"].value as usize;
    assert!((n as i64 - s.r_peaks_idx.len() as i64).abs() <= 2, "beats {n} vs {}", s.r_peaks_idx.len());
}

/// Planted errors (F1): every mistake must be caught; the correct pipeline raises no Block.
#[test]
fn planted_errors_are_caught() {
    let rec = synthetic_recording(300.0, 250.0);
    let base = templates::load("hrv_short_term").unwrap();

    // 1. cutoff above Nyquist
    let mut p = base.clone();
    p.step_mut("filt").unwrap().params.insert("high_hz".into(), ParamValue::Float(130.0));
    let r = run(&p, &rec, None, &RunOptions::default()).unwrap();
    assert!(r.record.refused.is_some());
    assert!(r.record.findings.iter().any(|f| f.rule_id == "GEN-001" && f.severity == Severity::Block));

    // 2. LF on a 60 s recording
    let short = synthetic_recording(60.0, 250.0);
    let r = run(&base, &short, None, &RunOptions::default()).unwrap();
    assert!(
        r.record.findings.iter().any(|f| f.rule_id == "ECG-004" && f.severity == Severity::Block),
        "{:?}",
        r.record.findings.iter().map(|f| &f.rule_id).collect::<Vec<_>>()
    );

    // 3. downsample the raw ECG without anti-aliasing (after the 40 Hz band-pass it would be legitimate)
    let mut p = base.clone();
    let mut params = fiduwave_signal_model::Params::new();
    params.insert("target_fs".into(), ParamValue::Float(100.0));
    params.insert("anti_alias".into(), ParamValue::Bool(false));
    p.steps.insert(0, fiduwave_pipeline::Step { id: "down".into(), block: "resample".into(), input: "input".into(), enabled: true, params });
    p.step_mut("filt").unwrap().input = "down".into();
    let r = run(&p, &rec, None, &RunOptions::default()).unwrap();
    assert!(r.record.findings.iter().any(|f| f.rule_id == "GEN-002" && f.severity == Severity::Block));
    // the same step after the band-pass is allowed (the band is already below half the target rate)
    let mut p = base.clone();
    let id = p.add_step("resample", Some("filt"));
    let st = p.step_mut(&id).unwrap();
    st.params.insert("target_fs".into(), ParamValue::Float(100.0));
    st.params.insert("anti_alias".into(), ParamValue::Bool(false));
    let r = run(&p, &rec, None, &RunOptions::default()).unwrap();
    assert!(!r.record.findings.iter().any(|f| f.rule_id == "GEN-002"));

    // 4. interpolation rate too low for HF
    let mut p = base.clone();
    p.step_mut("fd").unwrap().params.insert("interpolation_hz".into(), ParamValue::Float(0.5));
    let r = run(&p, &rec, None, &RunOptions::default()).unwrap();
    assert!(r.record.findings.iter().any(|f| f.rule_id == "ECG-016" && f.severity == Severity::Block));

    // 5. Welch window too short for the VLF band
    let mut p = base.clone();
    p.step_mut("fd").unwrap().params.insert("welch_window_s".into(), ParamValue::Float(10.0));
    let r = run(&p, &rec, None, &RunOptions::default()).unwrap();
    assert!(r.record.findings.iter().any(|f| f.rule_id == "GEN-008" && f.severity == Severity::Block));

    // 6. QRS detection band feeding morphology
    let mut p = templates::load("ecg_clean").unwrap();
    let lp = p.step_mut("lowpass").unwrap();
    lp.params.insert("cutoff_hz".into(), ParamValue::Float(15.0));
    let hp = p.step_mut("baseline").unwrap();
    hp.params.insert("cutoff_hz".into(), ParamValue::Float(5.0));
    let r = run(&p, &rec, None, &RunOptions::default()).unwrap();
    assert!(r.record.findings.iter().any(|f| f.rule_id == "ECG-001" && f.severity == Severity::Block));

    // 7. low sampling rate warning + override recorded
    let low = synthetic_recording(300.0, 100.0);
    let r = run(&base, &low, None, &RunOptions::default()).unwrap();
    assert!(r.record.findings.iter().any(|f| f.rule_id == "ECG-009" && f.severity == Severity::Warn));

    // 8. PPG labelled as HRV
    let mut ppg_rec = synthetic_recording(300.0, 250.0);
    ppg_rec.channels[0].signal_type = SignalType::Ppg;
    let mut p = templates::load("ppg_prv").unwrap();
    p.pipeline.channel = Some("ECG".into());
    let r = run(&p, &ppg_rec, None, &RunOptions::default()).unwrap();
    assert!(r.record.findings.iter().any(|f| f.rule_id == "ECG-010"));
    if let Some(s) = r.record.outputs.get("td.rmssd") {
        assert!(s.label.starts_with("PRV"), "label {}", s.label);
    }

    // 9. animal species with human bands
    let mut rat = synthetic_recording(300.0, 250.0);
    rat.metadata.species = Species::Rat;
    let r = run(&base, &rat, None, &RunOptions::default()).unwrap();
    assert!(r.record.findings.iter().any(|f| f.rule_id == "ECG-011" && f.severity == Severity::Block));

    // 10. ectopic-heavy recording is refused at the HRV step (dynamic rule), not before
    let s = synthetic_ecg(&EcgParams { duration_s: 300.0, fs: 250.0, ectopic_fraction: 0.3, noise_mv: 0.02, ..Default::default() });
    let mut ect = Recording::new("ectopic");
    ect.channels.push(Channel::new("ECG", SignalType::Ecg, Unit::Millivolt, 250.0, s.ecg));
    let r = run(&base, &ect, None, &RunOptions::default()).unwrap();
    let td = r.record.steps.iter().find(|s| s.step_id == "td").unwrap();
    assert!(matches!(td.status, StepStatus::Refused(_)), "status {:?}", td.status);
    assert!(r.record.findings.iter().any(|f| (f.rule_id == "ECG-003" || f.rule_id == "ECG-013") && f.severity == Severity::Block));

    // 11. override lets a blocked rule pass and is recorded
    let mut p = base.clone();
    p.step_mut("fd").unwrap().params.insert("welch_window_s".into(), ParamValue::Float(10.0));
    p.overrides.push(fiduwave_rules::Override { rule: "GEN-008".into(), reason: "exploratory only".into(), step: None });
    let r = run(&p, &rec, None, &RunOptions::default()).unwrap();
    assert!(r.record.refused.is_none());
    assert!(r.record.findings.iter().any(|f| f.rule_id == "GEN-008" && f.overridden));
    assert!(r.record.methods_text.contains("overridden"));

    // false-alarm check: the untouched template on clean data has no Block and no Refused step
    let r = run(&base, &rec, None, &RunOptions::default()).unwrap();
    assert!(r.record.refused.is_none());
    assert!(!r.record.findings.iter().any(|f| f.severity == Severity::Block));
}

/// The rules must see the signal that really arrives at a step, not the whole recording.
#[test]
fn rules_see_a_signal_that_became_short_inside_the_pipeline() {
    let rec = synthetic_recording(300.0, 250.0);
    let rest = "[[step]]\nid = \"beats\"\nblock = \"ecg.rpeaks\"\ninput = \"part\"\n\n[[step]]\nid = \"clean\"\nblock = \"hrv.clean\"\ninput = \"beats\"\n\n[[step]]\nid = \"fd\"\nblock = \"hrv.frequency_domain\"\ninput = \"clean\"\n";
    let with = |part: &str| {
        let p = Pipeline::from_toml(&format!("[pipeline]\nname = \"short\"\nversion = 1\n\n[[step]]\nid = \"part\"\n{part}\n{rest}")).unwrap();
        run(&p, &rec, None, &RunOptions::default()).unwrap()
    };
    let stopped = |r: &fiduwave_pipeline::RunResult| {
        r.record.findings.iter().any(|f| f.rule_id == "ECG-004" && f.severity == Severity::Block) && !r.record.outputs.contains_key("fd.lf")
    };

    // a crop says beforehand how long its result is: nothing is computed
    let r = with("block = \"math.crop\"\ninput = \"input\"\n[step.params]\nstart_s = 10.0\nend_s = 70.0\n");
    assert!(stopped(&r) && r.record.refused.is_some(), "{:?}", r.record.findings);
    // what a script gives is known only when it has run: then the step refuses
    let r = with("block = \"script.matlab\"\ninput = \"input\"\n[step.params]\ncode = \"y = x(1:60*fs);\"\n");
    assert!(stopped(&r), "{:?}", r.record.findings);
    assert!(matches!(r.record.steps.last().unwrap().status, StepStatus::Refused(_)));
    // four minutes are enough for numbers, with a warning
    let r = with("block = \"math.crop\"\ninput = \"input\"\n[step.params]\nstart_s = 0.0\nend_s = 240.0\n");
    assert!(r.record.outputs.contains_key("fd.lf") && r.record.findings.iter().any(|f| f.rule_id == "ECG-004" && f.severity == Severity::Warn));
}

#[test]
fn disabled_steps_pass_through_and_record_is_json() {
    let rec = synthetic_recording(120.0, 250.0);
    let mut p = templates::load("ecg_clean").unwrap();
    p.step_mut("notch").unwrap().enabled = false;
    let r = run(&p, &rec, None, &RunOptions::default()).unwrap();
    let notch = r.record.steps.iter().find(|s| s.step_id == "notch").unwrap();
    assert!(matches!(notch.status, StepStatus::Disabled));
    assert!(r.record.outputs.contains_key("peaks.n_beats"));
    let json = r.record.to_json();
    let back: fiduwave_pipeline::RunRecord = serde_json::from_str(&json).unwrap();
    assert_eq!(back.pipeline_hash, r.record.pipeline_hash);
    let toml = p.to_toml();
    let again = Pipeline::from_toml(&toml).unwrap();
    assert_eq!(again, p);
}

/// One step that cannot use its input does not stop the others: it says what it needs, and the steps
/// that are offered for it repair the pipeline.
#[test]
fn a_misfit_stays_alone_and_can_be_repaired() {
    let rec = synthetic_recording(120.0, 250.0);
    let mut p = templates::load("ecg_clean").unwrap();
    p.pipeline.target = None;
    p.conclusion = None;
    let shape = p.add_branch("spectrum.shape", "input");
    let after = p.insert_between("math.describe", &shape, "nobody");
    let r = run(&p, &rec, None, &RunOptions::default()).unwrap();
    let status = |r: &fiduwave_pipeline::RunResult, id: &str| r.record.steps.iter().find(|s| s.step_id == id).unwrap().status.clone();
    assert_eq!(status(&r, &shape), StepStatus::Failed("needs a spectrum, but 'input' gives a signal".into()));
    assert!(matches!(status(&r, &after), StepStatus::Skipped(_)));
    assert!(r.record.outputs.contains_key("peaks.n_beats"));
    // the main result that nobody chose comes from a step that worked
    assert!(r.record.target.as_ref().is_some_and(|t| !t.key.starts_with(&shape)), "{:?}", r.record.target);
    // a chosen one that cannot be had is explained
    p.pipeline.target = Some(format!("{shape}.centroid_hz"));
    let r = run(&p, &rec, None, &RunOptions::default()).unwrap();
    assert!(r.record.target.is_none() && r.record.refused.is_none());
    assert!(r.record.missing.as_ref().is_some_and(|why| why.contains("needs a spectrum")), "{:?}", r.record.missing);
    // every offer is a repair
    let misfit = p.misfits(fiduwave_signal_model::DataKind::Samples).remove(0);
    let offers = fiduwave_pipeline::bridges(misfit.needs, misfit.gets, SignalType::Ecg, false);
    assert!(offers.len() >= 2);
    for offer in offers {
        let mut q = p.clone();
        q.insert_between(offer.id, &misfit.from, &misfit.step);
        let r = run(&q, &rec, None, &RunOptions::default()).unwrap();
        assert_eq!(status(&r, &shape), StepStatus::Ok, "{}", offer.id);
    }
}

/// What the editor says before a run is what the run says: for every block behind every other.
#[test]
fn misfits_are_known_before_the_run() {
    let rec = synthetic_recording(20.0, 250.0);
    let kind = rec.channels[0].facts(&rec.metadata).kind;
    let blocks = fiduwave_pipeline::registry();
    let mut p = templates::load("spectrum").unwrap();
    p.pipeline.target = None;
    p.conclusion = None;
    let mut wrong = Vec::new();
    let mut without_offer = std::collections::BTreeSet::new();
    for a in blocks {
        for b in blocks {
            p.steps.clear();
            let first = p.add_branch(a.id, "input");
            p.add_branch(b.id, "input");
            p.steps[1].input = first;
            let misfits = p.misfits(kind);
            for m in &misfits {
                if fiduwave_pipeline::bridges(m.needs, m.gets, SignalType::Ecg, false).is_empty() {
                    without_offer.insert((m.needs.label(), m.gets.label()));
                }
            }
            let found = match fiduwave_pipeline::check(&p, &rec, None) {
                Err(e) => misfits.iter().all(|m| e.contains(&format!("step '{}' {}", m.step, m.reason()))) && !misfits.is_empty(),
                Ok(_) => misfits.is_empty(),
            };
            if !found {
                wrong.push(format!("{} -> {}: {misfits:?}", a.id, b.id));
            }
        }
    }
    assert!(wrong.is_empty(), "{} pairs differ, such as\n{}", wrong.len(), wrong[..wrong.len().min(20)].join("\n"));
    println!("no offer for: {without_offer:?}");
}
