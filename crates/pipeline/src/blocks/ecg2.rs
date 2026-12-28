//! ECG pack extensions: alternative detectors, instantaneous heart rate, resting heart rate,
//! heart-rate recovery, intervals (QRS/QT/QTc/PR/ST), beat classification and arrhythmia screen.

use super::{new_signal, scalars_output, simple, simple_with_facts};
use crate::{BlockDef, Category, ParamDef, RunInput, Scalar, StepOutput, Value};
use fiduwave_biosignal::ecg_more;
use fiduwave_signal_model::{Channel, DataKind, Event, EventSource, Params, ParamsExt, SignalFacts, SignalType, Unit};
use std::collections::BTreeMap;

fn peaks_and_source(input: &RunInput) -> Result<(Vec<usize>, f64, Channel), String> {
    match input.value {
        Value::Peaks { idx, fs, .. } => {
            let src = input.source_signal.cloned().ok_or("no upstream ECG signal found")?;
            Ok((idx.clone(), *fs, src))
        }
        Value::Rr(r) => {
            let src = input.source_signal.cloned().ok_or("no upstream ECG signal found")?;
            let fs = src.fs;
            let mut idx: Vec<usize> = r.t_s.iter().map(|t| (t * fs).round() as usize).collect();
            if let Some(first) = r.t_s.first() {
                let t0 = first - r.rr_ms[0] / 1000.0;
                idx.insert(0, (t0.max(0.0) * fs).round() as usize);
            }
            Ok((idx, fs, src))
        }
        other => Err(format!("this block needs detected beats (run an R-peak detector first), got {}", other.summary())),
    }
}

fn run_detector(input: &RunInput, p: &Params) -> Result<StepOutput, String> {
    let ch = input.signal()?;
    let det = match p.str_or("method", "hamilton") {
        "elgendi" => ecg_more::elgendi(&ch.data, ch.fs),
        _ => ecg_more::hamilton(&ch.data, ch.fs),
    }
    .map_err(|e| e.to_string())?;
    let t_s: Vec<f64> = det.peaks.iter().map(|&i| ch.time_of(i)).collect();
    let mut facts = input.facts.clone();
    facts.kind = DataKind::Peaks;
    let rr: Vec<f64> = det.peaks.windows(2).map(|w| (w[1] - w[0]) as f64 / ch.fs).collect();
    let mean_hr = if rr.is_empty() { f64::NAN } else { 60.0 / (rr.iter().sum::<f64>() / rr.len() as f64) };
    let mut out = StepOutput::new(Value::Peaks { idx: det.peaks.clone(), fs: ch.fs, t_s: t_s.clone() }, facts);
    out.scalars.insert("n_beats".into(), Scalar::new(det.peaks.len() as f64, "", "ecg.detect.out.n_beats"));
    out.scalars.insert("mean_hr".into(), Scalar::new(mean_hr, "bpm", "ecg.detect.out.mean_hr"));
    out.scalars.insert("n_searchback".into(), Scalar::new(det.searchback_peaks.len() as f64, "", "ecg.detect.out.n_searchback"));
    out.events = t_s
        .iter()
        .map(|t| Event {
            time_s: *t,
            label: "R".into(),
            duration_s: None,
            channel: None,
            source: EventSource::Detector(p.str_or("method", "hamilton").into()),
        })
        .collect();
    out.dynamic.n_intervals = Some(rr.len());
    Ok(out)
}

fn run_heart_rate(input: &RunInput, p: &Params) -> Result<StepOutput, String> {
    let (peaks, fs, src) = peaks_and_source(input)?;
    let hr = ecg_more::heart_rate_signal(&peaks, fs, src.len());
    let smooth_s = p.f64_or("smooth_s", 0.0);
    let data = if smooth_s > 0.0 { fiduwave_dsp::smooth::moving_average(&hr, ((smooth_s * fs) as usize).max(1)) } else { hr };
    let mut ch = Channel::new("heart rate".to_string(), SignalType::Unknown, Unit::BeatsPerMinute, fs, data);
    ch.start_s = src.start_s;
    let valid: Vec<f64> = ch.data.iter().copied().filter(|v| v.is_finite()).collect();
    let mut out = new_signal(input, ch);
    out.scalars.insert("mean_hr".into(), Scalar::new(fiduwave_dsp::stats::mean(&valid), "bpm", "ecg.heart_rate.out.mean_hr"));
    out.scalars.insert("min_hr".into(), Scalar::new(fiduwave_dsp::stats::min(&valid), "bpm", "ecg.heart_rate.out.min_hr"));
    out.scalars.insert("max_hr".into(), Scalar::new(fiduwave_dsp::stats::max(&valid), "bpm", "ecg.heart_rate.out.max_hr"));
    Ok(out)
}

fn run_resting(input: &RunInput, p: &Params) -> Result<StepOutput, String> {
    let (peaks, fs, _) = peaks_and_source(input)?;
    let times: Vec<f64> = peaks.iter().map(|&i| i as f64 / fs).collect();
    let r = ecg_more::resting_heart_rate(&times, p.f64_or("window_s", 300.0)).ok_or("too few beats for a resting heart rate")?;
    let mut m = BTreeMap::new();
    m.insert("rhr_lowest_window_bpm".into(), r.lowest_window_bpm);
    m.insert("rhr_window_start_s".into(), r.lowest_window_start_s);
    m.insert("rhr_percentile5_bpm".into(), r.percentile5_bpm);
    m.insert("mean_hr_bpm".into(), r.mean_bpm);
    m.insert("median_hr_bpm".into(), r.median_bpm);
    m.insert("n_windows".into(), r.n_windows as f64);
    Ok(scalars_output(input, "ecg.resting_hr", "", &m))
}

fn run_recovery(input: &RunInput, p: &Params) -> Result<StepOutput, String> {
    let (peaks, fs, _) = peaks_and_source(input)?;
    let end = p.f64_or("end_exercise_s", 0.0);
    let (peak, one, two) = ecg_more::heart_rate_recovery(&peaks, fs, if end > 0.0 { Some(end) } else { None }).ok_or("too few beats")?;
    let mut m = BTreeMap::new();
    m.insert("peak_hr_bpm".into(), peak);
    m.insert("hrr1_bpm".into(), one);
    m.insert("hrr2_bpm".into(), two);
    Ok(scalars_output(input, "ecg.hr_recovery", "", &m))
}

fn run_intervals(input: &RunInput, _p: &Params) -> Result<StepOutput, String> {
    let (peaks, fs, src) = peaks_and_source(input)?;
    let iv = ecg_more::intervals(&src.data, fs, &peaks).ok_or("too few beats for interval measurement (need at least 3 usable beats)")?;
    let mut m = BTreeMap::new();
    m.insert("qrs_ms".into(), iv.qrs_ms);
    m.insert("qt_ms".into(), iv.qt_ms);
    m.insert("qtc_bazett_ms".into(), iv.qtc_bazett_ms);
    m.insert("qtc_fridericia_ms".into(), iv.qtc_fridericia_ms);
    m.insert("pr_ms".into(), iv.pr_ms);
    m.insert("st_level".into(), iv.st_level);
    m.insert("mean_rr_ms".into(), iv.mean_rr_ms);
    m.insert("n_beats".into(), iv.n_beats as f64);
    let mut out = scalars_output(input, "ecg.intervals", "", &m).with_unit(src.unit.symbol(), |key| key == "st_level");
    out.extra = Some(Value::Waveform { t_s: iv.template_t, y: iv.template, unit: src.unit, name: "template beat".into() });
    Ok(out)
}

fn run_classify(input: &RunInput, _p: &Params) -> Result<StepOutput, String> {
    let (peaks, fs, src) = peaks_and_source(input)?;
    let classes = ecg_more::classify_beats(&src.data, fs, &peaks);
    let events: Vec<Event> = peaks
        .iter()
        .zip(&classes)
        .filter(|(_, c)| !matches!(c, ecg_more::BeatClass::Normal | ecg_more::BeatClass::Unknown))
        .map(|(i, c)| Event {
            time_s: src.time_of(*i),
            label: format!("beat: {}", c.as_str()),
            duration_s: None,
            channel: None,
            source: EventSource::Detector("ecg.classify_beats".into()),
        })
        .collect();
    let mut m = BTreeMap::new();
    let n = classes.len().max(1) as f64;
    for (name, class) in [
        ("normal", ecg_more::BeatClass::Normal),
        ("premature", ecg_more::BeatClass::Premature),
        ("premature_wide", ecg_more::BeatClass::PrematureWide),
        ("late", ecg_more::BeatClass::Late),
    ] {
        let c = classes.iter().filter(|x| **x == class).count() as f64;
        m.insert(format!("{name}_count"), c);
        m.insert(format!("{name}_pct"), 100.0 * c / n);
    }
    let ectopic = m["premature_pct"] + m["premature_wide_pct"];
    let mut out = scalars_output(input, "ecg.classify_beats", "", &m).with_events(events);
    out.dynamic.ectopic_fraction = Some(ectopic / 100.0);
    Ok(out)
}

fn run_screen(input: &RunInput, _p: &Params) -> Result<StepOutput, String> {
    let (peaks, fs, src) = peaks_and_source(input)?;
    let m = ecg_more::arrhythmia_screen(&src.data, fs, &peaks);
    if m.is_empty() {
        return Err("too few beats for the screen".into());
    }
    let mut out = scalars_output(input, "ecg.arrhythmia_screen", "", &m);
    out.dynamic.ectopic_fraction = Some(m["premature_beats_pct"] / 100.0);
    Ok(out.with_text("Research screening only: these numbers describe rhythm irregularity. They are not a diagnosis."))
}

fn peaks_facts(f: &SignalFacts, _p: &Params) -> SignalFacts {
    let mut g = f.clone();
    g.kind = DataKind::Peaks;
    g
}

fn samples_facts(f: &SignalFacts, _p: &Params) -> SignalFacts {
    let mut g = f.clone();
    g.kind = DataKind::Samples;
    g.unit = Unit::BeatsPerMinute;
    g
}

pub fn blocks() -> Vec<BlockDef> {
    vec![
        simple_with_facts(
            "ecg.detect",
            "R-peaks (Hamilton / Elgendi)",
            Category::Ecg,
            "Hamilton & Tompkins 1986; Elgendi et al. 2010",
            DataKind::Samples,
            DataKind::Peaks,
            vec![ParamDef::choice("method", "hamilton", &["elgendi"], &["hamilton", "elgendi"])],
            vec!["n_beats", "mean_hr", "n_searchback"],
            vec!["ECG-009"],
            peaks_facts,
            run_detector,
        ),
        simple_with_facts(
            "ecg.heart_rate",
            "Heart rate signal",
            Category::Ecg,
            "none",
            DataKind::Peaks,
            DataKind::Samples,
            vec![ParamDef::num("smooth_s", 0.0, &[], 0.0, 600.0)],
            vec!["mean_hr", "min_hr", "max_hr"],
            vec![],
            samples_facts,
            run_heart_rate,
        ),
        simple(
            "ecg.resting_hr",
            "Resting heart rate",
            Category::Ecg,
            "none",
            DataKind::Peaks,
            DataKind::Scalars,
            vec![ParamDef::num("window_s", 300.0, &[60.0, 600.0], 10.0, 86400.0)],
            vec!["rhr_lowest_window_bpm", "rhr_window_start_s", "rhr_percentile5_bpm", "mean_hr_bpm", "median_hr_bpm", "n_windows"],
            vec![],
            run_resting,
        ),
        simple(
            "ecg.hr_recovery",
            "Heart-rate recovery",
            Category::Ecg,
            "Cole et al. 1999",
            DataKind::Peaks,
            DataKind::Scalars,
            vec![ParamDef::num("end_exercise_s", 0.0, &[], 0.0, 86400.0)],
            vec!["peak_hr_bpm", "hrr1_bpm", "hrr2_bpm"],
            vec![],
            run_recovery,
        ),
        simple(
            "ecg.intervals",
            "Intervals: QRS, QT/QTc, PR, ST",
            Category::Ecg,
            "Bazett 1920; Fridericia 1920; Kligfield et al. 2007",
            DataKind::Peaks,
            DataKind::Scalars,
            vec![],
            vec!["qrs_ms", "qt_ms", "qtc_bazett_ms", "qtc_fridericia_ms", "pr_ms", "st_level", "mean_rr_ms", "n_beats"],
            vec!["ECG-001", "ECG-002"],
            run_intervals,
        ),
        simple(
            "ecg.classify_beats",
            "Beat classification (RR + shape)",
            Category::Ecg,
            "none",
            DataKind::Peaks,
            DataKind::Scalars,
            vec![],
            vec![
                "normal_count",
                "normal_pct",
                "premature_count",
                "premature_pct",
                "premature_wide_count",
                "premature_wide_pct",
                "late_count",
                "late_pct",
            ],
            vec![],
            run_classify,
        ),
        simple(
            "ecg.arrhythmia_screen",
            "Arrhythmia screen (research)",
            Category::Ecg,
            "Dash et al. 2009; Lake & Moorman 2011",
            DataKind::Peaks,
            DataKind::Scalars,
            vec![],
            vec![
                "irregularity_rmssd_ms",
                "irregularity_cv",
                "turning_point_ratio",
                "shannon_entropy_rr",
                "premature_beats_pct",
                "wide_premature_beats_pct",
                "pauses_over_2s",
                "bradycardia_pct",
                "tachycardia_pct",
                "max_hr_bpm",
                "min_hr_bpm",
                "af_like_irregularity",
            ],
            vec!["ECG-003"],
            run_screen,
        ),
    ]
}
