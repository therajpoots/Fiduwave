//! EEG pack: band powers, Hjorth, ERP, microstates, bad channels, spindles, slow waves,
//! frontal asymmetry and epoch rejection.

use super::{event_times, matrix_output, multi_output, scalars_output, simple, simple_with_facts};
use crate::{BlockDef, Category, Matrix, MatrixKind, ParamDef, RunInput, Scalar, StepOutput, Value};
use fiduwave_biosignal::eeg;
use fiduwave_dsp::fir::Window;
use fiduwave_dsp::spectral::{Detrend, Scaling, welch};
use fiduwave_signal_model::{Channel, DataKind, Event, EventSource, Params, ParamsExt, SignalFacts, Unit};
use std::collections::BTreeMap;

fn run_band_powers(input: &RunInput, p: &Params) -> Result<StepOutput, String> {
    let ch = input.signal()?;
    let seg = ((p.f64_or("segment_s", 2.0) * ch.fs) as usize).max(8).min(ch.len());
    let spec = welch(&ch.data, ch.fs, Window::Hann, seg, None, None, Detrend::Constant, Scaling::Density).map_err(|e| e.to_string())?;
    let hi = p.f64_or("high_hz", 45.0).min(ch.fs / 2.0);
    let mut m = eeg::band_powers(&spec, p.f64_or("low_hz", 0.5), hi);
    let (act, mob, comp) = eeg::hjorth_parameters(&ch.data);
    m.insert("hjorth_activity".into(), act);
    m.insert("hjorth_mobility".into(), mob);
    m.insert("hjorth_complexity".into(), comp);
    m.insert("spectral_edge_95_hz".into(), eeg::spectral_edge(&spec, 0.5, hi, 0.95));
    let mut out = scalars_output(input, "eeg.band_powers", "", &m)
        .with_unit(&super::squared(ch.unit), |key| key.ends_with("_abs") || key == "total_power" || key == "hjorth_activity");
    out.extra = Some(Value::Spectrum(spec));
    Ok(out)
}

fn run_erp(input: &RunInput, p: &Params) -> Result<StepOutput, String> {
    let ch = input.signal()?;
    let times = event_times(input, p.str_or("event_label", ""));
    if times.is_empty() {
        return Err("no events found: import markers (BrainVision .vmrk, EDF+ annotations) or add events".into());
    }
    let reject = super::limit_in(ch.unit, p.f64_or("reject_amplitude", 0.0), Unit::Microvolt);
    let r = eeg::erp(
        &ch.data,
        ch.fs,
        &times,
        p.f64_or("before_s", 0.2),
        p.f64_or("after_s", 0.8),
        p.f64_or("baseline_s", 0.2),
        if reject > 0.0 { Some(reject) } else { None },
    )
    .map_err(|e| e.to_string())?;
    let mut avg = Channel::new(format!("ERP ({} epochs)", r.n_used), ch.signal_type, ch.unit, ch.fs, r.average.clone());
    avg.start_s = -p.f64_or("before_s", 0.2);
    let mut out = super::new_signal(input, avg);
    out.facts.epoched = true;
    let mut m = Matrix::from_rows(MatrixKind::Epochs, r.epochs.clone());
    m.x = r.t_s.clone();
    m.x_label = "time from event (s)".into();
    m.y_label = "epoch".into();
    m.value_label = ch.unit.symbol().into();
    out.extra = Some(Value::Matrix(m));
    let peak_pos = r
        .average
        .iter()
        .enumerate()
        .filter(|(i, _)| r.t_s[*i] > 0.0)
        .fold((0usize, f64::NEG_INFINITY), |b, (i, v)| if *v > b.1 { (i, *v) } else { b });
    let peak_neg =
        r.average.iter().enumerate().filter(|(i, _)| r.t_s[*i] > 0.0).fold((0usize, f64::INFINITY), |b, (i, v)| if *v < b.1 { (i, *v) } else { b });
    out.scalars.insert("n_epochs".into(), Scalar::new(r.n_used as f64, "", "eeg.erp.out.n_epochs"));
    out.scalars.insert("n_rejected".into(), Scalar::new(r.n_rejected as f64, "", "eeg.erp.out.n_rejected"));
    out.scalars.insert("positive_peak_amplitude".into(), Scalar::new(peak_pos.1, ch.unit.symbol(), "eeg.erp.out.positive_peak_amplitude"));
    out.scalars.insert("positive_peak_latency_ms".into(), Scalar::new(1000.0 * r.t_s[peak_pos.0], "ms", "eeg.erp.out.positive_peak_latency_ms"));
    out.scalars.insert("negative_peak_amplitude".into(), Scalar::new(peak_neg.1, ch.unit.symbol(), "eeg.erp.out.negative_peak_amplitude"));
    out.scalars.insert("negative_peak_latency_ms".into(), Scalar::new(1000.0 * r.t_s[peak_neg.0], "ms", "eeg.erp.out.negative_peak_latency_ms"));
    out.dynamic.kept_pct = Some(100.0 * r.n_used as f64 / (r.n_used + r.n_rejected).max(1) as f64);
    Ok(out)
}

fn channels_of(input: &RunInput) -> Result<Vec<Channel>, String> {
    match input.value {
        Value::Multi(v) if v.len() >= 2 => Ok(v.clone()),
        Value::Signal(c) => {
            let same: Vec<Channel> =
                input.recording.channels.iter().filter(|x| x.signal_type == c.signal_type && (x.fs - c.fs).abs() < 1e-9).cloned().collect();
            if same.len() >= 2 { Ok(same) } else { Err("needs several EEG channels".into()) }
        }
        other => Err(format!("needs channels, got {}", other.summary())),
    }
}

fn run_microstates(input: &RunInput, p: &Params) -> Result<StepOutput, String> {
    let chans = channels_of(input)?;
    let data: Vec<Vec<f64>> = chans.iter().map(|c| c.data.clone()).collect();
    let k = p.usize_or("n_states", 4).clamp(2, 12);
    let ms = eeg::microstates(&data, chans[0].fs, k, p.usize_or("seed", 1) as u64).map_err(|e| e.to_string())?;
    let mut m = Matrix::from_rows(MatrixKind::Features, ms.templates.clone());
    m.row_labels = (0..k).map(|i| format!("state {}", (b'A' + i as u8) as char)).collect();
    m.col_labels = chans.iter().map(|c| c.name.clone()).collect();
    m.value_label = "template (normalised)".into();
    let mut out = matrix_output(input, m);
    out.scalars.insert("explained_variance".into(), Scalar::new(ms.explained_variance, "", "eeg.microstates.out.explained_variance"));
    for i in 0..k {
        out.scalars.insert(
            format!("state_{}_duration_ms", (b'A' + i as u8) as char),
            Scalar::new(ms.mean_duration_ms[i], "ms", "eeg.microstates.out.state_duration_ms"),
        );
        out.scalars
            .insert(format!("state_{}_coverage", (b'A' + i as u8) as char), Scalar::new(ms.coverage[i], "", "eeg.microstates.out.state_coverage"));
    }
    let fs = chans[0].fs;
    let labels_ch = Channel::new("microstate label".to_string(), chans[0].signal_type, Unit::Au, fs, ms.labels.iter().map(|l| *l as f64).collect());
    let gfp_ch = Channel::new("global field power".to_string(), chans[0].signal_type, chans[0].unit, fs, ms.gfp.clone());
    out.extra = Some(Value::Multi(vec![labels_ch, gfp_ch]));
    Ok(out)
}

fn run_bad_channels(input: &RunInput, p: &Params) -> Result<StepOutput, String> {
    let chans = channels_of(input)?;
    let data: Vec<Vec<f64>> = chans.iter().map(|c| c.data.clone()).collect();
    let (flags, reasons) = eeg::bad_channels(&data, p.f64_or("z_threshold", 3.0), p.f64_or("min_correlation", 0.2));
    let good: Vec<Channel> = chans.iter().zip(&flags).filter(|(_, f)| !**f).map(|(c, _)| c.clone()).collect();
    let mut out = multi_output(input, if p.bool_or("drop_bad", true) { good.clone() } else { chans.clone() });
    out.scalars.insert("n_bad".into(), Scalar::new(flags.iter().filter(|f| **f).count() as f64, "", "eeg.bad_channels.out.n_bad"));
    out.scalars.insert("n_good".into(), Scalar::new(good.len() as f64, "", "eeg.bad_channels.out.n_good"));
    let text = chans
        .iter()
        .zip(&flags)
        .zip(&reasons)
        .filter(|((_, f), _)| **f)
        .map(|((c, _), r)| format!("{}: {}", c.name, r))
        .collect::<Vec<_>>()
        .join("\n");
    Ok(out.with_text(if text.is_empty() { "no bad channels".into() } else { text }))
}

fn run_spindles(input: &RunInput, p: &Params) -> Result<StepOutput, String> {
    let ch = input.signal()?;
    let sp = eeg::spindles(&ch.data, ch.fs, p.f64_or("threshold_sd", 2.5)).map_err(|e| e.to_string())?;
    let least = super::limit_in(ch.unit, p.f64_or("slow_wave_min_amplitude", 40.0), Unit::Microvolt);
    let sw = eeg::slow_waves(&ch.data, ch.fs, least).map_err(|e| e.to_string())?;
    let mut events: Vec<Event> = sp
        .iter()
        .map(|(t, d, f)| Event {
            time_s: ch.start_s + t,
            label: format!("spindle {:.1} Hz", f),
            duration_s: Some(*d),
            channel: None,
            source: EventSource::Detector("eeg.sleep_events".into()),
        })
        .collect();
    events.extend(sw.iter().map(|(t, a)| Event {
        time_s: ch.start_s + t,
        label: format!("slow wave {}", super::told_in(ch.unit, *a, Unit::Microvolt, 0)),
        duration_s: None,
        channel: None,
        source: EventSource::Detector("eeg.sleep_events".into()),
    }));
    let mut m = BTreeMap::new();
    let minutes = ch.duration_s() / 60.0;
    m.insert("spindle_count".into(), sp.len() as f64);
    m.insert("spindles_per_min".into(), sp.len() as f64 / minutes.max(1e-9));
    m.insert("spindle_mean_duration_s".into(), if sp.is_empty() { f64::NAN } else { sp.iter().map(|s| s.1).sum::<f64>() / sp.len() as f64 });
    m.insert("spindle_mean_frequency_hz".into(), if sp.is_empty() { f64::NAN } else { sp.iter().map(|s| s.2).sum::<f64>() / sp.len() as f64 });
    m.insert("slow_wave_count".into(), sw.len() as f64);
    m.insert("slow_waves_per_min".into(), sw.len() as f64 / minutes.max(1e-9));
    Ok(scalars_output(input, "eeg.sleep_events", "", &m).with_events(events))
}

fn run_asymmetry(input: &RunInput, p: &Params) -> Result<StepOutput, String> {
    let left = input.signal()?;
    let right = input.second_signal(p)?;
    let lo = p.f64_or("low_hz", 8.0);
    let hi = p.f64_or("high_hz", 13.0);
    let power = |c: &Channel| -> Result<f64, String> {
        let seg = ((2.0 * c.fs) as usize).max(8).min(c.len());
        let s = welch(&c.data, c.fs, Window::Hann, seg, None, None, Detrend::Constant, Scaling::Density).map_err(|e| e.to_string())?;
        Ok(s.band_power(lo, hi))
    };
    let (pl, pr) = (power(left)?, power(&right)?);
    let mut m = BTreeMap::new();
    m.insert("asymmetry_ln_right_minus_left".into(), pr.max(1e-300).ln() - pl.max(1e-300).ln());
    m.insert("left_power".into(), pl);
    m.insert("right_power".into(), pr);
    Ok(scalars_output(input, "eeg.asymmetry", &super::squared(left.unit), &m).with_unit("", |key| key.starts_with("asymmetry")))
}

fn run_epoch_reject(input: &RunInput, p: &Params) -> Result<StepOutput, String> {
    let m = input.value.as_matrix().ok_or("needs epochs (a segment or ERP matrix)")?;
    // both limits are written in microvolts; epochs remember the unit of their signal
    let limit = |key: &str, usual: f64| super::limit_in(Unit::parse(&m.value_label), p.f64_or(key, usual), Unit::Microvolt);
    let thr = limit("max_abs", 100.0);
    let ptp = limit("max_peak_to_peak", 0.0);
    let mut kept = Vec::new();
    let mut rejected = 0;
    for r in 0..m.rows {
        let row: Vec<f64> = (0..m.cols).map(|c| m.get(r, c)).collect();
        let mx = row.iter().map(|v| v.abs()).fold(0.0, f64::max);
        let p2p = fiduwave_dsp::stats::max(&row) - fiduwave_dsp::stats::min(&row);
        if mx > thr || (ptp > 0.0 && p2p > ptp) {
            rejected += 1;
        } else {
            kept.push(row);
        }
    }
    if kept.is_empty() {
        return Err("every epoch was rejected; raise the threshold".into());
    }
    let mut out_m = Matrix::from_rows(m.kind, kept.clone());
    out_m.x = m.x.clone();
    out_m.x_label = m.x_label.clone();
    out_m.y_label = m.y_label.clone();
    out_m.value_label = m.value_label.clone();
    let mut out = matrix_output(input, out_m);
    out.scalars.insert("n_kept".into(), Scalar::new(kept.len() as f64, "", "eeg.epoch_reject.out.n_kept"));
    out.scalars.insert("n_rejected".into(), Scalar::new(rejected as f64, "", "eeg.epoch_reject.out.n_rejected"));
    out.dynamic.kept_pct = Some(100.0 * kept.len() as f64 / (kept.len() + rejected) as f64);
    Ok(out)
}

fn multi_facts(f: &SignalFacts, _p: &Params) -> SignalFacts {
    let mut g = f.clone();
    g.kind = DataKind::Multi;
    g
}

fn matrix_facts(f: &SignalFacts, _p: &Params) -> SignalFacts {
    let mut g = f.clone();
    g.kind = DataKind::Matrix;
    g
}

pub fn blocks() -> Vec<BlockDef> {
    vec![
        simple(
            "eeg.band_powers",
            "EEG band powers & Hjorth",
            Category::Eeg,
            "Niedermeyer & Lopes da Silva; Hjorth 1970",
            DataKind::Samples,
            DataKind::Scalars,
            vec![
                ParamDef::num("segment_s", 2.0, &[1.0, 4.0], 0.1, 600.0),
                ParamDef::num("low_hz", 0.5, &[], 0.01, 100.0),
                ParamDef::num("high_hz", 45.0, &[30.0], 1.0, 1000.0),
            ],
            vec![
                "delta_abs",
                "delta_rel",
                "theta_abs",
                "theta_rel",
                "alpha_abs",
                "alpha_rel",
                "beta_abs",
                "beta_rel",
                "gamma_abs",
                "gamma_rel",
                "high_gamma_abs",
                "high_gamma_rel",
                "total_power",
                "theta_beta_ratio",
                "alpha_beta_ratio",
                "delta_alpha_ratio",
                "alpha_peak_hz",
                "hjorth_activity",
                "hjorth_mobility",
                "hjorth_complexity",
                "spectral_edge_95_hz",
            ],
            vec!["EEG-003", "GEN-008"],
            run_band_powers,
        ),
        simple_with_facts(
            "eeg.erp",
            "Event-related potential",
            Category::Eeg,
            "Luck, An Introduction to the ERP Technique",
            DataKind::Samples,
            DataKind::Samples,
            vec![
                ParamDef::text("event_label", ""),
                ParamDef::num("before_s", 0.2, &[], 0.0, 10.0),
                ParamDef::num("after_s", 0.8, &[], 0.01, 60.0),
                ParamDef::num("baseline_s", 0.2, &[0.1], 0.0, 10.0),
                ParamDef::num("reject_amplitude", 0.0, &[100.0], 0.0, 1e9),
            ],
            vec![
                "n_epochs",
                "n_rejected",
                "positive_peak_amplitude",
                "positive_peak_latency_ms",
                "negative_peak_amplitude",
                "negative_peak_latency_ms",
            ],
            vec!["EEG-002", "GEN-007"],
            |f, _| {
                let mut g = f.clone();
                g.epoched = true;
                g
            },
            run_erp,
        ),
        simple_with_facts(
            "eeg.microstates",
            "Microstates",
            Category::Eeg,
            "Pascual-Marqui, Michel & Lehmann 1995",
            DataKind::Any,
            DataKind::Matrix,
            vec![ParamDef::int("n_states", 4, &[3, 5], 2, 12), ParamDef::int("seed", 1, &[], 0, 1_000_000).advanced()],
            vec!["explained_variance", "state_duration_ms", "state_coverage"],
            vec![],
            matrix_facts,
            run_microstates,
        ),
        simple_with_facts(
            "eeg.bad_channels",
            "Bad channel detection",
            Category::Eeg,
            "Bigdely-Shamlo et al. 2015 (PREP)",
            DataKind::Any,
            DataKind::Multi,
            vec![
                ParamDef::num("z_threshold", 3.0, &[2.5, 4.0], 0.5, 20.0),
                ParamDef::num("min_correlation", 0.2, &[], 0.0, 1.0),
                ParamDef::boolean("drop_bad", true, &[]),
            ],
            vec!["n_bad", "n_good"],
            vec!["EEG-001"],
            multi_facts,
            run_bad_channels,
        ),
        simple(
            "eeg.sleep_events",
            "Sleep spindles & slow waves",
            Category::Eeg,
            "Iber et al. 2007 (AASM); Lacourse et al. 2019",
            DataKind::Samples,
            DataKind::Scalars,
            vec![ParamDef::num("threshold_sd", 2.5, &[2.0, 3.0], 0.5, 10.0), ParamDef::num("slow_wave_min_amplitude", 40.0, &[], 0.0, 1e6)],
            vec![
                "spindle_count",
                "spindles_per_min",
                "spindle_mean_duration_s",
                "spindle_mean_frequency_hz",
                "slow_wave_count",
                "slow_waves_per_min",
            ],
            vec![],
            run_spindles,
        ),
        simple(
            "eeg.asymmetry",
            "Frontal asymmetry",
            Category::Eeg,
            "Allen, Coan & Nazarian 2004",
            DataKind::Samples,
            DataKind::Scalars,
            vec![
                ParamDef::step_ref("second_input"),
                ParamDef::channel_ref("other_channel"),
                ParamDef::num("low_hz", 8.0, &[], 0.1, 1000.0),
                ParamDef::num("high_hz", 13.0, &[], 0.1, 1000.0),
            ],
            vec!["asymmetry_ln_right_minus_left", "left_power", "right_power"],
            vec![],
            run_asymmetry,
        ),
        simple_with_facts(
            "eeg.epoch_reject",
            "Epoch rejection by amplitude",
            Category::Eeg,
            "none",
            DataKind::Matrix,
            DataKind::Matrix,
            vec![ParamDef::num("max_abs", 100.0, &[75.0, 150.0], 0.0, 1e9), ParamDef::num("max_peak_to_peak", 0.0, &[], 0.0, 1e9)],
            vec!["n_kept", "n_rejected"],
            vec![],
            matrix_facts,
            run_epoch_reject,
        ),
    ]
}
