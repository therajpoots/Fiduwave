//! PPG pack extensions: pulse morphology, per-pulse quality, SpO2, pulse arrival time and
//! PPG-derived respiration.

use super::{new_signal, scalars_output, simple, simple_with_facts};
use crate::{BlockDef, Category, ParamDef, RunInput, Scalar, StepOutput, Value};
use fiduwave_biosignal::ppg_more;
use fiduwave_signal_model::{Channel, DataKind, Params, ParamsExt, SignalFacts, SignalType, Unit};

fn pulses_and_source(input: &RunInput) -> Result<(Vec<usize>, f64, Channel), String> {
    match input.value {
        Value::Peaks { idx, fs, .. } => Ok((idx.clone(), *fs, input.source_signal.cloned().ok_or("no upstream PPG signal")?)),
        other => Err(format!("this block needs detected pulses (run 'PPG pulses' first), got {}", other.summary())),
    }
}

fn run_morphology(input: &RunInput, _p: &Params) -> Result<StepOutput, String> {
    let (peaks, fs, src) = pulses_and_source(input)?;
    let pulses = ppg_more::pulses(&src.data, fs, &peaks);
    if pulses.is_empty() {
        return Err("no complete pulses found".into());
    }
    let m = ppg_more::morphology_summary(&pulses, fs);
    let mut out = scalars_output(input, "ppg.morphology", "", &m);
    out.dynamic.kept_pct = Some(m["good_pulses_pct"]);
    out.extra = Some(Value::Waveform {
        t_s: pulses.iter().map(|pu| src.start_s + pu.peak as f64 / fs).collect(),
        y: pulses.iter().map(|pu| pu.amplitude).collect(),
        unit: src.unit,
        name: "pulse amplitude per beat".into(),
    });
    Ok(out)
}

fn run_spo2(input: &RunInput, p: &Params) -> Result<StepOutput, String> {
    let red = input.signal()?;
    let ir = input.second_signal(p)?;
    if (red.fs - ir.fs).abs() > 1e-9 {
        return Err("red and infrared channels must share the sampling rate".into());
    }
    let (times, spo2, r) =
        ppg_more::spo2(&red.data, &ir.data, red.fs, p.f64_or("window_s", 4.0), p.f64_or("calib_a", 110.0), p.f64_or("calib_b", 25.0));
    if spo2.is_empty() {
        return Err("too short for one window".into());
    }
    let fs = 1.0 / (p.f64_or("window_s", 4.0) / 2.0);
    let mut ch = Channel::new("SpO2 (ratio-of-ratios)".to_string(), SignalType::Ppg, Unit::Percent, fs, spo2.clone());
    ch.start_s = times[0];
    let mut out = new_signal(input, ch);
    out.scalars.insert("spo2_mean_pct".into(), Scalar::new(fiduwave_dsp::stats::mean(&spo2), "%", "ppg.spo2.out.spo2_mean_pct"));
    out.scalars.insert("spo2_min_pct".into(), Scalar::new(fiduwave_dsp::stats::min(&spo2), "%", "ppg.spo2.out.spo2_min_pct"));
    out.scalars.insert("ratio_of_ratios_mean".into(), Scalar::new(fiduwave_dsp::stats::mean(&r), "", "ppg.spo2.out.ratio_of_ratios_mean"));
    Ok(out.with_text("SpO2 = a − b·R uses a generic calibration unless device coefficients are entered; absolute values are not validated."))
}

fn run_pat(input: &RunInput, p: &Params) -> Result<StepOutput, String> {
    let (ppg_peaks, fs, src) = pulses_and_source(input)?;
    if src.signal_type == SignalType::Ecg {
        return Err("the inputs are the wrong way round: connect the pulses of the PPG to the input, and choose the step with the R peaks of the ECG as the second input".into());
    }
    let ecg_peaks: Vec<f64> = match input.second {
        Some(Value::Peaks { t_s, .. }) => t_s.clone(),
        _ => return Err("set 'second_input' to the ECG R-peak step".into()),
    };
    // a pulse that movement has bent has no certain foot
    let all = ppg_more::pulses(&src.data, fs, &ppg_peaks);
    let least = p.f64_or("min_template_corr", 0.85);
    let pulses: Vec<&ppg_more::Pulse> = all.iter().filter(|pu| pu.template_corr >= least).collect();
    let waves: Vec<(f64, f64)> = pulses.iter().map(|pu| (src.start_s + pu.foot as f64 / fs, src.start_s + pu.peak as f64 / fs)).collect();
    let (t, pf, pp) = ppg_more::pulse_arrival_time(&ecg_peaks, &waves, p.f64_or("max_delay_s", 0.6));
    if t.len() < 3 {
        return Err("fewer than three matched beats".into());
    }
    let dt = fiduwave_dsp::stats::median(&t.windows(2).map(|w| w[1] - w[0]).collect::<Vec<_>>()).max(0.2);
    let xq: Vec<f64> = (0..((t[t.len() - 1] - t[0]) / dt) as usize).map(|i| t[0] + i as f64 * dt).collect();
    let foot_interp = fiduwave_dsp::interp::linear(&t, &pf, &xq).map_err(|e| e.to_string())?;
    let mut ch = Channel::new("pulse arrival time (foot)".to_string(), SignalType::Ppg, Unit::Second, 1.0 / dt, foot_interp);
    ch.start_s = t[0];
    let mut out = new_signal(input, ch);
    out.scalars.insert("pat_foot_mean_ms".into(), Scalar::new(1000.0 * fiduwave_dsp::stats::mean(&pf), "ms", "ppg.pat.out.pat_foot_mean_ms"));
    out.scalars.insert("pat_peak_mean_ms".into(), Scalar::new(1000.0 * fiduwave_dsp::stats::mean(&pp), "ms", "ppg.pat.out.pat_peak_mean_ms"));
    out.scalars.insert("pat_sd_ms".into(), Scalar::new(1000.0 * fiduwave_dsp::stats::std(&pf, 1), "ms", "ppg.pat.out.pat_sd_ms"));
    out.scalars.insert("matched_beats".into(), Scalar::new(t.len() as f64, "", "ppg.pat.out.matched_beats"));
    let bent = all.len() - pulses.len();
    let kept = 100.0 * pulses.len() as f64 / all.len().max(1) as f64;
    out.dynamic.kept_pct = Some(kept);
    Ok(if bent > 0 { out.with_text(format!("{bent} of {} pulses were left out because their shape is disturbed", all.len())) } else { out })
}

fn run_derived_resp(input: &RunInput, p: &Params) -> Result<StepOutput, String> {
    let (peaks, fs, src) = pulses_and_source(input)?;
    let method = p.str_or("method", "am");
    let (r, fs_out, rate) =
        fiduwave_biosignal::resp::derived_from_beats(&src.data, fs, &peaks, method).ok_or("too few beats for derived respiration")?;
    let mut ch = Channel::new(format!("derived respiration ({method})"), SignalType::Respiration, Unit::Au, fs_out, r);
    ch.start_s = src.start_s + peaks.first().map(|&b| b as f64 / fs).unwrap_or(0.0);
    let mut out = new_signal(input, ch);
    out.scalars.insert("rate_bpm".into(), Scalar::new(rate, "breaths/min", "ppg.derived_respiration.out.rate_bpm"));
    out.dynamic.breathing_hz = Some(rate / 60.0);
    Ok(out)
}

fn run_pulse_quality(input: &RunInput, p: &Params) -> Result<StepOutput, String> {
    let (peaks, fs, src) = pulses_and_source(input)?;
    let pulses = ppg_more::pulses(&src.data, fs, &peaks);
    let thr = p.f64_or("min_template_corr", 0.85);
    let good: Vec<usize> = pulses.iter().filter(|pu| pu.template_corr >= thr).map(|pu| pu.peak).collect();
    let kept = 100.0 * good.len() as f64 / pulses.len().max(1) as f64;
    let mut facts = input.facts.clone();
    facts.kind = DataKind::Peaks;
    facts.kept_pct = Some(kept);
    let mut out = StepOutput::new(Value::Peaks { idx: good.clone(), fs, t_s: good.iter().map(|&i| src.start_s + i as f64 / fs).collect() }, facts);
    out.dynamic.kept_pct = Some(kept);
    out.scalars.insert("kept_pct".into(), Scalar::new(kept, "%", "ppg.quality.out.kept_pct"));
    out.scalars.insert("n_good".into(), Scalar::new(good.len() as f64, "", "ppg.quality.out.n_good"));
    out.scalars.insert("n_rejected".into(), Scalar::new((pulses.len() - good.len()) as f64, "", "ppg.quality.out.n_rejected"));
    Ok(out)
}

fn samples_facts(f: &SignalFacts, _p: &Params) -> SignalFacts {
    let mut g = f.clone();
    g.kind = DataKind::Samples;
    g
}

fn peaks_facts(f: &SignalFacts, _p: &Params) -> SignalFacts {
    let mut g = f.clone();
    g.kind = DataKind::Peaks;
    g
}

pub fn blocks() -> Vec<BlockDef> {
    vec![
        simple(
            "ppg.morphology",
            "Pulse morphology",
            Category::Ppg,
            "Elgendi 2012 (PPG morphology review)",
            DataKind::Peaks,
            DataKind::Scalars,
            vec![],
            vec![
                "n_pulses",
                "mean_amplitude",
                "amplitude_cv",
                "mean_rise_time_s",
                "mean_width_half_s",
                "augmentation_index",
                "reflection_index",
                "notch_detected_pct",
                "template_corr_mean",
                "good_pulses_pct",
            ],
            vec![],
            run_morphology,
        ),
        simple_with_facts(
            "ppg.quality",
            "Pulse quality (template match)",
            Category::Ppg,
            "Orphanidou et al. 2015",
            DataKind::Peaks,
            DataKind::Peaks,
            vec![ParamDef::num("min_template_corr", 0.85, &[0.8, 0.9], 0.0, 1.0)],
            vec!["kept_pct", "n_good", "n_rejected"],
            vec![],
            peaks_facts,
            run_pulse_quality,
        ),
        simple_with_facts(
            "ppg.spo2",
            "SpO2 (red + infrared)",
            Category::Ppg,
            "Ratio-of-ratios (Webster, Design of Pulse Oximeters 1997)",
            DataKind::Samples,
            DataKind::Samples,
            vec![
                ParamDef::step_ref("second_input"),
                ParamDef::channel_ref("other_channel"),
                ParamDef::num("window_s", 4.0, &[2.0, 8.0], 0.5, 60.0),
                ParamDef::num("calib_a", 110.0, &[], 50.0, 200.0),
                ParamDef::num("calib_b", 25.0, &[], 0.0, 100.0),
            ],
            vec!["spo2_mean_pct", "spo2_min_pct", "ratio_of_ratios_mean"],
            vec![],
            samples_facts,
            run_spo2,
        ),
        simple_with_facts(
            "ppg.pat",
            "Pulse arrival time (ECG → PPG)",
            Category::Ppg,
            "Mukkamala et al. 2015",
            DataKind::Peaks,
            DataKind::Samples,
            vec![
                ParamDef::step_ref("second_input"),
                ParamDef::num("max_delay_s", 0.6, &[], 0.1, 2.0),
                ParamDef::num("min_template_corr", 0.85, &[0.8, 0.9], 0.0, 1.0),
            ],
            vec!["pat_foot_mean_ms", "pat_peak_mean_ms", "pat_sd_ms", "matched_beats"],
            vec![],
            samples_facts,
            run_pat,
        ),
        simple_with_facts(
            "ppg.derived_respiration",
            "Respiration from PPG",
            Category::Ppg,
            "Charlton et al. 2016",
            DataKind::Peaks,
            DataKind::Samples,
            vec![ParamDef::choice("method", "am", &["fm", "bw"], &["am", "fm", "bw"])],
            vec!["rate_bpm"],
            vec![],
            samples_facts,
            run_derived_resp,
        ),
    ]
}
