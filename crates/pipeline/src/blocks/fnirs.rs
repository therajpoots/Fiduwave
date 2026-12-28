//! fNIRS pack: optical density, MBLL (HbO/HbR), scalp coupling index, motion correction,
//! short-channel regression, block average and GLM.

use super::{derived_signal, event_times, multi_output, new_signal, scalars_output, simple, simple_with_facts};
use crate::{BlockDef, Category, ParamDef, RunInput, Scalar, StepOutput, Value};
use fiduwave_biosignal::fnirs;
use fiduwave_signal_model::{Channel, DataKind, Dimension, Params, ParamsExt, SignalFacts, SignalType, Unit};
use std::collections::BTreeMap;

fn run_od(input: &RunInput, _p: &Params) -> Result<StepOutput, String> {
    let ch = input.signal()?;
    if ch.data.iter().any(|v| *v <= 0.0) {
        return Err("intensity must be positive to take −ln(I/I0); this channel has zero or negative values".into());
    }
    let mut out = derived_signal(input, fnirs::optical_density(&ch.data), "OD")?;
    if let Value::Signal(c) = &mut out.value {
        c.unit = Unit::OpticalDensity;
        c.signal_type = SignalType::Fnirs;
    }
    out.facts.unit = Unit::OpticalDensity;
    Ok(out)
}

/// The paired wavelength of this branch: the chosen second input, else (when nothing was chosen)
/// the other fNIRS / wavelength channel of the recording, converted to optical density when this
/// branch already is. The automatic choice is reported in the step's text.
fn paired_wavelength(input: &RunInput, p: &Params, this: &Channel) -> Result<(Channel, Option<String>), String> {
    match input.second_signal(p) {
        Ok(c) => Ok((c, None)),
        Err(e) => {
            let explicit = input.second.is_some() || !p.str_or("other_channel", "").is_empty();
            if explicit {
                return Err(e);
            }
            let own = |c: &Channel| c.name == this.name || this.name.starts_with(&c.name);
            let looks_nirs = |c: &Channel| {
                let n = c.name.to_lowercase();
                c.signal_type == SignalType::Fnirs || n.contains("nm") || n.contains("nirs") || n.contains("wl")
            };
            let candidate = input
                .recording
                .channels
                .iter()
                .find(|c| !own(c) && looks_nirs(c))
                .or_else(|| input.recording.channels.iter().find(|c| !own(c)))
                .ok_or_else(|| format!("{e}; the recording has no other channel to pair with"))?;
            if candidate.len() != this.len() || (candidate.fs - this.fs).abs() > 1e-9 {
                return Err(format!("{e}; the other channel '{}' has a different length or sampling rate", candidate.name));
            }
            let mut c = candidate.clone();
            if this.unit == Unit::OpticalDensity && c.unit != Unit::OpticalDensity {
                if c.data.iter().any(|v| *v <= 0.0) {
                    return Err(format!("the paired channel '{}' has zero or negative intensity values", c.name));
                }
                c.data = fnirs::optical_density(&c.data);
                c.unit = Unit::OpticalDensity;
            }
            let note = format!("paired automatically with channel '{}' (set 'other_channel' or 'second_input' to choose)", candidate.name);
            Ok((c, Some(note)))
        }
    }
}

fn run_mbll(input: &RunInput, p: &Params) -> Result<StepOutput, String> {
    let od1 = input.signal()?;
    super::measured_as(od1, &[Dimension::Absorbance], "optical density; put the block 'Optical density' before it")?;
    let (od2, note) = paired_wavelength(input, p, od1)?;
    let (hbo, hbr) = fnirs::mbll(
        &od1.data,
        &od2.data,
        p.f64_or("wavelength1_nm", 760.0),
        p.f64_or("wavelength2_nm", 850.0),
        p.f64_or("distance_cm", 3.0),
        p.f64_or("dpf1", 6.0),
        p.f64_or("dpf2", 6.0),
    )
    .map_err(|e| e.to_string())?;
    let hbt: Vec<f64> = hbo.iter().zip(&hbr).map(|(a, b)| a + b).collect();
    let mk = |name: &str, d: Vec<f64>| {
        let mut c = Channel::new(name.to_string(), SignalType::Fnirs, Unit::Micromolar, od1.fs, d);
        c.start_s = od1.start_s;
        c
    };
    let mut out = multi_output(input, vec![mk("HbO (µM)", hbo.clone()), mk("HbR (µM)", hbr.clone()), mk("HbT (µM)", hbt)]);
    out.scalars.insert("hbo_mean_um".into(), Scalar::new(fiduwave_dsp::stats::mean(&hbo), "µM", "fnirs.mbll.out.hbo_mean_um"));
    out.scalars.insert("hbr_mean_um".into(), Scalar::new(fiduwave_dsp::stats::mean(&hbr), "µM", "fnirs.mbll.out.hbr_mean_um"));
    if let Some(n) = note {
        out.text = Some(n);
    }
    Ok(out)
}

fn run_sci(input: &RunInput, p: &Params) -> Result<StepOutput, String> {
    let a = input.signal()?;
    let (b, note) = paired_wavelength(input, p, a)?;
    let sci = fnirs::scalp_coupling_index(&a.data, &b.data, a.fs).map_err(|e| e.to_string())?;
    let mut m = BTreeMap::new();
    m.insert("sci".into(), sci);
    m.insert("good_coupling".into(), if sci >= p.f64_or("threshold", 0.75) { 1.0 } else { 0.0 });
    let mut out = scalars_output(input, "fnirs.sci", "", &m);
    out.dynamic.kept_pct = Some(if sci >= p.f64_or("threshold", 0.75) { 100.0 } else { 0.0 });
    if let Some(n) = note {
        out.text = Some(n);
    }
    Ok(out)
}

fn run_motion(input: &RunInput, p: &Params) -> Result<StepOutput, String> {
    let ch = input.signal()?;
    let (fixed, gaps) = fnirs::motion_correct(&ch.data, ch.fs, p.f64_or("window_s", 1.0), p.f64_or("sd_threshold", 5.0));
    let mut out = derived_signal(input, fixed, "")?;
    out.scalars.insert("segments_corrected".into(), Scalar::new(gaps.len() as f64, "", "fnirs.motion_correct.out.segments_corrected"));
    out.scalars.insert(
        "corrected_time_pct".into(),
        Scalar::new(
            100.0 * gaps.iter().map(|g| g.1 - g.0).sum::<f64>() / ch.duration_s().max(1e-9),
            "%",
            "fnirs.motion_correct.out.corrected_time_pct",
        ),
    );
    Ok(out)
}

fn run_short_channel(input: &RunInput, p: &Params) -> Result<StepOutput, String> {
    let long = input.signal()?;
    let short = input.second_signal(p)?;
    let (cleaned, beta) = fnirs::short_channel_regression(&long.data, &short.data);
    let mut out = derived_signal(input, cleaned, "")?;
    out.scalars.insert("regression_beta".into(), Scalar::new(beta, "", "fnirs.short_channel.out.regression_beta"));
    Ok(out)
}

fn run_block_average(input: &RunInput, p: &Params) -> Result<StepOutput, String> {
    let ch = input.signal()?;
    let onsets: Vec<f64> = event_times(input, p.str_or("event_label", "")).iter().map(|t| t - ch.start_s).collect();
    if onsets.is_empty() {
        return Err("no events found".into());
    }
    let (t, mean, sem, n) =
        fnirs::block_average(&ch.data, ch.fs, &onsets, p.f64_or("before_s", 5.0), p.f64_or("after_s", 30.0)).map_err(|e| e.to_string())?;
    let mut avg = Channel::new(format!("block average ({n} blocks)"), ch.signal_type, ch.unit, ch.fs, mean.clone());
    avg.start_s = -p.f64_or("before_s", 5.0);
    let mut out = new_signal(input, avg);
    out.facts.epoched = true;
    out.extra = Some(Value::Waveform { t_s: t.clone(), y: sem, unit: ch.unit, name: "SEM".into() });
    let peak = mean.iter().enumerate().filter(|(i, _)| t[*i] > 0.0).fold((0usize, f64::NEG_INFINITY), |b, (i, v)| if *v > b.1 { (i, *v) } else { b });
    out.scalars.insert("n_blocks".into(), Scalar::new(n as f64, "", "fnirs.block_average.out.n_blocks"));
    out.scalars.insert("peak_response".into(), Scalar::new(peak.1, ch.unit.symbol(), "fnirs.block_average.out.peak_response"));
    out.scalars.insert("peak_latency_s".into(), Scalar::new(t[peak.0], "s", "fnirs.block_average.out.peak_latency_s"));
    Ok(out)
}

fn run_glm(input: &RunInput, p: &Params) -> Result<StepOutput, String> {
    let ch = input.signal()?;
    let labels: Vec<&str> = p.str_or("conditions", "").split(',').map(|s| s.trim()).filter(|s| !s.is_empty()).collect();
    let conditions: Vec<(String, Vec<f64>)> = if labels.is_empty() {
        vec![("task".into(), event_times(input, "").iter().map(|t| t - ch.start_s).collect())]
    } else {
        labels.iter().map(|l| (l.to_string(), event_times(input, l).iter().map(|t| t - ch.start_s).collect())).collect()
    };
    if conditions.iter().all(|c| c.1.is_empty()) {
        return Err("no events for the conditions".into());
    }
    let (m, r2) = fnirs::glm(&ch.data, ch.fs, &conditions, p.f64_or("duration_s", 10.0)).map_err(|e| e.to_string())?;
    Ok(glm_output(input, "fnirs.glm", &m, r2))
}

/// The numbers of a task model: `beta_NAME` and `t_NAME` of every condition share one explanation.
pub(crate) fn glm_output(input: &RunInput, block: &str, m: &BTreeMap<String, f64>, r2: f64) -> StepOutput {
    let mut out = scalars_output(input, block, "", &BTreeMap::from([("r_squared".to_string(), r2)]));
    for (key, v) in m {
        let kind = key.split('_').next().unwrap_or("beta");
        out.scalars.insert(key.clone(), Scalar::new(*v, "", format!("{block}.out.{kind}_condition")));
    }
    out.value = Value::Scalars(out.scalars.clone());
    out.with_text(format!("The task explains {:.1}% of the signal (R² = {r2:.3}).", 100.0 * r2))
}

fn run_hrf(input: &RunInput, p: &Params) -> Result<StepOutput, String> {
    let fs = if input.facts.fs > 0.0 { input.facts.fs } else { 10.0 };
    let h = fnirs::canonical_hrf(fs, p.f64_or("duration_s", 30.0));
    let ch = Channel::new("canonical HRF".to_string(), SignalType::Fnirs, Unit::Au, fs, h);
    Ok(new_signal(input, ch))
}

fn multi_facts(f: &SignalFacts, _p: &Params) -> SignalFacts {
    let mut g = f.clone();
    g.kind = DataKind::Multi;
    g.unit = Unit::Micromolar;
    g
}

pub fn blocks() -> Vec<BlockDef> {
    vec![
        simple_with_facts(
            "fnirs.optical_density",
            "Optical density",
            Category::Fnirs,
            "Delpy et al. 1988",
            DataKind::Samples,
            DataKind::Samples,
            vec![],
            vec![],
            vec![],
            |f, _| {
                let mut g = f.clone();
                g.unit = Unit::OpticalDensity;
                g
            },
            run_od,
        ),
        simple_with_facts(
            "fnirs.mbll",
            "Modified Beer–Lambert (HbO/HbR)",
            Category::Fnirs,
            "Delpy et al. 1988; Prahl 1998 (extinction coefficients)",
            DataKind::Samples,
            DataKind::Multi,
            vec![
                ParamDef::step_ref("second_input"),
                ParamDef::channel_ref("other_channel"),
                ParamDef::num("wavelength1_nm", 760.0, &[], 650.0, 1000.0),
                ParamDef::num("wavelength2_nm", 850.0, &[], 650.0, 1000.0),
                ParamDef::num("distance_cm", 3.0, &[], 0.1, 10.0),
                ParamDef::num("dpf1", 6.0, &[5.0, 7.0], 1.0, 15.0),
                ParamDef::num("dpf2", 6.0, &[5.0, 7.0], 1.0, 15.0),
            ],
            vec!["hbo_mean_um", "hbr_mean_um"],
            vec!["NIR-001"],
            multi_facts,
            run_mbll,
        ),
        simple(
            "fnirs.sci",
            "Scalp coupling index",
            Category::Fnirs,
            "Pollonini et al. 2014",
            DataKind::Samples,
            DataKind::Scalars,
            vec![ParamDef::step_ref("second_input"), ParamDef::channel_ref("other_channel"), ParamDef::num("threshold", 0.75, &[0.7, 0.8], 0.0, 1.0)],
            vec!["sci", "good_coupling"],
            vec!["NIR-002"],
            run_sci,
        ),
        simple(
            "fnirs.motion_correct",
            "Motion artifact correction",
            Category::Fnirs,
            "Scholkmann et al. 2010 (spline); moving-SD detection",
            DataKind::Samples,
            DataKind::Samples,
            vec![ParamDef::num("window_s", 1.0, &[0.5, 2.0], 0.1, 60.0), ParamDef::num("sd_threshold", 5.0, &[3.0, 8.0], 1.0, 50.0)],
            vec!["segments_corrected", "corrected_time_pct"],
            vec![],
            run_motion,
        ),
        simple(
            "fnirs.short_channel",
            "Short-channel regression",
            Category::Fnirs,
            "Gagnon et al. 2011",
            DataKind::Samples,
            DataKind::Samples,
            vec![ParamDef::step_ref("second_input"), ParamDef::channel_ref("other_channel")],
            vec!["regression_beta"],
            vec![],
            run_short_channel,
        ),
        simple_with_facts(
            "fnirs.block_average",
            "Block average",
            Category::Fnirs,
            "none",
            DataKind::Samples,
            DataKind::Samples,
            vec![
                ParamDef::text("event_label", ""),
                ParamDef::num("before_s", 5.0, &[], 0.0, 60.0),
                ParamDef::num("after_s", 30.0, &[20.0, 40.0], 1.0, 600.0),
            ],
            vec!["n_blocks", "peak_response", "peak_latency_s"],
            vec!["GEN-007"],
            |f, _| {
                let mut g = f.clone();
                g.epoched = true;
                g
            },
            run_block_average,
        ),
        simple(
            "fnirs.glm",
            "GLM with canonical HRF",
            Category::Fnirs,
            "Friston et al. 1994; Glover 1999; Barker et al. 2013",
            DataKind::Samples,
            DataKind::Scalars,
            vec![ParamDef::text("conditions", ""), ParamDef::num("duration_s", 10.0, &[], 0.1, 600.0)],
            vec!["beta_condition", "t_condition", "r_squared"],
            vec![],
            run_glm,
        ),
        simple_with_facts(
            "fnirs.hrf",
            "Canonical HRF",
            Category::Fnirs,
            "Glover 1999",
            DataKind::Any,
            DataKind::Samples,
            vec![ParamDef::num("duration_s", 30.0, &[], 1.0, 120.0)],
            vec![],
            vec![],
            |f, _| {
                let mut g = f.clone();
                g.kind = DataKind::Samples;
                g
            },
            run_hrf,
        ),
    ]
}
