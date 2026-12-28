//! EMG pack extensions: feature sets, fatigue, MVC normalisation, co-contraction, ECG removal
//! and muscle synergies.

use super::{derived_signal, matrix_output, multi_output, scalars_output, simple, simple_with_facts};
use crate::{BlockDef, Category, Matrix, MatrixKind, ParamDef, RunInput, Scalar, StepOutput, Value};
use fiduwave_biosignal::emg_more;
use fiduwave_signal_model::{Channel, DataKind, Params, ParamsExt, SignalFacts, Unit};
use std::collections::BTreeMap;

fn run_features(input: &RunInput, p: &Params) -> Result<StepOutput, String> {
    let ch = input.signal()?;
    let window_s = p.f64_or("window_s", 0.0);
    let with_units = |out: StepOutput| {
        let in_unit = |key: &str| ["rms", "mav", "iemg", "waveform_length"].contains(&key);
        out.with_unit(ch.unit.symbol(), in_unit).with_unit(&super::squared(ch.unit), |key| key == "variance")
    };
    if window_s <= 0.0 {
        let m = emg_more::features(&ch.data, ch.fs);
        return Ok(with_units(scalars_output(input, "emg.features", "", &m)));
    }
    let fo = emg_more::features_over_time(&ch.data, ch.fs, window_s, p.f64_or("step_s", window_s / 2.0));
    if fo.is_empty() {
        return Err("signal shorter than one window".into());
    }
    let tracks = [
        ("rms", "RMS", ch.unit),
        ("mav", "mean absolute value", ch.unit),
        ("waveform_length", "waveform length", ch.unit),
        ("zero_crossings", "zero crossings", Unit::Au),
        ("median_frequency_hz", "median frequency", Unit::Hertz),
        ("mean_frequency_hz", "mean frequency", Unit::Hertz),
    ];
    let fs_out = 1.0 / p.f64_or("step_s", window_s / 2.0);
    let track = |(key, name, unit): &(&str, &str, Unit)| {
        let mut c =
            Channel::new(name.to_string(), ch.signal_type, *unit, fs_out, fo.iter().map(|f| f.1.get(*key).copied().unwrap_or(f64::NAN)).collect());
        c.start_s = fo[0].0;
        c
    };
    let chans: Vec<Channel> = tracks.iter().map(track).collect();
    let overall = emg_more::features(&ch.data, ch.fs);
    Ok(with_units(multi_output(input, chans).with_scalars("emg.features", "", &overall)))
}

fn run_fatigue(input: &RunInput, p: &Params) -> Result<StepOutput, String> {
    let ch = input.signal()?;
    let (t, mdf, slope, r) = emg_more::fatigue(&ch.data, ch.fs, p.f64_or("window_s", 1.0)).map_err(|e| e.to_string())?;
    let mut m = BTreeMap::new();
    m.insert("mdf_slope_hz_per_min".into(), slope);
    m.insert("mdf_slope_r".into(), r);
    m.insert("mdf_start_hz".into(), mdf.first().copied().unwrap_or(f64::NAN));
    m.insert("mdf_end_hz".into(), mdf.last().copied().unwrap_or(f64::NAN));
    m.insert(
        "mdf_change_pct".into(),
        100.0 * (mdf.last().copied().unwrap_or(0.0) - mdf.first().copied().unwrap_or(0.0)) / mdf.first().copied().unwrap_or(1.0).max(1e-9),
    );
    let mut out = scalars_output(input, "emg.fatigue", "", &m);
    out.extra = Some(Value::Waveform { t_s: t, y: mdf, unit: Unit::Hertz, name: "median frequency over time".into() });
    Ok(out)
}

fn run_mvc(input: &RunInput, p: &Params) -> Result<StepOutput, String> {
    let ch = input.signal()?;
    let mvc = p.f64_or("mvc_value", 0.0);
    let (data, reference, how) = emg_more::normalise_mvc(&ch.data, if mvc > 0.0 { Some(mvc) } else { None });
    let mut out = derived_signal(input, data, "% MVC")?;
    if let Value::Signal(c) = &mut out.value {
        c.unit = Unit::Percent;
    }
    out.facts.unit = Unit::Percent;
    out.scalars.insert("reference_value".into(), Scalar::new(reference, ch.unit.symbol(), "emg.normalise_mvc.out.reference_value"));
    Ok(out.with_text(format!("normalised to {how}")))
}

fn run_cocontraction(input: &RunInput, p: &Params) -> Result<StepOutput, String> {
    let a = input.signal()?;
    let b = input.second_signal(p)?;
    // a raw EMG swings around zero: its strength is the RMS over a tenth of a second
    let raw = |c: &Channel| c.data.iter().any(|v| *v < 0.0);
    let own_unit = p.str_or("normalise", "own_maximum") == "own_maximum";
    let strength = |c: &Channel| -> Vec<f64> {
        let mut env = c.data.clone();
        if raw(c) {
            let power: Vec<f64> = c.data.iter().map(|v| v * v).collect();
            env = fiduwave_dsp::smooth::moving_average(&power, ((0.1 * c.fs) as usize).max(1)).into_iter().map(|v| v.max(0.0).sqrt()).collect();
        }
        let top = if own_unit { fiduwave_dsp::stats::percentile(&env, 99.0) } else { 1.0 };
        env.into_iter().map(|v| v / top.max(1e-300)).collect()
    };
    let (cci, overlap) = emg_more::cocontraction(&strength(a), &strength(&b));
    let mut m = BTreeMap::new();
    m.insert("cci".into(), cci);
    m.insert("overlap_fraction".into(), overlap);
    let mut text = String::new();
    if raw(a) || raw(&b) {
        text.push_str("Raw signals were turned into envelopes first (RMS over 0.1 s). ");
    }
    text.push_str(if own_unit {
        "Each muscle is measured in units of its own strongest activity in this recording."
    } else {
        "The envelopes were used as they are; both must have the same meaning, such as percent of a maximal contraction."
    });
    Ok(scalars_output(input, "emg.cocontraction", "", &m).with_text(text))
}

fn run_remove_ecg(input: &RunInput, p: &Params) -> Result<StepOutput, String> {
    let ch = input.signal()?;
    let peaks: Vec<usize> = match input.second {
        Some(Value::Peaks { t_s, .. }) => t_s.iter().map(|t| ((t - ch.start_s) * ch.fs).round().max(0.0) as usize).collect(),
        _ => {
            // detect in the EMG itself (low-pass QRS energy)
            let det = fiduwave_biosignal::ecg::pan_tompkins(&ch.data, ch.fs, &fiduwave_biosignal::ecg::PanTompkinsParams::default())
                .map_err(|e| e.to_string())?;
            det.peaks
        }
    };
    let (cleaned, tmpl) = emg_more::remove_ecg_template(&ch.data, ch.fs, &peaks, p.f64_or("before_s", 0.1), p.f64_or("after_s", 0.15));
    let removed: f64 =
        ch.data.iter().zip(&cleaned).map(|(x, y)| (x - y).powi(2)).sum::<f64>() / ch.data.iter().map(|v| v * v).sum::<f64>().max(1e-300);
    let mut out = derived_signal(input, cleaned, "")?;
    out.scalars.insert("beats_used".into(), Scalar::new(peaks.len() as f64, "", "emg.remove_ecg.out.beats_used"));
    out.scalars.insert("removed_energy_fraction".into(), Scalar::new(removed, "", "emg.remove_ecg.out.removed_energy_fraction"));
    out.extra = Some(Value::Waveform {
        t_s: (0..tmpl.len()).map(|i| i as f64 / ch.fs - p.f64_or("before_s", 0.1)).collect(),
        y: tmpl,
        unit: ch.unit,
        name: "removed ECG template".into(),
    });
    Ok(out)
}

fn run_synergies(input: &RunInput, p: &Params) -> Result<StepOutput, String> {
    let chans: Vec<Channel> = match input.value {
        Value::Multi(v) => v.clone(),
        Value::Signal(c) => input.recording.channels.iter().filter(|x| x.signal_type == c.signal_type).cloned().collect(),
        other => return Err(format!("needs several EMG envelopes, got {}", other.summary())),
    };
    if chans.len() < 2 {
        return Err("needs at least two muscle envelopes (connect 'All channels' after an envelope block, or a multi-channel output)".into());
    }
    let env: Vec<Vec<f64>> = chans.iter().map(|c| c.data.iter().map(|v| v.abs()).collect()).collect();
    let k = p.usize_or("n_synergies", 2).max(1);
    let (w, h, vaf) = emg_more::synergies(&env, k).map_err(|e| e.to_string())?;
    let mut m = Matrix::from_rows(MatrixKind::Features, (0..w.rows).map(|i| w.row(i).to_vec()).collect());
    m.row_labels = chans.iter().map(|c| c.name.clone()).collect();
    m.col_labels = (1..=k).map(|c| format!("synergy {c}")).collect();
    m.value_label = "muscle weight".into();
    let mut out = matrix_output(input, m);
    let fs = chans[0].fs;
    let act: Vec<Channel> =
        (0..k).map(|i| Channel::new(format!("synergy {} activation", i + 1), chans[0].signal_type, Unit::Au, fs, h.row(i).to_vec())).collect();
    out.extra = Some(Value::Multi(act));
    out.scalars.insert("vaf".into(), Scalar::new(vaf, "", "emg.synergies.out.vaf"));
    out.scalars.insert("n_muscles".into(), Scalar::new(chans.len() as f64, "", "emg.synergies.out.n_muscles"));
    Ok(out)
}

fn multi_or_scalars(f: &SignalFacts, p: &Params) -> SignalFacts {
    let mut g = f.clone();
    g.kind = if p.f64_or("window_s", 0.0) > 0.0 { DataKind::Multi } else { DataKind::Scalars };
    g
}

fn matrix_facts(f: &SignalFacts, _p: &Params) -> SignalFacts {
    let mut g = f.clone();
    g.kind = DataKind::Matrix;
    g
}

pub fn blocks() -> Vec<BlockDef> {
    vec![
        simple_with_facts(
            "emg.features",
            "EMG feature set",
            Category::Emg,
            "Phinyomark et al. 2012",
            DataKind::Samples,
            DataKind::Scalars,
            vec![ParamDef::num("window_s", 0.0, &[], 0.0, 600.0), ParamDef::num("step_s", 0.25, &[], 0.001, 600.0)],
            vec![
                "mav",
                "rms",
                "iemg",
                "waveform_length",
                "zero_crossings",
                "slope_sign_changes",
                "willison_amplitude",
                "variance",
                "kurtosis",
                "mean_frequency_hz",
                "median_frequency_hz",
                "peak_frequency_hz",
                "power_20_450_hz",
            ],
            vec!["EMG-001"],
            multi_or_scalars,
            run_features,
        ),
        simple(
            "emg.fatigue",
            "Fatigue (median-frequency slope)",
            Category::Emg,
            "De Luca 1997",
            DataKind::Samples,
            DataKind::Scalars,
            vec![ParamDef::num("window_s", 1.0, &[0.5, 2.0], 0.1, 60.0)],
            vec!["mdf_slope_hz_per_min", "mdf_slope_r", "mdf_start_hz", "mdf_end_hz", "mdf_change_pct"],
            vec!["EMG-005"],
            run_fatigue,
        ),
        simple_with_facts(
            "emg.normalise_mvc",
            "Normalise to MVC",
            Category::Emg,
            "Besomi et al. 2020 (CEDE normalisation matrix)",
            DataKind::Samples,
            DataKind::Samples,
            vec![ParamDef::num("mvc_value", 0.0, &[], 0.0, 1e9)],
            vec!["reference_value"],
            vec!["EMG-003"],
            |f, _| {
                let mut g = f.clone();
                g.unit = Unit::Percent;
                g
            },
            run_mvc,
        ),
        simple(
            "emg.cocontraction",
            "Co-contraction index",
            Category::Emg,
            "Rudolph et al. 2000",
            DataKind::Samples,
            DataKind::Scalars,
            vec![
                ParamDef::step_ref("second_input"),
                ParamDef::channel_ref("other_channel"),
                ParamDef::choice("normalise", "own_maximum", &[], &["own_maximum", "none"]),
            ],
            vec!["cci", "overlap_fraction"],
            vec!["EMG-003"],
            run_cocontraction,
        ),
        simple(
            "emg.remove_ecg",
            "Remove ECG from EMG (template)",
            Category::Emg,
            "Drake & Callaghan 2006",
            DataKind::Samples,
            DataKind::Samples,
            vec![ParamDef::step_ref("second_input"), ParamDef::num("before_s", 0.1, &[], 0.01, 1.0), ParamDef::num("after_s", 0.15, &[], 0.01, 1.0)],
            vec!["beats_used", "removed_energy_fraction"],
            vec!["EMG-006"],
            run_remove_ecg,
        ),
        simple_with_facts(
            "emg.synergies",
            "Muscle synergies (NMF)",
            Category::Emg,
            "Tresch, Saltiel & Bizzi 1999",
            DataKind::Any,
            DataKind::Matrix,
            vec![ParamDef::int("n_synergies", 2, &[3], 1, 16)],
            vec!["vaf", "n_muscles"],
            vec![],
            matrix_facts,
            run_synergies,
        ),
    ]
}
