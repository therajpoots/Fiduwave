//! More preprocessing: detrend, outlier (Hampel) repair, LOWESS and exponential smoothing,
//! unit conversion, rectification, re-referencing (CAR / channel), flip polarity.

use super::{derived_signal, multi_output, new_signal, simple, simple_with_facts};
use crate::{BlockDef, Category, ParamDef, RunInput, Scalar, StepOutput, Value};
use fiduwave_dsp::smooth::{ewma, hampel, lowess};
use fiduwave_signal_model::{Channel, DataKind, Params, ParamsExt, SignalFacts, Unit};

fn run_detrend(input: &RunInput, p: &Params) -> Result<StepOutput, String> {
    let ch = input.signal()?;
    let data = match p.str_or("method", "linear") {
        "constant" => fiduwave_dsp::detrend_constant(&ch.data),
        "polynomial" => {
            let deg = p.usize_or("degree", 3).clamp(1, 12);
            let t: Vec<f64> = (0..ch.len()).map(|i| i as f64 / ch.fs).collect();
            let c = fiduwave_dsp::smooth::polyfit(&t, &ch.data, deg);
            ch.data.iter().zip(&t).map(|(v, tt)| v - fiduwave_dsp::smooth::polyval(&c, *tt)).collect()
        }
        _ => fiduwave_dsp::detrend_linear(&ch.data),
    };
    derived_signal(input, data, "")
}

fn run_outliers(input: &RunInput, p: &Params) -> Result<StepOutput, String> {
    let ch = input.signal()?;
    let half = ((p.f64_or("window_s", 0.1) * ch.fs / 2.0) as usize).max(1);
    let (data, replaced) = hampel(&ch.data, half, p.f64_or("n_sigma", 3.0));
    let mut out = derived_signal(input, data, "")?;
    out.scalars.insert("replaced_samples".into(), Scalar::new(replaced.len() as f64, "", "preprocess.outliers.out.replaced_samples"));
    out.scalars.insert(
        "replaced_pct".into(),
        Scalar::new(100.0 * replaced.len() as f64 / ch.len().max(1) as f64, "%", "preprocess.outliers.out.replaced_pct"),
    );
    Ok(out)
}

fn run_lowess(input: &RunInput, p: &Params) -> Result<StepOutput, String> {
    let ch = input.signal()?;
    if ch.len() > 20000 {
        return Err("LOWESS is O(n²); downsample to fewer than 20 000 samples first".into());
    }
    let t: Vec<f64> = (0..ch.len()).map(|i| i as f64 / ch.fs).collect();
    let y = lowess(&t, &ch.data, p.f64_or("fraction", 0.1), p.usize_or("iterations", 2));
    let data = if p.bool_or("subtract", false) { ch.data.iter().zip(&y).map(|(a, b)| a - b).collect() } else { y };
    derived_signal(input, data, "")
}

fn run_ewma(input: &RunInput, p: &Params) -> Result<StepOutput, String> {
    let ch = input.signal()?;
    let tau = p.f64_or("time_constant_s", 0.1);
    let alpha = (1.0 / (tau * ch.fs).max(1.0)).clamp(1e-6, 1.0);
    derived_signal(input, ewma(&ch.data, alpha), "")
}

fn run_units(input: &RunInput, p: &Params) -> Result<StepOutput, String> {
    let ch = input.signal()?;
    let mut out = ch.clone();
    let target = Unit::parse(p.str_or("to_unit", "mV"));
    let gain = p.f64_or("gain", 1.0);
    if p.bool_or("declare_only", false) {
        out.unit = target;
    } else if gain != 1.0 {
        for v in &mut out.data {
            *v *= gain;
        }
        out.unit = target;
    } else {
        out.convert_unit(target)?;
    }
    Ok(new_signal(input, out))
}

fn run_rereference(input: &RunInput, p: &Params) -> Result<StepOutput, String> {
    let chans: Vec<Channel> = match input.value {
        Value::Multi(v) => v.clone(),
        Value::Signal(c) => {
            input.recording.channels.iter().filter(|x| x.signal_type == c.signal_type && (x.fs - c.fs).abs() < 1e-9).cloned().collect()
        }
        other => return Err(format!("needs channels, got {}", other.summary())),
    };
    if chans.len() < 2 {
        return Err("re-referencing needs at least two channels".into());
    }
    let data: Vec<Vec<f64>> = chans.iter().map(|c| c.data.clone()).collect();
    let out_data = match p.str_or("reference", "average") {
        "channel" => {
            let name = p.str_or("other_channel", "");
            let refs: Vec<&[f64]> = chans.iter().filter(|c| c.name.eq_ignore_ascii_case(name)).map(|c| c.data.as_slice()).collect();
            if refs.is_empty() {
                return Err(format!("reference channel '{name}' not found"));
            }
            fiduwave_biosignal::eeg::rereference(&data, &refs)
        }
        "linked" => {
            let names: Vec<&str> = p.str_or("linked_channels", "").split(',').map(|s| s.trim()).filter(|s| !s.is_empty()).collect();
            let refs: Vec<&[f64]> =
                chans.iter().filter(|c| names.iter().any(|n| c.name.eq_ignore_ascii_case(n))).map(|c| c.data.as_slice()).collect();
            if refs.is_empty() {
                return Err("no linked reference channels found".into());
            }
            fiduwave_biosignal::eeg::rereference(&data, &refs)
        }
        _ => fiduwave_biosignal::eeg::common_average_reference(&data),
    };
    let out: Vec<Channel> = chans
        .iter()
        .zip(out_data)
        .map(|(c, d)| {
            let mut x = c.clone();
            x.data = d;
            x
        })
        .collect();
    let mut o = multi_output(input, out);
    o.scalars.insert("n_channels".into(), Scalar::new(chans.len() as f64, "", "preprocess.rereference.out.n_channels"));
    Ok(o)
}

fn run_rectify(input: &RunInput, p: &Params) -> Result<StepOutput, String> {
    let ch = input.signal()?;
    let data: Vec<f64> = match p.str_or("mode", "full_wave") {
        "half_wave" => ch.data.iter().map(|v| v.max(0.0)).collect(),
        "square" => ch.data.iter().map(|v| v * v).collect(),
        _ => ch.data.iter().map(|v| v.abs()).collect(),
    };
    let mut out = derived_signal(input, data, "")?;
    out.facts.rectified = true;
    Ok(out)
}

fn rectified_facts(f: &SignalFacts, _p: &Params) -> SignalFacts {
    let mut g = f.clone();
    g.rectified = true;
    g
}

fn multi_facts(f: &SignalFacts, _p: &Params) -> SignalFacts {
    let mut g = f.clone();
    g.kind = DataKind::Multi;
    g
}

pub fn blocks() -> Vec<BlockDef> {
    vec![
        simple(
            "preprocess.detrend",
            "Detrend",
            Category::Preprocess,
            "none",
            DataKind::Samples,
            DataKind::Samples,
            vec![
                ParamDef::choice("method", "linear", &["constant", "polynomial"], &["constant", "linear", "polynomial"]),
                ParamDef::int("degree", 3, &[], 1, 12),
            ],
            vec![],
            vec![],
            run_detrend,
        ),
        simple(
            "preprocess.outliers",
            "Outlier repair (Hampel)",
            Category::Preprocess,
            "Hampel 1974; Pearson 2002",
            DataKind::Samples,
            DataKind::Samples,
            vec![ParamDef::num("window_s", 0.1, &[0.05, 0.2], 0.001, 100.0), ParamDef::num("n_sigma", 3.0, &[2.5, 4.0], 0.5, 20.0)],
            vec!["replaced_samples", "replaced_pct"],
            vec![],
            run_outliers,
        ),
        simple(
            "preprocess.lowess",
            "LOWESS smoothing",
            Category::Preprocess,
            "Cleveland 1979",
            DataKind::Samples,
            DataKind::Samples,
            vec![
                ParamDef::num("fraction", 0.1, &[0.05, 0.2], 0.01, 1.0),
                ParamDef::int("iterations", 2, &[], 1, 10),
                ParamDef::boolean("subtract", false, &[]),
            ],
            vec![],
            vec![],
            run_lowess,
        ),
        simple(
            "preprocess.ewma",
            "Exponential smoothing",
            Category::Preprocess,
            "none",
            DataKind::Samples,
            DataKind::Samples,
            vec![ParamDef::num("time_constant_s", 0.1, &[0.05, 0.2], 0.0001, 1e4)],
            vec![],
            vec![],
            run_ewma,
        ),
        simple_with_facts(
            "preprocess.units",
            "Convert units / apply gain",
            Category::Preprocess,
            "none",
            DataKind::Samples,
            DataKind::Samples,
            vec![
                ParamDef::choice(
                    "to_unit",
                    "mV",
                    &[],
                    &[
                        "V", "mV", "uV", "S", "uS", "s", "ms", "Hz", "bpm", "C", "mmHg", "kPa", "g", "mg", "m/s2", "N", "mm", "deg", "rad", "deg/s",
                        "ohm", "ohm/s", "L/s", "L", "mg/dL", "mmol/L", "%", "uM", "dB", "counts", "au",
                    ],
                ),
                ParamDef::num("gain", 1.0, &[], -1e12, 1e12),
                ParamDef::boolean("declare_only", false, &[]).advanced(),
            ],
            vec![],
            vec![],
            |f, p| {
                let mut g = f.clone();
                g.unit = Unit::parse(p.str_or("to_unit", "mV"));
                g
            },
            run_units,
        ),
        simple_with_facts(
            "preprocess.rereference",
            "Re-reference channels",
            Category::Preprocess,
            "Nunez & Srinivasan 2006",
            DataKind::Any,
            DataKind::Multi,
            vec![
                ParamDef::choice("reference", "average", &["channel"], &["average", "channel", "linked"]),
                ParamDef::channel_ref("other_channel"),
                ParamDef::text("linked_channels", ""),
            ],
            vec!["n_channels"],
            vec!["EEG-001"],
            multi_facts,
            run_rereference,
        ),
        simple_with_facts(
            "preprocess.rectify",
            "Rectify",
            Category::Preprocess,
            "none",
            DataKind::Samples,
            DataKind::Samples,
            vec![ParamDef::choice("mode", "full_wave", &[], &["full_wave", "half_wave", "square"])],
            vec![],
            vec!["EMG-002"],
            rectified_facts,
            run_rectify,
        ),
    ]
}
