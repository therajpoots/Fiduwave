//! More filters: adaptive (LMS/NLMS/RLS/Wiener) with a reference input, adaptive mains
//! canceller, adaptive line enhancer, Kalman smoothers, comb notch for harmonics, spectral
//! interpolation of mains bins, and Savitzky–Golay derivative smoothing.

use super::{derived_signal, simple, simple_with_facts};
use crate::{BlockDef, Category, ParamDef, RunInput, Scalar, StepOutput};
use fiduwave_dsp::adaptive::{self, Algorithm};
use fiduwave_dsp::iir::{iirnotch, sosfilt, sosfiltfilt};
use fiduwave_dsp::spectral::{irfft, rfft, rfftfreq};
use fiduwave_signal_model::{DataKind, Params, ParamsExt, SignalFacts};

fn run_adaptive(input: &RunInput, p: &Params) -> Result<StepOutput, String> {
    let ch = input.signal()?;
    let reference = input.second_signal(p)?;
    if (reference.fs - ch.fs).abs() > 1e-9 {
        return Err("the reference must have the same sampling rate as the signal".into());
    }
    let taps = p.usize_or("taps", 16).max(1);
    let alg = Algorithm::parse(p.str_or("algorithm", "nlms")).ok_or("unknown algorithm")?;
    // only the changes of the reference can explain an artifact: a constant offset (gravity on an
    // accelerometer) would dominate the adaptation, and a sensor at rest must not steer the filter
    let centre = fiduwave_dsp::stats::mean(&reference.data);
    let moved: Vec<f64> = reference.data.iter().map(|v| v - centre).collect();
    let floor = 0.1 * taps as f64 * fiduwave_dsp::stats::variance(&moved, 0);
    let r = if p.str_or("algorithm", "nlms") == "wiener" {
        adaptive::wiener_fir(&ch.data, &moved, taps)
    } else {
        adaptive::adaptive_filter_with(&ch.data, &moved, taps, alg, p.f64_or("step_size", 0.01), p.f64_or("forgetting", 0.999), floor)
    }
    .map_err(|e| e.to_string())?;
    let keep = p.str_or("output", "cleaned");
    let data = if keep == "estimate" { r.estimate.clone() } else { r.error.clone() };
    let mut out = derived_signal(input, data, "")?;
    out.scalars.insert("final_mse".into(), Scalar::new(r.final_mse, "", "filter.adaptive.out.final_mse"));
    out.scalars.insert("taps".into(), Scalar::new(taps as f64, "", "filter.adaptive.out.taps"));
    let removed: f64 = r.estimate.iter().map(|v| v * v).sum::<f64>() / ch.data.iter().map(|v| v * v).sum::<f64>().max(1e-300);
    out.scalars.insert("removed_energy_fraction".into(), Scalar::new(removed, "", "filter.adaptive.out.removed_energy_fraction"));
    Ok(out.with_text(format!("weights: {}", r.weights.iter().map(|w| format!("{w:.4}")).collect::<Vec<_>>().join(", "))))
}

fn run_adaptive_mains(input: &RunInput, p: &Params) -> Result<StepOutput, String> {
    let ch = input.signal()?;
    let mains = p.f64_or("mains_hz", 50.0);
    let y = adaptive::adaptive_mains_cancel(&ch.data, ch.fs, mains, p.usize_or("harmonics", 2), p.f64_or("step_size", 0.005))
        .map_err(|e| e.to_string())?;
    let removed: f64 = ch.data.iter().zip(&y).map(|(a, b)| (a - b).powi(2)).sum::<f64>() / ch.data.iter().map(|v| v * v).sum::<f64>().max(1e-300);
    let mut out = derived_signal(input, y, "")?;
    out.facts.notch_hz.push(mains);
    out.scalars.insert("removed_energy_fraction".into(), Scalar::new(removed, "", "filter.adaptive_mains.out.removed_energy_fraction"));
    Ok(out)
}

fn run_line_enhancer(input: &RunInput, p: &Params) -> Result<StepOutput, String> {
    let ch = input.signal()?;
    let r = adaptive::line_enhancer(
        &ch.data,
        p.usize_or("delay_samples", 1),
        p.usize_or("taps", 32),
        Algorithm::parse(p.str_or("algorithm", "nlms")).unwrap_or(Algorithm::Nlms),
        p.f64_or("step_size", 0.05),
        p.f64_or("forgetting", 0.999),
    )
    .map_err(|e| e.to_string())?;
    let data = if p.str_or("output", "periodic") == "broadband" { r.error } else { r.estimate };
    derived_signal(input, data, "")
}

fn run_kalman(input: &RunInput, p: &Params) -> Result<StepOutput, String> {
    let ch = input.signal()?;
    let q = p.f64_or("process_variance", 1e-4);
    let rv = p.f64_or("measurement_variance", 0.01);
    let r = if p.str_or("model", "level") == "constant_velocity" {
        adaptive::kalman_constant_velocity(&ch.data, q, rv)
    } else {
        adaptive::kalman_level(&ch.data, q, rv)
    };
    let data = if p.str_or("output", "level") == "trend" { r.trend } else { r.level };
    derived_signal(input, data, "")
}

fn run_comb(input: &RunInput, p: &Params) -> Result<StepOutput, String> {
    let ch = input.signal()?;
    let mains = p.f64_or("mains_hz", 50.0);
    let q = p.f64_or("q", 30.0);
    let n = p.usize_or("harmonics", 4).max(1);
    let mut data = ch.data.clone();
    let mut applied = Vec::new();
    for k in 1..=n {
        let f = mains * k as f64;
        if f >= 0.49 * ch.fs {
            break;
        }
        let sos = iirnotch(f, q, ch.fs).map_err(|e| e.to_string())?;
        data = if p.bool_or("zero_phase", true) { sosfiltfilt(&sos, &data).map_err(|e| e.to_string())? } else { sosfilt(&sos, &data) };
        applied.push(f);
    }
    let mut out = derived_signal(input, data, "")?;
    out.facts.notch_hz.extend(applied.iter().copied());
    out.scalars.insert("notches_applied".into(), Scalar::new(applied.len() as f64, "", "filter.comb.out.notches_applied"));
    Ok(out)
}

fn run_spectral_interpolation(input: &RunInput, p: &Params) -> Result<StepOutput, String> {
    let ch = input.signal()?;
    let mains = p.f64_or("mains_hz", 50.0);
    let width = p.f64_or("width_hz", 1.0);
    let n_h = p.usize_or("harmonics", 3).max(1);
    let n = ch.len();
    let mut spec = rfft(&ch.data);
    let freqs = rfftfreq(n, ch.fs);
    let df = ch.fs / n as f64;
    let mut replaced = 0usize;
    for k in 1..=n_h {
        let f0 = mains * k as f64;
        if f0 >= ch.fs / 2.0 {
            break;
        }
        let lo = ((f0 - width / 2.0) / df).floor() as usize;
        let hi = (((f0 + width / 2.0) / df).ceil() as usize).min(freqs.len() - 1);
        let margin = ((width / df).ceil() as usize).max(2);
        let a = lo.saturating_sub(margin);
        let b = (hi + margin).min(freqs.len() - 1);
        // mean magnitude of the neighbouring bins, random-free phase kept from the original
        let neigh: Vec<f64> = (a..lo).chain(hi + 1..=b).map(|i| spec[i].norm()).collect();
        let target = if neigh.is_empty() { 0.0 } else { neigh.iter().sum::<f64>() / neigh.len() as f64 };
        for i in lo..=hi {
            let m = spec[i].norm();
            if m > 0.0 {
                spec[i] *= target / m;
            }
            replaced += 1;
        }
    }
    let data = irfft(&spec, n);
    let mut out = derived_signal(input, data, "")?;
    out.facts.notch_hz.push(mains);
    out.scalars.insert("bins_replaced".into(), Scalar::new(replaced as f64, "", "filter.spectral_interpolation.out.bins_replaced"));
    Ok(out)
}

fn run_savgol(input: &RunInput, p: &Params) -> Result<StepOutput, String> {
    let ch = input.signal()?;
    let w = ((p.f64_or("window_s", 0.05) * ch.fs) as usize).max(3) | 1;
    let order = p.usize_or("polyorder", 3).min(w - 1);
    let y = fiduwave_dsp::smooth::savgol_filter(&ch.data, w, order).map_err(|e| e.to_string())?;
    let deriv = p.usize_or("derivative", 0);
    let mut data = y;
    for _ in 0..deriv {
        data = fiduwave_dsp::transforms::derivative(&data, ch.fs);
    }
    derived_signal(input, data, if deriv > 0 { "derivative" } else { "" })
}

fn notch_facts(f: &SignalFacts, p: &Params) -> SignalFacts {
    let mut g = f.clone();
    g.notch_hz.push(p.f64_or("mains_hz", 50.0));
    g
}

pub fn blocks() -> Vec<BlockDef> {
    vec![
        simple(
            "filter.adaptive",
            "Adaptive filter (reference input)",
            Category::Filter,
            "Widrow & Hoff 1960; Haykin, Adaptive Filter Theory",
            DataKind::Samples,
            DataKind::Samples,
            vec![
                ParamDef::step_ref("second_input"),
                ParamDef::channel_ref("other_channel"),
                ParamDef::choice("algorithm", "nlms", &["lms", "rls"], &["lms", "nlms", "rls", "wiener"]),
                ParamDef::int("taps", 16, &[8, 32], 1, 1024),
                ParamDef::num("step_size", 0.01, &[0.005, 0.02], 1e-6, 2.0),
                ParamDef::num("forgetting", 0.999, &[], 0.5, 1.0).advanced(),
                ParamDef::choice("output", "cleaned", &[], &["cleaned", "estimate"]).advanced(),
            ],
            vec!["final_mse", "taps", "removed_energy_fraction"],
            vec![],
            run_adaptive,
        ),
        simple_with_facts(
            "filter.adaptive_mains",
            "Adaptive mains canceller",
            Category::Filter,
            "Widrow et al. 1975",
            DataKind::Samples,
            DataKind::Samples,
            vec![
                ParamDef::num("mains_hz", 50.0, &[60.0], 10.0, 400.0),
                ParamDef::int("harmonics", 2, &[1, 3], 1, 10),
                ParamDef::num("step_size", 0.005, &[0.002, 0.01], 1e-6, 0.5),
            ],
            vec!["removed_energy_fraction"],
            vec!["GEN-010"],
            notch_facts,
            run_adaptive_mains,
        ),
        simple(
            "filter.line_enhancer",
            "Adaptive line enhancer",
            Category::Filter,
            "Widrow et al. 1975",
            DataKind::Samples,
            DataKind::Samples,
            vec![
                ParamDef::int("delay_samples", 1, &[], 1, 10000),
                ParamDef::int("taps", 32, &[], 1, 1024),
                ParamDef::choice("algorithm", "nlms", &[], &["lms", "nlms", "rls"]),
                ParamDef::num("step_size", 0.05, &[], 1e-6, 2.0),
                ParamDef::num("forgetting", 0.999, &[], 0.5, 1.0).advanced(),
                ParamDef::choice("output", "periodic", &[], &["periodic", "broadband"]),
            ],
            vec![],
            vec![],
            run_line_enhancer,
        ),
        simple(
            "filter.kalman",
            "Kalman smoother",
            Category::Filter,
            "Kalman 1960",
            DataKind::Samples,
            DataKind::Samples,
            vec![
                ParamDef::choice("model", "level", &[], &["level", "constant_velocity"]),
                ParamDef::num("process_variance", 1e-4, &[1e-5, 1e-3], 1e-12, 1e6),
                ParamDef::num("measurement_variance", 0.01, &[0.001, 0.1], 1e-12, 1e6),
                ParamDef::choice("output", "level", &[], &["level", "trend"]).advanced(),
            ],
            vec![],
            vec![],
            run_kalman,
        ),
        simple_with_facts(
            "filter.comb",
            "Comb notch (mains + harmonics)",
            Category::Filter,
            "Orfanidis, Introduction to Signal Processing",
            DataKind::Samples,
            DataKind::Samples,
            vec![
                ParamDef::num("mains_hz", 50.0, &[60.0], 10.0, 400.0),
                ParamDef::int("harmonics", 4, &[2, 6], 1, 20),
                ParamDef::num("q", 30.0, &[20.0, 50.0], 1.0, 500.0),
                ParamDef::boolean("zero_phase", true, &[]).advanced(),
            ],
            vec!["notches_applied"],
            vec!["GEN-010"],
            notch_facts,
            run_comb,
        ),
        simple_with_facts(
            "filter.spectral_interpolation",
            "Spectral interpolation (mains)",
            Category::Filter,
            "Leske & Dalal 2019",
            DataKind::Samples,
            DataKind::Samples,
            vec![
                ParamDef::num("mains_hz", 50.0, &[60.0], 10.0, 400.0),
                ParamDef::num("width_hz", 1.0, &[0.5, 2.0], 0.01, 20.0),
                ParamDef::int("harmonics", 3, &[1, 5], 1, 20),
            ],
            vec!["bins_replaced"],
            vec!["GEN-010"],
            notch_facts,
            run_spectral_interpolation,
        ),
        simple(
            "filter.savgol",
            "Savitzky–Golay smoothing / derivative",
            Category::Filter,
            "Savitzky & Golay 1964",
            DataKind::Samples,
            DataKind::Samples,
            vec![
                ParamDef::num("window_s", 0.05, &[0.03, 0.1], 0.0001, 100.0),
                ParamDef::int("polyorder", 3, &[2, 4], 0, 10),
                ParamDef::int("derivative", 0, &[], 0, 3),
            ],
            vec![],
            vec![],
            run_savgol,
        ),
    ]
}
