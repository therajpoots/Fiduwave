//! Coupling and connectivity blocks: coherence, phase locking, phase lag index, phase–amplitude
//! coupling, mutual information, transfer entropy, Granger causality, lagged correlation and
//! all-channel connectivity matrices.

use super::charts::Chart;
use super::{matrix_output, scalars_output, simple, simple_with_facts};
use crate::{BlockDef, Category, Matrix, MatrixKind, ParamDef, RunInput, StepOutput, Value};
use fiduwave_dsp::coupling;
use fiduwave_dsp::fir::Window;
use fiduwave_dsp::iir::{FilterKind, butter, sosfiltfilt};
use fiduwave_dsp::spectral::Spectrum;
use fiduwave_signal_model::{Channel, DataKind, Params, ParamsExt, SignalFacts, Unit};
use std::collections::BTreeMap;

fn pair(input: &RunInput, p: &Params) -> Result<(Channel, Channel), String> {
    let a = input.signal()?.clone();
    let b = input.second_signal(p)?;
    if (a.fs - b.fs).abs() > 1e-9 {
        return Err(format!("both signals must share the sampling rate ({} vs {} Hz); resample first", a.fs, b.fs));
    }
    Ok((a, b))
}

fn bandpass(x: &[f64], fs: f64, lo: f64, hi: f64) -> Result<Vec<f64>, String> {
    let hi = hi.min(0.45 * fs);
    if lo <= 0.0 || hi <= lo {
        return Err("band must be 0 < low < high < fs/2".into());
    }
    let sos = butter(2, FilterKind::Bandpass, &[lo, hi], fs).map_err(|e| e.to_string())?;
    sosfiltfilt(&sos, x).map_err(|e| e.to_string())
}

fn run_coherence(input: &RunInput, p: &Params) -> Result<StepOutput, String> {
    let (a, b) = pair(input, p)?;
    let nperseg = ((p.f64_or("segment_s", 2.0) * a.fs) as usize).max(8).min(a.len().min(b.len()));
    let c = fiduwave_dsp::psd::coherence(&a.data, &b.data, a.fs, Window::Hann, nperseg).map_err(|e| e.to_string())?;
    let lo = p.f64_or("low_hz", 0.0);
    let hi = p.f64_or("high_hz", a.fs / 2.0);
    let in_band: Vec<(f64, f64, f64)> =
        c.freqs_hz.iter().zip(c.coherence.iter().zip(&c.phase)).filter(|(f, _)| **f >= lo && **f <= hi).map(|(f, (c, ph))| (*f, *c, *ph)).collect();
    let mean_coh = if in_band.is_empty() { f64::NAN } else { in_band.iter().map(|v| v.1).sum::<f64>() / in_band.len() as f64 };
    let peak = in_band.iter().fold((f64::NAN, 0.0, 0.0), |b, v| if v.1 > b.1 { *v } else { b });
    let spec = Spectrum { freqs_hz: c.freqs_hz.clone(), power: c.coherence.clone(), resolution_hz: a.fs / nperseg as f64, n_segments: c.n_segments };
    let mut facts = input.facts.clone();
    facts.kind = DataKind::Spectrum;
    let mut out = StepOutput::new(Value::Spectrum(spec), facts);
    out.extra = Some(Value::Waveform { t_s: c.freqs_hz.clone(), y: c.phase.clone(), unit: Unit::Radian, name: "cross-spectral phase".into() });
    let mut m = BTreeMap::new();
    m.insert("mean_coherence_in_band".into(), mean_coh);
    m.insert("peak_coherence".into(), peak.1);
    m.insert("peak_coherence_hz".into(), peak.0);
    m.insert("phase_at_peak_rad".into(), peak.2);
    m.insert("delay_at_peak_ms".into(), if peak.0 > 0.0 { peak.2 / (2.0 * std::f64::consts::PI * peak.0) * 1000.0 } else { f64::NAN });
    m.insert("n_segments".into(), c.n_segments as f64);
    out = out.with_scalars("coupling.coherence", "", &m);
    // the phase means something only where the signals share a rhythm
    let sure: Vec<f64> = c.phase.iter().zip(&c.coherence).map(|(phase, c)| if *c >= 0.5 { *phase } else { f64::NAN }).collect();
    let top = if hi < a.fs / 2.0 { hi } else { (4.0 * peak.0).max(4.0 * a.fs / nperseg as f64).min(a.fs / 2.0) };
    Chart::new(&format!("Coherence of {} and {}", a.name, b.name), "frequency (Hz)", "coherence")
        .panel(2, 1, 1)
        .line("", &c.freqs_hz, &c.coherence)
        .x_range(lo, top)
        .y_range(0.0, 1.02)
        .draw(&mut out);
    Chart::new("Phase where the coherence is above 0.5", "frequency (Hz)", "phase (rad)")
        .panel(2, 1, 2)
        .dots("", &c.freqs_hz, &sure)
        .across(0.0, "")
        .x_range(lo, top)
        .y_range(-3.3, 3.3)
        .draw(&mut out);
    Ok(out)
}

fn run_phase_sync(input: &RunInput, p: &Params) -> Result<StepOutput, String> {
    let (a, b) = pair(input, p)?;
    let lo = p.f64_or("low_hz", 8.0);
    let hi = p.f64_or("high_hz", 13.0);
    let fa = bandpass(&a.data, a.fs, lo, hi)?;
    let fb = bandpass(&b.data, b.fs, lo, hi)?;
    let n = fa.len().min(fb.len());
    let mut m = BTreeMap::new();
    m.insert("plv".into(), coupling::phase_locking_value(&fa[..n], &fb[..n]));
    m.insert("pli".into(), coupling::phase_lag_index(&fa[..n], &fb[..n]));
    m.insert("band_ratio".into(), hi / lo);
    // surrogate baseline: PLV between a and b shifted by a quarter of the record
    let shift = n / 4;
    let shifted: Vec<f64> = fb[shift..n].iter().chain(fb[..shift].iter()).copied().collect();
    m.insert("plv_surrogate".into(), coupling::phase_locking_value(&fa[..n], &shifted));
    Ok(scalars_output(input, "coupling.phase_sync", "", &m))
}

fn run_pac(input: &RunInput, p: &Params) -> Result<StepOutput, String> {
    let ch = input.signal()?;
    let other = input.second_signal(p).unwrap_or_else(|_| ch.clone());
    let (plo, phi) = (p.f64_or("phase_low_hz", 4.0), p.f64_or("phase_high_hz", 8.0));
    let (alo, ahi) = (p.f64_or("amp_low_hz", 30.0), p.f64_or("amp_high_hz", 80.0));
    let slow = bandpass(&ch.data, ch.fs, plo, phi)?;
    let fast = bandpass(&other.data, other.fs, alo, ahi)?;
    let n = slow.len().min(fast.len());
    let bins = p.usize_or("bins", 18);
    let (mi, means) = coupling::modulation_index(&slow[..n], &fast[..n], bins).map_err(|e| e.to_string())?;
    let mut m = BTreeMap::new();
    m.insert("modulation_index".into(), mi);
    m.insert("phase_band_centre_hz".into(), 0.5 * (plo + phi));
    m.insert("amplitude_bandwidth_hz".into(), ahi - alo);
    m.insert("amplitude_bandwidth_needed_hz".into(), 2.0 * phi);
    let preferred = means
        .iter()
        .enumerate()
        .max_by(|a, b| a.1.total_cmp(b.1))
        .map(|(i, _)| -std::f64::consts::PI + (i as f64 + 0.5) * 2.0 * std::f64::consts::PI / bins as f64)
        .unwrap_or(f64::NAN);
    m.insert("preferred_phase_rad".into(), preferred);
    let mut out = scalars_output(input, "coupling.pac", "", &m);
    let centres: Vec<f64> = (0..bins).map(|i| -std::f64::consts::PI + (i as f64 + 0.5) * 2.0 * std::f64::consts::PI / bins as f64).collect();
    out.extra = Some(Value::Waveform { t_s: centres, y: means, unit: Unit::Au, name: "mean amplitude per phase bin".into() });
    Ok(out)
}

fn run_information(input: &RunInput, p: &Params) -> Result<StepOutput, String> {
    let (a, b) = pair(input, p)?;
    let bins = p.usize_or("bins", 8);
    let lag = p.usize_or("lag_samples", 1);
    let n = a.len().min(b.len());
    let mut m = BTreeMap::new();
    m.insert("mutual_information_bits".into(), coupling::mutual_information(&a.data[..n], &b.data[..n], bins));
    m.insert("te_a_to_b_bits".into(), coupling::transfer_entropy(&a.data[..n], &b.data[..n], bins, lag));
    m.insert("te_b_to_a_bits".into(), coupling::transfer_entropy(&b.data[..n], &a.data[..n], bins, lag));
    m.insert("net_te_a_to_b_bits".into(), m["te_a_to_b_bits"] - m["te_b_to_a_bits"]);
    Ok(scalars_output(input, "coupling.information", "", &m))
}

fn run_granger(input: &RunInput, p: &Params) -> Result<StepOutput, String> {
    let (a, b) = pair(input, p)?;
    let n = a.len().min(b.len());
    let g = coupling::granger(&a.data[..n], &b.data[..n], p.usize_or("order", 4)).map_err(|e| e.to_string())?;
    let mut m = BTreeMap::new();
    m.insert("f_a_to_b".into(), g.f_x_to_y);
    m.insert("p_a_to_b".into(), g.p_x_to_y);
    m.insert("f_b_to_a".into(), g.f_y_to_x);
    m.insert("p_b_to_a".into(), g.p_y_to_x);
    m.insert("strength_a_to_b".into(), g.strength_x_to_y);
    m.insert("strength_b_to_a".into(), g.strength_y_to_x);
    m.insert("order".into(), g.order as f64);
    Ok(scalars_output(input, "coupling.granger", "", &m))
}

fn run_lagged(input: &RunInput, p: &Params) -> Result<StepOutput, String> {
    let (a, b) = pair(input, p)?;
    let max_lag = ((p.f64_or("max_lag_s", 1.0) * a.fs) as usize).max(1);
    let (lags, r, best) = coupling::lagged_correlation(&a.data, &b.data, max_lag).map_err(|e| e.to_string())?;
    let mut m = BTreeMap::new();
    m.insert("best_lag_s".into(), best as f64 / a.fs);
    m.insert("best_r".into(), r[lags.iter().position(|l| *l == best).unwrap_or(0)]);
    m.insert("zero_lag_r".into(), r[lags.iter().position(|l| *l == 0).unwrap_or(0)]);
    let mut out = scalars_output(input, "coupling.lagged_correlation", "", &m);
    let seconds: Vec<f64> = lags.iter().map(|l| *l as f64 / a.fs).collect();
    Chart::new(&format!("{} against {} at every delay", a.name, b.name), "delay (s)", "correlation")
        .line("", &seconds, &r)
        .across(0.0, "")
        .upright(best as f64 / a.fs, "best")
        .draw(&mut out);
    out.extra = Some(Value::Waveform { t_s: seconds, y: r, unit: Unit::Au, name: "correlation vs lag".into() });
    Ok(out)
}

fn run_connectivity(input: &RunInput, p: &Params) -> Result<StepOutput, String> {
    let chans: Vec<Channel> = match input.value {
        Value::Multi(v) if v.len() >= 2 => v.clone(),
        Value::Signal(c) => {
            input.recording.channels.iter().filter(|x| x.signal_type == c.signal_type && (x.fs - c.fs).abs() < 1e-9).cloned().collect()
        }
        other => return Err(format!("needs several channels, got {}", other.summary())),
    };
    if chans.len() < 2 {
        return Err("needs at least two channels of the same type".into());
    }
    let measure = p.str_or("measure", "correlation");
    let lo = p.f64_or("low_hz", 8.0);
    let hi = p.f64_or("high_hz", 13.0);
    let fs = chans[0].fs;
    let n = chans.iter().map(|c| c.len()).min().unwrap_or(0);
    let prepared: Vec<Vec<f64>> = if measure == "correlation" {
        chans.iter().map(|c| c.data[..n].to_vec()).collect()
    } else {
        chans.iter().map(|c| bandpass(&c.data[..n], fs, lo, hi)).collect::<Result<Vec<_>, _>>()?
    };
    let k = chans.len();
    let phases: Vec<coupling::Turning> =
        if matches!(measure, "plv" | "pli") { prepared.iter().map(|x| coupling::Turning::new(x)).collect() } else { Vec::new() };
    let mut m = Matrix { kind: MatrixKind::Connectivity, rows: k, cols: k, data: vec![0.0; k * k], ..Default::default() };
    for i in 0..k {
        for j in i..k {
            let v = if i == j {
                1.0
            } else {
                match measure {
                    "plv" => phases[i].locking(&phases[j]),
                    "pli" => phases[i].lag_index(&phases[j]),
                    "coherence" => {
                        let c = fiduwave_dsp::psd::coherence(&prepared[i], &prepared[j], fs, Window::Hann, ((2.0 * fs) as usize).max(8).min(n))
                            .map_err(|e| e.to_string())?;
                        let vals: Vec<f64> = c.freqs_hz.iter().zip(&c.coherence).filter(|(f, _)| **f >= lo && **f <= hi).map(|(_, v)| *v).collect();
                        if vals.is_empty() { f64::NAN } else { vals.iter().sum::<f64>() / vals.len() as f64 }
                    }
                    "mutual_information" => coupling::mutual_information(&prepared[i], &prepared[j], 8),
                    _ => fiduwave_dsp::stats::pearson(&prepared[i], &prepared[j]).r,
                }
            };
            m.data[i * k + j] = v;
            m.data[j * k + i] = v;
        }
    }
    m.row_labels = chans.iter().map(|c| c.name.clone()).collect();
    m.col_labels = m.row_labels.clone();
    m.value_label = measure.into();
    let off: Vec<f64> =
        (0..k).flat_map(|i| (0..k).filter(move |j| *j != i).map(move |j| (i, j))).map(|(i, j)| m.data[i * k + j]).filter(|v| v.is_finite()).collect();
    let mut out = matrix_output(input, m);
    let mut s = BTreeMap::new();
    s.insert("mean_connectivity".into(), fiduwave_dsp::stats::mean(&off));
    s.insert("max_connectivity".into(), fiduwave_dsp::stats::max(&off));
    s.insert("n_channels".into(), k as f64);
    out = out.with_scalars("coupling.connectivity", "", &s);
    Ok(out)
}

fn matrix_facts(f: &SignalFacts, _p: &Params) -> SignalFacts {
    let mut g = f.clone();
    g.kind = DataKind::Matrix;
    g
}

fn spectrum_facts(f: &SignalFacts, _p: &Params) -> SignalFacts {
    let mut g = f.clone();
    g.kind = DataKind::Spectrum;
    g
}

pub fn blocks() -> Vec<BlockDef> {
    let two = || vec![ParamDef::step_ref("second_input"), ParamDef::channel_ref("other_channel")];
    vec![
        simple_with_facts(
            "coupling.coherence",
            "Coherence",
            Category::Coupling,
            "Welch 1967; Carter 1987",
            DataKind::Samples,
            DataKind::Spectrum,
            [
                two(),
                vec![
                    ParamDef::num("segment_s", 2.0, &[1.0, 4.0], 0.01, 1e4),
                    ParamDef::num("low_hz", 0.0, &[], 0.0, 1e6),
                    ParamDef::num("high_hz", 100.0, &[], 0.0, 1e6),
                ],
            ]
            .concat(),
            vec!["mean_coherence_in_band", "peak_coherence", "peak_coherence_hz", "phase_at_peak_rad", "delay_at_peak_ms", "n_segments"],
            vec!["EEG-004"],
            spectrum_facts,
            run_coherence,
        ),
        simple(
            "coupling.phase_sync",
            "Phase locking (PLV / PLI)",
            Category::Coupling,
            "Lachaux et al. 1999; Stam et al. 2007",
            DataKind::Samples,
            DataKind::Scalars,
            [two(), vec![ParamDef::num("low_hz", 8.0, &[], 0.001, 1e6), ParamDef::num("high_hz", 13.0, &[], 0.001, 1e6)]].concat(),
            vec!["plv", "pli", "band_ratio", "plv_surrogate"],
            vec!["GEN-009", "EEG-004"],
            run_phase_sync,
        ),
        simple(
            "coupling.pac",
            "Phase–amplitude coupling",
            Category::Coupling,
            "Tort et al. 2010 (modulation index)",
            DataKind::Samples,
            DataKind::Scalars,
            [
                two(),
                vec![
                    ParamDef::num("phase_low_hz", 4.0, &[], 0.001, 1e5),
                    ParamDef::num("phase_high_hz", 8.0, &[], 0.001, 1e5),
                    ParamDef::num("amp_low_hz", 30.0, &[], 0.001, 1e6),
                    ParamDef::num("amp_high_hz", 80.0, &[], 0.001, 1e6),
                    ParamDef::int("bins", 18, &[], 4, 72),
                ],
            ]
            .concat(),
            vec!["modulation_index", "phase_band_centre_hz", "amplitude_bandwidth_hz", "amplitude_bandwidth_needed_hz", "preferred_phase_rad"],
            vec!["EEG-005"],
            run_pac,
        ),
        simple(
            "coupling.information",
            "Mutual information & transfer entropy",
            Category::Coupling,
            "Shannon 1948; Schreiber 2000",
            DataKind::Samples,
            DataKind::Scalars,
            [two(), vec![ParamDef::int("bins", 8, &[6, 12], 2, 64), ParamDef::int("lag_samples", 1, &[], 1, 10000)]].concat(),
            vec!["mutual_information_bits", "te_a_to_b_bits", "te_b_to_a_bits", "net_te_a_to_b_bits"],
            vec![],
            run_information,
        ),
        simple(
            "coupling.granger",
            "Granger causality",
            Category::Coupling,
            "Granger 1969; Geweke 1982",
            DataKind::Samples,
            DataKind::Scalars,
            [two(), vec![ParamDef::int("order", 4, &[2, 8], 1, 50)]].concat(),
            vec!["f_a_to_b", "p_a_to_b", "f_b_to_a", "p_b_to_a", "strength_a_to_b", "strength_b_to_a", "order"],
            vec!["GEN-012"],
            run_granger,
        ),
        simple(
            "coupling.lagged_correlation",
            "Lagged correlation",
            Category::Coupling,
            "none",
            DataKind::Samples,
            DataKind::Scalars,
            [two(), vec![ParamDef::num("max_lag_s", 1.0, &[], 0.001, 1e4)]].concat(),
            vec!["best_lag_s", "best_r", "zero_lag_r"],
            vec![],
            run_lagged,
        ),
        simple_with_facts(
            "coupling.connectivity",
            "Connectivity matrix (all channels)",
            Category::Coupling,
            "none",
            DataKind::Any,
            DataKind::Matrix,
            vec![
                ParamDef::choice("measure", "correlation", &["plv", "coherence"], &["correlation", "coherence", "plv", "pli", "mutual_information"]),
                ParamDef::num("low_hz", 8.0, &[], 0.001, 1e6),
                ParamDef::num("high_hz", 13.0, &[], 0.001, 1e6),
            ],
            vec!["mean_connectivity", "max_connectivity", "n_channels"],
            vec!["EEG-004"],
            matrix_facts,
            run_connectivity,
        ),
    ]
}
