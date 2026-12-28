//! Decomposition blocks: PCA, ICA, EMD/EEMD, VMD, NMF and component removal/reconstruction.

use super::{matrix_output, multi_output, simple_with_facts};
use crate::{BlockDef, Category, Matrix, MatrixKind, ParamDef, RunInput, Scalar, StepOutput, Value};
use fiduwave_dsp::decomp;
use fiduwave_dsp::linalg::{self, Mat};
use fiduwave_signal_model::{Channel, DataKind, Params, ParamsExt, SignalFacts, Unit};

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

/// Channels from a multi-channel input, or all recording channels of the input's type.
fn channel_set(input: &RunInput) -> Result<Vec<Channel>, String> {
    match input.value {
        Value::Multi(v) if v.len() >= 2 => Ok(v.clone()),
        Value::Signal(c) => {
            let same: Vec<Channel> =
                input.recording.channels.iter().filter(|x| x.signal_type == c.signal_type && (x.fs - c.fs).abs() < 1e-9).cloned().collect();
            if same.len() >= 2 {
                Ok(same)
            } else {
                Err("needs at least two channels: connect an 'All channels' block or a multi-channel output".into())
            }
        }
        other => Err(format!("needs channels, got {}", other.summary())),
    }
}

fn run_pca(input: &RunInput, p: &Params) -> Result<StepOutput, String> {
    let chans = channel_set(input)?;
    let data: Vec<Vec<f64>> = chans.iter().map(|c| c.data.clone()).collect();
    let k = p.usize_or("n_components", chans.len()).max(1).min(chans.len());
    let r = linalg::pca(&data, k).map_err(|e| e.to_string())?;
    let fs = chans[0].fs;
    let unit = super::common_unit(&chans);
    let out_ch: Vec<Channel> = r
        .scores
        .iter()
        .enumerate()
        .map(|(i, s)| Channel::new(format!("PC{} ({:.1}%)", i + 1, 100.0 * r.explained_ratio[i]), chans[0].signal_type, unit, fs, s.clone()))
        .collect();
    let mut out = multi_output(input, out_ch);
    for (i, e) in r.explained_ratio.iter().enumerate().take(k) {
        out.scalars.insert(format!("explained_pc{}", i + 1), Scalar::new(100.0 * e, "%", "decomp.pca.out.explained"));
    }
    let mut m = Matrix::from_rows(MatrixKind::Connectivity, (0..chans.len()).map(|i| (0..k).map(|c| r.components.get(i, c)).collect()).collect());
    m.row_labels = chans.iter().map(|c| c.name.clone()).collect();
    m.col_labels = (1..=k).map(|c| format!("PC{c}")).collect();
    m.value_label = "loading".into();
    out.extra = Some(Value::Matrix(m));
    Ok(out)
}

fn run_ica(input: &RunInput, p: &Params) -> Result<StepOutput, String> {
    let chans = channel_set(input)?;
    let data: Vec<Vec<f64>> = chans.iter().map(|c| c.data.clone()).collect();
    let k = p.usize_or("n_components", chans.len()).max(1).min(chans.len());
    let ica = linalg::fastica(&data, k, p.usize_or("max_iter", 400), 1e-4, p.usize_or("seed", 1) as u64).map_err(|e| e.to_string())?;
    let fs = chans[0].fs;
    let flags = fiduwave_biosignal::eeg::flag_artifact_components(&ica.sources, fs);
    let out_ch: Vec<Channel> = ica
        .sources
        .iter()
        .enumerate()
        .map(|(i, s)| {
            Channel::new(format!("IC{}{}", i + 1, if flags[i].0 { " [artifact?]" } else { "" }), chans[0].signal_type, Unit::Au, fs, s.clone())
        })
        .collect();
    let mut out = multi_output(input, out_ch);
    out.scalars.insert("converged".into(), Scalar::new(if ica.converged { 1.0 } else { 0.0 }, "", "decomp.ica.out.converged"));
    out.scalars.insert("iterations".into(), Scalar::new(ica.n_iter as f64, "", "decomp.ica.out.iterations"));
    out.scalars
        .insert("flagged_components".into(), Scalar::new(flags.iter().filter(|f| f.0).count() as f64, "", "decomp.ica.out.flagged_components"));
    out.scalars.insert(
        "samples_per_channel_squared".into(),
        Scalar::new(data[0].len() as f64 / (chans.len() * chans.len()) as f64, "", "decomp.ica.out.samples_per_channel_squared"),
    );
    let mut m = Matrix::from_rows(MatrixKind::Connectivity, (0..chans.len()).map(|i| (0..k).map(|c| ica.mixing.get(i, c)).collect()).collect());
    m.row_labels = chans.iter().map(|c| c.name.clone()).collect();
    m.col_labels = (1..=k).map(|c| format!("IC{c}")).collect();
    m.value_label = "mixing weight".into();
    out.extra = Some(Value::Matrix(m));
    let text = flags.iter().enumerate().map(|(i, f)| format!("IC{}: {} (kurtosis {:.1})", i + 1, f.1, f.2)).collect::<Vec<_>>().join("\n");
    Ok(out.with_text(text))
}

fn run_ica_clean(input: &RunInput, p: &Params) -> Result<StepOutput, String> {
    let chans = channel_set(input)?;
    let data: Vec<Vec<f64>> = chans.iter().map(|c| c.data.clone()).collect();
    let k = chans.len();
    let ica = linalg::fastica(&data, k, p.usize_or("max_iter", 400), 1e-4, p.usize_or("seed", 1) as u64).map_err(|e| e.to_string())?;
    let fs = chans[0].fs;
    let mut remove: Vec<bool> =
        fiduwave_biosignal::eeg::flag_artifact_components(&ica.sources, fs).iter().map(|f| f.0 && p.bool_or("auto_flag", true)).collect();
    for idx in super::number_list(p, "remove_components") {
        let i = idx as usize;
        if i >= 1 && i <= k {
            remove[i - 1] = true;
        }
    }
    let n = data[0].len();
    let means: Vec<f64> = data.iter().map(|c| fiduwave_dsp::stats::mean(c)).collect();
    let cleaned: Vec<Channel> = (0..k)
        .map(|ch| {
            let v: Vec<f64> =
                (0..n).map(|t| means[ch] + (0..k).filter(|c| !remove[*c]).map(|c| ica.mixing.get(ch, c) * ica.sources[c][t]).sum::<f64>()).collect();
            let mut c = chans[ch].clone();
            c.data = v;
            c
        })
        .collect();
    let mut out = multi_output(input, cleaned);
    out.scalars.insert(
        "removed_components".into(),
        Scalar::new(remove.iter().filter(|r| **r).count() as f64, "", "decomp.ica_clean.out.removed_components"),
    );
    Ok(out.with_text(format!(
        "removed: {}",
        remove.iter().enumerate().filter(|(_, r)| **r).map(|(i, _)| format!("IC{}", i + 1)).collect::<Vec<_>>().join(", ")
    )))
}

fn imfs_to_channels(ch: &Channel, e: &decomp::Emd) -> Vec<Channel> {
    let mut out: Vec<Channel> =
        e.imfs.iter().enumerate().map(|(i, imf)| Channel::new(format!("IMF{}", i + 1), ch.signal_type, ch.unit, ch.fs, imf.clone())).collect();
    out.push(Channel::new("residual".to_string(), ch.signal_type, ch.unit, ch.fs, e.residual.clone()));
    out
}

fn run_emd(input: &RunInput, p: &Params) -> Result<StepOutput, String> {
    let ch = input.signal()?;
    let e = decomp::emd(&ch.data, p.usize_or("max_imfs", 8), p.usize_or("max_sift", 50), p.f64_or("sd_threshold", 0.2)).map_err(|e| e.to_string())?;
    let mut out = multi_output(input, imfs_to_channels(ch, &e));
    out.scalars.insert("n_imfs".into(), Scalar::new(e.imfs.len() as f64, "", "decomp.emd.out.n_imfs"));
    for (i, imf) in e.imfs.iter().enumerate().take(12) {
        let (_, f) = fiduwave_dsp::transforms::instantaneous_phase_frequency(imf, ch.fs);
        let valid: Vec<f64> = f.iter().copied().filter(|v| v.is_finite() && *v > 0.0).collect();
        out.scalars.insert(format!("imf{}_median_hz", i + 1), Scalar::new(fiduwave_dsp::stats::median(&valid), "Hz", "decomp.emd.out.imf_median_hz"));
    }
    Ok(out)
}

fn run_eemd(input: &RunInput, p: &Params) -> Result<StepOutput, String> {
    let ch = input.signal()?;
    let e =
        decomp::eemd(&ch.data, p.f64_or("noise_fraction", 0.2), p.usize_or("ensemble", 20), p.usize_or("max_imfs", 8), p.usize_or("seed", 1) as u64)
            .map_err(|e| e.to_string())?;
    let mut out = multi_output(input, imfs_to_channels(ch, &e));
    out.scalars.insert("n_imfs".into(), Scalar::new(e.imfs.len() as f64, "", "decomp.eemd.out.n_imfs"));
    Ok(out)
}

fn run_vmd(input: &RunInput, p: &Params) -> Result<StepOutput, String> {
    let ch = input.signal()?;
    let k = p.usize_or("n_modes", 4).clamp(1, 32);
    let v = decomp::vmd(
        &ch.data,
        ch.fs,
        k,
        p.f64_or("alpha", 2000.0),
        p.f64_or("tau", 0.0),
        p.bool_or("dc_mode", false),
        1e-7,
        p.usize_or("max_iter", 500),
    )
    .map_err(|e| e.to_string())?;
    let chans: Vec<Channel> = v
        .modes
        .iter()
        .enumerate()
        .map(|(i, m)| Channel::new(format!("mode{} ({:.2} Hz)", i + 1, v.centre_hz[i]), ch.signal_type, ch.unit, ch.fs, m.clone()))
        .collect();
    let mut out = multi_output(input, chans);
    for (i, f) in v.centre_hz.iter().enumerate() {
        out.scalars.insert(format!("mode{}_centre_hz", i + 1), Scalar::new(*f, "Hz", "decomp.vmd.out.mode_centre_hz"));
    }
    out.scalars.insert("iterations".into(), Scalar::new(v.n_iter as f64, "", "decomp.vmd.out.iterations"));
    Ok(out)
}

fn run_nmf(input: &RunInput, p: &Params) -> Result<StepOutput, String> {
    let m = match input.value {
        Value::Matrix(m) => Mat { rows: m.rows, cols: m.cols, data: m.data.clone() },
        Value::Multi(v) => Mat::from_rows(&v.iter().map(|c| c.data.clone()).collect::<Vec<_>>()),
        other => return Err(format!("NMF needs a matrix (spectrogram) or channels, got {}", other.summary())),
    };
    let k = p.usize_or("n_components", 3).max(1);
    let r = decomp::nmf(&m, k, p.usize_or("max_iter", 500), 1e-8, p.usize_or("seed", 1) as u64).map_err(|e| e.to_string())?;
    let mut basis = Matrix::from_rows(MatrixKind::Features, (0..r.basis.rows).map(|i| r.basis.row(i).to_vec()).collect());
    basis.value_label = "basis weight".into();
    basis.col_labels = (1..=k).map(|c| format!("component {c}")).collect();
    if let Value::Matrix(src) = input.value {
        basis.y = src.y.clone();
        basis.y_label = src.y_label.clone();
    }
    let mut out = matrix_output(input, basis);
    let mut act = Matrix::from_rows(MatrixKind::Features, (0..k).map(|i| r.activations.row(i).to_vec()).collect());
    act.row_labels = (1..=k).map(|c| format!("component {c}")).collect();
    if let Value::Matrix(src) = input.value {
        act.x = src.x.clone();
        act.x_label = src.x_label.clone();
    }
    act.value_label = "activation".into();
    out.extra = Some(Value::Matrix(act));
    out.scalars.insert("relative_error".into(), Scalar::new(r.error, "", "decomp.nmf.out.relative_error"));
    out.scalars.insert("iterations".into(), Scalar::new(r.n_iter as f64, "", "decomp.nmf.out.iterations"));
    Ok(out)
}

pub fn blocks() -> Vec<BlockDef> {
    vec![
        simple_with_facts(
            "decomp.pca",
            "PCA",
            Category::Decomposition,
            "Pearson 1901; Jolliffe 2002",
            DataKind::Any,
            DataKind::Multi,
            vec![ParamDef::int("n_components", 4, &[], 1, 512)],
            vec!["explained"],
            vec![],
            multi_facts,
            run_pca,
        ),
        simple_with_facts(
            "decomp.ica",
            "ICA (FastICA)",
            Category::Decomposition,
            "Hyvärinen & Oja 2000",
            DataKind::Any,
            DataKind::Multi,
            vec![
                ParamDef::int("n_components", 8, &[], 1, 512),
                ParamDef::int("max_iter", 400, &[], 10, 10000).advanced(),
                ParamDef::int("seed", 1, &[], 0, 1_000_000).advanced(),
            ],
            vec!["converged", "iterations", "flagged_components", "samples_per_channel_squared"],
            vec!["EEG-001"],
            multi_facts,
            run_ica,
        ),
        simple_with_facts(
            "decomp.ica_clean",
            "ICA artifact removal",
            Category::Decomposition,
            "Jung et al. 2000",
            DataKind::Any,
            DataKind::Multi,
            vec![
                ParamDef::boolean("auto_flag", true, &[]),
                ParamDef::text("remove_components", ""),
                ParamDef::int("max_iter", 400, &[], 10, 10000).advanced(),
                ParamDef::int("seed", 1, &[], 0, 1_000_000).advanced(),
            ],
            vec!["removed_components"],
            vec!["EEG-001"],
            multi_facts,
            run_ica_clean,
        ),
        simple_with_facts(
            "decomp.emd",
            "Empirical mode decomposition",
            Category::Decomposition,
            "Huang et al. 1998",
            DataKind::Samples,
            DataKind::Multi,
            vec![
                ParamDef::int("max_imfs", 8, &[], 1, 30),
                ParamDef::int("max_sift", 50, &[], 1, 1000).advanced(),
                ParamDef::num("sd_threshold", 0.2, &[0.3], 0.001, 10.0).advanced(),
            ],
            vec!["n_imfs", "imf_median_hz"],
            vec![],
            multi_facts,
            run_emd,
        ),
        simple_with_facts(
            "decomp.eemd",
            "Ensemble EMD",
            Category::Decomposition,
            "Wu & Huang 2009",
            DataKind::Samples,
            DataKind::Multi,
            vec![
                ParamDef::num("noise_fraction", 0.2, &[0.1, 0.3], 0.001, 2.0),
                ParamDef::int("ensemble", 20, &[], 1, 500),
                ParamDef::int("max_imfs", 8, &[], 1, 30),
                ParamDef::int("seed", 1, &[], 0, 1_000_000).advanced(),
            ],
            vec!["n_imfs"],
            vec![],
            multi_facts,
            run_eemd,
        ),
        simple_with_facts(
            "decomp.vmd",
            "Variational mode decomposition",
            Category::Decomposition,
            "Dragomiretskiy & Zosso 2014",
            DataKind::Samples,
            DataKind::Multi,
            vec![
                ParamDef::int("n_modes", 4, &[3, 6], 1, 32),
                ParamDef::num("alpha", 2000.0, &[1000.0, 4000.0], 1.0, 1e7),
                ParamDef::num("tau", 0.0, &[], 0.0, 10.0).advanced(),
                ParamDef::boolean("dc_mode", false, &[]).advanced(),
                ParamDef::int("max_iter", 500, &[], 10, 10000).advanced(),
            ],
            vec!["mode_centre_hz", "iterations"],
            vec![],
            multi_facts,
            run_vmd,
        ),
        simple_with_facts(
            "decomp.nmf",
            "Non-negative matrix factorisation",
            Category::Decomposition,
            "Lee & Seung 1999",
            DataKind::Any,
            DataKind::Matrix,
            vec![
                ParamDef::int("n_components", 3, &[2, 4], 1, 64),
                ParamDef::int("max_iter", 500, &[], 10, 10000).advanced(),
                ParamDef::int("seed", 1, &[], 0, 1_000_000).advanced(),
            ],
            vec!["relative_error", "iterations"],
            vec![],
            matrix_facts,
            run_nmf,
        ),
    ]
}
