//! fMRI / MRI pack: BOLD preprocessing, motion metrics and scrubbing, ALFF, GLM, seed
//! connectivity, relaxometry fits, MRI slice viewer and k-space reconstruction (source blocks
//! that read a file path).

use super::{derived_signal, event_times, matrix_output, number_list, scalars_output, simple, simple_with_facts};
use crate::{BlockDef, Category, Matrix, MatrixKind, ParamDef, RunInput, Scalar, StepOutput, Value};
use fiduwave_biosignal::fmri;
use fiduwave_dsp::Complex64;
use fiduwave_signal_model::{Channel, DataKind, Event, EventSource, Params, ParamsExt, SignalFacts, Unit};
use std::collections::BTreeMap;

fn tr_of(ch: &Channel, p: &Params) -> f64 {
    let tr = p.f64_or("tr_s", 0.0);
    if tr > 0.0 { tr } else { 1.0 / ch.fs }
}

fn run_preprocess(input: &RunInput, p: &Params) -> Result<StepOutput, String> {
    let ch = input.signal()?;
    let tr = tr_of(ch, p);
    let band = if p.bool_or("bandpass", true) { Some((p.f64_or("low_hz", 0.01), p.f64_or("high_hz", 0.1))) } else { None };
    let mut nuis: Vec<Vec<f64>> = Vec::new();
    if p.bool_or("global_signal_regression", false) {
        if let Some(g) = input.recording.channel("global_mean") {
            nuis.push(g.data.clone());
        }
    }
    for name in p.str_or("nuisance_channels", "").split(',').map(|s| s.trim()).filter(|s| !s.is_empty()) {
        if let Some(c) = input.recording.channel(name) {
            nuis.push(c.data.clone());
        }
    }
    let refs: Vec<&[f64]> = nuis.iter().map(|v| v.as_slice()).collect();
    let y = fmri::preprocess(&ch.data, tr, band, &refs).map_err(|e| e.to_string())?;
    let mut out = derived_signal(input, y, "")?;
    out.facts.band = band;
    out.scalars.insert("nuisance_regressors".into(), Scalar::new(nuis.len() as f64, "", "fmri.preprocess.out.nuisance_regressors"));
    Ok(out)
}

fn run_motion(input: &RunInput, p: &Params) -> Result<StepOutput, String> {
    let names: Vec<&str> = p.str_or("motion_channels", "").split(',').map(|s| s.trim()).filter(|s| !s.is_empty()).collect();
    let params: Vec<Vec<f64>> = if names.len() >= 6 {
        names.iter().filter_map(|n| input.recording.channel(n).map(|c| c.data.clone())).collect()
    } else {
        input
            .recording
            .channels
            .iter()
            .filter(|c| {
                let l = c.name.to_ascii_lowercase();
                l.starts_with("trans") || l.starts_with("rot") || l.starts_with("motion")
            })
            .map(|c| c.data.clone())
            .collect()
    };
    // DVARS is defined over the whole brain: one region stands for all regions of the recording
    let bold: Vec<Vec<f64>> = match input.value {
        Value::Multi(v) => v.iter().map(|c| c.data.clone()).collect(),
        Value::Signal(c) => {
            let regions: Vec<Vec<f64>> =
                input.recording.channels.iter().filter(|x| x.signal_type == c.signal_type && x.len() == c.len()).map(|x| x.data.clone()).collect();
            if regions.len() >= 2 { regions } else { vec![c.data.clone()] }
        }
        _ => Vec::new(),
    };
    let dv = fmri::dvars(&bold);
    let fs = input.facts.fs.max(1e-9);
    let mut chans = vec![Channel::new("DVARS".to_string(), fiduwave_signal_model::SignalType::Bold, Unit::Au, fs, dv.clone())];
    let mut m = BTreeMap::new();
    m.insert("dvars_mean".into(), fiduwave_dsp::stats::mean(&dv));
    if params.len() >= 6 {
        let fd = fmri::framewise_displacement(&params);
        let mask = fmri::scrub_mask(&fd, p.f64_or("fd_threshold_mm", 0.5), true);
        m.insert("fd_mean_mm".into(), fiduwave_dsp::stats::mean(&fd));
        m.insert("fd_max_mm".into(), fiduwave_dsp::stats::max(&fd));
        m.insert("volumes_to_scrub".into(), mask.iter().filter(|b| **b).count() as f64);
        m.insert("scrub_pct".into(), 100.0 * mask.iter().filter(|b| **b).count() as f64 / mask.len().max(1) as f64);
        chans.push(Channel::new("framewise displacement (mm)".to_string(), fiduwave_signal_model::SignalType::Bold, Unit::Millimetre, fs, fd));
    } else {
        m.insert("fd_mean_mm".into(), f64::NAN);
        m.insert("volumes_to_scrub".into(), f64::NAN);
    }
    let mut out = super::multi_output(input, chans);
    out = out.with_scalars("fmri.motion", "", &m);
    Ok(out)
}

fn run_alff(input: &RunInput, p: &Params) -> Result<StepOutput, String> {
    let ch = input.signal()?;
    let (a, f) = fmri::alff(&ch.data, tr_of(ch, p), p.f64_or("low_hz", 0.01), p.f64_or("high_hz", 0.08)).map_err(|e| e.to_string())?;
    let mut m = BTreeMap::new();
    m.insert("alff".into(), a);
    m.insert("falff".into(), f);
    Ok(scalars_output(input, "fmri.alff", "", &m))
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
    let (m, r2) = fmri::glm(&ch.data, tr_of(ch, p), &conditions, p.f64_or("duration_s", 10.0)).map_err(|e| e.to_string())?;
    Ok(super::fnirs::glm_output(input, "fmri.glm", &m, r2))
}

fn run_seed(input: &RunInput, _p: &Params) -> Result<StepOutput, String> {
    let seed = input.signal()?;
    let regions: Vec<&Channel> = input.recording.channels.iter().filter(|c| c.signal_type == seed.signal_type && c.name != seed.name).collect();
    if regions.is_empty() {
        return Err("no other region channels in the recording".into());
    }
    let data: Vec<Vec<f64>> = regions.iter().map(|c| c.data.clone()).collect();
    let r = fmri::seed_correlation(&seed.data, &data);
    let mut m = Matrix::from_rows(MatrixKind::Features, vec![r.iter().map(|v| v.0).collect(), r.iter().map(|v| v.1).collect()]);
    m.row_labels = vec!["r".into(), "Fisher z".into()];
    m.col_labels = regions.iter().map(|c| c.name.clone()).collect();
    m.value_label = "seed correlation".into();
    let mut out = matrix_output(input, m);
    let rs: Vec<f64> = r.iter().map(|v| v.0).collect();
    out.scalars.insert("mean_r".into(), Scalar::new(fiduwave_dsp::stats::mean(&rs), "", "fmri.seed_connectivity.out.mean_r"));
    out.scalars.insert("max_r".into(), Scalar::new(fiduwave_dsp::stats::max(&rs), "", "fmri.seed_connectivity.out.max_r"));
    out.scalars.insert("n_regions".into(), Scalar::new(regions.len() as f64, "", "fmri.seed_connectivity.out.n_regions"));
    Ok(out)
}

fn run_scrub(input: &RunInput, p: &Params) -> Result<StepOutput, String> {
    let ch = input.signal()?;
    let fd_name = p.str_or("fd_channel", "framewise displacement (mm)");
    let fd: Vec<f64> = match input.second {
        Some(Value::Signal(c)) => c.data.clone(),
        Some(Value::Multi(v)) => v.iter().find(|c| c.name.contains("displacement")).map(|c| c.data.clone()).unwrap_or_default(),
        _ => input.recording.channel(fd_name).map(|c| c.data.clone()).unwrap_or_default(),
    };
    if fd.is_empty() {
        return Err("no framewise-displacement series: connect the motion block as the second input".into());
    }
    let mask = fmri::scrub_mask(&fd, p.f64_or("fd_threshold_mm", 0.5), true);
    let mut data = ch.data.clone();
    for (i, bad) in mask.iter().enumerate() {
        if *bad && i < data.len() {
            data[i] = f64::NAN;
        }
    }
    let events: Vec<Event> = mask
        .iter()
        .enumerate()
        .filter(|(_, b)| **b)
        .map(|(i, _)| Event {
            time_s: ch.time_of(i),
            label: "scrubbed volume".into(),
            duration_s: Some(1.0 / ch.fs),
            channel: None,
            source: EventSource::Detector("fmri.scrub".into()),
        })
        .collect();
    let n_bad = mask.iter().filter(|b| **b).count();
    let mut out = derived_signal(input, data, "")?.with_events(events);
    out.scalars.insert("scrubbed_volumes".into(), Scalar::new(n_bad as f64, "", "fmri.scrub.out.scrubbed_volumes"));
    out.dynamic.kept_pct = Some(100.0 * (1.0 - n_bad as f64 / mask.len().max(1) as f64));
    Ok(out)
}

fn run_relaxometry(input: &RunInput, p: &Params) -> Result<StepOutput, String> {
    let x = number_list(p, "times_ms");
    // typed values win; without them the input gives one value per time
    let typed = number_list(p, "signal_values");
    let y: Vec<f64> = match input.value {
        _ if !typed.is_empty() => typed,
        Value::Signal(c) => c.data.clone(),
        Value::Scalars(m) => m.values().map(|s| s.value).collect(),
        _ => Vec::new(),
    };
    if x.len() < 3 || x.len() != y.len() {
        return Err("give the echo/inversion times (ms) and the same number of signal values".into());
    }
    let (s0, t, r2) = if p.str_or("model", "t2star") == "t1" { fmri::t1_fit(&x, &y) } else { fmri::t2star_fit(&x, &y) }.map_err(|e| e.to_string())?;
    let mut m = BTreeMap::new();
    m.insert("s0".into(), s0);
    m.insert("relaxation_time_ms".into(), t);
    m.insert("r_squared".into(), r2);
    Ok(scalars_output(input, "mri.relaxometry", "", &m))
}

fn run_slice(input: &RunInput, p: &Params) -> Result<StepOutput, String> {
    let path = p.str_or("path", "");
    let img = if path.is_empty() {
        input.recording.images.get(p.usize_or("preview_index", 0)).cloned().ok_or("no image previews in the recording; give a NIfTI path")?
    } else {
        let z = p.usize_or("slice_z", 0);
        fiduwave_io::nifti::read_slice(std::path::Path::new(path), if z == 0 { None } else { Some(z) }, p.usize_or("volume_t", 0))
            .map_err(|e| e.to_string())?
    };
    let m = Matrix {
        kind: MatrixKind::Image,
        rows: img.rows,
        cols: img.cols,
        data: img.data.clone(),
        x_label: "x (voxel)".into(),
        y_label: "y (voxel)".into(),
        value_label: "intensity".into(),
        ..Default::default()
    };
    let mut out = matrix_output(input, m);
    out.scalars.insert("rows".into(), Scalar::new(img.rows as f64, "", "mri.slice.out.rows"));
    out.scalars.insert("cols".into(), Scalar::new(img.cols as f64, "", "mri.slice.out.cols"));
    out.scalars.insert("mean_intensity".into(), Scalar::new(fiduwave_dsp::stats::mean(&img.data), "", "mri.slice.out.mean_intensity"));
    Ok(out.with_text(img.name))
}

fn run_kspace(input: &RunInput, p: &Params) -> Result<StepOutput, String> {
    let path = p.str_or("path", "");
    let (rows, cols, k): (usize, usize, Vec<Complex64>) = if !path.is_empty() {
        let bytes = std::fs::read(path).map_err(|e| e.to_string())?;
        let (header, data) = fiduwave_io::npy::read_array(&bytes).map_err(|e| e.to_string())?;
        if header.shape.len() != 2 {
            return Err("k-space file must be a 2-D array (rows × cols); complex64/complex128 or real".into());
        }
        let (r, c) = (header.shape[0], header.shape[1]);
        let k = if header.complex() {
            data.chunks_exact(2).map(|p| Complex64::new(p[0], p[1])).collect()
        } else {
            data.iter().map(|v| Complex64::new(*v, 0.0)).collect()
        };
        (r, c, k)
    } else {
        // simulate: take the input matrix (image) to k-space and back, or build a phantom
        let img = match input.value {
            Value::Matrix(m) => (m.rows, m.cols, m.data.clone()),
            _ => {
                let n = 64;
                let data: Vec<f64> = (0..n * n)
                    .map(|i| {
                        let (r, c) = ((i / n) as f64 - 32.0, (i % n) as f64 - 32.0);
                        if r * r / 400.0 + c * c / 225.0 < 1.0 { 1.0 + if (r + 5.0).powi(2) + c * c < 25.0 { 0.5 } else { 0.0 } } else { 0.0 }
                    })
                    .collect();
                (n, n, data)
            }
        };
        let k = fmri::image_to_kspace(&img.2, img.0, img.1).map_err(|e| e.to_string())?;
        (img.0, img.1, k)
    };
    let mut k = k;
    // optional undersampling: keep only the central fraction of rows
    let frac = p.f64_or("keep_fraction", 1.0).clamp(0.05, 1.0);
    if frac < 1.0 {
        let keep = ((rows as f64 * frac) as usize).max(2);
        let start = (rows - keep) / 2;
        for r in 0..rows {
            if r < start || r >= start + keep {
                for c in 0..cols {
                    k[r * cols + c] = Complex64::new(0.0, 0.0);
                }
            }
        }
    }
    let img = fmri::kspace_to_image(&k, rows, cols).map_err(|e| e.to_string())?;
    let m = Matrix {
        kind: MatrixKind::Image,
        rows,
        cols,
        data: img.clone(),
        x_label: "x".into(),
        y_label: "y".into(),
        value_label: "magnitude".into(),
        ..Default::default()
    };
    let mut out = matrix_output(input, m);
    let kmag = Matrix {
        kind: MatrixKind::Image,
        rows,
        cols,
        data: k.iter().map(|c| (1.0 + c.norm()).ln()).collect(),
        x_label: "kx".into(),
        y_label: "ky".into(),
        value_label: "log |k|".into(),
        ..Default::default()
    };
    out.extra = Some(Value::Matrix(kmag));
    out.scalars.insert("rows".into(), Scalar::new(rows as f64, "", "mri.kspace.out.rows"));
    out.scalars.insert("cols".into(), Scalar::new(cols as f64, "", "mri.kspace.out.cols"));
    out.scalars.insert("keep_fraction".into(), Scalar::new(frac, "", "mri.kspace.out.keep_fraction"));
    Ok(out)
}

fn matrix_facts(f: &SignalFacts, _p: &Params) -> SignalFacts {
    let mut g = f.clone();
    g.kind = DataKind::Matrix;
    g
}

fn multi_facts(f: &SignalFacts, _p: &Params) -> SignalFacts {
    let mut g = f.clone();
    g.kind = DataKind::Multi;
    g
}

pub fn blocks() -> Vec<BlockDef> {
    vec![
        simple_with_facts(
            "fmri.preprocess",
            "BOLD preprocessing",
            Category::Fmri,
            "Power et al. 2014; Murphy & Fox 2017",
            DataKind::Samples,
            DataKind::Samples,
            vec![
                ParamDef::num("tr_s", 0.0, &[], 0.0, 30.0),
                ParamDef::boolean("bandpass", true, &[]),
                ParamDef::num("low_hz", 0.01, &[0.008], 0.0, 1.0),
                ParamDef::num("high_hz", 0.1, &[0.08, 0.15], 0.001, 2.0),
                ParamDef::boolean("global_signal_regression", false, &[true]),
                ParamDef::text("nuisance_channels", ""),
            ],
            vec!["nuisance_regressors"],
            vec!["MRI-001"],
            |f, p| {
                let mut g = f.clone();
                if p.bool_or("bandpass", true) {
                    g.band = Some((p.f64_or("low_hz", 0.01), p.f64_or("high_hz", 0.1)));
                }
                g
            },
            run_preprocess,
        ),
        simple_with_facts(
            "fmri.motion",
            "Motion metrics (FD, DVARS)",
            Category::Fmri,
            "Power et al. 2012",
            DataKind::Any,
            DataKind::Multi,
            vec![ParamDef::text("motion_channels", ""), ParamDef::num("fd_threshold_mm", 0.5, &[0.2, 0.9], 0.01, 10.0)],
            vec!["dvars_mean", "fd_mean_mm", "fd_max_mm", "volumes_to_scrub", "scrub_pct"],
            vec![],
            multi_facts,
            run_motion,
        ),
        simple(
            "fmri.scrub",
            "Scrub high-motion volumes",
            Category::Fmri,
            "Power et al. 2012",
            DataKind::Samples,
            DataKind::Samples,
            vec![
                ParamDef::step_ref("second_input"),
                ParamDef::text("fd_channel", "framewise displacement (mm)"),
                ParamDef::num("fd_threshold_mm", 0.5, &[0.2, 0.9], 0.01, 10.0),
            ],
            vec!["scrubbed_volumes"],
            vec![],
            run_scrub,
        ),
        simple(
            "fmri.alff",
            "ALFF / fALFF",
            Category::Fmri,
            "Zang et al. 2007; Zou et al. 2008",
            DataKind::Samples,
            DataKind::Scalars,
            vec![
                ParamDef::num("tr_s", 0.0, &[], 0.0, 30.0),
                ParamDef::num("low_hz", 0.01, &[], 0.0, 1.0),
                ParamDef::num("high_hz", 0.08, &[0.1], 0.001, 2.0),
            ],
            vec!["alff", "falff"],
            vec![],
            run_alff,
        ),
        simple(
            "fmri.glm",
            "Task GLM (canonical HRF)",
            Category::Fmri,
            "Friston et al. 1994; Barker et al. 2013",
            DataKind::Samples,
            DataKind::Scalars,
            vec![ParamDef::num("tr_s", 0.0, &[], 0.0, 30.0), ParamDef::text("conditions", ""), ParamDef::num("duration_s", 10.0, &[], 0.1, 600.0)],
            vec!["beta_condition", "t_condition", "r_squared"],
            vec![],
            run_glm,
        ),
        simple_with_facts(
            "fmri.seed_connectivity",
            "Seed-based connectivity",
            Category::Fmri,
            "Biswal et al. 1995",
            DataKind::Samples,
            DataKind::Matrix,
            vec![],
            vec!["mean_r", "max_r", "n_regions"],
            vec!["MRI-001"],
            matrix_facts,
            run_seed,
        ),
        simple(
            "mri.relaxometry",
            "T2* / T1 relaxometry fit",
            Category::Fmri,
            "none",
            DataKind::Any,
            DataKind::Scalars,
            vec![
                ParamDef::choice("model", "t2star", &[], &["t2star", "t1"]),
                ParamDef::text("times_ms", "5, 10, 20, 30, 45, 60"),
                ParamDef::text("signal_values", ""),
            ],
            vec!["s0", "relaxation_time_ms", "r_squared"],
            vec![],
            run_relaxometry,
        ),
        simple_with_facts(
            "mri.slice",
            "MRI slice viewer",
            Category::Fmri,
            "none",
            DataKind::Any,
            DataKind::Matrix,
            vec![
                ParamDef::path("path"),
                ParamDef::int("slice_z", 0, &[], 0, 10000),
                ParamDef::int("volume_t", 0, &[], 0, 100000),
                ParamDef::int("preview_index", 0, &[], 0, 10),
            ],
            vec!["rows", "cols", "mean_intensity"],
            vec![],
            matrix_facts,
            run_slice,
        ),
        simple_with_facts(
            "mri.kspace",
            "k-space reconstruction (2-D IFFT)",
            Category::Fmri,
            "Bernstein, King & Zhou, Handbook of MRI Pulse Sequences",
            DataKind::Any,
            DataKind::Matrix,
            vec![ParamDef::path("path"), ParamDef::num("keep_fraction", 1.0, &[0.5, 0.25], 0.05, 1.0)],
            vec!["rows", "cols", "keep_fraction"],
            vec![],
            matrix_facts,
            run_kspace,
        ),
    ]
}
