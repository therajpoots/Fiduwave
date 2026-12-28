//! Baseline removal, smoothing and resampling blocks.

use super::{facts_from_channel, py, show};
use crate::{BlockDef, Category, ParamDef, RunInput, StepOutput};
use fiduwave_dsp::baseline::{BaselineMethod, remove};
use fiduwave_dsp::resample::{rational_ratio, resample_poly};
use fiduwave_dsp::smooth::{gaussian_filter1d, medfilt, moving_average, savgol_filter};
use fiduwave_signal_model::{DataKind, Params, ParamsExt, SignalFacts};

fn baseline_method(p: &Params) -> BaselineMethod {
    match p.str_or("method", "highpass") {
        "polynomial" => BaselineMethod::Polynomial { degree: p.usize_or("degree", 3) },
        "moving_median" => BaselineMethod::MovingMedian { window_s: p.f64_or("window_s", 0.2) },
        _ => BaselineMethod::Highpass { cutoff_hz: p.f64_or("cutoff_hz", 0.5), order: p.usize_or("order", 2) },
    }
}

fn run_baseline(i: &RunInput, p: &Params) -> Result<StepOutput, String> {
    let ch = i.value.as_signal().ok_or("baseline removal needs a sampled signal")?;
    let method = baseline_method(p);
    let mut out = ch.clone();
    out.data = remove(&ch.data, ch.fs, method).map_err(|e| e.to_string())?;
    let facts = guarantee_baseline(i.facts, p);
    Ok(StepOutput::signal(out, facts))
}

fn guarantee_baseline(f: &SignalFacts, p: &Params) -> SignalFacts {
    let mut g = f.clone();
    let low = match baseline_method(p) {
        BaselineMethod::Highpass { cutoff_hz, .. } => cutoff_hz,
        BaselineMethod::Polynomial { .. } => 0.0,
        BaselineMethod::MovingMedian { window_s } => 1.0 / (3.0 * window_s),
    };
    let (l, h) = g.band.unwrap_or((0.0, g.fs / 2.0));
    g.band = Some((l.max(low), h));
    if matches!(baseline_method(p), BaselineMethod::Highpass { .. }) {
        g.zero_phase = true;
    }
    g
}

fn run_smooth(i: &RunInput, p: &Params) -> Result<StepOutput, String> {
    let ch = i.value.as_signal().ok_or("smoothing needs a sampled signal")?;
    let w = ((p.f64_or("window_s", 0.02) * ch.fs).round() as usize).max(1);
    let data = match p.str_or("method", "moving_average") {
        "median" => medfilt(&ch.data, w | 1).map_err(|e| e.to_string())?,
        "savgol" => {
            let wl = (w | 1).max(3);
            let order = p.usize_or("polyorder", 2).min(wl - 1);
            savgol_filter(&ch.data, wl, order).map_err(|e| e.to_string())?
        }
        "gaussian" => gaussian_filter1d(&ch.data, p.f64_or("sigma_s", 0.01) * ch.fs),
        _ => moving_average(&ch.data, w),
    };
    let mut out = ch.clone();
    out.data = data;
    let facts = facts_from_channel(i.facts, &out);
    Ok(StepOutput::signal(out, facts))
}

fn run_resample(i: &RunInput, p: &Params) -> Result<StepOutput, String> {
    let ch = i.value.as_signal().ok_or("resampling needs a sampled signal")?;
    let target = p.f64_or("target_fs", 250.0);
    let anti_alias = p.bool_or("anti_alias", true);
    super::too_many_samples(ch, target)?;
    let (up, down) = rational_ratio(target, ch.fs).map_err(|e| e.to_string())?;
    let data = if anti_alias || up >= down {
        resample_poly(&ch.data, up, down).map_err(|e| e.to_string())?
    } else {
        // deliberately no anti-aliasing (blocked by GEN-002 unless overridden): plain decimation by interpolation
        let n_out = (ch.data.len() as f64 * target / ch.fs).floor() as usize;
        (0..n_out).map(|k| ch.data[((k as f64 * ch.fs / target).round() as usize).min(ch.data.len() - 1)]).collect()
    };
    let mut out = ch.clone();
    out.fs = ch.fs * up as f64 / down as f64;
    out.data = data;
    let mut facts = guarantee_resample(i.facts, p);
    facts.duration_s = out.duration_s();
    Ok(StepOutput::signal(out, facts))
}

fn guarantee_resample(f: &SignalFacts, p: &Params) -> SignalFacts {
    let mut g = f.clone();
    let target = p.f64_or("target_fs", 250.0);
    if p.bool_or("anti_alias", true) {
        let (l, h) = g.band.unwrap_or((0.0, f.fs / 2.0));
        g.band = Some((l, h.min(target / 2.0)));
        g.antialiased_to = Some(target);
    }
    g.fs = target;
    g
}

pub fn blocks() -> Vec<BlockDef> {
    vec![
        BlockDef {
            id: "baseline.remove",
            name: "Baseline removal",
            category: Category::Preprocess,
            citation: "none",
            input: DataKind::Samples,
            output: DataKind::Samples,
            params: vec![
                ParamDef::choice("method", "highpass", &["polynomial", "moving_median"], &["highpass", "polynomial", "moving_median"]),
                ParamDef::num("cutoff_hz", 0.5, &[0.3, 0.67], 0.0001, 1000.0),
                ParamDef::int("order", 2, &[], 1, 8).advanced(),
                ParamDef::int("degree", 3, &[2, 5], 1, 12).advanced(),
                ParamDef::num("window_s", 0.2, &[0.15, 0.3], 0.01, 60.0).advanced(),
            ],
            outputs: vec![],
            rules: vec!["GEN-001", "GEN-007"],
            guarantees: guarantee_baseline,
            run: run_baseline,
            python: |p, i, o| match p.str_or("method", "highpass") {
                "polynomial" => {
                    format!("_t = np.linspace(-1, 1, len({i}))\n_c = np.polyfit(_t, {i}, {})\n{o} = {i} - np.polyval(_c, _t)", py(p, "degree"))
                }
                "moving_median" => format!(
                    "_w1 = int(round({} * fs)) | 1\n_w2 = int(round(3 * {} * fs)) | 1\n{o} = {i} - fw_moving_median(fw_moving_median({i}, _w1), _w2)",
                    py(p, "window_s"),
                    py(p, "window_s")
                ),
                _ => format!(
                    "sos = signal.butter({}, {}, btype='highpass', fs=fs, output='sos')\n{o} = signal.sosfiltfilt(sos, {i})",
                    py(p, "order"),
                    py(p, "cutoff_hz")
                ),
            },
            methods: |p, _| match p.str_or("method", "highpass") {
                "polynomial" => format!("Baseline wander was removed by subtracting a least-squares polynomial of degree {}.", show(p, "degree")),
                "moving_median" => format!(
                    "Baseline wander was estimated with two cascaded moving medians ({} s and {} s) and subtracted.",
                    show(p, "window_s"),
                    fiduwave_help::fmt_num(3.0 * p.f64_or("window_s", 0.2))
                ),
                _ => format!(
                    "Baseline wander was removed with a zero-phase Butterworth high-pass (order {}, {} Hz).",
                    show(p, "order"),
                    show(p, "cutoff_hz")
                ),
            },
        },
        BlockDef {
            id: "smooth",
            name: "Smoothing",
            category: Category::Preprocess,
            citation: "Savitzky & Golay 1964",
            input: DataKind::Samples,
            output: DataKind::Samples,
            params: vec![
                ParamDef::choice("method", "moving_average", &["median", "savgol", "gaussian"], &["moving_average", "median", "savgol", "gaussian"]),
                ParamDef::num("window_s", 0.02, &[0.01, 0.05], 0.0001, 600.0),
                ParamDef::int("polyorder", 2, &[3], 0, 10).advanced(),
                ParamDef::num("sigma_s", 0.01, &[0.005, 0.02], 0.0001, 600.0).advanced(),
            ],
            outputs: vec![],
            rules: vec![],
            guarantees: |f, _| f.clone(),
            run: run_smooth,
            python: |p, i, o| {
                let w = format!("max(1, int(round({} * fs)))", py(p, "window_s"));
                match p.str_or("method", "moving_average") {
                    "median" => format!("{o} = signal.medfilt({i}, {w} | 1)"),
                    "savgol" => format!("_wl = max(3, {w} | 1)\n{o} = signal.savgol_filter({i}, _wl, min({}, _wl - 1))", py(p, "polyorder")),
                    "gaussian" => format!("{o} = ndimage.gaussian_filter1d({i}, {} * fs)", py(p, "sigma_s")),
                    _ => format!("{o} = fw_moving_average({i}, {w})"),
                }
            },
            methods: |p, _| format!("The signal was smoothed ({} over {} s).", show(p, "method").replace('_', " "), show(p, "window_s")),
        },
        BlockDef {
            id: "resample",
            name: "Resample",
            category: Category::Preprocess,
            citation: "SciPy resample_poly (polyphase, Kaiser window)",
            input: DataKind::Samples,
            output: DataKind::Samples,
            params: vec![ParamDef::num("target_fs", 250.0, &[], 0.001, 100000.0), ParamDef::boolean("anti_alias", true, &[])],
            outputs: vec![],
            rules: vec!["GEN-002"],
            guarantees: guarantee_resample,
            run: run_resample,
            python: |p, i, o| {
                format!("_up, _down = fw_rational({}, fs)\n{o} = signal.resample_poly({i}, _up, _down)\nfs = fs * _up / _down", py(p, "target_fs"))
            },
            methods: |p, f| {
                format!(
                    "The signal was resampled from {} Hz to {} Hz with polyphase filtering{}.",
                    fiduwave_help::fmt_num(f.fs),
                    show(p, "target_fs"),
                    if p.bool_or("anti_alias", true) { " (anti-aliased)" } else { " without anti-aliasing" }
                )
            },
        },
    ]
}
