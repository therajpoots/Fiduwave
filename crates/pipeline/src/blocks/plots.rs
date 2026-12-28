//! Figure blocks (MATLAB `figure`, `subplot`, `plot`, `scatter`, `stem`, `stairs`, `bar`, `area`,
//! `histogram`, `errorbar`, `semilogx/y`, `loglog`, `imagesc`, `polarplot`, `xline`/`yline`,
//! `title`/`xlabel`/`ylabel`/`legend`/`grid`/`xlim`/`ylim`/`hold on`, `colormap`/`colorbar`).
//!
//! Every plot block passes its input through unchanged and records the axes it draws in
//! `StepOutput::plots`; the app's Figures window and the report assemble them into figures.
//! Several blocks aiming at the same figure/subplot add their series in pipeline order (hold on).

use super::simple;
use crate::value::{PlotAxes, PlotSeries, PlotStyle, SeriesKind, View3D, contour_lines, parse_color};
use crate::{BlockDef, Category, Matrix, MatrixKind, ParamDef, RunInput, StepOutput, Value};
use fiduwave_dsp::ByValue;
use fiduwave_dsp::stats;
use fiduwave_signal_model::{DataKind, Params, ParamsExt};

const LINE_STYLES: &[&str] = &["solid", "dashed", "dotted", "dashdot", "none"];
const MARKERS: &[&str] = &["none", "o", "+", "*", ".", "x", "s", "d", "^", "v"];
const COLORMAPS: &[&str] = crate::colormap::NAMES;

/// Parameters shared by every plot block.
fn common_params() -> Vec<ParamDef> {
    vec![
        ParamDef::text("figure", "Figure 1"),
        ParamDef::int("rows", 1, &[], 1, 12),
        ParamDef::int("cols", 1, &[], 1, 12),
        ParamDef::int("index", 1, &[], 1, 144),
        ParamDef::text("title", ""),
        ParamDef::text("x_label", ""),
        ParamDef::text("y_label", ""),
        ParamDef::text("legend_label", ""),
        ParamDef::text("color", "auto"),
        ParamDef::choice("line_style", "solid", &[], LINE_STYLES),
        ParamDef::choice("marker", "none", &[], MARKERS),
        ParamDef::num("line_width", 1.5, &[], 0.1, 20.0),
        ParamDef::num("marker_size", 4.0, &[], 0.5, 40.0).advanced(),
        ParamDef::num("alpha", 1.0, &[], 0.0, 1.0).advanced(),
        ParamDef::boolean("grid", true, &[]),
        ParamDef::boolean("legend", true, &[]),
        ParamDef::choice("scale", "linear", &[], &["linear", "semilogx", "semilogy", "loglog"]),
        ParamDef::text("xlim", ""),
        ParamDef::text("ylim", ""),
        ParamDef::boolean("right_axis", false, &[]).advanced(),
        ParamDef::text("y2_label", "").advanced(),
    ]
}

fn parse_lim(s: &str) -> Option<(f64, f64)> {
    let v: Vec<f64> = s.split(|c| c == ',' || c == ' ' || c == ';').filter_map(|p| p.trim().parse::<f64>().ok()).collect();
    if v.len() == 2 && v[1] > v[0] { Some((v[0], v[1])) } else { None }
}

fn style_from(p: &Params) -> PlotStyle {
    PlotStyle {
        color: parse_color(p.str_or("color", "auto")),
        line: p.str_or("line_style", "solid").to_string(),
        marker: p.str_or("marker", "none").to_string(),
        width: p.f64_or("line_width", 1.5) as f32,
        marker_size: p.f64_or("marker_size", 4.0) as f32,
        alpha: p.f64_or("alpha", 1.0) as f32,
    }
}

fn axes_from(p: &Params) -> PlotAxes {
    let scale = p.str_or("scale", "linear");
    PlotAxes {
        figure: {
            let f = p.str_or("figure", "Figure 1").trim().to_string();
            if f.is_empty() { "Figure 1".into() } else { f }
        },
        rows: p.usize_or("rows", 1).max(1),
        cols: p.usize_or("cols", 1).max(1),
        index: p.usize_or("index", 1).max(1),
        title: p.str_or("title", "").to_string(),
        x_label: p.str_or("x_label", "").to_string(),
        y_label: p.str_or("y_label", "").to_string(),
        legend: p.bool_or("legend", true),
        grid: p.bool_or("grid", true),
        x_log: matches!(scale, "semilogx" | "loglog"),
        y_log: matches!(scale, "semilogy" | "loglog"),
        xlim: parse_lim(p.str_or("xlim", "")),
        ylim: parse_lim(p.str_or("ylim", "")),
        y2_label: p.str_or("y2_label", "").to_string(),
        ..Default::default()
    }
}

/// Pass the input through and attach the axes.
fn pass_through(input: &RunInput, axes: PlotAxes) -> StepOutput {
    let mut out = StepOutput::new(input.value.clone(), input.facts.clone());
    out.plots.push(axes);
    out
}

/// Series for the input value: (x, y, name, unit, default y label).
fn series_of(input: &RunInput, p: &Params) -> Result<Vec<(Vec<f64>, Vec<f64>, String, String)>, String> {
    let db = p.bool_or("db", false);
    Ok(match input.value {
        Value::Signal(c) => vec![((0..c.len()).map(|i| c.time_of(i)).collect(), c.data.clone(), c.name.clone(), c.unit.symbol().to_string())],
        Value::Multi(chs) => {
            let offset = p.f64_or("stack_offset", 0.0);
            chs.iter()
                .enumerate()
                .map(|(k, c)| {
                    (
                        (0..c.len()).map(|i| c.time_of(i)).collect(),
                        c.data.iter().map(|v| v + offset * k as f64).collect(),
                        c.name.clone(),
                        c.unit.symbol().to_string(),
                    )
                })
                .collect()
        }
        Value::Rr(r) => vec![(r.t_s.clone(), r.rr_ms.clone(), "RR interval".into(), "ms".into())],
        Value::Peaks { t_s, .. } => match input.source_signal {
            Some(src) => vec![(t_s.clone(), t_s.iter().map(|t| src.data[src.index_of(*t)]).collect(), "peaks".into(), src.unit.symbol().to_string())],
            None => vec![(t_s.clone(), vec![1.0; t_s.len()], "peaks".into(), String::new())],
        },
        Value::Waveform { t_s, y, unit, name } => vec![(t_s.clone(), y.clone(), name.clone(), unit.symbol().to_string())],
        Value::Spectrum(s) => vec![(
            s.freqs_hz.clone(),
            if db { s.power.iter().map(|v| 10.0 * v.max(1e-300).log10()).collect() } else { s.power.clone() },
            "spectrum".into(),
            if db { "dB".into() } else { "power".into() },
        )],
        Value::Scalars(m) => vec![((0..m.len()).map(|i| i as f64).collect(), m.values().map(|s| s.value).collect(), "values".into(), String::new())],
        other => return Err(format!("nothing to plot in {}", other.summary())),
    })
}

fn run_plot(input: &RunInput, p: &Params) -> Result<StepOutput, String> {
    let kind = SeriesKind::parse(p.str_or("kind", "line")).unwrap_or_default();
    let mut axes = axes_from(p);
    let style = style_from(p);
    let label = p.str_or("legend_label", "").to_string();
    let mut y_unit = String::new();
    let all = series_of(input, p)?;
    let several = all.len() > 1;
    for (k, (x, y, name, unit)) in all.into_iter().enumerate() {
        let mut st = style.clone();
        if k > 0 {
            st.color = None;
        }
        // several channels share the label of the step and keep their own names behind it
        let name = if label.is_empty() {
            name
        } else if several {
            format!("{label}: {name}")
        } else {
            label.clone()
        };
        y_unit = unit;
        axes.series.push(PlotSeries {
            name,
            kind,
            x,
            y,
            extra: Vec::new(),
            style: st,
            right_axis: p.bool_or("right_axis", false),
            labels: Vec::new(),
        });
    }
    if axes.x_label.is_empty() {
        axes.x_label = match input.value {
            Value::Spectrum(_) => "frequency (Hz)".into(),
            Value::Scalars(_) => "index".into(),
            _ => "time (s)".into(),
        };
    }
    if axes.y_label.is_empty() && !y_unit.is_empty() {
        axes.y_label = y_unit;
    }
    Ok(pass_through(input, axes))
}

fn run_xy(input: &RunInput, p: &Params) -> Result<StepOutput, String> {
    let y = input.signal()?;
    let x = input.second_signal(p)?;
    let n = x.len().min(y.len());
    let kind = SeriesKind::parse(p.str_or("kind", "scatter")).unwrap_or(SeriesKind::Scatter);
    let mut axes = axes_from(p);
    let label = p.str_or("legend_label", "").to_string();
    axes.series.push(PlotSeries {
        name: if label.is_empty() { format!("{} vs {}", y.name, x.name) } else { label },
        kind,
        x: x.data[..n].to_vec(),
        y: y.data[..n].to_vec(),
        extra: Vec::new(),
        style: style_from(p),
        right_axis: p.bool_or("right_axis", false),
        labels: Vec::new(),
    });
    if axes.x_label.is_empty() {
        axes.x_label = format!("{} ({})", x.name, x.unit.symbol());
    }
    if axes.y_label.is_empty() {
        axes.y_label = format!("{} ({})", y.name, y.unit.symbol());
    }
    axes.equal_aspect = p.bool_or("equal_aspect", false);
    Ok(pass_through(input, axes))
}

fn run_histogram(input: &RunInput, p: &Params) -> Result<StepOutput, String> {
    let values: Vec<f64> = match input.value {
        Value::Signal(c) => c.data.clone(),
        Value::Multi(chs) => chs.iter().flat_map(|c| c.data.iter().copied()).collect(),
        Value::Rr(r) => r.rr_ms.clone(),
        Value::Peaks { t_s, .. } => t_s.windows(2).map(|w| 1000.0 * (w[1] - w[0])).collect(),
        Value::Waveform { y, .. } => y.clone(),
        Value::Spectrum(s) => s.power.clone(),
        other => return Err(format!("nothing to count in {}", other.summary())),
    };
    let values: Vec<f64> = values.into_iter().filter(|v| v.is_finite()).collect();
    if values.len() < 2 {
        return Err("fewer than two values".into());
    }
    let bins = p.usize_or("bins", 30).clamp(2, 10000);
    let (edges, counts) = stats::histogram(&values, bins, None);
    let width = edges[1] - edges[0];
    let n = values.len() as f64;
    let norm = p.str_or("normalization", "count");
    let y: Vec<f64> = counts
        .iter()
        .map(|c| match norm {
            "probability" => *c as f64 / n,
            "pdf" => *c as f64 / (n * width.max(1e-300)),
            "cumcount" => *c as f64,
            _ => *c as f64,
        })
        .collect();
    let y = if norm == "cumcount" {
        y.iter()
            .scan(0.0, |acc, v| {
                *acc += v;
                Some(*acc)
            })
            .collect()
    } else {
        y
    };
    let x: Vec<f64> = (0..counts.len()).map(|i| edges[i] + 0.5 * width).collect();
    let mut axes = axes_from(p);
    let label = p.str_or("legend_label", "").to_string();
    axes.series.push(PlotSeries {
        name: if label.is_empty() { "histogram".into() } else { label },
        kind: SeriesKind::Histogram,
        x,
        y,
        extra: vec![width],
        style: style_from(p),
        right_axis: p.bool_or("right_axis", false),
        labels: Vec::new(),
    });
    if axes.y_label.is_empty() {
        axes.y_label = match norm {
            "probability" => "probability".into(),
            "pdf" => "density".into(),
            "cumcount" => "cumulative count".into(),
            _ => "count".into(),
        };
    }
    if axes.x_label.is_empty() {
        axes.x_label = "value".into();
    }
    Ok(pass_through(input, axes))
}

fn run_errorbar(input: &RunInput, p: &Params) -> Result<StepOutput, String> {
    let window_s = p.f64_or("window_s", 1.0);
    let spread = p.str_or("spread", "std");
    let series = series_of(input, p)?;
    let (x, y, name, unit) = series.into_iter().next().ok_or("nothing to plot")?;
    if x.len() < 2 {
        return Err("fewer than two samples".into());
    }
    let dt = x[1] - x[0];
    let per = ((window_s / dt.max(1e-12)).round() as usize).max(1);
    let mut cx = Vec::new();
    let mut cy = Vec::new();
    let mut ce = Vec::new();
    for chunk in y.chunks(per).zip(x.chunks(per)) {
        let (vals, ts) = chunk;
        let m = stats::mean(vals);
        let e = match spread {
            "sem" => stats::std(vals, 1) / (vals.len() as f64).sqrt(),
            "iqr" => 0.5 * stats::iqr(vals),
            "range" => 0.5 * (stats::max(vals) - stats::min(vals)),
            _ => stats::std(vals, 1),
        };
        cx.push(stats::mean(ts));
        cy.push(m);
        ce.push(if e.is_finite() { e } else { 0.0 });
    }
    let mut axes = axes_from(p);
    let label = p.str_or("legend_label", "").to_string();
    axes.series.push(PlotSeries {
        name: if label.is_empty() { format!("{name} mean ± {spread}") } else { label },
        kind: SeriesKind::ErrorBar,
        x: cx,
        y: cy,
        extra: ce,
        style: style_from(p),
        right_axis: p.bool_or("right_axis", false),
        labels: Vec::new(),
    });
    if axes.y_label.is_empty() {
        axes.y_label = unit;
    }
    if axes.x_label.is_empty() {
        axes.x_label = "time (s)".into();
    }
    Ok(pass_through(input, axes))
}

fn run_image(input: &RunInput, p: &Params) -> Result<StepOutput, String> {
    let m = match input.value {
        Value::Matrix(m) => m.clone(),
        Value::Multi(chs) => {
            let rows: Vec<Vec<f64>> = chs.iter().map(|c| c.data.clone()).collect();
            let mut mm = Matrix::from_rows(MatrixKind::Epochs, rows);
            if let Some(c) = chs.first() {
                mm.x = (0..c.len()).map(|i| c.time_of(i)).collect();
            }
            mm.row_labels = chs.iter().map(|c| c.name.clone()).collect();
            mm.x_label = "time (s)".into();
            mm.y_label = "channel".into();
            mm
        }
        other => match &input.recording.images.first() {
            Some(img) if matches!(other, Value::Signal(_)) => {
                Matrix { kind: MatrixKind::Image, rows: img.rows, cols: img.cols, data: img.data.clone(), ..Default::default() }
            }
            _ => return Err(format!("the image plot needs a matrix or a multi-channel value, got {}", other.summary())),
        },
    };
    let mut axes = axes_from(p);
    axes.colormap = p.str_or("colormap", "viridis").to_string();
    axes.colorbar = p.bool_or("colorbar", true);
    axes.clim = parse_lim(p.str_or("clim", ""));
    if axes.x_label.is_empty() {
        axes.x_label = m.x_label.clone();
    }
    if axes.y_label.is_empty() {
        axes.y_label = m.y_label.clone();
    }
    if axes.title.is_empty() && !m.value_label.is_empty() {
        axes.title = m.value_label.clone();
    }
    axes.equal_aspect = matches!(m.kind, MatrixKind::Image | MatrixKind::Connectivity);
    // geometric frequency axes (CWT scalograms) are drawn on a log axis so that the rows stay evenly spaced
    if m.log_scale && m.y.iter().all(|v| *v > 0.0) && m.y.len() >= 2 {
        axes.y_log = true;
    }
    axes.image = Some(m);
    Ok(pass_through(input, axes))
}

fn run_polar(input: &RunInput, p: &Params) -> Result<StepOutput, String> {
    let mode = p.str_or("mode", "rose");
    let mut axes = axes_from(p);
    axes.polar = true;
    axes.equal_aspect = true;
    let label = p.str_or("legend_label", "").to_string();
    match mode {
        "line" => {
            let (theta, r, name, _) = series_of(input, p)?.into_iter().next().ok_or("nothing to plot")?;
            // x holds the angle (rad) and y the radius; the renderer converts to Cartesian
            axes.series.push(PlotSeries {
                name: if label.is_empty() { name } else { label },
                kind: SeriesKind::Line,
                x: theta,
                y: r,
                extra: Vec::new(),
                style: style_from(p),
                right_axis: false,
                labels: Vec::new(),
            });
        }
        _ => {
            // rose plot of instantaneous phase (or of the values treated as angles)
            let ch = input.signal()?;
            let phases: Vec<f64> = if p.bool_or("values_are_angles", false) {
                ch.data.clone()
            } else {
                let (ph, _) = fiduwave_dsp::transforms::instantaneous_phase_frequency(&ch.data, ch.fs);
                ph
            };
            let bins = p.usize_or("bins", 24).clamp(4, 360);
            let mut counts = vec![0.0; bins];
            for ph in phases {
                let a = ph.rem_euclid(2.0 * std::f64::consts::PI);
                let k = ((a / (2.0 * std::f64::consts::PI)) * bins as f64) as usize;
                counts[k.min(bins - 1)] += 1.0;
            }
            let x: Vec<f64> = (0..bins).map(|k| (k as f64 + 0.5) * 2.0 * std::f64::consts::PI / bins as f64).collect();
            axes.series.push(PlotSeries {
                name: if label.is_empty() { format!("phase of {}", ch.name) } else { label },
                kind: SeriesKind::Bar,
                x,
                y: counts,
                extra: vec![2.0 * std::f64::consts::PI / bins as f64],
                style: style_from(p),
                right_axis: false,
                labels: Vec::new(),
            });
        }
    }
    Ok(pass_through(input, axes))
}

fn run_reference(input: &RunInput, p: &Params) -> Result<StepOutput, String> {
    let mut axes = axes_from(p);
    let parse_lines = |s: &str| -> Vec<(f64, String)> {
        s.split(';')
            .filter_map(|item| {
                let item = item.trim();
                if item.is_empty() {
                    return None;
                }
                let (v, l) = match item.split_once('@') {
                    Some((v, l)) => (v.trim(), l.trim().to_string()),
                    None => (item, String::new()),
                };
                v.parse::<f64>().ok().map(|v| (v, l))
            })
            .collect()
    };
    axes.vlines = parse_lines(p.str_or("xlines", ""));
    axes.hlines = parse_lines(p.str_or("ylines", ""));
    // text annotations: "label @ x, y; label2 @ x, y"
    axes.texts = p
        .str_or("texts", "")
        .split(';')
        .filter_map(|item| {
            let (label, pos) = item.split_once('@')?;
            let xy: Vec<f64> = pos.split(',').filter_map(|v| v.trim().parse::<f64>().ok()).collect();
            if xy.len() == 2 { Some((xy[0], xy[1], label.trim().to_string())) } else { None }
        })
        .collect();
    if p.bool_or("mark_events", false) {
        for e in input.events.iter().take(200) {
            axes.vlines.push((e.time_s, e.label.clone()));
        }
    }
    Ok(pass_through(input, axes))
}

/// Values grouped for a box plot: one group per channel, per window of a signal, or per matrix row.
fn groups_of(input: &RunInput, p: &Params) -> Result<Vec<(String, f64, Vec<f64>)>, String> {
    let window_s = p.f64_or("window_s", 0.0);
    let windows = |t: Vec<f64>, v: Vec<f64>, name: &str| -> Vec<(String, f64, Vec<f64>)> {
        if window_s <= 0.0 || t.len() < 2 {
            return vec![(name.to_string(), 1.0, v)];
        }
        let dt = (t[1] - t[0]).max(1e-12);
        let per = ((window_s / dt).round() as usize).max(1);
        v.chunks(per).zip(t.chunks(per)).map(|(vals, ts)| (format!("{name} {:.1} s", stats::mean(ts)), stats::mean(ts), vals.to_vec())).collect()
    };
    Ok(match input.value {
        Value::Signal(c) => windows((0..c.len()).map(|i| c.time_of(i)).collect(), c.data.clone(), &c.name),
        Value::Multi(chs) => chs.iter().enumerate().map(|(k, c)| (c.name.clone(), (k + 1) as f64, c.data.clone())).collect(),
        Value::Rr(r) => windows(r.t_s.clone(), r.rr_ms.clone(), "RR"),
        Value::Matrix(m) => (0..m.rows)
            .map(|r| {
                (
                    m.row_labels.get(r).cloned().unwrap_or_else(|| format!("row {}", r + 1)),
                    (r + 1) as f64,
                    m.data[r * m.cols..(r + 1) * m.cols].to_vec(),
                )
            })
            .collect(),
        Value::Scalars(s) => vec![("values".into(), 1.0, s.values().map(|v| v.value).collect())],
        other => return Err(format!("nothing to summarise in {}", other.summary())),
    })
}

fn run_boxplot(input: &RunInput, p: &Params) -> Result<StepOutput, String> {
    let whisker = p.f64_or("whisker", 1.5).max(0.0);
    let groups = groups_of(input, p)?;
    let mut axes = axes_from(p);
    let label = p.str_or("legend_label", "").to_string();
    let mut x = Vec::new();
    let mut med = Vec::new();
    let mut extra = Vec::new();
    let mut outlier_x = Vec::new();
    let mut outlier_y = Vec::new();
    let mut names = Vec::new();
    let positions_are_time = matches!(input.value, Value::Signal(_) | Value::Rr(_)) && p.f64_or("window_s", 0.0) > 0.0;
    for (k, (name, pos, vals)) in groups.iter().enumerate() {
        let vals: Vec<f64> = vals.iter().copied().filter(|v| v.is_finite()).collect();
        if vals.is_empty() {
            continue;
        }
        let q1 = stats::percentile(&vals, 25.0);
        let q3 = stats::percentile(&vals, 75.0);
        let iqr = q3 - q1;
        let (lo_fence, hi_fence) = (q1 - whisker * iqr, q3 + whisker * iqr);
        let lo = vals.iter().copied().filter(|v| *v >= lo_fence).fold(f64::INFINITY, f64::min);
        let hi = vals.iter().copied().filter(|v| *v <= hi_fence).fold(f64::NEG_INFINITY, f64::max);
        let position = if positions_are_time { *pos } else { (k + 1) as f64 };
        let width = if positions_are_time && groups.len() > 1 { 0.6 * p.f64_or("window_s", 1.0) } else { 0.6 };
        x.push(position);
        med.push(stats::median(&vals));
        extra.extend([q1, q3, lo.min(q1), hi.max(q3), width]);
        for v in vals.iter().filter(|v| **v < lo_fence || **v > hi_fence).take(2000) {
            outlier_x.push(position);
            outlier_y.push(*v);
        }
        names.push(name.clone());
    }
    if x.is_empty() {
        return Err("no finite values to draw".into());
    }
    let style = style_from(p);
    let labels = if positions_are_time { Vec::new() } else { names.clone() };
    axes.series.push(PlotSeries {
        name: if label.is_empty() { "box plot".into() } else { label },
        kind: SeriesKind::BoxPlot,
        x,
        y: med,
        extra,
        style: style.clone(),
        right_axis: p.bool_or("right_axis", false),
        labels,
    });
    if !outlier_x.is_empty() && p.bool_or("show_outliers", true) {
        let mut st = style;
        st.marker = "+".into();
        // the next colour of the palette: orange for most, a lighter grey for a grey figure
        st.color = None;
        axes.series.push(PlotSeries {
            name: String::new(),
            kind: SeriesKind::Scatter,
            x: outlier_x,
            y: outlier_y,
            extra: Vec::new(),
            style: st,
            right_axis: p.bool_or("right_axis", false),
            labels: Vec::new(),
        });
    }
    if axes.x_label.is_empty() && positions_are_time {
        axes.x_label = "time (s)".into();
    }
    if axes.y_label.is_empty() {
        axes.y_label = match input.value {
            Value::Signal(c) => c.unit.symbol().to_string(),
            Value::Multi(chs) => chs.first().map(|c| c.unit.symbol().to_string()).unwrap_or_default(),
            Value::Rr(_) => "ms".into(),
            _ => "value".into(),
        };
    }
    Ok(pass_through(input, axes))
}

fn run_pie(input: &RunInput, p: &Params) -> Result<StepOutput, String> {
    let mut slices: Vec<(String, f64)> = match input.value {
        Value::Scalars(s) => s.iter().map(|(k, v)| (k.clone(), v.value)).collect(),
        Value::Multi(chs) => chs.iter().map(|c| (c.name.clone(), stats::rms(&c.data).powi(2) * c.len() as f64)).collect(),
        Value::Signal(c) => {
            // share of time in each of `bins` equal value bands
            let bins = p.usize_or("bins", 4).clamp(2, 24);
            let (edges, counts) = stats::histogram(&c.data, bins, None);
            counts
                .iter()
                .enumerate()
                .map(|(i, n)| (format!("{} – {}", fiduwave_help::fmt_num(edges[i]), fiduwave_help::fmt_num(edges[i + 1])), *n as f64))
                .collect()
        }
        other => return Err(format!("a pie chart needs scalars, channels or a signal, got {}", other.summary())),
    };
    slices.retain(|(_, v)| v.is_finite() && *v > 0.0);
    let max_slices = p.usize_or("max_slices", 12).max(2);
    if slices.len() > max_slices {
        slices.sort_by(|a, b| b.1.by_value(&a.1));
        let rest: f64 = slices[max_slices - 1..].iter().map(|s| s.1).sum();
        slices.truncate(max_slices - 1);
        slices.push(("other".into(), rest));
    }
    let total: f64 = slices.iter().map(|s| s.1).sum();
    if total <= 0.0 {
        return Err("nothing positive to show in a pie chart".into());
    }
    let explode: Vec<String> = p.str_or("explode", "").split(',').map(|s| s.trim().to_ascii_lowercase()).filter(|s| !s.is_empty()).collect();
    let mut axes = axes_from(p);
    axes.hide_axes = true;
    axes.equal_aspect = true;
    axes.grid = false;
    // the slices carry their names and percentages; a legend would cover the pie
    axes.legend = false;
    let mut angle = std::f64::consts::FRAC_PI_2;
    for (k, (name, v)) in slices.iter().enumerate() {
        let span = v / total * std::f64::consts::TAU;
        let (start, end) = (angle, angle - span);
        angle = end;
        let out = if explode.iter().any(|e| e == &name.to_ascii_lowercase() || e == &(k + 1).to_string()) { 0.1 } else { 0.0 };
        axes.series.push(PlotSeries {
            name: name.clone(),
            kind: SeriesKind::Pie,
            x: Vec::new(),
            y: vec![*v],
            extra: vec![start.min(end), start.max(end), out],
            style: PlotStyle::default(),
            right_axis: false,
            labels: Vec::new(),
        });
    }
    Ok(pass_through(input, axes))
}

fn run_quiver(input: &RunInput, p: &Params) -> Result<StepOutput, String> {
    let u = input.signal()?;
    let v = input.second_signal(p)?;
    let n = u.len().min(v.len());
    if n == 0 {
        return Err("both inputs are empty".into());
    }
    let max_arrows = p.usize_or("max_arrows", 60).clamp(1, 5000);
    let step = (n / max_arrows).max(1);
    let scale = p.f64_or("arrow_scale", 1.0);
    let mode = p.str_or("mode", "time");
    let mut x = Vec::new();
    let mut y = Vec::new();
    let mut extra = Vec::new();
    let (mut px, mut py) = (0.0, 0.0);
    for i in (0..n).step_by(step) {
        let (du, dv) = (u.data[i] * scale, v.data[i] * scale);
        match mode {
            "compass" => {
                x.push(0.0);
                y.push(0.0);
            }
            "trajectory" => {
                x.push(px);
                y.push(py);
                px += du;
                py += dv;
            }
            _ => {
                x.push(u.time_of(i));
                y.push(0.0);
            }
        }
        extra.push(du);
        extra.push(dv);
    }
    let mut axes = axes_from(p);
    let label = p.str_or("legend_label", "").to_string();
    axes.series.push(PlotSeries {
        name: if label.is_empty() { format!("({}, {})", u.name, v.name) } else { label },
        kind: SeriesKind::Quiver,
        x,
        y,
        extra,
        style: style_from(p),
        right_axis: false,
        labels: Vec::new(),
    });
    axes.equal_aspect = mode != "time";
    if axes.x_label.is_empty() {
        axes.x_label = if mode == "time" { "time (s)".into() } else { format!("{} ({})", u.name, u.unit.symbol()) };
    }
    if axes.y_label.is_empty() {
        axes.y_label = if mode == "time" { String::new() } else { format!("{} ({})", v.name, v.unit.symbol()) };
    }
    Ok(pass_through(input, axes))
}

fn view_from(p: &Params, mode: &str, z_label: String) -> View3D {
    View3D { azimuth_deg: p.f64_or("azimuth", -37.5), elevation_deg: p.f64_or("elevation", 30.0), mode: mode.to_string(), z_label }
}

fn run_plot3(input: &RunInput, p: &Params) -> Result<StepOutput, String> {
    let a = input.signal()?;
    let b = input.second_signal(p)?;
    let n = a.len().min(b.len());
    let mode = p.str_or("mode", "time");
    let mut axes = axes_from(p);
    let label = p.str_or("legend_label", "").to_string();
    let (x, y, z, labels): (Vec<f64>, Vec<f64>, Vec<f64>, (String, String, String)) = if mode == "trajectory" {
        let z_name = p.str_or("z_channel", "");
        let c = input.recording.channel(z_name).ok_or("set 'z_channel' to the channel that gives the third coordinate")?;
        let n = n.min(c.len());
        (
            a.data[..n].to_vec(),
            b.data[..n].to_vec(),
            c.data[..n].to_vec(),
            (format!("{} ({})", a.name, a.unit.symbol()), format!("{} ({})", b.name, b.unit.symbol()), format!("{} ({})", c.name, c.unit.symbol())),
        )
    } else {
        (
            (0..n).map(|i| a.time_of(i)).collect(),
            a.data[..n].to_vec(),
            b.data[..n].to_vec(),
            ("time (s)".into(), format!("{} ({})", a.name, a.unit.symbol()), format!("{} ({})", b.name, b.unit.symbol())),
        )
    };
    // one curve is explained by its axes; a legend appears when a label was given
    axes.legend &= !label.is_empty();
    // thin very long curves: a 3-D line of a few thousand points is already dense on screen
    let max_points = p.usize_or("max_points", 5000).max(100);
    let step = (n / max_points).max(1);
    let pick = |v: &[f64]| -> Vec<f64> { v.iter().step_by(step).copied().collect() };
    axes.series.push(PlotSeries {
        name: if label.is_empty() { format!("{} / {}", a.name, b.name) } else { label },
        kind: SeriesKind::Line3,
        x: pick(&x),
        y: pick(&y),
        extra: pick(&z),
        style: style_from(p),
        right_axis: false,
        labels: Vec::new(),
    });
    if axes.x_label.is_empty() {
        axes.x_label = labels.0;
    }
    if axes.y_label.is_empty() {
        axes.y_label = labels.1;
    }
    axes.view3d = Some(view_from(p, "line", labels.2));
    axes.hide_axes = true;
    axes.equal_aspect = true;
    axes.grid = false;
    Ok(pass_through(input, axes))
}

fn run_surface(input: &RunInput, p: &Params) -> Result<StepOutput, String> {
    let m = match input.value {
        Value::Matrix(m) => m.clone(),
        Value::Multi(chs) => {
            let rows: Vec<Vec<f64>> = chs.iter().map(|c| c.data.clone()).collect();
            let mut mm = Matrix::from_rows(MatrixKind::Epochs, rows);
            if let Some(c) = chs.first() {
                mm.x = (0..c.len()).map(|i| c.time_of(i)).collect();
            }
            mm.x_label = "time (s)".into();
            mm.y_label = "channel".into();
            mm
        }
        other => {
            return Err(format!(
                "a surface or contour plot needs a matrix (spectrogram, scalogram, image, epochs) or several channels, got {}",
                other.summary()
            ));
        }
    };
    let kind = p.str_or("kind", "surf");
    let mut axes = axes_from(p);
    if axes.x_label.is_empty() {
        axes.x_label = m.x_label.clone();
    }
    if axes.y_label.is_empty() {
        axes.y_label = m.y_label.clone();
    }
    if axes.title.is_empty() && !m.value_label.is_empty() {
        axes.title = m.value_label.clone();
    }
    axes.colormap = p.str_or("colormap", "viridis").to_string();
    match kind {
        "contour" | "contourf" => {
            let n_levels = p.usize_or("levels", 10).clamp(1, 100);
            let finite: Vec<f64> = m.data.iter().copied().filter(|v| v.is_finite()).collect();
            if finite.len() < 4 {
                return Err("the matrix has too few finite values".into());
            }
            let (lo, hi) = crate::colormap::limits(&finite, &axes.colormap, true, parse_lim(p.str_or("clim", "")));
            let levels: Vec<f64> = (1..=n_levels).map(|k| lo + (hi - lo) * k as f64 / (n_levels + 1) as f64).collect();
            if kind == "contourf" {
                axes.clim = Some((lo, hi));
                axes.colorbar = p.bool_or("colorbar", true);
                axes.image = Some(m.clone());
            }
            let line_color = parse_color(p.str_or("color", "auto"));
            for (level, x, y) in contour_lines(&m, &levels) {
                if x.is_empty() {
                    continue;
                }
                let t = if hi > lo { ((level - lo) / (hi - lo)) as f32 } else { 0.5 };
                let c = crate::colormap::color(&axes.colormap, t);
                let mut style = style_from(p);
                style.color = Some(line_color.unwrap_or(if kind == "contourf" { [0, 0, 0] } else { [c[0], c[1], c[2]] }));
                if kind == "contourf" {
                    (style.width, style.alpha) = (0.7, 0.45);
                }
                style.marker = "none".into();
                axes.series.push(PlotSeries {
                    name: format!("{}", fiduwave_help::fmt_num(level)),
                    kind: SeriesKind::Line,
                    x,
                    y,
                    extra: Vec::new(),
                    style,
                    right_axis: false,
                    labels: Vec::new(),
                });
            }
            // filled contours are explained by the colour bar; lines alone need their levels written out
            axes.legend = kind == "contour" && p.bool_or("legend", true) && n_levels <= 8;
            if axes.y_log || m.log_scale && m.y.iter().all(|v| *v > 0.0) && m.y.len() >= 2 {
                axes.y_log = true;
            }
        }
        _ => {
            let max_cells = p.usize_or("max_cells", 64).clamp(4, 400);
            // keep the surface grid small enough to draw: thin rows and columns evenly
            let (rows, cols) = (m.rows, m.cols);
            let (sr, sc) = (rows.div_ceil(max_cells).max(1), cols.div_ceil(max_cells).max(1));
            let mut thin = m.clone();
            if sr > 1 || sc > 1 {
                let r_idx: Vec<usize> = (0..rows).step_by(sr).collect();
                let c_idx: Vec<usize> = (0..cols).step_by(sc).collect();
                thin.rows = r_idx.len();
                thin.cols = c_idx.len();
                thin.data = r_idx.iter().flat_map(|&r| c_idx.iter().map(move |&c| (r, c))).map(|(r, c)| m.data[r * cols + c]).collect();
                if m.x.len() == cols {
                    thin.x = c_idx.iter().map(|&c| m.x[c]).collect();
                }
                if m.y.len() == rows {
                    thin.y = r_idx.iter().map(|&r| m.y[r]).collect();
                }
            }
            axes.view3d = Some(view_from(
                p,
                if kind == "mesh" { "mesh" } else { "surf" },
                if m.value_label.is_empty() { "value".into() } else { m.value_label.clone() },
            ));
            axes.surface = Some(thin);
            axes.hide_axes = true;
            axes.equal_aspect = true;
            axes.grid = false;
            axes.legend = false;
            axes.colorbar = p.bool_or("colorbar", true);
        }
    }
    Ok(pass_through(input, axes))
}

fn run_figure(input: &RunInput, p: &Params) -> Result<StepOutput, String> {
    let size = p.str_or("size", "custom");
    let (w, h) = match size {
        "single_column" => (85.0, 60.0),
        "one_and_half" => (120.0, 80.0),
        "double_column" => (170.0, 110.0),
        "slide" => (254.0, 143.0),
        _ => (p.f64_or("width_mm", 170.0), p.f64_or("height_mm", 110.0)),
    };
    let axes = PlotAxes {
        figure: {
            let f = p.str_or("figure", "Figure 1").trim().to_string();
            if f.is_empty() { "Figure 1".into() } else { f }
        },
        index: 0,
        width_mm: w,
        height_mm: h,
        font_pt: p.f64_or("font_pt", 9.0),
        palette: p.str_or("palette", "matlab").to_string(),
        suptitle: p.str_or("suptitle", "").to_string(),
        link_x: p.bool_or("link_x", false),
        ..Default::default()
    };
    Ok(pass_through(input, axes))
}

pub fn blocks() -> Vec<BlockDef> {
    let with = |extra: Vec<ParamDef>| -> Vec<ParamDef> { [extra, common_params()].concat() };
    vec![
        simple(
            "plot.signal",
            "Plot (line / scatter / stem / stairs / area / bar)",
            Category::Plot,
            "MATLAB plot, scatter, stem, stairs, area, bar, semilogx/y, loglog",
            DataKind::Any,
            DataKind::Any,
            with(vec![
                ParamDef::choice("kind", "line", &[], &["line", "scatter", "stem", "stairs", "area", "bar"]),
                ParamDef::boolean("db", false, &[]).advanced(),
                ParamDef::num("stack_offset", 0.0, &[], -1e9, 1e9).advanced(),
            ]),
            vec![],
            vec![],
            run_plot,
        ),
        simple(
            "plot.spectrum",
            "Plot spectrum",
            Category::Plot,
            "MATLAB plot of a PSD (pow2db)",
            DataKind::Spectrum,
            DataKind::Spectrum,
            with(vec![ParamDef::boolean("db", true, &[])]),
            vec![],
            vec![],
            run_plot,
        ),
        simple(
            "plot.xy",
            "Plot y against x (second input)",
            Category::Plot,
            "MATLAB plot(x, y) / scatter(x, y)",
            DataKind::Samples,
            DataKind::Samples,
            with(vec![
                ParamDef::step_ref("second_input"),
                ParamDef::channel_ref("other_channel"),
                ParamDef::choice("kind", "scatter", &[], &["scatter", "line"]),
                ParamDef::boolean("equal_aspect", false, &[]),
            ]),
            vec![],
            vec!["GEN-019"],
            run_xy,
        ),
        simple(
            "plot.histogram",
            "Histogram plot",
            Category::Plot,
            "MATLAB histogram",
            DataKind::Any,
            DataKind::Any,
            with(vec![
                ParamDef::int("bins", 30, &[], 2, 10000),
                ParamDef::choice("normalization", "count", &[], &["count", "probability", "pdf", "cumcount"]),
            ]),
            vec![],
            vec![],
            run_histogram,
        ),
        simple(
            "plot.errorbar",
            "Error-bar plot (mean ± spread per window)",
            Category::Plot,
            "MATLAB errorbar",
            DataKind::Any,
            DataKind::Any,
            with(vec![ParamDef::num("window_s", 1.0, &[], 0.001, 1e6), ParamDef::choice("spread", "std", &[], &["std", "sem", "iqr", "range"])]),
            vec![],
            vec![],
            run_errorbar,
        ),
        simple(
            "plot.image",
            "Image / heat map plot",
            Category::Plot,
            "MATLAB imagesc, colormap, colorbar",
            DataKind::Any,
            DataKind::Any,
            with(vec![ParamDef::choice("colormap", "viridis", &[], COLORMAPS), ParamDef::boolean("colorbar", true, &[]), ParamDef::text("clim", "")]),
            vec![],
            vec![],
            run_image,
        ),
        simple(
            "plot.polar",
            "Polar plot / rose plot",
            Category::Plot,
            "MATLAB polarplot, polarhistogram",
            DataKind::Any,
            DataKind::Any,
            with(vec![
                ParamDef::choice("mode", "rose", &[], &["rose", "line"]),
                ParamDef::int("bins", 24, &[], 4, 360),
                ParamDef::boolean("values_are_angles", false, &[]).advanced(),
            ]),
            vec![],
            vec![],
            run_polar,
        ),
        simple(
            "plot.boxplot",
            "Box plot (one box per channel, window or row)",
            Category::Plot,
            "MATLAB boxplot, boxchart",
            DataKind::Any,
            DataKind::Any,
            with(vec![
                ParamDef::num("window_s", 0.0, &[], 0.0, 1e6),
                ParamDef::num("whisker", 1.5, &[], 0.0, 10.0),
                ParamDef::boolean("show_outliers", true, &[]),
            ]),
            vec![],
            vec![],
            run_boxplot,
        ),
        simple(
            "plot.pie",
            "Pie chart (share of each value, channel energy or value band)",
            Category::Plot,
            "MATLAB pie",
            DataKind::Any,
            DataKind::Any,
            with(vec![ParamDef::text("explode", ""), ParamDef::int("max_slices", 12, &[], 2, 48), ParamDef::int("bins", 4, &[], 2, 24).advanced()]),
            vec![],
            vec![],
            run_pie,
        ),
        simple(
            "plot.quiver",
            "Arrow plot of two signals (quiver / compass / trajectory)",
            Category::Plot,
            "MATLAB quiver, compass",
            DataKind::Samples,
            DataKind::Samples,
            with(vec![
                ParamDef::step_ref("second_input"),
                ParamDef::channel_ref("other_channel"),
                ParamDef::choice("mode", "time", &[], &["time", "compass", "trajectory"]),
                ParamDef::num("arrow_scale", 1.0, &[], 1e-9, 1e9),
                ParamDef::int("max_arrows", 60, &[], 1, 5000),
            ]),
            vec![],
            vec!["GEN-019"],
            run_quiver,
        ),
        simple(
            "plot.plot3",
            "3-D line plot (plot3)",
            Category::Plot,
            "MATLAB plot3, view",
            DataKind::Samples,
            DataKind::Samples,
            with(vec![
                ParamDef::step_ref("second_input"),
                ParamDef::channel_ref("other_channel"),
                ParamDef::choice("mode", "time", &[], &["time", "trajectory"]),
                ParamDef::channel_ref("z_channel"),
                ParamDef::num("azimuth", -37.5, &[], -360.0, 360.0),
                ParamDef::num("elevation", 30.0, &[], -90.0, 90.0),
                ParamDef::int("max_points", 5000, &[], 100, 200000).advanced(),
            ]),
            vec![],
            vec!["GEN-019"],
            run_plot3,
        ),
        simple(
            "plot.surface",
            "Surface, mesh and contour plots of a matrix",
            Category::Plot,
            "MATLAB surf, mesh, contour, contourf, view",
            DataKind::Any,
            DataKind::Any,
            with(vec![
                ParamDef::choice("kind", "surf", &[], &["surf", "mesh", "contour", "contourf"]),
                ParamDef::int("levels", 10, &[], 1, 100),
                ParamDef::num("azimuth", -37.5, &[], -360.0, 360.0),
                ParamDef::num("elevation", 30.0, &[], -90.0, 90.0),
                ParamDef::choice("colormap", "viridis", &[], COLORMAPS),
                ParamDef::boolean("colorbar", true, &[]),
                ParamDef::text("clim", ""),
                ParamDef::int("max_cells", 64, &[], 4, 400).advanced(),
            ]),
            vec![],
            vec![],
            run_surface,
        ),
        simple(
            "plot.reference",
            "Reference lines and text (xline / yline / text)",
            Category::Plot,
            "MATLAB xline, yline, text",
            DataKind::Any,
            DataKind::Any,
            with(vec![
                ParamDef::text("xlines", ""),
                ParamDef::text("ylines", ""),
                ParamDef::text("texts", ""),
                ParamDef::boolean("mark_events", false, &[]),
            ]),
            vec![],
            vec![],
            run_reference,
        ),
        simple(
            "plot.figure",
            "Figure properties (size, font, palette)",
            Category::Plot,
            "MATLAB figure, sgtitle, colororder, linkaxes, exportgraphics",
            DataKind::Any,
            DataKind::Any,
            vec![
                ParamDef::text("figure", "Figure 1"),
                ParamDef::choice("size", "double_column", &[], &["single_column", "one_and_half", "double_column", "slide", "custom"]),
                ParamDef::num("width_mm", 170.0, &[], 20.0, 1000.0).advanced(),
                ParamDef::num("height_mm", 110.0, &[], 20.0, 1000.0).advanced(),
                ParamDef::num("font_pt", 9.0, &[], 4.0, 40.0),
                ParamDef::choice("palette", "matlab", &[], &["matlab", "okabe_ito", "grey"]),
                ParamDef::text("suptitle", ""),
                ParamDef::boolean("link_x", false, &[]),
            ],
            vec![],
            vec![],
            run_figure,
        ),
    ]
}
