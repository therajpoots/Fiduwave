//! Plotting commands that build the figure model (`crate::plot`).

use super::{Builtin, arg_f64, arg_mat, arg_str, arg_usize, arg_vec, need, opt_str, ret};
use crate::error::{MlError, MlResult};
use crate::interp::Interp;
use crate::plot::{AxesDoc, DEFAULT_COLORS, GridDoc, SeriesDoc, SeriesKindDoc, TicksDoc, parse_color_name, parse_linespec};
use crate::reg;
use crate::value::{Matrix, Value};
use fiduwave_dsp::ByValue;
use fiduwave_dsp::Complex64;

/// Registers the functions that give a colour map as a matrix: `jet`, `jet(64)`, ...
macro_rules! for_each_map {
    ($t:expr, $($name:literal),+) => {
        $(reg!($t, $name, concat!($name, ", ", $name, "(n)"), concat!("The colour map ", $name, " as a matrix: n rows (256 if left out) of red, green and blue from 0 to 1."), "graphics", |_, args, _| {
            let n = if args.is_empty() { 256 } else { arg_usize(&args, 0, $name)? };
            ret(colour_rows(fiduwave_dsp::colormap::matrix($name, n)))
        });)+
    };
}

fn colour_rows(rows: Vec<[f64; 3]>) -> Value {
    let mut m = Matrix::zeros(rows.len(), 3);
    for (i, row) in rows.iter().enumerate() {
        for (k, v) in row.iter().enumerate() {
            m.set(i, k, *v);
        }
    }
    Value::Num(m)
}

/// `colormap(name)`, `colormap(matrix)`, and `M = colormap` for the current one.
fn colormap_fn(interp: &mut Interp, args: Vec<Value>, _nargout: usize) -> MlResult<Vec<Value>> {
    use fiduwave_dsp::colormap;
    // colormap(ax, map): the axes are the current ones
    let map = match args.len() {
        0 => {
            let name = interp.plots.axes().colormap.clone();
            return ret(colour_rows(colormap::matrix(&name, 256)));
        }
        1 => &args[0],
        _ => &args[args.len() - 1],
    };
    let name = match map {
        Value::Num(m) if m.cols == 3 && m.rows > 0 => {
            let rows: Vec<[f64; 3]> = (0..m.rows).map(|i| [m.get(i, 0), m.get(i, 1), m.get(i, 2)]).collect();
            if rows.iter().flatten().any(|v| !(0.0..=1.0).contains(v)) {
                return Err(MlError::new("MATLAB:colormap", "the colours of a map must lie between 0 and 1"));
            }
            colormap::name_of(&rows)
        }
        Value::Num(_) => return Err(MlError::new("MATLAB:colormap", "a colour map is a name or a matrix with three columns: red, green and blue")),
        other => {
            let name = other.to_text()?.to_ascii_lowercase();
            if !colormap::known(&name) {
                return Err(MlError::new("MATLAB:colormap", format!("'{name}' is not a colour map. Choose one of: {}.", colormap::NAMES.join(", "))));
            }
            name
        }
    };
    interp.plots.axes().colormap = name;
    interp.plots.touch();
    Ok(Vec::new())
}

/// A series handle: 1000 * (axes index + 1) + series index + 1.
fn handle(axes: usize, series: usize) -> Value {
    Value::scalar((1000 * (axes + 1) + series + 1) as f64)
}

fn style_from_options(series: &mut SeriesDoc, opts: &[(String, Value)]) -> MlResult<()> {
    for (k, v) in opts {
        match k.as_str() {
            "linewidth" => series.width = v.to_f64()? as f32,
            "markersize" => series.marker_size = v.to_f64()? as f32,
            "color" | "markeredgecolor" | "markerfacecolor" | "facecolor" | "edgecolor" => {
                if k == "color" || k == "facecolor" {
                    series.color = color_of(v)?;
                }
            }
            "marker" => series.marker = v.to_text()?,
            "linestyle" => {
                let s = v.to_text()?;
                series.line = match s.as_str() {
                    "--" => "dashed".into(),
                    ":" => "dotted".into(),
                    "-." => "dashdot".into(),
                    "none" => "none".into(),
                    _ => "solid".into(),
                };
            }
            "displayname" => series.name = v.to_text()?,
            _ => {}
        }
    }
    Ok(())
}

fn color_of(v: &Value) -> MlResult<Option<[u8; 3]>> {
    match v {
        Value::Str(s) => Ok(parse_color_name(s).or_else(|| parse_linespec(s).and_then(|(c, _, _)| c))),
        Value::Num(m) if m.numel() == 3 => {
            Ok(Some([(m.re[0].clamp(0.0, 1.0) * 255.0) as u8, (m.re[1].clamp(0.0, 1.0) * 255.0) as u8, (m.re[2].clamp(0.0, 1.0) * 255.0) as u8]))
        }
        _ => Ok(None),
    }
}

/// Split plotting arguments into (data groups with their line specs, options).
fn split_plot_args(args: &[Value]) -> MlResult<(Vec<(Option<Matrix>, Matrix, Option<String>)>, Vec<(String, Value)>)> {
    let mut groups: Vec<(Option<Matrix>, Matrix, Option<String>)> = Vec::new();
    let mut i = 0;
    while i < args.len() {
        match &args[i] {
            Value::Str(s) => {
                // a line spec after a group, or the start of the options
                if parse_linespec(s).is_some()
                    && i + 1 < args.len()
                    && !matches!(args.get(i + 1), Some(Value::Str(_)) if parse_linespec(s).is_none())
                    && groups.last().map(|g| g.2.is_none()).unwrap_or(false)
                {
                    if let Some(g) = groups.last_mut() {
                        g.2 = Some(s.clone());
                    }
                    i += 1;
                    continue;
                }
                if parse_linespec(s).is_some() && i + 1 == args.len() {
                    if let Some(g) = groups.last_mut() {
                        g.2 = Some(s.clone());
                    }
                    i += 1;
                    continue;
                }
                break;
            }
            v => {
                let a = v.to_matrix()?;
                let next_numeric = matches!(args.get(i + 1), Some(Value::Num(_)));
                if next_numeric {
                    let b = args[i + 1].to_matrix()?;
                    groups.push((Some(a), b, None));
                    i += 2;
                } else {
                    groups.push((None, a, None));
                    i += 1;
                }
                // optional line spec
                if let Some(Value::Str(s)) = args.get(i) {
                    if parse_linespec(s).is_some() {
                        if let Some(g) = groups.last_mut() {
                            g.2 = Some(s.clone());
                        }
                        i += 1;
                    }
                }
            }
        }
    }
    let opts = super::options(args, i);
    Ok((groups, opts))
}

/// Expand a (x, Y) group into one (x, y) pair per column of Y.
fn columns_of(x: Option<&Matrix>, y: &Matrix) -> Vec<(Vec<f64>, Vec<f64>)> {
    if y.is_vector() || y.numel() <= 1 {
        let yv = y.re.clone();
        let xv = match x {
            Some(xm) => xm.re.clone(),
            None => (1..=yv.len()).map(|k| k as f64).collect(),
        };
        return vec![(xv, yv)];
    }
    (0..y.cols)
        .map(|j| {
            let yv = y.column(j);
            let xv = match x {
                Some(xm) if xm.is_vector() => xm.re.clone(),
                Some(xm) if xm.cols == y.cols => xm.column(j),
                _ => (1..=yv.len()).map(|k| k as f64).collect(),
            };
            (xv, yv)
        })
        .collect()
}

fn add_series(interp: &mut Interp, kind: SeriesKindDoc, args: &[Value], default_marker: Option<&str>) -> MlResult<Vec<Value>> {
    let (groups, opts) = split_plot_args(args)?;
    if groups.is_empty() {
        return Err(MlError::new("MATLAB:plot:noData", "plot: no data to plot."));
    }
    let axes = interp.plots.axes();
    axes.prepare_for_plot();
    let right = axes.right_axis_active;
    let mut handles = Vec::new();
    for (x, y, spec) in &groups {
        let (color_spec, line_spec, marker_spec) = spec.as_deref().and_then(parse_linespec).unwrap_or((None, None, None));
        for (xv, yv) in columns_of(x.as_ref(), y) {
            let mut s = SeriesDoc::new(kind.clone(), xv, yv);
            s.color = Some(color_spec.unwrap_or_else(|| axes.next_color()));
            if let Some(m) = default_marker {
                s.marker = m.into();
            }
            if let Some(m) = &marker_spec {
                s.marker = m.clone();
                if line_spec.is_none() {
                    s.line = "none".into();
                }
            }
            if let Some(l) = &line_spec {
                s.line = l.clone();
            }
            s.right_axis = right;
            style_from_options(&mut s, &opts)?;
            axes.series.push(s);
            handles.push(axes.series.len() - 1);
        }
    }
    let ax_index = {
        let fig = interp.plots.figure();
        fig.current_axes
    };
    interp.plots.touch();
    Ok(handles.into_iter().map(|h| handle(ax_index, h)).take(1).collect())
}

fn grid_from_args(args: &[Value]) -> MlResult<(GridDoc, usize)> {
    // Z alone, or X, Y, Z (vectors or matrices)
    let first = args.first().ok_or_else(|| MlError::new("MATLAB:surf:noData", "A matrix is required."))?;
    let num_count = args.iter().take_while(|a| matches!(a, Value::Num(_))).count();
    if num_count >= 3 {
        let x = arg_mat(args, 0, "surf")?;
        let y = arg_mat(args, 1, "surf")?;
        let z = arg_mat(args, 2, "surf")?;
        let xs: Vec<f64> = if x.is_vector() { x.re.clone() } else { (0..x.cols).map(|j| x.get(0, j)).collect() };
        let ys: Vec<f64> = if y.is_vector() { y.re.clone() } else { (0..y.rows).map(|i| y.get(i, 0)).collect() };
        let data: Vec<f64> = z.to_rows().into_iter().flatten().collect();
        return Ok((GridDoc { rows: z.rows, cols: z.cols, data, x: xs, y: ys }, 3));
    }
    let z = first.to_matrix()?;
    let data: Vec<f64> = z.to_rows().into_iter().flatten().collect();
    Ok((GridDoc { rows: z.rows, cols: z.cols, data, x: (1..=z.cols).map(|k| k as f64).collect(), y: (1..=z.rows).map(|k| k as f64).collect() }, 1))
}

fn surface_fn(interp: &mut Interp, args: Vec<Value>, mode: &str) -> MlResult<Vec<Value>> {
    let (grid, used) = grid_from_args(&args)?;
    let opts = super::options(&args, used);
    let axes = interp.plots.axes();
    axes.prepare_for_plot();
    match mode {
        "contour" | "contourf" => {
            axes.image = Some(grid);
            axes.mode3d = "contour".into();
            axes.contour_filled = mode == "contourf";
            if let Some(Value::Num(m)) = args.get(used) {
                if m.numel() == 1 {
                    axes.contour_levels = vec![m.re[0]];
                } else {
                    axes.contour_levels = m.re.clone();
                }
            }
            axes.view = None;
        }
        "imagesc" | "image" | "pcolor" => {
            axes.image = Some(grid);
            axes.mode3d = "image".into();
            axes.contour_filled = false;
            axes.view = None;
        }
        _ => {
            axes.surface = Some(grid);
            axes.mode3d = mode.to_string();
            if axes.view.is_none() {
                axes.view = Some((-37.5, 30.0));
            }
        }
    }
    for (k, v) in opts {
        if k == "edgecolor" || k == "linestyle" {
            let _ = v;
        }
    }
    interp.plots.touch();
    Ok(vec![handle(0, 0)])
}

/// Used by functions that plot when no output is requested (pwelch, freqz, ...).
pub fn quick_plot(interp: &mut Interp, x: Vec<f64>, y: Vec<f64>, xlabel: &str, ylabel: &str, title: &str) {
    let axes = interp.plots.axes();
    axes.prepare_for_plot();
    let mut s = SeriesDoc::new(SeriesKindDoc::Line, x, y);
    s.color = Some(axes.next_color());
    axes.series.push(s);
    axes.xlabel = xlabel.into();
    axes.ylabel = ylabel.into();
    axes.title = title.into();
    axes.grid = true;
    interp.plots.touch();
}

pub fn quick_image(interp: &mut Interp, data: Vec<f64>, rows: usize, cols: usize, x: Vec<f64>, y: Vec<f64>, xlabel: &str, ylabel: &str, title: &str) {
    let axes = interp.plots.axes();
    axes.prepare_for_plot();
    axes.image = Some(GridDoc { rows, cols, data, x, y });
    axes.xlabel = xlabel.into();
    axes.ylabel = ylabel.into();
    axes.title = title.into();
    axes.colorbar = true;
    interp.plots.touch();
}

/// Pole-zero plot: unit circle, zeros as circles, poles as crosses.
pub fn quick_pole_zero(interp: &mut Interp, zeros: &[Complex64], poles: &[Complex64]) {
    let axes = interp.plots.axes();
    axes.prepare_for_plot();
    let n = 256;
    let circle_x: Vec<f64> = (0..=n).map(|k| (2.0 * std::f64::consts::PI * k as f64 / n as f64).cos()).collect();
    let circle_y: Vec<f64> = (0..=n).map(|k| (2.0 * std::f64::consts::PI * k as f64 / n as f64).sin()).collect();
    let mut circle = SeriesDoc::new(SeriesKindDoc::Line, circle_x, circle_y);
    circle.color = Some([128, 128, 128]);
    circle.line = "dotted".into();
    circle.width = 1.0;
    axes.series.push(circle);
    let mut z = SeriesDoc::new(SeriesKindDoc::Scatter, zeros.iter().map(|c| c.re).collect(), zeros.iter().map(|c| c.im).collect());
    z.marker = "o".into();
    z.marker_size = 6.0;
    z.name = "Zeros".into();
    z.color = Some(DEFAULT_COLORS[0]);
    axes.series.push(z);
    let mut p = SeriesDoc::new(SeriesKindDoc::Scatter, poles.iter().map(|c| c.re).collect(), poles.iter().map(|c| c.im).collect());
    p.marker = "x".into();
    p.marker_size = 7.0;
    p.name = "Poles".into();
    p.color = Some(DEFAULT_COLORS[1]);
    axes.series.push(p);
    axes.xlabel = "Real Part".into();
    axes.ylabel = "Imaginary Part".into();
    axes.grid = true;
    axes.equal = true;
    axes.legend_on = true;
    interp.plots.touch();
}

pub fn quick_subplots(interp: &mut Interp, panels: Vec<(Vec<f64>, Vec<f64>, String, String, String)>) {
    let n = panels.len();
    for (k, (x, y, xl, yl, title)) in panels.into_iter().enumerate() {
        interp.plots.subplot(n, 1, k + 1);
        quick_plot(interp, x, y, &xl, &yl, &title);
    }
}

fn parse_subplot(args: &[Value]) -> MlResult<(usize, usize, usize)> {
    need(args, 1, "subplot")?;
    if args.len() == 1 {
        let code = arg_usize(args, 0, "subplot")?;
        if code >= 111 {
            return Ok((code / 100, (code / 10) % 10, code % 10));
        }
        return Err(MlError::new("MATLAB:subplot", "subplot needs (rows, cols, index) or a three-digit code such as 211."));
    }
    let m = arg_usize(args, 0, "subplot")?;
    let n = arg_usize(args, 1, "subplot")?;
    let p = match args.get(2) {
        Some(v) => v.to_vec()?.first().copied().unwrap_or(1.0) as usize,
        None => 1,
    };
    Ok((m, n, p))
}

fn legend_fn(interp: &mut Interp, args: Vec<Value>, _n: usize) -> MlResult<Vec<Value>> {
    let mut names: Vec<String> = Vec::new();
    let mut show = true;
    for a in &args {
        match a {
            Value::Str(s) => match s.to_ascii_lowercase().as_str() {
                "off" | "hide" => show = false,
                "show" | "on" | "boxoff" | "boxon" => {}
                "location" | "orientation" | "fontsize" | "interpreter" | "numcolumns" => break,
                _ => names.push(s.clone()),
            },
            Value::Cell(c) => {
                for v in &c.items {
                    names.push(v.to_text()?);
                }
            }
            _ => {}
        }
    }
    let axes = interp.plots.axes();
    axes.legend_on = show;
    if !names.is_empty() {
        for (s, n) in axes.series.iter_mut().zip(&names) {
            s.name = n.clone();
        }
        axes.legend = Some(names);
    }
    interp.plots.touch();
    Ok(Vec::new())
}

fn axis_fn(interp: &mut Interp, args: Vec<Value>, _n: usize) -> MlResult<Vec<Value>> {
    let axes = interp.plots.axes();
    for a in &args {
        match a {
            Value::Str(s) => match s.to_ascii_lowercase().as_str() {
                "equal" | "square" | "image" => axes.equal = true,
                "normal" => axes.equal = false,
                "off" => axes.axis_off = true,
                "on" => axes.axis_off = false,
                "tight" | "auto" | "padded" => {
                    axes.xlim = None;
                    axes.ylim = None;
                }
                _ => {}
            },
            Value::Num(m) if m.numel() >= 4 => {
                axes.xlim = Some((m.re[0], m.re[1]));
                axes.ylim = Some((m.re[2], m.re[3]));
            }
            _ => {}
        }
    }
    interp.plots.touch();
    Ok(Vec::new())
}

fn limits(args: &[Value]) -> MlResult<Option<(f64, f64)>> {
    match args.first() {
        Some(Value::Num(m)) if m.numel() >= 2 => Ok(Some((m.re[0], m.re[1]))),
        Some(Value::Str(s)) if s.eq_ignore_ascii_case("auto") || s.eq_ignore_ascii_case("tight") => Ok(None),
        _ => Ok(None),
    }
}

fn histogram_fn(interp: &mut Interp, args: Vec<Value>, _n: usize) -> MlResult<Vec<Value>> {
    need(&args, 1, "histogram")?;
    let x = arg_vec(&args, 0, "histogram")?;
    let finite: Vec<f64> = x.iter().copied().filter(|v| v.is_finite()).collect();
    let opt_start = if matches!(args.get(1), Some(Value::Num(_))) { 2 } else { 1 };
    let edges: Vec<f64> = match args.get(1) {
        Some(Value::Num(m)) if m.numel() > 1 => m.re.clone(),
        Some(Value::Num(m)) if m.numel() == 1 => fiduwave_dsp::distributions::histcounts(&finite, m.re[0] as usize, "count").0,
        _ => {
            let bins = fiduwave_dsp::distributions::bin_count(&finite, "auto");
            fiduwave_dsp::distributions::histcounts(&finite, bins, "count").0
        }
    };
    let opts = super::options(&args, opt_start);
    let normalization =
        opts.iter().find(|(k, _)| k == "normalization").and_then(|(_, v)| v.as_str().map(|s| s.to_lowercase())).unwrap_or_else(|| "count".into());
    let nb = edges.len().saturating_sub(1);
    let mut counts = vec![0.0; nb];
    for v in &finite {
        if nb == 0 {
            break;
        }
        let k = edges.partition_point(|e| *e <= *v);
        let bin = if *v == edges[nb] {
            nb - 1
        } else if k == 0 || k > nb {
            continue;
        } else {
            k - 1
        };
        counts[bin] += 1.0;
    }
    let total: f64 = counts.iter().sum();
    let counts: Vec<f64> = match normalization.as_str() {
        "probability" => counts.iter().map(|c| c / total.max(1.0)).collect(),
        "pdf" => counts.iter().enumerate().map(|(k, c)| c / (total.max(1.0) * (edges[k + 1] - edges[k]))).collect(),
        _ => counts,
    };
    let centres: Vec<f64> = edges.windows(2).map(|w| 0.5 * (w[0] + w[1])).collect();
    let widths: Vec<f64> = edges.windows(2).map(|w| w[1] - w[0]).collect();
    let axes = interp.plots.axes();
    axes.prepare_for_plot();
    let mut s = SeriesDoc::new(SeriesKindDoc::Histogram, centres, counts);
    s.extra = widths;
    s.color = Some(axes.next_color());
    style_from_options(&mut s, &opts)?;
    axes.series.push(s);
    interp.plots.touch();
    Ok(vec![handle(0, 0)])
}

fn boxplot_fn(interp: &mut Interp, args: Vec<Value>, _n: usize) -> MlResult<Vec<Value>> {
    need(&args, 1, "boxplot")?;
    let m = arg_mat(&args, 0, "boxplot")?;
    let labels: Vec<String> = match args.get(1) {
        Some(Value::Cell(c)) => c.items.iter().map(|v| v.to_text()).collect::<MlResult<Vec<_>>>()?,
        Some(Value::Num(g)) if g.numel() == m.numel() => {
            // boxplot(x, group)
            let mut labs: Vec<f64> = g.re.clone();
            labs.sort_by(|a, b| a.by_value(b));
            labs.dedup();
            let axes = interp.plots.axes();
            axes.prepare_for_plot();
            let mut x = Vec::new();
            let mut y = Vec::new();
            for (gi, l) in labs.iter().enumerate() {
                for (v, gg) in m.re.iter().zip(&g.re) {
                    if gg == l {
                        x.push(gi as f64 + 1.0);
                        y.push(*v);
                    }
                }
            }
            let mut s = SeriesDoc::new(SeriesKindDoc::BoxPlot, x, y);
            s.labels = labs.iter().map(|l| crate::format::fmt_scalar(*l, false)).collect();
            s.color = Some(axes.next_color());
            axes.series.push(s);
            interp.plots.touch();
            return Ok(vec![handle(0, 0)]);
        }
        _ => (1..=m.cols.max(1)).map(|k| k.to_string()).collect(),
    };
    let axes = interp.plots.axes();
    axes.prepare_for_plot();
    let mut x = Vec::new();
    let mut y = Vec::new();
    let groups: Vec<Vec<f64>> = if m.is_vector() { vec![m.re.clone()] } else { (0..m.cols).map(|j| m.column(j)).collect() };
    for (gi, g) in groups.iter().enumerate() {
        for v in g {
            x.push(gi as f64 + 1.0);
            y.push(*v);
        }
    }
    let mut s = SeriesDoc::new(SeriesKindDoc::BoxPlot, x, y);
    s.labels = labels;
    s.color = Some(axes.next_color());
    axes.series.push(s);
    interp.plots.touch();
    Ok(vec![handle(0, 0)])
}

/// Places of marks from a vector; text such as 'auto' gives the choice back to the program.
fn tick_places(v: &Value) -> MlResult<Option<Vec<f64>>> {
    match v {
        Value::Str(_) => Ok(None),
        v => Ok(Some(v.to_matrix()?.re)),
    }
}

/// Names of marks from a cell of texts, one text or numbers.
fn tick_names(v: &Value) -> MlResult<Option<Vec<String>>> {
    Ok(match v {
        Value::Str(s) if s == "auto" => None,
        Value::Str(s) => Some(vec![s.clone()]),
        Value::Cell(c) => Some(c.items.iter().map(|v| v.to_text()).collect::<MlResult<Vec<_>>>()?),
        v => Some(v.to_matrix()?.re.iter().map(|x| crate::format::format_g(*x, 5)).collect()),
    })
}

fn ticks_fn(interp: &mut Interp, args: Vec<Value>, which: fn(&mut AxesDoc) -> &mut TicksDoc) -> MlResult<Vec<Value>> {
    let ticks = which(interp.plots.axes());
    let Some(v) = args.first() else {
        return ret(Value::row(ticks.at.clone().unwrap_or_default()));
    };
    ticks.at = tick_places(v)?;
    interp.plots.touch();
    Ok(Vec::new())
}

fn tick_names_fn(interp: &mut Interp, args: Vec<Value>, which: fn(&mut AxesDoc) -> &mut TicksDoc) -> MlResult<Vec<Value>> {
    let ticks = which(interp.plots.axes());
    let Some(v) = args.first() else {
        return ret(Value::Cell(crate::Cell::row(ticks.names.iter().flatten().map(|n| Value::str(n)).collect())));
    };
    ticks.names = tick_names(v)?;
    interp.plots.touch();
    Ok(Vec::new())
}

fn set_fn(interp: &mut Interp, args: Vec<Value>, _n: usize) -> MlResult<Vec<Value>> {
    need(&args, 1, "set")?;
    let h = args[0].to_f64().unwrap_or(0.0) as usize;
    let opts = super::options(&args, 1);
    let axes = interp.plots.axes();
    if h >= 1000 {
        let series_index = (h % 1000).saturating_sub(1);
        if let Some(s) = axes.series.get_mut(series_index) {
            style_from_options(s, &opts)?;
        }
    } else {
        for (k, v) in &opts {
            match k.as_str() {
                "xlim" => axes.xlim = limits(std::slice::from_ref(v))?,
                "ylim" => axes.ylim = limits(std::slice::from_ref(v))?,
                "zlim" => axes.zlim = limits(std::slice::from_ref(v))?,
                "xtick" => axes.xticks.at = tick_places(v)?,
                "ytick" => axes.yticks.at = tick_places(v)?,
                "xticklabel" | "xticklabels" => axes.xticks.names = tick_names(v)?,
                "yticklabel" | "yticklabels" => axes.yticks.names = tick_names(v)?,
                "xscale" => axes.xlog = v.as_str().map(|s| s == "log").unwrap_or(false),
                "yscale" => axes.ylog = v.as_str().map(|s| s == "log").unwrap_or(false),
                "xgrid" | "ygrid" => axes.grid = v.as_str().map(|s| s == "on").unwrap_or(false),
                "title" => axes.title = v.to_text()?,
                _ => {}
            }
        }
    }
    interp.plots.touch();
    Ok(Vec::new())
}

pub fn register(t: &mut Vec<Builtin>) {
    reg!(t, "figure", "figure, figure(n), figure('Name', 'title')", "Create or select a figure.", "graphics", |interp, args, nargout| {
        match args.first() {
            Some(Value::Num(m)) if m.numel() == 1 => interp.plots.select_figure(m.re[0] as usize),
            _ => {
                interp.plots.new_figure();
            }
        }
        let opts = super::options(&args, if matches!(args.first(), Some(Value::Num(_))) { 1 } else { 0 });
        for (k, v) in opts {
            if k == "name" {
                interp.plots.figure().name = v.to_text()?;
            }
        }
        let n = interp.plots.figure().number;
        if nargout >= 1 {
            return ret(Value::scalar(n as f64));
        }
        Ok(Vec::new())
    });
    reg!(t, "gcf", "gcf", "The current figure number.", "graphics", |interp, _, _| ret(Value::scalar(interp.plots.figure().number as f64)));
    reg!(t, "gca", "gca", "A handle to the current axes.", "graphics", |interp, _, _| {
        interp.plots.axes();
        ret(Value::scalar(interp.plots.figure().current_axes as f64 + 1.0))
    });
    reg!(t, "clf", "clf", "Clear the current figure.", "graphics", |interp, _, _| {
        interp.plots.clear_figure();
        Ok(Vec::new())
    });
    reg!(t, "cla", "cla", "Clear the current axes.", "graphics", |interp, _, _| {
        let a = interp.plots.axes();
        let (r, c, i) = (a.rows, a.cols, a.index);
        *a = AxesDoc::new(r, c, i);
        interp.plots.touch();
        Ok(Vec::new())
    });
    reg!(t, "close", "close, close all, close(n)", "Close figures.", "graphics", |interp, args, _| {
        match args.first() {
            Some(Value::Str(s)) if s.eq_ignore_ascii_case("all") => interp.plots.close_all(),
            Some(Value::Num(m)) if m.numel() == 1 => {
                let n = m.re[0] as usize;
                interp.plots.figures.retain(|f| f.number != n);
                interp.plots.current = if interp.plots.figures.is_empty() { None } else { Some(interp.plots.figures.len() - 1) };
                interp.plots.touch();
            }
            _ => interp.plots.close_current(),
        }
        Ok(Vec::new())
    });
    reg!(t, "hold", "hold on, hold off, hold all", "Keep existing series when plotting again.", "graphics", |interp, args, _| {
        let mode = opt_str(&args, 0).unwrap_or_default().to_ascii_lowercase();
        let a = interp.plots.axes();
        a.hold = match mode.as_str() {
            "on" | "all" => true,
            "off" => false,
            _ => !a.hold,
        };
        Ok(Vec::new())
    });
    reg!(t, "subplot", "subplot(m, n, p), subplot(mnp)", "Select a tile of a grid of axes.", "graphics", |interp, args, nargout| {
        let (m, n, p) = parse_subplot(&args)?;
        interp.plots.subplot(m, n, p);
        if nargout >= 1 {
            return ret(Value::scalar(p as f64));
        }
        Ok(Vec::new())
    });
    reg!(t, "tiledlayout", "tiledlayout(m, n)", "Prepare an m-by-n grid for nexttile.", "graphics", |interp, args, _| {
        let m = arg_usize(&args, 0, "tiledlayout")?;
        let n = arg_usize(&args, 1, "tiledlayout")?;
        let fig = interp.plots.figure();
        fig.axes.clear();
        fig.axes.push(AxesDoc::new(m, n, 0));
        fig.current_axes = 0;
        Ok(Vec::new())
    });
    reg!(t, "nexttile", "nexttile", "Move to the next tile of a tiledlayout.", "graphics", |interp, _, _| {
        let fig = interp.plots.figure();
        let (m, n) = fig.axes.first().map(|a| (a.rows, a.cols)).unwrap_or((1, 1));
        let next = fig.axes.iter().map(|a| a.index).max().unwrap_or(0) + 1;
        fig.axes.retain(|a| a.index != 0);
        interp.plots.subplot(m, n, next);
        Ok(Vec::new())
    });
    reg!(
        t,
        "plot",
        "plot(y), plot(x, y), plot(x, y, 'r--o'), plot(x1, y1, x2, y2), plot(..., 'LineWidth', 2)",
        "2-D line plot.",
        "graphics",
        |interp, args, _| add_series(interp, SeriesKindDoc::Line, &args, None)
    );
    reg!(t, "plot3", "plot3(x, y, z)", "3-D line plot.", "graphics", |interp, args, _| {
        need(&args, 3, "plot3")?;
        let x = arg_vec(&args, 0, "plot3")?;
        let y = arg_vec(&args, 1, "plot3")?;
        let z = arg_vec(&args, 2, "plot3")?;
        let spec = opt_str(&args, 3).and_then(|s| parse_linespec(&s));
        let opts = super::options(&args, 3);
        let axes = interp.plots.axes();
        axes.prepare_for_plot();
        let mut s = SeriesDoc::new(SeriesKindDoc::Line3, x, y);
        s.z = z;
        s.color = Some(spec.and_then(|(c, _, _)| c).unwrap_or_else(|| axes.next_color()));
        style_from_options(&mut s, &opts)?;
        axes.series.push(s);
        if axes.view.is_none() {
            axes.view = Some((-37.5, 30.0));
        }
        axes.mode3d = "line".into();
        interp.plots.touch();
        Ok(vec![handle(0, 0)])
    });
    reg!(t, "scatter", "scatter(x, y), scatter(x, y, size, color)", "Scatter plot.", "graphics", |interp, args, _| {
        need(&args, 2, "scatter")?;
        let x = arg_mat(&args, 0, "scatter")?;
        let y = arg_mat(&args, 1, "scatter")?;
        let mut rest: Vec<Value> = vec![Value::Num(x), Value::Num(y)];
        let mut size = None;
        let mut color = None;
        let mut i = 2;
        if let Some(Value::Num(m)) = args.get(i) {
            if m.numel() <= 1 {
                size = m.re.first().copied();
            }
            i += 1;
            if let Some(v) = args.get(i) {
                if !matches!(v, Value::Str(s) if s.len() > 1 && parse_linespec(s).is_none()) {
                    color = color_of(v)?;
                    i += 1;
                }
            }
        }
        rest.extend_from_slice(&args[i.min(args.len())..]);
        let r = add_series(interp, SeriesKindDoc::Scatter, &rest, Some("o"))?;
        let axes = interp.plots.axes();
        if let Some(s) = axes.series.last_mut() {
            if let Some(sz) = size {
                s.marker_size = (sz.sqrt() / 2.0).max(1.0) as f32;
            }
            if let Some(c) = color {
                s.color = Some(c);
            }
            s.line = "none".into();
        }
        Ok(r)
    });
    reg!(t, "stem", "stem(y), stem(x, y)", "Stem plot.", "graphics", |interp, args, _| add_series(interp, SeriesKindDoc::Stem, &args, Some("o")));
    reg!(t, "stairs", "stairs(y), stairs(x, y)", "Stairstep plot.", "graphics", |interp, args, _| add_series(
        interp,
        SeriesKindDoc::Stairs,
        &args,
        None
    ));
    reg!(t, "bar", "bar(y), bar(x, y)", "Bar chart.", "graphics", |interp, args, _| add_series(interp, SeriesKindDoc::Bar, &args, None));
    reg!(t, "barh", "barh(y)", "Horizontal bar chart.", "graphics", |interp, args, _| add_series(interp, SeriesKindDoc::BarH, &args, None));
    reg!(t, "area", "area(y), area(x, y)", "Filled area plot.", "graphics", |interp, args, _| add_series(interp, SeriesKindDoc::Area, &args, None));
    reg!(t, "semilogx", "semilogx(x, y)", "Line plot with a logarithmic x axis.", "graphics", |interp, args, _| {
        let r = add_series(interp, SeriesKindDoc::Line, &args, None)?;
        interp.plots.axes().xlog = true;
        Ok(r)
    });
    reg!(t, "semilogy", "semilogy(x, y)", "Line plot with a logarithmic y axis.", "graphics", |interp, args, _| {
        let r = add_series(interp, SeriesKindDoc::Line, &args, None)?;
        interp.plots.axes().ylog = true;
        Ok(r)
    });
    reg!(t, "loglog", "loglog(x, y)", "Line plot with logarithmic axes.", "graphics", |interp, args, _| {
        let r = add_series(interp, SeriesKindDoc::Line, &args, None)?;
        let a = interp.plots.axes();
        a.xlog = true;
        a.ylog = true;
        Ok(r)
    });
    reg!(t, "errorbar", "errorbar(x, y, err)", "Line plot with error bars.", "graphics", |interp, args, _| {
        need(&args, 2, "errorbar")?;
        let (x, y, e, rest) = if args.len() >= 3 && matches!(args[2], Value::Num(_)) {
            (arg_vec(&args, 0, "errorbar")?, arg_vec(&args, 1, "errorbar")?, arg_vec(&args, 2, "errorbar")?, 3)
        } else {
            let y = arg_vec(&args, 0, "errorbar")?;
            ((1..=y.len()).map(|k| k as f64).collect(), y, arg_vec(&args, 1, "errorbar")?, 2)
        };
        let spec = opt_str(&args, rest).and_then(|s| parse_linespec(&s));
        let opts = super::options(&args, rest);
        let axes = interp.plots.axes();
        axes.prepare_for_plot();
        let mut s = SeriesDoc::new(SeriesKindDoc::ErrorBar, x, y);
        s.extra = e;
        s.color = Some(spec.and_then(|(c, _, _)| c).unwrap_or_else(|| axes.next_color()));
        style_from_options(&mut s, &opts)?;
        axes.series.push(s);
        interp.plots.touch();
        Ok(vec![handle(0, 0)])
    });
    reg!(t, "histogram", "histogram(x), histogram(x, nbins), histogram(x, edges, 'Normalization', 'pdf')", "Histogram.", "graphics", histogram_fn);
    reg!(t, "hist", "hist(x), hist(x, nbins)", "Histogram (older interface).", "graphics", histogram_fn);
    reg!(t, "boxplot", "boxplot(X), boxplot(x, group), boxplot(X, labels)", "Box plot, one box per column or group.", "graphics", boxplot_fn);
    reg!(t, "pie", "pie(x), pie(x, labels)", "Pie chart.", "graphics", |interp, args, _| {
        need(&args, 1, "pie")?;
        let x = arg_vec(&args, 0, "pie")?;
        let labels: Vec<String> = match args.get(1) {
            Some(Value::Cell(c)) => c.items.iter().map(|v| v.to_text()).collect::<MlResult<Vec<_>>>()?,
            _ => Vec::new(),
        };
        let axes = interp.plots.axes();
        axes.prepare_for_plot();
        let mut s = SeriesDoc::new(SeriesKindDoc::Pie, (1..=x.len()).map(|k| k as f64).collect(), x);
        s.labels = labels;
        axes.series.push(s);
        axes.axis_off = true;
        axes.equal = true;
        interp.plots.touch();
        Ok(vec![handle(0, 0)])
    });
    reg!(t, "polarplot", "polarplot(theta, rho)", "Polar line plot.", "graphics", |interp, args, _| {
        let r = add_series(interp, SeriesKindDoc::Line, &args, None)?;
        let a = interp.plots.axes();
        a.polar = true;
        a.equal = true;
        Ok(r)
    });
    reg!(t, "polar", "polar(theta, rho)", "Polar line plot.", "graphics", |interp, args, _| {
        let r = add_series(interp, SeriesKindDoc::Line, &args, None)?;
        let a = interp.plots.axes();
        a.polar = true;
        a.equal = true;
        Ok(r)
    });
    reg!(t, "quiver", "quiver(x, y, u, v)", "Arrow plot.", "graphics", |interp, args, _| {
        need(&args, 4, "quiver")?;
        let x = arg_vec(&args, 0, "quiver")?;
        let y = arg_vec(&args, 1, "quiver")?;
        let u = arg_vec(&args, 2, "quiver")?;
        let v = arg_vec(&args, 3, "quiver")?;
        let axes = interp.plots.axes();
        axes.prepare_for_plot();
        let mut s = SeriesDoc::new(SeriesKindDoc::Quiver, x, y);
        s.z = u;
        s.extra = v;
        s.color = Some(axes.next_color());
        axes.series.push(s);
        interp.plots.touch();
        Ok(vec![handle(0, 0)])
    });
    reg!(t, "compass", "compass(u, v)", "Arrows from the origin.", "graphics", |interp, args, _| {
        need(&args, 2, "compass")?;
        let u = arg_vec(&args, 0, "compass")?;
        let v = arg_vec(&args, 1, "compass")?;
        let n = u.len();
        let axes = interp.plots.axes();
        axes.prepare_for_plot();
        let mut s = SeriesDoc::new(SeriesKindDoc::Quiver, vec![0.0; n], vec![0.0; n]);
        s.z = u;
        s.extra = v;
        s.color = Some(axes.next_color());
        axes.series.push(s);
        axes.equal = true;
        interp.plots.touch();
        Ok(vec![handle(0, 0)])
    });
    reg!(t, "surf", "surf(Z), surf(X, Y, Z)", "Surface plot.", "graphics", |interp, args, _| surface_fn(interp, args, "surf"));
    reg!(t, "surface", "surface(Z)", "Surface plot.", "graphics", |interp, args, _| surface_fn(interp, args, "surf"));
    reg!(t, "mesh", "mesh(Z), mesh(X, Y, Z)", "Wireframe surface plot.", "graphics", |interp, args, _| surface_fn(interp, args, "mesh"));
    reg!(t, "contour", "contour(Z), contour(X, Y, Z, n)", "Contour plot.", "graphics", |interp, args, _| surface_fn(interp, args, "contour"));
    reg!(t, "contourf", "contourf(Z), contourf(X, Y, Z, n)", "Filled contour plot.", "graphics", |interp, args, _| surface_fn(
        interp, args, "contourf"
    ));
    reg!(t, "imagesc", "imagesc(C), imagesc(x, y, C)", "Scaled colour image of a matrix.", "graphics", |interp, args, _| surface_fn(
        interp, args, "imagesc"
    ));
    reg!(t, "image", "image(C)", "Colour image of a matrix.", "graphics", |interp, args, _| surface_fn(interp, args, "image"));
    reg!(t, "pcolor", "pcolor(C)", "Pseudocolour plot.", "graphics", |interp, args, _| surface_fn(interp, args, "pcolor"));
    reg!(t, "imshow", "imshow(C)", "Show a matrix as an image.", "graphics", |interp, args, _| {
        let r = surface_fn(interp, args, "image")?;
        let a = interp.plots.axes();
        a.axis_off = true;
        a.equal = true;
        Ok(r)
    });
    reg!(t, "colorbar", "colorbar", "Show the colour scale.", "graphics", |interp, args, _| {
        let off = matches!(args.first(), Some(Value::Str(s)) if s.eq_ignore_ascii_case("off"));
        interp.plots.axes().colorbar = !off;
        interp.plots.touch();
        Ok(Vec::new())
    });
    reg!(
        t,
        "colormap",
        "colormap(name), colormap(M), M = colormap",
        "Colour map of the axes: a name such as parula, turbo, jet, hot, gray or viridis, or a matrix with one colour (red, green, blue) per row.",
        "graphics",
        colormap_fn
    );
    for_each_map!(
        t, "parula", "turbo", "jet", "hot", "gray", "bone", "copper", "pink", "cool", "hsv", "spring", "summer", "autumn", "winter", "viridis",
        "magma", "inferno", "plasma", "cividis"
    );
    reg!(t, "lines", "lines(n)", "The colours that successive lines get, as a matrix with one colour per row.", "graphics", |_, args, _| {
        // the documented values, of which `DEFAULT_COLORS` are the nearest whole numbers
        const COLOURS: [[f64; 3]; 7] = [
            [0.0, 0.447, 0.741],
            [0.85, 0.325, 0.098],
            [0.929, 0.694, 0.125],
            [0.494, 0.184, 0.556],
            [0.466, 0.674, 0.188],
            [0.301, 0.745, 0.933],
            [0.635, 0.078, 0.184],
        ];
        let n = if args.is_empty() { COLOURS.len() } else { arg_usize(&args, 0, "lines")? };
        ret(colour_rows((0..n).map(|i| COLOURS[i % COLOURS.len()]).collect()))
    });
    reg!(t, "caxis", "caxis([lo hi])", "Colour limits.", "graphics", |interp, args, _| {
        let l = limits(&args)?;
        interp.plots.axes().clim = l;
        Ok(Vec::new())
    });
    reg!(t, "clim", "clim([lo hi])", "Colour limits.", "graphics", |interp, args, _| {
        let l = limits(&args)?;
        interp.plots.axes().clim = l;
        Ok(Vec::new())
    });
    reg!(t, "title", "title('text')", "Axes title.", "graphics", |interp, args, _| {
        let s = args.first().map(|v| v.to_text()).transpose()?.unwrap_or_default();
        interp.plots.axes().title = s;
        interp.plots.touch();
        Ok(Vec::new())
    });
    reg!(t, "xlabel", "xlabel('text')", "x-axis label.", "graphics", |interp, args, _| {
        let s = args.first().map(|v| v.to_text()).transpose()?.unwrap_or_default();
        interp.plots.axes().xlabel = s;
        interp.plots.touch();
        Ok(Vec::new())
    });
    reg!(t, "ylabel", "ylabel('text')", "y-axis label.", "graphics", |interp, args, _| {
        let s = args.first().map(|v| v.to_text()).transpose()?.unwrap_or_default();
        let a = interp.plots.axes();
        if a.right_axis_active {
            a.y2label = s;
        } else {
            a.ylabel = s;
        }
        interp.plots.touch();
        Ok(Vec::new())
    });
    reg!(t, "zlabel", "zlabel('text')", "z-axis label.", "graphics", |interp, args, _| {
        let s = args.first().map(|v| v.to_text()).transpose()?.unwrap_or_default();
        interp.plots.axes().zlabel = s;
        interp.plots.touch();
        Ok(Vec::new())
    });
    reg!(t, "sgtitle", "sgtitle('text')", "Title above all subplots.", "graphics", |interp, args, _| {
        let s = args.first().map(|v| v.to_text()).transpose()?.unwrap_or_default();
        interp.plots.figure().suptitle = s;
        interp.plots.touch();
        Ok(Vec::new())
    });
    reg!(t, "suptitle", "suptitle('text')", "Title above all subplots.", "graphics", |interp, args, _| {
        let s = args.first().map(|v| v.to_text()).transpose()?.unwrap_or_default();
        interp.plots.figure().suptitle = s;
        interp.plots.touch();
        Ok(Vec::new())
    });
    reg!(t, "legend", "legend('a', 'b'), legend({'a', 'b'}), legend('show'|'off')", "Legend of the current axes.", "graphics", legend_fn);
    reg!(t, "grid", "grid on, grid off, grid minor", "Grid lines.", "graphics", |interp, args, _| {
        let mode = opt_str(&args, 0).unwrap_or_default().to_ascii_lowercase();
        let a = interp.plots.axes();
        a.grid = match mode.as_str() {
            "on" | "minor" => true,
            "off" => false,
            _ => !a.grid,
        };
        interp.plots.touch();
        Ok(Vec::new())
    });
    reg!(t, "box", "box on, box off", "Accepted; axes always have a frame.", "graphics", |_, _, _| Ok(Vec::new()));
    reg!(t, "axis", "axis([x0 x1 y0 y1]), axis equal|tight|off|square", "Axis limits and appearance.", "graphics", axis_fn);
    reg!(t, "xlim", "xlim([a b])", "x-axis limits.", "graphics", |interp, args, nargout| {
        if args.is_empty() || nargout >= 1 {
            let a = interp.plots.axes();
            return ret(a.xlim.map(|(x0, x1)| Value::row(vec![x0, x1])).unwrap_or_else(|| Value::row(vec![0.0, 1.0])));
        }
        let l = limits(&args)?;
        interp.plots.axes().xlim = l;
        interp.plots.touch();
        Ok(Vec::new())
    });
    reg!(t, "ylim", "ylim([a b])", "y-axis limits.", "graphics", |interp, args, nargout| {
        if args.is_empty() || nargout >= 1 {
            let a = interp.plots.axes();
            return ret(a.ylim.map(|(y0, y1)| Value::row(vec![y0, y1])).unwrap_or_else(|| Value::row(vec![0.0, 1.0])));
        }
        let l = limits(&args)?;
        interp.plots.axes().ylim = l;
        interp.plots.touch();
        Ok(Vec::new())
    });
    reg!(t, "zlim", "zlim([a b])", "Limits of the vertical axis of a 3-D plot.", "graphics", |interp, args, nargout| {
        if args.is_empty() || nargout >= 1 {
            return ret(interp.plots.axes().zlim.map(|(z0, z1)| Value::row(vec![z0, z1])).unwrap_or_else(|| Value::row(vec![0.0, 1.0])));
        }
        let l = limits(&args)?;
        interp.plots.axes().zlim = l;
        interp.plots.touch();
        Ok(Vec::new())
    });
    reg!(t, "xticks", "xticks(v), xticks('auto'), v = xticks", "Places of the marks on the x axis.", "graphics", |interp, args, _| ticks_fn(
        interp,
        args,
        |a| &mut a.xticks
    ));
    reg!(t, "yticks", "yticks(v), yticks('auto'), v = yticks", "Places of the marks on the y axis.", "graphics", |interp, args, _| ticks_fn(
        interp,
        args,
        |a| &mut a.yticks
    ));
    reg!(
        t,
        "xticklabels",
        "xticklabels({'a', 'b'}), xticklabels('auto')",
        "Words instead of numbers at the marks of the x axis. Without xticks they belong to 1, 2, 3 and so on.",
        "graphics",
        |interp, args, _| tick_names_fn(interp, args, |a| &mut a.xticks)
    );
    reg!(
        t,
        "yticklabels",
        "yticklabels({'a', 'b'}), yticklabels('auto')",
        "Words instead of numbers at the marks of the y axis. Without yticks they belong to 1, 2, 3 and so on.",
        "graphics",
        |interp, args, _| tick_names_fn(interp, args, |a| &mut a.yticks)
    );
    reg!(t, "datetick", "datetick", "Accepted; no date axis.", "graphics", |_, _, _| Ok(Vec::new()));
    reg!(t, "text", "text(x, y, 'label')", "Text at a data position.", "graphics", |interp, args, _| {
        need(&args, 3, "text")?;
        let x = arg_f64(&args, 0, "text")?;
        let y = arg_f64(&args, 1, "text")?;
        let s = args[2].to_text()?;
        interp.plots.axes().texts.push((x, y, s));
        interp.plots.touch();
        Ok(Vec::new())
    });
    reg!(t, "xline", "xline(x), xline(x, '--', 'label')", "Vertical reference line.", "graphics", |interp, args, _| {
        let xs = arg_vec(&args, 0, "xline")?;
        let label = args.iter().skip(1).filter_map(|a| a.as_str()).find(|s| parse_linespec(s).is_none()).unwrap_or("").to_string();
        let a = interp.plots.axes();
        for x in xs {
            a.xlines.push((x, label.clone()));
        }
        interp.plots.touch();
        Ok(Vec::new())
    });
    reg!(t, "yline", "yline(y), yline(y, '--', 'label')", "Horizontal reference line.", "graphics", |interp, args, _| {
        let ys = arg_vec(&args, 0, "yline")?;
        let label = args.iter().skip(1).filter_map(|a| a.as_str()).find(|s| parse_linespec(s).is_none()).unwrap_or("").to_string();
        let a = interp.plots.axes();
        for y in ys {
            a.ylines.push((y, label.clone()));
        }
        interp.plots.touch();
        Ok(Vec::new())
    });
    reg!(t, "view", "view(az, el), view(2), view(3)", "Viewpoint of 3-D axes.", "graphics", |interp, args, _| {
        let a = interp.plots.axes();
        match args.len() {
            0 => {}
            1 => {
                let v = arg_vec(&args, 0, "view")?;
                if v.len() >= 2 {
                    a.view = Some((v[0], v[1]));
                } else if v[0] == 2.0 {
                    a.view = Some((0.0, 90.0));
                } else {
                    a.view = Some((-37.5, 30.0));
                }
            }
            _ => a.view = Some((arg_f64(&args, 0, "view")?, arg_f64(&args, 1, "view")?)),
        }
        interp.plots.touch();
        Ok(Vec::new())
    });
    reg!(t, "yyaxis", "yyaxis left, yyaxis right", "Choose the side for the following plots.", "graphics", |interp, args, _| {
        let side = opt_str(&args, 0).unwrap_or_else(|| "left".into());
        let a = interp.plots.axes();
        a.right_axis_active = side.eq_ignore_ascii_case("right");
        a.hold = true;
        Ok(Vec::new())
    });
    reg!(t, "linkaxes", "linkaxes(axes, 'x')", "Link the x axes of the subplots.", "graphics", |interp, _, _| {
        interp.plots.figure().link_x = true;
        Ok(Vec::new())
    });
    reg!(t, "set", "set(h, 'LineWidth', 2), set(gca, 'XScale', 'log')", "Set properties of a series or of the axes.", "graphics", set_fn);
    reg!(
        t,
        "get",
        "get(gca, 'XLim')",
        "Read a property of the current axes: XLim, YLim, XTick, YTick, Title, XLabel or YLabel. get(gcf, 'Number') gives the number of the figure.",
        "graphics",
        |interp, args, _| {
            let prop = opt_str(&args, 1).unwrap_or_default().to_ascii_lowercase();
            let a = interp.plots.axes();
            ret(match prop.as_str() {
                "xlim" => a.xlim.map(|(x0, x1)| Value::row(vec![x0, x1])).unwrap_or_else(Value::empty),
                "ylim" => a.ylim.map(|(y0, y1)| Value::row(vec![y0, y1])).unwrap_or_else(Value::empty),
                "xtick" => Value::row(a.xticks.at.clone().unwrap_or_default()),
                "ytick" => Value::row(a.yticks.at.clone().unwrap_or_default()),
                "xlabel" => Value::Str(a.xlabel.clone()),
                "ylabel" => Value::Str(a.ylabel.clone()),
                "title" => Value::Str(a.title.clone()),
                "number" => Value::scalar(interp.plots.figure().number as f64),
                _ => Value::empty(),
            })
        }
    );
    reg!(
        t,
        "saveas",
        "saveas(gcf, 'figure.svg')",
        "Save a figure as SVG (or PNG from the window) when the script finishes.",
        "graphics",
        |interp, args, _| {
            need(&args, 2, "saveas")?;
            let fig = args[0].to_f64().unwrap_or(0.0) as usize;
            let path = arg_str(&args, 1, "saveas")?;
            let n = if fig == 0 { interp.plots.figure().number } else { fig };
            interp.plots.saves.push((n, path));
            Ok(Vec::new())
        }
    );
    reg!(
        t,
        "exportgraphics",
        "exportgraphics(gcf, 'figure.svg')",
        "Export a figure as SVG when the script finishes.",
        "graphics",
        |interp, args, _| {
            need(&args, 2, "exportgraphics")?;
            let fig = args[0].to_f64().unwrap_or(0.0) as usize;
            let path = arg_str(&args, 1, "exportgraphics")?;
            let n = if fig == 0 { interp.plots.figure().number } else { fig };
            interp.plots.saves.push((n, path));
            Ok(Vec::new())
        }
    );
    reg!(t, "print", "print('figure.svg', '-dsvg')", "Export the current figure as SVG.", "graphics", |interp, args, _| {
        let path = args.iter().filter_map(|a| a.as_str()).find(|s| !s.starts_with('-')).unwrap_or("figure.svg").to_string();
        let n = interp.plots.figure().number;
        interp.plots.saves.push((n, path));
        Ok(Vec::new())
    });
    reg!(t, "shg", "shg", "Accepted; the Figures window shows the current figure.", "graphics", |_, _, _| Ok(Vec::new()));
    reg!(t, "ishandle", "ishandle(h)", "True for a graphics handle value.", "graphics", |_, args, _| ret(Value::logical(
        args.first().map(|a| a.to_f64().map(|v| v > 0.0).unwrap_or(false)).unwrap_or(false)
    )));
    reg!(t, "findall", "findall(h)", "Accepted; returns an empty list.", "graphics", |_, _, _| ret(Value::empty()));
    reg!(t, "annotation", "annotation(...)", "Accepted; no annotation is drawn.", "graphics", |_, _, _| Ok(Vec::new()));
    reg!(t, "spectrogram_plot", "spectrogram_plot(x, fs)", "Spectrogram image of a signal.", "graphics", |interp, args, _| {
        let x = arg_vec(&args, 0, "spectrogram_plot")?;
        let fs = super::opt_f64(&args, 1, 1.0)?;
        let n = (x.len() / 8).clamp(16, 1024);
        let (f, tt, p) = fiduwave_dsp::spectral::spectrogram(&x, fs, n, n / 2)?;
        let rows = f.len();
        let cols = tt.len();
        let mut data = vec![0.0; rows * cols];
        for (ti, col) in p.iter().enumerate() {
            for (fi, v) in col.iter().enumerate().take(rows) {
                data[fi * cols + ti] = 10.0 * v.max(1e-300).log10();
            }
        }
        quick_image(interp, data, rows, cols, tt, f, "Time (s)", "Frequency (Hz)", "Spectrogram (dB)");
        Ok(Vec::new())
    });
}
