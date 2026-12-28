//! Converts the figure model built by MATLAB scripts (`fiduwave_mlang::plot`) into the
//! pipeline's figure types, so that script figures appear in the Figures window, in reports
//! and in SVG exports exactly like figures made by plot blocks.

use crate::value::{Matrix, MatrixKind, PlotAxes, PlotSeries, PlotStyle, SeriesKind, Ticks, View3D, contour_lines};
use fiduwave_dsp::ByValue;
use fiduwave_dsp::stats;
use fiduwave_mlang::plot::{AxesDoc, FigureDoc, GridDoc, SeriesDoc, SeriesKindDoc, TicksDoc};

/// The figure name used in the pipeline for a script figure.
pub fn figure_name(doc: &FigureDoc) -> String {
    if doc.name.trim().is_empty() { format!("Figure {}", doc.number) } else { doc.name.clone() }
}

/// All axes of a script figure as pipeline plot axes (figure properties first, index 0).
pub fn axes_from_doc(doc: &FigureDoc) -> Vec<PlotAxes> {
    let name = figure_name(doc);
    let mut out = Vec::with_capacity(doc.axes.len() + 1);
    out.push(PlotAxes { figure: name.clone(), index: 0, suptitle: doc.suptitle.clone(), link_x: doc.link_x, ..Default::default() });
    for ax in &doc.axes {
        out.push(convert_axes(&name, ax));
    }
    out
}

/// A complete pipeline figure for a script figure.
pub fn figure_from_doc(doc: &FigureDoc) -> crate::value::Figure {
    let axes = axes_from_doc(doc);
    crate::value::Figure::assemble(&axes).into_iter().next().unwrap_or_default()
}

fn grid_to_matrix(g: &GridDoc, kind: MatrixKind) -> Matrix {
    let mut m = Matrix { kind, rows: g.rows, cols: g.cols, data: g.data.clone(), ..Default::default() };
    if g.x.len() == g.cols {
        m.x = g.x.clone();
    }
    if g.y.len() == g.rows {
        m.y = g.y.clone();
    }
    m
}

fn style_of(s: &SeriesDoc) -> PlotStyle {
    PlotStyle { color: s.color, line: s.line.clone(), marker: s.marker.clone(), width: s.width, marker_size: s.marker_size, alpha: 1.0 }
}

/// Names without places belong to 1, 2, 3 and so on, as the bars of a bar chart do.
fn ticks_of(t: &TicksDoc) -> Option<Ticks> {
    let names = t.names.clone().unwrap_or_default();
    match &t.at {
        Some(at) => Some(Ticks { at: at.clone(), names }),
        None if names.is_empty() => None,
        None => Some(Ticks { at: (1..=names.len()).map(|k| k as f64).collect(), names }),
    }
}

fn convert_axes(figure: &str, ax: &AxesDoc) -> PlotAxes {
    let mut out = PlotAxes {
        figure: figure.to_string(),
        rows: ax.rows.max(1),
        cols: ax.cols.max(1),
        index: ax.index.max(1),
        title: ax.title.clone(),
        x_label: ax.xlabel.clone(),
        y_label: ax.ylabel.clone(),
        y2_label: ax.y2label.clone(),
        legend: ax.legend_on || ax.legend.is_some(),
        grid: ax.grid,
        x_log: ax.xlog,
        y_log: ax.ylog,
        xlim: ax.xlim,
        ylim: ax.ylim,
        zlim: ax.zlim,
        x_ticks: ticks_of(&ax.xticks),
        y_ticks: ticks_of(&ax.yticks),
        colormap: colormap_name(&ax.colormap),
        colorbar: ax.colorbar,
        clim: ax.clim,
        vlines: ax.xlines.clone(),
        hlines: ax.ylines.clone(),
        texts: ax.texts.clone(),
        equal_aspect: ax.equal,
        polar: ax.polar,
        hide_axes: ax.axis_off,
        ..Default::default()
    };
    let legend_names: Vec<String> = ax.legend.clone().unwrap_or_default();
    let mut named = 0usize;
    for s in &ax.series {
        let mut converted = convert_series(s);
        // legend('a', 'b') names the series in order; unnamed series stay unnamed
        for c in converted.iter_mut() {
            if c.name.is_empty() && !matches!(c.kind, SeriesKind::Pie) {
                if let Some(n) = legend_names.get(named) {
                    c.name = n.clone();
                }
                named += 1;
            } else if !c.name.is_empty() {
                named += 1;
            }
        }
        out.series.extend(converted);
    }
    if let Some(img) = &ax.image {
        let m = grid_to_matrix(img, MatrixKind::Image);
        if ax.contour_levels.is_empty() && !ax.contour_filled && !is_contour_axes(ax) {
            // a script shows a colour bar only when it asks for one, and scales to the full range
            if out.clim.is_none() && !matches!(out.colormap.as_str(), "diverging") {
                out.clim = Some(crate::colormap::limits(&m.data, &out.colormap, false, None));
            }
            out.image = Some(m);
        } else {
            contour_into(&mut out, &m, ax);
        }
    }
    if let Some(surf) = &ax.surface {
        let m = grid_to_matrix(surf, MatrixKind::Image);
        let (az, el) = ax.view.unwrap_or((-37.5, 30.0));
        let mode = match ax.mode3d.as_str() {
            "mesh" => "mesh",
            _ => "surf",
        };
        out.view3d = Some(View3D { azimuth_deg: az, elevation_deg: el, mode: mode.into(), z_label: ax.zlabel.clone() });
        out.surface = Some(m);
        out.hide_axes = true;
    }
    if ax.series.iter().any(|s| matches!(s.kind, SeriesKindDoc::Line3)) {
        let (az, el) = ax.view.unwrap_or((-37.5, 30.0));
        out.view3d = Some(View3D { azimuth_deg: az, elevation_deg: el, mode: "line".into(), z_label: ax.zlabel.clone() });
        out.hide_axes = true;
    }
    if out.series.iter().any(|s| matches!(s.kind, SeriesKind::Pie)) {
        out.legend = false;
    }
    out
}

/// `contour` keeps the grid in `image` and marks itself through the levels or the filled flag;
/// a plain `imagesc` has neither. The mode is recorded on the axes by the script commands.
fn is_contour_axes(ax: &AxesDoc) -> bool {
    ax.contour_filled || !ax.contour_levels.is_empty() || ax.mode3d == "contour"
}

fn contour_into(out: &mut PlotAxes, m: &Matrix, ax: &AxesDoc) {
    let finite: Vec<f64> = m.data.iter().copied().filter(|v| v.is_finite()).collect();
    if finite.len() < 4 {
        out.image = Some(m.clone());
        return;
    }
    let lo = finite.iter().copied().fold(f64::INFINITY, f64::min);
    let hi = finite.iter().copied().fold(f64::NEG_INFINITY, f64::max);
    let levels: Vec<f64> = if ax.contour_levels.len() == 1 {
        let n = (ax.contour_levels[0].max(1.0)) as usize;
        (1..=n).map(|k| lo + (hi - lo) * k as f64 / (n + 1) as f64).collect()
    } else if ax.contour_levels.len() > 1 {
        ax.contour_levels.clone()
    } else {
        (1..=10).map(|k| lo + (hi - lo) * k as f64 / 11.0).collect()
    };
    if ax.contour_filled {
        out.clim = Some((lo, hi));
        out.colorbar = true;
        out.image = Some(m.clone());
    }
    for (level, x, y) in contour_lines(m, &levels) {
        if x.is_empty() {
            continue;
        }
        let t = if hi > lo { ((level - lo) / (hi - lo)) as f32 } else { 0.5 };
        let c = crate::colormap::color(&out.colormap, t);
        let style = if ax.contour_filled {
            PlotStyle { color: Some([0, 0, 0]), width: 0.7, alpha: 0.45, ..Default::default() }
        } else {
            PlotStyle { color: Some([c[0], c[1], c[2]]), ..Default::default() }
        };
        out.series.push(PlotSeries {
            name: fiduwave_help::fmt_num(level),
            kind: SeriesKind::Line,
            x,
            y,
            extra: Vec::new(),
            style,
            right_axis: false,
            labels: Vec::new(),
        });
    }
    out.legend = false;
}

/// MATLAB's default map is parula; every other name is known to the pipeline.
fn colormap_name(name: &str) -> String {
    match name.to_ascii_lowercase().as_str() {
        "" | "default" => "parula".into(),
        other => other.to_string(),
    }
}

fn convert_series(s: &SeriesDoc) -> Vec<PlotSeries> {
    let style = style_of(s);
    let base = |kind: SeriesKind, x: Vec<f64>, y: Vec<f64>, extra: Vec<f64>| PlotSeries {
        name: s.name.clone(),
        kind,
        x,
        y,
        extra,
        style: style.clone(),
        right_axis: s.right_axis,
        labels: s.labels.clone(),
    };
    match s.kind {
        SeriesKindDoc::Line => vec![base(SeriesKind::Line, s.x.clone(), s.y.clone(), Vec::new())],
        SeriesKindDoc::Scatter => {
            let mut p = base(SeriesKind::Scatter, s.x.clone(), s.y.clone(), Vec::new());
            if p.style.marker == "none" {
                p.style.marker = "o".into();
            }
            vec![p]
        }
        SeriesKindDoc::Stem => vec![base(SeriesKind::Stem, s.x.clone(), s.y.clone(), Vec::new())],
        SeriesKindDoc::Stairs => vec![base(SeriesKind::Stairs, s.x.clone(), s.y.clone(), Vec::new())],
        SeriesKindDoc::Bar => vec![base(SeriesKind::Bar, s.x.clone(), s.y.clone(), bar_width(s))],
        SeriesKindDoc::BarH => vec![base(SeriesKind::BarH, s.y.clone(), s.x.clone(), bar_width(s))],
        SeriesKindDoc::Area => vec![base(SeriesKind::Area, s.x.clone(), s.y.clone(), Vec::new())],
        SeriesKindDoc::ErrorBar => vec![base(SeriesKind::ErrorBar, s.x.clone(), s.y.clone(), s.extra.clone())],
        SeriesKindDoc::Histogram => vec![base(SeriesKind::Histogram, s.x.clone(), s.y.clone(), bar_width(s))],
        SeriesKindDoc::BoxPlot => box_series(s, &style),
        SeriesKindDoc::Pie => pie_series(s),
        SeriesKindDoc::Quiver => {
            let mut extra = Vec::with_capacity(s.x.len() * 2);
            for k in 0..s.x.len() {
                extra.push(s.z.get(k).copied().unwrap_or(0.0));
                extra.push(s.extra.get(k).copied().unwrap_or(0.0));
            }
            vec![base(SeriesKind::Quiver, s.x.clone(), s.y.clone(), extra)]
        }
        SeriesKindDoc::Line3 => vec![base(SeriesKind::Line3, s.x.clone(), s.y.clone(), s.z.clone())],
    }
}

fn bar_width(s: &SeriesDoc) -> Vec<f64> {
    match s.extra.first() {
        Some(w) if w.is_finite() && *w > 0.0 => vec![*w],
        _ => {
            let mut xs: Vec<f64> = s.x.iter().copied().filter(|v| v.is_finite()).collect();
            xs.sort_by(|a, b| a.by_value(b));
            let step = xs.windows(2).map(|w| w[1] - w[0]).filter(|d| *d > 0.0).fold(f64::INFINITY, f64::min);
            if step.is_finite() { vec![0.8 * step] } else { vec![0.8] }
        }
    }
}

/// Raw samples per group (x = position, y = value) become the five-number summary the
/// pipeline draws, plus the outliers as a scatter series.
fn box_series(s: &SeriesDoc, style: &PlotStyle) -> Vec<PlotSeries> {
    let mut positions: Vec<f64> = s.x.iter().copied().filter(|v| v.is_finite()).collect();
    positions.sort_by(|a, b| a.by_value(b));
    positions.dedup();
    let mut x = Vec::new();
    let mut med = Vec::new();
    let mut extra = Vec::new();
    let mut ox = Vec::new();
    let mut oy = Vec::new();
    for pos in &positions {
        let vals: Vec<f64> = s.x.iter().zip(&s.y).filter(|(p, v)| *p == pos && v.is_finite()).map(|(_, v)| *v).collect();
        if vals.is_empty() {
            continue;
        }
        let q1 = stats::percentile(&vals, 25.0);
        let q3 = stats::percentile(&vals, 75.0);
        let iqr = q3 - q1;
        let (lo_fence, hi_fence) = (q1 - 1.5 * iqr, q3 + 1.5 * iqr);
        let lo = vals.iter().copied().filter(|v| *v >= lo_fence).fold(f64::INFINITY, f64::min);
        let hi = vals.iter().copied().filter(|v| *v <= hi_fence).fold(f64::NEG_INFINITY, f64::max);
        x.push(*pos);
        med.push(stats::median(&vals));
        extra.extend([q1, q3, lo.min(q1), hi.max(q3), 0.6]);
        for v in vals.iter().filter(|v| **v < lo_fence || **v > hi_fence).take(2000) {
            ox.push(*pos);
            oy.push(*v);
        }
    }
    let labels = if s.labels.len() == x.len() { s.labels.clone() } else { Vec::new() };
    let mut out = vec![PlotSeries {
        name: if s.name.is_empty() { "box plot".into() } else { s.name.clone() },
        kind: SeriesKind::BoxPlot,
        x,
        y: med,
        extra,
        style: style.clone(),
        right_axis: s.right_axis,
        labels,
    }];
    if !ox.is_empty() {
        let mut st = style.clone();
        st.marker = "+".into();
        st.color = Some([217, 83, 25]);
        out.push(PlotSeries {
            name: String::new(),
            kind: SeriesKind::Scatter,
            x: ox,
            y: oy,
            extra: Vec::new(),
            style: st,
            right_axis: s.right_axis,
            labels: Vec::new(),
        });
    }
    out
}

fn pie_series(s: &SeriesDoc) -> Vec<PlotSeries> {
    let values: Vec<f64> = s.y.iter().copied().map(|v| if v.is_finite() && v > 0.0 { v } else { 0.0 }).collect();
    let total: f64 = values.iter().sum();
    if total <= 0.0 {
        return Vec::new();
    }
    let mut angle = std::f64::consts::FRAC_PI_2;
    let mut out = Vec::with_capacity(values.len());
    for (k, v) in values.iter().enumerate() {
        if *v <= 0.0 {
            continue;
        }
        let span = v / total * std::f64::consts::TAU;
        // against the clock from the top, as MATLAB draws them
        let (start, end) = (angle, angle + span);
        angle = end;
        let explode = s.extra.get(k).copied().unwrap_or(0.0);
        let name = s.labels.get(k).cloned().unwrap_or_default();
        out.push(PlotSeries {
            name,
            kind: SeriesKind::Pie,
            x: Vec::new(),
            y: vec![*v],
            extra: vec![start, end, if explode > 0.0 { 0.1 } else { 0.0 }],
            style: PlotStyle::default(),
            right_axis: false,
            labels: Vec::new(),
        });
    }
    out
}

#[cfg(test)]
mod tests {
    use super::*;
    use fiduwave_mlang::Interp;

    #[test]
    fn script_figures_become_pipeline_figures() {
        let mut interp = Interp::new();
        interp.run("t = 0:0.1:1; subplot(2,1,1); plot(t, t.^2, 'r'); hold on; stem(t, t); legend('square', 'linear'); title('A'); subplot(2,1,2); imagesc(magic(3)); colorbar;").unwrap();
        let fig = figure_from_doc(&interp.plots.figures[0]);
        assert_eq!(fig.name, "Figure 1");
        assert_eq!(fig.axes.len(), 2);
        let a = &fig.axes[0];
        assert_eq!(a.series.len(), 2);
        assert_eq!(a.series[0].name, "square");
        assert_eq!(a.series[1].name, "linear");
        assert_eq!(a.series[0].style.color, Some([255, 0, 0]));
        assert_eq!(a.title, "A");
        assert!(fig.axes[1].image.is_some());
        let mut interp = Interp::new();
        interp.run("boxplot([1 2 3 4 100; 2 3 4 5 6]); figure; pie([1 2 3], {'a', 'b', 'c'}); figure; contour(peaks(20), 5);").unwrap();
        let f1 = figure_from_doc(&interp.plots.figures[0]);
        assert_eq!(f1.axes[0].series[0].kind, SeriesKind::BoxPlot);
        assert_eq!(f1.axes[0].series[0].x.len(), 5);
        let f2 = figure_from_doc(&interp.plots.figures[1]);
        assert_eq!(f2.axes[0].series.len(), 3);
        assert_eq!(f2.axes[0].series[0].name, "a");
        let f3 = figure_from_doc(&interp.plots.figures[2]);
        assert!(f3.axes[0].series.iter().all(|s| s.kind == SeriesKind::Line));
        assert!(f3.axes[0].series.len() >= 3);
    }
}
