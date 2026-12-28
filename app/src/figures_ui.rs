//! Figures window: the figures assembled from the plot blocks (MATLAB figure / subplot / plot …),
//! drawn with egui_plot, with SVG (vector) and PNG export.

use crate::help_ui::Tip;
use egui::{Color32, RichText};
use egui_plot::{
    Arrows, AxisHints, Bar, BarChart, BoxElem, BoxPlot, BoxSpread, HLine, HPlacement, Legend, Line, LineStyle, MarkerShape, Plot, PlotImage,
    PlotPoint, PlotPoints, Points, Text, VLine,
};
use fiduwave_pipeline::colormap;
use fiduwave_pipeline::value::{Bounds3, Figure, PlotAxes, PlotSeries, SeriesKind, View3D, frame3, project3, surface_quads};
use std::collections::HashMap;

pub struct FiguresState {
    pub selected: usize,
    pub link_x: bool,
    pub export_dark: bool,
    pub textures: HashMap<String, (String, egui::TextureHandle)>,
    /// Dots per inch of a picture.
    pub dpi: u32,
    /// Bumped by the app whenever the figures are rebuilt; keys the caches below.
    pub generation: u64,
    /// Right-axis-mapped series per axes (built once per generation, not per frame).
    pub mapped: HashMap<String, (u64, Vec<PlotSeries>)>,
    /// Decimated points per series for the last view (key: figure, axes, series, view, columns).
    pub points: HashMap<String, (String, Vec<[f64; 2]>)>,
    /// Azimuth / elevation chosen with the rotation controls, per 3-D axes (figure, index).
    pub views: HashMap<String, (f64, f64)>,
    /// The corner where a legend hides the least, per axes (found once per generation).
    pub corners: HashMap<String, (u64, egui_plot::Corner)>,
    /// What the axes are about: the ends of the data and the limits (found once per generation).
    pub about: HashMap<String, (u64, Vec<f64>)>,
}

impl Default for FiguresState {
    fn default() -> Self {
        FiguresState {
            selected: 0,
            link_x: false,
            export_dark: false,
            textures: HashMap::new(),
            dpi: 300,
            generation: 0,
            mapped: HashMap::new(),
            points: HashMap::new(),
            views: HashMap::new(),
            corners: HashMap::new(),
            about: HashMap::new(),
        }
    }
}

pub enum FigureAction {
    SaveSvg(usize),
    SavePng(usize),
}

/// The colour of a series. On a dark background dark colours are lightened until they can be seen
/// well; an export keeps the exact values.
fn color32(c: Option<[u8; 3]>, alpha: f32, dark: bool) -> Color32 {
    let mut c = c.unwrap_or([0, 114, 189]).map(|v| v as f32);
    let light = (0.299 * c[0] + 0.587 * c[1] + 0.114 * c[2]) / 255.0;
    const ENOUGH: f32 = 0.5;
    if dark && light < ENOUGH {
        let mix = (ENOUGH - light) / (1.0 - light);
        c = c.map(|v| v + (255.0 - v) * mix);
    }
    Color32::from_rgba_unmultiplied(c[0] as u8, c[1] as u8, c[2] as u8, (alpha.clamp(0.0, 1.0) * 255.0) as u8)
}

/// Reference lines (`xline`, `yline`) and their names.
const REFERENCE: Color32 = Color32::from_rgb(220, 90, 70);

fn line_style(s: &str) -> LineStyle {
    match s {
        "dashed" => LineStyle::dashed_loose(),
        "dotted" => LineStyle::dotted_dense(),
        "dashdot" => LineStyle::dashed_dense(),
        _ => LineStyle::Solid,
    }
}

fn marker_shape(m: &str) -> Option<MarkerShape> {
    match m {
        "o" => Some(MarkerShape::Circle),
        "+" => Some(MarkerShape::Plus),
        "*" => Some(MarkerShape::Asterisk),
        "." => Some(MarkerShape::Circle),
        "x" => Some(MarkerShape::Cross),
        "s" => Some(MarkerShape::Square),
        "d" => Some(MarkerShape::Diamond),
        "^" => Some(MarkerShape::Up),
        "v" => Some(MarkerShape::Down),
        _ => None,
    }
}

/// The corner of the axes with the fewest points, for the legend.
fn free_corner(ax: &PlotAxes) -> egui_plot::Corner {
    use egui_plot::Corner::{LeftBottom, LeftTop, RightBottom, RightTop};
    let mut pts: Vec<(f64, f64)> = Vec::new();
    for s in &ax.series {
        let step = (s.x.len() / 400).max(1);
        for (x, y) in s.x.iter().zip(&s.y).step_by(step) {
            let (x, y) = (tr(*x, ax.x_log), tr(*y, ax.y_log));
            pts.push((x, y));
            if matches!(s.kind, SeriesKind::Histogram | SeriesKind::Bar | SeriesKind::Area | SeriesKind::Stem) {
                pts.extend([(x, 0.0), (x, 0.5 * y)]);
            }
        }
    }
    let range = |of: &dyn Fn(&(f64, f64)) -> f64, limits: Option<(f64, f64)>, log: bool| match limits {
        Some((a, b)) => (tr(a, log), tr(b, log)),
        None => pts.iter().map(of).filter(|v| v.is_finite()).fold((f64::INFINITY, f64::NEG_INFINITY), |(a, b), v| (a.min(v), b.max(v))),
    };
    let ((x0, x1), (y0, y1)) = (range(&|p| p.0, ax.xlim, ax.x_log), range(&|p| p.1, ax.ylim, ax.y_log));
    let mut counts = [(RightTop, 0), (LeftTop, 0), (RightBottom, 0), (LeftBottom, 0)];
    for (x, y) in &pts {
        let (u, v) = ((x - x0) / (x1 - x0), (y - y0) / (y1 - y0));
        let inside = (0.0..=1.0).contains(&u) && (0.0..=1.0).contains(&v) && !(0.33..=0.67).contains(&u) && !(0.45..=0.55).contains(&v);
        if inside {
            let here = match (u > 0.5, v > 0.5) {
                (true, true) => RightTop,
                (false, true) => LeftTop,
                (true, false) => RightBottom,
                (false, false) => LeftBottom,
            };
            counts.iter_mut().filter(|(c, _)| *c == here).for_each(|(_, n)| *n += 1);
        }
    }
    counts.iter().min_by_key(|(_, n)| *n).map(|(c, _)| *c).unwrap_or(RightTop)
}

/// Two axes that show the same stretch of the same quantity: one of them can go without labels.
fn same_x(a: &PlotAxes, b: &PlotAxes) -> bool {
    let range = |ax: &PlotAxes| {
        ax.xlim.unwrap_or_else(|| {
            ax.series
                .iter()
                .flat_map(|s| s.x.iter().copied())
                .filter(|v| v.is_finite())
                .fold((f64::INFINITY, f64::NEG_INFINITY), |(a, b), v| (a.min(v), b.max(v)))
        })
    };
    let plain = |ax: &PlotAxes| !ax.polar && ax.view3d.is_none() && !ax.hide_axes && ax.x_ticks.is_none() && ax.category_ticks().is_empty();
    let ((a0, a1), (b0, b1)) = (range(a), range(b));
    let near = 0.02 * (a1 - a0).abs();
    plain(a) && plain(b) && a.x_label == b.x_label && a.x_log == b.x_log && (a0 - b0).abs() <= near && (a1 - b1).abs() <= near
}

/// Transform a value for a log axis (NaN when not positive).
fn tr(v: f64, log: bool) -> f64 {
    if log { if v > 0.0 { v.log10() } else { f64::NAN } } else { v }
}

fn series_points(ax: &PlotAxes, s: &PlotSeries, columns: usize) -> Vec<[f64; 2]> {
    if ax.polar {
        s.x.iter().zip(&s.y).map(|(t, r)| [r * t.cos(), r * t.sin()]).collect()
    } else {
        let (x0, x1) = ax.xlim.unwrap_or((f64::NEG_INFINITY, f64::INFINITY));
        let reduced = if matches!(s.kind, SeriesKind::Line | SeriesKind::Stairs | SeriesKind::Area | SeriesKind::Scatter) {
            fiduwave_pipeline::decimate_series(&s.x, &s.y, x0, x1, columns.max(200))
        } else {
            s.x.iter().zip(&s.y).map(|(x, y)| [*x, *y]).collect()
        };
        reduced.iter().map(|p| [tr(p[0], ax.x_log), tr(p[1], ax.y_log)]).collect()
    }
}

fn draw_parts(plot_ui: &mut egui_plot::PlotUi<'_>, pts: &[[f64; 2]], look: impl Fn(Line<'static>) -> Line<'static>, name: &str) {
    for part in crate::plots::parts(pts) {
        plot_ui.line(look(Line::new(name.to_string(), PlotPoints::from(part.to_vec()))));
    }
}

fn draw_series(plot_ui: &mut egui_plot::PlotUi<'_>, ax: &PlotAxes, s: &PlotSeries, pts: Vec<[f64; 2]>, dark: bool) {
    let dark = dark && ax.image.is_none();
    let color = color32(s.style.color, s.style.alpha, dark);
    let fill = color32(s.style.color, 0.45 * s.style.alpha, dark);
    // the legend leaves out what has no name
    let name = s.name.clone();
    let marker = marker_shape(&s.style.marker);
    let radius = s.style.marker_size * 0.6;
    let base = if ax.y_log { -300.0 } else { 0.0 };
    match s.kind {
        SeriesKind::Band => {
            let known: Vec<[f64; 3]> =
                s.x.iter()
                    .zip(&s.y)
                    .zip(&s.extra)
                    .map(|((x, y), low)| [tr(*x, ax.x_log), tr(*y, ax.y_log), tr(*low, ax.y_log)])
                    .filter(|p| p.iter().all(|v| v.is_finite()))
                    .collect();
            let column = |k: usize| known.iter().map(|p| p[k]).collect::<Vec<f64>>();
            plot_ui.add(egui_plot::FilledArea::new(name, &column(0), &column(2), &column(1)).fill_color(color32(
                s.style.color,
                0.28 * s.style.alpha,
                dark,
            )));
        }
        SeriesKind::Line | SeriesKind::Stairs => {
            let pts_line: Vec<[f64; 2]> = if s.kind == SeriesKind::Stairs {
                let mut v = Vec::with_capacity(pts.len() * 2);
                for w in pts.windows(2) {
                    v.push(w[0]);
                    v.push([w[1][0], w[0][1]]);
                }
                if let Some(last) = pts.last() {
                    v.push(*last);
                }
                v
            } else {
                pts.clone()
            };
            if s.style.line != "none" {
                draw_parts(plot_ui, &pts_line, |l| l.color(color).width(s.style.width).style(line_style(&s.style.line)), &name);
            }
            if let Some(m) = marker {
                let step = (pts.len() / 3000).max(1);
                let sub: Vec<[f64; 2]> = pts.iter().step_by(step).copied().collect();
                plot_ui.points(
                    Points::new(if s.style.line == "none" { name } else { String::new() }, PlotPoints::from(sub))
                        .shape(m)
                        .radius(radius)
                        .color(color)
                        .filled(s.style.marker == "."),
                );
            }
        }
        SeriesKind::Scatter => {
            plot_ui.points(Points::new(name, PlotPoints::from(pts)).shape(marker.unwrap_or(MarkerShape::Circle)).radius(radius).color(color));
        }
        SeriesKind::Stem => {
            for p in pts.iter().filter(|p| p[0].is_finite() && p[1].is_finite()) {
                plot_ui.line(Line::new(String::new(), PlotPoints::from(vec![[p[0], base], *p])).color(color).width(s.style.width));
            }
            plot_ui.points(Points::new(name, PlotPoints::from(pts)).shape(marker.unwrap_or(MarkerShape::Circle)).radius(radius).color(color));
        }
        SeriesKind::Bar | SeriesKind::Histogram => {
            let w = s.extra.first().copied().unwrap_or_else(|| if s.x.len() > 1 { 0.8 * (s.x[1] - s.x[0]).abs() } else { 1.0 });
            if ax.polar {
                // rose plot: wedges approximated by filled polygons
                for (t, r) in s.x.iter().zip(&s.y) {
                    let mut poly = vec![[0.0, 0.0]];
                    for k in 0..=8 {
                        let a = t - 0.5 * w + k as f64 * w / 8.0;
                        poly.push([r * a.cos(), r * a.sin()]);
                    }
                    plot_ui.polygon(
                        egui_plot::Polygon::new(name.clone(), PlotPoints::from(poly)).fill_color(fill).stroke(egui::Stroke::new(0.8, color)),
                    );
                }
            } else {
                let bars: Vec<Bar> =
                    s.x.iter()
                        .zip(&s.y)
                        .map(|(x, y)| Bar::new(tr(*x, ax.x_log), tr(*y, ax.y_log)).width(w * 0.95).fill(fill).stroke(egui::Stroke::new(0.6, color)))
                        .collect();
                plot_ui.bar_chart(BarChart::new(name, bars).color(color));
            }
        }
        SeriesKind::BarH => {
            let w = s.extra.first().copied().unwrap_or(0.8);
            let bars: Vec<Bar> =
                s.x.iter()
                    .zip(&s.y)
                    .map(|(len, at)| Bar::new(tr(*at, ax.y_log), tr(*len, ax.x_log)).width(w * 0.95).fill(fill).stroke(egui::Stroke::new(0.6, color)))
                    .collect();
            plot_ui.bar_chart(BarChart::new(name, bars).horizontal().color(color));
        }
        SeriesKind::Area => {
            draw_parts(plot_ui, &pts, |l| l.color(color).width(s.style.width).fill(base as f32).fill_alpha(0.35 * s.style.alpha), &name);
        }
        SeriesKind::ErrorBar => {
            // a cap at both ends, a fifth as wide as the distance to the next bar
            let gap = s.x.windows(2).map(|w| (w[1] - w[0]).abs()).filter(|d| *d > 0.0).fold(f64::INFINITY, f64::min);
            let cap = if gap.is_finite() { 0.1 * gap } else { 0.0 };
            for ((x, y), e) in s.x.iter().zip(&s.y).zip(&s.extra) {
                let (low, high) = (tr(y - e, ax.y_log), tr(y + e, ax.y_log));
                let parts = [[[*x, low], [*x, high]], [[x - cap, low], [x + cap, low]], [[x - cap, high], [x + cap, high]]];
                for part in parts.iter().filter(|p| p.iter().flatten().all(|v| v.is_finite())) {
                    plot_ui.line(Line::new(String::new(), PlotPoints::from(part.to_vec())).color(color).width(s.style.width));
                }
            }
            plot_ui.points(
                Points::new(name.clone(), PlotPoints::from(pts.clone())).shape(marker.unwrap_or(MarkerShape::Circle)).radius(radius).color(color),
            );
            if s.style.line != "none" {
                draw_parts(plot_ui, &pts, |l| l.color(color).width(s.style.width * 0.7).style(line_style(&s.style.line)), "");
            }
        }
        SeriesKind::BoxPlot => {
            let elems: Vec<BoxElem> =
                s.x.iter()
                    .zip(&s.y)
                    .zip(s.extra.chunks(5))
                    .filter(|(_, c)| c.len() >= 4)
                    .map(|((x, med), c)| {
                        let width = c.get(4).copied().unwrap_or(0.6);
                        BoxElem::new(
                            tr(*x, ax.x_log),
                            BoxSpread::new(tr(c[2], ax.y_log), tr(c[0], ax.y_log), tr(*med, ax.y_log), tr(c[1], ax.y_log), tr(c[3], ax.y_log)),
                        )
                        .box_width(width)
                        .whisker_width(0.5 * width)
                        .fill(fill)
                        .stroke(egui::Stroke::new(s.style.width.max(0.8), color))
                    })
                    .collect();
            plot_ui.box_plot(BoxPlot::new(name, elems));
        }
        SeriesKind::Pie => {
            let (Some(start), Some(end)) = (s.extra.first(), s.extra.get(1)) else { return };
            // the outline of a slice without any width would shoot out of the pie
            if (end - start).abs() < 0.004 {
                return;
            }
            let explode = s.extra.get(2).copied().unwrap_or(0.0);
            let mid = 0.5 * (start + end);
            let (cx, cy) = (explode * mid.cos(), explode * mid.sin());
            let steps = (((end - start).abs() / 0.05).ceil() as usize).clamp(2, 400);
            let mut poly = vec![[cx, cy]];
            for k in 0..=steps {
                let a = start + (end - start) * k as f64 / steps as f64;
                poly.push([cx + a.cos(), cy + a.sin()]);
            }
            plot_ui.polygon(
                egui_plot::Polygon::new(name.clone(), PlotPoints::from(poly))
                    .fill_color(color32(s.style.color, 0.85 * s.style.alpha, false))
                    .stroke(egui::Stroke::new(1.0, Color32::from_rgb(30, 30, 35))),
            );
            if let Some(text) = slice_text(s) {
                // the text starts beside the slice and runs away from the pie
                let along = |v: f64, limit: f64, less: egui::Align, more: egui::Align| {
                    if v > limit {
                        more
                    } else if v < -limit {
                        less
                    } else {
                        egui::Align::Center
                    }
                };
                let side = egui::Align2([
                    along(mid.cos(), 0.25, egui::Align::Max, egui::Align::Min),
                    along(mid.sin(), 0.35, egui::Align::Min, egui::Align::Max),
                ]);
                plot_ui.text(
                    Text::new(String::new(), PlotPoint::new(cx + 1.06 * mid.cos(), cy + 1.06 * mid.sin()), RichText::new(text).small()).anchor(side),
                );
            }
        }
        SeriesKind::Quiver => {
            let origins: Vec<[f64; 2]> = s.x.iter().zip(&s.y).map(|(x, y)| [*x, *y]).collect();
            let tips: Vec<[f64; 2]> = origins
                .iter()
                .zip(s.extra.chunks(2))
                .map(|(o, uv)| [o[0] + uv.first().copied().unwrap_or(0.0), o[1] + uv.get(1).copied().unwrap_or(0.0)])
                .collect();
            plot_ui.arrows(Arrows::new(name, PlotPoints::from(origins), PlotPoints::from(tips)).color(color).tip_length(8.0));
        }
        SeriesKind::Line3 => {
            // drawn by draw_axes_3d through the axes' view
        }
    }
}

/// The name of a slice above its share; nothing beside a very small one.
fn slice_text(s: &PlotSeries) -> Option<String> {
    let share = (s.extra.get(1)? - s.extra.first()?) / std::f64::consts::TAU * 100.0;
    (share >= 2.0).then(|| format!("{}\n{share:.1}%", s.name).trim().to_string())
}

/// What has to be in view besides the points: the tips of arrows, and the room for the names of the
/// slices beside a pie, which gets smaller until the longest name fits.
fn also_in_view(ui: &egui::Ui, ax: &PlotAxes, width: f32) -> Vec<[f64; 2]> {
    let mut out = Vec::new();
    for s in ax.series.iter().filter(|s| s.kind == SeriesKind::Quiver) {
        out.extend(s.x.iter().zip(&s.y).zip(s.extra.chunks(2)).filter(|(_, uv)| uv.len() == 2).map(|((x, y), uv)| [x + uv[0], y + uv[1]]));
    }
    let names: Vec<String> = ax.series.iter().filter(|s| s.kind == SeriesKind::Pie).filter_map(slice_text).collect();
    if !names.is_empty() {
        let font = egui::TextStyle::Small.resolve(ui.style());
        let widest = names.into_iter().map(|t| ui.painter().layout_no_wrap(t, font.clone(), Color32::WHITE).size().x).fold(0.0f32, f32::max);
        let half = 0.5 * width - 10.0;
        let radius = ((half - widest) / 1.06).max(0.25 * half);
        let x = (half / radius) as f64;
        out.extend([[-x, -1.14], [x, 1.14]]);
    }
    out.retain(|p| p[0].is_finite() && p[1].is_finite());
    out
}

/// A projected surface cell (plot coordinates, back to front) with its colour; painted as one mesh
/// after the plot has been laid out.
pub type SurfaceQuad = ([(f64, f64); 4], Color32);

/// Draws the 3-D lines of an axes projected with `view`; the surface cells are
/// collected into `surface_out` because egui_plot polygons feather their edges and sliver cells seen
/// edge-on would throw long spikes across the plot, so they are painted as a raw mesh instead.
fn draw_axes_3d(plot_ui: &mut egui_plot::PlotUi<'_>, ax: &PlotAxes, view: &View3D, dark: bool, surface_out: &mut Vec<SurfaceQuad>) {
    let bounds = Bounds3::of(ax);
    if let Some(m) = &ax.surface {
        let (lo, hi) = ax.clim.unwrap_or(bounds.z);
        for (q, z) in surface_quads(m, view, &bounds, 64) {
            let t = if hi > lo { ((z - lo) / (hi - lo)).clamp(0.0, 1.0) as f32 } else { 0.5 };
            let c = colormap::color(&ax.colormap, t);
            surface_out.push((q, Color32::from_rgb(c[0], c[1], c[2])));
        }
    }
    for s in ax.series.iter().filter(|s| s.kind == SeriesKind::Line3) {
        let pts: Vec<[f64; 2]> =
            s.x.iter()
                .zip(&s.y)
                .zip(&s.extra)
                .map(|((x, y), z)| {
                    let p = project3(view, &bounds, *x, *y, *z);
                    [p.0, p.1]
                })
                .collect();
        let color = color32(s.style.color, s.style.alpha, dark);
        let name = if s.name.is_empty() { "curve".to_string() } else { s.name.clone() };
        if s.style.line != "none" {
            plot_ui.line(Line::new(name.clone(), PlotPoints::from(pts.clone())).color(color).width(s.style.width).style(line_style(&s.style.line)));
        }
        if let Some(mk) = marker_shape(&s.style.marker) {
            plot_ui.points(Points::new(String::new(), PlotPoints::from(pts)).shape(mk).radius(s.style.marker_size * 0.6).color(color));
        }
    }
}

/// Paints the collected surface cells as one mesh: filled cells with thin dark edges for `surf`,
/// only the edges (in the cell colour) for `mesh`. Cells arrive back to front, so painting them in
/// order hides what is behind without a depth buffer.
fn surface_mesh(quads: &[SurfaceQuad], transform: &egui_plot::PlotTransform, mesh_mode: bool) -> egui::Mesh {
    let mut mesh = egui::Mesh::default();
    let edge_color = Color32::from_rgba_unmultiplied(0, 0, 0, 90);
    let half_width = if mesh_mode { 0.6 } else { 0.35 };
    for (q, col) in quads {
        let p: Vec<egui::Pos2> = q.iter().map(|(x, y)| transform.position_from_point(&PlotPoint::new(*x, *y))).collect();
        if p.iter().any(|v| !v.x.is_finite() || !v.y.is_finite()) {
            continue;
        }
        if !mesh_mode {
            let i = mesh.vertices.len() as u32;
            for v in &p {
                mesh.colored_vertex(*v, *col);
            }
            mesh.add_triangle(i, i + 1, i + 2);
            mesh.add_triangle(i, i + 2, i + 3);
        }
        let line_color = if mesh_mode { *col } else { edge_color };
        for k in 0..4 {
            let (a, b) = (p[k], p[(k + 1) % 4]);
            let d = b - a;
            let len = d.length();
            if len < 0.5 {
                continue;
            }
            let n = egui::vec2(-d.y, d.x) / len * half_width;
            let i = mesh.vertices.len() as u32;
            mesh.colored_vertex(a + n, line_color);
            mesh.colored_vertex(b + n, line_color);
            mesh.colored_vertex(b - n, line_color);
            mesh.colored_vertex(a - n, line_color);
            mesh.add_triangle(i, i + 1, i + 2);
            mesh.add_triangle(i, i + 2, i + 3);
        }
    }
    mesh
}

/// Draws one figure (all its subplots) and returns the export action requested, if any. `summary`
/// stands beside the buttons.
pub fn figures_ui(
    ui: &mut egui::Ui,
    figures: &[Figure],
    state: &mut FiguresState,
    dark: bool,
    summary: impl FnOnce(&mut egui::Ui),
) -> Option<FigureAction> {
    let mut action = None;
    if figures.is_empty() {
        return None;
    }
    state.selected = state.selected.min(figures.len() - 1);
    ui.horizontal(|ui| {
        egui::ComboBox::from_id_salt("figure_select").selected_text(figures[state.selected].name.clone()).show_ui(ui, |ui| {
            for (i, f) in figures.iter().enumerate() {
                ui.selectable_value(
                    &mut state.selected,
                    i,
                    format!("{} ({} subplot{})", f.name, f.axes.len(), if f.axes.len() == 1 { "" } else { "s" }),
                );
            }
        });
        ui.checkbox(&mut state.link_x, "link x axes").tip("Pan and zoom every subplot of this figure together along x (MATLAB linkaxes)");
        if ui.button("Save SVG…").tip("Vector file at the figure's size in mm, for papers and theses (exportgraphics)").clicked() {
            action = Some(FigureAction::SaveSvg(state.selected));
        }
        if ui.button("Save PNG…").tip("A picture in the size of the figure, drawn anew with this many dots per inch").clicked() {
            action = Some(FigureAction::SavePng(state.selected));
        }
        let combo = egui::ComboBox::from_id_salt("figure_dpi").width(74.0).selected_text(format!("{} dpi", state.dpi)).show_ui(ui, |ui| {
            for (dpi, use_for) in [(150, "slides"), (300, "print"), (600, "line drawings")] {
                ui.selectable_value(&mut state.dpi, dpi, format!("{dpi} dpi, {use_for}"));
            }
        });
        combo.response.tip("How fine the picture is. Most journals ask for 300 dots per inch.");
        ui.checkbox(&mut state.export_dark, "dark export").tip("Export with the dark background instead of white");
        summary(ui);
    });
    draw_figure(ui, &figures[state.selected], state, dark);
    action
}

/// The figure as a picture for paper: laid out in its own size in millimetres, not in that of the
/// window, and drawn with so many dots per inch.
pub fn figure_picture(fig: &Figure, state: &FiguresState) -> crate::raster::Canvas {
    // text of the interface is this much larger than on paper
    const LARGER: f32 = 1.4;
    let dark = state.export_dark;
    let points = |mm: f64| (mm / 25.4 * 72.0) as f32 * LARGER;
    let size = egui::vec2(points(fig.props.width_mm).max(160.0), points(fig.props.height_mm).max(120.0));
    let pixels_per_point = state.dpi as f32 / 72.0 / LARGER;
    let ctx = egui::Context::default();
    crate::theme::prepare(&ctx);
    crate::theme::apply(&ctx, dark);
    // a turned surface stays turned
    let mut own = FiguresState { views: state.views.clone(), link_x: state.link_x, generation: 1, ..Default::default() };
    let ground = if dark { Color32::from_rgb(23, 25, 32) } else { Color32::WHITE };
    let mut textures = crate::raster::Textures::default();
    let mut canvas = crate::raster::Canvas::new(
        (size.x * pixels_per_point).round() as usize,
        (size.y * pixels_per_point).round() as usize,
        [ground.r(), ground.g(), ground.b()],
    );
    // the axes find their room within a few passes; only the last one is painted
    const PASSES: usize = 4;
    for pass in 0..PASSES {
        let viewport = egui::ViewportInfo { native_pixels_per_point: Some(pixels_per_point), ..Default::default() };
        let raw = egui::RawInput {
            screen_rect: Some(egui::Rect::from_min_size(egui::Pos2::ZERO, size)),
            time: Some(pass as f64),
            max_texture_side: Some(8192),
            viewports: std::iter::once((egui::ViewportId::ROOT, viewport)).collect(),
            ..Default::default()
        };
        let mut output = ctx.run_ui(raw, |ui| {
            egui::CentralPanel::default()
                .frame(egui::Frame::new().fill(ground).inner_margin(8.0))
                .show(ui, |ui| draw_figure(ui, fig, &mut own, dark));
        });
        let done = textures.apply(std::mem::take(&mut output.textures_delta));
        if pass + 1 == PASSES {
            let shapes = std::mem::take(&mut output.shapes);
            canvas.paint(&ctx.tessellate(shapes, output.pixels_per_point), &textures, output.pixels_per_point, egui::Vec2::ZERO);
        }
        textures.free(done);
    }
    canvas
}

/// All panels of one figure in the room that is left.
fn draw_figure(ui: &mut egui::Ui, fig: &Figure, state: &mut FiguresState, dark: bool) {
    if !fig.props.suptitle.is_empty() {
        ui.vertical_centered(|ui| ui.label(RichText::new(&fig.props.suptitle).strong()));
    }
    let (rows, cols) = fig.grid();
    let avail = ui.available_size();
    let cell_w = (avail.x / cols as f32 - 4.0).max(80.0);
    let at = |r: usize, c: usize| {
        fig.axes.iter().find(move |a| {
            let idx = a.index.max(1) - 1;
            let (ar, ac) = (idx / a.cols.max(1), idx % a.cols.max(1));
            ((ar * rows) / a.rows.max(1), (ac * cols) / a.cols.max(1)) == (r, c)
        })
    };
    // where height is scarce, one x axis is enough for panels above each other that share it; the
    // panels that keep their axis get the height for it
    const AXIS: f32 = 36.0;
    let scarce = avail.y / (rows as f32) < 210.0;
    let shared: Vec<bool> =
        (0..rows).map(|r| scarce && (0..cols).all(|c| at(r, c).zip(at(r + 1, c)).is_some_and(|(a, below)| same_x(a, below)))).collect();
    let with_axis = shared.iter().filter(|s| !**s).count() as f32;
    let some_shared = with_axis < rows as f32;
    let plain_h = if some_shared { (avail.y - AXIS * with_axis) / rows as f32 } else { avail.y / rows as f32 };
    let link_id = egui::Id::unique(("figure_link", &fig.name));
    let link = state.link_x || fig.props.link_x;
    let text_c = if dark { Color32::from_rgb(230, 230, 235) } else { Color32::BLACK };
    // place subplots on the grid; empty cells stay empty
    for r in 0..rows {
        let shared = shared[r];
        let cell_h = (plain_h + if some_shared && !shared { AXIS } else { 0.0 } - 4.0).max(60.0);
        ui.horizontal(|ui| {
            for c in 0..cols {
                let ax = at(r, c);
                ui.allocate_ui(egui::vec2(cell_w, cell_h), |ui| {
                    let Some(ax) = ax else {
                        ui.allocate_space(egui::vec2(cell_w, cell_h));
                        return;
                    };
                    ui.vertical(|ui| {
                        let top = ui.cursor().min.y;
                        if !ax.title.is_empty() {
                            ui.add_sized(
                                [cell_w, 18.0],
                                egui::Label::new(RichText::new(&ax.title).strong().size(fig.props.font_pt as f32 * 1.4)).truncate(),
                            );
                        }
                        let mut plot = Plot::new(("figure", &fig.name, ax.index))
                            .width(cell_w)
                            .allow_scroll([true, false])
                            .grid_color(crate::plots::grid())
                            .show_grid(ax.grid && !ax.hide_axes)
                            .x_axis_label(ax.x_label.clone())
                            .y_axis_label(ax.y_label.clone());
                        // round steps for numbers, decades for logarithms; named groups keep the default marks
                        plot = if ax.x_log {
                            plot.x_grid_spacer(crate::plots::decades).x_axis_formatter(crate::plots::power_of_ten)
                        } else {
                            plot.x_axis_formatter(crate::plots::number)
                        };
                        plot = if ax.y_log {
                            plot.y_grid_spacer(crate::plots::decades).y_axis_formatter(crate::plots::power_of_ten)
                        } else {
                            plot.y_grid_spacer(crate::plots::steps(32.0, 19.0)).y_axis_formatter(crate::plots::number)
                        };
                        if !ax.x_log && ax.category_ticks().is_empty() {
                            plot = plot.x_grid_spacer(crate::plots::steps(66.0, 54.0));
                            if ax.x_label == "time (s)" {
                                plot = plot.x_grid_spacer(crate::plots::clock(66.0, 54.0)).x_axis_formatter(crate::plots::clock_time);
                            }
                        }
                        // marks that a script chose
                        if let Some(t) = &ax.x_ticks {
                            plot = plot.x_grid_spacer(crate::plots::chosen(t, ax.x_log)).x_axis_formatter(crate::plots::chosen_names(t, ax.x_log));
                        }
                        if let Some(t) = &ax.y_ticks {
                            plot = plot.y_grid_spacer(crate::plots::chosen(t, ax.y_log)).y_axis_formatter(crate::plots::chosen_names(t, ax.y_log));
                        }
                        let right_map = ax.right_axis_map();
                        let mapped_key = format!("{}:{}", fig.name, ax.index);
                        if right_map.is_some() && state.mapped.get(&mapped_key).map(|(g, _)| *g != state.generation).unwrap_or(true) {
                            state.mapped.insert(mapped_key.clone(), (state.generation, ax.series_on_left_axis()));
                        }
                        let categories = ax.category_ticks();
                        if !categories.is_empty() && ax.x_ticks.is_none() {
                            // named groups (box plots): label the integer positions, hide the other marks
                            // the axis only shows labels narrower than the gap between boxes: keep the
                            // name before any " (" detail, then cut to 12 characters
                            let shorten = |l: &str| -> String {
                                let head = l.split(" (").next().unwrap_or(l).trim();
                                let n = head.chars().count();
                                if n > 12 { format!("{}…", head.chars().take(11).collect::<String>()) } else { head.to_string() }
                            };
                            let places = fiduwave_pipeline::Ticks { at: categories.iter().map(|(p, _)| *p).collect(), names: Vec::new() };
                            plot = plot.x_grid_spacer(crate::plots::chosen(&places, false)).x_axis_formatter(move |mark, _| {
                                categories.iter().find(|(p, _)| (p - mark.value).abs() < 1e-6).map(|(_, l)| shorten(l)).unwrap_or_default()
                            });
                        }
                        if let Some(map) = right_map {
                            // two y axes (yyaxis): the right-hand ticks show the original right-axis values
                            let y_log = ax.y_log;
                            plot = plot.custom_y_axes(vec![
                                AxisHints::new_y().label(ax.y_label.clone()).formatter(move |mark, range| {
                                    if y_log { crate::plots::power_of_ten(mark, range) } else { crate::plots::number(mark, range) }
                                }),
                                AxisHints::new_y()
                                    .label(ax.y2_label.clone())
                                    .placement(HPlacement::Right)
                                    .formatter(move |mark, _| fiduwave_help::fmt_num(map.to_right(mark.value))),
                            ]);
                        }
                        if ax.hide_axes {
                            plot = plot.show_axes(false).show_grid(false);
                        } else if shared {
                            plot = plot.show_axes([false, true]);
                        }
                        // 3-D axes: azimuth / elevation controls, with the block's values as defaults
                        let view_key = format!("{}:{}", fig.name, ax.index);
                        let view3d: Option<View3D> = ax.view3d.as_ref().map(|v| {
                            let (az, el) = *state.views.entry(view_key.clone()).or_insert((v.azimuth_deg, v.elevation_deg));
                            View3D { azimuth_deg: az, elevation_deg: el, ..v.clone() }
                        });
                        if ax.view3d.is_some() {
                            ui.horizontal(|ui| {
                                let (az, el) = state.views.get_mut(&view_key).unwrap();
                                let rail = ui.spacing().slider_width;
                                for (name, value, limit, hint) in [
                                    (
                                        "azimuth",
                                        az,
                                        180.0,
                                        "Turns the picture around the vertical axis (MATLAB view azimuth). Dragging the picture does the same.",
                                    ),
                                    (
                                        "elevation",
                                        el,
                                        90.0,
                                        "Looks from further above or below (MATLAB view elevation). Dragging the picture does the same.",
                                    ),
                                ] {
                                    let r = ui.add(egui::Slider::new(value, -limit..=limit).text(name).max_decimals(0)).tip(hint);
                                    crate::tour::mark(
                                        ui.ctx(),
                                        || format!("{name}:{}", ax.index),
                                        egui::Rect::from_min_size(r.rect.min, egui::vec2(rail, r.rect.height())),
                                    );
                                }
                            });
                            // a drag turns the picture instead of moving it
                            plot = plot
                                .show_axes(false)
                                .show_grid(false)
                                .allow_drag(false)
                                .allow_zoom(false)
                                .allow_scroll(false)
                                .allow_boxed_zoom(false)
                                .show_crosshair(false);
                        }
                        if ax.legend && ax.series.iter().any(|s| !s.name.is_empty()) {
                            let corner = match state.corners.get(&mapped_key) {
                                Some((generation, corner)) if *generation == state.generation => *corner,
                                _ => free_corner(ax),
                            };
                            state.corners.insert(mapped_key.clone(), (state.generation, corner));
                            plot = plot.legend(
                                Legend::default()
                                    .position(corner)
                                    .text_style(egui::TextStyle::Small)
                                    .follow_insertion_order(true)
                                    .background_alpha(0.6),
                            );
                        }
                        if link {
                            plot = plot.link_axis(link_id, [true, false]);
                        }
                        if ax.equal_aspect || ax.polar {
                            plot = plot.data_aspect(1.0);
                        }
                        // image texture
                        let tex = ax.image.as_ref().map(|m| {
                            let (lo, hi) = colormap::limits(&m.data, &ax.colormap, true, ax.clim);
                            let key = format!("{}:{}:{}:{}:{}:{:.6}:{:.6}", fig.name, ax.index, m.rows, m.cols, ax.colormap, lo, hi);
                            let slot = format!("{}:{}", fig.name, ax.index);
                            let needs = state.textures.get(&slot).map(|(k, _)| *k != key).unwrap_or(true);
                            if needs {
                                let img = crate::views::matrix_image_mapped(m, &ax.colormap, lo, hi);
                                let options = if m.kind == fiduwave_pipeline::MatrixKind::Scalp {
                                    egui::TextureOptions::LINEAR
                                } else {
                                    egui::TextureOptions::NEAREST
                                };
                                let handle = ui.ctx().load_texture(format!("fig-{slot}"), img, options);
                                state.textures.insert(slot.clone(), (key, handle));
                            }
                            let (x0, x1) = if m.x.len() >= 2 { (m.x[0], m.x[m.x.len() - 1]) } else { (0.0, m.cols as f64) };
                            let (y0, y1) =
                                if m.y.len() >= 2 { (m.y[0].min(m.y[m.y.len() - 1]), m.y[0].max(m.y[m.y.len() - 1])) } else { (0.0, m.rows as f64) };
                            let (y0, y1) = if ax.y_log && y0 > 0.0 { (y0.log10(), y1.log10()) } else { (y0, y1) };
                            let (x0, x1) = if ax.x_log && x0 > 0.0 { (x0.log10(), x1.log10()) } else { (x0, x1) };
                            (
                                state.textures[&slot].1.id(),
                                PlotPoint::new(0.5 * (x0 + x1), 0.5 * (y0 + y1)),
                                egui::vec2((x1 - x0) as f32, (y1 - y0) as f32),
                                lo,
                                hi,
                            )
                        });
                        let polar_r = if ax.polar { ax.series.iter().flat_map(|s| s.y.iter().copied()).fold(0.0f64, f64::max) } else { 0.0 };
                        // a surface is painted as one mesh underneath the plot's lines and labels: the
                        // slot is reserved here and filled once the plot transform is known
                        let mut surface_cells: Vec<SurfaceQuad> = Vec::new();
                        let frame = view3d.as_ref().map(|v| frame3(v, &Bounds3::of(ax), &ax.x_label, &ax.y_label)).unwrap_or_default();
                        let surface_slot = if view3d.is_some() {
                            plot = plot.show_background(false);
                            Some(ui.painter().add(egui::Shape::Noop))
                        } else {
                            None
                        };
                        // the plot takes what the title, the controls and the colour bar leave
                        let has_bar = tex.is_some() && ax.colorbar;
                        let height = top + cell_h - ui.cursor().min.y - if has_bar { 24.0 } else { 2.0 };
                        plot = plot.height(height.max(40.0));
                        let (mut x_range, mut y_range) =
                            (ax.xlim.map(|(a, b)| (tr(a, ax.x_log), tr(b, ax.x_log))), ax.ylim.map(|(a, b)| (tr(a, ax.y_log), tr(b, ax.y_log))));
                        if let (true, Some((x0, x1)), Some((y0, y1))) = (ax.equal_aspect, x_range, y_range) {
                            // one scale for both directions, wide enough for both ranges
                            let (w, h) = ((cell_w - 60.0).max(40.0) as f64, (height - 40.0).max(20.0) as f64);
                            let unit = ((x1 - x0) / w).max((y1 - y0) / h);
                            let around = |a: f64, b: f64, size: f64| (0.5 * (a + b) - 0.5 * unit * size, 0.5 * (a + b) + 0.5 * unit * size);
                            (x_range, y_range) = (Some(around(x0, x1, w)), Some(around(y0, y1, h)));
                        }
                        for [x, y] in also_in_view(ui, ax, cell_w).into_iter().filter(|_| !ax.x_log && !ax.y_log) {
                            plot = plot.include_x(x).include_y(y);
                        }
                        if let Some((a, b)) = x_range {
                            plot = plot.default_x_bounds(a, b);
                        }
                        if let Some((a, b)) = y_range {
                            plot = plot.default_y_bounds(a, b);
                        }
                        if view3d.is_some() {
                            // the same scale from every side: the box is at most 1.58 high, with room for a
                            // name above and for numbers and names below
                            let unit = ((height - 62.0).max(0.5 * height) / 1.58) as f64;
                            // a wide panel is filled by a wide box, as in MATLAB
                            let stretch = (((cell_w - 150.0) as f64 / 1.6) / unit).clamp(1.0, 2.0);
                            plot = plot
                                .data_aspect(1.0 / stretch as f32)
                                .set_margin_fraction(egui::Vec2::ZERO)
                                .include_y(-0.79 - 46.0 / unit)
                                .include_y(0.79 + 16.0 / unit)
                                .include_x(-0.8)
                                .include_x(0.8);
                        }
                        let flat = view3d.is_none();
                        if state.about.get(&mapped_key).is_none_or(|(generation, _)| *generation != state.generation) {
                            let mut about = crate::plots::extent(ax.series.iter().flat_map(|s| s.x.iter().copied())).to_vec();
                            about.extend([ax.xlim, ax.ylim].into_iter().flatten().flat_map(|(a, b)| [a, b]));
                            about.extend([ax.x_log, ax.y_log].map(|log| log as u8 as f64));
                            state.about.insert(mapped_key.clone(), (state.generation, about));
                        }
                        let plot_response = plot.show(ui, |plot_ui| {
                            crate::plots::follow(plot_ui, &state.about[&mapped_key].1);
                            if flat {
                                // panels that share their time axis keep their own heights
                                crate::plots::wheel(plot_ui, [true, !link]);
                            }
                            if let Some((id, centre, size, _, _)) = tex {
                                plot_ui.image(PlotImage::new(String::new(), id, centre, size));
                            }
                            if ax.polar && polar_r > 0.0 {
                                let grey = Color32::from_rgb(120, 125, 135);
                                for k in 1..=4 {
                                    let rr = polar_r * k as f64 / 4.0;
                                    let circle: Vec<[f64; 2]> = (0..=90)
                                        .map(|i| {
                                            let a = i as f64 * std::f64::consts::TAU / 90.0;
                                            [rr * a.cos(), rr * a.sin()]
                                        })
                                        .collect();
                                    plot_ui.line(Line::new(String::new(), PlotPoints::from(circle)).color(grey).width(0.5));
                                }
                                for k in 0..6 {
                                    let a = k as f64 * std::f64::consts::PI / 6.0;
                                    plot_ui.line(
                                        Line::new(
                                            String::new(),
                                            PlotPoints::from(vec![[-polar_r * a.cos(), -polar_r * a.sin()], [polar_r * a.cos(), polar_r * a.sin()]]),
                                        )
                                        .color(grey)
                                        .width(0.5),
                                    );
                                }
                            }
                            let bounds = plot_ui.plot_bounds();
                            let columns = (cell_w * 2.0) as usize;
                            let view_key = format!("{:.6e}:{:.6e}:{columns}:{}", bounds.min()[0], bounds.max()[0], state.generation);
                            let series_list: &[PlotSeries] = match (right_map.is_some(), state.mapped.get(&mapped_key)) {
                                (true, Some((_, mapped))) => mapped.as_slice(),
                                _ => ax.series.as_slice(),
                            };
                            if let Some(v) = &view3d {
                                draw_axes_3d(plot_ui, ax, v, dark, &mut surface_cells);
                            }
                            for (si, s) in series_list.iter().enumerate() {
                                if s.kind == SeriesKind::Line3 {
                                    continue;
                                }
                                // decimated points are cached until the view, the size or the run changes
                                let pts_key = format!("{mapped_key}:{si}");
                                let pts = match state.points.get(&pts_key) {
                                    Some((k, p)) if *k == view_key => p.clone(),
                                    _ => {
                                        let p = series_points(ax, s, columns);
                                        state.points.insert(pts_key, (view_key.clone(), p.clone()));
                                        p
                                    }
                                };
                                draw_series(plot_ui, ax, s, pts, dark);
                            }
                            for (v, _) in &ax.vlines {
                                plot_ui.vline(VLine::new(String::new(), tr(*v, ax.x_log)).color(REFERENCE).style(LineStyle::dashed_dense()));
                            }
                            for (v, _) in &ax.hlines {
                                plot_ui.hline(HLine::new(String::new(), tr(*v, ax.y_log)).color(REFERENCE).style(LineStyle::dashed_dense()));
                            }
                            for (x, y, label) in &ax.texts {
                                plot_ui.text(Text::new(
                                    String::new(),
                                    PlotPoint::new(tr(*x, ax.x_log), tr(*y, ax.y_log)),
                                    RichText::new(label.as_str()).color(text_c),
                                ));
                            }
                        });
                        if let (Some((az, el)), true) =
                            (state.views.get_mut(&view_key).filter(|_| ax.view3d.is_some()), plot_response.response.dragged())
                        {
                            let moved = plot_response.response.drag_delta();
                            *az = (*az - 0.6 * moved.x as f64 + 540.0).rem_euclid(360.0) - 180.0;
                            *el = (*el + 0.6 * moved.y as f64).clamp(-90.0, 90.0);
                        }
                        crate::tour::mark(ui.ctx(), || format!("plot:{}", ax.index), plot_response.response.rect);
                        // names of reference lines sit at the edge of the view. They are painted over the plot:
                        // as parts of it they would widen the view a little more in every frame
                        let transform = &plot_response.transform;
                        let inside = *transform.frame();
                        let over = ui.painter().with_clip_rect(inside);
                        let font = egui::FontId::proportional(11.5);
                        for (v, label) in ax.vlines.iter().filter(|(_, l)| !l.is_empty()) {
                            let x = transform.position_from_point(&PlotPoint::new(tr(*v, ax.x_log), 0.0)).x;
                            over.text(egui::pos2(x + 4.0, inside.min.y + 3.0), egui::Align2::LEFT_TOP, label, font.clone(), REFERENCE);
                        }
                        for (v, label) in ax.hlines.iter().filter(|(_, l)| !l.is_empty()) {
                            let y = transform.position_from_point(&PlotPoint::new(0.0, tr(*v, ax.y_log))).y;
                            over.text(egui::pos2(inside.min.x + 6.0, y - 2.0), egui::Align2::LEFT_BOTTOM, label, font.clone(), REFERENCE);
                        }
                        if let Some(slot) = surface_slot {
                            let mesh_mode = view3d.as_ref().map(|v| v.mode == "mesh").unwrap_or(false);
                            let mesh = surface_mesh(&surface_cells, transform, mesh_mode);
                            let place = |p: &(f64, f64)| transform.position_from_point(&PlotPoint::new(p.0, p.1));
                            let lines = |all: &[[(f64, f64); 2]], color: Color32| -> Vec<egui::Shape> {
                                all.iter().map(|[a, b]| egui::Shape::line_segment([place(a), place(b)], egui::Stroke::new(1.0, color))).collect()
                            };
                            // walls and floor behind, the surface in front of them
                            let mut shapes = lines(&frame.grid, if dark { Color32::from_rgb(58, 63, 74) } else { Color32::from_rgb(218, 221, 227) });
                            shapes
                                .extend(lines(&frame.edges, if dark { Color32::from_rgb(132, 139, 152) } else { Color32::from_rgb(110, 114, 122) }));
                            shapes.push(egui::Shape::mesh(mesh));
                            over.set(slot, egui::Shape::Vec(shapes));
                            for (texts, size, away) in [(&frame.marks, 11.0, 13.0), (&frame.names, 12.5, 31.0)] {
                                for (p, d, text) in texts {
                                    let away = if d.0 == 0.0 { 10.0 } else { away };
                                    let at = place(p) + egui::vec2(d.0 as f32, -d.1 as f32) * away;
                                    over.text(at, egui::Align2::CENTER_CENTER, text, egui::FontId::proportional(size), text_c);
                                }
                            }
                        }
                        if let (Some((_, _, _, lo, hi)), true) = (tex, ax.colorbar) {
                            ui.horizontal(|ui| {
                                let (rect, _) = ui.allocate_exact_size(egui::vec2(120.0, 8.0), egui::Sense::hover());
                                for i in 0..24 {
                                    let t = i as f32 / 23.0;
                                    let c = colormap::color(&ax.colormap, t);
                                    let x = rect.left() + rect.width() * i as f32 / 24.0;
                                    ui.painter().rect_filled(
                                        egui::Rect::from_min_size(egui::pos2(x, rect.top()), egui::vec2(rect.width() / 24.0 + 0.5, rect.height())),
                                        0.0,
                                        Color32::from_rgb(c[0], c[1], c[2]),
                                    );
                                }
                                ui.label(RichText::new(format!("{} … {}", fiduwave_help::fmt_num(lo), fiduwave_help::fmt_num(hi))).small());
                            });
                        }
                    });
                });
            }
        });
    }
}
