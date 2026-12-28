//! Additional editor windows: heat map (spectrograms, scalograms, connectivity, images, epochs),
//! pole–zero plot, frequency response (magnitude, phase, group delay), Poincaré plot,
//! histogram, generic curve viewer and a values/text table.

use egui::{Color32, RichText};
use egui_plot::{Line, MarkerShape, Plot, PlotImage, PlotPoint, PlotPoints, Points, Polygon};
use fiduwave_dsp::Complex64;
use fiduwave_pipeline::{FilterDesign, Matrix, MatrixKind, StepOutput, Value};
use std::f64::consts::PI;

/// The block category whose colour represents a signal type (channel dots in the Signals pane).
pub fn category_of_type(t: fiduwave_signal_model::SignalType) -> Option<fiduwave_pipeline::Category> {
    use fiduwave_pipeline::Category;
    use fiduwave_signal_model::SignalType as S;
    Some(match t {
        S::Ecg => Category::Ecg,
        S::Ppg => Category::Ppg,
        S::Eda => Category::Eda,
        S::Emg => Category::Emg,
        S::Eeg => Category::Eeg,
        S::Eog | S::Gaze | S::Pupil => Category::Eyes,
        S::Neural => Category::Neurons,
        S::Accelerometer | S::Gyroscope | S::Force => Category::Movement,
        S::BloodPressure | S::Impedance => Category::Circulation,
        S::OxygenSaturation | S::Airflow | S::Capnogram => Category::Respiration,
        S::Activity | S::SleepStage | S::Temperature => Category::Sleep,
        S::Glucose | S::Egg => Category::Metabolism,
        S::Respiration => Category::Respiration,
        S::Audio => Category::Audio,
        S::LungSound => Category::LungSound,
        S::HeartSound => Category::HeartSound,
        S::Fnirs => Category::Fnirs,
        S::Bold => Category::Fmri,
        S::RrIntervals => Category::Hrv,
        _ => return None,
    })
}

/// A colour of the viridis map.
pub fn viridis(t: f32) -> Color32 {
    let c = fiduwave_pipeline::colormap::color("viridis", t);
    Color32::from_rgb(c[0], c[1], c[2])
}

/// Texture pixels for a matrix with a named colour map (MATLAB colormap names, viridis, diverging).
pub fn matrix_image_mapped(m: &Matrix, map: &str, lo: f64, hi: f64) -> egui::ColorImage {
    let (rows, cols) = (m.rows.max(1), m.cols.max(1));
    let max_dim = 2048usize;
    let (out_rows, out_cols) = (rows.min(max_dim), cols.min(max_dim));
    let mut pixels = Vec::with_capacity(out_rows * out_cols);
    let colours = fiduwave_pipeline::colormap::table(map);
    // row 0 is drawn at the bottom for spectrogram-like matrices whose y axis ascends; when the
    // y values descend (MATLAB cwt order: highest frequency first) row 0 belongs at the top
    let descending = m.y.len() >= 2 && m.y[0] > m.y[m.y.len() - 1];
    let flip =
        !matches!(m.kind, MatrixKind::Image | MatrixKind::Connectivity | MatrixKind::Table | MatrixKind::Epochs | MatrixKind::Features) != descending;
    for r_out in 0..out_rows {
        let r_src = if flip { (out_rows - 1 - r_out) * rows / out_rows } else { r_out * rows / out_rows };
        for c_out in 0..out_cols {
            let c_src = c_out * cols / out_cols;
            let v = m.data.get(r_src * cols + c_src).copied().unwrap_or(f64::NAN);
            if v.is_nan() {
                // where there is no value there is no colour
                pixels.push(Color32::TRANSPARENT);
                continue;
            }
            let t = if v.is_finite() && hi > lo { ((v - lo) / (hi - lo)) as f32 } else { 0.0 };
            let c = fiduwave_pipeline::colormap::at(&colours, t);
            pixels.push(Color32::from_rgb(c[0], c[1], c[2]));
        }
    }
    egui::ColorImage::new([out_cols, out_rows], pixels)
}

/// Cached texture of the last matrix shown.
pub struct HeatCache {
    pub key: String,
    /// Identity of the matrix and clip setting the colour limits were computed for.
    pub limits_key: String,
    pub raw_limits: (f64, f64),
    pub texture: egui::TextureHandle,
}

pub struct HeatSettings {
    /// The chosen colour map; `None` is the usual one for the kind of matrix.
    pub map: Option<&'static str>,
    pub percentile_clip: bool,
    pub show_extra: bool,
}

impl Default for HeatSettings {
    fn default() -> Self {
        HeatSettings { map: None, percentile_clip: true, show_extra: false }
    }
}

/// Which matrix to show for a step output: the value, or the extra when requested/only option.
pub fn matrix_of(out: &StepOutput, prefer_extra: bool) -> Option<&Matrix> {
    let main = out.value.as_matrix();
    let extra = out.extra.as_ref().and_then(|v| v.as_matrix());
    if prefer_extra { extra.or(main) } else { main.or(extra) }
}

/// The colours of a matrix with their numbers, drawn from top (largest) to bottom.
fn colour_bar(ui: &mut egui::Ui, rect: egui::Rect, map: &str, lo: f64, hi: f64, pal: &crate::theme::Palette) {
    let bar = egui::Rect::from_min_size(rect.min, egui::vec2(12.0, rect.height()));
    let n = 64;
    for i in 0..n {
        let t = 1.0 - (i as f32 + 0.5) / n as f32;
        let c = fiduwave_pipeline::colormap::color(map, t);
        let y = bar.min.y + bar.height() * i as f32 / n as f32;
        ui.painter().rect_filled(
            egui::Rect::from_min_size(egui::pos2(bar.min.x, y), egui::vec2(bar.width(), bar.height() / n as f32 + 0.6)),
            0.0,
            Color32::from_rgb(c[0], c[1], c[2]),
        );
    }
    ui.painter().rect_stroke(bar, 0.0, egui::Stroke::new(1.0, pal.border_strong), egui::StrokeKind::Outside);
    let font = egui::FontId::proportional(11.0);
    let ticks = if bar.height() > 90.0 { 5 } else { 3 };
    for i in 0..ticks {
        let f = i as f32 / (ticks - 1) as f32;
        let v = hi + (lo - hi) * f as f64;
        let y = bar.min.y + bar.height() * f;
        let align = if i == 0 {
            egui::Align2::LEFT_TOP
        } else if i + 1 == ticks {
            egui::Align2::LEFT_BOTTOM
        } else {
            egui::Align2::LEFT_CENTER
        };
        ui.painter().text(egui::pos2(bar.max.x + 5.0, y), align, fiduwave_help::fmt_num(v), font.clone(), pal.text_weak);
    }
}

/// A matrix whose rows and columns are named (channels, classes): cells with names and numbers.
fn named_grid(ui: &mut egui::Ui, area: egui::Rect, m: &Matrix, texture: egui::TextureId, map: &str, lo: f64, hi: f64, pal: &crate::theme::Palette) {
    let font = egui::FontId::proportional(11.5);
    let galley = |ui: &egui::Ui, text: &str, colour: Color32| ui.painter().layout_no_wrap(text.to_string(), font.clone(), colour);
    let widest = |ui: &egui::Ui, names: &[String]| names.iter().map(|l| galley(ui, l, pal.text).size().x).fold(0.0f32, f32::max);
    let names = |list: &[String], n: usize| -> Vec<String> { (0..n).map(|i| list.get(i).cloned().unwrap_or_else(|| (i + 1).to_string())).collect() };
    let (rows, cols) = (names(&m.row_labels, m.rows), names(&m.col_labels, m.cols));
    let left = widest(ui, &rows).min(area.width() * 0.3) + 10.0;
    let wide_names = widest(ui, &cols);
    let cell = ((area.width() - left) / m.cols as f32).min((area.height() - 20.0) / m.rows as f32).max(6.0);
    let cell_w = if wide_names + 6.0 > cell { ((area.width() - left) / m.cols as f32).min(wide_names + 6.0).max(cell) } else { cell };
    let upright = wide_names + 4.0 > cell_w;
    let below = if upright { wide_names.min(80.0) + 8.0 } else { 20.0 };
    let cell_h = ((area.height() - below) / m.rows as f32).clamp(6.0, cell_w.max(6.0));
    let size = egui::vec2(cell_w * m.cols as f32, cell_h * m.rows as f32);
    let origin = egui::pos2(area.min.x + left + ((area.width() - left - size.x) / 2.0).max(0.0), area.min.y);
    let grid = egui::Rect::from_min_size(origin, size);
    let painter = ui.painter().with_clip_rect(area);
    painter.image(texture, grid, egui::Rect::from_min_max(egui::pos2(0.0, 0.0), egui::pos2(1.0, 1.0)), Color32::WHITE);
    let cell_rect =
        |r: usize, c: usize| egui::Rect::from_min_size(origin + egui::vec2(c as f32 * cell_w, r as f32 * cell_h), egui::vec2(cell_w, cell_h));
    if cell_w >= 34.0 && cell_h >= 17.0 {
        for r in 0..m.rows {
            for c in 0..m.cols {
                let v = m.get(r, c);
                let t = if hi > lo { ((v - lo) / (hi - lo)) as f32 } else { 0.0 };
                let [cr, cg, cb] = fiduwave_pipeline::colormap::color(map, t);
                let light = 0.299 * cr as f32 + 0.587 * cg as f32 + 0.114 * cb as f32;
                let text = if v.abs() < 100.0 && v.fract() != 0.0 { format!("{v:.2}") } else { fiduwave_help::fmt_num(v) };
                painter.text(
                    cell_rect(r, c).center(),
                    egui::Align2::CENTER_CENTER,
                    text,
                    egui::FontId::proportional(11.0),
                    if light > 135.0 { Color32::from_rgb(16, 18, 24) } else { Color32::from_rgb(240, 242, 248) },
                );
            }
        }
    }
    for (r, name) in rows.iter().enumerate() {
        if cell_h >= 10.0 || r % 2 == 0 {
            painter.text(egui::pos2(origin.x - 6.0, cell_rect(r, 0).center().y), egui::Align2::RIGHT_CENTER, name, font.clone(), pal.text);
        }
    }
    for (c, name) in cols.iter().enumerate() {
        let x = cell_rect(0, c).center().x;
        if upright {
            let g = galley(ui, name, pal.text);
            let at = egui::pos2(x - g.size().y / 2.0, grid.max.y + 5.0 + g.size().x);
            painter.add(egui::epaint::TextShape::new(at, g, pal.text).with_angle(-std::f32::consts::FRAC_PI_2));
        } else {
            painter.text(egui::pos2(x, grid.max.y + 4.0), egui::Align2::CENTER_TOP, name, font.clone(), pal.text);
        }
    }
    if let Some(p) = ui.ctx().pointer_hover_pos().filter(|p| grid.contains(*p) && ui.rect_contains_pointer(grid)) {
        let (r, c) = ((((p.y - grid.min.y) / cell_h) as usize).min(m.rows - 1), (((p.x - grid.min.x) / cell_w) as usize).min(m.cols - 1));
        painter.rect_stroke(cell_rect(r, c), 0.0, egui::Stroke::new(1.5, Color32::WHITE), egui::StrokeKind::Inside);
        hover_note(ui, p, &format!("{} and {}: {}", rows[r], cols[c], fiduwave_help::fmt_num(m.get(r, c))), pal);
    }
}

/// A small note beside the pointer.
fn hover_note(ui: &egui::Ui, at: egui::Pos2, text: &str, pal: &crate::theme::Palette) {
    let painter = ui.ctx().layer_painter(egui::LayerId::new(egui::Order::Tooltip, egui::Id::unique("view-note")));
    let galley = painter.layout_no_wrap(text.to_string(), egui::FontId::proportional(12.5), pal.text);
    let size = galley.size() + egui::vec2(14.0, 8.0);
    let screen = ui.ctx().content_rect();
    let min = egui::pos2((at.x + 14.0).min(screen.max.x - size.x - 4.0), (at.y - size.y - 6.0).max(screen.min.y + 4.0));
    let rect = egui::Rect::from_min_size(min, size);
    painter.rect(rect, 5.0, pal.bg_panel, egui::Stroke::new(1.0, pal.border_strong), egui::StrokeKind::Outside);
    painter.galley(rect.min + egui::vec2(7.0, 4.0), galley, pal.text);
}

#[allow(clippy::too_many_arguments)]
pub fn heatmap_ui(
    ui: &mut egui::Ui,
    key: &str,
    m: &Matrix,
    settings: &mut HeatSettings,
    cache: &mut Option<HeatCache>,
    dark: bool,
    level: fiduwave_help::HelpLevel,
    focus: &mut crate::help_ui::HelpFocus,
) {
    use crate::help_ui::attach_plain;
    let pal = crate::theme::palette(dark);
    // pictures look right in grey unless the user chose a map
    let head = m.kind == MatrixKind::Scalp;
    let picture = m.kind == MatrixKind::Image || head;
    // a head with values on both sides of zero shows them in two colours
    let two_sided = head && m.min_max().0 < 0.0 && m.min_max().1 > 0.0;
    let map: &'static str = settings.map.unwrap_or(if head {
        if two_sided { "diverging" } else { "viridis" }
    } else if picture {
        "gray"
    } else {
        "viridis"
    });
    ui.horizontal(|ui| {
        let what = if m.value_label.is_empty() { String::new() } else { format!("  |  colour: {}", m.value_label) };
        let size = if head { format!("{} electrodes, seen from above", m.col_labels.len()) } else { format!("{} rows, {} columns", m.rows, m.cols) };
        ui.label(RichText::new(format!("{size}{what}")).small().weak());
        let combo = egui::ComboBox::from_id_salt("heat-map").selected_text(map).width(100.0).show_ui(ui, |ui| {
            for name in fiduwave_pipeline::colormap::NAMES {
                if ui.selectable_label(map == *name, *name).clicked() {
                    settings.map = Some(name);
                }
            }
        });
        attach_plain(combo.response, "control.color_map", level, focus);
        let r = ui.checkbox(&mut settings.percentile_clip, "ignore outliers");
        attach_plain(r, "control.color_clip", level, focus);
    });
    if m.rows == 0 || m.cols == 0 {
        ui.label("empty matrix");
        return;
    }
    // colour limits are computed once per matrix and setting (the percentile sort is not per frame)
    let limits_key = format!("{key}:{}:{}:{}:{}", m.rows, m.cols, m.data.len(), settings.percentile_clip);
    let raw_limits = match cache.as_ref().filter(|c| c.limits_key == limits_key) {
        Some(c) => c.raw_limits,
        None if settings.percentile_clip && m.data.len() > 200 => {
            let mut v: Vec<f64> = m.data.iter().copied().filter(|x| x.is_finite()).collect();
            if v.is_empty() {
                (0.0, 1.0)
            } else {
                v.sort_by(|a, b| a.total_cmp(b));
                (v[(v.len() as f64 * 0.02) as usize], v[((v.len() as f64 * 0.98) as usize).min(v.len() - 1)])
            }
        }
        None => m.min_max(),
    };
    let (lo, hi) = raw_limits;
    let (lo, hi) = if map == "diverging" { (-lo.abs().max(hi.abs()), lo.abs().max(hi.abs())) } else { (lo, hi) };
    let full_key = format!("{key}:{}:{}:{}:{map}:{lo:.6}:{hi:.6}", m.rows, m.cols, m.data.len());
    if cache.as_ref().is_none_or(|c| c.key != full_key) {
        let img = matrix_image_mapped(m, map, lo, hi);
        let options = if picture { egui::TextureOptions::LINEAR } else { egui::TextureOptions::NEAREST };
        let texture = ui.ctx().load_texture(format!("heat-{key}"), img, options);
        *cache = Some(HeatCache { key: full_key, limits_key, raw_limits, texture });
    }
    let Some(c) = cache.as_ref() else { return };
    let area = ui.available_rect_before_wrap();
    let area = egui::Rect::from_min_max(area.min, egui::pos2(area.max.x, area.max.y.max(area.min.y + 110.0)));
    const BAR: f32 = 74.0;
    let main = egui::Rect::from_min_max(area.min, egui::pos2(area.max.x - BAR, area.max.y));
    let named = matches!(m.kind, MatrixKind::Connectivity | MatrixKind::Table) && !m.row_labels.is_empty() && m.rows <= 64 && m.cols <= 64;
    if named {
        ui.allocate_rect(area, egui::Sense::hover());
        named_grid(ui, main, m, c.texture.id(), map, lo, hi, &pal);
        colour_bar(
            ui,
            egui::Rect::from_min_max(egui::pos2(main.max.x + 12.0, area.min.y + 2.0), egui::pos2(area.max.x, area.max.y - 24.0)),
            map,
            lo,
            hi,
            &pal,
        );
        return;
    }
    let x0 = m.x.first().copied().unwrap_or(0.0);
    let x1 = m.x.last().copied().unwrap_or(m.cols as f64);
    let ya = m.y.first().copied().unwrap_or(0.0);
    let yb = m.y.last().copied().unwrap_or(m.rows as f64);
    let (x0, x1) = if x1 > x0 { (x0, x1) } else { (0.0, m.cols as f64) };
    let (y0, y1) = if yb != ya { (ya.min(yb), ya.max(yb)) } else { (0.0, m.rows as f64) };
    // geometric (log-spaced) axes such as CWT scalograms are shown in log10 space, where the rows are evenly spaced
    let log_y = m.log_scale && y0 > 0.0 && m.y.len() >= 2;
    let (y0, y1) = if log_y { (y0.log10(), y1.log10()) } else { (y0, y1) };
    let centre = PlotPoint::new(0.5 * (x0 + x1), 0.5 * (y0 + y1));
    let size = egui::vec2((x1 - x0) as f32, (y1 - y0) as f32);
    let (xl, yl) = (
        if m.x_label.is_empty() { "column".to_string() } else { m.x_label.clone() },
        if m.y_label.is_empty() { "row".to_string() } else { m.y_label.clone() },
    );
    // a picture keeps its proportions and the plot hugs it
    let height = main.height();
    let width = if picture { ((height - 34.0) * (x1 - x0) as f32 / (y1 - y0) as f32 + 52.0).clamp(120.0, main.width()) } else { main.width() };
    let left = main.min.x + if picture { ((main.width() - width) / 2.0).max(0.0) } else { 0.0 };
    let place = egui::Rect::from_min_size(egui::pos2(left, main.min.y), egui::vec2(width, height));
    let (value_unit, x_name, y_name) = (m.value_label.clone(), xl.clone(), yl.clone());
    let look_up = |x: f64, y: f64| -> Option<f64> {
        let (fx, fy) = ((x - x0) / (x1 - x0), (y - y0) / (y1 - y0));
        if !(0.0..=1.0).contains(&fx) || !(0.0..=1.0).contains(&fy) {
            return None;
        }
        let c = ((fx * m.cols as f64) as usize).min(m.cols - 1);
        let up = ((fy * m.rows as f64) as usize).min(m.rows - 1);
        let descending = m.y.len() >= 2 && m.y[0] > m.y[m.y.len() - 1];
        let rows_go_up =
            !matches!(m.kind, MatrixKind::Image | MatrixKind::Connectivity | MatrixKind::Table | MatrixKind::Epochs | MatrixKind::Features)
                != descending;
        Some(m.get(if rows_go_up { up } else { m.rows - 1 - up }, c))
    };
    let mut plot = crate::plots::nice(Plot::new(("heatmap", key)))
        .width(place.width())
        .height(place.height())
        .x_axis_label(xl)
        .y_axis_label(yl)
        .show_grid(false)
        .set_margin_fraction(egui::Vec2::ZERO);
    if picture {
        plot = plot.data_aspect(1.0);
    }
    if x_name.starts_with("time (s)") && x1 - x0 > 1000.0 {
        plot = plot.x_grid_spacer(crate::plots::clock(70.0, 58.0)).x_axis_formatter(crate::plots::clock_time).x_axis_label("time");
    }
    if head {
        // the nose and the ears stand out of the map
        plot = plot.show_axes(false).x_axis_label("").y_axis_label("").include_y(1.18).include_y(-1.06).include_x(-1.12).include_x(1.12);
    }
    if log_y {
        plot = plot.y_grid_spacer(crate::plots::decades).y_axis_formatter(crate::plots::power_of_ten);
    }
    // the columns of a table keep their names, as much of them as fits
    let col_names = if m.x.is_empty() && m.col_labels.len() == m.cols { m.col_labels.clone() } else { Vec::new() };
    if !col_names.is_empty() && m.cols <= 24 {
        let width = (x1 - x0) / m.cols as f64;
        let room = (place.width() - 60.0) / m.cols as f32 - 8.0;
        let cut =
            |name: &String| crate::timeline::fitting(ui.painter(), name, egui::FontId::proportional(13.0), Color32::WHITE, room).text().to_string();
        let names =
            fiduwave_pipeline::Ticks { at: (0..m.cols).map(|c| x0 + (c as f64 + 0.5) * width).collect(), names: col_names.iter().map(cut).collect() };
        plot = plot.x_grid_spacer(crate::plots::chosen(&names, false)).x_axis_formatter(crate::plots::chosen_names(&names, false)).x_axis_label("");
    }
    plot = plot.label_formatter(move |at| {
        let p = match at {
            egui_plot::HoverPosition::NearDataPoint { position, .. } | egui_plot::HoverPosition::Elsewhere { position } => position,
        };
        let v = look_up(p.x, p.y)?;
        let y = if log_y { 10f64.powf(p.y) } else { p.y };
        let x = col_names.get(((p.x - x0) / (x1 - x0) * m.cols as f64) as usize).cloned().unwrap_or_else(|| fiduwave_help::fmt_num(p.x));
        Some(format!(
            "{x_name}: {x}\n{y_name}: {}\n{}{}",
            fiduwave_help::fmt_num(y),
            fiduwave_help::fmt_num(v),
            if value_unit.is_empty() { String::new() } else { format!(" ({value_unit})") }
        ))
    });
    let texture = c.texture.id();
    ui.scope_builder(egui::UiBuilder::new().max_rect(place), |ui| {
        plot.show(ui, |plot_ui| {
            crate::plots::wheel(plot_ui, [true, true]);
            plot_ui.image(PlotImage::new("matrix", texture, centre, size));
            if head {
                draw_head(plot_ui, &m.col_labels, pal.text);
            }
        });
    });
    let bar_x = if picture { place.max.x + 12.0 } else { main.max.x + 12.0 };
    colour_bar(ui, egui::Rect::from_min_max(egui::pos2(bar_x, area.min.y + 2.0), egui::pos2(area.max.x, area.max.y - 40.0)), map, lo, hi, &pal);
    ui.allocate_rect(area, egui::Sense::hover());
}

/// The outline of a head from above and its electrodes.
fn draw_head(plot_ui: &mut egui_plot::PlotUi<'_>, electrodes: &[String], ink: Color32) {
    for line in fiduwave_biosignal::montage::outline() {
        plot_ui.line(Line::new("", PlotPoints::from(line.into_iter().map(|(x, y)| [x, y]).collect::<Vec<_>>())).color(ink).width(1.8));
    }
    for name in electrodes {
        let Some(p) = fiduwave_biosignal::montage::electrode(name).and_then(|n| fiduwave_biosignal::montage::position_of(&n)) else { continue };
        let (x, y) = fiduwave_biosignal::montage::from_above(p);
        plot_ui.points(Points::new("", PlotPoints::from(vec![[x, y]])).radius(2.4).color(Color32::BLACK));
        if electrodes.len() <= 40 {
            plot_ui.text(egui_plot::Text::new("", PlotPoint::new(x, y + 0.055), RichText::new(name).size(11.0).color(Color32::BLACK)));
        }
    }
}

/// A power spectrum in decibels, filled down to its floor.
pub fn spectrum_plot(ui: &mut egui::Ui, id: &str, points: Vec<[f64; 2]>, log_x: bool) -> egui::Response {
    let violet = Color32::from_rgb(190, 120, 255);
    // single deep holes, such as the empty value at 0 Hz, must not flatten the curve: the view
    // starts where two percent of the values lie lower, and never shows more than 120 dB
    let mut levels: Vec<f64> = points.iter().map(|p| p[1]).filter(|v| v.is_finite()).collect();
    levels.sort_by(f64::total_cmp);
    let highest = levels.last().copied().unwrap_or(0.0);
    let lowest = levels.get(levels.len().div_ceil(50)).copied().unwrap_or(highest).max(highest - 120.0);
    let room = (0.05 * (highest - lowest)).max(1.0);
    let mut plot =
        crate::plots::nice(Plot::new(id)).height(ui.available_height().max(100.0)).x_axis_label("frequency (Hz)").y_axis_label("power (dB)");
    if highest > lowest {
        plot = plot.default_y_bounds(lowest - room, highest + room);
    }
    if log_x {
        plot = plot.x_grid_spacer(crate::plots::decades).x_axis_formatter(crate::plots::power_of_ten);
    }
    plot.label_formatter(move |at| {
        let p = match at {
            egui_plot::HoverPosition::NearDataPoint { position, .. } | egui_plot::HoverPosition::Elsewhere { position } => position,
        };
        Some(format!("{} Hz\n{:.1} dB", fiduwave_help::fmt_num(if log_x { 10f64.powf(p.x) } else { p.x }), p.y))
    })
    .show(ui, |p| {
        crate::plots::follow(p, &crate::plots::extent(points.iter().map(|p| p[0])));
        crate::plots::wheel(p, [true, true]);
        p.line(Line::new("spectrum", PlotPoints::from(points)).color(violet).width(1.6).fill((lowest - room) as f32).fill_alpha(0.12));
    })
    .response
}

/// Zeros and poles of a filter design in the z-plane.
pub fn polezero_ui(ui: &mut egui::Ui, fd: &FilterDesign, dark: bool) {
    let (zeros, poles) = fd.zeros_poles();
    ui.label(
        RichText::new(format!(
            "{} · order {} · {}, {} · {}",
            fd.name,
            fd.order,
            fiduwave_help::count(zeros.len(), "zero"),
            fiduwave_help::count(poles.len(), "pole"),
            if fd.is_stable() { "stable" } else { "UNSTABLE" }
        ))
        .small()
        .weak(),
    );
    let circle: Vec<[f64; 2]> = (0..=200)
        .map(|k| {
            let a = 2.0 * PI * k as f64 / 200.0;
            [a.cos(), a.sin()]
        })
        .collect();
    let grid_c = if dark { Color32::from_rgb(120, 125, 135) } else { Color32::from_rgb(120, 120, 120) };
    let zc = Color32::from_rgb(90, 200, 255);
    let pc = Color32::from_rgb(255, 110, 110);
    let z_pts: Vec<[f64; 2]> = zeros.iter().map(|c| [c.re, c.im]).collect();
    let p_pts: Vec<[f64; 2]> = poles.iter().map(|c| [c.re, c.im]).collect();
    let h = (ui.available_height() - 40.0).max(120.0).min(ui.available_width().max(120.0));
    ui.vertical_centered(|ui| {
        crate::plots::nice(Plot::new("polezero"))
            .height(h)
            .width(h)
            .data_aspect(1.0)
            .x_axis_label("real")
            .y_axis_label("imaginary")
            .include_x(-1.6)
            .include_x(1.6)
            .include_y(-1.6)
            .include_y(1.6)
            .show(ui, |plot_ui| {
                crate::plots::wheel(plot_ui, [true, true]);
                plot_ui.line(Line::new("unit circle", PlotPoints::from(circle)).color(grid_c).width(1.0));
                plot_ui.line(Line::new("re axis", PlotPoints::from(vec![[-1.5, 0.0], [1.5, 0.0]])).color(grid_c).width(0.5));
                plot_ui.line(Line::new("im axis", PlotPoints::from(vec![[0.0, -1.5], [0.0, 1.5]])).color(grid_c).width(0.5));
                plot_ui.points(Points::new("zeros", PlotPoints::from(z_pts)).shape(MarkerShape::Circle).radius(6.0).filled(false).color(zc));
                plot_ui.points(Points::new("poles", PlotPoints::from(p_pts)).shape(MarkerShape::Cross).radius(7.0).color(pc));
            });
    });
    let fmt = |c: &Complex64| format!("{:.4}{}{:.4}j", c.re, if c.im >= 0.0 { "+" } else { "−" }, c.im.abs());
    ui.collapsing("coefficients", |ui| {
        ui.label(RichText::new(format!("b = [{}]", fd.b.iter().map(|v| format!("{v:.6}")).collect::<Vec<_>>().join(", "))).small().monospace());
        ui.label(RichText::new(format!("a = [{}]", fd.a.iter().map(|v| format!("{v:.6}")).collect::<Vec<_>>().join(", "))).small().monospace());
        ui.label(RichText::new(format!("zeros: {}", zeros.iter().map(fmt).collect::<Vec<_>>().join("  "))).small().monospace());
        ui.label(RichText::new(format!("poles: {}", poles.iter().map(fmt).collect::<Vec<_>>().join("  "))).small().monospace());
    });
}

/// Magnitude (dB), phase (unwrapped) and group delay of a filter design.
pub fn freq_response_ui(ui: &mut egui::Ui, fd: &FilterDesign, log_x: &mut bool) -> egui::Response {
    let n = 1024;
    let fs = fd.fs;
    let freqs: Vec<f64> = (1..=n).map(|k| k as f64 * fs / (2.0 * n as f64)).collect();
    let resp = fd.response(&freqs);
    let mag: Vec<[f64; 2]> =
        freqs.iter().zip(&resp).map(|(f, c)| [if *log_x { f.max(1e-6).log10() } else { *f }, 20.0 * c.norm().max(1e-8).log10()]).collect();
    // below -100 dB nothing is left to see; the view starts there and can be dragged further
    let highest = mag.iter().map(|p| p[1]).fold(f64::MIN, f64::max);
    let lowest = mag.iter().map(|p| p[1]).fold(f64::MAX, f64::min).clamp(highest - 100.0, highest - 10.0);
    let phase = fiduwave_dsp::transforms::unwrap_phase(&resp.iter().map(|c| c.im.atan2(c.re)).collect::<Vec<_>>());
    let ph: Vec<[f64; 2]> = freqs.iter().zip(&phase).map(|(f, p)| [if *log_x { f.max(1e-6).log10() } else { *f }, *p]).collect();
    let gd = fd.group_delay(&freqs);
    let gd_ms: Vec<[f64; 2]> =
        freqs.iter().zip(&gd).filter(|(_, g)| g.is_finite()).map(|(f, g)| [if *log_x { f.max(1e-6).log10() } else { *f }, g / fs * 1000.0]).collect();
    let toggle = ui
        .horizontal(|ui| {
            let r = ui.checkbox(log_x, "log frequency");
            ui.label(RichText::new(format!("{} · {}", fd.name, fd.description)).small().weak());
            r
        })
        .inner;
    let log = *log_x;
    let extent = crate::plots::extent(mag.iter().map(|p| p[0]));
    let xl = "frequency (Hz)";
    let size = ui.available_size();
    let (w, h) = ((size.x - 8.0) / 2.0, size.y.max(150.0));
    let plot = |name: &'static str, height: f32, label: &'static str| {
        let p = crate::plots::nice(Plot::new(name)).width(w).height(height).x_axis_label(xl).y_axis_label(label);
        if log { p.x_grid_spacer(crate::plots::decades).x_axis_formatter(crate::plots::power_of_ten) } else { p }
    };
    ui.horizontal_top(|ui| {
        plot("fr_mag", h, "magnitude (dB)").default_y_bounds(lowest - 3.0, highest + 4.0).show(ui, |p| {
            crate::plots::follow(p, &extent);
            crate::plots::wheel(p, [true, true]);
            p.line(Line::new("magnitude", PlotPoints::from(mag)).color(Color32::from_rgb(90, 170, 255)).width(1.8));
            p.hline(egui_plot::HLine::new("-3 dB", -3.0).color(Color32::from_rgb(200, 120, 60)).width(0.7));
        });
        ui.vertical(|ui| {
            plot("fr_phase", h / 2.0 - 4.0, "phase (rad)").show(ui, |p| {
                crate::plots::follow(p, &extent);
                crate::plots::wheel(p, [true, true]);
                p.line(Line::new("phase", PlotPoints::from(ph)).color(Color32::from_rgb(200, 160, 255)));
            });
            plot("fr_gd", h / 2.0 - 4.0, "delay (ms)").show(ui, |p| {
                crate::plots::follow(p, &extent);
                crate::plots::wheel(p, [true, true]);
                p.line(Line::new("group delay", PlotPoints::from(gd_ms)).color(Color32::from_rgb(120, 220, 160)));
            });
        });
    });
    toggle
}

/// Poincaré plot of RR intervals with the SD1/SD2 ellipse, and its numbers beside it.
pub fn poincare_ui(ui: &mut egui::Ui, rr_ms: &[f64], dark: bool) {
    if rr_ms.len() < 3 {
        ui.label("Needs at least three RR intervals (run a beat detector and select it).");
        return;
    }
    let pal = crate::theme::palette(dark);
    let pts: Vec<[f64; 2]> = rr_ms.windows(2).map(|w| [w[0], w[1]]).collect();
    let diff: Vec<f64> = rr_ms.windows(2).map(|w| w[1] - w[0]).collect();
    let sd1 = (fiduwave_dsp::stats::variance(&diff, 1) / 2.0).sqrt();
    let sd2 = (2.0 * fiduwave_dsp::stats::variance(rr_ms, 1) - fiduwave_dsp::stats::variance(&diff, 1) / 2.0).max(0.0).sqrt();
    let m = fiduwave_dsp::stats::mean(rr_ms);
    let ellipse: Vec<[f64; 2]> = (0..=120)
        .map(|k| {
            let a = 2.0 * PI * k as f64 / 120.0;
            let (u, v) = (sd2 * a.cos(), sd1 * a.sin());
            let c = (0.5f64).sqrt();
            [m + c * (u - v), m + c * (u + v)]
        })
        .collect();
    let (lo, hi) = (fiduwave_dsp::stats::min(rr_ms), fiduwave_dsp::stats::max(rr_ms));
    let edge = (0.06 * (hi - lo)).max(5.0);
    let size = ui.available_size();
    let h = size.y.max(120.0);
    const NUMBERS: f32 = 210.0;
    let w = (h * 1.12).min((size.x - NUMBERS).max(160.0));
    ui.horizontal_top(|ui| {
        crate::plots::nice(Plot::new("poincare"))
            .height(h)
            .width(w)
            .data_aspect(1.0)
            .x_axis_label("this interval (ms)")
            .y_axis_label("next interval (ms)")
            .include_x(lo - edge)
            .include_x(hi + edge)
            .include_y(lo - edge)
            .include_y(hi + edge)
            .label_formatter(crate::plots::readout("ms", "ms, the next one"))
            .show(ui, |p| {
                crate::plots::follow(p, &[lo, hi]);
                crate::plots::wheel(p, [true, true]);
                p.line(Line::new("equal", PlotPoints::from(vec![[lo - edge, lo - edge], [hi + edge, hi + edge]])).color(pal.text_muted).width(1.0));
                p.points(
                    Points::new("intervals", PlotPoints::from(pts))
                        .radius(if rr_ms.len() > 1500 { 1.6 } else { 2.2 })
                        .color(Color32::from_rgba_unmultiplied(90, 170, 255, 190)),
                );
                p.polygon(
                    Polygon::new("SD1 and SD2", PlotPoints::from(ellipse))
                        .fill_color(Color32::from_rgba_unmultiplied(255, 170, 60, 30))
                        .stroke(egui::Stroke::new(1.8, Color32::from_rgb(255, 170, 60))),
                );
            });
        ui.add_space(14.0);
        ui.vertical(|ui| {
            ui.add_space(4.0);
            for (value, unit, name) in [
                (format!("{sd1:.1}"), "ms", "SD1: width, beat to beat"),
                (format!("{sd2:.1}"), "ms", "SD2: length, slow changes"),
                (format!("{:.2}", sd1 / sd2.max(1e-9)), "", "SD1 / SD2"),
                (rr_ms.len().to_string(), "", "intervals"),
            ] {
                ui.horizontal(|ui| {
                    ui.spacing_mut().item_spacing.x = 5.0;
                    ui.label(crate::theme::semibold(value, 18.0).color(pal.accent));
                    ui.label(RichText::new(unit).weak());
                });
                ui.label(RichText::new(name).small().color(pal.text_weak));
                ui.add_space(6.0);
            }
        });
    });
}

/// Histogram bars from a cached computation (nothing is recomputed per frame).
pub fn histogram_cached_ui(ui: &mut egui::Ui, data: &crate::cache::HistogramData) {
    ui.label(RichText::new(format!("{} · {} values", data.name, data.n)).small().weak());
    if data.counts.is_empty() || data.edges.len() < 2 {
        ui.label("Nothing to count yet.");
        return;
    }
    let width = data.edges[1] - data.edges[0];
    let bars: Vec<egui_plot::Bar> = data
        .counts
        .iter()
        .enumerate()
        .map(|(i, c)| egui_plot::Bar::new(data.edges[i] + width / 2.0, *c as f64).width(width * 0.95).fill(Color32::from_rgb(90, 170, 255)))
        .collect();
    let d = &data.describe;
    let h = (ui.available_height() - 24.0).max(120.0);
    crate::plots::nice(Plot::new("histogram")).height(h).x_axis_label(data.unit.clone()).y_axis_label("count").show(ui, |p| {
        crate::plots::follow(p, &[data.edges[0], data.edges[data.edges.len() - 1]]);
        crate::plots::wheel(p, [true, false]);
        p.bar_chart(egui_plot::BarChart::new("histogram", bars));
        p.vline(egui_plot::VLine::new("median", d.median).color(Color32::from_rgb(255, 170, 60)));
    });
    ui.label(
        RichText::new(format!(
            "mean {} · median {} · SD {} · skew {:.2} · kurtosis {:.2}",
            fiduwave_help::fmt_num(d.mean),
            fiduwave_help::fmt_num(d.median),
            fiduwave_help::fmt_num(d.std),
            d.skewness,
            d.kurtosis
        ))
        .small(),
    );
}

/// A curve that a step offers besides signals: an average, a correlation, a fitted function.
pub struct Curve {
    pub x: Vec<f64>,
    pub y: Vec<f64>,
    /// Standard error at every point (averages only).
    pub band: Vec<f64>,
    pub name: String,
    pub unit: String,
    pub x_label: &'static str,
    pub scatter: bool,
    /// The x axis counts from an event at zero.
    pub from_event: bool,
}

/// A generic x–y curve (Waveform values: phase, Bland–Altman, cross-correlation, template …).
pub fn curve_ui(ui: &mut egui::Ui, curve: &Curve, dark: bool) {
    let pal = crate::theme::palette(dark);
    let blue = Color32::from_rgb(90, 170, 255);
    let with_band = curve.band.len() == curve.y.len() && !curve.band.is_empty();
    ui.label(
        RichText::new(format!("{}  |  {} points{}", curve.name, curve.y.len(), if with_band { "  |  the band is the standard error" } else { "" }))
            .small()
            .weak(),
    );
    let pts: Vec<[f64; 2]> = curve.x.iter().zip(&curve.y).filter(|(a, b)| a.is_finite() && b.is_finite()).map(|(a, b)| [*a, *b]).collect();
    let bland = curve.name.contains("Bland").then(|| {
        let y: Vec<f64> = pts.iter().map(|p| p[1]).collect();
        (fiduwave_dsp::stats::mean(&y), 1.96 * fiduwave_dsp::stats::std(&y, 1))
    });
    let h = ui.available_height().max(120.0);
    crate::plots::nice(Plot::new(("curve", &curve.name))).height(h).x_axis_label(curve.x_label).y_axis_label(curve.unit.clone()).show(ui, |p| {
        crate::plots::follow(p, &crate::plots::extent(pts.iter().map(|p| p[0])));
        crate::plots::wheel(p, [true, true]);
        if with_band {
            let low: Vec<f64> = curve.y.iter().zip(&curve.band).map(|(y, b)| y - b).collect();
            let high: Vec<f64> = curve.y.iter().zip(&curve.band).map(|(y, b)| y + b).collect();
            p.add(egui_plot::FilledArea::new("standard error", &curve.x, &low, &high).fill_color(blue.gamma_multiply(0.22)));
        }
        if curve.from_event {
            p.vline(egui_plot::VLine::new("event", 0.0).color(Color32::from_rgb(255, 180, 60)).width(1.2));
            p.hline(egui_plot::HLine::new("zero", 0.0).color(pal.text_muted).width(1.0));
        }
        if let Some((bias, limit)) = bland {
            p.hline(egui_plot::HLine::new("bias", bias).color(Color32::from_rgb(255, 170, 60)).width(1.5));
            for y in [bias - limit, bias + limit] {
                p.hline(
                    egui_plot::HLine::new("limits of agreement", y)
                        .color(Color32::from_rgb(255, 170, 60))
                        .width(1.0)
                        .style(egui_plot::LineStyle::dashed_dense()),
                );
            }
        }
        if curve.scatter {
            p.points(Points::new(curve.name.clone(), PlotPoints::from(pts)).radius(2.5).color(blue));
        } else {
            p.line(Line::new(curve.name.clone(), PlotPoints::from(pts)).color(blue).width(1.8));
        }
    });
}

/// True for an average around events: a signal whose time starts at the event.
pub fn is_event_average(out: &StepOutput) -> bool {
    out.facts.epoched && matches!(&out.value, Value::Signal(c) if c.start_s <= 0.0)
}

/// Cheap test before `curve_of`, which copies the points.
pub fn has_curve(out: &StepOutput) -> bool {
    let curve = |v: &Value| matches!(v, Value::Waveform { .. } | Value::Spectrum(_));
    is_event_average(out) || curve(&out.value) || out.extra.as_ref().is_some_and(curve)
}

/// What the x axis of a named curve counts; nothing when the name leaves it open.
fn across(name: &str) -> &'static str {
    const WORDS: [(&str, &str); 21] = [
        ("per phase bin", "phase (rad)"),
        ("cross-spectral phase", "frequency (Hz)"),
        ("band levels", "frequency (Hz)"),
        ("correlation", "lag (s)"),
        ("covariance", "lag (s)"),
        ("average beat", "time from the beat (s)"),
        ("template", "time from the beat (s)"),
        ("Bland", "mean of both"),
        ("Q–Q", "expected quantile"),
        ("multiscale entropy", "scale"),
        ("image histogram", "brightness"),
        ("over time", "time (s)"),
        ("per event", "time (s)"),
        ("per beat", "time (s)"),
        ("median frequency", "time (s)"),
        ("ridge frequency", "time (s)"),
        ("momentary loudness", "time (s)"),
        ("instantaneous", "time (s)"),
        ("spectral entropy", "time (s)"),
        ("spectral kurtosis", "frequency (Hz)"),
        ("phase", "frequency (Hz)"),
    ];
    WORDS.iter().find(|(word, _)| name.contains(word)).map_or("", |(_, label)| label)
}

/// What the y axis of a named curve without a unit counts.
fn upwards(name: &str) -> &'static str {
    const WORDS: [(&str, &str); 5] = [
        ("image histogram", "pixels"),
        ("multiscale entropy", "sample entropy"),
        ("correlation", "correlation"),
        ("covariance", "covariance"),
        ("Q–Q", "observed quantile"),
    ];
    WORDS.iter().find(|(word, _)| name.contains(word)).map_or("a.u.", |(_, label)| label)
}

/// Which curve a step output offers: the average around events, the main Waveform value or the extra.
pub fn curve_of(out: &StepOutput) -> Option<Curve> {
    let pick = |v: &Value| -> Option<Curve> {
        match v {
            Value::Waveform { t_s, y, unit, name } => {
                let scatter = name.contains("scatter") || name.contains("Bland") || name.contains("per event") || name.contains("per beat");
                let unit = if *unit == fiduwave_signal_model::Unit::Au { upwards(name) } else { unit.symbol() };
                Some(Curve {
                    x: t_s.clone(),
                    y: y.clone(),
                    band: Vec::new(),
                    name: name.clone(),
                    unit: unit.to_string(),
                    x_label: across(name),
                    scatter,
                    from_event: name.contains("average beat"),
                })
            }
            Value::Spectrum(s) => Some(Curve {
                x: s.freqs_hz.clone(),
                y: s.power.clone(),
                band: Vec::new(),
                name: "spectrum".into(),
                unit: "power".into(),
                x_label: "frequency (Hz)",
                scatter: false,
                from_event: false,
            }),
            _ => None,
        }
    };
    if let (true, Value::Signal(c)) = (is_event_average(out), &out.value) {
        let band = match &out.extra {
            Some(Value::Waveform { y, name, .. }) if name == "SEM" => y.clone(),
            // the single epochs are there: the spread at every time gives the standard error
            Some(Value::Matrix(m)) if m.cols == c.len() && m.rows > 1 => (0..m.cols)
                .map(|k| fiduwave_dsp::stats::std(&(0..m.rows).map(|r| m.get(r, k)).collect::<Vec<_>>(), 1) / (m.rows as f64).sqrt())
                .collect(),
            _ => Vec::new(),
        };
        let x = (0..c.len()).map(|i| c.start_s + i as f64 / c.fs).collect();
        return Some(Curve {
            x,
            y: c.data.clone(),
            band,
            name: c.name.clone(),
            unit: c.unit.symbol().to_string(),
            x_label: "time from the event (s)",
            scatter: false,
            from_event: true,
        });
    }
    match &out.value {
        Value::Waveform { .. } => pick(&out.value),
        _ => out.extra.as_ref().and_then(pick).or_else(|| pick(&out.value)),
    }
}
