//! Values that flow between blocks.

use fiduwave_biosignal::hrv::RrSeries;
use fiduwave_dsp::ByValue;
use fiduwave_dsp::iir::Sos;
use fiduwave_dsp::spectral::Spectrum;
use fiduwave_rules::DynamicFacts;
use fiduwave_signal_model::{Channel, DataKind, Event, QualityStrip, SignalFacts, Unit};
use serde::{Deserialize, Serialize};
use std::collections::BTreeMap;

/// What a 2-D value represents, which decides how the heat-map window draws it.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Serialize, Deserialize, Default)]
#[serde(rename_all = "snake_case")]
pub enum MatrixKind {
    #[default]
    Spectrogram,
    Scalogram,
    Connectivity,
    Image,
    Table,
    Epochs,
    Features,
    /// A map of the head from above: the columns go from left to right, the rows from the back to the
    /// nose, and `col_labels` names the electrodes. Nothing (NaN) lies outside the head.
    Scalp,
}

/// A two-dimensional result: rows × cols values with axes and labels.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize, Default)]
pub struct Matrix {
    pub kind: MatrixKind,
    pub rows: usize,
    pub cols: usize,
    /// Row-major values.
    pub data: Vec<f64>,
    /// Column axis values (e.g. time in seconds), length `cols` or empty.
    pub x: Vec<f64>,
    /// Row axis values (e.g. frequency in Hz), length `rows` or empty.
    pub y: Vec<f64>,
    pub x_label: String,
    pub y_label: String,
    pub value_label: String,
    #[serde(default)]
    pub row_labels: Vec<String>,
    #[serde(default)]
    pub col_labels: Vec<String>,
    /// Draw with a logarithmic colour scale (power spectrograms).
    #[serde(default)]
    pub log_scale: bool,
}

impl Matrix {
    pub fn get(&self, r: usize, c: usize) -> f64 {
        self.data[r * self.cols + c]
    }

    pub fn from_rows(kind: MatrixKind, rows: Vec<Vec<f64>>) -> Matrix {
        let r = rows.len();
        let c = rows.first().map(|v| v.len()).unwrap_or(0);
        let mut data = Vec::with_capacity(r * c);
        for row in &rows {
            data.extend(row.iter().copied().chain(std::iter::repeat(f64::NAN)).take(c));
        }
        Matrix { kind, rows: r, cols: c, data, ..Default::default() }
    }

    /// `frames[time][freq]` → rows = frequency, cols = time (the usual spectrogram orientation).
    pub fn from_time_frames(kind: MatrixKind, times_s: Vec<f64>, freqs_hz: Vec<f64>, frames: &[Vec<f64>]) -> Matrix {
        let cols = frames.len();
        let rows = frames.first().map(|f| f.len()).unwrap_or(0);
        let mut data = vec![0.0; rows * cols];
        for (c, fr) in frames.iter().enumerate() {
            for r in 0..rows.min(fr.len()) {
                data[r * cols + c] = fr[r];
            }
        }
        Matrix { kind, rows, cols, data, x: times_s, y: freqs_hz, x_label: "time (s)".into(), y_label: "frequency (Hz)".into(), ..Default::default() }
    }

    pub fn min_max(&self) -> (f64, f64) {
        let mut lo = f64::INFINITY;
        let mut hi = f64::NEG_INFINITY;
        for v in &self.data {
            if v.is_finite() {
                lo = lo.min(*v);
                hi = hi.max(*v);
            }
        }
        (lo, hi)
    }
}

/// A designed filter: coefficients for the pole–zero and frequency-response windows.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize, Default)]
pub struct FilterDesign {
    pub name: String,
    pub fs: f64,
    /// Second-order sections when the filter is IIR.
    pub sos: Option<Sos>,
    /// Transfer-function numerator / denominator (FIR: `a = [1]`).
    pub b: Vec<f64>,
    pub a: Vec<f64>,
    pub order: usize,
    pub zero_phase: bool,
    pub description: String,
}

impl FilterDesign {
    /// Complex frequency response at the given frequencies.
    pub fn response(&self, freqs_hz: &[f64]) -> Vec<fiduwave_dsp::Complex64> {
        match &self.sos {
            Some(sos) => fiduwave_dsp::iir::sosfreqz(sos, freqs_hz, self.fs),
            None => fiduwave_dsp::transforms::freqz_ba(&self.b, &self.a, freqs_hz, self.fs),
        }
    }

    /// Zeros and poles in the z-plane.
    pub fn zeros_poles(&self) -> (Vec<fiduwave_dsp::Complex64>, Vec<fiduwave_dsp::Complex64>) {
        match &self.sos {
            Some(sos) => fiduwave_dsp::transforms::sos_zeros_poles(sos),
            None => (fiduwave_dsp::transforms::polynomial_roots(&self.b), fiduwave_dsp::transforms::polynomial_roots(&self.a)),
        }
    }

    /// Group delay in samples at the given frequencies.
    pub fn group_delay(&self, freqs_hz: &[f64]) -> Vec<f64> {
        match &self.sos {
            Some(sos) => fiduwave_dsp::transforms::group_delay(sos, freqs_hz, self.fs),
            None => fiduwave_dsp::transforms::group_delay_ba(&self.b, &self.a, freqs_hz, self.fs),
        }
    }

    pub fn is_stable(&self) -> bool {
        self.zeros_poles().1.iter().all(|p| p.norm() < 1.0 + 1e-9)
    }
}

// ---------------------------------------------------------------------------------------------
// figures (MATLAB-style plotting: figure / subplot / plot / hold on / title / labels / legend)

/// How one series is drawn.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Serialize, Deserialize, Default)]
pub enum SeriesKind {
    #[default]
    Line,
    Scatter,
    Stem,
    Stairs,
    Bar,
    /// Horizontal bars: `x` = lengths, `y` = positions, `extra` = [bar height].
    BarH,
    Area,
    ErrorBar,
    Histogram,
    /// Box-and-whisker boxes: `x` = positions, `y` = medians, `extra` = five values per box
    /// (first quartile, third quartile, lower whisker, upper whisker, box width).
    BoxPlot,
    /// One pie slice: `y` = [value], `extra` = [start angle (rad), end angle (rad), explode offset].
    Pie,
    /// Arrows: `x`/`y` = origins, `extra` = (u, v) pairs, one per origin.
    Quiver,
    /// A curve in three dimensions: `x`, `y` and `extra` = z, drawn through the axes' 3-D view.
    Line3,
    /// The space between two curves: from `extra` up to `y`, such as a mean plus and minus its spread.
    Band,
}

impl SeriesKind {
    pub fn parse(s: &str) -> Option<SeriesKind> {
        match s.trim().to_ascii_lowercase().as_str() {
            "line" | "plot" => Some(SeriesKind::Line),
            "scatter" | "points" => Some(SeriesKind::Scatter),
            "stem" => Some(SeriesKind::Stem),
            "stairs" | "steps" => Some(SeriesKind::Stairs),
            "bar" => Some(SeriesKind::Bar),
            "barh" => Some(SeriesKind::BarH),
            "area" | "fill" => Some(SeriesKind::Area),
            "errorbar" => Some(SeriesKind::ErrorBar),
            "histogram" | "hist" => Some(SeriesKind::Histogram),
            "box" | "boxplot" | "boxchart" => Some(SeriesKind::BoxPlot),
            "pie" => Some(SeriesKind::Pie),
            "quiver" | "compass" | "arrows" => Some(SeriesKind::Quiver),
            "plot3" | "line3" => Some(SeriesKind::Line3),
            _ => None,
        }
    }
}

/// Colour, line style, marker and widths of a series (MATLAB `LineSpec` / properties).
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct PlotStyle {
    /// `None` = the next colour of the figure's palette.
    pub color: Option<[u8; 3]>,
    /// solid, dashed, dotted, dashdot, none
    pub line: String,
    /// none, o, +, *, ., x, s, d, ^, v
    pub marker: String,
    pub width: f32,
    pub marker_size: f32,
    /// 0–1 opacity of fills and lines.
    pub alpha: f32,
}

impl Default for PlotStyle {
    fn default() -> Self {
        PlotStyle { color: None, line: "solid".into(), marker: "none".into(), width: 1.5, marker_size: 4.0, alpha: 1.0 }
    }
}

/// Parses a MATLAB colour: a letter (b g r c m y k w), a name (blue, orange, …), `#rrggbb` or
/// `r,g,b` in 0–1 or 0–255. Returns `None` for "auto" / empty.
pub fn parse_color(s: &str) -> Option<[u8; 3]> {
    let t = s.trim().to_ascii_lowercase();
    let named: Option<[u8; 3]> = match t.as_str() {
        "" | "auto" | "none" => None,
        "b" | "blue" => Some([0, 114, 189]),
        "r" | "red" => Some([217, 83, 25]),
        "g" | "green" => Some([119, 172, 48]),
        "c" | "cyan" => Some([77, 190, 238]),
        "m" | "magenta" | "purple" => Some([126, 47, 142]),
        "y" | "yellow" => Some([237, 177, 32]),
        "k" | "black" => Some([0, 0, 0]),
        "w" | "white" => Some([255, 255, 255]),
        "o" | "orange" => Some([217, 83, 25]),
        "grey" | "gray" => Some([128, 128, 128]),
        "darkred" | "maroon" => Some([162, 20, 47]),
        "pink" => Some([255, 105, 180]),
        "brown" => Some([139, 69, 19]),
        _ => None,
    };
    if named.is_some() {
        return named;
    }
    if let Some(hex) = t.strip_prefix('#') {
        if hex.len() == 6 {
            let v = u32::from_str_radix(hex, 16).ok()?;
            return Some([(v >> 16) as u8, (v >> 8 & 0xff) as u8, (v & 0xff) as u8]);
        }
    }
    let parts: Vec<f64> = t.split(',').filter_map(|p| p.trim().parse::<f64>().ok()).collect();
    if parts.len() == 3 {
        let scale = if parts.iter().all(|v| *v <= 1.0) { 255.0 } else { 1.0 };
        return Some([
            (parts[0] * scale).round().clamp(0.0, 255.0) as u8,
            (parts[1] * scale).round().clamp(0.0, 255.0) as u8,
            (parts[2] * scale).round().clamp(0.0, 255.0) as u8,
        ]);
    }
    None
}

/// MATLAB's default colour order (`lines`).
pub const MATLAB_COLORS: [[u8; 3]; 7] = [[0, 114, 189], [217, 83, 25], [237, 177, 32], [126, 47, 142], [119, 172, 48], [77, 190, 238], [162, 20, 47]];
/// Okabe–Ito colour-blind-safe palette.
pub const OKABE_ITO: [[u8; 3]; 8] =
    [[0, 114, 178], [230, 159, 0], [0, 158, 115], [204, 121, 167], [86, 180, 233], [213, 94, 0], [240, 228, 66], [0, 0, 0]];

pub fn palette_color(palette: &str, i: usize) -> [u8; 3] {
    match palette {
        "okabe_ito" | "colour_blind" | "colorblind" => OKABE_ITO[i % OKABE_ITO.len()],
        "grey" | "gray" => {
            let v = [30u8, 90, 150, 200, 60, 120, 180][i % 7];
            [v, v, v]
        }
        _ => MATLAB_COLORS[i % MATLAB_COLORS.len()],
    }
}

/// One drawn series.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct PlotSeries {
    pub name: String,
    pub kind: SeriesKind,
    pub x: Vec<f64>,
    pub y: Vec<f64>,
    /// Error bar half-lengths (ErrorBar) or bar widths (Bar/Histogram, one value).
    #[serde(default)]
    pub extra: Vec<f64>,
    pub style: PlotStyle,
    /// Drawn against the right-hand y axis (MATLAB `yyaxis right`).
    #[serde(default)]
    pub right_axis: bool,
    /// Category labels for the x positions (box plots, bar charts of named groups); empty = numeric axis.
    #[serde(default)]
    pub labels: Vec<String>,
}

/// Linear map between the right-hand y axis and the left one (two y axes share one plot area).
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct RightAxisMap {
    pub left: (f64, f64),
    pub right: (f64, f64),
}

impl RightAxisMap {
    pub fn to_left(&self, y_right: f64) -> f64 {
        self.left.0 + (y_right - self.right.0) / (self.right.1 - self.right.0) * (self.left.1 - self.left.0)
    }
    pub fn to_right(&self, y_left: f64) -> f64 {
        self.right.0 + (y_left - self.left.0) / (self.left.1 - self.left.0) * (self.right.1 - self.right.0)
    }
    /// Scale factor applied to right-axis lengths (error bars, box heights).
    pub fn scale(&self) -> f64 {
        (self.left.1 - self.left.0) / (self.right.1 - self.right.0)
    }
}

fn finite_range(values: impl Iterator<Item = f64>) -> Option<(f64, f64)> {
    let mut lo = f64::INFINITY;
    let mut hi = f64::NEG_INFINITY;
    for v in values.filter(|v| v.is_finite()) {
        lo = lo.min(v);
        hi = hi.max(v);
    }
    if lo.is_finite() && hi.is_finite() {
        if hi <= lo {
            hi = lo + 1.0;
        }
        let margin = 0.05 * (hi - lo);
        Some((lo - margin, hi + margin))
    } else {
        None
    }
}

fn series_y_values(s: &PlotSeries) -> Vec<f64> {
    let mut v = s.y.clone();
    match s.kind {
        SeriesKind::ErrorBar => {
            for (y, e) in s.y.iter().zip(&s.extra) {
                v.push(y - e);
                v.push(y + e);
            }
        }
        SeriesKind::BoxPlot => {
            for chunk in s.extra.chunks(5) {
                if chunk.len() >= 4 {
                    v.push(chunk[2]);
                    v.push(chunk[3]);
                }
            }
        }
        SeriesKind::Bar | SeriesKind::Histogram | SeriesKind::Stem | SeriesKind::Area => v.push(0.0),
        SeriesKind::Band => v.extend(&s.extra),
        SeriesKind::BarH => {
            let w = s.extra.first().copied().unwrap_or(0.8);
            v.extend(s.y.iter().flat_map(|y| [y - 0.5 * w, y + 0.5 * w]));
        }
        _ => {}
    }
    v
}

/// Marks of an axis chosen by hand: places, and words instead of the numbers.
#[derive(Debug, Clone, Default, PartialEq, Serialize, Deserialize)]
pub struct Ticks {
    pub at: Vec<f64>,
    pub names: Vec<String>,
}

impl Ticks {
    /// Place and text of every mark. Fewer names than places are repeated, as MATLAB does.
    pub fn marks(&self, number: impl Fn(f64) -> String) -> Vec<(f64, String)> {
        let text = |i: usize, v: f64| if self.names.is_empty() { number(v) } else { self.names[i % self.names.len()].clone() };
        self.at.iter().enumerate().map(|(i, v)| (*v, text(i, *v))).collect()
    }
}

/// One axes (subplot) of a figure, or figure-level properties when `index == 0`.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct PlotAxes {
    pub figure: String,
    pub rows: usize,
    pub cols: usize,
    /// 1-based subplot index (row-major, as MATLAB `subplot(rows, cols, index)`); 0 = figure properties.
    pub index: usize,
    pub title: String,
    pub x_label: String,
    pub y_label: String,
    pub legend: bool,
    pub grid: bool,
    pub x_log: bool,
    pub y_log: bool,
    pub xlim: Option<(f64, f64)>,
    pub ylim: Option<(f64, f64)>,
    /// Limits of the vertical axis of a 3-D view.
    #[serde(default)]
    pub zlim: Option<(f64, f64)>,
    #[serde(default)]
    pub x_ticks: Option<Ticks>,
    #[serde(default)]
    pub y_ticks: Option<Ticks>,
    pub series: Vec<PlotSeries>,
    /// An image / heat map drawn under the series (`imagesc`).
    pub image: Option<Matrix>,
    pub colormap: String,
    pub colorbar: bool,
    pub clim: Option<(f64, f64)>,
    /// Vertical / horizontal reference lines with labels (`xline`, `yline`).
    pub vlines: Vec<(f64, String)>,
    pub hlines: Vec<(f64, String)>,
    /// Text annotations at (x, y).
    pub texts: Vec<(f64, f64, String)>,
    pub equal_aspect: bool,
    pub polar: bool,
    /// Label of the right-hand y axis (`yyaxis right`); used when any series has `right_axis`.
    #[serde(default)]
    pub y2_label: String,
    /// No axes, ticks or grid (pie charts).
    #[serde(default)]
    pub hide_axes: bool,
    /// Three-dimensional view (MATLAB `plot3`, `surf`, `mesh`): series of kind `Line3` and the
    /// `surface` matrix are projected with this view; the 2-D axes show the projected box.
    #[serde(default)]
    pub view3d: Option<View3D>,
    /// Surface data (rows = y, columns = x, values = z) for `surf` / `mesh`.
    #[serde(default)]
    pub surface: Option<Matrix>,
    // figure-level properties (index 0)
    pub width_mm: f64,
    pub height_mm: f64,
    pub font_pt: f64,
    pub palette: String,
    pub suptitle: String,
    pub link_x: bool,
}

impl Default for PlotAxes {
    fn default() -> Self {
        PlotAxes {
            figure: "Figure 1".into(),
            rows: 1,
            cols: 1,
            index: 1,
            title: String::new(),
            x_label: String::new(),
            y_label: String::new(),
            legend: true,
            grid: true,
            x_log: false,
            y_log: false,
            xlim: None,
            ylim: None,
            zlim: None,
            x_ticks: None,
            y_ticks: None,
            series: Vec::new(),
            image: None,
            colormap: "viridis".into(),
            colorbar: true,
            clim: None,
            vlines: Vec::new(),
            hlines: Vec::new(),
            texts: Vec::new(),
            equal_aspect: false,
            polar: false,
            y2_label: String::new(),
            hide_axes: false,
            view3d: None,
            surface: None,
            width_mm: 170.0,
            height_mm: 110.0,
            font_pt: 9.0,
            palette: "matlab".into(),
            suptitle: String::new(),
            link_x: false,
        }
    }
}

impl PlotAxes {
    /// Category tick labels (position, text) collected from the series that carry labels.
    pub fn category_ticks(&self) -> Vec<(f64, String)> {
        let mut out: Vec<(f64, String)> = Vec::new();
        for s in &self.series {
            for (x, label) in s.x.iter().zip(&s.labels) {
                if !out.iter().any(|(p, _)| (p - x).abs() < 1e-9) {
                    out.push((*x, label.clone()));
                }
            }
        }
        out
    }

    /// The map from the right-hand y axis to the left one, when any series uses the right axis.
    /// The left range comes from the left series (or `ylim`), the right range from the right series.
    pub fn right_axis_map(&self) -> Option<RightAxisMap> {
        if !self.series.iter().any(|s| s.right_axis) {
            return None;
        }
        let right = finite_range(self.series.iter().filter(|s| s.right_axis).flat_map(series_y_values))?;
        let left = self.ylim.or_else(|| finite_range(self.series.iter().filter(|s| !s.right_axis).flat_map(series_y_values))).unwrap_or(right);
        Some(RightAxisMap { left, right })
    }

    /// A copy of the series with right-axis values mapped onto the left axis, ready for drawing.
    pub fn series_on_left_axis(&self) -> Vec<PlotSeries> {
        let map = self.right_axis_map();
        self.series
            .iter()
            .map(|s| match (s.right_axis, map) {
                (true, Some(m)) => {
                    let mut t = s.clone();
                    t.y = s.y.iter().map(|v| m.to_left(*v)).collect();
                    t.extra = match s.kind {
                        SeriesKind::ErrorBar => s.extra.iter().map(|e| e * m.scale()).collect(),
                        SeriesKind::BoxPlot => s
                            .extra
                            .chunks(5)
                            .flat_map(|c| {
                                let mut out: Vec<f64> = c.iter().take(4).map(|v| m.to_left(*v)).collect();
                                out.extend(c.iter().skip(4).copied());
                                out
                            })
                            .collect(),
                        SeriesKind::Quiver => {
                            s.extra.chunks(2).flat_map(|c| if c.len() == 2 { vec![c[0], c[1] * m.scale()] } else { c.to_vec() }).collect()
                        }
                        _ => s.extra.clone(),
                    };
                    t
                }
                _ => s.clone(),
            })
            .collect()
    }
}

/// Camera of a 3-D axes: azimuth (degrees, rotation about the vertical z axis) and elevation
/// (degrees above the x-y plane), as MATLAB `view(az, el)`; `mode` is "surf" or "mesh" for the
/// surface, and `z_label` names the vertical axis.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct View3D {
    pub azimuth_deg: f64,
    pub elevation_deg: f64,
    pub mode: String,
    pub z_label: String,
}

impl Default for View3D {
    fn default() -> Self {
        View3D { azimuth_deg: -37.5, elevation_deg: 30.0, mode: "surf".into(), z_label: "z".into() }
    }
}

/// Data bounds of a 3-D axes, used to normalise every axis to a unit cube before projection.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Bounds3 {
    pub x: (f64, f64),
    pub y: (f64, f64),
    pub z: (f64, f64),
}

impl Bounds3 {
    fn widen((lo, hi): (f64, f64)) -> (f64, f64) {
        if !(lo.is_finite() && hi.is_finite()) {
            (0.0, 1.0)
        } else if hi > lo {
            (lo, hi)
        } else {
            (lo - 0.5, hi + 0.5)
        }
    }

    /// Bounds of the 3-D content of an axes (Line3 series and surface).
    pub fn of(ax: &PlotAxes) -> Bounds3 {
        let mut x = (f64::INFINITY, f64::NEG_INFINITY);
        let mut y = (f64::INFINITY, f64::NEG_INFINITY);
        let mut z = (f64::INFINITY, f64::NEG_INFINITY);
        let grow = |r: &mut (f64, f64), v: f64| {
            if v.is_finite() {
                r.0 = r.0.min(v);
                r.1 = r.1.max(v);
            }
        };
        for s in ax.series.iter().filter(|s| s.kind == SeriesKind::Line3) {
            for ((a, b), c) in s.x.iter().zip(&s.y).zip(&s.extra) {
                grow(&mut x, *a);
                grow(&mut y, *b);
                grow(&mut z, *c);
            }
        }
        if let Some(m) = &ax.surface {
            let (xs, ys) = surface_axes(m);
            for v in &xs {
                grow(&mut x, *v);
            }
            for v in &ys {
                grow(&mut y, *v);
            }
            for v in &m.data {
                grow(&mut z, *v);
            }
        }
        Bounds3 { x: Self::widen(x), y: Self::widen(y), z: Self::widen(ax.zlim.unwrap_or(z)) }
    }
}

/// The x and y coordinates of a surface matrix (its `x` / `y` vectors, else column / row indices).
pub fn surface_axes(m: &Matrix) -> (Vec<f64>, Vec<f64>) {
    let xs = if m.x.len() == m.cols { m.x.clone() } else { (0..m.cols).map(|i| i as f64).collect() };
    let ys = if m.y.len() == m.rows { m.y.clone() } else { (0..m.rows).map(|i| i as f64).collect() };
    (xs, ys)
}

/// Orthographic projection of a data point through the view: returns (screen x, screen y, depth),
/// screen coordinates in about -1..1 and depth growing towards the viewer (draw small depth first).
pub fn project3(view: &View3D, bounds: &Bounds3, x: f64, y: f64, z: f64) -> (f64, f64, f64) {
    let norm = |v: f64, (lo, hi): (f64, f64)| (v - lo) / (hi - lo) - 0.5;
    let (nx, ny, nz) = (norm(x, bounds.x), norm(y, bounds.y), norm(z, bounds.z));
    let az = view.azimuth_deg.to_radians();
    let el = view.elevation_deg.to_radians();
    // rotate about z by the azimuth (MATLAB: az = -37.5 looks from the front-left), then tilt
    let (ca, sa) = (az.cos(), az.sin());
    let rx = nx * ca - ny * sa;
    let ry = nx * sa + ny * ca;
    let (ce, se) = (el.cos(), el.sin());
    let sx = rx;
    let sy = nz * ce + ry * se;
    let depth = ry * ce - nz * se;
    (sx, sy, -depth)
}

/// Marks at 1, 2 or 5 times a power of ten that lie within the range: the widest steps that give at
/// least three of them.
pub fn round_marks((lo, hi): (f64, f64)) -> Vec<f64> {
    if !(hi > lo && (hi - lo).is_finite()) {
        return Vec::new();
    }
    let power = 10f64.powf((hi - lo).log10().floor());
    let ends = |step: f64| ((lo / step - 1e-9).ceil() as i64, (hi / step + 1e-9).floor() as i64);
    let step = [2.0, 1.0, 0.5, 0.2, 0.1].into_iter().map(|f| f * power).find(|s| ends(*s).1 - ends(*s).0 >= 2).unwrap_or(0.1 * power);
    let (first, last) = ends(step);
    // rounding the product removes tails such as 0.30000000000000004
    let digits = 10f64.powf((2.0 - step.log10().floor()).max(0.0));
    (first..=last).map(|k| (k as f64 * step * digits).round() / digits).collect()
}

/// Numbers at marks with as many decimals as their distance needs.
fn mark_texts(marks: &[f64]) -> Vec<String> {
    let step = marks.windows(2).map(|w| w[1] - w[0]).next().unwrap_or(1.0);
    let write = |v: f64| {
        if v == 0.0 {
            "0".to_string()
        } else if step >= 1e5 || step < 1e-4 {
            format!("{v:.1e}").replace(".0e", "e")
        } else {
            format!("{v:.*}", (-step.log10() - 1e-9).ceil().max(0.0) as usize)
        }
    };
    marks.iter().map(|v| write(*v)).collect()
}

/// A text beside an axis of a 3-D picture: a place on the edge of the box, the direction in which the
/// text stands away from it (length one, y upwards), and the text. The distance is left to the
/// painter, because letters keep their size when the picture is small.
pub type EdgeText = ((f64, f64), (f64, f64), String);

/// What surrounds a 3-D picture: the floor and the two walls behind the data with their grid, and
/// the marks and names of the axes at the outer edges. All places are projected.
#[derive(Debug, Clone, Default, PartialEq)]
pub struct Frame3 {
    pub grid: Vec<[(f64, f64); 2]>,
    pub edges: Vec<[(f64, f64); 2]>,
    /// Numbers beside the axes.
    pub marks: Vec<EdgeText>,
    /// Names of the axes, further away than the numbers.
    pub names: Vec<EdgeText>,
}

/// The frame of a 3-D axes for this view.
pub fn frame3(view: &View3D, b: &Bounds3, x_name: &str, y_name: &str) -> Frame3 {
    let at = |x: f64, y: f64, z: f64| {
        let p = project3(view, b, x, y, z);
        (p.0, p.1)
    };
    let near = |x: f64, y: f64| project3(view, b, x, y, b.z.0).2;
    let (xm, ym) = (0.5 * (b.x.0 + b.x.1), 0.5 * (b.y.0 + b.y.1));
    // the sides that face the viewer, and the ones behind the data
    let (y_near, y_far) = if near(xm, b.y.0) > near(xm, b.y.1) { (b.y.0, b.y.1) } else { (b.y.1, b.y.0) };
    let (x_near, x_far) = if near(b.x.0, ym) > near(b.x.1, ym) { (b.x.0, b.x.1) } else { (b.x.1, b.x.0) };
    let (floor, roof) = if view.elevation_deg >= 0.0 { (b.z.0, b.z.1) } else { (b.z.1, b.z.0) };
    let mut f = Frame3::default();
    for y in [b.y.0, b.y.1] {
        f.edges.push([at(b.x.0, y, floor), at(b.x.1, y, floor)]);
    }
    for x in [b.x.0, b.x.1] {
        f.edges.push([at(x, b.y.0, floor), at(x, b.y.1, floor)]);
    }
    f.edges.push([at(b.x.0, y_far, roof), at(b.x.1, y_far, roof)]);
    f.edges.push([at(x_far, b.y.0, roof), at(x_far, b.y.1, roof)]);
    for (x, y) in [(b.x.0, y_far), (b.x.1, y_far), (x_far, y_near)] {
        f.edges.push([at(x, y, floor), at(x, y, roof)]);
    }
    let length = |a: (f64, f64), c: (f64, f64)| (a.0 - c.0).hypot(a.1 - c.1);
    // away from the middle of the box, for numbers and names
    let outward = |p: (f64, f64)| {
        let l = p.0.hypot(p.1).max(1e-9);
        (p.0 / l, p.1 / l)
    };

    let marks_x = round_marks(b.x);
    for x in &marks_x {
        f.grid.push([at(*x, b.y.0, floor), at(*x, b.y.1, floor)]);
        f.grid.push([at(*x, y_far, floor), at(*x, y_far, roof)]);
    }
    if length(at(b.x.0, y_near, floor), at(b.x.1, y_near, floor)) > 0.15 {
        let middle = at(xm, y_near, floor);
        let out = outward(middle);
        f.marks.extend(marks_x.iter().zip(mark_texts(&marks_x)).map(|(x, text)| (at(*x, y_near, floor), out, text)));
        f.names.push((middle, out, x_name.to_string()));
    }
    let marks_y = round_marks(b.y);
    for y in &marks_y {
        f.grid.push([at(b.x.0, *y, floor), at(b.x.1, *y, floor)]);
        f.grid.push([at(x_far, *y, floor), at(x_far, *y, roof)]);
    }
    if length(at(x_near, b.y.0, floor), at(x_near, b.y.1, floor)) > 0.15 {
        let middle = at(x_near, ym, floor);
        let out = outward(middle);
        // the two axes meet in one corner: only one of them writes its number there
        let free: Vec<EdgeText> = marks_y
            .iter()
            .zip(mark_texts(&marks_y))
            .map(|(y, text)| (at(x_near, *y, floor), out, text))
            .filter(|m| f.marks.iter().all(|other| length(m.0, other.0) > 0.09))
            .collect();
        f.marks.extend(free);
        f.names.push((middle, out, y_name.to_string()));
    }
    let marks_z = round_marks(b.z);
    for z in &marks_z {
        f.grid.push([at(b.x.0, y_far, *z), at(b.x.1, y_far, *z)]);
        f.grid.push([at(x_far, b.y.0, *z), at(x_far, b.y.1, *z)]);
    }
    // the vertical axis stands at the left end of the picture
    let left = [(b.x.0, b.y.0), (b.x.0, b.y.1), (b.x.1, b.y.0), (b.x.1, b.y.1)]
        .into_iter()
        .min_by(|p, q| at(p.0, p.1, floor).0.total_cmp(&at(q.0, q.1, floor).0))
        .unwrap();
    if length(at(left.0, left.1, floor), at(left.0, left.1, roof)) > 0.15 {
        f.marks.extend(marks_z.iter().zip(mark_texts(&marks_z)).map(|(z, text)| (at(left.0, left.1, *z), (-1.0, 0.0), text)));
        f.names.push((at(left.0, left.1, roof), (0.0, if view.elevation_deg >= 0.0 { 1.0 } else { -1.0 }), view.z_label.clone()));
    }
    f.names.retain(|(_, _, text)| !text.trim().is_empty());
    f
}

/// Projected quads of a surface, each with its mean z and depth, sorted back to front
/// (painter's algorithm). The grid is thinned to at most `max_cells` cells per axis.
pub fn surface_quads(m: &Matrix, view: &View3D, bounds: &Bounds3, max_cells: usize) -> Vec<([(f64, f64); 4], f64)> {
    let (xs, ys) = surface_axes(m);
    let (rows, cols) = (m.rows, m.cols);
    if rows < 2 || cols < 2 {
        return Vec::new();
    }
    let step_r = rows.div_ceil(max_cells.max(2)).max(1);
    let step_c = cols.div_ceil(max_cells.max(2)).max(1);
    let r_idx: Vec<usize> = (0..rows).step_by(step_r).chain(std::iter::once(rows - 1)).collect::<Vec<_>>();
    let c_idx: Vec<usize> = (0..cols).step_by(step_c).chain(std::iter::once(cols - 1)).collect::<Vec<_>>();
    let mut quads: Vec<([(f64, f64); 4], f64, f64)> = Vec::new();
    for rw in r_idx.windows(2) {
        let (r0, r1) = (rw[0], rw[1]);
        if r1 <= r0 {
            continue;
        }
        for cw in c_idx.windows(2) {
            let (c0, c1) = (cw[0], cw[1]);
            if c1 <= c0 {
                continue;
            }
            let z = [m.data[r0 * cols + c0], m.data[r0 * cols + c1], m.data[r1 * cols + c1], m.data[r1 * cols + c0]];
            if z.iter().any(|v| !v.is_finite()) {
                continue;
            }
            let p = [
                project3(view, bounds, xs[c0], ys[r0], z[0]),
                project3(view, bounds, xs[c1], ys[r0], z[1]),
                project3(view, bounds, xs[c1], ys[r1], z[2]),
                project3(view, bounds, xs[c0], ys[r1], z[3]),
            ];
            let depth = p.iter().map(|q| q.2).sum::<f64>() / 4.0;
            let mean_z = z.iter().sum::<f64>() / 4.0;
            quads.push(([(p[0].0, p[0].1), (p[1].0, p[1].1), (p[2].0, p[2].1), (p[3].0, p[3].1)], mean_z, depth));
        }
    }
    quads.sort_by(|a, b| a.2.by_value(&b.2));
    quads.into_iter().map(|(q, z, _)| (q, z)).collect()
}

/// The number of an edge of the grid on which an iso-line crosses, and the place.
type Crossing = (usize, (f64, f64));

/// The pieces of one iso-line by marching squares, one or two for every cell that it passes.
fn iso_pieces(m: &Matrix, xs: &[f64], ys: &[f64], level: f64) -> Vec<[Crossing; 2]> {
    let (rows, cols) = (m.rows, m.cols);
    let mut pieces = Vec::new();
    if rows < 2 || cols < 2 {
        return pieces;
    }
    for r in 0..rows - 1 {
        for c in 0..cols - 1 {
            let v = [m.data[r * cols + c], m.data[r * cols + c + 1], m.data[(r + 1) * cols + c + 1], m.data[(r + 1) * cols + c]];
            if v.iter().any(|t| !t.is_finite()) {
                continue;
            }
            let corners = [(xs[c], ys[r]), (xs[c + 1], ys[r]), (xs[c + 1], ys[r + 1]), (xs[c], ys[r + 1])];
            let mut case = 0;
            for (k, val) in v.iter().enumerate() {
                if *val >= level {
                    case |= 1 << k;
                }
            }
            // crossing point on edge k (corner k to corner k+1); neighbours share the number of the edge
            let cross = |k: usize| -> Crossing {
                let (a, b) = (v[k], v[(k + 1) % 4]);
                let t = if (b - a).abs() < 1e-300 { 0.5 } else { ((level - a) / (b - a)).clamp(0.0, 1.0) };
                let (p, q) = (corners[k], corners[(k + 1) % 4]);
                let edge = match k {
                    0 => 2 * (r * cols + c),
                    1 => 2 * (r * cols + c + 1) + 1,
                    2 => 2 * ((r + 1) * cols + c),
                    _ => 2 * (r * cols + c) + 1,
                };
                (edge, (p.0 + t * (q.0 - p.0), p.1 + t * (q.1 - p.1)))
            };
            let edges: &[(usize, usize)] = match case {
                1 | 14 => &[(3, 0)],
                2 | 13 => &[(0, 1)],
                3 | 12 => &[(3, 1)],
                4 | 11 => &[(1, 2)],
                6 | 9 => &[(0, 2)],
                7 | 8 => &[(3, 2)],
                5 => &[(3, 0), (1, 2)],
                10 => &[(0, 1), (2, 3)],
                _ => &[],
            };
            pieces.extend(edges.iter().map(|&(e0, e1)| [cross(e0), cross(e1)]));
        }
    }
    pieces
}

/// Iso-lines of a matrix at the given levels (MATLAB `contour`), in the matrix's x / y coordinates:
/// for every level the points of its lines, with a gap (not a number) between two lines.
pub fn contour_lines(m: &Matrix, levels: &[f64]) -> Vec<(f64, Vec<f64>, Vec<f64>)> {
    let (xs, ys) = surface_axes(m);
    let mut out = Vec::with_capacity(levels.len());
    for &level in levels {
        let pieces = iso_pieces(m, &xs, &ys, level);
        let mut meeting: std::collections::HashMap<usize, Vec<usize>> = std::collections::HashMap::new();
        for (i, piece) in pieces.iter().enumerate() {
            for (edge, _) in piece {
                meeting.entry(*edge).or_default().push(i);
            }
        }
        let mut used = vec![false; pieces.len()];
        // walk from edge to edge until the line closes or leaves the grid
        let follow = |from: usize, used: &mut Vec<bool>| -> Vec<(f64, f64)> {
            let mut line = Vec::new();
            let mut edge = from;
            while let Some(i) = meeting[&edge].iter().copied().find(|i| !used[*i]) {
                used[i] = true;
                let next = pieces[i][usize::from(pieces[i][0].0 == edge)];
                line.push(next.1);
                edge = next.0;
            }
            line
        };
        let (mut x, mut y) = (Vec::new(), Vec::new());
        for i in 0..pieces.len() {
            if used[i] {
                continue;
            }
            used[i] = true;
            let ahead = follow(pieces[i][1].0, &mut used);
            let behind = follow(pieces[i][0].0, &mut used);
            if !x.is_empty() {
                x.push(f64::NAN);
                y.push(f64::NAN);
            }
            for p in behind.iter().rev().chain([&pieces[i][0].1, &pieces[i][1].1]).chain(&ahead) {
                x.push(p.0);
                y.push(p.1);
            }
        }
        out.push((level, x, y));
    }
    out
}

/// A figure assembled from every plot block of a run: subplots merged by (rows, cols, index) in
/// pipeline order (later blocks on the same subplot add their series, as `hold on`).
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize, Default)]
pub struct Figure {
    pub name: String,
    pub props: PlotAxes,
    pub axes: Vec<PlotAxes>,
}

impl Figure {
    /// Groups plot axes from many steps into figures.
    pub fn assemble(all: &[PlotAxes]) -> Vec<Figure> {
        let mut figs: Vec<Figure> = Vec::new();
        for ax in all {
            let fig = match figs.iter_mut().find(|f| f.name == ax.figure) {
                Some(f) => f,
                None => {
                    figs.push(Figure {
                        name: ax.figure.clone(),
                        props: PlotAxes { figure: ax.figure.clone(), index: 0, ..Default::default() },
                        axes: Vec::new(),
                    });
                    figs.last_mut().unwrap()
                }
            };
            if ax.index == 0 {
                let p = &mut fig.props;
                p.width_mm = ax.width_mm;
                p.height_mm = ax.height_mm;
                p.font_pt = ax.font_pt;
                p.palette = ax.palette.clone();
                p.suptitle = ax.suptitle.clone();
                p.link_x = ax.link_x;
                continue;
            }
            match fig.axes.iter_mut().find(|a| a.rows == ax.rows && a.cols == ax.cols && a.index == ax.index) {
                Some(existing) => {
                    existing.series.extend(ax.series.iter().cloned());
                    if !ax.title.is_empty() {
                        existing.title = ax.title.clone();
                    }
                    if !ax.x_label.is_empty() {
                        existing.x_label = ax.x_label.clone();
                    }
                    if !ax.y_label.is_empty() {
                        existing.y_label = ax.y_label.clone();
                    }
                    if !ax.y2_label.is_empty() {
                        existing.y2_label = ax.y2_label.clone();
                    }
                    existing.hide_axes |= ax.hide_axes;
                    if ax.view3d.is_some() {
                        existing.view3d = ax.view3d.clone();
                    }
                    if ax.surface.is_some() {
                        existing.surface = ax.surface.clone();
                    }
                    if ax.image.is_some() {
                        existing.image = ax.image.clone();
                        existing.colormap = ax.colormap.clone();
                        existing.colorbar = ax.colorbar;
                        existing.clim = ax.clim;
                    }
                    existing.vlines.extend(ax.vlines.iter().cloned());
                    existing.hlines.extend(ax.hlines.iter().cloned());
                    existing.texts.extend(ax.texts.iter().cloned());
                    existing.xlim = ax.xlim.or(existing.xlim);
                    existing.ylim = ax.ylim.or(existing.ylim);
                    existing.zlim = ax.zlim.or(existing.zlim);
                    if ax.x_ticks.is_some() {
                        existing.x_ticks = ax.x_ticks.clone();
                    }
                    if ax.y_ticks.is_some() {
                        existing.y_ticks = ax.y_ticks.clone();
                    }
                    existing.x_log |= ax.x_log;
                    existing.y_log |= ax.y_log;
                    existing.legend &= ax.legend;
                    existing.grid &= ax.grid;
                    existing.equal_aspect |= ax.equal_aspect;
                    existing.polar |= ax.polar;
                }
                None => fig.axes.push(ax.clone()),
            }
        }
        for fig in &mut figs {
            // assign palette colours to series without an explicit colour, per subplot
            for ax in &mut fig.axes {
                let mut k = 0;
                for s in &mut ax.series {
                    if s.style.color.is_none() {
                        s.style.color = Some(palette_color(&fig.props.palette, k));
                        k += 1;
                    }
                }
            }
            fig.axes.sort_by_key(|a| a.index);
        }
        figs
    }

    /// Grid size of the figure: the largest rows × cols its subplots use.
    pub fn grid(&self) -> (usize, usize) {
        let rows = self.axes.iter().map(|a| a.rows).max().unwrap_or(1).max(1);
        let cols = self.axes.iter().map(|a| a.cols).max().unwrap_or(1).max(1);
        (rows, cols)
    }
}

/// Keeps the points of a series inside `[x0, x1]` and reduces them to at most about
/// `2 × columns` points by min–max decimation per column (what a screen or a printed figure can
/// show), so that a 30-minute recording does not become a 20 MB SVG.
pub fn decimate_series(x: &[f64], y: &[f64], x0: f64, x1: f64, columns: usize) -> Vec<[f64; 2]> {
    let n = x.len().min(y.len());
    if n == 0 {
        return Vec::new();
    }
    // min-max decimation is only meaningful for a function of a sorted x; paths that double back
    // or carry NaN breaks (contours, stems, arrows) are drawn as they are
    let sorted = x[..n].windows(2).all(|w| w[1] >= w[0]) && x[..n].iter().all(|v| v.is_finite());
    if !sorted {
        return (0..n).map(|i| [x[i], y[i]]).collect();
    }
    let i0 = x.partition_point(|v| *v < x0).saturating_sub(1);
    let i1 = (x.partition_point(|v| *v <= x1) + 1).min(n);
    let span = i1.saturating_sub(i0);
    let per_col = span / columns.max(1);
    if per_col <= 2 {
        return (i0..i1).map(|i| [x[i], y[i]]).collect();
    }
    let mut out = Vec::with_capacity(2 * columns + 2);
    let mut i = i0;
    while i < i1 {
        let end = (i + per_col).min(i1);
        let (mut mn, mut mx, mut imn, mut imx) = (f64::INFINITY, f64::NEG_INFINITY, i, i);
        for k in i..end {
            let v = y[k];
            if v < mn {
                mn = v;
                imn = k;
            }
            if v > mx {
                mx = v;
                imx = k;
            }
        }
        if !mn.is_finite() {
            // no finite value in this column: keep one break so the line stays interrupted
            out.push([x[i], f64::NAN]);
            i = end;
            continue;
        }
        if imn <= imx {
            out.push([x[imn], mn]);
            if imx != imn {
                out.push([x[imx], mx]);
            }
        } else {
            out.push([x[imx], mx]);
            out.push([x[imn], mn]);
        }
        i = end;
    }
    out
}

/// A named number with its unit and help id (L2).
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct Scalar {
    pub value: f64,
    pub unit: String,
    pub help_id: String,
    /// Display label (PRV relabelling, for example).
    #[serde(default)]
    pub label: String,
}

impl Scalar {
    pub fn new(value: f64, unit: &str, help_id: impl Into<String>) -> Scalar {
        let help_id = help_id.into();
        let label = help_id.rsplit('.').next().unwrap_or("").to_string();
        Scalar { value, unit: unit.to_string(), help_id, label }
    }
}

#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub enum Value {
    Signal(Channel),
    Peaks {
        idx: Vec<usize>,
        fs: f64,
        t_s: Vec<f64>,
    },
    Rr(RrSeries),
    Spectrum(Spectrum),
    Scalars(BTreeMap<String, Scalar>),
    Waveform {
        t_s: Vec<f64>,
        y: Vec<f64>,
        unit: Unit,
        name: String,
    },
    Quality(QualityStrip),
    Refused {
        reason: String,
    },
    /// Several channels at one rate (components, bands, regions, segments).
    Multi(Vec<Channel>),
    Matrix(Matrix),
    Filter(FilterDesign),
}

impl Value {
    pub fn kind(&self) -> DataKind {
        match self {
            Value::Signal(_) | Value::Quality(_) => DataKind::Samples,
            Value::Peaks { .. } => DataKind::Peaks,
            Value::Rr(_) => DataKind::RrIntervals,
            Value::Spectrum(_) => DataKind::Spectrum,
            Value::Scalars(_) | Value::Refused { .. } | Value::Waveform { .. } => DataKind::Scalars,
            Value::Multi(_) => DataKind::Multi,
            Value::Matrix(_) => DataKind::Matrix,
            Value::Filter(_) => DataKind::Filter,
        }
    }

    pub fn as_multi(&self) -> Option<&[Channel]> {
        match self {
            Value::Multi(v) => Some(v),
            _ => None,
        }
    }

    pub fn as_matrix(&self) -> Option<&Matrix> {
        match self {
            Value::Matrix(m) => Some(m),
            _ => None,
        }
    }

    pub fn as_spectrum(&self) -> Option<&Spectrum> {
        match self {
            Value::Spectrum(s) => Some(s),
            _ => None,
        }
    }

    pub fn as_filter(&self) -> Option<&FilterDesign> {
        match self {
            Value::Filter(f) => Some(f),
            _ => None,
        }
    }

    /// Short description for the inspector.
    pub fn summary(&self) -> String {
        use fiduwave_help::count;
        match self {
            Value::Signal(c) => format!("signal, {} at {} Hz", count(c.len(), "sample"), fiduwave_help::fmt_num(c.fs)),
            Value::Peaks { idx, .. } => count(idx.len(), "peak"),
            Value::Rr(r) => count(r.len(), "RR interval"),
            Value::Spectrum(s) => format!("spectrum, {}", count(s.freqs_hz.len(), "bin")),
            Value::Scalars(m) => count(m.len(), "number"),
            Value::Waveform { y, .. } => format!("curve, {}", count(y.len(), "point")),
            Value::Quality(q) => format!("quality strip, {}", count(q.labels.len(), "window")),
            Value::Refused { reason } => format!("refused: {reason}"),
            Value::Multi(v) => count(v.len(), "channel"),
            Value::Matrix(m) => format!("{}, {}", count(m.rows, "row"), count(m.cols, "column")),
            Value::Filter(f) => format!("filter {} (order {})", f.name, f.order),
        }
    }

    pub fn as_signal(&self) -> Option<&Channel> {
        match self {
            Value::Signal(c) => Some(c),
            _ => None,
        }
    }

    pub fn as_rr(&self) -> Option<&RrSeries> {
        match self {
            Value::Rr(r) => Some(r),
            _ => None,
        }
    }

    pub fn as_peaks(&self) -> Option<(&[usize], f64)> {
        match self {
            Value::Peaks { idx, fs, .. } => Some((idx, *fs)),
            _ => None,
        }
    }

    pub fn is_refused(&self) -> bool {
        matches!(self, Value::Refused { .. })
    }
}

/// Everything a block returns.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct StepOutput {
    pub value: Value,
    /// Summary numbers for the report (also for blocks whose value is a signal).
    pub scalars: BTreeMap<String, Scalar>,
    pub facts: SignalFacts,
    pub dynamic: DynamicFacts,
    #[serde(default)]
    pub events: Vec<Event>,
    /// A secondary value, for example the spectrum behind frequency-domain HRV.
    #[serde(default)]
    pub extra: Option<Value>,
    /// Per-window quality (ECG quality block) for the timeline strip.
    #[serde(default)]
    pub quality: Option<QualityStrip>,
    /// Fixed text produced by the block (a formula, a table), shown in the inspector.
    #[serde(default)]
    pub text: Option<String>,
    /// Plot axes produced by plot blocks (assembled into figures by the app and the report).
    #[serde(default)]
    pub plots: Vec<PlotAxes>,
}

impl StepOutput {
    pub fn signal(ch: Channel, facts: SignalFacts) -> StepOutput {
        StepOutput {
            value: Value::Signal(ch),
            scalars: BTreeMap::new(),
            facts,
            dynamic: DynamicFacts::default(),
            events: Vec::new(),
            extra: None,
            quality: None,
            text: None,
            plots: Vec::new(),
        }
    }

    pub fn new(value: Value, facts: SignalFacts) -> StepOutput {
        StepOutput {
            value,
            scalars: BTreeMap::new(),
            facts,
            dynamic: DynamicFacts::default(),
            events: Vec::new(),
            extra: None,
            quality: None,
            text: None,
            plots: Vec::new(),
        }
    }

    pub fn with_extra(mut self, v: Value) -> StepOutput {
        self.extra = Some(v);
        self
    }

    pub fn with_text(mut self, t: impl Into<String>) -> StepOutput {
        self.text = Some(t.into());
        self
    }

    pub fn with_events(mut self, e: Vec<Event>) -> StepOutput {
        self.events = e;
        self
    }

    /// Insert many scalars at once (unit and help prefix shared).
    pub fn with_scalars(mut self, prefix: &str, unit: &str, values: &BTreeMap<String, f64>) -> StepOutput {
        for (k, v) in values {
            self.scalars.insert(k.clone(), Scalar::new(*v, unit, format!("{prefix}.out.{k}")));
        }
        self
    }

    /// Give a unit to the numbers whose key fits.
    pub fn with_unit(mut self, unit: &str, fits: impl Fn(&str) -> bool) -> StepOutput {
        let of_value = if let Value::Scalars(m) = &mut self.value { Some(m) } else { None };
        for (_, s) in std::iter::once(&mut self.scalars).chain(of_value).flatten().filter(|(key, _)| fits(key)) {
            s.unit = unit.to_string();
        }
        self
    }

    pub fn with_scalar(mut self, name: &str, s: Scalar) -> StepOutput {
        self.scalars.insert(name.to_string(), s);
        self
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn marks_are_round_numbers() {
        assert_eq!(round_marks((0.0, 1.0)), [0.0, 0.5, 1.0]);
        assert_eq!(round_marks((-0.43, 0.43)), [-0.4, -0.2, 0.0, 0.2, 0.4]);
        assert_eq!(round_marks((0.0, 180.0)), [0.0, 50.0, 100.0, 150.0]);
        assert_eq!(round_marks((0.5, 19.5)), [5.0, 10.0, 15.0]);
        assert!(round_marks((1.0, 1.0)).is_empty());
        assert_eq!(mark_texts(&[-0.4, 0.0, 0.4]), ["-0.4", "0", "0.4"]);
    }

    /// Walls stand behind the data and numbers outside the box, from whatever side one looks.
    #[test]
    fn the_frame_stays_behind_the_data() {
        let b = Bounds3 { x: (0.0, 2.0), y: (-1.0, 1.0), z: (0.0, 10.0) };
        for azimuth_deg in [-170.0, -120.0, -37.5, 20.0, 75.0, 160.0] {
            for elevation_deg in [-40.0, 10.0, 60.0] {
                let view = View3D { azimuth_deg, elevation_deg, mode: "surf".into(), z_label: "height".into() };
                let f = frame3(&view, &b, "x", "y");
                assert_eq!(f.edges.len(), 9);
                assert_eq!(f.names.len(), 3);
                let corner = |x: f64, y: f64, z: f64| project3(&view, &b, x, y, z);
                let widest =
                    [(0.0, -1.0), (0.0, 1.0), (2.0, -1.0), (2.0, 1.0)].iter().map(|(x, y)| corner(*x, *y, 0.0).0).fold(f64::INFINITY, f64::min);
                let upright: Vec<&EdgeText> = f.marks.iter().filter(|m| m.1 == (-1.0, 0.0)).collect();
                assert!(!upright.is_empty() && upright.iter().all(|m| (m.0.0 - widest).abs() < 1e-9), "the vertical axis stands at the left end");
            }
        }
    }

    #[test]
    fn iso_lines_are_joined() {
        // a cone: the line of equal height is one closed circle
        let n = 21;
        let mut m = Matrix { kind: MatrixKind::Image, rows: n, cols: n, ..Default::default() };
        m.data = (0..n * n).map(|i| ((i / n) as f64 - 10.0).hypot((i % n) as f64 - 10.0)).collect();
        let (_, x, y) = contour_lines(&m, &[6.0]).remove(0);
        assert!(x.iter().all(|v| v.is_finite()), "one line without gaps");
        assert!((x[0] - x[x.len() - 1]).abs() < 1e-9 && (y[0] - y[y.len() - 1]).abs() < 1e-9, "closed");
        assert!(x.iter().zip(&y).all(|(a, b)| ((a - 10.0).hypot(b - 10.0) - 6.0).abs() < 0.2));
        // a line that leaves the grid is open
        let (_, x, _) = contour_lines(&m, &[12.0]).remove(0);
        assert_eq!(x.iter().filter(|v| v.is_nan()).count(), 3, "four corners");
    }
}
