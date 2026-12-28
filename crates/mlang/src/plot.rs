//! The figures a script builds: figures, subplot axes, series and decorations. The host (app or
//! CLI) converts this model into Fiduwave figures for display and SVG export.

use serde::{Deserialize, Serialize};

#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
pub enum SeriesKindDoc {
    Line,
    Scatter,
    Stem,
    Stairs,
    Bar,
    BarH,
    Area,
    ErrorBar,
    Histogram,
    BoxPlot,
    Pie,
    Quiver,
    Line3,
}

#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
pub struct SeriesDoc {
    pub kind: SeriesKindDoc,
    pub x: Vec<f64>,
    pub y: Vec<f64>,
    pub z: Vec<f64>,
    /// Error bar half-lengths, bar widths, histogram bin widths.
    pub extra: Vec<f64>,
    pub name: String,
    pub color: Option<[u8; 3]>,
    pub line: String,
    pub marker: String,
    pub width: f32,
    pub marker_size: f32,
    pub right_axis: bool,
    pub labels: Vec<String>,
}

impl SeriesDoc {
    pub fn new(kind: SeriesKindDoc, x: Vec<f64>, y: Vec<f64>) -> SeriesDoc {
        SeriesDoc {
            kind,
            x,
            y,
            z: Vec::new(),
            extra: Vec::new(),
            name: String::new(),
            color: None,
            line: "solid".into(),
            marker: "none".into(),
            width: 1.5,
            marker_size: 4.0,
            right_axis: false,
            labels: Vec::new(),
        }
    }
}

#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
pub struct GridDoc {
    pub rows: usize,
    pub cols: usize,
    /// Row-major values.
    pub data: Vec<f64>,
    pub x: Vec<f64>,
    pub y: Vec<f64>,
}

/// Marks of an axis that a script chose (`xticks`, `xticklabels`).
#[derive(Clone, Debug, Default, PartialEq, Serialize, Deserialize)]
pub struct TicksDoc {
    /// Places; `None` leaves them to the program, an empty list means no marks.
    pub at: Option<Vec<f64>>,
    /// Words instead of the numbers, in the order of the places.
    pub names: Option<Vec<String>>,
}

#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
pub struct AxesDoc {
    pub rows: usize,
    pub cols: usize,
    pub index: usize,
    pub series: Vec<SeriesDoc>,
    pub title: String,
    pub xlabel: String,
    pub ylabel: String,
    pub zlabel: String,
    pub y2label: String,
    pub xlim: Option<(f64, f64)>,
    pub ylim: Option<(f64, f64)>,
    pub zlim: Option<(f64, f64)>,
    pub xticks: TicksDoc,
    pub yticks: TicksDoc,
    pub xlog: bool,
    pub ylog: bool,
    pub grid: bool,
    pub hold: bool,
    pub legend: Option<Vec<String>>,
    pub legend_on: bool,
    pub image: Option<GridDoc>,
    pub surface: Option<GridDoc>,
    /// Contour levels requested for `contour` / `contourf` (empty = automatic).
    pub contour_levels: Vec<f64>,
    pub contour_filled: bool,
    pub view: Option<(f64, f64)>,
    pub mode3d: String,
    pub colormap: String,
    pub colorbar: bool,
    pub clim: Option<(f64, f64)>,
    pub texts: Vec<(f64, f64, String)>,
    pub xlines: Vec<(f64, String)>,
    pub ylines: Vec<(f64, String)>,
    pub polar: bool,
    pub equal: bool,
    pub axis_off: bool,
    pub right_axis_active: bool,
    pub color_index: usize,
}

impl AxesDoc {
    pub fn new(rows: usize, cols: usize, index: usize) -> AxesDoc {
        AxesDoc {
            rows,
            cols,
            index,
            series: Vec::new(),
            title: String::new(),
            xlabel: String::new(),
            ylabel: String::new(),
            zlabel: String::new(),
            y2label: String::new(),
            xlim: None,
            ylim: None,
            zlim: None,
            xticks: TicksDoc::default(),
            yticks: TicksDoc::default(),
            xlog: false,
            ylog: false,
            grid: false,
            hold: false,
            legend: None,
            legend_on: false,
            image: None,
            surface: None,
            contour_levels: Vec::new(),
            contour_filled: false,
            view: None,
            mode3d: String::new(),
            colormap: "parula".into(),
            colorbar: false,
            clim: None,
            texts: Vec::new(),
            xlines: Vec::new(),
            ylines: Vec::new(),
            polar: false,
            equal: false,
            axis_off: false,
            right_axis_active: false,
            color_index: 0,
        }
    }

    /// Called before a plotting command adds series. Without `hold on` a new plot replaces the old
    /// one with everything that belonged to it: labels, limits, marks and lines. The colour map
    /// belongs to the figure and stays.
    pub fn prepare_for_plot(&mut self) {
        if !self.hold {
            let colormap = std::mem::take(&mut self.colormap);
            *self = AxesDoc { colormap, ..AxesDoc::new(self.rows, self.cols, self.index) };
        }
    }

    /// The next colour of MATLAB's default order.
    pub fn next_color(&mut self) -> [u8; 3] {
        let c = DEFAULT_COLORS[self.color_index % DEFAULT_COLORS.len()];
        self.color_index += 1;
        c
    }
}

/// MATLAB's `lines` colour order (R2014b and later).
pub const DEFAULT_COLORS: [[u8; 3]; 7] =
    [[0, 114, 189], [217, 83, 25], [237, 177, 32], [126, 47, 142], [119, 172, 48], [77, 190, 238], [162, 20, 47]];

#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
pub struct FigureDoc {
    pub number: usize,
    pub name: String,
    pub suptitle: String,
    pub axes: Vec<AxesDoc>,
    pub current_axes: usize,
    pub link_x: bool,
}

impl FigureDoc {
    pub fn new(number: usize) -> FigureDoc {
        FigureDoc { number, name: format!("Figure {number}"), suptitle: String::new(), axes: Vec::new(), current_axes: 0, link_x: false }
    }
}

/// Everything the plotting commands maintain.
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize, Default)]
pub struct PlotState {
    pub figures: Vec<FigureDoc>,
    pub current: Option<usize>,
    /// `saveas` / `exportgraphics` requests: (figure number, file path).
    pub saves: Vec<(usize, String)>,
    /// Bumped whenever a figure changes.
    pub generation: u64,
}

impl PlotState {
    pub fn touch(&mut self) {
        self.generation += 1;
    }

    /// The current figure, created as Figure 1 when there is none.
    pub fn figure(&mut self) -> &mut FigureDoc {
        if self.current.is_none() || self.current.map(|c| c >= self.figures.len()).unwrap_or(true) {
            let number = self.figures.iter().map(|f| f.number).max().unwrap_or(0) + 1;
            self.figures.push(FigureDoc::new(number));
            self.current = Some(self.figures.len() - 1);
        }
        let i = self.current.unwrap();
        &mut self.figures[i]
    }

    /// Select or create the figure with this number.
    pub fn select_figure(&mut self, number: usize) {
        if let Some(i) = self.figures.iter().position(|f| f.number == number) {
            self.current = Some(i);
        } else {
            self.figures.push(FigureDoc::new(number));
            self.current = Some(self.figures.len() - 1);
        }
        self.touch();
    }

    pub fn new_figure(&mut self) -> usize {
        let number = self.figures.iter().map(|f| f.number).max().unwrap_or(0) + 1;
        self.figures.push(FigureDoc::new(number));
        self.current = Some(self.figures.len() - 1);
        self.touch();
        number
    }

    /// The current axes of the current figure (a single axes is created when there is none).
    pub fn axes(&mut self) -> &mut AxesDoc {
        let fig = self.figure();
        if fig.axes.is_empty() {
            fig.axes.push(AxesDoc::new(1, 1, 1));
            fig.current_axes = 0;
        }
        let i = fig.current_axes.min(fig.axes.len() - 1);
        &mut fig.axes[i]
    }

    /// `subplot(m, n, p)`: select (or create) that axes.
    pub fn subplot(&mut self, rows: usize, cols: usize, index: usize) {
        let fig = self.figure();
        // a new grid replaces axes of another grid at the same slot
        if let Some(i) = fig.axes.iter().position(|a| a.rows == rows && a.cols == cols && a.index == index) {
            fig.current_axes = i;
        } else {
            fig.axes.retain(|a| a.rows == rows && a.cols == cols || (a.rows == 1 && a.cols == 1 && rows == 1 && cols == 1));
            if !(rows == 1 && cols == 1) {
                fig.axes.retain(|a| !(a.rows == 1 && a.cols == 1));
            }
            fig.axes.push(AxesDoc::new(rows, cols, index));
            fig.current_axes = fig.axes.len() - 1;
        }
        self.touch();
    }

    pub fn clear_figure(&mut self) {
        let fig = self.figure();
        fig.axes.clear();
        fig.current_axes = 0;
        fig.suptitle.clear();
        self.touch();
    }

    pub fn close_all(&mut self) {
        self.figures.clear();
        self.current = None;
        self.touch();
    }

    pub fn close_current(&mut self) {
        if let Some(i) = self.current {
            if i < self.figures.len() {
                self.figures.remove(i);
            }
            self.current = if self.figures.is_empty() { None } else { Some(self.figures.len() - 1) };
            self.touch();
        }
    }
}

/// Parse a MATLAB line specification such as `'r--o'` into (colour, line style, marker).
pub fn parse_linespec(spec: &str) -> Option<(Option<[u8; 3]>, Option<String>, Option<String>)> {
    let mut color = None;
    let mut line = None;
    let mut marker = None;
    let mut rest = spec;
    let mut any = false;
    while !rest.is_empty() {
        if let Some(r) = rest.strip_prefix("--") {
            line = Some("dashed".to_string());
            rest = r;
        } else if let Some(r) = rest.strip_prefix("-.") {
            line = Some("dashdot".to_string());
            rest = r;
        } else if let Some(r) = rest.strip_prefix('-') {
            line = Some("solid".to_string());
            rest = r;
        } else if let Some(r) = rest.strip_prefix(':') {
            line = Some("dotted".to_string());
            rest = r;
        } else {
            let c = rest.chars().next().unwrap();
            match c {
                'r' => color = Some([255, 0, 0]),
                'g' => color = Some([0, 128, 0]),
                'b' => color = Some([0, 0, 255]),
                'c' => color = Some([0, 191, 191]),
                'm' => color = Some([191, 0, 191]),
                'y' => color = Some([191, 191, 0]),
                'k' => color = Some([0, 0, 0]),
                'w' => color = Some([255, 255, 255]),
                'o' | '+' | '*' | '.' | 'x' | 's' | 'd' | '^' | 'v' | '>' | '<' | 'p' | 'h' => marker = Some(c.to_string()),
                _ => return None,
            }
            rest = &rest[c.len_utf8()..];
        }
        any = true;
    }
    if !any {
        return None;
    }
    Some((color, line, marker))
}

/// Colour names and `[r g b]` triplets for the `'Color'` option.
pub fn parse_color_name(s: &str) -> Option<[u8; 3]> {
    Some(match s.to_ascii_lowercase().as_str() {
        "r" | "red" => [255, 0, 0],
        "g" | "green" => [0, 128, 0],
        "b" | "blue" => [0, 0, 255],
        "c" | "cyan" => [0, 191, 191],
        "m" | "magenta" => [191, 0, 191],
        "y" | "yellow" => [191, 191, 0],
        "k" | "black" => [0, 0, 0],
        "w" | "white" => [255, 255, 255],
        "none" => return None,
        _ => return None,
    })
}
