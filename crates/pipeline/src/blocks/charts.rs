//! Figures that analysis steps draw of their own results: a Bode diagram, a curve over its data, a
//! density over a histogram. The executor names them after their step, and they appear in the
//! figures view, in the report and in SVG exports like the figures of plot steps.

use crate::StepOutput;
use crate::value::{Matrix, PlotAxes, PlotSeries, PlotStyle, SeriesKind};
use fiduwave_dsp::stats;

/// More points than this say nothing more on a screen or on paper.
const MOST_DOTS: usize = 4000;

pub(crate) struct Chart {
    axes: PlotAxes,
}

impl Chart {
    pub fn new(title: &str, x_label: &str, y_label: &str) -> Chart {
        Chart {
            axes: PlotAxes {
                figure: String::new(),
                title: title.into(),
                x_label: x_label.into(),
                y_label: y_label.into(),
                legend: false,
                colorbar: false,
                ..Default::default()
            },
        }
    }

    pub fn titled(mut self, title: &str) -> Chart {
        self.axes.title = title.into();
        self
    }

    /// The place in a figure with several panels.
    pub fn panel(mut self, rows: usize, cols: usize, index: usize) -> Chart {
        (self.axes.rows, self.axes.cols, self.axes.index) = (rows, cols, index);
        self
    }

    pub fn log_x(mut self) -> Chart {
        self.axes.x_log = true;
        self
    }

    pub fn equal(mut self) -> Chart {
        self.axes.equal_aspect = true;
        self
    }

    pub fn x_range(mut self, lo: f64, hi: f64) -> Chart {
        self.axes.xlim = (hi > lo).then_some((lo, hi));
        self
    }

    pub fn y_range(mut self, lo: f64, hi: f64) -> Chart {
        self.axes.ylim = (hi > lo).then_some((lo, hi));
        self
    }

    fn add(mut self, kind: SeriesKind, name: &str, x: Vec<f64>, y: Vec<f64>, extra: Vec<f64>, style: PlotStyle) -> Chart {
        self.axes.legend |= !name.is_empty();
        self.axes.series.push(PlotSeries { name: name.into(), kind, x, y, extra, style, right_axis: false, labels: Vec::new() });
        self
    }

    pub fn line(self, name: &str, x: &[f64], y: &[f64]) -> Chart {
        self.add(SeriesKind::Line, name, x.to_vec(), y.to_vec(), Vec::new(), PlotStyle { width: 1.8, ..Default::default() })
    }

    /// A line of one colour, for things that belong together.
    pub fn coloured(self, name: &str, x: &[f64], y: &[f64], color: [u8; 3], width: f32) -> Chart {
        self.add(SeriesKind::Line, name, x.to_vec(), y.to_vec(), Vec::new(), PlotStyle { color: Some(color), width, ..Default::default() })
    }

    /// The space between two curves, such as a mean plus and minus its spread.
    pub fn band(self, name: &str, x: &[f64], low: &[f64], high: &[f64], color: [u8; 3]) -> Chart {
        self.add(SeriesKind::Band, name, x.to_vec(), high.to_vec(), low.to_vec(), PlotStyle { color: Some(color), ..Default::default() })
    }

    /// A curve that jumps from one level to the next.
    pub fn stairs(self, name: &str, x: &[f64], y: &[f64]) -> Chart {
        self.add(SeriesKind::Stairs, name, x.to_vec(), y.to_vec(), Vec::new(), PlotStyle { width: 1.8, ..Default::default() })
    }

    pub fn dashed(self, name: &str, x: &[f64], y: &[f64]) -> Chart {
        self.add(SeriesKind::Line, name, x.to_vec(), y.to_vec(), Vec::new(), PlotStyle { line: "dashed".into(), ..Default::default() })
    }

    /// Measured values: small dots, in grey so that a curve over them stands out.
    pub fn data(self, name: &str, x: &[f64], y: &[f64]) -> Chart {
        let step = x.len().div_ceil(MOST_DOTS).max(1);
        let pick = |v: &[f64]| v.iter().step_by(step).copied().collect::<Vec<_>>();
        self.add(
            SeriesKind::Scatter,
            name,
            pick(x),
            pick(y),
            Vec::new(),
            PlotStyle { color: Some([140, 148, 163]), marker: "o".into(), marker_size: 3.0, ..Default::default() },
        )
    }

    /// Points with a colour of the palette.
    pub fn dots(self, name: &str, x: &[f64], y: &[f64]) -> Chart {
        let step = x.len().div_ceil(MOST_DOTS).max(1);
        let pick = |v: &[f64]| v.iter().step_by(step).copied().collect::<Vec<_>>();
        self.add(SeriesKind::Scatter, name, pick(x), pick(y), Vec::new(), PlotStyle { marker: "o".into(), marker_size: 4.0, ..Default::default() })
    }

    /// Many points that together look like a line.
    pub fn trace(self, name: &str, x: &[f64], y: &[f64]) -> Chart {
        self.add(
            SeriesKind::Scatter,
            name,
            x.to_vec(),
            y.to_vec(),
            Vec::new(),
            PlotStyle { marker: ".".into(), marker_size: 2.2, ..Default::default() },
        )
    }

    pub fn crosses(self, name: &str, x: &[f64], y: &[f64]) -> Chart {
        self.add(
            SeriesKind::Scatter,
            name,
            x.to_vec(),
            y.to_vec(),
            Vec::new(),
            PlotStyle { marker: "x".into(), marker_size: 10.0, color: Some([255, 110, 110]), ..Default::default() },
        )
    }

    pub fn stem(self, name: &str, x: &[f64], y: &[f64]) -> Chart {
        self.add(SeriesKind::Stem, name, x.to_vec(), y.to_vec(), Vec::new(), PlotStyle { marker: "o".into(), ..Default::default() })
    }

    /// Points of one colour.
    pub fn points(self, name: &str, x: &[f64], y: &[f64], color: [u8; 3], size: f32) -> Chart {
        let step = x.len().div_ceil(MOST_DOTS).max(1);
        let pick = |v: &[f64]| v.iter().step_by(step).copied().collect::<Vec<_>>();
        self.add(
            SeriesKind::Scatter,
            name,
            pick(x),
            pick(y),
            Vec::new(),
            PlotStyle { marker: "o".into(), marker_size: size, color: Some(color), ..Default::default() },
        )
    }

    /// Bars around their middles.
    pub fn bars(self, name: &str, x: &[f64], y: &[f64], width: f64) -> Chart {
        self.add(SeriesKind::Histogram, name, x.to_vec(), y.to_vec(), vec![width], PlotStyle { color: Some([140, 148, 163]), ..Default::default() })
    }

    /// Bars with the area one, so that they can be compared with a density.
    pub fn density(self, name: &str, values: &[f64]) -> Chart {
        let bins = ((values.len() as f64).sqrt().ceil() as usize).clamp(8, 60);
        let (edges, counts) = stats::histogram(values, bins, None);
        let width = edges[1] - edges[0];
        let total = counts.iter().sum::<usize>() as f64 * width;
        let centres: Vec<f64> = edges.windows(2).map(|w| 0.5 * (w[0] + w[1])).collect();
        let heights: Vec<f64> = counts.iter().map(|c| *c as f64 / total).collect();
        self.bars(name, &centres, &heights, width)
    }

    /// One box for each group: quartiles, median, whiskers up to 1.5 times the box, and the values
    /// beyond them.
    pub fn boxes(mut self, groups: &[(String, Vec<f64>)]) -> Chart {
        let (mut x, mut medians, mut extra, mut names) = (Vec::new(), Vec::new(), Vec::new(), Vec::new());
        let (mut far_x, mut far_y) = (Vec::new(), Vec::new());
        for (k, (name, values)) in groups.iter().enumerate() {
            let values: Vec<f64> = values.iter().copied().filter(|v| v.is_finite()).collect();
            if values.is_empty() {
                continue;
            }
            let (q1, q3) = (stats::percentile(&values, 25.0), stats::percentile(&values, 75.0));
            let (low, high) = (q1 - 1.5 * (q3 - q1), q3 + 1.5 * (q3 - q1));
            let inside = values.iter().copied().filter(|v| (low..=high).contains(v));
            let (lo, hi) = inside.fold((q1, q3), |(a, b), v| (a.min(v), b.max(v)));
            let place = (k + 1) as f64;
            x.push(place);
            medians.push(stats::median(&values));
            extra.extend([q1, q3, lo, hi, 0.5]);
            names.push(name.clone());
            for v in values.iter().filter(|v| !(low..=high).contains(*v)).take(MOST_DOTS / groups.len().max(1)) {
                far_x.push(place);
                far_y.push(*v);
            }
        }
        self.axes.series.push(PlotSeries {
            name: String::new(),
            kind: SeriesKind::BoxPlot,
            x,
            y: medians,
            extra,
            style: PlotStyle::default(),
            right_axis: false,
            labels: names,
        });
        if far_x.is_empty() {
            return self;
        }
        self.add(SeriesKind::Scatter, "", far_x, far_y, Vec::new(), PlotStyle { marker: "+".into(), ..Default::default() })
    }

    /// A map under the curves.
    pub fn over(mut self, m: &Matrix) -> Chart {
        self.axes.image = Some(m.clone());
        self.axes.y_log = m.log_scale && m.y.iter().all(|v| *v > 0.0) && m.y.len() >= 2;
        self.axes.grid = false;
        self
    }

    /// A line that stands out on a map.
    pub fn marked(self, name: &str, x: &[f64], y: &[f64]) -> Chart {
        self.add(
            SeriesKind::Line,
            name,
            x.to_vec(),
            y.to_vec(),
            Vec::new(),
            PlotStyle { color: Some([255, 70, 70]), width: 2.0, ..Default::default() },
        )
    }

    pub fn across(mut self, y: f64, name: &str) -> Chart {
        self.axes.hlines.push((y, name.into()));
        self
    }

    pub fn upright(mut self, x: f64, name: &str) -> Chart {
        self.axes.vlines.push((x, name.into()));
        self
    }

    /// Words at places of an axis instead of its numbers.
    pub fn y_names(mut self, names: &[(f64, &str)]) -> Chart {
        self.axes.y_ticks =
            Some(crate::value::Ticks { at: names.iter().map(|n| n.0).collect(), names: names.iter().map(|n| n.1.to_string()).collect() });
        self
    }

    pub fn x_names(mut self, names: &[(f64, &str)]) -> Chart {
        self.axes.x_ticks =
            Some(crate::value::Ticks { at: names.iter().map(|n| n.0).collect(), names: names.iter().map(|n| n.1.to_string()).collect() });
        self
    }

    /// Without a legend: the axes already carry the names.
    pub fn quiet(mut self) -> Chart {
        self.axes.legend = false;
        self
    }

    /// The values at both ends of the colours.
    pub fn colour_range(mut self, lo: f64, hi: f64) -> Chart {
        self.axes.clim = (hi > lo).then_some((lo, hi));
        self
    }

    /// The colours of a map, with a scale beside it.
    pub fn colours(mut self, map: &str) -> Chart {
        self.axes.colormap = map.into();
        self.axes.colorbar = true;
        self
    }

    /// The outline of a head from above with its electrodes, over a map of the scalp.
    pub fn head(mut self, electrodes: &[String]) -> Chart {
        use fiduwave_biosignal::montage;
        self.axes.equal_aspect = true;
        self.axes.hide_axes = true;
        self.axes.grid = false;
        (self.axes.xlim, self.axes.ylim) = (Some((-1.15, 1.15)), Some((-1.08, 1.2)));
        let ink = [90, 96, 110];
        for line in montage::outline() {
            let (x, y): (Vec<f64>, Vec<f64>) = line.into_iter().unzip();
            self = self.coloured("", &x, &y, ink, 2.0);
        }
        let places: Vec<(f64, f64)> =
            electrodes.iter().filter_map(|n| montage::electrode(n)).filter_map(|n| montage::position_of(&n)).map(montage::from_above).collect();
        let (x, y): (Vec<f64>, Vec<f64>) = places.into_iter().unzip();
        self.points("", &x, &y, [20, 22, 28], 3.5)
    }

    pub fn draw(self, out: &mut StepOutput) {
        out.plots.push(self.axes);
    }
}

/// The range of the finite values, a little wider.
pub(crate) fn range_of(values: &[f64]) -> (f64, f64) {
    let (lo, hi) = values.iter().filter(|v| v.is_finite()).fold((f64::INFINITY, f64::NEG_INFINITY), |(a, b), v| (a.min(*v), b.max(*v)));
    let room = 0.08 * (hi - lo);
    (lo - room, hi + room)
}
