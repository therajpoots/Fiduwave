//! One look for all plots: axis steps of 1, 2 or 5, labels that are never too few or too many, a
//! quiet grid, and hover text with units.

use egui_plot::{GridInput, GridMark, HoverPosition, Plot};
use std::ops::RangeInclusive;

/// Smallest distance between grid lines that `egui_plot` works with, in points.
const FINEST: f64 = 8.0;

/// Marks at 1, 2 or 5 times a power of ten. Labelled marks are at least `apart` points from each
/// other; the lines between them stay closer than `fine` points, so that they get no label.
pub fn steps(apart: f64, fine: f64) -> impl Fn(GridInput) -> Vec<GridMark> {
    move |input| {
        let (lo, hi) = input.bounds;
        let per_point = input.base_step_size / FINEST;
        let wanted = per_point * apart;
        if !(wanted > 0.0 && wanted.is_finite() && hi > lo) {
            return Vec::new();
        }
        let power = 10f64.powf(wanted.log10().floor());
        let (factor, parts) =
            [(1.0, 5.0), (2.0, 4.0), (5.0, 5.0), (10.0, 5.0)].into_iter().find(|(f, _)| f * power >= wanted * 0.999).unwrap_or((10.0, 5.0));
        let major = factor * power;
        let mut parts: f64 = parts;
        if major / parts / per_point > fine {
            parts *= 2.0;
        }
        let minor = major / parts;
        let (first, last) = ((lo / minor).ceil(), (hi / minor).floor());
        if !(last - first < 5000.0) {
            return Vec::new();
        }
        (first as i64..=last as i64)
            .map(|k| {
                let labelled = k % parts as i64 == 0;
                GridMark { value: k as f64 * minor, step_size: if labelled { major } else { minor } }
            })
            .collect()
    }
}

/// A number with as many decimals as the steps of the axis need.
pub fn number(mark: GridMark, _range: &RangeInclusive<f64>) -> String {
    let (v, step) = (mark.value, mark.step_size);
    if v.abs() < step * 1e-6 {
        return "0".into();
    }
    if step >= 1e5 || step < 1e-4 {
        let text = format!("{v:.1e}");
        return text.replace(".0e", "e");
    }
    let decimals = (-step.log10() - 1e-9).ceil().max(0.0) as usize;
    format!("{v:.decimals$}")
}

/// Labelled steps for long times in seconds, and into how many parts the lines between them cut each.
const CLOCK: [(f64, i64); 13] = [
    (120.0, 4),
    (300.0, 5),
    (600.0, 5),
    (1800.0, 3),
    (3600.0, 6),
    (7200.0, 4),
    (10_800.0, 3),
    (21_600.0, 6),
    (43_200.0, 4),
    (86_400.0, 4),
    (172_800.0, 4),
    (432_000.0, 5),
    (864_000.0, 5),
];

/// Like `steps` for a time axis in seconds, but a long recording gets whole minutes, hours or days.
pub fn clock(apart: f64, fine: f64) -> impl Fn(GridInput) -> Vec<GridMark> {
    let plain = steps(apart, fine);
    move |input| {
        let (lo, hi) = input.bounds;
        let wanted = input.base_step_size / FINEST * apart;
        let Some((major, parts)) = CLOCK.into_iter().find(|(step, _)| wanted > 100.0 && *step >= wanted) else { return plain(input) };
        let minor = major / parts as f64;
        let (first, last) = ((lo / minor).ceil() as i64, (hi / minor).floor() as i64);
        (first..=last.min(first + 5000))
            .map(|k| GridMark { value: k as f64 * minor, step_size: if k % parts == 0 { major } else { minor } })
            .collect()
    }
}

/// The time at a mark of `clock`: "90", "5 min", "1:20", "3 h", "2 d".
pub fn clock_time(mark: GridMark, range: &RangeInclusive<f64>) -> String {
    let (t, step) = (mark.value.round() as i64, mark.step_size);
    if !CLOCK.iter().any(|(s, parts)| *s == step || (s / *parts as f64 == step && step >= 60.0)) || step < 60.0 || mark.value < 0.0 {
        return number(mark, range);
    }
    match t {
        0 => "0".into(),
        _ if step >= 86_400.0 && t % 86_400 == 0 => format!("{} d", t / 86_400),
        _ if t % 3600 == 0 => format!("{} h", t / 3600),
        _ if t < 3600 => format!("{} min", t / 60),
        _ => format!("{}:{:02}", t / 3600, t / 60 % 60),
    }
}

/// Marks of an axis that shows decimal logarithms: every power of ten, 2 and 5 where there is room.
pub fn decades(input: GridInput) -> Vec<GridMark> {
    let (lo, hi) = input.bounds;
    if !(hi > lo && hi - lo < 60.0) {
        return Vec::new();
    }
    let mut out = Vec::new();
    for d in lo.floor() as i64..=hi.ceil() as i64 {
        out.push(GridMark { value: d as f64, step_size: 1.0 });
        for m in 2..10 {
            // 2 and 5 may carry a label, the others are lines only
            let step_size = if m == 2 || m == 5 { 0.3 } else { 0.045 };
            out.push(GridMark { value: d as f64 + (m as f64).log10(), step_size });
        }
    }
    out.retain(|m| m.value >= lo && m.value <= hi);
    out
}

/// The number whose decimal logarithm is `mark.value`.
pub fn power_of_ten(mark: GridMark, _range: &RangeInclusive<f64>) -> String {
    if mark.step_size < 0.2 {
        return String::new();
    }
    let v = 10f64.powf(mark.value);
    if (1e-4..1e5).contains(&v) { format!("{}", (v * 1e6).round() / 1e6) } else { format!("{v:.0e}") }
}

/// Marks at chosen places only. `log` places them on an axis that shows decimal logarithms.
pub fn chosen(ticks: &fiduwave_pipeline::Ticks, log: bool) -> impl Fn(GridInput) -> Vec<GridMark> + 'static {
    let at: Vec<f64> = ticks.at.iter().map(|v| if log { v.log10() } else { *v }).filter(|v| v.is_finite()).collect();
    move |input| {
        let (lo, hi) = input.bounds;
        // a wide step keeps every label visible, however close the marks are
        at.iter().filter(|v| **v >= lo && **v <= hi).map(|v| GridMark { value: *v, step_size: hi - lo }).collect()
    }
}

/// The texts that belong to the marks of `chosen`.
pub fn chosen_names(ticks: &fiduwave_pipeline::Ticks, log: bool) -> impl Fn(GridMark, &RangeInclusive<f64>) -> String + 'static {
    let marks: Vec<(f64, String)> = ticks.marks(fiduwave_help::fmt_num).into_iter().map(|(v, l)| (if log { v.log10() } else { v }, l)).collect();
    move |mark, range| {
        let near = 1e-6 * (range.end() - range.start()).abs();
        marks.iter().find(|(v, _)| (v - mark.value).abs() <= near).map(|(_, l)| l.clone()).unwrap_or_default()
    }
}

/// The parts of a line between its gaps (points that are not numbers). A line with a missing point
/// cannot be drawn in one go, because the corners beside the gap have no direction.
pub fn parts(pts: &[[f64; 2]]) -> impl Iterator<Item = &[[f64; 2]]> {
    pts.split(|p| !(p[0].is_finite() && p[1].is_finite())).filter(|p| p.len() > 1)
}

/// The stretches without data, from the last point before to the first point behind.
pub fn gaps(pts: &[[f64; 2]]) -> Vec<(f64, f64)> {
    let mut out = Vec::new();
    let mut last: Option<f64> = pts.first().map(|p| p[0]);
    let mut open = false;
    for p in pts {
        if p[1].is_finite() {
            if let (true, Some(from)) = (open, last) {
                out.push((from, p[0]));
            }
            (last, open) = (Some(p[0]), false);
        } else {
            open = true;
        }
    }
    if let (true, Some(from), Some(end)) = (open, last, pts.last()) {
        out.push((from, end[0]));
    }
    out
}

/// Round steps on both axes; `wheel` does the zooming.
pub fn nice<'a>(plot: Plot<'a>) -> Plot<'a> {
    plot.x_grid_spacer(steps(70.0, 58.0))
        .y_grid_spacer(steps(32.0, 19.0))
        .x_axis_formatter(number)
        .y_axis_formatter(number)
        .allow_scroll([true, false])
        .grid_color(grid())
}

/// A grey that stays behind the data on dark and on light ground.
pub fn grid() -> egui::Color32 {
    egui::Color32::from_rgb(128, 134, 150).gamma_multiply(0.62)
}

/// How much closer the view goes for this turn of the wheel.
pub fn closer(turn: f32) -> f32 {
    (0.004 * turn).exp()
}

/// The wheel zooms around the pointer, along the axes that are named. A double click shows
/// everything again.
pub fn wheel(plot: &mut egui_plot::PlotUi, axes: [bool; 2]) {
    if !plot.response().contains_pointer() {
        return;
    }
    let turn = plot.ctx().input(|i| i.smooth_scroll_delta.y);
    if turn != 0.0 {
        let along = |on: bool| if on { closer(turn) } else { 1.0 };
        plot.zoom_bounds_around_hovered(egui::vec2(along(axes[0]), along(axes[1])));
    }
}

/// Let the view follow its data, or the limits that the plot names, until somebody zooms or moves
/// it: a plot with limits of its own would otherwise stay for ever where the first data put it. When
/// `about` changes, usually the ends of the x axis, the data is about something else, and the view
/// starts anew.
pub fn follow(plot: &mut egui_plot::PlotUi, about: &[f64]) {
    let id = plot.response().id.with("about");
    let about: Vec<u64> = about.iter().map(|v| v.to_bits()).collect();
    if plot.ctx().data(|d| d.get_temp::<Vec<u64>>(id)).as_ref() != Some(&about) {
        plot.ctx().data_mut(|d| d.insert_temp(id, about));
        plot.set_auto_bounds([true, true]);
    }
}

/// The first and the last place on the x axis.
pub fn extent(x: impl Iterator<Item = f64>) -> [f64; 2] {
    x.filter(|x| x.is_finite()).fold([f64::MAX, f64::MIN], |[a, b], x| [a.min(x), b.max(x)])
}

/// Hover text: the place under the pointer with the units of both axes.
pub fn readout<'a>(x: &'static str, y: &'static str) -> impl Fn(&HoverPosition<'_>) -> Option<String> + 'a {
    move |at| {
        let p = match at {
            HoverPosition::NearDataPoint { position, .. } | HoverPosition::Elsewhere { position } => position,
        };
        Some(format!("{} {x}\n{} {y}", fiduwave_help::fmt_num(p.x), fiduwave_help::fmt_num(p.y)))
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    fn labels(lo: f64, hi: f64, points: f64) -> Vec<String> {
        let marks = steps(70.0, 58.0)(GridInput { bounds: (lo, hi), base_step_size: (hi - lo) / points * FINEST });
        let largest = marks.iter().map(|m| m.step_size).fold(0.0, f64::max);
        marks.into_iter().filter(|m| m.step_size == largest).map(|m| number(m, &(lo..=hi))).collect()
    }

    #[test]
    fn a_line_stops_at_missing_points() {
        let nan = f64::NAN;
        let pts = [[0.0, nan], [1.0, 1.0], [2.0, 1.0], [3.0, nan], [4.0, nan], [5.0, 1.0], [6.0, 2.0], [7.0, nan]];
        assert_eq!(parts(&pts).map(|p| p.len()).collect::<Vec<_>>(), [2, 2]);
        assert_eq!(gaps(&pts), [(0.0, 1.0), (2.0, 5.0), (6.0, 7.0)]);
        assert!(gaps(&[]).is_empty() && gaps(&pts[1..3]).is_empty());
    }

    #[test]
    fn chosen_marks_keep_their_places_and_names() {
        let ticks = fiduwave_pipeline::Ticks { at: vec![1.0, 10.0, 1000.0], names: vec!["low".into(), "high".into()] };
        let marks = chosen(&ticks, true)(GridInput { bounds: (-0.5, 2.0), base_step_size: 0.01 });
        assert_eq!(marks.iter().map(|m| m.value).collect::<Vec<_>>(), [0.0, 1.0]);
        let name = chosen_names(&ticks, true);
        assert_eq!(name(marks[0], &(-0.5..=2.0)), "low");
        assert_eq!(name(marks[1], &(-0.5..=2.0)), "high");
    }

    #[test]
    fn axes_have_round_labels() {
        assert_eq!(labels(0.0, 125.0, 800.0), ["0", "20", "40", "60", "80", "100", "120"]);
        assert_eq!(labels(0.0, 1.0, 400.0), ["0.0", "0.2", "0.4", "0.6", "0.8", "1.0"].map(|s| if s == "0.0" { "0" } else { s }));
        assert_eq!(labels(-0.3, 0.3, 500.0), ["-0.3", "-0.2", "-0.1", "0", "0.1", "0.2", "0.3"]);
        assert_eq!(labels(0.96, 1.52, 300.0), ["1.0", "1.2", "1.4"]);
        let n = labels(0.0, 1805.0, 700.0).len();
        assert!((5..=11).contains(&n), "{n}");
    }
}
