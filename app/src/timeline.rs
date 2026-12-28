//! The timeline (B1, B4): stacked lanes with their names and scales in a gutter on the left, the
//! quality strip, beats and events, and a strip with the whole recording underneath for moving.

use crate::cache::{self, Track};
use crate::help_ui::attach_plain;
use crate::theme::{self, Icon};
use crate::{App, views};
use egui::{Align2, Color32, CornerRadius, FontId, Rect, RichText, Sense, Stroke, pos2, vec2};
use egui_plot::{Line, Plot, PlotBounds, PlotPoint, PlotPoints, Points, Polygon};
use fiduwave_help::{fmt_duration, fmt_num, with_unit};
use fiduwave_pipeline::Value;
use fiduwave_signal_model::{Channel, QualityLabel, SignalType};
use std::cell::Cell;

/// A request to move the view.
#[derive(Clone, Copy, PartialEq, Debug)]
pub enum Go {
    /// The first seconds, as many as suit the kind of signal.
    Start,
    All,
    /// This many seconds around the middle of the view.
    Span(f64),
    /// Forward or back by a part of the view.
    Page(f64),
    /// Centre the view here.
    At(f64),
    Range(f64, f64),
}

/// The colour of everything the program found itself; marks that came with the file are yellow.
const FOUND: Color32 = Color32::from_rgb(255, 92, 92);

/// Room for the names on the left: as much as the longest needs, within these limits.
const GUTTER: std::ops::RangeInclusive<f32> = 104.0..=190.0;
const OVERVIEW: f32 = 24.0;

/// How many seconds show the shape of this kind of signal well.
fn natural_span(c: &Channel) -> f64 {
    match c.signal_type {
        SignalType::Audio | SignalType::LungSound => 4.0,
        SignalType::HeartSound => 5.0,
        SignalType::Eda | SignalType::Respiration | SignalType::Fnirs | SignalType::Bold | SignalType::RrIntervals => 120.0,
        SignalType::Unknown => (4000.0 / c.fs.max(1e-9)).max(1.0),
        _ => 10.0,
    }
}

struct Lane<'a> {
    name: String,
    track: &'a Track,
    color: Color32,
    height: f64,
    base: f64,
    before: bool,
    /// The values at the bottom and at the top; known once the visible time is.
    range: Cell<(f64, f64)>,
}

impl<'a> Lane<'a> {
    fn new(name: String, track: &'a Track, color: Color32, height: f64, before: bool) -> Lane<'a> {
        Lane { name, track, color, height, base: 0.0, before, range: Cell::new((track.lo, track.hi)) }
    }

    fn y(&self, v: f64) -> f64 {
        let (lo, hi) = self.range.get();
        let f = if hi > lo { (v - lo) / (hi - lo) } else { 0.5 };
        self.base + (0.08 + 0.84 * f.clamp(-0.08, 1.08)) * self.height
    }
}

/// The nearest step on the way back from `id` (itself included) whose result has a time axis of its
/// own, such as a generated signal.
fn origin_of(pipeline: &fiduwave_pipeline::Pipeline, id: &str) -> Option<String> {
    let mut at = id.to_string();
    while let Some(step) = pipeline.step(&at) {
        if step.enabled && fiduwave_pipeline::block(&step.block).is_some_and(|b| b.starts_anew()) {
            return Some(at);
        }
        at = step.input.clone();
    }
    None
}

/// Does a step on the way to `id` add noise for a test? The difference is then what was added.
fn adds_noise(pipeline: &fiduwave_pipeline::Pipeline, id: &str) -> bool {
    let mut at = id.to_string();
    while let Some(step) = pipeline.step(&at) {
        if step.enabled && step.block == "quality.noise_stress" {
            return true;
        }
        at = step.input.clone();
    }
    false
}

/// True when every step from the recording (or from `origin`) to `id` only cleans the signal: the
/// difference to the raw signal is then what was removed. An envelope or a heart rate is something
/// new instead.
fn only_cleans(pipeline: &fiduwave_pipeline::Pipeline, id: &str, origin: Option<&str>) -> bool {
    use fiduwave_pipeline::Category;
    const ALSO: [&str; 17] = [
        "smooth",
        "baseline.remove",
        "math.fill_gaps",
        "math.outliers",
        "math.moving",
        "math.smoothing_spline",
        "math.crop",
        "wavelet.denoise",
        "timefreq.wavelet_denoise",
        "timefreq.wavelet_baseline",
        "audio.denoise",
        "emg.remove_ecg",
        "decomp.ica_clean",
        "fnirs.motion_correct",
        "fnirs.short_channel",
        "fmri.preprocess",
        "plot.signal",
    ];
    const NOT: [&str; 6] =
        ["preprocess.rectify", "preprocess.units", "filter.design_more", "filter.analyze", "filter.order_estimate", "filter.allpass"];
    let mut at = id.to_string();
    while let Some(step) = pipeline.step(&at).filter(|s| Some(s.id.as_str()) != origin) {
        let Some(def) = fiduwave_pipeline::block(&step.block) else { return false };
        let cleans = ALSO.contains(&def.id)
            || (matches!(def.category, Category::Filter | Category::Preprocess | Category::Quality | Category::Plot) && !NOT.contains(&def.id))
            || def.id == "ecg.quality"
            || def.id == "ppg.quality";
        if step.enabled && !cleans {
            return false;
        }
        at = step.input.clone();
    }
    true
}

impl App {
    pub(crate) fn timeline_window(&mut self, ui: &mut egui::Ui) {
        let level = self.help_level;
        let dark = self.dark;
        let ready = self.recording.is_some();
        ui.horizontal(|ui| {
            ui.spacing_mut().item_spacing.x = 4.0;
            let r = ui.checkbox(&mut self.before_after, "Before and after");
            attach_plain(r, "control.before_after", level, &mut self.focus);
            ui.add_space(6.0);
            for (icon, label, go) in [(Icon::Back, "Earlier", Go::Page(-0.8)), (Icon::Forward, "Later", Go::Page(0.8))] {
                let r = theme::icon_button(ui, icon, label, ready);
                if attach_plain(r, "control.timeline_page", level, &mut self.focus).clicked() {
                    self.timeline_go = Some(go);
                }
            }
            for (label, seconds) in [("1 s", 1.0), ("10 s", 10.0), ("1 min", 60.0)] {
                let r = ui.add_enabled(ready, egui::Button::new(RichText::new(label).size(12.5)).frame_when_inactive(false));
                if attach_plain(r, "control.timeline_span", level, &mut self.focus).clicked() {
                    self.timeline_go = Some(Go::Span(seconds));
                }
            }
            let r = ui.add_enabled(ready, egui::Button::new(RichText::new("All").size(12.5)).frame_when_inactive(false));
            if attach_plain(r, "control.timeline", level, &mut self.focus).clicked() {
                self.timeline_go = Some(Go::All);
            }
            // the first lane says what is seen: the recording, or a signal that a step made
            let made = self.timeline_cache.as_ref().filter(|c| c.origin.is_some()).and_then(|c| c.tracks.first()).map(|t| &t.ch);
            if let Some(c) = made.or(self.current_channel()) {
                let rate = if c.is_intervals() { "every beat".to_string() } else { format!("{} Hz", fmt_num(c.fs)) };
                let text = format!("{}  |  {rate}  |  {}", c.name, fmt_duration(c.duration_s()));
                ui.add(egui::Label::new(RichText::new(text).small().weak()).truncate());
            }
        });
        if self.current_channel().is_none() {
            self.nothing_yet(ui, Icon::Waveform, "The recording over time, with everything the pipeline finds in it.", "control.timeline");
            return;
        }
        let Some(raw_ref) = self.current_channel() else { return };
        let key = format!("{}:{}:{:?}:{}", self.result_gen, self.channel, self.selected, self.before_after);
        if self.timeline_cache.as_ref().map(|c| c.key != key).unwrap_or(true) {
            // rebuild the stacked tracks once per run / selection / channel change
            let recorded = raw_ref.clone();
            let mut peaks: Vec<f64> = Vec::new();
            let mut found: Vec<cache::Found> = Vec::new();
            let mut quality: Option<(fiduwave_signal_model::QualityStrip, f64)> = None;
            let mut processed: Option<Channel> = None;
            // the step that made `processed`
            let mut made_by: Option<String> = None;
            let mut multi: Vec<Channel> = Vec::new();
            if let Some(res) = &self.result {
                match self.selected.as_deref() {
                    // the input itself: only the raw signal
                    Some(crate::node_editor::SOURCE) => {}
                    // the chosen step, or the nearest step before it that gives a signal
                    Some(chosen) => {
                        if let Some(out) = res.outputs.get(chosen) {
                            found = out
                                .events
                                .iter()
                                .map(|e| cache::Found { at: e.time_s, length: e.duration_s.unwrap_or(0.0), name: e.label.clone() })
                                .collect();
                            // two kinds of sounds are two kinds of marks: they replace the peaks of one kind
                            peaks = found.iter().filter(|f| f.length <= 0.0).map(|f| f.at).collect();
                        }
                        let mut at = chosen.to_string();
                        while let Some(step) = self.pipeline.step(&at) {
                            match res.outputs.get(&at).map(|out| (out, &out.value)) {
                                Some((out, Value::Signal(c))) if !views::is_event_average(out) => {
                                    (processed, made_by) = (Some(c.clone()), Some(at.clone()));
                                    break;
                                }
                                Some((_, Value::Multi(chs))) => {
                                    multi = chs.iter().take(24).cloned().collect();
                                    break;
                                }
                                Some((_, Value::Peaks { t_s, .. })) if peaks.is_empty() => peaks = t_s.clone(),
                                _ => {}
                            }
                            at = step.input.clone();
                        }
                    }
                    None => {
                        // nothing chosen: the last signal, but not one that was made from marks, such as a heart rate
                        let from_marks = |s: &fiduwave_pipeline::Step| {
                            fiduwave_pipeline::block(&s.block).is_some_and(|b| b.input == fiduwave_signal_model::DataKind::Peaks)
                        };
                        for step in self.pipeline.steps.iter().rev().filter(|s| !from_marks(s)) {
                            let signal = res.outputs.get(&step.id).filter(|o| !views::is_event_average(o)).and_then(|o| o.value.as_signal());
                            if let Some(c) = signal {
                                (processed, made_by) = (Some(c.clone()), Some(step.id.clone()));
                                break;
                            }
                        }
                    }
                }
            }
            // a signal that the pipeline made itself takes the place of the recording
            let shown = self.selected.as_deref().filter(|s| *s != crate::node_editor::SOURCE).map(|s| s.to_string()).or(made_by.clone());
            let origin = shown.and_then(|s| origin_of(&self.pipeline, &s)).filter(|_| processed.is_some() || !multi.is_empty());
            let made = origin.as_ref().and_then(|o| self.result.as_ref()?.outputs.get(o)?.value.as_signal().cloned());
            if origin.is_some() && made_by == origin {
                processed = None;
            }
            // a shape or several channels made by a step have no single signal to stand below
            let base_made = made.is_some();
            let raw = made.or_else(|| processed.clone().filter(|_| origin.is_some())).unwrap_or(recorded);
            // peaks from another branch, or from before the shown signal was made, were found in the first lane
            let peaks_elsewhere = peaks.is_empty();
            if let Some(res) = self.result.as_ref().filter(|_| origin.is_none()) {
                for out in res.outputs.values() {
                    if let Some(q) = &out.quality {
                        quality = Some((q.clone(), out.value.as_signal().map_or(raw.start_s, |c| c.start_s)));
                    }
                    if peaks.is_empty() {
                        if let Value::Peaks { t_s, .. } = &out.value {
                            peaks = t_s.clone();
                        }
                    }
                }
            }
            // several channels with a time axis of their own stand alone
            let alone = origin.is_some()
                && (!base_made || multi.first().is_some_and(|c| (c.duration_s() - raw.duration_s()).abs() > 1e-6 * raw.duration_s()));
            let mut tracks: Vec<cache::Track> = if alone { Vec::new() } else { vec![cache::Track::new(raw.name.clone(), raw.clone())] };
            let mut removed = None;
            // "after" and "removed" make sense when every step on the way only cleaned the signal
            let cleaned = made_by.as_deref().is_some_and(|id| only_cleans(&self.pipeline, id, origin.as_deref()));
            if let Some(p) = &processed {
                if self.before_after && cleaned && p.len() == raw.len() && (p.fs - raw.fs).abs() < 1e-9 {
                    let (name, sign) =
                        if made_by.as_deref().is_some_and(|id| adds_noise(&self.pipeline, id)) { ("added", -1.0) } else { ("removed", 1.0) };
                    let diff = Channel {
                        name: name.into(),
                        signal_type: p.signal_type,
                        unit: p.unit,
                        fs: p.fs,
                        start_s: p.start_s,
                        data: raw.data.iter().zip(&p.data).map(|(a, b)| sign * (a - b)).collect(),
                    };
                    removed = Some(cache::Track::new(name.into(), diff));
                }
                let own = if p.name == raw.name { made_by.clone().unwrap_or_default() } else { p.name.clone() };
                tracks.push(cache::Track::new(if cleaned { "after".into() } else { own }, p.clone()));
            }
            let is_multi = !multi.is_empty();
            let peaks_on_first = peaks_elsewhere && !cleaned;
            for c in multi {
                tracks.push(cache::Track::new(c.name.clone(), c));
            }
            self.timeline_cache =
                Some(cache::TimelineCache { key, tracks, removed, peaks, peaks_on_first, found, quality, multi: is_multi, cleaned, origin });
        }
        let cache = self.timeline_cache.as_ref().unwrap();
        let pal = theme::palette(dark);
        let raw_color = if dark { Color32::from_rgb(176, 182, 196) } else { Color32::from_rgb(96, 100, 110) };
        let removed_color = if dark { Color32::from_rgb(232, 160, 60) } else { Color32::from_rgb(190, 115, 20) };

        // lanes from top to bottom
        let raw = &cache.tracks[0];
        let mut lanes: Vec<Lane> = Vec::new();
        let n = cache.tracks.len();
        for (i, track) in cache.tracks.iter().enumerate() {
            let (name, color) = match i {
                0 if n == 1 => (track.name.clone(), raw_color),
                0 if !cache.multi && cache.cleaned => ("before".to_string(), raw_color),
                0 => (track.name.clone(), raw_color),
                _ if cache.multi => (track.name.clone(), views::viridis(0.3 + 0.65 * (i - 1) as f32 / (n as f32 - 1.0).max(1.0))),
                _ => (track.name.clone(), pal.accent),
            };
            lanes.push(Lane::new(name, track, color, 1.0, i == 1 && cache.cleaned && self.before_after));
        }
        if let (Some(removed), true) = (&cache.removed, self.before_after && !cache.multi) {
            if removed.hi > removed.lo {
                lanes.push(Lane::new(removed.name.clone(), removed, removed_color, 0.6, false));
            }
        }
        let strip = if cache.quality.is_some() { 0.16 * lanes.iter().map(|l| l.height).sum::<f64>().max(1.0) } else { 0.0 };
        let mut y = strip;
        for lane in lanes.iter_mut().rev() {
            lane.base = y;
            y += lane.height;
        }
        let top = y;

        // geometry: gutter | plot, overview underneath
        let area = ui.available_rect_before_wrap();
        let with_overview = area.height() > 130.0;
        let bottom = if with_overview { area.max.y - OVERVIEW - 4.0 } else { area.max.y };
        let bold = FontId::new(12.5, egui::FontFamily::Name(theme::SEMIBOLD.into()));
        let widest = lanes.iter().map(|l| ui.painter().layout_no_wrap(l.name.clone(), bold.clone(), pal.text).size().x).fold(0.0, f32::max);
        let gutter = (widest + 18.0).clamp(*GUTTER.start(), GUTTER.end().min(0.3 * area.width()).max(*GUTTER.start()));
        let plot_rect = Rect::from_min_max(pos2(area.min.x + gutter, area.min.y), pos2(area.max.x, bottom.max(area.min.y + 60.0)));
        let (start, end) = (raw.ch.start_s, raw.ch.start_s + raw.ch.duration_s().max(1e-6));
        let natural = natural_span(&raw.ch);
        // every time axis keeps its own view: the recording, and each signal that a step made
        let axis = cache.origin.clone().unwrap_or_default();
        if axis != self.timeline_axis {
            self.timeline_axis = axis;
            let before = self.timeline_views.get(&self.timeline_axis).filter(|v| v.0 >= start - 1e-9 && v.1 <= end + 1e-9);
            self.timeline_go = Some(before.map(|v| Go::Range(v.0, v.1)).unwrap_or(Go::Start));
        }
        let go = self.timeline_go;
        let recording_events = self.recording.as_ref().filter(|_| cache.origin.is_none()).map(|r| r.events.as_slice()).unwrap_or(&[]);
        let plot = Plot::new("timeline")
            .id(egui::Id::unique("timeline-plot"))
            .height(plot_rect.height())
            .allow_zoom([true, false])
            .allow_drag([true, false])
            .allow_scroll([true, false])
            .allow_double_click_reset(false)
            .auto_bounds([false, false])
            .show_x(false)
            .show_y(false)
            .show_axes([true, false])
            .show_grid([true, false])
            .show_background(false)
            .x_grid_spacer(crate::plots::clock(60.0, 48.0))
            .x_axis_formatter(crate::plots::clock_time)
            .set_margin_fraction(vec2(0.0, 0.0));
        ui.painter().rect_filled(plot_rect, CornerRadius::same(4), pal.bg_input);
        let mut inner = ui.new_child(egui::UiBuilder::new().max_rect(plot_rect));
        // grid and axis numbers take the text colour: a quiet one keeps the signal in front
        inner.visuals_mut().override_text_color = Some(pal.text_muted);
        let shown = plot.show(&mut inner, |plot_ui| {
            let b = plot_ui.plot_bounds();
            let (mut x0, mut x1) = (b.min()[0], b.max()[0]);
            let total = end - start;
            let around = |c: f64, w: f64| {
                let w = w.min(total);
                let a = (c - w / 2.0).clamp(start, (end - w).max(start));
                (a, a + w)
            };
            match go {
                Some(Go::Start) => (x0, x1) = if total < 1.6 * natural { (start, end) } else { (start, start + natural) },
                Some(Go::All) => (x0, x1) = (start, end),
                Some(Go::Span(w)) => (x0, x1) = around((x0 + x1) / 2.0, w),
                Some(Go::Page(f)) => (x0, x1) = around((x0 + x1) / 2.0 + f * (x1 - x0), x1 - x0),
                Some(Go::At(t)) => (x0, x1) = around(t, x1 - x0),
                Some(Go::Range(a, b)) => (x0, x1) = around((a + b) / 2.0, b - a),
                None => {}
            }
            // the wheel zooms around the pointer, down to a few samples
            let turn = if plot_ui.response().contains_pointer() { plot_ui.ctx().input(|i| i.smooth_scroll_delta.y) } else { 0.0 };
            if let (true, Some(at)) = (turn != 0.0 && x1 > x0, plot_ui.pointer_coordinate()) {
                let least = 8.0 / raw.ch.fs.max(1e-9);
                let keep = (1.0 / crate::plots::closer(turn) as f64).max((least / (x1 - x0)).min(1.0));
                (x0, x1) = (at.x - (at.x - x0) * keep, at.x + (x1 - at.x) * keep);
            }
            if !(x1 > x0) {
                (x0, x1) = (start, end);
            }
            // the view cannot leave the recording
            let w = (x1 - x0).min(total);
            if x0 < start || x1 > end {
                x0 = x0.clamp(start, (end - w).max(start));
                x1 = x0 + w;
            }
            plot_ui.set_plot_bounds(PlotBounds::from_min_max([x0, 0.0], [x1, top]));
            for lane in &lanes {
                lane.range.set(lane.track.range_for(x0, x1, self.timeline_scales.get(&lane.name).copied()));
            }
            let columns = 1800.0;
            // stretches without data, per lane
            let mut missing: Vec<(usize, f64, f64)> = Vec::new();
            for (i, lane) in lanes.iter().enumerate() {
                if lane.before {
                    let pts = raw.pyramid.decimate(&raw.ch, x0, x1, columns, |v| lane.y(v));
                    for part in crate::plots::parts(&pts) {
                        plot_ui.line(
                            Line::new("before", PlotPoints::from(part.to_vec())).color(Color32::from_rgba_unmultiplied(236, 98, 98, 110)).width(1.0),
                        );
                    }
                }
                let pts = lane.track.pyramid.decimate(&lane.track.ch, x0, x1, columns, |v| lane.y(v));
                missing.extend(crate::plots::gaps(&pts).into_iter().map(|(a, b)| (i, a, b)));
                for part in crate::plots::parts(&pts) {
                    plot_ui.line(Line::new(lane.name.clone(), PlotPoints::from(part.to_vec())).color(lane.color).width(1.2));
                }
            }
            if !cache.peaks.is_empty() {
                // beats sit on the lane in which they were found, never on the "removed" lane
                let mut signals = lanes.iter().filter(|l| !["removed", "added"].contains(&l.name.as_str()));
                if let Some(lane) = if cache.peaks_on_first { signals.next() } else { signals.next_back() } {
                    let ch = &lane.track.ch;
                    let pts: Vec<[f64; 2]> = cache
                        .peaks
                        .iter()
                        .filter(|t| **t >= x0 && **t <= x1)
                        .map(|t| [*t, lane.y(ch.data[ch.index_of(*t)])])
                        .filter(|p| p[1].is_finite())
                        .collect();
                    if pts.len() < 400 {
                        plot_ui.points(Points::new("beats", PlotPoints::from(pts)).radius(3.2).color(FOUND));
                    }
                }
            }
            if let Some((q, first)) = &cache.quality {
                for (i, l) in q.labels.iter().enumerate() {
                    let a = first + i as f64 * q.window_s;
                    let b = a + q.window_s;
                    if b < x0 || a > x1 {
                        continue;
                    }
                    let color = match l {
                        QualityLabel::Good => Color32::from_rgb(70, 170, 90),
                        QualityLabel::Fair => Color32::from_rgb(230, 200, 60),
                        QualityLabel::Poor => Color32::from_rgb(210, 70, 60),
                        QualityLabel::Missing => Color32::from_rgb(120, 120, 120),
                    };
                    let (y0, y1) = (0.25 * strip, 0.75 * strip);
                    plot_ui.polygon(
                        Polygon::new(format!("q{i}"), PlotPoints::from(vec![[a, y0], [b, y0], [b, y1], [a, y1]]))
                            .fill_color(color)
                            .stroke(Stroke::NONE),
                    );
                }
            }
            (x0, x1, missing)
        });
        let real_size = shown.response.rect.height() > 60.0 && shown.response.rect.width() > 120.0;
        let (x0, x1, missing) = shown.inner;
        self.timeline_views.insert(self.timeline_axis.clone(), (x0, x1));
        self.timeline_scales = lanes.iter().map(|l| (l.name.clone(), l.range.get())).collect();
        let transform = shown.transform;
        let screen_y = |y: f64| transform.position_from_point(&PlotPoint::new(x0, y)).y;
        let screen_x = |x: f64| transform.position_from_point(&PlotPoint::new(x, 0.0)).x;
        let painter = ui.painter().with_clip_rect(area);

        // a stretch without data is shaded, and named when there is room
        for (i, a, b) in missing {
            let lane = &lanes[i];
            let r = Rect::from_x_y_ranges(
                screen_x(a)..=screen_x(b).max(screen_x(a) + 1.0),
                screen_y(lane.base + lane.height) + 1.0..=screen_y(lane.base) - 1.0,
            );
            painter.rect_filled(r, CornerRadius::ZERO, pal.warning.gamma_multiply(0.16));
            if r.width() > 52.0 && r.height() > 16.0 {
                // a pause has no pitch: nothing is missing there
                let word = if i == 0 || cache.cleaned { "missing" } else { "no value" };
                painter.text(r.center(), Align2::CENTER_CENTER, word, FontId::proportional(11.0), pal.warning);
            }
        }

        // gutter: names, units and the range of every lane; of many flat lanes only as many names as fit
        let mut free_from = f32::NEG_INFINITY;
        for lane in &lanes {
            let (y0, y1) = (screen_y(lane.base + lane.height), screen_y(lane.base));
            let gutter = Rect::from_min_max(pos2(area.min.x, y0), pos2(plot_rect.min.x - 6.0, y1));
            painter.rect_filled(
                Rect::from_min_size(gutter.min + vec2(0.0, 3.0), vec2(3.0, (gutter.height() - 6.0).max(2.0))),
                CornerRadius::same(2),
                lane.color,
            );
            let tall = gutter.height();
            let galley = fitting(&painter, &lane.name, bold.clone(), pal.text, gutter.width() - 10.0);
            let unit = lane.track.ch.unit.symbol();
            if tall > 44.0 {
                painter.galley(gutter.left_center() + vec2(9.0, -15.0), galley, pal.text);
                painter.text(gutter.left_center() + vec2(9.0, 9.0), Align2::LEFT_CENTER, unit, FontId::proportional(11.0), pal.text_muted);
                let (lo, hi) = lane.range.get();
                for v in [hi, lo] {
                    // next to a range of 0 to 2.4 the smallest value 0.0000003 is a zero
                    let shown = if v.abs() < 1e-3 * (hi - lo) { 0.0 } else { v };
                    painter.text(
                        pos2(gutter.max.x, screen_y(lane.y(v))),
                        Align2::RIGHT_CENTER,
                        short(shown),
                        FontId::proportional(10.0),
                        pal.text_muted,
                    );
                }
                free_from = gutter.max.y;
            } else if gutter.center().y - 8.0 >= free_from {
                painter.galley(gutter.left_center() + vec2(9.0, -8.0), galley, pal.text);
                free_from = gutter.center().y + 5.0;
            }
            if lane.base > strip {
                painter.hline(plot_rect.x_range(), y1, Stroke::new(1.0, pal.border));
            }
        }
        if strip > 0.0 {
            painter.text(pos2(area.min.x + 9.0, screen_y(strip * 0.5)), Align2::LEFT_CENTER, "quality", FontId::proportional(11.0), pal.text_weak);
        }

        // what the chosen step found: stretches of time are shaded, and names stand at the bottom when
        // they tell more than the marks do
        let inside: Vec<_> = cache.found.iter().filter(|f| f.at + f.length >= x0 && f.at <= x1).take(400).collect();
        let named = inside.iter().any(|f| f.length > 0.0) || inside.windows(2).any(|w| w[0].name != w[1].name);
        let floor = screen_y(strip);
        for (i, f) in inside.iter().enumerate() {
            let a = screen_x(f.at.max(x0));
            let b = screen_x((f.at + f.length).min(x1)).max(a + 1.5);
            if f.length > 0.0 {
                painter.rect_filled(Rect::from_x_y_ranges(a..=b, plot_rect.min.y..=floor), CornerRadius::ZERO, FOUND.gamma_multiply(0.14));
                painter.vline(a, plot_rect.min.y..=floor, Stroke::new(1.0, FOUND.gamma_multiply(0.55)));
            }
            if named && f.at >= x0 {
                let next = inside.get(i + 1).map_or(plot_rect.max.x, |n| screen_x(n.at));
                let write = |text: &str| painter.layout_no_wrap(text.to_string(), FontId::proportional(10.0), FOUND);
                let first_word = f.name.split([' ', ':']).next().unwrap_or("");
                if let Some(galley) = [f.name.as_str(), first_word].into_iter().map(write).find(|g| g.size().x + 8.0 < next - a) {
                    let r = Rect::from_min_size(pos2(a + 1.0, floor - galley.size().y - 2.0), galley.size() + vec2(6.0, 2.0));
                    painter.rect_filled(r, CornerRadius::same(2), pal.bg_input.gamma_multiply(0.86));
                    painter.galley(r.min + vec2(3.0, 1.0), galley, FOUND);
                }
            }
        }

        // events of the file: ticks at the top, names in one of two rows where there is room for them
        let visible: Vec<_> = recording_events.iter().filter(|e| e.time_s >= x0 && e.time_s <= x1).take(400).collect();
        let mut taken = [f32::NEG_INFINITY; 2];
        let mut names = Vec::new();
        let mut hidden = 0;
        for e in &visible {
            let x = screen_x(e.time_s);
            painter.vline(x, plot_rect.min.y..=plot_rect.min.y + 6.0, Stroke::new(1.0, pal.warning));
            if visible.len() > 60 || e.label.is_empty() {
                continue;
            }
            let galley = painter.layout_no_wrap(e.label.clone(), FontId::proportional(10.0), pal.warning);
            match taken.iter().position(|end| x + 1.0 > *end) {
                Some(row) => {
                    taken[row] = x + galley.size().x + 8.0;
                    names.push((pos2(x + 1.0, plot_rect.min.y + 1.0 + 12.0 * row as f32), row, galley));
                }
                None => hidden += 1,
            }
        }
        // a few of many names would look like a choice: then the marks alone must do
        let crowded = visible.len() > 14 && (hidden > 0 || names.iter().any(|(_, row, _)| *row > 0));
        for (at, _, galley) in names.into_iter().filter(|_| !crowded) {
            let r = Rect::from_min_size(at, galley.size() + vec2(4.0, 0.0));
            painter.rect_filled(r, CornerRadius::same(2), pal.bg_input.gamma_multiply(0.72));
            painter.galley(r.min + vec2(2.0, 0.0), galley, pal.warning);
        }

        // the value under the pointer
        if let Some(p) = shown.response.hover_pos() {
            let at = transform.value_from_position(p);
            if let Some(lane) = lanes.iter().find(|l| at.y >= l.base && at.y < l.base + l.height) {
                let ch = &lane.track.ch;
                if at.x >= ch.start_s && at.x <= ch.start_s + ch.duration_s() {
                    let v = ch.data[ch.index_of(at.x)];
                    painter.vline(p.x, plot_rect.min.y..=screen_y(0.0), Stroke::new(1.0, pal.text_muted.gamma_multiply(0.6)));
                    painter.circle_filled(pos2(p.x, screen_y(lane.y(v))), 3.0, pal.text);
                    let (t, s) = (at.x as i64, at.x.rem_euclid(60.0));
                    let time = if at.x < 3600.0 { format!("{:.3} s", at.x) } else { format!("{}:{:02}:{s:04.1} h", t / 3600, t / 60 % 60) };
                    let text = format!("{time}   {}", with_unit(fmt_num(v), ch.unit.symbol()));
                    let g = painter.layout_no_wrap(text, FontId::proportional(11.5), pal.text);
                    let mut r = Rect::from_min_size(pos2(p.x + 10.0, p.y - 26.0), g.size() + vec2(12.0, 6.0));
                    if r.max.x > plot_rect.max.x {
                        r = r.translate(vec2(-r.width() - 20.0, 0.0));
                    }
                    painter.rect_filled(r, CornerRadius::same(4), pal.bg_panel.gamma_multiply(0.94));
                    painter.rect_stroke(r, CornerRadius::same(4), Stroke::new(1.0, pal.border_strong), egui::StrokeKind::Inside);
                    painter.galley(r.min + vec2(6.0, 3.0), g, pal.text);
                }
            }
        }

        // the whole recording, with the visible part marked
        let mut next = None;
        if with_overview {
            let r = Rect::from_min_max(pos2(plot_rect.min.x, area.max.y - OVERVIEW), pos2(plot_rect.max.x, area.max.y));
            painter.rect_filled(r, CornerRadius::same(4), pal.bg_input);
            let pts = raw.pyramid.decimate(&raw.ch, start, end, r.width() as f64, |v| {
                let span = raw.hi - raw.lo;
                if span > 0.0 { ((v - raw.lo) / span).clamp(0.0, 1.0) } else { 0.5 }
            });
            let place = |t: f64| r.min.x + ((t - start) / (end - start)) as f32 * r.width();
            for part in crate::plots::parts(&pts) {
                let line: Vec<_> = part.iter().map(|p| pos2(place(p[0]), r.max.y - 3.0 - p[1] as f32 * (r.height() - 6.0))).collect();
                painter.add(egui::Shape::line(line, Stroke::new(1.0, pal.text_muted.gamma_multiply(0.8))));
            }
            for (a, b) in crate::plots::gaps(&pts) {
                painter.rect_filled(
                    Rect::from_x_y_ranges(place(a)..=place(b).max(place(a) + 1.0), r.y_range()),
                    CornerRadius::ZERO,
                    pal.warning.gamma_multiply(0.25),
                );
            }
            let mut window = Rect::from_x_y_ranges(place(x0)..=place(x1), r.y_range());
            if window.width() < 3.0 {
                window = Rect::from_center_size(window.center(), vec2(3.0, r.height()));
            }
            painter.rect_filled(window, CornerRadius::same(3), pal.accent.gamma_multiply(0.22));
            painter.rect_stroke(window, CornerRadius::same(3), Stroke::new(1.2, pal.accent), egui::StrokeKind::Inside);
            painter.text(pos2(area.min.x + 9.0, r.center().y), Align2::LEFT_CENTER, "whole recording", FontId::proportional(10.5), pal.text_muted);
            let hit = ui.interact(r, ui.scope_id().with("overview"), Sense::click_and_drag());
            hit.widget_info(|| egui::WidgetInfo::labeled(egui::Role::Slider, true, "Whole recording"));
            crate::tour::mark(ui.ctx(), || "overview".into(), r);
            if hit.clicked() || hit.dragged() {
                if let Some(p) = hit.interact_pointer_pos() {
                    next = Some(Go::At(start + ((p.x - r.min.x) / r.width()) as f64 * (end - start)));
                }
            }
            attach_plain(hit, "control.timeline_overview", level, &mut self.focus);
        }
        crate::tour::mark(ui.ctx(), || "timeline".into(), plot_rect);
        for lane in &lanes {
            let r = Rect::from_x_y_ranges(area.min.x..=plot_rect.max.x, screen_y(lane.base + lane.height)..=screen_y(lane.base));
            crate::tour::mark(ui.ctx(), || format!("lane:{}", lane.name), r);
        }
        if shown.response.double_clicked() {
            next = Some(Go::All);
        }
        if shown.response.contains_pointer() && !ui.ctx().egui_wants_keyboard_input() {
            use egui::Key;
            let width = x1 - x0;
            let keys = [
                (Key::ArrowLeft, Go::Page(-0.2)),
                (Key::ArrowRight, Go::Page(0.2)),
                (Key::PageUp, Go::Page(-0.9)),
                (Key::PageDown, Go::Page(0.9)),
                (Key::Home, Go::At(start)),
                (Key::End, Go::At(end)),
                (Key::Plus, Go::Span(width / 1.5)),
                (Key::Equals, Go::Span(width / 1.5)),
                (Key::Minus, Go::Span(width * 1.5)),
            ];
            let pressed =
                |i: &egui::InputState, key: Key| i.key_pressed(key) && (i.modifiers.is_none() || (key == Key::Plus && !i.modifiers.command));
            next = ui.input(|i| keys.iter().find(|(key, _)| pressed(i, *key)).map(|(_, go)| *go)).or(next);
        }
        if next.is_some() {
            ui.ctx().request_repaint();
        }
        // keep the request until the plot has a real size (a freshly docked tab starts at zero height)
        self.timeline_go = if next.is_some() {
            next
        } else if real_size {
            None
        } else {
            go
        };
        attach_plain(shown.response, "control.timeline", level, &mut self.focus);
        ui.allocate_rect(area, Sense::hover());
    }
}

/// A name that fits. What is too long loses its middle, because names often differ at the end.
pub(crate) fn fitting(painter: &egui::Painter, name: &str, font: FontId, color: Color32, width: f32) -> std::sync::Arc<egui::Galley> {
    let whole = painter.layout_no_wrap(name.to_string(), font.clone(), color);
    if whole.size().x <= width {
        return whole;
    }
    let all: Vec<char> = name.chars().collect();
    let mut keep = (all.len() as f32 * width / whole.size().x) as usize;
    loop {
        let head = keep.div_ceil(2);
        let text: String = all[..head].iter().chain(&['…']).chain(&all[all.len() - (keep - head)..]).collect();
        let galley = painter.layout_no_wrap(text, font.clone(), color);
        if galley.size().x <= width || keep <= 3 {
            return galley;
        }
        keep -= 1;
    }
}

/// A number short enough for the gutter.
fn short(v: f64) -> String {
    if v == 0.0 {
        return "0".into();
    }
    match v.abs() {
        a if a >= 1.0e5 || a < 1.0e-3 => format!("{v:.1e}"),
        a if a >= 100.0 => format!("{v:.0}"),
        a if a >= 1.0 => format!("{v:.2}"),
        _ => format!("{v:.3}"),
    }
}
