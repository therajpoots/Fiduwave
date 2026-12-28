//! Simulink/Blender-style node editor for pipelines (B2, B3).
//!
//! Every node has exactly one input port (left) and one output port (right); the recording
//! channel is the source node. Nodes can be dragged, wired by dragging from an output port to an
//! input port, toggled, selected and removed. The editor only *proposes* actions; the app applies
//! them to the pipeline (with undo) so the graph and the timeline always show the same pipeline.

use crate::theme::{self, Icon};
use egui::{Align2, Color32, CornerRadius, FontFamily, FontId, Key, Modifiers, Pos2, Rect, RichText, Sense, Stroke, StrokeKind, Vec2, pos2, vec2};
use fiduwave_help::HelpRegistry;
use fiduwave_pipeline::{BlockDef, Category, Pipeline, StepStatus, block, registry};
use std::collections::HashMap;

pub const SOURCE: &str = "input";
const NODE_W: f32 = 200.0;
const NODE_H: f32 = 60.0;
const PORT_R: f32 = 5.5;
pub const COL_GAP: f32 = 226.0;
pub const ROW_GAP: f32 = 80.0;

#[derive(Debug, Clone)]
pub enum GraphAction {
    Select(Option<String>),
    /// Open the full options dialog of a node (double-click).
    Open(String),
    Connect {
        from: String,
        to: String,
    },
    Toggle(String),
    /// A copy with the same input and settings.
    Duplicate(String),
    Remove(String),
    /// `at` is `None` when the user did not choose a place.
    Add {
        block: String,
        at: Option<Pos2>,
        join: Join,
    },
    Run,
}

/// How a new node is connected.
#[derive(Debug, Clone, PartialEq)]
pub enum Join {
    /// Behind this step or the last one: in between when the next steps can use what it gives.
    Behind(Option<String>),
    /// It takes what this step gives, and nothing else changes.
    Beside(String),
    /// On the wire from the first step to the second.
    Wire(String, String),
}

/// The small window over the canvas in which a node is added by typing its name.
struct QuickAdd {
    /// Where the node goes, in graph space.
    at: Pos2,
    on_screen: Pos2,
    /// Frames in which the text field still asks for the keyboard: the click that opened the window
    /// takes it away once more.
    fresh: u8,
}

/// What is typed to find a block, and the line that Enter takes.
#[derive(Default)]
struct Finder {
    text: String,
    line: usize,
}

#[derive(Default)]
pub struct NodeGraphState {
    /// Graph-space position (top-left) of every node, including the source node.
    pub positions: HashMap<String, Pos2>,
    pub pan: Vec2,
    pub zoom: f32,
    /// Node whose output port is being dragged into a new wire.
    pub wire_from: Option<String>,
    pub needs_layout: bool,
    /// Zoom and pan so that the whole graph is visible on the next frame.
    pub fit: bool,
    /// True until the user pans or zooms: the graph then follows the size of its pane.
    follow: bool,
    /// True until the user moves a node: new nodes then bring the whole graph back in order.
    pub tidy: bool,
    canvas: Vec2,
    quick: Option<QuickAdd>,
    finder: Finder,
    /// Where the menu of the canvas was opened, in graph space.
    menu_at: Pos2,
}

impl NodeGraphState {
    pub fn new() -> Self {
        NodeGraphState {
            positions: HashMap::new(),
            pan: vec2(40.0, 40.0),
            zoom: 1.0,
            wire_from: None,
            needs_layout: true,
            fit: true,
            follow: true,
            tidy: true,
            canvas: Vec2::ZERO,
            quick: None,
            finder: Finder::default(),
            menu_at: Pos2::ZERO,
        }
    }

    fn fit_to(&mut self, canvas: Rect) {
        // a pane that has not been laid out yet (first frame of a docked tab) has no real size;
        // wait for one before fitting
        if self.positions.is_empty() || canvas.width() < 120.0 || canvas.height() < 80.0 {
            return;
        }
        let mut min = pos2(f32::INFINITY, f32::INFINITY);
        let mut max = pos2(f32::NEG_INFINITY, f32::NEG_INFINITY);
        for p in self.positions.values() {
            min = min.min(*p);
            max = max.max(*p + vec2(NODE_W, NODE_H));
        }
        let bbox = Rect::from_min_max(min, max);
        let avail = canvas.size() - vec2(48.0, 58.0);
        // never smaller than readable: a large graph starts at its input and is panned from there
        let zoom = (avail.x / bbox.width().max(1.0)).min(avail.y / bbox.height().max(1.0)).clamp(0.42, 1.1);
        self.zoom = zoom;
        let size = bbox.size() * zoom;
        let center = canvas.center() - canvas.min - vec2(0.0, 8.0);
        let origin = vec2(
            if size.x > avail.x + 1.0 { 24.0 } else { center.x - size.x / 2.0 },
            if size.y > avail.y + 1.0 { 16.0 } else { center.y - size.y / 2.0 },
        );
        self.pan = origin - bbox.min.to_vec2() * zoom;
        self.fit = false;
        self.follow = true;
    }

    /// Column-by-depth layout for nodes that have no position yet (or for everything when requested).
    pub fn auto_layout(&mut self, pipeline: &Pipeline, force: bool) {
        if force {
            self.positions.clear();
            self.tidy = true;
        }
        let mut depth: HashMap<String, usize> = HashMap::new();
        depth.insert(SOURCE.into(), 0);
        for s in &pipeline.steps {
            let d = s.sources().filter_map(|from| depth.get(from)).max().copied().unwrap_or(0) + 1;
            depth.insert(s.id.clone(), d);
        }
        // nodes of one depth form a column; more than MAX_ROWS of them wrap into extra
        // sub-columns, and later depths start to the right of every sub-column
        const MAX_ROWS: usize = 4;
        let mut count_at_depth: HashMap<usize, usize> = HashMap::new();
        *count_at_depth.entry(0).or_insert(0) += 1;
        for s in &pipeline.steps {
            *count_at_depth.entry(depth[&s.id]).or_insert(0) += 1;
        }
        let max_depth = count_at_depth.keys().copied().max().unwrap_or(0);
        let mut x_of_depth = vec![0.0f32; max_depth + 2];
        for d in 0..=max_depth {
            let sub_columns = count_at_depth.get(&d).copied().unwrap_or(1).div_ceil(MAX_ROWS).max(1);
            x_of_depth[d + 1] = x_of_depth[d] + sub_columns as f32 * COL_GAP;
        }
        let mut rows: HashMap<usize, usize> = HashMap::new();
        self.positions.entry(SOURCE.into()).or_insert(pos2(0.0, 0.0));
        *rows.entry(0).or_insert(0) += 1;
        for s in &pipeline.steps {
            let d = depth[&s.id];
            let row = rows.entry(d).or_insert(0);
            if !self.positions.contains_key(&s.id) {
                let (sub, r) = (*row / MAX_ROWS, *row % MAX_ROWS);
                self.positions.insert(s.id.clone(), pos2(x_of_depth[d] + sub as f32 * COL_GAP, r as f32 * ROW_GAP));
            }
            *row += 1;
        }
        self.needs_layout = false;
        self.fit = true;
    }

    /// The place nearest below `at` where a node covers no other.
    pub fn free_place(&self, at: Pos2) -> Pos2 {
        let mut p = at;
        let covers = |p: Pos2| self.positions.values().any(|q| (q.x - p.x).abs() < NODE_W + 8.0 && (q.y - p.y).abs() < NODE_H + 8.0);
        for _ in 0..200 {
            if !covers(p) {
                break;
            }
            p.y += ROW_GAP / 2.0;
        }
        p
    }

    /// The step from which a node at this place would naturally take its input: the nearest one to its
    /// left that gives what the block needs.
    fn source_for(&self, pipeline: &Pipeline, block: &str, at: Pos2) -> String {
        let port = at + vec2(0.0, NODE_H / 2.0);
        let distance = |p: &Pos2| {
            let gives = *p + vec2(NODE_W, NODE_H / 2.0);
            // a wire that has to run back counts four times
            let dx = port.x - gives.x;
            (if dx >= 0.0 { dx } else { -4.0 * dx }).hypot(1.6 * (port.y - gives.y))
        };
        self.positions
            .iter()
            .filter(|(id, _)| (*id == SOURCE || pipeline.step(id).is_some()) && pipeline.accepts(block, id))
            .min_by(|a, b| distance(a.1).total_cmp(&distance(b.1)).then(a.0.cmp(b.0)))
            .map_or_else(|| SOURCE.to_string(), |(id, _)| id.clone())
    }

    /// The wire under a point of the screen on which `block` can stand.
    fn wire_at(&self, origin: Pos2, pipeline: &Pipeline, block: &str, point: Pos2) -> Option<(String, String)> {
        const REACH: f32 = 14.0;
        let distance = |s: &fiduwave_pipeline::Step| {
            let from = self.to_screen(origin, *self.positions.get(&s.input)? + vec2(NODE_W, NODE_H / 2.0));
            let to = self.to_screen(origin, *self.positions.get(&s.id)? + vec2(0.0, NODE_H / 2.0));
            let line = wire_line(from, to);
            line.windows(2).map(|w| distance_to(w[0], w[1], point)).min_by(f32::total_cmp)
        };
        let near = pipeline
            .steps
            .iter()
            .filter(|s| pipeline.fits_between(block, &s.input, &s.id))
            .filter_map(|s| distance(s).filter(|d| *d < REACH).map(|d| (d, s)));
        near.min_by(|a, b| a.0.total_cmp(&b.0)).map(|(_, s)| (s.input.clone(), s.id.clone()))
    }

    /// How a node dropped at a point is connected: on a wire below it, else beside the nearest step.
    fn join_at(&self, origin: Pos2, pipeline: &Pipeline, block: &str, point: Pos2, at: Pos2) -> Join {
        match self.wire_at(origin, pipeline, block, point) {
            Some((from, to)) => Join::Wire(from, to),
            None => Join::Beside(self.source_for(pipeline, block, at)),
        }
    }

    /// Put a node that came onto a wire between its neighbours; what stands behind moves to the right.
    pub fn make_room(&mut self, pipeline: &Pipeline, id: &str, from: &str, to: &str) {
        let place = self.positions.get(from).copied().unwrap_or(pos2(0.0, 0.0)) + vec2(COL_GAP, 0.0);
        let missing = place.x + COL_GAP - self.positions.get(to).map_or(f32::INFINITY, |p| p.x);
        if missing > 0.0 {
            for (other, p) in &mut self.positions {
                if other == to || pipeline.depends_on(other, to) {
                    p.x += missing;
                }
            }
        }
        self.positions.insert(id.to_string(), self.free_place(place));
        self.fit |= self.follow;
    }

    fn to_screen(&self, origin: Pos2, p: Pos2) -> Pos2 {
        origin + (p.to_vec2() * self.zoom) + self.pan
    }

    fn to_graph(&self, origin: Pos2, p: Pos2) -> Pos2 {
        pos2((p.x - origin.x - self.pan.x) / self.zoom, (p.y - origin.y - self.pan.y) / self.zoom)
    }
}

#[derive(Default)]
pub struct NodeInfo {
    pub status: Option<StepStatus>,
    pub n_findings: usize,
    /// What the step would need, when it cannot use what comes in.
    pub needs: Option<&'static str>,
}

pub fn category_color(cat: Option<Category>) -> Color32 {
    match cat {
        Some(Category::Filter) => Color32::from_rgb(70, 130, 210),
        Some(Category::Preprocess) => Color32::from_rgb(90, 160, 160),
        Some(Category::Spectrum) => Color32::from_rgb(150, 90, 190),
        Some(Category::Ecg) => Color32::from_rgb(210, 80, 80),
        Some(Category::Hrv) => Color32::from_rgb(230, 140, 50),
        Some(Category::Ppg) => Color32::from_rgb(200, 100, 160),
        Some(Category::Emg) => Color32::from_rgb(120, 170, 70),
        Some(Category::General) => Color32::from_rgb(130, 130, 140),
        Some(Category::Transform) => Color32::from_rgb(100, 110, 220),
        Some(Category::TimeFrequency) => Color32::from_rgb(170, 100, 220),
        Some(Category::Decomposition) => Color32::from_rgb(60, 160, 200),
        Some(Category::Math) => Color32::from_rgb(110, 150, 190),
        Some(Category::Generator) => Color32::from_rgb(90, 180, 110),
        Some(Category::Statistics) => Color32::from_rgb(190, 150, 70),
        Some(Category::Coupling) => Color32::from_rgb(200, 120, 90),
        Some(Category::Quality) => Color32::from_rgb(160, 160, 80),
        Some(Category::Eeg) => Color32::from_rgb(120, 110, 200),
        Some(Category::Eda) => Color32::from_rgb(80, 170, 140),
        Some(Category::Respiration) => Color32::from_rgb(90, 190, 190),
        Some(Category::Audio) => Color32::from_rgb(220, 160, 60),
        Some(Category::LungSound) => Color32::from_rgb(120, 190, 160),
        Some(Category::HeartSound) => Color32::from_rgb(220, 110, 120),
        Some(Category::Fnirs) => Color32::from_rgb(200, 90, 150),
        Some(Category::Fmri) => Color32::from_rgb(90, 130, 170),
        Some(Category::Neurons) => Color32::from_rgb(165, 125, 235),
        Some(Category::Eyes) => Color32::from_rgb(95, 165, 235),
        Some(Category::Movement) => Color32::from_rgb(160, 185, 70),
        Some(Category::Circulation) => Color32::from_rgb(225, 95, 105),
        Some(Category::Sleep) => Color32::from_rgb(105, 125, 215),
        Some(Category::Metabolism) => Color32::from_rgb(215, 155, 85),
        Some(Category::Plot) => Color32::from_rgb(230, 120, 200),
        Some(Category::Measure) => Color32::from_rgb(120, 200, 120),
        Some(Category::Wavelet) => Color32::from_rgb(150, 120, 230),
        Some(Category::Control) => Color32::from_rgb(90, 170, 210),
        Some(Category::Image) => Color32::from_rgb(210, 170, 90),
        Some(Category::Script) => Color32::from_rgb(235, 150, 60),
        None => Color32::from_rgb(90, 150, 90),
    }
}

/// A node outline: rounded, with a category colour strip on the left and a soft shadow.
#[allow(clippy::too_many_arguments)]
fn paint_node(painter: &egui::Painter, rect: Rect, z: f32, fill: Color32, strip: Color32, stroke: Stroke, dark: bool) {
    let radius = CornerRadius::same((7.0 * z).round() as u8);
    let shadow = Color32::from_black_alpha(if dark { 90 } else { 40 });
    painter.rect_filled(rect.translate(vec2(0.0, 2.0 * z)).expand(1.0 * z), radius, shadow);
    painter.rect_filled(rect, radius, fill);
    let strip_rect = Rect::from_min_size(rect.min, vec2(5.0 * z, rect.height()));
    painter.rect_filled(strip_rect, CornerRadius { nw: radius.nw, sw: radius.sw, ne: 0, se: 0 }, strip);
    painter.rect_stroke(rect, radius, stroke, StrokeKind::Outside);
}

/// A small rounded badge with text (status, findings, off).
fn badge(painter: &egui::Painter, right_top: Pos2, z: f32, label: &str, color: Color32, dark: bool) -> f32 {
    let font = FontId::new(10.0 * z, FontFamily::Name(theme::SEMIBOLD.into()));
    let galley = painter.layout_no_wrap(label.to_string(), font, Color32::WHITE);
    let size = galley.size() + vec2(10.0 * z, 4.0 * z);
    let rect = Rect::from_min_size(pos2(right_top.x - size.x, right_top.y), size);
    let fill = if dark { color.linear_multiply(0.85) } else { color };
    painter.rect_filled(rect, CornerRadius::same((size.y / 2.0) as u8), fill);
    painter.galley(rect.min + vec2(5.0 * z, 2.0 * z), galley, Color32::WHITE);
    size.x + 4.0 * z
}

/// Input or output port: a ring with a filled centre; highlighted when a wire is being made.
fn paint_port(painter: &egui::Painter, at: Pos2, z: f32, ring: Color32, fill: Color32, highlight: bool) {
    let r = PORT_R * z;
    painter.circle_filled(at, r + 1.5 * z, if highlight { Color32::from_rgb(255, 200, 60) } else { ring });
    painter.circle_filled(at, r - 1.0 * z, fill);
    if highlight {
        painter.circle_stroke(at, r + 4.0 * z, Stroke::new(1.5 * z, Color32::from_rgba_unmultiplied(255, 200, 60, 120)));
    }
}

/// Would a wire from one step to another close a circle?
pub(crate) fn creates_cycle(pipeline: &Pipeline, from: &str, to: &str) -> bool {
    from == to || pipeline.depends_on(from, to)
}

/// The four points of the curve between two ports.
fn wire_points(a: Pos2, b: Pos2) -> [Pos2; 4] {
    let dx = ((b.x - a.x).abs() * 0.5).max(30.0);
    [a, a + vec2(dx, 0.0), b - vec2(dx, 0.0), b]
}

/// The same curve as a line of short pieces.
fn wire_line(a: Pos2, b: Pos2) -> Vec<Pos2> {
    const PIECES: usize = 24;
    let curve = egui::epaint::CubicBezierShape::from_points_stroke(wire_points(a, b), false, Color32::TRANSPARENT, Stroke::NONE);
    (0..=PIECES).map(|i| curve.sample(i as f32 / PIECES as f32)).collect()
}

/// How far a point is from the straight piece between two others.
fn distance_to(a: Pos2, b: Pos2, point: Pos2) -> f32 {
    let along = b - a;
    let t = ((point - a).dot(along) / along.length_sq().max(1e-6)).clamp(0.0, 1.0);
    point.distance(a + t * along)
}

fn wire(painter: &egui::Painter, a: Pos2, b: Pos2, color: Color32, width: f32) {
    let points = wire_points(a, b);
    let shadow = egui::epaint::CubicBezierShape::from_points_stroke(
        points.map(|p| p + vec2(0.0, 1.5)),
        false,
        Color32::TRANSPARENT,
        Stroke::new(width + 2.0, Color32::from_black_alpha(70)),
    );
    painter.add(shadow);
    let shape = egui::epaint::CubicBezierShape::from_points_stroke(points, false, Color32::TRANSPARENT, Stroke::new(width, color));
    painter.add(shape);
}

/// Draw the editor and collect the user's actions.
#[allow(clippy::too_many_arguments)]
pub fn show(
    ui: &mut egui::Ui,
    pipeline: &Pipeline,
    state: &mut NodeGraphState,
    selected: Option<&str>,
    info: &HashMap<String, NodeInfo>,
    source_label: &str,
    dark: bool,
    help: &mut dyn FnMut(egui::Response, &str) -> egui::Response,
) -> Vec<GraphAction> {
    let mut actions = Vec::new();
    if state.needs_layout {
        state.auto_layout(pipeline, false);
    }
    for s in &pipeline.steps {
        if !state.positions.contains_key(&s.id) {
            state.auto_layout(pipeline, false);
            break;
        }
    }
    let size = ui.available_size().max(vec2(200.0, 150.0));
    let (bg_resp, painter) = ui.allocate_painter(size, Sense::click_and_drag());
    bg_resp.widget_info(|| egui::WidgetInfo::labeled(egui::accesskit::Role::Canvas, true, "node canvas"));
    let canvas = bg_resp.rect;
    crate::tour::mark(ui.ctx(), || "canvas".into(), canvas);
    let origin = canvas.min;
    let painter = painter.with_clip_rect(canvas);
    if state.fit || (state.follow && (state.canvas - canvas.size()).length() > 2.0) {
        state.fit_to(canvas);
    }
    state.canvas = canvas.size();

    // background: a dot grid that scales with the zoom
    let pal = theme::palette(dark);
    let (bg, grid_c) = (pal.bg_input, if dark { Color32::from_rgb(52, 56, 68) } else { Color32::from_rgb(212, 216, 226) });
    painter.rect_filled(canvas, CornerRadius::same(6), bg);
    let step = (24.0 * state.zoom).max(8.0);
    let dot_r = (1.1 * state.zoom).clamp(0.8, 1.6);
    let x0 = canvas.min.x + state.pan.x.rem_euclid(step);
    let y0 = canvas.min.y + state.pan.y.rem_euclid(step);
    let mut x = x0;
    while x < canvas.max.x {
        let mut y = y0;
        while y < canvas.max.y {
            painter.circle_filled(pos2(x, y), dot_r, grid_c);
            y += step;
        }
        x += step;
    }

    // pan with background drag, zoom with scroll
    if bg_resp.dragged() {
        state.pan += bg_resp.drag_delta();
        state.follow = false;
    }
    if bg_resp.hovered() {
        let scroll = ui.input(|i| i.smooth_scroll_delta.y);
        if scroll.abs() > 0.0 {
            let factor = (1.0 + scroll * 0.002).clamp(0.8, 1.25);
            let new_zoom = (state.zoom * factor).clamp(0.25, 2.5);
            state.follow = false;
            if let Some(p) = bg_resp.hover_pos() {
                // zoom around the pointer
                let g = state.to_graph(origin, p);
                state.zoom = new_zoom;
                let after = state.to_screen(origin, g);
                state.pan += p - after;
            } else {
                state.zoom = new_zoom;
            }
        }
    }
    if bg_resp.clicked() {
        actions.push(GraphAction::Select(None));
    }

    let z = state.zoom;
    let node_size = vec2(NODE_W * z, NODE_H * z);
    // text shrinks more slowly than the boxes, so names stay readable when zoomed out
    let font = FontId::new((13.0 * z).max(10.5), FontFamily::Name(theme::SEMIBOLD.into()));
    let small = FontId::proportional((11.0 * z).max(9.0));
    let detail = z >= 0.8;
    let text_c = pal.text;
    let sub_c = pal.text_weak;

    // node rects (screen space)
    let mut rects: HashMap<String, Rect> = HashMap::new();
    rects.insert(SOURCE.into(), Rect::from_min_size(state.to_screen(origin, state.positions[SOURCE]), node_size));
    for s in &pipeline.steps {
        rects.insert(s.id.clone(), Rect::from_min_size(state.to_screen(origin, state.positions[&s.id]), node_size));
    }
    let out_port = |r: &Rect| pos2(r.max.x, r.center().y);
    let in_port = |r: &Rect| pos2(r.min.x, r.center().y);
    let second_port = |r: &Rect| pos2(r.min.x, r.max.y - 11.0 * z);

    // a block that is dragged over a wire it can stand on lights this wire up
    let dragged_over = bg_resp
        .dnd_hover_payload::<String>()
        .zip(ui.input(|i| i.pointer.interact_pos()))
        .and_then(|(block, p)| state.wire_at(origin, pipeline, &block, p));

    // wires; what a step takes as its second input comes in dashed
    for s in &pipeline.steps {
        for (nth, from) in s.sources().enumerate() {
            let (Some(a), Some(b)) = (rects.get(from), rects.get(&s.id)) else { continue };
            let is_target = nth == 0 && dragged_over.as_ref().is_some_and(|(from, to)| *from == s.input && *to == s.id);
            let selected_wire = selected == Some(s.id.as_str()) || selected == Some(from);
            let color = if is_target {
                pal.success
            } else if !s.enabled {
                pal.text_muted
            } else if selected_wire {
                pal.accent
            } else if dark {
                Color32::from_rgb(150, 158, 175)
            } else {
                Color32::from_rgb(110, 118, 135)
            };
            if nth == 0 {
                let width = if is_target {
                    4.0
                } else if selected_wire {
                    2.5
                } else {
                    2.0
                };
                wire(&painter, out_port(a), in_port(b), color, width * z);
            } else {
                painter.extend(egui::Shape::dashed_line(&wire_line(out_port(a), second_port(b)), Stroke::new(1.5 * z, color), 5.0 * z, 4.0 * z));
            }
        }
    }

    // nodes
    let pointer = ui.input(|i| i.pointer.interact_pos());
    let mut hovered_in_port: Option<String> = None;
    let mut ids: Vec<String> = vec![SOURCE.into()];
    ids.extend(pipeline.steps.iter().map(|s| s.id.clone()));
    for id in &ids {
        let rect = rects[id];
        let step = pipeline.step(id);
        let def = step.and_then(|s| block(&s.block));
        let is_source = id == SOURCE;
        let enabled = step.map(|s| s.enabled).unwrap_or(true);
        let ninfo = info.get(id);
        let header = category_color(def.map(|d| d.category));
        let base_fill = pal.bg_pane_alt;
        let fill = match ninfo.map(|n| &n.status) {
            _ if !enabled => {
                if dark {
                    Color32::from_rgb(38, 40, 46)
                } else {
                    Color32::from_rgb(236, 237, 240)
                }
            }
            _ if ninfo.is_some_and(|n| n.needs.is_some()) => {
                if dark {
                    Color32::from_rgb(70, 40, 46)
                } else {
                    Color32::from_rgb(252, 226, 224)
                }
            }
            Some(Some(StepStatus::Refused(_))) | Some(Some(StepStatus::Blocked)) | Some(Some(StepStatus::Failed(_))) => {
                if dark {
                    Color32::from_rgb(70, 40, 46)
                } else {
                    Color32::from_rgb(252, 226, 224)
                }
            }
            _ => base_fill,
        };
        let resp = ui.interact(rect, ui.scope_id().with(("node", id)), Sense::click_and_drag());
        let is_selected = selected == Some(id.as_str());
        let stroke = if is_selected {
            Stroke::new(2.0, pal.accent)
        } else if resp.hovered() {
            Stroke::new(1.5, header)
        } else {
            Stroke::new(1.0, pal.border_strong)
        };
        paint_node(&painter, rect, z, fill, if enabled { header } else { pal.text_muted }, stroke, dark);
        resp.widget_info(|| egui::WidgetInfo::labeled(egui::Role::Button, true, format!("node {id}")));
        if canvas.contains(rect.center()) {
            crate::tour::mark(ui.ctx(), || format!("node:{id}"), rect);
        }
        let title = if is_source { "Input".to_string() } else { id.clone() };
        let subtitle = if is_source {
            source_label.to_string()
        } else {
            def.map(|d| d.title().to_string()).unwrap_or_else(|| step.map(|s| s.block.clone()).unwrap_or_default())
        };
        let mut right = rect.max.x - 8.0 * z;
        if let Some(needs) = ninfo.and_then(|n| n.needs) {
            right -= badge(&painter, pos2(right, rect.min.y + 8.0 * z), z, &format!("needs {needs}"), pal.danger, dark);
        } else if let Some(n) = ninfo {
            let badge_info = match &n.status {
                Some(StepStatus::Ok) => Some(("ok", pal.success)),
                Some(StepStatus::Refused(_)) => Some(("refused", pal.danger)),
                Some(StepStatus::Failed(_)) => Some(("failed", pal.danger)),
                Some(StepStatus::Blocked) => Some(("blocked", pal.danger)),
                Some(StepStatus::Skipped(_)) => Some(("skipped", pal.text_muted)),
                Some(StepStatus::Disabled) | None => None,
            };
            if let Some((label, c)) = badge_info {
                right -= badge(&painter, pos2(right, rect.min.y + 8.0 * z), z, label, c, dark);
            }
            if n.n_findings > 0 {
                right -= badge(&painter, pos2(right, rect.min.y + 8.0 * z), z, &format!("! {}", n.n_findings), pal.warning, dark);
            }
        }
        if !enabled {
            right -= badge(&painter, pos2(right, rect.min.y + 8.0 * z), z, "off", pal.text_muted, dark);
        }
        let left = rect.min.x + 12.0 * z;
        let line = |text: &str, font: &FontId, color: Color32, width: f32| {
            let mut job = egui::text::LayoutJob::single_section(text.to_string(), egui::TextFormat::simple(font.clone(), color));
            job.wrap = egui::text::TextWrapping::truncate_at_width(width.max(20.0));
            painter.layout_job(job)
        };
        let title = line(&title, &font, if enabled { text_c } else { sub_c }, right - left - 4.0 * z);
        let subtitle = line(&subtitle, &small, sub_c, rect.max.x - left - 8.0 * z);
        let height = title.size().y + subtitle.size().y;
        let shift = if detail && def.is_some() { -5.0 * z } else { 0.0 };
        let top = rect.center().y - height / 2.0 + shift;
        let below = top + title.size().y;
        painter.galley(pos2(left, top), title, text_c);
        painter.galley(pos2(left, below), subtitle, sub_c);
        if let (Some(d), true) = (def, detail) {
            painter.text(
                pos2(rect.max.x - 8.0 * z, rect.max.y - 4.0 * z),
                Align2::RIGHT_BOTTOM,
                d.category.label(),
                FontId::proportional(9.5 * z),
                pal.text_muted,
            );
        }
        // ports
        let ring_c = pal.border_strong;
        let port_fill = if dark { Color32::from_rgb(225, 228, 236) } else { Color32::from_rgb(70, 75, 90) };
        if !is_source {
            let ip = in_port(&rect);
            let hovered = pointer.map(|p| p.distance(ip) < PORT_R * z * 2.0).unwrap_or(false);
            // while a wire is pulled, the ports that can take it light up and the others step back
            let takes =
                state.wire_from.as_ref().map(|from| step.is_some_and(|s| pipeline.accepts(&s.block, from)) && !creates_cycle(pipeline, from, id));
            let (ring, middle) = match takes {
                Some(true) => (pal.success, port_fill),
                Some(false) => (pal.border, pal.text_muted),
                None => (ring_c, port_fill),
            };
            paint_port(&painter, ip, z, ring, middle, hovered && takes == Some(true));
            if hovered {
                hovered_in_port = Some(id.clone());
            }
            // the second input is a setting: its port only shows that something comes in there
            if step.is_some_and(|s| s.sources().skip(1).any(|from| rects.contains_key(from))) {
                let at = second_port(&rect);
                paint_port(&painter, at, 0.65 * z, ring_c, port_fill, false);
                help(
                    ui.interact(
                        Rect::from_center_size(at, vec2(PORT_R * 2.4 * z, PORT_R * 2.4 * z)),
                        ui.scope_id().with(("second", id)),
                        Sense::hover(),
                    ),
                    "param.second_input",
                );
            }
        }
        let op = out_port(&rect);
        let op_rect = Rect::from_center_size(op, vec2(PORT_R * 3.0 * z, PORT_R * 3.0 * z));
        let port_resp = ui.interact(op_rect, ui.scope_id().with(("port", id)), Sense::drag());
        port_resp.widget_info(|| egui::WidgetInfo::labeled(egui::Role::Button, true, format!("output of {id}")));
        let port_resp = help(port_resp, "control.node_port");
        crate::tour::mark(ui.ctx(), || format!("out:{id}"), op_rect);
        crate::tour::mark(ui.ctx(), || format!("in:{id}"), Rect::from_center_size(in_port(&rect), op_rect.size()));
        paint_port(&painter, op, z, ring_c, port_fill, port_resp.hovered() || state.wire_from.as_deref() == Some(id));
        if port_resp.drag_started() {
            state.wire_from = Some(id.clone());
        }
        // node interaction
        if resp.clicked() {
            actions.push(GraphAction::Select(Some(id.clone())));
        }
        if resp.double_clicked() && !is_source {
            actions.push(GraphAction::Open(id.clone()));
        }
        if resp.dragged() && state.wire_from.is_none() {
            let delta = resp.drag_delta() / z;
            let p = state.positions[id] + delta;
            state.positions.insert(id.clone(), p);
            state.tidy = false;
        }
        if !is_source {
            resp.context_menu(|ui| {
                if help(ui.button("Options"), "control.node_options").clicked() {
                    actions.push(GraphAction::Open(id.clone()));
                    ui.close();
                }
                if help(ui.button(if enabled { "Disable" } else { "Enable" }), "control.step_enabled").clicked() {
                    actions.push(GraphAction::Toggle(id.clone()));
                    ui.close();
                }
                if help(ui.add(egui::Button::new("Duplicate").shortcut_text("Ctrl+D")), "control.duplicate_block").clicked() {
                    actions.push(GraphAction::Duplicate(id.clone()));
                    ui.close();
                }
                if help(ui.add(egui::Button::new("Remove").shortcut_text("Del")), "control.remove_block").clicked() {
                    actions.push(GraphAction::Remove(id.clone()));
                    ui.close();
                }
                ui.separator();
                ui.label("Add after this node:");
                add_menu(ui, &mut actions, None, Join::Behind(Some(id.clone())), help);
            });
        }
        help(resp, def.map(|d| d.id).unwrap_or("control.node_source"));
    }

    // wire being dragged
    if let Some(from) = state.wire_from.clone() {
        if let (Some(p), Some(r)) = (pointer, rects.get(&from)) {
            wire(&painter, out_port(r), p, Color32::from_rgb(255, 200, 60), 2.0 * z);
        }
        let released = ui.input(|i| i.pointer.any_released());
        if released {
            // the program says why when the two do not fit
            if let Some(to) = hovered_in_port.filter(|to| *to != from) {
                actions.push(GraphAction::Connect { from: from.clone(), to });
            }
            state.wire_from = None;
        }
        ui.ctx().request_repaint();
    }

    // whoever works on the canvas is done with typing elsewhere: Ctrl+Z and Delete are for the graph
    let is_pressed_here = state.quick.is_none() && ui.input(|i| i.pointer.any_pressed()) && bg_resp.contains_pointer();
    if is_pressed_here || (bg_resp.contains_pointer() && ui.input(|i| i.pointer.any_released())) {
        ui.memory_mut(|m| m.stop_text_input());
    }

    // drop target for boxes dragged from the node library
    if bg_resp.dnd_hover_payload::<String>().is_some() {
        painter.rect_stroke(canvas.shrink(2.0), CornerRadius::same(6), Stroke::new(2.0, pal.accent), StrokeKind::Inside);
    }
    if let Some(block_id) = bg_resp.dnd_release_payload::<String>() {
        if let Some(p) = pointer {
            let at = state.to_graph(origin, p) - vec2(NODE_W / 2.0, NODE_H / 2.0);
            actions.push(GraphAction::Add {
                block: block_id.as_str().to_string(),
                at: Some(at),
                join: state.join_at(origin, pipeline, &block_id, p, at),
            });
        }
    }

    // context menu on the background: add a node at the click position
    if let (true, Some(p)) = (bg_resp.secondary_clicked(), pointer) {
        state.menu_at = state.to_graph(origin, p) - vec2(0.0, NODE_H / 2.0);
    }
    let menu_at = state.menu_at;
    bg_resp.context_menu(|ui| {
        if help(ui.add(egui::Button::new(Icon::Search.with("Add a node by its name")).shortcut_text("Double-click")), "control.quick_add").clicked() {
            state.quick = Some(QuickAdd { at: menu_at, on_screen: state.to_screen(origin, menu_at), fresh: 3 });
            ui.close();
        }
        ui.separator();
        ui.label("Add node");
        let before = actions.len();
        add_menu(ui, &mut actions, Some(menu_at), Join::Behind(None), help);
        for action in &mut actions[before..] {
            if let GraphAction::Add { block, join, .. } = action {
                let point = state.to_screen(origin, menu_at + vec2(0.0, NODE_H / 2.0));
                *join = state.join_at(origin, pipeline, block, point, menu_at);
            }
        }
        ui.separator();
        if help(ui.button("Auto-arrange"), "control.arrange").clicked() {
            state.auto_layout(pipeline, true);
            ui.close();
        }
        if help(ui.button("Run pipeline"), "control.run").clicked() {
            actions.push(GraphAction::Run);
            ui.close();
        }
    });

    // keyboard: Delete removes the selected node
    if let Some(sel) = selected {
        if sel != SOURCE && bg_resp.contains_pointer() && ui.input(|i| i.key_pressed(egui::Key::Delete)) {
            actions.push(GraphAction::Remove(sel.to_string()));
        }
    }

    // a double click on the empty canvas: type what is wanted
    if bg_resp.double_clicked() {
        if let Some(p) = pointer {
            state.quick = Some(QuickAdd { at: state.to_graph(origin, p) - vec2(0.0, NODE_H / 2.0), on_screen: p, fresh: 3 });
        }
    }
    if let Some(mut quick) = state.quick.take() {
        if quick.fresh == 3 {
            state.finder = Finder::default();
        }
        if quick.fresh > 0 {
            quick.fresh -= 1;
            ui.ctx().memory_mut(|m| m.request_focus(finder_id()));
            ui.ctx().request_repaint();
        }
        let mut chosen = None;
        let area = egui::Area::new(ui.scope_id().with("quick-add"))
            .order(egui::Order::Foreground)
            .fixed_pos(quick.on_screen)
            .constrain_to(ui.ctx().content_rect())
            .show(ui.ctx(), |ui| {
                egui::Frame::menu(ui.style()).show(ui, |ui| {
                    ui.set_width(330.0);
                    chosen = finder_ui(ui, &mut state.finder, dark, help);
                });
            });
        let elsewhere =
            quick.fresh == 0 && ui.input(|i| i.pointer.any_pressed() && i.pointer.interact_pos().is_some_and(|p| !area.response.rect.contains(p)));
        let closed = elsewhere || ui.input(|i| i.key_pressed(Key::Escape));
        match chosen {
            Some(id) => {
                let point = state.to_screen(origin, quick.at + vec2(0.0, NODE_H / 2.0));
                actions.push(GraphAction::Add {
                    block: id.to_string(),
                    at: Some(quick.at),
                    join: state.join_at(origin, pipeline, id, point, quick.at),
                });
            }
            None if !closed => state.quick = Some(quick),
            None => {}
        }
    } else if pipeline.steps.is_empty() {
        let lines = [
            ("Add the first node", 16.0, pal.text),
            ("Double-click here and type its name, drag one from the node library,", 12.5, pal.text_weak),
            ("or choose a ready pipeline from Templates.", 12.5, pal.text_weak),
        ];
        let mut at = canvas.center() + vec2(0.0, 46.0);
        for (text, size, color) in lines {
            at.y += painter.text(at, Align2::CENTER_TOP, text, FontId::proportional(size), color).height() + 5.0;
        }
    }

    help(bg_resp, "control.block_graph");

    // legend and zoom level
    if canvas.width() > 700.0 && !pipeline.steps.is_empty() {
        painter.text(
            canvas.left_bottom() + vec2(10.0, -8.0),
            Align2::LEFT_BOTTOM,
            "double-click a node for its options, the canvas to add one  |  drag from a port to connect  |  scroll to zoom",
            FontId::proportional(11.0),
            pal.text_muted,
        );
    }
    painter.text(
        canvas.right_bottom() + vec2(-10.0, -8.0),
        Align2::RIGHT_BOTTOM,
        format!("{:.0}%", state.zoom * 100.0),
        FontId::proportional(11.0),
        pal.text_muted,
    );
    actions
}

fn finder_id() -> egui::Id {
    egui::Id::unique("quick-add-text")
}

/// Blocks for a few typed words, the best first. Every word must be in the name, the search words,
/// the category or the explanation.
pub fn find_blocks(words: &str) -> Vec<&'static BlockDef> {
    const FEW: usize = 5;
    const MOST: usize = 12;
    let phrase = plain_words(words);
    let words: Vec<&str> = phrase.split_whitespace().collect();
    if words.is_empty() {
        return Vec::new();
    }
    let mut hits: Vec<(i32, usize, &'static BlockDef)> = searchable()
        .iter()
        .enumerate()
        .filter_map(|(place, s)| {
            // the words side by side, as in "r peak", say more than the same words far apart
            let together = if s.name.starts_with(&phrase) {
                14
            } else if s.name.contains(&phrase) || s.keywords.iter().any(|k| *k == phrase) {
                10
            } else if s.name.contains(phrase.trim_end()) || s.keywords.iter().any(|k| k.starts_with(&phrase)) {
                6
            } else {
                0
            };
            let each: Option<i32> = words.iter().map(|w| s.score(w)).sum();
            each.map(|each| (-(together + each), place, s.block))
        })
        .collect();
    hits.sort_by_key(|(score, place, _)| (*score, *place));
    let mut found: Vec<&'static BlockDef> = hits.into_iter().map(|(_, _, b)| b).collect();
    // whole questions such as "remove the mains hum" are for the search of the help
    if words.len() > 1 && found.len() < FEW {
        for (entry, _) in HelpRegistry::builtin().search(&phrase) {
            if found.len() >= MOST {
                break;
            }
            if let Some(b) = block(&entry.id).filter(|b| found.iter().all(|f| f.id != b.id)) {
                found.push(b);
            }
        }
    }
    found
}

/// Small letters with one space around every word: "R-peak detection" and "r peak" have the same words.
fn plain_words(text: &str) -> String {
    let mut plain = String::from(" ");
    for word in text.split(|c: char| !c.is_alphanumeric()).filter(|w| !w.is_empty()) {
        plain.push_str(&word.to_lowercase());
        plain.push(' ');
    }
    plain
}

/// What a block can be found by, prepared once.
struct Searchable {
    block: &'static BlockDef,
    name: String,
    id: String,
    keywords: Vec<String>,
    /// The category and the explanation.
    text: String,
}

impl Searchable {
    /// How well one word fits; nothing when it is nowhere.
    fn score(&self, word: &str) -> Option<i32> {
        let whole = format!(" {word} ");
        let start = format!(" {word}");
        let long = word.chars().count() > 2;
        let in_keywords = |part: &str| self.keywords.iter().any(|k| k.contains(part));
        Some(if self.name.contains(&whole) {
            6
        } else if self.name.contains(&start) {
            4
        } else if self.id.contains(&start) || (long && (self.name.contains(word) || self.id.contains(word))) || in_keywords(&whole) {
            3
        } else if in_keywords(&start) || (long && in_keywords(word)) {
            2
        } else if long && self.text.contains(&start) {
            1
        } else {
            return None;
        })
    }
}

fn searchable() -> &'static [Searchable] {
    static ALL: std::sync::OnceLock<Vec<Searchable>> = std::sync::OnceLock::new();
    ALL.get_or_init(|| {
        let help = HelpRegistry::builtin();
        let of = |b: &'static BlockDef| {
            let entry = help.get(b.id);
            Searchable {
                block: b,
                name: plain_words(b.name),
                id: plain_words(b.id),
                keywords: entry.map(|e| e.keywords.iter().map(|k| plain_words(k)).collect()).unwrap_or_default(),
                text: plain_words(&format!("{} {}", b.category.label(), entry.map(|e| e.what.as_str()).unwrap_or_default())),
            }
        };
        registry().iter().map(of).collect()
    })
}

/// A search field with the best blocks below it. Gives the block that was chosen with the mouse or
/// with Enter.
fn finder_ui(
    ui: &mut egui::Ui,
    finder: &mut Finder,
    dark: bool,
    help: &mut dyn FnMut(egui::Response, &str) -> egui::Response,
) -> Option<&'static str> {
    const LINES: usize = 9;
    let p = theme::palette(dark);
    let hits: Vec<&'static BlockDef> = find_blocks(&finder.text).into_iter().take(LINES).collect();
    let mut chosen = None;
    ui.input_mut(|i| {
        if i.consume_key(Modifiers::NONE, Key::ArrowDown) {
            finder.line += 1;
        }
        if i.consume_key(Modifiers::NONE, Key::ArrowUp) {
            finder.line = finder.line.saturating_sub(1);
        }
        if i.consume_key(Modifiers::NONE, Key::Enter) {
            chosen = hits.get(finder.line).map(|b| b.id);
        }
    });
    let field = egui::TextEdit::singleline(&mut finder.text)
        .id(finder_id())
        .hint_text(format!("{}  Type what you need: notch, spectrum, HRV ...", Icon::Search.text()))
        .desired_width(f32::INFINITY);
    let r = help(ui.add(field), "control.quick_add");
    crate::tour::mark(ui.ctx(), || "quick-add".into(), r.rect);
    if r.changed() {
        finder.line = 0;
    }
    finder.line = finder.line.min(hits.len().saturating_sub(1));
    ui.add_space(2.0);
    if hits.is_empty() {
        ui.label(RichText::new("No block has these words.").color(p.text_weak));
    }
    for (i, b) in hits.iter().enumerate() {
        let (rect, r) = ui.allocate_exact_size(vec2(ui.available_width(), 25.0), Sense::click());
        r.widget_info(|| egui::WidgetInfo::labeled(egui::Role::Button, true, b.name));
        if i == finder.line || r.hovered() {
            ui.painter().rect_filled(rect, CornerRadius::same(4), p.accent_soft);
        }
        ui.painter().rect_filled(Rect::from_min_size(rect.min + vec2(4.0, 5.0), vec2(3.0, 15.0)), 1.5, category_color(Some(b.category)));
        let kind = ui.painter().text(
            rect.right_center() - vec2(8.0, 0.0),
            Align2::RIGHT_CENTER,
            b.category.label(),
            FontId::proportional(10.5),
            p.text_muted,
        );
        let mut job = egui::text::LayoutJob::single_section(b.name.to_string(), egui::TextFormat::simple(FontId::proportional(13.0), p.text));
        job.wrap = egui::text::TextWrapping::truncate_at_width(kind.min.x - rect.min.x - 22.0);
        let name = ui.painter().layout_job(job);
        ui.painter().galley(pos2(rect.min.x + 14.0, rect.center().y - name.size().y / 2.0), name, p.text);
        if help(r, b.id).clicked() {
            chosen = Some(b.id);
        }
    }
    chosen
}

fn add_menu(
    ui: &mut egui::Ui,
    actions: &mut Vec<GraphAction>,
    at: Option<Pos2>,
    join: Join,
    help: &mut dyn FnMut(egui::Response, &str) -> egui::Response,
) {
    ui.set_min_width(220.0);
    for cat in Category::ALL {
        let blocks: Vec<_> = registry().iter().filter(|b| b.category == cat).collect();
        if blocks.is_empty() {
            continue;
        }
        let r = ui.menu_button(cat.label(), |ui| {
            for b in blocks {
                if help(ui.button(b.name), b.id).clicked() {
                    actions.push(GraphAction::Add { block: b.id.to_string(), at, join: join.clone() });
                    ui.close();
                }
            }
        });
        help(r.response, "control.add_block");
    }
}
