//! Plays tutorials in the real interface.
//!
//! A [`Player`] turns the steps of a tutorial into ordinary pointer and keyboard events, so every
//! click goes through the same code as a click of the user. It finds its targets by the names that
//! the interface gives to screen readers, plus a few marks for painted things such as node ports.
//! The [`Stage`] runs the whole interface without a window: the recorder and the tests use it.

use crate::{App, dialogs};
use egui::accesskit::Role;
use egui::{Color32, CornerRadius, Event, Key, Modifiers, PointerButton, Pos2, Rect, Stroke, StrokeKind, Vec2, pos2, vec2};
use fiduwave_tour::{Action, Command, Target, TargetName, Tour};
use std::collections::{HashMap, VecDeque};
use std::path::PathBuf;

// ---------------------------------------------------------------------------------- what is on screen

/// Places the program marks while a tutorial plays (`node:qrs`, `pane:trust`, ...).
#[derive(Clone, Default)]
struct Marks {
    active: bool,
    places: HashMap<String, Rect>,
}

fn marks_id() -> egui::Id {
    egui::Id::unique("tour-marks")
}

/// Remember where something is painted. Costs nothing unless a tutorial plays.
pub fn mark(ctx: &egui::Context, key: impl FnOnce() -> String, rect: Rect) {
    ctx.data_mut(|d| {
        let marks = d.get_temp_mut_or_default::<Marks>(marks_id());
        if marks.active {
            marks.places.insert(key(), rect);
        }
    });
}

/// The same for something inside a pane or a scroll area: only the part that can be seen counts.
pub fn mark_visible(ui: &egui::Ui, key: impl FnOnce() -> String, rect: Rect) {
    let seen = rect.intersect(ui.clip_rect());
    if seen.width() > 4.0 && seen.height() > 0.6 * rect.height().min(24.0) {
        mark(ui.ctx(), key, seen);
    }
}

/// One control of the last frame, as the accessibility tree describes it.
#[derive(Clone, Debug)]
pub struct Control {
    pub node: egui::accesskit::NodeId,
    pub label: String,
    pub role: Role,
    pub rect: Rect,
    pub enabled: bool,
}

/// Everything a tutorial can point at.
#[derive(Clone)]
pub struct Scene {
    pub controls: Vec<Control>,
    pub marks: HashMap<String, Rect>,
    pub screen: Rect,
    /// Controls under the pointer.
    pub hovered: Vec<egui::accesskit::NodeId>,
}

impl Default for Scene {
    fn default() -> Self {
        Scene { controls: Vec::new(), marks: HashMap::new(), screen: Rect::ZERO, hovered: Vec::new() }
    }
}

/// The readable part of a label: icon glyphs live in the private use area of the font.
fn readable(label: &str) -> String {
    let text: String = label.chars().map(|c| if ('\u{E000}'..='\u{F8FF}').contains(&c) { ' ' } else { c }).collect();
    text.split_whitespace().collect::<Vec<_>>().join(" ")
}

impl Scene {
    pub fn activate(ctx: &egui::Context, on: bool) {
        ctx.data_mut(|d| {
            let marks = d.get_temp_mut_or_default::<Marks>(marks_id());
            marks.active = on;
            marks.places.clear();
        });
    }

    /// Read the controls and marks of the frame that was just made.
    pub fn harvest(&mut self, ctx: &egui::Context, output: &egui::FullOutput) {
        if let Some(update) = &output.platform_output.accesskit_update {
            self.controls.clear();
            for (id, node) in &update.nodes {
                let Some(b) = node.bounds() else { continue };
                let label = node.label().or_else(|| node.value()).map(readable).unwrap_or_default();
                if !label.is_empty() {
                    let rect = Rect::from_min_max(pos2(b.x0 as f32, b.y0 as f32), pos2(b.x1 as f32, b.y1 as f32));
                    self.controls.push(Control { node: *id, label, role: node.role(), rect, enabled: !node.is_disabled() });
                }
            }
        }
        self.marks = ctx.data_mut(|d| std::mem::take(&mut d.get_temp_mut_or_default::<Marks>(marks_id()).places));
        self.screen = ctx.content_rect();
        self.hovered = ctx.interaction_snapshot(|i| i.hovered.iter().map(|id| id.accesskit_id()).collect());
    }

    /// False when a control with this name lies under the pointer but something covers it.
    fn is_reached(&self, target: &Target, pointer: Pos2) -> bool {
        let TargetName::Label(l) = &target.name else { return true };
        let wanted = readable(l);
        let here: Vec<_> = self
            .controls
            .iter()
            .filter(|c| c.label.contains(&wanted) && c.rect.contains(pointer) && !matches!(c.role, Role::Label | Role::Unknown | Role::Window))
            .collect();
        here.is_empty() || here.iter().any(|c| self.hovered.contains(&c.node))
    }

    pub fn find(&self, target: &Target) -> Option<Rect> {
        let within = match &target.within {
            Some(m) => Some(*self.marks.get(m)?),
            None => None,
        };
        let inside = |r: &Rect| self.screen.intersects(*r) && r.is_positive() && within.is_none_or(|w| w.contains(r.center()));
        match &target.name {
            TargetName::Mark(m) => self.marks.get(m).copied().filter(|r| self.screen.intersects(*r)),
            TargetName::Label(l) => {
                let wanted = readable(l);
                let help = self.marks.get("pane:help");
                let is_text = |c: &Control| matches!(c.role, Role::Label | Role::Unknown | Role::Window);
                let mut hits: Vec<(u8, bool, i32, i32, Rect)> = self
                    .controls
                    .iter()
                    .filter(|c| inside(&c.rect))
                    // the texts of the help pane repeat the names of what the pointer touches
                    .filter(|c| target.within.is_some() || !is_text(c) || !help.is_some_and(|h| h.contains(c.rect.center())))
                    .filter_map(|c| {
                        let quality = if c.label == wanted {
                            0
                        } else if c.label.starts_with(&wanted) {
                            1
                        } else if c.label.contains(&wanted) {
                            2
                        } else {
                            return None;
                        };
                        // a control beats a mere text, unless its name only contains the wanted one
                        let text = is_text(c);
                        let rank = match (quality, text) {
                            (0 | 1, false) => quality,
                            (0 | 1, true) => 2 + quality,
                            (_, false) => 4,
                            (_, true) => 5,
                        };
                        Some((rank, text, c.rect.min.y as i32, c.rect.min.x as i32, c.rect))
                    })
                    .collect();
                hits.sort_by_key(|h| (h.0, h.1, h.2, h.3));
                // the same quality and kind only: "#2" means the second equal match
                let first = hits.first().map(|h| (h.0, h.1))?;
                hits.retain(|h| (h.0, h.1) == first);
                hits.get(target.nth.max(1) - 1).map(|h| h.4)
            }
        }
    }

    fn point(&self, target: &Target) -> Option<Pos2> {
        let r = self.find(target)?;
        let (x, y) = target.at.unwrap_or((0.5, 0.5));
        Some(pos2(r.min.x + r.width() * x, r.min.y + r.height() * y))
    }

    /// The names closest to a missing target, for error messages.
    fn similar(&self, target: &Target) -> String {
        let names: Vec<String> = match &target.name {
            TargetName::Mark(m) => {
                let kind = m.split(':').next().unwrap_or("");
                self.marks.keys().filter(|k| k.starts_with(kind)).cloned().collect()
            }
            TargetName::Label(l) => {
                let word = readable(l).to_lowercase();
                let word = word.split(' ').next().unwrap_or("").to_string();
                self.controls.iter().filter(|c| c.label.to_lowercase().contains(&word)).map(|c| c.label.clone()).collect()
            }
        };
        let mut names = names;
        names.sort();
        names.dedup();
        names.truncate(12);
        names.join(" | ")
    }
}

// ---------------------------------------------------------------------------------- the player

/// One small thing the player does; a step of the tutorial becomes a few of them.
#[derive(Clone, Debug)]
enum Op {
    Chapter(String),
    HoldCaption,
    Say(String),
    /// Whether help boxes may open under the pointer.
    Tips(bool),
    Move(Target),
    /// To the place where the target is now, even if it moves away: a dragged border moves its panes.
    Carry(Target),
    /// Until an earlier click is so old that the next two do not count as a triple click.
    Settle,
    Press(PointerButton),
    Release(PointerButton),
    Pause(f64),
    Text(String),
    Key(Key, Modifiers, bool),
    Badge(String),
    Scroll(f32),
    WaitIdle,
    Zoom(Option<Target>, f32),
    Mark(Option<Target>),
    Answer(String),
    Do(Command),
}

/// Something only the application can do for the player.
pub enum Request {
    Answer(String),
    Do(Command),
}

struct Motion {
    from: Pos2,
    to: Pos2,
    start: f64,
    seconds: f64,
}

pub struct Player {
    pub tour: Tour,
    queue: VecDeque<Op>,
    next_step: usize,
    line: usize,
    op_start: Option<f64>,
    motion: Option<Motion>,
    typed: usize,
    speed: f64,
    aimed: Option<Target>,
    /// The tab of the pane that is about to be shown was already clicked.
    tab_opened: bool,
    /// Help boxes open only where the tutorial points on purpose.
    pub tips: bool,
    pub pointer: Pos2,
    pub pointer_down: bool,
    pub cursor_icon: egui::CursorIcon,
    pub chapter: String,
    pub caption: String,
    caption_since: f64,
    pub caption_number: usize,
    pub caption_count: usize,
    pub camera: Rect,
    camera_from: Rect,
    camera_to: Rect,
    camera_start: f64,
    zoom_target: Option<(Target, f32)>,
    pub highlight: Option<Target>,
    pub highlight_rect: Option<Rect>,
    highlight_since: f64,
    pub ripples: Vec<(Pos2, f64)>,
    pub badge: Option<(String, f64)>,
    /// Captions with the time at which they appeared (for the written steps of the website).
    pub log: Vec<(f64, String)>,
    pub error: Option<String>,
    pub done: bool,
    pub now: f64,
}

const CAMERA_SECONDS: f64 = 0.55;

fn ease(t: f64) -> f64 {
    let t = t.clamp(0.0, 1.0);
    t * t * t * (t * (6.0 * t - 15.0) + 10.0)
}

fn reading_time(text: &str) -> f64 {
    if text.is_empty() { 0.0 } else { (1.3 + text.chars().count() as f64 * 0.055).clamp(2.2, 9.5) }
}

/// "Ctrl+Shift+P" as a key with modifiers.
fn parse_key(text: &str) -> Option<(Key, Modifiers)> {
    let mut modifiers = Modifiers::NONE;
    let mut key = None;
    for part in text.split('+') {
        match part.trim() {
            "Ctrl" => {
                modifiers.ctrl = true;
                modifiers.command = true;
            }
            "Shift" => modifiers.shift = true,
            "Alt" => modifiers.alt = true,
            "Up" => key = Some(Key::ArrowUp),
            "Down" => key = Some(Key::ArrowDown),
            "Left" => key = Some(Key::ArrowLeft),
            "Right" => key = Some(Key::ArrowRight),
            "Esc" => key = Some(Key::Escape),
            other => key = Key::from_name(other),
        }
    }
    key.map(|k| (k, modifiers))
}

impl Player {
    pub fn new(tour: &Tour, screen: Rect, speed: f64) -> Player {
        let caption_count = tour.steps.iter().filter(|s| matches!(s.action, Action::Say(_))).count();
        Player {
            tour: tour.clone(),
            queue: VecDeque::new(),
            next_step: 0,
            line: 0,
            op_start: None,
            motion: None,
            typed: 0,
            speed,
            aimed: None,
            tab_opened: false,
            tips: false,
            pointer: screen.center() + vec2(0.0, screen.height() * 0.22),
            pointer_down: false,
            cursor_icon: egui::CursorIcon::Default,
            chapter: String::new(),
            caption: String::new(),
            caption_since: 0.0,
            caption_number: 0,
            caption_count,
            camera: screen,
            camera_from: screen,
            camera_to: screen,
            camera_start: -10.0,
            zoom_target: None,
            highlight: None,
            highlight_rect: None,
            highlight_since: 0.0,
            ripples: Vec::new(),
            badge: None,
            log: Vec::new(),
            error: None,
            done: false,
            now: 0.0,
        }
    }

    /// Fraction of the tutorial that has been played (by steps).
    pub fn progress(&self) -> f32 {
        self.next_step as f32 / self.tour.steps.len().max(1) as f32
    }

    /// The view is on its way to another place.
    pub fn camera_moves(&self) -> bool {
        !self.tour.cuts && self.now - self.camera_start < CAMERA_SECONDS
    }

    /// Between the presses of a click: time has to pass in small steps here, or two of them are too far
    /// apart for a double click.
    pub fn is_clicking(&self) -> bool {
        matches!(self.queue.front(), Some(Op::Press(_) | Op::Release(_)))
    }

    /// Age of the highlight in seconds, for its pulse.
    pub fn highlight_age(&self) -> f64 {
        self.now - self.highlight_since
    }

    fn expand(&mut self, action: Action) {
        use Op::*;
        let q = &mut self.queue;
        let click = |q: &mut VecDeque<Op>, t: Target, b: PointerButton, times: usize| {
            q.extend([Tips(false), Move(t), Pause(0.16)]);
            if times > 1 {
                q.push_back(Settle);
            }
            // a double click has to be finished within 0.3 s, also at a low frame rate: no pauses
            for i in 0..times {
                q.push_back(Press(b));
                if times == 1 {
                    q.push_back(Pause(0.07));
                }
                q.push_back(Release(b));
                if i + 1 == times {
                    q.push_back(Pause(0.3));
                }
            }
        };
        match action {
            Action::Chapter(c) => q.extend([HoldCaption, Chapter(c)]),
            Action::Say(s) => q.extend([HoldCaption, Say(s), Pause(0.9)]),
            Action::Note(_) => {}
            Action::Click(t) => click(q, t, PointerButton::Primary, 1),
            Action::DoubleClick(t) => click(q, t, PointerButton::Primary, 2),
            Action::RightClick(t) => click(q, t, PointerButton::Secondary, 1),
            Action::Hover(t, s) => q.extend([Tips(true), Move(t), Pause(s as f64)]),
            Action::Drag(a, b) => q.extend([
                Tips(false),
                Move(a),
                Pause(0.2),
                Press(PointerButton::Primary),
                Pause(0.12),
                Carry(b),
                Pause(0.18),
                Release(PointerButton::Primary),
                Pause(0.3),
            ]),
            Action::Scroll(t, dy) => q.extend([Tips(false), Move(t), Pause(0.15), Scroll(dy), Pause(0.25)]),
            Action::Type(s) => q.extend([Text(s), Pause(0.25)]),
            Action::Key(k) => match parse_key(&k) {
                Some((key, m)) => q.extend([Badge(k), Pause(0.25), Key(key, m, true), Pause(0.06), Key(key, m, false), Pause(0.35)]),
                None => self.error = Some(format!("{}.tour line {}: unknown key '{k}'", self.tour.id, self.line)),
            },
            Action::Wait(s) => q.push_back(Pause(s as f64)),
            Action::WaitIdle => q.extend([WaitIdle, Pause(0.45)]),
            Action::Zoom(t, z) => q.extend([Zoom(t, z), Pause(if self.tour.cuts { 0.1 } else { CAMERA_SECONDS + 0.1 })]),
            Action::Mark(t) => q.push_back(Mark(t)),
            Action::Answer(a) => q.push_back(Answer(a)),
            Action::Do(c) => q.extend([Do(c), Pause(0.1)]),
            Action::Run(c) => self.error = Some(format!("{}.tour line {}: 'run {c}' belongs to a terminal tutorial", self.tour.id, self.line)),
        }
    }

    fn camera_rect(screen: Rect, target: Rect, max_scale: f32) -> Rect {
        let wanted = target.expand(10.0);
        let aspect = screen.width() / screen.height();
        let mut size = wanted.size();
        if size.x / size.y > aspect {
            size.y = size.x / aspect;
        } else {
            size.x = size.y * aspect;
        }
        let scale = (screen.width() / size.x).clamp(1.0, max_scale);
        let size = screen.size() / scale;
        let min = pos2(
            (wanted.center().x - size.x / 2.0).clamp(screen.min.x, screen.max.x - size.x),
            (wanted.center().y - size.y / 2.0).clamp(screen.min.y, screen.max.y - size.y),
        );
        Rect::from_min_size(min, size)
    }

    /// The view of a target: all of it, or with `@x,y` the surroundings of that place in it, in the
    /// given scale. A pane as large as the window can only be enlarged in the second way.
    fn camera_on(screen: Rect, found: Rect, target: &Target, scale: f32) -> Rect {
        match target.at {
            Some((x, y)) => {
                let place = pos2(found.min.x + x * found.width(), found.min.y + y * found.height());
                Player::camera_rect(screen, Rect::from_center_size(place, screen.size() / scale).shrink(10.0), scale)
            }
            None => Player::camera_rect(screen, found, scale),
        }
    }

    /// Play until `now`: adds input events and returns what the application has to do.
    pub fn advance(&mut self, now: f64, scene: &Scene, busy: bool, events: &mut Vec<Event>) -> Vec<Request> {
        self.now = now;
        let mut requests = Vec::new();
        self.ripples.retain(|(_, t)| now - t < 0.6);
        if self.badge.as_ref().is_some_and(|(_, t)| now - t > 1.1 / self.speed.max(0.2)) {
            self.badge = None;
        }
        // follow a zoomed or highlighted thing that moves
        if let Some((t, z)) = &self.zoom_target {
            if let Some(r) = scene.find(t) {
                let to = Player::camera_on(scene.screen, r, t, *z);
                if (to.min - self.camera_to.min).length() > 40.0 && now - self.camera_start > CAMERA_SECONDS {
                    (self.camera_from, self.camera_to, self.camera_start) = (self.camera, to, now);
                }
            }
        }
        let k = if self.tour.cuts { 1.0 } else { ease((now - self.camera_start) / CAMERA_SECONDS) as f32 };
        self.camera = Rect::from_min_max(self.camera_from.min.lerp(self.camera_to.min, k), self.camera_from.max.lerp(self.camera_to.max, k));
        self.highlight_rect = self.highlight.as_ref().and_then(|t| scene.find(t));

        for _ in 0..64 {
            if self.done || self.error.is_some() {
                break;
            }
            let Some(op) = self.queue.front().cloned() else {
                match self.tour.steps.get(self.next_step).cloned() {
                    Some(step) => {
                        self.next_step += 1;
                        self.line = step.line;
                        self.expand(step.action);
                        continue;
                    }
                    None if self.caption.is_empty() || now - self.caption_since > (reading_time(&self.caption) + 0.4) / self.speed => {
                        self.done = true;
                        break;
                    }
                    None => break,
                }
            };
            let start = *self.op_start.get_or_insert(now);
            let age = (now - start) * self.speed;
            // true when the operation is finished; `pass` ends this frame so that events stay apart
            let mut pass = false;
            let finished = match op {
                Op::Chapter(c) => {
                    self.chapter = c;
                    true
                }
                Op::HoldCaption => (now - self.caption_since) * self.speed >= reading_time(&self.caption),
                Op::Say(s) => {
                    self.log.push((now, s.clone()));
                    self.caption = s;
                    self.caption_since = now;
                    self.caption_number += 1;
                    self.highlight = None;
                    true
                }
                Op::Pause(s) => age >= s,
                Op::Tips(on) => {
                    self.tips = on;
                    true
                }
                Op::Settle => self.ripples.last().is_none_or(|(_, pressed)| now - pressed > 0.65),
                Op::Move(ref t) | Op::Carry(ref t) => match scene.point(t) {
                    Some(to) => {
                        let follow = matches!(op, Op::Move(_));
                        let m = self.motion.get_or_insert_with(|| {
                            let d = self.pointer.distance(to) as f64;
                            Motion { from: self.pointer, to, start: now, seconds: if d < 2.0 { 0.0 } else { (0.32 + d / 1500.0).clamp(0.35, 1.0) } }
                        });
                        if follow {
                            m.to = to;
                        }
                        let to = m.to;
                        let f = if m.seconds == 0.0 { 1.0 } else { ((now - m.start) * self.speed / m.seconds).min(1.0) };
                        // a slight arc looks like a hand, not like a ruler
                        let line = m.to - m.from;
                        let bow = vec2(-line.y, line.x) * 0.06 * (std::f32::consts::PI * f as f32).sin();
                        self.pointer = m.from + line * ease(f) as f32 + bow;
                        events.push(Event::PointerMoved(self.pointer));
                        pass = true;
                        if f >= 1.0 {
                            self.pointer = to;
                            self.motion = None;
                            self.aimed = follow.then(|| t.clone());
                        }
                        f >= 1.0
                    }
                    None => {
                        if age > 4.0 * self.speed.max(1.0) {
                            self.error =
                                Some(format!("{}.tour line {}: {t} is not on the screen (similar: {})", self.tour.id, self.line, scene.similar(t)));
                        }
                        pass = true;
                        false
                    }
                },
                Op::Press(button) | Op::Release(button) => {
                    let pressed = matches!(op, Op::Press(_));
                    pass = true;
                    // a list that was still scrolling has moved its rows under the pointer: follow them
                    // before the press, but never between the two presses of a double click
                    let calm = pressed && age < 1.0 && self.ripples.last().is_none_or(|(_, t)| (now - t) * self.speed > 0.5);
                    let moved = self.aimed.as_ref().filter(|_| calm).and_then(|t| scene.point(t)).filter(|to| to.distance(self.pointer) > 1.0);
                    if let Some(to) = moved {
                        self.pointer = to;
                        events.push(Event::PointerMoved(to));
                        false
                    } else {
                        if let Some(t) = self.aimed.as_ref().filter(|t| pressed && !scene.is_reached(t, self.pointer)) {
                            self.error = Some(format!("{}.tour line {}: {t} is covered or scrolled out of sight", self.tour.id, self.line));
                        }
                        events.push(Event::PointerButton { pos: self.pointer, button, pressed, modifiers: Modifiers::NONE });
                        self.pointer_down = pressed;
                        if pressed {
                            self.ripples.push((self.pointer, now));
                        }
                        true
                    }
                }
                Op::Text(text) => {
                    let n = text.chars().count();
                    let per_char = (0.045f64).min(3.6 / n.max(1) as f64);
                    let due = ((age / per_char) as usize + 1).min(n);
                    for c in text.chars().skip(self.typed).take(due - self.typed) {
                        match c {
                            '\n' => events.extend([true, false].map(|pressed| Event::Key {
                                key: Key::Enter,
                                physical_key: None,
                                pressed,
                                repeat: false,
                                modifiers: Modifiers::NONE,
                            })),
                            '\t' => events.extend([true, false].map(|pressed| Event::Key {
                                key: Key::Tab,
                                physical_key: None,
                                pressed,
                                repeat: false,
                                modifiers: Modifiers::NONE,
                            })),
                            c => events.push(Event::Text(c.to_string())),
                        }
                    }
                    self.typed = due;
                    pass = true;
                    if due >= n {
                        self.typed = 0;
                    }
                    due >= n
                }
                Op::Key(key, modifiers, pressed) => {
                    if pressed {
                        events.push(Event::ModifiersChanged(modifiers));
                    }
                    events.push(Event::Key { key, physical_key: None, pressed, repeat: false, modifiers });
                    if !pressed {
                        events.push(Event::ModifiersChanged(Modifiers::NONE));
                    }
                    pass = true;
                    true
                }
                Op::Badge(text) => {
                    self.badge = Some((text, now));
                    true
                }
                Op::Scroll(total) => {
                    let steps = 12;
                    let due = ((age / 0.6 * steps as f64) as usize + 1).min(steps);
                    for _ in self.typed..due {
                        events.push(Event::MouseWheel {
                            unit: egui::MouseWheelUnit::Point,
                            delta: Vec2::new(0.0, total / steps as f32),
                            phase: egui::TouchPhase::Move,
                            source: egui::MouseWheelSource::Unknown,
                            modifiers: Modifiers::NONE,
                        });
                    }
                    self.typed = due;
                    pass = true;
                    if due >= steps {
                        self.typed = 0;
                    }
                    due >= steps
                }
                Op::WaitIdle => {
                    pass = true;
                    !busy && now - start > 0.05
                }
                Op::Zoom(t, z) => {
                    let to = match &t {
                        Some(t) => scene.find(t).map(|r| Player::camera_on(scene.screen, r, t, z)),
                        None => Some(scene.screen),
                    };
                    match to {
                        Some(to) => {
                            (self.camera_from, self.camera_to, self.camera_start) = (self.camera, to, now);
                            self.tab_opened &= t.is_none();
                            self.zoom_target = t.map(|t| (t, z));
                            true
                        }
                        None => {
                            // a pane that lies behind its neighbour: go to its tab first, as a person would
                            let tab = t.as_ref().and_then(|t| match &t.name {
                                TargetName::Mark(m) => m.strip_prefix("pane:").map(|k| Target {
                                    name: TargetName::Mark(format!("tab:{k}")),
                                    nth: 1,
                                    within: None,
                                    at: None,
                                }),
                                TargetName::Label(_) => None,
                            });
                            if let Some(tab) = tab.filter(|tab| !self.tab_opened && scene.find(tab).is_some()) {
                                self.tab_opened = true;
                                let back = if self.camera_to == scene.screen { vec![] } else { vec![Op::Zoom(None, 1.0), Op::Pause(CAMERA_SECONDS)] };
                                let steps = [
                                    Op::Move(tab),
                                    Op::Pause(0.16),
                                    Op::Press(PointerButton::Primary),
                                    Op::Pause(0.07),
                                    Op::Release(PointerButton::Primary),
                                    Op::Pause(0.35),
                                ];
                                for op in back.into_iter().chain(steps).rev() {
                                    self.queue.push_front(op);
                                }
                                self.op_start = None;
                                break;
                            }
                            if age > 3.0 * self.speed.max(1.0) {
                                self.error =
                                    Some(format!("{}.tour line {}: cannot zoom, {} is not on the screen", self.tour.id, self.line, t.unwrap()));
                            }
                            pass = true;
                            false
                        }
                    }
                }
                Op::Mark(t) => match &t {
                    Some(target) if scene.find(target).is_none() => {
                        if age > 3.0 * self.speed.max(1.0) {
                            self.error = Some(format!(
                                "{}.tour line {}: cannot mark, {target} is not on the screen (similar: {})",
                                self.tour.id,
                                self.line,
                                scene.similar(target)
                            ));
                        }
                        pass = true;
                        false
                    }
                    _ => {
                        self.highlight = t;
                        self.highlight_since = now;
                        true
                    }
                },
                Op::Answer(a) => {
                    requests.push(Request::Answer(a));
                    true
                }
                Op::Do(c) => {
                    requests.push(Request::Do(c));
                    pass = true;
                    true
                }
            };
            if finished {
                self.queue.pop_front();
                self.op_start = None;
            }
            if pass || !finished {
                break;
            }
        }
        // the pointer rests where it is: egui needs to see it every frame after a window appeared
        if events.is_empty() {
            events.push(Event::PointerMoved(self.pointer));
        }
        requests
    }
}

// ---------------------------------------------------------------------------------- painting on top

/// Paints the pointer, click rings, highlights and key badges. `to_view` maps interface points to
/// the painter's points, so the recorder can zoom while the pointer keeps its size.
pub fn paint_marks(painter: &egui::Painter, player: &Player, to_view: &dyn Fn(Pos2) -> Pos2, size: f32) {
    let accent = Color32::from_rgb(255, 196, 61);
    if let Some(r) = player.highlight_rect {
        let age = player.highlight_age() as f32;
        let pulse = 0.5 + 0.5 * (age * 5.0).sin();
        let grow = (1.0 - (age * 4.0).min(1.0)) * 14.0;
        let r = Rect::from_min_max(to_view(r.min), to_view(r.max)).expand(4.0 + grow);
        painter.rect_stroke(r.expand(3.0), CornerRadius::same(8), Stroke::new(5.0, accent.gamma_multiply(0.12 + 0.18 * pulse)), StrokeKind::Outside);
        painter.rect_stroke(r, CornerRadius::same(6), Stroke::new(2.2, accent), StrokeKind::Outside);
    }
    for (at, since) in &player.ripples {
        let f = ((player.now - since) / 0.6) as f32;
        painter.circle_stroke(to_view(*at), size * (5.0 + 20.0 * f), Stroke::new(size * 2.4 * (1.0 - f), accent.gamma_multiply(1.0 - f)));
    }
    let tip = to_view(player.pointer);
    paint_pointer(painter, tip, player.pointer_down, size, player.cursor_icon);
}

fn paint_pointer(painter: &egui::Painter, tip: Pos2, down: bool, size: f32, icon: egui::CursorIcon) {
    let s = size * if down { 0.88 } else { 1.0 };
    let outline = Stroke::new(1.6 * s, Color32::from_rgb(20, 22, 28));
    if icon == egui::CursorIcon::Text {
        let dark = Stroke::new(3.4 * s, Color32::from_rgb(20, 22, 28));
        let light = Stroke::new(1.5 * s, Color32::WHITE);
        for stroke in [dark, light] {
            painter.line_segment([tip + vec2(0.0, -9.0) * s, tip + vec2(0.0, 9.0) * s], stroke);
            painter.line_segment([tip + vec2(-3.5, -9.0) * s, tip + vec2(3.5, -9.0) * s], stroke);
            painter.line_segment([tip + vec2(-3.5, 9.0) * s, tip + vec2(3.5, 9.0) * s], stroke);
        }
        return;
    }
    // classic arrow, split into convex parts because egui fills convex shapes
    let at = |x: f32, y: f32| tip + vec2(x, y) * s;
    let shadow = Color32::from_black_alpha(70);
    let shape = |offset: Vec2, fill: Color32| {
        for part in [
            vec![at(0.0, 0.0), at(12.6, 12.4), at(7.3, 13.0), at(3.6, 11.0)],
            vec![at(0.0, 0.0), at(3.6, 11.0), at(3.0, 13.6), at(0.0, 17.4)],
            vec![at(3.6, 11.0), at(7.3, 13.0), at(10.4, 19.9), at(7.2, 21.2), at(4.2, 14.4)],
        ] {
            painter.add(egui::Shape::convex_polygon(part.into_iter().map(|p| p + offset).collect(), fill, Stroke::NONE));
        }
    };
    shape(vec2(1.5, 2.5) * s, shadow);
    shape(Vec2::ZERO, Color32::WHITE);
    let edge = vec![at(0.0, 0.0), at(12.6, 12.4), at(7.3, 13.0), at(10.4, 19.9), at(7.2, 21.2), at(4.2, 14.4), at(0.0, 17.4)];
    painter.add(egui::Shape::closed_line(edge, outline));
}

// ---------------------------------------------------------------------------------- the application side

/// Where tutorials write their files (`saved/NAME`): never among the files of the user.
fn scratch() -> PathBuf {
    std::env::var_os("FIDUWAVE_TUTORIAL_FILES").map(PathBuf::from).unwrap_or_else(|| std::env::temp_dir().join("fiduwave-tutorials"))
}

/// Files named in a tutorial are looked up beside the program and in the working folder.
pub fn resource(path: &str) -> PathBuf {
    if let Some(name) = path.strip_prefix("saved/") {
        let path = scratch().join(name);
        let _ = std::fs::create_dir_all(path.parent().unwrap_or(&path));
        return path;
    }
    let direct = PathBuf::from(path);
    if direct.exists() {
        return direct;
    }
    if let Ok(exe) = std::env::current_exe() {
        for up in exe.ancestors().skip(1).take(8) {
            let p = up.join(path);
            if p.exists() {
                return p;
            }
        }
    }
    direct
}

impl App {
    /// Something the tutorial asks for behind the scenes.
    pub(crate) fn tour_command(&mut self, ctx: &egui::Context, c: &Command) -> Result<(), String> {
        use crate::{HelpLevel, Pane, Pipeline, Tab};
        let arg = c.argument.as_str();
        let panes = |text: &str| -> Result<Vec<Pane>, String> {
            text.split(',').map(|k| Pane::ALL.into_iter().find(|p| p.key() == k.trim()).ok_or_else(|| format!("no pane '{k}'"))).collect()
        };
        match c.verb.as_str() {
            "open" => {
                let path = resource(arg);
                self.open_recording_path(&path);
                if self.recording.is_none() {
                    return Err(format!("could not open {}: {}", path.display(), self.status));
                }
            }
            "synth" => {
                let kind = fiduwave_biosignal::demo::KINDS.iter().find(|k| k.0 == arg).ok_or_else(|| format!("no test signal '{arg}'"))?.0;
                self.synth.kind = kind;
                self.synth.options = Default::default();
                self.make_synthetic(true);
                self.history.clear();
            }
            "channel" => {
                let i = self
                    .recording
                    .as_ref()
                    .and_then(|r| r.channels.iter().position(|c| c.name == arg))
                    .ok_or_else(|| format!("no channel '{arg}'"))?;
                self.channel = i;
                self.result_gen += 1;
                if self.result.is_none() {
                    self.suit_pipeline(false);
                }
            }
            "template" => {
                self.load_template(arg).ok_or_else(|| format!("no template '{arg}'"))?;
                self.history.clear();
                self.show_start = false;
            }
            "pipeline" => {
                let path = resource(arg);
                self.set_pipeline(Pipeline::load(&path)?, Some(path));
                self.history.clear();
                self.show_start = false;
            }
            "clear" => {
                let mut p = Pipeline::default();
                p.pipeline.name = "My pipeline".into();
                self.set_pipeline(p, None);
                self.history.clear();
            }
            "tab" => {
                let t = Tab::ALL.into_iter().find(|t| t.label().eq_ignore_ascii_case(arg)).ok_or_else(|| format!("no workspace '{arg}'"))?;
                self.select_tab(t);
                self.show_start = false;
            }
            "pane" => {
                for p in panes(arg)? {
                    self.pending_show.push(p);
                }
                self.show_start = false;
            }
            "close" => {
                for p in panes(arg)? {
                    self.close_pane(p);
                }
            }
            "run" => self.start_run(),
            "select" => self.selected = (!arg.is_empty()).then(|| arg.to_string()),
            "guided" => self.guided = true,
            "expert" => self.guided = false,
            "help" => {
                self.help_level =
                    HelpLevel::all().into_iter().find(|l| l.label().eq_ignore_ascii_case(arg)).ok_or_else(|| format!("no help level '{arg}'"))?
            }
            "theme" => self.set_dark(ctx, arg != "light"),
            "floating" => self.docked = false,
            "docked" => self.docked = true,
            "fit" => self.graph.fit = true,
            "start" => self.show_start = true,
            // as if the program had been closed and opened again
            "restart" => {
                let session = self.session();
                *self = App {
                    keep_recent: false,
                    last_session: session,
                    tour: self.tour.take(),
                    scene: std::mem::take(&mut self.scene),
                    tutorials: std::mem::take(&mut self.tutorials),
                    dark: self.dark,
                    help_level: self.help_level,
                    recent: std::mem::take(&mut self.recent),
                    ..App::blank()
                };
            }
            "live" => self.live = arg != "off",
            "add" => {
                // add BLOCK [after ID] [as NAME] [key=value ...]
                let mut words = arg.split_whitespace();
                let block = words.next().ok_or("add needs a block")?;
                if fiduwave_pipeline::block(block).is_none() {
                    return Err(format!("no block '{block}'"));
                }
                let mut after: Option<String> = self.pipeline.steps.last().map(|s| s.id.clone());
                let mut name: Option<String> = None;
                let mut values: Vec<(String, String)> = Vec::new();
                while let Some(w) = words.next() {
                    match w {
                        "after" => after = words.next().map(|s| s.to_string()),
                        "as" => name = words.next().map(|s| s.to_string()),
                        w => {
                            let (k, v) = w.split_once('=').ok_or_else(|| format!("unexpected '{w}'"))?;
                            values.push((k.to_string(), v.replace('~', " ")));
                        }
                    }
                }
                // a tutorial says exactly where a step goes: the others keep their connections
                let wires: Vec<(String, String)> = self.pipeline.steps.iter().map(|s| (s.id.clone(), s.input.clone())).collect();
                let mut id = self.pipeline.add_step(block, after.as_deref());
                for (step, input) in wires {
                    if let Some(s) = self.pipeline.step_mut(&step) {
                        s.input = input;
                    }
                }
                // the steps are drawn in the order in which the tutorial names them
                if let Some(i) = self.pipeline.steps.iter().position(|s| s.id == id) {
                    let step = self.pipeline.steps.remove(i);
                    self.pipeline.steps.push(step);
                }
                if let Some(n) = name {
                    self.rename_step(&id, &n);
                    id = n;
                }
                for (k, v) in values {
                    self.tour_set(&id, &k, &v)?;
                }
                self.graph.needs_layout = true;
                self.graph.positions.clear();
                self.touch();
                self.show_start = false;
            }
            "set" => {
                let (place, value) = arg.split_once('=').ok_or("set needs NODE.PARAM=VALUE")?;
                let (node, param) = place.trim().split_once('.').ok_or("set needs NODE.PARAM=VALUE")?;
                self.tour_set(node, param, value.trim())?;
                self.touch();
            }
            "target" => self.pipeline.pipeline.target = Some(arg.to_string()),
            "code" => {
                // \n is a new line, and \\n the two characters that a format text needs
                self.console.editor = arg.replace("\\\\", "\u{0}").replace("\\n", "\n").replace('\u{0}', "\\");
                self.console.editor_path = None;
            }
            "script" => {
                let path = resource(arg);
                self.console.editor = std::fs::read_to_string(&path).map_err(|e| format!("{}: {e}", path.display()))?;
                self.console.editor_path = Some(path);
            }
            "focus" => self.console.focus_input = true,
            // view FROM TO: the part of the timeline that is shown, in seconds
            "view" => {
                let v: Vec<f64> = arg.split_whitespace().filter_map(|x| x.parse().ok()).collect();
                let [a, b] = v[..] else { return Err("view needs FROM and TO in seconds".into()) };
                self.timeline_go = Some(crate::timeline::Go::Range(a, b));
            }
            "conclusion" => {
                let parts: Vec<&str> = arg.split_whitespace().collect();
                let [output, op, value] = parts[..] else { return Err("conclusion needs OUTPUT OPERATOR VALUE".into()) };
                self.pipeline.conclusion =
                    Some(fiduwave_pipeline::Conclusion { output: output.into(), op: op.into(), value: value.parse().map_err(|_| "not a number")? });
            }
            other => return Err(format!("unknown command '{other}'")),
        }
        Ok(())
    }

    fn tour_set(&mut self, node: &str, param: &str, value: &str) -> Result<(), String> {
        use fiduwave_signal_model::ParamValue;
        let step = self.pipeline.step_mut(node).ok_or_else(|| format!("no node '{node}'"))?;
        let def = fiduwave_pipeline::block(&step.block).and_then(|b| b.param(param)).ok_or_else(|| format!("{node} has no setting '{param}'"))?;
        let v = match &def.default {
            ParamValue::Bool(_) => ParamValue::Bool(value == "true" || value == "on"),
            ParamValue::Int(_) => ParamValue::Int(value.parse().map_err(|_| format!("{param}: '{value}' is not a whole number"))?),
            ParamValue::Float(_) => ParamValue::Float(value.parse().map_err(|_| format!("{param}: '{value}' is not a number"))?),
            // the program may have been started from any folder
            ParamValue::Str(_) if def.kind == fiduwave_pipeline::ParamKind::Path => ParamValue::Str(resource(value).display().to_string()),
            ParamValue::Str(_) => ParamValue::Str(value.to_string()),
        };
        step.params.insert(param.to_string(), v);
        Ok(())
    }

    fn tour_requests(&mut self, ctx: &egui::Context, requests: Vec<Request>) {
        for r in requests {
            match r {
                Request::Answer(a) => dialogs::answer(resource(&a)),
                Request::Do(c) => {
                    if let Err(e) = self.tour_command(ctx, &c) {
                        if let Some(p) = &mut self.tour {
                            p.error = Some(format!("{}: {} {}: {e}", p.tour.id, c.verb, c.argument));
                        }
                    }
                }
            }
        }
    }

    pub(crate) fn is_working(&self) -> bool {
        self.busy.is_some() || self.console.is_running()
    }

    /// Feed the events of the running tutorial into this frame.
    pub(crate) fn tour_input(&mut self, ctx: &egui::Context, now: f64, events: &mut Vec<Event>) {
        let Some(mut player) = self.tour.take() else {
            crate::help_ui::keep_quiet(ctx, self.help_level == fiduwave_help::HelpLevel::Off);
            return;
        };
        let busy = self.is_working();
        let requests = player.advance(now, &self.scene, busy, events);
        crate::help_ui::keep_quiet(ctx, !player.tips);
        self.tour = Some(player);
        self.tour_requests(ctx, requests);
    }
}

// ---------------------------------------------------------------------------------- without a window

/// What one frame of the interface would draw.
pub struct StageFrame {
    pub primitives: Vec<egui::ClippedPrimitive>,
    pub textures: egui::TexturesDelta,
}

/// The real interface without a window: input goes in, meshes come out.
pub struct Stage {
    ctx: egui::Context,
    app: App,
    size: Vec2,
    pixels_per_point: f32,
    pub time: f64,
    clock: f64,
    /// Texture changes of frames that were not painted.
    pending: egui::TexturesDelta,
    /// Steps that did not run and script errors, collected while a tutorial plays.
    pub troubles: Vec<String>,
    seen_result: u64,
    seen_lines: usize,
    seen_status: String,
}

impl Drop for Stage {
    fn drop(&mut self) {
        self.pending.clear();
    }
}

impl Stage {
    pub fn new(size: Vec2, pixels_per_point: f32) -> Stage {
        let ctx = egui::Context::default();
        ctx.enable_accesskit();
        dialogs::set_scripted(true);
        Scene::activate(&ctx, true);
        crate::theme::prepare(&ctx);
        let mut app = App::blank();
        app.keep_recent = false;
        app.recent.clear();
        Stage {
            ctx,
            app,
            size,
            pixels_per_point,
            time: 0.0,
            clock: 0.0,
            pending: Default::default(),
            troubles: Vec::new(),
            seen_result: 0,
            seen_lines: 0,
            seen_status: String::new(),
        }
    }

    pub fn context(&self) -> &egui::Context {
        &self.ctx
    }

    pub fn scene(&self) -> &Scene {
        &self.app.scene
    }

    pub fn player(&self) -> Option<&Player> {
        self.app.tour.as_deref()
    }

    pub fn is_working(&self) -> bool {
        self.app.is_working()
    }

    #[cfg(test)]
    pub(crate) fn app(&mut self) -> &mut App {
        &mut self.app
    }

    pub fn status(&self) -> &str {
        &self.app.status
    }

    /// Carry out a set-up command such as `open FILE` and wait for background work.
    pub fn command(&mut self, c: &Command) -> Result<(), String> {
        let ctx = self.ctx.clone();
        self.app.tour_command(&ctx, c)?;
        self.settle();
        Ok(())
    }

    /// Draw a few frames until layout is stable and background work is done.
    pub fn settle(&mut self) {
        for _ in 0..4 {
            self.pass(1.0 / 30.0, Vec::new());
        }
        while self.app.is_working() {
            std::thread::sleep(std::time::Duration::from_millis(4));
            self.pass(1.0 / 240.0, Vec::new());
        }
        for _ in 0..4 {
            self.pass(1.0 / 30.0, Vec::new());
        }
    }

    /// Prepare the set-up of a tutorial and start it.
    pub fn play(&mut self, tour: &Tour, speed: f64) -> Result<(), String> {
        for c in &tour.setup {
            self.command(c).map_err(|e| format!("{}: set-up '{} {}': {e}", tour.id, c.verb, c.argument))?;
        }
        self.settle();
        self.time = 0.0;
        self.app.tour = Some(Box::new(Player::new(tour, Rect::from_min_size(Pos2::ZERO, self.size), speed)));
        Ok(())
    }

    /// One frame of the interface with extra input events.
    pub fn frame(&mut self, dt: f64, events: Vec<Event>) -> StageFrame {
        let (shapes, pixels_per_point) = self.pass(dt, events);
        StageFrame { primitives: self.ctx.tessellate(shapes, pixels_per_point), textures: std::mem::take(&mut self.pending) }
    }

    /// One frame that is not painted.
    pub fn pass(&mut self, dt: f64, mut events: Vec<Event>) -> (Vec<egui::epaint::ClippedShape>, f32) {
        self.time += dt;
        self.clock += dt;
        let ctx = self.ctx.clone();
        self.app.tour_input(&ctx, self.time, &mut events);
        let viewport = egui::ViewportInfo { native_pixels_per_point: Some(self.pixels_per_point), focused: Some(true), ..Default::default() };
        let raw = egui::RawInput {
            screen_rect: Some(Rect::from_min_size(Pos2::ZERO, self.size)),
            time: Some(self.clock),
            predicted_dt: dt.max(1.0 / 60.0) as f32,
            max_texture_side: Some(8192),
            events,
            focused: true,
            viewports: std::iter::once((egui::ViewportId::ROOT, viewport)).collect(),
            ..Default::default()
        };
        let mut output = ctx.run_ui(raw, |ui| self.app.draw(ui));
        self.app.scene.harvest(&ctx, &output);
        if let Some(p) = &mut self.app.tour {
            p.cursor_icon = output.platform_output.cursor_icon;
        }
        self.pending.append(std::mem::take(&mut output.textures_delta));
        self.note_troubles();
        (std::mem::take(&mut output.shapes), output.pixels_per_point)
    }

    fn note_troubles(&mut self) {
        use crate::{StepStatus, console_ui::LineKind};
        if self.app.result_gen != self.seen_result {
            self.seen_result = self.app.result_gen;
            // every number that is shown must be explained somewhere
            let help = fiduwave_help::HelpRegistry::builtin();
            let unexplained = self
                .app
                .result
                .iter()
                .flat_map(|r| &r.record.steps)
                .flat_map(|s| s.scalars.iter().map(move |(k, v)| (s, k, v)))
                .filter(|(_, _, v)| help.get(&v.help_id).is_none());
            for (s, name, v) in unexplained {
                self.troubles.push(format!("step {}: no help text for the number {name} ({})", s.step_id, v.help_id));
            }
            for s in self.app.result.iter().flat_map(|r| &r.record.steps) {
                match &s.status {
                    StepStatus::Failed(why) | StepStatus::Refused(why) | StepStatus::Skipped(why) => {
                        self.troubles.push(format!("step {}: {why}", s.step_id))
                    }
                    StepStatus::Blocked => self.troubles.push(format!("step {} is blocked: {}", s.step_id, self.app.status)),
                    StepStatus::Ok | StepStatus::Disabled => {}
                }
            }
        }
        let lines = &self.app.console.lines;
        for l in lines.iter().skip(self.seen_lines.min(lines.len())).filter(|l| l.kind == LineKind::Error) {
            self.troubles.push(format!("script: {}", l.text));
        }
        self.seen_lines = lines.len();
        // a run that could not start leaves the old result, but says so in the status line
        if self.app.status != self.seen_status {
            self.seen_status.clone_from(&self.app.status);
            if self.seen_status.contains("failed") {
                self.troubles.push(self.seen_status.clone());
            }
        }
    }
}
