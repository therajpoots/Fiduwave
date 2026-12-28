//! Help > Tutorials: every tutorial of the website, playable live in the real interface. While one
//! plays, the user's own work is put aside untouched; it comes back at the end.

use crate::help_ui::attach_plain;
use crate::theme::{self, Icon};
use crate::tour::{Player, Scene, paint_marks};
use crate::{App, dialogs};
use egui::{Align2, Color32, CornerRadius, Event, FontId, Key, PointerButton, Pos2, Rect, RichText, Stroke, pos2, vec2};
use fiduwave_tour::{Command, SPEEDS, TEMPO, Tour, tours};
use std::collections::VecDeque;

pub(crate) struct Tutorials {
    pub open: bool,
    pub search: String,
    pub chosen: Option<String>,
    /// One of [`SPEEDS`].
    pub speed: f64,
    /// So many seconds the clock of the interface is ahead of the real one. While a tutorial plays,
    /// everything runs faster, also the lists and the help boxes; it must never go back.
    ahead: f64,
    live: Option<Live>,
}

impl Default for Tutorials {
    fn default() -> Self {
        Tutorials { open: false, search: String::new(), chosen: None, speed: 1.0, ahead: 0.0, live: None }
    }
}

/// "1.5x"
fn speed_name(speed: f64) -> String {
    format!("{speed}x")
}

/// The next faster or slower speed.
fn next_speed(speed: f64, faster: bool) -> f64 {
    let next = if faster { SPEEDS.iter().find(|s| **s > speed + 1e-9) } else { SPEEDS.iter().rev().find(|s| **s < speed - 1e-9) };
    next.copied().unwrap_or(speed)
}

/// A tutorial that plays in the user's window.
struct Live {
    /// The user's work, exactly as it was.
    saved: Box<App>,
    tour: Tour,
    setup: VecDeque<Command>,
    clock: f64,
    last: Option<f64>,
    paused: bool,
    stop: bool,
    pointer: Pos2,
    pause_button: Rect,
    stop_button: Rect,
    slower_button: Rect,
    faster_button: Rect,
    /// Screen readers may have switched the accessibility tree on before.
    tree_was_on: bool,
}

impl App {
    pub(crate) fn tutorials_window(&mut self, ctx: &egui::Context) {
        if !self.tutorials.open {
            return;
        }
        let level = self.help_level;
        let dark = self.dark;
        let p = theme::palette(dark);
        let mut open = true;
        let mut play: Option<&'static Tour> = None;
        let size = ctx.content_rect().size();
        egui::Window::new("Tutorials")
            .open(&mut open)
            .default_size(vec2(860.0f32.min(size.x - 80.0), 520.0f32.min(size.y - 120.0)))
            .default_pos(ctx.content_rect().center() - vec2(430.0f32.min(size.x / 2.0 - 40.0), 260.0f32.min(size.y / 2.0 - 60.0)))
            .collapsible(false)
            .show(ctx, |ui| {
                crate::tour::mark(ui.ctx(), || "tutorials".into(), ui.clip_rect());
                ui.label(
                    RichText::new("Each tutorial plays in this window with real clicks. Your own work is put aside and comes back afterwards.")
                        .color(p.text_weak),
                );
                let r = ui.add(
                    egui::TextEdit::singleline(&mut self.tutorials.search)
                        .hint_text(format!("{}  Search tutorials (filter, HRV, script, ...)", Icon::Search.text()))
                        .desired_width(f32::INFINITY),
                );
                attach_plain(r, "control.tutorials", level, &mut self.focus);
                let needle = self.tutorials.search.trim().to_lowercase();
                let hit = |t: &Tour| {
                    needle.is_empty()
                        || [&t.title, &t.summary, &t.group].iter().any(|s| s.to_lowercase().contains(&needle))
                        || t.learn.iter().chain(&t.blocks).any(|s| s.to_lowercase().contains(&needle))
                };
                ui.add_space(4.0);
                let height = ui.available_height().max(200.0);
                ui.horizontal_top(|ui| {
                    ui.vertical(|ui| {
                        ui.set_width(300.0);
                        ui.set_height(height);
                        egui::ScrollArea::vertical().id_salt("tutorial-list").auto_shrink([false, false]).show(ui, |ui| {
                            let mut group = "";
                            for t in tours().iter().filter(|t| !t.terminal && hit(t)) {
                                if t.group != group {
                                    group = &t.group;
                                    ui.add_space(6.0);
                                    ui.label(RichText::new(group.to_uppercase()).small().color(p.accent));
                                }
                                let on = self.tutorials.chosen.as_deref() == Some(t.id.as_str());
                                let r = ui.selectable_label(on, &t.title);
                                if attach_plain(r, "control.tutorials", level, &mut self.focus).clicked() {
                                    self.tutorials.chosen = Some(t.id.clone());
                                }
                            }
                        });
                    });
                    ui.separator();
                    ui.vertical(|ui| {
                        ui.set_height(height);
                        let chosen =
                            self.tutorials.chosen.as_deref().and_then(fiduwave_tour::tour).or_else(|| tours().iter().find(|t| !t.terminal && hit(t)));
                        let Some(t) = chosen else {
                            ui.label("No tutorial matches this search.");
                            return;
                        };
                        ui.label(theme::semibold(&t.title, 18.0));
                        ui.label(
                            RichText::new(format!(
                                "{}  |  {}  |  {} steps",
                                t.group,
                                t.level,
                                t.steps.iter().filter(|s| matches!(s.action, fiduwave_tour::Action::Say(_))).count()
                            ))
                            .small()
                            .color(p.text_muted),
                        );
                        ui.label(&t.summary);
                        ui.add_space(4.0);
                        ui.horizontal(|ui| {
                            let r = theme::primary_button(ui, Icon::Play, "Show me", !self.is_working(), dark);
                            if attach_plain(r, "control.tutorial_play", level, &mut self.focus).clicked() {
                                play = Some(t);
                            }
                            ui.add_space(8.0);
                            ui.label(RichText::new("Speed").small().color(p.text_weak));
                            for s in SPEEDS {
                                let r = ui.selectable_label(self.tutorials.speed == s, speed_name(s));
                                if attach_plain(r, "control.tutorial_speed", level, &mut self.focus).clicked() {
                                    self.tutorials.speed = s;
                                }
                            }
                        });
                        ui.label(RichText::new("While it plays: Esc stops, Space pauses, + and - change the speed").small().color(p.text_muted));
                        ui.add_space(4.0);
                        egui::ScrollArea::vertical().id_salt("tutorial-steps").auto_shrink([false, false]).show(ui, |ui| {
                            for item in &t.learn {
                                ui.horizontal_wrapped(|ui| {
                                    ui.label(RichText::new(Icon::Check.text()).color(p.success));
                                    ui.label(item);
                                });
                            }
                            let mut n = 0;
                            for (chapter, says) in t.chapters() {
                                ui.add_space(6.0);
                                ui.label(theme::semibold(chapter, 13.5).color(p.accent));
                                for (say, notes) in says {
                                    n += 1;
                                    ui.label(format!("{n}. {say}"));
                                    for note in notes {
                                        ui.label(RichText::new(note).small().color(p.text_weak));
                                    }
                                }
                            }
                        });
                    });
                });
            });
        self.tutorials.open = open;
        if let Some(t) = play {
            self.start_live_tour(ctx, t);
        }
    }

    fn start_live_tour(&mut self, ctx: &egui::Context, tour: &Tour) {
        let mut saved = Box::new(std::mem::replace(self, App::blank()));
        // the look stays; everything else starts fresh
        self.set_dark(ctx, saved.dark);
        self.help_level = saved.help_level;
        self.keep_recent = false;
        self.tutorials = std::mem::take(&mut saved.tutorials);
        self.tutorials.open = false;
        self.tutorials.live = Some(Live {
            saved,
            tour: tour.clone(),
            setup: tour.setup.iter().cloned().collect(),
            clock: 0.0,
            last: None,
            paused: false,
            stop: false,
            pointer: Pos2::ZERO,
            pause_button: Rect::NOTHING,
            stop_button: Rect::NOTHING,
            slower_button: Rect::NOTHING,
            faster_button: Rect::NOTHING,
            tree_was_on: false,
        });
        dialogs::set_scripted(true);
        Scene::activate(ctx, true);
        egui::Popup::close_all(ctx);
        ctx.enable_accesskit();
    }

    /// The program closes while a tutorial plays: what counts is the user's own work.
    pub(crate) fn leave_live_tour(&mut self) {
        if let Some(live) = self.tutorials.live.take() {
            *self = *live.saved;
        }
    }

    fn end_live_tour(&mut self, ctx: &egui::Context) {
        let Some(live) = self.tutorials.live.take() else { return };
        self.console.cancel.store(true, std::sync::atomic::Ordering::SeqCst);
        let mut tutorials = std::mem::take(&mut self.tutorials);
        tutorials.open = true;
        tutorials.chosen = Some(live.tour.id.clone());
        *self = *live.saved;
        self.tutorials = tutorials;
        // the window still carries the title of the tutorial
        self.title.clear();
        self.set_dark(ctx, self.dark);
        dialogs::set_scripted(false);
        Scene::activate(ctx, false);
        egui::Popup::close_all(ctx);
        if !live.tree_was_on {
            ctx.disable_accesskit();
        }
    }

    pub(crate) fn live_tour_input(&mut self, ctx: &egui::Context, raw: &mut egui::RawInput) {
        let time = raw.time.unwrap_or(0.0);
        raw.time = raw.time.map(|t| t + self.tutorials.ahead);
        if self.tutorials.live.is_none() {
            return;
        }
        let real = std::mem::take(&mut raw.events);
        let busy = self.is_working();
        let live = self.tutorials.live.as_mut().unwrap();
        for e in &real {
            match e {
                Event::PointerMoved(p) => live.pointer = *p,
                Event::PointerButton { pos, button: PointerButton::Primary, pressed: true, .. } => {
                    if live.pause_button.contains(*pos) {
                        live.paused = !live.paused;
                    } else if live.stop_button.contains(*pos) {
                        live.stop = true;
                    } else if live.slower_button.contains(*pos) || live.faster_button.contains(*pos) {
                        self.tutorials.speed = next_speed(self.tutorials.speed, live.faster_button.contains(*pos));
                    }
                }
                Event::Key { key: Key::Escape, pressed: true, .. } => live.stop = true,
                Event::Key { key: Key::Space, pressed: true, repeat: false, .. } => live.paused = !live.paused,
                Event::Key { key: Key::Plus | Key::Equals, pressed: true, .. } => self.tutorials.speed = next_speed(self.tutorials.speed, true),
                Event::Key { key: Key::Minus, pressed: true, .. } => self.tutorials.speed = next_speed(self.tutorials.speed, false),
                _ => {}
            }
        }
        // window changes still have to reach the interface
        raw.events.extend(real.into_iter().filter(|e| matches!(e, Event::WindowFocused(_))));
        let mut dt = live.last.map(|t| (time - t).clamp(0.0, 0.1)).unwrap_or(0.0);
        live.last = Some(time);
        ctx.request_repaint();
        if live.stop {
            self.end_live_tour(ctx);
            return;
        }
        if live.paused {
            if let Some(p) = &self.tour {
                raw.events.push(Event::PointerMoved(p.pointer));
            }
            return;
        }
        // the set-up runs before the first step, one command per frame
        if self.tour.is_none() {
            if busy {
                return;
            }
            match live.setup.pop_front() {
                Some(c) => {
                    if let Err(e) = self.tour_command(ctx, &c) {
                        let text = format!("The tutorial could not start: {} {}: {e}", c.verb, c.argument);
                        self.end_live_tour(ctx);
                        self.problem(text);
                    }
                }
                None => {
                    let player = Player::new(&live.tour, ctx.content_rect(), 1.0);
                    self.tour = Some(Box::new(player));
                }
            }
            return;
        }
        let real_dt = dt;
        dt *= TEMPO * self.tutorials.speed;
        if self.tour.as_ref().is_some_and(|p| p.is_clicking()) {
            dt = dt.min(0.03);
        }
        self.tutorials.ahead += dt - real_dt;
        raw.time = raw.time.map(|t| t + dt - real_dt);
        live.clock += dt;
        let clock = live.clock;
        self.tour_input(ctx, clock, &mut raw.events);
        let outcome = self.tour.as_ref().map(|p| (p.done, p.error.clone()));
        if let Some((done, error)) = outcome {
            if done || error.is_some() {
                self.end_live_tour(ctx);
                if let Some(e) = error {
                    self.problem(format!("The tutorial stopped: {e}"));
                }
            }
        }
    }

    /// The pointer, the caption and the controls of a live tutorial.
    pub(crate) fn tour_overlay(&mut self, ctx: &egui::Context) {
        let Some(live) = self.tutorials.live.as_mut() else { return };
        let Some(player) = self.tour.as_deref() else { return };
        let painter = ctx.layer_painter(egui::LayerId::new(egui::Order::Debug, egui::Id::unique("live-tour")));
        let p = theme::palette(true);
        paint_marks(&painter, player, &|q| q, 1.0);
        let screen = ctx.content_rect();
        let width = 960.0f32.min(screen.width() - 40.0);
        let caption = painter.layout(player.caption.clone(), FontId::proportional(16.0), Color32::WHITE, width - 350.0);
        let height = (caption.size().y + 40.0).max(64.0);
        let card = Rect::from_min_size(pos2(screen.center().x - width / 2.0, screen.max.y - height - 44.0), vec2(width, height));
        painter.rect_filled(card.translate(vec2(0.0, 4.0)).expand(2.0), CornerRadius::same(12), Color32::from_black_alpha(90));
        painter.rect_filled(card, CornerRadius::same(10), Color32::from_rgb(17, 20, 28));
        painter.rect_stroke(card, CornerRadius::same(10), Stroke::new(1.5, p.accent), egui::StrokeKind::Inside);
        let title = if player.chapter.is_empty() { &player.tour.title } else { &player.chapter };
        painter.text(card.min + vec2(18.0, 12.0), Align2::LEFT_TOP, title.to_uppercase(), FontId::proportional(11.0), p.accent);
        painter.galley(card.min + vec2(18.0, 28.0), caption, Color32::WHITE);
        let button = |right: f32, width: f32, label: &str, fill: Color32, usable: bool| {
            let r = Rect::from_min_size(pos2(card.max.x - right, card.center().y - 14.0), vec2(width, 28.0));
            let over = usable && r.contains(live.pointer);
            painter.rect_filled(r, CornerRadius::same(6), if over { fill.gamma_multiply(1.3) } else { fill });
            painter.text(r.center(), Align2::CENTER_CENTER, label, FontId::proportional(13.0), if usable { Color32::WHITE } else { p.text_muted });
            r
        };
        let speed = self.tutorials.speed;
        live.slower_button = button(294.0, 26.0, "-", p.accent_soft, speed > SPEEDS[0]);
        painter.text(pos2(card.max.x - 245.0, card.center().y), Align2::CENTER_CENTER, speed_name(speed), FontId::proportional(13.0), Color32::WHITE);
        live.faster_button = button(222.0, 26.0, "+", p.accent_soft, speed < SPEEDS[SPEEDS.len() - 1]);
        live.pause_button = button(184.0, 82.0, if live.paused { "Continue" } else { "Pause" }, p.accent_soft, true);
        live.stop_button = button(94.0, 82.0, "Stop", Color32::from_rgb(110, 48, 52), true);
        painter.text(
            pos2(card.max.x - 14.0, card.min.y + 6.0),
            Align2::RIGHT_TOP,
            format!("{} / {}", player.caption_number, player.caption_count),
            FontId::proportional(10.5),
            p.text_muted,
        );
        let bar = Rect::from_min_size(pos2(card.min.x + 10.0, card.max.y - 4.0), vec2((card.width() - 20.0) * player.progress(), 2.0));
        painter.rect_filled(bar, 0.0, p.accent);
    }

    /// Start a tutorial by id as "Show me" does (used by the tests).
    #[cfg(test)]
    pub(crate) fn play_live_for_test(&mut self, ctx: &egui::Context, id: &str) {
        self.start_live_tour(ctx, fiduwave_tour::tour(id).expect("tutorial"));
    }

    #[cfg(test)]
    pub(crate) fn live_is_playing(&self) -> bool {
        self.tutorials.live.is_some()
    }
}
