//! What the program tells by itself: a notice when something did not work, the frame around the window
//! while a file hovers over it, the list of keyboard shortcuts, and what a pane says while it has
//! nothing to show.

use crate::App;
use crate::help_ui::attach_plain;
use crate::theme::{self, Icon};
use egui::{Align2, Color32, CornerRadius, FontId, Id, LayerId, Margin, Order, Rect, RichText, Stroke, Vec2, vec2};

/// Something that did not work, shown over the workspace for some seconds.
pub(crate) struct Notice {
    text: String,
    /// When it goes away; known once it has been drawn.
    until: Option<f64>,
}

/// Every keyboard shortcut and mouse gesture, by place.
const SHORTCUTS: &[(&str, &[(&str, &str)])] = &[
    (
        "Everywhere",
        &[
            ("F5", "run the pipeline"),
            ("Shift+F5", "stop what is running"),
            ("Ctrl+O", "open a recording"),
            ("Ctrl+S", "save the pipeline, or the script while you write in it"),
            ("Ctrl+Shift+S", "save the pipeline under a new name"),
            ("Ctrl+Z  Ctrl+Y", "undo and redo"),
            ("Ctrl+plus  Ctrl+minus", "larger and smaller text; Ctrl+0 is the normal size"),
            ("F1", "tutorials"),
            ("Esc", "close the open window, menu or list"),
        ],
    ),
    (
        "Node editor",
        &[
            ("Double-click a node", "all of its options"),
            ("Double-click the canvas", "add a node by typing its name"),
            ("Drag from a port", "connect two nodes"),
            ("Drop a block on a wire", "put it in between"),
            ("Ctrl+F", "search the node library"),
            ("Ctrl+D", "a copy of the chosen node"),
            ("Del", "remove the chosen node"),
            ("Scroll, drag the canvas", "zoom and move"),
        ],
    ),
    (
        "Timeline, with the pointer over it",
        &[
            ("Scroll, drag", "zoom and move"),
            ("Left  Right", "a step back or forward"),
            ("Page up  Page down", "a whole page back or forward"),
            ("Home  End", "the start and the end"),
            ("Plus  Minus", "closer and wider"),
            ("Double-click", "the whole recording"),
        ],
    ),
    (
        "Commands and scripts",
        &[
            ("Enter", "run the command; Shift+Enter starts a new line"),
            ("Tab", "complete the name of a function or variable"),
            ("Up  Down", "former commands"),
            ("F9", "run the script, or the part of it that is selected"),
        ],
    ),
];

impl App {
    /// Something did not work: say so where it is seen, and keep it in the status line.
    pub(crate) fn problem(&mut self, text: impl Into<String>) {
        self.status = text.into();
        self.notice = Some(Notice { text: self.status.clone(), until: None });
    }

    pub(crate) fn notice_window(&mut self, ctx: &egui::Context) {
        let Some(notice) = &mut self.notice else { return };
        let now = ctx.input(|i| i.time);
        // long texts take longer to read
        let until = *notice.until.get_or_insert(now + 5.0 + 0.05 * notice.text.len() as f64);
        let p = theme::palette(self.dark);
        let level = self.help_level;
        let focus = &mut self.focus;
        let mut close = false;
        let shown = egui::Area::new(Id::unique("notice")).order(Order::Foreground).anchor(Align2::CENTER_BOTTOM, vec2(0.0, -46.0)).show(ctx, |ui| {
            egui::Frame::new()
                .fill(p.bg_panel)
                .stroke(Stroke::new(1.0, p.danger))
                .corner_radius(CornerRadius::same(8))
                .inner_margin(Margin::symmetric(12, 8))
                .shadow(ui.visuals().window_shadow)
                .show(ui, |ui| {
                    ui.horizontal(|ui| {
                        ui.label(RichText::new(Icon::Warning.text()).size(17.0).color(p.danger));
                        ui.scope(|ui| {
                            ui.set_max_width(560.0f32.min(ui.ctx().content_rect().width() - 160.0));
                            ui.add(egui::Label::new(RichText::new(&notice.text).color(p.text)).wrap());
                        });
                        close = attach_plain(theme::icon_button(ui, Icon::Cancel, "Close the notice", true), "control.close_window", level, focus)
                            .clicked();
                    });
                });
        });
        // it stays while somebody reads it
        if shown.response.contains_pointer() {
            notice.until = Some(until.max(now + 2.0));
        }
        if close || now > until {
            self.notice = None;
        } else {
            ctx.request_repaint_after(std::time::Duration::from_secs_f64((until - now).clamp(0.05, 1.0)));
        }
    }

    /// While a file hovers over the window: what will happen when it is let go.
    pub(crate) fn drop_overlay(&self, ctx: &egui::Context) {
        let names: Vec<String> = ctx.input(|i| {
            i.raw
                .hovered_files
                .iter()
                .map(|f| f.path.as_ref().and_then(|p| p.file_name()).map(|n| n.to_string_lossy().to_string()).unwrap_or_default())
                .collect()
        });
        let Some(name) = names.first() else { return };
        let p = theme::palette(self.dark);
        let painter = ctx.layer_painter(LayerId::new(Order::Foreground, Id::unique("drop-overlay")));
        let screen = ctx.content_rect();
        painter.rect_filled(screen, 0.0, Color32::from_black_alpha(if self.dark { 150 } else { 90 }));
        painter.rect_stroke(screen.shrink(10.0), CornerRadius::same(10), Stroke::new(2.5, p.accent), egui::StrokeKind::Inside);
        let card = Rect::from_center_size(screen.center(), vec2(460.0, 128.0));
        painter.rect_filled(card, CornerRadius::same(10), p.bg_panel);
        painter.rect_stroke(card, CornerRadius::same(10), Stroke::new(1.0, p.border_strong), egui::StrokeKind::Inside);
        let action = match name.rsplit('.').next().map(|e| e.to_lowercase()).as_deref() {
            Some("toml") => "Let go to load the pipeline",
            Some("m") => "Let go to open the script",
            _ => "Let go to open the recording",
        };
        painter.text(card.center_top() + vec2(0.0, 32.0), Align2::CENTER_CENTER, Icon::Import.text(), FontId::proportional(24.0), p.accent);
        painter.text(
            card.center() + vec2(0.0, 6.0),
            Align2::CENTER_CENTER,
            action,
            FontId::new(17.0, egui::FontFamily::Name(theme::SEMIBOLD.into())),
            p.text,
        );
        painter.text(card.center() + vec2(0.0, 34.0), Align2::CENTER_CENTER, name, FontId::proportional(13.0), p.text_weak);
    }

    pub(crate) fn shortcuts_window(&mut self, ctx: &egui::Context) {
        if !self.shortcuts_open {
            return;
        }
        let p = theme::palette(self.dark);
        let mut open = true;
        egui::Window::new("Keyboard and mouse").open(&mut open).resizable(false).collapsible(false).anchor(Align2::CENTER_CENTER, Vec2::ZERO).show(
            ctx,
            |ui| {
                ui.set_width(860.0);
                ui.horizontal_top(|ui| {
                    for half in SHORTCUTS.chunks(2) {
                        ui.vertical(|ui| {
                            ui.set_width(424.0);
                            for (place, rows) in half {
                                theme::section(ui, place, self.dark);
                                egui::Grid::new(*place).num_columns(2).min_col_width(150.0).spacing([14.0, 5.0]).show(ui, |ui| {
                                    for (keys, what) in *rows {
                                        ui.label(theme::semibold(*keys, 13.0).color(p.accent));
                                        ui.scope(|ui| {
                                            ui.set_max_width(250.0);
                                            ui.add(egui::Label::new(*what).wrap());
                                        });
                                        ui.end_row();
                                    }
                                });
                                ui.add_space(8.0);
                            }
                        });
                    }
                });
                if attach_plain(ui.button("Close"), "control.close_window", self.help_level, &mut self.focus).clicked() {
                    self.shortcuts_open = false;
                }
            },
        );
        if !open || self.escape_closes(ctx) {
            self.shortcuts_open = false;
        }
    }

    /// What a pane says while it has nothing to show, with the button that changes that: without a
    /// recording the ways to get one, without a result the Run button.
    pub(crate) fn nothing_yet(&mut self, ui: &mut egui::Ui, icon: Icon, text: &str, help: &str) {
        let p = theme::palette(self.dark);
        let level = self.help_level;
        let dark = self.dark;
        let height = ui.available_height();
        let width = (ui.available_width() - 24.0).clamp(80.0, 420.0);
        let small = height < 170.0;
        ui.vertical_centered(|ui| {
            ui.set_max_width(ui.available_width());
            ui.add_space(if small { 6.0 } else { (height * 0.5 - 90.0).clamp(12.0, 220.0) });
            if !small {
                ui.label(RichText::new(icon.text()).size(30.0).color(p.text_muted));
            }
            let r = ui.scope(|ui| {
                ui.set_max_width(width);
                ui.add(egui::Label::new(RichText::new(text).color(p.text_weak)).wrap())
            });
            attach_plain(r.inner, help, level, &mut self.focus);
            ui.add_space(6.0);
            if self.recording.is_none() {
                let r = theme::primary_button(ui, Icon::Open, "Open a recording", true, dark);
                if attach_plain(r, "control.import", level, &mut self.focus).clicked() {
                    self.import_dialog();
                }
                let r = ui.add(egui::Button::new(RichText::new(Icon::Waveform.with("Make a test signal")).size(13.0)).frame_when_inactive(false));
                if attach_plain(r, "control.synthetic", level, &mut self.focus).clicked() {
                    self.synth.open = true;
                }
            } else if self.result.is_none() {
                let r = theme::primary_button(ui, Icon::Play, "Run the pipeline", self.busy.is_none() && !self.pipeline.steps.is_empty(), dark);
                if attach_plain(r, "control.run", level, &mut self.focus).clicked() {
                    self.start_run();
                }
            }
        });
    }

    /// The title of the window: the pipeline with a star for unsaved changes, then the recording.
    pub(crate) fn show_title(&mut self, ctx: &egui::Context) {
        let recording = self.recording.as_ref().map(|r| match r.source.as_ref().and_then(|s| std::path::Path::new(&s.path).file_name()) {
            Some(name) => name.to_string_lossy().to_string(),
            None => r.id.clone(),
        });
        let title = match recording {
            Some(name) => format!("{name}, {}{} - Fiduwave", self.pipeline_name(), if self.unsaved() { " *" } else { "" }),
            None => "Fiduwave: signals you can trust".to_string(),
        };
        if title != self.title {
            ctx.send_viewport_cmd(egui::ViewportCommand::Title(title.clone()));
            self.title = title;
        }
    }

    /// The shortcuts that work in the whole program.
    pub(crate) fn shortcuts(&mut self, ctx: &egui::Context) {
        use egui::{Key, Modifiers};
        let typing = ctx.memory(|m| m.focused().is_some()) && ctx.egui_wants_keyboard_input();
        let ctrl = |key: Key| ctx.input(|i| i.modifiers.command && !i.modifiers.shift && !i.modifiers.alt && i.key_pressed(key));
        let with_shift = |key: Key| ctx.input(|i| i.modifiers.command && i.modifiers.shift && i.key_pressed(key));
        // a text field has its own undo
        if !typing {
            if ctrl(Key::Z) {
                self.undo();
            }
            if ctrl(Key::Y) || with_shift(Key::Z) {
                self.redo();
            }
            if ctrl(Key::D) {
                if let Some(step) = self.selected.clone().filter(|s| s != crate::SOURCE) {
                    self.apply_graph_actions(vec![crate::GraphAction::Duplicate(step)]);
                }
            }
        }
        if ctrl(Key::O) {
            self.import_dialog();
        }
        if with_shift(Key::S) {
            self.save_pipeline(true);
        } else if ctrl(Key::S) {
            // whoever writes a script wants to save the script
            if ctx.memory(|m| m.has_focus(crate::console_ui::editor_id())) {
                self.save_script(false);
            } else {
                self.save_pipeline(false);
            }
        }
        if ctrl(Key::F) && !(self.show_start && self.recording.is_none()) {
            self.open_pane(crate::Pane::Library);
            self.focus_library = true;
        }
        let plain = |key: Key| ctx.input(|i| i.modifiers.matches_logically(Modifiers::NONE) && i.key_pressed(key));
        if plain(Key::F1) {
            self.tutorials.open = true;
        }
        if plain(Key::F5) {
            self.start_run();
        }
        if ctx.input(|i| i.modifiers.shift && i.key_pressed(Key::F5)) {
            self.stop_job();
        }
    }
}
