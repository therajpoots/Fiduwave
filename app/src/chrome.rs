//! The frame around the workspace: menu bar, icon toolbar, workspace switcher, status bar,
//! the start screen shown before a recording is loaded, and the About box.

use crate::App;
use crate::Tab;
use crate::dock::Pane;
use crate::help_ui::{Tip, attach, attach_plain};
use crate::theme::{self, Icon};
use egui::{Color32, CornerRadius, RichText, Stroke, Vec2};
use fiduwave_help::{HelpLevel, count, fmt_duration, fmt_num};
use fiduwave_pipeline::templates;
use std::path::PathBuf;

/// A menu entry with hover help; the menu closes when it is chosen.
#[allow(clippy::too_many_arguments)]
fn entry(
    ui: &mut egui::Ui,
    icon: Icon,
    label: &str,
    keys: &str,
    enabled: bool,
    help: &str,
    level: HelpLevel,
    focus: &mut crate::help_ui::HelpFocus,
) -> bool {
    let button = egui::Button::new(icon.with(label));
    let button = if keys.is_empty() { button } else { button.shortcut_text(keys) };
    let chosen = attach_plain(ui.add_enabled(enabled, button), help, level, focus).clicked();
    if chosen {
        ui.close();
    }
    chosen
}

impl App {
    pub(crate) fn set_dark(&mut self, ctx: &egui::Context, dark: bool) {
        self.dark = dark;
        theme::apply(ctx, dark);
    }

    // ------------------------------------------------------------------ menu bar
    pub(crate) fn menu_bar(&mut self, ui: &mut egui::Ui) {
        let level = self.help_level;
        let dark = self.dark;
        let p = theme::palette(dark);
        let ctx = ui.ctx().clone();
        theme::row(ui, 30.0, |ui| {
            ui.add_space(4.0);
            ui.label(theme::semibold("Fiduwave", 15.0).color(p.accent));
            ui.add_space(6.0);
            ui.scope(|ui| {
                egui::containers::menu::menu_style(ui.style_mut());
                ui.spacing_mut().item_spacing.x = 6.0;
                let r = ui.menu_button("File", |ui| {
                    ui.set_min_width(260.0);
                    if entry(ui, Icon::Open, "Open recording", "Ctrl+O", true, "control.import", level, &mut self.focus) {
                        self.import_dialog();
                        ui.close();
                    }
                    if entry(ui, Icon::Sliders, "Open with import settings", "", true, "control.import_settings", level, &mut self.focus) {
                        self.import_with_settings();
                    }
                    if entry(ui, Icon::Waveform, "Make a test signal", "", true, "control.synthetic", level, &mut self.focus) {
                        self.synth.open = true;
                        ui.close();
                    }
                    if !self.recent.is_empty() {
                        let r = ui.menu_button(Icon::Clock.with("Recent recordings"), |ui| {
                            ui.set_min_width(320.0);
                            let recent = self.recent.clone();
                            for path in recent {
                                let name = path.file_name().map(|n| n.to_string_lossy().to_string()).unwrap_or_default();
                                let r = ui.button(name).tip(path.display().to_string());
                                if attach_plain(r, "control.recent_files", level, &mut self.focus).clicked() {
                                    self.open_recording_path(&path);
                                    ui.close();
                                }
                            }
                            ui.separator();
                            if entry(ui, Icon::Clear, "Forget this list", "", true, "control.recent_clear", level, &mut self.focus) {
                                self.recent.clear();
                                self.store_recent();
                            }
                        });
                        attach_plain(r.response, "control.recent_files", level, &mut self.focus);
                    }
                    ui.separator();
                    if entry(ui, Icon::New, "New pipeline", "", true, "control.new_pipeline", level, &mut self.focus) {
                        self.new_pipeline();
                    }
                    if entry(ui, Icon::FolderOpen, "Load pipeline", "", true, "control.load_pipeline", level, &mut self.focus) {
                        self.load_pipeline();
                        ui.close();
                    }
                    if entry(ui, Icon::Save, "Save pipeline", "Ctrl+S", true, "control.save_pipeline", level, &mut self.focus) {
                        self.save_pipeline(false);
                        ui.close();
                    }
                    if entry(ui, Icon::SaveAs, "Save pipeline as", "Ctrl+Shift+S", true, "control.save_pipeline", level, &mut self.focus) {
                        self.save_pipeline(true);
                    }
                    ui.separator();
                    if entry(ui, Icon::Report, "Export report folder", "", self.result.is_some(), "control.export_report", level, &mut self.focus) {
                        self.export_report();
                        ui.close();
                    }
                    if entry(ui, Icon::Code, "Export Python script", "", true, "control.export_python", level, &mut self.focus) {
                        self.export_python();
                        ui.close();
                    }
                    if entry(ui, Icon::Batch, "Batch run on a folder", "", self.recording.is_some(), "control.batch", level, &mut self.focus) {
                        self.batch_dialog();
                        ui.close();
                    }
                    ui.separator();
                    if entry(ui, Icon::Home, "Start screen", "", true, "control.start_screen", level, &mut self.focus) {
                        self.show_start = true;
                        ui.close();
                    }
                    if entry(ui, Icon::Cancel, "Quit", "", true, "control.quit", level, &mut self.focus) {
                        ctx.send_viewport_cmd(egui::ViewportCommand::Close);
                    }
                });
                attach_plain(r.response, "control.menu_file", level, &mut self.focus);
                let r = ui.menu_button("Edit", |ui| {
                    ui.set_min_width(240.0);
                    if entry(ui, Icon::Undo, "Undo", "Ctrl+Z", !self.history.is_empty(), "control.undo", level, &mut self.focus) {
                        self.undo();
                        ui.close();
                    }
                    if entry(ui, Icon::Redo, "Redo", "Ctrl+Y", !self.future.is_empty(), "control.redo", level, &mut self.focus) {
                        self.redo();
                        ui.close();
                    }
                    ui.separator();
                    let sel = self.selected.clone().filter(|s| s != crate::node_editor::SOURCE);
                    if entry(ui, Icon::Settings, "Node options", "", sel.is_some(), "control.node_options", level, &mut self.focus) {
                        self.node_dialog = sel.clone();
                        ui.close();
                    }
                    if entry(ui, Icon::Check, "Enable or disable node", "", sel.is_some(), "control.step_enabled", level, &mut self.focus) {
                        if let Some(s) = sel.clone() {
                            self.apply_graph_actions(vec![crate::node_editor::GraphAction::Toggle(s)]);
                        }
                        ui.close();
                    }
                    if entry(ui, Icon::Copy, "Duplicate node", "Ctrl+D", sel.is_some(), "control.duplicate_block", level, &mut self.focus) {
                        if let Some(s) = sel.clone() {
                            self.apply_graph_actions(vec![crate::node_editor::GraphAction::Duplicate(s)]);
                        }
                    }
                    if entry(ui, Icon::Delete, "Remove node", "Del", sel.is_some(), "control.remove_block", level, &mut self.focus) {
                        if let Some(s) = sel {
                            self.apply_graph_actions(vec![crate::node_editor::GraphAction::Remove(s)]);
                        }
                        ui.close();
                    }
                    if entry(ui, Icon::Layout, "Auto-arrange nodes", "", true, "control.arrange", level, &mut self.focus) {
                        self.graph.auto_layout(&self.pipeline, true);
                        ui.close();
                    }
                    ui.separator();
                    if attach_plain(ui.radio(self.guided, "Guided mode (hide advanced settings)"), "control.mode", level, &mut self.focus).clicked() {
                        self.guided = true;
                    }
                    if attach_plain(ui.radio(!self.guided, "Expert mode (show every setting)"), "control.mode", level, &mut self.focus).clicked() {
                        self.guided = false;
                    }
                });
                attach_plain(r.response, "control.menu_edit", level, &mut self.focus);
                let r = ui.menu_button("View", |ui| {
                    ui.set_min_width(240.0);
                    if attach_plain(ui.radio(self.dark, Icon::Moon.with("Dark theme")), "control.theme", level, &mut self.focus).clicked() {
                        self.set_dark(&ctx, true);
                    }
                    if attach_plain(ui.radio(!self.dark, Icon::Sun.with("Light theme")), "control.theme", level, &mut self.focus).clicked() {
                        self.set_dark(&ctx, false);
                    }
                    ui.separator();
                    let size = ctx.zoom_factor();
                    if entry(ui, Icon::Add, "Larger text", "Ctrl+plus", size < 2.5, "control.text_size", level, &mut self.focus) {
                        egui::gui_zoom::zoom_in(&ctx);
                    }
                    if entry(ui, Icon::Remove, "Smaller text", "Ctrl+minus", size > 0.6, "control.text_size", level, &mut self.focus) {
                        egui::gui_zoom::zoom_out(&ctx);
                    }
                    if entry(ui, Icon::Fit, "Normal text size", "Ctrl+0", (size - 1.0).abs() > 0.01, "control.text_size", level, &mut self.focus) {
                        ctx.set_zoom_factor(1.0);
                    }
                    ui.separator();
                    let r = ui.menu_button(Icon::Window.with("Windows"), |ui| {
                        ui.set_min_width(220.0);
                        for pane in Pane::ALL {
                            let mut on = self.pane_is_open(pane);
                            let r = ui.checkbox(&mut on, pane.icon().with(pane.title()));
                            attach_plain(r, pane.help_id(), level, &mut self.focus);
                            if on != self.pane_is_open(pane) {
                                if on {
                                    self.open_pane(pane);
                                } else {
                                    self.close_pane(pane);
                                }
                            }
                        }
                        ui.separator();
                        if attach_plain(ui.button("Open all"), "control.windows_menu", level, &mut self.focus).clicked() {
                            for pane in Pane::ALL {
                                self.open_pane(pane);
                            }
                        }
                    });
                    attach_plain(r.response, "control.windows_menu", level, &mut self.focus);
                    if entry(ui, Icon::Layout, "Reset layout", "", true, "control.reset_layout", level, &mut self.focus) {
                        self.reset_layout = true;
                        ui.close();
                    }
                    if attach_plain(ui.radio(self.docked, "Docked panes"), "control.dock_mode", level, &mut self.focus).clicked() {
                        self.docked = true;
                        self.reset_layout = true;
                    }
                    if attach_plain(ui.radio(!self.docked, "Floating windows"), "control.dock_mode", level, &mut self.focus).clicked() {
                        self.docked = false;
                        self.reset_layout = true;
                    }
                    ui.separator();
                    ui.label(RichText::new("Workspace").small().weak());
                    for t in Tab::ALL {
                        if attach_plain(ui.radio(self.tab == t, t.icon().with(t.label())), t.help_id(), level, &mut self.focus).clicked() {
                            self.select_tab(t);
                            ui.close();
                        }
                    }
                });
                attach_plain(r.response, "control.menu_view", level, &mut self.focus);
                let r = ui.menu_button("Pipeline", |ui| {
                    ui.set_min_width(260.0);
                    let can_run = self.recording.is_some() && self.busy.is_none();
                    if entry(ui, Icon::Play, "Run", "F5", can_run, "control.run", level, &mut self.focus) {
                        self.start_run();
                        ui.close();
                    }
                    if entry(ui, Icon::Stop, "Stop", "Shift+F5", self.busy.is_some(), "control.stop_run", level, &mut self.focus) {
                        self.stop_job();
                    }
                    if attach_plain(ui.checkbox(&mut self.live, "Live: run after every change"), "control.live", level, &mut self.focus).clicked() {
                        ui.close();
                    }
                    let can_rb = self.result.is_some() && !self.stale && self.busy.is_none();
                    if entry(ui, Icon::Sliders, "Robustness test", "", can_rb, "control.robustness", level, &mut self.focus) {
                        self.start_robustness();
                        ui.close();
                    }
                    ui.separator();
                    let r = ui.menu_button(Icon::Library.with("Templates"), |ui| self.template_list(ui));
                    attach_plain(r.response, "control.templates", level, &mut self.focus);
                    if entry(ui, Icon::Library, "Node library", "", true, "control.node_library", level, &mut self.focus) {
                        self.open_pane(Pane::Library);
                        ui.close();
                    }
                    if entry(ui, Icon::Clock, "Check timestamps", "", self.recording.is_some(), "control.rate_check", level, &mut self.focus) {
                        self.open_pane(Pane::Signals);
                    }
                });
                attach_plain(r.response, "control.menu_pipeline", level, &mut self.focus);
                let r = ui.menu_button("Scripting", |ui| {
                    ui.set_min_width(260.0);
                    if entry(ui, Icon::Console, "Command window", "", true, "control.console_input", level, &mut self.focus) {
                        self.open_pane(Pane::Console);
                        self.console.focus_input = true;
                        ui.close();
                    }
                    if entry(ui, Icon::Edit, "Script editor", "", true, "control.editor_view", level, &mut self.focus) {
                        self.open_pane(Pane::Editor);
                        ui.close();
                    }
                    if entry(ui, Icon::Table, "Workspace variables", "", true, "control.workspace_view", level, &mut self.focus) {
                        self.open_pane(Pane::Workspace);
                        ui.close();
                    }
                    if entry(ui, Icon::Code, "Script workspace", "", true, "control.tab_script", level, &mut self.focus) {
                        self.select_tab(Tab::Script);
                        ui.close();
                    }
                    ui.separator();
                    let running = self.console.is_running();
                    if entry(ui, Icon::Play, "Run script", "F9", !running, "control.editor_run", level, &mut self.focus) {
                        let code = self.console.editor.clone();
                        self.open_pane(Pane::Console);
                        self.run_script(code, crate::console_ui::ScriptSource::Editor);
                        ui.close();
                    }
                    if entry(ui, Icon::Stop, "Stop script", "", running, "control.console_stop", level, &mut self.focus) {
                        self.console.cancel.store(true, std::sync::atomic::Ordering::SeqCst);
                        ui.close();
                    }
                    if entry(ui, Icon::Nodes, "Add a script node to the pipeline", "", true, "control.editor_to_node", level, &mut self.focus) {
                        self.script_to_node();
                        ui.close();
                    }
                    ui.separator();
                    if entry(ui, Icon::Refresh, "Reload recording variables", "", true, "control.console_reload", level, &mut self.focus) {
                        self.console.pending_recording = true;
                        self.console.pending_results = self.result.is_some();
                        ui.close();
                    }
                });
                attach_plain(r.response, "control.menu_scripting", level, &mut self.focus);
                let r = ui.menu_button("Help", |ui| {
                    ui.set_min_width(240.0);
                    if entry(ui, Icon::Learn, "Tutorials", "F1", true, "control.tutorials", level, &mut self.focus) {
                        self.tutorials.open = true;
                    }
                    if entry(ui, Icon::Help, "Help panel", "", true, "control.help_panel", level, &mut self.focus) {
                        self.open_pane(Pane::Help);
                        ui.close();
                    }
                    if entry(ui, Icon::Search, "Search the help", "", true, "control.help_search", level, &mut self.focus) {
                        self.focus_search = true;
                        ui.close();
                    }
                    ui.separator();
                    ui.label(RichText::new("Help level").small().weak());
                    for l in HelpLevel::all() {
                        if attach_plain(ui.radio(self.help_level == l, l.label()), "control.help_level", level, &mut self.focus).clicked() {
                            self.help_level = l;
                        }
                    }
                    ui.separator();
                    if entry(ui, Icon::Keyboard, "Keyboard and mouse", "", true, "control.shortcuts", level, &mut self.focus) {
                        self.shortcuts_open = true;
                    }
                    if entry(ui, Icon::Info, "About Fiduwave", "", true, "control.about", level, &mut self.focus) {
                        self.about_open = true;
                        ui.close();
                    }
                });
                attach_plain(r.response, "control.menu_help", level, &mut self.focus);
            });
            // workspace switcher on the right
            let width = ctx.content_rect().width();
            theme::right_aligned(ui, "menu_right", |ui| {
                if width >= 1190.0 {
                    let r = ui.label(RichText::new("Workspace").small().weak());
                    attach_plain(r, "control.tabs", level, &mut self.focus);
                }
                let items: Vec<(Icon, &str)> = Tab::ALL.iter().map(|t| (t.icon(), t.label())).collect();
                let selected = Tab::ALL.iter().position(|t| *t == self.tab).unwrap_or(0);
                let focus = &mut self.focus;
                let help = |i: usize, r: egui::Response| {
                    crate::tour::mark(&r.ctx, || format!("workspace:{}", Tab::ALL[i].label().to_lowercase()), r.rect);
                    attach_plain(r, Tab::ALL[i].help_id(), level, focus)
                };
                if let Some(i) = theme::segmented(ui, &items, selected, width >= 1130.0, dark, help) {
                    self.select_tab(Tab::ALL[i]);
                    self.show_start = false;
                }
                ui.add_space(2.0);
            });
        });
    }

    // ------------------------------------------------------------------ toolbar
    pub(crate) fn toolbar(&mut self, ui: &mut egui::Ui) {
        let level = self.help_level;
        let dark = self.dark;
        let p = theme::palette(dark);
        // a narrow window keeps the names of what is used most, a very narrow one only icons
        let width = ui.ctx().content_rect().width();
        let (main, all) = (width >= 1130.0, width >= 1420.0);
        theme::row(ui, 32.0, |ui| {
            ui.add_space(4.0);
            let r = theme::bar_button(ui, Icon::Open, "Open", true, main);
            if attach_plain(r, "control.import", level, &mut self.focus).clicked() {
                self.import_dialog();
            }
            let r = theme::bar_button(ui, Icon::Waveform, "Test signal", true, main);
            if attach_plain(r, "control.synthetic", level, &mut self.focus).clicked() {
                self.synth.open = true;
            }
            let button = egui::Button::new(RichText::new(Icon::Library.with("Templates")).size(13.0))
                .frame_when_inactive(false)
                .min_size(Vec2::new(0.0, 26.0));
            let (r, _) = egui::containers::menu::MenuButton::from_button(button).ui(ui, |ui| self.template_list(ui));
            r.widget_info(|| egui::WidgetInfo::labeled(egui::Role::Button, true, "Templates"));
            attach_plain(r, "control.templates", level, &mut self.focus);
            toolbar_separator(ui, p.border);
            if self.is_busy() {
                // the same place, the opposite wish
                if attach_plain(theme::stop_button(ui, "Stop", dark), "control.stop_run", level, &mut self.focus).clicked() {
                    self.stop_job();
                }
            } else {
                let can_run = self.recording.is_some();
                let r = theme::primary_button(ui, Icon::Play, "Run", can_run, dark);
                let r = attach_plain(r, "control.run", level, &mut self.focus);
                if !can_run {
                    r.clone().on_disabled_hover_text("Open a recording or make a test signal first.");
                }
                if r.clicked() {
                    self.start_run();
                }
            }
            let r = theme::toggle_button(ui, Icon::Refresh, "Live", self.live, main, dark);
            if attach_plain(r, "control.live", level, &mut self.focus).clicked() {
                self.live = !self.live;
            }
            let can_rb = self.result.is_some() && !self.stale && self.busy.is_none();
            let r = theme::bar_button(ui, Icon::Sliders, "Robustness", can_rb, main);
            let r = attach_plain(r, "control.robustness", level, &mut self.focus);
            if !can_rb {
                r.clone().on_disabled_hover_text("Run the pipeline first; the test reruns it with other defensible settings.");
            }
            if r.clicked() {
                self.start_robustness();
            }
            toolbar_separator(ui, p.border);
            let r = theme::icon_button(ui, Icon::Undo, "Undo", !self.history.is_empty());
            if attach_plain(r, "control.undo", level, &mut self.focus).clicked() {
                self.undo();
            }
            let r = theme::icon_button(ui, Icon::Redo, "Redo", !self.future.is_empty());
            if attach_plain(r, "control.redo", level, &mut self.focus).clicked() {
                self.redo();
            }
            let r = theme::icon_button(ui, Icon::Save, "Save pipeline", true);
            if attach_plain(r, "control.save_pipeline", level, &mut self.focus).clicked() {
                self.save_pipeline(false);
            }
            toolbar_separator(ui, p.border);
            let r = theme::bar_button(ui, Icon::Report, "Report", self.result.is_some(), all);
            if attach_plain(r, "control.export_report", level, &mut self.focus).clicked() {
                self.export_report();
            }
            let r = theme::bar_button(ui, Icon::Code, "Python", true, all);
            if attach_plain(r, "control.export_python", level, &mut self.focus).clicked() {
                self.export_python();
            }
            toolbar_separator(ui, p.border);
            let r = theme::bar_button(ui, Icon::Console, "Commands", true, all);
            if attach_plain(r, "control.console_input", level, &mut self.focus).clicked() {
                self.open_pane(Pane::Console);
                self.console.focus_input = true;
                self.show_start = false;
            }
            let r = theme::bar_button(ui, Icon::Learn, "Tutorials", true, all);
            if attach_plain(r, "control.tutorials", level, &mut self.focus).clicked() {
                self.tutorials.open = true;
            }
            theme::right_aligned(ui, "toolbar_right", |ui| {
                let mode = if self.guided { 0 } else { 1 };
                let focus = &mut self.focus;
                if let Some(i) = theme::segmented(ui, &[(Icon::Check, "Guided"), (Icon::Settings, "Expert")], mode, main, dark, |_, r| {
                    attach_plain(r, "control.mode", level, focus)
                }) {
                    self.guided = i == 0;
                }
                let (hint, room) = if width >= 1000.0 { (Icon::Search.with("Search help"), 120.0) } else { (Icon::Search.text().to_string(), 46.0) };
                let search = egui::TextEdit::singleline(&mut self.search).hint_text(hint).desired_width(room);
                let r = ui.add(search);
                crate::tour::mark(ui.ctx(), || "search".into(), r.rect);
                if r.changed() && !self.search.is_empty() && self.recording.is_some() {
                    self.open_pane(Pane::Help);
                }
                if self.focus_search {
                    r.request_focus();
                    self.focus_search = false;
                }
                attach_plain(r, "control.help_search", level, &mut self.focus);
                ui.add_space(2.0);
            });
        });
    }

    /// The ready pipelines in three columns, grouped by the signal they are made for.
    fn template_list(&mut self, ui: &mut egui::Ui) {
        let level = self.help_level;
        let accent = theme::palette(self.dark).accent;
        let mut chosen = None;
        let groups: Vec<(&str, Vec<&templates::Template>)> =
            templates::SIGNALS.iter().map(|(key, heading)| (*heading, templates::TEMPLATES.iter().filter(|t| t.signal == *key).collect())).collect();
        let width = 245.0;
        ui.set_min_width(3.0 * width + 24.0);
        let room = ui.ctx().content_rect().height() - 110.0;
        egui::ScrollArea::vertical().id_salt("templates").min_scrolled_height(room).max_height(room).show(ui, |ui| {
            ui.horizontal_top(|ui| {
                for column in in_columns(&groups.iter().map(|g| g.1.len() as f32 + 1.4).collect::<Vec<_>>()) {
                    ui.vertical(|ui| {
                        ui.set_width(width);
                        dense(ui);
                        for (heading, list) in &groups[column] {
                            ui.add_space(5.0);
                            ui.label(RichText::new(*heading).small().color(accent));
                            for t in list {
                                let r = ui.add(egui::Button::new(RichText::new(t.name).size(13.0)).frame_when_inactive(false));
                                if attach_plain(r, &format!("template.{}", t.id), level, &mut self.focus).clicked() {
                                    chosen = Some(*t);
                                }
                            }
                        }
                    });
                }
            });
        });
        if let Some(t) = chosen {
            let had_own = self.unsaved();
            if let Some(said) = self.load_template(t.id) {
                let undo = if had_own { " Undo brings the former pipeline back." } else { "" };
                self.status = format!("Template '{}' loaded. {said}{undo}", t.name).trim_end().to_string();
                self.show_start = false;
            }
            ui.close();
        }
    }

    // ------------------------------------------------------------------ status bar
    pub(crate) fn status_bar(&mut self, ui: &mut egui::Ui) {
        let level = self.help_level;
        let dark = self.dark;
        let p = theme::palette(dark);
        ui.horizontal(|ui| {
            ui.add_space(4.0);
            let (text, fill) = match &self.card {
                Some(c) => {
                    let fill = match (c.refused.is_some(), c.verdict) {
                        (true, _) => p.danger,
                        (false, fiduwave_robustness::Verdict::Stable) => p.success,
                        (false, fiduwave_robustness::Verdict::Unstable) => p.warning,
                        _ => p.accent,
                    };
                    (c.bar_text(), fill)
                }
                None => ("no result yet".to_string(), p.border_strong),
            };
            let r = theme::pill(ui, "TRUST", fill, Color32::WHITE);
            attach_plain(r, "control.trust_bar", level, &mut self.focus);
            // the fixed parts on the right come first; the texts share what is left and are cut with
            // three dots, never drawn over them
            ui.with_layout(egui::Layout::right_to_left(egui::Align::Center), |ui| {
                ui.add_space(6.0);
                let (icon, name) = if self.dark { (Icon::Sun, "Light theme") } else { (Icon::Moon, "Dark theme") };
                let r = ui.add(egui::Button::new(RichText::new(icon.text()).size(13.0)).frame_when_inactive(false));
                r.widget_info(|| egui::WidgetInfo::labeled(egui::Role::Button, true, name));
                if attach_plain(r, "control.theme", level, &mut self.focus).clicked() {
                    let dark = !self.dark;
                    self.set_dark(&ui.ctx().clone(), dark);
                }
                if let Some(work) = self.busy.as_ref().filter(|w| w.is_slow()) {
                    ui.label(RichText::new(work.text()).small().weak());
                    ui.spinner();
                }
                if self.console.is_running() {
                    ui.label(RichText::new("script running").small().weak());
                    ui.spinner();
                }
                let r = ui.menu_button(RichText::new(format!("Help: {}", self.help_level.label())).small(), |ui| {
                    for l in HelpLevel::all() {
                        if attach_plain(ui.radio(self.help_level == l, l.label()), "control.help_level", level, &mut self.focus).clicked() {
                            self.help_level = l;
                            ui.close();
                        }
                    }
                });
                attach_plain(r.response, "control.help_level", level, &mut self.focus);
                ui.label(RichText::new("offline").small().weak());
                if let Some(rec) = &self.recording {
                    ui.label(RichText::new(format!("{}, {}", count(rec.channels.len(), "channel"), fmt_duration(rec.duration_s()))).small().weak());
                }
                ui.add_space(8.0);
                ui.with_layout(egui::Layout::left_to_right(egui::Align::Center), |ui| {
                    // the reason of a refusal is in the trust text already
                    let status = if self.status.starts_with("Refused") && text.contains("REFUSED") { "" } else { self.status.as_str() };
                    let room = ui.available_width();
                    let r = ui.scope(|ui| {
                        ui.set_max_width(if status.is_empty() { room - 120.0 } else { room * 0.55 });
                        ui.add(egui::Label::new(RichText::new(text).size(13.0)).truncate())
                    });
                    attach_plain(r.inner, "control.trust_bar", level, &mut self.focus);
                    if let Some(res) = &self.result {
                        ui.label(RichText::new(format!("run {} ms", fmt_num(res.record.elapsed_ms))).small().weak());
                        if self.stale {
                            ui.label(RichText::new("changed since the run").small().color(p.warning));
                        }
                    }
                    if status.is_empty() {
                        return;
                    }
                    ui.separator();
                    let saved = self.saved_to.clone().filter(|(text, _)| text == status);
                    let r = ui.scope(|ui| {
                        ui.set_max_width((ui.available_width() - if saved.is_some() { 110.0 } else { 0.0 }).max(40.0));
                        ui.add(egui::Label::new(RichText::new(status).small()).truncate())
                    });
                    attach_plain(r.inner, "control.status_bar", level, &mut self.focus);
                    if let Some((_, path)) = saved {
                        let r = ui.add(egui::Button::new(RichText::new("Show in folder").small()).frame_when_inactive(false));
                        if attach_plain(r, "control.show_saved", level, &mut self.focus).clicked() {
                            crate::reveal(&path);
                        }
                    }
                });
            });
        });
    }

    // ------------------------------------------------------------------ start screen
    pub(crate) fn start_screen(&mut self, ui: &mut egui::Ui) {
        let p = theme::palette(self.dark);
        let avail = ui.available_rect_before_wrap();
        ui.painter().rect_filled(avail, 0.0, p.bg_app);
        let width = 920.0f32.min(avail.width() - 40.0);
        let x0 = avail.center().x - width / 2.0;
        let rect = egui::Rect::from_x_y_ranges(x0..=x0 + width + 14.0, avail.y_range());
        let mut child = ui.new_child(egui::UiBuilder::new().max_rect(rect).layout(egui::Layout::top_down(egui::Align::Min)));
        egui::ScrollArea::vertical().id_salt("start").auto_shrink([false, false]).show(&mut child, |ui| {
            // a small window has no room for a margin
            ui.add_space(((avail.height() - 660.0) / 2.0).clamp(10.0, 60.0));
            self.start_content(ui, width);
            ui.add_space(16.0);
        });
    }

    fn start_content(&mut self, ui: &mut egui::Ui, width: f32) {
        let level = self.help_level;
        let dark = self.dark;
        let p = theme::palette(dark);
        ui.label(RichText::new("Fiduwave").text_style(egui::TextStyle::Name("title".into())).color(p.text));
        ui.label(RichText::new("Signals you can trust. Import, synchronise, clean, analyse and report biomedical signals, with checks that say when a result should not be trusted. Fully offline.").color(p.text_weak));
        ui.add_space(18.0);
        let card_w = (width - 3.0 * 12.0) / 4.0;
        ui.spacing_mut().item_spacing.x = 12.0;
        let mut action: Option<&str> = None;
        let cards = [
            (
                "open",
                Icon::Open,
                "Open a recording",
                "CSV, Excel, EDF, WFDB, MATLAB, EEGLAB, BrainVision, WAV, NIfTI and more. The original is never changed.",
                "control.start_open",
            ),
            (
                "synth",
                Icon::Waveform,
                "Make a test signal",
                "Brain, nerves, eyes, muscles, movement, heart, breath, voice, sleep, skin and metabolism, with a known truth to check against.",
                "control.start_synth",
            ),
            (
                "script",
                Icon::Console,
                "Command window",
                "Work the MATLAB way: type commands, run scripts, plot from code. The recording is there as x, t and fs.",
                "control.start_script",
            ),
            (
                "learn",
                Icon::Learn,
                "Watch a tutorial",
                "Every feature shown step by step in this window, with real clicks. Your own work is safe.",
                "control.tutorials",
            ),
        ];
        // all cards are as high as the one with the longest text
        let small = egui::TextStyle::Small.resolve(ui.style());
        let tall = |ui: &egui::Ui, body: &str| ui.painter().layout(body.to_string(), small.clone(), p.text_weak, card_w - 26.0).size().y;
        let tallest = cards.iter().map(|c| tall(ui, c.3)).fold(56.0, f32::max);
        ui.horizontal_top(|ui| {
            for (key, icon, title, body, help) in cards {
                let r = theme::card(dark)
                    .show(ui, |ui| {
                        ui.vertical(|ui| {
                            ui.set_width(card_w - 26.0);
                            ui.label(RichText::new(icon.text()).size(26.0).color(p.accent));
                            ui.label(theme::semibold(title, 15.0).color(p.text));
                            ui.label(RichText::new(body).small().color(p.text_weak));
                            ui.add_space(tallest - tall(ui, body));
                        });
                    })
                    .response;
                let r = r.interact(egui::Sense::click()).on_hover_cursor(egui::CursorIcon::PointingHand);
                if r.hovered() {
                    ui.painter().rect_stroke(r.rect, CornerRadius::same(8), Stroke::new(1.5, p.accent), egui::StrokeKind::Outside);
                }
                let r = attach_plain(r, help, level, &mut self.focus);
                if r.clicked() {
                    action = Some(key);
                }
            }
        });
        if let Some(text) = self.last_session.as_ref().map(|s| s.describe()) {
            ui.add_space(14.0);
            let r = egui::Frame::new()
                .fill(p.accent_soft)
                .stroke(Stroke::new(1.0, p.accent))
                .corner_radius(CornerRadius::same(8))
                .inner_margin(egui::Margin::symmetric(14, 9))
                .show(ui, |ui| {
                    ui.horizontal(|ui| {
                        ui.set_width(width - 30.0);
                        ui.label(RichText::new(Icon::Clock.text()).size(17.0).color(p.accent));
                        ui.label(theme::semibold("Go on where you stopped", 14.0).color(p.text));
                        ui.add(egui::Label::new(RichText::new(text).size(13.0).color(p.text_weak)).truncate());
                    });
                });
            let r = r.response.interact(egui::Sense::click()).on_hover_cursor(egui::CursorIcon::PointingHand);
            r.widget_info(|| egui::WidgetInfo::labeled(egui::Role::Button, true, "Go on where you stopped"));
            if attach_plain(r, "control.resume", level, &mut self.focus).clicked() {
                if let Some(s) = self.last_session.take() {
                    self.resume(s);
                }
            }
        }
        ui.add_space(18.0);
        use fiduwave_biosignal::demo::{GROUPS, KINDS};
        let mut chosen = None;
        let mut open: Option<PathBuf> = None;
        ui.horizontal_top(|ui| {
            ui.vertical(|ui| {
                ui.set_width(3.0 * card_w + 24.0);
                ui.label(theme::semibold("Try it on a signal of the body", 14.0).color(p.text));
                ui.label(RichText::new("One click makes the recording, loads the pipeline for it and runs it.").small().color(p.text_weak));
                ui.horizontal_top(|ui| {
                    for part in in_columns(&GROUPS.iter().map(|g| g.1.len() as f32 + 1.4).collect::<Vec<_>>()) {
                        ui.vertical(|ui| {
                            ui.set_width(card_w);
                            dense(ui);
                            for (group, kinds) in &GROUPS[part] {
                                ui.add_space(6.0);
                                ui.label(RichText::new(*group).small().color(p.accent));
                                for (kind, title, inside) in kinds.iter().filter_map(|k| KINDS.iter().find(|known| known.0 == *k)) {
                                    let r = ui.add(egui::Button::new(RichText::new(*title).size(13.0)).frame_when_inactive(false));
                                    let about =
                                        fiduwave_help::vars([("signal", format!("{title}. {}{}.", inside[..1].to_uppercase(), &inside[1..]))]);
                                    if attach(r, "control.start_template", &about, level, &mut self.focus).clicked() {
                                        chosen = Some(*kind);
                                    }
                                }
                            }
                        });
                    }
                });
            });
            ui.vertical(|ui| {
                ui.set_width(card_w);
                ui.label(theme::semibold("Recordings of people", 14.0).color(p.text));
                ui.label(RichText::new("From public databases.").small().color(p.text_weak));
                ui.add_space(4.0);
                let mut file = |ui: &mut egui::Ui, icon: Icon, path: PathBuf, name: String| {
                    let r =
                        ui.add(egui::Button::new(RichText::new(format!("{}  {name}", icon.text())).size(13.0)).frame_when_inactive(false).truncate());
                    if attach_plain(r, "control.recent_files", level, &mut self.focus).clicked() {
                        open = Some(path);
                    }
                };
                egui::ScrollArea::vertical().id_salt("samples").max_height(if self.recent.is_empty() { 260.0 } else { 175.0 }).show(ui, |ui| {
                    dense(ui);
                    for (path, name) in sample_recordings() {
                        file(ui, Icon::Document, path, name.to_string());
                    }
                });
                ui.add_space(8.0);
                ui.label(theme::semibold("Recent recordings", 14.0).color(p.text));
                if self.recent.is_empty() {
                    ui.label(RichText::new("Files you open appear here. You can also drop a file on this window.").small().color(p.text_weak));
                }
                for path in self.recent.iter().take(5) {
                    file(ui, Icon::Clock, path.clone(), path.file_name().map(|n| n.to_string_lossy().to_string()).unwrap_or_default());
                }
            });
        });
        if let Some(kind) = chosen {
            self.synth.kind = kind;
            self.synth.options.duration_s = None;
            self.make_synthetic(true);
            self.show_start = false;
            self.start_run();
        }
        if let Some(path) = open {
            self.open_recording_path(&path);
        }
        ui.add_space(16.0);
        let r = ui.add(egui::Button::new(RichText::new("Go to the workspace without a recording").small()).frame_when_inactive(false));
        if attach_plain(r, "control.start_screen", level, &mut self.focus).clicked() {
            self.show_start = false;
        }
        match action {
            Some("open") => self.import_dialog(),
            Some("synth") => self.synth.open = true,
            Some("learn") => self.tutorials.open = true,
            Some("script") => {
                self.show_start = false;
                self.select_tab(Tab::Script);
                self.console.focus_input = true;
            }
            _ => {}
        }
    }

    pub(crate) fn about_window(&mut self, ctx: &egui::Context) {
        if !self.about_open {
            return;
        }
        let mut open = true;
        egui::Window::new("About Fiduwave").open(&mut open).resizable(false).collapsible(false).anchor(egui::Align2::CENTER_CENTER, Vec2::ZERO).show(
            ctx,
            |ui| {
                ui.set_width(440.0);
                ui.label(theme::semibold("Fiduwave", 20.0));
                ui.label("Biomedical signal processing suite. Signals you can trust.");
                ui.add_space(6.0);
                ui.label(format!("Version {}", env!("CARGO_PKG_VERSION")));
                ui.label(format!(
                    "{} processing blocks, {} MATLAB-language functions, {} validity rules.",
                    fiduwave_pipeline::registry().len(),
                    fiduwave_mlang::builtin_count(),
                    fiduwave_rules::library::RULES.len()
                ));
                ui.label("Fully offline: no account, no telemetry, no network code. Written in Rust.");
                ui.label("Not a medical device: for research and teaching only.");
                ui.add_space(6.0);
                let r = egui::CollapsingHeader::new("Licence: MIT, free to use, change and share").id_salt("licence").show(ui, |ui| {
                    egui::ScrollArea::vertical().max_height(220.0).show(ui, |ui| {
                        ui.add(egui::Label::new(RichText::new(include_str!("../../LICENSE")).small()).wrap());
                    });
                });
                attach_plain(r.header_response, "control.licence", self.help_level, &mut self.focus);
                ui.label(RichText::new("The open-source packages inside are listed in THIRD-PARTY-NOTICES.md.").small().weak());
                ui.add_space(6.0);
                if attach_plain(ui.button("Close"), "control.close_window", self.help_level, &mut self.focus).clicked() {
                    self.about_open = false;
                }
            },
        );
        if !open || self.escape_closes(ctx) {
            self.about_open = false;
        }
    }
}

fn toolbar_separator(ui: &mut egui::Ui, color: Color32) {
    let (rect, _) = ui.allocate_exact_size(Vec2::new(9.0, 22.0), egui::Sense::hover());
    let x = rect.center().x;
    ui.painter().line_segment([egui::pos2(x, rect.min.y + 2.0), egui::pos2(x, rect.max.y - 2.0)], Stroke::new(1.0, color));
}

/// Lines of a long list stand close together.
fn dense(ui: &mut egui::Ui) {
    let space = ui.spacing_mut();
    (space.item_spacing.y, space.button_padding.y, space.interact_size.y) = (0.0, 1.0, 21.0);
}

/// Split groups of these heights into three columns that are as even as can be, in their order.
fn in_columns(heights: &[f32]) -> [std::ops::Range<usize>; 3] {
    let n = heights.len();
    let high = |a: usize, b: usize| heights[a..b].iter().sum::<f32>();
    let worst = |i: usize, j: usize| high(0, i).max(high(i, j)).max(high(j, n));
    let (i, j) = (0..=n).flat_map(|i| (i..=n).map(move |j| (i, j))).min_by(|a, b| worst(a.0, a.1).total_cmp(&worst(b.0, b.1))).unwrap_or((n, n));
    [0..i, i..j, j..n]
}

/// Recordings of people that come with the program, with a readable name. Their sources stand in the
/// README of the folder.
const SAMPLES: &[(&str, &str)] = &[
    ("real/eeg-eyes-closed.edf", "EEG, closed eyes"),
    ("real/eeg-eyes-open.edf", "EEG, open eyes"),
    ("real/eeg-imagined-fists.edf", "EEG, imagined fists"),
    ("real/emg-healthy.hea", "Needle EMG, healthy"),
    ("real/emg-neuropathy.hea", "Needle EMG, nerve disease"),
    ("real/emg-myopathy.hea", "Needle EMG, muscle disease"),
    ("real/tremor-stimulator.csv", "Tremor, stimulator off and on"),
    ("real/balance-open-firm.hea", "Balance on firm ground"),
    ("real/balance-closed-foam.hea", "Balance on foam, eyes closed"),
    ("real/sleep-stages.edf", "Stages of a night"),
    ("real/sleep-eeg.edf", "Sleep: EEG, eyes and chin"),
    ("real/oxygen-night.csv", "Oxygen in a night with apnoea"),
    ("real/intensive-care-pressures.hea", "Pressures in intensive care"),
    ("real/intensive-care-pulse-breath.hea", "Pulse, breath and ECG"),
    ("mitdb/100.hea", "ECG 100: regular, a few early beats"),
    ("mitdb/101.hea", "ECG 101: regular rhythm"),
    ("mitdb/105.hea", "ECG 105: noisy"),
    ("mitdb/201.hea", "ECG 201: atrial fibrillation"),
    ("mitdb/203.hea", "ECG 203: difficult rhythm"),
    ("real/heartbeat-intervals-day.csv", "Heartbeat intervals of a day"),
    ("real/heart-normal.wav", "Heart sounds, healthy"),
    ("real/heart-mitral-prolapse.wav", "Heart sounds, mitral prolapse"),
    ("real/voice-healthy.hea", "Voice, healthy"),
    ("real/voice-hyperkinetic.hea", "Voice, strained"),
    ("real/wrist-stress.hea", "Wrist sensor during stress"),
    ("real/glucose-dexcom.csv", "Glucose of nine days"),
    ("real/stomach-fasting.csv", "Stomach before a meal"),
];

fn sample_recordings() -> Vec<(PathBuf, &'static str)> {
    let folder = crate::tour::resource("sample-data");
    SAMPLES.iter().map(|(file, name)| (folder.join(file), *name)).filter(|(path, _)| path.exists()).collect()
}
