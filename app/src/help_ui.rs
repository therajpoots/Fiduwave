//! Hover help rendering (L1–L6): one function that every control passes through.

use fiduwave_help::{HelpLevel, HelpRegistry, RenderedHelp};
use std::collections::HashMap;

/// Control help ids used by the app. The unit test below fails the build when one has no text (L8).
#[cfg(test)]
pub const CONTROL_HELP_IDS: &[&str] = &[
    "control.import",
    "control.synthetic",
    "control.templates",
    "control.run",
    "control.robustness",
    "control.export_report",
    "control.export_python",
    "control.save_pipeline",
    "control.load_pipeline",
    "control.new_pipeline",
    "control.import_settings",
    "control.import_rate",
    "control.import_time",
    "control.import_intervals",
    "control.import_sheet",
    "control.import_raw",
    "control.import_channel",
    "control.import_open",
    "control.pipeline_name",
    "control.duplicate_block",
    "control.quick_add",
    "control.stop_run",
    "control.live",
    "control.text_size",
    "control.shortcuts",
    "control.resume",
    "control.help_level",
    "control.help_search",
    "control.mode",
    "control.undo",
    "control.redo",
    "control.step_enabled",
    "control.add_block",
    "control.remove_block",
    "control.move_block",
    "control.timeline",
    "control.before_after",
    "control.quality_strip",
    "control.block_graph",
    "control.inspector",
    "control.trust_bar",
    "control.learn_more",
    "control.batch",
    "control.batch_open",
    "control.report_chapter",
    "control.channel_select",
    "control.events",
    "control.override_rule",
    "control.spectrum_view",
    "control.conclusion",
    "control.conclusion_clear",
    "control.metadata",
    "control.findings",
    "control.tabs",
    "control.sync_panel",
    "control.sync_add",
    "control.rate_check",
    "control.target_output",
    "control.node_library",
    "control.node_options",
    "control.rename_node",
    "control.node_input",
    "control.heatmap_view",
    "control.polezero_view",
    "control.freqresp_view",
    "control.poincare_view",
    "control.histogram_view",
    "control.curve_view",
    "control.values_view",
    "control.values_copy",
    "control.show_saved",
    "control.dock_mode",
    "control.library_search",
    "control.library_all",
    "control.windows_menu",
    "control.figures_view",
    "control.menu_file",
    "control.menu_edit",
    "control.menu_view",
    "control.menu_pipeline",
    "control.menu_scripting",
    "control.menu_help",
    "control.theme",
    "control.status_bar",
    "control.console_input",
    "control.console_output",
    "control.console_stop",
    "control.console_clear",
    "control.console_reload",
    "control.workspace_view",
    "control.workspace_clear",
    "control.editor_view",
    "control.editor_run",
    "control.editor_open",
    "control.editor_save",
    "control.editor_new",
    "control.editor_to_node",
    "control.start_screen",
    "control.start_open",
    "control.start_synth",
    "control.start_script",
    "control.start_template",
    "control.recent_files",
    "control.fit_graph",
    "control.timeline_page",
    "control.timeline_span",
    "control.timeline_overview",
    "control.quit",
    "control.arrange",
    "control.reset_layout",
    "control.help_panel",
    "control.about",
    "control.recent_clear",
    "control.tutorials",
    "control.tutorial_play",
    "control.tutorial_speed",
    "control.tutorial_stop",
    "control.pane_maximise",
    "control.pane_close",
    "control.node_port",
    "control.node_source",
    "control.licence",
    "control.reset_block",
    "control.close_window",
    "control.tab_project",
    "control.tab_import",
    "control.tab_sync",
    "control.tab_clean",
    "control.tab_analyse",
    "control.tab_script",
    "control.tab_trust",
    "control.tab_report",
    "control.synth_kind",
    "control.synth_duration",
    "control.synth_hr",
    "control.synth_noise",
    "control.synth_ectopic",
    "control.synth_mains",
    "control.signal_type",
    "control.checksum",
    "control.log_frequency",
    "control.color_map",
    "control.color_clip",
];

/// What the help panel currently shows (hovered or keyboard-focused control).
#[derive(Default, Clone)]
pub struct HelpFocus {
    pub id: Option<String>,
    pub vars: HashMap<String, String>,
}

pub fn render_box(ui: &mut egui::Ui, help: &RenderedHelp, level: HelpLevel) {
    ui.set_max_width(ui.available_width().min(380.0));
    let p = crate::theme::palette(ui.visuals().dark_mode);
    let line = |ui: &mut egui::Ui, text: egui::RichText| ui.add(egui::Label::new(text).wrap());
    line(ui, crate::theme::semibold(&help.name, 14.0).color(p.text));
    line(ui, egui::RichText::new(&help.what));
    if level != HelpLevel::Expert && !help.purpose.is_empty() {
        line(ui, egui::RichText::new(format!("For: {}", help.purpose)).color(p.text_weak));
    }
    if let Some(now) = &help.right_now {
        // before the first run some values are not known yet
        if !now.contains(['{', '?']) {
            line(ui, egui::RichText::new(format!("Right now: {now}")).color(p.accent));
        }
    }
    if let Some(w) = &help.watch_out {
        line(ui, egui::RichText::new(format!("Watch out: {w}")).color(p.warning));
    }
    if help.has_learn_more {
        line(ui, egui::RichText::new("Learn more: see the Help pane.").small().color(p.text_muted));
    }
}

/// A short plain explanation, silent under the same conditions as the help boxes.
pub trait Tip {
    fn tip(self, text: impl Into<egui::WidgetText>) -> Self;
}

impl Tip for egui::Response {
    fn tip(self, text: impl Into<egui::WidgetText>) -> Self {
        if self.hovered() && self.ctx.data(|d| d.get_temp::<bool>(quiet_id()).unwrap_or(false)) { self } else { self.on_hover_text(text) }
    }
}

fn quiet_id() -> egui::Id {
    egui::Id::unique("help-quiet")
}

/// No boxes when help is switched off. While a tutorial plays, one opens only where the tutorial
/// points on purpose: elsewhere it would cover what is being shown.
pub fn keep_quiet(ctx: &egui::Context, quiet: bool) {
    ctx.data_mut(|d| d.insert_temp(quiet_id(), quiet));
}

/// Attach hover help to a response and record hover/focus for the help panel (L6: keyboard focus too).
pub fn attach(response: egui::Response, id: &str, vars: &HashMap<String, String>, level: HelpLevel, focus: &mut HelpFocus) -> egui::Response {
    if response.hovered() || response.has_focus() {
        focus.id = Some(id.to_string());
        focus.vars = vars.clone();
    }
    // whoever is typing in a field knows it; a box would only cover what appears below
    let typing = response.has_focus() && response.ctx.text_edit_focused();
    let quiet = || response.hovered() && response.ctx.data(|d| d.get_temp::<bool>(quiet_id()).unwrap_or(false));
    if level == HelpLevel::Off || typing || quiet() {
        return response;
    }
    let reg = HelpRegistry::builtin();
    match reg.render(id, vars, level) {
        Some(h) => response.on_hover_ui(|ui| render_box(ui, &h, level)),
        None => response.on_hover_text(format!("(no help text for {id})")),
    }
}

/// Convenience for controls without live values.
pub fn attach_plain(response: egui::Response, id: &str, level: HelpLevel, focus: &mut HelpFocus) -> egui::Response {
    attach(response, id, &HashMap::new(), level, focus)
}

#[cfg(test)]
mod tests {
    use super::*;

    /// L8 for the app: every control id has a help text.
    #[test]
    fn every_app_control_has_help() {
        let reg = HelpRegistry::builtin();
        let missing = reg.missing(CONTROL_HELP_IDS.iter().copied());
        assert!(missing.is_empty(), "missing help for controls: {missing:?}");
        let templates: Vec<String> = fiduwave_pipeline::templates::TEMPLATES.iter().map(|t| format!("template.{}", t.id)).collect();
        let missing = reg.missing(templates.iter().map(|s| s.as_str()));
        assert!(missing.is_empty(), "missing help for templates: {missing:?}");
    }
}
