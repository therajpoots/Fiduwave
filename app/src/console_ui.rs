//! The MATLAB way of working inside the app: a command window, a workspace browser and a
//! script editor over the `fiduwave-mlang` interpreter. Scripts run on a worker thread so
//! the interface never freezes; a Stop button raises the interpreter's cancel flag.

use crate::App;
use crate::dialogs;
use crate::dock::Pane;
use crate::help_ui::attach_plain;
use crate::theme::{self, Icon};
use egui::text::LayoutJob;
use egui::{Color32, RichText, TextFormat};
use fiduwave_help::{count, fmt_num};
use fiduwave_mlang::{Interp, MlError, Value};
use fiduwave_pipeline::Value as PipeValue;
use std::path::PathBuf;
use std::sync::Arc;
use std::sync::atomic::{AtomicBool, Ordering};
use std::sync::mpsc::{Receiver, channel};
use std::time::Instant;

#[derive(Clone, Copy, PartialEq, Eq, Debug)]
pub enum ScriptSource {
    Console,
    Editor,
}

#[derive(Clone, Copy, PartialEq, Eq, Debug)]
pub enum LineKind {
    Command,
    Output,
    Error,
    Info,
}

#[derive(Clone, Debug)]
pub struct ConsoleLine {
    pub kind: LineKind,
    pub text: String,
}

/// What the worker thread sends back when a script has finished.
pub struct ScriptJob {
    pub interp: Box<Interp>,
    pub result: Result<(), MlError>,
    pub output: String,
    pub source: ScriptSource,
    pub elapsed_ms: f64,
}

pub struct ConsoleState {
    /// The interpreter; `None` while a script runs on the worker thread.
    pub interp: Option<Box<Interp>>,
    pub input: String,
    pub history: Vec<String>,
    pub history_pos: Option<usize>,
    pub lines: Vec<ConsoleLine>,
    pub editor: String,
    pub editor_path: Option<PathBuf>,
    pub editor_dirty: bool,
    pub cancel: Arc<AtomicBool>,
    pub running: Option<(Instant, ScriptSource)>,
    pub rx: Option<Receiver<ScriptJob>>,
    pub scroll_to_bottom: bool,
    pub focus_input: bool,
    pub var_filter: String,
    /// Reload the recording variables (x, t, fs, rec) when the interpreter is idle.
    pub pending_recording: bool,
    /// Reload the `results` struct from the last pipeline run when idle.
    pub pending_results: bool,
    /// Figures made by scripts (kept across pipeline runs).
    pub figures: Vec<fiduwave_pipeline::Figure>,
    pub figure_generation: u64,
    /// Number of pipeline figures at the front of `App::figures`; script figures follow.
    pub n_pipeline_figures: usize,
    /// The editor pane consumed F9 this frame (so the global shortcut does not run the script twice).
    pub f9_handled: bool,
    /// Line of the last error in the editor script, shown in red beside the text.
    pub error_line: Option<usize>,
    /// What the name before the cursor may become, after Tab.
    choices: Vec<String>,
}

impl Default for ConsoleState {
    fn default() -> Self {
        let mut lines = Vec::new();
        lines.push(ConsoleLine {
            kind: LineKind::Info,
            text: format!(
                "Fiduwave command window: {} MATLAB-language functions, offline. Type help, help <name> or lookfor <word>.",
                fiduwave_mlang::builtin_count()
            ),
        });
        lines.push(ConsoleLine {
            kind: LineKind::Info,
            text: "A loaded recording is available as x, t, fs and rec; pipeline results as results.<step>.".into(),
        });
        ConsoleState {
            interp: Some(Box::new(Interp::new())),
            input: String::new(),
            history: Vec::new(),
            history_pos: None,
            lines,
            editor: "% Fiduwave script: x, t and fs are the selected channel; rec holds every channel.\n% Press F9 or the Run button to run it. Figures appear in the Figures window.\n[b, a] = butter(4, 40 / (fs / 2));\ny = filtfilt(b, a, x);\nsubplot(2, 1, 1); plot(t, x); title('raw'); xlabel('time (s)');\nsubplot(2, 1, 2); plot(t, y, 'r'); title('filtered'); xlabel('time (s)');\nfprintf('RMS before %.4f, after %.4f\\n', rms(x), rms(y));\n".into(),
            editor_path: None,
            editor_dirty: false,
            cancel: Arc::new(AtomicBool::new(false)),
            running: None,
            rx: None,
            scroll_to_bottom: true,
            focus_input: false,
            var_filter: String::new(),
            pending_recording: false,
            pending_results: false,
            figures: Vec::new(),
            figure_generation: 0,
            n_pipeline_figures: 0,
            f9_handled: false,
            error_line: None,
            choices: Vec::new(),
        }
    }
}

impl ConsoleState {
    pub fn is_running(&self) -> bool {
        self.running.is_some()
    }

    fn push_output(&mut self, text: &str) {
        // `clc` leaves a form-feed marker: everything before the last marker is discarded
        let text = match text.rfind(fiduwave_mlang::builtins::env::CLEAR_MARKER) {
            Some(i) => {
                self.lines.clear();
                &text[i + fiduwave_mlang::builtins::env::CLEAR_MARKER.len()..]
            }
            None => text,
        };
        let trimmed = text.trim_end_matches('\n');
        if trimmed.is_empty() {
            return;
        }
        for line in trimmed.lines() {
            self.lines.push(ConsoleLine { kind: LineKind::Output, text: line.to_string() });
        }
        if self.lines.len() > 5000 {
            let extra = self.lines.len() - 5000;
            self.lines.drain(0..extra);
        }
        self.scroll_to_bottom = true;
    }
}

impl App {
    /// Starts a script on the worker thread; the console shows its output when it finishes.
    pub(crate) fn run_script(&mut self, code: String, source: ScriptSource) {
        if self.console.is_running() {
            self.problem("A script is already running; press Stop first.");
            return;
        }
        self.sync_console_variables();
        let Some(mut interp) = self.console.interp.take() else { return };
        if source == ScriptSource::Console {
            for line in code.lines() {
                self.console.lines.push(ConsoleLine { kind: LineKind::Command, text: line.to_string() });
            }
            if !code.trim().is_empty() && self.console.history.last().map(|h| h != &code).unwrap_or(true) {
                self.console.history.push(code.clone());
            }
            self.console.history_pos = None;
        } else {
            self.console.error_line = None;
            self.console.lines.push(ConsoleLine {
                kind: LineKind::Info,
                text: format!(
                    "Running {}",
                    self.console.editor_path.as_ref().map(|p| p.display().to_string()).unwrap_or_else(|| "the editor script".into())
                ),
            });
        }
        self.console.scroll_to_bottom = true;
        self.console.cancel.store(false, Ordering::SeqCst);
        interp.set_cancel(self.console.cancel.clone());
        interp.script_dir = self.console.editor_path.as_ref().and_then(|p| p.parent().map(|d| d.to_path_buf()));
        let (tx, rx) = channel();
        self.console.rx = Some(rx);
        self.console.running = Some((Instant::now(), source));
        std::thread::spawn(move || {
            let start = Instant::now();
            let result = interp.run(&code);
            let output = interp.take_output();
            let _ = tx.send(ScriptJob { interp, result, output, source, elapsed_ms: start.elapsed().as_secs_f64() * 1000.0 });
        });
    }

    /// Collects a finished script: output, errors, figures and saved files.
    pub(crate) fn poll_script(&mut self) {
        let Some(rx) = &self.console.rx else { return };
        let job = match rx.try_recv() {
            Ok(j) => j,
            Err(std::sync::mpsc::TryRecvError::Empty) => return,
            Err(_) => {
                self.console.rx = None;
                self.console.running = None;
                self.console.interp = Some(Box::new(Interp::new()));
                self.console
                    .lines
                    .push(ConsoleLine { kind: LineKind::Error, text: "The script thread stopped unexpectedly; the workspace was reset.".into() });
                return;
            }
        };
        self.console.rx = None;
        self.console.running = None;
        let mut interp = job.interp;
        self.console.push_output(&job.output);
        match &job.result {
            Ok(()) => {
                if job.source == ScriptSource::Editor {
                    self.console
                        .lines
                        .push(ConsoleLine { kind: LineKind::Info, text: format!("Script finished in {} ms.", fmt_num(job.elapsed_ms)) });
                }
            }
            Err(e) => {
                if job.source == ScriptSource::Editor {
                    self.console.error_line = e.line.map(|l| l as usize);
                }
                let where_ = e.line.map(|l| format!(" (line {l})")).unwrap_or_default();
                self.console.lines.push(ConsoleLine { kind: LineKind::Error, text: format!("Error{where_}: {}", e.message) });
            }
        }
        // figures: convert when the plot model changed
        if interp.plots.generation != self.console.figure_generation {
            self.console.figure_generation = interp.plots.generation;
            self.console.figures = interp.plots.figures.iter().map(fiduwave_pipeline::script_figures::figure_from_doc).collect();
            self.figures.truncate(self.console.n_pipeline_figures);
            self.figures.extend(self.console.figures.iter().cloned());
            self.fig_state.generation += 1;
            self.fig_state.points.clear();
            self.fig_state.mapped.clear();
            if !self.console.figures.is_empty() {
                self.fig_state.selected = self.console.n_pipeline_figures + self.console.figures.len() - 1;
                self.raise_pane(Pane::Figures);
            }
        }
        // saveas / exportgraphics / print requests
        let saves: Vec<(usize, String)> = std::mem::take(&mut interp.plots.saves);
        for (number, path) in saves {
            let Some(fig) = interp.plots.figures.iter().find(|f| f.number == number) else { continue };
            let mut target = PathBuf::from(&path);
            if target.is_relative() {
                let base = self
                    .console
                    .editor_path
                    .as_ref()
                    .and_then(|p| p.parent().map(|d| d.to_path_buf()))
                    .unwrap_or_else(|| std::env::current_dir().unwrap_or_default());
                target = base.join(target);
            }
            if target.extension().map(|e| e != "svg").unwrap_or(true) {
                target.set_extension("svg");
            }
            let svg = fiduwave_provenance::figure_svg(&fiduwave_pipeline::script_figures::figure_from_doc(fig), self.fig_state.export_dark);
            match std::fs::write(&target, svg) {
                Ok(_) => self.console.lines.push(ConsoleLine { kind: LineKind::Info, text: format!("Saved {}", target.display()) }),
                Err(e) => self.console.lines.push(ConsoleLine { kind: LineKind::Error, text: format!("Could not save {}: {e}", target.display()) }),
            }
        }
        self.console.scroll_to_bottom = true;
        self.console.focus_input = job.source == ScriptSource::Console;
        self.console.interp = Some(interp);
    }

    /// Loads the recording and the last pipeline results into the workspace when needed.
    pub(crate) fn sync_console_variables(&mut self) {
        let Some(interp) = self.console.interp.as_mut() else { return };
        if self.console.pending_recording {
            self.console.pending_recording = false;
            if let Some(rec) = &self.recording {
                let channel = rec.channels.get(self.channel).map(|c| c.name.clone());
                fiduwave_mlang::host::load_recording(interp, rec, channel.as_deref());
            }
        }
        if self.console.pending_results {
            self.console.pending_results = false;
            if let Some(res) = &self.result {
                let mut results = fiduwave_mlang::Struct::new();
                for step in &self.pipeline.steps {
                    let Some(out) = res.outputs.get(&step.id) else { continue };
                    let mut s = fiduwave_mlang::Struct::new();
                    s.set("block", Value::str(&step.block));
                    match &out.value {
                        PipeValue::Signal(c) => {
                            s.set("y", fiduwave_mlang::host::column(&c.data));
                            s.set("t", fiduwave_mlang::host::column(&fiduwave_mlang::host::time_axis(c)));
                            s.set("fs", Value::scalar(c.fs));
                            s.set("unit", Value::str(c.unit.symbol()));
                            s.set("name", Value::str(&c.name));
                        }
                        PipeValue::Multi(chs) => {
                            let items: Vec<Value> = chs.iter().map(|c| Value::Struct(fiduwave_mlang::host::channel_struct(c))).collect();
                            s.set("channels", Value::Cell(fiduwave_mlang::Cell::row(items)));
                        }
                        PipeValue::Peaks { idx, fs, t_s } => {
                            s.set("peaks", fiduwave_mlang::host::column(&idx.iter().map(|i| *i as f64 + 1.0).collect::<Vec<_>>()));
                            s.set("t", fiduwave_mlang::host::column(t_s));
                            s.set("fs", Value::scalar(*fs));
                        }
                        PipeValue::Rr(r) => {
                            s.set("rr", fiduwave_mlang::host::column(&r.rr_ms));
                            s.set("t", fiduwave_mlang::host::column(&r.t_s));
                        }
                        PipeValue::Spectrum(sp) => {
                            s.set("f", fiduwave_mlang::host::column(&sp.freqs_hz));
                            s.set("pxx", fiduwave_mlang::host::column(&sp.power));
                        }
                        PipeValue::Waveform { t_s, y, .. } => {
                            s.set("y", fiduwave_mlang::host::column(y));
                            s.set("t", fiduwave_mlang::host::column(t_s));
                        }
                        PipeValue::Matrix(m) => {
                            let mut mm = fiduwave_mlang::Matrix::zeros(m.rows, m.cols);
                            for i in 0..m.rows {
                                for j in 0..m.cols {
                                    mm.set(i, j, m.data[i * m.cols + j]);
                                }
                            }
                            s.set("matrix", Value::Num(mm));
                            if m.x.len() == m.cols {
                                s.set("x", fiduwave_mlang::host::column(&m.x));
                            }
                            if m.y.len() == m.rows {
                                s.set("y_axis", fiduwave_mlang::host::column(&m.y));
                            }
                        }
                        _ => {}
                    }
                    if !out.scalars.is_empty() {
                        let mut sc = fiduwave_mlang::Struct::new();
                        for (k, v) in &out.scalars {
                            sc.set(&fiduwave_mlang::host::variable_name(k), Value::scalar(v.value));
                        }
                        s.set("scalars", Value::Struct(sc));
                    }
                    results.set(&fiduwave_mlang::host::variable_name(&step.id), Value::Struct(s));
                }
                interp.set_var("results", Value::Struct(results));
                interp.extra_help.insert(
                    "results".into(),
                    "Outputs of the last pipeline run: results.<step>.y (samples), .t, .fs, .peaks, .rr, .f, .pxx, .matrix and .scalars.<name>."
                        .into(),
                );
            }
        }
    }

    /// The command window pane.
    pub(crate) fn console_window(&mut self, ui: &mut egui::Ui) {
        let level = self.help_level;
        let dark = self.dark;
        let p = theme::palette(dark);
        self.sync_console_variables();
        let running = self.console.is_running();
        ui.horizontal(|ui| {
            let r = theme::tool_button(ui, Icon::Clear, "Clear", !running);
            if attach_plain(r, "control.console_clear", level, &mut self.focus).clicked() {
                self.console.lines.clear();
            }
            let r = theme::tool_button(ui, Icon::Stop, "Stop", running);
            let r = attach_plain(r, "control.console_stop", level, &mut self.focus);
            if r.clicked() {
                self.console.cancel.store(true, Ordering::SeqCst);
            }
            let r = theme::tool_button(ui, Icon::Refresh, "Reload variables", !running && self.recording.is_some());
            if attach_plain(r, "control.console_reload", level, &mut self.focus).clicked() {
                self.console.pending_recording = true;
                self.console.pending_results = self.result.is_some();
                self.console.lines.push(ConsoleLine { kind: LineKind::Info, text: "Recording and result variables reloaded.".into() });
            }
            if let Some((start, _)) = self.console.running {
                ui.spinner();
                ui.label(RichText::new(format!("running {:.1} s", start.elapsed().as_secs_f64())).small().weak());
                ui.ctx().request_repaint_after(std::time::Duration::from_millis(100));
            } else {
                let n = self.console.interp.as_ref().map(|i| i.variable_count()).unwrap_or(0);
                ui.label(RichText::new(format!("{} in the workspace", count(n, "variable"))).small().weak());
            }
        });
        let input_h = 34.0 + HINT;
        let avail = ui.available_height() - input_h - 12.0;
        let frame = egui::Frame::new().fill(p.bg_input).stroke(egui::Stroke::new(1.0, p.border)).corner_radius(6.0).inner_margin(8.0);
        let out_resp = frame.show(ui, |ui| {
            ui.set_min_height(avail.max(60.0));
            ui.set_max_height(avail.max(60.0));
            ui.style_mut().interaction.selectable_labels = true;
            let scroll =
                egui::ScrollArea::vertical().id_salt("console_out").auto_shrink([false, false]).stick_to_bottom(self.console.scroll_to_bottom);
            scroll.show(ui, |ui| {
                ui.spacing_mut().item_spacing.y = 1.0;
                for line in &self.console.lines {
                    let (prefix, color) = match line.kind {
                        LineKind::Command => (">> ", p.accent),
                        LineKind::Output => ("", p.text),
                        LineKind::Error => ("", p.danger),
                        LineKind::Info => ("", p.text_muted),
                    };
                    ui.label(RichText::new(format!("{prefix}{}", line.text)).monospace().color(color));
                }
                if self.console.scroll_to_bottom {
                    ui.scroll_to_cursor(Some(egui::Align::BOTTOM));
                }
            });
        });
        attach_plain(out_resp.response, "control.console_output", level, &mut self.focus);
        self.console.scroll_to_bottom = false;
        // input line: Enter runs, Shift+Enter adds a line, Up/Down walk the history
        let input_id = egui::Id::unique("console_input");
        let has_focus = ui.ctx().memory(|m| m.has_focus(input_id));
        let mut submit = false;
        if has_focus && !running && ui.input_mut(|i| i.consume_key(egui::Modifiers::NONE, egui::Key::Tab)) {
            self.complete_name(ui.ctx(), input_id, false);
        }
        if has_focus && !running {
            let single_line = !self.console.input.contains('\n');
            ui.input_mut(|i| {
                if i.consume_key(egui::Modifiers::NONE, egui::Key::Enter) {
                    submit = true;
                }
                if single_line && i.consume_key(egui::Modifiers::NONE, egui::Key::ArrowUp) {
                    let n = self.console.history.len();
                    if n > 0 {
                        let pos = match self.console.history_pos {
                            Some(k) => k.saturating_sub(1),
                            None => n - 1,
                        };
                        self.console.history_pos = Some(pos);
                        self.console.input = self.console.history[pos].clone();
                    }
                }
                if single_line && i.consume_key(egui::Modifiers::NONE, egui::Key::ArrowDown) {
                    if let Some(k) = self.console.history_pos {
                        if k + 1 < self.console.history.len() {
                            self.console.history_pos = Some(k + 1);
                            self.console.input = self.console.history[k + 1].clone();
                        } else {
                            self.console.history_pos = None;
                            self.console.input.clear();
                        }
                    }
                }
            });
        }
        ui.horizontal(|ui| {
            ui.label(RichText::new(">>").monospace().color(p.accent));
            let edit = egui::TextEdit::multiline(&mut self.console.input)
                .id(input_id)
                .font(egui::TextStyle::Monospace)
                .desired_rows(1)
                .desired_width(f32::INFINITY)
                .hint_text("type a command, for example  pwelch(x, [], [], [], fs)  or  help butter")
                .lock_focus(true);
            let r = ui.add_enabled(!running, edit);
            crate::tour::mark(ui.ctx(), || "console-input".into(), r.rect);
            if r.changed() {
                self.console.choices.clear();
            }
            let r = attach_plain(r, "control.console_input", level, &mut self.focus);
            if self.console.focus_input {
                r.request_focus();
                self.console.focus_input = false;
            }
        });
        self.hint_line(ui, &before_cursor(ui.ctx(), input_id, &self.console.input));
        if submit {
            let code = self.console.input.trim().to_string();
            self.console.choices.clear();
            self.console.input.clear();
            self.console.focus_input = true;
            if !code.is_empty() {
                self.run_script(code, ScriptSource::Console);
            }
        }
    }

    /// The workspace browser pane: every variable with its size, class and a preview.
    pub(crate) fn workspace_window(&mut self, ui: &mut egui::Ui) {
        let level = self.help_level;
        let dark = self.dark;
        let p = theme::palette(dark);
        self.sync_console_variables();
        let running = self.console.is_running();
        let mut show_var: Option<String> = None;
        let mut clear_all = false;
        ui.horizontal(|ui| {
            let r = ui.add(egui::TextEdit::singleline(&mut self.console.var_filter).hint_text("filter").desired_width(140.0));
            attach_plain(r, "control.workspace_view", level, &mut self.focus);
            let r = theme::tool_button(ui, Icon::Clear, "Clear all", !running);
            if attach_plain(r, "control.workspace_clear", level, &mut self.focus).clicked() {
                clear_all = true;
            }
        });
        let Some(interp) = self.console.interp.as_ref() else {
            ui.label(RichText::new("A script is running; the variables appear when it finishes.").weak());
            return;
        };
        let mut vars = interp.variable_refs();
        vars.sort_by(|a, b| a.0.to_lowercase().cmp(&b.0.to_lowercase()));
        let needle = self.console.var_filter.trim().to_lowercase();
        let rows: Vec<(String, String, String, String)> = vars
            .iter()
            .filter(|(n, _)| needle.is_empty() || n.to_lowercase().contains(&needle))
            .map(|(n, v)| {
                let (r, c) = v.size();
                (n.to_string(), preview(v), format!("{r}x{c}"), v.class_name().to_string())
            })
            .collect();
        let r = ui.label(RichText::new(count(rows.len(), "variable")).small().weak());
        attach_plain(r, "control.workspace_view", level, &mut self.focus);
        egui::ScrollArea::vertical().id_salt("workspace_vars").auto_shrink([false, false]).show(ui, |ui| {
            egui::Grid::new("workspace_grid").num_columns(4).striped(true).spacing([12.0, 4.0]).min_col_width(40.0).show(ui, |ui| {
                ui.label(theme::semibold("Name", 12.5).color(p.text_muted));
                ui.label(theme::semibold("Value", 12.5).color(p.text_muted));
                ui.label(theme::semibold("Size", 12.5).color(p.text_muted));
                ui.label(theme::semibold("Class", 12.5).color(p.text_muted));
                ui.end_row();
                for (name, value, size, class) in &rows {
                    let r = ui.selectable_label(false, RichText::new(name).monospace().color(p.accent));
                    if attach_plain(r, "control.workspace_view", level, &mut self.focus).clicked() {
                        show_var = Some(name.clone());
                    }
                    ui.label(RichText::new(value).monospace().small());
                    ui.label(RichText::new(size).small().weak());
                    ui.label(RichText::new(class).small().weak());
                    ui.end_row();
                }
            });
        });
        if clear_all {
            if let Some(interp) = self.console.interp.as_mut() {
                interp.clear_all();
                self.console.lines.push(ConsoleLine { kind: LineKind::Info, text: "Workspace cleared.".into() });
            }
        }
        if let Some(name) = show_var {
            if let Some(interp) = self.console.interp.as_mut() {
                if let Some(v) = interp.get_var(&name).cloned() {
                    interp.display(&name, &v);
                    let out = interp.take_output();
                    self.console.push_output(&out);
                    self.open_pane(Pane::Console);
                }
            }
        }
    }

    /// The script editor pane.
    pub(crate) fn script_editor_window(&mut self, ui: &mut egui::Ui) {
        let level = self.help_level;
        let dark = self.dark;
        let p = theme::palette(dark);
        let running = self.console.is_running();
        let mut run_code: Option<String> = None;
        let mut to_node = false;
        ui.horizontal(|ui| {
            let r = theme::tool_button(ui, Icon::New, "New", true);
            if attach_plain(r, "control.editor_new", level, &mut self.focus).clicked() {
                self.replace_script(String::new(), None);
            }
            let r = theme::tool_button(ui, Icon::FolderOpen, "Open", true);
            if attach_plain(r, "control.editor_open", level, &mut self.focus).clicked() {
                if let Some(path) = dialogs::pick_file(Some(("MATLAB script", &["m", "txt"]))) {
                    self.open_script(path);
                }
            }
            let r = theme::tool_button(ui, Icon::Save, "Save", true);
            if attach_plain(r, "control.editor_save", level, &mut self.focus).clicked() {
                self.save_script(false);
            }
            if attach_plain(theme::tool_button(ui, Icon::SaveAs, "Save as", true), "control.editor_save", level, &mut self.focus).clicked() {
                self.save_script(true);
            }
            ui.separator();
            let r = theme::primary_button(ui, Icon::Play, "Run (F9)", !running, dark);
            if attach_plain(r, "control.editor_run", level, &mut self.focus).clicked() {
                run_code = Some(self.console.editor.clone());
            }
            let r = theme::tool_button(ui, Icon::Nodes, "To pipeline node", self.pipeline.steps.len() < 500);
            if attach_plain(r, "control.editor_to_node", level, &mut self.focus).clicked() {
                to_node = true;
            }
            let name = self
                .console
                .editor_path
                .as_ref()
                .map(|p| p.file_name().map(|n| n.to_string_lossy().to_string()).unwrap_or_default())
                .unwrap_or_else(|| "untitled.m".into());
            ui.label(RichText::new(format!("{name}{}", if self.console.editor_dirty { " *" } else { "" })).small().weak());
        });
        let writing = ui.ctx().memory(|m| m.has_focus(editor_id()));
        // Tab behind a name completes it, elsewhere it indents
        if writing && ui.input(|i| i.key_pressed(egui::Key::Tab) && i.modifiers.is_none()) && self.complete_name(ui.ctx(), editor_id(), true) {
            ui.input_mut(|i| i.consume_key(egui::Modifiers::NONE, egui::Key::Tab));
        }
        let text = self.console.editor.clone();
        let mut layouter = |ui: &egui::Ui, buf: &dyn egui::TextBuffer, wrap_width: f32| {
            let job = highlight(buf.as_str(), ui.style(), dark, wrap_width);
            ui.painter().layout_job(job)
        };
        let frame = egui::Frame::new().fill(p.bg_input).stroke(egui::Stroke::new(1.0, p.border)).corner_radius(6.0).inner_margin(6.0);
        let mut selection: Option<String> = None;
        let height = (ui.available_height() - HINT - 18.0).max(60.0);
        let resp = frame.show(ui, |ui| {
            egui::ScrollArea::both()
                .id_salt("script_editor")
                .auto_shrink([false, false])
                .max_height(height)
                .show(ui, |ui| {
                    ui.horizontal_top(|ui| {
                        // room for the line numbers, which are drawn beside the lines once those have their place
                        let font = egui::TextStyle::Monospace.resolve(ui.style());
                        let digits = text.split('\n').count().to_string().len().max(3);
                        let digit = ui.painter().layout_no_wrap("0".into(), font.clone(), p.text_muted).size().x;
                        let (numbers, _) = ui.allocate_exact_size(egui::vec2(digits as f32 * digit + 4.0, 1.0), egui::Sense::hover());
                        let edit = egui::TextEdit::multiline(&mut self.console.editor)
                            .id(editor_id())
                            .code_editor()
                            .desired_width(f32::INFINITY)
                            .desired_rows(24)
                            .lock_focus(true)
                            .layouter(&mut layouter);
                        let out = edit.show(ui);
                        // a long line may take several rows and still has one number; the line of the last error is red
                        let mut number = 1;
                        let mut is_first = true;
                        for row in &out.galley.rows {
                            if is_first {
                                let color = if Some(number) == self.console.error_line { p.danger } else { p.text_muted };
                                ui.painter().text(
                                    egui::pos2(numbers.max.x, out.galley_pos.y + row.min_y()),
                                    egui::Align2::RIGHT_TOP,
                                    number,
                                    font.clone(),
                                    color,
                                );
                            }
                            is_first = row.ends_with_newline;
                            number += usize::from(row.ends_with_newline);
                        }
                        if let Some(range) = out.state.cursor.char_range() {
                            if !range.is_empty() {
                                selection = Some(range.slice_str(&text).to_string());
                            }
                        }
                        crate::tour::mark(ui.ctx(), || "editor-text".into(), out.response.response.rect);
                        out.response.response
                    })
                    .inner
                })
                .inner
        });
        let r = attach_plain(resp.inner, "control.editor_view", level, &mut self.focus);
        if r.changed() {
            self.console.editor_dirty = true;
            self.console.choices.clear();
        }
        let before = if writing { before_cursor(ui.ctx(), editor_id(), &self.console.editor) } else { String::new() };
        self.hint_line(ui, &before);
        // F9 runs the selection when there is one, else the whole script
        if !running && ui.input(|i| i.key_pressed(egui::Key::F9)) {
            run_code = Some(selection.clone().unwrap_or_else(|| self.console.editor.clone()));
            self.console.f9_handled = true;
        }
        if let Some(code) = run_code {
            self.open_pane(Pane::Console);
            self.run_script(code, ScriptSource::Editor);
        }
        if to_node {
            self.script_to_node();
        }
    }

    /// Tab: finish the name before the cursor as far as it is clear, and show what it may become.
    /// False when there is nothing to finish.
    fn complete_name(&mut self, ctx: &egui::Context, id: egui::Id, in_editor: bool) -> bool {
        use fiduwave_mlang::complete::{common_start, word_before};
        let Some(interp) = &self.console.interp else { return false };
        let text = if in_editor { &mut self.console.editor } else { &mut self.console.input };
        let before = before_cursor(ctx, id, text);
        let word = word_before(&before);
        let found = interp.completions(word);
        if found.is_empty() {
            return false;
        }
        let new = common_start(&found);
        if new.len() > word.len() {
            text.replace_range(before.len() - word.len()..before.len(), new);
            let at = before.chars().count() + new.chars().count() - word.chars().count();
            let mut state = egui::text_edit::TextEditState::load(ctx, id).unwrap_or_default();
            state.cursor.set_char_range(Some(egui::text::CCursorRange::one(egui::text::CCursor::new(at))));
            state.store(ctx, id);
            self.console.editor_dirty |= in_editor;
        }
        self.console.choices = if found.len() > 1 { found } else { Vec::new() };
        true
    }

    /// One quiet line under a field for code: what the name may become, or how the function is
    /// called whose arguments are being typed.
    fn hint_line(&self, ui: &mut egui::Ui, before: &str) {
        use fiduwave_mlang::complete::{open_calls, word_before};
        let p = theme::palette(self.dark);
        let (rect, _) = ui.allocate_exact_size(egui::vec2(ui.available_width(), HINT), egui::Sense::hover());
        let mut job = LayoutJob::default();
        let mut add = |text: String, color: Color32| job.append(&text, 0.0, TextFormat::simple(egui::FontId::monospace(12.0), color));
        if !self.console.choices.is_empty() {
            add(self.console.choices.join("   "), p.accent);
        } else if let Some(interp) = &self.console.interp {
            let line = before.rsplit('\n').next().unwrap_or("");
            let mut names = open_calls(line);
            names.insert(0, word_before(line));
            if let Some((signature, what)) = names.iter().rev().find_map(|n| interp.hint(n)) {
                add(signature, p.text_weak);
                add(format!("   {what}"), p.text_muted);
            }
        }
        job.wrap = egui::text::TextWrapping::truncate_at_width(rect.width() - 8.0);
        let galley = ui.painter().layout_job(job);
        ui.painter().galley(rect.min + egui::vec2(4.0, 1.0), galley, p.text_muted);
    }

    /// Put the script of the editor into the pipeline as a step of its own.
    pub(crate) fn script_to_node(&mut self) {
        let code = self.console.editor.clone();
        let after = self.selected.clone().or_else(|| self.pipeline.steps.last().map(|s| s.id.clone()));
        self.apply_graph_actions(vec![crate::node_editor::GraphAction::Add {
            block: "script.matlab".into(),
            at: None,
            join: crate::node_editor::Join::Behind(after),
        }]);
        // the new step is the selected one now; its code belongs to the same undo step
        if let Some(step) = self.selected.clone() {
            if let Some(st) = self.pipeline.step_mut(&step).filter(|s| s.block == "script.matlab") {
                st.params.insert("code".into(), fiduwave_signal_model::ParamValue::Str(code));
            }
            self.node_dialog = Some(step);
        }
        self.open_pane(Pane::Nodes);
    }

    /// Another script takes the place of the one in the editor.
    fn replace_script(&mut self, text: String, path: Option<PathBuf>) {
        let lost = self.console.editor_dirty && !self.console.editor.trim().is_empty();
        self.status = match &path {
            Some(p) => format!("Opened {}", p.display()),
            None => "A new, empty script.".into(),
        };
        if lost {
            self.status += " Ctrl+Z in the editor brings the unsaved text back.";
        }
        self.console.editor = text;
        self.console.editor_path = path;
        self.console.editor_dirty = false;
        self.console.error_line = None;
    }

    pub(crate) fn open_script(&mut self, path: PathBuf) -> bool {
        match std::fs::read_to_string(&path) {
            Ok(text) => {
                self.replace_script(text, Some(path));
                true
            }
            Err(e) => {
                self.problem(format!("Could not read {}: {e}", path.display()));
                false
            }
        }
    }

    pub(crate) fn save_script(&mut self, ask: bool) {
        let path = if ask || self.console.editor_path.is_none() {
            dialogs::save_file(("MATLAB script", &["m"]), "script.m")
        } else {
            self.console.editor_path.clone()
        };
        if let Some(path) = path {
            match std::fs::write(&path, &self.console.editor) {
                Ok(_) => {
                    self.saved(&path, "");
                    self.console.editor_path = Some(path);
                    self.console.editor_dirty = false;
                }
                Err(e) => self.problem(format!("Could not save: {e}")),
            }
        }
    }
}

/// Height of the line that explains what is being typed.
const HINT: f32 = 17.0;

/// The text of a field up to its cursor.
fn before_cursor(ctx: &egui::Context, id: egui::Id, text: &str) -> String {
    let at = egui::text_edit::TextEditState::load(ctx, id).and_then(|s| s.cursor.char_range()).map(|r| r.primary.index.0);
    match at {
        Some(at) => text.chars().take(at).collect(),
        None => text.to_string(),
    }
}

/// The text field of the script editor, for whoever has to know whether it is being typed in.
pub(crate) fn editor_id() -> egui::Id {
    egui::Id::unique("script_editor_text")
}

/// One-line preview of a value for the workspace browser.
fn preview(v: &Value) -> String {
    const MAX: usize = 48;
    let s = match v {
        Value::Num(m) if m.numel() == 0 => "[]".to_string(),
        Value::Num(m) if m.numel() == 1 => {
            if m.logical {
                if m.re[0] != 0.0 { "true".into() } else { "false".into() }
            } else if m.is_complex() {
                format!("{} {} {}i", fmt_num(m.re[0]), if m.at_im(0) < 0.0 { "-" } else { "+" }, fmt_num(m.at_im(0).abs()))
            } else {
                fmt_num(m.re[0])
            }
        }
        Value::Num(m) if m.numel() <= 8 && (m.rows == 1 || m.cols == 1) => {
            let vals: Vec<String> = m.re.iter().map(|x| fmt_num(*x)).collect();
            format!("[{}]", vals.join(if m.rows == 1 { " " } else { "; " }))
        }
        Value::Num(m) => {
            let head: Vec<String> = m.re.iter().take(4).map(|x| fmt_num(*x)).collect();
            format!("{}x{} {} [{} ...]", m.rows, m.cols, v.class_name(), head.join(" "))
        }
        Value::Str(s) => format!("'{}'", s.replace('\n', " ")),
        Value::Cell(c) => format!("{}x{} cell", c.rows, c.cols),
        Value::Struct(s) => format!(
            "struct with {}: {}",
            count(s.fields.len(), "field"),
            s.fields.iter().map(|(k, _)| k.as_str()).take(6).collect::<Vec<_>>().join(", ")
        ),
        Value::Func(f) => f.text.clone(),
        Value::Colon => "':'".into(),
    };
    if s.chars().count() > MAX { format!("{}...", s.chars().take(MAX).collect::<String>()) } else { s }
}

const KEYWORDS: &[&str] = &[
    "if",
    "else",
    "elseif",
    "end",
    "for",
    "while",
    "function",
    "return",
    "break",
    "continue",
    "switch",
    "case",
    "otherwise",
    "try",
    "catch",
    "global",
    "persistent",
    "parfor",
    "do",
    "until",
    "endif",
    "endfor",
    "endwhile",
    "endfunction",
];

/// Syntax colouring for the editor: comments, strings, numbers, keywords and known functions.
pub(crate) fn highlight(src: &str, style: &egui::Style, dark: bool, wrap_width: f32) -> LayoutJob {
    let p = theme::palette(dark);
    let font = egui::TextStyle::Monospace.resolve(style);
    let plain = TextFormat { font_id: font.clone(), color: p.text, ..Default::default() };
    let comment = TextFormat {
        font_id: font.clone(),
        color: if dark { Color32::from_rgb(110, 160, 110) } else { Color32::from_rgb(40, 130, 40) },
        italics: true,
        ..Default::default()
    };
    let string = TextFormat {
        font_id: font.clone(),
        color: if dark { Color32::from_rgb(200, 140, 110) } else { Color32::from_rgb(160, 60, 30) },
        ..Default::default()
    };
    let number = TextFormat {
        font_id: font.clone(),
        color: if dark { Color32::from_rgb(181, 206, 168) } else { Color32::from_rgb(20, 110, 100) },
        ..Default::default()
    };
    let keyword = TextFormat {
        font_id: font.clone(),
        color: if dark { Color32::from_rgb(90, 160, 255) } else { Color32::from_rgb(0, 60, 200) },
        ..Default::default()
    };
    let function = TextFormat {
        font_id: font.clone(),
        color: if dark { Color32::from_rgb(220, 200, 120) } else { Color32::from_rgb(120, 80, 0) },
        ..Default::default()
    };
    let mut job = LayoutJob::default();
    job.wrap.max_width = wrap_width;
    if src.len() > 200_000 {
        job.append(src, 0.0, plain);
        return job;
    }
    let bytes = src.as_bytes();
    let mut i = 0;
    let mut prev_token_allows_transpose = false;
    while i < bytes.len() {
        let c = bytes[i] as char;
        if c == '%' || c == '#' {
            let end = src[i..].find('\n').map(|k| i + k).unwrap_or(bytes.len());
            job.append(&src[i..end], 0.0, comment.clone());
            i = end;
            prev_token_allows_transpose = false;
            continue;
        }
        if c == '"' || (c == '\'' && !prev_token_allows_transpose) {
            let quote = c;
            let mut j = i + 1;
            while j < bytes.len() {
                if bytes[j] as char == quote {
                    if j + 1 < bytes.len() && bytes[j + 1] as char == quote {
                        j += 2;
                        continue;
                    }
                    j += 1;
                    break;
                }
                if bytes[j] as char == '\n' {
                    break;
                }
                j += 1;
            }
            job.append(&src[i..j], 0.0, string.clone());
            i = j;
            prev_token_allows_transpose = true;
            continue;
        }
        if c.is_ascii_digit() || (c == '.' && i + 1 < bytes.len() && (bytes[i + 1] as char).is_ascii_digit()) {
            let mut j = i;
            while j < bytes.len()
                && ((bytes[j] as char).is_ascii_alphanumeric()
                    || bytes[j] as char == '.'
                    || ((bytes[j] as char == '+' || bytes[j] as char == '-') && j > i && matches!(bytes[j - 1] as char, 'e' | 'E')))
            {
                j += 1;
            }
            job.append(&src[i..j], 0.0, number.clone());
            i = j;
            prev_token_allows_transpose = true;
            continue;
        }
        if c.is_ascii_alphabetic() || c == '_' {
            let mut j = i;
            while j < bytes.len() && ((bytes[j] as char).is_ascii_alphanumeric() || bytes[j] as char == '_') {
                j += 1;
            }
            let word = &src[i..j];
            let fmt = if KEYWORDS.contains(&word) {
                keyword.clone()
            } else if fiduwave_mlang::builtins::lookup(word).is_some() {
                function.clone()
            } else {
                plain.clone()
            };
            job.append(word, 0.0, fmt);
            i = j;
            prev_token_allows_transpose = !KEYWORDS.contains(&word);
            continue;
        }
        // one character of punctuation or whitespace
        let ch_len = src[i..].chars().next().map(|ch| ch.len_utf8()).unwrap_or(1);
        job.append(&src[i..i + ch_len], 0.0, plain.clone());
        prev_token_allows_transpose = matches!(c, ')' | ']' | '}' | '\'' | '.');
        if c.is_whitespace() {
            prev_token_allows_transpose = false;
        }
        i += ch_len;
    }
    job
}
