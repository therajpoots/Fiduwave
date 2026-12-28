//! Fiduwave desktop application. Fully offline; no network code anywhere in the dependency tree.
//!
//! Layout: a docked workspace (egui_tiles) of editor panes (Signals, Timeline, Node editor,
//! Library, Inspector, Findings, Trust, Report, Spectrum, Heat map, Pole–zero, Frequency response,
//! Poincaré, Histogram, Curve, Values, Help, Sync) that can be tabbed, split and resized, with
//! workspace presets in the tab row and a trust bar at the bottom. A Blender-style floating-window
//! mode over a dark desk remains available.
mod batch;
mod cache;
mod chrome;
mod console_ui;
mod dialogs;
mod dock;
mod figures_ui;
mod help_ui;
mod import_ui;
mod node_editor;
mod notices;
mod plots;
pub mod raster;
mod report_ui;
mod session;
mod sync_ui;
mod theme;
mod timeline;
pub mod tour;
mod tutorials;
#[cfg(test)]
mod ui_tests;
mod views;

use dock::Pane;
use eframe::egui;
use egui::{Color32, Rect, RichText, pos2};
use fiduwave_help::{HelpLevel, HelpRegistry, count, fmt_duration, fmt_num, fmt_value, plain_name, with_unit};
use fiduwave_io::guess;
use fiduwave_pipeline::{
    Category, Figure, ParamDef, ParamKind, Pipeline, RunOptions, RunResult, StepOutput, StepStatus, Value, block, exec::help_vars, names_of,
    templates,
};
use fiduwave_provenance::{TrustCard, write_report_folder};
use fiduwave_robustness::{RobustnessReport, Strategy, analyse_with, variants};
use fiduwave_rules::Severity;
use fiduwave_signal_model::{Channel, ParamValue, Params, Recording, SignalType, Species};
use help_ui::{HelpFocus, Tip, attach, attach_plain};
use node_editor::{GraphAction, Join, NodeGraphState, NodeInfo, SOURCE};
use std::collections::HashMap;
use std::path::{Path, PathBuf};
use std::sync::Arc;
use std::sync::atomic::{AtomicBool, AtomicUsize, Ordering};
use std::sync::mpsc::{Receiver, channel};
use std::time::Instant;
use theme::Icon;

#[derive(Clone, Copy, PartialEq, Eq)]
pub(crate) enum Tab {
    Project,
    Import,
    Sync,
    Clean,
    Analyse,
    Script,
    Trust,
    Report,
}

impl Tab {
    pub(crate) const ALL: [Tab; 8] = [Tab::Project, Tab::Import, Tab::Sync, Tab::Clean, Tab::Analyse, Tab::Script, Tab::Trust, Tab::Report];
    pub(crate) fn label(&self) -> &'static str {
        match self {
            Tab::Project => "Project",
            Tab::Import => "Import",
            Tab::Sync => "Sync",
            Tab::Clean => "Clean",
            Tab::Analyse => "Analyse",
            Tab::Script => "Script",
            Tab::Trust => "Trust",
            Tab::Report => "Report",
        }
    }
    pub(crate) fn help_id(&self) -> &'static str {
        match self {
            Tab::Project => "control.tab_project",
            Tab::Import => "control.tab_import",
            Tab::Sync => "control.tab_sync",
            Tab::Clean => "control.tab_clean",
            Tab::Analyse => "control.tab_analyse",
            Tab::Script => "control.tab_script",
            Tab::Trust => "control.tab_trust",
            Tab::Report => "control.tab_report",
        }
    }
    pub(crate) fn icon(&self) -> Icon {
        match self {
            Tab::Project => Icon::Home,
            Tab::Import => Icon::Import,
            Tab::Sync => Icon::Link,
            Tab::Clean => Icon::Filter,
            Tab::Analyse => Icon::Diagnostic,
            Tab::Script => Icon::Code,
            Tab::Trust => Icon::Shield,
            Tab::Report => Icon::Report,
        }
    }
}

/// Which editor windows are open in floating mode (the workspace).
#[derive(Clone, PartialEq, Eq)]
struct Workspace {
    open: Vec<Pane>,
}

impl Workspace {
    fn preset(tab: Tab) -> Workspace {
        let layout = dock::preset(tab.label());
        let open: Vec<Pane> = layout.columns.iter().flat_map(|(_, rows)| rows.iter().flat_map(|(_, panes)| panes.iter().copied())).collect();
        Workspace { open }
    }

    fn is_open(&self, p: Pane) -> bool {
        self.open.contains(&p)
    }

    fn set(&mut self, p: Pane, on: bool) {
        if on && !self.is_open(p) {
            self.open.push(p);
        } else if !on {
            self.open.retain(|q| *q != p);
        }
    }
}

enum Job {
    Run(Result<RunResult, String>),
    Robust(Result<RobustnessReport, String>),
    /// What the job is doing right now.
    Progress(String),
    Batch(Result<batch::BatchResult, String>),
}

/// A job that is running in the background.
pub(crate) struct Work {
    what: String,
    /// Raised to end the job before its next step.
    stop: Arc<AtomicBool>,
    done: Arc<AtomicUsize>,
    /// How many parts there are, and what one of them is called.
    parts: (usize, &'static str),
    since: Instant,
    /// A batch run finishes in good order when it is stopped: what it has done so far is kept.
    keeps_parts: bool,
}

impl Work {
    fn new(what: impl Into<String>, parts: (usize, &'static str)) -> Work {
        Work { what: what.into(), stop: Default::default(), done: Default::default(), parts, since: Instant::now(), keeps_parts: false }
    }

    /// Most runs end within the blink of an eye: nothing flickers for them.
    pub(crate) fn is_slow(&self) -> bool {
        self.since.elapsed().as_millis() > 250
    }

    /// "Running the pipeline, step 3 of 8"
    pub(crate) fn text(&self) -> String {
        match self.parts {
            (0 | 1, _) => self.what.clone(),
            (n, part) => format!("{}, {part} {} of {n}", self.what, (self.done.load(Ordering::Relaxed) + 1).min(n)),
        }
    }
}

/// A state of the pipeline that undo can bring back, with the file it belongs to.
#[derive(Clone)]
struct Version {
    pipeline: Pipeline,
    file: Option<PathBuf>,
}

/// The dialog that makes test recordings.
#[derive(Clone)]
struct SynthDialog {
    open: bool,
    kind: &'static str,
    options: fiduwave_biosignal::demo::DemoOptions,
}

pub(crate) struct App {
    /// Shared with the job that works on it, never copied for a run.
    recording: Option<Arc<Recording>>,
    /// Where it comes from: a file, or the settings of a test signal.
    origin: Option<session::Origin>,
    channel: usize,
    pipeline: Pipeline,
    /// Nobody has chosen this pipeline: it follows the kind of the signal.
    pipeline_follows: bool,
    /// The ready pipeline that this one was loaded as; as long as it is unchanged it is fitted again to
    /// every recording that is opened.
    template: Option<&'static str>,
    /// The file of the pipeline, and what was last read from it or written to it.
    pipeline_file: Option<PathBuf>,
    saved_pipeline: Pipeline,
    history: Vec<Version>,
    future: Vec<Version>,
    /// The setting that was changed last and when: a pull at a number is one step of undo.
    last_edit: Option<(String, f64)>,
    selected: Option<String>,
    result: Option<RunResult>,
    robustness: Option<RobustnessReport>,
    card: Option<TrustCard>,
    /// The result is older than the pipeline or the recording.
    stale: bool,
    /// Counts the changes that a run depends on, and where the last run stood in that count.
    changes: u64,
    changes_run: u64,
    /// Run again by itself after every change.
    live: bool,
    help_level: HelpLevel,
    guided: bool,
    dark: bool,
    tab: Tab,
    ws: Workspace,
    reset_layout: bool,
    search: String,
    status: String,
    before_after: bool,
    focus: HelpFocus,
    synth: SynthDialog,
    graph: NodeGraphState,
    /// The import window, while it is open, and the rate that was last typed there.
    import: Option<Box<import_ui::ImportWindow>>,
    last_rate: f64,
    rx: Option<Receiver<Job>>,
    busy: Option<Work>,
    conclusion_output: String,
    conclusion_op: String,
    conclusion_value: f64,
    /// The statement of the pipeline that the fields were last filled from.
    conclusion_seen: Option<fiduwave_pipeline::Conclusion>,
    /// The results of the last batch run, while their window is open.
    batch: Option<batch::BatchResult>,
    override_rule: String,
    override_reason: String,
    sync: sync_ui::SyncState,
    /// Where the timeline goes on its next frame.
    timeline_go: Option<timeline::Go>,
    node_dialog: Option<String>,
    /// The node of the options window, and the name that is being typed for it.
    new_name: (String, String),
    /// Docked (egui_tiles) or floating windows.
    docked: bool,
    tree: Option<egui_tiles::Tree<Pane>>,
    heat_cache: Option<views::HeatCache>,
    heat_settings: views::HeatSettings,
    /// Run and step, step id, points of the curve view.
    curve_cache: Option<(String, String, views::Curve)>,
    /// The status line about the last saved file, and its place.
    saved_to: Option<(String, PathBuf)>,
    log_freq: bool,
    hist_bins: usize,
    library_search: String,
    library_line: usize,
    /// Panes to open/raise once the layout exists (from `--show`).
    pending_show: Vec<Pane>,
    /// The view that suits the result of the chosen step.
    result_pane: Option<Pane>,
    /// The panes of the docked layout while it is being drawn.
    panes_drawn: Vec<Pane>,
    /// Figures assembled from the plot blocks of the last run.
    figures: Vec<Figure>,
    fig_state: figures_ui::FiguresState,
    /// Bumped whenever the result or the recording changes; every window cache is keyed on it.
    result_gen: u64,
    timeline_cache: Option<cache::TimelineCache>,
    /// The time axis on screen: empty for the recording, else the step that made the signal.
    timeline_axis: String,
    /// The visible part of every time axis, in seconds.
    timeline_views: HashMap<String, (f64, f64)>,
    /// The values between which every lane is drawn at the moment.
    timeline_scales: HashMap<String, (f64, f64)>,
    spectrum_cache: Option<cache::SpectrumData>,
    hist_cache: Option<cache::HistogramData>,
    report_cache: Option<(String, Vec<report_ui::Block>)>,
    /// Command window, workspace browser and script editor.
    console: console_ui::ConsoleState,
    /// The start screen is shown until a recording is loaded or the user leaves it.
    show_start: bool,
    recent: Vec<PathBuf>,
    about_open: bool,
    shortcuts_open: bool,
    /// Something that did not work, shown for some seconds.
    notice: Option<notices::Notice>,
    /// The title of the window as it was last set.
    title: String,
    /// Move the keyboard focus to the help search box on the next frame.
    focus_search: bool,
    /// The same for the search box of the node library.
    focus_library: bool,
    /// Remember settings, open work and recent recordings on disk (off without a window).
    keep_recent: bool,
    memory: session::Memory,
    /// The work of the last time, until something is opened.
    last_session: Option<session::Session>,
    /// One pane over the whole workspace, until it is put back.
    maximised: Option<Pane>,
    pub(crate) tutorials: tutorials::Tutorials,
    /// The tutorial that is playing, and what it can point at.
    tour: Option<Box<tour::Player>>,
    scene: tour::Scene,
}

/// The last two parts of a folder: enough to recognise it in the status bar.
fn short_folder(folder: Option<&Path>) -> String {
    let Some(folder) = folder else { return "this folder".into() };
    let parts: Vec<String> = folder.components().map(|c| c.as_os_str().to_string_lossy().to_string()).filter(|c| c != "\\" && c != "/").collect();
    match parts.len() {
        0 => "this folder".into(),
        1..=3 => folder.display().to_string(),
        n => format!("...{0}{1}{0}{2}", std::path::MAIN_SEPARATOR, parts[n - 2], parts[n - 1]),
    }
}

/// A name for a file: "HRV, short term" becomes "hrv-short-term".
fn file_name_of(title: &str) -> String {
    let words: Vec<String> = title.split(|c: char| !c.is_alphanumeric()).filter(|w| !w.is_empty()).map(|w| w.to_lowercase()).collect();
    if words.is_empty() { "pipeline".into() } else { words.join("-") }
}

/// Show a file in the file manager of the system.
pub(crate) fn reveal(path: &Path) {
    if dialogs::is_scripted() {
        return;
    }
    let mut command;
    #[cfg(windows)]
    {
        use std::os::windows::process::CommandExt;
        command = std::process::Command::new("explorer");
        if path.is_dir() {
            command.arg(path);
        } else {
            command.raw_arg(format!("/select,\"{}\"", path.display()));
        }
    }
    #[cfg(target_os = "macos")]
    {
        command = std::process::Command::new("open");
        command.arg("-R").arg(path);
    }
    #[cfg(all(unix, not(target_os = "macos")))]
    {
        command = std::process::Command::new("xdg-open");
        command.arg(if path.is_dir() { path } else { path.parent().unwrap_or(path) });
    }
    let _ = command.spawn();
}

impl App {
    fn new(cc: &eframe::CreationContext<'_>) -> Self {
        theme::prepare(&cc.egui_ctx);
        let mut app = App::blank();
        app.recent = session::load_recent();
        app.last_session = session::Session::load();
        app
    }

    /// The program as it starts: no recording, a pipeline for any signal, default settings.
    fn blank() -> Self {
        let tab = Tab::Project;
        let pipeline = templates::load("spectrum").unwrap();
        App {
            recording: None,
            origin: None,
            channel: 0,
            saved_pipeline: pipeline.clone(),
            conclusion_output: pipeline.pipeline.target.clone().unwrap_or_default(),
            pipeline,
            pipeline_follows: true,
            template: None,
            pipeline_file: None,
            history: Vec::new(),
            future: Vec::new(),
            last_edit: None,
            selected: None,
            result: None,
            robustness: None,
            card: None,
            stale: true,
            changes: 1,
            changes_run: 0,
            live: false,
            help_level: HelpLevel::Researcher,
            guided: true,
            dark: true,
            tab,
            ws: Workspace::preset(tab),
            reset_layout: true,
            search: String::new(),
            status: "Import a recording or make a test signal to begin.".into(),
            before_after: true,
            focus: HelpFocus::default(),
            synth: SynthDialog { open: false, kind: fiduwave_biosignal::demo::KINDS[0].0, options: Default::default() },
            graph: NodeGraphState::new(),
            import: None,
            last_rate: 250.0,
            rx: None,
            busy: None,
            conclusion_op: ">".into(),
            conclusion_value: 20.0,
            conclusion_seen: None,
            batch: None,
            override_rule: String::new(),
            override_reason: String::new(),
            sync: sync_ui::SyncState::default(),
            timeline_go: Some(timeline::Go::Start),
            node_dialog: None,
            new_name: Default::default(),
            docked: true,
            tree: None,
            heat_cache: None,
            heat_settings: views::HeatSettings::default(),
            curve_cache: None,
            saved_to: None,
            log_freq: false,
            hist_bins: 40,
            library_search: String::new(),
            library_line: 0,
            pending_show: Vec::new(),
            result_pane: None,
            panes_drawn: Vec::new(),
            figures: Vec::new(),
            fig_state: figures_ui::FiguresState::default(),
            result_gen: 0,
            timeline_cache: None,
            timeline_axis: String::new(),
            timeline_views: HashMap::new(),
            timeline_scales: HashMap::new(),
            spectrum_cache: None,
            hist_cache: None,
            report_cache: None,
            console: console_ui::ConsoleState::default(),
            show_start: true,
            recent: Vec::new(),
            about_open: false,
            shortcuts_open: false,
            notice: None,
            title: String::new(),
            focus_search: false,
            focus_library: false,
            keep_recent: true,
            memory: session::Memory::default(),
            last_session: None,
            maximised: None,
            tutorials: tutorials::Tutorials::default(),
            tour: None,
            scene: tour::Scene::default(),
        }
    }

    // ------------------------------------------------------------------ editing (B6)
    /// Something that a run depends on has changed.
    pub(crate) fn touch(&mut self) {
        self.stale = true;
        self.changes += 1;
    }

    fn version(&self) -> Version {
        Version { pipeline: self.pipeline.clone(), file: self.pipeline_file.clone() }
    }

    fn edit(&mut self) -> &mut Pipeline {
        self.history.push(self.version());
        if self.history.len() > 200 {
            self.history.remove(0);
        }
        self.future.clear();
        self.last_edit = None;
        self.touch();
        &mut self.pipeline
    }

    /// New values for settings of one step. Values that follow each other quickly, as while pulling
    /// at a number, are one step of undo.
    fn set_params(&mut self, step: &str, values: Vec<(String, ParamValue)>, now: f64) {
        let what = std::iter::once(step).chain(values.iter().map(|(name, _)| name.as_str())).collect::<Vec<_>>().join(".");
        if self.last_edit.as_ref().is_some_and(|(before, at)| *before == what && now - at < 0.8) {
            self.touch();
        } else {
            self.edit();
        }
        self.last_edit = Some((what, now));
        let new_source = values.iter().any(|(name, _)| name == "second_input");
        if let Some(st) = self.pipeline.step_mut(step) {
            st.params.extend(values);
        }
        if new_source {
            self.pipeline.sort_steps();
        }
    }

    fn undo(&mut self) {
        if let Some(v) = self.history.pop() {
            self.future.push(self.version());
            self.go_to(v);
        }
    }

    fn redo(&mut self) {
        if let Some(v) = self.future.pop() {
            self.history.push(self.version());
            self.go_to(v);
        }
    }

    fn go_to(&mut self, v: Version) {
        (self.pipeline, self.pipeline_file) = (v.pipeline, v.file);
        self.last_edit = None;
        self.touch();
        let gone = |id: &Option<String>| id.as_ref().is_some_and(|s| s != SOURCE && self.pipeline.step(s).is_none());
        let (selected, dialog) = (gone(&self.selected), gone(&self.node_dialog));
        if selected {
            self.selected = None;
        }
        if dialog {
            self.node_dialog = None;
        }
    }

    /// The pipeline differs from its file, or from the template it started as.
    pub(crate) fn unsaved(&self) -> bool {
        self.pipeline != self.saved_pipeline
    }

    pub(crate) fn pipeline_name(&self) -> String {
        let name = self.pipeline_file.as_ref().and_then(|f| f.file_name()).map(|n| n.to_string_lossy().to_string());
        name.unwrap_or_else(|| if self.pipeline.pipeline.name.is_empty() { "new pipeline".into() } else { self.pipeline.pipeline.name.clone() })
    }

    /// Another pipeline takes the place of this one; undo brings it back.
    fn set_pipeline(&mut self, p: Pipeline, file: Option<PathBuf>) {
        self.history.push(self.version());
        self.future.clear();
        self.last_edit = None;
        self.saved_pipeline = p.clone();
        self.pipeline = p;
        self.pipeline_follows = false;
        self.template = None;
        self.pipeline_file = file;
        self.selected = None;
        self.result = None;
        self.result_gen += 1;
        self.robustness = None;
        self.card = None;
        self.touch();
        self.graph = NodeGraphState::new();
        if let Some(t) = &self.pipeline.pipeline.target {
            self.conclusion_output = t.clone();
        }
    }

    /// Load a ready pipeline and fit it to the recording: other names, missing sensors and marks. The
    /// channel it was made for is chosen, unless the present one is of the same kind. Returns what was
    /// changed, for the status line.
    pub(crate) fn load_template(&mut self, id: &str) -> Option<String> {
        let id = templates::TEMPLATES.iter().find(|t| t.id == id)?.id;
        let mut p = templates::load(id)?;
        let mut said = Vec::new();
        if let Some(rec) = self.recording.clone() {
            said = p.fit_to(&rec);
            let now = rec.channels.get(self.channel);
            if let Ok(best) = fiduwave_pipeline::select_channel(&p, &rec, None) {
                let same = now.is_some_and(|c| c.signal_type == best.signal_type && c.unit.dimension() == best.unit.dimension());
                let general = p.steps.iter().all(|s| fiduwave_pipeline::signals_of(&s.block).is_empty());
                if !same && !general {
                    said.push(format!("Channel '{}' is chosen for it.", best.name));
                    self.channel = rec.channels.iter().position(|c| c.name == best.name).unwrap_or(0);
                    self.console.pending_recording = true;
                }
            }
        }
        self.set_pipeline(p, None);
        self.template = Some(id);
        Some(said.join(" "))
    }

    /// An EEG with a pipeline for heartbeats only gives refusals. As long as nobody has chosen or
    /// changed the pipeline, the one that suits the signal takes its place: that of the whole recording
    /// when it was just opened, else that of the current channel. A ready pipeline that the user has
    /// chosen stays, fitted to the new recording.
    pub(crate) fn suit_pipeline(&mut self, opened: bool) {
        if self.unsaved() {
            return;
        }
        let Some(rec) = self.recording.clone() else { return };
        let id = match self.template.filter(|_| !self.pipeline_follows) {
            Some(chosen) if opened => chosen,
            _ if !self.pipeline_follows => return,
            _ if opened => templates::for_recording(&rec),
            _ => self.current_channel().map_or("spectrum", templates::for_channel),
        };
        let follows = self.pipeline_follows;
        if self.template == Some(id) && !opened {
            return;
        }
        let Some(said) = self.load_template(id) else { return };
        // this was not an edit, so there is nothing to undo
        self.history.pop();
        self.pipeline_follows = follows;
        let name = templates::TEMPLATES.iter().find(|t| t.id == id).map_or(id, |t| t.name);
        self.status = format!("{} {}: {name}. {said}", self.status, if follows { "Pipeline for this signal" } else { "Pipeline" }).trim().to_string();
    }

    fn set_recording(&mut self, rec: Recording, name: &str, origin: session::Origin) {
        let n_ch = rec.channels.len();
        let g = guess::guess_recording(&rec);
        let mut rec = rec;
        // nothing is guessed about channels whose types the user has set in the import window
        let told = matches!(&origin, session::Origin::File(_, choices) if !choices.channels.is_empty());
        for (c, (_, gt, _)) in rec.channels.iter_mut().zip(&g.channels).filter(|_| !told) {
            if c.signal_type == SignalType::Unknown && gt.confidence >= 0.5 {
                c.signal_type = gt.value;
            }
        }
        if rec.metadata.mains_hz.is_none() {
            if let Some(m) = &g.mains_hz {
                if m.value > 0.0 && m.confidence >= 0.4 {
                    rec.metadata.mains_hz = Some(m.value);
                }
            }
        }
        // the channel that the present pipeline was made for, else the first one of a known kind
        let suits = fiduwave_pipeline::select_channel(&self.pipeline, &rec, None).ok().filter(|c| c.signal_type != SignalType::Unknown);
        self.channel = suits
            .map(|c| c.name.clone())
            .and_then(|n| rec.channels.iter().position(|c| c.name == n))
            .or_else(|| rec.channels.iter().position(|c| c.signal_type != SignalType::Unknown))
            .unwrap_or(0);
        self.status = format!("Loaded '{name}': {}, {}.", count(n_ch, "channel"), fmt_duration(rec.duration_s()));
        self.maximised = None;
        self.recording = Some(Arc::new(rec));
        self.origin = Some(origin);
        self.last_session = None;
        self.notice = None;
        self.result = None;
        self.result_gen += 1;
        self.robustness = None;
        self.card = None;
        self.touch();
        self.sync = sync_ui::SyncState::default();
        self.timeline_go = Some(timeline::Go::Start);
        self.timeline_views.clear();
        self.timeline_scales.clear();
        self.console.pending_recording = true;
        self.console.pending_results = false;
        self.show_start = false;
    }

    pub(crate) fn apply_graph_actions(&mut self, actions: Vec<GraphAction>) {
        for a in actions {
            match a {
                GraphAction::Select(s) => {
                    self.selected = s;
                    self.raise_result_view();
                }
                GraphAction::Open(id) => {
                    self.selected = Some(id.clone());
                    self.node_dialog = Some(id);
                }
                GraphAction::Toggle(id) => {
                    let p = self.edit();
                    if let Some(st) = p.step_mut(&id) {
                        st.enabled = !st.enabled;
                    }
                }
                GraphAction::Remove(id) => {
                    self.edit().remove_step(&id);
                    self.graph.positions.remove(&id);
                    if self.selected.as_deref() == Some(&id) {
                        self.selected = None;
                    }
                    if self.node_dialog.as_deref() == Some(&id) {
                        self.node_dialog = None;
                    }
                }
                GraphAction::Duplicate(id) => {
                    let Some(new) = self.edit().duplicate_step(&id) else { continue };
                    if self.graph.tidy {
                        self.graph.positions.clear();
                        self.graph.needs_layout = true;
                    } else {
                        let base = self.graph.positions.get(&id).copied().unwrap_or(pos2(0.0, 0.0));
                        let free = self.graph.free_place(base + egui::vec2(0.0, node_editor::ROW_GAP));
                        self.graph.positions.insert(new.clone(), free);
                    }
                    self.status = format!("'{new}' is a copy of '{id}' with the same input and settings.");
                    self.selected = Some(new);
                }
                GraphAction::Connect { from, to } => {
                    if node_editor::creates_cycle(&self.pipeline, &from, &to) {
                        self.problem(format!("'{from}' already depends on '{to}': a pipeline cannot run in a circle."));
                        continue;
                    }
                    let block_of = |id: &str| self.pipeline.step(id).and_then(|s| block(&s.block)).map(|b| b.name).unwrap_or("the recording");
                    if let Some(st) = self.pipeline.step(&to).filter(|st| !self.pipeline.accepts(&st.block, &from)) {
                        let needs = block(&st.block).map(|b| b.input.words()).unwrap_or("something else");
                        let text = format!(
                            "'{to}' ({}) needs {needs}, which '{from}' ({}) does not give. The wire was not connected.",
                            block_of(&to),
                            block_of(&from)
                        );
                        self.problem(text);
                        continue;
                    }
                    let p = self.edit();
                    if let Some(st) = p.step_mut(&to) {
                        st.input = from;
                    }
                    p.sort_steps();
                }
                GraphAction::Add { block, at, join } => {
                    let p = self.edit();
                    let id = match &join {
                        Join::Behind(after) => p.add_step(&block, after.as_deref()),
                        Join::Beside(from) => p.add_branch(&block, from),
                        Join::Wire(from, to) => p.insert_between(&block, from, to),
                    };
                    p.sort_steps();
                    let input = p.step(&id).map(|s| s.input.clone()).unwrap_or_default();
                    let behind: Vec<String> = p.steps.iter().filter(|s| s.input == id).map(|s| format!("'{}'", s.id)).collect();
                    match (at, &join) {
                        (Some(at), Join::Behind(_) | Join::Beside(_)) => {
                            let free = self.graph.free_place(at);
                            self.graph.positions.insert(id.clone(), free);
                            self.graph.tidy = false;
                        }
                        // the user never moved a node: put the whole graph in order again
                        _ if self.graph.tidy => {
                            self.graph.positions.clear();
                            self.graph.needs_layout = true;
                        }
                        (_, Join::Wire(from, to)) => self.graph.make_room(&self.pipeline, &id, from, to),
                        (None, _) => {
                            let base = self.graph.positions.get(&input).copied().unwrap_or(pos2(0.0, 0.0));
                            let free = self.graph.free_place(base + egui::vec2(node_editor::COL_GAP, 0.0));
                            self.graph.positions.insert(id.clone(), free);
                        }
                    }
                    let of = if input == SOURCE { "the recording".to_string() } else { format!("the result of '{input}'") };
                    self.status = match behind.len() {
                        0 => format!("'{id}' takes {of}."),
                        _ => format!("'{id}' takes {of} and feeds {}.", behind.join(", ")),
                    };
                    if let Some(m) = self.misfits().into_iter().find(|m| m.step == id) {
                        self.status = format!("'{id}' {}. The Inspector offers steps to put before it.", m.reason());
                    }
                    self.selected = Some(id);
                }
                GraphAction::Run => self.start_run(),
            }
        }
    }

    /// After a run, choosing a node brings the view forward that suits its result.
    fn raise_result_view(&mut self) {
        let Some(out) = self.selected.as_ref().and_then(|id| self.result.as_ref()?.outputs.get(id)) else { return };
        let pane = match &out.value {
            _ if !out.plots.is_empty() => {
                // the figure to which this step adds its part
                let name = &out.plots[0].figure;
                if let Some(i) = self.figures.iter().position(|f| f.name == *name) {
                    self.fig_state.selected = i;
                }
                Pane::Figures
            }
            _ if views::is_event_average(out) => Pane::Curve,
            Value::Signal(_) | Value::Peaks { .. } | Value::Multi(_) | Value::Quality(_) => Pane::Timeline,
            Value::Rr(_) => Pane::Poincare,
            Value::Spectrum(_) => Pane::Spectrum,
            Value::Matrix(_) => Pane::HeatMap,
            Value::Filter(_) => Pane::FreqResponse,
            Value::Waveform { .. } => Pane::Curve,
            Value::Scalars(_) | Value::Refused { .. } => Pane::Values,
        };
        // the Inspector stays where it is: it holds the settings and repeats the numbers
        self.result_pane = Some(pane);
        if self.docked && self.pane_is_open(pane) {
            self.raise_pane(pane);
        }
    }

    // ------------------------------------------------------------------ jobs
    fn start_run(&mut self) {
        if self.busy.is_some() {
            return;
        }
        let Some(rec) = self.recording.clone() else {
            self.problem("There is no recording to run on yet. Open one, or make a test signal.");
            return;
        };
        if self.pipeline.steps.is_empty() {
            self.problem("The pipeline is empty. Add a node, or choose a template.");
            return;
        }
        let pipeline = self.pipeline.clone();
        let ch = rec.channels.get(self.channel).map(|c| c.name.clone());
        self.changes_run = self.changes;
        self.start(Work::new("Running the pipeline", (pipeline.steps.len(), "step")), move |opts, _| {
            Job::Run(fiduwave_pipeline::run(&pipeline, &rec, ch.as_deref(), &opts))
        });
    }

    fn start_robustness(&mut self) {
        if self.busy.is_some() {
            return;
        }
        let Some(rec) = self.recording.clone() else {
            self.problem("There is no recording to test on yet. Open one, or make a test signal.");
            return;
        };
        let pipeline = self.pipeline.clone();
        let ch = rec.channels.get(self.channel).map(|c| c.name.clone());
        let n = variants(&pipeline, Strategy::OneAtATime).len();
        self.start(Work::new("Robustness test", (n, "variant")), move |opts, _| {
            Job::Robust(analyse_with(&pipeline, &rec, ch.as_deref(), Strategy::OneAtATime, &opts))
        });
    }

    /// Do a job in the background; its answer arrives in `poll_jobs`.
    pub(crate) fn start(&mut self, work: Work, job: impl FnOnce(RunOptions, std::sync::mpsc::Sender<Job>) -> Job + Send + 'static) {
        let (tx, rx) = channel();
        let opts = RunOptions { stop: Some(work.stop.clone()), done: Some(work.done.clone()), ..Default::default() };
        self.rx = Some(rx);
        self.busy = Some(work);
        std::thread::spawn(move || {
            let answer = job(opts, tx.clone());
            let _ = tx.send(answer);
        });
    }

    /// End the running job. The last result stays on the screen.
    pub(crate) fn stop_job(&mut self) {
        let Some(work) = &mut self.busy else { return };
        work.stop.store(true, Ordering::Relaxed);
        if work.keeps_parts {
            work.what = "Stopping after this recording".into();
            work.parts = (0, "");
            return;
        }
        // nobody waits for the answer any more: the thread ends before its next step
        self.busy = None;
        self.rx = None;
        self.status = "Stopped.".into();
    }

    /// A job that takes long enough to be shown.
    pub(crate) fn is_busy(&self) -> bool {
        self.busy.as_ref().is_some_and(|w| w.is_slow())
    }

    /// With the live switch on, every change starts a run once the one before it is done.
    fn run_live(&mut self) {
        if self.live && self.changes != self.changes_run && self.busy.is_none() && self.recording.is_some() && !self.pipeline.steps.is_empty() {
            self.start_run();
        }
    }

    fn poll_jobs(&mut self) {
        let Some(rx) = &self.rx else { return };
        match rx.try_recv() {
            Ok(Job::Run(Ok(r))) => {
                self.card = Some(TrustCard::build(&r.record, None, self.sync_summary()));
                let shown = self.figures.get(self.fig_state.selected).map(|f| f.name.clone());
                self.figures = figures_of(&self.pipeline, &r);
                self.console.n_pipeline_figures = self.figures.len();
                self.figures.extend(self.console.figures.iter().cloned());
                self.fig_state.generation += 1;
                self.fig_state.points.clear();
                self.fig_state.mapped.clear();
                self.console.pending_results = true;
                // plots and scripts are there for their figures; the charts of analysis steps wait
                // until their node is chosen
                let figure_of = |s: &fiduwave_pipeline::Step| {
                    let kind = block(&s.block)?.category;
                    let first = r.outputs.get(&s.id)?.plots.first()?;
                    matches!(kind, Category::Plot | Category::Script).then(|| first.figure.clone())
                };
                let place = |name: Option<String>| self.figures.iter().position(|f| Some(&f.name) == name.as_ref());
                let first = self.pipeline.steps.iter().find_map(figure_of).filter(|_| !self.live);
                let chosen = self.selected.as_ref().and_then(|id| self.pipeline.step(id)).and_then(figure_of);
                // the figure of the chosen node, else the one that was looked at, else the first
                self.fig_state.selected = place(chosen).or_else(|| place(shown)).or_else(|| place(first.clone())).unwrap_or(0);
                if first.is_some() {
                    self.raise_pane(Pane::Figures);
                }
                self.status = match &r.record.refused {
                    Some(reason) => format!("Refused: {reason}"),
                    None => {
                        let number = |wanted: fn(&StepStatus) -> bool| r.record.steps.iter().filter(|s| wanted(&s.status)).count();
                        let some = |n: usize, what: &str| match n {
                            0 => String::new(),
                            1 => format!(" One step {what}."),
                            n => format!(" {n} steps {what}."),
                        };
                        let refused = some(number(|s| matches!(s, StepStatus::Refused(_))), "refused to answer; Findings says why");
                        let failed = some(number(|s| matches!(s, StepStatus::Failed(_))), "failed; choose it to see why")
                            .replace("steps failed; choose it", "steps failed; choose one");
                        format!("Run finished in {} ms.{refused}{failed}", fmt_num(r.record.elapsed_ms))
                    }
                };
                // the check of a conclusion starts with the main result, not with a number of another pipeline
                if let Some(main) = r.record.target.as_ref().filter(|_| !r.record.outputs.contains_key(&self.conclusion_output)) {
                    self.conclusion_output.clone_from(&main.key);
                }
                self.result = Some(r);
                self.result_gen += 1;
                self.robustness = None;
                // somebody may have changed a setting in the meantime
                self.stale = self.changes != self.changes_run;
                self.notice = None;
                self.rx = None;
                self.busy = None;
            }
            Ok(Job::Run(Err(e))) => {
                self.problem(format!("Run failed: {e}"));
                self.rx = None;
                self.busy = None;
            }
            Ok(Job::Robust(Ok(rb))) => {
                if let Some(r) = &self.result {
                    self.card = Some(TrustCard::build(&r.record, Some(&rb), self.sync_summary()));
                }
                self.status = format!(
                    "Robustness: {} variants, range {} to {} ({}).",
                    rb.n_variants,
                    rb.min.map(fmt_num).unwrap_or_default(),
                    with_unit(rb.max.map(fmt_num).unwrap_or_default(), &rb.unit),
                    rb.verdict_text()
                );
                self.robustness = Some(rb);
                self.raise_pane(Pane::Trust);
                self.rx = None;
                self.busy = None;
            }
            Ok(Job::Robust(Err(e))) => {
                self.problem(format!("Robustness failed: {e}"));
                self.rx = None;
                self.busy = None;
            }
            Ok(Job::Progress(text)) => {
                if let Some(work) = self.busy.as_mut().filter(|w| !w.stop.load(Ordering::Relaxed)) {
                    work.what = text;
                }
            }
            Ok(Job::Batch(r)) => {
                self.rx = None;
                self.busy = None;
                self.batch_done(r);
            }
            Err(std::sync::mpsc::TryRecvError::Empty) => {}
            // the thread is gone without an answer
            Err(_) => {
                self.problem("The job ended with a fault and gave no result. Your work is still here.");
                self.rx = None;
                self.busy = None;
            }
        }
    }

    fn sync_summary(&self) -> Option<fiduwave_provenance::SyncSummary> {
        self.sync.model.as_ref().map(|m| fiduwave_provenance::SyncSummary {
            method: m.method.clone(),
            offset_s: m.offset_s,
            skew_ppm: m.skew_ppm(),
            uncertainty_s: m.residual_rms_s,
        })
    }

    // ------------------------------------------------------------------ actions
    fn import_dialog(&mut self) {
        if let Some(path) = dialogs::pick_file(Some((
            "Recordings",
            &[
                "csv", "txt", "tsv", "dat", "hea", "edf", "bdf", "npy", "json", "wav", "nii", "gz", "vhdr", "mat", "set", "xlsx", "xls", "ods",
                "raw", "bin",
            ],
        ))) {
            self.open_recording_path(&path);
        }
    }

    /// Make the chosen test recording. A pipeline that suits it comes with it, but never takes the
    /// place of one that the user has made.
    fn make_synthetic(&mut self, with_pipeline: bool) {
        let (kind, o) = (self.synth.kind, &self.synth.options);
        let Some(rec) = fiduwave_biosignal::demo::recording(kind, o) else { return };
        let settings = session::TestSignal {
            kind: kind.into(),
            duration_s: o.duration_s,
            hr_bpm: o.hr_bpm,
            noise: o.noise,
            ectopic: o.ectopic,
            mains_hz: o.mains_hz,
        };
        self.set_recording(rec, &format!("synthetic {kind}"), session::Origin::Made(settings));
        let own = self.unsaved() || self.pipeline_file.is_some();
        if own && !with_pipeline {
            self.status += " Your own pipeline stays; Templates has others.";
        } else {
            self.load_template(templates::for_kind(kind));
            self.pipeline_follows = true;
        }
    }

    /// The test recording of the last time.
    fn make_again(&mut self, t: &session::TestSignal) {
        let Some((kind, ..)) = fiduwave_biosignal::demo::KINDS.iter().find(|k| k.0 == t.kind) else { return };
        self.synth.kind = kind;
        self.synth.options = fiduwave_biosignal::demo::DemoOptions {
            duration_s: t.duration_s,
            hr_bpm: t.hr_bpm,
            noise: t.noise,
            ectopic: t.ectopic,
            mains_hz: t.mains_hz,
            ..Default::default()
        };
        self.make_synthetic(true);
    }

    fn export_report(&mut self) {
        let Some(r) = &self.result else {
            self.problem("There is no result to report yet. Run the pipeline first.");
            return;
        };
        if let Some(dir) = dialogs::pick_folder("Folder for the report") {
            match write_report_folder(&dir, &self.pipeline, &r.record, self.robustness.as_ref(), self.sync_summary()) {
                Ok(files) => {
                    let n_fig = fiduwave_provenance::write_figures(&dir, &self.figures, false).map(|p| p.len()).unwrap_or(0);
                    self.saved(&dir, &format!("report with {} and {}", count(files.len(), "file"), count(n_fig, "figure")));
                }
                Err(e) => self.problem(format!("Export failed: {e}")),
            }
        }
    }

    fn export_python(&mut self) {
        if let Some(path) = dialogs::save_file(("Python", &["py"]), "repeat_analysis.py") {
            let script = fiduwave_pipeline::export::python_script(&self.pipeline, self.result.as_ref().map(|r| &r.record));
            match std::fs::write(&path, script) {
                Ok(_) => self.saved(&path, ""),
                Err(e) => self.problem(format!("Could not write: {e}")),
            }
        }
    }

    /// Write the pipeline to its file; ask for one when it has none, or when another is wanted.
    pub(crate) fn save_pipeline(&mut self, ask: bool) {
        let suggested = || match self.pipeline_file.as_ref().and_then(|f| f.file_name()) {
            Some(name) => name.to_string_lossy().to_string(),
            None => format!("{}.toml", file_name_of(&self.pipeline.pipeline.name)),
        };
        let path = self.pipeline_file.clone().filter(|_| !ask).or_else(|| dialogs::save_file(("Pipeline", &["toml"]), &suggested()));
        let Some(path) = path else { return };
        match self.pipeline.save(&path) {
            Ok(_) => {
                self.saved(&path, "");
                self.saved_pipeline = self.pipeline.clone();
                self.pipeline_file = Some(path);
            }
            Err(e) => self.problem(e),
        }
    }

    /// Say in the status bar what was written, and offer to show it in its folder.
    pub(crate) fn saved(&mut self, path: &Path, what: &str) {
        let name = path.file_name().map(|n| n.to_string_lossy().to_string()).unwrap_or_default();
        self.status = match what {
            "" => format!("Saved {name} in {}", short_folder(path.parent())),
            what => format!("Saved the {what} in {}", short_folder(Some(path))),
        };
        self.saved_to = Some((self.status.clone(), path.to_path_buf()));
    }

    fn load_pipeline(&mut self) {
        if let Some(path) = dialogs::pick_file(Some(("Pipeline", &["toml"]))) {
            self.open_pipeline(path);
        }
    }

    /// An empty pipeline to build from the first node on.
    fn new_pipeline(&mut self) {
        let mut p = Pipeline::default();
        p.pipeline.name = "My pipeline".into();
        p.pipeline.version = 1;
        self.set_pipeline(p, None);
        self.show_start = false;
        self.open_pane(Pane::Nodes);
        self.status = "An empty pipeline. Undo brings the former one back.".into();
    }

    fn open_pipeline(&mut self, path: PathBuf) {
        match Pipeline::load(&path) {
            Ok(p) => {
                self.status = format!("Loaded {}{}", path.display(), if self.unsaved() { ". Undo brings the former pipeline back." } else { "" });
                self.set_pipeline(p, Some(path));
                self.show_start = false;
            }
            Err(e) => self.problem(e),
        }
    }

    fn current_channel(&self) -> Option<&Channel> {
        self.recording.as_ref().and_then(|r| r.channels.get(self.channel))
    }

    fn select_tab(&mut self, t: Tab) {
        self.tab = t;
        self.ws = Workspace::preset(t);
        self.reset_layout = true;
        self.maximised = None;
    }

    /// Open (or raise) an editor window in whichever mode is active, because the user asked for it.
    fn open_pane(&mut self, p: Pane) {
        if self.maximised.is_some_and(|m| m != p) {
            self.maximised = None;
        }
        self.raise_pane(p);
    }

    /// The same when a finished job has something to show: a maximised pane stays as it is.
    fn raise_pane(&mut self, p: Pane) {
        self.ws.set(p, true);
        match &mut self.tree {
            Some(tree) => dock::show_pane(tree, p),
            // the tree is on loan while it is drawn: a click inside a pane is applied right after
            None if self.docked => self.pending_show.push(p),
            None => {}
        }
    }

    fn close_pane(&mut self, p: Pane) {
        self.ws.set(p, false);
        if let Some(tree) = &mut self.tree {
            dock::hide_pane(tree, p);
        }
    }

    fn pane_is_open(&self, p: Pane) -> bool {
        match (&self.docked, &self.tree) {
            (true, Some(tree)) => dock::has_pane(tree, p),
            (true, None) => self.panes_drawn.contains(&p),
            _ => self.ws.is_open(p),
        }
    }

    /// The step output the result views show: the selected node if it has one, else the last
    /// step (in pipeline order) whose output satisfies `pred`.
    fn find_output(&self, pred: impl Fn(&StepOutput) -> bool) -> Option<(String, &StepOutput)> {
        let res = self.result.as_ref()?;
        if let Some(sid) = &self.selected {
            if let Some(out) = res.outputs.get(sid) {
                if pred(out) {
                    return Some((sid.clone(), out));
                }
            }
        }
        for step in self.pipeline.steps.iter().rev() {
            if let Some(out) = res.outputs.get(&step.id) {
                if pred(out) {
                    return Some((step.id.clone(), out));
                }
            }
        }
        None
    }

    /// The steps that cannot use what comes in, known before anything has run.
    fn misfits(&self) -> Vec<fiduwave_pipeline::Misfit> {
        let first = self.recording.as_ref().and_then(|r| r.channels.get(self.channel).map(|c| c.facts(&r.metadata).kind)).unwrap_or_default();
        self.pipeline.misfits(first)
    }

    /// What is wrong with the input of a step, and the steps that would repair it, one click away.
    fn misfit_ui(&mut self, ui: &mut egui::Ui, sid: &str) {
        let Some(misfit) = self.misfits().into_iter().find(|m| m.step == sid) else { return };
        let p = theme::palette(self.dark);
        let signal = self.current_channel().map(|c| c.signal_type).unwrap_or_default();
        let has_images = self.recording.as_ref().is_some_and(|r| !r.images.is_empty());
        let before = fiduwave_pipeline::bridges(misfit.needs, misfit.gets, signal, has_images);
        let fitting = self.pipeline.step(sid).map(|s| self.pipeline.sources_of(&s.block)).unwrap_or_default();
        let fitting: Vec<String> = fitting.into_iter().filter(|other| other != sid && !self.pipeline.depends_on(other, sid)).take(3).collect();
        let mut chosen: Option<&'static str> = None;
        let mut source: Option<String> = None;
        ui.add_space(4.0);
        egui::Frame::new().fill(p.bg_app).stroke(egui::Stroke::new(1.0, p.danger)).corner_radius(6.0).inner_margin(10.0).show(ui, |ui| {
            ui.set_width(ui.available_width());
            ui.add(egui::Label::new(format!("This step {}.", misfit.reason())).wrap());
            if !fitting.is_empty() {
                ui.add(egui::Label::new(RichText::new("Connect it to a step that gives this:").color(p.text_weak)).wrap());
                ui.horizontal_wrapped(|ui| {
                    for id in fitting {
                        if attach_plain(ui.button(format!("'{id}'")), "control.node_input", self.help_level, &mut self.focus).clicked() {
                            source = Some(id);
                        }
                    }
                });
            } else if before.is_empty() {
                ui.add(egui::Label::new(RichText::new("Connect it to a step that gives this.").color(p.text_weak)).wrap());
            }
            if !before.is_empty() {
                ui.add(egui::Label::new(RichText::new("Put one of these in between:").color(p.text_weak)).wrap());
                ui.horizontal_wrapped(|ui| {
                    for b in before {
                        if attach_plain(ui.button(b.title()), b.id, self.help_level, &mut self.focus).clicked() {
                            chosen = Some(b.id);
                        }
                    }
                });
            }
        });
        if let Some(from) = source {
            self.apply_graph_actions(vec![GraphAction::Connect { from, to: sid.to_string() }]);
        } else if let Some(block) = chosen {
            self.apply_graph_actions(vec![GraphAction::Add { block: block.to_string(), at: None, join: Join::Wire(misfit.from, sid.to_string()) }]);
        }
    }

    /// Steps that may serve as the second input of `sid` (not itself, not its descendants).
    fn producers_for(&self, sid: &str) -> Vec<String> {
        std::iter::once(SOURCE.to_string())
            .chain(self.pipeline.steps.iter().map(|s| s.id.clone()))
            .filter(|p| p != sid && !self.pipeline.depends_on(p, sid))
            .collect()
    }

    /// Names that a setting of a step can refer to: the columns that come in, then the channels.
    fn names_for(&self, sid: &str) -> Vec<String> {
        let source = self.pipeline.step(sid).map(|s| s.input.clone()).unwrap_or_default();
        let columns = match self.result.as_ref().and_then(|r| r.outputs.get(&source)).map(|o| &o.value) {
            Some(Value::Multi(all)) => all.iter().map(|c| c.name.clone()).collect(),
            _ => Vec::new(),
        };
        let mut names: Vec<String> = columns;
        for c in self.channel_names() {
            if !names.contains(&c) {
                names.push(c);
            }
        }
        names
    }

    fn channel_names(&self) -> Vec<String> {
        self.recording.as_ref().map(|r| r.channels.iter().map(|c| c.name.clone()).collect()).unwrap_or_default()
    }

    /// What is known about the input of a step: from the last run, else from the chosen channel.
    fn facts_for(&self, step: &str) -> fiduwave_signal_model::SignalFacts {
        let of_run = self.result.as_ref().and_then(|r| r.record.steps.iter().find(|s| s.step_id == step).map(|s| s.facts_in.clone()));
        let of_channel = || self.recording.as_ref().and_then(|r| r.channels.get(self.channel).map(|c| c.facts(&r.metadata)));
        let mut facts = of_run.or_else(of_channel).unwrap_or_default();
        // what the last run of this very step found out
        if let Some(out) = self.result.as_ref().and_then(|r| r.outputs.get(step)) {
            facts.breathing_hz = out.facts.breathing_hz.or(facts.breathing_hz);
            facts.corrected_beats_pct = out.facts.corrected_beats_pct.or(facts.corrected_beats_pct);
        }
        facts
    }

    // ------------------------------------------------------------------ windows
    fn signals_window(&mut self, ui: &mut egui::Ui) {
        let level = self.help_level;
        let dark = self.dark;
        let p = theme::palette(dark);
        let Some(rec) = self.recording.clone() else {
            self.nothing_yet(ui, Icon::Waveform, "The channels of a recording, their types and its events appear here.", "control.channel_select");
            return;
        };
        // a wide table must not push the texts below it out of a narrow pane
        let width = ui.available_width();
        let wrapped = |ui: &mut egui::Ui, text: RichText| {
            ui.scope(|ui| {
                ui.set_max_width(width);
                ui.add(egui::Label::new(text).wrap())
            })
            .inner
        };
        theme::section(ui, "Channels", dark);
        let columns = if width > 330.0 { 5 } else { 4 };
        egui::Grid::new("channel_table").num_columns(columns).striped(true).spacing([10.0, 3.0]).min_col_width(24.0).show(ui, |ui| {
            for head in ["Name", "Type", "Rate", "Length", "Samples"].into_iter().take(columns) {
                ui.label(theme::semibold(head, 12.0).color(p.text_muted));
            }
            ui.end_row();
            for (i, c) in rec.channels.iter().enumerate() {
                let selected = self.channel == i;
                let colour = node_editor::category_color(crate::views::category_of_type(c.signal_type));
                let r = ui
                    .horizontal(|ui| {
                        let (dot, _) = ui.allocate_exact_size(egui::vec2(8.0, 8.0), egui::Sense::hover());
                        ui.painter().circle_filled(dot.center(), 4.0, colour);
                        ui.selectable_label(selected, RichText::new(&c.name).color(if selected { p.accent } else { p.text }))
                    })
                    .inner;
                let r = attach_plain(r, "control.channel_select", level, &mut self.focus);
                if r.clicked() && !selected {
                    self.channel = i;
                    self.touch();
                    self.console.pending_recording = true;
                    // whoever has a result only wants to look at another channel
                    if self.result.is_none() {
                        self.status.clear();
                        self.suit_pipeline(false);
                    }
                }
                let rate = if c.is_intervals() { "every beat".to_string() } else { format!("{} Hz", fmt_num(c.fs)) };
                for text in [c.signal_type.name().to_string(), rate, fmt_duration(c.duration_s()), c.len().to_string()].into_iter().take(columns - 1)
                {
                    ui.label(RichText::new(text).small().weak());
                }
                ui.end_row();
            }
        });
        ui.add_space(4.0);
        ui.horizontal(|ui| {
            let r = ui.label(RichText::new(count(rec.events.len(), "event")).small().weak());
            attach_plain(r, "control.events", level, &mut self.focus);
            if let Some(src) = &rec.source {
                let r = ui.label(RichText::new(format!("BLAKE3 {}", &src.blake3[..12])).small().weak());
                attach_plain(r, "control.checksum", level, &mut self.focus);
                let r = ui.add(egui::Button::new(RichText::new("Import settings").small()).frame_when_inactive(false));
                if attach_plain(r, "control.import_settings", level, &mut self.focus).clicked() {
                    self.import_again();
                }
            }
        });
        if let Some(note) = &rec.metadata.notes {
            wrapped(ui, RichText::new(note).small().color(p.text_weak));
        }
        let before = rec.channels.get(self.channel).map(|c| c.signal_type);
        let mut kind = before.unwrap_or_default();
        if before.is_some() {
            ui.horizontal(|ui| {
                ui.label(RichText::new("Type of this channel").small().weak());
                let combo = egui::ComboBox::from_id_salt("signal_type").selected_text(kind.name()).width(170.0).height(420.0).show_ui(ui, |ui| {
                    for t in SignalType::ALL {
                        ui.selectable_value(&mut kind, t, t.name());
                    }
                });
                tour::mark(ui.ctx(), || "signal-type".into(), combo.response.rect);
                attach_plain(combo.response, "control.signal_type", level, &mut self.focus);
            });
        }
        theme::section(ui, "Context", dark);
        let mut meta = rec.metadata.clone();
        let mut changed = false;
        egui::Grid::new("context_grid").num_columns(2).spacing([10.0, 6.0]).show(ui, |ui| {
            ui.label(RichText::new("Species").small().weak());
            let combo = egui::ComboBox::from_id_salt("species").selected_text(format!("{:?}", meta.species)).width(140.0).show_ui(ui, |ui| {
                for sp in [Species::Human, Species::Rat, Species::Mouse, Species::Dog, Species::Pig, Species::Other] {
                    changed |= ui.selectable_value(&mut meta.species, sp, format!("{sp:?}")).changed();
                }
            });
            attach_plain(combo.response, "control.metadata", level, &mut self.focus);
            ui.end_row();
            ui.label(RichText::new("Mains").small().weak());
            let mut mains = meta.mains_hz.unwrap_or(0.0);
            let combo = egui::ComboBox::from_id_salt("mains")
                .selected_text(if mains > 0.0 { format!("{} Hz", fmt_num(mains)) } else { "unknown".into() })
                .width(140.0)
                .show_ui(ui, |ui| {
                    changed |= ui.selectable_value(&mut mains, 0.0, "unknown").changed();
                    changed |= ui.selectable_value(&mut mains, 50.0, "50 Hz").changed();
                    changed |= ui.selectable_value(&mut mains, 60.0, "60 Hz").changed();
                });
            attach_plain(combo.response, "control.metadata", level, &mut self.focus);
            meta.mains_hz = (mains > 0.0).then_some(mains);
            ui.end_row();
            ui.label(RichText::new("Electrode site").small().weak());
            let mut site = meta.electrode_site.clone().unwrap_or_default();
            let r = ui.add(egui::TextEdit::singleline(&mut site).hint_text("chest, forearm, ...").desired_width(140.0));
            if r.changed() {
                meta.electrode_site = (!site.trim().is_empty()).then_some(site);
                changed = true;
            }
            attach_plain(r, "control.metadata", level, &mut self.focus);
            ui.end_row();
        });
        let from = ui.cursor().min;
        theme::section(ui, "Timestamps", dark);
        let r = match rec.metadata.context.get("timestamps") {
            Some(text) => {
                let color = if !rec.gaps.is_empty() || text.contains("away") || text.contains("repeated") || text.contains("backwards") {
                    p.warning
                } else {
                    p.success
                };
                wrapped(ui, RichText::new(text).small().color(color))
            }
            None => {
                wrapped(ui, RichText::new("This file states one fixed rate and stores no timestamps, so there is nothing to compare.").small().weak())
            }
        };
        tour::mark(ui.ctx(), || "timestamps".into(), Rect::from_min_max(from, r.rect.max));
        attach_plain(r, "control.rate_check", level, &mut self.focus);
        // events: choose one to go there
        if !rec.events.is_empty() {
            theme::section(ui, "Events", dark);
            egui::ScrollArea::vertical().id_salt("event-list").max_height(180.0).show(ui, |ui| {
                for e in rec.events.iter().take(400) {
                    let r = ui.add(egui::Button::new(RichText::new(format!("{:>9.3} s   {}", e.time_s, e.label)).small()).frame_when_inactive(false));
                    if attach_plain(r, "control.events", level, &mut self.focus).clicked() {
                        self.timeline_go = Some(timeline::Go::At(e.time_s));
                        self.open_pane(Pane::Timeline);
                    }
                }
                if rec.events.len() > 400 {
                    ui.label(RichText::new(format!("and {} more", rec.events.len() - 400)).small().weak());
                }
            });
        }
        // the recording is shared with a running job, but nobody copies it as long as it is only read
        drop(rec);
        let retyped = before.is_some_and(|b| b != kind);
        if !(changed || retyped) {
            return;
        }
        let channel = self.channel;
        if let Some(rec) = self.recording.as_mut().map(Arc::make_mut) {
            rec.metadata = meta;
            if let Some(c) = rec.channels.get_mut(channel).filter(|_| retyped) {
                c.signal_type = kind;
            }
        }
        if retyped {
            self.result_gen += 1;
            if self.result.is_none() {
                self.status.clear();
                self.suit_pipeline(false);
            }
        }
        self.touch();
    }

    fn spectrum_window(&mut self, ui: &mut egui::Ui) {
        let level = self.help_level;
        if let Some((sid, out)) =
            self.find_output(|o| o.value.as_spectrum().is_some() || o.extra.as_ref().map(|v| v.as_spectrum().is_some()).unwrap_or(false))
        {
            let spec = out.value.as_spectrum().or_else(|| out.extra.as_ref().and_then(|v| v.as_spectrum())).unwrap().clone();
            ui.horizontal(|ui| {
                let parts = if spec.n_segments > 1 { format!("  |  average of {} segments", spec.n_segments) } else { String::new() };
                ui.label(RichText::new(format!("from node '{sid}'  |  one value every {} Hz{parts}", fmt_num(spec.resolution_hz))).small().weak());
                let r = ui.checkbox(&mut self.log_freq, "log frequency");
                attach_plain(r, "control.log_frequency", self.help_level, &mut self.focus);
            });
            let log_x = self.log_freq;
            let pts: Vec<[f64; 2]> = spec
                .freqs_hz
                .iter()
                .zip(&spec.power)
                .filter(|(f, _)| !log_x || **f > 0.0)
                .map(|(f, p)| [if log_x { f.log10() } else { *f }, 10.0 * p.max(1e-30).log10()])
                .collect();
            let r = views::spectrum_plot(ui, "spectrum_node", pts, log_x);
            attach_plain(r, "control.spectrum_view", level, &mut self.focus);
            return;
        }
        if self.current_channel().is_none() {
            self.nothing_yet(ui, Icon::Bars, "The spectrum shows which frequencies a signal contains.", "control.spectrum_view");
            return;
        }
        let Some(mut ch) = self.current_channel() else { return };
        if let (Some(res), Some(sid)) = (&self.result, &self.selected) {
            if let Some(c) = res.outputs.get(sid).and_then(|o| o.value.as_signal()) {
                ch = c;
            }
        }
        // the live Welch spectrum is computed once per run / selection / channel, not per frame
        let key = format!("{}:{}:{:?}:{}:{}", self.result_gen, self.channel, self.selected, ch.name, ch.len());
        if self.spectrum_cache.as_ref().map(|c| c.key != key).unwrap_or(true) {
            let nperseg = ((ch.fs * 4.0).round() as usize).clamp(16, ch.len().max(16));
            let points = fiduwave_dsp::spectral::welch(
                &ch.data,
                ch.fs,
                fiduwave_dsp::fir::Window::Hann,
                nperseg,
                None,
                None,
                fiduwave_dsp::spectral::Detrend::Constant,
                fiduwave_dsp::spectral::Scaling::Density,
            )
            .map(|spec| spec.freqs_hz.iter().zip(&spec.power).map(|(f, p)| [*f, 10.0 * p.max(1e-30).log10()]).collect())
            .unwrap_or_default();
            self.spectrum_cache =
                Some(cache::SpectrumData { key, points, label: format!("Welch spectrum of '{}' (4 s Hann windows, 50% overlap)", ch.name) });
        }
        let data = self.spectrum_cache.as_ref().unwrap();
        let label = data.label.clone();
        ui.horizontal(|ui| {
            ui.label(RichText::new(label).small().weak());
            let r = ui.checkbox(&mut self.log_freq, "log frequency");
            attach_plain(r, "control.log_frequency", self.help_level, &mut self.focus);
        });
        let data = self.spectrum_cache.as_ref().unwrap();
        if data.points.is_empty() {
            ui.label("The signal is too short for a 4 s Welch spectrum.");
            return;
        }
        let log_x = self.log_freq;
        let pts = data.points.iter().filter(|p| !log_x || p[0] > 0.0).map(|p| [if log_x { p[0].log10() } else { p[0] }, p[1]]).collect();
        let r = views::spectrum_plot(ui, "spectrum", pts, log_x);
        attach_plain(r, "control.spectrum_view", level, &mut self.focus);
    }

    fn nodes_window(&mut self, ui: &mut egui::Ui) {
        let level = self.help_level;
        let p = theme::palette(self.dark);
        ui.horizontal(|ui| {
            let sel_ok = self.selected.as_deref().map(|s| s != SOURCE).unwrap_or(false);
            let r = theme::tool_button(ui, Icon::Add, "Add node", true);
            let r = attach_plain(r, "control.add_block", level, &mut self.focus);
            if r.clicked() {
                self.open_pane(Pane::Library);
                self.focus_library = true;
            }
            let r = theme::tool_button(ui, Icon::Settings, "Options", sel_ok);
            if attach_plain(r, "control.node_options", level, &mut self.focus).clicked() {
                self.node_dialog = self.selected.clone();
            }
            let r = theme::tool_button(ui, Icon::Check, "Enable/disable", sel_ok);
            if attach_plain(r, "control.step_enabled", level, &mut self.focus).clicked() {
                if let Some(s) = self.selected.clone() {
                    self.apply_graph_actions(vec![GraphAction::Toggle(s)]);
                }
            }
            let r = theme::tool_button(ui, Icon::Delete, "Remove", sel_ok);
            if attach_plain(r, "control.remove_block", level, &mut self.focus).clicked() {
                if let Some(s) = self.selected.clone() {
                    self.apply_graph_actions(vec![GraphAction::Remove(s)]);
                }
            }
            ui.separator();
            let r = theme::tool_button(ui, Icon::Layout, "Arrange", true);
            if attach_plain(r, "control.arrange", level, &mut self.focus).clicked() {
                self.graph.auto_layout(&self.pipeline, true);
            }
            let r = theme::tool_button(ui, Icon::Fit, "Fit", true);
            if attach_plain(r, "control.fit_graph", level, &mut self.focus).clicked() {
                self.graph.fit = true;
            }
            ui.separator();
            let name = format!("{}{}", self.pipeline_name(), if self.unsaved() { " *" } else { "" });
            let r = ui.add(egui::Label::new(RichText::new(name).size(12.5).color(p.text_weak)).truncate());
            attach_plain(r, "control.pipeline_name", level, &mut self.focus);
            if self.stale && self.result.is_some() && !self.live {
                ui.add(egui::Label::new(RichText::new("press Run to update").small().color(p.warning)).truncate());
            }
        });
        let mut info: HashMap<String, NodeInfo> = HashMap::new();
        if let Some(res) = &self.result {
            for s in &res.record.steps {
                info.insert(
                    s.step_id.clone(),
                    NodeInfo {
                        status: Some(s.status.clone()),
                        n_findings: s.findings.iter().filter(|f| f.severity != Severity::Note).count(),
                        needs: None,
                    },
                );
            }
        }
        for m in self.misfits() {
            info.entry(m.step).or_default().needs = Some(m.needs.label());
        }
        let source_label = self.current_channel().map(|c| format!("{} · {} Hz", c.name, fmt_num(c.fs))).unwrap_or_else(|| "no recording".into());
        let selected = self.selected.clone();
        let vars = self.focus.vars.clone();
        let focus = &mut self.focus;
        let mut help = |r: egui::Response, id: &str| {
            // a node explains itself, but not while it is being moved
            if r.dragged() { r } else { attach(r, id, &vars, level, focus) }
        };
        let actions = node_editor::show(ui, &self.pipeline, &mut self.graph, selected.as_deref(), &info, &source_label, self.dark, &mut help);
        // hover help for the selected node's block
        if let Some(sid) = &selected {
            if let Some(step) = self.pipeline.step(sid) {
                if let Some(def) = block(&step.block) {
                    self.focus.vars = help_vars(def.id, &def.resolve_params(&step.params), &self.facts_for(sid));
                    if self.focus.id.is_none() {
                        self.focus.id = Some(def.id.to_string());
                    }
                }
            }
        }
        self.apply_graph_actions(actions);
    }

    fn findings_window(&mut self, ui: &mut egui::Ui) {
        let level = self.help_level;
        if self.result.is_none() {
            self.nothing_yet(ui, Icon::Shield, "Validity rules check every step. What they find appears here after a run.", "control.findings");
            return;
        }
        let Some(res) = &self.result else { return };
        let guided = self.guided;
        let mut findings: Vec<fiduwave_rules::Finding> =
            res.record.findings.iter().filter(|f| !guided || f.severity != Severity::Note).cloned().collect();
        // what stops the run comes first
        findings.sort_by_key(|f| match f.severity {
            Severity::Block if !f.overridden => 0,
            Severity::Warn if !f.overridden => 1,
            Severity::Block | Severity::Warn => 2,
            Severity::Note => 3,
        });
        let refused = res.record.refused.clone();
        let (blocked, warned, notes) = (res.record.blocks().len(), res.record.warnings().len(), res.record.notes().len());
        let p = theme::palette(self.dark);
        let mut add_override: Option<fiduwave_rules::Override> = None;
        ui.horizontal_wrapped(|ui| {
            let one_or_more = |n: usize, one: &'static str, more: &'static str| if n == 1 { one } else { more };
            for (n, name, color) in [
                (blocked, "blocked", p.danger),
                (warned, one_or_more(warned, "warning", "warnings"), p.warning),
                (notes, one_or_more(notes, "note", "notes"), p.text_muted),
            ] {
                let r = theme::pill(ui, &format!("{n} {name}"), if n > 0 { color.gamma_multiply(0.85) } else { p.border }, Color32::WHITE);
                attach_plain(r, "control.findings", level, &mut self.focus);
            }
            if guided && notes > 0 {
                ui.label(RichText::new("Expert mode also shows the notes").small().weak());
            }
        });
        // a block by a rule is told by its card; other reasons are told here
        if let Some(reason) = refused.as_ref().filter(|_| blocked == 0) {
            ui.add(egui::Label::new(RichText::new(format!("Refused: {reason}")).color(p.danger)).wrap());
        } else if refused.is_some() {
            ui.label(RichText::new("The run was stopped before it calculated anything.").color(p.danger));
        }
        if findings.is_empty() {
            ui.label(RichText::new("Nothing to worry about: every rule that applies is satisfied.").weak());
        }
        for f in &findings {
            report_ui::finding_ui(ui, f, self.dark, level, &mut self.focus);
            if f.severity == Severity::Note || f.overridden {
                continue;
            }
            // a rule can be overridden, but only with a reason that goes into the report
            if self.override_rule == f.rule_id {
                ui.horizontal(|ui| {
                    ui.add_space(14.0);
                    let r = ui.add(
                        egui::TextEdit::singleline(&mut self.override_reason)
                            .hint_text("Why is this right here? The reason goes into the report.")
                            .desired_width((ui.available_width() - 190.0).max(120.0)),
                    );
                    tour::mark(ui.ctx(), || "override-reason".into(), r.rect);
                    attach_plain(r, "control.override_rule", level, &mut self.focus);
                    let ready = !self.override_reason.trim().is_empty();
                    if attach_plain(ui.add_enabled(ready, egui::Button::new("Use this reason")), "control.override_rule", level, &mut self.focus)
                        .clicked()
                    {
                        add_override = Some(fiduwave_rules::Override {
                            rule: f.rule_id.clone(),
                            reason: self.override_reason.trim().to_string(),
                            step: Some(f.step_id.clone()),
                        });
                    }
                    if attach_plain(ui.button("Cancel"), "control.override_rule", level, &mut self.focus).clicked() {
                        self.override_rule.clear();
                    }
                });
            } else {
                let r = ui.add(egui::Button::new(RichText::new("Override with a reason").small()).frame_when_inactive(false));
                if attach_plain(r, "control.override_rule", level, &mut self.focus).clicked() {
                    self.override_rule = f.rule_id.clone();
                    self.override_reason.clear();
                }
            }
        }
        if add_override.is_some() {
            self.override_rule.clear();
            self.override_reason.clear();
        }
        if let Some(o) = add_override {
            self.edit().overrides.push(o);
        }
    }

    fn inspector_window(&mut self, ui: &mut egui::Ui) {
        let level = self.help_level;
        let dark = self.dark;
        let Some(sid) = self.selected.clone().filter(|s| s != SOURCE) else {
            ui.label(RichText::new("Choose a step in the node editor to see its settings and its numbers.").weak());
            self.target_and_conclusion(ui);
            return;
        };
        let Some(step) = self.pipeline.step(&sid).cloned() else {
            self.selected = None;
            return;
        };
        let Some(def) = block(&step.block) else { return };
        ui.horizontal(|ui| {
            let (strip, _) = ui.allocate_exact_size(egui::vec2(4.0, 30.0), egui::Sense::hover());
            ui.painter().rect_filled(strip, 2.0, node_editor::category_color(Some(def.category)));
            ui.vertical(|ui| {
                ui.label(theme::semibold(def.title(), 15.0));
                let source = if def.citation == "none" { String::new() } else { format!("  |  {}", def.citation) };
                ui.label(RichText::new(format!("{}  |  {}{source}", step.id, def.category.label())).small().weak());
            });
        });
        ui.horizontal(|ui| {
            let r = theme::tool_button(ui, Icon::Settings, "All options", true);
            if attach_plain(r, "control.node_options", level, &mut self.focus).clicked() {
                self.node_dialog = Some(sid.clone());
            }
            let enabled_now = step.enabled;
            let r = theme::tool_button(ui, Icon::Check, if enabled_now { "Disable" } else { "Enable" }, true);
            if attach_plain(r, "control.step_enabled", level, &mut self.focus).clicked() {
                self.apply_graph_actions(vec![GraphAction::Toggle(sid.clone())]);
            }
        });
        self.misfit_ui(ui, &sid);
        theme::section(ui, "Settings", dark);
        let facts = self.facts_for(&sid);
        let resolved = def.resolve_params(&step.params);
        let vars = help_vars(def.id, &resolved, &facts);
        let mut changes: Vec<(String, ParamValue)> = Vec::new();
        let guided = self.guided;
        let pctx = ParamCtx { producers: self.producers_for(&sid), channels: self.names_for(&sid) };
        for pd in def.params.iter().filter(|pd| is_code(pd)) {
            let help_id = format!("{}.{}", def.id, pd.id);
            let current = resolved.get(pd.id).and_then(|v| v.as_str()).unwrap_or("").to_string();
            let lbl = ui.label(HelpRegistry::builtin().get(&help_id).map(|e| e.name.as_str()).unwrap_or(pd.id));
            attach(lbl, &help_id, &vars, level, &mut self.focus);
            let (new, rect) = code_widget(ui, &current, &help_id, "insp", 6, dark, &vars, level, &mut self.focus);
            changes.extend(new.map(|text| (pd.id.to_string(), ParamValue::Str(text))));
            if self.node_dialog.is_none() {
                tour::mark_visible(ui, || format!("param:{}", pd.id), rect);
            }
            ui.add_space(6.0);
        }
        egui::Grid::new("params").num_columns(2).spacing([8.0, 6.0]).show(ui, |ui| {
            for pd in def.params.iter().filter(|pd| !is_code(pd)) {
                if guided && pd.advanced {
                    continue;
                }
                let help_id = format!("{}.{}", def.id, pd.id);
                let lbl = ui.label(HelpRegistry::builtin().get(&help_id).map(|e| plain_name(&e.name, pd.unit())).unwrap_or(pd.id));
                attach(lbl, &help_id, &vars, level, &mut self.focus);
                let current = resolved.get(pd.id).cloned().unwrap_or_else(|| pd.default.clone());
                let shown = ui.scope(|ui| param_widget(ui, pd, &current, &help_id, "insp", &vars, level, &mut self.focus, &pctx));
                if let Some(v) = shown.inner {
                    changes.push((pd.id.to_string(), v));
                }
                // while the options window is open, its own fields carry these marks
                if self.node_dialog.is_none() {
                    tour::mark_visible(ui, || format!("param:{}", pd.id), shown.response.rect);
                }
                ui.end_row();
            }
        });
        if def.params.is_empty() {
            ui.label(RichText::new("This block has no settings.").weak());
        }
        if !changes.is_empty() {
            self.set_params(&sid, changes, ui.input(|i| i.time));
        }
        if !guided {
            ui.label(RichText::new("Alternatives tested by the robustness check:").small());
            for pd in &def.params {
                if !pd.alternatives.is_empty() {
                    ui.label(
                        RichText::new(format!("  {}: {}", pd.id, pd.alternatives.iter().map(|a| a.display()).collect::<Vec<_>>().join(", ")))
                            .small()
                            .weak(),
                    );
                }
            }
        }
        if let Some(res) = &self.result {
            if let Some(sr) = res.record.steps.iter().find(|s| s.step_id == sid) {
                theme::section(ui, "Last run", dark);
                let p = theme::palette(dark);
                let (icon, color, status) = match &sr.status {
                    StepStatus::Ok => (Icon::Check, p.success, format!("done in {} ms", fmt_num(sr.elapsed_ms))),
                    StepStatus::Disabled => (Icon::Remove, p.text_muted, "switched off".into()),
                    StepStatus::Skipped(r) => (Icon::Remove, p.text_muted, format!("left out: {r}")),
                    StepStatus::Refused(r) => (Icon::Cancel, p.danger, format!("refused: {r}")),
                    StepStatus::Failed(r) => (Icon::Cancel, p.danger, format!("failed: {r}")),
                    StepStatus::Blocked => (Icon::Cancel, p.danger, "blocked by a rule before it ran".into()),
                };
                ui.horizontal(|ui| {
                    ui.label(RichText::new(icon.text()).color(color));
                    ui.add(egui::Label::new(RichText::new(status).color(if color == p.danger { p.danger } else { p.text })).wrap());
                });
                if let Some(out) = res.outputs.get(&sid) {
                    ui.label(RichText::new(format!("gives {}", out.value.summary())).small().weak());
                    if let Some(t) = &out.text {
                        ui.label(RichText::new(t.lines().take(12).collect::<Vec<_>>().join("\n")).small().monospace());
                        if t.lines().count() > 12 {
                            ui.label(RichText::new("The Values pane holds the whole text.").small().weak());
                        }
                    }
                }
                let numbers: Vec<(String, fiduwave_pipeline::Scalar)> =
                    def.in_order(&sr.scalars).into_iter().filter(|(_, v)| !v.value.is_nan()).map(|(k, v)| (k.clone(), v.clone())).collect();
                let names = names_of(Some(def), &numbers.iter().map(|(k, v)| (k, v)).collect::<Vec<_>>());
                let room = (ui.available_width() * 0.6).max(90.0);
                egui::Grid::new(("inspector-numbers", &sid)).num_columns(2).striped(true).spacing([12.0, 4.0]).show(ui, |ui| {
                    for ((k, v), name) in numbers.iter().zip(names) {
                        let r = ui.scope(|ui| {
                            ui.set_max_width(room);
                            ui.add(egui::Label::new(RichText::new(name).color(p.text_weak)).wrap())
                        });
                        attach(r.inner, &v.help_id, &vars, level, &mut self.focus);
                        let r = ui.label(theme::semibold(with_unit(fmt_value(k, v.value), &v.unit), 14.0));
                        attach(r, &v.help_id, &vars, level, &mut self.focus);
                        ui.end_row();
                    }
                });
                let rules: Vec<_> = sr.findings.iter().filter(|f| !guided || f.severity != Severity::Note).collect();
                if !rules.is_empty() {
                    ui.label(
                        RichText::new(format!("{} on this step; the Findings pane explains them", count(rules.len(), "rule finding")))
                            .color(Color32::from_rgb(240, 170, 60)),
                    );
                }
            }
        }
        self.target_and_conclusion(ui);
    }

    /// Every number of the last run with a readable name: the step of the main result first, then the
    /// others in the order of the pipeline.
    fn result_names(&self) -> Vec<(String, String)> {
        let Some(res) = &self.result else { return Vec::new() };
        let first = self.pipeline.pipeline.target.as_deref().and_then(|t| t.split('.').next()).unwrap_or("");
        let mut steps: Vec<_> = res.record.steps.iter().filter(|s| self.pipeline.step(&s.step_id).is_some()).collect();
        steps.sort_by_key(|s| s.step_id != first);
        steps.into_iter().flat_map(|s| res.record.numbers_of(s)).map(|(name, key, _)| (name, key)).collect()
    }

    fn target_and_conclusion(&mut self, ui: &mut egui::Ui) {
        let level = self.help_level;
        ui.separator();
        let names = self.result_names();
        let list = |ui: &mut egui::Ui, chosen: &mut String| {
            for (name, key) in &names {
                ui.selectable_value(chosen, key.clone(), format!("{name}  ({key})"));
            }
        };
        let readable = |key: &str| names.iter().find(|(_, k)| k == key).map(|(n, _)| n.clone()).unwrap_or_else(|| key.to_string());
        if !names.is_empty() {
            // an empty choice leaves it to the program: the first number of the last step that measures
            let current = self.pipeline.pipeline.target.clone().unwrap_or_default();
            let mut chosen = current.clone();
            let found = self.result.as_ref().and_then(|r| r.record.target.as_ref()).map(|t| readable(&t.key));
            let shown = match found {
                _ if !current.is_empty() => format!("{}  ({current})", readable(&current)),
                Some(name) => format!("{name}  (automatic)"),
                None => "none".to_string(),
            };
            let combo = egui::ComboBox::from_id_salt("target")
                .selected_text(format!("Main result: {shown}"))
                .width((ui.available_width() - 10.0).min(260.0))
                .height(380.0)
                .truncate()
                .show_ui(ui, |ui| {
                    ui.selectable_value(&mut chosen, String::new(), "Automatic: the last step that measures");
                    list(ui, &mut chosen);
                });
            attach_plain(combo.response, "control.target_output", level, &mut self.focus);
            if chosen != current {
                self.edit().pipeline.target = Some(chosen.clone()).filter(|c| !c.is_empty());
                if !chosen.is_empty() {
                    self.conclusion_output = chosen;
                }
            }
        }
        // a pipeline that was opened brings its own statement: the fields show it
        if self.conclusion_seen != self.pipeline.conclusion {
            self.conclusion_seen = self.pipeline.conclusion.clone();
            if let Some(c) = &self.conclusion_seen {
                (self.conclusion_output, self.conclusion_op, self.conclusion_value) = (c.output.clone(), c.op.clone(), c.value);
            }
        }
        let written =
            fiduwave_pipeline::Conclusion { output: self.conclusion_output.clone(), op: self.conclusion_op.clone(), value: self.conclusion_value };
        let mut change: Option<Option<fiduwave_pipeline::Conclusion>> = None;
        let r = egui::CollapsingHeader::new("Conclusion check").default_open(self.tab == Tab::Trust).show(ui, |ui| {
            if names.is_empty() {
                let text = if self.result.is_some() {
                    "This pipeline gives no numbers to make a statement about."
                } else {
                    "Run the pipeline first. Then choose one of its numbers here."
                };
                ui.add(egui::Label::new(RichText::new(text).color(theme::palette(self.dark).text_weak)).wrap());
            } else {
                let shown = readable(&self.conclusion_output);
                let r = egui::ComboBox::from_id_salt("conclusion")
                    .selected_text(shown)
                    .width(150.0)
                    .height(380.0)
                    .truncate()
                    .show_ui(ui, |ui| list(ui, &mut self.conclusion_output));
                attach_plain(r.response, "control.conclusion", level, &mut self.focus);
            }
            ui.add_enabled_ui(!names.is_empty() || self.pipeline.conclusion.is_some(), |ui| {
                ui.horizontal_wrapped(|ui| {
                    let r = egui::ComboBox::from_id_salt("op").selected_text(self.conclusion_op.clone()).width(50.0).show_ui(ui, |ui| {
                        for op in [">", "<", ">=", "<="] {
                            ui.selectable_value(&mut self.conclusion_op, op.to_string(), op);
                        }
                    });
                    attach_plain(r.response, "control.conclusion", level, &mut self.focus);
                    let r = ui.add(egui::DragValue::new(&mut self.conclusion_value).speed(0.5));
                    tour::mark(ui.ctx(), || "conclusion-value".into(), r.rect);
                    attach_plain(r, "control.conclusion", level, &mut self.focus);
                    let r = ui.add_enabled(!names.is_empty() && self.pipeline.conclusion.as_ref() != Some(&written), egui::Button::new("Set"));
                    if attach_plain(r, "control.conclusion", level, &mut self.focus).clicked() {
                        change = Some(Some(written));
                    }
                    let r = ui.add_enabled(self.pipeline.conclusion.is_some(), egui::Button::new("Clear"));
                    if attach_plain(r, "control.conclusion_clear", level, &mut self.focus).clicked() {
                        change = Some(None);
                    }
                })
            });
            if let Some(c) = &self.pipeline.conclusion {
                ui.add(
                    egui::Label::new(
                        RichText::new(format!("The robustness test checks: {} {} {}", readable(&c.output), c.op, fmt_num(c.value))).small().weak(),
                    )
                    .wrap(),
                );
            }
        });
        attach_plain(r.header_response, "control.conclusion", level, &mut self.focus);
        if let Some(conclusion) = change {
            self.edit().conclusion = conclusion;
        }
    }

    fn help_window(&mut self, ui: &mut egui::Ui) {
        let reg = HelpRegistry::builtin();
        // results of the help search come first
        if !self.search.trim().is_empty() {
            let hits = reg.search(&self.search);
            let p = theme::palette(self.dark);
            ui.horizontal(|ui| {
                ui.label(theme::semibold(
                    format!("{} {} for \"{}\"", hits.len(), if hits.len() == 1 { "match" } else { "matches" }, self.search.trim()),
                    13.0,
                ));
                let r = theme::icon_button(ui, Icon::Cancel, "Clear the search", true);
                if attach_plain(r, "control.help_search", self.help_level, &mut self.focus).clicked() {
                    self.search.clear();
                }
            });
            for (e, _) in hits.iter().take(8) {
                let mut job = egui::text::LayoutJob::default();
                job.append(&e.name, 0.0, egui::TextFormat::simple(egui::FontId::new(13.0, egui::FontFamily::Name(theme::SEMIBOLD.into())), p.text));
                job.append(&format!("\n{}", e.what), 0.0, egui::TextFormat::simple(egui::FontId::proportional(12.0), p.text_weak));
                let r = ui.add(egui::Button::new(job).wrap().frame_when_inactive(false).min_size(egui::vec2(ui.available_width(), 0.0)));
                if attach_plain(r, &e.id, self.help_level, &mut self.focus).clicked() {
                    self.focus.id = Some(e.id.clone());
                    self.search.clear();
                }
            }
            return;
        }
        let Some(id) = self.focus.id.clone() else {
            ui.label(RichText::new("Hover over any control or node, or move the keyboard focus to it: its explanation appears here.").weak());
            return;
        };
        if self.help_level == HelpLevel::Off {
            ui.label(RichText::new("Help is off. Choose a level at the bottom right to turn it on.").weak());
            return;
        }
        if let Some(mut h) = reg.render(&id, &self.focus.vars, self.help_level) {
            // the page itself follows below
            h.has_learn_more = false;
            help_ui::render_box(ui, &h, self.help_level);
            if let Some(e) = reg.get(&id) {
                if let Some(lm) = &e.learn_more {
                    let r = egui::CollapsingHeader::new("Learn more").id_salt(format!("lm_{id}")).show(ui, |ui| {
                        ui.label(lm);
                    });
                    attach_plain(r.header_response, "control.learn_more", self.help_level, &mut HelpFocus::default());
                }
            }
        }
    }

    fn trust_window(&mut self, ui: &mut egui::Ui) {
        let Some(card) = self.card.clone() else {
            self.nothing_yet(
                ui,
                Icon::Shield,
                "The trust card says how far the main result can be trusted: its range, the data that was kept and the rules that were broken.",
                "control.trust_bar",
            );
            return;
        };
        // the readable name of the main result, from the help of its block
        let title = card
            .result_key
            .as_ref()
            .or(self.pipeline.pipeline.target.as_ref())
            .and_then(|k| k.split_once('.'))
            .and_then(|(step, out)| self.pipeline.step(step).and_then(|s| HelpRegistry::builtin().get(&format!("{}.out.{out}", s.block))))
            .map(|e| plain_name(&e.name, &card.unit).to_string())
            .unwrap_or_else(|| if card.result_key.is_some() { card.result_label.clone() } else { "Main result".into() });
        let can_test = self.result.is_some() && !self.stale && self.busy.is_none();
        // "RMSSD > 30" says more than "td.rmssd > 30"
        let statement = self.pipeline.conclusion.as_ref().map(|c| {
            let name = self.result_names().into_iter().find(|(_, k)| *k == c.output).map_or_else(|| c.output.clone(), |(n, _)| n);
            format!("{name} {} {}", c.op, fmt_num(c.value))
        });
        if report_ui::trust_ui(
            ui,
            &card,
            self.robustness.as_ref(),
            &title,
            statement.as_deref(),
            can_test,
            self.dark,
            self.help_level,
            &mut self.focus,
        ) {
            self.start_robustness();
        }
    }

    fn report_window(&mut self, ui: &mut egui::Ui) {
        if self.result.is_none() {
            self.nothing_yet(
                ui,
                Icon::Report,
                "The report holds the results, the settings, the findings and a methods text. It is written by the run.",
                "control.export_report",
            );
            return;
        }
        let Some(res) = &self.result else { return };
        // the report is built once per run and robustness result, not per frame
        let key = format!("{}:{}:{}", self.result_gen, self.robustness.as_ref().map(|r| r.n_variants).unwrap_or(0), self.card.is_some());
        if self.report_cache.as_ref().map(|(k, _)| *k != key).unwrap_or(true) {
            let card = self.card.clone().unwrap_or_else(|| TrustCard::build(&res.record, self.robustness.as_ref(), None));
            let md = fiduwave_provenance::report_markdown(&self.pipeline, &res.record, self.robustness.as_ref(), &card);
            self.report_cache = Some((key, report_ui::parse_markdown(&md)));
        }
        ui.horizontal(|ui| {
            let r = theme::primary_button(ui, Icon::Report, "Export the report folder", true, self.dark);
            if attach_plain(r, "control.export_report", self.help_level, &mut self.focus).clicked() {
                self.export_report();
            }
            let r = theme::tool_button(ui, Icon::Code, "Export as Python", true);
            if attach_plain(r, "control.export_python", self.help_level, &mut self.focus).clicked() {
                self.export_python();
            }
        });
        ui.add_space(4.0);
        // the chapters, to jump to
        let blocks = &self.report_cache.as_ref().unwrap().1;
        let mut jump: Option<&str> = None;
        ui.horizontal_wrapped(|ui| {
            ui.spacing_mut().item_spacing.x = 2.0;
            for title in blocks.iter().filter_map(|b| if let report_ui::Block::Heading(2, t) = b { Some(t.as_str()) } else { None }) {
                let short = title.split(" (").next().unwrap_or(title);
                let r = ui.add(egui::Button::new(RichText::new(short).size(12.5)).frame_when_inactive(false));
                if attach_plain(r, "control.report_chapter", self.help_level, &mut self.focus).clicked() {
                    jump = Some(title);
                }
            }
        });
        ui.separator();
        // the buttons stay in reach while the report scrolls
        egui::ScrollArea::vertical().id_salt("report-text").auto_shrink([false, false]).show(ui, |ui| {
            report_ui::markdown_ui(ui, blocks, self.dark, jump);
        });
    }

    /// Node library (Simulink library browser / Blender add menu): rows to click or drag onto the canvas.
    fn library_window(&mut self, ui: &mut egui::Ui) {
        let level = self.help_level;
        let id = egui::Id::unique("library-search");
        // the arrows choose a line of what was found, as on the canvas
        let typing = ui.memory(|m| m.has_focus(id));
        let mut moved = false;
        if typing {
            ui.input_mut(|i| {
                if i.consume_key(egui::Modifiers::NONE, egui::Key::ArrowDown) {
                    self.library_line += 1;
                    moved = true;
                }
                if i.consume_key(egui::Modifiers::NONE, egui::Key::ArrowUp) {
                    self.library_line = self.library_line.saturating_sub(1);
                    moved = true;
                }
            });
        }
        let field = egui::TextEdit::singleline(&mut self.library_search)
            .id(id)
            .hint_text(format!("{}  Search blocks (wavelet, notch, HRV, ...)", Icon::Search.text()))
            .desired_width(f32::INFINITY);
        let search = ui.add(field);
        tour::mark(ui.ctx(), || "library-search".into(), search.rect);
        if std::mem::take(&mut self.focus_library) {
            search.request_focus();
        }
        if search.changed() {
            self.library_line = 0;
        }
        let entered = search.lost_focus() && ui.input(|i| i.key_pressed(egui::Key::Enter));
        // Escape or the cross brings every block back
        let mut emptied = search.lost_focus() && ui.input(|i| i.key_pressed(egui::Key::Escape));
        if !self.library_search.is_empty() {
            let cross = egui::Rect::from_center_size(search.rect.right_center() - egui::vec2(14.0, 0.0), egui::vec2(20.0, 20.0));
            let r = ui.put(cross, egui::Button::new(RichText::new(Icon::Cancel.text()).size(11.0)).frame_when_inactive(false).min_size(cross.size()));
            r.widget_info(|| egui::WidgetInfo::labeled(egui::Role::Button, true, "Show every block"));
            emptied |= attach_plain(r, "control.library_all", level, &mut self.focus).clicked();
        }
        if emptied {
            self.library_search.clear();
        }
        attach_plain(search, "control.library_search", level, &mut self.focus);
        let needle = self.library_search.trim().to_string();
        let found = node_editor::find_blocks(&needle);
        self.library_line = self.library_line.min(found.len().saturating_sub(1));
        let registry = fiduwave_pipeline::registry();
        let says = match (needle.is_empty(), found.len()) {
            (true, _) => format!(
                "{} blocks in {} categories. Click to add after the selected node, or drag onto the node editor.",
                registry.len(),
                Category::ALL.len()
            ),
            (false, 0) => "No block has these words. Try a shorter one, such as filter, peak or power.".to_string(),
            (false, 1) => "1 block. Enter adds it after the selected node.".to_string(),
            (false, n) => format!("{n} blocks, the best first. Enter adds the marked one after the selected node."),
        };
        let r = ui.label(RichText::new(says).small().weak());
        attach_plain(r, "control.node_library", level, &mut self.focus);
        let mut to_add: Option<&'static str> = None;
        if !needle.is_empty() {
            for (line, b) in found.iter().enumerate() {
                let marked = line == self.library_line;
                let r = self.library_row(ui, b, marked, true);
                if marked && moved {
                    r.scroll_to_me(None);
                }
                if r.clicked() || (marked && entered) {
                    to_add = Some(b.id);
                }
            }
        }
        for (ci, cat) in Category::ALL.iter().enumerate().filter(|_| needle.is_empty()) {
            let blocks: Vec<&'static fiduwave_pipeline::BlockDef> = registry.iter().filter(|b| b.category == *cat).collect();
            if blocks.is_empty() {
                continue;
            }
            let colour = node_editor::category_color(Some(*cat));
            let title =
                RichText::new(format!("{}   {}", cat.label(), blocks.len())).family(egui::FontFamily::Name(theme::SEMIBOLD.into())).size(13.0);
            let header = egui::CollapsingHeader::new(title).id_salt(("libcat", ci)).default_open(ci < 2).icon(move |ui, _, response| {
                ui.painter().rect_filled(egui::Rect::from_center_size(response.rect.center(), egui::vec2(4.0, 12.0)), 1.0, colour);
            });
            let shown = header.show(ui, |ui| {
                for b in blocks {
                    if self.library_row(ui, b, false, false).clicked() {
                        to_add = Some(b.id);
                    }
                }
            });
            attach_plain(shown.header_response, "control.node_library", level, &mut self.focus);
        }
        if let Some(id) = to_add {
            let after = self.selected.clone().or_else(|| self.pipeline.steps.last().map(|s| s.id.clone()));
            self.apply_graph_actions(vec![GraphAction::Add { block: id.to_string(), at: None, join: Join::Behind(after) }]);
            self.open_pane(Pane::Nodes);
        }
    }

    /// One block of the library, to click or to drag. The marked one is what Enter adds.
    fn library_row(&mut self, ui: &mut egui::Ui, b: &'static fiduwave_pipeline::BlockDef, marked: bool, with_category: bool) -> egui::Response {
        let p = theme::palette(self.dark);
        let what = HelpRegistry::builtin().get(b.id).map(|e| e.what.as_str()).unwrap_or_default();
        let inner = ui.dnd_drag_source(egui::Id::unique(("lib", b.id)), b.id.to_string(), |ui| {
            let wide = ui.available_width().max(160.0);
            let (rect, _) = ui.allocate_exact_size(egui::vec2(wide, 36.0), egui::Sense::hover());
            let fill = if marked {
                p.accent_soft
            } else if ui.rect_contains_pointer(rect) {
                p.bg_pane_alt
            } else {
                Color32::TRANSPARENT
            };
            ui.painter().rect_filled(rect, 5.0, fill);
            ui.painter().rect_filled(
                egui::Rect::from_min_size(rect.min + egui::vec2(2.0, 6.0), egui::vec2(3.0, 24.0)),
                1.5,
                node_editor::category_color(Some(b.category)),
            );
            let mut right = rect.max.x - 6.0;
            if with_category {
                let font = egui::FontId::proportional(10.5);
                let kind = ui.painter().text(egui::pos2(right, rect.min.y + 5.0), egui::Align2::RIGHT_TOP, b.category.label(), font, p.text_muted);
                right = kind.min.x - 8.0;
            }
            let text_x = rect.min.x + 12.0;
            let name = egui::FontId::new(13.0, egui::FontFamily::Name(theme::SEMIBOLD.into()));
            for (text, font, color, y, until) in
                [(b.name, name, p.text, 3.0, right), (what, egui::FontId::proportional(11.0), p.text_weak, 20.0, rect.max.x - 6.0)]
            {
                let mut job = egui::text::LayoutJob::single_section(text.to_string(), egui::TextFormat::simple(font, color));
                job.wrap = egui::text::TextWrapping::truncate_at_width(until - text_x);
                let galley = ui.painter().layout_job(job);
                ui.painter().galley(egui::pos2(text_x, rect.min.y + y), galley, color);
            }
        });
        let resp = inner.response.interact(egui::Sense::click());
        resp.widget_info(|| egui::WidgetInfo::labeled(egui::Role::Button, true, b.name));
        tour::mark_visible(ui, || format!("block:{}", b.id), resp.rect);
        // the help says what the block would do with the chosen channel
        let vars = if resp.hovered() {
            let facts = self.recording.as_ref().and_then(|r| r.channels.get(self.channel).map(|c| c.facts(&r.metadata))).unwrap_or_default();
            help_vars(b.id, &b.resolve_params(&Params::new()), &facts)
        } else {
            HashMap::new()
        };
        attach(resp, b.id, &vars, self.help_level, &mut self.focus)
    }

    // ------------------------------------------------------------------ result views
    fn heatmap_window(&mut self, ui: &mut egui::Ui) {
        let level = self.help_level;
        let dark = self.dark;
        let prefer_extra = self.heat_settings.show_extra;
        // the matrix is borrowed from the result, not cloned every frame
        let found = self.find_output(|o| views::matrix_of(o, false).is_some()).map(|(sid, _)| sid);
        let has_image = self.recording.as_ref().map(|r| !r.images.is_empty()).unwrap_or(false);
        match (found, has_image) {
            (Some(sid), _) => {
                let out = self.result.as_ref().and_then(|r| r.outputs.get(&sid));
                let has_both =
                    out.map(|o| o.extra.as_ref().map(|v| v.as_matrix().is_some()).unwrap_or(false) && o.value.as_matrix().is_some()).unwrap_or(false);
                ui.horizontal(|ui| {
                    let r = ui.label(RichText::new(format!("matrix from node '{sid}'")).small());
                    attach_plain(r, "control.heatmap_view", level, &mut self.focus);
                    if has_both {
                        ui.checkbox(&mut self.heat_settings.show_extra, "show the extra matrix")
                            .tip("This node produced two matrices (for example power and phase); switch between them.");
                    }
                });
                if let Some(m) = out.and_then(|o| views::matrix_of(o, prefer_extra)) {
                    let key = format!("{sid}:{}:{}", self.result_gen, prefer_extra);
                    views::heatmap_ui(ui, &key, m, &mut self.heat_settings, &mut self.heat_cache, dark, self.help_level, &mut self.focus);
                }
            }
            (None, true) => {
                let img = self.recording.as_ref().and_then(|r| r.images.first()).unwrap();
                let r = ui.label(RichText::new(format!("image preview from the recording: {} ({} × {})", img.name, img.rows, img.cols)).small());
                attach_plain(r, "control.heatmap_view", level, &mut self.focus);
                let m = fiduwave_pipeline::Matrix {
                    kind: fiduwave_pipeline::MatrixKind::Image,
                    rows: img.rows,
                    cols: img.cols,
                    data: img.data.clone(),
                    x: Vec::new(),
                    y: Vec::new(),
                    x_label: "column".into(),
                    y_label: "row".into(),
                    value_label: img.name.clone(),
                    row_labels: Vec::new(),
                    col_labels: Vec::new(),
                    log_scale: false,
                };
                views::heatmap_ui(ui, "recording-image", &m, &mut self.heat_settings, &mut self.heat_cache, dark, self.help_level, &mut self.focus);
            }
            _ => {
                self.nothing_yet(
                    ui,
                    Icon::Table,
                    "Maps appear here: a spectrogram, scalogram, connectivity, epochs or an MRI slice. Add such a node and choose it after a run.",
                    "control.heatmap_view",
                );
            }
        }
    }

    fn polezero_window(&mut self, ui: &mut egui::Ui) {
        let level = self.help_level;
        let dark = self.dark;
        let found = self.find_output(|o| filter_of(o).is_some()).map(|(sid, out)| (sid, filter_of(out).unwrap().clone()));
        match found {
            Some((sid, fd)) => {
                let r = ui.label(RichText::new(format!("filter from node '{sid}'")).small());
                attach_plain(r, "control.polezero_view", level, &mut self.focus);
                views::polezero_ui(ui, &fd, dark);
            }
            None => {
                self.nothing_yet(
                    ui,
                    Icon::CircleDot,
                    "The poles and zeros of a filter appear here. Every filter node has them.",
                    "control.polezero_view",
                );
            }
        }
    }

    fn freq_response_window(&mut self, ui: &mut egui::Ui) {
        let level = self.help_level;
        let found = self.find_output(|o| filter_of(o).is_some()).map(|(sid, out)| (sid, filter_of(out).unwrap().clone()));
        match found {
            Some((sid, fd)) => {
                let r = ui.label(RichText::new(format!("filter from node '{sid}'")).small());
                attach_plain(r, "control.freqresp_view", level, &mut self.focus);
                let r = views::freq_response_ui(ui, &fd, &mut self.log_freq);
                attach_plain(r, "control.log_frequency", self.help_level, &mut self.focus);
            }
            None => {
                self.nothing_yet(
                    ui,
                    Icon::Filter,
                    "What a filter keeps, how it turns the phase and how long it delays appears here. Every filter node has it.",
                    "control.freqresp_view",
                );
            }
        }
    }

    /// RR intervals of the selected node, else the last RR/peaks producer.
    fn rr_for_views(&self) -> Option<(String, Vec<f64>)> {
        self.find_output(|o| o.value.as_rr().is_some() || o.value.as_peaks().is_some()).map(|(sid, out)| {
            let rr = match &out.value {
                Value::Rr(r) => r.rr_ms.clone(),
                Value::Peaks { t_s, .. } => t_s.windows(2).map(|w| 1000.0 * (w[1] - w[0])).collect(),
                _ => Vec::new(),
            };
            (sid, rr)
        })
    }

    fn poincare_window(&mut self, ui: &mut egui::Ui) {
        let level = self.help_level;
        match self.rr_for_views() {
            Some((sid, rr)) => {
                let r = ui.label(RichText::new(format!("RR intervals from node '{sid}'")).small());
                attach_plain(r, "control.poincare_view", level, &mut self.focus);
                views::poincare_ui(ui, &rr, self.dark);
            }
            None => {
                self.nothing_yet(
                    ui,
                    Icon::Bubbles,
                    "Every heartbeat interval against the next one. It needs a step that finds beats, in an ECG or a PPG.",
                    "control.poincare_view",
                );
            }
        }
    }

    fn histogram_window(&mut self, ui: &mut egui::Ui) {
        let level = self.help_level;
        // value lists first (intervals, samples, curves); a node's scalars only when nothing else exists
        let has_values = |o: &StepOutput| {
            matches!(o.value, Value::Rr(_) | Value::Peaks { .. } | Value::Signal(_) | Value::Multi(_) | Value::Waveform { .. } | Value::Spectrum(_))
        };
        let found = self.find_output(has_values).or_else(|| self.find_output(|o| matches!(o.value, Value::Scalars(_)))).map(|(sid, _)| sid);
        let Some(sid) = found else {
            self.nothing_yet(ui, Icon::Histogram, "How often each value occurs in the result of the chosen node.", "control.histogram_view");
            return;
        };
        // bins slider first, so that a change rebuilds the cached histogram this frame
        ui.horizontal(|ui| {
            let r = ui.label(RichText::new(format!("from node '{sid}'")).small());
            attach_plain(r, "control.histogram_view", level, &mut self.focus);
            ui.add(egui::Slider::new(&mut self.hist_bins, 5..=200).text("bins"));
        });
        let key = format!("{}:{}:{}", self.result_gen, sid, self.hist_bins);
        if self.hist_cache.as_ref().map(|c| c.key != key).unwrap_or(true) {
            let out = self.result.as_ref().and_then(|r| r.outputs.get(&sid));
            let (values, unit, name): (Vec<f64>, String, String) = match out.map(|o| &o.value) {
                Some(Value::Rr(r)) => (r.rr_ms.clone(), "ms".into(), "RR intervals".into()),
                Some(Value::Peaks { t_s, .. }) => {
                    (t_s.windows(2).map(|w| 1000.0 * (w[1] - w[0])).collect(), "ms".into(), "intervals between peaks".into())
                }
                Some(Value::Signal(c)) => (c.data.clone(), c.unit.symbol().to_string(), format!("samples of {}", c.name)),
                Some(Value::Multi(chs)) => (
                    chs.iter().flat_map(|c| c.data.iter().copied()).collect(),
                    chs.first().map(|c| c.unit.symbol().to_string()).unwrap_or_default(),
                    "samples of all channels".into(),
                ),
                Some(Value::Waveform { y, unit, name, .. }) => (y.clone(), unit.symbol().to_string(), name.clone()),
                Some(Value::Spectrum(s)) => (s.power.clone(), "power".into(), "spectrum bins".into()),
                Some(Value::Scalars(m)) => (m.values().map(|s| s.value).collect(), String::new(), "scalars".into()),
                _ => (Vec::new(), String::new(), String::new()),
            };
            let values: Vec<f64> = values.into_iter().filter(|v| v.is_finite()).collect();
            let (edges, counts) =
                if values.len() >= 2 { fiduwave_dsp::stats::histogram(&values, self.hist_bins, None) } else { (Vec::new(), Vec::new()) };
            let describe = fiduwave_dsp::stats::describe(&values);
            self.hist_cache = Some(cache::HistogramData { key, edges, counts, describe, n: values.len(), unit, name });
        }
        let data = self.hist_cache.as_ref().unwrap();
        views::histogram_cached_ui(ui, data);
    }

    fn curve_window(&mut self, ui: &mut egui::Ui) {
        let level = self.help_level;
        // the points are copied once per run and step, not in every frame
        if let Some((sid, out)) = self.find_output(views::has_curve) {
            let key = format!("{}:{sid}", self.result_gen);
            if self.curve_cache.as_ref().is_none_or(|c| c.0 != key) {
                let fresh = views::curve_of(out).map(|c| (key, sid, c));
                self.curve_cache = fresh;
            }
        } else {
            self.curve_cache = None;
        }
        match &self.curve_cache {
            Some((_, sid, curve)) => {
                let r = ui.label(RichText::new(format!("from node '{sid}'")).small());
                attach_plain(r, "control.curve_view", level, &mut self.focus);
                views::curve_ui(ui, curve, self.dark);
            }
            None => {
                self.nothing_yet(
                    ui,
                    Icon::Diagnostic,
                    "Curves appear here: an average beat, a cross-correlation, a Taylor polynomial, a comparison of two methods.",
                    "control.curve_view",
                );
            }
        }
    }

    fn values_window(&mut self, ui: &mut egui::Ui) {
        let level = self.help_level;
        let dark = self.dark;
        let p = theme::palette(dark);
        let reg = HelpRegistry::builtin();
        if self.result.is_none() {
            self.nothing_yet(ui, Icon::List, "Every number of the chosen node, with its unit and its meaning.", "control.values_view");
            return;
        }
        let Some(res) = &self.result else { return };
        // the chosen step, else the one with the main result
        let main = || {
            res.record.target.as_ref().and_then(|t| t.key.split('.').next()).filter(|id| self.pipeline.step(id).is_some()).map(|id| id.to_string())
        };
        let sid = self.selected.clone().filter(|s| s != SOURCE).or_else(main).or_else(|| self.pipeline.steps.last().map(|s| s.id.clone()));
        let Some(sid) = sid else {
            ui.label(RichText::new("The pipeline has no nodes yet.").weak());
            return;
        };
        let def = self.pipeline.step(&sid).and_then(|s| block(&s.block));
        let out = res.outputs.get(&sid);
        let numbers = out.map(|o| match &o.value {
            Value::Scalars(m) => m,
            _ => &o.scalars,
        });
        let scalars: Vec<(String, fiduwave_pipeline::Scalar)> = match (numbers, def) {
            (Some(m), Some(d)) => d.in_order(m).into_iter().map(|(k, v)| (k.clone(), v.clone())).collect(),
            (Some(m), None) => m.iter().map(|(k, v)| (k.clone(), v.clone())).collect(),
            (None, _) => Vec::new(),
        };
        let names = names_of(def, &scalars.iter().map(|(k, v)| (k, v)).collect::<Vec<_>>());
        let full_name = |k: &str| scalars.iter().position(|(key, _)| key == k).map(|i| names[i].clone()).unwrap_or_default();
        ui.horizontal(|ui| {
            let (strip, _) = ui.allocate_exact_size(egui::vec2(4.0, 30.0), egui::Sense::hover());
            ui.painter().rect_filled(strip, 2.0, node_editor::category_color(def.map(|d| d.category)));
            ui.vertical(|ui| {
                let r = ui.label(theme::semibold(def.map(|d| d.title()).unwrap_or("Step"), 15.0));
                attach_plain(r, "control.values_view", level, &mut self.focus);
                let summary = out.map(|o| format!("  |  {}", o.value.summary())).unwrap_or_default();
                ui.label(RichText::new(format!("{sid}{summary}")).small().weak());
            });
            let text = out.and_then(|o| o.text.clone()).unwrap_or_default();
            if !scalars.is_empty() || !text.is_empty() {
                theme::right_aligned(ui, "values_copy", |ui| {
                    let r = theme::tool_button(ui, Icon::Copy, "Copy", true);
                    if attach_plain(r, "control.values_copy", level, &mut self.focus).clicked() {
                        let mut table = String::from("name\tvalue\tunit\n");
                        for (k, v) in &scalars {
                            table += &format!("{}\t{}\t{}\n", full_name(k), v.value, v.unit);
                        }
                        if !text.is_empty() {
                            table += &format!("\n{text}\n");
                        }
                        ui.ctx().copy_text(table);
                        self.status = "Copied the values; paste them into a spreadsheet or a text.".into();
                    }
                });
            }
        });
        let Some(out) = out else {
            let status = match res.record.steps.iter().find(|s| s.step_id == sid).map(|s| &s.status) {
                Some(StepStatus::Failed(why)) => format!("This step failed: {why}"),
                Some(StepStatus::Refused(why)) => format!("This step refused to answer: {why}"),
                Some(StepStatus::Skipped(why)) => format!("This step was left out: {why}"),
                Some(StepStatus::Disabled) => "This step is switched off.".into(),
                Some(StepStatus::Blocked) => "A rule stopped this step before it ran; the Findings pane says why.".into(),
                Some(StepStatus::Ok) | None => "This step has not run yet. Press Run.".into(),
            };
            ui.add_space(8.0);
            ui.label(RichText::new(status).color(p.warning));
            return;
        };
        ui.add_space(6.0);
        if let Value::Refused { reason } = &out.value {
            ui.label(RichText::new("This step refused to answer.").strong().color(p.warning));
            ui.label(reason);
            return;
        }
        let (absent, present): (Vec<_>, Vec<_>) = scalars.iter().partition(|(_, v)| v.value.is_nan());
        if !present.is_empty() {
            let wide = ui.available_width() > 560.0;
            egui::Grid::new(("values", &sid)).num_columns(if wide { 4 } else { 3 }).striped(true).spacing([18.0, 7.0]).show(ui, |ui| {
                for head in ["Name", "Value", "Unit", "Meaning"].iter().take(if wide { 4 } else { 3 }) {
                    ui.label(RichText::new(*head).small().weak());
                }
                ui.end_row();
                for (k, v) in &present {
                    let r = ui.label(full_name(k));
                    attach_plain(r, &v.help_id, level, &mut self.focus);
                    ui.label(theme::semibold(fmt_value(k, v.value), 14.0).color(p.accent));
                    ui.label(RichText::new(&v.unit).weak());
                    if wide {
                        let meaning = reg.get(&v.help_id).map(|e| e.what.clone()).unwrap_or_default();
                        ui.add(egui::Label::new(RichText::new(meaning).small().color(p.text_weak)).wrap());
                    }
                    ui.end_row();
                }
            });
        }
        if !absent.is_empty() {
            ui.add_space(6.0);
            ui.horizontal_wrapped(|ui| {
                ui.spacing_mut().item_spacing.x = 4.0;
                ui.label(RichText::new("Without a value here:").small().weak());
                for (i, (k, v)) in absent.iter().enumerate() {
                    let end = if i + 1 < absent.len() { "," } else { "" };
                    let r = ui.label(RichText::new(format!("{}{end}", full_name(k))).small().weak());
                    attach_plain(r, &v.help_id, level, &mut self.focus);
                }
            });
        }
        if let Some(t) = &out.text {
            ui.add_space(8.0);
            egui::Frame::new().fill(p.bg_app).corner_radius(6.0).inner_margin(10.0).show(ui, |ui| {
                ui.set_min_width(ui.available_width());
                // tables keep their columns and scroll; sentences are wrapped
                let table = t.lines().count() > 1 && t.lines().any(|l| l.trim().contains("  ") || l.contains('\t'));
                if table {
                    egui::ScrollArea::horizontal().id_salt(("values_text", &sid)).show(ui, |ui| {
                        ui.add(egui::Label::new(RichText::new(t.trim_end()).monospace()).selectable(true).extend());
                    });
                } else {
                    ui.add(egui::Label::new(RichText::new(t.trim_end())).selectable(true).wrap());
                }
            });
        }
        if let Value::Matrix(m) = &out.value {
            ui.add_space(8.0);
            let what = if m.value_label.is_empty() { String::new() } else { format!("  |  {}", m.value_label) };
            ui.label(RichText::new(format!("{} rows, {} columns{what}", m.rows, m.cols)).small().weak());
            // a table is meant to be read, a picture only needs its corner
            let is_table = matches!(m.kind, fiduwave_pipeline::MatrixKind::Table | fiduwave_pipeline::MatrixKind::Features);
            let (nr, nc) = if is_table { (m.rows.min(60), m.cols.min(30)) } else { (m.rows.min(12), m.cols.min(10)) };
            egui::ScrollArea::horizontal().id_salt(("matrix_scroll", &sid)).show(ui, |ui| {
                egui::Grid::new(("matrix_values", &sid)).striped(true).spacing([14.0, 4.0]).show(ui, |ui| {
                    ui.label("");
                    for c in 0..nc {
                        let name =
                            m.col_labels.get(c).cloned().unwrap_or_else(|| m.x.get(c).map(|v| fmt_num(*v)).unwrap_or_else(|| (c + 1).to_string()));
                        ui.add(egui::Label::new(RichText::new(name).small().weak()).extend());
                    }
                    ui.end_row();
                    for r in 0..nr {
                        let name =
                            m.row_labels.get(r).cloned().unwrap_or_else(|| m.y.get(r).map(|v| fmt_num(*v)).unwrap_or_else(|| (r + 1).to_string()));
                        ui.add(egui::Label::new(RichText::new(name).small().weak()).extend());
                        for c in 0..nc {
                            ui.add(egui::Label::new(RichText::new(fmt_num(m.get(r, c))).monospace()).extend());
                        }
                        ui.end_row();
                    }
                });
            });
            if m.rows > nr || m.cols > nc {
                ui.label(RichText::new("(first rows and columns only; the heat map shows all of it)").small().weak());
            }
        }
        if !out.events.is_empty() {
            ui.separator();
            ui.label(RichText::new(format!("{} events", out.events.len())).small());
            for e in out.events.iter().take(30) {
                ui.label(
                    RichText::new(format!(
                        "{} s  {}{}",
                        fmt_num(e.time_s),
                        e.label,
                        e.duration_s.map(|d| format!(" ({} s)", fmt_num(d))).unwrap_or_default()
                    ))
                    .small()
                    .monospace(),
                );
            }
        }
        if out.text.is_none() && scalars.is_empty() && out.events.is_empty() && !matches!(out.value, Value::Matrix(_)) {
            ui.label(RichText::new("This node produced a signal or curve; see the Timeline, Curve or Spectrum windows.").weak());
        }
    }

    fn figures_window(&mut self, ui: &mut egui::Ui) {
        let level = self.help_level;
        let from_pipeline = self.console.n_pipeline_figures.min(self.figures.len());
        let summary = match (from_pipeline, self.figures.len() - from_pipeline) {
            (1, 0) => "1 figure".to_string(),
            (n, 0) => format!("{n} figures"),
            (0, n) => format!("{n} from scripts"),
            (n, m) => format!("{n} from the pipeline, {m} from scripts"),
        };
        if self.figures.is_empty() {
            self.nothing_yet(
                ui,
                Icon::Picture,
                "Figures appear here: from plot nodes, from most analysis nodes and from scripts. Several panels and curves can share one figure.",
                "control.figures_view",
            );
            return;
        }
        let dark = self.dark;
        let focus = &mut self.focus;
        let action = figures_ui::figures_ui(ui, &self.figures, &mut self.fig_state, dark, |ui| {
            let r = ui.add(egui::Label::new(RichText::new(summary).small().weak()).truncate());
            attach_plain(r, "control.figures_view", level, focus);
        });
        match action {
            Some(figures_ui::FigureAction::SaveSvg(i)) => {
                if let Some(fig) = self.figures.get(i) {
                    let stem = fiduwave_provenance::figures::figure_file_stem(&fig.name);
                    if let Some(path) = dialogs::save_file(("SVG", &["svg"]), &format!("{stem}.svg")) {
                        let svg = fiduwave_provenance::figure_svg(fig, self.fig_state.export_dark);
                        match std::fs::write(&path, svg) {
                            Ok(_) => self.saved(&path, ""),
                            Err(e) => self.problem(format!("Could not write: {e}")),
                        }
                    }
                }
            }
            Some(figures_ui::FigureAction::SavePng(i)) => {
                if let Some(fig) = self.figures.get(i) {
                    let stem = fiduwave_provenance::figures::figure_file_stem(&fig.name);
                    if let Some(path) = dialogs::save_file(("PNG", &["png"]), &format!("{stem}.png")) {
                        let picture = figures_ui::figure_picture(fig, &self.fig_state).png_at(self.fig_state.dpi as f32);
                        match std::fs::write(&path, picture) {
                            Ok(_) => self.saved(&path, ""),
                            Err(e) => self.problem(format!("Could not write: {e}")),
                        }
                    }
                }
            }
            None => {}
        }
    }

    /// Dispatch one editor pane to its drawing function (docked and floating modes share this).
    fn draw_pane(&mut self, ui: &mut egui::Ui, pane: Pane) {
        match pane {
            Pane::Signals => self.signals_window(ui),
            Pane::Timeline => self.timeline_window(ui),
            Pane::Nodes => self.nodes_window(ui),
            Pane::Library => self.library_window(ui),
            Pane::Inspector => self.inspector_window(ui),
            Pane::Findings => self.findings_window(ui),
            Pane::Trust => self.trust_window(ui),
            Pane::Report => self.report_window(ui),
            Pane::Spectrum => self.spectrum_window(ui),
            Pane::Sync => self.sync_window(ui),
            Pane::Help => self.help_window(ui),
            Pane::HeatMap => self.heatmap_window(ui),
            Pane::PoleZero => self.polezero_window(ui),
            Pane::FreqResponse => self.freq_response_window(ui),
            Pane::Poincare => self.poincare_window(ui),
            Pane::Histogram => self.histogram_window(ui),
            Pane::Curve => self.curve_window(ui),
            Pane::Values => self.values_window(ui),
            Pane::Figures => self.figures_window(ui),
            Pane::Console => self.console_window(ui),
            Pane::Workspace => self.workspace_window(ui),
            Pane::Editor => self.script_editor_window(ui),
        }
    }

    /// Full options dialog of one node (double-click), with every parameter including advanced ones.
    fn node_dialog_window(&mut self, ctx: &egui::Context) {
        let Some(sid) = self.node_dialog.clone() else { return };
        let Some(step) = self.pipeline.step(&sid).cloned() else {
            self.node_dialog = None;
            return;
        };
        let Some(def) = block(&step.block) else {
            self.node_dialog = None;
            return;
        };
        let level = self.help_level;
        let reg = HelpRegistry::builtin();
        let mut open = true;
        let mut changes: Vec<(String, ParamValue)> = Vec::new();
        let mut set_enabled: Option<bool> = None;
        let mut set_input: Option<String> = None;
        let mut rename: Option<String> = None;
        let mut reset = false;
        let mut remove = false;
        let mut run_now = false;
        let facts = self.facts_for(&sid);
        let resolved = def.resolve_params(&step.params);
        let vars = help_vars(def.id, &resolved, &facts);
        let producers: Vec<String> = self.producers_for(&sid);
        let pctx = ParamCtx { producers: producers.clone(), channels: self.names_for(&sid) };
        let step_record = self.result.as_ref().and_then(|r| r.record.steps.iter().find(|s| s.step_id == sid).cloned());
        if self.new_name.0 != sid {
            self.new_name = (sid.clone(), sid.clone());
        }
        let mut new_id = std::mem::take(&mut self.new_name.1);
        let centre = ctx.content_rect().center();
        egui::Window::new(format!("Node options: {sid}"))
            .id(egui::Id::unique(("node_dialog", "window")))
            .open(&mut open)
            .default_pos(centre - egui::vec2(320.0, 300.0))
            .default_size(egui::vec2(640.0, (ctx.content_rect().height() - 150.0).clamp(360.0, 640.0)))
            .max_height(ctx.content_rect().height() - 90.0)
            .resizable(true)
            .collapsible(false)
            .vscroll(false)
            .show(ctx, |ui| {
                let dark = self.dark;
                let pal = theme::palette(dark);
                tour::mark(ui.ctx(), || "dialog".into(), ui.clip_rect());
                ui.horizontal(|ui| {
                    let (strip, _) = ui.allocate_exact_size(egui::vec2(5.0, 34.0), egui::Sense::hover());
                    ui.painter().rect_filled(strip, 2.0, node_editor::category_color(Some(def.category)));
                    ui.vertical(|ui| {
                        let r = ui.label(theme::semibold(def.title(), 17.0));
                        attach_plain(r, "control.node_options", level, &mut self.focus);
                        ui.label(RichText::new(format!("{}  |  {}", def.category.label(), def.id)).small().weak());
                    });
                });
                let footer = 52.0;
                egui::ScrollArea::vertical()
                    .id_salt("options")
                    .auto_shrink([false, false])
                    .max_height((ui.available_height() - footer).max(160.0))
                    .show(ui, |ui| {
                        let about = |ui: &mut egui::Ui| {
                            let Some(e) = reg.get(def.id) else { return };
                            ui.label(&e.what);
                            ui.label(RichText::new(format!("For: {}", e.purpose)).color(pal.text_weak));
                            if let Some(w) = &e.watch_out {
                                ui.label(RichText::new(format!("Watch out: {w}")).color(pal.warning));
                            }
                        };
                        // whoever writes a script needs the room for the code
                        if def.params.iter().any(is_code) {
                            let r = egui::CollapsingHeader::new("How this block works").show(ui, about);
                            attach_plain(r.header_response, "control.node_options", level, &mut self.focus);
                        } else {
                            about(ui);
                        }
                        if let Some(sr) = &step_record {
                            let trouble = match &sr.status {
                                StepStatus::Ok | StepStatus::Disabled => None,
                                StepStatus::Skipped(r) => Some(format!("It was left out in the last run: {r}")),
                                StepStatus::Refused(r) => Some(format!("It refused to answer in the last run: {r}")),
                                StepStatus::Failed(r) => Some(format!("It failed in the last run: {r}")),
                                StepStatus::Blocked => Some("A rule stopped it in the last run.".into()),
                            };
                            let color = |s: Severity| match s {
                                Severity::Block => pal.danger,
                                Severity::Warn => pal.warning,
                                Severity::Note => pal.text_muted,
                            };
                            let shown: Vec<_> = sr.findings.iter().filter(|f| f.severity != Severity::Note || !self.guided).collect();
                            if trouble.is_some() || !shown.is_empty() {
                                egui::Frame::new().fill(pal.bg_app).corner_radius(6.0).inner_margin(10.0).show(ui, |ui| {
                                    ui.set_min_width(ui.available_width());
                                    if let Some(text) = trouble {
                                        ui.add(egui::Label::new(RichText::new(text).color(pal.danger)).wrap());
                                    }
                                    for f in shown {
                                        ui.add(
                                            egui::Label::new(
                                                RichText::new(format!("{}, {}: {}", f.severity.label(), f.rule_id, f.message))
                                                    .color(color(f.severity))
                                                    .small(),
                                            )
                                            .wrap(),
                                        );
                                    }
                                });
                                ui.add_space(4.0);
                            }
                        }
                        theme::section(ui, "Settings", dark);
                        for pd in def.params.iter().filter(|pd| is_code(pd)) {
                            let help_id = format!("{}.{}", def.id, pd.id);
                            let current = resolved.get(pd.id).and_then(|v| v.as_str()).unwrap_or("").to_string();
                            let entry = reg.get(&help_id);
                            let lbl = ui.label(RichText::new(entry.map(|e| e.name.as_str()).unwrap_or(pd.id)).strong());
                            attach(lbl, &help_id, &vars, level, &mut self.focus);
                            let (new, rect) = code_widget(ui, &current, &help_id, "dlg", 14, dark, &vars, level, &mut self.focus);
                            changes.extend(new.map(|text| (pd.id.to_string(), ParamValue::Str(text))));
                            tour::mark_visible(ui, || format!("param:{}", pd.id), rect);
                            if let Some(e) = entry {
                                ui.label(RichText::new(&e.what).small());
                            }
                            ui.add_space(6.0);
                        }
                        egui::Grid::new("node_dialog_params").num_columns(3).spacing([10.0, 8.0]).striped(true).show(ui, |ui| {
                            for pd in def.params.iter().filter(|pd| !is_code(pd)) {
                                let help_id = format!("{}.{}", def.id, pd.id);
                                let entry = reg.get(&help_id);
                                let name = entry.map(|e| plain_name(&e.name, pd.unit())).unwrap_or(pd.id);
                                let lbl = ui.label(RichText::new(format!("{name}{}", if pd.advanced { " (advanced)" } else { "" })).strong());
                                attach(lbl, &help_id, &vars, level, &mut self.focus);
                                let current = resolved.get(pd.id).cloned().unwrap_or_else(|| pd.default.clone());
                                let shown = ui.scope(|ui| param_widget(ui, pd, &current, &help_id, "dlg", &vars, level, &mut self.focus, &pctx));
                                if let Some(v) = shown.inner {
                                    changes.push((pd.id.to_string(), v));
                                }
                                tour::mark_visible(ui, || format!("param:{}", pd.id), shown.response.rect);
                                ui.vertical(|ui| {
                                    ui.set_max_width(260.0);
                                    if let Some(e) = entry {
                                        ui.label(RichText::new(&e.what).small());
                                        if let Some(now) = &e.right_now {
                                            let filled = HelpRegistry::fill(now, &vars);
                                            if !filled.contains(['{', '?']) {
                                                ui.label(RichText::new(filled).small().color(Color32::from_rgb(120, 170, 255)));
                                            }
                                        }
                                    }
                                    let mut meta = Vec::new();
                                    meta.push(format!("default {}", pd.default.display()));
                                    if let (Some(a), Some(b)) = (pd.min, pd.max) {
                                        meta.push(format!("range {a} to {b}"));
                                    }
                                    if !pd.alternatives.is_empty() {
                                        meta.push(format!(
                                            "robustness alternatives: {}",
                                            pd.alternatives.iter().map(|a| a.display()).collect::<Vec<_>>().join(", ")
                                        ));
                                    }
                                    ui.label(RichText::new(meta.join(" · ")).small().weak());
                                });
                                ui.end_row();
                            }
                        });
                        if def.params.is_empty() {
                            ui.label(RichText::new("This block has no settings.").weak());
                        }
                        if !def.rules.is_empty() {
                            theme::section(ui, "Rules that check it", dark);
                        }
                        for rid in &def.rules {
                            let r = ui.label(format!("{rid}: {}", reg.get(&format!("rule.{rid}")).map(|e| e.name.clone()).unwrap_or_default()));
                            attach_plain(r, &format!("rule.{rid}"), level, &mut self.focus);
                        }
                        if !def.outputs.is_empty() {
                            theme::section(ui, "Results", dark);
                            for o in &def.outputs {
                                let hid = format!("{}.out.{}", def.id, o);
                                let value = step_record.as_ref().and_then(|sr| sr.scalars.get(*o));
                                let val = value.map(|v| format!(" = {}", with_unit(fmt_value(o, v.value), &v.unit))).unwrap_or_default();
                                let name = reg
                                    .get(&hid)
                                    .map(|e| plain_name(&e.name, value.map_or("", |v| &v.unit)).to_string())
                                    .unwrap_or_else(|| o.replace('_', " "));
                                let what = reg.get(&hid).map(|e| e.what.clone()).unwrap_or_default();
                                let r = ui.horizontal_wrapped(|ui| {
                                    ui.spacing_mut().item_spacing.x = 6.0;
                                    ui.label(theme::semibold(format!("{name}{val}"), 13.0));
                                    ui.label(RichText::new(what).small().color(pal.text_weak));
                                });
                                attach_plain(r.response, &hid, level, &mut self.focus);
                            }
                        }
                        theme::section(ui, "Node", dark);
                        ui.horizontal(|ui| {
                            let mut en = step.enabled;
                            let r = ui.checkbox(&mut en, "Enabled");
                            attach_plain(r, "control.step_enabled", level, &mut self.focus);
                            if en != step.enabled {
                                set_enabled = Some(en);
                            }
                            ui.label("Input:");
                            let mut inp = step.input.clone();
                            let combo = egui::ComboBox::from_id_salt("node_input").selected_text(inp.clone()).show_ui(ui, |ui| {
                                for p in &producers {
                                    ui.selectable_value(&mut inp, p.clone(), p);
                                }
                            });
                            attach_plain(combo.response, "control.node_input", level, &mut self.focus);
                            if inp != step.input {
                                set_input = Some(inp);
                            }
                        });
                        ui.horizontal(|ui| {
                            ui.label("Id:");
                            let r = ui.add(egui::TextEdit::singleline(&mut new_id).desired_width(140.0));
                            attach_plain(r, "control.rename_node", level, &mut self.focus);
                            if attach_plain(ui.button("Rename"), "control.rename_node", level, &mut self.focus).clicked()
                                && new_id.trim() != sid
                                && !new_id.trim().is_empty()
                            {
                                rename = Some(new_id.trim().to_string());
                            }
                        });
                        if def.citation != "none" {
                            ui.add_space(4.0);
                            ui.add(egui::Label::new(RichText::new(format!("Reference: {}", def.citation)).small().weak()).wrap());
                        }
                    });
                ui.separator();
                ui.horizontal(|ui| {
                    let r = theme::primary_button(ui, Icon::Play, "Run pipeline", self.recording.is_some() && !self.is_busy(), dark);
                    if attach_plain(r, "control.run", level, &mut self.focus).clicked() {
                        run_now = true;
                    }
                    let r = theme::tool_button(ui, Icon::Refresh, "Reset to defaults", true);
                    if attach_plain(r, "control.reset_block", level, &mut self.focus).clicked() {
                        reset = true;
                    }
                    let r = theme::tool_button(ui, Icon::Delete, "Remove node", true);
                    if attach_plain(r, "control.remove_block", level, &mut self.focus).clicked() {
                        remove = true;
                    }
                });
            });
        self.new_name.1 = new_id;
        if !changes.is_empty() {
            self.set_params(&sid, changes, ctx.input(|i| i.time));
        }
        if let Some(en) = set_enabled {
            let p = self.edit();
            if let Some(st) = p.step_mut(&sid) {
                st.enabled = en;
            }
        }
        if let Some(inp) = set_input {
            let p = self.edit();
            if let Some(st) = p.step_mut(&sid) {
                st.input = inp;
            }
            p.sort_steps();
        }
        if reset {
            let p = self.edit();
            if let Some(st) = p.step_mut(&sid) {
                st.params.clear();
            }
        }
        if let Some(new) = rename {
            // a name stands in "step.output" and in pipeline files
            if self.pipeline.step(&new).is_some() || new == SOURCE {
                self.problem(format!("There is a node '{new}' already. Choose another name."));
            } else if new.contains(|c: char| !(c.is_alphanumeric() || c == '_' || c == '-')) {
                self.problem("A node name holds letters, digits, _ and - only, without spaces.");
            } else {
                self.rename_step(&sid, &new);
                self.node_dialog = Some(new);
            }
        }
        if remove {
            self.apply_graph_actions(vec![GraphAction::Remove(sid.clone())]);
            open = false;
        }
        if run_now {
            self.start_run();
        }
        if !open || self.escape_closes(ctx) {
            self.node_dialog = None;
            self.new_name = Default::default();
        }
    }

    /// Escape closes a dialog, but first a list that is open in it or the field being typed in.
    pub(crate) fn escape_closes(&self, ctx: &egui::Context) -> bool {
        let busy = egui::Popup::is_any_open(ctx) || ctx.memory(|m| m.focused().is_some());
        !busy && ctx.input(|i| i.key_pressed(egui::Key::Escape))
    }

    fn rename_step(&mut self, old: &str, new: &str) {
        self.edit().rename_step(old, new);
        if let Some(pos) = self.graph.positions.remove(old) {
            self.graph.positions.insert(new.to_string(), pos);
        }
        if self.selected.as_deref() == Some(old) {
            self.selected = Some(new.to_string());
        }
        if self.conclusion_output.starts_with(&format!("{old}.")) {
            self.conclusion_output = self.conclusion_output.replacen(old, new, 1);
        }
    }

    fn synth_window(&mut self, ctx: &egui::Context) {
        use fiduwave_biosignal::demo::{GROUPS, KINDS, options_of};
        if !self.synth.open {
            return;
        }
        let level = self.help_level;
        let dark = self.dark;
        let p = theme::palette(dark);
        let mut open = true;
        let mut create = false;
        let centre = ctx.content_rect().center();
        let high = 440.0f32.min(ctx.content_rect().height() - 190.0);
        egui::Window::new("Make a test signal")
            .open(&mut open)
            .collapsible(false)
            .resizable(false)
            .default_pos(centre - egui::vec2(340.0, 0.5 * high + 60.0))
            .show(ctx, |ui| {
                tour::mark(ui.ctx(), || "synth".into(), ui.clip_rect());
                ui.set_width(680.0);
                ui.label(
                    RichText::new("A computer model with a known truth: practise on it, or check whether a pipeline finds what is really there.")
                        .color(p.text_weak),
                );
                ui.add_space(6.0);
                ui.horizontal_top(|ui| {
                    ui.vertical(|ui| {
                        ui.set_width(235.0);
                        egui::ScrollArea::vertical().id_salt("synth-kinds").auto_shrink([false, false]).max_height(high).show(ui, |ui| {
                            ui.spacing_mut().item_spacing.y = 1.0;
                            for (group, kinds) in GROUPS {
                                ui.add_space(4.0);
                                ui.label(RichText::new(*group).small().color(p.accent));
                                for (kind, title, _) in kinds.iter().filter_map(|k| KINDS.iter().find(|known| known.0 == *k)) {
                                    let r = ui.selectable_label(self.synth.kind == *kind, *title);
                                    if attach_plain(r, "control.synth_kind", level, &mut self.focus).clicked() {
                                        self.synth.kind = kind;
                                        self.synth.options.duration_s = None;
                                    }
                                }
                            }
                        });
                    });
                    ui.separator();
                    ui.vertical(|ui| {
                        let (kind, title, inside) = *KINDS.iter().find(|k| k.0 == self.synth.kind).unwrap_or(&KINDS[0]);
                        ui.label(theme::semibold(title, 16.0));
                        ui.add(egui::Label::new(inside).wrap());
                        ui.add_space(6.0);
                        let o = &mut self.synth.options;
                        let focus = &mut self.focus;
                        egui::Grid::new("synth_grid").num_columns(2).spacing([16.0, 8.0]).show(ui, |ui| {
                            let mut row = |ui: &mut egui::Ui, name: &str, help: &str, add: &mut dyn FnMut(&mut egui::Ui) -> egui::Response| {
                                attach_plain(ui.label(name), help, level, focus);
                                let r = add(ui);
                                attach_plain(r, help, level, focus);
                                ui.end_row();
                            };
                            let uses = options_of(kind);
                            if uses.contains(&"length") {
                                let mut d = o.duration_s.unwrap_or(0.0);
                                row(ui, "Length (s, 0 = automatic)", "control.synth_duration", &mut |ui| {
                                    ui.add(egui::DragValue::new(&mut d).range(0.0..=7200.0))
                                });
                                o.duration_s = (d >= 10.0).then_some(d);
                            }
                            if uses.contains(&"hr") {
                                row(ui, "Heart rate (bpm)", "control.synth_hr", &mut |ui| {
                                    ui.add(egui::DragValue::new(&mut o.hr_bpm).range(30.0..=200.0))
                                });
                            }
                            if uses.contains(&"noise") {
                                row(ui, "Noise", "control.synth_noise", &mut |ui| {
                                    ui.add(egui::DragValue::new(&mut o.noise).range(0.0..=1.0).speed(0.005))
                                });
                            }
                            if uses.contains(&"ectopic") {
                                row(ui, "Early beats (fraction)", "control.synth_ectopic", &mut |ui| {
                                    ui.add(egui::DragValue::new(&mut o.ectopic).range(0.0..=0.5).speed(0.01))
                                });
                                let mut hum = o.mains_hz.is_some();
                                row(ui, "50 Hz mains hum", "control.synth_mains", &mut |ui| ui.checkbox(&mut hum, "add"));
                                o.mains_hz = hum.then_some(50.0);
                            }
                        });
                        ui.add_space(10.0);
                        let r = theme::primary_button(ui, Icon::Waveform, "Make the signal", true, dark);
                        if attach_plain(r, "control.synthetic", level, &mut self.focus).clicked() {
                            create = true;
                        }
                    });
                });
            });
        self.synth.open = open && !create && !self.escape_closes(ctx);
        if create {
            self.make_synthetic(false);
        }
    }

    /// Default arrangement of the editor windows inside `area`.
    fn default_rects(area: Rect) -> HashMap<&'static str, Rect> {
        let w = area.width();
        let h = area.height();
        let x = |f: f32| area.min.x + f * w;
        let y = |f: f32| area.min.y + f * h;
        let r = |x0: f32, y0: f32, x1: f32, y1: f32| Rect::from_min_max(pos2(x(x0) + 4.0, y(y0) + 4.0), pos2(x(x1) - 4.0, y(y1) - 4.0));
        let mut m = HashMap::new();
        m.insert("signals", r(0.0, 0.0, 0.19, 0.42));
        m.insert("library", r(0.0, 0.42, 0.19, 1.0));
        m.insert("timeline", r(0.19, 0.0, 0.73, 0.46));
        m.insert("nodes", r(0.19, 0.46, 0.73, 1.0));
        m.insert("inspector", r(0.73, 0.0, 1.0, 0.5));
        m.insert("findings", r(0.73, 0.5, 1.0, 0.76));
        m.insert("help", r(0.73, 0.76, 1.0, 1.0));
        m.insert("trust", r(0.19, 0.46, 0.73, 1.0));
        m.insert("report", r(0.19, 0.0, 0.73, 1.0));
        m.insert("spectrum", r(0.19, 0.46, 0.73, 1.0));
        m.insert("sync", r(0.73, 0.0, 1.0, 0.58));
        m.insert("heatmap", r(0.19, 0.0, 0.73, 0.46));
        m.insert("curve", r(0.19, 0.0, 0.73, 0.46));
        m.insert("poincare", r(0.19, 0.46, 0.73, 1.0));
        m.insert("histogram", r(0.19, 0.46, 0.73, 1.0));
        m.insert("freqresp", r(0.19, 0.46, 0.73, 1.0));
        m.insert("polezero", r(0.19, 0.46, 0.73, 1.0));
        m.insert("values", r(0.73, 0.0, 1.0, 0.5));
        m.insert("figures", r(0.19, 0.0, 0.73, 1.0));
        m.insert("console", r(0.19, 0.55, 0.73, 1.0));
        m.insert("workspace", r(0.0, 0.42, 0.19, 1.0));
        m.insert("editor", r(0.19, 0.0, 0.73, 0.55));
        m
    }
}

/// What a parameter editor needs besides the parameter: candidate second inputs and channel names.
struct ParamCtx {
    producers: Vec<String>,
    channels: Vec<String>,
}

/// Is this setting a program of several lines?
fn is_code(pd: &ParamDef) -> bool {
    pd.kind == ParamKind::Text && pd.id == "code"
}

/// A script as a setting: all the width there is, several lines and the colours of the script editor.
/// Returns the new text once the field is left, and the place of the field.
#[allow(clippy::too_many_arguments)]
fn code_widget(
    ui: &mut egui::Ui,
    current: &str,
    help_id: &str,
    salt: &str,
    rows: usize,
    dark: bool,
    vars: &HashMap<String, String>,
    level: HelpLevel,
    focus: &mut HelpFocus,
) -> (Option<String>, Rect) {
    let typed = egui::Id::unique((salt, help_id, "textbuf"));
    let mut text = ui.ctx().data(|d| d.get_temp::<String>(typed)).unwrap_or_else(|| current.to_string());
    let mut colours =
        |ui: &egui::Ui, buf: &dyn egui::TextBuffer, width: f32| ui.painter().layout_job(console_ui::highlight(buf.as_str(), ui.style(), dark, width));
    let r = ui.add(
        egui::TextEdit::multiline(&mut text).code_editor().desired_rows(rows).desired_width(f32::INFINITY).lock_focus(true).layouter(&mut colours),
    );
    let (changed, left, rect) = (r.changed(), r.lost_focus(), r.rect);
    attach(r, help_id, vars, level, focus);
    if changed {
        ui.ctx().data_mut(|d| d.insert_temp(typed, text.clone()));
    }
    if left {
        ui.ctx().data_mut(|d| d.remove::<String>(typed));
    }
    ((left && text != current).then_some(text), rect)
}

/// Draws the editing widget for one parameter and returns the new value when the user changed it.
/// Handles choices, booleans, integers, numbers, free text, step references, channel references and paths.
#[allow(clippy::too_many_arguments)]
fn param_widget(
    ui: &mut egui::Ui,
    pd: &ParamDef,
    current: &ParamValue,
    help_id: &str,
    salt: &str,
    vars: &HashMap<String, String>,
    level: HelpLevel,
    focus: &mut HelpFocus,
    ctx: &ParamCtx,
) -> Option<ParamValue> {
    let cur_str = current.as_str().unwrap_or("").to_string();
    if !pd.choices.is_empty() {
        let mut sel = cur_str.clone();
        let combo = egui::ComboBox::from_id_salt((salt, help_id)).selected_text(sel.clone()).show_ui(ui, |ui| {
            for c in &pd.choices {
                ui.selectable_value(&mut sel, c.to_string(), *c);
            }
        });
        attach(combo.response, help_id, vars, level, focus);
        return (sel != cur_str).then_some(ParamValue::Str(sel));
    }
    match pd.kind {
        ParamKind::StepRef | ParamKind::ChannelRef => {
            let none_label = if pd.kind == ParamKind::StepRef { "(none)" } else { "(automatic)" };
            let options: &[String] = if pd.kind == ParamKind::StepRef { &ctx.producers } else { &ctx.channels };
            let mut sel = cur_str.clone();
            let shown = if sel.is_empty() { none_label.to_string() } else { sel.clone() };
            let combo = egui::ComboBox::from_id_salt((salt, help_id)).selected_text(shown).show_ui(ui, |ui| {
                ui.selectable_value(&mut sel, String::new(), none_label);
                for o in options {
                    ui.selectable_value(&mut sel, o.clone(), o);
                }
            });
            attach(combo.response, help_id, vars, level, focus);
            (sel != cur_str).then_some(ParamValue::Str(sel))
        }
        ParamKind::Text | ParamKind::Path => {
            // keep what is being typed in egui's temporary memory; commit when the field loses focus
            let buf_id = egui::Id::unique((salt, help_id, "textbuf"));
            let mut s = ui.ctx().data(|d| d.get_temp::<String>(buf_id)).unwrap_or_else(|| cur_str.clone());
            let mut committed: Option<ParamValue> = None;
            let multiline = cur_str.contains('\n');
            ui.horizontal(|ui| {
                let r = if multiline {
                    ui.add(egui::TextEdit::multiline(&mut s).code_editor().desired_rows(6).desired_width(if salt == "dlg" { 320.0 } else { 240.0 }))
                } else {
                    ui.add(egui::TextEdit::singleline(&mut s).desired_width(if pd.kind == ParamKind::Path { 180.0 } else { 220.0 }))
                };
                let changed = r.changed();
                let lost = r.lost_focus();
                attach(r, help_id, vars, level, focus);
                if changed {
                    ui.ctx().data_mut(|d| d.insert_temp(buf_id, s.clone()));
                }
                if lost {
                    ui.ctx().data_mut(|d| d.remove::<String>(buf_id));
                    if s != cur_str {
                        committed = Some(ParamValue::Str(s.clone()));
                    }
                }
                if pd.kind == ParamKind::Path && attach(ui.button("Browse…"), help_id, vars, level, focus).clicked() {
                    if let Some(p) = dialogs::pick_file(None) {
                        ui.ctx().data_mut(|d| d.remove::<String>(buf_id));
                        committed = Some(ParamValue::Str(p.display().to_string()));
                    }
                }
            });
            committed
        }
        ParamKind::Number | ParamKind::Choice => {
            let unit = if pd.unit().is_empty() { String::new() } else { format!(" {}", pd.unit()) };
            match current {
                ParamValue::Bool(b) => {
                    let mut v = *b;
                    let r = ui.checkbox(&mut v, "");
                    attach(r, help_id, vars, level, focus);
                    (v != *b).then_some(ParamValue::Bool(v))
                }
                ParamValue::Int(i) => {
                    let mut v = *i;
                    // twenty points of pulling for one step of a small number
                    let speed = (0.01 * v.abs() as f64).max(0.05);
                    let r = ui.add(
                        egui::DragValue::new(&mut v).range(pd.min.unwrap_or(0.0) as i64..=pd.max.unwrap_or(1e9) as i64).speed(speed).suffix(unit),
                    );
                    attach(r, help_id, vars, level, focus);
                    (v != *i).then_some(ParamValue::Int(v))
                }
                ParamValue::Str(_) => {
                    // a text default on a numeric kind: edit as text
                    let mut s = cur_str.clone();
                    let r = ui.add(egui::TextEdit::singleline(&mut s).desired_width(160.0));
                    let lost = r.lost_focus();
                    attach(r, help_id, vars, level, focus);
                    (lost && s != cur_str).then_some(ParamValue::Str(s))
                }
                _ => {
                    let f = current.as_f64().unwrap_or(0.0);
                    let mut v = f;
                    let speed = (f.abs() * 0.01).max(0.01);
                    let r = ui.add(
                        egui::DragValue::new(&mut v)
                            .range(pd.min.unwrap_or(f64::MIN)..=pd.max.unwrap_or(f64::MAX))
                            .speed(speed)
                            .max_decimals(4)
                            .suffix(unit),
                    );
                    attach(r, help_id, vars, level, focus);
                    ((v - f).abs() > 0.0).then_some(ParamValue::Float(v))
                }
            }
        }
    }
}

/// The filter design a step output carries: as its value (transfer function, signal zeros) or
/// beside its filtered signal (filter designer, filter blocks).
fn filter_of(out: &StepOutput) -> Option<&fiduwave_pipeline::FilterDesign> {
    out.value.as_filter().or_else(|| out.extra.as_ref().and_then(|v| v.as_filter()))
}

/// Figures assembled from the plot axes of every step, in pipeline order.
fn figures_of(pipeline: &Pipeline, result: &RunResult) -> Vec<Figure> {
    let mut all = Vec::new();
    for step in &pipeline.steps {
        if let Some(out) = result.outputs.get(&step.id) {
            all.extend(out.plots.iter().cloned());
        }
    }
    Figure::assemble(&all)
}

/// A floating editor window of the workspace.
fn editor_window(
    ctx: &egui::Context,
    title: &str,
    key: &'static str,
    open: &mut bool,
    rects: &HashMap<&'static str, Rect>,
    add: impl FnOnce(&mut egui::Ui),
) {
    if !*open {
        return;
    }
    egui::Window::new(title)
        .id(egui::Id::unique(("editor", key)))
        .open(open)
        .default_rect(rects[key])
        .resizable(true)
        .collapsible(true)
        .constrain(true)
        .vscroll(!matches!(
            key,
            "timeline"
                | "nodes"
                | "heatmap"
                | "spectrum"
                | "freqresp"
                | "polezero"
                | "poincare"
                | "curve"
                | "histogram"
                | "figures"
                | "console"
                | "editor"
                | "workspace"
                | "report"
        ))
        .show(ctx, add);
}

impl eframe::App for App {
    fn ui(&mut self, root: &mut egui::Ui, _frame: &mut eframe::Frame) {
        self.draw(root);
    }

    /// While a tutorial plays live, its events take the place of the user's.
    fn raw_input_hook(&mut self, ctx: &egui::Context, raw: &mut egui::RawInput) {
        self.live_tour_input(ctx, raw);
    }

    fn output_hook(&mut self, ctx: &egui::Context, output: &mut egui::FullOutput) {
        if self.tour.is_some() {
            self.scene.harvest(ctx, output);
        }
    }

    fn on_exit(&mut self, _gl: Option<&eframe::glow::Context>) {
        self.leave_live_tour();
        self.remember_at_exit();
    }
}

impl App {
    /// The whole interface; also used without a window by the tests and the recorder.
    pub(crate) fn draw(&mut self, root: &mut egui::Ui) {
        let ctx = root.ctx().clone();
        self.poll_jobs();
        self.poll_script();
        self.shortcuts(&ctx);
        self.run_live();
        if self.busy.is_some() || self.console.is_running() {
            ctx.request_repaint_after(std::time::Duration::from_millis(if self.live { 30 } else { 100 }));
        }
        // a recording, a pipeline or a script dropped on the window opens
        let dropped: Vec<PathBuf> = ctx.input(|i| i.raw.dropped_files.iter().map(|f| f.path().to_path_buf()).collect());
        for path in dropped {
            if path.extension().is_some_and(|e| e.eq_ignore_ascii_case("toml")) {
                self.open_pipeline(path);
            } else if path.extension().is_some_and(|e| e.eq_ignore_ascii_case("m")) {
                if self.open_script(path) {
                    self.select_tab(Tab::Script);
                    self.show_start = false;
                }
            } else {
                self.open_recording_path(&path);
            }
        }
        self.show_title(&ctx);
        self.remember(&ctx);
        let p = theme::palette(self.dark);
        let bar_frame = egui::Frame::new().fill(p.bg_panel).inner_margin(egui::Margin::symmetric(4, 3));
        egui::Panel::top("menu").frame(bar_frame).show_separator_line(false).show(root, |ui| self.menu_bar(ui));
        let tool_frame = egui::Frame::new().fill(p.bg_panel).inner_margin(egui::Margin::symmetric(4, 4)).stroke(egui::Stroke::NONE);
        egui::Panel::top("toolbar").frame(tool_frame).show_separator_line(true).show(root, |ui| self.toolbar(ui));
        let status_frame = egui::Frame::new().fill(p.bg_panel).inner_margin(egui::Margin::symmetric(6, 4));
        egui::Panel::bottom("status").frame(status_frame).show_separator_line(true).show(root, |ui| self.status_bar(ui));
        if self.show_start && self.recording.is_none() {
            egui::CentralPanel::default().frame(egui::Frame::new().fill(p.bg_app)).show(root, |ui| self.start_screen(ui));
            self.synth_window(&ctx);
            self.windows_on_top(&ctx);
            return;
        }
        let desk_colour = p.bg_app;
        if self.docked {
            if self.tree.is_none() || self.reset_layout {
                self.tree = Some(dock::preset(self.tab.label()).build("dock"));
                self.reset_layout = false;
            }
            for pane in std::mem::take(&mut self.pending_show) {
                self.open_pane(pane);
            }
            egui::CentralPanel::default().frame(egui::Frame::new().fill(desk_colour).inner_margin(4.0)).show(root, |ui| {
                if let Some(pane) = self.maximised {
                    ui.horizontal(|ui| {
                        let r = theme::tool_button(ui, Icon::Back, "Back to the workspace", true);
                        if attach_plain(r, "control.pane_maximise", self.help_level, &mut self.focus).clicked() {
                            self.maximised = None;
                        }
                        ui.label(theme::semibold(pane.icon().with(pane.title()), 14.0));
                    });
                    tour::mark(ui.ctx(), || format!("pane:{}", pane.key()), ui.available_rect_before_wrap());
                    self.draw_pane(ui, pane);
                    return;
                }
                let mut tree = self.tree.take().expect("tree built above");
                self.panes_drawn = Pane::ALL.into_iter().filter(|p| dock::has_pane(&tree, *p)).collect();
                let dark = self.dark;
                let level = self.help_level;
                let result_pane = self.result_pane;
                let (tab_focus, request);
                {
                    let mut draw = |ui: &mut egui::Ui, pane: Pane| self.draw_pane(ui, pane);
                    let tab_space = dock::tab_space(ui.ctx().content_rect().width());
                    let self_result = result_pane;
                    let mut behavior = dock::DockBehavior {
                        draw: &mut draw,
                        dark,
                        level,
                        focus: HelpFocus::default(),
                        request: None,
                        tab_space,
                        result: self_result,
                    };
                    tree.ui(&mut behavior, ui);
                    (tab_focus, request) = (behavior.focus, behavior.request);
                }
                self.tree = Some(tree);
                for pane in std::mem::take(&mut self.pending_show) {
                    self.raise_pane(pane);
                    ui.ctx().request_repaint();
                }
                if tab_focus.id.is_some() {
                    self.focus = tab_focus;
                }
                match request {
                    Some(dock::TabRequest::Close(p)) => self.close_pane(p),
                    Some(dock::TabRequest::Maximise(p)) => self.maximised = Some(p),
                    None => {}
                }
            });
        } else {
            let desk = egui::CentralPanel::default().frame(egui::Frame::new().fill(desk_colour)).show(root, |ui| ui.available_rect_before_wrap());
            let area = desk.inner;
            if self.reset_layout {
                ctx.memory_mut(|m| m.reset_areas());
                self.reset_layout = false;
            }
            let rects = App::default_rects(area);
            for pane in std::mem::take(&mut self.pending_show) {
                self.ws.set(pane, true);
            }
            let mut ws = self.ws.clone();
            for pane in Pane::ALL {
                let mut open = ws.is_open(pane);
                editor_window(&ctx, &pane.icon().with(pane.title()), pane.key(), &mut open, &rects, |ui| self.draw_pane(ui, pane));
                ws.set(pane, open);
            }
            self.ws = ws;
        }
        // F9 runs the editor script even when the editor pane is not on screen
        if ctx.input(|i| i.key_pressed(egui::Key::F9)) && !self.console.f9_handled && !self.console.is_running() {
            let code = self.console.editor.clone();
            self.open_pane(Pane::Console);
            self.run_script(code, console_ui::ScriptSource::Editor);
        }
        self.console.f9_handled = false;
        self.node_dialog_window(&ctx);
        self.synth_window(&ctx);
        self.batch_window(&ctx);
        self.windows_on_top(&ctx);
    }

    fn windows_on_top(&mut self, ctx: &egui::Context) {
        self.import_window(ctx);
        self.about_window(ctx);
        self.shortcuts_window(ctx);
        self.tutorials_window(ctx);
        self.notice_window(ctx);
        self.drop_overlay(ctx);
        self.tour_overlay(ctx);
    }
}

/// Startup options: `fiduwave-app [--open FILE] [--template ID] [--run] [--open-node ID] [--floating] [--tab NAME] [--show PANE,PANE] [--script FILE.m] [--run-script]`.
struct StartupArgs {
    open: Option<PathBuf>,
    template: Option<String>,
    run: bool,
    open_node: Option<String>,
    /// Start with floating windows instead of the docked workspace.
    floating: bool,
    /// Start on this workspace tab (Project, Import, Sync, Clean, Analyse, Trust, Report).
    tab: Option<String>,
    /// Windows to open or raise at start (pane keys such as heatmap, polezero, poincare).
    show: Vec<String>,
    /// A MATLAB-language script to load into the editor; `--run-script` also runs it.
    script: Option<PathBuf>,
    run_script: bool,
    /// Start with the light theme.
    light: bool,
}

fn parse_args() -> StartupArgs {
    let mut out = StartupArgs {
        open: None,
        template: None,
        run: false,
        open_node: None,
        floating: false,
        tab: None,
        show: Vec::new(),
        script: None,
        run_script: false,
        light: false,
    };
    let mut args = std::env::args().skip(1);
    while let Some(a) = args.next() {
        match a.as_str() {
            "--open" => out.open = args.next().map(PathBuf::from),
            "--template" => out.template = args.next(),
            "--run" => out.run = true,
            "--open-node" => out.open_node = args.next(),
            "--floating" => out.floating = true,
            "--tab" => out.tab = args.next(),
            "--show" => out.show.extend(args.next().unwrap_or_default().split(',').map(|k| k.trim().to_string()).filter(|k| !k.is_empty())),
            "--script" => out.script = args.next().map(PathBuf::from),
            "--run-script" => out.run_script = true,
            "--light" => out.light = true,
            other if !other.starts_with("--") && out.open.is_none() => out.open = Some(PathBuf::from(other)),
            _ => {}
        }
    }
    out
}

/// The fonts and colours of the program for another egui context (the recorder's captions).
pub fn prepare_fonts(ctx: &egui::Context) {
    theme::prepare(ctx);
}

/// Open the desktop window and run until it is closed.
pub fn run_desktop() -> eframe::Result {
    let startup = parse_args();
    let settings = session::Settings::load();
    let options = eframe::NativeOptions {
        viewport: egui::ViewportBuilder::default()
            .with_inner_size(settings.window)
            .with_min_inner_size([900.0, 600.0])
            .with_maximized(settings.maximised)
            .with_title("Fiduwave: signals you can trust"),
        ..Default::default()
    };
    eframe::run_native(
        "Fiduwave",
        options,
        Box::new(move |cc| {
            let mut app = App::new(cc);
            app.use_settings(&cc.egui_ctx, &settings);
            if startup.light {
                app.set_dark(&cc.egui_ctx, false);
            }
            if startup.floating {
                app.docked = false;
            }
            if let Some(t) = startup.tab.as_deref().and_then(|name| Tab::ALL.into_iter().find(|t| t.label().eq_ignore_ascii_case(name))) {
                app.select_tab(t);
            }
            if let Some(t) = &startup.template {
                if app.load_template(t).is_some() {
                    app.history.clear();
                }
            }
            if let Some(path) = &startup.open {
                app.open_recording_path(path);
            }
            if startup.template.is_some() || !startup.show.is_empty() || startup.tab.is_some() {
                app.show_start = false;
            }
            if startup.run && app.recording.is_some() {
                app.start_run();
            }
            if let Some(n) = &startup.open_node {
                app.selected = Some(n.clone());
                app.node_dialog = Some(n.clone());
            }
            app.pending_show = startup.show.iter().filter_map(|k| Pane::ALL.into_iter().find(|p| p.key() == k)).collect();
            if let Some(path) = &startup.script {
                if app.open_script(path.clone()) {
                    app.show_start = false;
                    if startup.run_script {
                        app.run_script(app.console.editor.clone(), console_ui::ScriptSource::Editor);
                    }
                }
            }
            Ok(Box::new(app))
        }),
    )
}
