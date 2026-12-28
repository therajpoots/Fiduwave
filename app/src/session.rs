//! What the program remembers from one start to the next, in three small text files in the user's own
//! data folder: the look, the recent recordings and the work that was open. Nothing leaves the
//! computer. Tutorials and tests neither read nor write these files.

use crate::import_ui::Choices;
use crate::{App, Tab};
use fiduwave_help::HelpLevel;
use fiduwave_pipeline::Pipeline;
use serde::{Deserialize, Serialize};
use std::path::{Path, PathBuf};

/// Seconds between a change and its copy on the disk.
const SOON: f64 = 2.0;

/// The folder of these files.
fn folder() -> Option<PathBuf> {
    let var = |name: &str| std::env::var_os(name).filter(|v| !v.is_empty()).map(PathBuf::from);
    if cfg!(windows) {
        var("LOCALAPPDATA").map(|p| p.join("Fiduwave"))
    } else if cfg!(target_os = "macos") {
        var("HOME").map(|p| p.join("Library").join("Application Support").join("Fiduwave"))
    } else {
        var("XDG_DATA_HOME").or_else(|| var("HOME").map(|p| p.join(".local").join("share"))).map(|p| p.join("fiduwave"))
    }
}

/// Write a file in one go: a computer that stops halfway leaves the old one whole.
fn store(folder: &Path, name: &str, text: &str) {
    let part = folder.join(format!("{name}.part"));
    let written = std::fs::create_dir_all(folder).and_then(|_| std::fs::write(&part, text));
    if written.is_ok() {
        let _ = std::fs::rename(&part, folder.join(name));
    }
}

fn read<T: for<'a> Deserialize<'a>>(folder: &Path, name: &str) -> Option<T> {
    toml::from_str(&std::fs::read_to_string(folder.join(name)).ok()?).ok()
}

/// The look and the habits of the user.
#[derive(Clone, PartialEq, Debug, Serialize, Deserialize)]
#[serde(default)]
pub struct Settings {
    pub dark: bool,
    pub help: String,
    pub guided: bool,
    pub docked: bool,
    pub live: bool,
    /// The sampling rate that was last typed in the import window.
    pub rate: f64,
    /// 1 is the normal size of the text and of everything around it.
    pub text_size: f32,
    /// How fast tutorials play; 1 is the normal speed.
    pub tutorial_speed: f64,
    pub maximised: bool,
    pub window: [f32; 2],
}

impl Default for Settings {
    fn default() -> Self {
        Settings {
            dark: true,
            help: HelpLevel::Researcher.label().into(),
            guided: true,
            docked: true,
            live: false,
            rate: 250.0,
            text_size: 1.0,
            tutorial_speed: 1.0,
            maximised: true,
            window: [1280.0, 800.0],
        }
    }
}

impl Settings {
    pub fn load() -> Settings {
        let mut s: Settings = folder().and_then(|f| read(&f, "settings.toml")).unwrap_or_default();
        s.text_size = s.text_size.clamp(0.6, 2.5);
        s.rate = if s.rate > 0.0 && s.rate < 1e7 { s.rate } else { 250.0 };
        if !fiduwave_tour::SPEEDS.contains(&s.tutorial_speed) {
            s.tutorial_speed = 1.0;
        }
        s.window = [s.window[0].clamp(900.0, 8000.0), s.window[1].clamp(600.0, 8000.0)];
        s
    }
}

/// A recording that the program made itself.
#[derive(Clone, PartialEq, Debug, Serialize, Deserialize)]
pub struct TestSignal {
    pub kind: String,
    pub duration_s: Option<f64>,
    pub hr_bpm: f64,
    pub noise: f64,
    pub ectopic: f64,
    pub mains_hz: Option<f64>,
}

/// Where the recording on the screen comes from.
#[derive(Clone, PartialEq, Debug)]
pub enum Origin {
    /// A file, and what the user has said about it.
    File(PathBuf, Choices),
    Made(TestSignal),
}

/// The work that was open, to go on with at the next start.
#[derive(Clone, PartialEq, Debug, Default, Serialize, Deserialize)]
#[serde(default)]
pub struct Session {
    pub recording: Option<PathBuf>,
    pub channel: usize,
    pub workspace: String,
    /// The pipeline as a pipeline file, with every change since it was saved.
    pub pipeline: String,
    pub pipeline_file: Option<PathBuf>,
    pub script: Option<String>,
    pub script_file: Option<PathBuf>,
    pub test_signal: Option<TestSignal>,
    pub import: Option<Choices>,
}

impl Session {
    pub fn load() -> Option<Session> {
        let s: Session = read(&folder()?, "session.toml")?;
        // a recording that has moved cannot be opened again
        let there = s.recording.as_ref().map_or(s.test_signal.is_some(), |p| p.exists());
        (there && Pipeline::from_toml(&s.pipeline).is_ok()).then_some(s)
    }

    /// "100.hea with the pipeline 'Short-term HRV'"
    pub fn describe(&self) -> String {
        let recording = match (&self.recording, &self.test_signal) {
            (Some(path), _) => path.file_name().map(|n| n.to_string_lossy().to_string()).unwrap_or_default(),
            (None, Some(t)) => {
                format!("Test signal: {}", fiduwave_biosignal::demo::KINDS.iter().find(|k| k.0 == t.kind).map_or(t.kind.as_str(), |k| k.1))
            }
            (None, None) => String::new(),
        };
        match Pipeline::from_toml(&self.pipeline) {
            Ok(p) if !p.pipeline.name.is_empty() => format!("{recording} with the pipeline '{}'", p.pipeline.name),
            _ => recording,
        }
    }
}

pub fn load_recent() -> Vec<PathBuf> {
    let list = folder().and_then(|f| std::fs::read_to_string(f.join("recent.txt")).ok()).unwrap_or_default();
    list.lines().filter(|l| !l.trim().is_empty()).map(PathBuf::from).filter(|p| p.exists()).take(8).collect()
}

/// What was stored last, and when the next look is due.
#[derive(Default)]
pub struct Memory {
    settings: Option<Settings>,
    /// As they are now, stored or not.
    latest: Option<Settings>,
    session: Option<Session>,
    /// What tells cheaply that the work has changed.
    seen: (u64, usize, usize, bool),
    due: Option<f64>,
}

impl App {
    pub(crate) fn remember_recent(&mut self, path: &Path) {
        // a full path still works when the program is started from another folder
        let full = std::path::absolute(path).unwrap_or_else(|_| path.to_path_buf());
        self.recent.retain(|p| *p != full);
        self.recent.insert(0, full);
        self.recent.truncate(8);
        self.store_recent();
    }

    pub(crate) fn store_recent(&self) {
        if let Some(f) = folder().filter(|_| self.keep_recent) {
            store(&f, "recent.txt", &self.recent.iter().map(|p| p.display().to_string()).collect::<Vec<_>>().join("\n"));
        }
    }

    pub(crate) fn use_settings(&mut self, ctx: &egui::Context, s: &Settings) {
        self.set_dark(ctx, s.dark);
        self.help_level = HelpLevel::all().into_iter().find(|l| l.label() == s.help).unwrap_or(HelpLevel::Researcher);
        self.guided = s.guided;
        self.docked = s.docked;
        self.live = s.live;
        self.last_rate = s.rate;
        self.tutorials.speed = s.tutorial_speed;
        ctx.set_zoom_factor(s.text_size);
        self.memory.settings = Some(s.clone());
    }

    fn settings(&self, ctx: &egui::Context) -> Settings {
        let before = self.memory.settings.clone().unwrap_or_default();
        let (maximised, size) = ctx.input(|i| (i.viewport().maximized.unwrap_or(before.maximised), i.viewport().inner_rect.map(|r| r.size())));
        let zoom = ctx.zoom_factor();
        // the size of a maximised window says nothing about the size the user gave it
        let window =
            size.filter(|s| !maximised && s.x >= 300.0 && s.y >= 200.0).map_or(before.window, |s| [(s.x * zoom).round(), (s.y * zoom).round()]);
        Settings {
            dark: self.dark,
            help: self.help_level.label().into(),
            guided: self.guided,
            docked: self.docked,
            live: self.live,
            rate: self.last_rate,
            text_size: zoom,
            tutorial_speed: self.tutorials.speed,
            maximised,
            window,
        }
    }

    /// The open work; nothing without a recording.
    pub(crate) fn session(&self) -> Option<Session> {
        self.recording.as_ref()?;
        let (recording, import, test_signal) = match self.origin.clone()? {
            Origin::File(path, choices) => (Some(path), (choices != Choices::default()).then_some(choices), None),
            Origin::Made(t) => (None, None, Some(t)),
        };
        let written = self.console.editor_dirty || self.console.editor_path.is_some();
        Some(Session {
            recording,
            channel: self.channel,
            workspace: self.tab.label().into(),
            pipeline: self.pipeline.to_toml(),
            pipeline_file: self.pipeline_file.clone(),
            script: written.then(|| self.console.editor.clone()),
            script_file: self.console.editor_path.clone(),
            test_signal,
            import,
        })
    }

    /// Keep the files up to date: a moment after a change, so that typing and dragging stay quick.
    pub(crate) fn remember(&mut self, ctx: &egui::Context) {
        if !self.keep_recent {
            return;
        }
        let now = ctx.input(|i| i.time);
        let seen = (self.changes, self.channel, self.console.editor.len(), self.console.editor_dirty);
        let settings = self.settings(ctx);
        self.memory.latest = Some(settings.clone());
        if self.memory.due.is_none() && (seen != self.memory.seen || self.memory.settings.as_ref() != Some(&settings)) {
            self.memory.due = Some(now + SOON);
            ctx.request_repaint_after(std::time::Duration::from_secs_f64(SOON + 0.05));
        }
        if self.memory.due.is_some_and(|due| now >= due) {
            self.memory.seen = seen;
            self.memory.due = None;
            self.store_all(settings);
        }
    }

    fn store_all(&mut self, settings: Settings) {
        let Some(folder) = folder().filter(|_| self.keep_recent) else { return };
        if self.memory.settings.as_ref() != Some(&settings) {
            store(&folder, "settings.toml", &toml::to_string(&settings).unwrap_or_default());
            self.memory.settings = Some(settings);
        }
        let session = self.session();
        if session.is_some() && session != self.memory.session {
            store(&folder, "session.toml", &toml::to_string(session.as_ref().unwrap()).unwrap_or_default());
            self.memory.session = session;
        }
    }

    /// The program closes.
    pub(crate) fn remember_at_exit(&mut self) {
        if let Some(settings) = self.memory.latest.take() {
            self.store_all(settings);
        }
    }

    /// Go on with the work of the last time.
    pub(crate) fn resume(&mut self, s: Session) {
        match (&s.recording, &s.test_signal) {
            (Some(path), _) => self.open_as_before(path, s.import.clone().unwrap_or_default()),
            (None, Some(t)) => self.make_again(t),
            (None, None) => {}
        }
        let Some(rec) = &self.recording else { return };
        self.channel = s.channel.min(rec.channels.len().saturating_sub(1));
        match Pipeline::from_toml(&s.pipeline) {
            Ok(p) => {
                self.set_pipeline(p, s.pipeline_file.clone());
                // the file may differ from what was on the screen
                if let Some(saved) = s.pipeline_file.as_ref().and_then(|f| Pipeline::load(f).ok()) {
                    self.saved_pipeline = saved;
                }
                self.history.clear();
            }
            Err(e) => self.problem(e),
        }
        if let Some(script) = s.script {
            self.console.editor = script;
            self.console.editor_dirty = match &s.script_file {
                Some(f) => std::fs::read_to_string(f).map_or(true, |text| text != self.console.editor),
                None => true,
            };
            self.console.editor_path = s.script_file;
        }
        if let Some(t) = Tab::ALL.into_iter().find(|t| t.label() == s.workspace) {
            self.select_tab(t);
        }
        self.start_run();
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn settings_and_session_survive_the_disk() {
        let dir = std::env::temp_dir().join(format!("fiduwave-session-{}", std::process::id()));
        let settings = Settings { dark: false, text_size: 1.2, help: "Student".into(), ..Default::default() };
        store(&dir, "settings.toml", &toml::to_string(&settings).unwrap());
        assert_eq!(read::<Settings>(&dir, "settings.toml"), Some(settings));
        // a file from another version: what is missing gets its usual value
        store(&dir, "settings.toml", "dark = false\nnew_thing = 3\n");
        assert_eq!(read::<Settings>(&dir, "settings.toml"), Some(Settings { dark: false, ..Default::default() }));
        let session = Session {
            channel: 1,
            workspace: "Trust".into(),
            pipeline: fiduwave_pipeline::templates::load("hrv_short_term").unwrap().to_toml(),
            script: Some("x = [1 2 3];\nplot(x)\n".into()),
            test_signal: Some(TestSignal { kind: "ecg".into(), duration_s: None, hr_bpm: 70.0, noise: 0.02, ectopic: 0.0, mains_hz: Some(50.0) }),
            ..Default::default()
        };
        store(&dir, "session.toml", &toml::to_string(&session).unwrap());
        assert_eq!(read::<Session>(&dir, "session.toml"), Some(session.clone()));
        assert!(session.describe().starts_with("Test signal: ECG with the pipeline '"), "{}", session.describe());
        std::fs::remove_dir_all(&dir).unwrap();
    }
}
