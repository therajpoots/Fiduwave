//! The import window. It opens by itself when a file does not say how fast it was sampled, and on
//! request for every other file: the program shows what it has understood, and the user corrects it.

use crate::help_ui::attach_plain;
use crate::session::Origin;
use crate::theme::{self, Icon};
use crate::{App, dialogs};
use egui::RichText;
use egui_plot::{Line, Plot, PlotPoints};
use fiduwave_help::{count, fmt_duration, fmt_num};
use fiduwave_io::raw::{RawLayout, TYPES};
use fiduwave_io::table::Table;
use fiduwave_io::{Format, ImportOptions, IoError, csv_text, format_of, guess, import, xlsx};
use fiduwave_signal_model::{Channel, Recording, SignalType, Unit};
use serde::{Deserialize, Serialize};
use std::path::{Path, PathBuf};

/// What the user has said about a file that does not say it itself.
#[derive(Clone, PartialEq, Debug, Default, Serialize, Deserialize)]
#[serde(default)]
pub struct Choices {
    pub fs: Option<f64>,
    /// An empty name: no column is the time.
    pub time_column: Option<String>,
    /// The numbers are the times from one heartbeat to the next.
    pub intervals: Option<bool>,
    pub sheet: Option<String>,
    pub raw: Option<RawLayout>,
    pub channels: Vec<Picked>,
}

/// One channel of the file, as the user wants it.
#[derive(Clone, PartialEq, Debug, Serialize, Deserialize)]
pub struct Picked {
    /// The name in the file.
    pub source: String,
    pub take: bool,
    pub name: String,
    pub kind: SignalType,
    pub unit: Unit,
}

impl Choices {
    pub fn options(&self) -> ImportOptions {
        ImportOptions {
            fs: self.fs,
            time_column: self.time_column.clone(),
            intervals: self.intervals,
            sheet: self.sheet.clone(),
            raw: self.raw.clone(),
            ..Default::default()
        }
    }

    /// Read a file as the user has said.
    pub fn import(&self, path: &Path) -> Result<Recording, IoError> {
        let mut rec = import(path, &self.options())?;
        self.name_channels(&mut rec);
        if let Some(fs) = self.fs {
            rec.metadata.context.insert(
                "timestamps".into(),
                format!("{} Hz as given in the import settings. The file holds no times to compare it with.", fmt_num(fs)),
            );
        }
        Ok(rec)
    }

    fn name_channels(&self, rec: &mut Recording) {
        rec.channels.retain_mut(|c| {
            let Some(p) = self.channels.iter().find(|p| p.source == c.name) else { return true };
            c.name = p.name.trim().to_string();
            (c.signal_type, c.unit) = (p.kind, p.unit);
            p.take
        });
    }
}

/// A row of the channel list: the choice, why the type was guessed, and whether the user has set it.
struct Row {
    picked: Picked,
    why: String,
    set: bool,
}

pub(crate) struct ImportWindow {
    path: PathBuf,
    /// The second device of the Sync pane instead of the recording.
    for_sync: bool,
    /// Why the window opened by itself.
    why: Option<String>,
    choices: Choices,
    /// The rate in the field, used when the file states none.
    rate: f64,
    rate_known: bool,
    table: Option<Table>,
    sheets: Vec<String>,
    raw: bool,
    rows: Vec<Row>,
    /// Beats per minute that the first heart signal would have at this rate.
    pulse: Option<f64>,
    rec: Result<Recording, String>,
}

impl ImportWindow {
    fn new(path: PathBuf, why: Option<String>, choices: Choices, last_rate: f64, for_sync: bool) -> ImportWindow {
        let format = format_of(&path);
        let mut w = ImportWindow {
            for_sync,
            why,
            rate: choices.fs.unwrap_or(last_rate),
            rate_known: false,
            table: None,
            sheets: if matches!(format, Ok(Format::Xlsx)) { xlsx::sheets(&path).unwrap_or_default() } else { Vec::new() },
            raw: matches!(format, Ok(Format::Raw)),
            rows: Vec::new(),
            pulse: None,
            rec: Err(String::new()),
            choices,
            path,
        };
        if w.raw && w.choices.raw.is_none() {
            w.choices.raw = Some(RawLayout::default());
        }
        w.read_table(format.ok());
        w.read();
        w
    }

    fn read_table(&mut self, format: Option<Format>) {
        self.table = match format {
            Some(Format::Csv) => csv_text::read_text(&self.path).and_then(|t| csv_text::parse_table(&t)).ok(),
            Some(Format::Xlsx) => xlsx::read_table(&self.path, self.choices.sheet.as_deref()).ok().map(|(_, t)| t),
            _ => None,
        };
    }

    /// Read the file with the present settings and fill the list of its channels.
    fn read(&mut self) {
        let mut options = self.choices.options();
        options.fs = None;
        if let Some(raw) = &mut options.raw {
            raw.fs = self.rate;
        }
        let mut result = import(&self.path, &options);
        self.rate_known = result.is_ok() && !self.raw;
        if matches!(result, Err(IoError::Incomplete(_))) {
            options.fs = Some(self.rate);
            result = import(&self.path, &options);
        }
        self.rec = result.map_err(|e| e.to_string());
        let Ok(rec) = &self.rec else { return };
        let before = std::mem::take(&mut self.rows);
        self.rows = rec
            .channels
            .iter()
            .map(|c| {
                if let Some(row) = before.iter().find(|r| r.picked.source == c.name) {
                    return Row { picked: row.picked.clone(), why: row.why.clone(), set: row.set };
                }
                let known = self.choices.channels.iter().find(|p| p.source == c.name).cloned();
                let set = known.is_some();
                Row {
                    picked: known.unwrap_or_else(|| Picked {
                        source: c.name.clone(),
                        take: true,
                        name: c.name.clone(),
                        kind: c.signal_type,
                        unit: c.unit,
                    }),
                    why: String::new(),
                    set,
                }
            })
            .collect();
        self.guess();
    }

    /// The types that nobody has set, from names and data. They depend on the rate.
    fn guess(&mut self) {
        let Ok(rec) = &self.rec else { return };
        for (row, c) in self.rows.iter_mut().zip(&rec.channels).filter(|(row, _)| !row.set) {
            let g = guess::guess_channel_type(c);
            if c.signal_type == SignalType::Unknown {
                // the user sees the guess here with its reason, so a weaker one is welcome too
                row.picked.kind = if g.confidence >= 0.4 { g.value } else { SignalType::Unknown };
            }
            row.why = g.reason;
        }
        self.pulse = self.rows.iter().zip(&rec.channels).filter(|(row, _)| row.picked.take).find_map(|(row, c)| pulse(row.picked.kind, c));
    }

    fn set_rate(&mut self, rate: f64) {
        self.rate = rate;
        if let Ok(rec) = &mut self.rec {
            for c in &mut rec.channels {
                c.fs = rate;
            }
        }
        self.guess();
    }

    /// What has to be put right before the file can be opened.
    fn trouble(&self) -> Option<String> {
        if let Err(e) = &self.rec {
            return Some(e.clone());
        }
        let taken: Vec<&str> = self.rows.iter().filter(|r| r.picked.take).map(|r| r.picked.name.trim()).collect();
        if taken.is_empty() {
            return Some("Choose at least one channel.".into());
        }
        if taken.iter().any(|n| n.is_empty()) {
            return Some("Every channel needs a name.".into());
        }
        taken.iter().enumerate().find(|(i, n)| taken[..*i].contains(n)).map(|(_, n)| format!("Two channels have the name '{n}'."))
    }

    fn finish(&self) -> Choices {
        let mut c = self.choices.clone();
        c.fs = (!self.rate_known).then_some(self.rate);
        if let Some(raw) = &mut c.raw {
            raw.fs = self.rate;
        }
        c.channels = self.rows.iter().map(|r| r.picked.clone()).collect();
        c
    }
}

/// Beats per minute in the first half minute of an ECG or a pulse wave.
fn pulse(kind: SignalType, c: &Channel) -> Option<f64> {
    use fiduwave_biosignal::{ecg, ppg};
    let x = &c.data[..c.data.len().min((30.0 * c.fs) as usize)];
    if x.len() < 64 || x.iter().any(|v| !v.is_finite()) {
        return None;
    }
    let beats = match kind {
        SignalType::Ecg => ecg::pan_tompkins(x, c.fs, &ecg::PanTompkinsParams::default()).ok()?.peaks,
        SignalType::Ppg => ppg::detect_pulses(x, c.fs, &ppg::PpgParams::default()).ok()?,
        _ => return None,
    };
    let (first, last) = (*beats.first()?, *beats.last()?);
    (beats.len() > 4).then(|| 60.0 * c.fs * (beats.len() - 1) as f64 / (last - first) as f64)
}

impl App {
    /// The open recording came from this file with these settings.
    fn imported(&self) -> Option<(PathBuf, Choices)> {
        match &self.origin {
            Some(Origin::File(path, choices)) => Some((path.clone(), choices.clone())),
            _ => None,
        }
    }

    /// Open a file, or ask what it does not say.
    pub(crate) fn open_recording_path(&mut self, path: &Path) {
        match import(path, &ImportOptions::default()) {
            Ok(rec) => self.take_recording(path, rec, Choices::default()),
            Err(IoError::Incomplete(why)) => {
                self.import = Some(Box::new(ImportWindow::new(path.to_path_buf(), Some(why), Choices::default(), self.last_rate, false)))
            }
            Err(e) => self.problem(format!("{} was not opened. {e}", path.file_name().map(|n| n.to_string_lossy()).unwrap_or_default())),
        }
    }

    /// The same with the settings of an earlier time.
    pub(crate) fn open_as_before(&mut self, path: &Path, choices: Choices) {
        match choices.import(path) {
            Ok(rec) => self.take_recording(path, rec, choices),
            Err(e) => self.problem(format!("{} was not opened. {e}", path.display())),
        }
    }

    fn take_recording(&mut self, path: &Path, rec: Recording, choices: Choices) {
        let name = path.file_name().map(|n| n.to_string_lossy().to_string()).unwrap_or_default();
        let full = std::path::absolute(path).unwrap_or_else(|_| path.to_path_buf());
        self.set_recording(rec, &name, Origin::File(full, choices));
        self.suit_pipeline(true);
        self.remember_recent(path);
    }

    /// Choose a file and look at its settings before it is opened.
    pub(crate) fn import_with_settings(&mut self) {
        if let Some(path) = dialogs::pick_file(None) {
            self.import = Some(Box::new(ImportWindow::new(path, None, Choices::default(), self.last_rate, false)));
        }
    }

    /// The settings of the recording that is open.
    pub(crate) fn import_again(&mut self) {
        if let Some((path, choices)) = self.imported() {
            self.import = Some(Box::new(ImportWindow::new(path, None, choices, self.last_rate, false)));
        }
    }

    pub(crate) fn ask_about_second_device(&mut self, path: PathBuf, why: String) {
        self.import = Some(Box::new(ImportWindow::new(path, Some(why), Choices::default(), self.last_rate, true)));
    }

    /// How the files of a batch run are read: as the open recording, when it came from a file.
    pub(crate) fn choices_for_batch(&self) -> Choices {
        self.imported().map(|(_, c)| c).unwrap_or_default()
    }

    pub(crate) fn import_window(&mut self, ctx: &egui::Context) {
        let Some(mut w) = self.import.take() else { return };
        let p = theme::palette(self.dark);
        let dark = self.dark;
        let level = self.help_level;
        let focus = &mut self.focus;
        let screen = ctx.content_rect();
        let width = 800.0f32.min(screen.width() - 60.0);
        let mut open = true;
        let mut accept = false;
        let mut cancel = false;
        let mut read_again = false;
        let mut new_table = false;
        let name = w.path.file_name().map(|n| n.to_string_lossy().to_string()).unwrap_or_default();
        egui::Window::new("Import settings")
            .open(&mut open)
            .collapsible(false)
            .resizable(false)
            .default_pos(egui::pos2(screen.center().x - width / 2.0, (screen.center().y - 330.0).max(30.0)))
            .show(ctx, |ui| {
                crate::tour::mark(ui.ctx(), || "import".into(), ui.clip_rect());
                ui.set_width(width);
                ui.horizontal(|ui| {
                    ui.label(RichText::new(Icon::Document.text()).size(18.0).color(p.accent));
                    ui.label(theme::semibold(&name, 16.0));
                });
                if let Some(why) = &w.why {
                    ui.add(
                        egui::Label::new(RichText::new(format!("{why} Say it here; everything else is only a suggestion.")).color(p.warning)).wrap(),
                    );
                }
                egui::ScrollArea::vertical().id_salt("import-body").max_height((screen.height() - 190.0).max(260.0)).show(ui, |ui| {
                    theme::section(ui, "Time", dark);
                    egui::Grid::new("import-time").num_columns(2).spacing([16.0, 8.0]).show(ui, |ui| {
                        if w.sheets.len() > 1 {
                            ui.label("Sheet");
                            let now = w.choices.sheet.clone().unwrap_or_else(|| w.sheets[0].clone());
                            let mut chosen = now.clone();
                            let r = egui::ComboBox::from_id_salt("import-sheet").selected_text(&now).width(220.0).show_ui(ui, |ui| {
                                for s in &w.sheets {
                                    ui.selectable_value(&mut chosen, s.clone(), s);
                                }
                            });
                            attach_plain(r.response, "control.import_sheet", level, focus);
                            if chosen != now {
                                w.choices.sheet = Some(chosen);
                                (new_table, read_again) = (true, true);
                            }
                            ui.end_row();
                        }
                        if let Some(table) = &w.table {
                            ui.label("Time column");
                            const NONE: &str = "none, one fixed rate";
                            let found = table.time_column(None).map(|i| table.headers[i].clone()).unwrap_or_default();
                            let now = w.choices.time_column.clone().unwrap_or(found);
                            let mut chosen = now.clone();
                            let r = egui::ComboBox::from_id_salt("import-column")
                                .selected_text(if now.is_empty() { NONE } else { &now })
                                .width(220.0)
                                .height(300.0)
                                .show_ui(ui, |ui| {
                                    ui.selectable_value(&mut chosen, String::new(), NONE);
                                    for h in &table.headers {
                                        ui.selectable_value(&mut chosen, h.clone(), h);
                                    }
                                });
                            crate::tour::mark(ui.ctx(), || "import-column".into(), r.response.rect);
                            attach_plain(r.response, "control.import_time", level, focus);
                            if chosen != now {
                                w.choices.time_column = Some(chosen);
                                read_again = true;
                            }
                            ui.end_row();
                        }
                        // chest straps and watches write nothing but the time from beat to beat
                        let beats = w.rec.as_ref().is_ok_and(|r| r.channels.iter().any(Channel::is_intervals));
                        let can_be = w.table.as_ref().is_some_and(|t| (0..t.headers.len()).any(|i| t.as_intervals(i).is_some()));
                        if beats || can_be {
                            ui.label("Heartbeats");
                            let mut now = beats;
                            let r = ui.checkbox(&mut now, "each number is the time from one heartbeat to the next");
                            crate::tour::mark(ui.ctx(), || "import-intervals".into(), r.rect);
                            if attach_plain(r, "control.import_intervals", level, focus).changed() {
                                w.choices.intervals = Some(now);
                                w.rows.clear();
                                read_again = true;
                            }
                            ui.end_row();
                        }
                        ui.label("Sampling rate");
                        ui.horizontal(|ui| {
                            if beats {
                                attach_plain(ui.label("none: one value for every heartbeat"), "control.import_rate", level, focus);
                            } else if w.rate_known {
                                let fs = w.rec.as_ref().ok().and_then(|r| r.channels.first()).map_or(0.0, |c| c.fs);
                                let r = ui.label(format!("{} Hz, as the file says", fmt_num(fs)));
                                attach_plain(r, "control.import_rate", level, focus);
                            } else {
                                let mut rate = w.rate;
                                let speed = (0.01 * rate).max(0.01);
                                let r = ui.add(egui::DragValue::new(&mut rate).range(0.001..=1.0e7).speed(speed).max_decimals(4).suffix(" Hz"));
                                crate::tour::mark(ui.ctx(), || "import-rate".into(), r.rect);
                                attach_plain(r, "control.import_rate", level, focus);
                                ui.add_space(8.0);
                                for usual in [100.0, 128.0, 250.0, 500.0, 1000.0, 2000.0] {
                                    let r = ui.add(egui::Button::new(RichText::new(fmt_num(usual)).size(12.5)).frame_when_inactive(false));
                                    if attach_plain(r, "control.import_rate", level, focus).clicked() {
                                        rate = usual;
                                    }
                                }
                                if rate != w.rate {
                                    w.set_rate(rate);
                                }
                            }
                        });
                        ui.end_row();
                        ui.label("");
                        ui.vertical(|ui| {
                            let say =
                                |ui: &mut egui::Ui, text: String, color| ui.add(egui::Label::new(RichText::new(text).size(12.5).color(color)).wrap());
                            match &w.rec {
                                Ok(rec) => say(ui, format!("The recording is then {} long.", fmt_duration(rec.duration_s())), p.text_weak),
                                Err(e) => say(ui, e.clone(), p.danger),
                            };
                            // the heart tells whether the rate can be right
                            if let Some(bpm) = w.pulse {
                                let usual = (40.0..=110.0).contains(&bpm);
                                let doubt = if usual { "." } else { ", which is unusual at rest. Is the rate right?" };
                                let r = say(
                                    ui,
                                    format!("The heart beats {bpm:.0} times a minute then{doubt}"),
                                    if usual { p.success } else { p.warning },
                                );
                                crate::tour::mark(ui.ctx(), || "import-pulse".into(), r.rect);
                                attach_plain(r, "control.import_rate", level, focus);
                            }
                        });
                        ui.end_row();
                    });
                    if let Some(raw) = w.choices.raw.as_mut().filter(|_| w.raw) {
                        theme::section(ui, "The bytes of the file", dark);
                        let before = raw.clone();
                        egui::Grid::new("import-raw").num_columns(4).spacing([16.0, 8.0]).show(ui, |ui| {
                            ui.label("Numbers");
                            let shown = TYPES.iter().find(|t| t.0 == raw.dtype).map_or(raw.dtype.as_str(), |t| t.1);
                            let r = egui::ComboBox::from_id_salt("import-dtype").selected_text(shown).width(190.0).show_ui(ui, |ui| {
                                for (id, title) in TYPES {
                                    ui.selectable_value(&mut raw.dtype, id.to_string(), title);
                                }
                            });
                            attach_plain(r.response, "control.import_raw", level, focus);
                            ui.label("Channels");
                            attach_plain(
                                ui.add(egui::DragValue::new(&mut raw.n_channels).range(1..=1024).speed(0.05)),
                                "control.import_raw",
                                level,
                                focus,
                            );
                            ui.end_row();
                            ui.label("Byte order");
                            let r = egui::ComboBox::from_id_salt("import-order")
                                .selected_text(if raw.little_endian { "low byte first (usual)" } else { "high byte first" })
                                .width(190.0)
                                .show_ui(ui, |ui| {
                                    ui.selectable_value(&mut raw.little_endian, true, "low byte first (usual)");
                                    ui.selectable_value(&mut raw.little_endian, false, "high byte first");
                                });
                            attach_plain(r.response, "control.import_raw", level, focus);
                            ui.label("Bytes to skip at the start");
                            attach_plain(
                                ui.add(egui::DragValue::new(&mut raw.header_bytes).range(0..=100_000_000).speed(1.0)),
                                "control.import_raw",
                                level,
                                focus,
                            );
                            ui.end_row();
                            ui.label("Order of the samples");
                            let r = egui::ComboBox::from_id_salt("import-interleaved")
                                .selected_text(if raw.interleaved { "all channels, then the next sample" } else { "one channel after the other" })
                                .width(250.0)
                                .show_ui(ui, |ui| {
                                    ui.selectable_value(&mut raw.interleaved, true, "all channels, then the next sample");
                                    ui.selectable_value(&mut raw.interleaved, false, "one channel after the other");
                                });
                            attach_plain(r.response, "control.import_raw", level, focus);
                            ui.label("Value of one step");
                            attach_plain(
                                ui.add(egui::DragValue::new(&mut raw.scale).speed(0.001).max_decimals(8)),
                                "control.import_raw",
                                level,
                                focus,
                            );
                            ui.end_row();
                        });
                        read_again |= *raw != before;
                    }
                    if let Some(table) = &w.table {
                        theme::section(ui, "First rows of the file", dark);
                        let time = match &w.choices.time_column {
                            Some(name) => table.time_column(Some(name)),
                            None => table.time_column(None),
                        };
                        first_rows(ui, table, time, &p);
                    }
                    if !w.rows.is_empty() {
                        theme::section(ui, &count(w.rows.len(), "channel"), dark);
                        channel_rows(ui, &mut w, &p, level, focus);
                    }
                    if let Some(c) = w.rec.as_ref().ok().and_then(|rec| rec.channels.iter().zip(&w.rows).find(|(_, r)| r.picked.take)).map(|(c, _)| c)
                    {
                        let seconds = 10.0f64.max(200.0 / c.fs).min(c.duration_s());
                        let points: Vec<[f64; 2]> =
                            c.data.iter().take(((seconds * c.fs) as usize).min(200_000)).enumerate().map(|(i, v)| [i as f64 / c.fs, *v]).collect();
                        ui.add_space(6.0);
                        crate::plots::nice(Plot::new("import-preview"))
                            .height(100.0)
                            .x_axis_label("time (s)")
                            .allow_scroll(false)
                            .allow_drag(false)
                            .allow_zoom(false)
                            .show(ui, |plot| {
                                for part in crate::plots::parts(&points) {
                                    plot.line(Line::new(c.name.clone(), PlotPoints::from(part.to_vec())).color(p.accent).width(1.2));
                                }
                            });
                    }
                });
                ui.separator();
                let trouble = w.trouble();
                ui.horizontal(|ui| {
                    let r = theme::primary_button(
                        ui,
                        Icon::Open,
                        if w.for_sync { "Use this recording" } else { "Open the recording" },
                        trouble.is_none(),
                        dark,
                    );
                    accept = attach_plain(r, "control.import_open", level, focus).clicked();
                    cancel = attach_plain(ui.button("Cancel"), "control.close_window", level, focus).clicked();
                    if let Some(t) = trouble.filter(|_| w.rec.is_ok()) {
                        ui.label(RichText::new(t).color(p.warning));
                    }
                });
            });
        if read_again {
            if new_table {
                w.read_table(format_of(&w.path).ok());
                w.choices.time_column = None;
            }
            w.read();
        }
        if accept {
            let choices = w.finish();
            if !w.rate_known {
                self.last_rate = w.rate;
            }
            if w.for_sync {
                self.sync.choices = choices;
                self.run_sync();
            } else {
                self.open_as_before(&w.path, choices);
            }
        } else if open && !cancel && !self.escape_closes(ctx) {
            self.import = Some(w);
        }
    }
}

/// The names and the first values of a table; the time column stands out.
fn first_rows(ui: &mut egui::Ui, table: &Table, time: Option<usize>, p: &theme::Palette) {
    egui::ScrollArea::horizontal().id_salt("import-rows").show(ui, |ui| {
        egui::Grid::new("import-first-rows").striped(true).spacing([18.0, 3.0]).show(ui, |ui| {
            let columns = table.headers.len().min(24);
            let color = |i: usize| if Some(i) == time { p.accent } else { p.text_weak };
            for (i, name) in table.headers.iter().take(columns).enumerate() {
                ui.add(egui::Label::new(theme::semibold(name, 12.0).color(color(i))).extend());
            }
            ui.end_row();
            let words: Vec<Option<Vec<String>>> =
                (0..columns).map(|i| table.columns[i].iter().take(4).all(|v| v.is_nan()).then(|| table.words(i))).collect();
            for row in 0..table.rows().min(3) {
                for i in 0..columns {
                    let v = table.columns[i][row];
                    let text = match &words[i] {
                        Some(w) => w[row].clone(),
                        None if table.clocks[i] => format!("{v:.3} s"),
                        None => format!("{v}"),
                    };
                    ui.add(egui::Label::new(RichText::new(text).monospace().size(12.0).color(color(i))).extend());
                }
                ui.end_row();
            }
        });
    });
}

fn channel_rows(ui: &mut egui::Ui, w: &mut ImportWindow, p: &theme::Palette, level: fiduwave_help::HelpLevel, focus: &mut crate::help_ui::HelpFocus) {
    let mut changed = false;
    let height = (34.0 * w.rows.len() as f32 + 30.0).min(204.0);
    egui::ScrollArea::vertical().id_salt("import-channels").max_height(height).show(ui, |ui| {
        egui::Grid::new("import-channel-grid").num_columns(5).striped(true).spacing([12.0, 5.0]).show(ui, |ui| {
            for head in ["", "Name", "Type", "Unit", "Why this type"] {
                ui.label(RichText::new(head).small().weak());
            }
            ui.end_row();
            for (i, row) in w.rows.iter_mut().enumerate() {
                let r = ui.checkbox(&mut row.picked.take, "");
                changed |= r.changed();
                attach_plain(r, "control.import_channel", level, focus);
                let r = ui.add_sized([180.0, 22.0], egui::TextEdit::singleline(&mut row.picked.name));
                crate::tour::mark(ui.ctx(), || format!("import-name:{}", i + 1), r.rect);
                attach_plain(r, "control.import_channel", level, focus);
                let before = row.picked.kind;
                let r = egui::ComboBox::from_id_salt(("import-kind", i)).selected_text(before.name()).width(130.0).height(330.0).show_ui(ui, |ui| {
                    for t in SignalType::ALL {
                        ui.selectable_value(&mut row.picked.kind, t, t.name());
                    }
                });
                crate::tour::mark(ui.ctx(), || format!("import-kind:{}", i + 1), r.response.rect);
                attach_plain(r.response, "control.signal_type", level, focus);
                if row.picked.kind != before {
                    row.set = true;
                    row.why = "chosen by you".into();
                    changed = true;
                }
                let r = egui::ComboBox::from_id_salt(("import-unit", i)).selected_text(row.picked.unit.symbol()).width(64.0).height(330.0).show_ui(
                    ui,
                    |ui| {
                        for u in Unit::ALL {
                            ui.selectable_value(&mut row.picked.unit, u, u.symbol());
                        }
                    },
                );
                crate::tour::mark(ui.ctx(), || format!("import-unit:{}", i + 1), r.response.rect);
                attach_plain(r.response, "control.import_channel", level, focus);
                ui.add(egui::Label::new(RichText::new(&row.why).small().color(if row.set { p.text_weak } else { p.text_muted })).truncate());
                ui.end_row();
            }
        });
    });
    if changed {
        w.guess();
    }
}
