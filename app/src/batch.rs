//! A batch run: the same pipeline on every recording of a folder, with progress, a folder of reports,
//! and a table in which every recording has its line, also those that were refused.

use crate::help_ui::attach_plain;
use crate::theme::{self, Icon};
use crate::{App, Job, Work, dialogs};
use eframe::egui;
use egui::{Color32, RichText};
use egui_plot::{Plot, PlotPoints, Points};
use fiduwave_help::{fmt_num, with_unit};
use fiduwave_pipeline::{RunRecord, run};
use std::path::PathBuf;

pub enum Outcome {
    Done,
    Refused(String),
    Failed(String),
}

pub struct Row {
    pub path: PathBuf,
    pub name: String,
    pub outcome: Outcome,
    /// The main result.
    pub value: Option<f64>,
    pub kept_pct: Option<f64>,
    pub warnings: usize,
}

pub struct BatchResult {
    pub summary: PathBuf,
    /// Key and unit of the main result.
    pub target: String,
    pub unit: String,
    pub rows: Vec<Row>,
    /// How many recordings the folder holds; more than there are rows when the run was stopped.
    pub all: usize,
}

impl BatchResult {
    fn refused(&self) -> usize {
        self.rows.iter().filter(|r| matches!(r.outcome, Outcome::Refused(_))).count()
    }

    fn failed(&self) -> usize {
        self.rows.iter().filter(|r| matches!(r.outcome, Outcome::Failed(_))).count()
    }

    /// "5 recordings: 3 with a result, 2 refused"
    fn sentence(&self) -> String {
        let (refused, failed) = (self.refused(), self.failed());
        let n = self.rows.len();
        let start = if n < self.all { format!("Stopped after {n} of {} recordings", self.all) } else { format!("{n} recordings") };
        let mut text = format!("{start}: {} with a result", n - refused - failed);
        for (n, word) in [(refused, "refused"), (failed, "failed")] {
            if n > 0 {
                text += &format!(", {n} {word}");
            }
        }
        text
    }
}

fn row(path: PathBuf, name: String, result: &Result<RunRecord, String>) -> Row {
    let record = result.as_ref().ok();
    let outcome = match result {
        Err(e) => Outcome::Failed(e.clone()),
        Ok(r) => match (&r.refused, &r.missing) {
            (Some(why), _) => Outcome::Refused(why.clone()),
            (None, Some(why)) => Outcome::Failed(why.clone()),
            (None, None) => Outcome::Done,
        },
    };
    let value = record.filter(|r| r.refused.is_none()).and_then(|r| r.target.as_ref()).map(|t| t.value).filter(|v| v.is_finite());
    Row { path, name, outcome, value, kept_pct: record.and_then(|r| r.kept_pct), warnings: record.map_or(0, |r| r.warnings().len()) }
}

impl App {
    pub(crate) fn batch_dialog(&mut self) {
        if let Some(dir) = dialogs::pick_folder("Folder with recordings") {
            if let Some(out) = dialogs::pick_folder("Output folder for the reports") {
                self.start_batch(dir, out);
            }
        }
    }

    fn start_batch(&mut self, dir: PathBuf, out: PathBuf) {
        if self.busy.is_some() {
            return;
        }
        let pipeline = self.pipeline.clone();
        // files that do not say their sampling rate are read like the recording that is open
        let choices = self.choices_for_batch();
        let mut work = Work::new(format!("Batch run on {}", dir.display()), (0, ""));
        work.keeps_parts = true;
        self.start(work, move |opts, tx| {
            let mut files: Vec<PathBuf> = match std::fs::read_dir(&dir) {
                Ok(d) => d.filter_map(|e| e.ok().map(|e| e.path())).collect(),
                Err(e) => return Job::Batch(Err(e.to_string())),
            };
            files.retain(|p| fiduwave_io::is_main_file(p));
            files.sort();
            if files.is_empty() {
                return Job::Batch(Err("the folder holds no recordings that can be read".into()));
            }
            let _ = std::fs::create_dir_all(&out);
            let mut records: Vec<(String, Result<RunRecord, String>)> = Vec::new();
            let mut rows = Vec::new();
            for (i, path) in files.iter().enumerate() {
                let name = path.file_name().map(|n| n.to_string_lossy().to_string()).unwrap_or_default();
                let _ = tx.send(Job::Progress(format!("Batch run: {} of {}, {name}", i + 1, files.len())));
                let result = choices.import(path).map_err(|e| e.to_string()).and_then(|rec| run(&pipeline, &rec, None, &opts).map(|r| r.record));
                // a recording that was cut short is not a result
                if opts.stopped() {
                    break;
                }
                if let Ok(record) = &result {
                    let folder = out.join(path.file_stem().map(|s| s.to_string_lossy().to_string()).unwrap_or_default());
                    let _ = fiduwave_provenance::write_report_folder(&folder, &pipeline, record, None, None);
                }
                rows.push(row(path.clone(), name.clone(), &result));
                records.push((name, result));
            }
            let summary = out.join("batch-summary.csv");
            let main = records.iter().find_map(|(_, r)| r.as_ref().ok()?.target.as_ref());
            let unit = main.map(|t| t.unit.clone()).unwrap_or_default();
            let target = pipeline.pipeline.target.clone().or_else(|| main.map(|t| t.key.clone())).unwrap_or_default();
            let written = std::fs::write(&summary, fiduwave_provenance::batch_csv(&records)).map_err(|e| e.to_string());
            Job::Batch(written.map(|_| BatchResult { summary, target, unit, rows, all: files.len() }))
        });
    }

    pub(crate) fn batch_done(&mut self, result: Result<BatchResult, String>) {
        match result {
            Ok(b) => {
                self.status = format!("{}; the summary table is batch-summary.csv in {}", b.sentence(), crate::short_folder(b.summary.parent()));
                self.saved_to = Some((self.status.clone(), b.summary.clone()));
                self.batch = Some(b);
            }
            Err(e) => self.problem(format!("The batch run failed: {e}")),
        }
    }

    pub(crate) fn batch_window(&mut self, ctx: &egui::Context) {
        let Some(batch) = &self.batch else { return };
        let p = theme::palette(self.dark);
        let level = self.help_level;
        let names = self.result_names();
        let title = names.iter().find(|(_, k)| *k == batch.target).map_or_else(|| batch.target.clone(), |(n, _)| n.clone());
        let focus = &mut self.focus;
        let mut open = true;
        let mut load: Option<PathBuf> = None;
        let centre = ctx.content_rect().center();
        egui::Window::new("Batch results")
            .open(&mut open)
            .collapsible(false)
            .default_width(780.0)
            .default_pos(centre - egui::vec2(390.0, 240.0))
            .show(ctx, |ui| {
                crate::tour::mark(ui.ctx(), || "batch".into(), ui.clip_rect());
                ui.label(theme::semibold(batch.sentence(), 16.0));
                ui.label(
                    RichText::new("Click a recording to open it. The summary table and one report for every recording are in the output folder.")
                        .small()
                        .color(p.text_weak),
                );
                ui.add_space(8.0);
                egui::ScrollArea::vertical().max_height(300.0).show(ui, |ui| {
                    egui::Grid::new("batch_rows").num_columns(5).striped(true).spacing([20.0, 7.0]).show(ui, |ui| {
                        for head in ["Recording", title.as_str(), "Data kept", "Warnings", "What happened"] {
                            ui.label(RichText::new(head).small().weak());
                        }
                        ui.end_row();
                        for r in &batch.rows {
                            let link = ui.add(egui::Button::new(RichText::new(&r.name).color(p.accent)).frame(false));
                            if attach_plain(link, "control.batch_open", level, focus).clicked() {
                                load = Some(r.path.clone());
                            }
                            match r.value {
                                Some(v) => ui.label(theme::semibold(with_unit(fmt_num(v), &batch.unit), 14.0)),
                                None => ui.label(RichText::new("no value").weak()),
                            };
                            ui.label(r.kept_pct.map_or_else(String::new, |k| with_unit(fmt_num(k), "%")));
                            ui.label(if r.warnings > 0 { RichText::new(r.warnings.to_string()).color(p.warning) } else { RichText::new("0").weak() });
                            let (icon, color, text) = match &r.outcome {
                                Outcome::Done => (Icon::Check, p.success, "done".to_string()),
                                // the first reason is enough here; the report holds all of them
                                Outcome::Refused(why) => (Icon::Cancel, p.danger, why.split(" | ").next().unwrap_or(why).to_string()),
                                Outcome::Failed(why) => (Icon::Cancel, p.danger, format!("could not be analysed: {why}")),
                            };
                            let mut line = egui::text::LayoutJob::default();
                            line.append(&icon.text().to_string(), 0.0, egui::TextFormat::simple(egui::FontId::proportional(13.0), color));
                            line.append(&text, 8.0, egui::TextFormat::simple(egui::FontId::proportional(12.0), p.text));
                            ui.scope(|ui| {
                                ui.set_max_width(400.0);
                                ui.add(egui::Label::new(line).wrap());
                            });
                            ui.end_row();
                        }
                    });
                });
                // the main result of all recordings, one dot each
                let points: Vec<[f64; 2]> = batch.rows.iter().enumerate().filter_map(|(i, r)| Some([i as f64, r.value?])).collect();
                if points.len() > 1 {
                    ui.add_space(8.0);
                    let ticks = fiduwave_pipeline::Ticks {
                        at: (0..batch.rows.len()).map(|i| i as f64).collect(),
                        names: batch.rows.iter().map(|r| r.name.rsplit_once('.').map_or(r.name.clone(), |(stem, _)| stem.to_string())).collect(),
                    };
                    let unit = if batch.unit.is_empty() { title.clone() } else { format!("{title} ({})", batch.unit) };
                    let mut plot = crate::plots::nice(Plot::new("batch-plot"))
                        .height(150.0)
                        .y_axis_label(unit)
                        .allow_scroll(false)
                        .allow_drag(false)
                        .allow_zoom(false)
                        .include_x(-0.5)
                        .include_x(batch.rows.len() as f64 - 0.5);
                    if batch.rows.len() <= 24 {
                        plot = plot.x_grid_spacer(crate::plots::chosen(&ticks, false)).x_axis_formatter(crate::plots::chosen_names(&ticks, false));
                    }
                    plot.show(ui, |plot| {
                        plot.points(Points::new("recordings", PlotPoints::from(points)).radius(5.0).color(Color32::from_rgb(90, 170, 255)))
                    });
                }
            });
        if let Some(path) = load {
            self.open_recording_path(&path);
        } else if !open || self.escape_closes(ctx) {
            self.batch = None;
        }
    }
}
