//! The Sync pane: align a second device through its heartbeats, see how exact that is, and take the
//! aligned signal over into the recording.

use crate::help_ui::attach_plain;
use crate::report_ui::tile;
use crate::theme::{self, Icon};
use crate::{App, dialogs};
use eframe::egui;
use egui::RichText;
use egui_plot::{HLine, Line, Plot, PlotPoints, Points};
use fiduwave_help::{fmt_duration, fmt_num};
use fiduwave_io::IoError;
use fiduwave_signal_model::{Channel, SignalType};
use fiduwave_sync::{AnalysisClass, ClockModel, sufficiency};
use std::path::PathBuf;

/// The second device of a synchronisation.
#[derive(Default)]
pub struct SyncState {
    pub file: Option<PathBuf>,
    /// What the user has said about this file in the import window.
    pub choices: crate::import_ui::Choices,
    pub channel: Option<Channel>,
    pub model: Option<ClockModel>,
    pub error: Option<String>,
}

/// Heartbeat times of an ECG, or pulse times of a pulse wave.
fn beats(c: &Channel) -> Result<Vec<f64>, String> {
    use fiduwave_biosignal::{ecg, ppg};
    let found = if c.signal_type == SignalType::Ppg {
        ppg::detect_pulses(&c.data, c.fs, &ppg::PpgParams::default()).map_err(|e| e.to_string())?
    } else {
        ecg::pan_tompkins(&c.data, c.fs, &ecg::PanTompkinsParams::default()).map_err(|e| e.to_string())?.peaks
    };
    Ok(found.iter().map(|&i| c.time_of(i)).collect())
}

impl App {
    pub(crate) fn run_sync(&mut self) {
        self.sync.model = None;
        self.sync.error = None;
        let (Some(path), Some(a)) = (self.sync.file.clone(), self.current_channel().cloned()) else { return };
        let read = match self.sync.choices.import(&path) {
            Err(IoError::Incomplete(why)) => return self.ask_about_second_device(path, why),
            other => other,
        };
        let result = read.map_err(|e| e.to_string()).and_then(|rec| {
            let heart = rec.channel_of_type(SignalType::Ecg).or(rec.channel_of_type(SignalType::Ppg)).or(rec.channels.first());
            let b = heart.cloned().ok_or("the second file has no channels")?;
            let model = fiduwave_sync::align_heartbeats(&beats(&a)?, &beats(&b)?, 120.0, 0.6)?;
            Ok((b, model))
        });
        match result {
            Ok((b, model)) => (self.sync.channel, self.sync.model) = (Some(b), Some(model)),
            Err(e) => self.sync.error = Some(e),
        }
    }

    pub(crate) fn sync_window(&mut self, ui: &mut egui::Ui) {
        let level = self.help_level;
        let dark = self.dark;
        let p = theme::palette(dark);
        ui.horizontal(|ui| {
            let ready = self.recording.is_some();
            let r = theme::primary_button(ui, Icon::Open, "Choose second recording", ready, dark);
            if attach_plain(r, "control.sync_panel", level, &mut self.focus).clicked() {
                if let Some(path) = dialogs::pick_file(None) {
                    self.sync.file = Some(path);
                    self.sync.choices = Default::default();
                    self.run_sync();
                }
            }
            let about = match (&self.sync.file, &self.sync.channel) {
                (Some(f), Some(b)) => format!(
                    "{}  |  {} ({}), {} Hz, {}",
                    f.file_name().map(|n| n.to_string_lossy().to_string()).unwrap_or_default(),
                    b.name,
                    b.signal_type.name(),
                    fmt_num(b.fs),
                    fmt_duration(b.duration_s())
                ),
                _ if ready => "Two devices, two clocks: the heartbeats that both recorded line them up.".into(),
                _ => "Open the first recording, then choose the second one here.".into(),
            };
            ui.label(RichText::new(about).color(p.text_weak));
        });
        if let Some(e) = &self.sync.error {
            ui.add_space(6.0);
            ui.label(RichText::new(e).color(p.danger));
        }
        let Some(model) = self.sync.model.clone() else { return };
        ui.add_space(8.0);
        let duration = self.recording.as_ref().map(|r| r.duration_s()).unwrap_or(0.0);
        let gap = 8.0;
        let width = ((ui.available_width() - 3.0 * gap) / 4.0).max(120.0);
        let error_ms = 1000.0 * model.residual_rms_s;
        ui.horizontal(|ui| {
            ui.spacing_mut().item_spacing.x = gap;
            for (name, value, note, color) in [
                ("Start of device B", format!("{} s", fmt_num(-model.offset_s)), "on the clock of device A".to_string(), p.text),
                (
                    "Clock drift",
                    format!("{} ppm", fmt_num(model.skew_ppm())),
                    format!("{} ms over the recording", fmt_num(1000.0 * model.drift_over(duration))),
                    p.text,
                ),
                (
                    "Timing error",
                    format!("{} ms", fmt_num(error_ms)),
                    "what is left after the fit".into(),
                    if error_ms <= 10.0 { p.success } else { p.warning },
                ),
                ("Beat pairs", model.n_pairs.to_string(), "found in both recordings".into(), p.text),
            ] {
                let r = tile(ui, width, name, &value, &note, color, None, &p);
                attach_plain(r, "control.sync_panel", level, &mut self.focus);
            }
        });
        let kinds = (self.current_channel().map(|c| c.signal_type), self.sync.channel.as_ref().map(|c| c.signal_type));
        if matches!(kinds, (Some(SignalType::Ecg), Some(SignalType::Ppg)) | (Some(SignalType::Ppg), Some(SignalType::Ecg))) {
            ui.add_space(4.0);
            ui.add(egui::Label::new(RichText::new("One device sees the heart, the other the pulse. The time that the pulse needs to travel is part of the result: it cannot be told apart from the clocks.").small().color(p.warning)).wrap());
        }
        ui.add_space(4.0);
        ui.horizontal(|ui| {
            let r = theme::primary_button(ui, Icon::Add, "Add the aligned channel", true, dark);
            if attach_plain(r, "control.sync_add", level, &mut self.focus).clicked() {
                self.add_aligned_channel(&model);
            }
            ui.label(RichText::new("puts the signal of device B on the clock of this recording").small().weak());
        });
        theme::section(ui, "Is that exact enough?", dark);
        for class in
            [AnalysisClass::PulseTransitTime, AnalysisClass::EventRelatedAverage, AnalysisClass::BeatToBeatComparison, AnalysisClass::HrvWindow]
        {
            let s = sufficiency(&model, duration, class);
            let (icon, color) = if s.sufficient { (Icon::Check, p.success) } else { (Icon::Cancel, p.danger) };
            ui.horizontal(|ui| {
                ui.label(RichText::new(icon.text()).color(color));
                ui.label(RichText::new(s.message));
            });
        }
        let intervals = model.intervals();
        if intervals.len() > 2 {
            let heading = ui.cursor().min;
            theme::section(ui, "The heartbeat pattern of both devices", dark);
            let series = |pick: fn(&(f64, f64, f64)) -> f64| PlotPoints::from(intervals.iter().map(|i| [i.0, 1000.0 * pick(i)]).collect::<Vec<_>>());
            let drawn = crate::plots::nice(Plot::new("sync-pattern"))
                .height(170.0)
                .x_axis_label("time (s)")
                .y_axis_label("beat to beat (ms)")
                .allow_scroll(false)
                .legend(egui_plot::Legend::default())
                .show(ui, |plot| {
                    plot.line(Line::new("device A", series(|i| i.1)).color(p.accent).width(3.0));
                    plot.line(Line::new("device B", series(|i| i.2)).color(p.warning).width(1.2));
                });
            crate::tour::mark_visible(ui, || "pattern".into(), egui::Rect::from_min_max(heading, drawn.response.rect.max));
        }
        let left = model.residuals();
        if left.len() > 2 {
            theme::section(ui, "Error of every beat after the alignment", dark);
            let points: Vec<[f64; 2]> = left.iter().map(|(t, e)| [*t, 1000.0 * e]).collect();
            crate::plots::nice(Plot::new("sync-residuals"))
                .height(170.0)
                .x_axis_label("time (s)")
                .y_axis_label("error (ms)")
                .allow_scroll(false)
                .show(ui, |plot| {
                    plot.hline(HLine::new("zero", 0.0).color(p.text_muted).width(1.0));
                    plot.points(Points::new("beats", PlotPoints::from(points)).radius(2.2).color(p.accent));
                });
        }
    }

    /// Put the second signal on the clock of the recording, as a channel of its own.
    fn add_aligned_channel(&mut self, model: &ClockModel) {
        let (Some(a), Some(b)) = (self.current_channel().cloned(), self.sync.channel.clone()) else { return };
        match fiduwave_sync::resample_onto(&a, &b, model) {
            Ok(channel) => {
                if let Some(rec) = &mut self.recording {
                    let rec = std::sync::Arc::make_mut(rec);
                    let name = channel.name.clone();
                    rec.channels.retain(|c| c.name != name);
                    rec.channels.push(channel);
                    self.touch();
                    self.console.pending_recording = true;
                    self.status = format!("Added the channel '{name}'. Where device B did not record, its samples are missing.");
                }
            }
            Err(e) => self.problem(e),
        }
    }
}
