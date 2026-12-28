//! Tutorials for the command line: the commands really run, and the video shows what they print.

use crate::studio::{HEIGHT, OVERLAY_SCALE, VIEW_H, WIDTH, Words, paint_strip, paint_title};
use anyhow::{Context, Result, bail};
use egui::{Align2, Color32, CornerRadius, FontId, LayerId, Pos2, Rect, Vec2, pos2, vec2};
use fiduwave_app::raster::{Canvas, Textures};
use fiduwave_tour::{Action, TEMPO, Tour};
use std::path::{Path, PathBuf};

const ROW: f32 = 23.0;
const FONT: f32 = 17.0;
/// Characters that fit into one line of the window.
const COLUMNS: usize = 116;

#[derive(Clone, Copy, PartialEq)]
enum Kind {
    Command,
    Output,
}

pub struct Terminal<'a> {
    tour: &'a Tour,
    ctx: egui::Context,
    textures: Textures,
    lines: Vec<(Kind, String)>,
    typing: String,
    chapter: String,
    caption: String,
    caption_at: f64,
    number: usize,
    step: usize,
    now: f64,
    title: f32,
    pub log: Vec<(f64, String)>,
    pub frame: Canvas,
}

/// The program that belongs to this recorder: the newest build in the target folder.
pub fn program() -> Result<PathBuf> {
    let exe = std::env::current_exe()?;
    let target = exe.parent().and_then(|p| p.parent()).context("target folder")?;
    let name = format!("fiduwave{}", std::env::consts::EXE_SUFFIX);
    let mut found: Vec<PathBuf> = ["release", "fast", "debug"].iter().map(|d| target.join(d).join(&name)).filter(|p| p.exists()).collect();
    found.sort_by_key(|p| std::cmp::Reverse(p.metadata().and_then(|m| m.modified()).ok()));
    found.into_iter().next().context("build the command line program first: cargo build --release --package fiduwave")
}

/// Commands run in a folder of their own with a copy of the sample data, so they can write files.
pub fn work_folder(base: &Path) -> Result<PathBuf> {
    fn copy(from: &Path, to: &Path) -> std::io::Result<()> {
        std::fs::create_dir_all(to)?;
        for e in std::fs::read_dir(from)? {
            let e = e?;
            if e.file_type()?.is_dir() {
                copy(&e.path(), &to.join(e.file_name()))?
            } else {
                std::fs::copy(e.path(), to.join(e.file_name())).map(|_| ())?
            }
        }
        Ok(())
    }
    if base.exists() {
        std::fs::remove_dir_all(base)?;
    }
    copy(Path::new("sample-data"), &base.join("sample-data"))?;
    copy(Path::new("docs/examples"), &base.join("examples"))?;
    Ok(base.canonicalize()?)
}

/// Split a command line at spaces, keeping quoted parts together.
fn words(line: &str) -> Vec<String> {
    let mut out = vec![String::new()];
    let mut quoted = false;
    for c in line.chars() {
        match c {
            '"' => quoted = !quoted,
            ' ' if !quoted => out.push(String::new()),
            c => out.last_mut().unwrap().push(c),
        }
    }
    out.retain(|w| !w.is_empty());
    out
}

/// Long lines go on in the next row, a little to the right, and break between words.
fn wrapped(line: &str) -> Vec<String> {
    let mut rows = Vec::new();
    let mut rest: Vec<char> = line.chars().collect();
    let indent = 4 + line.chars().take_while(|c| *c == ' ').count().min(12);
    while rest.len() > COLUMNS {
        let first = if rows.is_empty() { 0 } else { indent };
        let end = (first + 30..=COLUMNS).rev().find(|i| rest[*i] == ' ').unwrap_or(COLUMNS);
        let tail: Vec<char> = rest[end..].iter().copied().skip_while(|c| *c == ' ').collect();
        rows.push(rest[..end].iter().collect::<String>().trim_end().to_string());
        rest = std::iter::repeat_n(' ', indent).chain(tail).collect();
    }
    rows.push(rest.into_iter().collect());
    rows
}

fn execute(line: &str, program: &Path, folder: &Path) -> Result<Vec<String>> {
    let parts = words(line);
    let text = match parts.first().map(|s| s.as_str()) {
        Some("fiduwave") => {
            let o = std::process::Command::new(program).args(&parts[1..]).current_dir(folder).output()?;
            if !o.status.success() {
                bail!("'{line}' failed: {}", String::from_utf8_lossy(&o.stderr));
            }
            format!("{}{}", String::from_utf8_lossy(&o.stdout), String::from_utf8_lossy(&o.stderr))
        }
        Some("type") => std::fs::read_to_string(folder.join(parts.get(1).context("type FILE")?))?,
        Some("dir") => {
            let mut names: Vec<String> = std::fs::read_dir(folder.join(parts.get(1).map(|s| s.as_str()).unwrap_or(".")))?
                .filter_map(|e| e.ok())
                .map(|e| {
                    format!(
                        "{:>10}  {}",
                        e.metadata().map(|m| if m.is_dir() { "<folder>".into() } else { m.len().to_string() }).unwrap_or_default(),
                        e.file_name().to_string_lossy()
                    )
                })
                .collect();
            names.sort_by_key(|n| n[12..].to_string());
            names.join("\n")
        }
        _ => bail!("a terminal tutorial can run fiduwave, type and dir, not: {line}"),
    };
    Ok(text.replace('\t', "    ").replace(&folder.display().to_string(), "C:\\signals").lines().flat_map(|l| wrapped(l.trim_end())).collect())
}

impl<'a> Terminal<'a> {
    fn new(tour: &'a Tour) -> Terminal<'a> {
        let ctx = egui::Context::default();
        fiduwave_app::prepare_fonts(&ctx);
        Terminal {
            tour,
            ctx,
            textures: Textures::default(),
            lines: Vec::new(),
            typing: String::new(),
            chapter: String::new(),
            caption: String::new(),
            caption_at: 0.0,
            number: 0,
            step: 0,
            now: 0.0,
            title: 1.0,
            log: Vec::new(),
            frame: Canvas::new(WIDTH, HEIGHT, [15, 17, 23]),
        }
    }

    fn paint(&mut self) {
        let size = vec2(WIDTH as f32, HEIGHT as f32) / OVERLAY_SCALE;
        let raw = egui::RawInput {
            screen_rect: Some(Rect::from_min_size(Pos2::ZERO, size)),
            max_texture_side: Some(8192),
            viewports: std::iter::once((
                egui::ViewportId::ROOT,
                egui::ViewportInfo { native_pixels_per_point: Some(OVERLAY_SCALE), ..Default::default() },
            ))
            .collect(),
            ..Default::default()
        };
        let ctx = self.ctx.clone();
        let mut out = ctx.run_ui(raw, |ui| {
            let painter = ui.ctx().layer_painter(LayerId::background());
            let view = Rect::from_min_size(Pos2::ZERO, vec2(size.x, VIEW_H as f32 / OVERLAY_SCALE));
            painter.rect_filled(view, 0.0, Color32::from_rgb(24, 27, 35));
            let window = view.shrink2(vec2(28.0, 20.0));
            painter.rect_filled(window.translate(vec2(0.0, 5.0)).expand(3.0), CornerRadius::same(12), Color32::from_black_alpha(80));
            painter.rect_filled(window, CornerRadius::same(10), Color32::from_rgb(12, 14, 19));
            let bar = Rect::from_min_size(window.min, vec2(window.width(), 34.0));
            painter.rect_filled(bar, CornerRadius { nw: 10, ne: 10, sw: 0, se: 0 }, Color32::from_rgb(34, 38, 49));
            for (i, c) in [(237, 106, 94), (245, 191, 79), (98, 197, 84)].iter().enumerate() {
                painter.circle_filled(bar.left_center() + vec2(20.0 + 18.0 * i as f32, 0.0), 5.5, Color32::from_rgb(c.0, c.1, c.2));
            }
            painter.text(bar.center(), Align2::CENTER_CENTER, "Terminal", FontId::proportional(13.0), Color32::from_rgb(160, 168, 186));
            let text = Rect::from_min_max(bar.left_bottom() + vec2(18.0, 12.0), window.max - vec2(16.0, 12.0));
            let clip = painter.with_clip_rect(text.expand(4.0));
            let rows = (text.height() / ROW) as usize;
            let mut all: Vec<(Kind, String)> = self.lines.clone();
            all.push((Kind::Command, self.typing.clone()));
            let from = all.len().saturating_sub(rows);
            let last = all.len() - 1 - from;
            for (i, (kind, line)) in all[from..].iter().enumerate() {
                let at = pos2(text.min.x, text.min.y + i as f32 * ROW);
                match kind {
                    Kind::Command => {
                        let r = clip.text(at, Align2::LEFT_TOP, "C:\\signals> ", FontId::monospace(FONT), Color32::from_rgb(98, 197, 120));
                        let r = clip.text(pos2(r.max.x, at.y), Align2::LEFT_TOP, line, FontId::monospace(FONT), Color32::WHITE);
                        if i == last && (self.now * 2.0).fract() < 0.6 {
                            clip.rect_filled(
                                Rect::from_min_size(pos2(r.max.x + 1.0, at.y + 1.0), vec2(8.0, FONT + 2.0)),
                                0.0,
                                Color32::from_rgb(210, 216, 230),
                            );
                        }
                    }
                    Kind::Output => {
                        let has = |words: &[&str]| words.iter().any(|w| line.contains(w));
                        let color = if has(&["REFUSED", "FAILED", "ERROR", "[Blocked]", "[no]", "Error"]) {
                            Color32::from_rgb(245, 120, 110)
                        } else if has(&["[Warning]", " warning"]) {
                            Color32::from_rgb(240, 190, 90)
                        } else if has(&["[ok]", "TRUST"]) {
                            Color32::from_rgb(98, 197, 120)
                        } else {
                            Color32::from_rgb(208, 214, 228)
                        };
                        clip.text(at, Align2::LEFT_TOP, line, FontId::monospace(FONT), color);
                    }
                }
            }
            let count = self.tour.steps.iter().filter(|s| matches!(s.action, Action::Say(_))).count();
            let words = Words {
                tour: self.tour,
                chapter: &self.chapter,
                caption: &self.caption,
                age: self.now - self.caption_at,
                number: self.number,
                count,
                progress: self.step as f32 / self.tour.steps.len().max(1) as f32,
            };
            paint_strip(&painter, Rect::from_min_max(view.left_bottom(), size.to_pos2()), &words);
            if self.title > 0.0 {
                paint_title(&painter, Rect::from_min_size(Pos2::ZERO, size), self.tour, self.title);
            }
        });
        let meshes = ctx.tessellate(std::mem::take(&mut out.shapes), out.pixels_per_point);
        let free = self.textures.apply(std::mem::take(&mut out.textures_delta));
        self.frame.paint(&meshes, &self.textures, OVERLAY_SCALE, Vec2::ZERO);
        self.textures.free(free);
    }
}

fn reading_time(text: &str) -> f64 {
    if text.is_empty() { 0.0 } else { (1.3 + text.chars().count() as f64 * 0.055).clamp(2.2, 9.5) }
}

/// Play a terminal tutorial; `emit` gets every frame. Returns captions with their times in the film.
pub fn play(tour: &Tour, folder: &Path, fps: u32, mut emit: impl FnMut(&Canvas) -> Result<()>) -> Result<Vec<(f64, String)>> {
    let program = program()?;
    let mut t = Terminal::new(tour);
    // times are those of the tutorial as it was written; the film runs faster
    let dt = TEMPO / fps as f64;
    let mut frames = |t: &mut Terminal, seconds: f64| -> Result<()> {
        for _ in 0..(seconds / dt).round().max(1.0) as u32 {
            t.now += dt;
            t.paint();
            emit(&t.frame)?;
        }
        Ok(())
    };
    frames(&mut t, TEMPO * crate::title_time(tour))?;
    for i in 1..=6 {
        t.title = 1.0 - i as f32 / 6.0;
        frames(&mut t, dt)?;
    }
    for (i, step) in tour.steps.iter().enumerate() {
        t.step = i + 1;
        match &step.action {
            Action::Chapter(c) => t.chapter = c.clone(),
            Action::Note(_) => {}
            Action::Say(s) => {
                let left = reading_time(&t.caption) - (t.now - t.caption_at);
                if left > 0.0 {
                    frames(&mut t, left)?;
                }
                t.caption = s.clone();
                t.caption_at = t.now;
                t.number += 1;
                t.log.push((t.now / TEMPO, s.clone()));
                frames(&mut t, 0.9)?;
            }
            Action::Run(line) => {
                let output = execute(line, &program, folder).with_context(|| format!("{}.tour line {}", tour.id, step.line))?;
                let long = line.chars().count();
                let pictures = ((0.045 * long as f64).min(2.4) / dt).round().max(1.0) as usize;
                for k in 1..=pictures {
                    t.typing = line.chars().take(long * k / pictures).collect();
                    frames(&mut t, dt)?;
                }
                frames(&mut t, 0.35)?;
                t.typing.clear();
                t.lines.push((Kind::Command, line.clone()));
                let per_frame = (output.len() / 24).max(1);
                for part in output.chunks(per_frame) {
                    t.lines.extend(part.iter().map(|l| (Kind::Output, l.clone())));
                    frames(&mut t, dt)?;
                }
                t.lines.push((Kind::Output, String::new()));
                frames(&mut t, 0.8)?;
            }
            Action::Wait(s) => frames(&mut t, *s as f64)?,
            other => bail!("{}.tour line {}: {other:?} does not work in a terminal", tour.id, step.line),
        }
    }
    let left = reading_time(&t.caption) - (t.now - t.caption_at);
    frames(&mut t, left.max(0.0) + 0.8)?;
    Ok(t.log)
}

/// Run every command of a terminal tutorial without pictures.
pub fn check(tour: &Tour, folder: &Path) -> Result<()> {
    let program = program()?;
    for step in &tour.steps {
        match &step.action {
            Action::Run(line) => {
                execute(line, &program, folder).with_context(|| format!("{}.tour line {}", tour.id, step.line))?;
            }
            Action::Chapter(_) | Action::Say(_) | Action::Note(_) | Action::Wait(_) => {}
            other => bail!("{}.tour line {}: {other:?} does not work in a terminal", tour.id, step.line),
        }
    }
    Ok(())
}
