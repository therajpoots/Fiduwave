//! How results are read: the trust card as a picture (F3), and the report as a laid-out text.

use crate::help_ui::{HelpFocus, attach_plain};
use crate::theme::{self, Icon, Palette};
use egui::text::{LayoutJob, TextFormat};
use egui::{Align2, Color32, CornerRadius, FontFamily, FontId, Rect, RichText, Sense, Stroke, pos2, vec2};
use fiduwave_help::{HelpLevel, HelpRegistry, count, fmt_num, with_unit};
use fiduwave_provenance::TrustCard;
use fiduwave_robustness::{RobustnessReport, Verdict};
use fiduwave_rules::{Finding, Severity};

fn verdict_color(v: Verdict, p: &Palette) -> Color32 {
    match v {
        Verdict::Stable => p.success,
        Verdict::MostlyStable => p.warning,
        Verdict::Unstable => p.danger,
        Verdict::Unknown => p.border_strong,
    }
}

pub fn severity_color(s: Severity, p: &Palette) -> Color32 {
    match s {
        Severity::Block => p.danger,
        Severity::Warn => p.warning,
        Severity::Note => p.text_muted,
    }
}

/// One finding of the validity rules as a card.
pub fn finding_ui(ui: &mut egui::Ui, f: &Finding, dark: bool, level: HelpLevel, focus: &mut HelpFocus) -> egui::Response {
    let p = theme::palette(dark);
    let color = severity_color(f.severity, &p);
    let name = HelpRegistry::builtin().get(&format!("rule.{}", f.rule_id)).map(|e| e.name.clone()).unwrap_or_default();
    let r = egui::Frame::new()
        .fill(p.bg_pane_alt)
        .corner_radius(CornerRadius::same(6))
        .inner_margin(egui::Margin { left: 14, right: 10, top: 7, bottom: 8 })
        .show(ui, |ui| {
            ui.set_width(ui.available_width());
            ui.horizontal_wrapped(|ui| {
                theme::pill(ui, f.severity.label(), color.gamma_multiply(0.85), Color32::WHITE);
                ui.label(theme::semibold(&name, 13.5));
                ui.label(RichText::new(format!("{}  |  step {}", f.rule_id, f.step_id)).small().color(p.text_muted));
                if f.overridden {
                    ui.label(RichText::new("overridden with a reason").small().color(p.warning));
                }
            });
            ui.add(egui::Label::new(&f.message).wrap());
            if !f.suggestion.is_empty() {
                ui.add(egui::Label::new(RichText::new(&f.suggestion).color(p.text_weak)).wrap());
            }
            if let Some(reason) = &f.override_reason {
                ui.add(egui::Label::new(RichText::new(format!("Reason given: {reason}")).color(p.warning)).wrap());
            }
        });
    let rect = r.response.rect;
    ui.painter().rect_filled(Rect::from_min_size(rect.min, vec2(4.0, rect.height())), CornerRadius::same(2), color);
    let r = ui.interact(rect, ui.scope_id().with(("finding", &f.rule_id, &f.step_id)), Sense::hover());
    crate::tour::mark(ui.ctx(), || format!("finding:{}", f.rule_id), rect);
    attach_plain(r, &format!("rule.{}", f.rule_id), level, focus)
}

#[allow(clippy::too_many_arguments)]
pub(crate) fn tile(
    ui: &mut egui::Ui,
    width: f32,
    title: &str,
    value: &str,
    note: &str,
    color: Color32,
    share: Option<f32>,
    p: &Palette,
) -> egui::Response {
    let (rect, r) = ui.allocate_exact_size(vec2(width, 74.0), Sense::hover());
    let painter = ui.painter();
    painter.rect_filled(rect, CornerRadius::same(8), p.bg_pane_alt);
    painter.text(rect.min + vec2(12.0, 9.0), Align2::LEFT_TOP, title, FontId::proportional(11.5), p.text_muted);
    painter.text(rect.min + vec2(12.0, 25.0), Align2::LEFT_TOP, value, FontId::new(19.0, FontFamily::Name(theme::SEMIBOLD.into())), color);
    match share {
        Some(s) => {
            let bar = Rect::from_min_size(rect.min + vec2(12.0, 57.0), vec2(width - 24.0, 5.0));
            painter.rect_filled(bar, CornerRadius::same(3), p.border);
            painter.rect_filled(Rect::from_min_size(bar.min, vec2(bar.width() * s.clamp(0.0, 1.0), 5.0)), CornerRadius::same(3), color);
        }
        None => {
            painter.text(rect.min + vec2(12.0, 53.0), Align2::LEFT_TOP, note, FontId::proportional(11.0), p.text_weak);
        }
    }
    r
}

/// Every variant of the robustness test as a dot on one axis, with the chosen settings marked.
fn variants_ui(ui: &mut egui::Ui, rb: &RobustnessReport, p: &Palette) -> egui::Response {
    let (rect, r) = ui.allocate_exact_size(vec2(ui.available_width(), 96.0), Sense::hover());
    let painter = ui.painter();
    painter.rect_filled(rect, CornerRadius::same(8), p.bg_input);
    let values: Vec<f64> = rb.results.iter().filter_map(|v| v.value).chain(rb.baseline).collect();
    let (lo, hi) = values.iter().fold((f64::INFINITY, f64::NEG_INFINITY), |(a, b), v| (a.min(*v), b.max(*v)));
    if !(hi >= lo) {
        return r;
    }
    let pad = 0.08 * (hi - lo).max(0.02 * hi.abs()).max(1e-9);
    let (lo, hi) = (lo - pad, hi + pad);
    let line = rect.shrink2(vec2(26.0, 0.0));
    let x = |v: f64| line.min.x + ((v - lo) / (hi - lo)) as f32 * line.width();
    let y = rect.min.y + 46.0;
    painter.hline(line.x_range(), y, Stroke::new(1.5, p.border_strong));
    let mut hovered: Option<String> = None;
    // dots that would hide each other are stacked
    let mut columns: std::collections::HashMap<i32, usize> = std::collections::HashMap::new();
    for v in &rb.results {
        let Some(value) = v.value else { continue };
        let column = columns.entry((x(value) / 8.0) as i32).or_default();
        let shift = (*column as f32 / 2.0).ceil() * 7.0 * if *column % 2 == 0 { 1.0 } else { -1.0 };
        *column += 1;
        let at = pos2(x(value), y + shift.clamp(-22.0, 22.0));
        let color = match v.conclusion_holds {
            Some(true) => p.success,
            Some(false) => p.danger,
            None => p.accent,
        };
        painter.circle_filled(at, 4.0, color.gamma_multiply(0.85));
        if ui.input(|i| i.pointer.hover_pos()).is_some_and(|q| q.distance(at) < 6.0) {
            painter.circle_stroke(at, 6.0, Stroke::new(1.5, p.text));
            hovered = Some(format!("{}: {}", v.label, with_unit(fmt_num(value), &rb.unit)));
        }
    }
    if let Some(b) = rb.baseline {
        let bx = x(b);
        painter.vline(bx, rect.min.y + 16.0..=y + 24.0, Stroke::new(2.0, p.text));
        painter.text(pos2(bx, rect.min.y + 3.0), Align2::CENTER_TOP, "your settings", FontId::proportional(10.5), p.text);
    }
    for (v, align) in [(rb.min, Align2::LEFT_BOTTOM), (rb.max, Align2::RIGHT_BOTTOM)] {
        if let Some(v) = v {
            let at = if align == Align2::LEFT_BOTTOM { rect.left_bottom() + vec2(12.0, -5.0) } else { rect.right_bottom() + vec2(-12.0, -5.0) };
            painter.text(at, align, with_unit(fmt_num(v), &rb.unit), FontId::proportional(12.0), p.text_weak);
        }
    }
    let middle = hovered.unwrap_or_else(|| format!("{} variants, one dot each", rb.results.iter().filter(|v| v.value.is_some()).count()));
    painter.text(rect.center_bottom() + vec2(0.0, -5.0), Align2::CENTER_BOTTOM, middle, FontId::proportional(11.5), p.text_muted);
    r
}

/// The whole trust card. Returns true when the user asks for the robustness test.
#[allow(clippy::too_many_arguments)]
pub fn trust_ui(
    ui: &mut egui::Ui,
    card: &TrustCard,
    robustness: Option<&RobustnessReport>,
    title: &str,
    statement: Option<&str>,
    can_test: bool,
    dark: bool,
    level: HelpLevel,
    focus: &mut HelpFocus,
) -> bool {
    let p = theme::palette(dark);
    let mut test = false;
    // the value and the verdict
    let head = egui::Frame::new().fill(p.bg_pane_alt).corner_radius(CornerRadius::same(10)).inner_margin(egui::Margin::symmetric(18, 12)).show(ui, |ui| {
        ui.set_width(ui.available_width());
        ui.horizontal(|ui| {
            ui.vertical(|ui| {
                match (&card.refused, card.value) {
                    (Some(_), _) => {
                        ui.label(RichText::new(title).size(13.0).color(p.text_weak));
                        ui.label(theme::semibold("no value", 30.0).color(p.danger));
                    }
                    (None, Some(v)) => {
                        ui.label(RichText::new(title).size(13.0).color(p.text_weak));
                        ui.label(theme::semibold(with_unit(fmt_num(v), &card.unit), 30.0));
                    }
                    (None, None) => {
                        ui.label(theme::semibold("No main result", 22.0).color(p.text_weak));
                        let why = match &card.missing {
                            Some(why) => format!("It should come from {why}."),
                            None => "No step of this pipeline measures something, or the step of the main result is switched off. Add one, or choose another main result in the Inspector.".to_string(),
                        };
                        ui.add(egui::Label::new(RichText::new(why).size(13.0).color(p.text_weak)).wrap());
                    }
                };
            });
            if card.refused.is_none() && card.value.is_none() {
                return;
            }
            ui.with_layout(egui::Layout::right_to_left(egui::Align::Center), |ui| {
                // the pill speaks about the conclusion when there is one, else about the number itself
                let stability = robustness.and_then(|rb| rb.stability.as_ref());
                let (text, color) = match (card.refused.is_some(), stability) {
                    (true, _) => ("REFUSED".to_string(), p.danger),
                    (false, Some(s)) => (format!("CONCLUSION {}", s.verdict.label().to_uppercase()), verdict_color(s.verdict, &p)),
                    (false, None) => (card.verdict_text().to_uppercase(), verdict_color(card.verdict, &p)),
                };
                attach_plain(theme::big_pill(ui, &text, color), "control.trust_bar", level, focus);
            });
        });
        if let Some(reason) = &card.refused {
            ui.add(egui::Label::new(RichText::new(reason).color(p.danger)).wrap());
        }
    });
    crate::tour::mark(ui.ctx(), || "trust-value".into(), head.response.rect);
    ui.add_space(8.0);

    // tiles
    let gap = 8.0;
    let mut tiles: Vec<(&str, String, String, Color32, Option<f32>, &str)> = Vec::new();
    if let Some(k) = card.kept_pct {
        let color = if k >= 80.0 {
            p.success
        } else if k >= 50.0 {
            p.warning
        } else {
            p.danger
        };
        tiles.push(("Data kept", with_unit(fmt_num(k), "%"), String::new(), color, Some(k as f32 / 100.0), "control.quality_strip"));
    }
    if let Some(c) = card.corrected_pct {
        let color = if c <= 5.0 { p.success } else { p.warning };
        tiles.push(("Beats corrected", with_unit(fmt_num(c), "%"), "5% is a common limit".into(), color, None, "hrv.clean"));
    }
    let worst = if card.n_blocks > 0 {
        p.danger
    } else if card.n_warnings > 0 {
        p.warning
    } else {
        p.success
    };
    let broken = match (card.n_blocks, card.n_warnings) {
        (0, 0) => "all passed".to_string(),
        (0, warnings) => count(warnings, "warning"),
        (blocks, 0) => format!("{blocks} blocked"),
        (blocks, warnings) => format!("{blocks} blocked, {warnings} warn"),
    };
    tiles.push(("Validity rules", broken, count(card.n_notes, "note"), worst, None, "control.findings"));
    match card.range {
        Some((lo, hi)) => {
            // how far the number itself moves, whatever the conclusion says
            let moves = card.value.filter(|v| *v != 0.0).map(|v| 100.0 * ((hi - v).abs().max((v - lo).abs())) / v.abs());
            let color = match moves {
                Some(m) if m <= 10.0 => p.success,
                Some(m) if m <= 30.0 => p.warning,
                Some(_) => p.danger,
                None => p.text,
            };
            let note = moves.map(|m| format!("moves by up to {}%", fmt_num(m.round()))).unwrap_or_else(|| format!("{} variants", card.n_variants));
            tiles.push(("Range over other settings", format!("{} to {}", fmt_num(lo), fmt_num(hi)), note, color, None, "control.robustness"));
        }
        None if card.value.is_some() => {
            tiles.push(("Range over other settings", "not tested".into(), "run the robustness test".into(), p.text_muted, None, "control.robustness"))
        }
        None => {}
    }
    if let Some(s) = &card.sync {
        tiles.push(("Timing error", format!("{} ms", fmt_num(1000.0 * s.uncertainty_s)), s.method.clone(), p.accent, None, "control.sync_panel"));
    }
    let mut per_row = ((ui.available_width() + gap) / (170.0 + gap)).floor().clamp(1.0, tiles.len() as f32) as usize;
    // no tile stands alone in the last row
    while per_row > 2 && tiles.len() % per_row == 1 {
        per_row -= 1;
    }
    let width = (ui.available_width() - gap * (per_row as f32 - 1.0)) / per_row as f32;
    for row in tiles.chunks(per_row) {
        ui.horizontal(|ui| {
            ui.spacing_mut().item_spacing.x = gap;
            for (name, value, note, color, share, help) in row {
                let r = tile(ui, width, name, value, note, *color, *share, &p);
                crate::tour::mark(ui.ctx(), || format!("tile:{}", name.split(' ').next().unwrap_or("").to_lowercase()), r.rect);
                attach_plain(r, help, level, focus);
            }
        });
    }
    ui.add_space(4.0);

    // the robustness test
    match robustness {
        Some(rb) => {
            theme::section(ui, "The same analysis with other defensible settings", dark);
            let r = variants_ui(ui, rb, &p);
            crate::tour::mark(ui.ctx(), || "variants".into(), r.rect);
            attach_plain(r, "control.robustness", level, focus);
            if let Some(st) = &rb.stability {
                ui.horizontal_wrapped(|ui| {
                    theme::pill(ui, st.verdict.label(), verdict_color(st.verdict, &p), Color32::WHITE);
                    let r = ui.label(format!("\"{}\" holds in {} of {} variants.", statement.unwrap_or(&st.statement), st.holds_in, st.out_of));
                    crate::tour::mark(ui.ctx(), || "conclusion".into(), r.rect);
                    attach_plain(r, "control.conclusion", level, focus);
                });
            }
            let strongest = rb.sensitivity.iter().map(|s| s.max_abs_change).fold(0.0, f64::max);
            if strongest > 0.0 {
                theme::section(ui, "Settings that move the result most", dark);
                let start = ui.cursor().min;
                for s in rb.sensitivity.iter().filter(|s| s.max_abs_change > 0.0).take(6) {
                    ui.horizontal(|ui| {
                        let (r, response) = ui.allocate_exact_size(vec2(ui.available_width(), 20.0), Sense::hover());
                        ui.painter().text(
                            r.left_center(),
                            Align2::LEFT_CENTER,
                            format!("{}, {}", s.step, s.param.replace('_', " ")),
                            FontId::proportional(12.5),
                            p.text,
                        );
                        let bar =
                            Rect::from_min_max(pos2(r.min.x + 200.0f32.min(0.4 * r.width()), r.min.y + 5.0), pos2(r.max.x - 130.0, r.max.y - 5.0));
                        ui.painter().rect_filled(bar, CornerRadius::same(3), p.border);
                        ui.painter().rect_filled(
                            Rect::from_min_size(bar.min, vec2(bar.width() * (s.max_abs_change / strongest) as f32, bar.height())),
                            CornerRadius::same(3),
                            p.accent,
                        );
                        ui.painter().text(
                            r.right_center(),
                            Align2::RIGHT_CENTER,
                            format!("up to {} ({}%)", with_unit(fmt_num(s.max_abs_change), &rb.unit), fmt_num(s.max_rel_change_pct)),
                            FontId::proportional(11.5),
                            p.text_weak,
                        );
                        attach_plain(response, "control.robustness", level, focus);
                    });
                }
                let end = ui.cursor().min;
                crate::tour::mark(ui.ctx(), || "sensitivity".into(), Rect::from_min_max(start, pos2(start.x + ui.available_width(), end.y)));
            }
            let r = egui::CollapsingHeader::new("All variants").show(ui, |ui| {
                for v in &rb.results {
                    ui.label(
                        RichText::new(format!(
                            "{}: {}",
                            v.label,
                            v.value
                                .map(|x| with_unit(fmt_num(x), &rb.unit))
                                .unwrap_or_else(|| format!("refused ({})", v.refused.clone().unwrap_or_default()))
                        ))
                        .small(),
                    );
                }
            });
            attach_plain(r.header_response, "control.robustness", level, focus);
        }
        None if card.value.is_some() => {
            ui.horizontal_wrapped(|ui| {
                let r = theme::primary_button(ui, Icon::Sliders, "Test the robustness", can_test, dark);
                test = attach_plain(r, "control.robustness", level, focus).clicked();
                ui.label(RichText::new("Would other sensible settings give the same answer?").color(p.text_weak));
            });
        }
        None => {}
    }

    // what the rules found, the serious things first
    if !card.findings.is_empty() {
        theme::section(ui, "What the rules found", dark);
        let mut sorted: Vec<&Finding> = card.findings.iter().collect();
        sorted.sort_by_key(|f| match f.severity {
            Severity::Block => 0,
            Severity::Warn => 1,
            Severity::Note => 2,
        });
        for f in sorted {
            finding_ui(ui, f, dark, level, focus);
        }
    }
    test
}

// ---------------------------------------------------------------------------------- Markdown

/// One block of a report.
pub enum Block {
    Heading(usize, String),
    Text(String),
    Item(String),
    Table(Vec<Vec<String>>),
    Code(String),
}

/// The part of Markdown that the reports use: headings, lists, tables, code and inline marks.
pub fn parse_markdown(text: &str) -> Vec<Block> {
    let mut out = Vec::new();
    let mut code: Option<String> = None;
    for line in text.lines() {
        if line.trim_start().starts_with("```") {
            match code.take() {
                Some(c) => out.push(Block::Code(c)),
                None => code = Some(String::new()),
            }
            continue;
        }
        if let Some(c) = &mut code {
            c.push_str(line);
            c.push('\n');
            continue;
        }
        let t = line.trim();
        if t.is_empty() {
            continue;
        }
        let level = t.chars().take_while(|c| *c == '#').count();
        if level > 0 && t.chars().nth(level) == Some(' ') {
            out.push(Block::Heading(level, t[level + 1..].to_string()));
        } else if let Some(item) = t.strip_prefix("- ").or_else(|| t.strip_prefix("* ")) {
            out.push(Block::Item(item.to_string()));
        } else if t.starts_with('|') {
            let cells: Vec<String> = t.trim_matches('|').split('|').map(|c| c.trim().to_string()).collect();
            if cells.iter().all(|c| !c.is_empty() && c.chars().all(|x| matches!(x, '-' | ':'))) {
                continue;
            }
            match out.last_mut() {
                Some(Block::Table(rows)) if rows[0].len() == cells.len() => rows.push(cells),
                _ => out.push(Block::Table(vec![cells])),
            }
        } else {
            out.push(Block::Text(t.to_string()));
        }
    }
    out
}

/// `**bold**`, `_soft_` or `*soft*`, and `` `code` `` inside a line.
fn inline(text: &str, size: f32, color: Color32, p: &Palette) -> LayoutJob {
    let plain = TextFormat::simple(FontId::proportional(size), color);
    let bold = TextFormat::simple(FontId::new(size, FontFamily::Name(theme::SEMIBOLD.into())), p.text);
    let soft = TextFormat::simple(FontId::proportional(size), p.text_weak);
    let code = TextFormat { background: p.bg_input, ..TextFormat::simple(FontId::monospace(size - 1.0), p.text) };
    let mut job = LayoutJob::default();
    let mut rest = text;
    let mut before = ' ';
    while !rest.is_empty() {
        let open = |mark: &str| rest.strip_prefix(mark).and_then(|r| r.find(mark).filter(|n| *n > 0).map(|n| (&r[..n], &r[n + mark.len()..])));
        let hit = if let Some(h) = open("**") {
            Some((h, &bold))
        } else if let Some(h) = open("`") {
            Some((h, &code))
        } else if !before.is_alphanumeric() {
            open("_").or_else(|| open("*")).filter(|h| !h.1.starts_with(|c: char| c.is_alphanumeric())).map(|h| (h, &soft))
        } else {
            None
        };
        match hit {
            Some(((inside, after), format)) => {
                job.append(inside, 0.0, format.clone());
                before = ' ';
                rest = after;
            }
            None => {
                let c = rest.chars().next().unwrap();
                let mut n = c.len_utf8();
                before = c;
                // take plain characters in one go
                while let Some(d) = rest[n..].chars().next().filter(|d| !matches!(d, '*' | '`' | '_')) {
                    before = d;
                    n += d.len_utf8();
                }
                job.append(&rest[..n], 0.0, plain.clone());
                rest = &rest[n..];
            }
        }
    }
    job
}

/// The report as laid-out text. `jump` is a chapter that was just chosen: it scrolls to the top.
pub fn markdown_ui(ui: &mut egui::Ui, blocks: &[Block], dark: bool, jump: Option<&str>) {
    let p = theme::palette(dark);
    ui.set_max_width(ui.available_width().min(980.0));
    for b in blocks {
        match b {
            Block::Heading(1, t) => {
                ui.label(theme::semibold(t, 21.0));
                ui.add_space(2.0);
            }
            Block::Heading(2, t) => {
                ui.add_space(10.0);
                let r = ui.label(theme::semibold(t, 16.0).color(p.accent));
                if jump == Some(t.as_str()) {
                    r.scroll_to_me(Some(egui::Align::TOP));
                }
                let y = ui.cursor().min.y;
                ui.painter().hline(ui.max_rect().x_range(), y, Stroke::new(1.0, p.border));
                ui.add_space(4.0);
            }
            Block::Heading(_, t) => {
                ui.add_space(6.0);
                ui.label(theme::semibold(t, 14.0));
            }
            Block::Text(t) => {
                ui.add(egui::Label::new(inline(t, 13.5, p.text, &p)).wrap());
            }
            Block::Item(t) => {
                ui.horizontal_top(|ui| {
                    ui.add_space(6.0);
                    ui.label(RichText::new("\u{2022}").color(p.accent));
                    ui.add(egui::Label::new(inline(t, 13.5, p.text, &p)).wrap());
                });
            }
            Block::Code(t) => {
                egui::Frame::new().fill(p.bg_input).corner_radius(CornerRadius::same(6)).inner_margin(egui::Margin::same(10)).show(ui, |ui| {
                    ui.add(egui::Label::new(RichText::new(t).monospace().size(12.0)).wrap());
                });
            }
            Block::Table(rows) => {
                let columns = rows[0].len();
                // widths follow the longest text of each column, within limits
                let need: Vec<f32> = (0..columns).map(|c| rows.iter().map(|r| r[c].chars().count()).max().unwrap_or(1).clamp(6, 70) as f32).collect();
                let total: f32 = need.iter().sum();
                let room = ui.available_width() - 12.0 * columns as f32;
                let widths: Vec<f32> = need.iter().map(|n| (n * 7.4).min(room * n / total * 1.4).max(40.0)).collect();
                for (i, row) in rows.iter().enumerate() {
                    let r = egui::Frame::new()
                        .fill(if i == 0 {
                            p.bg_pane_alt
                        } else if i % 2 == 0 {
                            p.bg_pane_alt.gamma_multiply(0.45)
                        } else {
                            Color32::TRANSPARENT
                        })
                        .inner_margin(egui::Margin::symmetric(8, 3))
                        .show(ui, |ui| {
                            ui.horizontal_top(|ui| {
                                for (cell, w) in row.iter().zip(&widths) {
                                    ui.vertical(|ui| {
                                        ui.set_width(*w);
                                        let job = if i == 0 {
                                            LayoutJob::single_section(
                                                cell.clone(),
                                                TextFormat::simple(FontId::new(12.5, FontFamily::Name(theme::SEMIBOLD.into())), p.text_weak),
                                            )
                                        } else {
                                            inline(cell, 13.0, p.text, &p)
                                        };
                                        ui.add(egui::Label::new(job).wrap());
                                    });
                                }
                            });
                        });
                    let _ = r;
                }
                ui.add_space(6.0);
            }
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn markdown_blocks_and_marks() {
        let b = parse_markdown("# T\n\ntext\n- a\n\n| x | y |\n|---|:--|\n| 1 | 2 |\n```\ncode\n```");
        assert!(matches!(&b[0], Block::Heading(1, t) if t == "T"));
        assert!(matches!(&b[2], Block::Item(t) if t == "a"));
        assert!(matches!(&b[3], Block::Table(r) if r.len() == 2 && r[1] == ["1", "2"]));
        assert!(matches!(&b[4], Block::Code(t) if t == "code\n"));
        let p = theme::palette(true);
        let job = inline("**Note** kept_pct is `x_y`, _soft words_.", 13.0, p.text, &p);
        assert_eq!(job.text, "Note kept_pct is x_y, soft words.");
        assert_eq!(job.sections.len(), 6);
    }
}
