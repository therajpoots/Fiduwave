//! Puts a video frame together: the interface seen through a camera, the pointer, and a strip with
//! the chapter and the caption underneath, so the text never covers the program.

use egui::{Align2, Color32, CornerRadius, FontFamily, FontId, LayerId, Pos2, Rect, Stroke, Vec2, pos2, vec2};
use fiduwave_app::raster::{Canvas, Textures, fingerprint};
use fiduwave_app::tour::{Player, Stage, StageFrame, paint_marks};

/// Video size in pixels.
pub const WIDTH: usize = 1920;
pub const HEIGHT: usize = 1080;
/// Height of the interface part; the rest is the caption strip.
pub const VIEW_H: usize = 960;
/// Size of the interface in points (2 : 1, like the view).
pub const APP: Vec2 = Vec2::new(1440.0, 720.0);
/// The view is painted twice as large and averaged down: smooth edges at every zoom.
const OVER: usize = 2;
pub const OVERLAY_SCALE: f32 = 1.5;

const STRIP: Color32 = Color32::from_rgb(15, 17, 23);
const ACCENT: Color32 = Color32::from_rgb(82, 139, 255);
const TEXT: Color32 = Color32::from_rgb(238, 241, 248);
const WEAK: Color32 = Color32::from_rgb(150, 158, 178);

/// What lies on top of the interface.
#[derive(Clone, Copy, PartialEq)]
pub enum Card {
    None,
    /// The title card; the value fades it out (1 to 0).
    Title(f32),
}

/// The words under the picture.
pub struct Words<'a> {
    pub tour: &'a fiduwave_tour::Tour,
    pub chapter: &'a str,
    pub caption: &'a str,
    /// Seconds since the caption changed.
    pub age: f64,
    pub number: usize,
    pub count: usize,
    pub progress: f32,
}

impl<'a> Words<'a> {
    fn of(p: &'a Player) -> Words<'a> {
        Words {
            tour: &p.tour,
            chapter: &p.chapter,
            caption: &p.caption,
            age: p.now - p.log.last().map(|l| l.0).unwrap_or(0.0),
            number: p.caption_number,
            count: p.caption_count,
            progress: p.progress(),
        }
    }
}

pub struct Studio {
    pub stage: Stage,
    textures: Textures,
    overlay: egui::Context,
    overlay_textures: Textures,
    big: Canvas,
    view: Canvas,
    seen: Option<(u64, Rect)>,
    pub frame: Canvas,
}

fn semibold(size: f32) -> FontId {
    FontId::new(size, FontFamily::Name("semibold".into()))
}

impl Studio {
    pub fn new() -> Studio {
        let stage = Stage::new(APP, OVER as f32 * WIDTH as f32 / APP.x);
        let overlay = egui::Context::default();
        fiduwave_app::prepare_fonts(&overlay);
        Studio {
            stage,
            textures: Textures::default(),
            overlay,
            overlay_textures: Textures::default(),
            big: Canvas::new(WIDTH * OVER, VIEW_H * OVER, [16, 18, 24]),
            view: Canvas::new(WIDTH, HEIGHT, [15, 17, 23]),
            seen: None,
            frame: Canvas::new(WIDTH, HEIGHT, [15, 17, 23]),
        }
    }

    /// Paint the interface as the camera sees it (skipped when nothing changed).
    fn paint_view(&mut self, frame: StageFrame, camera: Rect) {
        let free = self.textures.apply(frame.textures);
        let state = (fingerprint(&frame.primitives), camera);
        if self.seen != Some(state) {
            let scale = (WIDTH * OVER) as f32 / camera.width();
            self.big.paint(&frame.primitives, &self.textures, scale, -camera.min.to_vec2() * scale);
            self.big.halve_into(&mut self.view, 0, 0);
            self.seen = Some(state);
        }
        self.textures.free(free);
    }

    /// Compose one frame; `cut` shows that waiting time was left out.
    pub fn compose(&mut self, frame: StageFrame, card: Card, cut: bool) {
        let camera = self.stage.player().map(|p| p.camera).unwrap_or(Rect::from_min_size(Pos2::ZERO, APP));
        self.paint_view(frame, camera);
        self.frame.px.copy_from_slice(&self.view.px);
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
        let overlay = self.overlay.clone();
        let player = self.stage.player();
        let mut output = overlay.run_ui(raw, |ui| {
            let painter = ui.ctx().layer_painter(LayerId::background());
            let view = Rect::from_min_size(Pos2::ZERO, vec2(size.x, VIEW_H as f32 / OVERLAY_SCALE));
            if let Some(p) = player {
                if card == Card::None {
                    let k = view.width() / camera.width();
                    let to_view = |q: Pos2| ((q - camera.min) * k).to_pos2();
                    paint_marks(&painter.with_clip_rect(view), p, &to_view, 1.15);
                    if let Some((keys, since)) = &p.badge {
                        paint_badge(&painter, view, keys, ((p.now - since) * 6.0).min(1.0) as f32);
                    }
                }
                if cut {
                    let at = view.right_top() + vec2(-16.0, 14.0);
                    let g = painter.layout_no_wrap("waiting time cut".into(), FontId::proportional(13.0), TEXT);
                    let r = Rect::from_min_size(at - vec2(g.size().x + 20.0, 0.0), g.size() + vec2(20.0, 8.0));
                    painter.rect_filled(r, CornerRadius::same(12), Color32::from_black_alpha(190));
                    painter.galley(r.min + vec2(10.0, 4.0), g, TEXT);
                }
                let words = Words::of(p);
                paint_strip(&painter, Rect::from_min_max(view.left_bottom(), size.to_pos2()), &words);
                if let Card::Title(alpha) = card {
                    paint_title(&painter, Rect::from_min_size(Pos2::ZERO, size), words.tour, alpha);
                }
            }
        });
        let primitives = overlay.tessellate(std::mem::take(&mut output.shapes), output.pixels_per_point);
        let free = self.overlay_textures.apply(std::mem::take(&mut output.textures_delta));
        self.frame.paint(&primitives, &self.overlay_textures, OVERLAY_SCALE, Vec2::ZERO);
        self.overlay_textures.free(free);
    }
}

fn paint_badge(painter: &egui::Painter, view: Rect, keys: &str, alpha: f32) {
    let g = painter.layout_no_wrap(keys.replace('+', "  +  "), semibold(24.0), TEXT.gamma_multiply(alpha));
    let r = Rect::from_center_size(pos2(view.center().x, view.max.y - 52.0), g.size() + vec2(44.0, 22.0));
    painter.rect_filled(r, CornerRadius::same(12), Color32::from_black_alpha((215.0 * alpha) as u8));
    painter.rect_stroke(r, CornerRadius::same(12), Stroke::new(1.5, WEAK.gamma_multiply(alpha)), egui::StrokeKind::Inside);
    painter.galley(r.min + vec2(22.0, 11.0), g, TEXT);
}

/// A heartbeat line as the mark of the program.
fn paint_logo(painter: &egui::Painter, at: Pos2, size: f32, color: Color32) {
    let points = [
        (0.0, 0.5),
        (0.22, 0.5),
        (0.3, 0.36),
        (0.38, 0.5),
        (0.46, 0.5),
        (0.53, 0.02),
        (0.62, 0.98),
        (0.69, 0.5),
        (0.78, 0.5),
        (0.85, 0.4),
        (0.92, 0.5),
        (1.1, 0.5),
    ];
    let line: Vec<Pos2> = points.iter().map(|(x, y)| at + vec2(x * size, (y - 0.5) * size)).collect();
    painter.add(egui::Shape::line(line, Stroke::new(size * 0.085, color)));
}

pub fn paint_strip(painter: &egui::Painter, r: Rect, p: &Words) {
    painter.rect_filled(r, 0.0, STRIP);
    painter.rect_filled(Rect::from_min_size(r.min, vec2(r.width(), 2.5)), 0.0, Color32::from_rgb(38, 42, 54));
    painter.rect_filled(Rect::from_min_size(r.min, vec2(r.width() * p.progress, 2.5)), 0.0, ACCENT);
    let left = r.min.x + 26.0;
    let right = r.max.x - 26.0;
    let age = (p.age * 5.0).clamp(0.0, 1.0) as f32;
    let chapter = if p.chapter.is_empty() { &p.tour.title } else { p.chapter };
    let text_width = right - left - 170.0;
    let caption = painter.layout(p.caption.to_string(), FontId::proportional(18.5), TEXT.gamma_multiply(0.25 + 0.75 * age), text_width);
    let top = r.min.y + if caption.rows.len() > 1 { 9.0 } else { 17.0 };
    painter.text(pos2(left, top), Align2::LEFT_TOP, chapter.to_uppercase(), semibold(11.5), ACCENT);
    painter.galley(pos2(left, top + 17.0), caption, TEXT);
    paint_logo(painter, pos2(right - 104.0, r.min.y + 30.0), 22.0, ACCENT);
    painter.text(pos2(right, r.min.y + 30.0), Align2::RIGHT_CENTER, "Fiduwave", semibold(15.5), TEXT);
    if p.count > 1 && p.number > 0 {
        painter.text(
            pos2(right, r.min.y + 54.0),
            Align2::RIGHT_CENTER,
            format!("step {} of {}", p.number, p.count),
            FontId::proportional(12.5),
            WEAK,
        );
    }
}

pub fn paint_title(painter: &egui::Painter, r: Rect, tour: &fiduwave_tour::Tour, alpha: f32) {
    let fade = |c: Color32| c.gamma_multiply(alpha);
    painter.rect_filled(r, 0.0, Color32::from_rgba_unmultiplied(11, 13, 19, (238.0 * alpha) as u8));
    let x = r.min.x + 110.0;
    let width = r.width() - 220.0;
    let title = painter.layout(tour.title.clone(), semibold(44.0), fade(TEXT), width);
    let summary = painter.layout(tour.summary.clone(), FontId::proportional(22.0), fade(Color32::from_rgb(196, 203, 220)), width.min(860.0));
    let list = 30.0 * tour.learn.len() as f32;
    let height = 40.0 + title.size().y + 18.0 + summary.size().y + 34.0 + list;
    let mut y = r.center().y - height / 2.0;
    paint_logo(painter, pos2(x, y + 9.0), 30.0, fade(ACCENT));
    painter.text(
        pos2(x + 46.0, y + 9.0),
        Align2::LEFT_CENTER,
        format!("{}   {}", tour.group.to_uppercase(), tour.level),
        semibold(15.0),
        fade(ACCENT),
    );
    y += 40.0;
    let size = title.size().y;
    painter.galley(pos2(x, y), title, TEXT);
    y += size + 18.0;
    let size = summary.size().y;
    painter.galley(pos2(x, y), summary, TEXT);
    y += size + 34.0;
    for item in &tour.learn {
        painter.circle_filled(pos2(x + 5.0, y + 11.0), 3.5, fade(ACCENT));
        painter.text(pos2(x + 20.0, y + 11.0), Align2::LEFT_CENTER, item, FontId::proportional(17.5), fade(WEAK));
        y += 30.0;
    }
}
