//! A small software rasteriser for the meshes of the interface. It follows the shader of the
//! program's own renderer: vertex colour times texture, premultiplied alpha, blending in gamma
//! space. No graphics card and no window are needed, and every run gives the same pixels.

use egui::epaint::{ImageData, Primitive, Vertex};
use egui::{ClippedPrimitive, Color32, TextureFilter, TextureId, TexturesDelta, Vec2};
use std::collections::HashMap;

struct Texture {
    size: [usize; 2],
    pixels: Vec<Color32>,
    nearest: bool,
}

#[derive(Default)]
pub struct Textures(HashMap<TextureId, Texture>);

impl Textures {
    /// Take over new and changed textures; returns the ids to free after painting.
    pub fn apply(&mut self, mut delta: TexturesDelta) -> Vec<TextureId> {
        for (id, changes) in delta.set.drain() {
            for change in changes {
                let ImageData::Color(image) = &change.image;
                let [w, h] = image.resolution();
                match change.pos {
                    None => {
                        let nearest = change.options.magnification == TextureFilter::Nearest;
                        self.0.insert(id, Texture { size: [w, h], pixels: image.pixels().to_vec(), nearest });
                    }
                    Some([x0, y0]) => {
                        if let Some(t) = self.0.get_mut(&id) {
                            for y in 0..h {
                                let to = (y0 + y) * t.size[0] + x0;
                                t.pixels[to..to + w].copy_from_slice(&image.pixels()[y * w..(y + 1) * w]);
                            }
                        }
                    }
                }
            }
        }
        delta.free.drain().collect()
    }

    pub fn free(&mut self, ids: Vec<TextureId>) {
        for id in ids {
            self.0.remove(&id);
        }
    }
}

/// An opaque picture; pixels are 0xAABBGGRR so that `to_le_bytes` gives R, G, B, A.
#[derive(Clone)]
pub struct Canvas {
    pub w: usize,
    pub h: usize,
    pub px: Vec<u32>,
}

#[inline]
fn pack(c: [u8; 4]) -> u32 {
    u32::from_le_bytes(c)
}

#[inline]
fn over(dst: u32, src: [f32; 4]) -> u32 {
    let d = dst.to_le_bytes();
    let keep = 1.0 - src[3] / 255.0;
    let f = |i: usize| (src[i] + d[i] as f32 * keep + 0.5).clamp(0.0, 255.0) as u8;
    pack([f(0), f(1), f(2), 255])
}

#[derive(Clone, Copy)]
struct Clip {
    x0: i32,
    y0: i32,
    x1: i32,
    y1: i32,
}

impl Canvas {
    pub fn new(w: usize, h: usize, fill: [u8; 3]) -> Canvas {
        Canvas { w, h, px: vec![pack([fill[0], fill[1], fill[2], 255]); w * h] }
    }

    /// Paint meshes; a point `p` lands on the pixel position `p * scale + offset`.
    pub fn paint(&mut self, primitives: &[ClippedPrimitive], textures: &Textures, scale: f32, offset: Vec2) {
        for ClippedPrimitive { clip_rect, primitive } in primitives {
            let Primitive::Mesh(mesh) = primitive else { continue };
            let Some(texture) = textures.0.get(&mesh.texture_id) else { continue };
            let clip = Clip {
                x0: ((clip_rect.min.x * scale + offset.x).round() as i32).max(0),
                y0: ((clip_rect.min.y * scale + offset.y).round() as i32).max(0),
                x1: ((clip_rect.max.x.min(1.0e6) * scale + offset.x).round() as i32).min(self.w as i32),
                y1: ((clip_rect.max.y.min(1.0e6) * scale + offset.y).round() as i32).min(self.h as i32),
            };
            if clip.x0 >= clip.x1 || clip.y0 >= clip.y1 {
                continue;
            }
            for t in mesh.indices.chunks_exact(3) {
                let v = [&mesh.vertices[t[0] as usize], &mesh.vertices[t[1] as usize], &mesh.vertices[t[2] as usize]];
                self.triangle(v, texture, clip, scale, offset);
            }
        }
    }

    fn triangle(&mut self, v: [&Vertex; 3], texture: &Texture, clip: Clip, scale: f32, offset: Vec2) {
        let p = v.map(|v| (v.pos.x * scale + offset.x, v.pos.y * scale + offset.y));
        let (x_min, x_max) = (p[0].0.min(p[1].0).min(p[2].0), p[0].0.max(p[1].0).max(p[2].0));
        let (y_min, y_max) = (p[0].1.min(p[1].1).min(p[2].1), p[0].1.max(p[1].1).max(p[2].1));
        if x_max <= clip.x0 as f32 || x_min >= clip.x1 as f32 || y_max <= clip.y0 as f32 || y_min >= clip.y1 as f32 {
            return;
        }
        let area = (p[1].0 - p[0].0) * (p[2].1 - p[0].1) - (p[2].0 - p[0].0) * (p[1].1 - p[0].1);
        if area.abs() < 1.0e-6 || !area.is_finite() {
            return;
        }
        // rows and columns whose pixel centre lies inside; shared edges are never painted twice
        let mut o = [0usize, 1, 2];
        o.sort_by(|a, b| p[*a].1.total_cmp(&p[*b].1).then(p[*a].0.total_cmp(&p[*b].0)));
        let (a, b, c) = (p[o[0]], p[o[1]], p[o[2]]);
        let edge = |p: (f32, f32), q: (f32, f32), y: f32| p.0 + (y - p.1) * ((q.0 - p.0) / (q.1 - p.1));
        let first = ((a.1 - 0.5).ceil() as i32).max(clip.y0);
        let last = ((c.1 - 0.5).ceil() as i32).min(clip.y1);
        let same_uv = v[0].uv == v[1].uv && v[0].uv == v[2].uv;
        let same_color = v[0].color == v[1].color && v[0].color == v[2].color;
        let gradient = |f: [f32; 3]| {
            let dx = ((f[1] - f[0]) * (p[2].1 - p[0].1) - (f[2] - f[0]) * (p[1].1 - p[0].1)) / area;
            let dy = ((f[2] - f[0]) * (p[1].0 - p[0].0) - (f[1] - f[0]) * (p[2].0 - p[0].0)) / area;
            (f[0], dx, dy)
        };
        let color = v.map(|v| v.color.to_array().map(|c| c as f32));
        let shade: [(f32, f32, f32); 4] = std::array::from_fn(|i| gradient([color[0][i], color[1][i], color[2][i]]));
        let u = gradient([v[0].uv.x, v[1].uv.x, v[2].uv.x]);
        let w = gradient([v[0].uv.y, v[1].uv.y, v[2].uv.y]);
        let flat = if same_uv { texture.sample(v[0].uv.x, v[0].uv.y) } else { [255.0; 4] };
        for y in first..last {
            let yc = y as f32 + 0.5;
            let long = edge(a, c, yc);
            let short = if yc < b.1 { edge(a, b, yc) } else { edge(b, c, yc) };
            let (l, r) = if long < short { (long, short) } else { (short, long) };
            let from = ((l - 0.5).ceil() as i32).max(clip.x0);
            let to = ((r - 0.5).ceil() as i32).min(clip.x1);
            if from >= to {
                continue;
            }
            let row = y as usize * self.w;
            let line = &mut self.px[row + from as usize..row + to as usize];
            let (dx, dy) = (from as f32 + 0.5 - p[0].0, yc - p[0].1);
            let start = |g: (f32, f32, f32)| g.0 + dx * g.1 + dy * g.2;
            if same_uv && same_color {
                let s: [f32; 4] = std::array::from_fn(|i| color[0][i] * flat[i] / 255.0);
                if s[3] >= 254.5 {
                    line.fill(pack([s[0] as u8, s[1] as u8, s[2] as u8, 255]));
                } else if s[3] > 0.0 || s[0] + s[1] + s[2] > 0.0 {
                    for d in line {
                        *d = over(*d, s);
                    }
                }
            } else if same_uv {
                let mut s: [f32; 4] = std::array::from_fn(|i| start(shade[i]) * flat[i] / 255.0);
                let step: [f32; 4] = std::array::from_fn(|i| shade[i].1 * flat[i] / 255.0);
                for d in line {
                    *d = over(*d, s.map(|x| x.clamp(0.0, 255.0)));
                    for i in 0..4 {
                        s[i] += step[i];
                    }
                }
            } else {
                let mut s: [f32; 4] = std::array::from_fn(|i| start(shade[i]));
                let (mut tu, mut tw) = (start(u), start(w));
                for d in line {
                    let t = texture.sample(tu, tw);
                    if t[3] > 0.0 || t[0] > 0.0 {
                        *d = over(*d, std::array::from_fn(|i| (s[i] * t[i] / 255.0).clamp(0.0, 255.0)));
                    }
                    tu += u.1;
                    tw += w.1;
                    if !same_color {
                        for i in 0..4 {
                            s[i] += shade[i].1;
                        }
                    }
                }
            }
        }
    }

    /// Average every 2 x 2 pixels into `to` at (x0, y0).
    pub fn halve_into(&self, to: &mut Canvas, x0: usize, y0: usize) {
        for y in 0..self.h / 2 {
            let top = &self.px[2 * y * self.w..(2 * y + 1) * self.w];
            let bottom = &self.px[(2 * y + 1) * self.w..(2 * y + 2) * self.w];
            let row = (y0 + y) * to.w + x0;
            for (x, d) in to.px[row..row + self.w / 2].iter_mut().enumerate() {
                *d = average4(top[2 * x], top[2 * x + 1], bottom[2 * x], bottom[2 * x + 1]);
            }
        }
    }

    pub fn halved(&self) -> Canvas {
        let mut out = Canvas::new(self.w / 2, self.h / 2, [0; 3]);
        self.halve_into(&mut out, 0, 0);
        out
    }

    pub fn png(&self) -> Vec<u8> {
        self.png_at(0.0)
    }

    /// The same with its size on paper: so many dots per inch.
    pub fn png_at(&self, dots_per_inch: f32) -> Vec<u8> {
        let mut out = Vec::new();
        let mut e = png::Encoder::new(&mut out, self.w as u32, self.h as u32);
        e.set_color(png::ColorType::Rgb);
        e.set_depth(png::BitDepth::Eight);
        if dots_per_inch > 0.0 {
            let per_metre = (dots_per_inch / 0.0254).round() as u32;
            e.set_pixel_dims(Some(png::PixelDimensions { xppu: per_metre, yppu: per_metre, unit: png::Unit::Meter }));
        }
        let rgb: Vec<u8> = self.px.iter().flat_map(|p| p.to_le_bytes().into_iter().take(3)).collect();
        let mut w = e.write_header().expect("png header");
        w.write_image_data(&rgb).expect("png data");
        w.finish().expect("png end");
        out
    }
}

#[inline]
fn average4(a: u32, b: u32, c: u32, d: u32) -> u32 {
    // two channels at a time, with rounding
    let mask = 0x00FF_00FF;
    let rb = (a & mask) + (b & mask) + (c & mask) + (d & mask) + 0x0002_0002;
    let ga = ((a >> 8) & mask) + ((b >> 8) & mask) + ((c >> 8) & mask) + ((d >> 8) & mask) + 0x0002_0002;
    ((rb >> 2) & mask) | (((ga >> 2) & mask) << 8)
}

impl Texture {
    #[inline]
    fn sample(&self, u: f32, v: f32) -> [f32; 4] {
        let (w, h) = (self.size[0] as i32, self.size[1] as i32);
        let get = |x: i32, y: i32| self.pixels[(y.clamp(0, h - 1) * w + x.clamp(0, w - 1)) as usize].to_array();
        if self.nearest {
            return get((u * w as f32).floor() as i32, (v * h as f32).floor() as i32).map(|c| c as f32);
        }
        let (x, y) = (u * w as f32 - 0.5, v * h as f32 - 0.5);
        let (x0, y0) = (x.floor(), y.floor());
        let (fx, fy) = (x - x0, y - y0);
        let (x0, y0) = (x0 as i32, y0 as i32);
        let (a, b, c, d) = (get(x0, y0), get(x0 + 1, y0), get(x0, y0 + 1), get(x0 + 1, y0 + 1));
        std::array::from_fn(|i| {
            let top = a[i] as f32 + (b[i] as f32 - a[i] as f32) * fx;
            let bottom = c[i] as f32 + (d[i] as f32 - c[i] as f32) * fx;
            top + (bottom - top) * fy
        })
    }
}

/// A quick fingerprint of what would be painted, to skip frames that did not change.
pub fn fingerprint(primitives: &[ClippedPrimitive]) -> u64 {
    let mut h: u64 = 0xcbf2_9ce4_8422_2325;
    let mut mix = |x: u32| h = (h ^ x as u64).wrapping_mul(0x0000_0100_0000_01b3).rotate_left(23);
    for p in primitives {
        for x in [p.clip_rect.min.x, p.clip_rect.min.y, p.clip_rect.max.x, p.clip_rect.max.y] {
            mix(x.to_bits());
        }
        if let Primitive::Mesh(m) = &p.primitive {
            mix(m.indices.len() as u32);
            for v in &m.vertices {
                mix(v.pos.x.to_bits());
                mix(v.pos.y.to_bits());
                mix(v.uv.x.to_bits() ^ v.uv.y.to_bits().rotate_left(11));
                mix(u32::from_le_bytes(v.color.to_array()));
            }
        }
    }
    h
}

#[cfg(test)]
mod tests {
    use super::*;
    use egui::{Pos2, Rect, epaint::Mesh, pos2, vec2};

    fn textures() -> Textures {
        let mut t = Textures::default();
        t.0.insert(TextureId::default(), Texture { size: [1, 1], pixels: vec![Color32::WHITE], nearest: false });
        t
    }

    fn quad(rect: Rect, color: Color32) -> ClippedPrimitive {
        let mut m = Mesh::default();
        m.add_colored_rect(rect, color);
        for v in &mut m.vertices {
            v.uv = pos2(0.5, 0.5);
        }
        ClippedPrimitive { clip_rect: Rect::from_min_size(Pos2::ZERO, vec2(100.0, 100.0)), primitive: Primitive::Mesh(m) }
    }

    /// The two triangles of a translucent rectangle share a diagonal: no pixel is blended twice.
    #[test]
    fn shared_edges_are_painted_once() {
        let mut c = Canvas::new(40, 40, [0, 0, 0]);
        c.paint(&[quad(Rect::from_min_size(pos2(3.0, 5.0), vec2(20.0, 13.0)), Color32::from_white_alpha(100))], &textures(), 1.0, Vec2::ZERO);
        let lit: Vec<u8> = c.px.iter().map(|p| p.to_le_bytes()[0]).filter(|v| *v > 0).collect();
        assert_eq!(lit.len(), 20 * 13);
        assert!(lit.iter().all(|v| *v == lit[0]), "{:?}", lit.iter().max());
    }

    #[test]
    fn halving_averages_pixels() {
        let mut c = Canvas::new(2, 2, [0, 0, 0]);
        c.px[0] = pack([200, 100, 40, 255]);
        assert_eq!(c.halved().px[0].to_le_bytes()[..3], [50, 25, 10]);
    }
}
