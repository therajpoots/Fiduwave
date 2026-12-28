//! GIF files with one palette per frame. Only pixels that changed are stored, so a mostly still
//! interface gives small files, and most frames keep their exact colours.

use fiduwave_app::raster::Canvas;
use std::borrow::Cow;
use std::collections::HashMap;
use std::io::Write;

/// Channel difference below which a pixel counts as unchanged.
const TOLERANCE: i32 = 3;

pub struct GifWriter<W: Write> {
    encoder: gif::Encoder<W>,
    w: usize,
    h: usize,
    shown: Vec<u32>,
    pending: Option<gif::Frame<'static>>,
}

fn rgb(p: u32) -> [u8; 3] {
    let b = p.to_le_bytes();
    [b[0], b[1], b[2]]
}

fn differs(a: u32, b: u32) -> bool {
    a != b && rgb(a).iter().zip(rgb(b)).any(|(x, y)| (*x as i32 - y as i32).abs() > TOLERANCE)
}

/// Median cut on the colours of one frame, weighted by how often they occur.
fn quantise(colors: &HashMap<u32, u32>, max: usize) -> Vec<[u8; 3]> {
    let mut all: Vec<([u8; 3], u32)> = colors.iter().map(|(c, n)| (rgb(*c), *n)).collect();
    all.sort_unstable();
    if all.len() <= max {
        return all.into_iter().map(|(c, _)| c).collect();
    }
    let measure = |slice: &[([u8; 3], u32)]| -> (f64, usize) {
        let n: f64 = slice.iter().map(|c| (c.1 as f64).sqrt()).sum();
        let mut best = (0.0, 0);
        for ch in 0..3 {
            let mean = slice.iter().map(|c| c.0[ch] as f64 * (c.1 as f64).sqrt()).sum::<f64>() / n;
            let spread: f64 = slice.iter().map(|c| (c.0[ch] as f64 - mean).powi(2) * (c.1 as f64).sqrt()).sum();
            if spread > best.0 {
                best = (spread, ch);
            }
        }
        best
    };
    let mut boxes: Vec<(f64, usize, Vec<([u8; 3], u32)>)> = Vec::with_capacity(max);
    let (s, ch) = measure(&all);
    boxes.push((s, ch, all));
    while boxes.len() < max {
        let i = (0..boxes.len()).max_by(|a, b| boxes[*a].0.total_cmp(&boxes[*b].0)).unwrap();
        if boxes[i].0 <= 0.0 {
            break;
        }
        let (_, ch, mut list) = boxes.swap_remove(i);
        list.sort_unstable_by_key(|c| c.0[ch]);
        let half: f64 = list.iter().map(|c| (c.1 as f64).sqrt()).sum::<f64>() / 2.0;
        let mut sum = 0.0;
        let mut cut = 0;
        for (k, c) in list.iter().enumerate() {
            sum += (c.1 as f64).sqrt();
            if sum >= half {
                cut = k + 1;
                break;
            }
        }
        let cut = cut.clamp(1, list.len() - 1);
        let upper = list.split_off(cut);
        for part in [list, upper] {
            let (s, ch) = measure(&part);
            boxes.push((s, ch, part));
        }
    }
    boxes
        .iter()
        .map(|(_, _, list)| {
            let n: f64 = list.iter().map(|c| c.1 as f64).sum();
            std::array::from_fn(|i| (list.iter().map(|c| c.0[i] as f64 * c.1 as f64).sum::<f64>() / n).round() as u8)
        })
        .collect()
}

impl<W: Write> GifWriter<W> {
    pub fn new(out: W, w: usize, h: usize) -> Result<Self, gif::EncodingError> {
        let mut encoder = gif::Encoder::new(out, w as u16, h as u16, &[])?;
        encoder.set_repeat(gif::Repeat::Infinite)?;
        // transparent black is not a colour of the canvas, so the first frame is complete
        Ok(GifWriter { encoder, w, h, shown: vec![0; w * h], pending: None })
    }

    /// The last picture stays for another `delay` hundredths of a second.
    pub fn hold(&mut self, delay: u16) {
        if let Some(p) = &mut self.pending {
            p.delay = p.delay.saturating_add(delay);
        }
    }

    /// Add a picture of at most `colours` colours that is shown for `delay` hundredths of a second.
    pub fn push(&mut self, c: &Canvas, delay: u16, colours: usize) -> Result<(), gif::EncodingError> {
        let first = self.pending.is_none();
        let (mut x0, mut y0, mut x1, mut y1) = (self.w, self.h, 0, 0);
        for y in 0..self.h {
            let row = y * self.w..(y + 1) * self.w;
            if !first && self.shown[row.clone()] == c.px[row.clone()] {
                continue;
            }
            for x in 0..self.w {
                if first || differs(self.shown[row.start + x], c.px[row.start + x]) {
                    (x0, y0, x1, y1) = (x0.min(x), y0.min(y), x1.max(x + 1), y1.max(y + 1));
                }
            }
        }
        if x1 == 0 {
            self.hold(delay);
            return Ok(());
        }
        let mut colors: HashMap<u32, u32> = HashMap::new();
        for y in y0..y1 {
            for i in y * self.w + x0..y * self.w + x1 {
                if first || differs(self.shown[i], c.px[i]) {
                    *colors.entry(c.px[i]).or_default() += 1;
                }
            }
        }
        let palette = quantise(&colors, colours.min(255));
        let index: HashMap<u32, u8> = colors
            .keys()
            .map(|p| {
                let a = rgb(*p);
                let near = palette.iter().enumerate().min_by_key(|(_, b)| (0..3).map(|i| (a[i] as i32 - b[i] as i32).pow(2)).sum::<i32>()).unwrap().0;
                (*p, near as u8)
            })
            .collect();
        let clear = palette.len() as u8;
        let mut buffer = Vec::with_capacity((x1 - x0) * (y1 - y0));
        for y in y0..y1 {
            for i in y * self.w + x0..y * self.w + x1 {
                if first || differs(self.shown[i], c.px[i]) {
                    let k = index[&c.px[i]];
                    let p = palette[k as usize];
                    self.shown[i] = u32::from_le_bytes([p[0], p[1], p[2], 255]);
                    buffer.push(k);
                } else {
                    buffer.push(clear);
                }
            }
        }
        let mut table: Vec<u8> = palette.into_iter().flatten().collect();
        table.extend([0, 0, 0]);
        let frame = gif::Frame {
            delay,
            dispose: gif::DisposalMethod::Keep,
            transparent: Some(clear),
            top: y0 as u16,
            left: x0 as u16,
            width: (x1 - x0) as u16,
            height: (y1 - y0) as u16,
            palette: Some(table),
            buffer: Cow::Owned(buffer),
            ..Default::default()
        };
        if let Some(p) = self.pending.replace(frame) {
            self.encoder.write_frame(&p)?;
        }
        Ok(())
    }

    /// Write the last picture; it stays for `hold` more hundredths of a second before the loop.
    pub fn finish(mut self, hold: u16) -> Result<(), gif::EncodingError> {
        if let Some(mut p) = self.pending.take() {
            p.delay = p.delay.saturating_add(hold);
            self.encoder.write_frame(&p)?;
        }
        Ok(())
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    /// Few colours are kept exactly; an unchanged picture only lengthens the frame before it.
    #[test]
    fn exact_colours_and_merged_stills() {
        let mut out = Vec::new();
        let mut a = Canvas::new(8, 4, [10, 20, 30]);
        {
            let mut g = GifWriter::new(&mut out, 8, 4).unwrap();
            g.push(&a, 10, 255).unwrap();
            g.push(&a, 10, 255).unwrap();
            a.px[9] = u32::from_le_bytes([200, 1, 2, 255]);
            g.push(&a, 10, 255).unwrap();
            g.finish(0).unwrap();
        }
        let mut options = gif::DecodeOptions::new();
        options.set_color_output(gif::ColorOutput::RGBA);
        let mut d = options.read_info(&out[..]).unwrap();
        let f = d.read_next_frame().unwrap().unwrap().clone();
        assert_eq!((f.delay, f.width, f.height), (20, 8, 4));
        assert_eq!(f.buffer[..4], [10, 20, 30, 255]);
        let f = d.read_next_frame().unwrap().unwrap().clone();
        assert_eq!((f.left, f.top, f.width, f.height), (1, 1, 1, 1));
        assert_eq!(f.buffer[..4], [200, 1, 2, 255]);
    }

    #[test]
    fn many_colours_are_reduced_to_a_close_palette() {
        let colors: HashMap<u32, u32> = (0..4000u32).map(|i| (u32::from_le_bytes([(i % 256) as u8, (i / 16) as u8, 128, 255]), 1 + i % 5)).collect();
        let p = quantise(&colors, 255);
        assert_eq!(p.len(), 255);
        let worst = colors
            .keys()
            .map(|c| p.iter().map(|q| (0..3).map(|i| (rgb(*c)[i] as i32 - q[i] as i32).pow(2)).sum::<i32>()).min().unwrap())
            .max()
            .unwrap();
        assert!(worst < 700, "{worst}");
    }
}
