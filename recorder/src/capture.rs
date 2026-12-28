//! A compact on-disk film: every frame stores only the tiles that changed. The video encoder in
//! the browser reads it back.

use fiduwave_app::raster::Canvas;
use flate2::{Compression, write::DeflateEncoder};
use std::fs::File;
use std::io::{BufWriter, Result, Write};
use std::path::Path;

const TILE: usize = 64;

pub struct Capture {
    out: BufWriter<File>,
    shown: Vec<u32>,
    pub frames: u32,
}

impl Capture {
    pub fn create(path: &Path, w: usize, h: usize, fps: u32) -> Result<Capture> {
        let mut out = BufWriter::new(File::create(path)?);
        out.write_all(b"FWC1")?;
        for v in [w as u32, h as u32, fps] {
            out.write_all(&v.to_le_bytes())?;
        }
        Ok(Capture { out, shown: vec![0; w * h], frames: 0 })
    }

    /// The last picture stays for another frame.
    pub fn hold(&mut self) -> Result<()> {
        self.frames += 1;
        self.out.write_all(&0u32.to_le_bytes())
    }

    /// Add a picture. The highest bit of the count of its parts tells the encoder that the view
    /// moves: such a picture is seen for a moment only and may be coarse.
    pub fn push(&mut self, c: &Canvas, moves: bool) -> Result<()> {
        self.frames += 1;
        let mut rects: Vec<[u16; 4]> = Vec::new();
        for ty in 0..c.h.div_ceil(TILE) {
            let (y0, y1) = (ty * TILE, ((ty + 1) * TILE).min(c.h));
            let mut run: Option<[u16; 4]> = None;
            for tx in 0..c.w.div_ceil(TILE) {
                let (x0, x1) = (tx * TILE, ((tx + 1) * TILE).min(c.w));
                let changed = (y0..y1).any(|y| self.shown[y * c.w + x0..y * c.w + x1] != c.px[y * c.w + x0..y * c.w + x1]);
                match (&mut run, changed) {
                    (Some(r), true) => r[2] = (x1 - r[0] as usize) as u16,
                    (None, true) => run = Some([x0 as u16, y0 as u16, (x1 - x0) as u16, (y1 - y0) as u16]),
                    (_, false) => rects.extend(run.take()),
                }
            }
            rects.extend(run);
        }
        let mark = if moves && !rects.is_empty() { 1 << 31 } else { 0 };
        self.out.write_all(&(rects.len() as u32 | mark).to_le_bytes())?;
        if rects.is_empty() {
            return Ok(());
        }
        let mut raw = Vec::new();
        for r in &rects {
            for v in r {
                self.out.write_all(&v.to_le_bytes())?;
            }
            for y in r[1] as usize..(r[1] + r[3]) as usize {
                let from = y * c.w + r[0] as usize;
                for p in &c.px[from..from + r[2] as usize] {
                    raw.extend_from_slice(&p.to_le_bytes());
                }
            }
        }
        let mut z = DeflateEncoder::new(Vec::new(), Compression::fast());
        z.write_all(&raw)?;
        let packed = z.finish()?;
        self.out.write_all(&(raw.len() as u32).to_le_bytes())?;
        self.out.write_all(&(packed.len() as u32).to_le_bytes())?;
        self.out.write_all(&packed)?;
        self.shown.copy_from_slice(&c.px);
        Ok(())
    }

    pub fn finish(mut self) -> Result<u32> {
        self.out.flush()?;
        Ok(self.frames)
    }
}
