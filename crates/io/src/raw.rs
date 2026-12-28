//! Raw binary import (`.bin`, `.raw`, vendor dumps): a fixed sample type, channel count,
//! byte order and header offset given by the user, interleaved or planar.

use crate::{ImportOptions, IoError, IoResult, source_file};
use fiduwave_signal_model::{Channel, Recording, SignalType, Unit};
use std::path::Path;

#[derive(Debug, Clone, PartialEq, serde::Serialize, serde::Deserialize)]
pub struct RawLayout {
    /// "i8", "u8", "i16", "u16", "i32", "u32", "f32", "f64"
    pub dtype: String,
    pub n_channels: usize,
    pub fs: f64,
    pub little_endian: bool,
    pub header_bytes: usize,
    pub interleaved: bool,
    /// Physical value = raw × scale + offset.
    pub scale: f64,
    pub offset: f64,
}

impl Default for RawLayout {
    fn default() -> Self {
        RawLayout { dtype: "i16".into(), n_channels: 1, fs: 250.0, little_endian: true, header_bytes: 0, interleaved: true, scale: 1.0, offset: 0.0 }
    }
}

/// The sample types that can be read, with a name for people.
pub const TYPES: [(&str, &str); 10] = [
    ("i16", "16-bit whole numbers"),
    ("u16", "16-bit, without sign"),
    ("i32", "32-bit whole numbers"),
    ("u32", "32-bit, without sign"),
    ("f32", "32-bit decimal numbers"),
    ("f64", "64-bit decimal numbers"),
    ("i8", "8-bit whole numbers"),
    ("u8", "8-bit, without sign"),
    ("i64", "64-bit whole numbers"),
    ("u64", "64-bit, without sign"),
];

fn width(dtype: &str) -> IoResult<usize> {
    Ok(match dtype {
        "i8" | "u8" => 1,
        "i16" | "u16" => 2,
        "i32" | "u32" | "f32" => 4,
        "f64" | "i64" | "u64" => 8,
        other => return Err(IoError::Unsupported(format!("there is no sample type '{other}'"))),
    })
}

pub fn decode(bytes: &[u8], layout: &RawLayout) -> IoResult<Vec<Vec<f64>>> {
    let w = width(&layout.dtype)?;
    let data = &bytes[layout.header_bytes.min(bytes.len())..];
    let n_total = data.len() / w;
    let nch = layout.n_channels.max(1);
    let n = n_total / nch;
    let le = layout.little_endian;
    let rd = |i: usize| -> f64 {
        let b = &data[i * w..(i + 1) * w];
        let v = match layout.dtype.as_str() {
            "i8" => b[0] as i8 as f64,
            "u8" => b[0] as f64,
            "i16" => (if le { i16::from_le_bytes([b[0], b[1]]) } else { i16::from_be_bytes([b[0], b[1]]) }) as f64,
            "u16" => (if le { u16::from_le_bytes([b[0], b[1]]) } else { u16::from_be_bytes([b[0], b[1]]) }) as f64,
            "i32" => (if le { i32::from_le_bytes([b[0], b[1], b[2], b[3]]) } else { i32::from_be_bytes([b[0], b[1], b[2], b[3]]) }) as f64,
            "u32" => (if le { u32::from_le_bytes([b[0], b[1], b[2], b[3]]) } else { u32::from_be_bytes([b[0], b[1], b[2], b[3]]) }) as f64,
            "f32" => (if le { f32::from_le_bytes([b[0], b[1], b[2], b[3]]) } else { f32::from_be_bytes([b[0], b[1], b[2], b[3]]) }) as f64,
            _ => {
                let mut a = [0u8; 8];
                a.copy_from_slice(b);
                match layout.dtype.as_str() {
                    "i64" => (if le { i64::from_le_bytes(a) } else { i64::from_be_bytes(a) }) as f64,
                    "u64" => (if le { u64::from_le_bytes(a) } else { u64::from_be_bytes(a) }) as f64,
                    _ => {
                        if le {
                            f64::from_le_bytes(a)
                        } else {
                            f64::from_be_bytes(a)
                        }
                    }
                }
            }
        };
        v * layout.scale + layout.offset
    };
    let mut out = vec![Vec::with_capacity(n); nch];
    for s in 0..n {
        for c in 0..nch {
            let idx = if layout.interleaved { s * nch + c } else { c * n + s };
            out[c].push(rd(idx));
        }
    }
    Ok(out)
}

pub fn read(path: &Path, opts: &ImportOptions) -> IoResult<Recording> {
    let layout = opts.raw.clone().ok_or_else(|| {
        IoError::Incomplete(
            "A raw file holds bytes only: it does not say what kind of numbers they are, for how many channels and how fast they were sampled."
                .into(),
        )
    })?;
    let bytes = std::fs::read(path)?;
    let channels = decode(&bytes, &layout)?;
    let mut rec = Recording::new(path.file_stem().map(|s| s.to_string_lossy().to_string()).unwrap_or_else(|| "raw".into()));
    rec.source = Some(source_file(path, "raw")?);
    for (c, data) in channels.into_iter().enumerate() {
        rec.channels.push(Channel::new(format!("ch{}", c + 1), SignalType::Unknown, Unit::Au, layout.fs, data));
    }
    rec.metadata.notes = Some(format!(
        "raw {} × {} channels, {} Hz, {} header bytes, {}",
        layout.dtype,
        layout.n_channels,
        layout.fs,
        layout.header_bytes,
        if layout.interleaved { "interleaved" } else { "planar" }
    ));
    Ok(rec)
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn decodes_interleaved_i16() {
        let mut b = Vec::new();
        for v in [1i16, -1, 2, -2, 3, -3] {
            b.extend_from_slice(&v.to_le_bytes());
        }
        let ch = decode(&b, &RawLayout { n_channels: 2, scale: 0.5, ..Default::default() }).unwrap();
        assert_eq!(ch[0], vec![0.5, 1.0, 1.5]);
        assert_eq!(ch[1], vec![-0.5, -1.0, -1.5]);
    }
}
