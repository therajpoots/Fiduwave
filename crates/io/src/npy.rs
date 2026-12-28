//! NumPy `.npy` reader (versions 1.0–3.0; little-endian float32/float64/int16/int32; 1-D or 2-D C order).

use crate::{ImportOptions, IoError, IoResult, source_file};
use fiduwave_signal_model::{Channel, Recording, SignalType, Unit};
use std::path::Path;

#[derive(Debug, Clone)]
pub struct NpyHeader {
    pub descr: String,
    pub fortran_order: bool,
    pub shape: Vec<usize>,
    pub data_offset: usize,
}

pub fn parse_header(bytes: &[u8]) -> IoResult<NpyHeader> {
    if bytes.len() < 10 || &bytes[..6] != b"\x93NUMPY" {
        return Err(IoError::Format("not a .npy file".into()));
    }
    let major = bytes[6];
    let (header_len, start) = if major == 1 {
        (u16::from_le_bytes([bytes[8], bytes[9]]) as usize, 10)
    } else {
        (u32::from_le_bytes([bytes[8], bytes[9], bytes[10], bytes[11]]) as usize, 12)
    };
    let header = String::from_utf8_lossy(&bytes[start..start + header_len]).to_string();
    let descr = extract(&header, "'descr':").unwrap_or_default().trim().trim_matches(|c| c == '\'' || c == '"' || c == ',' || c == ' ').to_string();
    let fortran = extract(&header, "'fortran_order':").map(|s| s.trim().starts_with("True")).unwrap_or(false);
    let shape_str = extract(&header, "'shape':").unwrap_or_default();
    let shape: Vec<usize> =
        shape_str.trim().trim_start_matches('(').split(')').next().unwrap_or("").split(',').filter_map(|s| s.trim().parse::<usize>().ok()).collect();
    Ok(NpyHeader { descr, fortran_order: fortran, shape, data_offset: start + header_len })
}

fn extract<'a>(header: &'a str, key: &str) -> Option<&'a str> {
    let i = header.find(key)? + key.len();
    let rest = &header[i..];
    let end = rest.find(|c| c == ',' && !rest.starts_with(" (")).map(|e| e.max(1)).unwrap_or(rest.len());
    // for tuples keep up to the closing parenthesis
    if rest.trim_start().starts_with('(') {
        let close = rest.find(')')?;
        return Some(&rest[..=close]);
    }
    Some(&rest[..end])
}

pub fn read_array(bytes: &[u8]) -> IoResult<(NpyHeader, Vec<f64>)> {
    let h = parse_header(bytes)?;
    let data = &bytes[h.data_offset..];
    let values: Vec<f64> = match h.descr.as_str() {
        "<f8" | "f8" | "float64" => data.chunks_exact(8).map(|c| f64::from_le_bytes(c.try_into().unwrap())).collect(),
        "<f4" | "f4" => data.chunks_exact(4).map(|c| f32::from_le_bytes(c.try_into().unwrap()) as f64).collect(),
        "<i2" | "i2" => data.chunks_exact(2).map(|c| i16::from_le_bytes([c[0], c[1]]) as f64).collect(),
        "<i4" | "i4" => data.chunks_exact(4).map(|c| i32::from_le_bytes(c.try_into().unwrap()) as f64).collect(),
        "<i8" | "i8" => data.chunks_exact(8).map(|c| i64::from_le_bytes(c.try_into().unwrap()) as f64).collect(),
        "<u1" | "u1" | "|u1" => data.iter().map(|b| *b as f64).collect(),
        "<u2" | "u2" => data.chunks_exact(2).map(|c| u16::from_le_bytes([c[0], c[1]]) as f64).collect(),
        // complex: interleaved (re, im) pairs, flagged through `complex`
        "<c8" | "c8" => data.chunks_exact(4).map(|c| f32::from_le_bytes(c.try_into().unwrap()) as f64).collect(),
        "<c16" | "c16" => data.chunks_exact(8).map(|c| f64::from_le_bytes(c.try_into().unwrap())).collect(),
        other => {
            return Err(IoError::Unsupported(format!("this NumPy file holds values of the type {other}, which cannot be read; save it as float64")));
        }
    };
    Ok((h, values))
}

impl NpyHeader {
    /// `true` for complex dtypes: the values are interleaved real/imaginary pairs.
    pub fn complex(&self) -> bool {
        self.descr.contains("c8") || self.descr.contains("c16")
    }
}

pub fn read(path: &Path, opts: &ImportOptions) -> IoResult<Recording> {
    let fs = opts.fs.ok_or_else(|| IoError::Incomplete("A NumPy file holds numbers only: it does not say how fast they were sampled.".into()))?;
    let bytes = std::fs::read(path)?;
    let (h, values) = read_array(&bytes)?;
    let mut rec = Recording::new(path.file_stem().map(|s| s.to_string_lossy().to_string()).unwrap_or_else(|| "npy".into()));
    rec.source = Some(source_file(path, "npy")?);
    match h.shape.len() {
        1 => rec.channels.push(Channel::new("signal", SignalType::Unknown, Unit::Au, fs, values)),
        2 => {
            let (rows, cols) = (h.shape[0], h.shape[1]);
            // assume samples × channels unless the array is wide and short
            let (n, nch, by_row) = if rows >= cols { (rows, cols, true) } else { (cols, rows, false) };
            for c in 0..nch {
                let mut data = Vec::with_capacity(n);
                for i in 0..n {
                    let idx = if h.fortran_order {
                        if by_row { i + c * rows } else { c + i * rows }
                    } else if by_row {
                        i * cols + c
                    } else {
                        c * cols + i
                    };
                    data.push(values.get(idx).copied().unwrap_or(f64::NAN));
                }
                rec.channels.push(Channel::new(format!("channel{}", c + 1), SignalType::Unknown, Unit::Au, fs, data));
            }
        }
        _ => return Err(IoError::Unsupported("only 1-D and 2-D .npy arrays are supported".into())),
    }
    Ok(rec)
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn parses_v1_header_and_data() {
        let header = "{'descr': '<f8', 'fortran_order': False, 'shape': (3,), }";
        let mut padded = header.to_string();
        while (10 + padded.len()) % 64 != 63 {
            padded.push(' ');
        }
        padded.push('\n');
        let mut bytes = b"\x93NUMPY\x01\x00".to_vec();
        bytes.extend_from_slice(&(padded.len() as u16).to_le_bytes());
        bytes.extend_from_slice(padded.as_bytes());
        for v in [1.5f64, -2.0, 3.25] {
            bytes.extend_from_slice(&v.to_le_bytes());
        }
        let (h, v) = read_array(&bytes).unwrap();
        assert_eq!(h.shape, vec![3]);
        assert_eq!(v, vec![1.5, -2.0, 3.25]);
    }
}
