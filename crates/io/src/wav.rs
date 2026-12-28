//! WAV (RIFF/WAVE) reader and writer: PCM 8/16/24/32-bit, IEEE float 32/64, including the
//! WAVE_FORMAT_EXTENSIBLE header. Samples are scaled to −1..1.

use crate::{ImportOptions, IoError, IoResult, source_file};
use fiduwave_signal_model::{Channel, Recording, SignalType, Unit};
use std::path::Path;

fn u16_at(b: &[u8], i: usize) -> u16 {
    u16::from_le_bytes([b[i], b[i + 1]])
}
fn u32_at(b: &[u8], i: usize) -> u32 {
    u32::from_le_bytes([b[i], b[i + 1], b[i + 2], b[i + 3]])
}

pub struct WavInfo {
    pub fs: f64,
    pub channels: usize,
    pub bits: usize,
    pub is_float: bool,
    pub n_frames: usize,
}

/// Decode WAV bytes into `(info, samples_per_channel)`.
pub fn decode(bytes: &[u8]) -> IoResult<(WavInfo, Vec<Vec<f64>>)> {
    if bytes.len() < 12 || &bytes[0..4] != b"RIFF" || &bytes[8..12] != b"WAVE" {
        return Err(IoError::Format("not a RIFF/WAVE file".into()));
    }
    let mut pos = 12;
    let mut fmt: Option<(u16, usize, f64, usize)> = None; // (format tag, channels, fs, bits)
    let mut data: Option<&[u8]> = None;
    while pos + 8 <= bytes.len() {
        let id = &bytes[pos..pos + 4];
        let size = u32_at(bytes, pos + 4) as usize;
        let body_start = pos + 8;
        let body_end = (body_start + size).min(bytes.len());
        let body = &bytes[body_start..body_end];
        if id == b"fmt " && body.len() >= 16 {
            let mut tag = u16_at(body, 0);
            let channels = u16_at(body, 2) as usize;
            let fs = u32_at(body, 4) as f64;
            let bits = u16_at(body, 14) as usize;
            if tag == 0xFFFE && body.len() >= 26 {
                tag = u16_at(body, 24); // sub-format GUID's first two bytes
            }
            fmt = Some((tag, channels, fs, bits));
        } else if id == b"data" {
            data = Some(body);
        }
        pos = body_start + size + (size % 2);
    }
    let (tag, channels, fs, bits) = fmt.ok_or_else(|| IoError::Format("WAV without fmt chunk".into()))?;
    let data = data.ok_or_else(|| IoError::Format("WAV without data chunk".into()))?;
    if channels == 0 || fs <= 0.0 {
        return Err(IoError::Format("WAV with zero channels or sampling rate".into()));
    }
    let is_float = tag == 3;
    if tag != 1 && tag != 3 {
        return Err(IoError::Unsupported(format!("this WAV file is compressed (format {tag}); save it as PCM first")));
    }
    let bytes_per = bits / 8;
    if !(matches!((is_float, bits), (false, 8) | (false, 16) | (false, 24) | (false, 32) | (true, 32) | (true, 64))) {
        return Err(IoError::Unsupported(format!(
            "this WAV file has {bits}-bit {} samples, which cannot be read",
            if is_float { "float" } else { "PCM" }
        )));
    }
    let frame = bytes_per * channels;
    let n_frames = data.len() / frame.max(1);
    let mut out = vec![Vec::with_capacity(n_frames); channels];
    for f in 0..n_frames {
        for c in 0..channels {
            let i = f * frame + c * bytes_per;
            let v = match (is_float, bits) {
                (false, 8) => (data[i] as f64 - 128.0) / 128.0,
                (false, 16) => i16::from_le_bytes([data[i], data[i + 1]]) as f64 / 32768.0,
                (false, 24) => {
                    let raw = (data[i] as i32) | ((data[i + 1] as i32) << 8) | ((data[i + 2] as i32) << 16);
                    let signed = if raw & 0x800000 != 0 { raw - 0x1000000 } else { raw };
                    signed as f64 / 8388608.0
                }
                (false, 32) => i32::from_le_bytes([data[i], data[i + 1], data[i + 2], data[i + 3]]) as f64 / 2147483648.0,
                (true, 32) => f32::from_le_bytes([data[i], data[i + 1], data[i + 2], data[i + 3]]) as f64,
                (true, 64) => {
                    f64::from_le_bytes([data[i], data[i + 1], data[i + 2], data[i + 3], data[i + 4], data[i + 5], data[i + 6], data[i + 7]])
                }
                _ => 0.0,
            };
            out[c].push(v);
        }
    }
    Ok((WavInfo { fs, channels, bits, is_float, n_frames }, out))
}

pub fn read(path: &Path, opts: &ImportOptions) -> IoResult<Recording> {
    let bytes = std::fs::read(path)?;
    let (info, data) = decode(&bytes)?;
    let stem = path.file_stem().map(|s| s.to_string_lossy().to_string()).unwrap_or_else(|| "wav".into());
    let mut rec = Recording::new(stem.clone());
    rec.source = Some(source_file(path, "wav")?);
    let lower = stem.to_ascii_lowercase();
    let st = if lower.contains("lung") || lower.contains("breath") || lower.contains("auscult") {
        SignalType::LungSound
    } else if lower.contains("heart") || lower.contains("pcg") || lower.contains("murmur") {
        SignalType::HeartSound
    } else {
        SignalType::Audio
    };
    let names: Vec<String> = if info.channels == 1 {
        vec!["audio".into()]
    } else if info.channels == 2 {
        vec!["left".into(), "right".into()]
    } else {
        (1..=info.channels).map(|i| format!("ch{i}")).collect()
    };
    for (c, samples) in data.into_iter().enumerate() {
        let name = names[c].clone();
        if !opts.channels.is_empty() && !opts.channels.iter().any(|n| n.eq_ignore_ascii_case(&name)) {
            continue;
        }
        rec.channels.push(Channel::new(name, st, Unit::Au, info.fs, samples));
    }
    rec.metadata.notes = Some(format!(
        "WAV {} {}-bit, {}, {} Hz",
        if info.is_float { "float" } else { "PCM" },
        info.bits,
        if info.channels == 1 { "one channel".to_string() } else { format!("{} channels", info.channels) },
        info.fs
    ));
    Ok(rec)
}

/// Write channels (same rate) as 32-bit float WAV.
pub fn write(rec: &Recording, path: &Path) -> IoResult<()> {
    if rec.channels.is_empty() {
        return Err(IoError::Format("no channels".into()));
    }
    let fs = rec.channels[0].fs;
    let n = rec.channels.iter().map(|c| c.len()).max().unwrap_or(0);
    let channels = rec.channels.len();
    let data_len = n * channels * 4;
    let mut out = Vec::with_capacity(44 + data_len);
    out.extend_from_slice(b"RIFF");
    out.extend_from_slice(&((36 + data_len) as u32).to_le_bytes());
    out.extend_from_slice(b"WAVE");
    out.extend_from_slice(b"fmt ");
    out.extend_from_slice(&16u32.to_le_bytes());
    out.extend_from_slice(&3u16.to_le_bytes());
    out.extend_from_slice(&(channels as u16).to_le_bytes());
    out.extend_from_slice(&(fs.round() as u32).to_le_bytes());
    out.extend_from_slice(&((fs.round() as u32) * channels as u32 * 4).to_le_bytes());
    out.extend_from_slice(&((channels * 4) as u16).to_le_bytes());
    out.extend_from_slice(&32u16.to_le_bytes());
    out.extend_from_slice(b"data");
    out.extend_from_slice(&(data_len as u32).to_le_bytes());
    for i in 0..n {
        for c in &rec.channels {
            let v = c.data.get(i).copied().unwrap_or(0.0) as f32;
            out.extend_from_slice(&v.to_le_bytes());
        }
    }
    if let Some(parent) = path.parent() {
        if !parent.as_os_str().is_empty() && !parent.exists() {
            std::fs::create_dir_all(parent)?;
        }
    }
    std::fs::write(path, out)?;
    Ok(())
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn write_and_read_back() {
        let dir = std::env::temp_dir().join("fiduwave_wav");
        std::fs::create_dir_all(&dir).unwrap();
        let p = dir.join("t.wav");
        let mut rec = Recording::new("t");
        rec.channels.push(Channel::new("audio", SignalType::Audio, Unit::Au, 8000.0, (0..100).map(|i| (i as f64 * 0.1).sin() * 0.5).collect()));
        write(&rec, &p).unwrap();
        let back = read(&p, &ImportOptions::default()).unwrap();
        assert_eq!(back.channels[0].fs, 8000.0);
        assert_eq!(back.channels[0].len(), 100);
        assert!((back.channels[0].data[10] - rec.channels[0].data[10]).abs() < 1e-6);
        // 16-bit PCM hand-made
        let mut b = Vec::new();
        b.extend_from_slice(b"RIFF");
        b.extend_from_slice(&(36u32 + 8).to_le_bytes());
        b.extend_from_slice(b"WAVEfmt ");
        b.extend_from_slice(&16u32.to_le_bytes());
        b.extend_from_slice(&1u16.to_le_bytes());
        b.extend_from_slice(&2u16.to_le_bytes());
        b.extend_from_slice(&44100u32.to_le_bytes());
        b.extend_from_slice(&(44100u32 * 4).to_le_bytes());
        b.extend_from_slice(&4u16.to_le_bytes());
        b.extend_from_slice(&16u16.to_le_bytes());
        b.extend_from_slice(b"data");
        b.extend_from_slice(&8u32.to_le_bytes());
        for v in [16384i16, -16384, 32767, 0] {
            b.extend_from_slice(&v.to_le_bytes());
        }
        let (info, d) = decode(&b).unwrap();
        assert_eq!(info.channels, 2);
        assert!((d[0][0] - 0.5).abs() < 1e-9 && (d[1][0] + 0.5).abs() < 1e-9);
    }
}
