//! EDF / EDF+ (and BDF 24-bit) reader and a plain EDF writer used for round-trip tests.

use crate::{IoError, IoResult, source_file};
use fiduwave_signal_model::{Channel, Event, EventSource, Recording, Unit};
use std::path::Path;

#[derive(Debug, Clone)]
pub struct EdfSignalHeader {
    pub label: String,
    pub transducer: String,
    pub physical_dim: String,
    pub physical_min: f64,
    pub physical_max: f64,
    pub digital_min: f64,
    pub digital_max: f64,
    pub prefiltering: String,
    pub samples_per_record: usize,
}

#[derive(Debug, Clone)]
pub struct EdfHeader {
    pub version: String,
    pub patient: String,
    pub recording: String,
    pub start_date: String,
    pub start_time: String,
    pub header_bytes: usize,
    pub reserved: String,
    pub n_records: i64,
    pub record_duration_s: f64,
    pub signals: Vec<EdfSignalHeader>,
    pub is_bdf: bool,
}

fn field(bytes: &[u8], start: usize, len: usize) -> String {
    String::from_utf8_lossy(&bytes[start..start + len]).trim().to_string()
}

fn num(bytes: &[u8], start: usize, len: usize) -> IoResult<f64> {
    let s = field(bytes, start, len);
    s.parse::<f64>().map_err(|_| IoError::Format(format!("bad numeric EDF field '{s}'")))
}

pub fn parse_header(bytes: &[u8]) -> IoResult<EdfHeader> {
    if bytes.len() < 256 {
        return Err(IoError::Format("EDF header shorter than 256 bytes".into()));
    }
    let is_bdf = bytes[0] == 0xFF && &bytes[1..8] == b"BIOSEMI";
    let version = if is_bdf { "BDF".to_string() } else { field(bytes, 0, 8) };
    let n_signals = num(bytes, 252, 4)? as usize;
    let header_bytes = num(bytes, 184, 8)? as usize;
    if bytes.len() < 256 + 256 * n_signals {
        return Err(IoError::Format("EDF header truncated".into()));
    }
    let mut signals = Vec::with_capacity(n_signals);
    let base = 256;
    for i in 0..n_signals {
        // some systems fill the names of electrodes up with dots: "Fz.." is Fz
        let label = field(bytes, base + i * 16, 16).trim_end_matches('.').trim_end().to_string();
        let transducer = field(bytes, base + n_signals * 16 + i * 80, 80);
        let physical_dim = field(bytes, base + n_signals * 96 + i * 8, 8);
        let physical_min = num(bytes, base + n_signals * 104 + i * 8, 8)?;
        let physical_max = num(bytes, base + n_signals * 112 + i * 8, 8)?;
        let digital_min = num(bytes, base + n_signals * 120 + i * 8, 8)?;
        let digital_max = num(bytes, base + n_signals * 128 + i * 8, 8)?;
        let prefiltering = field(bytes, base + n_signals * 136 + i * 80, 80);
        let samples_per_record = num(bytes, base + n_signals * 216 + i * 8, 8)? as usize;
        signals.push(EdfSignalHeader {
            label,
            transducer,
            physical_dim,
            physical_min,
            physical_max,
            digital_min,
            digital_max,
            prefiltering,
            samples_per_record,
        });
    }
    Ok(EdfHeader {
        version,
        patient: field(bytes, 8, 80),
        recording: field(bytes, 88, 80),
        start_date: field(bytes, 168, 8),
        start_time: field(bytes, 176, 8),
        header_bytes,
        reserved: field(bytes, 192, 44),
        n_records: num(bytes, 236, 8)? as i64,
        record_duration_s: num(bytes, 244, 8)?,
        signals,
        is_bdf,
    })
}

/// Parse EDF+ time-stamped annotation lists (TALs) from one annotation record.
fn parse_tals(bytes: &[u8], events: &mut Vec<Event>) {
    let text = String::from_utf8_lossy(bytes);
    for tal in text.split('\0') {
        if tal.is_empty() {
            continue;
        }
        let mut parts = tal.split('\u{14}');
        let head = match parts.next() {
            Some(h) => h,
            None => continue,
        };
        let (onset_str, duration_str) = match head.split_once('\u{15}') {
            Some((o, d)) => (o, Some(d)),
            None => (head, None),
        };
        let onset: f64 = match onset_str.trim().parse() {
            Ok(v) => v,
            Err(_) => continue,
        };
        let duration = duration_str.and_then(|d| d.trim().parse::<f64>().ok());
        for label in parts {
            let label = label.trim();
            if label.is_empty() {
                continue;
            }
            events.push(Event { time_s: onset, label: label.to_string(), duration_s: duration, channel: None, source: EventSource::File });
        }
    }
}

pub fn read(path: &Path) -> IoResult<Recording> {
    let bytes = std::fs::read(path)?;
    let header = parse_header(&bytes)?;
    let n_sig = header.signals.len();
    let bytes_per_sample = if header.is_bdf { 3 } else { 2 };
    let record_len: usize = header.signals.iter().map(|s| s.samples_per_record).sum::<usize>() * bytes_per_sample;
    let data = &bytes[header.header_bytes.min(bytes.len())..];
    let n_records =
        if header.n_records < 0 { data.len() / record_len.max(1) } else { (header.n_records as usize).min(data.len() / record_len.max(1)) };
    let mut rec = Recording::new(path.file_stem().map(|s| s.to_string_lossy().to_string()).unwrap_or_else(|| "edf".into()));
    rec.source = Some(source_file(path, if header.is_bdf { "bdf" } else { "edf" })?);
    rec.metadata.subject = if header.patient.is_empty() { None } else { Some(header.patient.clone()) };
    rec.metadata.notes = Some(format!("{} {} {}", header.recording, header.start_date, header.start_time).trim().to_string());
    let mut channels: Vec<Option<Channel>> = Vec::with_capacity(n_sig);
    let mut events = Vec::new();
    for s in &header.signals {
        let is_annotation = s.label.to_ascii_uppercase().contains("ANNOTATIONS");
        if is_annotation {
            channels.push(None);
            continue;
        }
        let fs = s.samples_per_record as f64 / header.record_duration_s;
        let unit = Unit::parse(&s.physical_dim);
        let mut ch = Channel::new(
            s.label.clone(),
            crate::guess::guess_signal_type(&s.label, unit),
            unit,
            fs,
            Vec::with_capacity(n_records * s.samples_per_record),
        );
        if !s.prefiltering.is_empty() {
            rec.metadata.filters_applied.push(format!("{}: {}", s.label, s.prefiltering));
        }
        channels.push(Some(ch.clone()));
        ch.data.clear();
    }
    for r in 0..n_records {
        let mut offset = r * record_len;
        for (i, s) in header.signals.iter().enumerate() {
            let n = s.samples_per_record;
            let span = n * bytes_per_sample;
            if offset + span > data.len() {
                break;
            }
            let chunk = &data[offset..offset + span];
            match &mut channels[i] {
                None => parse_tals(chunk, &mut events),
                Some(ch) => {
                    let dig_range = s.digital_max - s.digital_min;
                    let scale = if dig_range != 0.0 { (s.physical_max - s.physical_min) / dig_range } else { 1.0 };
                    if header.is_bdf {
                        for c in chunk.chunks_exact(3) {
                            let v = (c[0] as i32) | ((c[1] as i32) << 8) | ((c[2] as i32) << 16);
                            let v = if v & 0x800000 != 0 { v - 0x1000000 } else { v };
                            ch.data.push((v as f64 - s.digital_min) * scale + s.physical_min);
                        }
                    } else {
                        for c in chunk.chunks_exact(2) {
                            let v = i16::from_le_bytes([c[0], c[1]]) as f64;
                            ch.data.push((v - s.digital_min) * scale + s.physical_min);
                        }
                    }
                }
            }
            offset += span;
        }
    }
    rec.channels = channels.into_iter().flatten().collect();
    rec.events = events;
    Ok(rec)
}

/// Write a plain EDF file (16-bit) for channels sharing one sampling rate. Used for tests and export.
pub fn write(rec: &Recording, path: &Path) -> IoResult<()> {
    if rec.channels.is_empty() {
        return Err(IoError::Format("no channels".into()));
    }
    let fs = rec.channels[0].fs;
    if rec.channels.iter().any(|c| (c.fs - fs).abs() > 1e-9) {
        return Err(IoError::Unsupported("EDF export needs all channels at one sampling rate".into()));
    }
    let record_duration = 1.0;
    let spr = fs.round() as usize;
    if (fs - spr as f64).abs() > 1e-9 {
        return Err(IoError::Unsupported("EDF export needs an integer sampling rate".into()));
    }
    let n_sig = rec.channels.len();
    let n = rec.channels.iter().map(|c| c.len()).max().unwrap();
    let n_records = n.div_ceil(spr);
    let mut header: Vec<u8> = Vec::new();
    let push = |s: &str, len: usize, header: &mut Vec<u8>| {
        let mut b = s.as_bytes().to_vec();
        b.resize(len, b' ');
        b.truncate(len);
        header.extend_from_slice(&b);
    };
    push("0", 8, &mut header);
    push(rec.metadata.subject.as_deref().unwrap_or("X X X X"), 80, &mut header);
    push(&format!("Startdate X X X Fiduwave {}", rec.id), 80, &mut header);
    push("01.01.00", 8, &mut header);
    push("00.00.00", 8, &mut header);
    push(&format!("{}", 256 + 256 * n_sig), 8, &mut header);
    push("", 44, &mut header);
    push(&format!("{n_records}"), 8, &mut header);
    push(&format!("{record_duration}"), 8, &mut header);
    push(&format!("{n_sig}"), 4, &mut header);
    let mut phys: Vec<(f64, f64)> = Vec::new();
    for c in &rec.channels {
        let mn = c.data.iter().cloned().fold(f64::INFINITY, f64::min);
        let mx = c.data.iter().cloned().fold(f64::NEG_INFINITY, f64::max);
        let (mn, mx) = if mn.is_finite() && mx.is_finite() && mx > mn { (mn, mx) } else { (-1.0, 1.0) };
        phys.push((mn, mx));
    }
    for c in &rec.channels {
        push(&c.name, 16, &mut header);
    }
    for _ in &rec.channels {
        push("", 80, &mut header);
    }
    for c in &rec.channels {
        push(c.unit.symbol(), 8, &mut header);
    }
    for (mn, _) in &phys {
        push(&format!("{mn:.6}"), 8, &mut header);
    }
    for (_, mx) in &phys {
        push(&format!("{mx:.6}"), 8, &mut header);
    }
    for _ in &rec.channels {
        push("-32768", 8, &mut header);
    }
    for _ in &rec.channels {
        push("32767", 8, &mut header);
    }
    for _ in &rec.channels {
        push("", 80, &mut header);
    }
    for _ in &rec.channels {
        push(&format!("{spr}"), 8, &mut header);
    }
    for _ in &rec.channels {
        push("", 32, &mut header);
    }
    let mut out = header;
    for r in 0..n_records {
        for (ci, c) in rec.channels.iter().enumerate() {
            let (mn, mx) = phys[ci];
            for k in 0..spr {
                let v = c.data.get(r * spr + k).copied().unwrap_or(mn);
                let d = ((v - mn) / (mx - mn) * 65535.0 - 32768.0).round().clamp(-32768.0, 32767.0) as i16;
                out.extend_from_slice(&d.to_le_bytes());
            }
        }
    }
    std::fs::write(path, out)?;
    Ok(())
}

#[cfg(test)]
mod tests {
    use super::*;
    use fiduwave_signal_model::SignalType;

    #[test]
    fn round_trip() {
        let fs = 100.0;
        let data: Vec<f64> = (0..500).map(|i| (i as f64 * 0.1).sin()).collect();
        let mut rec = Recording::new("rt");
        rec.channels.push(Channel::new("ECG test", SignalType::Ecg, Unit::Millivolt, fs, data.clone()));
        let dir = std::env::temp_dir().join("fiduwave_edf_rt");
        std::fs::create_dir_all(&dir).unwrap();
        let p = dir.join("rt.edf");
        write(&rec, &p).unwrap();
        let back = read(&p).unwrap();
        assert_eq!(back.channels.len(), 1);
        assert_eq!(back.channels[0].fs, fs);
        assert_eq!(back.channels[0].signal_type, SignalType::Ecg);
        let err = data.iter().zip(&back.channels[0].data).map(|(a, b)| (a - b).abs()).fold(0.0, f64::max);
        assert!(err < 1e-4, "err {err}");
        std::fs::remove_dir_all(&dir).ok();
    }

    #[test]
    fn tal_parsing() {
        let mut ev = Vec::new();
        parse_tals("+0\u{14}\u{14}\0+12.5\u{15}2\u{14}Apnea\u{14}\0".as_bytes(), &mut ev);
        assert_eq!(ev.len(), 1);
        assert_eq!(ev[0].time_s, 12.5);
        assert_eq!(ev[0].duration_s, Some(2.0));
        assert_eq!(ev[0].label, "Apnea");
    }
}
