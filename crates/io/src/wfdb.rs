//! WFDB (PhysioNet) records: header `.hea`, signal files in formats 16, 24, 32, 61, 80, 212,
//! and annotation files (`.atr`, `.qrs`, ...). No external WFDB library is used.

use crate::{IoError, IoResult, source_files};
use fiduwave_signal_model::{Channel, Event, EventSource, Recording, SignalType, Unit};
use std::path::{Path, PathBuf};

#[derive(Debug, Clone)]
pub struct SignalSpec {
    pub file: String,
    pub format: u32,
    pub samples_per_frame: u32,
    /// Bytes at the start of the file that are no samples, such as the 44 of a WAV file.
    pub byte_offset: usize,
    pub gain: f64,
    pub baseline: f64,
    pub units: String,
    pub adc_zero: f64,
    pub description: String,
}

#[derive(Debug, Clone)]
pub struct Header {
    pub record: String,
    pub fs: f64,
    pub n_samples: Option<usize>,
    pub signals: Vec<SignalSpec>,
    pub comments: Vec<String>,
}

pub fn parse_header(text: &str) -> IoResult<Header> {
    let mut lines = text.lines().filter(|l| !l.trim().is_empty());
    let first = lines.next().ok_or_else(|| IoError::Format("empty WFDB header".into()))?;
    let toks: Vec<&str> = first.split_whitespace().collect();
    if toks.len() < 2 {
        return Err(IoError::Format("WFDB header line needs record name and signal count".into()));
    }
    let record = toks[0].split('/').next().unwrap_or(toks[0]).to_string();
    let n_signals: usize = toks[1].parse().map_err(|_| IoError::Format("bad signal count".into()))?;
    let fs: f64 = toks.get(2).map(|s| s.split('/').next().unwrap_or(s).parse::<f64>().unwrap_or(250.0)).unwrap_or(250.0);
    let n_samples = toks.get(3).and_then(|s| s.parse::<usize>().ok());
    let mut signals = Vec::new();
    let mut comments = Vec::new();
    for line in lines {
        if line.starts_with('#') {
            comments.push(line.trim_start_matches('#').trim().to_string());
            continue;
        }
        if signals.len() >= n_signals {
            continue;
        }
        let t: Vec<&str> = line.split_whitespace().collect();
        if t.len() < 2 {
            return Err(IoError::Format(format!("bad signal line: {line}")));
        }
        // format[xSAMPLES_PER_FRAME][:SKEW][+BYTE_OFFSET], for example "16", "212x4" or "16+44"
        let after = |mark: char| t[1].split_once(mark).and_then(|(_, rest)| rest.split(['x', ':', '+']).next()?.parse::<u32>().ok());
        let spf = after('x').unwrap_or(1).max(1);
        let format: u32 =
            t[1].split(['x', ':', '+']).next().and_then(|f| f.parse().ok()).ok_or_else(|| IoError::Format(format!("bad format {}", t[1])))?;
        // gain[(baseline)][/units]
        let mut gain = 200.0;
        let mut baseline: Option<f64> = None;
        let mut units = "mV".to_string();
        if let Some(g) = t.get(2) {
            let (gain_part, unit_part) = match g.split_once('/') {
                Some((a, b)) => (a, Some(b)),
                None => (*g, None),
            };
            if let Some(u) = unit_part {
                units = u.to_string();
            }
            let (gain_str, base_str) = match gain_part.split_once('(') {
                Some((a, b)) => (a, Some(b.trim_end_matches(')'))),
                None => (gain_part, None),
            };
            gain = gain_str.parse::<f64>().unwrap_or(200.0);
            if gain == 0.0 {
                gain = 200.0;
            }
            baseline = base_str.and_then(|b| b.parse::<f64>().ok());
        }
        let adc_zero: f64 = t.get(4).and_then(|s| s.parse().ok()).unwrap_or(0.0);
        let words = t.get(8..).unwrap_or_default().join(" ");
        let named = words.trim_end_matches([',', ';', ' ']);
        let description = if named.is_empty() { format!("signal{}", signals.len()) } else { named.to_string() };
        signals.push(SignalSpec {
            file: t[0].to_string(),
            format,
            samples_per_frame: spf,
            byte_offset: after('+').unwrap_or(0) as usize,
            gain,
            baseline: baseline.unwrap_or(adc_zero),
            units,
            adc_zero,
            description,
        });
    }
    Ok(Header { record, fs, n_samples, signals, comments })
}

fn decode_212(bytes: &[u8]) -> Vec<i32> {
    let mut out = Vec::with_capacity(bytes.len() / 3 * 2);
    for chunk in bytes.chunks_exact(3) {
        let b0 = chunk[0] as i32;
        let b1 = chunk[1] as i32;
        let b2 = chunk[2] as i32;
        let mut s0 = b0 | ((b1 & 0x0F) << 8);
        let mut s1 = b2 | ((b1 & 0xF0) << 4);
        if s0 > 2047 {
            s0 -= 4096;
        }
        if s1 > 2047 {
            s1 -= 4096;
        }
        out.push(s0);
        out.push(s1);
    }
    out
}

/// The number that stands for a missing sample in each format.
fn missing(format: u32) -> i32 {
    match format {
        212 => -2048,
        80 => -128,
        24 => -(1 << 23),
        32 => i32::MIN,
        _ => -32_768,
    }
}

fn decode_format(bytes: &[u8], format: u32) -> IoResult<Vec<i32>> {
    Ok(match format {
        212 => decode_212(bytes),
        16 => bytes.chunks_exact(2).map(|c| i16::from_le_bytes([c[0], c[1]]) as i32).collect(),
        61 => bytes.chunks_exact(2).map(|c| i16::from_be_bytes([c[0], c[1]]) as i32).collect(),
        80 => bytes.iter().map(|b| *b as i32 - 128).collect(),
        24 => bytes
            .chunks_exact(3)
            .map(|c| {
                let v = (c[0] as i32) | ((c[1] as i32) << 8) | ((c[2] as i32) << 16);
                if v & 0x800000 != 0 { v - 0x1000000 } else { v }
            })
            .collect(),
        32 => bytes.chunks_exact(4).map(|c| i32::from_le_bytes([c[0], c[1], c[2], c[3]])).collect(),
        other => return Err(IoError::Unsupported(format!("this WFDB record uses the signal format {other}, which cannot be read"))),
    })
}

/// Records of PhysioNet name the leads of an ECG by their numbers alone; the rest says what it is.
fn signal_type_of(description: &str, unit: Unit) -> SignalType {
    let u = description.trim().to_ascii_uppercase();
    let lead = matches!(u.as_str(), "I" | "II" | "III" | "V") || u.starts_with("II ") || u.starts_with("I ") || (u.starts_with('V') && u.len() <= 3);
    if lead { SignalType::Ecg } else { crate::guess::guess_signal_type(description, unit) }
}

/// Read a WFDB record from its `.hea` (or `.dat`/`.atr`) path. Annotations in `<record>.atr` are
/// loaded as events when the file exists.
pub fn read(path: &Path) -> IoResult<Recording> {
    let hea_path: PathBuf = path.with_extension("hea");
    let text = std::fs::read_to_string(&hea_path)?;
    let header = parse_header(&text)?;
    let dir = hea_path.parent().map(|p| p.to_path_buf()).unwrap_or_default();
    let mut rec = Recording::new(header.record.clone());
    rec.metadata.notes = if header.comments.is_empty() { None } else { Some(header.comments.join("\n")) };

    // group signals by file; signals in one file are interleaved sample by sample
    let mut files: Vec<String> = Vec::new();
    for s in &header.signals {
        if !files.contains(&s.file) {
            files.push(s.file.clone());
        }
    }
    for file in &files {
        let specs: Vec<(usize, &SignalSpec)> = header.signals.iter().enumerate().filter(|(_, s)| &s.file == file).collect();
        let fmt = specs[0].1.format;
        let bytes = std::fs::read(dir.join(file))?;
        let raw = decode_format(bytes.get(specs[0].1.byte_offset..).unwrap_or_default(), fmt)?;
        let frame_len: usize = specs.iter().map(|(_, s)| s.samples_per_frame as usize).sum();
        let n_frames = raw.len() / frame_len.max(1);
        let n_frames = header.n_samples.map(|n| n.min(n_frames)).unwrap_or(n_frames);
        let mut offset = 0;
        // in a sound file the lowest number is a very loud sample and no gap
        let lost = (specs[0].1.byte_offset == 0).then(|| missing(fmt));
        for (_, spec) in &specs {
            let spf = spec.samples_per_frame as usize;
            let mut data = Vec::with_capacity(n_frames * spf);
            for f in 0..n_frames {
                let base = f * frame_len + offset;
                for k in 0..spf {
                    let v = raw[base + k];
                    data.push(if Some(v) == lost { f64::NAN } else { (v as f64 - spec.baseline) / spec.gain });
                }
            }
            offset += spf;
            let unit = Unit::parse(&spec.units);
            let ch = Channel {
                name: spec.description.clone(),
                signal_type: signal_type_of(&spec.description, unit),
                unit,
                fs: header.fs * spf as f64,
                start_s: 0.0,
                data,
            };
            rec.channels.push(ch);
        }
    }
    let atr = hea_path.with_extension("atr");
    if atr.exists() {
        let ann = read_annotations(&atr, header.fs)?;
        rec.events.extend(ann);
        files.extend(atr.file_name().map(|n| n.to_string_lossy().to_string()));
    }
    rec.source = Some(source_files(&hea_path, files, "wfdb")?);
    Ok(rec)
}

/// Decoded annotation.
#[derive(Debug, Clone, PartialEq)]
pub struct Annotation {
    pub sample: usize,
    pub code: u8,
    pub symbol: char,
    pub aux: Option<String>,
}

pub fn symbol_for(code: u8) -> char {
    match code {
        1 => 'N',
        2 => 'L',
        3 => 'R',
        4 => 'a',
        5 => 'V',
        6 => 'F',
        7 => 'J',
        8 => 'A',
        9 => 'S',
        10 => 'E',
        11 => 'j',
        12 => '/',
        13 => 'Q',
        14 => '~',
        16 => '|',
        18 => 's',
        19 => 'T',
        20 => '*',
        21 => 'D',
        22 => '"',
        23 => '=',
        24 => 'p',
        25 => 'B',
        26 => '^',
        27 => 't',
        28 => '+',
        29 => 'u',
        30 => '?',
        31 => '!',
        32 => '[',
        33 => ']',
        34 => 'e',
        35 => 'n',
        36 => '@',
        37 => 'x',
        38 => 'f',
        39 => '(',
        40 => ')',
        41 => 'r',
        _ => '?',
    }
}

/// Beat annotation symbols used for QRS detector scoring (the standard bxb set).
pub fn is_beat_symbol(c: char) -> bool {
    matches!(c, 'N' | 'L' | 'R' | 'B' | 'A' | 'a' | 'J' | 'S' | 'V' | 'r' | 'F' | 'e' | 'j' | 'n' | 'E' | '/' | 'f' | 'Q')
}

/// Decode a WFDB annotation file (MIT format).
pub fn decode_annotations(bytes: &[u8]) -> Vec<Annotation> {
    let mut out = Vec::new();
    let mut time: i64 = 0;
    let mut i = 0;
    let mut pending_aux: Option<String> = None;
    while i + 1 < bytes.len() {
        let word = u16::from_le_bytes([bytes[i], bytes[i + 1]]);
        i += 2;
        let code = (word >> 10) as u8;
        let inc = (word & 0x3FF) as i64;
        match code {
            0 if inc == 0 => break,
            59 => {
                // SKIP: next two words hold a 32-bit interval (high word first)
                if i + 3 < bytes.len() {
                    let hi = u16::from_le_bytes([bytes[i], bytes[i + 1]]) as i64;
                    let lo = u16::from_le_bytes([bytes[i + 2], bytes[i + 3]]) as i64;
                    let skip = ((hi << 16) | lo) as i32 as i64;
                    time += skip;
                    i += 4;
                }
            }
            60 | 61 | 62 => {
                // NUM, SUB, CHN modifiers: ignored for analysis
            }
            63 => {
                let len = inc as usize;
                let end = (i + len).min(bytes.len());
                let s = String::from_utf8_lossy(&bytes[i..end]).trim_end_matches('\0').to_string();
                if let Some(last) = out.last_mut() {
                    let last: &mut Annotation = last;
                    last.aux = Some(s.clone());
                }
                pending_aux = Some(s);
                i += len + (len % 2);
            }
            _ => {
                time += inc;
                out.push(Annotation { sample: time.max(0) as usize, code, symbol: symbol_for(code), aux: None });
                pending_aux = None;
            }
        }
    }
    let _ = pending_aux;
    out
}

/// Read annotations as events (beat labels and rhythm changes).
pub fn read_annotations(path: &Path, fs: f64) -> IoResult<Vec<Event>> {
    let bytes = std::fs::read(path)?;
    let anns = decode_annotations(&bytes);
    let mut events = Vec::with_capacity(anns.len());
    let mut current_rhythm: Option<(usize, String)> = None;
    for a in &anns {
        let label = match (&a.aux, a.symbol) {
            // a change of the rhythm and a comment are nothing but their words
            (Some(aux), '+') => aux.clone(),
            (Some(aux), '"') if !aux.trim().is_empty() => aux.trim().to_string(),
            (Some(aux), _) => format!("{}{}", a.symbol, if aux.is_empty() { String::new() } else { format!(" {aux}") }),
            (None, s) => s.to_string(),
        };
        if a.symbol == '+' {
            // close the previous rhythm event with a duration
            if let Some((start_idx, _)) = current_rhythm.take() {
                let start_ev: &mut Event = &mut events[start_idx];
                start_ev.duration_s = Some(a.sample as f64 / fs - start_ev.time_s);
            }
            current_rhythm = Some((events.len(), label.clone()));
        }
        events.push(Event { time_s: a.sample as f64 / fs, label, duration_s: None, channel: None, source: EventSource::File });
    }
    Ok(events)
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn parse_mitdb_header() {
        let h = parse_header(
            "100 2 360 650000\n100.dat 212 200 11 1024 995 -22131 0 MLII\n100.dat 212 200 11 1024 1011 20052 0 V5\n# 69 M 1085 1629 x1\n",
        )
        .unwrap();
        assert_eq!(h.record, "100");
        assert_eq!(h.fs, 360.0);
        assert_eq!(h.n_samples, Some(650000));
        assert_eq!(h.signals.len(), 2);
        assert_eq!(h.signals[0].gain, 200.0);
        assert_eq!(h.signals[0].baseline, 1024.0);
        assert_eq!(h.signals[1].description, "V5");
    }

    /// "16+44" is a WAV file behind its header; there the lowest number is loud, elsewhere it is a gap.
    #[test]
    fn sound_files_and_missing_samples() {
        let h =
            parse_header("a 3 2000 2\na.wav 16+44 1000/mV 16 0 0 0 0 PCG\na.dat 212x2:1 200 12 0 0 0 0 ECG, \nb.dat 16 100/NU 16 0 0 0 0 RESP,\n")
                .unwrap();
        assert_eq!(
            h.signals.iter().map(|s| (s.format, s.samples_per_frame, s.byte_offset, s.description.as_str())).collect::<Vec<_>>(),
            [(16, 1, 44, "PCG"), (212, 2, 0, "ECG"), (16, 1, 0, "RESP")]
        );
        let dir = std::env::temp_dir().join(format!("fiduwave-wfdb-{}", std::process::id()));
        std::fs::create_dir_all(&dir).unwrap();
        std::fs::write(dir.join("r.hea"), "r 2 100 2\nr.wav 16+4 100/mV 16 0 0 0 0 sound\nr.dat 16 100/mV 16 0 0 0 0 other\n").unwrap();
        std::fs::write(dir.join("r.wav"), [9, 9, 9, 9, 0x00, 0x80, 100, 0]).unwrap();
        std::fs::write(dir.join("r.dat"), [0x00, 0x80, 100, 0]).unwrap();
        let rec = read(&dir.join("r.hea")).unwrap();
        assert!(rec.channels[0].data == [-327.68, 1.0] && rec.channels[1].data[0].is_nan() && rec.channels[1].data[1] == 1.0);
        // the checksum covers the samples as well as the header
        assert!(crate::verify_source(&rec).unwrap());
        std::fs::write(dir.join("r.dat"), [0x00, 0x80, 101, 0]).unwrap();
        assert!(!crate::verify_source(&rec).unwrap());
        std::fs::remove_dir_all(&dir).unwrap();
    }

    #[test]
    fn decode_212_pairs() {
        // s0 = 995 (0x3E3), s1 = 1011 (0x3F3) -> bytes: E3, (3 | 3<<4)=0x33, F3
        let v = decode_212(&[0xE3, 0x33, 0xF3]);
        assert_eq!(v, vec![995, 1011]);
        // negative values
        let v = decode_212(&[0xFF, 0xFF, 0xFF]);
        assert_eq!(v, vec![-1, -1]);
    }

    #[test]
    fn beat_symbols() {
        assert!(is_beat_symbol('N'));
        assert!(is_beat_symbol('V'));
        assert!(!is_beat_symbol('+'));
        assert!(!is_beat_symbol('~'));
    }
}
