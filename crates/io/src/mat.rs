//! MATLAB MAT-file (level 5, versions 5/6/7) reader: numeric matrices (any class), char
//! arrays, compressed elements (zlib), and struct fields one level deep. Version 7.3 files are
//! HDF5 and are reported as unsupported with that explanation.

use crate::{ImportOptions, IoError, IoResult, check_sampling_rate, source_file, source_files};
use fiduwave_signal_model::{Channel, Event, EventSource, Recording, SignalType, Unit};
use std::collections::BTreeMap;
use std::io::Read;
use std::path::Path;

#[derive(Debug, Clone)]
pub struct MatArray {
    pub name: String,
    pub rows: usize,
    pub cols: usize,
    /// Column-major values (MATLAB order).
    pub data: Vec<f64>,
    pub imag: Option<Vec<f64>>,
    pub text: Option<String>,
}

struct Cursor<'a> {
    b: &'a [u8],
    pos: usize,
    le: bool,
}

impl Cursor<'_> {
    fn u32(&self, i: usize) -> u32 {
        let a = [self.b[i], self.b[i + 1], self.b[i + 2], self.b[i + 3]];
        if self.le { u32::from_le_bytes(a) } else { u32::from_be_bytes(a) }
    }
    /// Read one tag → (type, data slice, next position).
    fn element(&self, pos: usize) -> IoResult<(u32, &[u8], usize)> {
        if pos + 8 > self.b.len() {
            return Err(IoError::Format("truncated MAT element".into()));
        }
        let first = self.u32(pos);
        let small = first >> 16;
        if small != 0 {
            // small data element: read as u32 in file order, the type is the low 16 bits and the
            // byte count the high 16 bits; the data sits in the next 4 bytes
            let ty = first & 0xffff;
            let n = small as usize;
            let data = &self.b[pos + 4..pos + 4 + n.min(4)];
            return Ok((ty, data, pos + 8));
        }
        let ty = first;
        let n = self.u32(pos + 4) as usize;
        let start = pos + 8;
        let end = (start + n).min(self.b.len());
        let padded = start + n.div_ceil(8) * 8;
        Ok((ty, &self.b[start..end], padded))
    }
}

fn decode_numeric(ty: u32, data: &[u8], le: bool) -> Vec<f64> {
    let rd = |chunk: &[u8]| -> f64 {
        match ty {
            1 => chunk[0] as i8 as f64,
            2 => chunk[0] as f64,
            3 => (if le { i16::from_le_bytes([chunk[0], chunk[1]]) } else { i16::from_be_bytes([chunk[0], chunk[1]]) }) as f64,
            4 => (if le { u16::from_le_bytes([chunk[0], chunk[1]]) } else { u16::from_be_bytes([chunk[0], chunk[1]]) }) as f64,
            5 => {
                (if le {
                    i32::from_le_bytes([chunk[0], chunk[1], chunk[2], chunk[3]])
                } else {
                    i32::from_be_bytes([chunk[0], chunk[1], chunk[2], chunk[3]])
                }) as f64
            }
            6 => {
                (if le {
                    u32::from_le_bytes([chunk[0], chunk[1], chunk[2], chunk[3]])
                } else {
                    u32::from_be_bytes([chunk[0], chunk[1], chunk[2], chunk[3]])
                }) as f64
            }
            7 => {
                (if le {
                    f32::from_le_bytes([chunk[0], chunk[1], chunk[2], chunk[3]])
                } else {
                    f32::from_be_bytes([chunk[0], chunk[1], chunk[2], chunk[3]])
                }) as f64
            }
            9 => {
                let mut a = [0u8; 8];
                a.copy_from_slice(chunk);
                if le { f64::from_le_bytes(a) } else { f64::from_be_bytes(a) }
            }
            12 => {
                let mut a = [0u8; 8];
                a.copy_from_slice(chunk);
                (if le { i64::from_le_bytes(a) } else { i64::from_be_bytes(a) }) as f64
            }
            13 => {
                let mut a = [0u8; 8];
                a.copy_from_slice(chunk);
                (if le { u64::from_le_bytes(a) } else { u64::from_be_bytes(a) }) as f64
            }
            _ => f64::NAN,
        }
    };
    let size = match ty {
        1 | 2 => 1,
        3 | 4 => 2,
        5 | 6 | 7 => 4,
        9 | 12 | 13 => 8,
        _ => return Vec::new(),
    };
    data.chunks_exact(size).map(rd).collect()
}

fn parse_matrix(cur: &Cursor, body: &[u8], out: &mut Vec<MatArray>, prefix: &str) -> IoResult<()> {
    let sub = Cursor { b: body, pos: 0, le: cur.le };
    let mut pos = 0;
    let (_, flags, next) = sub.element(pos)?;
    pos = next;
    if flags.len() < 4 {
        return Ok(());
    }
    let class = flags[if cur.le { 0 } else { 3 }];
    let complex = (flags[if cur.le { 1 } else { 2 }] & 0x08) != 0;
    let (_, dims_raw, next) = sub.element(pos)?;
    pos = next;
    let dims = decode_numeric(5, dims_raw, cur.le);
    let (_, name_raw, next) = sub.element(pos)?;
    pos = next;
    let name = String::from_utf8_lossy(name_raw).trim_end_matches('\0').to_string();
    let full = if prefix.is_empty() { name.clone() } else { format!("{prefix}.{name}") };
    let rows = dims.first().copied().unwrap_or(0.0) as usize;
    // further dimensions, such as trials, stand behind each other as more columns
    let cols = dims.iter().skip(1).product::<f64>() as usize;
    match class {
        // cell (1), struct (2), object (3): descend into struct fields one level
        2 => {
            let (_, flen_raw, next) = sub.element(pos)?;
            pos = next;
            let field_len = decode_numeric(5, flen_raw, cur.le).first().copied().unwrap_or(32.0) as usize;
            let (_, names_raw, next) = sub.element(pos)?;
            pos = next;
            let field_names: Vec<String> =
                names_raw.chunks(field_len.max(1)).map(|c| String::from_utf8_lossy(c).trim_end_matches('\0').to_string()).collect();
            let n_elems = rows * cols;
            for e in 0..n_elems {
                for fname in &field_names {
                    if pos >= sub.b.len() {
                        break;
                    }
                    let (ty, fbody, next) = sub.element(pos)?;
                    pos = next;
                    if ty == 14 {
                        let pre = if n_elems > 1 { format!("{full}({}).{fname}", e + 1) } else { format!("{full}.{fname}") };
                        // the field's own name is empty inside; use the struct field name
                        let mut tmp = Vec::new();
                        parse_matrix(cur, fbody, &mut tmp, "")?;
                        for mut a in tmp {
                            a.name = format!("{pre}{}", a.name);
                            out.push(a);
                        }
                    }
                }
            }
        }
        4 => {
            // char array
            if pos < sub.b.len() {
                let (ty, raw, _) = sub.element(pos)?;
                let text: String = match ty {
                    16 | 1 | 2 => String::from_utf8_lossy(raw).to_string(),
                    _ => decode_numeric(ty, raw, cur.le).iter().filter_map(|v| char::from_u32(*v as u32)).collect(),
                };
                out.push(MatArray { name: full, rows, cols, data: Vec::new(), imag: None, text: Some(text) });
            }
        }
        6..=15 => {
            if pos >= sub.b.len() {
                return Ok(());
            }
            let (ty, raw, next) = sub.element(pos)?;
            pos = next;
            let data = decode_numeric(ty, raw, cur.le);
            let imag = if complex && pos < sub.b.len() {
                let (ty2, raw2, _) = sub.element(pos)?;
                Some(decode_numeric(ty2, raw2, cur.le))
            } else {
                None
            };
            out.push(MatArray { name: full, rows, cols, data, imag, text: None });
        }
        _ => {}
    }
    Ok(())
}

/// Parse all top-level variables.
pub fn parse(bytes: &[u8]) -> IoResult<Vec<MatArray>> {
    if bytes.len() < 128 {
        return Err(IoError::Format("file too small for a MAT-file header".into()));
    }
    let header = String::from_utf8_lossy(&bytes[0..116]);
    if header.contains("MATLAB 7.3") {
        return Err(IoError::Unsupported("MAT-file version 7.3 is an HDF5 file; save with `save -v7` (or export to CSV/NPY) to import it".into()));
    }
    if !header.starts_with("MATLAB") {
        return Err(IoError::Format("not a MATLAB level-5 MAT-file".into()));
    }
    let le = &bytes[126..128] == b"IM";
    let cur = Cursor { b: bytes, pos: 128, le };
    let mut pos = cur.pos;
    let mut out = Vec::new();
    while pos + 8 <= bytes.len() {
        let (ty, body, next) = cur.element(pos)?;
        match ty {
            14 => parse_matrix(&cur, body, &mut out, "")?,
            15 => {
                let mut dec = Vec::new();
                flate2::read::ZlibDecoder::new(body).read_to_end(&mut dec).map_err(|e| IoError::Format(format!("zlib: {e}")))?;
                let inner = Cursor { b: &dec, pos: 0, le };
                let (ity, ibody, _) = inner.element(0)?;
                if ity == 14 {
                    parse_matrix(&inner, ibody, &mut out, "")?;
                }
            }
            _ => {}
        }
        if next <= pos {
            break;
        }
        pos = next;
    }
    Ok(out)
}

/// The last part of a name: `srate` of `EEG.srate`.
fn field(a: &MatArray) -> String {
    a.name.rsplit('.').next().unwrap_or(&a.name).to_ascii_lowercase()
}

/// The sampling rate under one of its usual names.
fn stated_rate(arrays: &[MatArray]) -> Option<f64> {
    const NAMES: [&str; 12] = [
        "fs",
        "srate",
        "sfreq",
        "fsample",
        "fsamp",
        "samplerate",
        "sample_rate",
        "samplingrate",
        "sampling_rate",
        "samplingfrequency",
        "sampling_frequency",
        "sampfreq",
    ];
    arrays.iter().filter(|a| a.data.len() == 1 && NAMES.contains(&field(a).as_str())).map(|a| a.data[0]).find(|v| *v > 0.0 && *v < 1e7)
}

/// A vector of times beside the signals.
fn is_time(a: &MatArray) -> bool {
    matches!(field(a).as_str(), "t" | "time" | "times" | "time_s" | "timestamp" | "timestamps" | "tvec")
        && a.data.len() > 2
        && a.rows.min(a.cols) == 1
        && a.data.windows(2).all(|w| w[1] > w[0])
}

/// The file (.fdt) with the samples of a dataset of EEGLAB that keeps them apart.
fn samples_beside(arrays: &[MatArray], path: &Path) -> Option<std::path::PathBuf> {
    let named = path.with_file_name(arrays.iter().find(|a| a.name == "EEG.data")?.text.as_ref()?.trim());
    Some(if named.exists() { named } else { path.with_extension("fdt") })
}

/// A dataset of EEGLAB: the channels with their names, and the events. The samples may stand in a file
/// of their own (.fdt).
fn eeglab(arrays: &[MatArray], path: &Path) -> IoResult<Option<Recording>> {
    let get = |name: &str| arrays.iter().find(|a| a.name == format!("EEG.{name}"));
    let one = |name: &str| get(name).and_then(|a| a.data.first().copied());
    let (Some(data), Some(fs), Some(n_ch)) = (get("data"), one("srate"), one("nbchan")) else { return Ok(None) };
    let n_ch = n_ch as usize;
    let values: Vec<f64> = match samples_beside(arrays, path) {
        Some(beside) => {
            let bytes =
                std::fs::read(&beside).map_err(|e| IoError::Io(format!("the samples of this dataset should be in {}: {e}", beside.display())))?;
            bytes.chunks_exact(4).map(|c| f32::from_le_bytes([c[0], c[1], c[2], c[3]]) as f64).collect()
        }
        None => data.data.clone(),
    };
    if n_ch == 0 || values.len() < n_ch {
        return Ok(None);
    }
    // the fields of a struct array: chanlocs(3).labels
    let mut labels: BTreeMap<usize, String> = BTreeMap::new();
    let mut events: BTreeMap<usize, (Option<f64>, String)> = BTreeMap::new();
    for a in arrays {
        let Some((list, number, name)) = a.name.strip_prefix("EEG.").and_then(|rest| {
            let (list, rest) = rest.split_once('(')?;
            let (number, name) = rest.split_once(").")?;
            Some((list, number.parse::<usize>().ok()?, name))
        }) else {
            continue;
        };
        let words = || a.text.clone().unwrap_or_else(|| a.data.first().map(|v| v.to_string()).unwrap_or_default()).trim().to_string();
        match (list, name) {
            ("chanlocs", "labels") => drop(labels.insert(number, words())),
            ("event", "latency") => events.entry(number).or_default().0 = a.data.first().copied(),
            ("event", "type") => events.entry(number).or_default().1 = words(),
            _ => {}
        }
    }
    let mut rec = Recording::new(path.file_stem().map(|s| s.to_string_lossy().to_string()).unwrap_or_default());
    for c in 0..n_ch {
        let name = labels.get(&(c + 1)).filter(|l| !l.is_empty()).cloned().unwrap_or_else(|| format!("channel {}", c + 1));
        let kind = match crate::guess::guess_signal_type_from_name(&name) {
            SignalType::Unknown => SignalType::Eeg,
            known => known,
        };
        rec.channels.push(Channel::new(name, kind, Unit::Microvolt, fs, values.iter().skip(c).step_by(n_ch).copied().collect()));
    }
    // the first sample is number 1
    rec.events = events
        .into_values()
        .filter_map(|(at, label)| Some(Event { time_s: (at? - 1.0) / fs, label, duration_s: None, channel: None, source: EventSource::File }))
        .collect();
    let (points, trials) = (one("pnts").unwrap_or(0.0), one("trials").unwrap_or(1.0));
    if trials > 1.0 && points > 0.0 {
        rec.metadata.notes = Some(format!("EEGLAB dataset with {trials} epochs of {} s, one behind the other", points / fs));
    }
    Ok(Some(rec))
}

/// Build a recording: every numeric array becomes channels (columns when rows > cols, else rows).
/// The rate is a scalar named like `fs` or `srate`, or it comes from a vector of times.
pub fn read(path: &Path, opts: &ImportOptions) -> IoResult<Recording> {
    let bytes = std::fs::read(path)?;
    let arrays = parse(&bytes)?;
    if let Some(mut rec) = eeglab(&arrays, path)? {
        let also = samples_beside(&arrays, path).and_then(|f| Some(f.file_name()?.to_string_lossy().to_string()));
        rec.source = Some(source_files(path, also.into_iter().collect(), "eeglab")?);
        return Ok(rec);
    }
    let timed = || {
        let a = arrays.iter().find(|a| is_time(a))?;
        let scale = crate::table::time_scale(&field(a), &a.data);
        check_sampling_rate(&a.data.iter().map(|v| v * scale).collect::<Vec<_>>(), None).map(|c| c.estimated_fs)
    };
    let fs = opts.fs.or_else(|| stated_rate(&arrays)).or_else(timed).ok_or_else(|| {
        IoError::Incomplete("The MAT-file holds no sampling rate: neither a variable such as fs or srate nor a vector of times.".into())
    })?;
    let mut rec = Recording::new(path.file_stem().map(|s| s.to_string_lossy().to_string()).unwrap_or_else(|| "mat".into()));
    rec.source = Some(source_file(path, "mat")?);
    let mut notes = Vec::new();
    for a in arrays.iter().filter(|a| !is_time(a)) {
        if let Some(t) = &a.text {
            notes.push(format!("{} = {}", a.name, t.chars().take(200).collect::<String>()));
            continue;
        }
        if a.data.len() < 2 || a.rows == 0 || a.cols == 0 {
            continue;
        }
        let (n_ch, len, by_column) = if a.rows >= a.cols { (a.cols, a.rows, true) } else { (a.rows, a.cols, false) };
        if n_ch > 512 {
            notes.push(format!("{}: {}x{} skipped (too many channels)", a.name, a.rows, a.cols));
            continue;
        }
        for c in 0..n_ch {
            let data: Vec<f64> =
                if by_column { a.data[c * a.rows..(c + 1) * a.rows].to_vec() } else { (0..len).map(|i| a.data[i * a.rows + c]).collect() };
            let name = if n_ch == 1 { a.name.clone() } else { format!("{}[{}]", a.name, c + 1) };
            if !opts.channels.is_empty() && !opts.channels.iter().any(|w| w.eq_ignore_ascii_case(&name)) {
                continue;
            }
            let st = crate::guess::guess_signal_type_from_name(&a.name);
            rec.channels.push(Channel::new(name, st, Unit::Au, fs, data));
        }
    }
    if rec.channels.is_empty() {
        return Err(IoError::Format("the MAT-file holds no numeric arrays with at least two values".into()));
    }
    if !notes.is_empty() {
        rec.metadata.notes = Some(notes.join("\n"));
    }
    Ok(rec)
}

#[cfg(test)]
mod tests {
    use super::*;

    fn element(ty: u32, data: &[u8]) -> Vec<u8> {
        let mut v = Vec::new();
        v.extend_from_slice(&ty.to_le_bytes());
        v.extend_from_slice(&(data.len() as u32).to_le_bytes());
        v.extend_from_slice(data);
        while v.len() % 8 != 0 {
            v.push(0);
        }
        v
    }

    fn matrix(name: &str, rows: usize, cols: usize, values: &[f64]) -> Vec<u8> {
        let mut body = Vec::new();
        body.extend(element(6, &[6u8, 0, 0, 0, 0, 0, 0, 0])); // array flags: class double
        let mut dims = Vec::new();
        dims.extend_from_slice(&(rows as i32).to_le_bytes());
        dims.extend_from_slice(&(cols as i32).to_le_bytes());
        body.extend(element(5, &dims));
        body.extend(element(1, name.as_bytes()));
        let mut d = Vec::new();
        for v in values {
            d.extend_from_slice(&v.to_le_bytes());
        }
        body.extend(element(9, &d));
        element(14, &body)
    }

    #[test]
    fn parses_hand_made_file() {
        let mut f = vec![0u8; 128];
        f[..6].copy_from_slice(b"MATLAB");
        f[124..126].copy_from_slice(&0x0100u16.to_le_bytes());
        f[126..128].copy_from_slice(b"IM");
        f.extend(matrix("fs", 1, 1, &[250.0]));
        f.extend(matrix("ecg", 4, 1, &[0.1, 0.2, 0.3, 0.4]));
        f.extend(matrix("two", 3, 2, &[1.0, 2.0, 3.0, 10.0, 20.0, 30.0]));
        let arrays = parse(&f).unwrap();
        assert_eq!(arrays.len(), 3);
        assert_eq!(arrays[1].name, "ecg");
        let dir = std::env::temp_dir().join("fiduwave_mat");
        std::fs::create_dir_all(&dir).unwrap();
        let p = dir.join("t.mat");
        std::fs::write(&p, &f).unwrap();
        let rec = read(&p, &ImportOptions::default()).unwrap();
        assert_eq!(rec.channels.len(), 3);
        assert_eq!(rec.channels[0].fs, 250.0);
        assert_eq!(rec.channels[0].data, vec![0.1, 0.2, 0.3, 0.4]);
        assert_eq!(rec.channels[2].name, "two[2]");
        assert_eq!(rec.channels[2].data, vec![10.0, 20.0, 30.0]);
        // without fs a vector of times gives the rate; without both somebody has to say it
        let mut f = f[..128].to_vec();
        f.extend(matrix("ecg", 4, 1, &[0.1, 0.2, 0.3, 0.4]));
        std::fs::write(&p, &f).unwrap();
        assert!(matches!(read(&p, &ImportOptions::default()), Err(IoError::Incomplete(_))));
        f.extend(matrix("t", 1, 4, &[0.0, 0.002, 0.004, 0.006]));
        std::fs::write(&p, &f).unwrap();
        let rec = read(&p, &ImportOptions::default()).unwrap();
        assert_eq!((rec.channels.len(), rec.channels[0].fs), (1, 500.0));
    }

    /// Arrays as `parse` gives them for a dataset of EEGLAB with two channels.
    #[test]
    fn eeglab_datasets_have_names_and_events() {
        let number = |name: &str, data: Vec<f64>| MatArray { name: name.into(), rows: 1, cols: data.len(), data, imag: None, text: None };
        let words =
            |name: &str, text: &str| MatArray { name: name.into(), rows: 1, cols: text.len(), data: Vec::new(), imag: None, text: Some(text.into()) };
        let arrays = [
            number("EEG.nbchan", vec![2.0]),
            number("EEG.srate", vec![100.0]),
            number("EEG.data", vec![1.0, 10.0, 2.0, 20.0, 3.0, 30.0]),
            words("EEG.chanlocs(1).labels", "Fp1"),
            words("EEG.chanlocs(2).labels", "VEOG"),
            words("EEG.event(1).type", "square"),
            number("EEG.event(1).latency", vec![2.0]),
        ];
        let rec = eeglab(&arrays, Path::new("sub1.set")).unwrap().unwrap();
        assert_eq!(rec.channels.iter().map(|c| c.name.as_str()).collect::<Vec<_>>(), ["Fp1", "VEOG"]);
        assert_eq!((rec.channels[1].data.as_slice(), rec.channels[0].signal_type), ([10.0, 20.0, 30.0].as_slice(), SignalType::Eeg));
        assert_eq!((rec.events[0].time_s, rec.events[0].label.as_str()), (0.01, "square"));
    }
}
