//! BrainVision Core Data Format: `.vhdr` header, `.eeg` binary data (INT_16, INT_32,
//! IEEE_FLOAT_32; multiplexed or vectorized) and `.vmrk` markers.

use crate::{IoError, IoResult, source_files};
use fiduwave_signal_model::{Channel, Event, EventSource, Recording, SignalType, Unit};
use std::collections::BTreeMap;
use std::path::Path;

#[derive(Debug, Default)]
struct Ini {
    sections: BTreeMap<String, Vec<(String, String)>>,
}

fn parse_ini(text: &str) -> Ini {
    let mut ini = Ini::default();
    let mut current = String::new();
    for line in text.lines() {
        let l = line.trim();
        if l.is_empty() || l.starts_with(';') {
            continue;
        }
        if l.starts_with('[') && l.ends_with(']') {
            current = l[1..l.len() - 1].trim().to_string();
            ini.sections.entry(current.clone()).or_default();
            continue;
        }
        if let Some((k, v)) = l.split_once('=') {
            ini.sections.entry(current.clone()).or_default().push((k.trim().to_string(), v.trim().to_string()));
        }
    }
    ini
}

impl Ini {
    fn get(&self, section: &str, key: &str) -> Option<&str> {
        self.sections.get(section)?.iter().find(|(k, _)| k.eq_ignore_ascii_case(key)).map(|(_, v)| v.as_str())
    }
}

pub fn read(path: &Path) -> IoResult<Recording> {
    let text = std::fs::read_to_string(path)?;
    let ini = parse_ini(&text);
    let dir = path.parent().unwrap_or_else(|| Path::new("."));
    let data_file = ini.get("Common Infos", "DataFile").ok_or_else(|| IoError::Format("vhdr without DataFile".into()))?;
    let marker_file = ini.get("Common Infos", "MarkerFile");
    let n_channels: usize = ini
        .get("Common Infos", "NumberOfChannels")
        .and_then(|v| v.parse().ok())
        .ok_or_else(|| IoError::Format("vhdr without NumberOfChannels".into()))?;
    let interval_us: f64 = ini
        .get("Common Infos", "SamplingInterval")
        .and_then(|v| v.parse().ok())
        .ok_or_else(|| IoError::Format("vhdr without SamplingInterval".into()))?;
    let fs = 1e6 / interval_us;
    let format = ini.get("Common Infos", "DataFormat").unwrap_or("BINARY");
    if !format.eq_ignore_ascii_case("BINARY") {
        return Err(IoError::Unsupported(format!("this BrainVision file stores its samples as {format}; only BINARY can be read")));
    }
    let orientation = ini.get("Common Infos", "DataOrientation").unwrap_or("MULTIPLEXED").to_ascii_uppercase();
    let binary = ini.get("Binary Infos", "BinaryFormat").unwrap_or("INT_16").to_ascii_uppercase();
    let bytes_per = match binary.as_str() {
        "INT_16" => 2,
        "INT_32" => 4,
        "IEEE_FLOAT_32" => 4,
        other => return Err(IoError::Unsupported(format!("this BrainVision file uses the number format {other}, which cannot be read"))),
    };
    // channel infos: Ch<n>=<name>,<reference>,<resolution>,<unit>
    let mut names = Vec::with_capacity(n_channels);
    let mut resolutions = Vec::with_capacity(n_channels);
    let mut units = Vec::with_capacity(n_channels);
    for i in 1..=n_channels {
        let v = ini.get("Channel Infos", &format!("Ch{i}")).unwrap_or("");
        let parts: Vec<&str> = v.split(',').collect();
        names.push(parts.first().map(|s| s.replace("\\1", ",")).filter(|s| !s.is_empty()).unwrap_or_else(|| format!("Ch{i}")));
        resolutions.push(parts.get(2).and_then(|s| s.trim().parse::<f64>().ok()).filter(|r| *r > 0.0).unwrap_or(1.0));
        units.push(parts.get(3).map(|s| Unit::parse(s.trim())).unwrap_or(Unit::Microvolt));
    }
    let data = std::fs::read(dir.join(data_file))?;
    let n_samples = data.len() / (bytes_per * n_channels.max(1));
    let mut channels: Vec<Vec<f64>> = vec![Vec::with_capacity(n_samples); n_channels];
    let decode = |i: usize| -> f64 {
        let b = &data[i * bytes_per..(i + 1) * bytes_per];
        match binary.as_str() {
            "INT_16" => i16::from_le_bytes([b[0], b[1]]) as f64,
            "INT_32" => i32::from_le_bytes([b[0], b[1], b[2], b[3]]) as f64,
            _ => f32::from_le_bytes([b[0], b[1], b[2], b[3]]) as f64,
        }
    };
    for s in 0..n_samples {
        for c in 0..n_channels {
            let idx = if orientation == "VECTORIZED" { c * n_samples + s } else { s * n_channels + c };
            channels[c].push(decode(idx) * resolutions[c]);
        }
    }
    let mut rec = Recording::new(path.file_stem().map(|s| s.to_string_lossy().to_string()).unwrap_or_else(|| "brainvision".into()));
    let markers = marker_file.filter(|m| dir.join(m).exists()).map(str::to_string);
    rec.source = Some(source_files(path, std::iter::once(data_file.to_string()).chain(markers).collect(), "brainvision")?);
    for (c, data) in channels.into_iter().enumerate() {
        let name = names[c].clone();
        let st = match name.to_ascii_lowercase().as_str() {
            n if n.contains("ecg") || n.contains("ekg") => SignalType::Ecg,
            n if n.contains("eog") || n.contains("heog") || n.contains("veog") => SignalType::Eog,
            n if n.contains("emg") => SignalType::Emg,
            _ => SignalType::Eeg,
        };
        rec.channels.push(Channel::new(name, st, units[c], fs, data));
    }
    if let Some(mf) = marker_file {
        if let Ok(mtext) = std::fs::read_to_string(dir.join(mf)) {
            let mini = parse_ini(&mtext);
            if let Some(list) = mini.sections.get("Marker Infos") {
                for (_, v) in list {
                    // Mk<n>=<type>,<description>,<position>,<points>,<channel>[,<date>]
                    let parts: Vec<&str> = v.split(',').collect();
                    if parts.len() >= 3 {
                        if let Ok(pos) = parts[2].trim().parse::<f64>() {
                            let points: f64 = parts.get(3).and_then(|p| p.trim().parse().ok()).unwrap_or(1.0);
                            let label = format!("{} {}", parts[0].trim(), parts[1].trim()).trim().to_string();
                            rec.events.push(Event {
                                time_s: (pos - 1.0).max(0.0) / fs,
                                label,
                                duration_s: if points > 1.0 { Some(points / fs) } else { None },
                                channel: None,
                                source: EventSource::File,
                            });
                        }
                    }
                }
            }
        }
    }
    rec.metadata.notes = Some(format!("BrainVision {binary} {orientation}, {n_channels} channels at {fs} Hz"));
    Ok(rec)
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn reads_a_small_multiplexed_file() {
        let dir = std::env::temp_dir().join("fiduwave_bv");
        std::fs::create_dir_all(&dir).unwrap();
        let vhdr = "Brain Vision Data Exchange Header File Version 1.0\n[Common Infos]\nDataFile=t.eeg\nMarkerFile=t.vmrk\nDataFormat=BINARY\nDataOrientation=MULTIPLEXED\nNumberOfChannels=2\nSamplingInterval=4000\n[Binary Infos]\nBinaryFormat=INT_16\n[Channel Infos]\nCh1=Fp1,,0.5,µV\nCh2=ECG,,1,mV\n";
        std::fs::write(dir.join("t.vhdr"), vhdr).unwrap();
        let mut eeg = Vec::new();
        for s in 0..10i16 {
            eeg.extend_from_slice(&(s * 2).to_le_bytes());
            eeg.extend_from_slice(&(-s).to_le_bytes());
        }
        std::fs::write(dir.join("t.eeg"), eeg).unwrap();
        std::fs::write(dir.join("t.vmrk"), "[Marker Infos]\nMk1=Stimulus,S  1,5,1,0\n").unwrap();
        let rec = read(&dir.join("t.vhdr")).unwrap();
        assert_eq!(rec.channels.len(), 2);
        assert_eq!(rec.channels[0].fs, 250.0);
        assert_eq!(rec.channels[0].data[3], 3.0); // 6 × 0.5
        assert_eq!(rec.channels[1].data[3], -3.0);
        assert_eq!(rec.channels[1].signal_type, SignalType::Ecg);
        assert_eq!(rec.events.len(), 1);
        assert!((rec.events[0].time_s - 4.0 / 250.0).abs() < 1e-12);
    }
}
