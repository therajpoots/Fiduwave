//! File import and export for Fiduwave.
//!
//! Rules that every importer follows:
//! * the source file is opened read-only and never written (A8);
//! * a BLAKE3 checksum of the bytes is stored with the recording;
//! * nothing is guessed silently: the smart importer returns `Guess` values with reasons
//!   that the user confirms (A5).

pub mod brainvision;
pub mod csv_text;
pub mod edf;
pub mod guess;
pub mod mat;
pub mod nifti;
pub mod npy;
pub mod raw;
pub mod table;
pub mod vendor;
pub mod wav;
pub mod wfdb;
pub mod xlsx;

use fiduwave_signal_model::{Recording, SourceFile};
use std::fmt;
use std::path::Path;

#[derive(Debug, Clone, PartialEq)]
pub enum IoError {
    Io(String),
    Format(String),
    Unsupported(String),
    /// The file is fine, but it does not say something that only its owner knows: the sampling rate,
    /// or the layout of raw numbers.
    Incomplete(String),
}

impl fmt::Display for IoError {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            IoError::Io(s) => write!(f, "file error: {s}"),
            IoError::Format(s) => write!(f, "format error: {s}"),
            IoError::Unsupported(s) => write!(f, "{s}"),
            IoError::Incomplete(s) => write!(f, "{s}"),
        }
    }
}

impl std::error::Error for IoError {}

impl From<std::io::Error> for IoError {
    fn from(e: std::io::Error) -> Self {
        IoError::Io(e.to_string())
    }
}

pub type IoResult<T> = Result<T, IoError>;

/// Size and BLAKE3 hex digest of a file, or of a file and those beside it that belong to it, one after
/// the other.
fn checksum_files(path: &Path, also: &[String]) -> IoResult<(u64, String)> {
    let mut all = blake3::Hasher::new();
    let mut size = 0;
    for file in std::iter::once(path.to_path_buf()).chain(also.iter().map(|name| path.with_file_name(name))) {
        let bytes = std::fs::read(file)?;
        size += bytes.len() as u64;
        all.update(&bytes);
    }
    Ok((size, all.finalize().to_hex().to_string()))
}

/// BLAKE3 hex digest of in-memory bytes.
pub fn checksum_bytes(bytes: &[u8]) -> String {
    blake3::hash(bytes).to_hex().to_string()
}

pub fn source_file(path: &Path, format: &str) -> IoResult<SourceFile> {
    source_files(path, Vec::new(), format)
}

/// A recording in several files: the one it is opened by, and those beside it.
pub(crate) fn source_files(path: &Path, also: Vec<String>, format: &str) -> IoResult<SourceFile> {
    let (bytes, blake3) = checksum_files(path, &also)?;
    Ok(SourceFile { path: path.display().to_string(), bytes, blake3, format: format.to_string(), also })
}

/// Verify that a recording's source file is unchanged (A8). `Ok(true)` = unchanged.
pub fn verify_source(rec: &Recording) -> IoResult<bool> {
    match &rec.source {
        None => Ok(true),
        Some(src) => {
            let (_, hash) = checksum_files(Path::new(&src.path), &src.also)?;
            Ok(hash == src.blake3)
        }
    }
}

/// Options that an importer may need when the file does not carry them.
#[derive(Debug, Clone, Default)]
pub struct ImportOptions {
    /// Sampling rate when the file does not state one (CSV, NPY, MAT).
    pub fs: Option<f64>,
    /// Name of the time column (CSV, XLSX). `None` = auto-detect; an empty name = there is none.
    pub time_column: Option<String>,
    /// Is the column a list of times between heartbeats (CSV, TXT, XLSX)? `None` = its name decides.
    pub intervals: Option<bool>,
    /// Restrict to these columns / signals (names). Empty = all.
    pub channels: Vec<String>,
    /// Spreadsheet sheet name (XLSX/ODS). `None` = first sheet.
    pub sheet: Option<String>,
    /// NIfTI: number of k-means regions to extract (default 16).
    pub n_regions: Option<usize>,
    /// NIfTI: spherical ROI `(x, y, z)` voxel centre and radius in mm.
    pub roi_sphere: Option<(usize, usize, usize, f64)>,
    /// Raw binary layout.
    pub raw: Option<raw::RawLayout>,
}

/// Supported formats by extension.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum Format {
    Csv,
    Wfdb,
    Edf,
    Npy,
    FiduwaveJson,
    Wav,
    Nifti,
    BrainVision,
    Xlsx,
    Mat,
    Raw,
}

impl Format {
    pub fn as_str(&self) -> &'static str {
        match self {
            Format::Csv => "csv",
            Format::Wfdb => "wfdb",
            Format::Edf => "edf",
            Format::Npy => "npy",
            Format::FiduwaveJson => "fiduwave-json",
            Format::Wav => "wav",
            Format::Nifti => "nifti",
            Format::BrainVision => "brainvision",
            Format::Xlsx => "xlsx",
            Format::Mat => "mat",
            Format::Raw => "raw",
        }
    }

    pub fn detect(path: &Path) -> Option<Format> {
        let name = path.file_name()?.to_string_lossy().to_ascii_lowercase();
        if name.ends_with(".nii.gz") {
            return Some(Format::Nifti);
        }
        let ext = path.extension()?.to_string_lossy().to_ascii_lowercase();
        match ext.as_str() {
            "csv" | "txt" | "tsv" | "dat" if !is_wfdb_record(path) => Some(Format::Csv),
            "hea" | "dat" | "atr" => Some(Format::Wfdb),
            "edf" | "bdf" => Some(Format::Edf),
            "npy" => Some(Format::Npy),
            "json" | "fwjson" => Some(Format::FiduwaveJson),
            "wav" | "wave" => Some(Format::Wav),
            "nii" | "gz" => Some(Format::Nifti),
            "vhdr" | "eeg" | "vmrk" => Some(Format::BrainVision),
            "xlsx" | "xlsm" | "xlsb" | "xls" | "ods" => Some(Format::Xlsx),
            "mat" | "set" | "fdt" => Some(Format::Mat),
            "bin" | "raw" => Some(Format::Raw),
            _ => None,
        }
    }
}

fn is_wfdb_record(path: &Path) -> bool {
    path.with_extension("hea").exists()
}

/// Is this the file by which a recording is opened? The samples of a WFDB record, for example, are
/// read through its header, and event tables through the recording beside them.
pub fn is_main_file(path: &Path) -> bool {
    let name = path.file_name().map(|n| n.to_string_lossy().to_ascii_lowercase()).unwrap_or_default();
    path.is_file()
        && match Format::detect(path) {
            None => false,
            Some(Format::Wfdb) => name.ends_with(".hea"),
            Some(Format::BrainVision) => name.ends_with(".vhdr"),
            Some(Format::Mat) => !name.ends_with(".fdt"),
            Some(Format::Csv) => !name.contains("_events."),
            Some(_) => true,
        }
}

/// Text or raw numbers, by the first bytes of a file whose name says nothing.
fn detect_content(path: &Path) -> Format {
    use std::io::Read;
    let mut head = Vec::new();
    let _ = std::fs::File::open(path).map(|f| f.take(8192).read_to_end(&mut head));
    let wide_text = head.starts_with(&[0xFF, 0xFE]) || head.starts_with(&[0xFE, 0xFF]);
    let odd = head.iter().filter(|b| **b < 9 || (14..32).contains(*b)).count();
    if !wide_text && odd * 50 > head.len() { Format::Raw } else { Format::Csv }
}

/// Files of other programs that cannot be read, and what to do with them there.
fn how_to_export(extension: &str) -> Option<&'static str> {
    Some(match extension {
        "acq" => "This is a file of AcqKnowledge. Open it there and use Save As with the type Text or MATLAB.",
        "adicht" | "adidat" => "This is a file of LabChart. Open it there and export it as text or as a MATLAB file.",
        "smr" | "smrx" => "This is a file of Spike2. Open it there and export it as text or as a MATLAB file.",
        "xdf" | "xdfz" => "This is a file of LabRecorder. Convert it to a CSV file first, for example with pyxdf.",
        "fif" => "This is a file of MNE. Write it as EDF there: raw.export('name.edf').",
        "snirf" | "nwb" | "h5" | "hdf5" => "This is an HDF5 file. Write its signals as CSV or as a NumPy file first.",
        "c3d" => "This is a file of a motion laboratory. Export its analog channels as CSV first.",
        "dcm" => "This is a DICOM file. Convert it to NIfTI first, for example with dcm2niix.",
        "parquet" => "This is a Parquet table. Write it as CSV first, for example with pandas.",
        "cnt" => "This is a file of Neuroscan. Convert it to EDF or BrainVision first.",
        _ => return None,
    })
}

/// The format of a file: by its name, else by its first bytes. An error for a file of another program
/// that is known to be unreadable says what to do.
pub fn format_of(path: &Path) -> IoResult<Format> {
    let extension = path.extension().map(|e| e.to_string_lossy().to_ascii_lowercase()).unwrap_or_default();
    if let Some(advice) = how_to_export(&extension) {
        return Err(IoError::Unsupported(advice.to_string()));
    }
    match Format::detect(path) {
        // a .dat file holds text, or raw numbers
        Some(Format::Csv) if extension == "dat" => Ok(detect_content(path)),
        Some(format) => Ok(format),
        None if path.is_file() => Ok(detect_content(path)),
        None => Err(IoError::Io(format!("there is no file {}", path.display()))),
    }
}

/// Import any supported file, with the events that lie beside it.
pub fn import(path: &Path, opts: &ImportOptions) -> IoResult<Recording> {
    let mut rec = import_file(path, opts)?;
    guess::complete_a_cap(&mut rec.channels);
    if rec.events.is_empty() {
        rec.events = read_event_file(path);
    }
    Ok(rec)
}

fn import_file(path: &Path, opts: &ImportOptions) -> IoResult<Recording> {
    match format_of(path)? {
        Format::Csv => csv_text::read(path, opts),
        Format::Wfdb => wfdb::read(path),
        Format::Edf => edf::read(path),
        Format::Npy => npy::read(path, opts),
        Format::FiduwaveJson => read_json(path),
        Format::Wav => wav::read(path, opts),
        Format::Nifti => nifti::read(path, opts),
        Format::BrainVision => {
            let header = if path.extension().map(|e| e.eq_ignore_ascii_case("vhdr")).unwrap_or(false) {
                path.to_path_buf()
            } else {
                path.with_extension("vhdr")
            };
            brainvision::read(&header)
        }
        Format::Xlsx => xlsx::read(path, opts),
        // the samples of an EEGLAB dataset stand beside its description
        Format::Mat if path.extension().is_some_and(|e| e.eq_ignore_ascii_case("fdt")) => mat::read(&path.with_extension("set"), opts),
        Format::Mat => mat::read(path, opts),
        Format::Raw => raw::read(path, opts),
    }
}

pub fn read_json(path: &Path) -> IoResult<Recording> {
    let text = std::fs::read_to_string(path)?;
    serde_json::from_str(&text).map_err(|e| IoError::Format(e.to_string()))
}

fn ensure_parent(path: &Path) -> IoResult<()> {
    if let Some(parent) = path.parent() {
        if !parent.as_os_str().is_empty() && !parent.exists() {
            std::fs::create_dir_all(parent)?;
        }
    }
    Ok(())
}

pub fn write_json(rec: &Recording, path: &Path) -> IoResult<()> {
    ensure_parent(path)?;
    let text = serde_json::to_string(rec).map_err(|e| IoError::Format(e.to_string()))?;
    std::fs::write(path, text)?;
    Ok(())
}

/// Write channels (all at the same rate) to CSV with a time column.
pub fn write_csv(rec: &Recording, path: &Path) -> IoResult<()> {
    use std::io::Write;
    if rec.channels.is_empty() {
        return Err(IoError::Format("recording has no channels".into()));
    }
    let fs = rec.channels[0].fs;
    if rec.channels.iter().any(|c| (c.fs - fs).abs() > 1e-9) {
        return Err(IoError::Unsupported("CSV export needs all channels at the same sampling rate".into()));
    }
    let n = rec.channels.iter().map(|c| c.len()).max().unwrap_or(0);
    ensure_parent(path)?;
    let mut f = std::io::BufWriter::new(std::fs::File::create(path)?);
    write!(f, "time_s")?;
    for c in &rec.channels {
        write!(f, ",{} [{}]", c.name, c.unit.symbol())?;
    }
    writeln!(f)?;
    for i in 0..n {
        write!(f, "{}", i as f64 / fs)?;
        for c in &rec.channels {
            match c.data.get(i) {
                Some(v) => write!(f, ",{v}")?,
                None => write!(f, ",")?,
            }
        }
        writeln!(f)?;
    }
    Ok(())
}

/// Result of the sampling-rate check (A7).
#[derive(Debug, Clone, PartialEq, serde::Serialize, serde::Deserialize)]
pub struct RateCheck {
    pub declared_fs: Option<f64>,
    pub estimated_fs: f64,
    pub median_dt_s: f64,
    pub dropped_samples: usize,
    pub duplicate_timestamps: usize,
    pub non_monotonic: usize,
    pub jitter_s: f64,
    pub mismatch_percent: Option<f64>,
    pub gaps: Vec<fiduwave_signal_model::Gap>,
    /// Many samples share one timestamp, so the rate comes from the whole duration.
    #[serde(default)]
    pub coarse_timestamps: bool,
}

impl RateCheck {
    /// One sentence for people.
    pub fn text(&self) -> String {
        let mut parts = vec![format!("{:.6} Hz from the timestamps", self.estimated_fs).replace(".000000", "")];
        if let Some(m) = self.mismatch_percent.filter(|m| *m > 0.5) {
            parts.push(format!("{m:.1}% away from the stated rate"));
        }
        parts.push(match self.dropped_samples {
            0 => "no missing samples".to_string(),
            1 => "one missing sample".to_string(),
            n => format!("{n} missing samples in {}", if self.gaps.len() == 1 { "one gap".to_string() } else { format!("{} gaps", self.gaps.len()) }),
        });
        if self.coarse_timestamps {
            parts.push("the timestamps are coarser than the samples, so the rate comes from the whole duration".to_string());
        } else if self.duplicate_timestamps > 0 {
            parts.push(format!("{} repeated timestamps", self.duplicate_timestamps));
        }
        if self.non_monotonic > 0 {
            parts.push(format!("{} timestamps run backwards", self.non_monotonic));
        }
        parts.push(format!("jitter {:.3} ms", 1000.0 * self.jitter_s));
        parts.join(", ")
    }
}

/// Events beside a recording: `NAME_events.tsv` (as in BIDS) or `NAME_events.csv` with the columns
/// onset, duration and a label (`trial_type`, `label`, `event` or `value`).
fn read_event_file(recording: &Path) -> Vec<fiduwave_signal_model::Event> {
    let Some(stem) = recording.file_stem().map(|s| s.to_string_lossy().to_string()) else { return Vec::new() };
    let base = stem.rsplit_once('_').map(|(b, _)| b.to_string()).unwrap_or_else(|| stem.clone());
    for name in [format!("{stem}_events.tsv"), format!("{stem}_events.csv"), format!("{base}_events.tsv")] {
        let Ok(text) = std::fs::read_to_string(recording.with_file_name(name)) else { continue };
        let mut lines = text.lines();
        let Some(head) = lines.next() else { continue };
        let mark = if head.contains('\t') { '\t' } else { ',' };
        let names: Vec<String> = head.split(mark).map(|h| h.trim().to_lowercase()).collect();
        let column = |options: &[&str]| options.iter().find_map(|o| names.iter().position(|n| n == o));
        let Some(onset) = column(&["onset", "time_s", "time", "start"]) else { continue };
        let (duration, label) = (column(&["duration", "duration_s"]), column(&["trial_type", "label", "event", "value", "type"]));
        return lines
            .filter_map(|l| {
                let cells: Vec<&str> = l.split(mark).map(|c| c.trim()).collect();
                Some(fiduwave_signal_model::Event {
                    time_s: cells.get(onset)?.parse().ok()?,
                    label: label.and_then(|i| cells.get(i)).unwrap_or(&"event").to_string(),
                    duration_s: duration.and_then(|i| cells.get(i)).and_then(|c| c.parse().ok()).filter(|d: &f64| *d > 0.0),
                    channel: None,
                    source: fiduwave_signal_model::EventSource::File,
                })
            })
            .collect();
    }
    Vec::new()
}

/// Write the events beside a recording as `NAME_events.tsv`.
pub fn write_event_file(rec: &Recording, recording: &Path) -> IoResult<()> {
    let stem = recording.file_stem().map(|s| s.to_string_lossy().to_string()).unwrap_or_default();
    let mut text = String::from("onset\tduration\ttrial_type\n");
    for e in &rec.events {
        text += &format!("{:.4}\t{}\t{}\n", e.time_s, e.duration_s.map(|d| format!("{d:.3}")).unwrap_or_else(|| "n/a".into()), e.label);
    }
    std::fs::write(recording.with_file_name(format!("{stem}_events.tsv")), text)?;
    Ok(())
}

/// A sampling rate computed from rounded timestamps, moved to the round number beside it when the
/// timestamps cannot tell the two apart.
fn nice_rate(fs: f64, relative_uncertainty: f64) -> f64 {
    let near = |x: f64| x > 0.0 && ((fs - x) / x).abs() <= relative_uncertainty + 1e-9;
    let whole = [fs.round(), (fs * 10.0).round() / 10.0, (fs * 100.0).round() / 100.0];
    if let Some(x) = whole.into_iter().find(|x| near(*x)) {
        return x;
    }
    // slow signals are given by their period: one volume every 3 s
    let period = 1.0 / fs;
    [period.round(), (period * 10.0).round() / 10.0, (period * 1000.0).round() / 1000.0]
        .into_iter()
        .filter(|p| *p > 0.0)
        .map(|p| 1.0 / p)
        .find(|x| near(*x))
        .unwrap_or(fs)
}

/// Compare declared sampling rate with timestamps; find dropped and duplicated samples.
///
/// The step between samples is the mean of all regular steps. That stays exact when the file has
/// rounded timestamps (0.0028, 0.0028, 0.0027 s at 360 Hz), where any single step would be wrong.
pub fn check_sampling_rate(t_s: &[f64], declared_fs: Option<f64>) -> Option<RateCheck> {
    if t_s.len() < 3 {
        return None;
    }
    let steps: Vec<f64> = t_s.windows(2).map(|w| w[1] - w[0]).collect();
    let non_monotonic = steps.iter().filter(|d| **d < 0.0).count();
    let mut positive: Vec<f64> = steps.iter().copied().filter(|d| *d > 0.0).collect();
    if positive.is_empty() {
        return None;
    }
    positive.sort_by(|a, b| a.total_cmp(b));
    let typical = positive[positive.len() / 2];
    let repeated = steps.iter().filter(|d| **d == 0.0).count();
    let coarse = repeated * 3 > steps.len();
    let regular: Vec<f64> = steps.iter().copied().filter(|d| *d > 0.5 * typical && *d < 1.5 * typical).collect();
    let n = regular.len().max(1) as f64;
    let (step, uncertainty) = if coarse {
        // samples that share a timestamp, counted between the first and the last change of the clock
        let changes: Vec<usize> = steps.iter().enumerate().filter(|(_, d)| **d > 0.0).map(|(i, _)| i).collect();
        let samples = (changes[changes.len() - 1] - changes[0]).max(1) as f64;
        (typical * (changes.len() - 1).max(1) as f64 / samples, 1.0 / samples)
    } else {
        let spread = regular.iter().copied().fold(f64::MIN, f64::max) - regular.iter().copied().fold(f64::MAX, f64::min);
        let mean = regular.iter().sum::<f64>() / n;
        (mean, spread.max(0.0) / (n * mean))
    };
    if !(step.is_finite() && step > 0.0) {
        return None;
    }
    let estimated_fs = nice_rate(1.0 / step, uncertainty);
    let step = 1.0 / estimated_fs;
    let mut gaps = Vec::new();
    let mut dropped = 0;
    let mut duplicates = 0;
    for (i, d) in steps.iter().enumerate() {
        if *d > 1.5 * typical {
            dropped += if coarse { ((d - typical) / step).round() as usize } else { ((d / step).round() as usize).saturating_sub(1) };
            gaps.push(fiduwave_signal_model::Gap {
                start_s: t_s[i],
                end_s: t_s[i + 1],
                reason: fiduwave_signal_model::GapReason::DroppedSamples,
                filled: false,
            });
        } else if *d >= 0.0 && *d < 0.5 * typical {
            duplicates += 1;
        }
    }
    let jitter = if regular.len() > 1 && !coarse {
        let m = regular.iter().sum::<f64>() / n;
        (regular.iter().map(|d| (d - m) * (d - m)).sum::<f64>() / (n - 1.0)).sqrt()
    } else {
        0.0
    };
    Some(RateCheck {
        declared_fs,
        estimated_fs,
        median_dt_s: step,
        dropped_samples: dropped,
        duplicate_timestamps: duplicates,
        non_monotonic,
        jitter_s: jitter,
        mismatch_percent: declared_fs.map(|f| 100.0 * (estimated_fs - f).abs() / f),
        gaps,
        coarse_timestamps: coarse,
    })
}

/// The place of every row on a regular time grid, for a file whose timestamps show missing samples.
/// `None` when nothing is missing or when the timestamps are not regular enough to trust.
pub(crate) fn places_on_grid(t_s: &[f64], check: &RateCheck) -> IoResult<Option<Vec<usize>>> {
    let step = check.median_dt_s;
    if check.dropped_samples == 0 || check.non_monotonic > 0 || check.duplicate_timestamps > 0 || check.coarse_timestamps {
        return Ok(None);
    }
    let regular = t_s.windows(2).filter(|w| ((w[1] - w[0]) / step - 1.0).abs() < 0.5).count();
    if (regular as f64) < 0.9 * (t_s.len() - 1) as f64 {
        return Ok(None);
    }
    if check.dropped_samples > 50_000_000 {
        return Err(IoError::Format(format!(
            "the timestamps jump over {:.0} s of missing data; split the file into its parts first",
            check.dropped_samples as f64 * step
        )));
    }
    let mut places = Vec::with_capacity(t_s.len());
    let mut at = 0usize;
    places.push(at);
    for w in t_s.windows(2) {
        at += (((w[1] - w[0]) / step).round() as usize).max(1);
        places.push(at);
    }
    Ok(Some(places))
}

/// Put a column on the regular grid; what the device did not record becomes a missing sample.
pub(crate) fn spread_on_grid(places: &[usize], column: &[f64]) -> Vec<f64> {
    let mut full = vec![f64::NAN; places.last().map_or(0, |l| l + 1)];
    for (place, value) in places.iter().zip(column) {
        full[*place] = *value;
    }
    full
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn files_are_known_by_name_or_content() {
        let dir = std::env::temp_dir().join(format!("fiduwave_formats_{}", std::process::id()));
        std::fs::create_dir_all(&dir).unwrap();
        let file = |name: &str, bytes: &[u8]| {
            let path = dir.join(name);
            std::fs::write(&path, bytes).unwrap();
            path
        };
        let raw: Vec<u8> = (0..400i16).flat_map(|v| v.to_le_bytes()).collect();
        assert_eq!(format_of(&file("a.dat", &raw)).unwrap(), Format::Raw);
        assert_eq!(format_of(&file("b.dat", b"1 2\n3 4\n")).unwrap(), Format::Csv);
        assert_eq!(format_of(&file("c.log", b"time_s,x\n0,1\n")).unwrap(), Format::Csv);
        assert!(format_of(&file("d.acq", &raw)).unwrap_err().to_string().contains("AcqKnowledge"));
        assert!(matches!(import(&dir.join("a.dat"), &ImportOptions::default()), Err(IoError::Incomplete(_))));
        assert!(format_of(&dir.join("missing.xyz")).unwrap_err().to_string().contains("no file"));
        std::fs::remove_dir_all(&dir).ok();
    }

    #[test]
    fn rate_check_finds_dropped_samples() {
        let mut t: Vec<f64> = (0..100).map(|i| i as f64 / 100.0).collect();
        t.remove(50);
        t.remove(50);
        let r = check_sampling_rate(&t, Some(100.0)).unwrap();
        assert!((r.estimated_fs - 100.0).abs() < 1e-9);
        assert_eq!(r.dropped_samples, 2);
        assert_eq!(r.gaps.len(), 1);
        assert_eq!(r.duplicate_timestamps, 0);
    }

    #[test]
    fn rounded_timestamps_give_the_true_rate() {
        // 360 Hz written with four decimals: 0.0028, 0.0028, 0.0027 ...
        let t: Vec<f64> = (0..3600).map(|i| (i as f64 / 360.0 * 1e4).round() / 1e4).collect();
        assert_eq!(check_sampling_rate(&t, None).unwrap().estimated_fs, 360.0);
        // and in whole milliseconds
        let t: Vec<f64> = (0..3600).map(|i| (i as f64 / 360.0 * 1e3).round() / 1e3).collect();
        let r = check_sampling_rate(&t, None).unwrap();
        assert!((r.estimated_fs - 360.0).abs() < 0.02, "{r:?}");
        assert_eq!(r.dropped_samples, 0);
        // a clock that really runs at another rate is not rounded away
        let t: Vec<f64> = (0..50_000).map(|i| i as f64 / 1000.05).collect();
        assert!((check_sampling_rate(&t, None).unwrap().estimated_fs - 1000.05).abs() < 1e-4);
        // one volume every 3 s
        let t: Vec<f64> = (0..100).map(|i| i as f64 * 3.0).collect();
        assert_eq!(check_sampling_rate(&t, None).unwrap().estimated_fs, 1.0 / 3.0);
    }

    #[test]
    fn timestamps_in_whole_seconds_still_give_the_rate() {
        let t: Vec<f64> = (0..5000).map(|i| (i as f64 / 250.0).floor()).collect();
        let r = check_sampling_rate(&t, None).unwrap();
        assert!(r.coarse_timestamps);
        assert_eq!(r.estimated_fs, 250.0);
        assert!(r.text().contains("coarser"));
        assert_eq!(places_on_grid(&t, &r).unwrap(), None);
    }

    #[test]
    fn a_gap_in_rounded_timestamps_has_the_right_length() {
        let index: Vec<usize> = (0..7200).filter(|i| !(1000..2500).contains(i)).collect();
        let t: Vec<f64> = index.iter().map(|i| 5.0 + (*i as f64 / 360.0 * 1e4).round() / 1e4).collect();
        let r = check_sampling_rate(&t, None).unwrap();
        assert_eq!((r.dropped_samples, r.gaps.len()), (1500, 1));
        assert_eq!(places_on_grid(&t, &r).unwrap().unwrap(), index);
    }
}
