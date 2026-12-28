//! CSV / TXT / TSV import: the text itself, its delimiter and its comments. What the rows mean is
//! worked out in `table`.

use crate::table::{Cell, Table};
use crate::{ImportOptions, IoResult, source_file};
use fiduwave_signal_model::Recording;
use std::path::Path;

/// The text of a file, whatever its encoding: UTF-8, UTF-16 as Excel writes it, or Windows-1252.
pub fn read_text(path: &Path) -> IoResult<String> {
    Ok(decode(std::fs::read(path)?))
}

fn decode(bytes: Vec<u8>) -> String {
    let wide =
        |rest: &[u8], order: fn([u8; 2]) -> u16| String::from_utf16_lossy(&rest.chunks_exact(2).map(|c| order([c[0], c[1]])).collect::<Vec<_>>());
    match bytes.as_slice() {
        [0xFF, 0xFE, rest @ ..] => return wide(rest, u16::from_le_bytes),
        [0xFE, 0xFF, rest @ ..] => return wide(rest, u16::from_be_bytes),
        [0xEF, 0xBB, 0xBF, rest @ ..] => return String::from_utf8_lossy(rest).into_owned(),
        _ => {}
    }
    // in the older Windows encoding the µ of µV is one byte
    String::from_utf8(bytes).unwrap_or_else(|e| e.into_bytes().iter().map(|b| *b as char).collect())
}

fn cells(line: &str, delimiter: char) -> Vec<Cell<'_>> {
    if delimiter == ' ' { line.split_whitespace().map(Cell::parse).collect() } else { line.split(delimiter).map(Cell::parse).collect() }
}

/// The delimiter that splits most lines into the same number of columns.
pub fn sniff_delimiter(lines: &[&str]) -> char {
    // the lines at the top may be a title or a description: those further down count
    let from = (lines.len() / 2).min(200);
    let sample = &lines[from..lines.len().min(from + 30)];
    let mut best = (0, 0, ',');
    for d in ['\t', ';', ',', '|', ' '] {
        let mut counts: Vec<usize> = sample.iter().map(|l| if d == ' ' { l.split_whitespace().count() } else { l.split(d).count() }).collect();
        counts.sort_unstable();
        let Some((usual, columns)) = counts.chunk_by(|a, b| a == b).map(|c| (c.len(), c[0])).max() else { continue };
        // a decimal comma beside a semicolon or a tab is no delimiter: the first of equals wins
        if columns > 1 && usual > best.0 {
            best = (usual, columns, d);
        }
    }
    let commas = |l: &str| l.matches(',').count();
    if best.2 == ',' && !sample.is_empty() && sample.iter().all(|l| !l.contains('.') && commas(l) > 0) {
        // decimal commas between spaces, or in a single column below a name without a comma
        let spaced = sample.iter().all(|l| l.split_whitespace().count() == commas(l) && commas(l) > 1);
        let single = best.1 == 2 && commas(lines[0]) == 0;
        if spaced || single {
            return if spaced { ' ' } else { ';' };
        }
    }
    best.2
}

pub fn parse_table(text: &str) -> IoResult<Table> {
    let mut comments = Vec::new();
    let mut lines: Vec<&str> = text
        .trim_start_matches('\u{feff}')
        .lines()
        .filter(|l| {
            let t = l.trim();
            let comment = t.starts_with('#') || t.starts_with("//") || t.starts_with('%');
            if comment {
                comments.push(t.to_string());
            }
            !comment && !t.is_empty()
        })
        .collect();
    // Excel and Shimmer name the delimiter in the first line
    let mut delimiter = None;
    if let Some(named) = lines
        .first()
        .and_then(|l| l.trim_start_matches('"').to_lowercase().strip_prefix("sep=").map(|_| l.trim_matches('"').chars().nth(4).unwrap_or('\t')))
    {
        delimiter = Some(named);
        lines.remove(0);
    }
    let d = delimiter.unwrap_or_else(|| sniff_delimiter(&lines));
    Table::from_rows(lines.into_iter().map(|l| cells(l, d)), d, comments)
}

pub fn read(path: &Path, opts: &ImportOptions) -> IoResult<Recording> {
    let table = parse_table(&read_text(path)?)?;
    let source = source_file(path, "csv")?;
    let mut rec = match crate::vendor::empatica(&table, path) {
        Some(rec) => rec,
        None => table.into_recording(path, opts)?,
    };
    rec.source = Some(source);
    Ok(rec)
}

#[cfg(test)]
mod tests {
    use super::*;
    use fiduwave_signal_model::{SignalType, Unit};

    fn file(name: &str, content: &[u8]) -> std::path::PathBuf {
        let dir = std::env::temp_dir().join(format!("fiduwave_csv_{}", std::process::id()));
        std::fs::create_dir_all(&dir).unwrap();
        let path = dir.join(name);
        std::fs::write(&path, content).unwrap();
        path
    }

    #[test]
    fn parses_header_and_time() {
        let text = "time_s,ECG [mV],ppg\n0,0.1,1\n0.004,0.2,2\n0.008,0.3,3\n0.012,0.4,4\n";
        let t = parse_table(text).unwrap();
        assert!(t.has_header);
        assert_eq!(t.delimiter, ',');
        assert_eq!(t.time_column(None), Some(0));
        let rec = read(&file("a.csv", text.as_bytes()), &ImportOptions::default()).unwrap();
        assert_eq!(rec.channels.len(), 2);
        assert!((rec.channels[0].fs - 250.0).abs() < 1e-6);
        assert_eq!(rec.channels[0].unit, Unit::Millivolt);
        assert_eq!(rec.channels[0].signal_type, SignalType::Ecg);
        assert_eq!(rec.channels[1].signal_type, SignalType::Ppg);
    }

    /// Samples after a gap stay at their true time; the missing ones are marked as missing.
    #[test]
    fn dropped_samples_leave_a_hole_at_the_right_place() {
        let mut text = String::from("time_s,ECG [mV]\n");
        for i in (0..500).filter(|i| !(200..225).contains(i)) {
            text += &format!("{},{}\n", 10.0 + i as f64 / 100.0, i);
        }
        let rec = read(&file("gap.csv", text.as_bytes()), &ImportOptions::default()).unwrap();
        let x = &rec.channels[0].data;
        assert_eq!(x.len(), 500);
        assert_eq!(x.iter().filter(|v| v.is_nan()).count(), 25);
        assert_eq!(x[300], 300.0);
        assert!((rec.gaps[0].start_s - 1.99).abs() < 1e-9, "{:?}", rec.gaps);
        assert!(rec.metadata.context["timestamps"].contains("25 missing"));
    }

    #[test]
    fn sniffs_semicolons_and_no_header() {
        let t = parse_table("1;2\n3;4\n5;6\n").unwrap();
        assert_eq!(t.delimiter, ';');
        assert!(!t.has_header);
        assert_eq!(t.columns[1], vec![2.0, 4.0, 6.0]);
        // decimal commas between tabs
        let t = parse_table("Zeit\tEKG\n0,000\t1,5\n0,004\t1,25\n0,008\t-0,5\n").unwrap();
        assert_eq!((t.delimiter, t.columns[1].as_slice()), ('\t', [1.5, 1.25, -0.5].as_slice()));
        assert_eq!(t.time_column(None), Some(0));
        // the same between spaces, and in one column
        let t = parse_table("0,000 1,5\n0,004 1,25\n0,008 -0,5\n").unwrap();
        assert_eq!((t.delimiter, t.columns[1].as_slice()), (' ', [1.5, 1.25, -0.5].as_slice()));
        let t = parse_table("EKG\n0,125\n0,250\n").unwrap();
        assert_eq!((t.columns.len(), t.columns[0].as_slice()), (1, [0.125, 0.25].as_slice()));
        // names that pandas gives to columns without names are no samples, but a matrix stays whole
        let text = "0,1,2\n0.5,0.1,7\n0.6,0.3,9\n0.7,0.2,1\n";
        assert_eq!(parse_table(text).unwrap().rows(), 4);
        assert_eq!(read(&file("pandas.csv", text.as_bytes()), &ImportOptions::default()).unwrap().channels[0].data, vec![0.1, 0.3, 0.2]);
    }

    #[test]
    fn every_usual_encoding_is_read() {
        let text = "time_s,EDA [µS]\n0,1\n0.25,2\n0.5,3\n";
        let latin: Vec<u8> = text.chars().map(|c| c as u32 as u8).collect();
        let wide: Vec<u8> = [0xFFu8, 0xFE].into_iter().chain(text.encode_utf16().flat_map(|u| u.to_le_bytes())).collect();
        let marked: Vec<u8> = [0xEFu8, 0xBB, 0xBF].into_iter().chain(text.bytes()).collect();
        for (name, bytes) in [("latin.csv", latin), ("wide.csv", wide), ("marked.csv", marked)] {
            let rec = read(&file(name, &bytes), &ImportOptions::default()).unwrap_or_else(|e| panic!("{name}: {e}"));
            assert_eq!((rec.channels.len(), rec.channels[0].fs, rec.channels[0].unit), (1, 4.0, Unit::Microsiemens), "{name}");
        }
    }
}
