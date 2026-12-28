//! Text files of devices whose layout cannot be understood from the file alone.

use crate::table::Table;
use fiduwave_signal_model::{Channel, Recording, SignalType, Unit};
use std::path::Path;

/// Empatica E4: `BVP.csv`, `EDA.csv`, `ACC.csv`, `TEMP.csv` and `HR.csv` have no names. The first
/// line is the start in seconds since 1970, the second the sampling rate, both once per column.
pub fn empatica(table: &Table, path: &Path) -> Option<Recording> {
    if table.has_header || table.rows() < 4 || table.columns.len() > 3 {
        return None;
    }
    let line = |row: usize| table.columns.iter().map(move |c| c[row]);
    let start = table.columns[0][0];
    let fs = table.columns[0][1];
    let same = line(0).all(|v| v == start) && line(1).all(|v| v == fs);
    if !same || !(1.0e9..1.0e10).contains(&start) || !matches!(fs, 1.0 | 4.0 | 8.0 | 16.0 | 32.0 | 64.0 | 128.0) {
        return None;
    }
    let stem = path.file_stem()?.to_string_lossy().to_uppercase();
    let (names, kind, unit, scale): (&[&str], _, _, f64) = match (stem.as_str(), table.columns.len()) {
        (s, 1) if s.contains("BVP") => (&["BVP"], SignalType::Ppg, Unit::Au, 1.0),
        (s, 1) if s.contains("EDA") => (&["EDA"], SignalType::Eda, Unit::Microsiemens, 1.0),
        (s, 1) if s.contains("TEMP") => (&["Skin temperature"], SignalType::Temperature, Unit::Celsius, 1.0),
        (s, 1) if s.contains("HR") => (&["Heart rate"], SignalType::Unknown, Unit::BeatsPerMinute, 1.0),
        // the accelerometer counts in steps of 1/64 g
        (_, 3) => (&["ACC x", "ACC y", "ACC z"], SignalType::Accelerometer, Unit::G, 1.0 / 64.0),
        _ => (&["signal"], SignalType::Unknown, Unit::Au, 1.0),
    };
    let mut rec = Recording::new(path.file_stem()?.to_string_lossy());
    for (name, column) in names.iter().zip(&table.columns) {
        rec.channels.push(Channel::new(*name, kind, unit, fs, column[2..].iter().map(|v| v * scale).collect()));
    }
    rec.metadata.device = Some("Empatica E4".into());
    rec.metadata.context.insert("timestamps".into(), format!("{fs} Hz as the second line of this Empatica file says"));
    Some(rec)
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn empatica_files_carry_their_rate_in_the_second_line() {
        let eda = crate::csv_text::parse_table("1615900000.0\n4.0\n0.1\n0.2\n0.3\n").unwrap();
        let rec = empatica(&eda, Path::new("EDA.csv")).unwrap();
        assert_eq!(
            (rec.channels[0].fs, rec.channels[0].data.as_slice(), rec.channels[0].unit),
            (4.0, [0.1, 0.2, 0.3].as_slice(), Unit::Microsiemens)
        );
        let acc = crate::csv_text::parse_table("1615900000,1615900000,1615900000\n32,32,32\n0,64,-64\n1,2,3\n").unwrap();
        let rec = empatica(&acc, Path::new("ACC.csv")).unwrap();
        assert_eq!((rec.channels.len(), rec.channels[1].data[0], rec.channels[2].data[0]), (3, 1.0, -1.0));
        let other = crate::csv_text::parse_table("1\n2\n3\n4\n5\n").unwrap();
        assert!(empatica(&other, Path::new("EDA.csv")).is_none());
    }
}
