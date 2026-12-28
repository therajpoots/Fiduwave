//! Excel (.xlsx/.xlsm/.xlsb/.xls) and OpenDocument (.ods) import through `calamine`; the rows mean
//! the same as in a text file.

use crate::table::{Cell, Table, clock};
use crate::{ImportOptions, IoError, IoResult, source_file};
use calamine::{Data, Reader, open_workbook_auto};
use fiduwave_signal_model::Recording;
use std::borrow::Cow;
use std::path::Path;

fn cell(d: &Data) -> Cell<'_> {
    match d {
        Data::Float(v) => Cell::Number(*v),
        Data::Int(v) => Cell::Number(*v as f64),
        Data::Bool(v) => Cell::Number(if *v { 1.0 } else { 0.0 }),
        Data::String(s) => Cell::parse(s),
        // days since 1900
        Data::DateTime(t) => Cell::Clock(t.as_f64() * 86_400.0),
        Data::DateTimeIso(s) | Data::DurationIso(s) => clock(s).map_or(Cell::Text(Cow::Borrowed(s)), Cell::Clock),
        _ => Cell::Empty,
    }
}

/// The names of the sheets.
pub fn sheets(path: &Path) -> IoResult<Vec<String>> {
    Ok(open_workbook_auto(path).map_err(|e| IoError::Format(format!("spreadsheet: {e}")))?.sheet_names().to_vec())
}

/// Read the first sheet, or the one with this name, into a table.
pub fn read_table(path: &Path, sheet: Option<&str>) -> IoResult<(String, Table)> {
    let mut wb = open_workbook_auto(path).map_err(|e| IoError::Format(format!("spreadsheet: {e}")))?;
    let names = wb.sheet_names().to_vec();
    let name = match sheet {
        Some(s) => names
            .iter()
            .find(|n| n.eq_ignore_ascii_case(s))
            .cloned()
            .ok_or_else(|| IoError::Format(format!("sheet '{s}' not found; sheets: {}", names.join(", "))))?,
        None => names.first().cloned().ok_or_else(|| IoError::Format("workbook has no sheets".into()))?,
    };
    let range = wb.worksheet_range(&name).map_err(|e| IoError::Format(format!("sheet {name}: {e}")))?;
    let rows = range.rows().map(|r| r.iter().map(cell).collect::<Vec<_>>()).filter(|r| r.iter().any(|c| *c != Cell::Empty));
    let table = Table::from_rows(rows, '\t', Vec::new())?;
    Ok((name, table))
}

pub fn read(path: &Path, opts: &ImportOptions) -> IoResult<Recording> {
    let (sheet, table) = read_table(path, opts.sheet.as_deref())?;
    let mut rec = table.into_recording(path, opts)?;
    rec.source = Some(source_file(path, "xlsx")?);
    let above = rec.metadata.notes.take().map(|n| format!("\n{n}")).unwrap_or_default();
    rec.metadata.notes = Some(format!("sheet '{sheet}'{above}"));
    Ok(rec)
}
