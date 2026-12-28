//! Files: MAT files (read and write), text and spreadsheet matrices, recordings of every format
//! Fiduwave imports, WAV audio, simple file handles, paths and folders.

use super::{Builtin, arg_f64, arg_mat, arg_str, need, opt_str, ret};
use crate::error::{MlError, MlResult};
use crate::interp::Interp;
use crate::reg;
use crate::value::{Cell, Matrix, Struct, Value};
use fiduwave_io::ImportOptions;
use fiduwave_signal_model::Recording;
use std::path::{Path, PathBuf};

/// An open file handle (`fopen`).
#[derive(Clone, Debug, Default)]
pub struct OpenFile {
    pub path: PathBuf,
    pub content: String,
    pub cursor: usize,
    pub writing: bool,
    pub dirty: bool,
}

fn resolve(interp: &Interp, name: &str) -> PathBuf {
    let p = PathBuf::from(name);
    if p.is_relative() {
        if let Some(dir) = &interp.script_dir {
            let c = dir.join(&p);
            if c.exists() || !p.exists() {
                return c;
            }
        }
    }
    p
}

fn io_err(what: &str, path: &Path, e: impl std::fmt::Display) -> MlError {
    MlError::new("MATLAB:fileio", format!("{what} {}: {e}", path.display()))
}

// ---------------------------------------------------------------------- MAT v5 writer

fn mat_element(ty: u32, data: &[u8]) -> Vec<u8> {
    let mut v = Vec::with_capacity(8 + data.len() + 8);
    v.extend_from_slice(&ty.to_le_bytes());
    v.extend_from_slice(&(data.len() as u32).to_le_bytes());
    v.extend_from_slice(data);
    while v.len() % 8 != 0 {
        v.push(0);
    }
    v
}

fn mat_matrix(name: &str, v: &Value) -> Vec<u8> {
    let mut body = Vec::new();
    let dims = |r: usize, c: usize| -> Vec<u8> {
        let mut d = Vec::new();
        d.extend_from_slice(&(r as i32).to_le_bytes());
        d.extend_from_slice(&(c as i32).to_le_bytes());
        d
    };
    match v {
        Value::Str(s) => {
            body.extend(mat_element(6, &[4u8, 0, 0, 0, 0, 0, 0, 0]));
            let n = s.chars().count();
            body.extend(mat_element(5, &dims(if n == 0 { 0 } else { 1 }, n)));
            body.extend(mat_element(1, name.as_bytes()));
            let mut d = Vec::new();
            for ch in s.chars() {
                d.extend_from_slice(&(ch as u32 as u16).to_le_bytes());
            }
            body.extend(mat_element(4, &d));
        }
        Value::Cell(c) => {
            body.extend(mat_element(6, &[1u8, 0, 0, 0, 0, 0, 0, 0]));
            body.extend(mat_element(5, &dims(c.rows, c.cols)));
            body.extend(mat_element(1, name.as_bytes()));
            for item in &c.items {
                body.extend(mat_matrix("", item));
            }
        }
        Value::Struct(s) => {
            body.extend(mat_element(6, &[2u8, 0, 0, 0, 0, 0, 0, 0]));
            body.extend(mat_element(5, &dims(1, 1)));
            body.extend(mat_element(1, name.as_bytes()));
            body.extend(mat_element(5, &32i32.to_le_bytes()));
            let mut names = Vec::new();
            for (k, _) in &s.fields {
                let mut n = k.as_bytes().to_vec();
                n.truncate(31);
                n.resize(32, 0);
                names.extend(n);
            }
            body.extend(mat_element(1, &names));
            for (_, fv) in &s.fields {
                body.extend(mat_matrix("", fv));
            }
        }
        Value::Func(f) => return mat_matrix(name, &Value::Str(f.text.clone())),
        Value::Colon => return mat_matrix(name, &Value::str(":")),
        Value::Num(m) => {
            let class = if m.logical { 9u8 } else { 6u8 };
            let flag2 = (if m.is_complex() { 0x08u8 } else { 0 }) | (if m.logical { 0x02 } else { 0 });
            body.extend(mat_element(6, &[class, flag2, 0, 0, 0, 0, 0, 0]));
            body.extend(mat_element(5, &dims(m.rows, m.cols)));
            body.extend(mat_element(1, name.as_bytes()));
            if m.logical {
                let d: Vec<u8> = m.re.iter().map(|x| if *x != 0.0 { 1u8 } else { 0 }).collect();
                body.extend(mat_element(2, &d));
            } else {
                let mut d = Vec::with_capacity(m.numel() * 8);
                for x in &m.re {
                    d.extend_from_slice(&x.to_le_bytes());
                }
                body.extend(mat_element(9, &d));
                if let Some(im) = &m.im {
                    let mut d = Vec::with_capacity(m.numel() * 8);
                    for x in im {
                        d.extend_from_slice(&x.to_le_bytes());
                    }
                    body.extend(mat_element(9, &d));
                }
            }
        }
    }
    mat_element(14, &body)
}

pub fn write_mat(path: &Path, vars: &[(String, Value)]) -> MlResult<()> {
    let mut f = vec![0u8; 128];
    let text = format!("MATLAB 5.0 MAT-file, Platform: Fiduwave, Created on: {}", super::env::now_text());
    let bytes = text.as_bytes();
    f[..bytes.len().min(116)].copy_from_slice(&bytes[..bytes.len().min(116)]);
    for b in f.iter_mut().take(116).skip(bytes.len()) {
        *b = b' ';
    }
    f[124..126].copy_from_slice(&0x0100u16.to_le_bytes());
    f[126..128].copy_from_slice(b"IM");
    for (name, v) in vars {
        f.extend(mat_matrix(name, v));
    }
    std::fs::write(path, f).map_err(|e| io_err("Cannot write", path, e))
}

fn read_mat(path: &Path) -> MlResult<Vec<(String, Value)>> {
    let bytes = std::fs::read(path).map_err(|e| io_err("Cannot read", path, e))?;
    let arrays = fiduwave_io::mat::parse(&bytes).map_err(|e| io_err("Cannot parse", path, e))?;
    let mut out: Vec<(String, Value)> = Vec::new();
    for a in arrays {
        let v = match a.text {
            Some(t) => Value::Str(t),
            None => Value::Num(match a.imag {
                Some(im) => Matrix::new_complex(a.rows, a.cols, a.data, im),
                None => Matrix::new(a.rows, a.cols, a.data),
            }),
        };
        // struct fields arrive as "name.field": rebuild the struct
        if let Some((base, field)) = a.name.split_once('.') {
            let field = field.to_string();
            match out.iter_mut().find(|(n, _)| n == base) {
                Some((_, Value::Struct(s))) => s.set(&field, v),
                _ => {
                    let mut s = Struct::new();
                    s.set(&field, v);
                    out.push((base.to_string(), Value::Struct(s)));
                }
            }
        } else {
            out.push((a.name, v));
        }
    }
    Ok(out)
}

fn recording_to_struct(rec: &Recording) -> Value {
    let mut s = Struct::new();
    s.set("name", Value::Str(rec.id.clone()));
    let names: Vec<Value> = rec.channels.iter().map(|c| Value::Str(c.name.clone())).collect();
    s.set("channels", Value::Cell(Cell::row(names)));
    s.set("units", Value::Cell(Cell::row(rec.channels.iter().map(|c| Value::Str(c.unit.symbol().to_string())).collect())));
    s.set("types", Value::Cell(Cell::row(rec.channels.iter().map(|c| Value::Str(c.signal_type.as_str().to_string())).collect())));
    let fs = rec.channels.first().map(|c| c.fs).unwrap_or(0.0);
    s.set("fs", Value::scalar(fs));
    let n = rec.channels.iter().map(|c| c.len()).max().unwrap_or(0);
    let mut data = Matrix::filled(n, rec.channels.len(), f64::NAN);
    for (j, c) in rec.channels.iter().enumerate() {
        for (i, v) in c.data.iter().enumerate() {
            data.set(i, j, *v);
        }
    }
    s.set("data", Value::Num(data));
    s.set("t", Value::col((0..n).map(|i| i as f64 / fs.max(1e-12)).collect()));
    let mut ev = Struct::new();
    ev.set("time", Value::col(rec.events.iter().map(|e| e.time_s).collect()));
    ev.set("label", Value::Cell(Cell::col(rec.events.iter().map(|e| Value::Str(e.label.clone())).collect())));
    s.set("events", Value::Struct(ev));
    Value::Struct(s)
}

fn read_table_matrix(path: &Path) -> MlResult<Matrix> {
    let text = fiduwave_io::csv_text::read_text(path).map_err(|e| io_err("Cannot read", path, e))?;
    let table = fiduwave_io::csv_text::parse_table(&text).map_err(|e| io_err("Cannot parse", path, e))?;
    let rows = table.columns.iter().map(|c| c.len()).max().unwrap_or(0);
    let mut m = Matrix::filled(rows, table.columns.len(), f64::NAN);
    for (j, col) in table.columns.iter().enumerate() {
        for (i, v) in col.iter().enumerate() {
            m.set(i, j, *v);
        }
    }
    Ok(m)
}

fn write_delimited(path: &Path, m: &Matrix, delim: &str, precision: usize) -> MlResult<()> {
    let mut out = String::new();
    for i in 0..m.rows {
        let row: Vec<String> = (0..m.cols).map(|j| crate::format::format_g(m.get(i, j), precision)).collect();
        out.push_str(&row.join(delim));
        out.push('\n');
    }
    std::fs::write(path, out).map_err(|e| io_err("Cannot write", path, e))
}

pub fn write_to_fid(interp: &mut Interp, fid: i64, s: &str) -> MlResult<()> {
    match interp.open_files.get_mut(&fid) {
        Some(f) => {
            f.content.push_str(s);
            f.dirty = true;
            Ok(())
        }
        None => Err(MlError::new("MATLAB:badfid", format!("Invalid file identifier {fid}. Use fopen to open a file."))),
    }
}

fn flush_file(f: &OpenFile) -> MlResult<()> {
    if f.writing && f.dirty {
        std::fs::write(&f.path, &f.content).map_err(|e| io_err("Cannot write", &f.path, e))?;
    }
    Ok(())
}

fn load_fn(interp: &mut Interp, args: Vec<Value>, nargout: usize) -> MlResult<Vec<Value>> {
    need(&args, 1, "load")?;
    let name = arg_str(&args, 0, "load")?;
    let path = resolve(interp, &name);
    let ext = path.extension().and_then(|e| e.to_str()).unwrap_or("").to_ascii_lowercase();
    let wanted: Vec<String> = args.iter().skip(1).filter_map(|a| a.as_str().map(|s| s.to_string())).filter(|s| !s.starts_with('-')).collect();
    if ext == "mat" {
        let vars = read_mat(&path)?;
        let vars: Vec<(String, Value)> = if wanted.is_empty() { vars } else { vars.into_iter().filter(|(n, _)| wanted.contains(n)).collect() };
        if nargout >= 1 {
            let mut s = Struct::new();
            for (n, v) in vars {
                s.set(&n, v);
            }
            return ret(Value::Struct(s));
        }
        for (n, v) in vars {
            interp.set_var(&n, v);
        }
        return Ok(Vec::new());
    }
    if matches!(ext.as_str(), "csv" | "txt" | "tsv" | "dat" | "asc") {
        let m = read_table_matrix(&path)?;
        if nargout >= 1 {
            return ret(Value::Num(m));
        }
        let var = path
            .file_stem()
            .map(|s| s.to_string_lossy().to_string())
            .unwrap_or_else(|| "data".into())
            .replace(|c: char| !c.is_alphanumeric() && c != '_', "_");
        interp.set_var(&var, Value::Num(m));
        return Ok(Vec::new());
    }
    // any recording format Fiduwave imports: a struct with the channels
    let rec = fiduwave_io::import(&path, &ImportOptions::default()).map_err(|e| io_err("Cannot import", &path, e))?;
    let s = recording_to_struct(&rec);
    if nargout >= 1 {
        return ret(s);
    }
    interp.set_var("recording", s);
    Ok(Vec::new())
}

fn save_fn(interp: &mut Interp, args: Vec<Value>, _n: usize) -> MlResult<Vec<Value>> {
    need(&args, 1, "save")?;
    let name = arg_str(&args, 0, "save")?;
    let mut path = resolve(interp, &name);
    if path.extension().is_none() {
        path.set_extension("mat");
    }
    let flags: Vec<String> = args.iter().skip(1).filter_map(|a| a.as_str().map(|s| s.to_string())).collect();
    let ascii = flags.iter().any(|f| f == "-ascii");
    let names: Vec<String> = flags.into_iter().filter(|f| !f.starts_with('-')).collect();
    let all = interp.variables();
    let vars: Vec<(String, Value)> = if names.is_empty() {
        all
    } else {
        let mut out = Vec::new();
        for n in &names {
            match all.iter().find(|(k, _)| k == n) {
                Some(v) => out.push(v.clone()),
                None => return Err(MlError::new("MATLAB:save:variableNotFound", format!("Variable '{n}' not found."))),
            }
        }
        out
    };
    if ascii || path.extension().and_then(|e| e.to_str()).map(|e| matches!(e, "txt" | "csv" | "dat")).unwrap_or(false) {
        let mut text = String::new();
        for (_, v) in &vars {
            if let Ok(m) = v.to_matrix() {
                for i in 0..m.rows {
                    // eight digits in columns, as MATLAB writes text; a CSV file gets commas
                    let row = (0..m.cols).map(|j| crate::format::scientific(m.get(i, j), 7));
                    if path.extension().is_some_and(|e| e == "csv") {
                        text.push_str(&row.collect::<Vec<_>>().join(","));
                    } else {
                        row.for_each(|v| text += &format!("{v:>16}"));
                    }
                    text.push('\n');
                }
            }
        }
        std::fs::write(&path, text).map_err(|e| io_err("Cannot write", &path, e))?;
        return Ok(Vec::new());
    }
    write_mat(&path, &vars)?;
    Ok(Vec::new())
}

fn readmatrix_fn(interp: &mut Interp, args: Vec<Value>, _n: usize) -> MlResult<Vec<Value>> {
    let name = arg_str(&args, 0, "readmatrix")?;
    let path = resolve(interp, &name);
    let ext = path.extension().and_then(|e| e.to_str()).unwrap_or("").to_ascii_lowercase();
    if matches!(ext.as_str(), "xlsx" | "xls") {
        let rec = fiduwave_io::import(&path, &ImportOptions::default()).map_err(|e| io_err("Cannot import", &path, e))?;
        if let Value::Struct(s) = recording_to_struct(&rec) {
            if let Some(d) = s.get("data") {
                return ret(d.clone());
            }
        }
        return ret(Value::empty());
    }
    ret(Value::Num(read_table_matrix(&path)?))
}

fn readtable_fn(interp: &mut Interp, args: Vec<Value>, _n: usize) -> MlResult<Vec<Value>> {
    let name = arg_str(&args, 0, "readtable")?;
    let path = resolve(interp, &name);
    let text = fiduwave_io::csv_text::read_text(&path).map_err(|e| io_err("Cannot read", &path, e))?;
    let table = fiduwave_io::csv_text::parse_table(&text).map_err(|e| io_err("Cannot parse", &path, e))?;
    let mut s = Struct::new();
    for (j, col) in table.columns.iter().enumerate() {
        let header = table.headers.get(j).cloned().filter(|h| !h.is_empty()).unwrap_or_else(|| format!("Var{}", j + 1));
        let field: String = header.chars().map(|c| if c.is_alphanumeric() || c == '_' { c } else { '_' }).collect();
        let field = if field.chars().next().map(|c| c.is_ascii_digit()).unwrap_or(true) { format!("x{field}") } else { field };
        // a column of words is a cell array of text
        let words = !table.labels[j].is_empty() && col.iter().all(|v| v.is_nan());
        s.set(&field, if words { Value::Cell(Cell::col(table.words(j).into_iter().map(Value::Str).collect())) } else { Value::col(col.clone()) });
    }
    s.set(
        "Properties",
        Value::Struct({
            let mut p = Struct::new();
            p.set("VariableNames", Value::Cell(Cell::row(table.headers.iter().map(|h| Value::Str(h.clone())).collect())));
            p
        }),
    );
    ret(Value::Struct(s))
}

fn audioread_fn(interp: &mut Interp, args: Vec<Value>, nargout: usize) -> MlResult<Vec<Value>> {
    let name = arg_str(&args, 0, "audioread")?;
    let path = resolve(interp, &name);
    let bytes = std::fs::read(&path).map_err(|e| io_err("Cannot read", &path, e))?;
    let (info, channels) = fiduwave_io::wav::decode(&bytes).map_err(|e| io_err("Cannot decode", &path, e))?;
    let n = channels.iter().map(|c| c.len()).max().unwrap_or(0);
    let mut m = Matrix::zeros(n, channels.len());
    for (j, c) in channels.iter().enumerate() {
        for (i, v) in c.iter().enumerate() {
            m.set(i, j, *v);
        }
    }
    let mut out = vec![Value::Num(m)];
    if nargout >= 2 {
        out.push(Value::scalar(info.fs));
    }
    Ok(out)
}

fn audiowrite_fn(interp: &mut Interp, args: Vec<Value>, _n: usize) -> MlResult<Vec<Value>> {
    need(&args, 3, "audiowrite")?;
    let name = arg_str(&args, 0, "audiowrite")?;
    let path = resolve(interp, &name);
    let y = arg_mat(&args, 1, "audiowrite")?;
    let fs = arg_f64(&args, 2, "audiowrite")?;
    let mut rec = Recording::new(path.file_stem().map(|s| s.to_string_lossy().to_string()).unwrap_or_else(|| "audio".into()));
    let (n, ch) = if y.rows == 1 { (y.cols, 1) } else { (y.rows, y.cols) };
    for j in 0..ch {
        let data: Vec<f64> = if y.rows == 1 { y.re.clone() } else { y.column(j) };
        let _ = n;
        rec.channels.push(fiduwave_signal_model::Channel::new(
            format!("channel {}", j + 1),
            fiduwave_signal_model::SignalType::Audio,
            fiduwave_signal_model::Unit::Au,
            fs,
            data,
        ));
    }
    fiduwave_io::wav::write(&rec, &path).map_err(|e| io_err("Cannot write", &path, e))?;
    Ok(Vec::new())
}

fn readrecording_fn(interp: &mut Interp, args: Vec<Value>, _n: usize) -> MlResult<Vec<Value>> {
    let name = arg_str(&args, 0, "readrecording")?;
    let path = resolve(interp, &name);
    let rec = fiduwave_io::import(&path, &ImportOptions::default()).map_err(|e| io_err("Cannot import", &path, e))?;
    ret(recording_to_struct(&rec))
}

pub fn register(t: &mut Vec<Builtin>) {
    reg!(
        t,
        "load",
        "load('file.mat'), S = load('file.mat'), load('data.csv'), S = load('record.edf')",
        "Load variables from a MAT file, a numeric text file, or any recording format Fiduwave imports (as a struct).",
        "files",
        load_fn
    );
    reg!(
        t,
        "save",
        "save('file.mat'), save('file.mat', 'x', 'y'), save('file.txt', 'x', '-ascii')",
        "Save workspace variables to a MAT file (version 5) or as text.",
        "files",
        save_fn
    );
    reg!(t, "readmatrix", "readmatrix('file.csv')", "Numeric matrix from a CSV, TSV, TXT or XLSX file.", "files", readmatrix_fn);
    reg!(t, "readtable", "readtable('file.csv')", "Columns of a delimited file as a struct with one field per column.", "files", readtable_fn);
    reg!(t, "csvread", "csvread('file.csv')", "Numeric matrix from a CSV file.", "files", readmatrix_fn);
    reg!(t, "dlmread", "dlmread('file.txt')", "Numeric matrix from a delimited text file.", "files", readmatrix_fn);
    reg!(t, "importdata", "importdata('file')", "Numeric matrix (text files) or a recording struct (other formats).", "files", |interp, args, n| {
        let name = arg_str(&args, 0, "importdata")?;
        let path = resolve(interp, &name);
        let ext = path.extension().and_then(|e| e.to_str()).unwrap_or("").to_ascii_lowercase();
        if matches!(ext.as_str(), "csv" | "txt" | "tsv" | "dat") {
            return ret(Value::Num(read_table_matrix(&path)?));
        }
        readrecording_fn(interp, args, n)
    });
    reg!(t, "writematrix", "writematrix(A, 'file.csv')", "Write a matrix as delimited text.", "files", |interp, args, _| {
        need(&args, 2, "writematrix")?;
        let m = arg_mat(&args, 0, "writematrix")?;
        let name = arg_str(&args, 1, "writematrix")?;
        let path = resolve(interp, &name);
        let delim = if path.extension().and_then(|e| e.to_str()) == Some("txt") { "\t" } else { "," };
        write_delimited(&path, &m, delim, 15)?;
        Ok(Vec::new())
    });
    reg!(t, "csvwrite", "csvwrite('file.csv', A)", "Write a matrix as CSV.", "files", |interp, args, _| {
        need(&args, 2, "csvwrite")?;
        let name = arg_str(&args, 0, "csvwrite")?;
        let m = arg_mat(&args, 1, "csvwrite")?;
        write_delimited(&resolve(interp, &name), &m, ",", 15)?;
        Ok(Vec::new())
    });
    reg!(t, "dlmwrite", "dlmwrite('file.txt', A, delimiter)", "Write a matrix with a delimiter.", "files", |interp, args, _| {
        need(&args, 2, "dlmwrite")?;
        let name = arg_str(&args, 0, "dlmwrite")?;
        let m = arg_mat(&args, 1, "dlmwrite")?;
        let d = opt_str(&args, 2).map(|d| crate::format::unescape(&d)).unwrap_or_else(|| ",".into());
        write_delimited(&resolve(interp, &name), &m, &d, 15)?;
        Ok(Vec::new())
    });
    reg!(
        t,
        "audioread",
        "[y, fs] = audioread('file.wav')",
        "Samples (one column per channel) and sampling rate of a WAV file.",
        "files",
        audioread_fn
    );
    reg!(t, "audiowrite", "audiowrite('file.wav', y, fs)", "Write samples as a WAV file.", "files", audiowrite_fn);
    reg!(
        t,
        "readrecording",
        "S = readrecording('record.hea')",
        "Any recording Fiduwave imports (WFDB, EDF, BrainVision, MAT, CSV, WAV, NPY, NIfTI, XLSX, JSON) as a struct: data (one column per channel), fs, t, channels, units, types, events.",
        "files",
        readrecording_fn
    );
    reg!(t, "edfread", "S = edfread('file.edf')", "An EDF recording as a struct (data, fs, t, channels, units).", "files", readrecording_fn);
    reg!(t, "fileread", "fileread('file.txt')", "The whole text of a file.", "files", |interp, args, _| {
        let name = arg_str(&args, 0, "fileread")?;
        let path = resolve(interp, &name);
        ret(Value::Str(std::fs::read_to_string(&path).map_err(|e| io_err("Cannot read", &path, e))?))
    });
    reg!(
        t,
        "fopen",
        "fid = fopen('file.txt', 'w'|'r'|'a')",
        "Open a file for reading or writing; returns a file identifier (-1 on failure).",
        "files",
        |interp, args, _| {
            let name = arg_str(&args, 0, "fopen")?;
            let mode = opt_str(&args, 1).unwrap_or_else(|| "r".into());
            let path = resolve(interp, &name);
            let writing = mode.starts_with('w') || mode.starts_with('a');
            let content = if mode.starts_with('a') || !writing { std::fs::read_to_string(&path).unwrap_or_default() } else { String::new() };
            if !writing && !path.exists() {
                return ret(Value::scalar(-1.0));
            }
            let fid = interp.open_files.keys().max().copied().unwrap_or(2) + 1;
            interp.open_files.insert(fid, OpenFile { path, content, cursor: 0, writing, dirty: writing && mode.starts_with('w') });
            ret(Value::scalar(fid as f64))
        }
    );
    reg!(t, "fclose", "fclose(fid), fclose('all')", "Close a file (writes buffered output).", "files", |interp, args, _| {
        let fids: Vec<i64> = match args.first() {
            Some(Value::Str(_)) | None => interp.open_files.keys().copied().collect(),
            Some(v) => vec![v.to_f64()? as i64],
        };
        for fid in fids {
            if let Some(f) = interp.open_files.remove(&fid) {
                flush_file(&f)?;
            }
        }
        ret(Value::scalar(0.0))
    });
    reg!(t, "fgetl", "fgetl(fid)", "Next line of an open file without its newline (-1 at the end).", "files", |interp, args, _| {
        let fid = arg_f64(&args, 0, "fgetl")? as i64;
        let f = interp.open_files.get_mut(&fid).ok_or_else(|| MlError::new("MATLAB:badfid", "Invalid file identifier."))?;
        if f.cursor >= f.content.len() {
            return ret(Value::scalar(-1.0));
        }
        let rest = &f.content[f.cursor..];
        let (line, consumed) = match rest.find('\n') {
            Some(k) => (rest[..k].trim_end_matches('\r').to_string(), k + 1),
            None => (rest.to_string(), rest.len()),
        };
        f.cursor += consumed;
        ret(Value::Str(line))
    });
    reg!(t, "fgets", "fgets(fid)", "Next line of an open file including its newline (-1 at the end).", "files", |interp, args, _| {
        let fid = arg_f64(&args, 0, "fgets")? as i64;
        let f = interp.open_files.get_mut(&fid).ok_or_else(|| MlError::new("MATLAB:badfid", "Invalid file identifier."))?;
        if f.cursor >= f.content.len() {
            return ret(Value::scalar(-1.0));
        }
        let rest = &f.content[f.cursor..];
        let (line, consumed) = match rest.find('\n') {
            Some(k) => (rest[..=k].to_string(), k + 1),
            None => (rest.to_string(), rest.len()),
        };
        f.cursor += consumed;
        ret(Value::Str(line))
    });
    reg!(t, "feof", "feof(fid)", "True at the end of an open file.", "files", |interp, args, _| {
        let fid = arg_f64(&args, 0, "feof")? as i64;
        let f = interp.open_files.get(&fid).ok_or_else(|| MlError::new("MATLAB:badfid", "Invalid file identifier."))?;
        ret(Value::logical(f.cursor >= f.content.len()))
    });
    reg!(t, "frewind", "frewind(fid)", "Go back to the start of an open file.", "files", |interp, args, _| {
        let fid = arg_f64(&args, 0, "frewind")? as i64;
        if let Some(f) = interp.open_files.get_mut(&fid) {
            f.cursor = 0;
        }
        Ok(Vec::new())
    });
    reg!(t, "fwrite", "fwrite(fid, text)", "Write text to an open file.", "files", |interp, args, _| {
        let fid = arg_f64(&args, 0, "fwrite")? as i64;
        let s = args.get(1).map(|v| v.to_text()).transpose()?.unwrap_or_default();
        write_to_fid(interp, fid, &s)?;
        ret(Value::scalar(s.len() as f64))
    });
    reg!(t, "exist_file", "exist_file('name')", "True when the file exists.", "files", |interp, args, _| {
        let name = arg_str(&args, 0, "exist_file")?;
        ret(Value::logical(resolve(interp, &name).exists()))
    });
    reg!(t, "isfile", "isfile('name')", "True when the file exists.", "files", |interp, args, _| {
        let name = arg_str(&args, 0, "isfile")?;
        ret(Value::logical(resolve(interp, &name).is_file()))
    });
    reg!(t, "isfolder", "isfolder('name')", "True when the folder exists.", "files", |interp, args, _| {
        let name = arg_str(&args, 0, "isfolder")?;
        ret(Value::logical(resolve(interp, &name).is_dir()))
    });
    reg!(t, "mkdir", "mkdir('folder')", "Create a folder.", "files", |interp, args, _| {
        let name = arg_str(&args, 0, "mkdir")?;
        let p = resolve(interp, &name);
        std::fs::create_dir_all(&p).map_err(|e| io_err("Cannot create", &p, e))?;
        ret(Value::logical(true))
    });
    reg!(t, "delete", "delete('file')", "Delete a file.", "files", |interp, args, _| {
        let name = arg_str(&args, 0, "delete")?;
        let p = resolve(interp, &name);
        std::fs::remove_file(&p).map_err(|e| io_err("Cannot delete", &p, e))?;
        Ok(Vec::new())
    });
    reg!(t, "pwd", "pwd", "The current folder.", "files", |interp, _, _| ret(Value::Str(
        interp.script_dir.clone().or_else(|| std::env::current_dir().ok()).map(|p| p.display().to_string()).unwrap_or_default()
    )));
    reg!(t, "cd", "cd('folder')", "Change the folder used for relative file names.", "files", |interp, args, _| {
        if let Some(name) = opt_str(&args, 0) {
            let p = resolve(interp, &name);
            if !p.is_dir() {
                return Err(io_err("Cannot find folder", &p, "not a folder"));
            }
            interp.script_dir = Some(p);
        }
        ret(Value::Str(interp.script_dir.clone().map(|p| p.display().to_string()).unwrap_or_default()))
    });
    reg!(
        t,
        "dir",
        "dir, dir('folder')",
        "List the files of a folder (a struct array becomes a cell of names here).",
        "files",
        |interp, args, nargout| {
            let name = opt_str(&args, 0).unwrap_or_else(|| ".".into());
            let p = resolve(interp, &name);
            let mut names: Vec<String> = std::fs::read_dir(&p)
                .map_err(|e| io_err("Cannot list", &p, e))?
                .flatten()
                .map(|e| e.file_name().to_string_lossy().to_string())
                .collect();
            names.sort();
            if nargout >= 1 {
                return ret(Value::Cell(Cell::col(names.into_iter().map(Value::Str).collect())));
            }
            interp.print(&format!("{}\n", names.join("  ")));
            Ok(Vec::new())
        }
    );
    reg!(t, "ls", "ls", "List the files of the current folder.", "files", |interp, args, n| {
        let name = opt_str(&args, 0).unwrap_or_else(|| ".".into());
        let p = resolve(interp, &name);
        let mut names: Vec<String> =
            std::fs::read_dir(&p).map_err(|e| io_err("Cannot list", &p, e))?.flatten().map(|e| e.file_name().to_string_lossy().to_string()).collect();
        names.sort();
        if n >= 1 {
            return ret(Value::Str(names.join("\n")));
        }
        interp.print(&format!("{}\n", names.join("  ")));
        Ok(Vec::new())
    });
    reg!(t, "fullfile", "fullfile('a', 'b', 'c.txt')", "Join path parts.", "files", |_, args, _| {
        let parts: Vec<String> = args.iter().map(|a| a.to_text()).collect::<MlResult<Vec<_>>>()?;
        let mut p = PathBuf::new();
        for part in parts {
            p.push(part);
        }
        ret(Value::Str(p.display().to_string()))
    });
    reg!(t, "fileparts", "[folder, name, ext] = fileparts('path')", "Split a path into folder, name and extension.", "files", |_, args, _| {
        let s = arg_str(&args, 0, "fileparts")?;
        let p = Path::new(&s);
        let folder = p.parent().map(|x| x.display().to_string()).unwrap_or_default();
        let name = p.file_stem().map(|x| x.to_string_lossy().to_string()).unwrap_or_default();
        let ext = p.extension().map(|x| format!(".{}", x.to_string_lossy())).unwrap_or_default();
        Ok(vec![Value::Str(folder), Value::Str(name), Value::Str(ext)])
    });
    reg!(t, "filesep", "filesep", "The path separator.", "files", |_, _, _| ret(Value::str(if cfg!(windows) { "\\" } else { "/" })));
    reg!(t, "tempdir", "tempdir", "The temporary folder.", "files", |_, _, _| ret(Value::Str(std::env::temp_dir().display().to_string())));
    reg!(t, "tempname", "tempname", "A new temporary file name.", "files", |_, _, _| {
        let n = std::time::SystemTime::now().duration_since(std::time::UNIX_EPOCH).map(|d| d.as_nanos()).unwrap_or(0);
        ret(Value::Str(std::env::temp_dir().join(format!("fiduwave_{n}")).display().to_string()))
    });
    reg!(t, "jsonencode", "jsonencode(value)", "JSON text of a value.", "files", |_, args, _| {
        need(&args, 1, "jsonencode")?;
        ret(Value::Str(to_json(&args[0]).to_string()))
    });
    reg!(
        t,
        "jsondecode",
        "jsondecode(text)",
        "Value from JSON text (objects become structs, arrays become matrices or cells).",
        "files",
        |_, args, _| {
            let s = arg_str(&args, 0, "jsondecode")?;
            let j: serde_json::Value = serde_json::from_str(&s).map_err(|e| MlError::new("MATLAB:json:parse", e.to_string()))?;
            ret(from_json(&j))
        }
    );
}

fn to_json(v: &Value) -> serde_json::Value {
    use serde_json::Value as J;
    match v {
        Value::Num(m) if m.numel() == 1 => serde_json::json!(m.re[0]),
        Value::Num(m) if m.rows <= 1 => J::Array(m.re.iter().map(|x| serde_json::json!(x)).collect()),
        Value::Num(m) => J::Array(m.to_rows().iter().map(|r| J::Array(r.iter().map(|x| serde_json::json!(x)).collect())).collect()),
        Value::Str(s) => J::String(s.clone()),
        Value::Cell(c) => J::Array(c.items.iter().map(to_json).collect()),
        Value::Struct(s) => J::Object(s.fields.iter().map(|(k, v)| (k.clone(), to_json(v))).collect()),
        Value::Func(f) => J::String(f.text.clone()),
        Value::Colon => J::String(":".into()),
    }
}

fn from_json(j: &serde_json::Value) -> Value {
    use serde_json::Value as J;
    match j {
        J::Null => Value::empty(),
        J::Bool(b) => Value::logical(*b),
        J::Number(n) => Value::scalar(n.as_f64().unwrap_or(f64::NAN)),
        J::String(s) => Value::Str(s.clone()),
        J::Array(items) => {
            if items.iter().all(|x| x.is_number()) {
                Value::col(items.iter().map(|x| x.as_f64().unwrap_or(f64::NAN)).collect())
            } else if items.iter().all(|x| matches!(x, J::Array(r) if r.iter().all(|y| y.is_number()))) && !items.is_empty() {
                let rows: Vec<Vec<f64>> =
                    items.iter().map(|r| r.as_array().unwrap().iter().map(|y| y.as_f64().unwrap_or(f64::NAN)).collect()).collect();
                if rows.iter().all(|r| r.len() == rows[0].len()) {
                    Value::Num(Matrix::from_rows(&rows))
                } else {
                    Value::Cell(Cell::col(items.iter().map(from_json).collect()))
                }
            } else {
                Value::Cell(Cell::col(items.iter().map(from_json).collect()))
            }
        }
        J::Object(map) => {
            let mut s = Struct::new();
            for (k, v) in map {
                s.set(k, from_json(v));
            }
            Value::Struct(s)
        }
    }
}
