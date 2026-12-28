//! Text: conversion, comparison, searching, splitting, formatting and regular expressions.

use super::regex::{Regex, replace_all};
use super::{Builtin, arg_f64, arg_str, arg_usize, need, opt_str, opt_usize, ret};
use crate::error::{MlError, MlResult};
use crate::format::{mat2str, num2str, sprintf, unescape};
use crate::reg;
use crate::value::{Cell, Matrix, Value};

/// Text of an argument: a char array, or every string of a cell (joined for single use).
fn text_arg(args: &[Value], i: usize, name: &str) -> MlResult<String> {
    match args.get(i) {
        Some(Value::Str(s)) => Ok(s.clone()),
        Some(v @ Value::Num(_)) => v.to_text(),
        Some(other) => Err(MlError::new("MATLAB:invalidType", format!("{name}: argument {} must be text, not a {}.", i + 1, other.class_name()))),
        None => Err(MlError::new("MATLAB:minrhs", format!("Not enough input arguments for {name}."))),
    }
}

/// Apply a text function to a string or to every string of a cell array.
fn map_text(v: &Value, f: &dyn Fn(&str) -> Value) -> MlResult<Value> {
    match v {
        Value::Str(s) => Ok(f(s)),
        Value::Cell(c) => {
            let items: Vec<Value> = c.items.iter().map(|x| x.to_text().map(|s| f(&s))).collect::<MlResult<Vec<_>>>()?;
            Ok(Value::Cell(Cell { rows: c.rows, cols: c.cols, items }))
        }
        other => Err(MlError::new("MATLAB:invalidType", format!("Expected text or a cell array of text, not a {}.", other.class_name()))),
    }
}

fn strcmp_generic(args: &[Value], name: &str, cmp: fn(&str, &str) -> bool) -> MlResult<Vec<Value>> {
    need(args, 2, name)?;
    match (&args[0], &args[1]) {
        (Value::Cell(c), other) if !matches!(other, Value::Cell(_)) => {
            let t = other.to_text().unwrap_or_default();
            let v: Vec<bool> = c.items.iter().map(|x| x.as_str().map(|s| cmp(s, &t)).unwrap_or(false)).collect();
            ret(Value::Num(Matrix::logical_from(c.rows, c.cols, v)))
        }
        (other, Value::Cell(c)) if !matches!(other, Value::Cell(_)) => {
            let t = other.to_text().unwrap_or_default();
            let v: Vec<bool> = c.items.iter().map(|x| x.as_str().map(|s| cmp(&t, s)).unwrap_or(false)).collect();
            ret(Value::Num(Matrix::logical_from(c.rows, c.cols, v)))
        }
        (Value::Cell(a), Value::Cell(b)) => {
            let v: Vec<bool> = a
                .items
                .iter()
                .zip(&b.items)
                .map(|(x, y)| match (x.as_str(), y.as_str()) {
                    (Some(p), Some(q)) => cmp(p, q),
                    _ => false,
                })
                .collect();
            ret(Value::Num(Matrix::logical_from(a.rows, a.cols, v)))
        }
        (a, b) => {
            let r = match (a.as_str(), b.as_str()) {
                (Some(p), Some(q)) => cmp(p, q),
                _ => false,
            };
            ret(Value::logical(r))
        }
    }
}

fn regexp_fn(_: &mut crate::interp::Interp, args: Vec<Value>, nargout: usize, ignore_case: bool) -> MlResult<Vec<Value>> {
    need(&args, 2, "regexp")?;
    let text = text_arg(&args, 0, "regexp")?;
    let pattern = text_arg(&args, 1, "regexp")?;
    let mut modes: Vec<String> = Vec::new();
    let mut once = false;
    let mut ignore = ignore_case;
    for a in &args[2..] {
        if let Value::Str(s) = a {
            match s.as_str() {
                "once" => once = true,
                "ignorecase" => ignore = true,
                "matchcase" => ignore = false,
                m @ ("match" | "tokens" | "start" | "end" | "split" | "names" | "tokenExtents") => modes.push(m.to_string()),
                _ => {}
            }
        }
    }
    let re = Regex::new(&pattern, ignore).map_err(|e| MlError::new("MATLAB:regexp:badPattern", e))?;
    let chars: Vec<char> = text.chars().collect();
    let matches = re.find_all(&text);
    let matches: Vec<_> = if once { matches.into_iter().take(1).collect() } else { matches };
    if modes.is_empty() {
        modes.push("start".into());
        if nargout >= 2 {
            modes.push("end".into());
        }
        if nargout >= 3 {
            modes.push("tokenExtents".into());
        }
        if nargout >= 4 {
            modes.push("match".into());
        }
        if nargout >= 5 {
            modes.push("tokens".into());
        }
    }
    let mut out = Vec::new();
    for mode in modes {
        let v = match mode.as_str() {
            "start" => {
                let v: Vec<f64> = matches.iter().map(|m| m.start as f64 + 1.0).collect();
                if once { v.first().map(|x| Value::scalar(*x)).unwrap_or_else(Value::empty) } else { Value::row(v) }
            }
            "end" => {
                let v: Vec<f64> = matches.iter().map(|m| m.end as f64).collect();
                if once { v.first().map(|x| Value::scalar(*x)).unwrap_or_else(Value::empty) } else { Value::row(v) }
            }
            "match" => {
                let items: Vec<Value> = matches.iter().map(|m| Value::Str(chars[m.start..m.end].iter().collect())).collect();
                if once { items.into_iter().next().unwrap_or_else(|| Value::str("")) } else { Value::Cell(Cell::row(items)) }
            }
            "tokens" => {
                let per_match: Vec<Value> = matches
                    .iter()
                    .map(|m| {
                        let toks: Vec<Value> =
                            m.groups.iter().map(|g| Value::Str(g.map(|(a, b)| chars[a..b].iter().collect()).unwrap_or_default())).collect();
                        Value::Cell(Cell::row(toks))
                    })
                    .collect();
                if once { per_match.into_iter().next().unwrap_or_else(|| Value::Cell(Cell::empty())) } else { Value::Cell(Cell::row(per_match)) }
            }
            "tokenExtents" => {
                let per_match: Vec<Value> = matches
                    .iter()
                    .map(|m| {
                        Value::Num(Matrix::from_rows(
                            &m.groups.iter().map(|g| g.map(|(a, b)| vec![a as f64 + 1.0, b as f64]).unwrap_or(vec![0.0, -1.0])).collect::<Vec<_>>(),
                        ))
                    })
                    .collect();
                if once { per_match.into_iter().next().unwrap_or_else(Value::empty) } else { Value::Cell(Cell::row(per_match)) }
            }
            "split" => {
                let mut parts = Vec::new();
                let mut last = 0;
                for m in &matches {
                    parts.push(Value::Str(chars[last..m.start].iter().collect()));
                    last = m.end;
                }
                parts.push(Value::Str(chars[last..].iter().collect()));
                Value::Cell(Cell::row(parts))
            }
            "names" => Value::Struct(crate::value::Struct::new()),
            _ => Value::empty(),
        };
        out.push(v);
    }
    Ok(out)
}

fn strsplit_fn(_: &mut crate::interp::Interp, args: Vec<Value>, _n: usize) -> MlResult<Vec<Value>> {
    let s = text_arg(&args, 0, "strsplit")?;
    let delims: Vec<String> = match args.get(1) {
        None => vec![" ".into()],
        Some(Value::Str(d)) => vec![unescape(d)],
        Some(Value::Cell(c)) => c.items.iter().map(|v| v.to_text().map(|s| unescape(&s))).collect::<MlResult<Vec<_>>>()?,
        Some(other) => return Err(MlError::new("MATLAB:invalidType", format!("strsplit: delimiter must be text, not a {}.", other.class_name()))),
    };
    let collapse = !super::options(&args, 2).iter().any(|(k, v)| k == "collapsedelimiters" && !v.is_true());
    let mut parts: Vec<String> = Vec::new();
    let mut cur = String::new();
    let chars: Vec<char> = s.chars().collect();
    let mut i = 0;
    while i < chars.len() {
        let mut matched = None;
        for d in &delims {
            let dc: Vec<char> = d.chars().collect();
            if !dc.is_empty() && i + dc.len() <= chars.len() && chars[i..i + dc.len()] == dc[..] {
                matched = Some(dc.len());
                break;
            }
        }
        match matched {
            Some(len) => {
                if !(collapse && cur.is_empty() && !parts.is_empty()) || !collapse {
                    parts.push(std::mem::take(&mut cur));
                } else {
                    cur.clear();
                }
                i += len;
            }
            None => {
                cur.push(chars[i]);
                i += 1;
            }
        }
    }
    parts.push(cur);
    if collapse {
        // collapsing delimiters removes the empty pieces between consecutive delimiters
        let n = parts.len();
        parts = parts.into_iter().enumerate().filter(|(k, p)| !p.is_empty() || *k == 0 || *k == n - 1).map(|(_, p)| p).collect();
    }
    ret(Value::Cell(Cell::row(parts.into_iter().map(Value::Str).collect())))
}

fn strjoin_fn(_: &mut crate::interp::Interp, args: Vec<Value>, _n: usize) -> MlResult<Vec<Value>> {
    need(&args, 1, "strjoin")?;
    let parts: Vec<String> = match &args[0] {
        Value::Cell(c) => c.items.iter().map(|v| v.to_text()).collect::<MlResult<Vec<_>>>()?,
        Value::Str(s) => vec![s.clone()],
        other => return Err(MlError::new("MATLAB:invalidType", format!("strjoin needs a cell array of text, not a {}.", other.class_name()))),
    };
    let delim = opt_str(&args, 1).map(|d| unescape(&d)).unwrap_or_else(|| " ".into());
    ret(Value::Str(parts.join(&delim)))
}

fn str2num_fn(interp: &mut crate::interp::Interp, args: Vec<Value>, nargout: usize) -> MlResult<Vec<Value>> {
    let s = text_arg(&args, 0, "str2num")?;
    // evaluate as an expression in a scratch workspace
    let saved = interp.frames.len();
    interp.frames.push(crate::interp::Frame { name: "str2num".into(), ..Default::default() });
    let r = interp.run(&format!("__str2num__ = [{s}];"));
    let v = interp.get_var("__str2num__").cloned();
    while interp.frames.len() > saved {
        interp.frames.pop();
    }
    match (r, v) {
        (Ok(()), Some(v)) => {
            if nargout >= 2 {
                Ok(vec![v, Value::logical(true)])
            } else {
                ret(v)
            }
        }
        _ => {
            if nargout >= 2 {
                Ok(vec![Value::empty(), Value::logical(false)])
            } else {
                ret(Value::empty())
            }
        }
    }
}

fn parse_double(s: &str) -> f64 {
    let t = s.trim();
    let t = t.replace(',', "");
    match t.to_ascii_lowercase().as_str() {
        "inf" | "+inf" => return f64::INFINITY,
        "-inf" => return f64::NEG_INFINITY,
        "nan" => return f64::NAN,
        _ => {}
    }
    t.parse::<f64>().unwrap_or(f64::NAN)
}

fn pad_or_fit(s: &str, width: usize, right: bool) -> String {
    let n = s.chars().count();
    if n >= width {
        return s.to_string();
    }
    if right { format!("{}{s}", " ".repeat(width - n)) } else { format!("{s}{}", " ".repeat(width - n)) }
}

pub fn register(t: &mut Vec<Builtin>) {
    reg!(t, "num2str", "num2str(x), num2str(x, precision), num2str(x, format)", "Number to text.", "text", |_, args, _| {
        need(&args, 1, "num2str")?;
        let (precision, fmt) = match args.get(1) {
            Some(Value::Str(f)) => (None, Some(f.clone())),
            Some(v) => (Some(v.to_usize()?), None),
            None => (None, None),
        };
        ret(Value::Str(num2str(&args[0], precision, fmt.as_deref())?))
    });
    reg!(t, "str2num", "str2num(s), [x, ok] = str2num(s)", "Text to a number or matrix (evaluates the text).", "text", str2num_fn);
    reg!(t, "str2double", "str2double(s)", "Text to a number (NaN when not numeric); cell arrays elementwise.", "text", |_, args, _| {
        need(&args, 1, "str2double")?;
        match &args[0] {
            Value::Cell(c) => {
                ret(Value::Num(Matrix::new(c.rows, c.cols, c.items.iter().map(|v| v.as_str().map(parse_double).unwrap_or(f64::NAN)).collect())))
            }
            Value::Str(s) => ret(Value::scalar(parse_double(s))),
            Value::Num(_) => ret(Value::scalar(f64::NAN)),
            other => Err(MlError::new("MATLAB:invalidType", format!("str2double needs text, not a {}.", other.class_name()))),
        }
    });
    reg!(t, "int2str", "int2str(x)", "Round and convert to text.", "text", |_, args, _| {
        let m = args.first().map(|v| v.to_matrix()).transpose()?.unwrap_or_else(Matrix::empty);
        ret(Value::Str(num2str(&Value::Num(m.map(f64::round)), None, None)?))
    });
    reg!(t, "mat2str", "mat2str(A), mat2str(A, n)", "Matrix to text in MATLAB syntax.", "text", |_, args, _| {
        need(&args, 1, "mat2str")?;
        let p = opt_usize(&args, 1, 15)?;
        ret(Value::Str(mat2str(&args[0], p)?))
    });
    reg!(t, "sprintf", "sprintf(format, a, b, ...)", "Formatted text (the format cycles through all arguments).", "text", |_, args, _| {
        need(&args, 1, "sprintf")?;
        let f = text_arg(&args, 0, "sprintf")?;
        ret(Value::Str(sprintf(&f, &args[1..])?))
    });
    reg!(
        t,
        "fprintf",
        "fprintf(format, a, b, ...), fprintf(fid, format, ...)",
        "Print formatted text to the command window (fid 1 or 2) or to a file opened with fopen.",
        "text",
        |interp, args, _| {
            need(&args, 1, "fprintf")?;
            let (fid, rest) = match &args[0] {
                Value::Num(m) if m.numel() == 1 && args.len() >= 2 && args[1].is_text() => (m.re[0] as i64, &args[1..]),
                _ => (1, &args[..]),
            };
            let f = text_arg(rest, 0, "fprintf")?;
            let s = sprintf(&f, &rest[1..])?;
            if fid <= 2 {
                interp.print(&s);
            } else {
                super::io::write_to_fid(interp, fid, &s)?;
            }
            Ok(Vec::new())
        }
    );
    reg!(t, "disp", "disp(x)", "Display a value without its name.", "text", |interp, args, _| {
        need(&args, 1, "disp")?;
        let s = crate::format::disp(&args[0], interp.long_format);
        interp.print(&s);
        Ok(Vec::new())
    });
    reg!(t, "display", "display(x)", "Display a value as the command window does.", "text", |interp, args, _| {
        need(&args, 1, "display")?;
        interp.display("ans", &args[0]);
        Ok(Vec::new())
    });
    reg!(
        t,
        "strcat",
        "strcat(a, b, ...)",
        "Concatenate text (trailing spaces of char arrays are removed); cells elementwise.",
        "text",
        |_, args, _| {
            if let Some(Value::Cell(c)) = args.iter().find(|a| matches!(a, Value::Cell(_))) {
                let mut items = Vec::new();
                for k in 0..c.numel() {
                    let mut s = String::new();
                    for a in &args {
                        match a {
                            Value::Cell(cc) => s.push_str(&cc.items[k.min(cc.numel().saturating_sub(1))].to_text()?),
                            other => s.push_str(&other.to_text()?),
                        }
                    }
                    items.push(Value::Str(s));
                }
                return ret(Value::Cell(Cell { rows: c.rows, cols: c.cols, items }));
            }
            let mut s = String::new();
            for a in &args {
                s.push_str(a.to_text()?.trim_end());
            }
            ret(Value::Str(s))
        }
    );
    reg!(t, "strvcat", "strvcat(a, b, ...)", "Rows of text (joined with newlines here).", "text", |_, args, _| {
        let rows: Vec<String> = args.iter().map(|a| a.to_text()).collect::<MlResult<Vec<_>>>()?;
        ret(Value::Str(rows.join("\n")))
    });
    reg!(t, "char", "char(x), char(c1, c2)", "Character array from codes, or rows from several strings.", "text", |_, args, _| {
        need(&args, 1, "char")?;
        if args.len() > 1 {
            let rows: Vec<String> = args.iter().map(|a| a.to_text()).collect::<MlResult<Vec<_>>>()?;
            let w = rows.iter().map(|r| r.chars().count()).max().unwrap_or(0);
            return ret(Value::Str(rows.iter().map(|r| pad_or_fit(r, w, false)).collect::<Vec<_>>().join("\n")));
        }
        match &args[0] {
            Value::Cell(c) => {
                let rows: Vec<String> = c.items.iter().map(|v| v.to_text()).collect::<MlResult<Vec<_>>>()?;
                let w = rows.iter().map(|r| r.chars().count()).max().unwrap_or(0);
                ret(Value::Str(rows.iter().map(|r| pad_or_fit(r, w, false)).collect::<Vec<_>>().join("\n")))
            }
            v => ret(Value::Str(v.to_text()?)),
        }
    });
    reg!(t, "string", "string(x)", "Text from a value (numbers become their text).", "text", |_, args, _| {
        need(&args, 1, "string")?;
        match &args[0] {
            Value::Num(m) if m.numel() == 1 => ret(Value::Str(num2str(&args[0], None, None)?)),
            Value::Num(m) => ret(Value::Cell(Cell {
                rows: m.rows,
                cols: m.cols,
                items: m.re.iter().map(|v| Value::Str(crate::format::fmt_scalar(*v, false))).collect(),
            })),
            v => ret(Value::Str(v.to_text()?)),
        }
    });
    reg!(t, "cellstr", "cellstr(s)", "A cell array of the rows of a char array (or the input cell).", "text", |_, args, _| {
        need(&args, 1, "cellstr")?;
        match &args[0] {
            Value::Cell(c) => ret(Value::Cell(c.clone())),
            v => ret(Value::Cell(Cell::col(v.to_text()?.lines().map(|l| Value::Str(l.trim_end().to_string())).collect()))),
        }
    });
    reg!(t, "blanks", "blanks(n)", "n spaces.", "text", |_, args, _| ret(Value::Str(" ".repeat(arg_usize(&args, 0, "blanks")?))));
    reg!(t, "newline", "newline", "The newline character.", "text", |_, _, _| ret(Value::str("\n")));
    reg!(t, "upper", "upper(s)", "Upper case.", "text", |_, args, _| {
        need(&args, 1, "upper")?;
        ret(map_text(&args[0], &|s| Value::Str(s.to_uppercase()))?)
    });
    reg!(t, "lower", "lower(s)", "Lower case.", "text", |_, args, _| {
        need(&args, 1, "lower")?;
        ret(map_text(&args[0], &|s| Value::Str(s.to_lowercase()))?)
    });
    reg!(t, "strtrim", "strtrim(s)", "Remove leading and trailing whitespace.", "text", |_, args, _| {
        need(&args, 1, "strtrim")?;
        ret(map_text(&args[0], &|s| Value::Str(s.trim().to_string()))?)
    });
    reg!(t, "deblank", "deblank(s)", "Remove trailing whitespace.", "text", |_, args, _| {
        need(&args, 1, "deblank")?;
        ret(map_text(&args[0], &|s| Value::Str(s.trim_end().to_string()))?)
    });
    reg!(t, "strip", "strip(s), strip(s, 'left'|'right'|'both')", "Remove leading and/or trailing whitespace.", "text", |_, args, _| {
        need(&args, 1, "strip")?;
        let side = opt_str(&args, 1).unwrap_or_else(|| "both".into());
        ret(map_text(&args[0], &|s| {
            Value::Str(match side.as_str() {
                "left" => s.trim_start().to_string(),
                "right" => s.trim_end().to_string(),
                _ => s.trim().to_string(),
            })
        })?)
    });
    reg!(t, "fliplr_text", "fliplr_text(s)", "Reverse text.", "text", |_, args, _| ret(Value::Str(
        text_arg(&args, 0, "fliplr_text")?.chars().rev().collect()
    )));
    reg!(t, "reverse", "reverse(s)", "Reverse the characters of text.", "text", |_, args, _| {
        need(&args, 1, "reverse")?;
        ret(map_text(&args[0], &|s| Value::Str(s.chars().rev().collect()))?)
    });
    reg!(t, "strlength", "strlength(s)", "Number of characters.", "text", |_, args, _| {
        need(&args, 1, "strlength")?;
        match &args[0] {
            Value::Cell(c) => ret(Value::Num(Matrix::new(
                c.rows,
                c.cols,
                c.items.iter().map(|v| v.as_str().map(|s| s.chars().count() as f64).unwrap_or(0.0)).collect(),
            ))),
            v => ret(Value::scalar(v.to_text()?.chars().count() as f64)),
        }
    });
    reg!(t, "strcmp", "strcmp(a, b)", "True when two texts are equal (cell arrays elementwise).", "text", |_, args, _| strcmp_generic(
        &args,
        "strcmp",
        |a, b| a == b
    ));
    reg!(t, "strcmpi", "strcmpi(a, b)", "Case-insensitive strcmp.", "text", |_, args, _| strcmp_generic(&args, "strcmpi", |a, b| a
        .eq_ignore_ascii_case(b)));
    reg!(t, "strncmp", "strncmp(a, b, n)", "Compare the first n characters.", "text", |_, args, _| {
        let n = arg_usize(&args, 2, "strncmp")?;
        let a = text_arg(&args, 0, "strncmp")?;
        let b = text_arg(&args, 1, "strncmp")?;
        ret(Value::logical(a.chars().take(n).eq(b.chars().take(n))))
    });
    reg!(t, "strncmpi", "strncmpi(a, b, n)", "Case-insensitive strncmp.", "text", |_, args, _| {
        let n = arg_usize(&args, 2, "strncmpi")?;
        let a = text_arg(&args, 0, "strncmpi")?.to_lowercase();
        let b = text_arg(&args, 1, "strncmpi")?.to_lowercase();
        ret(Value::logical(a.chars().take(n).eq(b.chars().take(n))))
    });
    reg!(t, "strfind", "strfind(s, pattern)", "Start positions of a pattern in text.", "text", |_, args, _| {
        let s = text_arg(&args, 0, "strfind")?;
        let p = text_arg(&args, 1, "strfind")?;
        let sc: Vec<char> = s.chars().collect();
        let pc: Vec<char> = p.chars().collect();
        let mut out = Vec::new();
        if !pc.is_empty() && pc.len() <= sc.len() {
            for i in 0..=sc.len() - pc.len() {
                if sc[i..i + pc.len()] == pc[..] {
                    out.push(i as f64 + 1.0);
                }
            }
        }
        ret(if out.is_empty() { Value::empty() } else { Value::row(out) })
    });
    reg!(t, "strrep", "strrep(s, old, new)", "Replace every occurrence of old by new.", "text", |_, args, _| {
        need(&args, 3, "strrep")?;
        let old = text_arg(&args, 1, "strrep")?;
        let new = text_arg(&args, 2, "strrep")?;
        ret(map_text(&args[0], &|s| Value::Str(if old.is_empty() { s.to_string() } else { s.replace(&old, &new) }))?)
    });
    reg!(t, "replace", "replace(s, old, new)", "Replace text (same as strrep).", "text", |_, args, _| {
        need(&args, 3, "replace")?;
        let old = text_arg(&args, 1, "replace")?;
        let new = text_arg(&args, 2, "replace")?;
        ret(map_text(&args[0], &|s| Value::Str(if old.is_empty() { s.to_string() } else { s.replace(&old, &new) }))?)
    });
    reg!(t, "contains", "contains(s, pattern)", "True when text contains the pattern (cells elementwise).", "text", |_, args, _| {
        need(&args, 2, "contains")?;
        let pats: Vec<String> = match &args[1] {
            Value::Cell(c) => c.items.iter().map(|v| v.to_text()).collect::<MlResult<Vec<_>>>()?,
            v => vec![v.to_text()?],
        };
        let ic = super::options(&args, 2).iter().any(|(k, v)| k == "ignorecase" && v.is_true());
        let test = |s: &str| -> bool { pats.iter().any(|p| if ic { s.to_lowercase().contains(&p.to_lowercase()) } else { s.contains(p.as_str()) }) };
        match &args[0] {
            Value::Cell(c) => {
                ret(Value::Num(Matrix::logical_from(c.rows, c.cols, c.items.iter().map(|v| v.as_str().map(test).unwrap_or(false)).collect())))
            }
            v => ret(Value::logical(test(&v.to_text()?))),
        }
    });
    reg!(t, "startsWith", "startsWith(s, prefix)", "True when text starts with the prefix.", "text", |_, args, _| {
        let p = text_arg(&args, 1, "startsWith")?;
        match &args[0] {
            Value::Cell(c) => ret(Value::Num(Matrix::logical_from(
                c.rows,
                c.cols,
                c.items.iter().map(|v| v.as_str().map(|s| s.starts_with(&p)).unwrap_or(false)).collect(),
            ))),
            v => ret(Value::logical(v.to_text()?.starts_with(&p))),
        }
    });
    reg!(t, "endsWith", "endsWith(s, suffix)", "True when text ends with the suffix.", "text", |_, args, _| {
        let p = text_arg(&args, 1, "endsWith")?;
        match &args[0] {
            Value::Cell(c) => ret(Value::Num(Matrix::logical_from(
                c.rows,
                c.cols,
                c.items.iter().map(|v| v.as_str().map(|s| s.ends_with(&p)).unwrap_or(false)).collect(),
            ))),
            v => ret(Value::logical(v.to_text()?.ends_with(&p))),
        }
    });
    reg!(t, "strsplit", "strsplit(s), strsplit(s, delimiter)", "Split text at delimiters into a cell array.", "text", strsplit_fn);
    reg!(t, "split", "split(s, delimiter)", "Split text (same as strsplit without collapsing).", "text", |_, args, _| {
        let s = text_arg(&args, 0, "split")?;
        let d = opt_str(&args, 1).map(|d| unescape(&d)).unwrap_or_else(|| " ".into());
        ret(Value::Cell(Cell::col(s.split(d.as_str()).map(|p| Value::Str(p.to_string())).collect())))
    });
    reg!(t, "strjoin", "strjoin(c), strjoin(c, delimiter)", "Join a cell array of text.", "text", strjoin_fn);
    reg!(t, "join", "join(c, delimiter)", "Join text (same as strjoin).", "text", strjoin_fn);
    reg!(t, "strtok", "[token, rest] = strtok(s), strtok(s, delimiters)", "First token of text and the remainder.", "text", |_, args, _| {
        let s = text_arg(&args, 0, "strtok")?;
        let delims: Vec<char> = opt_str(&args, 1).map(|d| d.chars().collect()).unwrap_or_else(|| vec![' ', '\t', '\n']);
        let trimmed = s.trim_start_matches(|c| delims.contains(&c));
        let end = trimmed.find(|c| delims.contains(&c)).unwrap_or(trimmed.len());
        Ok(vec![Value::Str(trimmed[..end].to_string()), Value::Str(trimmed[end..].to_string())])
    });
    reg!(t, "regexp", "regexp(s, pattern, 'match'|'tokens'|'start'|'split'|'once')", "Regular-expression search.", "text", |i, a, n| regexp_fn(
        i, a, n, false
    ));
    reg!(t, "regexpi", "regexpi(s, pattern, ...)", "Case-insensitive regular-expression search.", "text", |i, a, n| regexp_fn(i, a, n, true));
    reg!(t, "regexprep", "regexprep(s, pattern, replacement)", "Regular-expression replacement ($1 refers to groups).", "text", |_, args, _| {
        need(&args, 3, "regexprep")?;
        let p = text_arg(&args, 1, "regexprep")?;
        let r = text_arg(&args, 2, "regexprep")?;
        let once = args.iter().skip(3).any(|a| matches!(a, Value::Str(s) if s == "once"));
        let ic = args.iter().skip(3).any(|a| matches!(a, Value::Str(s) if s == "ignorecase"));
        let re = Regex::new(&p, ic).map_err(|e| MlError::new("MATLAB:regexp:badPattern", e))?;
        ret(map_text(&args[0], &|s| Value::Str(replace_all(&re, s, &r, once)))?)
    });
    reg!(t, "isspace", "isspace(s)", "True for whitespace characters.", "text", |_, args, _| {
        let s = text_arg(&args, 0, "isspace")?;
        let v: Vec<bool> = s.chars().map(|c| c.is_whitespace()).collect();
        ret(Value::Num(Matrix::logical_from(1, v.len(), v)))
    });
    reg!(t, "isletter", "isletter(s)", "True for letters.", "text", |_, args, _| {
        let s = text_arg(&args, 0, "isletter")?;
        let v: Vec<bool> = s.chars().map(|c| c.is_alphabetic()).collect();
        ret(Value::Num(Matrix::logical_from(1, v.len(), v)))
    });
    reg!(
        t,
        "isstrprop",
        "isstrprop(s, 'alpha'|'digit'|'wspace'|'upper'|'lower'|'punct'|'alphanum')",
        "Character class test.",
        "text",
        |_, args, _| {
            let s = text_arg(&args, 0, "isstrprop")?;
            let p = arg_str(&args, 1, "isstrprop")?;
            let v: Vec<bool> = s
                .chars()
                .map(|c| match p.as_str() {
                    "alpha" => c.is_alphabetic(),
                    "digit" => c.is_ascii_digit(),
                    "wspace" => c.is_whitespace(),
                    "upper" => c.is_uppercase(),
                    "lower" => c.is_lowercase(),
                    "punct" => c.is_ascii_punctuation(),
                    "alphanum" => c.is_alphanumeric(),
                    _ => false,
                })
                .collect();
            ret(Value::Num(Matrix::logical_from(1, v.len(), v)))
        }
    );
    reg!(t, "pad", "pad(s, n), pad(s, n, 'left')", "Pad text with spaces to n characters.", "text", |_, args, _| {
        let s = text_arg(&args, 0, "pad")?;
        let n = arg_usize(&args, 1, "pad")?;
        let left = opt_str(&args, 2).map(|d| d == "left").unwrap_or(false);
        ret(Value::Str(pad_or_fit(&s, n, left)))
    });
    reg!(t, "extractBefore", "extractBefore(s, pattern)", "Text before the first occurrence of the pattern.", "text", |_, args, _| {
        let s = text_arg(&args, 0, "extractBefore")?;
        let p = text_arg(&args, 1, "extractBefore")?;
        ret(Value::Str(s.find(&p).map(|k| s[..k].to_string()).unwrap_or_default()))
    });
    reg!(t, "extractAfter", "extractAfter(s, pattern)", "Text after the first occurrence of the pattern.", "text", |_, args, _| {
        let s = text_arg(&args, 0, "extractAfter")?;
        let p = text_arg(&args, 1, "extractAfter")?;
        ret(Value::Str(s.find(&p).map(|k| s[k + p.len()..].to_string()).unwrap_or_default()))
    });
    reg!(t, "dec2bin", "dec2bin(n), dec2bin(n, len)", "Binary text of an integer.", "text", |_, args, _| {
        let n = arg_f64(&args, 0, "dec2bin")? as u64;
        let len = opt_usize(&args, 1, 0)?;
        let s = format!("{n:b}");
        ret(Value::Str(format!("{}{s}", "0".repeat(len.saturating_sub(s.len())))))
    });
    reg!(t, "bin2dec", "bin2dec(s)", "Integer from binary text.", "text", |_, args, _| {
        let s = text_arg(&args, 0, "bin2dec")?;
        ret(Value::scalar(u64::from_str_radix(s.trim(), 2).map(|v| v as f64).unwrap_or(f64::NAN)))
    });
    reg!(t, "dec2hex", "dec2hex(n)", "Hexadecimal text of an integer.", "text", |_, args, _| {
        let n = arg_f64(&args, 0, "dec2hex")? as u64;
        ret(Value::Str(format!("{n:X}")))
    });
    reg!(t, "hex2dec", "hex2dec(s)", "Integer from hexadecimal text.", "text", |_, args, _| {
        let s = text_arg(&args, 0, "hex2dec")?;
        ret(Value::scalar(u64::from_str_radix(s.trim(), 16).map(|v| v as f64).unwrap_or(f64::NAN)))
    });
    reg!(t, "num2cell_text", "num2cell_text(x)", "Numbers to a cell of texts.", "text", |_, args, _| {
        let m = args[0].to_matrix()?;
        ret(Value::Cell(Cell { rows: m.rows, cols: m.cols, items: m.re.iter().map(|v| Value::Str(crate::format::fmt_scalar(*v, false))).collect() }))
    });
    reg!(t, "compose", "compose(format, a, b, ...)", "Formatted text (same as sprintf).", "text", |_, args, _| {
        need(&args, 1, "compose")?;
        let f = text_arg(&args, 0, "compose")?;
        ret(Value::Str(sprintf(&f, &args[1..])?))
    });
    reg!(t, "datestr", "datestr(now)", "Date text (the current date and time).", "text", |_, _, _| ret(Value::Str(super::env::now_text())));
}
