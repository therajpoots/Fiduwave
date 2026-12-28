//! MATLAB-style display of values (`format short` / `format long`), `num2str`, `mat2str` and
//! the `sprintf` engine (format cycling over all arguments, as MATLAB does).

use crate::error::{MlError, MlResult};
use crate::value::{Matrix, Value};
use std::fmt::Write;

/// One number as MATLAB prints it on its own (`format short`: 4 decimals, integers plain).
pub fn fmt_scalar(v: f64, long: bool) -> String {
    if v.is_nan() {
        return "NaN".into();
    }
    if v.is_infinite() {
        return if v > 0.0 { "Inf".into() } else { "-Inf".into() };
    }
    if v.fract() == 0.0 && v.abs() < 1e9 {
        return format!("{}", v as i64);
    }
    if long {
        if v.abs() >= 1e-5 && v.abs() < 1e5 {
            let s = format!("{v:.15}");
            return trim_zeros(&s);
        }
        return scientific(v, 15);
    }
    if v.abs() >= 1e-3 && v.abs() < 1e3 { format!("{v:.4}") } else { scientific(v, 4) }
}

/// `1.8056e+03`: the exponent has a sign and at least two digits, as in C and MATLAB.
pub fn scientific(v: f64, decimals: usize) -> String {
    let text = format!("{v:.decimals$e}");
    match text.split_once('e').and_then(|(m, e)| Some((m, e.parse::<i32>().ok()?))) {
        Some((mantissa, e)) => format!("{mantissa}e{}{:02}", if e < 0 { '-' } else { '+' }, e.abs()),
        None => text,
    }
}

fn trim_zeros(s: &str) -> String {
    if s.contains('.') {
        let t = s.trim_end_matches('0');
        let t = t.trim_end_matches('.');
        t.to_string()
    } else {
        s.to_string()
    }
}

/// The text block MATLAB prints for `name = value` (display without a trailing semicolon).
pub fn display(name: &str, v: &Value, long: bool) -> String {
    let mut out = String::new();
    match v {
        Value::Num(m) if m.is_empty() => {
            let shape = if m.rows == 0 && m.cols == 0 {
                "[]".to_string()
            } else {
                format!("{}×{} empty {} array", m.rows, m.cols, if m.logical { "logical" } else { "double" })
            };
            let _ = write!(out, "{name} =\n\n     {shape}\n\n");
        }
        Value::Num(m) => {
            let _ = write!(out, "{name} =\n\n");
            if let Some(class) = class_line(m) {
                let _ = write!(out, "  {class}\n\n");
            }
            out.push_str(&matrix_text(m, long));
            out.push('\n');
        }
        Value::Str(s) => {
            if s.is_empty() {
                let _ = write!(out, "{name} =\n\n  0×0 empty char array\n\n");
            } else if s.contains('\n') {
                let _ = write!(out, "{name} =\n\n");
                for line in s.lines() {
                    let _ = writeln!(out, "    '{line}'");
                }
                out.push('\n');
            } else {
                let _ = write!(out, "{name} =\n\n    '{s}'\n\n");
            }
        }
        Value::Cell(c) => {
            let _ = write!(out, "{name} =\n\n  {}×{} cell array\n\n", c.rows, c.cols);
            if c.numel() > 0 {
                for i in 0..c.rows {
                    out.push_str("  ");
                    for j in 0..c.cols {
                        let _ = write!(out, "  {{{}}}", cell_item_text(c.get(i, j)));
                    }
                    out.push('\n');
                }
                out.push('\n');
            }
        }
        Value::Struct(s) => {
            let _ = write!(out, "{name} = \n\n  struct with fields:\n\n");
            let w = s.fields.iter().map(|(k, _)| k.chars().count()).max().unwrap_or(0);
            for (k, v) in &s.fields {
                let _ = writeln!(out, "    {k:>w$}: {}", inline_text(v), w = w);
            }
            if s.fields.is_empty() {
                out.push_str("    (no fields)\n");
            }
            out.push('\n');
        }
        Value::Func(f) => {
            let _ = write!(out, "{name} =\n\n  function_handle with value:\n\n    {}\n\n", f.text);
        }
        Value::Colon => {
            let _ = write!(out, "{name} =\n\n    ':'\n\n");
        }
    }
    out
}

/// The line that names the class of an array that does not hold doubles.
fn class_line(m: &Matrix) -> Option<String> {
    let name = if m.logical { "logical" } else { m.int_class.as_ref()?.name() };
    Some(match (m.rows, m.cols) {
        (1, 1) => name.to_string(),
        (r, c) if m.logical => format!("{r}×{c} logical array"),
        (1, c) => format!("1×{c} {name} row vector"),
        (r, 1) => format!("{r}×1 {name} column vector"),
        (r, c) => format!("{r}×{c} {name} matrix"),
    })
}

/// What `disp(v)` prints.
pub fn disp(v: &Value, long: bool) -> String {
    match v {
        Value::Num(m) if m.is_empty() => String::new(),
        Value::Num(m) => matrix_text(m, long),
        Value::Str(s) => format!("{s}\n"),
        Value::Cell(_) | Value::Struct(_) | Value::Func(_) | Value::Colon => {
            let d = display("x", v, long);
            d.splitn(3, '\n').nth(2).unwrap_or("").to_string()
        }
    }
}

fn inline_text(v: &Value) -> String {
    match v {
        Value::Num(m) if m.numel() == 1 => scalar_inline(m, 0),
        Value::Num(m) if m.is_empty() => "[]".into(),
        Value::Num(m) if m.rows == 1 && m.cols <= 10 && m.im.is_none() => {
            format!("[{}]", (0..m.cols).map(|k| fmt_scalar(m.re[k], false)).collect::<Vec<_>>().join(" "))
        }
        Value::Num(m) => format!("[{} {}]", m.shape_text(), if m.logical { "logical" } else { "double" }),
        Value::Str(s) => format!("'{s}'"),
        Value::Cell(c) => format!("{{{}×{} cell}}", c.rows, c.cols),
        Value::Struct(s) => format!("[1×1 struct with {} fields]", s.fields.len()),
        Value::Func(f) => f.text.clone(),
        Value::Colon => "':'".into(),
    }
}

fn cell_item_text(v: &Value) -> String {
    match v {
        Value::Num(m) if m.numel() == 1 => format!("[{}]", scalar_inline(m, 0)),
        Value::Num(m) if m.is_empty() => "0×0 double".into(),
        Value::Num(m) if m.rows == 1 && m.cols <= 6 && m.im.is_none() => {
            format!("[{}]", (0..m.cols).map(|k| fmt_scalar(m.re[k], false)).collect::<Vec<_>>().join(" "))
        }
        Value::Num(m) => format!("{} {}", m.shape_text(), if m.logical { "logical" } else { "double" }),
        Value::Str(s) => format!("'{s}'"),
        Value::Cell(c) => format!("{}×{} cell", c.rows, c.cols),
        Value::Struct(_) => "1×1 struct".into(),
        Value::Func(f) => f.text.clone(),
        Value::Colon => "':'".into(),
    }
}

fn scalar_inline(m: &Matrix, k: usize) -> String {
    if m.logical {
        return if m.re[k] != 0.0 { "true".into() } else { "false".into() };
    }
    if m.is_complex() {
        return complex_text(m.re[k], m.at_im(k), false, 4);
    }
    fmt_scalar(m.re[k], false)
}

fn complex_text(re: f64, im: f64, long: bool, decimals: usize) -> String {
    let sign = if im < 0.0 || (im == 0.0 && im.is_sign_negative()) { "-" } else { "+" };
    let (a, b) =
        if long { (format!("{re:.15}"), format!("{:.15}", im.abs())) } else { (format!("{re:.*}", decimals), format!("{:.*}", decimals, im.abs())) };
    format!("{a} {sign} {b}i")
}

/// Column layout of a matrix as MATLAB prints it (with a common scale factor when needed).
pub fn matrix_text(m: &Matrix, long: bool) -> String {
    let mut out = String::new();
    let n = m.numel();
    if n == 0 {
        return out;
    }
    if m.is_complex() {
        for i in 0..m.rows {
            for j in 0..m.cols {
                let _ = write!(out, "   {}", complex_text(m.get(i, j), m.get_im(i, j), long, 4));
            }
            out.push('\n');
        }
        return out;
    }
    let finite: Vec<f64> = m.re.iter().copied().filter(|v| v.is_finite()).collect();
    let max_abs = finite.iter().fold(0.0f64, |a, v| a.max(v.abs()));
    let integers = m.logical || m.int_class.is_some() || m.re.iter().all(|v| !v.is_finite() || (v.fract() == 0.0 && v.abs() < 1e9));
    if integers {
        let strings: Vec<String> =
            m.re.iter()
                .map(|v| {
                    if v.is_nan() {
                        "NaN".into()
                    } else if v.is_infinite() {
                        if *v > 0.0 { "Inf".into() } else { "-Inf".into() }
                    } else {
                        format!("{}", *v as i64)
                    }
                })
                .collect();
        // MATLAB uses a column width of 6 for values below 1000 and 12 above (format short).
        let digits = strings.iter().map(|s| s.trim_start_matches('-').len()).max().unwrap_or(1);
        let longest = strings.iter().map(|s| s.len()).max().unwrap_or(1);
        let width = match () {
            _ if m.logical || m.int_class.is_some() => longest + 3,
            _ if digits <= 3 => 6.max(longest + 2),
            _ => 12.max(longest + 2),
        };
        for i in 0..m.rows {
            for j in 0..m.cols {
                let _ = write!(out, "{:>width$}", strings[j * m.rows + i], width = width);
            }
            out.push('\n');
        }
        return out;
    }
    if long {
        for i in 0..m.rows {
            for j in 0..m.cols {
                let v = m.get(i, j);
                let s = if v.is_finite() {
                    if v.abs() >= 1e-5 && v.abs() < 1e5 { format!("{v:.15}") } else { scientific(v, 15) }
                } else {
                    fmt_scalar(v, true)
                };
                let _ = write!(out, "  {s:>20}");
            }
            out.push('\n');
        }
        return out;
    }
    if n == 1 {
        let s = fmt_scalar(m.re[0], false);
        let _ = writeln!(out, "{s:>width$}", width = 10.max(s.len() + 3));
        return out;
    }
    // format short: a common scale factor when the largest magnitude leaves [1e-3, 1e3)
    let mut scale = 0i32;
    if max_abs > 0.0 && (max_abs >= 1e3 || max_abs < 1e-3) {
        scale = max_abs.log10().floor() as i32;
        let _ = writeln!(out, "   1.0e{}{:02} *\n", if scale < 0 { "-" } else { "+" }, scale.abs());
    }
    let factor = 10f64.powi(scale);
    for i in 0..m.rows {
        for j in 0..m.cols {
            let v = m.get(i, j);
            let s = if v.is_finite() { format!("{:.4}", v / factor) } else { fmt_scalar(v, false) };
            let _ = write!(out, "{s:>10}");
        }
        out.push('\n');
    }
    out
}

/// `num2str` with MATLAB's default precision rule.
pub fn num2str(v: &Value, precision: Option<usize>, fmt: Option<&str>) -> MlResult<String> {
    match v {
        Value::Str(s) => Ok(s.clone()),
        Value::Num(m) => {
            if let Some(f) = fmt {
                let rows: Vec<String> = (0..m.rows.max(1))
                    .map(|i| {
                        let vals: Vec<Value> = (0..m.cols).map(|j| Value::scalar(m.get(i, j))).collect();
                        sprintf(f, &vals).unwrap_or_default()
                    })
                    .collect();
                return Ok(rows.join("\n"));
            }
            if m.is_empty() {
                return Ok(String::new());
            }
            let one = |x: f64| -> String {
                if let Some(p) = precision {
                    return format_g(x, p);
                }
                if x.fract() == 0.0 && x.abs() < 1e15 {
                    return format!("{}", x as i64);
                }
                let digits = if x == 0.0 || !x.is_finite() { 5 } else { ((x.abs().log10().floor() as i64) + 5).max(5) as usize };
                format_g(x, digits)
            };
            if m.is_complex() {
                let pair = |k: usize| format!("{}{}{}i", one(m.re[k]), if m.at_im(k) < 0.0 { "-" } else { "+" }, one(m.at_im(k).abs()));
                return Ok((0..m.numel()).map(pair).collect::<Vec<_>>().join("  "));
            }
            if m.numel() == 1 {
                return Ok(one(m.re[0]));
            }
            let strings: Vec<Vec<String>> = m.to_rows().iter().map(|r| r.iter().map(|x| one(*x)).collect()).collect();
            let w = strings.iter().flatten().map(|s| s.len()).max().unwrap_or(1);
            Ok(strings.iter().map(|r| r.iter().map(|s| format!("{s:>w$}", w = w)).collect::<Vec<_>>().join("  ")).collect::<Vec<_>>().join("\n"))
        }
        other => Err(MlError::new("MATLAB:num2str:nonNumeric", format!("num2str needs a number or text, not a {}.", other.class_name()))),
    }
}

/// `%g`-style formatting with `p` significant digits, as C printf does.
pub fn format_g(x: f64, p: usize) -> String {
    if x.is_nan() {
        return "NaN".into();
    }
    if x.is_infinite() {
        return if x > 0.0 { "Inf".into() } else { "-Inf".into() };
    }
    if x == 0.0 {
        return "0".into();
    }
    let p = p.max(1);
    let exp = x.abs().log10().floor() as i32;
    if exp < -4 || exp >= p as i32 {
        let s = format!("{:.*e}", p - 1, x);
        // trim zeros in the mantissa and format the exponent as e+XX
        let (mant, e) = s.split_once('e').unwrap_or((&s, "0"));
        let mant = trim_zeros(mant);
        let e: i32 = e.parse().unwrap_or(0);
        format!("{mant}e{}{:02}", if e < 0 { "-" } else { "+" }, e.abs())
    } else {
        let decimals = (p as i32 - 1 - exp).max(0) as usize;
        trim_zeros(&format!("{:.*}", decimals, x))
    }
}

/// `mat2str`.
pub fn mat2str(v: &Value, precision: usize) -> MlResult<String> {
    match v {
        Value::Str(s) => Ok(format!("'{s}'")),
        Value::Num(m) => {
            let one = |k: usize| -> String {
                if m.logical {
                    return if m.re[k] != 0.0 { "true".into() } else { "false".into() };
                }
                if m.is_complex() {
                    let im = m.at_im(k);
                    return format!("{}{}{}i", format_g(m.re[k], precision), if im < 0.0 { "-" } else { "+" }, format_g(im.abs(), precision));
                }
                format_g(m.re[k], precision)
            };
            if m.numel() == 1 {
                return Ok(one(0));
            }
            let rows: Vec<String> = (0..m.rows).map(|i| (0..m.cols).map(|j| one(j * m.rows + i)).collect::<Vec<_>>().join(" ")).collect();
            Ok(format!("[{}]", rows.join(";")))
        }
        other => Err(MlError::new("MATLAB:mat2str:nonNumeric", format!("mat2str needs a numeric or char array, not a {}.", other.class_name()))),
    }
}

/// Expand the escapes MATLAB understands inside format strings and `disp` arguments.
pub fn unescape(s: &str) -> String {
    let mut out = String::with_capacity(s.len());
    let mut chars = s.chars().peekable();
    while let Some(c) = chars.next() {
        if c == '\\' {
            match chars.next() {
                Some('n') => out.push('\n'),
                Some('t') => out.push('\t'),
                Some('r') => out.push('\r'),
                Some('\\') => out.push('\\'),
                Some('a') => out.push('\u{7}'),
                Some('b') => out.push('\u{8}'),
                Some('"') => out.push('"'),
                Some('\'') => out.push('\''),
                Some(other) => {
                    out.push('\\');
                    out.push(other);
                }
                None => out.push('\\'),
            }
        } else {
            out.push(c);
        }
    }
    out
}

/// One argument of `sprintf` after flattening: a number or a piece of text.
#[derive(Clone, Debug)]
enum Arg {
    Num(f64),
    Text(String),
}

fn flatten_args(args: &[Value]) -> MlResult<Vec<Arg>> {
    let mut out = Vec::new();
    for a in args {
        match a {
            Value::Str(s) => out.push(Arg::Text(s.clone())),
            Value::Num(m) => {
                for k in 0..m.numel() {
                    out.push(Arg::Num(m.re[k]));
                }
            }
            Value::Cell(c) => {
                for item in &c.items {
                    out.extend(flatten_args(std::slice::from_ref(item))?);
                }
            }
            other => return Err(MlError::new("MATLAB:sprintf:badArg", format!("sprintf cannot print a {}.", other.class_name()))),
        }
    }
    Ok(out)
}

struct Spec {
    flags: String,
    width: Option<usize>,
    precision: Option<usize>,
    conv: char,
    /// `*` width taken from the arguments
    star_width: bool,
    star_precision: bool,
}

/// `sprintf(format, args...)`: the format is applied repeatedly until every argument is used.
pub fn sprintf(fmt: &str, args: &[Value]) -> MlResult<String> {
    let fmt = unescape(fmt);
    let args = flatten_args(args)?;
    // parse the format into literal pieces and specs
    enum Piece {
        Lit(String),
        Spec(Spec),
    }
    let mut pieces: Vec<Piece> = Vec::new();
    let chars: Vec<char> = fmt.chars().collect();
    let mut i = 0;
    let mut lit = String::new();
    while i < chars.len() {
        let c = chars[i];
        if c != '%' {
            lit.push(c);
            i += 1;
            continue;
        }
        if i + 1 < chars.len() && chars[i + 1] == '%' {
            lit.push('%');
            i += 2;
            continue;
        }
        if !lit.is_empty() {
            pieces.push(Piece::Lit(std::mem::take(&mut lit)));
        }
        i += 1;
        let mut flags = String::new();
        while i < chars.len() && "-+ 0#".contains(chars[i]) {
            flags.push(chars[i]);
            i += 1;
        }
        let mut width = None;
        let mut star_width = false;
        if i < chars.len() && chars[i] == '*' {
            star_width = true;
            i += 1;
        } else {
            let start = i;
            while i < chars.len() && chars[i].is_ascii_digit() {
                i += 1;
            }
            if i > start {
                width = chars[start..i].iter().collect::<String>().parse().ok();
            }
        }
        let mut precision = None;
        let mut star_precision = false;
        if i < chars.len() && chars[i] == '.' {
            i += 1;
            if i < chars.len() && chars[i] == '*' {
                star_precision = true;
                i += 1;
            } else {
                let start = i;
                while i < chars.len() && chars[i].is_ascii_digit() {
                    i += 1;
                }
                precision = Some(chars[start..i].iter().collect::<String>().parse().unwrap_or(0));
            }
        }
        // length modifiers are accepted and ignored
        while i < chars.len() && "lhL".contains(chars[i]) {
            i += 1;
        }
        let conv = if i < chars.len() { chars[i] } else { 'd' };
        i += 1;
        pieces.push(Piece::Spec(Spec { flags, width, precision, conv, star_width, star_precision }));
    }
    if !lit.is_empty() {
        pieces.push(Piece::Lit(lit));
    }
    let n_specs = pieces.iter().filter(|p| matches!(p, Piece::Spec(_))).count();
    let mut out = String::new();
    let mut ai = 0usize;
    if n_specs == 0 || args.is_empty() {
        for p in &pieces {
            match p {
                Piece::Lit(s) => out.push_str(s),
                Piece::Spec(sp) => {
                    if n_specs > 0 && args.is_empty() {
                        // specs without data print nothing (MATLAB prints the literal text once)
                        let _ = sp;
                    }
                }
            }
        }
        return Ok(out);
    }
    loop {
        let start_ai = ai;
        for p in &pieces {
            match p {
                Piece::Lit(s) => out.push_str(s),
                Piece::Spec(sp) => {
                    if ai >= args.len() {
                        // out of data: the format stops here
                        return Ok(out);
                    }
                    let mut width = sp.width;
                    let mut precision = sp.precision;
                    if sp.star_width {
                        if let Arg::Num(w) = args[ai] {
                            width = Some(w.max(0.0) as usize);
                        }
                        ai += 1;
                        if ai >= args.len() {
                            return Ok(out);
                        }
                    }
                    if sp.star_precision {
                        if let Arg::Num(pr) = args[ai] {
                            precision = Some(pr.max(0.0) as usize);
                        }
                        ai += 1;
                        if ai >= args.len() {
                            return Ok(out);
                        }
                    }
                    let arg = args[ai].clone();
                    let text = match (&sp.conv, &arg) {
                        ('s', Arg::Text(t)) => {
                            ai += 1;
                            match precision {
                                Some(p) => t.chars().take(p).collect(),
                                None => t.clone(),
                            }
                        }
                        ('s', Arg::Num(v)) => {
                            ai += 1;
                            if v.fract() == 0.0 && *v >= 0.0 && *v < 1114112.0 && *v >= 32.0 {
                                char::from_u32(*v as u32).map(|c| c.to_string()).unwrap_or_default()
                            } else {
                                format_g(*v, 15)
                            }
                        }
                        ('c', Arg::Num(v)) => {
                            ai += 1;
                            char::from_u32(*v as u32).map(|c| c.to_string()).unwrap_or_default()
                        }
                        ('c', Arg::Text(t)) => {
                            ai += 1;
                            t.clone()
                        }
                        ('d' | 'i' | 'u', Arg::Num(v)) => {
                            ai += 1;
                            if v.fract() != 0.0 || !v.is_finite() {
                                // MATLAB switches to %e for non-integers
                                if v.is_nan() {
                                    "NaN".into()
                                } else if v.is_infinite() {
                                    if *v > 0.0 { "Inf".into() } else { "-Inf".into() }
                                } else {
                                    format_e(*v, precision.unwrap_or(6), &sp.flags)
                                }
                            } else {
                                let s = format!("{}", *v as i64);
                                apply_flags_int(s, &sp.flags)
                            }
                        }
                        ('d' | 'i' | 'u', Arg::Text(t)) => {
                            // a string under a numeric spec prints as text (MATLAB behaviour)
                            ai += 1;
                            t.clone()
                        }
                        ('f' | 'F', Arg::Num(v)) => {
                            ai += 1;
                            if v.is_nan() {
                                "NaN".into()
                            } else if v.is_infinite() {
                                if *v > 0.0 { "Inf".into() } else { "-Inf".into() }
                            } else {
                                apply_flags_num(format!("{:.*}", precision.unwrap_or(6), v), &sp.flags, *v)
                            }
                        }
                        ('e' | 'E', Arg::Num(v)) => {
                            ai += 1;
                            let s = if v.is_finite() { format_e(*v, precision.unwrap_or(6), &sp.flags) } else { fmt_scalar(*v, false) };
                            if sp.conv == 'E' { s.to_uppercase() } else { s }
                        }
                        ('g' | 'G', Arg::Num(v)) => {
                            ai += 1;
                            let s = apply_flags_num(format_g(*v, precision.unwrap_or(6).max(1)), &sp.flags, *v);
                            if sp.conv == 'G' { s.to_uppercase() } else { s }
                        }
                        ('x' | 'X' | 'o', Arg::Num(v)) => {
                            ai += 1;
                            let n = *v as i64;
                            match sp.conv {
                                'x' => format!("{n:x}"),
                                'X' => format!("{n:X}"),
                                _ => format!("{n:o}"),
                            }
                        }
                        (_, Arg::Text(t)) => {
                            ai += 1;
                            t.clone()
                        }
                        (_, Arg::Num(v)) => {
                            ai += 1;
                            format_g(*v, 6)
                        }
                    };
                    let padded = match width {
                        Some(w) if text.chars().count() < w => {
                            let pad = w - text.chars().count();
                            if sp.flags.contains('-') {
                                format!("{text}{}", " ".repeat(pad))
                            } else if sp.flags.contains('0') && !matches!(sp.conv, 's' | 'c') {
                                let (sign, rest) = if let Some(r) = text.strip_prefix('-') { ("-", r.to_string()) } else { ("", text.clone()) };
                                format!("{sign}{}{rest}", "0".repeat(pad))
                            } else {
                                format!("{}{text}", " ".repeat(pad))
                            }
                        }
                        _ => text,
                    };
                    out.push_str(&padded);
                }
            }
        }
        if ai >= args.len() || ai == start_ai {
            break;
        }
    }
    Ok(out)
}

fn format_e(v: f64, precision: usize, flags: &str) -> String {
    let s = format!("{:.*e}", precision, v);
    let (mant, e) = s.split_once('e').unwrap_or((&s, "0"));
    let e: i32 = e.parse().unwrap_or(0);
    apply_flags_num(format!("{mant}e{}{:02}", if e < 0 { "-" } else { "+" }, e.abs()), flags, v)
}

fn apply_flags_num(s: String, flags: &str, v: f64) -> String {
    if flags.contains('+') && v >= 0.0 {
        format!("+{s}")
    } else if flags.contains(' ') && v >= 0.0 {
        format!(" {s}")
    } else {
        s
    }
}

fn apply_flags_int(s: String, flags: &str) -> String {
    if flags.contains('+') && !s.starts_with('-') { format!("+{s}") } else { s }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::value::IntClass;

    #[test]
    fn sprintf_cycles_and_formats() {
        assert_eq!(sprintf("%d, ", &[Value::row(vec![1.0, 2.0, 3.0])]).unwrap(), "1, 2, 3, ");
        assert_eq!(sprintf("%5.2f|%-4d|%s", &[Value::scalar(3.14159), Value::scalar(7.0), Value::str("ab")]).unwrap(), " 3.14|7   |ab");
        assert_eq!(sprintf("%d", &[Value::scalar(1.5)]).unwrap(), "1.500000e+00");
        assert_eq!(sprintf("%g %g %g", &[Value::row(vec![0.0001, 123456789.0, 2.5])]).unwrap(), "0.0001 1.23457e+08 2.5");
        assert_eq!(sprintf("x=%d\\n", &[Value::scalar(2.0)]).unwrap(), "x=2\n");
        assert_eq!(sprintf("%e", &[Value::scalar(12345.678)]).unwrap(), "1.234568e+04");
        assert_eq!(sprintf("%03d", &[Value::scalar(7.0)]).unwrap(), "007");
        assert_eq!(sprintf("no args\\n", &[]).unwrap(), "no args\n");
        assert_eq!(sprintf("%s=%d ", &[Value::str("a"), Value::scalar(1.0), Value::str("b")]).unwrap(), "a=1 b=");
    }

    #[test]
    fn display_matches_matlab_layout() {
        assert_eq!(display("x", &Value::scalar(5.0), false), "x =\n\n     5\n\n");
        assert_eq!(display("x", &Value::scalar(3.14159265), false), "x =\n\n    3.1416\n\n");
        assert_eq!(display("x", &Value::scalar(1805.6), false), "x =\n\n   1.8056e+03\n\n");
        assert_eq!(display("x", &Value::scalar(0.00001234), false), "x =\n\n   1.2340e-05\n\n");
        assert_eq!(display("x", &Value::scalar(2147483648.0), false), "x =\n\n   2.1475e+09\n\n");
        assert_eq!(display("x", &Value::scalar(123456789.0), false), "x =\n\n   123456789\n\n");
        assert_eq!(display("s", &Value::str("hi"), false), "s =\n\n    'hi'\n\n");
        let m = Value::Num(Matrix::from_rows(&[vec![1.0, 2.0], vec![3.0, 4.0]]));
        assert_eq!(display("A", &m, false), "A =\n\n     1     2\n     3     4\n\n");
        assert_eq!(num2str(&Value::scalar(std::f64::consts::PI), None, None).unwrap(), "3.1416");
        assert_eq!(num2str(&Value::scalar(123456.789), None, None).unwrap(), "123456.789");
        assert_eq!(num2str(&Value::scalar(42.0), None, None).unwrap(), "42");
        let z = Value::Num(Matrix { im: Some(vec![-4.5]), ..Matrix::from_rows(&[vec![3.0]]) });
        assert_eq!(num2str(&z, None, None).unwrap(), "3-4.5i");
        assert_eq!(display("z", &z, false), "z =\n\n   3.0000 - 4.5000i\n\n");
        assert_eq!(format_g(0.5, 6), "0.5");
        assert_eq!(mat2str(&m, 15).unwrap(), "[1 2;3 4]");
        let flags = Value::Num(Matrix { logical: true, ..Matrix::row(vec![1.0, 0.0, 1.0]) });
        assert_eq!(display("f", &flags, false), "f =\n\n  1×3 logical array\n\n   1   0   1\n\n");
        let whole = Value::Num(Matrix { int_class: IntClass::parse("int32"), ..Matrix::row(vec![7.0, 2147483647.0]) });
        assert_eq!(display("n", &whole, false), "n =\n\n  1×2 int32 row vector\n\n            7   2147483647\n\n");
        let big = Value::Num(Matrix::row(vec![12345.678, 1.0]));
        assert!(display("b", &big, false).contains("1.0e+04 *"));
    }
}
