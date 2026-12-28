//! The built-in function library, grouped as MATLAB's documentation groups it.

pub mod cells;
pub mod core;
pub mod env;
pub mod io;
pub mod plotting;
pub mod regex;
pub mod signal;
pub mod stats;
pub mod strings;

use crate::error::{MlError, MlResult};
use crate::interp::Interp;
use crate::value::{Matrix, Value};
use std::collections::HashMap;
use std::sync::OnceLock;

pub type BuiltinFn = fn(&mut Interp, Vec<Value>, usize) -> MlResult<Vec<Value>>;

pub struct Builtin {
    pub name: &'static str,
    pub func: BuiltinFn,
    pub signature: &'static str,
    pub help: &'static str,
    pub category: &'static str,
}

fn table() -> &'static HashMap<&'static str, Builtin> {
    static TABLE: OnceLock<HashMap<&'static str, Builtin>> = OnceLock::new();
    TABLE.get_or_init(|| {
        let mut v: Vec<Builtin> = Vec::new();
        core::register(&mut v);
        strings::register(&mut v);
        cells::register(&mut v);
        signal::register(&mut v);
        stats::register(&mut v);
        plotting::register(&mut v);
        io::register(&mut v);
        env::register(&mut v);
        let mut m = HashMap::new();
        for b in v {
            m.insert(b.name, b);
        }
        m
    })
}

pub fn lookup(name: &str) -> Option<&'static Builtin> {
    table().get(name)
}

/// Every built-in, sorted by name.
pub fn all() -> Vec<&'static Builtin> {
    let mut v: Vec<&Builtin> = table().values().collect();
    v.sort_by(|a, b| a.name.cmp(b.name));
    v
}

pub fn count() -> usize {
    table().len()
}

/// One line of code that shows a function at work, for `help` and the reference.
pub fn example(name: &str) -> Option<&'static str> {
    static EXAMPLES: OnceLock<HashMap<&'static str, &'static str>> = OnceLock::new();
    let table = EXAMPLES.get_or_init(|| {
        let lines = include_str!("../../examples.txt").lines().map(|l| l.trim()).filter(|l| !l.is_empty() && !l.starts_with('#'));
        lines.filter_map(|l| l.split_once(':')).map(|(name, code)| (name, code.trim())).collect()
    });
    table.get(name).copied()
}

// ---------------------------------------------------------------------- argument helpers

pub fn need(args: &[Value], n: usize, name: &str) -> MlResult<()> {
    if args.len() < n {
        return Err(MlError::new("MATLAB:minrhs", format!("Not enough input arguments for {name} ({} given, {n} needed).", args.len())));
    }
    Ok(())
}

pub fn ret(v: Value) -> MlResult<Vec<Value>> {
    Ok(vec![v])
}

pub fn ret_num(v: f64) -> MlResult<Vec<Value>> {
    Ok(vec![Value::scalar(v)])
}

pub fn arg_mat(args: &[Value], i: usize, name: &str) -> MlResult<Matrix> {
    match args.get(i) {
        Some(v) => v.to_matrix().map_err(|e| MlError::new(&e.identifier, format!("{name}: argument {}: {}", i + 1, e.message))),
        None => Err(MlError::new("MATLAB:minrhs", format!("Not enough input arguments for {name}."))),
    }
}

pub fn arg_vec(args: &[Value], i: usize, name: &str) -> MlResult<Vec<f64>> {
    Ok(arg_mat(args, i, name)?.re)
}

pub fn arg_f64(args: &[Value], i: usize, name: &str) -> MlResult<f64> {
    match args.get(i) {
        Some(v) => v.to_f64().map_err(|e| MlError::new(&e.identifier, format!("{name}: argument {}: {}", i + 1, e.message))),
        None => Err(MlError::new("MATLAB:minrhs", format!("Not enough input arguments for {name}."))),
    }
}

pub fn arg_usize(args: &[Value], i: usize, name: &str) -> MlResult<usize> {
    match args.get(i) {
        Some(v) => v.to_usize().map_err(|e| MlError::new(&e.identifier, format!("{name}: argument {}: {}", i + 1, e.message))),
        None => Err(MlError::new("MATLAB:minrhs", format!("Not enough input arguments for {name}."))),
    }
}

pub fn arg_str(args: &[Value], i: usize, name: &str) -> MlResult<String> {
    match args.get(i) {
        Some(Value::Str(s)) => Ok(s.clone()),
        Some(other) => Err(MlError::new("MATLAB:invalidType", format!("{name}: argument {} must be text, not a {}.", i + 1, other.class_name()))),
        None => Err(MlError::new("MATLAB:minrhs", format!("Not enough input arguments for {name}."))),
    }
}

pub fn opt_f64(args: &[Value], i: usize, default: f64) -> MlResult<f64> {
    match args.get(i) {
        Some(Value::Num(m)) if m.numel() == 0 => Ok(default),
        Some(v) => v.to_f64(),
        None => Ok(default),
    }
}

pub fn opt_usize(args: &[Value], i: usize, default: usize) -> MlResult<usize> {
    match args.get(i) {
        Some(Value::Num(m)) if m.numel() == 0 => Ok(default),
        Some(v) => v.to_usize(),
        None => Ok(default),
    }
}

pub fn opt_str(args: &[Value], i: usize) -> Option<String> {
    match args.get(i) {
        Some(Value::Str(s)) => Some(s.clone()),
        _ => None,
    }
}

/// Name-value pairs at the end of an argument list (`'LineWidth', 2`), from position `from`.
pub fn options(args: &[Value], from: usize) -> Vec<(String, Value)> {
    let mut out = Vec::new();
    let mut i = from;
    while i + 1 < args.len() {
        if let Value::Str(k) = &args[i] {
            out.push((k.to_ascii_lowercase(), args[i + 1].clone()));
            i += 2;
        } else {
            i += 1;
        }
    }
    out
}

/// Position of the first option name (text) in an argument list, scanning from `from`.
pub fn first_option(args: &[Value], from: usize) -> usize {
    let mut i = from;
    while i < args.len() {
        if let Value::Str(s) = &args[i] {
            if i + 1 < args.len() && crate::plot::parse_linespec(s).is_none() {
                return i;
            }
            if i + 1 >= args.len() && crate::plot::parse_linespec(s).is_none() {
                return i;
            }
        }
        i += 1;
    }
    args.len()
}

/// Reduce along a dimension: `f` maps one vector to one number. `dim` = 1 (down columns),
/// 2 (across rows) or None (first non-singleton dimension, MATLAB's default).
pub fn reduce(m: &Matrix, dim: Option<usize>, f: impl Fn(&[f64]) -> f64) -> Matrix {
    let dim = dim.unwrap_or(if m.rows == 1 { 2 } else { 1 });
    if m.numel() == 0 && dim == 1 && m.cols == 0 {
        return Matrix::scalar(f(&[]));
    }
    match dim {
        1 => Matrix::row((0..m.cols).map(|j| f(&m.re[j * m.rows..(j + 1) * m.rows])).collect()),
        2 => Matrix::col((0..m.rows).map(|i| f(&(0..m.cols).map(|j| m.re[j * m.rows + i]).collect::<Vec<_>>())).collect()),
        _ => m.clone(),
    }
}

/// Reduction over every element (`'all'`).
pub fn reduce_all(m: &Matrix, f: impl Fn(&[f64]) -> f64) -> Matrix {
    Matrix::scalar(f(&m.re))
}

/// The dimension argument of a reduction (`sum(x, 2)`, `sum(x, 'all')`).
pub enum DimArg {
    Default,
    Dim(usize),
    All,
}

pub fn dim_arg(args: &[Value], i: usize) -> MlResult<DimArg> {
    match args.get(i) {
        None => Ok(DimArg::Default),
        Some(Value::Str(s)) if s.eq_ignore_ascii_case("all") => Ok(DimArg::All),
        Some(Value::Num(m)) if m.numel() == 0 => Ok(DimArg::Default),
        Some(v) => Ok(DimArg::Dim(v.to_usize()?)),
    }
}

pub fn apply_reduction(m: &Matrix, d: &DimArg, f: impl Fn(&[f64]) -> f64) -> Matrix {
    match d {
        DimArg::Default => reduce(m, None, f),
        DimArg::Dim(k) => reduce(m, Some(*k), f),
        DimArg::All => reduce_all(m, f),
    }
}

/// Map a vector-to-vector function along a dimension (cumsum, sort, ...), keeping the shape.
pub fn map_dim(m: &Matrix, dim: Option<usize>, f: impl Fn(&[f64]) -> Vec<f64>) -> Matrix {
    let dim = dim.unwrap_or(if m.rows == 1 { 2 } else { 1 });
    let mut out = Matrix::zeros(m.rows, m.cols);
    match dim {
        1 => {
            for j in 0..m.cols {
                let v = f(&m.re[j * m.rows..(j + 1) * m.rows]);
                for (i, x) in v.into_iter().enumerate().take(m.rows) {
                    out.re[j * m.rows + i] = x;
                }
            }
        }
        _ => {
            for i in 0..m.rows {
                let row: Vec<f64> = (0..m.cols).map(|j| m.re[j * m.rows + i]).collect();
                let v = f(&row);
                for (j, x) in v.into_iter().enumerate().take(m.cols) {
                    out.re[j * m.rows + i] = x;
                }
            }
        }
    }
    out
}

/// Add one built-in.
#[macro_export]
macro_rules! reg {
    ($t:expr, $name:expr, $sig:expr, $help:expr, $cat:expr, $f:expr) => {
        $t.push($crate::builtins::Builtin { name: $name, func: $f, signature: $sig, help: $help, category: $cat })
    };
}
