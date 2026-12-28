//! Values of the language: column-major numeric matrices (real or complex, double or logical),
//! character arrays, cell arrays, structs and function handles.

use crate::ast::Expr;
use crate::error::{MlError, MlResult};
use std::sync::Arc;

/// A numeric matrix in column-major order (`re[col * rows + row]`), optionally complex.
#[derive(Clone, Debug, PartialEq)]
pub struct Matrix {
    pub rows: usize,
    pub cols: usize,
    pub re: Vec<f64>,
    pub im: Option<Vec<f64>>,
    /// A logical array (the result of a comparison, `true`, `false`, `logical`).
    pub logical: bool,
    /// An integer class (`int8` .. `uint64`): values are kept rounded and saturated.
    pub int_class: Option<IntClass>,
}

/// MATLAB integer classes. Values live in the `re` vector as doubles, rounded and
/// saturated to the class range after every operation.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct IntClass {
    pub bits: u8,
    pub signed: bool,
}

impl IntClass {
    pub fn parse(name: &str) -> Option<IntClass> {
        Some(match name {
            "int8" => IntClass { bits: 8, signed: true },
            "uint8" => IntClass { bits: 8, signed: false },
            "int16" => IntClass { bits: 16, signed: true },
            "uint16" => IntClass { bits: 16, signed: false },
            "int32" => IntClass { bits: 32, signed: true },
            "uint32" => IntClass { bits: 32, signed: false },
            "int64" => IntClass { bits: 64, signed: true },
            "uint64" => IntClass { bits: 64, signed: false },
            _ => return None,
        })
    }
    pub fn name(&self) -> &'static str {
        match (self.bits, self.signed) {
            (8, true) => "int8",
            (8, false) => "uint8",
            (16, true) => "int16",
            (16, false) => "uint16",
            (32, true) => "int32",
            (32, false) => "uint32",
            (64, true) => "int64",
            _ => "uint64",
        }
    }
    pub fn min(&self) -> f64 {
        if self.signed { -(2f64.powi(self.bits as i32 - 1)) } else { 0.0 }
    }
    pub fn max(&self) -> f64 {
        if self.signed { 2f64.powi(self.bits as i32 - 1) - 1.0 } else { 2f64.powi(self.bits as i32) - 1.0 }
    }
    /// Round half away from zero, then clamp to the range (NaN becomes 0 as in MATLAB).
    pub fn saturate(&self, v: f64) -> f64 {
        if v.is_nan() {
            return 0.0;
        }
        v.round().clamp(self.min(), self.max())
    }
}

impl Matrix {
    /// Tag the matrix with an integer class and saturate every element.
    pub fn into_int_class(mut self, class: IntClass) -> Matrix {
        self.im = None;
        self.logical = false;
        for v in &mut self.re {
            *v = class.saturate(*v);
        }
        self.int_class = Some(class);
        self
    }
    /// Re-apply the integer class of the matrix after arithmetic (no-op for doubles).
    pub fn resaturate(mut self) -> Matrix {
        if let Some(class) = self.int_class {
            self.im = None;
            for v in &mut self.re {
                *v = class.saturate(*v);
            }
        }
        self
    }
    pub fn is_integer_class(&self) -> bool {
        self.int_class.is_some()
    }
    pub fn empty() -> Matrix {
        Matrix { rows: 0, cols: 0, re: Vec::new(), im: None, logical: false, int_class: None }
    }
    pub fn scalar(v: f64) -> Matrix {
        Matrix { rows: 1, cols: 1, re: vec![v], im: None, logical: false, int_class: None }
    }
    pub fn complex_scalar(re: f64, im: f64) -> Matrix {
        Matrix { rows: 1, cols: 1, re: vec![re], im: Some(vec![im]), logical: false, int_class: None }
    }
    pub fn logical_scalar(b: bool) -> Matrix {
        Matrix { rows: 1, cols: 1, re: vec![if b { 1.0 } else { 0.0 }], im: None, logical: true, int_class: None }
    }
    pub fn zeros(rows: usize, cols: usize) -> Matrix {
        Matrix { rows, cols, re: vec![0.0; rows * cols], im: None, logical: false, int_class: None }
    }
    pub fn filled(rows: usize, cols: usize, v: f64) -> Matrix {
        Matrix { rows, cols, re: vec![v; rows * cols], im: None, logical: false, int_class: None }
    }
    pub fn row(v: Vec<f64>) -> Matrix {
        Matrix { rows: 1, cols: v.len(), re: v, im: None, logical: false, int_class: None }
    }
    pub fn col(v: Vec<f64>) -> Matrix {
        Matrix { rows: v.len(), cols: 1, re: v, im: None, logical: false, int_class: None }
    }
    /// A matrix with the given shape from column-major data.
    pub fn new(rows: usize, cols: usize, re: Vec<f64>) -> Matrix {
        debug_assert_eq!(re.len(), rows * cols);
        Matrix { rows, cols, re, im: None, logical: false, int_class: None }
    }
    pub fn new_complex(rows: usize, cols: usize, re: Vec<f64>, im: Vec<f64>) -> Matrix {
        let m = Matrix { rows, cols, re, im: Some(im), logical: false, int_class: None };
        m.simplified()
    }
    /// Build from rows (row-major input).
    pub fn from_rows(rows: &[Vec<f64>]) -> Matrix {
        let r = rows.len();
        let c = rows.first().map(|x| x.len()).unwrap_or(0);
        let mut re = vec![0.0; r * c];
        for (i, row) in rows.iter().enumerate() {
            for (j, v) in row.iter().enumerate().take(c) {
                re[j * r + i] = *v;
            }
        }
        Matrix { rows: r, cols: c, re, im: None, logical: false, int_class: None }
    }
    pub fn logical_from(rows: usize, cols: usize, v: Vec<bool>) -> Matrix {
        Matrix { rows, cols, re: v.into_iter().map(|b| if b { 1.0 } else { 0.0 }).collect(), im: None, logical: true, int_class: None }
    }
    pub fn numel(&self) -> usize {
        self.rows * self.cols
    }
    pub fn is_empty(&self) -> bool {
        self.numel() == 0
    }
    pub fn is_scalar(&self) -> bool {
        self.numel() == 1
    }
    pub fn is_vector(&self) -> bool {
        (self.rows == 1 || self.cols == 1) && self.numel() >= 1
    }
    pub fn is_complex(&self) -> bool {
        self.im.is_some()
    }
    pub fn get(&self, i: usize, j: usize) -> f64 {
        self.re[j * self.rows + i]
    }
    pub fn get_im(&self, i: usize, j: usize) -> f64 {
        self.im.as_ref().map(|im| im[j * self.rows + i]).unwrap_or(0.0)
    }
    pub fn set(&mut self, i: usize, j: usize, v: f64) {
        let r = self.rows;
        self.re[j * r + i] = v;
    }
    pub fn at(&self, k: usize) -> f64 {
        self.re[k]
    }
    pub fn at_im(&self, k: usize) -> f64 {
        self.im.as_ref().map(|im| im[k]).unwrap_or(0.0)
    }
    /// Rows as vectors (row-major copy).
    pub fn to_rows(&self) -> Vec<Vec<f64>> {
        (0..self.rows).map(|i| (0..self.cols).map(|j| self.get(i, j)).collect()).collect()
    }
    pub fn column(&self, j: usize) -> Vec<f64> {
        self.re[j * self.rows..(j + 1) * self.rows].to_vec()
    }
    pub fn transpose(&self) -> Matrix {
        let mut out = Matrix {
            rows: self.cols,
            cols: self.rows,
            re: vec![0.0; self.numel()],
            im: self.im.as_ref().map(|_| vec![0.0; self.numel()]),
            logical: self.logical,
            int_class: self.int_class,
        };
        for i in 0..self.rows {
            for j in 0..self.cols {
                out.re[i * self.cols + j] = self.re[j * self.rows + i];
                if let (Some(oi), Some(si)) = (out.im.as_mut(), self.im.as_ref()) {
                    oi[i * self.cols + j] = si[j * self.rows + i];
                }
            }
        }
        out
    }
    pub fn ctranspose(&self) -> Matrix {
        let mut t = self.transpose();
        if let Some(im) = t.im.as_mut() {
            for v in im.iter_mut() {
                *v = -*v;
            }
        }
        t
    }
    pub fn reshape(&self, rows: usize, cols: usize) -> MlResult<Matrix> {
        if rows * cols != self.numel() {
            return Err(MlError::new(
                "MATLAB:getReshapeDims:notSameNumel",
                format!("To RESHAPE the number of elements must not change. ({} elements into {rows}x{cols})", self.numel()),
            ));
        }
        Ok(Matrix { rows, cols, re: self.re.clone(), im: self.im.clone(), logical: self.logical, int_class: self.int_class })
    }
    /// Apply a real function elementwise (the imaginary part is dropped).
    pub fn map(&self, f: impl Fn(f64) -> f64) -> Matrix {
        Matrix { rows: self.rows, cols: self.cols, re: self.re.iter().map(|v| f(*v)).collect(), im: None, logical: false, int_class: None }
    }
    /// Apply a complex function elementwise.
    pub fn map_complex(&self, f: impl Fn(f64, f64) -> (f64, f64)) -> Matrix {
        let mut re = Vec::with_capacity(self.numel());
        let mut im = Vec::with_capacity(self.numel());
        for k in 0..self.numel() {
            let (a, b) = f(self.re[k], self.at_im(k));
            re.push(a);
            im.push(b);
        }
        Matrix { rows: self.rows, cols: self.cols, re, im: Some(im), logical: false, int_class: None }.simplified()
    }
    /// Drop an all-zero imaginary part (MATLAB keeps results real when they are).
    pub fn simplified(mut self) -> Matrix {
        if let Some(im) = &self.im {
            if im.iter().all(|v| *v == 0.0) {
                self.im = None;
            }
        }
        self
    }
    pub fn real_part(&self) -> Matrix {
        Matrix { rows: self.rows, cols: self.cols, re: self.re.clone(), im: None, logical: false, int_class: None }
    }
    pub fn imag_part(&self) -> Matrix {
        Matrix {
            rows: self.rows,
            cols: self.cols,
            re: self.im.clone().unwrap_or_else(|| vec![0.0; self.numel()]),
            im: None,
            logical: false,
            int_class: None,
        }
    }
    pub fn as_double(mut self) -> Matrix {
        self.logical = false;
        self.int_class = None;
        self
    }
    pub fn all_integers(&self) -> bool {
        self.im.is_none() && self.re.iter().all(|v| v.fract() == 0.0 && v.is_finite())
    }
    pub fn shape_text(&self) -> String {
        format!("{}x{}", self.rows, self.cols)
    }
    /// Vector data regardless of orientation.
    pub fn as_slice(&self) -> &[f64] {
        &self.re
    }
    /// Same shape and element count check helper.
    pub fn same_shape(&self, other: &Matrix) -> bool {
        self.rows == other.rows && self.cols == other.cols
    }
}

/// A cell array (column-major).
#[derive(Clone, Debug, PartialEq)]
pub struct Cell {
    pub rows: usize,
    pub cols: usize,
    pub items: Vec<Value>,
}

impl Cell {
    pub fn empty() -> Cell {
        Cell { rows: 0, cols: 0, items: Vec::new() }
    }
    pub fn row(items: Vec<Value>) -> Cell {
        Cell { rows: if items.is_empty() { 0 } else { 1 }, cols: items.len(), items }
    }
    pub fn col(items: Vec<Value>) -> Cell {
        Cell { rows: items.len(), cols: if items.is_empty() { 0 } else { 1 }, items }
    }
    pub fn numel(&self) -> usize {
        self.rows * self.cols
    }
    pub fn get(&self, i: usize, j: usize) -> &Value {
        &self.items[j * self.rows + i]
    }
}

/// A scalar struct whose fields keep their insertion order.
#[derive(Clone, Debug, PartialEq, Default)]
pub struct Struct {
    pub fields: Vec<(String, Value)>,
}

impl Struct {
    pub fn new() -> Struct {
        Struct { fields: Vec::new() }
    }
    pub fn get(&self, name: &str) -> Option<&Value> {
        self.fields.iter().find(|(k, _)| k == name).map(|(_, v)| v)
    }
    pub fn get_mut(&mut self, name: &str) -> Option<&mut Value> {
        self.fields.iter_mut().find(|(k, _)| k == name).map(|(_, v)| v)
    }
    pub fn set(&mut self, name: &str, v: Value) {
        match self.fields.iter_mut().find(|(k, _)| k == name) {
            Some((_, slot)) => *slot = v,
            None => self.fields.push((name.to_string(), v)),
        }
    }
    pub fn remove(&mut self, name: &str) -> bool {
        let before = self.fields.len();
        self.fields.retain(|(k, _)| k != name);
        before != self.fields.len()
    }
    pub fn has(&self, name: &str) -> bool {
        self.fields.iter().any(|(k, _)| k == name)
    }
    pub fn names(&self) -> Vec<String> {
        self.fields.iter().map(|(k, _)| k.clone()).collect()
    }
}

/// A function handle: a named function or an anonymous function with its captured variables.
#[derive(Clone, Debug)]
pub struct FuncHandle {
    /// `@name`
    pub name: Option<String>,
    /// `@(params) body`
    pub params: Vec<String>,
    pub body: Option<Expr>,
    pub captured: Vec<(String, Value)>,
    /// Source text, for display.
    pub text: String,
}

impl PartialEq for FuncHandle {
    fn eq(&self, other: &Self) -> bool {
        self.text == other.text
    }
}

#[derive(Clone, Debug, PartialEq)]
pub enum Value {
    Num(Matrix),
    /// A character row vector (`'abc'`) or a string (`"abc"`).
    Str(String),
    Cell(Cell),
    Struct(Struct),
    Func(Arc<FuncHandle>),
    /// The bare `:` passed as an index argument.
    Colon,
}

impl Value {
    pub fn scalar(v: f64) -> Value {
        Value::Num(Matrix::scalar(v))
    }
    pub fn logical(b: bool) -> Value {
        Value::Num(Matrix::logical_scalar(b))
    }
    pub fn row(v: Vec<f64>) -> Value {
        Value::Num(Matrix::row(v))
    }
    pub fn col(v: Vec<f64>) -> Value {
        Value::Num(Matrix::col(v))
    }
    pub fn empty() -> Value {
        Value::Num(Matrix::empty())
    }
    pub fn str(s: impl Into<String>) -> Value {
        Value::Str(s.into())
    }
    pub fn from_matrix(m: Matrix) -> Value {
        Value::Num(m)
    }

    pub fn class_name(&self) -> &'static str {
        match self {
            Value::Num(m) if m.logical => "logical",
            Value::Num(m) if m.int_class.is_some() => m.int_class.map(|c| c.name()).unwrap_or("double"),
            Value::Num(_) => "double",
            Value::Str(_) => "char",
            Value::Cell(_) => "cell",
            Value::Struct(_) => "struct",
            Value::Func(_) => "function_handle",
            Value::Colon => "char",
        }
    }

    pub fn size(&self) -> (usize, usize) {
        match self {
            Value::Num(m) => (m.rows, m.cols),
            Value::Str(s) => {
                let n = s.chars().count();
                (if n == 0 { 0 } else { 1 }, n)
            }
            Value::Cell(c) => (c.rows, c.cols),
            Value::Struct(_) => (1, 1),
            Value::Func(_) => (1, 1),
            Value::Colon => (1, 1),
        }
    }

    pub fn numel(&self) -> usize {
        let (r, c) = self.size();
        r * c
    }

    pub fn is_empty(&self) -> bool {
        self.numel() == 0
    }

    /// The numeric matrix behind a value (characters become their codes).
    pub fn to_matrix(&self) -> MlResult<Matrix> {
        match self {
            Value::Num(m) => Ok(m.clone()),
            Value::Str(s) => Ok(Matrix::row(s.chars().map(|c| c as u32 as f64).collect())),
            Value::Cell(_) => Err(MlError::new(
                "MATLAB:cellArray",
                "Conversion to double from cell is not possible. Use cell2mat or braces to extract the contents.",
            )),
            Value::Struct(_) => Err(MlError::new("MATLAB:struct", "Conversion to double from struct is not possible.")),
            Value::Func(_) => Err(MlError::new("MATLAB:func", "Conversion to double from function_handle is not possible.")),
            Value::Colon => Ok(Matrix::empty()),
        }
    }

    pub fn as_matrix(&self) -> Option<&Matrix> {
        match self {
            Value::Num(m) => Some(m),
            _ => None,
        }
    }

    /// Real scalar.
    pub fn to_f64(&self) -> MlResult<f64> {
        match self {
            Value::Num(m) if m.numel() == 1 => Ok(m.re[0]),
            Value::Num(m) if m.numel() == 0 => Err(MlError::new("MATLAB:expectedScalar", "Expected a scalar but the value is empty.")),
            Value::Num(m) => Err(MlError::new("MATLAB:expectedScalar", format!("Expected a scalar but the value is {}.", m.shape_text()))),
            Value::Str(s) if s.chars().count() == 1 => Ok(s.chars().next().unwrap() as u32 as f64),
            other => Err(MlError::new("MATLAB:expectedScalar", format!("Expected a number but received a {}.", other.class_name()))),
        }
    }

    pub fn to_usize(&self) -> MlResult<usize> {
        let v = self.to_f64()?;
        if v < 0.0 || v.fract() != 0.0 || !v.is_finite() {
            return Err(MlError::new("MATLAB:expectedNonnegativeInteger", format!("Expected a non-negative integer but received {v}.")));
        }
        Ok(v as usize)
    }

    pub fn to_bool(&self) -> MlResult<bool> {
        Ok(self.is_true())
    }

    /// MATLAB truth: non-empty and every element non-zero.
    pub fn is_true(&self) -> bool {
        match self {
            Value::Num(m) => !m.is_empty() && (0..m.numel()).all(|k| m.re[k] != 0.0 || m.at_im(k) != 0.0),
            Value::Str(s) => !s.is_empty() && s.chars().all(|c| c != '\0'),
            Value::Cell(_) | Value::Struct(_) | Value::Func(_) | Value::Colon => false,
        }
    }

    /// Text of a char array or string; numbers become their text.
    pub fn to_text(&self) -> MlResult<String> {
        match self {
            Value::Str(s) => Ok(s.clone()),
            Value::Num(m) if m.rows <= 1 => Ok(m.re.iter().map(|v| char::from_u32(*v as u32).unwrap_or('?')).collect()),
            Value::Num(m) => {
                // a char matrix is stored numerically only after conversions; show rows
                Ok(m.to_rows()
                    .iter()
                    .map(|r| r.iter().map(|v| char::from_u32(*v as u32).unwrap_or('?')).collect::<String>())
                    .collect::<Vec<_>>()
                    .join("\n"))
            }
            other => Err(MlError::new("MATLAB:expectedString", format!("Expected text but received a {}.", other.class_name()))),
        }
    }

    pub fn is_text(&self) -> bool {
        matches!(self, Value::Str(_))
    }

    pub fn as_str(&self) -> Option<&str> {
        match self {
            Value::Str(s) => Some(s.as_str()),
            _ => None,
        }
    }

    /// Flattened real values in column-major order (characters become codes).
    pub fn to_vec(&self) -> MlResult<Vec<f64>> {
        Ok(self.to_matrix()?.re)
    }

    /// A row vector of the given values when the input was a row (or scalar), else a column.
    pub fn same_orientation(&self, v: Vec<f64>) -> Value {
        let (r, _) = self.size();
        if r == 1 { Value::row(v) } else { Value::col(v) }
    }

    pub fn short_description(&self) -> String {
        match self {
            Value::Num(m) if m.numel() == 1 && m.im.is_none() => crate::format::fmt_scalar(m.re[0], false),
            Value::Num(m) => format!(
                "{} {}",
                m.shape_text(),
                if m.logical {
                    "logical"
                } else if m.is_complex() {
                    "complex double"
                } else {
                    "double"
                }
            ),
            Value::Str(s) => format!("'{}'", if s.chars().count() > 24 { format!("{}…", s.chars().take(23).collect::<String>()) } else { s.clone() }),
            Value::Cell(c) => format!("{}x{} cell", c.rows, c.cols),
            Value::Struct(s) => format!("struct ({} fields)", s.fields.len()),
            Value::Func(f) => f.text.clone(),
            Value::Colon => ":".into(),
        }
    }
}
