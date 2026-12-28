//! Operators with MATLAB semantics: implicit expansion, complex arithmetic, matrix products and
//! divisions, comparisons that produce logical arrays.

use crate::error::{MlError, MlResult};
use crate::value::{Matrix, Value};

fn operand(v: &Value, op: &str) -> MlResult<Matrix> {
    match v {
        Value::Num(m) => Ok(m.clone()),
        Value::Str(_) => v.to_matrix(),
        other => {
            Err(MlError::new("MATLAB:UndefinedFunction", format!("Operator '{op}' is not supported for operands of type '{}'.", other.class_name())))
        }
    }
}

/// Broadcast shape of two operands (implicit expansion).
fn broadcast_shape(a: &Matrix, b: &Matrix, op: &str) -> MlResult<(usize, usize)> {
    let dim = |x: usize, y: usize| -> Option<usize> {
        if x == y {
            Some(x)
        } else if x == 1 {
            Some(y)
        } else if y == 1 {
            Some(x)
        } else {
            None
        }
    };
    match (dim(a.rows, b.rows), dim(a.cols, b.cols)) {
        (Some(r), Some(c)) => Ok((r, c)),
        _ => Err(MlError::new(
            "MATLAB:sizeDimensionsMustMatch",
            format!("Arrays have incompatible sizes for this operation ({} and {} for '{op}').", a.shape_text(), b.shape_text()),
        )),
    }
}

#[inline]
fn pick(m: &Matrix, i: usize, j: usize) -> usize {
    let r = if m.rows == 1 { 0 } else { i };
    let c = if m.cols == 1 { 0 } else { j };
    c * m.rows + r
}

/// Elementwise real operation with broadcasting.
fn zip_real(a: &Matrix, b: &Matrix, op: &str, f: impl Fn(f64, f64) -> f64) -> MlResult<Matrix> {
    let (rows, cols) = broadcast_shape(a, b, op)?;
    let mut re = Vec::with_capacity(rows * cols);
    for j in 0..cols {
        for i in 0..rows {
            re.push(f(a.re[pick(a, i, j)], b.re[pick(b, i, j)]));
        }
    }
    Ok(Matrix::new(rows, cols, re))
}

/// Elementwise complex operation with broadcasting.
fn zip_complex(a: &Matrix, b: &Matrix, op: &str, f: impl Fn((f64, f64), (f64, f64)) -> (f64, f64)) -> MlResult<Matrix> {
    let (rows, cols) = broadcast_shape(a, b, op)?;
    let mut re = Vec::with_capacity(rows * cols);
    let mut im = Vec::with_capacity(rows * cols);
    for j in 0..cols {
        for i in 0..rows {
            let ka = pick(a, i, j);
            let kb = pick(b, i, j);
            let (x, y) = f((a.re[ka], a.at_im(ka)), (b.re[kb], b.at_im(kb)));
            re.push(x);
            im.push(y);
        }
    }
    Ok(Matrix::new_complex(rows, cols, re, im))
}

fn zip_logical(a: &Matrix, b: &Matrix, op: &str, f: impl Fn(f64, f64) -> bool) -> MlResult<Matrix> {
    let (rows, cols) = broadcast_shape(a, b, op)?;
    let mut out = Vec::with_capacity(rows * cols);
    for j in 0..cols {
        for i in 0..rows {
            out.push(f(a.re[pick(a, i, j)], b.re[pick(b, i, j)]));
        }
    }
    Ok(Matrix::logical_from(rows, cols, out))
}

pub fn cmul(a: (f64, f64), b: (f64, f64)) -> (f64, f64) {
    (a.0 * b.0 - a.1 * b.1, a.0 * b.1 + a.1 * b.0)
}

pub fn cdiv(a: (f64, f64), b: (f64, f64)) -> (f64, f64) {
    let d = b.0 * b.0 + b.1 * b.1;
    if d == 0.0 {
        // MATLAB: x/0 = Inf with the sign of x, 0/0 = NaN
        return (if a.0 == 0.0 { f64::NAN } else { a.0 / 0.0 }, if a.1 == 0.0 { 0.0 } else { a.1 / 0.0 });
    }
    ((a.0 * b.0 + a.1 * b.1) / d, (a.1 * b.0 - a.0 * b.1) / d)
}

pub fn cpow(a: (f64, f64), b: (f64, f64)) -> (f64, f64) {
    if a.0 == 0.0 && a.1 == 0.0 {
        return if b.0 == 0.0 && b.1 == 0.0 { (1.0, 0.0) } else { (0.0, 0.0) };
    }
    // z^w = exp(w log z)
    let r = (a.0 * a.0 + a.1 * a.1).sqrt();
    let theta = a.1.atan2(a.0);
    let (lr, li) = (r.ln(), theta);
    let (wr, wi) = cmul(b, (lr, li));
    let e = wr.exp();
    (e * wi.cos(), e * wi.sin())
}

/// Real power that returns a complex number when MATLAB would (negative base, fractional exponent).
fn real_pow_needs_complex(a: &Matrix, b: &Matrix) -> bool {
    if a.is_complex() || b.is_complex() {
        return true;
    }
    let b_has_fraction = b.re.iter().any(|v| v.fract() != 0.0);
    b_has_fraction && a.re.iter().any(|v| *v < 0.0)
}

pub fn binary(op: &str, l: &Value, r: &Value) -> MlResult<Value> {
    let a = operand(l, op)?;
    let b = operand(r, op)?;
    // Integer classes: int op double and int op int (same class) stay in the class, rounded
    // and saturated after the operation, as in MATLAB. Comparisons are not affected.
    let int_class = match (a.int_class, b.int_class) {
        (Some(x), Some(y)) if x != y => {
            return Err(MlError::new(
                "MATLAB:mixedClasses",
                format!(
                    "Integers can only be combined with integers of the same class, or scalar doubles ({} and {} were given).",
                    x.name(),
                    y.name()
                ),
            ));
        }
        (Some(x), _) | (_, Some(x)) => Some(x),
        _ => None,
    };
    if let Some(class) = int_class {
        if matches!(op, "+" | "-" | ".*" | "./" | ".\\" | ".^" | "*" | "/" | "\\" | "^") {
            let out = binary(op, &Value::Num(a.clone().as_double()), &Value::Num(b.clone().as_double()))?;
            return match out {
                Value::Num(m) => Ok(Value::Num(m.into_int_class(class))),
                other => Ok(other),
            };
        }
    }
    let complex = a.is_complex() || b.is_complex();
    let m = match op {
        "+" => {
            if complex {
                zip_complex(&a, &b, op, |x, y| (x.0 + y.0, x.1 + y.1))?
            } else {
                zip_real(&a, &b, op, |x, y| x + y)?
            }
        }
        "-" => {
            if complex {
                zip_complex(&a, &b, op, |x, y| (x.0 - y.0, x.1 - y.1))?
            } else {
                zip_real(&a, &b, op, |x, y| x - y)?
            }
        }
        ".*" => {
            if complex {
                zip_complex(&a, &b, op, cmul)?
            } else {
                zip_real(&a, &b, op, |x, y| x * y)?
            }
        }
        "./" => {
            if complex {
                zip_complex(&a, &b, op, cdiv)?
            } else {
                zip_real(&a, &b, op, |x, y| x / y)?
            }
        }
        ".\\" => {
            if complex {
                zip_complex(&a, &b, op, |x, y| cdiv(y, x))?
            } else {
                zip_real(&a, &b, op, |x, y| y / x)?
            }
        }
        ".^" => {
            if real_pow_needs_complex(&a, &b) {
                zip_complex(&a, &b, op, cpow)?
            } else {
                zip_real(&a, &b, op, |x, y| {
                    if y == 2.0 {
                        x * x
                    } else if y == 0.5 {
                        x.sqrt()
                    } else {
                        x.powf(y)
                    }
                })?
            }
        }
        "*" => {
            if a.is_scalar() || b.is_scalar() {
                return binary(".*", l, r);
            }
            matmul(&a, &b)?
        }
        "/" => {
            if b.is_scalar() {
                return binary("./", l, r);
            }
            // A / B = (B' \ A')'
            let bt = b.transpose();
            let at = a.transpose();
            mldivide(&bt, &at)?.transpose()
        }
        "\\" => {
            if a.is_scalar() {
                return binary(".\\", l, r);
            }
            mldivide(&a, &b)?
        }
        "^" => {
            if a.is_scalar() && b.is_scalar() {
                return binary(".^", l, r);
            }
            if b.is_scalar() && a.rows == a.cols {
                let p = b.re[0];
                if p.fract() == 0.0 {
                    return Ok(Value::Num(matrix_power(&a, p as i64)?));
                }
            }
            return Err(MlError::new(
                "MATLAB:mpower",
                "Matrix power is only supported for square matrices with integer exponents; use .^ for elementwise power.",
            ));
        }
        "==" => {
            if complex {
                let (rows, cols) = broadcast_shape(&a, &b, op)?;
                let mut out = Vec::with_capacity(rows * cols);
                for j in 0..cols {
                    for i in 0..rows {
                        let (ka, kb) = (pick(&a, i, j), pick(&b, i, j));
                        out.push(a.re[ka] == b.re[kb] && a.at_im(ka) == b.at_im(kb));
                    }
                }
                Matrix::logical_from(rows, cols, out)
            } else {
                zip_logical(&a, &b, op, |x, y| x == y)?
            }
        }
        "~=" => {
            let eq = binary("==", l, r)?;
            match eq {
                Value::Num(mut m) => {
                    for v in m.re.iter_mut() {
                        *v = if *v != 0.0 { 0.0 } else { 1.0 };
                    }
                    m
                }
                _ => unreachable!(),
            }
        }
        "<" => zip_logical(&a, &b, op, |x, y| x < y)?,
        "<=" => zip_logical(&a, &b, op, |x, y| x <= y)?,
        ">" => zip_logical(&a, &b, op, |x, y| x > y)?,
        ">=" => zip_logical(&a, &b, op, |x, y| x >= y)?,
        "&" => zip_logical(&a, &b, op, |x, y| x != 0.0 && y != 0.0)?,
        "|" => zip_logical(&a, &b, op, |x, y| x != 0.0 || y != 0.0)?,
        _ => return Err(MlError::msg(format!("Unknown operator '{op}'."))),
    };
    Ok(Value::Num(m))
}

pub fn unary(op: &str, v: &Value) -> MlResult<Value> {
    let m = operand(v, op)?;
    Ok(Value::Num(match op {
        "-" => {
            if m.is_complex() {
                m.map_complex(|a, b| (-a, -b))
            } else {
                let class = m.int_class;
                let out = m.map(|x| -x);
                match class {
                    Some(c) => out.into_int_class(c),
                    None => out,
                }
            }
        }
        "~" => Matrix::logical_from(m.rows, m.cols, m.re.iter().map(|x| *x == 0.0).collect()),
        _ => return Err(MlError::msg(format!("Unknown unary operator '{op}'."))),
    }))
}

pub fn matmul(a: &Matrix, b: &Matrix) -> MlResult<Matrix> {
    if a.cols != b.rows {
        return Err(MlError::new(
            "MATLAB:innerdim",
            format!(
                "Incorrect dimensions for matrix multiplication ({} times {}). Check that the number of columns in the first matrix matches the number of rows in the second matrix. To operate on each element of the matrix individually, use TIMES (.*) for elementwise multiplication.",
                a.shape_text(),
                b.shape_text()
            ),
        ));
    }
    let (n, k, m) = (a.rows, a.cols, b.cols);
    if a.is_complex() || b.is_complex() {
        let mut re = vec![0.0; n * m];
        let mut im = vec![0.0; n * m];
        for j in 0..m {
            for p in 0..k {
                let (br, bi) = (b.re[j * k + p], b.at_im(j * k + p));
                if br == 0.0 && bi == 0.0 {
                    continue;
                }
                for i in 0..n {
                    let (ar, ai) = (a.re[p * n + i], a.at_im(p * n + i));
                    re[j * n + i] += ar * br - ai * bi;
                    im[j * n + i] += ar * bi + ai * br;
                }
            }
        }
        return Ok(Matrix::new_complex(n, m, re, im));
    }
    let mut out = vec![0.0; n * m];
    for j in 0..m {
        for p in 0..k {
            let bv = b.re[j * k + p];
            if bv == 0.0 {
                continue;
            }
            let col = &a.re[p * n..(p + 1) * n];
            let dst = &mut out[j * n..(j + 1) * n];
            for i in 0..n {
                dst[i] += col[i] * bv;
            }
        }
    }
    Ok(Matrix::new(n, m, out))
}

fn matrix_power(a: &Matrix, p: i64) -> MlResult<Matrix> {
    let n = a.rows;
    let mut result = Matrix::zeros(n, n);
    for i in 0..n {
        result.set(i, i, 1.0);
    }
    let (base, p) = if p < 0 { (inverse(a)?, -p) } else { (a.clone(), p) };
    let mut base = base;
    let mut e = p;
    while e > 0 {
        if e & 1 == 1 {
            result = matmul(&result, &base)?;
        }
        e >>= 1;
        if e > 0 {
            base = matmul(&base, &base)?;
        }
    }
    Ok(result)
}

fn to_mat(m: &Matrix) -> fiduwave_dsp::linalg::Mat {
    fiduwave_dsp::linalg::Mat::from_rows(&m.to_rows())
}

pub fn from_mat(m: &fiduwave_dsp::linalg::Mat) -> Matrix {
    let rows: Vec<Vec<f64>> = (0..m.rows).map(|i| m.row(i).to_vec()).collect();
    Matrix::from_rows(&rows)
}

pub fn inverse(a: &Matrix) -> MlResult<Matrix> {
    if a.rows != a.cols {
        return Err(MlError::new("MATLAB:square", "Matrix must be square."));
    }
    if a.is_complex() {
        return Err(MlError::msg("Complex matrix inversion is not supported."));
    }
    let inv =
        fiduwave_dsp::linalg::inverse(&to_mat(a)).map_err(|_| MlError::new("MATLAB:singularMatrix", "Matrix is singular to working precision."))?;
    Ok(from_mat(&inv))
}

/// `A \ B`: the solution of A x = B column by column (least squares when A is not square).
pub fn mldivide(a: &Matrix, b: &Matrix) -> MlResult<Matrix> {
    if a.rows != b.rows {
        return Err(MlError::new("MATLAB:dimagree", format!("Matrix dimensions must agree ({} and {}).", a.shape_text(), b.shape_text())));
    }
    if a.is_complex() || b.is_complex() {
        return Err(MlError::msg("Complex linear systems are not supported; use real matrices."));
    }
    let am = to_mat(a);
    let mut cols: Vec<Vec<f64>> = Vec::with_capacity(b.cols);
    for j in 0..b.cols {
        let rhs = b.column(j);
        let x = if a.rows == a.cols {
            match fiduwave_dsp::linalg::solve(&am, &rhs) {
                Ok(x) => x,
                Err(_) => fiduwave_dsp::linalg::lstsq(&am, &rhs).map_err(|e| MlError::new("MATLAB:singularMatrix", e.to_string()))?,
            }
        } else {
            fiduwave_dsp::linalg::lstsq(&am, &rhs).map_err(|e| MlError::new("MATLAB:lstsq", e.to_string()))?
        };
        cols.push(x);
    }
    let n = a.cols;
    let mut out = Matrix::zeros(n, b.cols);
    for (j, c) in cols.iter().enumerate() {
        for i in 0..n {
            out.set(i, j, c[i]);
        }
    }
    Ok(out)
}

/// Concatenate values horizontally (`[a, b]`).
pub fn hcat(items: &[Value]) -> MlResult<Value> {
    let items: Vec<&Value> = items.iter().filter(|v| !(matches!(v, Value::Num(m) if m.rows == 0 && m.cols == 0))).collect();
    if items.is_empty() {
        return Ok(Value::empty());
    }
    if items.iter().any(|v| matches!(v, Value::Cell(_))) {
        // cells concatenate as cells; other values are wrapped
        let mut rows = 0;
        let mut cols = Vec::new();
        for v in &items {
            match v {
                Value::Cell(c) => {
                    if c.numel() == 0 {
                        continue;
                    }
                    if rows == 0 {
                        rows = c.rows;
                    }
                    if c.rows != rows {
                        return Err(MlError::new("MATLAB:catenate:dimensionMismatch", "Dimensions of arrays being concatenated are not consistent."));
                    }
                    for j in 0..c.cols {
                        cols.push((0..c.rows).map(|i| c.get(i, j).clone()).collect::<Vec<_>>());
                    }
                }
                other => {
                    if rows == 0 {
                        rows = 1;
                    }
                    if rows != 1 {
                        return Err(MlError::new("MATLAB:catenate:dimensionMismatch", "Dimensions of arrays being concatenated are not consistent."));
                    }
                    cols.push(vec![(*other).clone()]);
                }
            }
        }
        let mut c = crate::value::Cell { rows, cols: cols.len(), items: Vec::new() };
        for col in cols {
            c.items.extend(col);
        }
        return Ok(Value::Cell(c));
    }
    if items.iter().all(|v| matches!(v, Value::Str(_))) {
        let mut s = String::new();
        for v in &items {
            if let Value::Str(t) = v {
                s.push_str(t);
            }
        }
        return Ok(Value::Str(s));
    }
    if items.iter().any(|v| matches!(v, Value::Struct(_) | Value::Func(_))) {
        return Err(MlError::new("MATLAB:catenate", "Structs and function handles cannot be concatenated into arrays here."));
    }
    let text_result = items.iter().any(|v| matches!(v, Value::Str(_)));
    let mats: Vec<Matrix> = items.iter().map(|v| v.to_matrix()).collect::<MlResult<Vec<_>>>()?;
    let rows = mats.iter().find(|m| m.numel() > 0).map(|m| m.rows).unwrap_or(0);
    for m in &mats {
        if m.numel() > 0 && m.rows != rows {
            return Err(MlError::new(
                "MATLAB:catenate:dimensionMismatch",
                format!("Dimensions of arrays being concatenated are not consistent ({} rows and {} rows).", rows, m.rows),
            ));
        }
    }
    let cols: usize = mats.iter().filter(|m| m.numel() > 0).map(|m| m.cols).sum();
    let complex = mats.iter().any(|m| m.is_complex());
    let logical = mats.iter().all(|m| m.logical);
    let mut re = Vec::with_capacity(rows * cols);
    let mut im = Vec::with_capacity(if complex { rows * cols } else { 0 });
    for m in &mats {
        if m.numel() == 0 {
            continue;
        }
        re.extend_from_slice(&m.re);
        if complex {
            im.extend((0..m.numel()).map(|k| m.at_im(k)));
        }
    }
    let int_class = mats.iter().find_map(|m| m.int_class);
    let mut out = Matrix { rows, cols, re, im: if complex { Some(im) } else { None }, logical, int_class };
    if text_result {
        return Ok(Value::Str(out.re.iter().map(|v| char::from_u32(*v as u32).unwrap_or('?')).collect()));
    }
    if complex {
        out = out.simplified();
    }
    Ok(Value::Num(out))
}

/// Concatenate values vertically (`[a; b]`).
pub fn vcat(items: &[Value]) -> MlResult<Value> {
    let items: Vec<&Value> = items.iter().filter(|v| !(matches!(v, Value::Num(m) if m.rows == 0 && m.cols == 0))).collect();
    if items.is_empty() {
        return Ok(Value::empty());
    }
    if items.len() == 1 {
        return Ok(items[0].clone());
    }
    if items.iter().any(|v| matches!(v, Value::Cell(_))) {
        let mut cols = 0;
        let mut rows: Vec<Vec<Value>> = Vec::new();
        for v in &items {
            match v {
                Value::Cell(c) => {
                    if c.numel() == 0 {
                        continue;
                    }
                    if cols == 0 {
                        cols = c.cols;
                    }
                    if c.cols != cols {
                        return Err(MlError::new("MATLAB:catenate:dimensionMismatch", "Dimensions of arrays being concatenated are not consistent."));
                    }
                    for i in 0..c.rows {
                        rows.push((0..c.cols).map(|j| c.get(i, j).clone()).collect());
                    }
                }
                other => {
                    if cols == 0 {
                        cols = 1;
                    }
                    if cols != 1 {
                        return Err(MlError::new("MATLAB:catenate:dimensionMismatch", "Dimensions of arrays being concatenated are not consistent."));
                    }
                    rows.push(vec![(*other).clone()]);
                }
            }
        }
        let r = rows.len();
        let mut c = crate::value::Cell { rows: r, cols, items: vec![Value::empty(); r * cols] };
        for (i, row) in rows.into_iter().enumerate() {
            for (j, v) in row.into_iter().enumerate() {
                c.items[j * r + i] = v;
            }
        }
        return Ok(Value::Cell(c));
    }
    if items.iter().all(|v| matches!(v, Value::Str(_))) {
        // a char matrix: rows must have equal length (MATLAB errors otherwise); joined with newlines here
        let lens: Vec<usize> = items.iter().map(|v| v.as_str().map(|s| s.chars().count()).unwrap_or(0)).collect();
        if lens.iter().any(|l| *l != lens[0]) {
            return Err(MlError::new(
                "MATLAB:catenate:dimensionMismatch",
                "Dimensions of arrays being concatenated are not consistent (use char or a cell array for rows of different lengths).",
            ));
        }
        let joined: Vec<String> = items.iter().filter_map(|v| v.as_str().map(|s| s.to_string())).collect();
        return Ok(Value::Str(joined.join("\n")));
    }
    let mats: Vec<Matrix> = items.iter().map(|v| v.to_matrix()).collect::<MlResult<Vec<_>>>()?;
    let cols = mats.iter().find(|m| m.numel() > 0).map(|m| m.cols).unwrap_or(0);
    for m in &mats {
        if m.numel() > 0 && m.cols != cols {
            return Err(MlError::new(
                "MATLAB:catenate:dimensionMismatch",
                format!("Dimensions of arrays being concatenated are not consistent ({} columns and {} columns).", cols, m.cols),
            ));
        }
    }
    let rows: usize = mats.iter().filter(|m| m.numel() > 0).map(|m| m.rows).sum();
    let complex = mats.iter().any(|m| m.is_complex());
    let logical = mats.iter().all(|m| m.logical);
    let int_class = mats.iter().find_map(|m| m.int_class);
    let mut out =
        Matrix { rows, cols, re: vec![0.0; rows * cols], im: if complex { Some(vec![0.0; rows * cols]) } else { None }, logical, int_class };
    let mut r0 = 0;
    for m in &mats {
        if m.numel() == 0 {
            continue;
        }
        for j in 0..cols {
            for i in 0..m.rows {
                out.re[j * rows + r0 + i] = m.re[j * m.rows + i];
                if let Some(im) = out.im.as_mut() {
                    im[j * rows + r0 + i] = m.at_im(j * m.rows + i);
                }
            }
        }
        r0 += m.rows;
    }
    Ok(Value::Num(out.simplified()))
}

/// `a:step:b` as a row vector.
pub fn range(start: f64, step: f64, end: f64) -> Matrix {
    if step == 0.0 || (step > 0.0 && start > end) || (step < 0.0 && start < end) || !start.is_finite() || !end.is_finite() || !step.is_finite() {
        return Matrix { rows: 1, cols: 0, re: Vec::new(), im: None, logical: false, int_class: None };
    }
    let n = ((end - start) / step + 1e-10).floor() as usize + 1;
    let v: Vec<f64> = (0..n).map(|k| start + k as f64 * step).collect();
    Matrix::row(v)
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn broadcasting_and_products() {
        let a = Value::Num(Matrix::from_rows(&[vec![1.0, 2.0], vec![3.0, 4.0]]));
        let col = Value::col(vec![10.0, 20.0]);
        let r = binary("+", &a, &col).unwrap();
        assert_eq!(r.as_matrix().unwrap().to_rows(), vec![vec![11.0, 12.0], vec![23.0, 24.0]]);
        let p = binary("*", &a, &a).unwrap();
        assert_eq!(p.as_matrix().unwrap().to_rows(), vec![vec![7.0, 10.0], vec![15.0, 22.0]]);
        let x = binary("\\", &a, &col).unwrap();
        let xs = x.as_matrix().unwrap();
        assert!((xs.re[0] - 0.0).abs() < 1e-12 && (xs.re[1] - 5.0).abs() < 1e-12);
        let c = binary(".^", &Value::scalar(-8.0), &Value::scalar(1.0 / 3.0)).unwrap();
        let cm = c.as_matrix().unwrap();
        assert!(cm.is_complex() && (cm.re[0] - 1.0).abs() < 1e-9 && (cm.at_im(0) - 1.7320508).abs() < 1e-6);
        assert_eq!(range(1.0, 1.0, 5.0).cols, 5);
        assert_eq!(range(0.0, 0.1, 1.0).cols, 11);
        assert_eq!(range(5.0, -2.0, 1.0).re, vec![5.0, 3.0, 1.0]);
    }
}
