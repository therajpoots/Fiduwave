//! Indexing (`a(i)`, `a(i, j)`, `c{i}`, masks, `:`) and indexed assignment with growth and
//! deletion, as MATLAB does them.

use crate::error::{MlError, MlResult};
use crate::value::{Cell, Matrix, Value};

/// A resolved index for one dimension: every position, or a list of zero-based positions with
/// the shape of the index expression.
#[derive(Clone, Debug)]
pub enum Idx {
    All,
    List(Vec<usize>, (usize, usize)),
}

impl Idx {
    pub fn positions(&self, len: usize) -> Vec<usize> {
        match self {
            Idx::All => (0..len).collect(),
            Idx::List(v, _) => v.clone(),
        }
    }
    pub fn count(&self, len: usize) -> usize {
        match self {
            Idx::All => len,
            Idx::List(v, _) => v.len(),
        }
    }
    pub fn max(&self) -> Option<usize> {
        match self {
            Idx::All => None,
            Idx::List(v, _) => v.iter().copied().max(),
        }
    }
}

/// Resolve one index argument (1-based numbers, a logical mask, or `:`) for reading or writing.
pub fn resolve(arg: &Value, position: usize) -> MlResult<Idx> {
    match arg {
        Value::Colon => Ok(Idx::All),
        Value::Str(s) if s == ":" => Ok(Idx::All),
        Value::Num(m) if m.logical => {
            let v: Vec<usize> = m.re.iter().enumerate().filter(|(_, x)| **x != 0.0).map(|(k, _)| k).collect();
            let shape = if m.rows == 1 { (1, v.len()) } else { (v.len(), 1) };
            Ok(Idx::List(v, shape))
        }
        Value::Num(m) => {
            let mut v = Vec::with_capacity(m.numel());
            for x in &m.re {
                if x.fract() != 0.0 || !x.is_finite() {
                    return Err(MlError::new(
                        "MATLAB:badsubscript",
                        format!("Index in position {position} is invalid. Array indices must be positive integers or logical values."),
                    ));
                }
                if *x < 1.0 {
                    return Err(MlError::new(
                        "MATLAB:badsubscript",
                        format!("Index in position {position} is invalid. Array indices must be positive integers or logical values."),
                    ));
                }
                v.push(*x as usize - 1);
            }
            Ok(Idx::List(v, (m.rows, m.cols)))
        }
        Value::Str(_) => Err(MlError::new("MATLAB:badsubscript", "Array indices must be positive integers or logical values, not text.")),
        other => Err(MlError::new("MATLAB:badsubscript", format!("A {} cannot be used as an index.", other.class_name()))),
    }
}

fn bounds_error(idx: usize, len: usize, position: Option<usize>) -> MlError {
    match position {
        None => MlError::new(
            "MATLAB:badsubscript",
            format!("Index exceeds the number of array elements. Index must not exceed {len} (index {}).", idx + 1),
        ),
        Some(p) => MlError::new(
            "MATLAB:badsubscript",
            format!("Index in position {p} exceeds array bounds. Index must not exceed {len} (index {}).", idx + 1),
        ),
    }
}

/// `m(args)` for a numeric matrix.
pub fn index_matrix(m: &Matrix, args: &[Value]) -> MlResult<Matrix> {
    match args.len() {
        0 => Ok(m.clone()),
        1 => {
            let idx = resolve(&args[0], 1)?;
            let n = m.numel();
            let pos = idx.positions(n);
            if let Some(mx) = idx.max() {
                if mx >= n {
                    return Err(bounds_error(mx, n, None));
                }
            }
            // shape: x(:) is a column; a vector indexed by a vector keeps the base orientation;
            // otherwise the index shape
            let (rows, cols) = match &idx {
                Idx::All => (n, 1),
                Idx::List(_, (ir, ic)) => {
                    let k = pos.len();
                    if m.is_vector() && (*ir == 1 || *ic == 1) { if m.rows == 1 { (1, k) } else { (k, 1) } } else { (*ir, *ic) }
                }
            };
            let re: Vec<f64> = pos.iter().map(|k| m.re[*k]).collect();
            let im = m.im.as_ref().map(|im| pos.iter().map(|k| im[*k]).collect());
            Ok(Matrix { rows, cols, re, im, logical: m.logical, int_class: m.int_class }.simplified())
        }
        _ => {
            // extra trailing indices must be 1 (or :)
            for (k, a) in args.iter().enumerate().skip(2) {
                match resolve(a, k + 1)? {
                    Idx::All => {}
                    Idx::List(v, _) => {
                        if v.iter().any(|x| *x != 0) {
                            return Err(MlError::new(
                                "MATLAB:badsubscript",
                                format!("Index in position {} exceeds array bounds (2-D arrays only).", k + 1),
                            ));
                        }
                    }
                }
            }
            let ri = resolve(&args[0], 1)?;
            let ci = resolve(&args[1], 2)?;
            if let Some(mx) = ri.max() {
                if mx >= m.rows {
                    return Err(bounds_error(mx, m.rows, Some(1)));
                }
            }
            if let Some(mx) = ci.max() {
                if mx >= m.cols {
                    return Err(bounds_error(mx, m.cols, Some(2)));
                }
            }
            let rp = ri.positions(m.rows);
            let cp = ci.positions(m.cols);
            let mut out = Matrix {
                rows: rp.len(),
                cols: cp.len(),
                re: Vec::with_capacity(rp.len() * cp.len()),
                im: m.im.as_ref().map(|_| Vec::new()),
                logical: m.logical,
                int_class: m.int_class,
            };
            for &j in &cp {
                for &i in &rp {
                    out.re.push(m.re[j * m.rows + i]);
                    if let (Some(oi), Some(mi)) = (out.im.as_mut(), m.im.as_ref()) {
                        oi.push(mi[j * m.rows + i]);
                    }
                }
            }
            Ok(out.simplified())
        }
    }
}

/// `v(args)` for any value with parentheses.
pub fn index_value(v: &Value, args: &[Value]) -> MlResult<Value> {
    match v {
        Value::Num(m) => Ok(Value::Num(index_matrix(m, args)?)),
        Value::Str(s) => {
            let codes = Matrix::row(s.chars().map(|c| c as u32 as f64).collect());
            let sub = index_matrix(&codes, args)?;
            if sub.rows <= 1 {
                Ok(Value::Str(sub.re.iter().map(|c| char::from_u32(*c as u32).unwrap_or('?')).collect()))
            } else {
                Ok(Value::Str(
                    sub.to_rows()
                        .iter()
                        .map(|r| r.iter().map(|c| char::from_u32(*c as u32).unwrap_or('?')).collect::<String>())
                        .collect::<Vec<_>>()
                        .join("\n"),
                ))
            }
        }
        Value::Cell(c) => {
            let positions = cell_positions(c, args)?;
            let (rows, cols) = positions.1;
            Ok(Value::Cell(Cell { rows, cols, items: positions.0.iter().map(|k| c.items[*k].clone()).collect() }))
        }
        Value::Struct(_) => {
            // s(1) is the struct itself
            let all_one = args.iter().all(|a| matches!(a, Value::Colon) || a.to_f64().map(|x| x == 1.0).unwrap_or(false));
            if all_one { Ok(v.clone()) } else { Err(MlError::new("MATLAB:badsubscript", "Struct arrays are not supported: only index 1 is valid.")) }
        }
        Value::Func(_) => Err(MlError::msg("A function handle is called, not indexed.")),
        Value::Colon => Err(MlError::msg("':' cannot be indexed.")),
    }
}

/// Zero-based linear positions selected by `args` in a cell, with the result shape.
fn cell_positions(c: &Cell, args: &[Value]) -> MlResult<(Vec<usize>, (usize, usize))> {
    let n = c.numel();
    match args.len() {
        0 => Ok(((0..n).collect(), (c.rows, c.cols))),
        1 => {
            let idx = resolve(&args[0], 1)?;
            let pos = idx.positions(n);
            if let Some(mx) = idx.max() {
                if mx >= n {
                    return Err(bounds_error(mx, n, None));
                }
            }
            let shape = match &idx {
                Idx::All => (n, 1),
                Idx::List(_, (ir, ic)) => {
                    if (c.rows == 1 || c.cols == 1) && (*ir == 1 || *ic == 1) {
                        if c.rows == 1 { (1, pos.len()) } else { (pos.len(), 1) }
                    } else {
                        (*ir, *ic)
                    }
                }
            };
            Ok((pos, shape))
        }
        _ => {
            let ri = resolve(&args[0], 1)?;
            let ci = resolve(&args[1], 2)?;
            if let Some(mx) = ri.max() {
                if mx >= c.rows {
                    return Err(bounds_error(mx, c.rows, Some(1)));
                }
            }
            if let Some(mx) = ci.max() {
                if mx >= c.cols {
                    return Err(bounds_error(mx, c.cols, Some(2)));
                }
            }
            let rp = ri.positions(c.rows);
            let cp = ci.positions(c.cols);
            let mut pos = Vec::with_capacity(rp.len() * cp.len());
            for &j in &cp {
                for &i in &rp {
                    pos.push(j * c.rows + i);
                }
            }
            Ok((pos, (rp.len(), cp.len())))
        }
    }
}

/// `c{args}`: the selected contents as a comma-separated list.
pub fn cell_brace(v: &Value, args: &[Value]) -> MlResult<Vec<Value>> {
    match v {
        Value::Cell(c) => {
            let (pos, _) = cell_positions(c, args)?;
            Ok(pos.iter().map(|k| c.items[*k].clone()).collect())
        }
        other => {
            Err(MlError::new("MATLAB:cellRefFromNonCell", format!("Brace indexing is not supported for variables of type '{}'.", other.class_name())))
        }
    }
}

/// Grow a matrix to at least `rows` x `cols`, filling with `fill`.
pub fn grow(m: &Matrix, rows: usize, cols: usize, fill: f64) -> Matrix {
    if rows <= m.rows && cols <= m.cols {
        return m.clone();
    }
    let (rows, cols) = (rows.max(m.rows), cols.max(m.cols));
    let mut out = Matrix {
        rows,
        cols,
        re: vec![fill; rows * cols],
        im: m.im.as_ref().map(|_| vec![0.0; rows * cols]),
        logical: m.logical,
        int_class: m.int_class,
    };
    for j in 0..m.cols {
        for i in 0..m.rows {
            out.re[j * rows + i] = m.re[j * m.rows + i];
            if let (Some(oi), Some(mi)) = (out.im.as_mut(), m.im.as_ref()) {
                oi[j * rows + i] = mi[j * m.rows + i];
            }
        }
    }
    out
}

fn is_deletion(rhs: &Value) -> bool {
    matches!(rhs, Value::Num(m) if m.rows == 0 && m.cols == 0 && !m.logical)
}

/// `m(args) = rhs` for numeric matrices (growth, broadcast, deletion).
pub fn assign_matrix(m: &Matrix, args: &[Value], rhs: &Matrix, deletion: bool) -> MlResult<Matrix> {
    if deletion {
        return delete_matrix(m, args);
    }
    let complex = m.is_complex() || rhs.is_complex();
    let logical = m.logical && rhs.logical;
    match args.len() {
        0 => Ok(rhs.clone()),
        1 => {
            let idx = resolve(&args[0], 1)?;
            let n = m.numel();
            let needed = idx.max().map(|x| x + 1).unwrap_or(n);
            let mut out = if needed > n {
                if m.numel() == 0 {
                    grow(m, 1, needed, 0.0)
                } else if m.rows == 1 {
                    grow(m, 1, needed, 0.0)
                } else if m.cols == 1 {
                    grow(m, needed, 1, 0.0)
                } else {
                    return Err(MlError::new("MATLAB:growArray", "Attempt to grow array along ambiguous dimension."));
                }
            } else {
                m.clone()
            };
            if complex && out.im.is_none() {
                out.im = Some(vec![0.0; out.numel()]);
            }
            out.logical = logical;
            let pos = idx.positions(out.numel());
            if rhs.numel() != 1 && rhs.numel() != pos.len() {
                return Err(MlError::new(
                    "MATLAB:subsassignnumelmismatch",
                    "Unable to perform assignment because the left and right sides have a different number of elements.",
                ));
            }
            for (t, k) in pos.iter().enumerate() {
                let src = if rhs.numel() == 1 { 0 } else { t };
                out.re[*k] = rhs.re[src];
                if let Some(oi) = out.im.as_mut() {
                    oi[*k] = rhs.at_im(src);
                }
            }
            Ok(out.simplified())
        }
        _ => {
            for (k, a) in args.iter().enumerate().skip(2) {
                if let Idx::List(v, _) = resolve(a, k + 1)? {
                    if v.iter().any(|x| *x != 0) {
                        return Err(MlError::new("MATLAB:badsubscript", "Only 2-D arrays are supported."));
                    }
                }
            }
            let ri = resolve(&args[0], 1)?;
            let ci = resolve(&args[1], 2)?;
            // `x(:, k) = v` on an empty matrix takes its row count from v
            let rows_needed = match (&ri, m.rows) {
                (Idx::All, 0) => {
                    if rhs.rows > 0 {
                        rhs.rows
                    } else {
                        rhs.numel()
                    }
                }
                _ => ri.max().map(|x| x + 1).unwrap_or(m.rows).max(m.rows),
            };
            let cols_needed = match (&ci, m.cols) {
                (Idx::All, 0) => {
                    if rhs.cols > 0 && rhs.rows > 0 {
                        rhs.cols
                    } else {
                        1
                    }
                }
                _ => ci.max().map(|x| x + 1).unwrap_or(m.cols).max(m.cols),
            };
            let mut out = grow(m, rows_needed, cols_needed, 0.0);
            if complex && out.im.is_none() {
                out.im = Some(vec![0.0; out.numel()]);
            }
            out.logical = logical;
            let rp = ri.positions(out.rows);
            let cp = ci.positions(out.cols);
            let count = rp.len() * cp.len();
            if rhs.numel() != 1 && rhs.numel() != count {
                return Err(MlError::new(
                    "MATLAB:subsassigndimmismatch",
                    format!(
                        "Unable to perform assignment because the size of the left side is {}-by-{} and the size of the right side is {}-by-{}.",
                        rp.len(),
                        cp.len(),
                        rhs.rows,
                        rhs.cols
                    ),
                ));
            }
            let mut t = 0;
            for &j in &cp {
                for &i in &rp {
                    let src = if rhs.numel() == 1 { 0 } else { t };
                    out.re[j * out.rows + i] = rhs.re[src];
                    if let Some(oi) = out.im.as_mut() {
                        oi[j * out.rows + i] = rhs.at_im(src);
                    }
                    t += 1;
                }
            }
            Ok(out.simplified())
        }
    }
}

fn delete_matrix(m: &Matrix, args: &[Value]) -> MlResult<Matrix> {
    match args.len() {
        1 => {
            let idx = resolve(&args[0], 1)?;
            let n = m.numel();
            if let Some(mx) = idx.max() {
                if mx >= n {
                    return Err(bounds_error(mx, n, None));
                }
            }
            let remove: std::collections::HashSet<usize> = idx.positions(n).into_iter().collect();
            let keep: Vec<usize> = (0..n).filter(|k| !remove.contains(k)).collect();
            let re: Vec<f64> = keep.iter().map(|k| m.re[*k]).collect();
            let im = m.im.as_ref().map(|im| keep.iter().map(|k| im[*k]).collect());
            let (rows, cols) = if m.cols == 1 && m.rows > 1 { (re.len(), 1) } else { (1, re.len()) };
            let (rows, cols) = if re.is_empty() && m.cols == 1 && m.rows > 1 {
                (0, 1)
            } else if re.is_empty() {
                (1, 0)
            } else {
                (rows, cols)
            };
            Ok(Matrix { rows, cols, re, im, logical: m.logical, int_class: m.int_class })
        }
        2 => {
            let ri = resolve(&args[0], 1)?;
            let ci = resolve(&args[1], 2)?;
            match (&ri, &ci) {
                (Idx::All, _) => {
                    let remove: std::collections::HashSet<usize> = ci.positions(m.cols).into_iter().collect();
                    let keep: Vec<usize> = (0..m.cols).filter(|j| !remove.contains(j)).collect();
                    let mut out = Matrix {
                        rows: m.rows,
                        cols: keep.len(),
                        re: Vec::new(),
                        im: m.im.as_ref().map(|_| Vec::new()),
                        logical: m.logical,
                        int_class: m.int_class,
                    };
                    for &j in &keep {
                        out.re.extend_from_slice(&m.re[j * m.rows..(j + 1) * m.rows]);
                        if let (Some(oi), Some(mi)) = (out.im.as_mut(), m.im.as_ref()) {
                            oi.extend_from_slice(&mi[j * m.rows..(j + 1) * m.rows]);
                        }
                    }
                    Ok(out)
                }
                (_, Idx::All) => {
                    let remove: std::collections::HashSet<usize> = ri.positions(m.rows).into_iter().collect();
                    let keep: Vec<usize> = (0..m.rows).filter(|i| !remove.contains(i)).collect();
                    let mut out = Matrix {
                        rows: keep.len(),
                        cols: m.cols,
                        re: Vec::new(),
                        im: m.im.as_ref().map(|_| Vec::new()),
                        logical: m.logical,
                        int_class: m.int_class,
                    };
                    for j in 0..m.cols {
                        for &i in &keep {
                            out.re.push(m.re[j * m.rows + i]);
                            if let (Some(oi), Some(mi)) = (out.im.as_mut(), m.im.as_ref()) {
                                oi.push(mi[j * m.rows + i]);
                            }
                        }
                    }
                    Ok(out)
                }
                _ => Err(MlError::new("MATLAB:subsdeldimmismatch", "A null assignment can have only one non-colon index.")),
            }
        }
        _ => Err(MlError::new("MATLAB:subsdeldimmismatch", "A null assignment can have only one non-colon index.")),
    }
}

/// `base(args) = rhs` for any value (base may be absent: a new variable).
pub fn assign_value(base: Option<Value>, args: &[Value], rhs: Value) -> MlResult<Value> {
    let deletion = is_deletion(&rhs);
    match base {
        None | Some(Value::Num(_)) => {
            let m = match base {
                Some(Value::Num(m)) => m,
                _ => Matrix::empty(),
            };
            match rhs {
                Value::Num(r) => Ok(Value::Num(assign_matrix(&m, args, &r, deletion)?)),
                Value::Str(_) => {
                    let r = rhs.to_matrix()?;
                    let out = assign_matrix(&m, args, &r, false)?;
                    // a char assigned into an empty or char-like base keeps it numeric here
                    Ok(Value::Num(out))
                }
                Value::Cell(c) if m.numel() == 0 => {
                    // `x(2) = {5}` on a fresh variable builds a cell
                    assign_value(Some(Value::Cell(Cell::empty())), args, Value::Cell(c))
                }
                Value::Struct(s) if m.numel() == 0 && args.iter().all(|a| a.to_f64().map(|x| x == 1.0).unwrap_or(false)) => Ok(Value::Struct(s)),
                other => Err(MlError::new("MATLAB:subsassign", format!("Cannot assign a {} into a numeric array.", other.class_name()))),
            }
        }
        Some(Value::Str(s)) => {
            let codes = Matrix::row(s.chars().map(|c| c as u32 as f64).collect());
            let r = match &rhs {
                Value::Num(_) | Value::Str(_) => rhs.to_matrix()?,
                other => return Err(MlError::new("MATLAB:subsassign", format!("Cannot assign a {} into a char array.", other.class_name()))),
            };
            let out = assign_matrix(&codes, args, &r, deletion)?;
            Ok(Value::Str(out.re.iter().map(|c| char::from_u32(*c as u32).unwrap_or(' ')).collect()))
        }
        Some(Value::Cell(c)) => {
            if deletion {
                return delete_cell(&c, args).map(Value::Cell);
            }
            let items: Vec<Value> = match rhs {
                Value::Cell(rc) => rc.items,
                other => vec![other],
            };
            assign_cell_items(&c, args, items).map(Value::Cell)
        }
        Some(Value::Struct(s)) => {
            if args.iter().all(|a| matches!(a, Value::Colon) || a.to_f64().map(|x| x == 1.0).unwrap_or(false)) {
                match rhs {
                    Value::Struct(r) => Ok(Value::Struct(r)),
                    _ => Err(MlError::new("MATLAB:subsassign", "A struct can only be replaced by another struct.")),
                }
            } else {
                let _ = s;
                Err(MlError::new("MATLAB:subsassign", "Struct arrays are not supported: only index 1 is valid."))
            }
        }
        Some(other) => Err(MlError::new("MATLAB:subsassign", format!("Cannot index-assign into a {}.", other.class_name()))),
    }
}

fn delete_cell(c: &Cell, args: &[Value]) -> MlResult<Cell> {
    // reuse the numeric deletion on positions
    let positions = Matrix::new(c.rows, c.cols, (0..c.numel()).map(|k| k as f64).collect());
    let kept = delete_matrix(&positions, args)?;
    Ok(Cell { rows: kept.rows, cols: kept.cols, items: kept.re.iter().map(|k| c.items[*k as usize].clone()).collect() })
}

/// `c{args} = v` or `c(args) = {..}`: assign items by position, growing the cell.
pub fn assign_cell_items(c: &Cell, args: &[Value], items: Vec<Value>) -> MlResult<Cell> {
    // use a numeric matrix of positions to compute growth and targets
    let positions = Matrix::new(c.rows, c.cols, (0..c.numel()).map(|k| k as f64 + 1.0).collect());
    let marker = Matrix::row((0..items.len()).map(|k| -(k as f64) - 1.0).collect());
    let grown = assign_matrix(&positions, args, &marker, false)?;
    let mut out = Cell { rows: grown.rows, cols: grown.cols, items: vec![Value::empty(); grown.numel()] };
    for k in 0..grown.numel() {
        let v = grown.re[k];
        if v > 0.0 {
            out.items[k] = c.items[v as usize - 1].clone();
        } else if v < 0.0 {
            out.items[k] = items[(-v) as usize - 1].clone();
        }
    }
    Ok(out)
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn indexing_and_assignment_follow_matlab() {
        let m = Matrix::from_rows(&[vec![1.0, 2.0, 3.0], vec![4.0, 5.0, 6.0]]);
        let sub = index_matrix(&m, &[Value::scalar(2.0), Value::Colon]).unwrap();
        assert_eq!(sub.to_rows(), vec![vec![4.0, 5.0, 6.0]]);
        let lin = index_matrix(&m, &[Value::row(vec![1.0, 4.0])]).unwrap();
        assert_eq!((lin.rows, lin.cols, lin.re.clone()), (1, 2, vec![1.0, 5.0]));
        let all = index_matrix(&m, &[Value::Colon]).unwrap();
        assert_eq!((all.rows, all.cols), (6, 1));
        let grown = assign_matrix(&Matrix::empty(), &[Value::scalar(3.0)], &Matrix::scalar(7.0), false).unwrap();
        assert_eq!((grown.rows, grown.cols, grown.re.clone()), (1, 3, vec![0.0, 0.0, 7.0]));
        let col = Matrix::col(vec![1.0, 2.0]);
        let grown = assign_matrix(&col, &[Value::scalar(4.0)], &Matrix::scalar(9.0), false).unwrap();
        assert_eq!((grown.rows, grown.cols), (4, 1));
        let del = assign_matrix(&m, &[Value::Colon, Value::scalar(2.0)], &Matrix::empty(), true).unwrap();
        assert_eq!(del.to_rows(), vec![vec![1.0, 3.0], vec![4.0, 6.0]]);
        let mask = Matrix::logical_from(1, 3, vec![true, false, true]);
        let v = Matrix::row(vec![10.0, 20.0, 30.0]);
        let picked = index_matrix(&v, &[Value::Num(mask)]).unwrap();
        assert_eq!(picked.re, vec![10.0, 30.0]);
        let s = assign_value(Some(Value::str("abc")), &[Value::scalar(2.0)], Value::str("X")).unwrap();
        assert_eq!(s, Value::str("aXc"));
        let c = assign_cell_items(&Cell::empty(), &[Value::scalar(2.0)], vec![Value::scalar(5.0)]).unwrap();
        assert_eq!((c.rows, c.cols), (1, 2));
        assert_eq!(c.items[1], Value::scalar(5.0));
        assert!(index_matrix(&m, &[Value::scalar(7.0)]).is_err());
    }
}
