//! Arrays, elementwise mathematics, reductions, sorting and searching, linear algebra.

use super::{
    Builtin, DimArg, apply_reduction, arg_f64, arg_mat, arg_str, arg_usize, arg_vec, dim_arg, map_dim, need, opt_f64, opt_usize, ret, ret_num,
};
use crate::error::{MlError, MlResult};
use crate::interp::Interp;
use crate::ops;
use crate::reg;
use crate::value::{Cell, Matrix, Value};
use fiduwave_dsp::ByValue;
use fiduwave_dsp::linalg::Mat;

fn to_mat(m: &Matrix) -> Mat {
    Mat::from_rows(&m.to_rows())
}

fn from_mat(m: &Mat) -> Matrix {
    ops::from_mat(m)
}

/// Shape arguments as MATLAB takes them: `zeros(n)`, `zeros(m, n)`, `zeros([m n])`.
fn shape_args(args: &[Value], name: &str) -> MlResult<(usize, usize)> {
    let nums: Vec<&Value> = args.iter().filter(|a| !matches!(a, Value::Str(_))).collect();
    match nums.len() {
        0 => Ok((1, 1)),
        1 => {
            let m = nums[0].to_matrix()?;
            match m.numel() {
                1 => {
                    let n = check_dim(m.re[0], name)?;
                    Ok((n, n))
                }
                2 => Ok((check_dim(m.re[0], name)?, check_dim(m.re[1], name)?)),
                _ => Err(MlError::new("MATLAB:invalidSize", format!("{name}: a size vector must have two elements (2-D arrays only)."))),
            }
        }
        _ => {
            let r = check_dim(nums[0].to_f64()?, name)?;
            let c = check_dim(nums[1].to_f64()?, name)?;
            for extra in &nums[2..] {
                if extra.to_f64()? != 1.0 {
                    return Err(MlError::new("MATLAB:invalidSize", format!("{name}: only 2-D arrays are supported.")));
                }
            }
            Ok((r, c))
        }
    }
}

fn check_dim(v: f64, name: &str) -> MlResult<usize> {
    if v < 0.0 || v.fract() != 0.0 || !v.is_finite() {
        return Err(MlError::new("MATLAB:invalidSize", format!("{name}: size inputs must be non-negative integers.")));
    }
    Ok(v as usize)
}

fn is_logical_value(v: &Value) -> bool {
    matches!(v, Value::Num(m) if m.logical)
}

fn elementwise_real(args: &[Value], name: &str, f: fn(f64) -> f64) -> MlResult<Vec<Value>> {
    let m = arg_mat(args, 0, name)?;
    ret(Value::Num(m.map(f)))
}

fn csqrt(re: f64, im: f64) -> (f64, f64) {
    let r = (re * re + im * im).sqrt();
    let a = ((r + re) / 2.0).max(0.0).sqrt();
    let b = ((r - re) / 2.0).max(0.0).sqrt();
    (a, if im < 0.0 { -b } else { b })
}

fn clog(re: f64, im: f64) -> (f64, f64) {
    ((re * re + im * im).sqrt().ln(), im.atan2(re))
}

fn cexp(re: f64, im: f64) -> (f64, f64) {
    let e = re.exp();
    (e * im.cos(), e * im.sin())
}

fn gamma_fn(x: f64) -> f64 {
    if x.fract() == 0.0 && x <= 0.0 {
        return f64::INFINITY;
    }
    if x < 0.5 {
        // reflection
        std::f64::consts::PI / ((std::f64::consts::PI * x).sin() * gamma_fn(1.0 - x))
    } else {
        fiduwave_dsp::stats::ln_gamma(x).exp()
    }
}

fn erfinv(y: f64) -> f64 {
    if y <= -1.0 {
        return f64::NEG_INFINITY;
    }
    if y >= 1.0 {
        return f64::INFINITY;
    }
    // Giles' approximation refined by two Newton steps
    let w = -((1.0 - y) * (1.0 + y)).ln();
    let mut x = if w < 5.0 {
        let w = w - 2.5;
        let mut p = 2.81022636e-08;
        p = 3.43273939e-07 + p * w;
        p = -3.5233877e-06 + p * w;
        p = -4.39150654e-06 + p * w;
        p = 0.00021858087 + p * w;
        p = -0.00125372503 + p * w;
        p = -0.00417768164 + p * w;
        p = 0.246640727 + p * w;
        p = 1.50140941 + p * w;
        p * y
    } else {
        let w = w.sqrt() - 3.0;
        let mut p = -0.000200214257;
        p = 0.000100950558 + p * w;
        p = 0.00134934322 + p * w;
        p = -0.00367342844 + p * w;
        p = 0.00573950773 + p * w;
        p = -0.0076224613 + p * w;
        p = 0.00943887047 + p * w;
        p = 1.00167406 + p * w;
        p = 2.83297682 + p * w;
        p * y
    };
    for _ in 0..2 {
        let err = fiduwave_dsp::stats::erf(x) - y;
        x -= err / (2.0 / std::f64::consts::PI.sqrt() * (-x * x).exp());
    }
    x
}

fn gcd(a: i64, b: i64) -> i64 {
    let (mut a, mut b) = (a.abs(), b.abs());
    while b != 0 {
        let t = a % b;
        a = b;
        b = t;
    }
    a
}

fn is_prime(n: i64) -> bool {
    if n < 2 {
        return false;
    }
    let mut d = 2;
    while d * d <= n {
        if n % d == 0 {
            return false;
        }
        d += 1;
    }
    true
}

/// Sort with NaN last (ascending) as MATLAB does.
fn sort_indices(v: &[f64], descend: bool) -> Vec<usize> {
    let mut idx: Vec<usize> = (0..v.len()).collect();
    idx.sort_by(|&a, &b| {
        let (x, y) = (v[a], v[b]);
        match (x.is_nan(), y.is_nan()) {
            (true, true) => std::cmp::Ordering::Equal,
            (true, false) => std::cmp::Ordering::Greater,
            (false, true) => std::cmp::Ordering::Less,
            _ => {
                if descend {
                    y.by_value(&x)
                } else {
                    x.by_value(&y)
                }
            }
        }
    });
    idx
}

fn minmax(interp: &mut Interp, args: Vec<Value>, nargout: usize, name: &str, is_max: bool) -> MlResult<Vec<Value>> {
    let _ = interp;
    need(&args, 1, name)?;
    let better = |a: f64, b: f64| -> bool { if is_max { a > b } else { a < b } };
    // two-argument elementwise form: max(a, b)
    if args.len() >= 2 && !matches!(&args[1], Value::Num(m) if m.numel() == 0) {
        let a = arg_mat(&args, 0, name)?;
        let b = arg_mat(&args, 1, name)?;
        let bin = ops::binary(if is_max { ">" } else { "<" }, &Value::Num(a.clone()), &Value::Num(b.clone()))?;
        let mask = bin.to_matrix()?;
        let (rows, cols) = (mask.rows, mask.cols);
        let mut out = Matrix::zeros(rows, cols);
        for j in 0..cols {
            for i in 0..rows {
                let av = a.re[(if a.cols == 1 { 0 } else { j }) * a.rows + if a.rows == 1 { 0 } else { i }];
                let bv = b.re[(if b.cols == 1 { 0 } else { j }) * b.rows + if b.rows == 1 { 0 } else { i }];
                let pick_a = if av.is_nan() {
                    false
                } else if bv.is_nan() {
                    true
                } else {
                    better(av, bv) || av == bv
                };
                out.re[j * rows + i] = if pick_a { av } else { bv };
            }
        }
        return ret(Value::Num(out));
    }
    let m = arg_mat(&args, 0, name)?;
    let dim = dim_arg(&args, 2)?;
    if m.numel() == 0 {
        return Ok(vec![Value::empty(), Value::empty()]);
    }
    let pick = |v: &[f64]| -> (f64, f64) {
        let mut best: Option<(f64, usize)> = None;
        for (k, x) in v.iter().enumerate() {
            if x.is_nan() {
                continue;
            }
            match best {
                None => best = Some((*x, k)),
                Some((bv, _)) if better(*x, bv) => best = Some((*x, k)),
                _ => {}
            }
        }
        match best {
            Some((v, k)) => (v, k as f64 + 1.0),
            None => (f64::NAN, 1.0),
        }
    };
    let (values, indices) = match dim {
        DimArg::All => {
            let (v, k) = pick(&m.re);
            (Matrix::scalar(v), Matrix::scalar(k))
        }
        DimArg::Default => {
            let d = if m.rows == 1 { 2 } else { 1 };
            (super::reduce(&m, Some(d), |v| pick(v).0), super::reduce(&m, Some(d), |v| pick(v).1))
        }
        DimArg::Dim(d) => (super::reduce(&m, Some(d), |v| pick(v).0), super::reduce(&m, Some(d), |v| pick(v).1)),
    };
    if nargout >= 2 { Ok(vec![Value::Num(values), Value::Num(indices)]) } else { ret(Value::Num(values)) }
}

fn std_var(args: &[Value], name: &str, take_sqrt: bool) -> MlResult<Vec<Value>> {
    let m = arg_mat(args, 0, name)?;
    let w = opt_f64(args, 1, 0.0)?;
    let dim = dim_arg(args, 2)?;
    let f = move |v: &[f64]| -> f64 {
        let n = v.len();
        if n == 0 {
            return f64::NAN;
        }
        let mean = v.iter().sum::<f64>() / n as f64;
        let ss: f64 = v.iter().map(|x| (x - mean).powi(2)).sum();
        let denom = if w == 1.0 || n == 1 { n as f64 } else { (n - 1) as f64 };
        let var = ss / denom;
        if take_sqrt { var.sqrt() } else { var }
    };
    ret(Value::Num(apply_reduction(&m, &dim, f)))
}

fn median_of(v: &[f64]) -> f64 {
    if v.is_empty() || v.iter().any(|x| x.is_nan()) {
        return f64::NAN;
    }
    fiduwave_dsp::stats::median(v)
}

fn mode_of(v: &[f64]) -> f64 {
    if v.is_empty() {
        return f64::NAN;
    }
    let mut sorted = v.to_vec();
    sorted.sort_by(|a, b| a.by_value(b));
    let mut best = sorted[0];
    let mut best_n = 0;
    let mut i = 0;
    while i < sorted.len() {
        let mut j = i;
        while j < sorted.len() && sorted[j] == sorted[i] {
            j += 1;
        }
        if j - i > best_n {
            best_n = j - i;
            best = sorted[i];
        }
        i = j;
    }
    best
}

fn values_equal(a: &Value, b: &Value, nan_equal: bool) -> bool {
    match (a, b) {
        (Value::Num(x), Value::Num(y)) => {
            if x.rows != y.rows || x.cols != y.cols {
                return false;
            }
            (0..x.numel()).all(|k| {
                let (p, q) = (x.re[k], y.re[k]);
                let same = p == q || (nan_equal && p.is_nan() && q.is_nan());
                same && x.at_im(k) == y.at_im(k)
            })
        }
        (Value::Str(x), Value::Str(y)) => x == y,
        (Value::Str(_), Value::Num(_)) | (Value::Num(_), Value::Str(_)) => {
            let (x, y) = (a.to_matrix(), b.to_matrix());
            match (x, y) {
                (Ok(x), Ok(y)) => x.rows == y.rows && x.cols == y.cols && x.re == y.re,
                _ => false,
            }
        }
        (Value::Cell(x), Value::Cell(y)) => {
            x.rows == y.rows && x.cols == y.cols && x.items.iter().zip(&y.items).all(|(p, q)| values_equal(p, q, nan_equal))
        }
        (Value::Struct(x), Value::Struct(y)) => {
            x.fields.len() == y.fields.len() && x.fields.iter().all(|(k, v)| y.get(k).map(|w| values_equal(v, w, nan_equal)).unwrap_or(false))
        }
        (Value::Func(x), Value::Func(y)) => x.text == y.text,
        _ => false,
    }
}

fn unique_values(interp: &mut Interp, args: Vec<Value>, nargout: usize) -> MlResult<Vec<Value>> {
    let _ = interp;
    need(&args, 1, "unique")?;
    let stable = args.iter().skip(1).any(|a| matches!(a, Value::Str(s) if s.eq_ignore_ascii_case("stable")));
    match &args[0] {
        Value::Cell(c) => {
            let strings: Vec<String> = c.items.iter().map(|v| v.to_text()).collect::<MlResult<Vec<_>>>()?;
            let mut order: Vec<usize> = (0..strings.len()).collect();
            if !stable {
                order.sort_by(|a, b| strings[*a].cmp(&strings[*b]));
            }
            let mut out: Vec<String> = Vec::new();
            let mut ia: Vec<f64> = Vec::new();
            let mut ic = vec![0.0; strings.len()];
            for k in order {
                if let Some(p) = out.iter().position(|s| *s == strings[k]) {
                    ic[k] = p as f64 + 1.0;
                } else {
                    out.push(strings[k].clone());
                    ia.push(k as f64 + 1.0);
                    ic[k] = out.len() as f64;
                }
            }
            let cell =
                if c.rows == 1 { Cell::row(out.into_iter().map(Value::Str).collect()) } else { Cell::col(out.into_iter().map(Value::Str).collect()) };
            let mut r = vec![Value::Cell(cell)];
            if nargout >= 2 {
                r.push(Value::col(ia));
            }
            if nargout >= 3 {
                r.push(Value::col(ic));
            }
            Ok(r)
        }
        v => {
            let m = v.to_matrix()?;
            let mut order: Vec<usize> = (0..m.numel()).collect();
            if !stable {
                order = sort_indices(&m.re, false);
            }
            let mut out: Vec<f64> = Vec::new();
            let mut ia: Vec<f64> = Vec::new();
            let mut ic = vec![0.0; m.numel()];
            for k in order {
                let x = m.re[k];
                match out.iter().position(|y| *y == x || (y.is_nan() && x.is_nan() && false)) {
                    Some(p) => ic[k] = p as f64 + 1.0,
                    None => {
                        out.push(x);
                        ia.push(k as f64 + 1.0);
                        ic[k] = out.len() as f64;
                    }
                }
            }
            let result = if m.rows == 1 && m.cols >= 1 { Value::row(out) } else { Value::col(out) };
            let result = if v.is_text() { Value::Str(result.to_text()?) } else { result };
            let mut r = vec![result];
            if nargout >= 2 {
                r.push(Value::col(ia));
            }
            if nargout >= 3 {
                r.push(Value::col(ic));
            }
            Ok(r)
        }
    }
}

fn set_op(args: Vec<Value>, name: &str, nargout: usize) -> MlResult<Vec<Value>> {
    need(&args, 2, name)?;
    let cell_mode = matches!(args[0], Value::Cell(_)) || matches!(args[1], Value::Cell(_));
    if cell_mode {
        let to_list = |v: &Value| -> MlResult<Vec<String>> {
            match v {
                Value::Cell(c) => c.items.iter().map(|x| x.to_text()).collect(),
                Value::Str(s) => Ok(vec![s.clone()]),
                other => Err(MlError::new("MATLAB:setop", format!("{name}: expected cell arrays of text, received a {}.", other.class_name()))),
            }
        };
        let a = to_list(&args[0])?;
        let b = to_list(&args[1])?;
        let mut out: Vec<String> = match name {
            "intersect" => a.iter().filter(|x| b.contains(x)).cloned().collect(),
            "setdiff" => a.iter().filter(|x| !b.contains(x)).cloned().collect(),
            "union" => a.iter().chain(b.iter()).cloned().collect(),
            _ => a.iter().filter(|x| !b.contains(x)).chain(b.iter().filter(|x| !a.contains(x))).cloned().collect(),
        };
        out.sort();
        out.dedup();
        let ia: Vec<f64> = out.iter().filter_map(|s| a.iter().position(|x| x == s).map(|p| p as f64 + 1.0)).collect();
        let mut r = vec![Value::Cell(Cell::row(out.into_iter().map(Value::Str).collect()))];
        if nargout >= 2 {
            r.push(Value::col(ia));
        }
        return Ok(r);
    }
    let a = arg_vec(&args, 0, name)?;
    let b = arg_vec(&args, 1, name)?;
    let mut out: Vec<f64> = match name {
        "intersect" => a.iter().filter(|x| b.contains(x)).copied().collect(),
        "setdiff" => a.iter().filter(|x| !b.contains(x)).copied().collect(),
        "union" => a.iter().chain(b.iter()).copied().collect(),
        _ => a.iter().filter(|x| !b.contains(x)).chain(b.iter().filter(|x| !a.contains(x))).copied().collect(),
    };
    out.sort_by(|x, y| x.by_value(y));
    out.dedup();
    let ia: Vec<f64> = out.iter().filter_map(|s| a.iter().position(|x| x == s).map(|p| p as f64 + 1.0)).collect();
    let column = args[0].size().0 > 1 && args[0].size().1 == 1;
    let mut r = vec![if column { Value::col(out) } else { Value::row(out) }];
    if nargout >= 2 {
        r.push(Value::col(ia));
    }
    Ok(r)
}

fn find_fn(_: &mut Interp, args: Vec<Value>, nargout: usize) -> MlResult<Vec<Value>> {
    need(&args, 1, "find")?;
    let m = arg_mat(&args, 0, "find")?;
    let limit = opt_usize(&args, 1, usize::MAX)?;
    let last = matches!(args.get(2), Some(Value::Str(s)) if s.eq_ignore_ascii_case("last"));
    let mut pos: Vec<usize> = (0..m.numel()).filter(|k| m.re[*k] != 0.0 || m.at_im(*k) != 0.0).collect();
    if last {
        pos.reverse();
    }
    pos.truncate(limit);
    if last {
        pos.reverse();
    }
    if nargout >= 2 {
        let rows: Vec<f64> = pos.iter().map(|k| (k % m.rows.max(1)) as f64 + 1.0).collect();
        let cols: Vec<f64> = pos.iter().map(|k| (k / m.rows.max(1)) as f64 + 1.0).collect();
        let mut r = vec![Value::col(rows), Value::col(cols)];
        if nargout >= 3 {
            r.push(Value::col(pos.iter().map(|k| m.re[*k]).collect()));
        }
        return Ok(r);
    }
    let v: Vec<f64> = pos.iter().map(|k| *k as f64 + 1.0).collect();
    if m.rows == 1 && m.cols >= 1 { ret(Value::row(v)) } else { ret(Value::col(v)) }
}

fn sort_fn(_: &mut Interp, args: Vec<Value>, nargout: usize) -> MlResult<Vec<Value>> {
    need(&args, 1, "sort")?;
    let descend = args.iter().skip(1).any(|a| matches!(a, Value::Str(s) if s.eq_ignore_ascii_case("descend")));
    if let Value::Cell(c) = &args[0] {
        let strings: Vec<String> = c.items.iter().map(|v| v.to_text()).collect::<MlResult<Vec<_>>>()?;
        let mut idx: Vec<usize> = (0..strings.len()).collect();
        idx.sort_by(|a, b| strings[*a].cmp(&strings[*b]));
        if descend {
            idx.reverse();
        }
        let items: Vec<Value> = idx.iter().map(|k| Value::Str(strings[*k].clone())).collect();
        let cell = if c.rows == 1 { Cell::row(items) } else { Cell::col(items) };
        let mut r = vec![Value::Cell(cell)];
        if nargout >= 2 {
            r.push(Value::row(idx.iter().map(|k| *k as f64 + 1.0).collect()));
        }
        return Ok(r);
    }
    let text = args[0].is_text();
    let m = arg_mat(&args, 0, "sort")?;
    let dim = match args.get(1) {
        Some(Value::Num(d)) if d.numel() == 1 => Some(d.re[0] as usize),
        _ => None,
    };
    let sorted = map_dim(&m, dim, |v| {
        let idx = sort_indices(v, descend);
        idx.iter().map(|k| v[*k]).collect()
    });
    let indices = map_dim(&m, dim, |v| sort_indices(v, descend).iter().map(|k| *k as f64 + 1.0).collect());
    let first = if text { Value::Str(Value::Num(sorted).to_text()?) } else { Value::Num(sorted) };
    if nargout >= 2 { Ok(vec![first, Value::Num(indices)]) } else { ret(first) }
}

fn sortrows_fn(_: &mut Interp, args: Vec<Value>, nargout: usize) -> MlResult<Vec<Value>> {
    need(&args, 1, "sortrows")?;
    let m = arg_mat(&args, 0, "sortrows")?;
    let cols: Vec<i64> = match args.get(1) {
        Some(v) => v.to_vec()?.iter().map(|c| *c as i64).collect(),
        None => (1..=m.cols as i64).collect(),
    };
    let mut idx: Vec<usize> = (0..m.rows).collect();
    idx.sort_by(|&a, &b| {
        for &c in &cols {
            let (col, desc) = ((c.unsigned_abs() as usize).saturating_sub(1), c < 0);
            let (x, y) = (m.get(a, col), m.get(b, col));
            let o = x.by_value(&y);
            let o = if desc { o.reverse() } else { o };
            if o != std::cmp::Ordering::Equal {
                return o;
            }
        }
        std::cmp::Ordering::Equal
    });
    let rows: Vec<Vec<f64>> = idx.iter().map(|i| (0..m.cols).map(|j| m.get(*i, j)).collect()).collect();
    let mut r = vec![Value::Num(Matrix::from_rows(&rows))];
    if nargout >= 2 {
        r.push(Value::col(idx.iter().map(|k| *k as f64 + 1.0).collect()));
    }
    Ok(r)
}

fn cumulative(args: &[Value], name: &str, f: fn(&[f64]) -> Vec<f64>) -> MlResult<Vec<Value>> {
    let m = arg_mat(args, 0, name)?;
    let dim = match args.get(1) {
        Some(Value::Num(d)) if d.numel() == 1 => Some(d.re[0] as usize),
        _ => None,
    };
    ret(Value::Num(map_dim(&m, dim, f)))
}

fn eig_fn(_: &mut Interp, args: Vec<Value>, nargout: usize) -> MlResult<Vec<Value>> {
    need(&args, 1, "eig")?;
    let m = arg_mat(&args, 0, "eig")?;
    if m.rows != m.cols {
        return Err(MlError::new("MATLAB:eig:inputMustBeSquare", "Matrix must be square."));
    }
    let symmetric = (0..m.rows).all(|i| (0..m.cols).all(|j| (m.get(i, j) - m.get(j, i)).abs() <= 1e-12 * (1.0 + m.get(i, j).abs())));
    if symmetric {
        let (vals, vecs) = fiduwave_dsp::linalg::symmetric_eigen(&to_mat(&m))?;
        // ascending order as MATLAB
        let mut idx: Vec<usize> = (0..vals.len()).collect();
        idx.sort_by(|a, b| vals[*a].total_cmp(&vals[*b]));
        let sorted: Vec<f64> = idx.iter().map(|k| vals[*k]).collect();
        if nargout >= 2 {
            let vm = from_mat(&vecs);
            let mut v = Matrix::zeros(m.rows, m.rows);
            let mut d = Matrix::zeros(m.rows, m.rows);
            for (newj, &oldj) in idx.iter().enumerate() {
                for i in 0..m.rows {
                    v.set(i, newj, vm.get(i, oldj));
                }
                d.set(newj, newj, sorted[newj]);
            }
            return Ok(vec![Value::Num(v), Value::Num(d)]);
        }
        return ret(Value::col(sorted));
    }
    let vals = fiduwave_dsp::matrix::eigenvalues(&to_mat(&m))?;
    let re: Vec<f64> = vals.iter().map(|c| c.re).collect();
    let im: Vec<f64> = vals.iter().map(|c| c.im).collect();
    if nargout >= 2 {
        return Err(MlError::msg("eig: eigenvectors of non-symmetric matrices are not supported; eigenvalues are."));
    }
    ret(Value::Num(Matrix::new_complex(re.len(), 1, re, im)))
}

fn svd_fn(_: &mut Interp, args: Vec<Value>, nargout: usize) -> MlResult<Vec<Value>> {
    need(&args, 1, "svd")?;
    let m = arg_mat(&args, 0, "svd")?;
    let s = fiduwave_dsp::matrix::svd(&to_mat(&m))?;
    if nargout >= 2 {
        let u = from_mat(&s.u);
        let v = from_mat(&s.v);
        let k = s.singular_values.len();
        let mut sm = Matrix::zeros(u.cols, v.cols);
        for i in 0..k.min(sm.rows).min(sm.cols) {
            sm.set(i, i, s.singular_values[i]);
        }
        return Ok(vec![Value::Num(u), Value::Num(sm), Value::Num(v)]);
    }
    ret(Value::col(s.singular_values.clone()))
}

fn qr_fn(_: &mut Interp, args: Vec<Value>, _nargout: usize) -> MlResult<Vec<Value>> {
    need(&args, 1, "qr")?;
    let m = arg_mat(&args, 0, "qr")?;
    let (q, r) = fiduwave_dsp::matrix::qr(&to_mat(&m));
    Ok(vec![Value::Num(from_mat(&q)), Value::Num(from_mat(&r))])
}

fn lu_fn(_: &mut Interp, args: Vec<Value>, nargout: usize) -> MlResult<Vec<Value>> {
    need(&args, 1, "lu")?;
    let m = arg_mat(&args, 0, "lu")?;
    let (l, u, perm, _) = fiduwave_dsp::matrix::lu(&to_mat(&m))?;
    let n = perm.len();
    let mut p = Matrix::zeros(n, n);
    for (i, &pi) in perm.iter().enumerate() {
        p.set(i, pi, 1.0);
    }
    if nargout >= 3 {
        return Ok(vec![Value::Num(from_mat(&l)), Value::Num(from_mat(&u)), Value::Num(p)]);
    }
    // two outputs: L is permuted so that A = L*U
    let pl = ops::matmul(&p.transpose(), &from_mat(&l))?;
    Ok(vec![Value::Num(pl), Value::Num(from_mat(&u))])
}

fn norm_fn(_: &mut Interp, args: Vec<Value>, _n: usize) -> MlResult<Vec<Value>> {
    need(&args, 1, "norm")?;
    let m = arg_mat(&args, 0, "norm")?;
    let kind = match args.get(1) {
        None => "2".to_string(),
        Some(Value::Str(s)) => s.to_ascii_lowercase(),
        Some(v) => {
            let p = v.to_f64()?;
            if p.is_infinite() { if p > 0.0 { "inf".into() } else { "-inf".into() } } else { format!("{p}") }
        }
    };
    if m.is_vector() || m.numel() == 0 {
        let v: Vec<f64> = (0..m.numel()).map(|k| (m.re[k] * m.re[k] + m.at_im(k) * m.at_im(k)).sqrt()).collect();
        let r = match kind.as_str() {
            "2" | "fro" => v.iter().map(|x| x * x).sum::<f64>().sqrt(),
            "1" => v.iter().sum(),
            "inf" => v.iter().cloned().fold(0.0, f64::max),
            "-inf" => v.iter().cloned().fold(f64::INFINITY, f64::min),
            p => {
                let p: f64 = p.parse().map_err(|_| MlError::msg("norm: unknown norm type"))?;
                v.iter().map(|x| x.powf(p)).sum::<f64>().powf(1.0 / p)
            }
        };
        return ret_num(r);
    }
    let r = fiduwave_dsp::matrix::norm(&to_mat(&m), &kind)?;
    ret_num(r)
}

fn diag_fn(_: &mut Interp, args: Vec<Value>, _n: usize) -> MlResult<Vec<Value>> {
    need(&args, 1, "diag")?;
    let m = arg_mat(&args, 0, "diag")?;
    let k = opt_f64(&args, 1, 0.0)? as i64;
    if m.is_vector() {
        let n = m.numel() + k.unsigned_abs() as usize;
        let mut out = Matrix::zeros(n, n);
        for (t, v) in m.re.iter().enumerate() {
            let (i, j) = if k >= 0 { (t, t + k as usize) } else { (t + (-k) as usize, t) };
            out.set(i, j, *v);
        }
        return ret(Value::Num(out));
    }
    let mut out = Vec::new();
    let (mut i, mut j) = if k >= 0 { (0usize, k as usize) } else { ((-k) as usize, 0usize) };
    while i < m.rows && j < m.cols {
        out.push(m.get(i, j));
        i += 1;
        j += 1;
    }
    ret(Value::col(out))
}

fn repmat_fn(_: &mut Interp, args: Vec<Value>, _n: usize) -> MlResult<Vec<Value>> {
    need(&args, 2, "repmat")?;
    let (r, c) = shape_args(&args[1..], "repmat")?;
    match &args[0] {
        Value::Cell(cell) => {
            let mut out = Cell { rows: cell.rows * r, cols: cell.cols * c, items: Vec::new() };
            out.items = vec![Value::empty(); out.rows * out.cols];
            for bj in 0..c {
                for bi in 0..r {
                    for j in 0..cell.cols {
                        for i in 0..cell.rows {
                            out.items[(bj * cell.cols + j) * out.rows + bi * cell.rows + i] = cell.get(i, j).clone();
                        }
                    }
                }
            }
            ret(Value::Cell(out))
        }
        v => {
            let text = v.is_text();
            let m = v.to_matrix()?;
            let mut out = Matrix::zeros(m.rows * r, m.cols * c);
            out.logical = m.logical;
            for bj in 0..c {
                for bi in 0..r {
                    for j in 0..m.cols {
                        for i in 0..m.rows {
                            out.set(bi * m.rows + i, bj * m.cols + j, m.get(i, j));
                        }
                    }
                }
            }
            if text { ret(Value::Str(Value::Num(out).to_text()?)) } else { ret(Value::Num(out)) }
        }
    }
}

fn circshift_fn(_: &mut Interp, args: Vec<Value>, _n: usize) -> MlResult<Vec<Value>> {
    need(&args, 2, "circshift")?;
    let m = arg_mat(&args, 0, "circshift")?;
    let shifts = arg_vec(&args, 1, "circshift")?;
    let dim = opt_usize(&args, 2, 0)?;
    let (sr, sc) = if dim == 2 {
        (0i64, shifts[0] as i64)
    } else if dim == 1 {
        (shifts[0] as i64, 0i64)
    } else if shifts.len() >= 2 {
        (shifts[0] as i64, shifts[1] as i64)
    } else if m.rows == 1 {
        (0, shifts[0] as i64)
    } else {
        (shifts[0] as i64, 0)
    };
    let mut out = Matrix::zeros(m.rows, m.cols);
    for j in 0..m.cols {
        for i in 0..m.rows {
            let ni = ((i as i64 + sr).rem_euclid(m.rows as i64)) as usize;
            let nj = ((j as i64 + sc).rem_euclid(m.cols as i64)) as usize;
            out.set(ni, nj, m.get(i, j));
        }
    }
    ret(Value::Num(out))
}

fn cat_dim(args: &[Value], dim: usize) -> MlResult<Vec<Value>> {
    if dim == 1 { ret(ops::vcat(args)?) } else { ret(ops::hcat(args)?) }
}

fn accumarray_fn(_: &mut Interp, args: Vec<Value>, _n: usize) -> MlResult<Vec<Value>> {
    need(&args, 2, "accumarray")?;
    let subs = arg_vec(&args, 0, "accumarray")?;
    let vals = arg_vec(&args, 1, "accumarray")?;
    let n = subs.iter().cloned().fold(0.0, f64::max) as usize;
    let mut out = vec![0.0; n];
    for (k, s) in subs.iter().enumerate() {
        let v = if vals.len() == 1 { vals[0] } else { vals[k] };
        out[(*s as usize).saturating_sub(1)] += v;
    }
    ret(Value::col(out))
}

fn histcounts_fn(_: &mut Interp, args: Vec<Value>, nargout: usize) -> MlResult<Vec<Value>> {
    need(&args, 1, "histcounts")?;
    let x = arg_vec(&args, 0, "histcounts")?;
    let finite: Vec<f64> = x.iter().copied().filter(|v| v.is_finite()).collect();
    let edges: Vec<f64> = match args.get(1) {
        Some(Value::Num(m)) if m.numel() > 1 => m.re.clone(),
        Some(Value::Num(m)) if m.numel() == 1 => {
            let (e, _) = fiduwave_dsp::distributions::histcounts(&finite, m.re[0] as usize, "count");
            e
        }
        _ => {
            let bins = fiduwave_dsp::distributions::bin_count(&finite, "auto");
            let (e, _) = fiduwave_dsp::distributions::histcounts(&finite, bins, "count");
            e
        }
    };
    let normalization = super::options(&args, 1)
        .into_iter()
        .find(|(k, _)| k == "normalization")
        .and_then(|(_, v)| v.as_str().map(|s| s.to_string()))
        .unwrap_or_else(|| "count".into());
    let nb = edges.len().saturating_sub(1);
    let mut counts = vec![0.0; nb];
    for v in &finite {
        if nb == 0 {
            break;
        }
        let k = edges.partition_point(|e| *e <= *v);
        let bin = if *v == edges[nb] {
            nb - 1
        } else if k == 0 || k > nb {
            continue;
        } else {
            k - 1
        };
        counts[bin] += 1.0;
    }
    let total: f64 = counts.iter().sum();
    let counts: Vec<f64> = match normalization.to_ascii_lowercase().as_str() {
        "probability" => counts.iter().map(|c| c / total.max(1.0)).collect(),
        "pdf" => counts.iter().enumerate().map(|(k, c)| c / (total.max(1.0) * (edges[k + 1] - edges[k]))).collect(),
        "cumcount" => counts
            .iter()
            .scan(0.0, |s, c| {
                *s += c;
                Some(*s)
            })
            .collect(),
        "cdf" => counts
            .iter()
            .scan(0.0, |s, c| {
                *s += c;
                Some(*s / total.max(1.0))
            })
            .collect(),
        _ => counts,
    };
    if nargout >= 2 { Ok(vec![Value::row(counts), Value::row(edges)]) } else { ret(Value::row(counts)) }
}

fn ismember_fn(_: &mut Interp, args: Vec<Value>, nargout: usize) -> MlResult<Vec<Value>> {
    need(&args, 2, "ismember")?;
    match (&args[0], &args[1]) {
        (Value::Str(s), Value::Cell(c)) => {
            let pos = c.items.iter().position(|v| v.as_str() == Some(s.as_str()));
            let mut r = vec![Value::logical(pos.is_some())];
            if nargout >= 2 {
                r.push(Value::scalar(pos.map(|p| p as f64 + 1.0).unwrap_or(0.0)));
            }
            Ok(r)
        }
        (Value::Cell(a), Value::Cell(c)) => {
            let found: Vec<bool> = a.items.iter().map(|x| c.items.iter().any(|v| v.as_str() == x.as_str())).collect();
            let idx: Vec<f64> =
                a.items.iter().map(|x| c.items.iter().position(|v| v.as_str() == x.as_str()).map(|p| p as f64 + 1.0).unwrap_or(0.0)).collect();
            let mut r = vec![Value::Num(Matrix::logical_from(a.rows, a.cols, found))];
            if nargout >= 2 {
                r.push(Value::Num(Matrix::new(a.rows, a.cols, idx)));
            }
            Ok(r)
        }
        (a, b) => {
            let am = a.to_matrix()?;
            let set = b.to_matrix()?;
            let found: Vec<bool> = am.re.iter().map(|x| set.re.contains(x)).collect();
            let idx: Vec<f64> = am.re.iter().map(|x| set.re.iter().position(|y| y == x).map(|p| p as f64 + 1.0).unwrap_or(0.0)).collect();
            let mut r = vec![Value::Num(Matrix::logical_from(am.rows, am.cols, found))];
            if nargout >= 2 {
                r.push(Value::Num(Matrix::new(am.rows, am.cols, idx)));
            }
            Ok(r)
        }
    }
}

fn round_fn(_: &mut Interp, args: Vec<Value>, _n: usize) -> MlResult<Vec<Value>> {
    let m = arg_mat(&args, 0, "round")?;
    let digits = opt_f64(&args, 1, 0.0)?;
    let scale = 10f64.powi(digits as i32);
    ret(Value::Num(m.map(move |x| {
        let y = x * scale;
        // MATLAB rounds half away from zero
        let r = if y.fract().abs() == 0.5 { y.trunc() + y.signum() } else { y.round() };
        r / scale
    })))
}

fn rand_like(interp: &mut Interp, args: &[Value], name: &str, normal: bool) -> MlResult<Vec<Value>> {
    let (r, c) = shape_args(args, name)?;
    let mut v = Vec::with_capacity(r * c);
    for _ in 0..r * c {
        v.push(if normal { interp.rng.normal() } else { interp.rng.uniform() });
    }
    ret(Value::Num(Matrix::new(r, c, v)))
}

fn randi_fn(interp: &mut Interp, args: Vec<Value>, _n: usize) -> MlResult<Vec<Value>> {
    need(&args, 1, "randi")?;
    let range = arg_vec(&args, 0, "randi")?;
    let (lo, hi) = if range.len() >= 2 { (range[0], range[1]) } else { (1.0, range[0]) };
    let (r, c) = shape_args(&args[1..], "randi")?;
    let span = (hi - lo + 1.0).max(1.0);
    let v: Vec<f64> = (0..r * c).map(|_| lo + (interp.rng.uniform() * span).floor().min(span - 1.0)).collect();
    ret(Value::Num(Matrix::new(r, c, v)))
}

fn randperm_fn(interp: &mut Interp, args: Vec<Value>, _n: usize) -> MlResult<Vec<Value>> {
    let n = arg_usize(&args, 0, "randperm")?;
    let k = opt_usize(&args, 1, n)?;
    let mut v: Vec<f64> = (1..=n).map(|x| x as f64).collect();
    for i in (1..n).rev() {
        let j = (interp.rng.uniform() * (i + 1) as f64) as usize;
        v.swap(i, j.min(i));
    }
    v.truncate(k);
    ret(Value::row(v))
}

fn int_type(args: &[Value], bits: u32, signed: bool) -> MlResult<Vec<Value>> {
    let m = arg_mat(args, 0, "int")?;
    let class = crate::value::IntClass { bits: if bits == 63 { 64 } else { bits as u8 }, signed };
    ret(Value::Num(m.into_int_class(class)))
}

fn peaks_fn(_: &mut Interp, args: Vec<Value>, nargout: usize) -> MlResult<Vec<Value>> {
    let n = opt_usize(&args, 0, 49)?.max(2);
    let xs: Vec<f64> = (0..n).map(|k| -3.0 + 6.0 * k as f64 / (n - 1) as f64).collect();
    let mut xx = Matrix::zeros(n, n);
    let mut yy = Matrix::zeros(n, n);
    let mut zz = Matrix::zeros(n, n);
    for (i, y) in xs.iter().enumerate() {
        for (j, x) in xs.iter().enumerate() {
            let z = 3.0 * (1.0 - x).powi(2) * (-(x * x) - (y + 1.0).powi(2)).exp()
                - 10.0 * (x / 5.0 - x.powi(3) - y.powi(5)) * (-(x * x) - y * y).exp()
                - (1.0 / 3.0) * (-((x + 1.0).powi(2)) - y * y).exp();
            xx.set(i, j, *x);
            yy.set(i, j, *y);
            zz.set(i, j, z);
        }
    }
    if nargout >= 3 {
        return Ok(vec![Value::Num(xx), Value::Num(yy), Value::Num(zz)]);
    }
    ret(Value::Num(zz))
}

fn meshgrid_fn(_: &mut Interp, args: Vec<Value>, _n: usize) -> MlResult<Vec<Value>> {
    need(&args, 1, "meshgrid")?;
    let x = arg_vec(&args, 0, "meshgrid")?;
    let y = if args.len() > 1 { arg_vec(&args, 1, "meshgrid")? } else { x.clone() };
    let mut xx = Matrix::zeros(y.len(), x.len());
    let mut yy = Matrix::zeros(y.len(), x.len());
    for (i, yv) in y.iter().enumerate() {
        for (j, xv) in x.iter().enumerate() {
            xx.set(i, j, *xv);
            yy.set(i, j, *yv);
        }
    }
    Ok(vec![Value::Num(xx), Value::Num(yy)])
}

fn ndgrid_fn(_: &mut Interp, args: Vec<Value>, _n: usize) -> MlResult<Vec<Value>> {
    need(&args, 1, "ndgrid")?;
    let x = arg_vec(&args, 0, "ndgrid")?;
    let y = if args.len() > 1 { arg_vec(&args, 1, "ndgrid")? } else { x.clone() };
    let mut xx = Matrix::zeros(x.len(), y.len());
    let mut yy = Matrix::zeros(x.len(), y.len());
    for (i, xv) in x.iter().enumerate() {
        for (j, yv) in y.iter().enumerate() {
            xx.set(i, j, *xv);
            yy.set(i, j, *yv);
        }
    }
    Ok(vec![Value::Num(xx), Value::Num(yy)])
}

fn size_fn(_: &mut Interp, args: Vec<Value>, nargout: usize) -> MlResult<Vec<Value>> {
    need(&args, 1, "size")?;
    let (r, c) = args[0].size();
    if let Some(d) = args.get(1) {
        let d = d.to_usize()?;
        return ret_num(match d {
            1 => r as f64,
            2 => c as f64,
            _ => 1.0,
        });
    }
    if nargout >= 2 {
        let mut out = vec![Value::scalar(r as f64), Value::scalar(c as f64)];
        for _ in 2..nargout {
            out.push(Value::scalar(1.0));
        }
        return Ok(out);
    }
    ret(Value::row(vec![r as f64, c as f64]))
}

fn linspace_fn(_: &mut Interp, args: Vec<Value>, _n: usize) -> MlResult<Vec<Value>> {
    need(&args, 2, "linspace")?;
    let a = arg_f64(&args, 0, "linspace")?;
    let b = arg_f64(&args, 1, "linspace")?;
    let n = opt_usize(&args, 2, 100)?;
    let v: Vec<f64> = if n <= 1 { vec![b] } else { (0..n).map(|k| a + (b - a) * k as f64 / (n - 1) as f64).collect() };
    ret(Value::row(v))
}

fn cross_fn(_: &mut Interp, args: Vec<Value>, _n: usize) -> MlResult<Vec<Value>> {
    let a = arg_vec(&args, 0, "cross")?;
    let b = arg_vec(&args, 1, "cross")?;
    if a.len() != 3 || b.len() != 3 {
        return Err(MlError::new("MATLAB:cross:InputSizeMismatch", "cross needs two vectors with three elements."));
    }
    let c = vec![a[1] * b[2] - a[2] * b[1], a[2] * b[0] - a[0] * b[2], a[0] * b[1] - a[1] * b[0]];
    ret(args[0].same_orientation(c))
}

fn cumtrapz_or_trapz(args: &[Value], cumulative: bool) -> MlResult<Vec<Value>> {
    need(args, 1, "trapz")?;
    let (x, y) = if args.len() >= 2 { (Some(arg_vec(args, 0, "trapz")?), arg_mat(args, 1, "trapz")?) } else { (None, arg_mat(args, 0, "trapz")?) };
    let f = |v: &[f64]| -> Vec<f64> {
        let mut acc = vec![0.0; v.len()];
        for k in 1..v.len() {
            let dx = match &x {
                Some(xs) if xs.len() == v.len() => xs[k] - xs[k - 1],
                Some(xs) if xs.len() == 1 => xs[0],
                _ => 1.0,
            };
            acc[k] = acc[k - 1] + 0.5 * (v[k] + v[k - 1]) * dx;
        }
        acc
    };
    if cumulative { ret(Value::Num(map_dim(&y, None, f))) } else { ret(Value::Num(super::reduce(&y, None, |v| f(v).last().copied().unwrap_or(0.0)))) }
}

/// The magic squares of MATLAB, by the size of the side: odd, a multiple of four, or twice an odd
/// number (then four odd squares with some rows exchanged).
fn magic_square(n: usize) -> Matrix {
    let mut m = Matrix::zeros(n, n);
    if n % 2 == 1 {
        for i in 0..n {
            for j in 0..n {
                let a = (i + j + 2 + n + n - (n + 3) / 2) % n;
                let b = (i + 1 + 2 * (j + 1) + n - 2) % n;
                m.set(i, j, (n * a + b + 1) as f64);
            }
        }
    } else if n % 4 == 0 {
        for i in 0..n {
            for j in 0..n {
                let v = i * n + j + 1;
                let turned = ((i + 1) % 4) / 2 == ((j + 1) % 4) / 2;
                m.set(i, j, if turned { n * n + 1 - v } else { v } as f64);
            }
        }
    } else {
        let p = n / 2;
        let quarter = magic_square(p);
        let step = (p * p) as f64;
        for i in 0..p {
            for j in 0..p {
                let v = quarter.get(i, j);
                m.set(i, j, v);
                m.set(i, j + p, v + 2.0 * step);
                m.set(i + p, j, v + 3.0 * step);
                m.set(i + p, j + p, v + step);
            }
        }
        if n > 2 {
            let k = (n - 2) / 4;
            let mut swap = |i: usize, j: usize| {
                let (top, below) = (m.get(i, j), m.get(i + p, j));
                m.set(i, j, below);
                m.set(i + p, j, top);
            };
            for i in 0..p {
                (0..k).chain(n + 1 - k..n).for_each(|j| swap(i, j));
            }
            // the middle row moves its exchange one column to the right
            swap(k, 0);
            swap(k, k);
        }
    }
    m
}

pub fn register(t: &mut Vec<Builtin>) {
    // ---- constants
    reg!(t, "pi", "pi", "The ratio of a circle's circumference to its diameter, 3.1416.", "constants", |_, _, _| ret_num(std::f64::consts::PI));
    reg!(t, "Inf", "Inf", "Positive infinity.", "constants", |_, _, _| ret_num(f64::INFINITY));
    reg!(t, "inf", "inf", "Positive infinity.", "constants", |_, _, _| ret_num(f64::INFINITY));
    reg!(t, "NaN", "NaN", "Not a number.", "constants", |_, args, _| {
        let (r, c) = shape_args(&args, "NaN")?;
        ret(Value::Num(Matrix::filled(r, c, f64::NAN)))
    });
    reg!(t, "nan", "nan", "Not a number.", "constants", |_, args, _| {
        let (r, c) = shape_args(&args, "nan")?;
        ret(Value::Num(Matrix::filled(r, c, f64::NAN)))
    });
    reg!(t, "eps", "eps or eps(x)", "Floating-point relative accuracy (2.2204e-16), or the spacing at x.", "constants", |_, args, _| if args
        .is_empty()
    {
        ret_num(f64::EPSILON)
    } else {
        let x = arg_f64(&args, 0, "eps")?.abs();
        ret_num(if x == 0.0 { 4.9407e-324 } else { 2f64.powi(x.log2().floor() as i32 - 52) })
    });
    reg!(t, "i", "i", "The imaginary unit.", "constants", |_, _, _| ret(Value::Num(Matrix::complex_scalar(0.0, 1.0))));
    reg!(t, "j", "j", "The imaginary unit.", "constants", |_, _, _| ret(Value::Num(Matrix::complex_scalar(0.0, 1.0))));
    reg!(t, "true", "true or true(m, n)", "Logical one.", "constants", |_, args, _| {
        let (r, c) = shape_args(&args, "true")?;
        ret(Value::Num(Matrix::logical_from(r, c, vec![true; r * c])))
    });
    reg!(t, "false", "false or false(m, n)", "Logical zero.", "constants", |_, args, _| {
        let (r, c) = shape_args(&args, "false")?;
        ret(Value::Num(Matrix::logical_from(r, c, vec![false; r * c])))
    });
    reg!(t, "realmax", "realmax", "Largest finite double.", "constants", |_, _, _| ret_num(f64::MAX));
    reg!(t, "realmin", "realmin", "Smallest positive normalised double.", "constants", |_, _, _| ret_num(f64::MIN_POSITIVE));
    reg!(t, "flintmax", "flintmax", "Largest consecutive integer in double precision (2^53).", "constants", |_, _, _| ret_num(9007199254740992.0));
    reg!(
        t,
        "intmax",
        "intmax('int32')",
        "Largest value of an integer type (int32 by default), returned in that class.",
        "constants",
        |_, args, _| {
            let name = super::opt_str(&args, 0).unwrap_or_else(|| "int32".into());
            let class =
                crate::value::IntClass::parse(&name).ok_or_else(|| MlError::new("MATLAB:intmax", format!("Unknown integer class '{name}'.")))?;
            ret(Value::Num(Matrix::scalar(class.max()).into_int_class(class)))
        }
    );
    reg!(
        t,
        "intmin",
        "intmin('int32')",
        "Smallest value of an integer type (int32 by default), returned in that class.",
        "constants",
        |_, args, _| {
            let name = super::opt_str(&args, 0).unwrap_or_else(|| "int32".into());
            let class =
                crate::value::IntClass::parse(&name).ok_or_else(|| MlError::new("MATLAB:intmin", format!("Unknown integer class '{name}'.")))?;
            ret(Value::Num(Matrix::scalar(class.min()).into_int_class(class)))
        }
    );

    // ---- construction
    reg!(t, "zeros", "zeros(n), zeros(m, n)", "An array of zeros.", "arrays", |_, args, _| {
        let (r, c) = shape_args(&args, "zeros")?;
        ret(Value::Num(Matrix::zeros(r, c)))
    });
    reg!(t, "ones", "ones(n), ones(m, n)", "An array of ones.", "arrays", |_, args, _| {
        let (r, c) = shape_args(&args, "ones")?;
        ret(Value::Num(Matrix::filled(r, c, 1.0)))
    });
    reg!(t, "eye", "eye(n), eye(m, n)", "The identity matrix.", "arrays", |_, args, _| {
        let (r, c) = shape_args(&args, "eye")?;
        let mut m = Matrix::zeros(r, c);
        for k in 0..r.min(c) {
            m.set(k, k, 1.0);
        }
        ret(Value::Num(m))
    });
    reg!(t, "rand", "rand(n), rand(m, n)", "Uniform random numbers in (0, 1).", "arrays", |interp, args, _| rand_like(interp, &args, "rand", false));
    reg!(t, "randn", "randn(n), randn(m, n)", "Standard normal random numbers.", "arrays", |interp, args, _| rand_like(interp, &args, "randn", true));
    reg!(t, "randi", "randi(imax, n), randi([lo hi], m, n)", "Uniform random integers.", "arrays", randi_fn);
    reg!(t, "randperm", "randperm(n), randperm(n, k)", "A random permutation of 1..n.", "arrays", randperm_fn);
    reg!(t, "rng", "rng(seed), rng('default')", "Seed the random number generator.", "arrays", |interp, args, _| {
        let seed = match args.first() {
            Some(Value::Str(_)) | None => 42,
            Some(v) => v.to_f64()? as u64,
        };
        interp.rng = crate::interp::Rng::new(seed);
        Ok(Vec::new())
    });
    reg!(t, "linspace", "linspace(a, b, n)", "n points evenly spaced from a to b (100 by default).", "arrays", linspace_fn);
    reg!(t, "logspace", "logspace(a, b, n)", "n points logarithmically spaced from 10^a to 10^b.", "arrays", |_, args, _| {
        let a = arg_f64(&args, 0, "logspace")?;
        let b = arg_f64(&args, 1, "logspace")?;
        let n = opt_usize(&args, 2, 50)?;
        ret(Value::row((0..n).map(|k| 10f64.powf(if n <= 1 { b } else { a + (b - a) * k as f64 / (n - 1) as f64 })).collect()))
    });
    reg!(t, "colon", "colon(a, b), colon(a, s, b)", "The range a:b or a:s:b.", "arrays", |_, args, _| {
        need(&args, 2, "colon")?;
        let a = arg_f64(&args, 0, "colon")?;
        if args.len() >= 3 {
            let s = arg_f64(&args, 1, "colon")?;
            let b = arg_f64(&args, 2, "colon")?;
            ret(Value::Num(ops::range(a, s, b)))
        } else {
            let b = arg_f64(&args, 1, "colon")?;
            ret(Value::Num(ops::range(a, 1.0, b)))
        }
    });
    reg!(t, "repmat", "repmat(A, m, n)", "Tile an array.", "arrays", repmat_fn);
    reg!(t, "reshape", "reshape(A, m, n), reshape(A, [], n)", "Change the shape of an array, keeping column-major order.", "arrays", |_, args, _| {
        need(&args, 2, "reshape")?;
        let m = arg_mat(&args, 0, "reshape")?;
        let dims: Vec<Option<usize>> = if args.len() == 2 {
            arg_vec(&args, 1, "reshape")?.iter().map(|v| Some(*v as usize)).collect()
        } else {
            args[1..]
                .iter()
                .map(|a| match a {
                    Value::Num(x) if x.numel() == 0 => None,
                    v => v.to_f64().ok().map(|x| x as usize),
                })
                .collect()
        };
        let n = m.numel();
        let known: usize = dims.iter().flatten().product();
        let dims: Vec<usize> = dims.iter().map(|d| d.unwrap_or(if known == 0 { 0 } else { n / known })).collect();
        let r = dims.first().copied().unwrap_or(n);
        let c = dims.get(1).copied().unwrap_or(1);
        let mut out = m.reshape(r, c)?;
        out.logical = m.logical;
        if args[0].is_text() { ret(Value::Str(Value::Num(out).to_text()?)) } else { ret(Value::Num(out)) }
    });
    reg!(t, "cat", "cat(dim, A, B, ...)", "Concatenate along a dimension.", "arrays", |_, args, _| {
        need(&args, 2, "cat")?;
        let dim = arg_usize(&args, 0, "cat")?;
        cat_dim(&args[1..], dim)
    });
    reg!(t, "horzcat", "horzcat(A, B, ...)", "Concatenate side by side, like [A, B].", "arrays", |_, args, _| ret(ops::hcat(&args)?));
    reg!(t, "vertcat", "vertcat(A, B, ...)", "Concatenate vertically, like [A; B].", "arrays", |_, args, _| ret(ops::vcat(&args)?));
    reg!(t, "meshgrid", "[X, Y] = meshgrid(x, y)", "2-D grid coordinates from vectors.", "arrays", meshgrid_fn);
    reg!(t, "ndgrid", "[X, Y] = ndgrid(x, y)", "Grid coordinates in matrix (row, column) order.", "arrays", ndgrid_fn);
    reg!(
        t,
        "peaks",
        "Z = peaks(n), [X, Y, Z] = peaks(n)",
        "MATLAB's sample surface of Gaussian peaks on a grid over [-3, 3] (49 points by default).",
        "arrays",
        peaks_fn
    );
    reg!(t, "diag", "diag(v), diag(A), diag(A, k)", "A diagonal matrix from a vector, or the diagonal of a matrix.", "arrays", diag_fn);
    reg!(t, "triu", "triu(A), triu(A, k)", "Upper triangular part.", "arrays", |_, args, _| {
        let m = arg_mat(&args, 0, "triu")?;
        let k = opt_f64(&args, 1, 0.0)? as i64;
        let mut o = m.clone();
        for j in 0..m.cols {
            for i in 0..m.rows {
                if (j as i64) - (i as i64) < k {
                    o.set(i, j, 0.0);
                }
            }
        }
        ret(Value::Num(o))
    });
    reg!(t, "tril", "tril(A), tril(A, k)", "Lower triangular part.", "arrays", |_, args, _| {
        let m = arg_mat(&args, 0, "tril")?;
        let k = opt_f64(&args, 1, 0.0)? as i64;
        let mut o = m.clone();
        for j in 0..m.cols {
            for i in 0..m.rows {
                if (j as i64) - (i as i64) > k {
                    o.set(i, j, 0.0);
                }
            }
        }
        ret(Value::Num(o))
    });
    reg!(t, "fliplr", "fliplr(A)", "Flip left to right.", "arrays", |_, args, _| {
        let v = &args[0];
        let text = v.is_text();
        let m = v.to_matrix()?;
        let mut o = m.clone();
        for j in 0..m.cols {
            for i in 0..m.rows {
                o.set(i, j, m.get(i, m.cols - 1 - j));
            }
        }
        if text { ret(Value::Str(Value::Num(o).to_text()?)) } else { ret(Value::Num(o)) }
    });
    reg!(t, "flipud", "flipud(A)", "Flip upside down.", "arrays", |_, args, _| {
        let m = arg_mat(&args, 0, "flipud")?;
        let mut o = m.clone();
        for j in 0..m.cols {
            for i in 0..m.rows {
                o.set(i, j, m.get(m.rows - 1 - i, j));
            }
        }
        ret(Value::Num(o))
    });
    reg!(t, "flip", "flip(A), flip(A, dim)", "Flip along the first non-singleton dimension or along dim.", "arrays", |_, args, _| {
        let m = arg_mat(&args, 0, "flip")?;
        let dim = opt_usize(&args, 1, if m.rows == 1 { 2 } else { 1 })?;
        let mut o = m.clone();
        for j in 0..m.cols {
            for i in 0..m.rows {
                let v = if dim == 1 { m.get(m.rows - 1 - i, j) } else { m.get(i, m.cols - 1 - j) };
                o.set(i, j, v);
            }
        }
        if args[0].is_text() { ret(Value::Str(Value::Num(o).to_text()?)) } else { ret(Value::Num(o)) }
    });
    reg!(t, "rot90", "rot90(A), rot90(A, k)", "Rotate a matrix by 90 degrees counterclockwise k times.", "arrays", |_, args, _| {
        let m = arg_mat(&args, 0, "rot90")?;
        let k = (opt_f64(&args, 1, 1.0)? as i64).rem_euclid(4);
        let mut cur = m;
        for _ in 0..k {
            let mut o = Matrix::zeros(cur.cols, cur.rows);
            for i in 0..cur.rows {
                for j in 0..cur.cols {
                    o.set(cur.cols - 1 - j, i, cur.get(i, j));
                }
            }
            cur = o;
        }
        ret(Value::Num(cur))
    });
    reg!(t, "circshift", "circshift(A, k), circshift(A, [r c])", "Shift elements circularly.", "arrays", circshift_fn);
    reg!(t, "kron", "kron(A, B)", "Kronecker product.", "arrays", |_, args, _| {
        let a = arg_mat(&args, 0, "kron")?;
        let b = arg_mat(&args, 1, "kron")?;
        ret(Value::Num(from_mat(&fiduwave_dsp::matrix::kron(&to_mat(&a), &to_mat(&b)))))
    });
    reg!(t, "magic", "magic(n)", "A magic square: the numbers 1 to n^2 with equal sums of rows, columns and diagonals.", "arrays", |_, args, _| ret(
        Value::Num(magic_square(arg_usize(&args, 0, "magic")?))
    ));
    reg!(t, "accumarray", "accumarray(subs, vals)", "Sum values into bins given by subscripts.", "arrays", accumarray_fn);
    reg!(t, "blkdiag", "blkdiag(A, B, ...)", "Block diagonal matrix.", "arrays", |_, args, _| {
        let mats: Vec<Matrix> = args.iter().map(|a| a.to_matrix()).collect::<MlResult<Vec<_>>>()?;
        let r: usize = mats.iter().map(|m| m.rows).sum();
        let c: usize = mats.iter().map(|m| m.cols).sum();
        let mut o = Matrix::zeros(r, c);
        let (mut r0, mut c0) = (0, 0);
        for m in &mats {
            for i in 0..m.rows {
                for j in 0..m.cols {
                    o.set(r0 + i, c0 + j, m.get(i, j));
                }
            }
            r0 += m.rows;
            c0 += m.cols;
        }
        ret(Value::Num(o))
    });

    // ---- shape and type
    reg!(t, "size", "size(A), [m, n] = size(A), size(A, dim)", "Array dimensions.", "arrays", size_fn);
    reg!(t, "length", "length(A)", "The largest dimension (0 for empty).", "arrays", |_, args, _| {
        need(&args, 1, "length")?;
        let (r, c) = args[0].size();
        ret_num(if r * c == 0 { 0.0 } else { r.max(c) as f64 })
    });
    reg!(t, "numel", "numel(A)", "Number of elements.", "arrays", |_, args, _| {
        need(&args, 1, "numel")?;
        ret_num(args[0].numel() as f64)
    });
    reg!(t, "ndims", "ndims(A)", "Number of dimensions (always 2 here).", "arrays", |_, _, _| ret_num(2.0));
    reg!(t, "isempty", "isempty(A)", "True when A has no elements.", "arrays", |_, args, _| {
        need(&args, 1, "isempty")?;
        ret(Value::logical(args[0].is_empty()))
    });
    reg!(t, "isscalar", "isscalar(A)", "True for a 1-by-1 value.", "arrays", |_, args, _| {
        need(&args, 1, "isscalar")?;
        ret(Value::logical(args[0].numel() == 1))
    });
    reg!(t, "isvector", "isvector(A)", "True for a 1-by-n or n-by-1 array with n >= 1.", "arrays", |_, args, _| {
        need(&args, 1, "isvector")?;
        let (r, c) = args[0].size();
        ret(Value::logical((r == 1 || c == 1) && r * c >= 1))
    });
    reg!(t, "isrow", "isrow(A)", "True for a 1-by-n array.", "arrays", |_, args, _| {
        need(&args, 1, "isrow")?;
        ret(Value::logical(args[0].size().0 == 1))
    });
    reg!(t, "iscolumn", "iscolumn(A)", "True for an n-by-1 array.", "arrays", |_, args, _| {
        need(&args, 1, "iscolumn")?;
        ret(Value::logical(args[0].size().1 == 1))
    });
    reg!(t, "ismatrix", "ismatrix(A)", "True for a 2-D array.", "arrays", |_, args, _| {
        need(&args, 1, "ismatrix")?;
        ret(Value::logical(true))
    });
    reg!(t, "issquare", "issquare(A)", "True when rows equal columns.", "arrays", |_, args, _| {
        need(&args, 1, "issquare")?;
        let (r, c) = args[0].size();
        ret(Value::logical(r == c))
    });
    reg!(t, "isnumeric", "isnumeric(x)", "True for numeric (double) values.", "types", |_, args, _| {
        need(&args, 1, "isnumeric")?;
        ret(Value::logical(matches!(&args[0], Value::Num(m) if !m.logical)))
    });
    reg!(t, "isfloat", "isfloat(x)", "True for floating-point values.", "types", |_, args, _| {
        need(&args, 1, "isfloat")?;
        ret(Value::logical(matches!(&args[0], Value::Num(m) if !m.logical && m.int_class.is_none())))
    });
    reg!(t, "isinteger", "isinteger(x)", "True for integer classes (int8 to uint64).", "types", |_, args, _| {
        need(&args, 1, "isinteger")?;
        ret(Value::logical(matches!(&args[0], Value::Num(m) if m.int_class.is_some())))
    });
    reg!(t, "ischar", "ischar(x)", "True for character arrays.", "types", |_, args, _| {
        need(&args, 1, "ischar")?;
        ret(Value::logical(args[0].is_text()))
    });
    reg!(t, "isstring", "isstring(x)", "True for string values (text).", "types", |_, args, _| {
        need(&args, 1, "isstring")?;
        ret(Value::logical(args[0].is_text()))
    });
    reg!(t, "islogical", "islogical(x)", "True for logical arrays.", "types", |_, args, _| {
        need(&args, 1, "islogical")?;
        ret(Value::logical(is_logical_value(&args[0])))
    });
    reg!(t, "iscell", "iscell(x)", "True for cell arrays.", "types", |_, args, _| {
        need(&args, 1, "iscell")?;
        ret(Value::logical(matches!(args[0], Value::Cell(_))))
    });
    reg!(t, "isstruct", "isstruct(x)", "True for structs.", "types", |_, args, _| {
        need(&args, 1, "isstruct")?;
        ret(Value::logical(matches!(args[0], Value::Struct(_))))
    });
    reg!(t, "isreal", "isreal(x)", "True when x has no imaginary part.", "types", |_, args, _| {
        need(&args, 1, "isreal")?;
        ret(Value::logical(!matches!(&args[0], Value::Num(m) if m.is_complex())))
    });
    reg!(
        t,
        "isa",
        "isa(x, 'double')",
        "True when x is of the class (double, char, logical, cell, struct, function_handle, numeric, float).",
        "types",
        |_, args, _| {
            need(&args, 2, "isa")?;
            let c = arg_str(&args, 1, "isa")?;
            let cls = args[0].class_name();
            let is_int = matches!(&args[0], Value::Num(m) if m.int_class.is_some());
            ret(Value::logical(
                cls == c || (c == "numeric" && (cls == "double" || is_int)) || (c == "float" && cls == "double") || (c == "integer" && is_int),
            ))
        }
    );
    reg!(t, "class", "class(x)", "The class name of a value.", "types", |_, args, _| {
        need(&args, 1, "class")?;
        ret(Value::str(args[0].class_name()))
    });
    reg!(t, "double", "double(x)", "Convert to double (characters become codes).", "types", |_, args, _| {
        need(&args, 1, "double")?;
        ret(Value::Num(args[0].to_matrix()?.as_double()))
    });
    reg!(t, "single", "single(x)", "Convert to single precision (stored as double here).", "types", |_, args, _| {
        need(&args, 1, "single")?;
        ret(Value::Num(args[0].to_matrix()?.as_double().map(|x| x as f32 as f64)))
    });
    reg!(t, "logical", "logical(x)", "Convert to logical (non-zero is true).", "types", |_, args, _| {
        let m = arg_mat(&args, 0, "logical")?;
        if m.re.iter().any(|v| v.is_nan()) {
            return Err(MlError::new("MATLAB:nologicalnan", "NaN's cannot be converted to logicals."));
        }
        ret(Value::Num(Matrix::logical_from(m.rows, m.cols, m.re.iter().map(|v| *v != 0.0).collect())))
    });
    reg!(t, "int8", "int8(x)", "Round and saturate to the int8 range.", "types", |_, args, _| int_type(&args, 8, true));
    reg!(t, "uint8", "uint8(x)", "Round and saturate to the uint8 range.", "types", |_, args, _| int_type(&args, 8, false));
    reg!(t, "int16", "int16(x)", "Round and saturate to the int16 range.", "types", |_, args, _| int_type(&args, 16, true));
    reg!(t, "uint16", "uint16(x)", "Round and saturate to the uint16 range.", "types", |_, args, _| int_type(&args, 16, false));
    reg!(t, "int32", "int32(x)", "Round and saturate to the int32 range.", "types", |_, args, _| int_type(&args, 32, true));
    reg!(t, "uint32", "uint32(x)", "Round and saturate to the uint32 range.", "types", |_, args, _| int_type(&args, 32, false));
    reg!(t, "int64", "int64(x)", "Round to an integer (int64 range).", "types", |_, args, _| int_type(&args, 63, true));
    reg!(t, "uint64", "uint64(x)", "Round to a non-negative integer.", "types", |_, args, _| int_type(&args, 63, false));
    reg!(t, "isnan", "isnan(x)", "True where x is NaN.", "types", |_, args, _| {
        let m = arg_mat(&args, 0, "isnan")?;
        ret(Value::Num(Matrix::logical_from(m.rows, m.cols, m.re.iter().map(|v| v.is_nan()).collect())))
    });
    reg!(t, "isinf", "isinf(x)", "True where x is infinite.", "types", |_, args, _| {
        let m = arg_mat(&args, 0, "isinf")?;
        ret(Value::Num(Matrix::logical_from(m.rows, m.cols, m.re.iter().map(|v| v.is_infinite()).collect())))
    });
    reg!(t, "isfinite", "isfinite(x)", "True where x is finite.", "types", |_, args, _| {
        let m = arg_mat(&args, 0, "isfinite")?;
        ret(Value::Num(Matrix::logical_from(m.rows, m.cols, m.re.iter().map(|v| v.is_finite()).collect())))
    });
    reg!(t, "isequal", "isequal(a, b, ...)", "True when all inputs have the same size and values (NaN is never equal).", "types", |_, args, _| {
        need(&args, 2, "isequal")?;
        ret(Value::logical(args.windows(2).all(|w| values_equal(&w[0], &w[1], false))))
    });
    reg!(t, "isequaln", "isequaln(a, b)", "Like isequal, treating NaN as equal to NaN.", "types", |_, args, _| {
        need(&args, 2, "isequaln")?;
        ret(Value::logical(args.windows(2).all(|w| values_equal(&w[0], &w[1], true))))
    });
    reg!(
        t,
        "validateattributes",
        "validateattributes(x, classes, attributes)",
        "Accepted for compatibility; no checks are performed.",
        "types",
        |_, _, _| Ok(Vec::new())
    );

    // ---- elementwise mathematics
    reg!(t, "abs", "abs(x)", "Absolute value (magnitude for complex numbers).", "math", |_, args, _| {
        let m = arg_mat(&args, 0, "abs")?;
        if m.is_complex() {
            ret(Value::Num(Matrix::new(m.rows, m.cols, (0..m.numel()).map(|k| (m.re[k] * m.re[k] + m.at_im(k) * m.at_im(k)).sqrt()).collect())))
        } else {
            ret(Value::Num(m.map(f64::abs)))
        }
    });
    reg!(t, "sign", "sign(x)", "Sign: -1, 0 or 1.", "math", |_, args, _| elementwise_real(&args, "sign", |x| if x > 0.0 {
        1.0
    } else if x < 0.0 {
        -1.0
    } else {
        0.0
    }));
    reg!(t, "sqrt", "sqrt(x)", "Square root (complex for negative numbers).", "math", |_, args, _| {
        let m = arg_mat(&args, 0, "sqrt")?;
        if m.is_complex() || m.re.iter().any(|v| *v < 0.0) { ret(Value::Num(m.map_complex(csqrt))) } else { ret(Value::Num(m.map(f64::sqrt))) }
    });
    reg!(t, "exp", "exp(x)", "Exponential.", "math", |_, args, _| {
        let m = arg_mat(&args, 0, "exp")?;
        if m.is_complex() { ret(Value::Num(m.map_complex(cexp))) } else { ret(Value::Num(m.map(f64::exp))) }
    });
    reg!(t, "log", "log(x)", "Natural logarithm (complex for negative numbers).", "math", |_, args, _| {
        let m = arg_mat(&args, 0, "log")?;
        if m.is_complex() || m.re.iter().any(|v| *v < 0.0) { ret(Value::Num(m.map_complex(clog))) } else { ret(Value::Num(m.map(f64::ln))) }
    });
    reg!(t, "log2", "log2(x)", "Base-2 logarithm.", "math", |_, args, _| elementwise_real(&args, "log2", f64::log2));
    reg!(t, "log10", "log10(x)", "Base-10 logarithm.", "math", |_, args, _| elementwise_real(&args, "log10", f64::log10));
    reg!(t, "log1p", "log1p(x)", "log(1 + x), accurate for small x.", "math", |_, args, _| elementwise_real(&args, "log1p", f64::ln_1p));
    reg!(t, "expm1", "expm1(x)", "exp(x) - 1, accurate for small x.", "math", |_, args, _| elementwise_real(&args, "expm1", f64::exp_m1));
    reg!(t, "sin", "sin(x)", "Sine (radians).", "math", |_, args, _| elementwise_real(&args, "sin", f64::sin));
    reg!(t, "cos", "cos(x)", "Cosine (radians).", "math", |_, args, _| elementwise_real(&args, "cos", f64::cos));
    reg!(t, "tan", "tan(x)", "Tangent (radians).", "math", |_, args, _| elementwise_real(&args, "tan", f64::tan));
    reg!(t, "asin", "asin(x)", "Inverse sine.", "math", |_, args, _| elementwise_real(&args, "asin", f64::asin));
    reg!(t, "acos", "acos(x)", "Inverse cosine.", "math", |_, args, _| elementwise_real(&args, "acos", f64::acos));
    reg!(t, "atan", "atan(x)", "Inverse tangent.", "math", |_, args, _| elementwise_real(&args, "atan", f64::atan));
    reg!(t, "atan2", "atan2(y, x)", "Four-quadrant inverse tangent.", "math", |_, args, _| {
        let y = arg_mat(&args, 0, "atan2")?;
        let x = arg_mat(&args, 1, "atan2")?;
        let r = ops::binary("-", &Value::Num(y.clone()), &Value::Num(x.clone()))?.to_matrix()?;
        let mut o = r.clone();
        for j in 0..o.cols {
            for i in 0..o.rows {
                let yv = y.re[(if y.cols == 1 { 0 } else { j }) * y.rows + if y.rows == 1 { 0 } else { i }];
                let xv = x.re[(if x.cols == 1 { 0 } else { j }) * x.rows + if x.rows == 1 { 0 } else { i }];
                o.set(i, j, yv.atan2(xv));
            }
        }
        ret(Value::Num(o))
    });
    reg!(t, "sinh", "sinh(x)", "Hyperbolic sine.", "math", |_, args, _| elementwise_real(&args, "sinh", f64::sinh));
    reg!(t, "cosh", "cosh(x)", "Hyperbolic cosine.", "math", |_, args, _| elementwise_real(&args, "cosh", f64::cosh));
    reg!(t, "tanh", "tanh(x)", "Hyperbolic tangent.", "math", |_, args, _| elementwise_real(&args, "tanh", f64::tanh));
    reg!(t, "asinh", "asinh(x)", "Inverse hyperbolic sine.", "math", |_, args, _| elementwise_real(&args, "asinh", f64::asinh));
    reg!(t, "acosh", "acosh(x)", "Inverse hyperbolic cosine.", "math", |_, args, _| elementwise_real(&args, "acosh", f64::acosh));
    reg!(t, "atanh", "atanh(x)", "Inverse hyperbolic tangent.", "math", |_, args, _| elementwise_real(&args, "atanh", f64::atanh));
    reg!(t, "sind", "sind(x)", "Sine of an angle in degrees.", "math", |_, args, _| elementwise_real(&args, "sind", |x| x.to_radians().sin()));
    reg!(t, "cosd", "cosd(x)", "Cosine of an angle in degrees.", "math", |_, args, _| elementwise_real(&args, "cosd", |x| x.to_radians().cos()));
    reg!(t, "tand", "tand(x)", "Tangent of an angle in degrees.", "math", |_, args, _| elementwise_real(&args, "tand", |x| x.to_radians().tan()));
    reg!(t, "deg2rad", "deg2rad(x)", "Degrees to radians.", "math", |_, args, _| elementwise_real(&args, "deg2rad", f64::to_radians));
    reg!(t, "rad2deg", "rad2deg(x)", "Radians to degrees.", "math", |_, args, _| elementwise_real(&args, "rad2deg", f64::to_degrees));
    reg!(t, "floor", "floor(x)", "Round towards minus infinity.", "math", |_, args, _| elementwise_real(&args, "floor", f64::floor));
    reg!(t, "ceil", "ceil(x)", "Round towards plus infinity.", "math", |_, args, _| elementwise_real(&args, "ceil", f64::ceil));
    reg!(t, "fix", "fix(x)", "Round towards zero.", "math", |_, args, _| elementwise_real(&args, "fix", f64::trunc));
    reg!(t, "round", "round(x), round(x, n)", "Round to the nearest integer (halves away from zero) or to n decimals.", "math", round_fn);
    reg!(t, "mod", "mod(x, m)", "Remainder after division with the sign of the divisor.", "math", |_, args, _| {
        let a = arg_mat(&args, 0, "mod")?;
        let b = arg_mat(&args, 1, "mod")?;
        let r = ops::binary("-", &Value::Num(a.clone()), &Value::Num(b.clone()))?.to_matrix()?;
        let mut o = r.clone();
        for j in 0..o.cols {
            for i in 0..o.rows {
                let x = a.re[(if a.cols == 1 { 0 } else { j }) * a.rows + if a.rows == 1 { 0 } else { i }];
                let m = b.re[(if b.cols == 1 { 0 } else { j }) * b.rows + if b.rows == 1 { 0 } else { i }];
                o.set(i, j, if m == 0.0 { x } else { x - (x / m).floor() * m });
            }
        }
        ret(Value::Num(o))
    });
    reg!(t, "rem", "rem(x, m)", "Remainder after division with the sign of the dividend.", "math", |_, args, _| {
        let a = arg_mat(&args, 0, "rem")?;
        let b = arg_mat(&args, 1, "rem")?;
        let r = ops::binary("-", &Value::Num(a.clone()), &Value::Num(b.clone()))?.to_matrix()?;
        let mut o = r.clone();
        for j in 0..o.cols {
            for i in 0..o.rows {
                let x = a.re[(if a.cols == 1 { 0 } else { j }) * a.rows + if a.rows == 1 { 0 } else { i }];
                let m = b.re[(if b.cols == 1 { 0 } else { j }) * b.rows + if b.rows == 1 { 0 } else { i }];
                o.set(i, j, if m == 0.0 { x } else { x - (x / m).trunc() * m });
            }
        }
        ret(Value::Num(o))
    });
    reg!(t, "power", "power(a, b)", "Elementwise power, a.^b.", "math", |_, args, _| ret(ops::binary(".^", &args[0], &args[1])?));
    reg!(t, "times", "times(a, b)", "Elementwise product, a.*b.", "math", |_, args, _| ret(ops::binary(".*", &args[0], &args[1])?));
    reg!(t, "plus", "plus(a, b)", "Sum, a + b.", "math", |_, args, _| ret(ops::binary("+", &args[0], &args[1])?));
    reg!(t, "minus", "minus(a, b)", "Difference, a - b.", "math", |_, args, _| ret(ops::binary("-", &args[0], &args[1])?));
    reg!(t, "rdivide", "rdivide(a, b)", "Elementwise division, a./b.", "math", |_, args, _| ret(ops::binary("./", &args[0], &args[1])?));
    reg!(t, "ldivide", "ldivide(a, b)", "Elementwise left division, a.\\b.", "math", |_, args, _| ret(ops::binary(".\\", &args[0], &args[1])?));
    reg!(t, "mtimes", "mtimes(a, b)", "Matrix product, a * b.", "math", |_, args, _| ret(ops::binary("*", &args[0], &args[1])?));
    reg!(t, "mrdivide", "mrdivide(a, b)", "Matrix right division, a / b.", "math", |_, args, _| ret(ops::binary("/", &args[0], &args[1])?));
    reg!(t, "mldivide", "mldivide(a, b)", "Matrix left division, a \\ b.", "math", |_, args, _| ret(ops::binary("\\", &args[0], &args[1])?));
    reg!(t, "mpower", "mpower(a, b)", "Matrix power, a ^ b.", "math", |_, args, _| ret(ops::binary("^", &args[0], &args[1])?));
    reg!(t, "uminus", "uminus(a)", "Negation, -a.", "math", |_, args, _| ret(ops::unary("-", &args[0])?));
    reg!(t, "not", "not(a)", "Logical negation, ~a.", "math", |_, args, _| ret(ops::unary("~", &args[0])?));
    reg!(t, "and", "and(a, b)", "Logical and, a & b.", "math", |_, args, _| ret(ops::binary("&", &args[0], &args[1])?));
    reg!(t, "or", "or(a, b)", "Logical or, a | b.", "math", |_, args, _| ret(ops::binary("|", &args[0], &args[1])?));
    reg!(t, "xor", "xor(a, b)", "Logical exclusive or.", "math", |_, args, _| {
        let a = ops::binary("~=", &ops::binary("~=", &args[0], &Value::scalar(0.0))?, &ops::binary("~=", &args[1], &Value::scalar(0.0))?)?;
        ret(a)
    });
    reg!(t, "eq", "eq(a, b)", "a == b.", "math", |_, args, _| ret(ops::binary("==", &args[0], &args[1])?));
    reg!(t, "ne", "ne(a, b)", "a ~= b.", "math", |_, args, _| ret(ops::binary("~=", &args[0], &args[1])?));
    reg!(t, "lt", "lt(a, b)", "a < b.", "math", |_, args, _| ret(ops::binary("<", &args[0], &args[1])?));
    reg!(t, "le", "le(a, b)", "a <= b.", "math", |_, args, _| ret(ops::binary("<=", &args[0], &args[1])?));
    reg!(t, "gt", "gt(a, b)", "a > b.", "math", |_, args, _| ret(ops::binary(">", &args[0], &args[1])?));
    reg!(t, "ge", "ge(a, b)", "a >= b.", "math", |_, args, _| ret(ops::binary(">=", &args[0], &args[1])?));
    reg!(t, "hypot", "hypot(a, b)", "sqrt(a.^2 + b.^2) without overflow.", "math", |_, args, _| {
        let a = ops::binary(".*", &args[0], &args[0])?;
        let b = ops::binary(".*", &args[1], &args[1])?;
        let s = ops::binary("+", &a, &b)?.to_matrix()?;
        ret(Value::Num(s.map(f64::sqrt)))
    });
    reg!(t, "gamma", "gamma(x)", "Gamma function.", "math", |_, args, _| elementwise_real(&args, "gamma", gamma_fn));
    reg!(t, "gammaln", "gammaln(x)", "Logarithm of the gamma function.", "math", |_, args, _| elementwise_real(
        &args,
        "gammaln",
        fiduwave_dsp::stats::ln_gamma
    ));
    reg!(t, "factorial", "factorial(n)", "n! for non-negative integers.", "math", |_, args, _| elementwise_real(&args, "factorial", |n| {
        if n < 0.0 || n.fract() != 0.0 { f64::NAN } else { gamma_fn(n + 1.0).round() }
    }));
    reg!(t, "nchoosek", "nchoosek(n, k)", "Binomial coefficient.", "math", |_, args, _| {
        let n = arg_f64(&args, 0, "nchoosek")?;
        let k = arg_f64(&args, 1, "nchoosek")?;
        let mut r = 1.0;
        for i in 0..(k as i64) {
            r = r * (n - i as f64) / (i as f64 + 1.0);
        }
        ret_num(r.round())
    });
    reg!(t, "erf", "erf(x)", "Error function.", "math", |_, args, _| elementwise_real(&args, "erf", fiduwave_dsp::stats::erf));
    reg!(t, "erfc", "erfc(x)", "Complementary error function.", "math", |_, args, _| elementwise_real(&args, "erfc", fiduwave_dsp::stats::erfc));
    reg!(t, "erfinv", "erfinv(y)", "Inverse error function.", "math", |_, args, _| elementwise_real(&args, "erfinv", erfinv));
    reg!(t, "gcd", "gcd(a, b)", "Greatest common divisor.", "math", |_, args, _| {
        let a = arg_f64(&args, 0, "gcd")? as i64;
        let b = arg_f64(&args, 1, "gcd")? as i64;
        ret_num(gcd(a, b) as f64)
    });
    reg!(t, "lcm", "lcm(a, b)", "Least common multiple.", "math", |_, args, _| {
        let a = arg_f64(&args, 0, "lcm")? as i64;
        let b = arg_f64(&args, 1, "lcm")? as i64;
        ret_num(if a == 0 || b == 0 { 0.0 } else { (a * b / gcd(a, b)).abs() as f64 })
    });
    reg!(t, "primes", "primes(n)", "Prime numbers up to n.", "math", |_, args, _| {
        let n = arg_f64(&args, 0, "primes")? as i64;
        ret(Value::row((2..=n).filter(|k| is_prime(*k)).map(|k| k as f64).collect()))
    });
    reg!(t, "isprime", "isprime(n)", "True for prime numbers.", "math", |_, args, _| {
        let m = arg_mat(&args, 0, "isprime")?;
        ret(Value::Num(Matrix::logical_from(m.rows, m.cols, m.re.iter().map(|v| v.fract() == 0.0 && is_prime(*v as i64)).collect())))
    });
    reg!(t, "nextpow2", "nextpow2(n)", "Exponent of the next power of two.", "math", |_, args, _| elementwise_real(&args, "nextpow2", |x| {
        if x.abs() <= 1.0 { 0.0 } else { x.abs().log2().ceil() }
    }));
    reg!(t, "pow2", "pow2(n)", "2.^n.", "math", |_, args, _| elementwise_real(&args, "pow2", |x| 2f64.powf(x)));
    reg!(t, "bitand", "bitand(a, b)", "Bitwise and of non-negative integers.", "math", |_, args, _| {
        let a = arg_mat(&args, 0, "bitand")?;
        let b = arg_mat(&args, 1, "bitand")?;
        ret(Value::Num(Matrix::new(
            a.rows,
            a.cols,
            (0..a.numel()).map(|k| ((a.re[k] as u64) & (b.re[k.min(b.numel() - 1)] as u64)) as f64).collect(),
        )))
    });
    reg!(t, "bitor", "bitor(a, b)", "Bitwise or.", "math", |_, args, _| {
        let a = arg_mat(&args, 0, "bitor")?;
        let b = arg_mat(&args, 1, "bitor")?;
        ret(Value::Num(Matrix::new(
            a.rows,
            a.cols,
            (0..a.numel()).map(|k| ((a.re[k] as u64) | (b.re[k.min(b.numel() - 1)] as u64)) as f64).collect(),
        )))
    });
    reg!(t, "bitxor", "bitxor(a, b)", "Bitwise exclusive or.", "math", |_, args, _| {
        let a = arg_mat(&args, 0, "bitxor")?;
        let b = arg_mat(&args, 1, "bitxor")?;
        ret(Value::Num(Matrix::new(
            a.rows,
            a.cols,
            (0..a.numel()).map(|k| ((a.re[k] as u64) ^ (b.re[k.min(b.numel() - 1)] as u64)) as f64).collect(),
        )))
    });
    reg!(t, "bitshift", "bitshift(a, k)", "Shift bits left (k > 0) or right (k < 0).", "math", |_, args, _| {
        let a = arg_mat(&args, 0, "bitshift")?;
        let k = arg_f64(&args, 1, "bitshift")? as i64;
        ret(Value::Num(a.map(move |x| if k >= 0 { ((x as u64) << k) as f64 } else { ((x as u64) >> (-k)) as f64 })))
    });
    reg!(t, "real", "real(z)", "Real part.", "math", |_, args, _| ret(Value::Num(arg_mat(&args, 0, "real")?.real_part())));
    reg!(t, "imag", "imag(z)", "Imaginary part.", "math", |_, args, _| ret(Value::Num(arg_mat(&args, 0, "imag")?.imag_part())));
    reg!(t, "conj", "conj(z)", "Complex conjugate.", "math", |_, args, _| {
        let m = arg_mat(&args, 0, "conj")?;
        ret(Value::Num(if m.is_complex() { m.map_complex(|a, b| (a, -b)) } else { m }))
    });
    reg!(t, "angle", "angle(z)", "Phase angle in radians.", "math", |_, args, _| {
        let m = arg_mat(&args, 0, "angle")?;
        ret(Value::Num(Matrix::new(m.rows, m.cols, (0..m.numel()).map(|k| m.at_im(k).atan2(m.re[k])).collect())))
    });
    reg!(t, "complex", "complex(a, b)", "Build a complex number from real and imaginary parts.", "math", |_, args, _| {
        let a = arg_mat(&args, 0, "complex")?;
        let b = if args.len() > 1 { arg_mat(&args, 1, "complex")? } else { Matrix::zeros(a.rows, a.cols) };
        let bb: Vec<f64> = (0..a.numel()).map(|k| b.re[k.min(b.numel().saturating_sub(1))]).collect();
        ret(Value::Num(Matrix { rows: a.rows, cols: a.cols, re: a.re.clone(), im: Some(bb), logical: false, int_class: None }))
    });

    // ---- reductions
    reg!(t, "sum", "sum(A), sum(A, dim), sum(A, 'all')", "Sum of elements.", "reductions", |_, args, _| {
        let m = arg_mat(&args, 0, "sum")?;
        let d = dim_arg(&args, 1)?;
        if m.is_complex() {
            let re = apply_reduction(&m.real_part(), &d, |v| v.iter().sum());
            let im = apply_reduction(&m.imag_part(), &d, |v| v.iter().sum());
            return ret(Value::Num(Matrix::new_complex(re.rows, re.cols, re.re, im.re)));
        }
        ret(Value::Num(apply_reduction(&m, &d, |v| v.iter().sum())))
    });
    reg!(t, "prod", "prod(A), prod(A, dim)", "Product of elements.", "reductions", |_, args, _| {
        let m = arg_mat(&args, 0, "prod")?;
        let d = dim_arg(&args, 1)?;
        ret(Value::Num(apply_reduction(&m, &d, |v| v.iter().product())))
    });
    reg!(t, "mean", "mean(A), mean(A, dim), mean(A, 'all')", "Arithmetic mean.", "reductions", |_, args, _| {
        let m = arg_mat(&args, 0, "mean")?;
        let d = dim_arg(&args, 1)?;
        if m.is_complex() {
            let re = apply_reduction(&m.real_part(), &d, |v| v.iter().sum::<f64>() / v.len() as f64);
            let im = apply_reduction(&m.imag_part(), &d, |v| v.iter().sum::<f64>() / v.len() as f64);
            return ret(Value::Num(Matrix::new_complex(re.rows, re.cols, re.re, im.re)));
        }
        ret(Value::Num(apply_reduction(&m, &d, |v| if v.is_empty() { f64::NAN } else { v.iter().sum::<f64>() / v.len() as f64 })))
    });
    reg!(t, "median", "median(A), median(A, dim)", "Median.", "reductions", |_, args, _| {
        let m = arg_mat(&args, 0, "median")?;
        let d = dim_arg(&args, 1)?;
        ret(Value::Num(apply_reduction(&m, &d, median_of)))
    });
    reg!(t, "mode", "mode(A)", "Most frequent value (smallest on ties).", "reductions", |_, args, _| {
        let m = arg_mat(&args, 0, "mode")?;
        let d = dim_arg(&args, 1)?;
        ret(Value::Num(apply_reduction(&m, &d, mode_of)))
    });
    reg!(t, "std", "std(A), std(A, w, dim)", "Standard deviation (normalised by n-1, or n when w = 1).", "reductions", |_, args, _| std_var(
        &args, "std", true
    ));
    reg!(t, "var", "var(A), var(A, w, dim)", "Variance (normalised by n-1, or n when w = 1).", "reductions", |_, args, _| std_var(
        &args, "var", false
    ));
    reg!(t, "max", "max(A), [m, i] = max(A), max(a, b), max(A, [], dim)", "Largest elements (NaN ignored).", "reductions", |interp, args, n| minmax(
        interp, args, n, "max", true
    ));
    reg!(
        t,
        "min",
        "min(A), [m, i] = min(A), min(a, b), min(A, [], dim)",
        "Smallest elements (NaN ignored).",
        "reductions",
        |interp, args, n| minmax(interp, args, n, "min", false)
    );
    reg!(t, "range", "range(A)", "max - min.", "reductions", |_, args, _| {
        let m = arg_mat(&args, 0, "range")?;
        let d = dim_arg(&args, 1)?;
        ret(Value::Num(apply_reduction(&m, &d, |v| {
            v.iter().cloned().fold(f64::NEG_INFINITY, f64::max) - v.iter().cloned().fold(f64::INFINITY, f64::min)
        })))
    });
    reg!(t, "bounds", "[lo, hi] = bounds(A)", "Smallest and largest values.", "reductions", |_, args, _| {
        let m = arg_mat(&args, 0, "bounds")?;
        let d = dim_arg(&args, 1)?;
        Ok(vec![
            Value::Num(apply_reduction(&m, &d, |v| v.iter().cloned().filter(|x| !x.is_nan()).fold(f64::INFINITY, f64::min))),
            Value::Num(apply_reduction(&m, &d, |v| v.iter().cloned().filter(|x| !x.is_nan()).fold(f64::NEG_INFINITY, f64::max))),
        ])
    });
    reg!(t, "any", "any(A), any(A, dim), any(A, 'all')", "True when any element is non-zero.", "reductions", |_, args, _| {
        let m = arg_mat(&args, 0, "any")?;
        let d = dim_arg(&args, 1)?;
        let mut r = apply_reduction(&m, &d, |v| if v.iter().any(|x| *x != 0.0 && !x.is_nan()) { 1.0 } else { 0.0 });
        r.logical = true;
        ret(Value::Num(r))
    });
    reg!(t, "all", "all(A), all(A, dim), all(A, 'all')", "True when every element is non-zero.", "reductions", |_, args, _| {
        let m = arg_mat(&args, 0, "all")?;
        let d = dim_arg(&args, 1)?;
        let mut r = apply_reduction(&m, &d, |v| if v.iter().all(|x| *x != 0.0) { 1.0 } else { 0.0 });
        r.logical = true;
        ret(Value::Num(r))
    });
    reg!(t, "nnz", "nnz(A)", "Number of non-zero elements.", "reductions", |_, args, _| {
        let m = arg_mat(&args, 0, "nnz")?;
        ret_num(m.re.iter().filter(|v| **v != 0.0).count() as f64)
    });
    reg!(t, "cumsum", "cumsum(A), cumsum(A, dim)", "Cumulative sum.", "reductions", |_, args, _| cumulative(&args, "cumsum", |v| v
        .iter()
        .scan(0.0, |s, x| {
            *s += x;
            Some(*s)
        })
        .collect()));
    reg!(t, "cumprod", "cumprod(A), cumprod(A, dim)", "Cumulative product.", "reductions", |_, args, _| cumulative(&args, "cumprod", |v| v
        .iter()
        .scan(1.0, |s, x| {
            *s *= x;
            Some(*s)
        })
        .collect()));
    reg!(t, "cummax", "cummax(A)", "Cumulative maximum.", "reductions", |_, args, _| cumulative(&args, "cummax", |v| v
        .iter()
        .scan(f64::NEG_INFINITY, |s, x| {
            if *x > *s {
                *s = *x;
            }
            Some(*s)
        })
        .collect()));
    reg!(t, "cummin", "cummin(A)", "Cumulative minimum.", "reductions", |_, args, _| cumulative(&args, "cummin", |v| v
        .iter()
        .scan(f64::INFINITY, |s, x| {
            if *x < *s {
                *s = *x;
            }
            Some(*s)
        })
        .collect()));
    reg!(t, "diff", "diff(A), diff(A, n), diff(A, n, dim)", "Differences between adjacent elements.", "reductions", |_, args, _| {
        let m = arg_mat(&args, 0, "diff")?;
        let order = opt_usize(&args, 1, 1)?;
        let dim = match args.get(2) {
            Some(v) => Some(v.to_usize()?),
            None => None,
        };
        let dim = dim.unwrap_or(if m.rows == 1 { 2 } else { 1 });
        let mut cur = m;
        for _ in 0..order {
            cur = if dim == 1 {
                let mut o = Matrix::zeros(cur.rows.saturating_sub(1), cur.cols);
                for j in 0..cur.cols {
                    for i in 0..cur.rows.saturating_sub(1) {
                        o.set(i, j, cur.get(i + 1, j) - cur.get(i, j));
                    }
                }
                o
            } else {
                let mut o = Matrix::zeros(cur.rows, cur.cols.saturating_sub(1));
                for j in 0..cur.cols.saturating_sub(1) {
                    for i in 0..cur.rows {
                        o.set(i, j, cur.get(i, j + 1) - cur.get(i, j));
                    }
                }
                o
            };
        }
        ret(Value::Num(cur))
    });
    reg!(t, "trapz", "trapz(y), trapz(x, y)", "Trapezoidal integration.", "reductions", |_, args, _| cumtrapz_or_trapz(&args, false));
    reg!(t, "cumtrapz", "cumtrapz(y), cumtrapz(x, y)", "Cumulative trapezoidal integration.", "reductions", |_, args, _| cumtrapz_or_trapz(
        &args, true
    ));
    reg!(t, "dot", "dot(a, b)", "Dot product.", "reductions", |_, args, _| {
        let a = arg_vec(&args, 0, "dot")?;
        let b = arg_vec(&args, 1, "dot")?;
        if a.len() != b.len() {
            return Err(MlError::new("MATLAB:dot:InputSizeMismatch", "dot: vectors must have the same length."));
        }
        ret_num(a.iter().zip(&b).map(|(x, y)| x * y).sum())
    });
    reg!(t, "cross", "cross(a, b)", "Cross product of 3-element vectors.", "reductions", cross_fn);

    // ---- sorting and searching
    reg!(t, "sort", "sort(A), [s, i] = sort(A, 'descend'), sort(A, dim)", "Sort elements (NaN last).", "search", sort_fn);
    reg!(t, "sortrows", "sortrows(A), sortrows(A, col)", "Sort the rows of a matrix.", "search", sortrows_fn);
    reg!(t, "find", "find(x), find(x, n), [r, c] = find(A)", "Indices of non-zero elements.", "search", find_fn);
    reg!(t, "unique", "unique(x), [u, ia, ic] = unique(x), unique(x, 'stable')", "Unique values, sorted.", "search", unique_values);
    reg!(t, "ismember", "ismember(a, s), [tf, loc] = ismember(a, s)", "Membership of values or strings.", "search", ismember_fn);
    reg!(t, "intersect", "intersect(a, b)", "Values in both inputs.", "search", |_, args, n| set_op(args, "intersect", n));
    reg!(t, "union", "union(a, b)", "Values in either input.", "search", |_, args, n| set_op(args, "union", n));
    reg!(t, "setdiff", "setdiff(a, b)", "Values of a that are not in b.", "search", |_, args, n| set_op(args, "setdiff", n));
    reg!(t, "setxor", "setxor(a, b)", "Values in exactly one input.", "search", |_, args, n| set_op(args, "setxor", n));
    reg!(t, "histcounts", "[N, edges] = histcounts(x), histcounts(x, nbins), histcounts(x, edges)", "Histogram bin counts.", "search", histcounts_fn);
    reg!(t, "histc", "histc(x, edges)", "Counts of x in bins given by edges (older interface).", "search", |_, args, _| {
        let x = arg_vec(&args, 0, "histc")?;
        let edges = arg_vec(&args, 1, "histc")?;
        let mut counts = vec![0.0; edges.len()];
        for v in &x {
            for k in 0..edges.len() {
                let last = k + 1 == edges.len();
                if (last && *v == edges[k]) || (!last && *v >= edges[k] && *v < edges[k + 1]) {
                    counts[k] += 1.0;
                    break;
                }
            }
        }
        ret(Value::row(counts))
    });

    // ---- linear algebra
    reg!(t, "inv", "inv(A)", "Matrix inverse.", "linear algebra", |_, args, _| ret(Value::Num(ops::inverse(&arg_mat(&args, 0, "inv")?)?)));
    reg!(t, "det", "det(A)", "Determinant.", "linear algebra", |_, args, _| {
        let m = arg_mat(&args, 0, "det")?;
        if m.rows != m.cols {
            return Err(MlError::new("MATLAB:square", "Matrix must be square."));
        }
        ret_num(fiduwave_dsp::matrix::det(&to_mat(&m))?)
    });
    reg!(t, "rank", "rank(A)", "Matrix rank.", "linear algebra", |_, args, _| ret_num(fiduwave_dsp::matrix::rank(&to_mat(&arg_mat(
        &args, 0, "rank"
    )?))? as f64));
    reg!(t, "trace", "trace(A)", "Sum of the diagonal.", "linear algebra", |_, args, _| {
        let m = arg_mat(&args, 0, "trace")?;
        ret_num((0..m.rows.min(m.cols)).map(|k| m.get(k, k)).sum())
    });
    reg!(t, "eig", "eig(A), [V, D] = eig(A)", "Eigenvalues (and eigenvectors of symmetric matrices).", "linear algebra", eig_fn);
    reg!(t, "svd", "svd(A), [U, S, V] = svd(A)", "Singular value decomposition.", "linear algebra", svd_fn);
    reg!(t, "qr", "[Q, R] = qr(A)", "QR decomposition.", "linear algebra", qr_fn);
    reg!(t, "lu", "[L, U, P] = lu(A)", "LU decomposition with pivoting.", "linear algebra", lu_fn);
    reg!(t, "chol", "chol(A)", "Cholesky factor R with R'R = A.", "linear algebra", |_, args, _| {
        let m = arg_mat(&args, 0, "chol")?;
        let l = fiduwave_dsp::matrix::cholesky(&to_mat(&m)).map_err(|_| MlError::new("MATLAB:posdef", "Matrix must be positive definite."))?;
        ret(Value::Num(from_mat(&l).transpose()))
    });
    reg!(t, "pinv", "pinv(A)", "Pseudoinverse.", "linear algebra", |_, args, _| ret(Value::Num(from_mat(&fiduwave_dsp::matrix::pinv(&to_mat(
        &arg_mat(&args, 0, "pinv")?
    ))?))));
    reg!(t, "null", "null(A)", "Orthonormal basis of the null space.", "linear algebra", |_, args, _| ret(Value::Num(from_mat(
        &fiduwave_dsp::matrix::null_space(&to_mat(&arg_mat(&args, 0, "null")?))?
    ))));
    reg!(t, "orth", "orth(A)", "Orthonormal basis of the range.", "linear algebra", |_, args, _| ret(Value::Num(from_mat(
        &fiduwave_dsp::matrix::orth(&to_mat(&arg_mat(&args, 0, "orth")?))?
    ))));
    reg!(t, "norm", "norm(x), norm(x, p), norm(A, 'fro')", "Vector or matrix norm.", "linear algebra", norm_fn);
    reg!(t, "cond", "cond(A)", "2-norm condition number.", "linear algebra", |_, args, _| ret_num(fiduwave_dsp::matrix::cond(&to_mat(&arg_mat(
        &args, 0, "cond"
    )?))?));
    reg!(t, "expm", "expm(A)", "Matrix exponential.", "linear algebra", |_, args, _| ret(Value::Num(from_mat(&fiduwave_dsp::matrix::expm(
        &to_mat(&arg_mat(&args, 0, "expm")?)
    )?))));
    reg!(t, "transpose", "transpose(A)", "A.'", "linear algebra", |_, args, _| ret(Value::Num(arg_mat(&args, 0, "transpose")?.transpose())));
    reg!(t, "ctranspose", "ctranspose(A)", "A' (conjugate transpose).", "linear algebra", |_, args, _| ret(Value::Num(
        arg_mat(&args, 0, "ctranspose")?.ctranspose()
    )));
    reg!(t, "linsolve", "linsolve(A, b)", "Solve A x = b.", "linear algebra", |_, args, _| ret(ops::binary("\\", &args[0], &args[1])?));
    reg!(t, "lsqnonneg", "lsqnonneg(C, d)", "Non-negative least squares.", "linear algebra", |_, args, _| {
        let c = arg_mat(&args, 0, "lsqnonneg")?;
        let d = arg_vec(&args, 1, "lsqnonneg")?;
        let x = fiduwave_dsp::optim::nnls(&to_mat(&c), &d, 3 * c.cols.max(1))?;
        ret(Value::col(x))
    });
    reg!(t, "squeeze", "squeeze(A)", "Remove singleton dimensions (no effect on 2-D arrays).", "arrays", |_, args, _| {
        need(&args, 1, "squeeze")?;
        ret(args[0].clone())
    });
    reg!(t, "permute", "permute(A, [2 1])", "Rearrange dimensions (2-D: a transpose).", "arrays", |_, args, _| {
        let m = arg_mat(&args, 0, "permute")?;
        let order = arg_vec(&args, 1, "permute")?;
        ret(Value::Num(if order.first() == Some(&2.0) { m.transpose() } else { m }))
    });
    reg!(t, "vecnorm", "vecnorm(A), vecnorm(A, p, dim)", "Norm of each column (or row).", "linear algebra", |_, args, _| {
        let m = arg_mat(&args, 0, "vecnorm")?;
        let p = opt_f64(&args, 1, 2.0)?;
        let dim = match args.get(2) {
            Some(v) => Some(v.to_usize()?),
            None => None,
        };
        ret(Value::Num(super::reduce(&m, dim.or(Some(1)), |v| v.iter().map(|x| x.abs().powf(p)).sum::<f64>().powf(1.0 / p))))
    });
}
