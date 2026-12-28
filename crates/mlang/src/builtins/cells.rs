//! Cell arrays, structs and the function-application helpers (`cellfun`, `arrayfun`).

use super::{Builtin, arg_str, need, options, ret};
use crate::error::{MlError, MlResult};
use crate::interp::Interp;
use crate::ops;
use crate::reg;
use crate::value::{Cell, Matrix, Struct, Value};

/// Apply `f` over the elements of several arguments in lockstep, as cellfun and arrayfun do.
fn apply_over(interp: &mut Interp, name: &str, args: Vec<Value>, nargout: usize, cellwise: bool) -> MlResult<Vec<Value>> {
    need(&args, 2, name)?;
    // options at the end: 'UniformOutput', false  /  'ErrorHandler', f
    let mut uniform = true;
    let mut data_end = args.len();
    let mut k = 2;
    while k + 1 < args.len() {
        if let Value::Str(s) = &args[k] {
            if s.eq_ignore_ascii_case("UniformOutput") {
                uniform = args[k + 1].is_true();
                data_end = data_end.min(k);
            } else if s.eq_ignore_ascii_case("ErrorHandler") {
                data_end = data_end.min(k);
            }
        }
        k += 1;
    }
    let f = args[0].clone();
    // cellfun('isempty', c) and the other legacy names
    let f = match &f {
        Value::Str(s) => Value::Str(s.clone()),
        other => other.clone(),
    };
    let inputs: Vec<Value> = args[1..data_end].to_vec();
    let n = inputs[0].numel();
    let shape = inputs[0].size();
    for inp in &inputs {
        if inp.numel() != n {
            return Err(MlError::new("MATLAB:cellfun:NotSameSize", format!("{name}: all inputs must have the same number of elements.")));
        }
        if cellwise && !matches!(inp, Value::Cell(_)) {
            return Err(MlError::new("MATLAB:cellfun:NotACell", "cellfun: the inputs must be cell arrays (use arrayfun for arrays)."));
        }
    }
    let nout = nargout.max(1);
    let mut results: Vec<Vec<Value>> = vec![Vec::with_capacity(n); nout];
    for k in 0..n {
        let call_args: Vec<Value> = inputs
            .iter()
            .map(|inp| match inp {
                Value::Cell(c) => c.items[k].clone(),
                Value::Num(m) => {
                    let mut e = Matrix::scalar(m.re[k]);
                    e.logical = m.logical;
                    if let Some(im) = &m.im {
                        e.im = Some(vec![im[k]]);
                        e = e.simplified();
                    }
                    Value::Num(e)
                }
                Value::Str(s) => Value::Str(s.chars().nth(k).map(|c| c.to_string()).unwrap_or_default()),
                Value::Struct(s) => Value::Struct(s.clone()),
                other => other.clone(),
            })
            .collect();
        let out = interp.call_value(&f, call_args, nout)?;
        if out.len() < nout && nargout >= 1 {
            return Err(MlError::new("MATLAB:cellfun:NotEnoughOutputs", format!("{name}: the function returned fewer outputs than requested.")));
        }
        for (slot, v) in results.iter_mut().zip(out.into_iter()) {
            slot.push(v);
        }
    }
    let mut final_out = Vec::new();
    for slot in results {
        if uniform {
            let mut vals = Vec::with_capacity(n);
            let mut logical = true;
            for v in &slot {
                match v {
                    Value::Num(m) if m.numel() == 1 => {
                        logical &= m.logical;
                        vals.push(m.re[0]);
                    }
                    Value::Str(s) if s.chars().count() == 1 => {
                        logical = false;
                        vals.push(s.chars().next().unwrap() as u32 as f64);
                    }
                    other => {
                        return Err(MlError::new(
                            "MATLAB:cellfun:NotAScalarOutput",
                            format!("{name}: the function returned a non-scalar {} value; set 'UniformOutput' to false.", other.class_name()),
                        ));
                    }
                }
            }
            let mut m = Matrix::new(shape.0, shape.1, vals);
            m.logical = logical && !slot.is_empty();
            final_out.push(Value::Num(m));
        } else {
            final_out.push(Value::Cell(Cell { rows: shape.0, cols: shape.1, items: slot }));
        }
    }
    if nargout == 0 && !final_out.is_empty() {
        final_out.truncate(1);
    }
    Ok(final_out)
}

fn cell2mat_fn(_: &mut Interp, args: Vec<Value>, _n: usize) -> MlResult<Vec<Value>> {
    need(&args, 1, "cell2mat")?;
    let c = match &args[0] {
        Value::Cell(c) => c,
        other => return Err(MlError::new("MATLAB:cell2mat:NotCell", format!("cell2mat needs a cell array, not a {}.", other.class_name()))),
    };
    if c.numel() == 0 {
        return ret(Value::empty());
    }
    let mut rows = Vec::with_capacity(c.rows);
    for i in 0..c.rows {
        let items: Vec<Value> = (0..c.cols).map(|j| c.get(i, j).clone()).collect();
        rows.push(ops::hcat(&items)?);
    }
    ret(ops::vcat(&rows)?)
}

fn struct_fn(_: &mut Interp, args: Vec<Value>, _n: usize) -> MlResult<Vec<Value>> {
    let mut s = Struct::new();
    let mut k = 0;
    while k + 1 < args.len() {
        let name = arg_str(&args, k, "struct")?;
        let v = match &args[k + 1] {
            // struct('a', {1}) puts the cell content in the field (a 1x1 cell)
            Value::Cell(c) if c.numel() == 1 => c.items[0].clone(),
            other => other.clone(),
        };
        s.set(&name, v);
        k += 2;
    }
    ret(Value::Struct(s))
}

pub fn register(t: &mut Vec<Builtin>) {
    reg!(t, "cell", "cell(n), cell(m, n)", "A cell array of empty matrices.", "cells", |_, args, _| {
        let nums: Vec<usize> = args.iter().filter_map(|a| a.to_usize().ok()).collect();
        let (r, c) = match nums.len() {
            0 => (0, 0),
            1 => (nums[0], nums[0]),
            _ => (nums[0], nums[1]),
        };
        ret(Value::Cell(Cell { rows: r, cols: c, items: vec![Value::empty(); r * c] }))
    });
    reg!(t, "num2cell", "num2cell(A)", "Each element in its own cell.", "cells", |_, args, _| {
        need(&args, 1, "num2cell")?;
        match &args[0] {
            Value::Str(s) => ret(Value::Cell(Cell::row(s.chars().map(|c| Value::Str(c.to_string())).collect()))),
            v => {
                let m = v.to_matrix()?;
                ret(Value::Cell(Cell {
                    rows: m.rows,
                    cols: m.cols,
                    items: (0..m.numel())
                        .map(|k| {
                            let mut e = Matrix::scalar(m.re[k]);
                            e.logical = m.logical;
                            Value::Num(e)
                        })
                        .collect(),
                }))
            }
        }
    });
    reg!(t, "cell2mat", "cell2mat(c)", "Concatenate the contents of a cell array into one array.", "cells", cell2mat_fn);
    reg!(t, "cellfun", "cellfun(f, c, ..., 'UniformOutput', false)", "Apply a function to every cell.", "cells", |i, a, n| apply_over(
        i, "cellfun", a, n, true
    ));
    reg!(t, "arrayfun", "arrayfun(f, A, ..., 'UniformOutput', false)", "Apply a function to every element.", "cells", |i, a, n| apply_over(
        i, "arrayfun", a, n, false
    ));
    reg!(
        t,
        "structfun",
        "structfun(f, s, 'UniformOutput', false)",
        "Apply a function to every field of a struct.",
        "cells",
        |interp, args, nargout| {
            need(&args, 2, "structfun")?;
            let s = match &args[1] {
                Value::Struct(s) => s.clone(),
                other => return Err(MlError::new("MATLAB:structfun:NotStruct", format!("structfun needs a struct, not a {}.", other.class_name()))),
            };
            let uniform = !options(&args, 2).iter().any(|(k, v)| k == "uniformoutput" && !v.is_true());
            let mut out = Vec::new();
            for (_, v) in &s.fields {
                out.push(interp.call_value1(&args[0], vec![v.clone()])?);
            }
            if uniform {
                let vals: Vec<f64> = out.iter().map(|v| v.to_f64()).collect::<MlResult<Vec<_>>>()?;
                let _ = nargout;
                ret(Value::col(vals))
            } else {
                let mut r = Struct::new();
                for ((k, _), v) in s.fields.iter().zip(out) {
                    r.set(k, v);
                }
                ret(Value::Struct(r))
            }
        }
    );
    reg!(t, "iscellstr", "iscellstr(c)", "True for a cell array of character arrays.", "cells", |_, args, _| {
        need(&args, 1, "iscellstr")?;
        ret(Value::logical(matches!(&args[0], Value::Cell(c) if c.items.iter().all(|v| v.is_text()))))
    });
    reg!(t, "struct", "struct('a', 1, 'b', 'x')", "A struct with the given fields.", "cells", struct_fn);
    reg!(t, "fieldnames", "fieldnames(s)", "Field names as a cell array.", "cells", |_, args, _| {
        need(&args, 1, "fieldnames")?;
        match &args[0] {
            Value::Struct(s) => ret(Value::Cell(Cell::col(s.names().into_iter().map(Value::Str).collect()))),
            other => Err(MlError::new("MATLAB:fieldnames:InvalidInput", format!("fieldnames needs a struct, not a {}.", other.class_name()))),
        }
    });
    reg!(t, "isfield", "isfield(s, 'name'), isfield(s, {'a', 'b'})", "True when the struct has the field.", "cells", |_, args, _| {
        need(&args, 2, "isfield")?;
        let s = match &args[0] {
            Value::Struct(s) => s,
            _ => return ret(Value::logical(false)),
        };
        match &args[1] {
            Value::Cell(c) => {
                ret(Value::Num(Matrix::logical_from(c.rows, c.cols, c.items.iter().map(|v| v.as_str().map(|n| s.has(n)).unwrap_or(false)).collect())))
            }
            v => ret(Value::logical(s.has(&v.to_text()?))),
        }
    });
    reg!(t, "rmfield", "rmfield(s, 'name')", "Remove a field.", "cells", |_, args, _| {
        need(&args, 2, "rmfield")?;
        let mut s = match &args[0] {
            Value::Struct(s) => s.clone(),
            other => return Err(MlError::new("MATLAB:rmfield:InvalidInput", format!("rmfield needs a struct, not a {}.", other.class_name()))),
        };
        let names: Vec<String> = match &args[1] {
            Value::Cell(c) => c.items.iter().map(|v| v.to_text()).collect::<MlResult<Vec<_>>>()?,
            v => vec![v.to_text()?],
        };
        for n in names {
            if !s.remove(&n) {
                return Err(MlError::new("MATLAB:rmfield:InvalidFieldname", format!("A field named '{n}' does not exist.")));
            }
        }
        ret(Value::Struct(s))
    });
    reg!(t, "setfield", "setfield(s, 'name', value)", "Set a field.", "cells", |_, args, _| {
        need(&args, 3, "setfield")?;
        let mut s = match &args[0] {
            Value::Struct(s) => s.clone(),
            _ => Struct::new(),
        };
        s.set(&arg_str(&args, 1, "setfield")?, args[2].clone());
        ret(Value::Struct(s))
    });
    reg!(t, "getfield", "getfield(s, 'name')", "Read a field.", "cells", |_, args, _| {
        need(&args, 2, "getfield")?;
        let name = arg_str(&args, 1, "getfield")?;
        match &args[0] {
            Value::Struct(s) => s
                .get(&name)
                .cloned()
                .map(|v| vec![v])
                .ok_or_else(|| MlError::new("MATLAB:nonExistentField", format!("Unrecognized field name \"{name}\"."))),
            other => Err(MlError::new("MATLAB:getfield:InvalidInput", format!("getfield needs a struct, not a {}.", other.class_name()))),
        }
    });
    reg!(t, "orderfields", "orderfields(s)", "Sort the fields alphabetically.", "cells", |_, args, _| {
        need(&args, 1, "orderfields")?;
        match &args[0] {
            Value::Struct(s) => {
                let mut f = s.fields.clone();
                f.sort_by(|a, b| a.0.cmp(&b.0));
                ret(Value::Struct(Struct { fields: f }))
            }
            other => Err(MlError::new("MATLAB:orderfields:InvalidInput", format!("orderfields needs a struct, not a {}.", other.class_name()))),
        }
    });
    reg!(t, "struct2cell", "struct2cell(s)", "Field values as a column cell array.", "cells", |_, args, _| {
        need(&args, 1, "struct2cell")?;
        match &args[0] {
            Value::Struct(s) => ret(Value::Cell(Cell::col(s.fields.iter().map(|(_, v)| v.clone()).collect()))),
            other => Err(MlError::new("MATLAB:struct2cell:InvalidInput", format!("struct2cell needs a struct, not a {}.", other.class_name()))),
        }
    });
    reg!(t, "cell2struct", "cell2struct(c, fields)", "A struct from a cell of values and a cell of names.", "cells", |_, args, _| {
        need(&args, 2, "cell2struct")?;
        let vals = match &args[0] {
            Value::Cell(c) => c.items.clone(),
            other => vec![other.clone()],
        };
        let names: Vec<String> = match &args[1] {
            Value::Cell(c) => c.items.iter().map(|v| v.to_text()).collect::<MlResult<Vec<_>>>()?,
            v => vec![v.to_text()?],
        };
        let mut s = Struct::new();
        for (n, v) in names.iter().zip(vals) {
            s.set(n, v);
        }
        ret(Value::Struct(s))
    });
    reg!(t, "deal", "[a, b] = deal(x), [a, b] = deal(x, y)", "Copy inputs to outputs.", "cells", |_, args, nargout| {
        need(&args, 1, "deal")?;
        let n = nargout.max(1);
        if args.len() == 1 {
            Ok(vec![args[0].clone(); n])
        } else {
            if args.len() < n {
                return Err(MlError::new("MATLAB:deal:narginNargoutMismatch", "deal: the number of outputs must match the number of inputs."));
            }
            Ok(args.into_iter().take(n).collect())
        }
    });
    reg!(t, "isstruct_field_count", "isstruct_field_count(s)", "Number of fields.", "cells", |_, args, _| {
        need(&args, 1, "isstruct_field_count")?;
        ret(Value::scalar(match &args[0] {
            Value::Struct(s) => s.fields.len() as f64,
            _ => 0.0,
        }))
    });
    reg!(t, "numfields", "numfields(s)", "Number of fields of a struct.", "cells", |_, args, _| {
        need(&args, 1, "numfields")?;
        ret(Value::scalar(match &args[0] {
            Value::Struct(s) => s.fields.len() as f64,
            _ => 0.0,
        }))
    });
    reg!(t, "cellfun_isempty", "cellfun_isempty(c)", "True for every empty cell.", "cells", |_, args, _| {
        match &args[0] {
            Value::Cell(c) => ret(Value::Num(Matrix::logical_from(c.rows, c.cols, c.items.iter().map(|v| v.is_empty()).collect()))),
            _ => ret(Value::logical(false)),
        }
    });
}
