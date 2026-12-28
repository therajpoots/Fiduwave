//! Statistics, probability distributions, regression, optimisation, integration and ODEs.

use super::{
    Builtin, apply_reduction, arg_f64, arg_mat, arg_str, arg_usize, arg_vec, dim_arg, need, opt_f64, opt_str, opt_usize, options, ret, ret_num,
};
use crate::error::{MlError, MlResult};
use crate::interp::Interp;
use crate::reg;
use crate::value::{Cell, Matrix, Struct, Value};
use fiduwave_dsp::ByValue;
use fiduwave_dsp::distributions::Distribution;
use fiduwave_dsp::{hypothesis, stats};

fn test_struct(r: &stats::TestResult) -> Value {
    let mut s = Struct::new();
    s.set("tstat", Value::scalar(r.statistic));
    s.set("statistic", Value::scalar(r.statistic));
    s.set("df", Value::scalar(r.df));
    s.set("p", Value::scalar(r.p_value));
    s.set("effect", Value::scalar(r.effect_size));
    Value::Struct(s)
}

fn test_outputs(r: stats::TestResult, nargout: usize, alpha: f64) -> Vec<Value> {
    let mut out = vec![Value::logical(r.p_value < alpha)];
    if nargout >= 2 {
        out.push(Value::scalar(r.p_value));
    }
    if nargout >= 3 {
        out.push(Value::empty());
    }
    if nargout >= 4 {
        out.push(test_struct(&r));
    }
    out
}

fn alpha_of(args: &[Value], from: usize) -> f64 {
    options(args, from).into_iter().find(|(k, _)| k == "alpha").and_then(|(_, v)| v.to_f64().ok()).unwrap_or(0.05)
}

fn dist_from(name: &str, params: &[f64]) -> MlResult<Distribution> {
    let p = |i: usize, d: f64| params.get(i).copied().unwrap_or(d);
    Ok(match name {
        "norm" => Distribution::Normal { mu: p(0, 0.0), sigma: p(1, 1.0) },
        "logn" => Distribution::Lognormal { mu: p(0, 0.0), sigma: p(1, 1.0) },
        "exp" => Distribution::Exponential { mu: p(0, 1.0) },
        "gam" => Distribution::Gamma { a: p(0, 1.0), b: p(1, 1.0) },
        "wbl" => Distribution::Weibull { a: p(0, 1.0), b: p(1, 1.0) },
        "beta" => Distribution::Beta { a: p(0, 1.0), b: p(1, 1.0) },
        "poiss" => Distribution::Poisson { lambda: p(0, 1.0) },
        "unif" => Distribution::Uniform { a: p(0, 0.0), b: p(1, 1.0) },
        "rayl" => Distribution::Rayleigh { b: p(0, 1.0) },
        "bino" => Distribution::Binomial { n: p(0, 1.0) as u32, p: p(1, 0.5) },
        other => return Err(MlError::msg(format!("Unknown distribution '{other}'."))),
    })
}

/// `<dist>pdf(x, params...)`, `<dist>cdf`, `<dist>inv`, `<dist>rnd`.
fn dist_fn(interp: &mut Interp, args: Vec<Value>, name: &str, what: &str) -> MlResult<Vec<Value>> {
    need(&args, 1, name)?;
    let params: Vec<f64> = args.iter().skip(1).filter_map(|a| a.to_f64().ok()).collect();
    let d = dist_from(name, &params)?;
    if what == "rnd" {
        let n_params = match name {
            "exp" | "poiss" | "rayl" => 1,
            _ => 2,
        };
        let shape: Vec<f64> = args.iter().skip(n_params).filter_map(|a| a.to_f64().ok()).collect();
        let (r, c) = match shape.len() {
            0 => (1, 1),
            1 => (shape[0] as usize, shape[0] as usize),
            _ => (shape[0] as usize, shape[1] as usize),
        };
        let mut rng = fiduwave_dsp::distributions::Rng::new(interp.rng.next_u64());
        let v = d.random(&mut rng, r * c);
        return ret(Value::Num(Matrix::new(r, c, v)));
    }
    let x = arg_mat(&args, 0, name)?;
    let out = match what {
        "pdf" => x.map(|v| d.pdf(v)),
        "cdf" => x.map(|v| d.cdf(v)),
        _ => x.map(|v| d.icdf(v)),
    };
    ret(Value::Num(out))
}

fn groups_of(args: &[Value], name: &str) -> MlResult<Vec<Vec<f64>>> {
    match &args[0] {
        Value::Cell(c) => c.items.iter().map(|v| v.to_vec()).collect(),
        Value::Num(m) if m.rows > 1 && m.cols > 1 && args.len() == 1 => Ok((0..m.cols).map(|j| m.column(j)).collect()),
        Value::Num(m) if args.len() >= 2 => {
            // anova1(y, group)
            let g = args[1].to_vec()?;
            let mut labels: Vec<f64> = g.clone();
            labels.sort_by(|a, b| a.by_value(b));
            labels.dedup();
            Ok(labels.iter().map(|l| m.re.iter().zip(&g).filter(|(_, gg)| *gg == l).map(|(v, _)| *v).collect()).collect())
        }
        other => Err(MlError::msg(format!(
            "{name}: expected a matrix (one group per column), a cell array of groups, or (y, group); received a {}.",
            other.class_name()
        ))),
    }
}

fn fminsearch_fn(interp: &mut Interp, args: Vec<Value>, nargout: usize) -> MlResult<Vec<Value>> {
    need(&args, 2, "fminsearch")?;
    let f = args[0].clone();
    let x0 = arg_mat(&args, 1, "fminsearch")?;
    let shape = (x0.rows, x0.cols);
    let mut err: Option<MlError> = None;
    let r = {
        let cell = std::cell::RefCell::new((interp, err.take()));
        let obj = |x: &[f64]| -> f64 {
            let mut b = cell.borrow_mut();
            let (ref mut it, ref mut e) = *b;
            match it.call_value1(&f, vec![Value::Num(Matrix::new(shape.0, shape.1, x.to_vec()))]) {
                Ok(v) => v.to_f64().unwrap_or(f64::NAN),
                Err(er) => {
                    *e = Some(er);
                    f64::NAN
                }
            }
        };
        let r = fiduwave_dsp::optim::nelder_mead(&obj, &x0.re, 1e-4, 1e-4, 200 * x0.numel().max(1));
        let (_, e) = cell.into_inner();
        err = e;
        r
    };
    if let Some(e) = err {
        return Err(e);
    }
    let mut out = vec![Value::Num(Matrix::new(shape.0, shape.1, r.x))];
    if nargout >= 2 {
        out.push(Value::scalar(r.value));
    }
    if nargout >= 3 {
        out.push(Value::scalar(if r.converged { 1.0 } else { 0.0 }));
    }
    Ok(out)
}

fn scalar_fn_bridge(interp: &mut Interp, f: &Value, x: f64) -> f64 {
    interp.call_value1(f, vec![Value::scalar(x)]).and_then(|v| v.to_f64()).unwrap_or(f64::NAN)
}

fn fzero_fn(interp: &mut Interp, args: Vec<Value>, nargout: usize) -> MlResult<Vec<Value>> {
    need(&args, 2, "fzero")?;
    let f = args[0].clone();
    let x0 = arg_vec(&args, 1, "fzero")?;
    let cell = std::cell::RefCell::new(interp);
    let g = |x: f64| -> f64 { scalar_fn_bridge(&mut cell.borrow_mut(), &f, x) };
    let (a, b) = if x0.len() >= 2 {
        (x0[0], x0[1])
    } else {
        // bracket search outward from x0
        let x = x0[0];
        let mut dx = if x == 0.0 { 0.02 } else { x.abs() / 50.0 };
        let fa = g(x);
        let mut found = None;
        for _ in 0..60 {
            let (lo, hi) = (x - dx, x + dx);
            if g(lo) * fa <= 0.0 {
                found = Some((lo, x));
                break;
            }
            if g(hi) * fa <= 0.0 {
                found = Some((x, hi));
                break;
            }
            dx *= 1.6;
        }
        found.ok_or_else(|| MlError::new("MATLAB:fzero:InvalidFunctionSupplied", "fzero: could not find an interval containing a sign change."))?
    };
    let r = fiduwave_dsp::optim::fzero(&g, a, b, 1e-12, 200)?;
    let mut out = vec![Value::scalar(r.x[0])];
    if nargout >= 2 {
        out.push(Value::scalar(r.value));
    }
    if nargout >= 3 {
        out.push(Value::scalar(1.0));
    }
    Ok(out)
}

fn fminbnd_fn(interp: &mut Interp, args: Vec<Value>, nargout: usize) -> MlResult<Vec<Value>> {
    need(&args, 3, "fminbnd")?;
    let f = args[0].clone();
    let a = arg_f64(&args, 1, "fminbnd")?;
    let b = arg_f64(&args, 2, "fminbnd")?;
    let cell = std::cell::RefCell::new(interp);
    let g = |x: f64| -> f64 { scalar_fn_bridge(&mut cell.borrow_mut(), &f, x) };
    let r = fiduwave_dsp::optim::fminbnd(&g, a, b, 1e-8, 500);
    let mut out = vec![Value::scalar(r.x[0])];
    if nargout >= 2 {
        out.push(Value::scalar(r.value));
    }
    Ok(out)
}

fn integral_fn(interp: &mut Interp, args: Vec<Value>, _n: usize) -> MlResult<Vec<Value>> {
    need(&args, 3, "integral")?;
    let f = args[0].clone();
    let a = arg_f64(&args, 1, "integral")?;
    let b = arg_f64(&args, 2, "integral")?;
    let cell = std::cell::RefCell::new(interp);
    let g = |x: f64| -> f64 { scalar_fn_bridge(&mut cell.borrow_mut(), &f, x) };
    ret_num(fiduwave_dsp::optim::integral(&g, a, b, 1e-10))
}

fn ode45_fn(interp: &mut Interp, args: Vec<Value>, nargout: usize) -> MlResult<Vec<Value>> {
    need(&args, 3, "ode45")?;
    let f = args[0].clone();
    let tspan = arg_vec(&args, 1, "ode45")?;
    let y0 = arg_vec(&args, 2, "ode45")?;
    let cell = std::cell::RefCell::new(interp);
    let rhs = |t: f64, y: &[f64]| -> Vec<f64> {
        let mut it = cell.borrow_mut();
        it.call_value1(&f, vec![Value::scalar(t), Value::col(y.to_vec())]).and_then(|v| v.to_vec()).unwrap_or_else(|_| vec![f64::NAN; y.len()])
    };
    let (t0, t1) = (tspan[0], *tspan.last().unwrap());
    let outputs = if tspan.len() > 2 { Some(tspan.as_slice()) } else { None };
    let (tt, yy) = fiduwave_dsp::optim::ode45(&rhs, t0, t1, &y0, 1e-3, 1e-6, outputs)?;
    let n = tt.len();
    let mut ym = Matrix::zeros(n, y0.len());
    for (i, row) in yy.iter().enumerate() {
        for (j, v) in row.iter().enumerate() {
            ym.set(i, j, *v);
        }
    }
    let _ = nargout;
    Ok(vec![Value::col(tt), Value::Num(ym)])
}

fn lsqcurvefit_fn(interp: &mut Interp, args: Vec<Value>, nargout: usize) -> MlResult<Vec<Value>> {
    need(&args, 4, "lsqcurvefit")?;
    let f = args[0].clone();
    let p0 = arg_vec(&args, 1, "lsqcurvefit")?;
    let xdata = args[2].clone();
    let ydata = arg_vec(&args, 3, "lsqcurvefit")?;
    let cell = std::cell::RefCell::new(interp);
    let obj = |p: &[f64]| -> f64 {
        let mut it = cell.borrow_mut();
        match it.call_value1(&f, vec![Value::row(p.to_vec()), xdata.clone()]).and_then(|v| v.to_vec()) {
            Ok(y) => y.iter().zip(&ydata).map(|(a, b)| (a - b).powi(2)).sum(),
            Err(_) => f64::NAN,
        }
    };
    let r = fiduwave_dsp::optim::nelder_mead(&obj, &p0, 1e-8, 1e-10, 400 * p0.len());
    let mut out = vec![Value::row(r.x)];
    if nargout >= 2 {
        out.push(Value::scalar(r.value));
    }
    Ok(out)
}

fn regress_fn(_: &mut Interp, args: Vec<Value>, nargout: usize) -> MlResult<Vec<Value>> {
    need(&args, 2, "regress")?;
    let y = arg_vec(&args, 0, "regress")?;
    let x = arg_mat(&args, 1, "regress")?;
    let columns: Vec<Vec<f64>> = (0..x.cols).map(|j| x.column(j)).collect();
    let m = fiduwave_dsp::regression::fit_linear(&columns, &y, false, None)?;
    let mut out = vec![Value::col(m.coefficients.clone())];
    if nargout >= 2 {
        out.push(Value::Num(Matrix::from_rows(&m.confidence_intervals.iter().map(|(a, b)| vec![*a, *b]).collect::<Vec<_>>())));
    }
    if nargout >= 3 {
        out.push(Value::col(m.residuals.clone()));
    }
    if nargout >= 4 {
        out.push(Value::empty());
    }
    if nargout >= 5 {
        out.push(Value::row(vec![m.r_squared, m.f_statistic, m.f_p_value, m.rmse * m.rmse]));
    }
    Ok(out)
}

fn fitlm_fn(_: &mut Interp, args: Vec<Value>, _n: usize) -> MlResult<Vec<Value>> {
    need(&args, 2, "fitlm")?;
    let x = arg_mat(&args, 0, "fitlm")?;
    let y = arg_vec(&args, 1, "fitlm")?;
    let columns: Vec<Vec<f64>> = if x.rows == 1 || x.cols == 1 { vec![x.re.clone()] } else { (0..x.cols).map(|j| x.column(j)).collect() };
    let m = fiduwave_dsp::regression::fit_linear(&columns, &y, true, None)?;
    let mut s = Struct::new();
    s.set(
        "Coefficients",
        Value::Num(Matrix::from_rows(
            &(0..m.coefficients.len()).map(|k| vec![m.coefficients[k], m.standard_errors[k], m.t_values[k], m.p_values[k]]).collect::<Vec<_>>(),
        )),
    );
    s.set(
        "CoefficientNames",
        Value::Cell(Cell::row(
            std::iter::once("(Intercept)".to_string()).chain((1..m.coefficients.len()).map(|k| format!("x{k}"))).map(Value::Str).collect(),
        )),
    );
    s.set(
        "Rsquared",
        Value::Struct({
            let mut r = Struct::new();
            r.set("Ordinary", Value::scalar(m.r_squared));
            r.set("Adjusted", Value::scalar(m.adjusted_r_squared));
            r
        }),
    );
    s.set("RMSE", Value::scalar(m.rmse));
    s.set("Fitted", Value::col(m.fitted.clone()));
    s.set("Residuals", Value::col(m.residuals.clone()));
    s.set("pValue", Value::scalar(m.f_p_value));
    s.set("AIC", Value::scalar(m.aic));
    s.set("BIC", Value::scalar(m.bic));
    ret(Value::Struct(s))
}

fn bootstrp_fn(interp: &mut Interp, args: Vec<Value>, _n: usize) -> MlResult<Vec<Value>> {
    need(&args, 3, "bootstrp")?;
    let nboot = arg_usize(&args, 0, "bootstrp")?;
    let f = args[1].clone();
    let data = arg_vec(&args, 2, "bootstrp")?;
    let n = data.len();
    let mut rows = Vec::with_capacity(nboot);
    for _ in 0..nboot {
        let sample: Vec<f64> = (0..n).map(|_| data[(interp.rng.uniform() * n as f64) as usize % n.max(1)]).collect();
        let v = interp.call_value1(&f, vec![Value::col(sample)])?;
        rows.push(v.to_vec()?);
    }
    ret(Value::Num(Matrix::from_rows(&rows)))
}

fn prctile_fn(_: &mut Interp, args: Vec<Value>, _n: usize, scale: f64) -> MlResult<Vec<Value>> {
    need(&args, 2, "prctile")?;
    let m = arg_mat(&args, 0, "prctile")?;
    let p = arg_vec(&args, 1, "prctile")?;
    let dim = match args.get(2) {
        Some(v) => Some(v.to_usize()?),
        None => None,
    };
    // MATLAB percentile definition: linear interpolation between the (i-0.5)/n points
    let one = |v: &[f64], pr: f64| -> f64 {
        let mut s: Vec<f64> = v.iter().copied().filter(|x| !x.is_nan()).collect();
        if s.is_empty() {
            return f64::NAN;
        }
        s.sort_by(|a, b| a.total_cmp(b));
        let n = s.len() as f64;
        let q = pr * scale / 100.0;
        let pos = q * n - 0.5;
        if pos <= 0.0 {
            return s[0];
        }
        if pos >= n - 1.0 {
            return s[s.len() - 1];
        }
        let lo = pos.floor() as usize;
        s[lo] + (s[lo + 1] - s[lo]) * (pos - lo as f64)
    };
    if m.is_vector() {
        let out: Vec<f64> = p.iter().map(|pr| one(&m.re, *pr)).collect();
        return ret(if m.rows == 1 { Value::row(out) } else { Value::col(out) });
    }
    let dim = dim.unwrap_or(1);
    let mut out = if dim == 1 { Matrix::zeros(p.len(), m.cols) } else { Matrix::zeros(m.rows, p.len()) };
    for (k, pr) in p.iter().enumerate() {
        let r = super::reduce(&m, Some(dim), |v| one(v, *pr));
        if dim == 1 {
            for j in 0..m.cols {
                out.set(k, j, r.re[j]);
            }
        } else {
            for i in 0..m.rows {
                out.set(i, k, r.re[i]);
            }
        }
    }
    ret(Value::Num(out))
}

fn corrcoef_fn(_: &mut Interp, args: Vec<Value>, nargout: usize) -> MlResult<Vec<Value>> {
    need(&args, 1, "corrcoef")?;
    let cols: Vec<Vec<f64>> = if args.len() >= 2 && !matches!(args[1], Value::Str(_)) {
        vec![arg_vec(&args, 0, "corrcoef")?, arg_vec(&args, 1, "corrcoef")?]
    } else {
        let m = arg_mat(&args, 0, "corrcoef")?;
        (0..m.cols).map(|j| m.column(j)).collect()
    };
    let k = cols.len();
    let mut r = Matrix::zeros(k, k);
    let mut p = Matrix::zeros(k, k);
    for i in 0..k {
        for j in 0..k {
            if i == j {
                r.set(i, j, 1.0);
                p.set(i, j, 1.0);
            } else {
                let c = stats::pearson(&cols[i], &cols[j]);
                r.set(i, j, c.r);
                p.set(i, j, c.p_value);
            }
        }
    }
    if nargout >= 2 { Ok(vec![Value::Num(r), Value::Num(p)]) } else { ret(Value::Num(r)) }
}

fn corr_fn(_: &mut Interp, args: Vec<Value>, nargout: usize) -> MlResult<Vec<Value>> {
    need(&args, 1, "corr")?;
    let kind = options(&args, 1)
        .into_iter()
        .find(|(k, _)| k == "type")
        .and_then(|(_, v)| v.as_str().map(|s| s.to_lowercase()))
        .unwrap_or_else(|| "pearson".into());
    let cols: Vec<Vec<f64>> = if args.len() >= 2 && !matches!(args[1], Value::Str(_)) {
        vec![arg_vec(&args, 0, "corr")?, arg_vec(&args, 1, "corr")?]
    } else {
        let m = arg_mat(&args, 0, "corr")?;
        (0..m.cols).map(|j| m.column(j)).collect()
    };
    let k = cols.len();
    let pair = |a: &[f64], b: &[f64]| -> (f64, f64) {
        match kind.as_str() {
            "spearman" => {
                let c = stats::spearman(a, b);
                (c.r, c.p_value)
            }
            "kendall" => hypothesis::kendall(a, b).map(|c| (c.r, c.p_value)).unwrap_or((f64::NAN, f64::NAN)),
            _ => {
                let c = stats::pearson(a, b);
                (c.r, c.p_value)
            }
        }
    };
    if k == 2 && args.len() >= 2 && !matches!(args[1], Value::Str(_)) {
        let (r, p) = pair(&cols[0], &cols[1]);
        return Ok(if nargout >= 2 { vec![Value::scalar(r), Value::scalar(p)] } else { vec![Value::scalar(r)] });
    }
    let mut r = Matrix::zeros(k, k);
    let mut p = Matrix::zeros(k, k);
    for i in 0..k {
        for j in 0..k {
            let (rv, pv) = if i == j { (1.0, 1.0) } else { pair(&cols[i], &cols[j]) };
            r.set(i, j, rv);
            p.set(i, j, pv);
        }
    }
    if nargout >= 2 { Ok(vec![Value::Num(r), Value::Num(p)]) } else { ret(Value::Num(r)) }
}

fn cov_fn(_: &mut Interp, args: Vec<Value>, _n: usize) -> MlResult<Vec<Value>> {
    need(&args, 1, "cov")?;
    let cols: Vec<Vec<f64>> = if args.len() >= 2 && args[1].numel() > 1 {
        vec![arg_vec(&args, 0, "cov")?, arg_vec(&args, 1, "cov")?]
    } else {
        let m = arg_mat(&args, 0, "cov")?;
        if m.is_vector() { vec![m.re.clone()] } else { (0..m.cols).map(|j| m.column(j)).collect() }
    };
    let k = cols.len();
    let mut c = Matrix::zeros(k, k);
    for i in 0..k {
        for j in 0..k {
            c.set(i, j, stats::covariance(&cols[i], &cols[j], 1));
        }
    }
    ret(Value::Num(c))
}

fn normalize_fn(_: &mut Interp, args: Vec<Value>, _n: usize) -> MlResult<Vec<Value>> {
    need(&args, 1, "normalize")?;
    let m = arg_mat(&args, 0, "normalize")?;
    let method = opt_str(&args, 1).unwrap_or_else(|| "zscore".into()).to_ascii_lowercase();
    let out = super::map_dim(&m, None, |v| match method.as_str() {
        "range" => {
            let (lo, hi) = (v.iter().cloned().fold(f64::INFINITY, f64::min), v.iter().cloned().fold(f64::NEG_INFINITY, f64::max));
            v.iter().map(|x| if hi > lo { (x - lo) / (hi - lo) } else { 0.0 }).collect()
        }
        "center" => {
            let mu = stats::mean(v);
            v.iter().map(|x| x - mu).collect()
        }
        "scale" => {
            let sd = stats::std(v, 1);
            v.iter().map(|x| if sd > 0.0 { x / sd } else { *x }).collect()
        }
        "norm" => {
            let n = v.iter().map(|x| x * x).sum::<f64>().sqrt();
            v.iter().map(|x| if n > 0.0 { x / n } else { *x }).collect()
        }
        "medianiqr" => {
            let med = stats::median(v);
            let iqr = stats::iqr(v);
            v.iter().map(|x| if iqr > 0.0 { (x - med) / iqr } else { x - med }).collect()
        }
        _ => stats::zscore(v),
    });
    ret(Value::Num(out))
}

fn ttest_fn(_: &mut Interp, args: Vec<Value>, nargout: usize, two_sample: bool) -> MlResult<Vec<Value>> {
    need(&args, 1, "ttest")?;
    let x = arg_vec(&args, 0, "ttest")?;
    let alpha = alpha_of(&args, 1);
    let r = if two_sample {
        let y = arg_vec(&args, 1, "ttest2")?;
        let equal = !options(&args, 2).iter().any(|(k, v)| k == "vartype" && v.as_str().map(|s| s.eq_ignore_ascii_case("unequal")).unwrap_or(false));
        stats::ttest_ind(&x, &y, equal)?
    } else {
        match args.get(1) {
            Some(Value::Num(m)) if m.numel() == x.len() && x.len() > 1 => stats::ttest_paired(&x, &m.re)?,
            Some(Value::Num(m)) if m.numel() == 1 => stats::ttest_1samp(&x, m.re[0])?,
            _ => stats::ttest_1samp(&x, 0.0)?,
        }
    };
    Ok(test_outputs(r, nargout, alpha))
}

pub fn register(t: &mut Vec<Builtin>) {
    // ---- descriptive
    reg!(t, "prctile", "prctile(x, p), prctile(x, p, dim)", "Percentiles (MATLAB definition).", "statistics", |i, a, n| prctile_fn(i, a, n, 1.0));
    reg!(t, "quantile", "quantile(x, q)", "Quantiles for probabilities 0..1.", "statistics", |i, a, n| prctile_fn(i, a, n, 100.0));
    reg!(t, "iqr", "iqr(x)", "Interquartile range.", "statistics", |_, args, _| {
        let m = arg_mat(&args, 0, "iqr")?;
        let d = dim_arg(&args, 1)?;
        ret(Value::Num(apply_reduction(&m, &d, stats::iqr)))
    });
    reg!(t, "mad", "mad(x), mad(x, 1)", "Mean absolute deviation (median absolute deviation with flag 1).", "statistics", |_, args, _| {
        let m = arg_mat(&args, 0, "mad")?;
        let flag = opt_f64(&args, 1, 0.0)?;
        let d = dim_arg(&args, 2)?;
        ret(Value::Num(apply_reduction(&m, &d, move |v| {
            if flag == 1.0 {
                stats::mad(v)
            } else {
                let mu = stats::mean(v);
                v.iter().map(|x| (x - mu).abs()).sum::<f64>() / v.len().max(1) as f64
            }
        })))
    });
    reg!(t, "skewness", "skewness(x)", "Skewness (biased, as MATLAB's default).", "statistics", |_, args, _| {
        let m = arg_mat(&args, 0, "skewness")?;
        let d = dim_arg(&args, 2)?;
        ret(Value::Num(apply_reduction(&m, &d, stats::skewness)))
    });
    reg!(t, "kurtosis", "kurtosis(x)", "Kurtosis (biased; 3 for a normal distribution).", "statistics", |_, args, _| {
        let m = arg_mat(&args, 0, "kurtosis")?;
        let d = dim_arg(&args, 2)?;
        ret(Value::Num(apply_reduction(&m, &d, |v| stats::kurtosis(v) + 3.0)))
    });
    reg!(t, "zscore", "zscore(x)", "Standardise to zero mean and unit standard deviation.", "statistics", |_, args, _| {
        let m = arg_mat(&args, 0, "zscore")?;
        ret(Value::Num(super::map_dim(&m, None, stats::zscore)))
    });
    reg!(
        t,
        "normalize",
        "normalize(x), normalize(x, 'range'|'center'|'scale'|'norm'|'medianiqr')",
        "Normalise data (z-score by default).",
        "statistics",
        normalize_fn
    );
    reg!(t, "rescale", "rescale(x), rescale(x, a, b)", "Scale into [0, 1] or [a, b].", "statistics", |_, args, _| {
        let m = arg_mat(&args, 0, "rescale")?;
        let a = opt_f64(&args, 1, 0.0)?;
        let b = opt_f64(&args, 2, 1.0)?;
        let (lo, hi) = (m.re.iter().cloned().fold(f64::INFINITY, f64::min), m.re.iter().cloned().fold(f64::NEG_INFINITY, f64::max));
        ret(Value::Num(m.map(move |x| if hi > lo { a + (b - a) * (x - lo) / (hi - lo) } else { a })))
    });
    reg!(t, "corrcoef", "R = corrcoef(x, y), [R, P] = corrcoef(X)", "Correlation coefficients.", "statistics", corrcoef_fn);
    reg!(t, "corr", "corr(x, y), corr(X, 'Type', 'Spearman'|'Kendall')", "Linear or rank correlation.", "statistics", corr_fn);
    reg!(t, "cov", "cov(x), cov(x, y), cov(X)", "Covariance.", "statistics", cov_fn);
    reg!(t, "geomean", "geomean(x)", "Geometric mean.", "statistics", |_, args, _| {
        let m = arg_mat(&args, 0, "geomean")?;
        ret(Value::Num(super::reduce(&m, None, fiduwave_dsp::distributions::geomean)))
    });
    reg!(t, "harmmean", "harmmean(x)", "Harmonic mean.", "statistics", |_, args, _| {
        let m = arg_mat(&args, 0, "harmmean")?;
        ret(Value::Num(super::reduce(&m, None, fiduwave_dsp::distributions::harmmean)))
    });
    reg!(t, "trimmean", "trimmean(x, percent)", "Mean after removing the extreme percent of values.", "statistics", |_, args, _| {
        let m = arg_mat(&args, 0, "trimmean")?;
        let p = arg_f64(&args, 1, "trimmean")?;
        ret(Value::Num(super::reduce(&m, None, move |v| fiduwave_dsp::distributions::trimmean(v, p))))
    });
    reg!(t, "moment", "moment(x, k)", "Central moment of order k.", "statistics", |_, args, _| {
        let m = arg_mat(&args, 0, "moment")?;
        let k = arg_usize(&args, 1, "moment")? as u32;
        ret(Value::Num(super::reduce(&m, None, move |v| fiduwave_dsp::distributions::moment(v, k))))
    });
    reg!(t, "tabulate", "tabulate(x)", "Value, count and percentage of each distinct value.", "statistics", |_, args, _| {
        let x = arg_vec(&args, 0, "tabulate")?;
        let tab = fiduwave_dsp::distributions::tabulate(&x);
        ret(Value::Num(Matrix::from_rows(&tab.iter().map(|(v, c, p)| vec![*v, *c as f64, *p]).collect::<Vec<_>>())))
    });
    reg!(
        t,
        "isoutlier",
        "isoutlier(x), isoutlier(x, 'median'|'mean'|'quartiles')",
        "True for outliers (scaled MAD by default).",
        "statistics",
        |_, args, _| {
            let m = arg_mat(&args, 0, "isoutlier")?;
            let method = opt_str(&args, 1).unwrap_or_else(|| "median".into());
            let flags: Vec<bool> = match method.as_str() {
                "mean" => {
                    let mu = stats::mean(&m.re);
                    let sd = stats::std(&m.re, 1);
                    m.re.iter().map(|x| (x - mu).abs() > 3.0 * sd).collect()
                }
                "quartiles" => {
                    let idx = stats::outliers_iqr(&m.re, 1.5);
                    (0..m.numel()).map(|k| idx.contains(&k)).collect()
                }
                _ => {
                    let z = stats::robust_zscore(&m.re);
                    z.iter().map(|v| v.abs() > 3.0).collect()
                }
            };
            ret(Value::Num(Matrix::logical_from(m.rows, m.cols, flags)))
        }
    );
    reg!(t, "rmoutliers", "rmoutliers(x)", "Remove outliers (scaled MAD).", "statistics", |_, args, _| {
        let x = arg_vec(&args, 0, "rmoutliers")?;
        let z = stats::robust_zscore(&x);
        let kept: Vec<f64> = x.iter().zip(&z).filter(|(_, zz)| zz.abs() <= 3.0).map(|(v, _)| *v).collect();
        ret(args[0].same_orientation(kept))
    });
    reg!(
        t,
        "filloutliers",
        "filloutliers(x, 'linear'|'center'|'clip')",
        "Replace outliers (linear interpolation by default).",
        "statistics",
        |_, args, _| {
            let x = arg_vec(&args, 0, "filloutliers")?;
            let method = opt_str(&args, 1).unwrap_or_else(|| "linear".into());
            let z = stats::robust_zscore(&x);
            let (med, _) = (stats::median(&x), 0.0);
            let mut out = x.clone();
            let mut xs = Vec::new();
            let mut ys = Vec::new();
            for (k, v) in x.iter().enumerate() {
                if z[k].abs() <= 3.0 {
                    xs.push(k as f64);
                    ys.push(*v);
                }
            }
            for (k, v) in out.iter_mut().enumerate() {
                if z[k].abs() > 3.0 {
                    *v = match method.as_str() {
                        "center" => med,
                        "clip" => {
                            let s: Vec<f64> = x.iter().copied().filter(|y| !y.is_nan()).collect();
                            let mut sorted = s.clone();
                            sorted.sort_by(|a, b| a.total_cmp(b));
                            if z[k] > 0.0 { *sorted.last().unwrap_or(v) } else { *sorted.first().unwrap_or(v) }
                        }
                        _ => fiduwave_dsp::interp::linear(&xs, &ys, &[k as f64]).map(|r| r[0]).unwrap_or(med),
                    };
                }
            }
            ret(args[0].same_orientation(out))
        }
    );
    reg!(
        t,
        "fillmissing",
        "fillmissing(x, 'linear'|'previous'|'next'|'nearest'|'constant', v)",
        "Replace NaN values.",
        "statistics",
        |_, args, _| {
            let x = arg_vec(&args, 0, "fillmissing")?;
            let method = opt_str(&args, 1).unwrap_or_else(|| "linear".into());
            let c = opt_f64(&args, 2, 0.0)?;
            let known: Vec<(f64, f64)> = x.iter().enumerate().filter(|(_, v)| !v.is_nan()).map(|(k, v)| (k as f64, *v)).collect();
            let (xs, ys): (Vec<f64>, Vec<f64>) = known.iter().cloned().unzip();
            let mut out = x.clone();
            for (k, v) in out.iter_mut().enumerate() {
                if v.is_nan() {
                    *v = match method.as_str() {
                        "constant" => c,
                        "previous" => known.iter().rev().find(|(i, _)| *i < k as f64).map(|(_, y)| *y).unwrap_or(f64::NAN),
                        "next" => known.iter().find(|(i, _)| *i > k as f64).map(|(_, y)| *y).unwrap_or(f64::NAN),
                        "nearest" => {
                            known.iter().min_by(|a, b| (a.0 - k as f64).abs().total_cmp(&(b.0 - k as f64).abs())).map(|(_, y)| *y).unwrap_or(f64::NAN)
                        }
                        _ => {
                            if xs.len() >= 2 {
                                fiduwave_dsp::interp::linear(&xs, &ys, &[k as f64]).map(|r| r[0]).unwrap_or(f64::NAN)
                            } else {
                                f64::NAN
                            }
                        }
                    };
                }
            }
            ret(args[0].same_orientation(out))
        }
    );
    reg!(t, "ksdensity", "[f, xi] = ksdensity(x), ksdensity(x, xi)", "Kernel density estimate.", "statistics", |_, args, nargout| {
        let x = arg_vec(&args, 0, "ksdensity")?;
        let (_, h) = fiduwave_dsp::distributions::ksdensity(&x, &[], None)?;
        let grid = match args.get(1) {
            Some(v) if v.numel() > 0 => v.to_vec()?,
            _ => fiduwave_dsp::distributions::density_grid(&x, h, 100),
        };
        let (f, _) = fiduwave_dsp::distributions::ksdensity(&x, &grid, None)?;
        let mut out = vec![Value::col(f)];
        if nargout >= 2 {
            out.push(Value::col(grid));
        }
        Ok(out)
    });
    reg!(t, "histogram_counts", "histogram_counts(x, nbins)", "Bin counts and edges (see histcounts).", "statistics", |_, args, _| {
        let x = arg_vec(&args, 0, "histogram_counts")?;
        let n = opt_usize(&args, 1, 10)?;
        let (edges, counts) = fiduwave_dsp::distributions::histcounts(&x, n, "count");
        Ok(vec![Value::row(counts), Value::row(edges)])
    });
    reg!(t, "bootstrp", "bootstrp(nboot, @fun, data)", "Bootstrap statistics (one row per resample).", "statistics", bootstrp_fn);
    reg!(
        t,
        "fitdist",
        "pd = fitdist(x, 'Normal'|'Lognormal'|'Exponential'|'Gamma'|'Weibull'|...)",
        "Fit a distribution (a struct with the parameters, mean and variance).",
        "statistics",
        |_, args, _| {
            let x = arg_vec(&args, 0, "fitdist")?;
            let family = opt_str(&args, 1).unwrap_or_else(|| "normal".into()).to_ascii_lowercase();
            let d = Distribution::fit(&family, &x)?;
            let mut s = Struct::new();
            s.set("DistributionName", Value::Str(d.family().to_string()));
            for (k, v) in d.parameters() {
                s.set(k, Value::scalar(v));
            }
            s.set("mean", Value::scalar(d.mean()));
            s.set("var", Value::scalar(d.variance()));
            let (aic, bic) = d.information_criteria(&x);
            s.set("AIC", Value::scalar(aic));
            s.set("BIC", Value::scalar(bic));
            ret(Value::Struct(s))
        }
    );

    // ---- distributions
    for (dist, help) in [
        ("norm", "normal"),
        ("logn", "lognormal"),
        ("exp", "exponential"),
        ("gam", "gamma"),
        ("wbl", "Weibull"),
        ("beta", "beta"),
        ("poiss", "Poisson"),
        ("unif", "uniform"),
        ("rayl", "Rayleigh"),
        ("bino", "binomial"),
    ] {
        for what in ["pdf", "cdf", "inv", "rnd"] {
            let name: &'static str = Box::leak(format!("{dist}{what}").into_boxed_str());
            let sig: &'static str = Box::leak(format!("{dist}{what}(x, params...)").into_boxed_str());
            let help_text: &'static str = Box::leak(
                format!(
                    "{} of the {help} distribution.",
                    match what {
                        "pdf" => "Density",
                        "cdf" => "Cumulative probability",
                        "inv" => "Inverse cumulative probability",
                        _ => "Random numbers",
                    }
                )
                .into_boxed_str(),
            );
            let func: super::BuiltinFn = match (dist, what) {
                ("norm", "pdf") => |i, a, _| dist_fn(i, a, "norm", "pdf"),
                ("norm", "cdf") => |i, a, _| dist_fn(i, a, "norm", "cdf"),
                ("norm", "inv") => |i, a, _| dist_fn(i, a, "norm", "inv"),
                ("norm", "rnd") => |i, a, _| dist_fn(i, a, "norm", "rnd"),
                ("logn", "pdf") => |i, a, _| dist_fn(i, a, "logn", "pdf"),
                ("logn", "cdf") => |i, a, _| dist_fn(i, a, "logn", "cdf"),
                ("logn", "inv") => |i, a, _| dist_fn(i, a, "logn", "inv"),
                ("logn", "rnd") => |i, a, _| dist_fn(i, a, "logn", "rnd"),
                ("exp", "pdf") => |i, a, _| dist_fn(i, a, "exp", "pdf"),
                ("exp", "cdf") => |i, a, _| dist_fn(i, a, "exp", "cdf"),
                ("exp", "inv") => |i, a, _| dist_fn(i, a, "exp", "inv"),
                ("exp", "rnd") => |i, a, _| dist_fn(i, a, "exp", "rnd"),
                ("gam", "pdf") => |i, a, _| dist_fn(i, a, "gam", "pdf"),
                ("gam", "cdf") => |i, a, _| dist_fn(i, a, "gam", "cdf"),
                ("gam", "inv") => |i, a, _| dist_fn(i, a, "gam", "inv"),
                ("gam", "rnd") => |i, a, _| dist_fn(i, a, "gam", "rnd"),
                ("wbl", "pdf") => |i, a, _| dist_fn(i, a, "wbl", "pdf"),
                ("wbl", "cdf") => |i, a, _| dist_fn(i, a, "wbl", "cdf"),
                ("wbl", "inv") => |i, a, _| dist_fn(i, a, "wbl", "inv"),
                ("wbl", "rnd") => |i, a, _| dist_fn(i, a, "wbl", "rnd"),
                ("beta", "pdf") => |i, a, _| dist_fn(i, a, "beta", "pdf"),
                ("beta", "cdf") => |i, a, _| dist_fn(i, a, "beta", "cdf"),
                ("beta", "inv") => |i, a, _| dist_fn(i, a, "beta", "inv"),
                ("beta", "rnd") => |i, a, _| dist_fn(i, a, "beta", "rnd"),
                ("poiss", "pdf") => |i, a, _| dist_fn(i, a, "poiss", "pdf"),
                ("poiss", "cdf") => |i, a, _| dist_fn(i, a, "poiss", "cdf"),
                ("poiss", "inv") => |i, a, _| dist_fn(i, a, "poiss", "inv"),
                ("poiss", "rnd") => |i, a, _| dist_fn(i, a, "poiss", "rnd"),
                ("unif", "pdf") => |i, a, _| dist_fn(i, a, "unif", "pdf"),
                ("unif", "cdf") => |i, a, _| dist_fn(i, a, "unif", "cdf"),
                ("unif", "inv") => |i, a, _| dist_fn(i, a, "unif", "inv"),
                ("unif", "rnd") => |i, a, _| dist_fn(i, a, "unif", "rnd"),
                ("rayl", "pdf") => |i, a, _| dist_fn(i, a, "rayl", "pdf"),
                ("rayl", "cdf") => |i, a, _| dist_fn(i, a, "rayl", "cdf"),
                ("rayl", "inv") => |i, a, _| dist_fn(i, a, "rayl", "inv"),
                ("rayl", "rnd") => |i, a, _| dist_fn(i, a, "rayl", "rnd"),
                ("bino", "pdf") => |i, a, _| dist_fn(i, a, "bino", "pdf"),
                ("bino", "cdf") => |i, a, _| dist_fn(i, a, "bino", "cdf"),
                ("bino", "inv") => |i, a, _| dist_fn(i, a, "bino", "inv"),
                _ => |i, a, _| dist_fn(i, a, "bino", "rnd"),
            };
            t.push(Builtin { name, func, signature: sig, help: help_text, category: "distributions" });
        }
    }
    reg!(t, "tpdf", "tpdf(x, nu)", "Student t density.", "distributions", |_, args, _| {
        let x = arg_mat(&args, 0, "tpdf")?;
        let nu = arg_f64(&args, 1, "tpdf")?;
        ret(Value::Num(x.map(move |v| {
            let c = (stats::ln_gamma((nu + 1.0) / 2.0) - stats::ln_gamma(nu / 2.0)).exp() / (nu * std::f64::consts::PI).sqrt();
            c * (1.0 + v * v / nu).powf(-(nu + 1.0) / 2.0)
        })))
    });
    reg!(t, "tcdf", "tcdf(x, nu)", "Student t cumulative probability.", "distributions", |_, args, _| {
        let x = arg_mat(&args, 0, "tcdf")?;
        let nu = arg_f64(&args, 1, "tcdf")?;
        ret(Value::Num(x.map(move |v| stats::t_cdf(v, nu))))
    });
    reg!(t, "tinv", "tinv(p, nu)", "Student t inverse cumulative probability.", "distributions", |_, args, _| {
        let p = arg_mat(&args, 0, "tinv")?;
        let nu = arg_f64(&args, 1, "tinv")?;
        ret(Value::Num(p.map(move |v| stats::t_ppf(v, nu))))
    });
    reg!(t, "chi2cdf", "chi2cdf(x, nu)", "Chi-square cumulative probability.", "distributions", |_, args, _| {
        let x = arg_mat(&args, 0, "chi2cdf")?;
        let nu = arg_f64(&args, 1, "chi2cdf")?;
        ret(Value::Num(x.map(move |v| stats::chi2_cdf(v, nu))))
    });
    reg!(t, "chi2pdf", "chi2pdf(x, nu)", "Chi-square density.", "distributions", |_, args, _| {
        let x = arg_mat(&args, 0, "chi2pdf")?;
        let nu = arg_f64(&args, 1, "chi2pdf")?;
        let d = Distribution::Gamma { a: nu / 2.0, b: 2.0 };
        ret(Value::Num(x.map(move |v| d.pdf(v))))
    });
    reg!(t, "chi2inv", "chi2inv(p, nu)", "Chi-square inverse cumulative probability.", "distributions", |_, args, _| {
        let p = arg_mat(&args, 0, "chi2inv")?;
        let nu = arg_f64(&args, 1, "chi2inv")?;
        let d = Distribution::Gamma { a: nu / 2.0, b: 2.0 };
        ret(Value::Num(p.map(move |v| d.icdf(v))))
    });
    reg!(t, "fcdf", "fcdf(x, d1, d2)", "F cumulative probability.", "distributions", |_, args, _| {
        let x = arg_mat(&args, 0, "fcdf")?;
        let d1 = arg_f64(&args, 1, "fcdf")?;
        let d2 = arg_f64(&args, 2, "fcdf")?;
        ret(Value::Num(x.map(move |v| stats::f_cdf(v, d1, d2))))
    });
    reg!(t, "finv", "finv(p, d1, d2)", "F inverse cumulative probability (by bisection).", "distributions", |_, args, _| {
        let p = arg_mat(&args, 0, "finv")?;
        let d1 = arg_f64(&args, 1, "finv")?;
        let d2 = arg_f64(&args, 2, "finv")?;
        ret(Value::Num(p.map(move |pv| {
            let (mut lo, mut hi) = (0.0, 1e6);
            for _ in 0..200 {
                let mid = 0.5 * (lo + hi);
                if stats::f_cdf(mid, d1, d2) < pv { lo = mid } else { hi = mid }
            }
            0.5 * (lo + hi)
        })))
    });
    reg!(t, "normfit", "[mu, sigma] = normfit(x)", "Normal distribution fit.", "distributions", |_, args, _| {
        let x = arg_vec(&args, 0, "normfit")?;
        Ok(vec![Value::scalar(stats::mean(&x)), Value::scalar(stats::std(&x, 1))])
    });
    reg!(t, "expfit", "mu = expfit(x)", "Exponential distribution fit.", "distributions", |_, args, _| {
        let x = arg_vec(&args, 0, "expfit")?;
        ret_num(stats::mean(&x))
    });
    reg!(t, "mle", "params = mle(x, 'distribution', 'name')", "Maximum-likelihood fit of a named distribution.", "distributions", |_, args, _| {
        let x = arg_vec(&args, 0, "mle")?;
        let family = options(&args, 1)
            .into_iter()
            .find(|(k, _)| k == "distribution")
            .and_then(|(_, v)| v.as_str().map(|s| s.to_lowercase()))
            .unwrap_or_else(|| "normal".into());
        let d = Distribution::fit(&family, &x)?;
        ret(Value::row(d.parameters().iter().map(|(_, v)| *v).collect()))
    });
    reg!(t, "mvnrnd", "mvnrnd(mu, Sigma, n)", "Multivariate normal random rows.", "distributions", |interp, args, _| {
        let mu = arg_vec(&args, 0, "mvnrnd")?;
        let cov = arg_mat(&args, 1, "mvnrnd")?;
        let n = opt_usize(&args, 2, 1)?;
        let rows = fiduwave_dsp::distributions::mvnrnd(&mu, &fiduwave_dsp::linalg::Mat::from_rows(&cov.to_rows()), n, interp.rng.next_u64())?;
        ret(Value::Num(Matrix::from_rows(&rows)))
    });

    // ---- hypothesis tests
    reg!(t, "ttest", "[h, p, ci, stats] = ttest(x), ttest(x, m), ttest(x, y)", "One-sample or paired t-test.", "tests", |i, a, n| ttest_fn(
        i, a, n, false
    ));
    reg!(t, "ttest2", "[h, p, ci, stats] = ttest2(x, y, 'Vartype', 'unequal')", "Two-sample t-test.", "tests", |i, a, n| ttest_fn(i, a, n, true));
    reg!(t, "ranksum", "[p, h, stats] = ranksum(x, y)", "Wilcoxon rank-sum (Mann-Whitney) test.", "tests", |_, args, nargout| {
        let x = arg_vec(&args, 0, "ranksum")?;
        let y = arg_vec(&args, 1, "ranksum")?;
        let r = stats::mann_whitney_u(&x, &y)?;
        let mut out = vec![Value::scalar(r.p_value)];
        if nargout >= 2 {
            out.push(Value::logical(r.p_value < 0.05));
        }
        if nargout >= 3 {
            out.push(test_struct(&r));
        }
        Ok(out)
    });
    reg!(t, "signrank", "[p, h, stats] = signrank(x), signrank(x, y)", "Wilcoxon signed-rank test.", "tests", |_, args, nargout| {
        let x = arg_vec(&args, 0, "signrank")?;
        let y = match args.get(1) {
            Some(Value::Num(m)) if m.numel() == x.len() => m.re.clone(),
            _ => vec![0.0; x.len()],
        };
        let r = stats::wilcoxon(&x, &y)?;
        let mut out = vec![Value::scalar(r.p_value)];
        if nargout >= 2 {
            out.push(Value::logical(r.p_value < 0.05));
        }
        if nargout >= 3 {
            out.push(test_struct(&r));
        }
        Ok(out)
    });
    reg!(t, "signtest", "[p, h] = signtest(x, y)", "Sign test.", "tests", |_, args, nargout| {
        let x = arg_vec(&args, 0, "signtest")?;
        let y = match args.get(1) {
            Some(Value::Num(m)) if m.numel() == x.len() => Some(m.re.clone()),
            _ => None,
        };
        let r = hypothesis::signtest(&x, y.as_deref(), 0.0)?;
        let mut out = vec![Value::scalar(r.p_value)];
        if nargout >= 2 {
            out.push(Value::logical(r.p_value < 0.05));
        }
        Ok(out)
    });
    reg!(
        t,
        "anova1",
        "[p, tbl, stats] = anova1(y), anova1(y, group)",
        "One-way analysis of variance (groups as columns or by label).",
        "tests",
        |_, args, nargout| {
            let groups = groups_of(&args, "anova1")?;
            let refs: Vec<&[f64]> = groups.iter().map(|g| g.as_slice()).collect();
            let r = stats::anova_oneway(&refs)?;
            let mut out = vec![Value::scalar(r.p_value)];
            if nargout >= 2 {
                out.push(Value::Cell(Cell::row(vec![Value::str("F"), Value::scalar(r.statistic), Value::str("df"), Value::scalar(r.df)])));
            }
            if nargout >= 3 {
                out.push(test_struct(&r));
            }
            Ok(out)
        }
    );
    reg!(t, "kruskalwallis", "[p, tbl, stats] = kruskalwallis(y), kruskalwallis(y, group)", "Kruskal-Wallis test.", "tests", |_, args, nargout| {
        let groups = groups_of(&args, "kruskalwallis")?;
        let refs: Vec<&[f64]> = groups.iter().map(|g| g.as_slice()).collect();
        let r = stats::kruskal(&refs)?;
        let mut out = vec![Value::scalar(r.p_value)];
        if nargout >= 2 {
            out.push(Value::Cell(Cell::row(vec![Value::str("H"), Value::scalar(r.statistic)])));
        }
        if nargout >= 3 {
            out.push(test_struct(&r));
        }
        Ok(out)
    });
    reg!(t, "friedman", "[p, tbl, stats] = friedman(X)", "Friedman test (rows are blocks).", "tests", |_, args, nargout| {
        let m = arg_mat(&args, 0, "friedman")?;
        let r = hypothesis::friedman(&m.to_rows())?;
        let mut out = vec![Value::scalar(r.p_value)];
        if nargout >= 2 {
            out.push(Value::Cell(Cell::row(vec![Value::str("chi2"), Value::scalar(r.statistic)])));
        }
        if nargout >= 3 {
            out.push(test_struct(&r));
        }
        Ok(out)
    });
    reg!(t, "kstest", "[h, p] = kstest(x)", "One-sample Kolmogorov-Smirnov test against the standard normal.", "tests", |_, args, nargout| {
        let x = arg_vec(&args, 0, "kstest")?;
        let r = hypothesis::kstest(&x, &Distribution::Normal { mu: 0.0, sigma: 1.0 })?;
        Ok(test_outputs(r, nargout.max(2), 0.05))
    });
    reg!(t, "kstest2", "[h, p] = kstest2(x, y)", "Two-sample Kolmogorov-Smirnov test.", "tests", |_, args, nargout| {
        let x = arg_vec(&args, 0, "kstest2")?;
        let y = arg_vec(&args, 1, "kstest2")?;
        let r = hypothesis::kstest2(&x, &y)?;
        Ok(test_outputs(r, nargout.max(2), 0.05))
    });
    reg!(t, "lillietest", "[h, p] = lillietest(x)", "Lilliefors normality test.", "tests", |_, args, nargout| {
        let x = arg_vec(&args, 0, "lillietest")?;
        let r = hypothesis::lillietest(&x)?;
        Ok(test_outputs(r, nargout.max(2), 0.05))
    });
    reg!(t, "jbtest", "[h, p] = jbtest(x)", "Jarque-Bera normality test.", "tests", |_, args, nargout| {
        let x = arg_vec(&args, 0, "jbtest")?;
        let r = hypothesis::jbtest(&x)?;
        Ok(test_outputs(r, nargout.max(2), 0.05))
    });
    reg!(t, "adtest", "[h, p] = adtest(x)", "Anderson-Darling normality test.", "tests", |_, args, nargout| {
        let x = arg_vec(&args, 0, "adtest")?;
        let r = hypothesis::adtest(&x)?;
        Ok(test_outputs(r, nargout.max(2), 0.05))
    });
    reg!(t, "swtest", "[h, p] = swtest(x)", "Shapiro-Wilk style normality test (D'Agostino omnibus).", "tests", |_, args, nargout| {
        let x = arg_vec(&args, 0, "swtest")?;
        let r = stats::normaltest(&x)?;
        Ok(test_outputs(r, nargout.max(2), 0.05))
    });
    reg!(t, "vartest2", "[h, p] = vartest2(x, y)", "Two-sample F-test for equal variances.", "tests", |_, args, nargout| {
        let x = arg_vec(&args, 0, "vartest2")?;
        let y = arg_vec(&args, 1, "vartest2")?;
        let r = hypothesis::vartest2(&x, &y)?;
        Ok(test_outputs(r, nargout.max(2), 0.05))
    });
    reg!(t, "ztest", "[h, p] = ztest(x, m, sigma)", "z-test.", "tests", |_, args, nargout| {
        let x = arg_vec(&args, 0, "ztest")?;
        let m = opt_f64(&args, 1, 0.0)?;
        let s = opt_f64(&args, 2, 1.0)?;
        let r = hypothesis::ztest(&x, m, s)?;
        Ok(test_outputs(r, nargout.max(2), 0.05))
    });
    reg!(t, "chi2gof", "[h, p] = chi2gof(x)", "Chi-square goodness of fit to a fitted normal.", "tests", |_, args, nargout| {
        let x = arg_vec(&args, 0, "chi2gof")?;
        let d = Distribution::fit("normal", &x)?;
        let bins = fiduwave_dsp::distributions::bin_count(&x, "sturges").max(4);
        let (edges, counts) = stats::histogram(&x, bins, None);
        let expected = hypothesis::expected_counts(&edges, &d, x.len());
        let observed: Vec<f64> = counts.iter().map(|c| *c as f64).collect();
        let r = hypothesis::chi2gof(&observed, &expected, 2)?;
        Ok(test_outputs(r, nargout.max(2), 0.05))
    });
    reg!(t, "crosstab", "[tbl, chi2, p] = crosstab(a, b)", "Contingency table and chi-square test.", "tests", |_, args, _| {
        let a = arg_vec(&args, 0, "crosstab")?;
        let b = arg_vec(&args, 1, "crosstab")?;
        let (_, _, table, r) = hypothesis::crosstab(&a, &b)?;
        Ok(vec![Value::Num(Matrix::from_rows(&table)), Value::scalar(r.statistic), Value::scalar(r.p_value)])
    });
    reg!(t, "fishertest", "[h, p] = fishertest([a b; c d])", "Fisher's exact test on a 2x2 table.", "tests", |_, args, nargout| {
        let m = arg_mat(&args, 0, "fishertest")?;
        if m.numel() != 4 {
            return Err(MlError::msg("fishertest needs a 2x2 table."));
        }
        let r = hypothesis::fishertest(m.get(0, 0), m.get(0, 1), m.get(1, 0), m.get(1, 1))?;
        Ok(test_outputs(r, nargout.max(2), 0.05))
    });
    reg!(
        t,
        "multcompare",
        "multcompare(groups)",
        "Tukey-Kramer pairwise comparisons (rows: group a, group b, difference, lower, upper, p).",
        "tests",
        |_, args, _| {
            let groups = groups_of(&args, "multcompare")?;
            let refs: Vec<&[f64]> = groups.iter().map(|g| g.as_slice()).collect();
            let comps = hypothesis::tukey_hsd(&refs, 0.05)?;
            ret(Value::Num(Matrix::from_rows(
                &comps
                    .iter()
                    .map(|c| vec![c.group_a as f64 + 1.0, c.group_b as f64 + 1.0, c.difference, c.lower, c.upper, c.p_value])
                    .collect::<Vec<_>>(),
            )))
        }
    );
    reg!(t, "mafdr", "mafdr(p, 'BHFDR', true)", "Benjamini-Hochberg adjusted p-values.", "tests", |_, args, _| {
        let p = arg_vec(&args, 0, "mafdr")?;
        ret(args[0].same_orientation(stats::adjust_p(&p, stats::Correction::Fdr)))
    });
    reg!(t, "bonferroni", "bonferroni(p)", "Bonferroni adjusted p-values.", "tests", |_, args, _| {
        let p = arg_vec(&args, 0, "bonferroni")?;
        ret(args[0].same_orientation(stats::adjust_p(&p, stats::Correction::Bonferroni)))
    });
    reg!(t, "sampsizepwr", "n = sampsizepwr('t', [mu0 sigma], mu1, power)", "Sample size for a t-test.", "tests", |_, args, _| {
        let p0 = arg_vec(&args, 1, "sampsizepwr")?;
        let mu1 = arg_f64(&args, 2, "sampsizepwr")?;
        let power = opt_f64(&args, 3, 0.8)?;
        let d = ((mu1 - p0[0]) / p0.get(1).copied().unwrap_or(1.0)).abs().max(1e-6);
        ret_num(hypothesis::t_test_sample_size(d, 0.05, power, true) as f64)
    });
    reg!(t, "meanEffectSize", "meanEffectSize(x, y)", "Cohen's d between two samples.", "tests", |_, args, _| {
        let x = arg_vec(&args, 0, "meanEffectSize")?;
        let y = arg_vec(&args, 1, "meanEffectSize")?;
        let e = hypothesis::effect_sizes(&x, &y)?;
        ret_num(e.cohen_d)
    });

    // ---- regression, fitting, optimisation, integration
    reg!(
        t,
        "regress",
        "[b, bint, r, rint, stats] = regress(y, X)",
        "Multiple linear regression (no intercept unless X has a column of ones).",
        "regression",
        regress_fn
    );
    reg!(
        t,
        "fitlm",
        "mdl = fitlm(X, y)",
        "Linear model with intercept (a struct with Coefficients, Rsquared, Residuals, ...).",
        "regression",
        fitlm_fn
    );
    reg!(
        t,
        "robustfit",
        "b = robustfit(X, y)",
        "Robust regression (bisquare); the first coefficient is the intercept.",
        "regression",
        |_, args, _| {
            let x = arg_mat(&args, 0, "robustfit")?;
            let y = arg_vec(&args, 1, "robustfit")?;
            let columns: Vec<Vec<f64>> = if x.is_vector() { vec![x.re.clone()] } else { (0..x.cols).map(|j| x.column(j)).collect() };
            let (m, _) = fiduwave_dsp::regression::robustfit(&columns, &y, true, 4.685)?;
            ret(Value::col(m.coefficients))
        }
    );
    reg!(
        t,
        "glmfit",
        "b = glmfit(X, y, 'binomial'|'poisson'|'normal')",
        "Generalised linear model (intercept first).",
        "regression",
        |_, args, _| {
            let x = arg_mat(&args, 0, "glmfit")?;
            let y = arg_vec(&args, 1, "glmfit")?;
            let family = opt_str(&args, 2).unwrap_or_else(|| "normal".into()).to_ascii_lowercase();
            let columns: Vec<Vec<f64>> = if x.is_vector() { vec![x.re.clone()] } else { (0..x.cols).map(|j| x.column(j)).collect() };
            if family == "normal" {
                let m = fiduwave_dsp::regression::fit_linear(&columns, &y, true, None)?;
                return ret(Value::col(m.coefficients));
            }
            let fam = match family.as_str() {
                "poisson" => fiduwave_dsp::regression::GlmFamily::Poisson,
                _ => fiduwave_dsp::regression::GlmFamily::Logistic,
            };
            let m = fiduwave_dsp::regression::glmfit(&columns, &y, fam)?;
            ret(Value::col(m.coefficients))
        }
    );
    reg!(
        t,
        "lsqcurvefit",
        "p = lsqcurvefit(@(p, x) model, p0, xdata, ydata)",
        "Nonlinear least-squares curve fit (Nelder-Mead on the squared error).",
        "regression",
        lsqcurvefit_fn
    );
    reg!(t, "fminsearch", "[x, fval] = fminsearch(f, x0)", "Nelder-Mead unconstrained minimisation.", "optimisation", fminsearch_fn);
    reg!(t, "fminunc", "[x, fval] = fminunc(f, x0)", "Unconstrained minimisation (Nelder-Mead).", "optimisation", fminsearch_fn);
    reg!(t, "fzero", "x = fzero(f, x0), fzero(f, [a b])", "Root of a scalar function.", "optimisation", fzero_fn);
    reg!(t, "fminbnd", "[x, fval] = fminbnd(f, a, b)", "Minimum of a scalar function on an interval.", "optimisation", fminbnd_fn);
    reg!(t, "integral", "integral(f, a, b)", "Numerical integration of a function handle.", "optimisation", integral_fn);
    reg!(t, "quad", "quad(f, a, b)", "Numerical integration (same as integral).", "optimisation", integral_fn);
    reg!(t, "quadgk", "quadgk(f, a, b)", "Numerical integration (same as integral).", "optimisation", integral_fn);
    reg!(t, "ode45", "[t, y] = ode45(@(t, y) f, tspan, y0)", "Solve an ordinary differential equation (Dormand-Prince).", "optimisation", ode45_fn);
    reg!(t, "ode23", "[t, y] = ode23(@(t, y) f, tspan, y0)", "Solve an ordinary differential equation.", "optimisation", ode45_fn);
    reg!(t, "linprog", "x = linprog(f, A, b)", "Linear programming: minimise f'x subject to A x <= b, x >= 0.", "optimisation", |_, args, _| {
        let f = arg_vec(&args, 0, "linprog")?;
        let a = arg_mat(&args, 1, "linprog")?;
        let b = arg_vec(&args, 2, "linprog")?;
        let r = fiduwave_dsp::optim::linprog(&f, &fiduwave_dsp::linalg::Mat::from_rows(&a.to_rows()), &b)?;
        ret(Value::col(r.x))
    });
    reg!(t, "ga", "x = ga(f, nvars, lb, ub)", "Genetic algorithm minimisation within bounds.", "optimisation", |interp, args, _| {
        need(&args, 2, "ga")?;
        let f = args[0].clone();
        let n = arg_usize(&args, 1, "ga")?;
        let lb = args.get(2).map(|v| v.to_vec()).transpose()?.unwrap_or_else(|| vec![-10.0; n]);
        let ub = args.get(3).map(|v| v.to_vec()).transpose()?.unwrap_or_else(|| vec![10.0; n]);
        let cell = std::cell::RefCell::new(interp);
        let obj = |x: &[f64]| -> f64 { cell.borrow_mut().call_value1(&f, vec![Value::row(x.to_vec())]).and_then(|v| v.to_f64()).unwrap_or(f64::NAN) };
        let seed = 7;
        let r = fiduwave_dsp::optim::genetic_algorithm(&obj, &lb, &ub, 60, 100, seed);
        ret(Value::row(r.x))
    });
    reg!(
        t,
        "particleswarm",
        "x = particleswarm(f, nvars, lb, ub)",
        "Particle swarm minimisation within bounds.",
        "optimisation",
        |interp, args, _| {
            need(&args, 2, "particleswarm")?;
            let f = args[0].clone();
            let n = arg_usize(&args, 1, "particleswarm")?;
            let lb = args.get(2).map(|v| v.to_vec()).transpose()?.unwrap_or_else(|| vec![-10.0; n]);
            let ub = args.get(3).map(|v| v.to_vec()).transpose()?.unwrap_or_else(|| vec![10.0; n]);
            let cell = std::cell::RefCell::new(interp);
            let obj =
                |x: &[f64]| -> f64 { cell.borrow_mut().call_value1(&f, vec![Value::row(x.to_vec())]).and_then(|v| v.to_f64()).unwrap_or(f64::NAN) };
            let r = fiduwave_dsp::optim::particle_swarm(&obj, &lb, &ub, 40, 100, 7);
            ret(Value::row(r.x))
        }
    );
    reg!(t, "interp1q", "interp1q(x, y, xi)", "Quick linear interpolation.", "regression", |_, args, _| {
        let x = arg_vec(&args, 0, "interp1q")?;
        let y = arg_vec(&args, 1, "interp1q")?;
        let xi = arg_mat(&args, 2, "interp1q")?;
        let out = fiduwave_dsp::interp::linear(&x, &y, &xi.re)?;
        ret(Value::Num(Matrix::new(xi.rows, xi.cols, out)))
    });
    reg!(
        t,
        "crossval_knn",
        "acc = crossval_knn(X, labels, k, folds)",
        "Cross-validated accuracy of a k-nearest-neighbour classifier.",
        "regression",
        |_, args, _| {
            let x = arg_mat(&args, 0, "crossval_knn")?;
            let labels: Vec<usize> = arg_vec(&args, 1, "crossval_knn")?.iter().map(|v| *v as usize).collect();
            let k = opt_f64(&args, 2, 3.0)?;
            let folds = opt_usize(&args, 3, 5)?;
            let (acc, _) = fiduwave_dsp::cluster::cross_validate("knn", &x.to_rows(), &labels, None, folds, k, 7)?;
            ret_num(acc)
        }
    );
    reg!(t, "silhouette", "silhouette(X, idx)", "Silhouette values of a clustering.", "regression", |_, args, _| {
        let x = arg_mat(&args, 0, "silhouette")?;
        let idx: Vec<usize> = arg_vec(&args, 1, "silhouette")?.iter().map(|v| (*v as usize).saturating_sub(1)).collect();
        ret(Value::col(fiduwave_dsp::cluster::silhouette(&x.to_rows(), &idx)))
    });
    reg!(
        t,
        "linkage",
        "Z = linkage(X, 'average'|'single'|'complete'|'ward')",
        "Hierarchical clustering tree (rows: cluster a, cluster b, distance).",
        "regression",
        |_, args, _| {
            let x = arg_mat(&args, 0, "linkage")?;
            let method = opt_str(&args, 1).unwrap_or_else(|| "single".into());
            let m = fiduwave_dsp::cluster::Linkage::parse(&method).ok_or_else(|| MlError::msg("linkage: unknown method"))?;
            let merges = fiduwave_dsp::cluster::linkage(&x.to_rows(), m)?;
            ret(Value::Num(Matrix::from_rows(&merges.iter().map(|mg| vec![mg.a as f64 + 1.0, mg.b as f64 + 1.0, mg.height]).collect::<Vec<_>>())))
        }
    );
    reg!(t, "cluster", "c = cluster(Z, 'maxclust', k)", "Cut a linkage tree into k clusters.", "regression", |_, args, _| {
        let z = arg_mat(&args, 0, "cluster")?;
        let k = options(&args, 1).into_iter().find(|(key, _)| key == "maxclust").and_then(|(_, v)| v.to_usize().ok()).unwrap_or(2);
        let merges: Vec<fiduwave_dsp::cluster::Merge> =
            z.to_rows().iter().map(|r| fiduwave_dsp::cluster::Merge { a: r[0] as usize - 1, b: r[1] as usize - 1, height: r[2], size: 0 }).collect();
        let n = merges.len() + 1;
        let labels = fiduwave_dsp::cluster::cut_tree(&merges, n, k);
        ret(Value::col(labels.iter().map(|l| *l as f64 + 1.0).collect()))
    });
    reg!(t, "dbscan", "idx = dbscan(X, eps, minpts)", "Density-based clustering (-1 for noise).", "regression", |_, args, _| {
        let x = arg_mat(&args, 0, "dbscan")?;
        let eps = arg_f64(&args, 1, "dbscan")?;
        let minpts = arg_usize(&args, 2, "dbscan")?;
        let (labels, _) = fiduwave_dsp::cluster::dbscan(&x.to_rows(), eps, minpts)?;
        ret(Value::col(labels.iter().map(|l| if *l == usize::MAX { -1.0 } else { *l as f64 + 1.0 }).collect()))
    });
    reg!(t, "confusionmat", "C = confusionmat(truth, predicted)", "Confusion matrix.", "regression", |_, args, _| {
        let a: Vec<usize> = arg_vec(&args, 0, "confusionmat")?.iter().map(|v| *v as usize).collect();
        let b: Vec<usize> = arg_vec(&args, 1, "confusionmat")?.iter().map(|v| *v as usize).collect();
        let (_, table) = fiduwave_dsp::cluster::confusion_matrix(&a, &b);
        ret(Value::Num(Matrix::from_rows(&table.iter().map(|r| r.iter().map(|v| *v as f64).collect()).collect::<Vec<_>>())))
    });
    reg!(t, "sampen", "sampen(x, m, r)", "Sample entropy (m = 2, r = 0.2 std by default).", "regression", |_, args, _| {
        let x = arg_vec(&args, 0, "sampen")?;
        let m = opt_usize(&args, 1, 2)?;
        let r = opt_f64(&args, 2, 0.2 * stats::std(&x, 1))?;
        ret_num(fiduwave_dsp::nonlinear::sample_entropy(&x, m, r))
    });
    reg!(t, "approxentropy", "approxentropy(x, m, r)", "Approximate entropy.", "regression", |_, args, _| {
        let x = arg_vec(&args, 0, "approxentropy")?;
        let m = opt_usize(&args, 1, 2)?;
        let r = opt_f64(&args, 2, 0.2 * stats::std(&x, 1))?;
        ret_num(fiduwave_dsp::nonlinear::approximate_entropy(&x, m, r))
    });
    reg!(t, "dfa", "alpha = dfa(x)", "Detrended fluctuation analysis exponent.", "regression", |_, args, _| {
        let x = arg_vec(&args, 0, "dfa")?;
        let (alpha, _, _, _, _) = fiduwave_dsp::nonlinear::dfa(&x, 4, (x.len() / 4).max(8))?;
        ret_num(alpha)
    });
    reg!(t, "hjorth", "[activity, mobility, complexity] = hjorth(x)", "Hjorth parameters.", "regression", |_, args, _| {
        let x = arg_vec(&args, 0, "hjorth")?;
        let (a, m, c) = fiduwave_dsp::nonlinear::hjorth(&x);
        Ok(vec![Value::scalar(a), Value::scalar(m), Value::scalar(c)])
    });
    reg!(t, "entropy", "entropy(x)", "Shannon entropy of the value histogram (bits).", "regression", |_, args, _| {
        let x = arg_vec(&args, 0, "entropy")?;
        ret_num(fiduwave_dsp::nonlinear::shannon_entropy(&x, 32))
    });
    reg!(t, "pentropy_signal", "pentropy_signal(x, fs)", "Spectral entropy over time.", "regression", |_, args, _| {
        let x = arg_vec(&args, 0, "pentropy_signal")?;
        let fs = opt_f64(&args, 1, 1.0)?;
        let n = (x.len() / 16).clamp(16, 1024);
        let (tt, e) = fiduwave_dsp::measure::pentropy(&x, fs, n, n / 2)?;
        Ok(vec![Value::col(e), Value::col(tt)])
    });
    reg!(t, "plv", "plv(x, y)", "Phase-locking value between two signals.", "regression", |_, args, _| {
        let x = arg_vec(&args, 0, "plv")?;
        let y = arg_vec(&args, 1, "plv")?;
        ret_num(fiduwave_dsp::coupling::phase_locking_value(&x, &y))
    });
    reg!(t, "mutualinfo", "mutualinfo(x, y, bins)", "Mutual information in bits.", "regression", |_, args, _| {
        let x = arg_vec(&args, 0, "mutualinfo")?;
        let y = arg_vec(&args, 1, "mutualinfo")?;
        let bins = opt_usize(&args, 2, 16)?;
        ret_num(fiduwave_dsp::coupling::mutual_information(&x, &y, bins))
    });
    reg!(t, "grangertest", "[F, p] = grangertest(x, y, order)", "Granger causality from x to y.", "regression", |_, args, _| {
        let x = arg_vec(&args, 0, "grangertest")?;
        let y = arg_vec(&args, 1, "grangertest")?;
        let order = opt_usize(&args, 2, 2)?;
        let g = fiduwave_dsp::coupling::granger(&x, &y, order)?;
        Ok(vec![Value::scalar(g.f_x_to_y), Value::scalar(g.p_x_to_y)])
    });
    reg!(
        t,
        "blandaltman",
        "[bias, loa_low, loa_high] = blandaltman(a, b)",
        "Bland-Altman bias and limits of agreement.",
        "regression",
        |_, args, _| {
            let a = arg_vec(&args, 0, "blandaltman")?;
            let b = arg_vec(&args, 1, "blandaltman")?;
            let r = stats::bland_altman(&a, &b)?;
            Ok(vec![Value::scalar(r.bias), Value::scalar(r.loa_low), Value::scalar(r.loa_high)])
        }
    );
    reg!(t, "icc", "icc(ratings)", "Intraclass correlation ICC(2,1) (rows: subjects, columns: raters).", "regression", |_, args, _| {
        let m = arg_mat(&args, 0, "icc")?;
        ret_num(stats::icc_2_1(&m.to_rows()))
    });
    reg!(t, "kappa", "kappa(a, b)", "Cohen's kappa between two label vectors.", "regression", |_, args, _| {
        let a: Vec<usize> = arg_vec(&args, 0, "kappa")?.iter().map(|v| *v as usize).collect();
        let b: Vec<usize> = arg_vec(&args, 1, "kappa")?.iter().map(|v| *v as usize).collect();
        ret_num(stats::cohen_kappa(&a, &b))
    });
    let _ = arg_str;
}
