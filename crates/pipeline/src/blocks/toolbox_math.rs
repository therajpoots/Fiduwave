//! Math blocks: smoothing spline, optimisation, linear programming, ODE solving, polynomial
//! algebra, calculus on samples, moving statistics, outliers, normalisation, matrix
//! decompositions, 2-D interpolation and symbolic helpers.

use super::{derived_signal, matrix_output, multi_output, new_signal, number_list, scalars_output, simple};
use crate::{BlockDef, Category, Matrix, MatrixKind, ParamDef, RunInput, Scalar, StepOutput};
use fiduwave_dsp::linalg::Mat;
use fiduwave_dsp::{matrix, numerics, optim, symbolic};
use fiduwave_signal_model::{Channel, DataKind, Event, EventSource, Params, ParamsExt, SignalType, Unit};
use std::collections::BTreeMap;

fn fmt_vec(v: &[f64]) -> String {
    v.iter().map(|x| fiduwave_help::fmt_num(*x)).collect::<Vec<_>>().join(", ")
}

fn run_smoothing_spline(input: &RunInput, p: &Params) -> Result<StepOutput, String> {
    let ch = input.signal()?;
    let t: Vec<f64> = (0..ch.len()).map(|i| ch.time_of(i)).collect();
    let p_val = p.f64_or("smoothing", -1.0);
    let spline = if (0.0..=1.0).contains(&p_val) {
        fiduwave_dsp::interp::csaps(&t, &ch.data, Some(p_val), None)
    } else {
        fiduwave_dsp::interp::csaps_cross_validated(&t, &ch.data)
    }
    .map_err(|e| e.to_string())?;
    let y = spline.eval(&t);
    let residual: Vec<f64> = ch.data.iter().zip(&y).map(|(a, b)| a - b).collect();
    let chans = vec![
        Channel::new(format!("{} smoothing spline", ch.name), ch.signal_type, ch.unit, ch.fs, y.clone()),
        Channel::new(format!("{} residual", ch.name), ch.signal_type, ch.unit, ch.fs, residual),
    ];
    let mut out = multi_output(input, chans);
    super::charts::Chart::new("Smoothing spline", "time (s)", ch.unit.symbol()).data("data", &t, &ch.data).line("spline", &t, &y).draw(&mut out);
    out.scalars.insert("smoothing_parameter".into(), Scalar::new(spline.p, "", "math.smoothing_spline.out.smoothing_parameter"));
    Ok(out.with_text(format!(
        "cubic smoothing spline (csaps) with p = {:.6}{}",
        spline.p,
        if p_val < 0.0 { ": the value that predicts left-out points best" } else { "" }
    )))
}

fn run_optimize(input: &RunInput, p: &Params) -> Result<StepOutput, String> {
    let expression = p.str_or("expression", "(x1-1)^2 + (x2+2)^2");
    let objective = optim::ExpressionObjective::parse(expression).map_err(|e| e.to_string())?;
    let f = |x: &[f64]| objective.eval(x);
    let x0 = number_list(p, "start");
    let lower = number_list(p, "lower");
    let upper = number_list(p, "upper");
    let method = p.str_or("method", "fminsearch");
    let tol = p.f64_or("tolerance", 1e-8);
    let max_iter = p.usize_or("max_iter", 2000);
    let r = match method {
        "fminbnd" => {
            let (a, b) = (lower.first().copied().unwrap_or(-10.0), upper.first().copied().unwrap_or(10.0));
            optim::fminbnd(&|x| f(&[x]), a, b, tol, max_iter)
        }
        "fzero" => {
            let (a, b) = (lower.first().copied().unwrap_or(-1.0), upper.first().copied().unwrap_or(1.0));
            optim::fzero(&|x| f(&[x]), a, b, tol, max_iter).map_err(|e| e.to_string())?
        }
        "fminunc" => optim::bfgs(&f, if x0.is_empty() { &[0.0, 0.0] } else { &x0 }, tol, max_iter),
        "fmincon" => {
            let start = if x0.is_empty() { lower.iter().zip(&upper).map(|(a, b)| 0.5 * (a + b)).collect() } else { x0.clone() };
            let constraint_text = p.str_or("constraint", "");
            let constraint = if constraint_text.trim().is_empty() {
                None
            } else {
                Some(optim::ExpressionObjective::parse(constraint_text).map_err(|e| e.to_string())?)
            };
            let g = |x: &[f64]| constraint.as_ref().map(|c| c.eval(x)).unwrap_or(-1.0);
            let cons: Vec<&dyn Fn(&[f64]) -> f64> = vec![&g];
            optim::fmincon_penalty(&f, &start, &lower, &upper, &cons, max_iter)
        }
        "particleswarm" => {
            if lower.is_empty() || upper.len() != lower.len() {
                return Err("particle swarm needs lower and upper bounds of the same length".into());
            }
            optim::particle_swarm(&f, &lower, &upper, p.usize_or("swarm", 40), p.usize_or("max_iter", 300), p.usize_or("seed", 1) as u64)
        }
        "ga" => {
            if lower.is_empty() || upper.len() != lower.len() {
                return Err("the genetic algorithm needs lower and upper bounds of the same length".into());
            }
            optim::genetic_algorithm(
                &f,
                &lower,
                &upper,
                p.usize_or("swarm", 40).max(8),
                p.usize_or("max_iter", 300).min(5000),
                p.usize_or("seed", 1) as u64,
            )
        }
        _ => optim::nelder_mead(&f, if x0.is_empty() { &[0.0, 0.0] } else { &x0 }, tol, tol, max_iter),
    };
    let mut m = BTreeMap::new();
    for (i, v) in r.x.iter().enumerate() {
        m.insert(format!("x{}", i + 1), *v);
    }
    m.insert("value".into(), r.value);
    m.insert("iterations".into(), r.iterations as f64);
    m.insert("evaluations".into(), r.evaluations as f64);
    m.insert("converged".into(), if r.converged { 1.0 } else { 0.0 });
    let o = scalars_output(input, "math.optimize", "", &m);
    Ok(o.with_text(format!(
        "{method} on f = {expression}: minimum {:.8} at x = [{}] after {} iterations ({} evaluations), converged: {}",
        r.value,
        fmt_vec(&r.x),
        r.iterations,
        r.evaluations,
        r.converged
    )))
}

fn run_linprog(input: &RunInput, p: &Params) -> Result<StepOutput, String> {
    let c = number_list(p, "cost");
    let b = number_list(p, "b");
    let a_flat = number_list(p, "a");
    let n = c.len();
    if n == 0 || b.is_empty() || a_flat.len() != n * b.len() {
        return Err("cost needs n numbers, b needs m numbers and A needs m×n numbers (row by row)".into());
    }
    let a = Mat { rows: b.len(), cols: n, data: a_flat };
    let r = optim::linprog(&c, &a, &b).map_err(|e| e.to_string())?;
    let mut m = BTreeMap::new();
    for (i, v) in r.x.iter().enumerate() {
        m.insert(format!("x{}", i + 1), *v);
    }
    m.insert("value".into(), r.value);
    let o = scalars_output(input, "math.linprog", "", &m);
    Ok(o.with_text(format!("linear program min cᵀx s.t. A x ≤ b, x ≥ 0: optimum {:.6} at x = [{}]", r.value, fmt_vec(&r.x))))
}

fn run_ode(input: &RunInput, p: &Params) -> Result<StepOutput, String> {
    let exprs: Vec<String> = p.str_or("equations", "y2; -y1").split(';').map(|s| s.trim().to_string()).filter(|s| !s.is_empty()).collect();
    if exprs.is_empty() {
        return Err("give one expression per state, separated by ';' (variables t, y1, y2, …)".into());
    }
    let sys = optim::ExpressionSystem::parse(&exprs).map_err(|e| e.to_string())?;
    let y0 = number_list(p, "initial");
    if y0.len() != exprs.len() {
        return Err(format!("the initial state needs {} numbers", exprs.len()));
    }
    let t0 = p.f64_or("t_start", 0.0);
    let t1 = p.f64_or("t_end", 10.0);
    let fs = p.f64_or("fs", 100.0).max(1e-3);
    let n = ((t1 - t0) * fs).round().max(2.0) as usize;
    let times: Vec<f64> = (0..n).map(|i| t0 + i as f64 / fs).collect();
    let (_, states) = optim::ode45(&|t, y| sys.eval(t, y), t0, t1, &y0, p.f64_or("rel_tol", 1e-6), p.f64_or("abs_tol", 1e-9), Some(&times))
        .map_err(|e| e.to_string())?;
    let chans: Vec<Channel> = (0..exprs.len())
        .map(|k| Channel::new(format!("y{} ({})", k + 1, exprs[k]), SignalType::Unknown, Unit::Au, fs, states.iter().map(|s| s[k]).collect()))
        .collect();
    let final_state: Vec<f64> = states.last().cloned().unwrap_or_default();
    let mut out = multi_output(input, chans);
    for (k, v) in final_state.iter().enumerate() {
        out.scalars.insert(format!("final_y{}", k + 1), Scalar::new(*v, "", "math.ode.out.final_state"));
    }
    Ok(out.with_text(format!(
        "ode45 (Dormand–Prince 5(4)) from t = {t0} to {t1}, {} states, sampled at {fs} Hz; final state [{}]",
        exprs.len(),
        fmt_vec(&final_state)
    )))
}

fn run_polynomial(input: &RunInput, p: &Params) -> Result<StepOutput, String> {
    let method = p.str_or("method", "polyval");
    let coeffs = number_list(p, "coefficients");
    let other = number_list(p, "other");
    let mut m = BTreeMap::new();
    let text;
    match method {
        "roots" => {
            let r = fiduwave_dsp::transforms::polynomial_roots(&coeffs);
            for (i, root) in r.iter().enumerate() {
                m.insert(format!("root_{}_re", i + 1), root.re);
                m.insert(format!("root_{}_im", i + 1), root.im);
            }
            text = format!(
                "roots of [{}]: {}",
                fmt_vec(&coeffs),
                r.iter()
                    .map(|c| if c.im.abs() < 1e-12 { format!("{:.6}", c.re) } else { format!("{:.6}{:+.6}j", c.re, c.im) })
                    .collect::<Vec<_>>()
                    .join(", ")
            );
        }
        "poly" => {
            let pc = numerics::poly_from_real_roots(&coeffs);
            for (i, c) in pc.iter().enumerate() {
                m.insert(format!("c{i}"), *c);
            }
            text = format!("polynomial with roots [{}]: coefficients (descending) [{}]", fmt_vec(&coeffs), fmt_vec(&pc));
        }
        "polyder" | "polyint" | "conv" | "deconv" | "polyadd" | "polyscale" | "polystab" => {
            let result = match method {
                "polyder" => numerics::polyder(&coeffs),
                "polyint" => numerics::polyint(&coeffs, p.f64_or("constant", 0.0)),
                "conv" => numerics::polymul(&coeffs, &other),
                "polyadd" => numerics::polyadd(&coeffs, &other),
                "polyscale" => numerics::polyscale(&coeffs, p.f64_or("constant", 1.0)),
                "polystab" => {
                    if coeffs.len() < 2 || coeffs[0] == 0.0 {
                        return Err("polystab needs a polynomial with a non-zero leading coefficient".into());
                    }
                    fiduwave_dsp::sysid::polystab(&coeffs)
                }
                _ => fiduwave_dsp::filtana::deconv(&coeffs, &other).0,
            };
            for (i, c) in result.iter().enumerate() {
                m.insert(format!("c{i}"), *c);
            }
            text = format!(
                "{method} of [{}]{}: [{}] (descending powers)",
                fmt_vec(&coeffs),
                if other.is_empty() { String::new() } else { format!(" and [{}]", fmt_vec(&other)) },
                fmt_vec(&result)
            );
        }
        _ => {
            // polyval on the signal samples
            let ch = input.signal()?;
            let y: Vec<f64> = ch.data.iter().map(|v| numerics::polyval_desc(&coeffs, *v)).collect();
            let out = derived_signal(input, y, "polyval")?;
            return Ok(out.with_text(format!("p(x) with coefficients [{}] (descending) evaluated at every sample", fmt_vec(&coeffs))));
        }
    }
    let o = scalars_output(input, "math.polynomial", "", &m);
    Ok(o.with_text(text))
}

fn run_calculus(input: &RunInput, p: &Params) -> Result<StepOutput, String> {
    let ch = input.signal()?;
    let method = p.str_or("method", "gradient");
    let h = 1.0 / ch.fs;
    let x = &ch.data;
    let (y, unit_label): (Vec<f64>, &str) = match method {
        "gradient" => (numerics::gradient(x, h), "per second"),
        "del2" => (numerics::del2(x, h), "per second²"),
        "diff" => {
            let mut d = numerics::diff(x, p.usize_or("order", 1));
            while d.len() < x.len() {
                d.push(0.0);
            }
            (d, "difference")
        }
        "cumsum" => (numerics::cumsum(x), "sum"),
        "cumprod" => (numerics::cumprod(x), "product"),
        "cummax" => (numerics::cummax(x), "running max"),
        "cummin" => (numerics::cummin(x), "running min"),
        "cumtrapz" => (numerics::cumtrapz(x, h), "integral"),
        _ => return Err(format!("unknown method '{method}'")),
    };
    let mut out = derived_signal(input, y, method)?;
    out.scalars.insert("trapz".into(), Scalar::new(numerics::trapz(x, h), "", "math.calculus.out.trapz"));
    out.scalars.insert(
        "final_value".into(),
        Scalar::new(out.value.as_signal().map(|c| *c.data.last().unwrap_or(&f64::NAN)).unwrap_or(f64::NAN), "", "math.calculus.out.final_value"),
    );
    Ok(out.with_text(format!("{method} ({unit_label}); trapezoidal integral of the input {:.6}", numerics::trapz(x, h))))
}

fn run_moving(input: &RunInput, p: &Params) -> Result<StepOutput, String> {
    let ch = input.signal()?;
    let stat = numerics::MovingStat::parse(p.str_or("statistic", "mean")).ok_or("unknown moving statistic")?;
    let window = ((p.f64_or("window_s", 0.5) * ch.fs).round() as usize).max(1);
    let y = numerics::moving(&ch.data, window, stat);
    let out = derived_signal(input, y, &format!("moving {}", p.str_or("statistic", "mean")))?;
    Ok(out.with_text(format!(
        "moving {} over {window} samples ({:.4} s), window shrinks at the ends",
        p.str_or("statistic", "mean"),
        window as f64 / ch.fs
    )))
}

fn run_outliers(input: &RunInput, p: &Params) -> Result<StepOutput, String> {
    let ch = input.signal()?;
    let method = numerics::OutlierMethod::parse(p.str_or("method", "median")).ok_or("unknown outlier method")?;
    let window = ((p.f64_or("window_s", 1.0) * ch.fs).round() as usize).max(3);
    let flags = numerics::isoutlier(&ch.data, method, p.f64_or("factor", 3.0), window, p.f64_or("alpha", 0.05), p.usize_or("max_outliers", 10));
    let fill = numerics::FillMethod::parse(p.str_or("fill", "linear")).ok_or("unknown fill method")?;
    let n_out = flags.iter().filter(|f| **f).count();
    let y = if p.bool_or("replace", true) && n_out > 0 {
        numerics::fill_flagged(&ch.data, &flags, fill).map_err(|e| e.to_string())?
    } else {
        ch.data.clone()
    };
    let events: Vec<Event> = flags
        .iter()
        .enumerate()
        .filter(|(_, f)| **f)
        .take(5000)
        .map(|(i, _)| Event {
            time_s: ch.time_of(i),
            label: "outlier".into(),
            duration_s: None,
            channel: None,
            source: EventSource::Detector("math.outliers".into()),
        })
        .collect();
    let mut out = derived_signal(input, y, if p.bool_or("replace", true) { "outliers filled" } else { "" })?.with_events(events);
    out.scalars.insert("n_outliers".into(), Scalar::new(n_out as f64, "", "math.outliers.out.n_outliers"));
    out.scalars.insert("outlier_fraction".into(), Scalar::new(n_out as f64 / ch.len().max(1) as f64, "", "math.outliers.out.outlier_fraction"));
    Ok(out.with_text(format!(
        "{} outliers ({:.2}%) by the '{}' rule{}",
        n_out,
        100.0 * n_out as f64 / ch.len().max(1) as f64,
        p.str_or("method", "median"),
        if p.bool_or("replace", true) { format!(", replaced by '{}' interpolation", p.str_or("fill", "linear")) } else { String::new() }
    )))
}

fn run_normalize(input: &RunInput, p: &Params) -> Result<StepOutput, String> {
    let ch = input.signal()?;
    let method = numerics::NormalizeMethod::parse(p.str_or("method", "zscore")).ok_or("unknown normalisation")?;
    let y = numerics::normalize(&ch.data, method, p.f64_or("low", 0.0), p.f64_or("high", 1.0));
    let mut out_ch = ch.clone();
    out_ch.data = y;
    out_ch.name = format!("{} ({})", ch.name, p.str_or("method", "zscore"));
    if matches!(
        method,
        numerics::NormalizeMethod::ZScore
            | numerics::NormalizeMethod::Range
            | numerics::NormalizeMethod::Norm
            | numerics::NormalizeMethod::MedianIqr
            | numerics::NormalizeMethod::MaxAbs
            | numerics::NormalizeMethod::Scale
    ) {
        out_ch.unit = Unit::Au;
    }
    let mut out = new_signal(input, out_ch);
    out.facts.unit = out.value.as_signal().map(|c| c.unit).unwrap_or(ch.unit);
    Ok(out.with_text(format!("normalised with the '{}' method", p.str_or("method", "zscore"))))
}

fn mat_of(input: &RunInput) -> Result<(Mat, Matrix), String> {
    let m = input.value.as_matrix().ok_or("needs a matrix input")?;
    Ok((Mat { rows: m.rows, cols: m.cols, data: m.data.clone() }, m.clone()))
}

fn mat_to_matrix(a: &Mat, label: &str) -> Matrix {
    Matrix {
        kind: MatrixKind::Table,
        rows: a.rows,
        cols: a.cols,
        data: a.data.clone(),
        x: Vec::new(),
        y: Vec::new(),
        x_label: "column".into(),
        y_label: "row".into(),
        value_label: label.into(),
        row_labels: Vec::new(),
        col_labels: Vec::new(),
        log_scale: false,
    }
}

fn run_matrix(input: &RunInput, p: &Params) -> Result<StepOutput, String> {
    let (a, _) = mat_of(input)?;
    let method = p.str_or("method", "svd");
    let mut m = BTreeMap::new();
    let (result, text): (Mat, String) = match method {
        "svd" => {
            let s = matrix::svd(&a).map_err(|e| e.to_string())?;
            for (i, v) in s.singular_values.iter().enumerate().take(50) {
                m.insert(format!("singular_value_{}", i + 1), *v);
            }
            let mut u = s.u.clone();
            u.cols = s.u.cols;
            (u, format!("singular values: [{}]; the output matrix holds U (left singular vectors)", fmt_vec(&s.singular_values)))
        }
        "eig" => {
            let (a, note) = if a.rows == a.cols {
                (a.clone(), "")
            } else {
                (a.transpose().matmul(&a).map_err(|e| e.to_string())?, " (the matrix is not square: eigenvalues of AᵀA are shown)")
            };
            let e = matrix::eigenvalues(&a).map_err(|e| e.to_string())?;
            for (i, v) in e.iter().enumerate().take(50) {
                m.insert(format!("eigenvalue_{}_re", i + 1), v.re);
                m.insert(format!("eigenvalue_{}_im", i + 1), v.im);
            }
            let symmetric = (0..a.rows).all(|i| (0..a.cols).all(|j| (a.get(i, j) - a.get(j, i)).abs() < 1e-9));
            let vectors = if symmetric {
                fiduwave_dsp::linalg::symmetric_eigen(&a).map(|(_, v)| v).unwrap_or_else(|_| Mat::identity(a.rows))
            } else {
                Mat::identity(a.rows)
            };
            (
                vectors,
                format!(
                    "eigenvalues{note}: {}{}",
                    e.iter()
                        .map(|c| if c.im.abs() < 1e-12 { format!("{:.6}", c.re) } else { format!("{:.6}{:+.6}j", c.re, c.im) })
                        .collect::<Vec<_>>()
                        .join(", "),
                    if symmetric { "; the output matrix holds the eigenvectors (columns)" } else { " (general matrix: eigenvectors not returned)" }
                ),
            )
        }
        "inv" => (fiduwave_dsp::linalg::inverse(&a).map_err(|e| e.to_string())?, "inverse matrix".into()),
        "pinv" => (matrix::pinv(&a).map_err(|e| e.to_string())?, "Moore–Penrose pseudo-inverse".into()),
        "chol" => (matrix::cholesky(&a).map_err(|e| e.to_string())?, "Cholesky factor L (A = L Lᵀ)".into()),
        "qr" => {
            let (q, r) = matrix::qr(&a);
            (if p.str_or("factor", "r") == "q" { q } else { r }, "QR decomposition (output: R; choose factor = q for Q)".into())
        }
        "lu" => {
            let (l, u, perm, _) = matrix::lu(&a).map_err(|e| e.to_string())?;
            (
                if p.str_or("factor", "r") == "q" { l } else { u },
                format!(
                    "LU with partial pivoting, order of the rows {} (output: U; choose factor = q for L)",
                    perm.iter().map(|i| (i + 1).to_string()).collect::<Vec<_>>().join(", ")
                ),
            )
        }
        "expm" => (matrix::expm(&a).map_err(|e| e.to_string())?, "matrix exponential".into()),
        "null" => (matrix::null_space(&a).map_err(|e| e.to_string())?, "orthonormal basis of the null space (columns)".into()),
        "orth" => (matrix::orth(&a).map_err(|e| e.to_string())?, "orthonormal basis of the range (columns)".into()),
        "transpose" => (a.transpose(), "transpose".into()),
        "kron" => (matrix::kron(&a, &a), "Kronecker product A ⊗ A".into()),
        _ => (a.clone(), "matrix properties".into()),
    };
    if a.rows == a.cols {
        m.insert("det".into(), matrix::det(&a).unwrap_or(f64::NAN));
        m.insert("trace".into(), matrix::trace(&a));
    }
    m.insert("rank".into(), matrix::rank(&a).map(|r| r as f64).unwrap_or(f64::NAN));
    m.insert("norm_2".into(), matrix::norm(&a, "2").unwrap_or(f64::NAN));
    m.insert("norm_fro".into(), a.frobenius());
    m.insert("norm_1".into(), matrix::norm(&a, "1").unwrap_or(f64::NAN));
    m.insert("norm_inf".into(), matrix::norm(&a, "inf").unwrap_or(f64::NAN));
    m.insert("cond".into(), matrix::cond(&a).unwrap_or(f64::NAN));
    let mut out = matrix_output(input, mat_to_matrix(&result, method));
    for (k, v) in &m {
        let help = if k.starts_with("singular_value_") {
            "math.matrix.out.singular_value".to_string()
        } else if k.starts_with("eigenvalue_") {
            "math.matrix.out.eigenvalue".to_string()
        } else {
            format!("math.matrix.out.{k}")
        };
        out.scalars.insert(k.clone(), Scalar::new(*v, "", help));
    }
    Ok(out.with_text(format!(
        "{}×{} matrix, rank {}, 2-norm {:.6}, condition number {:.4}{}\n{text}",
        a.rows,
        a.cols,
        m["rank"],
        m["norm_2"],
        m["cond"],
        if a.rows == a.cols { format!(", determinant {:.6}, trace {:.6}", m["det"], m["trace"]) } else { String::new() }
    )))
}

fn run_interp2(input: &RunInput, p: &Params) -> Result<StepOutput, String> {
    let m = input.value.as_matrix().ok_or("needs a matrix input")?;
    let factor = p.f64_or("factor", 2.0).max(0.1);
    let x: Vec<f64> = if m.x.len() == m.cols { m.x.clone() } else { (0..m.cols).map(|i| i as f64).collect() };
    let y: Vec<f64> = if m.y.len() == m.rows { m.y.clone() } else { (0..m.rows).map(|i| i as f64).collect() };
    let new_cols = ((m.cols as f64 * factor).round() as usize).max(2);
    let new_rows = ((m.rows as f64 * factor).round() as usize).max(2);
    let xq_axis: Vec<f64> = (0..new_cols).map(|i| x[0] + (x[m.cols - 1] - x[0]) * i as f64 / (new_cols - 1) as f64).collect();
    let yq_axis: Vec<f64> = (0..new_rows).map(|i| y[0] + (y[m.rows - 1] - y[0]) * i as f64 / (new_rows - 1) as f64).collect();
    let mut xq = Vec::with_capacity(new_rows * new_cols);
    let mut yq = Vec::with_capacity(new_rows * new_cols);
    for r in 0..new_rows {
        for c in 0..new_cols {
            xq.push(xq_axis[c]);
            yq.push(yq_axis[r]);
        }
    }
    let data = numerics::interp2(&x, &y, &m.data, &xq, &yq, p.str_or("method", "linear") == "nearest").map_err(|e| e.to_string())?;
    let mut out_m = m.clone();
    out_m.rows = new_rows;
    out_m.cols = new_cols;
    out_m.data = data;
    out_m.x = xq_axis;
    out_m.y = yq_axis;
    Ok(matrix_output(input, out_m).with_text(format!("interp2 ({}): {}×{} → {new_rows}×{new_cols}", p.str_or("method", "linear"), m.rows, m.cols)))
}

fn run_symbolic(input: &RunInput, p: &Params) -> Result<StepOutput, String> {
    let expression = p.str_or("expression", "x^2*exp(-x)");
    let var = p.str_or("variable", "x");
    let e = fiduwave_dsp::expr::parse(expression).map_err(|e| e.to_string())?;
    let method = p.str_or("method", "integrate");
    let mut m = BTreeMap::new();
    let text = match method {
        "integrate" => {
            let (a, b) = (p.f64_or("a", 0.0), p.f64_or("b", 1.0));
            let formula = match symbolic::integrate(&e, var) {
                Some(anti) => format!("∫ {expression} d{var} = {anti}"),
                None => format!("∫ {expression} d{var}: no rule gives a formula, so the area is added up numerically"),
            };
            let (value, exact) = symbolic::definite_integral(&e, var, a, b).map_err(|e| format!("{formula}. {e}"))?;
            m.insert("integral".into(), value);
            let area = if value.is_finite() { format!("{value:.10}") } else { fiduwave_help::fmt_num(value) };
            format!("{formula}\n∫ from {a} to {b} = {area} ({})", if exact { "from the formula" } else { "adaptive Simpson quadrature" })
        }
        "differentiate" => {
            let d = e.diff(var).simplify();
            let at = p.f64_or("a", 0.0);
            let mut env = fiduwave_dsp::expr::Env::new();
            env.insert(var, at);
            let v = d.eval(&env).unwrap_or(f64::NAN);
            m.insert("derivative_at_a".into(), v);
            format!("d/d{var} ({expression}) = {d}\nat {var} = {at}: {v:.10}")
        }
        "expand" => symbolic::expand(&e, var).map_err(|e| e.to_string())?,
        "factor" => symbolic::factor(&e, var).map_err(|e| e.to_string())?,
        "solve" => {
            let roots = symbolic::solve(&e, var, p.f64_or("a", -10.0), p.f64_or("b", 10.0)).map_err(|e| e.to_string())?;
            for (i, r) in roots.iter().enumerate().take(50) {
                m.insert(format!("root_{}_re", i + 1), r.re);
                m.insert(format!("root_{}_im", i + 1), r.im);
            }
            m.insert("n_roots".into(), roots.len() as f64);
            format!(
                "{expression} = 0 → {var} = {}",
                if roots.is_empty() {
                    "no root found in the interval".to_string()
                } else {
                    roots
                        .iter()
                        .map(|c| if c.im.abs() < 1e-12 { format!("{:.8}", c.re) } else { format!("{:.8}{:+.8}j", c.re, c.im) })
                        .collect::<Vec<_>>()
                        .join(", ")
                }
            )
        }
        "limit" => {
            let point = match p.str_or("point", "0").trim() {
                "inf" | "+inf" | "infinity" => f64::INFINITY,
                "-inf" | "-infinity" => f64::NEG_INFINITY,
                s => s.parse::<f64>().map_err(|_| "point must be a number, inf or -inf".to_string())?,
            };
            let (l, agree) = symbolic::limit(&e, var, point);
            m.insert("limit".into(), l);
            format!(
                "lim {var} → {} of {expression} = {l:.10}{}",
                p.str_or("point", "0"),
                if agree { "" } else { " (one-sided limits differ: the two-sided limit does not exist)" }
            )
        }
        "taylor" => {
            let env = fiduwave_dsp::expr::Env::new();
            let t = fiduwave_dsp::expr::taylor(&e, var, p.f64_or("a", 0.0), p.usize_or("order", 5), &env).map_err(|e| e.to_string())?;
            t.to_text(var)
        }
        "laplace" => symbolic::laplace(&e, var)
            .map(|t| format!("L{{{}}} = {}  ({})", t.original, t.transform, t.region))
            .unwrap_or_else(|| "not in the Laplace table (constants, t^n, exp, sin, cos, sinh, cosh, t^n·exp and their sums)".into()),
        "ztrans" => symbolic::ztrans(&e, var)
            .map(|t| format!("Z{{{}}} = {}  ({})", t.original, t.transform, t.region))
            .unwrap_or_else(|| "not in the z-transform table (constants, n, n², a^n, n·a^n, sin, cos, exp and their sums)".into()),
        "residue" => {
            let b = number_list(p, "numerator");
            let a = number_list(p, "denominator");
            let (r, poles, k) = symbolic::residue(&b, &a).map_err(|e| e.to_string())?;
            for (i, (ri, pi)) in r.iter().zip(&poles).enumerate().take(50) {
                m.insert(format!("residue_{}_re", i + 1), ri.re);
                m.insert(format!("pole_{}_re", i + 1), pi.re);
                m.insert(format!("pole_{}_im", i + 1), pi.im);
            }
            let terms: Vec<String> =
                r.iter().zip(&poles).map(|(ri, pi)| format!("({:.5}{:+.5}j)/(s − ({:.5}{:+.5}j))", ri.re, ri.im, pi.re, pi.im)).collect();
            format!(
                "partial fractions of ({})/({}): {}{}",
                fmt_vec(&b),
                fmt_vec(&a),
                terms.join(" + "),
                if k.is_empty() { String::new() } else { format!(" + direct terms [{}]", fmt_vec(&k)) }
            )
        }
        _ => return Err(format!("unknown method '{method}'")),
    };
    let o = scalars_output(input, "math.symbolic", "", &m);
    Ok(o.with_text(text))
}

pub fn blocks() -> Vec<BlockDef> {
    vec![
        simple(
            "math.smoothing_spline",
            "Smoothing spline",
            Category::Math,
            "MATLAB csaps, fit(..., 'smoothingspline')",
            DataKind::Samples,
            DataKind::Multi,
            vec![ParamDef::num("smoothing", -1.0, &[0.9, 0.999], -1.0, 1.0)],
            vec!["smoothing_parameter"],
            vec![],
            run_smoothing_spline,
        ),
        simple(
            "math.optimize",
            "Optimisation (Nelder–Mead, Brent, BFGS, constrained, particle swarm, genetic algorithm, root)",
            Category::Math,
            "MATLAB fminsearch, fminbnd, fzero, fminunc, fmincon, particleswarm, ga",
            DataKind::Any,
            DataKind::Scalars,
            vec![
                ParamDef::choice(
                    "method",
                    "fminsearch",
                    &["fminunc", "particleswarm"],
                    &["fminsearch", "fminbnd", "fzero", "fminunc", "fmincon", "particleswarm", "ga"],
                ),
                ParamDef::text("expression", "(x1-1)^2 + (x2+2)^2"),
                ParamDef::text("start", "0, 0"),
                ParamDef::text("lower", ""),
                ParamDef::text("upper", ""),
                ParamDef::text("constraint", ""),
                ParamDef::num("tolerance", 1e-8, &[], 1e-14, 1.0).advanced(),
                ParamDef::int("max_iter", 2000, &[], 1, 1_000_000).advanced(),
                ParamDef::int("swarm", 40, &[], 4, 10000).advanced(),
                ParamDef::int("seed", 1, &[], 0, 1_000_000).advanced(),
            ],
            vec!["x1", "x2", "x3", "value", "iterations", "evaluations", "converged"],
            vec![],
            run_optimize,
        ),
        simple(
            "math.linprog",
            "Linear programming (simplex)",
            Category::Math,
            "MATLAB linprog",
            DataKind::Any,
            DataKind::Scalars,
            vec![ParamDef::text("cost", "-3, -2"), ParamDef::text("a", "1, 1, 1, 3"), ParamDef::text("b", "4, 6")],
            vec!["x1", "x2", "x3", "value"],
            vec![],
            run_linprog,
        ),
        simple(
            "math.ode",
            "Solve an ODE system (ode45)",
            Category::Math,
            "MATLAB ode45",
            DataKind::Any,
            DataKind::Multi,
            vec![
                ParamDef::text("equations", "y2; -y1"),
                ParamDef::text("initial", "1, 0"),
                ParamDef::num("t_start", 0.0, &[], -1e9, 1e9),
                ParamDef::num("t_end", 10.0, &[], -1e9, 1e9),
                ParamDef::num("fs", 100.0, &[], 1e-3, 1e6),
                ParamDef::num("rel_tol", 1e-6, &[], 1e-14, 1e-1).advanced(),
                ParamDef::num("abs_tol", 1e-9, &[], 1e-16, 1e-1).advanced(),
            ],
            vec!["final_state"],
            vec![],
            run_ode,
        ),
        simple(
            "math.polynomial",
            "Polynomial algebra (roots, poly, polyval, polyder, polyint, conv, deconv, polyscale, polystab)",
            Category::Math,
            "MATLAB roots, poly, polyval, polyder, polyint, conv, deconv, polyscale, polystab",
            DataKind::Any,
            DataKind::Scalars,
            vec![
                ParamDef::choice(
                    "method",
                    "roots",
                    &["polyder", "conv"],
                    &["roots", "poly", "polyval", "polyder", "polyint", "conv", "deconv", "polyadd", "polyscale", "polystab"],
                ),
                ParamDef::text("coefficients", "1, -3, 2"),
                ParamDef::text("other", "1, 1"),
                ParamDef::num("constant", 0.0, &[], -1e12, 1e12).advanced(),
            ],
            vec!["root_1_re", "root_1_im", "c0", "c1", "c2"],
            vec![],
            run_polynomial,
        ),
        simple(
            "math.calculus",
            "Calculus on samples (gradient, Laplacian, diff, cumulative sums/products/extrema, integral)",
            Category::Math,
            "MATLAB gradient, del2, diff, cumsum, cumprod, cummax, cummin, trapz, cumtrapz",
            DataKind::Samples,
            DataKind::Samples,
            vec![
                ParamDef::choice(
                    "method",
                    "gradient",
                    &["cumsum", "cumtrapz"],
                    &["gradient", "del2", "diff", "cumsum", "cumprod", "cummax", "cummin", "cumtrapz"],
                ),
                ParamDef::int("order", 1, &[], 1, 4),
            ],
            vec!["trapz", "final_value"],
            vec![],
            run_calculus,
        ),
        simple(
            "math.moving",
            "Moving statistics (mean, median, std, var, max, min, sum, MAD, range, RMS)",
            Category::Math,
            "MATLAB movmean, movmedian, movstd, movvar, movmax, movmin, movsum, movmad, movrange (smoothdata)",
            DataKind::Samples,
            DataKind::Samples,
            vec![
                ParamDef::choice(
                    "statistic",
                    "mean",
                    &["median", "std"],
                    &["mean", "median", "std", "var", "max", "min", "sum", "mad", "range", "rms"],
                ),
                ParamDef::num("window_s", 0.5, &[0.25, 1.0], 0.001, 3600.0),
            ],
            vec![],
            vec![],
            run_moving,
        ),
        simple(
            "math.outliers",
            "Detect and fill outliers",
            Category::Math,
            "MATLAB isoutlier, filloutliers (median, mean, quartiles, Grubbs, GESD, moving median/mean)",
            DataKind::Samples,
            DataKind::Samples,
            vec![
                ParamDef::choice(
                    "method",
                    "median",
                    &["quartiles", "movmedian"],
                    &["median", "mean", "quartiles", "grubbs", "gesd", "movmedian", "movmean"],
                ),
                ParamDef::num("factor", 3.0, &[2.0, 1.5], 0.1, 20.0),
                ParamDef::num("window_s", 1.0, &[], 0.001, 3600.0),
                ParamDef::num("alpha", 0.05, &[], 0.0001, 0.5).advanced(),
                ParamDef::int("max_outliers", 10, &[], 1, 10000).advanced(),
                ParamDef::boolean("replace", true, &[]),
                ParamDef::choice("fill", "linear", &["pchip", "center"], &["linear", "pchip", "nearest", "previous", "next", "center", "clip"]),
            ],
            vec!["n_outliers", "outlier_fraction"],
            vec![],
            run_outliers,
        ),
        simple(
            "math.normalize_more",
            "Normalise (z-score, range, centre, scale, unit norm, median/IQR, max-abs)",
            Category::Math,
            "MATLAB normalize, rescale, zscore",
            DataKind::Samples,
            DataKind::Samples,
            vec![
                ParamDef::choice("method", "zscore", &["range", "medianiqr"], &["zscore", "range", "center", "scale", "norm", "medianiqr", "maxabs"]),
                ParamDef::num("low", 0.0, &[], -1e12, 1e12),
                ParamDef::num("high", 1.0, &[], -1e12, 1e12),
            ],
            vec![],
            vec![],
            run_normalize,
        ),
        simple(
            "math.matrix",
            "Matrix decompositions and properties",
            Category::Math,
            "MATLAB svd, eig, inv, pinv, chol, qr, lu, expm, null, orth, det, rank, trace, norm, cond, kron",
            DataKind::Matrix,
            DataKind::Matrix,
            vec![
                ParamDef::choice(
                    "method",
                    "svd",
                    &["eig", "inv"],
                    &["svd", "eig", "inv", "pinv", "chol", "qr", "lu", "expm", "null", "orth", "transpose", "kron", "properties"],
                ),
                ParamDef::choice("factor", "r", &[], &["r", "q"]).advanced(),
            ],
            vec!["singular_value", "eigenvalue", "det", "trace", "rank", "norm_2", "norm_fro", "norm_1", "norm_inf", "cond"],
            vec![],
            run_matrix,
        ),
        simple(
            "math.interp2",
            "Resample a matrix on a finer or coarser grid",
            Category::Math,
            "MATLAB interp2",
            DataKind::Matrix,
            DataKind::Matrix,
            vec![ParamDef::num("factor", 2.0, &[0.5, 4.0], 0.1, 20.0), ParamDef::choice("method", "linear", &["nearest"], &["linear", "nearest"])],
            vec![],
            vec![],
            run_interp2,
        ),
        simple(
            "math.symbolic",
            "Symbolic helpers (integrate, differentiate, expand, factor, solve, limit, Taylor, Laplace, z-transform, partial fractions)",
            Category::Math,
            "MATLAB Symbolic Math Toolbox: int, diff, expand, factor, solve, limit, taylor, laplace, ztrans, residue",
            DataKind::Any,
            DataKind::Scalars,
            vec![
                ParamDef::choice(
                    "method",
                    "integrate",
                    &["differentiate", "solve"],
                    &["integrate", "differentiate", "expand", "factor", "solve", "limit", "taylor", "laplace", "ztrans", "residue"],
                ),
                ParamDef::text("expression", "x^2*exp(-x)"),
                ParamDef::text("variable", "x"),
                ParamDef::num("a", 0.0, &[], -1e12, 1e12),
                ParamDef::num("b", 1.0, &[], -1e12, 1e12),
                ParamDef::text("point", "0"),
                ParamDef::int("order", 5, &[], 1, 30),
                ParamDef::text("numerator", "1, 3"),
                ParamDef::text("denominator", "1, 3, 2"),
            ],
            vec!["integral", "derivative_at_a", "root_1_re", "root_1_im", "n_roots", "limit", "residue_1_re", "pole_1_re", "pole_1_im"],
            vec![],
            run_symbolic,
        ),
    ]
}
