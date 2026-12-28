//! Optimisation and ODE solving (MATLAB `fminsearch`, `fminbnd`, `fzero`, `fminunc`, `lsqnonneg`,
//! `linprog`, `fmincon` by penalties, `particleswarm`, `ode45`, `integral`).
//!
//! Objectives are plain closures `Fn(&[f64]) -> f64`; the pipeline blocks build them from
//! expressions in `x1 … xn` with `expr.rs`.

use crate::ByValue;
use crate::distributions::Rng;
use crate::expr::{Env, Expr, parse};
use crate::linalg::Mat;
use crate::{DspError, DspResult};
use serde::{Deserialize, Serialize};

#[derive(Debug, Clone, PartialEq, Serialize, Deserialize, Default)]
pub struct OptimResult {
    pub x: Vec<f64>,
    pub value: f64,
    pub iterations: usize,
    pub evaluations: usize,
    pub converged: bool,
}

/// Nelder–Mead simplex (`fminsearch`) with the standard reflection/expansion/contraction/shrink steps.
pub fn nelder_mead(f: &dyn Fn(&[f64]) -> f64, x0: &[f64], tol_x: f64, tol_f: f64, max_iter: usize) -> OptimResult {
    let n = x0.len();
    let mut evals = 0;
    let mut eval = |x: &[f64]| -> f64 {
        evals += 1;
        f(x)
    };
    let mut simplex: Vec<Vec<f64>> = vec![x0.to_vec()];
    for i in 0..n {
        let mut v = x0.to_vec();
        v[i] = if v[i] != 0.0 { v[i] * 1.05 } else { 0.00025 };
        simplex.push(v);
    }
    let mut values: Vec<f64> = simplex.iter().map(|v| eval(v)).collect();
    let mut iterations = 0;
    let mut converged = false;
    for it in 0..max_iter.max(1) {
        iterations = it + 1;
        let mut order: Vec<usize> = (0..=n).collect();
        order.sort_by(|a, b| values[*a].by_value(&values[*b]));
        simplex = order.iter().map(|&i| simplex[i].clone()).collect();
        values = order.iter().map(|&i| values[i]).collect();
        let spread_x = simplex.iter().skip(1).map(|v| v.iter().zip(&simplex[0]).map(|(a, b)| (a - b).abs()).fold(0.0, f64::max)).fold(0.0, f64::max);
        let spread_f = values.iter().skip(1).map(|v| (v - values[0]).abs()).fold(0.0, f64::max);
        if spread_x <= tol_x && spread_f <= tol_f {
            converged = true;
            break;
        }
        let centroid: Vec<f64> = (0..n).map(|j| simplex.iter().take(n).map(|v| v[j]).sum::<f64>() / n as f64).collect();
        let worst = simplex[n].clone();
        let reflect: Vec<f64> = (0..n).map(|j| centroid[j] + (centroid[j] - worst[j])).collect();
        let fr = eval(&reflect);
        if fr < values[0] {
            let expand: Vec<f64> = (0..n).map(|j| centroid[j] + 2.0 * (centroid[j] - worst[j])).collect();
            let fe = eval(&expand);
            if fe < fr {
                simplex[n] = expand;
                values[n] = fe;
            } else {
                simplex[n] = reflect;
                values[n] = fr;
            }
        } else if fr < values[n - 1] {
            simplex[n] = reflect;
            values[n] = fr;
        } else {
            let outside = fr < values[n];
            let contract: Vec<f64> = if outside {
                (0..n).map(|j| centroid[j] + 0.5 * (reflect[j] - centroid[j])).collect()
            } else {
                (0..n).map(|j| centroid[j] + 0.5 * (worst[j] - centroid[j])).collect()
            };
            let fc = eval(&contract);
            if (outside && fc <= fr) || (!outside && fc < values[n]) {
                simplex[n] = contract;
                values[n] = fc;
            } else {
                let best = simplex[0].clone();
                for i in 1..=n {
                    for j in 0..n {
                        simplex[i][j] = best[j] + 0.5 * (simplex[i][j] - best[j]);
                    }
                    values[i] = eval(&simplex[i]);
                }
            }
        }
    }
    let best = (0..=n).min_by(|a, b| values[*a].by_value(&values[*b])).unwrap_or(0);
    OptimResult { x: simplex[best].clone(), value: values[best], iterations, evaluations: evals, converged }
}

/// Brent's method for a 1-D minimum on [a, b] (`fminbnd`).
pub fn fminbnd(f: &dyn Fn(f64) -> f64, a: f64, b: f64, tol: f64, max_iter: usize) -> OptimResult {
    let golden = 0.381_966_011_250_105;
    let (mut a, mut b) = (a.min(b), a.max(b));
    let mut x = a + golden * (b - a);
    let mut w = x;
    let mut v = x;
    let mut fx = f(x);
    let mut fw = fx;
    let mut fv = fx;
    let mut d: f64 = 0.0;
    let mut e: f64 = 0.0;
    let mut evals = 1;
    let mut iterations = 0;
    let mut converged = false;
    for it in 0..max_iter.max(1) {
        iterations = it + 1;
        let m = 0.5 * (a + b);
        let tol1 = tol * x.abs() + 1e-10;
        let tol2 = 2.0 * tol1;
        if (x - m).abs() <= tol2 - 0.5 * (b - a) {
            converged = true;
            break;
        }
        let mut use_golden = true;
        if e.abs() > tol1 {
            // parabolic interpolation through x, w, v
            let r = (x - w) * (fx - fv);
            let q = (x - v) * (fx - fw);
            let mut p = (x - v) * q - (x - w) * r;
            let mut q2 = 2.0 * (q - r);
            if q2 > 0.0 {
                p = -p;
            }
            q2 = q2.abs();
            let e_old = e;
            e = d;
            if p.abs() < (0.5 * q2 * e_old).abs() && p > q2 * (a - x) && p < q2 * (b - x) {
                d = p / q2;
                let u = x + d;
                if (u - a) < tol2 || (b - u) < tol2 {
                    d = if x < m { tol1 } else { -tol1 };
                }
                use_golden = false;
            }
        }
        if use_golden {
            e = if x >= m { a - x } else { b - x };
            d = golden * e;
        }
        let u = if d.abs() >= tol1 {
            x + d
        } else if d > 0.0 {
            x + tol1
        } else {
            x - tol1
        };
        let fu = f(u);
        evals += 1;
        if fu <= fx {
            if u >= x {
                a = x;
            } else {
                b = x;
            }
            v = w;
            fv = fw;
            w = x;
            fw = fx;
            x = u;
            fx = fu;
        } else {
            if u < x {
                a = u;
            } else {
                b = u;
            }
            if fu <= fw || w == x {
                v = w;
                fv = fw;
                w = u;
                fw = fu;
            } else if fu <= fv || v == x || v == w {
                v = u;
                fv = fu;
            }
        }
    }
    OptimResult { x: vec![x], value: fx, iterations, evaluations: evals, converged }
}

/// Brent's root finder on a bracket [a, b] with f(a)·f(b) < 0 (`fzero`).
pub fn fzero(f: &dyn Fn(f64) -> f64, a: f64, b: f64, tol: f64, max_iter: usize) -> DspResult<OptimResult> {
    let (mut a, mut b) = (a, b);
    let mut fa = f(a);
    let mut fb = f(b);
    let mut evals = 2;
    if fa * fb > 0.0 {
        // try to expand the bracket as MATLAB does from a single start
        let mut step = (b - a).abs().max(1e-3);
        for _ in 0..60 {
            a -= step;
            b += step;
            fa = f(a);
            fb = f(b);
            evals += 2;
            if fa * fb <= 0.0 {
                break;
            }
            step *= 1.6;
        }
        if fa * fb > 0.0 {
            return Err(DspError::InvalidArgument("fzero could not find a sign change around the starting interval".into()));
        }
    }
    if fa.abs() < fb.abs() {
        std::mem::swap(&mut a, &mut b);
        std::mem::swap(&mut fa, &mut fb);
    }
    let mut c = a;
    let mut fc = fa;
    let mut mflag = true;
    let mut d = c;
    let mut iterations = 0;
    let mut converged = false;
    for it in 0..max_iter.max(1) {
        iterations = it + 1;
        if fb == 0.0 || (b - a).abs() < tol {
            converged = true;
            break;
        }
        let mut s = if fa != fc && fb != fc {
            a * fb * fc / ((fa - fb) * (fa - fc)) + b * fa * fc / ((fb - fa) * (fb - fc)) + c * fa * fb / ((fc - fa) * (fc - fb))
        } else {
            b - fb * (b - a) / (fb - fa)
        };
        let lo = (3.0 * a + b) / 4.0;
        let cond1 = !((s > lo.min(b)) && (s < lo.max(b)));
        let cond2 = mflag && (s - b).abs() >= (b - c).abs() / 2.0;
        let cond3 = !mflag && (s - b).abs() >= (c - d).abs() / 2.0;
        let cond4 = mflag && (b - c).abs() < tol;
        let cond5 = !mflag && (c - d).abs() < tol;
        if cond1 || cond2 || cond3 || cond4 || cond5 {
            s = 0.5 * (a + b);
            mflag = true;
        } else {
            mflag = false;
        }
        let fs = f(s);
        evals += 1;
        d = c;
        c = b;
        fc = fb;
        if fa * fs < 0.0 {
            b = s;
            fb = fs;
        } else {
            a = s;
            fa = fs;
        }
        if fa.abs() < fb.abs() {
            std::mem::swap(&mut a, &mut b);
            std::mem::swap(&mut fa, &mut fb);
        }
    }
    Ok(OptimResult { x: vec![b], value: fb, iterations, evaluations: evals, converged })
}

fn numeric_gradient(f: &dyn Fn(&[f64]) -> f64, x: &[f64]) -> Vec<f64> {
    (0..x.len())
        .map(|i| {
            let h = 1e-6 * (1.0 + x[i].abs());
            let mut xp = x.to_vec();
            xp[i] += h;
            let mut xm = x.to_vec();
            xm[i] -= h;
            (f(&xp) - f(&xm)) / (2.0 * h)
        })
        .collect()
}

/// Quasi-Newton BFGS with a backtracking Armijo line search and numeric gradient (`fminunc`).
pub fn bfgs(f: &dyn Fn(&[f64]) -> f64, x0: &[f64], tol: f64, max_iter: usize) -> OptimResult {
    let n = x0.len();
    let mut x = x0.to_vec();
    let mut fx = f(&x);
    let mut evals = 1;
    let mut g = numeric_gradient(f, &x);
    evals += 2 * n;
    let mut h = Mat::identity(n);
    let mut iterations = 0;
    let mut converged = false;
    for it in 0..max_iter.max(1) {
        iterations = it + 1;
        let gnorm = g.iter().map(|v| v * v).sum::<f64>().sqrt();
        if gnorm < tol {
            converged = true;
            break;
        }
        let dir: Vec<f64> = h.mul_vec(&g).iter().map(|v| -v).collect();
        let slope: f64 = dir.iter().zip(&g).map(|(a, b)| a * b).sum();
        let dir = if slope >= 0.0 { g.iter().map(|v| -v).collect::<Vec<_>>() } else { dir };
        let slope = dir.iter().zip(&g).map(|(a, b)| a * b).sum::<f64>();
        let mut alpha = 1.0;
        let mut x_new = x.clone();
        let mut f_new = fx;
        for _ in 0..60 {
            x_new = x.iter().zip(&dir).map(|(a, d)| a + alpha * d).collect();
            f_new = f(&x_new);
            evals += 1;
            if f_new <= fx + 1e-4 * alpha * slope {
                break;
            }
            alpha *= 0.5;
        }
        let g_new = numeric_gradient(f, &x_new);
        evals += 2 * n;
        let s: Vec<f64> = x_new.iter().zip(&x).map(|(a, b)| a - b).collect();
        let y: Vec<f64> = g_new.iter().zip(&g).map(|(a, b)| a - b).collect();
        let sy: f64 = s.iter().zip(&y).map(|(a, b)| a * b).sum();
        if sy > 1e-12 {
            let rho = 1.0 / sy;
            // H ← (I − ρ s yᵀ) H (I − ρ y sᵀ) + ρ s sᵀ
            let mut left = Mat::identity(n);
            for i in 0..n {
                for j in 0..n {
                    let v = left.get(i, j) - rho * s[i] * y[j];
                    left.set(i, j, v);
                }
            }
            let right = left.transpose();
            let mut hn = left.matmul(&h).and_then(|m| m.matmul(&right)).unwrap_or_else(|_| Mat::identity(n));
            for i in 0..n {
                for j in 0..n {
                    let v = hn.get(i, j) + rho * s[i] * s[j];
                    hn.set(i, j, v);
                }
            }
            h = hn;
        }
        let step: f64 = s.iter().map(|v| v.abs()).fold(0.0, f64::max);
        x = x_new;
        fx = f_new;
        g = g_new;
        if step < 1e-12 {
            converged = true;
            break;
        }
    }
    OptimResult { x, value: fx, iterations, evaluations: evals, converged }
}

/// Non-negative least squares by the Lawson–Hanson active-set algorithm (`lsqnonneg`).
pub fn nnls(a: &Mat, b: &[f64], max_iter: usize) -> DspResult<Vec<f64>> {
    let (m, n) = (a.rows, a.cols);
    if b.len() != m {
        return Err(DspError::InvalidArgument("lsqnonneg needs b with one entry per row of A".into()));
    }
    let mut x = vec![0.0; n];
    let mut passive = vec![false; n];
    let at = a.transpose();
    let residual = |x: &[f64]| -> Vec<f64> {
        let ax = a.mul_vec(x);
        (0..m).map(|i| b[i] - ax[i]).collect()
    };
    let mut w = at.mul_vec(&residual(&x));
    let tol = 1e-10 * (1.0 + w.iter().map(|v| v.abs()).fold(0.0, f64::max));
    for _ in 0..max_iter.max(1) {
        let candidate = (0..n).filter(|&j| !passive[j]).max_by(|p, q| w[*p].total_cmp(&w[*q]));
        let j = match candidate {
            Some(j) if w[j] > tol => j,
            _ => break,
        };
        passive[j] = true;
        loop {
            // least squares on the passive set
            let cols: Vec<usize> = (0..n).filter(|&k| passive[k]).collect();
            let mut sub = Mat::zeros(m, cols.len());
            for (ci, &k) in cols.iter().enumerate() {
                for i in 0..m {
                    sub.set(i, ci, a.get(i, k));
                }
            }
            let z = crate::linalg::lstsq(&sub, b)?;
            if z.iter().all(|v| *v > 0.0) {
                for (ci, &k) in cols.iter().enumerate() {
                    x[k] = z[ci];
                }
                break;
            }
            // step toward z while keeping feasibility
            let mut alpha = f64::INFINITY;
            for (ci, &k) in cols.iter().enumerate() {
                if z[ci] <= 0.0 {
                    let ratio = x[k] / (x[k] - z[ci]);
                    alpha = alpha.min(ratio);
                }
            }
            for (ci, &k) in cols.iter().enumerate() {
                x[k] += alpha * (z[ci] - x[k]);
                if x[k] <= 1e-12 {
                    x[k] = 0.0;
                    passive[k] = false;
                }
            }
            if cols.iter().all(|&k| !passive[k]) {
                break;
            }
        }
        w = at.mul_vec(&residual(&x));
    }
    Ok(x)
}

/// Linear programming `min cᵀx` subject to `A_ub x ≤ b_ub`, `x ≥ 0` by the dense two-phase simplex (`linprog`).
pub fn linprog(c: &[f64], a_ub: &Mat, b_ub: &[f64]) -> DspResult<OptimResult> {
    let n = c.len();
    let m = a_ub.rows;
    if a_ub.cols != n || b_ub.len() != m {
        return Err(DspError::InvalidArgument("linprog shape mismatch".into()));
    }
    // Phase 1 handles negative right-hand sides with artificial variables.
    let n_art = b_ub.iter().filter(|v| **v < 0.0).count();
    let width = n + m + n_art + 1;
    let mut tableau = vec![vec![0.0; width]; m + 1];
    let mut basis = vec![0usize; m];
    let mut art_index = n + m;
    let mut artificial_rows = Vec::new();
    for i in 0..m {
        let sign = if b_ub[i] < 0.0 { -1.0 } else { 1.0 };
        for j in 0..n {
            tableau[i][j] = sign * a_ub.get(i, j);
        }
        tableau[i][n + i] = sign; // slack
        tableau[i][width - 1] = sign * b_ub[i];
        if sign < 0.0 {
            tableau[i][art_index] = 1.0;
            basis[i] = art_index;
            artificial_rows.push(i);
            art_index += 1;
        } else {
            basis[i] = n + i;
        }
    }
    let pivot = |t: &mut Vec<Vec<f64>>, basis: &mut Vec<usize>, row: usize, col: usize| {
        let p = t[row][col];
        for v in t[row].iter_mut() {
            *v /= p;
        }
        for r in 0..t.len() {
            if r != row && t[r][col] != 0.0 {
                let f = t[r][col];
                for j in 0..t[r].len() {
                    t[r][j] -= f * t[row][j];
                }
            }
        }
        basis[row] = col;
    };
    let max_pivots = (50 * (n + m)).max(2000);
    let run_simplex = |t: &mut Vec<Vec<f64>>, basis: &mut Vec<usize>, allowed: &dyn Fn(usize) -> bool| -> DspResult<()> {
        let mut stalled = 0usize;
        let mut last_obj = f64::INFINITY;
        for _ in 0..max_pivots {
            let obj_row = t.len() - 1;
            let w = t[0].len();
            let obj = t[obj_row][w - 1];
            if (obj - last_obj).abs() < 1e-12 {
                stalled += 1
            } else {
                stalled = 0
            }
            last_obj = obj;
            // Dantzig's rule, Bland's rule once the objective stalls (prevents cycling)
            let col = if stalled > 20 {
                (0..w - 1).find(|&j| allowed(j) && t[obj_row][j] < -1e-10)
            } else {
                (0..w - 1).filter(|&j| allowed(j) && t[obj_row][j] < -1e-10).min_by(|a, b| t[obj_row][*a].total_cmp(&t[obj_row][*b]))
            };
            let col = match col {
                Some(c) => c,
                None => return Ok(()),
            };
            let mut best: Option<(usize, f64)> = None;
            for r in 0..obj_row {
                if t[r][col] > 1e-12 {
                    let ratio = t[r][w - 1] / t[r][col];
                    // ties broken by the smallest basis index (Bland) to avoid cycling
                    let better = match best {
                        None => true,
                        Some((br, b)) => ratio < b - 1e-15 || ((ratio - b).abs() <= 1e-15 && basis[r] < basis[br]),
                    };
                    if better {
                        best = Some((r, ratio));
                    }
                }
            }
            match best {
                Some((row, _)) => pivot(t, basis, row, col),
                None => return Err(DspError::InvalidArgument("linear program is unbounded".into())),
            }
        }
        Err(DspError::InvalidArgument("simplex did not converge".into()))
    };
    let mut iterations = 0;
    if n_art > 0 {
        // phase 1 objective: minimise the sum of artificials
        for j in 0..width {
            tableau[m][j] = 0.0;
        }
        for &r in &artificial_rows {
            for j in 0..width {
                tableau[m][j] -= tableau[r][j];
            }
            tableau[m][basis[r]] = 0.0;
        }
        run_simplex(&mut tableau, &mut basis, &|_| true)?;
        iterations += 1;
        if tableau[m][width - 1].abs() > 1e-7 {
            return Err(DspError::InvalidArgument("linear program is infeasible".into()));
        }
    }
    // phase 2 objective
    for j in 0..width {
        tableau[m][j] = 0.0;
    }
    for j in 0..n {
        tableau[m][j] = c[j];
    }
    for i in 0..m {
        let bj = basis[i];
        if tableau[m][bj] != 0.0 {
            let f = tableau[m][bj];
            for j in 0..width {
                tableau[m][j] -= f * tableau[i][j];
            }
        }
    }
    run_simplex(&mut tableau, &mut basis, &|j| j < n + m)?;
    iterations += 1;
    let mut x = vec![0.0; n];
    for i in 0..m {
        if basis[i] < n {
            x[basis[i]] = tableau[i][width - 1];
        }
    }
    let value: f64 = c.iter().zip(&x).map(|(a, b)| a * b).sum();
    Ok(OptimResult { x, value, iterations, evaluations: 0, converged: true })
}

/// Constrained minimisation by an increasing quadratic penalty around Nelder–Mead (`fmincon`
/// substitute): bounds `lower ≤ x ≤ upper` and inequality constraints `g_i(x) ≤ 0`.
pub fn fmincon_penalty(
    f: &dyn Fn(&[f64]) -> f64,
    x0: &[f64],
    lower: &[f64],
    upper: &[f64],
    constraints: &[&dyn Fn(&[f64]) -> f64],
    max_iter: usize,
) -> OptimResult {
    let mut x = x0.to_vec();
    for i in 0..x.len() {
        if i < lower.len() && i < upper.len() {
            x[i] = x[i].clamp(lower[i], upper[i]);
        }
    }
    let mut mu = 10.0;
    let mut result = OptimResult { x: x.clone(), value: f(&x), ..Default::default() };
    for round in 0..8 {
        let penalised = |p: &[f64]| -> f64 {
            let mut pen = 0.0;
            for i in 0..p.len() {
                if i < lower.len() && p[i] < lower[i] {
                    pen += (lower[i] - p[i]).powi(2);
                }
                if i < upper.len() && p[i] > upper[i] {
                    pen += (p[i] - upper[i]).powi(2);
                }
            }
            for g in constraints {
                let v = g(p);
                if v > 0.0 {
                    pen += v * v;
                }
            }
            f(p) + mu * pen
        };
        let r = nelder_mead(&penalised, &x, 1e-10, 1e-12, max_iter);
        x = r.x.clone();
        result = OptimResult {
            x: x.clone(),
            value: f(&x),
            iterations: result.iterations + r.iterations,
            evaluations: result.evaluations + r.evaluations,
            converged: r.converged,
        };
        let violation: f64 = constraints.iter().map(|g| g(&x).max(0.0)).sum::<f64>()
            + (0..x.len())
                .map(|i| {
                    let lo = if i < lower.len() { (lower[i] - x[i]).max(0.0) } else { 0.0 };
                    let hi = if i < upper.len() { (x[i] - upper[i]).max(0.0) } else { 0.0 };
                    lo + hi
                })
                .sum::<f64>();
        if violation < 1e-8 && round > 0 {
            break;
        }
        mu *= 10.0;
    }
    for i in 0..x.len() {
        if i < lower.len() && i < upper.len() {
            x[i] = x[i].clamp(lower[i], upper[i]);
        }
    }
    result.x = x.clone();
    result.value = f(&x);
    result
}

/// Particle swarm optimisation within bounds (`particleswarm`).
pub fn particle_swarm(f: &dyn Fn(&[f64]) -> f64, lower: &[f64], upper: &[f64], swarm: usize, iterations: usize, seed: u64) -> OptimResult {
    let d = lower.len().min(upper.len());
    let mut rng = Rng::new(seed);
    let swarm = swarm.max(4);
    let mut pos: Vec<Vec<f64>> = (0..swarm).map(|_| (0..d).map(|i| lower[i] + (upper[i] - lower[i]) * rng.uniform()).collect()).collect();
    let mut vel: Vec<Vec<f64>> = vec![vec![0.0; d]; swarm];
    let mut best_pos = pos.clone();
    let mut best_val: Vec<f64> = pos.iter().map(|p| f(p)).collect();
    let mut evals = swarm;
    let mut g_idx = (0..swarm).min_by(|a, b| best_val[*a].total_cmp(&best_val[*b])).unwrap_or(0);
    let mut g_pos = best_pos[g_idx].clone();
    let mut g_val = best_val[g_idx];
    let (w, c1, c2) = (0.729, 1.49445, 1.49445);
    for _ in 0..iterations.max(1) {
        for p in 0..swarm {
            for i in 0..d {
                let r1 = rng.uniform();
                let r2 = rng.uniform();
                vel[p][i] = w * vel[p][i] + c1 * r1 * (best_pos[p][i] - pos[p][i]) + c2 * r2 * (g_pos[i] - pos[p][i]);
                pos[p][i] = (pos[p][i] + vel[p][i]).clamp(lower[i], upper[i]);
            }
            let v = f(&pos[p]);
            evals += 1;
            if v < best_val[p] {
                best_val[p] = v;
                best_pos[p] = pos[p].clone();
                if v < g_val {
                    g_val = v;
                    g_pos = pos[p].clone();
                    g_idx = p;
                }
            }
        }
    }
    let _ = g_idx;
    OptimResult { x: g_pos, value: g_val, iterations, evaluations: evals, converged: true }
}

/// Linear programme with free variables, `min cᵀx` subject to `A x ≤ b`, solved through its dual
/// (`min bᵀu` s.t. `Aᵀu = -c`, `u ≥ 0`), which suits problems with far more constraints than
/// variables (minimax filter design). The primal solution comes from the active constraints.
pub fn linprog_free(c: &[f64], a: &Mat, b: &[f64]) -> DspResult<OptimResult> {
    let n = c.len();
    let m = a.rows;
    if a.cols != n || b.len() != m {
        return Err(DspError::InvalidArgument("linprog shape mismatch".into()));
    }
    // dual equality Aᵀu = -c written as Aᵀu ≤ -c and -Aᵀu ≤ c
    let mut a_d = Mat::zeros(2 * n, m);
    let mut b_d = vec![0.0; 2 * n];
    for j in 0..n {
        for i in 0..m {
            a_d.set(j, i, a.get(i, j));
            a_d.set(n + j, i, -a.get(i, j));
        }
        b_d[j] = -c[j];
        b_d[n + j] = c[j];
    }
    let dual = linprog(b, &a_d, &b_d)?;
    // active primal constraints: those with a positive dual value
    let mut active: Vec<usize> = (0..m).filter(|&i| dual.x[i] > 1e-9).collect();
    if active.is_empty() {
        return Err(DspError::InvalidArgument("the linear programme has no active constraints (unbounded primal?)".into()));
    }
    if active.len() < n {
        // degenerate vertex: add the constraints closest to activity by slack value until square
        let mut rest: Vec<(usize, f64)> = (0..m).filter(|i| !active.contains(i)).map(|i| (i, dual.x[i])).collect();
        rest.sort_by(|p, q| q.1.by_value(&p.1));
        for (i, _) in rest.into_iter().take(n - active.len()) {
            active.push(i);
        }
    }
    let rows: Vec<Vec<f64>> = active.iter().map(|&i| (0..n).map(|j| a.get(i, j)).collect()).collect();
    let rhs: Vec<f64> = active.iter().map(|&i| b[i]).collect();
    let a_b = Mat::from_rows(&rows);
    let x = crate::matrix::pinv(&a_b)?.mul_vec(&rhs);
    let value: f64 = c.iter().zip(&x).map(|(p, q)| p * q).sum();
    Ok(OptimResult { x, value, iterations: dual.iterations, evaluations: 0, converged: true })
}

/// Real-coded genetic algorithm (MATLAB `ga`): tournament selection, blend (BLX-α) crossover,
/// Gaussian mutation shrinking over the generations, and elitism (the best two survive). Minimises
/// `f` inside the box `lower..upper`.
pub fn genetic_algorithm(f: &dyn Fn(&[f64]) -> f64, lower: &[f64], upper: &[f64], population: usize, generations: usize, seed: u64) -> OptimResult {
    let d = lower.len().min(upper.len());
    let mut rng = Rng::new(seed);
    let population = population.max(8);
    let mut pop: Vec<Vec<f64>> = (0..population).map(|_| (0..d).map(|i| lower[i] + (upper[i] - lower[i]) * rng.uniform()).collect()).collect();
    let mut fitness: Vec<f64> = pop.iter().map(|x| f(x)).collect();
    let mut evals = population;
    let generations = generations.max(1);
    let mut best = (f64::INFINITY, vec![0.0; d]);
    for g in 0..generations {
        // elitism
        let mut order: Vec<usize> = (0..population).collect();
        order.sort_by(|a, b| fitness[*a].by_value(&fitness[*b]));
        if fitness[order[0]] < best.0 {
            best = (fitness[order[0]], pop[order[0]].clone());
        }
        let mut next: Vec<Vec<f64>> = vec![pop[order[0]].clone(), pop[order[1]].clone()];
        let sigma_scale = 0.2 * (1.0 - g as f64 / generations as f64) + 0.01;
        let tournament = |rng: &mut Rng, fitness: &[f64]| -> usize {
            let a = (rng.uniform() * population as f64) as usize % population;
            let b = (rng.uniform() * population as f64) as usize % population;
            if fitness[a] <= fitness[b] { a } else { b }
        };
        while next.len() < population {
            let pa = tournament(&mut rng, &fitness);
            let pb = tournament(&mut rng, &fitness);
            let mut child = vec![0.0; d];
            for i in 0..d {
                // BLX-0.5 crossover
                let (lo, hi) = (pop[pa][i].min(pop[pb][i]), pop[pa][i].max(pop[pb][i]));
                let span = hi - lo;
                let mut v = lo - 0.5 * span + (span * 2.0) * rng.uniform();
                // mutation with probability 1/d
                if rng.uniform() < 1.0 / d.max(1) as f64 {
                    v += rng.normal() * sigma_scale * (upper[i] - lower[i]);
                }
                child[i] = v.clamp(lower[i], upper[i]);
            }
            next.push(child);
        }
        pop = next;
        fitness = pop.iter().map(|x| f(x)).collect();
        evals += population;
    }
    let order: Vec<usize> = {
        let mut o: Vec<usize> = (0..population).collect();
        o.sort_by(|a, b| fitness[*a].by_value(&fitness[*b]));
        o
    };
    if fitness[order[0]] < best.0 {
        best = (fitness[order[0]], pop[order[0]].clone());
    }
    OptimResult { x: best.1, value: best.0, iterations: generations, evaluations: evals, converged: true }
}

/// Dormand–Prince 5(4) adaptive integration of `y' = f(t, y)` (`ode45`). Returns the accepted
/// steps as (times, states) and optionally dense output on `output_times` by cubic Hermite interpolation.
pub fn ode45(
    f: &dyn Fn(f64, &[f64]) -> Vec<f64>,
    t0: f64,
    t1: f64,
    y0: &[f64],
    rel_tol: f64,
    abs_tol: f64,
    output_times: Option<&[f64]>,
) -> DspResult<(Vec<f64>, Vec<Vec<f64>>)> {
    if !(t1 > t0) {
        return Err(DspError::InvalidArgument("ode45 needs t1 > t0".into()));
    }
    let n = y0.len();
    let a21 = 1.0 / 5.0;
    let (a31, a32) = (3.0 / 40.0, 9.0 / 40.0);
    let (a41, a42, a43) = (44.0 / 45.0, -56.0 / 15.0, 32.0 / 9.0);
    let (a51, a52, a53, a54) = (19372.0 / 6561.0, -25360.0 / 2187.0, 64448.0 / 6561.0, -212.0 / 729.0);
    let (a61, a62, a63, a64, a65) = (9017.0 / 3168.0, -355.0 / 33.0, 46732.0 / 5247.0, 49.0 / 176.0, -5103.0 / 18656.0);
    let (b1, b3, b4, b5, b6) = (35.0 / 384.0, 500.0 / 1113.0, 125.0 / 192.0, -2187.0 / 6784.0, 11.0 / 84.0);
    let (e1, e3, e4, e5, e6, e7) = (71.0 / 57600.0, -71.0 / 16695.0, 71.0 / 1920.0, -17253.0 / 339200.0, 22.0 / 525.0, -1.0 / 40.0);
    let mut t = t0;
    let mut y = y0.to_vec();
    let mut h = ((t1 - t0) / 100.0).max(1e-9);
    let mut times = vec![t0];
    let mut states = vec![y.clone()];
    let mut derivs = vec![f(t0, &y)];
    let add = |a: &[f64], terms: &[(f64, &Vec<f64>)], h: f64| -> Vec<f64> {
        (0..n).map(|i| a[i] + h * terms.iter().map(|(c, k)| c * k[i]).sum::<f64>()).collect()
    };
    let mut steps = 0;
    while t < t1 {
        if steps > 200_000 {
            return Err(DspError::InvalidArgument("ode45 exceeded the step limit (stiff problem?)".into()));
        }
        steps += 1;
        if t + h > t1 {
            h = t1 - t;
        }
        let k1 = f(t, &y);
        let k2 = f(t + a21 * h, &add(&y, &[(a21, &k1)], h));
        let k3 = f(t + 0.3 * h, &add(&y, &[(a31, &k1), (a32, &k2)], h));
        let k4 = f(t + 0.8 * h, &add(&y, &[(a41, &k1), (a42, &k2), (a43, &k3)], h));
        let k5 = f(t + 8.0 / 9.0 * h, &add(&y, &[(a51, &k1), (a52, &k2), (a53, &k3), (a54, &k4)], h));
        let k6 = f(t + h, &add(&y, &[(a61, &k1), (a62, &k2), (a63, &k3), (a64, &k4), (a65, &k5)], h));
        let y_new = add(&y, &[(b1, &k1), (b3, &k3), (b4, &k4), (b5, &k5), (b6, &k6)], h);
        let k7 = f(t + h, &y_new);
        let mut err: f64 = 0.0;
        for i in 0..n {
            let e = h * (e1 * k1[i] + e3 * k3[i] + e4 * k4[i] + e5 * k5[i] + e6 * k6[i] + e7 * k7[i]);
            let scale = abs_tol + rel_tol * y[i].abs().max(y_new[i].abs());
            err = err.max((e / scale).abs());
        }
        if err <= 1.0 || h < 1e-12 {
            t += h;
            y = y_new;
            times.push(t);
            states.push(y.clone());
            derivs.push(k7);
        }
        let factor = if err == 0.0 { 5.0 } else { (0.9 * err.powf(-0.2)).clamp(0.2, 5.0) };
        h *= factor;
    }
    match output_times {
        None => Ok((times, states)),
        Some(out) => {
            let mut result = Vec::with_capacity(out.len());
            for &tq in out {
                let tq = tq.clamp(t0, t1);
                let idx = times.partition_point(|v| *v <= tq).saturating_sub(1).min(times.len() - 2);
                let (ta, tb) = (times[idx], times[idx + 1]);
                let hstep = tb - ta;
                let s = if hstep > 0.0 { (tq - ta) / hstep } else { 0.0 };
                let h00 = 2.0 * s * s * s - 3.0 * s * s + 1.0;
                let h10 = s * s * s - 2.0 * s * s + s;
                let h01 = -2.0 * s * s * s + 3.0 * s * s;
                let h11 = s * s * s - s * s;
                let row: Vec<f64> = (0..n)
                    .map(|i| h00 * states[idx][i] + h10 * hstep * derivs[idx][i] + h01 * states[idx + 1][i] + h11 * hstep * derivs[idx + 1][i])
                    .collect();
                result.push(row);
            }
            Ok((out.to_vec(), result))
        }
    }
}

/// Right-hand side built from expressions in `t` and `y1 … yn` (one expression per state).
pub struct ExpressionSystem {
    exprs: Vec<Expr>,
}

impl ExpressionSystem {
    pub fn parse(expressions: &[String]) -> DspResult<ExpressionSystem> {
        let exprs = expressions.iter().map(|e| parse(e)).collect::<DspResult<Vec<_>>>()?;
        Ok(ExpressionSystem { exprs })
    }
    pub fn eval(&self, t: f64, y: &[f64]) -> Vec<f64> {
        let names = ["y1", "y2", "y3", "y4", "y5", "y6", "y7", "y8", "y9"];
        let mut env = Env::new();
        env.insert("t", t);
        for (i, v) in y.iter().enumerate().take(9) {
            env.insert(names[i], *v);
        }
        env.insert("y", y.first().copied().unwrap_or(0.0));
        self.exprs.iter().map(|e| e.eval(&env).unwrap_or(f64::NAN)).collect()
    }
}

/// Objective from an expression in `x1 … xn` (and `x` for one dimension).
pub struct ExpressionObjective {
    expr: Expr,
}

impl ExpressionObjective {
    pub fn parse(expression: &str) -> DspResult<ExpressionObjective> {
        Ok(ExpressionObjective { expr: parse(expression)? })
    }
    pub fn eval(&self, x: &[f64]) -> f64 {
        let names = ["x1", "x2", "x3", "x4", "x5", "x6", "x7", "x8", "x9"];
        let mut env = Env::new();
        for (i, v) in x.iter().enumerate().take(9) {
            env.insert(names[i], *v);
        }
        env.insert("x", x.first().copied().unwrap_or(0.0));
        self.expr.eval(&env).unwrap_or(f64::NAN)
    }
}

/// Adaptive Simpson quadrature (`integral`).
pub fn integral(f: &dyn Fn(f64) -> f64, a: f64, b: f64, tol: f64) -> f64 {
    fn simpson(_f: &dyn Fn(f64) -> f64, a: f64, b: f64, fa: f64, fm: f64, fb: f64) -> f64 {
        (b - a) / 6.0 * (fa + 4.0 * fm + fb)
    }
    fn recurse(f: &dyn Fn(f64) -> f64, a: f64, b: f64, fa: f64, fm: f64, fb: f64, whole: f64, tol: f64, depth: usize) -> f64 {
        let m = 0.5 * (a + b);
        let lm = 0.5 * (a + m);
        let rm = 0.5 * (m + b);
        let flm = f(lm);
        let frm = f(rm);
        let left = simpson(f, a, m, fa, flm, fm);
        let right = simpson(f, m, b, fm, frm, fb);
        if depth > 40 || (left + right - whole).abs() <= 15.0 * tol {
            left + right + (left + right - whole) / 15.0
        } else {
            recurse(f, a, m, fa, flm, fm, left, tol / 2.0, depth + 1) + recurse(f, m, b, fm, frm, fb, right, tol / 2.0, depth + 1)
        }
    }
    let fa = f(a);
    let fb = f(b);
    let fm = f(0.5 * (a + b));
    let whole = simpson(f, a, b, fa, fm, fb);
    recurse(f, a, b, fa, fm, fb, whole, tol.max(1e-14), 0)
}

#[cfg(test)]
mod tests {
    use super::*;

    fn rosenbrock(x: &[f64]) -> f64 {
        (1.0 - x[0]).powi(2) + 100.0 * (x[1] - x[0] * x[0]).powi(2)
    }

    #[test]
    fn unconstrained_minimisers() {
        let r = nelder_mead(&rosenbrock, &[-1.2, 1.0], 1e-10, 1e-12, 5000);
        assert!((r.x[0] - 1.0).abs() < 1e-4 && (r.x[1] - 1.0).abs() < 1e-4, "{r:?}");
        let b = bfgs(&rosenbrock, &[-1.2, 1.0], 1e-8, 500);
        assert!((b.x[0] - 1.0).abs() < 1e-4 && (b.x[1] - 1.0).abs() < 1e-4, "{b:?}");
        let m = fminbnd(&|x| (x - 2.0).powi(2) + (x * 3.0).sin(), 0.0, 4.0, 1e-10, 200);
        let expected = nelder_mead(&|v| (v[0] - 2.0).powi(2) + (v[0] * 3.0).sin(), &[m.x[0]], 1e-12, 1e-14, 500);
        assert!((m.x[0] - expected.x[0]).abs() < 1e-6);
        let z = fzero(&|x| x * x - 2.0, 0.0, 2.0, 1e-12, 200).unwrap();
        assert!((z.x[0] - 2f64.sqrt()).abs() < 1e-10);
        let z2 = fzero(&|x| x.cos() - x, 0.5, 0.6, 1e-12, 200).unwrap();
        assert!((z2.x[0] - 0.7390851332).abs() < 1e-8);
    }

    #[test]
    fn constrained_and_linear() {
        let a = Mat::from_rows(&[vec![1.0, 2.0], vec![3.0, 1.0], vec![1.0, 1.0]]);
        let x = nnls(&a, &[1.0, 2.0, -1.0], 100).unwrap();
        assert!(x.iter().all(|v| *v >= 0.0));
        let unconstrained = crate::linalg::lstsq(&a, &[1.0, 2.0, -1.0]).unwrap();
        let res = |x: &[f64]| a.mul_vec(x).iter().zip([1.0, 2.0, -1.0]).map(|(p, b)| (p - b).powi(2)).sum::<f64>();
        assert!(res(&x) >= res(&unconstrained) - 1e-12);
        // max 3x + 2y s.t. x + y ≤ 4, x + 3y ≤ 6, x,y ≥ 0  → x = 4, y = 0, value 12
        let lp = linprog(&[-3.0, -2.0], &Mat::from_rows(&[vec![1.0, 1.0], vec![1.0, 3.0]]), &[4.0, 6.0]).unwrap();
        assert!((lp.x[0] - 4.0).abs() < 1e-9 && lp.x[1].abs() < 1e-9 && (lp.value + 12.0).abs() < 1e-9, "{lp:?}");
        // with a ≥ constraint written as −x − y ≤ −1
        let lp2 = linprog(&[1.0, 1.0], &Mat::from_rows(&[vec![-1.0, -1.0], vec![1.0, 0.0]]), &[-1.0, 3.0]).unwrap();
        assert!((lp2.value - 1.0).abs() < 1e-9, "{lp2:?}");
        let g = |x: &[f64]| x[0] + x[1] - 1.0; // x + y ≤ 1
        let r = fmincon_penalty(&|x| (x[0] - 2.0).powi(2) + (x[1] - 2.0).powi(2), &[0.0, 0.0], &[0.0, 0.0], &[5.0, 5.0], &[&g], 2000);
        assert!((r.x[0] - 0.5).abs() < 1e-3 && (r.x[1] - 0.5).abs() < 1e-3, "{r:?}");
        let ps = particle_swarm(&rosenbrock, &[-3.0, -3.0], &[3.0, 3.0], 40, 300, 7);
        assert!(ps.value < 1e-3, "{ps:?}");
    }

    #[test]
    fn free_variable_lp_through_the_dual() {
        // min x + y  s.t.  x ≥ 1, y ≥ 2, x + y ≤ 10, x - y ≤ 5  (x, y free)
        let a = Mat::from_rows(&[vec![-1.0, 0.0], vec![0.0, -1.0], vec![1.0, 1.0], vec![1.0, -1.0]]);
        let r = linprog_free(&[1.0, 1.0], &a, &[-1.0, -2.0, 10.0, 5.0]).unwrap();
        assert!((r.x[0] - 1.0).abs() < 1e-9 && (r.x[1] - 2.0).abs() < 1e-9, "{:?}", r.x);
        assert!((r.value - 3.0).abs() < 1e-9);
    }

    #[test]
    fn genetic_algorithm_finds_the_rosenbrock_valley() {
        let rosen = |x: &[f64]| (1.0 - x[0]).powi(2) + 100.0 * (x[1] - x[0] * x[0]).powi(2);
        let r = genetic_algorithm(&rosen, &[-3.0, -3.0], &[3.0, 3.0], 120, 300, 5);
        assert!(r.value < 0.05, "ga value {} at {:?}", r.value, r.x);
        assert!((r.x[0] - 1.0).abs() < 0.3 && (r.x[1] - 1.0).abs() < 0.4);
    }

    #[test]
    fn ode45_matches_exact_solution() {
        // y' = -2y + sin(t), y(0) = 1
        let f = |t: f64, y: &[f64]| vec![-2.0 * y[0] + t.sin()];
        let exact = |t: f64| -> f64 { (1.0 + 1.0 / 5.0) * (-2.0 * t).exp() + (2.0 * t.sin() - t.cos()) / 5.0 };
        let out: Vec<f64> = (0..=20).map(|i| i as f64 * 0.5).collect();
        let (times, states) = ode45(&f, 0.0, 10.0, &[1.0], 1e-8, 1e-10, Some(&out)).unwrap();
        assert_eq!(times.len(), 21);
        for (t, s) in times.iter().zip(&states) {
            assert!((s[0] - exact(*t)).abs() < 1e-6, "t={t} {} vs {}", s[0], exact(*t));
        }
        // harmonic oscillator as a system from expressions
        let sys = ExpressionSystem::parse(&["y2".to_string(), "-y1".to_string()]).unwrap();
        let (_, states) = ode45(&|t, y| sys.eval(t, y), 0.0, std::f64::consts::PI, &[1.0, 0.0], 1e-9, 1e-12, Some(&[std::f64::consts::PI])).unwrap();
        assert!((states[0][0] + 1.0).abs() < 1e-6 && states[0][1].abs() < 1e-6);
        let obj = ExpressionObjective::parse("(x1-1)^2 + (x2+2)^2").unwrap();
        let r = nelder_mead(&|x| obj.eval(x), &[0.0, 0.0], 1e-10, 1e-12, 2000);
        assert!((r.x[0] - 1.0).abs() < 1e-5 && (r.x[1] + 2.0).abs() < 1e-5);
        let area = integral(&|x| x.sin(), 0.0, std::f64::consts::PI, 1e-10);
        assert!((area - 2.0).abs() < 1e-8);
    }
}
