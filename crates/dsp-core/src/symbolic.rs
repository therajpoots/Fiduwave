//! Symbolic helpers on top of `expr.rs` (MATLAB Symbolic Math Toolbox subset): rule-based
//! antiderivatives (`int`), polynomial expansion (`expand`), real factorisation (`factor`),
//! equation solving (`solve`, polynomial and numeric), limits (`limit`, numeric), Laplace and
//! z-transform tables (`laplace`, `ztrans`) and partial fractions (`residue`).

use crate::ByValue;
use crate::expr::{Env, Expr, Func};
pub use crate::integrate::{definite_integral, integrate};
use crate::transforms::polynomial_roots;
use crate::{Complex64, DspError, DspResult};

fn num(v: f64) -> Expr {
    Expr::Num(v)
}

fn var(v: &str) -> Expr {
    Expr::Var(v.to_string())
}

/// A polynomial as an expression, highest power first. When every part is negative, one sign stands
/// in front of all of it.
pub(crate) fn polynomial(ascending: &[f64], v: &str) -> Expr {
    let parts: Vec<(usize, f64)> = ascending.iter().copied().enumerate().rev().filter(|(_, c)| c.abs() > 1e-14).collect();
    if parts.len() > 1 && parts.iter().all(|(_, c)| *c < 0.0) {
        return Expr::Neg(Box::new(polynomial(&ascending.iter().map(|c| -c).collect::<Vec<_>>(), v)));
    }
    let term = |k: usize, c: f64| {
        let power = match k {
            0 => return num(c),
            1 => var(v),
            k => Expr::Pow(Box::new(var(v)), Box::new(num(k as f64))),
        };
        match c {
            1.0 => power,
            -1.0 => Expr::Neg(Box::new(power)),
            c => Expr::Mul(Box::new(num(c)), Box::new(power)),
        }
    };
    let mut sum: Option<Expr> = None;
    for (k, c) in parts {
        sum = Some(match sum {
            None => term(k, c),
            Some(s) if c < 0.0 => Expr::Sub(Box::new(s), Box::new(term(k, -c))),
            Some(s) => Expr::Add(Box::new(s), Box::new(term(k, c))),
        });
    }
    sum.unwrap_or_else(|| num(0.0))
}

fn contains_var(e: &Expr, v: &str) -> bool {
    e.variables().iter().any(|name| name == v)
}

/// Constant value of an expression without the variable, if it evaluates.
pub(crate) fn constant(e: &Expr, v: &str) -> Option<f64> {
    if contains_var(e, v) {
        return None;
    }
    e.eval(&Env::new()).ok()
}

/// Linear coefficients (a, b) when `e = a·v + b`.
pub(crate) fn linear(e: &Expr, v: &str) -> Option<(f64, f64)> {
    let p = to_polynomial(e, v)?;
    match p.len() {
        1 => Some((0.0, p[0])),
        2 => Some((p[1], p[0])),
        _ => None,
    }
}

// ---------------------------------------------------------------------------------------------
// Polynomials (ascending coefficients)

fn poly_add(a: &[f64], b: &[f64]) -> Vec<f64> {
    let n = a.len().max(b.len());
    (0..n).map(|i| a.get(i).copied().unwrap_or(0.0) + b.get(i).copied().unwrap_or(0.0)).collect()
}

fn poly_mul(a: &[f64], b: &[f64]) -> Vec<f64> {
    let mut out = vec![0.0; a.len() + b.len() - 1];
    for (i, x) in a.iter().enumerate() {
        for (j, y) in b.iter().enumerate() {
            out[i + j] += x * y;
        }
    }
    out
}

fn trim(mut p: Vec<f64>) -> Vec<f64> {
    while p.len() > 1 && p.last().map(|v| v.abs() < 1e-14).unwrap_or(false) {
        p.pop();
    }
    p
}

/// Ascending polynomial coefficients of `e` in `v` when it is a polynomial (`expand` machinery).
pub fn to_polynomial(e: &Expr, v: &str) -> Option<Vec<f64>> {
    Some(trim(match e {
        Expr::Num(x) => vec![*x],
        Expr::Var(name) => {
            if name == v {
                vec![0.0, 1.0]
            } else {
                return None;
            }
        }
        Expr::Add(a, b) => poly_add(&to_polynomial(a, v)?, &to_polynomial(b, v)?),
        Expr::Sub(a, b) => poly_add(&to_polynomial(a, v)?, &to_polynomial(b, v)?.iter().map(|x| -x).collect::<Vec<_>>()),
        Expr::Mul(a, b) => poly_mul(&to_polynomial(a, v)?, &to_polynomial(b, v)?),
        Expr::Div(a, b) => {
            let c = constant(b, v)?;
            to_polynomial(a, v)?.iter().map(|x| x / c).collect()
        }
        Expr::Neg(a) => to_polynomial(a, v)?.iter().map(|x| -x).collect(),
        Expr::Pow(a, b) => {
            let n = constant(b, v)?;
            if n < 0.0 || n.fract() != 0.0 || n > 64.0 {
                return None;
            }
            let base = to_polynomial(a, v)?;
            let mut out = vec![1.0];
            for _ in 0..n as usize {
                out = poly_mul(&out, &base);
            }
            out
        }
        Expr::Call(..) | Expr::Max(..) | Expr::Min(..) => {
            let c = constant(e, v)?;
            vec![c]
        }
    }))
}

fn fmt_num(v: f64) -> String {
    if (v - v.round()).abs() < 1e-10 && v.abs() < 1e15 {
        format!("{}", v.round() as i64)
    } else {
        let s = format!("{v:.6}");
        s.trim_end_matches('0').trim_end_matches('.').to_string()
    }
}

/// Polynomial text in descending powers (`expand` output), e.g. `3·x^2 − 2·x + 1`.
pub fn polynomial_text(coeffs_ascending: &[f64], v: &str) -> String {
    let mut parts: Vec<String> = Vec::new();
    for (k, &c) in coeffs_ascending.iter().enumerate().rev() {
        if c.abs() < 1e-14 {
            continue;
        }
        let sign = if c < 0.0 { "-" } else { "+" };
        let mag = c.abs();
        let body = match k {
            0 => fmt_num(mag),
            1 => {
                if (mag - 1.0).abs() < 1e-14 {
                    v.to_string()
                } else {
                    format!("{}*{}", fmt_num(mag), v)
                }
            }
            _ => {
                if (mag - 1.0).abs() < 1e-14 {
                    format!("{v}^{k}")
                } else {
                    format!("{}*{}^{}", fmt_num(mag), v, k)
                }
            }
        };
        if parts.is_empty() {
            parts.push(if sign == "-" { format!("-{body}") } else { body });
        } else {
            parts.push(format!(" {sign} {body}"));
        }
    }
    if parts.is_empty() { "0".to_string() } else { parts.concat() }
}

/// Expand a polynomial expression into the sum of monomials (`expand`).
pub fn expand(e: &Expr, v: &str) -> DspResult<String> {
    let p = to_polynomial(e, v).ok_or_else(|| DspError::InvalidArgument(format!("expression is not a polynomial in {v}")))?;
    Ok(polynomial_text(&p, v))
}

/// Factor a univariate polynomial over the reals (`factor`): leading coefficient times linear
/// factors for real roots and quadratics for complex pairs.
pub fn factor(e: &Expr, v: &str) -> DspResult<String> {
    let p = to_polynomial(e, v).ok_or_else(|| DspError::InvalidArgument(format!("expression is not a polynomial in {v}")))?;
    if p.len() < 2 {
        return Ok(fmt_num(p[0]));
    }
    let lead = p[p.len() - 1];
    let desc: Vec<f64> = p.iter().rev().copied().collect();
    let roots = polynomial_roots(&desc);
    let mut used = vec![false; roots.len()];
    let mut parts = Vec::new();
    if (lead - 1.0).abs() > 1e-12 {
        parts.push(fmt_num(lead));
    }
    for i in 0..roots.len() {
        if used[i] {
            continue;
        }
        used[i] = true;
        let r = roots[i];
        if r.im.abs() < 1e-9 * (1.0 + r.re.abs()) {
            let c = -r.re;
            parts.push(if c.abs() < 1e-12 {
                v.to_string()
            } else if c > 0.0 {
                format!("({v} + {})", fmt_num(c))
            } else {
                format!("({v} - {})", fmt_num(-c))
            });
        } else {
            if let Some(j) = (i + 1..roots.len()).find(|&j| !used[j] && (roots[j] - r.conj()).norm() < 1e-6 * (1.0 + r.norm())) {
                used[j] = true;
            }
            let b = -2.0 * r.re;
            let c = r.norm_sqr();
            let b_text = if b.abs() < 1e-12 {
                String::new()
            } else if b > 0.0 {
                format!(" + {}*{v}", fmt_num(b))
            } else {
                format!(" - {}*{v}", fmt_num(-b))
            };
            parts.push(format!("({v}^2{b_text} + {})", fmt_num(c)));
        }
    }
    Ok(parts.join("*"))
}

/// Solve `e = 0` for `v` (`solve`): polynomial roots when polynomial, otherwise numeric roots
/// found by scanning `[lo, hi]` for sign changes.
pub fn solve(e: &Expr, v: &str, lo: f64, hi: f64) -> DspResult<Vec<Complex64>> {
    if let Some(p) = to_polynomial(e, v) {
        if p.len() < 2 {
            return Err(DspError::InvalidArgument("the expression does not depend on the variable".into()));
        }
        let desc: Vec<f64> = p.iter().rev().copied().collect();
        let mut roots = polynomial_roots(&desc);
        roots.sort_by(|a, b| a.re.by_value(&b.re).then(a.im.by_value(&b.im)));
        return Ok(roots);
    }
    let f = |x: f64| -> f64 {
        let mut env = Env::new();
        env.insert(v, x);
        e.eval(&env).unwrap_or(f64::NAN)
    };
    let n = 2000;
    let mut roots: Vec<Complex64> = Vec::new();
    let mut prev_x = lo;
    let mut prev_f = f(lo);
    for i in 1..=n {
        let x = lo + (hi - lo) * i as f64 / n as f64;
        let fx = f(x);
        if prev_f.is_finite() && fx.is_finite() {
            if prev_f == 0.0 {
                roots.push(Complex64::new(prev_x, 0.0));
            } else if prev_f * fx < 0.0 {
                if let Ok(r) = crate::optim::fzero(&f, prev_x, x, 1e-12, 200) {
                    roots.push(Complex64::new(r.x[0], 0.0));
                }
            }
        }
        prev_x = x;
        prev_f = fx;
    }
    roots.dedup_by(|a, b| (a.re - b.re).abs() < 1e-9);
    Ok(roots)
}

/// Numeric limit of `e` as `v → point` (`limit`); `point` may be ±∞. Returns the two-sided
/// value and whether the one-sided limits agree.
pub fn limit(e: &Expr, v: &str, point: f64) -> (f64, bool) {
    let f = |x: f64| -> f64 {
        let mut env = Env::new();
        env.insert(v, x);
        e.eval(&env).unwrap_or(f64::NAN)
    };
    if point.is_infinite() {
        let sign = point.signum();
        let values: Vec<f64> = (4..9).map(|k| f(sign * 10f64.powi(k))).collect();
        let last = values[values.len() - 1];
        let previous = values[values.len() - 2];
        let agree = (previous - last).abs() < 1e-5 * (1.0 + last.abs())
            || (previous.is_infinite() && last.is_infinite() && previous.signum() == last.signum());
        return (last, agree);
    }
    let approach = |side: f64| -> f64 {
        let mut last = f64::NAN;
        for k in 3..12 {
            let h = side * 10f64.powi(-k);
            let value = f(point + h);
            if value.is_finite() {
                last = value;
            }
        }
        last
    };
    let right = approach(1.0);
    let left = approach(-1.0);
    let agree = (right - left).abs() < 1e-5 * (1.0 + right.abs()) || (right == left);
    (0.5 * (left + right), agree)
}

/// A transform-table entry: text of the transform and where it holds.
#[derive(Debug, Clone, PartialEq)]
pub struct TransformEntry {
    pub original: String,
    pub transform: String,
    pub region: String,
}

/// One part of a transform: a number, what stands beside it above the line, and what is below.
struct Part {
    weight: f64,
    above: String,
    below: String,
}

fn part(weight: f64, above: impl Into<String>, below: impl Into<String>) -> Vec<Part> {
    vec![Part { weight, above: above.into(), below: below.into() }]
}

/// `3*s/(s^2 + 4) - 1/(s + 2)`
fn sum_of_parts(parts: &[Part]) -> String {
    let mut out = String::new();
    for p in parts.iter().filter(|p| p.weight.abs() > 1e-14) {
        out.push_str(match (out.is_empty(), p.weight < 0.0) {
            (true, true) => "-",
            (true, false) => "",
            (false, true) => " - ",
            (false, false) => " + ",
        });
        let size = p.weight.abs();
        out.push_str(&match (p.above.as_str(), (size - 1.0).abs() < 1e-14) {
            ("", _) => fmt_num(size),
            (above, true) => above.to_string(),
            (above, false) => format!("{}*{above}", fmt_num(size)),
        });
        out.push_str(&format!("/{}", p.below));
    }
    if out.is_empty() { "0".into() } else { out }
}

/// `(s - 3)`, `(s + 2)` or `s`.
fn less(name: &str, by: f64) -> String {
    match by {
        b if b.abs() < 1e-14 => name.to_string(),
        b if b < 0.0 => format!("({name} + {})", fmt_num(-b)),
        b => format!("({name} - {})", fmt_num(b)),
    }
}

fn to_power(base: &str, n: usize) -> String {
    if n == 1 { base.to_string() } else { format!("{base}^{n}") }
}

/// Parts of a sum, a difference, or a multiple of one function.
fn combined(e: &Expr, v: &str, scale: f64, of: &dyn Fn(&Expr, f64) -> Option<Vec<Part>>) -> Option<Vec<Part>> {
    let both = |a: &Expr, b: &Expr, sign: f64| {
        let mut all = of(a, scale)?;
        all.extend(of(b, sign * scale)?);
        Some(all)
    };
    match e {
        Expr::Add(a, b) => both(a, b, 1.0),
        Expr::Sub(a, b) => both(a, b, -1.0),
        Expr::Neg(a) => of(a, -scale),
        Expr::Mul(a, b) => match (constant(a, v), constant(b, v)) {
            (Some(c), _) => of(b, c * scale),
            (_, Some(c)) => of(a, c * scale),
            _ => None,
        },
        Expr::Div(a, b) => of(a, scale / constant(b, v)?),
        _ => None,
    }
}

/// Laplace transform of common functions of `t` (`laplace`): constants, t^n, e^(a t), sin/cos(ω t),
/// sinh/cosh, t^n·e^(a t), and linear combinations of them.
pub fn laplace(e: &Expr, v: &str) -> Option<TransformEntry> {
    Some(TransformEntry {
        original: e.to_string(),
        transform: sum_of_parts(&laplace_parts(e, v, 1.0)?),
        region: "Re(s) > largest real part of the poles".into(),
    })
}

fn laplace_parts(e: &Expr, v: &str, scale: f64) -> Option<Vec<Part>> {
    let powers = |p: &[f64], rate: f64| -> Vec<Part> {
        let mut factorial = 1.0;
        p.iter()
            .enumerate()
            .flat_map(|(k, c)| {
                factorial *= k.max(1) as f64;
                part(scale * c * factorial, "", to_power(&less("s", rate), k + 1))
            })
            .collect()
    };
    if let Some(p) = to_polynomial(e, v) {
        return Some(powers(&p, 0.0));
    }
    if let Some(parts) = combined(e, v, scale, &|e, c| laplace_parts(e, v, c)) {
        return Some(parts);
    }
    match e {
        // t^n · e^(a t)
        Expr::Mul(a, b) => {
            let (poly, other) = if let Some(p) = to_polynomial(a, v) { (p, b) } else { (to_polynomial(b, v)?, a) };
            let Expr::Call(Func::Exp, arg) = &**other else { return None };
            let (rate, shift) = linear(arg, v)?;
            (shift.abs() < 1e-12).then(|| powers(&poly, rate))
        }
        Expr::Call(f, arg) => {
            let (a, _) = linear(arg, v).filter(|(_, b)| b.abs() < 1e-12)?;
            Some(match f {
                Func::Exp => part(scale, "", less("s", a)),
                Func::Sin => part(scale * a, "", format!("(s^2 + {})", fmt_num(a * a))),
                Func::Cos => part(scale, "s", format!("(s^2 + {})", fmt_num(a * a))),
                Func::Sinh => part(scale * a, "", format!("(s^2 - {})", fmt_num(a * a))),
                Func::Cosh => part(scale, "s", format!("(s^2 - {})", fmt_num(a * a))),
                _ => return None,
            })
        }
        _ => None,
    }
}

/// z-transform of common sequences of `n` (`ztrans`): constants (step), n, n², a^n, n·a^n,
/// sin/cos(ω n), and linear combinations.
pub fn ztrans(e: &Expr, v: &str) -> Option<TransformEntry> {
    Some(TransformEntry {
        original: e.to_string(),
        transform: sum_of_parts(&ztrans_parts(e, v, 1.0)?),
        region: "|z| > largest pole magnitude (causal)".into(),
    })
}

fn ztrans_parts(e: &Expr, v: &str, scale: f64) -> Option<Vec<Part>> {
    if let Some(p) = to_polynomial(e, v).filter(|p| p.len() <= 3) {
        let table = [("z", "(z - 1)"), ("z", "(z - 1)^2"), ("z*(z + 1)", "(z - 1)^3")];
        return Some(p.iter().zip(table).flat_map(|(c, (above, below))| part(scale * c, above, below)).collect());
    }
    if let Some(parts) = combined(e, v, scale, &|e, c| ztrans_parts(e, v, c)) {
        return Some(parts);
    }
    // a^n and e^(a n) as one number to the power n
    let base = |e: &Expr| -> Option<f64> {
        let (base, exponent) = match e {
            Expr::Pow(base, exponent) => (constant(base, v)?, exponent),
            Expr::Call(Func::Exp, exponent) => (std::f64::consts::E, exponent),
            _ => return None,
        };
        let (slope, _) = linear(exponent, v).filter(|(_, b)| b.abs() < 1e-12)?;
        Some(base.powf(slope))
    };
    if let Some(a) = base(e) {
        return Some(part(scale, "z", less("z", a)));
    }
    match e {
        // n · a^n
        Expr::Mul(a, b) => {
            let (poly, other) = if let Some(p) = to_polynomial(a, v) { (p, b) } else { (to_polynomial(b, v)?, a) };
            let a = base(other)?;
            (poly.len() == 2 && poly[0].abs() < 1e-14).then(|| part(scale * poly[1] * a, "z", to_power(&less("z", a), 2)))
        }
        Expr::Call(f @ (Func::Sin | Func::Cos), arg) => {
            let (w, _) = linear(arg, v).filter(|(_, b)| b.abs() < 1e-12)?;
            let middle = 2.0 * w.cos();
            let below = match middle {
                m if m.abs() < 1e-14 => "(z^2 + 1)".to_string(),
                m if m < 0.0 => format!("(z^2 + {}*z + 1)", fmt_num(-m)),
                m => format!("(z^2 - {}*z + 1)", fmt_num(m)),
            };
            Some(if *f == Func::Sin { part(scale * w.sin(), "z", below) } else { part(scale, format!("z*{}", less("z", w.cos())), below) })
        }
        _ => None,
    }
}

/// Partial-fraction expansion of `b(s)/a(s)` with descending coefficients (`residue`):
/// (residues, poles, direct polynomial terms). Repeated poles get the higher-order terms by
/// numerical differentiation of the deflated function.
pub fn residue(b: &[f64], a: &[f64]) -> DspResult<(Vec<Complex64>, Vec<Complex64>, Vec<f64>)> {
    let a: Vec<f64> = a.iter().copied().skip_while(|v| *v == 0.0).collect();
    if a.is_empty() {
        return Err(DspError::InvalidArgument("the denominator must not be zero".into()));
    }
    let (direct, remainder) = if b.len() >= a.len() { crate::filtana::deconv(b, &a) } else { (Vec::new(), b.to_vec()) };
    let poles = polynomial_roots(&a);
    let eval = |p: &[f64], s: Complex64| -> Complex64 { p.iter().fold(Complex64::new(0.0, 0.0), |acc, c| acc * s + c) };
    let mut residues = Vec::with_capacity(poles.len());
    for (i, &p) in poles.iter().enumerate() {
        // multiplicity-aware: r = lim (s − p)^m b/a / (m−1)! d^(m−1)/ds^(m−1)
        let multiplicity = poles.iter().filter(|q| (*q - p).norm() < 1e-6 * (1.0 + p.norm())).count();
        let order_index = poles[..i].iter().filter(|q| (*q - p).norm() < 1e-6 * (1.0 + p.norm())).count();
        let others: Vec<Complex64> = poles.iter().copied().filter(|q| (q - p).norm() >= 1e-6 * (1.0 + p.norm())).collect();
        let g = |s: Complex64| -> Complex64 {
            let den: Complex64 = others.iter().fold(Complex64::new(a[0], 0.0), |acc, q| acc * (s - q));
            eval(&remainder, s) / den
        };
        // residue for the term 1/(s − p)^(multiplicity − order_index)
        let derivative_order = order_index;
        let value = if derivative_order == 0 {
            g(p)
        } else {
            let h = 1e-3 * (1.0 + p.norm());
            // central finite differences of order `derivative_order`
            let mut coeffs: Vec<(f64, f64)> = vec![(0.0, 1.0)];
            for _ in 0..derivative_order {
                let mut next: Vec<(f64, f64)> = Vec::new();
                for (offset, weight) in &coeffs {
                    next.push((offset + 0.5, weight / h));
                    next.push((offset - 0.5, -weight / h));
                }
                coeffs = next;
            }
            let factorial: f64 = (1..=derivative_order).map(|k| k as f64).product();
            coeffs.iter().map(|(o, w)| g(p + Complex64::new(o * h, 0.0)) * *w).sum::<Complex64>() / factorial
        };
        residues.push(value);
        let _ = multiplicity;
    }
    Ok((residues, poles, direct))
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::expr::parse;

    #[test]
    fn expand_factor_and_solve() {
        let e = parse("(x + 1)^2 * (x - 2)").unwrap();
        assert_eq!(expand(&e, "x").unwrap(), "x^3 - 3*x - 2");
        let f = factor(&parse("x^2 - 5*x + 6").unwrap(), "x").unwrap();
        assert!(f.contains("(x - 2)") && f.contains("(x - 3)"), "{f}");
        let f2 = factor(&parse("2*x^3 + 2*x").unwrap(), "x").unwrap();
        assert!(f2.starts_with("2*") && f2.contains("(x^2 + 1)"), "{f2}");
        let roots = solve(&parse("x^2 - 2").unwrap(), "x", -10.0, 10.0).unwrap();
        assert!((roots[0].re + 2f64.sqrt()).abs() < 1e-9 && (roots[1].re - 2f64.sqrt()).abs() < 1e-9);
        let roots = solve(&parse("cos(x) - x").unwrap(), "x", -5.0, 5.0).unwrap();
        assert_eq!(roots.len(), 1);
        assert!((roots[0].re - 0.7390851332).abs() < 1e-8);
    }

    #[test]
    fn integration_rules_and_limits() {
        let cases = [
            ("x^2 + 3*x", 0.0, 2.0, 8.0 / 3.0 + 6.0),
            ("sin(2*x)", 0.0, std::f64::consts::PI / 2.0, 1.0),
            ("exp(-x)", 0.0, 1.0, 1.0 - (-1f64).exp()),
            ("1/(x+1)", 0.0, 1.0, 2f64.ln()),
            ("3*cos(x) + 2", 0.0, 1.0, 3.0 * 1f64.sin() + 2.0),
            ("(2*x+1)^3", 0.0, 1.0, (81.0 - 1.0) / 8.0),
        ];
        for (expr, a, b, expected) in cases {
            let e = parse(expr).unwrap();
            let (value, symbolic) = definite_integral(&e, "x", a, b).unwrap();
            assert!(symbolic, "{expr} should have a rule");
            assert!((value - expected).abs() < 1e-9, "{expr}: {value} vs {expected}");
        }
        let (value, symbolic) = definite_integral(&parse("exp(-x^2)").unwrap(), "x", -5.0, 5.0).unwrap();
        assert!(!symbolic && (value - std::f64::consts::PI.sqrt()).abs() < 1e-6);
        let (l, agree) = limit(&parse("sin(x)/x").unwrap(), "x", 0.0);
        assert!(agree && (l - 1.0).abs() < 1e-6);
        let (l, agree) = limit(&parse("(1 + 1/x)^x").unwrap(), "x", f64::INFINITY);
        assert!(agree && (l - std::f64::consts::E).abs() < 1e-3, "{l}");
        let (_, agree) = limit(&parse("abs(x)/x").unwrap(), "x", 0.0);
        assert!(!agree);
    }

    #[test]
    fn transform_tables_and_residue() {
        let l = laplace(&parse("exp(-2*t)").unwrap(), "t").unwrap();
        assert_eq!(l.transform, "1/(s + 2)");
        let l = laplace(&parse("3*sin(2*t)").unwrap(), "t").unwrap();
        assert_eq!(l.transform, "6/(s^2 + 4)");
        let l = laplace(&parse("t^2").unwrap(), "t").unwrap();
        assert_eq!(l.transform, "2/s^3");
        let l = laplace(&parse("t*exp(3*t)").unwrap(), "t").unwrap();
        assert_eq!(l.transform, "1/(s - 3)^2");
        let z = ztrans(&parse("0.5^n").unwrap(), "n").unwrap();
        assert_eq!(z.transform, "z/(z - 0.5)");
        let z = ztrans(&parse("n").unwrap(), "n").unwrap();
        assert_eq!(z.transform, "z/(z - 1)^2");
        let l = laplace(&parse("1 - exp(-t)*2 + cos(3*t)/2").unwrap(), "t").unwrap();
        assert_eq!(l.transform, "1/s - 2/(s + 1) + 0.5*s/(s^2 + 9)");
        let z = ztrans(&parse("3*n*0.5^n - 1").unwrap(), "n").unwrap();
        assert_eq!(z.transform, "1.5*z/(z - 0.5)^2 - z/(z - 1)");
        let z = ztrans(&parse("cos(0.5*n)").unwrap(), "n").unwrap();
        assert!(z.transform.starts_with("z*(z - 0.877583)"), "{}", z.transform);
        // (s + 3)/((s + 1)(s + 2)) = 2/(s + 1) − 1/(s + 2)
        let (r, p, k) = residue(&[1.0, 3.0], &[1.0, 3.0, 2.0]).unwrap();
        assert!(k.is_empty());
        for (ri, pi) in r.iter().zip(&p) {
            if (pi.re + 1.0).abs() < 1e-9 {
                assert!((ri.re - 2.0).abs() < 1e-9);
            } else {
                assert!((ri.re + 1.0).abs() < 1e-9);
            }
        }
        // improper: (s^2 + 1)/(s + 1) = s − 1 + 2/(s + 1)
        let (r, _, k) = residue(&[1.0, 0.0, 1.0], &[1.0, 1.0]).unwrap();
        assert_eq!(k, vec![1.0, -1.0]);
        assert!((r[0].re - 2.0).abs() < 1e-9);
    }
}
