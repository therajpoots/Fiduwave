//! Antiderivatives by rules (MATLAB `int`): polynomials, rational functions, products of
//! polynomials with exponentials, sines and cosines, logarithms, and substitution. Every answer is
//! checked: its derivative must give the integrand back at many places.

use crate::Complex64;
use crate::expr::{Env, Expr, Func};
use crate::symbolic::{constant, linear, polynomial, residue, to_polynomial};
use crate::{DspError, DspResult};

fn num(v: f64) -> Expr {
    Expr::Num(v)
}

fn add(a: Expr, b: Expr) -> Expr {
    Expr::Add(Box::new(a), Box::new(b))
}

fn sub(a: Expr, b: Expr) -> Expr {
    Expr::Sub(Box::new(a), Box::new(b))
}

fn mul(a: Expr, b: Expr) -> Expr {
    Expr::Mul(Box::new(a), Box::new(b))
}

fn div(a: Expr, b: Expr) -> Expr {
    Expr::Div(Box::new(a), Box::new(b))
}

fn pow(a: Expr, n: f64) -> Expr {
    Expr::Pow(Box::new(a), Box::new(num(n)))
}

fn call(f: Func, a: Expr) -> Expr {
    Expr::Call(f, Box::new(a))
}

fn ln_abs(a: Expr) -> Expr {
    call(Func::Ln, call(Func::Abs, a))
}

fn value_at(e: &Expr, v: &str, x: f64) -> f64 {
    let mut env = Env::new();
    env.insert(v, x);
    e.eval(&env).unwrap_or(f64::NAN)
}

/// Places for comparing two expressions; none of them is special for a usual function.
const PLACES: [f64; 12] = [-6.13, -2.37, -1.19, -0.71, -0.23, 0.17, 0.41, 0.83, 1.31, 2.43, 4.77, 9.29];

/// The antiderivative of `e`, or `None` when no rule applies (use numeric integration then).
pub fn integrate(e: &Expr, v: &str) -> Option<Expr> {
    let found = rules(e, v, 4)?.simplify();
    let slope = found.diff(v);
    let mut compared = 0;
    for x in PLACES {
        let (wanted, got) = (value_at(e, v, x), value_at(&slope, v, x));
        if wanted.is_finite() && got.is_finite() {
            if (wanted - got).abs() > 1e-6 * (1.0 + wanted.abs()) {
                return None;
            }
            compared += 1;
        }
    }
    (compared >= 3).then_some(found)
}

/// Definite integral: from the antiderivative when a rule exists, otherwise adaptive Simpson
/// (`int(f, a, b)`). The second value tells which of the two it was.
pub fn definite_integral(e: &Expr, v: &str, a: f64, b: f64) -> DspResult<(f64, bool)> {
    if let Some(x) = pole_between(e, v, a.min(b), a.max(b)) {
        return Err(DspError::InvalidArgument(format!("this integral does not exist: the function grows without limit near {v} = {}", nice(x))));
    }
    if let Some(anti) = integrate(e, v) {
        // at a bound where the formula has no value, such as 0·ln(0), its limit from inside counts
        let at_bound = |x: f64, other: f64| {
            let direct = value_at(&anti, v, x);
            let near = |d: f64| value_at(&anti, v, x + d * (other - x));
            if direct.is_nan() && (near(1e-9) - near(1e-11)).abs() < 1e-6 { near(1e-11) } else { direct }
        };
        let area = at_bound(b, a) - at_bound(a, b);
        if !area.is_nan() {
            return Ok((area, true));
        }
    }
    Ok((crate::optim::integral(&|x| value_at(e, v, x), a, b, 1e-10), false))
}

/// A place inside the interval where the function grows so fast that its area is not finite.
fn pole_between(e: &Expr, v: &str, a: f64, b: f64) -> Option<f64> {
    if !(a.is_finite() && b.is_finite() && b > a) {
        return None;
    }
    const N: usize = 997;
    let f = |x: f64| value_at(e, v, x).abs();
    let at = |k: usize| a + (b - a) * k as f64 / N as f64;
    let values: Vec<f64> = (0..=N).map(|k| f(at(k))).collect();
    let usual = crate::stats::median(&values.iter().copied().filter(|y| y.is_finite()).collect::<Vec<_>>());
    for k in 1..N {
        let infinite = values[k].is_infinite();
        if !infinite && !(values[k] >= values[k - 1] && values[k] >= values[k + 1] && values[k] > 4.0 * usual) {
            continue;
        }
        // climb towards the highest value; at a pole it has no end
        let (mut lo, mut hi) = (at(k - 1), at(k + 1));
        for _ in 0..60 {
            let (p, q) = (lo + (hi - lo) / 3.0, hi - (hi - lo) / 3.0);
            if f(p) >= f(q) { hi = q } else { lo = p }
        }
        let top = 0.5 * (lo + hi);
        if infinite || f(top) > 1e7 * (1.0 + usual) {
            return Some(top);
        }
    }
    None
}

/// A number without the last errors of a computation: whole numbers and simple fractions stay exact.
fn nice(x: f64) -> f64 {
    for q in 1..=60 {
        let p = x * q as f64;
        if (p - p.round()).abs() < 1e-8 * (1.0 + p.abs()) {
            return p.round() / q as f64;
        }
    }
    x
}

fn rules(e: &Expr, v: &str, depth: usize) -> Option<Expr> {
    if let Some(p) = to_polynomial(e, v) {
        return Some(polynomial(&raised(&p), v));
    }
    match e {
        Expr::Add(a, b) => return Some(add(rules(a, v, depth)?, rules(b, v, depth)?)),
        Expr::Sub(a, b) => return Some(sub(rules(a, v, depth)?, rules(b, v, depth)?)),
        Expr::Neg(a) => return Some(Expr::Neg(Box::new(rules(a, v, depth)?))),
        _ => {}
    }
    if depth == 0 {
        return None;
    }
    let mut parts = Product::new();
    parts.take(e, v, false);
    simple(e, v)
        .or_else(|| rational(e, v))
        .or_else(|| parts.integral(v))
        .or_else(|| by_parts(&parts, v, depth))
        .or_else(|| substitution(e, v))
        .or_else(|| distributed(e, v, depth))
}

/// Coefficients (ascending) of the integral of a polynomial.
fn raised(p: &[f64]) -> Vec<f64> {
    let mut out = vec![0.0];
    out.extend(p.iter().enumerate().map(|(k, c)| c / (k + 1) as f64));
    out
}

fn lowered(p: &[f64]) -> Vec<f64> {
    if p.len() < 2 { vec![0.0] } else { p.iter().enumerate().skip(1).map(|(k, c)| c * k as f64).collect() }
}

fn times(a: &[f64], b: &[f64]) -> Vec<f64> {
    let mut out = vec![0.0; a.len() + b.len() - 1];
    for (i, x) in a.iter().enumerate() {
        for (j, y) in b.iter().enumerate() {
            out[i + j] += x * y;
        }
    }
    out
}

/// The antiderivative of an elementary function of `u`, with respect to `u`.
fn of_function(f: Func, u: Expr) -> Option<Expr> {
    Some(match f {
        Func::Sin => Expr::Neg(Box::new(call(Func::Cos, u))),
        Func::Cos => call(Func::Sin, u),
        Func::Tan => Expr::Neg(Box::new(ln_abs(call(Func::Cos, u)))),
        Func::Asin => add(mul(u.clone(), call(Func::Asin, u.clone())), call(Func::Sqrt, sub(num(1.0), pow(u, 2.0)))),
        Func::Acos => sub(mul(u.clone(), call(Func::Acos, u.clone())), call(Func::Sqrt, sub(num(1.0), pow(u, 2.0)))),
        Func::Atan => sub(mul(u.clone(), call(Func::Atan, u.clone())), div(call(Func::Ln, add(pow(u, 2.0), num(1.0))), num(2.0))),
        Func::Sinh => call(Func::Cosh, u),
        Func::Cosh => call(Func::Sinh, u),
        Func::Tanh => call(Func::Ln, call(Func::Cosh, u)),
        Func::Exp => call(Func::Exp, u),
        Func::Ln => sub(mul(u.clone(), call(Func::Ln, u.clone())), u),
        Func::Log10 => div(of_function(Func::Ln, u)?, num(10f64.ln())),
        Func::Log2 => div(of_function(Func::Ln, u)?, num(2f64.ln())),
        Func::Sqrt => mul(num(2.0 / 3.0), pow(u, 1.5)),
        Func::Abs => div(mul(u.clone(), call(Func::Abs, u)), num(2.0)),
        Func::Sign => call(Func::Abs, u),
        Func::Step => mul(u.clone(), call(Func::Step, u)),
        Func::Floor | Func::Ceil => return None,
    })
}

/// The antiderivative of `u^n` with respect to `u`.
fn of_power(u: Expr, n: f64) -> Expr {
    if (n + 1.0).abs() < 1e-12 { ln_abs(u) } else { div(pow(u, n + 1.0), num(n + 1.0)) }
}

/// One function or power of `a·v + b`, or a number to the power `a·v + b`.
fn simple(e: &Expr, v: &str) -> Option<Expr> {
    if let Expr::Pow(base, n) = e {
        if let (Some(c), Some((a, _))) = (constant(base, v).filter(|c| *c > 0.0 && *c != 1.0), linear(n, v).filter(|(a, _)| *a != 0.0)) {
            return Some(div(e.clone(), num(a * c.ln())));
        }
    }
    let (outer, inner) = match e {
        Expr::Call(f, u) => (of_function(*f, (**u).clone())?, u),
        Expr::Pow(u, n) => (of_power((**u).clone(), constant(n, v)?), u),
        _ => return None,
    };
    let (a, _) = linear(inner, v).filter(|(a, _)| *a != 0.0)?;
    Some(div(outer, num(a)))
}

/// `weight · cos(rate·v + shift)`, or the sine.
#[derive(Debug, Clone, Copy)]
struct Wave {
    weight: f64,
    sine: bool,
    rate: f64,
    shift: f64,
}

/// A product taken apart: polynomial · e^(rate·v + shift) · a sum of waves · the remaining factors.
struct Product {
    polynomial: Vec<f64>,
    rate: f64,
    shift: f64,
    waves: Vec<Wave>,
    others: Vec<Expr>,
}

impl Product {
    fn new() -> Product {
        Product {
            polynomial: vec![1.0],
            rate: 0.0,
            shift: 0.0,
            waves: vec![Wave { weight: 1.0, sine: false, rate: 0.0, shift: 0.0 }],
            others: Vec::new(),
        }
    }

    fn take(&mut self, e: &Expr, v: &str, below: bool) {
        let sign = if below { -1.0 } else { 1.0 };
        match to_polynomial(e, v) {
            Some(p) if !below => {
                self.polynomial = times(&self.polynomial, &p);
                return;
            }
            Some(p) if p.len() == 1 && p[0] != 0.0 => {
                self.polynomial.iter_mut().for_each(|c| *c /= p[0]);
                return;
            }
            _ => {}
        }
        match e {
            Expr::Mul(a, b) | Expr::Div(a, b) => {
                self.take(a, v, below);
                self.take(b, v, below != matches!(e, Expr::Div(..)));
                return;
            }
            Expr::Neg(a) => {
                self.polynomial.iter_mut().for_each(|c| *c = -*c);
                self.take(a, v, below);
                return;
            }
            Expr::Call(Func::Exp, g) => {
                if let Some((a, b)) = linear(g, v) {
                    self.rate += sign * a;
                    self.shift += sign * b;
                    return;
                }
            }
            Expr::Call(f @ (Func::Sin | Func::Cos), g) if !below => {
                if let Some((a, b)) = linear(g, v) {
                    self.wave(*f == Func::Sin, a, b);
                    return;
                }
            }
            Expr::Pow(base, exponent) => {
                if let (Some(c), Some((a, b))) = (constant(base, v).filter(|c| *c > 0.0), linear(exponent, v)) {
                    self.rate += sign * a * c.ln();
                    self.shift += sign * b * c.ln();
                    return;
                }
                if let Some(n) = constant(exponent, v) {
                    match &**base {
                        Expr::Call(Func::Exp, g) => {
                            if let Some((a, b)) = linear(g, v) {
                                self.rate += sign * n * a;
                                self.shift += sign * n * b;
                                return;
                            }
                        }
                        Expr::Call(f @ (Func::Sin | Func::Cos), g) if !below && n.fract() == 0.0 && (1.0..=8.0).contains(&n) => {
                            if let Some((a, b)) = linear(g, v) {
                                (0..n as usize).for_each(|_| self.wave(*f == Func::Sin, a, b));
                                return;
                            }
                        }
                        _ => {}
                    }
                }
            }
            _ => {}
        }
        self.others.push(if below { pow(e.clone(), -1.0) } else { e.clone() });
    }

    /// Multiply the sum of waves by one more sine or cosine: products become sums of waves.
    fn wave(&mut self, sine: bool, rate: f64, shift: f64) {
        let mut all: Vec<Wave> = Vec::new();
        for w in &self.waves {
            let half = 0.5 * w.weight;
            let (plus, minus) = ((w.rate + rate, w.shift + shift), (w.rate - rate, w.shift - shift));
            // sin a · sin b, cos a · cos b, sin a · cos b and cos a · sin b
            let two = match (w.sine, sine) {
                (true, true) => [(half, false, minus), (-half, false, plus)],
                (false, false) => [(half, false, minus), (half, false, plus)],
                (true, false) => [(half, true, plus), (half, true, minus)],
                (false, true) => [(half, true, plus), (-half, true, minus)],
            };
            for (weight, sine, (rate, shift)) in two {
                let turned = rate < 0.0 || (rate == 0.0 && shift < 0.0);
                let (rate, shift) = if turned { (-rate, -shift) } else { (rate, shift) };
                let weight = if turned && sine { -weight } else { weight };
                match all.iter_mut().find(|o| o.sine == sine && (o.rate - rate).abs() < 1e-12 && (o.shift - shift).abs() < 1e-12) {
                    Some(same) => same.weight += weight,
                    None => all.push(Wave { weight, sine, rate, shift }),
                }
            }
        }
        all.retain(|w| w.weight.abs() > 1e-15 && !(w.sine && w.rate == 0.0 && w.shift == 0.0));
        self.waves = all;
    }

    fn plain(&self) -> bool {
        self.rate == 0.0
            && self.shift == 0.0
            && self.waves.len() == 1
            && self.waves[0].rate == 0.0
            && self.waves[0].shift == 0.0
            && !self.waves[0].sine
    }

    /// Without other factors the integral is always known. With the complex rate λ = a + ic,
    /// R = P/λ - P'/λ² + P''/λ³ - ... gives ∫ P e^(av+b) cos(cv+d) = e^(av+b) (Re R cos - Im R sin),
    /// and for the sine e^(av+b) (Re R sin + Im R cos).
    fn integral(&self, v: &str) -> Option<Expr> {
        if !self.others.is_empty() {
            return None;
        }
        let growth = call(Func::Exp, polynomial(&[self.shift, self.rate], v));
        let mut total: Option<Expr> = None;
        for w in &self.waves {
            let p: Vec<f64> = self.polynomial.iter().map(|c| c * w.weight).collect();
            let lambda = Complex64::new(self.rate, w.rate);
            let term = if lambda.norm() == 0.0 {
                let level = self.shift.exp() * if w.sine { w.shift.sin() } else { w.shift.cos() };
                polynomial(&raised(&p).iter().map(|c| c * level).collect::<Vec<_>>(), v)
            } else {
                let (mut re, mut im) = (vec![0.0; p.len()], vec![0.0; p.len()]);
                let mut derivative = p.clone();
                let mut factor = Complex64::new(1.0, 0.0) / lambda;
                for _ in 0..p.len() {
                    for (k, c) in derivative.iter().enumerate() {
                        re[k] += c * factor.re;
                        im[k] += c * factor.im;
                    }
                    derivative = lowered(&derivative);
                    factor = -factor / lambda;
                }
                let u = polynomial(&[w.shift, w.rate], v);
                let (s, c) = (call(Func::Sin, u.clone()), call(Func::Cos, u));
                let scaled = |p: &[f64], by: f64| polynomial(&p.iter().map(|x| nice(x * by)).collect::<Vec<_>>(), v);
                let wave = match (w.rate == 0.0, w.sine) {
                    (true, sine) => scaled(&re, if sine { w.shift.sin() } else { w.shift.cos() }),
                    (false, false) => add(mul(scaled(&re, 1.0), c), mul(scaled(&im, -1.0), s)),
                    (false, true) => add(mul(scaled(&re, 1.0), s), mul(scaled(&im, 1.0), c)),
                };
                if self.rate == 0.0 && self.shift == 0.0 { wave } else { mul(wave, growth.clone()) }
            };
            total = Some(match total {
                Some(t) => add(t, term),
                None => term,
            });
        }
        Some(total.unwrap_or_else(|| num(0.0)))
    }
}

/// Polynomial times a logarithm or an arc tangent: ∫ P h = Q h - ∫ Q h', where Q is the integral of
/// P that is zero where the logarithm has its pole.
fn by_parts(parts: &Product, v: &str, depth: usize) -> Option<Expr> {
    let [Expr::Call(f @ (Func::Ln | Func::Log10 | Func::Log2 | Func::Atan), u)] = parts.others.as_slice() else { return None };
    if !parts.plain() {
        return None;
    }
    let (a, b) = linear(u, v).filter(|(a, _)| *a != 0.0)?;
    let h = Expr::Call(*f, u.clone());
    let mut q = raised(&parts.polynomial);
    if *f != Func::Atan {
        let x = -b / a;
        q[0] = -q.iter().rev().fold(0.0, |sum, c| sum * x + c);
    }
    let q = polynomial(&q, v);
    let rest = if *f == Func::Atan {
        rules(&mul(q.clone(), h.diff(v).simplify()), v, depth - 1)?
    } else {
        // Q has the factor (v + b/a), which cancels the pole of the derivative
        let coefficients = to_polynomial(&q, v)?;
        let x = -b / a;
        let mut carried = 0.0;
        let mut quotient: Vec<f64> = coefficients
            .iter()
            .rev()
            .map(|c| {
                carried = carried * x + c;
                carried
            })
            .collect();
        quotient.pop();
        quotient.reverse();
        let base = match f {
            Func::Log10 => 10f64.ln(),
            Func::Log2 => 2f64.ln(),
            _ => 1.0,
        };
        polynomial(&raised(&quotient).iter().map(|c| c / base).collect::<Vec<_>>(), v)
    };
    Some(sub(mul(q, h), rest))
}

/// Numerator and denominator when `e` is a quotient of polynomials.
fn quotient(e: &Expr, v: &str) -> Option<(Vec<f64>, Vec<f64>)> {
    if let Some(p) = to_polynomial(e, v) {
        return Some((p, vec![1.0]));
    }
    Some(match e {
        Expr::Mul(a, b) => {
            let ((n1, d1), (n2, d2)) = (quotient(a, v)?, quotient(b, v)?);
            (times(&n1, &n2), times(&d1, &d2))
        }
        Expr::Div(a, b) => {
            let ((n1, d1), (n2, d2)) = (quotient(a, v)?, quotient(b, v)?);
            (times(&n1, &d2), times(&d1, &n2))
        }
        Expr::Pow(a, n) => {
            let n = constant(n, v).filter(|n| n.fract() == 0.0 && (-6.0..0.0).contains(n))?;
            let (p, q) = quotient(a, v)?;
            (1..-n as usize).fold((q.clone(), p.clone()), |(top, bottom), _| (times(&top, &q), times(&bottom, &p)))
        }
        _ => return None,
    })
}

/// Quotients of polynomials through partial fractions: a real pole gives a logarithm, a pair of
/// complex poles a logarithm and an arc tangent.
fn rational(e: &Expr, v: &str) -> Option<Expr> {
    let (top, bottom) = quotient(e, v)?;
    if bottom.len() < 2 || bottom.len() > 9 {
        return None;
    }
    let down = |p: &[f64]| p.iter().rev().copied().collect::<Vec<_>>();
    let (residues, poles, direct) = residue(&down(&top), &down(&bottom)).ok()?;
    let mut terms: Vec<Expr> = Vec::new();
    if !direct.is_empty() {
        terms.push(polynomial(&raised(&down(&direct)), v));
    }
    let mut order: Vec<usize> = (0..poles.len()).collect();
    order.sort_by(|a, b| poles[*b].re.total_cmp(&poles[*a].re));
    for i in order {
        let (p, r) = (poles[i], residues[i]);
        let same = |q: &&Complex64| (**q - p).norm() < 1e-6 * (1.0 + p.norm());
        let (all, earlier) = (poles.iter().filter(same).count(), poles[..i].iter().filter(same).count());
        let (r, p) = (Complex64::new(nice(r.re), nice(r.im)), Complex64::new(nice(p.re), nice(p.im)));
        if p.im.abs() < 1e-9 {
            let distance = polynomial(&[-p.re, 1.0], v);
            terms.push(mul(num(r.re), of_power(distance, -((all - earlier) as f64))));
        } else if all > 1 {
            return None;
        } else if p.im > 0.0 {
            let square = polynomial(&[nice(p.norm_sqr()), -2.0 * p.re, 1.0], v);
            terms.push(mul(num(r.re), call(Func::Ln, square)));
            terms.push(mul(num(-2.0 * r.im), call(Func::Atan, polynomial(&[-p.re / p.im, 1.0 / p.im], v))));
        }
    }
    terms.into_iter().reduce(add)
}

/// `c · f(g) · g'`: the factor beside an inner function is its derivative, but for a number.
fn substitution(e: &Expr, v: &str) -> Option<Expr> {
    let mut factors = Vec::new();
    spread(e, false, &mut factors);
    for factor in &factors {
        let mut ways: Vec<(Expr, Expr)> = vec![(factor.clone(), of_power(factor.clone(), 1.0))];
        match factor {
            Expr::Call(f, g) => ways.extend(of_function(*f, (**g).clone()).map(|whole| ((**g).clone(), whole))),
            Expr::Pow(g, n) => ways.extend(constant(n, v).map(|n| ((**g).clone(), of_power((**g).clone(), n)))),
            _ => {}
        }
        for (inner, whole) in ways {
            let slope = inner.diff(v).simplify();
            let share: Vec<f64> =
                PLACES.iter().map(|x| value_at(e, v, *x) / (value_at(factor, v, *x) * value_at(&slope, v, *x))).filter(|c| c.is_finite()).collect();
            let c = *share.first()?;
            if share.len() >= 3 && c != 0.0 && share.iter().all(|s| (s - c).abs() < 1e-9 * c.abs()) {
                return Some(mul(num(nice(c)), whole));
            }
        }
    }
    None
}

/// The factors of a product; those below the line get the power -1.
fn spread(e: &Expr, below: bool, out: &mut Vec<Expr>) {
    match e {
        Expr::Mul(a, b) => {
            spread(a, below, out);
            spread(b, below, out);
        }
        Expr::Div(a, b) => {
            spread(a, below, out);
            spread(b, !below, out);
        }
        Expr::Neg(a) => spread(a, below, out),
        Expr::Num(_) => {}
        other => out.push(if below { pow(other.clone(), -1.0) } else { other.clone() }),
    }
}

/// A sum inside a product: multiply out and integrate part by part.
fn distributed(e: &Expr, v: &str, depth: usize) -> Option<Expr> {
    let (a, b, below) = match e {
        Expr::Mul(a, b) => (a, b, false),
        Expr::Div(a, b) => (a, b, true),
        _ => return None,
    };
    let with = |part: &Expr, rest: &Expr| if below { div(part.clone(), rest.clone()) } else { mul(part.clone(), rest.clone()) };
    let mut pairs = vec![(a, b)];
    if !below {
        pairs.push((b, a));
    }
    for (sum, rest) in pairs {
        let (first, second, minus) = match &**sum {
            Expr::Add(x, y) => (x, y, false),
            Expr::Sub(x, y) => (x, y, true),
            _ => continue,
        };
        let (one, two) = (rules(&with(first, rest), v, depth - 1)?, rules(&with(second, rest), v, depth - 1)?);
        return Some(if minus { sub(one, two) } else { add(one, two) });
    }
    None
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::expr::parse;

    #[test]
    fn antiderivatives_as_text() {
        for (f, wanted) in [
            ("x^2", "x^3/3"),
            ("x^2*exp(-x)", "-(x^2 + 2*x + 2)*exp(-x)"),
            ("x*sin(x)", "sin(x) - x*cos(x)"),
            ("sin(x)^2", "x/2 - sin(2*x)/4"),
            ("log(x)", "x*ln(x) - x"),
            ("x*log(x)", "x^2*ln(x)/2 - x^2/4"),
            ("1/(x^2 + 1)", "atan(x)"),
            ("x*exp(-x^2)", "-exp(-x^2)/2"),
            ("log(x)/x", "ln(x)^2/2"),
            ("(x + 3)/(x^2 + 3*x + 2)", "2*ln(abs(x + 1)) - ln(abs(x + 2))"),
        ] {
            assert_eq!(integrate(&parse(f).unwrap(), "x").map(|e| e.to_string()).as_deref(), Some(wanted), "{f}");
        }
    }

    #[test]
    fn areas_agree_with_numeric_integration() {
        for (f, a, b) in [
            ("exp(-x)*sin(3*x)", 0.0, 2.0),
            ("x^3*cos(2*x + 1)", -1.0, 2.0),
            ("(x + 1)^2*exp(-0.5*x)", 0.0, 4.0),
            ("sin(x)^2*cos(3*x)", 0.0, 1.0),
            ("2^x", 0.0, 3.0),
            ("x^2*log(2*x + 3)", 0.0, 1.0),
            ("x*atan(x)", 0.0, 2.0),
            ("(x^3 + 1)/(x^2 + 2*x + 5)", 0.0, 2.0),
            ("1/(x^2 - 9)", 0.0, 2.0),
            ("sin(x)*exp(cos(x))", 0.0, 1.5),
            ("(exp(x) + 1)*x", 0.0, 1.0),
            ("tan(2*x)", 0.0, 0.5),
            ("x*sqrt(x^2 + 1)", 0.0, 2.0),
            ("sqrt(3*x + 1)", 0.0, 2.0),
            ("abs(x - 1)", 0.0, 3.0),
        ] {
            let e = parse(f).unwrap();
            let (exact, symbolic) = definite_integral(&e, "x", a, b).unwrap();
            assert!(symbolic, "{f} has no rule");
            let numeric = crate::optim::integral(&|x| value_at(&e, "x", x), a, b, 1e-11);
            assert!((exact - numeric).abs() < 1e-7 * (1.0 + numeric.abs()), "{f}: {exact} and {numeric}");
        }
    }

    #[test]
    fn unknown_and_infinite_areas() {
        let (value, symbolic) = definite_integral(&parse("exp(-x^2)").unwrap(), "x", -5.0, 5.0).unwrap();
        assert!(!symbolic && (value - std::f64::consts::PI.sqrt()).abs() < 1e-6);
        for f in ["1/x", "1/x^2", "tan(x)"] {
            assert!(definite_integral(&parse(f).unwrap(), "x", -1.0, 2.0).is_err(), "{f}");
        }
        // 1/x has no finite area next to 0, x·ln(x) has one
        assert_eq!(definite_integral(&parse("1/x").unwrap(), "x", 0.0, 1.0).unwrap().0, f64::INFINITY);
        let (area, _) = definite_integral(&parse("x*log(x)").unwrap(), "x", 0.0, 1.0).unwrap();
        assert!((area + 0.25).abs() < 1e-9, "{area}");
        // a high but finite peak, and a logarithm, have an area
        for f in ["1/(x^2 + 0.0001)", "log(abs(x))"] {
            assert!(definite_integral(&parse(f).unwrap(), "x", -1.0, 2.0).is_ok(), "{f}");
        }
    }
}
