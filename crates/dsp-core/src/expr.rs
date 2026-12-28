//! A small, fixed mathematical expression engine: parser, evaluator, symbolic differentiation
//! with simplification, and exact Taylor-series coefficients by truncated power-series arithmetic.
//!
//! Grammar (operators by increasing precedence): `|` · `&` · `< <= > >= == ~=` · `+ -` · `* /` ·
//! unary `-` and `~` · `^` (right-assoc). The dotted operators of MATLAB (`.*`, `./`, `.^`) mean the
//! same here, because an expression always works on one sample. A comparison gives 1 or 0.
//! Functions: sin cos tan asin acos atan sinh cosh tanh exp ln log10 log2 sqrt abs sign floor
//! ceil round fix step square sawtooth sinc sind cosd, and two-argument pow max min mod rem hypot.
//! Constants `pi`, `e`. Any other identifier is a variable (`t` for time in seconds, `x` for the
//! input sample, `fs` for the sampling rate).

use crate::{DspError, DspResult};
use serde::{Deserialize, Serialize};
use std::collections::HashMap;
use std::f64::consts::{E, PI};

#[derive(Debug, Clone, Copy, PartialEq, Eq, Serialize, Deserialize)]
pub enum Func {
    Sin,
    Cos,
    Tan,
    Asin,
    Acos,
    Atan,
    Sinh,
    Cosh,
    Tanh,
    Exp,
    Ln,
    Log10,
    Log2,
    Sqrt,
    Abs,
    Sign,
    Floor,
    Ceil,
    Step,
}

impl Func {
    fn parse(s: &str) -> Option<Func> {
        Some(match s {
            "sin" => Func::Sin,
            "cos" => Func::Cos,
            "tan" => Func::Tan,
            "asin" | "arcsin" => Func::Asin,
            "acos" | "arccos" => Func::Acos,
            "atan" | "arctan" => Func::Atan,
            "sinh" => Func::Sinh,
            "cosh" => Func::Cosh,
            "tanh" => Func::Tanh,
            "exp" => Func::Exp,
            "ln" | "log" => Func::Ln,
            "log10" => Func::Log10,
            "log2" => Func::Log2,
            "sqrt" => Func::Sqrt,
            "abs" => Func::Abs,
            "sign" | "sgn" => Func::Sign,
            "floor" => Func::Floor,
            "ceil" => Func::Ceil,
            "step" | "u" | "heaviside" => Func::Step,
            _ => return None,
        })
    }

    pub fn name(&self) -> &'static str {
        match self {
            Func::Sin => "sin",
            Func::Cos => "cos",
            Func::Tan => "tan",
            Func::Asin => "asin",
            Func::Acos => "acos",
            Func::Atan => "atan",
            Func::Sinh => "sinh",
            Func::Cosh => "cosh",
            Func::Tanh => "tanh",
            Func::Exp => "exp",
            Func::Ln => "ln",
            Func::Log10 => "log10",
            Func::Log2 => "log2",
            Func::Sqrt => "sqrt",
            Func::Abs => "abs",
            Func::Sign => "sign",
            Func::Floor => "floor",
            Func::Ceil => "ceil",
            Func::Step => "step",
        }
    }

    fn apply(&self, v: f64) -> f64 {
        match self {
            Func::Sin => v.sin(),
            Func::Cos => v.cos(),
            Func::Tan => v.tan(),
            Func::Asin => v.asin(),
            Func::Acos => v.acos(),
            Func::Atan => v.atan(),
            Func::Sinh => v.sinh(),
            Func::Cosh => v.cosh(),
            Func::Tanh => v.tanh(),
            Func::Exp => v.exp(),
            Func::Ln => v.ln(),
            Func::Log10 => v.log10(),
            Func::Log2 => v.log2(),
            Func::Sqrt => v.sqrt(),
            Func::Abs => v.abs(),
            Func::Sign => {
                if v > 0.0 {
                    1.0
                } else if v < 0.0 {
                    -1.0
                } else {
                    0.0
                }
            }
            Func::Floor => v.floor(),
            Func::Ceil => v.ceil(),
            Func::Step => {
                if v >= 0.0 {
                    1.0
                } else {
                    0.0
                }
            }
        }
    }
}

#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub enum Expr {
    Num(f64),
    Var(String),
    Add(Box<Expr>, Box<Expr>),
    Sub(Box<Expr>, Box<Expr>),
    Mul(Box<Expr>, Box<Expr>),
    Div(Box<Expr>, Box<Expr>),
    Pow(Box<Expr>, Box<Expr>),
    Neg(Box<Expr>),
    Call(Func, Box<Expr>),
    Max(Box<Expr>, Box<Expr>),
    Min(Box<Expr>, Box<Expr>),
}

// ---------------------------------------------------------------------------------------------
// Parser
// ---------------------------------------------------------------------------------------------

#[derive(Debug, Clone, PartialEq)]
enum Tok {
    Num(f64),
    Ident(String),
    Op(char),
    LParen,
    RParen,
    Comma,
}

fn tokenize(s: &str) -> DspResult<Vec<Tok>> {
    let chars: Vec<char> = s.chars().collect();
    let mut i = 0;
    let mut out = Vec::new();
    while i < chars.len() {
        let c = chars[i];
        if c.is_whitespace() {
            i += 1;
        } else if c.is_ascii_digit() || (c == '.' && i + 1 < chars.len() && chars[i + 1].is_ascii_digit()) {
            let start = i;
            while i < chars.len() && (chars[i].is_ascii_digit() || chars[i] == '.') {
                i += 1;
            }
            if i < chars.len() && (chars[i] == 'e' || chars[i] == 'E') {
                let save = i;
                i += 1;
                if i < chars.len() && (chars[i] == '+' || chars[i] == '-') {
                    i += 1;
                }
                if i < chars.len() && chars[i].is_ascii_digit() {
                    while i < chars.len() && chars[i].is_ascii_digit() {
                        i += 1;
                    }
                } else {
                    i = save;
                }
            }
            let text: String = chars[start..i].iter().collect();
            let v: f64 = text.parse().map_err(|_| DspError::InvalidArgument(format!("bad number '{text}'")))?;
            out.push(Tok::Num(v));
        } else if c.is_alphabetic() || c == '_' {
            let start = i;
            while i < chars.len() && (chars[i].is_alphanumeric() || chars[i] == '_') {
                i += 1;
            }
            out.push(Tok::Ident(chars[start..i].iter().collect()));
        } else {
            i += 1;
            let next = chars.get(i).copied();
            match c {
                // comparisons and logic get one letter each: L for <=, G for >=, E for ==, N for ~=
                '<' | '>' if next == Some('=') => {
                    i += 1;
                    out.push(Tok::Op(if c == '<' { 'L' } else { 'G' }));
                }
                '=' if next == Some('=') => {
                    i += 1;
                    out.push(Tok::Op('E'));
                }
                '~' | '!' if next == Some('=') => {
                    i += 1;
                    out.push(Tok::Op('N'));
                }
                '&' | '|' => {
                    if next == Some(c) {
                        i += 1;
                    }
                    out.push(Tok::Op(c));
                }
                '~' | '!' => out.push(Tok::Op('~')),
                '.' if matches!(next, Some('*' | '/' | '^')) => {}
                '<' | '>' | '+' | '-' | '*' | '/' | '^' => out.push(Tok::Op(c)),
                '(' | '[' => out.push(Tok::LParen),
                ')' | ']' => out.push(Tok::RParen),
                ',' => out.push(Tok::Comma),
                '×' => out.push(Tok::Op('*')),
                '÷' => out.push(Tok::Op('/')),
                _ => return Err(DspError::InvalidArgument(format!("unexpected character '{c}'"))),
            }
        }
    }
    Ok(out)
}

/// 1 - v: turns true into false.
fn opposite(v: Expr) -> Expr {
    Expr::Sub(Box::new(Expr::Num(1.0)), Box::new(v))
}

/// Is this always 0 or 1, as every comparison is?
fn is_truth(v: &Expr) -> bool {
    match v {
        Expr::Call(Func::Step, _) => true,
        Expr::Min(a, b) | Expr::Max(a, b) => is_truth(a) && is_truth(b),
        Expr::Sub(one, b) => **one == Expr::Num(1.0) && is_truth(b),
        _ => false,
    }
}

/// 1 where the value is not zero.
fn truth(v: Expr) -> Expr {
    if is_truth(&v) {
        return v;
    }
    Expr::Call(Func::Abs, Box::new(Expr::Call(Func::Sign, Box::new(v))))
}

/// Functions that are written with others: `mod(a, b)` is `a - b*floor(a/b)`.
fn composed(name: &str, args: &[Expr]) -> Option<Expr> {
    let call = |f: Func, v: Expr| Expr::Call(f, Box::new(v));
    let (add, sub) = (|a: Expr, b: Expr| Expr::Add(Box::new(a), Box::new(b)), |a: Expr, b: Expr| Expr::Sub(Box::new(a), Box::new(b)));
    let (mul, div) = (|a: Expr, b: Expr| Expr::Mul(Box::new(a), Box::new(b)), |a: Expr, b: Expr| Expr::Div(Box::new(a), Box::new(b)));
    let half = || Expr::Num(0.5);
    // rounds the size and keeps the sign
    let towards = |v: &Expr, extra: Option<Expr>| {
        let size = call(Func::Abs, v.clone());
        mul(
            call(Func::Sign, v.clone()),
            call(
                Func::Floor,
                match extra {
                    Some(e) => add(size, e),
                    None => size,
                },
            ),
        )
    };
    Some(match (name, args) {
        ("mod", [a, b]) => sub(a.clone(), mul(b.clone(), call(Func::Floor, div(a.clone(), b.clone())))),
        ("rem", [a, b]) => sub(a.clone(), mul(b.clone(), towards(&div(a.clone(), b.clone()), None))),
        ("hypot", [a, b]) => call(Func::Sqrt, add(mul(a.clone(), a.clone()), mul(b.clone(), b.clone()))),
        ("round", [v]) => towards(v, Some(half())),
        ("fix", [v]) => towards(v, None),
        ("sind", [v]) => call(Func::Sin, mul(v.clone(), Expr::Num(PI / 180.0))),
        ("cosd", [v]) => call(Func::Cos, mul(v.clone(), Expr::Num(PI / 180.0))),
        ("square", [v]) => sub(mul(Expr::Num(2.0), call(Func::Step, call(Func::Sin, v.clone()))), Expr::Num(1.0)),
        ("sawtooth", [v]) => {
            let turns = div(v.clone(), Expr::Num(2.0 * PI));
            sub(mul(Expr::Num(2.0), sub(turns.clone(), call(Func::Floor, turns))), Expr::Num(1.0))
        }
        // a tiny shift avoids 0/0 without changing any digit that can be seen
        ("sinc", [v]) => {
            let p = add(mul(Expr::Num(PI), v.clone()), Expr::Num(1e-12));
            div(call(Func::Sin, p.clone()), p)
        }
        _ => return None,
    })
}

struct Parser {
    toks: Vec<Tok>,
    pos: usize,
}

impl Parser {
    fn peek(&self) -> Option<&Tok> {
        self.toks.get(self.pos)
    }
    fn next(&mut self) -> Option<Tok> {
        let t = self.toks.get(self.pos).cloned();
        self.pos += 1;
        t
    }
    fn expect(&mut self, t: Tok, what: &str) -> DspResult<()> {
        match self.next() {
            Some(ref x) if *x == t => Ok(()),
            other => Err(DspError::InvalidArgument(format!("expected {what}, found {other:?}"))),
        }
    }

    fn expr(&mut self) -> DspResult<Expr> {
        let mut lhs = self.both()?;
        while let Some(Tok::Op('|')) = self.peek() {
            self.next();
            let rhs = self.both()?;
            lhs = Expr::Max(Box::new(truth(lhs)), Box::new(truth(rhs)));
        }
        Ok(lhs)
    }

    fn both(&mut self) -> DspResult<Expr> {
        let mut lhs = self.comparison()?;
        while let Some(Tok::Op('&')) = self.peek() {
            self.next();
            let rhs = self.comparison()?;
            lhs = Expr::Min(Box::new(truth(lhs)), Box::new(truth(rhs)));
        }
        Ok(lhs)
    }

    fn comparison(&mut self) -> DspResult<Expr> {
        let lhs = self.sum()?;
        let Some(Tok::Op(c @ ('<' | '>' | 'L' | 'G' | 'E' | 'N'))) = self.peek().cloned() else { return Ok(lhs) };
        self.next();
        let rhs = self.sum()?;
        // `reached(a, b)` is 1 where a >= b
        let reached = |a: &Expr, b: &Expr| Expr::Call(Func::Step, Box::new(Expr::Sub(Box::new(a.clone()), Box::new(b.clone()))));
        Ok(match c {
            'G' => reached(&lhs, &rhs),
            'L' => reached(&rhs, &lhs),
            '<' => opposite(reached(&lhs, &rhs)),
            '>' => opposite(reached(&rhs, &lhs)),
            'E' => Expr::Min(Box::new(reached(&lhs, &rhs)), Box::new(reached(&rhs, &lhs))),
            _ => opposite(Expr::Min(Box::new(reached(&lhs, &rhs)), Box::new(reached(&rhs, &lhs)))),
        })
    }

    fn sum(&mut self) -> DspResult<Expr> {
        let mut lhs = self.term()?;
        while let Some(Tok::Op(c)) = self.peek() {
            let c = *c;
            if c != '+' && c != '-' {
                break;
            }
            self.next();
            let rhs = self.term()?;
            lhs = if c == '+' { Expr::Add(Box::new(lhs), Box::new(rhs)) } else { Expr::Sub(Box::new(lhs), Box::new(rhs)) };
        }
        Ok(lhs)
    }

    fn term(&mut self) -> DspResult<Expr> {
        let mut lhs = self.unary()?;
        loop {
            match self.peek() {
                Some(Tok::Op('*')) => {
                    self.next();
                    let rhs = self.unary()?;
                    lhs = Expr::Mul(Box::new(lhs), Box::new(rhs));
                }
                Some(Tok::Op('/')) => {
                    self.next();
                    let rhs = self.unary()?;
                    lhs = Expr::Div(Box::new(lhs), Box::new(rhs));
                }
                // implicit multiplication: 2x, 2 sin(t), (a)(b)
                Some(Tok::Ident(_)) | Some(Tok::LParen) | Some(Tok::Num(_)) => {
                    let rhs = self.unary()?;
                    lhs = Expr::Mul(Box::new(lhs), Box::new(rhs));
                }
                _ => break,
            }
        }
        Ok(lhs)
    }

    fn unary(&mut self) -> DspResult<Expr> {
        if let Some(Tok::Op('-')) = self.peek() {
            self.next();
            let inner = self.unary()?;
            return Ok(Expr::Neg(Box::new(inner)));
        }
        if let Some(Tok::Op('+')) = self.peek() {
            self.next();
            return self.unary();
        }
        if let Some(Tok::Op('~')) = self.peek() {
            self.next();
            return Ok(opposite(truth(self.unary()?)));
        }
        self.power()
    }

    fn power(&mut self) -> DspResult<Expr> {
        let base = self.atom()?;
        if let Some(Tok::Op('^')) = self.peek() {
            self.next();
            let exponent = self.unary()?; // right associative, allows 2^-1
            return Ok(Expr::Pow(Box::new(base), Box::new(exponent)));
        }
        Ok(base)
    }

    fn atom(&mut self) -> DspResult<Expr> {
        match self.next() {
            Some(Tok::Num(v)) => Ok(Expr::Num(v)),
            Some(Tok::LParen) => {
                let e = self.expr()?;
                self.expect(Tok::RParen, "')'")?;
                Ok(e)
            }
            Some(Tok::Ident(name)) => {
                if let Some(Tok::LParen) = self.peek() {
                    self.next();
                    let first = self.expr()?;
                    let mut args = vec![first];
                    while let Some(Tok::Comma) = self.peek() {
                        self.next();
                        args.push(self.expr()?);
                    }
                    self.expect(Tok::RParen, "')'")?;
                    let lname = name.to_ascii_lowercase();
                    if let Some(e) = composed(&lname, &args) {
                        return Ok(e);
                    }
                    match (lname.as_str(), args.len()) {
                        ("pow", 2) => {
                            let b = args.remove(1);
                            let a = args.remove(0);
                            Ok(Expr::Pow(Box::new(a), Box::new(b)))
                        }
                        ("max", 2) => {
                            let b = args.remove(1);
                            let a = args.remove(0);
                            Ok(Expr::Max(Box::new(a), Box::new(b)))
                        }
                        ("min", 2) => {
                            let b = args.remove(1);
                            let a = args.remove(0);
                            Ok(Expr::Min(Box::new(a), Box::new(b)))
                        }
                        (_, 1) => {
                            let f = Func::parse(&lname).ok_or_else(|| DspError::InvalidArgument(format!("unknown function '{name}'")))?;
                            Ok(Expr::Call(f, Box::new(args.remove(0))))
                        }
                        _ => Err(DspError::InvalidArgument(format!("function '{name}' takes a different number of arguments"))),
                    }
                } else {
                    match name.to_ascii_lowercase().as_str() {
                        "pi" => Ok(Expr::Num(PI)),
                        "e" => Ok(Expr::Num(E)),
                        _ => Ok(Expr::Var(name)),
                    }
                }
            }
            other => Err(DspError::InvalidArgument(format!("unexpected token {other:?}"))),
        }
    }
}

pub fn parse(s: &str) -> DspResult<Expr> {
    let toks = tokenize(s)?;
    if toks.is_empty() {
        return Err(DspError::InvalidArgument("empty expression".into()));
    }
    let mut p = Parser { toks, pos: 0 };
    let e = p.expr()?;
    if p.pos != p.toks.len() {
        return Err(DspError::InvalidArgument(format!("unexpected input after the expression: {:?}", p.toks[p.pos])));
    }
    Ok(e)
}

// ---------------------------------------------------------------------------------------------
// Evaluation
// ---------------------------------------------------------------------------------------------

pub type Env<'a> = HashMap<&'a str, f64>;

impl Expr {
    pub fn eval(&self, env: &Env) -> DspResult<f64> {
        Ok(match self {
            Expr::Num(v) => *v,
            Expr::Var(name) => *env.get(name.as_str()).ok_or_else(|| DspError::InvalidArgument(format!("unknown variable '{name}'")))?,
            Expr::Add(a, b) => a.eval(env)? + b.eval(env)?,
            Expr::Sub(a, b) => a.eval(env)? - b.eval(env)?,
            Expr::Mul(a, b) => a.eval(env)? * b.eval(env)?,
            Expr::Div(a, b) => a.eval(env)? / b.eval(env)?,
            Expr::Pow(a, b) => a.eval(env)?.powf(b.eval(env)?),
            Expr::Neg(a) => -a.eval(env)?,
            Expr::Call(f, a) => f.apply(a.eval(env)?),
            Expr::Max(a, b) => a.eval(env)?.max(b.eval(env)?),
            Expr::Min(a, b) => a.eval(env)?.min(b.eval(env)?),
        })
    }

    /// Evaluate with a single variable `var` set to each value of `xs`.
    pub fn eval_many(&self, var: &str, xs: &[f64], extra: &Env) -> DspResult<Vec<f64>> {
        let mut env = extra.clone();
        let mut out = Vec::with_capacity(xs.len());
        for &x in xs {
            env.insert(var, x);
            out.push(self.eval(&env)?);
        }
        Ok(out)
    }

    pub fn variables(&self) -> Vec<String> {
        let mut v = Vec::new();
        self.collect_vars(&mut v);
        v.sort();
        v.dedup();
        v
    }

    fn collect_vars(&self, out: &mut Vec<String>) {
        match self {
            Expr::Num(_) => {}
            Expr::Var(n) => out.push(n.clone()),
            Expr::Add(a, b) | Expr::Sub(a, b) | Expr::Mul(a, b) | Expr::Div(a, b) | Expr::Pow(a, b) | Expr::Max(a, b) | Expr::Min(a, b) => {
                a.collect_vars(out);
                b.collect_vars(out);
            }
            Expr::Neg(a) | Expr::Call(_, a) => a.collect_vars(out),
        }
    }

    fn precedence(&self) -> u8 {
        match self {
            // written as a quotient or as a product with pi
            Expr::Num(v) if *v > 0.0 && fmt_num(*v).contains(['/', '*']) => 2,
            Expr::Add(..) | Expr::Sub(..) => 1,
            Expr::Mul(..) | Expr::Div(..) => 2,
            Expr::Neg(..) => 3,
            Expr::Pow(..) => 4,
            _ => 5,
        }
    }

    fn fmt_child(&self, child: &Expr, min_prec: u8) -> String {
        let s = child.to_string();
        if child.precedence() < min_prec { format!("({s})") } else { s }
    }
}

/// Numerator and denominator when the number is a simple fraction.
fn fraction(v: f64) -> Option<(i64, i64)> {
    (1..=60).find_map(|q| {
        let p = v * q as f64;
        ((p - p.round()).abs() < 1e-11 * (1.0 + p.abs()) && p.abs() < 1e6).then_some((p.round() as i64, q))
    })
}

/// A number inside a formula: whole numbers, simple fractions and multiples of pi stay exact.
fn fmt_num(v: f64) -> String {
    if v != 0.0 && v.abs() < 1e-3 || !v.is_finite() {
        let (digits, power) = format!("{v:.5e}").split_once('e').map(|(d, p)| (d.to_string(), p.to_string())).unwrap_or((format!("{v}"), "0".into()));
        let digits = digits.trim_end_matches('0').trim_end_matches('.');
        return if power == "0" { digits.to_string() } else { format!("{digits}e{power}") };
    }
    let quotient = |p: i64, q: i64, unit: &str| {
        let top = match (p, unit) {
            (p, "") => p.to_string(),
            (1, unit) => unit.to_string(),
            (-1, unit) => format!("-{unit}"),
            (p, unit) => format!("{p}*{unit}"),
        };
        if q == 1 { top } else { format!("{top}/{q}") }
    };
    if let Some((p, q)) = fraction(v) {
        return quotient(p, q, "");
    }
    for (unit, size) in [("pi", PI), ("pi^2", PI * PI)] {
        if let Some((p, q)) = fraction(v / size).filter(|(p, q)| p.abs() <= 1000 && *q <= 12) {
            return quotient(p, q, unit);
        }
    }
    let s = format!("{v:.6}");
    s.trim_end_matches('0').trim_end_matches('.').to_string()
}

impl std::fmt::Display for Expr {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        match self {
            Expr::Num(v) => {
                if *v < 0.0 {
                    write!(f, "({})", fmt_num(*v))
                } else {
                    write!(f, "{}", fmt_num(*v))
                }
            }
            Expr::Var(n) => write!(f, "{n}"),
            Expr::Add(a, b) => write!(f, "{} + {}", self.fmt_child(a, 1), self.fmt_child(b, 1)),
            Expr::Sub(a, b) => write!(f, "{} - {}", self.fmt_child(a, 1), self.fmt_child(b, 2)),
            // x/2 reads better than 1/2*x
            Expr::Mul(a, b) if matches!(**a, Expr::Num(c) if c > 0.0 && fraction(c).is_some_and(|(_, q)| q > 1)) => {
                let Expr::Num(c) = **a else { unreachable!("tested above") };
                let (p, q) = fraction(c).unwrap_or((1, 1));
                let b = self.fmt_child(b, 2);
                if p == 1 { write!(f, "{b}/{q}") } else { write!(f, "{p}*{b}/{q}") }
            }
            Expr::Mul(a, b) => write!(f, "{}*{}", self.fmt_child(a, 2), self.fmt_child(b, 2)),
            Expr::Div(a, b) => write!(f, "{}/{}", self.fmt_child(a, 2), self.fmt_child(b, 3)),
            Expr::Pow(a, b) => write!(f, "{}^{}", self.fmt_child(a, 5), self.fmt_child(b, 4)),
            Expr::Neg(a) => write!(f, "-{}", self.fmt_child(a, 2)),
            Expr::Call(func, a) => write!(f, "{}({})", func.name(), a),
            Expr::Max(a, b) => write!(f, "max({a}, {b})"),
            Expr::Min(a, b) => write!(f, "min({a}, {b})"),
        }
    }
}

// ---------------------------------------------------------------------------------------------
// Symbolic differentiation and simplification
// ---------------------------------------------------------------------------------------------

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
fn pow(a: Expr, b: Expr) -> Expr {
    Expr::Pow(Box::new(a), Box::new(b))
}
fn call(f: Func, a: Expr) -> Expr {
    Expr::Call(f, Box::new(a))
}

impl Expr {
    /// Symbolic derivative with respect to `var` (not simplified; call `simplify`).
    pub fn diff(&self, var: &str) -> Expr {
        match self {
            Expr::Num(_) => num(0.0),
            Expr::Var(n) => num(if n == var { 1.0 } else { 0.0 }),
            Expr::Add(a, b) => add(a.diff(var), b.diff(var)),
            Expr::Sub(a, b) => sub(a.diff(var), b.diff(var)),
            Expr::Mul(a, b) => add(mul(a.diff(var), (**b).clone()), mul((**a).clone(), b.diff(var))),
            Expr::Div(a, b) => div(sub(mul(a.diff(var), (**b).clone()), mul((**a).clone(), b.diff(var))), pow((**b).clone(), num(2.0))),
            Expr::Pow(a, b) => {
                let a_has = a.variables().iter().any(|v| v == var);
                let b_has = b.variables().iter().any(|v| v == var);
                if !b_has {
                    // n a^(n-1) a'
                    mul(mul((**b).clone(), pow((**a).clone(), sub((**b).clone(), num(1.0)))), a.diff(var))
                } else if !a_has {
                    // a^b ln(a) b'
                    mul(mul(self.clone(), call(Func::Ln, (**a).clone())), b.diff(var))
                } else {
                    // a^b (b' ln a + b a'/a)
                    mul(self.clone(), add(mul(b.diff(var), call(Func::Ln, (**a).clone())), div(mul((**b).clone(), a.diff(var)), (**a).clone())))
                }
            }
            Expr::Neg(a) => Expr::Neg(Box::new(a.diff(var))),
            Expr::Call(f, a) => {
                let inner = (**a).clone();
                let d_outer = match f {
                    Func::Sin => call(Func::Cos, inner),
                    Func::Cos => Expr::Neg(Box::new(call(Func::Sin, inner))),
                    Func::Tan => div(num(1.0), pow(call(Func::Cos, inner), num(2.0))),
                    Func::Asin => div(num(1.0), call(Func::Sqrt, sub(num(1.0), pow(inner, num(2.0))))),
                    Func::Acos => Expr::Neg(Box::new(div(num(1.0), call(Func::Sqrt, sub(num(1.0), pow(inner, num(2.0))))))),
                    Func::Atan => div(num(1.0), add(num(1.0), pow(inner, num(2.0)))),
                    Func::Sinh => call(Func::Cosh, inner),
                    Func::Cosh => call(Func::Sinh, inner),
                    Func::Tanh => sub(num(1.0), pow(call(Func::Tanh, inner), num(2.0))),
                    Func::Exp => call(Func::Exp, inner),
                    Func::Ln => div(num(1.0), inner),
                    Func::Log10 => div(num(1.0), mul(inner, num(10f64.ln()))),
                    Func::Log2 => div(num(1.0), mul(inner, num(2f64.ln()))),
                    Func::Sqrt => div(num(1.0), mul(num(2.0), call(Func::Sqrt, inner))),
                    Func::Abs => call(Func::Sign, inner),
                    Func::Sign | Func::Floor | Func::Ceil | Func::Step => num(0.0),
                };
                mul(d_outer, a.diff(var))
            }
            // piecewise: derivative of the active branch (evaluated at use time via max/min of derivatives is wrong,
            // so we keep the structure: d/dx max(a,b) = step(a-b) a' + step(b-a) b')
            Expr::Max(a, b) => add(
                mul(call(Func::Step, sub((**a).clone(), (**b).clone())), a.diff(var)),
                mul(call(Func::Step, sub((**b).clone(), (**a).clone())), b.diff(var)),
            ),
            Expr::Min(a, b) => add(
                mul(call(Func::Step, sub((**b).clone(), (**a).clone())), a.diff(var)),
                mul(call(Func::Step, sub((**a).clone(), (**b).clone())), b.diff(var)),
            ),
        }
    }

    /// Constant folding and identity rules, applied bottom-up until nothing changes.
    pub fn simplify(&self) -> Expr {
        let mut cur = self.clone();
        for _ in 0..40 {
            let next = cur.simplify_once();
            if next == cur {
                break;
            }
            cur = next;
        }
        cur
    }

    fn is_num(&self, v: f64) -> bool {
        matches!(self, Expr::Num(x) if (*x - v).abs() < 1e-15)
    }

    fn simplify_once(&self) -> Expr {
        match self {
            Expr::Num(_) | Expr::Var(_) => self.clone(),
            Expr::Add(a, b) => {
                let (a, b) = (a.simplify_once(), b.simplify_once());
                match (&a, &b) {
                    (Expr::Num(x), Expr::Num(y)) => num(x + y),
                    _ if a.is_num(0.0) => b,
                    _ if b.is_num(0.0) => a,
                    (_, Expr::Neg(inner)) => sub(a.clone(), (**inner).clone()),
                    _ if a == b => mul(num(2.0), a),
                    _ => add(a, b),
                }
            }
            Expr::Sub(a, b) => {
                let (a, b) = (a.simplify_once(), b.simplify_once());
                match (&a, &b) {
                    (Expr::Num(x), Expr::Num(y)) => num(x - y),
                    _ if b.is_num(0.0) => a,
                    _ if a.is_num(0.0) => Expr::Neg(Box::new(b)),
                    _ if a == b => num(0.0),
                    (_, Expr::Neg(inner)) => add(a.clone(), (**inner).clone()),
                    _ => sub(a, b),
                }
            }
            Expr::Mul(a, b) => {
                let (a, b) = (a.simplify_once(), b.simplify_once());
                match (&a, &b) {
                    (Expr::Num(x), Expr::Num(y)) => num(x * y),
                    _ if a.is_num(0.0) || b.is_num(0.0) => num(0.0),
                    _ if a.is_num(1.0) => b,
                    _ if b.is_num(1.0) => a,
                    _ if a.is_num(-1.0) => Expr::Neg(Box::new(b)),
                    _ if b.is_num(-1.0) => Expr::Neg(Box::new(a)),
                    // put numbers first
                    (_, Expr::Num(_)) if !matches!(a, Expr::Num(_)) => mul(b.clone(), a.clone()),
                    // one sign in front
                    (Expr::Num(x), _) if *x < 0.0 => Expr::Neg(Box::new(mul(num(-x), b))),
                    (Expr::Neg(inner), _) => Expr::Neg(Box::new(mul((**inner).clone(), b))),
                    (_, Expr::Neg(inner)) => Expr::Neg(Box::new(mul(a.clone(), (**inner).clone()))),
                    // c1 * (c2 * x) → (c1 c2) * x
                    (Expr::Num(x), Expr::Mul(inner_a, inner_b)) => {
                        if let Expr::Num(y) = **inner_a {
                            mul(num(x * y), (**inner_b).clone())
                        } else {
                            mul(a.clone(), b.clone())
                        }
                    }
                    // numbers move outwards, where they meet
                    (Expr::Mul(c, rest), _) if matches!(**c, Expr::Num(_)) => mul((**c).clone(), mul((**rest).clone(), b)),
                    (_, Expr::Mul(c, rest)) if matches!(**c, Expr::Num(_)) => mul((**c).clone(), mul(a, (**rest).clone())),
                    _ if a == b => pow(a.clone(), num(2.0)),
                    _ => mul(a, b),
                }
            }
            Expr::Div(a, b) => {
                let (a, b) = (a.simplify_once(), b.simplify_once());
                match (&a, &b) {
                    (Expr::Num(x), Expr::Num(y)) if *y != 0.0 => num(x / y),
                    _ if a.is_num(0.0) => num(0.0),
                    _ if b.is_num(1.0) => a,
                    _ if a == b => num(1.0),
                    (Expr::Neg(inner), _) => Expr::Neg(Box::new(div((**inner).clone(), b))),
                    (_, Expr::Neg(inner)) => Expr::Neg(Box::new(div(a.clone(), (**inner).clone()))),
                    // divide by a simple number: one factor in front
                    (_, Expr::Num(y)) if *y != 0.0 && fraction(1.0 / y).is_some() => mul(num(1.0 / y), a),
                    (Expr::Mul(c, rest), Expr::Num(y)) if *y != 0.0 && matches!(**c, Expr::Num(_)) => {
                        let Expr::Num(x) = **c else { unreachable!("tested above") };
                        mul(num(x / y), (**rest).clone())
                    }
                    _ => div(a, b),
                }
            }
            Expr::Pow(a, b) => {
                let (a, b) = (a.simplify_once(), b.simplify_once());
                match (&a, &b) {
                    (Expr::Num(x), Expr::Num(y)) => num(x.powf(*y)),
                    _ if b.is_num(0.0) => num(1.0),
                    _ if b.is_num(1.0) => a,
                    _ if a.is_num(1.0) => num(1.0),
                    _ => pow(a, b),
                }
            }
            Expr::Neg(a) => {
                let a = a.simplify_once();
                match a {
                    Expr::Num(x) => num(-x),
                    Expr::Neg(inner) => *inner,
                    _ => Expr::Neg(Box::new(a)),
                }
            }
            Expr::Call(f, a) => {
                let a = a.simplify_once();
                match a {
                    Expr::Num(x) => num(f.apply(x)),
                    _ => Expr::Call(*f, Box::new(a)),
                }
            }
            Expr::Max(a, b) => {
                let (a, b) = (a.simplify_once(), b.simplify_once());
                match (&a, &b) {
                    (Expr::Num(x), Expr::Num(y)) => num(x.max(*y)),
                    _ => Expr::Max(Box::new(a), Box::new(b)),
                }
            }
            Expr::Min(a, b) => {
                let (a, b) = (a.simplify_once(), b.simplify_once());
                match (&a, &b) {
                    (Expr::Num(x), Expr::Num(y)) => num(x.min(*y)),
                    _ => Expr::Min(Box::new(a), Box::new(b)),
                }
            }
        }
    }

    /// n-th derivative, simplified at each step.
    pub fn diff_n(&self, var: &str, n: usize) -> Expr {
        let mut cur = self.simplify();
        for _ in 0..n {
            cur = cur.diff(var).simplify();
        }
        cur
    }
}

// ---------------------------------------------------------------------------------------------
// Taylor series by truncated power-series arithmetic
// ---------------------------------------------------------------------------------------------

/// A truncated power series in (x − a): `c[k]` is the coefficient of (x − a)^k.
#[derive(Debug, Clone, PartialEq)]
struct Series {
    c: Vec<f64>,
}

impl Series {
    fn constant(v: f64, n: usize) -> Series {
        let mut c = vec![0.0; n + 1];
        c[0] = v;
        Series { c }
    }
    fn order(&self) -> usize {
        self.c.len() - 1
    }
    fn add(&self, o: &Series) -> Series {
        Series { c: self.c.iter().zip(&o.c).map(|(a, b)| a + b).collect() }
    }
    fn sub(&self, o: &Series) -> Series {
        Series { c: self.c.iter().zip(&o.c).map(|(a, b)| a - b).collect() }
    }
    fn neg(&self) -> Series {
        Series { c: self.c.iter().map(|a| -a).collect() }
    }
    fn mul(&self, o: &Series) -> Series {
        let n = self.order();
        let mut c = vec![0.0; n + 1];
        for i in 0..=n {
            if self.c[i] == 0.0 {
                continue;
            }
            for j in 0..=n - i {
                c[i + j] += self.c[i] * o.c[j];
            }
        }
        Series { c }
    }
    fn div(&self, o: &Series) -> DspResult<Series> {
        let n = self.order();
        if o.c[0] == 0.0 {
            return Err(DspError::InvalidArgument("division by a quantity that is zero at the expansion point".into()));
        }
        let mut c = vec![0.0; n + 1];
        for k in 0..=n {
            let mut s = self.c[k];
            for j in 1..=k {
                s -= o.c[j] * c[k - j];
            }
            c[k] = s / o.c[0];
        }
        Ok(Series { c })
    }
    fn exp(&self) -> Series {
        let n = self.order();
        let mut e = vec![0.0; n + 1];
        e[0] = self.c[0].exp();
        for k in 1..=n {
            let mut s = 0.0;
            for j in 1..=k {
                s += j as f64 * self.c[j] * e[k - j];
            }
            e[k] = s / k as f64;
        }
        Series { c: e }
    }
    fn ln(&self) -> DspResult<Series> {
        let n = self.order();
        if self.c[0] <= 0.0 {
            return Err(DspError::InvalidArgument("logarithm of a non-positive value at the expansion point".into()));
        }
        let mut l = vec![0.0; n + 1];
        l[0] = self.c[0].ln();
        for k in 1..=n {
            let mut s = 0.0;
            for j in 1..k {
                s += j as f64 * l[j] * self.c[k - j];
            }
            l[k] = (self.c[k] - s / k as f64) / self.c[0];
        }
        Ok(Series { c: l })
    }
    fn sin_cos(&self) -> (Series, Series) {
        let n = self.order();
        let mut s = vec![0.0; n + 1];
        let mut c = vec![0.0; n + 1];
        s[0] = self.c[0].sin();
        c[0] = self.c[0].cos();
        for k in 1..=n {
            let mut ss = 0.0;
            let mut cc = 0.0;
            for j in 1..=k {
                ss += j as f64 * self.c[j] * c[k - j];
                cc += j as f64 * self.c[j] * s[k - j];
            }
            s[k] = ss / k as f64;
            c[k] = -cc / k as f64;
        }
        (Series { c: s }, Series { c })
    }
    fn sinh_cosh(&self) -> (Series, Series) {
        let n = self.order();
        let mut s = vec![0.0; n + 1];
        let mut c = vec![0.0; n + 1];
        s[0] = self.c[0].sinh();
        c[0] = self.c[0].cosh();
        for k in 1..=n {
            let mut ss = 0.0;
            let mut cc = 0.0;
            for j in 1..=k {
                ss += j as f64 * self.c[j] * c[k - j];
                cc += j as f64 * self.c[j] * s[k - j];
            }
            s[k] = ss / k as f64;
            c[k] = cc / k as f64;
        }
        (Series { c: s }, Series { c })
    }
    /// f^α for a real constant α.
    fn powf(&self, alpha: f64) -> DspResult<Series> {
        let n = self.order();
        if self.c[0] == 0.0 {
            // polynomial case: integer α ≥ 0 by repeated multiplication
            if alpha >= 0.0 && (alpha - alpha.round()).abs() < 1e-12 {
                let mut r = Series::constant(1.0, n);
                for _ in 0..alpha.round() as usize {
                    r = r.mul(self);
                }
                return Ok(r);
            }
            return Err(DspError::InvalidArgument("power of a quantity that is zero at the expansion point".into()));
        }
        let mut g = vec![0.0; n + 1];
        g[0] = self.c[0].powf(alpha);
        for k in 1..=n {
            let mut s = 0.0;
            for j in 1..=k {
                s += ((alpha + 1.0) * j as f64 / k as f64 - 1.0) * self.c[j] * g[k - j];
            }
            g[k] = s / self.c[0];
        }
        Ok(Series { c: g })
    }
    /// Integrate a derivative series `w` (= φ'(f)·f') to get φ(f) with value `f0` at the point.
    fn integrate_chain(&self, w: &Series, value0: f64) -> Series {
        // h' = w · f'  ⇒ h_k = (1/k) Σ_{j=1..k} j f_j w_{k-j}
        let n = self.order();
        let mut h = vec![0.0; n + 1];
        h[0] = value0;
        for k in 1..=n {
            let mut s = 0.0;
            for j in 1..=k {
                s += j as f64 * self.c[j] * w.c[k - j];
            }
            h[k] = s / k as f64;
        }
        Series { c: h }
    }
}

fn series_of(e: &Expr, var: &str, a: f64, n: usize, env: &Env) -> DspResult<Series> {
    Ok(match e {
        Expr::Num(v) => Series::constant(*v, n),
        Expr::Var(name) => {
            if name == var {
                let mut s = Series::constant(a, n);
                if n >= 1 {
                    s.c[1] = 1.0;
                }
                s
            } else {
                Series::constant(*env.get(name.as_str()).ok_or_else(|| DspError::InvalidArgument(format!("unknown variable '{name}'")))?, n)
            }
        }
        Expr::Add(x, y) => series_of(x, var, a, n, env)?.add(&series_of(y, var, a, n, env)?),
        Expr::Sub(x, y) => series_of(x, var, a, n, env)?.sub(&series_of(y, var, a, n, env)?),
        Expr::Mul(x, y) => series_of(x, var, a, n, env)?.mul(&series_of(y, var, a, n, env)?),
        Expr::Div(x, y) => series_of(x, var, a, n, env)?.div(&series_of(y, var, a, n, env)?)?,
        Expr::Neg(x) => series_of(x, var, a, n, env)?.neg(),
        Expr::Pow(x, y) => {
            let base = series_of(x, var, a, n, env)?;
            let expo = series_of(y, var, a, n, env)?;
            if expo.c[1..].iter().all(|v| *v == 0.0) { base.powf(expo.c[0])? } else { expo.mul(&base.ln()?).exp() }
        }
        Expr::Max(x, y) | Expr::Min(x, y) => {
            let sx = series_of(x, var, a, n, env)?;
            let sy = series_of(y, var, a, n, env)?;
            let take_x = if matches!(e, Expr::Max(..)) { sx.c[0] >= sy.c[0] } else { sx.c[0] <= sy.c[0] };
            if take_x { sx } else { sy }
        }
        Expr::Call(f, x) => {
            let s = series_of(x, var, a, n, env)?;
            match f {
                Func::Exp => s.exp(),
                Func::Ln => s.ln()?,
                Func::Log10 => {
                    let mut l = s.ln()?;
                    for v in &mut l.c {
                        *v /= 10f64.ln();
                    }
                    l
                }
                Func::Log2 => {
                    let mut l = s.ln()?;
                    for v in &mut l.c {
                        *v /= 2f64.ln();
                    }
                    l
                }
                Func::Sin => s.sin_cos().0,
                Func::Cos => s.sin_cos().1,
                Func::Tan => {
                    let (si, co) = s.sin_cos();
                    si.div(&co)?
                }
                Func::Sinh => s.sinh_cosh().0,
                Func::Cosh => s.sinh_cosh().1,
                Func::Tanh => {
                    let (si, co) = s.sinh_cosh();
                    si.div(&co)?
                }
                Func::Sqrt => s.powf(0.5)?,
                Func::Atan => {
                    // w = 1 / (1 + f²)
                    let one = Series::constant(1.0, n);
                    let w = one.div(&one.add(&s.mul(&s)))?;
                    s.integrate_chain(&w, s.c[0].atan())
                }
                Func::Asin => {
                    let one = Series::constant(1.0, n);
                    let w = one.sub(&s.mul(&s)).powf(-0.5)?;
                    s.integrate_chain(&w, s.c[0].asin())
                }
                Func::Acos => {
                    let one = Series::constant(1.0, n);
                    let w = one.sub(&s.mul(&s)).powf(-0.5)?.neg();
                    s.integrate_chain(&w, s.c[0].acos())
                }
                Func::Abs => {
                    if s.c[0] > 0.0 {
                        s
                    } else if s.c[0] < 0.0 {
                        s.neg()
                    } else {
                        return Err(DspError::InvalidArgument("abs is not differentiable at the expansion point".into()));
                    }
                }
                Func::Sign | Func::Floor | Func::Ceil | Func::Step => Series::constant(f.apply(s.c[0]), n),
            }
        }
    })
}

#[derive(Debug, Clone, PartialEq, Serialize, Deserialize, Default)]
pub struct Taylor {
    pub center: f64,
    /// Coefficients `c[k]` of `(x − center)^k`, k = 0..=order.
    pub coefficients: Vec<f64>,
    /// `f^(k)(center)` = k! · c[k].
    pub derivatives: Vec<f64>,
    /// Ratio-test estimate of the radius of convergence (`None` when it cannot be estimated).
    pub radius_estimate: Option<f64>,
}

impl Taylor {
    /// Value of the truncated series at `x`.
    pub fn eval(&self, x: f64) -> f64 {
        let u = x - self.center;
        let mut acc = 0.0;
        for c in self.coefficients.iter().rev() {
            acc = acc * u + c;
        }
        acc
    }

    pub fn eval_many(&self, xs: &[f64]) -> Vec<f64> {
        xs.iter().map(|&x| self.eval(x)).collect()
    }

    /// The polynomial as text, e.g. `1 + (x - 2) - (x - 2)^2/2`.
    pub fn to_text(&self, var: &str) -> String {
        let u = match self.center {
            0.0 => var.to_string(),
            c if c > 0.0 => format!("({var} - {})", fmt_num(c)),
            c => format!("({var} + {})", fmt_num(-c)),
        };
        let mut text = String::new();
        for (k, c) in self.coefficients.iter().enumerate().filter(|(_, c)| c.abs() >= 1e-15) {
            text.push_str(match (text.is_empty(), *c < 0.0) {
                (true, true) => "-",
                (true, false) => "",
                (false, true) => " - ",
                (false, false) => " + ",
            });
            let size = c.abs();
            let power = match k {
                0 => {
                    text.push_str(&fmt_num(size));
                    continue;
                }
                1 => u.clone(),
                k => format!("{u}^{k}"),
            };
            // the denominators of a Taylor polynomial are factorials and their parts
            let simple = (1..=5040).map(|q| (size * q as f64, q)).find(|(p, _)| (p - p.round()).abs() < 1e-11 * (1.0 + p) && *p <= 1000.0);
            text.push_str(&match simple {
                Some((p, q)) => {
                    let top = if p.round() == 1.0 { power } else { format!("{}·{power}", p.round()) };
                    if q == 1 { top } else { format!("{top}/{q}") }
                }
                None => format!("{}·{power}", fmt_num(size)),
            });
        }
        if text.is_empty() { "0".into() } else { text }
    }
}

/// Taylor coefficients of `expr` in `var` around `center` up to `order`, by exact power-series
/// arithmetic (no finite differences). Other variables come from `env`.
pub fn taylor(expr: &Expr, var: &str, center: f64, order: usize, env: &Env) -> DspResult<Taylor> {
    let s = series_of(expr, var, center, order, env)?;
    let mut fact = 1.0;
    let mut derivatives = Vec::with_capacity(order + 1);
    for (k, c) in s.c.iter().enumerate() {
        if k > 0 {
            fact *= k as f64;
        }
        derivatives.push(c * fact);
    }
    let mut ratios = Vec::new();
    for k in 1..s.c.len() {
        if s.c[k].abs() > 1e-12 && s.c[k - 1].abs() > 1e-12 {
            ratios.push((s.c[k - 1] / s.c[k]).abs());
        }
    }
    let radius_estimate = if ratios.len() >= 3 { Some(ratios[ratios.len() - 3..].iter().sum::<f64>() / 3.0) } else { None };
    Ok(Taylor { center, coefficients: s.c, derivatives, radius_estimate })
}

#[cfg(test)]
mod tests {
    use super::*;

    fn env1(name: &str, v: f64) -> Env<'_> {
        let mut e = Env::new();
        e.insert(name, v);
        e
    }

    #[test]
    fn parses_and_evaluates() {
        let e = parse("2*sin(pi*t) + t^2 - 3/(t+1)").unwrap();
        let v = e.eval(&env1("t", 0.5)).unwrap();
        assert!((v - (2.0 + 0.25 - 2.0)).abs() < 1e-12);
        assert!((parse("2^3^2").unwrap().eval(&Env::new()).unwrap() - 512.0).abs() < 1e-12);
        assert!((parse("-2^2").unwrap().eval(&Env::new()).unwrap() + 4.0).abs() < 1e-12);
        assert!((parse("2x").unwrap().eval(&env1("x", 3.0)).unwrap() - 6.0).abs() < 1e-12);
        assert!((parse("max(1, 2) + min(3, 4) + pow(2, 5)").unwrap().eval(&Env::new()).unwrap() - 37.0).abs() < 1e-12);
        assert!((parse("1e-3 + 2.5E2").unwrap().eval(&Env::new()).unwrap() - 250.001).abs() < 1e-12);
        assert!(parse("sin(").is_err());
        assert!(parse("foo(1)").is_err());
        assert!(parse("1 +").is_err());
    }

    #[test]
    fn derivative_is_correct() {
        let e = parse("x^3 + sin(2*x) * exp(x) + ln(x)").unwrap();
        let d = e.diff("x").simplify();
        let x: f64 = 0.7;
        let expect = 3.0 * x * x + (2.0 * (2.0 * x).cos() * x.exp() + (2.0 * x).sin() * x.exp()) + 1.0 / x;
        let got = d.eval(&env1("x", x)).unwrap();
        assert!((got - expect).abs() < 1e-12, "{got} vs {expect}: {d}");
        let d2 = parse("x^2").unwrap().diff_n("x", 2);
        assert_eq!(d2.to_string(), "2");
        let dx = parse("3*x").unwrap().diff("x").simplify();
        assert_eq!(dx.to_string(), "3");
        let dp = parse("x^x").unwrap().diff("x").simplify();
        let g = dp.eval(&env1("x", 2.0)).unwrap();
        assert!((g - 4.0 * (1.0 + 2f64.ln())).abs() < 1e-12);
    }

    #[test]
    fn taylor_of_exp_and_sin() {
        let e = parse("exp(x)").unwrap();
        let t = taylor(&e, "x", 0.0, 8, &Env::new()).unwrap();
        let mut fact = 1.0;
        for (k, c) in t.coefficients.iter().enumerate() {
            if k > 0 {
                fact *= k as f64;
            }
            assert!((c - 1.0 / fact).abs() < 1e-14, "k={k} c={c}");
        }
        let s = taylor(&parse("sin(x)").unwrap(), "x", 0.0, 7, &Env::new()).unwrap();
        assert!(
            (s.coefficients[1] - 1.0).abs() < 1e-14
                && (s.coefficients[3] + 1.0 / 6.0).abs() < 1e-14
                && (s.coefficients[5] - 1.0 / 120.0).abs() < 1e-14
        );
        assert!((s.eval(0.3) - 0.3f64.sin()).abs() < 1e-9);
        // around a point other than zero, and composite functions
        let c = taylor(&parse("ln(1+x) / (2 + cos(x))").unwrap(), "x", 0.5, 10, &Env::new()).unwrap();
        let f = |x: f64| (1.0 + x).ln() / (2.0 + x.cos());
        assert!((c.eval(0.6) - f(0.6)).abs() < 1e-9);
        assert!((c.derivatives[1] - (parse("ln(1+x) / (2 + cos(x))").unwrap().diff("x").eval(&env1("x", 0.5)).unwrap())).abs() < 1e-12);
        // 1/(1-x) has radius 1
        let g = taylor(&parse("1/(1-x)").unwrap(), "x", 0.0, 12, &Env::new()).unwrap();
        assert!((g.radius_estimate.unwrap() - 1.0).abs() < 1e-9);
        let a = taylor(&parse("atan(x) + sqrt(1+x) + tanh(x) + x^2.5 + 2^x").unwrap(), "x", 0.4, 9, &Env::new()).unwrap();
        let fa = |x: f64| x.atan() + (1.0 + x).sqrt() + x.tanh() + x.powf(2.5) + 2f64.powf(x);
        assert!((a.eval(0.45) - fa(0.45)).abs() < 1e-9);
    }

    #[test]
    fn display_round_trips() {
        let e = parse("(x + 1) * (x - 2) / x^2").unwrap();
        let s = e.to_string();
        let back = parse(&s).unwrap();
        assert!((back.eval(&env1("x", 1.3)).unwrap() - e.eval(&env1("x", 1.3)).unwrap()).abs() < 1e-12, "{s}");
        let t = taylor(&parse("cos(x)").unwrap(), "x", 0.0, 4, &Env::new()).unwrap();
        assert_eq!(t.to_text("x"), "1 - x^2/2 + x^4/24");
        let t = taylor(&parse("sin(x)").unwrap(), "x", 0.0, 7, &Env::new()).unwrap();
        assert_eq!(t.to_text("x"), "x - x^3/6 + x^5/120 - x^7/5040");
        let t = taylor(&parse("x^2").unwrap(), "x", 1.0, 3, &Env::new()).unwrap();
        assert_eq!(t.to_text("x"), "1 + 2·(x - 1) + (x - 1)^2");
        for (text, shown) in [
            ("0.5*x", "x/2"),
            ("2*pi*x", "2*pi*x"),
            ("x^(1/3)", "x^(1/3)"),
            ("-1.5*sin(x)", "-3*sin(x)/2"),
            ("0.000012*x", "1.2e-5*x"),
            ("1.2345678*x", "1.234568*x"),
            ("(x - 1)*2/4", "(x - 1)/2"),
        ] {
            assert_eq!(parse(text).unwrap().simplify().to_string(), shown, "{text}");
        }
        assert_eq!(parse("sin(2*pi*x)").unwrap().diff("x").simplify().to_string(), "2*pi*cos(2*pi*x)");
        assert_eq!(parse("x^2*sin(3*x)").unwrap().diff("x").simplify().to_string(), "2*x*sin(3*x) + 3*x^2*cos(3*x)");
    }

    #[test]
    fn comparisons_and_matlab_operators() {
        let at = |text: &str, t: f64| {
            let mut env = Env::new();
            env.insert("t", t);
            env.insert("x", -2.5);
            parse(text).unwrap_or_else(|e| panic!("{text}: {e}")).eval(&env).unwrap()
        };
        for (text, t, expected) in [
            ("t > 4", 5.0, 1.0),
            ("t > 4", 4.0, 0.0),
            ("t >= 4", 4.0, 1.0),
            ("t < 4", 4.0, 0.0),
            ("t <= 4", 4.0, 1.0),
            ("t == 4", 4.0, 1.0),
            ("t ~= 4", 4.0, 0.0),
            ("(t > 1) & (t < 3)", 2.0, 1.0),
            ("(t > 1) && (t < 3)", 3.5, 0.0),
            ("(t < 1) | (t > 3)", 3.5, 1.0),
            ("~(t > 1)", 2.0, 0.0),
            ("(t > 4)*2 - (t > 9)*3", 10.0, -1.0),
            ("mod(t, 2.3) < 0.02", 4.61, 1.0),
            ("t.^2 ./ 2 .* 3", 2.0, 6.0),
            ("round(x)", 0.0, -3.0),
            ("fix(x)", 0.0, -2.0),
            ("rem(x, 2)", 0.0, -0.5),
            ("mod(x, 2)", 0.0, 1.5),
            ("hypot(3, t)", 4.0, 5.0),
            ("sinc(t)", 0.0, 1.0),
            ("square(t)", 4.0, -1.0),
            ("sind(t)", 30.0, 0.5),
            ("(1 - t) & (t > 0)", 5.0, 1.0),
            ("max(t, 3) & 1", 5.0, 1.0),
        ] {
            let v = at(text, t);
            assert!((v - expected).abs() < 1e-9, "{text} at {t}: {v}");
        }
        assert!(parse("t = 3").is_err());
    }
}
