//! Recursive-descent parser with MATLAB's operator precedence, command syntax and `end` inside
//! indices.

use crate::ast::{Expr, FuncDef, LValue, Program, Stmt};
use crate::error::{MlError, MlResult};
use crate::lexer::{Kw, Tok, Token, tokenize};
use std::collections::HashSet;

pub struct Parser<'a> {
    toks: Vec<Token>,
    pos: usize,
    src: &'a str,
    /// Names known to be variables (command syntax is never used for them).
    known_vars: HashSet<String>,
    /// Depth of index argument lists (`end` is a value inside them).
    index_depth: usize,
}

/// Parse a whole script or function file.
pub fn parse(src: &str, known_vars: &[String]) -> MlResult<Program> {
    let toks = tokenize(src)?;
    let mut p = Parser { toks, pos: 0, src, known_vars: known_vars.iter().cloned().collect(), index_depth: 0 };
    p.program()
}

impl<'a> Parser<'a> {
    fn peek(&self) -> &Tok {
        &self.toks[self.pos].tok
    }
    fn peek_at(&self, k: usize) -> &Tok {
        &self.toks[(self.pos + k).min(self.toks.len() - 1)].tok
    }
    fn token(&self) -> &Token {
        &self.toks[self.pos]
    }
    fn line(&self) -> usize {
        self.toks[self.pos].line
    }
    fn next(&mut self) -> Token {
        let t = self.toks[self.pos].clone();
        if self.pos < self.toks.len() - 1 {
            self.pos += 1;
        }
        t
    }
    fn is_op(&self, op: &str) -> bool {
        matches!(self.peek(), Tok::Op(o) if *o == op)
    }
    fn eat_op(&mut self, op: &str) -> bool {
        if self.is_op(op) {
            self.next();
            true
        } else {
            false
        }
    }
    fn expect_op(&mut self, op: &str) -> MlResult<()> {
        if self.eat_op(op) { Ok(()) } else { Err(self.error(&format!("Expected '{op}'"))) }
    }
    fn error(&self, what: &str) -> MlError {
        let found = match self.peek() {
            Tok::Eof => "end of input".to_string(),
            Tok::Newline => "end of line".to_string(),
            t => format!("'{}'", tok_text(t)),
        };
        MlError::new("MATLAB:parse", format!("{what} but found {found} (line {}).", self.line())).at_line(self.line())
    }
    fn skip_newlines(&mut self) {
        while matches!(self.peek(), Tok::Newline | Tok::Semi | Tok::Comma) {
            self.next();
        }
    }

    fn program(&mut self) -> MlResult<Program> {
        let mut prog = Program::default();
        loop {
            self.skip_newlines();
            match self.peek() {
                Tok::Eof => break,
                Tok::Kw(Kw::Function) => {
                    let f = self.function_def()?;
                    prog.functions.push(f);
                }
                _ => {
                    let s = self.statement()?;
                    prog.stmts.push(s);
                }
            }
        }
        Ok(prog)
    }

    fn function_def(&mut self) -> MlResult<FuncDef> {
        let line = self.line();
        self.next(); // function
        let mut outputs = Vec::new();
        let mut name;
        // function [a, b] = name(...)  |  function a = name(...)  |  function name(...)
        if self.eat_op("[") {
            loop {
                match self.next().tok {
                    Tok::Ident(n) => outputs.push(n),
                    Tok::Comma => {}
                    Tok::Op("]") => break,
                    _ => return Err(self.error("Expected an output name")),
                }
            }
            self.expect_op("=")?;
            name = self.ident()?;
        } else {
            name = self.ident()?;
            if self.eat_op("=") {
                outputs.push(name);
                name = self.ident()?;
            }
        }
        // dotted names (package functions) are not supported; keep the last part
        let mut params = Vec::new();
        if self.eat_op("(") {
            loop {
                match self.next().tok {
                    Tok::Ident(n) => params.push(n),
                    Tok::Op("~") => params.push("~".into()),
                    Tok::Comma => {}
                    Tok::Op(")") => break,
                    _ => return Err(self.error("Expected a parameter name")),
                }
            }
        }
        let saved = std::mem::take(&mut self.known_vars);
        self.known_vars = params.iter().cloned().collect();
        let body = self.block(&[Kw::End, Kw::Function])?;
        self.known_vars = saved;
        if matches!(self.peek(), Tok::Kw(Kw::End)) {
            self.next();
        }
        Ok(FuncDef { name, params, outputs, body, line })
    }

    fn ident(&mut self) -> MlResult<String> {
        match self.next().tok {
            Tok::Ident(n) => Ok(n),
            _ => {
                self.pos -= 1;
                Err(self.error("Expected a name"))
            }
        }
    }

    /// Statements until one of the terminating keywords (not consumed).
    fn block(&mut self, terminators: &[Kw]) -> MlResult<Vec<Stmt>> {
        let mut out = Vec::new();
        loop {
            self.skip_newlines();
            match self.peek() {
                Tok::Eof => return Ok(out),
                Tok::Kw(k) if terminators.contains(k) => return Ok(out),
                Tok::Kw(Kw::Function) if !terminators.contains(&Kw::Function) => return Err(self.error("A function definition cannot appear here")),
                _ => out.push(self.statement()?),
            }
        }
    }

    fn end_of_statement(&mut self) -> bool {
        // returns `print` (no semicolon)
        match self.peek() {
            Tok::Semi => {
                self.next();
                if matches!(self.peek(), Tok::Newline) {
                    self.next();
                }
                false
            }
            Tok::Comma | Tok::Newline => {
                self.next();
                true
            }
            Tok::Eof => true,
            _ => true,
        }
    }

    fn expect_end(&mut self, what: &str) -> MlResult<()> {
        self.skip_newlines();
        if matches!(self.peek(), Tok::Kw(Kw::End)) {
            self.next();
            Ok(())
        } else {
            Err(self.error(&format!("Expected 'end' to close the {what}")))
        }
    }

    fn statement(&mut self) -> MlResult<Stmt> {
        let line = self.line();
        match self.peek().clone() {
            Tok::Kw(Kw::If) => {
                self.next();
                let mut clauses = Vec::new();
                let cond = self.expr()?;
                let body = self.block(&[Kw::Elseif, Kw::Else, Kw::End])?;
                clauses.push((cond, body));
                let mut otherwise = None;
                loop {
                    self.skip_newlines();
                    match self.peek() {
                        Tok::Kw(Kw::Elseif) => {
                            self.next();
                            let c = self.expr()?;
                            let b = self.block(&[Kw::Elseif, Kw::Else, Kw::End])?;
                            clauses.push((c, b));
                        }
                        Tok::Kw(Kw::Else) => {
                            self.next();
                            // `else if` on one line is an else with a nested if
                            otherwise = Some(self.block(&[Kw::End])?);
                        }
                        _ => break,
                    }
                }
                self.expect_end("if")?;
                Ok(Stmt::If { clauses, otherwise, line })
            }
            Tok::Kw(Kw::For) => {
                self.next();
                let paren = self.eat_op("(");
                let var = self.ident()?;
                self.known_vars.insert(var.clone());
                self.expect_op("=")?;
                let iter = self.expr()?;
                if paren {
                    self.expect_op(")")?;
                }
                let body = self.block(&[Kw::End])?;
                self.expect_end("for")?;
                Ok(Stmt::For { var, iter, body, line })
            }
            Tok::Kw(Kw::While) => {
                self.next();
                let cond = self.expr()?;
                let body = self.block(&[Kw::End])?;
                self.expect_end("while")?;
                Ok(Stmt::While { cond, body, line })
            }
            Tok::Kw(Kw::Switch) => {
                self.next();
                let e = self.expr()?;
                let mut cases = Vec::new();
                let mut otherwise = None;
                loop {
                    self.skip_newlines();
                    match self.peek() {
                        Tok::Kw(Kw::Case) => {
                            self.next();
                            let c = self.expr()?;
                            let b = self.block(&[Kw::Case, Kw::Otherwise, Kw::End])?;
                            cases.push((c, b));
                        }
                        Tok::Kw(Kw::Otherwise) => {
                            self.next();
                            otherwise = Some(self.block(&[Kw::Case, Kw::Otherwise, Kw::End])?);
                        }
                        _ => break,
                    }
                }
                self.expect_end("switch")?;
                Ok(Stmt::Switch { e, cases, otherwise, line })
            }
            Tok::Kw(Kw::Try) => {
                self.next();
                let body = self.block(&[Kw::Catch, Kw::End])?;
                let mut var = None;
                let mut handler = Vec::new();
                self.skip_newlines();
                if matches!(self.peek(), Tok::Kw(Kw::Catch)) {
                    let catch_line = self.line();
                    self.next();
                    // `catch ME` on the same line names the exception variable
                    if let Tok::Ident(n) = self.peek().clone() {
                        if self.line() == catch_line && !matches!(self.peek_at(1), Tok::Op("=") | Tok::Op("(")) {
                            self.next();
                            var = Some(n);
                        }
                    }
                    handler = self.block(&[Kw::End])?;
                }
                self.expect_end("try")?;
                Ok(Stmt::TryCatch { body, var, handler, line })
            }
            Tok::Kw(Kw::Break) => {
                self.next();
                self.end_of_statement();
                Ok(Stmt::Break)
            }
            Tok::Kw(Kw::Continue) => {
                self.next();
                self.end_of_statement();
                Ok(Stmt::Continue)
            }
            Tok::Kw(Kw::Return) => {
                self.next();
                self.end_of_statement();
                Ok(Stmt::Return)
            }
            Tok::Kw(Kw::Global) | Tok::Kw(Kw::Persistent) => {
                self.next();
                let mut names = Vec::new();
                while let Tok::Ident(n) = self.peek().clone() {
                    self.next();
                    self.known_vars.insert(n.clone());
                    names.push(n);
                }
                self.end_of_statement();
                Ok(Stmt::Global(names))
            }
            Tok::Kw(k) => Err(self.error(&format!("Unexpected keyword '{}'", kw_text(k)))),
            Tok::Op("[") if self.multi_assign_ahead() => {
                self.next();
                let mut targets = Vec::new();
                loop {
                    match self.peek() {
                        Tok::Op("]") => {
                            self.next();
                            break;
                        }
                        Tok::Comma => {
                            self.next();
                        }
                        Tok::Op("~") => {
                            self.next();
                            targets.push(LValue::Ignore);
                        }
                        _ => {
                            let e = self.postfix_expr()?;
                            targets.push(self.to_lvalue(e)?);
                        }
                    }
                }
                self.expect_op("=")?;
                let e = self.expr()?;
                for t in &targets {
                    if let Some(n) = t.root_name() {
                        self.known_vars.insert(n.to_string());
                    }
                }
                let print = self.end_of_statement();
                Ok(Stmt::MultiAssign { targets, e, print, line })
            }
            Tok::Ident(name) if self.command_syntax_ahead(&name) => {
                self.next();
                let args = self.command_args();
                let print = self.end_of_statement();
                let e = Expr::Index { base: Box::new(Expr::Ident(name)), args: args.into_iter().map(Expr::Str).collect() };
                Ok(Stmt::Expr { e, print, line })
            }
            _ => {
                let e = self.expr()?;
                if self.is_op("=") {
                    self.next();
                    let target = self.to_lvalue(e)?;
                    let rhs = self.expr()?;
                    if let Some(n) = target.root_name() {
                        self.known_vars.insert(n.to_string());
                    }
                    let print = self.end_of_statement();
                    return Ok(Stmt::Assign { targets: vec![target], e: rhs, print, line });
                }
                let print = self.end_of_statement();
                Ok(Stmt::Expr { e, print, line })
            }
        }
    }

    /// `[a, b] = ...`: a bracket group at statement start followed by `=`.
    fn multi_assign_ahead(&self) -> bool {
        let mut depth = 0i32;
        let mut k = self.pos;
        while k < self.toks.len() {
            match &self.toks[k].tok {
                Tok::Op("[") | Tok::Op("(") | Tok::Op("{") => depth += 1,
                Tok::Op("]") | Tok::Op(")") | Tok::Op("}") => {
                    depth -= 1;
                    if depth == 0 {
                        return matches!(self.toks.get(k + 1).map(|t| &t.tok), Some(Tok::Op("=")));
                    }
                }
                Tok::Newline | Tok::Eof => return false,
                _ => {}
            }
            k += 1;
        }
        false
    }

    /// `hold on`, `format long`, `clear x y`: an identifier that is not a variable, followed by
    /// whitespace and a plain word that does not start an operator expression.
    fn command_syntax_ahead(&self, name: &str) -> bool {
        if self.known_vars.contains(name) {
            return false;
        }
        let next = &self.toks[self.pos + 1];
        if !next.space_before || next.line != self.token().line {
            return false;
        }
        match &next.tok {
            Tok::Ident(_) | Tok::Num(_) | Tok::Str(_) | Tok::DqStr(_) => {
                // `x y` is a command; `x = 1`, `x (1)`, `x + 1` are not
                let after = self.toks.get(self.pos + 2).map(|t| &t.tok);
                !matches!(after, Some(Tok::Op("=")) if matches!(next.tok, Tok::Ident(_)))
            }
            Tok::Op("-") | Tok::Op("+") => {
                // `x -y` is a command only when the sign is glued to the word: `disp -x`
                let after = &self.toks[self.pos + 2];
                !after.space_before && matches!(after.tok, Tok::Ident(_) | Tok::Num(_))
            }
            _ => false,
        }
    }

    /// The words of a command-syntax line, split on whitespace from the source text.
    fn command_args(&mut self) -> Vec<String> {
        let line = self.token().line;
        let start = self.token().start;
        let mut end = start;
        while !matches!(self.peek(), Tok::Newline | Tok::Semi | Tok::Comma | Tok::Eof) && self.token().line == line {
            end = self.token().end;
            self.next();
        }
        let text = &self.src[start..end];
        text.split_whitespace()
            .map(|w| {
                let w = w.trim();
                let w = w.strip_prefix('\'').and_then(|s| s.strip_suffix('\'')).unwrap_or(w);
                w.to_string()
            })
            .collect()
    }

    fn to_lvalue(&self, e: Expr) -> MlResult<LValue> {
        Ok(match e {
            Expr::Ident(n) => LValue::Ident(n),
            Expr::Index { base, args } => LValue::Index { base: Box::new(self.to_lvalue(*base)?), args },
            Expr::CellIndex { base, args } => LValue::CellIndex { base: Box::new(self.to_lvalue(*base)?), args },
            Expr::Field { base, name } => LValue::Field { base: Box::new(self.to_lvalue(*base)?), name },
            Expr::DynField { base, name } => LValue::DynField { base: Box::new(self.to_lvalue(*base)?), name },
            _ => {
                return Err(MlError::new(
                    "MATLAB:parse",
                    format!("The expression to the left of '=' is not a valid target for assignment (line {}).", self.line()),
                ));
            }
        })
    }

    // ------------------------------------------------------------------ expressions

    pub fn expr(&mut self) -> MlResult<Expr> {
        self.or_or()
    }

    fn or_or(&mut self) -> MlResult<Expr> {
        let mut l = self.and_and()?;
        while self.is_op("||") {
            self.next();
            let r = self.and_and()?;
            l = Expr::Binary { op: "||", l: Box::new(l), r: Box::new(r) };
        }
        Ok(l)
    }

    fn and_and(&mut self) -> MlResult<Expr> {
        let mut l = self.or()?;
        while self.is_op("&&") {
            self.next();
            let r = self.or()?;
            l = Expr::Binary { op: "&&", l: Box::new(l), r: Box::new(r) };
        }
        Ok(l)
    }

    fn or(&mut self) -> MlResult<Expr> {
        let mut l = self.and()?;
        while self.is_op("|") {
            self.next();
            let r = self.and()?;
            l = Expr::Binary { op: "|", l: Box::new(l), r: Box::new(r) };
        }
        Ok(l)
    }

    fn and(&mut self) -> MlResult<Expr> {
        let mut l = self.comparison()?;
        while self.is_op("&") {
            self.next();
            let r = self.comparison()?;
            l = Expr::Binary { op: "&", l: Box::new(l), r: Box::new(r) };
        }
        Ok(l)
    }

    fn comparison(&mut self) -> MlResult<Expr> {
        let mut l = self.range()?;
        loop {
            let op = match self.peek() {
                Tok::Op(o @ ("==" | "~=" | "<" | "<=" | ">" | ">=")) => *o,
                _ => break,
            };
            self.next();
            let r = self.range()?;
            l = Expr::Binary { op, l: Box::new(l), r: Box::new(r) };
        }
        Ok(l)
    }

    fn range(&mut self) -> MlResult<Expr> {
        // a bare ':' as an index argument
        if self.index_depth > 0 && self.is_op(":") && matches!(self.peek_at(1), Tok::Comma | Tok::Op(")") | Tok::Op("}")) {
            self.next();
            return Ok(Expr::Colon);
        }
        let first = self.additive()?;
        if !self.is_op(":") {
            return Ok(first);
        }
        self.next();
        let second = self.additive()?;
        if self.is_op(":") {
            self.next();
            let third = self.additive()?;
            return Ok(Expr::Range { start: Box::new(first), step: Some(Box::new(second)), end: Box::new(third) });
        }
        Ok(Expr::Range { start: Box::new(first), step: None, end: Box::new(second) })
    }

    fn additive(&mut self) -> MlResult<Expr> {
        let mut l = self.multiplicative()?;
        loop {
            let op = match self.peek() {
                Tok::Op(o @ ("+" | "-")) => *o,
                _ => break,
            };
            self.next();
            let r = self.multiplicative()?;
            l = Expr::Binary { op, l: Box::new(l), r: Box::new(r) };
        }
        Ok(l)
    }

    fn multiplicative(&mut self) -> MlResult<Expr> {
        let mut l = self.unary()?;
        loop {
            let op = match self.peek() {
                Tok::Op(o @ ("*" | "/" | "\\" | ".*" | "./" | ".\\")) => *o,
                _ => break,
            };
            self.next();
            let r = self.unary()?;
            l = Expr::Binary { op, l: Box::new(l), r: Box::new(r) };
        }
        Ok(l)
    }

    fn unary(&mut self) -> MlResult<Expr> {
        match self.peek() {
            Tok::Op("-") => {
                self.next();
                let e = self.unary()?;
                Ok(Expr::Unary { op: "-", e: Box::new(e) })
            }
            Tok::Op("+") => {
                self.next();
                self.unary()
            }
            Tok::Op("~") => {
                self.next();
                let e = self.unary()?;
                Ok(Expr::Unary { op: "~", e: Box::new(e) })
            }
            _ => self.power(),
        }
    }

    fn power(&mut self) -> MlResult<Expr> {
        let mut base = self.postfix_expr()?;
        loop {
            match self.peek() {
                Tok::Op(o @ ("^" | ".^")) => {
                    let op = *o;
                    self.next();
                    // the exponent may carry a unary sign: 2^-1
                    let exp = match self.peek() {
                        Tok::Op("-") => {
                            self.next();
                            let e = self.power_operand()?;
                            Expr::Unary { op: "-", e: Box::new(e) }
                        }
                        Tok::Op("+") => {
                            self.next();
                            self.power_operand()?
                        }
                        Tok::Op("~") => {
                            self.next();
                            let e = self.power_operand()?;
                            Expr::Unary { op: "~", e: Box::new(e) }
                        }
                        _ => self.power_operand()?,
                    };
                    base = Expr::Binary { op, l: Box::new(base), r: Box::new(exp) };
                }
                Tok::Op(o @ ("'" | ".'")) => {
                    let op = *o;
                    self.next();
                    base = Expr::Postfix { op, e: Box::new(base) };
                }
                _ => break,
            }
        }
        Ok(base)
    }

    fn power_operand(&mut self) -> MlResult<Expr> {
        self.postfix_expr()
    }

    /// Primary with indexing, cell indexing and field access.
    fn postfix_expr(&mut self) -> MlResult<Expr> {
        let mut e = self.primary()?;
        loop {
            match self.peek() {
                // inside `[ ]` and `{ }` the lexer has already turned `a (1)` into two elements
                Tok::Op("(") => {
                    self.next();
                    let args = self.args(")")?;
                    e = Expr::Index { base: Box::new(e), args };
                }
                Tok::Op("{") => {
                    self.next();
                    let args = self.args("}")?;
                    e = Expr::CellIndex { base: Box::new(e), args };
                }
                Tok::Op(".") => {
                    self.next();
                    if self.eat_op("(") {
                        let name = self.expr()?;
                        self.expect_op(")")?;
                        e = Expr::DynField { base: Box::new(e), name: Box::new(name) };
                    } else {
                        let name = self.ident()?;
                        e = Expr::Field { base: Box::new(e), name };
                    }
                }
                _ => break,
            }
        }
        Ok(e)
    }

    fn args(&mut self, close: &str) -> MlResult<Vec<Expr>> {
        let mut args = Vec::new();
        self.index_depth += 1;
        loop {
            while matches!(self.peek(), Tok::Newline) {
                self.next();
            }
            if self.is_op(close) {
                self.next();
                break;
            }
            let a = self.expr()?;
            args.push(a);
            while matches!(self.peek(), Tok::Newline) {
                self.next();
            }
            if matches!(self.peek(), Tok::Comma) {
                self.next();
                continue;
            }
            if self.is_op(close) {
                self.next();
                break;
            }
            self.index_depth -= 1;
            return Err(self.error(&format!("Expected ',' or '{close}'")));
        }
        self.index_depth -= 1;
        Ok(args)
    }

    fn primary(&mut self) -> MlResult<Expr> {
        let t = self.next();
        match t.tok {
            Tok::Num(v) => Ok(Expr::Num(v)),
            Tok::Imag(v) => Ok(Expr::Imag(v)),
            Tok::Str(s) | Tok::DqStr(s) => Ok(Expr::Str(s)),
            Tok::Ident(n) => Ok(Expr::Ident(n)),
            Tok::Kw(Kw::End) if self.index_depth > 0 => Ok(Expr::End),
            Tok::Op("(") => {
                let e = self.expr()?;
                self.expect_op(")")?;
                // parentheses stop a following `(` from being an index of the inner name only in
                // MATLAB's edge cases; `(x)(1)` is an error there, accepted here as an index
                Ok(e)
            }
            Tok::Op("[") => self.matrix_literal("]").map(Expr::Matrix),
            Tok::Op("{") => self.matrix_literal("}").map(Expr::Cell),
            Tok::Op("@") => {
                if self.eat_op("(") {
                    let mut params = Vec::new();
                    loop {
                        match self.next().tok {
                            Tok::Ident(n) => params.push(n),
                            Tok::Op("~") => params.push("~".into()),
                            Tok::Comma => {}
                            Tok::Op(")") => break,
                            _ => return Err(self.error("Expected a parameter name in the anonymous function")),
                        }
                    }
                    let start = self.token().start;
                    let saved_index = self.index_depth;
                    self.index_depth = 0;
                    let body = self.expr()?;
                    self.index_depth = saved_index;
                    let end = self.toks[self.pos.saturating_sub(1)].end;
                    let text = format!("@({}){}", params.join(","), squeeze_spaces(self.src[start..end.max(start)].trim()));
                    Ok(Expr::AnonFunc { params, body: Box::new(body), text })
                } else {
                    let name = self.ident()?;
                    Ok(Expr::FuncHandle(name))
                }
            }
            Tok::Op(":") => Ok(Expr::Colon),
            Tok::Op(o) => {
                self.pos -= 1;
                Err(self.error(&format!("Unexpected '{o}'")))
            }
            Tok::Kw(k) => {
                self.pos -= 1;
                Err(self.error(&format!("Unexpected keyword '{}'", kw_text(k))))
            }
            Tok::Newline | Tok::Semi | Tok::Comma | Tok::Eof => {
                self.pos -= 1;
                Err(self.error("Expected an expression"))
            }
        }
    }

    /// Rows of elements until the closing bracket.
    fn matrix_literal(&mut self, close: &str) -> MlResult<Vec<Vec<Expr>>> {
        let mut rows: Vec<Vec<Expr>> = vec![Vec::new()];
        loop {
            match self.peek() {
                Tok::Op(o) if *o == close => {
                    self.next();
                    break;
                }
                Tok::Semi | Tok::Newline => {
                    self.next();
                    if !rows.last().map(|r| r.is_empty()).unwrap_or(true) {
                        rows.push(Vec::new());
                    }
                }
                Tok::Comma => {
                    self.next();
                }
                Tok::Eof => {
                    return Err(self.error(&format!("Expected '{close}'")));
                }
                _ => {
                    let e = self.expr()?;
                    rows.last_mut().unwrap().push(e);
                }
            }
        }
        if rows.last().map(|r| r.is_empty()).unwrap_or(false) && rows.len() > 1 {
            rows.pop();
        }
        if rows.len() == 1 && rows[0].is_empty() {
            rows.clear();
        }
        Ok(rows)
    }
}

fn tok_text(t: &Tok) -> String {
    match t {
        Tok::Num(v) => format!("{v}"),
        Tok::Imag(v) => format!("{v}i"),
        Tok::Str(s) | Tok::DqStr(s) => s.clone(),
        Tok::Ident(s) => s.clone(),
        Tok::Kw(k) => kw_text(*k).to_string(),
        Tok::Op(o) => o.to_string(),
        Tok::Newline => "newline".into(),
        Tok::Semi => ";".into(),
        Tok::Comma => ",".into(),
        Tok::Eof => "end of input".into(),
    }
}

pub fn kw_text(k: Kw) -> &'static str {
    match k {
        Kw::If => "if",
        Kw::Elseif => "elseif",
        Kw::Else => "else",
        Kw::End => "end",
        Kw::For => "for",
        Kw::While => "while",
        Kw::Break => "break",
        Kw::Continue => "continue",
        Kw::Return => "return",
        Kw::Function => "function",
        Kw::Switch => "switch",
        Kw::Case => "case",
        Kw::Otherwise => "otherwise",
        Kw::Try => "try",
        Kw::Catch => "catch",
        Kw::Global => "global",
        Kw::Persistent => "persistent",
    }
}

/// MATLAB's `func2str` text drops the blanks of an anonymous function outside quotes.
fn squeeze_spaces(src: &str) -> String {
    let mut out = String::with_capacity(src.len());
    let mut quote: Option<char> = None;
    let mut prev = ' ';
    for ch in src.chars() {
        match quote {
            Some(q) => {
                out.push(ch);
                if ch == q {
                    quote = None;
                }
            }
            None => {
                if ch == '"' {
                    quote = Some('"');
                    out.push(ch);
                } else if ch == '\''
                    && !(prev.is_alphanumeric() || prev == '_' || prev == ')' || prev == ']' || prev == '}' || prev == '.' || prev == '\'')
                {
                    quote = Some('\'');
                    out.push(ch);
                } else if ch == ' ' || ch == '\t' {
                    continue;
                } else {
                    out.push(ch);
                }
            }
        }
        if ch != ' ' && ch != '\t' {
            prev = ch;
        }
    }
    out
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn parses_statements_and_precedence() {
        let p = parse("x = 1 + 2 * 3; y = -2^2; z = x(end-1:end)'; [a, b] = size(y);\nif x > 3, disp('big'), else disp('small'); end\nhold on\nf = @(t) sin(t).^2;", &[]).unwrap();
        assert_eq!(p.stmts.len(), 7);
        match &p.stmts[1] {
            Stmt::Assign { e, .. } => assert_eq!(
                *e,
                Expr::Unary { op: "-", e: Box::new(Expr::Binary { op: "^", l: Box::new(Expr::Num(2.0)), r: Box::new(Expr::Num(2.0)) }) }
            ),
            other => panic!("{other:?}"),
        }
        match &p.stmts[5] {
            Stmt::Expr { e, .. } => assert_eq!(*e, Expr::Index { base: Box::new(Expr::Ident("hold".into())), args: vec![Expr::Str("on".into())] }),
            other => panic!("{other:?}"),
        }
        let f = parse("function [s, p] = sp(a, b)\ns = a + b;\np = a * b;\nend", &[]).unwrap();
        assert_eq!(f.functions.len(), 1);
        assert_eq!(f.functions[0].outputs, vec!["s", "p"]);
        let m = parse("A = [1 2; 3 4]; c = {1, 'a'; [1 2], {}};", &[]).unwrap();
        assert_eq!(m.stmts.len(), 2);
    }
}
