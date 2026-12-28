//! The interpreter: workspaces, statements, expressions, calls and display.

use crate::ast::{Expr, FuncDef, LValue, Program, Stmt};
use crate::builtins::{self, Builtin};
use crate::error::{Flow, FlowResult, MlError, MlResult};
use crate::index;
use crate::ops;
use crate::plot::PlotState;
use crate::value::{Cell, FuncHandle, Matrix, Struct, Value};
use std::collections::{HashMap, HashSet};
use std::sync::Arc;
use std::sync::atomic::{AtomicBool, Ordering};
use std::time::Instant;

/// One workspace: the base workspace or a function call.
#[derive(Default)]
pub struct Frame {
    pub vars: HashMap<String, Value>,
    pub nargin: usize,
    pub nargout: usize,
    pub globals: HashSet<String>,
    pub name: String,
}

/// A deterministic random number generator (splitmix64) with MATLAB-like helpers.
pub struct Rng {
    state: u64,
}

impl Rng {
    pub fn new(seed: u64) -> Rng {
        Rng { state: seed ^ 0x9E37_79B9_7F4A_7C15 }
    }
    pub fn next_u64(&mut self) -> u64 {
        self.state = self.state.wrapping_add(0x9E37_79B9_7F4A_7C15);
        let mut z = self.state;
        z = (z ^ (z >> 30)).wrapping_mul(0xBF58_476D_1CE4_E5B9);
        z = (z ^ (z >> 27)).wrapping_mul(0x94D0_49BB_1331_11EB);
        z ^ (z >> 31)
    }
    pub fn uniform(&mut self) -> f64 {
        ((self.next_u64() >> 11) as f64 + 0.5) / (1u64 << 53) as f64
    }
    pub fn normal(&mut self) -> f64 {
        let u1 = self.uniform();
        let u2 = self.uniform();
        (-2.0 * u1.ln()).sqrt() * (2.0 * std::f64::consts::PI * u2).cos()
    }
}

pub struct Interp {
    pub frames: Vec<Frame>,
    pub globals: HashMap<String, Value>,
    pub functions: HashMap<String, Arc<FuncDef>>,
    /// Text printed so far (the command window reads and clears it).
    pub out: String,
    pub plots: PlotState,
    pub long_format: bool,
    pub rng: Rng,
    pub tic: Option<Instant>,
    cancel: Option<Arc<AtomicBool>>,
    depth: usize,
    steps: u64,
    /// `end` context while evaluating index arguments: (value, position, number of arguments).
    end_stack: Vec<(Value, usize, usize)>,
    /// Folder of the running script (`run`, relative file names).
    pub script_dir: Option<std::path::PathBuf>,
    /// The last error, for `lasterr`.
    pub last_error: Option<MlError>,
    /// Help texts added by the host (e.g. the recording variables).
    pub extra_help: HashMap<String, String>,
    /// Files opened with `fopen`, by identifier.
    pub open_files: HashMap<i64, crate::builtins::io::OpenFile>,
    /// Wall-clock limit for one `run` (pipeline blocks), checked with the cancel flag.
    deadline: Option<Instant>,
    time_limit: Option<std::time::Duration>,
}

impl Default for Interp {
    fn default() -> Self {
        Self::new()
    }
}

const MAX_DEPTH: usize = 250;

impl Interp {
    pub fn new() -> Interp {
        Interp {
            frames: vec![Frame { name: "base".into(), ..Default::default() }],
            globals: HashMap::new(),
            functions: HashMap::new(),
            out: String::new(),
            plots: PlotState::default(),
            long_format: false,
            rng: Rng::new(42),
            tic: None,
            cancel: None,
            depth: 0,
            steps: 0,
            end_stack: Vec::new(),
            script_dir: None,
            last_error: None,
            extra_help: HashMap::new(),
            open_files: HashMap::new(),
            deadline: None,
            time_limit: None,
        }
    }

    /// Stop any `run` that takes longer than this many seconds (0 = no limit).
    pub fn set_time_limit(&mut self, seconds: f64) {
        self.time_limit = if seconds > 0.0 { Some(std::time::Duration::from_secs_f64(seconds)) } else { None };
    }

    pub fn set_cancel(&mut self, flag: Arc<AtomicBool>) {
        self.cancel = Some(flag);
    }

    pub fn take_output(&mut self) -> String {
        std::mem::take(&mut self.out)
    }

    pub fn print(&mut self, s: &str) {
        self.out.push_str(s);
    }

    // ------------------------------------------------------------------ variables

    fn frame(&self) -> &Frame {
        self.frames.last().expect("at least the base frame")
    }
    fn frame_mut(&mut self) -> &mut Frame {
        self.frames.last_mut().expect("at least the base frame")
    }

    pub fn get_var(&self, name: &str) -> Option<&Value> {
        let f = self.frame();
        if f.globals.contains(name) {
            return self.globals.get(name);
        }
        f.vars.get(name)
    }

    pub fn set_var(&mut self, name: &str, v: Value) {
        if self.frame().globals.contains(name) {
            self.globals.insert(name.to_string(), v);
        } else {
            self.frame_mut().vars.insert(name.to_string(), v);
        }
    }

    pub fn remove_var(&mut self, name: &str) {
        self.frame_mut().vars.remove(name);
    }

    pub fn has_var(&self, name: &str) -> bool {
        self.get_var(name).is_some()
    }

    /// Variables of the current workspace, sorted by name.
    pub fn variables(&self) -> Vec<(String, Value)> {
        let mut v: Vec<(String, Value)> = self.frame().vars.iter().map(|(k, v)| (k.clone(), v.clone())).collect();
        v.sort_by(|a, b| a.0.cmp(&b.0));
        v
    }

    /// Variables of the current workspace without cloning their values (for browsers).
    pub fn variable_refs(&self) -> Vec<(&str, &Value)> {
        let mut v: Vec<(&str, &Value)> = self.frame().vars.iter().map(|(k, v)| (k.as_str(), v)).collect();
        v.sort_by(|a, b| a.0.cmp(b.0));
        v
    }

    pub fn variable_count(&self) -> usize {
        self.frame().vars.len()
    }

    pub fn clear_all(&mut self) {
        self.frame_mut().vars.clear();
    }

    pub fn is_function(&self, name: &str) -> bool {
        self.functions.contains_key(name) || builtins::lookup(name).is_some()
    }

    pub fn help_for(&self, name: &str) -> Option<String> {
        if let Some(h) = self.extra_help.get(name) {
            return Some(h.clone());
        }
        if let Some(f) = self.functions.get(name) {
            return Some(format!("{name} is a user function: [{}] = {name}({})", f.outputs.join(", "), f.params.join(", ")));
        }
        let b = builtins::lookup(name)?;
        let example = builtins::example(name).map(|e| format!("\n\n    Example:\n        {e}")).unwrap_or_default();
        Some(format!("{}\n    {}\n    {}{example}", b.name, b.signature, b.help))
    }

    /// What a word that is being typed may become: after a dot the fields of a struct, else
    /// variables, functions of the user and built-in functions, in this order.
    pub fn completions(&self, word: &str) -> Vec<String> {
        if word.is_empty() {
            return Vec::new();
        }
        if let Some((path, start)) = word.rsplit_once('.') {
            let mut parts = path.split('.');
            let mut at = parts.next().and_then(|name| self.get_var(name));
            for name in parts {
                at = match at {
                    Some(Value::Struct(s)) => s.fields.iter().find(|(k, _)| k == name).map(|(_, v)| v),
                    _ => None,
                };
            }
            let Some(Value::Struct(s)) = at else { return Vec::new() };
            return s.fields.iter().filter(|(k, _)| k.starts_with(start)).map(|(k, _)| format!("{path}.{k}")).collect();
        }
        let sorted = |names: &mut dyn Iterator<Item = String>| {
            let mut v: Vec<String> = names.filter(|n| n.starts_with(word)).collect();
            v.sort();
            v
        };
        let mut found = sorted(&mut self.frame().vars.keys().cloned());
        found.extend(sorted(&mut self.functions.keys().cloned()));
        found.extend(sorted(&mut builtins::all().into_iter().map(|b| b.name.to_string())));
        let mut seen = HashSet::new();
        found.retain(|n| seen.insert(n.clone()));
        found
    }

    /// How a function is called, and what it does in one sentence.
    pub fn hint(&self, name: &str) -> Option<(String, String)> {
        if self.has_var(name) {
            return None;
        }
        if let Some(f) = self.functions.get(name) {
            return Some((format!("[{}] = {name}({})", f.outputs.join(", "), f.params.join(", ")), "a function of this session".into()));
        }
        builtins::lookup(name).map(|b| (b.signature.to_string(), b.help.to_string()))
    }

    // ------------------------------------------------------------------ running

    /// Parse and run a script or a command-window line in the current workspace.
    pub fn run(&mut self, src: &str) -> MlResult<()> {
        let known: Vec<String> = self.frame().vars.keys().cloned().collect();
        let program = crate::parser::parse(src, &known)?;
        self.deadline = self.time_limit.map(|d| Instant::now() + d);
        let r = self.run_program(program);
        self.deadline = None;
        r
    }

    pub fn run_program(&mut self, program: Program) -> MlResult<()> {
        for f in program.functions {
            self.functions.insert(f.name.clone(), Arc::new(f));
        }
        match self.exec_block(&program.stmts) {
            Ok(()) | Err(Flow::Return) => Ok(()),
            Err(Flow::Break) | Err(Flow::Continue) => Ok(()),
            Err(Flow::Error(e)) => {
                self.last_error = Some(e.clone());
                Err(e)
            }
        }
    }

    /// Run a `.m` file in the current workspace (`run`).
    pub fn run_file(&mut self, path: &std::path::Path) -> MlResult<()> {
        let src =
            std::fs::read_to_string(path).map_err(|e| MlError::new("MATLAB:run:fileNotFound", format!("Cannot read {}: {e}", path.display())))?;
        let saved = self.script_dir.clone();
        self.script_dir = path.parent().map(|p| p.to_path_buf());
        let r = self.run(&src);
        self.script_dir = saved;
        r
    }

    fn check_cancel(&mut self) -> MlResult<()> {
        self.steps += 1;
        if self.steps % 256 == 0 {
            if let Some(c) = &self.cancel {
                if c.load(Ordering::Relaxed) {
                    return Err(MlError::new("MATLAB:interrupted", "Operation terminated by user."));
                }
            }
            if let Some(d) = self.deadline {
                if Instant::now() > d {
                    return Err(MlError::new("MATLAB:timeLimit", "The script exceeded its time limit and was stopped."));
                }
            }
        }
        Ok(())
    }

    fn exec_block(&mut self, stmts: &[Stmt]) -> FlowResult<()> {
        for s in stmts {
            self.exec(s)?;
        }
        Ok(())
    }

    fn exec(&mut self, s: &Stmt) -> FlowResult<()> {
        self.check_cancel()?;
        match s {
            Stmt::Expr { e, print, line } => self.exec_expr_statement(e, *print).map_err(|err| Flow::Error(err.at_line(*line))),
            Stmt::Assign { targets, e, print, line } => {
                let r = (|| -> MlResult<()> {
                    let v = self.eval(e)?;
                    self.assign(&targets[0], v, *print)
                })();
                r.map_err(|err| Flow::Error(err.at_line(*line)))
            }
            Stmt::MultiAssign { targets, e, print, line } => {
                let r = (|| -> MlResult<()> {
                    let values = self.eval_multi(e, targets.len())?;
                    if values.len() < targets.iter().filter(|t| !matches!(t, LValue::Ignore)).count().min(targets.len())
                        && values.len() < targets.len()
                    {
                        // some outputs were not produced
                        let needed = targets.len();
                        if values.len() < needed {
                            // allow fewer when the trailing targets are ignored
                            let last_needed = targets.iter().rposition(|t| !matches!(t, LValue::Ignore)).map(|p| p + 1).unwrap_or(0);
                            if values.len() < last_needed {
                                return Err(MlError::new(
                                    "MATLAB:TooManyOutputs",
                                    format!("Too many output arguments: {} requested, {} available.", needed, values.len()),
                                ));
                            }
                        }
                    }
                    for (t, v) in targets.iter().zip(values.into_iter()) {
                        if matches!(t, LValue::Ignore) {
                            continue;
                        }
                        self.assign(t, v, *print)?;
                    }
                    Ok(())
                })();
                r.map_err(|err| Flow::Error(err.at_line(*line)))
            }
            Stmt::If { clauses, otherwise, line } => {
                for (cond, body) in clauses {
                    let c = self.eval(cond).map_err(|e| Flow::Error(e.at_line(*line)))?;
                    if c.is_true() {
                        return self.exec_block(body);
                    }
                }
                if let Some(b) = otherwise {
                    return self.exec_block(b);
                }
                Ok(())
            }
            Stmt::For { var, iter, body, line } => {
                let it = self.eval(iter).map_err(|e| Flow::Error(e.at_line(*line)))?;
                let columns: Vec<Value> = match &it {
                    Value::Num(m) => {
                        if m.rows <= 1 {
                            (0..m.cols)
                                .map(|j| Value::Num(index::index_matrix(m, &[Value::scalar(j as f64 + 1.0)]).unwrap_or_else(|_| Matrix::empty())))
                                .collect()
                        } else {
                            (0..m.cols)
                                .map(|j| {
                                    Value::Num(
                                        index::index_matrix(m, &[Value::Colon, Value::scalar(j as f64 + 1.0)]).unwrap_or_else(|_| Matrix::empty()),
                                    )
                                })
                                .collect()
                        }
                    }
                    Value::Cell(c) => (0..c.cols)
                        .map(|j| Value::Cell(Cell { rows: c.rows, cols: 1, items: (0..c.rows).map(|i| c.get(i, j).clone()).collect() }))
                        .collect(),
                    Value::Str(s) => s.chars().map(|c| Value::Str(c.to_string())).collect(),
                    other => vec![other.clone()],
                };
                for v in columns {
                    self.check_cancel()?;
                    self.set_var(var, v);
                    match self.exec_block(body) {
                        Ok(()) => {}
                        Err(Flow::Break) => break,
                        Err(Flow::Continue) => continue,
                        Err(other) => return Err(other),
                    }
                }
                Ok(())
            }
            Stmt::While { cond, body, line } => {
                loop {
                    // also a loop without any statement inside must be stoppable
                    self.check_cancel()?;
                    let c = self.eval(cond).map_err(|e| Flow::Error(e.at_line(*line)))?;
                    if !c.is_true() {
                        break;
                    }
                    match self.exec_block(body) {
                        Ok(()) => {}
                        Err(Flow::Break) => break,
                        Err(Flow::Continue) => continue,
                        Err(other) => return Err(other),
                    }
                }
                Ok(())
            }
            Stmt::Switch { e, cases, otherwise, line } => {
                let v = self.eval(e).map_err(|err| Flow::Error(err.at_line(*line)))?;
                for (c, body) in cases {
                    let cv = self.eval(c).map_err(|err| Flow::Error(err.at_line(*line)))?;
                    if switch_matches(&v, &cv) {
                        return self.exec_block(body);
                    }
                }
                if let Some(b) = otherwise {
                    return self.exec_block(b);
                }
                Ok(())
            }
            Stmt::TryCatch { body, var, handler, .. } => match self.exec_block(body) {
                Ok(()) => Ok(()),
                Err(Flow::Error(e)) => {
                    self.last_error = Some(e.clone());
                    if let Some(name) = var {
                        self.set_var(name, exception_value(&e));
                    }
                    self.exec_block(handler)
                }
                Err(other) => Err(other),
            },
            Stmt::Break => Err(Flow::Break),
            Stmt::Continue => Err(Flow::Continue),
            Stmt::Return => Err(Flow::Return),
            Stmt::Global(names) => {
                for n in names {
                    self.frame_mut().globals.insert(n.clone());
                    if !self.globals.contains_key(n) {
                        self.globals.insert(n.clone(), Value::empty());
                    }
                }
                Ok(())
            }
        }
    }

    fn exec_expr_statement(&mut self, e: &Expr, print: bool) -> MlResult<()> {
        // a bare variable name displays the variable without touching `ans`
        if let Expr::Ident(name) = e {
            if let Some(v) = self.get_var(name).cloned() {
                if print {
                    self.display(name, &v);
                }
                return Ok(());
            }
        }
        let values = self.eval_multi(e, 0)?;
        if let Some(v) = values.into_iter().next() {
            self.set_var("ans", v.clone());
            if print {
                self.display("ans", &v);
            }
        }
        Ok(())
    }

    pub fn display(&mut self, name: &str, v: &Value) {
        let text = crate::format::display(name, v, self.long_format);
        // MATLAB's command window prints a blank line before every `name =` block.
        self.out.push('\n');
        self.out.push_str(&text);
    }

    // ------------------------------------------------------------------ assignment

    fn assign(&mut self, target: &LValue, v: Value, print: bool) -> MlResult<()> {
        let v = match v {
            Value::Colon => Value::str(":"),
            other => other,
        };
        let root = target.root_name().ok_or_else(|| MlError::msg("Invalid assignment target."))?.to_string();
        let current = self.get_var(&root).cloned();
        let new_value = self.assign_into(current, target, v)?;
        self.set_var(&root, new_value.clone());
        if print {
            self.display(&root, &new_value);
        }
        Ok(())
    }

    /// Returns the new value of the root variable after assigning `v` at `target`.
    fn assign_into(&mut self, current: Option<Value>, target: &LValue, v: Value) -> MlResult<Value> {
        match target {
            LValue::Ident(_) => Ok(v),
            LValue::Ignore => Ok(current.unwrap_or_else(Value::empty)),
            LValue::Index { base, args } => {
                let base_val = self.lvalue_get(current.as_ref(), base)?;
                let idx_args = self.eval_index_args(base_val.as_ref(), args)?;
                let updated = match base_val {
                    Some(Value::Func(_)) => return Err(MlError::msg("Cannot index-assign into a function handle.")),
                    other => index::assign_value(other, &idx_args, v)?,
                };
                self.assign_into(current, base, updated)
            }
            LValue::CellIndex { base, args } => {
                let base_val = self.lvalue_get(current.as_ref(), base)?;
                let idx_args = self.eval_index_args(base_val.as_ref(), args)?;
                let cell = match base_val {
                    None => Cell::empty(),
                    Some(Value::Cell(c)) => c,
                    Some(Value::Num(m)) if m.numel() == 0 => Cell::empty(),
                    Some(other) => {
                        return Err(MlError::new(
                            "MATLAB:cellAssign",
                            format!("Brace assignment needs a cell array, but the variable is a {}.", other.class_name()),
                        ));
                    }
                };
                let updated = index::assign_cell_items(&cell, &idx_args, vec![v])?;
                self.assign_into(current, base, Value::Cell(updated))
            }
            LValue::Field { base, name } => {
                let base_val = self.lvalue_get(current.as_ref(), base)?;
                let mut s = match base_val {
                    None => Struct::new(),
                    Some(Value::Struct(s)) => s,
                    Some(Value::Num(m)) if m.numel() == 0 => Struct::new(),
                    Some(other) => {
                        return Err(MlError::new(
                            "MATLAB:fieldAssign",
                            format!("Cannot assign a field to a {}; the variable must be a struct.", other.class_name()),
                        ));
                    }
                };
                s.set(name, v);
                self.assign_into(current, base, Value::Struct(s))
            }
            LValue::DynField { base, name } => {
                let field = self.eval(name)?.to_text()?;
                let t = LValue::Field { base: base.clone(), name: field };
                self.assign_into(current, &t, v)
            }
        }
    }

    /// The current value at an lvalue path (None when it does not exist yet).
    fn lvalue_get(&mut self, current: Option<&Value>, target: &LValue) -> MlResult<Option<Value>> {
        match target {
            LValue::Ident(_) | LValue::Ignore => Ok(current.cloned()),
            LValue::Index { base, args } => {
                let b = self.lvalue_get(current, base)?;
                match b {
                    None => Ok(None),
                    Some(bv) => {
                        let idx_args = self.eval_index_args(Some(&bv), args)?;
                        match index::index_value(&bv, &idx_args) {
                            Ok(v) => Ok(Some(v)),
                            Err(_) => Ok(None),
                        }
                    }
                }
            }
            LValue::CellIndex { base, args } => {
                let b = self.lvalue_get(current, base)?;
                match b {
                    None => Ok(None),
                    Some(bv) => {
                        let idx_args = self.eval_index_args(Some(&bv), args)?;
                        match index::cell_brace(&bv, &idx_args) {
                            Ok(mut vs) if vs.len() == 1 => Ok(vs.pop()),
                            _ => Ok(None),
                        }
                    }
                }
            }
            LValue::Field { base, name } => {
                let b = self.lvalue_get(current, base)?;
                Ok(match b {
                    Some(Value::Struct(s)) => s.get(name).cloned(),
                    _ => None,
                })
            }
            LValue::DynField { base, name } => {
                let field = self.eval(name)?.to_text()?;
                let t = LValue::Field { base: base.clone(), name: field };
                self.lvalue_get(current, &t)
            }
        }
    }

    /// Evaluate index arguments with `end` bound to the indexed value.
    fn eval_index_args(&mut self, base: Option<&Value>, args: &[Expr]) -> MlResult<Vec<Value>> {
        let mut out = Vec::with_capacity(args.len());
        let n = args.len();
        for (k, a) in args.iter().enumerate() {
            if let Expr::Colon = a {
                out.push(Value::Colon);
                continue;
            }
            let base_v = base.cloned().unwrap_or_else(Value::empty);
            self.end_stack.push((base_v, k, n));
            let r = self.eval_multi(a, 1);
            self.end_stack.pop();
            let vals = r?;
            // a cs-list such as c{:} spreads into several arguments
            out.extend(vals);
        }
        Ok(out)
    }

    // ------------------------------------------------------------------ expressions

    pub fn eval(&mut self, e: &Expr) -> MlResult<Value> {
        let mut vals = self.eval_multi(e, 1)?;
        if vals.is_empty() {
            return Err(match e {
                Expr::Index { base, .. } | Expr::CellIndex { base, .. } => match &**base {
                    Expr::Ident(n) => MlError::new("MATLAB:noOutput", format!("'{n}' did not return a value (it is used in an expression)")),
                    _ => MlError::new("MATLAB:noOutput", "The expression did not produce a value."),
                },
                Expr::Ident(n) => MlError::new("MATLAB:noOutput", format!("'{n}' did not return a value")),
                _ => MlError::new("MATLAB:noOutput", "The expression did not produce a value."),
            });
        }
        Ok(vals.swap_remove(0))
    }

    /// Evaluate an expression that may produce several values (calls, `c{:}`).
    pub fn eval_multi(&mut self, e: &Expr, nargout: usize) -> MlResult<Vec<Value>> {
        match e {
            Expr::Num(v) => Ok(vec![Value::scalar(*v)]),
            Expr::Imag(v) => Ok(vec![Value::Num(Matrix::complex_scalar(0.0, *v))]),
            Expr::Str(s) => Ok(vec![Value::Str(s.clone())]),
            Expr::Colon => Ok(vec![Value::Colon]),
            Expr::End => {
                let (base, pos, n) =
                    self.end_stack.last().cloned().ok_or_else(|| MlError::new("MATLAB:end", "'end' is only valid inside an index."))?;
                let (r, c) = base.size();
                let v = if n == 1 {
                    r * c
                } else if pos == 0 {
                    r
                } else if pos == 1 {
                    c
                } else {
                    1
                };
                Ok(vec![Value::scalar(v as f64)])
            }
            Expr::Ident(name) => {
                if let Some(v) = self.get_var(name) {
                    return Ok(vec![v.clone()]);
                }
                if name == "nargin" {
                    return Ok(vec![Value::scalar(self.frame().nargin as f64)]);
                }
                if name == "nargout" {
                    return Ok(vec![Value::scalar(self.frame().nargout as f64)]);
                }
                self.call(name, Vec::new(), nargout)
            }
            Expr::Matrix(rows) => {
                let mut row_values = Vec::with_capacity(rows.len());
                for row in rows {
                    let mut items = Vec::new();
                    for item in row {
                        items.extend(self.eval_multi(item, 1)?);
                    }
                    row_values.push(ops::hcat(&items)?);
                }
                Ok(vec![ops::vcat(&row_values)?])
            }
            Expr::Cell(rows) => {
                let mut built: Vec<Vec<Value>> = Vec::new();
                for row in rows {
                    let mut items = Vec::new();
                    for item in row {
                        let vals = self.eval_multi(item, 1)?;
                        for v in vals {
                            // a cell inside a cell literal is nested, as in MATLAB `{ {1} }`
                            items.push(v);
                        }
                    }
                    built.push(items);
                }
                let cols = built.iter().map(|r| r.len()).max().unwrap_or(0);
                let rows_n = if cols == 0 { 0 } else { built.len() };
                if built.iter().any(|r| r.len() != cols && !r.is_empty()) {
                    return Err(MlError::new("MATLAB:catenate:dimensionMismatch", "Dimensions of arrays being concatenated are not consistent."));
                }
                let mut c = Cell { rows: rows_n, cols, items: vec![Value::empty(); rows_n * cols] };
                for (i, row) in built.into_iter().enumerate() {
                    for (j, v) in row.into_iter().enumerate() {
                        c.items[j * rows_n + i] = v;
                    }
                }
                Ok(vec![Value::Cell(c)])
            }
            Expr::Index { base, args } => self.eval_index(base, args, nargout),
            Expr::CellIndex { base, args } => {
                let b = self.eval(base)?;
                let idx = self.eval_index_args(Some(&b), args)?;
                index::cell_brace(&b, &idx)
            }
            Expr::Field { base, name } => {
                let b = self.eval(base)?;
                match b {
                    Value::Struct(s) => s
                        .get(name)
                        .cloned()
                        .map(|v| vec![v])
                        .ok_or_else(|| MlError::new("MATLAB:nonExistentField", format!("Unrecognized field name \"{name}\"."))),
                    Value::Cell(c) => {
                        // s.field on a cell of structs: comma-separated list
                        let mut out = Vec::new();
                        for item in &c.items {
                            if let Value::Struct(s) = item {
                                if let Some(v) = s.get(name) {
                                    out.push(v.clone());
                                }
                            }
                        }
                        Ok(out)
                    }
                    other => Err(MlError::new(
                        "MATLAB:structRefFromNonStruct",
                        format!("Dot indexing is not supported for variables of this type ({}).", other.class_name()),
                    )),
                }
            }
            Expr::DynField { base, name } => {
                let field = self.eval(name)?.to_text()?;
                let b = self.eval(base)?;
                match b {
                    Value::Struct(s) => s
                        .get(&field)
                        .cloned()
                        .map(|v| vec![v])
                        .ok_or_else(|| MlError::new("MATLAB:nonExistentField", format!("Unrecognized field name \"{field}\"."))),
                    other => Err(MlError::new(
                        "MATLAB:structRefFromNonStruct",
                        format!("Dot indexing is not supported for variables of this type ({}).", other.class_name()),
                    )),
                }
            }
            Expr::Unary { op, e } => {
                let v = self.eval(e)?;
                Ok(vec![ops::unary(op, &v)?])
            }
            Expr::Binary { op, l, r } => {
                if *op == "&&" {
                    let a = self.eval(l)?;
                    if !scalar_truth(&a, "&&")? {
                        return Ok(vec![Value::logical(false)]);
                    }
                    let b = self.eval(r)?;
                    return Ok(vec![Value::logical(scalar_truth(&b, "&&")?)]);
                }
                if *op == "||" {
                    let a = self.eval(l)?;
                    if scalar_truth(&a, "||")? {
                        return Ok(vec![Value::logical(true)]);
                    }
                    let b = self.eval(r)?;
                    return Ok(vec![Value::logical(scalar_truth(&b, "||")?)]);
                }
                let a = self.eval(l)?;
                let b = self.eval(r)?;
                Ok(vec![ops::binary(op, &a, &b)?])
            }
            Expr::Postfix { op, e } => {
                let v = self.eval(e)?;
                let m = match &v {
                    Value::Num(m) => m.clone(),
                    Value::Str(_) => v.to_matrix()?,
                    Value::Cell(c) => {
                        let mut t = Cell { rows: c.cols, cols: c.rows, items: vec![Value::empty(); c.numel()] };
                        for i in 0..c.rows {
                            for j in 0..c.cols {
                                t.items[i * c.cols + j] = c.get(i, j).clone();
                            }
                        }
                        return Ok(vec![Value::Cell(t)]);
                    }
                    other => return Err(MlError::msg(format!("Transpose is not defined for a {}.", other.class_name()))),
                };
                let t = if *op == "'" { m.ctranspose() } else { m.transpose() };
                if let Value::Str(s) = &v {
                    if s.chars().count() <= 1 {
                        return Ok(vec![v.clone()]);
                    }
                }
                Ok(vec![Value::Num(t)])
            }
            Expr::Range { start, step, end } => {
                let a = self.eval(start)?.to_f64()?;
                let s = match step {
                    Some(st) => self.eval(st)?.to_f64()?,
                    None => 1.0,
                };
                let b = self.eval(end)?.to_f64()?;
                Ok(vec![Value::Num(ops::range(a, s, b))])
            }
            Expr::AnonFunc { params, body, text } => {
                // capture every variable the body mentions that exists now (not the parameters)
                let mut names = Vec::new();
                collect_idents(body, &mut names);
                let mut captured = Vec::new();
                for n in names {
                    if params.contains(&n) {
                        continue;
                    }
                    if let Some(v) = self.get_var(&n) {
                        if !captured.iter().any(|(k, _): &(String, Value)| *k == n) {
                            captured.push((n.clone(), v.clone()));
                        }
                    }
                }
                Ok(vec![Value::Func(Arc::new(FuncHandle {
                    name: None,
                    params: params.clone(),
                    body: Some((**body).clone()),
                    captured,
                    text: text.clone(),
                }))])
            }
            Expr::FuncHandle(name) => {
                if !self.is_function(name) && !self.has_var(name) {
                    return Err(MlError::undefined(name));
                }
                Ok(vec![Value::Func(Arc::new(FuncHandle {
                    name: Some(name.clone()),
                    params: Vec::new(),
                    body: None,
                    captured: Vec::new(),
                    text: format!("@{name}"),
                }))])
            }
        }
    }

    /// `base(args)`: an index into a variable, a call of a function, or a call of a handle.
    fn eval_index(&mut self, base: &Expr, args: &[Expr], nargout: usize) -> MlResult<Vec<Value>> {
        if let Expr::Ident(name) = base {
            if let Some(v) = self.get_var(name).cloned() {
                if let Value::Func(f) = &v {
                    let call_args = self.eval_call_args(args)?;
                    return self.call_handle(f, call_args, nargout);
                }
                let idx = self.eval_index_args(Some(&v), args)?;
                return Ok(vec![index::index_value(&v, &idx)?]);
            }
            let call_args = self.eval_call_args(args)?;
            return self.call(name, call_args, nargout);
        }
        let b = self.eval(base)?;
        if let Value::Func(f) = &b {
            let call_args = self.eval_call_args(args)?;
            return self.call_handle(f, call_args, nargout);
        }
        let idx = self.eval_index_args(Some(&b), args)?;
        Ok(vec![index::index_value(&b, &idx)?])
    }

    fn eval_call_args(&mut self, args: &[Expr]) -> MlResult<Vec<Value>> {
        let mut out = Vec::with_capacity(args.len());
        for a in args {
            if let Expr::Colon = a {
                out.push(Value::str(":"));
                continue;
            }
            out.extend(self.eval_multi(a, 1)?);
        }
        Ok(out)
    }

    // ------------------------------------------------------------------ calls

    /// Call a function by name (user function, then built-in).
    pub fn call(&mut self, name: &str, args: Vec<Value>, nargout: usize) -> MlResult<Vec<Value>> {
        if let Some(f) = self.functions.get(name).cloned() {
            return self.call_user(&f, args, nargout);
        }
        if let Some(b) = builtins::lookup(name) {
            return self.call_builtin(b, args, nargout);
        }
        Err(MlError::undefined(name))
    }

    fn call_builtin(&mut self, b: &Builtin, args: Vec<Value>, nargout: usize) -> MlResult<Vec<Value>> {
        // plotting commands return their handle only when it is asked for, as in MATLAB (`plot(x)` as
        // a statement does not set `ans`); questions such as `xlim` or `lines(3)` get an answer
        let question =
            args.is_empty() || matches!(b.name, "get" | "lines" | "ishandle" | "findall") || fiduwave_dsp::colormap::NAMES.contains(&b.name);
        let out = (b.func)(self, args, nargout)?;
        if nargout == 0 && b.category == "graphics" && !question {
            return Ok(Vec::new());
        }
        Ok(out)
    }

    pub fn call_user(&mut self, f: &Arc<FuncDef>, args: Vec<Value>, nargout: usize) -> MlResult<Vec<Value>> {
        if self.depth >= MAX_DEPTH {
            return Err(MlError::new("MATLAB:recursionLimit", "Maximum recursion limit reached."));
        }
        let has_varargin = f.params.last().map(|p| p == "varargin").unwrap_or(false);
        let fixed = if has_varargin { f.params.len() - 1 } else { f.params.len() };
        if args.len() > fixed && !has_varargin {
            return Err(MlError::new(
                "MATLAB:TooManyInputs",
                format!("Too many input arguments for '{}' ({} given, {} expected).", f.name, args.len(), fixed),
            ));
        }
        let mut frame = Frame { name: f.name.clone(), nargin: args.len(), nargout, ..Default::default() };
        let mut it = args.into_iter();
        for p in f.params.iter().take(fixed) {
            if let Some(v) = it.next() {
                if p != "~" {
                    frame.vars.insert(p.clone(), v);
                }
            }
        }
        if has_varargin {
            let rest: Vec<Value> = it.collect();
            frame.vars.insert("varargin".into(), Value::Cell(Cell::row(rest)));
        }
        self.frames.push(frame);
        self.depth += 1;
        let result = self.exec_block(&f.body);
        self.depth -= 1;
        let frame = self.frames.pop().expect("call frame");
        match result {
            Ok(()) | Err(Flow::Return) => {}
            Err(Flow::Error(e)) => return Err(e),
            Err(Flow::Break) | Err(Flow::Continue) => {}
        }
        let mut outputs = Vec::new();
        let wanted = nargout.max(1);
        for (k, o) in f.outputs.iter().enumerate() {
            if outputs.len() >= wanted {
                break;
            }
            if o == "varargout" {
                if let Some(Value::Cell(c)) = frame.vars.get("varargout") {
                    for v in &c.items {
                        if outputs.len() >= wanted {
                            break;
                        }
                        outputs.push(v.clone());
                    }
                }
                break;
            }
            match frame.vars.get(o) {
                Some(v) => outputs.push(v.clone()),
                None => {
                    if k < nargout || (k == 0 && nargout == 0) {
                        if k == 0 && nargout == 0 {
                            // a statement call that produced no first output is fine
                            return Ok(Vec::new());
                        }
                        return Err(MlError::new(
                            "MATLAB:unassignedOutputs",
                            format!("Output argument '{o}' (and possibly others) not assigned a value in the call to '{}'.", f.name),
                        ));
                    }
                    break;
                }
            }
        }
        Ok(outputs)
    }

    pub fn call_handle(&mut self, f: &Arc<FuncHandle>, args: Vec<Value>, nargout: usize) -> MlResult<Vec<Value>> {
        if let Some(name) = &f.name {
            return self.call(name, args, nargout);
        }
        let body = f.body.as_ref().ok_or_else(|| MlError::msg("Invalid function handle."))?;
        if self.depth >= MAX_DEPTH {
            return Err(MlError::new("MATLAB:recursionLimit", "Maximum recursion limit reached."));
        }
        if args.len() > f.params.len() && !f.params.last().map(|p| p == "varargin").unwrap_or(false) {
            return Err(MlError::new("MATLAB:TooManyInputs", format!("Too many input arguments for {} ({} given).", f.text, args.len())));
        }
        let mut frame = Frame { name: "@anonymous".into(), nargin: args.len(), nargout, ..Default::default() };
        for (k, v) in &f.captured {
            frame.vars.insert(k.clone(), v.clone());
        }
        let mut it = args.into_iter();
        for p in &f.params {
            if p == "varargin" {
                frame.vars.insert(p.clone(), Value::Cell(Cell::row(it.by_ref().collect())));
                break;
            }
            if let Some(v) = it.next() {
                if p != "~" {
                    frame.vars.insert(p.clone(), v);
                }
            }
        }
        self.frames.push(frame);
        self.depth += 1;
        let r = self.eval_multi(body, nargout);
        self.depth -= 1;
        self.frames.pop();
        r
    }

    /// Call any callable value (handle or function name as text), used by cellfun/arrayfun/fzero.
    pub fn call_value(&mut self, f: &Value, args: Vec<Value>, nargout: usize) -> MlResult<Vec<Value>> {
        match f {
            Value::Func(h) => self.call_handle(h, args, nargout),
            Value::Str(name) => self.call(name, args, nargout),
            other => Err(MlError::msg(format!("Expected a function handle but received a {}.", other.class_name()))),
        }
    }

    /// Call and take exactly one value.
    pub fn call_value1(&mut self, f: &Value, args: Vec<Value>) -> MlResult<Value> {
        let mut r = self.call_value(f, args, 1)?;
        if r.is_empty() {
            return Err(MlError::msg("The function did not return a value."));
        }
        Ok(r.swap_remove(0))
    }
}

fn scalar_truth(v: &Value, op: &str) -> MlResult<bool> {
    match v {
        Value::Num(m) if m.numel() == 1 => Ok(m.re[0] != 0.0 || m.at_im(0) != 0.0),
        Value::Num(m) if m.numel() == 0 => Err(MlError::new(
            "MATLAB:nonLogicalOperand",
            format!("Operands to the {op} operator must be convertible to logical scalar values (the value is empty)."),
        )),
        Value::Num(m) => Ok(m.re.iter().all(|x| *x != 0.0)),
        Value::Str(s) => Ok(!s.is_empty()),
        other => Err(MlError::new(
            "MATLAB:nonLogicalOperand",
            format!("Operands to the {op} operator must be convertible to logical scalar values, not {}.", other.class_name()),
        )),
    }
}

fn switch_matches(v: &Value, case: &Value) -> bool {
    match (v, case) {
        (_, Value::Cell(c)) => c.items.iter().any(|item| switch_matches(v, item)),
        (Value::Str(a), Value::Str(b)) => a == b,
        (Value::Str(_), _) | (_, Value::Str(_)) => false,
        (Value::Num(a), Value::Num(b)) => a.numel() == 1 && b.numel() == 1 && a.re[0] == b.re[0],
        _ => false,
    }
}

/// The struct MATLAB gives to `catch ME`.
pub fn exception_value(e: &MlError) -> Value {
    let mut s = Struct::new();
    s.set("message", Value::str(e.message.clone()));
    s.set("identifier", Value::str(e.identifier.clone()));
    s.set("stack", Value::Cell(Cell::empty()));
    Value::Struct(s)
}

fn collect_idents(e: &Expr, out: &mut Vec<String>) {
    match e {
        Expr::Ident(n) => out.push(n.clone()),
        Expr::Matrix(rows) | Expr::Cell(rows) => {
            for r in rows {
                for x in r {
                    collect_idents(x, out);
                }
            }
        }
        Expr::Index { base, args } | Expr::CellIndex { base, args } => {
            collect_idents(base, out);
            for a in args {
                collect_idents(a, out);
            }
        }
        Expr::Field { base, .. } => collect_idents(base, out),
        Expr::DynField { base, name } => {
            collect_idents(base, out);
            collect_idents(name, out);
        }
        Expr::Unary { e, .. } | Expr::Postfix { e, .. } => collect_idents(e, out),
        Expr::Binary { l, r, .. } => {
            collect_idents(l, out);
            collect_idents(r, out);
        }
        Expr::Range { start, step, end } => {
            collect_idents(start, out);
            if let Some(s) = step {
                collect_idents(s, out);
            }
            collect_idents(end, out);
        }
        Expr::AnonFunc { body, .. } => collect_idents(body, out),
        Expr::FuncHandle(n) => out.push(n.clone()),
        Expr::Num(_) | Expr::Imag(_) | Expr::Str(_) | Expr::Colon | Expr::End => {}
    }
}
