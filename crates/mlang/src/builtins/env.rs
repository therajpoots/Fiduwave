//! Environment: workspace management, help, errors, evaluation, timing.

use super::{Builtin, arg_str, need, opt_str, ret};
use crate::error::{MlError, MlResult};
use crate::format::sprintf;
use crate::interp::Interp;
use crate::reg;
use crate::value::{Cell, Struct, Value};

/// A text marker the host turns into "clear the command window".
pub const CLEAR_MARKER: &str = "\u{c}";

pub fn now_text() -> String {
    let secs = std::time::SystemTime::now().duration_since(std::time::UNIX_EPOCH).map(|d| d.as_secs()).unwrap_or(0);
    // civil date from days since the epoch (Howard Hinnant's algorithm)
    let days = (secs / 86400) as i64;
    let z = days + 719468;
    let era = if z >= 0 { z } else { z - 146096 } / 146097;
    let doe = z - era * 146097;
    let yoe = (doe - doe / 1460 + doe / 36524 - doe / 146096) / 365;
    let y = yoe + era * 400;
    let doy = doe - (365 * yoe + yoe / 4 - yoe / 100);
    let mp = (5 * doy + 2) / 153;
    let d = doy - (153 * mp + 2) / 5 + 1;
    let m = if mp < 10 { mp + 3 } else { mp - 9 };
    let y = if m <= 2 { y + 1 } else { y };
    let rem = secs % 86400;
    format!(
        "{:02}-{}-{} {:02}:{:02}:{:02}",
        d,
        ["Jan", "Feb", "Mar", "Apr", "May", "Jun", "Jul", "Aug", "Sep", "Oct", "Nov", "Dec"][(m - 1) as usize],
        y,
        rem / 3600,
        (rem % 3600) / 60,
        rem % 60
    )
}

fn error_from_args(args: &[Value]) -> MlError {
    if args.is_empty() {
        return MlError::msg("");
    }
    if let Value::Struct(s) = &args[0] {
        let msg = s.get("message").and_then(|v| v.as_str()).unwrap_or("").to_string();
        let id = s.get("identifier").and_then(|v| v.as_str()).unwrap_or("").to_string();
        return MlError::new(&id, msg);
    }
    let first = args[0].to_text().unwrap_or_default();
    // error('id:part', 'format', args...) when the first text looks like an identifier
    let looks_like_id = first.contains(':') && !first.contains(' ') && args.len() >= 2 && args[1].is_text();
    if looks_like_id {
        let fmt = args[1].to_text().unwrap_or_default();
        let msg = sprintf(&fmt, &args[2..]).unwrap_or(fmt);
        return MlError::new(&first, msg);
    }
    let msg = if args.len() > 1 { sprintf(&first, &args[1..]).unwrap_or(first) } else { crate::format::unescape(&first) };
    MlError::msg(msg)
}

fn whos_text(interp: &Interp) -> String {
    let vars = interp.variables();
    if vars.is_empty() {
        return String::new();
    }
    let mut out = String::from("  Name            Size            Bytes  Class\n\n");
    for (name, v) in &vars {
        let (r, c) = v.size();
        let bytes = match v {
            Value::Num(m) => {
                m.numel()
                    * if m.logical {
                        1
                    } else if m.is_complex() {
                        16
                    } else {
                        8
                    }
            }
            Value::Str(s) => s.chars().count() * 2,
            _ => 0,
        };
        out.push_str(&format!("  {:<14}  {:<14}  {:>7}  {}\n", name, format!("{r}x{c}"), bytes, v.class_name()));
    }
    out.push('\n');
    out
}

/// What `help` prints: a function, a group of functions, or all groups.
fn help_text(interp: &Interp, name: &str) -> String {
    let all = super::all();
    if name.is_empty() {
        let mut groups: Vec<(&str, usize)> = Vec::new();
        for b in &all {
            match groups.iter_mut().find(|(g, _)| *g == b.category) {
                Some((_, n)) => *n += 1,
                None => groups.push((b.category, 1)),
            }
        }
        groups.sort();
        let list: Vec<String> = groups.iter().map(|(g, n)| format!("  {g:<16} {n:>3} functions")).collect();
        return format!(
            "Groups of functions:\n{}\n\nhelp graphics lists a group, help fft explains one function with an example,\nlookfor spectrum searches all of them, and who lists your variables.\nEvery processing block of Fiduwave is a function too.",
            list.join("\n")
        );
    }
    if let Some(h) = interp.help_for(name) {
        return h;
    }
    // "text" is a function and a group; "text functions" is the group
    let group = name.strip_suffix(" functions").unwrap_or(name);
    let members: Vec<String> = all.iter().filter(|b| b.category == group).map(|b| format!("  {:<18} {}", b.name, b.help)).collect();
    if members.is_empty() { format!("No help found for '{name}'. Try: lookfor {name}") } else { members.join("\n") }
}

pub fn register(t: &mut Vec<Builtin>) {
    reg!(t, "clc", "clc", "Clear the command window.", "environment", |interp, _, _| {
        interp.print(CLEAR_MARKER);
        Ok(Vec::new())
    });
    reg!(t, "clear", "clear, clear x y, clear all", "Remove variables from the workspace.", "environment", |interp, args, _| {
        let names: Vec<String> = args.iter().filter_map(|a| a.as_str().map(|s| s.to_string())).collect();
        if names.is_empty() || names.iter().any(|n| n == "all" || n == "variables" || n == "-all") {
            interp.clear_all();
        } else {
            for n in names {
                if n == "functions" || n == "classes" {
                    continue;
                }
                interp.remove_var(&n);
            }
        }
        Ok(Vec::new())
    });
    reg!(t, "clearvars", "clearvars, clearvars x y", "Remove variables from the workspace.", "environment", |interp, args, _| {
        let names: Vec<String> = args.iter().filter_map(|a| a.as_str().map(|s| s.to_string())).collect();
        if names.is_empty() {
            interp.clear_all();
        } else {
            for n in names {
                interp.remove_var(&n);
            }
        }
        Ok(Vec::new())
    });
    reg!(t, "who", "who", "List the variables of the workspace.", "environment", |interp, _, nargout| {
        let names: Vec<String> = interp.variables().into_iter().map(|(n, _)| n).collect();
        if nargout >= 1 {
            return ret(Value::Cell(Cell::col(names.into_iter().map(Value::Str).collect())));
        }
        if names.is_empty() {
            return Ok(Vec::new());
        }
        interp.print(&format!("Your variables are:\n\n{}\n\n", names.join("  ")));
        Ok(Vec::new())
    });
    reg!(t, "whos", "whos", "List the variables with size and class.", "environment", |interp, _, _| {
        let s = whos_text(interp);
        interp.print(&s);
        Ok(Vec::new())
    });
    reg!(
        t,
        "exist",
        "exist('name'), exist('name', 'var'|'builtin'|'file')",
        "1 for a variable, 2 for a file, 5 for a built-in function, 0 otherwise.",
        "environment",
        |interp, args, _| {
            let name = arg_str(&args, 0, "exist")?;
            let kind = opt_str(&args, 1);
            let r = if kind.as_deref() != Some("builtin") && kind.as_deref() != Some("file") && interp.has_var(&name) {
                1.0
            } else if kind.as_deref() != Some("var") && kind.as_deref() != Some("file") && interp.is_function(&name) {
                if interp.functions.contains_key(&name) { 2.0 } else { 5.0 }
            } else if kind.as_deref() != Some("var") && kind.as_deref() != Some("builtin") && std::path::Path::new(&name).exists() {
                2.0
            } else {
                0.0
            };
            ret(Value::scalar(r))
        }
    );
    reg!(t, "isvarname", "isvarname(s)", "True when the text is a valid variable name.", "environment", |_, args, _| {
        let s = arg_str(&args, 0, "isvarname")?;
        let ok = !s.is_empty()
            && s.chars().next().map(|c| c.is_alphabetic()).unwrap_or(false)
            && s.chars().all(|c| c.is_alphanumeric() || c == '_')
            && crate::lexer::tokenize(&s).map(|t| matches!(t.first().map(|x| &x.tok), Some(crate::lexer::Tok::Ident(_)))).unwrap_or(false);
        ret(Value::logical(ok))
    });
    reg!(
        t,
        "help",
        "help, help name, help group",
        "Show what a function does, how to call it and an example. Alone it lists the groups of functions; with the name of a group it lists the functions in it.",
        "environment",
        |interp, args, _| {
            let name = args.iter().filter_map(|a| a.as_str()).collect::<Vec<_>>().join(" ");
            let text = help_text(interp, name.trim());
            interp.print(&format!("{text}\n"));
            Ok(Vec::new())
        }
    );
    reg!(t, "doc", "doc name", "Show the help text of a function.", "environment", |interp, args, _| {
        let name = args.iter().filter_map(|a| a.as_str()).collect::<Vec<_>>().join(" ");
        let text = help_text(interp, name.trim());
        interp.print(&format!("{text}\n"));
        Ok(Vec::new())
    });
    reg!(t, "lookfor", "lookfor word", "Search the function library by keyword.", "environment", |interp, args, _| {
        let word = opt_str(&args, 0).unwrap_or_default().to_lowercase();
        let mut hits: Vec<String> = super::all()
            .iter()
            .filter(|b| b.name.to_lowercase().contains(&word) || b.help.to_lowercase().contains(&word) || b.signature.to_lowercase().contains(&word))
            .map(|b| format!("{:<18} {}", b.name, b.help))
            .collect();
        if hits.is_empty() {
            hits.push("nothing found".into());
        }
        interp.print(&format!("{}\n", hits.join("\n")));
        Ok(Vec::new())
    });
    reg!(t, "error", "error('message'), error('id:name', 'format', args)", "Raise an error.", "environment", |_, args, _| Err(error_from_args(
        &args
    )));
    reg!(t, "warning", "warning('message'), warning('off', 'id')", "Print a warning.", "environment", |interp, args, _| {
        if args.is_empty() {
            return Ok(Vec::new());
        }
        if let Some(s) = args[0].as_str() {
            if matches!(s, "on" | "off" | "query" | "error") {
                return Ok(Vec::new());
            }
        }
        let e = error_from_args(&args);
        interp.print(&format!("Warning: {}\n", e.message));
        Ok(Vec::new())
    });
    reg!(t, "assert", "assert(condition, 'message', ...)", "Raise an error when the condition is false.", "environment", |_, args, _| {
        need(&args, 1, "assert")?;
        if args[0].is_true() {
            return Ok(Vec::new());
        }
        if args.len() > 1 {
            return Err(error_from_args(&args[1..]));
        }
        Err(MlError::new("MATLAB:assertion:failed", "Assertion failed."))
    });
    reg!(t, "rethrow", "rethrow(ME)", "Raise a caught error again.", "environment", |_, args, _| Err(error_from_args(&args)));
    reg!(t, "throw", "throw(ME)", "Raise an exception.", "environment", |_, args, _| Err(error_from_args(&args)));
    reg!(t, "lasterr", "lasterr", "Message of the last error.", "environment", |interp, _, _| ret(Value::Str(
        interp.last_error.as_ref().map(|e| e.message.clone()).unwrap_or_default()
    )));
    reg!(
        t,
        "MException",
        "MException('id:name', 'format', args)",
        "Build an exception value (a struct with message and identifier).",
        "environment",
        |_, args, _| {
            need(&args, 2, "MException")?;
            let id = arg_str(&args, 0, "MException")?;
            let fmt = args[1].to_text()?;
            let msg = sprintf(&fmt, &args[2..])?;
            let mut s = Struct::new();
            s.set("identifier", Value::Str(id));
            s.set("message", Value::Str(msg));
            s.set("stack", Value::Cell(Cell::empty()));
            ret(Value::Struct(s))
        }
    );
    reg!(t, "getReport", "getReport(ME)", "The message of an exception.", "environment", |_, args, _| {
        need(&args, 1, "getReport")?;
        ret(Value::Str(error_from_args(&args).message))
    });
    reg!(t, "eval", "eval('statements')", "Run text as statements in the current workspace.", "environment", |interp, args, nargout| {
        let code = arg_str(&args, 0, "eval")?;
        if nargout >= 1 {
            let r = interp.run(&format!("__eval_result__ = {code};"));
            r?;
            let v = interp.get_var("__eval_result__").cloned().unwrap_or_else(Value::empty);
            interp.remove_var("__eval_result__");
            return ret(v);
        }
        match interp.run(&code) {
            Ok(()) => Ok(Vec::new()),
            Err(e) => {
                if let Some(Value::Str(catch_code)) = args.get(1) {
                    interp.last_error = Some(e);
                    interp.run(catch_code)?;
                    Ok(Vec::new())
                } else {
                    Err(e)
                }
            }
        }
    });
    reg!(t, "evalc", "evalc('statements')", "Run text and return what it printed.", "environment", |interp, args, _| {
        let code = arg_str(&args, 0, "evalc")?;
        let saved = interp.take_output();
        let r = interp.run(&code);
        let captured = interp.take_output();
        interp.print(&saved);
        r?;
        ret(Value::Str(captured))
    });
    reg!(t, "feval", "feval(f, args...)", "Call a function by handle or name.", "environment", |interp, args, nargout| {
        need(&args, 1, "feval")?;
        let f = args[0].clone();
        interp.call_value(&f, args[1..].to_vec(), nargout)
    });
    reg!(t, "func2str", "func2str(f)", "Text of a function handle.", "environment", |_, args, _| {
        need(&args, 1, "func2str")?;
        match &args[0] {
            Value::Func(f) => ret(Value::Str(f.name.clone().unwrap_or_else(|| f.text.clone()))),
            other => Err(MlError::new("MATLAB:func2str:InvalidInput", format!("func2str needs a function handle, not a {}.", other.class_name()))),
        }
    });
    reg!(t, "str2func", "str2func('name'), str2func('@(x) x + 1')", "Function handle from text.", "environment", |interp, args, _| {
        let s = arg_str(&args, 0, "str2func")?;
        if s.trim_start().starts_with('@') {
            interp.run(&format!("__str2func__ = {s};"))?;
            let v = interp.get_var("__str2func__").cloned().unwrap_or_else(Value::empty);
            interp.remove_var("__str2func__");
            return ret(v);
        }
        ret(Value::Func(std::sync::Arc::new(crate::value::FuncHandle {
            name: Some(s.clone()),
            params: Vec::new(),
            body: None,
            captured: Vec::new(),
            text: format!("@{s}"),
        })))
    });
    reg!(t, "is_function_handle", "is_function_handle(f)", "True for function handles.", "environment", |_, args, _| {
        need(&args, 1, "is_function_handle")?;
        ret(Value::logical(matches!(args[0], Value::Func(_))))
    });
    reg!(t, "nargchk", "nargchk(low, high, n)", "Accepted for compatibility.", "environment", |_, _, _| ret(Value::empty()));
    reg!(
        t,
        "narginchk",
        "narginchk(low, high)",
        "Accepted for compatibility (argument counts are checked by the call).",
        "environment",
        |_, _, _| Ok(Vec::new())
    );
    reg!(t, "nargoutchk", "nargoutchk(low, high)", "Accepted for compatibility.", "environment", |_, _, _| Ok(Vec::new()));
    reg!(t, "validatestring", "validatestring(s, {'a', 'b'})", "The option of the list that the text abbreviates.", "environment", |_, args, _| {
        need(&args, 2, "validatestring")?;
        let s = args[0].to_text()?.to_lowercase();
        let opts: Vec<String> = match &args[1] {
            Value::Cell(c) => c.items.iter().map(|v| v.to_text()).collect::<MlResult<Vec<_>>>()?,
            v => vec![v.to_text()?],
        };
        match opts.iter().find(|o| o.to_lowercase().starts_with(&s)) {
            Some(o) => ret(Value::Str(o.clone())),
            None => Err(MlError::new(
                "MATLAB:validatestring:unrecognizedStringChoice",
                format!("'{s}' did not match any of the valid values: {}.", opts.join(", ")),
            )),
        }
    });
    reg!(t, "tic", "tic, t = tic", "Start a stopwatch.", "environment", |interp, _, nargout| {
        interp.tic = Some(std::time::Instant::now());
        if nargout >= 1 {
            return ret(Value::scalar(0.0));
        }
        Ok(Vec::new())
    });
    reg!(t, "toc", "toc, t = toc", "Seconds since tic.", "environment", |interp, _, nargout| {
        let s = interp.tic.map(|t| t.elapsed().as_secs_f64()).unwrap_or(0.0);
        if nargout >= 1 {
            return ret(Value::scalar(s));
        }
        interp.print(&format!("Elapsed time is {s:.6} seconds.\n"));
        Ok(Vec::new())
    });
    reg!(t, "pause", "pause(s)", "Accepted; scripts do not wait.", "environment", |_, _, _| Ok(Vec::new()));
    reg!(t, "drawnow", "drawnow", "Accepted; figures update when the script ends.", "environment", |_, _, _| Ok(Vec::new()));
    reg!(t, "beep", "beep", "Accepted; no sound.", "environment", |_, _, _| Ok(Vec::new()));
    reg!(t, "input", "input('prompt')", "Not available: scripts run without a console prompt.", "environment", |_, _, _| Err(MlError::new(
        "Fiduwave:noInput",
        "input is not available; set the value in the script or the workspace instead."
    )));
    reg!(t, "keyboard", "keyboard", "Accepted; nothing happens.", "environment", |_, _, _| Ok(Vec::new()));
    reg!(t, "format", "format short, format long, format compact", "Numeric display format.", "environment", |interp, args, _| {
        let mode = opt_str(&args, 0).unwrap_or_else(|| "short".into());
        match mode.to_ascii_lowercase().as_str() {
            "long" | "longg" | "longe" => interp.long_format = true,
            "short" | "shortg" | "shorte" => interp.long_format = false,
            _ => {}
        }
        Ok(Vec::new())
    });
    reg!(t, "version", "version", "Fiduwave language version.", "environment", |_, _, _| ret(Value::str(format!(
        "Fiduwave {} (MATLAB-compatible language)",
        env!("CARGO_PKG_VERSION")
    ))));
    reg!(t, "ver", "ver", "Print the version.", "environment", |interp, _, _| {
        interp.print(&format!("Fiduwave {}: MATLAB-compatible language, offline\n", env!("CARGO_PKG_VERSION")));
        Ok(Vec::new())
    });
    reg!(t, "computer", "computer", "Platform name.", "environment", |_, _, _| ret(Value::str(if cfg!(windows) { "PCWIN64" } else { "GLNXA64" })));
    reg!(t, "ispc", "ispc", "True on Windows.", "environment", |_, _, _| ret(Value::logical(cfg!(windows))));
    reg!(t, "isunix", "isunix", "True on Unix-like systems.", "environment", |_, _, _| ret(Value::logical(!cfg!(windows))));
    reg!(t, "ismac", "ismac", "True on macOS.", "environment", |_, _, _| ret(Value::logical(cfg!(target_os = "macos"))));
    reg!(t, "now", "now", "Days since year 0 (serial date number).", "environment", |_, _, _| {
        let secs = std::time::SystemTime::now().duration_since(std::time::UNIX_EPOCH).map(|d| d.as_secs_f64()).unwrap_or(0.0);
        ret(Value::scalar(719529.0 + secs / 86400.0))
    });
    reg!(t, "date", "date", "Today's date as text.", "environment", |_, _, _| ret(Value::Str(now_text()[..11].to_string())));
    reg!(t, "clock", "clock", "[year month day hour minute seconds].", "environment", |_, _, _| {
        let secs = std::time::SystemTime::now().duration_since(std::time::UNIX_EPOCH).map(|d| d.as_secs_f64()).unwrap_or(0.0);
        let t = now_text();
        let year: f64 = t[7..11].parse().unwrap_or(0.0);
        let day: f64 = t[..2].parse().unwrap_or(0.0);
        let month = ["Jan", "Feb", "Mar", "Apr", "May", "Jun", "Jul", "Aug", "Sep", "Oct", "Nov", "Dec"]
            .iter()
            .position(|m| *m == &t[3..6])
            .map(|p| p as f64 + 1.0)
            .unwrap_or(1.0);
        let rem = secs % 86400.0;
        ret(Value::row(vec![year, month, day, (rem / 3600.0).floor(), ((rem % 3600.0) / 60.0).floor(), rem % 60.0]))
    });
    reg!(t, "cputime", "cputime", "Seconds (wall clock).", "environment", |_, _, _| ret(Value::scalar(
        std::time::SystemTime::now().duration_since(std::time::UNIX_EPOCH).map(|d| d.as_secs_f64()).unwrap_or(0.0)
    )));
    reg!(t, "run", "run('script.m')", "Run a script file in the current workspace.", "environment", |interp, args, _| {
        let name = arg_str(&args, 0, "run")?;
        let mut path = std::path::PathBuf::from(&name);
        if path.extension().is_none() {
            path.set_extension("m");
        }
        if path.is_relative() {
            if let Some(dir) = &interp.script_dir {
                let candidate = dir.join(&path);
                if candidate.exists() {
                    path = candidate;
                }
            }
        }
        interp.run_file(&path)?;
        Ok(Vec::new())
    });
    reg!(t, "which", "which name", "Where a function comes from.", "environment", |interp, args, _| {
        let name = opt_str(&args, 0).unwrap_or_default();
        let where_ = if interp.has_var(&name) {
            "variable".to_string()
        } else if interp.functions.contains_key(&name) {
            "user function (defined in this session)".to_string()
        } else if let Some(b) = super::lookup(&name) {
            format!("built-in Fiduwave function ({})", b.category)
        } else {
            "not found".to_string()
        };
        interp.print(&format!("{name}: {where_}\n"));
        Ok(Vec::new())
    });
    reg!(t, "exit", "exit", "Accepted; the session stays open.", "environment", |_, _, _| Ok(Vec::new()));
    reg!(t, "quit", "quit", "Accepted; the session stays open.", "environment", |_, _, _| Ok(Vec::new()));
    reg!(t, "inputname", "inputname(k)", "Not available (returns empty text).", "environment", |_, _, _| ret(Value::str("")));
    reg!(
        t,
        "nargin_of",
        "nargin_of(f)",
        "Number of declared inputs of a function that you wrote, by its handle or its name (-1 for built-in functions).",
        "environment",
        |interp, args, _| {
            need(&args, 1, "nargin_of")?;
            let declared = |interp: &Interp, name: &str| interp.functions.get(name).map(|f| f.params.len() as f64).unwrap_or(-1.0);
            ret(Value::scalar(match &args[0] {
                Value::Func(f) => match &f.name {
                    Some(name) => declared(interp, name),
                    None => f.params.len() as f64,
                },
                _ => declared(interp, &arg_str(&args, 0, "nargin_of")?),
            }))
        }
    );
    reg!(t, "builtin_count", "builtin_count", "Number of built-in functions.", "environment", |_, _, _| ret(Value::scalar(super::count() as f64)));
    reg!(t, "usejava", "usejava('jvm')", "Always false (no Java).", "environment", |_, _, _| ret(Value::logical(false)));
    reg!(t, "isdeployed", "isdeployed", "True (the language runs inside the Fiduwave application).", "environment", |_, _, _| ret(Value::logical(
        true
    )));
}
