//! Helpers for the hosts of the interpreter (the app's command window, the CLI and the
//! `script.matlab` block): loading a recording as MATLAB variables and naming channels.

use crate::interp::Interp;
use crate::value::{Cell, Matrix, Struct, Value};
use fiduwave_signal_model::{Channel, Recording};

/// A MATLAB-safe variable name from a channel name (`MLII` stays, `ECG lead 2` becomes
/// `ECG_lead_2`, a name starting with a digit gets a `ch_` prefix).
pub fn variable_name(name: &str) -> String {
    let mut s: String = name.chars().map(|c| if c.is_ascii_alphanumeric() || c == '_' { c } else { '_' }).collect();
    while s.contains("__") {
        s = s.replace("__", "_");
    }
    let s = s.trim_matches('_').to_string();
    let s = if s.is_empty() { "channel".to_string() } else { s };
    if s.chars().next().map(|c| c.is_ascii_digit()).unwrap_or(false) { format!("ch_{s}") } else { s }
}

pub fn column(v: &[f64]) -> Value {
    Value::Num(Matrix::col(v.to_vec()))
}

pub fn time_axis(ch: &Channel) -> Vec<f64> {
    (0..ch.len()).map(|i| ch.time_of(i)).collect()
}

/// One channel as a struct: name, fs, unit, type, data (column), t (column).
pub fn channel_struct(ch: &Channel) -> Struct {
    let mut s = Struct::new();
    s.set("name", Value::str(&ch.name));
    s.set("fs", Value::scalar(ch.fs));
    s.set("unit", Value::str(ch.unit.symbol()));
    s.set("type", Value::str(ch.signal_type.as_str()));
    s.set("data", column(&ch.data));
    s.set("t", column(&time_axis(ch)));
    s
}

/// The recording as the struct `rec` (one field per channel, `channels`, `events`, `name`).
pub fn recording_struct(rec: &Recording) -> Struct {
    let mut out = Struct::new();
    out.set("name", Value::str(&rec.id));
    let mut names = Vec::new();
    for ch in &rec.channels {
        let var = variable_name(&ch.name);
        names.push(Value::str(&var));
        out.set(&var, Value::Struct(channel_struct(ch)));
    }
    out.set("channels", Value::Cell(Cell::row(names)));
    if !rec.events.is_empty() {
        let mut ev = Struct::new();
        ev.set("t", column(&rec.events.iter().map(|e| e.time_s).collect::<Vec<_>>()));
        ev.set("label", Value::Cell(Cell::row(rec.events.iter().map(|e| Value::str(&e.label)).collect())));
        out.set("events", Value::Struct(ev));
    }
    out
}

/// Loads a recording into the workspace: `rec`, plus `x`, `t`, `fs`, `unit` and `name` for
/// the chosen channel (the first one by default). Every channel is also a variable of its own.
pub fn load_recording(interp: &mut Interp, rec: &Recording, channel: Option<&str>) {
    interp.set_var("rec", Value::Struct(recording_struct(rec)));
    for ch in &rec.channels {
        interp.set_var(&variable_name(&ch.name), column(&ch.data));
    }
    let chosen = channel.and_then(|name| rec.channels.iter().find(|c| c.name == name)).or_else(|| rec.channels.first());
    if let Some(ch) = chosen {
        interp.set_var("x", column(&ch.data));
        interp.set_var("t", column(&time_axis(ch)));
        interp.set_var("fs", Value::scalar(ch.fs));
        interp.set_var("unit", Value::str(ch.unit.symbol()));
        interp.set_var("name", Value::str(&ch.name));
    }
    interp.extra_help.insert(
        "rec".into(),
        "The loaded recording: one struct per channel (rec.<channel>.data, .t, .fs, .unit), rec.channels (names) and rec.events.".into(),
    );
    interp.extra_help.insert("x".into(), "Samples of the selected channel as a column vector.".into());
    interp.extra_help.insert("t".into(), "Time of every sample of x in seconds.".into());
    interp.extra_help.insert("fs".into(), "Sampling rate of x in Hz.".into());
}

/// The variable names `load_recording` defines, for help and completion.
pub fn recording_variables(rec: &Recording) -> Vec<String> {
    let mut v = vec!["rec".to_string(), "x".into(), "t".into(), "fs".into(), "unit".into(), "name".into()];
    v.extend(rec.channels.iter().map(|c| variable_name(&c.name)));
    v
}
