//! The `script.matlab` block: a MATLAB-language script that runs inside the pipeline with
//! the step input as variables and returns `y` (and figures, scalars and printed text).

use crate::value::{Matrix, MatrixKind, Scalar};
use crate::{BlockDef, Category, ParamDef, RunInput, StepOutput, Value};
use fiduwave_mlang::host::{column as col, time_axis, variable_name};
use fiduwave_mlang::{Interp, Matrix as MlMatrix, Struct as MlStruct, Value as MlValue};
use fiduwave_signal_model::{Channel, DataKind, ParamValue, Params, ParamsExt, SignalFacts, SignalType, Unit};
use std::collections::BTreeMap;

/// Maximum time a script block may run (seconds). Pipelines are re-run often; a runaway
/// `while true` loop must not freeze the app forever.
const MAX_SCRIPT_SECONDS: f64 = 120.0;

pub fn blocks() -> Vec<BlockDef> {
    vec![BlockDef {
        id: "script.matlab",
        name: "MATLAB script",
        category: Category::Script,
        citation: "MATLAB language (MathWorks); Fiduwave mlang interpreter",
        input: DataKind::Any,
        output: DataKind::Any,
        params: vec![
            ParamDef::text("code", "% x is the input signal, fs its sampling rate, t the time axis\ny = x;"),
            ParamDef::choice("on_error", "fail", &[], &["fail", "pass_input"]).advanced(),
        ],
        outputs: vec!["variable"],
        rules: vec![],
        guarantees: |f, _| f.clone(),
        run: run_script,
        python: |p, i, o| {
            let code = p.str_or("code", "");
            let commented: Vec<String> = code.lines().map(|l| format!("#   {l}")).collect();
            format!(
                "# MATLAB script block (translate by hand; the Fiduwave CLI runs it with `fiduwave script`):\n{}\n{o} = {i}",
                commented.join("\n")
            )
        },
        methods: |p, _| {
            let n = p.str_or("code", "").lines().filter(|l| !l.trim().is_empty()).count();
            format!("with a {n}-line MATLAB-language script run by the Fiduwave interpreter")
        },
    }]
}

/// Loads the step input into the interpreter as MATLAB variables.
pub fn load_input(interp: &mut Interp, input: &RunInput) {
    interp.set_var("fs", MlValue::scalar(input.facts.fs));
    interp.set_var("name", MlValue::str(&input.recording.id));
    let mut recording = fiduwave_mlang::host::recording_struct(input.recording);
    if !input.events.is_empty() {
        let mut ev = MlStruct::new();
        ev.set("t", col(&input.events.iter().map(|e| e.time_s).collect::<Vec<_>>()));
        ev.set("label", MlValue::Cell(fiduwave_mlang::Cell::row(input.events.iter().map(|e| MlValue::str(&e.label)).collect())));
        recording.set("events", MlValue::Struct(ev));
    }
    interp.set_var("rec", MlValue::Struct(recording));
    match input.value {
        Value::Signal(c) => {
            interp.set_var("x", col(&c.data));
            interp.set_var("t", col(&time_axis(c)));
            interp.set_var("fs", MlValue::scalar(c.fs));
            interp.set_var("unit", MlValue::str(c.unit.symbol()));
            interp.set_var("name", MlValue::str(&c.name));
        }
        Value::Multi(chs) => {
            let n = chs.iter().map(|c| c.len()).min().unwrap_or(0);
            let mut m = MlMatrix::zeros(n, chs.len());
            for (j, c) in chs.iter().enumerate() {
                for i in 0..n {
                    m.set(i, j, c.data[i]);
                }
            }
            interp.set_var("x", MlValue::Num(m));
            if let Some(c) = chs.first() {
                interp.set_var("t", col(&time_axis(c)[..n]));
                interp.set_var("fs", MlValue::scalar(c.fs));
            }
            interp.set_var("names", MlValue::Cell(fiduwave_mlang::Cell::row(chs.iter().map(|c| MlValue::str(&c.name)).collect())));
        }
        Value::Rr(r) => {
            interp.set_var("rr", col(&r.rr_ms));
            interp.set_var("t", col(&r.t_s));
            interp.set_var("x", col(&r.rr_ms));
        }
        Value::Peaks { idx, fs, t_s } => {
            interp.set_var("peaks", col(&idx.iter().map(|i| *i as f64 + 1.0).collect::<Vec<_>>()));
            interp.set_var("t", col(t_s));
            interp.set_var("fs", MlValue::scalar(*fs));
            if let Some(src) = input.source_signal {
                interp.set_var("x", col(&src.data));
            }
        }
        Value::Spectrum(s) => {
            interp.set_var("f", col(&s.freqs_hz));
            interp.set_var("pxx", col(&s.power));
            interp.set_var("x", col(&s.power));
        }
        Value::Waveform { t_s, y, .. } => {
            interp.set_var("x", col(y));
            interp.set_var("t", col(t_s));
        }
        Value::Scalars(map) => {
            let mut s = MlStruct::default();
            for (k, v) in map {
                s.set(&variable_name(k), MlValue::scalar(v.value));
            }
            interp.set_var("x", MlValue::Struct(s));
        }
        Value::Matrix(m) => {
            let mut mm = MlMatrix::zeros(m.rows, m.cols);
            for i in 0..m.rows {
                for j in 0..m.cols {
                    mm.set(i, j, m.data[i * m.cols + j]);
                }
            }
            interp.set_var("x", MlValue::Num(mm));
            if m.x.len() == m.cols {
                interp.set_var("t", col(&m.x));
            }
            if m.y.len() == m.rows {
                interp.set_var("f", col(&m.y));
            }
        }
        Value::Filter(_) | Value::Quality(_) | Value::Refused { .. } => {}
    }
}

fn run_script(input: &RunInput, p: &Params) -> Result<StepOutput, String> {
    let code = p.str_or("code", "");
    let mut interp = Interp::new();
    interp.set_time_limit(MAX_SCRIPT_SECONDS);
    load_input(&mut interp, input);
    let result = interp.run(code);
    let printed = interp.take_output();
    if let Err(e) = result {
        if p.str_or("on_error", "fail") == "pass_input" {
            let mut out = StepOutput::new(input.value.clone(), input.facts.clone());
            out.text = Some(format!("Script error: {}{}\n{}", e.message, e.line.map(|l| format!(" (line {l})")).unwrap_or_default(), printed));
            return Ok(out);
        }
        return Err(format!("script error{}: {}", e.line.map(|l| format!(" at line {l}")).unwrap_or_default(), e.message));
    }
    let mut out = output_from_variables(&interp, input)?;
    for fig in &interp.plots.figures {
        out.plots.extend(crate::script_figures::axes_from_doc(fig));
    }
    if !printed.trim().is_empty() {
        out.text = Some(printed.trim_end().to_string());
    }
    Ok(out)
}

/// The step output from the variables the script left behind: `y` decides the value, the
/// fields of `out` become named scalars.
fn output_from_variables(interp: &Interp, input: &RunInput) -> Result<StepOutput, String> {
    let fs = interp.get_var("fs").and_then(|v| v.to_f64().ok()).filter(|f| *f > 0.0).unwrap_or(input.facts.fs);
    let mut scalars: BTreeMap<String, Scalar> = BTreeMap::new();
    if let Some(MlValue::Struct(s)) = interp.get_var("out") {
        for (k, v) in &s.fields {
            if let Ok(x) = v.to_f64() {
                scalars.insert(k.clone(), Scalar::new(x, "", "script.matlab.out.variable"));
            }
        }
    }
    let base_channel = input.value.as_signal().cloned().or_else(|| input.source_signal.cloned());
    let mut out = match interp.get_var("y") {
        Some(MlValue::Num(m)) if m.numel() == 1 => {
            scalars.insert("y".into(), Scalar::new(m.re[0], "", "script.matlab.out.variable"));
            let mut facts = input.facts.clone();
            facts.kind = DataKind::Scalars;
            StepOutput::new(Value::Scalars(scalars.clone()), facts)
        }
        Some(MlValue::Num(m)) if m.rows == 1 || m.cols == 1 => {
            let data: Vec<f64> = m.re.clone();
            let ch = match &base_channel {
                Some(c) => {
                    let mut ch = c.clone();
                    ch.data = data;
                    ch.fs = fs;
                    ch.name = format!("{} (script)", c.name);
                    ch
                }
                None => Channel::new("script output", SignalType::Unknown, Unit::Au, fs, data),
            };
            let facts = SignalFacts {
                fs: ch.fs,
                duration_s: ch.duration_s(),
                unit: ch.unit,
                signal_type: ch.signal_type,
                kind: DataKind::Samples,
                ..input.facts.clone()
            };
            StepOutput::signal(ch, facts)
        }
        Some(MlValue::Num(m)) => {
            // a matrix: one channel per column when the rows match the input length, else a matrix value
            let names: Vec<String> = match interp.get_var("names") {
                Some(MlValue::Cell(c)) => c.items.iter().filter_map(|v| v.to_text().ok()).collect(),
                _ => Vec::new(),
            };
            let n_in = base_channel.as_ref().map(|c| c.len()).unwrap_or(0);
            if m.rows == n_in && m.cols <= 64 {
                let template = base_channel.clone().unwrap();
                let chs: Vec<Channel> = (0..m.cols)
                    .map(|j| {
                        let mut ch = template.clone();
                        ch.data = m.column(j);
                        ch.fs = fs;
                        ch.name = names.get(j).cloned().unwrap_or_else(|| format!("y{}", j + 1));
                        ch
                    })
                    .collect();
                super::multi_output(input, chs)
            } else {
                let mut mat = Matrix { kind: MatrixKind::Table, rows: m.rows, cols: m.cols, ..Default::default() };
                mat.data = (0..m.rows).flat_map(|i| (0..m.cols).map(move |j| (i, j))).map(|(i, j)| m.get(i, j)).collect();
                mat.col_labels = names;
                super::matrix_output(input, mat)
            }
        }
        Some(MlValue::Struct(s)) => {
            for (k, v) in &s.fields {
                if let Ok(x) = v.to_f64() {
                    scalars.insert(k.clone(), Scalar::new(x, "", "script.matlab.out.variable"));
                }
            }
            let mut facts = input.facts.clone();
            facts.kind = DataKind::Scalars;
            StepOutput::new(Value::Scalars(scalars.clone()), facts)
        }
        Some(other) => return Err(format!("the script variable y must be a number, vector, matrix or struct, not a {}", other.class_name())),
        None => {
            if scalars.is_empty() {
                StepOutput::new(input.value.clone(), input.facts.clone())
            } else {
                let mut facts = input.facts.clone();
                facts.kind = DataKind::Scalars;
                StepOutput::new(Value::Scalars(scalars.clone()), facts)
            }
        }
    };
    for (k, v) in scalars {
        out.scalars.insert(k, v);
    }
    Ok(out)
}

/// Blocks never panic on a bad parameter value: the text parameter is accepted as is.
pub fn default_code() -> ParamValue {
    ParamValue::Str("y = x;".into())
}
