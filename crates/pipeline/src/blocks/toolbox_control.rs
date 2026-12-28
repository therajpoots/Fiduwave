//! Control System Toolbox blocks on transfer functions: definition and analysis, frequency
//! responses (Bode, Nyquist, Nichols), time responses (step, impulse, lsim), root locus,
//! margins, discretisation and interconnections.

use super::charts::Chart;
use super::{matrix_output, multi_output, new_signal, number_list, scalars_output, simple};
use crate::{BlockDef, Category, Matrix, MatrixKind, ParamDef, RunInput, Scalar, StepOutput, Value};
use fiduwave_dsp::control::{self, TransferFunction};
use fiduwave_signal_model::{Channel, DataKind, Params, ParamsExt, SignalType, Unit};
use std::collections::BTreeMap;

fn fmt_vec(v: &[f64]) -> String {
    v.iter().map(|x| fiduwave_help::fmt_num(*x)).collect::<Vec<_>>().join(", ")
}

fn fmt_roots(v: &[fiduwave_dsp::Complex64]) -> String {
    v.iter().map(|c| if c.im.abs() < 1e-9 { format!("{:.5}", c.re) } else { format!("{:.5}{:+.5}j", c.re, c.im) }).collect::<Vec<_>>().join(", ")
}

/// The system: from the parameters, or from a filter design on the input (discrete, Ts = 1/fs).
fn system_of(input: &RunInput, p: &Params) -> Result<TransferFunction, String> {
    let num = number_list(p, "numerator");
    let den = number_list(p, "denominator");
    if !num.is_empty() && !den.is_empty() {
        // for c2d the sampling time is the target period, so the typed system is continuous
        let ts = if p.str_or("method", "bode") == "c2d" { 0.0 } else { p.f64_or("ts", 0.0) };
        return TransferFunction::new(num, den, if ts > 0.0 { Some(ts) } else { None }).map_err(|e| e.to_string());
    }
    match input.value {
        Value::Filter(f) => {
            let (b, a) = match &f.sos {
                Some(s) if f.b.is_empty() => fiduwave_dsp::filtana::sos2tf(s),
                _ => (f.b.clone(), if f.a.is_empty() { vec![1.0] } else { f.a.clone() }),
            };
            // filter coefficients are in z^-1; pad to the same length so that they read as descending powers of z
            let n = b.len().max(a.len());
            let pad = |v: &[f64]| {
                let mut out = v.to_vec();
                out.resize(n, 0.0);
                out
            };
            TransferFunction::new(pad(&b), pad(&a), Some(1.0 / f.fs)).map_err(|e| e.to_string())
        }
        _ => Err("type the numerator and denominator (descending powers) or connect a filter design".into()),
    }
}

fn describe(tf: &TransferFunction) -> (BTreeMap<String, f64>, String) {
    let mut m = BTreeMap::new();
    let poles = tf.poles();
    let zeros = tf.zeros();
    m.insert("order".into(), (tf.den.len() - 1) as f64);
    m.insert("dc_gain".into(), tf.dc_gain());
    m.insert("stable".into(), if tf.is_stable() { 1.0 } else { 0.0 });
    let mut lines = vec![format!(
        "{} system: num = [{}], den = [{}]{}",
        if tf.is_discrete() { "discrete-time" } else { "continuous-time" },
        fmt_vec(&tf.num),
        fmt_vec(&tf.den),
        tf.ts.map(|t| format!(", Ts = {t}")).unwrap_or_default()
    )];
    lines.push(format!("poles: {}\nzeros: {}", fmt_roots(&poles), fmt_roots(&zeros)));
    lines.push(format!("DC gain {:.6}, {}", tf.dc_gain(), if tf.is_stable() { "stable" } else { "UNSTABLE" }));
    lines.push("damping (pole, ωn rad/s, ζ, time constant s):".into());
    for (i, (pole, wn, zeta, tau)) in tf.damp().iter().enumerate() {
        lines.push(format!("  {}  ωn = {wn:.4}  ζ = {zeta:.4}  τ = {tau:.4}", fmt_roots(std::slice::from_ref(pole))));
        if i < 10 {
            m.insert(format!("pole_{}_wn", i + 1), *wn);
            m.insert(format!("pole_{}_zeta", i + 1), *zeta);
        }
    }
    let (gm, pm, w_gm, w_pm) = tf.margin();
    m.insert("gain_margin_db".into(), gm);
    m.insert("phase_margin_deg".into(), pm);
    m.insert("gain_crossover_rad_s".into(), w_pm);
    m.insert("phase_crossover_rad_s".into(), w_gm);
    let margin = |v: f64, unit: &str, w: f64| if v.is_finite() { format!("{v:.2}{unit} at {w:.4} rad/s") } else { "unlimited".into() };
    lines.push(format!("gain margin: {}\nphase margin: {}", margin(gm, " dB", w_gm), margin(pm, "°", w_pm)));
    (m, lines.join("\n"))
}

fn run_analyze(input: &RunInput, p: &Params) -> Result<StepOutput, String> {
    let tf = system_of(input, p)?;
    let method = p.str_or("method", "bode");
    let n = p.usize_or("points", 400).max(8);
    match method {
        "bode" | "nyquist" | "nichols" => {
            let omega = tf.default_frequencies(n);
            let (rows, labels, x, x_label) = match method {
                "nyquist" => {
                    let ny = control::nyquist(&tf, &omega);
                    (
                        vec![ny.iter().map(|v| v.0).collect(), ny.iter().map(|v| v.1).collect()],
                        vec!["Re H".to_string(), "Im H".to_string()],
                        omega.clone(),
                        "frequency (rad/s)",
                    )
                }
                "nichols" => {
                    let ni = control::nichols(&tf, &omega);
                    (
                        vec![ni.iter().map(|v| v.0).collect(), ni.iter().map(|v| v.1).collect()],
                        vec!["phase (deg)".to_string(), "magnitude (dB)".to_string()],
                        omega.clone(),
                        "frequency (rad/s)",
                    )
                }
                _ => {
                    let (mag, phase) = tf.bode(&omega);
                    (vec![mag, phase], vec!["magnitude (dB)".to_string(), "phase (deg)".to_string()], omega.clone(), "frequency (rad/s)")
                }
            };
            let mut mtx = Matrix::from_rows(MatrixKind::Table, rows);
            mtx.x = x;
            mtx.x_label = x_label.into();
            mtx.row_labels = labels;
            let (m, text) = describe(&tf);
            let row = |r: usize| mtx.data[r * mtx.cols..(r + 1) * mtx.cols].to_vec();
            let (first, second) = (row(0), row(1));
            let mut out = matrix_output(input, mtx);
            match method {
                "nyquist" => Chart::new("Nyquist diagram", "real part", "imaginary part")
                    .line("", &first, &second)
                    .crosses("critical point", &[-1.0], &[0.0])
                    .equal()
                    .draw(&mut out),
                "nichols" => Chart::new("Nichols chart", "phase (degrees)", "gain (dB)")
                    .line("", &first, &second)
                    .across(0.0, "")
                    .upright(-180.0, "-180")
                    .draw(&mut out),
                _ => {
                    let crossover = m.get("gain_crossover_rad_s").copied().filter(|w| w.is_finite() && *w > 0.0);
                    let marked = |c: Chart| match crossover {
                        Some(w) => c.upright(w, "gain is 1"),
                        None => c,
                    };
                    marked(
                        Chart::new("Bode diagram: gain", "frequency (rad/s)", "gain (dB)")
                            .panel(2, 1, 1)
                            .log_x()
                            .line("", &omega, &first)
                            .across(0.0, ""),
                    )
                    .draw(&mut out);
                    marked(
                        Chart::new("Bode diagram: phase", "frequency (rad/s)", "phase (degrees)")
                            .panel(2, 1, 2)
                            .log_x()
                            .line("", &omega, &second)
                            .across(-180.0, "-180"),
                    )
                    .draw(&mut out);
                }
            }
            for (k, v) in &m {
                out.scalars.insert(k.clone(), Scalar::new(*v, "", help_id(k)));
            }
            Ok(out.with_text(format!("{method} data over {n} frequencies\n{text}")))
        }
        "step" | "impulse" | "lsim" => {
            let t_end = p.f64_or("t_end", 10.0).max(1e-6);
            let (t, y) = match method {
                "impulse" => tf.impulse(t_end, n).map_err(|e| e.to_string())?,
                "lsim" => {
                    let u = input.signal()?;
                    let y = tf.lsim(&u.data, 1.0 / u.fs).map_err(|e| e.to_string())?;
                    ((0..u.len()).map(|i| u.time_of(i)).collect(), y)
                }
                _ => tf.step(t_end, n).map_err(|e| e.to_string())?,
            };
            let fs = if t.len() > 1 { 1.0 / (t[1] - t[0]) } else { 1.0 };
            let (rise, settle, overshoot, peak, peak_time) = control::stepinfo(&t, &y);
            let mut chart = Chart::new(
                &format!(
                    "{} response",
                    if method == "lsim" {
                        "Simulated"
                    } else if method == "step" {
                        "Step"
                    } else {
                        "Impulse"
                    }
                ),
                "time (s)",
                "output",
            )
            .line("", &t, &y);
            if method == "step" && tf.is_stable() {
                chart = chart.across(tf.dc_gain(), "final value");
                if overshoot > 0.5 {
                    chart = chart.upright(peak_time, "peak");
                }
                if settle.is_finite() {
                    chart = chart.upright(settle, "settled");
                }
            }
            let ch = Channel::new(format!("{method} response"), SignalType::Unknown, Unit::Au, fs, y);
            let mut out = new_signal(input, ch);
            chart.draw(&mut out);
            out.facts.fs = fs;
            if method == "step" {
                out.scalars.insert("rise_time_s".into(), Scalar::new(rise, "s", "control.analyze.out.rise_time_s"));
                out.scalars.insert("settling_time_s".into(), Scalar::new(settle, "s", "control.analyze.out.settling_time_s"));
                out.scalars.insert("overshoot_pct".into(), Scalar::new(overshoot, "%", "control.analyze.out.overshoot_pct"));
                out.scalars.insert("peak".into(), Scalar::new(peak, "", "control.analyze.out.peak"));
                out.scalars.insert("peak_time_s".into(), Scalar::new(peak_time, "s", "control.analyze.out.peak_time_s"));
            }
            let (m, text) = describe(&tf);
            for (k, v) in &m {
                out.scalars.insert(k.clone(), Scalar::new(*v, "", help_id(k)));
            }
            Ok(out.with_text(format!(
                "{method} response{}\n{text}",
                if method == "step" {
                    format!(
                        ": rise time {rise:.4} s, settling time (2%) {settle:.4} s, overshoot {overshoot:.2}%, peak {peak:.4} at {peak_time:.4} s"
                    )
                } else {
                    String::new()
                }
            )))
        }
        "rlocus" => {
            let gains = TransferFunction::default_gains(n);
            let locus = tf.rlocus(&gains);
            let order = tf.den.len() - 1;
            let mut rows: Vec<Vec<f64>> = vec![Vec::new(); 2 * order];
            for (_, poles) in &locus {
                for k in 0..order {
                    rows[2 * k].push(poles.get(k).map(|c| c.re).unwrap_or(f64::NAN));
                    rows[2 * k + 1].push(poles.get(k).map(|c| c.im).unwrap_or(f64::NAN));
                }
            }
            let mut mtx = Matrix::from_rows(MatrixKind::Table, rows);
            mtx.x = gains.clone();
            mtx.x_label = "gain k".into();
            mtx.row_labels = (0..order).flat_map(|k| [format!("pole {} Re", k + 1), format!("pole {} Im", k + 1)]).collect();
            let critical =
                locus.iter().find(|(_, poles)| poles.iter().any(|c| if tf.is_discrete() { c.norm() >= 1.0 } else { c.re >= 0.0 })).map(|(k, _)| *k);
            let (m, text) = describe(&tf);
            // where the poles go while the gain grows, from the crosses on
            let places: Vec<(f64, f64)> = locus.iter().flat_map(|(_, poles)| poles.iter().map(|c| (c.re, c.im))).collect();
            let start: Vec<(f64, f64)> = tf.poles().iter().map(|c| (c.re, c.im)).collect();
            let apart = |v: &[(f64, f64)]| -> (Vec<f64>, Vec<f64>) { v.iter().copied().unzip() };
            let (x, y) = apart(&places);
            let (x0, y0) = apart(&start);
            let mut out = matrix_output(input, mtx);
            let mut chart = Chart::new("Root locus", "real part", "imaginary part")
                .trace("closed-loop poles", &x, &y)
                .crosses("open-loop poles", &x0, &y0)
                .across(0.0, "")
                .equal();
            chart = if tf.is_discrete() {
                let turn: Vec<f64> = (0..=180).map(|k| k as f64 * std::f64::consts::PI / 90.0).collect();
                chart.dashed("unit circle", &turn.iter().map(|a| a.cos()).collect::<Vec<_>>(), &turn.iter().map(|a| a.sin()).collect::<Vec<_>>())
            } else {
                chart.upright(0.0, "stable to the left")
            };
            // the locus runs to infinity; the view keeps what lies near the poles
            let size = 3.0 * start.iter().chain(&[(1.0, 0.0)]).map(|(a, b)| a.hypot(*b)).fold(0.0, f64::max);
            chart.x_range(-size, 0.5 * size).y_range(-size, size).draw(&mut out);
            for (k, v) in &m {
                out.scalars.insert(k.clone(), Scalar::new(*v, "", help_id(k)));
            }
            out.scalars.insert("critical_gain".into(), Scalar::new(critical.unwrap_or(f64::INFINITY), "", "control.analyze.out.critical_gain"));
            Ok(out.with_text(format!(
                "root locus for k = 0…{}; closed loop becomes unstable at k ≈ {}\n{text}",
                gains.last().map(|g| fiduwave_help::fmt_num(*g)).unwrap_or_default(),
                critical.map(|k| fiduwave_help::fmt_num(k)).unwrap_or_else(|| "never (within the range)".into())
            )))
        }
        "c2d" | "d2c" | "minreal" | "series" | "parallel" | "feedback" => {
            let result = match method {
                "c2d" => {
                    // without a sampling time the digital system runs at the rate of the signal
                    let ts = p.f64_or("ts", 0.0);
                    let ts = if ts > 0.0 {
                        ts
                    } else if input.facts.fs > 0.0 {
                        1.0 / input.facts.fs
                    } else {
                        0.01
                    };
                    tf.c2d(ts, p.str_or("discretization", "zoh")).map_err(|e| e.to_string())?
                }
                "d2c" => tf.d2c().map_err(|e| e.to_string())?,
                "minreal" => tf.minreal(p.f64_or("tolerance", 1e-6)),
                other => {
                    let num2 = number_list(p, "numerator_2");
                    let den2 = number_list(p, "denominator_2");
                    let second =
                        TransferFunction::new(if num2.is_empty() { vec![1.0] } else { num2 }, if den2.is_empty() { vec![1.0] } else { den2 }, tf.ts)
                            .map_err(|e| e.to_string())?;
                    match other {
                        "series" => tf.series(&second),
                        "parallel" => tf.parallel(&second),
                        _ => tf.feedback(&second, p.bool_or("positive_feedback", false)),
                    }
                    .map_err(|e| e.to_string())?
                }
            };
            let (m, text) = describe(&result);
            let mut facts = input.facts.clone();
            facts.kind = DataKind::Scalars;
            let mut values: BTreeMap<String, f64> = m.clone();
            for (i, c) in result.num.iter().enumerate() {
                values.insert(format!("num_{i}"), *c);
            }
            for (i, c) in result.den.iter().enumerate() {
                values.insert(format!("den_{i}"), *c);
            }
            let mut out = scalars_output(input, "control.analyze", "", &BTreeMap::new());
            for (k, v) in &values {
                out.scalars.insert(k.clone(), Scalar::new(*v, "", help_id(k)));
            }
            out.value = Value::Scalars(out.scalars.clone());
            // also expose the result as a filter design so that filter blocks can use a discrete system
            if let Some(ts) = result.ts {
                let fd = crate::value::FilterDesign {
                    name: format!("{method} result"),
                    fs: 1.0 / ts,
                    sos: None,
                    b: result.num.clone(),
                    a: result.den.clone(),
                    order: result.den.len() - 1,
                    zero_phase: false,
                    description: "discrete system from the control block (descending powers of z)".into(),
                };
                out.extra = Some(Value::Filter(fd));
            }
            let _ = multi_output;
            Ok(out.with_text(format!("{method} →\n{text}")))
        }
        _ => Err(format!("unknown method '{method}'")),
    }
}

fn help_id(k: &str) -> String {
    if k.starts_with("pole_") {
        if k.ends_with("_wn") { "control.analyze.out.pole_wn".into() } else { "control.analyze.out.pole_zeta".into() }
    } else if k.starts_with("num_") {
        "control.analyze.out.num".into()
    } else if k.starts_with("den_") {
        "control.analyze.out.den".into()
    } else {
        format!("control.analyze.out.{k}")
    }
}

pub fn blocks() -> Vec<BlockDef> {
    vec![simple(
        "control.analyze",
        "Transfer-function analysis (Bode, Nyquist, Nichols, step, impulse, lsim, root locus, margins, c2d/d2c, connections)",
        Category::Control,
        "MATLAB tf, bode, nyquist, nichols, margin, step, impulse, lsim, stepinfo, rlocus, damp, dcgain, pole, zero, isstable, c2d, d2c, minreal, series, parallel, feedback",
        DataKind::Any,
        DataKind::Any,
        vec![
            ParamDef::choice(
                "method",
                "bode",
                &["step", "rlocus"],
                &["bode", "nyquist", "nichols", "step", "impulse", "lsim", "rlocus", "c2d", "d2c", "minreal", "series", "parallel", "feedback"],
            ),
            ParamDef::text("numerator", "4"),
            ParamDef::text("denominator", "1, 1.2, 4"),
            ParamDef::num("ts", 0.0, &[], 0.0, 1e6),
            ParamDef::int("points", 400, &[], 8, 100000).advanced(),
            ParamDef::num("t_end", 10.0, &[], 1e-6, 1e9),
            ParamDef::choice("discretization", "zoh", &["tustin"], &["zoh", "tustin"]),
            ParamDef::num("tolerance", 1e-6, &[], 1e-12, 1.0).advanced(),
            ParamDef::text("numerator_2", "1"),
            ParamDef::text("denominator_2", "1"),
            ParamDef::boolean("positive_feedback", false, &[]).advanced(),
        ],
        vec![
            "order",
            "dc_gain",
            "stable",
            "pole_wn",
            "pole_zeta",
            "gain_margin_db",
            "phase_margin_deg",
            "gain_crossover_rad_s",
            "phase_crossover_rad_s",
            "rise_time_s",
            "settling_time_s",
            "overshoot_pct",
            "peak",
            "peak_time_s",
            "critical_gain",
            "num",
            "den",
        ],
        vec![],
        run_analyze,
    )]
}
