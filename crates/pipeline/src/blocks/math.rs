//! Signal generators, point-wise math, expressions, Taylor series, interpolation, curve fitting,
//! segmentation, histograms and descriptive statistics.

use super::charts::Chart;
use super::{
    derived_signal, event_times, matrix_output, measured, multi_output, new_signal, number_list, scalars_output, simple, simple_with_facts,
    too_many_samples,
};
use crate::{BlockDef, Category, Matrix, MatrixKind, ParamDef, RunInput, Scalar, StepOutput, Value};
use fiduwave_dsp::expr::{self, Env};
use fiduwave_dsp::fit::Model;
use fiduwave_dsp::interp::{Interpolation, interpolate};
use fiduwave_dsp::stats;
use fiduwave_signal_model::{Channel, DataKind, Params, ParamsExt, SignalType, Unit};
use std::collections::BTreeMap;

const WAVEFORMS: &[&str] = &["sine", "square", "triangle", "sawtooth", "chirp", "impulse", "step", "white_noise", "pink_noise", "dc"];

fn noise_sequence(n: usize, seed: u64, pink: bool) -> Vec<f64> {
    let mut rng = fiduwave_biosignal::Rng::new(seed);
    if !pink {
        return (0..n).map(|_| rng.normal()).collect();
    }
    // Voss–McCartney pink noise with 16 rows
    let mut rows = [0.0f64; 16];
    let mut out = Vec::with_capacity(n);
    for i in 0..n {
        let mut k = 0;
        let mut m = i;
        while m & 1 == 1 && k < 15 {
            k += 1;
            m >>= 1;
        }
        rows[k] = rng.normal();
        out.push(rows.iter().sum::<f64>() / 4.0);
    }
    out
}

fn run_generator(input: &RunInput, p: &Params) -> Result<StepOutput, String> {
    let fs = p.f64_or("fs", 0.0);
    let fs = if fs > 0.0 {
        fs
    } else if input.facts.fs > 0.0 {
        input.facts.fs
    } else {
        250.0
    };
    let duration = p.f64_or("duration_s", 0.0);
    let duration = if duration > 0.0 {
        duration
    } else if input.facts.duration_s > 0.0 {
        input.facts.duration_s
    } else {
        10.0
    };
    let n = (duration * fs).round().max(2.0) as usize;
    let f = p.f64_or("frequency_hz", 1.0);
    let f1 = p.f64_or("end_frequency_hz", 10.0);
    let amp = p.f64_or("amplitude", 1.0);
    let phase = p.f64_or("phase_deg", 0.0).to_radians();
    let offset = p.f64_or("offset", 0.0);
    let duty = p.f64_or("duty", 0.5).clamp(0.0, 1.0);
    let seed = p.usize_or("seed", 1) as u64;
    let kind = p.str_or("waveform", "sine");
    let noise = match kind {
        "white_noise" => noise_sequence(n, seed, false),
        "pink_noise" => noise_sequence(n, seed, true),
        _ => Vec::new(),
    };
    let data: Vec<f64> = (0..n)
        .map(|i| {
            let t = i as f64 / fs;
            let v = match kind {
                "sine" => (2.0 * std::f64::consts::PI * f * t + phase).sin(),
                "square" => {
                    let ph = (f * t + phase / (2.0 * std::f64::consts::PI)).fract();
                    if ph < duty { 1.0 } else { -1.0 }
                }
                "triangle" => {
                    let ph = (f * t + phase / (2.0 * std::f64::consts::PI)).fract();
                    4.0 * (ph - 0.5).abs() - 1.0
                }
                "sawtooth" => 2.0 * (f * t + phase / (2.0 * std::f64::consts::PI)).fract() - 1.0,
                "chirp" => {
                    let k = (f1 - f) / duration;
                    (2.0 * std::f64::consts::PI * (f * t + 0.5 * k * t * t) + phase).sin()
                }
                "impulse" => {
                    if i == (p.f64_or("at_s", 0.0) * fs).round() as usize {
                        1.0
                    } else {
                        0.0
                    }
                }
                "step" => {
                    if t >= p.f64_or("at_s", 0.0) {
                        1.0
                    } else {
                        0.0
                    }
                }
                "white_noise" | "pink_noise" => noise[i],
                _ => 1.0,
            };
            offset + amp * v
        })
        .collect();
    let ch = Channel::new(format!("generated {kind}"), SignalType::Unknown, Unit::Au, fs, data);
    let mut out = new_signal(input, ch);
    out.scalars.insert("n_samples".into(), Scalar::new(n as f64, "", "gen.waveform.out.n_samples"));
    Ok(out)
}

fn run_expression_generator(input: &RunInput, p: &Params) -> Result<StepOutput, String> {
    let fs = p.f64_or("fs", 0.0);
    let fs = if fs > 0.0 {
        fs
    } else if input.facts.fs > 0.0 {
        input.facts.fs
    } else {
        250.0
    };
    let duration = p.f64_or("duration_s", 0.0);
    let duration = if duration > 0.0 {
        duration
    } else if input.facts.duration_s > 0.0 {
        input.facts.duration_s
    } else {
        10.0
    };
    let n = (duration * fs).round().max(2.0) as usize;
    let text = p.str_or("expression", "sin(2*pi*t)");
    let e = expr::parse(text).map_err(|e| format!("expression: {e}"))?;
    let mut env = Env::new();
    env.insert("fs", fs);
    env.insert("n", n as f64);
    env.insert("duration", duration);
    let t: Vec<f64> = (0..n).map(|i| i as f64 / fs).collect();
    let data = e.eval_many("t", &t, &env).map_err(|e| format!("expression: {e}"))?;
    if data.iter().any(|v| !v.is_finite()) {
        return Err("the expression produced infinite or undefined values (division by zero, log of a negative number?)".into());
    }
    // a short formula is a good name, a long one would fill the screen
    let name = if text.chars().count() <= 20 { format!("f(t) = {text}") } else { "f(t)".into() };
    let ch = Channel::new(name, SignalType::Unknown, Unit::Au, fs, data);
    Ok(new_signal(input, ch).with_text(format!("x(t) = {}\nvariables: t (s), fs = {fs}", e)))
}

fn run_expression_map(input: &RunInput, p: &Params) -> Result<StepOutput, String> {
    let ch = input.signal()?;
    let text = p.str_or("expression", "x");
    let e = expr::parse(text).map_err(|e| format!("expression: {e}"))?;
    let mut env = Env::new();
    env.insert("fs", ch.fs);
    let mean = stats::mean(&ch.data);
    let sd = stats::std(&ch.data, 0);
    env.insert("mean", mean);
    env.insert("sd", sd);
    env.insert("max", stats::max(&ch.data));
    env.insert("min", stats::min(&ch.data));
    let mut data = Vec::with_capacity(ch.len());
    for (i, &x) in ch.data.iter().enumerate() {
        env.insert("x", x);
        env.insert("t", ch.time_of(i));
        env.insert("i", i as f64);
        data.push(e.eval(&env).map_err(|e| format!("expression: {e}"))?);
    }
    let mut out = derived_signal(input, data, "")?;
    if !keeps_unit(&e, ch.fs) {
        if let Value::Signal(c) = &mut out.value {
            c.unit = Unit::Au;
        }
        out.facts.unit = Unit::Au;
    }
    Ok(out.with_text(format!("y = {}\nvariables: x (sample), t (s), i (index), fs, mean, sd, min, max", e)))
}

/// Twice the signal gives twice the result: then the result has the unit of the signal. Squares and
/// logarithms do not, and get arbitrary units.
fn keeps_unit(e: &expr::Expr, fs: f64) -> bool {
    let at = |scale: f64, x: f64, t: f64| {
        let mut env = Env::new();
        env.insert("fs", fs);
        for (name, v) in [("x", x), ("mean", 0.31), ("sd", 0.77), ("max", 2.9), ("min", -1.7)] {
            env.insert(name, scale * v);
        }
        env.insert("t", t);
        env.insert("i", (t * fs).round());
        e.eval(&env).unwrap_or(f64::NAN)
    };
    [(0.37, 0.21), (-1.13, 1.4), (2.05, 3.3)].iter().all(|(x, t)| {
        let (one, two) = (at(1.0, *x, *t), at(2.0, *x, *t));
        (two - 2.0 * one).abs() <= 1e-9 * (1.0 + one.abs())
    })
}

fn run_taylor(input: &RunInput, p: &Params) -> Result<StepOutput, String> {
    let text = p.str_or("expression", "exp(x)");
    let var = p.str_or("variable", "x");
    let center = p.f64_or("center", 0.0);
    let order = p.usize_or("order", 5).clamp(0, 40);
    let x0 = p.f64_or("range_start", -2.0);
    let x1 = p.f64_or("range_end", 2.0);
    let n = p.usize_or("points", 400).clamp(10, 100000);
    let e = expr::parse(text).map_err(|e| format!("expression: {e}"))?;
    let env = Env::new();
    let taylor = expr::taylor(&e, var, center, order, &env).map_err(|e| format!("Taylor series: {e}"))?;
    let xs: Vec<f64> = (0..n).map(|i| x0 + (x1 - x0) * i as f64 / (n as f64 - 1.0)).collect();
    let exact = e.eval_many(var, &xs, &env).map_err(|e| format!("expression: {e}"))?;
    let approx = taylor.eval_many(&xs);
    let err: Vec<f64> = exact.iter().zip(&approx).map(|(a, b)| (a - b).abs()).collect();
    let fs = (n as f64 - 1.0) / (x1 - x0).abs().max(1e-12);
    let mut series_ch = Channel::new(format!("T{order}[{text}] around {center}"), SignalType::Unknown, Unit::Au, fs, approx.clone());
    series_ch.start_s = x0;
    let mut exact_ch = Channel::new(format!("{text}"), SignalType::Unknown, Unit::Au, fs, exact.clone());
    exact_ch.start_s = x0;
    let mut err_ch = Channel::new("absolute error".to_string(), SignalType::Unknown, Unit::Au, fs, err.clone());
    err_ch.start_s = x0;
    let d1 = e.diff(var).simplify();
    let d2 = d1.diff(var).simplify();
    let mut text_out = format!(
        "f({var}) = {e}\nf'({var}) = {d1}\nf''({var}) = {d2}\n\nTaylor polynomial of order {order} about {var} = {center}:\nT({var}) = {}\n\ncoefficients c_k of ({var} - {center})^k:\n",
        taylor.to_text(var)
    );
    for (k, c) in taylor.coefficients.iter().enumerate() {
        text_out.push_str(&format!("  c{k} = {c:.10}   (f^({k})({center}) = {:.10})\n", taylor.derivatives[k]));
    }
    if let Some(r) = taylor.radius_estimate {
        text_out.push_str(&format!("\nratio-test estimate of the radius of convergence: {r:.4}\n"));
    }
    let max_err = err.iter().copied().fold(0.0, f64::max);
    let mut out = multi_output(input, vec![series_ch, exact_ch, err_ch]).with_text(text_out);
    // the polynomial runs away far from the centre: the view stays with the function
    let (lo, hi) = super::charts::range_of(&exact);
    let room = 0.4 * (hi - lo);
    Chart::new(&format!("Taylor polynomial of order {order} around {var} = {}", fiduwave_help::fmt_num(center)), var, "value")
        .line(&format!("f = {text}"), &xs, &exact)
        .dashed(&format!("polynomial of order {order}"), &xs, &approx)
        .upright(center, "centre")
        .x_range(x0, x1)
        .y_range(lo - room, hi + room)
        .draw(&mut out);
    out.scalars.insert("max_error_in_range".into(), Scalar::new(max_err, "", "math.taylor.out.max_error_in_range"));
    out.scalars.insert("radius_estimate".into(), Scalar::new(taylor.radius_estimate.unwrap_or(f64::NAN), "", "math.taylor.out.radius_estimate"));
    for (k, c) in taylor.coefficients.iter().enumerate().take(order + 1) {
        out.scalars.insert(format!("c{k}"), Scalar::new(*c, "", "math.taylor.out.coefficient"));
    }
    Ok(out)
}

fn run_arithmetic(input: &RunInput, p: &Params) -> Result<StepOutput, String> {
    let ch = input.signal()?;
    let op = p.str_or("operation", "add");
    let constant = p.f64_or("constant", 0.0);
    let other = input.second_signal(p).ok();
    let apply = |a: f64, b: f64| -> f64 {
        match op {
            "add" => a + b,
            "subtract" => a - b,
            "multiply" => a * b,
            "divide" => {
                if b != 0.0 {
                    a / b
                } else {
                    f64::NAN
                }
            }
            "max" => a.max(b),
            "min" => a.min(b),
            "power" => a.powf(b),
            _ => a,
        }
    };
    let data: Vec<f64> = match &other {
        Some(o) => {
            if (o.fs - ch.fs).abs() > 1e-9 {
                return Err(format!("both signals must have the same sampling rate ({} vs {} Hz); resample first", ch.fs, o.fs));
            }
            ch.data.iter().zip(&o.data).map(|(a, b)| apply(*a, *b)).collect()
        }
        None => ch.data.iter().map(|a| apply(*a, constant)).collect(),
    };
    derived_signal(input, data, "")
}

fn run_pointwise(input: &RunInput, p: &Params) -> Result<StepOutput, String> {
    let ch = input.signal()?;
    let op = p.str_or("operation", "abs");
    let lo = p.f64_or("clip_low", -1.0);
    let hi = p.f64_or("clip_high", 1.0);
    let data: Vec<f64> = ch
        .data
        .iter()
        .map(|&x| match op {
            "abs" => x.abs(),
            "square" => x * x,
            "sqrt" => x.abs().sqrt(),
            "negate" => -x,
            "log10" => x.abs().max(1e-300).log10(),
            "ln" => x.abs().max(1e-300).ln(),
            "exp" => x.exp(),
            "sign" => x.signum(),
            "clip" => x.clamp(lo, hi),
            "reciprocal" => {
                if x != 0.0 {
                    1.0 / x
                } else {
                    f64::NAN
                }
            }
            "db" => 20.0 * x.abs().max(1e-300).log10(),
            "half_wave" => x.max(0.0),
            _ => x,
        })
        .collect();
    let facts_rectified = matches!(op, "abs" | "square" | "half_wave");
    let mut out = derived_signal(input, data, "")?;
    if facts_rectified {
        out.facts.rectified = true;
    }
    Ok(out)
}

fn run_normalize(input: &RunInput, p: &Params) -> Result<StepOutput, String> {
    let ch = input.signal()?;
    let method = p.str_or("method", "zscore");
    let x = &ch.data;
    let data: Vec<f64> = match method {
        "zscore" => stats::zscore(x),
        "robust" => stats::robust_zscore(x),
        "minmax" => {
            let (lo, hi) = (stats::min(x), stats::max(x));
            x.iter().map(|v| if hi > lo { (v - lo) / (hi - lo) } else { 0.0 }).collect()
        }
        "unit_energy" => {
            let e = x.iter().map(|v| v * v).sum::<f64>().sqrt().max(1e-300);
            x.iter().map(|v| v / e).collect()
        }
        "peak" => {
            let m = x.iter().map(|v| v.abs()).fold(0.0, f64::max).max(1e-300);
            x.iter().map(|v| v / m).collect()
        }
        "remove_mean" => fiduwave_dsp::detrend_constant(x),
        "percent_of_max" => {
            let m = x.iter().map(|v| v.abs()).fold(0.0, f64::max).max(1e-300);
            x.iter().map(|v| 100.0 * v / m).collect()
        }
        _ => x.clone(),
    };
    let mut out = derived_signal(input, data, "")?;
    if let Value::Signal(c) = &mut out.value {
        c.unit = if method == "percent_of_max" { Unit::Percent } else { Unit::Au };
    }
    out.facts.unit = if method == "percent_of_max" { Unit::Percent } else { Unit::Au };
    Ok(out)
}

fn run_interpolate(input: &RunInput, p: &Params) -> Result<StepOutput, String> {
    let ch = input.signal()?;
    let method = Interpolation::parse(p.str_or("method", "cubic_spline")).ok_or("unknown interpolation method")?;
    let fs_out = p.f64_or("target_fs", ch.fs * 2.0);
    if fs_out <= 0.0 {
        return Err("target sampling rate must be positive".into());
    }
    too_many_samples(ch, fs_out)?;
    let x: Vec<f64> = (0..ch.len()).map(|i| i as f64 / ch.fs).collect();
    let n_out = ((ch.len() as f64 - 1.0) / ch.fs * fs_out).floor() as usize + 1;
    let xq: Vec<f64> = (0..n_out).map(|i| i as f64 / fs_out).collect();
    let (xk, yk): (Vec<f64>, Vec<f64>) = if method == Interpolation::Lagrange {
        // Lagrange through every sample is unstable: use the 20 knots around the range
        let step = (ch.len() / 20).max(1);
        (x.iter().step_by(step).copied().collect(), ch.data.iter().step_by(step).copied().collect())
    } else {
        (x, ch.data.clone())
    };
    let y = interpolate(&xk, &yk, &xq, method).map_err(|e| e.to_string())?;
    let mut out = ch.clone();
    out.fs = fs_out;
    out.data = y;
    let mut o = new_signal(input, out);
    o.facts.antialiased_to = None;
    Ok(o)
}

fn run_fill_gaps(input: &RunInput, p: &Params) -> Result<StepOutput, String> {
    let ch = input.signal()?;
    let max_gap_s = p.f64_or("max_gap_s", 1.0);
    let method = Interpolation::parse(p.str_or("method", "linear")).ok_or("unknown interpolation method")?;
    let n = ch.len();
    let good: Vec<usize> = (0..n).filter(|&i| ch.data[i].is_finite()).collect();
    if good.len() < 2 {
        return Err("fewer than two valid samples".into());
    }
    let xk: Vec<f64> = good.iter().map(|&i| i as f64 / ch.fs).collect();
    let yk: Vec<f64> = good.iter().map(|&i| ch.data[i]).collect();
    let xq: Vec<f64> = (0..n).map(|i| i as f64 / ch.fs).collect();
    let filled = interpolate(&xk, &yk, &xq, method).map_err(|e| e.to_string())?;
    let mut data = ch.data.clone();
    let mut gaps = Vec::new();
    let mut i = 0;
    let mut filled_n = 0usize;
    let mut refused_n = 0usize;
    while i < n {
        if !data[i].is_finite() {
            let s = i;
            while i < n && !data[i].is_finite() {
                i += 1;
            }
            let len_s = (i - s) as f64 / ch.fs;
            if len_s <= max_gap_s {
                for k in s..i {
                    data[k] = filled[k];
                }
                filled_n += i - s;
                gaps.push(fiduwave_signal_model::Gap {
                    start_s: s as f64 / ch.fs,
                    end_s: i as f64 / ch.fs,
                    reason: fiduwave_signal_model::GapReason::NonFinite,
                    filled: true,
                });
            } else {
                refused_n += i - s;
                gaps.push(fiduwave_signal_model::Gap {
                    start_s: s as f64 / ch.fs,
                    end_s: i as f64 / ch.fs,
                    reason: fiduwave_signal_model::GapReason::NonFinite,
                    filled: false,
                });
            }
        } else {
            i += 1;
        }
    }
    let mut out = derived_signal(input, data, "")?;
    out.scalars.insert("filled_samples".into(), Scalar::new(filled_n as f64, "", "math.fill_gaps.out.filled_samples"));
    out.scalars.insert("refused_samples".into(), Scalar::new(refused_n as f64, "", "math.fill_gaps.out.refused_samples"));
    out.scalars.insert("gaps".into(), Scalar::new(gaps.len() as f64, "", "math.fill_gaps.out.gaps"));
    out.text = Some(
        gaps.iter()
            .map(|g| format!("{:.2}–{:.2} s {}", g.start_s, g.end_s, if g.filled { "filled" } else { "left empty (too long)" }))
            .collect::<Vec<_>>()
            .join("\n"),
    );
    Ok(out)
}

fn run_curve_fit(input: &RunInput, p: &Params) -> Result<StepOutput, String> {
    let ch = input.signal()?;
    let degree = p.usize_or("degree", 2);
    let model_name = p.str_or("model", "polynomial");
    // a power of the time has no value at zero and before
    let left_out = if model_name.starts_with("power") { (0..ch.len()).take_while(|i| ch.time_of(*i) <= 0.0).count() } else { 0 };
    let mut later = ch.clone();
    later.data.drain(..left_out);
    later.start_s = ch.time_of(left_out);
    let ch = &later;
    let model = if model_name == "custom" {
        Model::Custom { expression: p.str_or("expression", "p0 + p1*t").to_string(), n_params: p.usize_or("n_params", 2).clamp(1, 10) }
    } else {
        Model::parse(model_name, degree).ok_or("unknown model")?
    };
    let t: Vec<f64> = (0..ch.len()).map(|i| ch.time_of(i)).collect();
    let initial = number_list(p, "initial");
    let lower = number_list(p, "lower");
    let upper = number_list(p, "upper");
    let mut options = fiduwave_dsp::fit::FitOptions::new();
    options.initial = if initial.is_empty() { None } else { Some(initial) };
    options.lower = if lower.is_empty() { None } else { Some(lower) };
    options.upper = if upper.is_empty() { None } else { Some(upper) };
    options.robust = fiduwave_dsp::fit::Robust::parse(p.str_or("robust", "off")).ok_or("unknown robust option (off, lar, bisquare)")?;
    options.max_iter = p.usize_or("max_iter", 200);
    options.confidence = p.f64_or("confidence", 0.95);
    let r = fiduwave_dsp::fit::fit_with(&model, &t, &ch.data, &options).map_err(|e| e.to_string())?;
    let mut fitted = ch.clone();
    fitted.data = r.fitted.clone();
    fitted.name = format!("{} fit", ch.name);
    let mut resid = ch.clone();
    resid.data = r.residuals.clone();
    resid.name = format!("{} residual", ch.name);
    let mut chans = vec![fitted, resid];
    if p.bool_or("bounds", false) && r.prediction_bounds.len() == ch.len() {
        let mut lo = ch.clone();
        lo.data = r.prediction_bounds.iter().map(|b| b.0).collect();
        lo.name = format!("{} lower prediction bound", ch.name);
        let mut hi = ch.clone();
        hi.data = r.prediction_bounds.iter().map(|b| b.1).collect();
        hi.name = format!("{} upper prediction bound", ch.name);
        chans.push(lo);
        chans.push(hi);
    }
    let mut text = format!("{}\n", r.formula);
    for (i, (n, v)) in r.param_names.iter().zip(&r.params).enumerate() {
        let ci = r.confidence_intervals.get(i).copied().unwrap_or((f64::NAN, f64::NAN));
        text.push_str(&format!("  {n} = {v:.8}  ({:.0}% bounds {:.6} to {:.6})\n", 100.0 * options.confidence, ci.0, ci.1));
    }
    text.push_str(&format!(
        "goodness of fit: SSE = {:.6}, R² = {:.6}, adjusted R² = {:.6}, RMSE = {:.6}, DFE = {}; {} iterations, converged: {}{}",
        r.sse,
        r.r_squared,
        r.adjusted_r_squared,
        r.rmse,
        r.dfe,
        r.n_iter,
        r.converged,
        if options.robust != fiduwave_dsp::fit::Robust::Off {
            format!(
                "; robust ({}), {} points down-weighted",
                format!("{:?}", options.robust).to_lowercase(),
                r.weights.iter().filter(|w| **w < 0.5).count()
            )
        } else {
            String::new()
        }
    ));
    if left_out > 0 {
        text.push_str(&format!(
            "\n{} at time 0 or before left out, because a power law has no value there",
            fiduwave_help::count(left_out, "sample")
        ));
    }
    let mut out = multi_output(input, chans).with_text(text);
    let mut chart = Chart::new(&r.formula, "time (s)", ch.unit.symbol()).panel(2, 1, 1).data("data", &t, &ch.data).line("fit", &t, &r.fitted);
    if r.prediction_bounds.len() == ch.len() {
        let (low, high): (Vec<f64>, Vec<f64>) = r.prediction_bounds.iter().copied().unzip();
        chart = chart.dashed("prediction limits", &t, &low).dashed("", &t, &high);
    }
    chart.draw(&mut out);
    Chart::new("What the fit leaves over", "time (s)", ch.unit.symbol()).panel(2, 1, 2).data("", &t, &r.residuals).across(0.0, "").draw(&mut out);
    out.scalars.insert("r_squared".into(), Scalar::new(r.r_squared, "", "math.curve_fit.out.r_squared"));
    out.scalars.insert("adjusted_r_squared".into(), Scalar::new(r.adjusted_r_squared, "", "math.curve_fit.out.adjusted_r_squared"));
    out.scalars.insert("rmse".into(), Scalar::new(r.rmse, ch.unit.symbol(), "math.curve_fit.out.rmse"));
    out.scalars.insert("sse".into(), Scalar::new(r.sse, "", "math.curve_fit.out.sse"));
    out.scalars.insert("dfe".into(), Scalar::new(r.dfe, "", "math.curve_fit.out.dfe"));
    for (i, (n, v)) in r.param_names.iter().zip(&r.params).enumerate() {
        out.scalars.insert(n.clone(), Scalar::new(*v, "", "math.curve_fit.out.parameter"));
        if let Some(se) = r.standard_errors.get(i) {
            out.scalars.insert(format!("{n}_se"), Scalar::new(*se, "", "math.curve_fit.out.parameter_se"));
        }
    }
    Ok(out)
}

fn run_segment(input: &RunInput, p: &Params) -> Result<StepOutput, String> {
    let ch = input.signal()?;
    let mode = p.str_or("mode", "fixed");
    let window_s = p.f64_or("window_s", 5.0);
    let step_s = p.f64_or("step_s", 2.5);
    let before_s = p.f64_or("before_s", 0.2);
    let after_s = p.f64_or("after_s", 0.8);
    let label = p.str_or("event_label", "");
    let segs = match mode {
        "sliding" => fiduwave_dsp::windows::sliding(ch.len(), ch.fs, window_s, step_s, false),
        "event_locked" => {
            let times = event_times(input, label);
            if times.is_empty() {
                return Err("no events found; import markers or run a detector first".into());
            }
            fiduwave_dsp::windows::event_locked(ch.len(), ch.fs, &times, before_s, after_s)
        }
        _ => fiduwave_dsp::windows::fixed(ch.len(), ch.fs, window_s, false),
    };
    if segs.is_empty() {
        return Err("no complete segments fit in the signal".into());
    }
    let len = segs.iter().map(|s| s.len()).min().unwrap_or(0);
    let rows: Vec<Vec<f64>> = segs.iter().map(|s| ch.data[s.start..s.start + len].to_vec()).collect();
    let mut m = Matrix::from_rows(MatrixKind::Epochs, rows);
    m.x = (0..len).map(|i| i as f64 / ch.fs - if mode == "event_locked" { before_s } else { 0.0 }).collect();
    m.y = segs.iter().map(|s| s.start as f64 / ch.fs).collect();
    m.x_label = "time in segment (s)".into();
    m.y_label = "segment start (s)".into();
    m.value_label = ch.unit.symbol().into();
    let mut out = matrix_output(input, m);
    out.facts.epoched = true;
    out.scalars.insert("n_segments".into(), Scalar::new(segs.len() as f64, "", "math.segment.out.n_segments"));
    out.scalars.insert("segment_length_s".into(), Scalar::new(len as f64 / ch.fs, "s", "math.segment.out.segment_length_s"));
    Ok(out)
}

fn run_histogram(input: &RunInput, p: &Params) -> Result<StepOutput, String> {
    let (values, unit): (Vec<f64>, Unit) = match input.value {
        Value::Signal(c) => (c.data.clone(), c.unit),
        Value::Rr(r) => (r.rr_ms.clone(), Unit::Millisecond),
        Value::Peaks { idx, fs, .. } => (idx.windows(2).map(|w| (w[1] - w[0]) as f64 / fs * 1000.0).collect(), Unit::Millisecond),
        other => return Err(format!("histogram needs a signal or RR intervals, got {}", other.summary())),
    };
    let values = measured(values);
    if values.is_empty() {
        return Err("no value was measured".into());
    }
    let bins = p.usize_or("bins", 50).clamp(2, 1000);
    let (edges, counts) = stats::histogram(&values, bins, None);
    let centres: Vec<f64> = edges.windows(2).map(|w| 0.5 * (w[0] + w[1])).collect();
    let density = p.bool_or("density", false);
    let total: f64 = counts.iter().sum::<usize>() as f64;
    let width = edges[1] - edges[0];
    let y: Vec<f64> = counts.iter().map(|c| if density { *c as f64 / (total * width) } else { *c as f64 }).collect();
    let mut facts = input.facts.clone();
    facts.kind = DataKind::Scalars;
    let d = stats::describe(&values);
    let mut out = StepOutput::new(Value::Waveform { t_s: centres, y, unit, name: "histogram".into() }, facts);
    for (k, v) in
        [("mean", d.mean), ("std", d.std), ("median", d.median), ("skewness", d.skewness), ("kurtosis", d.kurtosis), ("min", d.min), ("max", d.max)]
    {
        out.scalars.insert(
            k.into(),
            Scalar::new(v, if matches!(k, "skewness" | "kurtosis") { "" } else { unit.symbol() }, format!("math.histogram.out.{k}")),
        );
    }
    Ok(out)
}

fn run_describe(input: &RunInput, _p: &Params) -> Result<StepOutput, String> {
    let (values, unit) = match input.value {
        Value::Signal(c) => (c.data.clone(), c.unit.symbol()),
        Value::Rr(r) => (r.rr_ms.clone(), "ms"),
        Value::Waveform { y, unit, .. } => (y.clone(), unit.symbol()),
        other => return Err(format!("statistics need a signal, RR series or curve, got {}", other.summary())),
    };
    let values = measured(values);
    let d = stats::describe(&values);
    let mut m = BTreeMap::new();
    m.insert("n".into(), d.n as f64);
    m.insert("mean".into(), d.mean);
    m.insert("std".into(), d.std);
    m.insert("min".into(), d.min);
    m.insert("q1".into(), d.q1);
    m.insert("median".into(), d.median);
    m.insert("q3".into(), d.q3);
    m.insert("max".into(), d.max);
    m.insert("skewness".into(), d.skewness);
    m.insert("kurtosis".into(), d.kurtosis);
    m.insert("rms".into(), d.rms);
    m.insert("mad".into(), d.mad);
    m.insert("zero_crossings".into(), stats::zero_crossings(&values) as f64);
    Ok(scalars_output(input, "math.describe", unit, &m).with_unit("", |key| ["n", "skewness", "kurtosis", "zero_crossings"].contains(&key)))
}

fn run_crop(input: &RunInput, p: &Params) -> Result<StepOutput, String> {
    let ch = input.signal()?;
    let start = p.f64_or("start_s", 0.0);
    let end = p.f64_or("end_s", 0.0);
    let end = if end <= 0.0 { ch.start_s + ch.duration_s() } else { end };
    let sliced = ch.slice(start, end);
    if sliced.len() < 2 {
        return Err("the crop window holds fewer than two samples".into());
    }
    Ok(new_signal(input, sliced))
}

fn run_select(input: &RunInput, p: &Params) -> Result<StepOutput, String> {
    let channels = input.value.as_multi().ok_or("this block needs a multi-channel input (components, bands, IMFs)")?;
    let index = p.usize_or("index", 1);
    let name = p.str_or("name", "");
    let ch = if !name.is_empty() {
        channels.iter().find(|c| c.name.eq_ignore_ascii_case(name)).ok_or_else(|| {
            format!("no channel named '{name}'; available: {}", channels.iter().map(|c| c.name.as_str()).collect::<Vec<_>>().join(", "))
        })?
    } else {
        channels.get(index.saturating_sub(1)).ok_or_else(|| format!("index {index} is out of range (1–{})", channels.len()))?
    };
    Ok(new_signal(input, ch.clone()))
}

fn run_combine(input: &RunInput, p: &Params) -> Result<StepOutput, String> {
    let channels = input.value.as_multi().ok_or("this block needs a multi-channel input")?;
    let op = p.str_or("operation", "sum");
    let n = channels.iter().map(|c| c.len()).min().unwrap_or(0);
    let data: Vec<f64> = (0..n)
        .map(|i| {
            let vals: Vec<f64> = channels.iter().map(|c| c.data[i]).collect();
            match op {
                "mean" => stats::mean(&vals),
                "median" => stats::median(&vals),
                "max" => stats::max(&vals),
                "min" => stats::min(&vals),
                "rms" => stats::rms(&vals),
                _ => vals.iter().sum(),
            }
        })
        .collect();
    let mut ch = channels[0].clone();
    ch.data = data;
    ch.name = format!("{op} of {} channels", channels.len());
    Ok(new_signal(input, ch))
}

fn run_channel(input: &RunInput, p: &Params) -> Result<StepOutput, String> {
    let name = p.str_or("other_channel", "");
    let ch = if name.is_empty() { input.recording.channels.first().cloned() } else { input.recording.channel(name).cloned() };
    let ch = ch.ok_or_else(|| format!("channel '{name}' is not in the recording"))?;
    if ch.is_intervals() {
        return Ok(StepOutput::new(crate::exec::value_of(&ch), ch.facts(&input.recording.metadata)));
    }
    Ok(new_signal(input, ch))
}

fn run_all_channels(input: &RunInput, p: &Params) -> Result<StepOutput, String> {
    let t = p.str_or("signal_type", "any");
    let st = if t == "any" { None } else { Some(SignalType::parse(t)) };
    let chans = input.channels_of(st);
    if chans.is_empty() {
        return Err("no channels of that type in the recording".into());
    }
    let fs = chans[0].fs;
    if chans.iter().any(|c| (c.fs - fs).abs() > 1e-9) {
        return Err("the channels have different sampling rates; resample them first".into());
    }
    Ok(multi_output(input, chans))
}

pub fn generators() -> Vec<BlockDef> {
    vec![
        simple_with_facts(
            "gen.waveform",
            "Waveform generator",
            Category::Generator,
            "none",
            DataKind::Any,
            DataKind::Samples,
            vec![
                ParamDef::choice("waveform", "sine", &[], WAVEFORMS),
                ParamDef::num("frequency_hz", 1.0, &[], 0.0, 1e6),
                ParamDef::num("amplitude", 1.0, &[], 0.0, 1e9),
                ParamDef::num("fs", 0.0, &[], 0.0, 1e7),
                ParamDef::num("duration_s", 0.0, &[], 0.0, 1e6),
                ParamDef::num("offset", 0.0, &[], -1e9, 1e9).advanced(),
                ParamDef::num("phase_deg", 0.0, &[], -360.0, 360.0).advanced(),
                ParamDef::num("end_frequency_hz", 10.0, &[], 0.0, 1e6).advanced(),
                ParamDef::num("duty", 0.5, &[], 0.0, 1.0).advanced(),
                ParamDef::num("at_s", 0.0, &[], 0.0, 1e6).advanced(),
                ParamDef::int("seed", 1, &[], 0, 1_000_000).advanced(),
            ],
            vec!["n_samples"],
            vec![],
            |f, p| {
                let mut g = f.clone();
                g.kind = DataKind::Samples;
                if p.f64_or("fs", 0.0) > 0.0 {
                    g.fs = p.f64_or("fs", 0.0);
                }
                g
            },
            run_generator,
        ),
        simple_with_facts(
            "gen.expression",
            "Expression generator",
            Category::Generator,
            "none",
            DataKind::Any,
            DataKind::Samples,
            vec![
                ParamDef::text("expression", "sin(2*pi*5*t) + 0.5*sin(2*pi*12*t)"),
                ParamDef::num("fs", 0.0, &[], 0.0, 1e7),
                ParamDef::num("duration_s", 0.0, &[], 0.0, 1e6),
            ],
            vec![],
            vec![],
            |f, p| {
                let mut g = f.clone();
                g.kind = DataKind::Samples;
                if p.f64_or("fs", 0.0) > 0.0 {
                    g.fs = p.f64_or("fs", 0.0);
                }
                g
            },
            run_expression_generator,
        ),
        simple(
            "source.channel",
            "Pick a channel",
            Category::Generator,
            "none",
            DataKind::Any,
            DataKind::Samples,
            vec![ParamDef::channel_ref("other_channel")],
            vec![],
            vec![],
            run_channel,
        ),
        simple_with_facts(
            "source.all_channels",
            "All channels",
            Category::Generator,
            "none",
            DataKind::Any,
            DataKind::Multi,
            vec![ParamDef::choice(
                "signal_type",
                "any",
                &[],
                &["any", "ecg", "ppg", "eda", "emg", "eeg", "respiration", "accelerometer", "audio", "fnirs", "bold"],
            )],
            vec![],
            vec![],
            |f, _| {
                let mut g = f.clone();
                g.kind = DataKind::Multi;
                g
            },
            run_all_channels,
        ),
    ]
}

pub fn blocks() -> Vec<BlockDef> {
    vec![
        simple(
            "math.expression",
            "Expression (point-wise)",
            Category::Math,
            "none",
            DataKind::Samples,
            DataKind::Samples,
            vec![ParamDef::text("expression", "x^2 + 0.1*sin(2*pi*t)")],
            vec![],
            vec![],
            run_expression_map,
        ),
        simple_with_facts(
            "math.taylor",
            "Taylor series",
            Category::Math,
            "Taylor's theorem (truncated power-series arithmetic)",
            DataKind::Any,
            DataKind::Multi,
            vec![
                ParamDef::text("expression", "exp(x)*cos(x)"),
                ParamDef::text("variable", "x"),
                ParamDef::num("center", 0.0, &[], -1e9, 1e9),
                ParamDef::int("order", 5, &[3, 8], 0, 40),
                ParamDef::num("range_start", -2.0, &[], -1e9, 1e9),
                ParamDef::num("range_end", 2.0, &[], -1e9, 1e9),
                ParamDef::int("points", 400, &[], 10, 100000).advanced(),
            ],
            vec!["max_error_in_range", "radius_estimate", "coefficient"],
            vec![],
            |f, _| {
                let mut g = f.clone();
                g.kind = DataKind::Multi;
                g
            },
            run_taylor,
        ),
        simple(
            "math.arithmetic",
            "Arithmetic (two signals or a constant)",
            Category::Math,
            "none",
            DataKind::Samples,
            DataKind::Samples,
            vec![
                ParamDef::choice("operation", "add", &[], &["add", "subtract", "multiply", "divide", "max", "min", "power"]),
                ParamDef::num("constant", 0.0, &[], -1e12, 1e12),
                ParamDef::step_ref("second_input"),
                ParamDef::channel_ref("other_channel"),
            ],
            vec![],
            vec![],
            run_arithmetic,
        ),
        simple(
            "math.pointwise",
            "Point-wise function",
            Category::Math,
            "none",
            DataKind::Samples,
            DataKind::Samples,
            vec![
                ParamDef::choice(
                    "operation",
                    "abs",
                    &[],
                    &["abs", "square", "sqrt", "negate", "log10", "ln", "exp", "sign", "clip", "reciprocal", "db", "half_wave"],
                ),
                ParamDef::num("clip_low", -1.0, &[], -1e12, 1e12).advanced(),
                ParamDef::num("clip_high", 1.0, &[], -1e12, 1e12).advanced(),
            ],
            vec![],
            vec![],
            run_pointwise,
        ),
        simple(
            "math.normalize",
            "Normalise",
            Category::Math,
            "none",
            DataKind::Samples,
            DataKind::Samples,
            vec![ParamDef::choice(
                "method",
                "zscore",
                &["robust", "minmax"],
                &["zscore", "robust", "minmax", "unit_energy", "peak", "remove_mean", "percent_of_max"],
            )],
            vec![],
            vec![],
            run_normalize,
        ),
        simple_with_facts(
            "math.interpolate",
            "Interpolate / change rate",
            Category::Math,
            "de Boor, A Practical Guide to Splines; Akima 1970; Fritsch & Carlson 1980",
            DataKind::Samples,
            DataKind::Samples,
            vec![
                ParamDef::choice("method", "cubic_spline", &["linear", "monotone_cubic", "akima"], &Interpolation::ALL),
                ParamDef::num("target_fs", 500.0, &[], 0.001, 1e7),
            ],
            vec![],
            vec!["GEN-002"],
            |f, p| {
                let mut g = f.clone();
                g.fs = p.f64_or("target_fs", f.fs);
                g
            },
            run_interpolate,
        ),
        simple(
            "math.fill_gaps",
            "Fill gaps (with limits)",
            Category::Math,
            "none",
            DataKind::Samples,
            DataKind::Samples,
            vec![
                ParamDef::num("max_gap_s", 1.0, &[0.5, 2.0], 0.0, 1e6),
                ParamDef::choice(
                    "method",
                    "linear",
                    &["monotone_cubic"],
                    &["linear", "nearest", "previous", "monotone_cubic", "cubic_spline", "akima"],
                ),
            ],
            vec!["filled_samples", "refused_samples", "gaps"],
            vec![],
            run_fill_gaps,
        ),
        simple_with_facts(
            "math.curve_fit",
            "Curve fit",
            Category::Math,
            "Levenberg–Marquardt (Marquardt 1963)",
            DataKind::Samples,
            DataKind::Multi,
            vec![
                ParamDef::choice(
                    "model",
                    "polynomial",
                    &[],
                    &[
                        "polynomial",
                        "exponential",
                        "exp1",
                        "exp2",
                        "gaussian",
                        "gauss1",
                        "gauss2",
                        "gauss3",
                        "gauss4",
                        "sine",
                        "sin1",
                        "sin2",
                        "sin3",
                        "sin4",
                        "power",
                        "power1",
                        "power2",
                        "rat11",
                        "rat21",
                        "rat22",
                        "rat33",
                        "weibull",
                        "fourier1",
                        "fourier2",
                        "fourier3",
                        "fourier4",
                        "logistic",
                        "custom",
                    ],
                ),
                ParamDef::int("degree", 2, &[1, 3], 0, 12),
                ParamDef::text("expression", "p0 + p1*exp(-t/p2)"),
                ParamDef::int("n_params", 3, &[], 1, 10).advanced(),
                ParamDef::text("initial", "").advanced(),
                ParamDef::text("lower", "").advanced(),
                ParamDef::text("upper", "").advanced(),
                ParamDef::choice("robust", "off", &["bisquare"], &["off", "lar", "bisquare"]),
                ParamDef::num("confidence", 0.95, &[], 0.5, 0.9999).advanced(),
                ParamDef::boolean("bounds", false, &[]),
                ParamDef::int("max_iter", 200, &[], 1, 10000).advanced(),
            ],
            vec!["parameter", "parameter_se", "r_squared", "adjusted_r_squared", "rmse", "sse", "dfe"],
            vec![],
            |f, _| {
                let mut g = f.clone();
                g.kind = DataKind::Multi;
                g
            },
            run_curve_fit,
        ),
        simple_with_facts(
            "math.segment",
            "Segment into windows",
            Category::Math,
            "none",
            DataKind::Samples,
            DataKind::Matrix,
            vec![
                ParamDef::choice("mode", "fixed", &["sliding"], &["fixed", "sliding", "event_locked"]),
                ParamDef::num("window_s", 5.0, &[2.0, 10.0], 0.001, 1e6),
                ParamDef::num("step_s", 2.5, &[], 0.001, 1e6),
                ParamDef::num("before_s", 0.2, &[], 0.0, 1e4),
                ParamDef::num("after_s", 0.8, &[], 0.0, 1e4),
                ParamDef::text("event_label", ""),
            ],
            vec!["n_segments", "segment_length_s"],
            vec!["GEN-007"],
            |f, _| {
                let mut g = f.clone();
                g.kind = DataKind::Matrix;
                g.epoched = true;
                g
            },
            run_segment,
        ),
        simple(
            "math.histogram",
            "Histogram",
            Category::Math,
            "none",
            DataKind::Any,
            DataKind::Scalars,
            vec![ParamDef::int("bins", 50, &[25, 100], 2, 1000), ParamDef::boolean("density", false, &[])],
            vec!["mean", "std", "median", "skewness", "kurtosis", "min", "max"],
            vec![],
            run_histogram,
        ),
        simple(
            "math.describe",
            "Descriptive statistics",
            Category::Math,
            "none",
            DataKind::Any,
            DataKind::Scalars,
            vec![],
            vec!["n", "mean", "std", "min", "q1", "median", "q3", "max", "skewness", "kurtosis", "rms", "mad", "zero_crossings"],
            vec![],
            run_describe,
        ),
        simple_with_facts(
            "math.crop",
            "Crop in time",
            Category::Math,
            "none",
            DataKind::Samples,
            DataKind::Samples,
            vec![ParamDef::num("start_s", 0.0, &[], 0.0, 1e7), ParamDef::num("end_s", 0.0, &[], 0.0, 1e7)],
            vec![],
            vec![],
            |f, p| {
                let mut g = f.clone();
                let end = Some(p.f64_or("end_s", 0.0)).filter(|e| *e > 0.0).unwrap_or(f.duration_s).min(f.duration_s);
                g.duration_s = (end - p.f64_or("start_s", 0.0)).max(0.0);
                g
            },
            run_crop,
        ),
        simple_with_facts(
            "multi.select",
            "Select one channel",
            Category::Math,
            "none",
            DataKind::Multi,
            DataKind::Samples,
            vec![ParamDef::int("index", 1, &[], 1, 10000), ParamDef::text("name", "")],
            vec![],
            vec![],
            |f, _| {
                let mut g = f.clone();
                g.kind = DataKind::Samples;
                g
            },
            run_select,
        ),
        simple_with_facts(
            "multi.combine",
            "Combine channels",
            Category::Math,
            "none",
            DataKind::Multi,
            DataKind::Samples,
            vec![ParamDef::choice("operation", "sum", &["mean"], &["sum", "mean", "median", "max", "min", "rms"])],
            vec![],
            vec![],
            |f, _| {
                let mut g = f.clone();
                g.kind = DataKind::Samples;
                g
            },
            run_combine,
        ),
    ]
}
