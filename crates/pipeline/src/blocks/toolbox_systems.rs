//! Parametric modelling, filter design and analysis, extra transforms, advanced time–frequency
//! views, waveform generators, modulation and rate conversion (MATLAB Signal Processing Toolbox).

use super::{derived_signal, matrix_output, multi_output, new_signal, number_list, scalars_output, simple};
use crate::value::FilterDesign;
use crate::{BlockDef, Category, Matrix, MatrixKind, ParamDef, RunInput, Scalar, StepOutput, Value};
use fiduwave_dsp::{Complex64, filtana, firdesign, sysid, tfa, waveforms};
use fiduwave_signal_model::{Channel, DataKind, Params, ParamsExt, SignalType, Unit};
use std::collections::BTreeMap;

fn fmt_vec(v: &[f64]) -> String {
    v.iter().map(|x| format!("{x:.6}")).collect::<Vec<_>>().join(", ")
}

fn fmt_roots(v: &[Complex64]) -> String {
    v.iter().map(|c| if c.im.abs() < 1e-9 { format!("{:.5}", c.re) } else { format!("{:.5}{:+.5}j", c.re, c.im) }).collect::<Vec<_>>().join(", ")
}

fn filter_of(input: &RunInput) -> Result<FilterDesign, String> {
    match input.value {
        Value::Filter(f) => Ok(f.clone()),
        other => Err(format!(
            "this block needs a filter design (connect a filter block's extra output or the transfer-function block), got {}",
            other.summary()
        )),
    }
}

fn ba_of(fd: &FilterDesign) -> (Vec<f64>, Vec<f64>) {
    match &fd.sos {
        Some(s) if fd.b.is_empty() => filtana::sos2tf(s),
        _ => (fd.b.clone(), if fd.a.is_empty() { vec![1.0] } else { fd.a.clone() }),
    }
}

fn filter_output(input: &RunInput, fd: FilterDesign, text: String) -> StepOutput {
    let mut facts = input.facts.clone();
    facts.kind = DataKind::Filter;
    let mut out = StepOutput::new(Value::Filter(fd.clone()), facts);
    out.scalars.insert("order".into(), Scalar::new(fd.order as f64, "", "out.order"));
    out.scalars.insert("stable".into(), Scalar::new(if fd.is_stable() { 1.0 } else { 0.0 }, "", "out.stable"));
    out.with_text(text)
}

// ---------------------------------------------------------------------------------------------
// AR modelling and lattice conversions

fn run_ar_model(input: &RunInput, p: &Params) -> Result<StepOutput, String> {
    let ch = input.signal()?;
    let order = p.usize_or("order", 8).max(1);
    let method = sysid::ArMethod::parse(p.str_or("method", "burg")).ok_or("unknown AR method")?;
    let (a, sigma2) = sysid::ar_fit(&ch.data, order, method).map_err(|e| e.to_string())?;
    let n_freqs = p.usize_or("n_freqs", 512).max(16);
    let spec = fiduwave_dsp::psd::ar_spectrum(&a, sigma2, ch.fs, n_freqs);
    let k = sysid::poly2rc(&a).map_err(|e| e.to_string())?;
    let lar = sysid::rc2lar(&k);
    let is = sysid::rc2is(&k);
    let ac = sysid::poly2ac(&a, sigma2).map_err(|e| e.to_string())?;
    let poles = fiduwave_dsp::transforms::polynomial_roots(&a);
    let fd = FilterDesign {
        name: format!("AR({order}) {}", p.str_or("method", "burg")),
        fs: ch.fs,
        sos: None,
        b: vec![sigma2.sqrt()],
        a: a.clone(),
        order,
        zero_phase: false,
        description: format!("all-pole model 1/A(z); a = [{}]", fmt_vec(&a)),
    };
    let mut facts = input.facts.clone();
    facts.kind = DataKind::Spectrum;
    let mut out = StepOutput::new(Value::Spectrum(spec), facts).with_extra(Value::Filter(fd));
    out.scalars.insert("order".into(), Scalar::new(order as f64, "", "sysid.ar_model.out.order"));
    out.scalars.insert("noise_variance".into(), Scalar::new(sigma2, "", "sysid.ar_model.out.noise_variance"));
    out.scalars.insert("stable".into(), Scalar::new(if poles.iter().all(|z| z.norm() < 1.0) { 1.0 } else { 0.0 }, "", "sysid.ar_model.out.stable"));
    for (i, c) in a.iter().enumerate().skip(1).take(20) {
        out.scalars.insert(format!("a{i}"), Scalar::new(*c, "", "sysid.ar_model.out.coefficient"));
    }
    for (i, c) in k.iter().enumerate().take(20) {
        out.scalars.insert(format!("k{}", i + 1), Scalar::new(*c, "", "sysid.ar_model.out.reflection"));
    }
    Ok(out.with_text(format!(
        "AR({order}) by {}:\n  a = [{}]\n  noise variance = {sigma2:.6}\n  reflection coefficients k = [{}]\n  log-area ratios = [{}]\n  inverse sines = [{}]\n  autocorrelation (poly2ac) = [{}]\n  poles: {}",
        p.str_or("method", "burg"), fmt_vec(&a), fmt_vec(&k), fmt_vec(&lar), fmt_vec(&is), fmt_vec(&ac), fmt_roots(&poles)
    )))
}

// ---------------------------------------------------------------------------------------------
// LPC representation conversions

fn run_conversions(input: &RunInput, p: &Params) -> Result<StepOutput, String> {
    let method = p.str_or("method", "poly2rc");
    let values = number_list(p, "values");
    if values.is_empty() {
        return Err("type the coefficients to convert in 'values' (comma-separated)".into());
    }
    if method.starts_with("rc2") && values.iter().any(|k| k.abs() >= 1.0) {
        return Err("reflection coefficients lie between -1 and 1; a value outside belongs to an unstable model".into());
    }
    let (result, label) = match method {
        "poly2rc" => (sysid::poly2rc(&values).map_err(|e| e.to_string())?, "reflection coefficients"),
        "rc2poly" => (sysid::rc2poly(&values), "prediction polynomial"),
        "ac2poly" => {
            let (a, e) = sysid::ac2poly(&values).map_err(|e| e.to_string())?;
            let mut out = a;
            out.push(e);
            (out, "prediction polynomial (last value: prediction error power)")
        }
        "poly2ac" => (sysid::poly2ac(&values, p.f64_or("error_power", 1.0)).map_err(|e| e.to_string())?, "autocorrelation sequence"),
        "ac2rc" => {
            let (k, _) = sysid::ac2rc(&values).map_err(|e| e.to_string())?;
            (k, "reflection coefficients")
        }
        "rc2ac" => (sysid::rc2ac(&values, p.f64_or("error_power", 1.0)).map_err(|e| e.to_string())?, "autocorrelation sequence"),
        "rc2is" => (sysid::rc2is(&values), "inverse sine parameters"),
        "is2rc" => (sysid::is2rc(&values), "reflection coefficients"),
        "rc2lar" => (sysid::rc2lar(&values), "log area ratios"),
        "lar2rc" => (sysid::lar2rc(&values), "reflection coefficients"),
        "schurrc" => {
            let (k, e) = sysid::schurrc(&values).map_err(|e| e.to_string())?;
            let mut out = k;
            out.push(e);
            (out, "reflection coefficients by the Schur algorithm (last value: prediction error power)")
        }
        "rlevinson" => {
            (sysid::poly2ac(&values, p.f64_or("error_power", 1.0)).map_err(|e| e.to_string())?, "autocorrelation sequence (reverse Levinson)")
        }
        "polystab" => (sysid::polystab(&values), "stabilised polynomial"),
        _ => return Err(format!("unknown conversion '{method}'")),
    };
    let mut m: BTreeMap<String, f64> = BTreeMap::new();
    for (i, v) in result.iter().enumerate().take(64) {
        m.insert(format!("c{i}"), *v);
    }
    let o = scalars_output(input, "sysid.convert", "", &m);
    Ok(o.with_text(format!("{method}: {label}\n  [{}]", fmt_vec(&result))))
}

// ---------------------------------------------------------------------------------------------
// System identification from an impulse/frequency response

fn run_identify(input: &RunInput, p: &Params) -> Result<StepOutput, String> {
    let ch = input.signal()?;
    let nb = p.usize_or("numerator_order", 2);
    let na = p.usize_or("denominator_order", 2);
    let method = p.str_or("method", "prony");
    let (b, a, how) = match method {
        "stmcb" => {
            let (b, a) = sysid::stmcb(&ch.data, nb, na, p.usize_or("iterations", 5)).map_err(|e| e.to_string())?;
            (b, a, "Steiglitz–McBride iteration on the impulse response")
        }
        "invfreqz" | "invfreqs" => {
            // treat the input as an impulse response: measure its frequency response, then fit
            let n_freqs = 256;
            let w: Vec<f64> = (0..n_freqs).map(|i| std::f64::consts::PI * (i as f64 + 0.5) / n_freqs as f64).collect();
            let freqs_hz: Vec<f64> = w.iter().map(|v| v / (2.0 * std::f64::consts::PI) * ch.fs).collect();
            let h = fiduwave_dsp::transforms::freqz_ba(&ch.data, &[1.0], &freqs_hz, ch.fs);
            if method == "invfreqs" {
                let ws: Vec<f64> = freqs_hz.iter().map(|f| 2.0 * std::f64::consts::PI * f).collect();
                let (b, a) = sysid::invfreqs(&h, &ws, nb, na).map_err(|e| e.to_string())?;
                (b, a, "least-squares fit of an analog H(s) to the measured frequency response")
            } else {
                let (b, a) = sysid::invfreqz(&h, &w, nb, na, p.usize_or("iterations", 5)).map_err(|e| e.to_string())?;
                (b, a, "Sanathanan–Koerner weighted least squares on the measured frequency response")
            }
        }
        _ => {
            let (b, a) = sysid::prony(&ch.data, nb, na).map_err(|e| e.to_string())?;
            (b, a, "Prony's method on the impulse response")
        }
    };
    let fd = FilterDesign {
        name: format!("{method} model ({nb}/{na})"),
        fs: ch.fs,
        sos: None,
        b: b.clone(),
        a: a.clone(),
        order: na.max(nb),
        zero_phase: false,
        description: how.into(),
    };
    // fitted impulse response for comparison
    let mut impulse = vec![0.0; ch.len()];
    impulse[0] = 1.0;
    let fitted = fiduwave_dsp::transforms::lfilter_ba(&b, &a, &impulse);
    let err: f64 = ch.data.iter().zip(&fitted).map(|(x, y)| (x - y).powi(2)).sum::<f64>() / ch.data.iter().map(|v| v * v).sum::<f64>().max(1e-300);
    let fit_ch = Channel::new(format!("{} ({method} fit)", ch.name), ch.signal_type, ch.unit, ch.fs, fitted);
    let mut out = multi_output(input, vec![ch.clone(), fit_ch]).with_extra(Value::Filter(fd));
    out.scalars.insert("relative_error".into(), Scalar::new(err, "", "sysid.identify.out.relative_error"));
    out.scalars.insert("order".into(), Scalar::new(na.max(nb) as f64, "", "sysid.identify.out.order"));
    Ok(out.with_text(format!("{how}\n  b = [{}]\n  a = [{}]\n  relative squared error of the impulse response: {err:.3e}", fmt_vec(&b), fmt_vec(&a))))
}

// ---------------------------------------------------------------------------------------------
// Additional filter designs

fn run_design(input: &RunInput, p: &Params) -> Result<StepOutput, String> {
    let fs = input.facts.fs.max(1.0);
    let method = p.str_or("method", "yulewalk");
    let freqs = number_list(p, "frequencies_hz");
    let mags = number_list(p, "magnitudes");
    let order = p.usize_or("order", 8).max(1);
    let numtaps = p.usize_or("numtaps", 31).max(3);
    let (b, a, name, description) = match method {
        "yulewalk" => {
            let f: Vec<f64> = freqs.iter().map(|v| (v / (fs / 2.0)).clamp(0.0, 1.0)).collect();
            if f.len() < 2 || f.len() != mags.len() {
                return Err("give matching lists of frequencies (Hz, from 0 to Nyquist) and magnitudes".into());
            }
            let (b, a) = sysid::yulewalk(order, &f, &mags).map_err(|e| e.to_string())?;
            (b, a, format!("Yule–Walker IIR order {order}"), "recursive filter matching the desired magnitude by least squares".to_string())
        }
        "fir2" => {
            let f: Vec<f64> = freqs.iter().map(|v| (v / (fs / 2.0)).clamp(0.0, 1.0)).collect();
            if f.len() < 2 || f.len() != mags.len() {
                return Err("give matching lists of frequencies (Hz) and magnitudes".into());
            }
            let b = sysid::fir2(numtaps, &f, &mags, fiduwave_dsp::fir::Window::Hamming).map_err(|e| e.to_string())?;
            (b, vec![1.0], format!("fir2 arbitrary magnitude, {numtaps} taps"), "frequency-sampling FIR with a Hamming window".into())
        }
        "gaussdesign" => {
            let b = sysid::gaussdesign(p.f64_or("bt", 0.3), p.usize_or("span", 4), p.usize_or("samples_per_symbol", 8)).map_err(|e| e.to_string())?;
            (
                b,
                vec![1.0],
                "Gaussian pulse-shaping FIR".into(),
                format!(
                    "BT = {}, span {} symbols, {} samples/symbol",
                    p.f64_or("bt", 0.3),
                    p.usize_or("span", 4),
                    p.usize_or("samples_per_symbol", 8)
                ),
            )
        }
        "rcosdesign" | "sqrt_rcosdesign" => {
            let b =
                sysid::rcosdesign(p.f64_or("rolloff", 0.25), p.usize_or("span", 4), p.usize_or("samples_per_symbol", 8), method == "sqrt_rcosdesign")
                    .map_err(|e| e.to_string())?;
            (
                b,
                vec![1.0],
                format!("{} raised-cosine FIR", if method == "sqrt_rcosdesign" { "square-root" } else { "normal" }),
                format!("roll-off {}, span {} symbols", p.f64_or("rolloff", 0.25), p.usize_or("span", 4)),
            )
        }
        "intfilt" => {
            let l = p.usize_or("interpolation_factor", 4).max(2);
            let b = sysid::intfilt(l, p.usize_or("bands", 2).max(1), p.f64_or("alpha", 0.5)).map_err(|e| e.to_string())?;
            (b, vec![1.0], format!("interpolation FIR ×{l}"), "band-limited interpolation filter (intfilt)".into())
        }
        "firhalfband" => {
            let b = sysid::firhalfband(numtaps, p.f64_or("beta", 5.0));
            (b, vec![1.0], format!("half-band FIR, {numtaps} taps"), "Kaiser-windowed half-band filter".into())
        }
        "iirpeak" | "iircomb" => {
            let f0 = p.f64_or("centre_hz", 50.0);
            let q = p.f64_or("q", 30.0);
            let (b, a) = sysid::iirpeak(f0, q, fs).map_err(|e| e.to_string())?;
            (b, a, format!("IIR peak {f0} Hz, Q {q}"), "second-order resonator".into())
        }
        "maxflat_fir" | "maxflat" => {
            let wn = (p.f64_or("cutoff_hz", fs / 4.0) / (fs / 2.0)).clamp(1e-3, 0.999);
            let b = firdesign::maxflat_fir(order, wn).map_err(|e| e.to_string())?;
            let fir_order = b.len() - 1;
            (
                b,
                vec![1.0],
                format!("maximally flat FIR, order {fir_order}"),
                format!("Herrmann half-band construction, half-power cutoff nearest to {} Hz", p.f64_or("cutoff_hz", fs / 4.0)),
            )
        }
        "maxflat_iir" => {
            let wn = (p.f64_or("cutoff_hz", fs / 4.0) / (fs / 2.0)).clamp(1e-3, 0.999);
            let nb = p.usize_or("numerator_order", 4).max(1);
            let (b, a) = firdesign::maxflat_iir(nb, order, wn).map_err(|e| e.to_string())?;
            (
                b,
                a,
                format!("generalized Butterworth ({nb} zeros, {order} poles)"),
                format!("maximally flat at DC and Nyquist, half-power cutoff {} Hz (Selesnick and Burrus)", p.f64_or("cutoff_hz", fs / 4.0)),
            )
        }
        "fircls1" => {
            let wn = (p.f64_or("cutoff_hz", fs / 4.0) / (fs / 2.0)).clamp(1e-3, 0.999);
            let even = if order % 2 == 0 { order } else { order + 1 };
            let b = firdesign::fircls1(even, wn, p.f64_or("passband_ripple", 0.02), p.f64_or("stopband_ripple", 0.01)).map_err(|e| e.to_string())?;
            (
                b,
                vec![1.0],
                format!("constrained least-squares lowpass, order {even}"),
                format!(
                    "passband within ±{} and stopband below {} around {} Hz; the transition width is found automatically",
                    p.f64_or("passband_ripple", 0.02),
                    p.f64_or("stopband_ripple", 0.01),
                    p.f64_or("cutoff_hz", fs / 4.0)
                ),
            )
        }
        "fircls" => {
            // bands: "low-high:desired:upper:lower; ..." in Hz
            let text_bands = p.str_or("cls_bands", "");
            let mut bands = Vec::new();
            for item in text_bands.split(';').map(str::trim).filter(|s| !s.is_empty()) {
                let parts: Vec<&str> = item.split(':').map(str::trim).collect();
                let edges: Vec<f64> = parts.first().map(|e| e.split('-').filter_map(|v| v.trim().parse::<f64>().ok()).collect()).unwrap_or_default();
                if edges.len() != 2 || parts.len() < 4 {
                    return Err(format!("band '{item}' must read low-high:desired:upper:lower (Hz and amplitudes)"));
                }
                let num = |i: usize| parts[i].parse::<f64>().map_err(|_| format!("band '{item}': '{}' is not a number", parts[i]));
                bands.push(firdesign::ClsBand {
                    low: edges[0] / (fs / 2.0),
                    high: edges[1] / (fs / 2.0),
                    desired: num(1)?,
                    upper: num(2)?,
                    lower: num(3)?,
                });
            }
            if bands.is_empty() {
                return Err("give at least one band as low-high:desired:upper:lower (Hz and amplitudes), separated by semicolons".into());
            }
            let even = if order % 2 == 0 { order } else { order + 1 };
            let b = firdesign::fircls(even, &bands).map_err(|e| e.to_string())?;
            (
                b,
                vec![1.0],
                format!("constrained least-squares FIR, order {even}, {} bands", bands.len()),
                "least-squares fit with hard upper and lower bounds per band (LSI through NNLS)".into(),
            )
        }
        "cfirpm" => {
            // complex bands: "low-high:re,im:re,im:weight; ..." in Hz, negative frequencies allowed
            let text_bands = p.str_or("complex_bands", "");
            let mut bands = Vec::new();
            for item in text_bands.split(';').map(str::trim).filter(|s| !s.is_empty()) {
                let parts: Vec<&str> = item.split(':').map(str::trim).collect();
                let complex_of = |s: &str| -> Result<Complex64, String> {
                    let v: Vec<f64> = s.split(',').filter_map(|t| t.trim().parse::<f64>().ok()).collect();
                    match v.len() {
                        1 => Ok(Complex64::new(v[0], 0.0)),
                        2 => Ok(Complex64::new(v[0], v[1])),
                        _ => Err(format!("'{s}' is not a complex number (re,im)")),
                    }
                };
                if parts.len() < 3 {
                    return Err(format!("band '{item}' must read low..high:re,im:re,im[:weight] (Hz)"));
                }
                let (low, high) = match parts[0].split_once("..") {
                    Some((a, b)) => (
                        a.trim().parse::<f64>().map_err(|_| format!("bad edge in '{item}'"))?,
                        b.trim().parse::<f64>().map_err(|_| format!("bad edge in '{item}'"))?,
                    ),
                    None => return Err(format!("band '{item}': write the edges as low..high (Hz)")),
                };
                bands.push(firdesign::ComplexBand {
                    low: low / (fs / 2.0),
                    high: high / (fs / 2.0),
                    desired_low: complex_of(parts[1])?,
                    desired_high: complex_of(parts[2])?,
                    weight: parts.get(3).and_then(|w| w.parse::<f64>().ok()).unwrap_or(1.0),
                });
            }
            if bands.is_empty() {
                return Err(
                    "give at least one band as low..high:re,im:re,im:weight (Hz; negative frequencies allowed), separated by semicolons".into()
                );
            }
            let h = firdesign::cfirpm(order, &bands).map_err(|e| e.to_string())?;
            let real_part: Vec<f64> = h.iter().map(|c| c.re).collect();
            let imag_part: Vec<f64> = h.iter().map(|c| c.im).collect();
            let max_imag = imag_part.iter().map(|v| v.abs()).fold(0.0, f64::max);
            let description = format!(
                "complex equiripple FIR (Lawson reweighting); real part of the coefficients in b, imaginary part = [{}]{}",
                fmt_vec(&imag_part),
                if max_imag > 1e-9 { "; apply the complex filter as two real filters (real and imaginary parts)" } else { "" }
            );
            (real_part, vec![1.0], format!("complex equiripple FIR, order {order}"), description)
        }
        _ => return Err(format!("unknown design method '{method}'")),
    };
    let order_out = a.len().max(b.len()) - 1;
    let fd = FilterDesign {
        name: name.clone(),
        fs,
        sos: None,
        b: b.clone(),
        a: a.clone(),
        order: order_out,
        zero_phase: false,
        description: description.clone(),
    };
    Ok(filter_output(input, fd, format!("{name}: {description}\n  b = [{}]\n  a = [{}]", fmt_vec(&b), fmt_vec(&a))))
}

fn run_order_estimate(input: &RunInput, p: &Params) -> Result<StepOutput, String> {
    let fs = input.facts.fs.max(1.0);
    let kind = fiduwave_dsp::iir::FilterKind::parse(p.str_or("kind", "lowpass")).ok_or("unknown filter kind")?;
    let wp = number_list(p, "passband_hz");
    let ws = number_list(p, "stopband_hz");
    let rp = p.f64_or("passband_ripple_db", 1.0);
    let rs = p.f64_or("stopband_attenuation_db", 40.0);
    if wp.is_empty() || ws.is_empty() {
        return Err("give the passband and stopband edge frequencies in Hz".into());
    }
    let mut m = BTreeMap::new();
    let mut lines = Vec::new();
    for design in ["butterworth", "chebyshev1", "chebyshev2", "elliptic"] {
        match sysid::filter_order(design, kind, &wp, &ws, rp, rs, fs) {
            Ok(n) => {
                m.insert(format!("order_{design}"), n as f64);
                lines.push(format!("  {design}: order {n}"));
            }
            Err(e) => lines.push(format!("  {design}: {e}")),
        }
    }
    let width = (ws[0] - wp[0]).abs().max(1e-9);
    let dp = 1.0 - 10f64.powf(-rp / 20.0);
    let ds = 10f64.powf(-rs / 20.0);
    let fir_n = sysid::firpmord(width, dp, ds, fs);
    let (kaiser_n, beta) = fiduwave_dsp::fir::kaiserord(rs, width, fs);
    m.insert("order_firpm".into(), fir_n as f64);
    m.insert("order_kaiser".into(), kaiser_n as f64);
    m.insert("kaiser_beta".into(), beta);
    lines.push(format!("  equiripple FIR (firpmord): {fir_n} taps"));
    lines.push(format!("  Kaiser FIR (kaiserord): {kaiser_n} taps, β = {beta:.3}"));
    let o = scalars_output(input, "filter.order_estimate", "", &m);
    Ok(o.with_text(format!(
        "Minimum orders for {}, passband edge {} Hz, stopband edge {} Hz, ripple {rp} dB, attenuation {rs} dB:\n{}",
        kind.as_str(),
        super::list(&wp),
        super::list(&ws),
        lines.join("\n")
    )))
}

// ---------------------------------------------------------------------------------------------
// Allpass tools

fn run_allpass(input: &RunInput, p: &Params) -> Result<StepOutput, String> {
    let fs = input.facts.fs.max(1.0);
    let method = p.str_or("method", "sections");
    match method {
        "sections" => {
            // "radius@angle_hz; ..." : pole radius and angle as a frequency in Hz
            let mut poles = Vec::new();
            for item in p.str_or("poles", "0.9@10; 0.8@40").split(';').map(str::trim).filter(|s| !s.is_empty()) {
                let (r, f) = item.split_once('@').ok_or_else(|| format!("pole '{item}' must read radius@frequency_hz"))?;
                let r: f64 = r.trim().parse().map_err(|_| format!("bad radius in '{item}'"))?;
                let f: f64 = f.trim().parse().map_err(|_| format!("bad frequency in '{item}'"))?;
                poles.push((r, 2.0 * std::f64::consts::PI * f / fs));
            }
            let (b, a) = firdesign::allpass_from_poles(&poles).map_err(|e| e.to_string())?;
            let order = a.len() - 1;
            let fd = FilterDesign {
                name: format!("allpass, {}", fiduwave_help::count(poles.len(), "section")),
                fs,
                sos: None,
                b: b.clone(),
                a: a.clone(),
                order,
                zero_phase: false,
                description: "unit magnitude at every frequency; only the phase (group delay) changes".into(),
            };
            Ok(filter_output(
                input,
                fd,
                format!(
                    "allpass of order {order} from {}\n  b = [{}]\n  a = [{}]",
                    fiduwave_help::count(poles.len(), "pole"),
                    fmt_vec(&b),
                    fmt_vec(&a)
                ),
            ))
        }
        "coupled" => {
            let f = filter_of(input)?;
            let (b, a) = ba_of(&f);
            let ((b1, a1), (b2, a2), deviation) = firdesign::tf2ca(&b, &a).map_err(|e| e.to_string())?;
            let fd = FilterDesign {
                name: format!("{} as coupled allpass branch 1", f.name),
                fs,
                sos: None,
                b: b1.clone(),
                a: a1.clone(),
                order: a1.len() - 1,
                zero_phase: false,
                description: format!("H = (A1 + A2)/2; branch 2: b = [{}], a = [{}]", fmt_vec(&b2), fmt_vec(&a2)),
            };
            let mut out = filter_output(
                input,
                fd,
                format!(
                    "coupled-allpass decomposition (tf2ca): H = (A1 + A2)/2\n  A1: b = [{}], a = [{}]\n  A2: b = [{}], a = [{}]\n  largest deviation of (A1 + A2)/2 from H: {deviation:.2e}{}",
                    fmt_vec(&b1),
                    fmt_vec(&a1),
                    fmt_vec(&b2),
                    fmt_vec(&a2),
                    if deviation > 1e-6 {
                        " (this filter is not an odd-order Butterworth / Chebyshev / elliptic lowpass, so the split is only approximate)"
                    } else {
                        ""
                    }
                ),
            );
            out.scalars.insert("deviation".into(), Scalar::new(deviation, "", "filter.allpass.out.deviation"));
            Ok(out)
        }
        _ => {
            let f = filter_of(input)?;
            let (b, a) = ba_of(&f);
            let band = (p.f64_or("band_low_hz", 0.0) / (fs / 2.0), (p.f64_or("band_high_hz", fs / 4.0) / (fs / 2.0)).min(1.0));
            let sections = p.usize_or("sections", 2).clamp(1, 12);
            let (eb, ea, before, after) = firdesign::iirgrpdelay(&b, &a, sections, band).map_err(|e| e.to_string())?;
            let fd = FilterDesign {
                name: format!("group-delay equaliser for {}", f.name),
                fs,
                sos: None,
                b: eb.clone(),
                a: ea.clone(),
                order: ea.len() - 1,
                zero_phase: false,
                description: format!(
                    "{} to flatten the group delay over {}..{} Hz",
                    fiduwave_help::count(sections, "allpass section"),
                    p.f64_or("band_low_hz", 0.0),
                    p.f64_or("band_high_hz", fs / 4.0)
                ),
            };
            let mut out = filter_output(
                input,
                fd,
                format!(
                    "group-delay equaliser (iirgrpdelay): peak-to-peak group delay over the band {before:.3} samples before, {after:.3} samples after (cascade this allpass with the filter)\n  b = [{}]\n  a = [{}]",
                    fmt_vec(&eb),
                    fmt_vec(&ea)
                ),
            );
            out.scalars.insert("ripple_before".into(), Scalar::new(before, "samples", "filter.allpass.out.ripple_before"));
            out.scalars.insert("ripple_after".into(), Scalar::new(after, "samples", "filter.allpass.out.ripple_after"));
            Ok(out)
        }
    }
}

// ---------------------------------------------------------------------------------------------
// Filter analysis and conversions

fn run_analyze(input: &RunInput, p: &Params) -> Result<StepOutput, String> {
    let fd = filter_of(input)?;
    let (b, a) = ba_of(&fd);
    let zpk = filtana::tf2zpk(&b, &a).map_err(|e| e.to_string())?;
    let mut lines = vec![format!("{} ({})", fd.name, fd.description)];
    lines.push(format!("b = [{}]\na = [{}]", fmt_vec(&b), fmt_vec(&a)));
    lines.push(format!("zeros: {}\npoles: {}\ngain k = {:.6}", fmt_roots(&zpk.z), fmt_roots(&zpk.p), zpk.k));
    let mut m: BTreeMap<String, f64> = BTreeMap::new();
    m.insert("order".into(), filtana::filtord(&b, &a) as f64);
    let (l2, linf) = filtana::filternorm(&b, &a, fd.fs);
    m.insert("norm_l2".into(), l2);
    m.insert("norm_linf".into(), linf);
    m.insert("minimum_phase".into(), if filtana::is_minimum_phase(&b) { 1.0 } else { 0.0 });
    m.insert("maximum_phase".into(), if filtana::is_maximum_phase(&b) { 1.0 } else { 0.0 });
    m.insert("linear_phase".into(), if filtana::is_linear_phase(&b, &a) { 1.0 } else { 0.0 });
    m.insert("allpass".into(), if filtana::is_allpass(&b, &a) { 1.0 } else { 0.0 });
    m.insert("stable".into(), if zpk.p.iter().all(|z| z.norm() < 1.0 + 1e-9) { 1.0 } else { 0.0 });
    lines.push(format!("order {}, L2 norm {:.4}, L∞ norm {:.4}", m["order"], l2, linf));
    lines.push(format!(
        "minimum phase: {}, maximum phase: {}, linear phase: {}, allpass: {}",
        m["minimum_phase"] > 0.0,
        m["maximum_phase"] > 0.0,
        m["linear_phase"] > 0.0,
        m["allpass"] > 0.0
    ));
    if let Ok(sos) = filtana::tf2sos(&b, &a) {
        lines.push(format!("second-order sections ({}):", sos.sections.len()));
        for s in &sos.sections {
            lines.push(format!("  [{}]", fmt_vec(s)));
        }
    }
    if let Ok((amat, bv, cv, d)) = filtana::tf2ss(&b, &a) {
        lines.push(format!("state space: A ({}×{}), B = [{}], C = [{}], D = {:.6}", amat.rows, amat.cols, fmt_vec(&bv), fmt_vec(&cv), d));
        for r in 0..amat.rows.min(8) {
            lines.push(format!("  A[{r}] = [{}]", fmt_vec(amat.row(r))));
        }
    }
    if let Ok((k, v)) = filtana::tf2latc(&b, &a) {
        lines.push(format!("lattice: k = [{}], ladder v = [{}]", fmt_vec(&k), fmt_vec(&v)));
    }
    if let Ok((r, pl, k)) = filtana::residuez(&b, &a) {
        lines.push(format!("partial fractions (residuez): residues {}, poles {}, direct terms [{}]", fmt_roots(&r), fmt_roots(&pl), fmt_vec(&k)));
    }
    let stabilised = sysid::polystab(&a);
    if stabilised.iter().zip(&a).any(|(x, y)| (x - y).abs() > 1e-9) {
        lines.push(format!("polystab (poles reflected inside the unit circle): a = [{}]", fmt_vec(&stabilised)));
    }
    let n_freqs = p.usize_or("n_freqs", 256).max(8);
    let freqs: Vec<f64> = (0..n_freqs).map(|i| fd.fs / 2.0 * i as f64 / n_freqs as f64).collect();
    let pd = filtana::phasedelay(&b, &a, &freqs, fd.fs);
    let gd = fd.group_delay(&freqs);
    let resp = fiduwave_dsp::transforms::freqz_ba(&b, &a, &freqs, fd.fs);
    let mut mtx = Matrix::from_rows(
        MatrixKind::Table,
        vec![resp.iter().map(|c| 20.0 * c.norm().max(1e-300).log10()).collect(), resp.iter().map(|c| c.arg().to_degrees()).collect(), pd, gd],
    );
    mtx.x = freqs;
    mtx.x_label = "frequency (Hz)".into();
    mtx.row_labels = vec!["magnitude (dB)".into(), "phase (deg)".into(), "phase delay (samples)".into(), "group delay (samples)".into()];
    let mut out = matrix_output(input, mtx).with_extra(Value::Filter(fd));
    for (k, v) in &m {
        out.scalars.insert(k.clone(), Scalar::new(*v, "", format!("filter.analyze.out.{k}")));
    }
    Ok(out.with_text(lines.join("\n")))
}

fn run_apply_more(input: &RunInput, p: &Params) -> Result<StepOutput, String> {
    let ch = input.signal()?;
    let method = p.str_or("method", "fftfilt");
    if method == "farrow" {
        let delay = p.f64_or("delay_samples", 0.5).max(0.0);
        let mut y_ch = ch.clone();
        y_ch.data = waveforms::farrow_fractional_delay(&ch.data, delay).map_err(|e| e.to_string())?;
        y_ch.name = format!("{} (delayed {delay} samples)", ch.name);
        return Ok(new_signal(input, y_ch).with_text(format!(
            "Farrow fractional delay of {delay} samples ({:.4} ms) with a third-order Lagrange interpolator",
            delay / ch.fs * 1000.0
        )));
    }
    let fd = match input.second {
        Some(Value::Filter(f)) => Some(f.clone()),
        _ => None,
    };
    let b_text = number_list(p, "b");
    let a_text = number_list(p, "a");
    let (b, a) = match (&fd, b_text.is_empty()) {
        (Some(f), _) => ba_of(f),
        (None, false) => (b_text.clone(), if a_text.is_empty() { vec![1.0] } else { a_text.clone() }),
        (None, true) => return Err("connect a filter as the second input or type the b (and a) coefficients".into()),
    };
    let y = match method {
        "latcfilt" => {
            let (k, v) = filtana::tf2latc(&b, &a).map_err(|e| e.to_string())?;
            filtana::latcfilt(&k, &v, &ch.data)
        }
        "filtic" => {
            // filter with initial conditions matched to the first sample (steady state)
            let dc = b.iter().sum::<f64>() / a.iter().sum::<f64>().max(1e-300);
            let offset = ch.data[0];
            let centred: Vec<f64> = ch.data.iter().map(|v| v - offset).collect();
            fiduwave_dsp::transforms::lfilter_ba(&b, &a, &centred).iter().map(|v| v + dc * offset).collect()
        }
        "cconv" => {
            let n = p.usize_or("length", 0);
            let n = if n == 0 { ch.len() } else { n };
            filtana::cconv(&ch.data, &b, n)
        }
        "deconv" => {
            let (q, _) = filtana::deconv(&ch.data, &b);
            q
        }
        _ => filtana::fftfilt(&b, &ch.data),
    };
    let mut y_ch = ch.clone();
    y_ch.data = y;
    y_ch.name = format!("{} ({method})", ch.name);
    let out = new_signal(input, y_ch);
    Ok(out.with_text(format!("{method} with b = [{}], a = [{}]", fmt_vec(&b), fmt_vec(&a))))
}

// ---------------------------------------------------------------------------------------------
// Extra transforms

fn run_transform_more(input: &RunInput, p: &Params) -> Result<StepOutput, String> {
    let method = p.str_or("method", "czt");
    match method {
        "czt" => {
            let ch = input.signal()?;
            let f0 = p.f64_or("f_low_hz", 0.0);
            let f1 = p.f64_or("f_high_hz", ch.fs / 2.0).min(ch.fs / 2.0);
            let m = p.usize_or("n_points", 1024).max(8);
            let (freqs, mags) = tfa::czt_zoom(&ch.data, ch.fs, f0, f1, m);
            let power: Vec<f64> = mags.iter().map(|v| v * v / ch.len() as f64).collect();
            let res = if m > 1 { (f1 - f0) / (m - 1) as f64 } else { 0.0 };
            let spec = fiduwave_dsp::spectral::Spectrum { freqs_hz: freqs.clone(), power, resolution_hz: res, n_segments: 1 };
            let (best, _) = mags.iter().enumerate().fold((0, 0.0), |acc, (i, v)| if *v > acc.1 { (i, *v) } else { acc });
            let mut facts = input.facts.clone();
            facts.kind = DataKind::Spectrum;
            let mut out = StepOutput::new(Value::Spectrum(spec), facts);
            out.scalars.insert("peak_hz".into(), Scalar::new(freqs[best], "Hz", "transform.more.out.peak_hz"));
            Ok(out.with_text(format!("chirp-z zoom spectrum {f0}–{f1} Hz with {m} points (resolution {res:.5} Hz); peak at {:.5} Hz", freqs[best])))
        }
        "goertzel" => {
            let ch = input.signal()?;
            let freqs = number_list(p, "frequencies_hz");
            if freqs.is_empty() {
                return Err("list the frequencies (Hz) to evaluate".into());
            }
            let mut m = BTreeMap::new();
            let mut lines = Vec::new();
            for f in &freqs {
                let c = tfa::goertzel(&ch.data, *f, ch.fs);
                let mag = 2.0 * c.norm() / ch.len() as f64;
                m.insert(format!("magnitude_{}", fiduwave_help::fmt_num(*f).replace('.', "_")), mag);
                m.insert(format!("phase_{}_deg", fiduwave_help::fmt_num(*f).replace('.', "_")), c.arg().to_degrees());
                lines.push(format!("  {f} Hz: amplitude {mag:.6}, phase {:.2}°", c.arg().to_degrees()));
            }
            let o = scalars_output(input, "transform.more", "", &m);
            Ok(o.with_text(format!("Goertzel single-bin DFT:\n{}", lines.join("\n"))))
        }
        "cceps" | "icceps" => {
            let ch = input.signal()?;
            let (c, nd) = tfa::cceps(&ch.data);
            let y = if method == "icceps" { tfa::icceps(&c, nd) } else { c };
            let mut out = derived_signal(input, y, if method == "icceps" { "cceps round trip" } else { "complex cepstrum" })?;
            out.scalars.insert("linear_phase_samples".into(), Scalar::new(nd as f64, "", "transform.more.out.linear_phase_samples"));
            Ok(out.with_text(format!("complex cepstrum; {nd} samples of linear phase removed (needed by icceps)")))
        }
        "dftmtx" => {
            let n = p.usize_or("n_points", 8).clamp(2, 64);
            let rows: Vec<Vec<f64>> =
                (0..n).map(|k| (0..n).map(|j| (-2.0 * std::f64::consts::PI * (k * j) as f64 / n as f64).cos()).collect()).collect();
            let mut mtx = Matrix::from_rows(MatrixKind::Table, rows);
            mtx.x_label = "n".into();
            mtx.y_label = "k".into();
            mtx.value_label = "Re W".into();
            let out = matrix_output(input, mtx);
            Ok(out.with_text(format!("{n}×{n} DFT matrix W[k][n] = exp(−2πi k n / {n}) (real part shown; imaginary part is −sin)")))
        }
        "bitrevorder" => {
            let ch = input.signal()?;
            let n = ch.len().next_power_of_two() / if ch.len().is_power_of_two() { 1 } else { 2 };
            let bits = (n as f64).log2() as u32;
            let mut y = vec![0.0; n];
            for i in 0..n {
                let r = (i as u32).reverse_bits() >> (32 - bits);
                y[r as usize] = ch.data[i];
            }
            let out = derived_signal(input, y, "bit-reversed")?;
            Ok(out.with_text(format!("samples permuted into bit-reversed order ({n} samples, {bits} bits)")))
        }
        "fft2" | "conv2" | "xcorr2" => {
            let mtx = input.value.as_matrix().ok_or("needs a matrix input (image)")?;
            let (data, rows, cols, label) = match method {
                "fft2" => {
                    let spec = tfa::fft2(&mtx.data, mtx.rows, mtx.cols);
                    let shifted = tfa::fftshift2(&spec, mtx.rows, mtx.cols);
                    (shifted.iter().map(|c| (c.norm() + 1e-12).log10() * 20.0).collect::<Vec<f64>>(), mtx.rows, mtx.cols, "|FFT2| (dB, centred)")
                }
                _ => {
                    let kernel = number_list(p, "kernel");
                    let k = (kernel.len() as f64).sqrt().round() as usize;
                    if k == 0 || k * k != kernel.len() {
                        return Err("the kernel must be a square list of numbers (4, 9, 16, …)".into());
                    }
                    let (out, (r, c)) = if method == "conv2" {
                        filtana::conv2(&mtx.data, (mtx.rows, mtx.cols), &kernel, (k, k))
                    } else {
                        filtana::xcorr2(&mtx.data, (mtx.rows, mtx.cols), &kernel, (k, k))
                    };
                    (out, r, c, if method == "conv2" { "2-D convolution" } else { "2-D cross-correlation" })
                }
            };
            let m2 = Matrix {
                kind: MatrixKind::Image,
                rows,
                cols,
                data,
                x: Vec::new(),
                y: Vec::new(),
                x_label: "column".into(),
                y_label: "row".into(),
                value_label: label.into(),
                row_labels: Vec::new(),
                col_labels: Vec::new(),
                log_scale: false,
            };
            Ok(matrix_output(input, m2).with_text(format!("{label}, {rows}×{cols}")))
        }
        "corrmtx" | "convmtx" => {
            let ch = input.signal()?;
            let m = p.usize_or("order", 8).max(1);
            let mat = if method == "corrmtx" { filtana::corrmtx(&ch.data, m) } else { filtana::convmtx(&ch.data[..ch.len().min(64)], m) };
            let rows: Vec<Vec<f64>> = (0..mat.rows).map(|r| mat.row(r).to_vec()).collect();
            let mut mtx = Matrix::from_rows(MatrixKind::Table, rows);
            mtx.x_label = "column".into();
            mtx.y_label = "row".into();
            let out = matrix_output(input, mtx);
            Ok(out.with_text(format!("{method}: {}×{} data matrix", mat.rows, mat.cols)))
        }
        "xcov" => {
            let ch = input.signal()?;
            let other = input.second_signal(p)?;
            let max_lag = ((p.f64_or("max_lag_s", 1.0) * ch.fs).round() as usize).max(1);
            let (lags, c) = filtana::xcov(&ch.data, &other.data, max_lag);
            let t: Vec<f64> = lags.iter().map(|l| *l as f64 / ch.fs).collect();
            let (best, _) = c.iter().enumerate().fold((0, f64::NEG_INFINITY), |acc, (i, v)| if *v > acc.1 { (i, *v) } else { acc });
            let mut facts = input.facts.clone();
            facts.kind = DataKind::Scalars;
            let mut out = StepOutput::new(Value::Waveform { t_s: t.clone(), y: c, unit: Unit::Au, name: "cross-covariance".into() }, facts);
            out.scalars.insert("peak_lag_s".into(), Scalar::new(t[best], "s", "transform.more.out.peak_lag_s"));
            Ok(out.with_text(format!("cross-covariance (mean removed) up to ±{:.3} s; peak at lag {:.4} s", max_lag as f64 / ch.fs, t[best])))
        }
        _ => Err(format!("unknown method '{method}'")),
    }
}

// ---------------------------------------------------------------------------------------------
// Advanced time–frequency views

fn run_tf_advanced(input: &RunInput, p: &Params) -> Result<StepOutput, String> {
    let ch = input.signal()?;
    let method = p.str_or("method", "fsst");
    let nperseg = ((p.f64_or("window_s", 0.25) * ch.fs).round() as usize).max(16);
    match method {
        "fsst" => {
            let sst = tfa::fsst(&ch.data, ch.fs, nperseg, nperseg - nperseg / 4).map_err(|e| e.to_string())?;
            let mags: Vec<f64> = sst.coeffs.iter().map(|c| c.norm()).collect();
            let m = Matrix {
                kind: MatrixKind::Spectrogram,
                rows: sst.freqs.len(),
                cols: sst.times.len(),
                data: mags,
                x: sst.times.clone(),
                y: sst.freqs.clone(),
                x_label: "time (s)".into(),
                y_label: "frequency (Hz)".into(),
                value_label: "|SST|".into(),
                row_labels: Vec::new(),
                col_labels: Vec::new(),
                log_scale: true,
            };
            Ok(matrix_output(input, m).with_text(format!("Fourier synchrosqueezed transform, window {:.3} s", nperseg as f64 / ch.fs)))
        }
        "ifsst" => {
            let sst = tfa::fsst(&ch.data, ch.fs, nperseg, nperseg - 1).map_err(|e| e.to_string())?;
            let lo = p.f64_or("f_low_hz", 0.0);
            let hi = p.f64_or("f_high_hz", ch.fs / 2.0);
            let y = tfa::ifsst(&sst, Some((lo, hi)));
            let mut full = vec![0.0; ch.len()];
            for (i, v) in y.iter().enumerate() {
                let idx = (i + nperseg / 2).min(ch.len() - 1);
                full[idx] = *v;
            }
            let out = derived_signal(input, full, "ifsst band")?;
            Ok(out.with_text(format!("reconstruction from the synchrosqueezed transform restricted to {lo}–{hi} Hz")))
        }
        "wvd" | "xwvd" => {
            let n_fft = p.usize_or("n_fft", 256).max(16);
            let max = 4096;
            let x: Vec<f64> = ch.data.iter().take(max).copied().collect();
            let (freqs, data) = if method == "xwvd" {
                let other = input.second_signal(p)?;
                let y: Vec<f64> = other.data.iter().take(max).copied().collect();
                tfa::xwvd(&x, &y, ch.fs, n_fft).map_err(|e| e.to_string())?
            } else {
                tfa::wvd(&x, ch.fs, n_fft).map_err(|e| e.to_string())?
            };
            let cols = x.len();
            let times: Vec<f64> = (0..cols).map(|i| ch.time_of(i)).collect();
            let m = Matrix {
                kind: MatrixKind::Spectrogram,
                rows: freqs.len(),
                cols,
                data,
                x: times,
                y: freqs,
                x_label: "time (s)".into(),
                y_label: "frequency (Hz)".into(),
                value_label: "WVD".into(),
                row_labels: Vec::new(),
                col_labels: Vec::new(),
                log_scale: false,
            };
            Ok(matrix_output(input, m).with_text(format!(
                "{} Wigner–Ville distribution of the first {cols} samples ({n_fft} frequency bins)",
                if method == "xwvd" { "cross" } else { "auto" }
            )))
        }
        "hht" => {
            let n_freq = p.usize_or("n_fft", 256).max(16);
            let f_max = p.f64_or("f_high_hz", ch.fs / 2.0).min(ch.fs / 2.0);
            let (freqs, data, imf_freqs) = tfa::hht(&ch.data, ch.fs, n_freq, f_max, p.usize_or("max_imfs", 8)).map_err(|e| e.to_string())?;
            let times: Vec<f64> = (0..ch.len()).map(|i| ch.time_of(i)).collect();
            let m = Matrix {
                kind: MatrixKind::Spectrogram,
                rows: freqs.len(),
                cols: ch.len(),
                data,
                x: times,
                y: freqs,
                x_label: "time (s)".into(),
                y_label: "frequency (Hz)".into(),
                value_label: "Hilbert amplitude".into(),
                row_labels: Vec::new(),
                col_labels: Vec::new(),
                log_scale: false,
            };
            let mut out = matrix_output(input, m);
            out.scalars.insert("n_imfs".into(), Scalar::new(imf_freqs.len() as f64, "", "timefreq.advanced.out.n_imfs"));
            Ok(out.with_text(format!("Hilbert–Huang spectrum from {} intrinsic mode functions", imf_freqs.len())))
        }
        "xspectrogram" => {
            let other = input.second_signal(p)?;
            let (times, freqs, data) = tfa::xspectrogram(&ch.data, &other.data, ch.fs, nperseg, nperseg / 2).map_err(|e| e.to_string())?;
            let m = Matrix {
                kind: MatrixKind::Spectrogram,
                rows: freqs.len(),
                cols: times.len(),
                data,
                x: times,
                y: freqs,
                x_label: "time (s)".into(),
                y_label: "frequency (Hz)".into(),
                value_label: "|X·Y*|".into(),
                row_labels: Vec::new(),
                col_labels: Vec::new(),
                log_scale: true,
            };
            Ok(matrix_output(input, m).with_text("cross spectrogram of the two signals".to_string()))
        }
        "tfestimate" => {
            let other = input.second_signal(p)?;
            let (freqs, mag, phase, coh) =
                tfa::tfestimate(&ch.data, &other.data, ch.fs, fiduwave_dsp::fir::Window::Hann, nperseg).map_err(|e| e.to_string())?;
            let mut mtx = Matrix::from_rows(
                MatrixKind::Table,
                vec![mag.iter().map(|v| 20.0 * v.max(1e-300).log10()).collect(), phase.iter().map(|v| v.to_degrees()).collect(), coh.clone()],
            );
            mtx.x = freqs;
            mtx.x_label = "frequency (Hz)".into();
            mtx.row_labels = vec!["|H| (dB)".into(), "phase (deg)".into(), "coherence".into()];
            let mean_coh = fiduwave_dsp::stats::mean(&coh);
            let mut out = matrix_output(input, mtx);
            out.scalars.insert("mean_coherence".into(), Scalar::new(mean_coh, "", "timefreq.advanced.out.mean_coherence"));
            Ok(out.with_text(format!(
                "transfer-function estimate H1 = Pyx/Pxx (input = this signal, output = second input); mean coherence {mean_coh:.3}"
            )))
        }
        "pmusic" | "peig" | "rootmusic" | "rooteig" => {
            let n_sin = p.usize_or("n_sinusoids", 2).max(1);
            let m_sub = p.usize_or("subspace_order", 2 * n_sin + 4).max(2 * n_sin + 1);
            let eig = method.contains("eig");
            if method.starts_with("root") {
                let f = tfa::root_frequencies(&ch.data, ch.fs, n_sin, m_sub, eig).map_err(|e| e.to_string())?;
                let mut m = BTreeMap::new();
                for (i, v) in f.iter().enumerate() {
                    m.insert(format!("frequency_{}_hz", i + 1), *v);
                }
                let o = scalars_output(input, "timefreq.advanced", "Hz", &m);
                return Ok(o.with_text(format!("{method}: sinusoid frequencies {} Hz", super::list(&f))));
            }
            let spec = tfa::pseudospectrum(&ch.data, ch.fs, n_sin, m_sub, p.usize_or("n_fft", 512), eig).map_err(|e| e.to_string())?;
            let mut facts = input.facts.clone();
            facts.kind = DataKind::Spectrum;
            Ok(StepOutput::new(Value::Spectrum(spec), facts).with_text(format!(
                "{method} pseudospectrum ({n_sin} sinusoids, subspace order {m_sub}); peaks mark the sinusoid frequencies, heights are not power"
            )))
        }
        "pcov" | "pmcov" => {
            let order = p.usize_or("order", 8).max(1);
            let spec = tfa::covariance_spectrum(&ch.data, ch.fs, order, method == "pmcov", p.usize_or("n_fft", 512)).map_err(|e| e.to_string())?;
            let mut facts = input.facts.clone();
            facts.kind = DataKind::Spectrum;
            Ok(StepOutput::new(Value::Spectrum(spec), facts)
                .with_text(format!("{method}: AR({order}) spectrum by the {}covariance method", if method == "pmcov" { "modified " } else { "" })))
        }
        "spectralentropy" => {
            let h = tfa::spectral_entropy(&ch.data, ch.fs, nperseg).map_err(|e| e.to_string())?;
            let mut m = BTreeMap::new();
            m.insert("spectral_entropy".into(), h);
            Ok(scalars_output(input, "timefreq.advanced", "", &m).with_text(format!("normalised spectral entropy {h:.4} (1 = flat spectrum)")))
        }
        _ => Err(format!("unknown method '{method}'")),
    }
}

// ---------------------------------------------------------------------------------------------
// Generators, modulation and rate conversion

fn run_waveforms(input: &RunInput, p: &Params) -> Result<StepOutput, String> {
    let fs = p.f64_or("fs", 1000.0).max(1.0);
    let duration = p.f64_or("duration_s", 2.0).max(0.001);
    let n = (fs * duration).round() as usize;
    let t: Vec<f64> = (0..n).map(|i| i as f64 / fs - duration / 2.0).collect();
    let kind = p.str_or("kind", "gauspuls");
    let fc = p.f64_or("centre_hz", 50.0);
    let width = p.f64_or("width_s", 0.1);
    let y: Vec<f64> = match kind {
        "diric" => t.iter().map(|&x| waveforms::diric(2.0 * std::f64::consts::PI * fc * x, p.usize_or("n", 7).max(1))).collect(),
        "gauspuls" => waveforms::gauspuls(&t, fc, p.f64_or("bandwidth", 0.6), -6.0),
        "gmonopuls" => waveforms::gmonopuls(&t, fc),
        "rectpuls" => waveforms::rectpuls(&t, width),
        "tripuls" => waveforms::tripuls(&t, width, p.f64_or("skew", 0.0)),
        "pulstran" => {
            let period = p.f64_or("period_s", 0.5).max(1e-6);
            let delays: Vec<f64> = (0..).map(|k| -duration / 2.0 + k as f64 * period).take_while(|d| *d < duration / 2.0).collect();
            waveforms::pulstran(&t, &delays, None, waveforms::PulseShape::Gauss { fc, bw: p.f64_or("bandwidth", 0.6) })
        }
        "vco" => {
            let m: Vec<f64> = t.iter().map(|&x| (2.0 * std::f64::consts::PI * x / duration).sin()).collect();
            waveforms::vco(&m, p.f64_or("f_low_hz", 10.0), p.f64_or("f_high_hz", 100.0), fs)
        }
        "nco" => {
            let (y, actual) = waveforms::nco(
                n,
                fs,
                fc,
                0.0,
                p.usize_or("accumulator_bits", 32) as u32,
                p.usize_or("phase_bits", 16) as u32,
                p.bool_or("dither", false),
                p.usize_or("seed", 1) as u64,
            );
            let ch = Channel::new(format!("NCO {actual:.6} Hz"), SignalType::Unknown, Unit::Au, fs, y);
            return Ok(new_signal(input, ch).with_text(format!(
                "numerically controlled oscillator: requested {fc} Hz, accumulator {} bits → actual {actual:.9} Hz, phase quantised to {} bits{}",
                p.usize_or("accumulator_bits", 32),
                p.usize_or("phase_bits", 16),
                if p.bool_or("dither", false) { " with dither" } else { "" }
            )));
        }
        _ => {
            let color = waveforms::NoiseColor::parse(kind).ok_or_else(|| format!("unknown waveform '{kind}'"))?;
            waveforms::colored_noise(n, color, p.usize_or("seed", 1) as u64)
        }
    };
    let ch = Channel::new(format!("{kind} waveform"), SignalType::Unknown, Unit::Au, fs, y);
    Ok(new_signal(input, ch).with_text(format!("{kind}: {n} samples at {fs} Hz")))
}

fn run_modulate(input: &RunInput, p: &Params) -> Result<StepOutput, String> {
    let ch = input.signal()?;
    let method = waveforms::Modulation::parse(p.str_or("method", "am")).ok_or("unknown modulation")?;
    let fc = p.f64_or("carrier_hz", ch.fs / 8.0);
    if fc >= ch.fs / 2.0 {
        return Err(format!("the carrier ({fc} Hz) must be below half the sampling rate ({} Hz)", ch.fs / 2.0));
    }
    let opt = p.f64_or("deviation", 0.1);
    let y = if p.bool_or("demodulate", false) {
        waveforms::demodulate(&ch.data, fc, ch.fs, method, opt).map_err(|e| e.to_string())?
    } else {
        waveforms::modulate(&ch.data, fc, ch.fs, method, opt)
    };
    let out = derived_signal(input, y, if p.bool_or("demodulate", false) { "demodulated" } else { "modulated" })?;
    Ok(out.with_text(format!(
        "{} {} at carrier {fc} Hz",
        if p.bool_or("demodulate", false) { "demodulation" } else { "modulation" },
        p.str_or("method", "am")
    )))
}

fn run_rate(input: &RunInput, p: &Params) -> Result<StepOutput, String> {
    let ch = input.signal()?;
    let method = p.str_or("method", "decimate");
    let factor = p.usize_or("factor", 2).max(1);
    let (y, fs_out, how) = match method {
        "decimate" => (
            waveforms::decimate(&ch.data, factor, p.bool_or("fir", false), ch.fs).map_err(|e| e.to_string())?,
            ch.fs / factor as f64,
            format!("decimate by {factor} with a {} anti-alias filter", if p.bool_or("fir", false) { "30-tap FIR" } else { "Chebyshev I order 8" }),
        ),
        "interp" => (
            waveforms::interp(&ch.data, factor, 0.5).map_err(|e| e.to_string())?,
            ch.fs * factor as f64,
            format!("interpolate ×{factor} with a band-limited FIR"),
        ),
        "upsample" => (
            waveforms::upsample(&ch.data, factor, p.usize_or("phase", 0)),
            ch.fs * factor as f64,
            format!("insert {} zeros between samples", factor - 1),
        ),
        "downsample" => (
            waveforms::downsample(&ch.data, factor, p.usize_or("phase", 0)),
            ch.fs / factor as f64,
            format!("keep every {factor}th sample without filtering"),
        ),
        "upfirdn" => {
            let up = factor;
            let down = p.usize_or("down", 1).max(1);
            (
                fiduwave_dsp::resample::resample_poly(&ch.data, up, down).map_err(|e| e.to_string())?,
                ch.fs * up as f64 / down as f64,
                format!("upsample ×{up}, FIR, downsample ÷{down}"),
            )
        }
        "cic" => {
            let sections = p.usize_or("sections", 3).max(1);
            let m = p.usize_or("differential_delay", 1).max(1);
            let y = waveforms::cic_decimate(&ch.data, factor, m, sections).map_err(|e| e.to_string())?;
            let droop = waveforms::cic_response_db(0.4 * ch.fs / factor as f64, ch.fs, factor, m, sections);
            (
                y,
                ch.fs / factor as f64,
                format!(
                    "CIC decimator R = {factor}, M = {m}, N = {sections}: no multipliers, passband droop {droop:.2} dB at 80% of the new Nyquist, first null at {:.3} Hz",
                    ch.fs / (factor * m) as f64
                ),
            )
        }
        "multistage" => {
            let (y, stages) = waveforms::multistage_decimate(&ch.data, factor, ch.fs).map_err(|e| e.to_string())?;
            (
                y,
                ch.fs / factor as f64,
                format!(
                    "multistage decimation ÷{factor} in stages {} (31-tap FIR per stage, largest factor first)",
                    stages.iter().map(|s| s.to_string()).collect::<Vec<_>>().join(" × ")
                ),
            )
        }
        _ => return Err(format!("unknown method '{method}'")),
    };
    let out_ch = Channel::new(format!("{} ({method})", ch.name), ch.signal_type, ch.unit, fs_out, y);
    let mut out = new_signal(input, out_ch);
    out.facts.fs = fs_out;
    Ok(out.with_text(format!("{how}; new rate {fs_out} Hz")))
}

pub fn blocks() -> Vec<BlockDef> {
    vec![
        simple(
            "sysid.ar_model",
            "AR model (Yule–Walker, Burg, covariance) and lattice forms",
            Category::Spectrum,
            "MATLAB aryule, arburg, arcov, armcov, poly2rc, rc2lar, rc2is, poly2ac, ac2poly, schurrc",
            DataKind::Samples,
            DataKind::Spectrum,
            vec![
                ParamDef::choice(
                    "method",
                    "burg",
                    &["yule_walker", "covariance", "modified_covariance"],
                    &["burg", "yule_walker", "covariance", "modified_covariance"],
                ),
                ParamDef::int("order", 8, &[4, 16], 1, 200),
                ParamDef::int("n_freqs", 512, &[], 16, 8192).advanced(),
            ],
            vec!["order", "noise_variance", "stable", "coefficient", "reflection"],
            vec![],
            run_ar_model,
        ),
        simple(
            "sysid.identify",
            "Fit a transfer function to a response (Prony, Steiglitz–McBride, invfreqz)",
            Category::Transform,
            "MATLAB prony, stmcb, invfreqz, invfreqs",
            DataKind::Samples,
            DataKind::Multi,
            vec![
                ParamDef::choice("method", "prony", &["stmcb"], &["prony", "stmcb", "invfreqz", "invfreqs"]),
                ParamDef::int("numerator_order", 2, &[], 0, 50),
                ParamDef::int("denominator_order", 2, &[], 1, 50),
                ParamDef::int("iterations", 5, &[], 1, 100).advanced(),
            ],
            vec!["relative_error", "order"],
            vec![],
            run_identify,
        ),
        simple(
            "filter.design_more",
            "More filter designs (Yule–Walker, fir2, pulse shaping, half-band, peak, maxflat, constrained LS, complex equiripple)",
            Category::Filter,
            "MATLAB yulewalk, fir2, gaussdesign, rcosdesign, intfilt, firhalfband, iirpeak, iircomb, maxflat, fircls1, fircls, cfirpm",
            DataKind::Any,
            DataKind::Filter,
            vec![
                ParamDef::choice(
                    "method",
                    "yulewalk",
                    &["fir2"],
                    &[
                        "yulewalk",
                        "fir2",
                        "gaussdesign",
                        "rcosdesign",
                        "sqrt_rcosdesign",
                        "intfilt",
                        "firhalfband",
                        "iirpeak",
                        "maxflat_fir",
                        "maxflat_iir",
                        "fircls1",
                        "fircls",
                        "cfirpm",
                    ],
                ),
                ParamDef::text("frequencies_hz", "0, 20, 30, 500"),
                ParamDef::text("magnitudes", "1, 1, 0, 0"),
                ParamDef::int("order", 8, &[], 1, 100),
                ParamDef::int("numtaps", 31, &[], 3, 4001),
                ParamDef::num("bt", 0.3, &[], 0.05, 2.0).advanced(),
                ParamDef::num("rolloff", 0.25, &[], 0.0, 1.0).advanced(),
                ParamDef::int("span", 4, &[], 1, 64).advanced(),
                ParamDef::int("samples_per_symbol", 8, &[], 1, 256).advanced(),
                ParamDef::int("interpolation_factor", 4, &[], 2, 64).advanced(),
                ParamDef::int("bands", 2, &[], 1, 16).advanced(),
                ParamDef::num("alpha", 0.5, &[], 0.01, 1.0).advanced(),
                ParamDef::num("beta", 5.0, &[], 0.0, 30.0).advanced(),
                ParamDef::num("centre_hz", 50.0, &[], 0.001, 1e6),
                ParamDef::num("q", 30.0, &[], 0.1, 1000.0),
                ParamDef::num("cutoff_hz", 40.0, &[], 0.001, 1e6),
                ParamDef::int("numerator_order", 4, &[], 1, 60).advanced(),
                ParamDef::num("passband_ripple", 0.02, &[], 1e-5, 0.5).advanced(),
                ParamDef::num("stopband_ripple", 0.01, &[], 1e-6, 0.5).advanced(),
                ParamDef::text("cls_bands", "0-30:1:1.05:0.95; 45-125:0:0.02:-0.02").advanced(),
                ParamDef::text("complex_bands", "-125..-5:0:0; 10..40:1:1; 50..125:0:0").advanced(),
            ],
            vec!["order", "stable"],
            vec![],
            run_design,
        ),
        simple(
            "sysid.convert",
            "Linear prediction conversions (rc, lar, is, ac, poly)",
            Category::Spectrum,
            "MATLAB poly2rc, rc2poly, ac2poly, poly2ac, ac2rc, rc2ac, rc2is, is2rc, rc2lar, lar2rc, schurrc, rlevinson, polystab",
            DataKind::Any,
            DataKind::Scalars,
            vec![
                ParamDef::choice(
                    "method",
                    "poly2rc",
                    &["rc2poly", "ac2poly"],
                    &[
                        "poly2rc",
                        "rc2poly",
                        "ac2poly",
                        "poly2ac",
                        "ac2rc",
                        "rc2ac",
                        "rc2is",
                        "is2rc",
                        "rc2lar",
                        "lar2rc",
                        "schurrc",
                        "rlevinson",
                        "polystab",
                    ],
                ),
                ParamDef::text("values", "1, -0.5, 0.25"),
                ParamDef::num("error_power", 1.0, &[], 1e-12, 1e12).advanced(),
            ],
            vec!["c0", "c1", "c2"],
            vec![],
            run_conversions,
        ),
        simple(
            "filter.allpass",
            "Allpass tools (sections, coupled-allpass split, group-delay equaliser)",
            Category::Filter,
            "MATLAB tf2ca, iirgrpdelay, dsp.AllpassFilter",
            DataKind::Filter,
            DataKind::Filter,
            vec![
                ParamDef::choice("method", "sections", &["coupled", "equalizer"], &["sections", "coupled", "equalizer"]),
                ParamDef::text("poles", "0.9@10; 0.8@40"),
                ParamDef::num("band_low_hz", 0.0, &[], 0.0, 1e6),
                ParamDef::num("band_high_hz", 40.0, &[], 0.001, 1e6),
                ParamDef::int("sections", 2, &[], 1, 12),
            ],
            vec!["order", "stable", "deviation", "ripple_before", "ripple_after"],
            vec![],
            run_allpass,
        ),
        simple(
            "filter.order_estimate",
            "Minimum filter order for a specification",
            Category::Filter,
            "MATLAB buttord, cheb1ord, cheb2ord, ellipord, firpmord, kaiserord",
            DataKind::Any,
            DataKind::Scalars,
            vec![
                ParamDef::choice("kind", "lowpass", &[], &["lowpass", "highpass", "bandpass", "bandstop"]),
                ParamDef::text("passband_hz", "40"),
                ParamDef::text("stopband_hz", "60"),
                ParamDef::num("passband_ripple_db", 1.0, &[0.5, 3.0], 0.01, 20.0),
                ParamDef::num("stopband_attenuation_db", 40.0, &[30.0, 60.0], 3.0, 150.0),
            ],
            vec!["order_butterworth", "order_chebyshev1", "order_chebyshev2", "order_elliptic", "order_firpm", "order_kaiser", "kaiser_beta"],
            vec![],
            run_order_estimate,
        ),
        simple(
            "filter.analyze",
            "Filter analysis and conversions (zpk, sos, state space, lattice, residues, phase)",
            Category::Filter,
            "MATLAB tf2zpk, zpk2tf, tf2sos, sos2tf, zp2sos, sos2zp, tf2ss, ss2tf, tf2latc, latc2tf, residuez, filtord, filternorm, isminphase, ismaxphase, islinphase, isallpass, phasedelay, grpdelay, polystab, fvtool",
            DataKind::Filter,
            DataKind::Matrix,
            vec![ParamDef::int("n_freqs", 256, &[], 8, 8192).advanced()],
            vec!["order", "norm_l2", "norm_linf", "minimum_phase", "maximum_phase", "linear_phase", "allpass", "stable"],
            vec![],
            run_analyze,
        ),
        simple(
            "filter.apply_more",
            "Apply a filter another way (FFT, lattice, initial conditions, circular, deconvolution, fractional delay)",
            Category::Filter,
            "MATLAB fftfilt, latcfilt, filtic, cconv, deconv, dsp.VariableFractionalDelay (Farrow)",
            DataKind::Samples,
            DataKind::Samples,
            vec![
                ParamDef::choice("method", "fftfilt", &["latcfilt"], &["fftfilt", "latcfilt", "filtic", "cconv", "deconv", "farrow"]),
                ParamDef::step_ref("second_input"),
                ParamDef::text("b", ""),
                ParamDef::text("a", ""),
                ParamDef::int("length", 0, &[], 0, 10_000_000).advanced(),
                ParamDef::num("delay_samples", 0.5, &[0.25, 1.5], 0.0, 1e6),
            ],
            vec![],
            vec![],
            run_apply_more,
        ),
        simple(
            "transform.more",
            "More transforms (chirp-z zoom, Goertzel, cepstrum, DFT matrix, 2-D FFT/convolution, data matrices, cross-covariance)",
            Category::Transform,
            "MATLAB czt, goertzel, cceps, icceps, dftmtx, bitrevorder, fft2, conv2, xcorr2, corrmtx, convmtx, xcov",
            DataKind::Any,
            DataKind::Any,
            vec![
                ParamDef::choice(
                    "method",
                    "czt",
                    &["goertzel"],
                    &["czt", "goertzel", "cceps", "icceps", "dftmtx", "bitrevorder", "fft2", "conv2", "xcorr2", "corrmtx", "convmtx", "xcov"],
                ),
                ParamDef::num("f_low_hz", 0.0, &[], 0.0, 1e6),
                ParamDef::num("f_high_hz", 100.0, &[], 0.0, 1e6),
                ParamDef::int("n_points", 1024, &[], 2, 1_000_000),
                ParamDef::text("frequencies_hz", "50, 60"),
                ParamDef::text("kernel", "0, -1, 0, -1, 4, -1, 0, -1, 0"),
                ParamDef::int("order", 8, &[], 1, 500).advanced(),
                ParamDef::step_ref("second_input"),
                ParamDef::channel_ref("other_channel"),
                ParamDef::num("max_lag_s", 1.0, &[], 0.001, 3600.0),
            ],
            vec!["peak_hz", "linear_phase_samples", "peak_lag_s"],
            vec![],
            run_transform_more,
        ),
        simple(
            "timefreq.advanced",
            "Advanced time–frequency views (synchrosqueezing, Wigner–Ville, Hilbert–Huang, MUSIC, cross spectrogram, transfer function)",
            Category::TimeFrequency,
            "MATLAB fsst, ifsst, wvd, xwvd, hht, xspectrogram, tfestimate, pmusic, peig, rootmusic, rooteig, pcov, pmcov, spectralentropy",
            DataKind::Samples,
            DataKind::Matrix,
            vec![
                ParamDef::choice(
                    "method",
                    "fsst",
                    &["wvd", "hht"],
                    &[
                        "fsst",
                        "ifsst",
                        "wvd",
                        "xwvd",
                        "hht",
                        "xspectrogram",
                        "tfestimate",
                        "pmusic",
                        "peig",
                        "rootmusic",
                        "rooteig",
                        "pcov",
                        "pmcov",
                        "spectralentropy",
                    ],
                ),
                ParamDef::num("window_s", 0.25, &[0.1, 0.5], 0.005, 60.0),
                ParamDef::int("n_fft", 256, &[], 16, 8192).advanced(),
                ParamDef::num("f_low_hz", 0.0, &[], 0.0, 1e6),
                ParamDef::num("f_high_hz", 100.0, &[], 0.0, 1e6),
                ParamDef::int("max_imfs", 8, &[], 1, 30).advanced(),
                ParamDef::int("n_sinusoids", 2, &[], 1, 20),
                ParamDef::int("subspace_order", 8, &[], 2, 200).advanced(),
                ParamDef::int("order", 8, &[], 1, 200),
                ParamDef::step_ref("second_input"),
                ParamDef::channel_ref("other_channel"),
            ],
            vec!["n_imfs", "mean_coherence", "spectral_entropy"],
            vec![],
            run_tf_advanced,
        ),
        simple(
            "generator.waveforms",
            "Pulse, oscillator and noise generators",
            Category::Generator,
            "MATLAB diric, gauspuls, gmonopuls, rectpuls, tripuls, pulstran, vco, dsp.NCO, pink/brown/blue/violet noise",
            DataKind::Any,
            DataKind::Samples,
            vec![
                ParamDef::choice(
                    "kind",
                    "gauspuls",
                    &["rectpuls", "pink"],
                    &["gauspuls", "gmonopuls", "rectpuls", "tripuls", "pulstran", "diric", "vco", "nco", "white", "pink", "brown", "blue", "violet"],
                ),
                ParamDef::num("fs", 1000.0, &[], 1.0, 1e6),
                ParamDef::num("duration_s", 2.0, &[], 0.001, 3600.0),
                ParamDef::num("centre_hz", 50.0, &[], 0.001, 1e6),
                ParamDef::num("bandwidth", 0.6, &[], 0.01, 2.0).advanced(),
                ParamDef::num("width_s", 0.1, &[], 1e-6, 100.0),
                ParamDef::num("skew", 0.0, &[], -1.0, 1.0).advanced(),
                ParamDef::num("period_s", 0.5, &[], 1e-6, 100.0),
                ParamDef::int("n", 7, &[], 1, 100).advanced(),
                ParamDef::num("f_low_hz", 10.0, &[], 0.0, 1e6).advanced(),
                ParamDef::num("f_high_hz", 100.0, &[], 0.0, 1e6).advanced(),
                ParamDef::int("seed", 1, &[], 0, 1_000_000).advanced(),
                ParamDef::int("accumulator_bits", 32, &[], 4, 62).advanced(),
                ParamDef::int("phase_bits", 16, &[], 1, 62).advanced(),
                ParamDef::boolean("dither", false, &[]).advanced(),
            ],
            vec![],
            vec![],
            run_waveforms,
        ),
        simple(
            "transform.modulate",
            "Modulate / demodulate (AM, DSB-SC, SSB, FM, PM)",
            Category::Transform,
            "MATLAB modulate, demod",
            DataKind::Samples,
            DataKind::Samples,
            vec![
                ParamDef::choice("method", "am", &["fm"], &["am", "amdsb-sc", "amssb", "fm", "pm"]),
                ParamDef::num("carrier_hz", 100.0, &[], 0.001, 1e6),
                ParamDef::num("deviation", 0.1, &[], 0.0, 10.0),
                ParamDef::boolean("demodulate", false, &[]),
            ],
            vec![],
            vec!["GEN-001"],
            run_modulate,
        ),
        simple(
            "preprocess.rate",
            "Rate conversion (decimate, interp, upsample, downsample, upfirdn, CIC, multistage)",
            Category::Preprocess,
            "MATLAB decimate, interp, upsample, downsample, upfirdn, dsp.CICDecimator, designMultistageDecimator",
            DataKind::Samples,
            DataKind::Samples,
            vec![
                ParamDef::choice(
                    "method",
                    "decimate",
                    &["interp", "upfirdn"],
                    &["decimate", "interp", "upsample", "downsample", "upfirdn", "cic", "multistage"],
                ),
                ParamDef::int("factor", 2, &[4], 1, 1000),
                ParamDef::int("down", 1, &[], 1, 1000).advanced(),
                ParamDef::int("phase", 0, &[], 0, 999).advanced(),
                ParamDef::boolean("fir", false, &[]),
                ParamDef::int("sections", 3, &[], 1, 8).advanced(),
                ParamDef::int("differential_delay", 1, &[], 1, 4).advanced(),
            ],
            vec![],
            vec!["GEN-002"],
            run_rate,
        ),
    ]
}
