//! Fourier, z-domain and related transforms: FFT with phase, DCT, Hilbert (envelope, phase,
//! instantaneous frequency), cepstrum, auto/cross-correlation, convolution, derivative and
//! integral, filter designer (IIR/FIR → pole–zero and frequency response), transfer function
//! H(z) = B(z)/A(z) and the zeros of a signal's own z-transform.

use super::charts::Chart;
use super::{derived_signal, facts_from_channel, matrix_output, multi_output, new_signal, number_list, simple, simple_with_facts};
use crate::{BlockDef, Category, FilterDesign, Matrix, MatrixKind, ParamDef, RunInput, Scalar, StepOutput, Value};
use fiduwave_dsp::fir::{Window, firls, firwin, remez};
use fiduwave_dsp::iir::{FilterKind, IirDesign, design, sosfilt, sosfiltfilt, true_order};
use fiduwave_dsp::spectral::Spectrum;
use fiduwave_dsp::transforms;
use fiduwave_signal_model::{Channel, DataKind, Params, ParamsExt, SignalType, Unit};

fn window_from(p: &Params, key: &str) -> Window {
    Window::parse(p.str_or(key, "hann")).unwrap_or(Window::Hann)
}

fn run_fft(input: &RunInput, p: &Params) -> Result<StepOutput, String> {
    let ch = input.signal()?;
    let win = if p.str_or("window", "hann") == "none" { None } else { Some(window_from(p, "window")) };
    let nfft = p.usize_or("nfft", 0);
    let spec = transforms::fft_spectrum(&ch.data, ch.fs, win, if nfft == 0 { None } else { Some(nfft) }).map_err(|e| e.to_string())?;
    let db = p.bool_or("db", false);
    let least = super::quietest(spec.magnitude.iter().copied().fold(0.0, f64::max).powi(2)).sqrt();
    let power: Vec<f64> = spec.magnitude.iter().map(|m| if db { 20.0 * m.max(least).log10() } else { *m }).collect();
    let nfft_used = (spec.freqs_hz.len().saturating_sub(1)) * 2;
    let out_spec = Spectrum { freqs_hz: spec.freqs_hz.clone(), power, resolution_hz: ch.fs / nfft_used.max(1) as f64, n_segments: 1 };
    let phase = if p.bool_or("unwrap_phase", true) { spec.phase_unwrapped_rad.clone() } else { spec.phase_rad.clone() };
    let mut facts = input.facts.clone();
    facts.kind = DataKind::Spectrum;
    let mut out = StepOutput::new(Value::Spectrum(out_spec), facts);
    out.extra = Some(Value::Waveform { t_s: spec.freqs_hz.clone(), y: phase, unit: Unit::Radian, name: "phase".into() });
    let peak = spec.freqs_hz.iter().zip(&spec.magnitude).skip(1).fold((0.0, 0.0), |b, (f, m)| if *m > b.1 { (*f, *m) } else { b });
    out.scalars.insert("peak_frequency_hz".into(), Scalar::new(peak.0, "Hz", "fft.spectrum.out.peak_frequency_hz"));
    out.scalars.insert("peak_magnitude".into(), Scalar::new(peak.1, ch.unit.symbol(), "fft.spectrum.out.peak_magnitude"));
    out.scalars.insert("dc".into(), Scalar::new(spec.magnitude.first().copied().unwrap_or(0.0), ch.unit.symbol(), "fft.spectrum.out.dc"));
    out.scalars.insert("resolution_hz".into(), Scalar::new(ch.fs / nfft_used.max(1) as f64, "Hz", "fft.spectrum.out.resolution_hz"));
    Ok(out)
}

fn run_dct(input: &RunInput, p: &Params) -> Result<StepOutput, String> {
    let ch = input.signal()?;
    let inverse = p.bool_or("inverse", false);
    let keep = p.usize_or("keep_coefficients", 0);
    let data = if inverse {
        transforms::idct2(&ch.data)
    } else {
        let mut c = transforms::dct2(&ch.data);
        if keep > 0 {
            for v in c.iter_mut().skip(keep) {
                *v = 0.0;
            }
        }
        c
    };
    let mut out = ch.clone();
    out.data = data;
    out.name = format!("{} {}", ch.name, if inverse { "IDCT" } else { "DCT-II" });
    if !inverse {
        out.fs = 1.0;
        out.start_s = 0.0;
    }
    let mut o = new_signal(input, out);
    if !inverse {
        let e: Vec<f64> = o.value.as_signal().map(|c| c.data.iter().map(|v| v * v).collect()).unwrap_or_default();
        let total: f64 = e.iter().sum::<f64>().max(1e-300);
        let mut acc = 0.0;
        let mut k90 = e.len();
        for (i, v) in e.iter().enumerate() {
            acc += v;
            if acc >= 0.9 * total {
                k90 = i + 1;
                break;
            }
        }
        o.scalars.insert("coefficients_for_90pct_energy".into(), Scalar::new(k90 as f64, "", "transform.dct.out.coefficients_for_90pct_energy"));
    }
    Ok(o)
}

fn run_hilbert(input: &RunInput, p: &Params) -> Result<StepOutput, String> {
    let ch = input.signal()?;
    let what = p.str_or("output", "envelope");
    let smooth_s = p.f64_or("smooth_s", 0.0);
    // one analytic signal serves the envelope, the phase, the frequency and the imaginary part
    let analytic = transforms::analytic_signal(&ch.data);
    let (phase, freq) = transforms::phase_frequency_of_analytic(&analytic, ch.fs);
    let env: Vec<f64> = analytic.iter().map(|c| c.norm()).collect();
    let data = match what {
        "phase" => phase.clone(),
        "wrapped_phase" => analytic.iter().map(|c| c.arg()).collect(),
        "frequency" => {
            if smooth_s > 0.0 {
                fiduwave_dsp::smooth::moving_average(&freq, ((smooth_s * ch.fs) as usize).max(1))
            } else {
                freq.clone()
            }
        }
        "analytic_imag" => analytic.iter().map(|c| c.im).collect(),
        _ => {
            if smooth_s > 0.0 {
                fiduwave_dsp::smooth::moving_average(&env, ((smooth_s * ch.fs) as usize).max(1))
            } else {
                env.clone()
            }
        }
    };
    let mut out = derived_signal(input, data, if what == "analytic_imag" { "imaginary part" } else { what })?;
    if let Value::Signal(c) = &mut out.value {
        c.unit = match what {
            "phase" | "wrapped_phase" => Unit::Radian,
            "frequency" => Unit::Hertz,
            _ => ch.unit,
        };
    }
    let valid: Vec<f64> = freq.iter().copied().filter(|v| v.is_finite()).collect();
    out.scalars.insert(
        "mean_instantaneous_frequency_hz".into(),
        Scalar::new(fiduwave_dsp::stats::median(&valid), "Hz", "transform.hilbert.out.mean_instantaneous_frequency_hz"),
    );
    out.scalars.insert("mean_envelope".into(), Scalar::new(fiduwave_dsp::stats::mean(&env), ch.unit.symbol(), "transform.hilbert.out.mean_envelope"));
    if let Some((lo, hi)) = input.facts.band {
        out.scalars.insert("band_ratio".into(), Scalar::new(hi / lo.max(1e-9), "", "transform.hilbert.out.band_ratio"));
    }
    Ok(out)
}

fn run_cepstrum(input: &RunInput, p: &Params) -> Result<StepOutput, String> {
    let ch = input.signal()?;
    let c = transforms::real_cepstrum(&ch.data);
    let qmin = p.f64_or("min_quefrency_s", 0.002);
    let qmax = p.f64_or("max_quefrency_s", 0.02);
    // a period has at least two samples, and a pitch is a peak, not the slope beside the start
    let a = ((qmin * ch.fs) as usize).max(2);
    let b = ((qmax * ch.fs) as usize).min(c.len() / 2).max(a + 1).min(c.len().saturating_sub(1));
    let top = (a..b).filter(|i| c[*i] > c[*i - 1] && c[*i] >= c[*i + 1]).max_by(|i, j| c[*i].total_cmp(&c[*j]));
    let mut out = ch.clone();
    let peak_of = c.clone();
    out.data = c;
    out.name = format!("{} cepstrum", ch.name);
    let mut o = new_signal(input, out);
    let place = top.map_or(f64::NAN, |i| i as f64 / ch.fs);
    o.scalars.insert("peak_quefrency_s".into(), Scalar::new(place, "s", "transform.cepstrum.out.peak_quefrency_s"));
    o.scalars.insert("peak_pitch_hz".into(), Scalar::new(1.0 / place, "Hz", "transform.cepstrum.out.peak_pitch_hz"));
    o.scalars.insert("peak_value".into(), Scalar::new(top.map_or(f64::NAN, |i| peak_of[i]), "", "transform.cepstrum.out.peak_value"));
    Ok(o)
}

fn run_autocorrelation(input: &RunInput, p: &Params) -> Result<StepOutput, String> {
    let ch = input.signal()?;
    let max_lag_s = p.f64_or("max_lag_s", 2.0);
    let max_lag = ((max_lag_s * ch.fs) as usize).max(1).min(ch.len().saturating_sub(2));
    let r = transforms::autocorrelation(&ch.data, max_lag);
    let lags: Vec<f64> = (0..r.len()).map(|i| i as f64 / ch.fs).collect();
    // first peak after the first zero crossing
    let mut first_zero = r.len();
    for i in 1..r.len() {
        if r[i] <= 0.0 {
            first_zero = i;
            break;
        }
    }
    let is_peak = |i: usize| r[i] > 0.0 && r[i] > r[i - 1] && r[i] >= r[i + 1];
    let peak =
        (first_zero.max(2)..r.len().saturating_sub(1)).filter(|i| is_peak(*i)).fold((0usize, 0.0), |b, i| if r[i] > b.1 { (i, r[i]) } else { b });
    let mut facts = input.facts.clone();
    facts.kind = DataKind::Scalars;
    let mut out = StepOutput::new(Value::Waveform { t_s: lags, y: r, unit: Unit::Au, name: "autocorrelation".into() }, facts);
    if peak.0 > 0 {
        out.scalars.insert("first_peak_lag_s".into(), Scalar::new(peak.0 as f64 / ch.fs, "s", "transform.autocorrelation.out.first_peak_lag_s"));
        out.scalars.insert("first_peak_value".into(), Scalar::new(peak.1, "", "transform.autocorrelation.out.first_peak_value"));
        out.scalars.insert("periodicity_hz".into(), Scalar::new(ch.fs / peak.0 as f64, "Hz", "transform.autocorrelation.out.periodicity_hz"));
    }
    Ok(out)
}

fn run_cross_correlation(input: &RunInput, p: &Params) -> Result<StepOutput, String> {
    let ch = input.signal()?;
    let other = input.second_signal(p)?;
    if (other.fs - ch.fs).abs() > 1e-9 {
        return Err(format!("both signals must share the sampling rate ({} vs {} Hz)", ch.fs, other.fs));
    }
    let max_lag_s = p.f64_or("max_lag_s", 1.0);
    let max_lag = ((max_lag_s * ch.fs) as usize).max(1).min(ch.len().min(other.len()).saturating_sub(2));
    let (lags, r) = transforms::cross_correlation(&ch.data, &other.data, max_lag);
    let best = (0..r.len()).max_by(|a, b| r[*a].abs().total_cmp(&r[*b].abs())).unwrap_or(0);
    let t: Vec<f64> = lags.iter().map(|l| *l as f64 / ch.fs).collect();
    let mut facts = input.facts.clone();
    facts.kind = DataKind::Scalars;
    let mut out = StepOutput::new(Value::Waveform { t_s: t, y: r.clone(), unit: Unit::Au, name: "cross-correlation".into() }, facts);
    out.scalars.insert("best_lag_s".into(), Scalar::new(lags[best] as f64 / ch.fs, "s", "transform.cross_correlation.out.best_lag_s"));
    out.scalars.insert("max_correlation".into(), Scalar::new(r[best], "", "transform.cross_correlation.out.max_correlation"));
    Ok(out)
}

fn run_convolve(input: &RunInput, p: &Params) -> Result<StepOutput, String> {
    let ch = input.signal()?;
    let kernel: Vec<f64> = match input.second_signal(p) {
        Ok(o) => o.data,
        Err(_) => number_list(p, "kernel"),
    };
    if kernel.is_empty() {
        return Err("give a kernel: a second input signal or a list of numbers in 'kernel'".into());
    }
    let normalise = p.bool_or("normalise", false);
    let k: Vec<f64> = if normalise {
        let s: f64 = kernel.iter().sum::<f64>();
        if s.abs() > 1e-12 { kernel.iter().map(|v| v / s).collect() } else { kernel.clone() }
    } else {
        kernel.clone()
    };
    let full = transforms::convolve(&ch.data, &k);
    let data = match p.str_or("mode", "same") {
        "full" => full,
        _ => {
            let start = (k.len() - 1) / 2;
            full[start..start + ch.len()].to_vec()
        }
    };
    let mut out = ch.clone();
    out.data = data;
    Ok(new_signal(input, out))
}

fn run_derivative(input: &RunInput, p: &Params) -> Result<StepOutput, String> {
    let ch = input.signal()?;
    let order = p.usize_or("order", 1).clamp(1, 4);
    let mut d = ch.data.clone();
    for _ in 0..order {
        d = transforms::derivative(&d, ch.fs);
    }
    let mut out = derived_signal(input, d, &format!("d{order}/dt{order}"))?;
    if let Value::Signal(c) = &mut out.value {
        c.unit = Unit::Au;
    }
    Ok(out)
}

fn run_integrate(input: &RunInput, p: &Params) -> Result<StepOutput, String> {
    let ch = input.signal()?;
    let remove_mean = p.bool_or("remove_mean_first", true);
    let x = if remove_mean { fiduwave_dsp::detrend_constant(&ch.data) } else { ch.data.clone() };
    let y = transforms::integrate(&x, ch.fs);
    let mut out = derived_signal(input, y, "integral")?;
    if let Value::Signal(c) = &mut out.value {
        c.unit = Unit::Au;
    }
    Ok(out)
}

/// Build the design named by the parameters; returns the filtered data and the design.
fn design_from_params(ch: &Channel, p: &Params) -> Result<(Vec<f64>, FilterDesign), String> {
    let kind = FilterKind::parse(p.str_or("kind", "lowpass")).ok_or("unknown filter kind")?;
    let method = p.str_or("method", "butterworth");
    let order = p.usize_or("order", 4);
    let zero_phase = p.bool_or("zero_phase", true);
    let cutoffs: Vec<f64> = match kind {
        FilterKind::Lowpass => vec![p.f64_or("high_hz", 40.0)],
        FilterKind::Highpass => vec![p.f64_or("low_hz", 0.5)],
        _ => vec![p.f64_or("low_hz", 0.5), p.f64_or("high_hz", 40.0)],
    };
    let fs = ch.fs;
    let is_fir = matches!(method, "fir_window" | "fir_least_squares" | "fir_equiripple");
    if is_fir {
        let numtaps = p.usize_or("numtaps", 101) | 1;
        let nyq = fs / 2.0;
        let trans = p.f64_or("transition_hz", (nyq * 0.05).max(0.1));
        let h = match method {
            "fir_window" => {
                let w = match p.str_or("window", "hamming") {
                    "kaiser" => Window::Kaiser { beta: p.f64_or("kaiser_beta", 5.0) },
                    other => Window::parse(other).unwrap_or(Window::Hamming),
                };
                firwin(numtaps, kind, &cutoffs, w, fs).map_err(|e| e.to_string())?
            }
            _ => {
                // bands and desired from the kind
                let (bands, desired): (Vec<f64>, Vec<f64>) = match kind {
                    FilterKind::Lowpass => (vec![0.0, cutoffs[0], (cutoffs[0] + trans).min(nyq), nyq], vec![1.0, 1.0, 0.0, 0.0]),
                    FilterKind::Highpass => (vec![0.0, (cutoffs[0] - trans).max(0.0), cutoffs[0], nyq], vec![0.0, 0.0, 1.0, 1.0]),
                    FilterKind::Bandpass => (
                        vec![0.0, (cutoffs[0] - trans).max(0.0), cutoffs[0], cutoffs[1], (cutoffs[1] + trans).min(nyq), nyq],
                        vec![0.0, 0.0, 1.0, 1.0, 0.0, 0.0],
                    ),
                    FilterKind::Bandstop => (
                        vec![0.0, cutoffs[0], (cutoffs[0] + trans).min(cutoffs[1]), (cutoffs[1] - trans).max(cutoffs[0]), cutoffs[1], nyq],
                        vec![1.0, 1.0, 0.0, 0.0, 1.0, 1.0],
                    ),
                };
                if method == "fir_least_squares" {
                    firls(numtaps, &bands, &desired, None, fs).map_err(|e| e.to_string())?
                } else {
                    let d: Vec<f64> = desired.chunks(2).map(|c| c[0]).collect();
                    remez(numtaps, &bands, &d, None, fs, 40).map_err(|e| e.to_string())?
                }
            }
        };
        let data = if zero_phase {
            fiduwave_dsp::fir::filter_zero_phase_fir(&h, &ch.data).map_err(|e| e.to_string())?
        } else {
            fiduwave_dsp::fir::lfilter_fir(&h, &ch.data)
        };
        let fd = FilterDesign {
            name: format!("{method} {}", kind.as_str()),
            fs,
            sos: None,
            b: h.clone(),
            a: vec![1.0],
            order: numtaps - 1,
            zero_phase,
            description: format!("{method}, {} taps, {}", numtaps, kind.as_str()),
        };
        return Ok((data, fd));
    }
    let d = IirDesign::from_params(method, p.f64_or("ripple_db", 1.0), p.f64_or("stop_db", 40.0));
    let sos = design(kind, d, order, &cutoffs, fs).map_err(|e| e.to_string())?;
    let data = if zero_phase { sosfiltfilt(&sos, &ch.data).map_err(|e| e.to_string())? } else { sosfilt(&sos, &ch.data) };
    let (b, a) = transforms::sos_to_ba(&sos);
    let fd = FilterDesign {
        name: format!("{} {}", d.name(), kind.as_str()),
        fs,
        sos: Some(sos),
        b,
        a,
        order: true_order(kind, order, zero_phase),
        zero_phase,
        description: format!(
            "order {order} (true order {}), {} {} Hz",
            true_order(kind, order, zero_phase),
            if cutoffs.len() == 1 { "edge at" } else { "edges at" },
            super::list(&cutoffs)
        ),
    };
    Ok((data, fd))
}

fn design_scalars(out: &mut StepOutput, fd: &FilterDesign, block: &str) {
    let fs = fd.fs;
    let n = 512;
    let freqs: Vec<f64> = (0..n).map(|k| k as f64 * fs / (2.0 * n as f64)).collect();
    let resp = fd.response(&freqs);
    let mag: Vec<f64> = resp.iter().map(|c| c.norm()).collect();
    let peak = mag.iter().copied().fold(0.0, f64::max).max(1e-300);
    // −3 dB points relative to the peak gain
    let thr = peak / 2f64.sqrt();
    let mut edges = Vec::new();
    for i in 1..n {
        if (mag[i - 1] - thr) * (mag[i] - thr) < 0.0 {
            edges.push(freqs[i]);
        }
    }
    let (_, poles) = fd.zeros_poles();
    let max_pole = poles.iter().map(|p| p.norm()).fold(0.0, f64::max);
    out.scalars.insert("true_order".into(), Scalar::new(fd.order as f64, "", format!("{block}.out.true_order")));
    out.scalars.insert("max_pole_radius".into(), Scalar::new(max_pole, "", format!("{block}.out.max_pole_radius")));
    out.scalars.insert("stable".into(), Scalar::new(if fd.is_stable() { 1.0 } else { 0.0 }, "", format!("{block}.out.stable")));
    out.scalars.insert("dc_gain".into(), Scalar::new(mag[0], "", format!("{block}.out.dc_gain")));
    if let Some(e) = edges.first() {
        out.scalars.insert("edge_3db_hz".into(), Scalar::new(*e, "Hz", format!("{block}.out.edge_3db_hz")));
    }
    if let Some(e) = edges.get(1) {
        out.scalars.insert("edge2_3db_hz".into(), Scalar::new(*e, "Hz", format!("{block}.out.edge2_3db_hz")));
    }
    let valid: Vec<f64> = fd.group_delay(&freqs).into_iter().filter(|v| v.is_finite()).collect();
    out.scalars.insert(
        "group_delay_median_ms".into(),
        Scalar::new(fiduwave_dsp::stats::median(&valid) / fs * 1000.0, "ms", format!("{block}.out.group_delay_median_ms")),
    );
}

fn run_filter_design(input: &RunInput, p: &Params) -> Result<StepOutput, String> {
    let ch = input.signal()?;
    let (data, fd) = design_from_params(ch, p)?;
    let mut out = derived_signal(input, data, "")?;
    out.facts = guarantee_design(input.facts, p);
    if let Value::Signal(c) = &out.value {
        out.facts = facts_from_channel(&out.facts, c);
    }
    design_scalars(&mut out, &fd, "zdomain.filter_design");
    let desc = fd.description.clone();
    out.extra = Some(Value::Filter(fd));
    Ok(out.with_text(desc))
}

fn guarantee_design(f: &fiduwave_signal_model::SignalFacts, p: &Params) -> fiduwave_signal_model::SignalFacts {
    let mut g = f.clone();
    let kind = FilterKind::parse(p.str_or("kind", "lowpass")).unwrap_or(FilterKind::Lowpass);
    let (cur_low, cur_high) = g.band.unwrap_or((0.0, g.fs / 2.0));
    let (lo, hi) = (p.f64_or("low_hz", 0.5), p.f64_or("high_hz", 40.0));
    g.band = Some(match kind {
        FilterKind::Lowpass => (cur_low, cur_high.min(hi)),
        FilterKind::Highpass => (cur_low.max(lo), cur_high),
        FilterKind::Bandpass => (cur_low.max(lo), cur_high.min(hi)),
        FilterKind::Bandstop => (cur_low, cur_high),
    });
    g.zero_phase = p.bool_or("zero_phase", true);
    g
}

fn run_transfer_function(input: &RunInput, p: &Params) -> Result<StepOutput, String> {
    let ch = input.signal()?;
    let b = number_list(p, "numerator_b");
    let a = number_list(p, "denominator_a");
    if b.is_empty() || a.is_empty() || a[0] == 0.0 {
        return Err("give numerator b and denominator a coefficients (a[0] must not be zero), e.g. b = 1, -1 and a = 1, -0.9".into());
    }
    let a0 = a[0];
    let b: Vec<f64> = b.iter().map(|v| v / a0).collect();
    let a: Vec<f64> = a.iter().map(|v| v / a0).collect();
    // direct form II transposed
    let n = ch.len();
    let order = a.len().max(b.len());
    let mut bb = b.clone();
    bb.resize(order, 0.0);
    let mut aa = a.clone();
    aa.resize(order, 0.0);
    let m = order - 1;
    let mut z = vec![0.0; m.max(1)];
    let mut y = vec![0.0; n];
    for i in 0..n {
        let x = ch.data[i];
        let out = bb[0] * x + if m > 0 { z[0] } else { 0.0 };
        for k in 0..m {
            let next = if k + 1 < m { z[k + 1] } else { 0.0 };
            z[k] = bb[k + 1] * x - aa[k + 1] * out + next;
        }
        y[i] = out;
    }
    let fd = FilterDesign {
        name: "H(z) = B(z)/A(z)".into(),
        fs: ch.fs,
        sos: None,
        b: b.clone(),
        a: a.clone(),
        order: order - 1,
        zero_phase: false,
        description: format!("b = [{}], a = [{}]", super::list(&b), super::list(&a)),
    };
    let mut out = derived_signal(input, y, "")?;
    design_scalars(&mut out, &fd, "zdomain.transfer_function");
    let (zeros, poles) = fd.zeros_poles();
    let mut text = format!("H(z) = ({}) / ({})\n", poly_text(&b), poly_text(&a));
    text.push_str(&format!("zeros: {}\npoles: {}\nstable: {}", fmt_roots(&zeros), fmt_roots(&poles), fd.is_stable()));
    out.extra = Some(Value::Filter(fd));
    Ok(out.with_text(text))
}

/// "1 - 1.618 z^-1 + z^-2"
fn poly_text(c: &[f64]) -> String {
    let mut text = String::new();
    for (k, v) in c.iter().enumerate().filter(|(_, v)| v.abs() > 1e-15) {
        text += match (text.is_empty(), *v < 0.0) {
            (true, true) => "-",
            (true, false) => "",
            (false, true) => " - ",
            (false, false) => " + ",
        };
        let size = format!("{:.4}", v.abs());
        let size = size.trim_end_matches('0').trim_end_matches('.');
        text += &match (k, size) {
            (0, _) => size.to_string(),
            (_, "1") => format!("z^-{k}"),
            _ => format!("{size} z^-{k}"),
        };
    }
    if text.is_empty() { "0".into() } else { text }
}

fn fmt_roots(r: &[fiduwave_dsp::Complex64]) -> String {
    if r.is_empty() {
        return "none".into();
    }
    r.iter()
        .map(|c| format!("{:.4}{}{:.4}j (|z| = {:.4})", c.re, if c.im >= 0.0 { "+" } else { "-" }, c.im.abs(), c.norm()))
        .collect::<Vec<_>>()
        .join(", ")
}

fn run_signal_zeros(input: &RunInput, p: &Params) -> Result<StepOutput, String> {
    let ch = input.signal()?;
    let start = p.f64_or("start_s", 0.0);
    let n = p.usize_or("samples", 32).clamp(2, 128);
    let i0 = ch.index_of(start);
    if i0 + n > ch.len() {
        return Err("the segment runs past the end of the signal".into());
    }
    let seg: Vec<f64> = ch.data[i0..i0 + n].to_vec();
    let zeros = transforms::polynomial_roots(&seg);
    let fd = FilterDesign {
        name: format!("X(z) of {} samples", n),
        fs: ch.fs,
        sos: None,
        b: seg.clone(),
        a: vec![1.0],
        order: n - 1,
        zero_phase: false,
        description: "zeros of the finite-length z-transform X(z) = Σ x[n] z^-n".into(),
    };
    let mut facts = input.facts.clone();
    facts.kind = DataKind::Filter;
    let on_circle = zeros.iter().filter(|z| (z.norm() - 1.0).abs() < 0.02).count();
    let mut out = StepOutput::new(Value::Filter(fd), facts);
    out.scalars.insert("n_zeros".into(), Scalar::new(zeros.len() as f64, "", "zdomain.signal_zeros.out.n_zeros"));
    out.scalars.insert("zeros_on_unit_circle".into(), Scalar::new(on_circle as f64, "", "zdomain.signal_zeros.out.zeros_on_unit_circle"));
    out.scalars.insert(
        "min_phase".into(),
        Scalar::new(if zeros.iter().all(|z| z.norm() <= 1.0 + 1e-9) { 1.0 } else { 0.0 }, "", "zdomain.signal_zeros.out.min_phase"),
    );
    Ok(out.with_text(format!("X(z) = Σ_{{n=0}}^{{{}}} x[n] z^-n\nzeros: {}", n - 1, fmt_roots(&zeros))))
}

fn run_impulse_step(input: &RunInput, p: &Params) -> Result<StepOutput, String> {
    let fd = match input.value {
        Value::Filter(f) => f.clone(),
        other => {
            return Err(format!(
                "this block needs a filter design (from the filter designer's extra output or the transfer-function block), got {}",
                other.summary()
            ));
        }
    };
    let n = p.usize_or("samples", 256).clamp(2, 100000);
    let (imp, step) = match &fd.sos {
        Some(s) => (fiduwave_dsp::iir::impulse_response(s, n), fiduwave_dsp::iir::step_response(s, n)),
        None => {
            let mut x = vec![0.0; n];
            x[0] = 1.0;
            let imp = fiduwave_dsp::fir::lfilter_fir(&fd.b, &x);
            let step: Vec<f64> = imp
                .iter()
                .scan(0.0, |acc, v| {
                    *acc += v;
                    Some(*acc)
                })
                .collect();
            (imp, step)
        }
    };
    let a = Channel::new("impulse response", SignalType::Unknown, Unit::Au, fd.fs, imp);
    let b = Channel::new("step response", SignalType::Unknown, Unit::Au, fd.fs, step);
    let mut out = multi_output(input, vec![a.clone(), b.clone()]);
    // show the part in which something happens
    let peak = a.data.iter().fold(0.0f64, |m, v| m.max(v.abs()));
    let last = a.data.iter().rposition(|v| v.abs() > 0.01 * peak).unwrap_or(0);
    let shown = (last * 5 / 4 + 4).min(a.len());
    let ms: Vec<f64> = (0..shown).map(|i| 1000.0 * i as f64 / fd.fs).collect();
    let draw = |c: &Channel| {
        if shown <= 80 {
            Chart::new("", "time (ms)", "").stem("", &ms, &c.data[..shown])
        } else {
            Chart::new("", "time (ms)", "").line("", &ms, &c.data[..shown])
        }
    };
    draw(&a).panel(2, 1, 1).titled("Impulse response").draw(&mut out);
    draw(&b).panel(2, 1, 2).titled("Step response").draw(&mut out);
    Ok(out)
}

fn run_frequency_response_table(input: &RunInput, p: &Params) -> Result<StepOutput, String> {
    let fd = match input.value {
        Value::Filter(f) => f.clone(),
        other => return Err(format!("this block needs a filter design, got {}", other.summary())),
    };
    let n = p.usize_or("points", 512).clamp(8, 65536);
    let freqs: Vec<f64> = (0..n).map(|k| k as f64 * fd.fs / (2.0 * n as f64)).collect();
    let resp = fd.response(&freqs);
    let mag_db: Vec<f64> = resp.iter().map(|c| 20.0 * c.norm().max(1e-15).log10()).collect();
    let phase: Vec<f64> = transforms::unwrap_phase(&resp.iter().map(|c| c.im.atan2(c.re)).collect::<Vec<_>>());
    let mut m = Matrix::from_rows(MatrixKind::Table, vec![mag_db, phase, fd.group_delay(&freqs)]);
    m.x = freqs;
    m.x_label = "frequency (Hz)".into();
    m.row_labels = vec!["magnitude (dB)".into(), "phase (rad)".into(), "group delay (samples)".into()];
    Ok(matrix_output(input, m))
}

pub fn blocks() -> Vec<BlockDef> {
    vec![
        simple_with_facts(
            "fft.spectrum",
            "FFT (magnitude & phase)",
            Category::Transform,
            "Cooley & Tukey 1965; Oppenheim & Schafer",
            DataKind::Samples,
            DataKind::Spectrum,
            vec![
                ParamDef::choice(
                    "window",
                    "hann",
                    &["hamming", "none"],
                    &["none", "hann", "hamming", "blackman", "blackmanharris", "flattop", "kaiser", "boxcar"],
                ),
                ParamDef::int("nfft", 0, &[], 0, 1 << 24),
                ParamDef::boolean("db", false, &[]),
                ParamDef::boolean("unwrap_phase", true, &[]).advanced(),
            ],
            vec!["peak_frequency_hz", "peak_magnitude", "dc", "resolution_hz"],
            vec![],
            |f, _| {
                let mut g = f.clone();
                g.kind = DataKind::Spectrum;
                g
            },
            run_fft,
        ),
        simple(
            "transform.dct",
            "Discrete cosine transform",
            Category::Transform,
            "Ahmed, Natarajan & Rao 1974",
            DataKind::Samples,
            DataKind::Samples,
            vec![ParamDef::boolean("inverse", false, &[]), ParamDef::int("keep_coefficients", 0, &[], 0, 1 << 24)],
            vec!["coefficients_for_90pct_energy"],
            vec![],
            run_dct,
        ),
        simple(
            "transform.hilbert",
            "Hilbert: envelope / phase / frequency",
            Category::Transform,
            "Gabor 1946; Marple 1999",
            DataKind::Samples,
            DataKind::Samples,
            vec![
                ParamDef::choice("output", "envelope", &[], &["envelope", "phase", "wrapped_phase", "frequency", "analytic_imag"]),
                ParamDef::num("smooth_s", 0.0, &[], 0.0, 100.0),
            ],
            vec!["mean_instantaneous_frequency_hz", "mean_envelope", "band_ratio"],
            vec!["GEN-009"],
            run_hilbert,
        ),
        simple(
            "transform.cepstrum",
            "Real cepstrum",
            Category::Transform,
            "Bogert, Healy & Tukey 1963",
            DataKind::Samples,
            DataKind::Samples,
            vec![ParamDef::num("min_quefrency_s", 0.002, &[], 0.0, 10.0), ParamDef::num("max_quefrency_s", 0.02, &[], 0.0, 10.0)],
            vec!["peak_quefrency_s", "peak_pitch_hz", "peak_value"],
            vec![],
            run_cepstrum,
        ),
        simple(
            "transform.autocorrelation",
            "Autocorrelation",
            Category::Transform,
            "none",
            DataKind::Samples,
            DataKind::Scalars,
            vec![ParamDef::num("max_lag_s", 2.0, &[], 0.001, 1e5)],
            vec!["first_peak_lag_s", "first_peak_value", "periodicity_hz"],
            vec![],
            run_autocorrelation,
        ),
        simple(
            "transform.cross_correlation",
            "Cross-correlation",
            Category::Transform,
            "none",
            DataKind::Samples,
            DataKind::Scalars,
            vec![ParamDef::step_ref("second_input"), ParamDef::channel_ref("other_channel"), ParamDef::num("max_lag_s", 1.0, &[], 0.001, 1e5)],
            vec!["best_lag_s", "max_correlation"],
            vec![],
            run_cross_correlation,
        ),
        simple(
            "transform.convolve",
            "Convolution",
            Category::Transform,
            "none",
            DataKind::Samples,
            DataKind::Samples,
            vec![
                ParamDef::text("kernel", "1, 2, 1"),
                ParamDef::step_ref("second_input"),
                ParamDef::boolean("normalise", true, &[]),
                ParamDef::choice("mode", "same", &[], &["same", "full"]).advanced(),
            ],
            vec![],
            vec![],
            run_convolve,
        ),
        simple(
            "transform.derivative",
            "Derivative",
            Category::Transform,
            "none",
            DataKind::Samples,
            DataKind::Samples,
            vec![ParamDef::int("order", 1, &[], 1, 4)],
            vec![],
            vec![],
            run_derivative,
        ),
        simple(
            "transform.integrate",
            "Integral (cumulative)",
            Category::Transform,
            "none",
            DataKind::Samples,
            DataKind::Samples,
            vec![ParamDef::boolean("remove_mean_first", true, &[])],
            vec![],
            vec![],
            run_integrate,
        ),
        simple_with_facts(
            "zdomain.filter_design",
            "Filter designer (IIR & FIR)",
            Category::Transform,
            "Oppenheim & Schafer; Parks & McClellan 1972; Orfanidis (elliptic)",
            DataKind::Samples,
            DataKind::Samples,
            vec![
                ParamDef::choice(
                    "method",
                    "butterworth",
                    &["chebyshev1", "elliptic"],
                    &["butterworth", "chebyshev1", "chebyshev2", "elliptic", "bessel", "fir_window", "fir_least_squares", "fir_equiripple"],
                ),
                ParamDef::choice("kind", "lowpass", &[], &["lowpass", "highpass", "bandpass", "bandstop"]),
                ParamDef::num("low_hz", 0.5, &[], 0.0001, 1e6),
                ParamDef::num("high_hz", 40.0, &[], 0.0001, 1e6),
                ParamDef::int("order", 4, &[2, 6], 1, 25),
                ParamDef::boolean("zero_phase", true, &[]),
                ParamDef::num("ripple_db", 1.0, &[], 0.01, 20.0).advanced(),
                ParamDef::num("stop_db", 40.0, &[], 5.0, 150.0).advanced(),
                ParamDef::int("numtaps", 101, &[], 3, 4001).advanced(),
                ParamDef::choice("window", "hamming", &[], &["hamming", "hann", "blackman", "blackmanharris", "kaiser", "boxcar"]).advanced(),
                ParamDef::num("kaiser_beta", 5.0, &[], 0.0, 30.0).advanced(),
                ParamDef::num("transition_hz", 2.0, &[], 0.001, 1e5).advanced(),
            ],
            vec!["true_order", "max_pole_radius", "stable", "dc_gain", "edge_3db_hz", "edge2_3db_hz", "group_delay_median_ms"],
            vec!["GEN-001", "GEN-003", "GEN-005", "GEN-006"],
            guarantee_design,
            run_filter_design,
        ),
        simple(
            "zdomain.transfer_function",
            "Transfer function H(z) = B(z)/A(z)",
            Category::Transform,
            "Oppenheim & Schafer",
            DataKind::Samples,
            DataKind::Samples,
            vec![ParamDef::text("numerator_b", "1, -1"), ParamDef::text("denominator_a", "1, -0.9")],
            vec!["true_order", "max_pole_radius", "stable", "dc_gain", "edge_3db_hz", "edge2_3db_hz", "group_delay_median_ms"],
            vec![],
            run_transfer_function,
        ),
        simple_with_facts(
            "zdomain.signal_zeros",
            "Zeros of a signal's z-transform",
            Category::Transform,
            "Oppenheim & Schafer (z-transform of finite sequences)",
            DataKind::Samples,
            DataKind::Filter,
            vec![ParamDef::num("start_s", 0.0, &[], 0.0, 1e7), ParamDef::int("samples", 32, &[16, 64], 2, 128)],
            vec!["n_zeros", "zeros_on_unit_circle", "min_phase"],
            vec![],
            |f, _| {
                let mut g = f.clone();
                g.kind = DataKind::Filter;
                g
            },
            run_signal_zeros,
        ),
        simple_with_facts(
            "zdomain.impulse_step",
            "Impulse & step response",
            Category::Transform,
            "none",
            DataKind::Filter,
            DataKind::Multi,
            vec![ParamDef::int("samples", 256, &[], 2, 100000)],
            vec![],
            vec![],
            |f, _| {
                let mut g = f.clone();
                g.kind = DataKind::Multi;
                g
            },
            run_impulse_step,
        ),
        simple_with_facts(
            "zdomain.response_table",
            "Frequency response table",
            Category::Transform,
            "none",
            DataKind::Filter,
            DataKind::Matrix,
            vec![ParamDef::int("points", 512, &[], 8, 65536)],
            vec![],
            vec![],
            |f, _| {
                let mut g = f.clone();
                g.kind = DataKind::Matrix;
                g
            },
            run_frequency_response_table,
        ),
    ]
}
