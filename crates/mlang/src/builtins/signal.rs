//! Signal processing: transforms, filter design and application, spectra, resampling,
//! interpolation, correlation, peaks, measurements, wavelets, decomposition, windows and test
//! waveforms. Every function calls the Fiduwave engine (`dsp-core`).

use super::{Builtin, arg_f64, arg_mat, arg_str, arg_usize, arg_vec, need, opt_f64, opt_str, opt_usize, options, ret, ret_num};
use crate::error::{MlError, MlResult};
use crate::interp::Interp;
use crate::reg;
use crate::value::{Cell, Matrix, Value};
use fiduwave_dsp::fir::Window;
use fiduwave_dsp::iir::{FilterKind, IirDesign, Sos};
use fiduwave_dsp::numerics::MovingStat;
use fiduwave_dsp::{Complex64, iir, spectral, transforms};

fn complex_matrix_from(v: &[Complex64], rows: usize, cols: usize) -> Matrix {
    Matrix::new_complex(rows, cols, v.iter().map(|c| c.re).collect(), v.iter().map(|c| c.im).collect())
}

fn to_complex_vec(m: &Matrix) -> Vec<Complex64> {
    (0..m.numel()).map(|k| Complex64::new(m.re[k], m.at_im(k))).collect()
}

/// Apply a vector function to each column of a matrix (or to a vector), keeping orientation.
fn per_column(m: &Matrix, f: impl Fn(&[f64]) -> MlResult<Vec<f64>>) -> MlResult<Matrix> {
    if m.rows == 1 || m.cols == 1 {
        let out = f(&m.re)?;
        return Ok(if m.rows == 1 { Matrix::row(out) } else { Matrix::col(out) });
    }
    let mut cols = Vec::with_capacity(m.cols);
    for j in 0..m.cols {
        cols.push(f(&m.column(j))?);
    }
    let rows = cols.first().map(|c| c.len()).unwrap_or(0);
    let mut out = Matrix::zeros(rows, m.cols);
    for (j, c) in cols.iter().enumerate() {
        for (i, v) in c.iter().enumerate().take(rows) {
            out.set(i, j, *v);
        }
    }
    Ok(out)
}

fn fft_of(x: &[Complex64], inverse: bool) -> Vec<Complex64> {
    let mut buf = x.to_vec();
    if buf.is_empty() {
        return buf;
    }
    let mut planner = rustfft::FftPlanner::<f64>::new();
    let fft = if inverse { planner.plan_fft_inverse(buf.len()) } else { planner.plan_fft_forward(buf.len()) };
    fft.process(&mut buf);
    if inverse {
        let n = buf.len() as f64;
        for v in buf.iter_mut() {
            *v /= n;
        }
    }
    buf
}

fn fft_fn(_: &mut Interp, args: Vec<Value>, _n: usize, inverse: bool) -> MlResult<Vec<Value>> {
    let name = if inverse { "ifft" } else { "fft" };
    let m = arg_mat(&args, 0, name)?;
    let n = match args.get(1) {
        Some(Value::Num(e)) if e.numel() == 0 => None,
        Some(v) => Some(v.to_usize()?),
        None => None,
    };
    let dim = opt_usize(&args, 2, if m.rows == 1 { 2 } else { 1 })?;
    let transform = |v: Vec<Complex64>| -> Vec<Complex64> {
        let mut v = v;
        if let Some(n) = n {
            v.resize(n, Complex64::new(0.0, 0.0));
        }
        fft_of(&v, inverse)
    };
    if m.rows == 1 || m.cols == 1 {
        let out = transform(to_complex_vec(&m));
        let len = out.len();
        let res = if m.rows == 1 && dim != 1 { complex_matrix_from(&out, 1, len) } else { complex_matrix_from(&out, len, 1) };
        return ret(Value::Num(res));
    }
    // columns
    let mut cols: Vec<Vec<Complex64>> = Vec::new();
    for j in 0..m.cols {
        let col: Vec<Complex64> = (0..m.rows).map(|i| Complex64::new(m.get(i, j), m.get_im(i, j))).collect();
        cols.push(transform(col));
    }
    let rows = cols.first().map(|c| c.len()).unwrap_or(0);
    let mut re = vec![0.0; rows * m.cols];
    let mut im = vec![0.0; rows * m.cols];
    for (j, c) in cols.iter().enumerate() {
        for (i, v) in c.iter().enumerate() {
            re[j * rows + i] = v.re;
            im[j * rows + i] = v.im;
        }
    }
    ret(Value::Num(Matrix::new_complex(rows, m.cols, re, im)))
}

fn shift_fn(args: &[Value], inverse: bool) -> MlResult<Vec<Value>> {
    let m = arg_mat(args, 0, "fftshift")?;
    let n = m.numel();
    if n == 0 {
        return ret(Value::Num(m));
    }
    let k = if inverse { n.div_ceil(2) } else { n / 2 };
    let shift = |v: &[f64]| -> Vec<f64> {
        let mut out = v.to_vec();
        out.rotate_right(if inverse { n - k } else { k });
        out
    };
    let mut out = Matrix { rows: m.rows, cols: m.cols, re: shift(&m.re), im: m.im.as_ref().map(|im| shift(im)), logical: false, int_class: None };
    out = out.simplified();
    let _ = inverse;
    ret(Value::Num(out))
}

fn parse_kind(s: Option<String>, n_cut: usize) -> MlResult<FilterKind> {
    match s.as_deref().map(|t| t.to_ascii_lowercase()) {
        None => Ok(if n_cut == 2 { FilterKind::Bandpass } else { FilterKind::Lowpass }),
        Some(ref t) if t == "low" || t == "lowpass" => Ok(FilterKind::Lowpass),
        Some(ref t) if t == "high" || t == "highpass" => Ok(FilterKind::Highpass),
        Some(ref t) if t == "bandpass" || t == "pass" => Ok(FilterKind::Bandpass),
        Some(ref t) if t == "stop" || t == "bandstop" || t == "notch" => Ok(FilterKind::Bandstop),
        Some(t) => Err(MlError::new("MATLAB:badFilterType", format!("Unknown filter type '{t}'; use 'low', 'high', 'bandpass' or 'stop'."))),
    }
}

/// `[b, a] = design(...)` or `[z, p, k]` with three outputs, or `sos` with the 'sos' flag.
fn iir_outputs(sos: Sos, nargout: usize, want_sos: bool) -> MlResult<Vec<Value>> {
    if want_sos {
        return ret(Value::Num(sos_to_matrix(&sos)));
    }
    if nargout >= 3 {
        let (z, p) = transforms::sos_zeros_poles(&sos);
        let (b, _) = transforms::sos_to_ba(&sos);
        let k = b.first().copied().unwrap_or(1.0);
        return Ok(vec![Value::Num(complex_matrix_from(&z, z.len(), 1)), Value::Num(complex_matrix_from(&p, p.len(), 1)), Value::scalar(k)]);
    }
    let (b, a) = transforms::sos_to_ba(&sos);
    Ok(vec![Value::row(b), Value::row(a)])
}

fn sos_to_matrix(sos: &Sos) -> Matrix {
    Matrix::from_rows(&sos.sections.iter().map(|s| s.to_vec()).collect::<Vec<_>>())
}

/// Sections from zeros and poles: with one output the gain sits in the first section, with two it
/// is returned on its own, as MATLAB does.
fn sos_outputs(mut zpk: fiduwave_dsp::iir::Zpk, nargout: usize) -> MlResult<Vec<Value>> {
    if nargout < 2 {
        return Ok(vec![Value::Num(sos_to_matrix(&iir::zpk2sos(&zpk)?))]);
    }
    let gain = std::mem::replace(&mut zpk.k, 1.0);
    Ok(vec![Value::Num(sos_to_matrix(&iir::zpk2sos(&zpk)?)), Value::scalar(gain)])
}

/// Scale the first section by an optional gain argument.
fn with_gain(mut sos: Sos, gain: Option<&Value>) -> MlResult<Sos> {
    if let (Some(g), Some(first)) = (gain, sos.sections.first_mut()) {
        let g: f64 = g.to_vec()?.iter().product();
        first[..3].iter_mut().for_each(|b| *b *= g);
    }
    Ok(sos)
}

fn matrix_to_sos(m: &Matrix) -> MlResult<Sos> {
    if m.cols != 6 {
        return Err(MlError::new("MATLAB:sos", "A second-order-section matrix has six columns [b0 b1 b2 a0 a1 a2]."));
    }
    Ok(Sos { sections: m.to_rows().iter().map(|r| [r[0], r[1], r[2], r[3], r[4], r[5]]).collect() })
}

fn iir_design(args: &[Value], nargout: usize, design: &str) -> MlResult<Vec<Value>> {
    need(args, 2, design)?;
    let order = arg_usize(args, 0, design)?;
    let (ripple, stop, wn_idx) = match design {
        "cheby1" => (arg_f64(args, 1, design)?, 0.0, 2),
        "cheby2" => (0.0, arg_f64(args, 1, design)?, 2),
        "ellip" => (arg_f64(args, 1, design)?, arg_f64(args, 2, design)?, 3),
        _ => (0.0, 0.0, 1),
    };
    let wn = arg_vec(args, wn_idx, design)?;
    let mut kind_text = opt_str(args, wn_idx + 1);
    let want_sos = args.iter().any(|a| matches!(a, Value::Str(s) if s.eq_ignore_ascii_case("sos")));
    if kind_text.as_deref().map(|s| s.eq_ignore_ascii_case("sos")).unwrap_or(false) {
        kind_text = None;
    }
    let kind = parse_kind(kind_text, wn.len())?;
    if wn.iter().any(|w| *w <= 0.0 || *w >= 1.0) {
        return Err(MlError::new(
            "MATLAB:badCutoff",
            format!("{design}: cutoff frequencies must be between 0 and 1 (a fraction of the Nyquist frequency)."),
        ));
    }
    let d = match design {
        "cheby1" => IirDesign::Chebyshev1 { ripple_db: ripple },
        "cheby2" => IirDesign::Chebyshev2 { stop_db: stop },
        "ellip" => IirDesign::Elliptic { ripple_db: ripple, stop_db: stop },
        "besself" => IirDesign::Bessel,
        _ => IirDesign::Butterworth,
    };
    // normalised frequencies: fs = 2 makes the Nyquist frequency 1
    let sos = iir::design(kind, d, order, &wn, 2.0)?;
    iir_outputs(sos, nargout, want_sos)
}

fn ba_from_args(args: &[Value], name: &str) -> MlResult<(Vec<f64>, Vec<f64>)> {
    let b = arg_vec(args, 0, name)?;
    let a = arg_vec(args, 1, name)?;
    if a.is_empty() || a[0] == 0.0 {
        return Err(MlError::new("MATLAB:filter:firstElementA", format!("{name}: the first denominator coefficient must be non-zero.")));
    }
    Ok((b, a))
}

fn filter_fn(_: &mut Interp, args: Vec<Value>, _n: usize) -> MlResult<Vec<Value>> {
    need(&args, 3, "filter")?;
    let (b, a) = ba_from_args(&args, "filter")?;
    let x = arg_mat(&args, 2, "filter")?;
    let out = per_column(&x, |v| Ok(transforms::lfilter_ba(&b, &a, v)))?;
    ret(Value::Num(out))
}

fn filtfilt_fn(_: &mut Interp, args: Vec<Value>, _n: usize) -> MlResult<Vec<Value>> {
    need(&args, 3, "filtfilt")?;
    let x = arg_mat(&args, 2, "filtfilt")?;
    let sos = if args[0].size().1 == 6 && args[1].numel() <= 1 {
        // filtfilt(sos, g, x)
        with_gain(matrix_to_sos(&arg_mat(&args, 0, "filtfilt")?)?, args.get(1).filter(|g| g.numel() == 1))?
    } else {
        let (b, a) = ba_from_args(&args, "filtfilt")?;
        if a.len() == 1 {
            let out = per_column(&x, |v| Ok(fiduwave_dsp::fir::filter_zero_phase_fir(&b.iter().map(|c| c / a[0]).collect::<Vec<_>>(), v)?))?;
            return ret(Value::Num(out));
        }
        // MATLAB filters (b, a) directly with steady-state initial conditions; no root finding
        let out = per_column(&x, |v| Ok(transforms::filtfilt_ba(&b, &a, v)?))?;
        return ret(Value::Num(out));
    };
    let out = per_column(&x, |v| Ok(iir::sosfiltfilt(&sos, v)?))?;
    ret(Value::Num(out))
}

fn window_from(name: &str, n: usize, param: Option<f64>) -> MlResult<Vec<f64>> {
    let w = match name {
        "hamming" => Window::Hamming,
        "hann" | "hanning" => Window::Hann,
        "blackman" => Window::Blackman,
        "kaiser" => Window::Kaiser { beta: param.unwrap_or(0.5) },
        "rectwin" | "boxcar" | "rect" => Window::Boxcar,
        "blackmanharris" => Window::BlackmanHarris,
        "nuttallwin" | "nuttall" => Window::Nuttall,
        "flattopwin" | "flattop" => Window::FlatTop,
        "bartlett" => Window::Bartlett,
        "tukeywin" | "tukey" => Window::Tukey { alpha: param.unwrap_or(0.5) },
        "gausswin" | "gaussian" => Window::Gaussian { std: (n as f64 - 1.0) / (2.0 * param.unwrap_or(2.5)) },
        "bohmanwin" | "bohman" => Window::Bohman,
        "parzenwin" | "parzen" => Window::Parzen,
        "chebwin" | "chebyshev" => Window::Chebyshev { at_db: param.unwrap_or(100.0) },
        "barthannwin" | "barthann" => Window::BartHann,
        "triang" => Window::Triang,
        other => return Err(MlError::new("MATLAB:window", format!("Unknown window '{other}'."))),
    };
    Ok(fiduwave_dsp::fir::window_symmetric(w, n))
}

/// A window argument: a vector (used as is) or a scalar length (Hamming by default).
fn window_arg(args: &[Value], i: usize, default_len: usize) -> (Vec<f64>, usize) {
    match args.get(i) {
        Some(Value::Num(m)) if m.numel() > 1 => (m.re.clone(), m.numel()),
        Some(Value::Num(m)) if m.numel() == 1 => {
            let n = m.re[0].max(2.0) as usize;
            (fiduwave_dsp::fir::window_symmetric(Window::Hamming, n), n)
        }
        _ => (fiduwave_dsp::fir::window_symmetric(Window::Hamming, default_len), default_len),
    }
}

/// MATLAB's default segment length: the longest segments that give at most eight segments
/// with 50 percent overlap, which is floor(N / 4.5).
fn matlab_segment_len(n: usize) -> usize {
    ((n as f64 / 4.5).floor() as usize).max(2)
}

/// MATLAB's default FFT length for Welch estimates: max(256, next power of two above the segment).
fn matlab_nfft(nperseg: usize) -> usize {
    nperseg.next_power_of_two().max(256)
}

fn pwelch_fn(interp: &mut Interp, args: Vec<Value>, nargout: usize) -> MlResult<Vec<Value>> {
    need(&args, 1, "pwelch")?;
    let x = arg_vec(&args, 0, "pwelch")?;
    let n = x.len();
    let default_len = matlab_segment_len(n);
    let (win, nperseg) = window_arg(&args, 1, default_len);
    let window_kind = if args.get(1).map(|v| v.numel() > 1).unwrap_or(false) { detect_window(&win) } else { Window::Hamming };
    let noverlap = match args.get(2) {
        Some(Value::Num(m)) if m.numel() == 1 => Some(m.re[0] as usize),
        _ => None,
    };
    let nfft = match args.get(3) {
        Some(Value::Num(m)) if m.numel() == 1 => Some(m.re[0] as usize),
        _ => Some(matlab_nfft(nperseg.min(n))),
    };
    let fs = opt_f64(&args, 4, 2.0 * std::f64::consts::PI)?;
    let spec = spectral::welch(&x, fs, window_kind, nperseg.min(n), noverlap, nfft, spectral::Detrend::None, spectral::Scaling::Density)?;
    if nargout == 0 {
        let db: Vec<f64> = spec.power.iter().map(|p| 10.0 * p.max(1e-300).log10()).collect();
        super::plotting::quick_plot(
            interp,
            spec.freqs_hz.clone(),
            db,
            "Frequency (Hz)",
            "Power/frequency (dB/Hz)",
            "Welch Power Spectral Density Estimate",
        );
        return Ok(Vec::new());
    }
    Ok(vec![Value::col(spec.power), Value::col(spec.freqs_hz)])
}

fn detect_window(w: &[f64]) -> Window {
    let n = w.len();
    if n < 3 {
        return Window::Boxcar;
    }
    let first = w[0];
    if first.abs() < 1e-9 {
        Window::Hann
    } else if (first - 0.08).abs() < 0.01 {
        Window::Hamming
    } else if (first - 1.0).abs() < 1e-9 {
        Window::Boxcar
    } else {
        Window::Hamming
    }
}

fn periodogram_fn(interp: &mut Interp, args: Vec<Value>, nargout: usize) -> MlResult<Vec<Value>> {
    need(&args, 1, "periodogram")?;
    let x = arg_vec(&args, 0, "periodogram")?;
    let fs = opt_f64(&args, 3, 2.0 * std::f64::consts::PI)?;
    let spec = spectral::periodogram(&x, fs, spectral::Detrend::None, spectral::Scaling::Density)?;
    if nargout == 0 {
        let db: Vec<f64> = spec.power.iter().map(|p| 10.0 * p.max(1e-300).log10()).collect();
        super::plotting::quick_plot(
            interp,
            spec.freqs_hz.clone(),
            db,
            "Frequency (Hz)",
            "Power/frequency (dB/Hz)",
            "Periodogram Power Spectral Density Estimate",
        );
        return Ok(Vec::new());
    }
    Ok(vec![Value::col(spec.power), Value::col(spec.freqs_hz)])
}

fn spectrogram_fn(interp: &mut Interp, args: Vec<Value>, nargout: usize) -> MlResult<Vec<Value>> {
    need(&args, 1, "spectrogram")?;
    let x = arg_vec(&args, 0, "spectrogram")?;
    let n = x.len();
    let default_len = matlab_segment_len(n);
    let (win, nperseg) = window_arg(&args, 1, default_len);
    let window_kind = if args.get(1).map(|v| v.numel() > 1).unwrap_or(false) { detect_window(&win) } else { Window::Hamming };
    let noverlap = match args.get(2) {
        Some(Value::Num(m)) if m.numel() == 1 => m.re[0] as usize,
        _ => nperseg / 2,
    };
    let fs = opt_f64(&args, 4, 2.0 * std::f64::consts::PI)?;
    let (freqs, times, frames) = fiduwave_dsp::psd::stft(&x, fs, window_kind, nperseg.min(n), noverlap.min(nperseg.saturating_sub(1)))?;
    let (nf, nt) = (freqs.len(), times.len());
    let mut re = vec![0.0; nf * nt];
    let mut im = vec![0.0; nf * nt];
    for (t, frame) in frames.iter().enumerate() {
        for (f, c) in frame.iter().enumerate().take(nf) {
            re[t * nf + f] = c.re;
            im[t * nf + f] = c.im;
        }
    }
    if nargout == 0 {
        let power: Vec<f64> = (0..nf * nt).map(|k| 10.0 * (re[k] * re[k] + im[k] * im[k]).max(1e-300).log10()).collect();
        // row-major rows = freqs for the image
        let mut rm = vec![0.0; nf * nt];
        for t in 0..nt {
            for f in 0..nf {
                rm[f * nt + t] = power[t * nf + f];
            }
        }
        super::plotting::quick_image(interp, rm, nf, nt, times, freqs, "Time (s)", "Frequency (Hz)", "Spectrogram (dB)");
        return Ok(Vec::new());
    }
    let s = Matrix::new_complex(nf, nt, re, im);
    Ok(vec![Value::Num(s), Value::col(freqs), Value::row(times)])
}

fn freqz_fn(interp: &mut Interp, args: Vec<Value>, nargout: usize) -> MlResult<Vec<Value>> {
    need(&args, 1, "freqz")?;
    let (b, a) =
        if args.len() >= 2 && !matches!(args[1], Value::Str(_)) { ba_from_args(&args, "freqz")? } else { (arg_vec(&args, 0, "freqz")?, vec![1.0]) };
    // freqz(b, a, n) or freqz(b, a, f, fs)
    let (w, h, fs_given) = match (args.get(2), args.get(3)) {
        (Some(f), Some(fs)) if f.numel() > 1 => {
            let fs = fs.to_f64()?;
            let f = f.to_vec()?;
            let h = transforms::freqz_ba(&b, &a, &f, fs);
            (f, h, Some(fs))
        }
        (Some(n), fs) => {
            let n = n.to_usize().unwrap_or(512).max(2);
            match fs {
                Some(fs) => {
                    let fs = fs.to_f64()?;
                    let f: Vec<f64> = (0..n).map(|k| k as f64 * fs / 2.0 / n as f64).collect();
                    let h = transforms::freqz_ba(&b, &a, &f, fs);
                    (f, h, Some(fs))
                }
                None => {
                    let w: Vec<f64> = (0..n).map(|k| std::f64::consts::PI * k as f64 / n as f64).collect();
                    let f: Vec<f64> = w.iter().map(|x| x / std::f64::consts::PI).collect();
                    let h = transforms::freqz_ba(&b, &a, &f, 2.0);
                    (w, h, None)
                }
            }
        }
        _ => {
            let n = 512;
            let w: Vec<f64> = (0..n).map(|k| std::f64::consts::PI * k as f64 / n as f64).collect();
            let f: Vec<f64> = w.iter().map(|x| x / std::f64::consts::PI).collect();
            let h = transforms::freqz_ba(&b, &a, &f, 2.0);
            (w, h, None)
        }
    };
    if nargout == 0 {
        let mag: Vec<f64> = h.iter().map(|c| 20.0 * c.norm().max(1e-300).log10()).collect();
        let phase: Vec<f64> = transforms::unwrap_phase(&h.iter().map(|c| c.arg()).collect::<Vec<_>>()).iter().map(|p| p.to_degrees()).collect();
        let xlabel = if fs_given.is_some() { "Frequency (Hz)" } else { "Normalized Frequency (x pi rad/sample)" };
        let xs: Vec<f64> = if fs_given.is_some() { w.clone() } else { w.iter().map(|x| x / std::f64::consts::PI).collect() };
        super::plotting::quick_subplots(
            interp,
            vec![
                (xs.clone(), mag, xlabel.to_string(), "Magnitude (dB)".to_string(), String::new()),
                (xs, phase, xlabel.to_string(), "Phase (degrees)".to_string(), String::new()),
            ],
        );
        return Ok(Vec::new());
    }
    Ok(vec![Value::Num(complex_matrix_from(&h, h.len(), 1)), Value::col(w)])
}

fn impz_fn(_: &mut Interp, args: Vec<Value>, nargout: usize) -> MlResult<Vec<Value>> {
    need(&args, 1, "impz")?;
    let (b, a) = if args.len() >= 2 { ba_from_args(&args, "impz")? } else { (arg_vec(&args, 0, "impz")?, vec![1.0]) };
    let n = opt_usize(&args, 2, 0)?;
    let n = if n == 0 { (b.len().max(a.len()) * 20).clamp(32, 4096) } else { n };
    let mut delta = vec![0.0; n];
    delta[0] = 1.0;
    let h = transforms::lfilter_ba(&b, &a, &delta);
    let mut out = vec![Value::col(h)];
    if nargout >= 2 {
        out.push(Value::col((0..n).map(|k| k as f64).collect()));
    }
    Ok(out)
}

fn stepz_fn(_: &mut Interp, args: Vec<Value>, nargout: usize) -> MlResult<Vec<Value>> {
    need(&args, 1, "stepz")?;
    let (b, a) = if args.len() >= 2 { ba_from_args(&args, "stepz")? } else { (arg_vec(&args, 0, "stepz")?, vec![1.0]) };
    let n = opt_usize(&args, 2, 0)?;
    let n = if n == 0 { (b.len().max(a.len()) * 20).clamp(32, 4096) } else { n };
    let step = vec![1.0; n];
    let s = transforms::lfilter_ba(&b, &a, &step);
    let mut out = vec![Value::col(s)];
    if nargout >= 2 {
        out.push(Value::col((0..n).map(|k| k as f64).collect()));
    }
    Ok(out)
}

/// Shared frequency grid for grpdelay and phasez: returns (x axis values, frequencies in Hz, fs used, fs given).
fn response_grid(args: &[Value], default_n: usize) -> MlResult<(Vec<f64>, Vec<f64>, f64, bool)> {
    let n = match args.get(2) {
        Some(v) if v.numel() == 1 => v.to_usize()?.max(2),
        _ => default_n,
    };
    match args.get(3) {
        Some(fs) => {
            let fs = fs.to_f64()?;
            let f: Vec<f64> = (0..n).map(|k| k as f64 * fs / 2.0 / n as f64).collect();
            Ok((f.clone(), f, fs, true))
        }
        None => {
            let w: Vec<f64> = (0..n).map(|k| std::f64::consts::PI * k as f64 / n as f64).collect();
            let f: Vec<f64> = w.iter().map(|x| x / std::f64::consts::PI).collect();
            Ok((w, f, 2.0, false))
        }
    }
}

fn grpdelay_fn(interp: &mut Interp, args: Vec<Value>, nargout: usize) -> MlResult<Vec<Value>> {
    need(&args, 1, "grpdelay")?;
    let (b, a) = if args.len() >= 2 { ba_from_args(&args, "grpdelay")? } else { (arg_vec(&args, 0, "grpdelay")?, vec![1.0]) };
    let (w, f, fs, fs_given) = response_grid(&args, 512)?;
    let gd = transforms::group_delay_ba(&b, &a, &f, fs);
    if nargout == 0 {
        let xlabel = if fs_given { "Frequency (Hz)" } else { "Normalized Frequency (x pi rad/sample)" };
        let xs: Vec<f64> = if fs_given { w } else { w.iter().map(|x| x / std::f64::consts::PI).collect() };
        super::plotting::quick_plot(interp, xs, gd, xlabel, "Group delay (samples)", "");
        return Ok(Vec::new());
    }
    Ok(vec![Value::col(gd), Value::col(w)])
}

fn phasez_fn(interp: &mut Interp, args: Vec<Value>, nargout: usize) -> MlResult<Vec<Value>> {
    need(&args, 1, "phasez")?;
    let (b, a) = if args.len() >= 2 { ba_from_args(&args, "phasez")? } else { (arg_vec(&args, 0, "phasez")?, vec![1.0]) };
    let (w, f, fs, fs_given) = response_grid(&args, 512)?;
    let h = transforms::freqz_ba(&b, &a, &f, fs);
    let phase = transforms::unwrap_phase(&h.iter().map(|c| c.arg()).collect::<Vec<_>>());
    if nargout == 0 {
        let xlabel = if fs_given { "Frequency (Hz)" } else { "Normalized Frequency (x pi rad/sample)" };
        let xs: Vec<f64> = if fs_given { w } else { w.iter().map(|x| x / std::f64::consts::PI).collect() };
        super::plotting::quick_plot(interp, xs, phase, xlabel, "Phase (radians)", "");
        return Ok(Vec::new());
    }
    Ok(vec![Value::col(phase), Value::col(w)])
}

fn zplane_fn(interp: &mut Interp, args: Vec<Value>, nargout: usize) -> MlResult<Vec<Value>> {
    need(&args, 1, "zplane")?;
    let (b, a) = if args.len() >= 2 { ba_from_args(&args, "zplane")? } else { (arg_vec(&args, 0, "zplane")?, vec![1.0]) };
    let zpk = fiduwave_dsp::filtana::tf2zpk(&b, &a)?;
    if nargout == 0 {
        super::plotting::quick_pole_zero(interp, &zpk.z, &zpk.p);
        return Ok(Vec::new());
    }
    Ok(vec![Value::Num(complex_matrix_from(&zpk.z, zpk.z.len(), 1)), Value::Num(complex_matrix_from(&zpk.p, zpk.p.len(), 1))])
}

/// `findpeaks` in the order of the MATLAB function: height, threshold, prominence and width first, then
/// the distance (the higher peak wins), then sorting and the largest number.
fn findpeaks_fn(_: &mut Interp, args: Vec<Value>, nargout: usize) -> MlResult<Vec<Value>> {
    need(&args, 1, "findpeaks")?;
    let y = arg_vec(&args, 0, "findpeaks")?;
    // the second argument is the time of every sample, or the sampling rate
    let (x, opt_start) = match args.get(1) {
        Some(Value::Num(m)) if m.numel() == y.len() && y.len() > 1 => (m.re.clone(), 2),
        Some(Value::Num(m)) if m.numel() == 1 && m.re[0] > 0.0 => ((0..y.len()).map(|k| k as f64 / m.re[0]).collect(), 2),
        _ => ((1..=y.len()).map(|k| k as f64).collect::<Vec<f64>>(), 1),
    };
    let (mut height, mut threshold, mut prominence, mut distance) = (f64::NEG_INFINITY, 0.0, 0.0, 0.0);
    let (mut narrowest, mut widest, mut half_height) = (0.0, f64::INFINITY, false);
    let (mut order, mut most) = (String::from("none"), usize::MAX);
    for (k, v) in options(&args, opt_start) {
        match k.as_str() {
            "minpeakheight" => height = v.to_f64()?,
            "threshold" => threshold = v.to_f64()?,
            "minpeakprominence" => prominence = v.to_f64()?,
            "minpeakdistance" => distance = v.to_f64()?,
            "minpeakwidth" => narrowest = v.to_f64()?,
            "maxpeakwidth" => widest = v.to_f64()?,
            "widthreference" => half_height = v.as_str().is_some_and(|s| s.eq_ignore_ascii_case("halfheight")),
            "npeaks" => most = v.to_usize()?,
            "sortstr" => order = v.as_str().unwrap_or("none").to_ascii_lowercase(),
            "annotate" => {}
            other => return Err(no_option("findpeaks", other)),
        }
    }
    use fiduwave_dsp::peaks;
    // a flat top counts at its first sample
    let mut found: Vec<usize> = peaks::local_maxima(&y)
        .into_iter()
        .map(|mut i| {
            while i > 0 && y[i - 1] == y[i] {
                i -= 1;
            }
            i
        })
        .collect();
    found.retain(|&i| y[i] > height && y[i] - y[i - 1].max(y[i + 1]) >= threshold);
    let prom = peaks::prominences(&y, &found, None);
    let level: Vec<f64> = found.iter().zip(&prom).map(|(&i, p)| if half_height { 0.5 * y[i] } else { y[i] - 0.5 * p }).collect();
    let at = |place: f64| {
        let k = (place as usize).min(x.len() - 1);
        let next = (k + 1).min(x.len() - 1);
        x[k] + place.fract() * (x[next] - x[k])
    };
    let width: Vec<f64> = peaks::crossings(&y, &found, &level).iter().map(|(a, b)| at(*b) - at(*a)).collect();
    let mut kept: Vec<usize> = (0..found.len()).filter(|&k| prom[k] >= prominence && width[k] >= narrowest && width[k] <= widest).collect();
    if distance > 0.0 {
        let mut by_height = kept.clone();
        by_height.sort_by(|a, b| y[found[*b]].total_cmp(&y[found[*a]]));
        let mut chosen: Vec<usize> = Vec::new();
        for k in by_height {
            let place = x[found[k]];
            // the chosen peaks are sorted by place: only the two neighbours can be too close
            let next = chosen.partition_point(|c| x[found[*c]] < place);
            let far = |c: Option<&usize>| c.is_none_or(|c| (x[found[*c]] - place).abs() > distance);
            if far(chosen.get(next)) && far(next.checked_sub(1).and_then(|n| chosen.get(n))) {
                chosen.insert(next, k);
            }
        }
        kept = chosen;
    }
    match order.as_str() {
        "descend" => kept.sort_by(|a, b| y[found[*b]].total_cmp(&y[found[*a]])),
        "ascend" => kept.sort_by(|a, b| y[found[*a]].total_cmp(&y[found[*b]])),
        _ => {}
    }
    kept.truncate(most);
    let column = args[0].size().1 == 1 && args[0].size().0 > 1;
    let pick = |f: &dyn Fn(usize) -> f64| {
        let v: Vec<f64> = kept.iter().map(|&k| f(k)).collect();
        if column { Value::col(v) } else { Value::row(v) }
    };
    let mut out = vec![pick(&|k| y[found[k]]), pick(&|k| x[found[k]]), pick(&|k| width[k]), pick(&|k| prom[k])];
    out.truncate(nargout.max(1));
    Ok(out)
}

fn xcorr_raw(x: &[f64], y: &[f64], max_lag: usize) -> (Vec<f64>, Vec<f64>) {
    let n = x.len().max(y.len());
    let size = (2 * n).next_power_of_two();
    let mut xf: Vec<Complex64> = x.iter().map(|v| Complex64::new(*v, 0.0)).collect();
    xf.resize(size, Complex64::new(0.0, 0.0));
    let mut yf: Vec<Complex64> = y.iter().map(|v| Complex64::new(*v, 0.0)).collect();
    yf.resize(size, Complex64::new(0.0, 0.0));
    let xf = fft_of(&xf, false);
    let yf = fft_of(&yf, false);
    let prod: Vec<Complex64> = xf.iter().zip(&yf).map(|(a, b)| a * b.conj()).collect();
    let r = fft_of(&prod, true);
    let lags: Vec<f64> = (-(max_lag as i64)..=(max_lag as i64)).map(|l| l as f64).collect();
    let vals: Vec<f64> = lags
        .iter()
        .map(|l| {
            let l = *l as i64;
            let idx = if l >= 0 { l as usize } else { size - (-l) as usize };
            r[idx].re
        })
        .collect();
    (lags, vals)
}

fn xcorr_fn(_: &mut Interp, args: Vec<Value>, nargout: usize) -> MlResult<Vec<Value>> {
    need(&args, 1, "xcorr")?;
    let x = arg_vec(&args, 0, "xcorr")?;
    let (y, next) = match args.get(1) {
        Some(Value::Num(m)) if m.numel() > 1 => (m.re.clone(), 2),
        _ => (x.clone(), 1),
    };
    let (max_lag, next) = match args.get(next) {
        Some(Value::Num(m)) if m.numel() == 1 => (m.re[0] as usize, next + 1),
        _ => (x.len().max(y.len()) - 1, next),
    };
    let scale = opt_str(&args, next).unwrap_or_else(|| "none".into()).to_ascii_lowercase();
    let (lags, mut vals) = xcorr_raw(&x, &y, max_lag);
    match scale.as_str() {
        "coeff" => {
            let norm = (x.iter().map(|v| v * v).sum::<f64>() * y.iter().map(|v| v * v).sum::<f64>()).sqrt();
            if norm > 0.0 {
                vals.iter_mut().for_each(|v| *v /= norm);
            }
        }
        "biased" => {
            let n = x.len().max(y.len()) as f64;
            vals.iter_mut().for_each(|v| *v /= n);
        }
        "unbiased" => {
            let n = x.len().max(y.len()) as f64;
            for (v, l) in vals.iter_mut().zip(&lags) {
                *v /= n - l.abs();
            }
        }
        _ => {}
    }
    let column = args[0].size().1 == 1 && args[0].size().0 > 1;
    let mk = |v: Vec<f64>| if column { Value::col(v) } else { Value::row(v) };
    let mut out = vec![mk(vals)];
    if nargout >= 2 {
        out.push(mk(lags));
    }
    Ok(out)
}

fn interp1_fn(_: &mut Interp, args: Vec<Value>, _n: usize) -> MlResult<Vec<Value>> {
    need(&args, 2, "interp1")?;
    // interp1(v, xq) uses x = 1:n
    let (x, v, xq, next) = if args.len() == 2 || matches!(args.get(2), Some(Value::Str(_))) {
        let v = arg_vec(&args, 0, "interp1")?;
        let x: Vec<f64> = (1..=v.len()).map(|k| k as f64).collect();
        (x, v, arg_mat(&args, 1, "interp1")?, 2)
    } else {
        (arg_vec(&args, 0, "interp1")?, arg_vec(&args, 1, "interp1")?, arg_mat(&args, 2, "interp1")?, 3)
    };
    let method = opt_str(&args, next).unwrap_or_else(|| "linear".into()).to_ascii_lowercase();
    let extrap = args.iter().skip(next + 1).any(|a| matches!(a, Value::Str(s) if s.eq_ignore_ascii_case("extrap")));
    let m = match method.as_str() {
        "cubic" | "pchip" => fiduwave_dsp::interp::Interpolation::parse("pchip"),
        "spline" => fiduwave_dsp::interp::Interpolation::parse("cubic_spline").or_else(|| fiduwave_dsp::interp::Interpolation::parse("spline")),
        other => fiduwave_dsp::interp::Interpolation::parse(other),
    }
    .ok_or_else(|| MlError::new("MATLAB:interp1:InvalidMethod", format!("interp1: unknown method '{method}'.")))?;
    let mut y = fiduwave_dsp::interp::interpolate(&x, &v, &xq.re, m)?;
    if !extrap {
        let (lo, hi) = (x.iter().cloned().fold(f64::INFINITY, f64::min), x.iter().cloned().fold(f64::NEG_INFINITY, f64::max));
        for (yq, q) in y.iter_mut().zip(&xq.re) {
            if *q < lo || *q > hi {
                *yq = f64::NAN;
            }
        }
    }
    ret(Value::Num(Matrix::new(xq.rows, xq.cols, y)))
}

fn wavedec_fn(_: &mut Interp, args: Vec<Value>, _n: usize) -> MlResult<Vec<Value>> {
    need(&args, 3, "wavedec")?;
    let x = arg_vec(&args, 0, "wavedec")?;
    let levels = arg_usize(&args, 1, "wavedec")?;
    let wname = arg_str(&args, 2, "wavedec")?;
    let w = fiduwave_dsp::wavelet::Wavelet::parse(&wname).ok_or_else(|| MlError::new("MATLAB:wavelet", format!("Unknown wavelet '{wname}'.")))?;
    let c = fiduwave_dsp::wavelet::wavedec(&x, w, levels)?;
    // MATLAB layout: [cA_n, cD_n, ..., cD_1] and the bookkeeping vector l
    let mut coeffs = c.approximation.clone();
    let mut l = vec![c.approximation.len() as f64];
    for d in c.details.iter().rev() {
        coeffs.extend_from_slice(d);
        l.push(d.len() as f64);
    }
    l.push(x.len() as f64);
    Ok(vec![Value::row(coeffs), Value::row(l)])
}

fn split_wavedec(c: &[f64], l: &[f64]) -> (Vec<f64>, Vec<Vec<f64>>) {
    let mut pos = 0;
    let n_a = l.first().copied().unwrap_or(0.0) as usize;
    let a = c[pos..(pos + n_a).min(c.len())].to_vec();
    pos += n_a;
    let mut details_rev = Vec::new();
    for len in l.iter().skip(1).take(l.len().saturating_sub(2)) {
        let n = *len as usize;
        details_rev.push(c[pos.min(c.len())..(pos + n).min(c.len())].to_vec());
        pos += n;
    }
    details_rev.reverse();
    (a, details_rev)
}

fn waverec_fn(_: &mut Interp, args: Vec<Value>, _n: usize) -> MlResult<Vec<Value>> {
    need(&args, 3, "waverec")?;
    let c = arg_vec(&args, 0, "waverec")?;
    let l = arg_vec(&args, 1, "waverec")?;
    let wname = arg_str(&args, 2, "waverec")?;
    let w = fiduwave_dsp::wavelet::Wavelet::parse(&wname).ok_or_else(|| MlError::new("MATLAB:wavelet", format!("Unknown wavelet '{wname}'.")))?;
    let (a, details) = split_wavedec(&c, &l);
    let n = l.last().copied().unwrap_or(0.0) as usize;
    // rebuild the lengths vector: input length of each level from the finest detail upwards
    let mut lengths = vec![n];
    let mut cur = n;
    let bank_len = w.filter_length();
    for _ in 0..details.len() {
        cur = fiduwave_dsp::wavelet::dwt_coeff_len(cur, bank_len, fiduwave_dsp::wavelet::Extension::Periodic);
        lengths.push(cur);
    }
    let coeffs =
        fiduwave_dsp::wavelet::DwtCoeffs { wavelet: w, mode: fiduwave_dsp::wavelet::Extension::Periodic, approximation: a, details, lengths };
    ret(Value::row(fiduwave_dsp::wavelet::waverec(&coeffs)))
}

/// A misspelled option must not be ignored silently.
fn no_option(function: &str, option: &str) -> MlError {
    MlError::new(&format!("signal:{function}:UnknownParameter"), format!("{function} has no option '{option}'."))
}

fn wdenoise_fn(_: &mut Interp, args: Vec<Value>, _n: usize) -> MlResult<Vec<Value>> {
    need(&args, 1, "wdenoise")?;
    let x = arg_vec(&args, 0, "wdenoise")?;
    let mut level = match args.get(1) {
        Some(Value::Num(m)) if m.numel() == 1 => m.re[0] as usize,
        _ => ((x.len() as f64).log2().floor() as usize).saturating_sub(1).clamp(1, 10),
    };
    let mut wname = "sym4".to_string();
    let mut method = "bayes".to_string();
    let mut soft = true;
    let mut noise = fiduwave_dsp::wavelet::NoiseScale::Sln;
    for (k, v) in options(&args, 1) {
        match k.as_str() {
            "wavelet" => wname = v.to_text()?,
            "denoisingmethod" => method = v.to_text()?.to_ascii_lowercase(),
            "thresholdrule" => soft = v.to_text()?.eq_ignore_ascii_case("soft"),
            "level" => level = v.to_usize()?,
            "noiseestimate" => {
                noise = if v.to_text()?.eq_ignore_ascii_case("leveldependent") {
                    fiduwave_dsp::wavelet::NoiseScale::Mln
                } else {
                    fiduwave_dsp::wavelet::NoiseScale::Sln
                }
            }
            other => return Err(no_option("wdenoise", other)),
        }
    }
    let w = fiduwave_dsp::wavelet::Wavelet::parse(&wname).ok_or_else(|| MlError::new("MATLAB:wavelet", format!("Unknown wavelet '{wname}'.")))?;
    let rule = match method.as_str() {
        "universalthreshold" | "sqtwolog" => fiduwave_dsp::wavelet::ThresholdRule::Universal,
        "sure" | "rigrsure" => fiduwave_dsp::wavelet::ThresholdRule::Rigrsure,
        "minimax" | "minimaxi" => fiduwave_dsp::wavelet::ThresholdRule::Minimaxi,
        "heursure" => fiduwave_dsp::wavelet::ThresholdRule::Heursure,
        _ => fiduwave_dsp::wavelet::ThresholdRule::Bayes,
    };
    let (y, _) = fiduwave_dsp::wavelet::wden(&x, w, level, fiduwave_dsp::wavelet::Extension::Periodic, rule, soft, noise, 1.0)?;
    ret(args[0].same_orientation(y))
}

fn cwt_fn(interp: &mut Interp, args: Vec<Value>, nargout: usize) -> MlResult<Vec<Value>> {
    need(&args, 1, "cwt")?;
    let x = arg_vec(&args, 0, "cwt")?;
    let mut wname = "morse".to_string();
    let mut fs = 1.0;
    let mut next = 1;
    if let Some(Value::Str(s)) = args.get(1) {
        wname = s.clone();
        next = 2;
    }
    if let Some(Value::Num(m)) = args.get(next) {
        if m.numel() == 1 {
            fs = m.re[0];
        }
    }
    let wavelet = match wname.to_ascii_lowercase().as_str() {
        "amor" | "morlet" => fiduwave_dsp::wavelet::CwtWavelet::Morlet,
        "bump" => fiduwave_dsp::wavelet::CwtWavelet::Bump,
        "mexh" | "ricker" => fiduwave_dsp::wavelet::CwtWavelet::Ricker,
        _ => fiduwave_dsp::wavelet::CwtWavelet::Morse,
    };
    let f_max = fs / 2.0;
    let f_min = (fs / x.len() as f64 * 4.0).max(f_max / 1000.0);
    let n_freqs = 64;
    if nargout == 0 {
        let sc = fiduwave_dsp::wavelet::cwt(&x, fs, wavelet, f_min, f_max, n_freqs, 1)?;
        let nt = sc.times_s.len();
        super::plotting::quick_image(
            interp,
            sc.magnitude.clone(),
            sc.freqs_hz.len(),
            nt,
            sc.times_s.clone(),
            sc.freqs_hz.clone(),
            "Time (s)",
            "Frequency (Hz)",
            "Magnitude Scalogram",
        );
        return Ok(Vec::new());
    }
    let c = fiduwave_dsp::wavelet::cwt_complex(&x, fs, wavelet, f_min, f_max, n_freqs)?;
    let (rows, cols) = (c.freqs_hz.len(), c.n_samples);
    let mut re = vec![0.0; rows * cols];
    let mut im = vec![0.0; rows * cols];
    for f in 0..rows {
        for t in 0..cols {
            re[t * rows + f] = c.coeffs[f * cols + t].re;
            im[t * rows + f] = c.coeffs[f * cols + t].im;
        }
    }
    Ok(vec![Value::Num(Matrix::new_complex(rows, cols, re, im)), Value::col(c.freqs_hz.clone())])
}

fn moving_fn(args: &[Value], name: &str, stat: MovingStat) -> MlResult<Vec<Value>> {
    need(args, 2, name)?;
    let m = arg_mat(args, 0, name)?;
    let k = arg_vec(args, 1, name)?;
    let (before, after) = if k.len() >= 2 {
        (k[0] as usize, k[1] as usize)
    } else {
        let w = k[0] as usize;
        ((w.saturating_sub(1)) / 2 + if w % 2 == 0 { 1 } else { 0 }, (w.saturating_sub(1)) / 2)
    };
    // MATLAB: for an even window the window is [k/2 before, k/2 - 1 after]
    let (before, after) = if k.len() == 1 && (k[0] as usize) % 2 == 0 { ((k[0] as usize) / 2, (k[0] as usize) / 2 - 1) } else { (before, after) };
    let out = super::map_dim(&m, None, |v| fiduwave_dsp::numerics::moving_over(v, before, after, stat));
    ret(Value::Num(out))
}

fn detrend_fn(_: &mut Interp, args: Vec<Value>, _n: usize) -> MlResult<Vec<Value>> {
    need(&args, 1, "detrend")?;
    let m = arg_mat(&args, 0, "detrend")?;
    let order = match args.get(1) {
        Some(Value::Str(s)) if s.eq_ignore_ascii_case("constant") => 0,
        Some(Value::Str(s)) if s.eq_ignore_ascii_case("linear") => 1,
        Some(Value::Num(n)) if n.numel() == 1 => n.re[0] as usize,
        _ => 1,
    };
    let out = per_column(&m, |v| {
        let n = v.len();
        if n == 0 {
            return Ok(Vec::new());
        }
        let t: Vec<f64> = (0..n).map(|k| k as f64).collect();
        let p = fiduwave_dsp::smooth::polyfit(&t, v, order);
        Ok((0..n).map(|k| v[k] - fiduwave_dsp::smooth::polyval(&p, t[k])).collect())
    })?;
    ret(Value::Num(out))
}

fn resample_fn(_: &mut Interp, args: Vec<Value>, _n: usize) -> MlResult<Vec<Value>> {
    need(&args, 3, "resample")?;
    let m = arg_mat(&args, 0, "resample")?;
    let p = arg_usize(&args, 1, "resample")?;
    let q = arg_usize(&args, 2, "resample")?;
    let out = per_column(&m, |v| Ok(fiduwave_dsp::resample::resample_poly(v, p, q)?))?;
    ret(Value::Num(out))
}

fn polyfit_fn(_: &mut Interp, args: Vec<Value>, nargout: usize) -> MlResult<Vec<Value>> {
    need(&args, 3, "polyfit")?;
    let x = arg_vec(&args, 0, "polyfit")?;
    let y = arg_vec(&args, 1, "polyfit")?;
    let n = arg_usize(&args, 2, "polyfit")?;
    if x.len() != y.len() {
        return Err(MlError::new("MATLAB:polyfit:XYSizeMismatch", "polyfit: x and y must have the same length."));
    }
    let p = fiduwave_dsp::smooth::polyfit(&x, &y, n);
    // smooth::polyfit returns ascending powers; MATLAB uses descending
    let mut desc = p.clone();
    desc.reverse();
    let mut out = vec![Value::row(desc)];
    if nargout >= 2 {
        let mut s = crate::value::Struct::new();
        let resid: f64 = x.iter().zip(&y).map(|(xi, yi)| (yi - fiduwave_dsp::smooth::polyval(&p, *xi)).powi(2)).sum::<f64>().sqrt();
        s.set("normr", Value::scalar(resid));
        s.set("df", Value::scalar((x.len() as f64 - n as f64 - 1.0).max(0.0)));
        out.push(Value::Struct(s));
    }
    Ok(out)
}

fn polyval_fn(_: &mut Interp, args: Vec<Value>, _n: usize) -> MlResult<Vec<Value>> {
    need(&args, 2, "polyval")?;
    let p = arg_vec(&args, 0, "polyval")?;
    let x = arg_mat(&args, 1, "polyval")?;
    ret(Value::Num(x.map(|v| fiduwave_dsp::numerics::polyval_desc(&p, v))))
}

fn emd_fn(_: &mut Interp, args: Vec<Value>, nargout: usize) -> MlResult<Vec<Value>> {
    let x = arg_vec(&args, 0, "emd")?;
    let mut max_imfs = 10;
    let (mut rounds, mut tolerance) = (100, 0.2);
    for (k, v) in options(&args, 1) {
        match k.as_str() {
            "maxnumimf" => max_imfs = v.to_usize()?,
            "siftmaxiterations" => rounds = v.to_usize()?,
            "siftrelativetolerance" => tolerance = v.to_f64()?,
            "display" => {}
            other => return Err(no_option("emd", other)),
        }
    }
    let e = fiduwave_dsp::decomp::emd(&x, max_imfs, rounds, tolerance)?;
    let n = x.len();
    let mut m = Matrix::zeros(n, e.imfs.len());
    for (j, imf) in e.imfs.iter().enumerate() {
        for i in 0..n {
            m.set(i, j, imf[i]);
        }
    }
    let mut out = vec![Value::Num(m)];
    if nargout >= 2 {
        out.push(Value::col(e.residual));
    }
    Ok(out)
}

fn vmd_fn(_: &mut Interp, args: Vec<Value>, nargout: usize) -> MlResult<Vec<Value>> {
    let x = arg_vec(&args, 0, "vmd")?;
    let mut k = 5;
    let mut alpha = 2000.0;
    let (mut update, mut tolerance, mut rounds) = (0.0, 1e-7, 500);
    for (key, v) in options(&args, 1) {
        match key.as_str() {
            "numimfs" | "numimf" => k = v.to_usize()?,
            "penaltyfactor" => alpha = v.to_f64()?,
            "lmupdaterate" => update = v.to_f64()?,
            "relativetolerance" => tolerance = v.to_f64()?,
            "maxiterations" => rounds = v.to_usize()?,
            "display" => {}
            other => return Err(no_option("vmd", other)),
        }
    }
    let v = fiduwave_dsp::decomp::vmd(&x, 1.0, k, alpha, update, false, tolerance, rounds)?;
    let n = x.len();
    let mut m = Matrix::zeros(n, v.modes.len());
    for (j, mode) in v.modes.iter().enumerate() {
        for i in 0..n {
            m.set(i, j, mode[i]);
        }
    }
    let residual: Vec<f64> = (0..n).map(|i| x[i] - v.modes.iter().map(|mo| mo[i]).sum::<f64>()).collect();
    let mut out = vec![Value::Num(m)];
    if nargout >= 2 {
        out.push(Value::col(residual));
    }
    Ok(out)
}

fn pca_fn(_: &mut Interp, args: Vec<Value>, nargout: usize) -> MlResult<Vec<Value>> {
    let m = arg_mat(&args, 0, "pca")?;
    let channels: Vec<Vec<f64>> = (0..m.cols).map(|j| m.column(j)).collect();
    let p = fiduwave_dsp::linalg::pca(&channels, m.cols)?;
    let coeff = crate::ops::from_mat(&p.components);
    let mut out = vec![Value::Num(coeff)];
    if nargout >= 2 {
        let mut score = Matrix::zeros(m.rows, p.scores.len());
        for (j, s) in p.scores.iter().enumerate() {
            for (i, v) in s.iter().enumerate().take(m.rows) {
                score.set(i, j, *v);
            }
        }
        out.push(Value::Num(score));
    }
    if nargout >= 3 {
        out.push(Value::col(p.explained_variance.clone()));
    }
    if nargout >= 4 {
        out.push(Value::col(p.explained_ratio.iter().map(|r| 100.0 * r).collect()));
    }
    Ok(out)
}

fn kmeans_fn(interp: &mut Interp, args: Vec<Value>, nargout: usize) -> MlResult<Vec<Value>> {
    let m = arg_mat(&args, 0, "kmeans")?;
    let k = arg_usize(&args, 1, "kmeans")?;
    let points: Vec<Vec<f64>> = m.to_rows();
    let seed = interp.rng.next_u64();
    let r = fiduwave_dsp::linalg::kmeans(&points, k, 300, seed, false)?;
    let mut out = vec![Value::col(r.labels.iter().map(|l| *l as f64 + 1.0).collect())];
    if nargout >= 2 {
        out.push(Value::Num(Matrix::from_rows(&r.centroids)));
    }
    if nargout >= 3 {
        out.push(Value::scalar(r.inertia));
    }
    Ok(out)
}

fn bandpower_fn(_: &mut Interp, args: Vec<Value>, _n: usize) -> MlResult<Vec<Value>> {
    need(&args, 1, "bandpower")?;
    let x = arg_vec(&args, 0, "bandpower")?;
    if args.len() == 1 {
        return ret_num(x.iter().map(|v| v * v).sum::<f64>() / x.len().max(1) as f64);
    }
    let fs = arg_f64(&args, 1, "bandpower")?;
    let band = arg_vec(&args, 2, "bandpower")?;
    let spec = spectral::periodogram(&x, fs, spectral::Detrend::None, spectral::Scaling::Density)?;
    ret_num(spectral::band_power_trapz(&spec.freqs_hz, &spec.power, band[0], band.get(1).copied().unwrap_or(fs / 2.0)))
}

fn measurement(args: &[Value], name: &str, pick: fn(&fiduwave_dsp::measure::HarmonicAnalysis) -> f64) -> MlResult<Vec<Value>> {
    let x = arg_vec(args, 0, name)?;
    let fs = opt_f64(args, 1, 1.0)?;
    let n = opt_usize(args, 2, 6)?;
    let h = fiduwave_dsp::measure::harmonics(&x, fs, n)?;
    ret_num(pick(&h))
}

/// `firpm(n, f, a, w)` with one gain per band edge, as in MATLAB. A filter that must pass half the
/// sampling rate needs an even order; an odd one is raised by one.
fn firpm_fn(_: &mut Interp, args: Vec<Value>, _nargout: usize) -> MlResult<Vec<Value>> {
    need(&args, 3, "firpm")?;
    let mut n = arg_usize(&args, 0, "firpm")?;
    let f = arg_vec(&args, 1, "firpm")?;
    let a = arg_vec(&args, 2, "firpm")?;
    let w = args.get(3).map(|v| v.to_vec()).transpose()?;
    if n % 2 == 1 && f.last().is_some_and(|v| *v >= 1.0) && a.last().is_some_and(|v| *v != 0.0) {
        n += 1;
    }
    ret(Value::row(fiduwave_dsp::fir::remez(n + 1, &f, &a, w.as_deref(), 2.0, 60)?))
}

/// `wnoise(name, n, snr)`: 2^n points as in MATLAB; larger numbers are taken as the length itself.
fn wnoise_fn(interp: &mut Interp, args: Vec<Value>, nargout: usize) -> MlResult<Vec<Value>> {
    let kind = arg_str(&args, 0, "wnoise")?;
    let n = arg_usize(&args, 1, "wnoise")?;
    let points = if n <= 20 { 1usize << n } else { n };
    let mut x = fiduwave_dsp::wavelet::wnoise(&kind, points).ok_or_else(|| MlError::msg(format!("wnoise: unknown signal '{kind}'.")))?;
    let mut out = Vec::new();
    if let Some(snr) = args.get(2) {
        // the signal is scaled so that its spread over the noise of size one is the wanted ratio
        let spread = fiduwave_dsp::stats::std(&x, 0);
        let scale = snr.to_f64()? / spread.max(1e-300);
        x.iter_mut().for_each(|v| *v *= scale);
        let noise = interp.call("randn", vec![Value::scalar(1.0), Value::scalar(points as f64)], 1)?;
        let noisy: Vec<f64> = x.iter().zip(noise[0].to_vec()?).map(|(a, b)| a + b).collect();
        out.push(Value::row(x));
        out.push(Value::row(noisy));
        out.truncate(nargout.max(1));
        return Ok(out);
    }
    ret(Value::row(x))
}

pub fn register(t: &mut Vec<Builtin>) {
    // ---- transforms
    reg!(t, "fft", "fft(x), fft(x, n)", "Discrete Fourier transform (per column for matrices).", "signal", |i, a, n| fft_fn(i, a, n, false));
    reg!(t, "ifft", "ifft(X), ifft(X, n)", "Inverse discrete Fourier transform.", "signal", |i, a, n| fft_fn(i, a, n, true));
    reg!(t, "fftshift", "fftshift(X)", "Move the zero frequency to the centre.", "signal", |_, args, _| shift_fn(&args, false));
    reg!(t, "ifftshift", "ifftshift(X)", "Undo fftshift.", "signal", |_, args, _| shift_fn(&args, true));
    reg!(t, "dct", "dct(x)", "Discrete cosine transform (type II, orthonormal).", "signal", |_, args, _| {
        let m = arg_mat(&args, 0, "dct")?;
        ret(Value::Num(per_column(&m, |v| Ok(transforms::dct2(v)))?))
    });
    reg!(t, "idct", "idct(c)", "Inverse discrete cosine transform.", "signal", |_, args, _| {
        let m = arg_mat(&args, 0, "idct")?;
        ret(Value::Num(per_column(&m, |v| Ok(transforms::idct2(v)))?))
    });
    reg!(t, "hilbert", "hilbert(x)", "Analytic signal (complex) whose imaginary part is the Hilbert transform.", "signal", |_, args, _| {
        let m = arg_mat(&args, 0, "hilbert")?;
        if m.rows == 1 || m.cols == 1 {
            let a = transforms::analytic_signal(&m.re);
            let out = if m.rows == 1 { complex_matrix_from(&a, 1, a.len()) } else { complex_matrix_from(&a, a.len(), 1) };
            return ret(Value::Num(out));
        }
        let mut re = vec![0.0; m.numel()];
        let mut im = vec![0.0; m.numel()];
        for j in 0..m.cols {
            let a = transforms::analytic_signal(&m.column(j));
            for i in 0..m.rows {
                re[j * m.rows + i] = a[i].re;
                im[j * m.rows + i] = a[i].im;
            }
        }
        ret(Value::Num(Matrix::new_complex(m.rows, m.cols, re, im)))
    });
    reg!(t, "unwrap", "unwrap(phase)", "Unwrap radian phase.", "signal", |_, args, _| {
        let m = arg_mat(&args, 0, "unwrap")?;
        ret(Value::Num(per_column(&m, |v| Ok(transforms::unwrap_phase(v)))?))
    });
    reg!(t, "rceps", "rceps(x)", "Real cepstrum.", "signal", |_, args, _| {
        let x = arg_vec(&args, 0, "rceps")?;
        ret(args[0].same_orientation(transforms::real_cepstrum(&x)))
    });
    reg!(
        t,
        "cceps",
        "[c, nd] = cceps(x)",
        "Complex cepstrum of a real signal and the number of samples of delay that were removed.",
        "signal",
        |_, args, _| {
            let x = arg_vec(&args, 0, "cceps")?;
            let (c, nd) = fiduwave_dsp::tfa::cceps(&x);
            Ok(vec![args[0].same_orientation(c), Value::scalar(nd as f64)])
        }
    );
    reg!(t, "icceps", "x = icceps(c, nd)", "Signal from its complex cepstrum; nd puts the delay back.", "signal", |_, args, _| {
        let c = arg_vec(&args, 0, "icceps")?;
        let nd = args.get(1).map(|v| v.to_f64()).transpose()?.unwrap_or(0.0);
        ret(args[0].same_orientation(fiduwave_dsp::tfa::icceps(&c, nd as i64)))
    });
    reg!(t, "czt", "czt(x, m, w, a)", "Chirp z-transform.", "signal", |_, args, _| {
        let x = arg_vec(&args, 0, "czt")?;
        let m = opt_usize(&args, 1, x.len())?;
        let w = match args.get(2) {
            Some(v) => {
                let c = v.to_matrix()?;
                Complex64::new(c.re[0], c.at_im(0))
            }
            None => Complex64::from_polar(1.0, -2.0 * std::f64::consts::PI / m as f64),
        };
        let a = match args.get(3) {
            Some(v) => {
                let c = v.to_matrix()?;
                Complex64::new(c.re[0], c.at_im(0))
            }
            None => Complex64::new(1.0, 0.0),
        };
        let out = fiduwave_dsp::tfa::czt(&x, m, w, a);
        ret(Value::Num(complex_matrix_from(&out, out.len(), 1)))
    });
    reg!(t, "goertzel", "goertzel(x, k)", "DFT at the given 1-based bin indices.", "signal", |_, args, _| {
        let x = arg_vec(&args, 0, "goertzel")?;
        let bins = arg_vec(&args, 1, "goertzel")?;
        let n = x.len() as f64;
        let out: Vec<Complex64> = bins.iter().map(|k| fiduwave_dsp::tfa::goertzel(&x, (k - 1.0) / n, 1.0)).collect();
        ret(Value::Num(complex_matrix_from(&out, out.len(), 1)))
    });

    // ---- filter design
    reg!(
        t,
        "butter",
        "[b, a] = butter(n, Wn), butter(n, Wn, 'high'), [z, p, k] = butter(...)",
        "Butterworth filter design (Wn as a fraction of the Nyquist frequency).",
        "filters",
        |_, args, n| iir_design(&args, n, "butter")
    );
    reg!(t, "cheby1", "[b, a] = cheby1(n, Rp, Wn, type)", "Chebyshev type I filter design.", "filters", |_, args, n| iir_design(&args, n, "cheby1"));
    reg!(t, "cheby2", "[b, a] = cheby2(n, Rs, Wn, type)", "Chebyshev type II filter design.", "filters", |_, args, n| iir_design(&args, n, "cheby2"));
    reg!(t, "ellip", "[b, a] = ellip(n, Rp, Rs, Wn, type)", "Elliptic filter design.", "filters", |_, args, n| iir_design(&args, n, "ellip"));
    reg!(t, "besself", "[b, a] = besself(n, Wn, type)", "Bessel filter design (digital, phase-normalised).", "filters", |_, args, n| iir_design(
        &args, n, "besself"
    ));
    reg!(
        t,
        "fir1",
        "b = fir1(n, Wn), fir1(n, Wn, 'high'), fir1(n, Wn, window)",
        "Window-method FIR design (order n, Hamming window by default).",
        "filters",
        |_, args, _| {
            need(&args, 2, "fir1")?;
            let n = arg_usize(&args, 0, "fir1")?;
            let wn = arg_vec(&args, 1, "fir1")?;
            let mut kind_text = None;
            let mut window = Window::Hamming;
            for a in args.iter().skip(2) {
                match a {
                    Value::Str(s) => kind_text = Some(s.clone()),
                    Value::Num(w) if w.numel() > 1 => window = detect_window(&w.re),
                    _ => {}
                }
            }
            let kind = parse_kind(kind_text, wn.len())?;
            let h = fiduwave_dsp::fir::firwin(n + 1, kind, &wn, window, 2.0)?;
            ret(Value::row(h))
        }
    );
    reg!(t, "firls", "b = firls(n, f, a)", "Least-squares FIR design (bands f in 0..1, amplitudes a).", "filters", |_, args, _| {
        need(&args, 3, "firls")?;
        let n = arg_usize(&args, 0, "firls")?;
        let f = arg_vec(&args, 1, "firls")?;
        let a = arg_vec(&args, 2, "firls")?;
        let w = args.get(3).map(|v| v.to_vec()).transpose()?;
        ret(Value::row(fiduwave_dsp::fir::firls(n + 1, &f, &a, w.as_deref(), 2.0)?))
    });
    reg!(
        t,
        "firpm",
        "b = firpm(n, f, a), firpm(n, f, a, w)",
        "Equiripple (Parks-McClellan) FIR design: f holds pairs of band edges (1 = half the sampling rate), a the gain at every edge, w one weight for every band.",
        "filters",
        firpm_fn
    );
    reg!(t, "remez", "b = remez(n, f, a)", "Equiripple FIR design (the older name of firpm).", "filters", firpm_fn);
    reg!(t, "fir2", "b = fir2(n, f, m)", "Frequency-sampling FIR design.", "filters", |_, args, _| {
        need(&args, 3, "fir2")?;
        let n = arg_usize(&args, 0, "fir2")?;
        let f = arg_vec(&args, 1, "fir2")?;
        let m = arg_vec(&args, 2, "fir2")?;
        ret(Value::row(fiduwave_dsp::sysid::fir2(n + 1, &f, &m, Window::Hamming)?))
    });
    reg!(t, "yulewalk", "[b, a] = yulewalk(n, f, m)", "IIR design from a magnitude response.", "filters", |_, args, _| {
        need(&args, 3, "yulewalk")?;
        let n = arg_usize(&args, 0, "yulewalk")?;
        let f = arg_vec(&args, 1, "yulewalk")?;
        let m = arg_vec(&args, 2, "yulewalk")?;
        let (b, a) = fiduwave_dsp::sysid::yulewalk(n, &f, &m)?;
        Ok(vec![Value::row(b), Value::row(a)])
    });
    reg!(t, "buttord", "[n, Wn] = buttord(Wp, Ws, Rp, Rs)", "Minimum Butterworth order for a specification.", "filters", |_, args, _| {
        need(&args, 4, "buttord")?;
        let wp = arg_vec(&args, 0, "buttord")?;
        let ws = arg_vec(&args, 1, "buttord")?;
        let rp = arg_f64(&args, 2, "buttord")?;
        let rs = arg_f64(&args, 3, "buttord")?;
        let kind = if wp.len() == 2 {
            if wp[0] > ws[0] { FilterKind::Bandpass } else { FilterKind::Bandstop }
        } else if wp[0] < ws[0] {
            FilterKind::Lowpass
        } else {
            FilterKind::Highpass
        };
        let n = fiduwave_dsp::sysid::filter_order("butter", kind, &wp, &ws, rp, rs, 2.0)?;
        Ok(vec![Value::scalar(n as f64), Value::row(wp)])
    });
    reg!(t, "cheb1ord", "[n, Wn] = cheb1ord(Wp, Ws, Rp, Rs)", "Minimum Chebyshev I order.", "filters", |_, args, _| {
        need(&args, 4, "cheb1ord")?;
        let wp = arg_vec(&args, 0, "cheb1ord")?;
        let ws = arg_vec(&args, 1, "cheb1ord")?;
        let rp = arg_f64(&args, 2, "cheb1ord")?;
        let rs = arg_f64(&args, 3, "cheb1ord")?;
        let kind = if wp.len() == 2 {
            FilterKind::Bandpass
        } else if wp[0] < ws[0] {
            FilterKind::Lowpass
        } else {
            FilterKind::Highpass
        };
        let n = fiduwave_dsp::sysid::filter_order("cheby1", kind, &wp, &ws, rp, rs, 2.0)?;
        Ok(vec![Value::scalar(n as f64), Value::row(wp)])
    });
    reg!(t, "cheb2ord", "[n, Wn] = cheb2ord(Wp, Ws, Rp, Rs)", "Minimum Chebyshev II order.", "filters", |_, args, _| {
        need(&args, 4, "cheb2ord")?;
        let wp = arg_vec(&args, 0, "cheb2ord")?;
        let ws = arg_vec(&args, 1, "cheb2ord")?;
        let rp = arg_f64(&args, 2, "cheb2ord")?;
        let rs = arg_f64(&args, 3, "cheb2ord")?;
        let kind = if wp.len() == 2 {
            FilterKind::Bandpass
        } else if wp[0] < ws[0] {
            FilterKind::Lowpass
        } else {
            FilterKind::Highpass
        };
        let n = fiduwave_dsp::sysid::filter_order("cheby2", kind, &wp, &ws, rp, rs, 2.0)?;
        Ok(vec![Value::scalar(n as f64), Value::row(ws)])
    });
    reg!(t, "ellipord", "[n, Wn] = ellipord(Wp, Ws, Rp, Rs)", "Minimum elliptic order.", "filters", |_, args, _| {
        need(&args, 4, "ellipord")?;
        let wp = arg_vec(&args, 0, "ellipord")?;
        let ws = arg_vec(&args, 1, "ellipord")?;
        let rp = arg_f64(&args, 2, "ellipord")?;
        let rs = arg_f64(&args, 3, "ellipord")?;
        let kind = if wp.len() == 2 {
            FilterKind::Bandpass
        } else if wp[0] < ws[0] {
            FilterKind::Lowpass
        } else {
            FilterKind::Highpass
        };
        let n = fiduwave_dsp::sysid::filter_order("ellip", kind, &wp, &ws, rp, rs, 2.0)?;
        Ok(vec![Value::scalar(n as f64), Value::row(wp)])
    });
    reg!(t, "kaiserord", "[n, Wn, beta] = kaiserord(f, a, dev)", "Kaiser window FIR order estimate.", "filters", |_, args, _| {
        need(&args, 3, "kaiserord")?;
        let f = arg_vec(&args, 0, "kaiserord")?;
        let dev = arg_vec(&args, 2, "kaiserord")?;
        let fs = opt_f64(&args, 3, 2.0)?;
        let width = if f.len() >= 2 { (f[1] - f[0]).abs() } else { 0.1 };
        let ripple_db = -20.0 * dev.iter().cloned().fold(1.0, f64::min).log10();
        let (n, beta) = fiduwave_dsp::fir::kaiserord(ripple_db, width, fs);
        let wn = if f.len() >= 2 { (f[0] + f[1]) / fs } else { 0.5 };
        Ok(vec![Value::scalar(n as f64), Value::scalar(wn), Value::scalar(beta)])
    });
    reg!(
        t,
        "iirnotch",
        "[b, a] = iirnotch(w0, bw)",
        "Second-order notch filter (w0 and bandwidth as fractions of Nyquist).",
        "filters",
        |_, args, _| {
            let w0 = arg_f64(&args, 0, "iirnotch")?;
            let bw = arg_f64(&args, 1, "iirnotch")?;
            let sos = iir::iirnotch(w0, w0 / bw, 2.0)?;
            let (b, a) = transforms::sos_to_ba(&sos);
            Ok(vec![Value::row(b), Value::row(a)])
        }
    );
    reg!(
        t,
        "tf2sos",
        "[sos, g] = tf2sos(b, a)",
        "Second-order sections of a transfer function; with two outputs the gain is separate.",
        "filters",
        |_, args, nargout| {
            let (b, a) = ba_from_args(&args, "tf2sos")?;
            sos_outputs(fiduwave_dsp::filtana::tf2zpk(&b, &a)?, nargout)
        }
    );
    reg!(t, "sos2tf", "[b, a] = sos2tf(sos, g)", "Transfer function of second-order sections (the gain g is optional).", "filters", |_, args, _| {
        let sos = with_gain(matrix_to_sos(&arg_mat(&args, 0, "sos2tf")?)?, args.get(1))?;
        let (b, a) = transforms::sos_to_ba(&sos);
        Ok(vec![Value::row(b), Value::row(a)])
    });
    reg!(t, "tf2zp", "[z, p, k] = tf2zp(b, a)", "Zeros, poles and gain of a transfer function.", "filters", |_, args, _| {
        let (b, a) = ba_from_args(&args, "tf2zp")?;
        let z = fiduwave_dsp::filtana::tf2zpk(&b, &a)?;
        Ok(vec![Value::Num(complex_matrix_from(&z.z, z.z.len(), 1)), Value::Num(complex_matrix_from(&z.p, z.p.len(), 1)), Value::scalar(z.k)])
    });
    reg!(t, "tf2zpk", "[z, p, k] = tf2zpk(b, a)", "Zeros, poles and gain of a transfer function.", "filters", |_, args, _| {
        let (b, a) = ba_from_args(&args, "tf2zpk")?;
        let z = fiduwave_dsp::filtana::tf2zpk(&b, &a)?;
        Ok(vec![Value::Num(complex_matrix_from(&z.z, z.z.len(), 1)), Value::Num(complex_matrix_from(&z.p, z.p.len(), 1)), Value::scalar(z.k)])
    });
    reg!(t, "zp2tf", "[b, a] = zp2tf(z, p, k)", "Transfer function from zeros, poles and gain.", "filters", |_, args, _| {
        need(&args, 3, "zp2tf")?;
        let z = to_complex_vec(&arg_mat(&args, 0, "zp2tf")?);
        let p = to_complex_vec(&arg_mat(&args, 1, "zp2tf")?);
        let k = arg_f64(&args, 2, "zp2tf")?;
        let (b, a) = fiduwave_dsp::filtana::zpk2tf(&fiduwave_dsp::iir::Zpk { z, p, k });
        Ok(vec![Value::row(b), Value::row(a)])
    });
    reg!(
        t,
        "zp2sos",
        "[sos, g] = zp2sos(z, p, k)",
        "Second-order sections from zeros, poles and gain; with two outputs the gain is separate.",
        "filters",
        |_, args, nargout| {
            need(&args, 3, "zp2sos")?;
            let z = to_complex_vec(&arg_mat(&args, 0, "zp2sos")?);
            let p = to_complex_vec(&arg_mat(&args, 1, "zp2sos")?);
            let k = arg_f64(&args, 2, "zp2sos")?;
            sos_outputs(fiduwave_dsp::iir::Zpk { z, p, k }, nargout)
        }
    );
    reg!(t, "tf2ss", "[A, B, C, D] = tf2ss(b, a)", "State-space form of a transfer function.", "filters", |_, args, _| {
        let (b, a) = ba_from_args(&args, "tf2ss")?;
        let (am, bv, cv, d) = fiduwave_dsp::filtana::tf2ss(&b, &a)?;
        Ok(vec![Value::Num(crate::ops::from_mat(&am)), Value::col(bv), Value::row(cv), Value::scalar(d)])
    });
    reg!(t, "ss2tf", "[b, a] = ss2tf(A, B, C, D)", "Transfer function of a state-space model.", "filters", |_, args, _| {
        need(&args, 4, "ss2tf")?;
        let a = arg_mat(&args, 0, "ss2tf")?;
        let b = arg_vec(&args, 1, "ss2tf")?;
        let c = arg_vec(&args, 2, "ss2tf")?;
        let d = arg_f64(&args, 3, "ss2tf")?;
        let (nb, na) = fiduwave_dsp::filtana::ss2tf(&fiduwave_dsp::linalg::Mat::from_rows(&a.to_rows()), &b, &c, d)?;
        Ok(vec![Value::row(nb), Value::row(na)])
    });
    reg!(t, "tf2latc", "[k, v] = tf2latc(b, a)", "Lattice coefficients of a transfer function.", "filters", |_, args, _| {
        let (b, a) = ba_from_args(&args, "tf2latc")?;
        let (k, v) = fiduwave_dsp::filtana::tf2latc(&b, &a)?;
        Ok(vec![Value::col(k), Value::col(v)])
    });
    reg!(t, "latc2tf", "[b, a] = latc2tf(k, v)", "Transfer function of lattice coefficients.", "filters", |_, args, _| {
        let k = arg_vec(&args, 0, "latc2tf")?;
        let v = args.get(1).map(|x| x.to_vec()).transpose()?.unwrap_or_else(|| vec![1.0]);
        let (b, a) = fiduwave_dsp::filtana::latc2tf(&k, &v);
        Ok(vec![Value::row(b), Value::row(a)])
    });
    reg!(t, "poly2rc", "k = poly2rc(a)", "Reflection coefficients of a prediction polynomial.", "filters", |_, args, _| ret(Value::col(
        fiduwave_dsp::sysid::poly2rc(&arg_vec(&args, 0, "poly2rc")?)?
    )));
    reg!(t, "rc2poly", "a = rc2poly(k)", "Prediction polynomial from reflection coefficients.", "filters", |_, args, _| ret(Value::row(
        fiduwave_dsp::sysid::rc2poly(&arg_vec(&args, 0, "rc2poly")?)
    )));
    reg!(t, "ac2poly", "[a, e] = ac2poly(r)", "Prediction polynomial from an autocorrelation sequence.", "filters", |_, args, _| {
        let (a, e) = fiduwave_dsp::sysid::ac2poly(&arg_vec(&args, 0, "ac2poly")?)?;
        Ok(vec![Value::row(a), Value::scalar(e)])
    });
    reg!(t, "poly2ac", "r = poly2ac(a, e)", "Autocorrelation sequence of a prediction polynomial.", "filters", |_, args, _| {
        let a = arg_vec(&args, 0, "poly2ac")?;
        let e = opt_f64(&args, 1, 1.0)?;
        ret(Value::col(fiduwave_dsp::sysid::poly2ac(&a, e)?))
    });
    reg!(t, "rc2lar", "g = rc2lar(k)", "Log area ratios from reflection coefficients.", "filters", |_, args, _| ret(Value::col(
        fiduwave_dsp::sysid::rc2lar(&arg_vec(&args, 0, "rc2lar")?)
    )));
    reg!(t, "lar2rc", "k = lar2rc(g)", "Reflection coefficients from log area ratios.", "filters", |_, args, _| ret(Value::col(
        fiduwave_dsp::sysid::lar2rc(&arg_vec(&args, 0, "lar2rc")?)
    )));
    reg!(t, "rc2is", "is = rc2is(k)", "Inverse sine parameters from reflection coefficients.", "filters", |_, args, _| ret(Value::col(
        fiduwave_dsp::sysid::rc2is(&arg_vec(&args, 0, "rc2is")?)
    )));
    reg!(t, "is2rc", "k = is2rc(is)", "Reflection coefficients from inverse sine parameters.", "filters", |_, args, _| ret(Value::col(
        fiduwave_dsp::sysid::is2rc(&arg_vec(&args, 0, "is2rc")?)
    )));
    reg!(t, "levinson", "[a, e, k] = levinson(r, p)", "Levinson-Durbin recursion.", "filters", |_, args, _| {
        let r = arg_vec(&args, 0, "levinson")?;
        let p = opt_usize(&args, 1, r.len().saturating_sub(1))?;
        let (a, e, k) = fiduwave_dsp::linalg::levinson(&r, p)?;
        Ok(vec![Value::row(a), Value::scalar(e), Value::col(k)])
    });
    reg!(t, "lpc", "[a, g] = lpc(x, p)", "Linear prediction coefficients.", "filters", |_, args, _| {
        let x = arg_vec(&args, 0, "lpc")?;
        let p = opt_usize(&args, 1, 8)?;
        let (a, e) = fiduwave_dsp::psd::yule_walker(&x, p)?;
        Ok(vec![Value::row(a), Value::scalar(e)])
    });
    reg!(t, "aryule", "[a, e] = aryule(x, p)", "Autoregressive model by the Yule-Walker method.", "filters", |_, args, _| {
        let x = arg_vec(&args, 0, "aryule")?;
        let p = arg_usize(&args, 1, "aryule")?;
        let (a, e) = fiduwave_dsp::psd::yule_walker(&x, p)?;
        Ok(vec![Value::row(a), Value::scalar(e)])
    });
    reg!(t, "arburg", "[a, e] = arburg(x, p)", "Autoregressive model by Burg's method.", "filters", |_, args, _| {
        let x = arg_vec(&args, 0, "arburg")?;
        let p = arg_usize(&args, 1, "arburg")?;
        let (a, e) = fiduwave_dsp::psd::burg(&x, p)?;
        Ok(vec![Value::row(a), Value::scalar(e)])
    });
    reg!(t, "arcov", "[a, e] = arcov(x, p)", "Autoregressive model by the covariance method.", "filters", |_, args, _| {
        let x = arg_vec(&args, 0, "arcov")?;
        let p = arg_usize(&args, 1, "arcov")?;
        let (a, e) = fiduwave_dsp::sysid::ar_covariance(&x, p, false)?;
        Ok(vec![Value::row(a), Value::scalar(e)])
    });
    reg!(t, "armcov", "[a, e] = armcov(x, p)", "Autoregressive model by the modified covariance method.", "filters", |_, args, _| {
        let x = arg_vec(&args, 0, "armcov")?;
        let p = arg_usize(&args, 1, "armcov")?;
        let (a, e) = fiduwave_dsp::sysid::ar_covariance(&x, p, true)?;
        Ok(vec![Value::row(a), Value::scalar(e)])
    });
    reg!(t, "prony", "[b, a] = prony(h, nb, na)", "Prony's method for an IIR model of an impulse response.", "filters", |_, args, _| {
        let h = arg_vec(&args, 0, "prony")?;
        let nb = arg_usize(&args, 1, "prony")?;
        let na = arg_usize(&args, 2, "prony")?;
        let (b, a) = fiduwave_dsp::sysid::prony(&h, nb, na)?;
        Ok(vec![Value::row(b), Value::row(a)])
    });
    reg!(t, "stmcb", "[b, a] = stmcb(h, nb, na)", "Steiglitz-McBride iteration.", "filters", |_, args, _| {
        let h = arg_vec(&args, 0, "stmcb")?;
        let nb = arg_usize(&args, 1, "stmcb")?;
        let na = arg_usize(&args, 2, "stmcb")?;
        let (b, a) = fiduwave_dsp::sysid::stmcb(&h, nb, na, 5)?;
        Ok(vec![Value::row(b), Value::row(a)])
    });
    reg!(t, "invfreqz", "[b, a] = invfreqz(h, w, nb, na)", "Discrete filter from a frequency response.", "filters", |_, args, _| {
        let h = to_complex_vec(&arg_mat(&args, 0, "invfreqz")?);
        let w = arg_vec(&args, 1, "invfreqz")?;
        let nb = arg_usize(&args, 2, "invfreqz")?;
        let na = arg_usize(&args, 3, "invfreqz")?;
        let (b, a) = fiduwave_dsp::sysid::invfreqz(&h, &w, nb, na, 5)?;
        Ok(vec![Value::row(b), Value::row(a)])
    });
    reg!(t, "filtord", "filtord(b, a)", "Filter order.", "filters", |_, args, _| {
        let (b, a) = ba_from_args(&args, "filtord")?;
        ret_num(fiduwave_dsp::filtana::filtord(&b, &a) as f64)
    });
    reg!(t, "isstable", "isstable(b, a)", "True when all poles are inside the unit circle.", "filters", |_, args, _| {
        let (b, a) = ba_from_args(&args, "isstable")?;
        let z = fiduwave_dsp::filtana::tf2zpk(&b, &a)?;
        ret(Value::logical(z.p.iter().all(|p| p.norm() < 1.0)))
    });
    reg!(t, "isminphase", "isminphase(b, a)", "True for a minimum-phase filter.", "filters", |_, args, _| {
        let (b, _) = ba_from_args(&args, "isminphase")?;
        ret(Value::logical(fiduwave_dsp::filtana::is_minimum_phase(&b)))
    });
    reg!(t, "islinphase", "islinphase(b, a)", "True for a linear-phase filter.", "filters", |_, args, _| {
        let (b, a) = ba_from_args(&args, "islinphase")?;
        ret(Value::logical(fiduwave_dsp::filtana::is_linear_phase(&b, &a)))
    });
    reg!(t, "isallpass", "isallpass(b, a)", "True for an allpass filter.", "filters", |_, args, _| {
        let (b, a) = ba_from_args(&args, "isallpass")?;
        ret(Value::logical(fiduwave_dsp::filtana::is_allpass(&b, &a)))
    });
    reg!(
        t,
        "freqz",
        "[h, w] = freqz(b, a, n), freqz(b, a, n, fs), freqz(b, a) plots",
        "Frequency response of a digital filter (plots magnitude and phase when no output is requested).",
        "filters",
        freqz_fn
    );
    reg!(t, "impz", "[h, t] = impz(b, a, n)", "Impulse response of a digital filter.", "filters", impz_fn);
    reg!(t, "stepz", "[s, t] = stepz(b, a, n)", "Step response of a digital filter.", "filters", stepz_fn);
    reg!(
        t,
        "grpdelay",
        "[gd, w] = grpdelay(b, a, n), grpdelay(b, a, n, fs)",
        "Group delay in samples (plots when no output is requested).",
        "filters",
        grpdelay_fn
    );
    reg!(t, "phasez", "[phi, w] = phasez(b, a, n)", "Unwrapped phase response in radians.", "filters", phasez_fn);
    reg!(
        t,
        "zplane",
        "zplane(b, a), [z, p] = zplane(b, a)",
        "Pole-zero plot in the z-plane (returns zeros and poles when outputs are requested).",
        "filters",
        zplane_fn
    );

    // ---- filtering
    reg!(t, "filter", "y = filter(b, a, x)", "Apply a digital filter (direct form, causal).", "filters", filter_fn);
    reg!(t, "filtfilt", "y = filtfilt(b, a, x), filtfilt(sos, g, x)", "Zero-phase filtering (forward and backward).", "filters", filtfilt_fn);
    reg!(t, "sosfilt", "y = sosfilt(sos, x)", "Apply second-order sections.", "filters", |_, args, _| {
        let sos = matrix_to_sos(&arg_mat(&args, 0, "sosfilt")?)?;
        let x = arg_mat(&args, 1, "sosfilt")?;
        ret(Value::Num(per_column(&x, |v| Ok(iir::sosfilt(&sos, v)))?))
    });
    reg!(t, "fftfilt", "y = fftfilt(b, x)", "FIR filtering by overlap-add FFT.", "filters", |_, args, _| {
        let b = arg_vec(&args, 0, "fftfilt")?;
        let x = arg_mat(&args, 1, "fftfilt")?;
        ret(Value::Num(per_column(&x, |v| Ok(fiduwave_dsp::filtana::fftfilt(&b, v)))?))
    });
    reg!(t, "conv", "conv(a, b), conv(a, b, 'same')", "Convolution.", "filters", |_, args, _| {
        let a = arg_vec(&args, 0, "conv")?;
        let b = arg_vec(&args, 1, "conv")?;
        let full = transforms::convolve(&a, &b);
        let shape = opt_str(&args, 2).unwrap_or_else(|| "full".into());
        let out = match shape.as_str() {
            "same" => {
                let start = (b.len() - 1) / 2;
                full[start..start + a.len()].to_vec()
            }
            "valid" => {
                if b.len() > a.len() {
                    Vec::new()
                } else {
                    full[b.len() - 1..a.len()].to_vec()
                }
            }
            _ => full,
        };
        ret(args[0].same_orientation(out))
    });
    reg!(t, "deconv", "[q, r] = deconv(y, h)", "Deconvolution (polynomial division).", "filters", |_, args, _| {
        let y = arg_vec(&args, 0, "deconv")?;
        let h = arg_vec(&args, 1, "deconv")?;
        let (q, r) = fiduwave_dsp::filtana::deconv(&y, &h);
        Ok(vec![Value::row(q), Value::row(r)])
    });
    reg!(t, "cconv", "cconv(a, b, n)", "Circular convolution.", "filters", |_, args, _| {
        let a = arg_vec(&args, 0, "cconv")?;
        let b = arg_vec(&args, 1, "cconv")?;
        let n = opt_usize(&args, 2, a.len() + b.len() - 1)?;
        ret(Value::row(fiduwave_dsp::filtana::cconv(&a, &b, n)))
    });
    reg!(t, "medfilt1", "medfilt1(x, n)", "Median filter of order n.", "filters", |_, args, _| {
        let m = arg_mat(&args, 0, "medfilt1")?;
        let n = opt_usize(&args, 1, 3)?;
        ret(Value::Num(per_column(&m, |v| Ok(fiduwave_dsp::smooth::moving_median(v, n)))?))
    });
    reg!(t, "sgolayfilt", "sgolayfilt(x, order, framelen)", "Savitzky-Golay smoothing.", "filters", |_, args, _| {
        let m = arg_mat(&args, 0, "sgolayfilt")?;
        let order = arg_usize(&args, 1, "sgolayfilt")?;
        let frame = arg_usize(&args, 2, "sgolayfilt")?;
        ret(Value::Num(per_column(&m, |v| Ok(fiduwave_dsp::smooth::savgol_filter(v, frame, order)?))?))
    });
    reg!(t, "sgolay", "b = sgolay(order, framelen)", "Savitzky-Golay smoothing coefficients (centre row).", "filters", |_, args, _| {
        let order = arg_usize(&args, 0, "sgolay")?;
        let frame = arg_usize(&args, 1, "sgolay")?;
        ret(Value::row(fiduwave_dsp::smooth::savgol_coeffs(frame, order)?))
    });
    reg!(t, "movmean", "movmean(x, k)", "Moving mean over a window of k samples.", "filters", |_, args, _| moving_fn(
        &args,
        "movmean",
        MovingStat::Mean
    ));
    reg!(t, "movmedian", "movmedian(x, k)", "Moving median.", "filters", |_, args, _| moving_fn(&args, "movmedian", MovingStat::Median));
    reg!(t, "movmax", "movmax(x, k)", "Moving maximum.", "filters", |_, args, _| moving_fn(&args, "movmax", MovingStat::Max));
    reg!(t, "movmin", "movmin(x, k)", "Moving minimum.", "filters", |_, args, _| moving_fn(&args, "movmin", MovingStat::Min));
    reg!(t, "movsum", "movsum(x, k)", "Moving sum.", "filters", |_, args, _| moving_fn(&args, "movsum", MovingStat::Sum));
    reg!(t, "movstd", "movstd(x, k)", "Moving standard deviation.", "filters", |_, args, _| moving_fn(&args, "movstd", MovingStat::Std));
    reg!(t, "movvar", "movvar(x, k)", "Moving variance.", "filters", |_, args, _| moving_fn(&args, "movvar", MovingStat::Var));
    reg!(t, "movrms", "movrms(x, k)", "Moving RMS.", "filters", |_, args, _| moving_fn(&args, "movrms", MovingStat::Rms));
    reg!(
        t,
        "smoothdata",
        "smoothdata(x, 'movmean'|'movmedian'|'gaussian'|'sgolay', k)",
        "Smooth data with a moving method.",
        "filters",
        |_, args, _| {
            let m = arg_mat(&args, 0, "smoothdata")?;
            let method = opt_str(&args, 1).unwrap_or_else(|| "movmean".into()).to_ascii_lowercase();
            let k = opt_usize(&args, 2, 5)?;
            ret(Value::Num(per_column(&m, |v| {
                Ok(match method.as_str() {
                    "movmedian" => fiduwave_dsp::smooth::moving_median(v, k),
                    "gaussian" => fiduwave_dsp::smooth::gaussian_filter1d(v, k as f64 / 5.0),
                    "sgolay" => fiduwave_dsp::smooth::savgol_filter(v, if k % 2 == 0 { k + 1 } else { k }, 2)?,
                    _ => fiduwave_dsp::smooth::moving_average(v, k),
                })
            })?))
        }
    );
    reg!(t, "smooth", "smooth(y, span)", "Moving-average smoothing (span 5 by default).", "filters", |_, args, _| {
        let x = arg_vec(&args, 0, "smooth")?;
        let span = opt_usize(&args, 1, 5)?;
        ret(args[0].same_orientation(fiduwave_dsp::smooth::moving_average(&x, span)))
    });
    reg!(t, "hampel", "hampel(x, k, nsigma)", "Hampel outlier filter.", "filters", |_, args, _| {
        let x = arg_vec(&args, 0, "hampel")?;
        let k = opt_usize(&args, 1, 3)?;
        let ns = opt_f64(&args, 2, 3.0)?;
        let (y, _) = fiduwave_dsp::smooth::hampel(&x, k, ns);
        ret(args[0].same_orientation(y))
    });
    reg!(t, "detrend", "detrend(x), detrend(x, 'constant'), detrend(x, n)", "Remove a polynomial trend (linear by default).", "filters", detrend_fn);

    // ---- resampling and interpolation
    reg!(t, "resample", "resample(x, p, q)", "Rational-rate resampling by p/q with an anti-aliasing filter.", "signal", resample_fn);
    reg!(t, "decimate", "decimate(x, r)", "Reduce the sampling rate by an integer factor (with anti-aliasing).", "signal", |_, args, _| {
        let m = arg_mat(&args, 0, "decimate")?;
        let r = arg_usize(&args, 1, "decimate")?;
        ret(Value::Num(per_column(&m, |v| Ok(fiduwave_dsp::resample::resample_poly(v, 1, r)?))?))
    });
    reg!(t, "interp", "interp(x, r)", "Increase the sampling rate by an integer factor.", "signal", |_, args, _| {
        let m = arg_mat(&args, 0, "interp")?;
        let r = arg_usize(&args, 1, "interp")?;
        ret(Value::Num(per_column(&m, |v| Ok(fiduwave_dsp::resample::resample_poly(v, r, 1)?))?))
    });
    reg!(t, "upsample", "upsample(x, n)", "Insert n-1 zeros between samples.", "signal", |_, args, _| {
        let x = arg_vec(&args, 0, "upsample")?;
        let n = arg_usize(&args, 1, "upsample")?;
        let mut out = vec![0.0; x.len() * n];
        for (k, v) in x.iter().enumerate() {
            out[k * n] = *v;
        }
        ret(args[0].same_orientation(out))
    });
    reg!(t, "downsample", "downsample(x, n)", "Keep every n-th sample.", "signal", |_, args, _| {
        let x = arg_vec(&args, 0, "downsample")?;
        let n = arg_usize(&args, 1, "downsample")?.max(1);
        ret(args[0].same_orientation(x.iter().step_by(n).copied().collect()))
    });
    reg!(t, "upfirdn", "upfirdn(x, h, p, q)", "Upsample, FIR filter, downsample.", "signal", |_, args, _| {
        let x = arg_vec(&args, 0, "upfirdn")?;
        let h = arg_vec(&args, 1, "upfirdn")?;
        let p = opt_usize(&args, 2, 1)?;
        let q = opt_usize(&args, 3, 1)?;
        ret(Value::col(fiduwave_dsp::resample::upfirdn(&h, &x, p, q)))
    });
    reg!(
        t,
        "interp1",
        "interp1(x, v, xq), interp1(x, v, xq, 'spline'|'pchip'|'nearest'|'linear')",
        "1-D interpolation (NaN outside the range unless 'extrap').",
        "signal",
        interp1_fn
    );
    reg!(t, "spline", "spline(x, y, xq)", "Cubic spline interpolation.", "signal", |_, args, _| {
        let x = arg_vec(&args, 0, "spline")?;
        let y = arg_vec(&args, 1, "spline")?;
        let xq = arg_mat(&args, 2, "spline")?;
        let out = fiduwave_dsp::interp::cubic_spline(&x, &y, &xq.re)?;
        ret(Value::Num(Matrix::new(xq.rows, xq.cols, out)))
    });
    reg!(t, "pchip", "pchip(x, y, xq)", "Shape-preserving piecewise cubic interpolation.", "signal", |_, args, _| {
        let x = arg_vec(&args, 0, "pchip")?;
        let y = arg_vec(&args, 1, "pchip")?;
        let xq = arg_mat(&args, 2, "pchip")?;
        let out = fiduwave_dsp::interp::pchip(&x, &y, &xq.re)?;
        ret(Value::Num(Matrix::new(xq.rows, xq.cols, out)))
    });
    reg!(t, "interp2", "interp2(x, y, Z, xq, yq)", "2-D bilinear interpolation on a grid.", "signal", |_, args, _| {
        need(&args, 5, "interp2")?;
        let x = arg_vec(&args, 0, "interp2")?;
        let y = arg_vec(&args, 1, "interp2")?;
        let z = arg_mat(&args, 2, "interp2")?;
        let xq = arg_mat(&args, 3, "interp2")?;
        let yq = arg_mat(&args, 4, "interp2")?;
        let zr: Vec<f64> = z.to_rows().into_iter().flatten().collect();
        let out = fiduwave_dsp::numerics::interp2(&x, &y, &zr, &xq.re, &yq.re, false)?;
        ret(Value::Num(Matrix::new(xq.rows, xq.cols, out)))
    });

    // ---- spectra
    reg!(
        t,
        "pwelch",
        "[pxx, f] = pwelch(x, window, noverlap, nfft, fs)",
        "Welch power spectral density (plots when no output is requested).",
        "spectra",
        pwelch_fn
    );
    reg!(t, "periodogram", "[pxx, f] = periodogram(x, [], nfft, fs)", "Periodogram power spectral density.", "spectra", periodogram_fn);
    reg!(
        t,
        "spectrogram",
        "[s, f, t] = spectrogram(x, window, noverlap, nfft, fs)",
        "Short-time Fourier transform (plots when no output is requested).",
        "spectra",
        spectrogram_fn
    );
    reg!(t, "stft", "[s, f, t] = stft(x, fs)", "Short-time Fourier transform.", "spectra", spectrogram_fn);
    reg!(t, "pmtm", "[pxx, f] = pmtm(x, nw, nfft, fs)", "Multitaper power spectral density.", "spectra", |_, args, _| {
        let x = arg_vec(&args, 0, "pmtm")?;
        let nw = opt_f64(&args, 1, 4.0)?;
        let fs = opt_f64(&args, 3, 2.0 * std::f64::consts::PI)?;
        let tapers = fiduwave_dsp::psd::dpss(x.len(), nw, (2.0 * nw - 1.0) as usize)?;
        let s = fiduwave_dsp::psd::multitaper(&x, fs, &tapers, None)?;
        Ok(vec![Value::col(s.power), Value::col(s.freqs_hz)])
    });
    reg!(t, "pburg", "[pxx, f] = pburg(x, order, nfft, fs)", "Burg autoregressive power spectral density.", "spectra", |_, args, _| {
        let x = arg_vec(&args, 0, "pburg")?;
        let order = arg_usize(&args, 1, "pburg")?;
        let nfft = opt_usize(&args, 2, 256)?;
        let fs = opt_f64(&args, 3, 2.0 * std::f64::consts::PI)?;
        let (a, s2) = fiduwave_dsp::psd::burg(&x, order)?;
        let s = fiduwave_dsp::psd::ar_spectrum(&a, s2, fs, nfft / 2 + 1);
        Ok(vec![Value::col(s.power), Value::col(s.freqs_hz)])
    });
    reg!(t, "pyulear", "[pxx, f] = pyulear(x, order, nfft, fs)", "Yule-Walker autoregressive power spectral density.", "spectra", |_, args, _| {
        let x = arg_vec(&args, 0, "pyulear")?;
        let order = arg_usize(&args, 1, "pyulear")?;
        let nfft = opt_usize(&args, 2, 256)?;
        let fs = opt_f64(&args, 3, 2.0 * std::f64::consts::PI)?;
        let (a, s2) = fiduwave_dsp::psd::yule_walker(&x, order)?;
        let s = fiduwave_dsp::psd::ar_spectrum(&a, s2, fs, nfft / 2 + 1);
        Ok(vec![Value::col(s.power), Value::col(s.freqs_hz)])
    });
    reg!(t, "cpsd", "[pxy, f] = cpsd(x, y, window, noverlap, nfft, fs)", "Cross power spectral density.", "spectra", |_, args, _| {
        let x = arg_vec(&args, 0, "cpsd")?;
        let y = arg_vec(&args, 1, "cpsd")?;
        let (_, nperseg) = window_arg(&args, 2, matlab_segment_len(x.len()));
        let fs = opt_f64(&args, 5, 2.0 * std::f64::consts::PI)?;
        let (f, _, _, pxy) = fiduwave_dsp::psd::welch_cross(&x, &y, fs, Window::Hamming, nperseg.min(x.len()))?;
        Ok(vec![Value::Num(complex_matrix_from(&pxy, pxy.len(), 1)), Value::col(f)])
    });
    reg!(t, "mscohere", "[cxy, f] = mscohere(x, y, window, noverlap, nfft, fs)", "Magnitude-squared coherence.", "spectra", |_, args, _| {
        let x = arg_vec(&args, 0, "mscohere")?;
        let y = arg_vec(&args, 1, "mscohere")?;
        let (_, nperseg) = window_arg(&args, 2, matlab_segment_len(x.len()));
        let fs = opt_f64(&args, 5, 2.0 * std::f64::consts::PI)?;
        let c = fiduwave_dsp::psd::coherence(&x, &y, fs, Window::Hamming, nperseg.min(x.len()))?;
        Ok(vec![Value::col(c.coherence), Value::col(c.freqs_hz)])
    });
    reg!(t, "plomb", "[p, f] = plomb(x, t)", "Lomb-Scargle periodogram of unevenly sampled data.", "spectra", |_, args, _| {
        let x = arg_vec(&args, 0, "plomb")?;
        let tt = arg_vec(&args, 1, "plomb")?;
        let span = tt.last().copied().unwrap_or(1.0) - tt.first().copied().unwrap_or(0.0);
        let n = x.len().max(4);
        let fmax = n as f64 / (2.0 * span.max(1e-12));
        let freqs: Vec<f64> = (1..=n).map(|k| k as f64 * fmax / n as f64).collect();
        let s = fiduwave_dsp::psd::lomb_scargle(&tt, &x, &freqs, true)?;
        Ok(vec![Value::col(s.power), Value::col(s.freqs_hz)])
    });
    reg!(t, "bandpower", "bandpower(x), bandpower(x, fs, [f1 f2])", "Average power, or the power in a band.", "spectra", bandpower_fn);
    reg!(t, "meanfreq", "meanfreq(x, fs)", "Mean frequency of the power spectrum.", "spectra", |_, args, _| {
        let x = arg_vec(&args, 0, "meanfreq")?;
        let fs = opt_f64(&args, 1, 2.0 * std::f64::consts::PI)?;
        let s = spectral::periodogram(&x, fs, spectral::Detrend::None, spectral::Scaling::Density)?;
        ret_num(fiduwave_dsp::measure::meanfreq(&s.freqs_hz, &s.power))
    });
    reg!(t, "medfreq", "medfreq(x, fs)", "Median frequency of the power spectrum.", "spectra", |_, args, _| {
        let x = arg_vec(&args, 0, "medfreq")?;
        let fs = opt_f64(&args, 1, 2.0 * std::f64::consts::PI)?;
        let s = spectral::periodogram(&x, fs, spectral::Detrend::None, spectral::Scaling::Density)?;
        ret_num(fiduwave_dsp::measure::medfreq(&s.freqs_hz, &s.power))
    });
    reg!(t, "obw", "[bw, flo, fhi, power] = obw(x, fs)", "99% occupied bandwidth.", "spectra", |_, args, _| {
        let x = arg_vec(&args, 0, "obw")?;
        let fs = opt_f64(&args, 1, 2.0 * std::f64::consts::PI)?;
        let s = spectral::periodogram(&x, fs, spectral::Detrend::None, spectral::Scaling::Density)?;
        let b = fiduwave_dsp::measure::obw(&s.freqs_hz, &s.power, 0.99);
        Ok(vec![Value::scalar(b.width()), Value::scalar(b.low), Value::scalar(b.high), Value::scalar(b.power)])
    });
    reg!(t, "powerbw", "[bw, flo, fhi, power] = powerbw(x, fs)", "3 dB power bandwidth.", "spectra", |_, args, _| {
        let x = arg_vec(&args, 0, "powerbw")?;
        let fs = opt_f64(&args, 1, 2.0 * std::f64::consts::PI)?;
        let s = spectral::periodogram(&x, fs, spectral::Detrend::None, spectral::Scaling::Density)?;
        let b = fiduwave_dsp::measure::powerbw(&s.freqs_hz, &s.power, 3.0);
        Ok(vec![Value::scalar(b.width()), Value::scalar(b.low), Value::scalar(b.high), Value::scalar(b.power)])
    });
    reg!(t, "snr", "snr(x, fs)", "Signal-to-noise ratio of a sinusoidal signal, in dB.", "spectra", |_, args, _| measurement(&args, "snr", |h| h
        .snr_db));
    reg!(t, "thd", "thd(x, fs, nharm)", "Total harmonic distortion in dB.", "spectra", |_, args, _| measurement(&args, "thd", |h| h.thd_db));
    reg!(t, "sinad", "sinad(x, fs)", "Signal to noise and distortion ratio in dB.", "spectra", |_, args, _| measurement(&args, "sinad", |h| h
        .sinad_db));
    reg!(t, "sfdr", "sfdr(x, fs)", "Spurious-free dynamic range in dB.", "spectra", |_, args, _| measurement(&args, "sfdr", |h| h.sfdr_db));
    reg!(t, "rms", "rms(x)", "Root mean square.", "spectra", |_, args, _| {
        let m = arg_mat(&args, 0, "rms")?;
        let d = super::dim_arg(&args, 1)?;
        ret(Value::Num(super::apply_reduction(&m, &d, fiduwave_dsp::stats::rms)))
    });
    reg!(t, "peak2peak", "peak2peak(x)", "Maximum minus minimum.", "spectra", |_, args, _| {
        let m = arg_mat(&args, 0, "peak2peak")?;
        ret(Value::Num(super::reduce(&m, None, fiduwave_dsp::measure::peak2peak)))
    });
    reg!(t, "peak2rms", "peak2rms(x)", "Peak to RMS ratio (crest factor).", "spectra", |_, args, _| {
        let m = arg_mat(&args, 0, "peak2rms")?;
        ret(Value::Num(super::reduce(&m, None, fiduwave_dsp::measure::peak2rms)))
    });
    reg!(t, "rssq", "rssq(x)", "Root sum of squares.", "spectra", |_, args, _| {
        let m = arg_mat(&args, 0, "rssq")?;
        ret(Value::Num(super::reduce(&m, None, fiduwave_dsp::measure::rssq)))
    });
    reg!(t, "mag2db", "mag2db(x)", "20 log10(x).", "spectra", |_, args, _| ret(Value::Num(
        arg_mat(&args, 0, "mag2db")?.map(|v| 20.0 * v.abs().max(1e-300).log10())
    )));
    reg!(t, "db2mag", "db2mag(x)", "10^(x/20).", "spectra", |_, args, _| ret(Value::Num(arg_mat(&args, 0, "db2mag")?.map(|v| 10f64.powf(v / 20.0)))));
    reg!(t, "pow2db", "pow2db(x)", "10 log10(x).", "spectra", |_, args, _| ret(Value::Num(
        arg_mat(&args, 0, "pow2db")?.map(|v| 10.0 * v.abs().max(1e-300).log10())
    )));
    reg!(t, "db2pow", "db2pow(x)", "10^(x/10).", "spectra", |_, args, _| ret(Value::Num(arg_mat(&args, 0, "db2pow")?.map(|v| 10f64.powf(v / 10.0)))));
    reg!(t, "db", "db(x)", "20 log10|x| (voltage convention).", "spectra", |_, args, _| ret(Value::Num(
        arg_mat(&args, 0, "db")?.map(|v| 20.0 * v.abs().max(1e-300).log10())
    )));

    // ---- correlation, delays, peaks, measurements
    reg!(
        t,
        "xcorr",
        "[r, lags] = xcorr(x, y, maxlag, 'coeff'|'biased'|'unbiased')",
        "Cross-correlation (autocorrelation with one input).",
        "signal",
        xcorr_fn
    );
    reg!(t, "xcov", "[c, lags] = xcov(x, y, maxlag)", "Cross-covariance (means removed).", "signal", |_, args, nargout| {
        let x = arg_vec(&args, 0, "xcov")?;
        let (y, next) = match args.get(1) {
            Some(Value::Num(m)) if m.numel() > 1 => (m.re.clone(), 2),
            _ => (x.clone(), 1),
        };
        let max_lag = opt_usize(&args, next, x.len().max(y.len()) - 1)?;
        let (lags, c) = fiduwave_dsp::filtana::xcov(&x, &y, max_lag);
        let mut out = vec![Value::col(c)];
        if nargout >= 2 {
            out.push(Value::col(lags.iter().map(|l| *l as f64).collect()));
        }
        Ok(out)
    });
    reg!(t, "finddelay", "finddelay(x, y)", "Delay of y relative to x in samples.", "signal", |_, args, _| {
        let x = arg_vec(&args, 0, "finddelay")?;
        let y = arg_vec(&args, 1, "finddelay")?;
        let max_lag = opt_usize(&args, 2, x.len().max(y.len()).saturating_sub(1))?;
        ret_num(fiduwave_dsp::measure::finddelay(&x, &y, max_lag) as f64)
    });
    reg!(t, "alignsignals", "[xa, ya, d] = alignsignals(x, y)", "Align two signals by their estimated delay.", "signal", |_, args, _| {
        let x = arg_vec(&args, 0, "alignsignals")?;
        let y = arg_vec(&args, 1, "alignsignals")?;
        let d = fiduwave_dsp::measure::finddelay(&x, &y, x.len().max(y.len()).saturating_sub(1));
        let (xa, ya) =
            if d > 0 { (x.clone(), fiduwave_dsp::measure::alignsignals(&y, d)) } else { (fiduwave_dsp::measure::alignsignals(&x, -d), y.clone()) };
        Ok(vec![Value::col(xa), Value::col(ya), Value::scalar(d as f64)])
    });
    reg!(
        t,
        "findpeaks",
        "[pks, locs, w, p] = findpeaks(y), findpeaks(y, fs), findpeaks(y, x), 'MinPeakHeight', 'MinPeakDistance', 'MinPeakProminence', 'MinPeakWidth', 'MaxPeakWidth', 'Threshold', 'WidthReference', 'NPeaks', 'SortStr'",
        "Local maxima with their places, widths and prominences.",
        "signal",
        findpeaks_fn
    );
    reg!(t, "envelope", "[up, lo] = envelope(x), envelope(x, n, 'peak'|'rms'|'analytic')", "Signal envelope.", "signal", |_, args, nargout| {
        let x = arg_vec(&args, 0, "envelope")?;
        let n = opt_usize(&args, 1, 0)?;
        let method = opt_str(&args, 2).unwrap_or_else(|| "analytic".into()).to_ascii_lowercase();
        let (up, lo) = match method.as_str() {
            "peak" | "rms" => {
                let m = fiduwave_dsp::measure::EnvelopeMethod::parse(&method).unwrap_or(fiduwave_dsp::measure::EnvelopeMethod::Analytic);
                fiduwave_dsp::measure::envelopes(&x, m, n.max(1))?
            }
            _ => {
                let e = transforms::envelope(&x);
                (e.clone(), e.iter().map(|v| -v).collect())
            }
        };
        let mut out = vec![args[0].same_orientation(up)];
        if nargout >= 2 {
            out.push(args[0].same_orientation(lo));
        }
        Ok(out)
    });
    reg!(t, "dtw", "[dist, ix, iy] = dtw(x, y)", "Dynamic time warping distance and path.", "signal", |_, args, nargout| {
        let x = arg_vec(&args, 0, "dtw")?;
        let y = arg_vec(&args, 1, "dtw")?;
        let (d, path) = fiduwave_dsp::measure::dtw(&x, &y, None);
        let mut out = vec![Value::scalar(d)];
        if nargout >= 2 {
            out.push(Value::col(path.iter().map(|(i, _)| *i as f64 + 1.0).collect()));
            out.push(Value::col(path.iter().map(|(_, j)| *j as f64 + 1.0).collect()));
        }
        Ok(out)
    });
    reg!(t, "edr", "edr(x, y, tol)", "Edit distance on real signals.", "signal", |_, args, _| {
        let x = arg_vec(&args, 0, "edr")?;
        let y = arg_vec(&args, 1, "edr")?;
        let tol = opt_f64(&args, 2, 0.1)?;
        ret_num(fiduwave_dsp::measure::edr(&x, &y, tol) as f64)
    });
    reg!(
        t,
        "findchangepts",
        "findchangepts(x, 'MaxNumChanges', k, 'Statistic', 'mean'|'rms'|'std'|'linear', 'MinDistance', n, 'MinThreshold', c)",
        "Abrupt changes in a signal.",
        "signal",
        |_, args, _| {
            let x = arg_vec(&args, 0, "findchangepts")?;
            let mut k = Some(1);
            let mut stat = fiduwave_dsp::measure::ChangeStatistic::parse("mean").unwrap();
            let (mut apart, mut least) = (2, None);
            for (key, v) in options(&args, 1) {
                match key.as_str() {
                    "maxnumchanges" => k = Some(v.to_usize()?),
                    "mindistance" => apart = v.to_usize()?,
                    "minthreshold" => {
                        least = Some(v.to_f64()?);
                        k = None
                    }
                    "statistic" => {
                        stat = fiduwave_dsp::measure::ChangeStatistic::parse(&v.to_text()?.to_ascii_lowercase())
                            .ok_or_else(|| MlError::msg("findchangepts: unknown statistic"))?
                    }
                    other => return Err(no_option("findchangepts", other)),
                }
            }
            let pts = fiduwave_dsp::measure::findchangepts(&x, stat, k, least, apart);
            ret(Value::row(pts.iter().map(|p| *p as f64 + 1.0).collect()))
        }
    );
    reg!(t, "cusum", "[iupper, ilower] = cusum(x)", "Cumulative-sum control chart change points.", "signal", |_, args, _| {
        let x = arg_vec(&args, 0, "cusum")?;
        let climit = opt_f64(&args, 1, 5.0)?;
        let mshift = opt_f64(&args, 2, 1.0)?;
        let (up, lo, _, _) = fiduwave_dsp::measure::cusum(&x, climit, mshift, None);
        Ok(vec![Value::row(up.iter().map(|p| *p as f64 + 1.0).collect()), Value::row(lo.iter().map(|p| *p as f64 + 1.0).collect())])
    });
    reg!(t, "instfreq", "[f, t] = instfreq(x, fs)", "Instantaneous frequency from the spectrogram.", "signal", |_, args, _| {
        let x = arg_vec(&args, 0, "instfreq")?;
        let fs = opt_f64(&args, 1, 1.0)?;
        let n = (x.len() / 16).clamp(16, 1024);
        let (tt, f, _) = fiduwave_dsp::measure::inst_freq_bw(&x, fs, n, n / 2)?;
        Ok(vec![Value::col(f), Value::col(tt)])
    });
    reg!(t, "statelevels", "levels = statelevels(x)", "The two state levels of a bilevel waveform.", "signal", |_, args, _| {
        let x = arg_vec(&args, 0, "statelevels")?;
        let (lo, hi) = fiduwave_dsp::measure::statelevels(&x);
        ret(Value::row(vec![lo, hi]))
    });
    reg!(t, "zerocrossrate", "zerocrossrate(x)", "Fraction of sign changes.", "signal", |_, args, _| {
        let x = arg_vec(&args, 0, "zerocrossrate")?;
        ret_num(fiduwave_dsp::stats::zero_crossings(&x) as f64 / x.len().max(1) as f64)
    });

    // ---- wavelets and decomposition
    reg!(
        t,
        "wavedec",
        "[c, l] = wavedec(x, n, 'db4')",
        "Multilevel discrete wavelet decomposition (MATLAB coefficient layout).",
        "wavelets",
        wavedec_fn
    );
    reg!(t, "waverec", "x = waverec(c, l, 'db4')", "Reconstruction from wavedec coefficients.", "wavelets", waverec_fn);
    reg!(t, "appcoef", "a = appcoef(c, l, 'db4')", "Approximation coefficients at the coarsest level.", "wavelets", |_, args, _| {
        let c = arg_vec(&args, 0, "appcoef")?;
        let l = arg_vec(&args, 1, "appcoef")?;
        let (a, _) = split_wavedec(&c, &l);
        ret(Value::row(a))
    });
    reg!(t, "detcoef", "d = detcoef(c, l, level)", "Detail coefficients at a level.", "wavelets", |_, args, _| {
        let c = arg_vec(&args, 0, "detcoef")?;
        let l = arg_vec(&args, 1, "detcoef")?;
        let (_, details) = split_wavedec(&c, &l);
        let level = opt_usize(&args, 2, 1)?;
        let d = details.get(level.saturating_sub(1)).cloned().unwrap_or_default();
        ret(Value::row(d))
    });
    reg!(t, "dwt", "[cA, cD] = dwt(x, 'db4')", "Single-level discrete wavelet transform.", "wavelets", |_, args, _| {
        let x = arg_vec(&args, 0, "dwt")?;
        let wname = arg_str(&args, 1, "dwt")?;
        let w = fiduwave_dsp::wavelet::Wavelet::parse(&wname).ok_or_else(|| MlError::msg(format!("Unknown wavelet '{wname}'.")))?;
        let bank = w.filters();
        let (a, d) = fiduwave_dsp::wavelet::dwt(&x, &bank, fiduwave_dsp::wavelet::Extension::Symmetric);
        Ok(vec![Value::row(a), Value::row(d)])
    });
    reg!(t, "idwt", "x = idwt(cA, cD, 'db4')", "Single-level inverse discrete wavelet transform.", "wavelets", |_, args, _| {
        let a = arg_vec(&args, 0, "idwt")?;
        let d = arg_vec(&args, 1, "idwt")?;
        let wname = arg_str(&args, 2, "idwt")?;
        let w = fiduwave_dsp::wavelet::Wavelet::parse(&wname).ok_or_else(|| MlError::msg(format!("Unknown wavelet '{wname}'.")))?;
        let bank = w.filters();
        let n = opt_usize(&args, 3, 2 * a.len() - bank.len() + 2)?;
        ret(Value::row(fiduwave_dsp::wavelet::idwt(&a, &d, &bank, fiduwave_dsp::wavelet::Extension::Symmetric, n)))
    });
    reg!(
        t,
        "wdenoise",
        "wdenoise(x, level, 'Wavelet', 'sym4', 'DenoisingMethod', 'Bayes'|'SURE'|'UniversalThreshold')",
        "Wavelet denoising.",
        "wavelets",
        wdenoise_fn
    );
    reg!(
        t,
        "wden",
        "wden(x, 'rigrsure'|'sqtwolog'|'heursure'|'minimaxi', 's'|'h', 'mln'|'sln'|'one', level, 'db4')",
        "Wavelet denoising (classic interface).",
        "wavelets",
        |_, args, _| {
            need(&args, 6, "wden")?;
            let x = arg_vec(&args, 0, "wden")?;
            let rule = match arg_str(&args, 1, "wden")?.as_str() {
                "sqtwolog" => fiduwave_dsp::wavelet::ThresholdRule::Universal,
                "heursure" => fiduwave_dsp::wavelet::ThresholdRule::Heursure,
                "minimaxi" => fiduwave_dsp::wavelet::ThresholdRule::Minimaxi,
                _ => fiduwave_dsp::wavelet::ThresholdRule::Rigrsure,
            };
            let soft = arg_str(&args, 2, "wden")? == "s";
            let scale = match arg_str(&args, 3, "wden")?.as_str() {
                "one" => fiduwave_dsp::wavelet::NoiseScale::One,
                "sln" => fiduwave_dsp::wavelet::NoiseScale::Sln,
                _ => fiduwave_dsp::wavelet::NoiseScale::Mln,
            };
            let level = arg_usize(&args, 4, "wden")?;
            let wname = arg_str(&args, 5, "wden")?;
            let w = fiduwave_dsp::wavelet::Wavelet::parse(&wname).ok_or_else(|| MlError::msg(format!("Unknown wavelet '{wname}'.")))?;
            let (y, _) = fiduwave_dsp::wavelet::wden(&x, w, level, fiduwave_dsp::wavelet::Extension::Periodic, rule, soft, scale, 1.0)?;
            ret(args[0].same_orientation(y))
        }
    );
    reg!(
        t,
        "cwt",
        "[wt, f] = cwt(x, fs), cwt(x, 'amor', fs)",
        "Continuous wavelet transform (Morse by default); plots the scalogram when no output is requested.",
        "wavelets",
        cwt_fn
    );
    reg!(
        t,
        "modwt",
        "w = modwt(x, 'db4', level)",
        "Maximal overlap discrete wavelet transform (one row per level plus the scaling row).",
        "wavelets",
        |_, args, _| {
            let x = arg_vec(&args, 0, "modwt")?;
            let wname = opt_str(&args, 1).unwrap_or_else(|| "sym4".into());
            let w = fiduwave_dsp::wavelet::Wavelet::parse(&wname).ok_or_else(|| MlError::msg(format!("Unknown wavelet '{wname}'.")))?;
            let level = opt_usize(&args, 2, ((x.len() as f64).log2().floor() as usize).max(1).min(8))?;
            let rows = fiduwave_dsp::wavelet::modwt(&x, w, level)?;
            ret(Value::Num(Matrix::from_rows(&rows)))
        }
    );
    reg!(t, "imodwt", "x = imodwt(w, 'db4')", "Inverse MODWT.", "wavelets", |_, args, _| {
        let m = arg_mat(&args, 0, "imodwt")?;
        let wname = opt_str(&args, 1).unwrap_or_else(|| "sym4".into());
        let w = fiduwave_dsp::wavelet::Wavelet::parse(&wname).ok_or_else(|| MlError::msg(format!("Unknown wavelet '{wname}'.")))?;
        ret(Value::row(fiduwave_dsp::wavelet::imodwt(&m.to_rows(), w)?))
    });
    reg!(
        t,
        "wnoise",
        "x = wnoise('heavisine', n), [x, xn] = wnoise('blocks', n, snr)",
        "Test signals of the wavelet toolbox (blocks, bumps, heavisine, doppler) with 2^n points, or n points when n is above 20. With a third number the second output is the signal with noise.",
        "wavelets",
        wnoise_fn
    );
    reg!(t, "emd", "[imf, residual] = emd(x)", "Empirical mode decomposition (one column per IMF).", "wavelets", emd_fn);
    reg!(t, "vmd", "[imf, residual] = vmd(x, 'NumIMFs', k)", "Variational mode decomposition.", "wavelets", vmd_fn);
    reg!(t, "pca", "[coeff, score, latent, explained] = pca(X)", "Principal component analysis of the columns of X.", "wavelets", pca_fn);
    reg!(t, "kmeans", "[idx, C] = kmeans(X, k)", "k-means clustering of the rows of X.", "wavelets", kmeans_fn);

    // ---- windows and waveforms
    for (name, help) in [
        ("hamming", "Hamming window."),
        ("hann", "Hann window."),
        ("hanning", "Hann window."),
        ("blackman", "Blackman window."),
        ("bartlett", "Bartlett window."),
        ("triang", "Triangular window."),
        ("rectwin", "Rectangular window."),
        ("boxcar", "Rectangular window."),
        ("blackmanharris", "Blackman-Harris window."),
        ("nuttallwin", "Nuttall window."),
        ("flattopwin", "Flat-top window."),
        ("bohmanwin", "Bohman window."),
        ("parzenwin", "Parzen window."),
        ("barthannwin", "Bartlett-Hann window."),
    ] {
        let f: super::BuiltinFn = match name {
            "hamming" => |_, a, _| ret(Value::col(window_from("hamming", arg_usize(&a, 0, "hamming")?, None)?)),
            "hann" | "hanning" => |_, a, _| ret(Value::col(window_from("hann", arg_usize(&a, 0, "hann")?, None)?)),
            "blackman" => |_, a, _| ret(Value::col(window_from("blackman", arg_usize(&a, 0, "blackman")?, None)?)),
            "bartlett" => |_, a, _| ret(Value::col(window_from("bartlett", arg_usize(&a, 0, "bartlett")?, None)?)),
            "triang" => |_, a, _| ret(Value::col(window_from("triang", arg_usize(&a, 0, "triang")?, None)?)),
            "rectwin" | "boxcar" => |_, a, _| ret(Value::col(window_from("rectwin", arg_usize(&a, 0, "rectwin")?, None)?)),
            "blackmanharris" => |_, a, _| ret(Value::col(window_from("blackmanharris", arg_usize(&a, 0, "blackmanharris")?, None)?)),
            "nuttallwin" => |_, a, _| ret(Value::col(window_from("nuttallwin", arg_usize(&a, 0, "nuttallwin")?, None)?)),
            "flattopwin" => |_, a, _| ret(Value::col(window_from("flattopwin", arg_usize(&a, 0, "flattopwin")?, None)?)),
            "bohmanwin" => |_, a, _| ret(Value::col(window_from("bohmanwin", arg_usize(&a, 0, "bohmanwin")?, None)?)),
            "parzenwin" => |_, a, _| ret(Value::col(window_from("parzenwin", arg_usize(&a, 0, "parzenwin")?, None)?)),
            _ => |_, a, _| ret(Value::col(window_from("barthannwin", arg_usize(&a, 0, "barthannwin")?, None)?)),
        };
        t.push(Builtin { name, func: f, signature: "w = name(n)", help, category: "windows" });
    }
    reg!(t, "kaiser", "kaiser(n, beta)", "Kaiser window.", "windows", |_, a, _| ret(Value::col(window_from(
        "kaiser",
        arg_usize(&a, 0, "kaiser")?,
        Some(opt_f64(&a, 1, 0.5)?)
    )?)));
    reg!(t, "tukeywin", "tukeywin(n, r)", "Tukey (tapered cosine) window.", "windows", |_, a, _| ret(Value::col(window_from(
        "tukeywin",
        arg_usize(&a, 0, "tukeywin")?,
        Some(opt_f64(&a, 1, 0.5)?)
    )?)));
    reg!(t, "gausswin", "gausswin(n, alpha)", "Gaussian window.", "windows", |_, a, _| ret(Value::col(window_from(
        "gausswin",
        arg_usize(&a, 0, "gausswin")?,
        Some(opt_f64(&a, 1, 2.5)?)
    )?)));
    reg!(t, "chebwin", "chebwin(n, r)", "Dolph-Chebyshev window with r dB sidelobes.", "windows", |_, a, _| ret(Value::col(window_from(
        "chebwin",
        arg_usize(&a, 0, "chebwin")?,
        Some(opt_f64(&a, 1, 100.0)?)
    )?)));
    reg!(t, "window", "window('hann', n)", "A window by name.", "windows", |_, a, _| {
        let name = arg_str(&a, 0, "window")?;
        let n = arg_usize(&a, 1, "window")?;
        let p = opt_f64(&a, 2, f64::NAN)?;
        ret(Value::col(window_from(&name.to_ascii_lowercase(), n, if p.is_nan() { None } else { Some(p) })?))
    });
    reg!(t, "enbw", "enbw(w)", "Equivalent noise bandwidth of a window in bins.", "windows", |_, a, _| ret_num(fiduwave_dsp::measure::enbw_bins(
        &arg_vec(&a, 0, "enbw")?
    )));
    reg!(t, "chirp", "chirp(t, f0, t1, f1, 'linear'|'quadratic'|'logarithmic')", "Swept-frequency cosine.", "waveforms", |_, args, _| {
        let tt = arg_mat(&args, 0, "chirp")?;
        let f0 = opt_f64(&args, 1, 0.0)?;
        let t1 = opt_f64(&args, 2, 1.0)?;
        let f1 = opt_f64(&args, 3, 100.0)?;
        let method = opt_str(&args, 4).unwrap_or_else(|| "linear".into()).to_ascii_lowercase();
        let phi = opt_f64(&args, 5, 0.0)?.to_radians();
        let y = tt.map(|tv| {
            let phase = match method.as_str() {
                "quadratic" => 2.0 * std::f64::consts::PI * (f0 * tv + (f1 - f0) / (3.0 * t1 * t1) * tv.powi(3)),
                "logarithmic" | "log" => 2.0 * std::f64::consts::PI * f0 * t1 / (f1 / f0).ln() * ((f1 / f0).powf(tv / t1) - 1.0),
                _ => 2.0 * std::f64::consts::PI * (f0 * tv + (f1 - f0) / (2.0 * t1) * tv * tv),
            };
            (phase + phi).cos()
        });
        ret(Value::Num(y))
    });
    reg!(t, "square", "square(t, duty)", "Square wave of period 2 pi.", "waveforms", |_, args, _| {
        let tt = arg_mat(&args, 0, "square")?;
        let duty = opt_f64(&args, 1, 50.0)? / 100.0;
        ret(Value::Num(tt.map(move |v| {
            let p = (v / (2.0 * std::f64::consts::PI)).rem_euclid(1.0);
            if p < duty { 1.0 } else { -1.0 }
        })))
    });
    reg!(t, "sawtooth", "sawtooth(t, width)", "Sawtooth wave of period 2 pi (width 1 = rising ramp).", "waveforms", |_, args, _| {
        let tt = arg_mat(&args, 0, "sawtooth")?;
        let width = opt_f64(&args, 1, 1.0)?;
        ret(Value::Num(tt.map(move |v| {
            let p = (v / (2.0 * std::f64::consts::PI)).rem_euclid(1.0);
            if p < width { -1.0 + 2.0 * p / width.max(1e-12) } else { 1.0 - 2.0 * (p - width) / (1.0 - width).max(1e-12) }
        })))
    });
    reg!(t, "sinc", "sinc(x)", "sin(pi x) / (pi x).", "waveforms", |_, args, _| ret(Value::Num(arg_mat(&args, 0, "sinc")?.map(|v| if v == 0.0 {
        1.0
    } else {
        (std::f64::consts::PI * v).sin() / (std::f64::consts::PI * v)
    }))));
    reg!(t, "rectpuls", "rectpuls(t, w)", "Rectangular pulse of width w.", "waveforms", |_, args, _| {
        let tt = arg_vec(&args, 0, "rectpuls")?;
        let w = opt_f64(&args, 1, 1.0)?;
        ret(args[0].same_orientation(fiduwave_dsp::waveforms::rectpuls(&tt, w)))
    });
    reg!(t, "tripuls", "tripuls(t, w)", "Triangular pulse of width w.", "waveforms", |_, args, _| {
        let tt = arg_vec(&args, 0, "tripuls")?;
        let w = opt_f64(&args, 1, 1.0)?;
        ret(args[0].same_orientation(fiduwave_dsp::waveforms::tripuls(&tt, w, 0.0)))
    });
    reg!(t, "gauspuls", "gauspuls(t, fc, bw)", "Gaussian-modulated sinusoidal pulse.", "waveforms", |_, args, _| {
        let tt = arg_vec(&args, 0, "gauspuls")?;
        let fc = opt_f64(&args, 1, 1000.0)?;
        let bw = opt_f64(&args, 2, 0.5)?;
        ret(args[0].same_orientation(fiduwave_dsp::waveforms::gauspuls(&tt, fc, bw, -6.0)))
    });
    reg!(t, "vco", "vco(x, [fmin fmax], fs)", "Voltage-controlled oscillator.", "waveforms", |_, args, _| {
        let x = arg_vec(&args, 0, "vco")?;
        let f = arg_vec(&args, 1, "vco")?;
        let fs = opt_f64(&args, 2, 1.0)?;
        ret(args[0].same_orientation(fiduwave_dsp::waveforms::vco(&x, f[0], f.get(1).copied().unwrap_or(f[0]), fs)))
    });
    reg!(t, "awgn", "awgn(x, snr_db)", "Add white Gaussian noise at a signal-to-noise ratio in dB.", "waveforms", |interp, args, _| {
        let m = arg_mat(&args, 0, "awgn")?;
        let snr = arg_f64(&args, 1, "awgn")?;
        let p = m.re.iter().map(|v| v * v).sum::<f64>() / m.numel().max(1) as f64;
        let sigma = (p / 10f64.powf(snr / 10.0)).sqrt();
        let mut out = m.clone();
        for v in out.re.iter_mut() {
            *v += sigma * interp.rng.normal();
        }
        ret(Value::Num(out))
    });
    reg!(t, "pinknoise", "pinknoise(n)", "Pink (1/f) noise.", "waveforms", |interp, args, _| {
        let n = arg_usize(&args, 0, "pinknoise")?;
        let seed = interp.rng.next_u64();
        ret(Value::col(fiduwave_dsp::waveforms::colored_noise(n, fiduwave_dsp::waveforms::NoiseColor::parse("pink").unwrap(), seed)))
    });
    reg!(t, "buffer", "buffer(x, n, p)", "Frames of length n with overlap p, one per column.", "waveforms", |_, args, _| {
        let x = arg_vec(&args, 0, "buffer")?;
        let n = arg_usize(&args, 1, "buffer")?;
        let p = opt_usize(&args, 2, 0)?;
        let hop = n.saturating_sub(p).max(1);
        let frames: Vec<Vec<f64>> = (0..x.len()).step_by(hop).map(|s| (0..n).map(|k| x.get(s + k).copied().unwrap_or(0.0)).collect()).collect();
        let mut m = Matrix::zeros(n, frames.len());
        for (j, f) in frames.iter().enumerate() {
            for (i, v) in f.iter().enumerate() {
                m.set(i, j, *v);
            }
        }
        ret(Value::Num(m))
    });
    reg!(t, "modulate", "modulate(x, fc, fs, 'am'|'fm'|'pm')", "Modulate a signal onto a carrier.", "waveforms", |_, args, _| {
        let x = arg_vec(&args, 0, "modulate")?;
        let fc = arg_f64(&args, 1, "modulate")?;
        let fs = arg_f64(&args, 2, "modulate")?;
        let method = opt_str(&args, 3).unwrap_or_else(|| "am".into());
        let m = fiduwave_dsp::waveforms::Modulation::parse(&method).ok_or_else(|| MlError::msg("modulate: unknown method"))?;
        ret(args[0].same_orientation(fiduwave_dsp::waveforms::modulate(&x, fc, fs, m, opt_f64(&args, 4, 1.0)?)))
    });
    reg!(t, "demod", "demod(y, fc, fs, 'am'|'fm'|'pm')", "Demodulate a signal.", "waveforms", |_, args, _| {
        let y = arg_vec(&args, 0, "demod")?;
        let fc = arg_f64(&args, 1, "demod")?;
        let fs = arg_f64(&args, 2, "demod")?;
        let method = opt_str(&args, 3).unwrap_or_else(|| "am".into());
        let m = fiduwave_dsp::waveforms::Modulation::parse(&method).ok_or_else(|| MlError::msg("demod: unknown method"))?;
        ret(args[0].same_orientation(fiduwave_dsp::waveforms::demodulate(&y, fc, fs, m, opt_f64(&args, 4, 1.0)?)?))
    });

    // ---- polynomials
    reg!(
        t,
        "polyfit",
        "p = polyfit(x, y, n), [p, S] = polyfit(x, y, n)",
        "Least-squares polynomial fit (coefficients in descending powers).",
        "signal",
        polyfit_fn
    );
    reg!(t, "polyval", "polyval(p, x)", "Evaluate a polynomial (descending powers).", "signal", polyval_fn);
    reg!(t, "roots", "roots(p)", "Roots of a polynomial.", "signal", |_, args, _| {
        let p = arg_vec(&args, 0, "roots")?;
        let r = transforms::polynomial_roots(&p);
        ret(Value::Num(complex_matrix_from(&r, r.len(), 1)))
    });
    reg!(t, "poly", "poly(r), poly(A)", "Polynomial with the given roots (or the characteristic polynomial of a matrix).", "signal", |_, args, _| {
        let m = arg_mat(&args, 0, "poly")?;
        if m.rows == m.cols && m.rows > 1 {
            let ev = fiduwave_dsp::matrix::eigenvalues(&fiduwave_dsp::linalg::Mat::from_rows(&m.to_rows()))?;
            return ret(Value::row(fiduwave_dsp::filtana::poly_from_roots(&ev)));
        }
        let r = to_complex_vec(&m);
        ret(Value::row(fiduwave_dsp::filtana::poly_from_roots(&r)))
    });
    reg!(t, "polyder", "polyder(p)", "Derivative of a polynomial.", "signal", |_, args, _| ret(Value::row(fiduwave_dsp::numerics::polyder(
        &arg_vec(&args, 0, "polyder")?
    ))));
    reg!(t, "polyint", "polyint(p), polyint(p, k)", "Integral of a polynomial.", "signal", |_, args, _| {
        let p = arg_vec(&args, 0, "polyint")?;
        let k = opt_f64(&args, 1, 0.0)?;
        ret(Value::row(fiduwave_dsp::numerics::polyint(&p, k)))
    });
    reg!(t, "cellfun_len", "cellfun_len(c)", "Length of every cell.", "signal", |_, args, _| {
        match &args[0] {
            Value::Cell(c) => ret(Value::Num(Matrix::new(c.rows, c.cols, c.items.iter().map(|v| v.numel() as f64).collect()))),
            _ => ret(Value::scalar(0.0)),
        }
    });
    let _ = Cell::empty();
}
