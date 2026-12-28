//! Spectral estimators and spectrum analysis: periodogram, multitaper, autoregressive,
//! Lomb–Scargle (uneven samples / RR series), band powers, spectral peak and shape, aperiodic fit.

use super::{measured_pairs, scalars_output, simple, simple_with_facts};
use crate::{BlockDef, Category, ParamDef, RunInput, Scalar, StepOutput, Value};
use fiduwave_dsp::fir::Window;
use fiduwave_dsp::psd;
use fiduwave_dsp::spectral::{Detrend, Scaling, Spectrum, periodogram, welch};
use fiduwave_signal_model::{DataKind, Params, ParamsExt};
use std::collections::BTreeMap;

fn spectrum_facts(f: &fiduwave_signal_model::SignalFacts, _p: &Params) -> fiduwave_signal_model::SignalFacts {
    let mut g = f.clone();
    g.kind = DataKind::Spectrum;
    g
}

fn finish_spectrum(input: &RunInput, spec: Spectrum, block: &str) -> StepOutput {
    let mut facts = input.facts.clone();
    facts.kind = DataKind::Spectrum;
    let peak = spec.peak_frequency(spec.resolution_hz.max(1e-9), spec.freqs_hz.last().copied().unwrap_or(0.0)).unwrap_or(f64::NAN);
    let total = spec.band_power(0.0, spec.freqs_hz.last().copied().unwrap_or(0.0));
    let mut out = StepOutput::new(Value::Spectrum(spec.clone()), facts);
    out.scalars.insert("peak_frequency_hz".into(), Scalar::new(peak, "Hz", format!("{block}.out.peak_frequency_hz")));
    let unit = match input.value {
        Value::Signal(c) => super::squared(c.unit),
        Value::Rr(_) | Value::Peaks { .. } => "ms²".into(),
        _ => String::new(),
    };
    out.scalars.insert("total_power".into(), Scalar::new(total, &unit, format!("{block}.out.total_power")));
    out.scalars.insert("resolution_hz".into(), Scalar::new(spec.resolution_hz, "Hz", format!("{block}.out.resolution_hz")));
    out
}

fn run_periodogram(input: &RunInput, p: &Params) -> Result<StepOutput, String> {
    let ch = input.signal()?;
    let detrend = match p.str_or("detrend", "constant") {
        "linear" => Detrend::Linear,
        "none" => Detrend::None,
        _ => Detrend::Constant,
    };
    let scaling = if p.str_or("scaling", "density") == "spectrum" { Scaling::Spectrum } else { Scaling::Density };
    let spec = periodogram(&ch.data, ch.fs, detrend, scaling).map_err(|e| e.to_string())?;
    Ok(finish_spectrum(input, spec, "spectrum.periodogram"))
}

fn run_multitaper(input: &RunInput, p: &Params) -> Result<StepOutput, String> {
    let ch = input.signal()?;
    let nw = p.f64_or("time_bandwidth", 4.0);
    let k = p.usize_or("n_tapers", 7).max(1);
    let n = ch.len();
    let tapers = if p.str_or("taper", "dpss") == "sine" { psd::sine_tapers(n, k) } else { psd::dpss(n, nw, k).map_err(|e| e.to_string())? };
    let nfft = p.usize_or("nfft", 0);
    let spec = psd::multitaper(&ch.data, ch.fs, &tapers, if nfft == 0 { None } else { Some(nfft) }).map_err(|e| e.to_string())?;
    Ok(finish_spectrum(input, spec, "spectrum.multitaper"))
}

fn run_ar(input: &RunInput, p: &Params) -> Result<StepOutput, String> {
    let ch = input.signal()?;
    let order = p.usize_or("order", 16).clamp(1, 200);
    let (a, sigma2) = if p.str_or("method", "burg") == "yule_walker" { psd::yule_walker(&ch.data, order) } else { psd::burg(&ch.data, order) }
        .map_err(|e| e.to_string())?;
    let spec = psd::ar_spectrum(&a, sigma2, ch.fs, p.usize_or("points", 512).clamp(8, 65536));
    let mut out = finish_spectrum(input, spec, "spectrum.ar");
    out.scalars.insert("prediction_error".into(), Scalar::new(sigma2, "", "spectrum.ar.out.prediction_error"));
    out.text = Some(format!("AR({order}) coefficients a[0..]: {}", a.iter().map(|v| format!("{v:.5}")).collect::<Vec<_>>().join(", ")));
    Ok(out)
}

fn run_lomb(input: &RunInput, p: &Params) -> Result<StepOutput, String> {
    let (t, y): (Vec<f64>, Vec<f64>) = match input.value {
        Value::Rr(r) => (r.t_s.clone(), r.rr_ms.clone()),
        Value::Signal(c) => ((0..c.len()).map(|i| c.time_of(i)).collect(), c.data.clone()),
        Value::Peaks { idx, fs, .. } => {
            (idx.windows(2).map(|w| w[1] as f64 / fs).collect(), idx.windows(2).map(|w| (w[1] - w[0]) as f64 / fs * 1000.0).collect())
        }
        other => return Err(format!("Lomb–Scargle needs RR intervals or a signal, got {}", other.summary())),
    };
    // made for samples with gaps between them: what is missing is simply not there
    let (t, y) = measured_pairs(&t, &y);
    let fmin = p.f64_or("f_min_hz", 0.003);
    // regular samples say nothing above half their rate
    let limit = if let Value::Signal(c) = input.value { c.fs / 2.0 } else { f64::INFINITY };
    let fmax = p.f64_or("f_max_hz", 0.5).min(limit);
    let df = p.f64_or("resolution_hz", 0.001);
    if fmax <= fmin || df <= 0.0 {
        return Err("frequency range must be ascending with a positive step".into());
    }
    let n = ((fmax - fmin) / df) as usize + 1;
    let freqs: Vec<f64> = (0..n).map(|k| fmin + k as f64 * df).collect();
    let spec = psd::lomb_scargle(&t, &y, &freqs, p.bool_or("psd_scaling", true)).map_err(|e| e.to_string())?;
    Ok(finish_spectrum(input, spec, "spectrum.lomb_scargle"))
}

fn run_band_powers(input: &RunInput, p: &Params) -> Result<StepOutput, String> {
    let spec = input.value.as_spectrum().ok_or("this block needs a spectrum (run a spectrum block first)")?;
    let bands_text = p.str_or("bands", "delta:0.5-4, theta:4-8, alpha:8-13, beta:13-30, gamma:30-45");
    let mut out = BTreeMap::new();
    let mut parsed: Vec<(String, f64, f64)> = Vec::new();
    for item in bands_text.split(',') {
        let item = item.trim();
        if item.is_empty() {
            continue;
        }
        let (name, range) = item.split_once(':').unwrap_or(("band", item));
        let (lo, hi) = range.split_once('-').ok_or_else(|| format!("band '{item}' must look like name:low-high"))?;
        let lo: f64 = lo.trim().parse().map_err(|_| format!("bad band edge in '{item}'"))?;
        let hi: f64 = hi.trim().parse().map_err(|_| format!("bad band edge in '{item}'"))?;
        parsed.push((name.trim().to_string(), lo, hi));
    }
    if parsed.is_empty() {
        return Err("no bands given".into());
    }
    let total_lo = parsed.iter().map(|b| b.1).fold(f64::INFINITY, f64::min);
    let total_hi = parsed.iter().map(|b| b.2).fold(0.0, f64::max);
    let total = spec.band_power(total_lo, total_hi).max(1e-300);
    for (name, lo, hi) in &parsed {
        let pwr = spec.band_power(*lo, *hi);
        out.insert(format!("{name}_abs"), pwr);
        out.insert(format!("{name}_rel"), pwr / total);
        out.insert(format!("{name}_peak_hz"), spec.peak_frequency(*lo, *hi).unwrap_or(f64::NAN));
    }
    out.insert("total_power".into(), total);
    if parsed.len() >= 2 {
        out.insert(
            format!("{}_{}_ratio", parsed[0].0, parsed[1].0),
            out[&format!("{}_abs", parsed[0].0)] / out[&format!("{}_abs", parsed[1].0)].max(1e-300),
        );
    }
    let mut o = scalars_output(input, "spectrum.band_powers", "", &out)
        .with_unit(&super::squared(input.facts.unit), |key| key.ends_with("_abs") || key == "total_power");
    o.extra = Some(Value::Spectrum(spec.clone()));
    Ok(o)
}

fn run_peak(input: &RunInput, p: &Params) -> Result<StepOutput, String> {
    let spec = input.value.as_spectrum().ok_or("this block needs a spectrum")?;
    let lo = p.f64_or("low_hz", 0.0);
    let hi = p.f64_or("high_hz", spec.freqs_hz.last().copied().unwrap_or(1.0));
    let peak = spec.peak_frequency(lo, hi).ok_or("no bins in the requested range")?;
    let idx = spec.freqs_hz.iter().position(|f| *f == peak).unwrap_or(0);
    let ppow = spec.power[idx];
    // SNR: peak against the median power in the range (excluding ±2 bins)
    let bg: Vec<f64> = spec
        .freqs_hz
        .iter()
        .zip(&spec.power)
        .enumerate()
        .filter(|(i, (f, _))| **f >= lo && **f <= hi && i.abs_diff(idx) > 2)
        .map(|(_, (_, p))| *p)
        .collect();
    let med = fiduwave_dsp::stats::median(&bg).max(1e-300);
    // half-power bandwidth
    let half = ppow / 2.0;
    let mut a = idx;
    while a > 0 && spec.power[a] > half {
        a -= 1;
    }
    let mut b = idx;
    while b + 1 < spec.power.len() && spec.power[b] > half {
        b += 1;
    }
    let mut out = BTreeMap::new();
    out.insert("peak_frequency_hz".into(), peak);
    out.insert("peak_power".into(), ppow);
    out.insert("snr_db".into(), 10.0 * (ppow / med).log10());
    out.insert("bandwidth_3db_hz".into(), spec.freqs_hz[b] - spec.freqs_hz[a]);
    out.insert("q_factor".into(), peak / (spec.freqs_hz[b] - spec.freqs_hz[a]).max(1e-9));
    let mut o = scalars_output(input, "spectrum.peak", "", &out);
    o.extra = Some(Value::Spectrum(spec.clone()));
    Ok(o)
}

fn run_shape(input: &RunInput, p: &Params) -> Result<StepOutput, String> {
    let spec = input.value.as_spectrum().ok_or("this block needs a spectrum")?;
    let lo = p.f64_or("low_hz", 0.0);
    let hi = p.f64_or("high_hz", spec.freqs_hz.last().copied().unwrap_or(1.0));
    let (f, pw): (Vec<f64>, Vec<f64>) = spec.freqs_hz.iter().zip(&spec.power).filter(|(f, _)| **f >= lo && **f <= hi).map(|(a, b)| (*a, *b)).unzip();
    let sh = fiduwave_dsp::features::spectral_shape(&f, &pw);
    let mut out = BTreeMap::new();
    out.insert("centroid_hz".into(), sh.centroid_hz);
    out.insert("bandwidth_hz".into(), sh.bandwidth_hz);
    out.insert("rolloff_hz".into(), sh.rolloff_hz);
    out.insert("flatness".into(), sh.flatness);
    out.insert("crest".into(), sh.crest);
    out.insert("entropy".into(), sh.entropy);
    out.insert("edge_95_hz".into(), fiduwave_biosignal::eeg::spectral_edge(spec, lo, hi, 0.95));
    out.insert("median_frequency_hz".into(), fiduwave_biosignal::eeg::spectral_edge(spec, lo, hi, 0.5));
    let mut o = scalars_output(input, "spectrum.shape", "", &out);
    o.extra = Some(Value::Spectrum(spec.clone()));
    Ok(o)
}

fn run_aperiodic(input: &RunInput, p: &Params) -> Result<StepOutput, String> {
    let spec = input.value.as_spectrum().ok_or("this block needs a spectrum")?;
    let lo = p.f64_or("low_hz", 1.0);
    let hi = p.f64_or("high_hz", 40.0);
    let ap = fiduwave_biosignal::eeg::aperiodic_fit(spec, lo, hi).map_err(|e| e.to_string())?;
    let mut out = BTreeMap::new();
    out.insert("offset_log10".into(), ap.offset);
    out.insert("exponent".into(), ap.exponent);
    out.insert("r_squared".into(), ap.r_squared);
    out.insert("n_peaks".into(), ap.peaks.len() as f64);
    for (i, (f, h, bw)) in ap.peaks.iter().enumerate().take(5) {
        out.insert(format!("peak{}_hz", i + 1), *f);
        out.insert(format!("peak{}_height_log10", i + 1), *h);
        out.insert(format!("peak{}_bandwidth_hz", i + 1), *bw);
    }
    let mut o = scalars_output(input, "spectrum.aperiodic", "", &out);
    // the fit as a spectrum for overlay
    let fit_spec = Spectrum {
        freqs_hz: spec.freqs_hz.iter().copied().filter(|f| *f >= lo.max(1e-6) && *f <= hi).collect(),
        power: ap.fit_log10.iter().map(|v| 10f64.powf(*v)).collect(),
        resolution_hz: spec.resolution_hz,
        n_segments: 1,
    };
    o.extra = Some(Value::Spectrum(fit_spec));
    Ok(o.with_text(format!(
        "log10 P(f) = {:.3} − {:.3}·log10 f  (R² = {:.3})\npeaks: {}",
        ap.offset,
        ap.exponent,
        ap.r_squared,
        ap.peaks.iter().map(|(f, h, bw)| format!("{f:.2} Hz (+{h:.2} log10, bw {bw:.2} Hz)")).collect::<Vec<_>>().join(", ")
    )))
}

fn run_welch_options(input: &RunInput, p: &Params) -> Result<StepOutput, String> {
    let ch = input.signal()?;
    let window = Window::parse(p.str_or("window", "hann")).unwrap_or(Window::Hann);
    let nperseg = ((p.f64_or("segment_s", 4.0) * ch.fs) as usize).max(8).min(ch.len());
    let overlap = p.f64_or("overlap", 0.5).clamp(0.0, 0.95);
    let noverlap = (nperseg as f64 * overlap) as usize;
    let nfft = p.usize_or("nfft", 0);
    let detrend = match p.str_or("detrend", "constant") {
        "linear" => Detrend::Linear,
        "none" => Detrend::None,
        _ => Detrend::Constant,
    };
    let spec = welch(&ch.data, ch.fs, window, nperseg, Some(noverlap), if nfft == 0 { None } else { Some(nfft) }, detrend, Scaling::Density)
        .map_err(|e| e.to_string())?;
    let mut out = finish_spectrum(input, spec.clone(), "spectrum.welch_full");
    out.scalars.insert("n_segments".into(), Scalar::new(spec.n_segments as f64, "", "spectrum.welch_full.out.n_segments"));
    Ok(out)
}

pub fn blocks() -> Vec<BlockDef> {
    let spec_outputs = vec!["peak_frequency_hz", "total_power", "resolution_hz"];
    vec![
        simple_with_facts(
            "spectrum.periodogram",
            "Periodogram",
            Category::Spectrum,
            "Schuster 1898; SciPy periodogram",
            DataKind::Samples,
            DataKind::Spectrum,
            vec![
                ParamDef::choice("detrend", "constant", &["linear"], &["none", "constant", "linear"]),
                ParamDef::choice("scaling", "density", &[], &["density", "spectrum"]).advanced(),
            ],
            spec_outputs.clone(),
            vec![],
            spectrum_facts,
            run_periodogram,
        ),
        simple_with_facts(
            "spectrum.welch_full",
            "Welch PSD (all windows)",
            Category::Spectrum,
            "Welch 1967",
            DataKind::Samples,
            DataKind::Spectrum,
            vec![
                ParamDef::num("segment_s", 4.0, &[2.0, 8.0], 0.01, 1e5),
                ParamDef::num("overlap", 0.5, &[0.0, 0.75], 0.0, 0.95),
                ParamDef::choice("window", "hann", &["hamming", "blackman"], &Window::ALL),
                ParamDef::choice("detrend", "constant", &[], &["none", "constant", "linear"]).advanced(),
                ParamDef::int("nfft", 0, &[], 0, 1 << 24).advanced(),
            ],
            vec!["peak_frequency_hz", "total_power", "resolution_hz", "n_segments"],
            vec![],
            spectrum_facts,
            run_welch_options,
        ),
        simple_with_facts(
            "spectrum.multitaper",
            "Multitaper PSD",
            Category::Spectrum,
            "Thomson 1982; Riedel & Sidorenko 1995",
            DataKind::Samples,
            DataKind::Spectrum,
            vec![
                ParamDef::choice("taper", "dpss", &["sine"], &["dpss", "sine"]),
                ParamDef::num("time_bandwidth", 4.0, &[3.0, 5.0], 1.0, 50.0),
                ParamDef::int("n_tapers", 7, &[5, 9], 1, 99),
                ParamDef::int("nfft", 0, &[], 0, 1 << 24).advanced(),
            ],
            spec_outputs.clone(),
            vec![],
            spectrum_facts,
            run_multitaper,
        ),
        simple_with_facts(
            "spectrum.ar",
            "Autoregressive PSD (Burg / Yule–Walker)",
            Category::Spectrum,
            "Burg 1967; Kay & Marple 1981",
            DataKind::Samples,
            DataKind::Spectrum,
            vec![
                ParamDef::choice("method", "burg", &["yule_walker"], &["burg", "yule_walker"]),
                ParamDef::int("order", 16, &[8, 24], 1, 200),
                ParamDef::int("points", 512, &[], 8, 65536).advanced(),
            ],
            vec!["peak_frequency_hz", "total_power", "resolution_hz", "prediction_error"],
            vec![],
            spectrum_facts,
            run_ar,
        ),
        simple_with_facts(
            "spectrum.lomb_scargle",
            "Lomb–Scargle (uneven samples)",
            Category::Spectrum,
            "Lomb 1976; Scargle 1982",
            DataKind::Any,
            DataKind::Spectrum,
            vec![
                ParamDef::num("f_min_hz", 0.003, &[], 0.0, 1e6),
                ParamDef::num("f_max_hz", 0.5, &[], 0.0001, 1e6),
                ParamDef::num("resolution_hz", 0.001, &[], 1e-7, 1e5),
                ParamDef::boolean("psd_scaling", true, &[]).advanced(),
            ],
            spec_outputs.clone(),
            vec!["GEN-008"],
            spectrum_facts,
            run_lomb,
        ),
        simple(
            "spectrum.band_powers",
            "Band powers (custom bands)",
            Category::Spectrum,
            "none",
            DataKind::Spectrum,
            DataKind::Scalars,
            vec![ParamDef::text("bands", "delta:0.5-4, theta:4-8, alpha:8-13, beta:13-30, gamma:30-45")],
            vec!["band_abs", "band_rel", "band_peak_hz", "total_power", "ratio"],
            vec!["GEN-008"],
            run_band_powers,
        ),
        simple(
            "spectrum.peak",
            "Spectral peak & SNR",
            Category::Spectrum,
            "none",
            DataKind::Spectrum,
            DataKind::Scalars,
            vec![ParamDef::num("low_hz", 0.0, &[], 0.0, 1e6), ParamDef::num("high_hz", 100.0, &[], 0.0, 1e6)],
            vec!["peak_frequency_hz", "peak_power", "snr_db", "bandwidth_3db_hz", "q_factor"],
            vec![],
            run_peak,
        ),
        simple(
            "spectrum.shape",
            "Spectral shape",
            Category::Spectrum,
            "none",
            DataKind::Spectrum,
            DataKind::Scalars,
            vec![ParamDef::num("low_hz", 0.0, &[], 0.0, 1e6), ParamDef::num("high_hz", 100.0, &[], 0.0, 1e6)],
            vec!["centroid_hz", "bandwidth_hz", "rolloff_hz", "flatness", "crest", "entropy", "edge_95_hz", "median_frequency_hz"],
            vec![],
            run_shape,
        ),
        simple(
            "spectrum.aperiodic",
            "Aperiodic (1/f) fit & peaks",
            Category::Spectrum,
            "Donoghue et al. 2020 (FOOOF), fixed mode",
            DataKind::Spectrum,
            DataKind::Scalars,
            vec![ParamDef::num("low_hz", 1.0, &[2.0], 0.01, 1e5), ParamDef::num("high_hz", 40.0, &[30.0], 0.1, 1e6)],
            vec!["offset_log10", "exponent", "r_squared", "n_peaks", "peak_hz", "peak_height_log10", "peak_bandwidth_hz"],
            vec![],
            run_aperiodic,
        ),
    ]
}
