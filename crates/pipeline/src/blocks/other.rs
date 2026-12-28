//! Spectrum, general peaks, PPG and EMG blocks.

use super::{facts_from_channel, fmt, py, show};
use crate::value::Scalar;
use crate::{BlockDef, Category, ParamDef, RunInput, StepOutput, Value};
use fiduwave_biosignal::emg::{OnsetParams, envelope, median_frequency, onsets, rms};
use fiduwave_biosignal::ppg::{PpgParams, detect_pulses};
use fiduwave_dsp::fir::Window;
use fiduwave_dsp::peaks::{PeakOptions, find_peaks};
use fiduwave_dsp::smooth::polyfit;
use fiduwave_dsp::spectral::{Detrend, Scaling, welch};
use fiduwave_dsp::stats;
use fiduwave_rules::DynamicFacts;
use fiduwave_signal_model::{DataKind, Event, EventSource, Params, ParamsExt, SignalFacts};
use std::collections::BTreeMap;

fn scalar_facts(f: &SignalFacts) -> SignalFacts {
    let mut g = f.clone();
    g.kind = DataKind::Scalars;
    g
}

fn run_welch(i: &RunInput, p: &Params) -> Result<StepOutput, String> {
    let ch = i.value.as_signal().ok_or("the spectrum needs a sampled signal")?;
    let nperseg = ((p.f64_or("window_s", 4.0) * ch.fs).round() as usize).max(8);
    let overlap = p.f64_or("overlap", 0.5).clamp(0.0, 0.95);
    let noverlap = (nperseg as f64 * overlap) as usize;
    let detrend = if p.str_or("detrend", "constant") == "linear" { Detrend::Linear } else { Detrend::Constant };
    let spec = welch(&ch.data, ch.fs, Window::Hann, nperseg, Some(noverlap), None, detrend, Scaling::Density).map_err(|e| e.to_string())?;
    let mut scalars = BTreeMap::new();
    scalars.insert("peak_hz".into(), Scalar::new(spec.peak_frequency(0.0, ch.fs / 2.0).unwrap_or(f64::NAN), "Hz", "spectrum.welch.out.peak_hz"));
    scalars.insert("total_power".into(), Scalar::new(spec.band_power(0.0, ch.fs / 2.0), &super::squared(ch.unit), "spectrum.welch.out.total_power"));
    let mut facts = i.facts.clone();
    facts.kind = DataKind::Spectrum;
    Ok(StepOutput {
        value: Value::Spectrum(spec),
        scalars,
        facts,
        dynamic: DynamicFacts::default(),
        events: Vec::new(),
        extra: None,
        quality: None,
        text: None,
        plots: Vec::new(),
    })
}

fn run_peaks(i: &RunInput, p: &Params) -> Result<StepOutput, String> {
    let ch = i.value.as_signal().ok_or("peak detection needs a sampled signal")?;
    let min_height = p.f64_or("min_height", 0.0);
    // without a number of its own a peak has to rise by a share of the usual swing, which suits a pulse
    // in volts as well as an EEG in microvolts
    let own = p.f64_or("min_prominence", 0.0);
    let swing = stats::percentile(&ch.data, 95.0) - stats::percentile(&ch.data, 5.0);
    let prominence = if own > 0.0 { own } else { p.f64_or("prominence_share", 0.5) * swing };
    let opts = PeakOptions {
        min_height: if min_height > 0.0 { Some(min_height) } else { None },
        min_distance: Some(((p.f64_or("min_distance_s", 0.2) * ch.fs).round() as usize).max(1)),
        min_prominence: Some(prominence),
        wlen: None,
    };
    let idx = find_peaks(&ch.data, &opts);
    let t_s: Vec<f64> = idx.iter().map(|&k| ch.time_of(k)).collect();
    let mean_interval = if t_s.len() > 1 { (t_s[t_s.len() - 1] - t_s[0]) / (t_s.len() - 1) as f64 } else { f64::NAN };
    let mut scalars = BTreeMap::new();
    scalars.insert("n_peaks".into(), Scalar::new(idx.len() as f64, "", "peaks.general.out.n_peaks"));
    scalars.insert("mean_interval_s".into(), Scalar::new(mean_interval, "s", "peaks.general.out.mean_interval_s"));
    scalars.insert("prominence_used".into(), Scalar::new(prominence, ch.unit.symbol(), "peaks.general.out.prominence_used"));
    let events = t_s
        .iter()
        .map(|&t| Event { time_s: t, label: "peak".into(), duration_s: None, channel: None, source: EventSource::Detector("peaks.general".into()) })
        .collect();
    let mut facts = i.facts.clone();
    facts.kind = DataKind::Peaks;
    Ok(StepOutput {
        value: Value::Peaks { idx, fs: ch.fs, t_s },
        scalars,
        facts,
        dynamic: DynamicFacts::default(),
        events,
        extra: None,
        quality: None,
        text: None,
        plots: Vec::new(),
    })
}

fn run_ppg(i: &RunInput, p: &Params) -> Result<StepOutput, String> {
    let ch = i.value.as_signal().ok_or("pulse detection needs a sampled PPG")?;
    let params = PpgParams {
        low_hz: p.f64_or("low_hz", 0.5),
        high_hz: p.f64_or("high_hz", 8.0),
        order: p.usize_or("order", 2),
        peak_window_ms: p.f64_or("peak_window_ms", 111.0),
        beat_window_ms: p.f64_or("beat_window_ms", 667.0),
        beta: 0.02,
    };
    let idx = detect_pulses(&ch.data, ch.fs, &params).map_err(|e| e.to_string())?;
    let t_s: Vec<f64> = idx.iter().map(|&k| ch.time_of(k)).collect();
    let rr = fiduwave_biosignal::hrv::RrSeries::from_peaks(&idx, ch.fs);
    let mean_rate = if rr.is_empty() { f64::NAN } else { 60000.0 / (rr.rr_ms.iter().sum::<f64>() / rr.len() as f64) };
    let mut scalars = BTreeMap::new();
    scalars.insert("n_pulses".into(), Scalar::new(idx.len() as f64, "pulses", "ppg.pulses.out.n_pulses"));
    scalars.insert("mean_pulse_rate".into(), Scalar::new(mean_rate, "bpm", "ppg.pulses.out.mean_pulse_rate"));
    let events = t_s
        .iter()
        .map(|&t| Event { time_s: t, label: "pulse".into(), duration_s: None, channel: None, source: EventSource::Detector("ppg.pulses".into()) })
        .collect();
    let mut facts = i.facts.clone();
    facts.kind = DataKind::Peaks;
    facts.signal_type = fiduwave_signal_model::SignalType::Ppg;
    facts.n_intervals = Some(rr.len());
    let dynamic = DynamicFacts {
        duration_s: Some(rr.duration_s),
        n_intervals: Some(rr.len()),
        rr_min_ms: rr.rr_ms.iter().cloned().reduce(f64::min),
        rr_max_ms: rr.rr_ms.iter().cloned().reduce(f64::max),
        ..Default::default()
    };
    Ok(StepOutput {
        value: Value::Peaks { idx, fs: ch.fs, t_s },
        scalars,
        facts,
        dynamic,
        events,
        extra: Some(Value::Rr(rr)),
        quality: None,
        text: None,
        plots: Vec::new(),
    })
}

fn run_envelope(i: &RunInput, p: &Params) -> Result<StepOutput, String> {
    let ch = i.value.as_signal().ok_or("the envelope needs a sampled EMG")?;
    let env = envelope(&ch.data, ch.fs, p.f64_or("cutoff_hz", 6.0), p.usize_or("order", 4)).map_err(|e| e.to_string())?;
    let mean = env.iter().sum::<f64>() / env.len().max(1) as f64;
    let max = env.iter().cloned().fold(f64::NEG_INFINITY, f64::max);
    let mut out = ch.clone();
    out.data = env;
    out.name = format!("{} envelope", ch.name);
    let mut facts = facts_from_channel(i.facts, &out);
    facts.rectified = true;
    facts.band = Some((0.0, p.f64_or("cutoff_hz", 6.0)));
    let unit = ch.unit.symbol();
    Ok(StepOutput::signal(out, facts)
        .with_scalar("mean_envelope", Scalar::new(mean, unit, "emg.envelope.out.mean_envelope"))
        .with_scalar("max_envelope", Scalar::new(max, unit, "emg.envelope.out.max_envelope")))
}

fn run_rms(i: &RunInput, p: &Params) -> Result<StepOutput, String> {
    let ch = i.value.as_signal().ok_or("RMS needs a sampled EMG")?;
    let r = rms(&ch.data, ch.fs, p.f64_or("window_s", 0.1));
    let mean = r.iter().sum::<f64>() / r.len().max(1) as f64;
    let max = r.iter().cloned().fold(f64::NEG_INFINITY, f64::max);
    let mut out = ch.clone();
    out.data = r;
    out.name = format!("{} RMS", ch.name);
    let mut facts = facts_from_channel(i.facts, &out);
    facts.rectified = true;
    let unit = ch.unit.symbol();
    Ok(StepOutput::signal(out, facts)
        .with_scalar("mean_rms", Scalar::new(mean, unit, "emg.rms.out.mean_rms"))
        .with_scalar("max_rms", Scalar::new(max, unit, "emg.rms.out.max_rms")))
}

fn run_onsets(i: &RunInput, p: &Params) -> Result<StepOutput, String> {
    let ch = i.value.as_signal().ok_or("onset detection needs an EMG envelope")?;
    let env = if i.facts.rectified { ch.data.clone() } else { envelope(&ch.data, ch.fs, 6.0, 4).map_err(|e| e.to_string())? };
    let bursts = onsets(
        &env,
        ch.fs,
        &OnsetParams {
            k_sd: p.f64_or("k_sd", 3.0),
            baseline_s: p.f64_or("baseline_s", 0.5),
            min_duration_s: p.f64_or("min_duration_s", 0.05),
            ..Default::default()
        },
    );
    let n = bursts.len();
    let mean_len = if n > 0 { bursts.iter().map(|(a, b)| b - a).sum::<f64>() / n as f64 } else { f64::NAN };
    let active = bursts.iter().map(|(a, b)| b - a).sum::<f64>() / ch.duration_s().max(1e-9);
    let mut scalars = BTreeMap::new();
    scalars.insert("n_bursts".into(), Scalar::new(n as f64, "", "emg.onsets.out.n_bursts"));
    scalars.insert("mean_burst_s".into(), Scalar::new(mean_len, "s", "emg.onsets.out.mean_burst_s"));
    scalars.insert("active_fraction".into(), Scalar::new(active, "", "emg.onsets.out.active_fraction"));
    let events = bursts
        .iter()
        .map(|(a, b)| Event {
            time_s: ch.start_s + a,
            label: "burst".into(),
            duration_s: Some(b - a),
            channel: None,
            source: EventSource::Detector("emg.onsets".into()),
        })
        .collect();
    Ok(StepOutput {
        value: Value::Scalars(scalars.clone()),
        scalars,
        facts: scalar_facts(i.facts),
        dynamic: DynamicFacts::default(),
        events,
        extra: None,
        quality: None,
        text: None,
        plots: Vec::new(),
    })
}

fn run_mdf(i: &RunInput, p: &Params) -> Result<StepOutput, String> {
    let ch = i.value.as_signal().ok_or("median frequency needs a sampled EMG")?;
    let w = ((p.f64_or("window_s", 1.0) * ch.fs).round() as usize).max(16);
    let mut t = Vec::new();
    let mut mdf = Vec::new();
    let mut k = 0;
    while k + w <= ch.data.len() {
        if let Some(f) = median_frequency(&ch.data[k..k + w], ch.fs) {
            t.push(ch.time_of(k + w / 2));
            mdf.push(f);
        }
        k += w;
    }
    if mdf.is_empty() {
        return Err("the recording is shorter than one window".into());
    }
    let mean = mdf.iter().sum::<f64>() / mdf.len() as f64;
    let slope = if mdf.len() >= 2 { polyfit(&t, &mdf, 1)[1] } else { f64::NAN };
    let mut scalars = BTreeMap::new();
    scalars.insert("median_frequency_hz".into(), Scalar::new(mean, "Hz", "emg.median_frequency.out.median_frequency_hz"));
    scalars.insert("slope_hz_per_s".into(), Scalar::new(slope, "Hz/s", "emg.median_frequency.out.slope_hz_per_s"));
    Ok(StepOutput {
        value: Value::Waveform { t_s: t, y: mdf, unit: fiduwave_signal_model::Unit::Hertz, name: "median frequency".into() },
        scalars,
        facts: scalar_facts(i.facts),
        dynamic: DynamicFacts::default(),
        events: Vec::new(),
        extra: None,
        quality: None,
        text: None,
        plots: Vec::new(),
    })
}

pub fn blocks() -> Vec<BlockDef> {
    vec![
        BlockDef {
            id: "spectrum.welch",
            name: "Power spectrum (Welch)",
            category: Category::Spectrum,
            citation: "Welch 1967",
            input: DataKind::Samples,
            output: DataKind::Spectrum,
            params: vec![
                ParamDef::num("window_s", 4.0, &[2.0, 8.0], 0.05, 86400.0),
                ParamDef::num("overlap", 0.5, &[], 0.0, 0.95).advanced(),
                ParamDef::choice("detrend", "constant", &["linear"], &["constant", "linear"]).advanced(),
            ],
            outputs: vec!["peak_hz", "total_power"],
            rules: vec![],
            guarantees: |f, _| {
                let mut g = f.clone();
                g.kind = DataKind::Spectrum;
                g
            },
            run: run_welch,
            python: |p, i, o| {
                format!(
                    "_n = max(8, int(round({} * fs)))\n{o} = signal.welch({i}, fs=fs, window='hann', nperseg=_n, noverlap=int(_n * {}), detrend={})",
                    py(p, "window_s"),
                    py(p, "overlap"),
                    py(p, "detrend")
                )
            },
            methods: |p, _| {
                format!(
                    "Power spectral density was estimated by Welch's method (Hann window, {} s segments, {}% overlap).",
                    show(p, "window_s"),
                    fmt(100.0 * p.f64_or("overlap", 0.5))
                )
            },
        },
        BlockDef {
            id: "peaks.general",
            name: "Peak detection",
            category: Category::General,
            citation: "SciPy find_peaks (prominence)",
            input: DataKind::Samples,
            output: DataKind::Peaks,
            params: vec![
                ParamDef::num("min_height", 0.0, &[], 0.0, 1e12).advanced(),
                ParamDef::num("min_distance_s", 0.2, &[0.1, 0.3], 0.0, 3600.0),
                ParamDef::num("prominence_share", 0.5, &[0.35, 0.7], 0.0, 100.0),
                ParamDef::num("min_prominence", 0.0, &[], 0.0, 1e12),
            ],
            outputs: vec!["n_peaks", "mean_interval_s", "prominence_used"],
            rules: vec![],
            guarantees: |f, _| {
                let mut g = f.clone();
                g.kind = DataKind::Peaks;
                g
            },
            run: run_peaks,
            python: |p, i, o| {
                format!(
                    "{o}, _ = signal.find_peaks({i}, height={} or None, distance=max(1, int(round({} * fs))), prominence={} or {} * np.subtract(*np.percentile({i}, [95, 5])))",
                    py(p, "min_height"),
                    py(p, "min_distance_s"),
                    py(p, "min_prominence"),
                    py(p, "prominence_share")
                )
            },
            methods: |p, _| match p.f64_or("min_prominence", 0.0) {
                own if own > 0.0 => format!(
                    "Peaks were detected with a minimum prominence of {} and a minimum spacing of {} s.",
                    show(p, "min_prominence"),
                    show(p, "min_distance_s")
                ),
                _ => format!(
                    "Peaks were detected with a minimum prominence of {} times the range from the 5th to the 95th percentile and a minimum spacing of {} s.",
                    show(p, "prominence_share"),
                    show(p, "min_distance_s")
                ),
            },
        },
        BlockDef {
            id: "ppg.pulses",
            name: "Pulse detection (PPG)",
            category: Category::Ppg,
            citation: "Elgendi et al. 2013, PLoS ONE 8:e76585",
            input: DataKind::Samples,
            output: DataKind::Peaks,
            params: vec![
                ParamDef::num("low_hz", 0.5, &[], 0.1, 5.0).advanced(),
                ParamDef::num("high_hz", 8.0, &[5.0, 10.0], 1.0, 50.0),
                ParamDef::int("order", 2, &[], 1, 6).advanced(),
                ParamDef::num("peak_window_ms", 111.0, &[], 20.0, 500.0).advanced(),
                ParamDef::num("beat_window_ms", 667.0, &[], 100.0, 2000.0).advanced(),
            ],
            outputs: vec!["n_pulses", "mean_pulse_rate"],
            rules: vec!["ECG-010"],
            guarantees: |f, _| {
                let mut g = f.clone();
                g.kind = DataKind::Peaks;
                g.signal_type = fiduwave_signal_model::SignalType::Ppg;
                g
            },
            run: run_ppg,
            python: |p, i, o| {
                format!(
                    "{o} = fw_ppg_pulses({i}, fs, low_hz={}, high_hz={}, order={}, w1_ms={}, w2_ms={})\nrr_ms = np.diff({o}) / fs * 1000.0\nrr_t = {o}[1:] / fs",
                    py(p, "low_hz"),
                    py(p, "high_hz"),
                    py(p, "order"),
                    py(p, "peak_window_ms"),
                    py(p, "beat_window_ms")
                )
            },
            methods: |p, _| {
                format!(
                    "Pulse peaks were detected with the two-moving-average method of Elgendi et al. ({}–{} Hz band-pass, {} ms and {} ms windows); interval measures are reported as pulse-rate variability.",
                    show(p, "low_hz"),
                    show(p, "high_hz"),
                    show(p, "peak_window_ms"),
                    show(p, "beat_window_ms")
                )
            },
        },
        BlockDef {
            id: "emg.envelope",
            name: "EMG envelope",
            category: Category::Emg,
            citation: "SENIAM / Merletti & Parker, Electromyography",
            input: DataKind::Samples,
            output: DataKind::Samples,
            params: vec![ParamDef::num("cutoff_hz", 6.0, &[3.0, 10.0], 0.5, 50.0), ParamDef::int("order", 4, &[2], 1, 8).advanced()],
            outputs: vec!["mean_envelope", "max_envelope"],
            rules: vec!["EMG-001", "EMG-003", "EMG-006"],
            guarantees: |f, p| {
                let mut g = f.clone();
                g.rectified = true;
                g.band = Some((0.0, p.f64_or("cutoff_hz", 6.0)));
                g
            },
            run: run_envelope,
            python: |p, i, o| {
                format!(
                    "sos = signal.butter({}, {}, btype='lowpass', fs=fs, output='sos')\n{o} = signal.sosfiltfilt(sos, np.abs({i}))",
                    py(p, "order"),
                    py(p, "cutoff_hz")
                )
            },
            methods: |p, _| {
                format!(
                    "A linear envelope was obtained by full-wave rectification and a zero-phase Butterworth low-pass (order {}, {} Hz).",
                    show(p, "order"),
                    show(p, "cutoff_hz")
                )
            },
        },
        BlockDef {
            id: "emg.rms",
            name: "EMG RMS",
            category: Category::Emg,
            citation: "Merletti & Parker, Electromyography",
            input: DataKind::Samples,
            output: DataKind::Samples,
            params: vec![ParamDef::num("window_s", 0.1, &[0.05, 0.2], 0.005, 10.0)],
            outputs: vec!["mean_rms", "max_rms"],
            rules: vec!["EMG-001", "EMG-002", "EMG-003", "EMG-006"],
            guarantees: |f, _| {
                let mut g = f.clone();
                g.rectified = true;
                g
            },
            run: run_rms,
            python: |p, i, o| format!("{o} = fw_moving_rms({i}, max(1, int(round({} * fs))))", py(p, "window_s")),
            methods: |p, _| format!("EMG amplitude was expressed as the moving RMS over {} s windows.", show(p, "window_s")),
        },
        BlockDef {
            id: "emg.onsets",
            name: "EMG onset detection",
            category: Category::Emg,
            citation: "Hodges & Bui 1996",
            input: DataKind::Samples,
            output: DataKind::Scalars,
            params: vec![
                ParamDef::num("k_sd", 3.0, &[2.0, 5.0], 0.5, 20.0),
                ParamDef::num("baseline_s", 0.5, &[1.0], 0.05, 60.0),
                ParamDef::num("min_duration_s", 0.05, &[0.025, 0.1], 0.001, 10.0),
            ],
            outputs: vec!["n_bursts", "mean_burst_s", "active_fraction"],
            rules: vec!["EMG-001", "EMG-002", "EMG-006"],
            guarantees: |f, _| scalar_facts(f),
            run: run_onsets,
            python: |p, i, o| {
                format!(
                    "{o} = fw_emg_onsets({i}, fs, k_sd={}, baseline_s={}, min_duration_s={})",
                    py(p, "k_sd"),
                    py(p, "baseline_s"),
                    py(p, "min_duration_s")
                )
            },
            methods: |p, _| {
                format!(
                    "Muscle activity onsets were detected when the envelope exceeded the rest mean plus {} standard deviations (rest = first {} s) for at least {} s.",
                    show(p, "k_sd"),
                    show(p, "baseline_s"),
                    show(p, "min_duration_s")
                )
            },
        },
        BlockDef {
            id: "emg.median_frequency",
            name: "EMG median frequency",
            category: Category::Emg,
            citation: "Merletti & Parker, Electromyography",
            input: DataKind::Samples,
            output: DataKind::Scalars,
            params: vec![ParamDef::num("window_s", 1.0, &[0.5, 2.0], 0.1, 60.0)],
            outputs: vec!["median_frequency_hz", "slope_hz_per_s"],
            rules: vec!["EMG-001", "EMG-005", "EMG-006"],
            guarantees: |f, _| scalar_facts(f),
            run: run_mdf,
            python: |p, i, o| format!("{o} = fw_median_frequency_track({i}, fs, window_s={})", py(p, "window_s")),
            methods: |p, _| {
                format!(
                    "The median frequency of the EMG power spectrum was tracked in {} s windows and its slope over time estimated by least squares.",
                    show(p, "window_s")
                )
            },
        },
    ]
}
