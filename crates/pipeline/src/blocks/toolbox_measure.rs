//! Signal measurement blocks (MATLAB Signal Processing Toolbox measurements): levels,
//! transitions and pulses, spectral measurements, change points, alignment, envelopes and
//! time-varying descriptors, window metrics.

use super::{derived_signal, event_times, multi_output, number_list, scalars_output, simple};
use crate::{BlockDef, Category, Matrix, MatrixKind, ParamDef, RunInput, Scalar, StepOutput, Value};
use fiduwave_dsp::measure;
use fiduwave_signal_model::{Channel, DataKind, Event, EventSource, Params, ParamsExt, SignalType, Unit};
use std::collections::BTreeMap;

fn run_levels(input: &RunInput, _p: &Params) -> Result<StepOutput, String> {
    let ch = input.signal()?;
    let x = &ch.data;
    let (low, high) = measure::statelevels(x);
    let mut m = BTreeMap::new();
    m.insert("peak2peak".into(), measure::peak2peak(x));
    m.insert("peak2rms".into(), measure::peak2rms(x));
    m.insert("rssq".into(), measure::rssq(x));
    m.insert("rms".into(), fiduwave_dsp::stats::rms(x));
    m.insert("crest_factor_db".into(), measure::crest_factor_db(x));
    m.insert("state_low".into(), low);
    m.insert("state_high".into(), high);
    m.insert("max".into(), fiduwave_dsp::stats::max(x));
    m.insert("min".into(), fiduwave_dsp::stats::min(x));
    // zero-crossing rate (MATLAB zerocrossrate): fraction of sample pairs that change sign
    let crossings = x.windows(2).filter(|w| (w[0] >= 0.0) != (w[1] >= 0.0)).count();
    m.insert("zerocrossrate".into(), crossings as f64 / (x.len().saturating_sub(1)).max(1) as f64);
    m.insert("zero_crossings_per_s".into(), crossings as f64 / (x.len().saturating_sub(1)).max(1) as f64 * ch.fs);
    // the rest is counted or compared: those units follow from the names
    let o = scalars_output(input, "measure.levels", ch.unit.symbol(), &m)
        .with_unit("", |key| ["zerocrossrate", "zero_crossings_per_s", "crest_factor_db", "peak2rms"].contains(&key));
    Ok(o.with_text(format!(
        "peak-to-peak {:.4} {u}, RMS {:.4} {u}, crest factor {:.2} dB, state levels {:.4} / {:.4} {u}, zero-crossing rate {:.4}",
        m["peak2peak"],
        m["rms"],
        m["crest_factor_db"],
        low,
        high,
        m["zerocrossrate"],
        u = ch.unit.symbol()
    )))
}

fn run_transitions(input: &RunInput, p: &Params) -> Result<StepOutput, String> {
    let ch = input.signal()?;
    let lower = p.f64_or("lower_pct", 10.0);
    let upper = p.f64_or("upper_pct", 90.0);
    let tol = p.f64_or("tolerance_pct", 2.0);
    let tr = measure::transitions(&ch.data, ch.fs, (lower, 50.0, upper), tol, 3.0);
    if tr.is_empty() {
        return Err("no transitions between the two state levels were found (is the signal bilevel?)".into());
    }
    let pulses = measure::pulse_metrics(&tr);
    let rises: Vec<&measure::Transition> = tr.iter().filter(|t| t.rising).collect();
    let falls: Vec<&measure::Transition> = tr.iter().filter(|t| !t.rising).collect();
    let mean = |v: Vec<f64>| if v.is_empty() { f64::NAN } else { v.iter().sum::<f64>() / v.len() as f64 };
    let mut m = BTreeMap::new();
    m.insert("n_rising".into(), rises.len() as f64);
    m.insert("n_falling".into(), falls.len() as f64);
    m.insert("risetime_s".into(), mean(rises.iter().map(|t| t.duration_s).collect()));
    m.insert("falltime_s".into(), mean(falls.iter().map(|t| t.duration_s).collect()));
    m.insert("slewrate_rise".into(), mean(rises.iter().map(|t| t.slew_rate).collect()));
    m.insert("slewrate_fall".into(), mean(falls.iter().map(|t| t.slew_rate).collect()));
    m.insert("overshoot_pct".into(), mean(tr.iter().map(|t| t.overshoot_pct).collect()));
    m.insert("undershoot_pct".into(), mean(tr.iter().map(|t| t.undershoot_pct).collect()));
    m.insert("settlingtime_s".into(), mean(tr.iter().filter(|t| t.settling_s.is_finite()).map(|t| t.settling_s).collect()));
    m.insert("pulsewidth_s".into(), mean(pulses.widths_s.clone()));
    m.insert("pulseperiod_s".into(), mean(pulses.periods_s.clone()));
    m.insert("dutycycle".into(), mean(pulses.duty_cycles.clone()));
    m.insert("first_midcross_s".into(), tr[0].mid_s);
    let events: Vec<Event> = tr
        .iter()
        .map(|t| Event {
            time_s: t.mid_s,
            label: if t.rising { "rising edge".into() } else { "falling edge".into() },
            duration_s: Some(t.duration_s),
            channel: None,
            source: EventSource::Detector("measure.transitions".into()),
        })
        .collect();
    let o = scalars_output(input, "measure.transitions", "", &m).with_events(events);
    Ok(o.with_text(format!(
        "{} rising and {} falling edges; mean rise time {:.4} s, fall time {:.4} s, overshoot {:.1}%, pulse width {:.4} s, duty cycle {:.3}",
        rises.len(),
        falls.len(),
        m["risetime_s"],
        m["falltime_s"],
        m["overshoot_pct"],
        m["pulsewidth_s"],
        m["dutycycle"]
    )))
}

fn run_spectral(input: &RunInput, p: &Params) -> Result<StepOutput, String> {
    let ch = input.signal()?;
    let spec = measure::measurement_periodogram(&ch.data, ch.fs).map_err(|e| e.to_string())?;
    let n_harm = p.usize_or("n_harmonics", 6).max(2);
    let h = measure::harmonics(&ch.data, ch.fs, n_harm).map_err(|e| e.to_string())?;
    let fraction = p.f64_or("obw_fraction", 0.99);
    let drop = p.f64_or("powerbw_drop_db", 3.0);
    let occupied = measure::obw(&spec.freqs_hz, &spec.power, fraction);
    let strongest = measure::powerbw(&spec.freqs_hz, &spec.power, drop);
    let mut m = BTreeMap::new();
    m.insert("meanfreq_hz".into(), measure::meanfreq(&spec.freqs_hz, &spec.power));
    m.insert("medfreq_hz".into(), measure::medfreq(&spec.freqs_hz, &spec.power));
    m.insert("obw_hz".into(), occupied.width());
    m.insert("obw_low_hz".into(), occupied.low);
    m.insert("obw_high_hz".into(), occupied.high);
    // a window spreads every tone over some bins; without that factor the sum is the power
    let window = fiduwave_dsp::fir::window_symmetric(fiduwave_dsp::fir::Window::Kaiser { beta: 38.0 }, ch.len().min(4096).max(8));
    let spread = measure::enbw_bins(&window);
    m.insert("obw_power".into(), occupied.power / spread);
    m.insert("powerbw_hz".into(), strongest.width());
    m.insert("powerbw_low_hz".into(), strongest.low);
    m.insert("powerbw_high_hz".into(), strongest.high);
    m.insert("fundamental_hz".into(), h.fundamental_hz);
    m.insert("thd_db".into(), h.thd_db);
    m.insert("snr_db".into(), h.snr_db);
    m.insert("sinad_db".into(), h.sinad_db);
    m.insert("sfdr_db".into(), h.sfdr_db);
    m.insert("spur_hz".into(), h.spur_hz);
    if let Ok((f1, f2, _, toi_db)) = measure::toi(&ch.data, ch.fs) {
        m.insert("toi_db".into(), toi_db);
        m.insert("toi_tone1_hz".into(), f1);
        m.insert("toi_tone2_hz".into(), f2);
    }
    m.insert("enbw_bins".into(), spread);
    let o = scalars_output(input, "measure.spectral", "", &m);
    Ok(o.with_text(format!("mean frequency {:.3} Hz, median {:.3} Hz, {}% occupied bandwidth {:.3} Hz, fundamental {:.3} Hz, THD {:.1} dB, SNR {:.1} dB, SINAD {:.1} dB, SFDR {:.1} dB", m["meanfreq_hz"], m["medfreq_hz"], fiduwave_help::fmt_num(100.0 * fraction), occupied.width(), h.fundamental_hz, h.thd_db, h.snr_db, h.sinad_db, h.sfdr_db)))
}

fn run_change_points(input: &RunInput, p: &Params) -> Result<StepOutput, String> {
    let ch = input.signal()?;
    let method = p.str_or("method", "findchangepts");
    if method == "cusum" {
        let climit = p.f64_or("control_limit", 5.0);
        let mshift = p.f64_or("minimum_shift", 1.0);
        let (upper_alarms, lower_alarms, upper, lower) = measure::cusum(&ch.data, climit, mshift, None);
        let mut up = ch.clone();
        up.data = upper;
        up.name = format!("{} CUSUM upper", ch.name);
        let mut lo = ch.clone();
        lo.data = lower;
        lo.name = format!("{} CUSUM lower", ch.name);
        let mut events: Vec<Event> = upper_alarms
            .iter()
            .map(|&i| Event {
                time_s: ch.time_of(i),
                label: "cusum upward alarm".into(),
                duration_s: None,
                channel: None,
                source: EventSource::Detector("measure.change_points".into()),
            })
            .collect();
        events.extend(lower_alarms.iter().map(|&i| Event {
            time_s: ch.time_of(i),
            label: "cusum downward alarm".into(),
            duration_s: None,
            channel: None,
            source: EventSource::Detector("measure.change_points".into()),
        }));
        let n_alarms = events.len();
        let mut out = multi_output(input, vec![up, lo]).with_events(events);
        out.scalars.insert("n_changes".into(), Scalar::new(n_alarms as f64, "", "measure.change_points.out.n_changes"));
        return Ok(out.with_text(format!("CUSUM: {n_alarms} alarms (control limit {climit} σ, minimum shift {mshift} σ)")));
    }
    let stat = measure::ChangeStatistic::parse(p.str_or("statistic", "mean")).ok_or("unknown statistic")?;
    let max_changes = p.usize_or("max_changes", 5);
    let min_distance = ((p.f64_or("min_distance_s", 1.0) * ch.fs).round() as usize).max(2);
    let threshold = p.f64_or("min_threshold", 0.0);
    let idx = measure::findchangepts(
        &ch.data,
        stat,
        if max_changes > 0 { Some(max_changes) } else { None },
        if threshold > 0.0 { Some(threshold) } else { None },
        min_distance,
    );
    let events: Vec<Event> = idx
        .iter()
        .map(|&i| Event {
            time_s: ch.time_of(i),
            label: format!("change point ({})", p.str_or("statistic", "mean")),
            duration_s: None,
            channel: None,
            source: EventSource::Detector("measure.change_points".into()),
        })
        .collect();
    // segment means as a piecewise waveform
    let mut bounds = vec![0usize];
    bounds.extend(idx.iter().copied());
    bounds.push(ch.len());
    let mut piece = vec![0.0; ch.len()];
    for w in bounds.windows(2) {
        let seg = &ch.data[w[0]..w[1]];
        let v = match stat {
            measure::ChangeStatistic::Mean | measure::ChangeStatistic::Linear => fiduwave_dsp::stats::mean(seg),
            measure::ChangeStatistic::Rms => fiduwave_dsp::stats::rms(seg),
            measure::ChangeStatistic::Std => fiduwave_dsp::stats::std(seg, 1),
        };
        piece[w[0]..w[1]].iter_mut().for_each(|s| *s = v);
    }
    let n_changes = idx.len();
    let mut out = derived_signal(input, piece, "segments")?.with_events(events);
    out.scalars.insert("n_changes".into(), Scalar::new(n_changes as f64, "", "measure.change_points.out.n_changes"));
    for (k, &i) in idx.iter().enumerate().take(20) {
        out.scalars.insert(format!("change_{}_s", k + 1), Scalar::new(ch.time_of(i), "s", "measure.change_points.out.change_time"));
    }
    Ok(out.with_text(format!("{n_changes} change points in the {} statistic", p.str_or("statistic", "mean"))))
}

fn run_alignment(input: &RunInput, p: &Params) -> Result<StepOutput, String> {
    let ch = input.signal()?;
    let other = input.second_signal(p)?;
    let method = p.str_or("method", "finddelay");
    let max_lag = ((p.f64_or("max_lag_s", 5.0) * ch.fs).round() as usize).max(1);
    match method {
        "dtw" => {
            let radius = p.usize_or("dtw_radius", 0);
            // DTW and EDR cost O(n × m): long recordings are compared on a decimated copy so that
            // the step always finishes (the warping path is scaled back to the original samples)
            let max_points = p.usize_or("max_points", 8000).max(100);
            let factor = (ch.len().max(other.len()) / max_points) + 1;
            let decimated = |d: &[f64]| -> Vec<f64> { d.chunks(factor).map(|c| c.iter().sum::<f64>() / c.len() as f64).collect() };
            let (a, b) = if factor > 1 { (decimated(&ch.data), decimated(&other.data)) } else { (ch.data.clone(), other.data.clone()) };
            let (dist, path) = measure::dtw(&a, &b, if radius > 0 { Some(radius.div_ceil(factor)) } else { None });
            let mut m: BTreeMap<String, f64> = BTreeMap::new();
            m.insert("dtw_distance".into(), dist * factor as f64);
            m.insert("path_length".into(), (path.len() * factor) as f64);
            m.insert("decimation_factor".into(), factor as f64);
            m.insert(
                "edr_distance".into(),
                (measure::edr(&a, &b, p.f64_or("edr_tolerance", 0.1 * fiduwave_dsp::stats::std(&ch.data, 1))) * factor) as f64,
            );
            // warped version of the other signal along the path (same length as the input)
            let mut warped = vec![f64::NAN; ch.len()];
            for &(i, j) in &path {
                for k in 0..factor {
                    let ii = i * factor + k;
                    let jj = (j * factor + k).min(other.len() - 1);
                    if ii < warped.len() && warped[ii].is_nan() {
                        warped[ii] = other.data[jj];
                    }
                }
            }
            let mut w = ch.clone();
            w.data = warped.iter().map(|v| if v.is_nan() { 0.0 } else { *v }).collect();
            w.name = format!("{} warped to {}", other.name, ch.name);
            let mut out = multi_output(input, vec![ch.clone(), w]);
            for (k, v) in &m {
                out.scalars.insert(k.clone(), Scalar::new(*v, "", format!("measure.alignment.out.{k}")));
            }
            Ok(out.with_text(format!(
                "DTW distance {:.4}, path length {}{}",
                dist * factor as f64,
                path.len() * factor,
                if factor > 1 { format!(" (computed on a {factor}× decimated copy: raise max_points for finer warping)") } else { String::new() }
            )))
        }
        "findsignal" => {
            let threshold = p.f64_or("match_threshold", 0.5);
            let matches = measure::findsignal(&ch.data, &other.data, threshold);
            let events: Vec<Event> = matches
                .iter()
                .map(|(i, d)| Event {
                    time_s: ch.time_of(*i),
                    label: format!("template match (distance {d:.3})"),
                    duration_s: Some(other.len() as f64 / other.fs),
                    channel: None,
                    source: EventSource::Detector("measure.alignment".into()),
                })
                .collect();
            let mut m = BTreeMap::new();
            m.insert("n_matches".into(), matches.len() as f64);
            if let Some((i, d)) = matches.first() {
                m.insert("best_match_s".into(), ch.time_of(*i));
                m.insert("best_distance".into(), *d);
            }
            let o = scalars_output(input, "measure.alignment", "", &m).with_events(events);
            Ok(o.with_text(format!("{} occurrences of the template below distance {threshold}", matches.len())))
        }
        _ => {
            let delay = measure::finddelay(&ch.data, &other.data, max_lag);
            let aligned = measure::alignsignals(&other.data, delay);
            let mut a = other.clone();
            a.data = aligned;
            a.name = format!("{} aligned", other.name);
            let mut out = multi_output(input, vec![ch.clone(), a]);
            out.scalars.insert("delay_samples".into(), Scalar::new(delay as f64, "", "measure.alignment.out.delay_samples"));
            out.scalars.insert("delay_s".into(), Scalar::new(delay as f64 / ch.fs, "s", "measure.alignment.out.delay_s"));
            Ok(out.with_text(format!("the second signal lags by {delay} samples ({:.4} s); it was shifted to align", delay as f64 / ch.fs)))
        }
    }
}

fn run_envelope(input: &RunInput, p: &Params) -> Result<StepOutput, String> {
    let ch = input.signal()?;
    let method = p.str_or("method", "analytic");
    match method {
        "instbw" | "pentropy" | "pkurtosis" => {
            let nperseg = ((p.f64_or("window_s", 0.25) * ch.fs).round() as usize).max(16);
            let noverlap = nperseg / 2;
            let (t, y, label, unit) = match method {
                "instbw" => {
                    let (t, _f, bw) = measure::inst_freq_bw(&ch.data, ch.fs, nperseg, noverlap).map_err(|e| e.to_string())?;
                    (t, bw, "instantaneous bandwidth", Unit::Hertz)
                }
                "pentropy" => {
                    let (t, y) = measure::pentropy(&ch.data, ch.fs, nperseg, noverlap).map_err(|e| e.to_string())?;
                    (t, y, "spectral entropy", Unit::Au)
                }
                _ => {
                    let (t, y) = measure::pkurtosis(&ch.data, ch.fs, nperseg, noverlap).map_err(|e| e.to_string())?;
                    (t, y, "spectral kurtosis", Unit::Au)
                }
            };
            let mean = fiduwave_dsp::stats::mean(&y);
            let mut facts = input.facts.clone();
            facts.kind = DataKind::Scalars;
            let mut out = StepOutput::new(Value::Waveform { t_s: t, y, unit, name: label.into() }, facts);
            out.scalars.insert(format!("mean_{method}"), Scalar::new(mean, unit.symbol(), format!("measure.envelope.out.mean_{method}")));
            let axis = if method == "pkurtosis" { "at every frequency" } else { "over time" };
            Ok(out.with_text(format!("{label} {axis} (window {:.3} s); mean {mean:.4}", nperseg as f64 / ch.fs)))
        }
        _ => {
            let em = measure::EnvelopeMethod::parse(method).ok_or("unknown envelope method")?;
            let n = ((p.f64_or("window_s", 0.25) * ch.fs).round() as usize).max(2);
            let (upper, lower) = measure::envelopes(&ch.data, em, n).map_err(|e| e.to_string())?;
            let up = Channel::new(format!("{} upper envelope", ch.name), ch.signal_type, ch.unit, ch.fs, upper);
            let lo = Channel::new(format!("{} lower envelope", ch.name), ch.signal_type, ch.unit, ch.fs, lower);
            let mut out = multi_output(input, vec![ch.clone(), up, lo]);
            out.scalars.insert(
                "envelope_mean".into(),
                Scalar::new(
                    fiduwave_dsp::stats::mean(&out.value.as_multi().unwrap()[1].data),
                    ch.unit.symbol(),
                    "measure.envelope.out.envelope_mean",
                ),
            );
            Ok(out.with_text(format!("{method} envelopes (upper and lower)")))
        }
    }
}

fn run_window_metrics(input: &RunInput, p: &Params) -> Result<StepOutput, String> {
    let name = p.str_or("window", "hann");
    let beta = p.f64_or("beta", 8.6);
    let mut w = fiduwave_dsp::fir::Window::parse(name).ok_or("unknown window")?;
    if let fiduwave_dsp::fir::Window::Kaiser { beta: b } = &mut w {
        *b = beta;
    }
    let n = p.usize_or("length", 64).max(4);
    let coeffs = fiduwave_dsp::fir::window_symmetric(w, n);
    let metrics = fiduwave_dsp::fir::window_metrics(&coeffs);
    let fs = input.facts.fs.max(1.0);
    let ch = Channel::new(format!("{name} window ({n})"), SignalType::Unknown, Unit::Au, fs, coeffs);
    let mut out = super::new_signal(input, ch);
    out.scalars.insert("enbw_bins".into(), Scalar::new(metrics.enbw_bins, "bins", "measure.window_metrics.out.enbw_bins"));
    out.scalars.insert("coherent_gain".into(), Scalar::new(metrics.coherent_gain, "", "measure.window_metrics.out.coherent_gain"));
    out.scalars.insert("processing_gain_db".into(), Scalar::new(metrics.processing_gain_db, "dB", "measure.window_metrics.out.processing_gain_db"));
    out.scalars
        .insert("mainlobe_width_bins".into(), Scalar::new(metrics.mainlobe_3db_bins, "bins", "measure.window_metrics.out.mainlobe_width_bins"));
    out.scalars.insert("max_sidelobe_db".into(), Scalar::new(metrics.max_sidelobe_db, "dB", "measure.window_metrics.out.max_sidelobe_db"));
    out.scalars.insert("scalloping_loss_db".into(), Scalar::new(metrics.scalloping_loss_db, "dB", "measure.window_metrics.out.scalloping_loss_db"));
    Ok(out.with_text(format!(
        "{name} window, {n} points: ENBW {:.3} bins, main lobe {:.2} bins, highest sidelobe {:.1} dB, scalloping loss {:.2} dB",
        metrics.enbw_bins, metrics.mainlobe_3db_bins, metrics.max_sidelobe_db, metrics.scalloping_loss_db
    )))
}

fn run_ridge(input: &RunInput, p: &Params) -> Result<StepOutput, String> {
    let m = input.value.as_matrix().ok_or("needs a time–frequency matrix (spectrogram or scalogram)")?;
    let penalty = p.f64_or("penalty", 0.5);
    // the ridge follows the logarithm of the energy, so that the penalty means the same for every
    // unit; a map in decibels is such a logarithm already
    let decibels = m.value_label.to_lowercase().contains("db");
    let power = m.value_label.to_lowercase().contains("power");
    let mut energy: Vec<f64> = m
        .data
        .iter()
        .map(|v| {
            if decibels {
                v * std::f64::consts::LN_10 / 10.0
            } else if power {
                v.abs().ln()
            } else {
                2.0 * v.abs().ln()
            }
        })
        .collect();
    let highest = energy.iter().copied().filter(|v| v.is_finite()).fold(f64::NEG_INFINITY, f64::max);
    if !highest.is_finite() {
        return Err("the map holds no energy".into());
    }
    energy.iter_mut().for_each(|v| *v = if v.is_nan() { highest - 40.0 } else { v.max(highest - 40.0) });
    let ridge = measure::tfridge(m.rows, m.cols, &energy, penalty);
    let t: Vec<f64> = if m.x.len() == m.cols { m.x.clone() } else { (0..m.cols).map(|i| i as f64).collect() };
    let f: Vec<f64> = ridge.iter().map(|&r| if m.y.len() == m.rows { m.y[r] } else { r as f64 }).collect();
    let mean = fiduwave_dsp::stats::mean(&f);
    let mut facts = input.facts.clone();
    facts.kind = DataKind::Scalars;
    let chart = super::charts::Chart::new("The strongest rhythm at every moment", "time (s)", "frequency (Hz)").over(m).marked("ridge", &t, &f);
    let mut out = StepOutput::new(Value::Waveform { t_s: t, y: f, unit: Unit::Hertz, name: "ridge frequency".into() }, facts);
    chart.draw(&mut out);
    out.scalars.insert("mean_ridge_hz".into(), Scalar::new(mean, "Hz", "measure.ridge.out.mean_ridge_hz"));
    Ok(out.with_text(format!("time–frequency ridge (penalty {penalty}); mean {mean:.3} Hz")))
}

fn run_table(input: &RunInput, p: &Params) -> Result<StepOutput, String> {
    // feature table of events: values of the signal at event times → Matrix table
    let ch = input.signal()?;
    let times = event_times(input, p.str_or("event_label", ""));
    if times.is_empty() {
        return Err("no events to tabulate; run a detector or import markers first".into());
    }
    let rows: Vec<Vec<f64>> = times.iter().map(|t| vec![*t, ch.data[ch.index_of(*t)]]).collect();
    let mut m = Matrix::from_rows(MatrixKind::Table, rows);
    m.col_labels = vec!["time (s)".into(), format!("value ({})", ch.unit.symbol())];
    m.x_label = "column".into();
    m.y_label = "event".into();
    let n = times.len();
    let mut out = super::matrix_output(input, m);
    out.scalars.insert("n_events".into(), Scalar::new(n as f64, "", "measure.event_table.out.n_events"));
    let _ = number_list(p, "unused");
    Ok(out.with_text(format!("{n} events tabulated with the signal value at each one")))
}

pub fn blocks() -> Vec<BlockDef> {
    vec![
        simple(
            "measure.levels",
            "Signal levels (peak-to-peak, RMS, crest, state levels, zero-crossing rate)",
            Category::Measure,
            "MATLAB peak2peak, peak2rms, rssq, rms, statelevels, zerocrossrate",
            DataKind::Samples,
            DataKind::Scalars,
            vec![],
            vec![
                "peak2peak",
                "peak2rms",
                "rssq",
                "rms",
                "crest_factor_db",
                "state_low",
                "state_high",
                "max",
                "min",
                "zerocrossrate",
                "zero_crossings_per_s",
            ],
            vec![],
            run_levels,
        ),
        simple(
            "measure.transitions",
            "Transitions and pulses (rise/fall time, overshoot, duty cycle)",
            Category::Measure,
            "MATLAB risetime, falltime, slewrate, overshoot, undershoot, settlingtime, midcross, pulsewidth, pulseperiod, dutycycle",
            DataKind::Samples,
            DataKind::Scalars,
            vec![
                ParamDef::num("lower_pct", 10.0, &[], 1.0, 49.0),
                ParamDef::num("upper_pct", 90.0, &[], 51.0, 99.0),
                ParamDef::num("tolerance_pct", 2.0, &[], 0.1, 20.0),
            ],
            vec![
                "n_rising",
                "n_falling",
                "risetime_s",
                "falltime_s",
                "slewrate_rise",
                "slewrate_fall",
                "overshoot_pct",
                "undershoot_pct",
                "settlingtime_s",
                "pulsewidth_s",
                "pulseperiod_s",
                "dutycycle",
                "first_midcross_s",
            ],
            vec![],
            run_transitions,
        ),
        simple(
            "measure.spectral",
            "Spectral measurements (mean/median frequency, bandwidth, THD, SNR, SFDR)",
            Category::Measure,
            "MATLAB meanfreq, medfreq, obw, powerbw, enbw, thd, snr, sinad, sfdr, toi",
            DataKind::Samples,
            DataKind::Scalars,
            vec![
                ParamDef::int("n_harmonics", 6, &[], 2, 50),
                ParamDef::num("obw_fraction", 0.99, &[], 0.5, 0.9999),
                ParamDef::num("powerbw_drop_db", 3.0, &[], 0.5, 60.0),
            ],
            vec![
                "fundamental_hz",
                "thd_db",
                "snr_db",
                "sinad_db",
                "sfdr_db",
                "spur_hz",
                "meanfreq_hz",
                "medfreq_hz",
                "obw_hz",
                "obw_low_hz",
                "obw_high_hz",
                "obw_power",
                "powerbw_hz",
                "powerbw_low_hz",
                "powerbw_high_hz",
                "toi_db",
                "toi_tone1_hz",
                "toi_tone2_hz",
                "enbw_bins",
            ],
            vec!["GEN-001"],
            run_spectral,
        ),
        simple(
            "measure.change_points",
            "Change points and CUSUM",
            Category::Measure,
            "MATLAB findchangepts, cusum",
            DataKind::Samples,
            DataKind::Samples,
            vec![
                ParamDef::choice("method", "findchangepts", &[], &["findchangepts", "cusum"]),
                ParamDef::choice("statistic", "mean", &["rms", "std", "linear"], &["mean", "rms", "std", "linear"]),
                ParamDef::int("max_changes", 5, &[3, 10], 0, 500),
                ParamDef::num("min_distance_s", 1.0, &[], 0.001, 3600.0),
                ParamDef::num("min_threshold", 0.0, &[], 0.0, 1e12).advanced(),
                ParamDef::num("control_limit", 5.0, &[], 0.5, 50.0),
                ParamDef::num("minimum_shift", 1.0, &[], 0.1, 20.0),
            ],
            vec!["n_changes", "change_time"],
            vec![],
            run_change_points,
        ),
        simple(
            "measure.alignment",
            "Align two signals (delay, DTW, template search)",
            Category::Measure,
            "MATLAB finddelay, alignsignals, dtw, edr, findsignal",
            DataKind::Samples,
            DataKind::Multi,
            vec![
                ParamDef::choice("method", "finddelay", &[], &["finddelay", "dtw", "findsignal"]),
                ParamDef::step_ref("second_input"),
                ParamDef::channel_ref("other_channel"),
                ParamDef::num("max_lag_s", 5.0, &[], 0.001, 3600.0),
                ParamDef::int("dtw_radius", 0, &[], 0, 100000).advanced(),
                ParamDef::num("edr_tolerance", 0.0, &[], 0.0, 1e9).advanced(),
                ParamDef::num("match_threshold", 0.5, &[], 0.0, 1e9),
                ParamDef::int("max_points", 8000, &[], 100, 200000).advanced(),
            ],
            vec![
                "delay_samples",
                "delay_s",
                "dtw_distance",
                "path_length",
                "edr_distance",
                "decimation_factor",
                "n_matches",
                "best_match_s",
                "best_distance",
            ],
            vec![],
            run_alignment,
        ),
        simple(
            "measure.envelope",
            "Envelopes and time-varying descriptors",
            Category::Measure,
            "MATLAB envelope, instbw, pentropy, pkurtosis",
            DataKind::Samples,
            DataKind::Multi,
            vec![
                ParamDef::choice("method", "analytic", &["rms", "peak"], &["analytic", "rms", "peak", "instbw", "pentropy", "pkurtosis"]),
                ParamDef::num("window_s", 0.25, &[0.1, 0.5], 0.001, 600.0),
            ],
            vec!["envelope_mean", "mean_instbw", "mean_pentropy", "mean_pkurtosis"],
            vec![],
            run_envelope,
        ),
        simple(
            "measure.window_metrics",
            "Window as a signal with its metrics",
            Category::Measure,
            "MATLAB wvtool, enbw, barthannwin, taylorwin, triang and the other windows",
            DataKind::Any,
            DataKind::Samples,
            vec![
                ParamDef::choice(
                    "window",
                    "hann",
                    &["hamming", "kaiser", "blackman"],
                    &[
                        "hann",
                        "hamming",
                        "blackman",
                        "kaiser",
                        "boxcar",
                        "blackman_harris",
                        "nuttall",
                        "flat_top",
                        "bartlett",
                        "tukey",
                        "gaussian",
                        "bohman",
                        "parzen",
                        "chebyshev",
                        "barthann",
                        "triang",
                        "taylor",
                    ],
                ),
                ParamDef::int("length", 64, &[], 4, 1_000_000),
                ParamDef::num("beta", 8.6, &[], 0.0, 100.0).advanced(),
            ],
            vec!["enbw_bins", "coherent_gain", "processing_gain_db", "mainlobe_width_bins", "max_sidelobe_db", "scalloping_loss_db"],
            vec![],
            run_window_metrics,
        ),
        simple(
            "measure.ridge",
            "Time–frequency ridge",
            Category::Measure,
            "MATLAB tfridge",
            DataKind::Matrix,
            DataKind::Scalars,
            vec![ParamDef::num("penalty", 0.5, &[], 0.0, 100.0)],
            vec!["mean_ridge_hz"],
            vec![],
            run_ridge,
        ),
        simple(
            "measure.event_table",
            "Table of events with signal values",
            Category::Measure,
            "MATLAB table / timetable",
            DataKind::Samples,
            DataKind::Matrix,
            vec![ParamDef::text("event_label", "")],
            vec!["n_events"],
            vec![],
            run_table,
        ),
    ]
}
