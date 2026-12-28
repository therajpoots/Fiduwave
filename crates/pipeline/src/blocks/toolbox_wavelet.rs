//! Wavelet Toolbox blocks: multilevel DWT with every family and extension mode, denoising rules,
//! MODWT/SWT and multiresolution analysis, wavelet packets with best basis, complex CWT with
//! inverse, wavelet coherence, wavelet synchrosqueezing, wavelet functions, 2-D transforms and
//! the Donoho–Johnstone test signals.

use super::{derived_signal, matrix_output, multi_output, new_signal, scalars_output, simple};
use crate::{BlockDef, Category, Matrix, MatrixKind, ParamDef, RunInput, Scalar, StepOutput};
use fiduwave_dsp::wavelet::{self, Component, CwtWavelet, Entropy, Extension, NoiseScale, ThresholdRule, Wavelet};
use fiduwave_signal_model::{Channel, DataKind, Params, ParamsExt, SignalType, Unit};

const WAVELETS: &[&str] = &[
    "haar", "db2", "db3", "db4", "db5", "db6", "db8", "db10", "db12", "db16", "db20", "sym2", "sym4", "sym5", "sym6", "sym8", "sym10", "sym16",
    "sym20", "coif1", "coif2", "coif3", "coif4", "coif5", "bior1.1", "bior1.3", "bior1.5", "bior2.2", "bior2.4", "bior2.6", "bior2.8", "bior3.1",
    "bior3.3", "bior3.5", "bior3.7", "bior3.9", "bior4.4", "bior5.5", "bior6.8", "rbio1.3", "rbio2.2", "rbio2.4", "rbio3.3", "rbio4.4", "rbio5.5",
    "rbio6.8", "dmey", "fk4", "fk6", "fk8", "fk14", "fk18", "fk22",
];
const MODES: &[&str] = &["per", "sym", "symw", "zpd", "sp0", "sp1", "asym", "ppd"];

fn wavelet_of(p: &Params) -> Result<Wavelet, String> {
    Wavelet::parse(p.str_or("wavelet", "db4")).ok_or_else(|| {
        format!(
            "unknown wavelet '{}' (use haar, db1–db20, sym2–sym20, coif1–coif5, biorNr.Nd, rbioNr.Nd, dmey or fk4/6/8/14/18/22)",
            p.str_or("wavelet", "db4")
        )
    })
}

fn mode_of(p: &Params) -> Result<Extension, String> {
    Extension::parse(p.str_or("mode", "sym")).ok_or_else(|| format!("unknown extension mode '{}'", p.str_or("mode", "sym")))
}

fn run_decompose(input: &RunInput, p: &Params) -> Result<StepOutput, String> {
    let ch = input.signal()?;
    let w = wavelet_of(p)?;
    let mode = mode_of(p)?;
    let levels = p.usize_or("levels", 5).max(1);
    let c = wavelet::wavedec_mode(&ch.data, w, levels, mode).map_err(|e| e.to_string())?;
    let n_levels = c.levels();
    let energy = wavelet::energy_by_level(&c);
    let mut chans = Vec::new();
    for k in 1..=n_levels {
        let rec = wavelet::reconstruct_component(&c, Component::Detail(k));
        let f_hi = ch.fs / 2f64.powi(k as i32);
        let f_lo = ch.fs / 2f64.powi(k as i32 + 1);
        chans.push(Channel::new(
            format!("D{k} ({}–{} Hz)", fiduwave_help::fmt_short(f_lo), fiduwave_help::fmt_short(f_hi)),
            ch.signal_type,
            ch.unit,
            ch.fs,
            rec,
        ));
    }
    let approx = wavelet::reconstruct_component(&c, Component::Approximation);
    chans.push(Channel::new(
        format!("A{n_levels} (< {} Hz)", fiduwave_help::fmt_short(ch.fs / 2f64.powi(n_levels as i32 + 1))),
        ch.signal_type,
        ch.unit,
        ch.fs,
        approx,
    ));
    let (flat, book) = c.flatten();
    let mut out = multi_output(input, chans);
    for (k, e) in energy.iter().enumerate() {
        let name = if k < n_levels { format!("energy_d{}", k + 1) } else { format!("energy_a{n_levels}") };
        out.scalars.insert(name, Scalar::new(*e, "", "wavelet.decompose.out.energy_level"));
    }
    out.scalars.insert("levels".into(), Scalar::new(n_levels as f64, "", "wavelet.decompose.out.levels"));
    out.scalars.insert("n_coefficients".into(), Scalar::new(flat.len() as f64, "", "wavelet.decompose.out.n_coefficients"));
    out.scalars.insert("max_level".into(), Scalar::new(wavelet::max_level(ch.len(), w) as f64, "", "wavelet.decompose.out.max_level"));
    let coeff_lengths: Vec<String> = book.iter().map(|v| v.to_string()).collect();
    let coeffs_text = if p.bool_or("show_coefficients", false) {
        let shown: Vec<String> = flat.iter().take(64).map(|v| format!("{v:.4}")).collect();
        format!("\nfirst coefficients [cA{n_levels}, cD{n_levels}, …, cD1]: {}{}", shown.join(", "), if flat.len() > 64 { ", …" } else { "" })
    } else {
        String::new()
    };
    Ok(out.with_text(format!(
        "{} decomposition, {n_levels} levels, extension '{}' (bookkeeping lengths [{}]); energy fractions D1..A: {}{}",
        w.name(),
        mode.name(),
        coeff_lengths.join(", "),
        energy.iter().map(|e| format!("{:.3}", e)).collect::<Vec<_>>().join(", "),
        coeffs_text
    )))
}

fn run_denoise(input: &RunInput, p: &Params) -> Result<StepOutput, String> {
    let ch = input.signal()?;
    let w = wavelet_of(p)?;
    let mode = mode_of(p)?;
    let levels = p.usize_or("levels", 5).max(1);
    let rule = ThresholdRule::parse(p.str_or("rule", "sqtwolog")).ok_or("unknown threshold rule")?;
    let soft = p.str_or("thresholding", "soft") == "soft";
    let noise = NoiseScale::parse(p.str_or("noise_scaling", "sln")).ok_or("unknown noise scaling")?;
    let scale = p.f64_or("threshold_scale", 1.0);
    let (y, thresholds) = wavelet::wden(&ch.data, w, levels, mode, rule, soft, noise, scale).map_err(|e| e.to_string())?;
    let removed: f64 =
        ch.data.iter().zip(&y).map(|(a, b)| (a - b).powi(2)).sum::<f64>().sqrt() / ch.data.iter().map(|v| v * v).sum::<f64>().sqrt().max(1e-300);
    let sigma = {
        let c = wavelet::wavedec_mode(&ch.data, w, levels, mode).map_err(|e| e.to_string())?;
        wavelet::wnoisest(&c.details[0])
    };
    let mut out = derived_signal(input, y, "denoised")?;
    out.scalars.insert("removed_fraction".into(), Scalar::new(removed, "", "wavelet.denoise.out.removed_fraction"));
    out.scalars.insert("noise_sigma".into(), Scalar::new(sigma, ch.unit.symbol(), "wavelet.denoise.out.noise_sigma"));
    for (k, t) in thresholds.iter().enumerate() {
        out.scalars.insert(format!("threshold_d{}", k + 1), Scalar::new(*t, ch.unit.symbol(), "wavelet.denoise.out.threshold_level"));
    }
    Ok(out.with_text(format!(
        "wden: {} with '{}' rule, {} thresholding, noise scaling '{}', {levels} levels; estimated noise σ = {sigma:.4} {}; thresholds per level: {}",
        w.name(),
        rule.name(),
        if soft { "soft" } else { "hard" },
        p.str_or("noise_scaling", "sln"),
        ch.unit.symbol(),
        thresholds.iter().map(|t| format!("{t:.4}")).collect::<Vec<_>>().join(", ")
    )))
}

fn run_modwt(input: &RunInput, p: &Params) -> Result<StepOutput, String> {
    let ch = input.signal()?;
    let w = wavelet_of(p)?;
    let levels = p.usize_or("levels", 5).max(1);
    let method = p.str_or("method", "modwt");
    let rows = if method.starts_with("swt") {
        wavelet::swt(&ch.data, w, levels).map_err(|e| e.to_string())?
    } else {
        wavelet::modwt(&ch.data, w, levels).map_err(|e| e.to_string())?
    };
    let j = rows.len() - 1;
    let chans: Vec<Channel> = match method {
        "modwtmra" => {
            let mra = wavelet::modwtmra(&rows, w).map_err(|e| e.to_string())?;
            mra.into_iter()
                .enumerate()
                .map(|(k, d)| {
                    Channel::new(if k < j { format!("D{} (MRA)", k + 1) } else { format!("S{j} (MRA)") }, ch.signal_type, ch.unit, ch.fs, d)
                })
                .collect()
        }
        _ => rows
            .iter()
            .enumerate()
            .map(|(k, r)| {
                Channel::new(
                    if k < j { format!("W{} ({method})", k + 1) } else { format!("V{j} ({method})") },
                    ch.signal_type,
                    ch.unit,
                    ch.fs,
                    r.clone(),
                )
            })
            .collect(),
    };
    let var = wavelet::modwtvar(&rows, w.filter_length());
    let mut out = multi_output(input, chans);
    for (k, v) in var.iter().enumerate() {
        out.scalars.insert(format!("variance_level_{}", k + 1), Scalar::new(*v, "", "wavelet.modwt.out.variance_level"));
    }
    out.scalars.insert("levels".into(), Scalar::new(j as f64, "", "wavelet.modwt.out.levels"));
    Ok(out.with_text(format!(
        "{method} with {} over {j} levels (undecimated, {} samples per row); wavelet variance per level: {}",
        w.name(),
        ch.len(),
        var.iter().map(|v| format!("{v:.4}")).collect::<Vec<_>>().join(", ")
    )))
}

fn run_packets(input: &RunInput, p: &Params) -> Result<StepOutput, String> {
    let ch = input.signal()?;
    let w = wavelet_of(p)?;
    let mode = mode_of(p)?;
    let depth = p.usize_or("depth", 3).clamp(1, 10);
    let tree = wavelet::wpdec(&ch.data, w, depth, mode).map_err(|e| e.to_string())?;
    // a short signal cannot be split as often as wanted
    let depth = tree.depth;
    let entropy = Entropy::parse(p.str_or("entropy", "shannon"), p.f64_or("entropy_parameter", 1.0)).ok_or("unknown entropy")?;
    let basis = wavelet::best_basis(&tree, entropy);
    let output = p.str_or("output", "leaves");
    let nodes: Vec<(usize, usize)> = match output {
        "best_basis" => basis.clone(),
        _ => {
            let order = fiduwave_dsp::wavelet::PacketTree::frequency_order(depth);
            order.iter().map(|&pos| (depth, pos)).collect()
        }
    };
    let chans: Vec<Channel> = nodes
        .iter()
        .map(|&(level, pos)| {
            let (lo, hi) = fiduwave_dsp::wavelet::PacketTree::band_hz(level, pos, ch.fs);
            let rec = wavelet::wprec(&tree, &[(level, pos)]);
            Channel::new(format!("node ({level},{pos}) {lo:.2}–{hi:.2} Hz"), ch.signal_type, ch.unit, ch.fs, rec)
        })
        .collect();
    let total_entropy = wavelet::wentropy(&ch.data, entropy);
    let basis_entropy: f64 = basis.iter().map(|&(l, pp)| wavelet::wentropy(tree.node(l, pp), entropy)).sum();
    let node_energies: Vec<(String, f64)> =
        nodes.iter().map(|&(l, pp)| (format!("energy_node_{l}_{pp}"), tree.node(l, pp).iter().map(|v| v * v).sum::<f64>())).collect();
    let total_energy: f64 = node_energies.iter().map(|(_, e)| e).sum::<f64>().max(1e-300);
    let mut out = multi_output(input, chans);
    for (name, e) in &node_energies {
        out.scalars.insert(name.clone(), Scalar::new(e / total_energy, "", "wavelet.packets.out.energy_node"));
    }
    out.scalars.insert("n_nodes".into(), Scalar::new(nodes.len() as f64, "", "wavelet.packets.out.n_nodes"));
    out.scalars.insert("entropy_signal".into(), Scalar::new(total_entropy, "", "wavelet.packets.out.entropy_signal"));
    out.scalars.insert("entropy_best_basis".into(), Scalar::new(basis_entropy, "", "wavelet.packets.out.entropy_best_basis"));
    Ok(out.with_text(format!("wavelet packet tree ({}, depth {depth}, '{}' extension); {} entropy of the signal {total_entropy:.4}, of the best basis {basis_entropy:.4}; best basis nodes: {}", w.name(), mode.name(), p.str_or("entropy", "shannon"), basis.iter().map(|(l, pp)| format!("({l},{pp})")).collect::<Vec<_>>().join(" "))))
}

fn cwt_params(ch: &Channel, p: &Params) -> Result<(CwtWavelet, f64, f64, usize), String> {
    let wavelet = CwtWavelet::parse(p.str_or("wavelet", "morse")).ok_or("unknown continuous wavelet (morse, morlet, bump, ricker)")?;
    let f_min = p.f64_or("f_min_hz", 0.5).max(1e-6);
    let f_max = p.f64_or("f_max_hz", ch.fs / 2.0).min(ch.fs / 2.0);
    if f_max <= f_min {
        return Err("f_max must be above f_min (and at most half the sampling rate)".into());
    }
    let voices = p.usize_or("voices_per_octave", 10).clamp(1, 48);
    Ok((wavelet, f_min, f_max, wavelet::n_freqs_for_voices(f_min, f_max, voices)))
}

fn run_cwt(input: &RunInput, p: &Params) -> Result<StepOutput, String> {
    let ch = input.signal()?;
    let (wv, f_min, f_max, n_freqs) = cwt_params(ch, p)?;
    let output = p.str_or("output", "scalogram");
    if output == "icwt" {
        // the inverse needs every coefficient; the display outputs below use the decimated grid
        let c = wavelet::cwt_complex(&ch.data, ch.fs, wv, f_min, f_max, n_freqs).map_err(|e| e.to_string())?;
        let lo = p.f64_or("band_low_hz", f_min);
        let hi = p.f64_or("band_high_hz", f_max);
        let y = wavelet::icwt(&c, Some((lo, hi)), p.bool_or("add_mean", false));
        let energy_in: f64 = ch.data.iter().map(|v| v * v).sum();
        let energy_out: f64 = y.iter().map(|v| v * v).sum();
        let mut out = derived_signal(input, y, "icwt band")?;
        out.scalars.insert("energy_fraction".into(), Scalar::new(energy_out / energy_in.max(1e-300), "", "wavelet.cwt.out.energy_fraction"));
        return Ok(out.with_text(format!("inverse CWT ({}) restricted to {lo}–{hi} Hz: a wavelet band-pass reconstruction", wv.name())));
    }
    let step = ((ch.len() / p.usize_or("max_columns", 2000).max(100)) + 1).max(1);
    let c = wavelet::cwt_grid(&ch.data, ch.fs, wv, f_min, f_max, n_freqs, step).map_err(|e| e.to_string())?;
    let scal = c.scalogram();
    let coi = c.cone_of_influence();
    let (rows, cols) = (scal.freqs_hz.len(), scal.times_s.len());
    let data: Vec<f64> = if output == "phase" { c.coeffs.iter().map(|v| v.arg()).collect() } else { scal.magnitude.clone() };
    let m = Matrix {
        kind: MatrixKind::Scalogram,
        rows,
        cols,
        data,
        x: scal.times_s.clone(),
        y: scal.freqs_hz.clone(),
        x_label: "time (s)".into(),
        y_label: "frequency (Hz)".into(),
        value_label: if output == "phase" { "phase (rad)".into() } else { "|W|".into() },
        row_labels: Vec::new(),
        col_labels: Vec::new(),
        log_scale: output != "phase",
    };
    let mut out = matrix_output(input, m);
    let (best_f, best_t) = {
        let mut best = (0, 0, 0.0);
        for fi in 0..rows {
            for ti in 0..cols {
                let v = scal.at(fi, ti);
                if v > best.2 {
                    best = (fi, ti, v);
                }
            }
        }
        (scal.freqs_hz[best.0], scal.times_s[best.1])
    };
    out.scalars.insert("peak_frequency_hz".into(), Scalar::new(best_f, "Hz", "wavelet.cwt.out.peak_frequency_hz"));
    out.scalars.insert("peak_time_s".into(), Scalar::new(best_t, "s", "wavelet.cwt.out.peak_time_s"));
    out.scalars.insert("n_frequencies".into(), Scalar::new(rows as f64, "", "wavelet.cwt.out.n_frequencies"));
    out.scalars.insert("coi_lowest_s".into(), Scalar::new(coi.last().copied().unwrap_or(0.0), "s", "wavelet.cwt.out.coi_lowest_s"));
    Ok(out.with_text(format!("{} CWT, {rows} frequencies from {f_min} to {f_max:.3} Hz ({} voices per octave); strongest coefficient at {best_f:.3} Hz, t = {best_t:.3} s. Cone of influence: the lowest row is unreliable within {:.2} s of each end.", wv.name(), p.usize_or("voices_per_octave", 10), coi.last().copied().unwrap_or(0.0))))
}

fn run_coherence(input: &RunInput, p: &Params) -> Result<StepOutput, String> {
    let ch = input.signal()?;
    let other = input.second_signal(p)?;
    if other.len() != ch.len() {
        return Err("both signals must have the same length and rate (resample or crop first)".into());
    }
    let f_min = p.f64_or("f_min_hz", 0.5).max(1e-6);
    let f_max = p.f64_or("f_max_hz", ch.fs / 2.0).min(ch.fs / 2.0);
    let n_freqs = wavelet::n_freqs_for_voices(f_min, f_max, p.usize_or("voices_per_octave", 10).clamp(1, 48));
    let step = ((ch.len() / p.usize_or("max_columns", 2000).max(100)) + 1).max(1);
    let (freqs, times, coh, phase) =
        wavelet::wcoherence_grid(&ch.data, &other.data, ch.fs, f_min, f_max, n_freqs, step).map_err(|e| e.to_string())?;
    let rows = freqs.len();
    let cols = times.len();
    let show_phase = p.str_or("output", "coherence") == "phase";
    let data = if show_phase { phase.clone() } else { coh.clone() };
    let m = Matrix {
        kind: MatrixKind::Scalogram,
        rows,
        cols,
        data,
        x: times,
        y: freqs.clone(),
        x_label: "time (s)".into(),
        y_label: "frequency (Hz)".into(),
        value_label: if show_phase { "phase difference (rad)".into() } else { "coherence".into() },
        row_labels: Vec::new(),
        col_labels: Vec::new(),
        log_scale: true,
    };
    let mean_coh: Vec<f64> = (0..rows).map(|fi| coh[fi * cols..(fi + 1) * cols].iter().sum::<f64>() / cols.max(1) as f64).collect();
    let (best, best_val) = mean_coh.iter().enumerate().fold((0, 0.0), |acc, (i, v)| if *v > acc.1 { (i, *v) } else { acc });
    let mut out = matrix_output(input, m);
    out.scalars.insert("mean_coherence".into(), Scalar::new(mean_coh.iter().sum::<f64>() / rows as f64, "", "wavelet.coherence.out.mean_coherence"));
    out.scalars.insert("peak_coherence_hz".into(), Scalar::new(freqs[best], "Hz", "wavelet.coherence.out.peak_coherence_hz"));
    out.scalars.insert("peak_coherence".into(), Scalar::new(best_val, "", "wavelet.coherence.out.peak_coherence"));
    Ok(out.with_text(format!(
        "wavelet coherence (Morlet) between {} and {}; highest time-averaged coherence {best_val:.3} at {:.3} Hz",
        ch.name, other.name, freqs[best]
    )))
}

fn run_wsst(input: &RunInput, p: &Params) -> Result<StepOutput, String> {
    let ch = input.signal()?;
    let f_min = p.f64_or("f_min_hz", 0.5).max(1e-6);
    let f_max = p.f64_or("f_max_hz", ch.fs / 2.0).min(ch.fs / 2.0);
    let n_freqs = wavelet::n_freqs_for_voices(f_min, f_max, p.usize_or("voices_per_octave", 16).clamp(1, 48));
    let step = ((ch.len() / p.usize_or("max_columns", 2000).max(100)) + 1).max(1);
    let s = wavelet::wsst_grid(&ch.data, ch.fs, f_min, f_max, n_freqs, step).map_err(|e| e.to_string())?;
    let rows = s.freqs_hz.len();
    let times: Vec<f64> = s.times_s.clone();
    let cols = times.len();
    let data = s.magnitude.clone();
    // ridge: frequency of the maximum per column
    let ridge: Vec<f64> = (0..cols)
        .map(|ti| (0..rows).max_by(|a, b| data[a * cols + ti].total_cmp(&data[b * cols + ti])).map(|fi| s.freqs_hz[fi]).unwrap_or(f64::NAN))
        .collect();
    let m = Matrix {
        kind: MatrixKind::Scalogram,
        rows,
        cols,
        data,
        x: times,
        y: s.freqs_hz.clone(),
        x_label: "time (s)".into(),
        y_label: "frequency (Hz)".into(),
        value_label: "|WSST|".into(),
        row_labels: Vec::new(),
        col_labels: Vec::new(),
        log_scale: true,
    };
    let mut out = matrix_output(input, m);
    out.scalars
        .insert("median_ridge_hz".into(), Scalar::new(fiduwave_dsp::stats::median(&ridge), "Hz", "wavelet.synchrosqueeze.out.median_ridge_hz"));
    Ok(out.with_text(format!(
        "wavelet synchrosqueezed transform ({rows} frequencies); median ridge frequency {:.3} Hz",
        fiduwave_dsp::stats::median(&ridge)
    )))
}

fn run_function(input: &RunInput, p: &Params) -> Result<StepOutput, String> {
    let name = p.str_or("wavelet", "db4");
    let iterations = p.usize_or("iterations", 8).clamp(1, 12);
    if let Some(w) = Wavelet::parse(name) {
        let (phi, psi, x) = wavelet::wavefun(w, iterations);
        let fs_grid = (1u64 << iterations) as f64;
        let fc = wavelet::centfrq(w);
        let scale = p.f64_or("scale", 1.0).max(1e-9);
        let fs_signal = input.facts.fs.max(1.0);
        let chans = vec![
            Channel::new(format!("φ scaling function ({name})"), SignalType::Unknown, Unit::Au, fs_grid, phi),
            Channel::new(format!("ψ wavelet ({name})"), SignalType::Unknown, Unit::Au, fs_grid, psi),
        ];
        let mut out = multi_output(input, chans);
        out.scalars.insert("centre_frequency".into(), Scalar::new(fc, "cycles/unit", "wavelet.function.out.centre_frequency"));
        out.scalars.insert(
            "pseudo_frequency_hz".into(),
            Scalar::new(wavelet::scal2frq(scale, fc, fs_signal), "Hz", "wavelet.function.out.pseudo_frequency_hz"),
        );
        out.scalars.insert("filter_length".into(), Scalar::new(w.filter_length() as f64, "", "wavelet.function.out.filter_length"));
        out.scalars.insert("vanishing_moments".into(), Scalar::new(w.vanishing_moments() as f64, "", "wavelet.function.out.vanishing_moments"));
        let bank = w.filters();
        let fmt = |v: &[f64]| v.iter().map(|c| format!("{c:.6}")).collect::<Vec<_>>().join(", ");
        let last_x = x.last().copied().unwrap_or(0.0);
        return Ok(out.with_text(format!("{name}: support [0, {last_x:.1}], {} taps, {} vanishing moments, centre frequency {fc:.4} cycles per unit → scale {scale} at {fs_signal} Hz corresponds to {:.4} Hz (scal2frq)\n  dec_lo = [{}]\n  dec_hi = [{}]\n  rec_lo = [{}]\n  rec_hi = [{}]", w.filter_length(), w.vanishing_moments(), wavelet::scal2frq(scale, fc, fs_signal), fmt(&bank.dec_lo), fmt(&bank.dec_hi), fmt(&bank.rec_lo), fmt(&bank.rec_hi))));
    }
    let cw = CwtWavelet::parse(name).ok_or_else(|| format!("unknown wavelet '{name}'"))?;
    let n = 1024;
    let span = 8.0;
    let t: Vec<f64> = (0..n).map(|i| -span + 2.0 * span * i as f64 / (n - 1) as f64).collect();
    let samples = cw.samples(&t);
    let fs_grid = (n - 1) as f64 / (2.0 * span);
    let chans = vec![
        Channel::new(format!("Re ψ ({name})"), SignalType::Unknown, Unit::Au, fs_grid, samples.iter().map(|c| c.re).collect()),
        Channel::new(format!("Im ψ ({name})"), SignalType::Unknown, Unit::Au, fs_grid, samples.iter().map(|c| c.im).collect()),
    ];
    let fc = cw.centre_frequency();
    let scale = p.f64_or("scale", 1.0).max(1e-9);
    let fs_signal = input.facts.fs.max(1.0);
    let mut out = multi_output(input, chans);
    out.scalars.insert("centre_frequency".into(), Scalar::new(fc, "cycles/unit", "wavelet.function.out.centre_frequency"));
    out.scalars
        .insert("pseudo_frequency_hz".into(), Scalar::new(wavelet::scal2frq(scale, fc, fs_signal), "Hz", "wavelet.function.out.pseudo_frequency_hz"));
    Ok(out.with_text(format!("{name} continuous wavelet on t ∈ [−{span}, {span}]; centre frequency {fc:.4} cycles per unit scale")))
}

fn run_image(input: &RunInput, p: &Params) -> Result<StepOutput, String> {
    let m = input.value.as_matrix().ok_or("needs a matrix (image) input")?;
    let w = wavelet_of(p)?;
    let mode = mode_of(p)?;
    let levels = p.usize_or("levels", 2).max(1);
    let method = p.str_or("method", "wavedec2");
    if method == "wdenoise2" {
        let (den, sigma) = wavelet::wdenoise2(&m.data, m.rows, m.cols, w, levels, mode).map_err(|e| e.to_string())?;
        let mut out_m = m.clone();
        out_m.data = den;
        let mut out = matrix_output(input, out_m);
        out.scalars.insert("noise_sigma".into(), Scalar::new(sigma, "", "wavelet.image.out.noise_sigma"));
        return Ok(out.with_text(format!(
            "2-D wavelet denoising ({}, {levels} levels, BayesShrink soft thresholds); estimated noise σ = {sigma:.4}",
            w.name()
        )));
    }
    let c = wavelet::wavedec2(&m.data, m.rows, m.cols, w, levels, mode).map_err(|e| e.to_string())?;
    // tile the coefficients into one image: LL top-left, then LH/HL/HH per level
    let (r0, c0) = c.ll_size;
    let mut tile_rows = r0;
    let mut tile_cols = c0;
    for (_, _, _, sub, _) in &c.details {
        tile_rows = tile_rows.max(sub.0 * 2);
        tile_cols = tile_cols.max(sub.1 * 2);
    }
    let mut tiled = vec![0.0; tile_rows * tile_cols];
    let place = |tiled: &mut Vec<f64>, data: &[f64], rows: usize, cols: usize, r_off: usize, c_off: usize, scale: f64| {
        for r in 0..rows {
            for cc in 0..cols {
                if r + r_off < tile_rows && cc + c_off < tile_cols {
                    tiled[(r + r_off) * tile_cols + cc + c_off] = data[r * cols + cc] * scale;
                }
            }
        }
    };
    let ll_max = c.ll.iter().map(|v| v.abs()).fold(1e-300, f64::max);
    place(&mut tiled, &c.ll, r0, c0, 0, 0, 1.0 / ll_max);
    for (lh, hl, hh, sub, _) in c.details.iter().rev() {
        let (sr, sc) = *sub;
        let amp = lh.iter().chain(hl.iter()).chain(hh.iter()).map(|v| v.abs()).fold(1e-300, f64::max);
        place(&mut tiled, lh, sr, sc, sr, 0, 1.0 / amp);
        place(&mut tiled, hl, sr, sc, 0, sc, 1.0 / amp);
        place(&mut tiled, hh, sr, sc, sr, sc, 1.0 / amp);
    }
    let energy_ll: f64 = c.ll.iter().map(|v| v * v).sum();
    let energy_total: f64 =
        energy_ll + c.details.iter().map(|(lh, hl, hh, _, _)| lh.iter().chain(hl.iter()).chain(hh.iter()).map(|v| v * v).sum::<f64>()).sum::<f64>();
    let out_m = Matrix {
        kind: MatrixKind::Image,
        rows: tile_rows,
        cols: tile_cols,
        data: tiled,
        x: Vec::new(),
        y: Vec::new(),
        x_label: "column".into(),
        y_label: "row".into(),
        value_label: "normalised coefficient".into(),
        row_labels: Vec::new(),
        col_labels: Vec::new(),
        log_scale: false,
    };
    let mut out = matrix_output(input, out_m);
    out.scalars.insert(
        "approximation_energy_fraction".into(),
        Scalar::new(energy_ll / energy_total.max(1e-300), "", "wavelet.image.out.approximation_energy_fraction"),
    );
    out.scalars.insert("levels".into(), Scalar::new(c.details.len() as f64, "", "wavelet.image.out.levels"));
    Ok(out.with_text(format!(
        "2-D DWT ({}, {} levels): approximation (top-left) holds {:.1}% of the energy; sub-bands are normalised per level for display",
        w.name(),
        c.details.len(),
        100.0 * energy_ll / energy_total.max(1e-300)
    )))
}

fn run_wnoise(input: &RunInput, p: &Params) -> Result<StepOutput, String> {
    let kind = p.str_or("kind", "heavisine");
    let n = p.usize_or("samples", 2048).max(16);
    let fs = p.f64_or("fs", 256.0).max(1.0);
    let snr_db = p.f64_or("snr_db", 20.0);
    let clean = wavelet::wnoise(kind, n).ok_or_else(|| format!("unknown test signal '{kind}'"))?;
    let power: f64 = clean.iter().map(|v| v * v).sum::<f64>() / n as f64;
    let sigma = (power / 10f64.powf(snr_db / 10.0)).sqrt();
    let mut rng = fiduwave_dsp::distributions::Rng::new(p.usize_or("seed", 1) as u64);
    let noisy: Vec<f64> = clean.iter().map(|v| v + sigma * rng.normal()).collect();
    let ch = Channel::new(format!("{kind} (SNR {snr_db} dB)"), SignalType::Unknown, Unit::Au, fs, noisy);
    let mut out = new_signal(input, ch);
    out.scalars.insert("noise_sigma".into(), Scalar::new(sigma, "", "generator.wnoise.out.noise_sigma"));
    let _ = scalars_output;
    Ok(out.with_text(format!("Donoho–Johnstone '{kind}' test signal, {n} samples with Gaussian noise σ = {sigma:.4} (SNR {snr_db} dB)")))
}

pub fn blocks() -> Vec<BlockDef> {
    let wave = || ParamDef::choice("wavelet", "db4", &["sym4", "coif2", "bior4.4"], WAVELETS);
    let mode = || ParamDef::choice("mode", "sym", &["per", "zpd"], MODES);
    vec![
        simple(
            "wavelet.decompose",
            "Wavelet decomposition (all families, extension modes, components)",
            Category::Wavelet,
            "MATLAB wavedec, waverec, appcoef, detcoef, wrcoef, wenergy, wmaxlev, dwtmode, wfilters",
            DataKind::Samples,
            DataKind::Multi,
            vec![wave(), mode(), ParamDef::int("levels", 5, &[3, 8], 1, 20), ParamDef::boolean("show_coefficients", false, &[]).advanced()],
            vec!["energy_level", "levels", "n_coefficients", "max_level"],
            vec![],
            run_decompose,
        ),
        simple(
            "wavelet.denoise",
            "Wavelet denoising (SURE, minimax, universal; hard/soft)",
            Category::Wavelet,
            "MATLAB wden, wdenoise, thselect, wthresh, wnoisest",
            DataKind::Samples,
            DataKind::Samples,
            vec![
                wave(),
                mode(),
                ParamDef::int("levels", 5, &[3, 8], 1, 20),
                ParamDef::choice("rule", "sqtwolog", &["rigrsure", "minimaxi"], &["sqtwolog", "rigrsure", "heursure", "minimaxi", "bayes"]),
                ParamDef::choice("thresholding", "soft", &["hard"], &["soft", "hard"]),
                ParamDef::choice("noise_scaling", "sln", &["mln"], &["one", "sln", "mln"]),
                ParamDef::num("threshold_scale", 1.0, &[0.5, 2.0], 0.05, 10.0),
            ],
            vec!["removed_fraction", "noise_sigma", "threshold_level"],
            vec![],
            run_denoise,
        ),
        simple(
            "wavelet.modwt",
            "MODWT / SWT and multiresolution analysis",
            Category::Wavelet,
            "MATLAB modwt, imodwt, modwtmra, modwtvar, swt, iswt",
            DataKind::Samples,
            DataKind::Multi,
            vec![
                ParamDef::choice("method", "modwt", &["modwtmra", "swt"], &["modwt", "modwtmra", "swt"]),
                ParamDef::choice(
                    "wavelet",
                    "sym4",
                    &["db4", "coif2"],
                    &[
                        "haar", "db2", "db3", "db4", "db6", "db8", "db10", "sym4", "sym6", "sym8", "coif1", "coif2", "coif3", "coif4", "coif5",
                        "dmey", "fk8", "fk22",
                    ],
                ),
                ParamDef::int("levels", 5, &[3, 8], 1, 20),
            ],
            vec!["variance_level", "levels"],
            vec![],
            run_modwt,
        ),
        simple(
            "wavelet.packets",
            "Wavelet packets and best basis",
            Category::Wavelet,
            "MATLAB wpdec, wprec, wpcoef, wprcoef, besttree, wentropy, otnodes",
            DataKind::Samples,
            DataKind::Multi,
            vec![
                wave(),
                mode(),
                ParamDef::int("depth", 3, &[2, 4], 1, 10),
                ParamDef::choice("entropy", "shannon", &["log_energy"], &["shannon", "log_energy", "threshold", "sure", "norm"]),
                ParamDef::num("entropy_parameter", 1.0, &[], 0.0, 1e6).advanced(),
                ParamDef::choice("output", "leaves", &["best_basis"], &["leaves", "best_basis"]),
            ],
            vec!["energy_node", "n_nodes", "entropy_signal", "entropy_best_basis"],
            vec![],
            run_packets,
        ),
        simple(
            "wavelet.cwt",
            "Continuous wavelet transform (Morse, Morlet, bump) with inverse",
            Category::Wavelet,
            "MATLAB cwt, icwt, cwtfilterbank, scal2frq, coi",
            DataKind::Samples,
            DataKind::Matrix,
            vec![
                ParamDef::choice("wavelet", "morse", &["morlet", "bump"], &["morse", "morlet", "bump", "ricker"]),
                ParamDef::num("f_min_hz", 0.5, &[], 1e-6, 1e6),
                ParamDef::num("f_max_hz", 50.0, &[], 1e-6, 1e6),
                ParamDef::int("voices_per_octave", 10, &[8, 16], 1, 48),
                ParamDef::choice("output", "scalogram", &[], &["scalogram", "phase", "icwt"]),
                ParamDef::num("band_low_hz", 1.0, &[], 1e-6, 1e6),
                ParamDef::num("band_high_hz", 10.0, &[], 1e-6, 1e6),
                ParamDef::boolean("add_mean", false, &[]).advanced(),
                ParamDef::int("max_columns", 2000, &[], 100, 20000).advanced(),
            ],
            vec!["peak_frequency_hz", "peak_time_s", "n_frequencies", "coi_lowest_s", "energy_fraction"],
            vec!["GEN-001"],
            run_cwt,
        ),
        simple(
            "wavelet.coherence",
            "Wavelet coherence between two signals",
            Category::Wavelet,
            "MATLAB wcoherence",
            DataKind::Samples,
            DataKind::Matrix,
            vec![
                ParamDef::step_ref("second_input"),
                ParamDef::channel_ref("other_channel"),
                ParamDef::num("f_min_hz", 0.5, &[], 1e-6, 1e6),
                ParamDef::num("f_max_hz", 50.0, &[], 1e-6, 1e6),
                ParamDef::int("voices_per_octave", 10, &[], 1, 48),
                ParamDef::choice("output", "coherence", &[], &["coherence", "phase"]),
                ParamDef::int("max_columns", 2000, &[], 100, 20000).advanced(),
            ],
            vec!["mean_coherence", "peak_coherence_hz", "peak_coherence"],
            vec![],
            run_coherence,
        ),
        simple(
            "wavelet.synchrosqueeze",
            "Wavelet synchrosqueezed transform",
            Category::Wavelet,
            "MATLAB wsst, wsstridge",
            DataKind::Samples,
            DataKind::Matrix,
            vec![
                ParamDef::num("f_min_hz", 0.5, &[], 1e-6, 1e6),
                ParamDef::num("f_max_hz", 50.0, &[], 1e-6, 1e6),
                ParamDef::int("voices_per_octave", 16, &[], 1, 48),
                ParamDef::int("max_columns", 2000, &[], 100, 20000).advanced(),
            ],
            vec!["median_ridge_hz"],
            vec![],
            run_wsst,
        ),
        simple(
            "wavelet.function",
            "Wavelet and scaling functions, filters and centre frequency",
            Category::Wavelet,
            "MATLAB wavefun, wfilters, centfrq, scal2frq, morlet, mexihat, morsewavf",
            DataKind::Any,
            DataKind::Multi,
            vec![
                ParamDef::choice(
                    "wavelet",
                    "db4",
                    &["sym4", "morse"],
                    &[
                        "haar", "db2", "db4", "db8", "sym4", "sym8", "coif2", "coif5", "bior2.2", "bior4.4", "bior6.8", "dmey", "fk8", "morse",
                        "morlet", "bump", "ricker",
                    ],
                ),
                ParamDef::int("iterations", 8, &[], 1, 12).advanced(),
                ParamDef::num("scale", 1.0, &[], 1e-9, 1e9),
            ],
            vec!["centre_frequency", "pseudo_frequency_hz", "filter_length", "vanishing_moments"],
            vec![],
            run_function,
        ),
        simple(
            "wavelet.image",
            "2-D wavelet transform and denoising of an image",
            Category::Wavelet,
            "MATLAB dwt2, wavedec2, waverec2, wdenoise2",
            DataKind::Matrix,
            DataKind::Matrix,
            vec![
                ParamDef::choice("method", "wavedec2", &["wdenoise2"], &["wavedec2", "wdenoise2"]),
                wave(),
                mode(),
                ParamDef::int("levels", 2, &[1, 3], 1, 8),
            ],
            vec!["approximation_energy_fraction", "levels", "noise_sigma"],
            vec![],
            run_image,
        ),
        simple(
            "generator.wnoise",
            "Wavelet test signals (blocks, bumps, heavisine, doppler) with noise",
            Category::Generator,
            "MATLAB wnoise",
            DataKind::Any,
            DataKind::Samples,
            vec![
                ParamDef::choice("kind", "heavisine", &["blocks", "doppler"], &["blocks", "bumps", "heavisine", "doppler", "quadchirp", "mishmash"]),
                ParamDef::int("samples", 2048, &[], 16, 1_000_000),
                ParamDef::num("fs", 256.0, &[], 1.0, 1e6),
                ParamDef::num("snr_db", 20.0, &[10.0, 30.0], -20.0, 100.0),
                ParamDef::int("seed", 1, &[], 0, 1_000_000).advanced(),
            ],
            vec!["noise_sigma"],
            vec![],
            run_wnoise,
        ),
    ]
}
