//! Audio Toolbox blocks: gammatone cepstra with deltas, spectral descriptors, pitch estimators,
//! harmonic ratio, BS.1770 loudness, A/C/K weighting, octave bands, auditory filter banks and
//! the phase vocoder.

use super::{derived_signal, matrix_output, multi_output, new_signal, simple};
use crate::{BlockDef, Category, Matrix, MatrixKind, ParamDef, RunInput, Scalar, StepOutput, Value};
use fiduwave_dsp::audio;
use fiduwave_signal_model::{Channel, DataKind, Params, ParamsExt, Unit};
use std::collections::BTreeMap;

fn frame_params(ch: &Channel, p: &Params) -> (usize, usize) {
    let frame = ((p.f64_or("frame_s", 0.025) * ch.fs).round() as usize).max(32);
    let hop = ((p.f64_or("hop_s", 0.010) * ch.fs).round() as usize).max(1);
    (frame, hop)
}

fn run_gtcc(input: &RunInput, p: &Params) -> Result<StepOutput, String> {
    let ch = input.signal()?;
    let (frame, hop) = frame_params(ch, p);
    let n_bands = p.usize_or("n_bands", 32).max(4);
    let n_coeffs = p.usize_or("n_coeffs", 13).clamp(1, 64);
    let (times, coeffs) = audio::gtcc(&ch.data, ch.fs, frame, hop, n_bands, n_coeffs).map_err(|e| e.to_string())?;
    let width = p.usize_or("delta_width", 2);
    let deltas = audio::deltas(&coeffs, width);
    let delta_deltas = audio::deltas(&deltas, width);
    let mut rows: Vec<Vec<f64>> = Vec::new();
    let mut labels = Vec::new();
    for k in 0..n_coeffs {
        rows.push(coeffs.iter().map(|c| c[k]).collect());
        labels.push(format!("gtcc {k}"));
    }
    if p.bool_or("include_deltas", true) {
        for k in 0..n_coeffs {
            rows.push(deltas.iter().map(|c| c[k]).collect());
            labels.push(format!("Δ gtcc {k}"));
        }
        for k in 0..n_coeffs {
            rows.push(delta_deltas.iter().map(|c| c[k]).collect());
            labels.push(format!("ΔΔ gtcc {k}"));
        }
    }
    let mut m = Matrix::from_rows(MatrixKind::Features, rows);
    m.x = times;
    m.x_label = "time (s)".into();
    m.y_label = "coefficient".into();
    m.row_labels = labels;
    let n_frames = m.cols;
    let mut out = matrix_output(input, m);
    out.scalars.insert("n_frames".into(), Scalar::new(n_frames as f64, "", "audio.gtcc.out.n_frames"));
    Ok(out.with_text(format!(
        "{n_coeffs} gammatone cepstral coefficients per frame ({n_bands} ERB bands){} over {n_frames} frames",
        if p.bool_or("include_deltas", true) { " with delta and delta-delta features" } else { "" }
    )))
}

fn run_descriptors(input: &RunInput, p: &Params) -> Result<StepOutput, String> {
    let ch = input.signal()?;
    let (frame, hop) = frame_params(ch, p);
    let (times, d) = audio::spectral_descriptor_track(&ch.data, ch.fs, frame, hop).map_err(|e| e.to_string())?;
    let fs_frames = ch.fs / hop as f64;
    let make = |name: &str, unit: Unit, f: &dyn Fn(&audio::SpectralDescriptors) -> f64| {
        Channel::new(name.to_string(), ch.signal_type, unit, fs_frames, d.iter().map(f).collect())
    };
    let chans = vec![
        make("spectral centroid", Unit::Hertz, &|s| s.centroid_hz),
        make("spectral spread", Unit::Hertz, &|s| s.spread_hz),
        make("spectral skewness", Unit::Au, &|s| s.skewness),
        make("spectral kurtosis", Unit::Au, &|s| s.kurtosis),
        make("spectral entropy", Unit::Au, &|s| s.entropy),
        make("spectral crest", Unit::Au, &|s| s.crest),
        make("spectral slope", Unit::Au, &|s| s.slope),
        make("spectral decrease", Unit::Au, &|s| s.decrease),
        make("spectral flatness", Unit::Au, &|s| s.flatness),
        make("spectral rolloff", Unit::Hertz, &|s| s.rolloff_hz),
    ];
    let mut out = multi_output(input, chans);
    let mean_of = |f: &dyn Fn(&audio::SpectralDescriptors) -> f64| d.iter().map(f).sum::<f64>() / d.len().max(1) as f64;
    out.scalars.insert("mean_centroid_hz".into(), Scalar::new(mean_of(&|s| s.centroid_hz), "Hz", "audio.descriptors.out.mean_centroid_hz"));
    out.scalars.insert("mean_skewness".into(), Scalar::new(mean_of(&|s| s.skewness), "", "audio.descriptors.out.mean_skewness"));
    out.scalars.insert("mean_kurtosis".into(), Scalar::new(mean_of(&|s| s.kurtosis), "", "audio.descriptors.out.mean_kurtosis"));
    out.scalars.insert("mean_entropy".into(), Scalar::new(mean_of(&|s| s.entropy), "", "audio.descriptors.out.mean_entropy"));
    out.scalars.insert("mean_crest".into(), Scalar::new(mean_of(&|s| s.crest), "", "audio.descriptors.out.mean_crest"));
    out.scalars.insert("mean_flatness".into(), Scalar::new(mean_of(&|s| s.flatness), "", "audio.descriptors.out.mean_flatness"));
    out.scalars.insert("mean_rolloff_hz".into(), Scalar::new(mean_of(&|s| s.rolloff_hz), "Hz", "audio.descriptors.out.mean_rolloff_hz"));
    let _ = times;
    Ok(out.with_text(format!("ten spectral descriptors per frame ({} frames)", d.len())))
}

fn run_pitch(input: &RunInput, p: &Params) -> Result<StepOutput, String> {
    let ch = input.signal()?;
    let (frame, hop) = frame_params(ch, p);
    let fmin = p.f64_or("f_min_hz", 50.0);
    let fmax = p.f64_or("f_max_hz", 400.0).min(ch.fs / 2.0);
    let method = audio::PitchEstimator::parse(p.str_or("method", "pef")).ok_or("unknown pitch method (pef, cep, lhs, srh)")?;
    let (times, f0) = audio::pitch_track(&ch.data, ch.fs, frame, hop, fmin, fmax, method);
    let (_, hr) = audio::harmonic_ratio(&ch.data, ch.fs, frame, hop);
    let fs_frames = ch.fs / hop as f64;
    let voiced: Vec<f64> = f0.iter().zip(&hr).filter(|(f, h)| **f > 0.0 && **h > p.f64_or("voiced_threshold", 0.5)).map(|(f, _)| *f).collect();
    let chans = vec![
        Channel::new(format!("f0 ({})", p.str_or("method", "pef")), ch.signal_type, Unit::Hertz, fs_frames, f0.clone()),
        Channel::new("harmonic ratio", ch.signal_type, Unit::Au, fs_frames, hr.clone()),
    ];
    let _ = times;
    let mut out = multi_output(input, chans);
    out.scalars.insert("median_f0_hz".into(), Scalar::new(fiduwave_dsp::stats::median(&voiced), "Hz", "audio.pitch_methods.out.median_f0_hz"));
    out.scalars
        .insert("voiced_fraction".into(), Scalar::new(voiced.len() as f64 / f0.len().max(1) as f64, "", "audio.pitch_methods.out.voiced_fraction"));
    out.scalars.insert("mean_harmonic_ratio".into(), Scalar::new(fiduwave_dsp::stats::mean(&hr), "", "audio.pitch_methods.out.mean_harmonic_ratio"));
    Ok(out.with_text(format!(
        "pitch by {} in {fmin}–{fmax} Hz; median voiced f0 {:.1} Hz, {:.0}% voiced frames (harmonic ratio > {})",
        p.str_or("method", "pef"),
        fiduwave_dsp::stats::median(&voiced),
        100.0 * voiced.len() as f64 / f0.len().max(1) as f64,
        p.f64_or("voiced_threshold", 0.5)
    )))
}

fn run_loudness(input: &RunInput, p: &Params) -> Result<StepOutput, String> {
    let channels: Vec<Vec<f64>> = match input.value {
        Value::Multi(chs) => chs.iter().map(|c| c.data.clone()).collect(),
        other => vec![other.as_signal().ok_or_else(|| format!("needs a signal or channels, got {}", other.summary()))?.data.clone()],
    };
    let fs = input.facts.fs;
    let l = audio::integrated_loudness(&channels, fs).map_err(|e| e.to_string())?;
    let mut m: BTreeMap<String, f64> = BTreeMap::new();
    m.insert("integrated_lufs".into(), l.integrated_lufs);
    m.insert("loudness_range_lu".into(), l.loudness_range_lu);
    m.insert("true_peak_dbtp".into(), l.true_peak_dbtp);
    m.insert("max_momentary_lufs".into(), l.momentary_lufs.iter().copied().fold(f64::NEG_INFINITY, f64::max));
    m.insert("max_short_term_lufs".into(), l.short_term_lufs.iter().copied().fold(f64::NEG_INFINITY, f64::max));
    let target = p.f64_or("target_lufs", -23.0);
    m.insert("gain_to_target_db".into(), target - l.integrated_lufs);
    let mut facts = input.facts.clone();
    facts.kind = DataKind::Scalars;
    let mut out = StepOutput::new(
        Value::Waveform {
            t_s: l.momentary_times_s.clone(),
            y: l.momentary_lufs.clone(),
            unit: Unit::Decibel,
            name: "momentary loudness (LUFS)".into(),
        },
        facts,
    );
    for (k, v) in &m {
        // silence has no loudness, and nothing makes it louder
        let v = if v.is_finite() { *v } else { f64::NAN };
        out.scalars.insert(
            k.clone(),
            Scalar::new(
                v,
                if k.contains("lufs") {
                    "LUFS"
                } else if k.contains("dbtp") {
                    "dBTP"
                } else if k.contains("db") {
                    "dB"
                } else {
                    "LU"
                },
                format!("audio.loudness_bs1770.out.{k}"),
            ),
        );
    }
    if !l.integrated_lufs.is_finite() {
        return Ok(out.with_text("ITU-R BS.1770-4: everything is quieter than the gate of -70 LUFS, so there is no loudness to state."));
    }
    Ok(out.with_text(format!(
        "ITU-R BS.1770-4: integrated {:.1} LUFS, loudness range {:.1} LU, true peak {:.1} dBTP; gain to reach {target} LUFS: {:+.1} dB",
        l.integrated_lufs,
        l.loudness_range_lu,
        l.true_peak_dbtp,
        target - l.integrated_lufs
    )))
}

fn run_weighting(input: &RunInput, p: &Params) -> Result<StepOutput, String> {
    let ch = input.signal()?;
    let kind = p.str_or("weighting", "A");
    let y = match kind {
        "K" => {
            let (b, a) = audio::k_weighting(ch.fs);
            fiduwave_dsp::transforms::lfilter_ba(&b, &a, &ch.data)
        }
        "A_iir" | "C_iir" => {
            let (b, a) = if kind == "A_iir" { audio::a_weighting(ch.fs) } else { audio::c_weighting(ch.fs) };
            fiduwave_dsp::transforms::lfilter_ba(&b, &a, &ch.data)
        }
        _ => audio::apply_weighting_fft(&ch.data, ch.fs, kind),
    };
    let level_before = 20.0 * fiduwave_dsp::stats::rms(&ch.data).max(1e-12).log10();
    let level_after = 20.0 * fiduwave_dsp::stats::rms(&y).max(1e-12).log10();
    let mut out = derived_signal(input, y, &format!("{kind}-weighted"))?;
    out.scalars.insert("level_change_db".into(), Scalar::new(level_after - level_before, "dB", "audio.weighting.out.level_change_db"));
    out.scalars.insert("weighted_level_db".into(), Scalar::new(level_after, "dB", "audio.weighting.out.weighted_level_db"));
    Ok(out.with_text(format!(
        "{kind} weighting applied ({}); RMS level changed by {:+.2} dB",
        match kind {
            "K" => "BS.1770 shelf + high-pass",
            "A_iir" | "C_iir" => "bilinear IIR (warped near Nyquist)",
            _ => "exact magnitude in the frequency domain, zero phase",
        },
        level_after - level_before
    )))
}

fn run_bands(input: &RunInput, p: &Params) -> Result<StepOutput, String> {
    let ch = input.signal()?;
    let fraction = if p.str_or("bands", "octave") == "third_octave" { 3 } else { 1 };
    let (centres, levels) = audio::octave_band_levels(&ch.data, ch.fs, fraction);
    let mut m: BTreeMap<String, f64> = BTreeMap::new();
    for (c, l) in centres.iter().zip(&levels) {
        m.insert(format!("band_{}", fiduwave_help::fmt_num(*c).replace('.', "_")), *l);
    }
    let (best, _) = levels.iter().enumerate().fold((0, f64::NEG_INFINITY), |acc, (i, v)| if *v > acc.1 { (i, *v) } else { acc });
    let mut facts = input.facts.clone();
    facts.kind = DataKind::Scalars;
    let mut out = StepOutput::new(
        Value::Waveform {
            t_s: centres.clone(),
            y: levels.clone(),
            unit: Unit::Decibel,
            name: format!("{} band levels", p.str_or("bands", "octave")),
        },
        facts,
    );
    for (k, v) in &m {
        out.scalars.insert(k.clone(), Scalar::new(*v, "dB", "audio.bands.out.band_level"));
    }
    out.scalars
        .insert("loudest_band_hz".into(), Scalar::new(centres.get(best).copied().unwrap_or(f64::NAN), "Hz", "audio.bands.out.loudest_band_hz"));
    Ok(out.with_text(format!(
        "{} IEC 61260 {} bands; loudest band centred at {} Hz",
        centres.len(),
        p.str_or("bands", "octave").replace('_', "-"),
        centres.get(best).map(|c| fiduwave_help::fmt_num(*c)).unwrap_or_default()
    )))
}

fn run_filterbank(input: &RunInput, p: &Params) -> Result<StepOutput, String> {
    let ch = input.signal()?;
    let n_bands = p.usize_or("n_bands", 16).clamp(2, 128);
    let f_lo = p.f64_or("f_low_hz", 50.0);
    let f_hi = p.f64_or("f_high_hz", ch.fs / 2.0 * 0.9).min(ch.fs / 2.0 * 0.99);
    let kind = p.str_or("bank", "gammatone");
    let chans: Vec<Channel> = match kind {
        "gammatone" => {
            let (centres, rows) = audio::gammatone_bank(&ch.data, ch.fs, n_bands, f_lo, f_hi);
            centres.iter().zip(rows).map(|(c, r)| Channel::new(format!("gammatone {:.0} Hz", c), ch.signal_type, ch.unit, ch.fs, r)).collect()
        }
        _ => {
            // mel / bark / erb: triangular bank applied in the STFT domain, band energies over time
            let frame = ((p.f64_or("frame_s", 0.025) * ch.fs).round() as usize).max(32);
            let hop = ((p.f64_or("hop_s", 0.010) * ch.fs).round() as usize).max(1);
            let nfft = frame.next_power_of_two();
            let (centres, bank) = match kind {
                "bark" => audio::bark_bank(n_bands, nfft, ch.fs, f_lo, f_hi),
                "erb" => audio::erb_bank(n_bands, nfft, ch.fs, f_lo, f_hi),
                _ => {
                    let bank = fiduwave_dsp::features::mel_filterbank(n_bands, nfft, ch.fs, f_lo, f_hi);
                    let centres: Vec<f64> = (0..n_bands)
                        .map(|i| {
                            fiduwave_dsp::features::mel_to_hz(
                                fiduwave_dsp::features::hz_to_mel(f_lo)
                                    + (fiduwave_dsp::features::hz_to_mel(f_hi) - fiduwave_dsp::features::hz_to_mel(f_lo)) * (i + 1) as f64
                                        / (n_bands + 1) as f64,
                            )
                        })
                        .collect();
                    (centres, bank)
                }
            };
            let frames = fiduwave_dsp::features::frames(&ch.data, frame, hop);
            let window = fiduwave_dsp::fir::window_periodic(fiduwave_dsp::fir::Window::Hann, frame);
            let mut energies: Vec<Vec<f64>> = vec![Vec::with_capacity(frames.len()); n_bands];
            for fr in &frames {
                let mut w: Vec<f64> = fr.iter().zip(&window).map(|(a, b)| a * b).collect();
                w.resize(nfft, 0.0);
                let spec = fiduwave_dsp::spectral::rfft(&w);
                let power: Vec<f64> = spec.iter().map(|c| c.norm_sqr()).collect();
                for (b, filt) in bank.iter().enumerate() {
                    energies[b].push(10.0 * filt.iter().zip(&power).map(|(f, pw)| f * pw).sum::<f64>().max(1e-20).log10());
                }
            }
            centres
                .iter()
                .zip(energies)
                .map(|(c, e)| Channel::new(format!("{kind} {:.0} Hz (dB)", c), ch.signal_type, Unit::Decibel, ch.fs / hop as f64, e))
                .collect()
        }
    };
    let n = chans.len();
    let out = multi_output(input, chans);
    Ok(out.with_text(format!(
        "{kind} filter bank with {n} bands from {f_lo} to {f_hi:.0} Hz{}",
        if kind == "gammatone" { " (band-pass signals)" } else { " (band energies per frame, dB)" }
    )))
}

fn run_time_pitch(input: &RunInput, p: &Params) -> Result<StepOutput, String> {
    let ch = input.signal()?;
    let frame = ((p.f64_or("frame_s", 0.05) * ch.fs).round() as usize).max(64);
    let method = p.str_or("method", "stretch");
    let y = if method == "shift" {
        audio::shift_pitch(&ch.data, p.f64_or("semitones", 2.0), frame).map_err(|e| e.to_string())?
    } else {
        audio::stretch_audio(&ch.data, p.f64_or("factor", 1.5).max(0.1), frame).map_err(|e| e.to_string())?
    };
    let n = y.len();
    let out_ch = Channel::new(format!("{} ({method})", ch.name), ch.signal_type, ch.unit, ch.fs, y);
    let out = new_signal(input, out_ch);
    Ok(out.with_text(if method == "shift" {
        format!("pitch shifted by {:+} semitones with a phase vocoder (length unchanged)", p.f64_or("semitones", 2.0))
    } else {
        format!("time stretched by {} (phase vocoder): {} → {n} samples", p.f64_or("factor", 1.5), ch.len())
    }))
}

pub fn blocks() -> Vec<BlockDef> {
    let frames = || vec![ParamDef::num("frame_s", 0.025, &[0.05], 0.002, 5.0), ParamDef::num("hop_s", 0.010, &[0.02], 0.001, 5.0)];
    vec![
        simple(
            "audio.gtcc",
            "Gammatone cepstral coefficients with deltas",
            Category::Audio,
            "MATLAB gtcc, audioDelta",
            DataKind::Samples,
            DataKind::Matrix,
            [
                frames(),
                vec![
                    ParamDef::int("n_bands", 32, &[], 4, 128),
                    ParamDef::int("n_coeffs", 13, &[20], 1, 64),
                    ParamDef::boolean("include_deltas", true, &[]),
                    ParamDef::int("delta_width", 2, &[], 1, 9).advanced(),
                ],
            ]
            .concat(),
            vec!["n_frames"],
            vec![],
            run_gtcc,
        ),
        simple(
            "audio.descriptors",
            "Spectral descriptors per frame (centroid, spread, skewness, kurtosis, entropy, crest, slope, decrease, flatness, rolloff)",
            Category::Audio,
            "MATLAB spectralCentroid, spectralSpread, spectralSkewness, spectralKurtosis, spectralEntropy, spectralCrest, spectralSlope, spectralDecrease, spectralFlatness, spectralRolloffPoint",
            DataKind::Samples,
            DataKind::Multi,
            frames(),
            vec!["mean_centroid_hz", "mean_skewness", "mean_kurtosis", "mean_entropy", "mean_crest", "mean_flatness", "mean_rolloff_hz"],
            vec![],
            run_descriptors,
        ),
        simple(
            "audio.pitch_methods",
            "Pitch by PEF, cepstrum, LHS or SRH with harmonic ratio",
            Category::Audio,
            "MATLAB pitch('Method', 'PEF' | 'CEP' | 'LHS' | 'SRH'), harmonicRatio",
            DataKind::Samples,
            DataKind::Multi,
            [
                vec![
                    ParamDef::choice("method", "pef", &["cep", "srh"], &["pef", "cep", "lhs", "srh"]),
                    ParamDef::num("f_min_hz", 50.0, &[], 10.0, 5000.0),
                    ParamDef::num("f_max_hz", 400.0, &[], 20.0, 10000.0),
                    ParamDef::num("voiced_threshold", 0.5, &[], 0.0, 1.0),
                ],
                frames(),
            ]
            .concat(),
            vec!["median_f0_hz", "voiced_fraction", "mean_harmonic_ratio"],
            vec![],
            run_pitch,
        ),
        simple(
            "audio.loudness_bs1770",
            "Integrated loudness (ITU-R BS.1770 / EBU R128)",
            Category::Audio,
            "MATLAB integratedLoudness, loudnessMeter",
            DataKind::Any,
            DataKind::Scalars,
            vec![ParamDef::num("target_lufs", -23.0, &[-14.0], -60.0, 0.0)],
            vec!["integrated_lufs", "loudness_range_lu", "true_peak_dbtp", "max_momentary_lufs", "max_short_term_lufs", "gain_to_target_db"],
            vec![],
            run_loudness,
        ),
        simple(
            "audio.weighting",
            "Frequency weighting (A, C, K)",
            Category::Audio,
            "MATLAB weightingFilter",
            DataKind::Samples,
            DataKind::Samples,
            vec![ParamDef::choice("weighting", "A", &["C"], &["A", "C", "K", "A_iir", "C_iir"])],
            vec!["level_change_db", "weighted_level_db"],
            vec![],
            run_weighting,
        ),
        simple(
            "audio.bands",
            "Octave and third-octave band levels",
            Category::Audio,
            "MATLAB octaveFilterBank, splMeter bands",
            DataKind::Samples,
            DataKind::Scalars,
            vec![ParamDef::choice("bands", "octave", &["third_octave"], &["octave", "third_octave"])],
            vec!["band_level", "loudest_band_hz"],
            vec![],
            run_bands,
        ),
        simple(
            "audio.filterbank",
            "Auditory filter banks (gammatone, mel, bark, ERB)",
            Category::Audio,
            "MATLAB gammatoneFilterBank, designAuditoryFilterBank (mel, bark, erb)",
            DataKind::Samples,
            DataKind::Multi,
            [
                vec![
                    ParamDef::choice("bank", "gammatone", &["mel", "bark"], &["gammatone", "mel", "bark", "erb"]),
                    ParamDef::int("n_bands", 16, &[32], 2, 128),
                    ParamDef::num("f_low_hz", 50.0, &[], 1.0, 20000.0),
                    ParamDef::num("f_high_hz", 4000.0, &[], 10.0, 96000.0),
                ],
                frames(),
            ]
            .concat(),
            vec![],
            vec![],
            run_filterbank,
        ),
        simple(
            "audio.time_pitch",
            "Time stretch / pitch shift (phase vocoder)",
            Category::Audio,
            "MATLAB stretchAudio, shiftPitch",
            DataKind::Samples,
            DataKind::Samples,
            vec![
                ParamDef::choice("method", "stretch", &["shift"], &["stretch", "shift"]),
                ParamDef::num("factor", 1.5, &[0.75], 0.1, 10.0),
                ParamDef::num("semitones", 2.0, &[-5.0], -24.0, 24.0),
                ParamDef::num("frame_s", 0.05, &[], 0.005, 1.0).advanced(),
            ],
            vec![],
            vec![],
            run_time_pitch,
        ),
    ]
}
