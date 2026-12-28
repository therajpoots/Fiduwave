//! Time–frequency analysis and wavelets: spectrogram (STFT), scalogram (CWT), discrete wavelet
//! decomposition, wavelet denoising and baseline removal, mel spectrogram, band power over time.

use super::{derived_signal, matrix_output, multi_output, simple, simple_with_facts};
use crate::{BlockDef, Category, Matrix, MatrixKind, ParamDef, RunInput, Scalar, StepOutput};
use fiduwave_dsp::fir::Window;
use fiduwave_dsp::psd::stft;
use fiduwave_dsp::spectral::{Detrend, Scaling, welch};
use fiduwave_dsp::wavelet::{self, CwtWavelet, Wavelet};
use fiduwave_signal_model::{Channel, DataKind, Params, ParamsExt, SignalFacts, Unit};

fn matrix_facts(f: &SignalFacts, _p: &Params) -> SignalFacts {
    let mut g = f.clone();
    g.kind = DataKind::Matrix;
    g
}

fn multi_facts(f: &SignalFacts, _p: &Params) -> SignalFacts {
    let mut g = f.clone();
    g.kind = DataKind::Multi;
    g
}

fn run_spectrogram(input: &RunInput, p: &Params) -> Result<StepOutput, String> {
    let ch = input.signal()?;
    let window_s = p.f64_or("window_s", 1.0);
    let overlap = p.f64_or("overlap", 0.75).clamp(0.0, 0.95);
    if ch.len() < 8 {
        return Err(format!("{} are too few for a spectrogram", fiduwave_help::count(ch.len(), "sample")));
    }
    let nperseg = ((window_s * ch.fs) as usize).max(8).min(ch.len());
    let noverlap = (nperseg as f64 * overlap) as usize;
    let win = Window::parse(p.str_or("window", "hann")).unwrap_or(Window::Hann);
    let (times, freqs, frames) = stft(&ch.data, ch.fs, win, nperseg, noverlap).map_err(|e| e.to_string())?;
    let wsum: f64 = fiduwave_dsp::fir::window_periodic(win, nperseg).iter().map(|w| w * w).sum();
    let db = p.bool_or("db", true);
    let fmax = p.f64_or("max_hz", 0.0);
    let keep: Vec<usize> = (0..freqs.len()).filter(|&i| fmax <= 0.0 || freqs[i] <= fmax).collect();
    let mut power: Vec<Vec<f64>> =
        frames.iter().map(|fr| keep.iter().map(|&i| fr[i].norm_sqr() / (ch.fs * wsum) * if i == 0 { 1.0 } else { 2.0 }).collect()).collect();
    if db {
        let least = super::quietest(power.iter().flatten().copied().fold(0.0, f64::max));
        power.iter_mut().flatten().for_each(|v| *v = 10.0 * v.max(least).log10());
    }
    let mut m = Matrix::from_time_frames(MatrixKind::Spectrogram, times, keep.iter().map(|&i| freqs[i]).collect(), &power);
    m.value_label = if db { "power (dB)".into() } else { "power".into() };
    m.log_scale = false;
    let mut out = matrix_output(input, m);
    out.scalars
        .insert("time_resolution_s".into(), Scalar::new(nperseg as f64 * (1.0 - overlap) / ch.fs, "s", "timefreq.spectrogram.out.time_resolution_s"));
    out.scalars
        .insert("frequency_resolution_hz".into(), Scalar::new(ch.fs / nperseg as f64, "Hz", "timefreq.spectrogram.out.frequency_resolution_hz"));
    out.scalars.insert("n_frames".into(), Scalar::new(frames.len() as f64, "", "timefreq.spectrogram.out.n_frames"));
    Ok(out)
}

fn run_cwt(input: &RunInput, p: &Params) -> Result<StepOutput, String> {
    let ch = input.signal()?;
    let wavelet = CwtWavelet::parse(p.str_or("wavelet", "morlet")).ok_or("unknown wavelet")?;
    let fmin = p.f64_or("f_min_hz", 1.0);
    let fmax = p.f64_or("f_max_hz", (ch.fs / 2.0).min(50.0));
    let n_freqs = p.usize_or("n_frequencies", 40).clamp(2, 400);
    let step = p.usize_or("time_step", ((ch.len() / 2000).max(1)) as i64 as usize).max(1);
    let s = wavelet::cwt(&ch.data, ch.fs, wavelet, fmin, fmax, n_freqs, step).map_err(|e| e.to_string())?;
    let db = p.bool_or("db", false);
    let rows = s.freqs_hz.len();
    let cols = s.times_s.len();
    let mut data = vec![0.0; rows * cols];
    for fi in 0..rows {
        for ti in 0..cols {
            data[fi * cols + ti] = s.at(fi, ti);
        }
    }
    if db {
        let least = super::quietest(data.iter().copied().fold(0.0, f64::max).powi(2)).sqrt();
        data.iter_mut().for_each(|v| *v = 20.0 * v.max(least).log10());
    }
    let m = Matrix {
        kind: MatrixKind::Scalogram,
        rows,
        cols,
        data,
        x: s.times_s.clone(),
        y: s.freqs_hz.clone(),
        x_label: "time (s)".into(),
        y_label: "frequency (Hz)".into(),
        value_label: if db { "magnitude (dB)".into() } else { "magnitude".into() },
        ..Default::default()
    };
    let mut out = matrix_output(input, m);
    // ridge: frequency of maximum per time
    let ridge: Vec<f64> =
        (0..cols).map(|ti| (0..rows).max_by(|a, b| s.at(*a, ti).total_cmp(&s.at(*b, ti))).map(|fi| s.freqs_hz[fi]).unwrap_or(f64::NAN)).collect();
    out.scalars.insert("median_ridge_hz".into(), Scalar::new(fiduwave_dsp::stats::median(&ridge), "Hz", "timefreq.cwt.out.median_ridge_hz"));
    Ok(out)
}

fn run_dwt(input: &RunInput, p: &Params) -> Result<StepOutput, String> {
    let ch = input.signal()?;
    let w = Wavelet::parse(p.str_or("wavelet", "db4")).ok_or("unknown wavelet")?;
    let levels = p.usize_or("levels", 5).max(1);
    let c = wavelet::wavedec(&ch.data, w, levels).map_err(|e| e.to_string())?;
    let energy = wavelet::energy_by_level(&c);
    // reconstruct each level separately as a signal at the original rate
    let mut chans = Vec::new();
    let n_levels = c.details.len();
    for k in 0..n_levels {
        let mut only = c.clone();
        for (j, d) in only.details.iter_mut().enumerate() {
            if j != k {
                for v in d.iter_mut() {
                    *v = 0.0;
                }
            }
        }
        for v in only.approximation.iter_mut() {
            *v = 0.0;
        }
        let rec = wavelet::waverec(&only);
        let f_hi = ch.fs / 2f64.powi(k as i32 + 1);
        let f_lo = ch.fs / 2f64.powi(k as i32 + 2);
        chans.push(Channel::new(
            format!("D{} ({}–{} Hz)", k + 1, fiduwave_help::fmt_short(f_lo), fiduwave_help::fmt_short(f_hi)),
            ch.signal_type,
            ch.unit,
            ch.fs,
            rec,
        ));
    }
    let mut only = c.clone();
    for d in only.details.iter_mut() {
        for v in d.iter_mut() {
            *v = 0.0;
        }
    }
    let rec = wavelet::waverec(&only);
    chans.push(Channel::new(
        format!("A{} (< {} Hz)", n_levels, fiduwave_help::fmt_short(ch.fs / 2f64.powi(n_levels as i32 + 1))),
        ch.signal_type,
        ch.unit,
        ch.fs,
        rec,
    ));
    let mut out = multi_output(input, chans);
    for (k, e) in energy.iter().enumerate() {
        let name = if k < n_levels { format!("energy_d{}", k + 1) } else { format!("energy_a{}", n_levels) };
        out.scalars.insert(name, Scalar::new(*e, "", "timefreq.dwt.out.energy_level"));
    }
    out.scalars.insert("levels".into(), Scalar::new(n_levels as f64, "", "timefreq.dwt.out.levels"));
    Ok(out)
}

fn run_wavelet_denoise(input: &RunInput, p: &Params) -> Result<StepOutput, String> {
    let ch = input.signal()?;
    let w = Wavelet::parse(p.str_or("wavelet", "db4")).ok_or("unknown wavelet")?;
    let levels = p.usize_or("levels", 5).max(1);
    let scale = p.f64_or("threshold_scale", 1.0);
    let y = wavelet::denoise(&ch.data, w, levels, scale).map_err(|e| e.to_string())?;
    let removed: f64 =
        ch.data.iter().zip(&y).map(|(a, b)| (a - b).powi(2)).sum::<f64>().sqrt() / ch.data.iter().map(|v| v * v).sum::<f64>().sqrt().max(1e-300);
    let mut out = derived_signal(input, y, "")?;
    out.scalars.insert("removed_fraction".into(), Scalar::new(removed, "", "timefreq.wavelet_denoise.out.removed_fraction"));
    Ok(out)
}

fn run_wavelet_baseline(input: &RunInput, p: &Params) -> Result<StepOutput, String> {
    let ch = input.signal()?;
    let w = Wavelet::parse(p.str_or("wavelet", "db4")).ok_or("unknown wavelet")?;
    let levels = p.usize_or("levels", 8).max(1);
    let y = wavelet::remove_baseline(&ch.data, w, levels).map_err(|e| e.to_string())?;
    let mut out = derived_signal(input, y, "")?;
    let cutoff = ch.fs / 2f64.powi(levels as i32 + 1);
    out.facts.band = Some((cutoff, out.facts.band.map(|b| b.1).unwrap_or(ch.fs / 2.0)));
    out.scalars.insert("approximate_cutoff_hz".into(), Scalar::new(cutoff, "Hz", "timefreq.wavelet_baseline.out.approximate_cutoff_hz"));
    Ok(out)
}

fn run_mel(input: &RunInput, p: &Params) -> Result<StepOutput, String> {
    let ch = input.signal()?;
    let frame = ((p.f64_or("frame_s", 0.025) * ch.fs) as usize).max(16);
    let hop = ((p.f64_or("hop_s", 0.010) * ch.fs) as usize).max(1);
    let n_mels = p.usize_or("n_mels", 40).clamp(4, 256);
    let fmax = p.f64_or("f_max_hz", ch.fs / 2.0).min(ch.fs / 2.0);
    let (times, centres, logmel) =
        fiduwave_dsp::features::mel_spectrogram(&ch.data, ch.fs, frame, hop, n_mels, p.f64_or("f_min_hz", 0.0), fmax).map_err(|e| e.to_string())?;
    let mut m = Matrix::from_time_frames(MatrixKind::Spectrogram, times, centres, &logmel);
    m.y_label = "mel band centre (Hz)".into();
    m.value_label = "log power".into();
    Ok(matrix_output(input, m))
}

fn run_band_power_over_time(input: &RunInput, p: &Params) -> Result<StepOutput, String> {
    let ch = input.signal()?;
    let window_s = p.f64_or("window_s", 2.0);
    let step_s = p.f64_or("step_s", 0.5);
    let bands_text = p.str_or("bands", "delta:0.5-4, theta:4-8, alpha:8-13, beta:13-30");
    let relative = p.bool_or("relative", false);
    let mut bands: Vec<(String, f64, f64)> = Vec::new();
    for item in bands_text.split(',') {
        let item = item.trim();
        if item.is_empty() {
            continue;
        }
        let (name, range) = item.split_once(':').unwrap_or(("band", item));
        let (lo, hi) = range.split_once('-').ok_or_else(|| format!("band '{item}' must look like name:low-high"))?;
        bands.push((name.trim().to_string(), lo.trim().parse().map_err(|_| "bad band edge")?, hi.trim().parse().map_err(|_| "bad band edge")?));
    }
    let w = ((window_s * ch.fs) as usize).max(16);
    let s = ((step_s * ch.fs) as usize).max(1);
    let fs_out = ch.fs / s as f64;
    let mut series: Vec<Vec<f64>> = vec![Vec::new(); bands.len()];
    let mut i = 0;
    while i + w <= ch.len() {
        let seg = &ch.data[i..i + w];
        let spec = welch(seg, ch.fs, Window::Hann, (w / 2).max(8), None, None, Detrend::Constant, Scaling::Density).map_err(|e| e.to_string())?;
        let total = if relative {
            spec.band_power(bands.iter().map(|b| b.1).fold(f64::INFINITY, f64::min), bands.iter().map(|b| b.2).fold(0.0, f64::max)).max(1e-300)
        } else {
            1.0
        };
        for (k, b) in bands.iter().enumerate() {
            series[k].push(spec.band_power(b.1, b.2) / total);
        }
        i += s;
    }
    if series.first().map(|v| v.is_empty()).unwrap_or(true) {
        return Err("signal shorter than one window".into());
    }
    // a share has no unit, a power the square of the signal's unit
    let (what, unit) = if relative { ("share", Unit::Au) } else { ("power", ch.unit.squared()) };
    let track = |((name, low, high), values): (&(String, f64, f64), Vec<f64>)| {
        let mut c = Channel::new(format!("{name} {what} ({low}–{high} Hz)"), ch.signal_type, unit, fs_out, values);
        c.start_s = ch.start_s + window_s / 2.0;
        c
    };
    let chans: Vec<Channel> = bands.iter().zip(series).map(track).collect();
    Ok(multi_output(input, chans))
}

pub fn blocks() -> Vec<BlockDef> {
    vec![
        simple_with_facts(
            "timefreq.spectrogram",
            "Spectrogram (STFT)",
            Category::TimeFrequency,
            "Allen 1977; Oppenheim & Schafer",
            DataKind::Samples,
            DataKind::Matrix,
            vec![
                ParamDef::num("window_s", 1.0, &[0.5, 2.0], 0.001, 1e4),
                ParamDef::num("overlap", 0.75, &[0.5], 0.0, 0.95),
                ParamDef::choice("window", "hann", &["hamming"], &Window::ALL),
                ParamDef::boolean("db", true, &[]),
                ParamDef::num("max_hz", 0.0, &[], 0.0, 1e6),
            ],
            vec!["time_resolution_s", "frequency_resolution_hz", "n_frames"],
            vec![],
            matrix_facts,
            run_spectrogram,
        ),
        simple_with_facts(
            "timefreq.cwt",
            "Scalogram (continuous wavelet)",
            Category::TimeFrequency,
            "Torrence & Compo 1998",
            DataKind::Samples,
            DataKind::Matrix,
            vec![
                ParamDef::choice("wavelet", "morlet", &["ricker"], &["morlet", "ricker"]),
                ParamDef::num("f_min_hz", 1.0, &[], 0.0001, 1e6),
                ParamDef::num("f_max_hz", 50.0, &[], 0.001, 1e6),
                ParamDef::int("n_frequencies", 40, &[], 2, 400),
                ParamDef::int("time_step", 1, &[], 1, 100000).advanced(),
                ParamDef::boolean("db", false, &[]),
            ],
            vec!["median_ridge_hz"],
            vec![],
            matrix_facts,
            run_cwt,
        ),
        simple_with_facts(
            "timefreq.dwt",
            "Wavelet decomposition (DWT levels)",
            Category::TimeFrequency,
            "Mallat 1989; Daubechies 1992",
            DataKind::Samples,
            DataKind::Multi,
            vec![ParamDef::choice("wavelet", "db4", &["haar", "db2"], &["haar", "db2", "db3", "db4"]), ParamDef::int("levels", 5, &[4, 6], 1, 16)],
            vec!["energy_level", "levels"],
            vec![],
            multi_facts,
            run_dwt,
        ),
        simple(
            "timefreq.wavelet_denoise",
            "Wavelet denoise",
            Category::Preprocess,
            "Donoho & Johnstone 1994 (universal threshold)",
            DataKind::Samples,
            DataKind::Samples,
            vec![
                ParamDef::choice("wavelet", "db4", &["db2"], &["haar", "db2", "db3", "db4"]),
                ParamDef::int("levels", 5, &[4, 6], 1, 16),
                ParamDef::num("threshold_scale", 1.0, &[0.7, 1.4], 0.01, 10.0),
            ],
            vec!["removed_fraction"],
            vec![],
            run_wavelet_denoise,
        ),
        simple_with_facts(
            "timefreq.wavelet_baseline",
            "Wavelet baseline removal",
            Category::Preprocess,
            "none",
            DataKind::Samples,
            DataKind::Samples,
            vec![ParamDef::choice("wavelet", "db4", &[], &["haar", "db2", "db3", "db4"]), ParamDef::int("levels", 8, &[7, 9], 1, 16)],
            vec!["approximate_cutoff_hz"],
            vec![],
            |f, p| {
                let mut g = f.clone();
                let cutoff = f.fs / 2f64.powi(p.usize_or("levels", 8) as i32 + 1);
                let (lo, hi) = f.band.unwrap_or((0.0, f.fs / 2.0));
                g.band = Some((lo.max(cutoff), hi));
                g
            },
            run_wavelet_baseline,
        ),
        simple_with_facts(
            "timefreq.mel_spectrogram",
            "Mel spectrogram",
            Category::TimeFrequency,
            "Stevens, Volkmann & Newman 1937 (mel scale)",
            DataKind::Samples,
            DataKind::Matrix,
            vec![
                ParamDef::num("frame_s", 0.025, &[], 0.001, 10.0),
                ParamDef::num("hop_s", 0.010, &[], 0.0001, 10.0),
                ParamDef::int("n_mels", 40, &[], 4, 256),
                ParamDef::num("f_min_hz", 0.0, &[], 0.0, 1e5),
                ParamDef::num("f_max_hz", 8000.0, &[], 1.0, 1e6),
            ],
            vec![],
            vec![],
            matrix_facts,
            run_mel,
        ),
        simple_with_facts(
            "timefreq.band_power_over_time",
            "Band power over time",
            Category::TimeFrequency,
            "none",
            DataKind::Samples,
            DataKind::Multi,
            vec![
                ParamDef::text("bands", "delta:0.5-4, theta:4-8, alpha:8-13, beta:13-30"),
                ParamDef::num("window_s", 2.0, &[1.0, 4.0], 0.05, 1e4),
                ParamDef::num("step_s", 0.5, &[], 0.01, 1e4),
                ParamDef::boolean("relative", false, &[]),
            ],
            vec![],
            vec!["GEN-008"],
            multi_facts,
            run_band_power_over_time,
        ),
    ]
}
