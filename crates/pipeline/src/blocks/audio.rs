//! Audio and speech pack: frame features, MFCC, pitch with jitter/shimmer, formants, voice
//! activity, loudness and spectral-subtraction denoising.

use super::{derived_signal, matrix_output, multi_output, new_signal, scalars_output, simple, simple_with_facts};
use crate::{BlockDef, Category, Matrix, MatrixKind, ParamDef, RunInput, Scalar, StepOutput};
use fiduwave_biosignal::audio;
use fiduwave_dsp::features::{self, PitchMethod};
use fiduwave_signal_model::{Channel, DataKind, Event, EventSource, Params, ParamsExt, QualityLabel, QualityStrip, SignalFacts, SignalType, Unit};

fn run_features(input: &RunInput, p: &Params) -> Result<StepOutput, String> {
    let ch = input.signal()?;
    let (times, rows, names) =
        audio::frame_features(&ch.data, ch.fs, p.f64_or("frame_s", 0.03), p.f64_or("hop_s", 0.01)).map_err(|e| e.to_string())?;
    let fs_out = 1.0 / p.f64_or("hop_s", 0.01);
    let track = |(k, key): (usize, &&str)| {
        let (name, unit) = match *key {
            "rms_db" => ("level".to_string(), Unit::Decibel),
            other => (other.trim_end_matches("_hz").replace('_', " "), if other.ends_with("_hz") { Unit::Hertz } else { Unit::Au }),
        };
        let mut c = Channel::new(name, ch.signal_type, unit, fs_out, rows.iter().map(|r| r[k]).collect());
        c.start_s = ch.start_s + times[0];
        c
    };
    let chans: Vec<Channel> = names.iter().enumerate().map(track).collect();
    let mut out = multi_output(input, chans);
    for (k, n) in names.iter().enumerate() {
        let col: Vec<f64> = rows.iter().map(|r| r[k]).filter(|v| v.is_finite()).collect();
        out.scalars.insert(format!("mean_{n}"), Scalar::new(fiduwave_dsp::stats::mean(&col), "", &format!("audio.features.out.mean_{n}")));
    }
    Ok(out)
}

fn run_mfcc(input: &RunInput, p: &Params) -> Result<StepOutput, String> {
    let ch = input.signal()?;
    let frame = ((p.f64_or("frame_s", 0.025) * ch.fs) as usize).max(16);
    let hop = ((p.f64_or("hop_s", 0.010) * ch.fs) as usize).max(1);
    let (times, coeffs) =
        features::mfcc(&ch.data, ch.fs, frame, hop, p.usize_or("n_mels", 26), p.usize_or("n_mfcc", 13)).map_err(|e| e.to_string())?;
    let n = coeffs.first().map(|c| c.len()).unwrap_or(0);
    let mut m = Matrix::from_time_frames(MatrixKind::Features, times, (0..n).map(|i| i as f64).collect(), &coeffs);
    m.y_label = "MFCC index".into();
    m.value_label = "coefficient".into();
    Ok(matrix_output(input, m))
}

fn run_pitch(input: &RunInput, p: &Params) -> Result<StepOutput, String> {
    let ch = input.signal()?;
    let method = if p.str_or("method", "yin") == "autocorrelation" { PitchMethod::Autocorrelation } else { PitchMethod::Yin };
    let hop = p.f64_or("hop_s", 0.01);
    let (times, f0, m) =
        audio::pitch(&ch.data, ch.fs, p.f64_or("frame_s", 0.04), hop, p.f64_or("f_min_hz", 60.0), p.f64_or("f_max_hz", 500.0), method);
    if times.is_empty() {
        return Err("signal shorter than one frame".into());
    }
    let mut out_ch = Channel::new("f0".to_string(), SignalType::Audio, Unit::Hertz, 1.0 / hop, f0);
    out_ch.start_s = ch.start_s + times[0];
    let mut out = new_signal(input, out_ch);
    for (k, v) in &m {
        out.scalars.insert(
            k.clone(),
            Scalar::new(
                *v,
                if k.contains("hz") {
                    "Hz"
                } else if k.contains("pct") {
                    "%"
                } else {
                    ""
                },
                format!("audio.pitch.out.{k}"),
            ),
        );
    }
    Ok(out)
}

fn run_formants(input: &RunInput, p: &Params) -> Result<StepOutput, String> {
    let ch = input.signal()?;
    let hop = p.f64_or("hop_s", 0.01);
    let (times, tracks) = audio::formant_tracks(&ch.data, ch.fs, p.f64_or("frame_s", 0.03), hop, p.f64_or("highest_formant_hz", 5000.0));
    if times.is_empty() {
        return Err("signal shorter than one frame".into());
    }
    let chans: Vec<Channel> = tracks
        .iter()
        .enumerate()
        .map(|(i, t)| {
            let mut c = Channel::new(format!("F{}", i + 1), SignalType::Audio, Unit::Hertz, 1.0 / hop, t.clone());
            c.start_s = ch.start_s + times[0];
            c
        })
        .collect();
    let mut out = multi_output(input, chans);
    for (i, t) in tracks.iter().enumerate() {
        let valid: Vec<f64> = t.iter().copied().filter(|v| v.is_finite()).collect();
        out.scalars
            .insert(format!("f{}_median_hz", i + 1), Scalar::new(fiduwave_dsp::stats::median(&valid), "Hz", "audio.formants.out.formant_median_hz"));
    }
    Ok(out)
}

fn run_vad(input: &RunInput, p: &Params) -> Result<StepOutput, String> {
    let ch = input.signal()?;
    let (segs, active) = audio::activity(&ch.data, ch.fs, p.f64_or("margin_db", 10.0), p.f64_or("min_duration_s", 0.1));
    let events: Vec<Event> = segs
        .iter()
        .map(|(a, b)| Event {
            time_s: ch.start_s + a,
            label: "active".into(),
            duration_s: Some(b - a),
            channel: None,
            source: EventSource::Detector("audio.activity".into()),
        })
        .collect();
    let window = 1.0;
    let n_windows = (ch.duration_s() / window).ceil() as usize;
    let labels: Vec<QualityLabel> = (0..n_windows)
        .map(|i| {
            let t0 = i as f64 * window;
            if segs.iter().any(|(a, b)| *a < t0 + window && *b > t0) { QualityLabel::Good } else { QualityLabel::Poor }
        })
        .collect();
    let mut out = StepOutput::new(crate::Value::Signal(ch.clone()), input.facts.clone()).with_events(events);
    out.quality =
        Some(QualityStrip { window_s: window, scores: labels.iter().map(|l| if *l == QualityLabel::Good { 1.0 } else { 0.0 }).collect(), labels });
    out.scalars.insert("active_fraction".into(), Scalar::new(active, "", "audio.activity.out.active_fraction"));
    out.scalars.insert("n_segments".into(), Scalar::new(segs.len() as f64, "", "audio.activity.out.n_segments"));
    out.scalars.insert("total_active_s".into(), Scalar::new(segs.iter().map(|(a, b)| b - a).sum(), "s", "audio.activity.out.total_active_s"));
    Ok(out)
}

fn run_loudness(input: &RunInput, _p: &Params) -> Result<StepOutput, String> {
    let ch = input.signal()?;
    let m = audio::loudness(&ch.data, ch.fs);
    Ok(scalars_output(input, "audio.loudness", "", &m))
}

fn run_denoise(input: &RunInput, p: &Params) -> Result<StepOutput, String> {
    let ch = input.signal()?;
    let frame = ((p.f64_or("frame_s", 0.032) * ch.fs) as usize).max(32);
    let y =
        features::spectral_subtraction(&ch.data, frame, p.usize_or("noise_frames", 10), p.f64_or("over_subtraction", 2.0), p.f64_or("floor", 0.02))
            .map_err(|e| e.to_string())?;
    let before = features::snr_estimate_db(&ch.data, frame);
    let after = features::snr_estimate_db(&y, frame);
    let mut out = derived_signal(input, y, "")?;
    out.scalars.insert("snr_before_db".into(), Scalar::new(before, "dB", "audio.denoise.out.snr_before_db"));
    out.scalars.insert("snr_after_db".into(), Scalar::new(after, "dB", "audio.denoise.out.snr_after_db"));
    Ok(out)
}

fn multi_facts(f: &SignalFacts, _p: &Params) -> SignalFacts {
    let mut g = f.clone();
    g.kind = DataKind::Multi;
    g
}

fn matrix_facts(f: &SignalFacts, _p: &Params) -> SignalFacts {
    let mut g = f.clone();
    g.kind = DataKind::Matrix;
    g
}

pub fn blocks() -> Vec<BlockDef> {
    vec![
        simple_with_facts(
            "audio.features",
            "Frame features (RMS, ZCR, spectral)",
            Category::Audio,
            "Peeters 2004 (audio features)",
            DataKind::Samples,
            DataKind::Multi,
            vec![ParamDef::num("frame_s", 0.03, &[], 0.001, 10.0), ParamDef::num("hop_s", 0.01, &[], 0.0001, 10.0)],
            vec![
                "mean_rms_db",
                "mean_zero_crossing_rate",
                "mean_spectral_centroid_hz",
                "mean_spectral_flatness",
                "mean_spectral_rolloff_hz",
                "mean_spectral_flux",
            ],
            vec![],
            multi_facts,
            run_features,
        ),
        simple_with_facts(
            "audio.mfcc",
            "MFCC",
            Category::Audio,
            "Davis & Mermelstein 1980",
            DataKind::Samples,
            DataKind::Matrix,
            vec![
                ParamDef::num("frame_s", 0.025, &[], 0.001, 10.0),
                ParamDef::num("hop_s", 0.010, &[], 0.0001, 10.0),
                ParamDef::int("n_mels", 26, &[], 4, 256),
                ParamDef::int("n_mfcc", 13, &[], 1, 64),
            ],
            vec![],
            vec![],
            matrix_facts,
            run_mfcc,
        ),
        simple_with_facts(
            "audio.pitch",
            "Pitch (f0), jitter & shimmer",
            Category::Audio,
            "de Cheveigné & Kawahara 2002 (YIN)",
            DataKind::Samples,
            DataKind::Samples,
            vec![
                ParamDef::choice("method", "yin", &["autocorrelation"], &["yin", "autocorrelation"]),
                ParamDef::num("frame_s", 0.04, &[], 0.005, 1.0),
                ParamDef::num("hop_s", 0.01, &[], 0.0005, 1.0),
                ParamDef::num("f_min_hz", 60.0, &[], 10.0, 5000.0),
                ParamDef::num("f_max_hz", 500.0, &[], 20.0, 20000.0),
            ],
            vec![
                "voiced_fraction",
                "f0_mean_hz",
                "f0_median_hz",
                "f0_sd_hz",
                "f0_min_hz",
                "f0_max_hz",
                "jitter_pct",
                "shimmer_pct",
                "mean_confidence",
            ],
            vec![],
            |f, _| {
                let mut g = f.clone();
                g.unit = Unit::Hertz;
                g
            },
            run_pitch,
        ),
        simple_with_facts(
            "audio.formants",
            "Formants (LPC)",
            Category::Audio,
            "Markel & Gray 1976",
            DataKind::Samples,
            DataKind::Multi,
            vec![
                ParamDef::num("highest_formant_hz", 5000.0, &[4500.0, 5500.0], 2000.0, 20000.0),
                ParamDef::num("frame_s", 0.03, &[], 0.005, 1.0),
                ParamDef::num("hop_s", 0.01, &[], 0.0005, 1.0),
            ],
            vec!["formant_median_hz"],
            vec![],
            multi_facts,
            run_formants,
        ),
        simple(
            "audio.activity",
            "Voice / sound activity",
            Category::Audio,
            "none",
            DataKind::Samples,
            DataKind::Samples,
            vec![ParamDef::num("margin_db", 10.0, &[6.0, 15.0], 0.0, 60.0), ParamDef::num("min_duration_s", 0.1, &[], 0.0, 60.0)],
            vec!["active_fraction", "n_segments", "total_active_s"],
            vec![],
            run_vad,
        ),
        simple(
            "audio.loudness",
            "Loudness & clipping",
            Category::Audio,
            "none",
            DataKind::Samples,
            DataKind::Scalars,
            vec![],
            vec!["rms_dbfs", "peak_dbfs", "crest_factor_db", "clipped_samples_pct", "snr_estimate_db", "duration_s"],
            vec![],
            run_loudness,
        ),
        simple(
            "audio.denoise",
            "Spectral subtraction denoise",
            Category::Audio,
            "Boll 1979",
            DataKind::Samples,
            DataKind::Samples,
            vec![
                ParamDef::num("frame_s", 0.032, &[], 0.004, 1.0),
                ParamDef::int("noise_frames", 10, &[], 1, 1000),
                ParamDef::num("over_subtraction", 2.0, &[1.5, 3.0], 0.0, 10.0),
                ParamDef::num("floor", 0.02, &[], 0.0, 1.0),
            ],
            vec!["snr_before_db", "snr_after_db"],
            vec![],
            run_denoise,
        ),
    ]
}
