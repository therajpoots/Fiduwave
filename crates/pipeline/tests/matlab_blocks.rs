//! Smoke test of every MATLAB-coverage block: each runs with its default parameters on a
//! synthetic recording (plus the inputs it needs) and must finish with status Ok.

use fiduwave_biosignal::synth::{EcgParams, synthetic_ecg};
use fiduwave_pipeline::{Pipeline, RunOptions, StepStatus, run};
use fiduwave_signal_model::{Channel, Recording, SignalType, Unit};

fn recording() -> Recording {
    let fs = 250.0;
    let s = synthetic_ecg(&EcgParams { duration_s: 40.0, fs, hr_bpm: 68.0, noise_mv: 0.02, ..Default::default() });
    let mut rec = Recording::new("synthetic");
    let n = s.ecg.len();
    rec.channels.push(Channel::new("ECG", SignalType::Ecg, Unit::Millivolt, fs, s.ecg.clone()));
    let other: Vec<f64> = (0..n).map(|i| (2.0 * std::f64::consts::PI * 1.2 * i as f64 / fs).sin() + 0.1 * s.ecg[i]).collect();
    rec.channels.push(Channel::new("PPG", SignalType::Ppg, Unit::Au, fs, other));
    let group: Vec<f64> = (0..n).map(|i| (i / (n / 5 + 1)) as f64).collect();
    rec.channels.push(Channel::new("group", SignalType::Unknown, Unit::Au, fs, group));
    let binary: Vec<f64> = (0..n).map(|i| if (i / 125) % 2 == 0 { 0.0 } else { 1.0 }).collect();
    rec.channels.push(Channel::new("pulses", SignalType::Unknown, Unit::Au, fs, binary));
    let fs_audio = 8000.0;
    let audio: Vec<f64> = (0..(6.0 * fs_audio) as usize)
        .map(|i| {
            let t = i as f64 / fs_audio;
            0.3 * (2.0 * std::f64::consts::PI * 150.0 * t).sin()
                + 0.15 * (2.0 * std::f64::consts::PI * 300.0 * t).sin()
                + 0.05 * (2.0 * std::f64::consts::PI * 450.0 * t).sin()
        })
        .collect();
    rec.channels.push(Channel::new("audio", SignalType::Audio, Unit::Au, fs_audio, audio));
    rec
}

/// (block id, extra TOML parameters, upstream steps as TOML)
fn cases() -> Vec<(&'static str, &'static str, &'static str)> {
    let matrix_source = "[[step]]\nid = \"spec\"\nblock = \"timefreq.spectrogram\"\ninput = \"input\"\n[step.params]\nwindow_s = 1.0\n";
    let filter_source = "[[step]]\nid = \"flt\"\nblock = \"filter.bandpass\"\ninput = \"input\"\n[step.params]\nlow_hz = 0.5\nhigh_hz = 40.0\n";
    let multi_source = "[[step]]\nid = \"dwt\"\nblock = \"wavelet.decompose\"\ninput = \"input\"\n[step.params]\nlevels = 3\n";
    let curve_source = "[[step]]\nid = \"mdf\"\nblock = \"emg.median_frequency\"\ninput = \"input\"\n";
    let segment_source = "[[step]]\nid = \"seg\"\nblock = \"math.segment\"\ninput = \"input\"\n[step.params]\nwindow_s = 0.08\n";
    let cluster_source = "[[step]]\nid = \"seg\"\nblock = \"math.segment\"\ninput = \"input\"\n[step.params]\nwindow_s = 0.08\n\n[[step]]\nid = \"clu\"\nblock = \"stats.cluster\"\ninput = \"seg\"\n[step.params]\nk = 2\n";
    vec![
        ("measure.levels", "", ""),
        ("measure.transitions", "", "pulses"),
        ("measure.spectral", "", ""),
        ("measure.change_points", "", ""),
        ("measure.change_points", "method = \"cusum\"", ""),
        ("measure.alignment", "other_channel = \"PPG\"", ""),
        ("measure.alignment", "method = \"dtw\"\nother_channel = \"PPG\"\ndtw_radius = 50", ""),
        ("measure.envelope", "", ""),
        ("measure.envelope", "method = \"pentropy\"", ""),
        ("measure.window_metrics", "", ""),
        ("measure.ridge", "", matrix_source),
        ("sysid.ar_model", "", ""),
        ("sysid.identify", "", ""),
        ("filter.design_more", "", ""),
        ("filter.design_more", "method = \"rcosdesign\"", ""),
        ("filter.order_estimate", "", ""),
        ("filter.analyze", "", filter_source),
        ("filter.apply_more", "b = \"0.25, 0.5, 0.25\"", ""),
        ("transform.more", "", ""),
        ("transform.more", "method = \"goertzel\"", ""),
        ("transform.more", "method = \"cceps\"", ""),
        ("transform.more", "method = \"xcov\"\nother_channel = \"PPG\"", ""),
        ("transform.more", "method = \"fft2\"", matrix_source),
        ("timefreq.advanced", "", ""),
        ("timefreq.advanced", "method = \"wvd\"", ""),
        ("timefreq.advanced", "method = \"hht\"", ""),
        ("timefreq.advanced", "method = \"pmusic\"", ""),
        ("timefreq.advanced", "method = \"tfestimate\"\nother_channel = \"PPG\"", ""),
        ("timefreq.advanced", "method = \"spectralentropy\"", ""),
        ("generator.waveforms", "", ""),
        ("generator.waveforms", "kind = \"pink\"", ""),
        ("transform.modulate", "", ""),
        ("preprocess.rate", "", ""),
        ("preprocess.rate", "method = \"interp\"", ""),
        ("wavelet.decompose", "", ""),
        ("wavelet.decompose", "wavelet = \"bior4.4\"\nmode = \"per\"", ""),
        ("wavelet.denoise", "", ""),
        ("wavelet.denoise", "rule = \"rigrsure\"\nthresholding = \"hard\"", ""),
        ("wavelet.modwt", "", ""),
        ("wavelet.modwt", "method = \"modwtmra\"", ""),
        ("wavelet.packets", "", ""),
        ("wavelet.packets", "output = \"best_basis\"", ""),
        ("wavelet.cwt", "", ""),
        ("wavelet.cwt", "output = \"icwt\"", ""),
        ("wavelet.coherence", "other_channel = \"PPG\"", ""),
        ("wavelet.synchrosqueeze", "", ""),
        ("wavelet.function", "", ""),
        ("wavelet.function", "wavelet = \"morse\"", ""),
        ("wavelet.image", "", matrix_source),
        ("wavelet.image", "method = \"wdenoise2\"", matrix_source),
        ("generator.wnoise", "", ""),
        ("stats.describe_more", "", ""),
        ("stats.normality_more", "", ""),
        ("stats.compare_more", "other_channel = \"PPG\"", ""),
        ("stats.compare_more", "test = \"friedman\"", multi_source),
        ("stats.posthoc", "", multi_source),
        ("stats.distribution", "", ""),
        ("stats.distribution", "curve = \"qq\"", ""),
        ("stats.resample", "n_boot = 100", ""),
        ("stats.correlation_more", "other_channel = \"PPG\"", ""),
        ("stats.correlation_more", "method = \"partialcorr\"\nother_channel = \"PPG\"\ncontrol_channels = \"group\"", ""),
        ("stats.regression", "", ""),
        ("stats.regression", "model = \"robust\"\npredictors = \"time, PPG\"", ""),
        ("stats.regression", "model = \"lasso\"\npredictors = \"time, PPG\"", ""),
        ("stats.regression", "model = \"robust\"", curve_source),
        ("stats.regression", "model = \"logistic\"\npredictors = \"time\"", "pulses"),
        ("stats.mixed_model", "group_channel = \"group\"", ""),
        ("stats.cluster", "", segment_source),
        ("stats.cluster", "method = \"linkage\"", segment_source),
        ("stats.cluster", "method = \"gmm\"\nk = 2", multi_source),
        ("stats.cluster", "method = \"mds\"", segment_source),
        ("stats.cluster", "method = \"evalclusters\"", segment_source),
        ("stats.classify", "label_column = 21", cluster_source),
        ("math.smoothing_spline", "", ""),
        ("math.optimize", "", ""),
        ("math.optimize", "method = \"fzero\"\nexpression = \"x^2 - 2\"\nlower = \"0\"\nupper = \"2\"", ""),
        ("math.linprog", "", ""),
        ("math.ode", "", ""),
        ("math.polynomial", "", ""),
        ("math.calculus", "", ""),
        ("math.moving", "", ""),
        ("math.outliers", "", ""),
        ("math.normalize_more", "", ""),
        ("math.matrix", "", matrix_source),
        ("math.matrix", "method = \"eig\"", matrix_source),
        ("math.interp2", "", matrix_source),
        ("math.symbolic", "", ""),
        ("math.symbolic", "method = \"laplace\"\nexpression = \"exp(-2*t)\"\nvariable = \"t\"", ""),
        ("math.symbolic", "method = \"residue\"", ""),
        ("audio.gtcc", "", "audio"),
        ("audio.descriptors", "", "audio"),
        ("audio.pitch_methods", "", "audio"),
        ("audio.loudness_bs1770", "", "audio"),
        ("audio.weighting", "", "audio"),
        ("audio.bands", "", "audio"),
        ("audio.filterbank", "", "audio"),
        ("audio.filterbank", "bank = \"mel\"", "audio"),
        ("audio.time_pitch", "", "audio"),
        ("control.analyze", "", ""),
        ("control.analyze", "method = \"step\"", ""),
        ("control.analyze", "method = \"rlocus\"", ""),
        ("control.analyze", "method = \"c2d\"\nts = 0.01", ""),
        ("control.analyze", "method = \"feedback\"", ""),
        ("image.filter", "", matrix_source),
        ("image.contrast", "method = \"clahe\"", matrix_source),
        ("image.threshold", "morphology = \"open\"", matrix_source),
        ("image.regions", "", matrix_source),
        ("image.geometry", "", matrix_source),
        ("image.edges", "", matrix_source),
        ("image.distance", "", matrix_source),
        ("image.roi", "", matrix_source),
        ("image.histogram", "", matrix_source),
        // last wave: new families and options
        ("wavelet.decompose", "wavelet = \"coif5\"", ""),
        ("wavelet.decompose", "wavelet = \"bior6.8\"\nmode = \"sym\"", ""),
        ("wavelet.decompose", "wavelet = \"dmey\"", ""),
        ("wavelet.decompose", "wavelet = \"fk14\"", ""),
        ("wavelet.denoise", "rule = \"bayes\"", ""),
        ("wavelet.modwt", "wavelet = \"coif4\"", ""),
        ("preprocess.rate", "method = \"cic\"\nfactor = 4", ""),
        ("preprocess.rate", "method = \"multistage\"\nfactor = 10", ""),
        ("filter.apply_more", "method = \"farrow\"\ndelay_samples = 2.5", ""),
        ("generator.waveforms", "kind = \"nco\"", ""),
        ("math.polynomial", "method = \"polyscale\"\nconstant = 0.5", ""),
        ("math.polynomial", "method = \"polystab\"\ncoefficients = \"1, -3, 2\"", ""),
        ("stats.distribution", "curve = \"random\"", ""),
        ("plot.boxplot", "", ""),
        ("plot.boxplot", "window_s = 5", ""),
        ("plot.boxplot", "", multi_source),
        ("plot.pie", "", ""),
        ("plot.pie", "", multi_source),
        ("plot.quiver", "other_channel = \"PPG\"", ""),
        ("plot.quiver", "other_channel = \"PPG\"\nmode = \"compass\"", ""),
        ("plot.signal", "right_axis = true\ny2_label = \"mV\"", ""),
        // full-MATLAB wave: remaining designs, allpass tools, conversions, factor analysis, anovan, mvnrnd, ga, 3-D plots
        ("filter.design_more", "method = \"maxflat_fir\"\norder = 12\ncutoff_hz = 40", ""),
        ("filter.design_more", "method = \"maxflat_iir\"\norder = 4\nnumerator_order = 6\ncutoff_hz = 30", ""),
        ("filter.design_more", "method = \"fircls1\"\norder = 40\ncutoff_hz = 30", ""),
        ("filter.design_more", "method = \"fircls\"\norder = 60", ""),
        ("filter.design_more", "method = \"cfirpm\"\norder = 20", ""),
        ("filter.allpass", "", ""),
        ("filter.allpass", "method = \"coupled\"", filter_source),
        ("filter.allpass", "method = \"equalizer\"\nsections = 1", filter_source),
        ("sysid.convert", "", ""),
        ("sysid.convert", "method = \"ac2poly\"\nvalues = \"1, 0.7, 0.4, 0.1\"", ""),
        ("sysid.convert", "method = \"schurrc\"\nvalues = \"1, 0.7, 0.4, 0.1\"", ""),
        ("stats.factor_analysis", "n_factors = 1", multi_source),
        ("stats.anovan", "factor_channels = \"group\"", ""),
        ("stats.anovan", "factor_channels = \"group, pulses\"\ninteractions = true", ""),
        ("generator.mvnrnd", "", ""),
        ("math.optimize", "method = \"ga\"\nlower = \"-3, -3\"\nupper = \"3, 3\"\nmax_iter = 60", ""),
        ("plot.plot3", "other_channel = \"PPG\"", ""),
        ("plot.plot3", "other_channel = \"PPG\"\nmode = \"trajectory\"\nz_channel = \"group\"", ""),
        ("plot.surface", "", matrix_source),
        ("plot.surface", "kind = \"mesh\"", matrix_source),
        ("plot.surface", "kind = \"contour\"", matrix_source),
        ("plot.surface", "kind = \"contourf\"", matrix_source),
        ("plot.surface", "kind = \"surf\"", multi_source),
        ("script.matlab", "", ""),
        (
            "script.matlab",
            "code = \"[b, a] = butter(4, 40 / (fs / 2)); y = filtfilt(b, a, x); out.rms = rms(y); figure; plot(t, y); title('filtered');\"",
            "",
        ),
        ("script.matlab", "code = \"y = mean(x); out.sd = std(x);\"", ""),
        ("script.matlab", "code = \"y = [x, x .^ 2]; names = {'x', 'x squared'};\"", ""),
        (
            "script.matlab",
            "code = \"y = rr; out.n = numel(rr);\"",
            "[[step]]\nid = \"pk\"\nblock = \"ecg.rpeaks\"\ninput = \"input\"\n\n[[step]]\nid = \"rr\"\nblock = \"hrv.clean\"\ninput = \"pk\"\n",
        ),
    ]
}

#[test]
fn script_block_outputs_signal_scalars_and_figures() {
    let rec = recording();
    let toml = "[pipeline]\nname = \"script\"\n\n[[step]]\nid = \"s\"\nblock = \"script.matlab\"\ninput = \"input\"\n[step.params]\ncode = \"[b, a] = butter(2, 30 / (fs / 2)); y = filtfilt(b, a, x); out.peak = max(y); out.n = numel(y); subplot(2, 1, 1); plot(t, x); subplot(2, 1, 2); plot(t, y, 'r'); fprintf('done %d\\\\n', numel(y));\"\n";
    let pipeline = Pipeline::from_toml(toml).unwrap();
    let r = run(&pipeline, &rec, None, &RunOptions::default()).unwrap();
    let step = r.record.steps.iter().find(|s| s.step_id == "s").unwrap();
    assert!(matches!(step.status, StepStatus::Ok), "{:?}", step.status);
    let out = r.outputs.get("s").unwrap();
    let sig = out.value.as_signal().expect("a signal output");
    assert_eq!(sig.len(), rec.channels[0].len());
    assert!(sig.name.contains("script"));
    assert!(out.scalars.contains_key("peak"));
    assert_eq!(out.scalars["n"].value, rec.channels[0].len() as f64);
    assert_eq!(out.text.as_deref(), Some(format!("done {}", rec.channels[0].len()).as_str()));
    let figures = fiduwave_pipeline::Figure::assemble(&out.plots);
    assert_eq!(figures.len(), 1);
    assert_eq!(figures[0].axes.len(), 2);
    assert_eq!(figures[0].axes[1].series[0].style.color, Some([255, 0, 0]));
}

#[test]
fn every_matlab_block_runs_with_defaults() {
    let rec = recording();
    let mut failures = Vec::new();
    let mut count = 0;
    for (block, params, upstream) in cases() {
        let (channel, upstream_toml, input) = match upstream {
            "pulses" => (Some("pulses"), String::new(), "input".to_string()),
            "audio" => (Some("audio"), String::new(), "input".to_string()),
            "" => (None, String::new(), "input".to_string()),
            toml => {
                let last_id = toml.rsplit("id = \"").nth(0).unwrap().split('"').next().unwrap().to_string();
                (None, toml.to_string(), last_id)
            }
        };
        let toml = format!(
            "[pipeline]\nname = \"smoke\"\n\n{upstream_toml}\n[[step]]\nid = \"t\"\nblock = \"{block}\"\ninput = \"{input}\"\n[step.params]\n{params}\n"
        );
        let pipeline = match Pipeline::from_toml(&toml) {
            Ok(p) => p,
            Err(e) => {
                failures.push(format!("{block} [{params}]: pipeline error {e}"));
                continue;
            }
        };
        count += 1;
        match run(&pipeline, &rec, channel, &RunOptions::default()) {
            Ok(r) => {
                let step = r.record.steps.iter().find(|s| s.step_id == "t").unwrap();
                if !matches!(step.status, StepStatus::Ok) {
                    failures.push(format!("{block} [{}]: {:?}", params.replace('\n', "; "), step.status));
                }
            }
            Err(e) => failures.push(format!("{block} [{params}]: run error {e}")),
        }
    }
    assert!(count > 100);
    assert!(failures.is_empty(), "{} of {count} cases failed:\n{}", failures.len(), failures.join("\n"));
}

#[test]
fn matlab_templates_run_end_to_end() {
    let rec = recording();
    for (id, channel) in [
        ("signal_measurements", None),
        ("wavelet_toolbox", None),
        ("statistics_lab", None),
        ("control_systems", None),
        ("audio_toolbox", Some("audio")),
        ("filter_toolbox", None),
        ("figure_gallery", None),
        ("figure_3d", None),
    ] {
        let mut p = fiduwave_pipeline::templates::load(id).unwrap_or_else(|| panic!("template {id}"));
        if id == "figure_3d" {
            // the shipped template names the second MIT-BIH lead; the synthetic recording has a PPG channel instead
            p.step_mut("p_traj").unwrap().params.insert("z_channel".into(), fiduwave_signal_model::ParamValue::Str("PPG".into()));
        }
        let r = run(&p, &rec, channel, &RunOptions::default()).unwrap_or_else(|e| panic!("{id}: {e}"));
        for s in &r.record.steps {
            assert!(matches!(s.status, StepStatus::Ok), "{id} / {}: {:?}", s.step_id, s.status);
        }
        if id == "figure_3d" {
            let mut all = Vec::new();
            for step in &p.steps {
                if let Some(out) = r.outputs.get(&step.id) {
                    all.extend(out.plots.iter().cloned());
                }
            }
            let figures = fiduwave_pipeline::Figure::assemble(&all);
            let fig = figures.iter().find(|f| f.name == "3-D").expect("the 3-D figure");
            assert_eq!(fig.axes.len(), 4, "four axes");
            assert_eq!(fig.axes.iter().filter(|a| a.view3d.is_some()).count(), 3, "surf and the two plot3 axes are 3-D");
            assert!(fig.axes.iter().any(|a| a.surface.is_some()), "the surf axes carry a surface");
            assert!(fig.axes.iter().any(|a| a.image.is_some() && a.series.len() >= 3), "contourf carries the image and contour lines");
        }
    }
}

/// The ridge finds a rising tone, whether the map holds decibels or plain power.
#[test]
fn the_ridge_follows_a_rising_tone() {
    for db in [true, false] {
        let text = format!(
            r#"
[pipeline]
name = "ridge"

[[step]]
id = "sweep"
block = "gen.waveform"
input = "input"
[step.params]
waveform = "chirp"
frequency_hz = 2.0
end_frequency_hz = 40.0
fs = 250.0
duration_s = 20.0

[[step]]
id = "map"
block = "timefreq.spectrogram"
input = "sweep"
[step.params]
db = {db}

[[step]]
id = "ridge"
block = "measure.ridge"
input = "map"
"#
        );
        let result = run(&Pipeline::from_toml(&text).unwrap(), &recording(), None, &RunOptions::default()).unwrap();
        let mean = result.outputs["ridge"].scalars["mean_ridge_hz"].value;
        assert!((mean - 21.0).abs() < 1.5, "db = {db}: {mean} Hz");
    }
}
