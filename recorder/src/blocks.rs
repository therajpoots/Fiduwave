//! One short clip for every processing block, written as tutorials of their own.
//!
//! The clips use the same recordings as the tutorials, connect each block to a step that gives what
//! it needs, and take their words from the hover help. `check --from FOLDER` then proves that every
//! block runs on realistic data.

use fiduwave_help::HelpRegistry;
use fiduwave_pipeline::{BlockDef, Category, DataKind, ParamKind, registry, templates};
use std::fmt::Write;
use std::path::Path;

/// Blocks that belong to one signal of the body are shown inside the ready pipeline for it: the kind of
/// test recording, and the step.
fn in_ready_pipeline(id: &str) -> Option<(&'static str, String)> {
    const OF_ONE_SIGNAL: &[&str] = &["spikes", "ieeg", "eye", "motion", "bp", "icg", "sleep", "rhythm", "glucose", "stomach", "bci"];
    const MORE: &[&str] = &[
        "resp.volumes",
        "resp.spirometry",
        "resp.capnogram",
        "resp.desaturation",
        "eeg.topography",
        "eeg.rhythms",
        "eeg.components",
        "eeg.suppression",
        "emg.cycles",
        "emg.conduction",
        "emg.evoked",
    ];
    if !OF_ONE_SIGNAL.contains(&id.split('.').next().unwrap_or("")) && !MORE.contains(&id) {
        return None;
    }
    fiduwave_biosignal::demo::KINDS.iter().filter(|(kind, ..)| *kind != "wearable").find_map(|(kind, ..)| {
        let p = templates::load(templates::for_kind(kind))?;
        let step = p.steps.iter().find(|s| s.block == id)?.id.clone();
        Some((*kind, step))
    })
}

/// Recording and first channel for a kind of block.
fn recording(b: &BlockDef) -> (&'static str, Option<&'static str>) {
    match b.id {
        "fmri.motion" | "fmri.scrub" => return ("sample-data/synthetic/fmri.csv", None),
        "fmri.glm" => return ("sample-data/synthetic/fmri.csv", Some("Left motor")),
        "transform.cross_correlation" | "wavelet.coherence" => return ("sample-data/synthetic/wearable.csv", Some("ECG")),
        "ecg.hr_recovery" | "hrv.rsa" => return ("sample-data/synthetic/wearable.csv", None),
        "ppg.derived_respiration" => return ("sample-data/synthetic/ppg.csv", None),
        "coupling.connectivity"
        | "coupling.phase_sync"
        | "coupling.pac"
        | "stats.correlation"
        | "stats.correlation_more"
        | "decomp.pca"
        | "decomp.ica"
        | "decomp.ica_clean"
        | "decomp.nmf"
        | "timefreq.band_power_over_time"
        | "spectrum.band_powers"
        | "spectrum.aperiodic"
        | "source.all_channels"
        | "multi.select"
        | "multi.combine"
        | "stats.factor_analysis" => return ("sample-data/synthetic/eeg.csv", Some("O1")),
        "math.fill_gaps" | "quality.missing_map" => return ("sample-data/synthetic/ecg-gap.csv", None),
        "stats.cluster" | "stats.classify" => return ("sample-data/synthetic/eeg.csv", Some("O1")),
        "hrv.long_term" => return ("sample-data/mitdb/100.hea", None),
        "quality.index" | "quality.artifacts" | "ecg.quality" => return ("sample-data/mitdb/105.hea", None),
        "ecg.arrhythmia_screen" | "ecg.classify_beats" => return ("sample-data/mitdb/201.hea", None),
        _ => {}
    }
    match b.category {
        Category::Ecg | Category::Hrv => ("sample-data/synthetic/ecg.csv", None),
        Category::Ppg | Category::Coupling => ("sample-data/synthetic/wearable.csv", Some(if b.category == Category::Ppg { "PPG" } else { "ECG" })),
        Category::Emg => ("sample-data/synthetic/emg.csv", None),
        Category::Eeg => ("sample-data/synthetic/eeg.csv", Some("O1")),
        Category::Eda => ("sample-data/synthetic/eda.csv", None),
        Category::Respiration => ("sample-data/synthetic/respiration.csv", None),
        Category::Audio => ("sample-data/synthetic/speech.wav", None),
        Category::LungSound => ("sample-data/synthetic/lungs.csv", None),
        Category::HeartSound => ("sample-data/synthetic/heart.csv", None),
        Category::Fnirs => ("sample-data/synthetic/fnirs.csv", None),
        Category::Fmri if b.id.starts_with("mri.") => ("sample-data/synthetic/head-phantom.nii", None),
        Category::Fmri => ("sample-data/synthetic/fmri.csv", None),
        Category::Image => ("sample-data/synthetic/head-phantom.nii", None),
        // tools for any signal are shown on many: hum is in the noisy ECG, rhythms are in the EEG
        _ if b.params.iter().any(|p| p.id == "mains_hz") => ("sample-data/synthetic/ecg-noisy.csv", None),
        Category::Filter | Category::Spectrum | Category::TimeFrequency => ("sample-data/synthetic/eeg.csv", Some("O1")),
        Category::Wavelet => ("sample-data/synthetic/emg.csv", None),
        Category::Transform | Category::Measure => ("sample-data/synthetic/ppg.csv", None),
        _ => ("sample-data/synthetic/ecg-noisy.csv", None),
    }
}

/// Steps before the block (as `add` commands) and settings of the block itself.
fn chain(b: &BlockDef) -> (Vec<String>, String) {
    let s = |v: &[&str]| v.iter().map(|x| x.to_string()).collect::<Vec<_>>();
    // blocks that need a chain or settings of their own to show something
    let special: Option<(Vec<String>, &str)> = match b.id {
        "gen.waveform" => Some((vec![], "waveform=chirp frequency_hz=1 end_frequency_hz=12 fs=250 duration_s=10")),
        "gen.expression" => Some((vec![], "expression=sin(2*pi*3*t)*exp(-0.3*t) fs=250 duration_s=10")),
        "generator.waveforms" => Some((vec![], "kind=gauspuls fs=500 duration_s=2 centre_hz=8")),
        "source.channel" => Some((vec![], "other_channel=ECG")),
        "source.all_channels" => Some((vec![], "signal_type=eeg")),
        "filter.adaptive" => Some((s(&["filter.bandpass as band low_hz=0.5 high_hz=8"]), "other_channel=Acc step_size=0.005")),
        "filter.lowpass" => Some((vec![], "cutoff_hz=20")),
        "filter.highpass" => Some((vec![], "cutoff_hz=1")),
        "filter.comb" | "filter.notch" | "filter.adaptive_mains" | "filter.spectral_interpolation" => Some((vec![], "mains_hz=50")),
        "filter.line_enhancer" => Some((
            s(&["gen.waveform as tone waveform=sine frequency_hz=5 fs=250 duration_s=10", "quality.noise_stress as noisy after tone snr_db=0"]),
            "",
        )),
        "filter.kalman" | "smooth" | "preprocess.ewma" | "preprocess.lowess" | "math.smoothing_spline" => Some((
            s(&["gen.expression as truth expression=sin(2*pi*0.3*t) fs=50 duration_s=12", "quality.noise_stress as noisy after truth snr_db=8"]),
            match b.id {
                "smooth" => "window_s=0.4",
                "preprocess.lowess" => "fraction=0.1",
                _ => "",
            },
        )),
        "filter.apply_more" => {
            Some((vec![], "b=0.05,~0.05,~0.05,~0.05,~0.05,~0.05,~0.05,~0.05,~0.05,~0.05,~0.05,~0.05,~0.05,~0.05,~0.05,~0.05,~0.05,~0.05,~0.05,~0.05"))
        }
        "preprocess.detrend" => Some((s(&["gen.expression as drifting expression=sin(2*pi*1*t)+0.4*t fs=100 duration_s=10"]), "")),
        "preprocess.outliers" | "math.outliers" => {
            Some((s(&["gen.expression as spiky expression=sin(2*pi*0.5*t)+6*(mod(t,2.3)<0.02) fs=100 duration_s=12"]), ""))
        }
        "preprocess.units" => Some((vec![], "to_unit=uV")),
        "preprocess.rereference"
        | "eeg.microstates"
        | "eeg.bad_channels"
        | "coupling.connectivity"
        | "decomp.pca"
        | "decomp.ica"
        | "decomp.ica_clean"
        | "multi.select"
        | "multi.combine"
        | "stats.factor_analysis" => {
            Some((s(&["source.all_channels as channels signal_type=eeg"]), if b.id == "stats.factor_analysis" { "n_factors=2" } else { "" }))
        }
        "decomp.nmf" => Some((s(&["timefreq.band_power_over_time as powers"]), "")),
        "preprocess.rectify" => Some((vec![], "")),
        "math.curve_fit" => Some((
            s(&["gen.expression as decay expression=2+3*exp(-t/4) fs=20 duration_s=20", "quality.noise_stress as measured after decay snr_db=22"]),
            "model=custom expression=p0~+~p1*exp(-t/p2) n_params=3 initial=1,~1,~1",
        )),
        "math.taylor" => Some((vec![], "expression=sin(x) order=5 range_start=-6 range_end=6")),
        "math.interpolate" => Some((s(&["gen.expression as coarse expression=sin(2*pi*1*t) fs=8 duration_s=5"]), "target_fs=100")),
        "math.segment" => Some((vec![], "mode=event_locked before_s=0.2 after_s=0.5 event_label=beat")),
        "math.ode" => Some((vec![], "equations=y2;~(1-y1^2)*y2-y1 initial=0.1,~0 t_end=40 fs=50")),
        "math.optimize" => Some((vec![], "expression=100*(x2-x1^2)^2~+~(1-x1)^2 start=-1.2,~1")),
        "math.expression" => Some((vec![], "expression=x^2")),
        "math.moving" => Some((vec![], "statistic=std window_s=0.3")),
        "transform.autocorrelation" => Some((vec![], "max_lag_s=4")),
        "transform.convolve" => Some((vec![], "kernel=1,~1,~1,~1,~1,~1,~1,~1,~1,~1")),
        "transform.modulate" => Some((s(&["gen.expression as message expression=sin(2*pi*0.5*t) fs=1000 duration_s=6"]), "carrier_hz=20")),
        "transform.cepstrum" => Some((s(&["math.crop as vowel start_s=0.4 end_s=1.2"]), "")),
        "transform.cross_correlation" | "wavelet.coherence" => Some((vec![], "other_channel=PPG")),
        "zdomain.transfer_function" => Some((vec![], "numerator_b=1,~-1.618,~1 denominator_a=1,~-1.5371,~0.9025")),
        "zdomain.impulse_step" | "zdomain.response_table" | "filter.analyze" => {
            Some((s(&["zdomain.filter_design as design method=elliptic high_hz=35 order=5"]), ""))
        }
        "spectrum.lomb_scargle" => {
            Some((s(&["filter.bandpass as clean", "ecg.rpeaks as beats after clean", "hrv.clean as intervals after beats"]), ""))
        }
        "spectrum.peak" | "spectrum.shape" => Some((
            s(&[
                "gen.expression as mixture expression=sin(2*pi*10*t)+0.3*sin(2*pi*25*t) fs=250 duration_s=20",
                "quality.noise_stress as noisy after mixture snr_db=10",
                "spectrum.welch_full as spectrum after noisy",
            ]),
            "",
        )),
        "timefreq.spectrogram" | "timefreq.cwt" | "wavelet.cwt" | "wavelet.synchrosqueeze" | "timefreq.advanced" => Some((
            s(&["gen.waveform as sweep waveform=chirp frequency_hz=2 end_frequency_hz=40 fs=250 duration_s=20"]),
            match b.id {
                "timefreq.spectrogram" => "max_hz=60",
                "timefreq.advanced" => "f_high_hz=60",
                _ => "f_min_hz=1 f_max_hz=60",
            },
        )),
        "timefreq.mel_spectrogram" => Some((vec![], "")),
        "decomp.emd" | "decomp.eemd" | "decomp.vmd" => Some((
            s(&["gen.expression as mixture expression=sin(2*pi*1*t)+0.6*sin(2*pi*7*t)+0.15*t fs=200 duration_s=10"]),
            match b.id {
                "decomp.vmd" => "n_modes=3",
                _ => "max_imfs=3",
            },
        )),
        "stats.compare" | "stats.compare_more" | "stats.bland_altman" => Some((
            s(&[
                "timefreq.band_power_over_time as power bands=alpha:8-13 window_s=2 step_s=2",
                "multi.select as alpha after power index=1",
                "math.crop as closed after alpha start_s=0 end_s=60",
                "math.crop as open after alpha start_s=60 end_s=120",
            ]),
            "after=closed second_input=open",
        )),
        "stats.anova"
        | "stats.trend"
        | "stats.regression"
        | "stats.resample"
        | "stats.normality"
        | "stats.normality_more"
        | "stats.describe_more"
        | "stats.distribution" => Some((
            s(&[
                "filter.bandpass as clean",
                "ecg.rpeaks as beats after clean",
                "ecg.heart_rate as rate after beats smooth_s=5",
                "preprocess.rate as slow after rate method=decimate factor=125",
            ]),
            if b.id == "stats.distribution" { "curve=pdf" } else { "" },
        )),
        "stats.anovan" | "stats.mixed_model" | "stats.posthoc" => Some((
            s(&["script.matlab as table code=n~=~numel(x);~g~=~mod(floor((0:n-1)'/50),3);~y~=~[x~+~0.2*g,~g];~names~=~{'value','group'};"]),
            match b.id {
                "stats.anovan" => "factor_channels=group",
                "stats.mixed_model" => "group_channel=group",
                _ => "other_channel=group",
            },
        )),
        "stats.cluster" | "stats.classify" => Some((
            s(&[
                "script.matlab as table code=w~=~2*fs;~n~=~floor(numel(x)/w);~F~=~zeros(n,3);~for~k~=~1:n,~s~=~x((k-1)*w+1:k*w);~F(k,1)~=~log10(bandpower(s,fs,[8~13]));~F(k,2)~=~log10(bandpower(s,fs,[13~30]));~F(k,3)~=~(k*2~>~60);~end;~y~=~F;~names~=~{'alpha','beta','eyes'};",
            ]),
            if b.id == "stats.cluster" { "k=2" } else { "label_column=3" },
        )),
        "stats.correct_pvalues" => Some((vec![], "")),
        "stats.correlation" | "stats.correlation_more" => Some((vec![], "other_channel=O2")),
        "coupling.phase_sync" | "coupling.pac" => Some((vec![], "other_channel=O2")),
        "ecg.hr_recovery" => Some((s(&["filter.bandpass as clean", "ecg.rpeaks as beats after clean"]), "end_exercise_s=60")),
        "hrv.rsa" => Some((
            s(&["filter.bandpass as clean", "ecg.rpeaks as beats after clean", "hrv.clean as intervals after beats"]),
            "other_channel=Respiration",
        )),
        "ppg.spo2" => Some((vec![], "other_channel=PPG")),
        "ppg.pat" => Some((
            s(&["source.channel as heart other_channel=ECG", "ecg.rpeaks as beats after heart", "ppg.pulses as pulses after input"]),
            "after=pulses second_input=beats",
        )),
        "emg.onsets" | "emg.normalise_mvc" => Some((
            s(&["filter.bandpass as band low_hz=20 high_hz=450", "emg.envelope as envelope after band"]),
            if b.id == "emg.normalise_mvc" { "mvc_value=0.6" } else { "" },
        )),
        "emg.envelope" | "emg.rms" | "emg.features" | "emg.fatigue" | "emg.median_frequency" => {
            Some((s(&["filter.bandpass as band low_hz=20 high_hz=450"]), ""))
        }
        "emg.cocontraction" => Some((s(&["emg.envelope as envelope"]), "other_channel=Triceps")),
        "emg.synergies" => Some((s(&["source.all_channels as muscles signal_type=emg"]), "")),
        "emg.remove_ecg" => Some((vec![], "")),
        "eeg.erp" => Some((vec![], "event_label=blink before_s=0.5 after_s=1")),
        "eeg.asymmetry" => Some((s(&["source.channel as left other_channel=C3"]), "other_channel=C4")),
        "eda.event_related" => Some((vec![], "event_label=stimulus")),
        "lung.adventitious" | "lung.breath_cycles" => Some((s(&["filter.bandpass as band low_hz=80 high_hz=1500"]), "")),
        "pcg.envelope" | "pcg.s1s2" => Some((s(&["filter.bandpass as band low_hz=25 high_hz=400"]), "")),
        "fnirs.mbll" | "fnirs.motion_correct" => Some((s(&["fnirs.optical_density as density"]), "")),
        "fnirs.sci" => Some((s(&["fnirs.optical_density as density"]), "")),
        "fnirs.short_channel" => Some((s(&["fnirs.optical_density as density"]), "other_channel=S1-D2~760nm")),
        "fnirs.block_average" | "fnirs.glm" => Some((
            s(&["fnirs.optical_density as density", "fnirs.mbll as blood after density", "multi.select as hbo after blood index=1"]),
            if b.id == "fnirs.glm" { "conditions=task" } else { "before_s=5 after_s=25" },
        )),
        "fmri.seed_connectivity" => Some((s(&["source.all_channels as regions signal_type=bold"]), "")),
        "fmri.glm" => Some((s(&["fmri.preprocess as clean high_hz=0.15"]), "conditions=task duration_s=20")),
        "fmri.scrub" => Some((s(&["fmri.motion as motion"]), "after=input second_input=motion")),
        "mri.slice" => Some((vec![], "slice_z=10")),
        "mri.kspace" => Some((vec![], "keep_fraction=0.3")),
        "mri.relaxometry" => Some((vec![], "times_ms=5,~10,~20,~30,~45,~60 signal_values=905,~819,~670,~549,~407,~301")),
        "image.register" => Some((
            s(&["mri.slice as slice slice_z=10", "image.geometry as moved after slice method=translate shift_rows=5 shift_cols=-3"]),
            "after=slice second_input=moved",
        )),
        "image.regions" | "image.distance" => {
            Some((s(&["mri.slice as slice slice_z=10", "image.threshold as mask after slice"]), "already_binary=true"))
        }
        "image.geometry" => Some((s(&["mri.slice as slice slice_z=10"]), "method=rotate angle_deg=30")),
        "image.roi" => Some((s(&["mri.slice as slice slice_z=10"]), "centre_row=32 centre_col=32 half_height=12 half_width=9")),
        "math.interp2" | "wavelet.image" | "math.matrix" => {
            Some((s(&["mri.slice as slice slice_z=10"]), if b.id == "wavelet.image" { "method=wdenoise2" } else { "" }))
        }
        "measure.transitions" | "measure.levels" => Some((
            s(&[
                "gen.waveform as square waveform=square frequency_hz=2 duty=0.3 fs=1000 duration_s=4",
                "filter.lowpass as soft after square cutoff_hz=40 order=2",
            ]),
            "",
        )),
        "measure.spectral" => Some((
            s(&[
                "gen.expression as tone expression=sin(2*pi*50*t)+0.05*sin(2*pi*100*t)+0.02*sin(2*pi*150*t) fs=2000 duration_s=2",
                "quality.noise_stress as noisy after tone snr_db=50",
            ]),
            "",
        )),
        "measure.change_points" => Some((
            s(&["gen.expression as levels expression=(t>4)*2-(t>9)*3 fs=100 duration_s=14", "quality.noise_stress as noisy after levels snr_db=12"]),
            "max_changes=2",
        )),
        "measure.alignment" => Some((
            s(&[
                "gen.expression as first expression=exp(-20*(t-2)^2) fs=100 duration_s=6",
                "gen.expression as second after input expression=exp(-20*(t-3.2)^2) fs=100 duration_s=6",
            ]),
            "after=first second_input=second",
        )),
        "measure.ridge" => Some((
            s(&[
                "gen.waveform as sweep waveform=chirp frequency_hz=2 end_frequency_hz=40 fs=250 duration_s=20",
                "timefreq.spectrogram as map after sweep max_hz=60",
            ]),
            "",
        )),
        "sysid.identify" => Some((s(&["gen.expression as ringing expression=exp(-2*t)*sin(2*pi*3*t) fs=50 duration_s=4"]), "")),
        "control.analyze" => Some((vec![], "method=step t_end=12")),
        "plot.signal" => Some((s(&["filter.bandpass as clean"]), "xlim=10,~16 title=ECG x_label=time~(s)")),
        "plot.spectrum" => Some((s(&["spectrum.welch_full as spectrum"]), "scale=semilogx title=Spectrum")),
        "plot.xy" => Some((s(&["source.channel as pulse other_channel=PPG"]), "after=pulse other_channel=ECG")),
        "plot.histogram" => Some((
            s(&["filter.bandpass as clean", "ecg.rpeaks as beats after clean", "hrv.clean as intervals after beats"]),
            "title=Intervals~between~heartbeats",
        )),
        "plot.errorbar" => Some((
            s(&["filter.bandpass as clean", "ecg.rpeaks as beats after clean", "ecg.heart_rate as rate after beats"]),
            "window_s=10 title=Heart~rate",
        )),
        "plot.image" => Some((
            s(&[
                "gen.waveform as sweep waveform=chirp frequency_hz=2 end_frequency_hz=40 fs=250 duration_s=20",
                "timefreq.spectrogram as map after sweep max_hz=60",
            ]),
            "colormap=turbo",
        )),
        "plot.surface" => Some((
            s(&[
                "gen.waveform as sweep waveform=chirp frequency_hz=2 end_frequency_hz=40 fs=250 duration_s=20",
                "timefreq.spectrogram as map after sweep max_hz=60",
            ]),
            "kind=surf colormap=turbo",
        )),
        "plot.boxplot" | "plot.pie" => {
            Some((s(&["filter.bandpass as clean", "wavelet.decompose as bands after clean levels=4"]), "title=Wavelet~bands"))
        }
        "plot.polar" => Some((s(&["transform.hilbert as phase output=phase"]), "values_are_angles=true")),
        "plot.quiver" | "plot.plot3" => Some((
            s(&[
                "filter.bandpass as clean",
                "math.crop as part after clean start_s=10 end_s=14",
                "transform.hilbert as turned after part output=analytic_imag",
            ]),
            if b.id == "plot.quiver" { "after=part second_input=turned mode=compass" } else { "after=part second_input=turned" },
        )),
        "plot.reference" => Some((s(&["plot.signal as line xlim=10,~16"]), "ylines=0.8~@~limit texts=12:1.1:beats")),
        "plot.figure" => Some((vec![], "")),
        "script.matlab" => Some((vec![], "code=[b,~a]~=~butter(2,~[0.5~40]~/~(fs~/~2));~y~=~filtfilt(b,~a,~x);~out.largest~=~max(y);")),
        _ => None,
    };
    if let Some((steps, own)) = special {
        return (steps, own.to_string());
    }
    let own = if b.params.iter().any(|p| p.id == "other_channel" && matches!(p.kind, ParamKind::ChannelRef)) && b.category == Category::Coupling {
        "other_channel=PPG".to_string()
    } else {
        String::new()
    };
    let before = match b.input {
        DataKind::Peaks if b.category == Category::Ppg => s(&["ppg.pulses as pulses"]),
        DataKind::Peaks if b.category == Category::Respiration => s(&["resp.breaths as breaths"]),
        DataKind::Peaks if recording(b).0.ends_with("ppg.csv") => s(&["ppg.pulses as pulses"]),
        DataKind::Peaks => s(&["filter.bandpass as clean", "ecg.rpeaks as beats after clean"]),
        DataKind::RrIntervals => s(&["filter.bandpass as clean", "ecg.rpeaks as beats after clean", "hrv.clean as intervals after beats"]),
        DataKind::Multi => s(&["wavelet.decompose as bands levels=4"]),
        DataKind::Matrix if b.category == Category::Image || b.category == Category::Fmri => s(&["mri.slice as slice slice_z=10"]),
        DataKind::Matrix => s(&["timefreq.spectrogram as map"]),
        DataKind::Filter => s(&["filter.bandpass as band"]),
        DataKind::Spectrum => s(&["spectrum.welch_full as spectrum"]),
        _ => vec![],
    };
    (before, own)
}

/// A sentence that ends with a full stop and starts with a capital letter.
fn sentence(text: &str) -> String {
    let t = text.trim();
    let mut chars = t.chars();
    let first = chars.next().map(|c| c.to_uppercase().collect::<String>()).unwrap_or_default();
    let mut out = format!("{first}{}", chars.as_str());
    if !out.ends_with(['.', '!', '?']) {
        out.push('.');
    }
    out
}

/// The text of the clip for one block.
pub fn clip(b: &BlockDef, order: usize) -> String {
    let help = HelpRegistry::builtin();
    let e = help.get(b.id);
    let (what, purpose) = e.map(|e| (sentence(&e.what), e.purpose.clone())).unwrap_or_default();
    let (file, channel) = match b.id {
        "filter.adaptive" => ("sample-data/synthetic/wearable.csv", Some("PPG")),
        "transform.cepstrum" => ("sample-data/synthetic/speech.wav", None),
        "timefreq.mel_spectrogram" => ("sample-data/synthetic/speech.wav", None),
        "preprocess.rereference" => ("sample-data/synthetic/eeg.csv", Some("O1")),
        "stats.compare" | "stats.compare_more" | "stats.bland_altman" => ("sample-data/synthetic/eeg.csv", Some("O1")),
        "source.channel" | "plot.xy" => ("sample-data/synthetic/wearable.csv", None),
        "math.interp2" | "wavelet.image" | "math.matrix" => ("sample-data/synthetic/head-phantom.nii", None),
        "emg.remove_ecg" => ("sample-data/synthetic/emg.csv", None),
        _ => recording(b),
    };
    let (steps, own) = chain(b);
    // the step in front is the last one, unless the settings name another
    let mut after = steps.last().and_then(|s| s.split(" as ").nth(1)).and_then(|s| s.split_whitespace().next()).unwrap_or("input").to_string();
    let mut settings = Vec::new();
    for w in own.split_whitespace() {
        match w.strip_prefix("after=") {
            Some(a) => after = a.to_string(),
            None => settings.push(w),
        }
    }
    // the step carries the name it would have in a pipeline, unless one before it has that name
    let taken = |name: &str| name == "input" || steps.iter().any(|s| s.split_whitespace().nth(2) == Some(name));
    let base = b.id.rsplit('.').next().unwrap_or(b.id);
    let name = std::iter::once(base.to_string()).chain((2..).map(|n| format!("{base}{n}"))).find(|n| !taken(n)).unwrap();
    let mut t = String::new();
    let _ =
        writeln!(t, "title: {}\ngroup: {}\norder: {order}\nlevel: Block\ncamera: cut\nsummary: {what}\nblocks: {}", b.name, b.category.label(), b.id);
    let ready = in_ready_pipeline(b.id).map(|(kind, step)| (format!("synth {kind}"), step)).or_else(|| {
        (b.id == "emg.turns").then(|| ("open sample-data/real/emg-healthy.hea\nsetup: template emg_needle".to_string(), "turns".to_string()))
    });
    if let Some((source, step)) = ready {
        let _ = writeln!(t, "setup: {source}\nsetup: tab analyse\nsetup: run\nsetup: fit\n---");
        return finish(t, &what, &purpose, &step);
    }
    let _ = writeln!(t, "setup: open {file}");
    if let Some(c) = channel {
        let _ = writeln!(t, "setup: channel {c}");
    }
    let _ = writeln!(t, "setup: tab analyse\nsetup: clear");
    let mut first = true;
    for s in &steps {
        // "BLOCK as NAME [after ID] settings": the first one starts at the input
        let mut words: Vec<&str> = s.split_whitespace().collect();
        if first && !words.contains(&"after") {
            words.insert(3, "input");
            words.insert(3, "after");
        }
        first = false;
        let _ = writeln!(t, "setup: add {}", words.join(" "));
    }
    let _ = writeln!(t, "setup: add {} as {name} after {after} {}", b.id, settings.join(" "));
    let _ = writeln!(t, "setup: run\nsetup: fit\n---");
    finish(t, &what, &purpose, &name)
}

/// The steps of a clip: the result, what it is for, and the settings.
fn finish(mut t: String, what: &str, purpose: &str, name: &str) -> String {
    let _ = writeln!(t, "say {what}\nclick node:{name}\nwait 0.5\nzoom pane:result\nwait 1.6");
    if !purpose.is_empty() {
        let _ = writeln!(t, "say For: {}", sentence(purpose));
    }
    let _ = writeln!(t, "zoom pane:inspector\nwait 1.6\nzoom out\nwait 0.6");
    t
}

/// The name of the clip of a block: `block-filter-bandpass`.
pub fn clip_id(block: &str) -> String {
    format!("block-{}", block.replace(['.', '_'], "-"))
}

/// Write the clips of all blocks into a folder; returns how many.
pub fn write_all(folder: &Path) -> std::io::Result<usize> {
    std::fs::create_dir_all(folder)?;
    let mut n = 0;
    for (i, b) in registry().iter().enumerate() {
        let path = folder.join(format!("{}.tour", clip_id(b.id)));
        let text = clip(b, i);
        // an unchanged clip keeps its date, so that it is not recorded again
        if std::fs::read_to_string(&path).ok().as_deref() != Some(&text) {
            std::fs::write(path, text)?;
        }
        n += 1;
    }
    Ok(n)
}
