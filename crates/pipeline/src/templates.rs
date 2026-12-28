//! Shipped pipeline templates (B8), compiled into the binary from `pipelines/*.toml`.

use crate::file::Pipeline;

pub struct Template {
    pub id: &'static str,
    pub name: &'static str,
    /// One of the keys of [`SIGNALS`].
    pub signal: &'static str,
    pub toml: &'static str,
}

/// The groups of the menu in their order, with their headings.
pub const SIGNALS: &[(&str, &str)] = &[
    ("eeg", "EEG"),
    ("neural", "Nerve cells"),
    ("fnirs", "fNIRS"),
    ("bold", "fMRI"),
    ("eyes", "Eyes"),
    ("emg", "EMG"),
    ("movement", "Movement and gait"),
    ("ecg", "ECG and heart rate variability"),
    ("ppg", "PPG"),
    ("pressure", "Blood pressure and flow"),
    ("audio", "Heart, lungs and voice"),
    ("respiration", "Breathing"),
    ("sleep", "Sleep and daily rhythm"),
    ("eda", "Skin conductance"),
    ("metabolism", "Glucose and stomach"),
    ("many", "Several sensors at once"),
    ("any", "Any signal"),
];

/// The template that suits a test recording, by its kind.
pub fn for_kind(kind: &str) -> &'static str {
    match kind {
        "eeg" => "eeg_bands",
        "oddball" => "eeg_p300",
        "motor_imagery" => "eeg_motor_imagery",
        "flicker" => "eeg_flicker",
        "anaesthesia" => "eeg_suppression",
        "fnirs" => "fnirs_hb",
        "fmri" => "fmri_roi",
        "spikes" => "nerve_cells",
        "ripples" => "brain_ripples",
        "eyes" => "eye_movements",
        "pupil" => "pupil_light",
        "emg" => "emg_full",
        "array" => "emg_fibres",
        "nerve" => "nerve_reflex",
        "gait" => "gait_emg",
        "movement" => "daily_movement",
        "tremor" => "tremor",
        "balance" => "balance",
        "jump" => "jump",
        "ecg" => "hrv_short_term",
        "intervals" => "hrv_intervals",
        "ppg" => "ppg_prv",
        "pressure" => "blood_pressure",
        "impedance" => "impedance_cardiography",
        "cuff" => "cuff_pressure",
        "heart" => "heart_sounds",
        "respiration" => "respiration",
        "capnogram" => "ventilation",
        "spirometry" => "lung_function",
        "night_oxygen" => "night_oxygen",
        "lungs" => "lung_sounds",
        "speech" => "audio_speech",
        "sleep" => "sleep_night",
        "actigraphy" => "wrist_week",
        "eda" => "eda_scr",
        "glucose" => "glucose",
        "stomach" => "stomach",
        "wearable" => "wearable",
        _ => "spectrum",
    }
}

/// The template that suits a channel of a recording that somebody opened.
pub fn for_channel(ch: &fiduwave_signal_model::Channel) -> &'static str {
    use fiduwave_signal_model::{SignalType::*, Unit};
    match ch.signal_type {
        Eeg => "eeg_bands",
        Fnirs => "fnirs_hb",
        Bold => "fmri_roi",
        Neural => "nerve_cells",
        Eog | Gaze => "eye_movements",
        Pupil => "pupil_light",
        Emg => "emg_full",
        Accelerometer => "daily_movement",
        Ecg => "hrv_short_term",
        RrIntervals if ch.is_intervals() => "hrv_intervals",
        Ppg => "ppg_prv",
        BloodPressure => "blood_pressure",
        Impedance => "impedance_cardiography",
        HeartSound => "heart_sounds",
        LungSound => "lung_sounds",
        Audio => "audio_speech",
        Respiration => "respiration",
        // litres a second come from a flow meter, a nasal tube gives numbers without a unit
        Airflow if ch.unit == Unit::LitrePerSecond => "lung_function",
        Airflow => "respiration",
        Capnogram => "ventilation",
        OxygenSaturation => "night_oxygen",
        SleepStage => "sleep_night",
        Activity => "wrist_week",
        Eda => "eda_scr",
        Glucose => "glucose",
        Egg => "stomach",
        _ => "spectrum",
    }
}

/// The template that suits a whole recording that somebody opened: what stands beside each other tells
/// more than any single channel.
pub fn for_recording(rec: &fiduwave_signal_model::Recording) -> &'static str {
    use fiduwave_signal_model::{Dimension, SignalType, SignalType::*, Unit};
    let has = |t: SignalType| rec.channels.iter().any(|c| c.signal_type == t);
    let scored = rec.events.len() > 1 && rec.events.iter().all(|e| fiduwave_biosignal::sleep::Stage::parse(&e.label).is_some());
    if has(SleepStage) || (has(Eeg) && scored) {
        return "sleep_night";
    }
    if rec.channels.iter().any(|c| c.signal_type == Force && c.unit.dimension() == Dimension::Length) {
        return "balance";
    }
    if has(Force) && rec.channels.iter().all(|c| matches!(c.signal_type, Force | Unknown)) && rec.channels.iter().any(|c| c.unit == Unit::Newton) {
        return "jump";
    }
    // sensors that are rarely alone say little; the more special one says why the recording was made
    let rank = |t: SignalType| match t {
        Ecg | Ppg | Emg | Eda | Eog | Respiration => 1,
        Accelerometer | Gyroscope | Temperature => 2,
        Unknown => 3,
        _ => 0,
    };
    let Some(best) = rec.channels.iter().min_by_key(|c| rank(c.signal_type)) else { return "spectrum" };
    let sensors = [Ecg, Ppg, Eda, Respiration, Accelerometer, Temperature].into_iter().filter(|t| has(*t)).count();
    if rank(best.signal_type) > 0 && sensors >= 3 { "wearable" } else { for_channel(best) }
}

pub static TEMPLATES: &[Template] = &[
    Template { id: "eeg_bands", name: "Band powers and connectivity", signal: "eeg", toml: include_str!("../../../pipelines/eeg_bands.toml") },
    Template { id: "eeg_alpha_map", name: "Map of the alpha rhythm", signal: "eeg", toml: include_str!("../../../pipelines/eeg_alpha_map.toml") },
    Template { id: "eeg_p300", name: "Answer to rare tones (P300)", signal: "eeg", toml: include_str!("../../../pipelines/eeg_p300.toml") },
    Template {
        id: "eeg_motor_imagery",
        name: "Imagined movement (BCI)",
        signal: "eeg",
        toml: include_str!("../../../pipelines/eeg_motor_imagery.toml"),
    },
    Template { id: "eeg_flicker", name: "Flickering lights (SSVEP)", signal: "eeg", toml: include_str!("../../../pipelines/eeg_flicker.toml") },
    Template {
        id: "eeg_suppression",
        name: "Burst suppression in anaesthesia",
        signal: "eeg",
        toml: include_str!("../../../pipelines/eeg_suppression.toml"),
    },
    Template {
        id: "nerve_cells",
        name: "Spikes: detection, sorting, answer",
        signal: "neural",
        toml: include_str!("../../../pipelines/nerve_cells.toml"),
    },
    Template {
        id: "brain_ripples",
        name: "Fast oscillations (ripples)",
        signal: "neural",
        toml: include_str!("../../../pipelines/brain_ripples.toml"),
    },
    Template { id: "fnirs_hb", name: "HbO and HbR with quality", signal: "fnirs", toml: include_str!("../../../pipelines/fnirs_hb.toml") },
    Template {
        id: "fmri_roi",
        name: "Regions: time series, ALFF, connectivity",
        signal: "bold",
        toml: include_str!("../../../pipelines/fmri_roi.toml"),
    },
    Template {
        id: "eye_movements",
        name: "Saccades, fixations and blinks",
        signal: "eyes",
        toml: include_str!("../../../pipelines/eye_movements.toml"),
    },
    Template { id: "pupil_light", name: "Pupil and light", signal: "eyes", toml: include_str!("../../../pipelines/pupil_light.toml") },
    Template { id: "emg_full", name: "Features, fatigue, envelope", signal: "emg", toml: include_str!("../../../pipelines/emg_full.toml") },
    Template { id: "emg_envelope", name: "Envelope and onsets", signal: "emg", toml: include_str!("../../../pipelines/emg_envelope.toml") },
    Template { id: "emg_fibres", name: "Speed along the muscle fibres", signal: "emg", toml: include_str!("../../../pipelines/emg_fibres.toml") },
    Template { id: "emg_needle", name: "Needle EMG: turns and amplitudes", signal: "emg", toml: include_str!("../../../pipelines/emg_needle.toml") },
    Template {
        id: "nerve_reflex",
        name: "Stimulated nerve: M and H wave",
        signal: "emg",
        toml: include_str!("../../../pipelines/nerve_reflex.toml"),
    },
    Template { id: "gait_emg", name: "Walking with EMG of the leg", signal: "movement", toml: include_str!("../../../pipelines/gait_emg.toml") },
    Template {
        id: "daily_movement",
        name: "Activity levels and steps",
        signal: "movement",
        toml: include_str!("../../../pipelines/daily_movement.toml"),
    },
    Template { id: "tremor", name: "Tremor of the hand", signal: "movement", toml: include_str!("../../../pipelines/tremor.toml") },
    Template { id: "balance", name: "Balance with open and closed eyes", signal: "movement", toml: include_str!("../../../pipelines/balance.toml") },
    Template { id: "jump", name: "Jump on a force plate", signal: "movement", toml: include_str!("../../../pipelines/jump.toml") },
    Template {
        id: "hrv_short_term",
        name: "Heart rate variability, five minutes",
        signal: "ecg",
        toml: include_str!("../../../pipelines/hrv_short_term.toml"),
    },
    Template { id: "ecg_clean", name: "Clean ECG", signal: "ecg", toml: include_str!("../../../pipelines/ecg_clean.toml") },
    Template { id: "ecg_full", name: "Beats, intervals, arrhythmia screen", signal: "ecg", toml: include_str!("../../../pipelines/ecg_full.toml") },
    Template {
        id: "hrv_extended",
        name: "HRV: geometric, nonlinear, Poincaré",
        signal: "ecg",
        toml: include_str!("../../../pipelines/hrv_extended.toml"),
    },
    Template {
        id: "hrv_intervals",
        name: "HRV from heartbeat intervals",
        signal: "ecg",
        toml: include_str!("../../../pipelines/hrv_intervals.toml"),
    },
    Template {
        id: "figure_ecg_overview",
        name: "Overview figure with subplots",
        signal: "ecg",
        toml: include_str!("../../../pipelines/figure_ecg_overview.toml"),
    },
    Template { id: "ppg_prv", name: "Pulse rate variability", signal: "ppg", toml: include_str!("../../../pipelines/ppg_prv.toml") },
    Template {
        id: "blood_pressure",
        name: "Beats, wave and baroreflex",
        signal: "pressure",
        toml: include_str!("../../../pipelines/blood_pressure.toml"),
    },
    Template {
        id: "impedance_cardiography",
        name: "Impedance cardiography",
        signal: "pressure",
        toml: include_str!("../../../pipelines/impedance_cardiography.toml"),
    },
    Template { id: "cuff_pressure", name: "Pressure from a cuff", signal: "pressure", toml: include_str!("../../../pipelines/cuff_pressure.toml") },
    Template {
        id: "heart_sounds",
        name: "Heart sounds: S1, S2, murmur",
        signal: "audio",
        toml: include_str!("../../../pipelines/heart_sounds.toml"),
    },
    Template {
        id: "lung_sounds",
        name: "Lung sounds: crackles, wheezes",
        signal: "audio",
        toml: include_str!("../../../pipelines/lung_sounds.toml"),
    },
    Template {
        id: "audio_speech",
        name: "Voice: pitch, formants, loudness",
        signal: "audio",
        toml: include_str!("../../../pipelines/audio_speech.toml"),
    },
    Template { id: "audio_toolbox", name: "Audio toolbox", signal: "audio", toml: include_str!("../../../pipelines/audio_toolbox.toml") },
    Template { id: "respiration", name: "Breaths, rate, pauses", signal: "respiration", toml: include_str!("../../../pipelines/respiration.toml") },
    Template { id: "lung_function", name: "Lung function test", signal: "respiration", toml: include_str!("../../../pipelines/lung_function.toml") },
    Template {
        id: "ventilation",
        name: "CO2 and volume of every breath",
        signal: "respiration",
        toml: include_str!("../../../pipelines/ventilation.toml"),
    },
    Template {
        id: "night_oxygen",
        name: "Oxygen falls in the night",
        signal: "respiration",
        toml: include_str!("../../../pipelines/night_oxygen.toml"),
    },
    Template { id: "sleep_night", name: "A night of sleep", signal: "sleep", toml: include_str!("../../../pipelines/sleep_night.toml") },
    Template { id: "wrist_week", name: "A week on the wrist", signal: "sleep", toml: include_str!("../../../pipelines/wrist_week.toml") },
    Template { id: "eda_scr", name: "Slow level and quick responses", signal: "eda", toml: include_str!("../../../pipelines/eda_scr.toml") },
    Template { id: "glucose", name: "Glucose: time in range", signal: "metabolism", toml: include_str!("../../../pipelines/glucose.toml") },
    Template { id: "stomach", name: "Slow waves of the stomach", signal: "metabolism", toml: include_str!("../../../pipelines/stomach.toml") },
    Template { id: "wearable", name: "Heart, breath, skin, movement", signal: "many", toml: include_str!("../../../pipelines/wearable.toml") },
    Template { id: "spectrum", name: "Power spectrum", signal: "any", toml: include_str!("../../../pipelines/spectrum.toml") },
    Template { id: "spectrogram", name: "Spectrogram and scalogram", signal: "any", toml: include_str!("../../../pipelines/spectrogram.toml") },
    Template {
        id: "filter_designer",
        name: "Filter designer (z-domain)",
        signal: "any",
        toml: include_str!("../../../pipelines/filter_designer.toml"),
    },
    Template { id: "filter_toolbox", name: "Filter toolbox", signal: "any", toml: include_str!("../../../pipelines/filter_toolbox.toml") },
    Template {
        id: "quality_mains",
        name: "Quality, artifacts, mains hum",
        signal: "any",
        toml: include_str!("../../../pipelines/quality_mains.toml"),
    },
    Template {
        id: "signal_measurements",
        name: "Signal measurements",
        signal: "any",
        toml: include_str!("../../../pipelines/signal_measurements.toml"),
    },
    Template { id: "statistics_lab", name: "Statistics lab", signal: "any", toml: include_str!("../../../pipelines/statistics_lab.toml") },
    Template {
        id: "maths_lab",
        name: "Maths lab: Taylor, curve fit, Hilbert",
        signal: "any",
        toml: include_str!("../../../pipelines/maths_lab.toml"),
    },
    Template {
        id: "decomposition",
        name: "Decomposition: EMD, VMD, DWT",
        signal: "any",
        toml: include_str!("../../../pipelines/decomposition.toml"),
    },
    Template { id: "wavelet_toolbox", name: "Wavelet toolbox", signal: "any", toml: include_str!("../../../pipelines/wavelet_toolbox.toml") },
    Template { id: "control_systems", name: "Control systems", signal: "any", toml: include_str!("../../../pipelines/control_systems.toml") },
    Template {
        id: "figure_gallery",
        name: "Figure gallery: box, pie, two axes",
        signal: "any",
        toml: include_str!("../../../pipelines/figure_gallery.toml"),
    },
    Template { id: "figure_3d", name: "Figures in 3-D", signal: "any", toml: include_str!("../../../pipelines/figure_3d.toml") },
];

pub fn load(id: &str) -> Option<Pipeline> {
    TEMPLATES.iter().find(|t| t.id == id).and_then(|t| Pipeline::from_toml(t.toml).ok())
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn all_templates_parse_and_validate() {
        for t in TEMPLATES {
            let p = Pipeline::from_toml(t.toml).unwrap_or_else(|e| panic!("{}: {e}", t.id));
            assert!(!p.steps.is_empty());
            for s in &p.steps {
                let b = crate::block(&s.block).unwrap_or_else(|| panic!("{}: unknown block {}", t.id, s.block));
                let wrong = b.validate_params(&s.params);
                assert!(wrong.is_empty(), "{}: {wrong:?}", t.id);
            }
        }
    }

    /// Every kind of test recording has a pipeline of its own, and every pipeline named here exists.
    #[test]
    fn every_kind_has_its_template() {
        for (kind, _, _) in fiduwave_biosignal::demo::KINDS {
            assert!(for_kind(kind) != "spectrum" && load(for_kind(kind)).is_some(), "{kind}");
            let rec =
                fiduwave_biosignal::demo::recording(kind, &fiduwave_biosignal::demo::DemoOptions { duration_s: Some(30.0), ..Default::default() });
            for c in rec.iter().flat_map(|r| &r.channels) {
                assert!(load(for_channel(c)).is_some(), "{kind}: {}", c.name);
            }
            // a file cannot say what the person did; apart from that the recording tells its own pipeline
            let found = rec.as_ref().map_or("", for_recording);
            let known = match *kind {
                "oddball" | "motor_imagery" | "flicker" | "anaesthesia" => "eeg_bands",
                "ripples" => "nerve_cells",
                "array" | "nerve" | "gait" => "emg_full",
                "tremor" => "daily_movement",
                "cuff" => "blood_pressure",
                other => for_kind(other),
            };
            assert_eq!(found, known, "{kind}");
        }
    }

    /// Every group has templates, they stand together, and the target is a result of a step.
    #[test]
    fn templates_stand_in_their_groups() {
        let mut order: Vec<&str> = TEMPLATES.iter().map(|t| t.signal).collect();
        order.dedup();
        assert_eq!(order, SIGNALS.iter().map(|s| s.0).collect::<Vec<_>>());
        for t in TEMPLATES {
            let p = load(t.id).unwrap();
            let Some(target) = &p.pipeline.target else { continue };
            let (step, _) = target.split_once('.').unwrap_or_else(|| panic!("{}: {target}", t.id));
            assert!(p.step(step).is_some(), "{}: {target}", t.id);
        }
    }
}
