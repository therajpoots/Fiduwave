//! Every ready pipeline for a body signal, run on the test recording it was made for: the numbers must
//! be those from which the recording was made.

use fiduwave_biosignal::demo::{DemoOptions, recording};
use fiduwave_pipeline::{RunOptions, RunResult, StepStatus, run, templates};
use fiduwave_signal_model::Recording;

/// Kind of recording, template, and the results with their limits.
type Case = (&'static str, &'static str, &'static [(&'static str, f64, f64)]);

const CASES: &[Case] = &[
    ("eeg", "eeg_alpha_map", &[("closed.n_electrodes", 8.0, 8.0)]),
    (
        "oddball",
        "eeg_p300",
        &[
            ("peaks.p3_peak", 6.5, 12.0),
            ("peaks.p3_peak_ms", 320.0, 400.0),
            ("peaks_usual.p3_mean", -2.0, 2.0),
            ("peaks.n1_peak", -12.0, -1.0),
            ("head.n_electrodes", 19.0, 19.0),
        ],
    ),
    (
        "motor_imagery",
        "eeg_motor_imagery",
        &[("patterns.accuracy_pct", 85.0, 100.0), ("fading.largest_fall_db", -15.0, -3.0), ("fading.fall_at_hz", 8.0, 26.0)],
    ),
    ("flicker", "eeg_flicker", &[("recognise.accuracy_pct", 90.0, 100.0)]),
    ("anaesthesia", "eeg_suppression", &[("flat.suppression_ratio_pct", 35.0, 62.0)]),
    (
        "spikes",
        "nerve_cells",
        &[
            ("units.n_units", 2.0, 2.0),
            ("answer.latency_ms", 20.0, 50.0),
            ("train.refractory_violations_pct", 0.0, 1.0),
            ("answer.n_trials", 18.0, 20.0),
        ],
    ),
    ("ripples", "brain_ripples", &[("ripples.mean_frequency_hz", 168.0, 192.0), ("ripples.events_per_min", 12.0, 20.0)]),
    ("eyes", "eye_movements", &[("jumps.mean_peak_speed", 150.0, 500.0), ("jumps.main_sequence_r", 0.8, 1.0)]),
    ("pupil", "pupil_light", &[("answer.largest_change", -1.4, -1.0), ("answer.latency_ms", 250.0, 600.0), ("answer.valid_pct", 85.0, 99.0)]),
    (
        "gait",
        "gait_emg",
        &[
            ("walk.symmetry", 0.5, 0.95),
            ("walk.stride_regularity", 0.8, 1.0),
            ("calf_cycle.peak_at_pct", 36.0, 54.0),
            ("steps.cadence_per_min", 105.0, 113.0),
        ],
    ),
    (
        "movement",
        "daily_movement",
        &[("steps.n_steps", 50.0, 58.0), ("steps.cadence_per_min", 104.0, 112.0), ("size.still_level", 0.95, 1.05), ("size.n_axes", 3.0, 3.0)],
    ),
    ("tremor", "tremor", &[("rest.tremor_hz", 4.9, 5.1), ("rest.tremor_share_pct", 80.0, 100.0), ("action.tremor_hz", 4.8, 5.2)]),
    ("balance", "balance", &[("open.area_mm2", 50.0, 500.0)]),
    ("jump", "jump", &[("jump.height_impulse_cm", 29.0, 31.0), ("jump.height_flight_cm", 29.0, 31.0), ("jump.mass_kg", 69.5, 70.5)]),
    (
        "nerve",
        "nerve_reflex",
        &[("waves.m_latency_ms", 4.5, 6.0), ("waves.h_latency_ms", 29.0, 32.0), ("waves.h_m_ratio_pct", 35.0, 45.0), ("waves.n_stimuli", 20.0, 20.0)],
    ),
    ("array", "emg_fibres", &[("speed.speed", 3.8, 4.2), ("speed.correlation", 0.9, 1.0)]),
    ("intervals", "hrv_intervals", &[("td.rmssd", 34.0, 41.0), ("td.mean_hr", 69.0, 71.0), ("clean.corrected_pct", 0.4, 1.2)]),
    (
        "wearable",
        "wearable",
        &[("heart.mean_hr", 69.0, 71.0), ("breath.rate_bpm", 14.8, 15.2), ("pulse.mean_pulse_rate", 60.0, 90.0), ("skin.scr_count", 5.0, 9.0)],
    ),
    (
        "pressure",
        "blood_pressure",
        &[
            ("beats.systolic", 118.0, 122.0),
            ("beats.diastolic", 76.0, 80.0),
            ("reflex.sensitivity", 9.0, 15.0),
            ("reflex.alpha_low", 9.0, 15.0),
            ("wave.ejection_time_ms", 260.0, 360.0),
        ],
    ),
    (
        "impedance",
        "impedance_cardiography",
        &[("heart.lvet_ms", 272.0, 308.0), ("heart.pep_ms", 98.0, 122.0), ("heart.stroke_volume_ml", 72.0, 96.0)],
    ),
    ("cuff", "cuff_pressure", &[("cuff.systolic", 115.0, 125.0), ("cuff.mean_pressure", 89.0, 97.0), ("cuff.diastolic", 75.0, 85.0)]),
    (
        "spirometry",
        "lung_function",
        &[
            ("test.fvc", 4.7, 4.9),
            ("test.fev1_fvc_pct", 81.0, 86.0),
            ("test.start_ok", 1.0, 1.0),
            ("test.end_ok", 1.0, 1.0),
            ("breaths.tidal_volume", 0.46, 0.54),
        ],
    ),
    (
        "capnogram",
        "ventilation",
        &[("co2.end_tidal", 37.4, 38.8), ("co2.breaths_per_min", 13.4, 14.6), ("volume.tidal_volume", 0.44, 0.52), ("volume.leak_pct", -3.0, 3.0)],
    ),
    ("night_oxygen", "night_oxygen", &[("oxygen.mean_saturation", 94.0, 97.0), ("oxygen.lowest_saturation", 84.0, 92.0)]),
    (
        "sleep",
        "sleep_night",
        &[("night.sleep_latency_min", 14.0, 14.0), ("night.n3_pct", 15.6, 15.8), ("night.rem_pct", 23.0, 27.0), ("night.rem_periods", 5.0, 5.0)],
    ),
    (
        "actigraphy",
        "wrist_week",
        &[
            ("nights.n_nights", 7.0, 7.0),
            ("nights.sleep_h_per_night", 7.2, 8.6),
            ("days.stability", 0.6, 1.0),
            ("days.relative_amplitude", 0.8, 1.0),
            ("wave.peak_hour", 2.4, 3.6),
        ],
    ),
    ("glucose", "glucose", &[("report.days", 13.9, 14.1), ("report.time_in_range_pct", 60.0, 95.0), ("report.data_available_pct", 99.0, 99.9)]),
    ("stomach", "stomach", &[("rhythm.dominant_cpm", 2.9, 3.1), ("rhythm.normal_pct", 70.0, 95.0)]),
];

fn result_of(kind: &str, template: &str) -> (Recording, RunResult) {
    let rec = recording(kind, &DemoOptions::default()).unwrap();
    let pipeline = templates::load(template).unwrap_or_else(|| panic!("no template {template}"));
    let result = run(&pipeline, &rec, None, &RunOptions::default()).unwrap_or_else(|e| panic!("{template}: {e}"));
    (rec, result)
}

/// The value of an output; NaN when the step gave none.
fn number(r: &RunResult, output: &str) -> f64 {
    let (step, name) = output.split_once('.').unwrap();
    r.record.steps.iter().find(|s| s.step_id == step).and_then(|s| s.scalars.get(name)).map_or(f64::NAN, |s| s.value)
}

#[test]
fn every_body_pipeline_finds_the_truth() {
    let mut wrong = Vec::new();
    for (kind, template, limits) in CASES {
        let (_, r) = result_of(kind, template);
        for s in &r.record.steps {
            if s.status != StepStatus::Ok {
                wrong.push(format!("{template} on {kind}: {} {:?}", s.step_id, s.status));
            }
        }
        for (output, lo, hi) in *limits {
            let v = number(&r, output);
            if !(*lo..=*hi).contains(&v) {
                wrong.push(format!("{template} on {kind}: {output} is {v}, not {lo} to {hi}"));
            }
        }
    }
    assert!(wrong.is_empty(), "{}", wrong.join("\n"));
}

/// What a pipeline has to find in both halves of a recording, or as often as it was made.
#[test]
fn comparisons_and_counts_are_right() {
    let (_, r) = result_of("eeg", "eeg_alpha_map");
    assert!(number(&r, "closed.strongest_value") > 5.0 * number(&r, "open.strongest_value"));
    let (_, r) = result_of("balance", "balance");
    assert!(number(&r, "closed.speed_mm_per_s") > 1.3 * number(&r, "open.speed_mm_per_s"));
    let (_, r) = result_of("tremor", "tremor");
    assert!(number(&r, "rest.amplitude_mm") > 3.0 * number(&r, "action.amplitude_mm"));
    let count = |rec: &Recording, label: &str| rec.events.iter().filter(|e| e.label == label).count() as f64;
    let (rec, r) = result_of("eyes", "eye_movements");
    assert_eq!(number(&r, "blinks.n_blinks"), count(&rec, "blink"));
    assert!((number(&r, "jumps.n_saccades") - count(&rec, "target jumps")).abs() <= 1.0);
    let (rec, r) = result_of("night_oxygen", "night_oxygen");
    assert!((number(&r, "oxygen.n_events") - count(&rec, "desaturation")).abs() <= 1.0);
    let (rec, r) = result_of("spikes", "nerve_cells");
    let (a, b) = (count(&rec, "cell A"), count(&rec, "cell B"));
    assert!((number(&r, "units.unit_1_spikes") / a - 1.0).abs() < 0.05 && (number(&r, "units.unit_2_spikes") / b - 1.0).abs() < 0.05);
}
