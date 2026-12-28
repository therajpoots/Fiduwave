//! Real recordings from public databases (folder sample-data/real, sources in its README): the ready
//! pipelines must give what the authors of the recordings say about them, or what another sensor of the
//! same recording says.

use fiduwave_io::{ImportOptions, import};
use fiduwave_pipeline::{RunOptions, RunResult, StepStatus, run, templates};
use fiduwave_signal_model::Recording;
use std::path::PathBuf;

fn open(file: &str) -> Recording {
    let path = PathBuf::from(env!("CARGO_MANIFEST_DIR")).join("../../sample-data/real").join(file);
    import(&path, &ImportOptions::default()).unwrap_or_else(|e| panic!("{file}: {e}"))
}

/// Run a ready pipeline, fitted to the recording as the program does it.
fn result(template: &str, file: &str, channel: Option<&str>) -> RunResult {
    let rec = open(file);
    let mut p = templates::load(template).unwrap();
    p.fit_to(&rec);
    let r = run(&p, &rec, channel, &RunOptions::default()).unwrap_or_else(|e| panic!("{template} on {file}: {e}"));
    for s in &r.record.steps {
        assert!(matches!(s.status, StepStatus::Ok | StepStatus::Refused(_)), "{template} on {file}, step {}: {:?}", s.step_id, s.status);
    }
    r
}

fn value(r: &RunResult, key: &str) -> f64 {
    r.record.outputs.get(key).unwrap_or_else(|| panic!("no {key}, only {:?}", r.record.outputs.keys().collect::<Vec<_>>())).value
}

fn between(r: &RunResult, key: &str, low: f64, high: f64) {
    let v = value(r, key);
    assert!((low..=high).contains(&v), "{key} is {v}, expected {low} to {high}");
}

/// Turns over amplitude: many small turns in a disease of the muscle, few large ones in a disease of the
/// nerve.
#[test]
fn needle_emg_of_three_people() {
    let ratio = |file| value(&result("emg_needle", file, None), "turns.ratio");
    let (nerve, healthy, muscle) = (ratio("emg-neuropathy.hea"), ratio("emg-healthy.hea"), ratio("emg-myopathy.hea"));
    assert!(1.5 * nerve < healthy && 1.5 * healthy < muscle, "{nerve} {healthy} {muscle}");
}

#[test]
fn the_alpha_rhythm_comes_with_closed_eyes() {
    let share = |file| value(&result("eeg_bands", file, Some("Oz")), "bands.alpha_rel");
    let (open_eyes, closed) = (share("eeg-eyes-open.edf"), share("eeg-eyes-closed.edf"));
    assert!(closed > 2.0 * open_eyes, "{open_eyes} {closed}");
    between(&result("eeg_bands", "eeg-eyes-closed.edf", Some("Oz")), "bands.alpha_peak_hz", 8.0, 13.0);
}

#[test]
fn imagined_fists_are_told_apart() {
    let r = result("eeg_motor_imagery", "eeg-imagined-fists.edf", None);
    let (right, chance) = (value(&r, "patterns.accuracy_pct"), value(&r, "patterns.chance_pct"));
    assert!(right > chance + 20.0, "{right} {chance}");
}

/// Two people of the database marked every breath by hand, both listed one after the other.
#[test]
fn breaths_as_people_marked_them() {
    let file = "intensive-care-pulse-breath.hea";
    let marked = open(file).events.len() as f64 / 2.0;
    let r = result("respiration", file, None);
    let found = value(&r, "breaths.n_breaths");
    assert!((found - marked).abs() < 0.03 * marked, "{found} breaths, {marked} marked");
    // the pulse wave and the ECG of the same minutes must agree
    let (pulse, heart) = (value(&result("ppg_prv", file, None), "td.mean_hr"), value(&result("hrv_short_term", file, Some("ECG II")), "td.mean_hr"));
    assert!((pulse - heart).abs() < 0.02 * heart, "{pulse} {heart}");
}

/// The header of the record states 150/70 (mean 83) mmHg in the artery, 20/8 in the lung, 2 breaths of the
/// machine and 18 of the patient, and a pacemaker.
#[test]
fn pressures_as_the_clinic_wrote_them_down() {
    let file = "intensive-care-pressures.hea";
    let artery = result("blood_pressure", file, None);
    between(&artery, "beats.systolic", 138.0, 157.0);
    between(&artery, "beats.diastolic", 58.0, 75.0);
    between(&artery, "beats.mean_pressure", 78.0, 88.0);
    // a paced heart does not answer to the pressure, and the program does not invent a number
    let reflex = artery.record.steps.iter().find(|s| s.step_id == "reflex").unwrap();
    assert!(matches!(&reflex.status, StepStatus::Refused(_)), "{:?}", reflex.status);
    let lung = result("blood_pressure", file, Some("Pulmonary artery pressure"));
    between(&lung, "beats.systolic", 15.0, 27.0);
    between(&lung, "beats.diastolic", 4.0, 12.0);
    between(&result("ventilation", file, None), "co2.breaths_per_min", 18.0, 22.0);
}

#[test]
fn heart_sounds_of_a_healthy_and_a_leaking_valve() {
    let (healthy, prolapse) = (result("heart_sounds", "heart-normal.wav", None), result("heart_sounds", "heart-mitral-prolapse.wav", None));
    // the ECG that was recorded with these sounds gives 69.7 and 79.3 beats per minute
    between(&healthy, "sounds.heart_rate_bpm", 67.0, 72.0);
    between(&prolapse, "sounds.heart_rate_bpm", 76.0, 83.0);
    assert!(value(&prolapse, "sounds.systolic_energy_ratio") > 5.0 * value(&healthy, "sounds.systolic_energy_ratio"));
}

#[test]
fn nights_with_and_without_a_disease() {
    // record a01 is one of the patients with severe apnoea
    between(&result("night_oxygen", "oxygen-night.csv", None), "oxygen.events_per_hour", 30.0, 110.0);
    let night = result("sleep_night", "sleep-stages.edf", None);
    between(&night, "night.total_sleep_min", 435.0, 435.0);
    between(&night, "night.sleep_latency_min", 0.0, 60.0);
    between(&night, "night.sleep_efficiency_pct", 80.0, 100.0);
    between(&night, "night.rem_periods", 3.0, 7.0);
}

#[test]
fn slow_signals() {
    between(&result("glucose", "glucose-dexcom.csv", None), "report.mean_glucose", 85.0, 130.0);
    between(&result("stomach", "stomach-fasting.csv", None), "rhythm.dominant_cpm", 2.3, 3.6);
    let day = result("hrv_intervals", "heartbeat-intervals-day.csv", None);
    between(&day, "td.mean_hr", 55.0, 80.0);
    between(&day, "td.sdnn", 100.0, 200.0);
    between(&result("eda_scr", "wrist-stress.hea", None), "scr.scr_per_min", 0.5, 6.0);
}

#[test]
fn movement_with_and_without_help() {
    let (off, on) = (
        result("tremor", "tremor-stimulator.csv", Some("Finger stimulator off")),
        result("tremor", "tremor-stimulator.csv", Some("Finger stimulator on")),
    );
    between(&off, "rest.tremor_hz", 3.5, 7.0);
    assert!(value(&off, "rest.tremor_rms") > 3.0 * value(&on, "rest.tremor_rms"));
    let (easy, hard) = (result("balance", "balance-open-firm.hea", None), result("balance", "balance-closed-foam.hea", None));
    assert!(value(&hard, "open.speed_mm_per_s") > 3.0 * value(&easy, "open.speed_mm_per_s"));
    // quiet standing sways more from front to back than from side to side
    assert!(value(&easy, "open.rms_front_mm") > value(&easy, "open.rms_side_mm"));
}

#[test]
fn the_pitch_of_two_voices() {
    between(&result("audio_speech", "voice-healthy.hea", None), "pitch.f0_mean_hz", 80.0, 260.0);
    let rough = |file| value(&result("audio_speech", file, None), "pitch.jitter_pct");
    assert!(rough("voice-hyperkinetic.hea") > 1.5 * rough("voice-healthy.hea"));
}
