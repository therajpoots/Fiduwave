//! Smart import guesses (A5): signal type, unit and sampling rate, each with a reason.
//! Nothing here is applied silently; the caller shows the guesses for confirmation.

use fiduwave_dsp::fir::Window;
use fiduwave_dsp::spectral::{Detrend, Scaling, welch};
use fiduwave_signal_model::{Channel, Dimension, Recording, SignalType, Unit};
use serde::{Deserialize, Serialize};

#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct Guess<T> {
    pub value: T,
    /// 0..=1, fixed rules only.
    pub confidence: f64,
    pub reason: String,
}

/// The words of a column name: `ECG_LeadII` gives `ecg`, `leadii`, `lead`, `ii`.
pub(crate) fn words(name: &str) -> Vec<String> {
    let mut out: Vec<String> = Vec::new();
    for word in name.split(|c: char| !c.is_alphanumeric()).filter(|w| !w.is_empty()) {
        out.push(word.to_lowercase());
        // parts at a change of case or between letters and digits
        let mut part = String::new();
        let mut before: Option<char> = None;
        let mut parts = Vec::new();
        for c in word.chars() {
            let turn = before.is_some_and(|b| (b.is_lowercase() && c.is_uppercase()) || b.is_alphabetic() != c.is_alphabetic());
            if turn {
                parts.push(std::mem::take(&mut part));
            }
            part.push(c.to_ascii_lowercase());
            before = Some(c);
        }
        parts.push(part);
        if parts.len() > 1 {
            out.extend(parts);
        }
    }
    out
}

/// An electrode of the 10-20 system that cannot be mistaken for a numbered channel.
fn is_electrode(word: &str) -> bool {
    const SITES: [&str; 22] =
        ["fp1", "fp2", "fpz", "fz", "cz", "pz", "oz", "fcz", "cpz", "poz", "f3", "f4", "f7", "f8", "c3", "c4", "p3", "p4", "o1", "o2", "t7", "t8"];
    SITES.contains(&word)
        || ["af", "fc", "cp", "ft", "tp", "po"]
            .iter()
            .any(|p| word.strip_prefix(p).is_some_and(|d| matches!(d, "1" | "2" | "3" | "4" | "5" | "6" | "7" | "8" | "9" | "10")))
}

pub fn guess_signal_type_from_name(name: &str) -> SignalType {
    use SignalType::*;
    let words = words(name);
    // whole words, and beginnings of long words: "correlation" is no "rr" and "channel" no "nn"
    let table: [(&[&str], &[&str], SignalType); 29] = [
        (&["spo2", "sao2", "sato2"], &["satur", "oximet"], OxygenSaturation),
        (&["hbo", "hbr", "hbt", "hhb", "o2hb", "nirs"], &["fnirs", "oxyhb", "deoxyhb"], Fnirs),
        (
            &["bold", "roi", "mpfc", "pcc", "dmn", "sma"],
            &["fmri", "precuneus", "cingul", "insula", "thalam", "hippocamp", "amygdal", "putamen", "caudate", "angular"],
            Bold,
        ),
        (&["ecg", "ekg", "mlii", "mliii", "mli", "avr", "avl", "avf", "v1", "v2", "v3", "v4", "v5", "v6"], &["lead", "electrocardio"], Ecg),
        (&["ppg", "bvp"], &["pleth", "photopleth", "pulse"], Ppg),
        (&["eda", "gsr", "scr", "scl", "skin"], &["conductance", "electroderm", "galvanic"], Eda),
        (&["emg", "semg"], &["muscle", "biceps", "triceps", "tibialis", "masseter", "deltoid", "gastrocn", "soleus", "vastus", "trapez"], Emg),
        (&["eog", "heog", "veog", "loc", "roc"], &["electrooculo"], Eog),
        (&["ieeg", "ecog", "seeg", "lfp", "mua"], &["spike", "neuron", "extracell", "intracran", "tetrode"], Neural),
        (&["eeg"], &["electroenceph"], Eeg),
        (&["pupil"], &["pupil"], Pupil),
        (&["gaze"], &["eyetrack"], Gaze),
        (&["icg", "z0", "dz", "dzdt"], &["impedance", "bioimp"], Impedance),
        (&["co2", "etco2", "capno"], &["capnog"], Capnogram),
        (&["cgm", "bgm"], &["glucos"], Glucose),
        (&["egg"], &["electrogastr", "gastric"], Egg),
        (&["flow"], &["spiro", "pneumotach"], Airflow),
        (&["pcg"], &["phonocard", "heartsound"], HeartSound),
        (&["lung"], &["lungsound", "auscult"], LungSound),
        (&["audio", "mic", "voice", "sound"], &["speech", "microph"], Audio),
        (&["resp", "airflow", "rip"], &["respir", "breath", "thorac", "thorax", "abdom", "ventil"], Respiration),
        (&["gyro", "gyr"], &["gyrosc"], Gyroscope),
        (&["counts", "enmo"], &["actigra", "activity"], Activity),
        (&["cop", "grf", "grip"], &["force", "dynamom"], Force),
        (&["hypnogram"], &["hypnog", "sleepstage"], SleepStage),
        (&["acc", "accel", "imu"], &["acceler", "motion", "movement"], Accelerometer),
        (&["temp"], &["temperat"], Temperature),
        (&["abp", "bp", "nibp", "cvp", "icp"], &["bloodpress", "arterial"], BloodPressure),
        (&["rr", "rri", "ibi", "nn", "nni"], &["rrinterval", "nninterval"], RrIntervals),
    ];
    // two words that belong together
    let joined = words.join(" ");
    if joined.contains("heart sound") {
        return HeartSound;
    }
    if joined.contains("lung sound") {
        return LungSound;
    }
    if joined.contains("blood pressure") {
        return BloodPressure;
    }
    if joined.contains("sleep stage") {
        return SleepStage;
    }
    // "pupil size" and "eye position", in whatever order the tracker writes them
    if words.iter().any(|w| w == "eye") && !words.iter().any(|w| w.starts_with("pupil")) {
        return Gaze;
    }
    for (whole, beginnings, kind) in &table {
        if words.iter().any(|w| whole.contains(&w.as_str()) || beginnings.iter().any(|b| w.starts_with(b))) {
            return *kind;
        }
    }
    // the axes of a force plate: three forces, three moments and the centre of pressure
    if matches!(name.trim().to_lowercase().as_str(), "fx" | "fy" | "mx" | "my" | "mz" | "copx" | "copy" | "cop_x" | "cop_y") {
        return Force;
    }
    if words.iter().any(|w| is_electrode(w)) { Eeg } else { Unknown }
}

/// Can a signal of this kind be measured in this unit? `Fz` in newtons is a force and no electrode.
/// Volts can come from any sensor, and a unit that is not known says nothing.
fn fits_unit(kind: SignalType, unit: Unit) -> bool {
    use SignalType::*;
    let kinds: &[SignalType] = match unit.dimension() {
        Dimension::Voltage | Dimension::Arbitrary => return true,
        Dimension::Conductance => &[Eda],
        Dimension::Time => &[RrIntervals],
        Dimension::Temperature => &[Temperature],
        Dimension::Pressure => &[BloodPressure, Capnogram, Respiration, Airflow, Force],
        Dimension::Acceleration => &[Accelerometer],
        Dimension::Ratio => &[OxygenSaturation, Ppg, Bold, Capnogram, Emg, Respiration, Activity],
        Dimension::Concentration | Dimension::Absorbance => &[Fnirs],
        Dimension::Length => &[Force, Pupil, Gaze, Respiration],
        Dimension::Angle => &[Gaze, Eog, Gyroscope],
        Dimension::AngularSpeed => &[Gyroscope, Gaze],
        Dimension::Resistance | Dimension::ResistanceSlope => &[Impedance, Respiration, Eda],
        Dimension::Flow | Dimension::Volume => &[Airflow, Respiration],
        Dimension::Glucose => &[Glucose],
        Dimension::Force => &[Force],
        Dimension::Count => &[Activity, Accelerometer, Neural],
        // rates, powers and levels are results
        _ => &[],
    };
    kinds.contains(&kind)
}

/// The type by the name of a channel and, when that says nothing, by its unit.
pub fn guess_signal_type(name: &str, unit: Unit) -> SignalType {
    let by_name = Some(guess_signal_type_from_name(name)).filter(|kind| fits_unit(*kind, unit)).unwrap_or_default();
    match (by_name, unit) {
        // breath in litres comes from a flow meter, not from a belt
        (SignalType::Respiration | SignalType::Unknown, Unit::LitrePerSecond | Unit::Litre) => SignalType::Airflow,
        (SignalType::Unknown, Unit::Ohm | Unit::OhmPerSecond) => SignalType::Impedance,
        (SignalType::Unknown, Unit::MilligramPerDecilitre | Unit::MillimolePerLitre) => SignalType::Glucose,
        (SignalType::Unknown, Unit::DegreePerSecond) => SignalType::Gyroscope,
        (SignalType::Unknown, Unit::G | Unit::MilliG | Unit::MetrePerSecondSquared) => SignalType::Accelerometer,
        (SignalType::Unknown, Unit::Newton) => SignalType::Force,
        (SignalType::Unknown, Unit::MmHg) => SignalType::BloodPressure,
        (SignalType::Unknown, Unit::Celsius) => SignalType::Temperature,
        (SignalType::Unknown, Unit::Microsiemens) => SignalType::Eda,
        (known, _) => known,
    }
}

/// Any electrode of the 10-10 system, also those that look like a numbered channel (`C5`).
fn is_in_a_cap(name: &str) -> bool {
    let word: String = name.chars().filter(|c| c.is_alphanumeric()).collect::<String>().to_lowercase();
    let site = word.trim_end_matches(|c: char| c.is_ascii_digit() || c == 'z');
    let place = &word[site.len()..];
    ["fp", "af", "f", "ft", "fc", "t", "c", "tp", "cp", "p", "po", "o", "i"].contains(&site)
        && (place == "z" || place.parse::<u32>().is_ok_and(|n| (1..=10).contains(&n)))
}

/// Three channels with names of electrodes make a cap: then `C5` and `P1` are electrodes as well.
pub fn complete_a_cap(channels: &mut [Channel]) {
    if channels.iter().filter(|c| c.signal_type == SignalType::Eeg).count() >= 3 {
        for c in channels.iter_mut().filter(|c| c.signal_type == SignalType::Unknown && is_in_a_cap(&c.name)) {
            c.signal_type = SignalType::Eeg;
        }
    }
}

/// The unit at the end of a column name, such as `ecg_mV` or `skin_conductance_uS`.
pub fn guess_unit_from_name(name: &str) -> Unit {
    let Some(last) = name.split(|c: char| !(c.is_alphanumeric() || matches!(c, '%' | '°' | '/'))).filter(|w| !w.is_empty()).next_back() else {
        return Unit::Au;
    };
    match (Unit::parse(last), last.chars().count()) {
        // one letter alone says too little: only g for an accelerometer and c for a temperature
        (Unit::G, 1) if guess_signal_type_from_name(name) == SignalType::Accelerometer => Unit::G,
        (Unit::Celsius, 1) if guess_signal_type_from_name(name) == SignalType::Temperature => Unit::Celsius,
        (_, 1) if last != "%" => Unit::Au,
        (unit, _) => unit,
    }
}

fn kurtosis(x: &[f64]) -> f64 {
    let n = x.len() as f64;
    if n < 4.0 {
        return 0.0;
    }
    let m = x.iter().sum::<f64>() / n;
    let m2 = x.iter().map(|v| (v - m).powi(2)).sum::<f64>() / n;
    let m4 = x.iter().map(|v| (v - m).powi(4)).sum::<f64>() / n;
    if m2 <= 0.0 { 0.0 } else { m4 / (m2 * m2) }
}

/// Guess the signal type from the data itself (spectral shape and peakedness).
pub fn guess_signal_type_from_data(x: &[f64], fs: f64) -> Guess<SignalType> {
    let finite: Vec<f64> = x.iter().copied().filter(|v| v.is_finite()).collect();
    if finite.len() < 64 || fs <= 0.0 {
        return Guess { value: SignalType::Unknown, confidence: 0.0, reason: "too little data to judge".into() };
    }
    let n = finite.len().min((fs * 60.0) as usize).max(64);
    let seg = &finite[..n];
    let nperseg = (fs * 8.0).round().max(64.0).min(n as f64) as usize;
    let spec = match welch(seg, fs, Window::Hann, nperseg, None, None, Detrend::Constant, Scaling::Density) {
        Ok(s) => s,
        Err(_) => return Guess { value: SignalType::Unknown, confidence: 0.0, reason: "spectrum failed".into() },
    };
    let total = spec.band_power(0.0, fs / 2.0).max(1e-300);
    let frac = |lo: f64, hi: f64| spec.band_power(lo, hi.min(fs / 2.0)) / total;
    let slow = frac(0.0, 0.5);
    let cardiac = frac(0.5, 3.0);
    let qrs = frac(5.0, 40.0);
    let high = frac(40.0, fs / 2.0);
    let k = kurtosis(seg);
    let nonneg = seg.iter().all(|v| *v >= 0.0);
    if fs >= 100.0 && k > 5.0 && qrs > 0.15 {
        return Guess {
            value: SignalType::Ecg,
            confidence: 0.7,
            reason: format!("sharp peaks (kurtosis {k:.1}) and {:.0}% of power in 5–40 Hz", 100.0 * qrs),
        };
    }
    if fs >= 500.0 && high > 0.4 && k < 6.0 {
        return Guess { value: SignalType::Emg, confidence: 0.6, reason: format!("{:.0}% of power above 40 Hz", 100.0 * high) };
    }
    if cardiac > 0.5 && k < 4.0 {
        return Guess {
            value: SignalType::Ppg,
            confidence: 0.55,
            reason: format!("smooth pulses with {:.0}% of power in 0.5–3 Hz", 100.0 * cardiac),
        };
    }
    if fs >= 8000.0 {
        return Guess { value: SignalType::Audio, confidence: 0.6, reason: format!("sampled at {fs:.0} Hz, as sound is") };
    }
    if fs >= 2.0 && slow > 0.9 && nonneg {
        return Guess { value: SignalType::Eda, confidence: 0.5, reason: "very slow, non-negative signal".into() };
    }
    if frac(0.1, 0.7) > 0.6 {
        return Guess { value: SignalType::Respiration, confidence: 0.45, reason: "dominant rhythm between 0.1 and 0.7 Hz".into() };
    }
    Guess { value: SignalType::Unknown, confidence: 0.2, reason: "no clear spectral signature".into() }
}

/// Combined guess for a channel: name first, data second.
pub fn guess_channel_type(ch: &Channel) -> Guess<SignalType> {
    let by_name = guess_signal_type_from_name(&ch.name);
    let by_both = guess_signal_type(&ch.name, ch.unit);
    if by_name != SignalType::Unknown && by_name == by_both {
        return Guess { value: by_name, confidence: 0.9, reason: format!("column name '{}'", ch.name) };
    }
    if by_both != SignalType::Unknown {
        return Guess { value: by_both, confidence: 0.8, reason: format!("its unit {}", ch.unit.symbol()) };
    }
    if ch.unit == Unit::BeatsPerMinute {
        return Guess { value: SignalType::Unknown, confidence: 0.8, reason: "beats per minute: a result, not a raw signal".into() };
    }
    let by_data = guess_signal_type_from_data(&ch.data, ch.fs);
    if !fits_unit(by_data.value, ch.unit) {
        return Guess {
            value: SignalType::Unknown,
            confidence: 0.6,
            reason: format!("measured in {}, which none of the known kinds with such a shape is", ch.unit.symbol()),
        };
    }
    by_data
}

/// Guesses for a whole recording (A5 wizard payload).
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct ImportGuess {
    pub channels: Vec<(String, Guess<SignalType>, Unit)>,
    pub fs: Vec<(String, f64)>,
    pub mains_hz: Option<Guess<f64>>,
}

/// The longest stretch without missing samples.
fn longest_complete(x: &[f64]) -> &[f64] {
    let (mut best, mut start) = (0..0, 0);
    for i in 0..=x.len() {
        if i == x.len() || !x[i].is_finite() {
            if i - start > best.len() {
                best = start..i;
            }
            start = i + 1;
        }
    }
    &x[best]
}

/// Estimate the mains frequency (50 or 60 Hz) from the raw spectra of the wideband channels.
/// A value of 0 means that no hum can be seen.
pub fn guess_mains_hz(rec: &Recording) -> Option<Guess<f64>> {
    let mut best: Option<(f64, f64)> = None;
    let mut looked = false;
    for ch in rec.channels.iter().filter(|c| c.fs >= 130.0).take(8) {
        let x = longest_complete(&ch.data);
        if x.len() < 1024 {
            continue;
        }
        let n = x.len().min((ch.fs * 60.0) as usize);
        let nperseg = ((ch.fs * 4.0).round() as usize).max(256).min(n);
        let Ok(spec) = welch(&x[..n], ch.fs, Window::Hann, nperseg, None, None, Detrend::Constant, Scaling::Density) else { continue };
        looked = true;
        for f0 in [50.0, 60.0] {
            let near = spec.band_power(f0 - 0.5, f0 + 0.5);
            let around = (spec.band_power(f0 - 3.0, f0 - 1.0) + spec.band_power(f0 + 1.0, f0 + 3.0)) / 2.0;
            let ratio = near / around;
            if ratio.is_finite() && best.is_none_or(|b| ratio > b.1) {
                best = Some((f0, ratio));
            }
        }
    }
    match best {
        Some((f0, ratio)) if ratio >= 3.0 => {
            Some(Guess { value: f0, confidence: (ratio / 20.0).min(0.95), reason: format!("peak at {f0:.0} Hz is {ratio:.1}× its surroundings") })
        }
        _ => looked.then(|| Guess { value: 0.0, confidence: 0.3, reason: "none that stands out at 50 or 60 Hz".into() }),
    }
}

pub fn guess_recording(rec: &Recording) -> ImportGuess {
    // one value every second or slower, in several channels: region signals of brain images
    let slow = rec.channels.len() >= 4 && rec.channels.iter().all(|c| c.fs > 0.0 && c.fs <= 1.0);
    // the position of the head, saved beside the regions by realignment programs
    let position = |c: &Channel| words(&c.name).first().is_some_and(|w| w.starts_with("trans") || w.starts_with("rot") || w == "motion");
    let kind = |c: &Channel| {
        if slow && position(c) {
            return Guess {
                value: SignalType::Unknown,
                confidence: 0.8,
                reason: "movement of the head (three shifts in mm, three turns in rad)".into(),
            };
        }
        let g = guess_channel_type(c);
        // the reader knows more than one name tells: `C5` among other electrodes, a heart in the name
        // of a sound file
        if c.signal_type != SignalType::Unknown && g.value != c.signal_type {
            let reason = match c.signal_type {
                SignalType::Eeg => "an electrode among others of a cap",
                SignalType::HeartSound | SignalType::LungSound => "the name of the file",
                _ => "as it was set",
            };
            return Guess { value: c.signal_type, confidence: 0.9, reason: reason.into() };
        }
        if slow && g.confidence < 0.7 {
            let reason = format!("one value every {:.1} s in {} channels, as region signals of fMRI have", 1.0 / c.fs, rec.channels.len());
            return Guess { value: SignalType::Bold, confidence: 0.6, reason };
        }
        g
    };
    ImportGuess {
        channels: rec.channels.iter().map(|c| (c.name.clone(), kind(c), c.unit)).collect(),
        fs: rec.channels.iter().map(|c| (c.name.clone(), c.fs)).collect(),
        mains_hz: guess_mains_hz(rec),
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn names() {
        assert_eq!(guess_signal_type_from_name("ECG_LeadII"), SignalType::Ecg);
        assert_eq!(guess_signal_type_from_name("bvp"), SignalType::Ppg);
        assert_eq!(guess_signal_type_from_name("skin_conductance_uS"), SignalType::Eda);
        assert_eq!(guess_unit_from_name("skin_conductance_uS"), Unit::Microsiemens);
        assert_eq!(guess_unit_from_name("ecg_mV"), Unit::Millivolt);
        for (name, kind) in [
            ("Channel 1", SignalType::Unknown),
            ("Correlation", SignalType::Unknown),
            ("current", SignalType::Unknown),
            ("Precuneus", SignalType::Bold),
            ("EEG Fpz-Cz", SignalType::Eeg),
            ("O2", SignalType::Eeg),
            ("accX", SignalType::Accelerometer),
            ("RR_ms", SignalType::RrIntervals),
            ("S1_D1 HbO", SignalType::Fnirs),
            ("Lung sound", SignalType::LungSound),
            ("Leads", SignalType::Ecg),
            ("Respiration", SignalType::Respiration),
            ("V5", SignalType::Ecg),
            ("SpO2 %", SignalType::OxygenSaturation),
            ("Gaze x", SignalType::Gaze),
            ("Left eye y", SignalType::Gaze),
            ("Pupil size left", SignalType::Pupil),
            ("dZ/dt", SignalType::Impedance),
            ("CO2", SignalType::Capnogram),
            ("Glucose", SignalType::Glucose),
            ("Flow", SignalType::Airflow),
            ("Airflow", SignalType::Respiration),
            ("LFP 3", SignalType::Neural),
            ("Activity counts", SignalType::Activity),
            ("COP ML", SignalType::Force),
            ("Sleep stage", SignalType::SleepStage),
            ("EGG 1", SignalType::Egg),
            ("Fc5.", SignalType::Eeg),
        ] {
            assert_eq!(guess_signal_type_from_name(name), kind, "{name}");
        }
        for (name, unit) in [
            ("Precuneus", Unit::Au),
            ("RR_ms", Unit::Millisecond),
            ("Status", Unit::Au),
            ("acc_x_g", Unit::G),
            ("EDA uS", Unit::Microsiemens),
            ("SpO2 %", Unit::Percent),
            ("Systems", Unit::Au),
        ] {
            assert_eq!(guess_unit_from_name(name), unit, "{name}");
        }
    }

    /// `C5` alone may be the fifth channel of anything; beside `Fc5` and `Cz` it is an electrode.
    #[test]
    fn a_cap_is_recognised_as_a_whole() {
        let make = |names: &[&str]| -> Vec<Channel> {
            names.iter().map(|n| Channel::new(*n, guess_signal_type(n, Unit::Au), Unit::Au, 160.0, vec![0.0; 10])).collect()
        };
        let mut few = make(&["C5..", "C1.."]);
        complete_a_cap(&mut few);
        assert!(few.iter().all(|c| c.signal_type == SignalType::Unknown));
        let mut cap = make(&["Fc5.", "Cz..", "Fp1.", "C5..", "C1..", "P10.", "T9..", "Iz..", "STATUS"]);
        complete_a_cap(&mut cap);
        assert!(cap[..8].iter().all(|c| c.signal_type == SignalType::Eeg) && cap[8].signal_type == SignalType::Unknown);
        assert_eq!(guess_signal_type("Airflow", Unit::LitrePerSecond), SignalType::Airflow);
        assert_eq!(guess_signal_type("x", Unit::DegreePerSecond), SignalType::Gyroscope);
    }

    #[test]
    fn missing_samples_and_silence_give_no_mains() {
        let fs = 250.0;
        let noise = |i: usize| ((i * 7919) % 1013) as f64 / 1013.0;
        let mut x: Vec<f64> = (0..20000).map(noise).collect();
        x[5000..5100].fill(f64::NAN);
        for data in [x, vec![0.0; 20000]] {
            let mut rec = Recording::new("m");
            rec.channels.push(Channel::new("x", SignalType::Unknown, Unit::Au, fs, data));
            assert_eq!(guess_mains_hz(&rec).unwrap().value, 0.0);
        }
    }

    #[test]
    fn slow_channels_together_are_region_signals() {
        let mut rec = Recording::new("m");
        for k in 0..5 {
            let x = (0..200).map(|i| 1000.0 + ((i * 31 + k * 17) % 23) as f64).collect();
            rec.channels.push(Channel::new(format!("region {k}"), SignalType::Unknown, Unit::Au, 0.5, x));
        }
        assert!(guess_recording(&rec).channels.iter().all(|c| c.1.value == SignalType::Bold));
        rec.channels.push(Channel::new("trans_x", SignalType::Unknown, Unit::Au, 0.5, vec![0.01; 200]));
        assert_eq!(guess_recording(&rec).channels[5].1.value, SignalType::Unknown);
    }

    #[test]
    fn mains_detection() {
        let fs = 500.0;
        let x: Vec<f64> =
            (0..20000).map(|i| (2.0 * std::f64::consts::PI * 50.0 * i as f64 / fs).sin() + 0.1 * ((i * 7919) % 13) as f64 / 13.0).collect();
        let mut rec = Recording::new("m");
        rec.channels.push(Channel::new("x", SignalType::Unknown, Unit::Au, fs, x));
        let g = guess_mains_hz(&rec).unwrap();
        assert_eq!(g.value, 50.0);
    }
}
