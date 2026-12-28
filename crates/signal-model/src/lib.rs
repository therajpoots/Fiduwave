//! Core data model for Fiduwave: recordings, channels, units, events, gaps and the
//! "signal facts" that the validity-rule engine propagates through a pipeline.
//!
//! Everything here is plain data with `serde` support so that provenance records can
//! store exact copies of what was analysed.

use serde::{Deserialize, Serialize};
use std::collections::BTreeMap;

/// The kind of physiological signal a channel holds.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash, Serialize, Deserialize, Default)]
#[serde(rename_all = "snake_case")]
pub enum SignalType {
    Ecg,
    Ppg,
    Eda,
    Emg,
    Eeg,
    Respiration,
    Accelerometer,
    Temperature,
    BloodPressure,
    /// Beat-to-beat intervals rather than samples.
    RrIntervals,
    /// Sound: speech, environmental audio or any microphone recording.
    Audio,
    /// Auscultation of the lungs.
    LungSound,
    /// Phonocardiogram (heart sounds).
    HeartSound,
    /// fNIRS raw intensity, optical density or haemoglobin concentration.
    Fnirs,
    /// fMRI BOLD region time series.
    Bold,
    Eog,
    Gyroscope,
    /// Where the eyes look, from an eye tracker.
    Gaze,
    /// Diameter of the pupil.
    Pupil,
    /// Impedance of the chest or another part of the body, or its slope (dZ/dt).
    Impedance,
    /// Air that flows in and out of the mouth, or its volume.
    Airflow,
    /// Carbon dioxide in the breathed air.
    Capnogram,
    OxygenSaturation,
    Glucose,
    /// Electrodes inside the brain or a nerve: spikes, field potentials, intracranial EEG.
    Neural,
    /// Force plates and grip sensors, and the centre of pressure.
    Force,
    /// Movement counts of a wrist-worn recorder over days.
    Activity,
    /// Stages of sleep as numbers, one for each epoch.
    SleepStage,
    /// Slow waves of the stomach (electrogastrogram).
    Egg,
    #[default]
    Unknown,
}

impl SignalType {
    pub fn as_str(&self) -> &'static str {
        match self {
            SignalType::Ecg => "ecg",
            SignalType::Ppg => "ppg",
            SignalType::Eda => "eda",
            SignalType::Emg => "emg",
            SignalType::Eeg => "eeg",
            SignalType::Respiration => "respiration",
            SignalType::Accelerometer => "accelerometer",
            SignalType::Temperature => "temperature",
            SignalType::BloodPressure => "blood_pressure",
            SignalType::RrIntervals => "rr_intervals",
            SignalType::Audio => "audio",
            SignalType::LungSound => "lung_sound",
            SignalType::HeartSound => "heart_sound",
            SignalType::Fnirs => "fnirs",
            SignalType::Bold => "bold",
            SignalType::Eog => "eog",
            SignalType::Gyroscope => "gyroscope",
            SignalType::Gaze => "gaze",
            SignalType::Pupil => "pupil",
            SignalType::Impedance => "impedance",
            SignalType::Airflow => "airflow",
            SignalType::Capnogram => "capnogram",
            SignalType::OxygenSaturation => "oxygen_saturation",
            SignalType::Glucose => "glucose",
            SignalType::Neural => "neural",
            SignalType::Force => "force",
            SignalType::Activity => "activity",
            SignalType::SleepStage => "sleep_stage",
            SignalType::Egg => "egg",
            SignalType::Unknown => "unknown",
        }
    }

    /// The name for people.
    pub fn name(&self) -> &'static str {
        match self {
            SignalType::Ecg => "ECG",
            SignalType::Ppg => "PPG",
            SignalType::Eda => "EDA",
            SignalType::Emg => "EMG",
            SignalType::Eeg => "EEG",
            SignalType::Eog => "EOG",
            SignalType::Fnirs => "fNIRS",
            SignalType::Bold => "fMRI (BOLD)",
            SignalType::RrIntervals => "RR intervals",
            SignalType::BloodPressure => "blood pressure",
            SignalType::LungSound => "lung sound",
            SignalType::HeartSound => "heart sound",
            SignalType::Pupil => "pupil size",
            SignalType::Capnogram => "CO2 in the breath",
            SignalType::OxygenSaturation => "oxygen saturation",
            SignalType::Neural => "nerve cells",
            SignalType::SleepStage => "sleep stages",
            SignalType::Egg => "stomach (EGG)",
            other => other.as_str(),
        }
    }

    /// In the order of the lists: brain and nerves, muscles and movement, heart and blood, breath and
    /// voice, skin and metabolism.
    pub const ALL: [SignalType; 30] = [
        SignalType::Eeg,
        SignalType::Fnirs,
        SignalType::Bold,
        SignalType::Neural,
        SignalType::Eog,
        SignalType::Gaze,
        SignalType::Pupil,
        SignalType::Emg,
        SignalType::Accelerometer,
        SignalType::Gyroscope,
        SignalType::Force,
        SignalType::Activity,
        SignalType::SleepStage,
        SignalType::Ecg,
        SignalType::RrIntervals,
        SignalType::Ppg,
        SignalType::BloodPressure,
        SignalType::Impedance,
        SignalType::OxygenSaturation,
        SignalType::HeartSound,
        SignalType::Respiration,
        SignalType::Airflow,
        SignalType::Capnogram,
        SignalType::LungSound,
        SignalType::Audio,
        SignalType::Eda,
        SignalType::Temperature,
        SignalType::Glucose,
        SignalType::Egg,
        SignalType::Unknown,
    ];

    pub fn parse(s: &str) -> SignalType {
        match s.trim().to_ascii_lowercase().as_str() {
            "ecg" | "ekg" => SignalType::Ecg,
            "ppg" | "bvp" | "pleth" => SignalType::Ppg,
            "eda" | "gsr" | "sc" | "skin_conductance" => SignalType::Eda,
            "emg" | "semg" => SignalType::Emg,
            "eeg" => SignalType::Eeg,
            "resp" | "respiration" | "breathing" => SignalType::Respiration,
            "acc" | "accel" | "accelerometer" => SignalType::Accelerometer,
            "temp" | "temperature" => SignalType::Temperature,
            "bp" | "abp" | "blood_pressure" => SignalType::BloodPressure,
            "rr" | "rr_intervals" | "ibi" | "nn" => SignalType::RrIntervals,
            "audio" | "sound" | "speech" | "mic" | "microphone" | "voice" => SignalType::Audio,
            "lung" | "lung_sound" | "lungsound" | "breath_sound" | "auscultation" => SignalType::LungSound,
            "pcg" | "heart_sound" | "heartsound" | "phonocardiogram" => SignalType::HeartSound,
            "fnirs" | "nirs" | "hbo" | "hbr" | "od" => SignalType::Fnirs,
            "bold" | "fmri" | "roi" => SignalType::Bold,
            "eog" => SignalType::Eog,
            "gyro" | "gyroscope" => SignalType::Gyroscope,
            "gaze" | "eye" | "eye_position" | "eye_tracking" => SignalType::Gaze,
            "pupil" | "pupil_size" | "pupil_diameter" => SignalType::Pupil,
            "impedance" | "icg" | "bioimpedance" | "dzdt" => SignalType::Impedance,
            "airflow" | "flow" | "spirometry" | "spirogram" => SignalType::Airflow,
            "capnogram" | "co2" | "etco2" | "capnography" => SignalType::Capnogram,
            "oxygen_saturation" | "spo2" | "sao2" => SignalType::OxygenSaturation,
            "glucose" | "cgm" | "blood_glucose" => SignalType::Glucose,
            "neural" | "spikes" | "lfp" | "ieeg" | "ecog" | "seeg" | "extracellular" => SignalType::Neural,
            "force" | "grf" | "cop" | "force_plate" => SignalType::Force,
            "activity" | "counts" | "actigraphy" => SignalType::Activity,
            "sleep_stage" | "sleep" | "stage" | "hypnogram" => SignalType::SleepStage,
            "egg" | "electrogastrogram" | "gastric" => SignalType::Egg,
            _ => SignalType::Unknown,
        }
    }
}

/// Physical unit of a channel. Conversions are only allowed within one dimension.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash, Serialize, Deserialize, Default)]
#[serde(rename_all = "snake_case")]
pub enum Unit {
    Volt,
    Millivolt,
    Microvolt,
    Siemens,
    Microsiemens,
    Second,
    Millisecond,
    Hertz,
    BeatsPerMinute,
    Celsius,
    MmHg,
    G,
    Percent,
    /// Micromolar (haemoglobin concentration changes).
    Micromolar,
    Decibel,
    /// Optical density (dimensionless).
    OpticalDensity,
    Millimetre,
    Centimetre,
    Metre,
    Radian,
    BreathsPerMinute,
    /// Power of a voltage.
    SquareVolt,
    SquareMillivolt,
    SquareMicrovolt,
    /// A thousandth of the acceleration of gravity.
    MilliG,
    MetrePerSecondSquared,
    /// How fast a point moves: lasers, encoders, blood flow.
    MetrePerSecond,
    Degree,
    DegreePerSecond,
    Ohm,
    OhmPerSecond,
    LitrePerSecond,
    Litre,
    Kilopascal,
    /// Glucose in the blood: 18 mg/dL are 1 mmol/L.
    MilligramPerDecilitre,
    MillimolePerLitre,
    Newton,
    /// Movement counts of an activity recorder.
    Count,
    /// Arbitrary / unknown units. Never converted silently.
    #[default]
    Au,
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum Dimension {
    Voltage,
    Conductance,
    Time,
    Frequency,
    Rate,
    Temperature,
    Pressure,
    Acceleration,
    Speed,
    Ratio,
    Concentration,
    Level,
    Length,
    Angle,
    Breathing,
    Power,
    Absorbance,
    AngularSpeed,
    Resistance,
    ResistanceSlope,
    Flow,
    Volume,
    Glucose,
    Force,
    Count,
    Arbitrary,
}

impl Unit {
    /// The units a recording can have; powers only come from analyses.
    pub const ALL: [Unit; 36] = [
        Unit::Au,
        Unit::Volt,
        Unit::Millivolt,
        Unit::Microvolt,
        Unit::Microsiemens,
        Unit::Siemens,
        Unit::Micromolar,
        Unit::OpticalDensity,
        Unit::BeatsPerMinute,
        Unit::BreathsPerMinute,
        Unit::MmHg,
        Unit::Celsius,
        Unit::G,
        Unit::Percent,
        Unit::Second,
        Unit::Millisecond,
        Unit::Hertz,
        Unit::Decibel,
        Unit::Millimetre,
        Unit::Centimetre,
        Unit::Metre,
        Unit::Radian,
        Unit::Degree,
        Unit::DegreePerSecond,
        Unit::MilliG,
        Unit::MetrePerSecondSquared,
        Unit::MetrePerSecond,
        Unit::Newton,
        Unit::Count,
        Unit::Ohm,
        Unit::OhmPerSecond,
        Unit::LitrePerSecond,
        Unit::Litre,
        Unit::Kilopascal,
        Unit::MilligramPerDecilitre,
        Unit::MillimolePerLitre,
    ];

    pub fn symbol(&self) -> &'static str {
        match self {
            Unit::Volt => "V",
            Unit::Millivolt => "mV",
            Unit::Microvolt => "µV",
            Unit::Siemens => "S",
            Unit::Microsiemens => "µS",
            Unit::Second => "s",
            Unit::Millisecond => "ms",
            Unit::Hertz => "Hz",
            Unit::BeatsPerMinute => "bpm",
            Unit::Celsius => "°C",
            Unit::MmHg => "mmHg",
            Unit::G => "g",
            Unit::Percent => "%",
            Unit::Micromolar => "µM",
            Unit::Decibel => "dB",
            Unit::OpticalDensity => "OD",
            Unit::Millimetre => "mm",
            Unit::Centimetre => "cm",
            Unit::Metre => "m",
            Unit::Radian => "rad",
            Unit::BreathsPerMinute => "breaths/min",
            Unit::SquareVolt => "V²",
            Unit::SquareMillivolt => "mV²",
            Unit::SquareMicrovolt => "µV²",
            Unit::MilliG => "mg",
            Unit::MetrePerSecondSquared => "m/s²",
            Unit::MetrePerSecond => "m/s",
            Unit::Degree => "°",
            Unit::DegreePerSecond => "°/s",
            Unit::Ohm => "Ω",
            Unit::OhmPerSecond => "Ω/s",
            Unit::LitrePerSecond => "L/s",
            Unit::Litre => "L",
            Unit::Kilopascal => "kPa",
            Unit::MilligramPerDecilitre => "mg/dL",
            Unit::MillimolePerLitre => "mmol/L",
            Unit::Newton => "N",
            Unit::Count => "counts",
            Unit::Au => "a.u.",
        }
    }

    pub fn parse(s: &str) -> Unit {
        let t = s.trim();
        let lower = t.to_ascii_lowercase();
        match lower.as_str() {
            "v" | "volt" | "volts" => Unit::Volt,
            "mv" | "millivolt" | "millivolts" => Unit::Millivolt,
            "uv" | "µv" | "μv" | "microvolt" | "microvolts" => Unit::Microvolt,
            "s" | "siemens" => Unit::Siemens,
            "us" | "µs" | "μs" | "microsiemens" => Unit::Microsiemens,
            "sec" | "second" | "seconds" => Unit::Second,
            "ms" | "millisecond" | "milliseconds" => Unit::Millisecond,
            "hz" => Unit::Hertz,
            "bpm" => Unit::BeatsPerMinute,
            "c" | "°c" | "celsius" | "degc" => Unit::Celsius,
            "mmhg" => Unit::MmHg,
            "g" => Unit::G,
            "%" | "percent" => Unit::Percent,
            "um" | "µm" | "μm" | "micromolar" | "umol/l" | "µmol/l" => Unit::Micromolar,
            "db" | "dbfs" => Unit::Decibel,
            "od" => Unit::OpticalDensity,
            "mm" | "millimetre" | "millimeter" => Unit::Millimetre,
            "cm" | "centimetre" | "centimeter" => Unit::Centimetre,
            "m" | "metre" | "meter" | "metres" | "meters" => Unit::Metre,
            "m/s" | "metres/s" | "meters/s" => Unit::MetrePerSecond,
            "rad" => Unit::Radian,
            "breaths/min" | "breaths per minute" | "brpm" => Unit::BreathsPerMinute,
            "v²" | "v^2" | "v2" => Unit::SquareVolt,
            "mv²" | "mv^2" | "mv2" => Unit::SquareMillivolt,
            "µv²" | "μv²" | "uv^2" | "µv^2" | "μv^2" | "uv2" => Unit::SquareMicrovolt,
            "mg" | "milli-g" => Unit::MilliG,
            "m/s²" | "m/s^2" | "m/s2" | "ms-2" | "m s-2" => Unit::MetrePerSecondSquared,
            "°" | "deg" | "degree" | "degrees" => Unit::Degree,
            "°/s" | "deg/s" | "dps" | "degrees/s" => Unit::DegreePerSecond,
            "Ω" | "ω" | "ohm" | "ohms" => Unit::Ohm,
            "Ω/s" | "ω/s" | "ohm/s" | "ohms/s" => Unit::OhmPerSecond,
            "l/s" => Unit::LitrePerSecond,
            "l" | "litre" | "litres" | "liter" | "liters" => Unit::Litre,
            "kpa" => Unit::Kilopascal,
            "mg/dl" => Unit::MilligramPerDecilitre,
            "mmol/l" => Unit::MillimolePerLitre,
            "n" | "newton" | "newtons" => Unit::Newton,
            "count" | "counts" => Unit::Count,
            _ => Unit::Au,
        }
    }

    pub fn dimension(&self) -> Dimension {
        match self {
            Unit::Volt | Unit::Millivolt | Unit::Microvolt => Dimension::Voltage,
            Unit::Siemens | Unit::Microsiemens => Dimension::Conductance,
            Unit::Second | Unit::Millisecond => Dimension::Time,
            Unit::Hertz => Dimension::Frequency,
            Unit::BeatsPerMinute => Dimension::Rate,
            Unit::Celsius => Dimension::Temperature,
            Unit::MmHg | Unit::Kilopascal => Dimension::Pressure,
            Unit::G | Unit::MilliG | Unit::MetrePerSecondSquared => Dimension::Acceleration,
            Unit::Percent => Dimension::Ratio,
            Unit::Micromolar => Dimension::Concentration,
            Unit::Decibel => Dimension::Level,
            Unit::OpticalDensity => Dimension::Absorbance,
            Unit::Millimetre | Unit::Centimetre | Unit::Metre => Dimension::Length,
            Unit::MetrePerSecond => Dimension::Speed,
            Unit::Radian | Unit::Degree => Dimension::Angle,
            Unit::DegreePerSecond => Dimension::AngularSpeed,
            Unit::Ohm => Dimension::Resistance,
            Unit::OhmPerSecond => Dimension::ResistanceSlope,
            Unit::LitrePerSecond => Dimension::Flow,
            Unit::Litre => Dimension::Volume,
            Unit::MilligramPerDecilitre | Unit::MillimolePerLitre => Dimension::Glucose,
            Unit::Newton => Dimension::Force,
            Unit::Count => Dimension::Count,
            Unit::BreathsPerMinute => Dimension::Breathing,
            Unit::SquareVolt | Unit::SquareMillivolt | Unit::SquareMicrovolt => Dimension::Power,
            Unit::Au => Dimension::Arbitrary,
        }
    }

    /// The unit of a power of this signal; arbitrary when there is no name for it.
    pub fn squared(&self) -> Unit {
        match self {
            Unit::Volt => Unit::SquareVolt,
            Unit::Millivolt => Unit::SquareMillivolt,
            Unit::Microvolt => Unit::SquareMicrovolt,
            _ => Unit::Au,
        }
    }

    /// Decimal exponent relative to the base unit of the dimension (V, S, s, Hz, ...).
    fn exponent(&self) -> i32 {
        match self {
            Unit::Millivolt | Unit::Millisecond | Unit::MilliG | Unit::Millimetre => -3,
            Unit::Centimetre => -2,
            Unit::Microvolt | Unit::Microsiemens | Unit::SquareMillivolt => -6,
            Unit::SquareMicrovolt => -12,
            _ => 0,
        }
    }

    /// What is left of the way to the base unit besides powers of ten.
    fn odd_factor(&self) -> f64 {
        match self {
            // the standard gravity
            Unit::MetrePerSecondSquared => 1.0 / 9.80665,
            Unit::Degree => std::f64::consts::PI / 180.0,
            Unit::Kilopascal => 7.500_616_827,
            // the molar mass of glucose is 180.156 g
            Unit::MillimolePerLitre => 18.0156,
            _ => 1.0,
        }
    }

    /// Factor that converts a value in `self` to a value in `to`.
    /// Returns `None` when the dimensions differ or either side is arbitrary.
    pub fn conversion_factor(&self, to: Unit) -> Option<f64> {
        if *self == to {
            return Some(1.0);
        }
        if self.dimension() != to.dimension() || self.dimension() == Dimension::Arbitrary {
            return None;
        }
        Some(10f64.powi(self.exponent() - to.exponent()) * (self.odd_factor() / to.odd_factor()))
    }
}

/// Species matters for HRV bands (rule ECG-011).
#[derive(Debug, Clone, Copy, PartialEq, Eq, Serialize, Deserialize, Default)]
#[serde(rename_all = "snake_case")]
pub enum Species {
    #[default]
    Human,
    Rat,
    Mouse,
    Dog,
    Pig,
    Other,
}

/// Where an event came from, so later analysis can tell a human label from a detector.
#[derive(Debug, Clone, PartialEq, Eq, Serialize, Deserialize)]
#[serde(rename_all = "snake_case")]
pub enum EventSource {
    File,
    Manual,
    Detector(String),
}

#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct Event {
    pub time_s: f64,
    pub label: String,
    #[serde(default)]
    pub duration_s: Option<f64>,
    #[serde(default)]
    pub channel: Option<usize>,
    pub source: EventSource,
}

#[derive(Debug, Clone, Copy, PartialEq, Eq, Serialize, Deserialize)]
#[serde(rename_all = "snake_case")]
pub enum GapReason {
    DroppedSamples,
    DuplicateTimestamps,
    NonFinite,
    Flatline,
    DeviceOffBody,
    Unknown,
}

impl GapReason {
    pub fn words(&self) -> &'static str {
        match self {
            GapReason::DroppedSamples => "samples were not recorded",
            GapReason::DuplicateTimestamps => "the same time stands there twice",
            GapReason::NonFinite => "the file holds no number there",
            GapReason::Flatline => "the signal does not move",
            GapReason::DeviceOffBody => "the device was not on the body",
            GapReason::Unknown => "for an unknown reason",
        }
    }
}

/// A stretch of missing or unusable data (A7, C9, C10).
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct Gap {
    pub start_s: f64,
    pub end_s: f64,
    pub reason: GapReason,
    /// `true` when the samples were filled by interpolation; such samples stay marked forever.
    pub filled: bool,
}

#[derive(Debug, Clone, PartialEq, Serialize, Deserialize, Default)]
pub struct Metadata {
    pub subject: Option<String>,
    pub session: Option<String>,
    pub device: Option<String>,
    #[serde(default)]
    pub species: Species,
    /// Mains frequency of the country where the data was recorded, if known.
    pub mains_hz: Option<f64>,
    /// Free text such as "chest", "forearm", "Lead II".
    pub electrode_site: Option<String>,
    /// Filters already applied by the hardware or vendor software.
    #[serde(default)]
    pub filters_applied: Vec<String>,
    /// Recording context (activity, posture), one label per entry, for D8/D9.
    #[serde(default)]
    pub context: BTreeMap<String, String>,
    pub notes: Option<String>,
}

#[derive(Debug, Clone, PartialEq, Eq, Serialize, Deserialize)]
pub struct SourceFile {
    pub path: String,
    pub bytes: u64,
    /// BLAKE3 hex digest of the original file, or of all its files one after the other. Raw files are
    /// never modified (A8).
    pub blake3: String,
    pub format: String,
    /// Other files that belong to the recording and stand beside the first one, such as the samples of a
    /// header.
    #[serde(default, skip_serializing_if = "Vec::is_empty")]
    pub also: Vec<String>,
}

/// What kind of data a pipeline value holds.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash, Serialize, Deserialize, Default)]
#[serde(rename_all = "snake_case")]
pub enum DataKind {
    #[default]
    Samples,
    Peaks,
    RrIntervals,
    Spectrum,
    Scalars,
    Segments,
    /// Several sampled channels at one rate (components, bands, regions).
    Multi,
    /// A two-dimensional array: spectrogram, scalogram, connectivity, image, table.
    Matrix,
    /// A filter design (coefficients) rather than data.
    Filter,
    /// Accepts anything (source/generator blocks that ignore their input).
    Any,
}

impl DataKind {
    /// The kind in a sentence: "this step needs beats or peaks".
    pub fn words(&self) -> &'static str {
        match self {
            DataKind::Samples => "a signal",
            DataKind::Peaks => "beats or peaks",
            DataKind::RrIntervals => "heartbeat intervals",
            DataKind::Spectrum => "a spectrum",
            DataKind::Scalars => "numbers",
            DataKind::Multi => "several channels",
            DataKind::Matrix => "a map or an image",
            DataKind::Filter => "a filter",
            DataKind::Segments | DataKind::Any => "any result",
        }
    }

    pub fn label(&self) -> &'static str {
        match self {
            DataKind::Samples => "signal",
            DataKind::Peaks => "peaks",
            DataKind::RrIntervals => "RR intervals",
            DataKind::Spectrum => "spectrum",
            DataKind::Scalars => "numbers",
            DataKind::Segments => "segments",
            DataKind::Multi => "channels",
            DataKind::Matrix => "matrix",
            DataKind::Filter => "filter",
            DataKind::Any => "any",
        }
    }
}

/// Estimated heart rhythm of an RR series.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Serialize, Deserialize, Default)]
#[serde(rename_all = "snake_case")]
pub enum Rhythm {
    #[default]
    Unknown,
    Sinus,
    AtrialFibrillationSuspected,
    FrequentEctopy,
}

/// Everything the rule engine knows about a signal at a point in the pipeline.
/// Blocks update it through their `guarantees`.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize, Default)]
pub struct SignalFacts {
    pub signal_type: SignalType,
    pub kind: DataKind,
    pub unit: Unit,
    pub fs: f64,
    pub duration_s: f64,
    /// Current passband `(low, high)`; `None` means unfiltered / unknown.
    pub band: Option<(f64, f64)>,
    pub zero_phase: bool,
    pub rectified: bool,
    /// A low-pass suitable for downsampling to this rate has been applied.
    pub antialiased_to: Option<f64>,
    pub notch_hz: Vec<f64>,
    pub epoched: bool,
    pub rhythm: Rhythm,
    pub corrected_beats_pct: Option<f64>,
    pub kept_pct: Option<f64>,
    pub n_intervals: Option<usize>,
    pub breathing_hz: Option<f64>,
    pub mains_estimate_hz: Option<f64>,
    pub species: Species,
    pub live: bool,
}

impl SignalFacts {
    pub fn nyquist(&self) -> f64 {
        self.fs / 2.0
    }
}

#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct Channel {
    pub name: String,
    pub signal_type: SignalType,
    pub unit: Unit,
    /// Sampling rate in Hz.
    pub fs: f64,
    /// Time of the first sample relative to the recording start.
    pub start_s: f64,
    pub data: Vec<f64>,
}

impl Channel {
    pub fn new(name: impl Into<String>, signal_type: SignalType, unit: Unit, fs: f64, data: Vec<f64>) -> Self {
        Channel { name: name.into(), signal_type, unit, fs, start_s: 0.0, data }
    }

    pub fn len(&self) -> usize {
        self.data.len()
    }

    pub fn is_empty(&self) -> bool {
        self.data.is_empty()
    }

    pub fn duration_s(&self) -> f64 {
        if self.fs > 0.0 { self.data.len() as f64 / self.fs } else { 0.0 }
    }

    pub fn time_of(&self, index: usize) -> f64 {
        self.start_s + index as f64 / self.fs
    }

    pub fn index_of(&self, time_s: f64) -> usize {
        let i = ((time_s - self.start_s) * self.fs).round();
        if i < 0.0 { 0 } else { (i as usize).min(self.data.len().saturating_sub(1)) }
    }

    /// Convert the channel to another unit. Fails for incompatible dimensions.
    pub fn convert_unit(&mut self, to: Unit) -> Result<(), String> {
        let factor = self.unit.conversion_factor(to).ok_or_else(|| format!("cannot convert {} to {}", self.unit.symbol(), to.symbol()))?;
        if factor != 1.0 {
            for v in &mut self.data {
                *v *= factor;
            }
        }
        self.unit = to;
        Ok(())
    }

    /// The times between heartbeats, one after the other, as a chest strap or a watch gives them. The
    /// rate is the mean number of beats in a second, so that the list is as long as the recording was.
    pub fn from_intervals(name: impl Into<String>, intervals_ms: Vec<f64>) -> Channel {
        let seconds = intervals_ms.iter().filter(|v| v.is_finite()).sum::<f64>() / 1000.0;
        let rate = if seconds > 0.0 { intervals_ms.len() as f64 / seconds } else { 1.0 };
        Channel::new(name, SignalType::RrIntervals, Unit::Millisecond, rate, intervals_ms)
    }

    /// Is this a list of times between heartbeats, and not a curve that was sampled at a fixed rate? The
    /// numbers of such a list add up to its length.
    pub fn is_intervals(&self) -> bool {
        let Some(k) = self.unit.conversion_factor(Unit::Second).filter(|_| self.signal_type == SignalType::RrIntervals && self.len() > 1) else {
            return false;
        };
        let sum = k * self.data.iter().filter(|v| v.is_finite()).sum::<f64>();
        (sum - self.duration_s()).abs() < 0.03 * self.duration_s()
    }

    /// Facts for the rule engine at the start of a pipeline.
    pub fn facts(&self, metadata: &Metadata) -> SignalFacts {
        SignalFacts {
            signal_type: self.signal_type,
            kind: if self.is_intervals() { DataKind::RrIntervals } else { DataKind::Samples },
            unit: self.unit,
            fs: self.fs,
            duration_s: self.duration_s(),
            species: metadata.species,
            ..Default::default()
        }
    }

    /// Copy of a time slice `[start_s, end_s)`.
    pub fn slice(&self, start_s: f64, end_s: f64) -> Channel {
        let a = self.index_of(start_s);
        let b = ((end_s - self.start_s) * self.fs).round().max(0.0) as usize;
        let b = b.min(self.data.len());
        let a = a.min(b);
        Channel {
            name: self.name.clone(),
            signal_type: self.signal_type,
            unit: self.unit,
            fs: self.fs,
            start_s: self.start_s + a as f64 / self.fs,
            data: self.data[a..b].to_vec(),
        }
    }
}

/// A per-window quality strip (C1). `scores` are in 0..=1; `labels` are fixed words.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize, Default)]
pub struct QualityStrip {
    pub window_s: f64,
    pub scores: Vec<f64>,
    pub labels: Vec<QualityLabel>,
}

#[derive(Debug, Clone, Copy, PartialEq, Eq, Serialize, Deserialize)]
#[serde(rename_all = "snake_case")]
pub enum QualityLabel {
    Good,
    Fair,
    Poor,
    Missing,
}

impl QualityLabel {
    pub fn as_str(&self) -> &'static str {
        match self {
            QualityLabel::Good => "good",
            QualityLabel::Fair => "fair",
            QualityLabel::Poor => "poor",
            QualityLabel::Missing => "missing",
        }
    }
}

impl QualityStrip {
    /// Fraction of windows at or above `Fair`, in percent (C2).
    pub fn kept_percent(&self) -> f64 {
        if self.labels.is_empty() {
            return 100.0;
        }
        let kept = self.labels.iter().filter(|l| matches!(l, QualityLabel::Good | QualityLabel::Fair)).count();
        100.0 * kept as f64 / self.labels.len() as f64
    }
}

/// A small 2-D image attached to a recording (an MRI slice preview, a k-space magnitude).
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize, Default)]
pub struct ImagePreview {
    pub name: String,
    pub rows: usize,
    pub cols: usize,
    /// Row-major values.
    pub data: Vec<f64>,
}

#[derive(Debug, Clone, PartialEq, Serialize, Deserialize, Default)]
pub struct Recording {
    pub id: String,
    pub source: Option<SourceFile>,
    pub channels: Vec<Channel>,
    #[serde(default)]
    pub events: Vec<Event>,
    #[serde(default)]
    pub gaps: Vec<Gap>,
    #[serde(default)]
    pub metadata: Metadata,
    #[serde(default)]
    pub images: Vec<ImagePreview>,
}

impl Recording {
    pub fn new(id: impl Into<String>) -> Self {
        Recording { id: id.into(), ..Default::default() }
    }

    pub fn channel(&self, name: &str) -> Option<&Channel> {
        self.channels.iter().find(|c| c.name == name)
    }

    pub fn channel_mut(&mut self, name: &str) -> Option<&mut Channel> {
        self.channels.iter_mut().find(|c| c.name == name)
    }

    /// First channel of a given type.
    pub fn channel_of_type(&self, t: SignalType) -> Option<&Channel> {
        self.channels.iter().find(|c| c.signal_type == t)
    }

    pub fn duration_s(&self) -> f64 {
        self.channels.iter().map(|c| c.start_s + c.duration_s()).fold(0.0, f64::max)
    }

    /// Events whose label marks an atrial-fibrillation rhythm (WFDB "(AFIB" etc.).
    pub fn af_intervals(&self) -> Vec<(f64, f64)> {
        let mut out = Vec::new();
        for e in &self.events {
            let l = e.label.to_ascii_uppercase();
            if l.contains("AFIB") || l.contains("AFL") || l == "AF" {
                let end = e.duration_s.map(|d| e.time_s + d).unwrap_or(f64::INFINITY);
                out.push((e.time_s, end));
            }
        }
        out
    }
}

/// A block parameter value as written in a pipeline file.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
#[serde(untagged)]
pub enum ParamValue {
    Bool(bool),
    Int(i64),
    Float(f64),
    Str(String),
}

impl ParamValue {
    pub fn as_f64(&self) -> Option<f64> {
        match self {
            ParamValue::Float(v) => Some(*v),
            ParamValue::Int(v) => Some(*v as f64),
            ParamValue::Bool(b) => Some(if *b { 1.0 } else { 0.0 }),
            ParamValue::Str(s) => s.parse().ok(),
        }
    }

    pub fn as_i64(&self) -> Option<i64> {
        match self {
            ParamValue::Int(v) => Some(*v),
            ParamValue::Float(v) => Some(v.round() as i64),
            ParamValue::Bool(b) => Some(i64::from(*b)),
            ParamValue::Str(s) => s.parse().ok(),
        }
    }

    pub fn as_bool(&self) -> Option<bool> {
        match self {
            ParamValue::Bool(b) => Some(*b),
            ParamValue::Int(v) => Some(*v != 0),
            ParamValue::Float(v) => Some(*v != 0.0),
            ParamValue::Str(s) => match s.to_ascii_lowercase().as_str() {
                "true" | "yes" | "on" => Some(true),
                "false" | "no" | "off" => Some(false),
                _ => None,
            },
        }
    }

    pub fn as_str(&self) -> Option<&str> {
        match self {
            ParamValue::Str(s) => Some(s),
            _ => None,
        }
    }

    /// Display form used in help sentences and reports.
    pub fn display(&self) -> String {
        match self {
            ParamValue::Bool(b) => {
                if *b {
                    "on".into()
                } else {
                    "off".into()
                }
            }
            ParamValue::Int(v) => v.to_string(),
            ParamValue::Float(v) => {
                if (v - v.round()).abs() < 1e-9 && v.abs() < 1e12 {
                    format!("{}", v.round() as i64)
                } else {
                    let s = format!("{v:.4}");
                    s.trim_end_matches('0').trim_end_matches('.').to_string()
                }
            }
            ParamValue::Str(s) => s.clone(),
        }
    }

    /// Python literal form (E2).
    pub fn python(&self) -> String {
        match self {
            ParamValue::Bool(b) => {
                if *b {
                    "True".into()
                } else {
                    "False".into()
                }
            }
            ParamValue::Int(v) => v.to_string(),
            ParamValue::Float(v) => format!("{v:?}"),
            ParamValue::Str(s) => format!("{s:?}"),
        }
    }
}

impl From<f64> for ParamValue {
    fn from(v: f64) -> Self {
        ParamValue::Float(v)
    }
}
impl From<i64> for ParamValue {
    fn from(v: i64) -> Self {
        ParamValue::Int(v)
    }
}
impl From<bool> for ParamValue {
    fn from(v: bool) -> Self {
        ParamValue::Bool(v)
    }
}
impl From<&str> for ParamValue {
    fn from(v: &str) -> Self {
        ParamValue::Str(v.to_string())
    }
}

/// Resolved parameters of one step.
pub type Params = BTreeMap<String, ParamValue>;

/// Typed access with defaults.
pub trait ParamsExt {
    fn f64_or(&self, key: &str, default: f64) -> f64;
    fn usize_or(&self, key: &str, default: usize) -> usize;
    fn bool_or(&self, key: &str, default: bool) -> bool;
    fn str_or<'a>(&'a self, key: &str, default: &'a str) -> &'a str;
}

impl ParamsExt for Params {
    fn f64_or(&self, key: &str, default: f64) -> f64 {
        self.get(key).and_then(|v| v.as_f64()).unwrap_or(default)
    }
    fn usize_or(&self, key: &str, default: usize) -> usize {
        self.get(key).and_then(|v| v.as_i64()).map(|v| v.max(0) as usize).unwrap_or(default)
    }
    fn bool_or(&self, key: &str, default: bool) -> bool {
        self.get(key).and_then(|v| v.as_bool()).unwrap_or(default)
    }
    fn str_or<'a>(&'a self, key: &str, default: &'a str) -> &'a str {
        self.get(key).and_then(|v| v.as_str()).unwrap_or(default)
    }
}

/// Basic descriptive statistics used all over the engine.
pub fn mean(x: &[f64]) -> f64 {
    if x.is_empty() { f64::NAN } else { x.iter().sum::<f64>() / x.len() as f64 }
}

/// Sample standard deviation (ddof = 1).
pub fn std_sample(x: &[f64]) -> f64 {
    if x.len() < 2 {
        return f64::NAN;
    }
    let m = mean(x);
    (x.iter().map(|v| (v - m) * (v - m)).sum::<f64>() / (x.len() as f64 - 1.0)).sqrt()
}

/// Population standard deviation (ddof = 0).
pub fn std_population(x: &[f64]) -> f64 {
    if x.is_empty() {
        return f64::NAN;
    }
    let m = mean(x);
    (x.iter().map(|v| (v - m) * (v - m)).sum::<f64>() / x.len() as f64).sqrt()
}

pub fn median(x: &[f64]) -> f64 {
    if x.is_empty() {
        return f64::NAN;
    }
    let mut v: Vec<f64> = x.iter().copied().filter(|a| a.is_finite()).collect();
    if v.is_empty() {
        return f64::NAN;
    }
    v.sort_by(|a, b| a.total_cmp(b));
    let n = v.len();
    if n % 2 == 1 { v[n / 2] } else { 0.5 * (v[n / 2 - 1] + v[n / 2]) }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn unit_conversion_is_dimension_safe() {
        assert_eq!(Unit::Millivolt.conversion_factor(Unit::Microvolt), Some(1000.0));
        assert_eq!(Unit::Volt.conversion_factor(Unit::Millivolt), Some(1000.0));
        assert_eq!(Unit::Microsiemens.conversion_factor(Unit::Siemens), Some(1e-6));
        assert_eq!(Unit::Millivolt.conversion_factor(Unit::Microsiemens), None);
        // the square of a thousand, and no way from an absorbance to a percentage
        assert!((Unit::Millivolt.squared().conversion_factor(Unit::Microvolt.squared()).unwrap() - 1e6).abs() < 1e-3);
        assert_eq!(Unit::OpticalDensity.conversion_factor(Unit::Percent), None);
        assert_eq!(Unit::BreathsPerMinute.conversion_factor(Unit::BeatsPerMinute), None);
        for u in [Unit::SquareVolt, Unit::SquareMillivolt, Unit::SquareMicrovolt, Unit::BreathsPerMinute] {
            assert_eq!(Unit::parse(u.symbol()), u);
        }
        assert_eq!(Unit::Au.conversion_factor(Unit::Volt), None);
        let near = |from: Unit, to: Unit, value: f64| (from.conversion_factor(to).unwrap() - value).abs() < 1e-6 * value;
        assert!(near(Unit::MetrePerSecondSquared, Unit::G, 0.101_971_621));
        assert!(near(Unit::MetrePerSecondSquared, Unit::MilliG, 101.971_621));
        assert!(near(Unit::Radian, Unit::Degree, 57.295_779_5));
        assert!(near(Unit::MillimolePerLitre, Unit::MilligramPerDecilitre, 18.0156));
        assert!(near(Unit::Kilopascal, Unit::MmHg, 7.500_616_8));
    }

    /// Names and symbols lead back to the same thing, and no entry of the lists is missing.
    #[test]
    fn types_and_units_can_be_read_back() {
        for t in SignalType::ALL {
            assert_eq!(SignalType::parse(t.as_str()), t);
        }
        for u in Unit::ALL.into_iter().filter(|u| *u != Unit::Au) {
            // "S" is a siemens and "s" a second, but both are read as siemens
            if u != Unit::Second {
                assert_eq!(Unit::parse(u.symbol()), u, "{}", u.symbol());
            }
        }
    }

    #[test]
    fn channel_slice_and_time() {
        let c = Channel::new("x", SignalType::Ecg, Unit::Millivolt, 100.0, (0..1000).map(|i| i as f64).collect());
        assert_eq!(c.duration_s(), 10.0);
        let s = c.slice(2.0, 4.0);
        assert_eq!(s.len(), 200);
        assert_eq!(s.data[0], 200.0);
        assert_eq!(s.start_s, 2.0);
    }

    #[test]
    fn stats() {
        let x = [2.0, 4.0, 4.0, 4.0, 5.0, 5.0, 7.0, 9.0];
        assert!((mean(&x) - 5.0).abs() < 1e-12);
        assert!((std_population(&x) - 2.0).abs() < 1e-12);
        assert!((std_sample(&x) - 2.138089935299395).abs() < 1e-12);
        assert_eq!(median(&[3.0, 1.0, 2.0]), 2.0);
        assert_eq!(median(&[4.0, 1.0, 2.0, 3.0]), 2.5);
    }

    #[test]
    fn quality_strip_kept_percent() {
        let q = QualityStrip {
            window_s: 5.0,
            scores: vec![0.9, 0.6, 0.2, 0.0],
            labels: vec![QualityLabel::Good, QualityLabel::Fair, QualityLabel::Poor, QualityLabel::Missing],
        };
        assert_eq!(q.kept_percent(), 50.0);
    }
}
