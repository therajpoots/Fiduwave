//! The rule table: one entry per rule in `docs/RULES.md`.

use crate::{CitationStatus, RuleDef, RuleStatus, Severity};

macro_rules! rule {
    ($id:literal, $name:literal, $sev:expr, $status:expr, $cit:literal, $cs:expr, $applies:literal) => {
        RuleDef { id: $id, name: $name, severity: $sev, status: $status, citation: $cit, citation_status: $cs, applies_to: $applies }
    };
}

use CitationStatus::{Confirmed, None as NoCitation, ToConfirm};
use RuleStatus::Implemented;
use Severity::{Block, Note, Warn};

pub static RULES: &[RuleDef] = &[
    rule!(
        "GEN-001",
        "Filter cutoff below half the sampling rate",
        Block,
        Implemented,
        "Nyquist–Shannon sampling theorem",
        Confirmed,
        "filter.*, baseline.remove"
    ),
    rule!("GEN-002", "Anti-aliasing before downsampling", Block, Implemented, "Nyquist–Shannon sampling theorem", Confirmed, "resample"),
    rule!(
        "GEN-003",
        "Zero-phase doubles the order (≈6 dB at cutoff)",
        Note,
        Implemented,
        "SciPy sosfiltfilt documentation",
        ToConfirm,
        "filter.* (IIR)"
    ),
    rule!(
        "GEN-004",
        "Band-pass of order N is order 2N",
        Note,
        Implemented,
        "SciPy butter documentation",
        ToConfirm,
        "filter.bandpass, filter.bandstop"
    ),
    rule!(
        "GEN-005",
        "High-order or narrow IIR needs second-order sections",
        Warn,
        Implemented,
        "Oppenheim & Schafer, Discrete-Time Signal Processing",
        ToConfirm,
        "filter.* (IIR)"
    ),
    rule!("GEN-006", "Zero-phase filters cannot run live", Block, Implemented, "none", NoCitation, "filter.* in live mode"),
    rule!(
        "GEN-007",
        "Filter continuous data before epoching",
        Warn,
        Implemented,
        "Widmann, Schröger & Maess 2015 (EEG filtering)",
        ToConfirm,
        "filter.* on epoched data"
    ),
    rule!("GEN-008", "Frequency resolution finer than the measured band", Block, Implemented, "none", ToConfirm, "hrv.frequency_domain"),
    rule!(
        "GEN-009",
        "Hilbert phase needs a narrow band",
        Warn,
        Implemented,
        "Boashash 1992 (instantaneous frequency)",
        ToConfirm,
        "transform.hilbert, coupling.phase_sync"
    ),
    rule!("GEN-010", "Mains filter must match the country", Warn, Implemented, "none", NoCitation, "filter.notch"),
    rule!("GEN-011", "Entropy comparable only with equal settings", Note, Implemented, "Richman & Moorman 2000", ToConfirm, "hrv.nonlinear"),
    rule!("GEN-012", "Filtering before Granger causality", Warn, Implemented, "Barnett & Seth 2011", ToConfirm, "coupling.granger"),
    rule!(
        "GEN-013",
        "Multiple-comparison correction",
        Warn,
        Implemented,
        "Benjamini & Hochberg 1995",
        Confirmed,
        "stats.compare, stats.compare_more, stats.anova"
    ),
    rule!(
        "GEN-014",
        "Spectral resolution coarser than the band",
        Block,
        Implemented,
        "none",
        ToConfirm,
        "spectrum.band_powers, timefreq.band_power_over_time"
    ),
    rule!(
        "GEN-015",
        "Interpolating above the original rate adds no information",
        Note,
        Implemented,
        "Nyquist–Shannon sampling theorem",
        Confirmed,
        "math.interpolate"
    ),
    rule!("GEN-016", "Expression produced non-finite values", Block, Implemented, "none", NoCitation, "math.expression, gen.expression"),
    rule!(
        "GEN-017",
        "Taylor polynomial used outside its radius of convergence",
        Warn,
        Implemented,
        "Taylor's theorem with remainder",
        Confirmed,
        "math.taylor"
    ),
    rule!(
        "GEN-018",
        "IIR filter is unstable (pole outside the unit circle)",
        Block,
        Implemented,
        "Oppenheim & Schafer",
        Confirmed,
        "zdomain.transfer_function, zdomain.filter_design"
    ),
    rule!("GEN-019", "Second input must share the sampling rate", Block, Implemented, "none", NoCitation, "two-input blocks"),
    rule!(
        "ECG-001",
        "Narrow QRS filter must not feed morphology",
        Block,
        Implemented,
        "AHA/ACC/HRS 2007 recommendations for ECG standardisation (Kligfield et al.)",
        ToConfirm,
        "ecg.template_beat"
    ),
    rule!(
        "ECG-002",
        "Causal 0.5 Hz high-pass distorts ST",
        Warn,
        Implemented,
        "AHA/ACC/HRS 2007 (Kligfield et al.)",
        ToConfirm,
        "filter.highpass, filter.bandpass on ECG"
    ),
    rule!("ECG-003", "No HRV during AF or frequent ectopy", Block, Implemented, "Task Force ESC/NASPE 1996", ToConfirm, "hrv.*"),
    rule!("ECG-004", "LF needs ≥ 2 min (5 min standard)", Block, Implemented, "Task Force ESC/NASPE 1996", ToConfirm, "hrv.frequency_domain"),
    rule!("ECG-005", "ULF needs ≈ 24 h", Block, Implemented, "Task Force ESC/NASPE 1996", Confirmed, "hrv.frequency_domain"),
    rule!("ECG-006", "SDNN comparable only for equal lengths", Note, Implemented, "Task Force ESC/NASPE 1996", Confirmed, "hrv.time_domain"),
    rule!("ECG-007", "Breathing outside 0.15–0.40 Hz", Warn, Implemented, "none", ToConfirm, "hrv.frequency_domain"),
    rule!("ECG-008", "LF/HF is not sympathovagal balance", Note, Implemented, "Billman 2013, Front Physiol", ToConfirm, "hrv.frequency_domain"),
    rule!("ECG-009", "Low sampling rate adds timing error", Warn, Implemented, "Task Force ESC/NASPE 1996", ToConfirm, "ecg.rpeaks"),
    rule!("ECG-010", "PRV from PPG is not HRV", Warn, Implemented, "none", ToConfirm, "hrv.* on PPG"),
    rule!("ECG-011", "Human bands not for animals", Block, Implemented, "Kazdağlı & Özel 2026 (R23)", ToConfirm, "hrv.frequency_domain"),
    rule!("ECG-012", "Implausible RR intervals", Warn, Implemented, "none", ToConfirm, "hrv.clean"),
    rule!(
        "ECG-013",
        "Corrected beats limit (5% warn, 20% block)",
        Warn,
        Implemented,
        "placeholder thresholds from the catalogue",
        ToConfirm,
        "hrv.*"
    ),
    rule!("ECG-014", "Detector input already narrow-band", Note, Implemented, "none", NoCitation, "ecg.rpeaks"),
    rule!("ECG-015", "Ultra-short recording", Warn, Implemented, "Shaffer & Ginsberg 2017", ToConfirm, "hrv.time_domain, hrv.nonlinear"),
    rule!(
        "ECG-016",
        "RR interpolation rate must exceed 2 × HF upper edge",
        Block,
        Implemented,
        "Nyquist–Shannon sampling theorem",
        Confirmed,
        "hrv.frequency_domain"
    ),
    rule!("ECG-017", "Detector refractory period 200–400 ms", Warn, Implemented, "Pan & Tompkins 1985", Confirmed, "ecg.rpeaks"),
    rule!("ECG-018", "Acceptance rate (50% warn, 20% refuse)", Warn, Implemented, "proposal (F9)", NoCitation, "hrv.*"),
    rule!("ECG-019", "Arbitrary units with amplitude outputs", Note, Implemented, "none", NoCitation, "ecg.template_beat"),
    rule!("ECG-020", "RR series detrended before spectrum", Note, Implemented, "none", NoCitation, "hrv.frequency_domain"),
    rule!("EMG-001", "Surface EMG below 1000 Hz", Warn, Implemented, "SENIAM recommendations", ToConfirm, "emg.*"),
    rule!("EMG-002", "Rectify before low-pass envelope", Block, Implemented, "none", ToConfirm, "emg.rms, emg.onsets"),
    rule!("EMG-003", "Amplitude comparison needs normalisation", Note, Implemented, "CEDE-Check (R22)", ToConfirm, "emg.rms, emg.envelope"),
    rule!("EMG-004", "Notch removes EMG energy", Note, Implemented, "none", NoCitation, "filter.notch on EMG"),
    rule!(
        "EMG-005",
        "Median frequency unreliable in dynamic movement",
        Warn,
        Implemented,
        "Bonato et al. 2001",
        ToConfirm,
        "emg.median_frequency, emg.fatigue (context track 'activity')"
    ),
    rule!("EMG-006", "Trunk EMG: check ECG contamination", Warn, Implemented, "none", ToConfirm, "emg.*"),
    rule!("EMG-007", "Speed along the fibres needs fast sampling", Warn, Implemented, "Farina & Merletti 2004", ToConfirm, "emg.conduction"),
    rule!("EMG-008", "Speed outside what muscle fibres can do", Warn, Implemented, "Farina & Merletti 2004", ToConfirm, "emg.conduction"),
    rule!(
        "EEG-001",
        "ICA needs enough data; rank falls after referencing",
        Warn,
        Implemented,
        "Onton & Makeig 2006 (≈ 20·k² samples)",
        ToConfirm,
        "decomp.ica, decomp.ica_clean, preprocess.rereference"
    ),
    rule!("EEG-002", "Strong high-pass can create false ERP components", Warn, Implemented, "Tanner, Morgan-Short & Luck 2015", ToConfirm, "eeg.erp"),
    rule!("EEG-003", "Scalp gamma may be muscle", Warn, Implemented, "Whitham et al. 2007", ToConfirm, "eeg.band_powers"),
    rule!(
        "EEG-004",
        "Sensor-level connectivity can be volume conduction",
        Warn,
        Implemented,
        "Nolte et al. 2004; Stam et al. 2007",
        ToConfirm,
        "coupling.coherence, coupling.phase_sync, coupling.connectivity"
    ),
    rule!("EEG-005", "PAC amplitude filter must include sidebands", Block, Implemented, "Aru et al. 2015", ToConfirm, "coupling.pac"),
    rule!("EEG-006", "EEG sampled below 2.5 × the highest band", Warn, Implemented, "Nyquist–Shannon sampling theorem", Confirmed, "eeg.band_powers"),
    rule!("EEG-007", "A map from few electrodes is mostly guessed", Warn, Implemented, "Perrin et al. 1989", ToConfirm, "eeg.topography"),
    rule!("EEG-008", "The time of rest must be longer than the wavelets", Warn, Implemented, "Roach & Mathalon 2008", ToConfirm, "eeg.rhythms"),
    rule!("EEG-009", "Component windows are fixed before the analysis", Note, Implemented, "Luck & Gaspelin 2017", ToConfirm, "eeg.components"),
    rule!("EEG-010", "Classification no better than guessing", Warn, Implemented, "Combrisson & Jerbi 2015", ToConfirm, "bci.motor_imagery"),
    rule!(
        "AUD-001",
        "Audio analysis needs an audio sampling rate",
        Block,
        Implemented,
        "Sovijärvi et al. 2000 (CORSA ≥ 4 kHz for lung sounds)",
        ToConfirm,
        "audio.*, lung.*, pcg.*"
    ),
    rule!("AUD-002", "Pitch range must fit the frame length", Warn, Implemented, "de Cheveigné & Kawahara 2002", ToConfirm, "audio.pitch"),
    rule!(
        "NIR-001",
        "MBLL needs two different wavelengths and a plausible DPF",
        Block,
        Implemented,
        "Scholkmann & Wolf 2013 (DPF)",
        ToConfirm,
        "fnirs.mbll"
    ),
    rule!("NIR-002", "Poor scalp coupling (SCI below 0.75)", Warn, Implemented, "Pollonini et al. 2014", ToConfirm, "fnirs.sci"),
    rule!(
        "MRI-001",
        "BOLD band-pass must be below half the volume rate",
        Block,
        Implemented,
        "Nyquist–Shannon sampling theorem",
        Confirmed,
        "fmri.preprocess"
    ),
    rule!(
        "MRI-002",
        "Too few volumes for a stable connectivity estimate",
        Warn,
        Implemented,
        "Birn et al. 2013",
        ToConfirm,
        "fmri.seed_connectivity, coupling.connectivity on BOLD"
    ),
    rule!("PCG-001", "Heart sounds that hardly stand out", Warn, Implemented, "Springer, Tarassenko & Clifford 2016", ToConfirm, "pcg.s1s2"),
    rule!("RSP-001", "Breathing rate outside the detector's band", Warn, Implemented, "none", NoCitation, "resp.breaths"),
    rule!("RSP-002", "Litres need a calibrated flow", Block, Implemented, "none", NoCitation, "resp.volumes, resp.spirometry"),
    rule!("RSP-003", "More air in than out", Warn, Implemented, "none", NoCitation, "resp.volumes"),
    rule!("RSP-004", "Acceptability of a forced breath", Warn, Implemented, "Graham et al. 2019 (ATS and ERS)", Confirmed, "resp.spirometry"),
    rule!("RSP-005", "Oximeter too slow for short falls", Warn, Implemented, "Berry et al. 2012 (AASM)", ToConfirm, "resp.desaturation"),
    rule!("EDA-001", "EDA sampled too slowly for SCR shape", Warn, Implemented, "Boucsein 2012 (≥ 4 Hz; 32 Hz preferred)", ToConfirm, "eda.*"),
    rule!("SPK-001", "Spikes need fast sampling", Block, Implemented, "none", ToConfirm, "spikes.detect"),
    rule!(
        "SPK-002",
        "Spikes closer than a cell can recover",
        Warn,
        Implemented,
        "Hill, Mehta & Kleinfeld 2011",
        ToConfirm,
        "spikes.sort, spikes.train"
    ),
    rule!("SPK-003", "A filtered spike looks like a ripple", Note, Implemented, "Bénar et al. 2010", ToConfirm, "ieeg.ripples"),
    rule!("SPK-004", "Fast oscillations need fast sampling", Warn, Implemented, "Staba et al. 2002", ToConfirm, "ieeg.ripples"),
    rule!("EYE-001", "Saccades need fast sampling", Block, Implemented, "Inchingolo & Spanio 1985", ToConfirm, "eye.saccades"),
    rule!("EYE-002", "Electrodes give volts, not degrees", Note, Implemented, "none", NoCitation, "eye.saccades on EOG"),
    rule!("EYE-003", "A high-pass filter distorts the gaze", Warn, Implemented, "none", ToConfirm, "eye.saccades"),
    rule!("EYE-004", "Too few valid samples of the pupil", Warn, Implemented, "Kret & Sjak-Shie 2019", ToConfirm, "eye.pupil"),
    rule!("MOT-001", "Steps need at least 20 samples a second", Block, Implemented, "none", NoCitation, "motion.steps, motion.gait"),
    rule!("MOT-002", "Tremor band against the sampling rate", Block, Implemented, "Nyquist–Shannon sampling theorem", Confirmed, "motion.tremor"),
    rule!("MOT-003", "Too few strides for the regularity", Warn, Implemented, "Moe-Nilssen & Helbostad 2004", ToConfirm, "motion.gait"),
    rule!("MOT-004", "The sensor at rest does not show one g", Warn, Implemented, "van Hees et al. 2014", ToConfirm, "motion.strength"),
    rule!("MOT-005", "Activity limits belong to one place on the body", Note, Implemented, "Hildebrand et al. 2014", Confirmed, "motion.activity"),
    rule!(
        "MOT-006",
        "Two ways to the height of a jump must agree",
        Warn,
        Implemented,
        "Linthorne 2001; Street et al. 2001",
        ToConfirm,
        "motion.jump"
    ),
    rule!("MOT-007", "Balance needs long recordings of equal length", Warn, Implemented, "Carpenter et al. 2001", ToConfirm, "motion.balance"),
    rule!("BPR-001", "The shape of the pressure wave needs fast sampling", Warn, Implemented, "none", ToConfirm, "bp.waveform"),
    rule!("BPR-002", "The baroreflex needs minutes and enough sequences", Block, Implemented, "Laude et al. 2004", ToConfirm, "bp.baroreflex"),
    rule!("BPR-003", "Stroke volume from impedance is a model", Note, Implemented, "Kubicek et al. 1966", ToConfirm, "icg.beats"),
    rule!("BPR-004", "Pressures that no arm shows", Warn, Implemented, "none", NoCitation, "bp.beats"),
    rule!("BPR-005", "Implausible times of the heart valve", Warn, Implemented, "none", ToConfirm, "icg.beats"),
    rule!("BPR-006", "Cuff pressures rest on fixed shares", Note, Implemented, "Geddes et al. 1982", ToConfirm, "bp.cuff"),
    rule!("SLP-001", "Epochs without a sleep stage", Warn, Implemented, "none", NoCitation, "sleep.night"),
    rule!("SLP-002", "Sleep stages are defined for 30 s", Warn, Implemented, "AASM scoring manual", ToConfirm, "sleep.night"),
    rule!("SLP-003", "Movement counts belong to one device", Note, Implemented, "Cole et al. 1992", ToConfirm, "sleep.wrist"),
    rule!("SLP-004", "A rhythm needs whole periods", Block, Implemented, "Cornelissen 2014", ToConfirm, "rhythm.cosinor"),
    rule!("SLP-005", "Likeness of the days needs five days", Warn, Implemented, "van Someren et al. 1999", ToConfirm, "rhythm.rest_activity"),
    rule!("GLU-001", "Glucose numbers need 14 days with 70% of the data", Warn, Implemented, "Battelino et al. 2019", Confirmed, "glucose.metrics"),
    rule!("GLU-002", "Glucose needs its unit", Block, Implemented, "none", NoCitation, "glucose.metrics"),
    rule!("GLU-003", "The stomach needs half an hour", Warn, Implemented, "Yin & Chen 2013", ToConfirm, "stomach.rhythm"),
    rule!("ML-001", "Same subject in train and test", Block, Implemented, "Brookshire et al. 2024 (R9)", Confirmed, "ml::split_by_subject"),
    rule!("ML-002", "Preprocessing fitted inside the fold", Block, Implemented, "Brookshire et al. 2024 (R9)", Confirmed, "ml::cross_validate"),
    rule!("ML-003", "Accuracy alone for imbalanced classes", Warn, Implemented, "none", ToConfirm, "ml::metrics"),
    rule!("ML-004", "Different device or sampling rate needs revalidation", Warn, Implemented, "none", ToConfirm, "ml::ModelCard"),
];

pub fn find(id: &str) -> Option<&'static RuleDef> {
    RULES.iter().find(|r| r.id == id)
}

pub fn implemented_count() -> usize {
    RULES.iter().filter(|r| r.status == RuleStatus::Implemented).count()
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn ids_are_unique_and_counted() {
        let mut ids: Vec<&str> = RULES.iter().map(|r| r.id).collect();
        ids.sort_unstable();
        ids.dedup();
        assert_eq!(ids.len(), RULES.len());
        assert!(RULES.len() >= 102, "{}", RULES.len());
        assert_eq!(implemented_count(), RULES.len());
    }
}
