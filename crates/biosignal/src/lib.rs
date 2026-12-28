//! Biosignal algorithms for the brain (EEG, fNIRS, fMRI, nerve cells), the eyes, muscles and movement,
//! the heart and the circulation, breath and voice, sleep, skin and metabolism, with synthetic
//! recordings of known truth and detector benchmarking.

pub mod audio;
pub mod bench;
pub mod breath;
pub mod demo;
mod demo_more;
pub mod ecg;
pub mod ecg_more;
pub mod eda;
pub mod eeg;
pub mod eeg_more;
pub mod emg;
pub mod emg_depth;
pub mod emg_more;
pub mod eyes;
pub mod fmri;
pub mod fnirs;
pub mod hrv;
pub mod hrv_more;
pub mod lung;
pub mod metabolic;
pub mod montage;
pub mod motion;
pub mod pcg;
pub mod ppg;
pub mod ppg_more;
pub mod pressure;
pub mod resp;
pub mod sleep;
pub mod spikes;
pub mod synth;

pub use fiduwave_dsp::DspError;

/// Simple deterministic pseudo-random generator (xorshift64*) so that synthetic data and
/// robustness sampling are reproducible without an external crate.
#[derive(Clone, Debug)]
pub struct Rng(u64);

impl Rng {
    pub fn new(seed: u64) -> Self {
        Rng(seed.max(1).wrapping_mul(0x9E3779B97F4A7C15) | 1)
    }

    pub fn next_u64(&mut self) -> u64 {
        let mut x = self.0;
        x ^= x >> 12;
        x ^= x << 25;
        x ^= x >> 27;
        self.0 = x;
        x.wrapping_mul(0x2545F4914F6CDD1D)
    }

    /// Uniform in [0, 1).
    pub fn uniform(&mut self) -> f64 {
        (self.next_u64() >> 11) as f64 / (1u64 << 53) as f64
    }

    /// Standard normal (Box–Muller).
    pub fn normal(&mut self) -> f64 {
        let u1 = self.uniform().max(1e-300);
        let u2 = self.uniform();
        (-2.0 * u1.ln()).sqrt() * (2.0 * std::f64::consts::PI * u2).cos()
    }
}
