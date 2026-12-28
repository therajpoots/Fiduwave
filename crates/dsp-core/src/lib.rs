//! `fiduwave-dsp`: the numerical core.
//!
//! Every public algorithm mirrors a SciPy function closely enough to be compared with a
//! stored fixture (see `reference-tests/`). Signals are `&[f64]`; time is seconds; frequencies are Hz.

pub mod adaptive;
pub mod audio;
pub mod baseline;
pub mod cluster;
pub mod colormap;
pub mod control;
pub mod coupling;
pub mod decomp;
pub mod distributions;
pub mod expr;
pub mod features;
pub mod filtana;
pub mod fir;
pub mod firdesign;
pub mod fit;
pub mod hypothesis;
pub mod iir;
pub mod image;
pub mod integrate;
pub mod interp;
pub mod linalg;
pub mod matrix;
pub mod measure;
pub mod multivariate;
pub mod nonlinear;
pub mod numerics;
pub mod optim;
pub mod peaks;
pub mod psd;
pub mod regression;
pub mod resample;
pub mod smooth;
pub mod spectral;
pub mod stats;
pub mod symbolic;
pub mod sysid;
pub mod tfa;
pub mod transforms;
pub mod waveforms;
pub mod wavelet;
pub mod windows;

pub use rustfft::num_complex::Complex64;

/// Errors raised by the DSP core. They are plain data so that the rule engine can
/// turn them into findings.
#[derive(Debug, Clone, PartialEq)]
pub enum DspError {
    InvalidArgument(String),
    TooShort { needed: usize, got: usize },
}

impl std::error::Error for DspError {}

impl std::fmt::Display for DspError {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        match self {
            DspError::InvalidArgument(s) => write!(f, "{s}"),
            DspError::TooShort { needed, got } => {
                write!(f, "input too short: need more than {needed} samples, got {got}")
            }
        }
    }
}

pub type DspResult<T> = Result<T, DspError>;

/// The order of numbers for sorting and searching: by value, with missing ones (NaN) last. "Equal to
/// everything" would not be an order for NaN, and `sort_by` panics without one.
pub trait ByValue {
    fn by_value(&self, other: &f64) -> std::cmp::Ordering;
}

impl ByValue for f64 {
    fn by_value(&self, other: &f64) -> std::cmp::Ordering {
        self.partial_cmp(other).unwrap_or_else(|| self.is_nan().cmp(&other.is_nan()))
    }
}

/// Numerically careful mean.
pub fn mean(x: &[f64]) -> f64 {
    if x.is_empty() { f64::NAN } else { x.iter().sum::<f64>() / x.len() as f64 }
}

/// Remove the mean (SciPy `detrend(type='constant')`).
pub fn detrend_constant(x: &[f64]) -> Vec<f64> {
    let m = mean(x);
    x.iter().map(|v| v - m).collect()
}

/// Remove a least-squares straight line (SciPy `detrend(type='linear')`).
pub fn detrend_linear(x: &[f64]) -> Vec<f64> {
    let n = x.len();
    if n < 2 {
        return x.to_vec();
    }
    let t_mean = (n as f64 - 1.0) / 2.0;
    let x_mean = mean(x);
    let mut sxy = 0.0;
    let mut sxx = 0.0;
    for (i, v) in x.iter().enumerate() {
        let dt = i as f64 - t_mean;
        sxy += dt * (v - x_mean);
        sxx += dt * dt;
    }
    let slope = if sxx > 0.0 { sxy / sxx } else { 0.0 };
    x.iter().enumerate().map(|(i, v)| v - (x_mean + slope * (i as f64 - t_mean))).collect()
}

/// `sinc(x) = sin(pi x)/(pi x)` as in NumPy.
pub fn sinc(x: f64) -> f64 {
    if x == 0.0 {
        1.0
    } else {
        let px = std::f64::consts::PI * x;
        px.sin() / px
    }
}

/// Modified Bessel function of the first kind, order zero (power series, as NumPy `i0`).
pub fn bessel_i0(x: f64) -> f64 {
    let y = x * x / 4.0;
    let mut term = 1.0;
    let mut sum = 1.0;
    for k in 1..500 {
        term *= y / (k as f64 * k as f64);
        sum += term;
        if term < sum * 1e-17 {
            break;
        }
    }
    sum
}
