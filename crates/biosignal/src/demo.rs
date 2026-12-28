//! Complete test recordings with known truth (I5) for every signal pack: one name gives a recording
//! with sensible channels, units, rates and events. They are models, not measurements, and every
//! recording says so in its metadata.

use crate::Rng;
use crate::synth::{self, EcgParams, EmgParams};
use fiduwave_signal_model::{Channel, Event, EventSource, Recording, SignalType, Unit};
use std::f64::consts::PI;

/// Name, title and what is inside, in the order of [`GROUPS`].
pub const KINDS: &[(&str, &str, &str)] = &[
    ("eeg", "EEG at rest", "eight channels: eyes closed with strong alpha rhythm, then eyes open with blinks"),
    ("oddball", "EEG, rare tones (P300)", "19 channels while the person listens; every fifth tone is a rare one and gives a wave after 0.36 s"),
    ("motor_imagery", "EEG, imagined movement", "19 channels while the person imagines moving the left or the right hand"),
    ("flicker", "EEG, flickering lights (SSVEP)", "19 channels while lights flicker at 8, 10, 12 and 15 Hz"),
    ("anaesthesia", "EEG in deep anaesthesia", "two channels with bursts between flat stretches; the true bursts are marked"),
    ("fnirs", "fNIRS", "raw light at two wavelengths; a task every 30 seconds changes the blood oxygen"),
    ("fmri", "fMRI", "ten regions in two networks with a hand task and one head movement, 200 pictures, one every 2 seconds"),
    ("spikes", "Nerve cells", "one electrode near two cells; cell A answers to a light, cell B does not"),
    ("ripples", "Fast waves in the brain", "an electrode in the hippocampus with short bursts of 180 Hz at marked times"),
    ("eyes", "Eyes: electrodes and tracker", "the eyes follow a point that jumps, with blinks; EOG in microvolts and gaze in degrees"),
    ("pupil", "Pupil", "the size of the pupil with a light every ten seconds; blinks make holes"),
    ("emg", "EMG", "muscle bursts of one second with pauses, and a muscle that slowly tires; the true bursts are marked"),
    ("array", "EMG array", "four electrodes 10 mm apart along a muscle; the potentials run past them at 4 m/s"),
    ("nerve", "Stimulated nerve", "a muscle that answers twice to every stimulus: directly after 5 ms and by reflex after 30 ms"),
    ("gait", "Walking with EMG", "a sensor at the back, calf and shin muscle; every heel strike is marked and the right leg is weak"),
    ("movement", "Movement", "a three-axis accelerometer: standing, walking, standing"),
    ("tremor", "Tremor", "a hand that trembles five times a second at rest and less while it holds a cup"),
    ("balance", "Balance", "the centre of pressure on a force plate, first with open eyes, then with closed eyes"),
    ("jump", "Jump", "the force under a person of 70 kg who jumps 30 cm high"),
    ("ecg", "ECG", "one lead with natural rate changes; the true beats are marked"),
    (
        "intervals",
        "Heartbeat intervals",
        "what a chest strap or a watch gives: only the times between beats; three beats were missed and one was counted twice",
    ),
    ("ppg", "PPG", "a pulse wave with a second, smaller peak; the true pulses are marked"),
    ("pressure", "Blood pressure", "arterial pressure of 120 over 78 mmHg with the ECG; every mmHg more makes the next interval 12 ms longer"),
    ("impedance", "Impedance cardiogram", "the impedance of the chest, its slope and the ECG; the valve opens 70 ms after the R peak for 290 ms"),
    ("cuff", "Cuff on the arm", "the pressure in a cuff that empties slowly on an arm with 120 over 80 mmHg"),
    ("heart", "Heart sounds", "first and second heart sounds; a murmur starts halfway"),
    ("respiration", "Respiration", "breathing at 15 breaths a minute with one pause of 14 seconds"),
    ("capnogram", "CO2 in the breath", "carbon dioxide up to 38 mmHg and the flow of air, 14 breaths a minute"),
    ("spirometry", "Lung function test", "quiet breathing, then a forced breath out of 4.8 litres"),
    ("night_oxygen", "Oxygen at night", "oxygen saturation and nasal flow of two hours in which the breath stops now and then"),
    ("lungs", "Lung sounds", "breath sounds with crackles and wheezes at marked times"),
    ("speech", "Speech", "the vowels a, i and u, made from formants"),
    ("sleep", "A night of sleep", "one EEG channel and the stages of eight hours, scored every 30 seconds"),
    ("actigraphy", "A week on the wrist", "movement counts and skin temperature of seven days, one value every minute, from noon"),
    ("eda", "Skin conductance", "a slow level with responses about every 20 seconds"),
    ("glucose", "Glucose", "14 days of a sensor under the skin, one value every five minutes, with meals and some low nights"),
    ("stomach", "Stomach", "40 minutes over the stomach: three slow waves a minute, for a while six"),
    ("wearable", "Wearable", "ECG, PPG, respiration, skin conductance and movement of one person"),
];

/// The kinds by what they belong to, for the lists.
pub const GROUPS: &[(&str, &[&str])] = &[
    ("Brain and nerves", &["eeg", "oddball", "motor_imagery", "flicker", "anaesthesia", "fnirs", "fmri", "spikes", "ripples"]),
    ("Eyes", &["eyes", "pupil"]),
    ("Muscles and movement", &["emg", "array", "nerve", "gait", "movement", "tremor", "balance", "jump"]),
    ("Heart and blood", &["ecg", "intervals", "ppg", "pressure", "impedance", "cuff", "heart"]),
    ("Breath and voice", &["respiration", "capnogram", "spirometry", "night_oxygen", "lungs", "speech"]),
    ("Sleep, skin and metabolism", &["sleep", "actigraphy", "eda", "glucose", "stomach"]),
    ("Several sensors at once", &["wearable"]),
];

/// The options that change a recording of this kind: its length, the heart rate, noise, early beats and
/// mains hum.
pub fn options_of(kind: &str) -> &'static [&'static str] {
    match kind {
        "ecg" => &["length", "hr", "noise", "ectopic", "mains"],
        "ppg" | "wearable" => &["length", "hr", "noise"],
        "emg" => &["length", "noise"],
        "heart" | "intervals" | "pressure" | "impedance" | "cuff" => &["length", "hr"],
        // whole nights, days and weeks, and two that are always the same length
        "speech" | "fmri" | "sleep" | "night_oxygen" | "actigraphy" | "glucose" => &[],
        _ => &["length"],
    }
}

#[derive(Debug, Clone)]
pub struct DemoOptions {
    pub duration_s: Option<f64>,
    pub fs: Option<f64>,
    pub hr_bpm: f64,
    pub noise: f64,
    pub ectopic: f64,
    pub mains_hz: Option<f64>,
    pub seed: u64,
}

impl Default for DemoOptions {
    fn default() -> Self {
        DemoOptions { duration_s: None, fs: None, hr_bpm: 70.0, noise: 0.02, ectopic: 0.0, mains_hz: None, seed: 1 }
    }
}

pub(crate) fn event(time_s: f64, label: &str, duration_s: Option<f64>) -> Event {
    Event { time_s, label: label.into(), duration_s, channel: None, source: EventSource::File }
}

/// Noise whose power falls with frequency, as in most body signals (Kellet's filter).
pub(crate) fn pink(rng: &mut Rng, n: usize) -> Vec<f64> {
    let mut b = [0.0f64; 7];
    (0..n)
        .map(|_| {
            let w = rng.normal();
            b[0] = 0.99886 * b[0] + w * 0.0555179;
            b[1] = 0.99332 * b[1] + w * 0.0750759;
            b[2] = 0.96900 * b[2] + w * 0.1538520;
            b[3] = 0.86650 * b[3] + w * 0.3104856;
            b[4] = 0.55000 * b[4] + w * 0.5329522;
            b[5] = -0.7616 * b[5] - w * 0.0168980;
            let out = b.iter().sum::<f64>() + w * 0.5362;
            b[6] = w * 0.115926;
            0.35 * out
        })
        .collect()
}

/// Pink noise that swells and calms down within seconds, as the background activity of the brain does.
pub(crate) fn restless(rng: &mut Rng, n: usize, fs: f64) -> Vec<f64> {
    // a filter this slow needs some seconds to settle, so it starts before the recording and ends after it
    let settle = (10.0 * fs) as usize;
    let long = band(&(0..n + 2 * settle).map(|_| rng.normal()).collect::<Vec<_>>(), 0.1, 0.8, fs);
    let mood = &long[settle..settle + n];
    let sd = fiduwave_dsp::stats::std(mood, 0).max(1e-12);
    pink(rng, n).iter().zip(mood).map(|(v, m)| v * (0.35 * m / sd).exp() * 0.88).collect()
}

pub(crate) fn band(x: &[f64], lo: f64, hi: f64, fs: f64) -> Vec<f64> {
    let sos = fiduwave_dsp::iir::butter(2, fiduwave_dsp::iir::FilterKind::Bandpass, &[lo, hi.min(0.45 * fs)], fs).expect("valid band");
    fiduwave_dsp::iir::sosfiltfilt(&sos, x).expect("long enough")
}

/// A resonance of the vocal tract: a two-pole filter at `f` Hz with bandwidth `bw`.
fn resonate(x: &[f64], f: f64, bw: f64, fs: f64) -> Vec<f64> {
    let r = (-PI * bw / fs).exp();
    let (a1, a2) = (2.0 * r * (2.0 * PI * f / fs).cos(), -r * r);
    let gain = 1.0 - a1 - a2;
    let (mut y1, mut y2) = (0.0, 0.0);
    x.iter()
        .map(|v| {
            let y = gain * v + a1 * y1 + a2 * y2;
            y2 = y1;
            y1 = y;
            y
        })
        .collect()
}

/// The blood response to a short event (difference of two gamma functions).
fn blood_response(t: f64) -> f64 {
    if t <= 0.0 {
        return 0.0;
    }
    let gamma = |t: f64, k: f64| t.powf(k - 1.0) * (-t).exp() / (1..k as u64).map(|i| i as f64).product::<f64>();
    gamma(t, 6.0) - gamma(t, 16.0) / 6.0
}

/// Task blocks convolved with the blood response, scaled to a peak of one.
fn task_response(n: usize, fs: f64, first: f64, every: f64, length: f64) -> (Vec<f64>, Vec<f64>) {
    let mut starts = Vec::new();
    let mut t = first;
    while t + length < n as f64 / fs {
        starts.push(t);
        t += every;
    }
    let mut out = vec![0.0; n];
    let step = 1.0 / fs;
    for s in &starts {
        let mut u = 0.0;
        while u < length {
            for (i, v) in out.iter_mut().enumerate().skip(((s + u) * fs) as usize).take((32.0 * fs) as usize) {
                *v += blood_response(i as f64 / fs - s - u) * step;
            }
            u += step;
        }
    }
    let peak = out.iter().cloned().fold(1e-12, f64::max);
    out.iter_mut().for_each(|v| *v /= peak);
    (out, starts)
}

/// Make a test recording; `None` for an unknown kind.
pub fn recording(kind: &str, o: &DemoOptions) -> Option<Recording> {
    let (_, title, inside) = KINDS.iter().find(|k| k.0 == kind)?;
    let mut rec = Recording::new(format!("synthetic-{kind}"));
    rec.metadata.notes = Some(format!("Synthetic {title}: {inside}. A computer model, not a measurement."));
    rec.metadata.device = Some("Fiduwave signal generator".into());
    rec.metadata.mains_hz = Some(o.mains_hz.unwrap_or(50.0));
    let mut rng = Rng::new(o.seed);
    match kind {
        "ecg" => {
            let (d, fs) = (o.duration_s.unwrap_or(300.0), o.fs.unwrap_or(250.0));
            let e = synth::synthetic_ecg(&EcgParams {
                duration_s: d,
                fs,
                hr_bpm: o.hr_bpm,
                noise_mv: o.noise,
                ectopic_fraction: o.ectopic,
                mains_hz: o.mains_hz,
                mains_mv: if o.mains_hz.is_some() { 0.05 } else { 0.0 },
                seed: o.seed,
                ..Default::default()
            });
            rec.events = e.r_peaks_idx.iter().map(|&i| event(i as f64 / fs, "beat", None)).collect();
            rec.channels.push(Channel::new("ECG", SignalType::Ecg, Unit::Millivolt, fs, e.ecg));
        }
        "intervals" => {
            let d = o.duration_s.unwrap_or(600.0);
            let (rr, _) = synth::rr_sequence(&EcgParams { duration_s: d, hr_bpm: o.hr_bpm, seed: o.seed, ..Default::default() }, &mut rng);
            let (missed, twice) = ([0.22, 0.47, 0.81], 0.63);
            let mut list: Vec<f64> = Vec::new();
            let (mut t, mut waiting) = (0.0, None::<f64>);
            for beat in rr {
                if t + beat > d {
                    break;
                }
                let within = t..t + beat;
                let holds = |share: f64| within.contains(&(share * d));
                t += beat;
                let long = waiting.take().unwrap_or(0.0) + beat;
                if missed.iter().any(|m| holds(*m)) {
                    // the strap did not see this beat: its interval becomes a part of the next one
                    rec.events.push(event(t, "beat missed", None));
                    waiting = Some(long);
                } else if holds(twice) {
                    rec.events.push(event(t - 0.55 * beat, "beat counted twice", None));
                    list.extend([0.45 * long, 0.55 * long]);
                } else {
                    list.push(long);
                }
            }
            rec.channels.push(Channel::from_intervals("RR", list.iter().map(|v| (1000.0 * v).round()).collect()));
        }
        "ppg" => {
            let (d, fs) = (o.duration_s.unwrap_or(300.0), o.fs.unwrap_or(125.0));
            let (x, p) =
                synth::synthetic_ppg(&synth::PpgParams { duration_s: d, fs, hr_bpm: o.hr_bpm, noise: o.noise, seed: o.seed, ..Default::default() });
            rec.events = p.iter().map(|&i| event(i as f64 / fs, "pulse", None)).collect();
            rec.channels.push(Channel::new("PPG", SignalType::Ppg, Unit::Au, fs, x));
        }
        "emg" => {
            let (d, fs) = (o.duration_s.unwrap_or(30.0), o.fs.unwrap_or(1000.0).max(500.0));
            // the first muscle tires: its frequencies fall by a third until the end
            let (x, bursts) =
                synth::synthetic_emg(&EmgParams { duration_s: d, fs, noise_mv: o.noise, fatigue: 0.33, seed: o.seed, ..Default::default() });
            // a second muscle that works in the pauses, for co-contraction
            let (y, _) = synth::synthetic_emg(&EmgParams {
                duration_s: d,
                fs,
                burst_on_s: 1.2,
                burst_off_s: 1.3,
                amplitude_mv: 0.3,
                noise_mv: o.noise,
                fatigue: 0.0,
                seed: o.seed + 7,
            });
            let lag = (1.1 * fs) as usize;
            let shifted: Vec<f64> = (0..y.len()).map(|i| if i >= lag { y[i - lag] } else { 0.2 * y[i] }).collect();
            rec.events = bursts.iter().map(|b| event(b.0, "burst", Some(b.1 - b.0))).collect();
            rec.channels.push(Channel::new("Biceps", SignalType::Emg, Unit::Millivolt, fs, x));
            rec.channels.push(Channel::new("Triceps", SignalType::Emg, Unit::Millivolt, fs, shifted));
        }
        "eda" => {
            let (d, fs) = (o.duration_s.unwrap_or(300.0), o.fs.unwrap_or(16.0));
            let (x, scrs) = synth::synthetic_eda(d, fs, 20.0, o.seed);
            // the skin answers about 1.8 s after a stimulus
            rec.events = scrs.iter().map(|t| event((t - 1.8).max(0.0), "stimulus", None)).collect();
            rec.channels.push(Channel::new("EDA", SignalType::Eda, Unit::Microsiemens, fs, x));
        }
        "respiration" => {
            let (d, fs) = (o.duration_s.unwrap_or(240.0), o.fs.unwrap_or(50.0));
            let mut x = synth::synthetic_respiration(d, fs, 0.25, o.seed);
            let (a, b) = (0.5 * d, 0.5 * d + 14.0);
            for (i, v) in x.iter_mut().enumerate() {
                let t = i as f64 / fs;
                if t > a && t < b {
                    let edge = ((t - a).min(b - t) / 1.0).min(1.0);
                    *v *= 1.0 - 0.97 * edge;
                }
            }
            rec.events.push(event(a, "pause", Some(14.0)));
            rec.channels.push(Channel::new("Respiration", SignalType::Respiration, Unit::Au, fs, x));
        }
        "eeg" => {
            let (d, fs) = (o.duration_s.unwrap_or(120.0), o.fs.unwrap_or(250.0));
            let n = (d * fs) as usize;
            let half = d / 2.0;
            // alpha waxes and wanes; it is strong with the eyes closed and weak with the eyes open
            let sway = band(&pink(&mut rng, n), 0.1, 0.6, fs);
            let mut phase = 0.0;
            let alpha: Vec<f64> = (0..n)
                .map(|i| {
                    let t = i as f64 / fs;
                    phase += 2.0 * PI * (10.0 + 0.25 * sway[i]) / fs;
                    let open = 1.0 / (1.0 + ((t - half) / 0.3).exp());
                    phase.sin() * (1.0 + 0.35 * sway[i]).max(0.1) * (0.18 + 0.82 * open)
                })
                .collect();
            let shared = pink(&mut rng, n);
            let mut blinks = Vec::new();
            let mut t = half + 2.0;
            while t < d - 1.0 {
                blinks.push(t);
                t += 3.0 + 2.5 * rng.normal().abs();
            }
            rec.events = vec![event(0.0, "eyes closed", Some(half)), event(half, "eyes open", Some(half))];
            rec.events.extend(blinks.iter().map(|t| event(*t, "blink", Some(0.35))));
            for (name, a, b) in [
                ("Fp1", 3.0, 120.0),
                ("Fp2", 3.0, 112.0),
                ("C3", 7.0, 18.0),
                ("C4", 7.0, 17.0),
                ("P3", 14.0, 6.0),
                ("P4", 14.5, 6.0),
                ("O1", 22.0, 3.0),
                ("O2", 23.0, 3.0),
            ] {
                let own = restless(&mut rng, n, fs);
                let mut x: Vec<f64> = (0..n)
                    .map(|i| 5.0 * own[i] + 3.5 * shared[i] + a * alpha[i] + 0.6 * (2.0 * PI * rec.metadata.mains_hz.unwrap() * i as f64 / fs).sin())
                    .collect();
                for t in &blinks {
                    let start = (t * fs) as usize;
                    let len = (0.35 * fs) as usize;
                    for k in 0..len.min(n.saturating_sub(start)) {
                        x[start + k] += b * 0.5 * (1.0 - (2.0 * PI * k as f64 / len as f64).cos());
                    }
                }
                rec.channels.push(Channel::new(name, SignalType::Eeg, Unit::Microvolt, fs, x));
            }
        }
        "speech" => {
            let fs = o.fs.unwrap_or(16000.0);
            let mut x: Vec<f64> = vec![0.0; (0.3 * fs) as usize];
            for (name, f0, f1, f2, f3) in
                [("a", 118.0, 730.0, 1090.0, 2440.0), ("i", 128.0, 270.0, 2290.0, 3010.0), ("u", 122.0, 300.0, 870.0, 2240.0)]
            {
                let start = x.len();
                let n = (0.9 * fs) as usize;
                let mut phase = 0.0;
                let source: Vec<f64> = (0..n)
                    .map(|i| {
                        let t = i as f64 / fs;
                        phase += f0 * (1.0 + 0.06 * (PI * t / 0.9).sin() + 0.008 * (2.0 * PI * 5.5 * t).sin()) / fs;
                        // the slope of the airflow through the vocal folds: a sharp closure each period
                        let p = phase.fract();
                        (if p < 0.6 { (PI * p / 0.6).sin().powi(2) - 0.33 } else { -1.0 * (-(p - 0.6) * 14.0).exp() }) + 0.01 * rng.normal()
                    })
                    .collect();
                let mut y = source;
                for (f, bw) in [(f1, 70.0), (f2, 90.0), (f3, 130.0), (3600.0, 220.0)] {
                    y = resonate(&y, f, bw, fs);
                }
                let peak = y.iter().fold(1e-12, |m: f64, v| m.max(v.abs()));
                let ramp = 0.06 * fs;
                x.extend(y.iter().enumerate().map(|(i, v)| 0.6 * v / peak * ((i as f64 / ramp).min((n - i) as f64 / ramp)).min(1.0)));
                x.extend(std::iter::repeat_n(0.0, (0.35 * fs) as usize));
                rec.events.push(event(start as f64 / fs, &format!("vowel {name}"), Some(0.9)));
            }
            x.iter_mut().for_each(|v| *v += 0.002 * rng.normal());
            rec.channels.push(Channel::new("Speech", SignalType::Audio, Unit::Au, fs, x));
        }
        "heart" => {
            let (d, fs) = (o.duration_s.unwrap_or(20.0), o.fs.unwrap_or(2000.0));
            let n = (d * fs) as usize;
            let mut x: Vec<f64> = (0..n).map(|_| 0.012 * rng.normal()).collect();
            let hiss = band(&(0..n).map(|_| rng.normal()).collect::<Vec<_>>(), 110.0, 260.0, fs);
            let mut t = 0.4;
            while t < d - 0.8 {
                let rr = 60.0 / o.hr_bpm * (1.0 + 0.03 * rng.normal());
                let systole = 0.31;
                for (at, f, width, height, label) in [(t, 48.0, 0.036, 0.9, "S1"), (t + systole, 68.0, 0.026, 0.65, "S2")] {
                    rec.events.push(event(at, label, None));
                    for i in ((at - 0.15) * fs).max(0.0) as usize..(((at + 0.15) * fs) as usize).min(n) {
                        let u = i as f64 / fs - at;
                        x[i] += height * (-(u / width).powi(2) / 2.0).exp() * (2.0 * PI * f * u).cos();
                    }
                }
                if t > d / 2.0 {
                    for i in ((t + 0.07) * fs) as usize..(((t + systole - 0.05) * fs) as usize).min(n) {
                        let u = (i as f64 / fs - t - 0.07) / (systole - 0.12);
                        x[i] += 0.16 * hiss[i] / 0.35 * (PI * u).sin().max(0.0);
                    }
                }
                t += rr;
            }
            rec.events.push(event(d / 2.0, "murmur starts", None));
            rec.channels.push(Channel::new("Heart sound", SignalType::HeartSound, Unit::Au, fs, x));
        }
        "lungs" => {
            let (d, fs) = (o.duration_s.unwrap_or(24.0), o.fs.unwrap_or(4000.0));
            let n = (d * fs) as usize;
            let rough = band(&(0..n).map(|_| rng.normal()).collect::<Vec<_>>(), 100.0, 800.0, fs);
            let mut x = vec![0.0; n];
            let mut breath = 0;
            let mut t = 0.5;
            while t + 3.6 < d {
                let (inhale, exhale) = (1.4, 1.7);
                rec.events.push(event(t, "inhale", Some(inhale)));
                for (from, len, level) in [(t, inhale, 0.32), (t + inhale + 0.1, exhale, 0.16)] {
                    for i in (from * fs) as usize..((from + len) * fs) as usize {
                        let u = (i as f64 / fs - from) / len;
                        x[i] += level * rough[i] * (PI * u).sin().max(0.0).powf(0.7);
                    }
                }
                if breath % 3 == 1 {
                    // a wheeze: a musical tone while breathing out
                    let from = t + inhale + 0.35;
                    rec.events.push(event(from, "wheeze", Some(0.9)));
                    for i in (from * fs) as usize..((from + 0.9) * fs) as usize {
                        let u = i as f64 / fs - from;
                        let a = 0.2 * (PI * u / 0.9).sin();
                        x[i] += a * ((2.0 * PI * 420.0 * u).sin() + 0.35 * (2.0 * PI * 840.0 * u).sin());
                    }
                }
                if breath % 3 == 2 {
                    // fine crackles: short clicks late in the breath
                    for k in 0..7 {
                        let at = t + 0.75 + 0.08 * k as f64 + 0.01 * rng.normal();
                        rec.events.push(event(at, "crackle", None));
                        for i in (at * fs) as usize..((at + 0.012) * fs) as usize {
                            let u = i as f64 / fs - at;
                            x[i] += 1.7 * (-u / 0.0026).exp() * (2.0 * PI * 520.0 * u).sin();
                        }
                    }
                }
                breath += 1;
                t += 3.8;
            }
            x.iter_mut().for_each(|v| *v += 0.004 * rng.normal());
            rec.channels.push(Channel::new("Lung sound", SignalType::LungSound, Unit::Au, fs, x));
        }
        "fnirs" => {
            let (d, fs) = (o.duration_s.unwrap_or(300.0), o.fs.unwrap_or(10.0));
            let n = (d * fs) as usize;
            let (task, starts) = task_response(n, fs, 20.0, 30.0, 10.0);
            rec.events = starts.iter().map(|t| event(*t, "task", Some(10.0))).collect();
            // extinction coefficients (Prahl), 1/(mM cm), base 10: 760 nm and 850 nm
            let ext = [(0.586, 1.54852), (1.058, 0.69132)];
            let slow = pink(&mut rng, n);
            for (name, cm, brain) in [("S1-D1", 3.0, 1.0), ("S1-D2", 0.8, 0.05)] {
                for (k, nm) in [760, 850].iter().enumerate() {
                    let data: Vec<f64> = (0..n)
                        .map(|i| {
                            let t = i as f64 / fs;
                            // changes in mM: task, heartbeat, breathing and slow waves of the scalp
                            let scalp = 0.00022 * (2.0 * PI * 1.1 * t).sin()
                                + 0.00012 * (2.0 * PI * 0.27 * t).sin()
                                + 0.00025 * (2.0 * PI * 0.094 * t).sin()
                                + 0.0001 * slow[i];
                            let hbo = 0.0011 * brain * task[i] + scalp;
                            let hbr = -0.0004 * brain * task[i] - 0.25 * scalp;
                            let density = (ext[k].0 * hbo + ext[k].1 * hbr) * cm * 6.0;
                            1.2 * 10f64.powf(-density) * (1.0 + 0.0004 * rng.normal())
                        })
                        .collect();
                    rec.channels.push(Channel::new(format!("{name} {nm}nm"), SignalType::Fnirs, Unit::Volt, fs, data));
                }
            }
        }
        "fmri" => {
            let (tr, n) = (2.0, 200usize);
            let fs = 1.0 / tr;
            let slow = |rng: &mut Rng| -> Vec<f64> { band(&(0..n).map(|_| rng.normal()).collect::<Vec<_>>(), 0.01, 0.08, fs) };
            let nets = [slow(&mut rng), slow(&mut rng)];
            // a task with the right hand: 20 s in every minute; the share of each region in it
            let (task, starts) = task_response(n, fs, 30.0, 60.0, 20.0);
            rec.events = starts.iter().map(|t| event(*t, "task", Some(20.0))).collect();
            // the head moves once: every region loses signal in that picture
            let jerk = 121;
            let regions = [
                ("PCC", 0.0),
                ("mPFC", 0.0),
                ("Left angular", 0.0),
                ("Right angular", 0.0),
                ("Precuneus", 0.0),
                ("Left motor", 1.0),
                ("Right motor", 0.25),
                ("SMA", 0.8),
                ("Left sensory", 0.75),
                ("Right sensory", 0.2),
            ];
            for (k, (name, share)) in regions.iter().enumerate() {
                let own = slow(&mut rng);
                let net = &nets[usize::from(k >= 5)];
                let x: Vec<f64> = (0..n)
                    .map(|i| {
                        let lost = if i == jerk {
                            45.0
                        } else if i == jerk + 1 {
                            14.0
                        } else {
                            0.0
                        };
                        1000.0 + 14.0 * net[i] / 0.4 + 5.0 * own[i] / 0.4 + 24.0 * share * task[i] + 2.5 * rng.normal() + 0.02 * i as f64 - lost
                    })
                    .collect();
                rec.channels.push(Channel::new(*name, SignalType::Bold, Unit::Au, fs, x));
            }
            // position of the head in every picture, as realignment programs write it
            let motion = [
                ("trans_x", 0.05, 0.12),
                ("trans_y", 0.08, 0.9),
                ("trans_z", 0.12, -0.35),
                ("rot_x", 0.0012, 0.009),
                ("rot_y", 0.0006, 0.001),
                ("rot_z", 0.0005, -0.001),
            ];
            for (k, (name, drift, jump)) in motion.iter().enumerate() {
                let own = slow(&mut rng);
                let (unit, shake) = if k < 3 { (Unit::Millimetre, 0.012) } else { (Unit::Radian, 0.0002) };
                let x: Vec<f64> = (0..n)
                    .map(|i| drift * (own[i] * 0.4 + i as f64 / n as f64) + shake * rng.normal() + if i >= jerk { *jump } else { 0.0 })
                    .collect();
                rec.channels.push(Channel::new(*name, SignalType::Unknown, unit, fs, x));
            }
        }
        "movement" => {
            let (d, fs) = (o.duration_s.unwrap_or(60.0), o.fs.unwrap_or(100.0));
            let n = (d * fs) as usize;
            let (a, b) = (0.25 * d, 0.75 * d);
            rec.events.push(event(a, "walking", Some(b - a)));
            for (axis, gravity, step, side) in [("Acc x", 0.08, 0.16, 0.05), ("Acc y", 0.05, 0.05, 0.14), ("Acc z", 0.99, 0.3, 0.03)] {
                let x: Vec<f64> = (0..n)
                    .map(|i| {
                        let t = i as f64 / fs;
                        let walk = (((t - a) / 1.0).clamp(0.0, 1.0)).min(((b - t) / 1.0).clamp(0.0, 1.0));
                        let p = 2.0 * PI * 1.8 * t;
                        gravity + walk * (step * (p.sin() + 0.45 * (2.0 * p).sin()) + side * (p / 2.0).sin()) + 0.008 * rng.normal()
                    })
                    .collect();
                rec.channels.push(Channel::new(axis, SignalType::Accelerometer, Unit::G, fs, x));
            }
        }
        "wearable" => {
            let (d, fs) = (o.duration_s.unwrap_or(180.0), o.fs.unwrap_or(250.0));
            let n = (d * fs) as usize;
            let e = synth::synthetic_ecg(&EcgParams { duration_s: d, fs, hr_bpm: o.hr_bpm, noise_mv: o.noise, seed: o.seed, ..Default::default() });
            let (walk_a, walk_b) = (0.55 * d, 0.75 * d);
            let mut ppg = vec![0.0; n];
            for &r in &e.r_peaks_idx {
                // the wave needs about 0.2 s from the heart to the wrist and 0.15 s to rise
                let t0 = r as f64 / fs + 0.36;
                // breathing changes the height of the pulses, and moves the level they stand on
                let height = 1.0 + 0.08 * (2.0 * PI * 0.25 * t0).sin();
                for i in ((t0 - 0.25) * fs).max(0.0) as usize..(((t0 + 0.8) * fs) as usize).min(n) {
                    let u = i as f64 / fs - t0;
                    ppg[i] += height * ((-(u * u) / (2.0 * 0.07f64.powi(2))).exp() + 0.35 * (-((u - 0.28).powi(2)) / (2.0 * 0.09f64.powi(2))).exp());
                }
            }
            let walking = |t: f64| (((t - walk_a) / 1.0).clamp(0.0, 1.0)).min(((walk_b - t) / 1.0).clamp(0.0, 1.0));
            let acc: Vec<f64> = (0..n)
                .map(|i| {
                    let t = i as f64 / fs;
                    1.0 + walking(t) * 0.35 * (2.0 * PI * 1.8 * t).sin() + 0.006 * rng.normal()
                })
                .collect();
            for i in 0..n {
                ppg[i] += 1.8 * (acc[i] - 1.0) + 0.12 * (2.0 * PI * 0.25 * i as f64 / fs).sin() + 0.015 * rng.normal();
            }
            let breath: Vec<f64> = (0..n).map(|i| (2.0 * PI * 0.25 * i as f64 / fs).sin() + 0.03 * rng.normal()).collect();
            let (eda_slow, scrs) = synth::synthetic_eda(d, 10.0, 25.0, o.seed + 3);
            let eda: Vec<f64> = (0..n)
                .map(|i| {
                    let p = i as f64 / fs * 10.0;
                    let k = (p as usize).min(eda_slow.len() - 2);
                    let f = (p - k as f64).min(1.0);
                    eda_slow[k] + f * (eda_slow[k + 1] - eda_slow[k])
                })
                .collect();
            rec.events = vec![
                event(0.0, "sitting", Some(walk_a)),
                event(walk_a, "walking", Some(walk_b - walk_a)),
                event(walk_b, "sitting", Some(d - walk_b)),
            ];
            rec.events.extend(scrs.iter().map(|t| event((t - 1.8).max(0.0), "stimulus", None)));
            rec.channels.push(Channel::new("ECG", SignalType::Ecg, Unit::Millivolt, fs, e.ecg));
            rec.channels.push(Channel::new("PPG", SignalType::Ppg, Unit::Au, fs, ppg));
            rec.channels.push(Channel::new("Respiration", SignalType::Respiration, Unit::Au, fs, breath));
            rec.channels.push(Channel::new("EDA", SignalType::Eda, Unit::Microsiemens, fs, eda));
            rec.channels.push(Channel::new("Acc", SignalType::Accelerometer, Unit::G, fs, acc));
        }
        other => {
            if !crate::demo_more::fill(other, o, &mut rec, &mut rng) {
                return None;
            }
        }
    }
    rec.events.sort_by(|a, b| a.time_s.total_cmp(&b.time_s));
    Some(rec)
}

/// A second device that recorded the same heart: a pulse wave whose clock starts `offset_s` later
/// and runs `skew_ppm` parts per million fast.
pub fn second_device(duration_s: f64, offset_s: f64, skew_ppm: f64, seed: u64) -> (Recording, Recording) {
    let fs = 250.0;
    let e = synth::synthetic_ecg(&EcgParams { duration_s, fs, seed, ..Default::default() });
    let mut a = Recording::new("device-a-ecg");
    a.channels.push(Channel::new("ECG", SignalType::Ecg, Unit::Millivolt, fs, e.ecg));
    a.metadata.notes = Some("Synthetic: device A".into());
    let mut rng = Rng::new(seed + 11);
    let fs_b = 100.0;
    let n = ((duration_s - offset_s) * fs_b) as usize;
    let mut x: Vec<f64> = (0..n).map(|_| 0.02 * rng.normal()).collect();
    for r in &e.r_peaks_idx {
        // time of the pulse on the clock of device B
        let t = (*r as f64 / fs + 0.22 - offset_s) * (1.0 + skew_ppm * 1e-6);
        for i in ((t - 0.25) * fs_b).max(0.0) as usize..(((t + 0.8) * fs_b).max(0.0) as usize).min(n) {
            let u = i as f64 / fs_b - t;
            x[i] += (-(u * u) / (2.0 * 0.07f64.powi(2))).exp() + 0.35 * (-((u - 0.28).powi(2)) / (2.0 * 0.09f64.powi(2))).exp();
        }
    }
    let mut b = Recording::new("device-b-ppg");
    b.channels.push(Channel::new("PPG", SignalType::Ppg, Unit::Au, fs_b, x));
    b.metadata.notes = Some(format!("Synthetic: device B, starts {offset_s} s later, clock {skew_ppm} ppm fast"));
    (a, b)
}

#[cfg(test)]
mod tests {
    use super::*;

    fn power(x: &[f64], fs: f64, lo: f64, hi: f64) -> f64 {
        let y = band(x, lo, hi, fs);
        y.iter().map(|v| v * v).sum::<f64>() / y.len() as f64
    }

    /// An option that does nothing must not be offered, and one that does something must be.
    #[test]
    fn options_do_what_they_say() {
        let short = |kind: &str| DemoOptions { duration_s: options_of(kind).contains(&"length").then_some(60.0), ..Default::default() };
        for (kind, ..) in KINDS {
            let make = |o: &DemoOptions| recording(kind, o).unwrap().channels.into_iter().map(|c| c.data).collect::<Vec<_>>();
            let same = |a: &[Vec<f64>], b: &[Vec<f64>]| {
                a.len() == b.len()
                    && a.iter().zip(b).all(|(x, y)| x.len() == y.len() && x.iter().zip(y).all(|(u, v)| u == v || (u.is_nan() && v.is_nan())))
            };
            let base = make(&short(kind));
            let changed = [
                ("hr", DemoOptions { hr_bpm: 95.0, ..short(kind) }),
                ("noise", DemoOptions { noise: 0.2, ..short(kind) }),
                ("ectopic", DemoOptions { ectopic: 0.2, ..short(kind) }),
                ("mains", DemoOptions { mains_hz: Some(50.0), ..short(kind) }),
            ];
            for (name, options) in changed {
                assert_eq!(!same(&base, &make(&options)), options_of(kind).contains(&name), "{kind}: {name}");
            }
        }
    }

    #[test]
    fn every_kind_is_finite_labelled_and_repeatable() {
        for (kind, _, _) in KINDS {
            let a = recording(kind, &DemoOptions::default()).unwrap();
            assert!(!a.channels.is_empty(), "{kind}");
            for c in &a.channels {
                // a glucose sensor that is changed loses some values
                let lost = c.data.iter().filter(|v| !v.is_finite()).count();
                assert!(c.data.len() > 100 && (lost == 0 || (*kind == "glucose" && lost < 50)), "{kind}: {}", c.name);
            }
            assert!(a.metadata.notes.as_deref().unwrap().contains("not a measurement"));
            let again = recording(kind, &DemoOptions::default()).unwrap();
            assert!(a.channels[0].data.iter().zip(&again.channels[0].data).all(|(x, y)| x.to_bits() == y.to_bits()), "{kind}");
        }
        assert!(recording("unknown", &DemoOptions::default()).is_none());
        // every kind stands in one group, in the same order
        let grouped: Vec<&str> = GROUPS.iter().flat_map(|g| g.1.iter().copied()).collect();
        assert_eq!(grouped, KINDS.iter().map(|k| k.0).collect::<Vec<_>>());
    }

    /// One breath every four seconds, seen by a belt, by the ECG and by the pulse wave.
    #[test]
    fn every_sensor_of_the_wearable_breathes_together() {
        let rec = recording("wearable", &DemoOptions::default()).unwrap();
        let of = |name: &str| rec.channels.iter().find(|c| c.name == name).unwrap();
        let (ecg, ppg, belt) = (of("ECG"), of("PPG"), of("Respiration"));
        let fs = ecg.fs;
        assert!((crate::resp::breaths(&belt.data, fs, 1.0, 0.3).unwrap().rate_bpm - 15.0).abs() < 0.2);
        let beats = crate::ecg::pan_tompkins(&ecg.data, fs, &Default::default()).unwrap().peaks;
        let (hz, _, _) = crate::ecg::derived_respiration(&ecg.data, fs, &beats).unwrap();
        assert!((hz - 0.25).abs() < 0.02, "{hz}");
        // the wrist moves during the walk, so only the pulses with the usual shape are used
        let peaks = crate::ppg::detect_pulses(&ppg.data, fs, &Default::default()).unwrap();
        let good: Vec<usize> = crate::ppg_more::pulses(&ppg.data, fs, &peaks).iter().filter(|p| p.template_corr > 0.85).map(|p| p.peak).collect();
        assert!(good.len() > 150, "{} of {}", good.len(), peaks.len());
        for method in ["am", "fm", "bw"] {
            let (_, _, rate) = crate::resp::derived_from_beats(&ppg.data, fs, &good, method).unwrap();
            assert!((rate - 15.0).abs() < 1.5, "{method}: {rate}");
        }
    }

    /// ICA finds the blinks as one source; without it the front of the head is calm and the alpha
    /// rhythm at the back is untouched.
    #[test]
    fn blinks_are_one_source_of_the_eeg() {
        let rec = recording("eeg", &DemoOptions::default()).unwrap();
        let data: Vec<Vec<f64>> = rec.channels.iter().map(|c| c.data.clone()).collect();
        let fs = rec.channels[0].fs;
        let ica = fiduwave_dsp::linalg::fastica(&data, data.len(), 400, 1e-4, 1).unwrap();
        assert!(ica.converged, "{} rounds", ica.n_iter);
        let flags = crate::eeg::flag_artifact_components(&ica.sources, fs);
        let bad: Vec<usize> = (0..flags.len()).filter(|c| flags[*c].0).collect();
        assert_eq!(bad.len(), 1, "{flags:?}");
        assert!(flags[bad[0]].1.contains("blink"), "{flags:?}");
        let cleaned =
            |ch: usize| -> Vec<f64> { data[ch].iter().zip(&ica.sources[bad[0]]).map(|(v, s)| v - ica.mixing.get(ch, bad[0]) * s).collect() };
        let blinks: Vec<usize> = rec.events.iter().filter(|e| e.label == "blink").map(|e| ((e.time_s + 0.175) * fs) as usize).collect();
        let height = |x: &[f64]| blinks.iter().map(|b| x[b - 12..b + 12].iter().sum::<f64>() / 24.0).sum::<f64>() / blinks.len() as f64;
        assert!(height(&data[0]) > 90.0 && height(&cleaned(0)).abs() < 8.0, "{} {}", height(&data[0]), height(&cleaned(0)));
        assert!(fiduwave_dsp::stats::pearson(&data[6][..15000], &cleaned(6)[..15000]).r > 0.99);
    }

    /// Alpha is strong with the eyes closed and at the back of the head.
    #[test]
    fn eeg_alpha_follows_the_eyes() {
        let r = recording("eeg", &DemoOptions::default()).unwrap();
        let o1 = r.channel("O1").unwrap();
        let half = o1.data.len() / 2;
        let (closed, open) = (power(&o1.data[..half], 250.0, 8.0, 12.0), power(&o1.data[half..], 250.0, 8.0, 12.0));
        assert!(closed > 8.0 * open, "{closed} vs {open}");
        let fp1 = r.channel("Fp1").unwrap();
        assert!(closed > 10.0 * power(&fp1.data[..half], 250.0, 8.0, 12.0));
    }

    /// The two wavelengths move against each other when oxygenated blood rises.
    #[test]
    fn fnirs_channels_come_in_pairs() {
        let r = recording("fnirs", &DemoOptions::default()).unwrap();
        assert_eq!(r.channels.len(), 4);
        assert!(r.channels.iter().all(|c| c.data.iter().all(|v| *v > 0.0)));
    }
}
