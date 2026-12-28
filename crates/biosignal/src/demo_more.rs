//! More test recordings: nerve cells, eyes, movement, circulation, breath, sleep and metabolism. Each
//! one is made from numbers that its tests know, such as a tremor of 5 Hz or a jump of 30 cm.

use crate::Rng;
use crate::demo::{DemoOptions, band, event, pink, restless};
use crate::montage::{Point, position_of};
use crate::motion::GRAVITY;
use fiduwave_signal_model::{Channel, Recording, SignalType, Unit};
use std::f64::consts::PI;

fn bell(t: f64, width: f64) -> f64 {
    (-0.5 * (t / width).powi(2)).exp()
}

/// From 0 to 1 without a corner.
fn ramp(u: f64) -> f64 {
    let u = u.clamp(0.0, 1.0);
    u * u * u * (u * (6.0 * u - 15.0) + 10.0)
}

fn add(rec: &mut Recording, name: &str, kind: SignalType, unit: Unit, fs: f64, data: Vec<f64>) {
    rec.channels.push(Channel::new(name, kind, unit, fs, data));
}

/// Add a short shape around every time.
fn stamp(x: &mut [f64], fs: f64, times: &[f64], from_s: f64, to_s: f64, shape: impl Fn(f64) -> f64) {
    for t in times {
        for i in ((t + from_s) * fs).max(0.0) as usize..(((t + to_s) * fs).max(0.0) as usize).min(x.len()) {
            x[i] += shape(i as f64 / fs - t);
        }
    }
}

/// An ECG with beats at given times.
fn ecg_at(beats: &[f64], n: usize, fs: f64, noise: f64, rng: &mut Rng) -> Vec<f64> {
    let mut x: Vec<f64> = (0..n).map(|_| noise * rng.normal()).collect();
    stamp(&mut x, fs, beats, -0.3, 0.5, |t| {
        0.1 * bell(t + 0.17, 0.022) - 0.1 * bell(t + 0.028, 0.008) + 1.1 * bell(t, 0.010) - 0.22 * bell(t - 0.028, 0.010)
            + 0.28 * bell(t - 0.27, 0.042)
    });
    x
}

/// The electrodes of the 10-20 system.
const CAP: [&str; 19] = ["Fp1", "Fp2", "F7", "F3", "Fz", "F4", "F8", "T7", "C3", "Cz", "C4", "T8", "P7", "P3", "Pz", "P4", "P8", "O1", "O2"];

/// How strongly a source under the electrode `at` shows at every electrode of the cap.
fn spread(at: &str, width: f64) -> Vec<f64> {
    let place = |n: &str| -> Point { position_of(&n.to_lowercase()).expect("an electrode of the cap") };
    let source = place(at);
    CAP.iter()
        .map(|n| {
            let p = place(n);
            let angle = (0..3).map(|i| p[i] * source[i]).sum::<f64>().clamp(-1.0, 1.0).acos();
            bell(angle, width)
        })
        .collect()
}

/// Background activity of the whole cap: partly shared, partly of each electrode.
fn background(rng: &mut Rng, n: usize, fs: f64, size: f64) -> Vec<Vec<f64>> {
    let shared = pink(rng, n);
    CAP.iter().map(|_| restless(rng, n, fs).iter().zip(&shared).map(|(a, b)| size * (0.8 * a + 0.6 * b)).collect()).collect()
}

/// Times of a cell that fires at a rate that may change, never twice within `pause` seconds.
fn firing(rng: &mut Rng, duration: f64, pause: f64, rate: impl Fn(f64) -> f64) -> Vec<f64> {
    let step = 0.0005;
    let mut out: Vec<f64> = Vec::new();
    for i in 0..(duration / step) as usize {
        let t = (i as f64 + rng.uniform()) * step;
        if rng.uniform() < rate(t) * step && out.last().is_none_or(|l| t - l > pause) && t > 0.003 && t < duration - 0.003 {
            out.push(t);
        }
    }
    out
}

/// Fill the recording; false for an unknown kind.
pub(crate) fn fill(kind: &str, o: &DemoOptions, rec: &mut Recording, rng: &mut Rng) -> bool {
    match kind {
        "spikes" => spikes(o, rec, rng),
        "ripples" => ripples(o, rec, rng),
        "oddball" => oddball(o, rec, rng),
        "motor_imagery" => motor_imagery(o, rec, rng),
        "flicker" => flicker(o, rec, rng),
        "anaesthesia" => anaesthesia(o, rec, rng),
        "eyes" => eyes(o, rec, rng),
        "pupil" => pupil(o, rec, rng),
        "gait" => gait(o, rec, rng),
        "tremor" => tremor(o, rec, rng),
        "balance" => balance(o, rec, rng),
        "jump" => jump(o, rec, rng),
        "nerve" => nerve(o, rec, rng),
        "array" => array(o, rec, rng),
        "pressure" => pressure(o, rec, rng),
        "impedance" => impedance(o, rec, rng),
        "cuff" => cuff(o, rec, rng),
        "spirometry" => spirometry(o, rec, rng),
        "capnogram" => capnogram(o, rec, rng),
        "night_oxygen" => night_oxygen(o, rec, rng),
        "sleep" => sleep(o, rec, rng),
        "actigraphy" => actigraphy(o, rec, rng),
        "glucose" => glucose(o, rec, rng),
        "stomach" => stomach(o, rec, rng),
        _ => return false,
    }
    true
}

/// Two cells near one electrode; cell A answers to a light, cell B does not.
fn spikes(o: &DemoOptions, rec: &mut Recording, rng: &mut Rng) {
    let (d, fs) = (o.duration_s.unwrap_or(20.0), o.fs.unwrap_or(20_000.0).max(8000.0));
    let n = (d * fs) as usize;
    let lights: Vec<f64> = (0..d as usize).map(|k| k as f64 + 0.4).filter(|t| t + 0.5 < d).collect();
    let a = firing(rng, d, 0.0025, |t| if lights.iter().any(|l| (0.03..0.13).contains(&(t - l))) { 90.0 } else { 6.0 });
    let b = firing(rng, d, 0.003, |_| 9.0);
    let theta: Vec<f64> = (0..n).map(|i| 60.0 * (2.0 * PI * 7.0 * i as f64 / fs).sin()).collect();
    let mut x: Vec<f64> = theta.iter().map(|v| v + 7.0 * rng.normal()).collect();
    stamp(&mut x, fs, &a, -0.001, 0.0025, |t| -105.0 * bell(t, 0.00011) + 34.0 * bell(t - 0.0005, 0.00026));
    stamp(&mut x, fs, &b, -0.0015, 0.003, |t| 14.0 * bell(t + 0.00045, 0.00016) - 72.0 * bell(t, 0.00022) + 16.0 * bell(t - 0.0010, 0.00045));
    rec.events = lights.iter().map(|t| event(*t, "light", Some(0.1))).collect();
    rec.events.extend(a.iter().map(|t| event(*t, "cell A", None)));
    rec.events.extend(b.iter().map(|t| event(*t, "cell B", None)));
    add(rec, "Electrode", SignalType::Neural, Unit::Microvolt, fs, x);
}

/// Short bursts of 180 Hz on the slow waves of an electrode in the hippocampus.
fn ripples(o: &DemoOptions, rec: &mut Recording, rng: &mut Rng) {
    let (d, fs) = (o.duration_s.unwrap_or(60.0), o.fs.unwrap_or(2000.0).max(1000.0));
    let n = (d * fs) as usize;
    // the field of the brain falls steeply with frequency
    let mut x: Vec<f64> = band(&pink(rng, n), 0.3, 25.0, fs).iter().map(|v| 75.0 * v).collect();
    x.iter_mut().for_each(|v| *v += 3.0 * rng.normal());
    let mut times = Vec::new();
    let mut t = 1.2;
    while t < d - 0.5 {
        times.push(t);
        t += 2.6 + 3.2 * rng.uniform();
    }
    stamp(&mut x, fs, &times, -0.08, 0.14, |t| {
        let u = t - 0.03;
        38.0 * bell(u, 0.016) * (2.0 * PI * 180.0 * u).sin() - 130.0 * bell(u, 0.022)
    });
    rec.events = times.iter().map(|t| event(*t, "ripple", Some(0.06))).collect();
    add(rec, "Hippocampus 1", SignalType::Neural, Unit::Microvolt, fs, x);
}

/// Every fifth tone is a rare one, and the brain notices: a wave of 9 µV after 0.36 s over Pz.
fn oddball(o: &DemoOptions, rec: &mut Recording, rng: &mut Rng) {
    let (d, fs) = (o.duration_s.unwrap_or(240.0), o.fs.unwrap_or(250.0));
    let n = (d * fs) as usize;
    let (mut usual, mut rare) = (Vec::new(), Vec::new());
    let (mut t, mut since) = (1.5, 0);
    while t < d - 1.2 {
        // never two rare tones in a row
        if since >= 2 && rng.uniform() < 0.32 {
            rare.push(t);
            since = 0;
        } else {
            usual.push(t);
            since += 1;
        }
        t += 1.1 + 0.2 * rng.uniform();
    }
    let all: Vec<f64> = usual.iter().chain(&rare).copied().collect();
    let mut data = background(rng, n, fs, 6.0);
    let (vertex, parietal, back) = (spread("Cz", 0.55), spread("Pz", 0.6), spread("O1", 0.5));
    let back2 = spread("O2", 0.5);
    let mut phase = 0.0;
    let sway = band(&pink(rng, n), 0.1, 0.6, fs);
    let alpha: Vec<f64> = (0..n)
        .map(|i| {
            phase += 2.0 * PI * (10.0 + 0.3 * sway[i]) / fs;
            5.0 * (1.0 + 0.5 * sway[i]).max(0.1) * phase.sin()
        })
        .collect();
    for (k, x) in data.iter_mut().enumerate() {
        x.iter_mut().zip(&alpha).for_each(|(v, a)| *v += (back[k] + back2[k]) * a);
        stamp(x, fs, &all, 0.0, 0.4, |t| vertex[k] * (-5.5 * bell(t - 0.10, 0.018) + 4.0 * bell(t - 0.18, 0.026)));
        stamp(x, fs, &rare, 0.1, 0.9, |t| parietal[k] * 9.0 * bell(t - 0.36, 0.065));
    }
    rec.events = usual.iter().map(|t| event(*t, "standard", None)).chain(rare.iter().map(|t| event(*t, "target", None))).collect();
    for (name, x) in CAP.iter().zip(data) {
        add(rec, name, SignalType::Eeg, Unit::Microvolt, fs, x);
    }
}

/// The rhythm of the resting hand area fades on the other side when a hand movement is imagined.
fn motor_imagery(o: &DemoOptions, rec: &mut Recording, rng: &mut Rng) {
    let (d, fs) = (o.duration_s.unwrap_or(320.0), o.fs.unwrap_or(160.0));
    let n = (d * fs) as usize;
    let mut cues: Vec<(f64, bool)> = Vec::new();
    let mut t = 3.0;
    let mut order: Vec<bool> = Vec::new();
    while t + 5.0 < d {
        // equal numbers in every block of four
        if order.is_empty() {
            order = vec![true, true, false, false];
        }
        let left = order.remove((rng.uniform() * order.len() as f64) as usize);
        cues.push((t, left));
        t += 7.5 + rng.uniform();
    }
    let quiet = |i: usize, left_hand: bool| -> f64 {
        let t = i as f64 / fs;
        let k = cues.partition_point(|c| c.0 <= t);
        let Some((start, left)) = k.checked_sub(1).map(|k| cues[k]) else { return 1.0 };
        let u = t - start;
        let deep = if left == left_hand { 0.72 } else { 0.15 };
        1.0 - deep * ramp((u - 0.3) / 0.5) * (1.0 - ramp((u - 3.8) / 0.8))
    };
    let mut rhythm = |hz: f64, size: f64| -> Vec<f64> {
        let sway = band(&pink(rng, n), 0.1, 0.7, fs);
        let mut phase = 2.0 * PI * rng.uniform();
        (0..n)
            .map(|i| {
                phase += 2.0 * PI * (hz + 0.4 * sway[i]) / fs;
                size * (1.0 + 0.45 * sway[i]).max(0.15) * (phase.sin() + 0.28 * (2.0 * phase + 0.7).sin())
            })
            .collect()
    };
    let (right_side, left_side, back) = (rhythm(11.0, 11.0), rhythm(11.4, 11.0), rhythm(10.0, 9.0));
    let mut data = background(rng, n, fs, 5.0);
    let (c3, c4, o1, o2) = (spread("C3", 0.36), spread("C4", 0.36), spread("O1", 0.5), spread("O2", 0.5));
    for (k, x) in data.iter_mut().enumerate() {
        for (i, v) in x.iter_mut().enumerate() {
            // the right side of the brain moves the left hand
            *v += c4[k] * right_side[i] * quiet(i, true) + c3[k] * left_side[i] * quiet(i, false) + (o1[k] + o2[k]) * back[i];
        }
    }
    rec.events = cues.iter().map(|(t, left)| event(*t, if *left { "left hand" } else { "right hand" }, Some(4.0))).collect();
    for (name, x) in CAP.iter().zip(data) {
        add(rec, name, SignalType::Eeg, Unit::Microvolt, fs, x);
    }
}

/// Four lights that flicker at 8, 10, 12 and 15 Hz, one after the other.
fn flicker(o: &DemoOptions, rec: &mut Recording, rng: &mut Rng) {
    let (d, fs) = (o.duration_s.unwrap_or(80.0), o.fs.unwrap_or(250.0));
    let n = (d * fs) as usize;
    let mut data = background(rng, n, fs, 5.0);
    let at = spread("O1", 0.55).iter().zip(spread("O2", 0.55)).map(|(a, b)| a + b).collect::<Vec<f64>>();
    let mut t = 2.0;
    let mut k = 0;
    while t + 5.0 < d {
        let hz = [8.0, 12.0, 15.0, 10.0][k % 4];
        rec.events.push(event(t, &format!("{hz} Hz"), Some(5.0)));
        for (c, x) in data.iter_mut().enumerate() {
            for i in (t * fs) as usize..((t + 5.0) * fs) as usize {
                let u = i as f64 / fs - t - 0.12;
                x[i] += at[c] * ramp(u / 0.3) * (2.2 * (2.0 * PI * hz * u).sin() + 0.9 * (4.0 * PI * hz * u + 0.6).sin());
            }
        }
        t += 6.5;
        k += 1;
    }
    for (name, x) in CAP.iter().zip(data) {
        add(rec, name, SignalType::Eeg, Unit::Microvolt, fs, x);
    }
}

/// Bursts between flat stretches, more and more of them flat, then fewer again.
fn anaesthesia(o: &DemoOptions, rec: &mut Recording, rng: &mut Rng) {
    let (d, fs) = (o.duration_s.unwrap_or(300.0), o.fs.unwrap_or(128.0));
    let n = (d * fs) as usize;
    let mut open = vec![0.0; n];
    let mut t = 0.0;
    while t < d {
        // the share of flat EEG: 20% at the ends, 75% in the middle
        let depth = 0.2 + 0.55 * (PI * t / d).sin().powi(2);
        let burst = 1.2 + 1.6 * rng.uniform();
        rec.events.push(event(t, "burst", Some(burst.min(d - t))));
        for i in (t * fs) as usize..(((t + burst) * fs) as usize).min(n) {
            let u = i as f64 / fs - t;
            open[i] = ramp(u / 0.15).min(ramp((burst - u) / 0.25));
        }
        t += burst / (1.0 - depth);
    }
    for (name, size) in [("F3", 1.0), ("F4", 0.94)] {
        let (slow, fast) = (band(&pink(rng, n), 0.8, 4.0, fs), band(&pink(rng, n), 8.0, 14.0, fs));
        let unit = |x: &[f64]| fiduwave_dsp::stats::std(x, 0).max(1e-9);
        let (a, b) = (unit(&slow), unit(&fast));
        let x = (0..n).map(|i| size * open[i] * (42.0 * slow[i] / a + 14.0 * fast[i] / b) + 0.7 * rng.normal()).collect();
        add(rec, name, SignalType::Eeg, Unit::Microvolt, fs, x);
    }
}

/// The eyes follow a point that jumps; electrodes and an eye tracker see it together.
fn eyes(o: &DemoOptions, rec: &mut Recording, rng: &mut Rng) {
    let d = o.duration_s.unwrap_or(60.0);
    let fs = o.fs.unwrap_or(500.0).max(200.0);
    let n = (d * fs) as usize;
    let (mut gx, mut gy) = (vec![0.0; n], vec![0.0; n]);
    let (mut x, mut y) = (0.0, 0.0);
    let mut t = 1.5;
    while t < d - 1.0 {
        let mut next = (x, y);
        while f64::hypot(next.0 - x, next.1 - y) < 4.5 {
            next = ([-12.0, -8.0, -4.0, 0.0, 4.0, 8.0, 12.0][(rng.uniform() * 7.0) as usize], [-4.0, 0.0, 4.0][(rng.uniform() * 3.0) as usize]);
        }
        rec.events.push(event(t, "target jumps", None));
        let size = f64::hypot(next.0 - x, next.1 - y);
        // the eye needs 21 ms and 2.2 ms for every degree (Carpenter 1988)
        let (start, long) = (t + 0.19 + 0.025 * rng.normal().clamp(-2.0, 2.0), 0.021 + 0.0022 * size);
        for i in (start * fs) as usize..n {
            let part = ramp((i as f64 / fs - start) / long);
            gx[i] += (next.0 - x) * part;
            gy[i] += (next.1 - y) * part;
        }
        (x, y) = next;
        t += 1.6 + 1.0 * rng.uniform();
    }
    let mut blinks = Vec::new();
    let mut t = 3.4;
    while t < d - 0.6 {
        // not while the eye jumps
        if rec.events.iter().all(|e| !(-0.35..0.5).contains(&(t - e.time_s))) {
            blinks.push(t);
            t += 2.8 + 2.5 * rng.uniform();
        }
        t += 0.05;
    }
    // slow wander of the gaze between the jumps, and the noise of the tracker
    let (wx, wy) = (band(&pink(rng, n), 0.3, 4.0, fs), band(&pink(rng, n), 0.3, 4.0, fs));
    for i in 0..n {
        gx[i] += 0.05 * wx[i];
        gy[i] += 0.05 * wy[i];
    }
    let electrode = |gaze: &[f64], rng: &mut Rng| -> Vec<f64> {
        let drift = band(&(0..n).map(|_| rng.normal()).collect::<Vec<_>>(), 0.02, 0.1, fs);
        let size = fiduwave_dsp::stats::std(&drift, 0).max(1e-9);
        (0..n).map(|i| 16.0 * gaze[i] + 12.0 * drift[i] / size + 3.0 * rng.normal()).collect()
    };
    let (ex, mut ey) = (electrode(&gx, rng), electrode(&gy, rng));
    stamp(&mut ey, fs, &blinks, 0.0, 0.32, |t| if t < 0.0 { 0.0 } else { 270.0 * (ramp(t / 0.11) - ramp((t - 0.12) / 0.19)) });
    rec.events.extend(blinks.iter().map(|t| event(*t, "blink", Some(0.3))));
    let tracker = |v: &[f64], rng: &mut Rng| -> Vec<f64> { v.iter().map(|v| v + 0.012 * rng.normal()).collect() };
    add(rec, "EOG horizontal", SignalType::Eog, Unit::Microvolt, fs, ex);
    add(rec, "EOG vertical", SignalType::Eog, Unit::Microvolt, fs, ey);
    let (gx, gy) = (tracker(&gx, rng), tracker(&gy, rng));
    add(rec, "Gaze x", SignalType::Gaze, Unit::Degree, fs, gx);
    add(rec, "Gaze y", SignalType::Gaze, Unit::Degree, fs, gy);
}

/// A light every ten seconds makes the pupil narrow by 1.2 mm; the tracker loses it in blinks.
fn pupil(o: &DemoOptions, rec: &mut Recording, rng: &mut Rng) {
    let (d, fs) = (o.duration_s.unwrap_or(120.0), o.fs.unwrap_or(120.0));
    let n = (d * fs) as usize;
    let slow = band(&pink(rng, n), 0.05, 0.4, fs);
    let size = fiduwave_dsp::stats::std(&slow, 0).max(1e-9);
    let mut x: Vec<f64> = (0..n).map(|i| 4.6 + 0.13 * slow[i] / size + 0.008 * rng.normal()).collect();
    let lights: Vec<f64> = (0..(d / 10.0) as usize).map(|k| 4.0 + 10.0 * k as f64).filter(|t| t + 5.0 < d).collect();
    stamp(&mut x, fs, &lights, 0.0, 9.0, |t| {
        let u = t - 0.25;
        if u <= 0.0 { 0.0 } else { -1.2 * (ramp(u / 0.75) - ramp((u - 0.75) / 5.5)) }
    });
    let mut t = 1.7;
    while t < d - 0.5 {
        let long = 0.12 + 0.14 * rng.uniform();
        for (i, v) in x.iter_mut().enumerate().skip((t * fs) as usize).take((long * fs) as usize) {
            // the lid cuts the pupil before it hides it
            let u = i as f64 / fs - t;
            *v = if u < 0.02 || u > long - 0.02 { 0.55 * *v } else { 0.0 };
        }
        rec.events.push(event(t, "blink", Some(long)));
        t += 3.6 + 3.0 * rng.uniform();
    }
    rec.events.extend(lights.iter().map(|t| event(*t, "light", Some(0.2))));
    add(rec, "Pupil", SignalType::Pupil, Unit::Millimetre, fs, x);
}

/// Standing, half a minute of walking with a weak right leg, standing: a sensor at the back and two
/// muscles of the right leg.
fn gait(o: &DemoOptions, rec: &mut Recording, rng: &mut Rng) {
    let d = o.duration_s.unwrap_or(40.0).max(15.0);
    let (fa, fe) = (100.0, o.fs.unwrap_or(1000.0).max(500.0));
    let (from, to) = (0.125 * d, 0.875 * d);
    let mut strikes = vec![from];
    while strikes[strikes.len() - 1] + 0.56 < to {
        let k = strikes.len();
        // the steps after the right heel are a little shorter
        strikes.push(strikes[k - 1] + 0.55 + if k % 2 == 0 { 0.012 } else { -0.012 } + 0.006 * rng.normal());
    }
    rec.events.push(event(from, "walking", Some(strikes[strikes.len() - 1] - from)));
    rec.events.extend(strikes.iter().enumerate().map(|(k, t)| event(*t, if k % 2 == 0 { "right heel strike" } else { "left heel strike" }, None)));
    let n = (d * fa) as usize;
    let (mut up, mut side, mut front) = (Vec::new(), Vec::new(), Vec::new());
    for i in 0..n {
        let t = i as f64 / fa;
        let k = strikes.partition_point(|s| *s <= t);
        let walks = ramp((t - from) / 0.6).min(ramp((strikes[strikes.len() - 1] - t) / 0.6));
        let (step, stride) = match (k.checked_sub(1).and_then(|j| strikes.get(j)), strikes.get(k)) {
            (Some(a), Some(b)) => ((t - a) / (b - a), ((k - 1) % 2) as f64 + (t - a) / (b - a)),
            _ => (0.0, 0.0),
        };
        let since = step * 0.55;
        let shock = 0.16 * (-since / 0.03).exp() * (2.0 * PI * 13.0 * since).sin();
        up.push(
            1.0 + walks * (0.27 * (2.0 * PI * (step - 0.2)).cos() + 0.09 * (4.0 * PI * (step - 0.1)).cos() + 0.09 * (PI * stride).cos() + shock)
                + 0.012 * rng.normal(),
        );
        side.push(0.03 + walks * (0.13 * (PI * stride + 0.4).sin() + 0.04 * (3.0 * PI * stride).sin()) + 0.012 * rng.normal());
        front.push(0.06 + walks * (0.16 * (2.0 * PI * (step + 0.1)).sin() + 0.05 * (PI * stride).sin()) + 0.012 * rng.normal());
    }
    add(rec, "Trunk up", SignalType::Accelerometer, Unit::G, fa, up);
    add(rec, "Trunk side", SignalType::Accelerometer, Unit::G, fa, side);
    add(rec, "Trunk front", SignalType::Accelerometer, Unit::G, fa, front);
    let rights: Vec<f64> = strikes.iter().step_by(2).copied().collect();
    let n = (d * fe) as usize;
    let muscle = |shape: &dyn Fn(f64) -> f64, size: f64, rng: &mut Rng| -> Vec<f64> {
        let raw = band(&(0..n).map(|_| rng.normal()).collect::<Vec<_>>(), 40.0, 180.0, fe);
        let sd = fiduwave_dsp::stats::std(&raw, 0).max(1e-9);
        (0..n)
            .map(|i| {
                let t = i as f64 / fe;
                let k = rights.partition_point(|s| *s <= t);
                let on = match (k.checked_sub(1).and_then(|j| rights.get(j)), rights.get(k)) {
                    (Some(a), Some(b)) => shape((t - a) / (b - a)),
                    _ => 0.0,
                };
                size * (0.03 + on) * raw[i] / sd + 0.004 * rng.normal()
            })
            .collect()
    };
    // the calf pushes off at 45% of the cycle; the shin lifts the foot after it and holds it at the strike
    let calf = muscle(&|u| bell(u - 0.45, 0.07), 0.35, rng);
    let shin = muscle(&|u| bell(u - 0.03, 0.045) + bell(u - 1.03, 0.045) + 0.45 * bell(u - 0.68, 0.06), 0.3, rng);
    add(rec, "Calf (gastrocnemius)", SignalType::Emg, Unit::Millivolt, fe, calf);
    add(rec, "Shin (tibialis anterior)", SignalType::Emg, Unit::Millivolt, fe, shin);
}

/// A hand that trembles five times a second while it rests, and less while it holds a cup.
fn tremor(o: &DemoOptions, rec: &mut Recording, rng: &mut Rng) {
    let (d, fs) = (o.duration_s.unwrap_or(60.0), o.fs.unwrap_or(100.0).max(50.0));
    let n = (d * fs) as usize;
    let sway = band(&pink(rng, n), 0.05, 0.4, fs);
    let size = fiduwave_dsp::stats::std(&sway, 0).max(1e-9);
    let mut phase = 0.0;
    let shake: Vec<f64> = (0..n)
        .map(|i| {
            let t = i as f64 / fs;
            phase += 2.0 * PI * (5.0 + 0.05 * sway[i] / size) / fs;
            let holds = ramp((t - 0.6 * d) / 1.0);
            0.09 * (1.0 + 0.25 * sway[i] / size).max(0.2) * (1.0 - 0.8 * holds) * (phase.sin() + 0.2 * (2.0 * phase).sin())
        })
        .collect();
    rec.events = vec![event(0.0, "hand at rest", Some(0.6 * d)), event(0.6 * d, "holds a cup", Some(0.4 * d))];
    for (name, still, share) in [("Hand x", 0.17, 0.85), ("Hand y", 0.09, 0.45), ("Hand z", 0.98, 0.28)] {
        let slow = band(&pink(rng, n), 0.1, 1.5, fs);
        add(
            rec,
            name,
            SignalType::Accelerometer,
            Unit::G,
            fs,
            (0..n).map(|i| still + share * shake[i] + 0.012 * slow[i] + 0.004 * rng.normal()).collect(),
        );
    }
}

/// Quiet standing with open eyes, then with closed eyes, when the body sways more.
fn balance(o: &DemoOptions, rec: &mut Recording, rng: &mut Rng) {
    let (d, fs) = (o.duration_s.unwrap_or(60.0), o.fs.unwrap_or(100.0));
    let n = (d * fs) as usize;
    rec.events = vec![event(0.0, "eyes open", Some(0.5 * d)), event(0.5 * d, "eyes closed", Some(0.5 * d))];
    for (name, size) in [("COP side", 2.4), ("COP front", 4.2)] {
        let (slow, fast) = (band(&pink(rng, n), 0.05, 0.5, fs), band(&pink(rng, n), 0.5, 2.5, fs));
        let unit = |x: &[f64]| fiduwave_dsp::stats::std(x, 0).max(1e-9);
        let (a, b) = (unit(&slow), unit(&fast));
        let x = (0..n)
            .map(|i| {
                let closed = ramp((i as f64 / fs - 0.5 * d) / 2.0);
                size * (1.0 + 0.7 * closed) * (slow[i] / a + 0.22 * (1.0 + 0.8 * closed) * fast[i] / b) + 0.05 * rng.normal()
            })
            .collect();
        add(rec, name, SignalType::Force, Unit::Millimetre, fs, x);
    }
}

/// A jump of 30 cm by a person of 70 kg, from standing: down, push, flight, landing.
fn jump(o: &DemoOptions, rec: &mut Recording, rng: &mut Rng) {
    let (d, fs) = (o.duration_s.unwrap_or(6.0).max(5.0), o.fs.unwrap_or(1000.0));
    let (mass, height) = (70.0, 0.30);
    let weight = mass * GRAVITY;
    let speed = (2.0 * GRAVITY * height).sqrt();
    // sinking for 0.30 s up to 1.1 m/s, then a push of 0.32 s that turns this into the take-off speed
    let (start, sink, push) = (2.0, 0.30, 0.32);
    let takeoff = start + sink + push;
    let landing = takeoff + 2.0 * speed / GRAVITY;
    let sinks = 1.1;
    // the push grows quickly, stays and ends at the take-off: the area of its shape is 0.75 of the box
    let shape = |u: f64| ramp(u / 0.3) * (1.0 - ramp((u - 0.8) / 0.2));
    let area = (0..1000).map(|i| shape((i as f64 + 0.5) / 1000.0)).sum::<f64>() / 1000.0;
    let force = |t: f64| -> f64 {
        if t < start {
            weight
        } else if t < start + sink {
            weight - mass * sinks / sink * 2.0 * (PI * (t - start) / sink).sin().powi(2)
        } else if t < takeoff {
            weight + mass * (sinks + speed) / (push * area) * shape((t - start - sink) / push)
        } else if t < landing {
            0.0
        } else {
            let u = t - landing;
            weight * (1.0 + 3.2 * (ramp(u / 0.04) - ramp((u - 0.04) / 0.25)) - 0.25 * bell(u - 0.42, 0.09))
        }
    };
    let n = (d * fs) as usize;
    rec.events = vec![event(start, "jump starts", None), event(takeoff, "take-off", None), event(landing, "landing", None)];
    add(rec, "Force", SignalType::Force, Unit::Newton, fs, (0..n).map(|i| force(i as f64 / fs) + 1.5 * rng.normal()).collect());
}

/// Twenty stimuli of a nerve: the direct answer of the muscle after 5 ms and the reflex over the spine
/// after 30 ms.
fn nerve(o: &DemoOptions, rec: &mut Recording, rng: &mut Rng) {
    let (d, fs) = (o.duration_s.unwrap_or(40.0), o.fs.unwrap_or(5000.0).max(2000.0));
    let n = (d * fs) as usize;
    let times: Vec<f64> = (0..(d / 2.0) as usize).map(|k| 1.0 + 2.0 * k as f64).filter(|t| t + 0.1 < d).collect();
    let mut x: Vec<f64> = (0..n).map(|_| 0.012 * rng.normal()).collect();
    let wave = |t: f64, from: f64| -> f64 {
        let u = (t - from) / 0.012;
        if (0.0..1.0).contains(&u) { (2.0 * PI * u).sin() * (PI * u).sin().sqrt() } else { 0.0 }
    };
    for t in &times {
        let (m, h) = (3.0 * (1.0 + 0.03 * rng.normal()), 1.2 * (1.0 + 0.08 * rng.normal()));
        stamp(&mut x, fs, &[*t], 0.0, 0.06, |u| m * wave(u, 0.005) + h * wave(u, 0.030) + if u < 0.0006 { 4.0 * (1.0 - u / 0.0003) } else { 0.0 });
    }
    rec.events = times.iter().map(|t| event(*t, "stimulus", None)).collect();
    add(rec, "Calf (soleus)", SignalType::Emg, Unit::Millivolt, fs, x);
}

/// Four electrodes in a row along the fibres, 10 mm apart; the potentials run past them at 4 m/s.
fn array(o: &DemoOptions, rec: &mut Recording, rng: &mut Rng) {
    let (d, fs) = (o.duration_s.unwrap_or(10.0), o.fs.unwrap_or(2048.0).max(1000.0));
    let n = (d * fs) as usize;
    // many fibres: potentials at random times with random sizes
    let shots: Vec<(f64, f64)> = (0..(d * 160.0) as usize).map(|_| (d * rng.uniform(), 0.10 * rng.normal())).collect();
    for k in 0..4 {
        let late = 0.0025 * k as f64;
        let mut x: Vec<f64> = (0..n).map(|_| 0.006 * rng.normal()).collect();
        for (t, size) in &shots {
            stamp(&mut x, fs, &[t + late], -0.012, 0.012, |u| size * -u / 0.0019 * (0.5 - 0.5 * (u / 0.0019).powi(2)).exp());
        }
        add(rec, &format!("Biceps {}", k + 1), SignalType::Emg, Unit::Millivolt, fs, x);
    }
}

/// ECG and arterial pressure of one person; each mmHg more makes the next interval 12 ms longer.
fn pressure(o: &DemoOptions, rec: &mut Recording, rng: &mut Rng) {
    let (d, fs) = (o.duration_s.unwrap_or(300.0), o.fs.unwrap_or(250.0).max(60.0));
    let usual = 60.0 / o.hr_bpm;
    let mut beats: Vec<(f64, f64, f64)> = Vec::new();
    let mut t = 0.35;
    while t < d + 3.0 {
        let systolic = 120.0 + 4.5 * (2.0 * PI * 0.095 * t).sin() + 2.0 * (2.0 * PI * 0.25 * t).sin() + 0.35 * rng.normal();
        beats.push((t, systolic, 78.0 + 0.45 * (systolic - 120.0) + 0.2 * rng.normal()));
        t += (usual + 0.012 * (systolic - 120.0) + 0.003 * rng.normal()).max(0.35);
    }
    let n = (d * fs) as usize;
    let mut x = vec![0.0; n];
    // the wave needs 0.18 s from the R peak to the wrist
    for w in beats.windows(2) {
        let (foot, next) = (w[0].0 + 0.18, w[1].0 + 0.18);
        let (long, fall) = (next - foot, 0.42);
        let end = (-(long - 0.12) / fall).exp();
        for i in (foot * fs).ceil() as usize..((next * fs).ceil() as usize).min(n) {
            let u = i as f64 / fs - foot;
            let shape = if u < 0.12 { (0.5 * PI * u / 0.12).sin().powi(2) } else { ((-(u - 0.12) / fall).exp() - end) / (1.0 - end) };
            let shape = shape - 0.11 * bell(u - 0.30, 0.017) + 0.07 * bell(u - 0.36, 0.032);
            let low = w[0].2 + (w[1].2 - w[0].2) * u / long;
            x[i] = low + (w[0].1 - low) * shape;
        }
    }
    let first = ((beats[0].0 + 0.18) * fs).ceil() as usize;
    let level = x.get(first).copied().unwrap_or(78.0);
    x[..first.min(n)].fill(level);
    x.iter_mut().for_each(|v| *v += 0.12 * rng.normal());
    let r: Vec<f64> = beats.iter().map(|b| b.0).filter(|t| *t < d).collect();
    rec.events = r.iter().map(|t| event(*t, "beat", None)).collect();
    let ecg = ecg_at(&r, n, fs, 0.012, rng);
    add(rec, "Arterial pressure", SignalType::BloodPressure, Unit::MmHg, fs, x);
    add(rec, "ECG", SignalType::Ecg, Unit::Millivolt, fs, ecg);
}

/// ECG, impedance of the chest and its slope: the valve opens 70 ms after the R peak for 290 ms.
fn impedance(o: &DemoOptions, rec: &mut Recording, rng: &mut Rng) {
    let (d, fs) = (o.duration_s.unwrap_or(60.0), o.fs.unwrap_or(500.0).max(200.0));
    let n = (d * fs) as usize;
    let mut r = vec![0.5];
    while r[r.len() - 1] < d {
        let t = r[r.len() - 1];
        r.push(t + 60.0 / o.hr_bpm + 0.03 * (2.0 * PI * 0.25 * t).sin() + 0.006 * rng.normal());
    }
    r.retain(|t| *t < d);
    let mut slope: Vec<f64> = (0..n).map(|_| 0.02 * rng.normal()).collect();
    stamp(&mut slope, fs, &r, -0.15, 0.62, |t| {
        let atrium = -0.12 * bell(t + 0.055, 0.018);
        let main = if t < 0.07 {
            0.0
        } else if t < 0.15 {
            1.5 * (0.5 * PI * (t - 0.07) / 0.08).sin().powi(2)
        } else if t < 0.36 {
            // from the fastest flow down to the closing of the valve
            1.5 - 2.1 * ((t - 0.15) / 0.21).powf(1.25)
        } else {
            -0.6 * (-(t - 0.36) / 0.022).exp()
        };
        atrium + main + 0.3 * bell(t - 0.47, 0.035)
    });
    let breath: Vec<f64> = (0..n).map(|i| 25.0 + 0.35 * (2.0 * PI * 0.25 * i as f64 / fs).sin() + 0.004 * rng.normal()).collect();
    rec.events = r.iter().map(|t| event(*t, "beat", None)).collect();
    let ecg = ecg_at(&r, n, fs, 0.012, rng);
    add(rec, "dZ/dt", SignalType::Impedance, Unit::OhmPerSecond, fs, slope);
    add(rec, "Z0", SignalType::Impedance, Unit::Ohm, fs, breath);
    add(rec, "ECG", SignalType::Ecg, Unit::Millivolt, fs, ecg);
}

/// A cuff that is pumped up and empties slowly, on an arm with 120 over 80 mmHg.
fn cuff(o: &DemoOptions, rec: &mut Recording, rng: &mut Rng) {
    let (d, fs) = (o.duration_s.unwrap_or(55.0).max(40.0), o.fs.unwrap_or(100.0));
    let n = (d * fs) as usize;
    let fall = (170.0 - 40.0) / (d - 8.0);
    let beat = 60.0 / o.hr_bpm;
    let x = (0..n)
        .map(|i| {
            let t = i as f64 / fs;
            let slow = if t < 6.0 { 170.0 * ramp(t / 6.0) } else { 170.0 - fall * (t - 6.0).max(0.0) }.max(38.0);
            let share: f64 = if slow > 93.0 { 0.55f64.powf(((slow - 93.0) / 27.0).powi(2)) } else { 0.82f64.powf(((93.0 - slow) / 13.0).powi(2)) };
            let u = (t / beat).fract() * beat;
            let pulse = if u < 0.12 { ramp(u / 0.12) } else { 1.0 - ramp((u - 0.12) / (beat - 0.14)) };
            slow + if t > 6.0 { 2.4 * share * pulse } else { 0.0 } + 0.03 * rng.normal()
        })
        .collect();
    rec.events = vec![event(0.0, "pump", Some(6.0)), event(6.0, "deflation", Some(d - 6.0))];
    add(rec, "Cuff pressure", SignalType::BloodPressure, Unit::MmHg, fs, x);
}

/// Quiet breathing, a full breath in, then everything out as fast as possible: 4.8 L.
fn spirometry(o: &DemoOptions, rec: &mut Recording, rng: &mut Rng) {
    let (d, fs) = (o.duration_s.unwrap_or(30.0).max(26.0), o.fs.unwrap_or(100.0));
    let n = (d * fs) as usize;
    let deep = 12.0;
    let blow = deep + 2.2;
    // positive while breathing out, as in the flow-volume loop of a lung laboratory
    let flow = |t: f64| -> f64 {
        if t < deep {
            // half a litre in two seconds
            -0.5 * PI / 4.0 * (2.0 * PI * 0.25 * t).sin()
        } else if t < blow {
            -4.6 * PI / 4.4 * (PI * (t - deep) / 2.2).sin()
        } else if t < blow + 7.5 {
            let u = t - blow;
            4.8 / 0.55 * (-u / 0.55).exp() * (1.0 - (-u / 0.035).exp()) * 1.068 + 0.0008
        } else {
            -0.6 * PI / 4.0 * (2.0 * PI * 0.25 * (t - blow - 7.5)).sin()
        }
    };
    rec.events =
        vec![event(0.0, "quiet breathing", Some(deep)), event(deep, "full breath in", Some(2.2)), event(blow, "forced breath out", Some(7.5))];
    add(rec, "Flow", SignalType::Airflow, Unit::LitrePerSecond, fs, (0..n).map(|i| flow(i as f64 / fs) + 0.002 * rng.normal()).collect());
}

/// Carbon dioxide and flow of a person who breathes 14 times a minute.
fn capnogram(o: &DemoOptions, rec: &mut Recording, rng: &mut Rng) {
    let (d, fs) = (o.duration_s.unwrap_or(120.0), o.fs.unwrap_or(50.0));
    let n = (d * fs) as usize;
    let (mut co2, mut flow) = (vec![0.0; n], vec![0.0; n]);
    let mut t = 0.4;
    while t < d {
        let long = 60.0 / 14.0 * (1.0 + 0.03 * rng.normal());
        let (inhale, tidal) = (0.4 * long, 0.48 * (1.0 + 0.05 * rng.normal()));
        rec.events.push(event(t, "breath in", Some(inhale)));
        let exhale = long - inhale;
        for i in (t * fs).ceil() as usize..(((t + long) * fs).ceil() as usize).min(n) {
            let u = i as f64 / fs - t;
            if u < inhale {
                flow[i] = tidal * PI / (2.0 * inhale) * (PI * u / inhale).sin();
            } else {
                let v = u - inhale;
                // the breath out is fast at the start
                let k = exhale / 3.2;
                flow[i] = -tidal * v / (k * k) * (-v / k).exp() / (1.0 - (1.0 + exhale / k) * (-exhale / k).exp());
            }
            // the gas needs a moment to reach the sensor: the plateau ends with the next breath in
            let v = u - inhale - 0.25;
            if v > 0.0 {
                co2[i] = ramp(v / 0.35) * (38.0 - 3.0 * (1.0 - v / (exhale - 0.25)).max(0.0));
            } else if u < 0.3 {
                co2[i] = 38.0 * (1.0 - ramp((u - 0.02) / 0.24));
            }
        }
        t += long;
    }
    // before the first breath the sensor sees the air of the room
    co2[..((0.4 + 0.3) * fs) as usize].fill(0.0);
    co2.iter_mut().for_each(|v| *v = (*v + 0.12 * rng.normal()).max(0.0));
    flow.iter_mut().for_each(|v| *v += 0.004 * rng.normal());
    add(rec, "CO2", SignalType::Capnogram, Unit::MmHg, fs, co2);
    add(rec, "Flow", SignalType::Airflow, Unit::LitrePerSecond, fs, flow);
}

/// Two hours of sleep in which the breath stops now and then, and the oxygen falls after it.
fn night_oxygen(o: &DemoOptions, rec: &mut Recording, rng: &mut Rng) {
    let (d, fs) = (o.duration_s.unwrap_or(7200.0).max(600.0), 1.0);
    let n = (d * fs) as usize;
    let slow = band(&pink(rng, n), 0.0005, 0.004, fs);
    let sd = fiduwave_dsp::stats::std(&slow, 0).max(1e-9);
    let mut x: Vec<f64> = (0..n).map(|i| 96.2 + 0.35 * (slow[i] / sd).clamp(-2.0, 2.0)).collect();
    let fb = 8.0;
    let nb = (d * fb) as usize;
    let mut open = vec![1.0; nb];
    let mut t = 150.0;
    while t + 150.0 < d {
        let (pause, drop) = (18.0 + 14.0 * rng.uniform(), 4.5 + 4.5 * rng.uniform());
        rec.events.push(event(t, "breathing stops", Some(pause)));
        for (i, v) in open.iter_mut().enumerate().skip((t * fb) as usize).take((pause * fb) as usize) {
            let u = i as f64 / fb - t;
            *v = 1.0 - 0.96 * ramp(u / 1.5).min(ramp((pause - u) / 1.0));
        }
        // the blood reaches the finger some 15 s later
        let start = t + 14.0;
        rec.events.push(event(start, "desaturation", Some(pause + 20.0)));
        stamp(&mut x, fs, &[start], 0.0, 80.0, |u| -drop * (ramp(u / (pause + 6.0)) - ramp((u - pause - 6.0) / 16.0)));
        t += 160.0 + 260.0 * rng.uniform();
    }
    let breath = (0..nb).map(|i| open[i] * (2.0 * PI * 0.24 * i as f64 / fb).sin() + 0.03 * rng.normal()).collect();
    add(rec, "SpO2", SignalType::OxygenSaturation, Unit::Percent, fs, x.iter().map(|v| v.min(100.0).round()).collect());
    add(rec, "Nasal flow", SignalType::Respiration, Unit::Au, fb, breath);
}

/// Eight hours of sleep: the stages of a usual night and an EEG that changes with them.
fn sleep(o: &DemoOptions, rec: &mut Recording, rng: &mut Rng) {
    let fs = o.fs.unwrap_or(64.0).clamp(64.0, 256.0);
    // stage and minutes, cycle by cycle: deep sleep in the first half, REM sleep in the second
    let night: [(usize, f64); 33] = [
        (0, 14.0),
        (1, 5.0),
        (2, 14.0),
        (3, 32.0),
        (2, 9.0),
        (5, 7.0),
        (1, 2.0),
        (2, 22.0),
        (3, 26.0),
        (2, 12.0),
        (5, 16.0),
        (0, 3.5),
        (1, 4.0),
        (2, 38.0),
        (3, 11.0),
        (2, 14.0),
        (5, 24.0),
        (1, 2.0),
        (2, 44.0),
        (0, 2.0),
        (1, 3.0),
        (2, 12.0),
        (5, 33.0),
        (0, 5.0),
        (1, 6.0),
        (2, 36.0),
        (5, 38.0),
        (1, 3.0),
        (2, 14.0),
        (0, 1.5),
        (1, 5.0),
        (2, 7.0),
        (0, 11.0),
    ];
    let full: f64 = night.iter().map(|s| s.1).sum::<f64>() * 60.0;
    let d = o.duration_s.unwrap_or(full).clamp(1800.0, full);
    let epochs = (d / 30.0) as usize;
    let mut codes = Vec::with_capacity(epochs);
    for (stage, minutes) in night {
        codes.extend(std::iter::repeat_n(stage, (minutes * 2.0) as usize));
    }
    codes.truncate(epochs);
    let n = (epochs as f64 * 30.0 * fs) as usize;
    let per = (30.0 * fs) as usize;
    let white: Vec<f64> = (0..n).map(|_| rng.normal()).collect();
    let part = |lo: f64, hi: f64, shift: usize| -> Vec<f64> {
        let turned: Vec<f64> = white[shift..].iter().chain(&white[..shift]).copied().collect();
        let y = band(&turned, lo, hi, fs);
        let sd = fiduwave_dsp::stats::std(&y, 0).max(1e-9);
        y.into_iter().map(|v| v / sd).collect()
    };
    let (delta, theta, alpha, spindle, beta) =
        (part(0.6, 2.0, 0), part(4.0, 7.5, n / 5), part(8.5, 11.0, 2 * n / 5), part(12.0, 14.5, 3 * n / 5), part(16.0, 28.0, 4 * n / 5));
    // µV of delta, theta, alpha, spindles and beta in wake, N1, N2, N3 and REM
    const SIZES: [[f64; 5]; 6] = [
        [5.0, 4.0, 16.0, 0.0, 4.5],
        [8.0, 9.0, 4.0, 0.0, 3.0],
        [17.0, 9.0, 2.5, 13.0, 1.8],
        [46.0, 9.0, 2.0, 5.0, 1.0],
        [46.0, 9.0, 2.0, 5.0, 1.0],
        [8.0, 9.5, 3.0, 0.0, 3.5],
    ];
    let sway = band(&pink(rng, n / 16 + 64), 0.02, 0.1, fs / 16.0);
    let unit = fiduwave_dsp::stats::std(&sway, 0).max(1e-9);
    let mut now = SIZES[codes[0]];
    let eeg: Vec<f64> = (0..n)
        .map(|i| {
            let target = SIZES[codes[i / per]];
            for k in 0..5 {
                now[k] += (target[k] - now[k]) / (4.0 * fs);
            }
            let mood = (0.25 * sway[i / 16] / unit).exp();
            // spindles come every few seconds and last about one
            let t = i as f64 / fs;
            let burst = bell((t / 5.3).fract() * 5.3 - 2.0, 0.35);
            mood * (now[0] * delta[i] + now[1] * theta[i] + now[2] * alpha[i] + now[4] * beta[i]) + 1.6 * now[3] * burst * spindle[i]
        })
        .collect();
    let name = |code: usize| ["W", "N1", "N2", "N3", "N3", "R"][code];
    let mut start = 0;
    for k in 1..=codes.len() {
        if k == codes.len() || codes[k] != codes[start] {
            rec.events.push(event(30.0 * start as f64, &format!("Sleep stage {}", name(codes[start])), Some(30.0 * (k - start) as f64)));
            start = k;
        }
    }
    add(rec, "EEG C4-M1", SignalType::Eeg, Unit::Microvolt, fs, eeg);
    add(rec, "Sleep stage", SignalType::SleepStage, Unit::Au, 1.0 / 30.0, codes.iter().map(|c| *c as f64).collect());
}

/// Seven days on the wrist from noon to noon: awake from 7 to 23 o'clock.
fn actigraphy(o: &DemoOptions, rec: &mut Recording, rng: &mut Rng) {
    let days = (o.duration_s.unwrap_or(7.0 * 86_400.0) / 86_400.0).round().max(2.0);
    let fs = 1.0 / 60.0;
    let n = (days * 1440.0) as usize;
    let slow = band(&pink(rng, n), fs / 90.0, fs / 12.0, fs);
    let sd = fiduwave_dsp::stats::std(&slow, 0).max(1e-9);
    let (mut counts, mut skin) = (Vec::with_capacity(n), Vec::with_capacity(n));
    for i in 0..n {
        let hour = (12.0 + i as f64 / 60.0).rem_euclid(24.0);
        let day = ((12.0 + i as f64 / 60.0) / 24.0) as usize;
        // bed and rising time move a little from day to day
        let shift = 0.35 * (2.4 * day as f64).sin();
        let awake = hour > 7.0 + shift && hour < 23.0 + shift;
        let v = if awake {
            let level = 230.0 + 130.0 * (PI * (hour - 7.0) / 16.0).sin();
            (level * (0.55 * slow[i] / sd + 0.35 * rng.normal()).exp()).min(3000.0)
        } else if rng.uniform() < 0.05 {
            60.0 * rng.uniform()
        } else {
            3.0 * rng.uniform()
        };
        counts.push(v.round());
        // the skin of the wrist is warmest in the night
        skin.push(33.6 + 1.1 * (2.0 * PI * (hour - 3.0) / 24.0).cos() + 0.2 * slow[i] / sd + 0.05 * rng.normal());
    }
    rec.metadata.context.insert("start of the recording".into(), "12:00".into());
    for k in 0..days as usize {
        rec.events.push(event(86_400.0 * k as f64 + 11.0 * 3600.0, "lights out", None));
        rec.events.push(event(86_400.0 * k as f64 + 19.0 * 3600.0, "gets up", None));
    }
    add(rec, "Activity", SignalType::Activity, Unit::Count, fs, counts);
    add(rec, "Skin temperature", SignalType::Temperature, Unit::Celsius, fs, skin);
}

/// Fourteen days of glucose from midnight, one value every five minutes, with three meals a day.
fn glucose(o: &DemoOptions, rec: &mut Recording, rng: &mut Rng) {
    let days = (o.duration_s.unwrap_or(14.0 * 86_400.0) / 86_400.0).round().max(1.0);
    let fs = 1.0 / 300.0;
    let n = (days * 288.0) as usize;
    let slow = band(&pink(rng, n), fs / 200.0, fs / 20.0, fs);
    let sd = fiduwave_dsp::stats::std(&slow, 0).max(1e-9);
    let mut x: Vec<f64> = (0..n).map(|i| 112.0 + 9.0 * slow[i] / sd + 9.0 * (2.0 * PI * (i as f64 / 288.0 - 0.25)).cos()).collect();
    for day in 0..days as usize {
        for (hour, size) in [(7.8, 62.0), (12.9, 80.0), (19.1, 92.0)] {
            let t = 86_400.0 * day as f64 + 3600.0 * (hour + 0.4 * rng.normal());
            let size = size * (1.0 + 0.35 * rng.normal()).max(0.2);
            rec.events.push(event(t, "meal", None));
            // up within an hour, down over three
            stamp(&mut x, fs, &[t], 0.0, 6.0 * 3600.0, |u| {
                let u = u / 3600.0;
                size * (u / 0.95) * (1.0 - u / 0.95).exp() * 1.05
            });
        }
        // some nights the glucose falls too low
        if rng.uniform() < 0.45 {
            stamp(&mut x, fs, &[86_400.0 * day as f64 + 3600.0 * (2.5 + rng.uniform())], -7200.0, 7200.0, |u| -58.0 * bell(u, 2200.0));
        }
    }
    // the sensor is changed once and loses a few hours
    let lost = (0.52 * n as f64) as usize;
    let data = x
        .iter()
        .enumerate()
        .map(|(i, v)| if (lost..lost + 26).contains(&i) { f64::NAN } else { (v + 1.8 * rng.normal()).clamp(40.0, 400.0).round() })
        .collect();
    rec.metadata.context.insert("start of the recording".into(), "00:00".into());
    add(rec, "Glucose", SignalType::Glucose, Unit::MilligramPerDecilitre, fs, data);
}

/// Forty minutes over the stomach: three waves a minute, for a while six.
fn stomach(o: &DemoOptions, rec: &mut Recording, rng: &mut Rng) {
    let (d, fs) = (o.duration_s.unwrap_or(2400.0).max(1200.0), o.fs.unwrap_or(4.0).max(1.0));
    let n = (d * fs) as usize;
    let (a, b) = (0.6 * d, 0.76 * d);
    rec.events.push(event(a, "fast waves", Some(b - a)));
    let slow = band(&pink(rng, n), 0.002, 0.02, fs);
    let sd = fiduwave_dsp::stats::std(&slow, 0).max(1e-9);
    let mut phase = 0.0;
    let x = (0..n)
        .map(|i| {
            let t = i as f64 / fs;
            let fast = ramp((t - a) / 20.0).min(ramp((b - t) / 20.0));
            phase += 2.0 * PI * (3.0 + 3.0 * fast + 0.08 * slow[i] / sd) / 60.0 / fs;
            130.0 * (1.0 - 0.35 * fast) * (1.0 + 0.15 * slow[i] / sd) * phase.sin()
                + 25.0 * slow[i] / sd
                + 22.0 * (2.0 * PI * 0.25 * t).sin()
                + 12.0 * rng.normal()
        })
        .collect();
    add(rec, "EGG", SignalType::Egg, Unit::Microvolt, fs, x);
}
