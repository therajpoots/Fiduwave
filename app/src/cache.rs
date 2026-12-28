//! Per-window caches so that nothing heavy is recomputed on every frame: the timeline keeps its
//! tracks with a min/max pyramid (O(columns) decimation whatever the recording length), and the
//! spectrum, histogram and figure windows keep their derived data keyed by the run they came from.

use fiduwave_signal_model::{Channel, QualityStrip};

/// Hierarchical min/max blocks over a channel: level `k` holds blocks of `8 << k` samples with
/// their minimum, maximum and the sample indices where they occur.
pub struct MinMaxPyramid {
    levels: Vec<Vec<Block>>,
}

#[derive(Clone, Copy)]
struct Block {
    min: f32,
    max: f32,
    imin: u32,
    imax: u32,
}

const BASE_BLOCK: usize = 8;

impl MinMaxPyramid {
    pub fn new(data: &[f64]) -> Self {
        let mut levels: Vec<Vec<Block>> = Vec::new();
        if data.len() >= BASE_BLOCK {
            let first: Vec<Block> = data
                .chunks(BASE_BLOCK)
                .enumerate()
                .map(|(b, chunk)| {
                    let mut blk = Block { min: f32::INFINITY, max: f32::NEG_INFINITY, imin: (b * BASE_BLOCK) as u32, imax: (b * BASE_BLOCK) as u32 };
                    for (k, v) in chunk.iter().enumerate() {
                        let v = *v as f32;
                        if v.is_finite() {
                            if v < blk.min {
                                blk.min = v;
                                blk.imin = (b * BASE_BLOCK + k) as u32;
                            }
                            if v > blk.max {
                                blk.max = v;
                                blk.imax = (b * BASE_BLOCK + k) as u32;
                            }
                        }
                    }
                    blk
                })
                .collect();
            levels.push(first);
            while levels.last().map(|l| l.len() > 1).unwrap_or(false) {
                let prev = levels.last().unwrap();
                let next: Vec<Block> = prev
                    .chunks(2)
                    .map(|pair| {
                        let mut blk = pair[0];
                        for b in &pair[1..] {
                            if b.min < blk.min {
                                blk.min = b.min;
                                blk.imin = b.imin;
                            }
                            if b.max > blk.max {
                                blk.max = b.max;
                                blk.imax = b.imax;
                            }
                        }
                        blk
                    })
                    .collect();
                levels.push(next);
            }
        }
        MinMaxPyramid { levels }
    }

    /// Finite minimum and maximum of the whole channel.
    pub fn range(&self, data: &[f64]) -> (f64, f64) {
        let (mut lo, mut hi) = (f64::INFINITY, f64::NEG_INFINITY);
        if let Some(top) = self.levels.last() {
            for b in top {
                lo = lo.min(b.min as f64);
                hi = hi.max(b.max as f64);
            }
            // the tail that did not fill a base block
            let covered = self.levels[0].len() * BASE_BLOCK;
            for v in data.iter().skip(covered) {
                if v.is_finite() {
                    lo = lo.min(*v);
                    hi = hi.max(*v);
                }
            }
        } else {
            for v in data {
                if v.is_finite() {
                    lo = lo.min(*v);
                    hi = hi.max(*v);
                }
            }
        }
        if lo.is_finite() && hi.is_finite() { (lo, hi) } else { (0.0, 1.0) }
    }

    /// Smallest and largest finite value from sample `i0` to sample `i1`, both included.
    pub fn range_between(&self, data: &[f64], i0: usize, i1: usize) -> Option<(f64, f64)> {
        let (mut lo, mut hi) = (f64::INFINITY, f64::NEG_INFINITY);
        let end = (i1 + 1).min(data.len());
        let mut i = i0;
        while i < end {
            // the largest block that begins here and lies inside
            let block = (0..self.levels.len()).rev().map(|k| (k, BASE_BLOCK << k)).find(|(_, size)| i % size == 0 && i + size <= end);
            let (a, b, size) = match block {
                Some((k, size)) => (self.levels[k][i / size].min as f64, self.levels[k][i / size].max as f64, size),
                None => (data[i], data[i], 1),
            };
            if a <= b {
                (lo, hi) = (lo.min(a), hi.max(b));
            }
            i += size;
        }
        (lo.is_finite() && hi.is_finite()).then_some((lo, hi))
    }

    /// Min/max decimation of the visible window into about `width_px` columns; exact values come
    /// from the samples (the pyramid only says where the extremes are).
    pub fn decimate(&self, ch: &Channel, x0: f64, x1: f64, width_px: f64, map: impl Fn(f64) -> f64) -> Vec<[f64; 2]> {
        let n = ch.len();
        if n == 0 {
            return Vec::new();
        }
        let i0 = ch.index_of(x0.max(ch.start_s));
        let i1 = ch.index_of(x1).min(n - 1);
        if i1 <= i0 {
            return Vec::new();
        }
        let span = i1 - i0 + 1;
        let per_col = ((span as f64 / width_px).ceil() as usize).max(1);
        let mut out = Vec::with_capacity(2 * span / per_col + 2);
        if per_col <= 2 {
            for k in i0..=i1 {
                out.push([ch.time_of(k), map(ch.data[k])]);
            }
            return out;
        }
        // the deepest level whose blocks fit at least twice into a column
        let mut level: Option<usize> = None;
        let mut block = BASE_BLOCK;
        for (k, _) in self.levels.iter().enumerate() {
            if 2 * (BASE_BLOCK << k) <= per_col {
                level = Some(k);
                block = BASE_BLOCK << k;
            } else {
                break;
            }
        }
        let mut i = i0;
        while i <= i1 {
            let end = (i + per_col).min(i1 + 1);
            let (mut mn, mut mx, mut imn, mut imx) = (f64::INFINITY, f64::NEG_INFINITY, i, i);
            match level {
                Some(k) => {
                    let blocks = &self.levels[k];
                    let b0 = i / block;
                    let b1 = ((end - 1) / block).min(blocks.len().saturating_sub(1));
                    for b in &blocks[b0..=b1.max(b0)] {
                        if (b.min as f64) < mn {
                            mn = ch.data[b.imin as usize];
                            imn = b.imin as usize;
                        }
                        if (b.max as f64) > mx {
                            mx = ch.data[b.imax as usize];
                            imx = b.imax as usize;
                        }
                    }
                    // samples past the last full base block
                    let covered = blocks.len() * block;
                    for k in i.max(covered)..end {
                        let v = ch.data[k];
                        if v < mn {
                            mn = v;
                            imn = k;
                        }
                        if v > mx {
                            mx = v;
                            imx = k;
                        }
                    }
                }
                None => {
                    for k in i..end {
                        let v = ch.data[k];
                        if v < mn {
                            mn = v;
                            imn = k;
                        }
                        if v > mx {
                            mx = v;
                            imx = k;
                        }
                    }
                }
            }
            if mn.is_finite() && mx.is_finite() {
                if imn <= imx {
                    out.push([ch.time_of(imn), map(mn)]);
                    out.push([ch.time_of(imx), map(mx)]);
                } else {
                    out.push([ch.time_of(imx), map(mx)]);
                    out.push([ch.time_of(imn), map(mn)]);
                }
            } else {
                // nothing was recorded here: the line must stop instead of bridging the gap
                out.push([ch.time_of(i), f64::NAN]);
            }
            i = end;
        }
        out
    }
}

/// One stacked track of the timeline with its pyramid.
pub struct Track {
    pub name: String,
    pub ch: Channel,
    /// The range the lane shows: the values without rare spikes, so one artifact cannot flatten the rest.
    pub lo: f64,
    pub hi: f64,
    pub pyramid: MinMaxPyramid,
}

impl Track {
    pub fn new(name: String, ch: Channel) -> Self {
        let pyramid = MinMaxPyramid::new(&ch.data);
        let (min, max) = pyramid.range(&ch.data);
        let step = (ch.data.len() / 40_000).max(1);
        let mut some: Vec<f64> = ch.data.iter().step_by(step).copied().filter(|v| v.is_finite()).collect();
        some.sort_unstable_by(f64::total_cmp);
        let at = |q: f64| some[((some.len() - 1) as f64 * q) as usize];
        // in a short signal one sample can be the message, such as the picture in which a head moved
        let (lo, hi) = if some.len() >= 5000 {
            let (a, b) = (at(0.001), at(0.999));
            let margin = 0.12 * (b - a);
            ((a - margin).max(min), (b + margin).min(max))
        } else {
            (min, max)
        };
        let (lo, hi) = if hi > lo { (lo, hi) } else { (min, max) };
        Track { name, ch, lo, hi, pyramid }
    }

    /// The range in which the lane shows the time from `x0` to `x1`: what is seen there fills the
    /// lane. `before` is the range that is on the screen; it stays while it still fits, so that the
    /// scale does not tremble while the signal moves.
    pub fn range_for(&self, x0: f64, x1: f64, before: Option<(f64, f64)>) -> (f64, f64) {
        let ch = &self.ch;
        let whole = (self.lo, self.hi);
        if ch.is_empty() || !(self.hi > self.lo) {
            return whole;
        }
        let last = ch.len() - 1;
        let Some((mut a, mut b)) = self.pyramid.range_between(&ch.data, ch.index_of(x0.max(ch.start_s)), ch.index_of(x1).min(last)) else {
            return whole;
        };
        // from far away one artifact must not flatten the rest; from near it is what one looks at
        if x1 - x0 > (0.1 * ch.duration_s()).max(30.0) && a.max(self.lo) < b.min(self.hi) {
            (a, b) = (a.max(self.lo), b.min(self.hi));
        }
        // a quiet stretch stays quiet
        let least = 0.2 * (self.hi - self.lo);
        if b - a < least {
            let middle = 0.5 * (a + b);
            (a, b) = (middle - 0.5 * least, middle + 0.5 * least);
        }
        match before {
            Some((l, h)) if a >= l && b <= h && b - a > 0.6 * (h - l) => (l, h),
            _ => (a - 0.04 * (b - a), b + 0.04 * (b - a)),
        }
    }
}

/// Something that a step found in the signal; a moment has the length 0.
pub struct Found {
    pub at: f64,
    pub length: f64,
    pub name: String,
}

/// Everything the timeline draws, rebuilt only when the run, the selection or the channel changes.
pub struct TimelineCache {
    pub key: String,
    pub tracks: Vec<Track>,
    /// Raw minus processed, drawn under the processed track in before/after mode.
    pub removed: Option<Track>,
    /// Beats, breaths or pulses in seconds, and whether they lie on the first lane: a rate or an
    /// envelope computed from them is another signal.
    pub peaks: Vec<f64>,
    pub peaks_on_first: bool,
    /// What the chosen step found: moments and stretches of time with a name.
    pub found: Vec<Found>,
    /// The strip and the second at which its first window starts.
    pub quality: Option<(QualityStrip, f64)>,
    pub multi: bool,
    /// The processed track is the cleaned recording, not something computed from it.
    pub cleaned: bool,
    /// The step that made the first track, when it is not the recording: a generated signal or the
    /// answer of a system has a time axis of its own.
    pub origin: Option<String>,
}

/// A computed histogram (edges, counts, summary) for the histogram window.
pub struct HistogramData {
    pub key: String,
    pub edges: Vec<f64>,
    pub counts: Vec<usize>,
    pub describe: fiduwave_dsp::stats::Describe,
    pub n: usize,
    pub unit: String,
    pub name: String,
}

/// A computed spectrum (frequency, dB) for the spectrum window.
pub struct SpectrumData {
    pub key: String,
    pub points: Vec<[f64; 2]>,
    pub label: String,
}

#[cfg(test)]
mod tests {
    use super::*;
    use fiduwave_signal_model::{SignalType, Unit};

    /// Ten minutes of a small beat with a loud second in the middle.
    fn track() -> Track {
        let fs = 100.0;
        let data = (0..60_000)
            .map(|i| {
                let t = i as f64 / fs;
                let beat = if i % 80 < 3 { 1.0 } else { 0.05 * (0.3 * t).sin() };
                if (300.0..300.4).contains(&t) { 40.0 * (60.0 * t).sin() } else { beat }
            })
            .collect();
        Track::new("ECG".into(), Channel::new("ECG", SignalType::Ecg, Unit::Millivolt, fs, data))
    }

    #[test]
    fn the_range_of_a_stretch_is_exact() {
        let mut data: Vec<f64> = (0..10_007).map(|i| ((i * 7919) % 1009) as f64 - 500.0).collect();
        data[4000..4100].fill(f64::NAN);
        let pyramid = MinMaxPyramid::new(&data);
        for (a, b) in [(0, 10_006), (0, 0), (3, 9), (17, 5000), (3999, 4100), (9_990, 10_006), (8, 15), (5, 100_000)] {
            let part = data[a..=b.min(10_006)].iter().copied().filter(|v| v.is_finite());
            let (lo, hi) = part.fold((f64::INFINITY, f64::NEG_INFINITY), |(l, h), v| (l.min(v), h.max(v)));
            assert_eq!(pyramid.range_between(&data, a, b), Some((lo, hi)), "{a} to {b}");
        }
        assert_eq!(pyramid.range_between(&data, 4010, 4050), None);
    }

    #[test]
    fn what_is_seen_fills_its_lane() {
        let t = track();
        let span = |r: (f64, f64)| r.1 - r.0;
        // near a beat, near the loud second, and from far away
        assert!((1.0..1.3).contains(&span(t.range_for(10.0, 20.0, None))));
        assert!((70.0..90.0).contains(&span(t.range_for(295.0, 305.0, None))));
        assert!(span(t.range_for(0.0, 600.0, None)) < 5.0);
        // the scale stays while the signal moves, and follows when it no longer fits
        let first = t.range_for(10.0, 20.0, None);
        assert_eq!(t.range_for(12.0, 22.0, Some(first)), first);
        let loud = t.range_for(295.0, 305.0, Some(first));
        assert!(span(loud) > 70.0);
        assert!(span(t.range_for(310.0, 320.0, Some(loud))) < 1.3);
    }
}
