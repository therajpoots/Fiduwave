//! Segmentation: fixed, sliding, event-locked and beat-locked windows (X11).

use serde::{Deserialize, Serialize};

/// A window in samples `[start, end)` with its start time in seconds.
#[derive(Clone, Debug, PartialEq, Serialize, Deserialize)]
pub struct Segment {
    pub start: usize,
    pub end: usize,
    pub start_s: f64,
    pub label: Option<String>,
}

impl Segment {
    pub fn len(&self) -> usize {
        self.end - self.start
    }
    pub fn is_empty(&self) -> bool {
        self.end <= self.start
    }
}

/// Non-overlapping fixed windows of `window_s` seconds. The last partial window is dropped
/// unless `keep_partial` is set.
pub fn fixed(n: usize, fs: f64, window_s: f64, keep_partial: bool) -> Vec<Segment> {
    sliding(n, fs, window_s, window_s, keep_partial)
}

/// Sliding windows with a step of `step_s` seconds.
pub fn sliding(n: usize, fs: f64, window_s: f64, step_s: f64, keep_partial: bool) -> Vec<Segment> {
    let w = ((window_s * fs).round() as usize).max(1);
    let step = ((step_s * fs).round() as usize).max(1);
    let mut out = Vec::new();
    let mut start = 0;
    while start < n {
        let end = start + w;
        if end <= n {
            out.push(Segment { start, end, start_s: start as f64 / fs, label: None });
        } else if keep_partial && start < n {
            out.push(Segment { start, end: n, start_s: start as f64 / fs, label: None });
            break;
        } else {
            break;
        }
        start += step;
    }
    out
}

/// Windows locked to events: `[event - before_s, event + after_s)`; windows that leave the signal are skipped.
pub fn event_locked(n: usize, fs: f64, event_times_s: &[f64], before_s: f64, after_s: f64) -> Vec<Segment> {
    let before = (before_s * fs).round() as i64;
    let after = (after_s * fs).round() as i64;
    event_times_s
        .iter()
        .filter_map(|&t| {
            let c = (t * fs).round() as i64;
            let a = c - before;
            let b = c + after;
            if a < 0 || b > n as i64 || b <= a {
                None
            } else {
                Some(Segment { start: a as usize, end: b as usize, start_s: a as f64 / fs, label: None })
            }
        })
        .collect()
}

/// Beat-locked windows around sample indices (for template beats).
pub fn beat_locked(n: usize, fs: f64, beat_idx: &[usize], before_s: f64, after_s: f64) -> Vec<Segment> {
    let times: Vec<f64> = beat_idx.iter().map(|&i| i as f64 / fs).collect();
    event_locked(n, fs, &times, before_s, after_s)
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn fixed_windows_count() {
        let s = fixed(1000, 100.0, 2.5, false);
        assert_eq!(s.len(), 4);
        assert_eq!(s[3].end, 1000);
        let s = sliding(1000, 100.0, 2.0, 1.0, false);
        assert_eq!(s.len(), 9);
    }

    #[test]
    fn event_windows_skip_edges() {
        let s = event_locked(1000, 100.0, &[0.5, 5.0, 9.9], 1.0, 1.0);
        assert_eq!(s.len(), 1);
        assert_eq!(s[0].start, 400);
        assert_eq!(s[0].end, 600);
    }
}
