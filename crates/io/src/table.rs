//! Rows and columns before they become a recording, for text files and spreadsheets alike: where the
//! numbers begin, what the columns are called, which one is the time, and what the lines above say
//! about the sampling rate.

use crate::guess::{guess_signal_type, guess_unit_from_name, words};
use crate::{ImportOptions, IoError, IoResult, check_sampling_rate, places_on_grid, spread_on_grid};
use fiduwave_signal_model::{Channel, Event, EventSource, Recording, Unit};
use std::borrow::Cow;
use std::path::Path;

/// One field of a row.
#[derive(Debug, Clone, PartialEq)]
pub enum Cell<'a> {
    Empty,
    Number(f64),
    /// A clock time or a date with a time, in seconds.
    Clock(f64),
    Text(Cow<'a, str>),
}

impl<'a> Cell<'a> {
    pub fn parse(text: &'a str) -> Cell<'a> {
        let t = text.trim().trim_matches('"').trim();
        if t.is_empty() || t.eq_ignore_ascii_case("nan") || t.eq_ignore_ascii_case("na") || t.eq_ignore_ascii_case("n/a") {
            return Cell::Empty;
        }
        if let Some(v) = number(t) {
            return Cell::Number(v);
        }
        clock(t).map_or(Cell::Text(Cow::Borrowed(t)), Cell::Clock)
    }

    fn value(&self) -> f64 {
        match self {
            Cell::Number(v) | Cell::Clock(v) => *v,
            _ => f64::NAN,
        }
    }

    fn is_value(&self) -> bool {
        matches!(self, Cell::Number(_) | Cell::Clock(_))
    }

    fn text(&self) -> Option<&str> {
        if let Cell::Text(t) = self { Some(t) } else { None }
    }

    /// As it stood in the file, roughly.
    fn shown(&self) -> String {
        match self {
            Cell::Empty => String::new(),
            Cell::Number(v) | Cell::Clock(v) => v.to_string(),
            Cell::Text(t) => t.to_string(),
        }
    }
}

/// A number with a decimal point or a decimal comma.
fn number(t: &str) -> Option<f64> {
    if let Ok(v) = t.parse::<f64>() {
        // "inf" and "infinity" are words here, not samples
        return v.is_finite().then_some(v);
    }
    let one_comma = t.matches(',').count() == 1 && !t.contains('.');
    if one_comma { t.replace(',', ".").parse::<f64>().ok() } else { None }
}

/// Days since 1970 of a calendar date.
fn days(year: i64, month: i64, day: i64) -> i64 {
    let y = if month <= 2 { year - 1 } else { year };
    let era = y.div_euclid(400);
    let of_era = y - era * 400;
    let of_year = (153 * (month + if month > 2 { -3 } else { 9 }) + 2) / 5 + day - 1;
    era * 146_097 + of_era * 365 + of_era / 4 - of_era / 100 + of_year - 719_468
}

/// Seconds for "12:30:01.25", "2026-05-01T12:30:01Z", "1/5/2026 12:30:01 PM" and their like. Only
/// differences between such values are used, so the order of day and month matters little.
pub fn clock(text: &str) -> Option<f64> {
    if !text.contains(':') || !text.starts_with(|c: char| c.is_ascii_digit()) {
        return None;
    }
    let mut t = text.trim().trim_end_matches(['Z', 'z']).trim();
    let mut noon = 0.0;
    for (end, hours) in [("AM", 0.0), ("PM", 12.0), ("am", 0.0), ("pm", 12.0)] {
        if let Some(rest) = t.strip_suffix(end) {
            (t, noon) = (rest.trim(), hours + 0.5);
        }
    }
    let (date, time) = match t.find(['T', ' ']) {
        Some(i) => (Some(&t[..i]), t[i + 1..].trim()),
        None => (None, t),
    };
    // the offset to Greenwich is the same for all rows
    let time = time.find(['+', '-']).map_or(time, |i| time[..i].trim());
    let parts: Vec<&str> = time.split(':').collect();
    let part = |i: usize| parts.get(i)?.trim().replace(',', ".").parse::<f64>().ok().filter(|v| *v >= 0.0);
    let mut seconds = match parts.len() {
        // minutes and seconds when there are decimals, else hours and minutes
        2 if parts[1].contains(['.', ',']) => part(0)? * 60.0 + part(1)?,
        2 => part(0)? * 3600.0 + part(1)? * 60.0,
        3 => part(0)? * 3600.0 + part(1)? * 60.0 + part(2)?,
        // hours, minutes, seconds, milliseconds
        4 => part(0)? * 3600.0 + part(1)? * 60.0 + part(2)? + part(3)? / 1000.0,
        _ => return None,
    };
    if noon > 0.0 {
        seconds = seconds % 43_200.0 + (noon - 0.5) * 3600.0;
    }
    if let Some(date) = date {
        let p: Vec<i64> = date.split(['-', '/', '.']).map(|v| v.parse::<i64>().ok()).collect::<Option<_>>()?;
        let &[a, b, c] = p.as_slice() else { return None };
        let (y, m, d) = if a > 31 {
            (a, b, c)
        } else if b > 12 {
            (c, a, b)
        } else {
            (c, b, a)
        };
        seconds += 86_400.0 * days(if y < 100 { 2000 + y } else { y }, m.clamp(1, 12), d.clamp(1, 31)) as f64;
    }
    Some(seconds)
}

/// The sampling rate that a line above the data names, in Hz.
pub fn rate_in(text: &str) -> Option<f64> {
    let t = text.to_lowercase();
    let before = |at: usize| {
        let head = t[..at].trim_end();
        let start =
            head.rfind(|c: char| !(c.is_ascii_digit() || c == '.' || c == ',')).map_or(0, |i| i + head[i..].chars().next().map_or(1, char::len_utf8));
        number(head[start..].trim_matches(['.', ',']))
    };
    let after = |at: usize| {
        let tail = &t[at..];
        let start = tail.find(|c: char| c.is_ascii_digit())?;
        // the number belongs to the words only when nothing but punctuation and units stand between
        if start > 14 || tail[..start].chars().filter(|c| c.is_alphabetic()).count() > 6 {
            return None;
        }
        let digits: String = tail[start..].chars().take_while(|c| c.is_ascii_digit() || *c == '.').collect();
        let unit = tail[start + digits.len()..].trim_start();
        let v: f64 = digits.trim_end_matches('.').parse().ok()?;
        Some((v, unit.to_string()))
    };
    let whole = |key: &str| {
        t.match_indices(key).map(|(i, _)| i).find(|i| {
            let left = t[..*i].chars().next_back().is_none_or(|c| !c.is_alphanumeric());
            let right = t[i + key.len()..].chars().next().is_none_or(|c| !c.is_alphanumeric());
            left && right
        })
    };
    let found = (|| {
        for (key, scale) in [("msec/sample", 1000.0), ("ms/sample", 1000.0), ("sec/sample", 1.0), ("s/sample", 1.0)] {
            if let Some(v) = t.find(key).and_then(&before) {
                return Some(scale / v);
            }
        }
        for key in ["samples/s", "samples per second", "samples / s"] {
            if let Some(v) = t.find(key).and_then(&before) {
                return Some(v);
            }
        }
        if let Some(v) = whole("sps").and_then(&before) {
            return Some(v);
        }
        for key in [
            "sampling rate",
            "sampling_rate",
            "samplingrate",
            "sampling frequency",
            "sampling_frequency",
            "samplingfrequency",
            "sample rate",
            "sample_rate",
            "samplerate",
            "sample frequency",
            "srate",
            "sfreq",
            "fs",
        ] {
            if let Some((v, unit)) = whole(key).and_then(|i| after(i + key.len())) {
                return Some(if unit.starts_with("khz") { 1000.0 * v } else { v });
            }
        }
        // LabChart: "Interval=  0.001 s"
        let (v, unit) = whole("interval").and_then(|i| after(i + "interval".len()))?;
        if unit.starts_with("ms") {
            Some(1000.0 / v)
        } else if unit.starts_with('s') {
            Some(1.0 / v)
        } else {
            None
        }
    })();
    found.filter(|v| v.is_finite() && *v > 0.0 && *v <= 1e7)
}

/// The label of a column that holds words, from the row where it starts.
pub type Labels = Vec<(usize, String)>;

/// Parsed table before it becomes channels.
#[derive(Debug, Clone, Default)]
pub struct Table {
    pub delimiter: char,
    pub headers: Vec<String>,
    pub has_header: bool,
    pub columns: Vec<Vec<f64>>,
    /// Comments, and the lines above the names of the columns.
    pub comments: Vec<String>,
    /// Units from a row of their own below the names.
    pub units: Vec<Option<Unit>>,
    /// Columns that hold words: every change of the word.
    pub labels: Vec<Labels>,
    /// Columns that hold clock times.
    pub clocks: Vec<bool>,
    /// The sampling rate that the lines above the data name, with those words.
    pub rate: Option<(f64, String)>,
}

/// Is this row a row of data? Labels beside the numbers are allowed.
fn is_data(row: &[Cell]) -> bool {
    let values = row.iter().filter(|c| c.is_value()).count();
    values > 0 && 2 * values >= row.iter().filter(|c| c.text().is_some()).count()
}

/// The cells of a row without the empty ones at its end: many programs close every line with a tab.
fn filled(row: &[Cell]) -> usize {
    row.iter().rposition(|c| *c != Cell::Empty).map_or(0, |i| i + 1)
}

/// Words that say how the numbers of a column were made, not what they are (Shimmer files).
fn is_mark(text: &str) -> bool {
    matches!(text.trim().to_ascii_uppercase().as_str(), "CAL" | "RAW" | "UNCAL")
}

/// "[mV]", "(mV)", "mV" as a cell of its own.
fn unit_cell(text: &str) -> Option<Unit> {
    let inner = text.trim().trim_matches(['[', ']', '(', ')']).trim();
    let unit = Unit::parse(inner);
    (unit != Unit::Au || matches!(inner.to_lowercase().as_str(), "a.u." | "au" | "no_units" | "none" | "-" | "")).then_some(unit)
}

impl Table {
    /// Put rows together. `comments` are lines that the file itself marks as such.
    pub fn from_rows<'a>(mut rows: impl Iterator<Item = Vec<Cell<'a>>>, delimiter: char, comments: Vec<String>) -> IoResult<Table> {
        // the first rows show where the numbers begin
        let top: Vec<Vec<Cell>> = rows.by_ref().take(400).collect();
        if top.is_empty() {
            return Err(IoError::Format("the file has no data lines".into()));
        }
        let mut widths: Vec<usize> = top.iter().filter(|r| is_data(r)).map(|r| filled(r)).collect();
        widths.sort_unstable();
        let width = widths
            .chunk_by(|a, b| a == b)
            .max_by_key(|c| c.len())
            .map(|c| c[0])
            .ok_or_else(|| IoError::Format("the file has no lines with numbers".into()))?;
        let start = (0..top.len())
            .find(|&i| is_data(&top[i]) && filled(&top[i]) >= width.min(2) && top.get(i + 1).is_none_or(|next| is_data(next)))
            .unwrap_or(0);
        // the names above can tell of a last column that is still empty in the first rows
        let named =
            start.checked_sub(1).map_or(0, |i| if top[i].iter().take(filled(&top[i])).all(|c| c.text().is_some()) { filled(&top[i]) } else { 0 });
        let width = if named == width + 1 || (named > width && top[start..].iter().any(|r| filled(r) >= named)) { named } else { width };

        // names of the columns: the lowest row of words that is as wide as the data
        let mut headers: Vec<String> = Vec::new();
        let mut units = vec![None; width];
        let mut above = start;
        while above > 0 {
            let row = &top[above - 1];
            let texts: Vec<&str> = row.iter().filter_map(|c| c.text()).collect();
            let fits =
                filled(row).abs_diff(width) <= 1 && !texts.is_empty() && 2 * texts.len() + 1 >= row.iter().filter(|c| **c != Cell::Empty).count();
            if !fits {
                break;
            }
            above -= 1;
            if texts.iter().all(|t| is_mark(t)) {
                continue;
            }
            // a row of units has names above it
            let named_above = above > 0
                && filled(&top[above - 1]).abs_diff(width) <= 1
                && top[above - 1].iter().filter(|c| c.text().is_some()).count() >= texts.len().min(2);
            if width > 1 && named_above && texts.iter().all(|t| is_mark(t) || unit_cell(t).is_some() || is_time_unit(t)) {
                for (unit, cell) in units.iter_mut().zip(row) {
                    *unit = cell.text().and_then(unit_cell).filter(|u| *u != Unit::Au);
                }
                // the unit of the time belongs to the name of its column
                continue;
            }
            headers = (0..width)
                .map(|i| row.get(i).map(|c| c.shown()).filter(|t| !t.trim().is_empty()).unwrap_or_else(|| format!("column{}", i + 1)))
                .collect();
            break;
        }
        let has_header = !headers.is_empty();
        let head_end = if has_header { above } else { start };
        let mut comments = comments;
        comments.extend(
            top[..head_end]
                .iter()
                .map(|r| r.iter().map(|c| c.shown()).filter(|t| !t.is_empty()).collect::<Vec<_>>().join(" "))
                .filter(|l| !l.is_empty()),
        );
        if !has_header {
            headers = names_in_comments(&comments, width).unwrap_or_else(|| (1..=width).map(|i| format!("column{i}")).collect());
        }
        // units of the time from the row of units: "Time" above "ms"
        for row in &top[above..start] {
            for (name, cell) in headers.iter_mut().zip(row) {
                if let Some(t) = cell.text().filter(|t| is_time_unit(t) && words(name).iter().any(|w| w.starts_with("time") || w == "t")) {
                    let unit = t.trim_matches(['[', ']', '(', ')']);
                    if !words(name).iter().any(|w| w == &unit.to_lowercase()) {
                        *name = format!("{name} [{unit}]");
                    }
                }
            }
        }

        let mut table = Table {
            delimiter,
            headers,
            has_header,
            columns: vec![Vec::new(); width],
            units,
            labels: vec![Vec::new(); width],
            clocks: vec![false; width],
            rate: comments.iter().find_map(|c| rate_in(c).map(|v| (v, c.chars().take(80).collect()))),
            comments,
        };
        for row in top.into_iter().skip(start).chain(rows) {
            table.push(&row);
        }
        Ok(table)
    }

    fn push(&mut self, row: &[Cell]) {
        let place = self.columns.first().map_or(0, |c| c.len());
        for (i, column) in self.columns.iter_mut().enumerate() {
            let cell = row.get(i).unwrap_or(&Cell::Empty);
            column.push(cell.value());
            match cell {
                Cell::Clock(_) => self.clocks[i] = true,
                Cell::Text(t) => {
                    if self.labels[i].last().is_none_or(|(_, before)| before.as_str() != t.as_ref()) {
                        self.labels[i].push((place, t.to_string()));
                    }
                }
                Cell::Empty if self.labels[i].last().is_some_and(|(_, before)| !before.is_empty()) => self.labels[i].push((place, String::new())),
                _ => {}
            }
        }
    }

    pub fn rows(&self) -> usize {
        self.columns.first().map_or(0, |c| c.len())
    }

    /// Only a running number of the samples: 0, 1, 2 ... under a name such as "sample", or without a
    /// name. It says nothing about the time.
    pub fn is_index(&self, i: usize) -> bool {
        let name = self.headers[i].to_lowercase();
        let name = name.trim();
        let by_name = matches!(name, "#" | "n" | "no" | "nr" | "idx" | "i" | "nseq" | "row")
            || words(name).iter().any(|w| matches!(w.as_str(), "index" | "sample" | "samples" | "frame" | "counter" | "seq"))
                && !words(name).iter().any(|w| w == "time" || w == "ms" || w == "s");
        let column = &self.columns[i];
        let counts = column.len() > 2 && column.windows(2).take(5000).all(|w| w[1] - w[0] == 1.0) && matches!(column[0], 0.0 | 1.0);
        let wraps = || column.windows(2).take(5000).all(|w| w[1] - w[0] == 1.0 || (w[1] == 0.0 && w[0] > 1.0));
        (by_name && (counts || wraps())) || (counts && name.starts_with("column") && !self.has_header)
    }

    /// How well a column works as time axis: less is better, `None` when it does not work at all.
    fn unsteady(&self, i: usize) -> Option<f64> {
        let t = self.seconds(i);
        let check = check_sampling_rate(&t, None)?;
        let n = t.len() as f64;
        (check.non_monotonic * 20 < t.len()).then(|| {
            check.jitter_s / check.median_dt_s
                + (check.duplicate_timestamps + check.non_monotonic) as f64 / n
                + if check.coarse_timestamps { 0.5 } else { 0.0 }
        })
    }

    /// Is this a time, by its name or because it holds clock times?
    fn says_time(&self, i: usize) -> bool {
        let name = self.headers[i].trim().to_ascii_lowercase();
        let w = words(&self.headers[i]);
        let named = matches!(name.as_str(), "t" | "sec" | "seconds" | "ms")
            || (name.ends_with("_s") && name.len() <= 8)
            || w.first().is_some_and(|w| w.starts_with("time") || w == "date" || w == "datetime" || w == "clock")
            || w.iter().any(|w| w.contains("timestamp"));
        (named || self.clocks[i]) && !self.is_index(i)
    }

    /// The column of the time, if any: by name, by clock times, or a column that rises in regular steps.
    pub fn time_column(&self, requested: Option<&str>) -> Option<usize> {
        if let Some(name) = requested {
            return self.headers.iter().position(|h| h.eq_ignore_ascii_case(name)).filter(|_| !name.is_empty());
        }
        let mut best: Option<(usize, f64)> = None;
        for i in (0..self.headers.len()).filter(|&i| self.says_time(i)) {
            if let Some(u) = self.unsteady(i) {
                if best.is_none_or(|(_, b)| u < 0.5 * b) {
                    best = Some((i, u));
                }
            }
        }
        if let Some((i, _)) = best {
            return Some(i);
        }
        // a ramp in a file that names its rate is a signal
        if self.rate.is_some() {
            return None;
        }
        (0..self.columns.len()).find(|&i| {
            let column = &self.columns[i];
            let rises = column.len() > 2 && column.windows(2).all(|w| w[1] > w[0]);
            rises
                && !self.is_index(i)
                && check_sampling_rate(column, None).is_some_and(|rc| rc.jitter_s < 0.01 * rc.median_dt_s && rc.dropped_samples * 100 < column.len())
        })
    }

    /// The values of a time column in seconds.
    pub fn seconds(&self, i: usize) -> Vec<f64> {
        let scale = if self.clocks[i] { 1.0 } else { time_scale(&self.headers[i], &self.columns[i]) };
        self.columns[i].iter().map(|v| v * scale).collect()
    }

    /// What turns the numbers of a column into milliseconds between heartbeats, if they can be that:
    /// nearly all of them lie between 200 and 4000 ms.
    pub fn as_intervals(&self, i: usize) -> Option<f64> {
        let measured: Vec<f64> = self.columns[i].iter().copied().filter(|v| v.is_finite()).collect();
        if measured.len() < 5 || 10 * measured.len() < 9 * self.rows() || self.clocks[i] {
            return None;
        }
        let (_, said) = split_unit(&self.headers[i]);
        let median = fiduwave_dsp::stats::median(&measured);
        let scale = match said.or(self.units[i]) {
            Some(Unit::Second) => 1000.0,
            Some(Unit::Millisecond) => 1.0,
            Some(_) => return None,
            None if (0.25..=3.0).contains(&median) => 1000.0,
            None => 1.0,
        };
        let fits = measured.iter().filter(|v| (200.0..=4000.0).contains(&(*v * scale))).count();
        ((250.0..=3000.0).contains(&(median * scale)) && 20 * fits >= 19 * measured.len()).then_some(scale)
    }

    /// The column with the times between heartbeats, if the table is such a list. Its name says so, or
    /// the user; a column of plain numbers could as well come from a converter.
    fn interval_column(&self, time: Option<usize>, opts: &ImportOptions) -> Option<(usize, f64)> {
        if opts.fs.is_some() || opts.intervals == Some(false) {
            return None;
        }
        let list = (0..self.headers.len())
            .filter(|i| Some(*i) != time && !self.is_index(*i))
            .filter(|i| opts.channels.is_empty() || opts.channels.contains(&self.headers[*i]))
            .find_map(|i| {
                let (base, unit) = split_unit(&self.headers[i]);
                let named = guess_signal_type(&base, unit.unwrap_or_default()) == fiduwave_signal_model::SignalType::RrIntervals;
                (named || opts.intervals == Some(true)).then(|| self.as_intervals(i).map(|scale| (i, scale))).flatten()
            })?;
        // beside a steady clock the same name can mean a curve: then the numbers do not add up to the time
        let whole = |t: &[f64]| t.iter().copied().fold(f64::NEG_INFINITY, f64::max) - t.iter().copied().fold(f64::INFINITY, f64::min);
        let sum = 1e-3 * list.1 * self.columns[list.0].iter().filter(|v| v.is_finite()).sum::<f64>();
        let adds_up = time.is_none_or(|i| (whole(&self.seconds(i)) - sum).abs() < 0.1 * sum);
        (adds_up || opts.intervals == Some(true)).then_some(list)
    }

    /// 0, 1, 2 ... in the first row are names that a program gave to columns without names.
    fn drop_counted_names(&mut self) {
        let counted = |row: usize| self.columns.iter().enumerate().all(|(i, c)| c.get(row) == Some(&(i as f64)));
        if !self.has_header && self.columns.len() >= 3 && self.rows() > 2 && counted(0) && !counted(1) {
            for column in &mut self.columns {
                column.remove(0);
            }
            for change in self.labels.iter_mut().flatten() {
                change.0 = change.0.saturating_sub(1);
            }
        }
    }

    /// Rows above the first moment of time are settings of the device, not data. Their words are
    /// returned, one line for each row.
    fn take_settings(&mut self, time: usize) -> Vec<String> {
        let head = self.columns[time].iter().position(|v| v.is_finite()).unwrap_or(0);
        if head == 0 {
            return Vec::new();
        }
        let mut lines = vec![Vec::new(); head];
        for changes in &mut self.labels {
            let mut now = String::new();
            changes.retain(|(row, label)| {
                if *row >= head {
                    return true;
                }
                if !label.is_empty() {
                    lines[*row].push(label.clone());
                }
                now.clone_from(label);
                false
            });
            changes.iter_mut().for_each(|c| c.0 -= head);
            // a word that still holds in the first row of the data
            if !now.is_empty() && changes.first().is_none_or(|c| c.0 > 0) {
                changes.insert(0, (0, now));
            }
        }
        for column in &mut self.columns {
            column.drain(..head);
        }
        lines.into_iter().map(|words| words.join(" ")).filter(|line| !line.is_empty()).collect()
    }

    /// The words of a column, one for every row.
    pub fn words(&self, i: usize) -> Vec<String> {
        let mut out = Vec::with_capacity(self.rows());
        let mut changes = self.labels[i].iter().peekable();
        let mut now = String::new();
        for row in 0..self.rows() {
            while let Some((_, label)) = changes.next_if(|(at, _)| *at <= row) {
                now.clone_from(label);
            }
            out.push(now.clone());
        }
        out
    }

    /// The table as a recording: one channel for every column of numbers, events for columns of words.
    pub fn into_recording(mut self, path: &Path, opts: &ImportOptions) -> IoResult<Recording> {
        self.drop_counted_names();
        let time = self.time_column(opts.time_column.as_deref());
        if let Some(i) = time {
            let settings = self.take_settings(i);
            self.comments.extend(settings);
        }
        let mut rec = Recording::new(path.file_stem().map(|s| s.to_string_lossy().to_string()).unwrap_or_else(|| "table".into()));
        if let Some((i, scale)) = self.interval_column(time, opts) {
            let intervals: Vec<f64> = self.columns[i].iter().filter(|v| v.is_finite()).map(|v| v * scale).collect();
            let (base, _) = split_unit(&self.headers[i]);
            rec.metadata
                .context
                .insert("timestamps".into(), format!("a list of {} times between heartbeats, without a sampling rate", intervals.len()));
            rec.metadata.notes = (!self.comments.is_empty()).then(|| self.comments.iter().take(40).cloned().collect::<Vec<_>>().join("\n"));
            rec.channels.push(Channel::from_intervals(if self.has_header { base } else { "Intervals".into() }, intervals));
            return Ok(rec);
        }
        let mut fs = opts.fs;
        // position of every row on a regular time grid, when the file has gaps
        let mut places: Option<Vec<usize>> = None;
        if let Some(i) = time {
            let t = self.seconds(i);
            if let Some(check) = check_sampling_rate(&t, fs) {
                rec.metadata.context.insert("timestamps".into(), check.text());
                places = places_on_grid(&t, &check)?;
                fs = fs.or(Some(check.estimated_fs));
                // gaps count from the first sample, like everything else in a recording
                let origin = t.iter().copied().find(|v| v.is_finite()).unwrap_or(0.0);
                rec.gaps = check.gaps;
                for g in &mut rec.gaps {
                    g.start_s -= origin;
                    g.end_s -= origin;
                }
            }
        }
        if let (None, Some((rate, words))) = (fs, &self.rate) {
            fs = Some(*rate);
            rec.metadata.context.insert("timestamps".into(), format!("{rate} Hz from the lines above the data: {words}"));
        }
        let fs = fs.ok_or_else(|| IoError::Incomplete("The file has no time column and does not say how fast it was sampled.".into()))?;
        if !self.comments.is_empty() {
            rec.metadata.notes = Some(self.comments.iter().take(40).cloned().collect::<Vec<_>>().join("\n"));
        }
        let wanted = |name: &str| opts.channels.is_empty() || opts.channels.iter().any(|c| c.eq_ignore_ascii_case(name));
        let at = |row: usize| places.as_ref().map_or(row, |p| p[row.min(p.len() - 1)]) as f64 / fs;
        for (i, column) in self.columns.iter().enumerate() {
            let name = &self.headers[i];
            // a second time column or a counter is no signal, unless somebody asks for it
            let asked = !opts.channels.is_empty() && wanted(name);
            let rises = || column.windows(2).take(5000).all(|w| !(w[1] < w[0]));
            if Some(i) == time
                || !wanted(name)
                || (!asked
                    && (self.clocks[i]
                        || self.is_index(i)
                        || (time.is_some() && (self.says_time(i) || words(name).iter().any(|w| w == "time")) && rises())))
            {
                continue;
            }
            let empty = column.iter().all(|v| v.is_nan());
            // words beside the numbers, such as an activity, become events with their duration
            let changes = &self.labels[i];
            if let [(0, only)] = changes.as_slice() {
                // one word for all rows is a fact about the recording, not something that happened
                if column.iter().all(|v| v.is_nan()) {
                    rec.metadata.context.insert(name.clone(), only.clone());
                    continue;
                }
            }
            if !changes.is_empty() && changes.len() <= 20_000 && column.iter().filter(|v| v.is_finite()).count() * 10 < column.len() {
                for (k, (row, label)) in changes.iter().enumerate().filter(|(_, (_, label))| !label.is_empty()) {
                    let end = changes.get(k + 1).map_or(column.len(), |next| next.0);
                    let until = if end < column.len() { at(end) } else { at(column.len() - 1) + 1.0 / fs };
                    rec.events.push(Event {
                        time_s: at(*row),
                        label: label.clone(),
                        duration_s: (end > row + 1).then_some(until - at(*row)),
                        channel: None,
                        source: EventSource::File,
                    });
                }
                continue;
            }
            if empty {
                continue;
            }
            let (base, in_brackets) = split_unit(name);
            let unit = in_brackets.or(self.units[i]).unwrap_or_else(|| guess_unit_from_name(&base));
            let data = match &places {
                Some(p) => spread_on_grid(p, column),
                None => column.clone(),
            };
            rec.channels.push(Channel::new(base.clone(), guess_signal_type(&base, unit), unit, fs, data));
        }
        rec.events.sort_by(|a, b| a.time_s.total_cmp(&b.time_s));
        if rec.channels.is_empty() {
            return Err(IoError::Format("no columns of numbers found".into()));
        }
        Ok(rec)
    }
}

/// The names of the columns from the description in an OpenSignals file, where they stand in the
/// comments as `"column": ["nSeq", "DI", "CH1"]`.
fn names_in_comments(comments: &[String], width: usize) -> Option<Vec<String>> {
    let list = |key: &str| -> Option<Vec<String>> {
        let text = comments.iter().find(|c| c.contains(key))?;
        let rest = &text[text.find(key)? + key.len()..];
        let inner = &rest[rest.find('[')? + 1..rest.find(']')?];
        Some(inner.split(',').map(|s| s.trim().trim_matches('"').to_string()).collect())
    };
    let mut names = list("\"column\":").filter(|n| n.len() == width)?;
    // the last columns are the analog inputs, in the order of the sensors
    if let Some(sensors) = list("\"sensor\":").filter(|s| s.len() <= width) {
        let first = width - sensors.len();
        for (name, sensor) in names[first..].iter_mut().zip(sensors).filter(|(_, s)| !s.is_empty() && s != "RAW" && s != "CUSTOM") {
            *name = format!("{sensor} {name}");
        }
    }
    Some(names)
}

fn is_time_unit(text: &str) -> bool {
    matches!(
        text.trim().trim_matches(['[', ']', '(', ')']).to_lowercase().as_str(),
        "s" | "sec" | "secs" | "seconds" | "ms" | "msec" | "us" | "µs" | "ns" | "min" | "hh:mm:ss"
    )
}

/// Seconds per unit of the time column, judged from its name and size.
pub fn time_scale(header: &str, column: &[f64]) -> f64 {
    let words = words(header);
    let has = |list: &[&str]| words.iter().any(|w| list.contains(&w.as_str()));
    if has(&["ms", "msec", "msecs", "millis", "millisecond", "milliseconds"]) {
        return 1e-3;
    }
    if has(&["us", "µs", "usec", "micros", "microsecond", "microseconds"]) {
        return 1e-6;
    }
    if has(&["ns", "nsec", "nanos", "nanosecond", "nanoseconds"]) {
        return 1e-9;
    }
    if has(&["min", "mins", "minute", "minutes"]) {
        return 60.0;
    }
    if has(&["h", "hr", "hrs", "hour", "hours"]) {
        return 3600.0;
    }
    // seconds since 1970 are about 1.7e9 now
    match column.iter().find(|v| v.is_finite()).copied().unwrap_or(0.0) {
        first if first > 1e17 => 1e-9,
        first if first > 1e14 => 1e-6,
        first if first > 1e11 => 1e-3,
        _ => 1.0,
    }
}

/// "ECG [mV]" or "ECG (mV)" gives ("ECG", Some(mV)).
fn split_unit(name: &str) -> (String, Option<Unit>) {
    for (open, close) in [('[', ']'), ('(', ')')] {
        let Some(a) = name.find(open) else { continue };
        let Some(b) = name[a..].find(close) else { continue };
        let unit = &name[a + 1..a + b];
        let parsed = Unit::parse(unit);
        if parsed == Unit::Au && !matches!(unit.to_lowercase().as_str(), "au" | "a.u." | "") {
            // brackets that hold something else, such as a side or a lead
            continue;
        }
        return (name[..a].trim().to_string(), (!unit.is_empty()).then_some(parsed));
    }
    (name.trim().to_string(), None)
}

#[cfg(test)]
mod tests {
    use super::*;
    use fiduwave_signal_model::SignalType;

    fn table(text: &str) -> Table {
        crate::csv_text::parse_table(text).unwrap()
    }

    fn recording(text: &str) -> IoResult<Recording> {
        table(text).into_recording(Path::new("x.csv"), &ImportOptions::default())
    }

    /// Rows made from a pattern in which `{t}` is the time and `{i}` the row.
    fn rows(n: usize, step: f64, make: impl Fn(usize, f64) -> String) -> String {
        (0..n).map(|i| make(i, i as f64 * step) + "\n").collect()
    }

    #[test]
    fn clock_times_and_dates() {
        assert_eq!(clock("00:01:02.5"), Some(62.5));
        assert_eq!(clock("02:03.25"), Some(123.25));
        assert_eq!(clock("1:30"), Some(5400.0));
        assert_eq!(clock("12:00:00 AM"), Some(0.0));
        assert_eq!(clock("01:00:00 PM"), Some(46_800.0));
        let day = |t: &str| clock(t).unwrap();
        assert_eq!(day("2026-03-01T00:00:00Z") - day("2026-02-28 23:59:59.5"), 0.5);
        assert_eq!(day("1/5/2026 10:00:01") - day("1/5/2026 10:00:00"), 1.0);
        assert!((day("2026-05-01T10:00:00.004+02:00") - day("2026-05-01T10:00:00.000+02:00") - 0.004).abs() < 1e-6);
        assert_eq!((clock("ECG: lead II"), clock("12"), clock("2026-05-01")), (None, None, None));
        assert_eq!(days(1970, 1, 1), 0);
        assert_eq!(days(2000, 3, 1), 11_017);
    }

    #[test]
    fn rates_in_words() {
        for (line, rate) in [
            ("% Sample Rate = 250 Hz", 250.0),
            ("0.5 msec/sample", 2000.0),
            ("Interval=\t0.001 s", 1000.0),
            ("Sampling rate: 1 kHz", 1000.0),
            ("# {\"dev\": {\"sampling rate\": 1000, \"resolution\": [16]}}", 1000.0),
            ("fs=512", 512.0),
            ("recorded with 128 samples/s", 128.0),
        ] {
            assert_eq!(rate_in(line), Some(rate), "{line}");
        }
        for line in ["2 channels", "offset 12", "Filters: 0.5 to 40 Hz", "Sampling rate unknown", "subject 7"] {
            assert_eq!(rate_in(line), None, "{line}");
        }
    }

    #[test]
    fn lines_above_the_names_are_read_as_text() {
        // as AcqKnowledge writes it: a file name, the rate, the number of channels, names and units
        let head = "C:\\data\\subject1.acq\n0.5 msec/sample\n2 channels\nECG\tEDA\nmV\tmicrosiemens\n";
        let text = head.to_string() + &rows(50, 0.0005, |i, _| format!("{}\t{}", i as f64 * 0.01, 5.0 + i as f64 * 0.001));
        let rec = recording(&text).unwrap();
        assert_eq!(rec.channels.iter().map(|c| c.name.as_str()).collect::<Vec<_>>(), ["ECG", "EDA"]);
        assert_eq!((rec.channels[0].unit, rec.channels[1].unit), (Unit::Millivolt, Unit::Microsiemens));
        assert_eq!((rec.channels[0].fs, rec.channels[0].len()), (2000.0, 50));
        assert!(rec.metadata.context["timestamps"].contains("msec/sample"));
    }

    #[test]
    fn vendor_layouts() {
        // Shimmer: names, how they were made, units
        let text = "sep=\t\nShimmer_Timestamp_Unix_CAL\tShimmer_PPG_A13_CAL\tShimmer_GSR_CAL\nCAL\tCAL\tCAL\nms\tmV\tuS\n".to_string()
            + &rows(40, 0.0, |i, _| format!("{:.3}\t{}\t{}", 1.7e12 + i as f64 * 7.8125, 1000 + i % 7, 3.2));
        let rec = recording(&text).unwrap();
        assert_eq!(rec.channels.len(), 2, "{:?}", rec.channels.iter().map(|c| &c.name).collect::<Vec<_>>());
        assert!((rec.channels[0].fs - 128.0).abs() < 0.01, "{}", rec.channels[0].fs);
        assert_eq!((rec.channels[0].signal_type, rec.channels[1].signal_type), (SignalType::Ppg, SignalType::Eda));
        // Polar: the clock of the telephone comes in bursts, that of the sensor is steady
        let text = "Phone timestamp;sensor timestamp [ns];timestamp [ms];ecg [uV]\n".to_string()
            + &rows(80, 0.0, |i, _| {
                format!("2026-05-01T10:00:{:02}.120;{};{:.1};{}", i / 40, 1.0e15 + i as f64 * 7_692_308.0, i as f64 * 7.692308, i % 9)
            });
        let rec = recording(&text).unwrap();
        assert_eq!(rec.channels.iter().map(|c| c.name.as_str()).collect::<Vec<_>>(), ["ecg"]);
        assert!((rec.channels[0].fs - 130.0).abs() < 0.1, "{}", rec.channels[0].fs);
        assert_eq!(rec.channels[0].unit, Unit::Microvolt);
        // OpenSignals: a description in the comments, a counter that starts again at 0
        let text = "# OpenSignals Text File Format. Version 1\n# {\"00:07\": {\"sensor\": [\"ECG\", \"RAW\"], \"column\": [\"nSeq\", \"DI\", \"CH1\", \"CH2\"], \"sampling rate\": 1000}}\n# EndOfHeader\n".to_string() + &rows(60, 0.0, |i, _| format!("{}\t1\t{}\t{}\t", i % 16, 32_000 + i, 5));
        let rec = recording(&text).unwrap();
        assert_eq!(rec.channels.iter().map(|c| c.name.as_str()).collect::<Vec<_>>(), ["DI", "ECG CH1", "CH2"]);
        assert_eq!((rec.channels[1].fs, rec.channels[1].signal_type), (1000.0, SignalType::Ecg));
    }

    #[test]
    fn a_counter_is_no_time() {
        let text = "sample,ECG\n".to_string() + &rows(30, 0.0, |i, _| format!("{i},0.{}", i % 7));
        assert!(matches!(recording(&text), Err(IoError::Incomplete(_))));
        let with_rate = table(&text).into_recording(Path::new("x.csv"), &ImportOptions { fs: Some(250.0), ..Default::default() }).unwrap();
        assert_eq!(with_rate.channels.len(), 1);
        // whoever says that it is the time is believed
        let forced =
            table(&text).into_recording(Path::new("x.csv"), &ImportOptions { time_column: Some("sample".into()), ..Default::default() }).unwrap();
        assert_eq!(forced.channels[0].fs, 1.0);
        // and a real time column can be refused
        let timed = "time_s,ECG\n".to_string() + &rows(30, 0.004, |i, t| format!("{t:.3},{}", i % 5));
        assert_eq!(recording(&timed).unwrap().channels[0].fs, 250.0);
        assert!(matches!(
            table(&timed).into_recording(Path::new("x.csv"), &ImportOptions { time_column: Some(String::new()), ..Default::default() }),
            Err(IoError::Incomplete(_))
        ));
    }

    /// What chest straps and watches give: one number for every heartbeat.
    #[test]
    fn times_between_heartbeats() {
        let beat = |i: usize| 850.0 + 40.0 * (i as f64 * 0.7).sin();
        let is_list = |text: &str| {
            let rec = recording(text).unwrap();
            let c = &rec.channels[0];
            assert!(rec.channels.len() == 1 && c.is_intervals() && c.unit == Unit::Millisecond && c.len() == 60, "{c:?}");
            assert!((c.duration_s() - (0..60).map(beat).sum::<f64>() / 1000.0).abs() < 0.1 && (c.data[7] - beat(7)).abs() < 0.6);
        };
        is_list(&("RR (ms)\n".to_string() + &rows(60, 0.0, |i, _| format!("{:.0}", beat(i)))));
        is_list(&("rr_interval_s\n".to_string() + &rows(60, 0.0, |i, _| format!("{:.4}", beat(i) / 1000.0))));
        // Polar with the clock of the telephone, which rises by each interval
        let mut now = 0.0;
        let lines: String = (0..60)
            .map(|i| {
                now += beat(i) / 1000.0;
                format!("2026-05-01T10:{:02}:{:06.3};{:.0}\n", now as usize / 60, now % 60.0, beat(i))
            })
            .collect();
        is_list(&("Phone timestamp;RR-interval [ms]\n".to_string() + &lines));
        // a curve of the interval, four values a second, stays a curve
        let curve = "time_s,RR\n".to_string() + &rows(400, 0.25, |i, t| format!("{t},{:.0}", beat(i / 4)));
        let rec = recording(&curve).unwrap();
        assert!(!rec.channels[0].is_intervals() && rec.channels[0].fs == 4.0);
        // numbers without a name can come from a converter: only the user knows
        let bare = rows(60, 0.0, |i, _| format!("{:.0}", beat(i)));
        assert!(matches!(recording(&bare), Err(IoError::Incomplete(_))) && table(&bare).as_intervals(0) == Some(1.0));
        let told = table(&bare).into_recording(Path::new("x.txt"), &ImportOptions { intervals: Some(true), ..Default::default() }).unwrap();
        assert!(told.channels[0].is_intervals() && told.channels[0].name == "Intervals");
        let refused = table("RR\n800\n810\n790\n805\n800\n")
            .into_recording(Path::new("x.txt"), &ImportOptions { fs: Some(1.0), ..Default::default() })
            .unwrap();
        assert!(!refused.channels[0].is_intervals() || refused.channels[0].fs == 1.0);
    }

    #[test]
    fn words_become_events() {
        let text = "time_s,HR,activity\n".to_string()
            + &rows(100, 1.0, |i, t| {
                format!(
                    "{t},{},{}",
                    60 + i % 5,
                    if i < 40 {
                        "sitting"
                    } else if i < 70 {
                        "walking"
                    } else {
                        ""
                    }
                )
            });
        let rec = recording(&text).unwrap();
        assert_eq!(rec.channels.len(), 1);
        let events: Vec<_> = rec.events.iter().map(|e| (e.time_s, e.label.as_str(), e.duration_s)).collect();
        assert_eq!(events, [(0.0, "sitting", Some(40.0)), (40.0, "walking", Some(30.0))]);
    }

    /// As a glucose sensor writes it: settings of the device before the first value, the same word in
    /// every row, and a clock of the sensor beside the clock of the telephone.
    #[test]
    fn settings_above_the_data_are_no_events() {
        let head = "Index,Timestamp (YYYY-MM-DDThh:mm:ss),Event Type,Event Subtype,Patient Info,Device Info,Glucose Value (mg/dL),Glucose Rate of Change (mg/dL/min),Transmitter Time (Long Integer)\n1,,FirstName,,2019,,,,\n2,,Device,,,Dexcom G6 Mobile App,,,\n3,,Alert,Fall,,,,3.0,\n4,,Alert,High,,,200.0,,\n";
        let text = head.to_string()
            + &rows(60, 0.0, |i, _| {
                format!("{},2020-02-13 {:02}:{:02}:32,EGV,,,,{},,{}", i + 5, 17 + i / 12, 5 * (i % 12), 90 + i % 20, 11_101 + 300 * i)
            });
        let rec = recording(&text).unwrap();
        assert_eq!(
            rec.channels.iter().map(|c| (c.name.as_str(), c.signal_type, c.unit)).collect::<Vec<_>>(),
            [("Glucose Value", SignalType::Glucose, Unit::MilligramPerDecilitre)]
        );
        assert!(rec.events.is_empty() && rec.channels[0].len() == 60 && rec.channels[0].data[0] == 90.0, "{:?}", rec.events);
        assert!(rec.metadata.context["Event Type"] == "EGV" && rec.metadata.notes.unwrap().contains("Dexcom G6 Mobile App"));
    }

    /// The first rows can lack the last column; the names above tell that there is one.
    #[test]
    fn a_late_column_of_words() {
        let text =
            "Time (s),SpO2 (%),scored\n".to_string() + &rows(900, 1.0, |i, t| if i < 500 { format!("{t},97,") } else { format!("{t},90,apnoea") });
        let rec = recording(&text).unwrap();
        assert_eq!(rec.events.iter().map(|e| (e.time_s, e.label.as_str(), e.duration_s)).collect::<Vec<_>>(), [(500.0, "apnoea", Some(400.0))]);
    }

    #[test]
    fn minutes_and_dates_as_time() {
        let text =
            "Time (min);EDA\n".to_string() + &rows(30, 0.0, |i, _| format!("{};3,{}", format!("{:.4}", i as f64 / 240.0).replace('.', ","), i));
        assert!((recording(&text).unwrap().channels[0].fs - 4.0).abs() < 0.01);
        let text = rows(50, 0.0, |i, _| format!("2026-05-01 23:59:{:06.3},{}", 58.0 + i as f64 * 0.02, i % 3));
        let rec = recording(&text).unwrap();
        assert_eq!((rec.channels.len(), rec.channels[0].fs), (1, 50.0));
    }
}
