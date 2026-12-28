//! Hover help (L1–L8). All texts are fixed, English, and compiled into the binary from
//! `help-texts/*.toml`. "Right now" sentences are templates whose `{placeholders}` are filled
//! with the current values; no text is generated.

use serde::{Deserialize, Serialize};
use std::collections::{BTreeMap, HashMap};
use std::sync::OnceLock;

#[derive(Debug, Clone, PartialEq, Serialize, Deserialize, Default)]
pub struct HelpEntry {
    pub id: String,
    pub name: String,
    /// What it is, one sentence, no jargon.
    pub what: String,
    /// What it is for, one sentence.
    #[serde(default)]
    pub purpose: String,
    /// Template filled with live values.
    #[serde(default)]
    pub right_now: Option<String>,
    #[serde(default)]
    pub watch_out: Option<String>,
    /// Long-form offline page (Markdown): equation, assumptions, citation.
    #[serde(default)]
    pub learn_more: Option<String>,
    /// Simpler wording for students (falls back to `what`).
    #[serde(default)]
    pub student: Option<String>,
    /// Terse wording for experts (falls back to `name` + `right_now`).
    #[serde(default)]
    pub expert: Option<String>,
    #[serde(default)]
    pub keywords: Vec<String>,
}

#[derive(Debug, Clone, Copy, PartialEq, Eq, Serialize, Deserialize, Default)]
#[serde(rename_all = "snake_case")]
pub enum HelpLevel {
    Student,
    #[default]
    Researcher,
    Expert,
    Off,
}

impl HelpLevel {
    pub fn all() -> [HelpLevel; 4] {
        [HelpLevel::Student, HelpLevel::Researcher, HelpLevel::Expert, HelpLevel::Off]
    }
    pub fn label(&self) -> &'static str {
        match self {
            HelpLevel::Student => "Student",
            HelpLevel::Researcher => "Researcher",
            HelpLevel::Expert => "Expert",
            HelpLevel::Off => "Off",
        }
    }
}

/// A help box ready to display.
#[derive(Debug, Clone, PartialEq, Default)]
pub struct RenderedHelp {
    pub name: String,
    pub what: String,
    pub purpose: String,
    pub right_now: Option<String>,
    pub watch_out: Option<String>,
    pub has_learn_more: bool,
}

#[derive(Debug, Deserialize)]
struct HelpFile {
    #[serde(default)]
    entry: Vec<HelpEntry>,
}

#[derive(Debug, Default)]
pub struct HelpRegistry {
    entries: BTreeMap<String, HelpEntry>,
}

const BUILTIN_FILES: &[(&str, &str)] = &[
    ("blocks.toml", include_str!("../../../help-texts/blocks.toml")),
    ("blocks-toolbox.toml", include_str!("../../../help-texts/blocks-toolbox.toml")),
    ("blocks-body.toml", include_str!("../../../help-texts/blocks-body.toml")),
    ("params-body.toml", include_str!("../../../help-texts/params-body.toml")),
    ("outputs-body.toml", include_str!("../../../help-texts/outputs-body.toml")),
    ("blocks-matlab.toml", include_str!("../../../help-texts/blocks-matlab.toml")),
    ("params-matlab.toml", include_str!("../../../help-texts/params-matlab.toml")),
    ("outputs-matlab.toml", include_str!("../../../help-texts/outputs-matlab.toml")),
    ("params.toml", include_str!("../../../help-texts/params.toml")),
    ("params-shared.toml", include_str!("../../../help-texts/params-shared.toml")),
    ("outputs.toml", include_str!("../../../help-texts/outputs.toml")),
    ("outputs-shared.toml", include_str!("../../../help-texts/outputs-shared.toml")),
    ("rules.toml", include_str!("../../../help-texts/rules.toml")),
    ("controls.toml", include_str!("../../../help-texts/controls.toml")),
];

impl HelpRegistry {
    pub fn from_toml(text: &str) -> Result<HelpRegistry, String> {
        let file: HelpFile = toml::from_str(text).map_err(|e| e.to_string())?;
        let mut reg = HelpRegistry::default();
        for e in file.entry {
            reg.entries.insert(e.id.clone(), e);
        }
        Ok(reg)
    }

    pub fn merge(&mut self, other: HelpRegistry) {
        self.entries.extend(other.entries);
    }

    /// The compiled-in registry. Panics only if a bundled file is malformed, which the tests catch.
    pub fn builtin() -> &'static HelpRegistry {
        static REG: OnceLock<HelpRegistry> = OnceLock::new();
        REG.get_or_init(|| {
            let mut reg = HelpRegistry::default();
            for (name, text) in BUILTIN_FILES {
                let part = HelpRegistry::from_toml(text).unwrap_or_else(|e| panic!("help file {name}: {e}"));
                reg.merge(part);
            }
            reg
        })
    }

    /// Exact entry only.
    pub fn get_exact(&self, id: &str) -> Option<&HelpEntry> {
        self.entries.get(id)
    }

    /// Entry for an id, falling back to the shared entries: a block parameter
    /// `<block>.<param>` falls back to `param.<param>`, a result `<block>.out.<name>` to
    /// `out.<name>`. The fallback texts are still fixed, reviewed sentences; they describe the
    /// parameter or result in general when a block has no more specific wording. Numbered results
    /// (`peak2_hz`) fall back to the text without the number (`peak_hz`).
    pub fn get(&self, id: &str) -> Option<&HelpEntry> {
        if let Some(e) = self.entries.get(id) {
            return Some(e);
        }
        Self::fallback_ids(id).into_iter().find_map(|f| self.entries.get(&f))
    }

    fn fallback_ids(id: &str) -> Vec<String> {
        let mut out = Vec::new();
        if let Some((block, name)) = id.split_once(".out.") {
            out.push(format!("out.{name}"));
            // numbered results share one text: `peak2_hz` and `root_3_re` are explained by `peak_hz`
            // and `root_re`
            let bare = |p: &str| p.trim_end_matches(|c: char| c.is_ascii_digit()).to_string();
            let parts: Vec<&str> = name.split('_').collect();
            let first = parts.iter().position(|p| bare(p) != **p);
            // the first number only (`peak1_height_log10`), then all of them
            for only in [first, None] {
                let general: Vec<String> = parts
                    .iter()
                    .enumerate()
                    .map(|(i, p)| if only.is_none_or(|k| k == i) { bare(p) } else { p.to_string() })
                    .filter(|p| !p.is_empty())
                    .collect();
                let general = general.join("_");
                if general != name && !general.is_empty() {
                    out.push(format!("{block}.out.{general}"));
                    out.push(format!("out.{general}"));
                }
            }
        } else if id.matches('.').count() >= 2 && !id.starts_with("rule.") && !id.starts_with("control.") {
            if let Some(param) = id.rsplit('.').next() {
                out.push(format!("param.{param}"));
            }
        }
        out
    }

    pub fn contains(&self, id: &str) -> bool {
        self.get(id).is_some()
    }

    pub fn len(&self) -> usize {
        self.entries.len()
    }

    pub fn is_empty(&self) -> bool {
        self.entries.is_empty()
    }

    pub fn ids(&self) -> impl Iterator<Item = &String> {
        self.entries.keys()
    }

    pub fn entries(&self) -> impl Iterator<Item = &HelpEntry> {
        self.entries.values()
    }

    /// IDs from `required` that have no help text (L8).
    pub fn missing<'a>(&self, required: impl IntoIterator<Item = &'a str>) -> Vec<String> {
        required.into_iter().filter(|id| self.get(id).is_none()).map(|s| s.to_string()).collect()
    }

    /// Fill a template with values. Unknown placeholders are left visible so that tests catch them.
    pub fn fill(template: &str, vars: &HashMap<String, String>) -> String {
        let mut out = String::with_capacity(template.len());
        let mut rest = template;
        while let Some(start) = rest.find('{') {
            out.push_str(&rest[..start]);
            let after = &rest[start + 1..];
            if let Some(end) = after.find('}') {
                let key = &after[..end];
                match vars.get(key) {
                    Some(v) => out.push_str(v),
                    None => {
                        out.push('{');
                        out.push_str(key);
                        out.push('}');
                    }
                }
                rest = &after[end + 1..];
            } else {
                out.push_str(rest);
                rest = "";
                break;
            }
        }
        out.push_str(rest);
        out
    }

    /// Render the help box for a control at a level, with live values.
    pub fn render(&self, id: &str, vars: &HashMap<String, String>, level: HelpLevel) -> Option<RenderedHelp> {
        if level == HelpLevel::Off {
            return None;
        }
        let e = self.get(id)?;
        let right_now = e.right_now.as_ref().map(|t| Self::fill(t, vars));
        let (what, purpose) = match level {
            HelpLevel::Student => (e.student.clone().unwrap_or_else(|| e.what.clone()), e.purpose.clone()),
            HelpLevel::Researcher => (e.what.clone(), e.purpose.clone()),
            HelpLevel::Expert => (e.expert.clone().unwrap_or_else(|| e.what.clone()), String::new()),
            HelpLevel::Off => unreachable!(),
        };
        Some(RenderedHelp {
            name: e.name.clone(),
            what,
            purpose,
            right_now,
            watch_out: if level == HelpLevel::Expert { None } else { e.watch_out.clone() },
            has_learn_more: e.learn_more.is_some(),
        })
    }

    /// Keyword search (L7): every word is looked for in the name, the keywords and the text. Whole
    /// words count more than beginnings of words ("hum" is not "human"), entries with all the words
    /// more than those with some, and what one can use (blocks, then templates and buttons) more than
    /// the settings and results of it.
    pub fn search(&self, query: &str) -> Vec<(&HelpEntry, usize)> {
        let words = words_of(query);
        if words.is_empty() {
            return Vec::new();
        }
        let mut hits: Vec<(&HelpEntry, usize)> = self
            .entries
            .values()
            .filter_map(|e| {
                let name = words_of(&format!("{} {}", e.name, e.id));
                let keywords = words_of(&e.keywords.join(" "));
                let text = words_of(&format!("{} {} {}", e.what, e.purpose, e.watch_out.as_deref().unwrap_or_default()));
                let found: Vec<usize> = words
                    .iter()
                    .map(|w| {
                        let place = |list: &[String], whole: usize, start: usize| {
                            if list.contains(w) {
                                whole
                            } else if w.len() > 2 && list.iter().any(|x| x.starts_with(w.as_str())) {
                                start
                            } else {
                                0
                            }
                        };
                        place(&name, 12, 6) + place(&keywords, 10, 5) + place(&text, 3, 1)
                    })
                    .filter(|s| *s > 0)
                    .collect();
                if found.is_empty() {
                    return None;
                }
                let of = |starts: &[&str]| starts.iter().any(|p| e.id.starts_with(p));
                let use_for = if of(&["param.", "out.", "rule.", "category.", "control.synth_", "control.import_"]) {
                    0
                } else if WHOLE_FEATURES.contains(&e.id.as_str()) {
                    16
                } else if of(&["control.", "template."]) {
                    4
                } else if e.id.matches('.').count() <= 1 {
                    16
                } else {
                    0
                };
                let score = found.iter().sum::<usize>() + use_for;
                Some((e, score * found.len()))
            })
            .collect();
        hits.sort_by(|a, b| b.1.cmp(&a.1).then(a.0.id.cmp(&b.0.id)));
        hits
    }
}

/// Buttons that stand for a whole part of the program; the search ranks them like the blocks.
const WHOLE_FEATURES: [&str; 16] = [
    "control.import",
    "control.synthetic",
    "control.templates",
    "control.run",
    "control.live",
    "control.robustness",
    "control.batch",
    "control.sync_panel",
    "control.export_report",
    "control.export_python",
    "control.save_pipeline",
    "control.load_pipeline",
    "control.figures_view",
    "control.console_input",
    "control.editor_view",
    "control.tutorials",
];

/// The words of a text in small letters and without a plural s; single letters say nothing.
fn words_of(text: &str) -> Vec<String> {
    text.split(|c: char| !c.is_alphanumeric())
        .map(|w| w.to_lowercase())
        .filter(|w| w.chars().count() > 1)
        .map(|w| match w.strip_suffix('s') {
            Some(one) if one.len() > 3 && !one.ends_with(['s', 'u', 'i']) => one.to_string(),
            _ => w,
        })
        .collect()
}

/// Convenience for building the variable map.
pub fn vars<const N: usize>(pairs: [(&str, String); N]) -> HashMap<String, String> {
    pairs.into_iter().map(|(k, v)| (k.to_string(), v)).collect()
}

/// Format a number compactly for reading: about three digits that count.
pub fn fmt_num(v: f64) -> String {
    let size = v.abs();
    if v.is_nan() {
        "n/a".into()
    } else if v.is_infinite() {
        if v > 0.0 { "infinite".into() } else { "-infinite".into() }
    } else if size < 1e-14 {
        "0".into()
    } else if !(1e-4..1e9).contains(&size) {
        format!("{v:.2e}")
    } else if (v - v.round()).abs() < 1e-9 {
        format!("{}", v.round() as i64)
    } else if size >= 100.0 {
        format!("{v:.1}")
    } else if size >= 1.0 {
        format!("{v:.2}")
    } else if size >= 0.01 {
        format!("{v:.3}")
    } else {
        format!("{v:.*}", (2.0 - size.log10().floor()) as usize)
    }
}

/// At most three digits that count, without zeros at the end: for names and marks.
pub fn fmt_short(v: f64) -> String {
    if v == 0.0 || !v.is_finite() || !(1e-3..1e5).contains(&v.abs()) {
        return fmt_num(v);
    }
    let decimals = (2.0 - v.abs().log10().floor()).max(0.0) as usize;
    let text = format!("{v:.decimals$}");
    if decimals == 0 { text } else { text.trim_end_matches('0').trim_end_matches('.').to_string() }
}

/// A name for a place where the unit stands beside the value: "Mean heart rate (bpm)" with the unit
/// bpm is "Mean heart rate".
pub fn plain_name<'a>(name: &'a str, unit: &str) -> &'a str {
    name.strip_suffix(')').and_then(|n| n.strip_suffix(unit)).and_then(|n| n.strip_suffix(" (")).unwrap_or(name)
}

/// A number with its unit as it is written: "56.2 ms", "94.5%", and nothing behind a bare number.
pub fn with_unit(number: impl std::fmt::Display, unit: &str) -> String {
    match unit {
        "" => number.to_string(),
        "%" => format!("{number}%"),
        _ => format!("{number} {unit}"),
    }
}

/// A length of time for reading: "42.5 s", "5 min 12 s", "8 h 13 min", "9 days 1 h".
pub fn fmt_duration(seconds: f64) -> String {
    let two = |a: u64, first: &str, b: u64, second: &str| if b == 0 { format!("{a} {first}") } else { format!("{a} {first} {b} {second}") };
    match seconds.round() {
        s if (120.0..3600.0).contains(&s) => two(s as u64 / 60, "min", s as u64 % 60, "s"),
        s if (3600.0..172_800.0).contains(&s) => two(s as u64 / 3600, "h", s as u64 / 60 % 60, "min"),
        s if (172_800.0..1e12).contains(&s) => two(s as u64 / 86_400, "days", s as u64 / 3600 % 24, "h"),
        _ => format!("{} s", fmt_num(seconds)),
    }
}

/// "1 channel", "3 channels".
pub fn count(n: usize, noun: &str) -> String {
    format!("{n} {noun}{}", if n == 1 { "" } else { "s" })
}

/// Results that are a yes (1) or a no (0).
const YES_NO: &[&str] =
    &["stable", "converged", "minimum_phase", "maximum_phase", "linear_phase", "allpass", "min_phase", "good_coupling", "af_like_irregularity"];

/// A result for reading, by its name: a probability is never zero, so the smallest ones are given as
/// a limit, and the answer to a question is a word. The name may start with the step.
pub fn fmt_value(name: &str, v: f64) -> String {
    let key = name.rsplit('.').next().unwrap_or(name);
    let numbered = key.strip_prefix("p_").is_some_and(|rest| rest == "bonferroni" || rest.parse::<usize>().is_ok());
    if (key.ends_with("p_value") || key.ends_with("_p") || numbered) && (0.0..1e-4).contains(&v) {
        return "< 0.0001".into();
    }
    match (YES_NO.contains(&key), v) {
        (true, 1.0) => "yes".into(),
        (true, 0.0) => "no".into(),
        _ => fmt_num(v),
    }
}

#[cfg(test)]
mod tests {
    #[test]
    fn a_unit_beside_the_value_is_not_repeated_in_the_name() {
        use super::plain_name;
        assert_eq!(plain_name("Mean heart rate (bpm)", "bpm"), "Mean heart rate");
        assert_eq!(plain_name("Spectral edge 95% (Hz)", "Hz"), "Spectral edge 95%");
        for unchanged in [("LF (normalised units)", ""), ("p value (corrected)", ""), ("Delay (s)", "ms"), ("Gain dB", "dB"), ("RMSSD", "ms")] {
            assert_eq!(plain_name(unchanged.0, unchanged.1), unchanged.0);
        }
    }

    use super::*;

    #[test]
    fn builtin_loads_and_renders() {
        let reg = HelpRegistry::builtin();
        assert!(reg.len() > 100, "only {} help entries", reg.len());
        let v =
            vars([("low_hz", "0.5".into()), ("high_hz", "40".into()), ("fs", "250".into()), ("nyquist", "125".into()), ("true_order", "8".into())]);
        let r = reg.render("filter.bandpass", &v, HelpLevel::Researcher).unwrap();
        assert_eq!(r.name, "Band-pass filter");
        assert!(r.right_now.unwrap().contains("0.5 to 40 Hz"));
        assert!(reg.render("filter.bandpass", &v, HelpLevel::Off).is_none());
    }

    #[test]
    fn search_finds_the_tool_first() {
        let reg = HelpRegistry::builtin();
        for (query, wanted) in [
            ("hum", "filter.notch"),
            ("remove mains hum", "filter.notch"),
            ("eye blinks", "decomp.ica_clean"),
            ("find heartbeats", "ecg.rpeaks"),
            ("tired muscle", "emg.fatigue"),
            ("spectrogram", "timefreq.spectrogram"),
        ] {
            let first: Vec<&str> = reg.search(query).iter().take(4).map(|(e, _)| e.id.as_str()).collect();
            assert!(first.contains(&wanted), "{query}: {first:?}");
        }
        assert!(reg.search("hum").iter().take(6).all(|(e, _)| !e.id.contains("ECG-011")));
        for (query, kind) in [
            ("hum", "filter."),
            ("undo", "control.undo"),
            ("save", "control."),
            ("dark", "control.theme"),
            ("notch", "filter."),
            ("heart rate", "ecg."),
            ("robust", "control.robustness"),
            ("report", "control.export_report"),
            ("open", "control.import"),
        ] {
            let first = reg.search(query).first().map(|(e, _)| e.id.clone()).unwrap();
            assert!(first.starts_with(kind), "{query}: {first}");
        }
        assert!(reg.search(" ").is_empty() && reg.search("xyzzy").is_empty());
    }

    #[test]
    fn numbers_keep_the_digits_that_count() {
        for (v, shown) in [
            (0.0, "0"),
            (3.0, "3"),
            (-1.0, "-1"),
            (0.5, "0.500"),
            (12.345, "12.35"),
            (1234.56, "1234.6"),
            (0.00123456, "0.00123"),
            (0.000321, "0.000321"),
            (3.2e-7, "3.20e-7"),
            (-4.5e-12, "-4.50e-12"),
            (1e-17, "0"),
            (2.5e12, "2.50e12"),
            (f64::NAN, "n/a"),
            (f64::INFINITY, "infinite"),
        ] {
            assert_eq!(fmt_num(v), shown, "{v}");
        }
        for (v, shown) in [(62.5, "62.5"), (125.0, "125"), (31.25, "31.2"), (7.8125, "7.81"), (0.5, "0.5"), (1234.5, "1234"), (0.0, "0")] {
            assert_eq!(fmt_short(v), shown, "{v}");
        }
        assert_eq!((count(1, "beat"), count(0, "beat"), count(7, "beat")), ("1 beat".into(), "0 beats".into(), "7 beats".into()));
        assert_eq!((with_unit(56.2, "ms"), with_unit("94.5", "%"), with_unit(3, "")), ("56.2 ms".into(), "94.5%".into(), "3".into()));
        for (name, v, shown) in [
            ("compare.p_value", 1e-9, "< 0.0001"),
            ("anova_p", 0.03, "0.030"),
            ("p_2", 0.0, "< 0.0001"),
            ("bode.stable", 1.0, "yes"),
            ("converged", 0.0, "no"),
            ("p_waves", 0.0, "0"),
        ] {
            assert_eq!(fmt_value(name, v), shown, "{name}");
        }
    }

    #[test]
    fn a_length_of_time_is_read_at_a_glance() {
        for (s, text) in [
            (0.5, "0.500 s"),
            (61.0, "61 s"),
            (120.0, "2 min"),
            (312.0, "5 min 12 s"),
            (3600.0, "1 h"),
            (29_568.0, "8 h 12 min"),
            (86_400.0, "24 h"),
            (779_692.2, "9 days"),
            (608_400.0, "7 days 1 h"),
        ] {
            assert_eq!(fmt_duration(s), text);
        }
    }

    #[test]
    fn numbered_results_share_their_text() {
        let reg = HelpRegistry::builtin();
        for (numbered, general) in [
            ("math.polynomial.out.root_3_im", "out.root_im"),
            ("spectrum.aperiodic.out.peak12_height_log10", "spectrum.aperiodic.out.peak_height_log10"),
            ("stats.mixed_model.out.coef_0", "out.coef"),
        ] {
            assert_eq!(reg.get(numbered).unwrap_or_else(|| panic!("no text for {numbered}")).id, general);
        }
        assert!(reg.get("hrv.time_domain.out.nothing_like_this_7").is_none());
    }

    #[test]
    fn every_entry_has_the_two_core_sentences() {
        let reg = HelpRegistry::builtin();
        for e in reg.entries() {
            assert!(!e.what.trim().is_empty(), "{} has no 'what'", e.id);
            assert!(!e.name.trim().is_empty(), "{} has no name", e.id);
            assert!(e.what.len() < 400, "{} 'what' is too long for a hover box", e.id);
        }
    }

    #[test]
    fn search_finds_mains_hum() {
        let hits = HelpRegistry::builtin().search("remove mains hum");
        assert!(!hits.is_empty());
        let top: Vec<&str> = hits.iter().take(4).map(|h| h.0.id.as_str()).collect();
        assert!(top.contains(&"filter.notch"), "top hits were {top:?}");
        assert!(top.iter().all(|id| id.contains("mains") || id.contains("notch")), "top hits were {top:?}");
    }

    #[test]
    fn fill_leaves_unknown_placeholders_visible() {
        let v = vars([("a", "1".into())]);
        assert_eq!(HelpRegistry::fill("{a} and {b}", &v), "1 and {b}");
    }
}
