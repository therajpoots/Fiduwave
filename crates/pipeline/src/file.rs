//! Pipeline files (TOML): metadata, steps, overrides and an optional conclusion (F4).

use fiduwave_rules::Override;
use fiduwave_signal_model::Params;
use serde::{Deserialize, Serialize};

fn default_true() -> bool {
    true
}

#[derive(Debug, Clone, PartialEq, Serialize, Deserialize, Default)]
pub struct PipelineMeta {
    pub name: String,
    #[serde(default)]
    pub version: u32,
    #[serde(default)]
    pub description: String,
    /// `step_id.output` shown in the trust bar and used by the robustness test.
    #[serde(default)]
    pub target: Option<String>,
    /// Channel name to start from; `None` = first channel of the matching type or the first channel.
    #[serde(default)]
    pub channel: Option<String>,
}

#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct Step {
    pub id: String,
    pub block: String,
    /// `"input"` = the recording channel; otherwise the id of another step.
    #[serde(default = "default_input")]
    pub input: String,
    #[serde(default = "default_true")]
    pub enabled: bool,
    #[serde(default)]
    pub params: Params,
}

fn default_input() -> String {
    "input".into()
}

/// A step that cannot use what its input gives.
#[derive(Debug, Clone, PartialEq)]
pub struct Misfit {
    pub step: String,
    pub needs: crate::DataKind,
    pub from: String,
    pub gets: crate::DataKind,
}

impl Misfit {
    /// "needs a spectrum, but 'input' gives a signal"
    pub fn reason(&self) -> String {
        format!("needs {}, but '{}' gives {}", self.needs.words(), self.from, self.gets.words())
    }
}

/// A statement tested across robustness variants (F4): `output op value`.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct Conclusion {
    /// `step_id.output`
    pub output: String,
    /// One of `>`, `<`, `>=`, `<=`.
    pub op: String,
    pub value: f64,
}

impl Step {
    /// The settings that name another step, such as the second input.
    fn step_settings(&self) -> Vec<&'static str> {
        crate::block(&self.block).map(|b| b.params.iter().filter(|p| p.kind == crate::ParamKind::StepRef).map(|p| p.id).collect()).unwrap_or_default()
    }

    /// The names of the steps from which this one takes something.
    pub fn sources(&self) -> impl Iterator<Item = &str> {
        let names = self.step_settings();
        std::iter::once(self.input.as_str())
            .chain(self.params.iter().filter(move |(k, _)| names.contains(&k.as_str())).filter_map(|(_, v)| v.as_str()))
    }

    /// The same, to change them.
    fn sources_mut(&mut self) -> Vec<&mut String> {
        let names = self.step_settings();
        let mut out = vec![&mut self.input];
        out.extend(self.params.iter_mut().filter(|(k, _)| names.contains(&k.as_str())).filter_map(|(_, v)| match v {
            fiduwave_signal_model::ParamValue::Str(s) => Some(s),
            _ => None,
        }));
        out
    }
}

impl Conclusion {
    pub fn holds(&self, v: f64) -> bool {
        match self.op.as_str() {
            ">" => v > self.value,
            "<" => v < self.value,
            ">=" => v >= self.value,
            "<=" => v <= self.value,
            _ => false,
        }
    }

    pub fn text(&self) -> String {
        format!("{} {} {}", self.output, self.op, fiduwave_help::fmt_num(self.value))
    }
}

#[derive(Debug, Clone, PartialEq, Serialize, Deserialize, Default)]
pub struct Pipeline {
    pub pipeline: PipelineMeta,
    #[serde(rename = "step", default)]
    pub steps: Vec<Step>,
    #[serde(rename = "override", default)]
    pub overrides: Vec<Override>,
    #[serde(default)]
    pub conclusion: Option<Conclusion>,
}

impl Pipeline {
    pub fn from_toml(text: &str) -> Result<Pipeline, String> {
        let p: Pipeline = toml::from_str(text).map_err(|e| format!("pipeline file: {e}"))?;
        p.validate()?;
        Ok(p)
    }

    pub fn to_toml(&self) -> String {
        toml::to_string_pretty(self).unwrap_or_default()
    }

    pub fn load(path: &std::path::Path) -> Result<Pipeline, String> {
        let text = std::fs::read_to_string(path).map_err(|e| format!("{}: {e}", path.display()))?;
        Pipeline::from_toml(&text)
    }

    pub fn save(&self, path: &std::path::Path) -> Result<(), String> {
        std::fs::write(path, self.to_toml()).map_err(|e| format!("{}: {e}", path.display()))
    }

    /// BLAKE3 of the canonical TOML (E1, F7).
    pub fn hash(&self) -> String {
        blake3::hash(self.to_toml().as_bytes()).to_hex().to_string()
    }

    pub fn step(&self, id: &str) -> Option<&Step> {
        self.steps.iter().find(|s| s.id == id)
    }

    pub fn step_mut(&mut self, id: &str) -> Option<&mut Step> {
        self.steps.iter_mut().find(|s| s.id == id)
    }

    /// Structural validation: unique ids, known blocks, inputs defined earlier, parameter ranges.
    pub fn validate(&self) -> Result<(), String> {
        let mut seen: Vec<&str> = Vec::new();
        for s in &self.steps {
            if seen.contains(&s.id.as_str()) {
                return Err(format!("duplicate step id '{}'", s.id));
            }
            let def = crate::block(&s.block).ok_or_else(|| format!("step '{}': unknown block '{}'", s.id, s.block))?;
            if s.input != "input" && !seen.contains(&s.input.as_str()) {
                return Err(format!("step '{}': input '{}' is not a step defined before it", s.id, s.input));
            }
            let errs = def.validate_params(&s.params);
            if !errs.is_empty() {
                return Err(format!("step '{}': {}", s.id, errs.join("; ")));
            }
            if let Some(second) = s.params.get("second_input").and_then(|v| v.as_str()) {
                if !second.is_empty() && second != "input" && !seen.contains(&second) {
                    return Err(format!("step '{}': second input '{}' is not a step defined before it", s.id, second));
                }
            }
            seen.push(&s.id);
        }
        if let Some(t) = &self.pipeline.target {
            let (sid, _) = t.split_once('.').ok_or("target must be 'step_id.output'")?;
            if self.step(sid).is_none() {
                return Err(format!("target refers to unknown step '{sid}'"));
            }
        }
        Ok(())
    }

    /// The steps whose first number can stand for the whole run while nobody has chosen a main result,
    /// the best one first: from the end, those that measure something and that no other step goes on
    /// with (a figure only shows them), then the others that measure. Filters and checks of the
    /// quality are not asked.
    pub fn main_steps(&self) -> Vec<&Step> {
        use crate::Category::{Filter, Generator, Plot, Preprocess, Quality};
        let is_plot = |s: &Step| crate::block(&s.block).is_some_and(|b| b.category == Plot);
        let measures = |s: &Step| {
            crate::block(&s.block).is_some_and(|b| {
                b.outputs.iter().any(|o| crate::is_result(o)) && !matches!(b.category, Filter | Generator | Plot | Preprocess | Quality)
            })
        };
        let is_used = |id: &str| self.steps.iter().any(|s| s.enabled && !is_plot(s) && s.sources().any(|from| from == id));
        let mut steps: Vec<&Step> = self.steps.iter().rev().filter(|s| s.enabled && measures(s)).collect();
        steps.sort_by_key(|s| is_used(&s.id));
        steps
    }

    /// Ids of the steps that consume `id`'s output, directly or indirectly.
    pub fn downstream_blocks(&self, id: &str) -> Vec<String> {
        let mut out = Vec::new();
        let mut seen = std::collections::BTreeSet::new();
        let mut frontier = vec![id];
        while let Some(cur) = frontier.pop() {
            for s in self.steps.iter().filter(|s| s.input == cur && s.enabled) {
                if !out.contains(&s.block) {
                    out.push(s.block.clone());
                }
                if seen.insert(s.id.as_str()) {
                    frontier.push(&s.id);
                }
            }
        }
        out
    }

    /// What the step `id` gives; `None` for the recording itself and for steps that give anything.
    fn gives(&self, id: &str) -> Option<crate::DataKind> {
        let def = crate::block(&self.step(id)?.block)?;
        match def.output {
            _ if def.gives_anything() => None,
            // a plot hands on what it got
            crate::DataKind::Any => self.gives(&self.step(id)?.input),
            kind => Some(kind),
        }
    }

    /// Can `block` work with what the step `from` gives? The recording itself always counts as
    /// possible, because it may hold samples, intervals or images.
    pub fn accepts(&self, block: &str, from: &str) -> bool {
        match (crate::block(block), self.gives(from)) {
            (Some(b), Some(kind)) => crate::exec::compatible(b.input, kind),
            _ => true,
        }
    }

    /// The steps that cannot use what their input gives, when the recording itself gives `first`.
    pub fn misfits(&self, first: crate::DataKind) -> Vec<Misfit> {
        let mut gives = std::collections::BTreeMap::from([("input", first)]);
        let mut found = Vec::new();
        for s in &self.steps {
            let Some(def) = crate::block(&s.block) else { continue };
            let gets = gives.get(s.input.as_str()).copied().unwrap_or(first);
            let out = match def.output {
                // a step that is switched off hands on what it gets
                _ if !s.enabled => gets,
                _ if def.gives_anything() => crate::DataKind::Any,
                crate::DataKind::Any => gets,
                kind => kind,
            };
            gives.insert(&s.id, out);
            if s.enabled && !crate::exec::compatible(def.input, gets) {
                found.push(Misfit { step: s.id.clone(), needs: def.input, from: s.input.clone(), gets });
            }
        }
        found
    }

    /// The step from which a new `block` takes its input: the wanted one, or the nearest one before
    /// it that gives what the block needs. A recording mostly holds samples; for a block that needs
    /// anything else a step on another branch is asked before the recording.
    fn nearest_source(&self, wanted: &str, block: &str) -> String {
        let mut at = wanted.to_string();
        while let Some(step) = self.step(&at) {
            if self.accepts(block, &at) {
                return at;
            }
            at = step.input.clone();
        }
        let takes_samples = crate::block(block).is_none_or(|b| crate::exec::compatible(b.input, crate::DataKind::Samples));
        let elsewhere = if takes_samples { None } else { self.sources_of(block).into_iter().next() };
        elsewhere.unwrap_or_else(|| "input".into())
    }

    /// The steps that are known to give what `block` needs, the last one first.
    pub fn sources_of(&self, block: &str) -> Vec<String> {
        let Some(needs) = crate::block(block).map(|b| b.input) else { return Vec::new() };
        let gives = |s: &&Step| s.enabled && self.gives(&s.id).is_some_and(|kind| crate::exec::compatible(needs, kind));
        self.steps.iter().rev().filter(gives).map(|s| s.id.clone()).collect()
    }

    /// A step with its default settings and a name that is still free.
    fn new_step(&self, block: &str, input: &str) -> Step {
        let base = block.rsplit('.').next().unwrap_or(block);
        let mut id = base.to_string();
        let mut n = 1;
        while self.step(&id).is_some() || id == "input" {
            n += 1;
            id = format!("{base}{n}");
        }
        Step { id, block: block.to_string(), input: input.to_string(), enabled: true, params: Params::new() }
    }

    /// Can `step` work with what `block` gives?
    fn is_fed_by(step: &Step, block: &str) -> bool {
        match (crate::block(block).map(|b| b.output), crate::block(&step.block)) {
            (Some(crate::DataKind::Any), _) => true,
            (Some(kind), Some(b)) => crate::exec::compatible(b.input, kind),
            _ => false,
        }
    }

    /// Add a step after `after` (`"input"` is the recording; `None` is the end) with a fresh unique
    /// id. When the wanted step cannot feed the new one, the nearest step before it does. The new
    /// step goes in between when the steps behind can use what it gives; otherwise it becomes a
    /// branch, so that adding a step never breaks an existing chain.
    pub fn add_step(&mut self, block: &str, after: Option<&str>) -> String {
        let wanted = after.map(|a| a.to_string()).or_else(|| self.steps.last().map(|s| s.id.clone())).unwrap_or_else(|| "input".into());
        let input = self.nearest_source(&wanted, block);
        let behind: Vec<usize> = self.steps.iter().enumerate().filter(|(_, s)| s.input == input).map(|(i, _)| i).collect();
        let between = after.is_some() && input == wanted && !behind.is_empty() && behind.iter().all(|i| Self::is_fed_by(&self.steps[*i], block));
        if !between {
            return self.add_branch(block, &wanted);
        }
        let step = self.new_step(block, &input);
        let id = step.id.clone();
        for i in &behind {
            self.steps[*i].input = id.clone();
        }
        self.steps.insert(behind[0], step);
        id
    }

    /// Add a step that takes what `from` gives, or the nearest step before it that fits. Nothing that
    /// was there changes.
    pub fn add_branch(&mut self, block: &str, from: &str) -> String {
        let step = self.new_step(block, &self.nearest_source(from, block));
        let id = step.id.clone();
        self.steps.push(step);
        id
    }

    /// Can `block` stand on the wire from the step `from` to the step `to`?
    pub fn fits_between(&self, block: &str, from: &str, to: &str) -> bool {
        self.accepts(block, from) && self.step(to).is_some_and(|s| s.input == from && Self::is_fed_by(s, block))
    }

    /// Put a step on the wire from `from` to `to`. Other steps behind `from` keep what they take.
    pub fn insert_between(&mut self, block: &str, from: &str, to: &str) -> String {
        let step = self.new_step(block, from);
        let id = step.id.clone();
        let place = self.steps.iter().position(|s| s.id == to).unwrap_or(self.steps.len());
        if let Some(s) = self.steps.get_mut(place) {
            s.input = id.clone();
        }
        self.steps.insert(place, step);
        id
    }

    /// Does a step take anything from `source`, directly or through other steps?
    pub fn depends_on(&self, step: &str, source: &str) -> bool {
        let mut seen: Vec<&str> = Vec::new();
        let mut open = vec![step];
        while let Some(at) = open.pop() {
            for from in self.step(at).into_iter().flat_map(|s| s.sources()) {
                if from == source {
                    return true;
                }
                if !seen.contains(&from) {
                    seen.push(from);
                    open.push(from);
                }
            }
        }
        false
    }

    /// Put every step behind all those it takes something from, and leave the order alone otherwise.
    /// A step whose source is gone takes the recording.
    pub fn sort_steps(&mut self) {
        let mut waiting = std::mem::take(&mut self.steps);
        for step in &mut waiting {
            // an empty second input means "none"
            if step.input.is_empty() {
                step.input = "input".into();
            }
        }
        while !waiting.is_empty() {
            let is_ready = |s: &Step| s.sources().all(|from| from.is_empty() || from == "input" || self.step(from).is_some());
            let next = match waiting.iter().position(is_ready) {
                Some(next) => next,
                None => {
                    let known: Vec<String> = self.steps.iter().map(|s| s.id.clone()).collect();
                    for source in waiting[0].sources_mut() {
                        if !source.is_empty() && source != "input" && !known.contains(source) {
                            *source = "input".into();
                        }
                    }
                    0
                }
            };
            self.steps.push(waiting.remove(next));
        }
    }

    /// A copy of a step with the same settings and the same input, beside the original.
    pub fn duplicate_step(&mut self, id: &str) -> Option<String> {
        let at = self.steps.iter().position(|s| s.id == id)?;
        let base = id.trim_end_matches(|c: char| c.is_ascii_digit());
        let base = if base.is_empty() { id } else { base };
        let new = (2..).map(|n| format!("{base}{n}")).find(|new| self.step(new).is_none())?;
        let copy = Step { id: new.clone(), ..self.steps[at].clone() };
        self.steps.insert(at + 1, copy);
        Some(new)
    }

    /// Remove a step, re-linking its consumers to its input. What was said about its numbers goes with it.
    pub fn remove_step(&mut self, id: &str) {
        let Some(pos) = self.steps.iter().position(|s| s.id == id) else { return };
        let input = self.steps.remove(pos).input;
        for source in self.steps.iter_mut().flat_map(|s| s.sources_mut()).filter(|s| *s == id) {
            source.clone_from(&input);
        }
        let is_of_step = |output: &str| output.split('.').next() == Some(id);
        self.pipeline.target.take_if(|t| is_of_step(t));
        self.conclusion.take_if(|c| is_of_step(&c.output));
        self.overrides.retain(|o| o.step.as_deref() != Some(id));
    }

    /// Give a step another id, everywhere it is named.
    pub fn rename_step(&mut self, old: &str, new: &str) {
        for step in self.steps.iter_mut() {
            if step.id == old {
                step.id = new.to_string();
            }
            for source in step.sources_mut().into_iter().filter(|s| *s == old) {
                *source = new.to_string();
            }
        }
        let output = |text: &str| text.strip_prefix(old).filter(|rest| rest.starts_with('.')).map(|rest| format!("{new}{rest}"));
        if let Some(t) = self.pipeline.target.as_deref().and_then(output) {
            self.pipeline.target = Some(t);
        }
        if let Some(c) = &mut self.conclusion {
            c.output = output(&c.output).unwrap_or(std::mem::take(&mut c.output));
        }
        for o in self.overrides.iter_mut().filter(|o| o.step.as_deref() == Some(old)) {
            o.step = Some(new.to_string());
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    const EXAMPLE: &str = r#"
[pipeline]
name = "test"
target = "td.rmssd"

[[step]]
id = "filt"
block = "filter.bandpass"
input = "input"
[step.params]
low_hz = 0.5
high_hz = 40.0

[[step]]
id = "peaks"
block = "ecg.rpeaks"
input = "filt"

[[step]]
id = "td"
block = "hrv.time_domain"
input = "peaks"

[[override]]
rule = "ECG-009"
reason = "device limit"
"#;

    #[test]
    fn parses_and_roundtrips() {
        let p = Pipeline::from_toml(EXAMPLE).unwrap();
        assert_eq!(p.steps.len(), 3);
        assert_eq!(p.overrides.len(), 1);
        let text = p.to_toml();
        let again = Pipeline::from_toml(&text).unwrap();
        assert_eq!(p, again);
        assert_eq!(p.downstream_blocks("filt"), vec!["ecg.rpeaks", "hrv.time_domain"]);
    }

    #[test]
    fn rejects_bad_input_reference() {
        let bad = EXAMPLE.replace("input = \"filt\"", "input = \"nothing\"");
        assert!(Pipeline::from_toml(&bad).is_err());
    }

    #[test]
    fn add_and_remove_relink() {
        let mut p = Pipeline::from_toml(EXAMPLE).unwrap();
        let id = p.add_step("filter.notch", Some("filt"));
        assert_eq!(p.step("peaks").unwrap().input, id);
        p.remove_step(&id);
        assert_eq!(p.step("peaks").unwrap().input, "filt");
    }
}

#[cfg(test)]
mod add_tests {
    use super::*;

    #[test]
    fn a_new_step_goes_between_or_beside() {
        let mut p = crate::templates::load("spectrum").unwrap();
        p.steps.clear();
        p.pipeline.target = None;
        p.add_step("filter.bandpass", None);
        p.add_step("ecg.rpeaks", Some("bandpass"));
        p.add_step("ecg.template_beat", Some("rpeaks"));
        // a notch fits between the filter and the detector
        p.add_step("filter.notch", Some("bandpass"));
        assert_eq!(p.step("rpeaks").unwrap().input, "notch");
        // the heart rate is a signal, the average beat needs peaks: a branch
        p.add_step("ecg.heart_rate", Some("rpeaks"));
        assert_eq!(p.step("template_beat").unwrap().input, "rpeaks");
        assert_eq!(p.step("heart_rate").unwrap().input, "rpeaks");
        // a step for samples, wanted behind a table of numbers, goes back to the nearest samples
        p.add_step("hrv.time_domain", Some("rpeaks"));
        p.add_step("spectrum.welch", Some("time_domain"));
        assert_eq!(p.step("welch").unwrap().input, "notch");
        assert!(!p.accepts("filter.bandpass", "time_domain"));
        // heartbeats are found on another branch: the new step goes there and not to the recording
        p.add_step("spectrum.periodogram", Some("input"));
        p.add_step("hrv.nonlinear", Some("periodogram"));
        assert_eq!(p.step("nonlinear").unwrap().input, "rpeaks");
        p.remove_step("nonlinear");
        p.remove_step("periodogram");
        // at the start: everything that took the recording takes the repaired one
        p.add_step("math.fill_gaps", Some("input"));
        assert_eq!(p.step("bandpass").unwrap().input, "fill_gaps");
        assert_eq!(p.steps[0].id, "fill_gaps");
        assert_eq!(p.validate(), Ok(()));
    }

    /// A step dropped beside the others changes none of them; dropped on a wire it changes this wire only.
    #[test]
    fn a_step_can_stand_beside_or_on_one_wire() {
        let mut p = crate::templates::load("spectrum").unwrap();
        p.steps.clear();
        p.pipeline.target = None;
        p.add_step("filter.bandpass", None);
        p.add_step("ecg.rpeaks", Some("bandpass"));
        p.add_branch("spectrum.welch", "bandpass");
        p.add_branch("math.moving", "bandpass");
        assert_eq!(p.step("rpeaks").unwrap().input, "bandpass");
        assert!(p.fits_between("filter.notch", "bandpass", "rpeaks") && !p.fits_between("spectrum.welch", "bandpass", "rpeaks"));
        assert!(!p.fits_between("filter.notch", "input", "rpeaks"), "there is no such wire");
        let id = p.insert_between("filter.notch", "bandpass", "rpeaks");
        assert_eq!((p.step("rpeaks").unwrap().input.as_str(), p.step("welch").unwrap().input.as_str()), (id.as_str(), "bandpass"));
        assert_eq!(p.validate(), Ok(()));
    }

    /// A second input counts like the first: the order follows it, and no circle goes through it.
    #[test]
    fn second_inputs_count_for_the_order() {
        let mut p = crate::templates::load("spectrum").unwrap();
        p.steps.clear();
        p.pipeline.target = None;
        p.add_step("math.arithmetic", None);
        p.add_branch("filter.lowpass", "input");
        p.add_branch("filter.highpass", "arithmetic");
        p.step_mut("arithmetic").unwrap().params.insert("second_input".into(), "lowpass".into());
        assert!(p.validate().is_err());
        p.sort_steps();
        assert_eq!(p.steps.iter().map(|s| s.id.as_str()).collect::<Vec<_>>(), ["lowpass", "arithmetic", "highpass"]);
        assert_eq!(p.validate(), Ok(()));
        assert!(p.depends_on("highpass", "lowpass") && p.depends_on("highpass", "input") && !p.depends_on("lowpass", "arithmetic"));
        // a source that is gone
        p.step_mut("arithmetic").unwrap().params.insert("second_input".into(), "nobody".into());
        p.sort_steps();
        assert_eq!(p.validate(), Ok(()));
        assert_eq!(p.step("arithmetic").unwrap().params["second_input"].as_str(), Some("input"));
    }

    #[test]
    fn a_copy_stands_beside_its_original() {
        let mut p = crate::templates::load("hrv_short_term").unwrap();
        let of = p.steps[1].clone();
        let new = p.duplicate_step(&of.id).unwrap();
        let copy = p.step(&new).unwrap();
        assert_eq!((&copy.block, &copy.input, &copy.params), (&of.block, &of.input, &of.params));
        let again = p.duplicate_step(&new).unwrap();
        assert!(again != new && again != of.id);
        // nothing that followed the original has moved to a copy
        assert!(p.steps.iter().all(|s| s.input != new && s.input != again));
        assert_eq!(p.validate(), Ok(()));
    }

    #[test]
    fn a_new_name_and_a_removal_reach_second_inputs() {
        let mut p = Pipeline::from_toml(
            "[pipeline]\nname = \"two\"\ntarget = \"both.r_squared\"\n[[step]]\nid = \"a\"\nblock = \"filter.lowpass\"\n[[step]]\nid = \"b\"\nblock = \"filter.highpass\"\ninput = \"a\"\n[[step]]\nid = \"both\"\nblock = \"stats.correlation\"\ninput = \"a\"\n[step.params]\nsecond_input = \"b\"\n[conclusion]\noutput = \"both.r_squared\"\nop = \">\"\nvalue = 0.5\n",
        )
        .unwrap();
        p.rename_step("b", "fast");
        p.rename_step("both", "same");
        let second = |p: &Pipeline| p.step("same").unwrap().params["second_input"].as_str().unwrap().to_string();
        assert_eq!((second(&p).as_str(), p.pipeline.target.as_deref()), ("fast", Some("same.r_squared")));
        assert_eq!(p.conclusion.as_ref().unwrap().output, "same.r_squared");
        assert_eq!(p.validate(), Ok(()));
        p.remove_step("fast");
        assert_eq!(second(&p), "a");
        assert_eq!(p.validate(), Ok(()));
        // what was said about the numbers of a step goes with the step
        p.remove_step("same");
        assert_eq!((&p.pipeline.target, &p.conclusion), (&None, &None));
        assert_eq!(p.validate(), Ok(()));
    }

    #[test]
    fn the_step_a_pipeline_leads_to_gives_the_main_result() {
        let mut p = crate::templates::load("hrv_short_term").unwrap();
        let main = |p: &Pipeline| p.main_steps().first().map(|s| s.block.clone());
        // three steps end this pipeline: the last of them counts
        assert_eq!(main(&p).as_deref(), Some("hrv.nonlinear"));
        for id in ["nl", "fd", "td"] {
            p.remove_step(id);
        }
        // the target was in a removed step
        assert_eq!((p.pipeline.target.as_deref(), p.validate()), (None, Ok(())));
        assert_eq!(main(&p).as_deref(), Some("hrv.clean"));
        // a figure at the end shows a result, it is none
        p.add_step("ecg.heart_rate", Some("clean"));
        p.add_step("plot.signal", Some("heart_rate"));
        assert_eq!(main(&p).as_deref(), Some("ecg.heart_rate"));
        p.step_mut("heart_rate").unwrap().enabled = false;
        assert_eq!(main(&p).as_deref(), Some("hrv.clean"));
        // nothing is measured by a filter
        p.steps.retain(|s| s.block == "filter.bandpass");
        assert_eq!(main(&p), None);
    }
}
