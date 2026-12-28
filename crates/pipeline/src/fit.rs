//! A ready pipeline was made for a recording with certain channels and marks. This fits it to another
//! one: a channel of the same kind takes the place of one with another name, a branch whose sensor is
//! missing is left out, and marks that nobody made give way to the whole recording.

use crate::file::Pipeline;
use fiduwave_io::guess::guess_signal_type_from_name;
use fiduwave_signal_model::{ParamValue, Recording, SignalType};

/// Kinds of signal that can stand for each other: a nasal tube and a belt both see the breath.
fn stands_for(wanted: SignalType, there: SignalType) -> bool {
    use SignalType::*;
    wanted == there || matches!((wanted, there), (Airflow, Respiration) | (Respiration, Airflow) | (Gaze, Eog) | (Eog, Gaze))
}

impl Pipeline {
    /// Fit a ready pipeline to a recording. Tells in whole sentences what was changed.
    pub fn fit_to(&mut self, rec: &Recording) -> Vec<String> {
        let mut said = Vec::new();
        self.fit_channels(rec, &mut said);
        self.fit_stages(rec, &mut said);
        self.fit_marks(rec, &mut said);
        // what was measured on two marked stretches is now the same measurement twice
        while let Some((kept, twin)) = self.twins() {
            self.join_twins(&kept, &twin);
        }
        // and a comparison of the two compares a thing with itself
        let with_itself = |s: &crate::Step| s.params.get("second_input").and_then(|v| v.as_str()) == Some(s.input.as_str());
        while let Some(id) = self.steps.iter().find(|s| with_itself(s)).map(|s| s.id.clone()) {
            self.remove_branch(&id);
        }
        said
    }

    fn fit_channels(&mut self, rec: &Recording, said: &mut Vec<String>) {
        let named = |s: &crate::Step| s.params.get("other_channel").and_then(|v| v.as_str()).filter(|n| !n.is_empty()).map(str::to_string);
        let mut taken: Vec<String> = self.steps.iter().filter_map(named).filter(|n| rec.channel(n).is_some()).collect();
        for id in self.steps.iter().map(|s| s.id.clone()).collect::<Vec<_>>() {
            // an earlier removal can have taken this one along
            let Some(name) = self.step(&id).and_then(named).filter(|n| rec.channel(n).is_none()) else { continue };
            let by_name = guess_signal_type_from_name(&name);
            let own = self.steps.iter().filter(|s| s.input == id || s.id == id).flat_map(|s| crate::exec::signals_of(&s.block)).copied();
            let wanted: Vec<SignalType> = Some(by_name).filter(|t| *t != SignalType::Unknown).into_iter().chain(own).collect();
            let free = |taken: &[String], w: SignalType| {
                rec.channels.iter().find(|c| stands_for(w, c.signal_type) && !taken.contains(&c.name)).map(|c| c.name.clone())
            };
            match wanted.iter().find_map(|w| free(&taken, *w)) {
                Some(other) => {
                    said.push(format!("Channel '{other}' takes the place of '{name}'."));
                    taken.push(other.clone());
                    if let Some(s) = self.step_mut(&id) {
                        s.params.insert("other_channel".into(), ParamValue::Str(other));
                    }
                }
                None => {
                    let gone = self.remove_branch(&id);
                    said.push(format!(
                        "The recording has no '{name}', so {} left out.",
                        if gone.len() == 1 {
                            format!("step '{id}' is")
                        } else {
                            format!("the steps {} are", gone.iter().map(|g| format!("'{g}'")).collect::<Vec<_>>().join(", "))
                        }
                    ));
                }
            }
        }
    }

    /// A file with the stages of the night alone has no signal to look at.
    fn fit_stages(&mut self, rec: &Recording, said: &mut Vec<String>) {
        let only_stages = !rec.channels.is_empty() && rec.channels.iter().all(|c| c.signal_type == SignalType::SleepStage);
        let looks_at_signal = |s: &&crate::Step| s.input == "input" && !s.block.starts_with("sleep.");
        if !only_stages || self.steps.iter().all(|s| looks_at_signal(&s)) {
            return;
        }
        let mut gone = Vec::new();
        while let Some(id) = self.steps.iter().find(looks_at_signal).map(|s| s.id.clone()) {
            gone.extend(self.remove_branch(&id));
        }
        if !gone.is_empty() {
            said.push(format!(
                "The recording holds sleep stages but no EEG, so {} left out.",
                if gone.len() == 1 {
                    format!("step '{}' is", gone[0])
                } else {
                    format!("the steps {} are", gone.iter().map(|g| format!("'{g}'")).collect::<Vec<_>>().join(", "))
                }
            ));
        }
    }

    fn fit_marks(&mut self, rec: &Recording, said: &mut Vec<String>) {
        let marked = |label: &str| rec.events.iter().any(|e| e.label.to_lowercase().contains(&label.to_lowercase()));
        let mut missing: Vec<String> = Vec::new();
        for s in &mut self.steps {
            let Some(label) = s.params.get("event_label").and_then(|v| v.as_str()).filter(|l| !l.is_empty() && !marked(l)).map(str::to_string) else {
                continue;
            };
            s.params.insert("event_label".into(), ParamValue::Str(String::new()));
            if !missing.contains(&label) {
                missing.push(label);
            }
        }
        if !missing.is_empty() {
            let list = missing.iter().map(|m| format!("'{m}'")).collect::<Vec<_>>().join(" and ");
            said.push(format!(
                "Nothing is marked {list} in this recording, so {} is used.",
                if rec.events.is_empty() { "the whole of it" } else { "everything that is marked, or the whole of it," }
            ));
        }
    }

    /// Take a step out together with everything that rests on it. Returns what was removed.
    fn remove_branch(&mut self, id: &str) -> Vec<String> {
        let gone: Vec<String> = self.steps.iter().filter(|s| s.id == id || self.depends_on(&s.id, id)).map(|s| s.id.clone()).collect();
        self.steps.retain(|s| !gone.contains(&s.id));
        let rests = |output: &str| output.split('.').next().is_some_and(|step| gone.iter().any(|g| g == step));
        if self.pipeline.target.as_deref().is_some_and(rests) {
            self.pipeline.target = None;
        }
        if self.conclusion.as_ref().is_some_and(|c| rests(&c.output)) {
            self.conclusion = None;
        }
        gone
    }

    /// Two steps that do the same with the same.
    fn twins(&self) -> Option<(String, String)> {
        self.steps.iter().enumerate().find_map(|(i, a)| {
            let twin =
                self.steps[i + 1..].iter().find(|b| a.block == b.block && a.input == b.input && a.params == b.params && a.enabled == b.enabled)?;
            // two pictures or two copies in one pipeline are meant; marks that were taken away are not
            a.params.get("event_label")?;
            Some((a.id.clone(), twin.id.clone()))
        })
    }

    fn join_twins(&mut self, kept: &str, twin: &str) {
        self.steps.retain(|s| s.id != twin);
        for s in &mut self.steps {
            if s.input == twin {
                s.input = kept.into();
            }
            if s.params.get("second_input").and_then(|v| v.as_str()) == Some(twin) {
                s.params.insert("second_input".into(), ParamValue::Str(kept.into()));
            }
        }
        let moved = |output: &str| output.strip_prefix(twin).filter(|rest| rest.starts_with('.')).map(|rest| format!("{kept}{rest}"));
        if let Some(new) = self.pipeline.target.as_deref().and_then(moved) {
            self.pipeline.target = Some(new);
        }
        if let Some(c) = &mut self.conclusion {
            if let Some(new) = moved(&c.output) {
                c.output = new;
            }
        }
    }

    /// Does the main result rest on this step? Without any result every step matters.
    pub fn main_rests_on(&self, id: &str) -> bool {
        let chosen = self.pipeline.target.as_deref().and_then(|t| t.split('.').next()).filter(|s| self.step(s).is_some());
        match chosen.or(self.main_steps().first().map(|s| s.id.as_str())) {
            Some(main) => main == id || self.depends_on(main, id),
            None => true,
        }
    }
}

#[cfg(test)]
mod tests {
    use crate::templates;
    use fiduwave_signal_model::{Channel, Recording, SignalType, Unit};

    fn recording(channels: &[(&str, SignalType, Unit)]) -> Recording {
        let mut rec = Recording::new("other");
        for (name, kind, unit) in channels {
            rec.channels.push(Channel::new(*name, *kind, *unit, 100.0, vec![0.0; 1000]));
        }
        rec
    }

    #[test]
    fn a_branch_without_its_sensor_is_left_out() {
        let mut p = templates::load("night_oxygen").unwrap();
        let said = p.fit_to(&recording(&[("SpO2", SignalType::OxygenSaturation, Unit::Percent)]));
        assert_eq!(p.steps.iter().map(|s| s.id.as_str()).collect::<Vec<_>>(), ["oxygen"]);
        assert!(said.len() == 1 && said[0].contains("'nose', 'breaths', 'pauses'"), "{said:?}");
        assert!(p.validate().is_ok() && p.pipeline.target.as_deref().is_some_and(|t| t.starts_with("oxygen.")));
        // a belt sees the breath as well
        let mut p = templates::load("night_oxygen").unwrap();
        let said = p.fit_to(&recording(&[("SpO2", SignalType::OxygenSaturation, Unit::Percent), ("Belt", SignalType::Respiration, Unit::Au)]));
        assert!(p.steps.len() == 4 && said == ["Channel 'Belt' takes the place of 'Nasal flow'."], "{said:?}");
    }

    #[test]
    fn two_muscles_take_two_places() {
        let mut p = templates::load("gait_emg").unwrap();
        p.fit_to(&recording(&[
            ("Acc", SignalType::Accelerometer, Unit::G),
            ("EMG 1", SignalType::Emg, Unit::Millivolt),
            ("EMG 2", SignalType::Emg, Unit::Millivolt),
        ]));
        let of = |id: &str| p.step(id).unwrap().params["other_channel"].as_str().unwrap().to_string();
        assert_eq!((of("calf"), of("shin")), ("EMG 1".into(), "EMG 2".into()));
        assert_eq!(p.step("walk").unwrap().params["event_label"].as_str(), Some(""));
    }

    #[test]
    fn marks_that_nobody_made_give_way_to_the_whole() {
        let mut p = templates::load("balance").unwrap();
        let steps = p.steps.len();
        let said = p.fit_to(&recording(&[("COPx", SignalType::Force, Unit::Centimetre), ("COPy", SignalType::Force, Unit::Centimetre)]));
        assert!(p.steps.len() == steps - 1 && said.len() == 1 && said[0].contains("'eyes open' and 'eyes closed'"), "{said:?}");
        assert!(p.validate().is_ok() && p.step(p.pipeline.target.as_deref().unwrap().split('.').next().unwrap()).is_some());
    }

    #[test]
    fn a_hypnogram_alone_has_no_spectrogram() {
        let mut p = templates::load("sleep_night").unwrap();
        let said = p.fit_to(&recording(&[("Hypnogram", SignalType::SleepStage, Unit::Au)]));
        assert_eq!(p.steps.iter().map(|s| s.id.as_str()).collect::<Vec<_>>(), ["night"]);
        assert!(said.len() == 1 && said[0].contains("'map', 'power'"), "{said:?}");
        let mut p = templates::load("sleep_night").unwrap();
        assert!(
            p.fit_to(&recording(&[("EEG Fpz-Cz", SignalType::Eeg, Unit::Microvolt), ("Hypnogram", SignalType::SleepStage, Unit::Au)])).is_empty()
                && p.steps.len() == 3
        );
    }

    #[test]
    fn sleep_spectra_follow_eeg_even_when_stage_codes_come_first() {
        let rec = recording(&[("Stages", SignalType::SleepStage, Unit::Au), ("Fpz-Cz", SignalType::Eeg, Unit::Microvolt)]);
        let mut p = templates::load("sleep_night").unwrap();
        p.fit_to(&rec);
        assert_eq!(crate::select_channel(&p, &rec, None).unwrap().name, "Fpz-Cz");
        assert_eq!(crate::select_channel(&p, &rec, Some("Stages")).unwrap().name, "Stages");
    }

    /// On the recordings they were made for nothing changes.
    #[test]
    fn templates_fit_their_own_recordings() {
        use fiduwave_biosignal::demo::{DemoOptions, KINDS, recording};
        for (kind, _, _) in KINDS {
            let rec = recording(kind, &DemoOptions::default()).unwrap();
            let mut p = templates::load(templates::for_kind(kind)).unwrap();
            let before = p.clone();
            let said = p.fit_to(&rec);
            assert!(said.is_empty() && p == before, "{kind}: {said:?}");
        }
    }
}
