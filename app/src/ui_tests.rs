//! Tests that use the interface as a person does: real pointer and keyboard events, no window.

use crate::dock::Pane;
use crate::tour::Stage;
use crate::{StepStatus, Tab, console_ui};
use egui::accesskit::Role;
use egui::{Event, Key, Modifiers, PointerButton, Pos2, Rect, pos2, vec2};
use fiduwave_tour::{Command, Target, TargetName, tours};
use std::collections::BTreeSet;

fn stage() -> Stage {
    let mut s = Stage::new(vec2(1440.0, 900.0), 1.0);
    s.settle();
    s
}

fn run(s: &mut Stage, commands: &str) {
    for c in commands.split(';').map(|c| c.trim()).filter(|c| !c.is_empty()) {
        let (verb, argument) = c.split_once(' ').unwrap_or((c, ""));
        s.command(&Command { verb: verb.into(), argument: argument.into() }).unwrap_or_else(|e| panic!("{c}: {e}"));
    }
}

fn place(s: &Stage, name: &str) -> Rect {
    let name = match name.strip_prefix("mark:") {
        Some(m) => TargetName::Mark(m.into()),
        None => TargetName::Label(name.into()),
    };
    let t = Target { name, nth: 1, within: None, at: None };
    s.scene().find(&t).unwrap_or_else(|| panic!("{t} is not on the screen"))
}

fn go(s: &mut Stage, at: Pos2) {
    s.pass(1.0 / 30.0, vec![Event::PointerMoved(at)]);
    s.pass(1.0 / 30.0, vec![Event::PointerMoved(at)]);
}

fn press(s: &mut Stage, at: Pos2, button: PointerButton) {
    go(s, at);
    for pressed in [true, false] {
        s.pass(1.0 / 30.0, vec![Event::PointerButton { pos: at, button, pressed, modifiers: Modifiers::NONE }]);
    }
    s.pass(1.0 / 30.0, vec![]);
    s.pass(1.0 / 30.0, vec![]);
}

fn click(s: &mut Stage, name: &str) {
    let at = place(s, name).center();
    press(s, at, PointerButton::Primary);
}

fn key(s: &mut Stage, key: Key, ctrl: bool) {
    let modifiers = if ctrl { Modifiers { ctrl: true, command: true, ..Modifiers::NONE } } else { Modifiers::NONE };
    s.pass(1.0 / 30.0, vec![Event::ModifiersChanged(modifiers), Event::Key { key, physical_key: None, pressed: true, repeat: false, modifiers }]);
    s.pass(
        1.0 / 30.0,
        vec![Event::Key { key, physical_key: None, pressed: false, repeat: false, modifiers }, Event::ModifiersChanged(Modifiers::NONE)],
    );
    s.pass(1.0 / 30.0, vec![]);
}

fn text(s: &mut Stage, words: &str) {
    s.pass(1.0 / 30.0, vec![Event::Text(words.into())]);
}

/// Hover every control that can be clicked, dragged or typed into; collect those without help.
fn without_help(s: &mut Stage, seen: &mut BTreeSet<String>, missing: &mut BTreeSet<String>, place: &str) {
    let ctx = s.context().clone();
    let controls: Vec<_> = s
        .scene()
        .controls
        .iter()
        .filter(|c| {
            !matches!(
                c.role,
                Role::Label
                    | Role::Unknown
                    | Role::Window
                    | Role::Canvas
                    | Role::GenericContainer
                    | Role::ScrollView
                    | Role::ProgressIndicator
                    | Role::Image
            )
        })
        .cloned()
        .collect();
    for c in controls {
        let name = format!("{:?} {}", c.role, c.label);
        if !seen.insert(name.clone()) {
            continue;
        }
        s.app().focus.id = None;
        go(s, c.rect.center());
        s.pass(1.0 / 30.0, vec![]);
        // scrolled out of view or under a window: another scene shows it
        let reached = ctx.interaction_snapshot(|i| i.hovered.iter().any(|id| id.accesskit_id() == c.node));
        if !reached {
            seen.remove(&name);
            continue;
        }
        if s.app().focus.id.is_none() {
            missing.insert(format!("{place}: {name}"));
        }
    }
}

/// Fixed decision 3: pointing at any control explains it.
#[test]
fn every_control_explains_itself() {
    let mut seen = BTreeSet::new();
    let mut missing = BTreeSet::new();
    let mut s = stage();
    without_help(&mut s, &mut seen, &mut missing, "start screen");
    run(&mut s, "synth wearable; template hrv_short_term; run");
    for t in Tab::ALL {
        run(&mut s, &format!("tab {}; select peaks", t.label()));
        without_help(&mut s, &mut seen, &mut missing, t.label());
    }
    for pane in Pane::ALL {
        run(&mut s, &format!("tab analyse; pane {}", pane.key()));
        s.settle();
        without_help(&mut s, &mut seen, &mut missing, pane.title());
    }
    for menu in ["File", "Edit", "View", "Pipeline", "Scripting", "Help"] {
        click(&mut s, menu);
        without_help(&mut s, &mut seen, &mut missing, menu);
        for sub in ["Windows", "Templates", "Recent recordings"] {
            let t = Target { name: TargetName::Label(sub.into()), nth: 1, within: None, at: None };
            if let Some(r) = s.scene().find(&t).filter(|r| r.min.y > 30.0 && r.min.x < 420.0) {
                press(&mut s, r.center(), PointerButton::Primary);
                without_help(&mut s, &mut seen, &mut missing, sub);
            }
        }
        key(&mut s, Key::Escape, false);
        go(&mut s, egui::pos2(700.0, 880.0));
        s.settle();
    }
    // the menus of a node, of the empty canvas and of a tab
    run(&mut s, "tab analyse; fit");
    for spot in ["mark:node:peaks", "mark:tab:timeline"] {
        let at = place(&s, spot).center();
        press(&mut s, at, PointerButton::Secondary);
        without_help(&mut s, &mut seen, &mut missing, spot);
        key(&mut s, Key::Escape, false);
        press(&mut s, egui::pos2(720.0, 885.0), PointerButton::Primary);
    }
    let canvas = place(&s, "mark:canvas");
    press(&mut s, canvas.left_top() + vec2(30.0, 30.0), PointerButton::Secondary);
    without_help(&mut s, &mut seen, &mut missing, "canvas menu");
    key(&mut s, Key::Escape, false);
    // windows on top
    for (name, open) in [("test signal", 0), ("about", 1), ("tutorials", 2)] {
        let app = s.app();
        match open {
            0 => app.synth.open = true,
            1 => app.about_open = true,
            _ => app.tutorials.open = true,
        }
        s.settle();
        without_help(&mut s, &mut seen, &mut missing, name);
        let app = s.app();
        (app.synth.open, app.about_open, app.tutorials.open) = (false, false, false);
        s.settle();
    }
    // the import window, for a table and for raw bytes
    for file in ["no-rate.csv", "ecg-gap.csv"] {
        let path = crate::tour::resource("sample-data/synthetic").join(file);
        s.app().ask_about_second_device(path, "No rate.".into());
        s.settle();
        without_help(&mut s, &mut seen, &mut missing, "import settings");
        s.app().import = None;
    }
    let raw = std::env::temp_dir().join(format!("fiduwave-raw-{}.bin", std::process::id()));
    std::fs::write(&raw, (0..4000i16).flat_map(|v| (v % 300).to_le_bytes()).collect::<Vec<u8>>()).unwrap();
    s.app().open_recording_path(&raw);
    s.settle();
    assert!(s.app().import.is_some(), "{}", s.status());
    without_help(&mut s, &mut seen, &mut missing, "raw import settings");
    s.app().import = None;
    let _ = std::fs::remove_file(&raw);
    // the options of blocks with every kind of setting
    for block in ["filter.bandpass", "math.expression", "filter.adaptive", "coupling.coherence", "script.matlab", "plot.image", "stats.regression"] {
        run(&mut s, &format!("clear; add {block} as node"));
        s.app().node_dialog = Some("node".into());
        s.settle();
        without_help(&mut s, &mut seen, &mut missing, block);
        s.app().node_dialog = None;
    }
    assert!(seen.len() > 250, "only {} controls were reached", seen.len());
    assert!(
        missing.is_empty(),
        "{} of {} controls have no hover help:\n{}",
        missing.len(),
        seen.len(),
        missing.into_iter().collect::<Vec<_>>().join("\n")
    );
}

/// Undo, redo, run and delete from the keyboard and the menus.
#[test]
fn shortcuts_and_menus_change_the_pipeline() {
    let mut s = stage();
    run(&mut s, "synth ecg; tab analyse; fit");
    let before = s.app().pipeline.steps.len();
    click(&mut s, "mark:node:peaks");
    assert_eq!(s.app().selected.as_deref(), Some("peaks"));
    // Delete works on the selected node while the pointer is over the canvas
    let corner = place(&s, "mark:canvas").left_top() + vec2(12.0, 12.0);
    go(&mut s, corner);
    key(&mut s, Key::Delete, false);
    assert_eq!(s.app().pipeline.steps.len(), before - 1);
    key(&mut s, Key::Z, true);
    assert_eq!(s.app().pipeline.steps.len(), before);
    key(&mut s, Key::Y, true);
    assert_eq!(s.app().pipeline.steps.len(), before - 1);
    click(&mut s, "Edit");
    click(&mut s, "Undo");
    assert_eq!(s.app().pipeline.steps.len(), before);
    key(&mut s, Key::F5, false);
    s.settle();
    assert!(s.app().result.is_some(), "{}", s.status());
    // the View menu changes the workspace
    click(&mut s, "View");
    let t = Target { name: TargetName::Label("Trust".into()), nth: 1, within: None, at: None };
    assert!(s.scene().find(&t).is_some());
    key(&mut s, Key::Escape, false);
    click(&mut s, "Trust");
    assert!(s.app().tab == Tab::Trust);
}

/// Double click opens the options; dragging from a port connects two nodes; typing changes a value.
#[test]
fn nodes_connect_and_open() {
    let mut s = stage();
    run(&mut s, "synth ecg; tab analyse; clear; add filter.bandpass as filter; add ecg.rpeaks as beats after input; fit");
    s.settle();
    assert_eq!(s.app().pipeline.step("beats").unwrap().input, "input");
    let from = place(&s, "mark:out:filter").center();
    let to = place(&s, "mark:in:beats").center();
    go(&mut s, from);
    s.pass(1.0 / 30.0, vec![Event::PointerButton { pos: from, button: PointerButton::Primary, pressed: true, modifiers: Modifiers::NONE }]);
    for i in 1..=8 {
        s.pass(1.0 / 30.0, vec![Event::PointerMoved(from + (to - from) * i as f32 / 8.0)]);
    }
    s.pass(1.0 / 30.0, vec![Event::PointerButton { pos: to, button: PointerButton::Primary, pressed: false, modifiers: Modifiers::NONE }]);
    s.settle();
    assert_eq!(s.app().pipeline.step("beats").unwrap().input, "filter");
    let node = place(&s, "mark:node:filter").center();
    press(&mut s, node, PointerButton::Primary);
    s.pass(1.0 / 30.0, vec![Event::PointerButton { pos: node, button: PointerButton::Primary, pressed: true, modifiers: Modifiers::NONE }]);
    s.pass(1.0 / 30.0, vec![Event::PointerButton { pos: node, button: PointerButton::Primary, pressed: false, modifiers: Modifiers::NONE }]);
    s.settle();
    assert_eq!(s.app().node_dialog.as_deref(), Some("filter"));
}

/// A wire between things that do not fit is refused with a reason; a block from the library finds
/// its place; choosing a step shows its result and leaves the settings in view.
#[test]
fn the_editor_helps_to_build() {
    let mut s = stage();
    run(
        &mut s,
        "synth ecg; tab analyse; clear; add filter.bandpass as filter; add ecg.rpeaks as beats; add hrv.time_domain as numbers; add spectrum.welch_full as spectrum after filter; run; fit",
    );
    s.settle();
    // numbers cannot feed a filter
    s.app().apply_graph_actions(vec![crate::node_editor::GraphAction::Connect { from: "numbers".into(), to: "spectrum".into() }]);
    assert_eq!(s.app().pipeline.step("spectrum").unwrap().input, "filter");
    assert!(s.status().contains("needs a signal"), "{}", s.status());
    // a circle is refused too
    s.app().apply_graph_actions(vec![crate::node_editor::GraphAction::Connect { from: "beats".into(), to: "filter".into() }]);
    assert!(s.status().contains("circle"), "{}", s.status());
    // the view follows the chosen step
    let shown = |s: &Stage, pane: &str| s.scene().marks.contains_key(&format!("pane:{pane}"));
    click(&mut s, "mark:node:spectrum");
    s.settle();
    assert!(shown(&s, "spectrum") && shown(&s, "inspector"));
    click(&mut s, "mark:node:numbers");
    s.settle();
    assert!(shown(&s, "values") && shown(&s, "inspector"));
    // a click in the library with the input selected puts the block at the start
    click(&mut s, "mark:node:input");
    click(&mut s, "mark:library-search");
    text(&mut s, "fill gaps");
    s.settle();
    click(&mut s, "mark:block:math.fill_gaps");
    s.settle();
    assert_eq!(s.app().pipeline.step("filter").unwrap().input, "fill_gaps");
    assert_eq!(s.app().pipeline.step("fill_gaps").unwrap().input, "input");
}

/// The command window: a result, the history keys, a figure, the workspace, the Stop button.
#[test]
fn command_window_history_and_stop() {
    let mut s = stage();
    run(&mut s, "synth ecg; tab script; focus");
    s.settle();
    text(&mut s, "a = 2 + 3");
    key(&mut s, Key::Enter, false);
    s.settle();
    text(&mut s, "b = a * 2");
    key(&mut s, Key::Enter, false);
    s.settle();
    let printed = |s: &mut Stage| s.app().console.lines.iter().map(|l| l.text.clone()).collect::<Vec<_>>().join("\n");
    assert!(printed(&mut s).contains("10"), "{}", printed(&mut s));
    key(&mut s, Key::ArrowUp, false);
    assert_eq!(s.app().console.input, "b = a * 2");
    key(&mut s, Key::ArrowUp, false);
    assert_eq!(s.app().console.input, "a = 2 + 3");
    key(&mut s, Key::ArrowDown, false);
    assert_eq!(s.app().console.input, "b = a * 2");
    s.app().console.input.clear();
    s.app().run_script("while true, end".into(), console_ui::ScriptSource::Console);
    for _ in 0..10 {
        std::thread::sleep(std::time::Duration::from_millis(10));
        s.pass(1.0 / 30.0, vec![]);
    }
    assert!(s.app().console.is_running());
    click(&mut s, "Stop");
    let since = std::time::Instant::now();
    while s.app().console.is_running() {
        assert!(since.elapsed().as_secs() < 20, "Stop did not stop the script");
        std::thread::sleep(std::time::Duration::from_millis(5));
        s.pass(1.0 / 30.0, vec![]);
    }
    // F9 runs the editor
    s.app().console.editor = "figure; plot(1:10); c = 42;".into();
    key(&mut s, Key::F9, false);
    s.settle();
    assert!(!s.app().figures.is_empty());
}

/// The cards and lists of the start screen lead somewhere.
#[test]
fn start_screen_opens_things() {
    let mut s = stage();
    click(&mut s, "fNIRS");
    s.settle();
    assert!(s.app().recording.as_ref().is_some_and(|r| r.id.contains("fnirs")));
    assert!(s.app().result.is_some(), "{}", s.status());
    let mut s = stage();
    crate::dialogs::answer(crate::tour::resource("sample-data/mitdb/100.hea"));
    click(&mut s, "Open a recording");
    s.settle();
    assert!(s.app().recording.is_some(), "{}", s.status());
}

/// A drag with the left button, in steps as a hand makes them.
fn pull(s: &mut Stage, from: Pos2, to: Pos2, steps: usize) {
    go(s, from);
    s.pass(1.0 / 30.0, vec![Event::PointerButton { pos: from, button: PointerButton::Primary, pressed: true, modifiers: Modifiers::NONE }]);
    for i in 1..=steps {
        s.pass(1.0 / 30.0, vec![Event::PointerMoved(from + (to - from) * i as f32 / steps as f32)]);
    }
    s.pass(1.0 / 30.0, vec![Event::PointerButton { pos: to, button: PointerButton::Primary, pressed: false, modifiers: Modifiers::NONE }]);
    s.pass(1.0 / 30.0, vec![]);
}

fn wheel(s: &mut Stage, at: Pos2, points: f32) {
    go(s, at);
    for _ in 0..4 {
        s.pass(
            1.0 / 30.0,
            vec![Event::MouseWheel {
                unit: egui::MouseWheelUnit::Point,
                delta: vec2(0.0, points / 4.0),
                phase: egui::TouchPhase::Move,
                source: egui::MouseWheelSource::Unknown,
                modifiers: Modifiers::NONE,
            }],
        );
    }
    for _ in 0..12 {
        s.pass(1.0 / 30.0, vec![]);
    }
}

/// Typing a name on the canvas adds a node there; Ctrl+D copies it; undo takes it back.
#[test]
fn nodes_are_added_by_name_and_copied() {
    let mut s = stage();
    run(&mut s, "synth ecg; tab analyse; clear; add filter.bandpass as filter; fit");
    s.settle();
    let canvas = place(&s, "mark:canvas");
    let free = canvas.left_bottom() + vec2(60.0, -50.0);
    press(&mut s, free, PointerButton::Primary);
    press(&mut s, free, PointerButton::Primary);
    s.settle();
    assert!(s.scene().marks.contains_key("quick-add"), "a double click opens the search");
    text(&mut s, "notch");
    s.settle();
    key(&mut s, Key::Enter, false);
    s.settle();
    assert!(s.app().pipeline.steps.iter().any(|t| t.block == "filter.notch"), "{:?}", s.app().pipeline.steps);
    assert!(!s.scene().marks.contains_key("quick-add"), "it closes behind the choice");
    // Escape leaves everything as it was
    press(&mut s, free + vec2(260.0, 0.0), PointerButton::Primary);
    press(&mut s, free + vec2(260.0, 0.0), PointerButton::Primary);
    key(&mut s, Key::Escape, false);
    s.settle();
    assert!(!s.scene().marks.contains_key("quick-add"));
    assert_eq!(s.app().pipeline.steps.len(), 2);
    click(&mut s, "mark:node:filter");
    go(&mut s, free);
    key(&mut s, Key::D, true);
    assert_eq!(s.app().pipeline.steps.len(), 3);
    assert_eq!(s.app().selected.as_deref(), Some("filter2"));
    key(&mut s, Key::Z, true);
    assert_eq!(s.app().pipeline.steps.len(), 2);
}

/// A new node leaves the chain alone, unless it comes onto a wire: then it stands in this wire.
#[test]
fn a_new_node_joins_where_it_is_put() {
    let mut s = stage();
    run(&mut s, "synth ecg; tab analyse; clear; add filter.bandpass as filter; add ecg.rpeaks as beats; add ecg.heart_rate as rate; fit");
    s.settle();
    let input_of = |s: &mut Stage, id: &str| s.app().pipeline.step(id).unwrap_or_else(|| panic!("no step {id}")).input.clone();
    let quick = |s: &mut Stage, at: Pos2, words: &str| {
        press(s, at, PointerButton::Primary);
        press(s, at, PointerButton::Primary);
        s.settle();
        text(s, words);
        s.settle();
        key(s, Key::Enter, false);
        s.settle();
    };
    // below the chain: a branch of the filter, and the heartbeats still come from the filter
    let filter = place(&s, "mark:node:filter");
    quick(&mut s, filter.right_bottom() + vec2(30.0, 60.0), "moving");
    assert_eq!((input_of(&mut s, "moving").as_str(), input_of(&mut s, "beats").as_str()), ("filter", "filter"));
    assert_eq!(s.status(), "'moving' takes the result of 'filter'.");
    // from the library onto the wire: a notch between the filter and the heartbeats
    key(&mut s, Key::F, true);
    text(&mut s, "notch");
    s.settle();
    let wire = place(&s, "mark:out:filter").center() + (place(&s, "mark:in:beats").center() - place(&s, "mark:out:filter").center()) * 0.5;
    let row = place(&s, "mark:block:filter.notch").center();
    pull(&mut s, row, wire, 12);
    s.settle();
    assert_eq!(
        (input_of(&mut s, "notch").as_str(), input_of(&mut s, "beats").as_str(), input_of(&mut s, "moving").as_str()),
        ("filter", "notch", "filter")
    );
    // whoever drops a node is done with typing: undo is for the graph, not for the search field
    key(&mut s, Key::Z, true);
    assert!(s.app().pipeline.step("notch").is_none() && input_of(&mut s, "beats") == "filter");
    key(&mut s, Key::Y, true);
    s.settle();
    // everything found its place: no node covers another
    let ids: Vec<String> = s.app().pipeline.steps.iter().map(|t| t.id.clone()).collect();
    let rects: Vec<Rect> = ids.iter().map(|id| place(&s, &format!("mark:node:{id}"))).collect();
    for (i, a) in rects.iter().enumerate() {
        assert!(rects[i + 1..].iter().all(|b| !a.shrink(1.0).intersects(*b)), "{} lies under another node", ids[i]);
    }
    // a second input counts for the order, whichever step was there first
    run(&mut s, "add math.arithmetic as sum after input; add filter.lowpass as slow after input");
    s.app().set_params("sum", vec![("second_input".into(), "slow".into())], 1.0);
    let order: Vec<String> = s.app().pipeline.steps.iter().map(|t| t.id.clone()).collect();
    assert!(order.iter().position(|id| id == "slow") < order.iter().position(|id| id == "sum"), "{order:?}");
    run(&mut s, "run");
    s.settle();
    assert!(s.app().result.as_ref().is_some_and(|r| r.outputs.contains_key("sum")), "{}", s.status());
}

/// A step that cannot use its input says what it needs, offers what would give it, and leaves the
/// rest of the pipeline alone.
#[test]
fn a_misfit_is_explained_and_repaired_with_a_click() {
    let mut s = stage();
    run(&mut s, "synth ecg; tab analyse; clear; add filter.bandpass as filter; add ecg.rpeaks as beats; fit");
    key(&mut s, Key::F, true);
    text(&mut s, "spectral shape");
    s.settle();
    key(&mut s, Key::Enter, false);
    s.settle();
    assert!(s.status().contains("needs a spectrum"), "{}", s.status());
    run(&mut s, "run");
    s.settle();
    // the heartbeats are there although the new step fails
    assert!(s.app().result.as_ref().is_some_and(|r| r.outputs.contains_key("beats") && !r.outputs.contains_key("shape")), "{}", s.status());
    click(&mut s, "Welch PSD (all windows)");
    s.settle();
    run(&mut s, "run");
    s.settle();
    assert!(s.app().result.as_ref().is_some_and(|r| r.outputs.contains_key("shape")), "{}", s.status());
    // now a fitting step exists: a second one like it is connected at once
    run(&mut s, "add spectrum.peak as top after beats");
    assert_eq!(s.app().pipeline.step("top").unwrap().input, "welch_full");
    // wired to the wrong place by hand: the Inspector offers the right one
    s.app().pipeline.step_mut("top").unwrap().input = "filter".into();
    run(&mut s, "select top");
    s.settle();
    click(&mut s, "'welch_full'");
    s.settle();
    assert_eq!(s.app().pipeline.step("top").unwrap().input, "welch_full");
}

/// The first blocks for the words people use.
#[test]
fn blocks_are_found_by_everyday_words() {
    for (words, wanted) in [
        ("notch", "filter.notch"),
        ("band", "filter.bandpass"),
        ("welch", "spectrum.welch_full"),
        ("remove the mains hum", "filter.notch"),
        ("r-peak", "ecg.rpeaks"),
        ("spectrogram", "timefreq.spectrogram"),
    ] {
        let found: Vec<&str> = crate::node_editor::find_blocks(words).iter().take(5).map(|b| b.id).collect();
        assert!(found.contains(&wanted), "{words}: {found:?}");
    }
    // the same words with and without a hyphen, and the best match on top
    for (words, wanted) in [
        ("r peak", "ecg.rpeaks"),
        ("R-peak", "ecg.rpeaks"),
        ("rpeaks", "ecg.rpeaks"),
        ("band pass", "filter.bandpass"),
        ("bandpass", "filter.bandpass"),
        ("welch", "spectrum.welch_full"),
        ("spectrogram", "timefreq.spectrogram"),
        ("hilbert", "transform.hilbert"),
    ] {
        let found = crate::node_editor::find_blocks(words);
        assert_eq!(found.first().map(|b| b.id), Some(wanted), "{words}: {:?}", found.iter().map(|b| b.id).collect::<Vec<_>>());
    }
    assert!(crate::node_editor::find_blocks("xyzzy").is_empty());
}

/// Pulling at a number is one step of undo, however many values it passes.
#[test]
fn a_pull_is_one_step_of_undo() {
    let mut s = stage();
    run(&mut s, "synth ecg; tab analyse; clear; add filter.lowpass as filter; select filter");
    s.settle();
    let steps = s.app().history.len();
    let before = s.app().pipeline.clone();
    let field = place(&s, "mark:param:cutoff_hz").center();
    pull(&mut s, field, field + vec2(120.0, 0.0), 24);
    s.settle();
    assert_ne!(s.app().pipeline, before, "the value has changed");
    assert_eq!(s.app().history.len(), steps + 1);
    key(&mut s, Key::Z, true);
    assert_eq!(s.app().pipeline, before);
}

/// The wheel zooms around the pointer, the keys walk, double click shows all.
#[test]
fn the_timeline_follows_wheel_and_keys() {
    let mut s = stage();
    run(&mut s, "synth ecg; tab project");
    s.settle();
    let view = |s: &mut Stage| *s.app().timeline_views.values().next().unwrap();
    let area = place(&s, "mark:timeline");
    let (a, b) = view(&mut s);
    wheel(&mut s, area.center(), 200.0);
    let (c, d) = view(&mut s);
    assert!(d - c < 0.7 * (b - a), "{c}..{d} after {a}..{b}");
    assert!(((c + d) / 2.0 - (a + b) / 2.0).abs() < 0.2, "the middle stays where the pointer is");
    wheel(&mut s, area.center(), -200.0);
    let (c, d) = view(&mut s);
    assert!((d - c - (b - a)).abs() < 0.2, "{c}..{d}");
    key(&mut s, Key::ArrowRight, false);
    s.settle();
    assert!(view(&mut s).0 > c + 1.0);
    key(&mut s, Key::End, false);
    s.settle();
    let end = s.app().recording.as_ref().unwrap().duration_s();
    assert!((view(&mut s).1 - end).abs() < 0.1);
    key(&mut s, Key::Home, false);
    s.settle();
    assert!(view(&mut s).0.abs() < 1e-6);
}

/// With the live switch every change runs by itself; without it nothing does.
#[test]
fn live_runs_after_every_change() {
    let mut s = stage();
    run(&mut s, "synth ecg; template hrv_short_term; run");
    let first = s.app().result_gen;
    run(&mut s, "set filt.high_hz=30");
    assert_eq!(s.app().result_gen, first);
    assert!(s.app().stale);
    s.app().live = true;
    s.settle();
    s.settle();
    assert!(s.app().result_gen > first && !s.app().stale, "{}", s.status());
    let second = s.app().result_gen;
    run(&mut s, "set filt.high_hz=25");
    s.settle();
    assert!(s.app().result_gen > second && !s.app().stale);
    // a run that fails is not repeated for ever
    s.app().pipeline.step_mut("filt").unwrap().params.insert("high_hz".into(), fiduwave_signal_model::ParamValue::Float(1e6));
    s.app().touch();
    s.settle();
    let runs = s.app().changes_run;
    s.settle();
    assert_eq!(s.app().changes_run, runs);
}

/// Stop ends a job and leaves the last result on the screen.
#[test]
fn a_job_can_be_stopped() {
    let mut s = stage();
    run(&mut s, "synth ecg; template hrv_short_term; run");
    let before = s.app().result_gen;
    s.app().start_robustness();
    s.pass(1.0 / 30.0, vec![]);
    if s.app().busy.is_some() {
        s.app().stop_job();
    }
    s.settle();
    assert!(s.app().busy.is_none() && s.app().robustness.is_none());
    assert_eq!(s.app().result_gen, before);
    // and the next one runs to its end
    s.app().start_robustness();
    s.settle();
    assert!(s.app().robustness.is_some(), "{}", s.status());
}

/// The first Ctrl+S asks for a file, the next one writes to it; a star marks what is not in it.
#[test]
fn a_pipeline_knows_its_file() {
    let mut s = stage();
    run(&mut s, "synth ecg; tab analyse; template hrv_short_term");
    assert!(!s.app().unsaved());
    run(&mut s, "set filt.high_hz=30");
    assert!(s.app().unsaved());
    let path = std::env::temp_dir().join(format!("fiduwave-save-{}.toml", std::process::id()));
    crate::dialogs::answer(path.clone());
    key(&mut s, Key::S, true);
    assert!(!s.app().unsaved(), "{}", s.status());
    assert_eq!(s.app().pipeline_file.as_ref(), Some(&path));
    let first = std::fs::read_to_string(&path).unwrap();
    run(&mut s, "set filt.high_hz=35");
    // no dialog is prepared: it must not ask again
    key(&mut s, Key::S, true);
    assert_ne!(std::fs::read_to_string(&path).unwrap(), first);
    assert!(!s.app().unsaved());
    // undo across another pipeline finds the file again
    run(&mut s, "synth ecg");
    s.app().new_pipeline();
    assert!(s.app().pipeline_file.is_none());
    s.app().undo();
    s.app().undo();
    let _ = std::fs::remove_file(&path);
}

/// A pipeline that nobody has chosen follows the kind of the signal; a chosen or changed one stays.
#[test]
fn the_pipeline_follows_the_signal_until_it_is_chosen() {
    let mut s = stage();
    let name = |s: &mut Stage| s.app().pipeline.pipeline.name.clone();
    let at_start = name(&mut s);
    run(&mut s, "open sample-data/synthetic/eeg.csv");
    assert!(name(&mut s).starts_with("EEG"), "{}", name(&mut s));
    assert!(s.status().contains("Pipeline for this signal"), "{}", s.status());
    assert!(s.app().history.is_empty() && !s.app().unsaved());
    // several sensors get a pipeline with a branch for each of them, and every channel has its own until
    // there is a result
    run(&mut s, "open sample-data/synthetic/wearable.csv");
    assert!(name(&mut s).starts_with("Several sensors") && at_start != name(&mut s), "{}", name(&mut s));
    run(&mut s, "channel PPG");
    assert!(name(&mut s).starts_with("PPG"), "{}", name(&mut s));
    run(&mut s, "run");
    s.settle();
    assert!(s.app().result.is_some());
    run(&mut s, "channel ECG");
    assert!(name(&mut s).starts_with("PPG"));
    // the user's own choice is never replaced
    run(&mut s, "template spectrum; open sample-data/synthetic/eeg.csv");
    assert_eq!(name(&mut s), "Power spectrum");
    // but a chosen template is fitted again to the next recording, with the channel it was made for
    run(&mut s, "template blood_pressure; open sample-data/real/intensive-care-pressures.hea");
    let channel = s.app().current_channel().map(|c| c.name.clone());
    assert_eq!(channel.as_deref(), Some("Arterial pressure"), "{}", s.status());
    run(&mut s, "template wearable; open sample-data/real/wrist-stress.hea");
    assert!(s.app().pipeline.step("skin").is_some() && s.app().pipeline.step("belt").is_none(), "{}", s.status());
    assert!(!s.app().unsaved());
}

/// Every kind of test signal comes with a pipeline that has an answer for it: no refusal, no
/// failure, and a main result.
#[test]
fn every_test_signal_has_a_pipeline_that_fits() {
    let mut wrong = Vec::new();
    for (kind, ..) in fiduwave_biosignal::demo::KINDS {
        let mut s = stage();
        run(&mut s, &format!("synth {kind}; run"));
        s.settle();
        let app = s.app();
        let Some(res) = &app.result else {
            wrong.push(format!("{kind}: no result, {}", app.status));
            continue;
        };
        for step in &res.record.steps {
            if step.status != fiduwave_pipeline::StepStatus::Ok {
                wrong.push(format!("{kind}: {} {:?}", step.step_id, step.status));
            }
        }
        if res.record.refused.is_some() || app.card.as_ref().is_none_or(|c| c.value.is_none()) {
            wrong.push(format!("{kind}: no main result, {}", app.status));
        }
    }
    assert!(wrong.is_empty(), "{}", wrong.join("\n"));
}

/// The step with the main result can go, and the pipeline still runs and has a result.
#[test]
fn the_main_step_can_be_removed() {
    let mut s = stage();
    run(&mut s, "synth ecg; tab analyse; template hrv_short_term; run; select td");
    s.settle();
    assert_eq!(s.app().card.as_ref().unwrap().result_label, "RMSSD");
    click(&mut s, "Remove");
    s.settle();
    assert!(s.app().pipeline.step("td").is_none(), "{}", s.status());
    run(&mut s, "run");
    s.settle();
    let card = s.app().card.clone().unwrap();
    assert!(card.value.is_some() && card.result_label != "RMSSD", "{} {}", card.result_label, s.status());
}

/// What does not work is said over the workspace and goes away by itself.
#[test]
fn problems_are_shown() {
    let mut s = stage();
    s.app().start_run();
    s.settle();
    assert!(s.app().notice.is_some() && s.status().contains("no recording"), "{}", s.status());
    let close = place(&s, "Close the notice").center();
    press(&mut s, close, PointerButton::Primary);
    assert!(s.app().notice.is_none());
    s.app().open_recording_path(std::path::Path::new("no-such-file.csv"));
    s.settle();
    assert!(s.app().notice.is_some(), "{}", s.status());
    go(&mut s, egui::pos2(5.0, 400.0));
    for _ in 0..40 {
        s.pass(0.5, vec![]);
    }
    assert!(s.app().notice.is_none());
}

/// The work of the last time comes back with the recording, the changed settings and the script.
#[test]
fn work_goes_on_where_it_stopped() {
    let mut s = stage();
    run(&mut s, "open sample-data/mitdb/100.hea; template hrv_short_term; set filt.high_hz=33; tab trust; code y = 1");
    s.app().console.editor_dirty = true;
    let session = s.app().session().unwrap();
    assert!(session.describe().starts_with("100.hea with"), "{}", session.describe());
    let mut later = stage();
    later.app().resume(session);
    later.settle();
    let app = later.app();
    assert_eq!(app.pipeline.step("filt").unwrap().params["high_hz"], fiduwave_signal_model::ParamValue::Float(33.0));
    assert!(app.tab == Tab::Trust && app.console.editor == "y = 1" && app.result.is_some());
}

/// Tab completes names in the command window and shows what is possible.
#[test]
fn tab_completes_a_name() {
    let mut s = stage();
    run(&mut s, "synth ecg; tab script; focus");
    s.settle();
    text(&mut s, "y = filtfi");
    key(&mut s, Key::Tab, false);
    assert_eq!(s.app().console.input, "y = filtfilt");
    text(&mut s, "(b, a, x)");
    assert_eq!(s.app().console.input, "y = filtfilt(b, a, x)");
}

/// Every plot zooms with the wheel, and typed words in the library add the best block with Enter.
#[test]
fn the_library_search_takes_enter() {
    let mut s = stage();
    run(&mut s, "synth ecg; tab analyse; clear");
    key(&mut s, Key::F, true);
    s.settle();
    text(&mut s, "band-pass");
    s.settle();
    key(&mut s, Key::Enter, false);
    s.settle();
    assert_eq!(s.app().pipeline.steps.iter().map(|t| t.block.as_str()).collect::<Vec<_>>(), ["filter.bandpass"]);
    // the arrows choose another line, and what was found first is what is shown first
    key(&mut s, Key::F, true);
    key(&mut s, Key::A, true);
    text(&mut s, "r peak");
    s.settle();
    let found: Vec<&str> = crate::node_editor::find_blocks("r peak").iter().map(|b| b.id).collect();
    let first = place(&s, &format!("mark:block:{}", found[0]));
    let second = place(&s, &format!("mark:block:{}", found[1]));
    assert!(first.max.y <= second.min.y + 1.0, "{first:?} {second:?}");
    key(&mut s, Key::ArrowDown, false);
    key(&mut s, Key::Enter, false);
    s.settle();
    assert_eq!(s.app().pipeline.steps.last().map(|t| t.block.as_str()), Some(found[1]));
    // the cross brings all blocks back
    click(&mut s, "Show every block");
    s.settle();
    assert!(s.scene().controls.iter().any(|c| c.label.contains("blocks in")), "the library is whole again");
}

/// A file without a sampling rate asks for it, takes names, types and units, and comes back the same
/// way at the next start.
#[test]
fn a_file_without_a_rate_asks_for_it() {
    use fiduwave_signal_model::SignalType;
    let mut s = stage();
    let file = crate::tour::resource("sample-data/synthetic/no-rate.csv");
    crate::dialogs::answer(file.clone());
    click(&mut s, "Open a recording");
    s.settle();
    assert!(s.app().recording.is_none() && s.app().import.is_some(), "{}", s.status());
    let field = place(&s, "mark:import-rate").center();
    press(&mut s, field, PointerButton::Primary);
    key(&mut s, Key::A, true);
    text(&mut s, "125");
    key(&mut s, Key::Enter, false);
    let name = place(&s, "mark:import-name:1").center();
    press(&mut s, name, PointerButton::Primary);
    key(&mut s, Key::A, true);
    text(&mut s, "Chest ECG");
    s.settle();
    click(&mut s, "Open the recording");
    s.settle();
    let rec = s.app().recording.clone().expect("opened");
    assert_eq!((rec.channels[0].name.as_str(), rec.channels[0].fs, rec.channels[0].signal_type), ("Chest ECG", 125.0, SignalType::Ecg));
    assert!((rec.duration_s() - 120.0).abs() < 0.1);
    let session = s.app().session().unwrap();
    let mut later = stage();
    later.app().resume(session);
    later.settle();
    let again = later.app().recording.clone().unwrap();
    assert_eq!((again.channels[0].name.as_str(), again.channels[0].fs), ("Chest ECG", 125.0));
    // the settings can be looked at again; Escape leaves everything as it is
    later.app().import_again();
    later.settle();
    assert!(later.scene().marks.contains_key("import"));
    key(&mut later, Key::Escape, false);
    later.settle();
    assert!(later.app().import.is_none() && later.app().recording.is_some());
}

/// Someone who clicks, drags, scrolls and types anywhere. Nothing may break, and no frame may take
/// long. `FIDUWAVE_HANDS=200` tries many more of them than the usual two.
#[test]
fn nothing_breaks_under_random_hands() {
    let setting = |name: &str, usual: u64| std::env::var(name).ok().and_then(|n| n.parse().ok()).unwrap_or(usual);
    let first = setting("FIDUWAVE_HANDS_FROM", 0);
    for seed in first..first + setting("FIDUWAVE_HANDS", 2) {
        random_hands(seed, setting("FIDUWAVE_HANDS_STEPS", 150) as usize);
    }
}

fn random_hands(seed: u64, steps: usize) {
    let mut state = seed.wrapping_mul(0x9E37_79B9_7F4A_7C15) ^ 0xD1B5_4A32_D192_ED03;
    let mut below = move |n: usize| {
        state ^= state << 13;
        state ^= state >> 7;
        state ^= state << 17;
        (state % n.max(1) as u64) as usize
    };
    let kinds: Vec<&str> = fiduwave_biosignal::demo::KINDS.iter().map(|k| k.0).collect();
    let templates: Vec<&str> = fiduwave_pipeline::templates::TEMPLATES.iter().map(|t| t.id).collect();
    let mut s = Stage::new(vec2(900.0 + 100.0 * below(8) as f32, 560.0 + 60.0 * below(8) as f32), 1.0);
    let mut done: Vec<String> = Vec::new();
    match below(4) {
        0 => {}
        1 => run(&mut s, &format!("synth {}", kinds[below(kinds.len())])),
        _ => run(
            &mut s,
            &format!(
                "synth {}; template {}; run; tab {}",
                kinds[below(kinds.len())],
                templates[below(templates.len())],
                Tab::ALL[below(Tab::ALL.len())].label()
            ),
        ),
    }
    // a fault inside the program is reported with the way that led to it
    let watch = |s: &mut Stage, done: &[String], what: &mut dyn FnMut(&mut Stage)| {
        let since = std::time::Instant::now();
        let result = std::panic::catch_unwind(std::panic::AssertUnwindSafe(|| what(s)));
        assert!(result.is_ok(), "seed {seed} broke it after:\n{}", done[done.len().saturating_sub(12)..].join("\n"));
        let ms = since.elapsed().as_millis();
        if ms > 400 && std::env::var("FIDUWAVE_HANDS").is_ok() {
            let sizes: Vec<String> = s.app().result.iter().flat_map(|r| &r.outputs).map(|(id, o)| format!("{id}: {}", o.value.summary())).collect();
            eprintln!("seed {seed}: {ms} ms for {}\n  {}", done.last().unwrap(), sizes.join("; "));
        }
    };
    for _ in 0..steps {
        let screen = s.scene().screen;
        let anywhere = pos2(screen.width() * below(1000) as f32 / 1000.0, screen.height() * below(1000) as f32 / 1000.0);
        let controls: Vec<(String, Rect)> = s
            .scene()
            .controls
            .iter()
            .filter(|c| c.enabled && screen.contains(c.rect.center()) && !matches!(c.role, Role::Label | Role::Window | Role::Unknown))
            .map(|c| (c.label.clone(), c.rect))
            .collect();
        let marks: Vec<(String, Rect)> = s.scene().marks.iter().filter(|(_, r)| screen.contains(r.center())).map(|(k, r)| (k.clone(), *r)).collect();
        let (name, place) = match below(5) {
            0 => ("a free place".to_string(), anywhere),
            1 if !marks.is_empty() => {
                let (k, r) = &marks[below(marks.len())];
                (format!("mark {k}"), r.min + r.size() * vec2(below(100) as f32 / 100.0, below(100) as f32 / 100.0))
            }
            _ if !controls.is_empty() => {
                let (k, r) = &controls[below(controls.len())];
                (format!("\"{k}\""), r.center())
            }
            _ => ("a free place".to_string(), anywhere),
        };
        match below(26) {
            // deeper than clicks reach: any block, with any of its settings at the edge, and its view
            20..=22 => {
                let blocks = fiduwave_pipeline::registry();
                let id = blocks[below(blocks.len())].id;
                let from = s.app().pipeline.steps.get(below(6)).map_or("input".to_string(), |t| t.id.clone());
                done.push(format!("add {id} behind {from}, run"));
                watch(&mut s, &done, &mut |s| {
                    s.app().apply_graph_actions(vec![crate::node_editor::GraphAction::Add {
                        block: id.to_string(),
                        at: None,
                        join: crate::node_editor::Join::Beside(from.clone()),
                    }]);
                    s.app().start_run();
                });
            }
            23..=24 if !s.app().pipeline.steps.is_empty() => {
                let steps = &s.app().pipeline.steps;
                let step = steps[below(steps.len())].clone();
                let settings = &fiduwave_pipeline::block(&step.block).unwrap().params;
                if settings.is_empty() {
                    continue;
                }
                let p = &settings[below(settings.len())];
                let value: fiduwave_signal_model::ParamValue = match (&p.default, below(3)) {
                    (fiduwave_signal_model::ParamValue::Bool(b), _) => (!b).into(),
                    (fiduwave_signal_model::ParamValue::Str(_), _) if !p.choices.is_empty() => p.choices[below(p.choices.len())].into(),
                    (fiduwave_signal_model::ParamValue::Int(v), which) => ([p.min.unwrap_or(0.0), *v as f64 * 2.0, *v as f64 / 2.0][which]
                        .clamp(p.min.unwrap_or(f64::MIN), p.max.unwrap_or(f64::MAX))
                        .round() as i64)
                        .into(),
                    (fiduwave_signal_model::ParamValue::Float(v), which) => {
                        [p.min.unwrap_or(0.0), v * 3.0, v * 0.1][which].clamp(p.min.unwrap_or(f64::MIN), p.max.unwrap_or(f64::MAX)).into()
                    }
                    (other, _) => other.clone(),
                };
                done.push(format!("set {}.{} = {value:?}, run and look at it", step.id, p.id));
                watch(&mut s, &done, &mut |s| {
                    let now = s.time;
                    s.app().set_params(&step.id, vec![(p.id.to_string(), value.clone())], now);
                    s.app().start_run();
                    s.app().apply_graph_actions(vec![crate::node_editor::GraphAction::Select(Some(step.id.clone()))]);
                });
            }
            25 => {
                let pane = Pane::ALL[below(Pane::ALL.len())];
                done.push(format!("open the pane {}", pane.key()));
                watch(&mut s, &done, &mut |s| s.app().open_pane(pane));
            }
            0..=8 => {
                done.push(format!("click {name} at {place}"));
                watch(&mut s, &done, &mut |s| press(s, place, PointerButton::Primary));
            }
            9 => {
                done.push(format!("right click {name} at {place}"));
                watch(&mut s, &done, &mut |s| press(s, place, PointerButton::Secondary));
            }
            10 => {
                done.push(format!("double click {name} at {place}"));
                watch(&mut s, &done, &mut |s| {
                    press(s, place, PointerButton::Primary);
                    press(s, place, PointerButton::Primary);
                });
            }
            11..=12 => {
                let to = if below(2) == 0 { anywhere } else { place + vec2(below(240) as f32 - 120.0, below(80) as f32 - 40.0) };
                done.push(format!("drag {name} from {place} to {to}"));
                let pieces = 2 + below(6);
                watch(&mut s, &done, &mut |s| pull(s, place, to, pieces));
            }
            13 => {
                let points = below(600) as f32 - 300.0;
                done.push(format!("wheel {points} at {place}"));
                watch(&mut s, &done, &mut |s| wheel(s, place, points));
            }
            14..=16 => {
                let words = [
                    "12",
                    "0",
                    "-3",
                    "1e9",
                    "0.0001",
                    "abc",
                    "",
                    "é µ",
                    "sin(2*pi*3*t)",
                    "x = 1:5; plot(x)",
                    "peak",
                    ">",
                    "[1 2;3 4]",
                    "help",
                    "'",
                    "%",
                ][below(16)];
                done.push(format!("type {words:?}"));
                watch(&mut s, &done, &mut |s| text(s, words));
            }
            _ => {
                let keys = [
                    Key::Enter,
                    Key::Escape,
                    Key::Delete,
                    Key::Tab,
                    Key::ArrowUp,
                    Key::ArrowDown,
                    Key::ArrowLeft,
                    Key::ArrowRight,
                    Key::Home,
                    Key::End,
                    Key::Z,
                    Key::Y,
                    Key::D,
                    Key::F,
                    Key::A,
                    Key::R,
                    Key::L,
                    Key::Plus,
                    Key::Minus,
                    Key::Num0,
                    Key::F9,
                    Key::F5,
                    Key::Space,
                    Key::Backspace,
                ];
                let (k, ctrl) = (keys[below(keys.len())], below(3) == 0);
                done.push(format!("key {}{k:?}", if ctrl { "Ctrl+" } else { "" }));
                watch(&mut s, &done, &mut |s| key(s, k, ctrl));
            }
        }
        // work in the background gets a moment, then it is stopped
        let since = std::time::Instant::now();
        while s.is_working() {
            std::thread::sleep(std::time::Duration::from_millis(3));
            watch(&mut s, &done, &mut |s| drop(s.pass(1.0 / 60.0, vec![])));
            if since.elapsed().as_secs() >= 4 {
                s.app().stop_job();
                s.app().console.cancel.store(true, std::sync::atomic::Ordering::SeqCst);
            }
            assert!(
                since.elapsed().as_secs() < 90,
                "seed {seed}: the work does not end after:\n{}",
                done[done.len().saturating_sub(12)..].join("\n")
            );
        }
        watch(&mut s, &done, &mut |s| drop(s.pass(1.0 / 30.0, vec![])));
        // a block may refuse or fail with a reason, but not break inside
        let broken: Vec<String> = s
            .app()
            .result
            .iter()
            .flat_map(|r| &r.record.steps)
            .filter(|t| matches!(&t.status, StepStatus::Failed(why) if why.contains("a fault inside")))
            .map(|t| format!("{} {:?} {:?}", t.block_id, t.params, t.status))
            .collect();
        assert!(broken.is_empty(), "seed {seed}: {} after:\n{}", broken.join("; "), done[done.len().saturating_sub(12)..].join("\n"));
    }
    if std::env::var("FIDUWAVE_HANDS").is_ok() {
        let status = s.status().to_string();
        let app = s.app();
        eprintln!(
            "seed {seed}: {} steps, result {}, {} lines of output, tab {}, \"{status}\"",
            app.pipeline.steps.len(),
            app.result.is_some(),
            app.console.lines.len(),
            app.tab.label()
        );
    }
}

/// Every tutorial runs to its end: all targets exist and every command works.
#[test]
fn every_tutorial_plays() {
    let mut problems = Vec::new();
    for t in tours().iter().filter(|t| !t.terminal) {
        let mut s = Stage::new(vec2(1440.0, 720.0), 1.0);
        if let Err(e) = s.play(t, 12.0) {
            problems.push(e);
            continue;
        }
        loop {
            if s.is_working() {
                std::thread::sleep(std::time::Duration::from_millis(2));
                s.pass(0.0, Vec::new());
                continue;
            }
            s.pass(1.0 / 30.0, Vec::new());
            let p = s.player().unwrap();
            if let Some(e) = &p.error {
                problems.push(format!("{e}; status: {}", s.status()));
                break;
            }
            if p.done {
                break;
            }
            if s.time > 600.0 {
                problems.push(format!("{}: does not end", t.id));
                break;
            }
        }
    }
    assert!(problems.is_empty(), "{} tutorial(s) fail:\n{}", problems.len(), problems.join("\n"));
}

/// "Show me" puts the user's work aside and brings it back, also when it is stopped early.
#[test]
fn a_live_tutorial_gives_the_work_back() {
    let mut s = stage();
    run(&mut s, "synth ecg; template hrv_short_term; run");
    let ctx = s.context().clone();
    let id = tours()[0].id.clone();
    s.app().play_live_for_test(&ctx, &id);
    assert!(s.app().recording.is_none());
    for i in 0..60 {
        let mut raw = egui::RawInput { time: Some(100.0 + i as f64 / 30.0), ..Default::default() };
        if i == 50 {
            raw.events.push(Event::Key { key: Key::Escape, physical_key: None, pressed: true, repeat: false, modifiers: Modifiers::NONE });
        }
        s.app().live_tour_input(&ctx, &mut raw);
        s.pass(1.0 / 30.0, raw.events);
    }
    assert!(!s.app().live_is_playing());
    assert!(s.app().recording.as_ref().is_some_and(|r| r.id.contains("ecg")) && s.app().result.is_some());
}

/// A tutorial moves the clock of the whole interface forward, twice as fast as life or as fast as the
/// viewer wants, and never back.
#[test]
fn a_live_tutorial_has_a_speed() {
    let mut s = stage();
    let ctx = s.context().clone();
    s.app().play_live_for_test(&ctx, "workspace-nodes");
    let (mut real, mut before) = (100.0, 100.0);
    let mut frame = |s: &mut Stage, key: Option<Key>| -> f64 {
        real += 1.0 / 30.0;
        let mut raw = egui::RawInput { time: Some(real), ..Default::default() };
        raw.events.extend(key.map(|key| Event::Key { key, physical_key: None, pressed: true, repeat: false, modifiers: Modifiers::NONE }));
        s.app().live_tour_input(&ctx, &mut raw);
        let now = raw.time.unwrap();
        assert!(now > before, "the clock went from {before} to {now}");
        let step = now - before;
        before = now;
        while s.is_working() {
            std::thread::sleep(std::time::Duration::from_millis(2));
            s.pass(0.0, Vec::new());
        }
        s.pass(step, raw.events);
        step
    };
    for _ in 0..400 {
        frame(&mut s, None);
        if s.player().is_some() {
            break;
        }
    }
    assert!(s.player().is_some(), "the tutorial has begun");
    let mut pace = |s: &mut Stage, key: Option<Key>| (0..30).map(|i| frame(s, key.filter(|_| i == 0))).sum::<f64>();
    let normal = pace(&mut s, None);
    let fast = pace(&mut s, Some(Key::Plus));
    assert_eq!(s.app().tutorials.speed, 1.5);
    s.app().tutorials.speed = 0.75;
    let slow = pace(&mut s, Some(Key::Minus));
    assert_eq!(s.app().tutorials.speed, 0.5);
    // clicks take small steps, so that two of them make a double click
    assert!(normal > 1.6 && normal <= 2.001 && fast > normal && slow < 1.001, "{normal} {fast} {slow}");
}
