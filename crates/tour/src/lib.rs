//! Tutorials as plain text.
//!
//! One `.tour` file is one tutorial. The head holds `key: value` lines, then a line with `---`,
//! then one step per line:
//!
//! ```text
//! title: Your first result
//! group: Start here
//! order: 10
//! level: Beginner
//! summary: Open a real ECG, run a pipeline and read the trust card.
//! learn: open a recording | run a template | read the trust card
//! blocks: ecg.rpeaks, hrv.time_domain
//! setup: open sample-data/mitdb/100.hea
//! ---
//! ## Open a recording
//! say Click Open and choose a file.
//! note Written detail for the website; it is not shown in the video.
//! click "Open"
//! wait run
//! zoom pane:trust
//! ```
//!
//! The same file is played live inside the app, recorded as a video and printed as written steps.
//! A target is the visible name of a control in quotes, or a mark such as `node:qrs`, `out:qrs`,
//! `in:qrs`, `pane:trust` or `param:cutoff_hz`. `#2` takes the second match, `in pane:nodes`
//! restricts the search and `@0.5,0.2` aims at a place inside the target.

use std::sync::OnceLock;

/// Tutorials are written at an easy pace and shown so many times faster: this is their normal speed,
/// live in the program as well as on film.
pub const TEMPO: f64 = 2.0;

/// The speeds a viewer can choose; 1 is the normal one.
pub const SPEEDS: [f64; 5] = [0.5, 0.75, 1.0, 1.5, 2.0];

include!(concat!(env!("OUT_DIR"), "/sources.rs"));

/// What a step points at.
#[derive(Debug, Clone, PartialEq)]
pub struct Target {
    pub name: TargetName,
    /// 1-based position among equal matches.
    pub nth: usize,
    /// Only matches inside this mark count.
    pub within: Option<String>,
    /// Relative position inside the target (0 to 1), centre by default.
    pub at: Option<(f32, f32)>,
}

#[derive(Debug, Clone, PartialEq)]
pub enum TargetName {
    /// The visible (accessible) name of a control.
    Label(String),
    /// A place the program marks, such as `node:qrs`.
    Mark(String),
}

impl std::fmt::Display for Target {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        match &self.name {
            TargetName::Label(l) => write!(f, "\"{l}\"")?,
            TargetName::Mark(m) => write!(f, "{m}")?,
        }
        if self.nth > 1 {
            write!(f, "#{}", self.nth)?;
        }
        if let Some(w) = &self.within {
            write!(f, " in {w}")?;
        }
        Ok(())
    }
}

/// An action behind the scenes: `open FILE`, `template ID`, `pane KEY`, ...
#[derive(Debug, Clone, PartialEq)]
pub struct Command {
    pub verb: String,
    pub argument: String,
}

#[derive(Debug, Clone, PartialEq)]
pub enum Action {
    Chapter(String),
    Say(String),
    Note(String),
    Click(Target),
    DoubleClick(Target),
    RightClick(Target),
    Hover(Target, f32),
    Drag(Target, Target),
    Scroll(Target, f32),
    Type(String),
    Key(String),
    Wait(f32),
    WaitIdle,
    Zoom(Option<Target>, f32),
    Mark(Option<Target>),
    Answer(String),
    Do(Command),
    /// A command line, in tutorials of the kind `terminal`.
    Run(String),
}

#[derive(Debug, Clone, PartialEq)]
pub struct Step {
    pub line: usize,
    pub action: Action,
}

#[derive(Debug, Clone, PartialEq, Default)]
pub struct Tour {
    pub id: String,
    /// Shown in a terminal window instead of the program (`kind: terminal`).
    pub terminal: bool,
    pub title: String,
    pub group: String,
    pub order: u32,
    pub level: String,
    pub summary: String,
    pub learn: Vec<String>,
    pub blocks: Vec<String>,
    pub setup: Vec<Command>,
    /// The tutorial shows on purpose how a step refuses or a script fails (`expect: trouble`).
    pub expects_trouble: bool,
    /// The view jumps to its next place instead of moving there (`camera: cut`), for short clips.
    pub cuts: bool,
    pub steps: Vec<Step>,
}

impl Tour {
    /// Chapters with their captions and notes, for lists and written steps.
    pub fn chapters(&self) -> Vec<(String, Vec<(String, Vec<String>)>)> {
        let mut out: Vec<(String, Vec<(String, Vec<String>)>)> = Vec::new();
        for step in &self.steps {
            match &step.action {
                Action::Chapter(c) => out.push((c.clone(), Vec::new())),
                Action::Say(s) => {
                    if out.is_empty() {
                        out.push((self.title.clone(), Vec::new()));
                    }
                    out.last_mut().unwrap().1.push((s.clone(), Vec::new()));
                }
                Action::Note(n) => {
                    if let Some(last) = out.last_mut().and_then(|c| c.1.last_mut()) {
                        last.1.push(n.clone());
                    }
                }
                _ => {}
            }
        }
        out
    }
}

/// Every shipped tutorial, sorted by group order and title. Panics on a broken file (the tests catch it).
pub fn tours() -> &'static [Tour] {
    static TOURS: OnceLock<Vec<Tour>> = OnceLock::new();
    TOURS.get_or_init(|| {
        let mut all: Vec<Tour> = SOURCES.iter().map(|(id, text)| parse(id, text).unwrap_or_else(|e| panic!("{e}"))).collect();
        all.sort_by(|a, b| a.order.cmp(&b.order).then_with(|| a.title.cmp(&b.title)));
        all
    })
}

pub fn tour(id: &str) -> Option<&'static Tour> {
    tours().iter().find(|t| t.id == id)
}

fn split_list(value: &str, separator: char) -> Vec<String> {
    value.split(separator).map(|s| s.trim().to_string()).filter(|s| !s.is_empty()).collect()
}

fn command(text: &str) -> Command {
    let (verb, argument) = text.trim().split_once(char::is_whitespace).unwrap_or((text.trim(), ""));
    Command { verb: verb.to_string(), argument: argument.trim().to_string() }
}

/// Reads a quoted string with the escapes `\n`, `\t`, `\"` and `\\`; returns the rest of the line.
fn quoted(text: &str) -> Result<(String, &str), String> {
    let mut out = String::new();
    let mut chars = text.char_indices();
    match chars.next() {
        Some((_, '"')) => {}
        _ => return Err(format!("expected a text in quotes, found: {text}")),
    }
    let mut escaped = false;
    for (i, c) in chars {
        if escaped {
            out.push(match c {
                'n' => '\n',
                't' => '\t',
                other => other,
            });
            escaped = false;
        } else if c == '\\' {
            escaped = true;
        } else if c == '"' {
            return Ok((out, &text[i + 1..]));
        } else {
            out.push(c);
        }
    }
    Err(format!("missing closing quote: {text}"))
}

fn target(text: &str) -> Result<(Target, &str), String> {
    let text = text.trim_start();
    let (name, mut rest) = if text.starts_with('"') {
        let (label, rest) = quoted(text)?;
        (TargetName::Label(label), rest)
    } else {
        let end = text.find(|c: char| c.is_whitespace() || c == '#' || c == '@').unwrap_or(text.len());
        if end == 0 {
            return Err("missing target".into());
        }
        (TargetName::Mark(text[..end].to_string()), &text[end..])
    };
    let mut t = Target { name, nth: 1, within: None, at: None };
    loop {
        let after = rest.trim_start();
        if let Some(r) = after.strip_prefix('#') {
            let end = r.find(|c: char| !c.is_ascii_digit()).unwrap_or(r.len());
            t.nth = r[..end].parse().map_err(|_| format!("bad number after #: {after}"))?;
            rest = &r[end..];
        } else if let Some(r) = after.strip_prefix('@') {
            let end = r.find(char::is_whitespace).unwrap_or(r.len());
            let (x, y) = r[..end].split_once(',').ok_or_else(|| format!("expected @x,y: {after}"))?;
            t.at = Some((x.parse().map_err(|_| format!("bad x in {after}"))?, y.parse().map_err(|_| format!("bad y in {after}"))?));
            rest = &r[end..];
        } else if let Some(r) = after.strip_prefix("in ") {
            let r = r.trim_start();
            let end = r.find(char::is_whitespace).unwrap_or(r.len());
            t.within = Some(r[..end].to_string());
            rest = &r[end..];
        } else {
            return Ok((t, after));
        }
    }
}

fn number(text: &str, default: f32) -> Result<f32, String> {
    if text.trim().is_empty() { Ok(default) } else { text.trim().parse().map_err(|_| format!("expected a number, found: {text}")) }
}

fn only_target(text: &str) -> Result<Target, String> {
    let (t, rest) = target(text)?;
    if rest.is_empty() { Ok(t) } else { Err(format!("unexpected text after the target: {rest}")) }
}

fn action(line: &str) -> Result<Action, String> {
    if let Some(title) = line.strip_prefix("## ") {
        return Ok(Action::Chapter(title.trim().to_string()));
    }
    let (verb, rest) = line.split_once(char::is_whitespace).unwrap_or((line, ""));
    let rest = rest.trim();
    Ok(match verb {
        "say" => Action::Say(rest.to_string()),
        "note" => Action::Note(rest.to_string()),
        "click" => Action::Click(only_target(rest)?),
        "double" => Action::DoubleClick(only_target(rest)?),
        "right" => Action::RightClick(only_target(rest)?),
        "hover" => {
            let (t, r) = target(rest)?;
            Action::Hover(t, number(r, 1.4)?)
        }
        "drag" => {
            let (from, r) = target(rest)?;
            let r = r.strip_prefix("->").ok_or("drag needs: FROM -> TO")?;
            Action::Drag(from, only_target(r)?)
        }
        "scroll" => {
            let (t, r) = target(rest)?;
            Action::Scroll(t, number(r, -200.0)?)
        }
        "type" => {
            let (t, r) = quoted(rest)?;
            if !r.trim().is_empty() {
                return Err(format!("unexpected text after the quote: {r}"));
            }
            Action::Type(t)
        }
        "key" => Action::Key(rest.to_string()),
        "wait" if rest == "run" || rest == "idle" => Action::WaitIdle,
        "wait" => Action::Wait(number(rest, 0.5)?),
        "zoom" if rest == "out" => Action::Zoom(None, 1.0),
        "zoom" => {
            let (t, r) = target(rest)?;
            Action::Zoom(Some(t), number(r, 2.2)?)
        }
        "mark" if rest == "off" => Action::Mark(None),
        "mark" => Action::Mark(Some(only_target(rest)?)),
        "answer" => Action::Answer(rest.to_string()),
        "run" => Action::Run(rest.to_string()),
        "do" => Action::Do(command(rest)),
        other => return Err(format!("unknown step '{other}'")),
    })
}

pub fn parse(id: &str, text: &str) -> Result<Tour, String> {
    let mut tour = Tour { id: id.to_string(), order: 1000, level: "Beginner".into(), ..Default::default() };
    let mut in_head = true;
    for (i, raw) in text.lines().enumerate() {
        let line = raw.trim();
        let at = |e: String| format!("{id}.tour line {}: {e}", i + 1);
        if line.is_empty() || (line.starts_with('#') && !line.starts_with("## ")) {
            continue;
        }
        if in_head {
            if line == "---" {
                in_head = false;
                continue;
            }
            let (key, value) = line.split_once(':').ok_or_else(|| at("expected 'key: value'".into()))?;
            let value = value.trim();
            match key.trim() {
                "title" => tour.title = value.to_string(),
                "kind" => tour.terminal = value == "terminal",
                "group" => tour.group = value.to_string(),
                "order" => tour.order = value.parse().map_err(|_| at("order must be a number".into()))?,
                "level" => tour.level = value.to_string(),
                "summary" => tour.summary = value.to_string(),
                "learn" => tour.learn = split_list(value, '|'),
                "blocks" => tour.blocks = split_list(value, ','),
                "setup" => tour.setup.push(command(value)),
                "expect" if value == "trouble" => tour.expects_trouble = true,
                "camera" if value == "cut" => tour.cuts = true,
                other => return Err(at(format!("unknown key '{other}'"))),
            }
        } else {
            tour.steps.push(Step { line: i + 1, action: action(line).map_err(at)? });
        }
    }
    for (name, value) in [("title", &tour.title), ("group", &tour.group), ("summary", &tour.summary)] {
        if value.is_empty() {
            return Err(format!("{id}.tour: '{name}' is missing"));
        }
    }
    if !tour.steps.iter().any(|s| matches!(s.action, Action::Say(_))) {
        return Err(format!("{id}.tour: a tutorial needs at least one 'say' step"));
    }
    Ok(tour)
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn parses_every_kind_of_step() {
        let t = parse(
            "demo",
            "title: T\ngroup: G\nsummary: S\nlearn: a | b\nsetup: open x y.csv\n---\n## One\nsay Hello.\nnote More.\nclick \"Run\"#2 in pane:nodes\ndrag out:a -> in:b\ntype \"x = 1;\\n\"\nzoom pane:trust 1.8\nzoom out\nwait run\nhover node:a@0.2,0.8 2\nmark off\ndo pane console",
        )
        .unwrap();
        assert_eq!(t.learn, ["a", "b"]);
        assert_eq!(t.setup[0], Command { verb: "open".into(), argument: "x y.csv".into() });
        let Action::Click(c) = &t.steps[3].action else { panic!("{:?}", t.steps[3]) };
        assert_eq!((c.nth, c.within.as_deref()), (2, Some("pane:nodes")));
        assert_eq!(t.steps[5].action, Action::Type("x = 1;\n".into()));
        assert!(matches!(&t.steps[9].action, Action::Hover(t, s) if t.at == Some((0.2, 0.8)) && *s == 2.0));
        assert_eq!(t.chapters()[0].1[0], ("Hello.".to_string(), vec!["More.".to_string()]));
    }

    #[test]
    fn errors_name_the_line() {
        let e = parse("demo", "title: T\ngroup: G\nsummary: S\n---\nsay Hi\njump 3").unwrap_err();
        assert!(e.contains("demo.tour line 6") && e.contains("jump"), "{e}");
    }

    #[test]
    fn every_shipped_tutorial_parses_and_has_no_em_dash() {
        for t in tours() {
            assert!(!t.learn.is_empty(), "{}: say what the viewer learns", t.id);
        }
        for (id, text) in SOURCES {
            assert!(!text.contains('\u{2014}'), "{id} contains an em dash");
        }
    }
}
