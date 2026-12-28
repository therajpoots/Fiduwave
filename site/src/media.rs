//! The recorded films: their length, captions and files, and the elements that show them.

use crate::html::{clock, esc, size};
use std::path::{Path, PathBuf};

pub struct Clip {
    pub id: String,
    pub seconds: f64,
    /// Start in seconds and text of every caption.
    pub captions: Vec<(f64, String)>,
    pub mp4: u64,
    pub gif: u64,
}

/// The folder with the films.
pub struct Media {
    folder: PathBuf,
}

impl Media {
    pub fn new(site: &Path) -> Media {
        Media { folder: site.join("media") }
    }

    /// What is known about a film; `None` while it has not been recorded.
    pub fn clip(&self, id: &str) -> Option<Clip> {
        let text = std::fs::read_to_string(self.folder.join(format!("{id}.json"))).ok()?;
        let v: serde_json::Value = serde_json::from_str(&text).ok()?;
        let captions = v["captions"].as_array()?.iter().filter_map(|c| Some((c[0].as_f64()?, c[1].as_str()?.to_string()))).collect();
        let bytes = |kind: &str| self.folder.join(format!("{id}.{kind}")).metadata().map(|m| m.len()).unwrap_or(0);
        let clip = Clip { id: id.into(), seconds: v["seconds"].as_f64()?, captions, mp4: bytes("mp4"), gif: bytes("gif") };
        (clip.mp4 > 0).then_some(clip)
    }

    /// A silent film that plays by itself while it can be seen. Without scripts it has controls.
    pub fn looped(&self, id: &str, what: &str) -> String {
        match self.clip(id) {
            Some(_) => format!(
                "<video class=\"loop\" muted loop playsinline controls preload=\"none\" width=\"960\" height=\"540\" poster=\"~/media/{id}.webp\" aria-label=\"{}\"><source src=\"~/media/{id}.mp4\" type=\"video/mp4\"></video>",
                esc(what)
            ),
            None => format!("<div class=\"no-film\">The film \"{id}\" has not been recorded yet.</div>"),
        }
    }

    /// The film of a tutorial, with controls.
    pub fn player(&self, id: &str, what: &str) -> String {
        match self.clip(id) {
            Some(_) => format!(
                "<video id=\"film\" controls playsinline preload=\"metadata\" width=\"1920\" height=\"1080\" poster=\"~/media/{id}.webp\" aria-label=\"{}\"><source src=\"~/media/{id}.mp4\" type=\"video/mp4\"></video>",
                esc(what)
            ),
            None => format!("<div class=\"no-film\">The film \"{id}\" has not been recorded yet.</div>"),
        }
    }

    /// A still picture with the length of the film, for lists. It plays while the pointer is on it.
    pub fn thumb(&self, id: &str) -> String {
        match self.clip(id) {
            Some(c) => format!(
                "<span class=\"thumb\" data-film=\"~/media/{id}.mp4\"><img src=\"~/media/{id}.webp\" alt=\"\" width=\"480\" height=\"270\" loading=\"lazy\"><time>{}</time></span>",
                clock(c.seconds)
            ),
            None => "<span class=\"thumb empty\"></span>".into(),
        }
    }

    /// Links to the files.
    pub fn downloads(&self, id: &str) -> String {
        let Some(c) = self.clip(id) else { return String::new() };
        let mut links = vec![format!("<a class=\"button small\" href=\"~/media/{id}.mp4\" download>Film (MP4, {})</a>", size(c.mp4))];
        if c.gif > 0 {
            links.push(format!("<a class=\"button small\" href=\"~/media/{id}.gif\" download>Animated picture (GIF, {})</a>", size(c.gif)));
        }
        format!("<p class=\"downloads\">{}</p>", links.join(" "))
    }
}
