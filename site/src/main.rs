//! Writes the website of Fiduwave from the program itself: tutorials with their films, blocks,
//! functions, rules, templates, file formats and the command line. What the program knows is not
//! typed a second time, so the pages cannot fall behind it.

mod blocks;
mod check;
mod functions;
mod home;
mod html;
mod markdown;
mod media;
mod notices;
mod reference;
mod tutorials;

use anyhow::{Context, Result, bail};
use clap::{Parser, Subcommand};
use html::Page;
use media::Media;
use std::collections::{BTreeMap, BTreeSet};
use std::path::{Path, PathBuf};

/// The website collected in memory.
pub struct Site {
    pub media: Media,
    pages: Vec<Page>,
    files: BTreeMap<String, Vec<u8>>,
    /// Kind, title, address and words of everything that the search box finds.
    index: Vec<[String; 4]>,
}

impl Site {
    fn add(&mut self, page: Page) {
        self.pages.push(page);
    }

    fn file(&mut self, path: &str, bytes: Vec<u8>) {
        self.files.insert(path.to_string(), bytes);
    }

    fn find(&mut self, kind: &str, title: &str, url: &str, words: &str) {
        // a word that the title already holds needs no second place
        let title_words: BTreeSet<String> = split(title).collect();
        let mut seen = BTreeSet::new();
        let words: Vec<String> = split(words).filter(|w| w.len() > 2 && !title_words.contains(w) && seen.insert(w.clone())).collect();
        self.index.push([kind.into(), title.into(), url.into(), words.join(" ")]);
    }
}

fn split(text: &str) -> impl Iterator<Item = String> + '_ {
    text.split(|c: char| !(c.is_alphanumeric() || c == '_')).filter(|w| !w.is_empty()).map(|w| w.to_lowercase())
}

#[derive(Parser)]
#[command(about = "Writes and checks the website of Fiduwave")]
struct Arguments {
    #[command(subcommand)]
    command: Command,
}

#[derive(Subcommand)]
enum Command {
    /// Write all pages into the folder; films in its folder `media` stay as they are
    Build {
        #[arg(long, default_value = "website")]
        out: PathBuf,
        /// The command line program, whose help becomes a page
        #[arg(long, default_value = "target/fast/fiduwave.exe")]
        cli: PathBuf,
    },
    /// Look for dead links, missing pictures, foreign addresses and forbidden characters
    Check {
        #[arg(long, default_value = "website")]
        site: PathBuf,
    },
    /// Write THIRD-PARTY-NOTICES.md from the packages inside the program
    Notices,
}

fn main() -> Result<()> {
    match Arguments::parse().command {
        Command::Build { out, cli } => {
            build(&out, &cli)?;
            check::run(&out)
        }
        Command::Check { site } => check::run(&site),
        Command::Notices => Ok(std::fs::write("THIRD-PARTY-NOTICES.md", notices::text()?)?),
    }
}

fn build(out: &Path, cli: &Path) -> Result<()> {
    let mut site = Site { media: Media::new(out), pages: Vec::new(), files: BTreeMap::new(), index: Vec::new() };
    home::page(&mut site);
    tutorials::pages(&mut site);
    blocks::pages(&mut site);
    functions::pages(&mut site)?;
    reference::pages(&mut site, cli)?;

    for (name, text) in [
        ("style.css", include_str!("../assets/style.css")),
        ("site.js", include_str!("../assets/site.js")),
        ("icon.svg", include_str!("../assets/icon.svg")),
    ] {
        site.file(&format!("assets/{name}"), text.replace("\r\n", "\n").into_bytes());
    }
    let index = serde_json::to_string(&site.index)?;
    site.file("assets/search-index.js", format!("window.fiduwaveIndex = {index};\n").into_bytes());
    // GitHub Pages shows folders as they are when this file exists
    site.file(".nojekyll", Vec::new());

    let mut paths = BTreeSet::new();
    for page in &site.pages {
        if !paths.insert(page.path.clone()) {
            bail!("two pages have the address {}", page.path);
        }
    }
    remove_old_pages(out)?;
    for page in &site.pages {
        store(out, &page.path, page.html().as_bytes())?;
    }
    for (path, bytes) in &site.files {
        store(out, path, bytes)?;
    }
    println!("{} pages and {} files in {}", site.pages.len(), site.files.len(), out.display());
    Ok(())
}

/// Pages and drawings of an earlier build. The films are never touched.
fn remove_old_pages(out: &Path) -> Result<()> {
    for (folder, ending) in [("", "html"), ("tutorials", "html"), ("blocks", "html"), ("functions", "html"), ("assets/figures", "svg")] {
        let Ok(entries) = std::fs::read_dir(out.join(folder)) else { continue };
        for path in entries.filter_map(|e| Some(e.ok()?.path())).filter(|p| p.extension().is_some_and(|e| e == ending)) {
            std::fs::remove_file(&path).with_context(|| path.display().to_string())?;
        }
    }
    Ok(())
}

fn store(out: &Path, path: &str, bytes: &[u8]) -> Result<()> {
    let target = out.join(path);
    if let Some(folder) = target.parent() {
        std::fs::create_dir_all(folder)?;
    }
    std::fs::write(&target, bytes).with_context(|| target.display().to_string())
}
