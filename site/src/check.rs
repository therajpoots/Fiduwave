//! Reads the finished pages the way a careful visitor would: every link must lead somewhere, every
//! picture must exist, nothing may be fetched from another computer, and the texts follow the rules
//! of the project.

use anyhow::{Result, bail};
use std::collections::{BTreeMap, BTreeSet};
use std::path::{Path, PathBuf};

const EM_DASH: char = '\u{2014}';

struct Read {
    links: Vec<String>,
    /// Pictures, films, scripts and styles.
    fetched: Vec<String>,
    ids: BTreeSet<String>,
    problems: Vec<String>,
}

/// The value of every attribute with this name.
fn values<'a>(html: &'a str, name: &str) -> impl Iterator<Item = &'a str> {
    let key = format!(" {name}=\"");
    let length = key.len();
    html.match_indices(&key).map(|(at, _)| at + length).collect::<Vec<_>>().into_iter().filter_map(|at| html[at..].split('"').next())
}

fn read(html: &str) -> Read {
    let mut problems = Vec::new();
    if html.contains(EM_DASH) {
        problems.push("an em dash".to_string());
    }
    if html.matches("<h1").count() != 1 {
        problems.push(format!("{} main headings", html.matches("<h1").count()));
    }
    if html.contains("=\"~/") {
        problems.push("an address that was not resolved".into());
    }
    if html.contains("has not been recorded yet") {
        problems.push("a film is missing".into());
    }
    for tag in html.match_indices("<img").map(|(at, _)| html[at..].split('>').next().unwrap_or("")) {
        if !tag.contains(" alt=\"") {
            problems.push(format!("a picture without a description: {tag}"));
        }
    }
    let mut ids = BTreeSet::new();
    for id in values(html, "id") {
        if !ids.insert(id.to_string()) {
            problems.push(format!("the place '{id}' exists twice"));
        }
    }
    let mut fetched: Vec<String> = ["src", "poster", "data-film"].iter().flat_map(|a| values(html, a)).map(str::to_string).collect();
    fetched.extend(
        html.match_indices("<link ").filter_map(|(at, _)| values(html[at..].split('>').next().unwrap_or(""), "href").next().map(str::to_string)),
    );
    Read { links: values(html, "href").map(str::to_string).collect(), fetched, ids, problems }
}

/// Joins an address to the folder of its page: `blocks` and `../rules.html` give `rules.html`.
fn join(folder: &str, to: &str) -> String {
    let mut parts: Vec<&str> = folder.split('/').filter(|p| !p.is_empty()).collect();
    for p in to.split('/') {
        match p {
            "" | "." => {}
            ".." => {
                parts.pop();
            }
            p => parts.push(p),
        }
    }
    parts.join("/")
}

fn pages_below(folder: &Path, root: &Path, out: &mut Vec<PathBuf>) -> Result<()> {
    for entry in std::fs::read_dir(folder)? {
        let path = entry?.path();
        if path.is_dir() {
            if path != root.join("media") {
                pages_below(&path, root, out)?;
            }
        } else if path.extension().is_some_and(|e| e == "html") {
            out.push(path);
        }
    }
    Ok(())
}

pub fn run(root: &Path) -> Result<()> {
    let mut files = Vec::new();
    pages_below(root, root, &mut files)?;
    let mut pages: BTreeMap<String, Read> = BTreeMap::new();
    for file in &files {
        let name = file.strip_prefix(root)?.to_string_lossy().replace('\\', "/");
        pages.insert(name, read(&std::fs::read_to_string(file)?));
    }
    let mut problems: Vec<String> = Vec::new();
    let mut outside: BTreeSet<&str> = BTreeSet::new();
    let mut linked: BTreeSet<String> = BTreeSet::from(["index.html".to_string()]);
    let mut films: BTreeSet<String> = BTreeSet::new();
    for (name, page) in &pages {
        let folder = name.rsplit_once('/').map(|(f, _)| f).unwrap_or("");
        problems.extend(page.problems.iter().map(|p| format!("{name}: {p}")));
        for to in &page.fetched {
            if to.contains("://") || to.starts_with("//") {
                problems.push(format!("{name}: fetches {to} from another computer"));
            }
        }
        for to in page.links.iter().chain(&page.fetched) {
            if to.contains("://") || to.starts_with("mailto:") {
                outside.insert(to);
                continue;
            }
            let (path, place) = to.split_once('#').unwrap_or((to, ""));
            let path = path.split('?').next().unwrap_or("");
            let target = if path.is_empty() { name.clone() } else { join(folder, path) };
            match pages.get(&target) {
                Some(other) => {
                    if !place.is_empty() && !other.ids.contains(place) {
                        problems.push(format!("{name}: no place '{place}' in {target}"));
                    }
                    linked.insert(target);
                }
                None if root.join(&target).is_file() => {
                    films.insert(target);
                }
                None => problems.push(format!("{name}: {to} does not exist")),
            }
        }
    }
    problems.extend(pages.keys().filter(|p| !linked.contains(*p)).map(|p| format!("{p}: no page leads here")));
    let index = std::fs::read_to_string(root.join("assets/search-index.js"))?;
    let entries: Vec<[String; 4]> = serde_json::from_str(index.trim_start_matches("window.fiduwaveIndex = ").trim_end().trim_end_matches(';'))?;
    for [_, title, url, _] in &entries {
        let (path, place) = url.split_once('#').unwrap_or((url, ""));
        if !pages.get(path).is_some_and(|p| place.is_empty() || p.ids.contains(place)) {
            problems.push(format!("search: '{title}' leads to {url}, which does not exist"));
        }
    }
    println!("{} pages, {} files, {} search entries, {} links to other places", pages.len(), films.len(), entries.len(), outside.len());
    if problems.is_empty() {
        println!("no problems");
        return Ok(());
    }
    let total = problems.len();
    // the same problem on many pages is one problem
    let mut kinds: BTreeMap<String, (usize, String)> = BTreeMap::new();
    for p in problems {
        let kind = p.split_once(": ").map(|(_, k)| k.to_string()).unwrap_or_default();
        kinds.entry(kind).or_insert((0, p)).0 += 1;
    }
    for (n, example) in kinds.values().take(60) {
        println!("  {example}{}", if *n > 1 { format!("  (and on {} other pages)", n - 1) } else { String::new() });
    }
    bail!("{total} problems")
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn addresses_are_joined_and_read() {
        assert_eq!(join("blocks", "../rules.html"), "rules.html");
        assert_eq!(join("", "media/a.mp4"), "media/a.mp4");
        assert_eq!(join("tutorials", "math-spectrum.html"), "tutorials/math-spectrum.html");
        let page = read("<h1 id=\"a\">x</h1><a href=\"b.html#c\">b</a><img src=\"p.png\" alt=\"\"><i id=\"a\"></i>");
        assert_eq!(page.links, ["b.html#c"]);
        assert_eq!(page.fetched, ["p.png"]);
        assert_eq!(page.problems, ["the place 'a' exists twice"]);
    }
}
