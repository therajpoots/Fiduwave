//! Escaping, and the frame around every page.

/// Text for the inside of an element or an attribute.
pub fn esc(s: &str) -> String {
    let mut out = String::with_capacity(s.len() + 8);
    for c in s.chars() {
        match c {
            '&' => out.push_str("&amp;"),
            '<' => out.push_str("&lt;"),
            '>' => out.push_str("&gt;"),
            '"' => out.push_str("&quot;"),
            c => out.push(c),
        }
    }
    out
}

/// A part of an address: lower case, letters, digits and single dashes.
pub fn slug(s: &str) -> String {
    let mut out = String::new();
    for c in s.to_lowercase().chars() {
        if c.is_ascii_alphanumeric() {
            out.push(c);
        } else if !out.ends_with('-') && !out.is_empty() {
            out.push('-');
        }
    }
    out.trim_end_matches('-').to_string()
}

/// One page of the site. Addresses inside `body` start with `~/`, the root of the site; they become
/// relative, so that the pages work from a folder, from a server and below any path.
pub struct Page {
    /// Place below the root, such as `blocks/index.html`.
    pub path: String,
    pub title: String,
    pub description: String,
    /// The entry of the menu that is marked.
    pub section: &'static str,
    pub body: String,
}

const MENU: &[(&str, &str)] = &[
    ("Tutorials", "tutorials/index.html"),
    ("Blocks", "blocks/index.html"),
    ("Functions", "functions/index.html"),
    ("Rules", "rules.html"),
    ("Guide", "guide.html"),
    ("Get started", "get-started.html"),
];

pub const LOGO: &str = r##"<svg class="logo" viewBox="0 0 44 24" aria-hidden="true"><path d="M1 12h8l3-5 3 5h4l3-11 4 22 3-11h4l3-4 3 4h6" fill="none" stroke="currentColor" stroke-width="2.4" stroke-linejoin="round" stroke-linecap="round"/></svg>"##;

impl Page {
    pub fn html(&self) -> String {
        let up = "../".repeat(self.path.matches('/').count());
        let menu: String = MENU
            .iter()
            .map(|(name, to)| format!("<a href=\"~/{to}\"{}>{name}</a>", if *name == self.section { " aria-current=\"page\"" } else { "" }))
            .collect();
        let title = if self.path == "index.html" { format!("Fiduwave: {}", self.title) } else { format!("{} | Fiduwave", self.title) };
        let page = format!(
            r##"<!doctype html>
<html lang="en" data-root="{up}">
<head>
<meta charset="utf-8">
<meta name="viewport" content="width=device-width, initial-scale=1">
<title>{title}</title>
<meta name="description" content="{description}">
<link rel="icon" href="~/assets/icon.svg" type="image/svg+xml">
<link rel="stylesheet" href="~/assets/style.css">
<script src="~/assets/site.js"></script>
</head>
<body>
<a class="skip" href="#content">Skip to the content</a>
<header class="top">
<a class="brand" href="~/index.html">{LOGO}<span>Fiduwave</span></a>
<input type="checkbox" id="menu-open" class="menu-open" aria-label="Show the menu">
<label for="menu-open" class="menu-button" aria-hidden="true">Menu</label>
<nav class="menu" aria-label="Main">{menu}</nav>
<div class="search" role="search">
<input id="search-box" type="search" placeholder="Search the site" aria-label="Search tutorials, blocks, functions and rules" autocomplete="off" spellcheck="false">
<kbd aria-hidden="true">/</kbd>
<div id="found" class="found" hidden></div>
</div>
<button id="theme" class="theme" type="button" aria-label="Switch between dark and light"></button>
</header>
<main id="content">
{body}
</main>
<footer>
<div>{LOGO} <strong>Fiduwave</strong><p>Signals you can trust. Free and open under the MIT licence.</p></div>
<div><a href="~/get-started.html">Get started</a><a href="~/tutorials/index.html">Tutorials</a><a href="~/guide.html">User guide</a><a href="~/command-line.html">Command line</a></div>
<div><a href="~/blocks/index.html">Blocks</a><a href="~/functions/index.html">Functions</a><a href="~/templates.html">Templates</a><a href="~/formats.html">File formats</a></div>
<div><a href="~/validation.html">Validation</a><a href="~/limits.html">Limits</a><a href="~/rules.html">Rules</a><a href="~/licence.html">Licence</a></div>
<p class="small">For research and teaching. Not a medical device: do not use it to diagnose or treat. MATLAB is a trademark of The MathWorks, Inc.; Fiduwave is not connected with it.</p>
</footer>
</body>
</html>
"##,
            title = esc(&title),
            description = esc(&self.description),
            body = self.body,
        );
        page.replace("=\"~/", &format!("=\"{up}"))
    }
}

/// `1:05` for 65 seconds.
pub fn clock(seconds: f64) -> String {
    let s = seconds.round() as u64;
    format!("{}:{:02}", s / 60, s % 60)
}

/// File size for reading.
pub fn size(bytes: u64) -> String {
    match bytes {
        b if b >= 1 << 20 => format!("{:.1} MB", b as f64 / (1 << 20) as f64),
        b => format!("{} kB", (b >> 10).max(1)),
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn addresses_become_relative() {
        let page = Page {
            path: "blocks/filter-bandpass.html".into(),
            title: "A & B".into(),
            description: "\"x\"".into(),
            section: "Blocks",
            body: "<a href=\"~/rules.html\">r</a>".into(),
        };
        let html = page.html();
        assert!(html.contains("href=\"../rules.html\"") && !html.contains("~/"));
        assert!(html.contains("<title>A &amp; B | Fiduwave</title>") && html.contains("content=\"&quot;x&quot;\""));
        assert_eq!(slug("ECG & HRV: beats"), "ecg-hrv-beats");
        assert_eq!(clock(65.4), "1:05");
    }
}
