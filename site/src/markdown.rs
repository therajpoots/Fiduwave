//! The part of Markdown that the documents of this project use: headings, paragraphs, lists, tables,
//! code, quotes, links and emphasis.

use crate::html::{esc, slug};

/// The page as HTML and its headings of the second level (address, text).
pub fn html(source: &str) -> (String, Vec<(String, String)>) {
    let lines: Vec<&str> = source.lines().collect();
    let mut out = String::new();
    let mut headings = Vec::new();
    let mut i = 0;
    while i < lines.len() {
        let line = lines[i];
        let trimmed = line.trim_start();
        if trimmed.is_empty() {
            i += 1;
        } else if let Some(language) = trimmed.strip_prefix("```") {
            let mut code = String::new();
            i += 1;
            while i < lines.len() && !lines[i].trim_start().starts_with("```") {
                code.push_str(lines[i]);
                code.push('\n');
                i += 1;
            }
            i += 1;
            out.push_str(&code_block(&code, language.trim()));
        } else if trimmed.starts_with('#') {
            let level = trimmed.chars().take_while(|c| *c == '#').count().min(6);
            let text = trimmed[level..].trim();
            let id = slug(&plain(text));
            if level == 2 {
                headings.push((id.clone(), plain(text)));
            }
            out.push_str(&format!("<h{level} id=\"{id}\">{}</h{level}>\n", inline(text)));
            i += 1;
        } else if trimmed == "---" {
            out.push_str("<hr>\n");
            i += 1;
        } else if trimmed.starts_with('|') {
            let mut rows = Vec::new();
            while i < lines.len() && lines[i].trim_start().starts_with('|') {
                rows.push(cells(lines[i]));
                i += 1;
            }
            out.push_str(&table(&rows));
        } else if trimmed.starts_with("> ") {
            let mut text = String::new();
            while i < lines.len() && lines[i].trim_start().starts_with('>') {
                text.push_str(lines[i].trim_start().trim_start_matches('>').trim());
                text.push(' ');
                i += 1;
            }
            out.push_str(&format!("<blockquote>{}</blockquote>\n", inline(text.trim())));
        } else if let Some((_, numbered, _)) = item(line) {
            let mut block = Vec::new();
            while i < lines.len() && !lines[i].trim().is_empty() && (item(lines[i]).is_some() || lines[i].starts_with(' ')) {
                block.push(lines[i]);
                i += 1;
                // one empty line between items does not end the list, another kind of list does
                if i + 1 < lines.len() && lines[i].trim().is_empty() && item(lines[i + 1]).is_some_and(|next| next.1 == numbered) {
                    i += 1;
                }
            }
            out.push_str(&list(&block));
        } else {
            let mut text = String::new();
            while i < lines.len() && !lines[i].trim().is_empty() && item(lines[i]).is_none() && !lines[i].trim_start().starts_with(['#', '|', '`'])
                || (text.is_empty() && i < lines.len())
            {
                text.push_str(lines[i].trim());
                text.push(' ');
                i += 1;
            }
            out.push_str(&format!("<p>{}</p>\n", inline(text.trim())));
        }
    }
    (out, headings)
}

pub fn code_block(code: &str, language: &str) -> String {
    let class = if language.is_empty() { String::new() } else { format!(" data-language=\"{}\"", esc(language)) };
    format!("<pre{class}><code>{}</code></pre>\n", esc(code.trim_end()))
}

/// Indentation, whether the list is numbered, and the text of a list item.
fn item(line: &str) -> Option<(usize, bool, &str)> {
    let text = line.trim_start();
    let depth = line.len() - text.len();
    if let Some(rest) = text.strip_prefix("- ").or_else(|| text.strip_prefix("* ")) {
        return Some((depth, false, rest));
    }
    let digits = text.chars().take_while(|c| c.is_ascii_digit()).count();
    (digits > 0).then(|| text[digits..].strip_prefix(". ")).flatten().map(|rest| (depth, true, rest))
}

fn list(block: &[&str]) -> String {
    let (base, numbered, _) = item(block[0]).expect("a list starts with an item");
    let tag = if numbered { "ol" } else { "ul" };
    let mut out = format!("<{tag}>\n");
    let mut i = 0;
    while i < block.len() {
        let mut text = item(block[i]).map(|x| x.2.to_string()).unwrap_or_else(|| block[i].trim().to_string());
        i += 1;
        let mut inner = Vec::new();
        while i < block.len() {
            match item(block[i]) {
                Some((depth, _, _)) if depth <= base => break,
                None if inner.is_empty() => {
                    text.push(' ');
                    text.push_str(block[i].trim());
                }
                _ => inner.push(block[i]),
            }
            i += 1;
        }
        let below = if inner.is_empty() { String::new() } else { list(&inner) };
        out.push_str(&format!("<li>{}{below}</li>\n", inline(&text)));
    }
    out + &format!("</{tag}>\n")
}

fn cells(line: &str) -> Vec<String> {
    let line = line.trim().trim_start_matches('|');
    let line = line.strip_suffix('|').unwrap_or(line);
    let mut out = vec![String::new()];
    let mut code = false;
    let mut before = ' ';
    for c in line.chars() {
        match c {
            '`' => {
                code = !code;
                out.last_mut().unwrap().push(c);
            }
            '|' if !code && before != '\\' => out.push(String::new()),
            '|' => {
                let cell = out.last_mut().unwrap();
                if before == '\\' {
                    cell.pop();
                }
                cell.push('|');
            }
            c => out.last_mut().unwrap().push(c),
        }
        before = c;
    }
    out.into_iter().map(|c| c.trim().to_string()).collect()
}

fn table(rows: &[Vec<String>]) -> String {
    let mut out = String::from("<div class=\"wide\"><table>\n");
    let rule = |r: &Vec<String>| r.iter().all(|c| !c.is_empty() && c.chars().all(|x| matches!(x, '-' | ':')));
    let with_head = rows.get(1).is_some_and(rule);
    for (k, row) in rows.iter().enumerate().filter(|(_, r)| !rule(r)) {
        let tag = if k == 0 && with_head { "th" } else { "td" };
        let line: String = row.iter().map(|c| format!("<{tag}>{}</{tag}>", inline(c))).collect();
        out.push_str(&match (k, with_head) {
            (0, true) => format!("<thead><tr>{line}</tr></thead>\n"),
            _ => format!("<tr>{line}</tr>\n"),
        });
    }
    out + "</table></div>\n"
}

/// The page that shows a document of the repository.
fn page_of(link: &str) -> Option<&'static str> {
    Some(match link.rsplit('/').next()? {
        "GET-STARTED.md" => "~/get-started.html",
        "USER-GUIDE.md" => "~/guide.html",
        "VALIDATION.md" => "~/validation.html",
        "LIMITS.md" => "~/limits.html",
        "RULES.md" => "~/rules.html",
        "LICENSE" | "THIRD-PARTY-NOTICES.md" => "~/licence.html",
        _ => return None,
    })
}

/// The words without their marks.
fn plain(text: &str) -> String {
    text.replace(['`', '*'], "")
}

/// Code, bold, italics and links inside a line.
pub fn inline(text: &str) -> String {
    let c: Vec<char> = text.chars().collect();
    let mut out = String::new();
    let mut i = 0;
    let find = |from: usize, what: &str| -> Option<usize> {
        let w: Vec<char> = what.chars().collect();
        (from..c.len().saturating_sub(w.len() - 1)).find(|k| c[*k..*k + w.len()] == w[..])
    };
    let part = |a: usize, b: usize| -> String { c[a..b].iter().collect() };
    while i < c.len() {
        if c[i] == '`' {
            if let Some(end) = find(i + 1, "`") {
                out.push_str(&format!("<code>{}</code>", esc(&part(i + 1, end))));
                i = end + 1;
                continue;
            }
        }
        if c[i..].starts_with(&['*', '*']) {
            if let Some(end) = find(i + 2, "**") {
                out.push_str(&format!("<strong>{}</strong>", inline(&part(i + 2, end))));
                i = end + 2;
                continue;
            }
        }
        if c[i] == '*' && c.get(i + 1).is_some_and(|x| !x.is_whitespace()) {
            if let Some(end) = find(i + 1, "*").filter(|e| !c[*e - 1].is_whitespace()) {
                out.push_str(&format!("<em>{}</em>", inline(&part(i + 1, end))));
                i = end + 1;
                continue;
            }
        }
        if c[i] == '[' {
            let link = find(i + 1, "](").and_then(|m| find(m + 2, ")").map(|e| (m, e)));
            if let Some((middle, end)) = link {
                let to = part(middle + 2, end);
                let words = inline(&part(i + 1, middle));
                let to = page_of(&to).map(str::to_string).unwrap_or(to);
                // other files of the repository are named, but have no page here
                out.push_str(&if to.starts_with("http") || to.starts_with('#') || to.starts_with("~/") {
                    format!("<a href=\"{}\">{words}</a>", esc(&to))
                } else {
                    words
                });
                i = end + 1;
                continue;
            }
        }
        if c[i..].starts_with(&['h', 't', 't', 'p']) {
            let address: String = c[i..].iter().take_while(|x| !x.is_whitespace() && !matches!(x, ')' | '|' | '<')).collect();
            let address = address.trim_end_matches(['.', ',', ';', ':']);
            if address.starts_with("https://") || address.starts_with("http://") {
                out.push_str(&format!("<a href=\"{0}\">{0}</a>", esc(address)));
                i += address.chars().count();
                continue;
            }
        }
        out.push_str(&esc(&c[i].to_string()));
        i += 1;
    }
    out
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn the_used_parts_of_markdown() {
        let (page, headings) = html(
            "# One\n\nText with `a < b`, **bold** and\n*more* [link](https://x.org).\n\n## Two parts\n\n- first\n  goes on\n  - inner\n- second\n\n1. a\n2. b\n\n| h | i |\n|---|---|\n| `a|b` | 2 |\n\n```matlab\nx < 1\n```\n> quoted\n",
        );
        assert_eq!(headings, [("two-parts".to_string(), "Two parts".to_string())]);
        for part in [
            "<h1 id=\"one\">One</h1>",
            "<code>a &lt; b</code>, <strong>bold</strong> and <em>more</em> <a href=\"https://x.org\">link</a>.",
            "<li>first goes on<ul>\n<li>inner</li>\n</ul>\n</li>\n<li>second</li>",
            "<ol>\n<li>a</li>\n<li>b</li>\n</ol>",
            "<thead><tr><th>h</th><th>i</th></tr></thead>",
            "<td><code>a|b</code></td><td>2</td>",
            "<pre data-language=\"matlab\"><code>x &lt; 1</code></pre>",
            "<blockquote>quoted</blockquote>",
        ] {
            assert!(page.contains(part), "{part}\n---\n{page}");
        }
        assert_eq!(inline("2 * 3 * 4"), "2 * 3 * 4");
        assert_eq!(inline("see https://rustup.rs. Then"), "see <a href=\"https://rustup.rs\">https://rustup.rs</a>. Then");
        assert_eq!(inline("[limits](docs/LIMITS.md) and [plan](docs/PLAN.md)"), "<a href=\"~/limits.html\">limits</a> and plan");
    }
}
