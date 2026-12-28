//! The reference of processing blocks: one page for each, with its film, settings and results.

use crate::Site;
use crate::html::{Page, esc, slug};
use crate::markdown::{self, inline};
use fiduwave_help::{HelpRegistry, fmt_num};
use fiduwave_pipeline::{BlockDef, Category, ParamDef, ParamKind, block, registry, templates::TEMPLATES};
use fiduwave_signal_model::{DataKind, ParamValue, SignalFacts};
use std::collections::BTreeMap;

pub fn address(id: &str) -> String {
    format!("blocks/{}.html", id.replace(['.', '_'], "-"))
}

/// A link with the name of a block.
pub fn link(id: &str) -> String {
    match block(id) {
        Some(b) => format!("<a class=\"chip\" href=\"~/{}\">{}</a>", address(id), esc(short(b.name))),
        None => format!("<span class=\"chip\">{}</span>", esc(id)),
    }
}

/// The name without the list of methods in brackets.
fn short(name: &str) -> &str {
    name.split(" (").next().unwrap_or(name)
}

fn film(id: &str) -> String {
    format!("block-{}", id.replace(['.', '_'], "-"))
}

fn sentence(text: &str) -> String {
    let t = text.trim();
    let mut c = t.chars();
    let first = c.next().map(|c| c.to_uppercase().collect::<String>()).unwrap_or_default();
    let end = if t.ends_with(['.', '!', '?', ':']) || t.is_empty() { "" } else { "." };
    format!("{first}{}{end}", c.as_str())
}

pub fn pages(site: &mut Site) {
    let help = HelpRegistry::builtin();
    let blocks = registry();
    let mut body = format!(
        "<h1>Processing blocks</h1><p class=\"lead\">{} blocks in {} families. Connect them in the node editor, or call them by name in a script. Every block has a short film, all its settings, its results and the rules that watch over it.</p>{}<nav class=\"jump\" aria-label=\"Families\">",
        blocks.len(),
        Category::ALL.iter().filter(|c| blocks.iter().any(|b| b.category == **c)).count(),
        crate::tutorials::filter_box("Find a block: wavelet, notch, HRV ...", "blocks")
    );
    let families: Vec<(Category, Vec<&BlockDef>)> =
        Category::ALL.iter().map(|c| (*c, blocks.iter().filter(|b| b.category == *c).collect::<Vec<_>>())).filter(|(_, l)| !l.is_empty()).collect();
    for (c, _) in &families {
        body.push_str(&format!("<a href=\"#{}\">{}</a>", slug(c.label()), esc(c.label())));
    }
    body.push_str("</nav>");
    for (c, list) in &families {
        body.push_str(&format!(
            "<section class=\"group\" id=\"{}\"><h2>{} <small>{}</small></h2><div class=\"cards small\">",
            slug(c.label()),
            esc(c.label()),
            list.len()
        ));
        for b in list {
            let e = help.get(b.id);
            let what = e.map(|e| e.what.clone()).unwrap_or_default();
            let words = e.map(|e| e.keywords.join(" ")).unwrap_or_default();
            body.push_str(&format!(
                "<a class=\"card film\" href=\"~/{}\" data-find=\"{}\">{}<strong>{}</strong><p>{}</p></a>",
                address(b.id),
                esc(&format!("{} {} {what} {words} {}", b.id, b.name, b.citation).to_lowercase()),
                site.media.thumb(&film(b.id)),
                esc(short(b.name)),
                esc(&first_sentence(&what)),
            ));
        }
        body.push_str("</div></section>");
    }
    site.add(Page {
        path: "blocks/index.html".into(),
        title: "Processing blocks".into(),
        description: "Every processing block of Fiduwave with its settings, results, rules and a short film.".into(),
        section: "Blocks",
        body,
    });
    for (c, list) in &families {
        for b in list {
            let e = help.get(b.id);
            let words = format!("{} {} {}", b.id, c.label(), e.map(|e| format!("{} {}", e.what, e.keywords.join(" "))).unwrap_or_default());
            site.find("Block", b.name, &address(b.id), &words);
            let page = page(site, b, list);
            site.add(page);
        }
    }
}

fn first_sentence(text: &str) -> String {
    match text.split_once(". ") {
        Some((first, _)) => format!("{first}."),
        None => text.to_string(),
    }
}

/// What a connection carries, in words.
fn carries(kind: DataKind, input: bool) -> &'static str {
    match kind {
        DataKind::Samples => "a signal",
        DataKind::Peaks => "marked beats or peaks",
        DataKind::RrIntervals => "intervals between beats",
        DataKind::Spectrum => "a spectrum",
        DataKind::Scalars => "numbers",
        DataKind::Segments => "segments",
        DataKind::Multi => "several channels",
        DataKind::Matrix => "a matrix, such as a map or a picture",
        DataKind::Filter => "a filter design",
        DataKind::Any if input => "anything",
        DataKind::Any => "what the input was, or what the step makes of it",
    }
}

fn value(v: &ParamValue) -> String {
    match v {
        ParamValue::Str(s) if s.is_empty() => "<em>empty</em>".into(),
        ParamValue::Bool(b) => if *b { "on" } else { "off" }.into(),
        v => format!("<code>{}</code>", esc(&v.display())),
    }
}

/// Limits or the list of choices of a setting.
fn allowed(p: &ParamDef) -> String {
    if !p.choices.is_empty() {
        return p.choices.iter().map(|c| format!("<code>{}</code>", esc(c))).collect::<Vec<_>>().join(" ");
    }
    match (p.kind, p.min, p.max) {
        (ParamKind::StepRef, ..) => "another step".into(),
        (ParamKind::ChannelRef, ..) => "a channel or column".into(),
        (ParamKind::Path, ..) => "a file".into(),
        (ParamKind::Text, ..) => "text".into(),
        (_, Some(lo), Some(hi)) => format!("{} to {}", fmt_num(lo), fmt_num(hi)),
        _ => "on, off".into(),
    }
}

fn page(site: &Site, b: &BlockDef, family: &[&BlockDef]) -> Page {
    let help = HelpRegistry::builtin();
    let e = help.get(b.id);
    let what = e.map(|e| sentence(&e.what)).unwrap_or_default();
    let mut body = format!(
        "<nav class=\"crumbs\"><a href=\"~/blocks/index.html\">Blocks</a> <a href=\"~/blocks/index.html#{}\">{}</a></nav><h1>{}</h1><p class=\"lead\">{}</p>",
        slug(b.category.label()),
        esc(b.category.label()),
        esc(b.name),
        esc(&what),
    );
    body.push_str(&format!("<p class=\"meta\"><code>{}</code> · takes {} · gives {}</p>", b.id, carries(b.input, true), carries(b.output, false)));
    body.push_str(&site.media.looped(&film(b.id), &format!("The block {} at work", b.name)));
    if let Some(e) = e {
        body.push_str("<div class=\"two\">");
        if !e.purpose.trim().is_empty() {
            body.push_str(&format!("<section><h2>What it is for</h2><p>{}</p></section>", esc(&sentence(&e.purpose))));
        }
        if let Some(w) = &e.watch_out {
            body.push_str(&format!("<section class=\"watch-out\"><h2>Watch out</h2><p>{}</p></section>", esc(&sentence(w))));
        }
        body.push_str("</div>");
        if let Some(more) = &e.learn_more {
            body.push_str(&format!("<section class=\"text\">{}</section>", markdown::html(more).0));
        }
    }

    if !b.params.is_empty() {
        body.push_str("<h2>Settings</h2><div class=\"wide\"><table class=\"settings\"><thead><tr><th>Setting</th><th>Default</th><th>Allowed</th><th>Meaning</th></tr></thead>");
        for p in &b.params {
            let h = help.get(&format!("{}.{}", b.id, p.id));
            let mut meaning = h.map(|h| esc(&sentence(&h.what))).unwrap_or_default();
            if let Some(w) = h.and_then(|h| h.watch_out.as_ref()) {
                meaning.push_str(&format!(" <span class=\"careful\">{}</span>", esc(&sentence(w))));
            }
            if !p.alternatives.is_empty() {
                let list: Vec<String> = p.alternatives.iter().map(value).collect();
                meaning.push_str(&format!(" <span class=\"also\">The robustness test also tries {}.</span>", list.join(", ")));
            }
            let expert = if p.advanced { " <span class=\"tag\">expert</span>" } else { "" };
            body.push_str(&format!(
                "<tr><td><strong>{}</strong>{expert}<br><code>{}</code></td><td>{}</td><td>{}</td><td>{meaning}</td></tr>",
                esc(h.map(|h| h.name.as_str()).unwrap_or(p.id)),
                p.id,
                value(&p.default),
                allowed(p)
            ));
        }
        body.push_str("</table></div>");
    }

    if !b.outputs.is_empty() {
        body.push_str("<h2>Numbers it gives</h2><div class=\"wide\"><table><thead><tr><th>Name</th><th>Meaning</th></tr></thead>");
        for o in &b.outputs {
            let h = help.get(&format!("{}.out.{o}", b.id));
            let purpose = h.map(|h| h.purpose.trim()).filter(|p| !p.is_empty()).map(|p| format!(" {}", esc(&sentence(p)))).unwrap_or_default();
            body.push_str(&format!(
                "<tr><td><strong>{}</strong><br><code>{o}</code></td><td>{}{purpose}</td></tr>",
                esc(h.map(|h| h.name.as_str()).unwrap_or(o)),
                esc(&h.map(|h| sentence(&h.what)).unwrap_or_default())
            ));
        }
        body.push_str("</table></div>");
    }

    if !b.rules.is_empty() {
        body.push_str("<h2>Rules that watch over it</h2><ul>");
        for r in &b.rules {
            let name = help.get(&format!("rule.{r}")).map(|h| h.what.clone()).unwrap_or_default();
            body.push_str(&format!("<li><a href=\"~/rules.html#{r}\">{r}</a> {}</li>", esc(&name)));
        }
        body.push_str("</ul>");
    }

    let params = b.resolve_params(&BTreeMap::new());
    let python = (b.python)(&params, "x", "y");
    if !python.contains("no one-line SciPy equivalent") && !python.trim().is_empty() {
        body.push_str(&format!(
            "<h2>The same in Python</h2><p>This is what the export writes for the default settings, with NumPy as <code>np</code> and SciPy.</p>{}",
            markdown::code_block(&python, "python")
        ));
    }
    let methods = (b.methods)(&params, &SignalFacts::default());
    if !methods.trim().is_empty() {
        body.push_str(&format!(
            "<h2>In the methods text</h2><blockquote>{}</blockquote>",
            esc(&sentence(&format!("{}, {}", short(b.name), methods.trim())))
        ));
    }
    if b.citation != "none" && !b.citation.trim().is_empty() {
        body.push_str(&format!("<h2>Source</h2><p>{}</p>", inline(b.citation)));
    }

    let films: Vec<String> = fiduwave_tour::tours()
        .iter()
        .filter(|t| t.blocks.iter().any(|x| x == b.id))
        .map(|t| format!("<li><a href=\"~/tutorials/{}.html\">{}</a></li>", t.id, esc(&t.title)))
        .collect();
    let used: Vec<String> = TEMPLATES
        .iter()
        .filter(|t| t.toml.contains(&format!("block = \"{}\"", b.id)))
        .map(|t| format!("<li><a href=\"~/templates.html#{}\">{}</a></li>", t.id, esc(t.name)))
        .collect();
    if !films.is_empty() || !used.is_empty() {
        body.push_str("<div class=\"two\">");
        if !films.is_empty() {
            body.push_str(&format!("<section><h2>Tutorials</h2><ul>{}</ul></section>", films.join("")));
        }
        if !used.is_empty() {
            body.push_str(&format!("<section><h2>Templates that use it</h2><ul>{}</ul></section>", used.join("")));
        }
        body.push_str("</div>");
    }
    let others: Vec<String> = family.iter().filter(|x| x.id != b.id).take(14).map(|x| link(x.id)).collect();
    if !others.is_empty() {
        body.push_str(&format!("<h2>More from {}</h2><p class=\"chips\">{}</p>", esc(b.category.label()), others.join("")));
    }
    Page { path: address(b.id), title: b.name.to_string(), description: what, section: "Blocks", body }
}
