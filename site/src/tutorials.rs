//! The list of tutorials and one page for each of them.

use crate::Site;
use crate::html::{Page, clock, esc};
use crate::markdown::inline;
use fiduwave_tour::{Tour, tours};

/// The groups in their order, with their tutorials.
pub fn groups() -> Vec<(&'static str, Vec<&'static Tour>)> {
    let mut out: Vec<(&str, Vec<&Tour>)> = Vec::new();
    for t in tours() {
        match out.iter_mut().find(|(g, _)| *g == t.group) {
            Some((_, list)) => list.push(t),
            None => out.push((&t.group, vec![t])),
        }
    }
    out
}

pub fn card(site: &Site, t: &Tour) -> String {
    format!(
        "<a class=\"card film\" href=\"~/tutorials/{id}.html\" data-find=\"{find}\">{thumb}<strong>{title}</strong><p>{summary}</p><span class=\"tag\">{level}</span></a>",
        id = t.id,
        find = esc(&format!("{} {} {} {}", t.title, t.summary, t.learn.join(" "), t.blocks.join(" ")).to_lowercase()),
        thumb = site.media.thumb(&t.id),
        title = esc(&t.title),
        summary = esc(&t.summary),
        level = esc(&t.level),
    )
}

pub fn pages(site: &mut Site) {
    let groups = groups();
    let total: f64 = tours().iter().filter_map(|t| site.media.clip(&t.id)).map(|c| c.seconds).sum();
    let mut body = format!(
        "<h1>Tutorials</h1><p class=\"lead\">{} short films, {} minutes in all. Every one was recorded in the real program, and the same tutorials run inside it: press <em>Tutorials</em> in the toolbar and watch them in your own window.</p>{}",
        tours().len(),
        (total / 60.0).round(),
        filter_box("Find a tutorial", "tutorials")
    );
    body.push_str("<nav class=\"jump\" aria-label=\"Groups\">");
    for (g, _) in &groups {
        body.push_str(&format!("<a href=\"#{}\">{}</a>", crate::html::slug(g), esc(g)));
    }
    body.push_str("</nav>");
    for (g, list) in &groups {
        body.push_str(&format!(
            "<section class=\"group\" id=\"{}\"><h2>{} <small>{}</small></h2><div class=\"cards\">",
            crate::html::slug(g),
            esc(g),
            list.len()
        ));
        for t in list {
            body.push_str(&card(site, t));
        }
        body.push_str("</div></section>");
    }
    site.add(Page {
        path: "tutorials/index.html".into(),
        title: "Tutorials".into(),
        description: "Short films that show every part of Fiduwave, recorded in the real program.".into(),
        section: "Tutorials",
        body,
    });

    let all = tours();
    for (i, t) in all.iter().enumerate() {
        let page = page(site, t, i.checked_sub(1).map(|k| &all[k]), all.get(i + 1));
        site.find("Tutorial", &t.title, &page.path, &format!("{} {}", t.summary, t.learn.join(" ")));
        site.add(page);
    }
}

/// A box that filters the cards of its page while one types.
pub fn filter_box(label: &str, what: &str) -> String {
    format!(
        "<p class=\"filter\"><input type=\"search\" data-filter aria-label=\"{label}\" placeholder=\"{label}\" autocomplete=\"off\"><span data-count data-what=\"{what}\"></span></p>"
    )
}

fn page(site: &Site, t: &Tour, before: Option<&Tour>, after: Option<&Tour>) -> Page {
    let clip = site.media.clip(&t.id);
    let length = clip.as_ref().map(|c| format!(" · {}", clock(c.seconds))).unwrap_or_default();
    let mut body = format!(
        "<nav class=\"crumbs\"><a href=\"~/tutorials/index.html\">Tutorials</a> <a href=\"~/tutorials/index.html#{}\">{}</a></nav><h1>{}</h1><p class=\"lead\">{}</p><p class=\"meta\">{}{length}</p>",
        crate::html::slug(&t.group),
        esc(&t.group),
        esc(&t.title),
        esc(&t.summary),
        esc(&t.level),
    );

    // the film beside its chapters; the times come from the recording, in the same order
    let mut times = clip.iter().flat_map(|c| c.captions.iter());
    let chapters: Vec<(String, f64, Vec<(f64, String, Vec<String>)>)> = t
        .chapters()
        .into_iter()
        .map(|(name, captions)| {
            let captions: Vec<(f64, String, Vec<String>)> =
                captions.into_iter().map(|(text, notes)| (times.next().map(|c| c.0).unwrap_or(0.0), text, notes)).collect();
            (name, captions.first().map(|c| c.0).unwrap_or(0.0), captions)
        })
        .collect();
    body.push_str(&format!("<div class=\"watch\"><div>{}</div><ol class=\"chapters\" aria-label=\"Chapters\">", site.media.player(&t.id, &t.title)));
    for (name, at, _) in &chapters {
        body.push_str(&format!("<li><button type=\"button\" data-at=\"{at:.2}\"><time>{}</time>{}</button></li>", clock(*at), esc(name)));
    }
    // the buttons need the script of the page, which shows them
    let speeds: String = fiduwave_tour::SPEEDS.iter().map(|s| format!("<button type=\"button\" data-speed=\"{s}\">{s}x</button>")).collect();
    let speeds = if clip.is_some() {
        format!("<div class=\"speeds\" role=\"group\" aria-label=\"Speed of the film\" hidden><span>Speed</span>{speeds}</div>")
    } else {
        String::new()
    };
    body.push_str(&format!("</ol></div><div class=\"under-film\">{speeds}{}</div>", site.media.downloads(&t.id)));

    body.push_str("<div class=\"two\"><section><h2>What you learn</h2><ul class=\"ticks\">");
    for l in &t.learn {
        body.push_str(&format!("<li>{}</li>", esc(l)));
    }
    body.push_str("</ul></section>");
    let file = t.setup.iter().find(|c| c.verb == "open").map(|c| c.argument.as_str());
    let made = t.setup.iter().find(|c| c.verb == "synth").map(|c| c.argument.as_str());
    body.push_str("<section><h2>Try it yourself</h2>");
    body.push_str(&match (t.terminal, file, made) {
        (true, ..) => "<p>Open a terminal in the folder of the program. The sample recordings are in <code>sample-data</code>.</p>".to_string(),
        (_, Some(f), _) => format!(
            "<p>Open <code>{}</code>, which comes with the program, or let the program show the tutorial: <em>Tutorials</em>, then <em>{}</em>.</p>",
            esc(f),
            esc(&t.title)
        ),
        (_, _, Some(k)) => format!(
            "<p>Make a test signal of the kind <em>{}</em>, or let the program show the tutorial: <em>Tutorials</em>, then <em>{}</em>.</p>",
            esc(k),
            esc(&t.title)
        ),
        _ => format!("<p>The program shows this tutorial in your own window: <em>Tutorials</em>, then <em>{}</em>.</p>", esc(&t.title)),
    });
    body.push_str("</section></div><section class=\"steps\"><h2>Step by step</h2>");
    for (name, _, captions) in &chapters {
        body.push_str(&format!("<h3>{}</h3>", esc(name)));
        for (at, text, notes) in captions {
            body.push_str(&format!("<p data-from=\"{at:.2}\">{}</p>", inline(text)));
            for n in notes {
                body.push_str(&format!("<p class=\"note\">{}</p>", inline(n)));
            }
        }
    }
    let commands: Vec<String> =
        t.steps.iter().filter_map(|s| if let fiduwave_tour::Action::Run(c) = &s.action { Some(c.clone()) } else { None }).collect();
    if !commands.is_empty() {
        body.push_str(&format!("<h3>All commands</h3>{}", crate::markdown::code_block(&commands.join("\n"), "powershell")));
    }
    body.push_str("</section>");
    if !t.blocks.is_empty() {
        body.push_str("<section><h2>Blocks of this topic</h2><p class=\"chips\">");
        for b in &t.blocks {
            body.push_str(&crate::blocks::link(b));
        }
        body.push_str("</p></section>");
    }
    body.push_str("<nav class=\"beside\" aria-label=\"Next and previous\">");
    if let Some(b) = before {
        body.push_str(&format!("<a href=\"~/tutorials/{}.html\"><small>Before</small>{}</a>", b.id, esc(&b.title)));
    }
    if let Some(n) = after {
        body.push_str(&format!("<a class=\"next\" href=\"~/tutorials/{}.html\"><small>Next</small>{}</a>", n.id, esc(&n.title)));
    }
    body.push_str("</nav>");
    Page { path: format!("tutorials/{}.html", t.id), title: t.title.clone(), description: t.summary.clone(), section: "Tutorials", body }
}
