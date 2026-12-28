//! The first page.

use crate::Site;
use crate::html::{Page, esc};
use fiduwave_pipeline::templates::TEMPLATES;
use fiduwave_tour::tours;

/// Heading, text, link and its words, and the film beside them.
const ROWS: &[(&str, &str, &str, &str, &str)] = &[
    (
        "Build an analysis from blocks",
        "Every step is a block with one input and one output. Drag it from the library, connect it, and double-click it for all its settings. A small text file keeps the whole pipeline, so it can be repeated, compared and shared.",
        "tutorials/start-build-pipeline.html",
        "Build your own pipeline",
        "home-nodes",
    ),
    (
        "Know when a number is not to be trusted",
        "Rules read the pipeline before it runs and stop what cannot be right, such as a low-frequency power from one minute of heartbeats. Afterwards the program repeats the analysis with other reasonable settings and shows how far the answer moves.",
        "tutorials/trust-card.html",
        "The trust card",
        "home-trust",
    ),
    (
        "Type commands when that is faster",
        "The command window understands the MATLAB language: matrices, functions, scripts and figures. The recording is already there as x, fs and t. A script can also be one step of a pipeline.",
        "tutorials/matlab-command-window.html",
        "The command window",
        "home-script",
    ),
    (
        "See a result from every side",
        "Timeline, spectrum, heat map, Poincar\u{e9} plot, poles and zeros, curves, tables, surfaces: each result opens in the view that suits it. Figures with subplots leave the program as SVG in the size of the journal.",
        "tutorials/workspace-views.html",
        "Views of a result",
        "home-views",
    ),
];

/// The signals of the body with their tutorials: the group and what can be done with it.
const BODY: &[(&str, &str)] = &[
    ("Brain", "EEG at rest and after a stimulus, imagined movement, single nerve cells, blood oxygen, fMRI and pictures of the head."),
    ("Eyes", "Jumps, rests and blinks from electrodes or a tracker, and the size of the pupil."),
    ("Muscles and movement", "Contractions, fatigue, needle EMG, reflexes, walking, tremor, balance and jumps."),
    ("Heart and blood", "Heartbeats and their rhythm, pulse waves, blood pressure and its reflex, the blood of every beat, and heart sounds."),
    ("Breath and voice", "Breathing, lung function, CO2, oxygen at night, lung sounds and the voice."),
    ("Sleep, skin and metabolism", "A night of sleep, a week on the wrist, skin conductance, glucose, the stomach, and many sensors at once."),
];

pub fn page(site: &mut Site) {
    let blocks = fiduwave_pipeline::registry().len();
    let functions = fiduwave_mlang::builtins::all().len();
    let rules = fiduwave_rules::library::RULES.len();
    let numbers = [
        (blocks, "processing blocks", "blocks/index.html"),
        (functions, "script functions", "functions/index.html"),
        (rules, "rules that check your work", "rules.html"),
        (TEMPLATES.len(), "ready pipelines", "templates.html"),
        (tours().len(), "filmed tutorials", "tutorials/index.html"),
    ];

    let mut body = format!(
        "<section class=\"hero\"><div><h1>Signals you can trust</h1><p class=\"lead\">Fiduwave opens, cleans, analyses and reports biomedical signals from many sources: brain, eyes, muscles, movement, heart, breath, voice, sleep, skin and metabolism. It also tells you when a result should not be trusted.</p><p><a class=\"button\" href=\"~/download/fiduwave-0.1.0-windows-x64.zip\" download>Download for Windows x64</a> <a class=\"button plain\" href=\"~/get-started.html\">Get started</a> <a class=\"button plain\" href=\"~/tutorials/index.html\">Watch the tutorials</a></p><p class=\"small\">Free and open under the MIT licence. Works without a network, an account or Python.</p></div>{}</section>",
        site.media.looped(
            "home-hero",
            "Brain, muscles, blood pressure and a night of sleep, each with its own pipeline, and a test whether the number can be believed"
        )
    );
    body.push_str("<section class=\"numbers\" aria-label=\"In numbers\">");
    for (n, what, to) in numbers {
        body.push_str(&format!("<a href=\"~/{to}\"><strong>{n}</strong><span>{what}</span></a>"));
    }
    body.push_str("</section>");

    for (k, (title, text, to, link, film)) in ROWS.iter().enumerate() {
        let side = if k % 2 == 0 { "" } else { " turned" };
        body.push_str(&format!(
            "<section class=\"row{side}\"><div><h2>{}</h2><p>{}</p><p><a class=\"more\" href=\"~/{to}\">{}</a></p></div>{}</section>",
            esc(title),
            esc(text),
            esc(link),
            site.media.looped(film, title)
        ));
    }

    body.push_str("<section class=\"group\"><h2>Every signal of the body</h2><p>Each film shows a complete analysis, from the raw signal to numbers with their meaning. Many use recordings of real people from public databases, which come with the program.</p><nav class=\"jump\" aria-label=\"Signals\">");
    for (group, _) in BODY {
        body.push_str(&format!("<a href=\"#{}\">{}</a>", crate::html::slug(group), esc(group)));
    }
    body.push_str("</nav></section>");
    for (group, about) in BODY {
        body.push_str(&format!(
            "<section class=\"group\" id=\"{}\"><h2>{}</h2><p>{}</p><div class=\"cards small\">",
            crate::html::slug(group),
            esc(group),
            esc(about)
        ));
        for t in tours().iter().filter(|t| t.group == *group) {
            body.push_str(&crate::tutorials::card(site, t));
        }
        body.push_str("</div></section>");
    }

    body.push_str("<section class=\"group\"><h2>The mathematics behind it</h2><p>Spectra, wavelets, filters, statistics, control systems and calculus, each with its picture and its limits.</p><div class=\"cards small\">");
    for t in tours().iter().filter(|t| t.group == "Mathematics").take(8) {
        body.push_str(&crate::tutorials::card(site, t));
    }
    body.push_str("</div><p><a class=\"more\" href=\"~/tutorials/index.html#mathematics\">All of mathematics</a></p></section>");

    body.push_str("<section class=\"facts\"><h2>Made to be checked</h2><div class=\"three\">");
    for (title, text, to, link) in [
        (
            "Compared with references",
            "Filters, spectra and statistics agree with SciPy within stated limits, and results on real recordings were held against what their authors, other sensors or experts say: heartbeats, breaths, blood pressure, heart sounds and more.",
            "validation.html",
            "What was compared",
        ),
        (
            "Every number has a history",
            "A report holds the steps, settings, versions and checksums, a methods text, and a Python script that repeats the analysis elsewhere.",
            "tutorials/share-report.html",
            "A report with one click",
        ),
        (
            "Honest about its limits",
            "What is missing and what was never tested is written down. It is meant for research and teaching and is not a medical device.",
            "limits.html",
            "The limits",
        ),
    ] {
        body.push_str(&format!("<div><h3>{title}</h3><p>{text}</p><p><a class=\"more\" href=\"~/{to}\">{link}</a></p></div>"));
    }
    body.push_str("</div></section>");
    site.find("Page", "Start page", "index.html", "home fiduwave biomedical signal processing");
    site.add(Page {
        path: "index.html".into(),
        title: "biomedical signals you can trust".into(),
        description: "A free, offline program to clean, analyse and report EEG, EMG, ECG, blood pressure, breathing, eye, movement, sleep, glucose, sound, fNIRS, MRI and other biomedical signals. It tells you when a result should not be trusted.".into(),
        section: "",
        body,
    });
}
