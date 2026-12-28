//! Rules, templates, file formats, the command line, and the pages that come from documents.

use crate::Site;
use crate::html::{Page, esc};
use crate::markdown::{self, code_block};
use anyhow::{Context, Result, bail};
use fiduwave_help::HelpRegistry;
use fiduwave_pipeline::{Pipeline, registry, templates::TEMPLATES};
use fiduwave_rules::library::RULES;
use fiduwave_rules::{CitationStatus, Severity};
use std::path::Path;
use std::process::Command;

pub fn pages(site: &mut Site, cli: &Path) -> Result<()> {
    rules(site)?;
    templates(site)?;
    formats(site);
    command_line(site, cli)?;
    document(site, "docs/GET-STARTED.md", "get-started.html", "Get started", "Install Fiduwave, open the first recording and get a first result.")?;
    document(
        site,
        "docs/USER-GUIDE.md",
        "guide.html",
        "Guide",
        "How to work with Fiduwave: the window, pipelines, trust, scripts, figures and reports.",
    )?;
    document(
        site,
        "docs/VALIDATION.md",
        "validation.html",
        "",
        "What was compared with what: SciPy, annotated recordings and signals with a known answer.",
    )?;
    document(site, "docs/LIMITS.md", "limits.html", "", "What Fiduwave cannot do, and what has not been tested.")?;
    licence(site)
}

/// The groups of rules by the first letters of their name.
const FAMILIES: &[(&str, &str, &str)] = &[
    ("GEN", "Every signal", "Sampling, filters, spectra and statistics."),
    ("EEG", "Brain waves (EEG)", "Referencing, ICA, rhythms, averages and connectivity."),
    ("SPK", "Nerve cells", "Spikes, their sorting and fast oscillations."),
    ("EYE", "Eyes", "Jumps of the eyes, blinks and the pupil."),
    ("EMG", "Muscle (EMG)", "Sampling, envelopes and comparisons between people."),
    ("MOT", "Movement", "Steps, tremor, balance and jumps."),
    ("ECG", "ECG and heart rate variability", "What a heartbeat can and cannot tell."),
    ("BPR", "Blood pressure and flow", "Pressure waves, the baroreflex, cuffs and impedance."),
    ("PCG", "Heart sounds", "When the sounds hardly stand out."),
    ("RSP", "Breathing", "Rates that a detector cannot see, litres, lung function and oxygen."),
    ("SLP", "Sleep and daily rhythm", "Stages, movement counts and rhythms of days."),
    ("EDA", "Skin conductance (EDA)", "The shape of a skin response."),
    ("GLU", "Glucose and stomach", "How long to measure, and in which unit."),
    ("AUD", "Sound", "Voice and lungs."),
    ("NIR", "fNIRS", "Wavelengths and contact with the skin."),
    ("MRI", "MRI and fMRI", "Volumes, bands and connectivity."),
    (
        "ML",
        "Machine learning",
        "The same person in training and test, and other traps. They belong to the Rust library; the program has no window for training models yet.",
    ),
];

fn rules(site: &mut Site) -> Result<()> {
    let help = HelpRegistry::builtin();
    let blocks = registry();
    let count = |s: Severity| RULES.iter().filter(|r| r.severity == s).count();
    let mut body = format!(
        "<h1>The rules</h1><p class=\"lead\">{} rules read every pipeline before and after it runs. {} of them stop an analysis that cannot be right, {} warn, and {} leave a note.</p><p>A rule that stops a run can be overruled in the Findings pane. The reason you type is written on the trust card, in the report and in the methods text. The tutorial <a href=\"~/tutorials/trust-rules.html\">When the program says no</a> shows how.</p><p>Every rule names its source. <em>Checked</em> means that the source is a theorem, or that the statement was compared with it. <em>To be checked</em> means that the rule follows common practice and the named work, but nobody has compared the wording with the original yet.</p>{}<nav class=\"jump\" aria-label=\"Families\">",
        RULES.len(),
        count(Severity::Block),
        count(Severity::Warn),
        count(Severity::Note),
        crate::tutorials::filter_box("Find a rule: cutoff, ectopic, ICA ...", "rules"),
    );
    for (key, name, _) in FAMILIES {
        body.push_str(&format!("<a href=\"#{}\">{}</a>", key.to_lowercase(), esc(name)));
    }
    body.push_str("</nav>");
    for (key, name, about) in FAMILIES {
        let list: Vec<_> = RULES.iter().filter(|r| r.id.split('-').next() == Some(key)).collect();
        body.push_str(&format!(
            "<section class=\"group\" id=\"{}\"><h2>{} <small>{}</small></h2><p>{}</p>",
            key.to_lowercase(),
            esc(name),
            list.len(),
            esc(about)
        ));
        for r in list {
            let h = help.get(&format!("rule.{}", r.id)).with_context(|| format!("no text for the rule {}", r.id))?;
            let (class, word) = match r.severity {
                Severity::Block => ("stop", "Stops the run"),
                Severity::Warn => ("warn", "Warns"),
                Severity::Note => ("note", "Notes"),
            };
            let watched: Vec<String> = blocks.iter().filter(|b| b.rules.contains(&r.id)).map(|b| crate::blocks::link(b.id)).collect();
            let source = if r.citation == "none" { "Common practice".to_string() } else { esc(r.citation) };
            let status = match r.citation_status {
                CitationStatus::Confirmed => ", checked",
                CitationStatus::ToConfirm => ", to be checked",
                CitationStatus::None => "",
            };
            body.push_str(&format!(
                "<article class=\"rule {class}\" id=\"{id}\" data-find=\"{find}\"><h3><span class=\"code\">{id}</span> {name} <span class=\"tag {class}\">{word}</span></h3><p>{what}</p><p>{why}</p>",
                id = r.id,
                find = esc(&format!("{} {} {} {} {}", r.id, h.name, h.what, h.purpose, h.keywords.join(" ")).to_lowercase()),
                name = esc(&h.name),
                what = esc(&h.what),
                why = esc(&h.purpose),
            ));
            if !watched.is_empty() {
                let (shown, more) = watched.split_at(watched.len().min(8));
                let more = if more.is_empty() {
                    String::new()
                } else {
                    format!("<details><summary>{} more</summary><p class=\"chips\">{}</p></details>", more.len(), more.join(""))
                };
                body.push_str(&format!("<p class=\"chips\">{}</p>{more}", shown.join("")));
            }
            body.push_str(&format!("<p class=\"source\">Source: {source}{status}.</p></article>"));
            site.find("Rule", &format!("{}: {}", r.id, h.name), &format!("rules.html#{}", r.id), &format!("{} {}", h.what, h.keywords.join(" ")));
        }
        body.push_str("</section>");
    }
    if let Some(r) = RULES.iter().find(|r| FAMILIES.iter().all(|(key, ..)| r.id.split('-').next() != Some(key))) {
        bail!("the rule {} belongs to no family of the page", r.id);
    }
    site.add(Page {
        path: "rules.html".into(),
        title: "The rules".into(),
        description: "Every rule that Fiduwave applies to an analysis, why it exists and where it comes from.".into(),
        section: "Rules",
        body,
    });
    Ok(())
}

fn templates(site: &mut Site) -> Result<()> {
    let mut body = format!(
        "<h1>Templates</h1><p class=\"lead\">{} ready pipelines. Open a recording, press <em>Templates</em> in the toolbar, choose one and press <em>Run</em>. Each is a small text file, so it can be changed, saved and shared.</p><p>The same names work on the command line, for example <code>fiduwave run eeg_bands recording.edf</code>. The tutorial <a href=\"~/tutorials/start-templates.html\">{}</a> shows them in the program.</p>{}",
        TEMPLATES.len(),
        esc(fiduwave_tour::tour("start-templates").map(|t| t.title.as_str()).unwrap_or("Templates")),
        crate::tutorials::filter_box("Find a template: HRV, figure, lungs ...", "templates"),
    );
    body.push_str("<nav class=\"jump\" aria-label=\"Signals\">");
    for (key, heading) in fiduwave_pipeline::templates::SIGNALS {
        body.push_str(&format!("<a href=\"#for-{key}\">{}</a>", esc(heading)));
    }
    body.push_str("</nav><section class=\"group\">");
    let mut group = "";
    for t in TEMPLATES {
        if t.signal != group {
            group = t.signal;
            let heading = fiduwave_pipeline::templates::SIGNALS.iter().find(|s| s.0 == group).map_or(group, |s| s.1);
            body.push_str(&format!("</section><section class=\"group\" id=\"for-{group}\"><h2>{}</h2>", esc(heading)));
        }
        let p = Pipeline::from_toml(t.toml).map_err(|e| anyhow::anyhow!("{}: {e}", t.id))?;
        let about = &p.pipeline.description;
        let steps: Vec<String> = p.steps.iter().map(|s| crate::blocks::link(&s.block)).collect();
        let films: Vec<String> = fiduwave_tour::tours()
            .iter()
            .filter(|f| f.setup.iter().any(|c| c.verb == "template" && c.argument == t.id))
            .map(|f| format!("<a href=\"~/tutorials/{}.html\">{}</a>", f.id, esc(&f.title)))
            .collect();
        let films = if films.is_empty() { String::new() } else { format!("<p class=\"source\">Shown in: {}</p>", films.join(", ")) };
        body.push_str(&format!(
            "<article class=\"template\" id=\"{id}\" data-find=\"{find}\"><h3>{name}</h3><p>{about}</p><p class=\"chips\">{steps}</p>{films}<details><summary>The file <code>{id}</code></summary>{code}</details></article>",
            id = t.id,
            find = esc(&format!("{} {} {about} {}", t.id, t.name, t.toml).to_lowercase()),
            name = esc(t.name),
            about = esc(about),
            steps = steps.join(""),
            code = code_block(t.toml, "toml"),
        ));
        site.find("Template", t.name, &format!("templates.html#{}", t.id), &format!("{} {about}", t.id));
    }
    body.push_str("</section>");
    site.add(Page { path: "templates.html".into(), title: "Templates".into(), description: "Ready pipelines for EEG, nerve cells, eyes, EMG, movement, ECG, blood pressure, breathing, sleep, skin, glucose, sound, fNIRS, fMRI, figures and mathematics.".into(), section: "", body });
    Ok(())
}

/// Format, example names, and what is read.
const READS: &[(&str, &[&str], &str)] = &[
    (
        "CSV and text",
        &["data.csv", "data.txt", "data.tsv"],
        "Separator, decimal comma, encoding, lines above the numbers, names, a row of units and the time column are found by themselves. Clock times and dates count as time. Gaps in the time are kept as gaps, and columns of words become events. A file <code>data_events.tsv</code> beside it brings events too.",
    ),
    (
        "Text files of devices",
        &["data.txt", "data.csv"],
        "AcqKnowledge, LabChart, OpenSignals, OpenBCI, Shimmer, Polar and Empatica E4 write the sampling rate, the names and the units into the file itself; they are used.",
    ),
    (
        "Excel and OpenDocument",
        &["data.xlsx", "data.xlsm", "data.xlsb", "data.xls", "data.ods"],
        "One channel for each column of numbers, with the same search for names, units and time. The first sheet, unless you choose another one.",
    ),
    (
        "MATLAB",
        &["data.mat"],
        "Versions 5, 6 and 7: matrices of numbers, text and structures one level deep. Version 7.3 is a different format (HDF5) and is refused with a message; save it with <code>-v7</code>. The sampling rate comes from a variable such as <code>fs</code> or from a vector of times.",
    ),
    (
        "EEGLAB",
        &["eeg.set"],
        "Channels with their names, the events and the rate, with the samples in the same file or in the <code>.fdt</code> file beside it.",
    ),
    (
        "WFDB (PhysioNet)",
        &["100.hea"],
        "Header, signals (formats 16, 24, 32, 61, 80, 212) and annotations such as <code>.atr</code>, which become events.",
    ),
    (
        "EDF, EDF+ and BDF",
        &["night.edf", "night.bdf"],
        "All signals with their own sampling rates, filters named in the file, and the annotations of EDF+.",
    ),
    ("BrainVision", &["eeg.vhdr"], "Header, data (<code>.eeg</code>) and markers (<code>.vmrk</code>)."),
    ("WAV", &["lungs.wav"], "8, 16, 24 and 32 bit, and floating point."),
    (
        "NIfTI (MRI)",
        &["bold.nii", "bold.nii.gz"],
        "A series of volumes becomes the time courses of regions, found without an atlas, with a picture of the middle slice.",
    ),
    ("NumPy", &["data.npy"], "One or two dimensions. The file holds no sampling rate, so the program asks for it."),
    (
        "Raw numbers",
        &["data.bin", "data.raw"],
        "You choose the type of number, the channels, the byte order and the start in a window that shows the signal while you choose.",
    ),
    ("Fiduwave JSON", &["data.json"], "Everything about a recording in one readable file: channels, units, events, gaps and context."),
];

const WRITES: &[(&str, &str)] = &[
    (
        "Report",
        "A folder with <code>report.md</code>, the methods text, the trust card, the pipeline, every number as JSON with checksums and versions, and a Python script that repeats the analysis.",
    ),
    ("Figures", "SVG for papers, sized in millimetres, and PNG."),
    ("Pipelines", "A small TOML file that a person can read and a version control system can compare."),
    ("Python", "A script with NumPy and SciPy. Steps without an equivalent there are written as comments with their settings."),
    ("Tables", "<code>batch-summary.csv</code> after a batch run. Every table of numbers can be copied into a spreadsheet."),
    ("Recordings", "CSV, WAV and Fiduwave JSON."),
    (
        "From scripts",
        "<code>save</code> (MAT version 5), <code>writematrix</code>, <code>audiowrite</code>, <code>saveas</code>, <code>exportgraphics</code> and <code>fprintf</code>.",
    ),
];

fn formats(site: &mut Site) {
    let mut body = String::from(
        "<h1>File formats</h1><p class=\"lead\">What can be opened and what is written. Your original file is only ever read: its checksum is stored with every result, so a change would be noticed.</p><h2 id=\"open\">Open</h2><div class=\"wide\"><table><thead><tr><th>Format</th><th>Files</th><th>What is read</th></tr></thead>",
    );
    for (name, files, about) in READS {
        let mut endings: Vec<String> = files.iter().filter_map(|f| f.split_once('.')).map(|(_, e)| format!("<code>.{e}</code>")).collect();
        match *name {
            "WFDB (PhysioNet)" => endings.extend(["<code>.dat</code>".into(), "<code>.atr</code>".into()]),
            "EEGLAB" => endings.push("<code>.fdt</code>".into()),
            _ => {}
        }
        body.push_str(&format!("<tr><td><strong>{}</strong></td><td>{}</td><td>{about}</td></tr>", esc(name), endings.join(" ")));
    }
    body.push_str("</table></div><p>When a file does not say how fast it was sampled, a window opens and asks. It also lets you choose the names, the kinds and the units of the channels, the time column, and the sheet. The same settings are used for the other files of a batch run. Two tutorials belong to this page: <a href=\"~/tutorials/import-files.html\">Open any file</a> and <a href=\"~/tutorials/import-settings.html\">When a file does not say everything</a>.</p><p>Not read yet: HDF5, SNIRF, XDF, FIF, C3D, Parquet, DICOM, and the closed formats of device makers, such as <code>.acq</code> and <code>.adicht</code>. The program then says how to save the recording in a form that it can read.</p><h2 id=\"write\">Write</h2><div class=\"wide\"><table>");
    for (name, about) in WRITES {
        body.push_str(&format!("<tr><td><strong>{}</strong></td><td>{about}</td></tr>", esc(name)));
    }
    body.push_str("</table></div>");
    for (name, files, about) in READS {
        site.find("Format", name, "formats.html#open", &format!("open import file {} {about}", files.join(" ")));
    }
    site.add(Page {
        path: "formats.html".into(),
        title: "File formats".into(),
        description: "The files that Fiduwave opens and writes.".into(),
        section: "",
        body,
    });
}

/// The help of the program itself, so that the page cannot differ from it.
fn command_line(site: &mut Site, cli: &Path) -> Result<()> {
    let help_of = |arguments: &[&str]| -> Result<String> {
        let out = Command::new(cli).args(arguments).output().with_context(|| format!("cannot start {}", cli.display()))?;
        if !out.status.success() {
            bail!("{} {} failed", cli.display(), arguments.join(" "));
        }
        Ok(String::from_utf8(out.stdout)?.replace("\r\n", "\n").replace("fiduwave.exe", "fiduwave").trim().to_string())
    };
    let overview = help_of(&["--help"])?;
    let commands: Vec<(String, String)> = overview
        .lines()
        .skip_while(|l| l.trim() != "Commands:")
        .skip(1)
        .take_while(|l| !l.trim().is_empty())
        .filter_map(|l| l.trim().split_once(' ').map(|(name, about)| (name.to_string(), about.trim().to_string())))
        .filter(|(name, _)| name != "help")
        .collect();
    if commands.len() < 5 {
        bail!("the help of {} was not understood", cli.display());
    }
    let mut body = format!(
        "<h1>Command line</h1><p class=\"lead\">Everything that runs in the window also runs without it: for many recordings, on a server, or from your own scripts.</p>{}",
        site.media.player("cli-first", "The command line in use")
    );
    body.push_str("<p>Three tutorials belong to this page: <a href=\"~/tutorials/cli-first.html\">first steps</a>, <a href=\"~/tutorials/cli-batch.html\">batch runs</a> and <a href=\"~/tutorials/cli-scripts.html\">scripts</a>.</p><div class=\"wide\"><table><thead><tr><th>Command</th><th>What it does</th></tr></thead>");
    for (name, about) in &commands {
        body.push_str(&format!("<tr><td><a href=\"#{0}\"><code>{0}</code></a></td><td>{1}</td></tr>", esc(name), esc(about)));
        site.find("Command", &format!("fiduwave {name}"), &format!("command-line.html#{name}"), about);
    }
    body.push_str("</table></div>");
    for (name, about) in &commands {
        let text = help_of(&[name, "--help"])?;
        // the first paragraph repeats the sentence of the table
        let rest = text.split_once("\n\n").map(|(_, rest)| rest).unwrap_or(&text);
        body.push_str(&format!(
            "<h2 id=\"{0}\"><code>{0}</code></h2><p>{1}.</p>{2}",
            esc(name),
            esc(about.trim_end_matches('.')),
            code_block(rest, "")
        ));
    }
    site.add(Page {
        path: "command-line.html".into(),
        title: "Command line".into(),
        description: "Every command of the program fiduwave with its options.".into(),
        section: "",
        body,
    });
    Ok(())
}

/// A document of the repository as a page with its table of contents.
fn document(site: &mut Site, source: &str, path: &str, section: &'static str, description: &str) -> Result<()> {
    let text = std::fs::read_to_string(source).with_context(|| source.to_string())?;
    let (html, headings) = markdown::html(&text);
    let title = text.lines().find_map(|l| l.strip_prefix("# ")).unwrap_or(path).to_string();
    let contents: String = headings.iter().map(|(id, name)| format!("<li><a href=\"#{id}\">{}</a></li>", esc(name))).collect();
    let html = films(site, &html);
    let body = format!(
        "<div class=\"document\"><aside><nav aria-label=\"On this page\"><strong>On this page</strong><ul>{contents}</ul></nav></aside><article>{html}</article></div>"
    );
    for (id, name) in &headings {
        site.find("Page", &format!("{title}: {name}"), &format!("{path}#{id}"), "");
    }
    site.add(Page { path: path.into(), title, description: description.into(), section, body });
    Ok(())
}

/// A paragraph `{film: ID | what it shows}` in a document becomes the film.
fn films(site: &Site, html: &str) -> String {
    let mut out = String::new();
    let mut rest = html;
    while let Some((before, after)) = rest.split_once("<p>{film: ") {
        let Some((inside, tail)) = after.split_once("}</p>") else { break };
        let (id, what) = inside.split_once(" | ").unwrap_or((inside, ""));
        out.push_str(before);
        out.push_str(&site.media.looped(id.trim(), what.trim()));
        rest = tail;
    }
    out + rest
}

fn licence(site: &mut Site) -> Result<()> {
    let licence = std::fs::read_to_string("LICENSE").context("LICENSE")?;
    let notices = std::fs::read_to_string("THIRD-PARTY-NOTICES.md").context("THIRD-PARTY-NOTICES.md")?;
    let (html, headings) = markdown::html(&notices.lines().skip_while(|l| l.starts_with("# ")).collect::<Vec<_>>().join("\n"));
    let mut body = format!(
        "<h1>Licence</h1><p class=\"lead\">Fiduwave is free software under the MIT licence. You may use, change, share and sell it, also as a part of your own product, as long as the text below stays with it.</p><pre class=\"plain\">{}</pre><h2 id=\"others\">Work of others</h2><p>The program contains packages, fonts and data of other people. Their licences allow this, and they are listed here.</p><nav class=\"jump\" aria-label=\"Parts\">",
        esc(licence.trim())
    );
    for (id, name) in &headings {
        body.push_str(&format!("<a href=\"#{id}\">{}</a>", esc(name)));
    }
    body.push_str(&format!("</nav><div class=\"notices\">{html}</div>"));
    site.find("Page", "Licence", "licence.html", "MIT free open source copyright");
    site.add(Page {
        path: "licence.html".into(),
        title: "Licence".into(),
        description: "Fiduwave is free software under the MIT licence.".into(),
        section: "",
        body,
    });
    Ok(())
}

#[cfg(test)]
mod tests {
    use super::*;
    use fiduwave_io::Format;

    #[test]
    fn every_named_file_is_recognised_and_every_format_is_named() {
        let mut found: Vec<Format> = Vec::new();
        for (name, files, _) in READS {
            for f in *files {
                let format = Format::detect(Path::new(f)).unwrap_or_else(|| panic!("{name}: {f} is not recognised"));
                if !found.contains(&format) {
                    found.push(format);
                }
            }
        }
        for all in [
            Format::Csv,
            Format::Wfdb,
            Format::Edf,
            Format::Npy,
            Format::FiduwaveJson,
            Format::Wav,
            Format::Nifti,
            Format::BrainVision,
            Format::Xlsx,
            Format::Mat,
            Format::Raw,
        ] {
            assert!(found.contains(&all), "{all:?}");
        }
    }
}
