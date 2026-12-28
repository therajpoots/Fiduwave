//! The reference of the script language. Every example is run while the site is written, so the
//! results on the page are what the program really answers.

use crate::Site;
use crate::html::{Page, esc, slug};
use crate::markdown::code_block;
use fiduwave_mlang::builtins::Builtin;
use fiduwave_mlang::{Interp, builtins};
use fiduwave_pipeline::script_figures::figure_from_doc;
use rayon::prelude::*;
use std::path::Path;

/// The groups in the order of the page, with a sentence for each.
const GROUPS: &[(&str, &str)] = &[
    ("constants", "Numbers with a name, and the limits of numbers."),
    ("math", "Elementary functions, rounding, divisors, bits and complex numbers."),
    ("arrays", "Make, join, turn and measure matrices."),
    ("reductions", "Sums, means, running values and extremes along a dimension."),
    ("search", "Find, sort, compare and look up."),
    ("linear algebra", "Solve, decompose and measure matrices."),
    ("types", "Kinds of values and how to change them."),
    ("cells", "Cells, structures and functions that work on them."),
    ("text", "Read, write, search and change text."),
    ("filters", "Design, apply and analyse filters."),
    ("signal", "Peaks, resampling, envelopes, convolution and measurements."),
    ("spectra", "Fourier transforms, power spectra and time-frequency maps."),
    ("windows", "Windows for spectra and filters."),
    ("waveforms", "Test signals."),
    ("wavelets", "Wavelets, and other ways to take a signal apart."),
    ("statistics", "Describe data, find outliers and fill gaps."),
    ("tests", "Is a difference real?"),
    ("distributions", "Densities, probabilities, quantiles and random numbers."),
    ("regression", "Fit models, group data and measure agreement."),
    ("optimisation", "Find minima, roots, integrals and solutions of differential equations."),
    ("graphics", "Lines, bars, images, surfaces and how they look."),
    ("environment", "Variables, errors, timing and help."),
    ("files", "Read and write data, text and sound."),
];

/// Examples whose answer depends on the day, the computer or the folder: shown without a result.
const CHANGES: &[&str] = &[
    "now",
    "date",
    "clock",
    "datestr",
    "cputime",
    "toc",
    "tic",
    "computer",
    "version",
    "ver",
    "pwd",
    "ls",
    "dir",
    "tempdir",
    "tempname",
    "builtin_count",
];

struct Answer {
    text: String,
    figure: Option<String>,
}

/// Run an example in an empty folder.
fn answer(b: &Builtin, code: &str, folder: &Path) -> Answer {
    let folder = folder.join(slug(b.name));
    let _ = std::fs::create_dir_all(&folder);
    let mut interp = Interp::new();
    interp.script_dir = Some(folder);
    interp.set_time_limit(60.0);
    let result = interp.run(code);
    let mut text = interp.take_output();
    if let Err(e) = result {
        text.push_str(&format!("Error: {}", e.message));
    }
    // one empty line between answers is enough on a page
    let mut lines: Vec<&str> = Vec::new();
    for l in text.trim_matches('\n').lines() {
        if !(l.trim().is_empty() && lines.last().is_none_or(|p| p.trim().is_empty())) {
            lines.push(l.trim_end());
        }
    }
    const MOST: usize = 24;
    let cut = lines.len() > MOST;
    lines.truncate(MOST);
    let mut text = lines.join("\n").trim_end().to_string();
    if cut {
        text.push_str("\n...");
    }
    let figure =
        interp.plots.figures.iter().rev().find(|f| f.axes.iter().any(|a| !a.series.is_empty() || a.image.is_some() || a.surface.is_some())).map(
            |f| {
                let mut figure = figure_from_doc(f);
                figure.props.width_mm = 120.0;
                figure.props.height_mm = 76.0;
                fiduwave_provenance::figure_svg(&figure, true)
            },
        );
    Answer { text, figure }
}

pub fn pages(site: &mut Site) -> anyhow::Result<()> {
    let all = builtins::all();
    let folder = std::env::temp_dir().join(format!("fiduwave-site-{}", std::process::id()));
    std::fs::create_dir_all(&folder)?;
    let answers: Vec<Answer> = all.par_iter().map(|b| answer(b, builtins::example(b.name).unwrap_or(""), &folder)).collect();
    let _ = std::fs::remove_dir_all(&folder);

    let mut body = format!(
        "<h1>Functions of the script language</h1><p class=\"lead\">{} functions with the names and arguments known from MATLAB. The interpreter was written for this program from public documentation. Every example on these pages was run when the site was made, and its answer is shown.</p><p>Every one of the {} <a href=\"~/blocks/index.html\">processing blocks</a> can be called in a script as well. New to it? Watch <a href=\"~/tutorials/matlab-command-window.html\">The command window</a>.</p>{}",
        all.len(),
        fiduwave_pipeline::registry().len(),
        crate::tutorials::filter_box("Find a function: fft, butter, mean ...", "functions"),
    );
    for (group, about) in GROUPS {
        let members: Vec<&&Builtin> = all.iter().filter(|b| b.category == *group).collect();
        body.push_str(&format!(
            "<section class=\"group\" id=\"{0}\"><h2><a href=\"~/functions/{0}.html\">{1}</a> <small>{2}</small></h2><p>{3}</p><p class=\"names\">",
            slug(group),
            title(group),
            members.len(),
            esc(about)
        ));
        for b in &members {
            body.push_str(&format!(
                "<a href=\"~/functions/{}.html#{}\" title=\"{}\" data-find=\"{}\">{}</a>",
                slug(group),
                anchor(b.name),
                esc(b.help),
                esc(&format!("{} {}", b.name, b.help).to_lowercase()),
                esc(b.name)
            ));
        }
        body.push_str("</p></section>");
    }
    site.add(Page {
        path: "functions/index.html".into(),
        title: "Functions".into(),
        description: "Every function of the MATLAB-like script language of Fiduwave, with an example and its answer.".into(),
        section: "Functions",
        body,
    });

    for (group, about) in GROUPS {
        let members: Vec<(usize, &&Builtin)> = all.iter().enumerate().filter(|(_, b)| b.category == *group).collect();
        let mut body = format!(
            "<nav class=\"crumbs\"><a href=\"~/functions/index.html\">Functions</a></nav><h1>{}</h1><p class=\"lead\">{}</p><nav class=\"names\" aria-label=\"Functions\">",
            title(group),
            esc(about)
        );
        for (_, b) in &members {
            body.push_str(&format!("<a href=\"#{}\">{}</a>", anchor(b.name), esc(b.name)));
        }
        body.push_str("</nav>");
        for (i, b) in &members {
            let a = &answers[*i];
            body.push_str(&format!(
                "<article class=\"function\" id=\"{}\"><h2><code>{}</code></h2><p>{}</p><p class=\"calls\">",
                anchor(b.name),
                esc(b.name),
                esc(b.help)
            ));
            body.push_str(&format!("<code>{}</code></p>", esc(b.signature)));
            if let Some(code) = builtins::example(b.name) {
                body.push_str(&code_block(&one_per_line(code), "matlab"));
            }
            let shown = !CHANGES.contains(&b.name);
            if shown && !a.text.is_empty() {
                body.push_str(&format!("<pre class=\"answer\"><samp>{}</samp></pre>", esc(&a.text)));
            }
            if let Some(svg) = a.figure.as_ref().filter(|_| shown) {
                let file = format!("assets/figures/{}.svg", anchor(b.name));
                body.push_str(&format!(
                    "<img class=\"figure\" src=\"~/{file}\" alt=\"The figure that this example draws\" width=\"454\" height=\"287\" loading=\"lazy\">"
                ));
                site.file(&file, svg.clone().into_bytes());
            }
            body.push_str("</article>");
            site.find("Function", b.name, &format!("functions/{}.html#{}", slug(group), anchor(b.name)), b.help);
        }
        site.add(Page {
            path: format!("functions/{}.html", slug(group)),
            title: format!("Functions: {group}"),
            description: about.to_string(),
            section: "Functions",
            body,
        });
    }
    // a new group must not disappear from the site
    if let Some(b) = all.iter().find(|b| GROUPS.iter().all(|(g, _)| *g != b.category)) {
        anyhow::bail!("the group '{}' of the function {} has no page", b.category, b.name);
    }
    Ok(())
}

/// Breaks a line of code behind the semicolons between statements, not behind those of a matrix.
fn one_per_line(code: &str) -> String {
    let mut out = String::new();
    let (mut depth, mut quoted, mut before) = (0i32, false, ' ');
    let mut rest = code.chars().peekable();
    while let Some(c) = rest.next() {
        match c {
            // behind a name, a number or a bracket the mark turns a matrix, elsewhere it opens a text
            '\'' if quoted => quoted = false,
            '\'' if !(before.is_alphanumeric() || matches!(before, ')' | ']' | '}' | '\'' | '.' | '_')) => quoted = true,
            '(' | '[' | '{' if !quoted => depth += 1,
            ')' | ']' | '}' if !quoted => depth -= 1,
            _ => {}
        }
        out.push(c);
        if c == ';' && depth == 0 && !quoted && rest.peek() == Some(&' ') {
            rest.next();
            out.push('\n');
        }
        before = c;
    }
    out
}

fn title(group: &str) -> String {
    let mut c = group.chars();
    c.next().map(|f| f.to_uppercase().collect::<String>() + c.as_str()).unwrap_or_default()
}

/// Names that differ only in case (`NaN` and `nan`) need different places on the page.
fn anchor(name: &str) -> String {
    let capitals = name.chars().filter(|c| c.is_ascii_uppercase()).count();
    if capitals > 0 { format!("{}-{capitals}", name.to_lowercase()) } else { name.to_string() }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn statements_get_lines_of_their_own() {
        assert_eq!(one_per_line("a = [1 2; 3 4]; b = a'; c = 'x; y'; d"), "a = [1 2; 3 4];\nb = a';\nc = 'x; y';\nd");
    }

    #[test]
    fn every_group_has_a_page() {
        for b in builtins::all() {
            assert!(GROUPS.iter().any(|(g, _)| *g == b.category), "{}: {}", b.name, b.category);
        }
        for name in CHANGES {
            assert!(builtins::lookup(name).is_some(), "{name}");
        }
    }
}
