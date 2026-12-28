//! Writes `THIRD-PARTY-NOTICES.md`: every package inside the program with its licence and copyright.

use anyhow::{Context, Result, bail};
use serde_json::Value;
use std::collections::{BTreeMap, BTreeSet};
use std::path::{Path, PathBuf};
use std::process::Command;

/// Licences that allow use inside an MIT-licensed program, the simplest obligations first.
const ALLOWED: &[(&str, &str)] = &[
    ("MIT", "MIT licence"),
    ("0BSD", "Zero-Clause BSD licence"),
    ("Unlicense", "The Unlicense"),
    ("CC0-1.0", "Creative Commons Zero 1.0"),
    ("BSL-1.0", "Boost Software Licence 1.0"),
    ("Zlib", "zlib licence"),
    ("ISC", "ISC licence"),
    ("BSD-2-Clause", "BSD 2-Clause licence"),
    ("BSD-3-Clause", "BSD 3-Clause licence"),
    ("Apache-2.0", "Apache licence 2.0"),
    ("Unicode-3.0", "Unicode licence 3.0"),
    ("OFL-1.1", "SIL Open Font Licence 1.1"),
    ("Ubuntu-font-1.0", "Ubuntu Font Licence 1.0"),
];

struct Package {
    name: String,
    version: String,
    expression: String,
    authors: Vec<String>,
    folder: PathBuf,
}

/// One way to satisfy a licence expression: the positions in `ALLOWED` that apply together.
type Choice = BTreeSet<usize>;

/// Reads `A OR (B AND C)`; the older form `A/B` means OR. Returns the simplest allowed choice.
fn choose(expression: &str) -> Option<Choice> {
    let spaced = expression.replace('/', " OR ").replace('(', " ( ").replace(')', " ) ");
    let words: Vec<&str> = spaced.split_whitespace().collect();
    let mut at = 0;
    let choice = either(&words, &mut at);
    (at == words.len()).then_some(choice).flatten()
}

fn either(words: &[&str], at: &mut usize) -> Option<Choice> {
    let mut ways = vec![both(words, at)];
    while words.get(*at) == Some(&"OR") {
        *at += 1;
        ways.push(both(words, at));
    }
    ways.into_iter().flatten().min_by_key(|way| (way.len(), way.iter().sum::<usize>()))
}

fn both(words: &[&str], at: &mut usize) -> Option<Choice> {
    let mut all = one(words, at);
    while words.get(*at) == Some(&"AND") {
        *at += 1;
        let next = one(words, at);
        all = all.zip(next).map(|(a, b)| a.union(&b).copied().collect());
    }
    all
}

fn one(words: &[&str], at: &mut usize) -> Option<Choice> {
    let word = words.get(*at)?;
    *at += 1;
    if *word == "(" {
        let inside = either(words, at);
        *at += 1;
        return inside;
    }
    // an exception only adds rights
    if words.get(*at) == Some(&"WITH") {
        *at += 2;
    }
    ALLOWED.iter().position(|(id, _)| id == word).map(|k| BTreeSet::from([k]))
}

/// All packages that become part of the two programs.
fn packages() -> Result<Vec<Package>> {
    let out = Command::new("cargo")
        .args(["metadata", "--format-version", "1", "--offline", "--filter-platform", "x86_64-pc-windows-gnu"])
        .output()
        .context("cargo metadata")?;
    if !out.status.success() {
        bail!("cargo metadata: {}", String::from_utf8_lossy(&out.stderr));
    }
    let data: Value = serde_json::from_slice(&out.stdout)?;
    let empty = Vec::new();
    let list = |v: &Value, key: &str| v[key].as_array().unwrap_or(&empty).clone();
    let known: BTreeMap<String, Value> = list(&data, "packages").into_iter().map(|p| (p["id"].as_str().unwrap_or_default().to_string(), p)).collect();
    let uses: BTreeMap<String, Vec<String>> = list(&data["resolve"], "nodes")
        .into_iter()
        .map(|n| {
            let normal = |d: &Value| list(d, "dep_kinds").iter().any(|k| k["kind"].is_null());
            let below = list(&n, "deps").iter().filter(|d| normal(d)).filter_map(|d| d["pkg"].as_str().map(str::to_string)).collect();
            (n["id"].as_str().unwrap_or_default().to_string(), below)
        })
        .collect();
    let mut open: Vec<String> =
        known.iter().filter(|(_, p)| matches!(p["name"].as_str(), Some("fiduwave" | "fiduwave-app"))).map(|(id, _)| id.clone()).collect();
    let mut inside: BTreeSet<String> = BTreeSet::new();
    while let Some(id) = open.pop() {
        if inside.insert(id.clone()) {
            open.extend(uses.get(&id).into_iter().flatten().cloned());
        }
    }
    let text = |p: &Value, key: &str| p[key].as_str().unwrap_or_default().to_string();
    let mut out: Vec<Package> = inside
        .iter()
        .filter_map(|id| known.get(id))
        .filter(|p| !p["source"].is_null())
        .map(|p| Package {
            name: text(p, "name"),
            version: text(p, "version"),
            expression: text(p, "license"),
            authors: list(p, "authors").iter().filter_map(|a| a.as_str()).map(|a| a.split(" <").next().unwrap_or(a).to_string()).collect(),
            folder: Path::new(&text(p, "manifest_path")).parent().unwrap_or(Path::new("")).to_path_buf(),
        })
        .collect();
    out.sort_by(|a, b| (&a.name, &a.version).cmp(&(&b.name, &b.version)));
    Ok(out)
}

/// The licence files of a package with their texts.
fn licence_files(folder: &Path) -> Vec<(String, String)> {
    let mut out: Vec<(String, String)> = std::fs::read_dir(folder)
        .into_iter()
        .flatten()
        .filter_map(|e| e.ok())
        .filter_map(|e| {
            let name = e.file_name().to_string_lossy().to_uppercase();
            let wanted = ["LICENSE", "LICENCE", "COPYING", "COPYRIGHT", "NOTICE", "UNLICENSE"].iter().any(|w| name.starts_with(w));
            wanted.then(|| std::fs::read_to_string(e.path()).ok().map(|t| (name, t.replace("\r\n", "\n")))).flatten()
        })
        .collect();
    out.sort();
    out
}

/// Words that only this licence contains.
fn is_text_of(licence: &str, text: &str) -> bool {
    let flat = text.split_whitespace().collect::<Vec<_>>().join(" ");
    let sign = match licence {
        "MIT" => "Permission is hereby granted, free of charge, to any person obtaining a copy of this software and associated",
        "Apache-2.0" => "TERMS AND CONDITIONS FOR USE, REPRODUCTION, AND DISTRIBUTION",
        "BSL-1.0" => "Boost Software License - Version 1.0",
        "Zlib" => "This software is provided 'as-is', without any express or implied warranty",
        "ISC" => "Permission to use, copy, modify, and/or distribute this software for any purpose with or without fee",
        "BSD-3-Clause" => "Neither the name of",
        "BSD-2-Clause" => "Redistributions in binary form must reproduce",
        "Unicode-3.0" => "UNICODE LICENSE V3",
        "Unlicense" => "This is free and unencumbered software released into the public domain",
        "CC0-1.0" => "CC0 1.0 Universal",
        _ => return false,
    };
    flat.contains(sign)
}

fn copyright_lines(text: &str) -> Vec<String> {
    let mut out: Vec<String> = Vec::new();
    for line in text.lines().map(|l| l.trim().trim_start_matches(['#', '*', '/', ' '])) {
        let says = line.to_lowercase();
        // the sample line of the Apache licence names nobody, and "(c)" also numbers its clauses
        let with_year = line.as_bytes().windows(4).any(|w| w.iter().all(u8::is_ascii_digit));
        let real =
            says.starts_with("copyright (c) ") || (says.starts_with("copyright") || says.starts_with("(c) ")) && (with_year || line.contains('©'));
        if real && !line.contains("[yyyy]") && !line.contains("{yyyy}") && !out.iter().any(|l| l == line) {
            out.push(line.trim_end_matches(['.', ',']).to_string());
        }
    }
    out
}

/// Work of others that is not a package: fonts, recordings and tables.
const MORE: &str = r#"## Recordings

The folders `sample-data/real` and `sample-data/mitdb` hold recordings of people from public databases.
They belong to their authors and are passed on under the Open Data Commons Attribution License v1.0
(ODC-BY) or the Creative Commons Attribution 4.0 licence (CC BY). `sample-data/README.md` names the source
of every file and what was changed. Please cite the authors:

- Schalk G. EEG Motor Movement/Imagery Dataset. ODC-BY. https://doi.org/10.13026/C28G6P
- Examples of Electromyograms. ODC-BY. https://doi.org/10.13026/C24S3D
- Kemp B, Zwinderman AH, Tuk B, Kamphuisen HAC, Oberyé JJL. Sleep-EDF Database. ODC-BY.
  https://doi.org/10.13026/C2C30J
- Pimentel MAF et al. BIDMC PPG and Respiration Dataset. ODC-BY. https://doi.org/10.13026/C2208R
- Welch JP, Ford PJ, Teplick RS, Rubsamen RM. MGH/MF Waveform Database. ODC-BY.
  https://doi.org/10.13026/C26K5Q
- Liu C, Springer D, Li Q et al. PhysioNet/Computing in Cardiology Challenge 2016. ODC-BY.
  https://doi.org/10.1088/0967-3334/37/12/2181
- Cesari U, De Pietro G, Marciano E, Niri C, Sannino G, Verde L. VOICED Database. ODC-BY.
  https://doi.org/10.13026/C25Q2N
- Birjandtalab J, Cogan D, Pouyan MB, Nourani M. Non-EEG Dataset for Assessment of Neurological Status.
  ODC-BY. https://doi.org/10.13026/C26Q2Z
- Penzel T, Moody GB, Mark RG, Goldberger AL, Peter JH. Apnea-ECG Database. ODC-BY.
  https://doi.org/10.13026/C23W2R
- Santos DA, Duarte M. Human Balance Evaluation Database. ODC-BY. https://doi.org/10.13026/C2WW2W
- Beuter A, Titcombe MS, Glass L. Effect of Deep Brain Stimulation on Parkinsonian Tremor. ODC-BY.
  https://doi.org/10.13026/C2D097
- Cho P, Kim J, Bent B, Dunn J. BIG IDEAs Lab Glycemic Variability and Wearable Device Data. ODC-BY.
  https://doi.org/10.13026/d742-0j82
- Irurzun IM, Garavaglia L, Defeo MM, Thomas Mailland J. RR interval time series from healthy subjects.
  CC BY 4.0. https://doi.org/10.13026/51yd-d219
- Electrogastrography dataset. CC BY 4.0. https://doi.org/10.5281/zenodo.3878435
- Moody GB, Mark RG. MIT-BIH Arrhythmia Database (records 100, 101, 105, 201 and 203). ODC-BY.
  https://doi.org/10.13026/C2F305
- Goldberger AL et al. PhysioBank, PhysioToolkit, and PhysioNet. Circulation 101(23):e215-e220, 2000.
- Pollard T et al. PhysioNet as a global platform for biomedical research. Nature Health, 2026.
  https://doi.org/10.1038/s44360-026-00096-z

The recordings in `sample-data/synthetic` are calculated by Fiduwave itself and belong to nobody's body.

## Tables of numbers

- The colour maps viridis, plasma, inferno and magma were made by Nathaniel J. Smith, Stefan van der
  Walt and Eric Firing and given to the public domain (CC0).
- The coefficients of some wavelets (coif4, coif5 and bior5.5) were compared with those of
  PyWavelets, Copyright (c) 2006-2012 Filip Wasilewski, Copyright (c) 2012 onwards The PyWavelets
  Developers, MIT licence.
- The colour-blind safe palette is that of Okabe and Ito.
"#;

pub fn text() -> Result<String> {
    let packages = packages()?;
    let mut users: BTreeMap<usize, Vec<(String, String)>> = BTreeMap::new();
    let mut texts: BTreeMap<usize, String> = BTreeMap::new();
    let mut notices = String::new();
    let mut fonts = String::new();
    for p in &packages {
        let choice = choose(&p.expression)
            .with_context(|| format!("{} {} has the licence '{}', which is not on the list of allowed ones", p.name, p.version, p.expression))?;
        let files = licence_files(&p.folder);
        for k in choice {
            let id = ALLOWED[k].0;
            let own = files.iter().find(|(_, t)| is_text_of(id, t));
            let mut holders = own.map(|(_, t)| copyright_lines(t)).unwrap_or_default();
            if holders.is_empty() {
                holders = files.iter().flat_map(|(_, t)| copyright_lines(t)).collect();
                holders.dedup();
            }
            if holders.is_empty() {
                holders = vec![if p.authors.is_empty() {
                    format!("Copyright (c) the developers of {}", p.name)
                } else {
                    format!("Copyright (c) {}", p.authors.join(", "))
                }];
            }
            users.entry(k).or_default().push((format!("{} {}", p.name, p.version), holders.join("; ")));
            if let Some((_, t)) = own {
                texts.entry(k).or_insert_with(|| without_copyright(t));
            }
        }
        for (_, t) in files.iter().filter(|(name, t)| name.starts_with("NOTICE") && !t.trim().is_empty()) {
            notices.push_str(&format!("### {} {}\n\n```\n{}\n```\n\n", p.name, p.version, t.trim()));
        }
        if p.folder.join("fonts").is_dir() {
            for (file, about) in [
                ("Hack-Regular.txt", "Hack: text in the script editor, when Consolas is missing"),
                ("OFL.txt", "Noto Emoji: signs"),
                ("UFL.txt", "Ubuntu Light: text, when Segoe UI is missing"),
                ("emoji-icon-font-mit-license.txt", "Emoji icon font: signs"),
                ("egui-icons.txt", "egui icons: signs"),
            ] {
                if let Ok(t) = std::fs::read_to_string(p.folder.join("fonts").join(file)) {
                    fonts.push_str(&format!("### {about}\n\n```\n{}\n```\n\n", t.replace("\r\n", "\n").trim()));
                }
            }
        }
    }

    let mut out = format!(
        "# Work of others in Fiduwave\n\nFiduwave itself has the MIT licence (see `LICENSE`). The two programs contain {} packages of other\npeople, some fonts, and a few recordings. Where a package offers a choice of licences, the simplest\none was taken. This file is written by `cargo run --package fiduwave-site -- notices`.\n\n",
        packages.len()
    );
    for (k, list) in &users {
        let (id, name) = ALLOWED[*k];
        out.push_str(&format!("## {name}\n\n"));
        for (package, holders) in list {
            out.push_str(&format!("- `{package}`: {}\n", holders.replace(['<', '>'], "")));
        }
        out.push('\n');
        match texts.get(k) {
            Some(t) => out.push_str(&format!("```\n{}\n```\n\n", t.trim())),
            None if id.contains("OFL") || id.contains("font") => out.push_str("The text stands below, under Fonts.\n\n"),
            None => bail!("no package brings the text of the licence {id}"),
        }
    }
    if !notices.is_empty() {
        out.push_str(&format!("## Notices of Apache-licensed packages\n\n{notices}"));
    }
    out.push_str(&format!("## Fonts\n\n{fonts}{MORE}"));
    // the rule of this project for its own texts also holds for quoted ones
    Ok(out.replace('\u{2014}', "-"))
}

/// The common part of a licence text: without the line that names the owner.
fn without_copyright(text: &str) -> String {
    let lines = copyright_lines(text);
    let kept: Vec<&str> = text.lines().filter(|l| !lines.iter().any(|c| l.trim().trim_end_matches(['.', ',']) == c)).collect();
    kept.join("\n")
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn expressions_are_read() {
        let ids = |e: &str| choose(e).map(|c| c.iter().map(|k| ALLOWED[*k].0).collect::<Vec<_>>());
        assert_eq!(ids("Apache-2.0 OR MIT"), Some(vec!["MIT"]));
        assert_eq!(ids("MIT/Apache-2.0"), Some(vec!["MIT"]));
        assert_eq!(ids("(MIT OR Apache-2.0) AND Unicode-3.0"), Some(vec!["MIT", "Unicode-3.0"]));
        assert_eq!(ids("Apache-2.0 OR GPL-2.0-only"), Some(vec!["Apache-2.0"]));
        assert_eq!(ids("GPL-3.0-only"), None);
        assert_eq!(ids("MIT AND GPL-3.0-only"), None);
        assert_eq!(ids("CC0-1.0 OR Apache-2.0 OR Apache-2.0 WITH LLVM-exception"), Some(vec!["CC0-1.0"]));
    }

    /// A package with another licence must not slip in, and the list must be up to date.
    #[test]
    fn the_notices_belong_to_the_present_packages() {
        std::env::set_current_dir(Path::new(env!("CARGO_MANIFEST_DIR")).join("..")).unwrap();
        let written = std::fs::read_to_string("THIRD-PARTY-NOTICES.md").unwrap_or_default().replace("\r\n", "\n");
        assert!(written == text().unwrap(), "run: cargo run --package fiduwave-site -- notices");
    }
}
