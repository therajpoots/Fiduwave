//! `fiduwave`: the command-line face of the engine. Fully offline.

use clap::{Parser, Subcommand, ValueEnum};
use fiduwave_biosignal::bench::score;
use fiduwave_biosignal::demo::{self, DemoOptions};
use fiduwave_biosignal::ecg::{PanTompkinsParams, pan_tompkins};
use fiduwave_help::{HelpLevel, HelpRegistry, count, fmt_duration, fmt_num, fmt_value, with_unit};
use fiduwave_io::{ImportOptions, guess, import};
use fiduwave_pipeline::{Pipeline, RunOptions, StepStatus, check, export, registry, run, templates};
use fiduwave_provenance::{TrustCard, batch_csv, write_report_folder};
use fiduwave_robustness::{Strategy, analyse};
use fiduwave_rules::library::RULES;
use fiduwave_signal_model::{Recording, SignalType};
use std::path::{Path, PathBuf};

#[derive(Parser)]
#[command(
    name = "fiduwave",
    bin_name = "fiduwave",
    version,
    about = "Fiduwave: biomedical signal processing you can trust. It works without a network."
)]
struct Cli {
    #[command(subcommand)]
    cmd: Cmd,
}

#[derive(Clone, Copy, ValueEnum)]
enum StrategyArg {
    Oat,
    Factorial,
}

/// How the numbers of a file without a time follow each other.
#[derive(Clone, Copy)]
enum Rate {
    /// So many samples a second.
    Hz(f64),
    /// Every number is the time from one heartbeat to the next.
    Intervals,
}

impl std::str::FromStr for Rate {
    type Err = String;
    fn from_str(s: &str) -> Result<Rate, String> {
        if s.eq_ignore_ascii_case("intervals") {
            return Ok(Rate::Intervals);
        }
        match s.parse::<f64>() {
            Ok(v) if v.is_finite() && v > 0.0 => Ok(Rate::Hz(v)),
            _ => Err("a number of samples per second such as 250, or the word intervals".into()),
        }
    }
}

/// The names of the test recordings, and "all" for the complete sample folder.
fn synth_kinds() -> Vec<&'static str> {
    demo::KINDS.iter().map(|k| k.0).chain(["all"]).collect()
}

#[derive(Subcommand)]
enum Cmd {
    /// Open a file and show its channels, what they seem to be, and whether the sampling rate is right
    Import {
        /// The recording
        file: PathBuf,
        /// Sampling rate in Hz for files that do not state one (CSV without time column, NPY), or `intervals` for a list of the times between heartbeats
        #[arg(long)]
        fs: Option<Rate>,
        /// Also save the recording as this Fiduwave JSON file
        #[arg(long)]
        json: Option<PathBuf>,
    },
    /// List the pipeline templates that come with the program
    Templates,
    /// List all processing blocks and their settings
    Blocks,
    /// List the rules that check every analysis
    Rules,
    /// Check a pipeline against a recording without computing anything
    Check {
        /// Pipeline file (.toml) or the name of a template
        pipeline: String,
        /// The recording
        file: PathBuf,
        /// Sampling rate in Hz for files that do not state one, or `intervals` for a list of the times between heartbeats
        #[arg(long)]
        fs: Option<Rate>,
        /// Channel to analyse; the first one when left out
        #[arg(long)]
        channel: Option<String>,
    },
    /// Run a pipeline, print its results and the trust card, and write the report if asked
    Run {
        /// Pipeline file (.toml) or the name of a template
        pipeline: String,
        /// The recording
        file: PathBuf,
        /// Sampling rate in Hz for files that do not state one, or `intervals` for a list of the times between heartbeats
        #[arg(long)]
        fs: Option<Rate>,
        /// Channel to analyse; the first one when left out
        #[arg(long)]
        channel: Option<String>,
        /// Folder for the report: report.md, run-record.json, trust-card.json, methods.txt, pipeline.toml, repeat_analysis.py and the figures
        #[arg(long)]
        out: Option<PathBuf>,
        /// Also repeat the analysis with other reasonable settings
        #[arg(long)]
        robust: bool,
        /// Which other settings: one at a time (oat), or all combinations (factorial)
        #[arg(long, value_enum, default_value = "oat")]
        strategy: StrategyArg,
        /// Most combinations that "factorial" may try
        #[arg(long, default_value_t = 64)]
        max_variants: usize,
        /// Print every finding, notes as well
        #[arg(long)]
        verbose: bool,
    },
    /// Run a pipeline and write only its figures, as SVG files
    Plot {
        /// Pipeline file (.toml) or the name of a template
        pipeline: String,
        /// The recording
        file: PathBuf,
        /// Sampling rate in Hz for files that do not state one, or `intervals` for a list of the times between heartbeats
        #[arg(long)]
        fs: Option<Rate>,
        /// Channel to analyse; the first one when left out
        #[arg(long)]
        channel: Option<String>,
        /// Folder for the files figure-<name>.svg
        #[arg(long)]
        out: PathBuf,
        /// Dark background instead of white
        #[arg(long)]
        dark: bool,
    },
    /// Run one pipeline on every recording of a folder and write one table with all results
    Batch {
        /// Pipeline file (.toml) or the name of a template
        pipeline: String,
        /// Folder with the recordings
        dir: PathBuf,
        /// Folder for one report per recording and the table batch-summary.csv
        #[arg(long)]
        out: PathBuf,
        /// Sampling rate in Hz for files that do not state one, or `intervals` for a list of the times between heartbeats
        #[arg(long)]
        fs: Option<Rate>,
    },
    /// Write a Python script (NumPy, SciPy) that repeats a pipeline
    ExportPython {
        /// Pipeline file (.toml) or the name of a template
        pipeline: String,
        /// File for the script; it is printed when left out
        #[arg(long)]
        out: Option<PathBuf>,
    },
    /// Make a test recording whose true answer is known
    Synth {
        /// The kind of signal; "all" writes the complete folder of samples
        #[arg(value_parser = clap::builder::PossibleValuesParser::new(synth_kinds()))]
        kind: String,
        /// Seconds; a length that suits the signal when left out
        #[arg(long)]
        duration: Option<f64>,
        /// Samples per second; a rate that suits the signal when left out
        #[arg(long)]
        fs: Option<f64>,
        /// Heart rate in beats per minute
        #[arg(long, default_value_t = 70.0)]
        hr: f64,
        /// Size of the noise, in the unit of the signal
        #[arg(long, default_value_t = 0.02)]
        noise: f64,
        /// Share of beats that come too early, 0 to 1 (ECG only)
        #[arg(long, default_value_t = 0.0)]
        ectopic: f64,
        /// Add mains hum at this frequency in Hz (ECG only)
        #[arg(long)]
        mains: Option<f64>,
        /// The same number gives the same recording again
        #[arg(long, default_value_t = 1)]
        seed: u64,
        /// File (.csv, .json or .wav), or the folder for "all"
        #[arg(long)]
        out: PathBuf,
    },
    /// Score the heartbeat detectors on records with beats marked by experts (MIT-BIH format)
    Bench {
        /// Folder with the records
        #[arg(long, default_value = "sample-data/mitdb")]
        dir: PathBuf,
        /// A beat counts as found within this many milliseconds
        #[arg(long, default_value_t = 150.0)]
        tolerance_ms: f64,
        /// File for the table (.md or .json)
        #[arg(long)]
        out: Option<PathBuf>,
        /// pan-tompkins, hamilton, elgendi, or all
        #[arg(long, default_value = "pan-tompkins")]
        method: String,
    },
    /// Search the help of the program: fiduwave help-search remove mains hum
    HelpSearch {
        /// Words to look for
        query: Vec<String>,
    },
    /// Run a script in the MATLAB language (.m), on a recording if one is given
    Script {
        /// The script file; `-` reads the script from standard input
        script: PathBuf,
        /// A recording loaded before the script runs: its channels become variables
        /// (`x`, `fs`, `t` for the first channel; `rec.<channel>` for all of them)
        file: Option<PathBuf>,
        /// Sampling rate in Hz for files that do not state one, or `intervals` for a list of the times between heartbeats
        #[arg(long)]
        fs: Option<Rate>,
        /// Channel used as `x`; the first one when left out
        #[arg(long)]
        channel: Option<String>,
        /// Folder for the figures of the script (figure-<n>.svg) and for files that it saves
        #[arg(long)]
        out: Option<PathBuf>,
        /// Dark figure background
        #[arg(long)]
        dark: bool,
        /// Print the variables of the workspace after the script
        #[arg(long)]
        whos: bool,
    },
    /// Bring two recordings of one heart onto one clock and tell how exact that is
    Sync {
        /// The recording whose clock counts
        file_a: PathBuf,
        /// The recording to line up with it
        file_b: PathBuf,
        /// Sampling rate in Hz for files that do not state one, or `intervals` for a list of the times between heartbeats
        #[arg(long)]
        fs: Option<Rate>,
        /// Largest difference in start time to look for, in seconds
        #[arg(long, default_value_t = 60.0)]
        max_offset_s: f64,
    },
}

/// A pipeline for this recording: a template is fitted to its channels and marks, a file is taken as
/// it is.
fn pipeline_for(spec: &str, rec: &Recording) -> Result<Pipeline, String> {
    let mut p = load_pipeline(spec)?;
    if templates::load(spec).is_some() {
        for line in p.fit_to(rec) {
            println!("Fitted to this recording: {line}");
        }
    }
    Ok(p)
}

fn load_pipeline(spec: &str) -> Result<Pipeline, String> {
    if let Some(t) = templates::load(spec) {
        return Ok(t);
    }
    let p = Path::new(spec);
    if p.exists() {
        return Pipeline::load(p);
    }
    Err(format!(
        "'{spec}' is neither a template id ({}) nor an existing file",
        templates::TEMPLATES.iter().map(|t| t.id).collect::<Vec<_>>().join(", ")
    ))
}

fn load_recording(file: &Path, fs: Option<Rate>) -> Result<Recording, String> {
    let (rate, intervals) = match fs {
        Some(Rate::Hz(v)) => (Some(v), None),
        Some(Rate::Intervals) => (None, Some(true)),
        None => (None, None),
    };
    import(file, &ImportOptions { fs: rate, intervals, ..Default::default() }).map_err(|e| match e {
        fiduwave_io::IoError::Incomplete(why) => format!("{}: {why} Add --fs with the samples per second, for example --fs 250, or --fs intervals when each number is the time from one heartbeat to the next.", file.display()),
        other => format!("{}: {other}", file.display()),
    })
}

fn print_findings(record: &fiduwave_pipeline::RunRecord, verbose: bool) {
    let help = HelpRegistry::builtin();
    for f in &record.findings {
        if f.severity == fiduwave_rules::Severity::Note && !verbose {
            continue;
        }
        let name = help.get(&format!("rule.{}", f.rule_id)).map(|e| e.name.clone()).unwrap_or_default();
        println!("  [{}] {} {} (step {}){}", f.severity.label(), f.rule_id, name, f.step_id, if f.overridden { ", overridden" } else { "" });
        println!("      {}", f.message);
        println!("      → {}", f.suggestion);
    }
}

/// A path with one kind of separator.
fn shown(path: &Path) -> String {
    path.components().collect::<PathBuf>().display().to_string()
}

/// Rows in columns that are as wide as their longest cell. The last column is not filled up.
fn print_table(rows: &[Vec<String>]) {
    let columns = rows.iter().map(|r| r.len()).max().unwrap_or(0);
    let widths: Vec<usize> = (0..columns).map(|c| rows.iter().filter_map(|r| r.get(c)).map(|t| t.chars().count()).max().unwrap_or(0)).collect();
    for row in rows {
        let line: String = row.iter().zip(&widths).map(|(t, w)| format!("{t}{}  ", " ".repeat(w - t.chars().count()))).collect();
        println!("  {}", line.trim_end());
    }
}

fn cmd_import(file: &Path, fs: Option<Rate>, json: Option<PathBuf>) -> Result<(), String> {
    let rec = load_recording(file, fs)?;
    println!("{}: {}, {}", shown(file), count(rec.channels.len(), "channel"), fmt_duration(rec.duration_s()));
    println!();
    let g = guess::guess_recording(&rec);
    let mut table = vec![["CHANNEL", "LOOKS LIKE", "BECAUSE OF", "RATE", "SAMPLES", "UNIT"].map(String::from).to_vec()];
    for (c, (name, gt, unit)) in rec.channels.iter().zip(&g.channels) {
        table.push(vec![
            name.clone(),
            format!("{} ({:.0}%)", gt.value.name(), 100.0 * gt.confidence),
            gt.reason.clone(),
            if c.is_intervals() { "every beat".into() } else { format!("{} Hz", fmt_num(c.fs)) },
            c.len().to_string(),
            unit.symbol().to_string(),
        ]);
    }
    print_table(&table);
    println!();
    if let Some(m) = &g.mains_hz {
        println!("  Mains hum:  {}", if m.value > 0.0 { format!("{} Hz ({})", fmt_num(m.value), m.reason) } else { m.reason.clone() });
    }
    println!("  Events:     {}", if rec.events.is_empty() { "none".to_string() } else { rec.events.len().to_string() });
    println!("  Gaps:       {}", if rec.gaps.is_empty() { "none".to_string() } else { rec.gaps.len().to_string() });
    if let Some(s) = &rec.source {
        println!("  Checksum:   {} (BLAKE3, {} bytes)", s.blake3, s.bytes);
    }
    if let Some(p) = json {
        fiduwave_io::write_json(&rec, &p).map_err(|e| e.to_string())?;
        println!("  saved {}", p.display());
    }
    Ok(())
}

fn cmd_run(
    spec: &str,
    file: &Path,
    fs: Option<Rate>,
    channel: Option<String>,
    out: Option<PathBuf>,
    robust: bool,
    strategy: StrategyArg,
    max_variants: usize,
    verbose: bool,
) -> Result<(), String> {
    load_pipeline(spec)?;
    let rec = load_recording(file, fs)?;
    let pipeline = pipeline_for(spec, &rec)?;
    let result = run(&pipeline, &rec, channel.as_deref(), &RunOptions::default())?;
    let record = &result.record;
    let sampled = match rec.channel(&record.recording.channel) {
        Some(c) if c.is_intervals() => count(c.len(), "interval"),
        _ => format!("{} Hz", fmt_num(record.recording.fs)),
    };
    println!(
        "Pipeline '{}' on '{}' channel '{}' ({sampled}, {})",
        pipeline.pipeline.name,
        rec.id,
        record.recording.channel,
        fmt_duration(record.recording.duration_s)
    );
    for s in &record.steps {
        let status = match &s.status {
            StepStatus::Ok => "ok".to_string(),
            StepStatus::Disabled => "disabled".into(),
            StepStatus::Skipped(r) => format!("skipped ({r})"),
            StepStatus::Refused(r) => format!("REFUSED ({r})"),
            StepStatus::Failed(r) => format!("FAILED ({r})"),
            StepStatus::Blocked => "blocked".into(),
        };
        println!("  {:<10} {:<34} {} [{} ms]", s.step_id, s.block_name, status, fmt_num(s.elapsed_ms));
    }
    let (serious, notes) = (record.findings.len() - record.notes().len(), record.notes().len());
    match (serious, notes) {
        (0, 0) => println!("Findings: none"),
        (0, n) if !verbose => println!("Findings: none, and {} (--verbose shows them)", count(n, "note")),
        _ => println!("Findings:"),
    }
    print_findings(record, verbose);
    println!("Results:");
    for step in &record.steps {
        for (name, key, v) in record.numbers_of(step) {
            println!("  {key:<28} {:>18}   {name}", with_unit(fmt_value(&key, v.value), &v.unit));
        }
    }
    let robustness = if robust {
        let strat = match strategy {
            StrategyArg::Oat => Strategy::OneAtATime,
            StrategyArg::Factorial => Strategy::Factorial { max_variants, seed: 1 },
        };
        let r = analyse(&pipeline, &rec, channel.as_deref(), strat)?;
        println!(
            "Robustness: {} variants, {} refused, range {} to {} ({})",
            r.n_variants,
            r.n_refused,
            r.min.map(fmt_num).unwrap_or_default(),
            with_unit(r.max.map(fmt_num).unwrap_or_default(), &r.unit),
            r.verdict_text()
        );
        for s in r.sensitivity.iter().take(5) {
            println!("  {}.{}: up to {} ({}%)", s.step, s.param, with_unit(fmt_num(s.max_abs_change), &r.unit), fmt_num(s.max_rel_change_pct));
        }
        if let Some(st) = &r.stability {
            println!("  conclusion '{}' holds in {} of {} variants: {}", st.statement, st.holds_in, st.out_of, st.verdict.label());
        }
        Some(r)
    } else {
        None
    };
    let card = TrustCard::build(record, robustness.as_ref(), None);
    println!("TRUST: {}", card.bar_text());
    if let Some(dir) = out {
        let files = write_report_folder(&dir, &pipeline, record, robustness.as_ref(), None)?;
        let figures = figures_of(&pipeline, &result);
        let figs = fiduwave_provenance::write_figures(&dir, &figures, false).map_err(|e| e.to_string())?;
        println!("Wrote {} and {} to {}", count(files.len(), "file"), count(figs.len(), "figure"), dir.display());
    }
    Ok(())
}

/// Figures assembled from the plot blocks of a run, in pipeline order.
fn figures_of(pipeline: &fiduwave_pipeline::Pipeline, result: &fiduwave_pipeline::RunResult) -> Vec<fiduwave_pipeline::Figure> {
    let mut all = Vec::new();
    for step in &pipeline.steps {
        if let Some(out) = result.outputs.get(&step.id) {
            all.extend(out.plots.iter().cloned());
        }
    }
    fiduwave_pipeline::Figure::assemble(&all)
}

/// Run a pipeline and write only its figures as SVG files (MATLAB exportgraphics / saveas).
fn cmd_plot(spec: &str, file: &Path, fs: Option<Rate>, channel: Option<String>, out: &Path, dark: bool) -> Result<(), String> {
    let rec = load_recording(file, fs)?;
    let pipeline = pipeline_for(spec, &rec)?;
    let result = run(&pipeline, &rec, channel.as_deref(), &RunOptions::default())?;
    let figures = figures_of(&pipeline, &result);
    if figures.is_empty() {
        return Err("the pipeline has no plot nodes (add blocks from the Figures & plots family)".into());
    }
    let paths = fiduwave_provenance::write_figures(out, &figures, dark).map_err(|e| e.to_string())?;
    for (f, p) in figures.iter().zip(&paths) {
        println!("{}: {} -> {}", f.name, count(f.axes.len(), "panel"), p.display());
    }
    Ok(())
}

/// `fiduwave script file.m [recording]`: the command window without the window.
fn cmd_script(
    script: &Path,
    file: Option<&Path>,
    fs: Option<Rate>,
    channel: Option<&str>,
    out: Option<&Path>,
    dark: bool,
    whos: bool,
) -> Result<(), String> {
    let code = if script.as_os_str() == "-" {
        let mut s = String::new();
        std::io::Read::read_to_string(&mut std::io::stdin(), &mut s).map_err(|e| e.to_string())?;
        s
    } else {
        std::fs::read_to_string(script).map_err(|e| format!("cannot read {}: {e}", script.display()))?
    };
    let mut interp = fiduwave_mlang::Interp::new();
    if script.as_os_str() != "-" {
        interp.script_dir = script.parent().map(|p| p.to_path_buf());
    }
    if let Some(file) = file {
        let rec = load_recording(file, fs)?;
        fiduwave_mlang::host::load_recording(&mut interp, &rec, channel);
    }
    let result = interp.run(&code);
    print!("{}", interp.take_output());
    if let Err(e) = result {
        return Err(match e.line {
            Some(l) => format!("line {l}: {}", e.message),
            None => e.message,
        });
    }
    if whos {
        let mut vars = interp.variables();
        vars.sort_by(|a, b| a.0.cmp(&b.0));
        println!("{:<20} {:<12} {:<10}", "Name", "Size", "Class");
        for (name, v) in &vars {
            let (r, c) = v.size();
            println!("{name:<20} {:<12} {:<10}", format!("{r}x{c}"), v.class_name());
        }
    }
    let figures: Vec<fiduwave_pipeline::Figure> = interp.plots.figures.iter().map(fiduwave_pipeline::script_figures::figure_from_doc).collect();
    if let Some(out) = out {
        std::fs::create_dir_all(out).map_err(|e| e.to_string())?;
        if !figures.is_empty() {
            let paths = fiduwave_provenance::write_figures(out, &figures, dark).map_err(|e| e.to_string())?;
            for (f, p) in figures.iter().zip(&paths) {
                println!("{}: {} -> {}", f.name, count(f.axes.len(), "panel"), p.display());
            }
        }
        for (number, path) in &interp.plots.saves {
            if let Some(fig) = interp.plots.figures.iter().find(|f| f.number == *number) {
                let target = if Path::new(path).is_absolute() { PathBuf::from(path) } else { out.join(path) };
                let svg = fiduwave_provenance::figure_svg(&fiduwave_pipeline::script_figures::figure_from_doc(fig), dark);
                let target = if target.extension().map(|e| e != "svg").unwrap_or(true) { target.with_extension("svg") } else { target };
                std::fs::write(&target, svg).map_err(|e| e.to_string())?;
                println!("saved {}", target.display());
            }
        }
    } else if !figures.is_empty() {
        println!("{} made; pass --out DIR to write them as SVG", count(figures.len(), "figure"));
    }
    Ok(())
}

fn cmd_batch(spec: &str, dir: &Path, out: &Path, fs: Option<Rate>) -> Result<(), String> {
    let pipeline = load_pipeline(spec)?;
    let mut rows: Vec<(String, Result<fiduwave_pipeline::RunRecord, String>)> = Vec::new();
    let mut entries: Vec<PathBuf> = std::fs::read_dir(dir).map_err(|e| e.to_string())?.filter_map(|e| e.ok().map(|e| e.path())).collect();
    entries.sort();
    std::fs::create_dir_all(out).map_err(|e| e.to_string())?;
    for path in entries {
        if !fiduwave_io::is_main_file(&path) {
            continue;
        }
        let name = path.file_name().map(|n| n.to_string_lossy().to_string()).unwrap_or_default();
        let mut fitted = pipeline.clone();
        let r = load_recording(&path, fs).and_then(|rec| {
            fitted = pipeline_for(spec, &rec)?;
            run(&fitted, &rec, None, &RunOptions::default()).map(|r| r.record)
        });
        match &r {
            Ok(rec) => {
                let sub = out.join(path.file_stem().map(|s| s.to_string_lossy().to_string()).unwrap_or_default());
                write_report_folder(&sub, &fitted, rec, None, None)?;
                match &rec.refused {
                    // the first reason is enough here; the report holds all of them
                    Some(why) => println!("  {name}: REFUSED, {}", why.split(" | ").next().unwrap_or(why)),
                    None => println!("  {name}: {}", TrustCard::build(rec, None, None).bar_text().trim_end_matches(fiduwave_provenance::NOT_TESTED)),
                }
            }
            Err(e) => println!("  {name}: ERROR, {e}"),
        }
        rows.push((name, r));
    }
    let csv = batch_csv(&rows);
    let p = out.join("batch-summary.csv");
    std::fs::write(&p, csv).map_err(|e| e.to_string())?;
    println!();
    println!(
        "  {} done. The table with all numbers is {}, and every recording has a report folder beside it.",
        count(rows.len(), "recording"),
        shown(&p)
    );
    Ok(())
}

/// Shorter files: seven significant digits are far below the noise of every model.
fn trimmed(mut rec: Recording) -> Recording {
    for c in &mut rec.channels {
        for v in &mut c.data {
            if *v != 0.0 && v.is_finite() {
                let scale = 10f64.powi(6 - v.abs().log10().floor() as i32);
                *v = (*v * scale).round() / scale;
            }
        }
    }
    rec
}

fn write_recording(rec: Recording, out: &Path) -> Result<(), String> {
    let rec = trimmed(rec);
    match out.extension().and_then(|e| e.to_str()) {
        Some("json") => fiduwave_io::write_json(&rec, out).map_err(|e| e.to_string())?,
        Some("wav") => fiduwave_io::wav::write(&rec, out).map_err(|e| e.to_string())?,
        Some("csv") => fiduwave_io::write_csv(&rec, out).map_err(|e| e.to_string())?,
        _ => return Err("--out must end in .csv, .json or .wav".into()),
    }
    if out.extension().is_some_and(|e| e != "json") && !rec.events.is_empty() {
        fiduwave_io::write_event_file(&rec, out).map_err(|e| e.to_string())?;
    }
    println!(
        "Wrote {}: {}, {}, {}",
        shown(out),
        count(rec.channels.len(), "channel"),
        fmt_duration(rec.duration_s()),
        count(rec.events.len(), "event")
    );
    Ok(())
}

/// A small head: skull, brain, ventricles and a lesion, 64 x 64 x 12 voxels, 40 pictures.
fn head_phantom() -> Vec<u8> {
    let (nx, ny, nz, nt) = (64usize, 64usize, 12usize, 40usize);
    let inside = |x: f64, y: f64, cx: f64, cy: f64, rx: f64, ry: f64| ((x - cx) / rx).powi(2) + ((y - cy) / ry).powi(2) < 1.0;
    let mut noise = fiduwave_biosignal::Rng::new(5);
    let mut data = Vec::with_capacity(nx * ny * nz * nt);
    for t in 0..nt {
        let slow = (2.0 * std::f64::consts::PI * 0.03 * 2.0 * t as f64).sin();
        for z in 0..nz {
            let shrink = 1.0 - 0.055 * (z as f64 - 5.0).abs();
            for y in 0..ny {
                for x in 0..nx {
                    let (u, v) = ((x as f64 - 31.5) / 32.0 / shrink, (y as f64 - 31.5) / 32.0 / shrink);
                    let mut a = 0.0;
                    if inside(u, v, 0.0, 0.0, 0.78, 0.94) {
                        a = 900.0;
                    }
                    if inside(u, v, 0.0, 0.0, 0.70, 0.86) {
                        a = 520.0;
                    }
                    if inside(u, v, 0.0, 0.0, 0.60, 0.75) {
                        a = 680.0;
                    }
                    if inside(u, v, -0.17, 0.05, 0.09, 0.28) || inside(u, v, 0.17, 0.05, 0.09, 0.28) {
                        a = 230.0;
                    }
                    if inside(u, v, 0.33, -0.38, 0.11, 0.11) {
                        a = 860.0;
                    }
                    // two regions that rise and fall together
                    if inside(u, v, -0.38, 0.42, 0.14, 0.14) || inside(u, v, 0.38, 0.42, 0.14, 0.14) {
                        a += 22.0 * slow;
                    }
                    data.push((a + 7.0 * noise.normal()).max(0.0) as f32);
                }
            }
        }
    }
    fiduwave_io::nifti::encode_f32([nx, ny, nz, nt], [3.4, 3.4, 5.0, 2.0], 2.0, &data)
}

fn cmd_synth(kind: &str, options: &DemoOptions, out: &Path) -> Result<(), String> {
    if kind != "all" {
        let rec = demo::recording(kind, options).ok_or_else(|| format!("no test recording '{kind}'"))?;
        return write_recording(rec, out);
    }
    std::fs::create_dir_all(out).map_err(|e| e.to_string())?;
    for (name, _, _) in demo::KINDS {
        let rec = demo::recording(name, options).expect("listed kind");
        let file = out.join(if *name == "speech" { format!("{name}.wav") } else { format!("{name}.csv") });
        write_recording(rec, &file)?;
    }
    // the ECG again, with mains hum, and with 25 samples lost at 30 s
    let noisy = demo::recording("ecg", &DemoOptions { mains_hz: Some(50.0), noise: 0.05, duration_s: Some(60.0), ..options.clone() }).expect("ecg");
    write_recording(noisy, &out.join("ecg-noisy.csv"))?;
    let whole = trimmed(demo::recording("ecg", options).expect("ecg"));
    let c = &whole.channels[0];
    let mut text = String::from("time_s,ECG [mV]\n");
    for (i, v) in c.data.iter().enumerate().filter(|(i, _)| !(7500..7525).contains(i)) {
        text += &format!("{},{v}\n", i as f64 / c.fs);
    }
    std::fs::write(out.join("ecg-gap.csv"), text).map_err(|e| e.to_string())?;
    // values only, as many devices write them: no time, no rate and no useful names
    let worn = demo::recording("wearable", options).expect("wearable");
    let take = |kind| worn.channel_of_type(kind).expect("listed channel");
    let (heart, breath) = (take(SignalType::Ecg), take(SignalType::Respiration));
    // every second sample: 125 Hz
    let n = ((120.0 * heart.fs) as usize).min(heart.len());
    let text: String = std::iter::once("input 1;input 2\n".to_string())
        .chain((0..n).step_by(2).map(|i| format!("{:.4};{:.4}\n", heart.data[i], breath.data[breath.index_of(i as f64 / heart.fs)])))
        .collect();
    std::fs::write(out.join("no-rate.csv"), text).map_err(|e| e.to_string())?;
    let (a, b) = demo::second_device(300.0, 3.2, 60.0, 9);
    write_recording(a, &out.join("device-a-ecg.csv"))?;
    write_recording(b, &out.join("device-b-ppg.csv"))?;
    std::fs::write(out.join("head-phantom.nii"), head_phantom()).map_err(|e| e.to_string())?;
    std::fs::write(
        out.join("README.txt"),
        "Synthetic test recordings made by 'fiduwave synth all'. They are computer models with a known\r\ntruth, not measurements of people. The *_events.tsv files hold the true beats, tasks and events.\r\nFree to use under the MIT licence of Fiduwave.\r\n",
    )
    .map_err(|e| e.to_string())?;
    println!("wrote the sample folder {}", out.display());
    Ok(())
}

/// The beat detectors that `bench` can score.
const DETECTORS: [&str; 3] = ["pan-tompkins", "hamilton", "elgendi"];

fn detect(method: &str, ecg: &[f64], fs: f64) -> Result<Vec<usize>, String> {
    use fiduwave_biosignal::ecg_more::{elgendi, hamilton};
    match method {
        "hamilton" => hamilton(ecg, fs),
        "elgendi" => elgendi(ecg, fs),
        _ => pan_tompkins(ecg, fs, &PanTompkinsParams::default()),
    }
    .map(|d| d.peaks)
    .map_err(|e| e.to_string())
}

fn cmd_bench(dir: &Path, tolerance_ms: f64, out: Option<PathBuf>, method: &str) -> Result<(), String> {
    let methods: Vec<&str> = if method == "all" {
        DETECTORS.to_vec()
    } else {
        vec![
            DETECTORS
                .into_iter()
                .find(|d| d.starts_with(method))
                .ok_or_else(|| format!("no detector '{method}'; choose {} or all", DETECTORS.join(", ")))?,
        ]
    };
    let mut records: Vec<PathBuf> = std::fs::read_dir(dir)
        .map_err(|e| format!("{}: {e}", dir.display()))?
        .filter_map(|e| e.ok().map(|e| e.path()))
        .filter(|p| p.extension().map(|e| e == "hea").unwrap_or(false))
        .collect();
    records.sort();
    if records.is_empty() {
        return Err(format!("no .hea records in {}", dir.display()));
    }
    let mut md = String::from(
        "| Record | Detector | Beats | Detected | Se | PPV | F1 | Timing bias (ms) | Timing SD (ms) | F1 @ 25 ms |\n|---|---|---|---|---|---|---|---|---|---|\n",
    );
    let mut json = Vec::new();
    let mut table =
        vec![["RECORD", "DETECTOR", "BEATS", "FOUND", "SENSITIVITY", "PRECISION", "F1", "TIMING", "F1 WITHIN 25 ms"].map(String::from).to_vec()];
    for hea in records {
        let rec = fiduwave_io::wfdb::read(&hea).map_err(|e| e.to_string())?;
        let ch = &rec.channels[0];
        let reference: Vec<f64> =
            rec.events.iter().filter(|e| e.label.chars().next().map(fiduwave_io::wfdb::is_beat_symbol).unwrap_or(false)).map(|e| e.time_s).collect();
        for method in &methods {
            let detected: Vec<f64> = detect(method, &ch.data, ch.fs)?.iter().map(|&p| p as f64 / ch.fs).collect();
            let s = score(&reference, &detected, tolerance_ms);
            let tight = score(&reference, &detected, 25.0);
            let percent = |v: f64| format!("{:.2}%", 100.0 * v);
            table.push(vec![
                rec.id.clone(),
                method.to_string(),
                s.n_reference.to_string(),
                s.n_detected.to_string(),
                percent(s.sensitivity),
                percent(s.ppv),
                percent(s.f1),
                format!("{:+.1} ± {:.1} ms", s.timing_bias_ms, s.timing_sd_ms),
                percent(tight.f1),
            ]);
            md.push_str(&format!(
                "| {} | {method} | {} | {} | {:.4} | {:.4} | {:.4} | {:.1} | {:.1} | {:.4} |\n",
                rec.id, s.n_reference, s.n_detected, s.sensitivity, s.ppv, s.f1, s.timing_bias_ms, s.timing_sd_ms, tight.f1
            ));
            json.push(serde_json::json!({"record": rec.id, "detector": method, "tolerance": s, "tight_25ms": tight}));
        }
    }
    print_table(&table);
    if let Some(p) = out {
        std::fs::write(&p, &md).map_err(|e| e.to_string())?;
        std::fs::write(p.with_extension("json"), serde_json::to_string_pretty(&json).unwrap()).map_err(|e| e.to_string())?;
        println!("Wrote {}", p.display());
    }
    Ok(())
}

fn cmd_sync(a: &Path, b: &Path, fs: Option<Rate>, max_offset_s: f64) -> Result<(), String> {
    let beats = |p: &Path| -> Result<Vec<f64>, String> {
        let rec = load_recording(p, fs)?;
        let ch = rec.channel_of_type(SignalType::Ecg).or(rec.channel_of_type(SignalType::Ppg)).or(rec.channels.first()).ok_or("no channels")?;
        // heartbeats of an ECG, pulses of a pulse wave
        let found = if ch.signal_type == SignalType::Ppg {
            use fiduwave_biosignal::ppg::{PpgParams, detect_pulses};
            detect_pulses(&ch.data, ch.fs, &PpgParams::default()).map_err(|e| e.to_string())?
        } else {
            pan_tompkins(&ch.data, ch.fs, &PanTompkinsParams::default()).map_err(|e| e.to_string())?.peaks
        };
        Ok(found.iter().map(|&i| ch.time_of(i)).collect())
    };
    let ba = beats(a)?;
    let bb = beats(b)?;
    let m = fiduwave_sync::align_heartbeats(&ba, &bb, max_offset_s, 0.6)?;
    let dur = ba.last().copied().unwrap_or(0.0);
    let (later, faster) = (if m.offset_s < 0.0 { "later" } else { "earlier" }, if m.skew > 0.0 { "fast" } else { "slow" });
    println!("  Start of device B:  {} s {later} than device A", fmt_num(m.offset_s.abs()));
    println!(
        "  Clock of device B:  {} ppm {faster}, {} ms over the recording",
        fmt_num(m.skew_ppm().abs()),
        fmt_num(1000.0 * m.drift_over(dur).abs())
    );
    println!("  Timing error left:  {} ms, from {} beat pairs", fmt_num(1000.0 * m.residual_rms_s), m.n_pairs);
    println!();
    use fiduwave_sync::AnalysisClass::{BeatToBeatComparison, EventRelatedAverage, HrvWindow, PulseTransitTime};
    for class in [PulseTransitTime, EventRelatedAverage, BeatToBeatComparison, HrvWindow] {
        let s = fiduwave_sync::sufficiency(&m, dur, class);
        println!("  [{}] {}", if s.sufficient { "ok" } else { "no" }, s.message);
    }
    Ok(())
}

fn main() {
    let cli = Cli::parse();
    let result = match cli.cmd {
        Cmd::Import { file, fs, json } => cmd_import(&file, fs, json),
        Cmd::Templates => {
            let mut table = vec![["TEMPLATE", "WHAT IT DOES", "SIGNAL"].map(String::from).to_vec()];
            table.extend(templates::TEMPLATES.iter().map(|t| vec![t.id.to_string(), t.name.to_string(), t.signal.to_string()]));
            print_table(&table);
            Ok(())
        }
        Cmd::Blocks => {
            let help = HelpRegistry::builtin();
            for b in registry() {
                let h = help.render(b.id, &Default::default(), HelpLevel::Researcher).map(|h| h.what).unwrap_or_default();
                println!("{:<24} {}: {}", b.id, b.name, h);
                for p in &b.params {
                    let others: Vec<String> = p.alternatives.iter().map(|a| a.display()).collect();
                    let others = if others.is_empty() { String::new() } else { format!("  robustness test: {}", others.join(", ")) };
                    println!("    {:<20} {:<14}{others}", p.id, p.default.display());
                }
            }
            Ok(())
        }
        Cmd::Rules => {
            for r in RULES {
                println!(
                    "{:<8} {:<8} {:<12} {} ({})",
                    r.id,
                    r.severity.label(),
                    format!("{:?}", r.status).to_lowercase(),
                    r.name,
                    r.citation_status.with_source(r.citation)
                );
            }
            println!("{} rules, {} implemented", RULES.len(), fiduwave_rules::library::implemented_count());
            Ok(())
        }
        Cmd::Check { pipeline, file, fs, channel } => (|| {
            load_pipeline(&pipeline)?;
            let rec = load_recording(&file, fs)?;
            let findings = check(&pipeline_for(&pipeline, &rec)?, &rec, channel.as_deref())?;
            let blocks = findings.iter().filter(|f| f.blocks_run()).count();
            println!(
                "{}, {}",
                count(findings.len(), "finding"),
                match blocks {
                    0 => "nothing stops this pipeline".to_string(),
                    1 => "one of them stops this pipeline".into(),
                    n => format!("{n} of them stop this pipeline"),
                }
            );
            let help = HelpRegistry::builtin();
            for f in &findings {
                let name = help.get(&format!("rule.{}", f.rule_id)).map(|e| e.name.clone()).unwrap_or_default();
                println!("  [{}] {} {} (step {}): {}", f.severity.label(), f.rule_id, name, f.step_id, f.message);
            }
            println!("Some rules look at the results, such as the rhythm of the heart. They are checked when the pipeline runs.");
            Ok(())
        })(),
        Cmd::Run { pipeline, file, fs, channel, out, robust, strategy, max_variants, verbose } => {
            cmd_run(&pipeline, &file, fs, channel, out, robust, strategy, max_variants, verbose)
        }
        Cmd::Plot { pipeline, file, fs, channel, out, dark } => cmd_plot(&pipeline, &file, fs, channel, &out, dark),
        Cmd::Batch { pipeline, dir, out, fs } => cmd_batch(&pipeline, &dir, &out, fs),
        Cmd::ExportPython { pipeline, out } => (|| {
            let p = load_pipeline(&pipeline)?;
            let script = export::python_script(&p, None);
            match out {
                Some(path) => {
                    std::fs::write(&path, script).map_err(|e| e.to_string())?;
                    println!("Wrote {}", path.display());
                }
                None => print!("{script}"),
            }
            Ok(())
        })(),
        Cmd::Synth { kind, duration, fs, hr, noise, ectopic, mains, seed, out } => {
            cmd_synth(&kind, &DemoOptions { duration_s: duration, fs, hr_bpm: hr, noise, ectopic, mains_hz: mains, seed }, &out)
        }
        Cmd::Bench { dir, tolerance_ms, out, method } => cmd_bench(&dir, tolerance_ms, out, &method),
        Cmd::HelpSearch { query } => {
            let q = query.join(" ");
            let hits = HelpRegistry::builtin().search(&q);
            if hits.is_empty() {
                println!("no help entry matches '{q}'");
            }
            for (e, _) in hits.iter().take(8) {
                println!("  {} ({})\n      {}", e.name, e.id, e.what);
            }
            Ok(())
        }
        Cmd::Sync { file_a, file_b, fs, max_offset_s } => cmd_sync(&file_a, &file_b, fs, max_offset_s),
        Cmd::Script { script, file, fs, channel, out, dark, whos } => {
            cmd_script(&script, file.as_deref(), fs, channel.as_deref(), out.as_deref(), dark, whos)
        }
    };
    if let Err(e) = result {
        eprintln!("error: {e}");
        std::process::exit(1);
    }
}
