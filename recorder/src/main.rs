//! Records the tutorials from the real interface.
//!
//! `fiduwave-recorder record --all --out website/media` plays every tutorial without a window and
//! writes a GIF, an MP4, a poster and the times of the captions for each of them.

mod blocks;
mod capture;
mod encode;
mod gifout;
mod mp4;
mod studio;
mod terminal;

use anyhow::{Context, Result, bail};
use clap::{Parser, Subcommand};
use fiduwave_app::raster;
use fiduwave_tour::{TEMPO, Tour, tours};
use std::path::{Path, PathBuf};
use studio::{Card, Studio};

const FPS: u32 = 30;
/// One GIF picture for so many video frames.
const GIF_EVERY: u32 = 2;
/// For one picture the program goes on by so many steps of time. A film runs `TEMPO` times faster than
/// its tutorial was written, and lists, help boxes and double clicks need short steps.
const STEPS: u32 = 2;

/// Seconds in the program from one picture to the next.
const PROGRAM_DT: f64 = TEMPO / FPS as f64;

/// How long GIF picture `k` stands, in hundredths of a second: 15 a second are 7, 7 and 6 of them.
fn gif_delay(k: u32) -> u16 {
    let start = |k: u32| (100 * k * GIF_EVERY + FPS / 2) / FPS;
    (start(k + 1) - start(k)) as u16
}

#[derive(Parser)]
#[command(name = "fiduwave-recorder", about = "Records the Fiduwave tutorials from the real interface")]
struct Cli {
    #[command(subcommand)]
    command: Command,
}

#[derive(Subcommand)]
enum Command {
    /// List the tutorials
    List,
    /// Record tutorials as GIF and MP4
    Record {
        /// Ids of tutorials or of generated block clips
        ids: Vec<String>,
        /// Every tutorial
        #[arg(long)]
        all: bool,
        /// Read more tutorials from this folder (generated block clips)
        #[arg(long)]
        from: Option<PathBuf>,
        #[arg(long, default_value = "website/media")]
        out: PathBuf,
        #[arg(long)]
        no_gif: bool,
        #[arg(long)]
        no_video: bool,
        /// Skip tutorials whose files are newer than their text
        #[arg(long)]
        changed: bool,
        /// H.264 quantizer: lower is better and larger
        #[arg(long, default_value_t = 25)]
        quantizer: u32,
        #[arg(long)]
        jobs: Option<usize>,
    },
    /// Write one short clip for every processing block as tutorial files
    Blocks {
        #[arg(long, default_value = "out/block-tours")]
        out: PathBuf,
    },
    /// Play tutorials quickly without pictures and report every problem
    Check {
        /// Tutorial files or ids; all files of the folder when left out
        tours: Vec<String>,
        #[arg(long, default_value = "tutorials")]
        from: PathBuf,
        /// 1 is how it was written: help boxes and lists then appear as they do in the recording
        #[arg(long, default_value_t = 12.0)]
        speed: f64,
        #[arg(long)]
        jobs: Option<usize>,
    },
    /// All captions of a tutorial with their pictures on one sheet, for reviewing
    Sheet {
        /// Tutorial files or ids
        tours: Vec<String>,
        #[arg(long, default_value = "out/sheets")]
        out: PathBuf,
        #[arg(long, default_value_t = 3)]
        columns: usize,
        #[arg(long)]
        jobs: Option<usize>,
    },
    /// One picture: runs set-up commands and steps, then saves what is on the screen
    Shot {
        /// A tutorial file to play to its end (or to --at seconds)
        #[arg(long)]
        tour: Option<PathBuf>,
        #[arg(long)]
        at: Option<f64>,
        /// Set-up commands separated by semicolons
        #[arg(long, default_value = "")]
        setup: String,
        /// Only the interface, without captions, at this size in points
        #[arg(long)]
        plain: Option<String>,
        out: PathBuf,
    },
}

/// Work through a list with threads of its own. The pool of `rayon` stays free: a tutorial waits for
/// calculations that need that pool, and would wait forever when it occupied it.
fn in_parallel<T: Sync, R: Send>(items: &[T], threads: usize, work: impl Fn(&T) -> R + Sync) -> Vec<R> {
    let next = std::sync::atomic::AtomicUsize::new(0);
    let results: Vec<std::sync::Mutex<Option<R>>> = items.iter().map(|_| std::sync::Mutex::new(None)).collect();
    std::thread::scope(|scope| {
        for _ in 0..threads.clamp(1, items.len().max(1)) {
            scope.spawn(|| {
                loop {
                    let i = next.fetch_add(1, std::sync::atomic::Ordering::Relaxed);
                    let Some(item) = items.get(i) else { break };
                    let r = work(item);
                    *results[i].lock().unwrap() = Some(r);
                }
            });
        }
    });
    results.into_iter().map(|r| r.into_inner().unwrap().expect("every item was worked on")).collect()
}

/// Half of the processors, unless told otherwise.
fn default_jobs() -> usize {
    std::thread::available_parallelism().map(|n| n.get() / 2).unwrap_or(2).max(1)
}

/// Seconds of the title card: long enough to read what the film shows.
fn title_time(tour: &Tour) -> f64 {
    1.1 + 0.25 * tour.learn.len() as f64
}

struct Film {
    seconds: f64,
    captions: Vec<(f64, String)>,
    poster_frame: u32,
}

/// The frame that stands for a film: in the middle of the story, just before the next caption, when
/// its picture has been on the screen for a while.
fn poster(captions: &[(f64, String)], seconds: f64) -> u32 {
    let moment = captions.get(captions.len().div_ceil(2)).map(|c| c.0 - 0.3).unwrap_or(0.6 * seconds);
    (moment.max(0.0) * FPS as f64) as u32
}

fn film(tour: &Tour, gif: Option<&Path>, capture: Option<&Path>, folder: &Path) -> Result<Film> {
    let mut gif = match gif {
        Some(p) => Some(gifout::GifWriter::new(std::io::BufWriter::new(std::fs::File::create(p)?), studio::WIDTH / 2, studio::HEIGHT / 2)?),
        None => None,
    };
    let mut cap = match capture {
        Some(p) => Some(capture::Capture::create(p, studio::WIDTH, studio::HEIGHT, FPS)?),
        None => None,
    };
    let dt = 1.0 / FPS as f64;
    let mut count = 0u32;
    // while the view moves every picture is new and none is looked at for long: half of them, and in
    // the GIF fewer colours, are enough and make the files half as large
    let mut emit = |frame: &raster::Canvas, count: &mut u32, moves: bool| -> Result<()> {
        if let Some(c) = &mut cap {
            if moves && !count.is_multiple_of(2) { c.hold()? } else { c.push(frame, moves)? }
        }
        if let Some(g) = &mut gif {
            let delay = gif_delay(*count / GIF_EVERY);
            if moves && count.is_multiple_of(GIF_EVERY) && !count.is_multiple_of(2 * GIF_EVERY) {
                g.hold(delay);
            } else if count.is_multiple_of(GIF_EVERY) {
                g.push(&frame.halved(), delay, if moves { 48 } else { 255 })?;
            }
        }
        *count += 1;
        Ok(())
    };
    if tour.terminal {
        let captions = terminal::play(tour, folder, FPS, |f| emit(f, &mut count, false))?;
        if let Some(g) = gif {
            g.finish(180)?;
        }
        if let Some(c) = cap {
            c.finish()?;
        }
        let seconds = count as f64 * dt;
        return Ok(Film { seconds, poster_frame: poster(&captions, seconds), captions });
    }
    let mut studio = Studio::new();
    studio.stage.play(tour, 1.0).map_err(anyhow::Error::msg)?;
    // title card over the first picture of the program; the films of the first page do without
    let still = studio.stage.frame(0.0, Vec::new());
    if tour.level != "Film" {
        let hold = title_time(tour);
        studio.compose(still, Card::Title(1.0), false);
        for _ in 0..(hold * FPS as f64) as u32 {
            emit(&studio.frame, &mut count, false)?;
        }
        for i in 0..if tour.cuts { 0 } else { 6 } {
            let next = studio.stage.frame(0.0, Vec::new());
            studio.compose(next, Card::Title(1.0 - (i as f32 + 1.0) / 7.0), false);
            emit(&studio.frame, &mut count, true)?;
        }
    }
    let started = count;
    let mut waited = 0.0;
    let mut cut = 0.0f64;
    loop {
        // short waits are shown as they are; the rest of a long wait is left out and marked
        if studio.stage.is_working() {
            waited += dt;
            if waited > 0.5 {
                let since = std::time::Instant::now();
                while studio.stage.is_working() {
                    std::thread::sleep(std::time::Duration::from_millis(3));
                    studio.stage.pass(0.0, Vec::new());
                    if since.elapsed().as_secs() > 300 {
                        bail!("{}: the program is still busy after five minutes", tour.id);
                    }
                }
                if since.elapsed().as_secs_f64() > 0.7 {
                    cut = 1.6;
                }
            } else {
                std::thread::sleep(std::time::Duration::from_millis(30));
            }
        } else {
            waited = 0.0;
        }
        for _ in 1..STEPS {
            studio.stage.pass(PROGRAM_DT / STEPS as f64, Vec::new());
        }
        let next = studio.stage.frame(PROGRAM_DT / STEPS as f64, Vec::new());
        studio.compose(next, Card::None, cut > 0.0);
        cut -= dt;
        let p = studio.stage.player().context("no tutorial is playing")?;
        emit(&studio.frame, &mut count, p.camera_moves())?;
        if let Some(e) = &p.error {
            bail!("{e}; status: {}", studio.stage.status());
        }
        if p.done {
            break;
        }
        if count > FPS * 300 {
            bail!("{}: longer than five minutes", tour.id);
        }
    }
    let offset = started as f64 * dt;
    let captions: Vec<(f64, String)> = studio.stage.player().unwrap().log.iter().map(|(t, s)| (t / TEMPO + offset, s.clone())).collect();
    for _ in 0..FPS / 2 {
        emit(&studio.frame, &mut count, false)?;
    }
    if let Some(g) = gif {
        g.finish(180)?;
    }
    if let Some(c) = cap {
        c.finish()?;
    }
    let seconds = count as f64 * dt;
    Ok(Film { seconds, poster_frame: poster(&captions, seconds), captions })
}

fn record(list: Vec<Tour>, out: &Path, with_gif: bool, with_video: bool, quantizer: u32, jobs: usize) -> Result<()> {
    let work = out.join("work");
    std::fs::create_dir_all(&work)?;
    let folder = if list.iter().any(|t| t.terminal) { terminal::work_folder(&work.join("signals"))? } else { work.clone() };
    let started = std::time::Instant::now();
    let total = list.len();
    let done = std::sync::atomic::AtomicUsize::new(0);
    // films are made in groups so that captures never fill the disk
    for group in list.chunks(24) {
        let films: Vec<(String, Result<(Film, PathBuf)>)> = in_parallel(group, jobs, |t| {
            let gif = out.join(format!("{}.gif", t.id));
            let cap = work.join(format!("{}.cap", t.id));
            let r = std::panic::catch_unwind(|| film(t, with_gif.then_some(&gif), with_video.then_some(&cap), &folder))
                .unwrap_or_else(|_| Err(anyhow::anyhow!("{}: the program panicked", t.id)));
            let n = done.fetch_add(1, std::sync::atomic::Ordering::Relaxed) + 1;
            match &r {
                Ok(f) => println!("{n}/{total} {} {:.0} s", t.id, f.seconds),
                Err(e) => println!("{n}/{total} {} FAILED: {e}", t.id),
            }
            (t.id.clone(), r.map(|f| (f, cap)))
        });
        let mut jobs = Vec::new();
        let mut failed = Vec::new();
        for (id, r) in films {
            match r {
                Ok((f, cap)) => {
                    let info = serde_json::json!({ "seconds": (f.seconds * 100.0).round() / 100.0, "captions": f.captions.iter().map(|(t, s)| serde_json::json!([(t * 100.0).round() / 100.0, s])).collect::<Vec<_>>() });
                    std::fs::write(out.join(format!("{id}.json")), serde_json::to_string(&info)?)?;
                    if with_video {
                        jobs.push(encode::EncodeJob {
                            capture: cap,
                            video: out.join(format!("{id}.mp4")),
                            poster: out.join(format!("{id}.webp")),
                            poster_frame: f.poster_frame,
                        });
                    }
                }
                Err(e) => failed.push(e.to_string()),
            }
        }
        encode::encode(jobs, quantizer, &work)?;
        if !failed.is_empty() {
            bail!("{} tutorial(s) failed:\n{}", failed.len(), failed.join("\n"));
        }
    }
    let _ = std::fs::remove_dir_all(&work);
    println!("{total} recorded in {:.0} s", started.elapsed().as_secs_f64());
    Ok(())
}

fn newer(a: &Path, b: &Path) -> bool {
    match (a.metadata().and_then(|m| m.modified()), b.metadata().and_then(|m| m.modified())) {
        (Ok(a), Ok(b)) => a > b,
        _ => false,
    }
}

fn main() -> Result<()> {
    match Cli::parse().command {
        Command::List => {
            for t in tours() {
                println!("{:<32} {:<22} {}", t.id, t.group, t.title);
            }
        }
        Command::Record { ids, all, from, out, no_gif, no_video, changed, quantizer, jobs } => {
            std::fs::create_dir_all(&out)?;
            let mut known: Vec<(Tour, PathBuf)> = Vec::new();
            match &from {
                Some(folder) => {
                    let mut files: Vec<PathBuf> = std::fs::read_dir(folder)?
                        .filter_map(|e| e.ok())
                        .map(|e| e.path())
                        .filter(|p| p.extension().is_some_and(|x| x == "tour"))
                        .collect();
                    files.sort();
                    for f in files {
                        let id = f.file_stem().unwrap().to_string_lossy().to_string();
                        known.push((fiduwave_tour::parse(&id, &std::fs::read_to_string(&f)?).map_err(anyhow::Error::msg)?, f));
                    }
                }
                None => known.extend(tours().iter().map(|t| (t.clone(), PathBuf::from("tutorials").join(format!("{}.tour", t.id))))),
            }
            let unknown: Vec<&String> = ids.iter().filter(|id| !known.iter().any(|(t, _)| t.id == **id)).collect();
            if !unknown.is_empty() {
                bail!("there is no tutorial called {unknown:?}");
            }
            let mut list = Vec::new();
            for (t, source) in known {
                if !(all || ids.contains(&t.id)) {
                    continue;
                }
                if changed && newer(&out.join(format!("{}.json", t.id)), &source) && (no_video || out.join(format!("{}.mp4", t.id)).exists()) {
                    continue;
                }
                list.push(t);
            }
            if list.is_empty() {
                println!("nothing to record");
                return Ok(());
            }
            record(list, &out, !no_gif, !no_video, quantizer, jobs.unwrap_or_else(default_jobs))?;
        }
        Command::Blocks { out } => println!("{} block clips in {}", blocks::write_all(&out)?, out.display()),
        Command::Shot { tour, at, setup, plain, out } => shot(tour, at, &setup, plain, &out)?,
        Command::Sheet { tours, out, columns, jobs } => {
            std::fs::create_dir_all(&out)?;
            let results: Vec<Result<()>> = in_parallel(&tours, jobs.unwrap_or_else(default_jobs), |name| sheet(name, &out, columns));
            for r in results {
                if let Err(e) = r {
                    println!("PROBLEM {e}");
                }
            }
        }
        Command::Check { tours, from, speed, jobs } => {
            let list: Vec<String> = if tours.is_empty() {
                let mut all: Vec<String> = std::fs::read_dir(&from)?
                    .filter_map(|e| e.ok())
                    .map(|e| e.path())
                    .filter(|p| p.extension().is_some_and(|x| x == "tour"))
                    .map(|p| p.display().to_string())
                    .collect();
                all.sort();
                all
            } else {
                tours
            };
            let problems: Vec<String> =
                in_parallel(&list, jobs.unwrap_or_else(default_jobs), |name| check(name, speed).err().map(|e| format!("{e:#}")))
                    .into_iter()
                    .flatten()
                    .collect();
            println!("{} tutorials checked, {} with problems", list.len(), problems.len());
            for p in &problems {
                println!("- {p}");
            }
            if !problems.is_empty() {
                std::process::exit(1);
            }
        }
    }
    Ok(())
}

fn shot(tour: Option<PathBuf>, at: Option<f64>, setup: &str, plain: Option<String>, out: &Path) -> Result<()> {
    let commands: Vec<fiduwave_tour::Command> = setup
        .split(';')
        .map(|s| s.trim())
        .filter(|s| !s.is_empty())
        .map(|s| {
            let (verb, argument) = s.split_once(' ').unwrap_or((s, ""));
            fiduwave_tour::Command { verb: verb.into(), argument: argument.trim().into() }
        })
        .collect();
    if let Some(size) = plain {
        let (w, h) = size.split_once('x').context("--plain WIDTHxHEIGHT")?;
        let size = egui::vec2(w.parse()?, h.parse()?);
        let scale = 1.25;
        let mut stage = fiduwave_app::tour::Stage::new(size, scale);
        for c in &commands {
            stage.command(c).map_err(anyhow::Error::msg)?;
        }
        stage.settle();
        let f = stage.frame(0.1, Vec::new());
        let mut textures = raster::Textures::default();
        textures.apply(f.textures);
        let mut canvas = raster::Canvas::new((size.x * scale) as usize, (size.y * scale) as usize, [16, 18, 24]);
        canvas.paint(&f.primitives, &textures, scale, egui::Vec2::ZERO);
        std::fs::write(out, canvas.png())?;
        return Ok(());
    }
    let mut studio = Studio::new();
    for c in &commands {
        studio.stage.command(c).map_err(anyhow::Error::msg)?;
    }
    if let Some(path) = tour {
        let id = path.file_stem().unwrap().to_string_lossy().to_string();
        let t = fiduwave_tour::parse(&id, &std::fs::read_to_string(&path)?).map_err(anyhow::Error::msg)?;
        studio.stage.play(&t, 1.0).map_err(anyhow::Error::msg)?;
        loop {
            while studio.stage.is_working() && studio.stage.time > 0.5 {
                std::thread::sleep(std::time::Duration::from_millis(3));
                studio.stage.pass(0.0, Vec::new());
            }
            studio.stage.pass(1.0 / FPS as f64, Vec::new());
            let p = studio.stage.player().context("no tutorial")?;
            if let Some(e) = &p.error {
                eprintln!("{e}");
                break;
            }
            if p.done || at.is_some_and(|t| studio.stage.time >= t) {
                break;
            }
        }
    }
    let f = studio.stage.frame(0.0, Vec::new());
    studio.compose(f, Card::None, false);
    std::fs::write(out, studio.frame.png())?;
    Ok(())
}

/// Read a tutorial from a file, or take a built-in one.
fn find_tour(name: &str) -> Result<Tour> {
    let path = Path::new(name);
    let path = if path.exists() { path.to_path_buf() } else { PathBuf::from("tutorials").join(format!("{name}.tour")) };
    let id = path.file_stem().context("file name")?.to_string_lossy().to_string();
    fiduwave_tour::parse(&id, &std::fs::read_to_string(&path).with_context(|| path.display().to_string())?).map_err(anyhow::Error::msg)
}

fn sheet(name: &str, out: &Path, columns: usize) -> Result<()> {
    let tour = find_tour(name)?;
    let mut pictures: Vec<raster::Canvas> = Vec::new();
    let mut problem = None;
    if tour.terminal {
        let folder = terminal::work_folder(&out.join(format!("signals-{}", tour.id)))?;
        let mut last: Option<raster::Canvas> = None;
        let mut n = 0u32;
        let log = terminal::play(&tour, &folder, 5, |f| {
            n += 1;
            if n % 8 == 0 {
                pictures.push(f.halved());
            }
            last = Some(f.halved());
            Ok(())
        })?;
        pictures.extend(last);
        println!("{}: {} captions", tour.id, log.len());
        let _ = std::fs::remove_dir_all(&folder);
    } else {
        let mut studio = Studio::new();
        studio.stage.play(&tour, 1.0).map_err(anyhow::Error::msg)?;
        let mut shown = 0;
        loop {
            while studio.stage.is_working() {
                std::thread::sleep(std::time::Duration::from_millis(2));
                studio.stage.pass(0.0, Vec::new());
            }
            // the steps of time of the film, but only every second picture is painted
            studio.stage.pass(1.0 / 30.0, Vec::new());
            let frame = studio.stage.frame(1.0 / 30.0, Vec::new());
            let p = studio.stage.player().context("no tutorial")?;
            let (number, done, error) = (p.caption_number, p.done, p.error.clone());
            // the picture that belongs to a caption is the last one before the next caption
            if number != shown || done || error.is_some() {
                if shown > 0 {
                    pictures.push(studio.frame.halved());
                }
                shown = number;
            }
            studio.compose(frame, Card::None, false);
            if let Some(e) = error {
                pictures.push(studio.frame.halved());
                problem = Some(e);
                break;
            }
            if done {
                break;
            }
        }
        println!("{}: {} captions, {:.0} s", tour.id, shown, studio.stage.time / TEMPO + title_time(&tour));
    }
    let (w, h) = (pictures[0].w, pictures[0].h);
    let columns = columns.min(pictures.len());
    let rows = pictures.len().div_ceil(columns);
    let gap = 6;
    let mut all = raster::Canvas::new(columns * (w + gap), rows * (h + gap), [90, 94, 104]);
    for (i, p) in pictures.iter().enumerate() {
        let (x0, y0) = ((i % columns) * (w + gap), (i / columns) * (h + gap));
        for y in 0..h {
            let to = (y0 + y) * all.w + x0;
            all.px[to..to + w].copy_from_slice(&p.px[y * w..(y + 1) * w]);
        }
    }
    let file = out.join(format!("{}.png", tour.id));
    std::fs::write(&file, all.png())?;
    match problem {
        Some(e) => bail!("{e}"),
        None => Ok(()),
    }
}

/// Play one tutorial without painting.
fn check(name: &str, speed: f64) -> Result<()> {
    let tour = find_tour(name)?;
    if tour.terminal {
        let folder = terminal::work_folder(&std::env::temp_dir().join(format!("fiduwave-check-{}-{}", std::process::id(), tour.id)))?;
        let r = terminal::check(&tour, &folder);
        let _ = std::fs::remove_dir_all(&folder);
        return r;
    }
    std::panic::catch_unwind(|| -> Result<()> {
        let mut stage = fiduwave_app::tour::Stage::new(studio::APP, 1.0);
        stage.play(&tour, speed).map_err(anyhow::Error::msg)?;
        loop {
            if stage.is_working() {
                std::thread::sleep(std::time::Duration::from_millis(2));
                stage.pass(0.0, Vec::new());
                continue;
            }
            stage.pass(1.0 / 30.0, Vec::new());
            let p = stage.player().context("no tutorial")?;
            if let Some(e) = &p.error {
                bail!("{e}; status: {}; {}", stage.status(), stage.troubles.join("; "));
            }
            if p.done {
                if !tour.expects_trouble && !stage.troubles.is_empty() {
                    bail!("{}.tour: {}", tour.id, stage.troubles.join("; "));
                }
                return Ok(());
            }
            if stage.time > 900.0 {
                bail!("{}: does not end", tour.id);
            }
        }
    })
    .unwrap_or_else(|_| Err(anyhow::anyhow!("{}: the program panicked", tour.id)))
}
