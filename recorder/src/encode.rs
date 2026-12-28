//! Turns captures into MP4 files and posters with the encoders of a locally installed Chrome or Edge.
//! The browser runs hidden, talks only to this program on 127.0.0.1 and leaves nothing behind.

use crate::mp4::{Sample, Track};
use anyhow::{Context, Result, anyhow, bail};
use std::collections::VecDeque;
use std::io::{BufRead, BufReader, Read, Write};
use std::net::{TcpListener, TcpStream};
use std::path::{Path, PathBuf};
use std::sync::{Arc, Mutex};
use std::time::{Duration, Instant};

pub struct EncodeJob {
    pub capture: PathBuf,
    pub video: PathBuf,
    pub poster: PathBuf,
    /// Frame shown as the still picture.
    pub poster_frame: u32,
}

const PAGE: &str = r#"<!doctype html><meta charset="utf-8"><title>encoder</title><script>
const code = document.currentScript;
const work = `
async function configure(w, h, fps, quantizer) {
  const base = {codec: 'avc1.640028', avc: {format: 'avc'}, width: w, height: h, framerate: fps, latencyMode: 'quality', contentHint: 'text', hardwareAcceleration: 'prefer-software'};
  // an encoder without quantizers gets a rate instead: six steps halve it
  const bitrate = Math.round(6000000 * Math.pow(2, (25 - quantizer) / 6));
  for (const extra of [{bitrateMode: 'quantizer'}, {bitrateMode: 'variable', bitrate}]) {
    const config = {...base, ...extra};
    try { if ((await VideoEncoder.isConfigSupported(config)).supported) return config; } catch (e) {}
  }
  throw new Error('no encoder for ' + base.codec);
}
async function encode(job) {
  const buffer = await (await fetch('/capture/' + job.id)).arrayBuffer();
  const view = new DataView(buffer);
  let at = 4;
  const u32 = () => { const v = view.getUint32(at, true); at += 4; return v; };
  const u16 = () => { const v = view.getUint16(at, true); at += 2; return v; };
  const w = u32(), h = u32(), fps = u32();
  const canvas = new OffscreenCanvas(w, h);
  const ctx = canvas.getContext('2d', {alpha: false});
  const chunks = [];
  let config = null, failure = null, poster = null;
  const encoder = new VideoEncoder({
    output: (chunk, meta) => {
      if (meta && meta.decoderConfig && meta.decoderConfig.description) config = meta.decoderConfig;
      const data = new Uint8Array(chunk.byteLength);
      chunk.copyTo(data);
      chunks.push({frame: Math.round(chunk.timestamp * fps / 1e6), key: chunk.type === 'key', data});
    },
    error: e => { failure = e; },
  });
  const settings = await configure(w, h, fps, job.quantizer);
  encoder.configure(settings);
  let frame = 0, sent = -1000, lastKey = -1000, changed = -1000, coarse = false;
  while (at < buffer.byteLength) {
    const head = u32();
    const moves = head >= 2147483648, n = moves ? head - 2147483648 : head;
    if (n) {
      const rects = [];
      for (let i = 0; i < n; i++) rects.push([u16(), u16(), u16(), u16()]);
      const rawLength = u32(), packed = u32();
      const stream = new Blob([new Uint8Array(buffer, at, packed)]).stream().pipeThrough(new DecompressionStream('deflate-raw'));
      const raw = await new Response(stream).arrayBuffer();
      if (raw.byteLength !== rawLength) throw new Error('damaged capture');
      at += packed;
      let from = 0;
      for (const [x, y, rw, rh] of rects) {
        ctx.putImageData(new ImageData(new Uint8ClampedArray(raw, from, rw * rh * 4), rw, rh), x, y);
        from += rw * rh * 4;
      }
    }
    // a picture that stays is sent again a few times: the encoder uses that to draw it finely
    if (n) changed = frame;
    if (n || [3, 7, 13, 21].includes(frame - changed) || frame - sent >= fps) {
      // pictures of a moving view are seen for a moment only: they get a sixth of the rate
      if (n && moves !== coarse) {
        coarse = moves;
        if (settings.bitrate) encoder.configure({...settings, bitrate: Math.round(settings.bitrate / (coarse ? 6 : 1))});
      }
      const image = new VideoFrame(canvas, {timestamp: Math.round(frame * 1e6 / fps), alpha: 'discard'});
      const keyFrame = frame - lastKey >= fps * 5;
      if (keyFrame) lastKey = frame;
      encoder.encode(image, settings.bitrateMode === 'quantizer' ? {keyFrame, avc: {quantizer: job.quantizer + (coarse ? 10 : 0)}} : {keyFrame});
      image.close();
      sent = frame;
      while (encoder.encodeQueueSize > 6 && !failure) await new Promise(r => setTimeout(r, 2));
    }
    if (failure) throw failure;
    if (frame === job.poster) poster = canvas.transferToImageBitmap ? await (async () => {
      const small = new OffscreenCanvas(960, 540);
      const c = small.getContext('2d', {alpha: false});
      c.imageSmoothingQuality = 'high';
      c.drawImage(canvas, 0, 0, 960, 540);
      return new Uint8Array(await (await small.convertToBlob({type: 'image/webp', quality: 0.86})).arrayBuffer());
    })() : null;
    frame++;
  }
  await encoder.flush();
  encoder.close();
  if (failure) throw failure;
  const description = config && config.description ? new Uint8Array(config.description.buffer || config.description) : new Uint8Array(0);
  const head = new TextEncoder().encode(JSON.stringify({
    w, h, fps, frames: frame, mode: settings.bitrateMode, color: config && config.colorSpace || null,
    config: description.length, poster: poster ? poster.length : 0,
    chunks: chunks.map(c => [c.frame, c.key ? 1 : 0, c.data.length]),
  }));
  const size = new Uint8Array(4);
  new DataView(size.buffer).setUint32(0, head.length, true);
  await fetch('/result/' + job.id, {method: 'POST', body: new Blob([size, head, description, poster || new Uint8Array(0), ...chunks.map(c => c.data)])});
}
onmessage = async () => {
  for (;;) {
    const r = await fetch('/next');
    if (r.status === 204) break;
    const job = await r.json();
    try { await encode(job); } catch (e) { await fetch('/error/' + job.id, {method: 'POST', body: String(e && e.stack || e)}); }
  }
  postMessage('done');
};`;
addEventListener('load', async () => {
  const lanes = LANES;
  const url = URL.createObjectURL(new Blob([work.replaceAll("'/", "'" + location.origin + "/")], {type: 'text/javascript'}));
  await Promise.all(Array.from({length: lanes}, () => new Promise(done => { const w = new Worker(url); w.onmessage = done; w.postMessage(0); })));
  await fetch('/finished', {method: 'POST'});
});
</script>"#;

struct Shared {
    waiting: VecDeque<usize>,
    jobs: Vec<EncodeJob>,
    problems: Vec<String>,
    /// Connections that broke. The browser drops some when it ends, so they only matter when a video
    /// is missing.
    broken: Vec<String>,
    finished: bool,
    written: usize,
    last_sign: Instant,
}

fn browser() -> Result<PathBuf> {
    let roots = ["ProgramFiles", "ProgramFiles(x86)", "LOCALAPPDATA"].iter().filter_map(std::env::var_os).map(PathBuf::from);
    for root in roots {
        for tail in ["Google/Chrome/Application/chrome.exe", "Microsoft/Edge/Application/msedge.exe"] {
            let p = root.join(tail);
            if p.exists() {
                return Ok(p);
            }
        }
    }
    for p in ["/usr/bin/google-chrome", "/usr/bin/chromium", "/Applications/Google Chrome.app/Contents/MacOS/Google Chrome"] {
        if Path::new(p).exists() {
            return Ok(p.into());
        }
    }
    bail!("videos need Google Chrome or Microsoft Edge on this computer (GIF files do not)")
}

fn respond(mut s: &TcpStream, status: &str, kind: &str, body: &[u8]) -> std::io::Result<()> {
    write!(s, "HTTP/1.1 {status}\r\nContent-Type: {kind}\r\nContent-Length: {}\r\nConnection: close\r\n\r\n", body.len())?;
    s.write_all(body)
}

fn serve(stream: TcpStream, shared: &Mutex<Shared>, quantizer: u32, lanes: usize) -> Result<()> {
    let mut reader = BufReader::new(stream.try_clone()?);
    let mut line = String::new();
    reader.read_line(&mut line)?;
    let mut parts = line.split_whitespace();
    let (method, path) = (parts.next().unwrap_or("").to_string(), parts.next().unwrap_or("").to_string());
    let mut length = 0usize;
    loop {
        let mut header = String::new();
        if reader.read_line(&mut header)? == 0 || header.trim().is_empty() {
            break;
        }
        if let Some(v) = header.to_ascii_lowercase().strip_prefix("content-length:") {
            length = v.trim().parse()?;
        }
    }
    let mut body = vec![0u8; length];
    reader.read_exact(&mut body)?;
    shared.lock().unwrap().last_sign = Instant::now();
    let id = path.rsplit('/').next().and_then(|n| n.parse::<usize>().ok());
    match (method.as_str(), path.split('/').nth(1).unwrap_or("")) {
        ("GET", "") => respond(&stream, "200 OK", "text/html", PAGE.replace("LANES", &lanes.to_string()).as_bytes())?,
        ("GET", "next") => {
            let mut s = shared.lock().unwrap();
            match s.waiting.pop_front() {
                Some(i) => {
                    let text = format!("{{\"id\":{i},\"poster\":{},\"quantizer\":{quantizer}}}", s.jobs[i].poster_frame);
                    drop(s);
                    respond(&stream, "200 OK", "application/json", text.as_bytes())?;
                }
                None => {
                    drop(s);
                    respond(&stream, "204 No Content", "text/plain", b"")?;
                }
            }
        }
        ("GET", "capture") => {
            let file = shared.lock().unwrap().jobs[id.context("id")?].capture.clone();
            respond(&stream, "200 OK", "application/octet-stream", &std::fs::read(file)?)?;
        }
        ("POST", "result") => {
            let i = id.context("id")?;
            let outcome = {
                let s = shared.lock().unwrap();
                let job = &s.jobs[i];
                (job.video.clone(), job.poster.clone(), job.capture.clone())
            };
            let result = store(&body, &outcome.0, &outcome.1);
            respond(&stream, "200 OK", "text/plain", b"")?;
            let mut s = shared.lock().unwrap();
            match result {
                Ok(()) => {
                    s.written += 1;
                    let _ = std::fs::remove_file(outcome.2);
                }
                Err(e) => s.problems.push(format!("{}: {e}", outcome.0.display())),
            }
        }
        ("POST", "error") => {
            let mut s = shared.lock().unwrap();
            let name = s.jobs[id.context("id")?].video.display().to_string();
            s.problems.push(format!("{name}: {}", String::from_utf8_lossy(&body)));
            drop(s);
            respond(&stream, "200 OK", "text/plain", b"")?;
        }
        ("POST", "finished") => {
            shared.lock().unwrap().finished = true;
            respond(&stream, "200 OK", "text/plain", b"")?;
        }
        _ => respond(&stream, "404 Not Found", "text/plain", b"")?,
    }
    Ok(())
}

/// Unpack the answer of the browser and write the MP4 file and the poster.
fn store(body: &[u8], video: &Path, poster: &Path) -> Result<()> {
    let n = u32::from_le_bytes(body.get(..4).context("empty answer")?.try_into()?) as usize;
    let head: serde_json::Value = serde_json::from_slice(&body[4..4 + n])?;
    let number = |k: &str| head[k].as_u64().unwrap_or(0) as usize;
    let mut at = 4 + n;
    let mut take = |len: usize| {
        let part = body.get(at..at + len).ok_or_else(|| anyhow!("short answer"));
        at += len;
        part
    };
    let config = take(number("config"))?.to_vec();
    let picture = take(number("poster"))?;
    if !picture.is_empty() {
        std::fs::write(poster, picture)?;
    }
    let list = head["chunks"].as_array().context("chunks")?;
    let mut samples = Vec::new();
    for (i, c) in list.iter().enumerate() {
        let get = |k: usize| c[k].as_u64().unwrap_or(0);
        let next = list.get(i + 1).map(|d| d[0].as_u64().unwrap_or(0)).unwrap_or(number("frames") as u64);
        samples.push(Sample { frames: (next - get(0)).max(1) as u32, key: get(1) == 1, data: take(get(2) as usize)?.to_vec() });
    }
    if samples.is_empty() {
        bail!("the encoder returned no pictures");
    }
    let name = |k: &str| head["color"][k].as_str().unwrap_or("").to_string();
    let color = (
        1,
        match name("transfer").as_str() {
            "iec61966-2-1" => 13,
            _ => 1,
        },
        match name("matrix").as_str() {
            "smpte170m" | "bt470bg" => 6,
            _ => 1,
        },
    );
    let track = Track { width: number("w") as u16, height: number("h") as u16, fps: number("fps") as u32, config, color, samples };
    std::fs::write(video, track.to_mp4())?;
    Ok(())
}

/// Encode everything; captures are deleted when their video is written.
pub fn encode(jobs: Vec<EncodeJob>, quantizer: u32, work: &Path) -> Result<()> {
    if jobs.is_empty() {
        return Ok(());
    }
    let count = jobs.len();
    let program = browser()?;
    // every lane holds a whole film and an encoder of full size: one lane is slower, but never fills the
    // memory of a computer on which other work goes on
    let lanes = std::env::var("FIDUWAVE_ENCODE_LANES").ok().and_then(|v| v.parse::<usize>().ok()).unwrap_or(1).clamp(1, count.min(6));
    let listener = TcpListener::bind("127.0.0.1:0")?;
    listener.set_nonblocking(true)?;
    let address = format!("http://{}/", listener.local_addr()?);
    let shared = Arc::new(Mutex::new(Shared {
        waiting: (0..count).collect(),
        jobs,
        problems: Vec::new(),
        broken: Vec::new(),
        finished: false,
        written: 0,
        last_sign: Instant::now(),
    }));
    let profile = work.join(format!("browser-{}", std::process::id()));
    let mut child = std::process::Command::new(&program)
        .args([
            "--headless=new",
            "--no-first-run",
            "--disable-background-networking",
            "--disable-sync",
            "--disable-component-update",
            "--disable-default-apps",
            "--disable-extensions",
        ])
        .arg(format!("--user-data-dir={}", profile.display()))
        .arg(&address)
        .stdin(std::process::Stdio::null())
        .stdout(std::process::Stdio::null())
        .stderr(std::process::Stdio::null())
        .spawn()
        .with_context(|| format!("starting {}", program.display()))?;
    let outcome = loop {
        match listener.accept() {
            Ok((stream, _)) => {
                stream.set_nonblocking(false)?;
                let shared = shared.clone();
                std::thread::spawn(move || {
                    if let Err(e) = serve(stream, &shared, quantizer, lanes) {
                        shared.lock().unwrap().broken.push(e.to_string());
                    }
                });
            }
            Err(e) if e.kind() == std::io::ErrorKind::WouldBlock => std::thread::sleep(Duration::from_millis(5)),
            Err(e) => break Err(e.into()),
        }
        let s = shared.lock().unwrap();
        if s.finished {
            break Ok(());
        }
        if s.last_sign.elapsed() > Duration::from_secs(240) {
            break Err(anyhow!("the browser did not answer for four minutes"));
        }
        drop(s);
        // a browser that ran out of memory ends without a word
        if let Ok(Some(status)) = child.try_wait() {
            break Err(anyhow!("the browser ended before the videos were done ({status}); is the memory of the computer full?"));
        }
    };
    let _ = child.kill();
    let _ = child.wait();
    std::thread::sleep(Duration::from_millis(300));
    let _ = std::fs::remove_dir_all(&profile);
    outcome?;
    let s = shared.lock().unwrap();
    if !s.problems.is_empty() || s.written != count {
        let problems: Vec<&str> = s.problems.iter().chain(&s.broken).map(|p| p.as_str()).collect();
        bail!("{} of {count} videos written; problems: {}", s.written, problems.join("; "));
    }
    Ok(())
}
