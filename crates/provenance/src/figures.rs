//! Vector export of figures (B11): a self-contained SVG writer for the figures assembled from the
//! plot blocks: subplots, linear/log axes with nice ticks, titles and labels, legend, colour bar,
//! every series kind, images, polar axes, reference lines and text, at journal sizes in mm.

use fiduwave_pipeline::colormap;
use fiduwave_pipeline::value::{Bounds3, Figure, PlotAxes, PlotSeries, SeriesKind, frame3, project3, surface_quads};
use std::fmt::Write;

const PX_PER_MM: f64 = 96.0 / 25.4;

fn esc(s: &str) -> String {
    s.replace('&', "&amp;").replace('<', "&lt;").replace('>', "&gt;").replace('"', "&quot;")
}

fn rgb(c: [u8; 3]) -> String {
    format!("#{:02x}{:02x}{:02x}", c[0], c[1], c[2])
}

fn dash(style: &str) -> &'static str {
    match style {
        "dashed" => " stroke-dasharray=\"6,4\"",
        "dotted" => " stroke-dasharray=\"1.5,3\"",
        "dashdot" => " stroke-dasharray=\"6,3,1.5,3\"",
        _ => "",
    }
}

/// "Nice" tick positions covering [lo, hi] with about `n` ticks.
pub fn nice_ticks(lo: f64, hi: f64, n: usize) -> Vec<f64> {
    if !(hi > lo) || !lo.is_finite() || !hi.is_finite() {
        return vec![lo];
    }
    let raw = (hi - lo) / n.max(2) as f64;
    let mag = 10f64.powf(raw.log10().floor());
    let r = raw / mag;
    let step = if r < 1.5 {
        1.0
    } else if r < 3.0 {
        2.0
    } else if r < 7.0 {
        5.0
    } else {
        10.0
    } * mag;
    let first = (lo / step).ceil();
    let last = (hi / step).floor();
    let mut out = Vec::new();
    let mut k = first;
    while k <= last + 1e-9 {
        // round to the step's precision so that labels do not show 0.6000000000000001
        let v = k * step;
        let digits = (-(step.log10().floor()) as i32 + 1).clamp(0, 12);
        let f = 10f64.powi(digits);
        out.push((v * f).round() / f);
        k += 1.0;
    }
    out
}

/// Decade ticks (as log10 exponents) for a log axis, thinned to at most 8.
pub fn log_ticks(lo: f64, hi: f64) -> Vec<f64> {
    if !(hi > lo) {
        return vec![lo];
    }
    let (a, b) = (lo.ceil() as i64, hi.floor() as i64);
    if b < a {
        return nice_ticks(lo, hi, 4);
    }
    let step = (((b - a + 1) as f64) / 8.0).ceil().max(1.0) as i64;
    (a..=b).step_by(step as usize).map(|e| e as f64).collect()
}

fn fmt_tick(v: f64) -> String {
    if v == 0.0 {
        return "0".into();
    }
    let a = v.abs();
    if (1e-3..1e6).contains(&a) {
        let s = format!("{:.4}", v);
        let s = s.trim_end_matches('0').trim_end_matches('.').to_string();
        s
    } else {
        format!("{:.2e}", v)
    }
}

fn fmt_log_tick(exp: f64) -> String {
    if (exp - exp.round()).abs() < 1e-9 {
        let e = exp.round() as i32;
        if (-3..=5).contains(&e) { fmt_tick(10f64.powi(e)) } else { format!("1e{e}") }
    } else {
        fmt_tick(10f64.powf(exp))
    }
}

/// Data range of an axes (after log transform), including reference lines.
fn ranges(ax: &PlotAxes) -> ((f64, f64), (f64, f64)) {
    if ax.view3d.is_some() {
        // projected unit cube plus room for the axis labels
        return ((-1.0, 1.0), (-0.95, 0.95));
    }
    let mut x0 = f64::INFINITY;
    let mut x1 = f64::NEG_INFINITY;
    let mut y0 = f64::INFINITY;
    let mut y1 = f64::NEG_INFINITY;
    let tx = |v: f64| if ax.x_log { if v > 0.0 { v.log10() } else { f64::NAN } } else { v };
    let ty = |v: f64| if ax.y_log { if v > 0.0 { v.log10() } else { f64::NAN } } else { v };
    let (wx0, wx1) = ax.xlim.unwrap_or((f64::NEG_INFINITY, f64::INFINITY));
    for s in &ax.series {
        let (xs, ys) = polar_or_cartesian(ax, s);
        for (x, y) in xs.iter().zip(&ys) {
            let inside = ax.polar || (*x >= wx0 && *x <= wx1);
            let (x, y) = (tx(*x), ty(*y));
            if x.is_finite() {
                x0 = x0.min(x);
                x1 = x1.max(x);
            }
            if y.is_finite() && inside {
                y0 = y0.min(y);
                y1 = y1.max(y);
            }
        }
        if matches!(s.kind, SeriesKind::Bar | SeriesKind::Histogram | SeriesKind::Stem | SeriesKind::Area) && !ax.y_log && !ax.polar {
            y0 = y0.min(0.0);
            y1 = y1.max(0.0);
        }
        if s.kind == SeriesKind::BarH {
            let w = s.extra.first().copied().unwrap_or(0.8);
            x0 = x0.min(tx(0.0));
            x1 = x1.max(tx(0.0));
            for y in &s.y {
                y0 = y0.min(ty(y - 0.5 * w));
                y1 = y1.max(ty(y + 0.5 * w));
            }
        }
        if s.kind == SeriesKind::Band && !ax.polar {
            for low in s.extra.iter().map(|v| ty(*v)).filter(|v| v.is_finite()) {
                y0 = y0.min(low);
            }
        }
        if s.kind == SeriesKind::ErrorBar {
            for ((y, e), _) in s.y.iter().zip(&s.extra).zip(&s.x) {
                y0 = y0.min(ty(y - e));
                y1 = y1.max(ty(y + e));
            }
        }
        if s.kind == SeriesKind::BoxPlot {
            for (x, c) in s.x.iter().zip(s.extra.chunks(5)) {
                if c.len() >= 4 {
                    y0 = y0.min(ty(c[2]));
                    y1 = y1.max(ty(c[3]));
                    let w = c.get(4).copied().unwrap_or(0.6);
                    x0 = x0.min(tx(x - 0.6 * w));
                    x1 = x1.max(tx(x + 0.6 * w));
                }
            }
        }
        if s.kind == SeriesKind::Pie {
            x0 = x0.min(-1.6);
            x1 = x1.max(1.6);
            y0 = y0.min(-1.3);
            y1 = y1.max(1.3);
        }
        if s.kind == SeriesKind::Quiver {
            for ((x, y), uv) in s.x.iter().zip(&s.y).zip(s.extra.chunks(2)) {
                if uv.len() == 2 {
                    x0 = x0.min(tx(x + uv[0]));
                    x1 = x1.max(tx(x + uv[0]));
                    y0 = y0.min(ty(y + uv[1]));
                    y1 = y1.max(ty(y + uv[1]));
                }
            }
        }
        if let (SeriesKind::Bar | SeriesKind::Histogram, Some(w)) = (s.kind, s.extra.first()) {
            if !ax.polar {
                x0 = x0.min(tx(s.x.iter().copied().fold(f64::INFINITY, f64::min) - 0.5 * w));
                x1 = x1.max(tx(s.x.iter().copied().fold(f64::NEG_INFINITY, f64::max) + 0.5 * w));
            }
        }
    }
    if let Some(m) = &ax.image {
        let (ix0, ix1) = if m.x.len() >= 2 { (m.x[0], m.x[m.x.len() - 1]) } else { (0.0, m.cols as f64) };
        let (iy0, iy1) = if m.y.len() >= 2 { (m.y[0], m.y[m.y.len() - 1]) } else { (0.0, m.rows as f64) };
        let (ix0, ix1, iy0, iy1) = (tx(ix0), tx(ix1), ty(iy0), ty(iy1));
        if ix0.is_finite() && ix1.is_finite() {
            x0 = x0.min(ix0.min(ix1));
            x1 = x1.max(ix0.max(ix1));
        }
        if iy0.is_finite() && iy1.is_finite() {
            y0 = y0.min(iy0.min(iy1));
            y1 = y1.max(iy0.max(iy1));
        }
    }
    for (v, _) in &ax.vlines {
        x0 = x0.min(tx(*v));
        x1 = x1.max(tx(*v));
    }
    for (v, _) in &ax.hlines {
        y0 = y0.min(ty(*v));
        y1 = y1.max(ty(*v));
    }
    if !x0.is_finite() || !x1.is_finite() {
        x0 = 0.0;
        x1 = 1.0;
    }
    if !y0.is_finite() || !y1.is_finite() {
        y0 = 0.0;
        y1 = 1.0;
    }
    if x1 <= x0 {
        x1 = x0 + 1.0;
    }
    if y1 <= y0 {
        y1 = y0 + 1.0;
    }
    // margins (none for images, so that pixels fill the axes)
    let (mx, my) = if ax.image.is_some() { (0.0, 0.0) } else { (0.02 * (x1 - x0), 0.05 * (y1 - y0)) };
    let xr = ax.xlim.map(|(a, b)| (tx(a), tx(b))).unwrap_or((x0 - mx, x1 + mx));
    let yr = ax.ylim.map(|(a, b)| (ty(a), ty(b))).unwrap_or((y0 - my, y1 + my));
    if ax.polar || ax.equal_aspect {
        // same span on both axes
        let span = (xr.1 - xr.0).max(yr.1 - yr.0);
        let cx = 0.5 * (xr.0 + xr.1);
        let cy = 0.5 * (yr.0 + yr.1);
        return ((cx - 0.5 * span, cx + 0.5 * span), (cy - 0.5 * span, cy + 0.5 * span));
    }
    (xr, yr)
}

/// Series coordinates: polar axes convert (angle, radius) to Cartesian.
fn polar_or_cartesian(ax: &PlotAxes, s: &PlotSeries) -> (Vec<f64>, Vec<f64>) {
    if ax.polar {
        let xs: Vec<f64> = s.x.iter().zip(&s.y).map(|(t, r)| r * t.cos()).collect();
        let ys: Vec<f64> = s.x.iter().zip(&s.y).map(|(t, r)| r * t.sin()).collect();
        (xs, ys)
    } else {
        (s.x.clone(), s.y.clone())
    }
}

struct Area {
    left: f64,
    top: f64,
    width: f64,
    height: f64,
}

struct Mapper {
    area: Area,
    xr: (f64, f64),
    yr: (f64, f64),
    x_log: bool,
    y_log: bool,
}

impl Mapper {
    fn x(&self, v: f64) -> f64 {
        let v = if self.x_log { v.max(1e-300).log10() } else { v };
        self.area.left + (v - self.xr.0) / (self.xr.1 - self.xr.0) * self.area.width
    }
    fn y(&self, v: f64) -> f64 {
        let v = if self.y_log { v.max(1e-300).log10() } else { v };
        self.area.top + self.area.height - (v - self.yr.0) / (self.yr.1 - self.yr.0) * self.area.height
    }
}

fn marker_svg(out: &mut String, marker: &str, x: f64, y: f64, size: f64, color: &str) {
    let r = size * 0.5;
    match marker {
        "o" => {
            let _ = write!(out, "<circle cx=\"{x:.2}\" cy=\"{y:.2}\" r=\"{r:.2}\" fill=\"none\" stroke=\"{color}\" stroke-width=\"1\"/>");
        }
        "." => {
            let _ = write!(out, "<circle cx=\"{x:.2}\" cy=\"{y:.2}\" r=\"{:.2}\" fill=\"{color}\"/>", r * 0.5);
        }
        "+" => {
            let _ =
                write!(out, "<path d=\"M{:.2} {y:.2}H{:.2}M{x:.2} {:.2}V{:.2}\" stroke=\"{color}\" stroke-width=\"1\"/>", x - r, x + r, y - r, y + r);
        }
        "x" => {
            let _ = write!(
                out,
                "<path d=\"M{:.2} {:.2}L{:.2} {:.2}M{:.2} {:.2}L{:.2} {:.2}\" stroke=\"{color}\" stroke-width=\"1\"/>",
                x - r,
                y - r,
                x + r,
                y + r,
                x - r,
                y + r,
                x + r,
                y - r
            );
        }
        "*" => {
            let _ = write!(
                out,
                "<path d=\"M{:.2} {y:.2}H{:.2}M{x:.2} {:.2}V{:.2}M{:.2} {:.2}L{:.2} {:.2}M{:.2} {:.2}L{:.2} {:.2}\" stroke=\"{color}\" stroke-width=\"1\"/>",
                x - r,
                x + r,
                y - r,
                y + r,
                x - r * 0.7,
                y - r * 0.7,
                x + r * 0.7,
                y + r * 0.7,
                x - r * 0.7,
                y + r * 0.7,
                x + r * 0.7,
                y - r * 0.7
            );
        }
        "s" => {
            let _ = write!(
                out,
                "<rect x=\"{:.2}\" y=\"{:.2}\" width=\"{:.2}\" height=\"{:.2}\" fill=\"none\" stroke=\"{color}\" stroke-width=\"1\"/>",
                x - r,
                y - r,
                2.0 * r,
                2.0 * r
            );
        }
        "d" => {
            let _ = write!(
                out,
                "<path d=\"M{x:.2} {:.2}L{:.2} {y:.2}L{x:.2} {:.2}L{:.2} {y:.2}Z\" fill=\"none\" stroke=\"{color}\" stroke-width=\"1\"/>",
                y - r,
                x + r,
                y + r,
                x - r
            );
        }
        "^" => {
            let _ = write!(
                out,
                "<path d=\"M{x:.2} {:.2}L{:.2} {:.2}L{:.2} {:.2}Z\" fill=\"none\" stroke=\"{color}\" stroke-width=\"1\"/>",
                y - r,
                x + r,
                y + r,
                x - r,
                y + r
            );
        }
        "v" => {
            let _ = write!(
                out,
                "<path d=\"M{x:.2} {:.2}L{:.2} {:.2}L{:.2} {:.2}Z\" fill=\"none\" stroke=\"{color}\" stroke-width=\"1\"/>",
                y + r,
                x + r,
                y - r,
                x - r,
                y - r
            );
        }
        _ => {}
    }
}

fn draw_series(out: &mut String, ax: &PlotAxes, m: &Mapper, s: &PlotSeries, clip: &str) {
    let color = rgb(s.style.color.unwrap_or([0, 114, 189]));
    let width = s.style.width as f64;
    let alpha = s.style.alpha.clamp(0.0, 1.0);
    let (xs, ys) = polar_or_cartesian(ax, s);
    // only what is inside the axes, reduced to what the figure can show
    let (wx0, wx1) = if ax.polar {
        (f64::NEG_INFINITY, f64::INFINITY)
    } else if ax.x_log {
        (10f64.powf(m.xr.0), 10f64.powf(m.xr.1))
    } else {
        (m.xr.0, m.xr.1)
    };
    let columns = (m.area.width * 2.0) as usize;
    let reduced: Vec<[f64; 2]> = if matches!(s.kind, SeriesKind::Line | SeriesKind::Stairs | SeriesKind::Area | SeriesKind::Scatter) && !ax.polar {
        fiduwave_pipeline::decimate_series(&xs, &ys, wx0, wx1, columns.max(200))
    } else {
        xs.iter().zip(&ys).map(|(x, y)| [*x, *y]).collect()
    };
    let pts: Vec<(f64, f64)> = reduced.iter().filter(|p| p[0].is_finite() && p[1].is_finite()).map(|p| (m.x(p[0]), m.y(p[1]))).collect();
    let _ = write!(out, "<g clip-path=\"url(#{clip})\" opacity=\"{alpha}\">");
    let line_visible = s.style.line != "none";
    match s.kind {
        SeriesKind::Line | SeriesKind::Stairs => {
            if line_visible && pts.len() > 1 {
                let mut d = String::with_capacity(pts.len() * 14);
                // a line stops at missing samples and starts again behind them
                let mut drawing = false;
                for p in &reduced {
                    if !(p[0].is_finite() && p[1].is_finite()) {
                        drawing = false;
                        continue;
                    }
                    let (x, y) = (m.x(p[0]), m.y(p[1]));
                    if !drawing {
                        let _ = write!(d, "M{x:.2} {y:.2}");
                    } else if s.kind == SeriesKind::Stairs {
                        let _ = write!(d, "H{x:.2}V{y:.2}");
                    } else {
                        let _ = write!(d, "L{x:.2} {y:.2}");
                    }
                    drawing = true;
                }
                let _ = write!(
                    out,
                    "<path d=\"{d}\" fill=\"none\" stroke=\"{color}\" stroke-width=\"{width:.2}\" stroke-linejoin=\"round\"{}/>",
                    dash(&s.style.line)
                );
            }
            if s.style.marker != "none" {
                for (x, y) in pts.iter().step_by((pts.len() / 2000).max(1)) {
                    marker_svg(out, &s.style.marker, *x, *y, s.style.marker_size as f64 * 1.5, &color);
                }
            }
        }
        SeriesKind::Scatter => {
            let marker = if s.style.marker == "none" { "o" } else { s.style.marker.as_str() };
            for (x, y) in pts.iter().step_by((pts.len() / 5000).max(1)) {
                marker_svg(out, marker, *x, *y, s.style.marker_size as f64 * 1.5, &color);
            }
        }
        SeriesKind::Stem => {
            let y0 = m.y(if ax.y_log { m.yr.0.exp2() } else { 0.0 });
            for (x, y) in &pts {
                let _ =
                    write!(out, "<line x1=\"{x:.2}\" y1=\"{y0:.2}\" x2=\"{x:.2}\" y2=\"{y:.2}\" stroke=\"{color}\" stroke-width=\"{width:.2}\"/>");
                marker_svg(out, if s.style.marker == "none" { "o" } else { &s.style.marker }, *x, *y, s.style.marker_size as f64 * 1.5, &color);
            }
        }
        SeriesKind::BarH => {
            let w = s.extra.first().copied().unwrap_or(0.8);
            let base = m.x(if ax.x_log { 10f64.powf(m.xr.0) } else { 0.0 });
            for (len, at) in s.x.iter().zip(&s.y) {
                let (ya, yb) = (m.y(at - 0.475 * w), m.y(at + 0.475 * w));
                let xv = m.x(*len);
                let _ = write!(
                    out,
                    "<rect x=\"{:.2}\" y=\"{:.2}\" width=\"{:.2}\" height=\"{:.2}\" fill=\"{color}\" fill-opacity=\"0.6\" stroke=\"{color}\" stroke-width=\"0.8\"/>",
                    xv.min(base),
                    ya.min(yb),
                    (xv - base).abs(),
                    (yb - ya).abs()
                );
            }
        }
        SeriesKind::Bar | SeriesKind::Histogram => {
            let w = s.extra.first().copied().unwrap_or_else(|| if s.x.len() > 1 { 0.8 * (s.x[1] - s.x[0]).abs() } else { 1.0 });
            if ax.polar {
                // wedges of a rose plot
                let (cx, cy) = (m.x(0.0), m.y(0.0));
                for (t, r) in s.x.iter().zip(&s.y) {
                    let (a0, a1) = (t - 0.5 * w, t + 0.5 * w);
                    let (x0, y0) = (m.x(r * a0.cos()), m.y(r * a0.sin()));
                    let (x1, y1) = (m.x(r * a1.cos()), m.y(r * a1.sin()));
                    let rr = (x0 - cx).hypot(y0 - cy);
                    let _ = write!(
                        out,
                        "<path d=\"M{cx:.2} {cy:.2}L{x0:.2} {y0:.2}A{rr:.2} {rr:.2} 0 0 0 {x1:.2} {y1:.2}Z\" fill=\"{color}\" fill-opacity=\"0.6\" stroke=\"{color}\" stroke-width=\"0.8\"/>"
                    );
                }
            } else {
                let base = m.y(if ax.y_log { 10f64.powf(m.yr.0) } else { 0.0 });
                for (x, y) in s.x.iter().zip(&s.y) {
                    let (xa, xb) = (m.x(x - 0.5 * w), m.x(x + 0.5 * w));
                    let yv = m.y(*y);
                    let (top, h) = (yv.min(base), (yv - base).abs());
                    let _ = write!(
                        out,
                        "<rect x=\"{xa:.2}\" y=\"{top:.2}\" width=\"{:.2}\" height=\"{h:.2}\" fill=\"{color}\" fill-opacity=\"0.75\" stroke=\"{color}\" stroke-width=\"0.5\"/>",
                        (xb - xa).max(0.5)
                    );
                }
            }
        }
        SeriesKind::Band => {
            let known: Vec<(f64, f64, f64)> =
                s.x.iter()
                    .zip(&s.y)
                    .zip(&s.extra)
                    .filter(|((x, y), low)| x.is_finite() && y.is_finite() && low.is_finite())
                    .map(|((x, y), low)| (m.x(*x), m.y(*y), m.y(*low)))
                    .collect();
            if known.len() > 1 {
                let top = known.iter().map(|p| format!("{:.2} {:.2}", p.0, p.1));
                let bottom = known.iter().rev().map(|p| format!("{:.2} {:.2}", p.0, p.2));
                let _ = write!(out, "<path d=\"M{}Z\" fill=\"{color}\" fill-opacity=\"0.25\"/>", top.chain(bottom).collect::<Vec<_>>().join("L"));
            }
        }
        SeriesKind::Area => {
            if pts.len() > 1 {
                let base = m.y(if ax.y_log { 10f64.powf(m.yr.0) } else { 0.0 });
                let mut d = format!("M{:.2} {base:.2}", pts[0].0);
                for (x, y) in &pts {
                    let _ = write!(d, "L{x:.2} {y:.2}");
                }
                let _ = write!(d, "L{:.2} {base:.2}Z", pts[pts.len() - 1].0);
                let _ = write!(out, "<path d=\"{d}\" fill=\"{color}\" fill-opacity=\"0.35\" stroke=\"{color}\" stroke-width=\"{width:.2}\"/>");
            }
        }
        SeriesKind::ErrorBar => {
            let cap = 3.0;
            for ((x, y), e) in s.x.iter().zip(&s.y).zip(&s.extra) {
                let (px, py) = (m.x(*x), m.y(*y));
                let (ya, yb) = (m.y(y - e), m.y(y + e));
                let _ = write!(
                    out,
                    "<path d=\"M{px:.2} {ya:.2}V{yb:.2}M{:.2} {ya:.2}H{:.2}M{:.2} {yb:.2}H{:.2}\" stroke=\"{color}\" stroke-width=\"{width:.2}\" fill=\"none\"/>",
                    px - cap,
                    px + cap,
                    px - cap,
                    px + cap
                );
                marker_svg(out, if s.style.marker == "none" { "o" } else { &s.style.marker }, px, py, s.style.marker_size as f64 * 1.5, &color);
            }
            if line_visible && pts.len() > 1 {
                let d: String = pts.iter().enumerate().map(|(i, (x, y))| format!("{}{x:.2} {y:.2}", if i == 0 { "M" } else { "L" })).collect();
                let _ = write!(out, "<path d=\"{d}\" fill=\"none\" stroke=\"{color}\" stroke-width=\"{:.2}\"{}/>", width * 0.7, dash(&s.style.line));
            }
        }
        SeriesKind::BoxPlot => {
            for ((x, med), c) in s.x.iter().zip(&s.y).zip(s.extra.chunks(5)) {
                if c.len() < 4 {
                    continue;
                }
                let w = c.get(4).copied().unwrap_or(0.6);
                let (xa, xb, xc) = (m.x(x - 0.5 * w), m.x(x + 0.5 * w), m.x(*x));
                let (q1, q3, lo, hi, md) = (m.y(c[0]), m.y(c[1]), m.y(c[2]), m.y(c[3]), m.y(*med));
                let (wa, wb) = (m.x(x - 0.25 * w), m.x(x + 0.25 * w));
                let _ = write!(
                    out,
                    "<rect x=\"{xa:.2}\" y=\"{:.2}\" width=\"{:.2}\" height=\"{:.2}\" fill=\"{color}\" fill-opacity=\"0.35\" stroke=\"{color}\" stroke-width=\"{width:.2}\"/>",
                    q3.min(q1),
                    (xb - xa).max(0.5),
                    (q1 - q3).abs()
                );
                let _ = write!(
                    out,
                    "<path d=\"M{xa:.2} {md:.2}H{xb:.2}M{xc:.2} {q1:.2}V{lo:.2}M{xc:.2} {q3:.2}V{hi:.2}M{wa:.2} {lo:.2}H{wb:.2}M{wa:.2} {hi:.2}H{wb:.2}\" stroke=\"{color}\" stroke-width=\"{width:.2}\" fill=\"none\"/>"
                );
            }
        }
        SeriesKind::Pie => {
            if let (Some(a0), Some(a1)) = (s.extra.first(), s.extra.get(1)) {
                let explode = s.extra.get(2).copied().unwrap_or(0.0);
                let mid = 0.5 * (a0 + a1);
                let (cx, cy) = (explode * mid.cos(), explode * mid.sin());
                let (px, py) = (m.x(cx), m.y(cy));
                let (x0, y0) = (m.x(cx + a0.cos()), m.y(cy + a0.sin()));
                let (x1, y1) = (m.x(cx + a1.cos()), m.y(cy + a1.sin()));
                let r = (x0 - px).hypot(y0 - py);
                let large = if (a1 - a0).abs() > std::f64::consts::PI { 1 } else { 0 };
                // angles increase from a0 to a1; on the y-down page that is the SVG "negative" sweep
                let sweep = if a1 >= a0 { 0 } else { 1 };
                let _ = write!(
                    out,
                    "<path d=\"M{px:.2} {py:.2}L{x0:.2} {y0:.2}A{r:.2} {r:.2} 0 {large} {sweep} {x1:.2} {y1:.2}Z\" fill=\"{color}\" fill-opacity=\"0.9\" stroke=\"#222\" stroke-width=\"0.8\"/>"
                );
                let share = (a1 - a0) / std::f64::consts::TAU * 100.0;
                if share >= 2.0 {
                    let (lx, ly) = (m.x(cx + 1.12 * mid.cos()), m.y(cy + 1.12 * mid.sin()));
                    let anchor = if mid.cos() < -0.2 {
                        "end"
                    } else if mid.cos() > 0.2 {
                        "start"
                    } else {
                        "middle"
                    };
                    // long slice names keep the part before " (" so that the label stays inside the axes
                    let name =
                        if s.name.chars().count() > 14 { s.name.split(" (").next().unwrap_or(&s.name).trim().to_string() } else { s.name.clone() };
                    // labels are written outside the clip group so that they are never cut off
                    let _ = write!(
                        out,
                        "</g><text x=\"{lx:.2}\" y=\"{ly:.2}\" font-size=\"9\" fill=\"{color}\" text-anchor=\"{anchor}\">{}</text><g clip-path=\"url(#{clip})\">",
                        esc(format!("{name} {share:.1}%").trim())
                    );
                }
            }
        }
        SeriesKind::Line3 => {
            // drawn with the 3-D frame in draw_axes
        }
        SeriesKind::Quiver => {
            for ((x, y), uv) in s.x.iter().zip(&s.y).zip(s.extra.chunks(2)) {
                if uv.len() < 2 {
                    continue;
                }
                let (x0, y0) = (m.x(*x), m.y(*y));
                let (x1, y1) = (m.x(x + uv[0]), m.y(y + uv[1]));
                let (dx, dy) = (x1 - x0, y1 - y0);
                let len = dx.hypot(dy);
                if len < 1e-6 {
                    continue;
                }
                let head = (0.25 * len).min(7.0);
                let (ux, uy) = (dx / len, dy / len);
                let (hx0, hy0) = (x1 - head * ux + 0.5 * head * uy, y1 - head * uy - 0.5 * head * ux);
                let (hx1, hy1) = (x1 - head * ux - 0.5 * head * uy, y1 - head * uy + 0.5 * head * ux);
                let _ = write!(
                    out,
                    "<path d=\"M{x0:.2} {y0:.2}L{x1:.2} {y1:.2}M{hx0:.2} {hy0:.2}L{x1:.2} {y1:.2}L{hx1:.2} {hy1:.2}\" stroke=\"{color}\" stroke-width=\"{width:.2}\" fill=\"none\" stroke-linejoin=\"round\"/>"
                );
            }
        }
    }
    out.push_str("</g>");
}

fn draw_axes(out: &mut String, ax_in: &PlotAxes, area: Area, font: f64, id: usize, dark: bool) {
    // right-axis series are drawn on the left scale; the right axis gets its own ticks below
    let right_map = ax_in.right_axis_map();
    let mapped = PlotAxes { series: ax_in.series_on_left_axis(), ..ax_in.clone() };
    let ax = &mapped;
    let (xr, yr) = ranges(ax);
    let fg = if dark { "#e6e6eb" } else { "#222" };
    let grid_c = if dark { "#3a3d46" } else { "#dddddd" };
    let bg = if dark { "#1a1b20" } else { "#ffffff" };
    let m = Mapper { area, xr, yr, x_log: ax.x_log, y_log: ax.y_log };
    let a = &m.area;
    let clip = format!("clip{id}");
    let _ = write!(
        out,
        "<defs><clipPath id=\"{clip}\"><rect x=\"{:.2}\" y=\"{:.2}\" width=\"{:.2}\" height=\"{:.2}\"/></clipPath></defs>",
        a.left, a.top, a.width, a.height
    );
    let _ = write!(
        out,
        "<rect x=\"{:.2}\" y=\"{:.2}\" width=\"{:.2}\" height=\"{:.2}\" fill=\"{bg}\" stroke=\"{}\" stroke-width=\"0.8\"/>",
        a.left,
        a.top,
        a.width,
        a.height,
        if ax.hide_axes { bg } else { fg }
    );
    // image
    if let Some(mat) = &ax.image {
        let (lo, hi) = colormap::limits(&mat.data, &ax.colormap, true, ax.clim);
        let (rows, cols) = (mat.rows.max(1), mat.cols.max(1));
        let (dr, dc) = (rows.min(256), cols.min(256));
        let (ix0, ix1) = if mat.x.len() >= 2 { (mat.x[0], mat.x[mat.x.len() - 1]) } else { (0.0, cols as f64) };
        let (iy0, iy1) = if mat.y.len() >= 2 { (mat.y[0], mat.y[mat.y.len() - 1]) } else { (0.0, rows as f64) };
        let image_like = matches!(
            mat.kind,
            fiduwave_pipeline::MatrixKind::Image
                | fiduwave_pipeline::MatrixKind::Connectivity
                | fiduwave_pipeline::MatrixKind::Table
                | fiduwave_pipeline::MatrixKind::Epochs
                | fiduwave_pipeline::MatrixKind::Features
        );
        let _ = write!(out, "<g clip-path=\"url(#{clip})\" shape-rendering=\"crispEdges\">");
        for r_out in 0..dr {
            let r_src = r_out * rows / dr;
            // row 0 at the top for images, at the bottom (low frequency) for spectrograms
            // rows are evenly spaced along the axis value (or along log10 of it on a log axis)
            let edge = |k: f64| -> f64 {
                if ax.y_log && iy0 > 0.0 && iy1 > 0.0 {
                    10f64.powf(iy0.log10() + k * (iy1.log10() - iy0.log10()) / dr as f64)
                } else {
                    iy0 + k * (iy1 - iy0) / dr as f64
                }
            };
            let (ya, yb) = if image_like {
                (edge(dr as f64 - r_out as f64), edge(dr as f64 - r_out as f64 - 1.0))
            } else {
                (edge(r_out as f64), edge(r_out as f64 + 1.0))
            };
            for c_out in 0..dc {
                let c_src = c_out * cols / dc;
                let v = mat.data.get(r_src * cols + c_src).copied().unwrap_or(f64::NAN);
                if v.is_nan() {
                    continue;
                }
                let t = if v.is_finite() { ((v - lo) / (hi - lo)) as f32 } else { 0.0 };
                let col = rgb(colormap::color(&ax.colormap, t));
                let (xa, xb) = (ix0 + (c_out as f64) * (ix1 - ix0) / dc as f64, ix0 + (c_out as f64 + 1.0) * (ix1 - ix0) / dc as f64);
                let (px0, px1) = (m.x(xa), m.x(xb));
                let (py0, py1) = (m.y(ya), m.y(yb));
                let _ = write!(
                    out,
                    "<rect x=\"{:.2}\" y=\"{:.2}\" width=\"{:.2}\" height=\"{:.2}\" fill=\"{col}\"/>",
                    px0.min(px1),
                    py0.min(py1),
                    (px1 - px0).abs() + 0.3,
                    (py1 - py0).abs() + 0.3
                );
            }
        }
        out.push_str("</g>");
        if ax.colorbar {
            let (bx, bw) = (a.left + a.width + 6.0, 8.0);
            for k in 0..40 {
                let t = 1.0 - k as f32 / 39.0;
                let y = a.top + k as f64 * a.height / 40.0;
                let _ = write!(
                    out,
                    "<rect x=\"{bx:.2}\" y=\"{y:.2}\" width=\"{bw}\" height=\"{:.2}\" fill=\"{}\"/>",
                    a.height / 40.0 + 0.3,
                    rgb(colormap::color(&ax.colormap, t))
                );
            }
            let _ = write!(
                out,
                "<text x=\"{:.2}\" y=\"{:.2}\" font-size=\"{:.1}\" fill=\"{fg}\">{}</text><text x=\"{:.2}\" y=\"{:.2}\" font-size=\"{:.1}\" fill=\"{fg}\">{}</text>",
                bx + bw + 2.0,
                a.top + font,
                font * 0.85,
                esc(&fmt_tick(hi)),
                bx + bw + 2.0,
                a.top + a.height,
                font * 0.85,
                esc(&fmt_tick(lo))
            );
        }
    }
    // grid and ticks
    let categories = ax.category_ticks();
    let categories_used = !categories.is_empty() || ax.x_ticks.as_ref().is_some_and(|t| !t.names.is_empty());
    let inside = |ticks: &fiduwave_pipeline::Ticks, (lo, hi): (f64, f64), log: bool| -> Vec<(f64, String)> {
        let place = |v: f64| if log { v.log10() } else { v };
        ticks
            .marks(fmt_tick)
            .into_iter()
            .map(|(v, l)| (place(v), l))
            .filter(|(v, _)| *v >= lo - 1e-9 * (hi - lo) && *v <= hi + 1e-9 * (hi - lo))
            .collect()
    };
    let xt: Vec<(f64, String)> = if let Some(t) = &ax.x_ticks {
        inside(t, xr, ax.x_log)
    } else if !categories.is_empty() {
        categories
    } else if ax.x_log {
        log_ticks(xr.0, xr.1).into_iter().map(|e| (e, fmt_log_tick(e))).collect()
    } else {
        nice_ticks(xr.0, xr.1, 6).into_iter().map(|v| (v, fmt_tick(v))).collect()
    };
    let yt: Vec<(f64, String)> = if let Some(t) = &ax.y_ticks {
        inside(t, yr, ax.y_log)
    } else if ax.y_log {
        log_ticks(yr.0, yr.1).into_iter().map(|e| (e, fmt_log_tick(e))).collect()
    } else {
        nice_ticks(yr.0, yr.1, 5).into_iter().map(|v| (v, fmt_tick(v))).collect()
    };
    let px = |v: f64| a.left + (v - xr.0) / (xr.1 - xr.0) * a.width;
    let py = |v: f64| a.top + a.height - (v - yr.0) / (yr.1 - yr.0) * a.height;
    if ax.hide_axes {
        // pie charts: no ticks or grid
    } else if ax.polar {
        // circular grid and spokes
        let (cx, cy) = (px(0.0), py(0.0));
        let rmax = 0.5 * (xr.1 - xr.0);
        for r in nice_ticks(0.0, rmax, 4).into_iter().filter(|r| *r > 0.0) {
            let rp = r / (xr.1 - xr.0) * a.width;
            let _ = write!(
                out,
                "<circle cx=\"{cx:.2}\" cy=\"{cy:.2}\" r=\"{rp:.2}\" fill=\"none\" stroke=\"{grid_c}\" stroke-width=\"0.6\"/><text x=\"{:.2}\" y=\"{:.2}\" font-size=\"{:.1}\" fill=\"{fg}\">{}</text>",
                cx + rp + 2.0,
                cy - 2.0,
                font * 0.8,
                esc(&fmt_tick(r))
            );
        }
        for k in 0..12 {
            let ang = k as f64 * std::f64::consts::PI / 6.0;
            let rp = rmax / (xr.1 - xr.0) * a.width;
            let _ = write!(
                out,
                "<line x1=\"{cx:.2}\" y1=\"{cy:.2}\" x2=\"{:.2}\" y2=\"{:.2}\" stroke=\"{grid_c}\" stroke-width=\"0.6\"/><text x=\"{:.2}\" y=\"{:.2}\" font-size=\"{:.1}\" fill=\"{fg}\" text-anchor=\"middle\">{}°</text>",
                cx + rp * ang.cos(),
                cy - rp * ang.sin(),
                cx + (rp + font) * ang.cos(),
                cy - (rp + font) * ang.sin() + font * 0.35,
                font * 0.8,
                k * 30
            );
        }
    } else {
        // category labels: keep the name before any " (" detail when space is short, rotate if still too wide
        let slot = if xt.len() > 1 { a.width / xt.len() as f64 } else { a.width };
        let fits = |l: &str| l.chars().count() as f64 * font * 0.5 <= slot;
        let xt: Vec<(f64, String)> = xt
            .into_iter()
            .map(|(v, l)| if !categories_used || fits(&l) { (v, l) } else { (v, l.split(" (").next().unwrap_or(&l).trim().to_string()) })
            .collect();
        let rotate_labels = categories_used && xt.iter().any(|(_, l)| !fits(l));
        for (v, label) in &xt {
            let x = px(*v);
            if ax.grid {
                let _ = write!(
                    out,
                    "<line x1=\"{x:.2}\" y1=\"{:.2}\" x2=\"{x:.2}\" y2=\"{:.2}\" stroke=\"{grid_c}\" stroke-width=\"0.5\"/>",
                    a.top,
                    a.top + a.height
                );
            }
            let _ = write!(
                out,
                "<line x1=\"{x:.2}\" y1=\"{:.2}\" x2=\"{x:.2}\" y2=\"{:.2}\" stroke=\"{fg}\" stroke-width=\"0.8\"/>",
                a.top + a.height,
                a.top + a.height + 4.0
            );
            if rotate_labels {
                let _ = write!(
                    out,
                    "<text transform=\"translate({x:.2} {:.2}) rotate(-30)\" font-size=\"{:.1}\" fill=\"{fg}\" text-anchor=\"end\">{}</text>",
                    a.top + a.height + 4.0 + font,
                    font * 0.85,
                    esc(label)
                );
            } else {
                let _ = write!(
                    out,
                    "<text x=\"{x:.2}\" y=\"{:.2}\" font-size=\"{:.1}\" fill=\"{fg}\" text-anchor=\"middle\">{}</text>",
                    a.top + a.height + 4.0 + font,
                    font * 0.9,
                    esc(label)
                );
            }
        }
        for (v, label) in &yt {
            let y = py(*v);
            if ax.grid {
                let _ = write!(
                    out,
                    "<line x1=\"{:.2}\" y1=\"{y:.2}\" x2=\"{:.2}\" y2=\"{y:.2}\" stroke=\"{grid_c}\" stroke-width=\"0.5\"/>",
                    a.left,
                    a.left + a.width
                );
            }
            let _ = write!(
                out,
                "<line x1=\"{:.2}\" y1=\"{y:.2}\" x2=\"{:.2}\" y2=\"{y:.2}\" stroke=\"{fg}\" stroke-width=\"0.8\"/><text x=\"{:.2}\" y=\"{:.2}\" font-size=\"{:.1}\" fill=\"{fg}\" text-anchor=\"end\">{}</text>",
                a.left - 4.0,
                a.left,
                a.left - 6.0,
                y + font * 0.35,
                font * 0.9,
                esc(label)
            );
        }
        if let Some(map) = right_map {
            // right-hand y axis (yyaxis right): ticks in the right-axis units
            let (r0, r1) = (map.to_right(yr.0), map.to_right(yr.1));
            for v in nice_ticks(r0.min(r1), r0.max(r1), 5) {
                let y = py(map.to_left(v));
                if y < a.top - 0.5 || y > a.top + a.height + 0.5 {
                    continue;
                }
                let _ = write!(
                    out,
                    "<line x1=\"{:.2}\" y1=\"{y:.2}\" x2=\"{:.2}\" y2=\"{y:.2}\" stroke=\"{fg}\" stroke-width=\"0.8\"/><text x=\"{:.2}\" y=\"{:.2}\" font-size=\"{:.1}\" fill=\"{fg}\" text-anchor=\"start\">{}</text>",
                    a.left + a.width,
                    a.left + a.width + 4.0,
                    a.left + a.width + 6.0,
                    y + font * 0.35,
                    font * 0.9,
                    esc(&fmt_tick(v))
                );
            }
            if !ax.y2_label.is_empty() {
                let (x, y) = (a.left + a.width + 4.2 * font, a.top + 0.5 * a.height);
                let _ = write!(
                    out,
                    "<text transform=\"translate({x:.2} {y:.2}) rotate(90)\" font-size=\"{:.1}\" fill=\"{fg}\" text-anchor=\"middle\">{}</text>",
                    font,
                    esc(&ax.y2_label)
                );
            }
        }
    }
    // 3-D content: box, surface or mesh, projected lines
    if let Some(view) = &ax.view3d {
        let bounds = Bounds3::of(ax);
        let _ = write!(out, "<g clip-path=\"url(#{clip})\">");
        let frame = frame3(view, &bounds, &ax.x_label, &ax.y_label);
        for (lines, color, width) in [(&frame.grid, grid_c, 0.5), (&frame.edges, fg, 0.7)] {
            let d: String = lines.iter().map(|[p0, p1]| format!("M{:.2} {:.2}L{:.2} {:.2}", m.x(p0.0), m.y(p0.1), m.x(p1.0), m.y(p1.1))).collect();
            let _ = write!(out, "<path d=\"{d}\" fill=\"none\" stroke=\"{color}\" stroke-width=\"{width}\"/>");
        }
        if let Some(mat) = &ax.surface {
            let (lo, hi) = ax.clim.unwrap_or(bounds.z);
            for (q, z) in surface_quads(mat, view, &bounds, 64) {
                let t = if hi > lo { ((z - lo) / (hi - lo)).clamp(0.0, 1.0) as f32 } else { 0.5 };
                let col = rgb(colormap::color(&ax.colormap, t));
                let path: String =
                    q.iter().enumerate().map(|(i, (x, y))| format!("{}{:.2} {:.2}", if i == 0 { "M" } else { "L" }, m.x(*x), m.y(*y))).collect();
                if view.mode == "mesh" {
                    let _ = write!(out, "<path d=\"{path}Z\" fill=\"none\" stroke=\"{col}\" stroke-width=\"0.6\"/>");
                } else {
                    let _ = write!(out, "<path d=\"{path}Z\" fill=\"{col}\" stroke=\"#000000\" stroke-opacity=\"0.35\" stroke-width=\"0.25\"/>");
                }
            }
        }
        for s in ax.series.iter().filter(|s| s.kind == SeriesKind::Line3) {
            let color = rgb(s.style.color.unwrap_or([0, 114, 189]));
            let pts: Vec<(f64, f64)> =
                s.x.iter()
                    .zip(&s.y)
                    .zip(&s.extra)
                    .filter(|((x, y), z)| x.is_finite() && y.is_finite() && z.is_finite())
                    .map(|((x, y), z)| {
                        let p = project3(view, &bounds, *x, *y, *z);
                        (m.x(p.0), m.y(p.1))
                    })
                    .collect();
            if pts.len() > 1 && s.style.line != "none" {
                let d: String = pts.iter().enumerate().map(|(i, (x, y))| format!("{}{x:.2} {y:.2}", if i == 0 { "M" } else { "L" })).collect();
                let _ = write!(
                    out,
                    "<path d=\"{d}\" fill=\"none\" stroke=\"{color}\" stroke-width=\"{:.2}\" stroke-linejoin=\"round\"{}/>",
                    s.style.width,
                    dash(&s.style.line)
                );
            }
            if s.style.marker != "none" {
                for (x, y) in pts.iter().step_by((pts.len() / 2000).max(1)) {
                    marker_svg(out, &s.style.marker, *x, *y, s.style.marker_size as f64 * 1.5, &color);
                }
            }
        }
        out.push_str("</g>");
        // numbers and names stand outside the clip, so that they may overhang the axes a little
        for (texts, size, away) in [(&frame.marks, 0.85, 1.25), (&frame.names, 0.95, 2.9)] {
            for (p, d, text) in texts {
                let away = if d.0 == 0.0 { 0.9 } else { away };
                let (x, y) = (m.x(p.0) + away * font * d.0, m.y(p.1) - away * font * d.1);
                let _ = write!(
                    out,
                    "<text x=\"{x:.2}\" y=\"{:.2}\" font-size=\"{:.1}\" fill=\"{fg}\" text-anchor=\"middle\">{}</text>",
                    y + 0.35 * font * size,
                    font * size,
                    esc(text)
                );
            }
        }
    }
    // series
    for s in &ax.series {
        draw_series(out, ax, &m, s, &clip);
    }
    // reference lines and texts
    let _ = write!(out, "<g clip-path=\"url(#{clip})\">");
    for (v, label) in &ax.vlines {
        let x = m.x(*v);
        let _ = write!(
            out,
            "<line x1=\"{x:.2}\" y1=\"{:.2}\" x2=\"{x:.2}\" y2=\"{:.2}\" stroke=\"#c0392b\" stroke-width=\"0.8\" stroke-dasharray=\"4,3\"/>",
            a.top,
            a.top + a.height
        );
        if !label.is_empty() {
            let _ = write!(
                out,
                "<text x=\"{:.2}\" y=\"{:.2}\" font-size=\"{:.1}\" fill=\"#c0392b\">{}</text>",
                x + 2.0,
                a.top + font,
                font * 0.85,
                esc(label)
            );
        }
    }
    for (v, label) in &ax.hlines {
        let y = m.y(*v);
        let _ = write!(
            out,
            "<line x1=\"{:.2}\" y1=\"{y:.2}\" x2=\"{:.2}\" y2=\"{y:.2}\" stroke=\"#c0392b\" stroke-width=\"0.8\" stroke-dasharray=\"4,3\"/>",
            a.left,
            a.left + a.width
        );
        if !label.is_empty() {
            let _ = write!(
                out,
                "<text x=\"{:.2}\" y=\"{:.2}\" font-size=\"{:.1}\" fill=\"#c0392b\">{}</text>",
                a.left + 3.0,
                y - 2.0,
                font * 0.85,
                esc(label)
            );
        }
    }
    for (x, y, label) in &ax.texts {
        let _ = write!(out, "<text x=\"{:.2}\" y=\"{:.2}\" font-size=\"{:.1}\" fill=\"{fg}\">{}</text>", m.x(*x), m.y(*y), font * 0.9, esc(label));
    }
    out.push_str("</g>");
    // labels and title
    if !ax.title.is_empty() {
        let _ = write!(
            out,
            "<text x=\"{:.2}\" y=\"{:.2}\" font-size=\"{:.1}\" font-weight=\"bold\" fill=\"{fg}\" text-anchor=\"middle\">{}</text>",
            a.left + 0.5 * a.width,
            a.top - 4.0,
            font * 1.05,
            esc(&ax.title)
        );
    }
    // 3-D axes carry their labels on the box edges; the flat axis labels would repeat them
    if !ax.x_label.is_empty() && ax.view3d.is_none() {
        let _ = write!(
            out,
            "<text x=\"{:.2}\" y=\"{:.2}\" font-size=\"{:.1}\" fill=\"{fg}\" text-anchor=\"middle\">{}</text>",
            a.left + 0.5 * a.width,
            a.top + a.height + 4.0 + 2.3 * font,
            font,
            esc(&ax.x_label)
        );
    }
    if !ax.y_label.is_empty() && ax.view3d.is_none() {
        let (x, y) = (a.left - 4.0 * font, a.top + 0.5 * a.height);
        let _ = write!(
            out,
            "<text transform=\"translate({x:.2} {y:.2}) rotate(-90)\" font-size=\"{:.1}\" fill=\"{fg}\" text-anchor=\"middle\">{}</text>",
            font,
            esc(&ax.y_label)
        );
    }
    // legend
    let named: Vec<&PlotSeries> = ax.series.iter().filter(|s| !s.name.is_empty()).collect();
    if ax.legend && !named.is_empty() {
        let row = font * 1.3;
        let widest = named.iter().map(|s| s.name.chars().count()).max().unwrap_or(4) as f64 * font * 0.55 + 28.0;
        let (lx, ly) = (a.left + a.width - widest - 4.0, a.top + 4.0);
        let _ = write!(
            out,
            "<rect x=\"{lx:.2}\" y=\"{ly:.2}\" width=\"{widest:.2}\" height=\"{:.2}\" fill=\"{bg}\" fill-opacity=\"0.85\" stroke=\"{fg}\" stroke-width=\"0.5\"/>",
            named.len() as f64 * row + 4.0
        );
        for (i, s) in named.iter().enumerate() {
            let y = ly + 4.0 + i as f64 * row + 0.5 * row;
            let color = rgb(s.style.color.unwrap_or([0, 114, 189]));
            match s.kind {
                SeriesKind::Scatter => marker_svg(out, if s.style.marker == "none" { "o" } else { &s.style.marker }, lx + 12.0, y, 6.0, &color),
                SeriesKind::Bar
                | SeriesKind::BarH
                | SeriesKind::Histogram
                | SeriesKind::Area
                | SeriesKind::Band
                | SeriesKind::BoxPlot
                | SeriesKind::Pie => {
                    let _ = write!(
                        out,
                        "<rect x=\"{:.2}\" y=\"{:.2}\" width=\"16\" height=\"{:.2}\" fill=\"{color}\" fill-opacity=\"0.7\"/>",
                        lx + 4.0,
                        y - 0.35 * row,
                        0.7 * row
                    );
                }
                _ => {
                    let _ = write!(
                        out,
                        "<line x1=\"{:.2}\" y1=\"{y:.2}\" x2=\"{:.2}\" y2=\"{y:.2}\" stroke=\"{color}\" stroke-width=\"{:.2}\"{}/>",
                        lx + 4.0,
                        lx + 20.0,
                        s.style.width,
                        dash(&s.style.line)
                    );
                }
            }
            let _ = write!(
                out,
                "<text x=\"{:.2}\" y=\"{:.2}\" font-size=\"{:.1}\" fill=\"{fg}\">{}</text>",
                lx + 24.0,
                y + font * 0.35,
                font * 0.9,
                esc(&s.name)
            );
        }
    }
}

/// Renders a figure as a standalone SVG document (dimensions in mm from the figure properties).
pub fn figure_svg(fig: &Figure, dark: bool) -> String {
    let p = &fig.props;
    let w = (p.width_mm * PX_PER_MM).max(100.0);
    let h = (p.height_mm * PX_PER_MM).max(80.0);
    let font = p.font_pt * 96.0 / 72.0;
    let (rows, cols) = fig.grid();
    let mut out = String::with_capacity(64 * 1024);
    let _ = write!(
        out,
        "<svg xmlns=\"http://www.w3.org/2000/svg\" width=\"{:.1}mm\" height=\"{:.1}mm\" viewBox=\"0 0 {w:.1} {h:.1}\" font-family=\"Helvetica, Arial, sans-serif\">",
        p.width_mm, p.height_mm
    );
    let _ = write!(out, "<rect width=\"{w:.1}\" height=\"{h:.1}\" fill=\"{}\"/>", if dark { "#121317" } else { "#ffffff" });
    let top_pad = if p.suptitle.is_empty() { 1.6 * font } else { 3.6 * font };
    if !p.suptitle.is_empty() {
        let _ = write!(
            out,
            "<text x=\"{:.2}\" y=\"{:.2}\" font-size=\"{:.1}\" font-weight=\"bold\" fill=\"{}\" text-anchor=\"middle\">{}</text>",
            0.5 * w,
            1.6 * font,
            font * 1.2,
            if dark { "#e6e6eb" } else { "#222" },
            esc(&p.suptitle)
        );
    }
    let left_pad = 5.2 * font;
    let right_pad =
        if fig.axes.iter().any(|a| (a.image.is_some() && a.colorbar) || a.series.iter().any(|s| s.right_axis)) { 5.5 * font } else { 1.5 * font };
    let bottom_pad = 3.6 * font;
    let cell_w = (w - left_pad - right_pad) / cols as f64;
    let cell_h = (h - top_pad - bottom_pad) / rows as f64;
    let has_right_axis = fig.axes.iter().any(|a| a.series.iter().any(|s| s.right_axis));
    let inner_w = cell_w - 5.2 * font - if has_right_axis && cols > 1 { 6.0 * font } else { 0.0 };
    let inner_h = cell_h - 5.6 * font;
    for (i, ax) in fig.axes.iter().enumerate() {
        let idx = ax.index.max(1) - 1;
        let (r, c) = (idx / ax.cols.max(1), idx % ax.cols.max(1));
        // a subplot grid smaller than the figure grid is scaled to the figure grid
        let (r, c) = ((r * rows) / ax.rows.max(1), (c * cols) / ax.cols.max(1));
        let left = left_pad + c as f64 * cell_w;
        let top = top_pad + r as f64 * cell_h + 1.9 * font;
        let area = Area { left, top, width: inner_w.max(40.0), height: inner_h.max(30.0) };
        draw_axes(&mut out, ax, area, font, i, dark);
    }
    out.push_str("</svg>");
    out
}

/// A file-system-safe name for a figure.
pub fn figure_file_stem(name: &str) -> String {
    let s: String = name.chars().map(|c| if c.is_ascii_alphanumeric() || c == '-' || c == '_' { c } else { '_' }).collect();
    if s.is_empty() { "figure".into() } else { s.to_lowercase() }
}

/// Writes every figure as `figure-<name>.svg` into `dir`; returns the paths.
pub fn write_figures(dir: &std::path::Path, figures: &[Figure], dark: bool) -> std::io::Result<Vec<std::path::PathBuf>> {
    std::fs::create_dir_all(dir)?;
    let mut paths = Vec::new();
    for f in figures {
        let p = dir.join(format!("figure-{}.svg", figure_file_stem(&f.name)));
        std::fs::write(&p, figure_svg(f, dark))?;
        paths.push(p);
    }
    Ok(paths)
}

#[cfg(test)]
mod tests {
    use super::*;
    use fiduwave_pipeline::value::{PlotAxes, PlotSeries, PlotStyle};

    #[test]
    fn svg_has_subplots_legend_and_ticks() {
        let mut a1 =
            PlotAxes { rows: 2, cols: 1, index: 1, title: "signal".into(), x_label: "time (s)".into(), y_label: "mV".into(), ..Default::default() };
        a1.series.push(PlotSeries {
            name: "ecg".into(),
            kind: SeriesKind::Line,
            x: (0..100).map(|i| i as f64 * 0.01).collect(),
            y: (0..100).map(|i| (i as f64 * 0.3).sin()).collect(),
            extra: Vec::new(),
            style: PlotStyle::default(),
            right_axis: false,
            labels: Vec::new(),
        });
        let mut a2 = PlotAxes { rows: 2, cols: 1, index: 2, x_log: true, y_log: true, ..Default::default() };
        a2.series.push(PlotSeries {
            name: "psd".into(),
            kind: SeriesKind::Stairs,
            x: (1..200).map(|i| i as f64).collect(),
            y: (1..200).map(|i| 1.0 / i as f64).collect(),
            extra: Vec::new(),
            style: PlotStyle { marker: "o".into(), ..Default::default() },
            right_axis: true,
            labels: Vec::new(),
        });
        a2.vlines.push((50.0, "mains".into()));
        a2.y2_label = "right".into();
        let mut a3 = PlotAxes { rows: 2, cols: 1, index: 2, ..Default::default() };
        a3.series.push(PlotSeries {
            name: "box".into(),
            kind: SeriesKind::BoxPlot,
            x: vec![1.0, 2.0],
            y: vec![0.5, 0.7],
            extra: vec![0.3, 0.7, 0.1, 0.9, 0.6, 0.5, 0.9, 0.2, 1.2, 0.6],
            style: PlotStyle::default(),
            right_axis: false,
            labels: vec!["rest".into(), "task".into()],
        });
        a3.series.push(PlotSeries {
            name: "wind".into(),
            kind: SeriesKind::Quiver,
            x: vec![1.0],
            y: vec![0.5],
            extra: vec![0.3, 0.2],
            style: PlotStyle::default(),
            right_axis: false,
            labels: Vec::new(),
        });
        let mut pie = PlotAxes { figure: "Pie".into(), hide_axes: true, equal_aspect: true, ..Default::default() };
        pie.series.push(PlotSeries {
            name: "slice".into(),
            kind: SeriesKind::Pie,
            x: Vec::new(),
            y: vec![3.0],
            extra: vec![0.0, 2.0, 0.0],
            style: PlotStyle::default(),
            right_axis: false,
            labels: Vec::new(),
        });
        let pie_svg = figure_svg(&Figure::assemble(&[pie])[0], true);
        assert!(pie_svg.contains("A") && pie_svg.contains("slice"));
        let mut three = PlotAxes {
            figure: "Surface".into(),
            hide_axes: true,
            equal_aspect: true,
            view3d: Some(fiduwave_pipeline::value::View3D::default()),
            ..Default::default()
        };
        let surf = fiduwave_pipeline::Matrix::from_rows(
            fiduwave_pipeline::MatrixKind::Table,
            (0..6).map(|r| (0..7).map(|c| ((r * c) as f64 * 0.3).sin()).collect()).collect(),
        );
        three.surface = Some(surf);
        three.series.push(PlotSeries {
            name: "helix".into(),
            kind: SeriesKind::Line3,
            x: (0..50).map(|i| (i as f64 * 0.3).cos()).collect(),
            y: (0..50).map(|i| (i as f64 * 0.3).sin()).collect(),
            extra: (0..50).map(|i| i as f64 * 0.02).collect(),
            style: PlotStyle::default(),
            right_axis: false,
            labels: Vec::new(),
        });
        let three_svg = figure_svg(&Figure::assemble(&[three])[0], false);
        assert!(three_svg.matches("<path").count() > 30 && three_svg.contains("helix"), "surface quads and the 3-D line");
        let bumps = fiduwave_pipeline::Matrix::from_rows(
            fiduwave_pipeline::MatrixKind::Table,
            vec![vec![0.0; 5], vec![0.0, 1.0, 0.0, 1.0, 0.0], vec![0.0; 5]],
        );
        let (_, x, y) = fiduwave_pipeline::value::contour_lines(&bumps, &[0.5]).remove(0);
        let lines: Vec<&[f64]> = x.split(|v| v.is_nan()).collect();
        assert_eq!(lines.iter().map(|l| l.len()).collect::<Vec<_>>(), [5, 5], "two bumps give two closed lines of four pieces");
        assert!(lines.iter().all(|l| (l[0] - l[4]).abs() < 1e-12) && y.iter().filter(|v| v.is_nan()).count() == 1);
        let figs = Figure::assemble(&[a1, a2, a3]);
        assert_eq!(figs.len(), 1);
        let svg = figure_svg(&figs[0], false);
        assert!(svg.starts_with("<svg") && svg.ends_with("</svg>"));
        assert!(svg.contains("ecg") && svg.contains("psd") && svg.contains("mains") && svg.contains("box") && svg.contains("wind"));
        assert!(svg.contains("rotate(90)"), "right axis label");
        assert!(svg.contains(">task<"), "category tick label");
        assert!(svg.contains("<path") && svg.contains("<circle"));
        let ticks: Vec<f64> = nice_ticks(0.0, 1.0, 5).into_iter().map(|v| (v * 10.0).round() / 10.0).collect();
        assert_eq!(ticks, vec![0.0, 0.2, 0.4, 0.6, 0.8, 1.0]);
    }
}
