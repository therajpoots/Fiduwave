//! Where the electrodes of the 10-20 and 10-10 systems sit on the head, and maps of the scalp from
//! their values.

use fiduwave_dsp::linalg::{Mat, solve};
use fiduwave_dsp::{DspError, DspResult};
use std::f64::consts::PI;

pub type Point = [f64; 3];

/// A place on a round head: `down` degrees from the top, `around` degrees from the right ear towards
/// the nose. x points to the right ear, y to the nose, z up.
fn place(down: f64, around: f64) -> Point {
    let (d, a) = (down.to_radians(), around.to_radians());
    [d.sin() * a.cos(), d.sin() * a.sin(), d.cos()]
}

fn dot(a: Point, b: Point) -> f64 {
    a[0] * b[0] + a[1] * b[1] + a[2] * b[2]
}

/// The point at `part` of the way from `a` to `m`, on the circle through both and the mirror image of
/// `a`: the rows of the cap are such circles.
fn on_row(a: Point, m: Point, part: f64) -> Point {
    let b = [-a[0], a[1], a[2]];
    let minus = |p: Point, q: Point| [p[0] - q[0], p[1] - q[1], p[2] - q[2]];
    let (u, v) = (minus(m, a), minus(b, a));
    let normal = [u[1] * v[2] - u[2] * v[1], u[2] * v[0] - u[0] * v[2], u[0] * v[1] - u[1] * v[0]];
    let size = dot(normal, normal).sqrt();
    if size < 1e-9 {
        return m;
    }
    let n = normal.map(|c| c / size);
    let centre = n.map(|c| c * dot(n, a));
    let (p, q) = (minus(a, centre), minus(m, centre));
    let angle = (dot(p, q) / dot(p, p)).clamp(-1.0, 1.0).acos();
    let (s, t) = (((1.0 - part) * angle).sin() / angle.sin(), (part * angle).sin() / angle.sin());
    [0, 1, 2].map(|i| centre[i] + s * p[i] + t * q[i])
}

/// The bare name of an electrode: "EEG Fp1-REF" and "Fc5." give "fp1" and "fc5". The old names T3, T4,
/// T5 and T6 are T7, T8, P7 and P8 today.
pub fn electrode(name: &str) -> Option<String> {
    let text = name.trim().to_lowercase();
    let text = text.strip_prefix("eeg").unwrap_or(&text).trim_start_matches([' ', '_', '-', ':']);
    let bare: String = text.split(['-', '_', ' ', '(']).next().unwrap_or("").trim_end_matches('.').to_string();
    let bare = match bare.as_str() {
        "t3" => "t7",
        "t4" => "t8",
        "t5" => "p7",
        "t6" => "p8",
        other => other,
    }
    .to_string();
    position_of(&bare).map(|_| bare)
}

/// Place of an electrode by its bare name in small letters.
pub fn position_of(name: &str) -> Option<Point> {
    let row = name.trim_end_matches(|c: char| c.is_ascii_digit() || c == 'z');
    let end = &name[row.len()..];
    // angle of the middle electrode from the top (front is positive), and of the outer one around the head
    let (middle, outer) = match row {
        "n" => return (end == "z").then(|| place(112.5, 90.0)),
        "fp" => (90.0, 108.0),
        "af" => (67.5, 126.0),
        "f" => (45.0, 144.0),
        "fc" | "ft" => (22.5, 162.0),
        "c" | "t" => (0.0, 180.0),
        "cp" | "tp" => (-22.5, 198.0),
        "p" => (-45.0, 216.0),
        "po" => (-67.5, 234.0),
        "o" => (-90.0, 252.0),
        "i" => return (end == "z").then(|| place(112.5, 270.0)),
        _ => return None,
    };
    let centre = if middle >= 0.0 { place(middle, 90.0) } else { place(-middle, 270.0) };
    if end == "z" {
        return (!matches!(row, "ft" | "t" | "tp")).then_some(centre);
    }
    let number: u32 = end.parse().ok().filter(|n| (1..=10).contains(n))?;
    let side = if number % 2 == 1 { 1.0 } else { -1.0 };
    // 1 and 2 are next to the middle, 7 and 8 at the edge, 9 and 10 below it
    let step = number.div_ceil(2);
    let edge = |down: f64| place(down, outer);
    let left = match (row, step) {
        ("fp" | "o", 1) => edge(90.0),
        ("fp" | "o", _) => return None,
        ("ft" | "t" | "tp", 1..=3) => return None,
        ("fc" | "c" | "cp", 4) => return None,
        (_, 5) => edge(112.5),
        (_, 4) => edge(90.0),
        (_, k) => on_row(edge(90.0), centre, 1.0 - k as f64 / 4.0),
    };
    Some([side * left[0], left[1], left[2]])
}

/// The head seen from above: right is right and up is the nose; the edge of the round head lies at a
/// distance of one from the middle.
pub fn from_above(p: Point) -> (f64, f64) {
    let down = p[2].clamp(-1.0, 1.0).acos() / (0.5 * PI);
    let flat = p[0].hypot(p[1]);
    if flat < 1e-12 { (0.0, 0.0) } else { (down * p[0] / flat, down * p[1] / flat) }
}

/// The lines of a head from above: the edge, the nose and both ears.
pub fn outline() -> Vec<Vec<(f64, f64)>> {
    let round = (0..=120).map(|i| 2.0 * PI * i as f64 / 120.0).map(|a| (a.cos(), a.sin())).collect();
    let nose = vec![(-0.13, 0.991), (-0.03, 1.13), (0.0, 1.145), (0.03, 1.13), (0.13, 0.991)];
    let ear = |side: f64| -> Vec<(f64, f64)> {
        [(0.985, 0.17), (1.04, 0.2), (1.075, 0.16), (1.07, 0.04), (1.085, -0.06), (1.07, -0.17), (1.02, -0.2), (0.985, -0.17)]
            .iter()
            .map(|(x, y)| (side * x, *y))
            .collect()
    };
    vec![round, nose, ear(-1.0), ear(1.0)]
}

/// The function of the spherical splines (Perrin et al. 1989) with m = 4.
fn spline(cosine: f64) -> f64 {
    let x = cosine.clamp(-1.0, 1.0);
    let (mut before, mut now) = (1.0, x);
    let mut sum = 0.0;
    for n in 1..=40u32 {
        let k = f64::from(n);
        sum += (2.0 * k + 1.0) / (k * (k + 1.0)).powi(4) * now;
        (before, now) = (now, ((2.0 * k + 1.0) * x * now - k * before) / (k + 1.0));
    }
    sum / (4.0 * PI)
}

/// Values between the electrodes by spherical splines.
pub struct Scalp {
    places: Vec<Point>,
    weights: Vec<f64>,
}

impl Scalp {
    pub fn fit(places: &[Point], values: &[f64], smoothing: f64) -> DspResult<Scalp> {
        let n = places.len();
        if n < 4 {
            return Err(DspError::InvalidArgument(format!("a map of the scalp needs at least four electrodes with known places; there are {n}")));
        }
        let mut a = Mat::zeros(n + 1, n + 1);
        for i in 0..n {
            for j in 0..n {
                a.set(i, j, spline(dot(places[i], places[j])) + if i == j { smoothing } else { 0.0 });
            }
            a.set(i, n, 1.0);
            a.set(n, i, 1.0);
        }
        let mut b = values.to_vec();
        b.push(0.0);
        Ok(Scalp { places: places.to_vec(), weights: solve(&a, &b)? })
    }

    pub fn at(&self, p: Point) -> f64 {
        let last = self.weights.len() - 1;
        self.weights[last] + self.places.iter().zip(&self.weights).map(|(q, w)| w * spline(dot(*q, p))).sum::<f64>()
    }

    /// `size` by `size` values from `-reach` to `reach` in both directions, seen from above, row by row
    /// from the back of the head to the nose; NaN outside the head.
    pub fn map(&self, size: usize, reach: f64) -> (Vec<f64>, Vec<f64>) {
        let axis: Vec<f64> = (0..size).map(|i| reach * (2.0 * i as f64 / (size - 1) as f64 - 1.0)).collect();
        let mut values = Vec::with_capacity(size * size);
        for y in &axis {
            for x in &axis {
                let r = x.hypot(*y);
                values.push(if r <= 1.0 { self.at(place(90.0 * r, y.atan2(*x).to_degrees())) } else { f64::NAN });
            }
        }
        (axis, values)
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn electrodes_sit_where_they_belong() {
        for name in ["EEG Fp1-REF", "Fc5.", "Cz", "T3", "PO8", "Oz..", "EEG Fpz-Cz", "AF3", "TP9"] {
            assert!(electrode(name).is_some(), "{name}");
        }
        assert_eq!(electrode("T5").unwrap(), "p7");
        for name in ["ECG", "Biceps", "T1", "C7", "X1", "EOG horizontal", "channel 3"] {
            assert_eq!(electrode(name), None, "{name}");
        }
        let at = |n: &str| from_above(position_of(n).unwrap());
        assert_eq!(at("cz"), (0.0, 0.0));
        // left is left, the front is up, pairs are mirror images
        assert!(at("c3").0 < -0.3 && at("c4").0 > 0.3 && at("fz").1 > 0.4 && at("oz").1 < -0.9);
        for (l, r) in [("f3", "f4"), ("po7", "po8"), ("c5", "c6"), ("tp7", "tp8")] {
            assert!((at(l).0 + at(r).0).abs() < 1e-9 && (at(l).1 - at(r).1).abs() < 1e-9);
        }
        // a row goes evenly from the ear to the middle
        let c: Vec<f64> = ["t7", "c5", "c3", "c1", "cz"].iter().map(|n| at(n).0).collect();
        assert!(c.windows(2).all(|w| (w[1] - w[0] - 0.25).abs() < 1e-9), "{c:?}");
    }

    #[test]
    fn a_map_goes_through_its_electrodes() {
        let names = ["fp1", "fp2", "f7", "f3", "fz", "f4", "f8", "t7", "c3", "cz", "c4", "t8", "p7", "p3", "pz", "p4", "p8", "o1", "o2"];
        let places: Vec<Point> = names.iter().map(|n| position_of(n).unwrap()).collect();
        // a smooth field: strong at the back
        let field = |p: Point| 10.0 - 6.0 * p[1] + 2.0 * p[0] * p[2];
        let values: Vec<f64> = places.iter().map(|p| field(*p)).collect();
        let s = Scalp::fit(&places, &values, 0.0).unwrap();
        for (p, v) in places.iter().zip(&values) {
            assert!((s.at(*p) - v).abs() < 1e-6);
        }
        // and is right between them
        for n in ["fc1", "cp2", "po3", "c5", "poz"] {
            let p = position_of(n).unwrap();
            assert!((s.at(p) - field(p)).abs() < 0.35, "{n} {} {}", s.at(p), field(p));
        }
        let (axis, map) = s.map(41, 1.0);
        assert!(map[0].is_nan() && map[20 * 41 + 20].is_finite() && axis[0] == -1.0);
        assert!(map[2 * 41 + 20] > map[38 * 41 + 20], "the back is stronger");
        assert!(Scalp::fit(&places[..3], &values[..3], 0.0).is_err());
    }
}
