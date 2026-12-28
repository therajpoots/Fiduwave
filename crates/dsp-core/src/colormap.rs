//! Colour maps shared by the app's heat maps and the SVG figure writer. The classic MATLAB maps
//! follow their published formulas; the perceptual maps (viridis, magma, inferno, plasma, cividis)
//! interpolate anchors of the matplotlib maps, which are in the public domain.

pub const NAMES: &[&str] = &[
    "viridis",
    "parula",
    "turbo",
    "magma",
    "inferno",
    "plasma",
    "cividis",
    "jet",
    "hot",
    "gray",
    "bone",
    "copper",
    "pink",
    "cool",
    "hsv",
    "spring",
    "summer",
    "autumn",
    "winter",
    "diverging",
];

fn lerp(anchors: &[[f32; 3]], t: f32) -> [u8; 3] {
    let n = anchors.len();
    let t = t.clamp(0.0, 1.0) * (n as f32 - 1.0);
    let i = (t.floor() as usize).min(n - 2);
    let f = t - i as f32;
    let (a, b) = (anchors[i], anchors[i + 1]);
    std::array::from_fn(|k| (a[k] + f * (b[k] - a[k])).round() as u8)
}

const VIRIDIS: [[f32; 3]; 8] = [
    [68.0, 1.0, 84.0],
    [71.0, 44.0, 122.0],
    [59.0, 81.0, 139.0],
    [44.0, 113.0, 142.0],
    [33.0, 144.0, 141.0],
    [39.0, 173.0, 129.0],
    [92.0, 200.0, 99.0],
    [253.0, 231.0, 37.0],
];
const PARULA: [[f32; 3]; 9] = [
    [62.0, 38.0, 168.0],
    [63.0, 80.0, 220.0],
    [34.0, 123.0, 240.0],
    [19.0, 158.0, 222.0],
    [21.0, 186.0, 187.0],
    [86.0, 203.0, 133.0],
    [181.0, 204.0, 75.0],
    [245.0, 199.0, 50.0],
    [249.0, 251.0, 21.0],
];
const TURBO: [[f32; 3]; 9] = [
    [48.0, 18.0, 59.0],
    [70.0, 107.0, 227.0],
    [40.0, 187.0, 236.0],
    [50.0, 240.0, 178.0],
    [149.0, 251.0, 81.0],
    [222.0, 223.0, 33.0],
    [254.0, 162.0, 38.0],
    [222.0, 72.0, 15.0],
    [122.0, 4.0, 3.0],
];
const MAGMA: [[f32; 3]; 9] = [
    [0.0, 0.0, 4.0],
    [28.0, 16.0, 68.0],
    [79.0, 18.0, 123.0],
    [129.0, 37.0, 129.0],
    [181.0, 54.0, 122.0],
    [229.0, 80.0, 100.0],
    [251.0, 135.0, 97.0],
    [254.0, 194.0, 135.0],
    [252.0, 253.0, 191.0],
];
const INFERNO: [[f32; 3]; 9] = [
    [0.0, 0.0, 4.0],
    [31.0, 12.0, 72.0],
    [85.0, 15.0, 109.0],
    [136.0, 34.0, 106.0],
    [186.0, 54.0, 85.0],
    [227.0, 89.0, 51.0],
    [249.0, 140.0, 10.0],
    [249.0, 201.0, 50.0],
    [252.0, 255.0, 164.0],
];
const PLASMA: [[f32; 3]; 9] = [
    [13.0, 8.0, 135.0],
    [76.0, 2.0, 161.0],
    [126.0, 3.0, 168.0],
    [170.0, 35.0, 149.0],
    [204.0, 71.0, 120.0],
    [230.0, 108.0, 92.0],
    [248.0, 149.0, 64.0],
    [253.0, 197.0, 39.0],
    [240.0, 249.0, 33.0],
];
const CIVIDIS: [[f32; 3]; 9] = [
    [0.0, 34.0, 78.0],
    [18.0, 53.0, 112.0],
    [59.0, 73.0, 108.0],
    [87.0, 93.0, 109.0],
    [112.0, 113.0, 115.0],
    [138.0, 134.0, 120.0],
    [165.0, 156.0, 116.0],
    [195.0, 179.0, 105.0],
    [254.0, 232.0, 56.0],
];
const JET: [[f32; 3]; 9] = [
    [0.0, 0.0, 128.0],
    [0.0, 0.0, 255.0],
    [0.0, 128.0, 255.0],
    [0.0, 255.0, 255.0],
    [128.0, 255.0, 128.0],
    [255.0, 255.0, 0.0],
    [255.0, 128.0, 0.0],
    [255.0, 0.0, 0.0],
    [128.0, 0.0, 0.0],
];
const HSV: [[f32; 3]; 7] =
    [[255.0, 0.0, 0.0], [255.0, 255.0, 0.0], [0.0, 255.0, 0.0], [0.0, 255.0, 255.0], [0.0, 0.0, 255.0], [255.0, 0.0, 255.0], [255.0, 0.0, 0.0]];
const DIVERGING: [[f32; 3]; 3] = [[40.0, 80.0, 220.0], [255.0, 255.0, 255.0], [255.0, 70.0, 50.0]];

/// MATLAB's `hot`: red rises first, then green, then blue.
fn hot(t: f32) -> [f32; 3] {
    [(t / 0.375).min(1.0), ((t - 0.375) / 0.375).clamp(0.0, 1.0), ((t - 0.75) / 0.25).clamp(0.0, 1.0)]
}

/// Whether the name is a known map.
pub fn known(name: &str) -> bool {
    let n = name.trim().to_ascii_lowercase();
    n.starts_with(CUSTOM) || NAMES.contains(&n.as_str()) || matches!(n.as_str(), "grey" | "bwr" | "coolwarm" | "default")
}

/// Colour for `t` in 0 to 1 under the named map (unknown names fall back to viridis).
pub fn color(name: &str, t: f32) -> [u8; 3] {
    let t = if t.is_finite() { t.clamp(0.0, 1.0) } else { 0.0 };
    if let Some(list) = name.strip_prefix(CUSTOM) {
        return stepped(&parse_custom(list), t);
    }
    let unit = |c: [f32; 3]| c.map(|v| (v.clamp(0.0, 1.0) * 255.0).round() as u8);
    match name.trim().to_ascii_lowercase().as_str() {
        "parula" | "default" => lerp(&PARULA, t),
        "jet" => lerp(&JET, t),
        "turbo" => lerp(&TURBO, t),
        "magma" => lerp(&MAGMA, t),
        "inferno" => lerp(&INFERNO, t),
        "plasma" => lerp(&PLASMA, t),
        "cividis" => lerp(&CIVIDIS, t),
        "hsv" => lerp(&HSV, t),
        "hot" => unit(hot(t)),
        "gray" | "grey" => unit([t; 3]),
        "bone" => {
            let h = hot(t);
            unit([(7.0 * t + h[2]) / 8.0, (7.0 * t + h[1]) / 8.0, (7.0 * t + h[0]) / 8.0])
        }
        "copper" => unit([1.25 * t, 0.7812 * t, 0.4975 * t]),
        "pink" => {
            let h = hot(t);
            unit([((2.0 * t + h[0]) / 3.0).sqrt(), ((2.0 * t + h[1]) / 3.0).sqrt(), ((2.0 * t + h[2]) / 3.0).sqrt()])
        }
        "cool" => unit([t, 1.0 - t, 1.0]),
        "spring" => unit([1.0, t, 1.0 - t]),
        "summer" => unit([t, 0.5 + t / 2.0, 0.4]),
        "autumn" => unit([1.0, t, 0.0]),
        "winter" => unit([0.0, t, 0.5 + (1.0 - t) / 2.0]),
        "diverging" | "bwr" | "coolwarm" => lerp(&DIVERGING, t),
        _ => lerp(&VIRIDIS, t),
    }
}

/// Marks a map that a script gave as a matrix: `custom:RRGGBB,RRGGBB,...`.
const CUSTOM: &str = "custom:";

fn parse_custom(list: &str) -> Vec<[u8; 3]> {
    let part = |h: &str, i: usize| h.get(i..i + 2).and_then(|x| u8::from_str_radix(x, 16).ok()).unwrap_or(0);
    let colours: Vec<[u8; 3]> = list.split(',').map(|h| [part(h, 0), part(h, 2), part(h, 4)]).collect();
    if colours.is_empty() { vec![[0; 3]] } else { colours }
}

/// A list of colours divides the scale into equal steps, as in MATLAB: no colours in between.
fn stepped(colours: &[[u8; 3]], t: f32) -> [u8; 3] {
    colours[((t * colours.len() as f32) as usize).min(colours.len() - 1)]
}

/// 256 colours of a map, for painting many points quickly.
pub fn table(name: &str) -> Vec<[u8; 3]> {
    if let Some(list) = name.strip_prefix(CUSTOM) {
        let colours = parse_custom(list);
        return (0..256).map(|i| stepped(&colours, i as f32 / 255.0)).collect();
    }
    (0..256).map(|i| color(name, i as f32 / 255.0)).collect()
}

/// The entry of a `table` for `t` in 0 to 1.
pub fn at(table: &[[u8; 3]], t: f32) -> [u8; 3] {
    let t = if t.is_finite() { t.clamp(0.0, 1.0) } else { 0.0 };
    table[((t * (table.len() - 1) as f32).round() as usize).min(table.len() - 1)]
}

/// A map as MATLAB gives it: `n` rows of red, green and blue from 0 to 1.
pub fn matrix(name: &str, n: usize) -> Vec<[f64; 3]> {
    (0..n).map(|i| color(name, if n > 1 { i as f32 / (n - 1) as f32 } else { 0.0 }).map(|v| v as f64 / 255.0)).collect()
}

/// The name for a matrix of colours: a known map when it looks like one, else a custom map.
pub fn name_of(rows: &[[f64; 3]]) -> String {
    let same = |name: &&&str| matrix(name, rows.len()).iter().zip(rows).all(|(a, b)| (0..3).all(|k| (a[k] - b[k]).abs() < 0.006));
    if rows.len() > 3 {
        if let Some(name) = NAMES.iter().find(same) {
            return name.to_string();
        }
    }
    let hex = |c: &[f64; 3]| c.iter().map(|v| format!("{:02X}", (v.clamp(0.0, 1.0) * 255.0).round() as u8)).collect::<String>();
    let step = rows.len().div_ceil(64).max(1);
    format!("{CUSTOM}{}", rows.iter().step_by(step).map(hex).collect::<Vec<_>>().join(","))
}

/// Lower and upper colour limits for a matrix: the 2nd to 98th percentile (`clip`), the full range,
/// or symmetric about zero for diverging maps.
pub fn limits(data: &[f64], name: &str, clip: bool, clim: Option<(f64, f64)>) -> (f64, f64) {
    if let Some(c) = clim {
        return c;
    }
    let mut v: Vec<f64> = data.iter().copied().filter(|x| x.is_finite()).collect();
    if v.is_empty() {
        return (0.0, 1.0);
    }
    v.sort_by(|a, b| a.total_cmp(b));
    let (lo, hi) =
        if clip { (v[(v.len() as f64 * 0.02) as usize], v[((v.len() as f64 * 0.98) as usize).min(v.len() - 1)]) } else { (v[0], v[v.len() - 1]) };
    if matches!(name, "diverging" | "bwr" | "coolwarm") {
        let a = lo.abs().max(hi.abs());
        (-a, a)
    } else if hi > lo {
        (lo, hi)
    } else {
        (lo, lo + 1.0)
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    /// End points of the classic maps, from their formulas.
    #[test]
    fn classic_maps_have_their_end_colours() {
        for (name, first, last) in [
            ("hot", [0, 0, 0], [255, 255, 255]),
            ("cool", [0, 255, 255], [255, 0, 255]),
            ("spring", [255, 0, 255], [255, 255, 0]),
            ("summer", [0, 128, 102], [255, 255, 102]),
            ("autumn", [255, 0, 0], [255, 255, 0]),
            ("winter", [0, 0, 255], [0, 255, 128]),
            ("copper", [0, 0, 0], [255, 199, 127]),
            ("bone", [0, 0, 0], [255, 255, 255]),
            ("pink", [0, 0, 0], [255, 255, 255]),
            ("gray", [0, 0, 0], [255, 255, 255]),
        ] {
            assert_eq!((color(name, 0.0), color(name, 1.0)), (first, last), "{name}");
        }
    }

    /// Every listed map is a map of its own.
    #[test]
    fn maps_differ() {
        let sample = |n: &str| (0..=16).map(|i| color(n, i as f32 / 16.0)).collect::<Vec<_>>();
        for (i, a) in NAMES.iter().enumerate() {
            assert!(known(a));
            for b in &NAMES[i + 1..] {
                assert_ne!(sample(a), sample(b), "{a} and {b}");
            }
        }
    }

    #[test]
    fn matrices_find_their_name_again() {
        for name in NAMES.iter().filter(|n| **n != "diverging") {
            assert_eq!(name_of(&matrix(name, 256)), *name);
        }
        let own = name_of(&[[1.0, 0.0, 0.0], [0.0, 0.0, 1.0]]);
        assert_eq!(own, "custom:FF0000,0000FF");
        assert_eq!(color(&own, 0.0), [255, 0, 0]);
        assert_eq!(color(&own, 0.49), [255, 0, 0]);
        assert_eq!(color(&own, 0.51), [0, 0, 255]);
        assert_eq!(at(&table(&own), 1.0), [0, 0, 255]);
        assert!(known(&own));
    }
}
