//! Image Processing Toolbox equivalents for row-major `f64` images (MRI slices, spectrogram
//! matrices): `imfilter` (Gaussian, mean, median, Sobel, Laplacian, custom kernel), `imadjust`,
//! `histeq`, `adapthisteq` (CLAHE), `imbinarize` (Otsu, adaptive), morphology (erode, dilate,
//! open, close, top-hat), `bwlabel`, `regionprops`, `imresize`, `imrotate`, `edge` (Canny,
//! Sobel), `imgradient`, `bwdist`, `imhist`, `entropyfilt`, `stdfilt`, `rangefilt`, phase
//! correlation registration (`imregcorr` translation) and ROI statistics.

use crate::{Complex64, DspError, DspResult};
use std::f64::consts::PI;

#[derive(Debug, Clone, PartialEq)]
pub struct Image {
    pub rows: usize,
    pub cols: usize,
    pub data: Vec<f64>,
}

impl Image {
    pub fn new(rows: usize, cols: usize, data: Vec<f64>) -> DspResult<Image> {
        if rows == 0 || cols == 0 || data.len() != rows * cols {
            return Err(DspError::InvalidArgument(format!("image needs rows × cols = {} values, got {}", rows * cols, data.len())));
        }
        Ok(Image { rows, cols, data })
    }
    pub fn zeros(rows: usize, cols: usize) -> Image {
        Image { rows, cols, data: vec![0.0; rows * cols] }
    }
    #[inline]
    pub fn get(&self, r: usize, c: usize) -> f64 {
        self.data[r * self.cols + c]
    }
    #[inline]
    pub fn set(&mut self, r: usize, c: usize, v: f64) {
        self.data[r * self.cols + c] = v;
    }
    /// Pixel with replicated borders.
    pub fn at_clamped(&self, r: i64, c: i64) -> f64 {
        let rr = r.clamp(0, self.rows as i64 - 1) as usize;
        let cc = c.clamp(0, self.cols as i64 - 1) as usize;
        self.get(rr, cc)
    }
    pub fn min(&self) -> f64 {
        self.data.iter().copied().fold(f64::INFINITY, f64::min)
    }
    pub fn max(&self) -> f64 {
        self.data.iter().copied().fold(f64::NEG_INFINITY, f64::max)
    }
    pub fn map(&self, f: impl Fn(f64) -> f64) -> Image {
        Image { rows: self.rows, cols: self.cols, data: self.data.iter().map(|v| f(*v)).collect() }
    }
}

// ---------------------------------------------------------------------------------------------
// Linear filtering

/// Correlate with a kernel (row-major `kr × kc`, odd sizes) using replicated borders (`imfilter`).
pub fn imfilter(img: &Image, kernel: &[f64], kr: usize, kc: usize) -> Image {
    let mut out = Image::zeros(img.rows, img.cols);
    let (hr, hc) = ((kr / 2) as i64, (kc / 2) as i64);
    for r in 0..img.rows {
        for c in 0..img.cols {
            let mut acc = 0.0;
            for i in 0..kr {
                for j in 0..kc {
                    acc += kernel[i * kc + j] * img.at_clamped(r as i64 + i as i64 - hr, c as i64 + j as i64 - hc);
                }
            }
            out.set(r, c, acc);
        }
    }
    out
}

pub fn gaussian_kernel(sigma: f64) -> (Vec<f64>, usize) {
    let half = (3.0 * sigma).ceil().max(1.0) as usize;
    let size = 2 * half + 1;
    let mut k = Vec::with_capacity(size * size);
    for i in 0..size {
        for j in 0..size {
            let (di, dj) = (i as f64 - half as f64, j as f64 - half as f64);
            k.push((-(di * di + dj * dj) / (2.0 * sigma * sigma)).exp());
        }
    }
    let s: f64 = k.iter().sum();
    k.iter_mut().for_each(|v| *v /= s);
    (k, size)
}

pub fn gaussian_blur(img: &Image, sigma: f64) -> Image {
    let (k, size) = gaussian_kernel(sigma);
    imfilter(img, &k, size, size)
}

pub fn mean_filter(img: &Image, size: usize) -> Image {
    let size = size.max(1) | 1;
    let k = vec![1.0 / (size * size) as f64; size * size];
    imfilter(img, &k, size, size)
}

/// Neighbourhood statistic over a `size × size` window: "median", "std", "range", "entropy", "min", "max".
pub fn neighbourhood_filter(img: &Image, size: usize, stat: &str) -> Image {
    let size = size.max(1) | 1;
    let h = (size / 2) as i64;
    let mut out = Image::zeros(img.rows, img.cols);
    let mut window = Vec::with_capacity(size * size);
    for r in 0..img.rows {
        for c in 0..img.cols {
            window.clear();
            for i in -h..=h {
                for j in -h..=h {
                    window.push(img.at_clamped(r as i64 + i, c as i64 + j));
                }
            }
            let v = match stat {
                "median" => crate::stats::median(&window),
                "std" => crate::stats::std(&window, 1),
                "range" => crate::stats::max(&window) - crate::stats::min(&window),
                "min" => crate::stats::min(&window),
                "max" => crate::stats::max(&window),
                "entropy" => {
                    // entropy of the 256-bin histogram of the window (bits)
                    let (lo, hi) = (img.min(), img.max());
                    let span = (hi - lo).max(1e-300);
                    let mut counts = [0usize; 256];
                    for &w in &window {
                        let b = (((w - lo) / span) * 255.0).round().clamp(0.0, 255.0) as usize;
                        counts[b] += 1;
                    }
                    let n = window.len() as f64;
                    -counts
                        .iter()
                        .filter(|c| **c > 0)
                        .map(|&c| {
                            let p = c as f64 / n;
                            p * p.log2()
                        })
                        .sum::<f64>()
                }
                _ => crate::stats::mean(&window),
            };
            out.set(r, c, v);
        }
    }
    out
}

pub const SOBEL_X: [f64; 9] = [-1.0, 0.0, 1.0, -2.0, 0.0, 2.0, -1.0, 0.0, 1.0];
pub const SOBEL_Y: [f64; 9] = [-1.0, -2.0, -1.0, 0.0, 0.0, 0.0, 1.0, 2.0, 1.0];
pub const LAPLACIAN: [f64; 9] = [0.0, 1.0, 0.0, 1.0, -4.0, 1.0, 0.0, 1.0, 0.0];

/// Gradient magnitude and direction (degrees) with Sobel kernels (`imgradient`).
pub fn imgradient(img: &Image) -> (Image, Image) {
    let gx = imfilter(img, &SOBEL_X, 3, 3);
    let gy = imfilter(img, &SOBEL_Y, 3, 3);
    let mag = Image { rows: img.rows, cols: img.cols, data: gx.data.iter().zip(&gy.data).map(|(a, b)| (a * a + b * b).sqrt()).collect() };
    let dir = Image { rows: img.rows, cols: img.cols, data: gx.data.iter().zip(&gy.data).map(|(a, b)| b.atan2(*a).to_degrees()).collect() };
    (mag, dir)
}

// ---------------------------------------------------------------------------------------------
// Intensity

/// Histogram with `bins` bins over [min, max] (`imhist`): (bin centres, counts).
pub fn imhist(img: &Image, bins: usize) -> (Vec<f64>, Vec<usize>) {
    let (edges, counts) = crate::stats::histogram(&img.data, bins.max(1), None);
    let centres: Vec<f64> = edges.windows(2).map(|w| 0.5 * (w[0] + w[1])).collect();
    (centres, counts)
}

/// Contrast stretch (`imadjust`): maps [low_in, high_in] (percentiles when `None`: 1% and 99%)
/// onto [low_out, high_out] with gamma.
pub fn imadjust(img: &Image, in_range: Option<(f64, f64)>, out_range: (f64, f64), gamma: f64) -> Image {
    let (lo, hi) = in_range.unwrap_or_else(|| (crate::stats::percentile(&img.data, 1.0), crate::stats::percentile(&img.data, 99.0)));
    let span = (hi - lo).max(1e-300);
    img.map(|v| {
        let t = ((v - lo) / span).clamp(0.0, 1.0).powf(gamma.max(1e-6));
        out_range.0 + t * (out_range.1 - out_range.0)
    })
}

/// Histogram equalisation to `levels` grey levels over [0, 1] (`histeq`).
pub fn histeq(img: &Image, levels: usize) -> Image {
    let levels = levels.max(2);
    let (lo, hi) = (img.min(), img.max());
    let span = (hi - lo).max(1e-300);
    let mut counts = vec![0usize; levels];
    for &v in &img.data {
        let b = (((v - lo) / span) * (levels - 1) as f64).round() as usize;
        counts[b.min(levels - 1)] += 1;
    }
    let n = img.data.len() as f64;
    let mut cdf = Vec::with_capacity(levels);
    let mut acc = 0.0;
    for c in &counts {
        acc += *c as f64 / n;
        cdf.push(acc);
    }
    let cdf_min = cdf.iter().copied().find(|v| *v > 0.0).unwrap_or(0.0);
    img.map(|v| {
        let b = (((v - lo) / span) * (levels - 1) as f64).round() as usize;
        ((cdf[b.min(levels - 1)] - cdf_min) / (1.0 - cdf_min).max(1e-12)).clamp(0.0, 1.0)
    })
}

/// Contrast-limited adaptive histogram equalisation (`adapthisteq`): tiles × tiles regions with
/// clip limit (fraction of the tile size, 0.01 default), bilinear blending between tile mappings.
pub fn clahe(img: &Image, tiles: usize, clip_limit: f64, levels: usize) -> Image {
    let tiles = tiles.clamp(1, 32);
    let levels = levels.clamp(2, 4096);
    let (lo, hi) = (img.min(), img.max());
    let span = (hi - lo).max(1e-300);
    let quant = |v: f64| -> usize { ((((v - lo) / span) * (levels - 1) as f64).round() as usize).min(levels - 1) };
    let th = (img.rows as f64 / tiles as f64).ceil().max(1.0) as usize;
    let tw = (img.cols as f64 / tiles as f64).ceil().max(1.0) as usize;
    let n_tr = img.rows.div_ceil(th);
    let n_tc = img.cols.div_ceil(tw);
    // mapping per tile
    let mut maps: Vec<Vec<f64>> = Vec::with_capacity(n_tr * n_tc);
    for tr in 0..n_tr {
        for tc in 0..n_tc {
            let mut hist = vec![0.0; levels];
            let mut count = 0.0;
            for r in tr * th..((tr + 1) * th).min(img.rows) {
                for c in tc * tw..((tc + 1) * tw).min(img.cols) {
                    hist[quant(img.get(r, c))] += 1.0;
                    count += 1.0;
                }
            }
            let limit = (clip_limit * count).max(1.0);
            let mut excess = 0.0;
            for h in hist.iter_mut() {
                if *h > limit {
                    excess += *h - limit;
                    *h = limit;
                }
            }
            let add = excess / levels as f64;
            hist.iter_mut().for_each(|h| *h += add);
            let mut cdf = Vec::with_capacity(levels);
            let mut acc = 0.0;
            for h in &hist {
                acc += h / count.max(1.0);
                cdf.push(acc.min(1.0));
            }
            maps.push(cdf);
        }
    }
    let mut out = Image::zeros(img.rows, img.cols);
    for r in 0..img.rows {
        for c in 0..img.cols {
            let q = quant(img.get(r, c));
            // tile centre coordinates
            let fr = (r as f64 + 0.5) / th as f64 - 0.5;
            let fc = (c as f64 + 0.5) / tw as f64 - 0.5;
            let r0 = fr.floor().clamp(0.0, (n_tr - 1) as f64) as usize;
            let c0 = fc.floor().clamp(0.0, (n_tc - 1) as f64) as usize;
            let r1 = (r0 + 1).min(n_tr - 1);
            let c1 = (c0 + 1).min(n_tc - 1);
            let wr = (fr - r0 as f64).clamp(0.0, 1.0);
            let wc = (fc - c0 as f64).clamp(0.0, 1.0);
            let m = |tr: usize, tc: usize| maps[tr * n_tc + tc][q];
            let v = (1.0 - wr) * ((1.0 - wc) * m(r0, c0) + wc * m(r0, c1)) + wr * ((1.0 - wc) * m(r1, c0) + wc * m(r1, c1));
            out.set(r, c, v);
        }
    }
    out
}

/// Otsu threshold on the data range (`graythresh`).
pub fn otsu_threshold(img: &Image) -> f64 {
    let bins = 256;
    let (edges, counts) = crate::stats::histogram(&img.data, bins, None);
    let total: f64 = counts.iter().map(|c| *c as f64).sum();
    let centres: Vec<f64> = edges.windows(2).map(|w| 0.5 * (w[0] + w[1])).collect();
    // between-class variance per split; equal maxima (flat regions between two modes) are
    // resolved by taking the middle of the maximal range, as a human would
    let mut criterion = vec![f64::NEG_INFINITY; bins];
    let mut w0 = 0.0;
    let mut sum0 = 0.0;
    let total_sum: f64 = counts.iter().zip(&centres).map(|(c, v)| *c as f64 * v).sum();
    for i in 0..bins {
        w0 += counts[i] as f64;
        sum0 += counts[i] as f64 * centres[i];
        let w1 = total - w0;
        if w0 == 0.0 || w1 == 0.0 {
            continue;
        }
        let m0 = sum0 / w0;
        let m1 = (total_sum - sum0) / w1;
        criterion[i] = w0 * w1 * (m0 - m1).powi(2);
    }
    let best = criterion.iter().copied().fold(f64::NEG_INFINITY, f64::max);
    let maximal: Vec<usize> = (0..bins).filter(|&i| criterion[i] >= best * (1.0 - 1e-9)).collect();
    if maximal.is_empty() {
        return centres[0];
    }
    let first = edges[maximal[0] + 1];
    let last = edges[maximal[maximal.len() - 1] + 1];
    0.5 * (first + last)
}

/// Binarise with a global Otsu threshold or an adaptive local mean threshold
/// (`imbinarize('adaptive')`, window `size`, sensitivity as the offset fraction).
pub fn imbinarize(img: &Image, adaptive: bool, size: usize, sensitivity: f64) -> Image {
    if adaptive {
        let local = mean_filter(img, size.max(3));
        let range = (img.max() - img.min()).max(1e-300);
        Image {
            rows: img.rows,
            cols: img.cols,
            data: img.data.iter().zip(&local.data).map(|(v, m)| if *v > m - (0.5 - sensitivity) * range * 0.1 { 1.0 } else { 0.0 }).collect(),
        }
    } else {
        let t = otsu_threshold(img);
        img.map(|v| if v > t { 1.0 } else { 0.0 })
    }
}

// ---------------------------------------------------------------------------------------------
// Morphology (grey-scale, square or disk structuring element)

fn structuring_offsets(radius: usize, disk: bool) -> Vec<(i64, i64)> {
    let r = radius as i64;
    let mut out = Vec::new();
    for i in -r..=r {
        for j in -r..=r {
            if !disk || (i * i + j * j) as f64 <= (r as f64 + 0.5).powi(2) {
                out.push((i, j));
            }
        }
    }
    out
}

fn morph(img: &Image, radius: usize, disk: bool, erode: bool) -> Image {
    let offsets = structuring_offsets(radius, disk);
    let mut out = Image::zeros(img.rows, img.cols);
    for r in 0..img.rows {
        for c in 0..img.cols {
            let mut v = if erode { f64::INFINITY } else { f64::NEG_INFINITY };
            for &(i, j) in &offsets {
                let p = img.at_clamped(r as i64 + i, c as i64 + j);
                v = if erode { v.min(p) } else { v.max(p) };
            }
            out.set(r, c, v);
        }
    }
    out
}

pub fn imerode(img: &Image, radius: usize, disk: bool) -> Image {
    morph(img, radius, disk, true)
}

pub fn imdilate(img: &Image, radius: usize, disk: bool) -> Image {
    morph(img, radius, disk, false)
}

pub fn imopen(img: &Image, radius: usize, disk: bool) -> Image {
    imdilate(&imerode(img, radius, disk), radius, disk)
}

pub fn imclose(img: &Image, radius: usize, disk: bool) -> Image {
    imerode(&imdilate(img, radius, disk), radius, disk)
}

/// Top-hat: image minus its opening (`imtophat`).
pub fn imtophat(img: &Image, radius: usize, disk: bool) -> Image {
    let o = imopen(img, radius, disk);
    Image { rows: img.rows, cols: img.cols, data: img.data.iter().zip(&o.data).map(|(a, b)| a - b).collect() }
}

// ---------------------------------------------------------------------------------------------
// Connected components

/// Region properties (`regionprops`).
#[derive(Debug, Clone, PartialEq)]
pub struct Region {
    pub label: usize,
    pub area: usize,
    pub centroid: (f64, f64),
    /// (min row, min col, max row, max col)
    pub bounding_box: (usize, usize, usize, usize),
    pub mean_intensity: f64,
    pub perimeter: f64,
    pub eccentricity: f64,
    pub orientation_deg: f64,
    pub equivalent_diameter: f64,
}

/// Label connected components of a binary image (8-connectivity) (`bwlabel`): label image and count.
pub fn bwlabel(binary: &Image) -> (Vec<usize>, usize) {
    let (rows, cols) = (binary.rows, binary.cols);
    let mut labels = vec![0usize; rows * cols];
    let mut next = 0;
    let mut stack = Vec::new();
    for start in 0..rows * cols {
        if binary.data[start] <= 0.0 || labels[start] != 0 {
            continue;
        }
        next += 1;
        labels[start] = next;
        stack.push(start);
        while let Some(idx) = stack.pop() {
            let (r, c) = (idx / cols, idx % cols);
            for dr in -1i64..=1 {
                for dc in -1i64..=1 {
                    let (nr, nc) = (r as i64 + dr, c as i64 + dc);
                    if nr < 0 || nc < 0 || nr >= rows as i64 || nc >= cols as i64 {
                        continue;
                    }
                    let n = nr as usize * cols + nc as usize;
                    if binary.data[n] > 0.0 && labels[n] == 0 {
                        labels[n] = next;
                        stack.push(n);
                    }
                }
            }
        }
    }
    (labels, next)
}

pub fn regionprops(labels: &[usize], n_labels: usize, rows: usize, cols: usize, intensity: Option<&Image>) -> Vec<Region> {
    let mut regions = Vec::with_capacity(n_labels);
    for label in 1..=n_labels {
        let pixels: Vec<(usize, usize)> = (0..rows * cols).filter(|&i| labels[i] == label).map(|i| (i / cols, i % cols)).collect();
        if pixels.is_empty() {
            continue;
        }
        let area = pixels.len();
        let cr = pixels.iter().map(|p| p.0 as f64).sum::<f64>() / area as f64;
        let cc = pixels.iter().map(|p| p.1 as f64).sum::<f64>() / area as f64;
        let min_r = pixels.iter().map(|p| p.0).min().unwrap();
        let max_r = pixels.iter().map(|p| p.0).max().unwrap();
        let min_c = pixels.iter().map(|p| p.1).min().unwrap();
        let max_c = pixels.iter().map(|p| p.1).max().unwrap();
        let mean_intensity = intensity.map(|img| pixels.iter().map(|&(r, c)| img.get(r, c)).sum::<f64>() / area as f64).unwrap_or(f64::NAN);
        // perimeter: boundary pixels (4-neighbour background contact)
        let perimeter = pixels
            .iter()
            .filter(|&&(r, c)| {
                let neighbours = [(r as i64 - 1, c as i64), (r as i64 + 1, c as i64), (r as i64, c as i64 - 1), (r as i64, c as i64 + 1)];
                neighbours
                    .iter()
                    .any(|&(nr, nc)| nr < 0 || nc < 0 || nr >= rows as i64 || nc >= cols as i64 || labels[nr as usize * cols + nc as usize] != label)
            })
            .count() as f64;
        // second moments for eccentricity and orientation
        let (mut mrr, mut mcc, mut mrc) = (0.0, 0.0, 0.0);
        for &(r, c) in &pixels {
            let (dr, dc) = (r as f64 - cr, c as f64 - cc);
            mrr += dr * dr;
            mcc += dc * dc;
            mrc += dr * dc;
        }
        let n = area as f64;
        let (mrr, mcc, mrc) = (mrr / n + 1.0 / 12.0, mcc / n + 1.0 / 12.0, mrc / n);
        let common = ((mrr - mcc).powi(2) + 4.0 * mrc * mrc).sqrt();
        let l1 = (mrr + mcc + common) / 2.0;
        let l2 = ((mrr + mcc - common) / 2.0).max(1e-12);
        let eccentricity = (1.0 - l2 / l1).max(0.0).sqrt();
        let orientation = 0.5 * (2.0 * mrc).atan2(mcc - mrr).to_degrees();
        regions.push(Region {
            label,
            area,
            centroid: (cr, cc),
            bounding_box: (min_r, min_c, max_r, max_c),
            mean_intensity,
            perimeter,
            eccentricity,
            orientation_deg: orientation,
            equivalent_diameter: (4.0 * n / PI).sqrt(),
        });
    }
    regions
}

/// Euclidean distance of every pixel to the nearest non-zero pixel (`bwdist`), exact by brute
/// force on the foreground set (adequate for the slice sizes used here).
pub fn bwdist(binary: &Image) -> Image {
    let (rows, cols) = (binary.rows, binary.cols);
    let mut out = Image::zeros(rows, cols);
    if !binary.data.iter().any(|v| *v > 0.0) {
        out.data.iter_mut().for_each(|v| *v = f64::INFINITY);
        return out;
    }
    // the squared distance along each column, then the lowest parabola along each row
    // (Felzenszwalb & Huttenlocher 2012): exact, and one pass over the picture
    for c in 0..cols {
        let mut last = f64::INFINITY;
        for r in 0..rows {
            last = if binary.data[r * cols + c] > 0.0 { 0.0 } else { last + 1.0 };
            out.data[r * cols + c] = last;
        }
        last = f64::INFINITY;
        for r in (0..rows).rev() {
            last = if binary.data[r * cols + c] > 0.0 { 0.0 } else { last + 1.0 };
            let v = &mut out.data[r * cols + c];
            *v = v.min(last).powi(2);
        }
    }
    for r in 0..rows {
        let line: Vec<f64> = out.data[r * cols..(r + 1) * cols].to_vec();
        let lowest = lowest_parabolas(&line);
        for (c, v) in lowest.into_iter().enumerate() {
            out.data[r * cols + c] = v.sqrt();
        }
    }
    out
}

/// For every place `q` the smallest `(q - p)^2 + f[p]` over all places `p`.
fn lowest_parabolas(f: &[f64]) -> Vec<f64> {
    let mut at: Vec<usize> = Vec::new();
    let mut from: Vec<f64> = Vec::new();
    for q in (0..f.len()).filter(|q| f[*q].is_finite()) {
        let height = |p: usize| f[p] + (p * p) as f64;
        let mut start = f64::NEG_INFINITY;
        while let Some(&p) = at.last() {
            start = (height(q) - height(p)) / (2.0 * (q - p) as f64);
            if start > from[from.len() - 1] {
                break;
            }
            at.pop();
            from.pop();
            start = f64::NEG_INFINITY;
        }
        at.push(q);
        from.push(start);
    }
    let mut k = 0;
    (0..f.len())
        .map(|q| {
            while k + 1 < at.len() && from[k + 1] < q as f64 {
                k += 1;
            }
            at.get(k).map_or(f64::INFINITY, |p| (q as f64 - *p as f64).powi(2) + f[*p])
        })
        .collect()
}

// ---------------------------------------------------------------------------------------------
// Geometry

/// Bilinear resize (`imresize`).
pub fn imresize(img: &Image, rows: usize, cols: usize) -> Image {
    let rows = rows.max(1);
    let cols = cols.max(1);
    let mut out = Image::zeros(rows, cols);
    for r in 0..rows {
        for c in 0..cols {
            let sr = (r as f64 + 0.5) * img.rows as f64 / rows as f64 - 0.5;
            let sc = (c as f64 + 0.5) * img.cols as f64 / cols as f64 - 0.5;
            out.set(r, c, bilinear(img, sr, sc));
        }
    }
    out
}

fn bilinear(img: &Image, r: f64, c: f64) -> f64 {
    let r0 = r.floor();
    let c0 = c.floor();
    let (tr, tc) = (r - r0, c - c0);
    let (r0, c0) = (r0 as i64, c0 as i64);
    (1.0 - tr) * ((1.0 - tc) * img.at_clamped(r0, c0) + tc * img.at_clamped(r0, c0 + 1))
        + tr * ((1.0 - tc) * img.at_clamped(r0 + 1, c0) + tc * img.at_clamped(r0 + 1, c0 + 1))
}

/// Rotate about the centre by `degrees` counter-clockwise, same size, zero fill (`imrotate(..., 'crop')`).
pub fn imrotate(img: &Image, degrees: f64) -> Image {
    let theta = degrees.to_radians();
    let (cos, sin) = (theta.cos(), theta.sin());
    let (cr, cc) = ((img.rows as f64 - 1.0) / 2.0, (img.cols as f64 - 1.0) / 2.0);
    let mut out = Image::zeros(img.rows, img.cols);
    for r in 0..img.rows {
        for c in 0..img.cols {
            let (dy, dx) = (r as f64 - cr, c as f64 - cc);
            // inverse mapping
            let sx = cos * dx - sin * dy + cc;
            let sy = sin * dx + cos * dy + cr;
            if sx >= -0.5 && sy >= -0.5 && sx <= img.cols as f64 - 0.5 && sy <= img.rows as f64 - 0.5 {
                out.set(r, c, bilinear(img, sy, sx));
            }
        }
    }
    out
}

// ---------------------------------------------------------------------------------------------
// Edges

/// Canny edge detector (`edge(I, 'Canny')`): Gaussian smoothing, Sobel gradient, non-maximum
/// suppression and hysteresis thresholds given as fractions of the maximum gradient.
pub fn canny(img: &Image, sigma: f64, low: f64, high: f64) -> Image {
    let smooth = gaussian_blur(img, sigma.max(0.3));
    let (mag, dir) = imgradient(&smooth);
    let gmax = mag.max().max(1e-300);
    let (rows, cols) = (img.rows, img.cols);
    let mut thin = Image::zeros(rows, cols);
    for r in 0..rows {
        for c in 0..cols {
            let m = mag.get(r, c);
            let angle = dir.get(r, c).rem_euclid(180.0);
            let (dr, dc): (i64, i64) = if !(22.5..157.5).contains(&angle) {
                (0, 1)
            } else if angle < 67.5 {
                (1, 1)
            } else if angle < 112.5 {
                (1, 0)
            } else {
                (1, -1)
            };
            let a = mag.at_clamped(r as i64 + dr, c as i64 + dc);
            let b = mag.at_clamped(r as i64 - dr, c as i64 - dc);
            if m >= a && m >= b {
                thin.set(r, c, m / gmax);
            }
        }
    }
    let mut edges = Image::zeros(rows, cols);
    let mut stack = Vec::new();
    for i in 0..rows * cols {
        if thin.data[i] >= high && edges.data[i] == 0.0 {
            edges.data[i] = 1.0;
            stack.push(i);
            while let Some(idx) = stack.pop() {
                let (r, c) = (idx / cols, idx % cols);
                for dr in -1i64..=1 {
                    for dc in -1i64..=1 {
                        let (nr, nc) = (r as i64 + dr, c as i64 + dc);
                        if nr < 0 || nc < 0 || nr >= rows as i64 || nc >= cols as i64 {
                            continue;
                        }
                        let n = nr as usize * cols + nc as usize;
                        if thin.data[n] >= low && edges.data[n] == 0.0 {
                            edges.data[n] = 1.0;
                            stack.push(n);
                        }
                    }
                }
            }
        }
    }
    edges
}

/// Sobel edge map thresholded at `fraction` of the maximum gradient (`edge(I, 'Sobel')`).
pub fn sobel_edges(img: &Image, fraction: f64) -> Image {
    let (mag, _) = imgradient(img);
    let t = fraction.clamp(0.0, 1.0) * mag.max();
    mag.map(|v| if v > t { 1.0 } else { 0.0 })
}

// ---------------------------------------------------------------------------------------------
// Registration and ROI

/// Translation between two images by phase correlation (`imregcorr` translation only):
/// returns (row shift, column shift) that maps `moving` onto `fixed`, and the peak response.
pub fn phase_correlation(fixed: &Image, moving: &Image) -> DspResult<(f64, f64, f64)> {
    if fixed.rows != moving.rows || fixed.cols != moving.cols {
        return Err(DspError::InvalidArgument("phase correlation needs two images of the same size".into()));
    }
    let (rows, cols) = (fixed.rows, fixed.cols);
    let fa = crate::tfa::fft2(&fixed.data, rows, cols);
    let fb = crate::tfa::fft2(&moving.data, rows, cols);
    let cross: Vec<Complex64> = fa
        .iter()
        .zip(&fb)
        .map(|(a, b)| {
            let p = a * b.conj();
            let n = p.norm();
            if n > 1e-12 { p / n } else { Complex64::new(0.0, 0.0) }
        })
        .collect();
    let corr = crate::tfa::ifft2(&cross, rows, cols);
    let (best, peak) = corr.iter().enumerate().fold((0, f64::NEG_INFINITY), |acc, (i, v)| if *v > acc.1 { (i, *v) } else { acc });
    let mut dr = (best / cols) as f64;
    let mut dc = (best % cols) as f64;
    if dr > rows as f64 / 2.0 {
        dr -= rows as f64;
    }
    if dc > cols as f64 / 2.0 {
        dc -= cols as f64;
    }
    Ok((dr, dc, peak))
}

/// Shift an image by integer offsets with zero fill (`imtranslate`).
pub fn imtranslate(img: &Image, dr: i64, dc: i64) -> Image {
    let mut out = Image::zeros(img.rows, img.cols);
    for r in 0..img.rows {
        for c in 0..img.cols {
            let (sr, sc) = (r as i64 - dr, c as i64 - dc);
            if sr >= 0 && sc >= 0 && (sr as usize) < img.rows && (sc as usize) < img.cols {
                out.set(r, c, img.get(sr as usize, sc as usize));
            }
        }
    }
    out
}

/// Statistics inside a mask (`roi` with `regionprops`/`mean2`): mean, std, min, max, area, sum.
pub fn roi_statistics(img: &Image, mask: &Image) -> (f64, f64, f64, f64, usize, f64) {
    let values: Vec<f64> = img.data.iter().zip(&mask.data).filter(|(_, m)| **m > 0.0).map(|(v, _)| *v).collect();
    if values.is_empty() {
        return (f64::NAN, f64::NAN, f64::NAN, f64::NAN, 0, 0.0);
    }
    (
        crate::stats::mean(&values),
        crate::stats::std(&values, 1),
        crate::stats::min(&values),
        crate::stats::max(&values),
        values.len(),
        values.iter().sum(),
    )
}

/// Circular or rectangular mask (`roipoly` substitute): centre (row, col), radius or half sizes.
pub fn mask_ellipse(rows: usize, cols: usize, centre: (f64, f64), half_rows: f64, half_cols: f64) -> Image {
    let mut m = Image::zeros(rows, cols);
    for r in 0..rows {
        for c in 0..cols {
            let dy = (r as f64 - centre.0) / half_rows.max(1e-9);
            let dx = (c as f64 - centre.1) / half_cols.max(1e-9);
            if dy * dy + dx * dx <= 1.0 {
                m.set(r, c, 1.0);
            }
        }
    }
    m
}

#[cfg(test)]
mod tests {
    use super::*;

    fn disc_image(rows: usize, cols: usize, centre: (f64, f64), radius: f64, level: f64) -> Image {
        let mut img = Image::zeros(rows, cols);
        for r in 0..rows {
            for c in 0..cols {
                if (r as f64 - centre.0).powi(2) + (c as f64 - centre.1).powi(2) <= radius * radius {
                    img.set(r, c, level);
                }
            }
        }
        img
    }

    #[test]
    fn filters_and_contrast() {
        let img = disc_image(40, 40, (20.0, 20.0), 8.0, 1.0);
        let blurred = gaussian_blur(&img, 1.5);
        assert!(blurred.get(20, 20) > 0.9 && blurred.get(20, 12) > 0.1 && blurred.get(20, 12) < 0.9);
        assert!((blurred.data.iter().sum::<f64>() - img.data.iter().sum::<f64>()).abs() < 1.0);
        let med = neighbourhood_filter(&img, 3, "median");
        assert_eq!(med.get(20, 20), 1.0);
        let sd = neighbourhood_filter(&img, 3, "std");
        assert!(sd.get(20, 12) > 0.0 && sd.get(20, 20) == 0.0);
        let (mag, _) = imgradient(&img);
        assert!(mag.get(20, 12) > 0.0 && mag.get(20, 20) == 0.0);
        let adj = imadjust(&img.map(|v| v * 100.0 + 50.0), Some((50.0, 150.0)), (0.0, 1.0), 1.0);
        assert!((adj.get(20, 20) - 1.0).abs() < 1e-12 && adj.get(0, 0).abs() < 1e-12);
        let eq = histeq(&img, 64);
        assert!(eq.max() <= 1.0 && eq.min() >= 0.0);
        let cl = clahe(&img, 4, 0.02, 256);
        assert_eq!(cl.data.len(), img.data.len());
        let (centres, counts) = imhist(&img, 10);
        assert_eq!(centres.len(), 10);
        assert_eq!(counts.iter().sum::<usize>(), 1600);
    }

    #[test]
    fn thresholds_morphology_and_regions() {
        let mut img = disc_image(50, 60, (25.0, 20.0), 6.0, 10.0);
        let second = disc_image(50, 60, (25.0, 45.0), 4.0, 10.0);
        for (a, b) in img.data.iter_mut().zip(&second.data) {
            *a += b;
        }
        let noisy = img.map(|v| v + 0.5);
        let t = otsu_threshold(&noisy);
        assert!(t > 1.0 && t < 10.0, "otsu {t}");
        let bin = imbinarize(&noisy, false, 0, 0.5);
        let (labels, n) = bwlabel(&bin);
        assert_eq!(n, 2);
        let props = regionprops(&labels, n, 50, 60, Some(&noisy));
        assert_eq!(props.len(), 2);
        assert!((props[0].centroid.0 - 25.0).abs() < 0.5 && (props[0].centroid.1 - 20.0).abs() < 0.5);
        assert!(props[0].area > 100 && props[1].area < props[0].area);
        assert!((props[0].mean_intensity - 10.5).abs() < 1e-9);
        assert!(props[0].eccentricity < 0.3 && props[0].perimeter > 20.0);
        let opened = imopen(&bin, 5, true);
        let (_, n_open) = bwlabel(&opened);
        assert_eq!(n_open, 1, "opening with a radius-5 disk removes the small blob");
        let dil = imdilate(&bin, 1, false);
        assert!(dil.data.iter().sum::<f64>() > bin.data.iter().sum::<f64>());
        let closed = imclose(&bin, 1, false);
        assert_eq!(closed.data.iter().sum::<f64>(), bin.data.iter().sum::<f64>());
        let dist = bwdist(&bin);
        assert_eq!(dist.get(25, 20), 0.0);
        assert!((dist.get(25, 0) - 14.0).abs() < 1e-9);
        let adaptive = imbinarize(&noisy, true, 15, 0.5);
        assert_eq!(adaptive.data.len(), noisy.data.len());
        let hat = imtophat(&noisy, 2, true);
        assert!(hat.max() >= 0.0);
    }

    #[test]
    fn geometry_edges_and_registration() {
        let img = disc_image(64, 64, (32.0, 32.0), 10.0, 1.0);
        let small = imresize(&img, 32, 32);
        assert!((small.data.iter().sum::<f64>() * 4.0 - img.data.iter().sum::<f64>()).abs() < 40.0);
        let rotated = imrotate(&img, 45.0);
        assert!((rotated.data.iter().sum::<f64>() - img.data.iter().sum::<f64>()).abs() < 30.0);
        let edges = canny(&img, 1.0, 0.1, 0.3);
        let n_edges = edges.data.iter().sum::<f64>();
        assert!(n_edges > 40.0 && n_edges < 120.0, "edge pixels {n_edges}");
        assert_eq!(edges.get(32, 32), 0.0);
        let sob = sobel_edges(&img, 0.5);
        assert!(sob.data.iter().sum::<f64>() > 30.0);
        let moved = imtranslate(&img, 3, -5);
        let (dr, dc, peak) = phase_correlation(&img, &moved).unwrap();
        assert!((dr + 3.0).abs() < 1e-9 && (dc - 5.0).abs() < 1e-9, "shift {dr} {dc}");
        assert!(peak > 0.5);
        let mask = mask_ellipse(64, 64, (32.0, 32.0), 5.0, 5.0);
        let (mean, sd, _, _, area, _) = roi_statistics(&img, &mask);
        assert!((mean - 1.0).abs() < 1e-12 && sd == 0.0 && area > 60);
    }

    #[test]
    fn distances_are_exact() {
        let mut seed = 3u64;
        for (rows, cols, share) in [(17, 23, 40), (1, 30, 9), (30, 1, 9), (12, 12, 200)] {
            let mut img = Image::zeros(rows, cols);
            for v in img.data.iter_mut() {
                seed = seed.wrapping_mul(6364136223846793005).wrapping_add(1442695040888963407);
                *v = f64::from(((seed >> 33) % share) == 0);
            }
            img.data[rows * cols / 2] = 1.0;
            let marks: Vec<(f64, f64)> = (0..rows * cols).filter(|i| img.data[*i] > 0.0).map(|i| ((i / cols) as f64, (i % cols) as f64)).collect();
            let fast = bwdist(&img);
            for (i, d) in fast.data.iter().enumerate() {
                let (r, c) = ((i / cols) as f64, (i % cols) as f64);
                let slow = marks.iter().map(|(a, b)| (a - r).hypot(b - c)).fold(f64::INFINITY, f64::min);
                assert!((d - slow).abs() < 1e-9, "{rows} x {cols} at {r}, {c}: {d} {slow}");
            }
        }
        assert!(bwdist(&Image::zeros(3, 3)).data.iter().all(|d| d.is_infinite()));
    }
}
