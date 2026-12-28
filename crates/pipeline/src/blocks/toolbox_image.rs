//! Image Processing Toolbox blocks on matrices (MRI slices, spectrogram images): filtering,
//! contrast, thresholds and morphology, connected regions, geometry, edges, distance transform,
//! registration and ROI statistics.

use super::{matrix_output, number_list, scalars_output, simple};
use crate::{BlockDef, Category, Matrix, MatrixKind, ParamDef, RunInput, Scalar, StepOutput, Value};
use fiduwave_dsp::image::{self, Image};
use fiduwave_signal_model::{DataKind, Params, ParamsExt};
use std::collections::BTreeMap;

fn image_of(v: &Value) -> Result<(Image, Matrix), String> {
    let m = v.as_matrix().ok_or_else(|| format!("needs a matrix (image) input, got {}", v.summary()))?;
    Ok((Image::new(m.rows, m.cols, m.data.clone()).map_err(|e| e.to_string())?, m.clone()))
}

fn output(input: &RunInput, template: &Matrix, img: Image, label: &str) -> StepOutput {
    let mut m = template.clone();
    m.rows = img.rows;
    m.cols = img.cols;
    m.data = img.data;
    m.kind = MatrixKind::Image;
    if m.x.len() != m.cols {
        m.x = Vec::new();
    }
    if m.y.len() != m.rows {
        m.y = Vec::new();
    }
    m.value_label = label.into();
    matrix_output(input, m)
}

fn run_filter(input: &RunInput, p: &Params) -> Result<StepOutput, String> {
    let (img, tpl) = image_of(input.value)?;
    let method = p.str_or("method", "gaussian");
    let size = p.usize_or("size", 3);
    let out = match method {
        "gaussian" => image::gaussian_blur(&img, p.f64_or("sigma", 1.0)),
        "mean" => image::mean_filter(&img, size),
        "median" | "std" | "range" | "entropy" | "min" | "max" => image::neighbourhood_filter(&img, size, method),
        "sobel" => image::imgradient(&img).0,
        "laplacian" => image::imfilter(&img, &image::LAPLACIAN, 3, 3),
        "custom" => {
            let k = number_list(p, "kernel");
            let n = (k.len() as f64).sqrt().round() as usize;
            if n == 0 || n * n != k.len() {
                return Err("the kernel must be a square list of numbers".into());
            }
            image::imfilter(&img, &k, n, n)
        }
        _ => return Err(format!("unknown filter '{method}'")),
    };
    Ok(output(input, &tpl, out, method).with_text(format!(
        "{method} filter{}",
        if matches!(method, "gaussian") {
            format!(" (σ = {})", p.f64_or("sigma", 1.0))
        } else if matches!(method, "mean" | "median" | "std" | "range" | "entropy" | "min" | "max") {
            format!(" ({size}×{size} window)")
        } else {
            String::new()
        }
    )))
}

fn run_contrast(input: &RunInput, p: &Params) -> Result<StepOutput, String> {
    let (img, tpl) = image_of(input.value)?;
    let method = p.str_or("method", "imadjust");
    let out = match method {
        "histeq" => image::histeq(&img, p.usize_or("levels", 256)),
        "clahe" => image::clahe(&img, p.usize_or("tiles", 8), p.f64_or("clip_limit", 0.01), p.usize_or("levels", 256)),
        _ => {
            let lo = p.f64_or("low_in", f64::NAN);
            let hi = p.f64_or("high_in", f64::NAN);
            image::imadjust(&img, if lo.is_finite() && hi.is_finite() && hi > lo { Some((lo, hi)) } else { None }, (0.0, 1.0), p.f64_or("gamma", 1.0))
        }
    };
    Ok(output(input, &tpl, out, method).with_text(format!("{method}: output scaled to [0, 1]")))
}

fn run_threshold(input: &RunInput, p: &Params) -> Result<StepOutput, String> {
    let (img, tpl) = image_of(input.value)?;
    let adaptive = p.str_or("method", "otsu") == "adaptive";
    let mut bin = image::imbinarize(&img, adaptive, p.usize_or("window", 25), p.f64_or("sensitivity", 0.5));
    let t = if adaptive { f64::NAN } else { image::otsu_threshold(&img) };
    let radius = p.usize_or("radius", 1);
    let disk = p.str_or("shape", "disk") == "disk";
    let morph = p.str_or("morphology", "none");
    bin = match morph {
        "erode" => image::imerode(&bin, radius, disk),
        "dilate" => image::imdilate(&bin, radius, disk),
        "open" => image::imopen(&bin, radius, disk),
        "close" => image::imclose(&bin, radius, disk),
        "tophat" => image::imtophat(&img, radius, disk),
        _ => bin,
    };
    let fraction = bin.data.iter().filter(|v| **v > 0.0).count() as f64 / bin.data.len() as f64;
    let mut out = output(input, &tpl, bin, "mask");
    out.scalars.insert("threshold".into(), Scalar::new(t, "", "image.threshold.out.threshold"));
    out.scalars.insert("foreground_fraction".into(), Scalar::new(fraction, "", "image.threshold.out.foreground_fraction"));
    Ok(out.with_text(format!(
        "{} threshold{}{}; {:.1}% foreground",
        if adaptive { "adaptive local-mean" } else { "Otsu" },
        if adaptive { String::new() } else { format!(" at {t:.4}") },
        if morph != "none" { format!(", then {morph} with a radius-{radius} {}", if disk { "disk" } else { "square" }) } else { String::new() },
        100.0 * fraction
    )))
}

fn run_regions(input: &RunInput, p: &Params) -> Result<StepOutput, String> {
    let (img, _) = image_of(input.value)?;
    let bin = if p.bool_or("already_binary", false) { img.clone() } else { image::imbinarize(&img, false, 0, 0.5) };
    let (labels, n) = image::bwlabel(&bin);
    let min_area = p.usize_or("min_area", 1);
    let props: Vec<image::Region> =
        image::regionprops(&labels, n, img.rows, img.cols, Some(&img)).into_iter().filter(|r| r.area >= min_area).collect();
    let rows: Vec<Vec<f64>> = props
        .iter()
        .map(|r| {
            vec![
                r.label as f64,
                r.area as f64,
                r.centroid.0,
                r.centroid.1,
                r.bounding_box.0 as f64,
                r.bounding_box.1 as f64,
                r.bounding_box.2 as f64,
                r.bounding_box.3 as f64,
                r.mean_intensity,
                r.perimeter,
                r.eccentricity,
                r.orientation_deg,
                r.equivalent_diameter,
            ]
        })
        .collect();
    let mut table = Matrix::from_rows(MatrixKind::Table, rows);
    table.col_labels = [
        "label",
        "area",
        "centroid row",
        "centroid col",
        "min row",
        "min col",
        "max row",
        "max col",
        "mean intensity",
        "perimeter",
        "eccentricity",
        "orientation (deg)",
        "equivalent diameter",
    ]
    .iter()
    .map(|s| s.to_string())
    .collect();
    let largest = props.iter().max_by_key(|r| r.area);
    let mut out = matrix_output(input, table);
    out.scalars.insert("n_regions".into(), Scalar::new(props.len() as f64, "", "image.regions.out.n_regions"));
    out.scalars.insert("largest_area".into(), Scalar::new(largest.map(|r| r.area as f64).unwrap_or(0.0), "pixels", "image.regions.out.largest_area"));
    out.scalars.insert("total_area".into(), Scalar::new(props.iter().map(|r| r.area as f64).sum(), "pixels", "image.regions.out.total_area"));
    Ok(out.with_text(format!(
        "{} connected regions (8-connectivity, area ≥ {min_area}); largest {} pixels",
        props.len(),
        largest.map(|r| r.area).unwrap_or(0)
    )))
}

fn run_geometry(input: &RunInput, p: &Params) -> Result<StepOutput, String> {
    let (img, tpl) = image_of(input.value)?;
    let method = p.str_or("method", "resize");
    let out = match method {
        "rotate" => image::imrotate(&img, p.f64_or("angle_deg", 90.0)),
        "translate" => image::imtranslate(&img, p.f64_or("shift_rows", 0.0).round() as i64, p.f64_or("shift_cols", 0.0).round() as i64),
        "transpose" => {
            let mut t = Image::zeros(img.cols, img.rows);
            for r in 0..img.rows {
                for c in 0..img.cols {
                    t.set(c, r, img.get(r, c));
                }
            }
            t
        }
        _ => {
            let f = p.f64_or("scale", 0.5).max(0.01);
            image::imresize(&img, ((img.rows as f64 * f).round() as usize).max(1), ((img.cols as f64 * f).round() as usize).max(1))
        }
    };
    let (r, c) = (out.rows, out.cols);
    Ok(output(input, &tpl, out, method).with_text(format!("{method} → {r}×{c}")))
}

fn run_edges(input: &RunInput, p: &Params) -> Result<StepOutput, String> {
    let (img, tpl) = image_of(input.value)?;
    let method = p.str_or("method", "canny");
    let out = match method {
        "sobel" => image::sobel_edges(&img, p.f64_or("threshold", 0.3)),
        "gradient" => image::imgradient(&img).0,
        "direction" => image::imgradient(&img).1,
        _ => image::canny(&img, p.f64_or("sigma", 1.4), p.f64_or("low", 0.1), p.f64_or("high", 0.3)),
    };
    let edge_fraction =
        if matches!(method, "canny" | "sobel") { out.data.iter().filter(|v| **v > 0.0).count() as f64 / out.data.len() as f64 } else { f64::NAN };
    let mut o = output(input, &tpl, out, method);
    o.scalars.insert("edge_fraction".into(), Scalar::new(edge_fraction, "", "image.edges.out.edge_fraction"));
    Ok(o.with_text(format!(
        "{method} edges{}",
        if edge_fraction.is_finite() { format!(": {:.2}% of the pixels", 100.0 * edge_fraction) } else { String::new() }
    )))
}

fn run_distance(input: &RunInput, p: &Params) -> Result<StepOutput, String> {
    let (img, tpl) = image_of(input.value)?;
    let bin = if p.bool_or("already_binary", false) { img.clone() } else { image::imbinarize(&img, false, 0, 0.5) };
    let d = image::bwdist(&bin);
    let max = d.data.iter().copied().filter(|v| v.is_finite()).fold(0.0, f64::max);
    let mut out = output(input, &tpl, d, "distance (pixels)");
    out.scalars.insert("max_distance".into(), Scalar::new(max, "pixels", "image.distance.out.max_distance"));
    Ok(out.with_text(format!("Euclidean distance to the nearest foreground pixel; maximum {max:.2} pixels")))
}

fn run_register(input: &RunInput, p: &Params) -> Result<StepOutput, String> {
    let (fixed, tpl) = image_of(input.value)?;
    let second = input.second.ok_or("connect the moving image as the second input")?;
    let (moving, _) = image_of(second)?;
    let (dr, dc, peak) = image::phase_correlation(&fixed, &moving).map_err(|e| e.to_string())?;
    let aligned = image::imtranslate(&moving, dr.round() as i64, dc.round() as i64);
    let _ = p;
    let mut out = output(input, &tpl, aligned, "registered");
    out.scalars.insert("shift_rows".into(), Scalar::new(dr, "pixels", "image.register.out.shift_rows"));
    out.scalars.insert("shift_cols".into(), Scalar::new(dc, "pixels", "image.register.out.shift_cols"));
    out.scalars.insert("peak_response".into(), Scalar::new(peak, "", "image.register.out.peak_response"));
    Ok(out.with_text(format!("phase correlation: the moving image is shifted by ({dr}, {dc}) pixels (rows, cols) relative to the fixed one (peak {peak:.3}); output is the moving image shifted back")))
}

fn run_roi(input: &RunInput, p: &Params) -> Result<StepOutput, String> {
    let (img, _) = image_of(input.value)?;
    let centre_r = p.f64_or("centre_row", img.rows as f64 / 2.0);
    let centre_c = p.f64_or("centre_col", img.cols as f64 / 2.0);
    let half_r = p.f64_or("half_height", img.rows as f64 / 4.0);
    let half_c = p.f64_or("half_width", img.cols as f64 / 4.0);
    let mask = if p.str_or("shape", "ellipse") == "rectangle" {
        let mut m = Image::zeros(img.rows, img.cols);
        for r in 0..img.rows {
            for c in 0..img.cols {
                if (r as f64 - centre_r).abs() <= half_r && (c as f64 - centre_c).abs() <= half_c {
                    m.set(r, c, 1.0);
                }
            }
        }
        m
    } else {
        image::mask_ellipse(img.rows, img.cols, (centre_r, centre_c), half_r, half_c)
    };
    let (mean, sd, min, max, area, sum) = image::roi_statistics(&img, &mask);
    let outside: Vec<f64> = img.data.iter().zip(&mask.data).filter(|(_, m)| **m == 0.0).map(|(v, _)| *v).collect();
    let mut m = BTreeMap::new();
    m.insert("mean".into(), mean);
    m.insert("std".into(), sd);
    m.insert("min".into(), min);
    m.insert("max".into(), max);
    m.insert("area".into(), area as f64);
    m.insert("sum".into(), sum);
    m.insert("contrast_to_outside".into(), if outside.is_empty() { f64::NAN } else { mean - fiduwave_dsp::stats::mean(&outside) });
    m.insert("snr".into(), if outside.len() > 1 { mean / fiduwave_dsp::stats::std(&outside, 1).max(1e-300) } else { f64::NAN });
    let o = scalars_output(input, "image.roi", "", &m);
    Ok(o.with_text(format!("ROI ({}, centre ({centre_r:.0}, {centre_c:.0}), half sizes {half_r:.0}×{half_c:.0}): mean {mean:.4}, SD {sd:.4}, min {min:.4}, max {max:.4}, {area} pixels; contrast to outside {:.4}, SNR {:.2}", p.str_or("shape", "ellipse"), m["contrast_to_outside"], m["snr"])))
}

fn run_histogram(input: &RunInput, p: &Params) -> Result<StepOutput, String> {
    let (img, _) = image_of(input.value)?;
    let bins = p.usize_or("bins", 64).max(2);
    let (centres, counts) = image::imhist(&img, bins);
    let mut facts = input.facts.clone();
    facts.kind = DataKind::Scalars;
    let mut out = StepOutput::new(
        Value::Waveform {
            t_s: centres,
            y: counts.iter().map(|c| *c as f64).collect(),
            unit: fiduwave_signal_model::Unit::Au,
            name: "image histogram".into(),
        },
        facts,
    );
    out.scalars.insert("otsu_threshold".into(), Scalar::new(image::otsu_threshold(&img), "", "image.histogram.out.otsu_threshold"));
    out.scalars.insert("mean".into(), Scalar::new(fiduwave_dsp::stats::mean(&img.data), "", "image.histogram.out.mean"));
    Ok(out.with_text(format!("intensity histogram with {bins} bins; Otsu threshold {:.4}", image::otsu_threshold(&img))))
}

pub fn blocks() -> Vec<BlockDef> {
    vec![
        simple(
            "image.filter",
            "Image filter (Gaussian, mean, median, std, range, entropy, Sobel, Laplacian, custom kernel)",
            Category::Image,
            "MATLAB imfilter, imgaussfilt, medfilt2, stdfilt, rangefilt, entropyfilt, fspecial",
            DataKind::Matrix,
            DataKind::Matrix,
            vec![
                ParamDef::choice(
                    "method",
                    "gaussian",
                    &["median", "sobel"],
                    &["gaussian", "mean", "median", "std", "range", "entropy", "min", "max", "sobel", "laplacian", "custom"],
                ),
                ParamDef::num("sigma", 1.0, &[2.0], 0.1, 50.0),
                ParamDef::int("size", 3, &[5], 1, 51),
                ParamDef::text("kernel", "0, -1, 0, -1, 5, -1, 0, -1, 0"),
            ],
            vec![],
            vec![],
            run_filter,
        ),
        simple(
            "image.contrast",
            "Contrast (imadjust, histogram equalisation, CLAHE)",
            Category::Image,
            "MATLAB imadjust, histeq, adapthisteq",
            DataKind::Matrix,
            DataKind::Matrix,
            vec![
                ParamDef::choice("method", "imadjust", &["histeq", "clahe"], &["imadjust", "histeq", "clahe"]),
                ParamDef::num("low_in", f64::NAN, &[], -1e12, 1e12).advanced(),
                ParamDef::num("high_in", f64::NAN, &[], -1e12, 1e12).advanced(),
                ParamDef::num("gamma", 1.0, &[0.5, 2.0], 0.05, 10.0),
                ParamDef::int("levels", 256, &[], 2, 4096).advanced(),
                ParamDef::int("tiles", 8, &[4], 1, 32),
                ParamDef::num("clip_limit", 0.01, &[0.02], 0.001, 1.0),
            ],
            vec![],
            vec![],
            run_contrast,
        ),
        simple(
            "image.threshold",
            "Threshold and morphology",
            Category::Image,
            "MATLAB imbinarize (Otsu, adaptive), graythresh, imerode, imdilate, imopen, imclose, imtophat, strel",
            DataKind::Matrix,
            DataKind::Matrix,
            vec![
                ParamDef::choice("method", "otsu", &["adaptive"], &["otsu", "adaptive"]),
                ParamDef::int("window", 25, &[], 3, 501),
                ParamDef::num("sensitivity", 0.5, &[], 0.0, 1.0),
                ParamDef::choice("morphology", "none", &["open", "close"], &["none", "erode", "dilate", "open", "close", "tophat"]),
                ParamDef::int("radius", 1, &[2, 3], 1, 50),
                ParamDef::choice("shape", "disk", &[], &["disk", "square"]),
            ],
            vec!["threshold", "foreground_fraction"],
            vec![],
            run_threshold,
        ),
        simple(
            "image.regions",
            "Connected regions and their properties",
            Category::Image,
            "MATLAB bwlabel, bwconncomp, regionprops",
            DataKind::Matrix,
            DataKind::Matrix,
            vec![ParamDef::boolean("already_binary", false, &[]), ParamDef::int("min_area", 1, &[10], 1, 1_000_000)],
            vec!["n_regions", "largest_area", "total_area"],
            vec![],
            run_regions,
        ),
        simple(
            "image.geometry",
            "Resize, rotate, translate, transpose",
            Category::Image,
            "MATLAB imresize, imrotate, imtranslate",
            DataKind::Matrix,
            DataKind::Matrix,
            vec![
                ParamDef::choice("method", "resize", &["rotate"], &["resize", "rotate", "translate", "transpose"]),
                ParamDef::num("scale", 0.5, &[2.0], 0.01, 20.0),
                ParamDef::num("angle_deg", 90.0, &[45.0], -360.0, 360.0),
                ParamDef::num("shift_rows", 0.0, &[], -10000.0, 10000.0),
                ParamDef::num("shift_cols", 0.0, &[], -10000.0, 10000.0),
            ],
            vec![],
            vec![],
            run_geometry,
        ),
        simple(
            "image.edges",
            "Edges and gradients (Canny, Sobel)",
            Category::Image,
            "MATLAB edge, imgradient",
            DataKind::Matrix,
            DataKind::Matrix,
            vec![
                ParamDef::choice("method", "canny", &["sobel", "gradient"], &["canny", "sobel", "gradient", "direction"]),
                ParamDef::num("sigma", 1.4, &[], 0.3, 20.0),
                ParamDef::num("low", 0.1, &[], 0.0, 1.0),
                ParamDef::num("high", 0.3, &[], 0.0, 1.0),
                ParamDef::num("threshold", 0.3, &[], 0.0, 1.0),
            ],
            vec!["edge_fraction"],
            vec![],
            run_edges,
        ),
        simple(
            "image.distance",
            "Distance transform",
            Category::Image,
            "MATLAB bwdist",
            DataKind::Matrix,
            DataKind::Matrix,
            vec![ParamDef::boolean("already_binary", false, &[])],
            vec!["max_distance"],
            vec![],
            run_distance,
        ),
        simple(
            "image.register",
            "Register two images (translation by phase correlation)",
            Category::Image,
            "MATLAB imregcorr (translation), imregtform",
            DataKind::Matrix,
            DataKind::Matrix,
            vec![ParamDef::step_ref("second_input")],
            vec!["shift_rows", "shift_cols", "peak_response"],
            vec![],
            run_register,
        ),
        simple(
            "image.roi",
            "Region-of-interest statistics",
            Category::Image,
            "MATLAB roipoly, regionprops, mean2, std2",
            DataKind::Matrix,
            DataKind::Scalars,
            vec![
                ParamDef::choice("shape", "ellipse", &["rectangle"], &["ellipse", "rectangle"]),
                ParamDef::num("centre_row", 0.0, &[], 0.0, 1e6),
                ParamDef::num("centre_col", 0.0, &[], 0.0, 1e6),
                ParamDef::num("half_height", 10.0, &[], 0.5, 1e6),
                ParamDef::num("half_width", 10.0, &[], 0.5, 1e6),
            ],
            vec!["mean", "std", "min", "max", "area", "sum", "contrast_to_outside", "snr"],
            vec![],
            run_roi,
        ),
        simple(
            "image.histogram",
            "Image histogram",
            Category::Image,
            "MATLAB imhist",
            DataKind::Matrix,
            DataKind::Scalars,
            vec![ParamDef::int("bins", 64, &[256], 2, 4096)],
            vec!["otsu_threshold", "mean"],
            vec![],
            run_histogram,
        ),
    ]
}
