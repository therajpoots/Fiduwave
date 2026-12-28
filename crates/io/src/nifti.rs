//! NIfTI-1/2 reader (.nii and .nii.gz) for MRI signal extraction. A 4-D volume becomes region
//! time series: a brain mask by Otsu's threshold on the mean image, k-means parcellation of the
//! mask voxels into `n_regions` compact regions, the mean time course of every region plus the
//! global mean, an optional spherical ROI, and a middle-slice preview image for the heat-map view.

use crate::{ImportOptions, IoError, IoResult, source_file};
use fiduwave_signal_model::{Channel, ImagePreview, Recording, SignalType, Unit};
use std::io::Read;
use std::path::Path;

#[derive(Debug, Clone)]
pub struct NiftiVolume {
    pub dims: [usize; 4],
    pub pixdim: [f64; 4],
    /// Repetition time in seconds (pixdim[4], with the time unit from xyzt_units).
    pub tr_s: f64,
    pub datatype: u16,
    pub description: String,
    /// Voxel values ordered x fastest, then y, z, t (NIfTI order), already scaled.
    pub data: Vec<f32>,
}

impl NiftiVolume {
    pub fn n_voxels(&self) -> usize {
        self.dims[0] * self.dims[1] * self.dims[2]
    }
    #[inline]
    pub fn at(&self, x: usize, y: usize, z: usize, t: usize) -> f32 {
        self.data[((t * self.dims[2] + z) * self.dims[1] + y) * self.dims[0] + x]
    }
}

fn read_bytes(path: &Path) -> IoResult<Vec<u8>> {
    let raw = std::fs::read(path)?;
    let gz = path.extension().map(|e| e.eq_ignore_ascii_case("gz")).unwrap_or(false) || (raw.len() > 2 && raw[0] == 0x1f && raw[1] == 0x8b);
    if gz {
        let mut out = Vec::new();
        flate2::read::GzDecoder::new(&raw[..]).read_to_end(&mut out).map_err(|e| IoError::Format(format!("gzip: {e}")))?;
        Ok(out)
    } else {
        Ok(raw)
    }
}

/// Parse NIfTI bytes.
pub fn parse(bytes: &[u8]) -> IoResult<NiftiVolume> {
    if bytes.len() < 348 {
        return Err(IoError::Format("file too small for a NIfTI header".into()));
    }
    let sizeof_hdr_le = u32::from_le_bytes([bytes[0], bytes[1], bytes[2], bytes[3]]);
    let sizeof_hdr_be = u32::from_be_bytes([bytes[0], bytes[1], bytes[2], bytes[3]]);
    let (le, version) = if sizeof_hdr_le == 348 {
        (true, 1)
    } else if sizeof_hdr_be == 348 {
        (false, 1)
    } else if sizeof_hdr_le == 540 {
        (true, 2)
    } else if sizeof_hdr_be == 540 {
        (false, 2)
    } else {
        return Err(IoError::Format("not a NIfTI-1 or NIfTI-2 header".into()));
    };
    let rd16 = |i: usize| -> u16 { if le { u16::from_le_bytes([bytes[i], bytes[i + 1]]) } else { u16::from_be_bytes([bytes[i], bytes[i + 1]]) } };
    let rd32f = |i: usize| -> f32 {
        let b = [bytes[i], bytes[i + 1], bytes[i + 2], bytes[i + 3]];
        if le { f32::from_le_bytes(b) } else { f32::from_be_bytes(b) }
    };
    let rd64f = |i: usize| -> f64 {
        let mut b = [0u8; 8];
        b.copy_from_slice(&bytes[i..i + 8]);
        if le { f64::from_le_bytes(b) } else { f64::from_be_bytes(b) }
    };
    let rd64i = |i: usize| -> i64 {
        let mut b = [0u8; 8];
        b.copy_from_slice(&bytes[i..i + 8]);
        if le { i64::from_le_bytes(b) } else { i64::from_be_bytes(b) }
    };
    let (dims, pixdim, datatype, scl_slope, scl_inter, vox_offset, xyzt_units, descrip) = if version == 1 {
        let ndim = rd16(40) as usize;
        let mut dims = [1usize; 4];
        for (k, d) in dims.iter_mut().enumerate() {
            if k < ndim {
                *d = rd16(42 + 2 * k) as usize;
            }
        }
        let mut pix = [1.0f64; 4];
        for (k, p) in pix.iter_mut().enumerate() {
            *p = rd32f(76 + 4 * (k + 1)) as f64;
        }
        let dt = rd16(70);
        let slope = rd32f(112) as f64;
        let inter = rd32f(116) as f64;
        let off = rd32f(108) as usize;
        let units = bytes[123];
        let desc = String::from_utf8_lossy(&bytes[148..228]).trim_end_matches('\0').trim().to_string();
        (dims, pix, dt, slope, inter, off, units, desc)
    } else {
        if bytes.len() < 540 {
            return Err(IoError::Format("truncated NIfTI-2 header".into()));
        }
        let ndim = rd64i(16) as usize;
        let mut dims = [1usize; 4];
        for (k, d) in dims.iter_mut().enumerate() {
            if k < ndim {
                *d = rd64i(24 + 8 * k) as usize;
            }
        }
        let mut pix = [1.0f64; 4];
        for (k, p) in pix.iter_mut().enumerate() {
            *p = rd64f(104 + 8 * (k + 1));
        }
        let dt = rd16(12);
        let slope = rd64f(176);
        let inter = rd64f(184);
        let off = rd64i(168) as usize;
        let units = (rd32(bytes, 500, le) & 0xff) as u8;
        let desc = String::from_utf8_lossy(&bytes[240..320]).trim_end_matches('\0').trim().to_string();
        (dims, pix, dt, slope, inter, off, units, desc)
    };
    let n = dims.iter().product::<usize>();
    let (bytes_per, kind): (usize, &str) = match datatype {
        2 => (1, "u8"),
        4 => (2, "i16"),
        8 => (4, "i32"),
        16 => (4, "f32"),
        64 => (8, "f64"),
        256 => (1, "i8"),
        512 => (2, "u16"),
        768 => (4, "u32"),
        1024 => (8, "i64"),
        1280 => (8, "u64"),
        other => {
            return Err(IoError::Unsupported(format!(
                "this NIfTI file holds values of the type {other}, which cannot be read; complex and colour images are not supported"
            )));
        }
    };
    let start = vox_offset.max(if version == 1 { 352 } else { 544 });
    if bytes.len() < start + n * bytes_per {
        return Err(IoError::Format(format!("NIfTI data truncated: need {} bytes, have {}", start + n * bytes_per, bytes.len())));
    }
    let slope = if scl_slope == 0.0 || !scl_slope.is_finite() { 1.0 } else { scl_slope };
    let inter = if scl_inter.is_finite() { scl_inter } else { 0.0 };
    let mut data = Vec::with_capacity(n);
    let d = &bytes[start..start + n * bytes_per];
    for i in 0..n {
        let b = &d[i * bytes_per..(i + 1) * bytes_per];
        let v: f64 = match kind {
            "u8" => b[0] as f64,
            "i8" => b[0] as i8 as f64,
            "i16" => (if le { i16::from_le_bytes([b[0], b[1]]) } else { i16::from_be_bytes([b[0], b[1]]) }) as f64,
            "u16" => (if le { u16::from_le_bytes([b[0], b[1]]) } else { u16::from_be_bytes([b[0], b[1]]) }) as f64,
            "i32" => (if le { i32::from_le_bytes([b[0], b[1], b[2], b[3]]) } else { i32::from_be_bytes([b[0], b[1], b[2], b[3]]) }) as f64,
            "u32" => (if le { u32::from_le_bytes([b[0], b[1], b[2], b[3]]) } else { u32::from_be_bytes([b[0], b[1], b[2], b[3]]) }) as f64,
            "f32" => (if le { f32::from_le_bytes([b[0], b[1], b[2], b[3]]) } else { f32::from_be_bytes([b[0], b[1], b[2], b[3]]) }) as f64,
            "f64" => {
                let mut a = [0u8; 8];
                a.copy_from_slice(b);
                if le { f64::from_le_bytes(a) } else { f64::from_be_bytes(a) }
            }
            "i64" => {
                let mut a = [0u8; 8];
                a.copy_from_slice(b);
                (if le { i64::from_le_bytes(a) } else { i64::from_be_bytes(a) }) as f64
            }
            "u64" => {
                let mut a = [0u8; 8];
                a.copy_from_slice(b);
                (if le { u64::from_le_bytes(a) } else { u64::from_be_bytes(a) }) as f64
            }
            _ => 0.0,
        };
        data.push((v * slope + inter) as f32);
    }
    // time units: bits 3-5 of xyzt_units: 8 = s, 16 = ms, 32 = µs
    let tunit = xyzt_units & 0x38;
    let tr_s = match tunit {
        16 => pixdim[3] / 1000.0,
        32 => pixdim[3] / 1e6,
        _ => pixdim[3],
    };
    let tr_s = if tr_s > 0.0 && tr_s.is_finite() { tr_s } else { 1.0 };
    Ok(NiftiVolume { dims, pixdim, tr_s, datatype, description: descrip, data })
}

fn rd32(b: &[u8], i: usize, le: bool) -> u32 {
    let a = [b[i], b[i + 1], b[i + 2], b[i + 3]];
    if le { u32::from_le_bytes(a) } else { u32::from_be_bytes(a) }
}

/// Otsu threshold on the mean image.
pub fn otsu(values: &[f32]) -> f32 {
    let lo = values.iter().copied().fold(f32::INFINITY, f32::min);
    let hi = values.iter().copied().fold(f32::NEG_INFINITY, f32::max);
    if !(hi > lo) {
        return lo;
    }
    let bins = 256;
    let mut hist = vec![0usize; bins];
    for &v in values {
        let b = (((v - lo) / (hi - lo)) * (bins as f32 - 1.0)).round() as usize;
        hist[b.min(bins - 1)] += 1;
    }
    let total = values.len() as f64;
    let sum: f64 = hist.iter().enumerate().map(|(i, c)| i as f64 * *c as f64).sum();
    let (mut sum_b, mut w_b, mut best, mut thr) = (0.0, 0.0, 0.0, 0usize);
    for i in 0..bins {
        w_b += hist[i] as f64;
        if w_b == 0.0 {
            continue;
        }
        let w_f = total - w_b;
        if w_f == 0.0 {
            break;
        }
        sum_b += i as f64 * hist[i] as f64;
        let m_b = sum_b / w_b;
        let m_f = (sum - sum_b) / w_f;
        let between = w_b * w_f * (m_b - m_f) * (m_b - m_f);
        if between > best {
            best = between;
            thr = i;
        }
    }
    lo + (thr as f32 / (bins as f32 - 1.0)) * (hi - lo)
}

/// Build the recording: mask → k-means regions → mean time series.
pub fn to_recording(vol: &NiftiVolume, path: &Path, opts: &ImportOptions) -> IoResult<Recording> {
    let [nx, ny, nz, nt] = vol.dims;
    if nt < 2 {
        return Err(IoError::Unsupported(
            "this NIfTI volume has a single time point; signal extraction needs a 4-D (fMRI) series. Use the MRI slice viewer block for images."
                .into(),
        ));
    }
    let nvox = nx * ny * nz;
    let mut mean = vec![0.0f32; nvox];
    for t in 0..nt {
        for v in 0..nvox {
            mean[v] += vol.data[t * nvox + v];
        }
    }
    for m in &mut mean {
        *m /= nt as f32;
    }
    let thr = otsu(&mean);
    let mask: Vec<usize> = (0..nvox).filter(|&v| mean[v] > thr).collect();
    if mask.len() < 10 {
        return Err(IoError::Format("brain mask is empty (Otsu threshold found no foreground voxels)".into()));
    }
    let n_regions = opts.n_regions.unwrap_or(16).clamp(1, 200).min(mask.len() / 5).max(1);
    // k-means on physical voxel coordinates (mm) for compact regions; subsample for speed
    let step = (mask.len() / 20000).max(1);
    let pts: Vec<Vec<f64>> = mask
        .iter()
        .step_by(step)
        .map(|&v| {
            let x = v % nx;
            let y = (v / nx) % ny;
            let z = v / (nx * ny);
            vec![x as f64 * vol.pixdim[0], y as f64 * vol.pixdim[1], z as f64 * vol.pixdim[2]]
        })
        .collect();
    let km = fiduwave_dsp::linalg::kmeans(&pts, n_regions, 30, 1, false).map_err(|e| IoError::Format(e.to_string()))?;
    // assign all mask voxels to the nearest centroid
    let mut region_of = vec![usize::MAX; nvox];
    for &v in &mask {
        let x = (v % nx) as f64 * vol.pixdim[0];
        let y = ((v / nx) % ny) as f64 * vol.pixdim[1];
        let z = (v / (nx * ny)) as f64 * vol.pixdim[2];
        let mut best = (0usize, f64::INFINITY);
        for (k, c) in km.centroids.iter().enumerate() {
            let d = (c[0] - x).powi(2) + (c[1] - y).powi(2) + (c[2] - z).powi(2);
            if d < best.1 {
                best = (k, d);
            }
        }
        region_of[v] = best.0;
    }
    let mut sums = vec![vec![0.0f64; nt]; n_regions];
    let mut counts = vec![0usize; n_regions];
    let mut global = vec![0.0f64; nt];
    for &v in &mask {
        let r = region_of[v];
        counts[r] += 1;
        for t in 0..nt {
            let val = vol.data[t * nvox + v] as f64;
            sums[r][t] += val;
            global[t] += val;
        }
    }
    let fs = 1.0 / vol.tr_s;
    let mut rec = Recording::new(path.file_stem().map(|s| s.to_string_lossy().replace(".nii", "")).unwrap_or_else(|| "nifti".into()));
    rec.source = Some(source_file(path, "nifti")?);
    rec.channels.push(Channel::new("global_mean", SignalType::Bold, Unit::Au, fs, global.iter().map(|v| v / mask.len() as f64).collect()));
    for r in 0..n_regions {
        if counts[r] == 0 {
            continue;
        }
        let c = &km.centroids[r];
        let name = format!("roi_{:02} ({:.0},{:.0},{:.0}mm)", r + 1, c[0], c[1], c[2]);
        rec.channels.push(Channel::new(name, SignalType::Bold, Unit::Au, fs, sums[r].iter().map(|v| v / counts[r] as f64).collect()));
    }
    if let Some((cx, cy, cz, radius_mm)) = opts.roi_sphere {
        let mut acc = vec![0.0f64; nt];
        let mut n = 0usize;
        for v in 0..nvox {
            let x = (v % nx) as f64 * vol.pixdim[0];
            let y = ((v / nx) % ny) as f64 * vol.pixdim[1];
            let z = (v / (nx * ny)) as f64 * vol.pixdim[2];
            if (x - cx as f64 * vol.pixdim[0]).powi(2) + (y - cy as f64 * vol.pixdim[1]).powi(2) + (z - cz as f64 * vol.pixdim[2]).powi(2)
                <= radius_mm * radius_mm
            {
                n += 1;
                for t in 0..nt {
                    acc[t] += vol.data[t * nvox + v] as f64;
                }
            }
        }
        if n > 0 {
            rec.channels.push(Channel::new(
                format!("sphere_roi ({cx},{cy},{cz}) r={radius_mm}mm"),
                SignalType::Bold,
                Unit::Au,
                fs,
                acc.iter().map(|v| v / n as f64).collect(),
            ));
        }
    }
    // previews: middle axial slice of the mean image and the region map
    let z = nz / 2;
    let slice: Vec<f64> = (0..ny).flat_map(|y| (0..nx).map(move |x| (x, y))).map(|(x, y)| mean[(z * ny + y) * nx + x] as f64).collect();
    rec.images.push(ImagePreview { name: format!("mean image, axial slice {z}"), rows: ny, cols: nx, data: slice });
    let regions: Vec<f64> = (0..ny)
        .flat_map(|y| (0..nx).map(move |x| (x, y)))
        .map(|(x, y)| {
            let r = region_of[(z * ny + y) * nx + x];
            if r == usize::MAX { 0.0 } else { (r + 1) as f64 }
        })
        .collect();
    rec.images.push(ImagePreview { name: format!("region map, axial slice {z}"), rows: ny, cols: nx, data: regions });
    rec.metadata.notes = Some(format!(
        "NIfTI {}x{}x{} voxels × {} volumes, TR {} s, {} mask voxels, Otsu threshold {:.3}. {}",
        nx,
        ny,
        nz,
        nt,
        vol.tr_s,
        mask.len(),
        thr,
        vol.description
    ));
    Ok(rec)
}

pub fn read(path: &Path, opts: &ImportOptions) -> IoResult<Recording> {
    let bytes = read_bytes(path)?;
    let vol = parse(&bytes)?;
    to_recording(&vol, path, opts)
}

/// Load one 2-D slice (axial `z`, time `t`) as an image preview without building time series.
pub fn read_slice(path: &Path, z: Option<usize>, t: usize) -> IoResult<ImagePreview> {
    let bytes = read_bytes(path)?;
    let vol = parse(&bytes)?;
    let [nx, ny, nz, nt] = vol.dims;
    let z = z.unwrap_or(nz / 2).min(nz.saturating_sub(1));
    let t = t.min(nt.saturating_sub(1));
    let data: Vec<f64> = (0..ny).flat_map(|y| (0..nx).map(move |x| (x, y))).map(|(x, y)| vol.at(x, y, z, t) as f64).collect();
    Ok(ImagePreview { name: format!("slice z={z} t={t}"), rows: ny, cols: nx, data })
}

/// Serialise a small volume to NIfTI-1 bytes (float32, little endian), used for tests and for
/// the synthetic-data generator.
pub fn encode_f32(dims: [usize; 4], pixdim: [f64; 4], tr_s: f64, data: &[f32]) -> Vec<u8> {
    let mut h = vec![0u8; 352];
    h[0..4].copy_from_slice(&348u32.to_le_bytes());
    let ndim: u16 = if dims[3] > 1 { 4 } else { 3 };
    h[40..42].copy_from_slice(&ndim.to_le_bytes());
    for k in 0..4 {
        h[42 + 2 * k..44 + 2 * k].copy_from_slice(&(dims[k] as u16).to_le_bytes());
    }
    for k in 4..8 {
        h[42 + 2 * k..44 + 2 * k].copy_from_slice(&1u16.to_le_bytes());
    }
    h[70..72].copy_from_slice(&16u16.to_le_bytes()); // float32
    h[72..74].copy_from_slice(&32u16.to_le_bytes());
    h[76..80].copy_from_slice(&1.0f32.to_le_bytes());
    for k in 0..3 {
        h[80 + 4 * k..84 + 4 * k].copy_from_slice(&(pixdim[k] as f32).to_le_bytes());
    }
    h[92..96].copy_from_slice(&(tr_s as f32).to_le_bytes());
    h[108..112].copy_from_slice(&352.0f32.to_le_bytes());
    h[112..116].copy_from_slice(&1.0f32.to_le_bytes());
    h[123] = 2 | 8; // mm, s
    h[344..348].copy_from_slice(b"n+1\0");
    let mut out = h;
    for v in data {
        out.extend_from_slice(&v.to_le_bytes());
    }
    out
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn synthetic_volume_round_trip_and_regions() {
        let dims = [8usize, 8, 4, 30];
        let nvox = 8 * 8 * 4;
        let mut data = vec![0.0f32; nvox * 30];
        for t in 0..30 {
            for v in 0..nvox {
                let x = v % 8;
                let inside = (2..6).contains(&x);
                data[t * nvox + v] = if inside { 100.0 + 5.0 * ((t as f32) * 0.5).sin() + x as f32 } else { 1.0 };
            }
        }
        let bytes = encode_f32(dims, [2.0, 2.0, 3.0, 2.0], 2.0, &data);
        let vol = parse(&bytes).unwrap();
        assert_eq!(vol.dims, dims);
        assert!((vol.tr_s - 2.0).abs() < 1e-6);
        let dir = std::env::temp_dir().join("fiduwave_nifti");
        std::fs::create_dir_all(&dir).unwrap();
        let p = dir.join("t.nii");
        std::fs::write(&p, &bytes).unwrap();
        let rec = read(&p, &ImportOptions { n_regions: Some(3), ..Default::default() }).unwrap();
        assert!(rec.channels.len() >= 2);
        assert!((rec.channels[0].fs - 0.5).abs() < 1e-9);
        assert_eq!(rec.channels[0].len(), 30);
        assert_eq!(rec.images.len(), 2);
        let sl = read_slice(&p, None, 3).unwrap();
        assert_eq!(sl.rows * sl.cols, 64);
    }
}
