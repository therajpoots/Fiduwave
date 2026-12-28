//! Writes an MP4 file with one H.264 track; the index comes first so that playback can start at once.

pub struct Sample {
    /// Length in frames of the constant frame rate.
    pub frames: u32,
    pub key: bool,
    pub data: Vec<u8>,
}

pub struct Track {
    pub width: u16,
    pub height: u16,
    pub fps: u32,
    /// The `avcC` record of the encoder.
    pub config: Vec<u8>,
    /// Colour primaries, transfer and matrix (ISO 23091-2 code points).
    pub color: (u16, u16, u16),
    pub samples: Vec<Sample>,
}

fn atom(name: &[u8; 4], parts: &[&[u8]]) -> Vec<u8> {
    let size = 8 + parts.iter().map(|p| p.len()).sum::<usize>();
    let mut out = Vec::with_capacity(size);
    out.extend((size as u32).to_be_bytes());
    out.extend(name);
    for p in parts {
        out.extend(*p);
    }
    out
}

fn be32(values: &[u32]) -> Vec<u8> {
    values.iter().flat_map(|v| v.to_be_bytes()).collect()
}

const UNITY: [u32; 9] = [0x10000, 0, 0, 0, 0x10000, 0, 0, 0, 0x4000_0000];

impl Track {
    pub fn to_mp4(&self) -> Vec<u8> {
        const TICKS: u32 = 512;
        let scale = self.fps * TICKS;
        let total: u32 = self.samples.iter().map(|s| s.frames * TICKS).sum();
        let ftyp = atom(b"ftyp", &[b"isom", &be32(&[0x200]), b"isomiso2avc1mp41"]);
        let build = |first_byte: u32| {
            let mut offsets = Vec::new();
            let mut at = first_byte;
            for s in &self.samples {
                offsets.push(at);
                at += s.data.len() as u32;
            }
            let mut runs: Vec<(u32, u32)> = Vec::new();
            for s in &self.samples {
                match runs.last_mut() {
                    Some((n, d)) if *d == s.frames * TICKS => *n += 1,
                    _ => runs.push((1, s.frames * TICKS)),
                }
            }
            let count = self.samples.len() as u32;
            let stts = atom(b"stts", &[&be32(&[0, runs.len() as u32]), &be32(&runs.iter().flat_map(|r| [r.0, r.1]).collect::<Vec<_>>())]);
            let keys: Vec<u32> = self.samples.iter().enumerate().filter(|(_, s)| s.key).map(|(i, _)| i as u32 + 1).collect();
            let stss = atom(b"stss", &[&be32(&[0, keys.len() as u32]), &be32(&keys)]);
            let stsc = atom(b"stsc", &[&be32(&[0, 1, 1, 1, 1])]);
            let stsz = atom(b"stsz", &[&be32(&[0, 0, count]), &be32(&self.samples.iter().map(|s| s.data.len() as u32).collect::<Vec<_>>())]);
            let stco = atom(b"stco", &[&be32(&[0, count]), &be32(&offsets)]);
            let config = atom(b"avcC", &[&self.config]);
            let (p, t, m) = self.color;
            let colr = atom(b"colr", &[b"nclx", &p.to_be_bytes(), &t.to_be_bytes(), &m.to_be_bytes(), &[0]]);
            let mut entry = vec![0u8; 6];
            entry.extend(1u16.to_be_bytes());
            entry.extend([0u8; 16]);
            entry.extend(self.width.to_be_bytes());
            entry.extend(self.height.to_be_bytes());
            entry.extend(be32(&[0x0048_0000, 0x0048_0000, 0]));
            entry.extend(1u16.to_be_bytes());
            entry.extend([0u8; 32]);
            entry.extend(0x18u16.to_be_bytes());
            entry.extend(0xFFFFu16.to_be_bytes());
            let entry = atom(b"avc1", &[&entry, &config, &colr]);
            let stsd = atom(b"stsd", &[&be32(&[0, 1]), &entry]);
            let stbl = atom(b"stbl", &[&stsd, &stts, &stss, &stsc, &stsz, &stco]);
            let dinf = atom(b"dinf", &[&atom(b"dref", &[&be32(&[0, 1]), &atom(b"url ", &[&be32(&[1])])])]);
            let vmhd = atom(b"vmhd", &[&be32(&[1, 0, 0])]);
            let minf = atom(b"minf", &[&vmhd, &dinf, &stbl]);
            let hdlr = atom(b"hdlr", &[&be32(&[0, 0]), b"vide", &be32(&[0, 0, 0]), b"Fiduwave\0"]);
            let mdhd = atom(b"mdhd", &[&be32(&[0, 0, 0, scale, total, 0x55C4_0000])]);
            let mdia = atom(b"mdia", &[&mdhd, &hdlr, &minf]);
            let tkhd = atom(
                b"tkhd",
                &[&be32(&[3, 0, 0, 1, 0, total, 0, 0, 0, 0]), &be32(&UNITY), &be32(&[(self.width as u32) << 16, (self.height as u32) << 16])],
            );
            let trak = atom(b"trak", &[&tkhd, &mdia]);
            let mvhd = atom(b"mvhd", &[&be32(&[0, 0, 0, scale, total, 0x10000, 0x0100_0000, 0, 0]), &be32(&UNITY), &be32(&[0, 0, 0, 0, 0, 0, 2])]);
            atom(b"moov", &[&mvhd, &trak])
        };
        let moov_len = build(0).len();
        let moov = build((ftyp.len() + moov_len + 8) as u32);
        let payload: usize = self.samples.iter().map(|s| s.data.len()).sum();
        let mut out = Vec::with_capacity(ftyp.len() + moov.len() + 8 + payload);
        out.extend(&ftyp);
        out.extend(&moov);
        out.extend(((payload + 8) as u32).to_be_bytes());
        out.extend(b"mdat");
        for s in &self.samples {
            out.extend(&s.data);
        }
        out
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn offsets_point_at_the_samples() {
        let t = Track {
            width: 64,
            height: 32,
            fps: 30,
            config: vec![1, 2, 3],
            color: (1, 13, 6),
            samples: vec![Sample { frames: 1, key: true, data: vec![7; 5] }, Sample { frames: 3, key: false, data: vec![9; 4] }],
        };
        let f = t.to_mp4();
        let at = f.windows(4).position(|w| w == b"stco").unwrap() + 4;
        let read = |i: usize| u32::from_be_bytes(f[at + i * 4..at + i * 4 + 4].try_into().unwrap()) as usize;
        assert_eq!(read(1), 2);
        assert_eq!(&f[read(2)..read(2) + 5], &[7; 5]);
        assert_eq!(&f[read(3)..read(3) + 4], &[9; 4]);
        assert_eq!(f.len(), read(3) + 4);
    }
}
