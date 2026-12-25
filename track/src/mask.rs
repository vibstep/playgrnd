//! The parts of the vehicle that a camera sees (a drone's frame, landing gear, propeller guards): pixels whose
//! content does not move with the scene. A corner or a photometric point on such a part, or on its outline against
//! the moving background, looks like a point at infinity straight ahead; the mask keeps both front ends away.
//!
//! `make`: from n images spread over a recording (those in which the scene has moved: a mean absolute difference
//! above `MIN_DIFF` grey levels from the last one used) the mean image and the mean gradient magnitude are taken. An edge
//! of the vehicle is in the same place in every image, so the gradient of the mean image is as strong as the mean
//! gradient there; the edges of the scene average out. Pixels where the gradient of the mean image is above
//! `MIN_GRAD` grey levels per pixel and above `RATIO` of the mean gradient magnitude are static; groups of fewer than
//! `MIN_GROUP` of them are dropped, the rest is grown by `radius` pixels. Usable is what can then be reached from the
//! middle of the image without crossing a static pixel: the region between an outline and the image border (the
//! inside of the part, where only reflections make gradients) is masked with it. A mask that covers more than
//! `MAX_SHARE` of the image is refused (a recording that hardly moves): everything stays usable.
use crate::img::{self, Gray};
use crate::util;
use rayon::prelude::*;
use std::path::Path;

const MIN_GRAD: f32 = 3.0;
const MIN_DIFF: f32 = 8.0;
const RATIO: f32 = 0.5;
const MIN_GROUP: usize = 30;
const MAX_SHARE: f64 = 0.4;

/// The mask of camera `cam` of the recording `mav0` (255 usable, 0 vehicle), and a line for the log.
pub fn make(mav0: &Path, cam: &str, n: usize, radius: usize) -> Result<(Gray, String), String> {
    let frames = util::read_cam_csv(&mav0.join(cam).join("data.csv"))?;
    if frames.is_empty() {
        return Err(format!("{}: no images of {}", mav0.display(), cam));
    }
    let n = n.clamp(1, frames.len());
    let idx: Vec<usize> = (0..n).map(|i| ((i as f64 + 0.5) * frames.len() as f64 / n as f64) as usize).collect();
    let first = img::load_image(mav0, cam, &frames[idx[0]].1)?;
    let (w, h) = (first.w, first.h);
    // only images in which the scene has moved count (an image at rest shows the scene's edges in the same place too):
    // those that differ from the last one used by more than MIN_DIFF grey levels (mean absolute difference)
    let ims: Vec<Option<Gray>> = idx.par_iter().map(|&k| img::load_image(mav0, cam, &frames[k].1).ok().filter(|im| im.w == w && im.h == h)).collect();
    let mut used: Vec<&Gray> = Vec::new();
    for im in ims.iter().flatten() {
        let moved = match used.last() {
            None => true,
            Some(l) => {
                let (mut d, mut c) = (0u64, 0u64);
                for i in (0..w * h).step_by(7) {
                    d += (im.d[i] as i32 - l.d[i] as i32).unsigned_abs() as u64;
                    c += 1;
                }
                d as f32 / c as f32 > MIN_DIFF
            }
        };
        if moved {
            used.push(im);
        }
    }
    // sums of the images and of their gradient magnitudes
    let (sum, gsum, cnt) = used
        .par_iter()
        .fold(
            || (vec![0f32; w * h], vec![0f32; w * h], 0usize),
            |mut a, im| {
                for i in 0..w * h {
                    a.0[i] += im.d[i] as f32;
                }
                for y in 1..h - 1 {
                    for x in 1..w - 1 {
                        let i = y * w + x;
                        let dx = 0.5 * (im.d[i + 1] as f32 - im.d[i - 1] as f32);
                        let dy = 0.5 * (im.d[i + w] as f32 - im.d[i - w] as f32);
                        a.1[i] += dx.hypot(dy);
                    }
                }
                a.2 += 1;
                a
            },
        )
        .reduce(
            || (vec![0f32; w * h], vec![0f32; w * h], 0usize),
            |mut a, b| {
                for i in 0..w * h {
                    a.0[i] += b.0[i];
                    a.1[i] += b.1[i];
                }
                a.2 += b.2;
                a
            },
        );
    if cnt < 20 {
        return Err(format!("{}: only {} of {} images of {} show a scene that has moved", mav0.display(), cnt, n, cam));
    }
    Ok(finish(&sum, &gsum, cnt, w, h, radius, cam))
}

/// The mask from the sum of `cnt` images and the sum of their gradient magnitudes (255 usable, 0 vehicle), and a
/// line for the log.
fn finish(sum: &[f32], gsum: &[f32], cnt: usize, w: usize, h: usize, radius: usize, cam: &str) -> (Gray, String) {
    let inv = 1.0 / cnt as f32;
    let mut st = vec![false; w * h];
    for y in 1..h - 1 {
        for x in 1..w - 1 {
            let i = y * w + x;
            let dx = 0.5 * (sum[i + 1] - sum[i - 1]) * inv;
            let dy = 0.5 * (sum[i + w] - sum[i - w]) * inv;
            let g = dx.hypot(dy);
            st[i] = g > MIN_GRAD && g > RATIO * gsum[i] * inv;
        }
    }
    // groups of static pixels (8 neighbours); small ones are noise
    let mut seen = vec![false; w * h];
    let mut stack = Vec::new();
    let mut group = Vec::new();
    for s in 0..w * h {
        if !st[s] || seen[s] {
            continue;
        }
        group.clear();
        stack.push(s);
        seen[s] = true;
        while let Some(i) = stack.pop() {
            group.push(i);
            let (x, y) = ((i % w) as i64, (i / w) as i64);
            for (ax, ay) in [(-1, -1), (0, -1), (1, -1), (-1, 0), (1, 0), (-1, 1), (0, 1), (1, 1)] {
                let (u, v) = (x + ax, y + ay);
                if u >= 0 && v >= 0 && u < w as i64 && v < h as i64 {
                    let j = v as usize * w + u as usize;
                    if st[j] && !seen[j] {
                        seen[j] = true;
                        stack.push(j);
                    }
                }
            }
        }
        if group.len() < MIN_GROUP {
            for &i in &group {
                st[i] = false;
            }
        }
    }
    let nst = st.iter().filter(|&&b| b).count();
    // grown by the radius
    let r = radius as i64;
    let mut blocked = vec![false; w * h];
    for i in 0..w * h {
        if st[i] {
            let (x, y) = ((i % w) as i64, (i / w) as i64);
            for v in (y - r).max(0)..=(y + r).min(h as i64 - 1) {
                for u in (x - r).max(0)..=(x + r).min(w as i64 - 1) {
                    if (u - x) * (u - x) + (v - y) * (v - y) <= r * r {
                        blocked[v as usize * w + u as usize] = true;
                    }
                }
            }
        }
    }
    // usable: reached from the middle (the free pixel nearest to it)
    let mut m = Gray::new(w, h);
    let (cx, cy) = (w as i64 / 2, h as i64 / 2);
    let start = (0..w * h).filter(|&i| !blocked[i]).min_by_key(|&i| {
        let (x, y) = ((i % w) as i64 - cx, (i / w) as i64 - cy);
        x * x + y * y
    });
    if let Some(s) = start {
        stack.push(s);
        m.d[s] = 255;
        while let Some(i) = stack.pop() {
            let (x, y) = ((i % w) as i64, (i / w) as i64);
            for (ax, ay) in [(0, -1), (-1, 0), (1, 0), (0, 1)] {
                let (u, v) = (x + ax, y + ay);
                if u >= 0 && v >= 0 && u < w as i64 && v < h as i64 {
                    let j = v as usize * w + u as usize;
                    if !blocked[j] && m.d[j] == 0 {
                        m.d[j] = 255;
                        stack.push(j);
                    }
                }
            }
        }
    }
    let share = m.d.iter().filter(|&&v| v == 0).count() as f64 / (w * h) as f64;
    let mut line = format!("{}: {} images with motion, {} static edge pixels, grown by {} px: {:.1} % of the image is the vehicle", cam, cnt, nst, radius, 100.0 * share);
    if share > MAX_SHARE {
        m.d.iter_mut().for_each(|v| *v = 255);
        line.push_str(&format!(" (more than {:.0} %: refused, everything stays usable)", 100.0 * MAX_SHARE));
    }
    (m, line)
}

/// has the scene moved between two images (mean absolute difference above `MIN_DIFF` grey levels, every 7th pixel)
fn moved(a: &Gray, b: &Gray) -> bool {
    let (mut d, mut c) = (0u64, 0u64);
    for i in (0..a.d.len().min(b.d.len())).step_by(7) {
        d += (a.d[i] as i32 - b.d[i] as i32).unsigned_abs() as u64;
        c += 1;
    }
    d as f32 / c.max(1) as f32 > MIN_DIFF
}

/// The mask as it is known while a recording runs: the sums of `make`, kept image by image.
pub struct Acc {
    w: usize,
    h: usize,
    sum: Vec<f32>,
    gsum: Vec<f32>,
    cnt: usize,
    last: Option<Gray>,
}

impl Acc {
    pub fn new(w: usize, h: usize) -> Acc {
        Acc { w, h, sum: vec![0.0; w * h], gsum: vec![0.0; w * h], cnt: 0, last: None }
    }

    /// images used so far
    pub fn count(&self) -> usize {
        self.cnt
    }

    /// One more image (raw, not equalized). It is used when the scene has moved since the last one used; true then.
    pub fn add(&mut self, im: &Gray) -> bool {
        let (w, h) = (self.w, self.h);
        if im.w != w || im.h != h || self.last.as_ref().map_or(false, |l| !moved(im, l)) {
            return false;
        }
        for i in 0..w * h {
            self.sum[i] += im.d[i] as f32;
        }
        for y in 1..h - 1 {
            for x in 1..w - 1 {
                let i = y * w + x;
                let dx = 0.5 * (im.d[i + 1] as f32 - im.d[i - 1] as f32);
                let dy = 0.5 * (im.d[i + w] as f32 - im.d[i - w] as f32);
                self.gsum[i] += dx.hypot(dy);
            }
        }
        self.cnt += 1;
        self.last = Some(im.clone());
        true
    }

    /// the mask from the images used so far, and a line for the log
    pub fn mask(&self, radius: usize, cam: &str) -> (Gray, String) {
        finish(&self.sum, &self.gsum, self.cnt.max(1), self.w, self.h, radius, cam)
    }
}

/// images used before the first mask of `make_live`, and the growth of that number from one mask to the next
const LIVE_FIRST: usize = 30;
const LIVE_GROWTH: f64 = 1.5;

/// `srif-track mask --live`: the masks of camera `cam` as they are known while the recording runs. The images are
/// taken in time order, every `every`-th one; when the number of images used (those in which the scene has moved)
/// reaches 30, 45, 68, ... the mask of the images so far is made, and written when it differs from the one before:
/// `<list stem>_<nnn>.png` beside the list `out`, whose lines are "<time of the last image used, s> <file>". A mask
/// is valid from its time on; before the first line there is none. `until` (s after the first image): only the
/// images up to then. Returns lines for the log.
pub fn make_live(mav0: &Path, cam: &str, every: usize, radius: usize, until: f64, out: &Path) -> Result<String, String> {
    let frames = util::read_cam_csv(&mav0.join(cam).join("data.csv"))?;
    let first = frames.first().ok_or_else(|| format!("{}: no images of {}", mav0.display(), cam))?;
    let t_end = first.0 + until;
    let im0 = img::load_image(mav0, cam, &first.1)?;
    let mut acc = Acc::new(im0.w, im0.h);
    let stem = out.file_stem().and_then(|s| s.to_str()).ok_or("mask --live: the list needs a file name")?.to_string();
    let dir = out.parent().unwrap_or(Path::new("."));
    let mut list = String::from("# srif-track mask --live: time [s] of the last image used, mask file (beside this list; 0 = the vehicle)\n");
    let mut log = String::new();
    let mut next = LIVE_FIRST;
    let mut last: Option<Gray> = None;
    let mut nver = 0;
    let every = every.max(1);
    // (decoded in parallel a chunk at a time, used in time order)
    let idx: Vec<usize> = (0..frames.len()).step_by(every).filter(|&k| frames[k].0 <= t_end).collect();
    for chunk in idx.chunks(64) {
        let ims: Vec<Option<Gray>> = chunk.par_iter().map(|&k| img::load_image(mav0, cam, &frames[k].1).ok()).collect();
        for (&k, im) in chunk.iter().zip(&ims) {
            let Some(im) = im else { continue };
            if !acc.add(im) || acc.count() < next {
                continue;
            }
            next = ((next as f64 * LIVE_GROWTH).ceil() as usize).max(next + 1);
            let (m, line) = acc.mask(radius, cam);
            let same = match &last {
                Some(l) => l.d == m.d,
                None => m.d.iter().all(|&v| v == 255),
            };
            if !same {
                let name = format!("{}_{:03}.png", stem, nver);
                save(&m, &dir.join(&name))?;
                list.push_str(&format!("{:.9} {}\n", frames[k].0, name));
                log.push_str(&format!("{:.2} s: {}\n", frames[k].0 - first.0, line));
                nver += 1;
                last = Some(m);
            }
        }
    }
    std::fs::write(out, list).map_err(|e| format!("{}: {}", out.display(), e))?;
    log.push_str(&format!("{}: {} masks while the recording runs, from {} images with motion (every {}th image)", cam, nver, acc.count(), every));
    Ok(log)
}

/// The list of `make_live`: (time, file) in time order; lines "<time> <file>", a file without a folder of its own
/// being next to the list ('#' lines and empty ones skipped).
pub fn load_list(path: &Path) -> Result<Vec<(f64, std::path::PathBuf)>, String> {
    let txt = std::fs::read_to_string(path).map_err(|e| format!("{}: {}", path.display(), e))?;
    let dir = path.parent().unwrap_or(Path::new("."));
    let mut v = Vec::new();
    for l in txt.lines().map(|l| l.trim()).filter(|l| !l.starts_with('#') && !l.is_empty()) {
        match l.split_once(char::is_whitespace).and_then(|(t, f)| Some((t.parse::<f64>().ok()?, f.trim()))) {
            Some((t, f)) if t.is_finite() && !f.is_empty() => v.push((t, dir.join(f))),
            _ => return Err(format!("{}: not a line \"time file\": {}", path.display(), l)),
        }
    }
    if v.windows(2).any(|a| a[1].0 < a[0].0) {
        return Err(format!("{}: the times are not in order", path.display()));
    }
    Ok(v)
}

/// is the path a list of `make_live` (a .txt file) and not a mask
pub fn is_list(path: &Path) -> bool {
    path.extension().map_or(false, |e| e == "txt")
}

pub fn save(m: &Gray, path: &Path) -> Result<(), String> {
    let f = std::fs::File::create(path).map_err(|e| format!("{}: {}", path.display(), e))?;
    let mut e = png::Encoder::new(std::io::BufWriter::new(f), m.w as u32, m.h as u32);
    e.set_color(png::ColorType::Grayscale);
    e.set_depth(png::BitDepth::Eight);
    let mut wr = e.write_header().map_err(|e| format!("{}: {}", path.display(), e))?;
    wr.write_image_data(&m.d).map_err(|e| format!("{}: {}", path.display(), e))
}

/// A mask file for images of w x h pixels.
pub fn load(path: &Path, w: usize, h: usize) -> Result<Vec<u8>, String> {
    let m = img::load_png(path)?;
    if m.w != w || m.h != h {
        return Err(format!("{}: the mask is {} x {}, the images are {} x {}", path.display(), m.w, m.h, w, h));
    }
    Ok(m.d)
}

#[cfg(test)]
mod tests {
    use super::*;

    /// a scene that moves behind a bar that does not: the bar and what it cuts off from the middle are masked,
    /// the middle stays usable; an image at rest is not used
    #[test]
    fn acc_masks_what_stays_in_place() {
        let (w, h) = (160usize, 120usize);
        let image = |shift: usize| -> Gray {
            let mut g = Gray::new(w, h);
            for y in 0..h {
                for x in 0..w {
                    // the scene: blobs of 8 px that move sideways and down
                    let (u, v) = ((x + 7 * shift) / 8, (y + 3 * shift) / 8);
                    let r = (u.wrapping_mul(2654435761) ^ v.wrapping_mul(40503)) % 97;
                    g.d[y * w + x] = 60 + r as u8;
                    // the vehicle: a bright bar across the top, 20 px below the border
                    if (20..26).contains(&y) {
                        g.d[y * w + x] = 250;
                    }
                }
            }
            g
        };
        let mut acc = Acc::new(w, h);
        assert!(acc.add(&image(0)));
        assert!(!acc.add(&image(0)), "an image of the scene at rest is not used");
        for k in 1..60 {
            acc.add(&image(k));
        }
        assert!(acc.count() >= 40, "{} images used", acc.count());
        let (m, line) = acc.mask(4, "test");
        assert_eq!(m.d[23 * w + 80], 0, "the bar is masked ({line})");
        assert_eq!(m.d[5 * w + 80], 0, "what the bar cuts off from the middle is masked ({line})");
        assert_eq!(m.d[70 * w + 80], 255, "the middle is usable ({line})");
        let share = m.d.iter().filter(|&&v| v == 0).count() as f64 / (w * h) as f64;
        assert!(share > 0.15 && share < 0.35, "{line}");
    }

    #[test]
    fn list_of_masks() {
        let dir = std::env::temp_dir().join(format!("srif_mask_list_{}", std::process::id()));
        std::fs::create_dir_all(&dir).unwrap();
        let p = dir.join("m.txt");
        std::fs::write(&p, "# comment\n10.5 m_000.png\n12.25 m_001.png\n").unwrap();
        let l = load_list(&p).unwrap();
        assert_eq!(l.len(), 2);
        assert_eq!(l[1].0, 12.25);
        assert_eq!(l[1].1, dir.join("m_001.png"));
        assert!(is_list(&p) && !is_list(&dir.join("m_000.png")));
        std::fs::write(&p, "12.25 a.png\n10.5 b.png\n").unwrap();
        assert!(load_list(&p).is_err(), "times out of order");
        std::fs::write(&p, "10.5\n").unwrap();
        assert!(load_list(&p).is_err(), "a time without a file");
        std::fs::write(&p, "  10.5   a mask.png  \n").unwrap();
        assert_eq!(load_list(&p).unwrap()[0].1, dir.join("a mask.png"));
        std::fs::remove_dir_all(&dir).unwrap();
    }
}
