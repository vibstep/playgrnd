//! Candidate pixels for new points (photo.hpp: `Cand`, `cellBest`, `candidates`): the strongest gradient of each
//! cell, above (median gradient + add), inside the image circle, not saturated.
use crate::Real;
use super::img::Img;

#[derive(Clone, Copy, Debug, Default)]
pub struct Cand {
    pub x: i32,
    pub y: i32,
    pub g2: f32,
}

/// the element that `std::nth_element(v, v + n/2)` leaves at n/2
fn median(v: &mut [f32]) -> f32 {
    let m = v.len() / 2;
    *v.select_nth_unstable_by(m, |a, b| a.partial_cmp(b).unwrap_or(std::cmp::Ordering::Equal)).1
}

/// `cellBest`: the strongest pixel of every cell (g2 = 0: none). It depends on the image only, so it can be prepared
/// ahead. `block_thr` > 0: threshold per block of that size (median gradient of the block + add), so that dark
/// regions get points too.
#[allow(clippy::too_many_arguments)]
pub fn cell_best(im: &Img, cell: i32, add: Real, cx: Real, cy: Real, max_r: Real, border: i32, block_thr: i32) -> Vec<Cand> {
    let (w, h) = (im.w as i32, im.h as i32);
    let (cw, ch) = ((w + cell - 1) / cell, (h + cell - 1) / cell);
    let wu = im.w;
    let mut g2 = vec![0f32; (w * h) as usize];
    let mut all: Vec<f32> = Vec::new();
    for y in border..h - border {
        let r = y as usize * wu;
        for x in border..w - border {
            let i = r + x as usize;
            let gx = 0.5f32 * (im.d[i + 1] - im.d[i - 1]);
            let gy = 0.5f32 * (im.d[i + wu] - im.d[i - wu]);
            let g = gx * gx + gy * gy;
            g2[i] = g;
            if (x & 3) == 0 && (y & 3) == 0 && (x as Real - cx).hypot(y as Real - cy) < max_r {
                all.push(g);
            }
        }
    }
    let ncell = (cw * ch).max(0) as usize;
    if all.is_empty() {
        return vec![Cand::default(); ncell];
    }
    let mut thr = (median(&mut all).sqrt() as Real + add) as f32;
    thr *= thr;
    let (mut bw, mut _bh) = (1i32, 1i32);
    let mut bthr: Vec<f32> = Vec::new();
    if block_thr > 0 {
        bw = (w + block_thr - 1) / block_thr;
        _bh = (h + block_thr - 1) / block_thr;
        let nb = (bw * _bh) as usize;
        let mut bv: Vec<Vec<f32>> = vec![Vec::new(); nb];
        let mut y = border;
        while y < h - border {
            let mut x = border;
            while x < w - border {
                bv[((y / block_thr) * bw + x / block_thr) as usize].push(g2[y as usize * wu + x as usize]);
                x += 2;
            }
            y += 2;
        }
        bthr = vec![thr; nb];
        for i in 0..nb {
            if bv[i].len() > 8 {
                let t = (median(&mut bv[i]).sqrt() as Real + add) as f32;
                bthr[i] = t * t;
            }
        }
    }
    let mut best = vec![Cand::default(); ncell];
    for y in border..h - border {
        let r = y as usize * wu;
        for x in border..w - border {
            let i = r + x as usize;
            let g = g2[i];
            if im.d[i] > 250.0 {
                continue; // saturated
            }
            let t = if block_thr > 0 { bthr[((y / block_thr) * bw + x / block_thr) as usize] } else { thr };
            if g < t || (x as Real - cx).hypot(y as Real - cy) >= max_r {
                continue;
            }
            let c = &mut best[((y / cell) * cw + x / cell) as usize];
            if g > c.g2 {
                *c = Cand { x, y, g2: g };
            }
        }
    }
    best
}

/// `candidates`: the cell maxima of the cells that hold no tracked point
pub fn candidates(best: &[Cand], occ: &[u8]) -> Vec<Cand> {
    let mut out = Vec::new();
    for i in 0..best.len() {
        if best[i].g2 > 0.0 && occ[i] == 0 {
            out.push(best[i]);
        }
    }
    out
}
