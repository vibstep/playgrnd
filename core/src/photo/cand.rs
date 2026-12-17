//! Candidate pixels for new points (photo.hpp: `Cand`, `cellBest`, `candidates`): the strongest gradient of each
//! cell, above (median gradient + add), inside the image circle, not saturated.
use crate::Real;
use super::img::Img;
use std::sync::atomic::{AtomicI32, Ordering};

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

/// (PHCANDCORN=1) radius of the window of the structure tensor (the template's, PHR); 0: off. Set once by
/// `photo_setup`, read by `cell_best` (also in the background thread that prepares the next frame).
static CORN_R: AtomicI32 = AtomicI32::new(0);
pub fn set_cand_corn(r: i32) {
    CORN_R.store(r, Ordering::Relaxed);
}

/// `cellBest`: the strongest pixel of every cell (g2 = 0: none). It depends on the image only, so it can be prepared
/// ahead. `block_thr` > 0: threshold per block of that size (median gradient of the block + add), so that dark
/// regions get points too. (PHCANDCORN=1: among the same pixels, the largest corner response: `cell_best_r`.)
#[allow(clippy::too_many_arguments)]
pub fn cell_best(im: &Img, cell: i32, add: Real, cx: Real, cy: Real, max_r: Real, border: i32, block_thr: i32) -> Vec<Cand> {
    cell_best_r(im, cell, add, cx, cy, max_r, border, block_thr, CORN_R.load(Ordering::Relaxed))
}

/// The smaller eigenvalue of the structure tensor of every pixel (row-major, w x h), the tensor of the central
/// differences of `cell_best` summed over the (2r + 1) x (2r + 1) window around the pixel (separable box sums); 0
/// where the window or a difference would leave the image.
pub fn min_eig_map(im: &Img, r: i32) -> Vec<f32> {
    let (w, h) = (im.w, im.h);
    let r = r.max(0) as usize;
    let mut out = vec![0f32; w * h];
    if w < 2 * r + 3 || h < 2 * r + 3 {
        return out;
    }
    // products of the differences (zero on the outermost rows and columns)
    let mut p = vec![[0f32; 3]; w * h];
    for y in 1..h - 1 {
        for x in 1..w - 1 {
            let i = y * w + x;
            let gx = 0.5f32 * (im.d[i + 1] - im.d[i - 1]);
            let gy = 0.5f32 * (im.d[i + w] - im.d[i - w]);
            p[i] = [gx * gx, gx * gy, gy * gy];
        }
    }
    // horizontal sums, then vertical sums (each over 2r + 1 values, in a fixed order)
    let mut hs = vec![[0f32; 3]; w * h];
    for y in 1..h - 1 {
        for x in 1 + r..w - 1 - r {
            let mut s = [0f32; 3];
            for k in x - r..=x + r {
                let q = &p[y * w + k];
                s[0] += q[0];
                s[1] += q[1];
                s[2] += q[2];
            }
            hs[y * w + x] = s;
        }
    }
    for y in 1 + r..h - 1 - r {
        for x in 1 + r..w - 1 - r {
            let mut s = [0f32; 3];
            for k in y - r..=y + r {
                let q = &hs[k * w + x];
                s[0] += q[0];
                s[1] += q[1];
                s[2] += q[2];
            }
            let (a, b, c) = (s[0], s[1], s[2]);
            let m = 0.5f32 * (a + c);
            let d = 0.5f32 * (a - c);
            out[y * w + x] = m - (d * d + b * b).sqrt();
        }
    }
    out
}

/// `cell_best` with the rule given: `corn_r` 0 the strongest squared gradient of the cell; `corn_r` > 0 (PHCANDCORN),
/// among the same pixels (above the threshold, inside the circle, not saturated), the one with the largest smaller
/// eigenvalue of the structure tensor over the (2 corn_r + 1)^2 window (`min_eig_map`)
#[allow(clippy::too_many_arguments)]
pub fn cell_best_r(im: &Img, cell: i32, add: Real, cx: Real, cy: Real, max_r: Real, border: i32, block_thr: i32, corn_r: i32) -> Vec<Cand> {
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
    if corn_r > 0 {
        // (PHCANDCORN) the same population as below (g > 0 as there: a cell's maximum starts at 0); the largest corner
        // response wins, the first in the scan on a tie. (PHCANDCORN, open) the candidate keeps the squared gradient of
        // its pixel in `g2`, so the order in which the front end tries the candidates of a block (strongest gradient
        // first) is today's rule
        let lam = min_eig_map(im, corn_r);
        let mut score = vec![f32::NEG_INFINITY; ncell];
        for y in border..h - border {
            let r = y as usize * wu;
            for x in border..w - border {
                let i = r + x as usize;
                let g = g2[i];
                if im.d[i] > 250.0 {
                    continue; // saturated
                }
                let t = if block_thr > 0 { bthr[((y / block_thr) * bw + x / block_thr) as usize] } else { thr };
                if g < t || !(g > 0.0) || (x as Real - cx).hypot(y as Real - cy) >= max_r {
                    continue;
                }
                let k = ((y / cell) * cw + x / cell) as usize;
                if lam[i] > score[k] {
                    score[k] = lam[i];
                    best[k] = Cand { x, y, g2: g };
                }
            }
        }
        return best;
    }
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

#[cfg(test)]
mod tests {
    use super::*;

    /// (PHCANDCORN) a cell that holds a straight strong edge and a weaker corner: the strongest gradient is on the
    /// edge, the largest corner response at the corner
    #[test]
    fn corner_response_picks_the_corner() {
        let (w, h) = (60usize, 60usize);
        let mut d = vec![100f32; w * h];
        for y in 0..h {
            for x in 0..w {
                // the edge: a step of 80 between columns 21 and 22 (straight, through the whole image)
                let mut v = if x >= 22 { 180.0 } else { 100.0 };
                // the corner: a step of 40 into the quadrant x >= 27, y >= 26 (its tip at (26.5, 25.5))
                if x >= 27 && y >= 26 {
                    v += 40.0;
                }
                d[y * w + x] = v;
            }
        }
        let im = Img { w, h, d };
        let (cell, border) = (10, 14);
        // the cell [20, 30) x [20, 30)
        let k = 2 * ((w as i32 + cell - 1) / cell) as usize + 2;
        let old = cell_best_r(&im, cell, 1.0, 30.0, 30.0, 1000.0, border, 0, 0);
        let new = cell_best_r(&im, cell, 1.0, 30.0, 30.0, 1000.0, border, 0, 2);
        let (o, n) = (old[k], new[k]);
        assert!(o.g2 > 0.0 && n.g2 > 0.0);
        assert!(o.x == 21 || o.x == 22, "old rule: {:?}", o);
        assert!((n.x as f32 - 26.5).abs() <= 1.5 && (n.y as f32 - 25.5).abs() <= 1.5, "new rule: {:?}", n);
        assert!(n.g2 < o.g2, "the corner is the weaker gradient: {:?} {:?}", n, o);
        // the same cells hold a candidate under both rules
        assert!(old.iter().zip(new.iter()).all(|(a, b)| (a.g2 > 0.0) == (b.g2 > 0.0)));
        // the corner response: zero along the straight edge away from the corner, positive at the corner
        let lam = min_eig_map(&im, 2);
        assert!(lam[40 * w + 21].abs() < 1e-3, "{}", lam[40 * w + 21]);
        assert!(lam[n.y as usize * w + n.x as usize] > 100.0);
        // the default rule is `cell_best` with the switch off
        let def = cell_best(&im, cell, 1.0, 30.0, 30.0, 1000.0, border, 0);
        assert!(def.iter().zip(old.iter()).all(|(a, b)| a.x == b.x && a.y == b.y && a.g2 == b.g2));
    }
}
