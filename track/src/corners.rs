//! Shi-Tomasi corners as cv::goodFeaturesToTrack finds them (minimum-eigenvalue response over a block, local
//! maxima above quality x best, strongest first with a minimum distance), cv::cornerSubPix, and the mask the Python
//! tracker draws (cv::rectangle of thickness 20 on the image border, filled cv::circle).
use crate::img::Gray;

#[inline]
fn refl101(i: isize, n: usize) -> usize {
    let n = n as isize;
    let mut i = i;
    loop {
        if i < 0 {
            i = -i;
        } else if i >= n {
            i = 2 * n - 2 - i;
        } else {
            return i as usize;
        }
    }
}

/// Work arrays of the corner response, kept per thread (a fresh megabyte array per image costs more in page faults
/// than the arithmetic).
#[derive(Default)]
struct Scratch {
    hd: Vec<f32>,
    hs: Vec<f32>,
    ring: Vec<f64>,
    pad: Vec<f32>,
}

thread_local! {
    static SCRATCH: std::cell::RefCell<Scratch> = std::cell::RefCell::new(Scratch::default());
}

/// cv::cornerMinEigenVal(img, blockSize, ksize = 3): Sobel derivatives scaled by 1 / (4 * block * 255), their
/// products summed over the block (not normalized), smaller eigenvalue. Reflected borders.
pub fn min_eigen_val(img: &Gray, block: usize) -> Vec<f32> {
    let mut out = vec![0f32; img.w * img.h];
    min_eigen_val_into(img, block, &mut out);
    out
}

pub fn min_eigen_val_into(img: &Gray, block: usize, out: &mut [f32]) {
    SCRATCH.with(|s| {
        let s = &mut *s.borrow_mut();
        #[cfg(target_arch = "x86_64")]
        {
            if is_x86_feature_detected!("avx2") {
                return unsafe { min_eigen_val_avx2(img, block, out, s) };
            }
        }
        min_eigen_val_impl(img, block, out, s)
    })
}

/// (no fused multiply-add is enabled: the same floats as the plain build)
#[cfg(target_arch = "x86_64")]
#[target_feature(enable = "avx2")]
unsafe fn min_eigen_val_avx2(img: &Gray, block: usize, out: &mut [f32], s: &mut Scratch) {
    min_eigen_val_impl(img, block, out, s)
}

#[inline(always)]
fn min_eigen_val_impl(img: &Gray, block: usize, out: &mut [f32], sc: &mut Scratch) {
    let (w, h) = (img.w, img.h);
    assert!(w >= 2 && h >= 2 && block % 2 == 1 && block / 2 < w && block / 2 < h && out.len() == w * h);
    let scale = 1.0f64 / (4.0 * block as f64 * 255.0);
    let k1 = scale as f32;
    let k0 = (2.0 * scale) as f32;
    let n = w * h;
    let r = block / 2;
    let wp = w + 2 * r;
    sc.hd.resize(n, 0.0);
    sc.hs.resize(n, 0.0);
    sc.ring.resize(3 * block * w, 0.0);
    sc.pad.resize(3 * wp, 0.0);
    let (hd, hs, ring, pad) = (&mut sc.hd[..n], &mut sc.hs[..n], &mut sc.ring[..3 * block * w], &mut sc.pad[..3 * wp]);
    // per row: horizontal difference and horizontal smoothing (the separable Sobel, rows first as OpenCV)
    for y in 0..h {
        let s = &img.d[y * w..(y + 1) * w];
        let d = &mut hd[y * w..(y + 1) * w];
        let m = &mut hs[y * w..(y + 1) * w];
        for ((dv, mv), t) in d[1..w - 1].iter_mut().zip(m[1..w - 1].iter_mut()).zip(s.windows(3)) {
            let (a, b) = (t[0] as f32, t[2] as f32);
            *dv = b - a;
            *mv = t[1] as f32 * k0 + (a + b) * k1;
        }
        d[0] = 0.0;
        m[0] = s[0] as f32 * k0 + (s[1] as f32 + s[1] as f32) * k1;
        d[w - 1] = 0.0;
        m[w - 1] = s[w - 1] as f32 * k0 + (s[w - 2] as f32 + s[w - 2] as f32) * k1;
    }
    // block sums: the rows y - r .. y + r of the horizontal sums are kept in a ring (double precision, as OpenCV
    // accumulates them; every sum adds its terms in order, left to right and top to bottom)
    for v in 0..h + 2 * r {
        // virtual row v - r, reflected into the image
        let yy = refl101(v as isize - r as isize, h);
        let d0 = &hd[refl101(yy as isize - 1, h) * w..][..w];
        let d1 = &hd[yy * w..][..w];
        let d2 = &hd[refl101(yy as isize + 1, h) * w..][..w];
        let s0 = &hs[refl101(yy as isize - 1, h) * w..][..w];
        let s2 = &hs[refl101(yy as isize + 1, h) * w..][..w];
        {
            let (pxx, rest) = pad.split_at_mut(wp);
            let (pxy, pyy) = rest.split_at_mut(wp);
            {
                let (oxx, oxy, oyy) = (&mut pxx[r..r + w], &mut pxy[r..r + w], &mut pyy[r..r + w]);
                for x in 0..w {
                    let dx = (d0[x] + d2[x]) * k1 + d1[x] * k0;
                    let dy = s2[x] - s0[x];
                    oxx[x] = dx * dx;
                    oxy[x] = dx * dy;
                    oyy[x] = dy * dy;
                }
            }
            for p in [pxx, pxy, pyy] {
                for k in 0..r {
                    p[k] = p[r + refl101(k as isize - r as isize, w)];
                    p[r + w + k] = p[r + refl101((w + k) as isize, w)];
                }
            }
        }
        let slot = &mut ring[(v % block) * 3 * w..][..3 * w];
        for c in 0..3 {
            let p = &pad[c * wp..(c + 1) * wp];
            let o = &mut slot[c * w..(c + 1) * w];
            if block == 5 {
                let (p0, p1, p2, p3, p4) = (&p[..w], &p[1..w + 1], &p[2..w + 2], &p[3..w + 3], &p[4..w + 4]);
                for x in 0..w {
                    o[x] = p0[x] as f64 + p1[x] as f64 + p2[x] as f64 + p3[x] as f64 + p4[x] as f64;
                }
            } else {
                o.iter_mut().for_each(|v| *v = 0.0);
                for k in 0..block {
                    for (a, b) in o.iter_mut().zip(&p[k..k + w]) {
                        *a += *b as f64;
                    }
                }
            }
        }
        if v + 1 >= block {
            let y = v + 1 - block;
            let o = &mut out[y * w..(y + 1) * w];
            if block == 5 {
                // the rows in the order y - r .. y + r
                let ch = |k: usize, c: usize| &ring[((y + k) % block) * 3 * w + c * w..][..w];
                let (a0, a1, a2, a3, a4) = (ch(0, 0), ch(1, 0), ch(2, 0), ch(3, 0), ch(4, 0));
                let (b0, b1, b2, b3, b4) = (ch(0, 1), ch(1, 1), ch(2, 1), ch(3, 1), ch(4, 1));
                let (c0, c1, c2, c3, c4) = (ch(0, 2), ch(1, 2), ch(2, 2), ch(3, 2), ch(4, 2));
                for x in 0..w {
                    let a = (a0[x] + a1[x] + a2[x] + a3[x] + a4[x]) as f32 * 0.5;
                    let b = (b0[x] + b1[x] + b2[x] + b3[x] + b4[x]) as f32;
                    let c = (c0[x] + c1[x] + c2[x] + c3[x] + c4[x]) as f32 * 0.5;
                    o[x] = (a + c) - ((a - c) * (a - c) + b * b).sqrt();
                }
            } else {
                let mut acc = vec![0f64; 3 * w];
                for k in 0..block {
                    let rr = &ring[((y + k) % block) * 3 * w..][..3 * w];
                    for (a, b) in acc.iter_mut().zip(rr) {
                        *a += *b;
                    }
                }
                for x in 0..w {
                    let a = acc[x] as f32 * 0.5;
                    let b = acc[w + x] as f32;
                    let c = acc[2 * w + x] as f32 * 0.5;
                    o[x] = (a + c) - ((a - c) * (a - c) + b * b).sqrt();
                }
            }
        }
    }
}

/// cv::goodFeaturesToTrack(img, max_corners, quality, min_dist, mask, blockSize = block), Shi-Tomasi measure.
/// `mask`: nonzero = allowed.
pub fn good_features(img: &Gray, max_corners: usize, quality: f64, min_dist: f64, mask: &[u8], block: usize) -> Vec<[f32; 2]> {
    thread_local! {
        static EIG: std::cell::RefCell<Vec<f32>> = std::cell::RefCell::new(Vec::new());
    }
    let (w, h) = (img.w, img.h);
    EIG.with(|e| {
        let e = &mut *e.borrow_mut();
        e.resize(w * h, 0.0);
        min_eigen_val_into(img, block, &mut e[..w * h]);
        good_features_eig(&e[..w * h], w, h, max_corners, quality, min_dist, mask)
    })
}

pub fn good_features_eig(eig: &[f32], w: usize, h: usize, max_corners: usize, quality: f64, min_dist: f64, mask: &[u8]) -> Vec<[f32; 2]> {
    let mut maxv = f32::NEG_INFINITY;
    for i in 0..w * h {
        if mask[i] != 0 && eig[i] > maxv {
            maxv = eig[i];
        }
    }
    if !(maxv > f32::NEG_INFINITY) {
        return vec![];
    }
    let thr = (maxv as f64 * quality) as f32;
    // threshold to zero, then local maxima of the 3x3 neighbourhood (of the thresholded map, as cv::dilate sees it)
    let tz = |v: f32| if v > thr { v } else { 0.0 };
    let mut cand: Vec<(f32, u32)> = Vec::new();
    for y in 1..h.saturating_sub(1) {
        for x in 1..w - 1 {
            let i = y * w + x;
            let v = tz(eig[i]);
            if v == 0.0 || mask[i] == 0 {
                continue;
            }
            let mut m = v;
            for dy in [-(w as isize), 0, w as isize] {
                let j = (i as isize + dy) as usize;
                m = m.max(eig[j - 1]).max(eig[j]).max(eig[j + 1]);
            }
            if v == m {
                cand.push((v, i as u32));
            }
        }
    }
    select_corners(cand, w, h, max_corners, min_dist)
}

/// The second half of `good_features_eig`: the candidates (response, pixel index) taken strongest first with the
/// minimum distance (in any order: the sort decides; the GPU path finds them on the device).
pub fn select_corners(mut cand: Vec<(f32, u32)>, w: usize, h: usize, max_corners: usize, min_dist: f64) -> Vec<[f32; 2]> {
    // strongest first; equal values: the later pixel first (OpenCV compares the pointers)
    cand.sort_unstable_by(|a, b| b.0.partial_cmp(&a.0).unwrap().then(b.1.cmp(&a.1)));
    let mut out: Vec<[f32; 2]> = Vec::new();
    if min_dist >= 1.0 {
        let cell = min_dist.round_ties_even() as usize;
        let gw = (w + cell - 1) / cell;
        let gh = (h + cell - 1) / cell;
        let mut grid: Vec<Vec<[f32; 2]>> = vec![Vec::new(); gw * gh];
        let md2 = (min_dist * min_dist) as f32;
        for &(_, i) in &cand {
            let (x, y) = (i as usize % w, i as usize / w);
            let (xc, yc) = (x / cell, y / cell);
            let (x1, y1) = (xc.saturating_sub(1), yc.saturating_sub(1));
            let (x2, y2) = ((xc + 1).min(gw - 1), (yc + 1).min(gh - 1));
            let mut good = true;
            'o: for yy in y1..=y2 {
                for xx in x1..=x2 {
                    for q in &grid[yy * gw + xx] {
                        let dx = x as f32 - q[0];
                        let dy = y as f32 - q[1];
                        if dx * dx + dy * dy < md2 {
                            good = false;
                            break 'o;
                        }
                    }
                }
            }
            if good {
                grid[yc * gw + xc].push([x as f32, y as f32]);
                out.push([x as f32, y as f32]);
                if max_corners > 0 && out.len() == max_corners {
                    break;
                }
            }
        }
    } else {
        for &(_, i) in &cand {
            out.push([(i as usize % w) as f32, (i as usize / w) as f32]);
            if max_corners > 0 && out.len() == max_corners {
                break;
            }
        }
    }
    out
}

/// cv::cornerSubPix(img, corners, (win, win), (-1, -1), (EPS + MAX_ITER, max_iter, eps)).
pub fn corner_subpix(img: &Gray, corners: &mut [[f32; 2]], win: usize, max_iter: usize, eps: f64) {
    let ww = 2 * win + 1;
    let sw = ww + 2;
    let eps2 = eps * eps;
    let mut mask = vec![0f32; ww * ww];
    for i in 0..ww {
        let y = (i as f32 - win as f32) / win as f32;
        let vy = (-y * y).exp();
        for j in 0..ww {
            let x = (j as f32 - win as f32) / win as f32;
            mask[i * ww + j] = vy * (-x * x).exp();
        }
    }
    let mut buf = vec![0f32; sw * sw];
    for c in corners.iter_mut() {
        let ct = *c;
        let mut ci = ct;
        let mut iter = 0;
        loop {
            rect_subpix(img, sw, ci, &mut buf);
            let (mut a, mut b, mut cc, mut bb1, mut bb2) = (0f64, 0f64, 0f64, 0f64, 0f64);
            for i in 0..ww {
                let py = i as f64 - win as f64;
                for j in 0..ww {
                    let m = mask[i * ww + j] as f64;
                    let o = (i + 1) * sw + j + 1;
                    let tgx = (buf[o + 1] - buf[o - 1]) as f64;
                    let tgy = (buf[o + sw] - buf[o - sw]) as f64;
                    let gxx = tgx * tgx * m;
                    let gxy = tgx * tgy * m;
                    let gyy = tgy * tgy * m;
                    let px = j as f64 - win as f64;
                    a += gxx;
                    b += gxy;
                    cc += gyy;
                    bb1 += gxx * px + gxy * py;
                    bb2 += gxy * px + gyy * py;
                }
            }
            let det = a * cc - b * b;
            if det.abs() <= f64::EPSILON * f64::EPSILON {
                break;
            }
            let scale = 1.0 / det;
            let c2 = [(ci[0] as f64 + cc * scale * bb1 - b * scale * bb2) as f32, (ci[1] as f64 - b * scale * bb1 + a * scale * bb2) as f32];
            let err = ((c2[0] - ci[0]) * (c2[0] - ci[0]) + (c2[1] - ci[1]) * (c2[1] - ci[1])) as f64;
            ci = c2;
            if ci[0] < 0.0 || ci[0] >= img.w as f32 || ci[1] < 0.0 || ci[1] >= img.h as f32 {
                break;
            }
            iter += 1;
            if !(iter < max_iter && err > eps2) {
                break;
            }
        }
        if (ci[0] - ct[0]).abs() > win as f32 || (ci[1] - ct[1]).abs() > win as f32 {
            ci = ct;
        }
        *c = ci;
    }
}

/// cv::getRectSubPix (8 bit -> float): the n x n patch centred on `c`, bilinear, border replicated.
fn rect_subpix(img: &Gray, n: usize, c: [f32; 2], out: &mut [f32]) {
    let cx = c[0] - (n as f32 - 1.0) * 0.5;
    let cy = c[1] - (n as f32 - 1.0) * 0.5;
    let ix = cx.floor() as isize;
    let iy = cy.floor() as isize;
    let a = cx - ix as f32;
    let b = cy - iy as f32;
    let (a11, a12, a21, a22) = ((1.0 - a) * (1.0 - b), a * (1.0 - b), (1.0 - a) * b, a * b);
    let (w, h) = (img.w as isize, img.h as isize);
    let px = |x: isize, y: isize| img.d[(y.clamp(0, h - 1) * w + x.clamp(0, w - 1)) as usize] as f32;
    for i in 0..n as isize {
        for j in 0..n as isize {
            let (x, y) = (ix + j, iy + i);
            out[(i as usize) * n + j as usize] = a11 * px(x, y) + a12 * px(x + 1, y) + a21 * px(x, y + 1) + a22 * px(x + 1, y + 1);
        }
    }
}

// ---- the mask of the Python tracker

/// cv::circle(mask, (cx, cy), radius, value, -1): filled circle, 8-connected outline (OpenCV's midpoint circle).
pub fn fill_circle(mask: &mut [u8], w: usize, h: usize, cx: i32, cy: i32, radius: i32, value: u8) {
    let (wi, hi) = (w as i32, h as i32);
    let mut hline = |y: i32, x0: i32, x1: i32| {
        if y < 0 || y >= hi {
            return;
        }
        let (x0, x1) = (x0.max(0), x1.min(wi - 1));
        if x0 <= x1 {
            mask[(y * wi + x0) as usize..=(y * wi + x1) as usize].iter_mut().for_each(|v| *v = value);
        }
    };
    let (mut err, mut dx, mut dy, mut plus, mut minus) = (0i32, radius, 0i32, 1i32, (radius << 1) - 1);
    while dx >= dy {
        hline(cy - dy, cx - dx, cx + dx);
        hline(cy + dy, cx - dx, cx + dx);
        hline(cy - dx, cx - dy, cx + dy);
        hline(cy + dx, cx - dy, cx + dy);
        dy += 1;
        err += plus;
        plus += 2;
        let m = if err <= 0 { 0 } else { -1i32 };
        err -= minus & m;
        dx += m;
        minus -= m & 2;
    }
}

/// The detection mask: 255 inside, 0 on a band of `band` + 1 pixels along the image border (what
/// cv::rectangle(mask, (0, 0), (w - 1, h - 1), 0, 2 * band) leaves), 0 outside the circle of radius `maxr` around
/// (int(cu), int(cv)) if maxr < 1e8, 0 within `mindist` of every point (int() of its coordinates).
pub fn detect_mask(w: usize, h: usize, band: usize, cu: f64, cv: f64, maxr: f64, pts: &[[f32; 2]], mindist: i32) -> Vec<u8> {
    let mut mask = vec![255u8; w * h];
    for y in 0..h {
        for x in 0..w {
            if x <= band || y <= band || x + band >= w - 1 || y + band >= h - 1 {
                mask[y * w + x] = 0;
            }
        }
    }
    if maxr < 1e8 {
        let mut m2 = vec![0u8; w * h];
        fill_circle(&mut m2, w, h, cu as i32, cv as i32, maxr as i32, 255);
        for i in 0..w * h {
            mask[i] &= m2[i];
        }
    }
    for p in pts {
        fill_circle(&mut mask, w, h, p[0] as i32, p[1] as i32, mindist, 0);
    }
    mask
}
