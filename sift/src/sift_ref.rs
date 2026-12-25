//! (tests only) The extractor as it was first written, kept as the reference the faster one of sift.rs is compared
//! with bit for bit: the same arithmetic in the same order, one pixel at a time, every buffer freshly allocated.
//! Nothing here is used outside the tests.
#![allow(dead_code)]
use crate::sift::{Feats, Kp, SiftOpts, DESC};
use rayon::prelude::*;

const BORDER: usize = 5;
const ORI_BINS: usize = 36;
const D: usize = 4;
const N: usize = 8;

pub(crate) struct Img {
    pub w: usize,
    pub h: usize,
    pub d: Vec<f32>,
}
impl Img {
    #[inline(always)]
    fn at(&self, r: usize, c: usize) -> f32 {
        self.d[r * self.w + c]
    }
}

/// reflection without repeating the border sample (-1 -> 1, n -> n - 2)
#[inline]
pub(crate) fn refl(i: isize, n: usize) -> usize {
    let n = n as isize;
    if n <= 1 {
        return 0;
    }
    let mut i = i;
    while i < 0 || i >= n {
        i = if i < 0 { -i } else { 2 * (n - 1) - i };
    }
    i as usize
}

/// normalized Gaussian of standard deviation `sigma` over round(8 sigma + 1) | 1 samples
pub(crate) fn gauss_kernel(sigma: f32) -> Vec<f32> {
    let ks = ((sigma * 8.0 + 1.0).round() as usize) | 1;
    let r = (ks / 2) as i32;
    let s2 = 2.0 * f64::from(sigma) * f64::from(sigma);
    let k: Vec<f64> = (-r..=r).map(|i| (-f64::from(i * i) / s2).exp()).collect();
    let s: f64 = k.iter().sum();
    k.iter().map(|v| (v / s) as f32).collect()
}

/// separable Gaussian blur, borders reflected
pub(crate) fn blur(src: &Img, sigma: f32) -> Img {
    let k = gauss_kernel(sigma);
    let r = k.len() / 2;
    let (w, h) = (src.w, src.h);
    let mut tmp = vec![0f32; w * h];
    tmp.par_chunks_mut(w).zip(src.d.par_chunks(w)).for_each_init(
        || vec![0f32; w + 2 * r],
        |pad, (o, s)| {
            for i in 0..r {
                pad[i] = s[refl(i as isize - r as isize, w)];
                pad[r + w + i] = s[refl((w + i) as isize, w)];
            }
            pad[r..r + w].copy_from_slice(s);
            for (j, kv) in k.iter().enumerate() {
                let p = &pad[j..j + w];
                for x in 0..w {
                    o[x] += kv * p[x];
                }
            }
        },
    );
    let mut out = vec![0f32; w * h];
    out.par_chunks_mut(w).enumerate().for_each(|(y, o)| {
        for (j, kv) in k.iter().enumerate() {
            let yy = refl(y as isize + j as isize - r as isize, h);
            let s = &tmp[yy * w..(yy + 1) * w];
            for x in 0..w {
                o[x] += kv * s[x];
            }
        }
    });
    Img { w, h, d: out }
}

/// the image at twice the size, bilinear with the pixel centres kept (source coordinate (x + 0.5) / 2 - 0.5, held
/// at the borders)
pub(crate) fn upsample2(px: &[u8], w: usize, h: usize) -> Img {
    let (w2, h2) = (2 * w, 2 * h);
    let coord = |d: usize, n: usize| -> (usize, usize, f32) {
        let s = (d as f32 + 0.5) * 0.5 - 0.5;
        if s < 0.0 {
            return (0, 0, 0.0);
        }
        let i = s.floor() as usize;
        if i + 1 >= n {
            return (n - 1, n - 1, 0.0);
        }
        (i, i + 1, s - i as f32)
    };
    let cx: Vec<(usize, usize, f32)> = (0..w2).map(|x| coord(x, w)).collect();
    let mut d = vec![0f32; w2 * h2];
    d.par_chunks_mut(w2).enumerate().for_each(|(y, o)| {
        let (y0, y1, fy) = coord(y, h);
        let (r0, r1) = (&px[y0 * w..(y0 + 1) * w], &px[y1 * w..(y1 + 1) * w]);
        for x in 0..w2 {
            let (x0, x1, fx) = cx[x];
            let a = f32::from(r0[x0]) + fx * (f32::from(r0[x1]) - f32::from(r0[x0]));
            let b = f32::from(r1[x0]) + fx * (f32::from(r1[x1]) - f32::from(r1[x0]));
            o[x] = a + fy * (b - a);
        }
    });
    Img { w: w2, h: h2, d }
}

fn half(src: &Img) -> Img {
    let (w, h) = (src.w / 2, src.h / 2);
    let mut d = vec![0f32; w * h];
    for y in 0..h {
        let s = &src.d[2 * y * src.w..2 * y * src.w + src.w];
        let o = &mut d[y * w..(y + 1) * w];
        for x in 0..w {
            o[x] = s[2 * x];
        }
    }
    Img { w, h, d }
}

fn sub(a: &Img, b: &Img) -> Img {
    let d: Vec<f32> = a.d.par_iter().zip(b.d.par_iter()).map(|(x, y)| x - y).collect();
    Img { w: a.w, h: a.h, d }
}

/// angle of (x, y) in degrees, 0 .. 360 (a polynomial of the smaller ratio: within 0.03 deg)
#[inline(always)]
pub(crate) fn atan2_deg(y: f32, x: f32) -> f32 {
    const P1: f32 = 0.999_787_84 * 57.295_78;
    const P3: f32 = -0.325_808_4 * 57.295_78;
    const P5: f32 = 0.155_578_65 * 57.295_78;
    const P7: f32 = -0.044_326_555 * 57.295_78;
    let (ax, ay) = (x.abs(), y.abs());
    let mut a = if ax >= ay {
        let c = ay / (ax + 1e-30);
        let c2 = c * c;
        (((P7 * c2 + P5) * c2 + P3) * c2 + P1) * c
    } else {
        let c = ax / (ay + 1e-30);
        let c2 = c * c;
        90.0 - (((P7 * c2 + P5) * c2 + P3) * c2 + P1) * c
    };
    if x < 0.0 {
        a = 180.0 - a;
    }
    if y < 0.0 {
        a = 360.0 - a;
    }
    a
}

/// an extremum after its refinement: octave, layer and pixel it ended at, the offsets of the quadratic fit
#[derive(Clone, Copy, Debug)]
struct Ext {
    o: usize,
    layer: usize,
    r: usize,
    c: usize,
    xi: f32,
    xr: f32,
    xc: f32,
    contr: f32,
}

/// the quadratic refinement of an extremum of `dog[layer]` at (r, c); None: left the image, did not settle in 5
/// steps, low contrast or on an edge
fn adjust(dog: &[Img], o: usize, mut layer: usize, mut r: usize, mut c: usize, op: &SiftOpts, contrast: f32) -> Option<Ext> {
    let img_scale = 1.0f32 / 255.0;
    let (ds, ss, cs) = (img_scale * 0.5, img_scale, img_scale * 0.25);
    let (w, h) = (dog[0].w, dog[0].h);
    let nl = op.n_layers;
    let (mut xi, mut xr, mut xc) = (0f32, 0f32, 0f32);
    let mut settled = false;
    for _ in 0..5 {
        let (img, prev, next) = (&dog[layer], &dog[layer - 1], &dog[layer + 1]);
        let dd = [(img.at(r, c + 1) - img.at(r, c - 1)) * ds, (img.at(r + 1, c) - img.at(r - 1, c)) * ds, (next.at(r, c) - prev.at(r, c)) * ds];
        let v2 = img.at(r, c) * 2.0;
        let dxx = (img.at(r, c + 1) + img.at(r, c - 1) - v2) * ss;
        let dyy = (img.at(r + 1, c) + img.at(r - 1, c) - v2) * ss;
        let dss = (next.at(r, c) + prev.at(r, c) - v2) * ss;
        let dxy = (img.at(r + 1, c + 1) - img.at(r + 1, c - 1) - img.at(r - 1, c + 1) + img.at(r - 1, c - 1)) * cs;
        let dxs = (next.at(r, c + 1) - next.at(r, c - 1) - prev.at(r, c + 1) + prev.at(r, c - 1)) * cs;
        let dys = (next.at(r + 1, c) - next.at(r - 1, c) - prev.at(r + 1, c) + prev.at(r - 1, c)) * cs;
        let x = solve3([[dxx, dxy, dxs], [dxy, dyy, dys], [dxs, dys, dss]], dd);
        xi = -x[2];
        xr = -x[1];
        xc = -x[0];
        if xi.abs() < 0.5 && xr.abs() < 0.5 && xc.abs() < 0.5 {
            settled = true;
            break;
        }
        if !(xi.abs() < 1e6 && xr.abs() < 1e6 && xc.abs() < 1e6) {
            return None;
        }
        let (nc, nr, nly) = (c as i64 + xc.round() as i64, r as i64 + xr.round() as i64, layer as i64 + xi.round() as i64);
        if nly < 1 || nly > nl as i64 || nc < BORDER as i64 || nc >= (w - BORDER) as i64 || nr < BORDER as i64 || nr >= (h - BORDER) as i64 {
            return None;
        }
        c = nc as usize;
        r = nr as usize;
        layer = nly as usize;
    }
    if !settled {
        return None;
    }
    let (img, prev, next) = (&dog[layer], &dog[layer - 1], &dog[layer + 1]);
    let dd = [(img.at(r, c + 1) - img.at(r, c - 1)) * ds, (img.at(r + 1, c) - img.at(r - 1, c)) * ds, (next.at(r, c) - prev.at(r, c)) * ds];
    let t = dd[0] * xc + dd[1] * xr + dd[2] * xi;
    let contr = img.at(r, c) * img_scale + t * 0.5;
    if contr.abs() * (nl as f32) < contrast {
        return None;
    }
    let v2 = img.at(r, c) * 2.0;
    let dxx = (img.at(r, c + 1) + img.at(r, c - 1) - v2) * ss;
    let dyy = (img.at(r + 1, c) + img.at(r - 1, c) - v2) * ss;
    let dxy = (img.at(r + 1, c + 1) - img.at(r + 1, c - 1) - img.at(r - 1, c + 1) + img.at(r - 1, c - 1)) * cs;
    let (tr, det) = (dxx + dyy, dxx * dyy - dxy * dxy);
    if det <= 0.0 || tr * tr * op.edge >= (op.edge + 1.0) * (op.edge + 1.0) * det {
        return None;
    }
    Some(Ext { o, layer, r, c, xi, xr, xc, contr })
}

/// A x = b for a 3 x 3 matrix (Cramer, in double); zeros when singular
fn solve3(a: [[f32; 3]; 3], b: [f32; 3]) -> [f32; 3] {
    let m = |i: usize, j: usize| f64::from(a[i][j]);
    let bb = [f64::from(b[0]), f64::from(b[1]), f64::from(b[2])];
    let det = m(0, 0) * (m(1, 1) * m(2, 2) - m(1, 2) * m(2, 1)) - m(0, 1) * (m(1, 0) * m(2, 2) - m(1, 2) * m(2, 0)) + m(0, 2) * (m(1, 0) * m(2, 1) - m(1, 1) * m(2, 0));
    if !(det.abs() > 1e-300) {
        return [0.0; 3];
    }
    let col = |k: usize, i: usize, j: usize| if j == k { bb[i] } else { m(i, j) };
    let d3 = |k: usize| {
        col(k, 0, 0) * (col(k, 1, 1) * col(k, 2, 2) - col(k, 1, 2) * col(k, 2, 1)) - col(k, 0, 1) * (col(k, 1, 0) * col(k, 2, 2) - col(k, 1, 2) * col(k, 2, 0))
            + col(k, 0, 2) * (col(k, 1, 0) * col(k, 2, 1) - col(k, 1, 1) * col(k, 2, 0))
    };
    [(d3(0) / det) as f32, (d3(1) / det) as f32, (d3(2) / det) as f32]
}

/// the orientations of an extremum: the peaks of the smoothed gradient histogram around (r, c) of its Gaussian image
/// (degrees of the gradient direction with y up)
fn orientations(img: &Img, r: usize, c: usize, scl: f32) -> Vec<f32> {
    let radius = (4.5 * scl).round() as i64;
    let sigma = 1.5 * scl;
    let es = -1.0 / (2.0 * sigma * sigma);
    let n = ORI_BINS as i64;
    let mut th = [0f32; ORI_BINS];
    let (w, h) = (img.w as i64, img.h as i64);
    for i in -radius..=radius {
        let y = r as i64 + i;
        if y <= 0 || y >= h - 1 {
            continue;
        }
        for j in -radius..=radius {
            let x = c as i64 + j;
            if x <= 0 || x >= w - 1 {
                continue;
            }
            let (yu, xu) = (y as usize, x as usize);
            let dx = img.at(yu, xu + 1) - img.at(yu, xu - 1);
            let dy = img.at(yu - 1, xu) - img.at(yu + 1, xu);
            let wgt = (((i * i + j * j) as f32) * es).exp();
            let mag = (dx * dx + dy * dy).sqrt();
            let mut b = ((n as f32 / 360.0) * atan2_deg(dy, dx)).round() as i64;
            if b >= n {
                b -= n;
            }
            if b < 0 {
                b += n;
            }
            th[b as usize] += wgt * mag;
        }
    }
    let at = |i: i64| th[i.rem_euclid(n) as usize];
    let mut hist = [0f32; ORI_BINS];
    for i in 0..n {
        hist[i as usize] = (at(i - 2) + at(i + 2)) * (1.0 / 16.0) + (at(i - 1) + at(i + 1)) * (4.0 / 16.0) + at(i) * (6.0 / 16.0);
    }
    let mx = hist.iter().cloned().fold(0f32, f32::max);
    let thr = mx * 0.8;
    let mut out = Vec::new();
    for j in 0..ORI_BINS {
        let l = if j > 0 { j - 1 } else { ORI_BINS - 1 };
        let r2 = if j + 1 < ORI_BINS { j + 1 } else { 0 };
        if hist[j] > hist[l] && hist[j] > hist[r2] && hist[j] >= thr {
            let mut bin = j as f32 + 0.5 * (hist[l] - hist[r2]) / (hist[l] - 2.0 * hist[j] + hist[r2]);
            if bin < 0.0 {
                bin += n as f32;
            }
            if bin >= n as f32 {
                bin -= n as f32;
            }
            out.push((360.0 / n as f32) * bin);
        }
    }
    if out.is_empty() {
        // (a flat histogram: no gradient around the point; one feature at orientation 0)
        out.push(0.0);
    }
    out
}

/// the descriptor of a feature at the pixel `pt` of its Gaussian image, orientation `ori` (degrees), scale `scl`
/// (pixels of that image): 128 byte values as floats
fn descriptor(img: &Img, ptx: i64, pty: i64, ori: f32, scl: f32, dst: &mut [f32]) {
    let (d, n) = (D as i64, N as i64);
    let rad = ori * (std::f32::consts::PI / 180.0);
    let (mut cos_t, mut sin_t) = (rad.cos(), rad.sin());
    let bins_per_deg = n as f32 / 360.0;
    let exp_scale = -1.0 / (d as f32 * d as f32 * 0.5);
    let hist_width = 3.0 * scl;
    let diag = ((img.w * img.w + img.h * img.h) as f64).sqrt() as i64;
    let radius = ((hist_width * std::f32::consts::SQRT_2 * (d as f32 + 1.0) * 0.5).round() as i64).min(diag);
    cos_t /= hist_width;
    sin_t /= hist_width;
    let mut hist = [0f32; (D + 2) * (D + 2) * (N + 2)];
    let (rows, cols) = (img.h as i64, img.w as i64);
    let half_d = (d / 2) as f32 - 0.5;
    for i in -radius..=radius {
        let r = pty + i;
        if r <= 0 || r >= rows - 1 {
            continue;
        }
        for j in -radius..=radius {
            let c_rot = j as f32 * cos_t - i as f32 * sin_t;
            let r_rot = j as f32 * sin_t + i as f32 * cos_t;
            let mut rbin = r_rot + half_d;
            let mut cbin = c_rot + half_d;
            let c = ptx + j;
            if !(rbin > -1.0 && rbin < d as f32 && cbin > -1.0 && cbin < d as f32 && c > 0 && c < cols - 1) {
                continue;
            }
            let (ru, cu) = (r as usize, c as usize);
            let dx = img.at(ru, cu + 1) - img.at(ru, cu - 1);
            let dy = img.at(ru - 1, cu) - img.at(ru + 1, cu);
            let wgt = ((c_rot * c_rot + r_rot * r_rot) * exp_scale).exp();
            let mut obin = (atan2_deg(dy, dx) - ori) * bins_per_deg;
            let mag = (dx * dx + dy * dy).sqrt() * wgt;
            let (r0, c0, o0f) = (rbin.floor(), cbin.floor(), obin.floor());
            rbin -= r0;
            cbin -= c0;
            obin -= o0f;
            let mut o0 = o0f as i64;
            if o0 < 0 {
                o0 += n;
            }
            if o0 >= n {
                o0 -= n;
            }
            let v_r1 = mag * rbin;
            let v_r0 = mag - v_r1;
            let v_rc11 = v_r1 * cbin;
            let v_rc10 = v_r1 - v_rc11;
            let v_rc01 = v_r0 * cbin;
            let v_rc00 = v_r0 - v_rc01;
            let v111 = v_rc11 * obin;
            let v110 = v_rc11 - v111;
            let v101 = v_rc10 * obin;
            let v100 = v_rc10 - v101;
            let v011 = v_rc01 * obin;
            let v010 = v_rc01 - v011;
            let v001 = v_rc00 * obin;
            let v000 = v_rc00 - v001;
            let idx = (((r0 as i64 + 1) * (d + 2) + c0 as i64 + 1) * (n + 2) + o0) as usize;
            let (s1, s2) = ((N + 2) as usize, ((D + 2) * (N + 2)) as usize);
            hist[idx] += v000;
            hist[idx + 1] += v001;
            hist[idx + s1] += v010;
            hist[idx + s1 + 1] += v011;
            hist[idx + s2] += v100;
            hist[idx + s2 + 1] += v101;
            hist[idx + s2 + s1] += v110;
            hist[idx + s2 + s1 + 1] += v111;
        }
    }
    // the orientation bins are circular
    for i in 0..D {
        for j in 0..D {
            let idx = ((i + 1) * (D + 2) + (j + 1)) * (N + 2);
            hist[idx] += hist[idx + N];
            hist[idx + 1] += hist[idx + N + 1];
            for k in 0..N {
                dst[(i * D + j) * N + k] = hist[idx + k];
            }
        }
    }
    let mut nrm2 = 0f32;
    for v in dst.iter() {
        nrm2 += v * v;
    }
    let thr = nrm2.sqrt() * 0.2;
    nrm2 = 0.0;
    for v in dst.iter_mut() {
        *v = v.min(thr);
        nrm2 += *v * *v;
    }
    let s = 512.0 / nrm2.sqrt().max(f32::EPSILON);
    for v in dst.iter_mut() {
        *v = (*v * s).round().clamp(0.0, 255.0);
    }
}

/// root-SIFT in place: the square roots of the vector divided by its sum
pub fn root(d: &mut [f32]) {
    let s: f32 = d.iter().sum();
    let s = s.max(1e-10);
    for v in d.iter_mut() {
        *v = (*v / s).sqrt();
    }
}

/// the features of an 8-bit grey image of w x h pixels
pub fn extract(px: &[u8], w: usize, h: usize, op: &SiftOpts) -> Feats {
    assert_eq!(px.len(), w * h);
    if w < 16 || h < 16 {
        return Feats::default();
    }
    let mean = px.iter().map(|&v| u64::from(v)).sum::<u64>() as f64 / (w * h) as f64;
    let dark = mean < f64::from(op.dark_mean);
    let contrast = if dark { op.contrast_dark } else { op.contrast };
    let nl = op.n_layers;
    // ---- the base and the pyramids
    let up = upsample2(px, w, h);
    let sig_diff = (op.sigma * op.sigma - 1.0).max(0.01).sqrt();
    let base = blur(&up, sig_diff);
    drop(up);
    let n_oct = (((base.w.min(base.h) as f64).log2() - 2.0).round() as i64 + 1).max(1) as usize;
    let k = 2f64.powf(1.0 / nl as f64);
    let sig: Vec<f32> = (1..nl + 3)
        .map(|i| {
            let prev = f64::from(op.sigma) * k.powi(i as i32 - 1);
            let tot = prev * k;
            (tot * tot - prev * prev).sqrt() as f32
        })
        .collect();
    let mut gauss: Vec<Vec<Img>> = Vec::with_capacity(n_oct);
    let mut first = Some(base);
    for o in 0..n_oct {
        let g0 = match first.take() {
            Some(b) => b,
            None => half(&gauss[o - 1][nl]),
        };
        if g0.w < 2 || g0.h < 2 {
            break;
        }
        let mut v = Vec::with_capacity(nl + 3);
        v.push(g0);
        for s in &sig {
            let b = blur(v.last().unwrap(), *s);
            v.push(b);
        }
        gauss.push(v);
    }
    let dog: Vec<Vec<Img>> = gauss.iter().map(|g| (0..nl + 2).map(|i| sub(&g[i + 1], &g[i])).collect()).collect();
    // ---- extrema
    let thr = (0.5 * contrast / nl as f32 * 255.0).floor();
    let mut ext: Vec<Ext> = Vec::new();
    for (o, dg) in dog.iter().enumerate() {
        let (ow, oh) = (dg[0].w, dg[0].h);
        if ow <= 2 * BORDER + 1 || oh <= 2 * BORDER + 1 {
            continue;
        }
        for layer in 1..=nl {
            let (prev, cur, next) = (&dg[layer - 1], &dg[layer], &dg[layer + 1]);
            let rows: Vec<Vec<Ext>> = (BORDER..oh - BORDER)
                .into_par_iter()
                .map(|r| {
                    let mut out = Vec::new();
                    for c in BORDER..ow - BORDER {
                        let val = cur.d[r * ow + c];
                        if !(val.abs() > thr) {
                            continue;
                        }
                        let mut is_ext = true;
                        'nb: for im in [cur, prev, next] {
                            for rr in r - 1..=r + 1 {
                                let row = &im.d[rr * ow + c - 1..rr * ow + c + 2];
                                if val > 0.0 {
                                    if val < row[0] || val < row[1] || val < row[2] {
                                        is_ext = false;
                                        break 'nb;
                                    }
                                } else if val > row[0] || val > row[1] || val > row[2] {
                                    is_ext = false;
                                    break 'nb;
                                }
                            }
                        }
                        if is_ext {
                            if let Some(e) = adjust(dg, o, layer, r, c, op, contrast) {
                                out.push(e);
                            }
                        }
                    }
                    out
                })
                .collect();
            for v in rows {
                ext.extend(v);
            }
        }
    }
    // the same extremum reached from two pixels is one
    ext.sort_by(|a, b| (a.o, a.layer, a.r, a.c).cmp(&(b.o, b.layer, b.r, b.c)));
    ext.dedup_by(|a, b| (a.o, a.layer, a.r, a.c) == (b.o, b.layer, b.r, b.c));
    let n_ext = ext.len();
    // the strongest first (ties: the order above)
    ext.sort_by(|a, b| b.contr.abs().partial_cmp(&a.contr.abs()).unwrap_or(std::cmp::Ordering::Equal));
    ext.truncate(op.nfeatures.min(op.cap));
    // ---- orientations: every peak is a feature; the strongest extrema until `nfeatures` features are made
    let scl_of = |e: &Ext| op.sigma * 2f32.powf((e.layer as f32 + e.xi) / nl as f32);
    let oris: Vec<Vec<f32>> = ext.par_iter().map(|e| orientations(&gauss[e.o][e.layer], e.r, e.c, scl_of(e))).collect();
    let mut sel: Vec<(usize, f32)> = Vec::new();
    for (i, v) in oris.iter().enumerate() {
        if sel.len() >= op.nfeatures {
            break;
        }
        for a in v {
            if sel.len() < op.cap {
                sel.push((i, *a));
            }
        }
    }
    // ---- descriptors
    let mut desc = vec![0f32; sel.len() * DESC];
    desc.par_chunks_mut(DESC).zip(sel.par_iter()).for_each(|(d, (i, a))| {
        let e = &ext[*i];
        let ptx = (e.c as f32 + e.xc).round() as i64;
        let pty = (e.r as f32 + e.xr).round() as i64;
        descriptor(&gauss[e.o][e.layer], ptx, pty, *a, scl_of(e), d);
        root(d);
    });
    let kp: Vec<Kp> = sel
        .iter()
        .map(|(i, a)| {
            let e = &ext[*i];
            let s = (1u32 << e.o) as f32;
            Kp {
                // (base coordinates / 2 - 0.25: the pixel of the image given)
                x: (e.c as f32 + e.xc) * s * 0.5 - 0.25,
                y: (e.r as f32 + e.xr) * s * 0.5 - 0.25,
                size: scl_of(e) * s,
                angle: *a,
                response: e.contr.abs(),
                octave: e.o as i32,
                layer: e.layer as i32,
            }
        })
        .collect();
    Feats { kp, desc, dark, n_ext }
}
