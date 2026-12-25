//! SIFT features of a grey image (scale space, orientation, descriptor, root-SIFT), written after the published
//! algorithm with the parameters and the conventions of the common reference implementation, so that the features
//! behave as those the tracker was developed on (number, spread, matchability); not bit-equal to it.
//!
//!   base            the image doubled (bilinear, pixel centres kept: destination x is source (x + 0.5) / 2 - 0.5),
//!                   then blurred from the assumed 2 x 0.5 to `sigma` (1.6)
//!   octaves         round(log2(min side of the base) - 2) + 1; per octave `n_layers` + 3 Gaussian images (the next
//!                   octave starts from image `n_layers` taken at every second pixel) and their differences
//!   extrema         of a difference among its 26 neighbours, above floor(0.5 contrast / n_layers x 255); refined by
//!                   at most 5 quadratic steps; kept when |value| x n_layers >= contrast (values / 255) and the
//!                   curvature ratio is under `edge`
//!   dark adaptation an image of mean under `dark_mean` (35 of 255) takes `contrast_dark` (0.006) for `contrast`
//!                   (0.025): structure of an underexposed image
//!   how many        the `nfeatures` (900) strongest by |value|; every orientation peak (36 bins, smoothed, peaks
//!                   within 0.8 of the largest) is a feature of its own, and the count includes them: the strongest
//!                   extrema are taken in order until `nfeatures` features are made (all the peaks of the last one),
//!                   at most `cap`
//!   descriptor      4 x 4 x 8 bins over a window of 3 x scale per bin turned to the orientation, trilinear votes,
//!                   Gaussian weight, clipped at 0.2 of its norm, as bytes of 512 x the unit vector; then root-SIFT:
//!                   the square roots of the vector divided by its sum (unit norm, squared distance 2 - 2 a.b)
//!   coordinates     pixels of the image given, first pixel centre at (0, 0). (The reference implementation reports
//!                   base coordinates / 2, which is 0.25 px more: the prototype took that off when it wrote its
//!                   rows; here it is taken off at the source.) `size`: 2 x the scale in pixels of the image.
//!
//! Deterministic: the result does not depend on the number of threads (rows and features are computed in parallel
//! and gathered in a fixed order; every sum runs in a fixed order).
//!
//! Speed: the blurs and the search of the extrema work on eight pixels at a time and keep what they work on in
//! the cache (the rows of the horizontal pass of a blur and the rows of the differences are made as they are
//! needed and not kept as images); the Gaussian images are kept between extractions (some 100 MB for two images
//! side by side) instead of being allocated and zeroed for each. Per pixel the operations and their order are
//! those of one pixel at a time: the same numbers, which the tests check bit for bit against the extractor as
//! first written (sift_ref.rs).
use crate::prof::{self, Tic};
use rayon::prelude::*;
use std::sync::Mutex;

#[derive(Clone, Copy, Debug)]
pub struct SiftOpts {
    pub nfeatures: usize,
    pub n_layers: usize,
    pub contrast: f32,
    pub contrast_dark: f32,
    pub dark_mean: f32,
    pub edge: f32,
    pub sigma: f32,
    pub cap: usize,
    /// the first octave is the image at twice its size (the published algorithm). false: the image itself (taken
    /// to be blurred by 0.5): about a quarter of the work, without the features smaller than about 3 pixels
    pub upsample: bool,
}
impl Default for SiftOpts {
    fn default() -> Self {
        SiftOpts { nfeatures: 900, n_layers: 3, contrast: 0.025, contrast_dark: 0.006, dark_mean: 35.0, edge: 12.0, sigma: 1.6, cap: 1024, upsample: true }
    }
}

/// a feature: position (pixels of the image, first pixel centre at 0, 0), size (2 x scale, pixels), orientation
/// (degrees, of the gradient direction with y up), |value| of the extremum, octave (0: the doubled image) and layer
#[derive(Clone, Copy, Debug, Default)]
pub struct Kp {
    pub x: f32,
    pub y: f32,
    pub size: f32,
    pub angle: f32,
    pub response: f32,
    pub octave: i32,
    pub layer: i32,
}

/// the features of an image: `desc` holds 128 numbers per feature (root-SIFT, unit norm)
#[derive(Clone, Debug, Default)]
pub struct Feats {
    pub kp: Vec<Kp>,
    pub desc: Vec<f32>,
    /// the dark adaptation was used
    pub dark: bool,
    /// extrema that passed the tests (before the strongest were taken)
    pub n_ext: usize,
}

pub const DESC: usize = 128;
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
    #[inline(always)]
    fn row(&self, r: usize) -> &[f32] {
        &self.d[r * self.w..(r + 1) * self.w]
    }
}
impl Drop for Img {
    fn drop(&mut self) {
        give(std::mem::take(&mut self.d));
    }
}

// ---- the buffers of the scale space
// An extraction takes and frees some sixty images of up to 5 MB (the doubled size) and the row buffers of its
// blurs. Fresh from the allocator each is zeroed, and its pages are given back and faulted in again at the next
// image; kept here between extractions they cost neither (some 100 MB stay allocated for two images side by side). A buffer from here holds whatever its last user left: every user writes all of it before
// reading any (the tests fill the kept buffers with NaN to show it).
static POOL: Mutex<Vec<Vec<f32>>> = Mutex::new(Vec::new());
/// smaller buffers are not kept
const POOL_MIN: usize = 4096;
/// buffers kept at most (two images side by side hold some 110 images of the scale space and as many row buffers)
const POOL_MAX: usize = 512;

/// a buffer of n numbers with ARBITRARY contents
fn take(n: usize) -> Vec<f32> {
    if n >= POOL_MIN {
        let mut p = POOL.lock().unwrap();
        if let Some(i) = p.iter().rposition(|v| v.len() == n) {
            return p.swap_remove(i);
        }
    }
    vec![0f32; n]
}
fn give(v: Vec<f32>) {
    if v.len() >= POOL_MIN {
        let mut p = POOL.lock().unwrap();
        if p.len() < POOL_MAX {
            p.push(v);
        }
    }
}

/// the vector forms of the kernels below are used (AVX). They do the scalar forms' operations on eight pixels at a
/// time: the same products and sums in the same order for every pixel, no fused multiply-add, so the same numbers.
#[cfg(target_arch = "x86_64")]
fn simd() -> bool {
    static ON: std::sync::OnceLock<bool> = std::sync::OnceLock::new();
    *ON.get_or_init(|| std::is_x86_feature_detected!("avx"))
}
#[cfg(not(target_arch = "x86_64"))]
fn simd() -> bool {
    false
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

// ---- the two passes of the blur. A pixel of the result is the sum, in the order of the kernel, of kernel x source
// starting from zero: ((0 + k0 s0) + k1 s1) + ... The sums are kept in registers over the whole kernel (64 pixels
// at a time) instead of being read from and written to the row once per kernel entry.

/// out[x] = sum over j of k[j] * pad[x + j] (a row of the horizontal pass; `pad`: the row with its reflected ends)
fn conv_h(pad: &[f32], k: &[f32], out: &mut [f32], simd: bool) {
    assert!(!k.is_empty() && pad.len() + 1 >= out.len() + k.len());
    #[cfg(target_arch = "x86_64")]
    {
        if simd {
            // (safety: `simd` is true only on a processor with AVX; the lengths are checked above)
            unsafe { conv_h_avx(pad, k, out) };
            return;
        }
    }
    let _ = simd;
    conv_h_from(pad, k, out, 0);
}
fn conv_h_from(pad: &[f32], k: &[f32], out: &mut [f32], from: usize) {
    for x in from..out.len() {
        let mut a = 0f32;
        for (j, kv) in k.iter().enumerate() {
            a += kv * pad[x + j];
        }
        out[x] = a;
    }
}
#[cfg(target_arch = "x86_64")]
#[target_feature(enable = "avx")]
unsafe fn conv_h_avx(pad: &[f32], k: &[f32], out: &mut [f32]) {
    use std::arch::x86_64::*;
    let w = out.len();
    let (pp, po) = (pad.as_ptr(), out.as_mut_ptr());
    let mut x = 0;
    while x + 64 <= w {
        let z = _mm256_setzero_ps();
        let (mut a0, mut a1, mut a2, mut a3, mut a4, mut a5, mut a6, mut a7) = (z, z, z, z, z, z, z, z);
        for (j, kv) in k.iter().enumerate() {
            let kv = _mm256_set1_ps(*kv);
            let p = pp.add(x + j);
            a0 = _mm256_add_ps(a0, _mm256_mul_ps(kv, _mm256_loadu_ps(p)));
            a1 = _mm256_add_ps(a1, _mm256_mul_ps(kv, _mm256_loadu_ps(p.add(8))));
            a2 = _mm256_add_ps(a2, _mm256_mul_ps(kv, _mm256_loadu_ps(p.add(16))));
            a3 = _mm256_add_ps(a3, _mm256_mul_ps(kv, _mm256_loadu_ps(p.add(24))));
            a4 = _mm256_add_ps(a4, _mm256_mul_ps(kv, _mm256_loadu_ps(p.add(32))));
            a5 = _mm256_add_ps(a5, _mm256_mul_ps(kv, _mm256_loadu_ps(p.add(40))));
            a6 = _mm256_add_ps(a6, _mm256_mul_ps(kv, _mm256_loadu_ps(p.add(48))));
            a7 = _mm256_add_ps(a7, _mm256_mul_ps(kv, _mm256_loadu_ps(p.add(56))));
        }
        let q = po.add(x);
        _mm256_storeu_ps(q, a0);
        _mm256_storeu_ps(q.add(8), a1);
        _mm256_storeu_ps(q.add(16), a2);
        _mm256_storeu_ps(q.add(24), a3);
        _mm256_storeu_ps(q.add(32), a4);
        _mm256_storeu_ps(q.add(40), a5);
        _mm256_storeu_ps(q.add(48), a6);
        _mm256_storeu_ps(q.add(56), a7);
        x += 64;
    }
    while x + 8 <= w {
        let mut a = _mm256_setzero_ps();
        for (j, kv) in k.iter().enumerate() {
            a = _mm256_add_ps(a, _mm256_mul_ps(_mm256_set1_ps(*kv), _mm256_loadu_ps(pp.add(x + j))));
        }
        _mm256_storeu_ps(po.add(x), a);
        x += 8;
    }
    conv_h_from(pad, k, out, x);
}

/// out[x] = sum over j of k[j] * src[rows[j] + x0 + x]: the columns x0 .. of a row of the vertical pass (`rows[j]`:
/// where the source row of kernel entry j starts)
fn conv_v(src: &[f32], rows: &[usize], k: &[f32], x0: usize, out: &mut [f32], simd: bool) {
    let n = out.len();
    assert!(!k.is_empty() && rows.len() == k.len() && rows.iter().all(|o| o + x0 + n <= src.len()));
    #[cfg(target_arch = "x86_64")]
    {
        if simd {
            // (safety: `simd` is true only on a processor with AVX; every row piece lies inside `src` by the
            //  check above)
            unsafe { conv_v_avx(src, rows, x0, k, out) };
            return;
        }
    }
    let _ = simd;
    for (x, o) in out.iter_mut().enumerate() {
        let mut a = 0f32;
        for (j, kv) in k.iter().enumerate() {
            a += kv * src[rows[j] + x0 + x];
        }
        *o = a;
    }
}
#[cfg(target_arch = "x86_64")]
#[target_feature(enable = "avx")]
unsafe fn conv_v_avx(src: &[f32], ro: &[usize], x0: usize, k: &[f32], out: &mut [f32]) {
    use std::arch::x86_64::*;
    let w = out.len();
    let (ps, po) = (src.as_ptr().add(x0), out.as_mut_ptr());
    let mut x = 0;
    while x + 64 <= w {
        let z = _mm256_setzero_ps();
        let (mut a0, mut a1, mut a2, mut a3, mut a4, mut a5, mut a6, mut a7) = (z, z, z, z, z, z, z, z);
        for (o, kv) in ro.iter().zip(k.iter()) {
            let kv = _mm256_set1_ps(*kv);
            let p = ps.add(*o + x);
            a0 = _mm256_add_ps(a0, _mm256_mul_ps(kv, _mm256_loadu_ps(p)));
            a1 = _mm256_add_ps(a1, _mm256_mul_ps(kv, _mm256_loadu_ps(p.add(8))));
            a2 = _mm256_add_ps(a2, _mm256_mul_ps(kv, _mm256_loadu_ps(p.add(16))));
            a3 = _mm256_add_ps(a3, _mm256_mul_ps(kv, _mm256_loadu_ps(p.add(24))));
            a4 = _mm256_add_ps(a4, _mm256_mul_ps(kv, _mm256_loadu_ps(p.add(32))));
            a5 = _mm256_add_ps(a5, _mm256_mul_ps(kv, _mm256_loadu_ps(p.add(40))));
            a6 = _mm256_add_ps(a6, _mm256_mul_ps(kv, _mm256_loadu_ps(p.add(48))));
            a7 = _mm256_add_ps(a7, _mm256_mul_ps(kv, _mm256_loadu_ps(p.add(56))));
        }
        let q = po.add(x);
        _mm256_storeu_ps(q, a0);
        _mm256_storeu_ps(q.add(8), a1);
        _mm256_storeu_ps(q.add(16), a2);
        _mm256_storeu_ps(q.add(24), a3);
        _mm256_storeu_ps(q.add(32), a4);
        _mm256_storeu_ps(q.add(40), a5);
        _mm256_storeu_ps(q.add(48), a6);
        _mm256_storeu_ps(q.add(56), a7);
        x += 64;
    }
    while x + 8 <= w {
        let mut a = _mm256_setzero_ps();
        for (o, kv) in ro.iter().zip(k.iter()) {
            a = _mm256_add_ps(a, _mm256_mul_ps(_mm256_set1_ps(*kv), _mm256_loadu_ps(ps.add(*o + x))));
        }
        _mm256_storeu_ps(po.add(x), a);
        x += 8;
    }
    while x < w {
        let mut a = 0f32;
        for (o, kv) in ro.iter().zip(k.iter()) {
            a += kv * *ps.add(*o + x);
        }
        *po.add(x) = a;
        x += 1;
    }
}

/// columns that the vertical pass works on at a time: the kernel's rows of such a piece stay in the first cache
/// while a band is worked down
const TILE: usize = 128;
/// rows of the result that the vertical pass makes at a time (over all tiles)
const BAND: usize = 8;

/// separable Gaussian blur, borders reflected
#[cfg(test)]
pub(crate) fn blur(src: &Img, sigma: f32) -> Img {
    blur_with(src, sigma, simd())
}
/// The rows of the image are taken in a few long runs side by side. A run makes the rows of the horizontal pass as
/// the vertical pass comes to need them and keeps only the last ones (a kernel's height and a band more, in a
/// buffer that stays in the cache), instead of a whole image of them written out and read back; for that it makes
/// the kernel's height of rows that its neighbours make too. Every pixel is the same sum as before.
fn blur_with(src: &Img, sigma: f32, simd: bool) -> Img {
    let k = gauss_kernel(sigma);
    let (ks, r) = (k.len(), k.len() / 2);
    let (w, h) = (src.w, src.h);
    // rows of a run: a sixth of the image, at least four kernels (so that the rows made twice are few)
    let cr = (h.div_ceil(6)).max(4 * ks).max(1);
    // rows the buffer holds: virtual row v (the image continued by reflection) is in slot (v - first) mod rn
    let rn = ks + BAND - 1;
    let mut out = Img { w, h, d: take(w * h) };
    let s = &src.d[..w * h];
    out.d.par_chunks_mut(w * cr).enumerate().for_each(|(ci, oc)| {
        let (y0, nrow) = (ci * cr, oc.len() / w);
        // (one length per image width, whatever the kernel: a buffer that is found again among the kept ones)
        let mut ring = take((ks.max(64) + BAND - 1) * w);
        let mut pad = take((w + 2 * r).max(POOL_MIN));
        let mut rows: Vec<usize> = Vec::with_capacity(BAND * ks);
        let first = y0 as isize - r as isize;
        let slot = |v: isize| ((v - first) as usize % rn) * w;
        // the next virtual row to make
        let mut have = first;
        let mut y = 0;
        while y < nrow {
            let b = BAND.min(nrow - y);
            // rows y0 + y .. + b of the result need the virtual rows up to y0 + y + b - 1 + r
            let last = (y0 + y + b - 1 + r) as isize;
            while have <= last {
                let sr = &s[refl(have, h) * w..][..w];
                for i in 0..r {
                    pad[i] = sr[refl(i as isize - r as isize, w)];
                    pad[r + w + i] = sr[refl((w + i) as isize, w)];
                }
                pad[r..r + w].copy_from_slice(sr);
                let o = slot(have);
                conv_h(&pad[..w + 2 * r], &k, &mut ring[o..o + w], simd);
                have += 1;
            }
            rows.clear();
            for i in 0..b {
                for j in 0..ks {
                    rows.push(slot((y0 + y + i) as isize - r as isize + j as isize));
                }
            }
            let mut x0 = 0;
            while x0 < w {
                let x1 = (x0 + TILE).min(w);
                for i in 0..b {
                    conv_v(&ring, &rows[i * ks..(i + 1) * ks], &k, x0, &mut oc[(y + i) * w + x0..(y + i) * w + x1], simd);
                }
                x0 = x1;
            }
            y += b;
        }
        give(ring);
        give(pad);
    });
    out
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
    let mut d = take(w2 * h2);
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
    let mut d = take(w * h);
    for y in 0..h {
        let s = &src.d[2 * y * src.w..2 * y * src.w + src.w];
        let o = &mut d[y * w..(y + 1) * w];
        for x in 0..w {
            o[x] = s[2 * x];
        }
    }
    Img { w, h, d }
}

/// rows of an octave that one parallel task of the search of the extrema takes, at least
const EXT_RUN: usize = 32;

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

// ---- extrema

/// The columns c, BORDER <= c < width - BORDER, in rising order, where the value of the middle row is larger in size
/// than `thr` and not smaller (when positive; not larger, when negative) than any of its 26 neighbours. `rows`: the
/// rows r - 1, r, r + 1 of the difference image of the value (rows[1] is the row of the values), then of the
/// difference image below it and of the one above. `cm`, `cn`: two rows of scratch.
fn ext_cols(rows: &[&[f32]; 9], thr: f32, cm: &mut [f32], cn: &mut [f32], out: &mut Vec<usize>, simd: bool) {
    let ow = rows[0].len();
    assert!(ow > 2 * BORDER && rows.iter().all(|r| r.len() == ow));
    #[cfg(target_arch = "x86_64")]
    {
        if simd && ow >= 32 && cm.len() >= ow && cn.len() >= ow {
            let mut p = [std::ptr::null::<f32>(); 9];
            for (q, r) in rows.iter().enumerate() {
                p[q] = r.as_ptr();
            }
            // (safety: `simd` is true only on a processor with AVX; the nine rows and the two scratch rows hold
            //  `ow` numbers each)
            unsafe { ext_cols_avx(&p, ow, thr, cm, cn, out) };
            return;
        }
    }
    let _ = (simd, &cm, &cn);
    let cur = rows[1];
    for c in BORDER..ow - BORDER {
        let val = cur[c];
        if !(val.abs() > thr) {
            continue;
        }
        let mut is_ext = true;
        for row in rows.iter() {
            let n = &row[c - 1..c + 2];
            if val > 0.0 {
                if val < n[0] || val < n[1] || val < n[2] {
                    is_ext = false;
                    break;
                }
            } else if val > n[0] || val > n[1] || val > n[2] {
                is_ext = false;
                break;
            }
        }
        if is_ext {
            out.push(c);
        }
    }
}
/// `ext_cols` eight columns at a time: the largest and the smallest of the nine rows per column (`cm`, `cn`), then
/// per column the largest / smallest of three neighbouring columns of those, compared with the value. A value that
/// is not smaller than each of the 27 is not smaller than their maximum, and the other way round (no NaN in an
/// image); `rows[1]` is the row of the values.
#[cfg(target_arch = "x86_64")]
#[target_feature(enable = "avx")]
unsafe fn ext_cols_avx(rows: &[*const f32; 9], ow: usize, thr: f32, cm: &mut [f32], cn: &mut [f32], out: &mut Vec<usize>) {
    use std::arch::x86_64::*;
    let (pm, pn) = (cm.as_mut_ptr(), cn.as_mut_ptr());
    let mut x = 0;
    loop {
        // (the last eight columns again when the width is not a multiple of eight)
        let xx = x.min(ow - 8);
        let mut m = _mm256_loadu_ps(rows[0].add(xx));
        let mut n = m;
        for q in 1..9 {
            let v = _mm256_loadu_ps(rows[q].add(xx));
            m = _mm256_max_ps(m, v);
            n = _mm256_min_ps(n, v);
        }
        _mm256_storeu_ps(pm.add(xx), m);
        _mm256_storeu_ps(pn.add(xx), n);
        if xx + 8 >= ow {
            break;
        }
        x += 8;
    }
    let cur = rows[1];
    let (sign, tv, zero) = (_mm256_set1_ps(-0.0), _mm256_set1_ps(thr), _mm256_setzero_ps());
    let end = ow - BORDER;
    let mut x = BORDER;
    while x < end {
        // (the last group is moved back to end inside the row: its first x - xx columns were judged already)
        let xx = x.min(end - 8);
        let v = _mm256_loadu_ps(cur.add(xx));
        let hm = _mm256_max_ps(_mm256_max_ps(_mm256_loadu_ps(pm.add(xx - 1)), _mm256_loadu_ps(pm.add(xx))), _mm256_loadu_ps(pm.add(xx + 1)));
        let hn = _mm256_min_ps(_mm256_min_ps(_mm256_loadu_ps(pn.add(xx - 1)), _mm256_loadu_ps(pn.add(xx))), _mm256_loadu_ps(pn.add(xx + 1)));
        let above = _mm256_cmp_ps::<_CMP_GT_OQ>(_mm256_andnot_ps(sign, v), tv);
        let pos = _mm256_cmp_ps::<_CMP_GT_OQ>(v, zero);
        let top = _mm256_and_ps(pos, _mm256_cmp_ps::<_CMP_GE_OQ>(v, hm));
        let bot = _mm256_andnot_ps(pos, _mm256_cmp_ps::<_CMP_LE_OQ>(v, hn));
        let e = _mm256_and_ps(above, _mm256_or_ps(top, bot));
        let mut bits = (_mm256_movemask_ps(e) as u32) & (0xFFu32 << (x - xx));
        while bits != 0 {
            out.push(xx + bits.trailing_zeros() as usize);
            bits &= bits - 1;
        }
        x = xx + 8;
    }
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

/// the quadratic refinement of an extremum of difference image `layer` at (r, c); None: left the image, did not
/// settle in 5 steps, low contrast or on an edge. `g`: the Gaussian images of the octave; difference image l is
/// g[l + 1] - g[l], taken pixel by pixel where the fit needs it (the images of the differences are not kept).
fn adjust(g: &[Img], o: usize, mut layer: usize, mut r: usize, mut c: usize, op: &SiftOpts, contrast: f32) -> Option<Ext> {
    let img_scale = 1.0f32 / 255.0;
    let (ds, ss, cs) = (img_scale * 0.5, img_scale, img_scale * 0.25);
    let (w, h) = (g[0].w, g[0].h);
    let dv = |l: usize, r: usize, c: usize| g[l + 1].at(r, c) - g[l].at(r, c);
    let nl = op.n_layers;
    let (mut xi, mut xr, mut xc) = (0f32, 0f32, 0f32);
    let mut settled = false;
    for _ in 0..5 {
        let dd = [(dv(layer, r, c + 1) - dv(layer, r, c - 1)) * ds, (dv(layer, r + 1, c) - dv(layer, r - 1, c)) * ds, (dv(layer + 1, r, c) - dv(layer - 1, r, c)) * ds];
        let v2 = dv(layer, r, c) * 2.0;
        let dxx = (dv(layer, r, c + 1) + dv(layer, r, c - 1) - v2) * ss;
        let dyy = (dv(layer, r + 1, c) + dv(layer, r - 1, c) - v2) * ss;
        let dss = (dv(layer + 1, r, c) + dv(layer - 1, r, c) - v2) * ss;
        let dxy = (dv(layer, r + 1, c + 1) - dv(layer, r + 1, c - 1) - dv(layer, r - 1, c + 1) + dv(layer, r - 1, c - 1)) * cs;
        let dxs = (dv(layer + 1, r, c + 1) - dv(layer + 1, r, c - 1) - dv(layer - 1, r, c + 1) + dv(layer - 1, r, c - 1)) * cs;
        let dys = (dv(layer + 1, r + 1, c) - dv(layer + 1, r - 1, c) - dv(layer - 1, r + 1, c) + dv(layer - 1, r - 1, c)) * cs;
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
    let dd = [(dv(layer, r, c + 1) - dv(layer, r, c - 1)) * ds, (dv(layer, r + 1, c) - dv(layer, r - 1, c)) * ds, (dv(layer + 1, r, c) - dv(layer - 1, r, c)) * ds];
    let t = dd[0] * xc + dd[1] * xr + dd[2] * xi;
    let contr = dv(layer, r, c) * img_scale + t * 0.5;
    if contr.abs() * (nl as f32) < contrast {
        return None;
    }
    let v2 = dv(layer, r, c) * 2.0;
    let dxx = (dv(layer, r, c + 1) + dv(layer, r, c - 1) - v2) * ss;
    let dyy = (dv(layer, r + 1, c) + dv(layer, r - 1, c) - v2) * ss;
    let dxy = (dv(layer, r + 1, c + 1) - dv(layer, r + 1, c - 1) - dv(layer, r - 1, c + 1) + dv(layer, r - 1, c - 1)) * cs;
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

/// scratch of a thread for the windows of the orientations and the descriptors: per pixel of a window one number
/// in each list
#[derive(Default)]
struct Scr {
    rb: Vec<f32>,
    cb: Vec<f32>,
    gx: Vec<f32>,
    gy: Vec<f32>,
    wa: Vec<f32>,
}
impl Scr {
    fn need(&mut self, n: usize) {
        if self.rb.len() < n {
            for v in [&mut self.rb, &mut self.cb, &mut self.gx, &mut self.gy, &mut self.wa] {
                v.resize(n, 0.0);
            }
        }
    }
}

/// the orientations of an extremum: the peaks of the smoothed gradient histogram around (r, c) of its Gaussian image
/// (degrees of the gradient direction with y up)
fn orientations(img: &Img, r: usize, c: usize, scl: f32, s: &mut Scr) -> Vec<f32> {
    let radius = (4.5 * scl).round() as i64;
    let sigma = 1.5 * scl;
    let es = -1.0 / (2.0 * sigma * sigma);
    let n = ORI_BINS as i64;
    let mut th = [0f32; ORI_BINS];
    let (w, h) = (img.w as i64, img.h as i64);
    // the columns of the window inside the image (0 < x < w - 1): j0 ..= j1 from the centre, m of them
    let (j0, j1) = ((-radius).max(1 - c as i64), radius.min(w - 2 - c as i64));
    let m = (j1 - j0 + 1).max(0) as usize;
    // the weight of a pixel is a function of its squared distance i^2 + j^2: one exponential per pair |i| >= |j|
    // instead of one per pixel
    let rr = radius.max(0) as usize + 1;
    s.need(m.max(rr * rr));
    for a in 0..rr {
        for b in 0..=a {
            let v = (((a * a + b * b) as f32) * es).exp();
            s.wa[a * rr + b] = v;
            s.wa[b * rr + a] = v;
        }
    }
    if m > 0 {
        let x0 = (c as i64 + j0) as usize;
        for i in -radius..=radius {
            let y = r as i64 + i;
            if y <= 0 || y >= h - 1 {
                continue;
            }
            let yu = y as usize;
            // magnitude and angle of the gradient along the row piece, then the votes in the order of the columns
            let (up, mid, dn) = (&img.row(yu - 1)[x0..x0 + m], img.row(yu), &img.row(yu + 1)[x0..x0 + m]);
            let (lf, rt) = (&mid[x0 - 1..x0 - 1 + m], &mid[x0 + 1..x0 + 1 + m]);
            let (mag, ang, tw) = (&mut s.gx[..m], &mut s.gy[..m], &s.wa[i.unsigned_abs() as usize * rr..][..rr]);
            for q in 0..m {
                let dx = rt[q] - lf[q];
                let dy = up[q] - dn[q];
                mag[q] = (dx * dx + dy * dy).sqrt();
                ang[q] = atan2_deg(dy, dx);
            }
            for q in 0..m {
                let wgt = tw[(j0 + q as i64).unsigned_abs() as usize];
                let mut b = ((n as f32 / 360.0) * ang[q]).round() as i64;
                if b >= n {
                    b -= n;
                }
                if b < 0 {
                    b += n;
                }
                th[b as usize] += wgt * mag[q];
            }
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

/// The first j of jmin ..= jmax for which `p` holds, for a `p` that is false up to some j and true from there on
/// (jmax + 1: nowhere). `est`: a guess, from which the bound is walked to; any guess gives the same answer.
#[inline]
fn first_true(est: f64, jmin: i64, jmax: i64, p: impl Fn(i64) -> bool) -> i64 {
    let mut j = if est.is_finite() { (est.ceil() as i64).clamp(jmin, jmax + 1) } else { jmin };
    while j > jmin && p(j - 1) {
        j -= 1;
    }
    while j <= jmax && !p(j) {
        j += 1;
    }
    j
}

/// The columns j of jmin ..= jmax with lo < f(j) < hi (returned as first ..= last; first > last: none), for
/// f(j) = fl(fl(j * a) + t) + h as the descriptor computes its bin coordinates (single precision, every operation
/// rounded): f does not fall with j when a >= 0 and does not rise when a <= 0, because every rounded operation
/// keeps the order of its results. So the columns are an interval, whose ends are found with f itself.
#[inline]
fn bin_cols(a: f32, t: f32, h: f32, lo: f32, hi: f32, jmin: i64, jmax: i64) -> (i64, i64) {
    let f = |j: i64| (j as f32 * a + t) + h;
    // (guesses of the ends in exact arithmetic)
    let at = |v: f32| (f64::from(v) - f64::from(h) - f64::from(t)) / f64::from(a);
    if a >= 0.0 {
        (first_true(at(lo), jmin, jmax, |j| f(j) > lo), first_true(at(hi), jmin, jmax, |j| !(f(j) < hi)) - 1)
    } else {
        (first_true(at(hi), jmin, jmax, |j| f(j) < hi), first_true(at(lo), jmin, jmax, |j| !(f(j) > lo)) - 1)
    }
}

/// the descriptor of a feature at the pixel `pt` of its Gaussian image, orientation `ori` (degrees), scale `scl`
/// (pixels of that image): 128 byte values as floats. In three passes over the window, each pixel's numbers as in
/// one: the pixels that vote are listed with their bin coordinates, gradient and the exponent of their weight (in
/// the order of the rows, then columns); magnitude, angle and weight of each; the votes in the listed order.
fn descriptor(img: &Img, ptx: i64, pty: i64, ori: f32, scl: f32, dst: &mut [f32], s: &mut Scr) {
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
    let side = (2 * radius + 1).max(0) as usize;
    s.need(side * side);
    let mut cnt = 0usize;
    for i in -radius..=radius {
        let r = pty + i;
        if r <= 0 || r >= rows - 1 {
            continue;
        }
        let ru = r as usize;
        // The pixels of the row that vote: those with both bin coordinates inside (-1, d) and a neighbour on
        // either side. A bin coordinate is a rounded affine function of j, so they are the columns j0 ..= j1
        // (`bin_cols`: the same pixels as testing every one), and the loop over them has no test in it.
        let (ti_s, ti_c) = (i as f32 * sin_t, i as f32 * cos_t);
        let (jmin, jmax) = ((-radius).max(1 - ptx), radius.min(cols - 2 - ptx));
        if jmin > jmax {
            continue;
        }
        let (r0, r1) = bin_cols(sin_t, ti_c, half_d, -1.0, d as f32, jmin, jmax);
        let (c0, c1) = bin_cols(cos_t, -ti_s, half_d, -1.0, d as f32, jmin, jmax);
        let (j0, j1) = (r0.max(c0), r1.min(c1));
        if j0 > j1 {
            continue;
        }
        let m = (j1 - j0 + 1) as usize;
        let x0 = (ptx + j0) as usize;
        let (up, dn) = (&img.row(ru - 1)[x0..x0 + m], &img.row(ru + 1)[x0..x0 + m]);
        let (lf, rt) = (&img.row(ru)[x0 - 1..x0 - 1 + m], &img.row(ru)[x0 + 1..x0 + 1 + m]);
        let (rb, cb, gx, gy, wa) = (&mut s.rb[cnt..cnt + m], &mut s.cb[cnt..cnt + m], &mut s.gx[cnt..cnt + m], &mut s.gy[cnt..cnt + m], &mut s.wa[cnt..cnt + m]);
        for q in 0..m {
            let j = (j0 + q as i64) as f32;
            let c_rot = j * cos_t - ti_s;
            let r_rot = j * sin_t + ti_c;
            rb[q] = r_rot + half_d;
            cb[q] = c_rot + half_d;
            gx[q] = rt[q] - lf[q];
            gy[q] = up[q] - dn[q];
            wa[q] = (c_rot * c_rot + r_rot * r_rot) * exp_scale;
        }
        cnt += m;
    }
    let (rb, cb, gx, gy, wa) = (&s.rb[..cnt], &s.cb[..cnt], &mut s.gx[..cnt], &mut s.gy[..cnt], &mut s.wa[..cnt]);
    // magnitude (left in gx) and angle (in gy) of the gradients; the weights (in wa)
    for q in 0..cnt {
        let (dx, dy) = (gx[q], gy[q]);
        gx[q] = (dx * dx + dy * dy).sqrt();
        gy[q] = atan2_deg(dy, dx);
    }
    for v in wa.iter_mut() {
        *v = v.exp();
    }
    for q in 0..cnt {
        let (mut rbin, mut cbin) = (rb[q], cb[q]);
        let mut obin = (gy[q] - ori) * bins_per_deg;
        let mag = gx[q] * wa[q];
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
    extract_with(px, w, h, op, simd())
}
fn extract_with(px: &[u8], w: usize, h: usize, op: &SiftOpts, simd: bool) -> Feats {
    assert_eq!(px.len(), w * h);
    if w < 16 || h < 16 || op.n_layers == 0 {
        return Feats::default();
    }
    let _t_all = Tic::new(prof::X_ALL);
    let mean = px.iter().map(|&v| u64::from(v)).sum::<u64>() as f64 / (w * h) as f64;
    let dark = mean < f64::from(op.dark_mean);
    let contrast = if dark { op.contrast_dark } else { op.contrast };
    let nl = op.n_layers;
    // ---- the base and the pyramids
    let t_st = Tic::new(prof::X_BASE);
    let base = if op.upsample {
        let up = upsample2(px, w, h);
        let sig_diff = (op.sigma * op.sigma - 1.0).max(0.01).sqrt();
        blur_with(&up, sig_diff, simd)
    } else {
        let mut d = take(w * h);
        for (o, v) in d.iter_mut().zip(px) {
            *o = f32::from(*v);
        }
        let sig_diff = (op.sigma * op.sigma - 0.25).max(0.01).sqrt();
        blur_with(&Img { w, h, d }, sig_diff, simd)
    };
    // (pixels of the image per pixel of the first octave, and the shift of its first pixel centre)
    let (px0, sh0) = if op.upsample { (0.5f32, 0.25f32) } else { (1.0, 0.0) };
    drop(t_st);
    let n_oct = (((base.w.min(base.h) as f64).log2() - 2.0).round() as i64 + 1).max(1) as usize;
    let k = 2f64.powf(1.0 / nl as f64);
    let sig: Vec<f32> = (1..nl + 3)
        .map(|i| {
            let prev = f64::from(op.sigma) * k.powi(i as i32 - 1);
            let tot = prev * k;
            (tot * tot - prev * prev).sqrt() as f32
        })
        .collect();
    // per octave the nl + 3 Gaussian images (the next octave starts from image nl taken at every second pixel)
    let mut gauss: Vec<Vec<Img>> = Vec::with_capacity(n_oct);
    let mut first = Some(base);
    for o in 0..n_oct {
        let _t_st = Tic::new(prof::X_PYR);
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
            let b = blur_with(v.last().unwrap(), *s, simd);
            v.push(b);
        }
        gauss.push(v);
    }
    // ---- extrema of the differences d[l] = g[l + 1] - g[l], l = 0 ..= nl + 1. The rows of an octave are taken in
    // a few long runs side by side; a run makes the rows of the differences as it comes to them and keeps three of
    // each (in a buffer that stays in the cache) instead of whole images of them written out and read back.
    let t_st = Tic::new(prof::X_EXT);
    let thr = (0.5 * contrast / nl as f32 * 255.0).floor();
    let mut ext: Vec<Ext> = Vec::new();
    for (o, g) in gauss.iter().enumerate() {
        let (ow, oh) = (g[0].w, g[0].h);
        if ow <= 2 * BORDER + 1 || oh <= 2 * BORDER + 1 {
            continue;
        }
        let (ra, rb, nd) = (BORDER, oh - BORDER, nl + 2);
        let run = (rb - ra).div_ceil(6).max(EXT_RUN);
        let found: Vec<Vec<Vec<Ext>>> = (0..(rb - ra).div_ceil(run))
            .into_par_iter()
            .map(|q| {
                let (r0, r1) = (ra + q * run, (ra + (q + 1) * run).min(rb));
                // row y of difference l is in slot 3 l + y mod 3
                let mut ring = take(nd * 3 * ow);
                let make = |y: usize, ring: &mut [f32]| {
                    for l in 0..nd {
                        let d = &mut ring[(3 * l + y % 3) * ow..][..ow];
                        for ((d, a), b) in d.iter_mut().zip(g[l + 1].row(y)).zip(g[l].row(y)) {
                            *d = *a - *b;
                        }
                    }
                };
                let (mut cm, mut cn, mut cols) = (vec![0f32; ow], vec![0f32; ow], Vec::<usize>::new());
                let mut out: Vec<Vec<Ext>> = vec![Vec::new(); nl];
                make(r0 - 1, &mut ring);
                make(r0, &mut ring);
                for r in r0..r1 {
                    make(r + 1, &mut ring);
                    let row = |l: usize, y: usize| &ring[(3 * l + y % 3) * ow..][..ow];
                    for layer in 1..=nl {
                        let rows = [
                            row(layer, r - 1),
                            row(layer, r),
                            row(layer, r + 1),
                            row(layer - 1, r - 1),
                            row(layer - 1, r),
                            row(layer - 1, r + 1),
                            row(layer + 1, r - 1),
                            row(layer + 1, r),
                            row(layer + 1, r + 1),
                        ];
                        cols.clear();
                        ext_cols(&rows, thr, &mut cm, &mut cn, &mut cols, simd);
                        for &c in cols.iter() {
                            if let Some(e) = adjust(g, o, layer, r, c, op, contrast) {
                                out[layer - 1].push(e);
                            }
                        }
                    }
                }
                give(ring);
                out
            })
            .collect();
        // (in the order of the layers, then rows, then columns)
        for layer in 0..nl {
            for f in &found {
                ext.extend_from_slice(&f[layer]);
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
    drop(t_st);
    // ---- orientations: every peak is a feature; the strongest extrema until `nfeatures` features are made
    let t_st = Tic::new(prof::X_ORI);
    let scl_of = |e: &Ext| op.sigma * 2f32.powf((e.layer as f32 + e.xi) / nl as f32);
    let oris: Vec<Vec<f32>> = ext.par_iter().with_min_len(8).map_init(Scr::default, |s, e| orientations(&gauss[e.o][e.layer], e.r, e.c, scl_of(e), s)).collect();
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
    drop(t_st);
    // ---- descriptors
    let t_st = Tic::new(prof::X_DESC);
    let mut desc = vec![0f32; sel.len() * DESC];
    desc.par_chunks_mut(DESC).zip(sel.par_iter()).with_min_len(4).for_each_init(Scr::default, |s, (d, (i, a))| {
        let e = &ext[*i];
        let ptx = (e.c as f32 + e.xc).round() as i64;
        let pty = (e.r as f32 + e.xr).round() as i64;
        descriptor(&gauss[e.o][e.layer], ptx, pty, *a, scl_of(e), d, s);
        root(d);
    });
    drop(t_st);
    let kp: Vec<Kp> = sel
        .iter()
        .map(|(i, a)| {
            let e = &ext[*i];
            let s = (1u32 << e.o) as f32;
            Kp {
                // (base coordinates / 2 - 0.25: the pixel of the image given)
                x: (e.c as f32 + e.xc) * s * px0 - sh0,
                y: (e.r as f32 + e.xr) * s * px0 - sh0,
                size: scl_of(e) * s * (2.0 * px0),
                angle: *a,
                response: e.contr.abs(),
                octave: e.o as i32,
                layer: e.layer as i32,
            }
        })
        .collect();
    Feats { kp, desc, dark, n_ext }
}

/// (tests, the tool's self-check) a textured image: Gaussian blobs of both signs and many sizes on a grey ground,
/// from a seed
pub fn test_image(w: usize, h: usize, seed: u64, n_blobs: usize) -> Vec<u8> {
    let mut s = seed.wrapping_mul(0x9E37_79B9_7F4A_7C15).wrapping_add(0x1234_5678_9ABC_DEF1);
    let mut rnd = move || {
        s ^= s << 13;
        s ^= s >> 7;
        s ^= s << 17;
        (s >> 11) as f64 / (1u64 << 53) as f64
    };
    let mut f = vec![110f32; w * h];
    for _ in 0..n_blobs {
        let (cx, cy) = (rnd() * w as f64, rnd() * h as f64);
        let sg = 1.2 + 6.0 * rnd() * rnd();
        let amp = (if rnd() < 0.5 { -1.0 } else { 1.0 }) * (25.0 + 60.0 * rnd());
        let r = (4.0 * sg).ceil() as i64;
        for y in (cy as i64 - r).max(0)..=(cy as i64 + r).min(h as i64 - 1) {
            for x in (cx as i64 - r).max(0)..=(cx as i64 + r).min(w as i64 - 1) {
                let d2 = (x as f64 - cx).powi(2) + (y as f64 - cy).powi(2);
                f[y as usize * w + x as usize] += (amp * (-d2 / (2.0 * sg * sg)).exp()) as f32;
            }
        }
    }
    f.iter().map(|v| v.round().clamp(0.0, 255.0) as u8).collect()
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn kernel_and_reflection() {
        for s in [0.6f32, 1.249, 3.09] {
            let k = gauss_kernel(s);
            assert_eq!(k.len() % 2, 1);
            assert!((k.iter().sum::<f32>() - 1.0).abs() < 1e-5);
            assert!(k[k.len() / 2] >= k[0]);
        }
        assert_eq!(refl(-1, 5), 1);
        assert_eq!(refl(5, 5), 3);
        assert_eq!(refl(-7, 3), 1);
        assert_eq!(refl(2, 5), 2);
        let im = Img { w: 9, h: 7, d: vec![3.5; 63] };
        let b = blur(&im, 1.7);
        assert!(b.d.iter().all(|v| (v - 3.5).abs() < 1e-4));
    }

    #[test]
    fn angle_approximation() {
        for i in 0..720 {
            let a = (i as f32 * 0.5).to_radians();
            let (y, x) = (a.sin() * 3.0, a.cos() * 3.0);
            let mut d = atan2_deg(y, x) - i as f32 * 0.5;
            if d > 180.0 {
                d -= 360.0;
            }
            if d < -180.0 {
                d += 360.0;
            }
            assert!(d.abs() < 0.05, "angle {} off by {}", i as f32 * 0.5, d);
        }
    }

    #[test]
    fn upsampling_keeps_the_pixel_centres() {
        // a ramp in x: the doubled image is the ramp at (x + 0.5) / 2 - 0.5 away from the borders
        let (w, h) = (20, 16);
        let px: Vec<u8> = (0..w * h).map(|i| (10 * (i % w)) as u8).collect();
        let up = upsample2(&px, w, h);
        for x in 2..2 * w - 2 {
            let want = 10.0 * ((x as f32 + 0.5) * 0.5 - 0.5);
            assert!((up.at(9, x) - want).abs() < 1e-3);
        }
    }

    #[test]
    fn a_blob_is_found_where_it_is() {
        // one Gaussian blob of sd 4 px at a non-integer place: a feature within 0.25 px of it, of size near 2 x 4 px
        let (w, h) = (160usize, 120usize);
        let (cx, cy, sg) = (70.3f64, 52.6f64, 4.0f64);
        let px: Vec<u8> = (0..w * h)
            .map(|i| {
                let (x, y) = ((i % w) as f64, (i / w) as f64);
                (60.0 + 150.0 * (-((x - cx).powi(2) + (y - cy).powi(2)) / (2.0 * sg * sg)).exp()).round() as u8
            })
            .collect();
        let f = extract(&px, w, h, &SiftOpts::default());
        assert!(!f.kp.is_empty());
        let best = f.kp.iter().min_by(|a, b| {
            let da = (f64::from(a.x) - cx).hypot(f64::from(a.y) - cy);
            let db = (f64::from(b.x) - cx).hypot(f64::from(b.y) - cy);
            da.partial_cmp(&db).unwrap()
        });
        let b = best.unwrap();
        let d = (f64::from(b.x) - cx).hypot(f64::from(b.y) - cy);
        assert!(d < 0.25, "nearest feature {} px from the blob", d);
        assert!(b.size > 5.5 && b.size < 11.5, "size {}", b.size);
    }

    fn nearest(a: &[f32], b: &Feats) -> (usize, f32) {
        let mut best = (0, f32::MAX);
        for j in 0..b.kp.len() {
            let d: f32 = a.iter().zip(&b.desc[j * DESC..(j + 1) * DESC]).map(|(x, y)| (x - y) * (x - y)).sum();
            if d < best.1 {
                best = (j, d);
            }
        }
        best
    }

    #[test]
    fn features_of_a_texture() {
        let (w, h) = (320usize, 240usize);
        let px = test_image(w, h, 7, 900);
        let op = SiftOpts::default();
        let f = extract(&px, w, h, &op);
        assert!(f.kp.len() >= 300 && f.kp.len() <= op.cap, "{} features", f.kp.len());
        assert!(!f.dark);
        assert_eq!(f.desc.len(), f.kp.len() * DESC);
        for i in 0..f.kp.len() {
            let n: f32 = f.desc[i * DESC..(i + 1) * DESC].iter().map(|v| v * v).sum();
            assert!((n - 1.0).abs() < 1e-3, "descriptor norm {}", n);
            let k = &f.kp[i];
            assert!(k.x > 0.0 && k.y > 0.0 && k.x < w as f32 && k.y < h as f32 && k.size > 1.0);
        }
        // the strongest first
        assert!(f.kp.windows(2).all(|p| p[0].response >= p[1].response));
        // spread: every quarter of the image has some
        for q in 0..4 {
            let n = f.kp.iter().filter(|k| ((k.x >= w as f32 / 2.0) as usize) + 2 * ((k.y >= h as f32 / 2.0) as usize) == q).count();
            assert!(n > f.kp.len() / 16, "quarter {} has {} of {}", q, n, f.kp.len());
        }
        // the same image again: the same features (determinism)
        let g = extract(&px, w, h, &op);
        assert_eq!(f.kp.len(), g.kp.len());
        assert!(f.desc == g.desc);
    }

    #[test]
    fn a_shifted_image_matches() {
        // the texture cut at two offsets (8, 4 pixels apart: whole pixels in the first four octaves): the features of the common part are found again at
        // the shifted place with nearly the same descriptor
        let (w, h) = (300usize, 220usize);
        let big = test_image(w + 16, h + 16, 11, 1100);
        let cut = |ox: usize, oy: usize| -> Vec<u8> { (0..w * h).map(|i| big[(i / w + oy) * (w + 16) + i % w + ox]).collect() };
        let (a, b) = (extract(&cut(0, 0), w, h, &SiftOpts::default()), extract(&cut(8, 4), w, h, &SiftOpts::default()));
        let (mut tried, mut good) = (0, 0);
        for i in 0..a.kp.len() {
            let k = &a.kp[i];
            if k.x < 30.0 || k.y < 30.0 || k.x > w as f32 - 30.0 || k.y > h as f32 - 30.0 || k.size > 12.0 {
                continue;
            }
            tried += 1;
            let (j, d) = nearest(&a.desc[i * DESC..(i + 1) * DESC], &b);
            let q = &b.kp[j];
            if d < 0.1 && (q.x + 8.0 - k.x).abs() < 0.3 && (q.y + 4.0 - k.y).abs() < 0.3 {
                good += 1;
            }
        }
        assert!(tried > 100 && good * 10 >= tried * 7, "{} of {} found again", good, tried);
    }

    #[test]
    fn a_turned_image_matches() {
        // the texture turned by a quarter turn: the same features at the turned places, descriptors nearly equal
        // (orientation and descriptor turn with the image)
        let n = 240usize;
        let px = test_image(n, n, 5, 800);
        // (x, y) -> (n - 1 - y, x)
        let mut tr = vec![0u8; n * n];
        for y in 0..n {
            for x in 0..n {
                tr[x * n + (n - 1 - y)] = px[y * n + x];
            }
        }
        let (a, b) = (extract(&px, n, n, &SiftOpts::default()), extract(&tr, n, n, &SiftOpts::default()));
        let (mut tried, mut good) = (0, 0);
        for i in 0..a.kp.len() {
            let k = &a.kp[i];
            if k.x < 30.0 || k.y < 30.0 || k.x > n as f32 - 30.0 || k.y > n as f32 - 30.0 || k.size > 12.0 {
                continue;
            }
            tried += 1;
            let (j, d) = nearest(&a.desc[i * DESC..(i + 1) * DESC], &b);
            let q = &b.kp[j];
            if d < 0.15 && (q.x - (n as f32 - 1.0 - k.y)).abs() < 0.4 && (q.y - k.x).abs() < 0.4 {
                good += 1;
            }
        }
        assert!(tried > 80 && good * 10 >= tried * 6, "{} of {} found again", good, tried);
    }

    #[test]
    fn a_dark_image_takes_the_low_threshold() {
        let (w, h) = (200usize, 160usize);
        let px: Vec<u8> = test_image(w, h, 3, 500).iter().map(|v| v / 12).collect();
        let f = extract(&px, w, h, &SiftOpts::default());
        assert!(f.dark);
        let g = extract(&px, w, h, &SiftOpts { contrast_dark: 0.025, ..Default::default() });
        assert!(f.n_ext > g.n_ext, "{} extrema with the low threshold, {} without", f.n_ext, g.n_ext);
    }

    // ---- the faster forms against the extractor as first written (sift_ref.rs), bit for bit

    fn noise(n: usize, seed: u64, levels: f32) -> Vec<f32> {
        let mut s = seed.wrapping_mul(0x9E37_79B9_7F4A_7C15) | 1;
        (0..n)
            .map(|_| {
                s ^= s << 13;
                s ^= s >> 7;
                s ^= s << 17;
                let v = ((s >> 40) as f32 / (1u64 << 24) as f32 - 0.5) * 300.0;
                if levels > 0.0 {
                    (v / levels).round() * levels
                } else {
                    v
                }
            })
            .collect()
    }
    fn bits(v: &[f32]) -> Vec<u32> {
        v.iter().map(|x| x.to_bits()).collect()
    }
    /// every kept buffer is filled with NaN: a user that read one before writing it would show
    fn spoil_the_kept_buffers() {
        for v in POOL.lock().unwrap().iter_mut() {
            v.fill(f32::NAN);
        }
    }
    fn same_feats(a: &Feats, b: &Feats, what: &str) {
        assert_eq!(a.kp.len(), b.kp.len(), "{what}: number of features");
        assert_eq!((a.dark, a.n_ext), (b.dark, b.n_ext), "{what}");
        for (i, (p, q)) in a.kp.iter().zip(&b.kp).enumerate() {
            let f = |k: &Kp| ([k.x.to_bits(), k.y.to_bits(), k.size.to_bits(), k.angle.to_bits(), k.response.to_bits()], k.octave, k.layer);
            assert_eq!(f(p), f(q), "{what}: feature {i}");
        }
        assert!(bits(&a.desc) == bits(&b.desc), "{what}: descriptors");
    }

    #[test]
    fn the_blur_is_the_first_one_bit_for_bit() {
        // sizes below and above the widths of the vector steps (8, 64) and of a tile, kernels of 5 to 73 entries, with
        // and without the vector forms
        for (w, h) in [(1usize, 1usize), (3, 2), (9, 7), (67, 33), (131, 70), (320, 241), (641, 97)] {
            let src = noise(w * h, (w * 31 + h) as u64, 0.0);
            for sigma in [0.6f32, 1.226_273_5, 1.249, 1.6, 2.015_9, 3.09, 9.0] {
                let want = crate::sift_ref::blur(&crate::sift_ref::Img { w, h, d: src.clone() }, sigma);
                for simd in [false, true] {
                    spoil_the_kept_buffers();
                    let got = blur_with(&Img { w, h, d: src.clone() }, sigma, simd);
                    assert!(bits(&got.d) == bits(&want.d), "{w} x {h}, sigma {sigma}, vector form {simd}");
                }
            }
        }
    }

    #[test]
    fn the_columns_of_a_descriptor_row_are_those_of_the_test() {
        // `bin_cols` against the test of every column, for slopes of both signs, zero, tiny and large
        let mut s = 99u64;
        let mut rnd = move || {
            s ^= s << 13;
            s ^= s >> 7;
            s ^= s << 17;
            (s >> 11) as f32 / (1u64 << 53) as f32
        };
        let (mut some, mut none) = (0, 0);
        for round in 0..20000 {
            let a = match round % 8 {
                0 => 0.0,
                1 => 1e-9 * (rnd() - 0.5),
                2 => -0.0,
                3 => 30.0 * (rnd() - 0.5),
                _ => 0.6 * (rnd() - 0.5),
            };
            let (t, h) = (8.0 * (rnd() - 0.5), 1.5f32);
            let jmax = (40.0 * rnd()) as i64;
            let jmin = -(40.0 * rnd()) as i64;
            let f = |j: i64| (j as f32 * a + t) + h;
            let want: Vec<i64> = (jmin..=jmax).filter(|j| f(*j) > -1.0 && f(*j) < 4.0).collect();
            let (j0, j1) = bin_cols(a, t, h, -1.0, 4.0, jmin, jmax);
            let got: Vec<i64> = (j0..=j1).collect();
            assert_eq!(got, want, "slope {a}, shift {t}, columns {jmin} ..= {jmax}");
            if want.is_empty() {
                none += 1;
            } else {
                some += 1;
            }
        }
        assert!(some > 3000 && none > 3000, "{some} rows with columns, {none} without");
    }

    #[test]
    fn the_extrema_of_a_row_are_the_first_ones() {
        // values on a coarse grid, so that equal neighbours (which count as extrema) are frequent; widths that are
        // and are not multiples of eight
        for ow in [32usize, 33, 37, 40, 45, 100, 163] {
            let oh = 12;
            let im: Vec<Img> = (0..3).map(|q| Img { w: ow, h: oh, d: noise(ow * oh, (ow * 7 + q) as u64, 30.0) }).collect();
            let (mut cm, mut cn) = (vec![0f32; ow], vec![0f32; ow]);
            let mut n = 0;
            for thr in [0.0f32, 20.0, 100.0] {
                for r in 1..oh - 1 {
                    let (mut a, mut b) = (Vec::new(), Vec::new());
                    let rows = [im[1].row(r - 1), im[1].row(r), im[1].row(r + 1), im[0].row(r - 1), im[0].row(r), im[0].row(r + 1), im[2].row(r - 1), im[2].row(r), im[2].row(r + 1)];
                    ext_cols(&rows, thr, &mut cm, &mut cn, &mut a, false);
                    ext_cols(&rows, thr, &mut cm, &mut cn, &mut b, true);
                    assert_eq!(a, b, "width {ow}, row {r}, threshold {thr}");
                    n += a.len();
                }
            }
            assert!(n > 20, "width {ow}: {n} extrema in the test");
        }
    }

    #[test]
    fn the_features_are_the_first_ones_bit_for_bit() {
        let op = SiftOpts::default();
        let dark: Vec<u8> = test_image(200, 160, 3, 500).iter().map(|v| v / 12).collect();
        let cases: Vec<(usize, usize, Vec<u8>)> = vec![
            (320, 240, test_image(320, 240, 7, 900)),
            (640, 480, test_image(640, 480, 21, 3500)),
            (203, 157, test_image(203, 157, 9, 600)),
            (200, 160, dark),
            (37, 29, test_image(37, 29, 2, 40)),
        ];
        for (w, h, px) in &cases {
            let want = crate::sift_ref::extract(px, *w, *h, &op);
            assert!(*w < 100 || want.kp.len() > 100, "{w} x {h}: {} features in the test", want.kp.len());
            for simd in [false, true] {
                spoil_the_kept_buffers();
                let got = extract_with(px, *w, *h, &op, simd);
                same_feats(&got, &want, &format!("{w} x {h}, vector forms {simd}"));
            }
            // other options: more layers, no cap in reach
            let op2 = SiftOpts { n_layers: 4, nfeatures: 300, ..op };
            same_feats(&extract(px, *w, *h, &op2), &crate::sift_ref::extract(px, *w, *h, &op2), "four layers");
        }
    }

    #[test]
    fn without_the_doubled_image() {
        // the blob of sd 4 px is found at its place and size from the image itself too; fewer features of a texture
        let (w, h) = (160usize, 120usize);
        let (cx, cy, sg) = (70.3f64, 52.6f64, 4.0f64);
        let px: Vec<u8> = (0..w * h)
            .map(|i| {
                let (x, y) = ((i % w) as f64, (i / w) as f64);
                (60.0 + 150.0 * (-((x - cx).powi(2) + (y - cy).powi(2)) / (2.0 * sg * sg)).exp()).round() as u8
            })
            .collect();
        let op = SiftOpts { upsample: false, ..Default::default() };
        let f = extract(&px, w, h, &op);
        let d = f.kp.iter().map(|k| ((f64::from(k.x) - cx).hypot(f64::from(k.y) - cy), k.size)).min_by(|a, b| a.0.partial_cmp(&b.0).unwrap()).expect("no feature");
        assert!(d.0 < 0.4 && d.1 > 5.5 && d.1 < 11.5, "nearest feature {} px from the blob, size {}", d.0, d.1);
        let tx = test_image(320, 240, 7, 900);
        let (a, b) = (extract(&tx, 320, 240, &SiftOpts::default()), extract(&tx, 320, 240, &op));
        assert!(b.kp.len() > 50 && b.kp.len() < a.kp.len(), "{} features without, {} with the doubled image", b.kp.len(), a.kp.len());
        assert!(b.kp.iter().all(|k| k.x > 0.0 && k.y > 0.0 && k.x < 320.0 && k.y < 240.0));
    }

    /// (cargo test --release -p srif-sift -- --ignored --nocapture timing) the time of an image of the cameras' size,
    /// first form and this one
    #[test]
    #[ignore]
    fn timing_of_an_extraction() {
        let (w, h) = (640usize, 480usize);
        let px = test_image(w, h, 21, 3500);
        let op = SiftOpts::default();
        crate::prof::enable();
        for round in 0..3 {
            let t = std::time::Instant::now();
            let a = crate::sift_ref::extract(&px, w, h, &op);
            let ta = t.elapsed().as_secs_f64() * 1e3;
            let t = std::time::Instant::now();
            let n = 5;
            let mut b = Feats::default();
            for _ in 0..n {
                b = extract(&px, w, h, &op);
            }
            let tb = t.elapsed().as_secs_f64() * 1e3 / n as f64;
            println!("round {round}: {} features; first form {ta:.2} ms, this one {tb:.2} ms", b.kp.len());
            same_feats(&b, &a, "timing");
        }
        for (name, s, n) in crate::prof::totals() {
            println!("  {name:36} {:8.3} ms per call ({n} calls)", s * 1e3 / n as f64);
        }
    }
}
