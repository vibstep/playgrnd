//! Pyramidal Lucas-Kanade, one point at a time, with the arithmetic of cv::calcOpticalFlowPyrLK (window sampled
//! with 14-bit bilinear weights, 16-bit Scharr derivatives, float 2x2 solve, the same termination and status rules).
//! The sums over the window are exact integers here (OpenCV accumulates them in single precision), so the results
//! agree to rounding, not bit for bit. The two loops over the window have an AVX2 version (16 pixels at a time,
//! the same integers).
use crate::img::{Level, Pyr};

#[derive(Clone, Copy)]
pub struct LkParams {
    pub win: usize,
    pub max_iter: usize,
    pub eps: f32, // step length (px) below which the iteration stops
    pub min_eig: f32,
}

impl LkParams {
    /// winSize (21, 21), criteria (EPS | COUNT, 30, 0.01), minEigThreshold 1e-4: the settings of the Python tracker.
    pub fn default21() -> LkParams {
        LkParams { win: 21, max_iter: 30, eps: 0.01, min_eig: 1e-4 }
    }
}

const W_BITS: i32 = 14;
pub const MAXWIN: usize = 31;
const PATCH: usize = MAXWIN * MAXWIN + 16;

/// The window of a point in its image: grey values (x32) and derivatives, as the search compares them.
pub struct Patch {
    iw: [i16; PATCH],
    dx: [i16; PATCH],
    dy: [i16; PATCH],
}

impl Patch {
    pub fn new() -> Patch {
        Patch { iw: [0; PATCH], dx: [0; PATCH], dy: [0; PATCH] }
    }
}

#[inline]
fn weights(a: f32, b: f32) -> [i32; 4] {
    let s = (1i32 << W_BITS) as f32;
    let w00 = ((1.0 - a) * (1.0 - b) * s).round_ties_even() as i32;
    let w01 = (a * (1.0 - b) * s).round_ties_even() as i32;
    let w10 = ((1.0 - a) * b * s).round_ties_even() as i32;
    [w00, w01, w10, (1 << W_BITS) - w00 - w01 - w10]
}

/// Columns x0.. of the window of level `l` at integer offset (ix, iy): values and derivatives into `pt`, returns
/// the sums of dx*dx, dx*dy, dy*dy.
#[inline(always)]
fn template_cols(l: &Level, ix: i32, iy: i32, w: &[i32; 4], win: usize, x0: usize, pt: &mut Patch) -> [i64; 3] {
    let [iw00, iw01, iw10, iw11] = *w;
    let (mut a11, mut a12, mut a22) = (0i64, 0i64, 0i64);
    let b = l.b as i32;
    let s = l.stride;
    for y in 0..win {
        let o = ((y as i32 + iy + b) as usize) * s + (ix + b) as usize;
        let r0 = &l.img[o..o + win + 1];
        let r1 = &l.img[o + s..o + s + win + 1];
        let (x0r, x1r) = (&l.dx[o..o + win + 1], &l.dx[o + s..o + s + win + 1]);
        let (y0r, y1r) = (&l.dy[o..o + win + 1], &l.dy[o + s..o + s + win + 1]);
        let (mut s11, mut s12, mut s22) = (0i32, 0i32, 0i32);
        for x in x0..win {
            let iv = (r0[x] as i32 * iw00 + r0[x + 1] as i32 * iw01 + r1[x] as i32 * iw10 + r1[x + 1] as i32 * iw11 + (1 << 8)) >> 9;
            let gx = (x0r[x] as i32 * iw00 + x0r[x + 1] as i32 * iw01 + x1r[x] as i32 * iw10 + x1r[x + 1] as i32 * iw11 + (1 << 13)) >> 14;
            let gy = (y0r[x] as i32 * iw00 + y0r[x + 1] as i32 * iw01 + y1r[x] as i32 * iw10 + y1r[x + 1] as i32 * iw11 + (1 << 13)) >> 14;
            pt.iw[y * win + x] = iv as i16;
            pt.dx[y * win + x] = gx as i16;
            pt.dy[y * win + x] = gy as i16;
            s11 += gx * gx;
            s12 += gx * gy;
            s22 += gy * gy;
        }
        a11 += s11 as i64;
        a12 += s12 as i64;
        a22 += s22 as i64;
    }
    [a11, a12, a22]
}

/// Columns x0.. : sums of (J - I) * dx and (J - I) * dy over the window of level `l` at offset (ix, iy).
#[inline(always)]
fn mismatch_cols(l: &Level, ix: i32, iy: i32, w: &[i32; 4], win: usize, x0: usize, pt: &Patch) -> [i64; 2] {
    let [jw00, jw01, jw10, jw11] = *w;
    let (mut b1, mut b2) = (0i64, 0i64);
    let b = l.b as i32;
    let s = l.stride;
    for y in 0..win {
        let o = ((y as i32 + iy + b) as usize) * s + (ix + b) as usize;
        let r0 = &l.img[o..o + win + 1];
        let r1 = &l.img[o + s..o + s + win + 1];
        let (mut s1, mut s2) = (0i32, 0i32);
        for x in x0..win {
            let diff = ((r0[x] as i32 * jw00 + r0[x + 1] as i32 * jw01 + r1[x] as i32 * jw10 + r1[x + 1] as i32 * jw11 + (1 << 8)) >> 9) - pt.iw[y * win + x] as i32;
            s1 += diff * pt.dx[y * win + x] as i32;
            s2 += diff * pt.dy[y * win + x] as i32;
        }
        b1 += s1 as i64;
        b2 += s2 as i64;
    }
    [b1, b2]
}

#[cfg(target_arch = "x86_64")]
mod avx {
    use super::*;
    use std::arch::x86_64::*;

    #[inline]
    #[target_feature(enable = "avx2")]
    unsafe fn wpair(a: i32, b: i32) -> __m256i {
        _mm256_set1_epi32(((b & 0xffff) << 16) | (a & 0xffff))
    }

    /// 16 grey values: (v00 w00 + v01 w01 + v10 w10 + v11 w11 + 256) >> 9
    #[inline]
    #[target_feature(enable = "avx2")]
    unsafe fn interp_u8(r0: *const u8, r1: *const u8, w0: __m256i, w1: __m256i) -> __m256i {
        let v00 = _mm256_cvtepu8_epi16(_mm_loadu_si128(r0 as *const __m128i));
        let v01 = _mm256_cvtepu8_epi16(_mm_loadu_si128(r0.add(1) as *const __m128i));
        let v10 = _mm256_cvtepu8_epi16(_mm_loadu_si128(r1 as *const __m128i));
        let v11 = _mm256_cvtepu8_epi16(_mm_loadu_si128(r1.add(1) as *const __m128i));
        let lo = _mm256_add_epi32(_mm256_madd_epi16(_mm256_unpacklo_epi16(v00, v01), w0), _mm256_madd_epi16(_mm256_unpacklo_epi16(v10, v11), w1));
        let hi = _mm256_add_epi32(_mm256_madd_epi16(_mm256_unpackhi_epi16(v00, v01), w0), _mm256_madd_epi16(_mm256_unpackhi_epi16(v10, v11), w1));
        let rnd = _mm256_set1_epi32(1 << 8);
        _mm256_packs_epi32(_mm256_srai_epi32(_mm256_add_epi32(lo, rnd), 9), _mm256_srai_epi32(_mm256_add_epi32(hi, rnd), 9))
    }

    /// 16 derivative values: (... + 8192) >> 14
    #[inline]
    #[target_feature(enable = "avx2")]
    unsafe fn interp_i16(r0: *const i16, r1: *const i16, w0: __m256i, w1: __m256i) -> __m256i {
        let v00 = _mm256_loadu_si256(r0 as *const __m256i);
        let v01 = _mm256_loadu_si256(r0.add(1) as *const __m256i);
        let v10 = _mm256_loadu_si256(r1 as *const __m256i);
        let v11 = _mm256_loadu_si256(r1.add(1) as *const __m256i);
        let lo = _mm256_add_epi32(_mm256_madd_epi16(_mm256_unpacklo_epi16(v00, v01), w0), _mm256_madd_epi16(_mm256_unpacklo_epi16(v10, v11), w1));
        let hi = _mm256_add_epi32(_mm256_madd_epi16(_mm256_unpackhi_epi16(v00, v01), w0), _mm256_madd_epi16(_mm256_unpackhi_epi16(v10, v11), w1));
        let rnd = _mm256_set1_epi32(1 << 13);
        _mm256_packs_epi32(_mm256_srai_epi32(_mm256_add_epi32(lo, rnd), 14), _mm256_srai_epi32(_mm256_add_epi32(hi, rnd), 14))
    }

    #[inline]
    #[target_feature(enable = "avx2")]
    unsafe fn hsum(v: __m256i) -> i64 {
        let mut a = [0i32; 8];
        _mm256_storeu_si256(a.as_mut_ptr() as *mut __m256i, v);
        a.iter().map(|&x| x as i64).sum()
    }

    /// lanes of the second vector of a row (columns win - 16 .. win) that the first one (columns 0 .. 16) has not
    /// covered
    #[inline]
    #[target_feature(enable = "avx2")]
    unsafe fn tail_mask(win: usize) -> __m256i {
        let mut m = [0i16; 16];
        for (j, v) in m.iter_mut().enumerate() {
            if win - 16 + j >= 16 {
                *v = -1;
            }
        }
        _mm256_loadu_si256(m.as_ptr() as *const __m256i)
    }

    /// `template_cols` for a window of 16 to 31 columns, 16 at a time (the second lot overlaps the first; the
    /// overlap is stored twice and summed once). Lane sums stay below 2^31: 31 rows x 2 products of at most 4080^2.
    #[target_feature(enable = "avx2")]
    pub unsafe fn template(l: &Level, ix: i32, iy: i32, w: &[i32; 4], win: usize, pt: &mut Patch) -> [i64; 3] {
        let (w0, w1) = (wpair(w[0], w[1]), wpair(w[2], w[3]));
        let b = l.b as i32;
        let s = l.stride;
        let mask = tail_mask(win);
        let t = win - 16;
        let (mut a11, mut a12, mut a22) = (_mm256_setzero_si256(), _mm256_setzero_si256(), _mm256_setzero_si256());
        for y in 0..win {
            let o = ((y as i32 + iy + b) as usize) * s + (ix + b) as usize;
            assert!(o + s + win + 1 <= l.img.len());
            for (c, first) in [(0usize, true), (t, false)] {
                if !first && t == 0 {
                    break;
                }
                let iv = interp_u8(l.img.as_ptr().add(o + c), l.img.as_ptr().add(o + s + c), w0, w1);
                let gx = interp_i16(l.dx.as_ptr().add(o + c), l.dx.as_ptr().add(o + s + c), w0, w1);
                let gy = interp_i16(l.dy.as_ptr().add(o + c), l.dy.as_ptr().add(o + s + c), w0, w1);
                _mm256_storeu_si256(pt.iw.as_mut_ptr().add(y * win + c) as *mut __m256i, iv);
                _mm256_storeu_si256(pt.dx.as_mut_ptr().add(y * win + c) as *mut __m256i, gx);
                _mm256_storeu_si256(pt.dy.as_mut_ptr().add(y * win + c) as *mut __m256i, gy);
                let (mx, my) = if first { (gx, gy) } else { (_mm256_and_si256(gx, mask), _mm256_and_si256(gy, mask)) };
                a11 = _mm256_add_epi32(a11, _mm256_madd_epi16(mx, gx));
                a12 = _mm256_add_epi32(a12, _mm256_madd_epi16(mx, gy));
                a22 = _mm256_add_epi32(a22, _mm256_madd_epi16(my, gy));
            }
        }
        [hsum(a11), hsum(a12), hsum(a22)]
    }

    /// `mismatch_cols` likewise (31 rows x 2 products of at most 8160 x 4080 are just above 2^31: the sums are
    /// widened every 16 rows).
    #[target_feature(enable = "avx2")]
    pub unsafe fn mismatch(l: &Level, ix: i32, iy: i32, w: &[i32; 4], win: usize, pt: &Patch) -> [i64; 2] {
        let (w0, w1) = (wpair(w[0], w[1]), wpair(w[2], w[3]));
        let b = l.b as i32;
        let s = l.stride;
        let mask = tail_mask(win);
        let t = win - 16;
        let (mut b1, mut b2) = (_mm256_setzero_si256(), _mm256_setzero_si256());
        let (mut t1, mut t2) = (0i64, 0i64);
        for y in 0..win {
            let o = ((y as i32 + iy + b) as usize) * s + (ix + b) as usize;
            assert!(o + s + win + 1 <= l.img.len());
            for (c, first) in [(0usize, true), (t, false)] {
                if !first && t == 0 {
                    break;
                }
                let jv = interp_u8(l.img.as_ptr().add(o + c), l.img.as_ptr().add(o + s + c), w0, w1);
                let mut diff = _mm256_sub_epi16(jv, _mm256_loadu_si256(pt.iw.as_ptr().add(y * win + c) as *const __m256i));
                if !first {
                    diff = _mm256_and_si256(diff, mask);
                }
                b1 = _mm256_add_epi32(b1, _mm256_madd_epi16(diff, _mm256_loadu_si256(pt.dx.as_ptr().add(y * win + c) as *const __m256i)));
                b2 = _mm256_add_epi32(b2, _mm256_madd_epi16(diff, _mm256_loadu_si256(pt.dy.as_ptr().add(y * win + c) as *const __m256i)));
            }
            if y % 16 == 15 {
                t1 += hsum(b1);
                t2 += hsum(b2);
                b1 = _mm256_setzero_si256();
                b2 = _mm256_setzero_si256();
            }
        }
        [t1 + hsum(b1), t2 + hsum(b2)]
    }
}

#[inline]
fn template(l: &Level, ix: i32, iy: i32, w: &[i32; 4], win: usize, pt: &mut Patch, simd: bool) -> [i64; 3] {
    #[cfg(target_arch = "x86_64")]
    {
        if simd && win >= 16 {
            return unsafe { avx::template(l, ix, iy, w, win, pt) };
        }
    }
    let _ = simd;
    template_cols(l, ix, iy, w, win, 0, pt)
}

#[inline]
fn mismatch(l: &Level, ix: i32, iy: i32, w: &[i32; 4], win: usize, pt: &Patch, simd: bool) -> [i64; 2] {
    #[cfg(target_arch = "x86_64")]
    {
        if simd && win >= 16 {
            return unsafe { avx::mismatch(l, ix, iy, w, win, pt) };
        }
    }
    let _ = simd;
    mismatch_cols(l, ix, iy, w, win, 0, pt)
}

pub fn have_simd() -> bool {
    #[cfg(target_arch = "x86_64")]
    {
        return is_x86_feature_detected!("avx2");
    }
    #[allow(unreachable_code)]
    false
}

/// Tracks the point `p` of `prev` into `next`. `init`: start of the search in `next` (OPTFLOW_USE_INITIAL_FLOW),
/// otherwise the search starts at `p`. `prev` must have derivatives. Returns the place and OpenCV's status.
pub fn lk_point(prev: &Pyr, next: &Pyr, p: [f32; 2], init: Option<[f32; 2]>, prm: &LkParams) -> ([f32; 2], bool) {
    lk_point_with(prev, next, p, init, prm, have_simd())
}

/// `lk_point` with the choice of the plain or the AVX2 loops (they give the same result; the tests compare them).
pub fn lk_point_with(prev: &Pyr, next: &Pyr, p: [f32; 2], init: Option<[f32; 2]>, prm: &LkParams, simd: bool) -> ([f32; 2], bool) {
    let win = prm.win;
    assert!(win <= MAXWIN && prev.lv[0].b >= win && next.lv[0].b >= win && !prev.lv[0].dx.is_empty());
    let nlev = prev.lv.len().min(next.lv.len());
    let half = (win as f32 - 1.0) * 0.5;
    let eps2 = prm.eps * prm.eps;
    let mut status = true;
    let mut np = [0f32; 2];
    let mut pt = Patch::new();
    for level in (0..nlev).rev() {
        let li = &prev.lv[level];
        let lj = &next.lv[level];
        let sc = (1.0f64 / (1u32 << level) as f64) as f32;
        let mut pp = [p[0] * sc, p[1] * sc];
        if level == nlev - 1 {
            np = match init {
                Some(q) => [q[0] * sc, q[1] * sc],
                None => pp,
            };
        } else {
            np = [np[0] * 2.0, np[1] * 2.0];
        }
        pp[0] -= half;
        pp[1] -= half;
        let ipx = pp[0].floor() as i32;
        let ipy = pp[1].floor() as i32;
        if ipx < -(win as i32) || ipx >= li.w as i32 || ipy < -(win as i32) || ipy >= li.h as i32 {
            if level == 0 {
                status = false;
            }
            continue;
        }
        let wi = weights(pp[0] - ipx as f32, pp[1] - ipy as f32);
        let a = template(li, ipx, ipy, &wi, win, &mut pt, simd);
        const FLT_SCALE: f32 = 1.0 / (1u32 << 20) as f32;
        let a11 = a[0] as f32 * FLT_SCALE;
        let a12 = a[1] as f32 * FLT_SCALE;
        let a22 = a[2] as f32 * FLT_SCALE;
        let d = a11 * a22 - a12 * a12;
        let min_eig = (a22 + a11 - ((a11 - a22) * (a11 - a22) + 4.0 * a12 * a12).sqrt()) / (2 * win * win) as f32;
        if min_eig < prm.min_eig || d < f32::EPSILON {
            if level == 0 {
                status = false;
            }
            continue;
        }
        let d = 1.0 / d;
        let mut nx = np[0] - half;
        let mut ny = np[1] - half;
        let mut prev_delta = [0f32; 2];
        for j in 0..prm.max_iter {
            let inx = nx.floor() as i32;
            let iny = ny.floor() as i32;
            if inx < -(win as i32) || inx >= lj.w as i32 || iny < -(win as i32) || iny >= lj.h as i32 {
                if level == 0 {
                    status = false;
                }
                break;
            }
            let wj = weights(nx - inx as f32, ny - iny as f32);
            let b = mismatch(lj, inx, iny, &wj, win, &pt, simd);
            let b1 = b[0] as f32 * FLT_SCALE;
            let b2 = b[1] as f32 * FLT_SCALE;
            let delta = [(a12 * b2 - a22 * b1) * d, (a12 * b1 - a11 * b2) * d];
            nx += delta[0];
            ny += delta[1];
            np = [nx + half, ny + half];
            if (delta[0] as f64 * delta[0] as f64 + delta[1] as f64 * delta[1] as f64) <= eps2 as f64 {
                break;
            }
            if j > 0 && (delta[0] + prev_delta[0]).abs() < 0.01 && (delta[1] + prev_delta[1]).abs() < 0.01 {
                np[0] -= delta[0] * 0.5;
                np[1] -= delta[1] * 0.5;
                break;
            }
            prev_delta = delta;
        }
        if status && level == 0 {
            // (OpenCV computes the residual here; a point whose window has left the image fails)
            let ix = (np[0] - half).floor() as i32;
            let iy = (np[1] - half).floor() as i32;
            if ix < -(win as i32) || ix >= lj.w as i32 || iy < -(win as i32) || iy >= lj.h as i32 {
                status = false;
            }
        }
    }
    (np, status)
}
