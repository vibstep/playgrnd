//! Matches between the features of two images: the descriptor rule, then a two-view consensus on the rays.
//!
//!   descriptor rule   for every feature of the older image a its nearest feature of b (squared distance of the
//!                     root-SIFT vectors); kept when it is under `ratio`^2 (0.78) of the second nearest, under
//!                     `max_dist`^2 (0.7), and a is in turn the nearest of that feature of b (mutual). Nothing with
//!                     fewer than `min_feat` (15) features in either image or fewer than `min_raw` (12) such matches.
//!   consensus         an essential matrix on the two images only (no pose): random samples of `solver` 5 matches (at
//!                     most `iters` 200, ended early at confidence `prob` 0.999; the first samples among the matches
//!                     of smallest descriptor distance), every essential matrix through the five (five.rs), inliers
//!                     by the Sampson distance under `thr` (0.004 in normalized image coordinates); every new best sample is refitted on its inliers while that gains inliers,
//!                     each match weighted by the inverse of its squared gradient (so the fit is that of the
//!                     squared Sampson distances: the threshold is about a pixel, and the plain linear fit is
//!                     biased). Accepted with at least `min_inl` (15) inliers, `min_inl_loop` (22) for a revisit.
//!
//! Samples, solver, threshold and confidence are the reference tracker's (a five-point solver inside 200 samples);
//! the refit and the order of the samples are added. `solver` 8: samples of eight matches and the linear solution on
//! normalized points, projected onto the essential matrices (at most 2000 samples: a sample is clean with the eighth
//! power of the share of inliers instead of the fifth). It is not determined when the matched points lie on one
//! plane, and finds fewer of the pairs with few matches. The random numbers come from a generator seeded with the
//! two image numbers, so a pair gives the same matches whenever and on whatever thread it is computed.
use crate::prof::{self, Tic};
use crate::sift::DESC;

#[derive(Clone, Copy, Debug)]
pub struct MatchOpts {
    pub ratio: f32,
    pub max_dist: f32,
    pub min_feat: usize,
    pub min_raw: usize,
    pub thr: f64,
    /// matches per sample of the consensus: 5 (the essential matrices through five matches, five.rs) or 8 (the
    /// linear solution)
    pub solver: usize,
    /// samples at most; 0: 200 with five matches (the reference tracker's number), 2000 with eight
    pub iters: usize,
    pub prob: f64,
    pub min_inl: usize,
    pub min_inl_loop: usize,
}
impl Default for MatchOpts {
    fn default() -> Self {
        MatchOpts { ratio: 0.78, max_dist: 0.7, min_feat: 15, min_raw: 12, thr: 0.004, solver: 5, iters: 0, prob: 0.999, min_inl: 15, min_inl_loop: 22 }
    }
}

/// the features of an image as the tracker keeps them: pixel, size, unit ray of the pixel, descriptor (128 each)
#[derive(Clone, Debug, Default)]
pub struct ImgFeat {
    pub xy: Vec<[f32; 2]>,
    pub size: Vec<f32>,
    pub ray: Vec<[f32; 3]>,
    pub desc: Vec<f32>,
    /// the squared norms of the descriptors, made at the first matching (an image is matched against some twenty
    /// others); `desc` is not to be changed after that
    pub(crate) sq: std::sync::OnceLock<Vec<f32>>,
    /// the descriptors in panels of eight for the products (`panels`), made at the first matching
    pub(crate) pk: std::sync::OnceLock<Vec<f32>>,
}
impl ImgFeat {
    #[inline]
    pub fn n(&self) -> usize {
        self.xy.len()
    }
    /// the squared norm of every descriptor (the sum of the squares in their order)
    pub fn sq(&self) -> &[f32] {
        self.sq.get_or_init(|| self.desc.chunks_exact(DESC).map(|v| v.iter().map(|x| x * x).sum()).collect())
    }
    /// The descriptors in panels of eight with the entries of a panel side by side: entry k of descriptor 8 p + l
    /// is at [(p * 128 + k) * 8 + l]; zeros fill the last panel. (The form the products of two images read both
    /// images in; made once per image and not per pair.)
    pub(crate) fn panels(&self) -> &[f32] {
        self.pk.get_or_init(|| {
            let mut v = vec![0f32; (self.desc.len() / DESC).div_ceil(8) * DESC * 8];
            for (i, d) in self.desc.chunks_exact(DESC).enumerate() {
                let (p, l) = (i / 8, i % 8);
                for (k, x) in d.iter().enumerate() {
                    v[(p * DESC + k) * 8 + l] = *x;
                }
            }
            v
        })
    }
    /// from the extractor's features; `ray`: the unit ray of a pixel (the camera model). A feature whose ray is not
    /// finite or is `MAX_RAY_NORM` or more from the axis (|(x/z, y/z, 1)|) is left out, as the reference extractor
    /// leaves it out before any matching: out there the camera model is extrapolated.
    pub fn from_feats(f: crate::sift::Feats, ray: impl Fn(f32, f32) -> [f32; 3]) -> ImgFeat {
        let n = f.kp.len();
        let mut o = ImgFeat { xy: Vec::with_capacity(n), size: Vec::with_capacity(n), ray: Vec::with_capacity(n), desc: Vec::with_capacity(f.desc.len()), sq: Default::default(), pk: Default::default() };
        for (i, k) in f.kp.iter().enumerate() {
            let r = ray(k.x, k.y);
            if !ray_ok(&r) {
                continue;
            }
            o.xy.push([k.x, k.y]);
            o.size.push(k.size);
            o.ray.push(r);
            o.desc.extend_from_slice(&f.desc[i * DESC..(i + 1) * DESC]);
        }
        o
    }
}

/// the reference extractor's limit on a feature's ray: |(x/z, y/z, 1)| < 15 (86.2 degrees from the axis)
pub const MAX_RAY_NORM: f32 = 15.0;

/// a ray the tracker can use: finite, in front, and inside `MAX_RAY_NORM`
pub fn ray_ok(r: &[f32; 3]) -> bool {
    let n = (r[0] * r[0] + r[1] * r[1] + r[2] * r[2]).sqrt();
    n.is_finite() && r[2] > 0.0 && n < MAX_RAY_NORM * r[2]
}

/// a match: feature of the older image, feature of the newer one, squared descriptor distance
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Link {
    pub a: u16,
    pub b: u16,
    pub d: f32,
}

thread_local! {
    /// the products of a pair of images (some 3 MB) and a row of distances: kept by the thread between pairs, so
    /// that they are not allocated and zeroed for every pair (every number is written before it is read)
    static SCRATCH: std::cell::RefCell<(Vec<f32>, Vec<f32>)> = const { std::cell::RefCell::new((Vec::new(), Vec::new())) };
}

/// The smallest and the second smallest number of a list, counted with repetition (the smallest twice when it
/// occurs twice); f32::MAX where the list has none. Sixteen running pairs side by side, joined at the end: the two
/// smallest of the list are among the two smallest of every sixteenth.
fn two_smallest(d: &[f32]) -> (f32, f32) {
    const L: usize = 16;
    let (mut b, mut s) = ([f32::MAX; L], [f32::MAX; L]);
    let mut ch = d.chunks_exact(L);
    for c in &mut ch {
        for l in 0..L {
            let x = c[l];
            let m = if x > b[l] { x } else { b[l] };
            if m < s[l] {
                s[l] = m;
            }
            if x < b[l] {
                b[l] = x;
            }
        }
    }
    let (mut best, mut second) = (f32::MAX, f32::MAX);
    let mut put = |x: f32| {
        if x < best {
            second = best;
            best = x;
        } else if x < second {
            second = x;
        }
    };
    for l in 0..L {
        put(b[l]);
        put(s[l]);
    }
    for x in ch.remainder() {
        put(*x);
    }
    (best, second)
}

/// One row of the descriptor rule: the distances d[j] = ni + n2[j] - 2 g[j] of feature i of the first image to
/// the features of the second; where a distance is under the smallest so far of its column (`back_d`), that and
/// the row (`back_i`) are replaced; returns the first column of the smallest distance of the row, the smallest and
/// the second smallest. The rows of an image are given in rising order of i. (`drow`: room for the row's
/// distances.)
fn scan_row(ni: f32, n2: &[f32], g: &[f32], i: u32, drow: &mut [f32], back_d: &mut [f32], back_i: &mut [u32], simd: bool) -> (u32, f32, f32) {
    let nb = drow.len();
    assert!(n2.len() == nb && g.len() == nb && back_d.len() == nb && back_i.len() == nb);
    #[cfg(target_arch = "x86_64")]
    {
        if simd {
            // (safety: `simd` is true only on a processor with AVX2; the four lists hold nb numbers each)
            return unsafe { scan_row_avx(ni, n2, g, i, back_d, back_i) };
        }
    }
    let _ = simd;
    for ((d, r), n) in drow.iter_mut().zip(g).zip(n2) {
        *d = ni + *n - 2.0 * *r;
    }
    for ((d, bd), bi) in drow.iter().zip(back_d.iter_mut()).zip(back_i.iter_mut()) {
        if *d < *bd {
            *bd = *d;
            *bi = i;
        }
    }
    let (best, second) = two_smallest(drow);
    (drow.iter().position(|d| *d == best).unwrap_or(0) as u32, best, second)
}
/// `scan_row` eight columns at a time: the same sum, product and difference per distance, the same comparisons.
/// Per lane the smallest, the column where it was first seen (replaced only by a smaller one) and the second
/// smallest are kept, and the lanes joined at the end: the smallest of the row is the smallest of the lanes, its
/// first column the least of the columns of the lanes that hold it, and the second smallest is among the two
/// smallest of every lane (`two_smallest`). (The columns are counted in single precision: exact, a row has fewer
/// than 2^24.)
#[cfg(target_arch = "x86_64")]
#[target_feature(enable = "avx2")]
unsafe fn scan_row_avx(ni: f32, n2: &[f32], g: &[f32], i: u32, back_d: &mut [f32], back_i: &mut [u32]) -> (u32, f32, f32) {
    use std::arch::x86_64::*;
    let nb = g.len();
    let (pn, pg, pbd, pbi) = (n2.as_ptr(), g.as_ptr(), back_d.as_mut_ptr(), back_i.as_mut_ptr());
    let (nv, two, iv) = (_mm256_set1_ps(ni), _mm256_set1_ps(2.0), _mm256_set1_epi32(i as i32));
    let (mut bv, mut sv) = (_mm256_set1_ps(f32::MAX), _mm256_set1_ps(f32::MAX));
    let (mut cv, mut wv, eight) = (_mm256_setr_ps(0.0, 1.0, 2.0, 3.0, 4.0, 5.0, 6.0, 7.0), _mm256_setzero_ps(), _mm256_set1_ps(8.0));
    let mut j = 0;
    while j + 8 <= nb {
        let d = _mm256_sub_ps(_mm256_add_ps(nv, _mm256_loadu_ps(pn.add(j))), _mm256_mul_ps(two, _mm256_loadu_ps(pg.add(j))));
        // (the smaller of the two is the distance where it is under the one kept, and the row replaces the one kept
        //  there: the largest of the two, since the rows come in rising order. Written as a minimum and a maximum
        //  and not as "replace where smaller": that form is compiled to masked stores, which cost some twenty times
        //  a plain one on processors before Zen 4)
        let bd = _mm256_loadu_ps(pbd.add(j));
        let lt = _mm256_castps_si256(_mm256_cmp_ps::<_CMP_LT_OQ>(d, bd));
        _mm256_storeu_ps(pbd.add(j), _mm256_min_ps(d, bd));
        let bi = _mm256_loadu_si256(pbi.add(j) as *const __m256i);
        _mm256_storeu_si256(pbi.add(j) as *mut __m256i, _mm256_max_epu32(bi, _mm256_and_si256(lt, iv)));
        wv = _mm256_blendv_ps(wv, cv, _mm256_cmp_ps::<_CMP_LT_OQ>(d, bv));
        sv = _mm256_min_ps(sv, _mm256_max_ps(bv, d));
        bv = _mm256_min_ps(bv, d);
        cv = _mm256_add_ps(cv, eight);
        j += 8;
    }
    let (mut b8, mut s8, mut w8) = ([0f32; 8], [0f32; 8], [0f32; 8]);
    _mm256_storeu_ps(b8.as_mut_ptr(), bv);
    _mm256_storeu_ps(s8.as_mut_ptr(), sv);
    _mm256_storeu_ps(w8.as_mut_ptr(), wv);
    let (mut best, mut second, mut win) = (f32::MAX, f32::MAX, 0u32);
    for l in 0..8 {
        let (x, c) = (b8[l], w8[l] as u32);
        if x < best {
            second = best;
            best = x;
            win = c;
        } else {
            if x == best && c < win {
                win = c;
            }
            if x < second {
                second = x;
            }
        }
        if s8[l] < second {
            second = s8[l];
        }
    }
    while j < nb {
        let d = ni + *pn.add(j) - 2.0 * *pg.add(j);
        if d < *pbd.add(j) {
            *pbd.add(j) = d;
            *back_i.as_mut_ptr().add(j) = i;
        }
        if d < best {
            second = best;
            best = d;
            win = j as u32;
        } else if d < second {
            second = d;
        }
        j += 1;
    }
    (win, best, second)
}

/// The products of the eight descriptors of a panel of the first image with the eight of a panel of the second
/// (`ImgFeat::panels`): out[r * stride + c] = sum over k of a_r[k] b_c[k], one fused multiply-add per k, from zero,
/// in the order of k. That is what the matrix product of the two images (`sgemm` on a processor with FMA) computes
/// for every entry, so the numbers are the same; here they are made eight rows at a time.
#[cfg(target_arch = "x86_64")]
#[target_feature(enable = "avx2,fma")]
unsafe fn tile_fma(pa: *const f32, pb: *const f32, out: *mut f32, stride: usize) {
    use std::arch::x86_64::*;
    let z = _mm256_setzero_ps();
    let (mut c0, mut c1, mut c2, mut c3, mut c4, mut c5, mut c6, mut c7) = (z, z, z, z, z, z, z, z);
    for k in 0..DESC {
        let b = _mm256_loadu_ps(pb.add(8 * k));
        let a = pa.add(8 * k);
        c0 = _mm256_fmadd_ps(_mm256_broadcast_ss(&*a), b, c0);
        c1 = _mm256_fmadd_ps(_mm256_broadcast_ss(&*a.add(1)), b, c1);
        c2 = _mm256_fmadd_ps(_mm256_broadcast_ss(&*a.add(2)), b, c2);
        c3 = _mm256_fmadd_ps(_mm256_broadcast_ss(&*a.add(3)), b, c3);
        c4 = _mm256_fmadd_ps(_mm256_broadcast_ss(&*a.add(4)), b, c4);
        c5 = _mm256_fmadd_ps(_mm256_broadcast_ss(&*a.add(5)), b, c5);
        c6 = _mm256_fmadd_ps(_mm256_broadcast_ss(&*a.add(6)), b, c6);
        c7 = _mm256_fmadd_ps(_mm256_broadcast_ss(&*a.add(7)), b, c7);
    }
    _mm256_storeu_ps(out, c0);
    _mm256_storeu_ps(out.add(stride), c1);
    _mm256_storeu_ps(out.add(2 * stride), c2);
    _mm256_storeu_ps(out.add(3 * stride), c3);
    _mm256_storeu_ps(out.add(4 * stride), c4);
    _mm256_storeu_ps(out.add(5 * stride), c5);
    _mm256_storeu_ps(out.add(6 * stride), c6);
    _mm256_storeu_ps(out.add(7 * stride), c7);
}

/// How the descriptor rule is computed on this processor: 0 one distance at a time on the matrix product of the two
/// images; 1 (AVX2) the distances eight at a time; 2 (AVX2 and FMA) also the products made eight rows at a time and
/// used at once (`tile_fma`), so that the 2 MB of products of a pair are never written out and read back. The same
/// numbers in all three.
#[cfg(target_arch = "x86_64")]
fn mode() -> u8 {
    static M: std::sync::OnceLock<u8> = std::sync::OnceLock::new();
    *M.get_or_init(|| {
        if std::is_x86_feature_detected!("avx2") && std::is_x86_feature_detected!("fma") {
            2
        } else if std::is_x86_feature_detected!("avx2") {
            1
        } else {
            0
        }
    })
}
#[cfg(not(target_arch = "x86_64"))]
fn mode() -> u8 {
    0
}

/// the matches that pass the descriptor rule (in the order of the features of a)
pub fn raw_matches(a: &ImgFeat, b: &ImgFeat, o: &MatchOpts) -> Vec<Link> {
    raw_matches_with(a, b, o, mode())
}
fn raw_matches_with(a: &ImgFeat, b: &ImgFeat, o: &MatchOpts, mode: u8) -> Vec<Link> {
    let (na, nb) = (a.n(), b.n());
    if na.min(nb) < o.min_feat {
        return Vec::new();
    }
    let tiles = mode == 2 && cfg!(target_arch = "x86_64");
    SCRATCH.with(|scr| {
        let mut scr = scr.borrow_mut();
        let (g, drow) = &mut *scr;
        // the rows of products made at a time: all of them by one matrix product (na x nb), or the eight of a panel
        // (as wide as the panels of b)
        let (step, wd) = if tiles { (8, nb.div_ceil(8) * 8) } else { (na, nb) };
        if g.len() < step * wd {
            g.resize(step * wd, 0.0);
        }
        if drow.len() < nb {
            drow.resize(nb, 0.0);
        }
        let (g, drow) = (&mut g[..step * wd], &mut drow[..nb]);
        let (n1, n2) = (&a.sq()[..na], &b.sq()[..nb]);
        // per feature of b its nearest of a (the first of equals); per feature of a its nearest (the first of
        // equals) and second nearest of b. A row of distances at a time (`scan_row`); the distances are finite
        // (descriptors of finite numbers).
        let (mut back_d, mut back_i) = (vec![f32::MAX; nb], vec![0u32; nb]);
        let mut fwd: Vec<(u32, f32, f32)> = Vec::with_capacity(na);
        let (mut t_prod, mut t_scan) = (0u64, 0u64);
        let mut i0 = 0;
        while i0 < na {
            let rows = step.min(na - i0);
            let t0 = prof::now();
            if tiles {
                #[cfg(target_arch = "x86_64")]
                {
                    let (pa, pb) = (a.panels(), b.panels());
                    assert!(pa.len() >= (i0 + 8) * DESC && pb.len() >= wd * DESC);
                    for q in 0..wd / 8 {
                        // (safety: mode 2 only on a processor with AVX2 and FMA; panel i0 / 8 of a and panel q of b
                        //  lie inside the lists by the check above; the tile is written inside g, 8 rows of wd)
                        unsafe { tile_fma(pa.as_ptr().add(i0 * DESC), pb.as_ptr().add(q * 8 * DESC), g.as_mut_ptr().add(q * 8), wd) };
                    }
                }
            } else {
                // g = Da Db' (na x nb): one product of na x 128 by 128 x nb (written, not added to: beta 0)
                unsafe {
                    matrixmultiply::sgemm(na, DESC, nb, 1.0, a.desc.as_ptr(), DESC as isize, 1, b.desc.as_ptr(), 1, DESC as isize, 0.0, g.as_mut_ptr(), nb as isize, 1);
                }
            }
            let t1 = prof::now();
            for r in 0..rows {
                let i = i0 + r;
                fwd.push(scan_row(n1[i], n2, &g[r * wd..r * wd + nb], i as u32, drow, &mut back_d, &mut back_i, mode >= 1));
            }
            t_prod += prof::ns(t0, t1);
            t_scan += prof::ns(t1, prof::now());
            i0 += rows;
        }
        prof::add(prof::M_PROD, t_prod);
        prof::add(prof::M_SCAN, t_scan);
        let mut out = Vec::new();
        let (r2, m2) = (o.ratio * o.ratio, o.max_dist * o.max_dist);
        for (i, (win, best, second)) in fwd.iter().enumerate() {
            if *best < r2 * *second && back_i[*win as usize] == i as u32 && *best < m2 {
                out.push(Link { a: i as u16, b: *win as u16, d: *best });
            }
        }
        if out.len() < o.min_raw {
            out.clear();
        }
        out
    })
}

/// the matches of images a (older) and b: descriptor rule, then the consensus; `seed`: of the pair. Empty when
/// refused.
pub fn match_pair(a: &ImgFeat, b: &ImgFeat, revisit: bool, seed: u64, o: &MatchOpts) -> Vec<Link> {
    let _t = Tic::new(prof::M_PAIR);
    let raw = raw_matches(a, b, o);
    if raw.is_empty() {
        return raw;
    }
    let pt = |r: &[f32; 3]| [f64::from(r[0]) / f64::from(r[2]), f64::from(r[1]) / f64::from(r[2])];
    let p1: Vec<[f64; 2]> = raw.iter().map(|l| pt(&a.ray[l.a as usize])).collect();
    let p2: Vec<[f64; 2]> = raw.iter().map(|l| pt(&b.ray[l.b as usize])).collect();
    let q: Vec<f32> = raw.iter().map(|l| l.d).collect();
    let iters = if o.iters > 0 {
        o.iters
    } else if o.solver == 8 {
        2000
    } else {
        200
    };
    let mask = {
        let _t = Tic::new(prof::M_CONS);
        ransac_essential(&p1, &p2, &q, o.thr, o.solver, iters, o.prob, seed)
    };
    let out: Vec<Link> = raw.iter().zip(&mask).filter(|(_, m)| **m).map(|(l, _)| *l).collect();
    if out.len() < if revisit { o.min_inl_loop } else { o.min_inl } {
        return Vec::new();
    }
    out
}

/// the seed of a pair of images (image number = 2 x rig + camera)
pub fn pair_seed(a: u64, b: u64) -> u64 {
    (a.wrapping_mul(73_856_093) ^ b.wrapping_mul(19_349_663)) & 0x7FFF_FFFF
}

// ---- two-view geometry

use crate::five::{five_point, M3};

fn mul3(a: &M3, b: &M3) -> M3 {
    let mut c = [[0.0; 3]; 3];
    for i in 0..3 {
        for j in 0..3 {
            c[i][j] = a[i][0] * b[0][j] + a[i][1] * b[1][j] + a[i][2] * b[2][j];
        }
    }
    c
}
fn tr3(a: &M3) -> M3 {
    let mut c = [[0.0; 3]; 3];
    for i in 0..3 {
        for j in 0..3 {
            c[i][j] = a[j][i];
        }
    }
    c
}

/// eigenvalues and eigenvectors (columns of the second result) of a symmetric n x n matrix (row-major), cyclic
/// Jacobi rotations; eigenvalues in no particular order
pub(crate) fn jacobi_eig(a: &[f64], n: usize) -> (Vec<f64>, Vec<f64>) {
    let mut a = a.to_vec();
    let mut v = vec![0.0; n * n];
    for i in 0..n {
        v[i * n + i] = 1.0;
    }
    for _ in 0..60 {
        let mut off = 0.0;
        let mut diag = 0.0;
        for i in 0..n {
            diag += a[i * n + i] * a[i * n + i];
            for j in i + 1..n {
                off += a[i * n + j] * a[i * n + j];
            }
        }
        if off <= 1e-30 * diag.max(1e-300) {
            break;
        }
        for p in 0..n {
            for q in p + 1..n {
                let apq = a[p * n + q];
                if apq == 0.0 {
                    continue;
                }
                let theta = (a[q * n + q] - a[p * n + p]) / (2.0 * apq);
                let t = theta.signum() / (theta.abs() + (theta * theta + 1.0).sqrt());
                let t = if theta == 0.0 { 1.0 } else { t };
                let c = 1.0 / (t * t + 1.0).sqrt();
                let s = t * c;
                for k in 0..n {
                    let (akp, akq) = (a[k * n + p], a[k * n + q]);
                    a[k * n + p] = c * akp - s * akq;
                    a[k * n + q] = s * akp + c * akq;
                }
                for k in 0..n {
                    let (apk, aqk) = (a[p * n + k], a[q * n + k]);
                    a[p * n + k] = c * apk - s * aqk;
                    a[q * n + k] = s * apk + c * aqk;
                }
                for k in 0..n {
                    let (vkp, vkq) = (v[k * n + p], v[k * n + q]);
                    v[k * n + p] = c * vkp - s * vkq;
                    v[k * n + q] = s * vkp + c * vkq;
                }
            }
        }
    }
    ((0..n).map(|i| a[i * n + i]).collect(), v)
}

/// the nearest essential matrix (two equal singular values, the third zero) of a 3 x 3 matrix; None when it has
/// no two directions
pub(crate) fn to_essential(f: &M3) -> Option<M3> {
    let ftf = mul3(&tr3(f), f);
    let flat: Vec<f64> = ftf.iter().flat_map(|r| r.iter().cloned()).collect();
    let (ev, v) = jacobi_eig(&flat, 3);
    let mut idx = [0usize, 1, 2];
    idx.sort_by(|a, b| ev[*b].partial_cmp(&ev[*a]).unwrap_or(std::cmp::Ordering::Equal));
    if !(ev[idx[1]] > 1e-24 * ev[idx[0]].max(1e-300)) {
        return None;
    }
    let col = |k: usize| [v[idx[k]], v[3 + idx[k]], v[6 + idx[k]]];
    let (v1, v2) = (col(0), col(1));
    let mv = |x: &[f64; 3]| [f[0][0] * x[0] + f[0][1] * x[1] + f[0][2] * x[2], f[1][0] * x[0] + f[1][1] * x[1] + f[1][2] * x[2], f[2][0] * x[0] + f[2][1] * x[1] + f[2][2] * x[2]];
    let nrm = |x: [f64; 3]| {
        let n = (x[0] * x[0] + x[1] * x[1] + x[2] * x[2]).sqrt();
        [x[0] / n, x[1] / n, x[2] / n]
    };
    // u_k = F v_k / s_k; E = u1 v1' + u2 v2'
    let u1 = nrm(mv(&v1));
    let mut u2 = mv(&v2);
    let d = u1[0] * u2[0] + u1[1] * u2[1] + u1[2] * u2[2];
    for k in 0..3 {
        u2[k] -= d * u1[k];
    }
    let u2 = nrm(u2);
    let mut e = [[0.0; 3]; 3];
    for i in 0..3 {
        for j in 0..3 {
            e[i][j] = u1[i] * v1[j] + u2[i] * v2[j];
        }
    }
    if e.iter().flatten().all(|x| x.is_finite()) {
        Some(e)
    } else {
        None
    }
}

/// residual x2' e x1 of a match and the squared norm of its gradient by the four image coordinates
#[inline]
fn sampson_parts(e: &M3, p1: &[f64; 2], p2: &[f64; 2]) -> (f64, f64) {
    let ex = [e[0][0] * p1[0] + e[0][1] * p1[1] + e[0][2], e[1][0] * p1[0] + e[1][1] * p1[1] + e[1][2], e[2][0] * p1[0] + e[2][1] * p1[1] + e[2][2]];
    let etx = [e[0][0] * p2[0] + e[1][0] * p2[1] + e[2][0], e[0][1] * p2[0] + e[1][1] * p2[1] + e[2][1]];
    let r = p2[0] * ex[0] + p2[1] * ex[1] + ex[2];
    (r, ex[0] * ex[0] + ex[1] * ex[1] + etx[0] * etx[0] + etx[1] * etx[1])
}

/// squared Sampson distance of a match to the matrix e (x2' e x1 = 0) (in the tests: what `count_inliers` computes
/// for every match)
#[cfg(test)]
fn sampson2(e: &M3, p1: &[f64; 2], p2: &[f64; 2]) -> f64 {
    let (r, den) = sampson_parts(e, p1, p2);
    if den > 1e-300 {
        r * r / den
    } else {
        f64::MAX
    }
}

/// mask[k]: the squared Sampson distance of match k (x1, y1 in the first image, x2, y2 in the second) to the matrix
/// e is under thr2; returns how many are. The arithmetic of `sampson2` match by match, on lists per coordinate so
/// that the compiler works on four matches at a time.
fn count_inliers(e: &M3, x1: &[f64], y1: &[f64], x2: &[f64], y2: &[f64], thr2: f64, mask: &mut [bool]) -> usize {
    let n = mask.len();
    let (x1, y1, x2, y2) = (&x1[..n], &y1[..n], &x2[..n], &y2[..n]);
    let mut c = 0usize;
    for k in 0..n {
        let ex0 = e[0][0] * x1[k] + e[0][1] * y1[k] + e[0][2];
        let ex1 = e[1][0] * x1[k] + e[1][1] * y1[k] + e[1][2];
        let ex2 = e[2][0] * x1[k] + e[2][1] * y1[k] + e[2][2];
        let et0 = e[0][0] * x2[k] + e[1][0] * y2[k] + e[2][0];
        let et1 = e[0][1] * x2[k] + e[1][1] * y2[k] + e[2][1];
        let r = x2[k] * ex0 + y2[k] * ex1 + ex2;
        let den = ex0 * ex0 + ex1 * ex1 + et0 * et0 + et1 * et1;
        let d = if den > 1e-300 { r * r / den } else { f64::MAX };
        let m = d < thr2;
        mask[k] = m;
        c += m as usize;
    }
    c
}

/// the similarity that moves the points to mean zero and mean distance sqrt(2): (scale, shift x, shift y)
fn normalizer(p: &[[f64; 2]]) -> (f64, f64, f64) {
    let n = p.len() as f64;
    let (mx, my) = (p.iter().map(|q| q[0]).sum::<f64>() / n, p.iter().map(|q| q[1]).sum::<f64>() / n);
    let md = p.iter().map(|q| ((q[0] - mx).powi(2) + (q[1] - my).powi(2)).sqrt()).sum::<f64>() / n;
    let s = if md > 1e-12 { std::f64::consts::SQRT_2 / md } else { 1.0 };
    (s, -s * mx, -s * my)
}

/// the essential matrix of the matches `idx` (at least 8): the null vector of their equations on normalized points
/// (8 matches: elimination; more, or with weights `wts` per match of `idx`: the smallest eigenvector of the
/// weighted normal matrix), taken back and projected
fn fit_essential(q1: &[[f64; 2]], q2: &[[f64; 2]], t1: (f64, f64, f64), t2: (f64, f64, f64), idx: &[usize], wts: Option<&[f64]>) -> Option<M3> {
    let row = |k: usize| -> [f64; 9] {
        let (a, b) = (q1[k], q2[k]);
        [b[0] * a[0], b[0] * a[1], b[0], b[1] * a[0], b[1] * a[1], b[1], a[0], a[1], 1.0]
    };
    let f: [f64; 9] = if idx.len() == 8 && wts.is_none() {
        // Gauss-Jordan with full pivoting on the 8 x 9 system; the column left over is the free one
        let mut m = [[0.0f64; 9]; 8];
        for (i, k) in idx.iter().enumerate() {
            m[i] = row(*k);
        }
        let mut colp = [0usize, 1, 2, 3, 4, 5, 6, 7, 8];
        for r in 0..8 {
            let (mut br, mut bc, mut bv) = (r, r, 0.0f64);
            for i in r..8 {
                for j in r..9 {
                    if m[i][colp[j]].abs() > bv {
                        bv = m[i][colp[j]].abs();
                        br = i;
                        bc = j;
                    }
                }
            }
            if !(bv > 1e-12) {
                return None;
            }
            m.swap(r, br);
            colp.swap(r, bc);
            let pc = colp[r];
            let pv = m[r][pc];
            for j in 0..9 {
                m[r][j] /= pv;
            }
            for i in 0..8 {
                if i != r {
                    let fct = m[i][pc];
                    if fct != 0.0 {
                        for j in 0..9 {
                            m[i][j] -= fct * m[r][j];
                        }
                    }
                }
            }
        }
        let free = colp[8];
        let mut f = [0.0; 9];
        f[free] = 1.0;
        for r in 0..8 {
            f[colp[r]] = -m[r][free];
        }
        f
    } else {
        let mut ata = vec![0.0f64; 81];
        for (n, k) in idx.iter().enumerate() {
            let r = row(*k);
            let w = wts.map_or(1.0, |w| w[n]);
            for i in 0..9 {
                for j in i..9 {
                    ata[i * 9 + j] += w * r[i] * r[j];
                }
            }
        }
        for i in 0..9 {
            for j in 0..i {
                ata[i * 9 + j] = ata[j * 9 + i];
            }
        }
        let (ev, v) = jacobi_eig(&ata, 9);
        let mut k = 0;
        for i in 1..9 {
            if ev[i] < ev[k] {
                k = i;
            }
        }
        let mut f = [0.0; 9];
        for i in 0..9 {
            f[i] = v[i * 9 + k];
        }
        f
    };
    // E = T2' F T1, T = [[s, 0, tx], [0, s, ty], [0, 0, 1]]
    let fm: M3 = [[f[0], f[1], f[2]], [f[3], f[4], f[5]], [f[6], f[7], f[8]]];
    let tm = |t: (f64, f64, f64)| -> M3 { [[t.0, 0.0, t.1], [0.0, t.0, t.2], [0.0, 0.0, 1.0]] };
    let e = mul3(&mul3(&tr3(&tm(t2)), &fm), &tm(t1));
    to_essential(&e)
}

/// a small generator (splitmix64) for the samples
struct Rng(u64);
impl Rng {
    fn next(&mut self) -> u64 {
        self.0 = self.0.wrapping_add(0x9E37_79B9_7F4A_7C15);
        let mut z = self.0;
        z = (z ^ (z >> 30)).wrapping_mul(0xBF58_476D_1CE4_E5B9);
        z = (z ^ (z >> 27)).wrapping_mul(0x94D0_49BB_1331_11EB);
        z ^ (z >> 31)
    }
    fn below(&mut self, n: usize) -> usize {
        (self.next() % n as u64) as usize
    }
}

/// The matches consistent with one essential matrix (normalized image coordinates p1 of the first image, p2 of the
/// second): the mask of the inliers of the best matrix found; all false with fewer than 8 matches. `solver`: the
/// matches per sample, 5 (every essential matrix through them is tried) or 8 (the linear solution). `quality`: a
/// number per match, smaller is better (the descriptor distance): the first samples are drawn among the best
/// matches, the set widening to all of them over the first eighth of `max_iters` (a wrong match is more often a
/// poor one, so a clean sample comes sooner); empty: all from the start.
pub fn ransac_essential(p1: &[[f64; 2]], p2: &[[f64; 2]], quality: &[f32], thr: f64, solver: usize, max_iters: usize, prob: f64, seed: u64) -> Vec<bool> {
    let n = p1.len();
    let mut best = vec![false; n];
    if n < 8 {
        return best;
    }
    let (t1, t2) = (normalizer(p1), normalizer(p2));
    let q1: Vec<[f64; 2]> = p1.iter().map(|p| [t1.0 * p[0] + t1.1, t1.0 * p[1] + t1.2]).collect();
    let q2: Vec<[f64; 2]> = p2.iter().map(|p| [t2.0 * p[0] + t2.1, t2.0 * p[1] + t2.2]).collect();
    let thr2 = thr * thr;
    let (x1, y1): (Vec<f64>, Vec<f64>) = p1.iter().map(|p| (p[0], p[1])).unzip();
    let (x2, y2): (Vec<f64>, Vec<f64>) = p2.iter().map(|p| (p[0], p[1])).unzip();
    let count = |e: &M3, mask: &mut [bool]| -> usize {
        let _t = Tic::new(prof::M_COUNT);
        count_inliers(e, &x1, &y1, &x2, &y2, thr2, mask)
    };
    // the matches by quality (ties: their order)
    let mut order: Vec<usize> = (0..n).collect();
    if quality.len() == n {
        order.sort_by(|a, b| quality[*a].partial_cmp(&quality[*b]).unwrap_or(std::cmp::Ordering::Equal));
    }
    let widen = (max_iters / 8).max(1);
    let mut rng = Rng(seed ^ 0x5DEE_CE66_D1CE_5EED);
    let mut best_n = 0usize;
    let mut mask = vec![false; n];
    let mut need = max_iters;
    let mut it = 0;
    let ns = if solver == 8 { 8 } else { 5 };
    let mut smp = [0usize; 8];
    let mut sols = [[[0.0f64; 3]; 3]; 10];
    let mut mask2 = vec![false; n];
    while it < need {
        // different matches among the best m
        let m = if quality.len() == n { (16 + (n.saturating_sub(16)) * it / widen).min(n).max(8.min(n)) } else { n };
        it += 1;
        let mut k = 0;
        while k < ns {
            let c = order[rng.below(m)];
            if !smp[..k].contains(&c) {
                smp[k] = c;
                k += 1;
            }
        }
        // the matrix of the sample; with five matches the one of its matrices with most inliers (the first of equals)
        let (e, mut c) = if ns == 8 {
            let Some(e) = fit_essential(&q1, &q2, t1, t2, &smp, None) else { continue };
            let c = count(&e, &mut mask);
            (e, c)
        } else {
            let nsol = {
                let _t = Tic::new(prof::M_FIVE);
                five_point(p1, p2, &[smp[0], smp[1], smp[2], smp[3], smp[4]], &mut sols)
            };
            let (mut bi, mut bc) = (usize::MAX, 0usize);
            for (i, e) in sols[..nsol].iter().enumerate() {
                let c = count(e, &mut mask2);
                if bi == usize::MAX || c > bc {
                    bi = i;
                    bc = c;
                    mask.copy_from_slice(&mask2);
                }
            }
            if bi == usize::MAX {
                continue;
            }
            (sols[bi], bc)
        };
        if c <= best_n {
            continue;
        }
        // a new best sample: refitted on its inliers while that gains; each match weighted by the inverse of its
        // squared gradient at the matrix so far, so that the sum fitted is that of the squared Sampson distances
        // (the plain linear fit is biased, and the threshold is about a pixel)
        let _t = Tic::new(prof::M_REFIT);
        let mut cur = mask.clone();
        let mut cur_e = e;
        for _ in 0..6 {
            if c < 9 {
                break;
            }
            let idx: Vec<usize> = (0..n).filter(|k| cur[*k]).collect();
            let wts: Vec<f64> = idx.iter().map(|k| 1.0 / sampson_parts(&cur_e, &p1[*k], &p2[*k]).1.max(1e-12)).collect();
            let Some(e2) = fit_essential(&q1, &q2, t1, t2, &idx, Some(&wts)) else { break };
            let c2 = count(&e2, &mut mask);
            if c2 <= c {
                break;
            }
            c = c2;
            cur.copy_from_slice(&mask);
            cur_e = e2;
        }
        best_n = c;
        best.copy_from_slice(&cur);
        // samples still needed for the confidence, with the share of inliers found
        let w = (best_n as f64 / n as f64).min(1.0);
        let p_good = w.powi(ns as i32);
        need = if p_good >= 1.0 - 1e-12 {
            it
        } else if p_good < 1e-12 {
            max_iters
        } else {
            (((1.0 - prob).ln() / (1.0 - p_good).ln()).ceil() as usize).min(max_iters)
        };
    }
    best
}

#[cfg(test)]
mod tests {
    use super::*;

    /// a feature whose ray is at the reference's limit or beyond it, behind the camera or not finite is left out,
    /// with its descriptor; the others keep their order
    #[test]
    fn far_rays_are_left_out() {
        use crate::sift::{Feats, Kp};
        let ang = [0.0f32, 1.0, 1.50, 1.51, 1.60, 0.5];
        let kp: Vec<Kp> = (0..7).map(|i| Kp { x: i as f32, y: 0.0, size: 2.0, angle: 0.0, response: 0.0, octave: 0, layer: 0 }).collect();
        let desc: Vec<f32> = (0..7).flat_map(|i| vec![i as f32; DESC]).collect();
        let f = ImgFeat::from_feats(Feats { kp, desc, dark: false, n_ext: 7 }, |x, _| {
            let i = x as usize;
            if i == 6 {
                [f32::NAN, 0.0, 1.0]
            } else {
                [ang[i].sin(), 0.0, ang[i].cos()]
            }
        });
        // atan(sqrt(15^2 - 1)) = 1.5041 rad
        assert_eq!(f.xy.iter().map(|p| p[0] as usize).collect::<Vec<_>>(), vec![0, 1, 2, 5]);
        assert_eq!(f.n(), 4);
        assert_eq!(f.ray.len(), 4);
        assert_eq!(f.size.len(), 4);
        assert_eq!(f.desc.len(), 4 * DESC);
        assert_eq!(f.desc[3 * DESC], 5.0);
        assert!(ray_ok(&[0.0, 0.0, 1.0]) && !ray_ok(&[0.0, 0.0, 0.0]) && !ray_ok(&[0.0, 1.0, 0.0]));
    }

    fn rng(seed: u64) -> impl FnMut() -> f64 {
        let mut r = Rng(seed);
        move || (r.next() >> 11) as f64 / (1u64 << 53) as f64
    }

    /// points before two cameras: the second at rotation (small, about y and x) and translation t
    fn two_views(n: usize, seed: u64, noise: f64) -> (Vec<[f64; 2]>, Vec<[f64; 2]>) {
        let mut r = rng(seed);
        let (ay, ax) = (0.12f64, -0.05f64);
        let ry: M3 = [[ay.cos(), 0.0, ay.sin()], [0.0, 1.0, 0.0], [-ay.sin(), 0.0, ay.cos()]];
        let rx: M3 = [[1.0, 0.0, 0.0], [0.0, ax.cos(), -ax.sin()], [0.0, ax.sin(), ax.cos()]];
        let rot = mul3(&ry, &rx);
        let t = [0.4, -0.1, 0.15];
        let (mut p1, mut p2) = (Vec::new(), Vec::new());
        for _ in 0..n {
            let x = [4.0 * r() - 2.0, 3.0 * r() - 1.5, 2.0 + 6.0 * r()];
            let y = [rot[0][0] * x[0] + rot[0][1] * x[1] + rot[0][2] * x[2] + t[0], rot[1][0] * x[0] + rot[1][1] * x[1] + rot[1][2] * x[2] + t[1], rot[2][0] * x[0] + rot[2][1] * x[1] + rot[2][2] * x[2] + t[2]];
            p1.push([x[0] / x[2] + noise * (r() - 0.5), x[1] / x[2] + noise * (r() - 0.5)]);
            p2.push([y[0] / y[2] + noise * (r() - 0.5), y[1] / y[2] + noise * (r() - 0.5)]);
        }
        (p1, p2)
    }

    #[test]
    fn eigenvectors_of_a_symmetric_matrix() {
        let mut r = rng(3);
        let n = 9;
        let mut a = vec![0.0; n * n];
        for i in 0..n {
            for j in i..n {
                a[i * n + j] = r() - 0.5;
                a[j * n + i] = a[i * n + j];
            }
        }
        let (ev, v) = jacobi_eig(&a, n);
        for k in 0..n {
            for i in 0..n {
                let av: f64 = (0..n).map(|j| a[i * n + j] * v[j * n + k]).sum();
                assert!((av - ev[k] * v[i * n + k]).abs() < 1e-10);
            }
        }
    }

    #[test]
    fn eight_points_give_the_geometry() {
        let (p1, p2) = two_views(40, 1, 0.0);
        let (t1, t2) = (normalizer(&p1), normalizer(&p2));
        let q1: Vec<[f64; 2]> = p1.iter().map(|p| [t1.0 * p[0] + t1.1, t1.0 * p[1] + t1.2]).collect();
        let q2: Vec<[f64; 2]> = p2.iter().map(|p| [t2.0 * p[0] + t2.1, t2.0 * p[1] + t2.2]).collect();
        for idx in [(0..8).collect::<Vec<usize>>(), (0..40).collect::<Vec<usize>>()] {
            let e = fit_essential(&q1, &q2, t1, t2, &idx, None).unwrap();
            for k in 0..40 {
                assert!(sampson2(&e, &p1[k], &p2[k]) < 1e-16, "match {} off by {}", k, sampson2(&e, &p1[k], &p2[k]).sqrt());
            }
            // two equal singular values and a zero one: E E' E = (trace(E E') / 2) E
            let eet = mul3(&e, &tr3(&e));
            let trc = (eet[0][0] + eet[1][1] + eet[2][2]) / 2.0;
            let l = mul3(&eet, &e);
            for i in 0..3 {
                for j in 0..3 {
                    assert!((l[i][j] - trc * e[i][j]).abs() < 1e-9);
                }
            }
        }
    }

    #[test]
    fn consensus_rejects_the_wrong_matches() {
        // 120 matches with pixel-size noise, 50 of them replaced by random points: the inliers are kept, the wrong
        // ones are not (a few fall near their epipolar line by chance)
        let (mut p1, mut p2) = two_views(120, 2, 0.002);
        let mut r = rng(9);
        for k in 0..50 {
            p2[2 * k] = [3.0 * r() - 1.5, 2.0 * r() - 1.0];
            p1[2 * k] = [3.0 * r() - 1.5, 2.0 * r() - 1.0];
        }
        for (solver, iters) in [(5usize, 200usize), (8, 2000)] {
            let m = ransac_essential(&p1, &p2, &[], 0.004, solver, iters, 0.999, 77);
            let good: usize = (0..120).filter(|k| !(k % 2 == 0 && k / 2 < 50) && m[*k]).count();
            let bad: usize = (0..120).filter(|k| (k % 2 == 0 && k / 2 < 50) && m[*k]).count();
            assert!(good >= 60, "{} of 70 inliers kept (samples of {})", good, solver);
            assert!(bad <= 8, "{} of 50 wrong matches kept (samples of {})", bad, solver);
            // the same seed, the same answer
            assert_eq!(m, ransac_essential(&p1, &p2, &[], 0.004, solver, iters, 0.999, 77));
            // nothing from too few
            assert!(ransac_essential(&p1[..7], &p2[..7], &[], 0.004, solver, iters, 0.999, 1).iter().all(|x| !x));
        }
    }

    #[test]
    fn consensus_on_a_plane() {
        // 60 matches of points on one plane (a facade), 20 of them wrong, pixel-size noise: samples of five find
        // the plane's matches (the linear solution through eight is not determined there)
        let mut r = rng(21);
        let (ay, ax) = (0.15f64, 0.04f64);
        let ry: M3 = [[ay.cos(), 0.0, ay.sin()], [0.0, 1.0, 0.0], [-ay.sin(), 0.0, ay.cos()]];
        let rx: M3 = [[1.0, 0.0, 0.0], [0.0, ax.cos(), -ax.sin()], [0.0, ax.sin(), ax.cos()]];
        let rot = mul3(&ry, &rx);
        let t = [0.6, 0.05, -0.2];
        let (mut p1, mut p2) = (Vec::new(), Vec::new());
        for k in 0..60 {
            let (u, v) = (4.0 * r() - 2.0, 3.0 * r() - 1.5);
            let x = [u, v, 5.0 + 0.5 * u - 0.2 * v];
            let y = [rot[0][0] * x[0] + rot[0][1] * x[1] + rot[0][2] * x[2] + t[0], rot[1][0] * x[0] + rot[1][1] * x[1] + rot[1][2] * x[2] + t[1], rot[2][0] * x[0] + rot[2][1] * x[1] + rot[2][2] * x[2] + t[2]];
            if k % 3 == 0 {
                p1.push([3.0 * r() - 1.5, 2.0 * r() - 1.0]);
                p2.push([3.0 * r() - 1.5, 2.0 * r() - 1.0]);
            } else {
                p1.push([x[0] / x[2] + 0.001 * (r() - 0.5), x[1] / x[2] + 0.001 * (r() - 0.5)]);
                p2.push([y[0] / y[2] + 0.001 * (r() - 0.5), y[1] / y[2] + 0.001 * (r() - 0.5)]);
            }
        }
        let m = ransac_essential(&p1, &p2, &[], 0.004, 5, 200, 0.999, 5);
        let good: usize = (0..60).filter(|k| k % 3 != 0 && m[*k]).count();
        let bad: usize = (0..60).filter(|k| k % 3 == 0 && m[*k]).count();
        assert!(good >= 36, "{} of 40 matches of the plane kept", good);
        assert!(bad <= 4, "{} of 20 wrong matches kept", bad);
    }

    fn unit(r: &mut impl FnMut() -> f64) -> Vec<f32> {
        // a root-SIFT-like vector: non-negative, unit norm
        let v: Vec<f64> = (0..DESC).map(|_| r() * r()).collect();
        let n = v.iter().map(|x| x * x).sum::<f64>().sqrt();
        v.iter().map(|x| (x / n) as f32).collect()
    }

    #[test]
    fn descriptor_rule_and_pair() {
        // image a: 60 features; image b: the same 60 in another order (descriptors slightly changed) plus 30 others;
        // rays from the two-view geometry
        let mut r = rng(21);
        let (p1, p2) = two_views(60, 4, 0.0005);
        let ray = |p: &[f64; 2]| {
            let n = (p[0] * p[0] + p[1] * p[1] + 1.0).sqrt();
            [(p[0] / n) as f32, (p[1] / n) as f32, (1.0 / n) as f32]
        };
        let mut a = ImgFeat::default();
        let mut b = ImgFeat::default();
        let descs: Vec<Vec<f32>> = (0..60).map(|_| unit(&mut r)).collect();
        for i in 0..60 {
            a.xy.push([i as f32, 0.0]);
            a.size.push(2.0);
            a.ray.push(ray(&p1[i]));
            a.desc.extend(&descs[i]);
        }
        for j in 0..90 {
            b.xy.push([j as f32, 1.0]);
            b.size.push(2.0);
            if j < 60 {
                let i = (j * 7) % 60;
                b.ray.push(ray(&p2[i]));
                let d: Vec<f32> = descs[i].iter().map(|x| x + 0.01 * (r() as f32 - 0.5)).collect();
                b.desc.extend(&d);
            } else {
                b.ray.push(ray(&[r() - 0.5, r() - 0.5]));
                b.desc.extend(&unit(&mut r));
            }
        }
        let o = MatchOpts::default();
        let raw = raw_matches(&a, &b, &o);
        assert!(raw.len() >= 58, "{} raw matches", raw.len());
        for l in &raw {
            assert_eq!((l.b as usize * 7) % 60, l.a as usize);
            assert!(l.d < 0.01);
        }
        let m = match_pair(&a, &b, true, pair_seed(4, 9), &o);
        assert!(m.len() >= 50, "{} matches after the consensus", m.len());
        assert_eq!(m, match_pair(&a, &b, true, pair_seed(4, 9), &o));
        // too few features: nothing
        let mut small = a.clone();
        small.xy.truncate(10);
        small.size.truncate(10);
        small.ray.truncate(10);
        small.desc.truncate(10 * DESC);
        assert!(match_pair(&small, &b, false, 1, &o).is_empty());
    }

    // ---- the faster forms against the first ones, bit for bit

    /// the descriptor rule as first written: one distance at a time
    fn raw_matches_first(a: &ImgFeat, b: &ImgFeat, o: &MatchOpts) -> Vec<Link> {
        let (na, nb) = (a.n(), b.n());
        if na.min(nb) < o.min_feat {
            return Vec::new();
        }
        let mut g = vec![0f32; na * nb];
        unsafe {
            matrixmultiply::sgemm(na, DESC, nb, 1.0, a.desc.as_ptr(), DESC as isize, 1, b.desc.as_ptr(), 1, DESC as isize, 0.0, g.as_mut_ptr(), nb as isize, 1);
        }
        let sq = |d: &[f32]| -> Vec<f32> { d.chunks_exact(DESC).map(|v| v.iter().map(|x| x * x).sum()).collect() };
        let (n1, n2) = (sq(&a.desc), sq(&b.desc));
        let mut back = vec![(f32::MAX, 0u32); nb];
        let mut out = Vec::new();
        let mut fwd: Vec<(u32, f32, f32)> = Vec::with_capacity(na);
        for i in 0..na {
            let row = &g[i * nb..(i + 1) * nb];
            let (mut best, mut second, mut win) = (f32::MAX, f32::MAX, 0u32);
            for j in 0..nb {
                let d = n1[i] + n2[j] - 2.0 * row[j];
                if d < best {
                    second = best;
                    best = d;
                    win = j as u32;
                } else if d < second {
                    second = d;
                }
                if d < back[j].0 {
                    back[j] = (d, i as u32);
                }
            }
            fwd.push((win, best, second));
        }
        let (r2, m2) = (o.ratio * o.ratio, o.max_dist * o.max_dist);
        for (i, (win, best, second)) in fwd.iter().enumerate() {
            if *best < r2 * *second && back[*win as usize].1 == i as u32 && *best < m2 {
                out.push(Link { a: i as u16, b: *win as u16, d: *best });
            }
        }
        if out.len() < o.min_raw {
            out.clear();
        }
        out
    }

    /// features with unit descriptors of non-negative numbers; `copies`: every third one of the second image is a
    /// feature of the first with a little noise (a match), and some features are there twice (equal distances)
    fn feats(n: usize, seed: u64, from: Option<&ImgFeat>) -> ImgFeat {
        let mut r = rng(seed);
        let mut f = ImgFeat::default();
        for i in 0..n {
            let mut d: Vec<f32> = match from {
                Some(o) if i % 3 == 0 && o.n() > 0 => {
                    let k = (r() * o.n() as f64) as usize % o.n();
                    o.desc[k * DESC..(k + 1) * DESC].iter().map(|v| (v + 0.02 * r() as f32).max(0.0)).collect()
                }
                _ => (0..DESC).map(|_| (r() * r()) as f32).collect(),
            };
            if i % 7 == 6 {
                // the feature before, again
                d = f.desc[(i - 1) * DESC..i * DESC].to_vec();
            }
            let nrm = d.iter().map(|v| v * v).sum::<f32>().sqrt();
            f.desc.extend(d.iter().map(|v| v / nrm));
            f.xy.push([r() as f32 * 640.0, r() as f32 * 480.0]);
            f.size.push(3.0);
            f.ray.push([0.0, 0.0, 1.0]);
        }
        f
    }

    #[test]
    fn the_descriptor_rule_is_the_first_one_bit_for_bit() {
        let o = MatchOpts { min_raw: 1, ..Default::default() };
        let mut links = 0;
        for (na, nb, seed) in [(15usize, 15usize, 1u64), (16, 33, 2), (97, 64, 3), (300, 411, 4), (411, 300, 5), (900, 870, 6)] {
            let a = feats(na, seed, None);
            let b = feats(nb, seed + 100, Some(&a));
            // (twice: the second time the thread's scratch holds the numbers of the first, and of a larger pair)
            for _ in 0..2 {
                let want = raw_matches_first(&a, &b, &o);
                for m in 0..=mode() {
                    let got = raw_matches_with(&a, &b, &o, m);
                    assert_eq!(got.len(), want.len(), "{na} x {nb}, form {m}");
                    for (p, q) in got.iter().zip(&want) {
                        assert_eq!((p.a, p.b, p.d.to_bits()), (q.a, q.b, q.d.to_bits()), "{na} x {nb}, form {m}");
                    }
                }
                links += want.len();
                let _ = raw_matches(&feats(40, 9, None), &feats(50, 10, None), &o);
            }
        }
        assert!(links > 300, "{links} matches in the test");
    }

    /// a row of the descriptor rule eight columns at a time against one at a time, with equal distances in the row
    /// (few distinct numbers) so that the first column of the smallest and the repeated smallest are tried
    #[test]
    fn a_row_of_the_rule_in_both_forms() {
        if mode() == 0 {
            return;
        }
        let mut r = rng(77);
        for nb in (0..40usize).chain([64, 100, 333, 870]) {
            for kinds in [2usize, 5, 1000] {
                let n2: Vec<f32> = (0..nb).map(|_| 1.0).collect();
                let (mut bd, mut bi) = ([vec![f32::MAX; nb], vec![f32::MAX; nb]], [vec![0u32; nb], vec![0u32; nb]]);
                let mut drow = vec![0f32; nb];
                for i in 0..6u32 {
                    let g: Vec<f32> = (0..nb).map(|_| ((r() * kinds as f64) as usize as f32) / kinds as f32).collect();
                    let one = scan_row(1.0, &n2, &g, i, &mut drow, &mut bd[0], &mut bi[0], false);
                    let eight = scan_row(1.0, &n2, &g, i, &mut drow, &mut bd[1], &mut bi[1], true);
                    assert_eq!((one.0, one.1.to_bits(), one.2.to_bits()), (eight.0, eight.1.to_bits(), eight.2.to_bits()), "{nb} columns, {kinds} numbers, row {i}");
                    assert!(bd[0].iter().zip(&bd[1]).all(|(p, q)| p.to_bits() == q.to_bits()) && bi[0] == bi[1], "{nb} columns, {kinds} numbers, row {i}");
                }
            }
        }
    }

    /// (cargo test --release -p srif-sift -- --ignored --nocapture timing) the descriptor rule of a pair of images
    /// in its three forms
    #[test]
    #[ignore]
    fn timing_of_a_pair() {
        let o = MatchOpts::default();
        for (na, nb) in [(700usize, 700usize), (900, 870)] {
            let a = feats(na, 31, None);
            let b = feats(nb, 32, Some(&a));
            let want = raw_matches_first(&a, &b, &o);
            let t = std::time::Instant::now();
            for _ in 0..20 {
                let _ = raw_matches_first(&a, &b, &o);
            }
            let mut line = format!("{na} x {nb}: first form {:.3} ms", t.elapsed().as_secs_f64() * 50.0);
            for m in 0..=mode() {
                let t = std::time::Instant::now();
                let mut got = Vec::new();
                for _ in 0..20 {
                    got = raw_matches_with(&a, &b, &o, m);
                }
                line += &format!(", form {m} {:.3} ms", t.elapsed().as_secs_f64() * 50.0);
                assert!(got == want);
            }
            println!("{line} ({} matches)", want.len());
        }
    }

    #[test]
    fn the_two_smallest_of_a_list() {
        let mut r = rng(77);
        for n in [0usize, 1, 2, 15, 16, 17, 31, 32, 33, 100, 257] {
            for round in 0..20 {
                // (coarse values: repetitions, also of the smallest)
                let d: Vec<f32> = (0..n).map(|_| if round % 2 == 0 { (r() * 12.0).floor() as f32 } else { r() as f32 }).collect();
                let (mut best, mut second) = (f32::MAX, f32::MAX);
                for x in &d {
                    if *x < best {
                        second = best;
                        best = *x;
                    } else if *x < second {
                        second = *x;
                    }
                }
                let got = two_smallest(&d);
                assert_eq!((got.0.to_bits(), got.1.to_bits()), (best.to_bits(), second.to_bits()), "{n} numbers");
            }
        }
    }

    #[test]
    fn the_inliers_are_counted_as_one_by_one() {
        for (n, seed) in [(1usize, 3u64), (7, 4), (8, 5), (61, 6), (400, 7)] {
            let (p1, p2) = two_views(n, seed, 2e-3);
            let (x1, y1): (Vec<f64>, Vec<f64>) = p1.iter().map(|p| (p[0], p[1])).unzip();
            let (x2, y2): (Vec<f64>, Vec<f64>) = p2.iter().map(|p| (p[0], p[1])).unzip();
            let mut r = rng(seed + 50);
            for round in 0..6 {
                let mut e: M3 = [[0.0; 3]; 3];
                for v in e.iter_mut().flatten() {
                    *v = 2.0 * r() - 1.0;
                }
                if round == 5 {
                    // (no gradient anywhere: every distance is "far")
                    e = [[0.0; 3]; 3];
                }
                for thr2 in [1e-6, 1e-3, 0.1] {
                    let want: Vec<bool> = (0..n).map(|k| sampson2(&e, &p1[k], &p2[k]) < thr2).collect();
                    let mut got = vec![true; n];
                    let c = count_inliers(&e, &x1, &y1, &x2, &y2, thr2, &mut got);
                    assert_eq!(got, want);
                    assert_eq!(c, want.iter().filter(|m| **m).count());
                }
            }
        }
    }
}
