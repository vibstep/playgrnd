//! The per-frame work of the photometric front end (brk_photo.inc): the observation of a point by alignment of its
//! template from the predicted place (`photoObs`), the stereo search of a new point (`phStereoInit`), the frame
//! (`photoTrack`: live points, points kept to be found again, new points), the search for lost points
//! (`photoReacquire`) and the realignment after the solve (`photoRealign`).
//!
//! The OpenMP loops of the C++ are rayon loops whose items do not depend on each other; their results are merged in
//! the order of the serial loop, and the counters the C++ increments atomically are kept per item and summed.
use crate::Real;
use super::align::{align, align_xblur_c, xblur_extra, xblur_linear, eig2, linearize_at, linearize_at_n, lvl, make_patch, make_template, sqrt_info, Pattern, M2};
use super::cand::{candidates, cell_best, Cand};
use super::img::{self, Img};
use super::{ph_value, ph_world, Cnt, IdPend, Opts, PPt, PhPre, Photo, PHD};
use crate::brk::Brk;
use crate::cam::Kb;
use crate::fmt::g6;
use crate::mat::*;
use crate::nav::Nav;
use crate::points::{Fr, Ob, Pt, Win};
use crate::prof::Tic;
use rayon::prelude::*;
use std::collections::{BTreeMap, BTreeSet};

/// (PHXBLUR) cross-blurred alignments tried (the two smears differed by more than PHXBMIN) and those whose result
/// replaced the plain alignment's; summed over the threads, printed by `photo_done`
pub(super) static XB_TRY: std::sync::atomic::AtomicU64 = std::sync::atomic::AtomicU64::new(0);
/// (PHEPI) other-camera observations asked on the epipolar curve, not aligned, ended off the curve; the sum of the
/// distances of the taken ones from the curve (1e-3 px)
pub(super) static EPI_N: std::sync::atomic::AtomicU64 = std::sync::atomic::AtomicU64::new(0);
pub(super) static EPI_LOST: std::sync::atomic::AtomicU64 = std::sync::atomic::AtomicU64::new(0);
pub(super) static EPI_OFF: std::sync::atomic::AtomicU64 = std::sync::atomic::AtomicU64::new(0);
pub(super) static EPI_D: std::sync::atomic::AtomicU64 = std::sync::atomic::AtomicU64::new(0);
/// (PHTEPI) 0 asked, 1 free alignment on the segment, 2 found by the search, 3 off and not found, 4 not aligned,
/// 5 with a depth sd, 6 length of the segments (1e-3 px); the other points: 7 observations, 8 distance from the
/// prediction (1e-3 px), 9 above PHTEPI px
#[allow(clippy::declare_interior_mutable_const)]
const TEPI0: std::sync::atomic::AtomicU64 = std::sync::atomic::AtomicU64::new(0);
pub(super) static TEPI: [std::sync::atomic::AtomicU64; 10] = [TEPI0; 10];
/// (PHTEPIU) 0 observations whose width came from the pose uncertainty, 1 the sum of the widths (1e-3 px), 2 the
/// largest (1e-3 px), 3 wider than twice PHTEPI, 4 without a covariance (not tested)
pub(super) static TEPIU: [std::sync::atomic::AtomicU64; 5] = [TEPI0; 5];
pub(super) static XB_OK: std::sync::atomic::AtomicU64 = std::sync::atomic::AtomicU64::new(0);
/// (PHXBLUR) of those run, the cross-blurred alignments that ran into the limit on their steps (PHXBCONV: not taken)
pub(super) static XB_NC: std::sync::atomic::AtomicU64 = std::sync::atomic::AtomicU64::new(0);
/// (PHXBLUR) the linearizations of the cross-blurred alignments and (PHXBCONV=2) the halvings of their steps
pub(super) static XB_NL: std::sync::atomic::AtomicU64 = std::sync::atomic::AtomicU64::new(0);
pub(super) static XB_BACK: std::sync::atomic::AtomicU64 = std::sync::atomic::AtomicU64::new(0);
/// (PHXBLUR=2 and 3) of the tried, those skipped (both extra segments below 0.05 px); over the cross-blurred alignments run,
/// the summed lengths (target pixels, in 1e-6 px) of the template's extra segment, the image's extra segment, the
/// host's segment and the target's segment (the last two: what mode 1 would have applied)
pub(super) static XB_SKIP: std::sync::atomic::AtomicU64 = std::sync::atomic::AtomicU64::new(0);
pub(super) static XB_LEN: [std::sync::atomic::AtomicU64; 4] = [const { std::sync::atomic::AtomicU64::new(0) }; 4];
/// (PHW2) the alignments given a direction weight: made (every observation of a patch alignment that passed the
/// tests, kept or not), of those given a matrix (weak rho < 1), lost because dz / dpixel could not be taken there;
/// the weak rho of the made ones in 1000 bins of 0.001 (the last: 1) and summed (in 1e-9); printed by `photo_done`
pub(super) static W2_N: [std::sync::atomic::AtomicU64; 3] = [const { std::sync::atomic::AtomicU64::new(0) }; 3];
pub(super) static W2_SUM: std::sync::atomic::AtomicU64 = std::sync::atomic::AtomicU64::new(0);
pub(super) static W2_HIST: [std::sync::atomic::AtomicU64; 1001] = [const { std::sync::atomic::AtomicU64::new(0) }; 1001];
/// (PHW2) the counts set to zero (at setup: a start again of the run (VIA) runs in the same process)
pub(super) fn w2_reset() {
    use std::sync::atomic::Ordering::Relaxed;
    for x in W2_N.iter().chain(W2_HIST.iter()).chain(std::iter::once(&W2_SUM)) {
        x.store(0, Relaxed);
    }
}
/// the bin of a weak rho in the histograms of PHW2
pub(super) fn w2_bin(r: Real) -> usize {
    ((r.max(0.0).min(1.0) * 1000.0).floor() as usize).min(1000)
}
fn xb_len_add(l: &[Real; 4]) {
    for k in 0..4 {
        XB_LEN[k].fetch_add((l[k] * 1e6).round() as u64, std::sync::atomic::Ordering::Relaxed);
    }
}

/// What the alignment of a point reads: switches, intrinsics, the pyramids of the newest frame, the window
pub(crate) struct View<'a> {
    pub o: &'a Opts,
    pub kb: &'a [Kb; 2],
    pub pat: &'a Pattern,
    pub cur: &'a [Vec<Img>; 2],
    pub w: &'a Win,
    /// (PLS, pls.rs) the row-time model for the frame worked on; None: not used
    pub sh: Option<crate::pls::FrSh>,
    /// (PHXBLUR) the smear's inputs of the frame, with or without the row-time model (`Win::xb_frsh`; None unless
    /// PHXBLUR is on, in either mode)
    pub xs: Option<crate::pls::XbSh>,
    /// (rig.rs) the auxiliary cameras (2 ..), by camera index: their models at the size their images are used at, the
    /// pyramids of their images for the frame worked on (empty: none), whether there is one (`ha`), and the body's
    /// motion around the frame's stamp for a camera with a time model (timing.rs; None: no image, or no time model)
    pub kba: &'a [Kb],
    pub cura: &'a [Vec<Img>],
    pub ha: [bool; crate::MAXCAM],
    pub rsv: Vec<Option<crate::timing::RsView>>,
}

impl<'a> View<'a> {
    /// the model and the pyramid of camera c (primary 0, 1; auxiliary 2 ..)
    #[inline]
    pub(super) fn kbc(&self, c: usize) -> &Kb {
        if c < 2 {
            &self.kb[c]
        } else {
            &self.kba[c]
        }
    }
    #[inline]
    pub(super) fn curc(&self, c: usize) -> &[Img] {
        if c < 2 {
            &self.cur[c]
        } else {
            &self.cura[c]
        }
    }
    /// the time view of camera c (an auxiliary camera with a time model and an image in this frame)
    #[inline]
    pub(super) fn rv(&self, c: usize) -> Option<&crate::timing::RsView> {
        self.rsv.get(c).and_then(|r| r.as_ref())
    }
    /// (timing.rs) the state x of the frame at the row time of where the point (P, w) is predicted in the image of
    /// camera c (the row depends on the state: two rounds). None: no image, or the point does not project.
    fn rs_nav(&self, x: &Nav, c: usize, p: &V3, w: Real) -> Option<Nav> {
        let rv = self.rv(c)?;
        let mut y = rv.nav(x, rv.t0);
        for _ in 0..2 {
            let px = self.proj(&y, c, p, w)?;
            y = rv.nav(x, rv.tau(px.y));
        }
        Some(y)
    }
    /// (BLURP; RGBBLURP) the predicted motion blur of the point (P, w) in the image of the auxiliary camera c (pixels of
    /// the image as used): the motion of its projection from the start to the end of the exposure of the row it is
    /// predicted at, i.e. the state of `rs_nav` with the row time tau found the same way, evaluated at tau -/+ te/2
    /// (timing.rs `RsView::blur`: rotation, velocity, gravity). Err: not predicted (`BLUR_NOTAB`: no time view or
    /// exposure, or the interval outside the motion table; `BLUR_NOPROJ`: the point does not project).
    pub(super) fn aux_blur(&self, x: &Nav, c: usize, p: &V3, w: Real) -> Result<Real, u8> {
        self.rv(c).ok_or(crate::timing::BLUR_NOTAB)?.blur(x, |y| self.proj(y, c, p, w))
    }
    /// (BLURTE; RGBBLURTE) the image of the auxiliary camera c has an exposure at or under BLURTE: the point gate lets
    /// every point pass in it (the blur is still predicted and recorded)
    pub(super) fn blur_exempt(&self, c: usize) -> bool {
        self.rv(c).map_or(false, |rv| rv.te <= self.o.aux[c].blurte)
    }
    /// pixel in camera c of the frame at x of the homogeneous world point (P, w)
    pub(super) fn proj(&self, x: &Nav, c: usize, p: &V3, w: Real) -> Option<V2> {
        let q = self.w.rc[c].transpose() * (x.r.transpose() * (p - w * x.p) - w * self.w.tc[c]);
        let (px, ok) = self.kbc(c).proj(&q);
        if ok && q.z > 1e-3 * q.norm() {
            Some(px)
        } else {
            None
        }
    }
    /// (PLS) the state x of the frame at the row time of where the point (P, w) is predicted in camera c: the content
    /// of that row is later than the stamp by the model's D, which depends on the row and on the image speed there
    /// (from the state a millisecond later). None: the model is not used, or the point does not project.
    fn sh_nav(&self, x: &Nav, c: usize, p: &V3, w: Real) -> Option<Nav> {
        let sh = self.sh.as_ref()?;
        let p0 = self.proj(x, c, p, w)?;
        let x1 = sh.nav(x, 1e-3);
        let u = match self.proj(&x1, c, p, w) {
            Some(p1) => (p1 - p0).norm() * 1e3,
            None => 0.0,
        };
        let d = self.w.pls_d_px(sh, c, &p0, u);
        Some(sh.nav(x, d))
    }
    /// (PLS) image speed (pixels / s) of the ray `ray` of camera c under the rotation of the frame alone
    pub(super) fn sh_speed(&self, c: usize, ray: &V3, px: &V2) -> Real {
        let sh = match self.sh.as_ref() {
            Some(s) => s,
            None => return 0.0,
        };
        let rc = &self.w.rc[c];
        let (p1, ok) = self.kb[c].proj(&(rc.transpose() * (crate::nav::exp_r(&(-sh.om * 1e-3)) * (rc * ray))));
        if ok {
            (p1 - px).norm() * 1e3
        } else {
            0.0
        }
    }
    /// estimator image coordinates of a pixel (as main does for the pixels of an observation log)
    pub(super) fn to_est(&self, px: &V2, c: usize) -> Option<V2> {
        // (PHDCX<c>, PHDCY<c>; zero = the code before) a constant shift of the camera's measured pixels taken out
        let ray = if self.o.dc[c] != V2::zeros() { self.kbc(c).unproj(&(px - self.o.dc[c])) } else { self.kbc(c).unproj(px) };
        if !(ray.z > 0.05 * ray.norm()) {
            return None;
        }
        Some(self.w.cam.project(&V3::new(ray.x / ray.z, ray.y / ray.z, 1.0), None))
    }
    /// (PHW2) The direction weight of an observation aligned at pixel `p` of camera `c` (the image of the alignment)
    /// with Hessian `h`: M = A F A^-1, F of align.rs `w2_rel` in the pixel axes, A = dz / dpixel there (central
    /// differences of `to_est`, 0.5 px). Ok(None): both directions at the floor (the scalar weight alone); Err: A not
    /// available there (the observation is lost).
    pub(super) fn w2(&self, h: &M2, p: &V2, c: usize) -> Result<Option<M2>, ()> {
        use std::sync::atomic::Ordering::Relaxed;
        let o = self.o;
        let (f, rho) = super::align::w2_rel(h, o.w2_sig, o.w2_min);
        let res = if rho[0] >= 1.0 {
            Ok(None)
        } else {
            let dd = 0.5;
            match (self.to_est(&(p - V2::new(dd, 0.0)), c), self.to_est(&(p + V2::new(dd, 0.0)), c), self.to_est(&(p - V2::new(0.0, dd)), c), self.to_est(&(p + V2::new(0.0, dd)), c)) {
                (Some(a0), Some(a1), Some(b0), Some(b1)) => {
                    let (gx, gy) = ((a1 - a0) / (2.0 * dd), (b1 - b0) / (2.0 * dd));
                    let a = M2::new(gx.x, gy.x, gx.y, gy.y);
                    match a.try_inverse() {
                        Some(ai) => Ok(Some(a * f * ai)),
                        None => Err(()),
                    }
                }
                _ => Err(()),
            }
        };
        match res {
            Err(()) => {
                W2_N[2].fetch_add(1, Relaxed);
            }
            Ok(m) => {
                W2_N[0].fetch_add(1, Relaxed);
                W2_N[1].fetch_add(m.is_some() as u64, Relaxed);
                W2_SUM.fetch_add((f64::from(rho[0]) * 1e9).round() as u64, Relaxed);
                W2_HIST[w2_bin(rho[0])].fetch_add(1, Relaxed);
            }
        }
        res
    }
    /// (PHBLURW) The direction weight of the motion blur of an observation aligned at pixel `p` of grey camera `c`,
    /// on top of `wm` (PHW2's, or none): M_b = A (I - (1 - f) d d') A^-1, d the unit direction of the pixel's smear
    /// segment (`smear`), b its length, f = 1 / sqrt(1 + (k b)^2), A = dz / dpixel as in `w2`. Without a smear at
    /// the pixel (no exposure, an auxiliary camera, A not available): `wm` as it is. Smooth in b (f = 1 at b = 0).
    pub(super) fn blur_wm(&self, wm: Option<M2>, p: &V2, c: usize) -> Option<M2> {
        let k = self.o.blur_w;
        if !(k > 0.0) || c >= 2 {
            return wm;
        }
        let s = match self.smear(c, p) {
            Some(s) => s,
            None => return wm,
        };
        let b2 = s.norm_squared();
        if !(b2 > 0.0) {
            return wm;
        }
        let f = 1.0 / (1.0 + k * k * b2).sqrt();
        let d = s / b2.sqrt();
        let mpx = M2::identity() - (1.0 - f) * d * d.transpose();
        let dd = 0.5;
        let a = match (self.to_est(&(p - V2::new(dd, 0.0)), c), self.to_est(&(p + V2::new(dd, 0.0)), c), self.to_est(&(p - V2::new(0.0, dd)), c), self.to_est(&(p + V2::new(0.0, dd)), c)) {
            (Some(a0), Some(a1), Some(b0), Some(b1)) => {
                let (gx, gy) = ((a1 - a0) / (2.0 * dd), (b1 - b0) / (2.0 * dd));
                M2::new(gx.x, gy.x, gx.y, gy.y)
            }
            _ => return wm,
        };
        let mb = match a.try_inverse() {
            Some(ai) => a * mpx * ai,
            None => return wm,
        };
        Some(match wm {
            Some(m) => m * mb,
            None => mb,
        })
    }
    /// (PHXBLUR) the smear segment at pixel px of camera c in this frame: the image motion of the ray under the
    /// body's rotation over the exposure (`View::xs`, pls.rs `smear_seg`); None without them
    pub(super) fn smear(&self, c: usize, px: &V2) -> Option<V2> {
        let xs = self.xs.as_ref()?;
        crate::pls::smear_seg(&self.kb[c], &self.w.rc[c], &xs.om, xs.te[c], c, px)
    }
    /// warp of the pattern from the host image to camera c of a frame at x (points of the patch at the same distance)
    pub(super) fn warp(&self, pt: &PPt, x: &Nav, c: usize, p: &V3, w: Real) -> Option<M2> {
        let qh = pt.rh.transpose() * (p - w * pt.ph);
        let rh = if qh.norm() > 1e-12 { w / qh.norm() } else { 0.0 };
        let mut px = [V2::zeros(); 3];
        for j in 0..3 {
            px[j] = self.proj(x, c, &(pt.rh * pt.ray[j] + rh * pt.ph), rh)?;
        }
        let c0 = (px[1] - px[0]) / PHD;
        let c1 = (px[2] - px[0]) / PHD;
        let a = M2::new(c0.x, c1.x, c0.y, c1.y);
        let det = a.determinant();
        if det > 0.25 && det < 4.0 && a.norm() < 3.0 {
            Some(a)
        } else {
            None
        }
    }
    /// score of a place of an epipolar search: zncc at level 0 (first value), averaged with the coarser levels
    /// (PHSML > 0) when it is above `thr` (second value)
    fn score(&self, c: usize, t: &[Vec<f32>], a: &M2, px: &V2, thr: Real) -> Option<(Real, Real)> {
        let z = linearize_at(&self.curc(c)[0], self.pat, &t[0], a, px)?.zncc;
        let mut sc = z;
        if self.o.sml > 0 && z > thr {
            let mut nl = 1;
            let mut l = 1usize;
            while l as i32 <= self.o.sml && l < self.curc(c).len() {
                if !t[l].is_empty() {
                    if let Some(li) = linearize_at(&self.curc(c)[l], self.pat, &t[l], a, &V2::new(lvl(px.x, l), lvl(px.y, l))) {
                        sc += li.zncc;
                        nl += 1;
                    }
                }
                l += 1;
            }
            sc /= nl as Real;
        }
        Some((z, sc))
    }
    /// The observation of a point (world position P / w) in camera c of the frame `fid` at state x: alignment of its
    /// template from the predicted position. A point whose depth is not known yet (no stereo match at creation, first
    /// PHTRACE frames) is first searched along the epipolar curve of its host ray. Ok: the observation and its
    /// pixel; Err: why not (0 projection/warp, 1 off image, 2 zncc, 3 moved too far, 4 no information), counted in
    /// `cn` when `count` and c is the host camera.
    #[allow(clippy::too_many_arguments)]
    pub fn obs(&self, x: &Nav, fid: i32, id: i32, pt: &PPt, pw: &V3, w: Real, c: usize, count: bool, cn: &mut Cnt) -> Result<(Ob, V2), usize> {
        self.obs_z(x, fid, id, pt, pw, w, c, count, cn).map(|(ob, p, _)| (ob, p))
    }
    /// `obs`, with the correlation of the accepted alignment (PHRENEW)
    #[allow(clippy::too_many_arguments)]
    pub fn obs_z(&self, x: &Nav, fid: i32, id: i32, pt: &PPt, pw: &V3, w: Real, c: usize, count: bool, cn: &mut Cnt) -> Result<(Ob, V2, Real), usize> {
        self.obs_zd(x, fid, id, pt, pw, w, c, count, cn).map(|(ob, p, z, _)| (ob, p, z))
    }
    /// `obs_z`, with the distance (pixels) of the aligned position from the prediction (PHRETRY)
    #[allow(clippy::too_many_arguments)]
    pub fn obs_zd(&self, x: &Nav, fid: i32, id: i32, pt: &PPt, pw: &V3, w: Real, c: usize, count: bool, cn: &mut Cnt) -> Result<(Ob, V2, Real, Real), usize> {
        self.obs_at(x, fid, id, pt, pw, w, c, count, cn, None)
    }
    /// `obs_zd`; with `start` (HISTID) the alignment starts at that pixel instead of the prediction (no epipolar
    /// search), and the distance limit and the distance returned are taken from it; the warp, the row time and the
    /// test of the prediction against the image circle stay those of the predicted place
    #[allow(clippy::too_many_arguments)]
    pub fn obs_at(&self, x: &Nav, fid: i32, id: i32, pt: &PPt, pw: &V3, w: Real, c: usize, count: bool, cn: &mut Cnt, start: Option<V2>) -> Result<(Ob, V2, Real, Real), usize> {
        let o = self.o;
        let cnt = count && c == pt.hc;
        macro_rules! lost {
            ($k:expr) => {{
                if cnt {
                    cn.why[$k] += 1;
                }
                return Err($k);
            }};
        }
        // (PLS) prediction, warp and searches with the frame's state at the row time of the predicted place
        let xs;
        let x = if c >= 2 && !self.w.tm.c[c].on {
            // (an auxiliary camera without a time model: at the frame's stamp)
            x
        } else if c >= 2 {
            // (an auxiliary camera with a time model) the frame's state at the row time of the predicted place
            match self.rs_nav(x, c, pw, w) {
                Some(y) => {
                    xs = y;
                    &xs
                }
                None => lost!(0),
            }
        } else {
            match self.sh_nav(x, c, pw, w) {
                Some(y) => {
                    xs = y;
                    &xs
                }
                None => x,
            }
        };
        let mut pred = match self.proj(x, c, pw, w) {
            Some(p) => p,
            None => lost!(0),
        };
        let a = match self.warp(pt, x, c, pw, w) {
            Some(a) => a,
            None => lost!(0),
        };
        let max_r = if c >= 2 { o.aux[c].max_r } else { o.max_r };
        if (pred.x - self.kbc(c).cx).hypot(pred.y - self.kbc(c).cy) > max_r + 10.0 || o.mask.on(c, pred.x, pred.y) {
            lost!(1);
        }
        if let Some(s) = start {
            pred = s;
        }
        let mut p = pred;
        let mut lev = o.lev;
        if start.is_none() && c == pt.hc && o.trace > 0 && !pt.stereo && fid - pt.born <= o.trace {
            let (mut rho, mut bz, mut z0) = (0.0 as Real, -1.0 as Real, -1.0 as Real);
            let mut bp = pred;
            if let Some((_, z)) = self.score(c, &pt.t, &a, &pred, o.z - 0.3) {
                z0 = z;
            }
            let mut ss: Vec<(V2, Real)> = Vec::new();
            let mut k = 0;
            while k < 200 && rho <= o.rho_max {
                let px = match self.proj(x, c, &(pt.rh * pt.ray[0] + rho * pt.ph), rho) {
                    Some(q) => q,
                    None => break,
                };
                let px2 = match self.proj(x, c, &(pt.rh * pt.ray[0] + (rho + 1e-3) * pt.ph), rho + 1e-3) {
                    Some(q) => q,
                    None => break,
                };
                if let Some((_, z)) = self.score(c, &pt.t, &a, &px, o.z - 0.3) {
                    ss.push((px, z));
                    if z > bz {
                        bz = z;
                        bp = px;
                    }
                }
                rho += 0.75 * 1e-3 / (px2 - px).norm().max(1e-6);
                k += 1;
            }
            if bz > z0 + 0.05 {
                // clearly better than the prediction somewhere along the curve
                let mut amb = false;
                for s in &ss {
                    amb |= (s.0 - bp).norm() > 3.0 && s.1 > bz - o.su;
                }
                if !amb {
                    // otherwise keep the prediction
                    p = bp;
                    lev = 0;
                    pred = bp;
                    cn.traced += 1;
                }
            }
        }
        let pred0 = pred;
        let mut out = match align(self.curc(c), self.pat, &pt.t, &a, &mut p, lev, o.floor) {
            Some(out) => out,
            None => lost!(1),
        };
        let (p_plain, z_plain) = (p, out.zncc);
        let mut xb_dbg: Option<(super::align::XbIt, V2, Real, Real, usize)> = None;
        if o.xblur && c < 2 && !pt.tm.is_empty() {
            // (PHXBLUR) template x target kernel against image x host kernel when the two smears differ
            if let Some(vt_img) = self.smear(c, &p) {
                let vh_img = a * pt.vh;
                if (vt_img.norm() - vh_img.norm()).abs().max((vt_img - vh_img).norm().min((vt_img + vh_img).norm())) > o.xb_min {
                    if let Some(ai) = a.try_inverse() {
                        // the segment the template is smeared with (target pixels) and the one the image is smeared
                        // with: mode 1 the target's and the host's; mode 2 (PHXBLUR=2) the extras of the smallest
                        // common blur (align.rs `xblur_extra`); mode 3 (PHXBLUR=3) the extras of the linear common
                        // blur scaled by PHXBK (align.rs `xblur_linear`)
                        let (st_img, si_img) = if o.xb_mode == 2 {
                            xblur_extra(&vh_img, &vt_img)
                        } else if o.xb_mode == 3 {
                            xblur_linear(&vh_img, &vt_img, o.xb_k)
                        } else {
                            (vt_img, vh_img)
                        };
                        let vt_host = ai * st_img;
                        // (samples every 0.5 px along the longer segment, at most PHXBN)
                        let ns = (((2.0 * st_img.norm().max(si_img.norm())).ceil() as usize) + 1).min(o.xb_n).max(2);
                        let mut p2 = p;
                        XB_TRY.fetch_add(1, std::sync::atomic::Ordering::Relaxed);
                        // (PHXBLUR=2 and 3, open) the trigger is mode 1's (the same alignments in every mode); when
                        // both extra segments are below 0.05 px there is nothing to add and the plain alignment stays
                        let skip = (o.xb_mode == 2 || o.xb_mode == 3) && st_img.norm() < 0.05 && si_img.norm() < 0.05;
                        if skip {
                            XB_SKIP.fetch_add(1, std::sync::atomic::Ordering::Relaxed);
                        } else {
                            if o.xb_mode == 2 || o.xb_mode == 3 {
                                xb_len_add(&[st_img.norm(), si_img.norm(), vh_img.norm(), vt_img.norm()]);
                            }
                            if let Some((o2, xi)) = align_xblur_c(&self.curc(c)[0], self.pat, &pt.tm, self.pat.r + o.xb_m, &a, &mut p2, &vt_host, &si_img, ns, o.floor, o.xb_conv == 2) {
                                if !xi.conv {
                                    XB_NC.fetch_add(1, std::sync::atomic::Ordering::Relaxed);
                                }
                                XB_NL.fetch_add(xi.nl as u64, std::sync::atomic::Ordering::Relaxed);
                                XB_BACK.fetch_add(xi.back as u64, std::sync::atomic::Ordering::Relaxed);
                                xb_dbg = Some((xi, p2, st_img.norm(), si_img.norm(), ns));
                                // (PHXBCONV=1) a cross-blurred alignment that ran into the limit on its steps is not
                                // taken: the plain alignment stays. (PHXBCONV=2) the damped iteration, always taken
                                if xi.conv || o.xb_conv != 1 {
                                    XB_OK.fetch_add(1, std::sync::atomic::Ordering::Relaxed);
                                    out = o2;
                                    p = p2;
                                }
                            }
                        }
                    }
                }
            }
        }
        if super::align::dbg(fid) {
            // (PHALNDBG) this alignment with every digit: where two runs that differ in the last bit part
            eprintln!(
                "ALNDBG {} {} {} seed {:?} {:?} plain {:?} {:?} out {:?} {:?} zncc {:?} lev {} born {} point {:?} {:?} {:?} {:?} warp {:?} {:?} {:?} {:?} zplain {:?} xb {}",
                fid, id, c, pred0.x, pred0.y, p_plain.x, p_plain.y, p.x, p.y, out.zncc, lev, pt.born, pw.x, pw.y, pw.z, w, a[(0, 0)], a[(0, 1)], a[(1, 0)], a[(1, 1)], z_plain,
                match &xb_dbg {
                    // (converged, steps, the cross-blurred place, the two segments, the kernel samples, the last steps)
                    Some((xi, q, lt, li, ns)) => format!("{} {} {:?} {:?} {:?} {:?} {} {:?} z0 {:?} zb {:?} nl {} back {}", xi.conv as u8, xi.n, q.x, q.y, lt, li, ns, xi.last, xi.z0, xi.zb, xi.nl, xi.back),
                    None => "-".to_string(),
                }
            );
        }
        if super::lplog::wants(fid) {
            // (LPALOG, lplog.rs) the record of this alignment; the decisions below are not changed
            let code = if out.zncc < o.z {
                2
            } else if (p - pred).norm() > o.max_d {
                3
            } else if sqrt_info(&out.h, o.sig, o.min).norm() < 1e-3 {
                4
            } else if self.to_est(&p, c).is_none() {
                1
            } else {
                0
            };
            let t0 = &pt.t[0];
            let ct = if t0.is_empty() {
                f32::NAN
            } else {
                let m = t0.iter().map(|&v| v as f64).sum::<f64>() / t0.len() as f64;
                (t0.iter().map(|&v| (v as f64 - m).powi(2)).sum::<f64>() / t0.len() as f64).sqrt() as f32
            };
            let mut jm = [f32::NAN; 4];
            let dd = 0.5;
            if let (Some(a0), Some(a1), Some(b0), Some(b1)) = (
                self.to_est(&(p - V2::new(dd, 0.0)), c),
                self.to_est(&(p + V2::new(dd, 0.0)), c),
                self.to_est(&(p - V2::new(0.0, dd)), c),
                self.to_est(&(p + V2::new(0.0, dd)), c),
            ) {
                let (gx, gy) = ((a1 - a0) / (2.0 * dd), (b1 - b0) / (2.0 * dd));
                jm = [gx.x as f32, gy.x as f32, gx.y as f32, gy.y as f32];
            }
            super::lplog::write(&[
                fid as f32,
                id as f32,
                c as f32,
                pt.hc as f32,
                // (PHRENEW, open) the frame of creation, which with PHRENEW is no longer the template's frame
                // (`tpl_fr`); the record has no free field, so the log is left as it is
                pt.born as f32,
                code as f32,
                cnt as i32 as f32,
                out.zncc as f32,
                out.rms as f32,
                out.h[(0, 0)] as f32,
                out.h[(0, 1)] as f32,
                out.h[(1, 1)] as f32,
                p.x as f32,
                p.y as f32,
                ct,
                (p - pred).norm() as f32,
                jm[0],
                jm[1],
                jm[2],
                jm[3],
            ]);
        }
        if out.zncc < o.z {
            lost!(2);
        }
        if (p - pred).norm() > o.max_d {
            lost!(3);
        }
        if sqrt_info(&out.h, o.sig, o.min).norm() < 1e-3 {
            lost!(4);
        }
        let z = match self.to_est(&p, c) {
            Some(z) => z,
            None => lost!(1),
        };
        // (PHW2) the direction weight of the patch
        let wm = if o.w2 {
            match self.w2(&out.h, &p, c) {
                Ok(m) => m,
                Err(()) => lost!(1),
            }
        } else {
            None
        };
        // (PHBLURW) the direction weight of the motion blur (a grey camera; unchanged without the switch)
        let wm = if o.blur_w > 0.0 { self.blur_wm(wm, &p, c) } else { wm };
        // (an observation of an auxiliary camera: its weight, the row of its pixel when it has a time model)
        let (wt, rf) = if c >= 2 { (o.w * o.aux[c].w, self.rv(c).map_or(crate::timing::NORS, |rv| rv.rf(p.y))) } else { (o.w, crate::timing::NORS) };
        if super::obs_h_on() {
            // (OBSLOGH) the alignment's Hessian for the observation log
            super::obs_h_put(c, &z, &out.h);
        }
        Ok((Ob { id, cam: c, z, w: wt, gi: crate::calx::NOGZ, pi: crate::pls::NOPLS, rf, fid: -1, wm }, p, out.zncc, (p - pred).norm()))
    }
    /// (PHTEPIU) The width of the band of `obs_tepi`: PHTEPI px and, added in quadrature, PHTEPIU standard deviations of the place
    /// of the point under the error of the predicted pose (`Win::pred_pc`, from the estimator's covariance of the
    /// last frame: mod.rs `pred_pose_cov`), the largest axis of its image at the point's present depth. PHTEPIU=0:
    /// PHTEPI px. Without a covariance (the first frames after a start) there is no bound: the free alignment is
    /// taken as without the switch (a point that is refused is lost, and the points that replace it have no depth
    /// yet, so refusing on an unqualified prediction starves the estimator: seen with the fixed width on a drone
    /// flight, 2026-12-25).
    fn tepi_tol(&self, x: &Nav, c: usize, pw: &V3, w: Real) -> Real {
        use std::sync::atomic::Ordering::Relaxed;
        let o = self.o;
        if !(o.tepi_u > 0.0) {
            return o.tepi;
        }
        let pc = match self.w.pred_pc.as_ref() {
            Some(pc) => pc,
            None => {
                // no covariance of the last frame (the first frames after a start): nothing says how good the
                // predicted pose is, so nothing is refused for it; the free alignment is taken as without the switch
                TEPIU[4].fetch_add(1, Relaxed);
                return Real::MAX;
            }
        };
        let p0 = match self.proj(x, c, pw, w) {
            Some(p0) => p0,
            None => return o.tepi,
        };
        // the image of a small error of the pose, by differences (1 mm, 0.1 mrad)
        let mut j = nalgebra::SMatrix::<Real, 2, 6>::zeros();
        for i in 0..6 {
            let h: Real = if i < 3 { 1e-3 } else { 1e-4 };
            let mut d = [0.0 as Real; 15];
            d[i] = h;
            match self.proj(&crate::nav::boxplus(x, &d), c, pw, w) {
                Some(p1) => j.set_column(i, &((p1 - p0) / h)),
                None => return o.tepi,
            }
        }
        let s = j * pc * j.transpose();
        let (a, b, e) = (s[(0, 0)], s[(0, 1)], s[(1, 1)]);
        let lmax = 0.5 * (a + e) + (0.25 * (a - e) * (a - e) + b * b).max(0.0).sqrt();
        if !(lmax.is_finite() && lmax >= 0.0) {
            return o.tepi;
        }
        let tol = (o.tepi * o.tepi + o.tepi_u * o.tepi_u * lmax).sqrt();
        TEPIU[0].fetch_add(1, Relaxed);
        TEPIU[1].fetch_add((1e3 * tol) as u64, Relaxed);
        TEPIU[2].fetch_max((1e3 * tol) as u64, Relaxed);
        TEPIU[3].fetch_add((tol > 2.0 * o.tepi) as u64, Relaxed);
        tol
    }
    /// (PHTEPI) The host camera's observation of a point whose depth is still uncertain, in a new frame at the
    /// predicted state x. Whatever the depth, the point is on the curve that its homogeneous position (P, w) draws
    /// in the image as its inverse distance changes: (P + d ca, w + d), `ca` the centre of its host camera. The
    /// segment is that curve for w + d within PHTEPIK standard deviations `sr` of the estimator's value (0 .. rho_max
    /// while there is no standard deviation), nothing nearer than 1 / rho_max; PHTEPI px around it are allowed for the
    /// error of the predicted pose. The free alignment from the prediction is taken when it ends there. When it does
    /// not (or fails), the places of the segment are scored as in the search of a new point without stereo match,
    /// and the alignment starts again at the best one unless another place far from it scores as well; what ends off
    /// the segment again is not taken (Err(3)).
    #[allow(clippy::too_many_arguments)]
    pub fn obs_tepi(&self, x: &Nav, fid: i32, id: i32, pt: &PPt, pw: &V3, w: Real, ca: &V3, sr: Real, cn: &mut Cnt) -> Result<(Ob, V2, Real), usize> {
        use std::sync::atomic::Ordering::Relaxed;
        let o = self.o;
        let c = pt.hc;
        TEPI[0].fetch_add(1, Relaxed);
        // the segment: a polyline with steps of about 0.75 px
        let has_sd = sr > 0.0 && sr.is_finite();
        let (lo, hi) = if has_sd { ((w - o.tepi_k * sr).max(0.0), (w + o.tepi_k * sr).min(o.rho_max).max(0.0)) } else { (0.0, o.rho_max) };
        // (with a row-time model: the frame's state at the row time of the predicted place, as `obs_at` predicts; the
        // row changes by a few pixels along the segment, which moves that time by nothing that matters here)
        let xs = self.sh_nav(x, c, pw, w);
        let xr = xs.as_ref().unwrap_or(x);
        let at = |r: Real| self.proj(xr, c, &(pw + (r - w) * ca), r);
        let mut seg: Vec<V2> = Vec::new();
        let mut len = 0.0 as Real;
        let mut r = lo;
        while seg.len() < 300 {
            let px = match at(r) {
                Some(q) => q,
                None => break,
            };
            if let Some(b) = seg.last() {
                len += (px - b).norm();
            }
            seg.push(px);
            if r >= hi {
                break;
            }
            let px2 = match at(r + 1e-3) {
                Some(q) => q,
                None => break,
            };
            r = (r + 0.75 * 1e-3 / (px2 - px).norm().max(1e-6)).min(hi);
        }
        let tol = self.tepi_tol(xr, c, pw, w);
        TEPI[5].fetch_add(has_sd as u64, Relaxed);
        TEPI[6].fetch_add((1e3 * len) as u64, Relaxed);
        let dist = |p: &V2| -> Real {
            let mut d = Real::MAX;
            for k in 0..seg.len() {
                if k == 0 {
                    d = d.min((p - seg[0]).norm());
                } else {
                    let (b, s) = (seg[k - 1], seg[k] - seg[k - 1]);
                    let u = if s.norm_squared() > 1e-12 { ((p - b).dot(&s) / s.norm_squared()).max(0.0).min(1.0) } else { 0.0 };
                    d = d.min((p - (b + u * s)).norm());
                }
            }
            d
        };
        let mut scr = Cnt::default();
        let free = self.obs_at(x, fid, id, pt, pw, w, c, false, &mut scr, None);
        cn.traced += scr.traced;
        if seg.is_empty() {
            // (the point does not project: as before)
            return match free {
                Ok((ob, p, z, _)) => Ok((ob, p, z)),
                Err(e) => {
                    cn.why[e] += 1;
                    TEPI[4].fetch_add(1, Relaxed);
                    Err(e)
                }
            };
        }
        if let Ok((ob, p, z, _)) = &free {
            if dist(p) <= tol {
                TEPI[1].fetch_add(1, Relaxed);
                return Ok((ob.clone(), *p, *z));
            }
        }
        // the search along the segment
        let a = match self.warp(pt, x, c, pw, w) {
            Some(a) => a,
            None => {
                cn.why[0] += 1;
                TEPI[4].fetch_add(1, Relaxed);
                return Err(0);
            }
        };
        let (mut bz, mut bp) = (-1.0 as Real, seg[0]);
        let mut ss: Vec<(V2, Real)> = Vec::with_capacity(seg.len());
        for px in &seg {
            if let Some((_, z)) = self.score(c, &pt.t, &a, px, o.z - 0.3) {
                ss.push((*px, z));
                if z > bz {
                    bz = z;
                    bp = *px;
                }
            }
        }
        let amb = ss.iter().any(|s| (s.0 - bp).norm() > 3.0 && s.1 > bz - o.su);
        if bz >= o.z - 0.3 && !amb {
            let mut scr2 = Cnt::default();
            if let Ok((ob, p, z, _)) = self.obs_at(x, fid, id, pt, pw, w, c, false, &mut scr2, Some(bp)) {
                if dist(&p) <= tol {
                    TEPI[2].fetch_add(1, Relaxed);
                    return Ok((ob, p, z));
                }
            }
        }
        match free {
            Ok(_) => {
                cn.why[3] += 1;
                TEPI[3].fetch_add(1, Relaxed);
                Err(3)
            }
            Err(e) => {
                cn.why[e] += 1;
                TEPI[4].fetch_add(1, Relaxed);
                Err(e)
            }
        }
    }
    /// (PHEPI) The observation in the other camera `oc` of a live point whose host camera shows it at the pixel `ph`
    /// in this frame. The two cameras are rigid, so whatever the pose of the frame the point is on the epipolar curve
    /// of `ph` in `oc`: the host ray at the inverse distances 0 .. rho_max (nothing nearer than 1 / rho_max). The
    /// alignment starts on the curve at the point's current distance (not at the prediction from the pose), and one
    /// that ends farther than PHEPI px from the curve is not taken (Err(3)). Not with a row-time model (the two
    /// cameras then show the point at different times): the plain observation.
    #[allow(clippy::too_many_arguments)]
    pub fn obs_epi(&self, x: &Nav, fid: i32, id: i32, pt: &PPt, pw: &V3, w: Real, oc: usize, ph: &V2, cn: &mut Cnt) -> Result<(Ob, V2), usize> {
        let o = self.o;
        let hc = pt.hc;
        if self.sh.is_some() || hc >= 2 || oc >= 2 {
            return self.obs(x, fid, id, pt, pw, w, oc, true, cn);
        }
        use std::sync::atomic::Ordering::Relaxed;
        let (rc, tc) = (&self.w.rc, &self.w.tc);
        let ray = self.kbc(hc).unproj(ph);
        let r10 = rc[oc].transpose() * rc[hc];
        let t10 = rc[oc].transpose() * (tc[hc] - tc[oc]);
        let rr = r10 * ray;
        // the point's inverse distance along the host ray now: its direction in the host camera is q, its distance |q| / w
        let q = rc[hc].transpose() * (x.r.transpose() * (pw - w * x.p) - w * tc[hc]);
        let rho0 = (w * ray.norm() / q.norm().max(1e-9)).max(0.0).min(o.rho_max);
        let (start, ok) = self.kbc(oc).proj(&(rr + rho0 * t10));
        EPI_N.fetch_add(1, Relaxed);
        if !ok {
            EPI_LOST.fetch_add(1, Relaxed);
            return Err(0);
        }
        let (ob, p, _, _) = match self.obs_at(x, fid, id, pt, pw, w, oc, true, cn, Some(start)) {
            Ok(r) => r,
            Err(e) => {
                EPI_LOST.fetch_add(1, Relaxed);
                return Err(e);
            }
        };
        // distance of the aligned place from the curve (a polyline with steps of about 0.75 px)
        let mut d = Real::MAX;
        let mut rho = 0.0 as Real;
        let mut prev: Option<V2> = None;
        let mut k = 0;
        while k < 400 {
            let r = rho.min(o.rho_max);
            let (a, oka) = self.kbc(oc).proj(&(rr + r * t10));
            if !oka {
                break;
            }
            match prev {
                Some(b) => {
                    let s = a - b;
                    let u = if s.norm_squared() > 1e-12 { ((p - b).dot(&s) / s.norm_squared()).max(0.0).min(1.0) } else { 0.0 };
                    d = d.min((p - (b + u * s)).norm());
                }
                None => d = d.min((p - a).norm()),
            }
            if r >= o.rho_max {
                break;
            }
            let (a2, ok2) = self.kbc(oc).proj(&(rr + (r + 1e-3) * t10));
            if !ok2 {
                break;
            }
            prev = Some(a);
            rho = r + 0.75 * 1e-3 / (a2 - a).norm().max(1e-6);
            k += 1;
        }
        if d > o.epi {
            EPI_OFF.fetch_add(1, Relaxed);
            return Err(3);
        }
        EPI_D.fetch_add((1e3 * d) as u64, Relaxed);
        Ok((ob, p))
    }
    /// the other camera's observation of a new point, by search along its epipolar curve there (its depth then comes
    /// from the estimator's `init_depth` on the two observations): the observation (id -1) and the disparity
    /// against the point at infinity. The outcome is counted in `cn.si`.
    pub fn stereo_init(&self, pt: &PPt, cn: &mut Cnt) -> Option<(Ob, Real)> {
        self.stereo_init_c(pt, 1 - pt.hc, cn)
    }
    /// the same in camera `oc` ((RGB) with the RGB camera as the host camera or as `oc`: the two cameras show the
    /// point at different times, the host pixel at its row time `pt.dh`, a SLAM camera at the frame's stamp, the RGB
    /// camera at the row time of the place; the body's motion in between is that of `rsv`)
    pub fn stereo_init_c(&self, pt: &PPt, oc: usize, cn: &mut Cnt) -> Option<(Ob, Real)> {
        self.stereo_init_cr(pt, oc, cn).map(|(ob, d, _)| (ob, d))
    }
    /// `stereo_init_c`, with the inverse distance of the place found along the host ray (the sample of the search;
    /// BLURP)
    pub fn stereo_init_cr(&self, pt: &PPt, oc: usize, cn: &mut Cnt) -> Option<(Ob, Real, Real)> {
        let o = self.o;
        let hc = pt.hc; // host camera; oc: the other one
        let (rc, tc) = (&self.w.rc, &self.w.tc);
        // (an auxiliary camera as the host camera or as `oc`; with a time model, the two cameras show the point at
        // different times)
        let ax = if hc >= 2 { hc } else if oc >= 2 { oc } else { usize::MAX };
        let rsx = if ax != usize::MAX { self.rv(ax) } else { None };
        if ax != usize::MAX && (!self.ha[ax] || (self.w.tm.c[ax].on && rsx.is_none())) {
            return None;
        }
        let r10 = match rsx {
            // with the body's rotation between the host pixel's time and the other camera's centre time
            Some(rv) => {
                let d1 = if oc >= 2 { rv.t0 } else { 0.0 };
                rc[oc].transpose() * (rv.pose(d1).0.transpose() * rv.pose(pt.dh).0) * rc[hc]
            }
            None => rc[oc].transpose() * rc[hc],
        };
        let t10 = rc[oc].transpose() * (tc[hc] - tc[oc]);
        macro_rules! si {
            ($k:expr) => {{
                cn.si[$k] += 1;
                return None;
            }};
        }
        struct S {
            px: V2,
            z: Real, // zncc at level 0
            s: Real, // score used to compare places (mean over pyramid levels when PHSML > 0)
            rho: Real, // (BLURP) inverse distance along the host ray
        }
        let mut ss: Vec<S> = Vec::new();
        let mut rho = 0.0 as Real;
        let mut i2 = M2::identity();
        if o.swarp {
            // cameras that are rotated against each other (Project Aria): the patch as the other camera sees it, from
            // the rays of the patch corners at infinity
            let mut q = [V2::zeros(); 3];
            for j in 0..3 {
                let (px, ok) = self.kbc(oc).proj(&(r10 * pt.ray[j]));
                if !ok {
                    si!(1);
                }
                q[j] = px;
            }
            let c0 = (q[1] - q[0]) / PHD;
            let c1 = (q[2] - q[0]) / PHD;
            i2 = M2::new(c0.x, c1.x, c0.y, c1.y);
            let det = i2.determinant();
            if !(det > 0.25 && det < 4.0 && i2.norm() < 3.0) {
                si!(1);
            }
        }
        // (PLS) the two cameras show the point at different times (rows, exposures): a point of the host ray with
        // inverse distance rho, X = Rc_h ray + rho t_h in the body at the host's row time, is
        // Exp(-w dl) (X - rho v_b dl) in the body at the other camera's, dl = d(row there) - d_host. The row is that
        // of the place `at` (the curve without the model, or the measured place).
        let sh = self.sh.as_ref();
        let u1 = match sh {
            Some(_) if oc < 2 => {
                let (pi, ok) = self.kbc(oc).proj(&(r10 * pt.ray[0]));
                if ok {
                    self.sh_speed(oc, &(r10 * pt.ray[0]), &pi)
                } else {
                    0.0
                }
            }
            _ => 0.0,
        };
        let shifted = |rho: Real, at: &V2| -> (V2, bool) {
            if let Some(rv) = rsx {
                // (timing.rs) from the body at the host pixel's time to the body at the other camera's time
                let d1 = if oc >= 2 {
                    rv.tau(at.y)
                } else {
                    match sh {
                        Some(s) => self.w.pls_d_px(s, oc, at, u1),
                        None => 0.0,
                    }
                };
                let xb = rc[hc] * pt.ray[0] + rho * tc[hc];
                let yb = rv.rel(pt.dh, d1, &xb, rho);
                return self.kbc(oc).proj(&(rc[oc].transpose() * (yb - rho * tc[oc])));
            }
            match sh {
                None => (*at, true),
                Some(s) => {
                    let dl = self.w.pls_d_px(s, oc, at, u1) - pt.dh;
                    let xb = rc[hc] * pt.ray[0] + rho * tc[hc];
                    let yb = s.rel(pt.dh, pt.dh + dl, &xb, rho);
                    self.kbc(oc).proj(&(rc[oc].transpose() * (yb - rho * tc[oc])))
                }
            }
        };
        let mut k = 0;
        while k < 200 && rho <= o.rho_max {
            let (px, ok) = self.kbc(oc).proj(&(r10 * pt.ray[0] + rho * t10));
            if !ok {
                break;
            }
            let (px2, ok2) = self.kbc(oc).proj(&(r10 * pt.ray[0] + (rho + 1e-3) * t10));
            if !ok2 {
                break;
            }
            // (PLS: the place on the curve at the other camera's row time; the step along the curve as without)
            let (pxs, oks) = shifted(rho, &px);
            if !oks {
                break;
            }
            let (px0, px) = (px, pxs);
            // (a 5x5 patch often repeats along the curve; the coarser levels tell the places apart)
            if let Some((z, sc)) = self.score(oc, &pt.t, &i2, &px, o.sz - 0.3) {
                ss.push(S { px, z, s: sc, rho });
            }
            rho += 0.75 * 1e-3 / (px2 - px0).norm().max(1e-6);
            k += 1;
        }
        let mut best: Option<usize> = None;
        for (k, s) in ss.iter().enumerate() {
            if s.z >= o.sz && best.map_or(true, |b| s.s > ss[b].s) {
                best = Some(k);
            }
        }
        let best = match best {
            Some(b) => b,
            None => si!(1),
        };
        for s in &ss {
            if (s.px - ss[best].px).norm() > 3.0 && s.s > ss[best].s - o.su {
                si!(2); // ambiguous along the epipolar curve
            }
        }
        let mut p = ss[best].px;
        let out = match align(self.curc(oc), self.pat, &pt.t, &i2, &mut p, 0, o.floor) {
            Some(out) => out,
            None => si!(3),
        };
        if out.zncc < o.z || (p - ss[best].px).norm() > 2.0 {
            si!(3);
        }
        if sqrt_info(&out.h, o.sig, o.min).norm() < 1e-3 {
            si!(4);
        }
        let z = match self.to_est(&p, oc) {
            Some(z) => z,
            None => si!(3),
        };
        // (PHW2) the direction weight of the patch
        let wm = if o.w2 {
            match self.w2(&out.h, &p, oc) {
                Ok(m) => m,
                Err(()) => si!(3),
            }
        } else {
            None
        };
        // (PHBLURW)
        let wm = if o.blur_w > 0.0 { self.blur_wm(wm, &p, oc) } else { wm };
        cn.si[0] += 1;
        let (pinf, ok) = self.kbc(oc).proj(&(r10 * pt.ray[0]));
        // (PLS: the point at infinity at the row time of the measured place)
        let (pinf, ok) = if ok && (sh.is_some() || rsx.is_some()) { shifted(0.0, &p) } else { (pinf, ok) };
        let disp = if ok { (p - pinf).norm() } else { 0.0 };
        let (wt, rf) = if oc >= 2 { (o.w * o.aux[oc].w, rsx.map_or(crate::timing::NORS, |rv| rv.rf(p.y))) } else { (o.w, crate::timing::NORS) };
        if super::obs_h_on() {
            super::obs_h_put(oc, &z, &out.h);
        }
        Some((Ob { id: -1, cam: oc, z, w: wt, gi: crate::calx::NOGZ, pi: crate::pls::NOPLS, rf, fid: -1, wm }, disp, ss[best].rho))
    }
}

/// a live or kept point in the tracking of a frame
pub(super) struct Tr {
    pub(super) id: i32,
    /// 0 gone, 2 to align, 3 aligned, 4 lost, 5 dormant (to try), 6 dormant, 7 dormant in its retry window (PHRETRY,
    /// to try)
    pub(super) st: u8,
    /// camera of px
    pub(super) pc: usize,
    reacq: bool,
    pub(super) px: V2,
    pub(super) obs: Vec<Ob>,
    pub(super) st1: bool,
    /// its depth is known to the estimator; it has rows there
    pub(super) known: bool,
    has_rows: bool,
    /// (PHTEPI) standard deviation of the point's inverse distance (0: none yet), centre of its host camera
    pub(super) sr: Real,
    pub(super) ca: V3,
    pub(super) p: V3,
    pub(super) w: Real,
    pub(super) cn: Cnt,
    pub(super) xcam: i64,
    tried2: i64,
    /// (auxiliary cameras, by camera) observations in its image of a point of a primary camera; of a point of its
    /// image: there, in the primary cameras
    n2: [[i64; 3]; crate::MAXCAM],
    /// (PHRENEW) correlation of the accepted alignment in the template's camera (NaN: none)
    zh: Real,
    /// (PHRETRY) found by the retry; its tries, alignments accepted, refused by the distance limit
    rt: bool,
    rtc: [i64; 3],
    /// (HISTREHOST) a re-hosted kept point: the keyframe it was kept in (its group in the consensus); -1: not one
    grp: i32,
    /// (stereo) the pixel of its observation in the other camera (with `st1`)
    px1: V2,
    /// a dormant point hosted in a keyrig (not a re-hosted one); a point hosted in a keyrig or re-hosted (`kr`)
    hh: bool,
    kr: bool,
    /// (HISTID) the identification of a dormant point of a keyrig with a live point (`Tr::id`): evaluated in this
    /// frame, the pending state after it, the pair when it reached the persistence; found by it (`idf`); the live
    /// point to be retired (`retire`); pairs considered, alignments, accepted by appearance, refused by the alignment's
    /// tests (projection/warp, off image or failed, zncc, moved too far, no information), ended too far from the live
    /// point's pixel
    idu: bool,
    idp: IdPend,
    idr: Option<IdHit>,
    idf: bool,
    retire: bool,
    idc: [i64; 9],
    /// (BLURP) the point gate's decisions in this frame: camera, case (0 followed, 1 made on it), predicted blur (px),
    /// outcome (0 passed, 1 skipped, `BLUR_NOPROJ` / `BLUR_NOTAB` not predicted)
    bl: Vec<(usize, u8, f32, u8)>,
}

/// (BLURP; RGBBLURP) the point gate before the alignment of the point (P, w) in the auxiliary camera c: its predicted
/// blur (`View::aux_blur`) recorded with the case (0 a point of a primary camera followed into the image, 1 a point
/// made on it); true: longer than the camera's threshold, the point is not aligned there in this frame (a point that
/// cannot be predicted is aligned as without the gate)
fn blur_gate(v: &View, x: &Nav, c: usize, p: &V3, w: Real, case: u8, rec: &mut Vec<(usize, u8, f32, u8)>) -> bool {
    match v.aux_blur(x, c, p, w) {
        Ok(b) => {
            let skip = b > v.o.aux[c].blurp && !v.blur_exempt(c);
            rec.push((c, case, b as f32, skip as u8));
            skip
        }
        Err(k) => {
            rec.push((c, case, f32::NAN, k));
            false
        }
    }
}

/// (HISTID) a live point that may identify a dormant point of a keyrig: camera, pixel, identifier, frame of creation
#[derive(Clone, Copy, Debug)]
pub(super) struct IdLive {
    pub(super) c: usize,
    pub(super) px: V2,
    pub(super) id: i32,
    pub(super) born: i32,
}

/// (HISTID) a pair that reached the persistence in this frame: the live point, camera, observation of the dormant
/// point, its aligned pixel, correlation, offset from its prediction, distance from the live point's pixel, frames
/// since the loss, consecutive frames
#[derive(Clone, Debug)]
pub(super) struct IdHit {
    b: i32,
    c: usize,
    ob: Ob,
    px: V2,
    z: Real,
    off: V2,
    db: Real,
    gap: i32,
    n: i32,
}

/// (HISTID) the live points within `r` px of the predictions (`pred` by camera; None: not predicted there) of a dormant
/// point lost in frame `lost`, born after that frame: (distance, index in `live`), nearest first (ties: camera, then
/// the order of `live`)
pub(super) fn id_cands(pred: &[Option<V2>], live: &[IdLive], lost: i32, r: Real) -> Vec<(Real, usize)> {
    let mut v: Vec<(Real, usize)> = Vec::new();
    for (k, b) in live.iter().enumerate() {
        if b.born <= lost {
            continue;
        }
        if let Some(Some(p)) = pred.get(b.c) {
            let d = (b.px - p).norm();
            if d <= r {
                v.push((d, k));
            }
        }
    }
    v.sort_by(|a, b| a.0.partial_cmp(&b.0).unwrap_or(std::cmp::Ordering::Equal).then(live[a.1].c.cmp(&live[b.1].c)).then(a.1.cmp(&b.1)));
    v
}

/// (HISTID) the persistence of a pair: `prev` the pending state, `pass` the live point, camera and offset (aligned -
/// predicted pixel of the dormant point) of the pair that passed in frame `fid` (None: none passed). The pair counts
/// on when it is the pending one, in the same camera, passed in the previous frame and its offset is within `s` px of
/// the offset at its first frame; otherwise it starts again (count 1) from this frame. The new state and whether it
/// has passed in `n` consecutive frames.
pub(super) fn id_step(prev: &IdPend, fid: i32, pass: Option<(i32, usize, V2)>, n: i32, s: Real) -> (IdPend, bool) {
    let (b, c, off) = match pass {
        Some(x) => x,
        None => return (IdPend::NONE, false),
    };
    let next = if prev.b == b && prev.c == c && prev.fr == fid - 1 && (off - prev.off0).norm() <= s {
        IdPend { b, c, n: prev.n + 1, fr: fid, off0: prev.off0 }
    } else {
        IdPend { b, c, n: 1, fr: fid, off0: off }
    };
    (next, next.n >= n)
}

/// (HISTID) one live point for one dormant point: of the pairs that reached the persistence in a frame (index of the
/// dormant point, live point, distance of the aligned pixel from the live point's), the one of each live point with
/// the smallest distance (ties: the smaller index) wins; true for the winners, in the order given
pub(super) fn id_resolve(hits: &[(usize, i32, Real)]) -> Vec<bool> {
    hits.iter()
        .map(|&(i, b, d)| !hits.iter().any(|&(j, b2, d2)| b2 == b && (d2 < d || (d2 == d && j < i))))
        .collect()
}

/// (HIST) the bin of a find of a point of a keyrig by frames since its loss: < 10, 10-19, 20-49, 50-99, 100-299, >= 300
pub(super) fn id_gap_bin(gap: i32) -> usize {
    match gap {
        i32::MIN..=9 => 0,
        10..=19 => 1,
        20..=49 => 2,
        50..=99 => 3,
        100..=299 => 4,
        _ => 5,
    }
}

/// the checks of a new-point candidate (template, corner test, stereo search)
pub(super) struct Nc {
    pub(super) q: PPt,
    /// 0 dropped silently, 1 not corner-like, 2 (auxiliary camera) not found in the anchor camera, 3 complete, 4
    /// (BLURP) skipped by the point gate
    pub(super) st: u8,
    pub(super) so: Option<Ob>,
    pub(super) z: V2,
    pub(super) cn: Cnt,
    /// (a point of an auxiliary camera) its observation in the partner camera (`so`: in the anchor camera)
    pub(super) so2: Option<Ob>,
    /// (BLURP) its predicted blur in the auxiliary camera's image (px), and the gate's outcome: 0 passed, 1 skipped,
    /// `BLUR_NOPROJ` / `BLUR_NOTAB` not predicted (timing.rs), 255 the gate off
    pub(super) bl: Real,
    pub(super) blx: u8,
}

/// the checks of a new-point candidate at pixel u of camera hc_n in frame `fid` (template, corner test, stereo
/// search), and whether the corner test found it not corner-like; `corn` false (SEMSHORT successors): that test does
/// not refuse it
#[allow(clippy::too_many_arguments)]
fn new_cand(v: &View, x: &Nav, w: &Win, fid: i32, hc_n: usize, rn_on: bool, u: V2, corn: bool) -> (Nc, bool) {
    let o = *v.o;
    let mut ncorn = false;
    let mut nc = Nc { q: PPt::default(), st: 0, so: None, z: V2::zeros(), cn: Cnt::default(), so2: None, bl: Real::NAN, blx: 255 };
    let thr = if hc_n >= 2 { o.aux[hc_n].blurp } else { 0.0 };
    if thr > 0.0 {
        // (BLURP; RGBBLURP) before the template: the point's distance is not known yet, the blur at infinity (rotation
        // alone; the direction of the pixel at its row time)
        nc.blx = crate::timing::BLUR_NOTAB;
        if let Some(rv) = v.rv(hc_n) {
            let d = rv.nav(x, rv.tau(u.y)).r * (w.rc[hc_n] * v.kbc(hc_n).unproj(&u));
            match v.aux_blur(x, hc_n, &d, 0.0) {
                Ok(b) => {
                    nc.bl = b;
                    nc.blx = 0;
                    if b > thr && !v.blur_exempt(hc_n) {
                        nc.blx = 1;
                        nc.st = 4;
                        return (nc, ncorn);
                    }
                }
                Err(k) => nc.blx = k,
            }
        }
    }
    let q = &mut nc.q;
    q.u = u;
    q.hc = hc_n;
    match make_template(v.curc(hc_n), v.pat, &q.u) {
        Some(t) => q.t = t,
        None => return (nc, ncorn),
    }
    if o.xblur && hc_n < 2 {
        // (PHXBLUR) the patch with margin and the host's smear (none at the border: plain alignment)
        if let (Some(tm), Some(vh)) = (make_patch(&v.curc(hc_n)[0], &q.u, v.pat.r + o.xb_m), v.smear(hc_n, &q.u)) {
            q.tm = tm;
            q.vh = vh;
        }
    }
    if rn_on && hc_n < 2 && q.tm.is_empty() {
        // (PHRENEW) the smear of the template's frame, for the decision (NaN: unknown)
        q.vh = v.smear(hc_n, &q.u).unwrap_or(V2::new(Real::NAN, Real::NAN));
    }
    if o.corn > 0.0 {
        // corner-like points only: both directions of the patch gradient carry information
        // (PHSATMASK: the floor scales with the samples kept; without it nk is the pattern's size)
        let (li, nk) = match linearize_at_n(&v.curc(hc_n)[0], v.pat, &q.t[0], &M2::identity(), &q.u) {
            Some(x) => x,
            None => return (nc, ncorn),
        };
        let (lam, _) = eig2(&li.h);
        if lam[0] < o.corn * lam[1] || lam[0] < o.floor * nk as Real {
            ncorn = true;
            if corn {
                nc.st = 1;
                return (nc, ncorn);
            }
        }
    }
    q.ray[0] = v.kbc(hc_n).unproj(&q.u);
    if o.hor_el > -90.0 {
        let dw = x.r * (w.rc[hc_n] * q.ray[0]);
        if dw.z > (o.hor_el * crate::consts::PI / 180.0).sin() * dw.norm() {
            return (nc, ncorn);
        }
    }
    match v.to_est(&q.u, hc_n) {
        Some(z) => nc.z = z,
        None => return (nc, ncorn),
    }
    q.ray[1] = v.kbc(hc_n).unproj(&(q.u + V2::new(PHD, 0.0)));
    q.ray[2] = v.kbc(hc_n).unproj(&(q.u + V2::new(0.0, PHD)));
    q.rh = x.r * w.rc[hc_n];
    q.ph = x.p + x.r * w.tc[hc_n];
    if hc_n >= 2 {
        // (an auxiliary camera with a time model: at the row time of the host pixel)
        if let Some(rv) = v.rv(hc_n) {
            q.dh = rv.tau(q.u.y);
            let xs = rv.nav(x, q.dh);
            q.rh = xs.r * w.rc[hc_n];
            q.ph = xs.p + xs.r * w.tc[hc_n];
        }
    } else if let Some(sh) = v.sh.as_ref() {
        // (PLS) the host camera at the row time of the host pixel
        q.dh = w.pls_d_px(sh, hc_n, &q.u, v.sh_speed(hc_n, &q.ray[0], &q.u));
        let xs = sh.nav(x, q.dh);
        q.rh = xs.r * w.rc[hc_n];
        q.ph = xs.p + xs.r * w.tc[hc_n];
    }
    q.born = fid;
    q.seen = fid;
    let mut disp = 0.0;
    if hc_n >= 2 {
        // (its observations in the primary cameras: the anchor (RGB=1: the left SLAM camera, next to the RGB camera;
        // the estimator hosts the point there) is required, the partner gives the distance)
        let a = o.aux[hc_n];
        let mut scr = Cnt::default();
        match v.stereo_init_c(q, a.anchor, &mut scr) {
            Some((ob, _)) => nc.so = Some(ob),
            None => {
                if a.host < 2 {
                    nc.st = 2;
                    return (nc, ncorn);
                }
            }
        }
        if a.partner >= 0 {
            if let Some((ob, d, rho)) = v.stereo_init_cr(q, a.partner as usize, &mut scr) {
                nc.so2 = Some(ob);
                disp = d;
                q.stereo = true;
                if thr > 0.0 {
                    // (BLURP) the distance found in the partner camera: the test again with it (BLURTE: not in an
                    // image exposed at or under it, as at the first test)
                    if let Ok(b) = v.aux_blur(x, hc_n, &(q.rh * q.ray[0] + rho * q.ph), rho) {
                        nc.bl = b;
                        nc.blx = 0;
                        if b > thr && !v.blur_exempt(hc_n) {
                            nc.blx = 1;
                            nc.st = 4;
                            return (nc, ncorn);
                        }
                    }
                }
            }
        }
    } else if o.stereo != 0 {
        if let Some((ob, d)) = v.stereo_init(q, &mut nc.cn) {
            nc.so = Some(ob);
            disp = d;
            q.stereo = true;
        }
    }
    q.cls = if q.stereo {
        if disp >= o.near_d {
            0
        } else {
            1
        }
    } else {
        2
    };
    nc.st = 3;
    (nc, ncorn)
}

fn is_far(pt: &BTreeMap<i32, Pt>, id: i32, q: &PPt, now: i32) -> bool {
    if q.cls == 1 {
        return true;
    }
    if !(q.cls == 2 && now - q.born > 5) {
        return false;
    }
    pt.get(&id).map_or(false, |p| p.f[2].abs() < 0.02)
}

/// the pyramid of camera c of an image file, None if it cannot be read
fn load_pyr(dir: &str, c: usize, file: &str, gamma: bool, lev: i32) -> Option<Vec<Img>> {
    img::load_cam(dir, c, file, gamma).map(|im| img::pyramid_fe(im, lev))
}

/// cell of a pixel in the occupancy grid
fn cell_of(px: &V2, cell: i32, cw: i32, ch: i32) -> usize {
    let cx = (cw - 1).min(0.max(px.x as i32 / cell));
    let cy = (ch - 1).min(0.max(px.y as i32 / cell));
    (cy * cw + cx) as usize
}

/// (HISTREHOST) the consensus of the re-hosted kept points found in a frame, group by group (a group: the keyframe the
/// points were kept in; `offs`: index, group, offset aligned - predicted): a group of at least `n_min` points keeps
/// those within `cons` px of its median offset (the median as for the points of the keyrigs), a smaller group none.
/// The indices kept, the number of groups with a consensus.
pub(super) fn group_consensus(offs: &[(usize, i32, V2)], n_min: i32, cons: Real) -> (Vec<usize>, i64) {
    let mut grp: BTreeMap<i32, Vec<(usize, V2)>> = BTreeMap::new();
    for &(i, g, d) in offs {
        grp.entry(g).or_default().push((i, d));
    }
    let (mut kept, mut ng) = (Vec::new(), 0i64);
    for v in grp.values() {
        if (v.len() as i32) < n_min || v.is_empty() {
            continue;
        }
        let med = |k: usize| -> Real {
            let mut s: Vec<Real> = v.iter().map(|o| o.1[k]).collect();
            s.sort_by(|a, b| a.partial_cmp(b).unwrap_or(std::cmp::Ordering::Equal));
            s[s.len() / 2]
        };
        let m = V2::new(med(0), med(1));
        kept.extend(v.iter().filter(|(_, d)| (d - m).norm() <= cons).map(|(i, _)| *i));
        ng += 1;
    }
    (kept, ng)
}

/// `last_fr` of a point that becomes dormant (last seen in `seen`): with REACQ as without PHRETRY (HIST: `seen`, the
/// estimator's keyrig logic decides; otherwise `seen` + GAPMAX); without REACQ (dormant only for the retry) `seen`,
/// what dropping it would have set. PHRETRY does not change `last_fr`: it also decides when the estimator processes
/// the point's old observations (slide.rs, EARLY) and when it may keep it for a keyrig (hist.rs `hist_mark`, which
/// the anchoring and the adoption of keyrigs follow); the point is held through the retry window by the estimator's
/// removal test alone (`Photo::is_rt`, slide.rs `gone_pt`)
pub(super) fn rt_lost(o: &Opts, hist: bool, seen: i32) -> i32 {
    if o.reacq == 0 {
        seen
    } else if hist {
        seen
    } else {
        seen + o.gap_max
    }
}

/// (PHRETRY) the bin of a find by frames since the loss: 1, 2, 3-4, 5-8, more
pub(super) fn rt_age_bin(age: i32) -> usize {
    match age {
        i32::MIN..=1 => 0,
        2 => 1,
        3..=4 => 2,
        5..=8 => 3,
        _ => 4,
    }
}

impl Photo {
    /// `photoTrack`: observations of the new frame f (state after the inertial prediction; not yet in the window),
    /// appended to obs
    pub(crate) fn track(&mut self, w: &Win, pt: &BTreeMap<i32, Pt>, dead: &BTreeSet<i32>, last_fr: &mut Vec<i32>, f: &Fr, obs: &mut Vec<Ob>) {
        let _tic = Tic::new("p:photo");
        self.mask_at(f.t);
        self.re_now.clear();
        self.rn.now.clear();
        self.have = false;
        if self.mode == 2 {
            obs.clear();
        }
        if f.id < 0 || f.id as usize >= self.file.len() || self.file[f.id as usize].is_empty() {
            self.no_img += 1;
            return;
        }
        let fidx = f.id as usize;
        let o = self.o;
        let nt = rayon::current_num_threads();
        let mut rd_ok = [true, true];
        let tp = Tic::new("p:photo:load");
        let mut have_best = false;
        let (mut cell_b, mut cell_b1): (Vec<Cand>, Vec<Cand>) = (Vec::new(), Vec::new());
        let n_img: usize = if o.stereo != 0 || o.cams > 1 || o.xfollow || o.reacq != 0 || o.rt_n > 0 { 2 } else { 1 };
        let gpu = self.on_gpu();
        // (auxiliary cameras) the record of each one's stream that goes with this frame (-1: none), pyramids, cells
        let auxc: Vec<usize> = if gpu { Vec::new() } else { o.auxc[..o.naux].to_vec() };
        let mut ai = [-1i32; crate::MAXCAM];
        for &c in &auxc {
            ai[c] = self.aux_rec(c, fidx);
        }
        let mut havea = [false; crate::MAXCAM];
        let mut cell_ba: Vec<Vec<Cand>> = vec![Vec::new(); crate::MAXCAM];
        if gpu {
            // GPU path: decoded here, pyramids and cells on the device (fe_gpu.rs)
            #[cfg(feature = "cuda")]
            self.load_gpu(f, n_img, &mut rd_ok);
        } else if self.pre.is_some() && self.pre_id == f.id {
            // decoded, with pyramids and per-cell candidates, by the background task started at the previous frame
            let mut r = self.pre.take().unwrap().join().expect("the image thread failed");
            for c in 0..n_img {
                rd_ok[c] = r.ok[c];
                self.cur[c] = std::mem::take(&mut r.pyr[c]);
            }
            cell_b = r.best;
            cell_b1 = r.best1;
            have_best = r.have_best;
            for &c in &auxc {
                if ai[c] >= 0 && r.oka[c] {
                    self.cura[c] = std::mem::take(&mut r.pyra[c]);
                    cell_ba[c] = std::mem::take(&mut r.besta[c]);
                    havea[c] = true;
                    self.ta[c] += r.ta[c];
                }
            }
        } else {
            if let Some(h) = self.pre.take() {
                let _ = h.join();
            }
            let (dir, file) = (&self.dir, &self.file[fidx]);
            let ld = |c: usize| load_pyr(dir, c, file, o.gamma, o.lev);
            let (p0, p1) = if n_img > 1 && nt > 1 {
                rayon::join(|| ld(0), || ld(1))
            } else {
                (ld(0), if n_img > 1 { ld(1) } else { None })
            };
            for (c, p) in [p0, p1].into_iter().enumerate().take(n_img) {
                match p {
                    Some(p) => self.cur[c] = p,
                    None => rd_ok[c] = false,
                }
            }
            for &c in &auxc {
                if ai[c] < 0 {
                    continue;
                }
                let t0 = std::time::Instant::now();
                if let Some(im) = img::load_aux(&self.srca[c], ai[c], &self.aux_file(c, fidx), o.aux[c].lev, o.gamma, o.aux[c].fast) {
                    self.cura[c] = img::pyramid_fe(im, o.lev);
                    havea[c] = true;
                }
                self.ta[c] += t0.elapsed().as_secs_f64();
            }
        }
        if !gpu && o.prefetch && fidx + 1 < self.file.len() && !self.file[fidx + 1].is_empty() {
            self.pre_id = f.id + 1;
            let (dir, file) = (self.dir.clone(), self.file[fidx + 1].clone());
            let (c0, c1) = ((self.kb[0].cx, self.kb[0].cy), (self.kb[1].cx, self.kb[1].cy));
            // (auxiliary cameras) camera, source, record, file, image centre
            let jobs: Vec<(usize, String, i32, String, (Real, Real))> = o.auxc[..o.naux].iter().map(|&c| (c, self.srca[c].clone(), self.aux_rec(c, fidx + 1), self.aux_file(c, fidx + 1), (self.kba[c].cx, self.kba[c].cy))).collect();
            self.pre = Some(std::thread::spawn(move || {
                let mut r = PhPre { pyra: vec![Vec::new(); crate::MAXCAM], besta: vec![Vec::new(); crate::MAXCAM], ..Default::default() };
                for (c, src, i, file, cc) in &jobs {
                    // the image of the auxiliary camera c of the next frame
                    if *i < 0 {
                        continue;
                    }
                    let a = o.aux[*c];
                    let t0 = std::time::Instant::now();
                    if let Some(im) = img::load_aux(src, *i, file, a.lev, o.gamma, a.fast) {
                        r.pyra[*c] = img::pyramid_fe(im, o.lev);
                        r.oka[*c] = true;
                        r.ta[*c] = t0.elapsed().as_secs_f64();
                        if (a.use_ & 2) != 0 {
                            r.besta[*c] = cell_best(&r.pyra[*c][0], o.cell, o.grad, cc.0, cc.1, a.max_r, 14, o.block_thr);
                        }
                    }
                }
                for c in 0..n_img {
                    if let Some(p) = load_pyr(&dir, c, &file, o.gamma, o.lev) {
                        r.pyr[c] = p;
                        r.ok[c] = true;
                    }
                }
                if r.ok[0] {
                    r.best = cell_best(&r.pyr[0][0], o.cell, o.grad, c0.0, c0.1, o.max_r, 14, o.block_thr);
                    r.have_best = true;
                }
                if o.cams > 1 && r.ok[1] {
                    r.best1 = cell_best(&r.pyr[1][0], o.cell, o.grad, c1.0, c1.1, o.max_r, 14, o.block_thr);
                }
                r
            }));
        }
        drop(tp);
        for c in 0..n_img {
            if !rd_ok[c] {
                eprintln!("photo: cannot read image {} cam {}", self.file[fidx], c);
                self.no_img += 1;
                return;
            }
        }
        self.have = true;
        for c in 0..n_img {
            self.cur_fid[c] = f.id;
        }
        let tp = Tic::new("p:photo:track");
        let x = &f.x;
        let dl = w.dense_delta();
        #[allow(unused_mut)]
        let (mut wi, mut hi) = (0i32, 0i32);
        #[cfg(feature = "cuda")]
        if let Some(g) = self.gpu.as_ref() {
            let (a, b) = g.dims(0);
            wi = a as i32;
            hi = b as i32;
        }
        if !gpu {
            wi = self.cur[0][0].w as i32;
            hi = self.cur[0][0].h as i32;
        }
        // (PHMASK) a mask of another size than the images is that of another camera
        for c in 0..2 {
            let d = o.mask.d[c];
            if !d.is_empty() && (o.mask.w as i32 != wi || d.len() as i32 != wi * hi) {
                eprintln!("PHMASK: the mask of camera {} is {} x {}, the images are {} x {}", c, o.mask.w, d.len() / o.mask.w.max(1), wi, hi);
                std::process::exit(1);
            }
        }
        let (cw, ch) = ((wi + o.cell - 1) / o.cell, (hi + o.cell - 1) / o.cell);
        let mut occ = vec![0u8; (cw * ch) as usize];
        let mut occ1 = vec![0u8; if o.cams > 1 { (cw * ch) as usize } else { 0 }];
        let mut tracked = 0i32;
        let mut tracked_c = [0i32; 2];
        // (auxiliary cameras) the image of each in this frame: its grid of cells, the points made on it that are
        // tracked, the body's motion around the stamp (a camera with a time model)
        self.havea = havea;
        let mut geo = [(0i32, 0i32, 0i32, 0i32); crate::MAXCAM];
        let mut occa: Vec<Vec<u8>> = vec![Vec::new(); crate::MAXCAM];
        let mut rsv: Vec<Option<crate::timing::RsView>> = vec![None; crate::MAXCAM];
        for &c in &o.auxc[..o.naux] {
            if !havea[c] {
                self.cura[c].clear();
                continue;
            }
            let (wa, ha) = (self.cura[c][0].w as i32, self.cura[c][0].h as i32);
            geo[c] = (wa, ha, (wa + o.cell - 1) / o.cell, (ha + o.cell - 1) / o.cell);
            occa[c] = vec![0u8; (geo[c].2 * geo[c].3) as usize];
            rsv[c] = w.rs_view(f, c, o.aux[c].lev);
        }
        let mut trackeda = [0i32; crate::MAXCAM];
        let mut n2 = [[0i64; 3]; crate::MAXCAM];
        let mut n_newa = [0i64; crate::MAXCAM];
        // (BLURP) the point gate's decisions of this frame (camera, case, blur, skipped), in id order, then the new
        // candidates in the order they are taken
        let mut fb: Vec<(usize, u8, f32, u8)> = Vec::new();
        let cos_re = (o.re_ang * crate::consts::PI / 180.0).cos();
        {
            // alignment of the live points: independent of each other, done in parallel; merged in id order
            let tprep = Tic::new("p:trk:prep");
            let mut tr: Vec<Tr> = Vec::with_capacity(self.pp.len());
            let mut qs: Vec<&PPt> = Vec::with_capacity(self.pp.len());
            for (&id, q) in &self.pp {
                let mut t = Tr { id, st: 0, pc: 0, reacq: false, px: V2::zeros(), obs: Vec::new(), st1: false, known: false, has_rows: false, sr: 0.0, ca: V3::zeros(), p: V3::zeros(), w: 0.0, cn: Cnt::default(), xcam: 0, tried2: 0, n2: [[0; 3]; crate::MAXCAM], zh: Real::NAN, rt: false, rtc: [0; 3], grp: -1, px1: V2::zeros(), hh: false, kr: false, idu: false, idp: IdPend::NONE, idr: None, idf: false, retire: false, idc: [0; 9], bl: Vec::new() };
                match pt.get(&id) {
                    Some(p) if !dead.contains(&id) => {
                        t.kr = p.hh >= 0 || p.rk >= 0;
                        if q.dorm && q.rt && o.rt_n > 0 && f.id - q.lost_fr >= 1 && f.id - q.lost_fr <= o.rt_n {
                            // (PHRETRY) in its retry window: tried wherever the estimator puts it now
                            let (pw, ww) = ph_world(w, p, &ph_value(w, p, &dl));
                            t.p = pw;
                            t.w = ww;
                            t.st = if ww > 1e-4 { 7 } else { 6 };
                        } else if q.dorm {
                            // (HIST) kept as long as the estimator keeps the point; looked for when a keyrig hosts it
                            let hk = w.hist.o.on && (p.keep || p.hh >= 0);
                            t.st = if !hk && f.id - q.seen > o.gap_max { 0 } else { 6 };
                            // (HISTREHOST: and the re-hosted kept points, `rk`)
                            let try2 = if w.hist.o.on { (p.hh >= 0 || p.rk >= 0) && p.refs.is_empty() && f.id - q.lost_fr >= o.re_min_age2.max(w.hist.o.gap_min) } else { (o.reacq & 2) != 0 && f.id - q.lost_fr >= o.re_min_age2 };
                            if p.hh < 0 {
                                t.grp = p.rk;
                            }
                            t.hh = p.hh >= 0 && p.rk < 0;
                            if t.st == 6 && try2 {
                                // REACQ=2: where the estimator puts it now, if it is seen from about the direction
                                // and distance of its template
                                let (pw, ww) = ph_world(w, p, &ph_value(w, p, &dl));
                                t.p = pw;
                                t.w = ww;
                                if ww > 1e-4 {
                                    let pe = pw / ww;
                                    let v0 = pe - q.ph;
                                    let d0 = v0.norm();
                                    for c in 0..n_img {
                                        if t.st != 6 {
                                            break;
                                        }
                                        let v1 = pe - (x.p + x.r * w.tc[c]);
                                        let d1 = v1.norm();
                                        if d1 > 0.5 * d0 && d1 < 2.0 * d0 && v1.dot(&v0) > cos_re * d1 * d0 {
                                            t.st = 5;
                                        }
                                    }
                                }
                            }
                        } else {
                            t.st = 2;
                            let (pw, ww) = ph_world(w, p, &ph_value(w, p, &dl));
                            t.p = pw;
                            t.w = ww;
                            t.known = w.mature(p);
                            t.has_rows = p.a.nrows() > 0;
                            if self.o.tepi > 0.0 {
                                t.sr = p.sr;
                                t.ca = super::ph_anchor(w, p);
                            }
                        }
                    }
                    _ => {}
                }
                tr.push(t);
                qs.push(q);
            }
            drop(tprep);
            let v = View { o: &self.o, kb: &self.kb, pat: &self.pat, cur: &self.cur, w, sh: w.pls_frsh(f), xs: if self.o.xblur { w.xb_frsh(f) } else { None }, kba: &self.kba, cura: &self.cura, ha: havea, rsv: rsv.clone() };
            // (HIST) the alignment of a point of a keyrig: farther from the prediction than a tracked point may be
            let o_re = {
                let mut y = self.o;
                if w.hist.o.on {
                    y.max_d = w.hist.o.max_d;
                }
                y
            };
            let v_re = View { o: &o_re, kb: &self.kb, pat: &self.pat, cur: &self.cur, w, sh: w.pls_frsh(f), xs: if o_re.xblur { w.xb_frsh(f) } else { None }, kba: &self.kba, cura: &self.cura, ha: havea, rsv: Vec::new() };
            #[cfg(feature = "cuda")]
            if let Some(g) = self.gpu.as_mut() {
                // GPU path: all alignments of the frame in one launch, the same decisions (fe_gpu.rs)
                super::fe_gpu::track_points(g, &v, x, f.id, &mut tr, &qs, n_img);
            }
            tr.par_iter_mut().zip(qs.par_iter()).with_min_len(8).for_each(|(t, &q)| {
                if gpu {
                    return;
                }
                if t.st == 7 {
                    // (PHRETRY) lost a few frames ago: the plain alignment from its predicted place with the limits of
                    // a tracked point, host camera first; accepted near the prediction
                    t.st = 6;
                    t.rtc[0] += 1;
                    for a in 0..n_img {
                        let c = if q.hc >= 2 {
                            a
                        } else if a == 1 {
                            1 - q.hc
                        } else {
                            q.hc
                        };
                        if let Ok((ob, px, _, d)) = v.obs_zd(x, f.id, t.id, q, &t.p, t.w, c, false, &mut t.cn) {
                            t.rtc[1] += 1;
                            if d <= o.rt_d {
                                t.obs.push(ob);
                                t.px = px;
                                t.st = 3;
                                t.pc = c;
                                t.reacq = true;
                                t.rt = true;
                                break;
                            }
                            t.rtc[2] += 1;
                        }
                    }
                    return;
                }
                if t.st == 5 {
                    // kept, not seen for a while: the plain alignment from its predicted place, in either camera
                    t.st = 6;
                    t.tried2 += 1;
                    for a in 0..n_img {
                        if t.st != 6 {
                            break;
                        }
                        // (a point of an auxiliary camera is looked for in the primary cameras)
                        let c = if q.hc >= 2 {
                            a
                        } else if a == 1 {
                            1 - q.hc
                        } else {
                            q.hc
                        };
                        if let Ok((ob, px)) = v_re.obs(x, f.id, t.id, q, &t.p, t.w, c, false, &mut t.cn) {
                            t.obs.push(ob);
                            t.px = px;
                            t.st = 3;
                            t.pc = c;
                            t.reacq = true;
                        }
                    }
                    return;
                }
                if t.st != 2 {
                    return;
                }
                let hc = q.hc;
                t.pc = hc;
                if hc >= 2 {
                    // (a point whose template is of an auxiliary camera's image: there first, then in the primary
                    // cameras)
                    let mut scr = Cnt::default();
                    // (BLURP; RGBBLURP) skipped there by the point gate: as not found in that image (the primary
                    // cameras are still tried)
                    if v.ha[hc] && !(o.aux[hc].blurp > 0.0 && blur_gate(&v, x, hc, &t.p, t.w, 1, &mut t.bl)) {
                        if let Ok((ob, px)) = v.obs(x, f.id, t.id, q, &t.p, t.w, hc, true, &mut t.cn) {
                            t.obs.push(ob);
                            t.px = px;
                            t.st = 3;
                            t.n2[hc][1] += 1;
                        }
                    }
                    for oc in 0..n_img {
                        if let Ok((ob, px)) = v.obs(x, f.id, t.id, q, &t.p, t.w, oc, false, &mut scr) {
                            t.obs.push(ob);
                            if t.st != 3 {
                                t.px = px;
                                t.pc = oc;
                                t.st = 3;
                            }
                            t.n2[hc][2] += 1;
                        }
                    }
                    if t.st != 3 {
                        t.st = 4;
                    }
                    return;
                }
                let rh = if o.tepi > 0.0 && hc < 2 {
                    if !t.known || f.id - q.born <= o.tepi_age {
                        v.obs_tepi(x, f.id, t.id, q, &t.p, t.w, &t.ca, t.sr, &mut t.cn)
                    } else {
                        let r = v.obs_z(x, f.id, t.id, q, &t.p, t.w, hc, true, &mut t.cn);
                        if let (Ok((_, px, _)), Some(pr)) = (&r, v.proj(x, hc, &t.p, t.w)) {
                            use std::sync::atomic::Ordering::Relaxed;
                            let d = (px - pr).norm();
                            TEPI[7].fetch_add(1, Relaxed);
                            TEPI[8].fetch_add((1e3 * d) as u64, Relaxed);
                            TEPI[9].fetch_add((d > o.tepi) as u64, Relaxed);
                        }
                        r
                    }
                } else {
                    v.obs_z(x, f.id, t.id, q, &t.p, t.w, hc, true, &mut t.cn)
                };
                match rh {
                    Err(_) => {
                        // out of its host camera's view: the other camera may see it now (only points whose depth
                        // is known)
                        t.st = 4;
                        if o.xfollow && n_img > 1 && t.known {
                            if let Ok((ob, px)) = v.obs(x, f.id, t.id, q, &t.p, t.w, 1 - hc, true, &mut t.cn) {
                                t.obs.push(ob);
                                t.px = px;
                                t.st = 3;
                                t.pc = 1 - hc;
                                t.xcam += 1;
                            }
                        }
                    }
                    Ok((ob, px, zh)) => {
                        t.obs.push(ob);
                        t.px = px;
                        t.st = 3;
                        t.zh = zh;
                        if o.stereo != 0 {
                            let r1 = if o.epi > 0.0 { v.obs_epi(x, f.id, t.id, q, &t.p, t.w, 1 - hc, &px, &mut t.cn) } else { v.obs(x, f.id, t.id, q, &t.p, t.w, 1 - hc, true, &mut t.cn) };
                            if let Ok((ob, p1)) = r1 {
                                t.obs.push(ob);
                                t.st1 = true;
                                t.px1 = p1;
                            }
                        }
                        // (a point of a primary camera followed into the auxiliary cameras' images, once its
                        // distance is known)
                        for &ac in &o.auxc[..o.naux] {
                            if (o.aux[ac].use_ & 1) != 0 && v.ha[ac] && t.known {
                                // (BLURP; RGBBLURP) skipped by the point gate: no observation there in this frame
                                if o.aux[ac].blurp > 0.0 && blur_gate(&v, x, ac, &t.p, t.w, 0, &mut t.bl) {
                                    continue;
                                }
                                let mut scr = Cnt::default();
                                if let Ok((ob, _)) = v.obs(x, f.id, t.id, q, &t.p, t.w, ac, false, &mut scr) {
                                    t.obs.push(ob);
                                    t.n2[ac][0] += 1;
                                }
                            }
                        }
                    }
                }
            });
            if w.hist.o.id && !gpu {
                // (HISTID) a dormant point of a keyrig that the plain alignment did not find in this frame: its
                // alignment started at the pixel of a live point born after its loss and tracked in this frame near
                // its prediction; a pair that passes in HISTIDN consecutive frames counts as a find (the consensus
                // below decides)
                let _ti = Tic::new("p:trk:histid");
                let ho = w.hist.o;
                // the live points of the frame (ordinary photometric points of the primary cameras), in id order
                let mut live: Vec<IdLive> = Vec::new();
                for (t, q) in tr.iter().zip(qs.iter()) {
                    if t.st == 3 && !t.reacq && !t.rt && !t.kr && q.hc < 2 && t.pc < 2 {
                        live.push(IdLive { c: t.pc, px: t.px, id: t.id, born: q.born });
                        if t.st1 {
                            live.push(IdLive { c: 1 - q.hc, px: t.px1, id: t.id, born: q.born });
                        }
                    }
                }
                tr.par_iter_mut().zip(qs.par_iter()).with_min_len(8).for_each(|(t, &q)| {
                    if !(t.hh && t.tried2 > 0 && t.st == 6) {
                        return;
                    }
                    let mut pred = [None; 2];
                    for (c, pc) in pred.iter_mut().enumerate().take(n_img) {
                        *pc = v.proj(x, c, &t.p, t.w);
                    }
                    let cands = id_cands(&pred, &live, q.lost_fr, ho.id_r);
                    t.idc[0] += cands.len() as i64;
                    let mut hit: Option<IdHit> = None;
                    for &(_, k) in cands.iter().take(ho.id_k) {
                        let b = &live[k];
                        t.idc[1] += 1;
                        let mut scr = Cnt::default();
                        match v_re.obs_at(x, f.id, t.id, q, &t.p, t.w, b.c, false, &mut scr, Some(b.px)) {
                            Ok((ob, pa, z, db)) => {
                                if db <= ho.id_d {
                                    t.idc[2] += 1;
                                    let off = pa - pred[b.c].unwrap();
                                    hit = Some(IdHit { b: b.id, c: b.c, ob, px: pa, z, off, db, gap: f.id - q.lost_fr, n: 0 });
                                    break;
                                }
                                t.idc[8] += 1;
                            }
                            Err(k) => t.idc[3 + k.min(4)] += 1,
                        }
                    }
                    let (np, reached) = id_step(&q.idp, f.id, hit.as_ref().map(|h| (h.b, h.c, h.off)), ho.id_n, ho.id_s);
                    t.idu = true;
                    t.idp = np;
                    if reached {
                        t.idr = hit.map(|h| IdHit { n: np.n, ..h });
                    }
                });
                // one live point for one dormant point: the nearest aligned pixel wins
                let hits: Vec<(usize, i32, Real)> = tr.iter().enumerate().filter_map(|(i, t)| t.idr.as_ref().map(|h| (i, h.b, h.db))).collect();
                let win = id_resolve(&hits);
                self.hi_stat[3] += hits.len() as i64;
                for (k, &(i, _, _)) in hits.iter().enumerate() {
                    if !win[k] {
                        self.hi_stat[4] += 1;
                        continue;
                    }
                    let t = &mut tr[i];
                    let h = t.idr.as_ref().unwrap();
                    t.obs = vec![h.ob.clone()];
                    t.px = h.px;
                    t.pc = h.c;
                    t.st = 3;
                    t.reacq = true;
                    t.idf = true;
                }
            }
            drop(qs);
            if w.hist.o.on {
                // (HIST) consensus of the points of keyrigs found in this frame: their offsets from the predictions
                // agree (a heading error moves them together); too few, or off the median: not found
                let mut offs: Vec<(usize, V2)> = Vec::new();
                // (HISTREHOST: the re-hosted kept points by groups of their own, `group_consensus`)
                let mut offr: Vec<(usize, i32, V2)> = Vec::new();
                // (PHRETRY: the points found by the retry are not part of it)
                for (i, t) in tr.iter().enumerate() {
                    if t.reacq && !t.rt {
                        if let Some(pr) = v.proj(x, t.pc, &t.p, t.w) {
                            if t.grp >= 0 {
                                offr.push((i, t.grp, t.px - pr));
                            } else {
                                offs.push((i, t.px - pr));
                            }
                        }
                    }
                }
                // (HISTID: the finds by identification take part in the same consensus; counted apart)
                let n_found = tr.iter().filter(|t| t.reacq && !t.rt && t.grp < 0 && !t.idf).count();
                let mut ok = vec![false; tr.len()];
                let mut m_off: Option<V2> = None;
                if offs.len() as i32 >= w.hist.o.n_min {
                    let med = |k: usize| -> Real {
                        let mut s: Vec<Real> = offs.iter().map(|o| o.1[k]).collect();
                        s.sort_by(|a, b| a.partial_cmp(b).unwrap_or(std::cmp::Ordering::Equal));
                        s[s.len() / 2]
                    };
                    let m = V2::new(med(0), med(1));
                    m_off = Some(m);
                    for (i, d) in &offs {
                        ok[*i] = (d - m).norm() <= w.hist.o.cons;
                    }
                    self.hk_stat[2] += 1;
                    self.hk_off += f64::from(m.norm());
                }
                if w.hist.o.rehost {
                    let (kept, ng) = group_consensus(&offr, w.hist.o.n_min, w.hist.o.cons);
                    for i in kept {
                        ok[i] = true;
                    }
                    self.hr_stat[1] += tr.iter().filter(|t| t.reacq && !t.rt && t.grp >= 0).count() as i64;
                    self.hr_stat[3] += ng;
                }
                // (HISTNMIN2, HISTNBR, HISTFINDLOG) the frames with too few finds for a consensus, and the log
                let ho = &w.hist.o;
                let few = m_off.is_none() && !offs.is_empty();
                if few && (ho.n_min2 > 0 || ho.nbr_r > 0.0) || self.hk_log.is_some() {
                    // 0 too few, 1 consensus, 2 off the median, 3 small median, 4 neighbours
                    let mut how: Vec<u8> = offs.iter().map(|(i, _)| if m_off.is_none() { 0 } else if ok[*i] { 1 } else { 2 }).collect();
                    let med_any = |k: usize| -> Real {
                        let mut s: Vec<Real> = offs.iter().map(|o| o.1[k]).collect();
                        s.sort_by(|a, b| a.partial_cmp(b).unwrap_or(std::cmp::Ordering::Equal));
                        if s.is_empty() { 0.0 } else { s[s.len() / 2] }
                    };
                    let m2 = V2::new(med_any(0), med_any(1));
                    if few && ho.n_min2 > 0 && offs.len() as i32 >= ho.n_min2 && m2.norm() <= ho.small {
                        for (k, (i, d)) in offs.iter().enumerate() {
                            if (d - m2).norm() <= ho.cons {
                                ok[*i] = true;
                                how[k] = 3;
                                self.hk_few[0] += 1;
                            }
                        }
                    }
                    // the live points of the frame: camera, pixel, frame of birth; of them hosted in a keyrig
                    let live: Vec<(usize, V2, i32)> = tr.iter().filter(|t| t.st == 3 && !t.reacq).map(|t| (t.pc, t.px, self.pp.get(&t.id).map_or(i32::MAX, |q| q.born))).collect();
                    let n_kr = tr.iter().filter(|t| t.st == 3 && !t.reacq && t.kr).count();
                    // (per find) live points of its camera born no later than its loss within r px; all within 40 px
                    let near = |t: &Tr, lost: i32, r: Real| live.iter().filter(|l| l.0 == t.pc && l.2 <= lost && (l.1 - t.px).norm() <= r).count();
                    for (k, (i, d)) in offs.iter().enumerate() {
                        let t = &tr[*i];
                        let (lost, born, hc) = self.pp.get(&t.id).map_or((f.id, f.id, 0), |q| (q.lost_fr, q.born, q.hc));
                        if few && how[k] == 0 && ho.nbr_r > 0.0 && d.norm() <= ho.nbr_d && near(t, lost, ho.nbr_r) as i32 >= ho.nbr_k {
                            ok[*i] = true;
                            how[k] = 4;
                            self.hk_few[1] += 1;
                        }
                        if let Some(l) = self.hk_log.as_mut() {
                            use std::io::Write;
                            // frame, point, camera of the find, host camera, frames since the loss, frames it was
                            // tracked before, offset aligned - predicted (x y), finds in the frame, their median
                            // offset (x y), outcome (0 too few, 1 consensus, 2 off the median, 3 small median, 4
                            // neighbours), live points of the camera born no later than the loss within 40 and 80
                            // px, all live points of the camera within 40 px, live points hosted in keyrigs, by
                            // identification
                            let n40 = live.iter().filter(|l| l.0 == t.pc && (l.1 - t.px).norm() <= 40.0).count();
                            let _ = writeln!(l, "{} {} {} {} {} {} {} {} {} {} {} {} {} {} {} {} {}", f.id, t.id, t.pc, hc, f.id - lost, lost - born, g6(d.x), g6(d.y), offs.len(), g6(m2.x), g6(m2.y), how[k], near(t, lost, 40.0), near(t, lost, 80.0), n40, n_kr, t.idf as u8);
                        }
                    }
                    if let Some(l) = self.hk_log.as_mut() {
                        use std::io::Write;
                        let _ = l.flush();
                    }
                }
                let (mut n_ok, mut n_okr) = (0, 0);
                for (i, t) in tr.iter_mut().enumerate() {
                    if t.rt {
                        continue;
                    }
                    if t.reacq && !ok[i] {
                        t.reacq = false;
                        t.obs.clear();
                        t.st = 6;
                    }
                    if t.grp >= 0 {
                        n_okr += t.reacq as i64;
                    } else {
                        n_ok += (t.reacq && !t.idf) as i64;
                    }
                }
                self.hk_stat[0] += n_found as i64;
                self.hk_stat[1] += n_ok;
                self.hr_stat[2] += n_okr;
                if w.hist.o.id {
                    // (HISTID) an identification accepted by the consensus: the live point is retired in this frame;
                    // refused: too few finds in the frame for a consensus, or off its median
                    let mut gone: Vec<i32> = Vec::new();
                    for t in tr.iter().filter(|t| t.idf) {
                        let h = t.idr.as_ref().unwrap();
                        let res = if t.reacq {
                            self.hi_stat[5] += 1;
                            self.hi_off += f64::from(h.off.norm());
                            gone.push(h.b);
                            1
                        } else if m_off.is_none() {
                            self.hi_stat[7] += 1;
                            0
                        } else {
                            self.hi_stat[8] += 1;
                            2
                        };
                        if let Some(l) = self.hi_log.as_mut() {
                            use std::io::Write;
                            // frame, dormant point, live point, camera, frames since the loss, consecutive frames,
                            // correlation, offset from the prediction (x y), distance from the live point's pixel,
                            // outcome (1 identified, 0 too few finds for a consensus, 2 off the median), finds in the
                            // consensus, its median offset (x y; 0 0 without one)
                            let mo = m_off.unwrap_or(V2::zeros());
                            let _ = writeln!(l, "{} {} {} {} {} {} {} {} {} {} {} {} {} {}", f.id, t.id, h.b, h.c, h.gap, h.n, g6(h.z), g6(h.off.x), g6(h.off.y), g6(h.db), res, offs.len(), g6(mo.x), g6(mo.y));
                        }
                    }
                    for b in gone {
                        if let Ok(j) = tr.binary_search_by_key(&b, |t| t.id) {
                            tr[j].retire = true;
                        }
                    }
                }
            }
            let _tm = Tic::new("p:trk:merge");
            for t in tr.iter_mut() {
                fb.append(&mut t.bl);
                self.add(&t.cn);
                self.xcam += t.xcam;
                self.re_stat2[0] += t.tried2;
                if t.grp >= 0 {
                    self.hr_stat[0] += t.tried2;
                }
                if o.rt_n > 0 {
                    for k in 0..3 {
                        self.rt_stat[2 + k] += t.rtc[k];
                    }
                    if t.st != 3 {
                        if let Some(q) = self.pp.get_mut(&t.id) {
                            if q.dorm && q.rt && f.id - q.lost_fr >= o.rt_n {
                                // (PHRETRY) the window is over, not found: from here on as without the switch (the
                                // estimator may let it go; without REACQ the template goes)
                                q.rt = false;
                                self.rt_stat[8] += 1;
                                if o.reacq == 0 && t.st == 6 {
                                    self.drop_pt(last_fr, t.id);
                                    continue;
                                }
                            }
                        }
                    }
                }
                if t.idu || t.retire {
                    // (HISTID) the pending identification of a dormant point; a live point identified with one goes
                    // as a lost point that is not kept goes (no observation in this frame, not kept for a keyrig)
                    for k in 0..3 {
                        self.hi_stat[k] += t.idc[k];
                    }
                    for k in 0..6 {
                        self.hi_fail[k] += t.idc[3 + k];
                    }
                    if let Some(q) = self.pp.get_mut(&t.id) {
                        q.idp = t.idp;
                    }
                    if t.retire {
                        self.hi_stat[6] += 1;
                        self.drop_pt(last_fr, t.id);
                        continue;
                    }
                }
                if t.st == 6 {
                    continue;
                }
                if t.st != 3 {
                    self.why[5] += (t.st == 0) as i64;
                    self.stat[1] += 1;
                    // (SEMSHORT) a labelled point is never made dormant: its template goes
                    let short_lab = t.st == 4 && (o.reacq != 0 || o.rt_n > 0) && t.has_rows && t.w > 1e-4 && self.short_has(t.id);
                    if short_lab {
                        self.sem.as_mut().unwrap().short.n_nodorm += 1;
                    }
                    if t.st == 4 && (o.reacq != 0 || o.rt_n > 0) && t.has_rows && t.w > 1e-4 && !short_lab {
                        // the estimator knows where it is: kept, to be found again
                        let q = self.pp.get_mut(&t.id).unwrap();
                        q.dorm = true;
                        q.lost_fr = f.id;
                        q.hd = (t.p / t.w - q.ph).norm();
                        // (HIST: the estimator decides whether it keeps the point; the template stays while it does)
                        // (PHRETRY: the estimator holds it through the retry window, `is_rt`)
                        last_fr[t.id as usize] = rt_lost(&o, w.hist.o.on, q.seen);
                        q.rt = o.rt_n > 0;
                        self.rt_stat[0] += q.rt as i64;
                        self.re_stat[0] += (o.reacq != 0) as i64;
                        continue;
                    }
                    self.rt_stat[1] += (o.rt_n > 0 && t.st == 4) as i64;
                    self.drop_pt(last_fr, t.id);
                    continue;
                }
                let q = self.pp.get_mut(&t.id).unwrap();
                if t.reacq {
                    q.dorm = false;
                    last_fr[t.id as usize] = i32::MAX;
                    self.re_now.insert(t.id);
                    if t.rt {
                        // (PHRETRY) found by the retry: the normal weight (and the direction weight of PHW2)
                        q.rt = false;
                        q.nrt += 1;
                        self.rt_stat[5] += 1;
                        self.rt_stat[6] += (t.pc != q.hc) as i64;
                        self.rt_stat[7] += (q.nrt == 2) as i64;
                        self.rt_age[rt_age_bin(f.id - q.lost_fr)] += 1;
                        for ob in t.obs.iter_mut() {
                            ob.w = o.rt_w;
                        }
                    } else {
                        if !t.idf {
                            self.re_stat2[1] += 1;
                            self.re_stat2[2] += (t.pc != q.hc) as i64;
                        }
                        for ob in t.obs.iter_mut() {
                            ob.w = o.re_w;
                        }
                        if t.hh {
                            // (HIST) a point of a keyrig found: by frames since its loss, by plain alignment or by
                            // identification (HISTID)
                            self.hi_gap[t.idf as usize][id_gap_bin(f.id - q.lost_fr)] += 1;
                            q.idp = IdPend::NONE;
                        }
                    }
                }
                obs.extend_from_slice(&t.obs);
                q.seen = f.id;
                if self.rn.on && !t.reacq && t.pc == q.hc && t.zh.is_finite() {
                    // (PHRENEW) aligned in its template's camera: a candidate of renew::after once the frame is solved
                    self.rn.now.push((t.id, t.px, t.zh));
                }
                for &c in &o.auxc[..o.naux] {
                    for k in 0..3 {
                        n2[c][k] += t.n2[c][k];
                    }
                }
                if q.hc >= 2 {
                    // (a point of an auxiliary camera: counted and placed there)
                    let c = q.hc;
                    if t.pc == c {
                        occa[c][cell_of(&t.px, o.cell, geo[c].2, geo[c].3)] = 1;
                    }
                    trackeda[c] += 1;
                    continue;
                }
                self.stat[4] += t.st1 as i64;
                if t.pc == 0 || o.cams > 1 {
                    let ci = cell_of(&t.px, o.cell, cw, ch);
                    if t.pc == 1 {
                        occ1[ci] = 1;
                    } else {
                        occ[ci] = 1;
                    }
                }
                tracked += 1;
                tracked_c[if o.cams > 1 { t.pc } else { 0 }] += 1;
            }
        }
        drop(tp);
        if o.reacq != 0 {
            if o.reacq & 1 != 0 {
                self.reacquire(w, pt, dead, last_fr, f, obs, &dl, &mut occ, &mut occ1, cw, ch, &mut tracked_c, &mut tracked);
            }
            // too many kept: the oldest go
            let dorm: Vec<i32> = self.pp.iter().filter(|(_, q)| q.dorm).map(|(&id, _)| id).collect();
            let over = dorm.len() as i64 - o.re_max as i64;
            for &id in dorm.iter().take(over.max(0) as usize) {
                self.drop_pt(last_fr, id);
                self.re_stat[6] += 1;
            }
        }
        let tp = Tic::new("p:photo:new");
        // caps: far points carry no translation information (and clouds move); keep them a minority
        let (mut n_far, mut n_mono) = (0i32, 0i32);
        if o.far_frac < 1.0 {
            let mut far: Vec<(i32, i32)> = Vec::new(); // (born, id)
            for (&id, q) in &self.pp {
                if !q.dorm && is_far(pt, id, q, f.id) {
                    far.push((q.born, id));
                }
            }
            far.sort();
            let cap = (o.far_frac * o.n as Real) as i32 * o.cams;
            let ndrop = far.len() as i32 - cap;
            for k in 0..ndrop.max(0) as usize {
                // oldest first; their observations of this frame go too
                let id = far[k].1;
                let q = self.pp.get_mut(&id).unwrap();
                let hcd = q.hc;
                let now = q.seen == f.id;
                if now {
                    q.seen = f.id - 1;
                }
                self.drop_pt(last_fr, id);
                obs.retain(|ob| ob.id != id);
                if now && hcd >= 2 {
                    trackeda[hcd] -= 1;
                } else if now {
                    tracked -= 1;
                    tracked_c[if o.cams > 1 { hcd } else { 0 }] -= 1;
                }
                self.stat[1] += 1;
                self.skip[1] += 1;
            }
            n_far = (far.len() as i32).min(cap);
        }
        for (&id, q) in &self.pp {
            n_mono += (!q.dorm && q.cls == 2 && !is_far(pt, id, q, f.id)) as i32;
        }
        self.stat[0] += tracked as i64;
        self.stat[5] += 1;
        // (and the auxiliary cameras with an image, for the points made on them: they need both primary images)
        let mut hosts: Vec<usize> = (0..o.cams.max(0) as usize).collect();
        for &c in &o.auxc[..o.naux] {
            if (o.aux[c].use_ & 2) != 0 && havea[c] && (rsv[c].is_some() || !w.tm.c[c].on) && n_img > 1 {
                hosts.push(c);
            }
        }
        // (SEMSHORT, sem.rs) the labels of a map frame, the cuts of this frame, their successors: made before the new
        // points, from this frame's image at the cut point's pixel; a successor takes its cut point's place, so it is not
        // counted against the number wanted nor the far / mono caps, and no occupancy or corner test refuses it
        let nobs0 = obs.len();
        let short = self.short_on();
        if short {
            let sp = self.short_cuts(w, pt, dead, last_fr, f.id, f.t, obs);
            if !sp.is_empty() {
                let rn_on = self.rn.on;
                let res: Vec<(i32, usize, V2, Option<(Nc, bool)>)> = {
                    let v = View { o: &self.o, kb: &self.kb, pat: &self.pat, cur: &self.cur, w, sh: w.pls_frsh(f), xs: if self.o.xblur || rn_on { w.xb_frsh(f) } else { None }, kba: &self.kba, cura: &self.cura, ha: havea, rsv: rsv.clone() };
                    sp.iter().map(|&(old, c, u)| (old, c, u, if c < n_img { Some(new_cand(&v, x, w, f.id, c, rn_on, u, false)) } else { None })).collect()
                };
                for (old, c, u, r) in res {
                    if let Some((nc, _)) = r.as_ref() {
                        for k in 0..5 {
                            self.si[k] += nc.cn.si[k];
                        }
                    }
                    match r {
                        Some((nc, nk)) if nc.st == 3 => {
                            let q = nc.q;
                            let id = last_fr.len() as i32;
                            last_fr.push(i32::MAX);
                            obs.push(Ob { id, cam: c, z: nc.z, w: o.w, gi: crate::calx::NOGZ, pi: crate::pls::NOPLS, rf: crate::timing::NORS, fid: -1, wm: None });
                            if let Some(mut ob) = nc.so {
                                ob.id = id;
                                obs.push(ob);
                            }
                            if c == 0 || o.cams > 1 {
                                let ci = cell_of(&q.u, o.cell, cw, ch);
                                if c == 1 {
                                    occ1[ci] = 1;
                                } else {
                                    occ[ci] = 1;
                                }
                            }
                            self.stat[3] += q.stereo as i64;
                            self.stat[2] += 1;
                            self.pp.insert(id, q);
                            self.short_succ(Some(id), old, f.id, c, &u, nk);
                        }
                        _ => self.short_succ(None, old, f.id, c, &u, false),
                    }
                }
            }
        }
        for hc_n in hosts {
            // host camera of the new points
            let mut want = if hc_n >= 2 {
                o.aux[hc_n].n - trackeda[hc_n]
            } else if o.cams > 1 {
                o.n - tracked_c[hc_n]
            } else {
                o.n - tracked
            };
            if want <= 0 {
                continue;
            }
            let occ_h = if hc_n >= 2 {
                &occa[hc_n]
            } else if hc_n == 1 {
                &occ1
            } else {
                &occ
            };
            #[allow(unused_mut)]
            let mut cand_g: Option<Vec<Cand>> = None;
            #[cfg(feature = "cuda")]
            if let Some(g) = self.gpu.as_mut() {
                // GPU path: the cells computed on the device at load
                cand_g = Some(candidates(&g.cells(hc_n), occ_h));
            }
            let mut cand = if hc_n >= 2 {
                let a = o.aux[hc_n];
                let mut cd = if !cell_ba[hc_n].is_empty() {
                    candidates(&cell_ba[hc_n], occ_h)
                } else {
                    candidates(&cell_best(&self.cura[hc_n][0], o.cell, o.grad, self.kba[hc_n].cx, self.kba[hc_n].cy, a.max_r, 14, o.block_thr), occ_h)
                };
                if a.host < 2 {
                    // the anchor camera must see the direction (RGB=1: the left SLAM camera, 14 mm from the RGB one)
                    let (n0, r02) = (cd.len(), w.rc[a.anchor].transpose() * w.rc[hc_n]);
                    let (k0, k2, mr) = (&self.kb[a.anchor], &self.kba[hc_n], o.max_r);
                    cd.retain(|c| {
                        let (p0, ok) = k0.proj(&(r02 * k2.unproj(&V2::new(c.x as Real, c.y as Real))));
                        ok && (p0.x - k0.cx).hypot(p0.y - k0.cy) <= mr
                    });
                    self.stata[hc_n][10] += (n0 - cd.len()) as i64;
                }
                cd
            } else if let Some(c) = cand_g {
                c
            } else if have_best {
                candidates(if hc_n == 1 { &cell_b1 } else { &cell_b }, occ_h)
            } else {
                candidates(&cell_best(&self.cur[hc_n][0], o.cell, o.grad, self.kb[hc_n].cx, self.kb[hc_n].cy, o.max_r, 14, o.block_thr), occ_h)
            };
            if hc_n < 2 {
                // (SEMMASK, sem.rs) a frame with a label map of this camera: no new point in a cell of a killed class
                // (SEMDELAY, SEMLIVE: none refused; the map arrives later. SEMSTART: none at a map frame skipped)
                if let Some(s) = self.sem.as_mut().filter(|s| s.delay.n == 0 && s.live.is_none() && s.acts(f.id)) {
                    if let Some(r) = s.find(f.t, hc_n) {
                        let (n0, mut nin) = (cand.len(), 0i64);
                        cand.retain(|c| match s.refusal(r, f64::from(c.x), f64::from(c.y)) {
                            0 => true,
                            k => {
                                nin += (k == 2) as i64;
                                false
                            }
                        });
                        s.cand_refused += (n0 - cand.len()) as i64;
                        s.sky.cand_in += nin;
                    }
                }
            }
            // (PHMASK) no point on the vehicle
            let cand: Vec<Cand> = if hc_n < 2 && !o.mask.d[hc_n].is_empty() { cand.into_iter().filter(|c| !o.mask.on(hc_n, c.x as Real, c.y as Real)).collect() } else { cand };
            // even spread: round robin over coarse blocks, strongest candidate of each block first
            let b = 4 * o.cell;
            let (bw, bh) = if hc_n >= 2 { (geo[hc_n].0 / b + 1, geo[hc_n].1 / b + 1) } else { (wi / b + 1, hi / b + 1) };
            let mut blk: Vec<Vec<Cand>> = vec![Vec::new(); (bw * bh) as usize];
            for c in &cand {
                blk[((c.y / b) * bw + c.x / b) as usize].push(*c);
            }
            for bl in blk.iter_mut() {
                // (a block holds at most 16 candidates, for which std::sort is an insertion sort: stable)
                bl.sort_by(|a, b2| a.g2.partial_cmp(&b2.g2).unwrap_or(std::cmp::Ordering::Equal));
            }
            let mut seq: Vec<Cand> = Vec::with_capacity(cand.len()); // the order in which candidates are tried
            let mut any = true;
            while any {
                any = false;
                for bl in blk.iter_mut() {
                    if let Some(c) = bl.pop() {
                        seq.push(c);
                        any = true;
                    }
                }
            }
            // The checks of a candidate (template, corner test, stereo search) do not depend on the other candidates:
            // they are evaluated in parallel for a batch, then the batch is consumed in order exactly as a serial
            // loop would.
            // (PHRENEW: the smear of the template's frame is needed also without PHXBLUR)
            let rn_on = self.rn.on;
            let v = View { o: &self.o, kb: &self.kb, pat: &self.pat, cur: &self.cur, w, sh: w.pls_frsh(f), xs: if self.o.xblur || rn_on { w.xb_frsh(f) } else { None }, kba: &self.kba, cura: &self.cura, ha: havea, rsv: rsv.clone() };
            let mut pos = 0usize;
            // (CAM<k>_TRY, RGBTRY: the candidates of an auxiliary camera tried in a frame are limited)
            let pos_max = if hc_n >= 2 && o.aux[hc_n].try_ > 0 { seq.len().min(o.aux[hc_n].try_ as usize) } else { seq.len() };
            while want > 0 && pos < pos_max {
                let nb = (pos_max - pos).min((4 * nt).max(want as usize));
                #[allow(unused_mut)]
                let mut bat_g: Option<Vec<Nc>> = None;
                #[cfg(feature = "cuda")]
                if let Some(g) = self.gpu.as_mut() {
                    // GPU path: templates (into device slots), corner tests, stereo searches in one launch
                    bat_g = Some(super::fe_gpu::new_batch(g, &v, x, w, f, hc_n, &seq[pos..pos + nb]));
                }
                let bat: Vec<Nc> = if let Some(b) = bat_g {
                    b
                } else {
                    seq[pos..pos + nb]
                    .par_iter()
                    .with_min_len(2)
                    .map(|c| new_cand(&v, x, w, f.id, hc_n, rn_on, V2::new(c.x as Real, c.y as Real), true).0)
                    .collect()
                };
                pos += nb;
                if hc_n >= 2 {
                    self.stata[hc_n][6] += nb as i64;
                }
                // (GPU path: the template slots of the candidates not kept go back to the store)
                let slots: Vec<i32> = bat.iter().map(|nc| nc.q.slot).collect();
                let mut kept = vec![false; bat.len()];
                // (the outcomes of the stereo searches of a whole batch are counted, as in the C++, although the
                // candidates behind the last one taken are not used)
                for nc in &bat {
                    for k in 0..5 {
                        self.si[k] += nc.cn.si[k];
                    }
                }
                for (k, nc) in bat.into_iter().enumerate() {
                    if want <= 0 {
                        break;
                    }
                    self.corn_skip += (nc.st == 1) as i64;
                    if hc_n >= 2 {
                        self.stata[hc_n][7] += (nc.st == 1) as i64;
                        self.stata[hc_n][8] += (nc.st == 2) as i64;
                        if o.aux[hc_n].blurp > 0.0 {
                            // (BLURP) a new candidate: its blur, skipped by the gate (st 4)
                            fb.push((hc_n, 2, nc.bl as f32, nc.blx));
                        }
                    }
                    if nc.st != 3 {
                        continue;
                    }
                    let q = nc.q;
                    if (q.cls == 1 && n_far as Real >= o.far_frac * o.n as Real * o.cams as Real) || (q.cls == 2 && n_mono as Real >= o.mono_frac * o.n as Real * o.cams as Real) {
                        self.skip[0] += 1;
                        if hc_n >= 2 {
                            self.stata[hc_n][9] += 1;
                        }
                        continue;
                    }
                    n_far += (q.cls == 1) as i32;
                    n_mono += (q.cls == 2) as i32;
                    let id = last_fr.len() as i32;
                    last_fr.push(i32::MAX);
                    if hc_n >= 2 {
                        // (the observation of the anchor camera first: the estimator hosts the point there; HOST=1, 2:
                        // the auxiliary camera's observation first: a rolling-shutter host when it has a time model)
                        let a = o.aux[hc_n];
                        let rf = rsv[hc_n].as_ref().map_or(crate::timing::NORS, |rv| rv.rf(q.u.y));
                        let ob2 = Ob { id, cam: hc_n, z: nc.z, w: o.w * a.w, gi: crate::calx::NOGZ, pi: crate::pls::NOPLS, rf, fid: -1, wm: None };
                        if a.host >= 1 {
                            obs.push(ob2);
                        }
                        if let Some(mut ob) = nc.so {
                            ob.id = id;
                            obs.push(ob);
                        }
                        if a.host < 1 {
                            obs.push(ob2);
                        }
                        if let Some(mut ob) = nc.so2 {
                            ob.id = id;
                            obs.push(ob);
                        }
                        n_newa[hc_n] += 1;
                    } else {
                        obs.push(Ob { id, cam: hc_n, z: nc.z, w: o.w, gi: crate::calx::NOGZ, pi: crate::pls::NOPLS, rf: crate::timing::NORS, fid: -1, wm: None });
                        if let Some(mut ob) = nc.so {
                            ob.id = id;
                            obs.push(ob);
                        }
                    }
                    self.stat[3] += q.stereo as i64;
                    self.pp.insert(id, q);
                    kept[k] = true;
                    self.stat[2] += 1;
                    want -= 1;
                }
                #[cfg(feature = "cuda")]
                if let Some(g) = self.gpu.as_mut() {
                    for k in 0..slots.len() {
                        if !kept[k] {
                            g.fr.slot_free(slots[k]);
                        }
                    }
                }
                let _ = (slots, kept);
            }
        }
        drop(tp);
        if short {
            // (SEMSHORT) the new points of a map frame are labelled as the live ones
            self.short_label_new(w, dead, f.id, f.t, &obs[nobs0..]);
        }
        for &c in &o.auxc[..o.naux] {
            // (auxiliary cameras) statistics
            let r = &mut self.stata[c];
            r[0] += havea[c] as i64;
            r[1] += n2[c][0];
            r[2] += n_newa[c];
            r[3] += trackeda[c] as i64;
            r[4] += n2[c][1];
            r[5] += n2[c][2];
        }
        self.blur_frame(w, f, &fb);
        if f.id % 200 == 0 {
            let (mut ncl, mut nd, mut nold) = ([0i32; 3], 0usize, 0i32);
            for q in self.pp.values() {
                if q.dorm {
                    nd += 1;
                } else {
                    ncl[q.cls] += 1;
                    nold += (f.id - q.born > 100) as i32;
                }
            }
            let s = &self.stat;
            let nf = s[5] as Real;
            let mut line = format!(
                "photo frame {}: live {} (older than 100 frames {}; class near {} far {} unknown {}) | per frame: tracked {} new {} lost {} | stereo at creation {} later {} | lost by: proj/warp {} off-image {} zncc {} moved {} no-info {} gated/gone {} | followed into the other camera {} | traced {} | far cap: skipped {} dropped {} | not corner-like {} | stereo search ok {} weak {} ambiguous {} align {} no-info {} | sky {} | realigned {}",
                f.id,
                self.pp.len() - nd,
                nold,
                ncl[0],
                ncl[1],
                ncl[2],
                g6(s[0] as Real / nf),
                g6(s[2] as Real / nf),
                g6(s[1] as Real / nf),
                g6(s[3] as Real / s[2].max(1) as Real),
                g6(s[4] as Real / s[0].max(1) as Real),
                self.why[0],
                self.why[1],
                self.why[2],
                self.why[3],
                self.why[4],
                self.why[5],
                self.xcam,
                self.traced,
                self.skip[0],
                self.skip[1],
                self.corn_skip,
                self.si[0],
                self.si[1],
                self.si[2],
                self.si[3],
                self.si[4],
                self.sky_n,
                self.realigned
            );
            if o.reacq != 0 {
                let r = &self.re_stat;
                let rf = r[5].max(1) as Real;
                line.push_str(&format!(
                    " | kept to be found again: now {}, made {}, dropped over the cap {}; per frame candidates {} with a peak {} found {} (other camera {}), camera-frames with consensus {} of {}; by plain alignment: tried {} found {} (other camera {}); points of keyrigs: aligned {} accepted by consensus {} in {} frames (mean offset from the prediction {} px)",
                    nd,
                    r[0],
                    r[6],
                    g6(r[1] as Real / rf),
                    g6(r[2] as Real / rf),
                    g6(r[4] as Real / rf),
                    g6(r[7] as Real / rf),
                    r[3],
                    r[5],
                    self.re_stat2[0],
                    self.re_stat2[1],
                    self.re_stat2[2],
                    self.hk_stat[0],
                    self.hk_stat[1],
                    self.hk_stat[2],
                    g6(self.hk_off / self.hk_stat[2].max(1) as f64)
                ));
            }
            if w.hist.o.on {
                let hs = |b: &[i64; 6]| format!("<10 {}, 10-19 {}, 20-49 {}, 50-99 {}, 100-299 {}, >=300 {}", b[0], b[1], b[2], b[3], b[4], b[5]);
                line.push_str(&format!(" | finds of points of keyrigs by frames since the loss: plain alignment {}", hs(&self.hi_gap[0])));
                if w.hist.o.id {
                    let r = &self.hi_stat;
                    line.push_str(&format!(
                        "; identification {} | HISTID: pairs {} alignments {} by appearance {} persistent {} (taken by another {}) identified {} (mean offset {} px; refused: too few {}, off the median {}) retired {}",
                        hs(&self.hi_gap[1]),
                        r[0],
                        r[1],
                        r[2],
                        r[3],
                        r[4],
                        r[5],
                        g6(self.hi_off / r[5].max(1) as f64),
                        r[7],
                        r[8],
                        r[6]
                    ));
                }
            }
            eprintln!("{}", line);
        }
    }

    /// (BLURP, BLURLOG; RGBBLURP ..) the point gate's decisions of frame f (`fb`) into the statistics of each auxiliary
    /// camera, and the frame's line of the log when the frame has a record of the camera that passed TEMAX
    fn blur_frame(&mut self, w: &Win, f: &Fr, fb: &[(usize, u8, f32, u8)]) {
        for &c in &self.o.auxc[..self.o.naux] {
            if !(self.o.aux[c].blurp > 0.0) && self.bl_log[c].is_none() {
                continue;
            }
            let mut v: Vec<f32> = Vec::new();
            let (mut n, mut ns) = (0i64, 0i64);
            for &(_, k, b, s) in fb.iter().filter(|r| r.0 == c) {
                let b2 = &mut self.blp[c];
                if s <= 1 {
                    b2[2 * k as usize] += 1;
                    b2[2 * k as usize + 1] += s as i64;
                    v.push(b);
                    n += 1;
                    ns += s as i64;
                } else if s == crate::timing::BLUR_NOPROJ {
                    b2[6] += 1;
                } else {
                    b2[7] += 1;
                }
            }
            self.blv[c].extend_from_slice(&v);
            if let Some(l) = self.bl_log[c].as_mut() {
                let r = w.tm.c[c].blr.get(f.id as usize).copied().unwrap_or([f64::NAN; 5]);
                if r[0].is_finite() {
                    use std::io::Write;
                    v.sort_by(|a, b| a.partial_cmp(b).unwrap());
                    let p = |q: f64| g6(crate::timing::blur_pct(&v, q) as Real);
                    let _ = writeln!(l, "{} {:.6} {:.6} {} {} {} {} {} {} {} {} {}", f.id, f.t, r[0], g6((1e3 * r[1]) as Real), g6(r[2] as Real), g6(r[3] as Real), r[4] as i32, n, ns, p(0.1), p(0.5), p(0.9));
                }
            }
        }
    }

    /// `photoReacquire` (REACQ bit 1): points lost by the tracker and kept by the estimator, looked for again. The
    /// candidates (seen from a similar direction and distance as when their template was taken, one per image cell,
    /// newest first) are scored by zncc (pyramid levels 1 and 2) on a grid of 2 pixels within RER of where the
    /// estimator puts them; the drift since they were lost moves all of them by about the same offset, which is
    /// found as the consensus of their best places; only matches at that offset are aligned and used. A match is an
    /// ordinary observation of the point (which has its rows in the estimator), and the point is tracked again from
    /// then on.
    #[allow(clippy::too_many_arguments)]
    fn reacquire(
        &mut self,
        w: &Win,
        pt: &BTreeMap<i32, Pt>,
        dead: &BTreeSet<i32>,
        last_fr: &mut [i32],
        f: &Fr,
        obs: &mut Vec<Ob>,
        dl: &V,
        occ: &mut [u8],
        occ1: &mut [u8],
        cw: i32,
        ch: i32,
        tracked_c: &mut [i32; 2],
        tracked: &mut i32,
    ) {
        let _tic = Tic::new("p:photo:reacq");
        let o = self.o;
        let x = &f.x;
        let n_img = (!self.cur[1].is_empty()) as usize + 1;
        struct Cd {
            id: i32,
            c: usize,
            pred: V2,
            a: M2,
            bz: Real,
            sc: Vec<f32>,
        }
        let mut cd: Vec<Cd> = Vec::new();
        let mut qs: Vec<&PPt> = Vec::new();
        let cell = 24;
        let (gw, gh) = (self.cur[0][0].w as i32 / cell + 1, self.cur[0][0].h as i32 / cell + 1);
        let cos_a = (o.re_ang * crate::consts::PI / 180.0).cos();
        self.re_stat[5] += 1;
        let v = View { o: &self.o, kb: &self.kb, pat: &self.pat, cur: &self.cur, w, sh: w.pls_frsh(f), xs: if self.o.xblur { w.xb_frsh(f) } else { None }, kba: &self.kba, cura: &self.cura, ha: self.havea, rsv: Vec::new() };
        for c in 0..n_img {
            let mut oc2 = vec![0u8; (gw * gh) as usize];
            let pc = x.p + x.r * w.tc[c];
            let n0 = cd.len();
            for (&id, q) in self.pp.iter().rev() {
                // newest first
                if !(((cd.len() - n0) as i32) < o.re_n) {
                    break;
                }
                // (the points of auxiliary cameras are not searched for)
                if !q.dorm || f.id - q.lost_fr < o.re_min_age || q.hc >= 2 {
                    continue;
                }
                let ip = match pt.get(&id) {
                    Some(p) if !dead.contains(&id) => p,
                    _ => continue,
                };
                let (pw, ww) = ph_world(w, ip, &ph_value(w, ip, dl));
                if !(ww > 1e-4) {
                    continue;
                }
                let pe = pw / ww;
                let (v1, v0) = (pe - pc, pe - q.ph);
                let (d1, d0) = (v1.norm(), v0.norm());
                if d1 < 0.5 * d0 || d1 > 2.0 * d0 || v1.dot(&v0) < cos_a * d1 * d0 {
                    continue;
                }
                let pred = match v.proj(x, c, &pw, ww) {
                    Some(p) => p,
                    None => continue,
                };
                if (pred.x - self.kb[c].cx).hypot(pred.y - self.kb[c].cy) > o.max_r {
                    continue;
                }
                let ci = (gw - 1).min(0.max(pred.x as i32 / cell));
                let cj = (gh - 1).min(0.max(pred.y as i32 / cell));
                if oc2[(cj * gw + ci) as usize] != 0 {
                    continue;
                }
                let a = match v.warp(q, x, c, &pw, ww) {
                    Some(a) => a,
                    None => continue,
                };
                oc2[(cj * gw + ci) as usize] = 1;
                cd.push(Cd { id, c, pred, a, bz: -1.0, sc: Vec::new() });
                qs.push(q);
            }
        }
        self.re_stat[1] += cd.len() as i64;
        if (cd.len() as i32) < o.re_min_votes {
            return;
        }
        let ns = 2 * (o.re_r / 2.0) as i32 + 1; // offsets -R .. R in steps of 2 pixels
        let h2 = ns / 2;
        let nsu = ns as usize;
        cd.par_iter_mut().zip(qs.par_iter()).with_min_len(4).for_each(|(q, &t)| {
            let cur = &v.cur[q.c];
            let (l1, l2) = (1.min(cur.len() - 1), 2.min(cur.len() - 1));
            q.sc = vec![-1.0f32; nsu * nsu];
            for iy in 0..ns {
                for ix in 0..ns {
                    let px = q.pred + V2::new(2.0 * (ix - h2) as Real, 2.0 * (iy - h2) as Real);
                    if t.t[l1].is_empty() {
                        continue;
                    }
                    let mut z = match linearize_at(&cur[l1], v.pat, &t.t[l1], &q.a, &V2::new(lvl(px.x, l1), lvl(px.y, l1))) {
                        Some(li) => li.zncc,
                        None => continue,
                    };
                    if l2 != l1 && !t.t[l2].is_empty() {
                        if let Some(li) = linearize_at(&cur[l2], v.pat, &t.t[l2], &q.a, &V2::new(lvl(px.x, l2), lvl(px.y, l2))) {
                            z = 0.5 * (z + li.zncc);
                        }
                    }
                    q.sc[(iy * ns + ix) as usize] = z as f32;
                    if z > q.bz {
                        q.bz = z;
                    }
                }
            }
        });
        drop(qs);
        // (what `v` borrows of self, taken apart so that the points can be changed below)
        let (kb, pat, cur) = (&self.kb, &self.pat, &self.cur);
        let (kba, cura) = (&self.kba, &self.cura);
        let v = View { o: &o, kb, pat, cur, w, sh: w.pls_frsh(f), xs: if o.xblur { w.xb_frsh(f) } else { None }, kba, cura, ha: self.havea, rsv: Vec::new() };
        for c in 0..n_img {
            // consensus offset of this camera: every candidate votes for the places where it matches about as well as
            // at its best
            let mut vote = vec![0f32; nsu * nsu];
            let mut nv = 0;
            for q in &cd {
                if q.c == c && q.bz >= o.z {
                    nv += 1;
                    self.re_stat[2] += 1;
                    for j in 0..nsu * nsu {
                        if q.sc[j] as Real >= q.bz - 0.05 {
                            vote[j] += 1.0;
                        }
                    }
                }
            }
            if nv < o.re_min_votes {
                continue;
            }
            let mut bj = 0i32;
            let mut bv = -1.0f32;
            for iy in 1..ns - 1 {
                for ix in 1..ns - 1 {
                    // 3x3 box
                    let mut s = 0.0f32;
                    for a in -1..=1 {
                        for b in -1..=1 {
                            s += vote[((iy + a) * ns + ix + b) as usize];
                        }
                    }
                    if s > bv {
                        bv = s;
                        bj = iy * ns + ix;
                    }
                }
            }
            let (ox, oy) = (bj % ns, bj / ns);
            let mut agree = 0;
            for q in &cd {
                if q.c == c && q.bz >= o.z {
                    let mut ok = false;
                    for a in -1..=1 {
                        for b in -1..=1 {
                            if !ok {
                                ok = q.sc[((oy + a) * ns + ox + b) as usize] as Real >= q.bz - 0.05;
                            }
                        }
                    }
                    agree += ok as i32;
                }
            }
            if agree < o.re_min_votes || (agree as Real) < 0.4 * nv as Real {
                continue;
            }
            self.re_stat[3] += 1;
            for q in &cd {
                if q.c != c || q.bz < o.z {
                    continue;
                }
                let t = self.pp.get_mut(&q.id).unwrap();
                if !t.dorm {
                    continue;
                }
                let (mut bx, mut by) = (-1, -1);
                let mut bz = -1.0f32;
                for a in -2..=2 {
                    for b in -2..=2 {
                        let (ix, iy) = (ox + b, oy + a);
                        if ix >= 0 && iy >= 0 && ix < ns && iy < ns && q.sc[(iy * ns + ix) as usize] > bz {
                            bz = q.sc[(iy * ns + ix) as usize];
                            bx = ix;
                            by = iy;
                        }
                    }
                }
                if (bz as Real) < o.z {
                    continue;
                }
                let st = q.pred + V2::new(2.0 * (bx - h2) as Real, 2.0 * (by - h2) as Real);
                let mut p = st;
                let out = match align(&cur[c], pat, &t.t, &q.a, &mut p, 1, o.floor) {
                    Some(out) => out,
                    None => continue,
                };
                if out.zncc < o.z || (p - st).norm() > 4.0 {
                    continue;
                }
                if sqrt_info(&out.h, o.sig, o.min).norm() < 1e-3 {
                    continue;
                }
                let z = match v.to_est(&p, c) {
                    Some(z) => z,
                    None => continue,
                };
                // (PHW2) the direction weight of the patch
                let wm = if o.w2 {
                    match v.w2(&out.h, &p, c) {
                        Ok(m) => m,
                        Err(()) => continue,
                    }
                } else {
                    None
                };
                // (PHBLURW)
                let wm = if o.blur_w > 0.0 { v.blur_wm(wm, &p, c) } else { wm };
                if super::obs_h_on() {
                    super::obs_h_put(c, &z, &out.h);
                }
                obs.push(Ob { id: q.id, cam: c, z, w: o.re_w, gi: crate::calx::NOGZ, pi: crate::pls::NOPLS, rf: crate::timing::NORS, fid: -1, wm });
                t.dorm = false;
                t.seen = f.id;
                last_fr[q.id as usize] = i32::MAX;
                self.re_now.insert(q.id);
                self.re_stat[4] += 1;
                self.re_stat[7] += (c != t.hc) as i64;
                if c == 0 || o.cams > 1 {
                    let ci = cell_of(&p, o.cell, cw, ch);
                    if c == 1 {
                        occ1[ci] = 1;
                    } else {
                        occ[ci] = 1;
                    }
                }
                *tracked += 1;
                tracked_c[if o.cams > 1 { c } else { 0 }] += 1;
            }
        }
    }
}

/// `photoRealign` (PHRELIN=1): after the solve of the newest frame its photometric observations are aligned again
/// from the updated prediction; true if any changed
pub(crate) fn realign(e: &mut Brk) -> bool {
    let _tic = Tic::new("p:photo:realign");
    // (per observation: the new measurement, the pixel and the correlation (PHRENEW), the counts)
    let res: Vec<(Option<(V2, V2, Real, Option<M2>)>, Cnt)> = {
        let (w, ph, pt) = (&e.w, &e.ph, &e.pt);
        let h = w.fr.back().unwrap();
        let rsv: Vec<Option<crate::timing::RsView>> = (0..crate::MAXCAM).map(|c| if c >= 2 && ph.havea[c] { w.rs_view(h, c, ph.o.aux[c].lev) } else { None }).collect();
        let v = View { o: &ph.o, kb: &ph.kb, pat: &ph.pat, cur: &ph.cur, w, sh: w.pls_frsh(h), xs: if ph.o.xblur { w.xb_frsh(h) } else { None }, kba: &ph.kba, cura: &ph.cura, ha: ph.havea, rsv };
        h.obs
            .par_iter()
            .with_min_len(8)
            .map(|ob| {
                let mut cn = Cnt::default();
                if ob.id < ph.id0 || ph.re_now.contains(&ob.id) {
                    return (None, cn);
                }
                // (not the points whose template was taken in this frame)
                let (q, p) = match (ph.pp.get(&ob.id), pt.get(&ob.id)) {
                    (Some(q), Some(p)) if q.tpl_fr() != h.id => (q, p),
                    _ => return (None, cn),
                };
                let (pw, ww) = ph_world(w, p, &p.f);
                let z = v.obs_z(&h.x, h.id, ob.id, q, &pw, ww, ob.cam, true, &mut cn).ok().map(|r| (r.0.z, r.1, r.2, r.0.wm));
                (z, cn)
            })
            .collect()
    };
    let mut n = 0i64;
    let ideal = e.w.cam;
    let Win { x: xk, fr, .. } = &mut e.w;
    let xk: &crate::calx::CalX = xk;
    let h = fr.back_mut().unwrap();
    for (k, (z, cn)) in res.iter().enumerate() {
        e.ph.add(cn);
        if let Some((z, px, zc, wm)) = z {
            if e.ph.rn.on {
                // (PHRENEW) the alignment in the template's camera made again: its pixel and correlation
                let (id, cam) = (h.obs[k].id, h.obs[k].cam);
                if e.ph.pp.get(&id).map_or(false, |q| q.hc == cam) {
                    if let Ok(i) = e.ph.rn.now.binary_search_by_key(&id, |r| r.0) {
                        e.ph.rn.now[i] = (id, *px, *zc);
                    }
                }
            }
            h.obs[k].z = *z;
            if e.ph.o.w2 {
                // (PHW2) the direction weight of the new alignment
                h.obs[k].wm = *wm;
            }
            // (camera intrinsics as states: a new measurement made with the factory model)
            xk.intr_set(&ideal, h, k);
            n += 1;
        }
    }
    if e.w.pls.on && n > 0 {
        // (PLS) the pixels of the measurements made again; their shifts are set by the next solve's refresh
        let fi = e.w.fr.len() - 1;
        for (k, (z, _)) in res.iter().enumerate() {
            if z.is_some() {
                e.w.pls_remeasured(fi, k);
            }
        }
    }
    e.ph.realigned += n;
    n > 0
}

#[cfg(test)]
mod tests {
    use super::*;

    /// (HISTREHOST) the consensus by groups: a group below the minimum keeps none; in a group the points within the
    /// limit of its own median offset stay, whatever the other groups' offsets
    #[test]
    fn rehost_group_consensus() {
        let d = |x: Real, y: Real| V2::new(x, y);
        let offs = vec![
            // group 5: five points near (2, -1), one far off
            (0, 5, d(2.0, -1.0)),
            (1, 5, d(2.5, -1.2)),
            (2, 5, d(1.8, -0.7)),
            (3, 5, d(2.1, -1.1)),
            (4, 5, d(9.0, 4.0)),
            (5, 5, d(2.2, -0.9)),
            // group 9: four points (below the minimum)
            (6, 9, d(0.0, 0.0)),
            (7, 9, d(0.1, 0.0)),
            (8, 9, d(0.0, 0.1)),
            (9, 9, d(0.1, 0.1)),
            // group 2: five points near (-6, 3), another median
            (10, 2, d(-6.0, 3.0)),
            (11, 2, d(-6.2, 3.1)),
            (12, 2, d(-5.9, 2.8)),
            (13, 2, d(-6.1, 3.3)),
            (14, 2, d(-6.0, 2.9)),
        ];
        let (mut kept, ng) = group_consensus(&offs, 5, 3.0);
        kept.sort();
        assert_eq!(ng, 2);
        assert_eq!(kept, vec![0, 1, 2, 3, 5, 10, 11, 12, 13, 14]);
        // one group of all: the median moves, the far group goes
        let one: Vec<(usize, i32, V2)> = offs.iter().map(|&(i, _, o)| (i, 0, o)).collect();
        let (kept, ng) = group_consensus(&one, 5, 3.0);
        assert_eq!(ng, 1);
        assert!(!kept.contains(&10) && !kept.contains(&4) && kept.contains(&0) && kept.contains(&6));
        assert_eq!(group_consensus(&[], 5, 3.0), (Vec::new(), 0));
        assert_eq!(group_consensus(&offs[..4], 5, 3.0).1, 0);
    }

    /// (PHRETRY) the life of a point with rows and no raw observation left, lost in frame `lost` (last seen in
    /// `lost` - 1), not found again: `last_fr` is at every frame what it is without the switch (REACQ: the dormant
    /// value; without REACQ: last seen, as when the template is dropped); the estimator's removal test (slide.rs
    /// `gone_pt` and `Photo::is_rt`) spares it at every slide of the window (frames `lost` .. `lost` + n - 1) and
    /// after the window (the front end clears `rt` at frame `lost` + n) decides exactly as without the switch
    #[test]
    fn retry_window_life() {
        let (seen, lost, id) = (99, 100, 7i32);
        let mut p = crate::points::Pt::default();
        p.a = M::zeros(3, 4);
        for &(reacq, hist) in &[(0, false), (2, false), (2, true), (1, false)] {
            for &gap in &[30, 3] {
                let o0 = Opts { reacq, gap_max: gap, ..Opts::default() };
                // without the switch: REACQ makes it dormant with this `last_fr`; without REACQ it is dropped
                let today = if reacq != 0 { if hist { seen } else { seen + gap } } else { seen };
                if reacq != 0 {
                    assert_eq!(rt_lost(&o0, hist, seen), today);
                }
                for &n in &[0, 1, 2, 8, 40] {
                    let o = Opts { rt_n: n, ..o0 };
                    let mut ph = Photo { o, ..Photo::default() };
                    let mut lf = vec![i32::MAX; 10];
                    // the loss (as in the merge of `track`)
                    lf[id as usize] = if reacq != 0 || n > 0 { rt_lost(&o, hist, seen) } else { seen };
                    assert_eq!(lf[id as usize], today);
                    ph.pp.insert(id, PPt { dorm: true, rt: n > 0, lost_fr: lost, seen, ..PPt::default() });
                    for back in lost..lost + n + 40 {
                        if n > 0 && back == lost + n {
                            // the window's last try failed
                            ph.pp.get_mut(&id).unwrap().rt = false;
                        }
                        let gone = crate::slide::gone_pt(&p, &lf, id, back) && !ph.is_rt(id);
                        let gone_today = crate::slide::gone_pt(&p, &lf, id, back);
                        if back < lost + n {
                            assert!(!gone, "reacq {} hist {} gap {} n {}: let go at {}", reacq, hist, gap, n, back);
                        } else {
                            assert_eq!(gone, gone_today, "reacq {} hist {} gap {} n {}: frame {}", reacq, hist, gap, n, back);
                        }
                    }
                }
            }
        }
    }

    #[test]
    fn retry_age_bins() {
        let want = [(1, 0), (2, 1), (3, 2), (4, 2), (5, 3), (8, 3), (9, 4), (40, 4)];
        for &(a, b) in &want {
            assert_eq!(rt_age_bin(a), b, "age {}", a);
        }
    }

    /// (HISTID) candidates: born after the loss, in a camera where the point is predicted, within the radius;
    /// nearest first, ties by camera and then by the order of the live points
    #[test]
    fn histid_candidates() {
        let l = |c: usize, x: Real, y: Real, id: i32, born: i32| IdLive { c, px: V2::new(x, y), id, born };
        let live = vec![
            l(0, 105.0, 100.0, 10, 50), // 5 px, born after the loss
            l(0, 101.0, 100.0, 11, 40), // 1 px, born before the loss: not a candidate
            l(0, 100.0, 103.0, 12, 46), // 3 px
            l(1, 200.0, 203.0, 12, 46), // camera 1, 3 px: tie with the one above, camera 0 first
            l(0, 125.0, 100.0, 13, 60), // 25 px: outside
            l(1, 220.0, 200.0, 14, 60), // camera 1, 20 px: on the limit, inside
            l(0, 100.0, 100.0, 15, 45), // born in the frame of the loss: not a candidate
        ];
        let pred = [Some(V2::new(100.0, 100.0)), Some(V2::new(200.0, 200.0))];
        let c = id_cands(&pred, &live, 45, 20.0);
        let ks: Vec<usize> = c.iter().map(|x| x.1).collect();
        assert_eq!(ks, vec![2, 3, 0, 5]);
        assert!((c[0].0 - 3.0).abs() < 1e-9 && (c[2].0 - 5.0).abs() < 1e-9);
        // not predicted in camera 1: only camera 0's
        let c1 = id_cands(&[pred[0], None], &live, 45, 20.0);
        assert_eq!(c1.iter().map(|x| x.1).collect::<Vec<_>>(), vec![2, 0]);
        // a single camera (no entry for camera 1)
        assert_eq!(id_cands(&pred[..1], &live, 45, 20.0).len(), 2);
        assert!(id_cands(&pred, &[], 45, 20.0).is_empty());
    }

    /// (HISTID) the persistence: n consecutive frames with the same live point, camera and an offset within s of the
    /// first frame's; a failed frame, a gap, another live point, another camera or a drifting offset start again
    #[test]
    fn histid_persistence() {
        let o = |x: Real, y: Real| V2::new(x, y);
        let (n, s) = (3, 2.0);
        let mut p = IdPend::NONE;
        let mut r;
        // three frames with B = 7 in camera 0, offsets within 2 px of the first one's
        for (k, off) in [o(4.0, 1.0), o(5.0, 2.0), o(5.5, 0.0)].iter().enumerate() {
            (p, r) = id_step(&p, 10 + k as i32, Some((7, 0, *off)), n, s);
            assert_eq!(p.n, k as i32 + 1);
            assert_eq!(r, k == 2);
            assert_eq!(p.off0, o(4.0, 1.0));
        }
        // a fourth frame: still reached (the consensus may have refused the third)
        (p, r) = id_step(&p, 13, Some((7, 0, o(4.0, 2.5))), n, s);
        assert!(r && p.n == 4);
        // offset drifted beyond s from the first one's: starts again from this frame
        let (q, r2) = id_step(&p, 14, Some((7, 0, o(7.0, 1.0))), n, s);
        assert!(!r2 && q.n == 1 && q.off0 == o(7.0, 1.0) && q.fr == 14);
        // another live point (nearer and passing): starts again
        let (q, r2) = id_step(&p, 14, Some((8, 0, o(4.0, 1.0))), n, s);
        assert!(!r2 && q.n == 1 && q.b == 8);
        // another camera
        let (q, _) = id_step(&p, 14, Some((7, 1, o(4.0, 1.0))), n, s);
        assert!(q.n == 1 && q.c == 1);
        // a frame skipped
        let (q, _) = id_step(&p, 15, Some((7, 0, o(4.0, 1.0))), n, s);
        assert_eq!(q.n, 1);
        // nothing passed: reset
        let (q, r2) = id_step(&p, 14, None, n, s);
        assert!(!r2 && q == IdPend::NONE);
        // HISTIDN=1: the first frame suffices
        assert!(id_step(&IdPend::NONE, 3, Some((1, 0, o(0.0, 0.0))), 1, s).1);
    }

    /// (HISTID) one live point for one dormant point: the nearest aligned pixel, ties by the smaller index
    #[test]
    fn histid_resolve() {
        let hits = vec![(3, 7, 0.8), (5, 7, 0.4), (6, 9, 1.0), (8, 7, 0.4), (9, 11, 0.2)];
        assert_eq!(id_resolve(&hits), vec![false, true, true, false, true]);
        assert!(id_resolve(&[]).is_empty());
    }

    #[test]
    fn histid_gap_bins() {
        let want = [(0, 0), (9, 0), (10, 1), (19, 1), (20, 2), (49, 2), (50, 3), (99, 3), (100, 4), (299, 4), (300, 5), (5000, 5)];
        for &(g, b) in &want {
            assert_eq!(id_gap_bin(g), b, "gap {}", g);
        }
    }
}
