//! The per-frame work of the photometric front end (brk_photo.inc): the observation of a point by alignment of its
//! template from the predicted place (`photoObs`), the stereo search of a new point (`phStereoInit`), the frame
//! (`photoTrack`: live points, points kept to be found again, new points), the search for lost points
//! (`photoReacquire`) and the realignment after the solve (`photoRealign`).
//!
//! The OpenMP loops of the C++ are rayon loops whose items do not depend on each other; their results are merged in
//! the order of the serial loop, and the counters the C++ increments atomically are kept per item and summed.
use crate::Real;
use super::align::{align, align_xblur, eig2, linearize_at, lvl, make_patch, make_template, sqrt_info, Pattern, M2};
use super::cand::{candidates, cell_best, Cand};
use super::img::{self, Img};
use super::{ph_value, ph_world, Cnt, Opts, PPt, PhPre, Photo, PHD};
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
pub(super) static XB_OK: std::sync::atomic::AtomicU64 = std::sync::atomic::AtomicU64::new(0);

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
    /// PHXBLUR=1)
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
        let ray = self.kbc(c).unproj(px);
        if !(ray.z > 0.05 * ray.norm()) {
            return None;
        }
        Some(self.w.cam.project(&V3::new(ray.x / ray.z, ray.y / ray.z, 1.0), None))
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
        if (pred.x - self.kbc(c).cx).hypot(pred.y - self.kbc(c).cy) > max_r + 10.0 {
            lost!(1);
        }
        let mut p = pred;
        let mut lev = o.lev;
        if c == pt.hc && o.trace > 0 && !pt.stereo && fid - pt.born <= o.trace {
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
        let mut out = match align(self.curc(c), self.pat, &pt.t, &a, &mut p, lev, o.floor) {
            Some(out) => out,
            None => lost!(1),
        };
        if o.xblur && c < 2 && !pt.tm.is_empty() {
            // (PHXBLUR) template x target kernel against image x host kernel when the two smears differ
            if let Some(vt_img) = self.smear(c, &p) {
                let vh_img = a * pt.vh;
                if (vt_img.norm() - vh_img.norm()).abs().max((vt_img - vh_img).norm().min((vt_img + vh_img).norm())) > o.xb_min {
                    if let Some(ai) = a.try_inverse() {
                        let vt_host = ai * vt_img;
                        // (samples every 0.5 px along the longer segment, at most PHXBN)
                        let ns = (((2.0 * vt_img.norm().max(vh_img.norm())).ceil() as usize) + 1).min(o.xb_n).max(2);
                        let mut p2 = p;
                        XB_TRY.fetch_add(1, std::sync::atomic::Ordering::Relaxed);
                        if let Some(o2) = align_xblur(&self.curc(c)[0], self.pat, &pt.tm, self.pat.r + o.xb_m, &a, &mut p2, &vt_host, &vh_img, ns, o.floor) {
                            XB_OK.fetch_add(1, std::sync::atomic::Ordering::Relaxed);
                            out = o2;
                            p = p2;
                        }
                    }
                }
            }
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
        // (an observation of an auxiliary camera: its weight, the row of its pixel when it has a time model)
        let (wt, rf) = if c >= 2 { (o.w * o.aux[c].w, self.rv(c).map_or(crate::timing::NORS, |rv| rv.rf(p.y))) } else { (o.w, crate::timing::NORS) };
        Ok((Ob { id, cam: c, z, w: wt, gi: crate::calx::NOGZ, pi: crate::pls::NOPLS, rf, fid: -1 }, p))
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
                ss.push(S { px, z, s: sc });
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
        cn.si[0] += 1;
        let (pinf, ok) = self.kbc(oc).proj(&(r10 * pt.ray[0]));
        // (PLS: the point at infinity at the row time of the measured place)
        let (pinf, ok) = if ok && (sh.is_some() || rsx.is_some()) { shifted(0.0, &p) } else { (pinf, ok) };
        let disp = if ok { (p - pinf).norm() } else { 0.0 };
        let (wt, rf) = if oc >= 2 { (o.w * o.aux[oc].w, rsx.map_or(crate::timing::NORS, |rv| rv.rf(p.y))) } else { (o.w, crate::timing::NORS) };
        Some((Ob { id: -1, cam: oc, z, w: wt, gi: crate::calx::NOGZ, pi: crate::pls::NOPLS, rf, fid: -1 }, disp))
    }
}

/// a live or kept point in the tracking of a frame
pub(super) struct Tr {
    pub(super) id: i32,
    /// 0 gone, 2 to align, 3 aligned, 4 lost, 5 dormant (to try), 6 dormant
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
    pub(super) p: V3,
    pub(super) w: Real,
    pub(super) cn: Cnt,
    pub(super) xcam: i64,
    tried2: i64,
    /// (auxiliary cameras, by camera) observations in its image of a point of a primary camera; of a point of its
    /// image: there, in the primary cameras
    n2: [[i64; 3]; crate::MAXCAM],
}

/// the checks of a new-point candidate (template, corner test, stereo search)
pub(super) struct Nc {
    pub(super) q: PPt,
    /// 0 dropped silently, 1 not corner-like, 3 complete
    pub(super) st: u8,
    pub(super) so: Option<Ob>,
    pub(super) z: V2,
    pub(super) cn: Cnt,
    /// (a point of an auxiliary camera) its observation in the partner camera (`so`: in the anchor camera)
    pub(super) so2: Option<Ob>,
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
    img::load_cam(dir, c, file, gamma).map(|im| img::pyramid(im, lev))
}

/// cell of a pixel in the occupancy grid
fn cell_of(px: &V2, cell: i32, cw: i32, ch: i32) -> usize {
    let cx = (cw - 1).min(0.max(px.x as i32 / cell));
    let cy = (ch - 1).min(0.max(px.y as i32 / cell));
    (cy * cw + cx) as usize
}

impl Photo {
    /// `photoTrack`: observations of the new frame f (state after the inertial prediction; not yet in the window),
    /// appended to obs
    pub(crate) fn track(&mut self, w: &Win, pt: &BTreeMap<i32, Pt>, dead: &BTreeSet<i32>, last_fr: &mut Vec<i32>, f: &Fr, obs: &mut Vec<Ob>) {
        let _tic = Tic::new("p:photo");
        self.re_now.clear();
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
        let n_img: usize = if o.stereo != 0 || o.cams > 1 || o.xfollow || o.reacq != 0 { 2 } else { 1 };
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
                    self.cura[c] = img::pyramid(im, o.lev);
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
                        r.pyra[*c] = img::pyramid(im, o.lev);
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
        let cos_re = (o.re_ang * crate::consts::PI / 180.0).cos();
        {
            // alignment of the live points: independent of each other, done in parallel; merged in id order
            let tprep = Tic::new("p:trk:prep");
            let mut tr: Vec<Tr> = Vec::with_capacity(self.pp.len());
            let mut qs: Vec<&PPt> = Vec::with_capacity(self.pp.len());
            for (&id, q) in &self.pp {
                let mut t = Tr { id, st: 0, pc: 0, reacq: false, px: V2::zeros(), obs: Vec::new(), st1: false, known: false, has_rows: false, p: V3::zeros(), w: 0.0, cn: Cnt::default(), xcam: 0, tried2: 0, n2: [[0; 3]; crate::MAXCAM] };
                match pt.get(&id) {
                    Some(p) if !dead.contains(&id) => {
                        if q.dorm {
                            // (HIST) kept as long as the estimator keeps the point; looked for when a keyrig hosts it
                            let hk = w.hist.o.on && (p.keep || p.hh >= 0);
                            t.st = if !hk && f.id - q.seen > o.gap_max { 0 } else { 6 };
                            let try2 = if w.hist.o.on { p.hh >= 0 && p.refs.is_empty() && f.id - q.lost_fr >= o.re_min_age2.max(w.hist.o.gap_min) } else { (o.reacq & 2) != 0 && f.id - q.lost_fr >= o.re_min_age2 };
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
                    if v.ha[hc] {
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
                match v.obs(x, f.id, t.id, q, &t.p, t.w, hc, true, &mut t.cn) {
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
                    Ok((ob, px)) => {
                        t.obs.push(ob);
                        t.px = px;
                        t.st = 3;
                        if o.stereo != 0 {
                            if let Ok((ob, _)) = v.obs(x, f.id, t.id, q, &t.p, t.w, 1 - hc, true, &mut t.cn) {
                                t.obs.push(ob);
                                t.st1 = true;
                            }
                        }
                        // (a point of a primary camera followed into the auxiliary cameras' images, once its
                        // distance is known)
                        for &ac in &o.auxc[..o.naux] {
                            if (o.aux[ac].use_ & 1) != 0 && v.ha[ac] && t.known {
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
            drop(qs);
            if w.hist.o.on {
                // (HIST) consensus of the points of keyrigs found in this frame: their offsets from the predictions
                // agree (a heading error moves them together); too few, or off the median: not found
                let mut offs: Vec<(usize, V2)> = Vec::new();
                for (i, t) in tr.iter().enumerate() {
                    if t.reacq {
                        if let Some(pr) = v.proj(x, t.pc, &t.p, t.w) {
                            offs.push((i, t.px - pr));
                        }
                    }
                }
                let n_found = tr.iter().filter(|t| t.reacq).count();
                let mut ok = vec![false; tr.len()];
                if offs.len() as i32 >= w.hist.o.n_min {
                    let med = |k: usize| -> Real {
                        let mut s: Vec<Real> = offs.iter().map(|o| o.1[k]).collect();
                        s.sort_by(|a, b| a.partial_cmp(b).unwrap_or(std::cmp::Ordering::Equal));
                        s[s.len() / 2]
                    };
                    let m = V2::new(med(0), med(1));
                    for (i, d) in &offs {
                        ok[*i] = (d - m).norm() <= w.hist.o.cons;
                    }
                    self.hk_stat[2] += 1;
                    self.hk_off += f64::from(m.norm());
                }
                let mut n_ok = 0;
                for (i, t) in tr.iter_mut().enumerate() {
                    if t.reacq && !ok[i] {
                        t.reacq = false;
                        t.obs.clear();
                        t.st = 6;
                    }
                    n_ok += t.reacq as i64;
                }
                self.hk_stat[0] += n_found as i64;
                self.hk_stat[1] += n_ok;
            }
            let _tm = Tic::new("p:trk:merge");
            for t in tr.iter_mut() {
                self.add(&t.cn);
                self.xcam += t.xcam;
                self.re_stat2[0] += t.tried2;
                if t.st == 6 {
                    continue;
                }
                if t.st != 3 {
                    self.why[5] += (t.st == 0) as i64;
                    self.stat[1] += 1;
                    if t.st == 4 && o.reacq != 0 && t.has_rows && t.w > 1e-4 {
                        // the estimator knows where it is: kept, to be found again
                        let q = self.pp.get_mut(&t.id).unwrap();
                        q.dorm = true;
                        q.lost_fr = f.id;
                        q.hd = (t.p / t.w - q.ph).norm();
                        // (HIST: the estimator decides whether it keeps the point; the template stays while it does)
                        last_fr[t.id as usize] = if w.hist.o.on { q.seen } else { q.seen + o.gap_max };
                        self.re_stat[0] += 1;
                        continue;
                    }
                    self.drop_pt(last_fr, t.id);
                    continue;
                }
                let q = self.pp.get_mut(&t.id).unwrap();
                if t.reacq {
                    q.dorm = false;
                    last_fr[t.id as usize] = i32::MAX;
                    self.re_now.insert(t.id);
                    self.re_stat2[1] += 1;
                    self.re_stat2[2] += (t.pc != q.hc) as i64;
                    for ob in t.obs.iter_mut() {
                        ob.w = o.re_w;
                    }
                }
                obs.extend_from_slice(&t.obs);
                q.seen = f.id;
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
            let cand = if hc_n >= 2 {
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
            let v = View { o: &self.o, kb: &self.kb, pat: &self.pat, cur: &self.cur, w, sh: w.pls_frsh(f), xs: if self.o.xblur { w.xb_frsh(f) } else { None }, kba: &self.kba, cura: &self.cura, ha: havea, rsv: rsv.clone() };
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
                    .map(|c| {
                        let mut nc = Nc { q: PPt::default(), st: 0, so: None, z: V2::zeros(), cn: Cnt::default(), so2: None };
                        let q = &mut nc.q;
                        q.u = V2::new(c.x as Real, c.y as Real);
                        q.hc = hc_n;
                        match make_template(v.curc(hc_n), v.pat, &q.u) {
                            Some(t) => q.t = t,
                            None => return nc,
                        }
                        if o.xblur && hc_n < 2 {
                            // (PHXBLUR) the patch with margin and the host's smear (none at the border: plain alignment)
                            if let (Some(tm), Some(vh)) = (make_patch(&v.curc(hc_n)[0], &q.u, v.pat.r + o.xb_m), v.smear(hc_n, &q.u)) {
                                q.tm = tm;
                                q.vh = vh;
                            }
                        }
                        if o.corn > 0.0 {
                            // corner-like points only: both directions of the patch gradient carry information
                            let li = match linearize_at(&v.curc(hc_n)[0], v.pat, &q.t[0], &M2::identity(), &q.u) {
                                Some(li) => li,
                                None => return nc,
                            };
                            let (lam, _) = eig2(&li.h);
                            if lam[0] < o.corn * lam[1] || lam[0] < o.floor * v.pat.off.len() as Real {
                                nc.st = 1;
                                return nc;
                            }
                        }
                        q.ray[0] = v.kbc(hc_n).unproj(&q.u);
                        if o.hor_el > -90.0 {
                            let dw = x.r * (w.rc[hc_n] * q.ray[0]);
                            if dw.z > (o.hor_el * crate::consts::PI / 180.0).sin() * dw.norm() {
                                return nc;
                            }
                        }
                        match v.to_est(&q.u, hc_n) {
                            Some(z) => nc.z = z,
                            None => return nc,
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
                        q.born = f.id;
                        q.seen = f.id;
                        let mut disp = 0.0;
                        if hc_n >= 2 {
                            // (its observations in the primary cameras: the anchor (RGB=1: the left SLAM camera,
                            // next to the RGB camera; the estimator hosts the point there) is required, the partner
                            // gives the distance)
                            let a = o.aux[hc_n];
                            let mut scr = Cnt::default();
                            match v.stereo_init_c(q, a.anchor, &mut scr) {
                                Some((ob, _)) => nc.so = Some(ob),
                                None => {
                                    if a.host < 2 {
                                        nc.st = 2;
                                        return nc;
                                    }
                                }
                            }
                            if a.partner >= 0 {
                                if let Some((ob, d)) = v.stereo_init_c(q, a.partner as usize, &mut scr) {
                                    nc.so2 = Some(ob);
                                    disp = d;
                                    q.stereo = true;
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
                        nc
                    })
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
                        let ob2 = Ob { id, cam: hc_n, z: nc.z, w: o.w * a.w, gi: crate::calx::NOGZ, pi: crate::pls::NOPLS, rf, fid: -1 };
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
                        obs.push(Ob { id, cam: hc_n, z: nc.z, w: o.w, gi: crate::calx::NOGZ, pi: crate::pls::NOPLS, rf: crate::timing::NORS, fid: -1 });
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
            eprintln!("{}", line);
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
                obs.push(Ob { id: q.id, cam: c, z, w: o.re_w, gi: crate::calx::NOGZ, pi: crate::pls::NOPLS, rf: crate::timing::NORS, fid: -1 });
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
    let res: Vec<(Option<V2>, Cnt)> = {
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
                let (q, p) = match (ph.pp.get(&ob.id), pt.get(&ob.id)) {
                    (Some(q), Some(p)) if q.born != h.id => (q, p),
                    _ => return (None, cn),
                };
                let (pw, ww) = ph_world(w, p, &p.f);
                let z = v.obs(&h.x, h.id, ob.id, q, &pw, ww, ob.cam, true, &mut cn).ok().map(|r| r.0.z);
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
        if let Some(z) = z {
            h.obs[k].z = *z;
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
