//! (PHRENEW) Renewing the template of a point. A point's template (one per pyramid level, the margin patch of
//! PHXBLUR) is taken when the point is made and, without this switch, never again. With `PHRENEW=1`, after the solve
//! of a frame (`photo_after`), the template of a point is taken again from that frame when
//!   - the point was aligned in this frame in its template's camera (not found again in this frame), the observation
//!     survived the gate, and the alignment's correlation was at least PHRENEWZ (0.9);
//!   - at least PHRENEWMIN (5) frames have passed since the template was taken;
//!   - and one of: (a) the smear at the point in this frame is shorter than that of the template's frame by at least
//!     PHRENEWSM px (1.0; 0: off); (b) PHRENEWAGE > 0 and the template is at least that many frames old, and this
//!     frame's smear is not longer than the template's; (c) PHRENEWWARP > 0 and the warp from the template's view to
//!     this view has a singular value outside [1 / PHRENEWWARP, PHRENEWWARP], and this frame's smear is not longer.
//! The smear of a frame at a pixel is the length of the segment of `pls::smear_seg` (the rotation over the exposure,
//! as PHXBLUR has it; `PPt::vh` for the template's own frame); unknown (no exposure): no renewal.
//! What moves to this frame: the template (taken at the aligned sub-pixel position in this frame's pyramid), the
//! margin patch (PHXBLUR), the pixel, the rays, the camera pose of the view at the solved state (at the row time of
//! the pixel with the row-time model, as creation does), the row time, the smear, the template's frame `PPt::tf`.
//! The point of the estimator (host, chart, rows) does not change: only the front end's reference does.
//! Only points of the SLAM cameras 0, 1 (the smear is not defined for auxiliary cameras). Refused with the GPU front
//! end (its templates live on the device).
//! `PHRENEWLOG=<n>`: every n-th frame a line with the frame's renewals.
use crate::Real;
use super::align::{make_patch, make_template, M2};
use super::track::View;
use super::{ph_world, PPt, PHD};
use crate::brk::Brk;
use crate::config::env;
use crate::mat::*;
use std::collections::BTreeSet;

/// switches and counts of PHRENEW
#[derive(Clone, Debug, Default)]
pub struct Renew {
    pub on: bool,
    /// PHRENEWZ (0.9), PHRENEWMIN (5), PHRENEWSM (1.0 px), PHRENEWAGE (0: off), PHRENEWWARP (0: off), PHRENEWLOG (0)
    pub z: Real,
    pub min: i32,
    pub sm: Real,
    pub age: i32,
    pub warp: Real,
    pub log: i32,
    /// the alignments of the newest frame in the template's camera that were accepted (track.rs, merged in id
    /// order): id, pixel (level 0), correlation
    pub(crate) now: Vec<(i32, V2, Real)>,
    /// renewals by reason (a) sharper, (b) old, (c) warped
    pub n: [i64; 3],
    /// points ended (dropped, or alive at the end): that lived more than 10 frames (from creation to the last
    /// observation), the renewals of those, renewed at least once (all points)
    pub ended: [i64; 3],
}

impl Renew {
    /// the switches (photo_setup)
    pub fn setup() -> Renew {
        Renew {
            on: env("PHRENEW", 0.0) > 0.0,
            z: env("PHRENEWZ", 0.9),
            min: env("PHRENEWMIN", 5.0) as i32,
            sm: env("PHRENEWSM", 1.0),
            age: env("PHRENEWAGE", 0.0) as i32,
            warp: env("PHRENEWWARP", 0.0),
            log: env("PHRENEWLOG", 0.0) as i32,
            ..Default::default()
        }
    }
    /// a point leaves the front end (dropped, or at the end of the run)
    pub(crate) fn end(&mut self, q: &PPt) {
        if q.seen - q.born > 10 {
            self.ended[0] += 1;
            self.ended[1] += i64::from(q.nr);
        }
        self.ended[2] += (q.nr > 0) as i64;
    }
    /// the reason of a renewal: 1 (a) sharper, 2 (b) old, 3 (c) warped, 0 none. `age`: frames since the template was
    /// taken; `z`: correlation of this frame's alignment; `l_now`, `l_tpl`: smear lengths (px) at the point in this
    /// frame and in the template's frame (NaN: unknown); `sv`: singular values of the warp from the template's view
    /// to this one (smaller, larger; None: not computed)
    pub fn reason(&self, age: i32, z: Real, l_now: Real, l_tpl: Real, sv: Option<(Real, Real)>) -> u8 {
        if !(z >= self.z) || age < self.min || !l_now.is_finite() || !l_tpl.is_finite() {
            return 0;
        }
        if self.sm > 0.0 && l_now <= l_tpl - self.sm {
            return 1;
        }
        if l_now > l_tpl {
            return 0;
        }
        if self.age > 0 && age >= self.age {
            return 2;
        }
        if let (true, Some((s0, s1))) = (self.warp > 0.0, sv) {
            if s0 < 1.0 / self.warp || s1 > self.warp {
                return 3;
            }
        }
        0
    }
}

/// singular values of a 2 x 2 matrix (smaller, larger)
pub fn sv2(a: &M2) -> (Real, Real) {
    let e = 0.5 * (a[(0, 0)] + a[(1, 1)]);
    let f = 0.5 * (a[(0, 0)] - a[(1, 1)]);
    let g = 0.5 * (a[(1, 0)] + a[(0, 1)]);
    let h = 0.5 * (a[(1, 0)] - a[(0, 1)]);
    let q = e.hypot(h);
    let r = f.hypot(g);
    ((q - r).abs(), q + r)
}

/// the new reference of a point: template, margin patch, pixel, rays, pose of the view, row time, smear
struct New {
    id: i32,
    why: u8,
    t: Vec<Vec<f32>>,
    tm: Vec<f32>,
    u: V2,
    ray: [V3; 3],
    rh: M3,
    ph: V3,
    dh: Real,
    vh: V2,
}

/// HOOK (photo_after, after the solve, the gate and the sky test of the newest frame): the renewals of the frame
pub(crate) fn after(e: &mut Brk) {
    let now = std::mem::take(&mut e.ph.rn.now);
    let h = match e.w.fr.back() {
        Some(h) => h,
        None => return,
    };
    let fid = h.id;
    let mut news: Vec<New> = Vec::new();
    if !now.is_empty() {
        let (w, ph, pt, dead) = (&e.w, &e.ph, &e.pt, &e.dead);
        // the observations the frame ended with (after the gate), by point and camera
        let kept: BTreeSet<(i32, usize)> = h.obs.iter().filter(|o| o.id >= ph.id0).map(|o| (o.id, o.cam)).collect();
        // the frame at the solved state: the row-time model, the smear's inputs
        let v = View { o: &ph.o, kb: &ph.kb, pat: &ph.pat, cur: &ph.cur, w, sh: w.pls_frsh(h), xs: w.xb_frsh(h), kba: &ph.kba, cura: &ph.cura, ha: ph.havea, rsv: Vec::new() };
        let rn = &ph.rn;
        for &(id, px, z) in &now {
            let q = match ph.pp.get(&id) {
                Some(q) => q,
                None => continue,
            };
            let c = q.hc;
            if q.dorm || c >= 2 || !kept.contains(&(id, c)) || dead.contains(&id) || ph.re_now.contains(&id) {
                continue;
            }
            // (PHRENEW, open) a point of a keyrig found again is left alone in the frame it is found (`re_now`), but
            // renewed like any other point once it is tracked again; with PHXBLUR `z` is the correlation of the
            // cross-blurred alignment when that one replaced the plain one
            let age = fid - q.tpl_fr();
            if age < rn.min || !(z >= rn.z) {
                continue;
            }
            let p = match pt.get(&id) {
                Some(p) => p,
                None => continue,
            };
            let vn = v.smear(c, &px);
            let l_now = vn.map_or(Real::NAN, |s| s.norm());
            let l_tpl = q.vh.norm();
            // the view of this frame: the camera at the solved state, at the row time of the pixel (PLS), as creation
            let ray0 = ph.kb[c].unproj(&px);
            let (dh, x) = match v.sh.as_ref() {
                Some(sh) => {
                    let d = w.pls_d_px(sh, c, &px, v.sh_speed(c, &ray0, &px));
                    (d, sh.nav(&h.x, d))
                }
                None => (0.0, h.x),
            };
            // (PHRENEW, open) the warp at the solved state and the row time of the aligned pixel (the tracking's warp is
            // at the predicted state and the row time of the predicted place); a warp `View::warp` refuses (its
            // determinant outside 0.25 .. 4) gives no reason (c)
            let sv = if rn.warp > 0.0 {
                let (pw, ww) = ph_world(w, p, &p.f);
                v.warp(q, &x, c, &pw, ww).map(|a| sv2(&a))
            } else {
                None
            };
            let why = rn.reason(age, z, l_now, l_tpl, sv);
            if why == 0 {
                continue;
            }
            let t = match make_template(&ph.cur[c], &ph.pat, &px) {
                Some(t) => t,
                None => continue,
            };
            // (PHXBLUR) the margin patch of the new view (none at the border: plain alignment, as at creation)
            let tm = if ph.o.xblur { make_patch(&ph.cur[c][0], &px, ph.pat.r + ph.o.xb_m).unwrap_or_default() } else { Vec::new() };
            news.push(New {
                id,
                why,
                t,
                tm,
                u: px,
                ray: [ray0, ph.kb[c].unproj(&(px + V2::new(PHD, 0.0))), ph.kb[c].unproj(&(px + V2::new(0.0, PHD)))],
                rh: x.r * w.rc[c],
                ph: x.p + x.r * w.tc[c],
                dh,
                vh: vn.unwrap(),
            });
        }
    }
    let ph = &mut e.ph;
    let mut nf = [0i64; 3];
    for nw in news {
        let q = ph.pp.get_mut(&nw.id).unwrap();
        q.t = nw.t;
        q.tm = nw.tm;
        q.u = nw.u;
        q.ray = nw.ray;
        q.rh = nw.rh;
        q.ph = nw.ph;
        q.dh = nw.dh;
        q.vh = nw.vh;
        q.tf = fid;
        q.nr += 1;
        nf[nw.why as usize - 1] += 1;
    }
    for k in 0..3 {
        ph.rn.n[k] += nf[k];
    }
    if ph.rn.log > 0 && fid % ph.rn.log == 0 {
        eprintln!(
            "PHRENEW frame {}: aligned in the template's camera {}, renewed {} (sharper {} old {} warped {}); so far {} {} {}",
            fid,
            now.len(),
            nf[0] + nf[1] + nf[2],
            nf[0],
            nf[1],
            nf[2],
            ph.rn.n[0],
            ph.rn.n[1],
            ph.rn.n[2]
        );
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    fn opts() -> Renew {
        Renew { on: true, z: 0.9, min: 5, sm: 1.0, age: 0, warp: 0.0, log: 0, ..Default::default() }
    }

    #[test]
    fn reason_sharper() {
        let r = opts();
        // clearly sharper, aligned well, old enough
        assert_eq!(r.reason(5, 0.95, 1.0, 2.5, None), 1);
        // exactly by the margin
        assert_eq!(r.reason(5, 0.95, 1.5, 2.5, None), 1);
        // not by the margin
        assert_eq!(r.reason(5, 0.95, 1.6, 2.5, None), 0);
        // too young, correlation too low, smear unknown
        assert_eq!(r.reason(4, 0.95, 0.5, 2.5, None), 0);
        assert_eq!(r.reason(5, 0.89, 0.5, 2.5, None), 0);
        assert_eq!(r.reason(5, Real::NAN, 0.5, 2.5, None), 0);
        assert_eq!(r.reason(5, 0.95, Real::NAN, 2.5, None), 0);
        assert_eq!(r.reason(5, 0.95, 0.5, Real::NAN, None), 0);
        // PHRENEWSM=0: reason (a) off
        let r0 = Renew { sm: 0.0, ..opts() };
        assert_eq!(r0.reason(50, 0.95, 0.1, 5.0, None), 0);
    }

    #[test]
    fn reason_old_and_warped() {
        let r = Renew { age: 10, warp: 1.3, ..opts() };
        // old, not more smeared
        assert_eq!(r.reason(10, 0.95, 2.0, 2.0, None), 2);
        assert_eq!(r.reason(9, 0.95, 2.0, 2.0, None), 0);
        // old but more smeared now
        assert_eq!(r.reason(30, 0.95, 2.1, 2.0, None), 0);
        // warped (either singular value), not more smeared
        assert_eq!(r.reason(6, 0.95, 1.0, 1.2, Some((0.7, 1.0))), 3);
        assert_eq!(r.reason(6, 0.95, 1.0, 1.2, Some((1.0, 1.35))), 3);
        assert_eq!(r.reason(6, 0.95, 1.0, 1.2, Some((0.8, 1.25))), 0);
        assert_eq!(r.reason(6, 0.95, 1.3, 1.2, Some((0.5, 2.0))), 0);
        // the sharper reason first
        assert_eq!(r.reason(30, 0.95, 0.1, 1.2, Some((0.5, 2.0))), 1);
    }

    #[test]
    fn singular_values_of_2x2() {
        let cases = [M2::new(1.0, 0.0, 0.0, 1.0), M2::new(1.2, 0.3, -0.4, 0.8), M2::new(0.0, 2.0, -0.5, 0.0), M2::new(-1.1, 0.2, 0.7, 1.9), M2::new(1.0, 1.0, 1.0, 1.0)];
        for a in cases.iter() {
            let (s0, s1) = sv2(a);
            let sv = a.svd(false, false).singular_values;
            let (e0, e1) = (sv[0].min(sv[1]), sv[0].max(sv[1]));
            assert!((s0 - e0).abs() < 1e-5 && (s1 - e1).abs() < 1e-5, "{:?}: {} {} against {} {}", a, s0, s1, e0, e1);
        }
        // a pure rotation by any angle and a uniform scale
        let th: Real = 0.7;
        let (s0, s1) = sv2(&(1.5 * M2::new(th.cos(), -th.sin(), th.sin(), th.cos())));
        assert!((s0 - 1.5).abs() < 1e-5 && (s1 - 1.5).abs() < 1e-5);
    }
}
