//! The observation-time path of the general rig: every camera of the rig, the Aria RGB camera (RGB=1, camera 2)
//! among them, through one time model; rig.rs configures it.
//!
//! Time of an observation. The image of camera c that goes with the filter frame `fid` is stamped `dt_c[fid]` seconds
//! after the frame's stamp (data: 0 for a camera triggered with the frames; for a stream of its own the stamps of its
//! records, `CAM<c>_RECORDS`). What row y of the image (height H) shows is taken at
//!
//! ```text
//! t = stamp_c - offset_c + (y / H - 1/2) x readout_c  (+ the parasitic-light term, pls.rs, global shutter)
//! ```
//!
//! i.e. at  frame stamp + tau,  tau = dt_c[fid] - offset_c + rf x readout_c,  rf = y / H - 1/2 (`Ob::rf`; the row term
//! only for a rolling shutter). Sign convention t_true = stamp - offset (report/exposure.md 15.1). `offset_c` and
//! `readout_c` are constants (factory / configured) or states (`CAL` tokens `oc<c>`, `ro<c>`; the tokens `tc`, `ro`
//! of RGB=1 are camera 2; values in `CalVals::rs[c]`).
//!
//! The body at frame stamp + tau: ONE table per frame of the body's motion around its stamp, from the inertial samples
//! (rs.rs `RsTab`, the idea of VI-BA's `RollingShutterData`) over the UNION of the cameras' windows (`frame_tab`),
//! with the frame's current biases (and IMU matrices when they are states); cached for the frames of the window and
//! rebuilt before every solve and every slide (`Brk::rs_refresh`) and when a frame joins; built with the same
//! function where a consumer needs it at another state (the front end's prediction, pls.rs's diagnostics).
//!
//! How an observation's time enters is configured per camera (`CAM<c>_TIME`, rig.rs `TimeMode`):
//!   stamp  at the frame's stamp (no time model)
//!   shift  the 'rigid' small-window form: the measurement is shifted by the displacement over tau (pls.rs: the
//!          parasitic-light model and a plain rolling shutter of a few ms), refreshed before every solve / slide,
//!          no columns on the velocity or the time states
//!   pose   the residual AT THE MOVED POSE (below), with exact Jacobians on pose, extrinsics and the time states
//!   full   pose + the columns on the frame's velocity (what a window of tens of ms needs)
//!
//! Moved pose (pose / full): the model of `obs_res_at` with, for this one observation,
//!     position of the frame   p + v tau + g tau^2 / 2 (+ R Pm(tau) through the camera position below)
//!     camera rotation         Rm Rc
//!     camera position         Pm + Rm tc                       (body)
//! Jacobians: the standard ones with these values (exact: Rm and Pm do not depend on the pose), and
//!     velocity          tau x (the position columns)                                  (full only)
//!     tau               Pi Rc' (-w x y - rho v_b),  y = Rc q + rho tc: the image velocity; time offset: minus it;
//!                       readout: rf times it
//!     camera position   -rho Pi Rc' (the standard column times Rm)
//!     camera rotation   Pi [q]x (unchanged: Rm Rc Exp(theta))
//! Not in the Jacobians: the gyroscope bias through Rm (tau x the attitude column) and the accelerometer bias through
//! Pm (tau^2 / 2); both are in the residual through the rebuilt table (the unit test `bias_terms_are_small` bounds them).
//!
//! Window: per camera [min, max] of tau (`CAM<c>_WIN`; auto: the stream's stamp offsets widened by |readout| / 2 +
//! |offset| + 5 ms, VI-BA's rule; shift cameras: [-PLSHALFB, PLSHALF]). An observation whose tau is outside its
//! camera's window is refused when it joins its frame (`join`, counted); a state that moves a tau out of the window
//! makes that residual unusable (None, counted) instead of extrapolating the table. Inside the window, where the
//! recording has no samples (its ends) the table holds the end sample: counted (`beyond`).
use crate::Real;
use crate::brk::Brk;
use crate::cam::Kb;
use crate::config::env;
use crate::fmt::g6;
use crate::mat::*;
use crate::nav::*;
use crate::points::{Data, Ob, ObsJac, Pt, Win, GL, JC, JF, JH};
use crate::rig::{CamCfg, Rig, TimeMode, MAXCAM};
use crate::rs::RsTab;
use std::collections::HashMap;
use std::sync::atomic::{AtomicI64, Ordering};

/// `Ob::rf` of an observation that is taken at its frame's stamp (or shifted, pls.rs)
pub const NORS: Real = Real::NAN;

/// the time model of one camera
#[derive(Clone, Debug)]
pub struct CamT {
    /// pose | full: its observations are evaluated at the moved pose (`Ob::rf` set when they join)
    pub on: bool,
    pub mode: TimeMode,
    /// 2: the row term; 1: one time per image (rows ignored); 0: the image taken at the frame's stamp
    pub model: i32,
    pub rolling: bool,
    /// the columns on the frame's velocity (full)
    pub jv: bool,
    /// the chart of a point first seen by the camera: its attitude at the row time
    pub chart: bool,
    /// per frame id: stamp of the camera's image minus the frame's stamp (s; NaN: the frame has no image). Empty: the
    /// camera is triggered with the frames (0 for every frame)
    pub dt: Vec<f64>,
    /// per frame id: index of that image in the stream (-1: none), its exposure (s) and gain
    pub idx: Vec<i32>,
    pub te: Vec<f64>,
    pub gain: Vec<f64>,
    /// reference values of [time offset, readout time] (s): what the states start from (their prior means)
    pub ref_v: [Real; 2],
    /// dense columns of the two (-1: a constant)
    pub col: [i32; 2],
    /// image size at full resolution, radius of the image circle (px)
    pub wh: [Real; 2],
    pub radius: Real,
    /// the factory model at full resolution: fx fy cx cy k0..k5 p0 p1 s0..s3 (Aria Fisheye624; the K line)
    pub kprm: Vec<f64>,
    /// the pixel model at full resolution (the row of an observation that arrives without one); the B line of a
    /// Kannala-Brandt camera (fx fy cx cy k0..k3)
    pub kb: Option<Kb>,
    pub kbprm: Vec<f64>,
    /// (rig.rs) its role in the front end, its image stream and the stream's records file
    pub fe: crate::rig::FeRole,
    pub stream: String,
    pub records: Option<String>,
    /// window of tau (s)
    pub win: [f64; 2],
    /// label of its log lines
    pub name: String,
    /// statistics: observations given a row time, sum / smallest / largest tau (s); refused when joining
    pub n_obs: i64,
    pub tau_sum: f64,
    pub tau_min: f64,
    pub tau_max: f64,
    pub refused: i64,
    /// (DIAG; RGBDIAG) residuals of its observations of the newest frame by their motion blur b (exposure x
    /// image speed from the estimator's Jacobian on tau, px of the image as used): per class of b (`DIAG_B`) the
    /// number, the sum of b, the sums of squares of the unweighted residual (px) and of the weighted one (units of the
    /// noise), the sum of the weight's factor against the plain weight. `blur_px`: pixels of the image as used per
    /// unit of the estimator's image coordinates (SIGPX x its focal length / that of camera 0); `w_plain`: the plain
    /// weight of an observation (PHW x its weight factor). Set by the front end (photo/mod.rs).
    pub diag: bool,
    pub blur_px: Real,
    pub w_plain: Real,
    pub dg_n: [i64; 7],
    pub dg_b: [f64; 7],
    pub dg_u: [f64; 7],
    pub dg_w: [f64; 7],
    pub dg_q: [f64; 7],
    /// (CAM<k>_BLURF, BLURP, BLURLOG; RGBBLURF ..) the frame gate's threshold (px of the image as used; 0: off), the
    /// point gate's (photo/track.rs; 0: off), the per-frame log; per frame id with a record that passed TEMAX (empty:
    /// all three off): image stamp (s), exposure (s), predicted rotational smear (px of the image as used, and mrad;
    /// NaN: not predicted), dropped by the frame gate (1) or not (0); NaN entries: no such record
    pub blurf: f64,
    pub blurp: f64,
    /// (BLURTE, s) the exposure at or under which the point gate lets every point pass (0: none)
    pub blurte: f64,
    pub blurlog: Option<String>,
    pub blr: Vec<[f64; 5]>,
}
/// (DIAG) upper bounds of the blur classes of the residual statistics (px of the image as used)
pub const DIAG_B: [Real; 7] = [0.5, 1.0, 2.0, 4.0, 8.0, 16.0, Real::INFINITY];
impl Default for CamT {
    fn default() -> Self {
        CamT {
            on: false,
            mode: TimeMode::Stamp,
            model: 2,
            rolling: false,
            jv: true,
            chart: true,
            dt: Vec::new(),
            idx: Vec::new(),
            te: Vec::new(),
            gain: Vec::new(),
            ref_v: [0.0, 5e-3],
            col: [-1; 2],
            wh: [1408.0, 1408.0],
            radius: 707.5,
            kprm: Vec::new(),
            kb: None,
            kbprm: Vec::new(),
            fe: crate::rig::FeRole::None,
            stream: String::new(),
            records: None,
            win: [0.0, 0.0],
            name: String::new(),
            n_obs: 0,
            tau_sum: 0.0,
            tau_min: f64::INFINITY,
            tau_max: f64::NEG_INFINITY,
            refused: 0,
            diag: false,
            blur_px: 0.0,
            w_plain: 0.0,
            dg_n: [0; 7],
            dg_b: [0.0; 7],
            dg_u: [0.0; 7],
            dg_w: [0.0; 7],
            dg_q: [0.0; 7],
            blurf: 0.0,
            blurp: 0.0,
            blurte: 0.0,
            blurlog: None,
            blr: Vec::new(),
        }
    }
}

pub struct Timing {
    /// some camera is evaluated at the moved pose (pose | full)
    pub on: bool,
    /// some camera has the columns on the velocity (the frames' velocity is a local column: 9 per frame)
    pub jv_any: bool,
    /// cameras of the rig, and their time models (MAXCAM entries; those behind `n` stay off)
    pub n: usize,
    pub c: Vec<CamT>,
    /// the inertial samples around each frame (by frame id) over the union of the windows: those that end at its
    /// stamp, those that start there; the union (s before, after)
    pub seg_b: Vec<Vec<Imu>>,
    pub seg_a: Vec<Vec<Imu>>,
    pub half_b: f64,
    pub half_a: f64,
    /// (pls.rs) the grid of the means over an interval is made up to this time (0: none)
    pub grid: Real,
    /// the body's motion around the stamp of each frame in use (by frame id), at its current biases
    pub tab: HashMap<i32, RsTab>,
    /// residuals the newest frame ends with, of points in the solve, in units of the noise of an observation of
    /// weight 1 (residual / weight): number and sum of squares per camera
    pub res_n: [i64; MAXCAM],
    pub res_ss: [f64; MAXCAM],
    /// identifiers from here on are points of the front end (0: all)
    pub id0: i32,
    /// residuals refused because a state moved their time out of the window; evaluations beyond the samples
    pub left: AtomicI64,
    pub beyond: AtomicI64,
}
impl Default for Timing {
    fn default() -> Self {
        Timing {
            on: false,
            jv_any: false,
            n: 2,
            c: vec![CamT::default(); MAXCAM],
            seg_b: Vec::new(),
            seg_a: Vec::new(),
            half_b: 0.0,
            half_a: 0.0,
            grid: 0.0,
            tab: HashMap::new(),
            res_n: [0; MAXCAM],
            res_ss: [0.0; MAXCAM],
            id0: 0,
            left: AtomicI64::new(0),
            beyond: AtomicI64::new(0),
        }
    }
}

/// the moved pose of one observation (see the head of the file)
#[derive(Clone, Copy, Debug)]
pub struct RsEff {
    /// time against the frame's stamp
    pub tau: Real,
    /// position of the frame moved in the world: p + v tau + g tau^2 / 2
    pub p: V3,
    /// camera rotation and position in the body: Rm Rc, Pm + Rm tc
    pub rc: M3,
    pub tc: V3,
    pub rm: M3,
    /// body rate at tau, and velocity at tau, both in the axes of the moved body
    pub w: V3,
    pub vb: V3,
}

impl Timing {
    /// is `o` an observation evaluated at the moved pose
    #[inline]
    pub fn is(&self, o: &Ob) -> bool {
        self.on && !o.rf.is_nan() && self.c[o.cam].on
    }
    /// does frame `fid` have an image of camera c
    #[inline]
    pub fn has(&self, c: usize, fid: i32) -> bool {
        let d = &self.c[c].dt;
        fid >= 0 && (d.is_empty() || ((fid as usize) < d.len() && d[fid as usize].is_finite()))
    }
    /// stamp of camera c's image minus the frame's stamp (call when `has`)
    #[inline]
    pub fn dt_of(&self, c: usize, fid: i32) -> f64 {
        let d = &self.c[c].dt;
        if d.is_empty() {
            0.0
        } else {
            d[fid as usize]
        }
    }
    /// does frame `fid` have an image of a camera evaluated at the moved pose
    #[inline]
    pub fn has_any(&self, fid: i32) -> bool {
        (0..self.n).any(|c| self.c[c].on && self.has(c, fid))
    }
    /// time against the stamp of frame `fid` of what the row fraction `rf` of camera c shows, with the values `v` of
    /// [time offset, readout time]
    #[inline]
    pub fn tau(&self, c: usize, v: &[Real; 2], fid: i32, rf: Real) -> Real {
        let ct = &self.c[c];
        if ct.model <= 0 || !self.has(c, fid) {
            return 0.0;
        }
        let t = self.dt_of(c, fid) as Real - v[0];
        if ct.model == 1 || !ct.rolling {
            t
        } else {
            t + rf * v[1]
        }
    }
    /// the row fraction of the pixel row y of camera c's full-resolution image
    #[inline]
    pub fn row_frac(&self, c: usize, y: Real) -> Real {
        (y / self.c[c].wh[1] - 0.5).max(-0.5).min(0.5)
    }
    /// is tau inside camera c's window
    #[inline]
    pub fn in_win(&self, c: usize, tau: Real) -> bool {
        let w = &self.c[c].win;
        tau as f64 >= w[0] && tau as f64 <= w[1]
    }
    /// the samples around each frame's stamp from the packets of the tracks file (imu[i]: frame i - 1 to frame i)
    /// over [-half_b, half_a]; both may reach into other packets
    pub fn segments(&mut self, imu: &[Vec<Imu>]) {
        let n = imu.len();
        self.seg_b = Vec::with_capacity(n);
        self.seg_a = Vec::with_capacity(n);
        for i in 0..n {
            let mut b: Vec<Imu> = Vec::new();
            let mut t = 0.0f64;
            let mut j = i;
            'back: loop {
                for im in imu[j].iter().rev() {
                    if t >= self.half_b {
                        break 'back;
                    }
                    b.push(*im);
                    t += im.dt;
                }
                if j == 0 || imu[j].is_empty() {
                    break;
                }
                j -= 1;
            }
            b.reverse();
            self.seg_b.push(b);
            let mut a = Vec::new();
            let mut t = 0.0f64;
            let mut j = i + 1;
            'fwd: while j < n {
                for im in &imu[j] {
                    if t >= self.half_a {
                        break 'fwd;
                    }
                    a.push(*im);
                    t += im.dt;
                }
                j += 1;
            }
            self.seg_a.push(a);
        }
    }
}

impl Win {
    /// THE motion table of frame `fid` at the state x (its biases; the IMU matrices if they are states; velocity and
    /// gravity in its axes), from the samples of the union of the windows; the grid of means up to `Timing::grid`
    /// (pls.rs). Every consumer of a frame's motion uses this function.
    pub fn frame_tab(&self, fid: i32, x: &Nav) -> RsTab {
        let r = &self.tm;
        let i3 = M3::identity();
        let (mg, ma) = if self.x.comp_on() { (i3 + self.x.v.dg, i3 + self.x.v.da) } else { (i3, i3) };
        let (bg, ba) = (x.bg, x.ba);
        let none: Vec<Imu> = Vec::new();
        let (b, a) = if fid >= 0 && (fid as usize) < r.seg_b.len() { (&r.seg_b[fid as usize], &r.seg_a[fid as usize]) } else { (&none, &none) };
        let rt = x.r.transpose();
        RsTab::build(b, a, |im| (mg * im.w - bg, ma * im.a - ba), rt * x.v, rt * self.g.grav, r.grid, 0.25e-3)
    }
    /// (the name with RGB=1) the table of a frame
    #[inline]
    pub fn rs_tab(&self, fid: i32, x: &Nav) -> RsTab {
        self.frame_tab(fid, x)
    }
    /// the moved pose of observation o (of a pose / full camera) of a frame at state x; `tc`: the camera positions in
    /// the body. None: its time is outside its camera's window (counted). Without a table for the frame the body is
    /// taken as moving at constant velocity without turning (should not happen: `rs_refresh`).
    #[inline]
    pub fn rs_eff(&self, x: &Nav, o: &Ob, tc: &[V3; MAXCAM]) -> Option<RsEff> {
        let tau = self.tm.tau(o.cam, &self.x.v.rs[o.cam], o.fid, o.rf);
        if !self.tm.in_win(o.cam, tau) {
            self.tm.left.fetch_add(1, Ordering::Relaxed);
            return None;
        }
        let (rm, vm, pm, w) = match self.tm.tab.get(&o.fid) {
            Some(t) => {
                if t.t.len() >= 2 && (tau < t.t[0] || tau > t.t[t.t.len() - 1]) {
                    self.tm.beyond.fetch_add(1, Ordering::Relaxed);
                }
                t.eval(tau)
            }
            None => (M3::identity(), V3::zeros(), V3::zeros(), V3::zeros()),
        };
        let vw = x.v + self.g.grav * tau;
        Some(RsEff {
            tau,
            p: x.p + x.v * tau + self.g.grav * (0.5 * tau * tau),
            rc: rm * self.rc[o.cam],
            tc: pm + rm * tc[o.cam],
            rm,
            w,
            vb: rm.transpose() * (x.r.transpose() * vw + vm),
        })
    }
    /// `obs_res_at` for an observation at the moved pose: the residual, and its Jacobians (the standard ones of
    /// `ObsJac`, and `rs`, `jv`, `jt`, `jtc`).
    #[allow(clippy::too_many_arguments)]
    pub fn obs_res_rs(&self, x: &Nav, o: &Ob, p: &Pt, f: &V3, xh: Option<&Nav>, tc: &[V3; MAXCAM], want: u8, jac: Option<&mut ObsJac>) -> Option<V2> {
        let e = self.rs_eff(x, o, tc)?;
        let m = V3::new(f[0], f[1], 1.0);
        let ca = match xh {
            Some(h) => h.p + h.r * tc[p.hcam],
            None => p.ca,
        };
        let body = (p.moved || self.cfg.body_chart || p.bc) && xh.is_some();
        let rw = if body { xh.unwrap().r * p.ra } else { p.ra };
        let xrt = x.r.transpose();
        let b = xrt * (rw * m + f[2] * (ca - e.p)); // rho x (the point in the axes of the frame's body, from the moved position)
        let rct = e.rc.transpose();
        let q = rct * (b - f[2] * e.tc);
        if !(q.z > 1e-4 * q.norm()) {
            return None;
        }
        let jac = match jac {
            Some(j) if want != 0 => j,
            _ => return Some(o.wres(self.cam.project(&q, None) - o.z)),
        };
        let mut pi = M23::zeros();
        let r = o.wres(self.cam.project(&q, Some(&mut pi)) - o.z);
        o.wjac(&mut pi);
        jac.rs = true;
        if want & JF != 0 {
            let mut d = M3::zeros();
            d.set_column(0, &(rct * (xrt * rw.column(0))));
            d.set_column(1, &(rct * (xrt * rw.column(1))));
            d.set_column(2, &(rct * (xrt * (ca - e.p)) - rct * e.tc));
            jac.jf = pi * d;
        }
        // on the frame: position, attitude; velocity; the time of the observation; the camera's position in the body
        let jp: M23 = -f[2] * pi * rct * xrt;
        jac.jx.fixed_view_mut::<2, 3>(0, 0).copy_from(&jp);
        jac.jx.fixed_view_mut::<2, 3>(0, 3).copy_from(&(pi * rct * skew(&b)));
        jac.jv = if self.tm.c[o.cam].jv { jp * e.tau } else { M23::zeros() };
        let rcn = self.rc[o.cam].transpose();
        let y = self.rc[o.cam] * q + f[2] * tc[o.cam];
        jac.jt = pi * (rcn * (-e.w.cross(&y) - f[2] * e.vb));
        jac.jtc = -f[2] * pi * rcn;
        if want & JC != 0 {
            jac.jc = pi * skew(&q);
        }
        if want & JH != 0 {
            if let Some(h) = xh {
                jac.jh.fixed_view_mut::<2, 3>(0, 0).copy_from(&(f[2] * pi * rct * xrt));
                let lever = if body { p.ra * m + f[2] * tc[p.hcam] } else { f[2] * tc[p.hcam] };
                jac.jh.fixed_view_mut::<2, 3>(0, 3).copy_from(&(-pi * rct * xrt * h.r * skew(&lever)));
            } else {
                jac.jh = M26::zeros();
            }
        }
        debug_assert!(want & GL == 0, "the moved-pose observations are not supported with lifted points");
        Some(r)
    }
    /// the columns of an observation at the moved pose on its camera's two time states, as (dense column, the two
    /// rows) for those that are states: time offset -jt, readout time rf jt
    #[inline]
    pub fn rs_time_cols(&self, o: &Ob, jt: &V2) -> [(i32, V2); 2] {
        let ct = &self.tm.c[o.cam];
        let m = ct.model;
        [(if m >= 1 { ct.col[0] } else { -1 }, -jt), (if m >= 2 && ct.rolling { ct.col[1] } else { -1 }, jt * o.rf)]
    }
    /// An observation `o` of a pose / full camera joins frame `fid`: its row fraction if it has none (from its pixel:
    /// the row of a rolling shutter; 0 for a global one), and the window. false: refused (outside its camera's
    /// window; counted by the caller).
    pub fn tm_join(&self, o: &mut Ob, fid: i32) -> bool {
        let ct = &self.tm.c[o.cam];
        if !ct.on {
            return true;
        }
        if o.rf.is_nan() {
            o.rf = 0.0;
            if ct.rolling {
                if let Some(kb) = ct.kb.as_ref() {
                    let (px, ok) = kb.proj(&self.cam.unproject(&o.z));
                    if ok {
                        o.rf = self.tm.row_frac(o.cam, px.y);
                    }
                }
            }
        }
        self.tm.in_win(o.cam, self.tm.tau(o.cam, &self.x.v.rs[o.cam], fid, o.rf))
    }
}

impl Brk {
    /// The motion tables of the frames of the window at their current states; those of frames that left are dropped.
    /// Before every solve and every slide, and when a frame joins.
    pub fn rs_refresh(&mut self) {
        if !self.w.tm.on {
            return;
        }
        let mut tabs: HashMap<i32, RsTab> = HashMap::with_capacity(self.w.fr.len() + 1);
        for f in &self.w.fr {
            if self.w.tm.has_any(f.id) {
                tabs.insert(f.id, self.w.frame_tab(f.id, &f.x));
            }
        }
        self.w.tm.tab = tabs;
    }
    /// statistics of the observations of the newest frame (after its solve)
    pub fn rs_count(&mut self) {
        if !self.w.tm.on {
            return;
        }
        let w = &self.w;
        let n = w.tm.n;
        let (mut cn, mut s, mut lo, mut hi) = ([0i64; MAXCAM], [0.0f64; MAXCAM], [f64::INFINITY; MAXCAM], [f64::NEG_INFINITY; MAXCAM]);
        let (mut rn, mut rss) = ([0i64; MAXCAM], [0.0f64; MAXCAM]);
        let mut dg = [([0i64; 7], [0.0f64; 7], [0.0f64; 7], [0.0f64; 7], [0.0f64; 7]); MAXCAM];
        if let Some(h) = w.fr.back() {
            for o in &h.obs {
                // (the residuals of the photometric observations, per camera)
                if o.id >= w.tm.id0 && o.cam < n && o.w > 0.0 {
                    // (PHW2: the residuals over w here are project(q) - z: the observation without its matrix)
                    let o = &o.no_m();
                    if let Some(p) = self.pt.get(&o.id) {
                        if p.act && (w.cfg.prob == 0 || p.adm) {
                            if let Some(r) = w.obs_r(&h.x, o, p, &p.f) {
                                rn[o.cam] += 1;
                                rss[o.cam] += f64::from((r / o.w).norm_squared());
                            }
                            // (DIAG) by the blur the estimator's model gives the observation
                            let ct = &w.tm.c[o.cam];
                            if ct.diag && w.tm.is(o) {
                                let mut jac = ObsJac::zeros();
                                let te = ct.te.get(o.fid as usize).copied().unwrap_or(f64::NAN) as Real;
                                if let (Some(r), true) = (w.obs_res(&h.x, o, p, &p.f, false, crate::points::JX, Some(&mut jac)), te > 0.0) {
                                    let b = te * jac.jt.norm() / o.w * ct.blur_px;
                                    let k = DIAG_B.iter().position(|ub| b < *ub).unwrap_or(6);
                                    let d = &mut dg[o.cam];
                                    d.0[k] += 1;
                                    d.1[k] += f64::from(b);
                                    d.2[k] += f64::from((r / o.w * ct.blur_px).norm_squared());
                                    d.3[k] += f64::from(r.norm_squared());
                                    d.4[k] += f64::from(o.w / ct.w_plain.max(1e-9));
                                }
                            }
                        }
                    }
                }
                if w.tm.is(o) {
                    let c = o.cam;
                    let t = f64::from(w.tm.tau(c, &w.x.v.rs[c], o.fid, o.rf));
                    cn[c] += 1;
                    s[c] += t;
                    lo[c] = lo[c].min(t);
                    hi[c] = hi[c].max(t);
                }
            }
        }
        let r = &mut self.w.tm;
        for c in 0..n {
            r.res_n[c] += rn[c];
            r.res_ss[c] += rss[c];
            let ct = &mut r.c[c];
            ct.n_obs += cn[c];
            ct.tau_sum += s[c];
            ct.tau_min = ct.tau_min.min(lo[c]);
            ct.tau_max = ct.tau_max.max(hi[c]);
            for k in 0..7 {
                ct.dg_n[k] += dg[c].0[k];
                ct.dg_b[k] += dg[c].1[k];
                ct.dg_u[k] += dg[c].2[k];
                ct.dg_w[k] += dg[c].3[k];
                ct.dg_q[k] += dg[c].4[k];
            }
        }
    }
    /// the final log lines
    pub fn rs_done(&self) {
        let r = &self.w.tm;
        if !r.on {
            return;
        }
        let n = r.n;
        for c in 0..n {
            let ct = &r.c[c];
            if !ct.on {
                continue;
            }
            let v = &self.w.x.v.rs[c];
            eprintln!(
                "{}: observations with a row time {}; tau mean {} ms, {} .. {} ms; time offset {} ms (reference {}), readout time {} ms (reference {})",
                ct.name,
                ct.n_obs,
                g6((1e3 * ct.tau_sum / ct.n_obs.max(1) as f64) as Real),
                g6((1e3 * ct.tau_min) as Real),
                g6((1e3 * ct.tau_max) as Real),
                g6(1e3 * v[0]),
                g6(1e3 * ct.ref_v[0]),
                g6(1e3 * v[1]),
                g6(1e3 * ct.ref_v[1])
            );
        }
        let (left, beyond, refused) = (r.left.load(Ordering::Relaxed), r.beyond.load(Ordering::Relaxed), (0..n).map(|c| r.c[c].refused).sum::<i64>());
        if left + beyond + refused > 0 {
            eprintln!(
                "TIMING: observations refused when joining (time outside the camera's window) {}; residuals refused (a state moved the time out of the window) {}; evaluations beyond the inertial samples (the end sample held) {}",
                refused, left, beyond
            );
        }
        if self.w.cfg.chk && (0..n).any(|c| self.w.x.cal_rs[c].iter().any(|k| *k >= 0)) {
            eprintln!(
                "RGB CHK: columns of the normal equations of the camera calibration states (the time states among them) against central differences of the gradient (relative): worst {}",
                g6(self.st.sys_chk[0] as Real)
            );
        }
        let rms = |c: usize| g6((r.res_ss[c] / (2 * r.res_n[c].max(1)) as f64).sqrt() as Real);
        let mut s = String::new();
        for c in 0..n {
            s += &format!("{}{} {} ({})", if c > 0 { ", " } else { "" }, if c < 2 { format!("camera {}", c) } else { r.c[c].name.clone() }, rms(c), r.res_n[c]);
        }
        let lab = (2..n).find(|c| r.c[*c].on).map_or("TIMING".to_string(), |c| r.c[c].name.clone());
        eprintln!("{}: residuals the frames end with (front-end points in the solve; per coordinate, in units of the noise of weight 1): {}", lab, s);
        for c in 0..n {
            let ct = &r.c[c];
            if !ct.on || !ct.diag {
                continue;
            }
            // (DIAG) per class of blur: number, mean blur (px), rms of the unweighted residual per coordinate (px of
            // the image as used), rms of the weighted residual (units of the noise), mean factor of the weight
            let mut s = String::new();
            let mut lo = 0.0 as Real;
            for k in 0..7 {
                let nk = ct.dg_n[k].max(1) as f64;
                s += &format!(
                    " | b {}-{} px: n {} b {} res {} px, {} noise, wfac {}",
                    g6(lo),
                    g6(DIAG_B[k]),
                    ct.dg_n[k],
                    g6((ct.dg_b[k] / nk) as Real),
                    g6((ct.dg_u[k] / (2.0 * nk)).sqrt() as Real),
                    g6((ct.dg_w[k] / (2.0 * nk)).sqrt() as Real),
                    g6((ct.dg_q[k] / nk) as Real)
                );
                lo = DIAG_B[k];
            }
            eprintln!("{} DIAG: residuals of the {} observations of the newest frames by motion blur{}", ct.name, ct.name, s);
        }
        let w = &self.w;
        for c in 0..n {
            if !r.c[c].on {
                continue;
            }
            let name = &r.c[c].name;
            eprintln!(
                "{}: extrinsics against the calibration: rotation (mrad) {} position (mm) {}",
                name,
                crate::fmt::row((1e3 * w.cal_delta(c)).as_slice(), 6),
                crate::fmt::row((1e3 * (w.tc[c] - w.tc0[c])).as_slice(), 6)
            );
            if c == 0 {
                continue;
            }
            // (against camera 0: what does not depend on the frame of the inertial unit)
            let (ra, rb) = (w.rc0[0].transpose() * w.rc0[c], w.rc[0].transpose() * w.rc[c]);
            let (ta, tb) = (w.rc0[0].transpose() * (w.tc0[c] - w.tc0[0]), w.rc[0].transpose() * (w.tc[c] - w.tc[0]));
            eprintln!(
                "{}: against the left SLAM camera, estimate against the calibration: rotation (mrad, axes of the {} camera) {} position (mm, axes of the left SLAM camera) {}",
                name,
                name,
                crate::fmt::row((1e3 * crate::nav::log_r(&(ra.transpose() * rb))).as_slice(), 6),
                crate::fmt::row((1e3 * (tb - ta)).as_slice(), 6)
            );
        }
    }
}

/// (BLURP) why `RsView::blur` gives no blur: the point does not project; no exposure, or the interval is outside the
/// motion table
pub const BLUR_NOPROJ: u8 = 2;
pub const BLUR_NOTAB: u8 = 3;

/// (front end) what the alignment in the image of a timed camera needs of the frame it works on: the body's motion
/// around the stamp, the velocity and gravity in the body's axes at the stamp, the time of a row
#[derive(Clone, Debug)]
pub struct RsView {
    pub tab: RsTab,
    pub vb: V3,
    pub gb: V3,
    /// time against the frame's stamp of the centre row, and per unit of row fraction
    pub t0: Real,
    pub t1: Real,
    /// the full-resolution row of row y of the image as used is y * sc + off; image height at full resolution
    pub sc: Real,
    pub off: Real,
    pub h: Real,
    /// (BLURP) the image's exposure (s; NaN: not known)
    pub te: Real,
}
impl RsView {
    /// (BLURP) does the motion table hold [ta, tb] (times against the frame's stamp; outside it `RsTab::eval` holds the
    /// end sample)
    #[inline]
    pub fn covers(&self, ta: Real, tb: Real) -> bool {
        let t = &self.tab.t;
        t.len() >= 2 && ta >= t[0] && tb <= t[t.len() - 1]
    }
    /// (BLURP) the predicted motion blur of a point (pixels of the image as used): `proj` its pixel for a state of the
    /// frame; the row time tau of where it is predicted (two rounds, as the front end's `rs_nav`), then the motion of
    /// its projection from the state at tau - te/2 to the one at tau + te/2. Err: not predicted, `BLUR_NOPROJ` the point
    /// does not project (at one of the four states), `BLUR_NOTAB` no exposure or the interval outside the motion table.
    pub fn blur(&self, x: &Nav, proj: impl Fn(&Nav) -> Option<V2>) -> Result<Real, u8> {
        let h = 0.5 * self.te;
        if !(h > 0.0) {
            return Err(BLUR_NOTAB);
        }
        let mut tau = self.t0;
        for _ in 0..2 {
            tau = self.tau(proj(&self.nav(x, tau)).ok_or(BLUR_NOPROJ)?.y);
        }
        if !self.covers(tau - h, tau + h) {
            return Err(BLUR_NOTAB);
        }
        let a = proj(&self.nav(x, tau - h)).ok_or(BLUR_NOPROJ)?;
        let b = proj(&self.nav(x, tau + h)).ok_or(BLUR_NOPROJ)?;
        Ok((b - a).norm())
    }
    /// row fraction of row y of the image as used
    #[inline]
    pub fn rf(&self, y: Real) -> Real {
        ((y * self.sc + self.off) / self.h - 0.5).max(-0.5).min(0.5)
    }
    /// time against the frame's stamp of what row y of the image as used shows
    #[inline]
    pub fn tau(&self, y: Real) -> Real {
        self.t0 + self.rf(y) * self.t1
    }
    /// the body at stamp + d against the body at the stamp: (Rm, u), R(d) = R Rm, p(d) = p + R u
    #[inline]
    pub fn pose(&self, d: Real) -> (M3, V3) {
        let (rm, _, pm, _) = self.tab.eval(d);
        (rm, self.vb * d + self.gb * (0.5 * d * d) + pm)
    }
    /// the state x of the frame d seconds after its stamp
    #[inline]
    pub fn nav(&self, x: &Nav, d: Real) -> Nav {
        let (rm, u) = self.pose(d);
        let mut y = *x;
        y.r = x.r * rm;
        y.p = x.p + x.r * u;
        y
    }
    /// a point of the body frame at stamp + d0 (homogeneous: xb = rho x point) in the body frame at stamp + d1
    #[inline]
    pub fn rel(&self, d0: Real, d1: Real, xb: &V3, rho: Real) -> V3 {
        let (r0, u0) = self.pose(d0);
        let (r1, u1) = self.pose(d1);
        r1.transpose() * (r0 * xb + rho * (u0 - u1))
    }
}
impl Win {
    /// (front end) the view of frame f (new: at its predicted state; or of the window) for the image of the timed
    /// camera c used at 1 / 2^lev of its size; None: the frame has no image, or the camera is not timed
    pub fn rs_view(&self, f: &crate::points::Fr, c: usize, lev: i32) -> Option<RsView> {
        if !self.tm.on || !self.tm.c[c].on || !self.tm.has(c, f.id) {
            return None;
        }
        let tab = match self.tm.tab.get(&f.id) {
            Some(t) => t.clone(),
            None => self.frame_tab(f.id, &f.x),
        };
        let v = &self.x.v.rs[c];
        let t0 = self.tm.tau(c, v, f.id, 0.0);
        let sc = (2.0 as Real).powi(lev);
        let rt = f.x.r.transpose();
        let te = self.tm.c[c].te.get(f.id as usize).copied().unwrap_or(f64::NAN) as Real;
        Some(RsView { tab, vb: rt * f.x.v, gb: rt * self.g.grav, t0, t1: self.tm.tau(c, v, f.id, 1.0) - t0, sc, off: 0.5 * (sc - 1.0), h: self.tm.c[c].wh[1], te })
    }
}

/// numbers of the line of `txt` that starts with `key`
pub fn key_line(txt: &str, key: &str) -> Vec<f64> {
    for ln in txt.lines() {
        let mut it = ln.split_ascii_whitespace();
        if it.next() == Some(key) {
            return it.filter_map(|t| t.parse::<f64>().ok()).collect();
        }
    }
    Vec::new()
}

/// the pixel model of a K line (Aria Fisheye624 at full size)
pub fn kb_of_k(k: &[f64]) -> Kb {
    let mut kf = Kb { fx: k[0] as Real, fy: k[1] as Real, cx: k[2] as Real, cy: k[3] as Real, aria: true, ..Default::default() };
    for i in 0..6 {
        kf.ak[i] = k[4 + i] as Real;
    }
    kf.ap = [k[10] as Real, k[11] as Real];
    for i in 0..4 {
        kf.as_[i] = k[12 + i] as Real;
    }
    kf
}

/// the pixel model of camera k >= 2 at full size from its calibration file (K or B line), and the weight factor of
/// its observations in the front end (CAM<k>_W x focal length of the image as used / that of camera 0; with RGB=1:
/// RGBW, RGBLEV): what the replay of an observation log needs (io.rs)
pub fn replay_model(rig: &Rig, k: usize, fx0: Real) -> Option<(Kb, Real)> {
    let c = rig.cams.get(k)?;
    let txt = cal_file(c)?;
    let (kp, kbl) = (key_line(&txt, "K"), key_line(&txt, "B"));
    let kb = if kp.len() == 16 {
        kb_of_k(&kp)
    } else if kbl.len() == 8 {
        Kb { fx: kbl[0] as Real, fy: kbl[1] as Real, cx: kbl[2] as Real, cy: kbl[3] as Real, k: [kbl[4] as Real, kbl[5] as Real, kbl[6] as Real, kbl[7] as Real], ..Default::default() }
    } else {
        return None;
    };
    let leg = c.legacy_rgb;
    let ge = |key: &str, lk: &str, d: Real| crate::rig::cam_num(k, key, if leg { env(lk, d) } else { d });
    let lev = (ge("LEV", "RGBLEV", 1.0) as i32).clamp(0, 3);
    let w = ge("W", "RGBW", 1.0) * kb.fx / (2.0 as Real).powi(lev) / fx0.max(1e-9);
    Some((kb, w))
}

/// the calibration file of a camera (`CAM<k>_CAL` other than phcal:..), in the format of RGBCAL:
///   K fx fy cx cy k0..k5 p0 p1 s0..s3     the factory model at full resolution (Aria Fisheye624)
///   E r00 r01 .. r22 tx ty tz             camera to body (the IMU): rotation row by row, position (m)
///   S width height radius                 image size and radius of the image circle (px)
///   T offset readout                      factory time offset and readout time (s; 0 0: not in the calibration)
fn cal_file(c: &CamCfg) -> Option<String> {
    if c.cal.is_empty() || c.cal.starts_with("phcal:") {
        return None;
    }
    side_text(&c.cal, true, c)
}

/// The text of a camera's calibration file (`cal`) or records file (`!cal`): the file `spec` names, or with
/// `spec` = `vrs:rgb` (rig.rs `VRS_RGB`) the same text made from the recording PHVRS (feature vrs; srif_vrs::rgb:
/// the factory calibration JSON and the records of camera-rgb, byte for byte what out/jobs/rg_cal.py / rg_meta.py
/// wrote). Made once per run (cached); None: not readable (the message is printed).
pub fn side_text(spec: &str, cal: bool, c: &CamCfg) -> Option<String> {
    if spec != crate::rig::VRS_RGB {
        return std::fs::read_to_string(spec).ok();
    }
    static CACHE: std::sync::Mutex<Vec<(bool, String)>> = std::sync::Mutex::new(Vec::new());
    if let Some((_, t)) = CACHE.lock().unwrap().iter().find(|(k, _)| *k == cal) {
        return Some(t.clone());
    }
    let what = if c.legacy_rgb { if cal { "RGBCAL" } else { "RGBCSV" } } else if cal { "calibration" } else { "records" };
    let v = match crate::config::env_str("PHVRS") {
        Some(v) => v,
        None => {
            eprintln!("{}: {} from the recording: PHVRS not set", c.name, what);
            return None;
        }
    };
    #[cfg(feature = "vrs")]
    {
        let t = srif_vrs::Recording::open(&v).and_then(|r| {
            let seq = std::path::Path::new(&v).file_stem().map_or(String::new(), |s| s.to_string_lossy().into_owned());
            if cal {
                srif_vrs::rgb::rgb_cal(&r, &seq)
            } else {
                srif_vrs::rgb::rgb_csv(&r)
            }
        });
        match t {
            Ok(t) => {
                if c.legacy_rgb {
                    eprintln!("RGB: {} not set: made from {}", what, v);
                } else {
                    eprintln!("{}: {} made from {}", c.name, what, v);
                }
                CACHE.lock().unwrap().push((cal, t.clone()));
                Some(t)
            }
            Err(e) => {
                eprintln!("{}: {} from {}: {}", c.name, what, v, e);
                None
            }
        }
    }
    #[cfg(not(feature = "vrs"))]
    {
        eprintln!("{}: {} from {}: built without the feature vrs", c.name, what, v);
        None
    }
}

/// (recordings, before the estimator is made) the extrinsics of the cameras whose calibration file has an E line
/// into the data (cameras 0 and 1 have theirs from the tracks file).
pub fn pre_setup(d: &mut Data, rig: &Rig) -> Result<(), i32> {
    for (k, c) in rig.cams.iter().enumerate().skip(2) {
        if c.cal.starts_with("phcal:") {
            continue;
        }
        if c.cal.is_empty() {
            eprintln!("{}: CAM{}_CAL (calibration of camera {}{}) not set", c.name, k, k, if c.legacy_rgb { ": RGBCAL" } else { "" });
            return Err(1);
        }
        let txt = match side_text(&c.cal, true, c) {
            Some(t) => t,
            None => {
                eprintln!("{}: cannot read {}", c.name, c.cal);
                return Err(1);
            }
        };
        let e = key_line(&txt, "E");
        if e.len() != 12 || key_line(&txt, "K").len() != 16 {
            eprintln!("{}: {} does not hold the lines K (16 numbers) and E (12 numbers)", c.name, c.cal);
            return Err(1);
        }
        for i in 0..3 {
            for j in 0..3 {
                d.rc[k][(i, j)] = e[3 * i + j] as Real;
            }
            d.tc[k][i] = e[9 + i] as Real;
        }
    }
    Ok(())
}

/// the records of a stream: (time s, exposure, gain), by time
fn read_records(path: &str, c: &CamCfg) -> Option<Vec<(f64, f64, f64)>> {
    let csv = side_text(path, false, c)?;
    let mut rec: Vec<(f64, f64, f64)> = Vec::new();
    for ln in csv.lines() {
        if ln.starts_with('#') || ln.is_empty() {
            continue;
        }
        let v: Vec<f64> = ln.split(',').take(3).filter_map(|x| x.trim().parse::<f64>().ok()).collect();
        if v.len() == 3 {
            rec.push((v[0] * 1e-9, v[1], v[2]));
        } else if v.len() == 1 {
            rec.push((v[0] * 1e-9, f64::NAN, f64::NAN));
        }
    }
    Some(rec)
}

/// (BLURF, BLURP) the body's rotation angle (rad) from ta to tb (s against the stamp of frame i, ta < tb) from the
/// gyroscope samples of the packets (imu[i]: frame i - 1 to frame i; a sample's rate held over its interval, as
/// `RsTab`), no bias removed (below 0.01 rad/s: 0.15 mrad over 14 ms). Only samples up to tb are read (causal).
/// None: the samples do not cover [ta, tb] (the ends of the recording).
pub fn gyro_angle(imu: &[Vec<Imu>], i: usize, ta: f64, tb: f64) -> Option<f64> {
    if i >= imu.len() || !(tb > ta) {
        return None;
    }
    // the pieces of the samples inside [ta, tb] (length, rate), in time order
    let mut seg: Vec<(f64, V3)> = Vec::new();
    if ta < 0.0 {
        let (mut t, mut j, mut done) = (0.0f64, i, false);
        'back: loop {
            for im in imu[j].iter().rev() {
                let t0 = t - im.dt;
                let (a, b) = (t0.max(ta), t.min(tb));
                if b > a {
                    seg.push((b - a, im.w));
                }
                t = t0;
                if t <= ta {
                    done = true;
                    break 'back;
                }
            }
            if j == 0 {
                break;
            }
            j -= 1;
        }
        if !done {
            return None;
        }
        seg.reverse();
    }
    if tb > 0.0 {
        let (mut t, mut done) = (0.0f64, false);
        'fwd: for pk in &imu[i + 1..] {
            for im in pk {
                let t1 = t + im.dt;
                let (a, b) = (t.max(ta), t1.min(tb));
                if b > a {
                    seg.push((b - a, im.w));
                }
                t = t1;
                if t >= tb {
                    done = true;
                    break 'fwd;
                }
            }
        }
        if !done {
            return None;
        }
    }
    let mut r = M3::identity();
    for (l, w) in &seg {
        r *= exp_r(&(w * (*l as Real)));
    }
    Some(f64::from(log_r(&r).norm()))
}

/// (BLURF) the predicted rotational smear (rad) of an image stamped `dt` after frame i's stamp, exposed `te` s: the
/// largest body rotation over the exposure [t - te/2, t + te/2] of the top, centre and bottom rows, t = dt - offset +
/// rf x readout (rf -1/2, 0, 1/2; `rows` false: the centre's time for all) the middle of the row's exposure; `v`:
/// [time offset, readout time]. NaN: no exposure, or the samples do not cover an interval.
pub fn rec_smear(imu: &[Vec<Imu>], i: usize, dt: f64, te: f64, v: &[Real; 2], rows: bool) -> f64 {
    if !(te > 0.0) {
        return f64::NAN;
    }
    let mut m = 0.0f64;
    for rf in [-0.5, 0.0, 0.5] {
        let t = dt - f64::from(v[0]) + if rows { rf * f64::from(v[1]) } else { 0.0 };
        match gyro_angle(imu, i, t - 0.5 * te, t + 0.5 * te) {
            Some(a) => m = m.max(a),
            None => return f64::NAN,
        }
    }
    m
}

/// (BLURF, BLURP) the q-quantile of the sorted values v (nearest rank; NaN: none)
pub fn blur_pct<T: Copy + Into<f64>>(v: &[T], q: f64) -> f64 {
    if v.is_empty() {
        return f64::NAN;
    }
    let k = ((q * v.len() as f64).ceil() as usize).clamp(1, v.len()) - 1;
    v[k].into()
}

/// (recordings) the time models of the rig's cameras (call before `cal::setup`: their states). `kb01`: the pixel
/// models of cameras 0 and 1 (PHCAL), if readable.
pub fn setup(e: &mut Brk, d: &Data, stamp: &[f64], rig: &Rig, kb01: Option<[Kb; 2]>) -> Result<(), i32> {
    let n = rig.n;
    if n > 3 && crate::gpu::on() {
        eprintln!("RIG: more than three cameras are not with GPU=1 (the device kernels hold three)");
        return Err(1);
    }
    e.w.tm.n = n;
    let mut on = false;
    for (k, c) in rig.cams.iter().enumerate() {
        let ct = &mut e.w.tm.c[k];
        ct.mode = c.time;
        ct.rolling = c.rolling;
        ct.name = c.name.clone();
        ct.model = c.tmodel;
        ct.jv = c.time == TimeMode::Full;
        ct.chart = c.chart;
        if k < 2 {
            if let Some(kb) = kb01.as_ref() {
                ct.kb = Some(kb[k]);
            }
        }
    }
    // the shift cameras (pls.rs): the window of its integration
    let pls_win = [-1e-3 * f64::from(env("PLSHALFB", 6.0)), 1e-3 * f64::from(env("PLSHALF", 20.0))];
    let (mut ub, mut ua) = (0.0f64, 0.0f64);
    for (k, c) in rig.cams.iter().enumerate() {
        if c.time == TimeMode::Shift {
            let w = c.win.unwrap_or(pls_win);
            e.w.tm.c[k].win = w;
            ub = ub.max(-w[0]);
            ua = ua.max(w[1]);
            continue;
        }
        let moved = c.time.moved();
        if moved && e.w.cfg.lift {
            eprintln!("{}: the moved-pose observations are not with lifted points", c.name);
            return Err(1);
        }
        if moved && crate::gpu::on() {
            eprintln!("{}: the moved-pose observations are not with GPU=1", c.name);
            return Err(1);
        }
        if (k >= 2 || moved) && crate::gpu::on() && c.fe == crate::rig::FeRole::Aux {
            eprintln!("{}: an auxiliary camera of the front end is not with GPU=1", c.name);
            return Err(1);
        }
        // the calibration file of a camera 2 ..: its pixel model (K: Aria Fisheye624 at full size; B: Kannala-Brandt
        // fx fy cx cy k0..k3), image size and circle (S), factory time offset and readout (T)
        let txt = cal_file(c).unwrap_or_default();
        let (kp, kbl, s, t) = (key_line(&txt, "K"), key_line(&txt, "B"), key_line(&txt, "S"), key_line(&txt, "T"));
        let blur_on = c.blurf > 0.0 || c.blurp > 0.0 || c.blurlog.is_some();
        if blur_on && crate::gpu::on() {
            eprintln!("{}: the motion-blur gates and their log (CAM{}_BLURF, BLURP, BLURLOG; RGBBLURF ..) are not with GPU=1", c.name, k);
            return Err(1);
        }
        if (c.blurf > 0.0 || c.blurp > 0.0) && c.records.is_none() {
            eprintln!("{}: the motion-blur gates (CAM{}_BLURF, BLURP; RGBBLURF ..) need the exposures of the stream's records (CAM{}_RECORDS)", c.name, k, k);
            return Err(1);
        }
        if c.blurp > 0.0 && !(moved && c.fe == crate::rig::FeRole::Aux) {
            eprintln!("{}: the point gate (CAM{}_BLURP; RGBBLURP) is for an auxiliary camera of the front end with a time model (CAM{}_FE=aux, CAM{}_TIME=pose or full)", c.name, k, k, k);
            return Err(1);
        }
        let ct = &mut e.w.tm.c[k];
        ct.on = moved;
        ct.fe = c.fe;
        ct.diag = c.diag;
        ct.blurf = c.blurf;
        ct.blurp = c.blurp;
        ct.blurte = c.blurte;
        ct.blurlog = c.blurlog.clone();
        ct.stream = c.stream.clone();
        ct.records = c.records.clone();
        if kp.len() == 16 {
            ct.kb = Some(kb_of_k(&kp));
            ct.kprm = kp;
        } else if kbl.len() == 8 {
            ct.kb = Some(Kb { fx: kbl[0] as Real, fy: kbl[1] as Real, cx: kbl[2] as Real, cy: kbl[3] as Real, k: [kbl[4] as Real, kbl[5] as Real, kbl[6] as Real, kbl[7] as Real], ..Default::default() });
            ct.kbprm = kbl;
        }
        if s.len() >= 3 {
            ct.wh = [s[0] as Real, s[1] as Real];
            ct.radius = s[2] as Real;
        } else if s.len() == 2 {
            ct.wh = [s[0] as Real, s[1] as Real];
            ct.radius = 0.5 * ct.wh[0].max(ct.wh[1]);
        } else if k < 2 {
            ct.wh = [640.0, 480.0];
        }
        if let Some(h) = crate::rig::cam_str(k, "HEIGHT") {
            ct.wh[1] = crate::fmt::atof(&h) as Real;
        }
        // (the factory values in ms, as RGB=1 took them: the same numbers)
        let (td_f, ro_f) = if t.len() >= 2 { (1e3 * t[0], 1e3 * t[1]) } else { (0.0, 0.0) };
        ct.ref_v = [c.offset.unwrap_or(1e-3 * td_f as Real), c.readout.unwrap_or(1e-3 * if ro_f != 0.0 { ro_f as Real } else { 5.0 })];
        e.w.x.v.rs[k] = ct.ref_v;
        // the image of each frame: the latest record not later than the frame's stamp + lead, later than the
        // previous frame's stamp + lead (STEP: only every STEP-th record); a camera without records is triggered
        // with the frames
        let (mut lo, mut hi, mut found) = (0.0f64, 0.0f64, stamp.len());
        if c.legacy_rgb && c.records.is_none() {
            eprintln!("RGB: RGBCSV (the records of the RGB stream) not set or not readable");
            return Err(1);
        }
        if let Some(path) = c.records.as_ref() {
            let rec = match read_records(path, c) {
                Some(r) => r,
                None => {
                    eprintln!("{}: the records of the stream ({}) not readable", c.name, path);
                    return Err(1);
                }
            };
            let lead = c.lead;
            let nf = stamp.len();
            ct.dt = vec![f64::NAN; nf];
            ct.idx = vec![-1; nf];
            ct.te = vec![f64::NAN; nf];
            ct.gain = vec![f64::NAN; nf];
            let mut j = 0usize;
            lo = f64::INFINITY;
            hi = f64::NEG_INFINITY;
            found = 0;
            // (TEMAX; RGBTEMAX) a record exposed longer than temax goes with no frame
            let temax = c.temax;
            let mut n_long = 0usize;
            // (BLURF, BLURP, BLURLOG; RGBBLURF ..) the predicted rotational smear of each record that passes TEMAX
            // (`rec_smear`), px of the image as used (focal length / 2^LEV); BLURF: a longer one goes with no frame
            let f_used = match ct.kb.as_ref() {
                Some(kb) => f64::from(kb.fx) / f64::from((2.0 as Real).powi((crate::rig::cam_num(k, "LEV", if c.legacy_rgb { env("RGBLEV", 1.0) } else { 1.0 }) as i32).clamp(0, 3))),
                None => f64::NAN,
            };
            let (mut sm, mut n_blur): (Vec<[f64; 2]>, usize) = (Vec::new(), 0);
            if blur_on {
                ct.blr = vec![[f64::NAN; 5]; nf];
            }
            for i in 0..nf {
                let prev = if i > 0 { stamp[i - 1] } else { stamp[0] - 0.2 };
                while j + 1 < rec.len() && rec[j + 1].0 <= stamp[i] + lead {
                    j += 1;
                }
                if !rec.is_empty() && rec[j].0 <= stamp[i] + lead && rec[j].0 > prev + lead && (c.step == 1 || j as i64 % c.step == 0) && temax > 0.0 && rec[j].1 > temax {
                    n_long += 1;
                } else if !rec.is_empty() && rec[j].0 <= stamp[i] + lead && rec[j].0 > prev + lead && (c.step == 1 || j as i64 % c.step == 0) {
                    if blur_on {
                        let a = rec_smear(&d.imu, i, rec[j].0 - stamp[i], rec[j].1, &ct.ref_v, ct.rolling && ct.model >= 2);
                        let gated = c.blurf > 0.0 && a * f_used > c.blurf;
                        ct.blr[i] = [rec[j].0, rec[j].1, a * f_used, 1e3 * a, gated as i32 as f64];
                        sm.push([a * f_used, 1e3 * a]);
                        if gated {
                            n_blur += 1;
                            continue;
                        }
                    }
                    ct.dt[i] = rec[j].0 - stamp[i];
                    ct.idx[i] = j as i32;
                    ct.te[i] = rec[j].1;
                    ct.gain[i] = rec[j].2;
                    lo = lo.min(ct.dt[i]);
                    hi = hi.max(ct.dt[i]);
                    found += 1;
                }
            }
            if temax > 0.0 {
                if c.legacy_rgb {
                    eprintln!("RGB: RGBTEMAX {} ms: {} images with a longer exposure not used", g6((1e3 * temax) as Real), n_long);
                } else {
                    eprintln!("{}: CAM{}_TEMAX {} ms: {} images with a longer exposure not used", c.name, k, g6((1e3 * temax) as Real), n_long);
                }
            }
            if blur_on {
                // (BLURF) the threshold, the images above it of those considered (that passed TEMAX), percentiles of the
                // predicted smear over them
                let key = if c.legacy_rgb { "RGBBLURF".to_string() } else { format!("CAM{}_BLURF", k) };
                let n_nan = sm.iter().filter(|s| !s[0].is_finite()).count();
                let pcs = |m: usize| -> String {
                    let mut v: Vec<f64> = sm.iter().map(|s| s[m]).filter(|x| x.is_finite()).collect();
                    v.sort_by(|a, b| a.partial_cmp(b).unwrap());
                    [5.0, 10.0, 20.0, 30.0, 50.0, 80.0].iter().map(|q| g6(blur_pct(&v, q * 0.01) as Real)).collect::<Vec<String>>().join(" ")
                };
                eprintln!(
                    "{}: {} {} px{}: {} of {} images (those that passed TEMAX) with a longer predicted rotational smear not used; smear over the exposure (largest of the top, centre and bottom rows; focal length of the image as used {} px; not predicted {}) percentiles 5/10/20/30/50/80: {} px, {} mrad",
                    c.name,
                    key,
                    g6(c.blurf as Real),
                    if c.blurf > 0.0 { "" } else { " (off)" },
                    n_blur,
                    sm.len(),
                    g6(f_used as Real),
                    n_nan,
                    pcs(0),
                    pcs(1)
                );
            }
            if found == 0 {
                eprintln!("{}: no image of the stream goes with a frame", c.name);
                if !(temax > 0.0 || c.blurf > 0.0) {
                    return Err(1);
                }
                // (every image too long, a night recording: the camera stays configured, its calibration states
                // keep their priors, but it has no observation: the run is the run without it)
                lo = 0.0;
                hi = 0.0;
            }
        }
        if !moved {
            continue;
        }
        on = true;
        // the window: every row time of every image, with the offset at up to 5 ms from its value (VI-BA's rule)
        let half = 0.5 * f64::from(ct.ref_v[1].abs()) * (ct.rolling as i32 as f64) + f64::from(ct.ref_v[0].abs()) + 5e-3;
        let half = if c.legacy_rgb { 0.5 * f64::from(ct.ref_v[1].abs()) + f64::from(ct.ref_v[0].abs()) + 5e-3 } else { half };
        // (BLURP; RGBBLURP) the point gate evaluates the body at a row's time +- half the exposure: half the longest
        // exposure used more
        let half = if c.blurp > 0.0 { half + 0.5 * ct.te.iter().copied().filter(|t| t.is_finite()).fold(0.0, f64::max) } else { half };
        let hb = if c.legacy_rgb { f64::from(env("RGBHALFB", (1e3 * ((-lo).max(0.0) + half)) as Real)) * 1e-3 } else { (-lo).max(0.0) + half };
        let ha = if c.legacy_rgb { f64::from(env("RGBHALF", (1e3 * (hi.max(0.0) + half)) as Real)) * 1e-3 } else { hi.max(0.0) + half };
        ct.win = c.win.unwrap_or([-hb, ha]);
        ub = ub.max(-ct.win[0]);
        ua = ua.max(ct.win[1]);
        if c.step > 1 {
            if c.legacy_rgb {
                eprintln!("RGB: RGBSTEP {}: only the images whose index in the stream is a multiple of {} are used", c.step, c.step);
            } else {
                eprintln!("{}: CAM{}_STEP {}: only the images whose index in the stream is a multiple of {} are used", c.name, k, c.step, c.step);
            }
        }
        eprintln!(
            "{}: {} of {} frames have an image; image stamp - frame stamp {} .. {} ms; time offset {} ms, readout time {} ms, model {}, velocity columns {}; motion tables -{} .. {} ms",
            c.name,
            found,
            stamp.len(),
            g6((1e3 * lo) as Real),
            g6((1e3 * hi) as Real),
            g6(1e3 * ct.ref_v[0]),
            g6(1e3 * ct.ref_v[1]),
            ct.model,
            ct.jv as i32,
            g6((1e3 * -ct.win[0]) as Real),
            g6((1e3 * ct.win[1]) as Real)
        );
    }
    let tm = &mut e.w.tm;
    tm.on = on;
    tm.jv_any = (0..n).any(|k| tm.c[k].on && tm.c[k].jv);
    if ub > 0.0 || ua > 0.0 {
        tm.half_b = ub;
        tm.half_a = ua;
        tm.segments(&d.imu);
    }
    Ok(())
}

/// (simulation) the time models of the simulated cameras. Camera k is triggered with the frames, its image stamped
/// SIMCAM<k>_DT ms after the frame (SIMRGB=1: SIMRGBDT for camera 2); the filter starts from CAM<k>_OFFSET /
/// CAM<k>_READOUT (RGB=1: RGBTD, RGBRO; defaults 0 and 5 ms); the truth: SIMCAM<k>_TD, SIMCAM<k>_RO (sim.rs).
pub fn setup_sim(e: &mut Brk, d: &Data, nfr: usize, rig: &Rig) -> Result<(), i32> {
    let n = rig.n;
    if n > 3 && crate::gpu::on() {
        eprintln!("RIG: more than three cameras are not with GPU=1 (the device kernels hold three)");
        return Err(1);
    }
    e.w.tm.n = n;
    let mut on = false;
    let (mut ub, mut ua) = (0.0f64, 0.0f64);
    for (k, c) in rig.cams.iter().enumerate() {
        let ct = &mut e.w.tm.c[k];
        ct.mode = c.time;
        ct.rolling = c.rolling;
        ct.name = c.name.clone();
        ct.model = c.tmodel;
        ct.jv = c.time == TimeMode::Full;
        ct.chart = c.chart;
        if c.time == TimeMode::Shift {
            eprintln!("SIM: camera {}: CAM{}_TIME=shift is the parasitic-light model of recordings (pls.rs), not simulated", k, k);
            return Err(1);
        }
        if !c.time.moved() {
            continue;
        }
        if e.w.cfg.lift {
            eprintln!("SIM: the moved-pose observations are not with lifted points");
            return Err(1);
        }
        on = true;
        ct.on = true;
        // (the simulation's image: rows along the second coordinate, height 2.5 units of the normalized image)
        ct.ref_v = [c.offset.unwrap_or(1e-3 * 0.0), c.readout.unwrap_or(1e-3 * 5.0)];
        e.w.x.v.rs[k] = ct.ref_v;
        let dt = 1e-3 * f64::from(if c.legacy_rgb { env("SIMRGBDT", 0.0) } else { env(&format!("SIMCAM{}_DT", k), 0.0) });
        ct.dt = vec![dt; nfr];
        ct.idx = (0..nfr as i32).collect();
        ct.te = vec![f64::NAN; nfr];
        ct.gain = vec![f64::NAN; nfr];
        let half = 0.5 * f64::from(ct.ref_v[1].abs()).max(5e-3) + f64::from(ct.ref_v[0].abs()) + 15e-3;
        ct.win = c.win.unwrap_or([-((-dt).max(0.0) + half), dt.max(0.0) + half]);
        ub = ub.max(-ct.win[0]);
        ua = ua.max(ct.win[1]);
        if c.legacy_rgb {
            eprintln!("SIMRGB: camera 2 is a rolling-shutter camera: image stamp - frame stamp {} ms; the filter starts from time offset {} ms, readout time {} ms; model {}, velocity columns {}", g6((1e3 * dt) as Real), g6(1e3 * ct.ref_v[0]), g6(1e3 * ct.ref_v[1]), ct.model, ct.jv as i32);
        } else {
            eprintln!(
                "SIM: camera {} ({}): {} shutter, image stamp - frame stamp {} ms; the filter starts from time offset {} ms{}; time {}, window {} .. {} ms",
                k,
                c.name,
                if c.rolling { "rolling" } else { "global" },
                g6((1e3 * dt) as Real),
                g6(1e3 * ct.ref_v[0]),
                if c.rolling { format!(", readout time {} ms", g6(1e3 * ct.ref_v[1])) } else { String::new() },
                c.time.name(),
                g6((1e3 * ct.win[0]) as Real),
                g6((1e3 * ct.win[1]) as Real)
            );
        }
    }
    let tm = &mut e.w.tm;
    tm.on = on;
    tm.jv_any = (0..n).any(|k| tm.c[k].on && tm.c[k].jv);
    if on {
        tm.half_b = ub;
        tm.half_a = ua;
        tm.segments(&d.imu);
    }
    Ok(())
}

/// (simulation) the row fraction of an observation z of the simulation's camera: its image rows run along the
/// second coordinate, the image height is 2.5 units of the normalized image
#[inline]
pub fn sim_row_frac(z: &V2, sigma: Real) -> Real {
    (z.y * sigma / 300.0 / 2.5).max(-0.5).min(0.5)
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::config::Config;
    use crate::points::{Fr, JX};

    fn rnd(s: &mut u64) -> Real {
        *s = s.wrapping_mul(6364136223846793005).wrapping_add(1442695040888963407);
        ((*s >> 11) as Real) / ((1u64 << 53) as Real) - 0.5
    }
    /// a window with one frame (id 7), 60 ms of samples before and 30 ms after its stamp from a smooth motion (rate
    /// up to 2 rad/s, changing), and camera `cam` timed: its image stamped `dt` after the frame (NaN: a camera
    /// triggered with the frames), rolling or global, `jv` the velocity columns
    fn window(s: &mut u64, kb: bool, dt: f64, cam: usize, rolling: bool) -> Win {
        let mut v3 = |sc: Real| V3::new(sc * rnd(s), sc * rnd(s), sc * rnd(s));
        let mut cfg = Config::defaults();
        cfg.host = true;
        let mut w = Win::new(&Data::default(), cfg, Inertial::new(9.81));
        w.cam.kb = kb;
        w.cam.sigma = 0.3;
        for c in 0..MAXCAM {
            w.rc[c] = exp_r(&v3(0.3));
            w.tc[c] = v3(0.1);
        }
        let mut f = Fr { id: 7, ..Default::default() };
        f.x.r = exp_r(&v3(0.4));
        f.x.p = v3(0.3);
        f.x.v = v3(3.0);
        f.x.bg = v3(0.01);
        f.x.ba = v3(0.1);
        f.lin = f.x;
        let (w0, w1, a0, a1) = (v3(4.0), v3(60.0), v3(6.0) + V3::new(0.0, 0.0, 9.0), v3(40.0));
        let smp = |n: usize, t0: f64| -> Vec<Imu> { (0..n).map(|k| { let t = (t0 + (k as f64 + 0.5) * 1e-3) as Real; Imu { w: w0 + w1 * t, a: a0 + a1 * t, dt: 1e-3 } }).collect() };
        let r = &mut w.tm;
        r.on = true;
        r.n = MAXCAM;
        let ct = &mut r.c[cam];
        ct.on = true;
        ct.rolling = rolling;
        ct.jv = true;
        ct.mode = TimeMode::Full;
        if dt.is_finite() {
            ct.dt = vec![f64::NAN; 8];
            ct.dt[7] = dt;
        }
        ct.win = [-0.06, 0.03];
        ct.ref_v = [0.3e-3, 5e-3];
        r.seg_b = vec![Vec::new(); 8];
        r.seg_a = vec![Vec::new(); 8];
        r.seg_b[7] = smp(60, -60e-3);
        r.seg_a[7] = smp(30, 0.0);
        w.x.v.rs[cam] = [0.7e-3, 4.6e-3];
        let tab = w.frame_tab(7, &f.x);
        w.tm.tab.insert(7, tab);
        w.fr.push_back(f);
        w
    }
    /// The model is the standard observation model at the pose the table gives: an observation that is exact for the
    /// moved body (R Rm, p + v tau + g tau^2 / 2 + R Pm) with the nominal camera has a zero residual. Cameras 2 and 5,
    /// rolling and global, in and out of phase, triggered with the frame.
    #[test]
    fn residual_is_at_the_moved_pose() {
        let mut s = 5u64;
        for case in 0..12 {
            let cam = if case % 4 < 2 { 2 } else { 5 };
            let dt = [-50.1e-3, 0.4e-3, f64::NAN][case / 4];
            let rolling = case % 2 == 0;
            let w = window(&mut s, case % 3 == 1, dt, cam, rolling);
            let x = w.fr[0].x;
            let mut v3 = |sc: Real| V3::new(sc * rnd(&mut s), sc * rnd(&mut s), sc * rnd(&mut s));
            let rf = 0.9 * v3(1.0).x;
            let tau = w.tm.tau(cam, &w.x.v.rs[cam], 7, rf);
            let (rm, _, pm, _) = w.tm.tab[&7].eval(tau);
            let mut xm = x;
            xm.r = x.r * rm;
            xm.p = x.p + x.v * tau + w.g.grav * (0.5 * tau * tau) + x.r * pm;
            // a world point in front of the moved camera
            let qd = v3(1.0);
            let qc = V3::new(0.3 * qd.x, 0.3 * qd.y, 1.0) * (2.0 + qd.z);
            let pw = xm.p + xm.r * (w.tc[cam] + w.rc[cam] * qc);
            let z = w.cam.project(&qc, None);
            let mut p = Pt { ra: exp_r(&v3(0.2)), ca: xm.p + v3(0.5), ..Default::default() };
            p.hi = -1;
            let u = p.ra.transpose() * (pw - p.ca);
            let f = V3::new(u.x / u.z, u.y / u.z, 1.0 / u.z);
            let o = Ob { id: 0, cam, z, w: 1.3, gi: crate::calx::NOGZ, pi: crate::pls::NOPLS, rf, fid: 7, wm: None };
            let r = w.obs_res(&x, &o, &p, &f, false, 0, None).expect("in front");
            assert!(r.norm() < crate::tol(1e-9), "case {}: residual {} at tau {}", case, r.norm(), tau);
            // the global shutter: the row does not matter
            if !rolling {
                assert_eq!(tau, w.tm.tau(cam, &w.x.v.rs[cam], 7, -rf));
            }
            let o0 = Ob { rf: NORS, ..o };
            let r0 = w.obs_res(&x, &o0, &p, &f, false, 0, None).map_or(1e9, |r| r.norm());
            if tau.abs() > 1e-3 {
                assert!(r0 > 1e-2, "case {}: {}", case, r0);
            }
        }
    }
    /// Every column of the general observation against central differences: point, position, attitude, velocity,
    /// host, time offset, readout, camera rotation and position; rolling and global, in and out of phase, triggered
    /// with the frame, at the two ends of the window (the table held fixed, as in a solve). And the window: outside
    /// it the residual is refused.
    #[test]
    fn general_jacobians() {
        let mut s = 21u64;
        for case in 0..24 {
            let cam = [2usize, 3, 6][case % 3];
            let rolling = case % 2 == 0;
            let dt = [-50.1e-3, 0.4e-3, f64::NAN][(case / 2) % 3];
            let mut w = window(&mut s, case % 5 == 1, dt, cam, rolling);
            let mut v3 = |sc: Real| V3::new(sc * rnd(&mut s), sc * rnd(&mut s), sc * rnd(&mut s));
            let mut fh = Fr { id: 3, ..Default::default() };
            fh.x.r = exp_r(&v3(0.4));
            fh.x.p = v3(0.3);
            fh.lin = fh.x;
            w.fr.push_front(fh);
            let hosted = case / 6 % 2 == 1;
            let x = w.fr[1].x;
            let xh = w.fr[0].x;
            let p = Pt { ra: exp_r(&v3(0.3)), ca: v3(0.3), hcam: case % 4, hi: if hosted { 0 } else { -1 }, host: 3, ..Default::default() };
            let f = V3::new(0.1, -0.07, 0.35);
            // (cases 12..: a row near an end of the image, the time at an end of the window, which is set around it;
            //  not on a sample boundary of the table, where the rate jumps and a difference quotient straddles it)
            let rf = if case >= 12 { if case % 4 < 2 { -0.4837 } else { 0.4837 } } else { 0.8 * v3(1.0).x };
            // (every third case with a direction weight, PHW2: the residual w M (project - z))
            let wm = if case % 3 == 2 { Some(crate::points::Wm2::new(0.9, 0.35, -0.2, 0.15)) } else { None };
            let o = Ob { id: 0, cam, z: V2::new(3.0, -2.0), w: 1.3, gi: crate::calx::NOGZ, pi: crate::pls::NOPLS, rf, fid: 7, wm };
            w.tm.c[cam].col = [40, 41];
            if case >= 12 {
                let t = w.tm.tau(cam, &w.x.v.rs[cam], 7, rf) as f64;
                w.tm.c[cam].win = if case % 4 < 2 { [t - 1e-5, t + 0.02] } else { [t - 0.02, t + 1e-5] };
            }
            let mut jac = ObsJac::zeros();
            let xho = if hosted { Some(&xh) } else { None };
            let r0 = w.obs_res_at(&x, &o, &p, &f, xho, &w.tc, JF | JX | JC | JH, Some(&mut jac)).expect("in front");
            assert!(jac.rs);
            assert!((r0 - w.obs_res_at(&x, &o, &p, &f, xho, &w.tc, 0, None).unwrap()).norm() < crate::tol(1e-12));
            let h = crate::prec!(1e-6, 4e-3);
            let tol = crate::tol(3e-7);
            let chk = |name: &str, c: usize, an: V2, rp: Option<V2>, rm: Option<V2>| {
                let nu = (rp.unwrap() - rm.unwrap()) / (2.0 * h);
                assert!((an - nu).norm() < tol * (1.0 + nu.norm()), "case {} {} column {}: analytic {} numeric {}", case, name, c, an, nu);
            };
            for c in 0..3 {
                let mut e = V3::zeros();
                e[c] = h;
                chk("point", c, jac.jf.column(c).into_owned(), w.obs_res_at(&x, &o, &p, &(f + e), xho, &w.tc, 0, None), w.obs_res_at(&x, &o, &p, &(f - e), xho, &w.tc, 0, None));
            }
            for c in 0..9 {
                let mut d = [0.0 as Real; 15];
                d[c] = h;
                let xp = boxplus(&x, &d);
                d[c] = -h;
                let xm = boxplus(&x, &d);
                let an: V2 = if c < 6 { jac.jx.column(c).into_owned() } else { jac.jv.column(c - 6).into_owned() };
                chk(if c < 3 { "position" } else if c < 6 { "attitude" } else { "velocity" }, c, an, w.obs_res_at(&xp, &o, &p, &f, xho, &w.tc, 0, None), w.obs_res_at(&xm, &o, &p, &f, xho, &w.tc, 0, None));
            }
            if hosted {
                for c in 0..6 {
                    let mut d = [0.0 as Real; 15];
                    d[c] = h;
                    let hp = boxplus(&xh, &d);
                    d[c] = -h;
                    let hm = boxplus(&xh, &d);
                    chk("host", c, jac.jh.column(c).into_owned(), w.obs_res_at(&x, &o, &p, &f, Some(&hp), &w.tc, 0, None), w.obs_res_at(&x, &o, &p, &f, Some(&hm), &w.tc, 0, None));
                }
            }
            // the measurement (what the intrinsics states act through: Ob::z holds z(K0) + Gz dK, calx.rs): -w I
            // (-w M with a direction weight: the column `Ob::wcol_neg` gives the intrinsics)
            for c in 0..2 {
                let mut e = V2::zeros();
                e[c] = h;
                let (op, om) = (Ob { z: o.z + e, ..o }, Ob { z: o.z - e, ..o });
                let (a0, a1) = if c == 0 { o.wcol_neg(1.0, 0.0) } else { o.wcol_neg(0.0, 1.0) };
                let an = V2::new(a0, a1);
                chk("measurement", c, an, w.obs_res_at(&x, &op, &p, &f, xho, &w.tc, 0, None), w.obs_res_at(&x, &om, &p, &f, xho, &w.tc, 0, None));
            }
            // the two time states (a global shutter has no readout column); at a window end only the side inside
            let tcols = w.rs_time_cols(&o, &jac.jt);
            assert_eq!(tcols[1].0 >= 0, rolling);
            for k in 0..2 {
                if tcols[k].0 < 0 {
                    continue;
                }
                let v0 = w.x.v.rs[cam];
                let hs = if case >= 12 { 1e-6 } else { h };
                let ws = w.tm.c[cam].win;
                w.tm.c[cam].win = [-1.0, 1.0];
                w.x.v.rs[cam][k] = v0[k] + hs;
                let rp = w.obs_res_at(&x, &o, &p, &f, xho, &w.tc, 0, None);
                w.x.v.rs[cam][k] = v0[k] - hs;
                let rm = w.obs_res_at(&x, &o, &p, &f, xho, &w.tc, 0, None);
                w.x.v.rs[cam] = v0;
                w.tm.c[cam].win = ws;
                let nu = (rp.unwrap() - rm.unwrap()) / (2.0 * hs);
                assert!((tcols[k].1 - nu).norm() < crate::tol(1e-5) * (1.0 + nu.norm()), "case {} time state {}: analytic {} numeric {}", case, k, tcols[k].1, nu);
            }
            // the camera's rotation (Rc Exp(theta)) and position
            for c in 0..3 {
                let mut e = V3::zeros();
                e[c] = h;
                let rc0 = w.rc[cam];
                w.rc[cam] = rc0 * exp_r(&e);
                let rp = w.obs_res_at(&x, &o, &p, &f, xho, &w.tc, 0, None);
                w.rc[cam] = rc0 * exp_r(&(-e));
                let rm = w.obs_res_at(&x, &o, &p, &f, xho, &w.tc, 0, None);
                w.rc[cam] = rc0;
                chk("camera rotation", c, jac.jc.column(c).into_owned(), rp, rm);
                if p.hcam != cam || !hosted {
                    let mut tcp = w.tc;
                    tcp[cam] += e;
                    let rp = w.obs_res_at(&x, &o, &p, &f, xho, &tcp, 0, None);
                    tcp[cam] -= 2.0 * e;
                    let rm = w.obs_res_at(&x, &o, &p, &f, xho, &tcp, 0, None);
                    chk("camera position", c, jac.jtc.column(c).into_owned(), rp, rm);
                }
            }
            // the window: a time state that moves tau out of it refuses the residual, counted
            if case >= 12 {
                let v0 = w.x.v.rs[cam];
                let n0 = w.tm.left.load(Ordering::Relaxed);
                // (offset up = tau down: out at the lower end; down: out at the upper end)
                w.x.v.rs[cam][0] = v0[0] + if case % 4 < 2 { 1e-4 } else { -1e-4 };
                assert!(w.obs_res_at(&x, &o, &p, &f, xho, &w.tc, 0, None).is_none(), "case {}: outside the window", case);
                assert_eq!(w.tm.left.load(Ordering::Relaxed), n0 + 1);
                w.x.v.rs[cam] = v0;
                // joining: inside, and refused outside
                let mut oj = Ob { rf: NORS, ..o };
                oj.rf = rf;
                assert!(w.tm_join(&mut oj, 7));
                w.x.v.rs[cam][0] = v0[0] + if case % 4 < 2 { 1e-4 } else { -1e-4 };
                assert!(!w.tm_join(&mut oj, 7));
                w.x.v.rs[cam] = v0;
            }
        }
    }
    /// What the Jacobians leave out: the gyroscope and accelerometer biases of the frame act on the residual through
    /// the table only. Their size at 50 ms: tau x the attitude column.
    #[test]
    fn bias_terms_are_small() {
        let mut s = 33u64;
        let mut w = window(&mut s, true, -50.1e-3, 2, true);
        let x = w.fr[0].x;
        let p = Pt { ra: exp_r(&V3::new(0.1, 0.2, -0.1)), ca: V3::new(0.2, 0.1, -0.3), hi: -1, ..Default::default() };
        let f = V3::new(0.1, -0.07, 0.35);
        let o = Ob { id: 0, cam: 2, z: V2::new(3.0, -2.0), w: 1.0, gi: crate::calx::NOGZ, pi: crate::pls::NOPLS, rf: 0.2, fid: 7, wm: None };
        let mut jac = ObsJac::zeros();
        let r0 = w.obs_res_at(&x, &o, &p, &f, None, &w.tc, JF | JX, Some(&mut jac)).unwrap();
        let tau = w.tm.tau(2, &w.x.v.rs[2], 7, 0.2);
        let mut xb = x;
        xb.bg += V3::new(1e-3, -1e-3, 1e-3);
        let tab = w.frame_tab(7, &xb);
        w.tm.tab.insert(7, tab);
        let r1 = w.obs_res_at(&x, &o, &p, &f, None, &w.tc, 0, None).unwrap();
        let att: M23 = jac.jx.fixed_view::<2, 3>(0, 3).into_owned();
        let bound = 1.5 * att.norm() * tau.abs() * 1.8e-3;
        assert!((r1 - r0).norm() < bound, "{} against {}", (r1 - r0).norm(), bound);
    }
    /// The table over a wider window gives the same numbers where both are defined (the union of the cameras'
    /// windows does not change what a camera with a narrower window computes)
    #[test]
    fn union_window_is_transparent() {
        let imu: Vec<Vec<Imu>> = (0..4).map(|i| (0..100).map(|k| Imu { w: V3::new(0.3 + 0.01 * k as Real, -0.2, 0.1 * i as Real), a: V3::new(0.1, 9.7, 0.2 * k as Real / 100.0), dt: 1e-3 }).collect()).collect();
        let mut a = Timing { half_b: 6e-3, half_a: 20e-3, ..Default::default() };
        a.segments(&imu);
        let mut b = Timing { half_b: 60e-3, half_a: 20e-3, ..Default::default() };
        b.segments(&imu);
        for i in 1..3 {
            let ta = RsTab::build(&a.seg_b[i], &a.seg_a[i], |im| (im.w, im.a), V3::zeros(), V3::zeros(), 0.0, 0.0);
            let tb = RsTab::build(&b.seg_b[i], &b.seg_a[i], |im| (im.w, im.a), V3::zeros(), V3::zeros(), 0.0, 0.0);
            for &tau in &[-5.5e-3, -1e-3, 0.0, 2.5e-3, 19e-3] {
                let (x, y) = (ta.eval(tau), tb.eval(tau));
                assert!(x.0 == y.0 && x.1 == y.1 && x.2 == y.2 && x.3 == y.3, "frame {} tau {}", i, tau);
            }
        }
    }
    /// (BLURF) the rotation angle from the packets: a constant rate w gives |w| (tb - ta), before, across and after
    /// the stamp, over several packets; None where the samples end; the smear of an image is the same for its rows
    #[test]
    fn gyro_angle_constant_rate() {
        let w = V3::new(0.3, -0.4, 1.2);
        let imu: Vec<Vec<Imu>> = (0..4).map(|_| (0..100).map(|_| Imu { w, a: V3::zeros(), dt: 1e-3 }).collect()).collect();
        for &(ta, tb) in &[(-7.25e-3, 6.8e-3), (-150.5e-3, -120.0e-3), (2.0e-3, 16.3e-3), (-0.4e-3, 0.2e-3), (-0.2, 0.09)] {
            let a = gyro_angle(&imu, 2, ta, tb).unwrap();
            let e = f64::from(w.norm()) * (tb - ta);
            assert!((a - e).abs() < f64::from(crate::tol(1e-9)) * e, "{} .. {}: {} against {}", ta, tb, a, e);
        }
        assert!(gyro_angle(&imu, 3, -1e-3, 1e-3).is_none(), "no sample after the last frame");
        assert!(gyro_angle(&imu, 1, -0.25, 0.0).is_none(), "no sample before the first packet");
        let s = rec_smear(&imu, 2, -20e-3, 14e-3, &[-2.5e-3, 5e-3], true);
        assert!((s - f64::from(w.norm()) * 14e-3).abs() < f64::from(crate::tol(1e-9)) * s);
        assert!(rec_smear(&imu, 2, -20e-3, f64::NAN, &[-2.5e-3, 5e-3], true).is_nan());
    }
    /// (BLURP) the point blur of `RsView::blur` against the closed forms, pinhole camera = body, focal length f: a pure
    /// rotation at rate w over the exposure te moves the point at infinity on the axis by 2 f tan(|w| te / 2) ~ f |w|
    /// te; a pure sideways velocity v moves a point at distance d by f v te / d; an exposure beyond the table, a point
    /// that does not project: not predicted
    #[test]
    fn point_blur_closed_forms() {
        let (f, te) = (304.8 as Real, 14e-3 as Real);
        let proj = |p: V3, w: Real| {
            move |x: &Nav| -> Option<V2> {
                let q = x.r.transpose() * (p - w * x.p);
                if q.z > 1e-3 {
                    Some(V2::new(f * q.x / q.z + 200.0, f * q.y / q.z + 150.0))
                } else {
                    None
                }
            }
        };
        let view = |wr: V3, vb: V3| {
            let s: Vec<Imu> = (0..60).map(|_| Imu { w: wr, a: V3::zeros(), dt: 1e-3 }).collect();
            let tab = RsTab::build(&s, &s, |im| (im.w, im.a), vb, V3::zeros(), 0.0, 0.0);
            RsView { tab, vb, gb: V3::zeros(), t0: -12e-3, t1: 5e-3, sc: 2.0, off: 0.5, h: 300.0, te }
        };
        let x = Nav::default();
        // rotation about the vertical axis at 0.5 rad/s
        let rv = view(V3::new(0.0, 0.5, 0.0), V3::zeros());
        let b = rv.blur(&x, proj(V3::new(0.0, 0.0, 1.0), 0.0)).unwrap();
        // (the point stays on the centre row: its row time tau; the angles 0.5 (tau -/+ te/2))
        let tau = rv.tau(150.0);
        let e = f * ((0.5 * (tau + 0.5 * te)).tan() - (0.5 * (tau - 0.5 * te)).tan());
        assert!((b - e).abs() < crate::tol(1e-9) * e, "rotation: {} against {}", b, e);
        assert!((b - f * 0.5 * te).abs() < 1e-3 * b, "rotation: {} against f w te {}", b, f * 0.5 * te);
        // sideways at 1.2 m/s, a point 3 m ahead (and a far point: almost nothing)
        let rv = view(V3::zeros(), V3::new(1.2, 0.0, 0.0));
        let b = rv.blur(&x, proj(V3::new(0.0, 0.0, 3.0), 1.0)).unwrap();
        let e = f * 1.2 * te / 3.0;
        assert!((b - e).abs() < crate::tol(1e-9) * e, "translation: {} against {}", b, e);
        assert!(rv.blur(&x, proj(V3::new(0.0, 0.0, 1.0), 0.0)).unwrap() < crate::tol(1e-9));
        // a point behind the camera does not project
        assert_eq!(rv.blur(&x, proj(V3::new(0.0, 0.0, -3.0), 1.0)), Err(BLUR_NOPROJ));
        // the exposure reaches beyond the 60 ms of samples on either side
        let mut rv = view(V3::new(0.0, 0.5, 0.0), V3::zeros());
        rv.te = 0.13;
        assert_eq!(rv.blur(&x, proj(V3::new(0.0, 0.0, 1.0), 0.0)), Err(BLUR_NOTAB));
    }
}
