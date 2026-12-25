//! Data model of the estimator (observations, frames, points), the window `Win` (frames, calibration, switches:
//! everything the per-point work reads, so that the points can be changed in parallel while it is shared), and the
//! observation model (`obsRes` of brk.cpp) with the point parametrizations.
//!
//!   points   3 parameters: bearing (2) and inverse distance from a frozen world anchor (the camera that saw the
//!            point first, at its estimate of that moment); HOST=1: from the camera of a host frame at its current
//!            estimate; LIFT=1, 2: lifted points hosted in a keyframe (lift.rs).
use crate::Real;
use crate::MAXCAM;
use crate::cam::Camera;
use crate::config::Config;
use crate::mat::*;
use crate::nav::*;
use std::collections::VecDeque;
use std::sync::Arc;

/// observation of point `id` in camera `cam`: z in the whitened ideal image coordinates of `Camera::project`
#[derive(Clone, Copy, Debug)]
pub struct Ob {
    pub id: i32,
    pub cam: usize,
    pub z: V2,
    pub w: Real,
    /// (camera intrinsics as states) index of its entry in `Fr::gz` (calx.rs), `NOGZ`: none
    pub gi: u32,
    /// (PLS, pls.rs) index of its entry in `Fr::pls`, `NOPLS`: none
    pub pi: u32,
    /// (timing.rs) an observation of a camera evaluated at the moved pose (pose / full): the row of its pixel as a
    /// fraction of the image height minus one half (the time against the centre row in units of the readout time; 0
    /// for a global shutter), `NORS` (not a number): an observation taken at the frame's stamp (or shifted, pls.rs);
    /// and the frame it belongs to (set when it joins the frame)
    pub rf: Real,
    pub fid: i32,
    /// (PHW2, photo/align.rs `w2_rel`) the direction weight of an observation made by a patch alignment: the
    /// residual is w M (project(q) - z) and its Jacobians w M J. M = A F A^-1, F the relative square-root information
    /// of the patch (eigenvalues in [0, 1]) in the pixel axes of the alignment, A = dz / dpixel. None: the scalar
    /// weight alone (every observation with PHW2=0; with PHW2=1 corner tracks, matcher observations, the observation
    /// where a template was cut and patches whose two directions are both at the floor)
    pub wm: Option<Wm2>,
}
/// the 2x2 direction weight of an observation (`Ob::wm`)
pub type Wm2 = nalgebra::Matrix2<Real>;
impl Ob {
    /// the weighted residual of a difference d = project(q) - z: w d, or w M d (PHW2)
    #[inline(always)]
    pub fn wres(&self, d: V2) -> V2 {
        match &self.wm {
            None => self.w * d,
            Some(m) => self.w * (m * d),
        }
    }
    /// the Jacobian of the projection weighted as the residual: pi *= w, or pi = w M pi (PHW2)
    #[inline(always)]
    pub fn wjac(&self, pi: &mut M23) {
        match &self.wm {
            None => *pi *= self.w,
            Some(m) => {
                *pi = m * *pi;
                *pi *= self.w;
            }
        }
    }
    /// the column -w g of the residual on a quantity that moves the measurement by g (the intrinsics: Gz), or -w M g
    #[inline(always)]
    pub fn wcol_neg(&self, g0: Real, g1: Real) -> (Real, Real) {
        match &self.wm {
            None => (-self.w * g0, -self.w * g1),
            Some(m) => {
                let v = m * V2::new(g0, g1);
                (-self.w * v[0], -self.w * v[1])
            }
        }
    }
    /// the same observation with the scalar weight alone: what the diagnostics that divide a residual by `w` use
    /// (the residual over `w` is then project(q) - z whatever M is); with PHW2=0 a copy of the observation
    #[inline(always)]
    pub fn no_m(&self) -> Ob {
        Ob { wm: None, ..*self }
    }
}
/// a raw observation of a point: frame index in the window, index in the frame's observations
#[derive(Clone, Copy, Debug)]
pub struct Ref {
    pub fi: usize,
    pub oi: usize,
}
#[derive(Clone, Debug, Default)]
pub struct Fr {
    pub id: i32,
    pub t: f64,
    pub x: Nav,
    pub lin: Nav,
    /// state in the dense block; keyframe; classified (it has left the newest NR)
    pub blk: bool,
    pub kf: bool,
    pub cls: bool,
    /// first of its 15 dense columns (valid when `blk`)
    pub col: usize,
    /// samples from the previous retained frame (empty: no inertial factor)
    pub imu: Vec<Imu>,
    /// (LIFT) the same, kept after the factor is linearized
    pub imu_raw: Vec<Imu>,
    /// whitening matrix of the inertial factor (15 x 15)
    pub linv: M15,
    /// raw observations (until ingested)
    pub obs: Vec<Ob>,
    pub ids: Vec<i32>,
    /// (camera intrinsics as states) per observation the frame was given: [z as measured (2) | Gz (2 x nk)]
    pub gz: Vec<Real>,
    /// (IMURAW) per inertial segment: derivatives by the time offsets (calx.rs, `CalX::slice`)
    pub ds: Vec<[Real; 10]>,
    /// (PLS, pls.rs) per observation the frame was given: its pixel, the shift its `z` holds, its weight as given
    pub pls: Vec<crate::pls::PlsE>,
    /// (HIST, hist.rs) a keyframe: its observations as they were when it was made a keyframe
    pub kobs: Vec<Ob>,
    /// (HIST, PLS) per entry of `kobs`: the parasitic-light shift its `z` holds
    pub kc: Vec<V2>,
}
#[derive(Clone, Debug)]
pub struct Pt {
    /// (u, v, rho) relative to the anchor: current estimate and linearization point of the rows
    pub f: V3,
    pub lin: V3,
    /// frozen anchor camera attitude and position (world)
    pub ra: M3,
    pub ca: V3,
    /// (HOST=1) the frame whose camera hcam is the origin of the point, its index now (-1: none)
    pub host: i32,
    pub hcam: usize,
    pub hi: i32,
    /// rows [point (LD) | dense (K)], rhs d
    pub a: M,
    pub d: V,
    pub refs: Vec<Ref>,
    pub tri: bool,
    /// (LOGRHO) the third column of its rows is on rho_lin log(rho / rho_lin)
    pub logr: bool,
    /// (LIFT) its rows have been transported to another host: they involve the whole lifted vector
    pub moved: bool,
    /// (during a solve) what gives the point from the frames: dp = -Minv (bp + U' dq); U is in the buffers of the
    /// solve (linearize.rs), as are the columns the point involves and the dense part of its rows
    pub minv: M3,
    pub bp: V3,
    /// standard deviation of its inverse distance with the frames fixed (last solve)
    pub sr: Real,
    pub c0: Real,
    /// member of the active set of the last `build_refs` (the vector `act` of brk.cpp)
    pub act: bool,
    /// (PROB) admitted to the solve
    pub adm: bool,
    /// (GPURES, dstore.rs) its slot in the store on the device (-1: none); when the device is the master of the rows
    /// `a` is an m x 0 shell and `d` empty. `rkv`: [R_kk (3 x 3, row-major) | d - C dl] from the device for a point
    /// whose value comes from its rows (`rkv_ok`), set at the start of each frame
    pub slot: i32,
    pub rkv: [Real; 12],
    pub rkv_ok: bool,
    /// (HIST, hist.rs) the historical keyrig that hosts the point (index in `Win::hist.rigs`), -1: none
    pub hh: i32,
    /// (HIST) kept without observations to be found again (hist.rs); the last frame that observed it
    pub keep: bool,
    pub seen: i32,
    /// (HIST) its chart `ra` is fixed in the body of its host (a keyframe of the window or a keyrig), not in the
    /// world; its rows are on the point alone (anchored: hist.rs)
    pub bc: bool,
    pub anch: bool,
    /// (HIST) the frame in which it was last found again
    pub re_fr: i32,
    /// the frame id in which the estimator created the point (its first observation that joined a frame; a matcher
    /// point: its frame of creation); kept through changes of host and historical keyrigs (GATE2, SIG2, GATELOG)
    pub born: i32,
    /// (HISTREHOST, hist.rs) a kept point of a keyframe that did not become a keyrig, re-hosted with its block while
    /// it waits to be found again: the identifier of that keyframe (-1: not such a point), its position; found again
    /// as such (statistics, until it is kept again); the time of the last frame that observed it (NaN: not known)
    pub rk: i32,
    pub rkp: V3,
    pub rkf: bool,
    pub seen_t: f64,
    /// (GATETAPER) the weight of the point's raw rows from its strikes (`Config::strike_w`; 1 without the taper)
    pub tw: Real,
}
impl Default for Pt {
    fn default() -> Self {
        Pt {
            f: V3::zeros(),
            lin: V3::zeros(),
            ra: M3::identity(),
            ca: V3::zeros(),
            host: -1,
            hcam: 0,
            hi: -1,
            a: M::zeros(0, 0),
            d: V::zeros(0),
            refs: Vec::new(),
            tri: false,
            logr: false,
            moved: false,
            minv: M3::zeros(),
            bp: V3::zeros(),
            sr: 0.0,
            c0: 0.0,
            act: false,
            adm: false,
            slot: -1,
            rkv: [0.0; 12],
            rkv_ok: false,
            hh: -1,
            keep: false,
            seen: -1,
            bc: false,
            anch: false,
            re_fr: -1000000,
            born: -1,
            rk: -1,
            rkp: V3::zeros(),
            rkf: false,
            seen_t: f64::NAN,
            tw: 1.0,
        }
    }
}

/// a simulated track: camera, first frame, length, world point
#[derive(Clone, Debug)]
pub struct TrackT {
    pub cam: usize,
    pub start: usize,
    pub len: usize,
    pub p: V3,
}
/// `Data` of sliding.cpp: what a run is made from (simulated or read from a tracks file)
#[derive(Clone, Debug)]
pub struct Data {
    pub truth: Vec<Nav>,
    /// imu[i]: samples from frame i-1 to i
    pub imu: Vec<Vec<Imu>>,
    pub tracks: Vec<TrackT>,
    /// per frame: (track, whitened image point)
    pub obs: Vec<Vec<(usize, V2)>>,
    pub rc: [M3; MAXCAM],
    pub tc: [V3; MAXCAM],
    pub cam: Camera,
    pub initial: Nav,
    pub p0: M,
    pub sa: Real,
    pub sg: Real,
}
impl Default for Data {
    fn default() -> Self {
        Data {
            truth: Vec::new(),
            imu: Vec::new(),
            tracks: Vec::new(),
            obs: Vec::new(),
            rc: [M3::identity(); MAXCAM],
            tc: [V3::zeros(); MAXCAM],
            cam: Camera::default(),
            initial: Nav::default(),
            p0: M::zeros(15, 15),
            sa: 0.0,
            sg: 0.0,
        }
    }
}

/// Jacobians of an observation residual (the optional outputs of `obsRes`)
#[derive(Clone, Copy, Debug)]
pub struct ObsJac {
    /// on the point's parameters (u, v, rho)
    pub jf: M23,
    /// on the observer's pose (position, attitude)
    pub jx: M26,
    /// on the rotation of the observing camera
    pub jc: M23,
    /// on the host's pose
    pub jh: M26,
    /// (lifted) the row on the lifted vector
    pub gl: M2x13,
    /// (timing.rs) an observation at the moved pose (`rs`): on the observer's velocity; on the time of
    /// the observation against the frame's stamp (tau); on the position of the camera in the body; the weighted
    /// Jacobian of the projection and the point in the camera (for the checks)
    pub rs: bool,
    pub jv: M23,
    pub jt: V2,
    pub jtc: M23,
}
impl ObsJac {
    pub fn zeros() -> Self {
        ObsJac { jf: M23::zeros(), jx: M26::zeros(), jc: M23::zeros(), jh: M26::zeros(), gl: M2x13::zeros(), rs: false, jv: M23::zeros(), jt: V2::zeros(), jtc: M23::zeros() }
    }
}
pub const JF: u8 = 1;
pub const JX: u8 = 2;
pub const JC: u8 = 4;
pub const JH: u8 = 8;
pub const GL: u8 = 16;

/// The window: frames, calibration, layout of the dense variables, switches.
pub struct Win {
    pub cfg: Config,
    pub g: Inertial,
    pub cam: Camera,
    /// noise densities of the accelerometer and of the gyroscope
    pub sa: Real,
    pub sg: Real,
    pub initial: Nav,
    pub p0: M,
    /// camera extrinsics (camera to body): current, and the factory values the deviations are measured from
    pub rc: [M3; MAXCAM],
    pub rc0: [M3; MAXCAM],
    pub tc: [V3; MAXCAM],
    pub tc0: [V3; MAXCAM],
    /// first dense column of the rotation of each camera (3 columns), -1: not a variable
    pub cal_col: [i32; MAXCAM],
    /// the same for its position in the body
    pub cal_t: [i32; MAXCAM],
    /// random walk of the calibration: rows calW (c' - c) / sqrt(dt) (per camera a 6x6 block with CALFEM)
    pub cal_w: M,
    pub fr: VecDeque<Fr>,
    /// number of dense variables [calibration | latents | block frames (15 each)]
    pub k: usize,
    /// columns of a point in its block (3; 13 with lifted points)
    pub ld: usize,
    pub n_cal: usize,
    pub n_lat: usize,
    pub lat_val: V,
    /// (during a solve) first column of each frame, and the number of columns [dense | raw frames (15 each)]
    pub off: Vec<usize>,
    pub n: usize,
    /// (simulation) the true states and points, for the scale diagnostics of `ingest_ob`
    pub truth: Option<Arc<Data>>,
    /// calibration states beyond the extrinsics (calx.rs)
    pub x: crate::calx::CalX,
    /// parasitic light row time of the cameras (pls.rs; off unless a PLS switch is set)
    pub pls: crate::pls::Pls,
    /// (HIST, hist.rs) the historical keyrigs: poses kept as dense variables [calibration | historical (6 each) |
    /// latents | frames]; `n_hc`: the number of their columns
    pub hist: crate::hist::Hist,
    pub n_hc: usize,
    /// (timing.rs) the time model of every camera: offsets, rolling shutters, the motion tables of the frames (off
    /// unless a camera is configured pose / full)
    pub tm: crate::timing::Timing,
    /// (GATETAPER) the raw rows of the frames with an id below this one carry the taper weight of their residual: the
    /// frames the newest-frame gate has judged (a frame's rows have the Huber weight alone in its first solve)
    pub tap_from: i32,
    /// (PHTEPIU, photo/mod.rs `pred_pose_cov`) covariance of the error of the predicted pose of the frame being added,
    /// relative to the newest frame of the window, in the coordinates of `boxplus` on the new frame [position (world)
    /// | rotation (its body)]; None: not asked or not known
    pub pred_pc: Option<nalgebra::SMatrix<Real, 6, 6>>,
}

impl Win {
    pub fn new(d: &Data, cfg: Config, g: Inertial) -> Win {
        let ld = if cfg.lift { 13 } else { 3 };
        Win {
            cfg,
            g,
            cam: d.cam,
            sa: d.sa,
            sg: d.sg,
            initial: d.initial,
            p0: d.p0.clone(),
            rc: d.rc,
            rc0: d.rc,
            tc: d.tc,
            tc0: d.tc,
            cal_col: [-1; MAXCAM],
            cal_t: [-1; MAXCAM],
            cal_w: M::zeros(0, 0),
            fr: VecDeque::new(),
            k: 0,
            ld,
            n_cal: 0,
            n_lat: 0,
            lat_val: V::zeros(0),
            off: Vec::new(),
            n: 0,
            truth: None,
            x: crate::calx::CalX::default(),
            pls: crate::pls::Pls::default(),
            hist: crate::hist::Hist::default(),
            n_hc: 0,
            tm: crate::timing::Timing::default(),
            tap_from: i32::MIN,
            pred_pc: None,
        }
    }
    // LOGRHO=1: the rows of a non-lifted point are written on the logarithm of its inverse distance (as
    // rho_lin log(rho / rho_lin), which is rho - rho_lin to first order). A change of scale of the scene is then a shift
    // of that coordinate whatever the depth is, so the part of the false scale information of a linearized row that comes
    // from the error of the depth it was linearized at goes away (BRACKET.md, "Scale").
    /// deviation of the parameters from the linearization point, as the rows use it
    pub fn pdev(&self, p: &Pt, f: &V3) -> V3 {
        let mut dv = f - p.lin;
        if p.logr {
            dv[2] = p.lin[2] * (f[2].max(1e-6 * p.lin[2]) / p.lin[2]).ln();
        }
        dv
    }
    /// d dev[2] / d rho
    pub fn pdev_j(&self, p: &Pt, rho: Real) -> Real {
        if p.logr {
            p.lin[2] / rho.max(1e-6 * p.lin[2])
        } else {
            1.0
        }
    }
    pub fn set_lin(&self, p: &mut Pt, lin: &V3) {
        p.lin = *lin;
        p.logr = self.cfg.log_rho && !p.moved && lin[2] > self.cfg.rho_log_min;
    }
    /// (a point with 3 rows) their part on the point's columns and d - C dl: from the rows on the host, or (rows on
    /// the device) from `Pt::rkv`; None when neither is there
    pub fn rows3(&self, p: &Pt, dl: &V) -> Option<(M3, V3)> {
        if p.a.nrows() != 3 {
            return None;
        }
        if p.a.ncols() == self.ld + self.k {
            let rk = M3::from_fn(|i, j| p.a[(i, j)]);
            let rv = &p.d - p.a.columns(self.ld, self.k) * dl;
            return Some((rk, V3::new(rv[0], rv[1], rv[2])));
        }
        if p.rkv_ok {
            let r = &p.rkv;
            return Some((M3::new(r[0], r[1], r[2], r[3], r[4], r[5], r[6], r[7], r[8]), V3::new(r[9], r[10], r[11])));
        }
        None
    }
    pub fn mature(&self, p: &Pt) -> bool {
        if p.a.nrows() > 0 {
            return true;
        }
        p.sr > 0.0 && p.sr < self.cfg.mat_sig * p.f[2].abs().max(0.05)
    }
    /// chart whose third axis is the direction c
    pub fn chart_for(c: &V3) -> M3 {
        rot_two_vectors(&V3::new(0.0, 0.0, 1.0), &c.normalize())
    }
    pub fn to_chart(rb: &M3, c: &V3, rho: Real) -> V3 {
        let u = rb.transpose() * c;
        V3::new(u.x / u.z, u.y / u.z, rho / u.z)
    }
    /// the parameters of a point whose origin moves by -dc (dc = old origin - new origin), from the chart Ro to Rn
    pub fn move_origin(ro: &M3, rn: &M3, f: &V3, dc: &V3) -> V3 {
        let eta = rn.transpose() * (ro * V3::new(f[0], f[1], 1.0) + f[2] * dc);
        V3::new(eta.x / eta.z, eta.y / eta.z, f[2] / eta.z)
    }
    /// the host frame of a point by identifier (valid when the indices are not)
    pub fn host_of(&self, p: &Pt) -> &Fr {
        for f in &self.fr {
            if f.id == p.host {
                return f;
            }
        }
        self.fr.front().unwrap()
    }
    /// the host frame of a point by its index (HOST=1), if it has one
    pub fn host_fr(&self, p: &Pt) -> Option<&Fr> {
        if p.hh >= 0 {
            // (HIST) hosted in a historical keyrig
            return Some(&self.hist.rigs[p.hh as usize].fr);
        }
        if self.cfg.host && p.hi >= 0 {
            Some(&self.fr[p.hi as usize])
        } else {
            None
        }
    }
    /// (HIST) the state of the host of a hosted point: the frame of the window, or the historical keyrig
    #[inline]
    pub fn host_x(&self, p: &Pt) -> &Nav {
        if p.hh >= 0 {
            &self.hist.rigs[p.hh as usize].fr.x
        } else {
            &self.fr[p.hi as usize].x
        }
    }
    /// (HIST) is the origin of the point the camera of a host (a frame of the window or a historical keyrig)?
    #[inline]
    pub fn hosted(&self, p: &Pt) -> bool {
        p.hh >= 0 || (self.cfg.host && p.hi >= 0)
    }
    /// (HIST) first column of the host's pose in the layout of the solve (call when `hosted`)
    #[inline]
    pub fn host_off(&self, p: &Pt) -> usize {
        if p.hh >= 0 {
            self.hist.rigs[p.hh as usize].fr.col
        } else {
            self.off[p.hi as usize]
        }
    }
    pub fn host_cam(&self, h: &Fr, cam: usize, lin: bool) -> V3 {
        let x = if lin && h.blk { &h.lin } else { &h.x };
        x.p + x.r * self.tc[cam]
    }
    // ---- observation model
    // HOST=1: the origin of a point is the camera position of its host frame at that frame's current estimate (the
    // directions stay in the frozen chart Ra). A correction common to the host and to the observing frame then leaves
    // the point's parameters alone: the product (inverse-distance error) x (position error), which a linearization made
    // once drops, involves only the position of the observer relative to the host. Jh: Jacobian on the host's pose.
    /// Residual of observation `o` of point `p` with parameters `f` seen from the state `x`; None when the point is
    /// behind the camera. `want` selects the Jacobians written to `jac` (JF | JX | JC | JH | GL). `host_lin`: the host
    /// is taken at its linearization point (if it is in the block).
    #[allow(clippy::too_many_arguments)]
    pub fn obs_res(&self, x: &Nav, o: &Ob, p: &Pt, f: &V3, host_lin: bool, want: u8, jac: Option<&mut ObsJac>) -> Option<V2> {
        let xh = self.host_fr(p).map(|hf| if host_lin && hf.blk { &hf.lin } else { &hf.x });
        self.obs_res_at(x, o, p, f, xh, &self.tc, want, jac)
    }
    /// (HEALTHLOG, healthlog.rs) rho times the point's position in the body frame of the state `x`, at the current
    /// estimates of the point and its host (the model of `obs_res_at` at the frame's stamp, without the moved pose of
    /// timing.rs): R' (R_chart m + rho (c_origin - p)); its direction is the point's bearing from the body origin when
    /// rho > 0
    pub fn pt_body_rho(&self, x: &Nav, p: &Pt) -> V3 {
        let f = &p.f;
        let xh = self.host_fr(p).map(|hf| &hf.x);
        let m = V3::new(f[0], f[1], 1.0);
        let ca = match xh {
            Some(h) => h.p + h.r * self.tc[p.hcam],
            None => p.ca,
        };
        let body = (p.moved || self.cfg.body_chart || p.bc) && xh.is_some();
        let rw = if body { xh.unwrap().r * p.ra } else { p.ra };
        x.r.transpose() * (rw * m + f[2] * (ca - x.p))
    }
    /// residual only, at the current estimate of the host
    pub fn obs_r(&self, x: &Nav, o: &Ob, p: &Pt, f: &V3) -> Option<V2> {
        self.obs_res(x, o, p, f, false, 0, None)
    }
    /// The same with the host state and the camera positions given (the checks evaluate the model at changed values).
    #[allow(clippy::too_many_arguments)]
    pub fn obs_res_at(&self, x: &Nav, o: &Ob, p: &Pt, f: &V3, xh: Option<&Nav>, tc: &[V3; MAXCAM], want: u8, jac: Option<&mut ObsJac>) -> Option<V2> {
        if self.tm.is(o) {
            // an observation at the moved pose: the body at the time of its row (timing.rs)
            return self.obs_res_rs(x, o, p, f, xh, tc, want, jac);
        }
        let m = V3::new(f[0], f[1], 1.0);
        let ca = match xh {
            Some(h) => h.p + h.r * tc[p.hcam],
            None => p.ca,
        };
        let body = (p.moved || self.cfg.body_chart || p.bc) && xh.is_some();
        // the chart in the world (lifted: it turns with the host)
        let rw = if body { xh.unwrap().r * p.ra } else { p.ra };
        let xrt = x.r.transpose();
        let b = xrt * (rw * m + f[2] * (ca - x.p)); // rho x (the point in the body frame)
        let rct = self.rc[o.cam].transpose();
        let q = rct * (b - f[2] * tc[o.cam]);
        if !(q.z > 1e-4 * q.norm()) {
            return None;
        }
        let jac = match jac {
            Some(j) if want != 0 => j,
            _ => return Some(o.wres(self.cam.project(&q, None) - o.z)),
        };
        jac.rs = false;
        let mut pi = M23::zeros();
        let r = o.wres(self.cam.project(&q, Some(&mut pi)) - o.z);
        o.wjac(&mut pi);
        if want & JF != 0 {
            let mut d = M3::zeros();
            d.set_column(0, &(rct * (xrt * rw.column(0))));
            d.set_column(1, &(rct * (xrt * rw.column(1))));
            d.set_column(2, &(rct * (xrt * (ca - x.p) - tc[o.cam])));
            jac.jf = pi * d;
        }
        if want & JX != 0 {
            jac.jx.fixed_view_mut::<2, 3>(0, 0).copy_from(&(-f[2] * pi * rct * xrt));
            jac.jx.fixed_view_mut::<2, 3>(0, 3).copy_from(&(pi * rct * skew(&b)));
        }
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
        if want & GL != 0 {
            // (lifted) the row on the lifted vector: q = Rc' (R' R_h x_b + rho (R' (p_h - p) - t_c))
            let h = xh.unwrap();
            jac.gl = M2x13::zeros();
            jac.gl.fixed_view_mut::<2, 3>(0, 0).copy_from(&(pi * rct * xrt * h.r));
            jac.gl.fixed_view_mut::<2, 1>(0, 3).copy_from(&(pi * rct * (xrt * (h.p - x.p) - tc[o.cam])));
        }
        Some(r)
    }
    // ---- inertial factors
    /// Jacobian (15 x 30, on the two frames) and whitened residual of the inertial factor from a to b
    pub fn imu_lin(&self, ax: &Nav, b: &Fr, bx: &Nav) -> (M15x30, V15) {
        let mut xp = Nav::default();
        let phi = transition(&self.g, ax, &b.imu, Some(&mut xp));
        let mut j = M15x30::zeros();
        j.fixed_view_mut::<15, 15>(0, 0).copy_from(&(-b.linv * phi));
        j.fixed_view_mut::<15, 15>(0, 15).copy_from(&b.linv);
        let r = b.linv * boxminus(bx, &xp);
        (j, r)
    }
    pub fn imu_res(&self, a: &Fr, b: &Fr) -> V15 {
        if self.x.comp_on() {
            return b.linv * boxminus(&b.x, &predict(&self.g, &a.x, &self.x.comp(&b.imu), 0.0, 0.0, None));
        }
        b.linv * boxminus(&b.x, &predict(&self.g, &a.x, &b.imu, 0.0, 0.0, None))
    }
    /// whitening of the inertial factor of frame b from the state `prev`
    pub fn linv_of(&self, imu: &[Imu], prev: &Nav) -> M15 {
        let mut cov = M15::zeros();
        predict(&self.g, prev, &self.imu_c(imu), self.sa, self.sg, Some(&mut cov));
        let l = crate::qr::whiten(&dynm(&cov));
        M15::from_column_slice(l.as_slice())
    }
    // ---- dense variables
    pub fn cal_delta(&self, c: usize) -> V3 {
        log_r(&(self.rc0[c].transpose() * self.rc[c]))
    }
    /// current value minus linearization point of the dense variables [calibration | latents | block frames]
    pub fn dense_delta(&self) -> V {
        let mut dl = V::zeros(self.k);
        for c in 0..MAXCAM {
            if self.cal_col[c] >= 0 {
                dl.fixed_rows_mut::<3>(self.cal_col[c] as usize).copy_from(&self.cal_delta(c));
            }
            if self.cal_t[c] >= 0 {
                dl.fixed_rows_mut::<3>(self.cal_t[c] as usize).copy_from(&(self.tc[c] - self.tc0[c]));
            }
        }
        // (also with the time states of a camera alone, timing.rs)
        if self.n_cal > self.x.n_cal_p || self.x.nk > 0 || self.x.rs_on() {
            self.calx_delta(&mut dl);
        }
        if self.n_hc > 0 {
            self.hist.delta(&mut dl);
        }
        if self.n_lat > 0 {
            dl.rows_mut(self.n_cal + self.n_hc, self.n_lat).copy_from(&self.lat_val);
        }
        for f in &self.fr {
            if f.blk {
                dl.fixed_rows_mut::<15>(f.col).copy_from(&boxminus(&f.x, &f.lin));
            }
        }
        dl
    }
    /// a dense column is gone: the columns behind it move up
    pub fn shift_cols(&mut self, j: usize) {
        self.k -= 1;
        if self.n_hc > 0 {
            // (HIST) a column of a historical keyrig, or one in front of them
            if j >= self.n_cal && j < self.n_cal + self.n_hc {
                self.n_hc -= 1;
            }
            self.hist.shift_cols(j);
        }
        for f in self.fr.iter_mut() {
            if f.blk && f.col > j {
                f.col -= 1;
            }
        }
        for c in 0..MAXCAM {
            if self.cal_col[c] > j as i32 {
                self.cal_col[c] -= 1;
            }
            if self.cal_t[c] > j as i32 {
                self.cal_t[c] -= 1;
            }
        }
    }
    /// the inertial samples from frame a to frame b (a < b)
    pub fn imu_between(&self, a: usize, b: usize) -> Vec<Imu> {
        let mut v = Vec::new();
        for i in a + 1..=b {
            v.extend_from_slice(&self.fr[i].imu_raw);
        }
        v
    }
    pub fn hub(&self, n: Real) -> Real {
        let h = self.cfg.huber;
        if h > 0.0 && n > h {
            h * n - 0.5 * h * h
        } else {
            0.5 * n * n
        }
    }
    /// (GATETAPER) the factor on a raw row (residual and Jacobians, after the Huber weight) of a frame `fid` whose
    /// residual has the norm `n` before the Huber weight, of a point with the strike weight `tw`: the taper of the
    /// gate for the frames the newest-frame gate has judged, times `tw`. Exactly 1 without the taper.
    #[inline]
    pub fn tap_row(&self, fid: i32, n: Real, tw: Real) -> Real {
        if self.cfg.gate_taper > 0.0 {
            tw * if fid < self.tap_from { self.cfg.tap_at(n, self.cfg.gate) } else { 1.0 }
        } else {
            1.0
        }
    }
    /// the cost of a raw row: `hub(n)`; with the taper (GATETAPER) the loss whose weight is the Huber weight times the
    /// square of the taper, rho(n) = hub(n) up to the zone, then hub(lo) + h (hi - lo) I(x), x = (n - lo) / (hi - lo)
    /// in [0, 1], I(x) = x - 2 x^3 + x^4 + 9/5 x^5 - 2 x^6 + 4/7 x^7 (the integral of (1 - 3 x^2 + 2 x^3)^2; the zone
    /// is above the Huber threshold, main checks it), times the square of the point's strike weight
    #[inline]
    pub fn loss(&self, fid: i32, n: Real, tw: Real) -> Real {
        let d = self.cfg.gate_taper;
        if !(d > 0.0) {
            return self.hub(n);
        }
        let (lo, hi) = (self.cfg.gate * (1.0 - d), self.cfg.gate * (1.0 + d));
        if fid >= self.tap_from || n <= lo {
            return tw * tw * self.hub(n);
        }
        let x = ((n - lo) / (hi - lo)).min(1.0);
        let i = x - 2.0 * x * x * x + x * x * x * x + 1.8 * x.powi(5) - 2.0 * x.powi(6) + 4.0 / 7.0 * x.powi(7);
        tw * tw * (self.hub(lo) + self.cfg.huber * (hi - lo) * i)
    }
}
