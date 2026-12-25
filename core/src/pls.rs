//! Parasitic light row time (PLS) of the Aria SLAM cameras (everything here is off by default and with the
//! switches off nothing is set up: the estimator computes what it computes without the model, bit for bit).
//!
//! The sensor (OV7251, global shutter) keeps collecting light in the storage node of every pixel after the shutter
//! has closed, with relative sensitivity eps, until the pixel's row is read: w(y) = t0 + y t_row after the end of the
//! exposure (y: row of the stored image, read from the top). The image is the true exposure (weight t_e, stamped at
//! its centre) plus a ghost integrated over [t_e / 2, t_e / 2 + w] (weight eps w), smeared by the image motion. The
//! centroid of what row y shows is later than the stamp by
//!
//!    D(y, t_e) = eps w (t_e + w) / 2 / (t_e + eps w)                     (report/exposure.md, section 9)
//!
//! Model: an observation at raw pixel row y of an image with exposure t_e is taken at  stamp + d,
//! d = PLS x D(y, t_e) + PLSTD. Its camera pose is the frame's pose propagated to first order with the gyroscope rate
//! (bias corrected) and the velocity, R(t + d) = R Exp(w d), p(t + d) = p + v d. To first order in d the predicted
//! image point at t + d is the one at t plus d x (image velocity of the point), so the model is applied as a shift of
//! the observation (as the camera intrinsics are, calx.rs):
//!
//!    Ob::z = z as measured (+ Gz dK) - d zdot,     zdot = Pi(q) Rc' (-w x (Rc q + rho tc) - rho R' v)
//!
//! q = (x, y, 1) the ray of the measured point, rho its inverse depth along the optical axis (0 while the point has
//! none: rotation only). zdot is evaluated again at the current estimates before every solve and every slide
//! (`Brk::pls_refresh`), so every reader of an observation (the vector kernels, the gate, the depth initialization,
//! the rows of the block) is the code it was. What is dropped: the Jacobian of d zdot on the velocity, the gyroscope
//! bias and the point (README.md gives their sizes).
//!
//! Smear (PLSSMEAR, PLSSMEARP: correlation length l in pixels of the features of the corner tracks / of the
//! photometric patches; 0: none): the ghost pulls a feature as the centroid says only while its smear u w (u: image
//! speed, pixels / s) is below l; beyond, it is a smooth background and D falls as (l / (u w))^2 (`smear_att`).
//!
//! Noise (PLSW=k; 0: off): the weight of an observation is divided by sqrt(1 + (k |D zdot|)^2), |D zdot| in units
//! of the observation sigma: the uncertainty of the correction taken as a fraction k of its size.
//!
//! Switches (environment): PLS=s (0: off; 1: the model; -1: the sign-flipped control), PLSEPS, PLSEPS1 (eps of
//! camera 0 / 1; default 1/65; a value above 1 is read as 1 / eps), PLST0, PLST01 (ms; default 1), PLSROW (us;
//! default 19.0), PLSTD (ms; default 0: a uniform shift of every observation on top), PLSSMEAR, PLSSMEARP, PLSW,
//! PLSFE (default 1: the photometric front end predicts with the shifted pose), PLSLOG=<file> (diagnostic: one binary
//! record per observation the newest frame ends with, `log_frame`), PLSLOGN (every n-th frame).
//! Exposure per image: `$PHDIR/cam{0,1}/expo.csv` (lines `t_ns,exposure_s,gain[,temperature]`), matched to the frames
//! by time (nearest within 2 ms); an image without exposure gets D = 0.
use crate::Real;
use crate::MAXCAM;
use crate::brk::Brk;
use crate::cam::Kb;
use crate::config::{env, env_str};
use crate::fmt::g6;
use crate::mat::*;
use crate::nav::*;
use crate::points::{Data, Fr, Ob, Pt, Win};
use crate::rs::RsTab;
use std::collections::BTreeMap;
use std::io::Write;

/// `Ob::pi` of an observation without an entry in its frame's `pls`
pub const NOPLS: u32 = u32::MAX;

/// what an observation keeps for the model (`Fr::pls`, indexed by `Ob::pi`)
#[derive(Clone, Copy, Debug)]
pub struct PlsE {
    /// raw pixel of the measurement (column, row of the stored image)
    pub px: V2,
    /// the shift its `z` holds now (z = measured (+ Gz dK) - c)
    pub c: V2,
    /// its weight as given
    pub w0: Real,
    /// time against the stamp now applied (s), and the model's D (s; smear included, before the scale PLS)
    pub d: Real,
    pub dm: Real,
    /// the ray (x, y, 1) of the measurement and the Jacobian of the projection there (what the image velocity needs;
    /// a change of the intrinsics states moves them by parts in a thousand at most: not followed)
    pub q: V3,
    pub pi: M23,
}

pub struct Pls {
    /// some switch is set
    pub on: bool,
    /// PLS: scale of D (0: off)
    pub s: Real,
    /// (rig.rs) the cameras whose observations the model shifts (`CAM<k>_PLS`; today's PLS: cameras 0 and 1)
    pub cams: [bool; MAXCAM],
    pub eps: [Real; MAXCAM],
    /// (s)
    pub t0: [Real; MAXCAM],
    pub trow: Real,
    /// PLSTD (s)
    pub td: Real,
    /// PLSSMEAR, PLSSMEARP (pixels; 0: no attenuation): corner tracks, photometric points
    pub ell: [Real; 2],
    /// PLSCAP, PLSCAPP (pixels; 0: none): the largest shift of a corner track / of a photometric observation: the
    /// model's shift delta = D u (u: image speed) is taken as delta / sqrt(1 + (delta / cap)^2) (measured: the row
    /// time of the photometric points stops growing with the image speed at about half a pixel of shift)
    pub cap: [Real; 2],
    /// PLSRHO (1): the translation part of the shift only for points whose distance is known (mature)
    pub rho_mature: bool,
    /// PLSRHO=2, or (PLSRHOT=<s>, default 0) during the first s seconds of a run: rotation only (the translation
    /// part of the shift, d rho v, follows the velocity estimate, which a start that is going wrong has wrong)
    pub no_trans: bool,
    pub rho_t: f64,
    /// PLSW
    pub wk: Real,
    /// PLSFE: the front end predicts with the shifted pose
    pub fe: bool,
    /// PLSINT: how the pose at stamp + d is obtained. 0: first order, constant rate (the gyroscope line of `rates`
    /// with its slope unless PLSALPHA=0) and constant velocity; 1: the inertial samples integrated around the stamp
    /// (rs.rs), the pose evaluated at stamp + d; 2: the same integration, and the shift is the ghost's mean
    /// displacement over [te/2, te/2 + w] times its weight (with smear: the mode of the correlation along the
    /// ghost's path) instead of the displacement at the centroid time
    pub int: i32,
    /// PLSALPHA (1): (PLSINT=0) the rate over [0, d] includes the slope of the gyroscope line
    pub alpha: bool,
    /// PLSHALFB, PLSHALF (ms; 6, 20): the interval of the integration, before and after the stamp
    pub half_b: f64,
    pub half_a: f64,
    /// PLSRS=<row time, us> (0: off): the per-observation time is that of a plain rolling shutter instead of the
    /// parasitic-light centroid: d = (row - PLSRSMID) x row time + PLSTD (not tried on a recording: for the RGB camera)
    pub rs_row: Real,
    pub rs_mid: Real,
    /// PLSCMP=1 (diagnostic): the shift of every new observation computed in all the ways; sums of squares and
    /// largest values of [shift, integrated - first order, integrated - constant rate, ghost mean - integrated] (px)
    pub cmp: bool,
    pub cmp_n: i64,
    pub cmp_ss: [f64; 4],
    pub cmp_max: [f64; 4],
    pub kb: [Kb; MAXCAM],
    /// exposure (s) of the image of each frame (by frame id), per camera; NaN: unknown
    pub te: Vec<Vec<f64>>,
    /// gyroscope rate (as sampled, no bias removed) at each frame's time and its derivative (rad/s, rad/s^2)
    pub om: Vec<V3>,
    pub al: Vec<V3>,
    /// identifiers from here on are photometric points
    pub id0: i32,
    /// pixels per unit of z
    pub px_z: Real,
    /// (PLSGDX<c>, PLSGDY<c>; experimental, cross-camera study of 2026-12-15, off = zero) a STATIC displacement of
    /// the ghost of camera c against the true image, raw pixels: the observation's shift gets gd times the ghost's
    /// share of the light, eps w / (te + eps w), on top of the motion part. Fitted on the frame-common residual
    /// between the two grey cameras, which follows their exposures: about (-0.40, +0.22) left, (-0.30, +0.23) right
    pub gd: [V2; MAXCAM],
    /// (PLSGDREF<c>, ms; 0 = none) reference exposure of camera c: the static displacement counts from the share at
    /// this exposure (same row), so only the part that changes with the exposure is modelled and the part the
    /// calibration holds already (the mean pattern over the rows) stays where it is
    pub gd_ref: [Real; MAXCAM],
    /// (PLSGDK<c>; default 1) factor on eps of camera c in the share of the STATIC displacement only: the shift of a
    /// camera's own rows with its exposure fits a smaller weight than the motion part's (about 0.35 left, 0.7 right)
    pub gd_k: [Real; MAXCAM],
    /// (PLSGDCX<c>, PLSGDCY<c>; off = zero) a CONSTANT shift of camera c's image points, raw pixels, on top of the
    /// exposure-following part: a static decentering of the factory model (what a principal-point error leaves
    /// beyond a rotation of the camera), measured in the camera's own rows
    pub gc: [V2; MAXCAM],
    pub log: Option<std::io::BufWriter<std::fs::File>>,
    pub log_n: i32,
    /// statistics: observations given an entry, with a known exposure; sum and largest |c| (pixels) at their creation
    pub n_obs: i64,
    pub n_te: i64,
    pub c_sum: f64,
    pub c_max: f64,
    pub d_sum: f64,
    /// (PHXBLUR without the row-time model) the smear's inputs loaded on their own (`xb_setup`)
    pub xb: XbData,
}
/// (PHXBLUR) the two inputs of the smear of a frame (`smear_seg`): body rate at the stamp (bias removed, gyroscope
/// matrix applied) and exposure per camera (s; NaN unknown)
#[derive(Clone, Copy, Debug)]
pub struct XbSh {
    pub om: V3,
    pub te: [f64; MAXCAM],
}
/// (PHXBLUR without the row-time model) exposures of cameras 0 and 1 per frame and the gyroscope line at each
/// frame's time (`rates`, as the row-time model loads them); nothing else of the model
#[derive(Clone, Debug, Default)]
pub struct XbData {
    pub on: bool,
    pub te: Vec<Vec<f64>>,
    pub om: Vec<V3>,
    pub al: Vec<V3>,
}
/// the body rate (rad/s) of frame `fid` at time d after its stamp from the gyroscope line `om`, `al` (with its slope
/// when `alpha`), compensated (`dg`), minus the bias: `Pls::rate` and the smear alone (`Win::xb_frsh`)
#[inline]
pub fn rate_at(om: &[V3], al: &[V3], alpha: bool, fid: i32, d: Real, dg: &M3, bg: &V3) -> V3 {
    if fid < 0 || fid as usize >= om.len() {
        return V3::zeros();
    }
    let mut w = om[fid as usize];
    if alpha {
        w += al[fid as usize] * (0.5 * d);
    }
    w + dg * w - bg
}
/// (PHXBLUR) the smear segment at pixel px of camera c: the image motion of the ray under the body's rotation `om`
/// over the exposure `te` (pixels of the image, from -te/2 to +te/2); None when the exposure is unknown, for cameras
/// 2 .., or when the ray does not project
pub fn smear_seg(kb: &Kb, rc: &M3, om: &V3, te: f64, c: usize, px: &V2) -> Option<V2> {
    if !te.is_finite() || te <= 0.0 || c >= 2 {
        return None;
    }
    let ray = kb.unproj(px);
    let h = 0.5 * te as Real;
    let (p1, ok1) = kb.proj(&(rc.transpose() * (exp_r(&(-om * h)) * (rc * ray))));
    let (p0, ok0) = kb.proj(&(rc.transpose() * (exp_r(&(om * h)) * (rc * ray))));
    if ok0 && ok1 {
        Some(p1 - p0)
    } else {
        None
    }
}
impl Default for Pls {
    fn default() -> Self {
        Pls {
            on: false,
            s: 0.0,
            cams: [false; MAXCAM],
            eps: [1.0 / 65.0; MAXCAM],
            t0: [1e-3; MAXCAM],
            trow: 19.0e-6,
            td: 0.0,
            ell: [0.0; 2],
            cap: [0.0; 2],
            rho_mature: true,
            no_trans: false,
            rho_t: 0.0,
            wk: 0.0,
            fe: true,
            int: 1,
            alpha: true,
            half_b: 6e-3,
            half_a: 20e-3,
            rs_row: 0.0,
            rs_mid: 239.5,
            cmp: false,
            cmp_n: 0,
            cmp_ss: [0.0; 4],
            cmp_max: [0.0; 4],
            kb: [Kb::default(); MAXCAM],
            te: vec![Vec::new(); MAXCAM],
            om: Vec::new(),
            al: Vec::new(),
            id0: i32::MAX,
            px_z: 1.0,
            gd: [V2::zeros(); MAXCAM],
            gd_ref: [0.0; MAXCAM],
            gd_k: [1.0; MAXCAM],
            gc: [V2::zeros(); MAXCAM],
            log: None,
            log_n: 1,
            n_obs: 0,
            n_te: 0,
            c_sum: 0.0,
            c_max: 0.0,
            d_sum: 0.0,
            xb: XbData::default(),
        }
    }
}

/// `t_ns, exposure_s` of an expo.csv, sorted by time
fn read_expo(path: &str) -> Vec<(f64, f64)> {
    let mut v = Vec::new();
    if let Ok(s) = std::fs::read_to_string(path) {
        for line in s.lines() {
            if line.starts_with('#') || line.is_empty() {
                continue;
            }
            let mut it = line.split(',');
            if let (Some(a), Some(b)) = (it.next(), it.next()) {
                if let (Ok(t), Ok(e)) = (a.trim().parse::<f64>(), b.trim().parse::<f64>()) {
                    v.push((t * 1e-9, e));
                }
            }
        }
    }
    v.sort_by(|a, b| a.0.partial_cmp(&b.0).unwrap_or(std::cmp::Ordering::Equal));
    v
}

/// Gyroscope rate at each frame's time and its derivative: a line through the samples within `win` seconds of the
/// frame (imu[i]: the samples from frame i - 1 to frame i; a sample stands for the middle of its interval).
pub fn rates(imu: &[Vec<Imu>], win: f64) -> (Vec<V3>, Vec<V3>) {
    let n = imu.len();
    let (mut om, mut al) = (vec![V3::zeros(); n], vec![V3::zeros(); n]);
    for i in 0..n {
        let mut pts: Vec<(f64, V3)> = Vec::new();
        let mut t = 0.0f64;
        for im in imu[i].iter().rev() {
            let tm = t - 0.5 * im.dt;
            if -tm > win {
                break;
            }
            pts.push((tm, im.w));
            t -= im.dt;
        }
        if i + 1 < n {
            let mut t = 0.0f64;
            for im in imu[i + 1].iter() {
                let tm = t + 0.5 * im.dt;
                if tm > win {
                    break;
                }
                pts.push((tm, im.w));
                t += im.dt;
            }
        }
        if pts.is_empty() {
            continue;
        }
        let m = pts.len() as f64;
        let tb = pts.iter().map(|p| p.0).sum::<f64>() / m;
        let mut wb = V3::zeros();
        for p in &pts {
            wb += p.1;
        }
        wb /= m as Real;
        let (mut stt, mut stw) = (0.0f64, V3::zeros());
        for p in &pts {
            stt += (p.0 - tb) * (p.0 - tb);
            stw += (p.1 - wb) * (p.0 - tb) as Real;
        }
        // (a slope only from samples on both sides, spread over at least a millisecond)
        let slope = if pts.len() >= 4 && stt > m * 1e-6 * 0.25 { stw / stt as Real } else { V3::zeros() };
        al[i] = slope;
        om[i] = wb - slope * tb as Real;
    }
    (om, al)
}

/// Smear: the factor on the centroid shift D u of a feature whose ghost is smeared over s = u w / l correlation
/// lengths, g = eps w / te the ghost's weight against the true image. A matcher puts the feature where the
/// correlation of the image, te I(x) + eps int_0^w I(x - u tau) dtau, with the feature I is largest; for a feature
/// with the autocorrelation exp(-x^2 / 2 l^2) that place is delta = x u w with
///     x = (g / s^2) (1 - exp(-s^2 (1 - 2 x) / 2))
/// which is the centroid g / (2 (1 + g)) for s -> 0 and g / s^2 for s >> 1 (delta = eps l^2 / (u te): the ghost has
/// become a smooth background and what is left of its pull falls with the speed). Newton from the centroid value
/// (the function is convex and increasing: monotone convergence).
#[inline]
pub fn smear_att(s: Real, g: Real) -> Real {
    if !(s > 1e-3) || !(g > 0.0) {
        return 1.0;
    }
    let x0 = g / (2.0 * (1.0 + g));
    let s2 = s * s;
    let mut x = x0;
    for _ in 0..5 {
        let e = (-0.5 * s2 * (1.0 - 2.0 * x)).exp();
        x -= (x - (g / s2) * (1.0 - e)) / (1.0 + g * e);
    }
    (x / x0).max(0.0).min(1.0)
}

impl Pls {
    /// corner track (0) or photometric point (1)
    #[inline]
    pub fn kind(&self, id: i32) -> usize {
        (id >= self.id0) as usize
    }
    /// The model's D (s): centroid time against the stamp of what row y of camera c shows at exposure te (s), the
    /// ghost seen while it is within l pixels at the image speed u (pixels / s). 0 where the exposure is unknown.
    #[inline]
    pub fn d_model(&self, c: usize, y: Real, te: f64, u: Real, kind: usize) -> Real {
        if !(te > 0.0) || !te.is_finite() {
            return 0.0;
        }
        let te = te as Real;
        let w = self.t0[c] + y.max(0.0).min(479.0) * self.trow;
        let e = self.eps[c];
        let d = e * w * (te + w) * 0.5 / (te + e * w);
        let l = self.ell[kind];
        let d = if l > 0.0 { d * smear_att(u * w / l, e * w / te) } else { d };
        let cap = self.cap[kind];
        if cap > 0.0 {
            let x = d * u / cap;
            d / (1.0 + x * x).sqrt()
        } else {
            d
        }
    }
    /// The time against the stamp at which the observation at pixel px is taken (s), and the model's D: the function
    /// to replace for another sensor. Now: PLS x D(row, exposure) + PLSTD, or (PLSRS) a plain rolling shutter's row time.
    #[inline]
    pub fn obs_time(&self, c: usize, px: &V2, te: f64, u: Real, kind: usize) -> (Real, Real) {
        if self.rs_row > 0.0 {
            return ((px.y - self.rs_mid) * self.rs_row + self.td, 0.0);
        }
        let dm = self.d_model(c, px.y, te, u, kind);
        (self.s * dm + self.td, dm)
    }
    /// exposure of camera c in frame `fid` (NaN: unknown)
    #[inline]
    pub fn te_of(&self, c: usize, fid: i32) -> f64 {
        if self.cams[c] && fid >= 0 && (fid as usize) < self.te[c].len() {
            self.te[c][fid as usize]
        } else {
            f64::NAN
        }
    }
    /// the body rate (rad/s) of frame `fid` at time d after its stamp: the gyroscope line of `rates`, compensated
    /// (`dg`: the gyroscope matrix state, zero if none), minus the bias
    #[inline]
    pub fn rate(&self, fid: i32, d: Real, dg: &M3, bg: &V3) -> V3 {
        rate_at(&self.om, &self.al, self.alpha, fid, d, dg, bg)
    }
    /// the state x of a frame d seconds later, to first order: R Exp(w d), p + v d
    #[inline]
    pub fn shift_nav(x: &Nav, om: &V3, d: Real) -> Nav {
        let mut y = *x;
        y.r = x.r * exp_r(&(om * d));
        y.p = x.p + x.v * d;
        y
    }
}

/// what the front end needs of the model for the frame it works on (`photo::track::View::sh`)
#[derive(Clone, Debug)]
pub struct FrSh {
    pub fid: i32,
    /// body rate at the stamp (bias removed) and its derivative; velocity in the body frame
    pub om: V3,
    pub al: V3,
    pub vb: V3,
    pub te: [f64; MAXCAM],
    /// PLSINT > 0: the body's motion around the stamp from the inertial samples
    pub int: i32,
    pub tab: RsTab,
}
impl FrSh {
    #[inline]
    pub fn rate(&self, d: Real) -> V3 {
        self.om + self.al * (0.5 * d)
    }
    /// the state x of the frame d seconds after its stamp
    #[inline]
    pub fn nav(&self, x: &Nav, d: Real) -> Nav {
        if self.int == 0 {
            return Pls::shift_nav(x, &self.rate(d), d);
        }
        let (rm, u) = self.tab.pose(d);
        let mut y = *x;
        y.r = x.r * rm;
        y.p = x.p + x.r * u;
        y
    }
    /// a point of the body frame at stamp + d0 (homogeneous: xb = rho x point) in the body frame at stamp + d1
    #[inline]
    pub fn rel(&self, d0: Real, d1: Real, xb: &V3, rho: Real) -> V3 {
        if self.int == 0 {
            let dl = d1 - d0;
            return exp_r(&(-self.rate(d0 + d1) * dl)) * (xb - rho * self.vb * dl);
        }
        let (r0, u0) = self.tab.pose(d0);
        let (r1, u1) = self.tab.pose(d1);
        r1.transpose() * (r0 * xb + rho * (u0 - u1))
    }
}

impl Win {
    /// (front end) the model for the new frame f, None when the front end does not use it
    pub fn pls_frsh(&self, f: &Fr) -> Option<FrSh> {
        let p = &self.pls;
        if !(p.on && p.fe && (p.s != 0.0 || p.td != 0.0 || p.rs_row > 0.0)) {
            return None;
        }
        let dg = if self.x.comp_on() { self.x.v.dg } else { M3::zeros() };
        let om = p.rate(f.id, 0.0, &dg, &f.x.bg);
        let al = if p.alpha && f.id >= 0 && (f.id as usize) < p.al.len() { p.al[f.id as usize] } else { V3::zeros() };
        let tab = if p.int > 0 { self.pls_tab(f.id, &f.x) } else { RsTab::default() };
        Some(FrSh { fid: f.id, om, al, vb: f.x.r.transpose() * f.x.v, te: std::array::from_fn(|c| p.te_of(c, f.id)), int: p.int, tab })
    }
    /// (front end, PHXBLUR) the smear's inputs for the new frame f: from the row-time model when it is set up (the
    /// numbers `pls_frsh` gives), else from the data loaded for PHXBLUR alone; None without either
    pub fn xb_frsh(&self, f: &Fr) -> Option<XbSh> {
        let p = &self.pls;
        let dg = if self.x.comp_on() { self.x.v.dg } else { M3::zeros() };
        if p.on {
            return Some(XbSh { om: p.rate(f.id, 0.0, &dg, &f.x.bg), te: std::array::from_fn(|c| p.te_of(c, f.id)) });
        }
        let x = &p.xb;
        if !x.on {
            return None;
        }
        let te = std::array::from_fn(|c| if c < x.te.len() && f.id >= 0 && (f.id as usize) < x.te[c].len() { x.te[c][f.id as usize] } else { f64::NAN });
        Some(XbSh { om: rate_at(&x.om, &x.al, p.alpha, f.id, 0.0, &dg, &f.x.bg), te })
    }
    /// The body's motion around the stamp of frame `fid` (state x: its biases, velocity, attitude) from the inertial
    /// samples, with the IMU matrices if they are states: THE table of the frame (timing.rs `frame_tab`: the samples
    /// of the union of the cameras' windows; the grid of the means over the ghost's interval, Timing::grid, only where
    /// it is used: PLSINT=2, PLSCMP)
    #[inline]
    pub fn pls_tab(&self, fid: i32, x: &Nav) -> RsTab {
        self.frame_tab(fid, x)
    }
    /// (front end) time against the stamp of what pixel px of camera c shows, given its image speed u (pixels / s)
    #[inline]
    pub fn pls_d_px(&self, sh: &FrSh, c: usize, px: &V2, u: Real) -> Real {
        self.pls.obs_time(c, px, sh.te[c], u, 1).0
    }
    /// image displacement (units of z) of the observation of entry e between the stamp and tau later, from the
    /// body's motion `tab`: the point X0 = Rc q + rho tc of the body frame at the stamp is Rm' (X0 - rho u) at tau
    #[inline]
    pub fn pls_disp(&self, cam: usize, e: &PlsE, rho: Real, tab: &RsTab, tau: Real) -> V2 {
        let (rm, u) = tab.pose(tau);
        let rc = &self.rc[cam];
        let x0 = rc * e.q + rho * self.tc[cam];
        e.pi * (rc.transpose() * (rm.transpose() * (x0 - rho * u) - x0))
    }
    /// the ghost's mean displacement over [te/2, te/2 + w] times its weight eps w / (te + eps w): the centroid of
    /// what the row shows when the rate is not constant over the ghost's interval (no smear)
    pub fn pls_ghost_mean(&self, cam: usize, e: &PlsE, rho: Real, tab: &RsTab, te: f64) -> V2 {
        let pl = &self.pls;
        if !(te > 0.0) || !te.is_finite() {
            return V2::zeros();
        }
        let te = te as Real;
        let c = cam;
        let w = pl.t0[c] + e.px.y.max(0.0).min(479.0) * pl.trow;
        let (mr, mu) = tab.mean(0.5 * te, 0.5 * te + w);
        let rc = &self.rc[cam];
        let x0 = rc * e.q + rho * self.tc[cam];
        e.pi * (rc.transpose() * (mr * x0 - x0 - rho * mu)) * (pl.eps[c] * w / (te + pl.eps[c] * w))
    }
    /// (PLSGDX<c>, PLSGDY<c>) the ghost's STATIC displacement `gd` (raw pixels) times its share of the light,
    /// eps w / (te + eps w), in units of z: through the two projections of the ray (numeric Jacobian of the pixel)
    pub fn pls_ghost_static(&self, cam: usize, e: &PlsE, te: f64) -> V2 {
        let pl = &self.pls;
        let known = te > 0.0 && te.is_finite();
        if !known && pl.gc[cam] == V2::zeros() {
            return V2::zeros();
        }
        let w = pl.t0[cam] + e.px.y.max(0.0).min(479.0) * pl.trow;
        let ep = pl.eps[cam] * pl.gd_k[cam];
        // (PLSGDC) without a known exposure only the constant part
        let mut g = if known { ep * w / (te as Real + ep * w) } else { 0.0 };
        if known && pl.gd_ref[cam] > 0.0 {
            g -= ep * w / (pl.gd_ref[cam] + ep * w);
        }
        let h: Real = 1e-3;
        let kb = &pl.kb[cam];
        let p0 = kb.proj(&e.q).0;
        let px = (kb.proj(&(e.q + V3::new(h, 0.0, 0.0))).0 - p0) / h;
        let py = (kb.proj(&(e.q + V3::new(0.0, h, 0.0))).0 - p0) / h;
        let det = px.x * py.y - py.x * px.y;
        if !(det.abs() > 1e-6) {
            return V2::zeros();
        }
        let dpx = pl.gd[cam] * g + pl.gc[cam];
        // d(ray x, y) = Jp^-1 dpx, Jp = [px py] (columns)
        let dq = V2::new(py.y * dpx.x - py.x * dpx.y, -px.y * dpx.x + px.x * dpx.y) / det;
        e.pi.fixed_columns::<2>(0) * dq
    }
    /// (PLSINT=2) the shift of the model (PLS = 1) from the ghost's path: the true exposure (weight te) is at the
    /// stamp's place, the ghost (weight eps w) is spread along the displacement s(tau), tau in [te/2, te/2 + w].
    /// Without smear: the centroid (`pls_ghost_mean`). With smear (l > 0): the place where the correlation of the
    /// image with a feature of autocorrelation R(x) = exp(-x^2 / 2 l^2) has its maximum next to the true image,
    /// found from there by the fixed point (mean shift over 16 pieces of the ghost's path)
    /// delta = sum eps dtau s_k R(delta - s_k) / (te R(delta) + sum eps dtau R(delta - s_k)); its first step with a
    /// long l is the centroid.
    pub fn pls_ghost(&self, cam: usize, e: &PlsE, rho: Real, tab: &RsTab, te: f64, kind: usize) -> V2 {
        let pl = &self.pls;
        let l = pl.ell[kind];
        if !(l > 0.0) {
            return self.pls_ghost_mean(cam, e, rho, tab, te);
        }
        if !(te > 0.0) || !te.is_finite() {
            return V2::zeros();
        }
        let te = te as Real;
        let c = cam;
        let w = pl.t0[c] + e.px.y.max(0.0).min(479.0) * pl.trow;
        let eps = pl.eps[c];
        const N: usize = 16;
        let mut sk = [V2::zeros(); N];
        for (k, s) in sk.iter_mut().enumerate() {
            *s = self.pls_disp(cam, e, rho, tab, 0.5 * te + (k as Real + 0.5) * w / N as Real);
        }
        let gk = eps * w / N as Real;
        let lz = l / pl.px_z;
        let i2 = 0.5 / (lz * lz);
        // (from the place of the true image: the maximum a matcher that starts there climbs to)
        let mut d = V2::zeros();
        for _ in 0..12 {
            let (mut num, mut den) = (V2::zeros(), te * (-d.norm_squared() * i2).exp());
            for s in sk.iter() {
                let rk = gk * (-(d - s).norm_squared() * i2).exp();
                num += s * rk;
                den += rk;
            }
            if !(den > 1e-200) {
                break;
            }
            d = num / den;
        }
        d
    }
    /// image velocity (units of z per second) of the observation z of camera `cam`: body rate om, velocity in the body
    /// frame vb, inverse depth rho along the optical axis
    #[inline]
    pub fn pls_flow(&self, cam: usize, z: &V2, om: &V3, vb: &V3, rho: Real) -> V2 {
        let q = self.cam.unproject(z);
        let mut pi = M23::zeros();
        self.cam.project(&q, Some(&mut pi));
        self.pls_flow_q(cam, &q, &pi, om, vb, rho)
    }
    /// the same with the ray q = (x, y, 1) of the observation and the Jacobian of the projection there
    #[inline]
    pub fn pls_flow_q(&self, cam: usize, q: &V3, pi: &M23, om: &V3, vb: &V3, rho: Real) -> V2 {
        let rc = &self.rc[cam];
        let xb = rc * q + rho * self.tc[cam];
        pi * (rc.transpose() * (-om.cross(&xb) - rho * vb))
    }
    /// the entry of an observation measured at z (factory model)
    pub fn pls_entry(&self, cam: usize, zm: &V2, w0: Real) -> PlsE {
        let q = self.cam.unproject(zm);
        let mut pi = M23::zeros();
        self.cam.project(&q, Some(&mut pi));
        let (px, _) = self.pls.kb[cam].proj(&q);
        PlsE { px, c: V2::zeros(), w0, d: 0.0, dm: 0.0, q, pi }
    }
    /// inverse depth (1/m, along the optical axis of camera `cam` of a frame at x) of a point that has a distance; 0:
    /// none (rotation only)
    pub fn pls_rho(&self, x: &Nav, cam: usize, p: &Pt) -> Real {
        // (PLSRHO=1, default: only a point whose distance is known (Win::mature); a point just triangulated can
        //  be metres off, and the translation part of its shift, d rho v, would be pixels of error. 0: any point
        //  that has been triangulated)
        if self.pls.no_trans || !(if self.pls.rho_mature { self.mature(p) } else { p.tri || p.a.nrows() > 0 }) || !(p.f[2] > 0.0) {
            return 0.0;
        }
        let xh = self.host_fr(p).map(|hf| &hf.x);
        let ca = match xh {
            Some(h) => h.p + h.r * self.tc[p.hcam],
            None => p.ca,
        };
        let body = (p.moved || self.cfg.body_chart || p.bc) && xh.is_some();
        let rw = if body { xh.unwrap().r * p.ra } else { p.ra };
        let b = x.r.transpose() * (rw * V3::new(p.f[0], p.f[1], 1.0) + p.f[2] * (ca - x.p));
        let q = self.rc[cam].transpose() * (b - p.f[2] * self.tc[cam]);
        if q.z > 1e-4 * q.norm() {
            (p.f[2] / q.z).max(0.0).min(self.cfg.rho_max)
        } else {
            0.0
        }
    }
    /// The shift of observation o of frame f (state x; `tab`: the body's motion around its stamp, PLSINT > 0) at the
    /// current estimates: (c, d, D of the model, weight factor, rho)
    pub fn pls_eval(&self, f: &Fr, x: &Nav, tab: &RsTab, o: &Ob, e: &PlsE, p: Option<&Pt>) -> (V2, Real, Real, Real, Real) {
        let pl = &self.pls;
        let rho = match p {
            Some(p) => self.pls_rho(x, o.cam, p),
            None => 0.0,
        };
        let dg = if self.x.comp_on() { self.x.v.dg } else { M3::zeros() };
        let vb = x.r.transpose() * x.v;
        let kind = pl.kind(o.id);
        let te = pl.te_of(o.cam, f.id);
        // (the image speed at the stamp: only the smear of the centroid time needs it)
        let u = if (pl.ell[kind] > 0.0 && pl.int < 2) || pl.cap[kind] > 0.0 { self.pls_flow_q(o.cam, &e.q, &e.pi, &pl.rate(f.id, 0.0, &dg, &x.bg), &vb, rho).norm() * pl.px_z } else { 0.0 };
        let (d, dm) = pl.obs_time(o.cam, &e.px, te, u, kind);
        let (mut c, cm) = if pl.int >= 2 && !(pl.rs_row > 0.0) {
            // the ghost's path: the model's shift, scaled; a uniform time on top is a displacement of its own
            let mut g = self.pls_ghost(o.cam, e, rho, tab, te, kind);
            if pl.cap[kind] > 0.0 {
                let x = g.norm() * pl.px_z / pl.cap[kind];
                g /= (1.0 + x * x).sqrt();
            }
            let mut c = g * pl.s;
            if pl.td != 0.0 {
                c += self.pls_disp(o.cam, e, rho, tab, pl.td);
            }
            (c, g.norm())
        } else if pl.int == 1 {
            let c = self.pls_disp(o.cam, e, rho, tab, d);
            let cm = if pl.wk > 0.0 && d != 0.0 { c.norm() * (dm / d).abs() } else { 0.0 };
            (c, cm)
        } else {
            let om = pl.rate(f.id, d, &dg, &x.bg);
            let fl = self.pls_flow_q(o.cam, &e.q, &e.pi, &om, &vb, rho);
            (fl * d, dm * fl.norm())
        };
        if pl.gd[o.cam] != V2::zeros() || pl.gc[o.cam] != V2::zeros() {
            // (PLSGD, PLSGDC; the weight and the time of the row stay the motion part's)
            c += self.pls_ghost_static(o.cam, e, te);
        }
        let wf = if pl.wk > 0.0 { 1.0 / (1.0 + (pl.wk * cm).powi(2)).sqrt() } else { 1.0 };
        (c, d, dm, wf, rho)
    }
    /// (PLSCMP) the shift of a new observation (PLS = 1, no smear) computed in all the ways, into the statistics
    fn pls_compare(&self, f: &Fr, tab: &RsTab, o: &Ob, e: &PlsE, p: Option<&Pt>, acc: &mut ([f64; 4], [f64; 4])) {
        let pl = &self.pls;
        let x = &f.x;
        let rho = match p {
            Some(p) => self.pls_rho(x, o.cam, p),
            None => 0.0,
        };
        let dg = if self.x.comp_on() { self.x.v.dg } else { M3::zeros() };
        let vb = x.r.transpose() * x.v;
        let te = pl.te_of(o.cam, f.id);
        let dm = pl.d_model(o.cam, e.px.y, te, 0.0, 0);
        // first order with the slope of the gyroscope line; constant rate; integrated; ghost mean
        let om = |d: Real, al: bool| {
            let mut w = pl.om[f.id as usize];
            if al {
                w += pl.al[f.id as usize] * (0.5 * d);
            }
            w + dg * w - x.bg
        };
        let c0 = self.pls_flow_q(o.cam, &e.q, &e.pi, &om(dm, true), &vb, rho) * dm;
        let cc = self.pls_flow_q(o.cam, &e.q, &e.pi, &om(dm, false), &vb, rho) * dm;
        let c1 = self.pls_disp(o.cam, e, rho, tab, dm);
        let c2 = self.pls_ghost_mean(o.cam, e, rho, tab, te);
        let v = [c1.norm(), (c1 - c0).norm(), (c1 - cc).norm(), (c2 - c1).norm()];
        for k in 0..4 {
            let a = f64::from(v[k] * pl.px_z);
            acc.0[k] += a * a;
            acc.1[k] = acc.1[k].max(a);
        }
    }
    /// The observations of a new frame f (not in the window yet; after `intr_new`) get their entries and are shifted.
    pub fn pls_new(&mut self, f: &mut Fr, pt: &BTreeMap<i32, Pt>) {
        if !self.pls.on {
            return;
        }
        f.pls.clear();
        f.pls.reserve(f.obs.len());
        let (mut n_te, mut c_sum, mut c_max, mut d_sum) = (0i64, 0.0f64, 0.0f64, 0.0f64);
        let tab = if self.pls.int > 0 || self.pls.cmp { self.pls_tab(f.id, &f.x) } else { RsTab::default() };
        let mut acc = ([0.0f64; 4], [0.0f64; 4]);
        let mut n_cmp = 0i64;
        for i in 0..f.obs.len() {
            let o = f.obs[i];
            // the pixel that was measured (with the factory model)
            let zm = self.x.z0(f, &o);
            let mut e = self.pls_entry(o.cam, &zm, o.w);
            // (rig.rs: a camera without the model, e.g. one at the moved pose, keeps its measurement: no shift)
            let (c, d, dm, wf, _) = if self.pls.cams[o.cam] { self.pls_eval(f, &f.x, &tab, &o, &e, pt.get(&o.id)) } else { (V2::zeros(), 0.0, 0.0, 1.0, 0.0) };
            if self.pls.cmp && self.pls.te_of(o.cam, f.id).is_finite() && f.id >= 0 && (f.id as usize) < self.pls.om.len() {
                self.pls_compare(f, &tab, &o, &e, pt.get(&o.id), &mut acc);
                n_cmp += 1;
            }
            e.c = c;
            e.d = d;
            e.dm = dm;
            f.pls.push(e);
            let o = &mut f.obs[i];
            o.pi = i as u32;
            o.z -= c;
            o.w = e.w0 * wf;
            if self.pls.te_of(o.cam, f.id).is_finite() {
                n_te += 1;
                let cn = f64::from(c.norm() * self.pls.px_z);
                c_sum += cn;
                c_max = c_max.max(cn);
                d_sum += f64::from(d);
            }
        }
        let pl = &mut self.pls;
        pl.n_obs += f.obs.len() as i64;
        pl.n_te += n_te;
        pl.c_sum += c_sum;
        pl.c_max = pl.c_max.max(c_max);
        pl.d_sum += d_sum;
        pl.cmp_n += n_cmp;
        for k in 0..4 {
            pl.cmp_ss[k] += acc.0[k];
            pl.cmp_max[k] = pl.cmp_max[k].max(acc.1[k]);
        }
    }
    /// observation k of frame fi was measured again (its `z` is the new measurement, shifted to the intrinsics): its
    /// pixel is taken again and its shift starts from zero (`pls_refresh` then sets it)
    pub fn pls_remeasured(&mut self, fi: usize, k: usize) {
        if !self.pls.on {
            return;
        }
        let o = self.fr[fi].obs[k];
        if o.pi == NOPLS {
            return;
        }
        // (the new measurement: the intrinsics entry if it has one; else `z` itself, which holds no shift now)
        let zm = if self.x.nk > 0 && o.gi != crate::calx::NOGZ { self.x.z0(&self.fr[fi], &o) } else { o.z };
        let w0 = self.fr[fi].pls[o.pi as usize].w0;
        let e = self.pls_entry(o.cam, &zm, w0);
        self.fr[fi].pls[o.pi as usize] = e;
    }
}

impl Brk {
    /// Every raw observation of the window shifted with the current estimates (frames, points, biases): before a
    /// solve and before a slide.
    pub fn pls_refresh(&mut self) {
        if !self.w.pls.on {
            return;
        }
        let mut buf: Vec<(V2, Real, Real, Real)> = Vec::new();
        for fi in 0..self.w.fr.len() {
            buf.clear();
            {
                let w = &self.w;
                let f = &w.fr[fi];
                if f.pls.is_empty() {
                    continue;
                }
                let tab = if w.pls.int > 0 { w.pls_tab(f.id, &f.x) } else { RsTab::default() };
                for o in &f.obs {
                    if o.pi == NOPLS || o.id < 0 || !w.pls.cams[o.cam] {
                        buf.push((V2::zeros(), 0.0, 0.0, 1.0));
                        continue;
                    }
                    let e = &f.pls[o.pi as usize];
                    let (c, d, dm, wf, _) = w.pls_eval(f, &f.x, &tab, o, e, self.pt.get(&o.id));
                    buf.push((c, d, dm, wf));
                }
            }
            let f = &mut self.w.fr[fi];
            for (k, o) in f.obs.iter_mut().enumerate() {
                if o.pi == NOPLS || o.id < 0 || !self.w.pls.cams[o.cam] {
                    continue;
                }
                let e = &mut f.pls[o.pi as usize];
                let (c, d, dm, wf) = buf[k];
                o.z += e.c - c;
                o.w = e.w0 * wf;
                e.c = c;
                e.d = d;
                e.dm = dm;
            }
        }
    }
    /// PLSLOG: one record of 20 f32 per observation the newest frame ends with (after its solve and gate):
    /// frame, id, camera, kind (0 corner track, 1 photometric), pixel x, y, exposure (ms), D of the model (ms), time
    /// applied (ms), image speed (px/ms), flow x, y (px/ms), residual predicted - observed x, y (px, as the estimator
    /// has it: the shift applied), inverse depth (1/m), flags (1 the point has rows, 2 it has a distance, 4 it is in
    /// the solve, 8 this frame is its host), flow of the rotation alone x, y (px/ms), |body rate| (rad/s), weight.
    /// Pixels here are units of z times `px_z` (the ideal camera's pixels).
    pub fn pls_log_frame(&mut self) {
        if self.w.pls.log.is_none() || self.w.fr.is_empty() {
            return;
        }
        let h = self.w.fr.back().unwrap();
        if self.w.pls.log_n > 1 && h.id % self.w.pls.log_n != 0 {
            return;
        }
        let mut out: Vec<u8> = Vec::with_capacity(80 * h.obs.len());
        {
            let w = &self.w;
            let pl = &w.pls;
            let dg = if w.x.comp_on() { w.x.v.dg } else { M3::zeros() };
            let om0 = pl.rate(h.id, 0.0, &dg, &h.x.bg);
            let vb0 = V3::zeros();
            let vbh = h.x.r.transpose() * h.x.v;
            let tab = if pl.int > 0 { w.pls_tab(h.id, &h.x) } else { RsTab::default() };
            for o in &h.obs {
                if o.pi == NOPLS || o.id < 0 || !pl.cams[o.cam] {
                    continue;
                }
                let p = match self.pt.get(&o.id) {
                    Some(p) => p,
                    None => continue,
                };
                // (PHW2: predicted - observed without the matrix)
                let r = match w.obs_r(&h.x, &o.no_m(), p, &p.f) {
                    Some(r) => r / o.w.max(crate::prec!(1e-300, 1e-30)),
                    None => continue,
                };
                let e = &h.pls[o.pi as usize];
                let (_, d, dm, _, rho) = w.pls_eval(h, &h.x, &tab, o, e, Some(p));
                let fl = w.pls_flow_q(o.cam, &e.q, &e.pi, &om0, &vbh, rho);
                let flr = w.pls_flow_q(o.cam, &e.q, &e.pi, &om0, &vb0, 0.0);
                let s = pl.px_z;
                let flags = (p.a.nrows() > 0) as i32 + 2 * (p.tri as i32) + 4 * ((p.act && (w.cfg.prob == 0 || p.adm)) as i32) + 8 * ((p.host == h.id) as i32);
                let rec: [f32; 20] = [
                    h.id as f32,
                    o.id as f32,
                    o.cam as f32,
                    pl.kind(o.id) as f32,
                    e.px.x as f32,
                    e.px.y as f32,
                    (pl.te_of(o.cam, h.id) * 1e3) as f32,
                    (dm * 1e3) as f32,
                    (d * 1e3) as f32,
                    (fl.norm() * s * 1e-3) as f32,
                    (fl.x * s * 1e-3) as f32,
                    (fl.y * s * 1e-3) as f32,
                    (r.x * s) as f32,
                    (r.y * s) as f32,
                    rho as f32,
                    flags as f32,
                    (flr.x * s * 1e-3) as f32,
                    (flr.y * s * 1e-3) as f32,
                    om0.norm() as f32,
                    o.w as f32,
                ];
                for v in rec {
                    out.extend_from_slice(&v.to_le_bytes());
                }
            }
        }
        if let Some(l) = self.w.pls.log.as_mut() {
            let _ = l.write_all(&out);
        }
    }
    /// at the end of a run
    pub fn pls_done(&mut self) {
        let pl = &mut self.w.pls;
        if !pl.on {
            return;
        }
        if let Some(l) = pl.log.as_mut() {
            let _ = l.flush();
        }
        let n = pl.n_te.max(1) as f64;
        eprintln!(
            "  PLS: observations {} (with exposure {}), mean time applied {} ms, mean |shift| {} px, largest {} px",
            pl.n_obs,
            pl.n_te,
            g6((1e3 * pl.d_sum / n) as Real),
            g6((pl.c_sum / n) as Real),
            g6(pl.c_max as Real)
        );
        if pl.cmp {
            let m = pl.cmp_n.max(1) as f64;
            let r = |k: usize| g6((pl.cmp_ss[k] / m).sqrt() as Real);
            let x = |k: usize| g6(pl.cmp_max[k] as Real);
            eprintln!(
                "  PLSCMP ({} observations; px, rms / largest): shift with the samples integrated {} / {}; minus first order with the slope of the rate {} / {}; minus constant rate {} / {}; ghost mean minus the displacement at the centroid time {} / {}",
                pl.cmp_n, r(0), x(0), r(1), x(1), r(2), x(2), r(3), x(3)
            );
        }
    }
}

/// Set up from the environment (main, after `photo_setup`); nothing when no switch is set. Err: exit code.
pub fn setup(e: &mut Brk, d: &Data, stamp: &[f64]) -> Result<(), i32> {
    let s = env("PLS", 0.0);
    let td = 1e-3 * env("PLSTD", 0.0);
    let wk = env("PLSW", 0.0);
    let logp = env_str("PLSLOG").filter(|p| !p.is_empty());
    if !crate::rig::pls_wanted() {
        xb_setup(e, d, stamp)?;
        return rn_setup(e, d, stamp);
    }
    // (rig.rs) the cameras of the model: the shift cameras with CAM<k>_PLS (by default cameras 0 and 1)
    let ncam = e.w.tm.n;
    let cams: Vec<usize> = (0..ncam).filter(|k| e.w.tm.c[*k].mode == crate::rig::TimeMode::Shift && crate::rig::cam_num(*k, "PLS", if *k < 2 { 1.0 } else { 0.0 }) > 0.0).collect();
    if !e.ph.kb_ok {
        eprintln!("PLS: PHCAL (camera calibration: the pixel row of an observation) not readable");
        return Err(1);
    }
    if e.w.cfg.lift {
        eprintln!("PLS: not with lifted points");
        return Err(1);
    }
    if crate::gpu::on() {
        eprintln!("PLS: not with GPU=1");
        return Err(1);
    }
    let dir = match env_str("PHDIR") {
        Some(d) => d,
        None => {
            eprintln!("PLS: PHDIR (the recording: cam0/expo.csv, cam1/expo.csv) not set");
            return Err(1);
        }
    };
    let rd = |k: &str, dflt: Real| {
        let v = env(k, dflt);
        if v > 1.0 {
            1.0 / v
        } else {
            v
        }
    };
    let pl = &mut e.w.pls;
    pl.on = true;
    for &k in &cams {
        pl.cams[k] = true;
    }
    // PLSALL=1 (compatibility, off): every camera's observations go through the model's evaluation, as the
    // estimator did before the general rig, where a camera without exposures got a shift at time PLSTD (0: a zero shift, except where the motion
    // table is evaluated beyond its samples: the last frame of a run, rounding level; report/general_rig.md)
    if env("PLSALL", 0.0) > 0.0 {
        for k in 0..ncam {
            pl.cams[k] = true;
        }
    }
    pl.s = s;
    pl.td = td;
    pl.wk = wk;
    pl.eps[0] = rd("PLSEPS", 1.0 / 65.0);
    pl.eps[1] = rd("PLSEPS1", pl.eps[0]);
    pl.t0[0] = 1e-3 * env("PLST0", 1.0);
    pl.t0[1] = 1e-3 * env("PLST01", 1e3 * pl.t0[0]);
    for k in 2..MAXCAM {
        let v = crate::rig::cam_num(k, "PLSEPS", 1.0 / pl.eps[1]);
        pl.eps[k] = if v > 1.0 { 1.0 / v } else { v };
        pl.t0[k] = 1e-3 * crate::rig::cam_num(k, "PLST0", 1e3 * pl.t0[1]);
    }
    pl.trow = 1e-6 * env("PLSROW", 19.0);
    pl.ell[0] = env("PLSSMEAR", 0.0);
    pl.ell[1] = env("PLSSMEARP", pl.ell[0]);
    pl.rho_mature = env("PLSRHO", 1.0) > 0.0;
    pl.no_trans = env("PLSRHO", 1.0) > 1.5;
    pl.rho_t = f64::from(env("PLSRHOT", 0.0));
    pl.cap[0] = env("PLSCAP", 0.0);
    pl.cap[1] = env("PLSCAPP", pl.cap[0]);
    pl.fe = env("PLSFE", 1.0) > 0.0;
    pl.kb[0] = e.ph.kb[0];
    pl.kb[1] = e.ph.kb[1];
    for k in 2..ncam {
        if let Some(kb) = e.w.tm.c[k].kb {
            pl.kb[k] = kb;
        }
    }
    pl.id0 = e.ph.id0;
    pl.px_z = e.w.cam.sigma * pl.kb[0].fx / 300.0;
    for k in 0..MAXCAM {
        pl.gd[k] = V2::new(env(&format!("PLSGDX{}", k), 0.0), env(&format!("PLSGDY{}", k), 0.0));
        pl.gd_ref[k] = 1e-3 * env(&format!("PLSGDREF{}", k), 0.0);
        pl.gd_k[k] = env(&format!("PLSGDK{}", k), 1.0);
        pl.gc[k] = V2::new(env(&format!("PLSGDCX{}", k), 0.0), env(&format!("PLSGDCY{}", k), 0.0));
        if pl.gc[k] != V2::zeros() {
            eprintln!("PLS: constant shift of camera {}: {} {} px (PLSGDCX{} PLSGDCY{}, experimental)", k, g6(pl.gc[k].x), g6(pl.gc[k].y), k, k);
        }
        if pl.gd[k] != V2::zeros() {
            eprintln!("PLS: static ghost displacement of camera {}: {} {} px (PLSGDX{} PLSGDY{}, experimental), reference exposure {} ms, weight factor {} (PLSGDK{})", k, g6(pl.gd[k].x), g6(pl.gd[k].y), k, k, g6(1e3 * pl.gd_ref[k]), g6(pl.gd_k[k]), k);
        }
    }
    let mut found = [0usize; MAXCAM];
    for &c in &cams {
        let ex = read_expo(&crate::rig::cam_str(c, "EXPO").unwrap_or_else(|| format!("{}/cam{}/expo.csv", dir, c)));
        let mut j = 0usize;
        pl.te[c].clear();
        for &t in stamp {
            while j + 1 < ex.len() && (ex[j + 1].0 - t).abs() <= (ex[j].0 - t).abs() {
                j += 1;
            }
            let ok = !ex.is_empty() && (ex[j].0 - t).abs() < 2e-3;
            pl.te[c].push(if ok { ex[j].1 } else { f64::NAN });
            found[c] += ok as usize;
        }
    }
    let (om, al) = rates(&d.imu, 5e-3);
    pl.om = om;
    pl.al = al;
    pl.int = env("PLSINT", 1.0) as i32;
    pl.alpha = env("PLSALPHA", 1.0) > 0.0;
    pl.half_b = 1e-3 * f64::from(env("PLSHALFB", 6.0));
    pl.half_a = 1e-3 * f64::from(env("PLSHALF", 20.0));
    pl.rs_row = 1e-6 * env("PLSRS", 0.0);
    pl.rs_mid = env("PLSRSMID", 239.5);
    pl.cmp = env("PLSCMP", 0.0) > 0.0;
    // the samples around each frame's stamp: those of the frame's table (timing.rs: the union of the cameras'
    // windows, which holds this model's [-PLSHALFB, PLSHALF]); the grid of the means where it is used
    let (int, cmp, half_a) = (pl.int, pl.cmp, pl.half_a);
    if e.w.tm.seg_b.len() != d.imu.len() || e.w.tm.half_b < pl.half_b || e.w.tm.half_a < pl.half_a {
        eprintln!("PLS: the motion tables of the frames do not cover the model's interval (CAM<k>_TIME=shift for its cameras)");
        return Err(1);
    }
    e.w.tm.grid = if int >= 2 || cmp { half_a as Real } else { 0.0 };
    let pl = &mut e.w.pls;
    if let Some(p) = logp {
        pl.log = std::fs::File::create(p).ok().map(std::io::BufWriter::new);
        pl.log_n = (env("PLSLOGN", 1.0) as i32).max(1);
    }
    let fnd: String = cams.iter().map(|c| format!(" cam{} {}", c, found[*c])).collect();
    eprintln!(
        "PLS: scale {} eps 1/{} 1/{} t0 {} {} ms row {} us td {} ms smear {} {} px cap {} {} px weight {} front end {} integration {} (interval -{} .. {} ms){}; frames with exposure{} of {}",
        g6(pl.s),
        g6(1.0 / pl.eps[0]),
        g6(1.0 / pl.eps[1]),
        g6(1e3 * pl.t0[0]),
        g6(1e3 * pl.t0[1]),
        g6(1e6 * pl.trow),
        g6(1e3 * pl.td),
        g6(pl.ell[0]),
        g6(pl.ell[1]),
        g6(pl.cap[0]),
        g6(pl.cap[1]),
        g6(pl.wk),
        pl.fe as i32,
        pl.int,
        g6(1e3 * pl.half_b as Real),
        g6(1e3 * pl.half_a as Real),
        if pl.rs_row > 0.0 { format!(" rolling shutter {} us/row", g6(1e6 * pl.rs_row)) } else { String::new() },
        fnd,
        stamp.len()
    );
    if cams.iter().all(|c| found[*c] == 0) && s != 0.0 {
        eprintln!("PLS: no exposure found ({}/cam0/expo.csv: tools/lamaria_expo.py or lamaria_vrs.py --no-images)", dir);
        return Err(1);
    }
    if e.ph.mode != 0 && e.ph.o.xblur {
        if found[0] + found[1] == 0 {
            eprintln!("PHXBLUR: no exposure of camera 0 or 1 ({}/cam0/expo.csv, cam1/expo.csv): the cross-blurred alignment needs them", dir);
            return Err(1);
        }
        eprintln!("PHXBLUR: smear data from the row-time model (its exposures and gyroscope rates)");
    }
    if e.ph.mode != 0 && e.ph.rn.on && found[0] + found[1] == 0 {
        eprintln!("PHRENEW: no exposure of camera 0 or 1 ({}/cam0/expo.csv, cam1/expo.csv): the renewal of templates needs the smear of every image", dir);
        return Err(1);
    }
    Ok(())
}

/// (PHXBLUR=1 with no PLS switch) the smear's inputs alone: the exposures of cameras 0 and 1 matched to the frames
/// (`$PHDIR/cam<k>/expo.csv` or `CAM<k>_EXPO`, as the row-time model reads them) and the gyroscope line at each
/// frame's time (`rates`). Nothing of the row-time model is set up (`Pls::on` stays false: no shift, no shifted
/// prediction). Without exposures the run stops: the alignment would silently be the plain one.
fn xb_setup(e: &mut Brk, d: &Data, stamp: &[f64]) -> Result<(), i32> {
    // (KFSHARP, kfsharp.rs: the predicted smear of the keyframe decision needs the same inputs)
    let xb = e.ph.mode != 0 && e.ph.o.xblur;
    let kfs = crate::kfsharp::wanted();
    if !xb && !kfs {
        return Ok(());
    }
    let who = if xb { "PHXBLUR" } else { "KFSHARP" };
    let dir = env_str("PHDIR").unwrap_or_default();
    let mut x = XbData { on: true, te: vec![Vec::new(); 2], ..Default::default() };
    let mut found = [0usize; 2];
    let mut paths = Vec::new();
    for c in 0..2 {
        let path = crate::rig::cam_str(c, "EXPO").unwrap_or_else(|| format!("{}/cam{}/expo.csv", dir, c));
        let ex = read_expo(&path);
        paths.push(path);
        let mut j = 0usize;
        for &t in stamp {
            while j + 1 < ex.len() && (ex[j + 1].0 - t).abs() <= (ex[j].0 - t).abs() {
                j += 1;
            }
            let ok = !ex.is_empty() && (ex[j].0 - t).abs() < 2e-3;
            x.te[c].push(if ok { ex[j].1 } else { f64::NAN });
            found[c] += ok as usize;
        }
    }
    if found[0] + found[1] == 0 {
        eprintln!("{}: no exposure of camera 0 or 1 ({}, {}; PHDIR={}): {} needs the exposure of every image (cam<k>/expo.csv: tools/lamaria_expo.py, or CAM<k>_EXPO=<csv t_ns,exposure_s>)", who, paths[0], paths[1], dir, if xb { "the cross-blurred alignment" } else { "the predicted smear" });
        return Err(1);
    }
    let (om, al) = rates(&d.imu, 5e-3);
    x.om = om;
    x.al = al;
    e.w.pls.alpha = env("PLSALPHA", 1.0) > 0.0;
    e.w.pls.xb = x;
    eprintln!("{}: smear data alone (the row-time model off): exposures loaded for {}, frames with exposure cam0 {} cam1 {} of {}; rates from the gyroscope", who, if xb && kfs { "PHXBLUR and KFSHARP" } else { who }, found[0], found[1], stamp.len());
    Ok(())
}

/// (PHRENEW with no PLS switch, when `xb_setup` loaded nothing) the smear's inputs alone, as `xb_setup` loads them:
/// the exposures of cameras 0 and 1 matched to the frames and the gyroscope line. Without exposures the run stops.
fn rn_setup(e: &mut Brk, d: &Data, stamp: &[f64]) -> Result<(), i32> {
    if e.ph.mode == 0 || !e.ph.rn.on || e.w.pls.xb.on {
        return Ok(());
    }
    let dir = env_str("PHDIR").unwrap_or_default();
    let mut x = XbData { on: true, te: vec![Vec::new(); 2], ..Default::default() };
    let mut found = [0usize; 2];
    for c in 0..2 {
        let ex = read_expo(&crate::rig::cam_str(c, "EXPO").unwrap_or_else(|| format!("{}/cam{}/expo.csv", dir, c)));
        let mut j = 0usize;
        for &t in stamp {
            while j + 1 < ex.len() && (ex[j + 1].0 - t).abs() <= (ex[j].0 - t).abs() {
                j += 1;
            }
            let ok = !ex.is_empty() && (ex[j].0 - t).abs() < 2e-3;
            x.te[c].push(if ok { ex[j].1 } else { f64::NAN });
            found[c] += ok as usize;
        }
    }
    if found[0] + found[1] == 0 {
        eprintln!("PHRENEW: no exposure of camera 0 or 1 (PHDIR={}: cam<k>/expo.csv, or CAM<k>_EXPO): the renewal of templates needs the smear of every image", dir);
        return Err(1);
    }
    let (om, al) = rates(&d.imu, 5e-3);
    x.om = om;
    x.al = al;
    e.w.pls.alpha = env("PLSALPHA", 1.0) > 0.0;
    e.w.pls.xb = x;
    eprintln!("PHRENEW: smear data alone (the row-time model off), frames with exposure cam0 {} cam1 {} of {}; rates from the gyroscope", found[0], found[1], stamp.len());
    Ok(())
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::cam::Camera;
    use crate::config::Config;
    use crate::points::Data;

    /// (PHXBLUR) the smear's inputs and segment of a frame are the same numbers with the row-time model set up and
    /// with the data loaded for PHXBLUR alone, from the same gyroscope line and exposures, for every frame state
    #[test]
    fn xb_smear_same_with_and_without_pls() {
        let mut d = Data::default();
        d.cam = Camera { kb: true, sigma: 300.0 * 0.3 / 241.6 };
        d.rc[0] = exp_r(&V3::new(0.3, -1.2, 0.4));
        d.rc[1] = exp_r(&V3::new(-0.2, 1.1, 0.3));
        let mut a = Win::new(&d, Config::defaults(), Inertial::new(9.81));
        let mut b = Win::new(&d, Config::defaults(), Inertial::new(9.81));
        let n = 5;
        let om: Vec<V3> = (0..n).map(|i| V3::new(0.8 - 0.3 * i as Real, -2.0 + 0.1 * i as Real, 1.1)).collect();
        let al: Vec<V3> = (0..n).map(|i| V3::new(3.0, -1.0 * i as Real, 0.5)).collect();
        let te: Vec<f64> = (0..n).map(|i| if i == 2 { f64::NAN } else { 1e-3 * (2.0 + 3.0 * i as f64) }).collect();
        // (a) the row-time model set up (on, its cameras 0 and 1, exposures and gyroscope line)
        a.pls.on = true;
        a.pls.cams[0] = true;
        a.pls.cams[1] = true;
        a.pls.te[0] = te.clone();
        a.pls.te[1] = te.iter().map(|t| 0.5 * t).collect();
        a.pls.om = om.clone();
        a.pls.al = al.clone();
        // (b) the data for PHXBLUR alone
        b.pls.xb = XbData { on: true, te: vec![a.pls.te[0].clone(), a.pls.te[1].clone()], om, al };
        let mut kb = Kb { fx: 241.6, fy: 241.6, cx: 320.0, cy: 240.0, ..Default::default() };
        kb.k = [0.02, -0.01, 0.003, 0.0];
        for id in 0..n as i32 {
            let mut f = crate::points::Fr { id, ..Default::default() };
            f.x.bg = V3::new(0.01, -0.02, 0.005 * id as Real);
            let (sa, sb) = (a.xb_frsh(&f).expect("a"), b.xb_frsh(&f).expect("b"));
            assert_eq!(sa.om, sb.om, "frame {}", id);
            assert!((0..2).all(|c| sa.te[c] == sb.te[c] || (sa.te[c].is_nan() && sb.te[c].is_nan())), "frame {}", id);
            // the model's own FrSh (what the smear read before) gives the same rate
            a.pls.s = 1.0;
            a.pls.int = 0;
            let fs = a.pls_frsh(&f).expect("frsh");
            assert_eq!(fs.om, sa.om);
            for c in 0..2 {
                for px in [V2::new(100.0, 80.0), V2::new(320.0, 240.0), V2::new(500.0, 400.0)] {
                    let ga = smear_seg(&kb, &a.rc[c], &sa.om, sa.te[c], c, &px);
                    let gb = smear_seg(&kb, &b.rc[c], &sb.om, sb.te[c], c, &px);
                    assert_eq!(ga, gb, "frame {} camera {}", id, c);
                    assert_eq!(ga.is_some(), id != 2, "frame {} camera {}", id, c);
                    if let Some(g) = ga {
                        assert!(g.norm() > 0.01, "frame {}: segment {}", id, g);
                    }
                }
            }
        }
        // nothing without either
        let c = Win::new(&d, Config::defaults(), Inertial::new(9.81));
        assert!(c.xb_frsh(&crate::points::Fr::default()).is_none());
    }
    /// the shift d zdot against the observation predicted from the pose propagated by d (the model as stated)
    #[test]
    fn shift_is_the_propagated_pose() {
        let mut d = Data::default();
        d.cam = Camera { kb: true, sigma: 300.0 * 0.3 / 241.6 };
        d.rc[0] = exp_r(&V3::new(0.3, -1.2, 0.4));
        d.tc[0] = V3::new(0.05, -0.02, 0.01);
        let w = Win::new(&d, Config::defaults(), Inertial::new(9.81));
        let mut x = Nav::default();
        x.r = exp_r(&V3::new(0.2, 0.1, -0.5));
        x.p = V3::new(1.0, 2.0, 0.5);
        x.v = V3::new(1.2, -0.4, 0.1);
        let om = V3::new(0.8, -2.0, 1.1);
        for (k, pw) in [V3::new(3.0, 4.0, 1.0), V3::new(1.5, 3.0, 0.2), V3::new(-2.0, 6.0, 2.0), V3::new(2.0, 2.5, 3.0)].iter().enumerate() {
            let cam_pt = |x: &Nav| w.rc[0].transpose() * (x.r.transpose() * (pw - x.p) - w.tc[0]);
            let q = cam_pt(&x);
            if !(q.z > 0.1) {
                continue;
            }
            let z = w.cam.project(&q, None);
            let dt = 3e-3;
            let z1 = w.cam.project(&cam_pt(&Pls::shift_nav(&x, &om, dt)), None);
            let fl = w.pls_flow(0, &z, &om, &(x.r.transpose() * x.v), 1.0 / q.z);
            let err = (z1 - (z + fl * dt)).norm();
            // (units of z are 0.3 px: second order in d, below 0.01 px at 3 ms and 2.5 rad/s)
            assert!(err < 0.03, "point {}: first-order error {} units of z, shift {}", k, err, (fl * dt).norm());
            assert!((fl * dt).norm() > 1.0);
        }
    }
    #[test]
    fn d_of_the_model() {
        let p = Pls::default();
        // exposure.md 9.4, model row (eps 1/65, t0 1 ms, t_e 0.04 ms): +0.65 / +1.91 / +3.31 ms in the middle of the
        // three row thirds; negligible at 14 ms
        let (top, mid, bot3) = (p.d_model(0, 80.0, 4e-5, 0.0, 0), p.d_model(0, 240.0, 4e-5, 0.0, 0), p.d_model(0, 400.0, 4e-5, 0.0, 0));
        assert!((top - 0.65e-3).abs() < 5e-5 && (mid - 1.91e-3).abs() < 5e-5 && (bot3 - 3.31e-3).abs() < 5e-5, "{} {} {}", top, mid, bot3);
        let bot = p.d_model(0, 479.0, 4e-5, 0.0, 0);
        assert!(bot > 3.9e-3 && bot < 4.1e-3, "{}", bot);
        assert!(p.d_model(0, 479.0, 14e-3, 0.0, 0) < 1.5e-4);
        assert_eq!(p.d_model(0, 100.0, f64::NAN, 0.0, 0), 0.0);
        let mut q = Pls::default();
        q.ell = [5.0, 2.0];
        // smear: at 2 px/ms the ghost of the bottom rows is spread over 20 px, ten correlation lengths
        assert!(q.d_model(0, 479.0, 4e-5, 2000.0, 1) < 0.1 * bot);
        assert!((q.d_model(0, 479.0, 4e-5, 1.0, 1) - bot).abs() < crate::tol(1e-6));
        // the factor solves its equation, is 1 without smear and 2 (1 + g) / s^2 far beyond the feature
        for &(s, g) in &[(0.3, 0.5), (1.0, 4.0), (2.5, 8.0), (6.0, 1.0)] {
            let a = smear_att(s, g);
            let x = a * g / (2.0 * (1.0 + g));
            let r = x - (g / (s * s)) * (1.0 - (-0.5 * s * s * (1.0 - 2.0 * x) as Real).exp());
            assert!(r.abs() < crate::tol(1e-9) && a > 0.0 && a <= 1.0, "s {} g {}: residual {} factor {}", s, g, r, a);
        }
        assert!((smear_att(1e-2, 3.0) - 1.0).abs() < 1e-3);
        assert!((smear_att(12.0, 3.0) - 2.0 * 4.0 / 144.0).abs() < crate::tol(1e-6));
    }
    /// the three ways of the shift agree where they must: constant rate and velocity (the integrated pose against
    /// first order, the ghost mean against the displacement at the centroid time, the smear's mode with a long
    /// correlation length against the centroid), and the integrated pose is the exactly propagated one
    #[test]
    fn integrated_motion_against_first_order() {
        let mut d = Data::default();
        d.cam = Camera { kb: true, sigma: 300.0 * 0.3 / 241.6 };
        d.rc[0] = exp_r(&V3::new(0.3, -1.2, 0.4));
        d.tc[0] = V3::new(0.05, -0.02, 0.01);
        let g = Inertial::new(9.81);
        let mut w = Win::new(&d, Config::defaults(), g);
        w.pls.px_z = 0.3;
        let mut x = Nav::default();
        x.r = exp_r(&V3::new(0.2, 0.1, -0.5));
        x.p = V3::new(1.0, 2.0, 0.5);
        x.v = V3::new(1.2, -0.4, 0.1);
        let om = V3::new(0.8, -2.0, 1.1);
        // a body that turns at a constant rate and does not accelerate: specific force -R(t)' g
        let mk = |t0: f64, n: usize| -> Vec<Imu> {
            (0..n)
                .map(|k| {
                    let tm = (t0 + (k as f64 + 0.5) * 1e-3) as Real;
                    Imu { w: om, a: (x.r * exp_r(&(om * tm))).transpose() * (-g.grav), dt: 1e-3 }
                })
                .collect()
        };
        let rt = x.r.transpose();
        let tab = RsTab::build(&mk(-6e-3, 6), &mk(0.0, 20), |im| (im.w, im.a), rt * x.v, rt * g.grav, 20e-3, 0.25e-3);
        // a point 3 m in front of the camera, off its axis
        let pw = x.p + x.r * (w.rc[0] * V3::new(0.9, -0.6, 3.0) + w.tc[0]);
        let cam_pt = |x: &Nav| w.rc[0].transpose() * (x.r.transpose() * (pw - x.p) - w.tc[0]);
        let q = cam_pt(&x);
        let z = w.cam.project(&q, None);
        let mut pi = M23::zeros();
        let qn = w.cam.unproject(&z);
        w.cam.project(&qn, Some(&mut pi));
        let e = PlsE { px: V2::new(300.0, 400.0), c: V2::zeros(), w0: 1.0, d: 0.0, dm: 0.0, q: qn, pi };
        let rho = 1.0 / q.z;
        let dt = 3e-3;
        // the exactly propagated pose (constant rate, constant velocity)
        let z1 = w.cam.project(&cam_pt(&Pls::shift_nav(&x, &om, dt)), None);
        let c1 = w.pls_disp(0, &e, rho, &tab, dt);
        let fl = w.pls_flow(0, &z, &om, &(rt * x.v), rho);
        // (units of z: 0.3 px; the table's position is exact to the midpoint rule, the projection is linearized)
        assert!((z1 - z - c1).norm() < 0.03, "integrated against exact {}", (z1 - z - c1).norm());
        assert!((c1 - fl * dt).norm() < 0.03 && c1.norm() > 1.0, "integrated against first order {}", (c1 - fl * dt).norm());
        // the ghost mean at constant rate is the displacement at the centroid time
        let te = 4e-5f64;
        let dm = w.pls.d_model(0, 400.0, te, 0.0, 0);
        let gm = w.pls_ghost_mean(0, &e, rho, &tab, te);
        let cd = w.pls_disp(0, &e, rho, &tab, dm);
        assert!((gm - cd).norm() < 0.02 * cd.norm(), "ghost mean {} against centroid time {}", gm.norm(), cd.norm());
        // the smear's mode: the centroid for a long correlation length, less for a short one
        w.pls.ell = [1e4, 1e4];
        let g0 = w.pls_ghost(0, &e, rho, &tab, te, 0);
        assert!((g0 - gm).norm() < 0.03 * gm.norm(), "{} {}", g0.norm(), gm.norm());
        w.pls.ell = [0.3, 0.3];
        let g1 = w.pls_ghost(0, &e, rho, &tab, te, 0);
        assert!(g1.norm() < 0.9 * gm.norm(), "{} {}", g1.norm(), gm.norm());
        // (PLSGD) the static displacement: the pixel of the shifted z is the pixel plus gd times the ghost's share
        w.pls.kb[0] = Kb { fx: 241.6, fy: 241.6, cx: 320.0, cy: 240.0, k: [0.02, -0.01, 0.0, 0.0], ..Kb::default() };
        w.pls.eps[0] = 1.0 / 89.0;
        w.pls.t0[0] = 0.35e-3;
        let px0 = w.pls.kb[0].proj(&qn).0;
        let es = PlsE { px: px0, ..e.clone() };
        assert!(w.pls_ghost_static(0, &es, te) == V2::zeros());
        w.pls.gd[0] = V2::new(-0.40, 0.22);
        let cs = w.pls_ghost_static(0, &es, te);
        let wr = w.pls.t0[0] + px0.y.max(0.0).min(479.0) * w.pls.trow;
        let gs = w.pls.eps[0] * wr / (te as Real + w.pls.eps[0] * wr);
        let px1 = w.pls.kb[0].proj(&w.cam.unproject(&(z + cs))).0;
        assert!((px1 - px0 - w.pls.gd[0] * gs).norm() < 2e-3 && gs > 0.3, "static ghost: {} px against {} (share {})", (px1 - px0).norm(), (w.pls.gd[0] * gs).norm(), gs);
        assert!(w.pls_ghost_static(0, &es, f64::NAN) == V2::zeros());
        // (PLSGDREF) at the reference exposure nothing; elsewhere the difference of the two shares
        w.pls.gd_ref[0] = te as Real;
        assert!(w.pls_ghost_static(0, &es, te).norm() < crate::tol(1e-12));
        let c2 = w.pls_ghost_static(0, &es, 2.0 * te);
        let g2 = w.pls.eps[0] * wr / (2.0 * te as Real + w.pls.eps[0] * wr) - gs;
        assert!((c2 - cs * (g2 / gs)).norm() < 1e-4 * cs.norm() && g2 < 0.0);
        w.pls.gd_ref[0] = 0.0;
        // (PLSGDK) the share with the weight times the factor
        w.pls.gd_k[0] = 0.35;
        let c3 = w.pls_ghost_static(0, &es, te);
        let g3 = 0.35 * w.pls.eps[0] * wr / (te as Real + 0.35 * w.pls.eps[0] * wr);
        assert!((c3 - cs * (g3 / gs)).norm() < 1e-4 * cs.norm() && g3 < gs);
        w.pls.gd_k[0] = 1.0;
        // (PLSGDC) a constant on top: the same at every exposure, alone without one
        w.pls.gc[0] = V2::new(0.15, 0.08);
        let c4 = w.pls_ghost_static(0, &es, te);
        let px4 = w.pls.kb[0].proj(&w.cam.unproject(&(z + c4))).0;
        assert!((px4 - px0 - w.pls.gd[0] * gs - w.pls.gc[0]).norm() < 2e-3, "constant shift: {}", (px4 - px0).norm());
        let c5 = w.pls_ghost_static(0, &es, f64::NAN);
        assert!((c5 - (c4 - cs)).norm() < 1e-4 * c5.norm() && c5.norm() > 0.0);
        w.pls.gc[0] = V2::zeros();
        // the front end's pose and its relative motion: the same body
        let sh = FrSh { fid: 0, om, al: V3::zeros(), vb: rt * x.v, te: [te; crate::MAXCAM], int: 1, tab: tab.clone() };
        let y = sh.nav(&x, dt);
        let ye = Pls::shift_nav(&x, &om, dt);
        assert!((y.r - ye.r).norm() < crate::tol(1e-9) && (y.p - ye.p).norm() < 1e-7);
        let xb = V3::new(0.2, 0.5, 1.0);
        let r0 = sh.rel(1e-3, 3e-3, &xb, 0.5);
        let sh0 = FrSh { int: 0, ..sh.clone() };
        assert!((r0 - sh0.rel(1e-3, 3e-3, &xb, 0.5)).norm() < 1e-5);
    }
    #[test]
    fn rates_of_a_ramp() {
        // gyroscope rate 1 + 20 t about x, sampled at 1 kHz in packets of 100: the line at each frame
        let mut imu: Vec<Vec<Imu>> = vec![Vec::new()];
        for i in 1..4 {
            let mut pk = Vec::new();
            for k in 0..100 {
                let t = (i - 1) as f64 * 0.1 + (k as f64 + 0.5) * 1e-3;
                pk.push(Imu { a: V3::zeros(), w: V3::new((1.0 + 20.0 * t) as Real, 0.0, 0.0), dt: 1e-3 });
            }
            imu.push(pk);
        }
        let (om, al) = rates(&imu, 5e-3);
        assert!((om[1].x - 3.0).abs() < crate::tol(1e-9) && (al[1].x - 20.0).abs() < crate::tol(1e-6), "{} {}", om[1].x, al[1].x);
        assert!((om[2].x - 5.0).abs() < crate::tol(1e-9));
    }
}
