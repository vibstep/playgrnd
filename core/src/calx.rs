//! Calibration states beyond the camera extrinsics: camera intrinsics, IMU matrices, time offsets.
//!
//! Blocks of CAL, in the order of their dense columns (behind the extrinsics r0 t0 r1 t1 of cal.rs):
//!
//!   i0 i1 (i2)   intrinsics of camera k: deviations of the parameters of its model (`srif-models::camera`: Aria
//!                Fisheye624 f cx cy k0..k5 p0 p1 s0..s3 with PHARIA=1, otherwise Kannala-Brandt fx fy cx cy k0..k3)
//!                from the factory values of PHCAL. CALINT selects the parameters: `f` focal length(s), `fc` focal and
//!                principal point, `all` (default), or a list of indices `0,1,2,5`. The estimator works on whitened
//!                ideal image coordinates z, the pixel unprojected with the factory model; a change dK of the
//!                intrinsics is a shift of the observation, to first order:
//!                    z(K0 + dK) = z(K0) + Gz dK,   Gz = -(d pixel / d z)^-1 (d pixel / d K).
//!                Gz depends on a position in the image and on the factory model only: it is taken at the predicted
//!                position of the observation (CALINTAT=1, see `CalX::at_pred` for why not at the measured one) when
//!                the observation joins its frame, and kept with it (`Fr::gz`: per observation [z(K0) (2) | Gz (2 x nk)],
//!                `Ob::gi` the index); `Ob::z` always holds the shifted observation, set again whenever dK changes
//!                (`intr_refresh`), so that everything that reads an observation (residuals, gating, depth
//!                initialization, the vector kernels) is the code it was. Jacobian of a residual w (pi(q) - z) on dK:
//!                -w Gz, the same at every estimate (the model is linear in dK: nothing to freeze for FEJ).
//!                Priors and walks as VI-BA: CALINP 1 px, CALIND 1e-3, CALINPRW 1e-3 px/sqrt(s), CALINDRW 1e-5/sqrt(s).
//!   gm am        IMU matrices on top of the factory rectification of the samples: w = (I + Dg) w_in - bg,
//!                a = (I + Da) a_in - ba; Dg general (9 columns, row-major), Da upper triangular (6 columns: diagonal,
//!                (0,1), (0,2), (1,2)): I + D = S_batch^-1 S_factory in VI-BA's convention. Priors CALSC 1e-3 (scales;
//!                gyroscope: CALGSC), CALNO 3.49e-3 (the rest), walks CALSCRW 1e-5, CALNORW 1e-6 per sqrt(s).
//!   td ta        time offsets (s): the state at image time t is propagated with the gyroscope signal over
//!                [t0 + td, t1 + td] and the accelerometer signal over [t0 + td + ta, t1 + td + ta] of the sample
//!                stamps (`srif-models::imu::slice_samples`). They need the raw samples: IMURAW=<csv: t[ns], w, a>
//!                (default with td / ta in CAL: $PHDIR/imu0/data.csv). With IMURAW the inertial segments of every
//!                factor are cut from the raw samples (at td = ta = 0: the segments of the tracks file to rounding)
//!                and cut again whenever the offsets change. Priors CALTD, CALTA 1e-3 s, walks CALTDRW, CALTARW 1e-5.
//!
//! The camera columns (extrinsics, intrinsics: the first `n_cal_p`) are local columns of the points; the IMU columns
//! reach the points only through their prior rows. The inertial factor's columns on [Dg | Da | td | ta] are minus
//! the whitened sensitivity of the prediction, carried along the segments by the exact recursion
//! G <- F G + Bw dw/dc + Ba da/dc (+ d step / d dt for td), Bw, Ba = minus the bias columns of the step's matrix.
//! With FEJ they are taken at the linearization points of the two frames and the current calibration.
use crate::Real;
use crate::cam::Camera as Ideal;
use crate::config::{env, env_str};
use crate::fmt::{atof, g6};
use crate::mat::*;
use crate::nav::*;
use crate::points::{Fr, Ob, Win};
use nalgebra::{Matrix2, SMatrix};
use srif_models::camera::{Camera as KCam, CameraModel, MAX_PARAMS};
use srif_models::imu::{slice_samples, ImuSample};
use std::sync::Arc;

/// most intrinsic parameters of a camera
pub const NKMAX: usize = MAX_PARAMS;
/// columns of the inertial calibration: Dg (9), Da (6), td, ta
/// the columns of [Dg | Da | td | ta] (17) and of the further fields of the RC model (gs g2 ao gn an,
/// `pre::factor::NEXT`)
pub const NIC0: usize = 17;
pub const NIC: usize = NIC0 + crate::pre::factor::NEXT;
/// `Ob::gi` of an observation without an entry in its frame's `gz`
pub const NOGZ: u32 = u32::MAX;
/// Jacobian of an inertial factor on the inertial calibration
pub type MIC = SMatrix<Real, 15, NIC>;
/// (row, column) of the entries of Da in the order of its columns
pub const DA_RC: [(usize, usize); 6] = [(0, 0), (1, 1), (2, 2), (0, 1), (0, 2), (1, 2)];

/// the values of the states (what a refused step restores)
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct CalVals {
    /// deviations of the intrinsics from the factory values, in the model's parameter order
    pub kd: [[Real; NKMAX]; crate::MAXCAM],
    pub dg: M3,
    pub da: M3,
    pub td: Real,
    pub ta: Real,
    /// (PREINT=1) the further fields of the RC model: gs g2 ao gn an (`pre::factor`)
    pub ext: [Real; crate::pre::factor::NEXT],
    /// (timing.rs) per camera: time offset and readout time (s)
    pub rs: [[Real; 2]; crate::MAXCAM],
}
impl Default for CalVals {
    fn default() -> Self {
        CalVals { kd: [[0.0; NKMAX]; crate::MAXCAM], dg: M3::zeros(), da: M3::zeros(), td: 0.0, ta: 0.0, ext: [0.0; crate::pre::factor::NEXT], rs: [[0.0, 5e-3]; crate::MAXCAM] }
    }
}
impl CalVals {
    /// entry j of [Dg (9) | Da (6) | td | ta]
    pub fn imu(&self, j: usize) -> Real {
        match j {
            0..=8 => self.dg[(j / 3, j % 3)],
            9..=14 => self.da[DA_RC[j - 9]],
            15 => self.td,
            16 => self.ta,
            _ => self.ext[j - NIC0],
        }
    }
    pub fn imu_add(&mut self, j: usize, d: Real) {
        match j {
            0..=8 => self.dg[(j / 3, j % 3)] += d,
            9..=14 => self.da[DA_RC[j - 9]] += d,
            15 => self.td += d,
            16 => self.ta += d,
            _ => self.ext[j - NIC0] += d,
        }
    }
}

pub struct CalX {
    pub v: CalVals,
    /// the leading calibration columns that observations involve (camera extrinsics and intrinsics): the local
    /// columns of a point
    pub n_cal_p: usize,
    /// estimated intrinsic parameters per camera (0: none), their indices in the model's parameter vector
    pub nk: usize,
    pub kidx: [usize; NKMAX],
    /// first dense column of the intrinsics of each camera, -1: not a variable
    pub cal_k: [i32; crate::MAXCAM],
    /// the factory models
    pub kcam: [Option<KCam>; crate::MAXCAM],
    /// CALINTAT (1): Gz of an observation is taken at its predicted position (from the estimates of frame and point:
    /// when it joins its frame, if its point has a distance, and again when it becomes rows), not at the measured
    /// one. At the measured position Gz holds the noise of the measurement it multiplies (errors in variables): the
    /// gradient on dK then has a mean, div_z(Gz) sigma^2 per observation, which for the focal length is 2 / f per
    /// observation, always of the same sign, against an information on f that is small once poses and points are
    /// eliminated. In the simulation (stereo, 0.3 px) that is +0.2 .. 0.4 px of focal length, 3 to 8 sigma (0: as
    /// that).
    pub at_pred: bool,
    /// first dense column of Dg (9), Da (6), td, ta; -1: not a variable
    pub cal_gm: i32,
    pub cal_am: i32,
    pub cal_td: i32,
    pub cal_ta: i32,
    /// first dense column of each further field (gs g2 ao gn an), -1: not a variable
    pub cal_ext: [i32; 5],
    /// (timing.rs) per camera: dense columns of the time offset and of the readout time (-1: constants; the same as
    /// `CamT::col`), their reference values, and whether the camera is the RGB camera of RGB=1 (its names tc, ro)
    pub cal_rs: [[i32; 2]; crate::MAXCAM],
    pub rs_ref: [[Real; 2]; crate::MAXCAM],
    pub rs_legacy: [bool; crate::MAXCAM],
    /// (dense column, column of [Dg | Da | td | ta]) of every inertial calibration column
    pub icols: Vec<(usize, usize)>,
    /// (IMURAW) the raw samples, and the time of every frame (by its id) on their clock
    pub raw: Arc<Vec<ImuSample>>,
    pub raw_on: bool,
    pub fr_t: Vec<f64>,
    /// CALRESET=<s> (0: off): once, when the run is s seconds old, the states of this module are given back the
    /// uncertainty of their priors (their values stay): what they took from the first seconds of a recording is
    /// forgotten. On the recordings the first 10 - 20 s leave them several prior sigmas away from where they end,
    /// with sigmas of a tenth of the prior's (the gyroscope bias moves by mrad/s in the first minutes, far more than
    /// its walk allows, and the scales absorb it); they then come back only as fast as their walks let them.
    pub reset_s: Real,
    pub reset_done: bool,
    pub t_first: f64,
    /// name of every calibration column (for the logs), its prior sigma and its walk per sqrt(s)
    pub names: Vec<String>,
    pub sg0: Vec<Real>,
    pub rw0: Vec<Real>,
    // ---- experiment switches of the thermal / start-up work (srif-cal; all off by default: see `setup_start`)
    /// CALMEAN=<file>: the mean of the states over time (a thermal model evaluated beforehand). Their priors and
    /// walks then hold for (value - mean(t)); the values follow the mean from frame to frame (`Win::calx_mean_to`).
    /// `mean_t`: times; `mean_v[row][k]`: mean of the dense column `mean_col[k]`; `mean_cur`: per calibration column,
    /// the mean the values now hold.
    pub mean_t: Vec<f64>,
    pub mean_v: Vec<Vec<Real>>,
    pub mean_col: Vec<usize>,
    pub mean_cur: Vec<Real>,
    pub mean_on: bool,
    /// CALOPEN=<s>, CALOPEN0=<a> (0.1): the states start (or leave CALHOLD) with a x the prior sigma and get the rest of
    /// the prior variance evenly over s seconds (`w_open`: the walk rows of that time). `open_from`: seconds into the
    /// run at which the opening starts (the end of CALHOLD).
    pub open_s: Real,
    pub open_from: Real,
    pub open_now: bool,
    pub w_open: M,
    /// rows of `cal_inflate` (empty: the diagonal of the prior sigmas, as before)
    pub w_infl: M,
    /// CALXCOV=1 (diagnostic): correlations of the states with the newest frame, printed with the sigmas
    pub xcov: bool,
    /// (srif-next) the time the clock of the calibration start counts from (CALHOLD, CALHOLDBG, CALHOLDMAX,
    /// CALMEANHOLD, CALOPEN, CALRESET): the first frame of the run, or with VIA the first solved frame (optimize.rs,
    /// `add_frame`; README.md "Order of the two start procedures")
    pub t_cal: f64,
    /// CALT0=1 (srif-next): the clock of the calibration start counts from the first frame also with VIA
    pub t_cal_first: bool,
    /// CALMEANHOLD=1: seconds (CALHOLD) during which the mean of CALMEAN is not applied; `mean_jumped`: it has been
    pub mean_wait: Real,
    pub mean_jumped: bool,
    /// CALHOLDBG=<rad/s>, CALHOLDMAX=<s> (30): the hold ends when the gyroscope bias has moved by less than this over
    /// the last second (`bg_hist`: time and bias of the solved frames of that second)
    pub hold_bg: Real,
    pub hold_max: Real,
    /// CALPIN with CALMEANHOLD: the end of the hold starts the mean and widens nothing
    pub pin_only: bool,
    pub bg_hist: std::collections::VecDeque<(f64, V3)>,
}
impl Default for CalX {
    fn default() -> Self {
        CalX {
            v: CalVals::default(),
            n_cal_p: 0,
            nk: 0,
            kidx: [0; NKMAX],
            cal_k: [-1; crate::MAXCAM],
            kcam: Default::default(),
            at_pred: true,
            cal_gm: -1,
            cal_am: -1,
            cal_td: -1,
            cal_ta: -1,
            cal_ext: [-1; 5],
            cal_rs: [[-1; 2]; crate::MAXCAM],
            rs_ref: [[0.0, 5e-3]; crate::MAXCAM],
            rs_legacy: [false; crate::MAXCAM],
            icols: Vec::new(),
            raw: Arc::new(Vec::new()),
            raw_on: false,
            fr_t: Vec::new(),
            reset_s: 0.0,
            reset_done: false,
            t_first: f64::NAN,
            names: Vec::new(),
            sg0: Vec::new(),
            rw0: Vec::new(),
            mean_t: Vec::new(),
            mean_v: Vec::new(),
            mean_col: Vec::new(),
            mean_cur: Vec::new(),
            mean_on: false,
            open_s: 0.0,
            open_from: 0.0,
            open_now: false,
            w_open: M::zeros(0, 0),
            w_infl: M::zeros(0, 0),
            xcov: false,
            t_cal: f64::NAN,
            t_cal_first: false,
            mean_wait: 0.0,
            mean_jumped: false,
            hold_bg: 0.0,
            hold_max: 30.0,
            pin_only: false,
            bg_hist: std::collections::VecDeque::new(),
        }
    }
}

/// the factory models of the cameras from the file PHCAL (two lines: 16 numbers of the Aria model with PHARIA=1,
/// otherwise 8 of Kannala-Brandt)
pub fn read_kcam(path: &str, aria: bool) -> Option<[Option<KCam>; crate::MAXCAM]> {
    let txt = std::fs::read_to_string(path).ok()?;
    let v: Vec<f64> = txt.split_ascii_whitespace().map_while(|t| t.parse::<f64>().ok()).collect();
    let n = if aria { 16 } else { 8 };
    if v.len() < 2 * n {
        return None;
    }
    let mut out: [Option<KCam>; crate::MAXCAM] = Default::default();
    for (c, o) in out.iter_mut().enumerate().take(2) {
        let s = &v[c * n..(c + 1) * n];
        *o = if aria { KCam::from_aria_cal(s).ok() } else { KCam::new(CameraModel::KannalaBrandtK3, s).ok() };
        o.as_ref()?;
    }
    Some(out)
}

/// the cameras of the simulation as real ones: the Aria model with the focal length of the simulation's ideal camera
/// (300) and the distortion of a pair of Aria glasses
pub fn sim_kcam() -> [Option<KCam>; crate::MAXCAM] {
    let a = [
        300.0, 0.0, 0.0, -0.0277656959374, 0.104661978063, -0.0752210023754, 0.0142486091331, 0.000849837046493, -0.000390872511726, 0.000328355030879, 0.000291278569013,
        -0.00114683973422, -0.000284116150359, -0.000549597781897, -6.06459582718e-05,
    ];
    let b = [
        300.0, 0.0, 0.0, -0.0245791421318, 0.096232156516, -0.0648259799537, 0.00796929207284, 0.00270299031129, -0.000601807467029, -0.000414483789051, -0.000352197590501,
        1.13235170126e-05, 0.000166325643815, 0.000944224743035, 8.498569573e-05,
    ];
    let ca = KCam::new(CameraModel::Fisheye624, &a).unwrap();
    let cb = KCam::new(CameraModel::Fisheye624, &b).unwrap();
    // (cameras 3 ..: the models of 0 and 1 by turns)
    std::array::from_fn(|c| Some(if c % 2 == 0 { ca.clone() } else { cb.clone() }))
}

/// numbers of a list separated by commas or blanks
pub fn num_list(s: &str) -> Vec<Real> {
    s.split(|c: char| c == ',' || c.is_ascii_whitespace()).filter(|t| !t.is_empty()).map(|t| atof(t) as Real).collect()
}

/// the raw samples of a file "t[ns],wx,wy,wz,ax,ay,az" (lines that do not start with a number are skipped); times in
/// seconds from `origin_s`
pub fn read_raw(path: &str, origin_s: i64) -> Result<Vec<ImuSample>, String> {
    let txt = std::fs::read(path).map_err(|e| format!("cannot read {}: {}", path, e))?;
    let txt = String::from_utf8_lossy(&txt);
    let mut out: Vec<ImuSample> = Vec::new();
    for ln in txt.lines() {
        let mut it = ln.split(',');
        let ns: i64 = match it.next().map(|t| t.trim().parse::<i64>()) {
            Some(Ok(v)) => v,
            _ => continue,
        };
        let mut x = [0.0f64; 6];
        let mut ok = true;
        for v in x.iter_mut() {
            match it.next().map(|t| t.trim().parse::<f64>()) {
                Some(Ok(y)) => *v = y,
                _ => ok = false,
            }
        }
        if !ok {
            continue;
        }
        // (whole seconds and the rest apart: the difference to the origin is exact)
        let t = (ns.div_euclid(1_000_000_000) - origin_s) as f64 + ns.rem_euclid(1_000_000_000) as f64 * 1e-9;
        if let Some(l) = out.last() {
            if !(t > l.t) {
                continue; // (a repeated or out-of-order stamp)
            }
        }
        out.push(ImuSample { t, gyro: nalgebra::Vector3::new(x[0], x[1], x[2]), accel: nalgebra::Vector3::new(x[3], x[4], x[5]) });
    }
    if out.len() < 2 {
        return Err(format!("{}: no samples", path));
    }
    Ok(out)
}

impl CalX {
    /// (timing.rs) some time state of a camera
    #[inline]
    pub fn rs_on(&self) -> bool {
        self.cal_rs.iter().any(|c| c[0] >= 0 || c[1] >= 0)
    }
    /// the name of the time state j (0 offset, 1 readout) of camera c
    pub fn rs_name(&self, c: usize, j: usize) -> String {
        if self.rs_legacy[c] {
            (if j == 0 { "tc" } else { "ro" }).to_string()
        } else {
            format!("{}{}", if j == 0 { "oc" } else { "ro" }, c)
        }
    }
    pub fn intr_on(&self) -> bool {
        self.nk > 0
    }
    /// some inertial calibration column exists
    pub fn imu_on(&self) -> bool {
        !self.icols.is_empty()
    }
    /// the samples are to be compensated with the matrices
    pub fn comp_on(&self) -> bool {
        self.cal_gm >= 0 || self.cal_am >= 0 || self.ext_on()
    }
    /// some further field of the RC model is a state
    pub fn ext_on(&self) -> bool {
        self.cal_ext.iter().any(|&c| c >= 0)
    }
    /// the samples as given with the current matrices applied
    pub fn comp(&self, raw: &[Imu]) -> Vec<Imu> {
        // the further fields act inside the pre-integrator: their current values to it
        if self.ext_on() {
            crate::pre::factor::set_ext(&self.v.ext);
        }
        let mut out = raw.to_vec();
        if self.comp_on() {
            for im in out.iter_mut() {
                im.w += self.v.dg * im.w;
                im.a += self.v.da * im.a;
            }
        }
        out
    }
    /// The inertial segments between the frames `a` and `b` (ids) at the current time offsets, and for each one
    /// [d dt / d td, d w / d td (3), d a / d td (3), d a / d ta (3)].
    pub fn slice(&self, a: i32, b: i32) -> (Vec<Imu>, Vec<[Real; 10]>) {
        self.slice_at(a, b, self.v.td, self.v.ta)
    }
    pub fn slice_at(&self, a: i32, b: i32, td: Real, ta: Real) -> (Vec<Imu>, Vec<[Real; 10]>) {
        let (t0, t1) = (self.fr_t[a as usize], self.fr_t[b as usize]);
        // PRETD: a fixed time offset (ms) added to td: the samples are taken to describe the motion PRETD
        // earlier than the converter put them (negative: later); PRESEG=zoh: each segment carries the raw sample that
        // ENDS it (VI-BA's / RC's zero-order hold) instead of the interpolated value at its middle
        let td = td + pre_td();
        // (the raw samples, their times and the slicing are in double: srif-models)
        match slice_samples(&self.raw, t0, t1, td as f64, ta as f64) {
            Ok(s) => {
                let mut imu: Vec<Imu> = s.iter().map(|x| Imu { a: x.accel.cast::<Real>(), w: x.gyro.cast::<Real>(), dt: x.dt }).collect();
                if pre_zoh() {
                    zoh_values(&self.raw, t0 + td as f64, t1 + td as f64, &mut imu);
                }
                let ds = s
                    .iter()
                    .map(|x| [x.dt_d_td, x.gyro_d_td.x, x.gyro_d_td.y, x.gyro_d_td.z, x.accel_d_td.x, x.accel_d_td.y, x.accel_d_td.z, x.accel_d_ta.x, x.accel_d_ta.y, x.accel_d_ta.z].map(|v| v as Real))
                    .collect();
                (imu, ds)
            }
            Err(e) => {
                eprintln!("IMURAW: frames {} .. {} (t {} .. {} s of the raw samples, td {} ta {}): {}", a, b, g6(t0), g6(t1), g6(td), g6(ta), e);
                std::process::exit(1);
            }
        }
    }
    // ---- intrinsics
    /// the ray (x, y, 1) of whitened ideal coordinates, its pixel under the factory model of camera c
    pub fn pixel(&self, ideal: &Ideal, c: usize, z: &V2) -> Option<V2> {
        self.kcam[c].as_ref()?.project(&ideal.unproject(z).cast::<f64>()).map(|p| p.cast::<Real>())
    }
    /// Gz = d z / d K (2 x nk, by rows into `out`) at the observation z0 of camera c. False: the factory model is not
    /// defined there (the entries are then zero).
    pub fn gz(&self, ideal: &Ideal, c: usize, z0: &V2, out: &mut [Real]) -> bool {
        let nk = self.nk;
        out[..2 * nk].fill(0.0);
        let kc = match self.kcam[c].as_ref() {
            Some(k) => k,
            None => return false,
        };
        let ray = ideal.unproject(z0);
        let mut j = M23::zeros();
        ideal.project(&ray, Some(&mut j));
        // (the camera models of srif-models are in double)
        let p = match kc.project_with_jacobians(&ray.cast::<f64>()) {
            Some(p) => p,
            None => return false,
        };
        // both maps depend on the direction of the ray only: their derivatives along (1, 0, 0) and (0, 1, 0), which
        // span the directions with (x, y, 1), give d z / d pixel
        let jt = Matrix2::new(j[(0, 0)], j[(0, 1)], j[(1, 0)], j[(1, 1)]);
        let dt = Matrix2::new(p.d_point[(0, 0)] as Real, p.d_point[(0, 1)] as Real, p.d_point[(1, 0)] as Real, p.d_point[(1, 1)] as Real);
        let det = dt[(0, 0)] * dt[(1, 1)] - dt[(0, 1)] * dt[(1, 0)];
        if !(det.abs() > crate::prec!(1e-300, 1e-30)) || !det.is_finite() {
            return false;
        }
        let dti = Matrix2::new(dt[(1, 1)], -dt[(0, 1)], -dt[(1, 0)], dt[(0, 0)]) / det;
        let m = -(jt * dti);
        for q in 0..nk {
            let (a, b) = (p.d_params[(0, self.kidx[q])] as Real, p.d_params[(1, self.kidx[q])] as Real);
            out[q] = m[(0, 0)] * a + m[(0, 1)] * b;
            out[nk + q] = m[(1, 0)] * a + m[(1, 1)] * b;
        }
        out[..2 * nk].iter().all(|x| x.is_finite())
    }
    /// The observation z0 of camera c (made with the factory model) as the model with the intrinsics changed by `kd`
    /// gives it: the pixel of z0 unprojected again (what Gz linearizes).
    pub fn z_exact(&self, ideal: &Ideal, c: usize, z0: &V2, kd: &[Real; NKMAX]) -> Option<V2> {
        let kc = self.kcam[c].as_ref()?;
        let px = kc.project(&ideal.unproject(z0).cast::<f64>())?;
        let mut k2 = kc.clone();
        for (p, d) in k2.params_mut().iter_mut().zip(kd.iter()) {
            *p += *d as f64;
        }
        let ray = k2.unproject(&px)?;
        if !(ray.z > 1e-6) {
            return None;
        }
        Some(ideal.project(&V3::new((ray.x / ray.z) as Real, (ray.y / ray.z) as Real, 1.0), None))
    }
    /// A frame's observations get their entries [z0 | Gz] and are shifted to the current intrinsics. `at`: where
    /// Gz of each observation is taken (the predicted observation, or the measured one: see `at_pred`).
    pub fn intr_new(&self, ideal: &Ideal, f: &mut Fr, at: &[V2]) {
        let nk = self.nk;
        if nk == 0 {
            return;
        }
        let st = 2 + 2 * nk;
        f.gz.clear();
        f.gz.resize(st * f.obs.len(), 0.0);
        for (i, o) in f.obs.iter_mut().enumerate() {
            let e = &mut f.gz[i * st..(i + 1) * st];
            e[0] = o.z[0];
            e[1] = o.z[1];
            if !self.gz(ideal, o.cam, &at[i], &mut e[2..]) {
                self.gz(ideal, o.cam, &o.z, &mut e[2..]);
            }
            o.gi = i as u32;
            o.z = self.shifted(e, o.cam);
        }
    }
    /// A pixel made with the factory model (ideal coordinates z0), moved to the current intrinsics: z0 + Gz(z0) dK.
    /// For pixels that are not observations of a frame (the pixels of a place rig, place.rs) and so have no entry.
    pub fn shift_now(&self, ideal: &Ideal, cam: usize, z0: &V2) -> V2 {
        let nk = self.nk;
        if nk == 0 {
            return *z0;
        }
        let mut e = vec![0.0 as Real; 2 + 2 * nk];
        e[0] = z0[0];
        e[1] = z0[1];
        if !self.gz(ideal, cam, z0, &mut e[2..]) {
            return *z0;
        }
        self.shifted(&e, cam)
    }
    /// z0 + Gz dK of an entry
    #[inline]
    pub fn shifted(&self, e: &[Real], cam: usize) -> V2 {
        let nk = self.nk;
        let kd = &self.v.kd[cam];
        let (mut a, mut b) = (e[0], e[1]);
        for q in 0..nk {
            let v = kd[self.kidx[q]];
            a += e[2 + q] * v;
            b += e[2 + nk + q] * v;
        }
        V2::new(a, b)
    }
    /// the two rows of Gz of an observation of frame f
    #[inline]
    pub fn gz_rows<'a>(&self, f: &'a Fr, o: &Ob) -> (&'a [Real], &'a [Real]) {
        let nk = self.nk;
        let b = o.gi as usize * (2 + 2 * nk) + 2;
        (&f.gz[b..b + nk], &f.gz[b + nk..b + 2 * nk])
    }
    /// the observation as it was made (with the factory model)
    pub fn z0(&self, f: &Fr, o: &Ob) -> V2 {
        if self.nk > 0 && o.gi != NOGZ {
            let b = o.gi as usize * (2 + 2 * self.nk);
            V2::new(f.gz[b], f.gz[b + 1])
        } else if o.pi != crate::pls::NOPLS {
            // (PLS: `z` holds the measurement minus the shift of pls.rs)
            o.z + f.pls[o.pi as usize].c
        } else {
            o.z
        }
    }
    /// observation k of frame f was measured again (its `z` is a new measurement made with the factory model)
    pub fn intr_set(&self, ideal: &Ideal, f: &mut Fr, k: usize) {
        let nk = self.nk;
        if nk == 0 || f.obs[k].gi == NOGZ {
            return;
        }
        let st = 2 + 2 * nk;
        let o = &mut f.obs[k];
        let e = &mut f.gz[o.gi as usize * st..(o.gi as usize + 1) * st];
        e[0] = o.z[0];
        e[1] = o.z[1];
        if !self.at_pred {
            self.gz(ideal, o.cam, &o.z, &mut e[2..]);
        }
        o.z = self.shifted(e, o.cam);
    }
    /// value of calibration column `a` among the columns of this module (None: an extrinsics column)
    pub fn value(&self, a: usize) -> Option<Real> {
        self.value_of(&self.v, a)
    }
    /// the same of the values `v`
    pub fn value_of(&self, v: &CalVals, a: usize) -> Option<Real> {
        for c in 0..crate::MAXCAM {
            if self.cal_k[c] >= 0 && a >= self.cal_k[c] as usize && a < self.cal_k[c] as usize + self.nk {
                return Some(v.kd[c][self.kidx[a - self.cal_k[c] as usize]]);
            }
        }
        for c in 0..crate::MAXCAM {
            for j in 0..2 {
                if self.cal_rs[c][j] >= 0 && a == self.cal_rs[c][j] as usize {
                    return Some(v.rs[c][j]);
                }
            }
        }
        self.icols.iter().find(|x| x.0 == a).map(|x| v.imu(x.1))
    }
    /// (CALMEAN) the mean the value of calibration column `a` now holds (0 without CALMEAN)
    #[inline]
    pub fn mean_of(&self, a: usize) -> Real {
        if self.mean_on {
            self.mean_cur[a]
        } else {
            0.0
        }
    }
    /// value minus mean of intrinsic parameter q of camera c: what its dense column stands for
    #[inline]
    pub fn dev_kd(&self, c: usize, q: usize) -> Real {
        let v = self.v.kd[c][self.kidx[q]];
        if self.mean_on {
            v - self.mean_cur[self.cal_k[c] as usize + q]
        } else {
            v
        }
    }
    /// value minus mean of the inertial calibration column (dense column `col`, entry j of [Dg | Da | td | ta])
    #[inline]
    pub fn dev_imu(&self, col: usize, j: usize) -> Real {
        let v = self.v.imu(j);
        if self.mean_on {
            v - self.mean_cur[col]
        } else {
            v
        }
    }
    /// (CALMEAN) the mean of every listed column at time t (linear between the lines, held beyond the ends)
    pub fn mean_at(&self, t: f64) -> Vec<Real> {
        let n = self.mean_t.len();
        if n == 1 {
            return self.mean_v[0].clone();
        }
        let mut k = 1;
        while k + 1 < n && self.mean_t[k] < t {
            k += 1;
        }
        let a = ((t - self.mean_t[k - 1]) / (self.mean_t[k] - self.mean_t[k - 1]).max(1e-9)).clamp(0.0, 1.0) as Real;
        self.mean_v[k - 1].iter().zip(&self.mean_v[k]).map(|(x, y)| (1.0 - a) * x + a * y).collect()
    }
    /// the blocks of this module: name, first column, number of columns
    pub fn blocks(&self) -> Vec<(String, usize, usize)> {
        let mut b = Vec::new();
        for c in 0..crate::MAXCAM {
            if self.cal_k[c] >= 0 {
                b.push((format!("i{}", c), self.cal_k[c] as usize, self.nk));
            }
        }
        for c in 0..crate::MAXCAM {
            for j in 0..2 {
                if self.cal_rs[c][j] >= 0 {
                    b.push((self.rs_name(c, j), self.cal_rs[c][j] as usize, 1));
                }
            }
        }
        for (name, col, n) in [("gm", self.cal_gm, 9), ("am", self.cal_am, 6), ("td", self.cal_td, 1), ("ta", self.cal_ta, 1)] {
            if col >= 0 {
                b.push((name.to_string(), col as usize, n));
            }
        }
        for (q, &(name, _, n)) in crate::pre::factor::EXT_BLOCKS.iter().enumerate() {
            if self.cal_ext[q] >= 0 {
                let n = if q >= 3 { 3 * crate::pre::factor::ext_ords() } else { n };
                b.push((name.to_string(), self.cal_ext[q] as usize, n));
            }
        }
        b
    }
}

/// The states of this module at the end of a run (log), with their standard deviations `sd` (all the calibration
/// columns), how far they are from their priors, their largest correlations, the checks (CHK); in the simulation
/// (`truth`: what the simulated sensors were given) their errors, on the standard output.
pub fn report(e: &crate::brk::Brk, sd: &[Real], truth: Option<&CalVals>) {
    use crate::fmt::{g, row};
    let (w, st) = (&e.w, &e.st);
    let x = &w.x;
    let nc = w.n_cal;
    for (name, c0, n) in x.blocks() {
        let vals: Vec<Real> = (c0..c0 + n).map(|a| x.value(a).unwrap_or(0.0)).collect();
        let sds: Vec<Real> = (c0..c0 + n).map(|a| sd.get(a).copied().unwrap_or(0.0)).collect();
        // the largest departure from the prior, in prior sigmas
        let (mut far, mut far_a) = (0.0 as Real, c0);
        for a in c0..c0 + n {
            let r = (vals[a - c0] - x.mean_of(a)).abs() / x.sg0.get(a).copied().unwrap_or(1.0).max(crate::prec!(1e-300, 1e-30));
            if r > far {
                far = r;
                far_a = a;
            }
        }
        let tail = format!("largest |value| / prior sigma {} ({})", g6(far), x.names[far_a]);
        match name.as_str() {
            "gm" => eprintln!("  gyroscope matrix Dg (1e-3, rows): {} | sigma {} | {}", row(&vals.iter().map(|v| 1e3 * v).collect::<Vec<Real>>(), 5), row(&sds.iter().map(|v| 1e3 * v).collect::<Vec<Real>>(), 3), tail),
            "am" => eprintln!(
                "  accelerometer matrix Da (1e-3: diagonal, (0,1), (0,2), (1,2)): {} | sigma {} | {}",
                row(&vals.iter().map(|v| 1e3 * v).collect::<Vec<Real>>(), 5),
                row(&sds.iter().map(|v| 1e3 * v).collect::<Vec<Real>>(), 3),
                tail
            ),
            "td" | "ta" => eprintln!("  time offset {} (ms): {} | sigma {} | {}", name, g(1e3 * vals[0], 5), g(1e3 * sds[0], 3), tail),
            // (timing.rs) the time offset and the readout time of a camera (values, not differences); the text of
            // RGB=1 for its RGB camera
            "tc" | "ro" => eprintln!(
                "  RGB camera {} (ms): {} | sigma {} | {}",
                if name == "tc" { "time offset tc" } else { "readout time ro" },
                g(1e3 * x.v.rs[2][(name == "ro") as usize], 5),
                g(1e3 * sds[0], 3),
                tail
            ),
            n if (n.starts_with("oc") || n.starts_with("ro")) && n.len() == 3 => {
                let c = (n.as_bytes()[2] - b'0') as usize;
                eprintln!(
                    "  camera {} {} (ms): {} | sigma {} | {}",
                    c,
                    if n.starts_with("oc") { format!("time offset {}", n) } else { format!("readout time {}", n) },
                    g(1e3 * x.v.rs[c][n.starts_with("ro") as usize], 5),
                    g(1e3 * sds[0], 3),
                    tail
                )
            }
            // the further fields of the RC model, in their units and order (pre::factor)
            "gs" | "g2" | "ao" | "gn" | "an" => eprintln!(
                "  RC field {} ({}): {} | sigma {} | {}",
                name,
                match name.as_str() {
                    "gs" => "gyro g-sensitivity, 3 x 3 column-major, rad/s per m/s^2",
                    "g2" => "gyro g^2-sensitivity, 3 x 6 column-major, rad/s per (m/s^2)^2",
                    "ao" => "accelerometer axes offsets, 3 x 2 column-major, m",
                    "gn" => "gyro non-linearity, x^2 (and x^3) per axis",
                    _ => "accelerometer non-linearity, x^2 (and x^3) per axis",
                },
                row(&vals, 4),
                row(&sds, 2),
                tail
            ),
            _ => {
                let mut s = String::new();
                for a in c0..c0 + n {
                    let pn = x.names[a].split('.').nth(1).unwrap_or("?");
                    s.push_str(&format!(" {} {} ({})", pn, g(vals[a - c0], 4), g(sds[a - c0], 2)));
                }
                eprintln!("  camera {} intrinsics, estimate - factory (sigma):{} | {}", &name[1..], s, tail);
            }
        }
    }
    for c in 0..crate::MAXCAM {
        // the first-order model at the final values against the pixel unprojected again, over the image (a grid of
        // pixels within PHMAXR, default 0.9 x the larger coordinate of the principal point, of the centre)
        let kc = match (x.cal_k[c] >= 0, x.kcam[c].as_ref()) {
            (true, Some(k)) => k,
            _ => continue,
        };
        let np = kc.model().num_projection_params();
        let (cx, cy) = (kc.params()[np - 2] as Real, kc.params()[np - 1] as Real);
        let rmax = env("PHMAXR", 0.9 * cx.max(cy));
        if !(rmax > 0.0) {
            continue;
        }
        // (pixels per unit of z)
        let px = w.cam.sigma * kc.params()[0] as Real / 300.0;
        let (mut worst, mut shift, mut n) = (0.0 as Real, 0.0 as Real, 0);
        let mut gz = [0.0; 2 * NKMAX];
        for iu in -16i32..=16 {
            for iv in -16i32..=16 {
                let p = V2::new(cx + iu as Real * rmax / 16.0, cy + iv as Real * rmax / 16.0);
                if (iu * iu + iv * iv) as Real > 256.0 {
                    continue;
                }
                let ray = match kc.unproject(&p.cast::<f64>()) {
                    Some(r) if r.z > 0.05 => r,
                    _ => continue,
                };
                let z0 = w.cam.project(&V3::new((ray.x / ray.z) as Real, (ray.y / ray.z) as Real, 1.0), None);
                if !x.gz(&w.cam, c, &z0, &mut gz) {
                    continue;
                }
                if let Some(ze) = x.z_exact(&w.cam, c, &z0, &x.v.kd[c]) {
                    let mut e = [0.0; 2 + 2 * NKMAX];
                    e[0] = z0[0];
                    e[1] = z0[1];
                    e[2..2 + 2 * x.nk].copy_from_slice(&gz[..2 * x.nk]);
                    let zl = x.shifted(&e, c);
                    worst = worst.max(px * (ze - zl).norm());
                    shift = shift.max(px * (ze - z0).norm());
                    n += 1;
                }
            }
        }
        eprintln!("  camera {} intrinsics: the final values move the image by up to {} px ({} pixels within {} px of the centre); error of the first-order model there, largest {} px", c, g(shift, 3), n, g6(rmax), g(worst, 2));
    }
    if e.cal_cov.nrows() == nc && nc > 0 && (x.imu_on() || x.nk > 0) {
        let mut cr: Vec<(Real, usize, usize)> = Vec::new();
        for a in 0..nc {
            for b in a + 1..nc {
                if x.value(b).is_some() || x.value(a).is_some() {
                    let c = e.cal_cov[(a, b)] / (sd[a] * sd[b]).max(crate::prec!(1e-300, 1e-30));
                    if c.is_finite() {
                        cr.push((c, a, b));
                    }
                }
            }
        }
        cr.sort_by(|p, q| q.0.abs().partial_cmp(&p.0.abs()).unwrap());
        let mut s = String::new();
        for (c, a, b) in cr.iter().take(10) {
            s.push_str(&format!(" {}~{} {}", x.names[*a], x.names[*b], g(*c, 2)));
        }
        eprintln!("  largest correlations among the calibration columns at the last frame:{}", s);
        if x.cal_gm >= 0 && x.nk > 0 {
            // the focal lengths against the scales of the gyroscope (a focal length error and a gyroscope scale error
            // change the rotation between two images alike)
            let mut s = String::new();
            for c in 0..crate::MAXCAM {
                if x.cal_k[c] < 0 {
                    continue;
                }
                for q in 0..x.nk {
                    let a = x.cal_k[c] as usize + q;
                    if !x.names[a].ends_with(".f") && !x.names[a].ends_with(".fx") && !x.names[a].ends_with(".fy") {
                        continue;
                    }
                    s.push_str(&format!(" {}:", x.names[a]));
                    for d in 0..3 {
                        let b = x.cal_gm as usize + 4 * d;
                        s.push_str(&format!(" {}", g(e.cal_cov[(a, b)] / (sd[a] * sd[b]).max(crate::prec!(1e-300, 1e-30)), 2)));
                    }
                }
            }
            eprintln!("  correlations focal length ~ gyroscope scales (g00 g11 g22):{}", s);
        }
    }
    if w.cfg.chk {
        if x.nk > 0 {
            eprintln!(
                "  CHK: camera intrinsics: columns of an observation (Gz at the measured position) against central differences of the pixel unprojected again (relative, columns scaled by the priors): worst {} mean {} over {} observations; the Gz the observations hold (taken at the predicted position with CALINTAT=1) against that, mean {}; error of the first-order model at the current values, worst {} px; normal equations against differences of the gradient (exact without the Huber loss) {}",
                g6(st.intr_chk),
                g6(st.intr_chk_sum / st.intr_chk_n.max(1) as f64),
                st.intr_chk_n,
                g6(st.intr_at / st.intr_chk_n.max(1) as f64),
                g6(st.intr_lin * f64::from(w.cam.sigma) * x.kcam.iter().flatten().next().map(|k| k.params()[0]).unwrap_or(300.0) / 300.0),
                g6(st.sys_chk[0])
            );
        }
        if x.imu_on() {
            let mut s = String::new();
            for (q, name) in ["Dg", "Da", "td", "ta"].iter().enumerate() {
                if st.imu_chk[q].iter().any(|v| *v > 0.0) {
                    s.push_str(&format!(" {}: {} {} {};", name, g6(st.imu_chk[q][0]), g6(st.imu_chk[q][1]), g6(st.imu_chk[q][2])));
                }
            }
            eprintln!(
                "  CHK: inertial calibration against central differences (relative: sensitivity of the prediction, columns of the factor at a zero residual, at the actual residual (attitude part of boxminus taken as linear, as for the frames)):{} the columns on the two frames, the same way {}; normal equations against differences of the gradient (Gauss-Newton: without the curvature of the factors) {}",
                s,
                g6(st.imu_chk_fr),
                g6(st.sys_chk[1])
            );
        }
        if x.raw_on {
            eprintln!(
                "  CHK: segments cut from the raw samples (at the current offsets) against those of the tracks file: worst differences of duration {} s, rate {} rad/s, acceleration {} m/s^2; frames with another number of segments {}",
                g6(st.raw_chk[0]),
                g6(st.raw_chk[1]),
                g6(st.raw_chk[2]),
                st.raw_chk_n
            );
        }
    }
    if let Some(tv) = truth {
        // against what the simulated sensors were given
        for (name, c0, n) in x.blocks() {
            let (mut ee, mut tt) = (V::zeros(n), V::zeros(n));
            for a in c0..c0 + n {
                let (t, v) = (x.value_of(tv, a).unwrap_or(0.0), x.value(a).unwrap_or(0.0));
                ee[a - c0] = v - t;
                tt[a - c0] = t;
                println!("simcal {} truth {} estimate {} sigma {} prior {}", x.names[a], g(t, 8), g(v, 8), g(sd[a], 6), g(x.sg0[a], 6));
            }
            let mut chi = Real::NAN;
            if e.cal_cov.nrows() == nc {
                let c = blk(&e.cal_cov, c0, c0, n, n);
                chi = ee.dot(&crate::qr::Ldlt::new(&c).solve_vec(&ee)) / n as Real;
            }
            let mut worst = 0.0 as Real;
            for a in c0..c0 + n {
                worst = worst.max(ee[a - c0].abs() / sd[a].max(crate::prec!(1e-300, 1e-30)));
            }
            println!("sim {}: max |error| / sigma {}, chi2 / n {} (1 if consistent)", name, g6(worst), g6(chi));
        }
    }
}

/// PRETD (ms): fixed offset added to the time offset td of the slicing (needs the raw samples, IMURAW)
pub fn pre_td() -> Real {
    static V: std::sync::OnceLock<Real> = std::sync::OnceLock::new();
    *V.get_or_init(|| 1e-3 * env("PRETD", 0.0))
}
/// PRESEG=zoh: the segments carry the raw sample ending them (needs IMURAW)
pub fn pre_zoh() -> bool {
    static V: std::sync::OnceLock<bool> = std::sync::OnceLock::new();
    *V.get_or_init(|| env_str("PRESEG").map(|s| s == "zoh").unwrap_or(false))
}
/// (PRESEG=zoh) the values of the segments `slice_samples` cut from `raw` over [a, b] (sample clock) replaced by the
/// raw sample that ends each one (the same steps in the same order: those longer than 1 ns)
fn zoh_values(raw: &[srif_models::imu::ImuSample], a: f64, b: f64, imu: &mut [Imu]) {
    let j0 = raw.partition_point(|s| s.t <= a);
    let j1 = raw.partition_point(|s| s.t < b);
    let mut k = 0;
    for j in j0.max(1) - 1..j1.min(raw.len() - 1) {
        let (sj, sn) = (&raw[j], &raw[j + 1]);
        let (lo, hi) = (sj.t.max(a), sn.t.min(b));
        if hi - lo <= 1e-9 {
            continue;
        }
        if k < imu.len() {
            imu[k].w = sn.gyro.cast::<Real>();
            imu[k].a = sn.accel.cast::<Real>();
        }
        k += 1;
    }
    assert_eq!(k, imu.len(), "PRESEG=zoh: the steps do not match the slicing");
}

/// `transition` with the sensitivity of the prediction to the inertial calibration, G = d (prediction) / d
/// [Dg (9, row-major) | Da (6: diagonal, (0,1), (0,2), (1,2)) | td | ta] in the error coordinates. `imu`: the
/// compensated samples the prediction is integrated with; `raw`: the samples as given; `ds`: per segment
/// [d dt / d td, d w_in / d td, d a_in / d td, d a_in / d ta] (empty: no dependence on the offsets is known and
/// their columns are zero); `mg`, `ma`: I + Dg, I + Da.
#[allow(clippy::too_many_arguments)]
pub fn transition_cal(g: &Inertial, x: &Nav, imu: &[Imu], raw: &[Imu], ds: &[[Real; 10]], mg: &M3, ma: &M3, xp: Option<&mut Nav>) -> (M15, MIC) {
    let x0 = *x;
    let mut x = *x;
    let mut phi = M15::identity();
    // (G by rows, 20 entries each: the last three unused)
    let mut gr = [[0.0 as Real; 20]; 15];
    let i3 = M3::identity();
    let offs = ds.len() == imu.len() && !ds.is_empty();
    for (k, im) in imu.iter().enumerate() {
        let dt = im.dt as Real;
        let (w, a) = (im.w - x.bg, im.a - x.ba);
        // (EARTH) as in `nav::predict`: the Earth's rate in the body, the Coriolis acceleration
        let eu = if g.earth_on { x.r.transpose() * g.earth_w } else { V3::zeros() };
        let w = if g.earth_on { w - eu } else { w };
        let mid = x.r * exp_r(&(0.5 * w * dt));
        let aw = mid * a + g.grav;
        let aw = if g.earth_on { aw - 2.0 * g.earth_c.cross(&x.v) } else { aw };
        let ms = mid * skew(&a);
        let eh = exp_r(&(-0.5 * w * dt));
        let jh = jr(&(0.5 * w * dt));
        let mut f = M15::identity();
        f.fixed_view_mut::<3, 3>(0, 6).copy_from(&(dt * i3));
        f.fixed_view_mut::<3, 3>(0, 3).copy_from(&(-0.5 * dt * dt * ms * eh));
        f.fixed_view_mut::<3, 3>(0, 9).copy_from(&(-0.5 * dt * dt * mid));
        f.fixed_view_mut::<3, 3>(6, 3).copy_from(&(-dt * ms * eh));
        f.fixed_view_mut::<3, 3>(6, 9).copy_from(&(-dt * mid));
        f.fixed_view_mut::<3, 3>(3, 3).copy_from(&exp_r(&(-w * dt)));
        f.fixed_view_mut::<3, 3>(3, 12).copy_from(&(-dt * jr(&(w * dt))));
        f.fixed_view_mut::<3, 3>(6, 12).copy_from(&(0.5 * dt * dt * ms * jh));
        f.fixed_view_mut::<3, 3>(0, 12).copy_from(&(0.25 * dt * dt * dt * ms * jh));
        if g.earth_on && g.earth_jac {
            // (EARTH) `mul_f_rows20` takes the velocity block of F as the identity: the general product instead
            crate::nav::earth_f(&mut f, &eu, &g.earth_c, dt);
            phi = f * phi;
            let old = gr;
            for i in 0..9 {
                for c in 0..20 {
                    let mut s = 0.0;
                    for k in 0..15 {
                        s += f[(i, k)] * old[k][c];
                    }
                    gr[i][c] = s;
                }
            }
        } else {
            phi = f * phi;
            mul_f_rows20(&f, &mut gr);
        }
        // Bw = -F(0..9, 12..15), Ba = -F(0..9, 9..12)
        let rw = &raw[k];
        for i in 0..9 {
            let (bw, ba) = ([-f[(i, 12)], -f[(i, 13)], -f[(i, 14)]], [-f[(i, 9)], -f[(i, 10)], -f[(i, 11)]]);
            let gi = &mut gr[i];
            for r in 0..3 {
                for c in 0..3 {
                    gi[3 * r + c] += bw[r] * rw.w[c];
                }
            }
            for (j, &(r, c)) in DA_RC.iter().enumerate() {
                gi[9 + j] += ba[r] * rw.a[c];
            }
        }
        if offs {
            let s = &ds[k];
            let dw_td = mg * V3::new(s[1], s[2], s[3]);
            let da_td = ma * V3::new(s[4], s[5], s[6]);
            let da_ta = ma * V3::new(s[7], s[8], s[9]);
            // derivative of the step by its length
            let wxa = 0.5 * (mid * w.cross(&a));
            let dp = x.v + aw * dt + 0.5 * dt * dt * wxa;
            let dv = aw + dt * wxa;
            let ddt = [dp.x, dp.y, dp.z, w.x, w.y, w.z, dv.x, dv.y, dv.z, g.ba_rate.x, g.ba_rate.y, g.ba_rate.z, g.bg_rate.x, g.bg_rate.y, g.bg_rate.z];
            for i in 0..9 {
                let bw = -(f[(i, 12)] * dw_td.x + f[(i, 13)] * dw_td.y + f[(i, 14)] * dw_td.z);
                let ba = -(f[(i, 9)] * da_td.x + f[(i, 10)] * da_td.y + f[(i, 11)] * da_td.z);
                gr[i][15] += bw + ba + ddt[i] * s[0];
                gr[i][16] += -(f[(i, 9)] * da_ta.x + f[(i, 10)] * da_ta.y + f[(i, 11)] * da_ta.z);
            }
            for i in 9..15 {
                gr[i][15] += ddt[i] * s[0];
            }
        }
        x.p += x.v * dt + 0.5 * aw * dt * dt;
        x.v += aw * dt;
        x.r *= exp_r(&(w * dt));
        x.ba += g.ba_rate * dt;
        x.bg += g.bg_rate * dt;
    }
    // (PREINT=1) the transition and the prediction of the RC pre-integrator; the sensitivity to the
    // calibration G stays the one of the midpoint recursion above (README, "RC pre-integrator": the two
    // integrators' G differ at second order in the segment length)
    if crate::pre::on() {
        let mut xq = Nav::default();
        if crate::pre::factor::ext_mask() != 0 {
            // (further fields as states) their columns from the port's calibration Jacobians
            let (phq, ext) = crate::pre::factor::transition_ext(g, &x0, imu, Some(&mut xq));
            if let Some(o) = xp {
                *o = xq;
            }
            return (phq, MIC::from_fn(|i, j| if j < NIC0 { gr[i][j] } else { ext[(i, j - NIC0)] }));
        }
        let phq = crate::pre::factor::transition(g, &x0, imu, Some(&mut xq));
        if let Some(o) = xp {
            *o = xq;
        }
        return (phq, MIC::from_fn(|i, j| if j < NIC0 { gr[i][j] } else { 0.0 }));
    }
    if let Some(o) = xp {
        *o = x;
    }
    (phi, MIC::from_fn(|i, j| if j < NIC0 { gr[i][j] } else { 0.0 }))
}
/// F G for the F of `transition` (identity but for the blocks set there), G held by rows
fn mul_f_rows20(f: &M15, p: &mut [[Real; 20]; 15]) {
    #[inline(always)]
    fn add(s: &mut [Real; 20], c: Real, q: &[Real; 20]) {
        for x in 0..20 {
            s[x] += c * q[x];
        }
    }
    let mut out = [[0.0 as Real; 20]; 9];
    for i in 0..3 {
        let mut s = p[i];
        for k in 3..15 {
            add(&mut s, f[(i, k)], &p[k]);
        }
        out[i] = s;
        let mut s = [0.0 as Real; 20];
        for k in 3..6 {
            add(&mut s, f[(3 + i, k)], &p[k]);
        }
        for k in 12..15 {
            add(&mut s, f[(3 + i, k)], &p[k]);
        }
        out[3 + i] = s;
        let mut s = [0.0 as Real; 20];
        for k in 3..6 {
            add(&mut s, f[(6 + i, k)], &p[k]);
        }
        for x in 0..20 {
            s[x] += p[6 + i][x];
        }
        for k in 9..15 {
            add(&mut s, f[(6 + i, k)], &p[k]);
        }
        out[6 + i] = s;
    }
    p[..9].copy_from_slice(&out);
}

impl Win {
    /// the samples of an inertial factor as they are integrated: compensated with the matrices if they are states
    #[inline]
    pub fn imu_c<'a>(&self, imu: &'a [Imu]) -> std::borrow::Cow<'a, [Imu]> {
        if self.x.comp_on() {
            std::borrow::Cow::Owned(self.x.comp(imu))
        } else {
            std::borrow::Cow::Borrowed(imu)
        }
    }
    /// `imu_lin` with the columns on the inertial calibration [Dg | Da | td | ta] (at its current values)
    pub fn imu_lin_c(&self, ax: &Nav, b: &Fr, bx: &Nav) -> (M15x30, V15, MIC) {
        let mut xp = Nav::default();
        let i3 = M3::identity();
        let ci = self.imu_c(&b.imu);
        let (phi, gc) = transition_cal(&self.g, ax, &ci, &b.imu, &b.ds, &(i3 + self.x.v.dg), &(i3 + self.x.v.da), Some(&mut xp));
        let mut j = M15x30::zeros();
        j.fixed_view_mut::<15, 15>(0, 0).copy_from(&(-b.linv * phi));
        j.fixed_view_mut::<15, 15>(0, 15).copy_from(&b.linv);
        let r = b.linv * boxminus(bx, &xp);
        (j, r, -b.linv * gc)
    }
    /// every observation of the window shifted to the current intrinsics (call when they have changed)
    pub fn intr_refresh(&mut self) {
        let x = &self.x;
        let nk = x.nk;
        if nk == 0 {
            return;
        }
        let st = 2 + 2 * nk;
        for f in self.fr.iter_mut() {
            let gz = &f.gz;
            let pls = &f.pls;
            for o in f.obs.iter_mut() {
                if o.gi != NOGZ {
                    o.z = x.shifted(&gz[o.gi as usize * st..(o.gi as usize + 1) * st], o.cam);
                    if o.pi != crate::pls::NOPLS {
                        // (PLS: the shift of pls.rs stays applied)
                        o.z -= pls[o.pi as usize].c;
                    }
                }
            }
        }
    }
    /// the inertial segments of every raw factor of the window cut again (call when the time offsets have changed)
    pub fn reslice(&mut self) {
        if !self.x.raw_on {
            return;
        }
        for i in 1..self.fr.len() {
            if !self.fr[i].imu.is_empty() {
                let (imu, ds) = self.x.slice(self.fr[i - 1].id, self.fr[i].id);
                let f = &mut self.fr[i];
                f.imu = imu;
                f.ds = ds;
            }
        }
    }
    /// The values of the states of this module change by the step `dxs` of the dense columns.
    pub fn calx_step(&mut self, dxs: &[Real]) {
        let x = &mut self.x;
        for c in 0..crate::MAXCAM {
            if x.cal_k[c] >= 0 {
                for q in 0..x.nk {
                    x.v.kd[c][x.kidx[q]] += dxs[x.cal_k[c] as usize + q];
                }
            }
        }
        for c in 0..crate::MAXCAM {
            for j in 0..2 {
                if x.cal_rs[c][j] >= 0 {
                    x.v.rs[c][j] += dxs[x.cal_rs[c][j] as usize];
                }
            }
        }
        let mut t = false;
        for &(col, j) in &x.icols {
            x.v.imu_add(j, dxs[col]);
            t = t || j >= 15;
        }
        self.intr_refresh();
        if t {
            self.reslice();
        }
    }
    /// The values are set (a refused step is taken back).
    pub fn calx_set(&mut self, v: &CalVals) {
        if self.x.v == *v {
            return;
        }
        let t = self.x.v.td != v.td || self.x.v.ta != v.ta;
        self.x.v = *v;
        self.intr_refresh();
        if t {
            self.reslice();
        }
    }
    /// current value minus prior value of the columns of this module, into the dense deviation
    pub fn calx_delta(&self, dl: &mut V) {
        let x = &self.x;
        for c in 0..crate::MAXCAM {
            if x.cal_k[c] >= 0 {
                for q in 0..x.nk {
                    dl[x.cal_k[c] as usize + q] = x.dev_kd(c, q);
                }
            }
        }
        for &(col, j) in &x.icols {
            dl[col] = x.dev_imu(col, j);
        }
        for c in 0..crate::MAXCAM {
            for j in 0..2 {
                if x.cal_rs[c][j] >= 0 {
                    dl[x.cal_rs[c][j] as usize] = x.v.rs[c][j] - x.rs_ref[c][j];
                }
            }
        }
    }
    /// (CALMEAN) The values of the states follow their mean to time t: value += mean(t) - mean now held. Their
    /// deviations (what the dense columns stand for) do not change.
    /// With CALMEANHOLD the mean is first taken when the hold ends; that step is returned (per calibration column),
    /// for the rows of the points to be re-referenced (`Brk::reref_points`).
    pub fn calx_mean_to(&mut self, t: f64) -> Option<Vec<Real>> {
        if !self.x.mean_on {
            return None;
        }
        if self.x.mean_wait > 0.0 && (t - self.x.t_cal < f64::from(self.x.mean_wait) || (self.x.hold_bg > 0.0 && !self.x.reset_done)) {
            return None;
        }
        let jump = self.x.mean_wait > 0.0 && !self.x.mean_jumped;
        self.x.mean_jumped = true;
        let m = self.x.mean_at(t);
        let mut ds = vec![0.0 as Real; self.n_cal];
        let mut any = false;
        for (k, &col) in self.x.mean_col.iter().enumerate() {
            ds[col] = m[k] - self.x.mean_cur[col];
            any = any || ds[col] != 0.0;
        }
        if !any {
            return None;
        }
        self.calx_step(&ds);
        for (k, &col) in self.x.mean_col.iter().enumerate() {
            self.x.mean_cur[col] = m[k];
        }
        if jump {
            Some(ds)
        } else {
            None
        }
    }
}

impl CalX {
    /// (CALHOLDBG) `bg` is the gyroscope bias of the frame solved at time t. True when the bias has moved by less than
    /// `hold_bg` against every solved frame of the last second (and that second is covered).
    pub fn bg_settled(&mut self, t: f64, bg: &V3) -> bool {
        self.bg_hist.push_back((t, *bg));
        while self.bg_hist.len() > 1 && t - self.bg_hist[1].0 >= 1.0 {
            self.bg_hist.pop_front();
        }
        let span = t - self.bg_hist.front().map(|x| x.0).unwrap_or(t);
        span >= 0.9 && self.bg_hist.iter().all(|x| (x.1 - bg).norm() < self.hold_bg)
    }
}

impl crate::brk::Brk {
    /// (CALMEANHOLD) The calibration columns of this module were re-referenced by `ds` (their mean was taken in one
    /// step that is not a change of the calibration): the rows of the points, which were linearized before, keep
    /// their meaning for the absolute values: d -= A[:, column] ds.
    pub fn reref_points(&mut self, ds: &[Real]) {
        let (ld, k) = (self.w.ld, self.w.k);
        for p in self.pt.values_mut() {
            if p.a.nrows() == 0 || p.a.ncols() != ld + k {
                continue;
            }
            for (c, &d) in ds.iter().enumerate() {
                if d != 0.0 {
                    let col = p.a.column(ld + c).into_owned();
                    p.d -= col * d;
                }
            }
        }
    }
}

/// RESCORR=1 (diagnostic): how the residuals of a point's observations in successive frames go together. After the
/// solve of every frame the whitened residual of each observation of the newest frame is compared with the residual
/// the same point had in the same camera 1, 2, 5 and 10 frames before (each taken when its frame was the newest).
/// Independent measurement noise gives correlations near zero (slightly negative: the point is fitted to them); a
/// positive correlation means the errors of a track are not independent from frame to frame, and everything the
/// estimator computes from many observations of the same points (the calibration states first) is less certain than
/// its sigma says.
#[derive(Default)]
pub struct ResCorr {
    pub on: bool,
    pub hist: std::collections::HashMap<(i32, usize), std::collections::VecDeque<(i32, V2)>>,
    /// per lag (1, 2, 5, 10): sum of r . r_lag, of |r|^2, of |r_lag|^2, number
    pub acc: [[Real; 4]; 4],
    /// sum of |r|^2 and number over all the residuals
    pub all: [Real; 2],
}
pub const RESCORR_LAGS: [i32; 4] = [1, 2, 5, 10];
impl ResCorr {
    pub fn add(&mut self, frame: i32, id: i32, cam: usize, r: V2) {
        self.all[0] += r.norm_squared();
        self.all[1] += 1.0;
        let h = self.hist.entry((id, cam)).or_default();
        for (k, lag) in RESCORR_LAGS.iter().enumerate() {
            if let Some((_, q)) = h.iter().find(|x| x.0 == frame - lag) {
                self.acc[k][0] += r.dot(q);
                self.acc[k][1] += r.norm_squared();
                self.acc[k][2] += q.norm_squared();
                self.acc[k][3] += 1.0;
            }
        }
        h.push_back((frame, r));
        while h.len() > 11 {
            h.pop_front();
        }
    }
    /// tracks that have ended are forgotten
    pub fn prune(&mut self, frame: i32) {
        if frame % 50 == 0 {
            self.hist.retain(|_, h| h.back().map(|x| frame - x.0 <= 10).unwrap_or(false));
        }
    }
    pub fn line(&self) -> String {
        let mut s = format!("  RESCORR: residuals of the newest frame's observations after its solve: rms {} per coordinate ({} observations); correlation with the residual of the same point and camera", g6((self.all[0] / (2.0 * self.all[1].max(1.0))).sqrt()), self.all[1] as i64);
        for (k, lag) in RESCORR_LAGS.iter().enumerate() {
            let a = &self.acc[k];
            s.push_str(&format!(" {} frame{} before: {} ({} pairs){}", lag, if *lag > 1 { "s" } else { "" }, g6(a[0] / (a[1] * a[2]).sqrt().max(crate::prec!(1e-300, 1e-30))), a[3] as i64, if k < 3 { "," } else { "" }));
        }
        s
    }
}

impl crate::brk::Brk {
    /// (CALRESET) The states of this module get the variance of their priors added (independent of everything
    /// else), exactly: a new copy c' of each with the row (c' - c) / sigma_prior, the old copy eliminated. The other
    /// calibration columns are kept (rows 1e12 (c' - c)).
    pub fn cal_inflate(&mut self) {
        use crate::qr::{partial_qr, tri_qr};
        let (nc, k) = (self.w.n_cal, self.w.k);
        if nc == 0 {
            return;
        }
        let mut s = M::zeros(k + nc, k + nc + 1); // columns [c | c' | rest | rhs]
        set_blk_from(&mut s, 0, 0, &self.rx, 0, 0, k, nc);
        set_blk_from(&mut s, 0, 2 * nc, &self.rx, 0, nc, k, k - nc);
        s.view_mut((0, k + nc), (k, 1)).copy_from(&self.dx);
        if self.w.x.w_infl.nrows() == nc {
            // (CALOPEN, CALFCPL: the rows of the variance that is added)
            for j in 0..nc {
                for i in 0..nc {
                    let v = self.w.x.w_infl[(i, j)];
                    s[(k + i, j)] = -v;
                    s[(k + i, nc + j)] = v;
                }
            }
        } else {
            for j in 0..nc {
                let v = if self.w.x.value(j).is_some() { 1.0 / self.w.x.sg0[j].max(crate::prec!(1e-300, 1e-30)) } else { 1e12 };
                s[(k + j, j)] = -v;
                s[(k + j, nc + j)] = v;
            }
        }
        // (RTS, rts.rs) the release of the safe start is a step of the calibration as well (the variance it adds is
        // the filter's model): its record, as for the walk. (RTS, open) a second hook beside `cal_walk`'s: without
        // it the records would tie the calibration before and after the release by the walk alone
        if self.rts.on {
            self.rts_cal(&s, crate::rts::SUB_RELEASE);
        }
        if crate::inglog8::on() {
            self.ing8_cal(1, 0.0, &M::from_fn(nc, nc, |i, j| s[(k + i, nc + j)]));
        }
        let piv = partial_qr(&mut s, nc, crate::prec!(1e-11, 1e-5));
        let r = tri_qr(&blk(&s, piv, nc, k + nc - piv, k + 1));
        self.rx = M::zeros(k, k);
        self.dx = V::zeros(k);
        let rr = r.nrows().min(k);
        set_blk_from(&mut self.rx, 0, 0, &r, 0, 0, rr, k);
        for i in 0..rr {
            self.dx[i] = r[(i, k)];
        }
    }
}

// ---- CHK=1
impl Win {
    /// the prediction of frame b from the state `ax` of the frame before it (id `a_id`) with the calibration `v`
    fn pred_with(&self, ax: &Nav, a_id: i32, b: &Fr, v: &CalVals) -> Nav {
        let mut imu = if self.x.raw_on && (v.td != self.x.v.td || v.ta != self.x.v.ta) { self.x.slice_at(a_id, b.id, v.td, v.ta).0 } else { b.imu.clone() };
        if self.x.comp_on() {
            for im in imu.iter_mut() {
                im.w += v.dg * im.w;
                im.a += v.da * im.a;
            }
        }
        if self.x.ext_on() {
            crate::pre::factor::set_ext(&v.ext);
            let p = predict(&self.g, ax, &imu, 0.0, 0.0, None);
            crate::pre::factor::set_ext(&self.x.v.ext);
            return p;
        }
        predict(&self.g, ax, &imu, 0.0, 0.0, None)
    }
    /// (CHK) The sensitivity of the prediction to the inertial calibration and the columns of the factor on it
    /// against central differences of the prediction and of the residual, relative, block by block (Dg, Da, td, ta).
    /// The columns hold the same approximation as those on the frames (the derivative of the attitude part of
    /// boxminus by the prediction taken as -1, exact at a zero residual): they are compared with the differences of
    /// the residual of a second frame placed at the prediction (zero residual: must agree), and with those of the
    /// actual residual (agree to about half the attitude residual in radians, times what the whitening makes of it;
    /// the columns on the two frames, checked the same way, show the size of that approximation). For the time
    /// offsets the differences are those of a piecewise linear function of the offset (the signal between two
    /// samples), whose slope jumps where an interpolation point crosses a sample: the step is 10 ns.
    pub fn imu_check(&self, st: &mut crate::stats::Stats, a: &Fr, b: &Fr) {
        let i3 = M3::identity();
        let ci = self.imu_c(&b.imu);
        let mut xp = Nav::default();
        let (phi, gc) = transition_cal(&self.g, &a.x, &ci, &b.imu, &b.ds, &(i3 + self.x.v.dg), &(i3 + self.x.v.da), Some(&mut xp));
        let jc = -b.linv * gc;
        let (mut gn, mut jn, mut jz) = (MIC::zeros(), MIC::zeros(), MIC::zeros());
        for &(_, j) in &self.x.icols {
            let h = if j < 15 { 1e-4 } else { 1e-8 };
            let (mut v1, mut v0) = (self.x.v, self.x.v);
            v1.imu_add(j, h);
            v0.imu_add(j, -h);
            let (x1, x0) = (self.pred_with(&a.x, a.id, b, &v1), self.pred_with(&a.x, a.id, b, &v0));
            gn.set_column(j, &(boxminus(&x1, &x0) / (2.0 * h)));
            jn.set_column(j, &(b.linv * (boxminus(&b.x, &x1) - boxminus(&b.x, &x0)) / (2.0 * h)));
            jz.set_column(j, &(b.linv * (boxminus(&xp, &x1) - boxminus(&xp, &x0)) / (2.0 * h)));
        }
        for (q, (c0, n)) in [(0usize, 9usize), (9, 6), (15, 1), (16, 1)].into_iter().enumerate() {
            if !self.x.icols.iter().any(|x| x.1 == c0) {
                continue;
            }
            let nrm = |m: &MIC| m.columns(c0, n).norm();
            let (g0, j0) = (nrm(&gc).max(crate::prec!(1e-300, 1e-30)), nrm(&jc).max(crate::prec!(1e-300, 1e-30)));
            st.imu_chk[q][0] = st.imu_chk[q][0].max(f64::from(nrm(&(gn - gc)) / g0));
            st.imu_chk[q][1] = st.imu_chk[q][1].max(f64::from(nrm(&(jz - jc)) / j0));
            st.imu_chk[q][2] = st.imu_chk[q][2].max(f64::from(nrm(&(jn - jc)) / j0));
        }
        let mut j = M15x30::zeros();
        j.fixed_view_mut::<15, 15>(0, 0).copy_from(&(-b.linv * phi));
        j.fixed_view_mut::<15, 15>(0, 15).copy_from(&b.linv);
        let mut fnum = M15x30::zeros();
        for c in 0..15 {
            let mut e = [0.0; 15];
            e[c] = 1e-6;
            let mut em = [0.0; 15];
            em[c] = -1e-6;
            let d = b.linv * (boxminus(&b.x, &predict(&self.g, &boxplus(&a.x, &e), &ci, 0.0, 0.0, None)) - boxminus(&b.x, &predict(&self.g, &boxplus(&a.x, &em), &ci, 0.0, 0.0, None))) / 2e-6;
            fnum.set_column(c, &d);
            let d = b.linv * (boxminus(&boxplus(&b.x, &e), &xp) - boxminus(&boxplus(&b.x, &em), &xp)) / 2e-6;
            fnum.set_column(15 + c, &d);
        }
        st.imu_chk_fr = st.imu_chk_fr.max(f64::from((fnum - j).norm() / j.norm().max(crate::prec!(1e-300, 1e-30))));
    }
    /// (CHK) The columns of an observation on the intrinsics, Gz at its measured position, against central
    /// differences of the pixel unprojected again with changed intrinsics (around the factory values); how much the
    /// Gz the observation holds differs from that (CALINTAT=1: it was taken at the predicted position); and the error
    /// of the first-order model at the current values.
    pub fn intr_check(&self, st: &mut crate::stats::Stats, o: &Ob, f: &Fr) {
        let x = &self.x;
        let nk = x.nk;
        let z0 = x.z0(f, o);
        let (h0, h1) = x.gz_rows(f, o);
        let mut fresh = [0.0 as Real; 2 * NKMAX];
        if !x.gz(&self.cam, o.cam, &z0, &mut fresh) {
            return;
        }
        let (g0, g1) = (&fresh[..nk], &fresh[nk..2 * nk]);
        let np = x.kcam[o.cam].as_ref().map(|k| k.model().num_projection_params()).unwrap_or(0);
        let (mut num, mut den) = (0.0 as Real, 0.0 as Real);
        let mut dat = 0.0 as Real;
        for q in 0..nk {
            let s = if x.kidx[q] < np { 1.0 } else { 1e-3 };
            dat += s * s * ((h0[q] - g0[q]) * (h0[q] - g0[q]) + (h1[q] - g1[q]) * (h1[q] - g1[q]));
        }
        for q in 0..nk {
            let s = if x.kidx[q] < np { 1.0 } else { 1e-3 };
            let h = 1e-4 * s;
            let mut kd = [0.0; NKMAX];
            kd[x.kidx[q]] = h;
            let zp = x.z_exact(&self.cam, o.cam, &z0, &kd);
            kd[x.kidx[q]] = -h;
            let zm = x.z_exact(&self.cam, o.cam, &z0, &kd);
            if let (Some(zp), Some(zm)) = (zp, zm) {
                let d = (zp - zm) / (2.0 * h);
                // (columns scaled to the size of the priors, so that they compare)
                num += s * s * (d - V2::new(g0[q], g1[q])).norm_squared();
                den += s * s * (g0[q] * g0[q] + g1[q] * g1[q]);
            }
        }
        if den > 0.0 {
            let e = (num / den).sqrt();
            st.intr_chk = st.intr_chk.max(f64::from(e));
            st.intr_chk_sum += f64::from(e);
            st.intr_chk_n += 1;
            st.intr_at += f64::from((dat / den).sqrt());
        }
        if let Some(ze) = x.z_exact(&self.cam, o.cam, &z0, &x.v.kd[o.cam]) {
            st.intr_lin = st.intr_lin.max(f64::from((ze - o.z).norm()));
        }
    }
}
impl crate::stats::Stats {
    /// (CHK, IMURAW) the segments cut from the raw samples against those of the tracks file
    pub fn raw_check(&mut self, file: &[Imu], cut: &[Imu]) {
        if file.len() != cut.len() {
            self.raw_chk_n += 1;
            return;
        }
        for (a, b) in file.iter().zip(cut) {
            self.raw_chk[0] = self.raw_chk[0].max((a.dt - b.dt).abs());
            self.raw_chk[1] = self.raw_chk[1].max(f64::from((a.w - b.w).norm()));
            self.raw_chk[2] = self.raw_chk[2].max(f64::from((a.a - b.a).norm()));
        }
    }
}
impl crate::brk::Brk {
    /// (CHK) The normal equations against differences of the gradient: for a column c of the calibration states of
    /// this module, (g(c + h) - g(c - h)) / 2h against the column of H. The residuals are linear in the camera
    /// intrinsics, so for them the two agree to rounding when no observation is on the slope of the Huber loss (the
    /// weights of the reweighting are then constants; run with HUBER=0 for that); for the inertial calibration H is
    /// the Gauss-Newton matrix, without the curvature of the factor times its residual.
    pub fn sys_check(&mut self, lam: Real) {
        let nc = self.w.n_cal;
        let (h0, _) = self.linearize(lam);
        let n = self.w.n;
        let saved = self.w.x.v;
        for a in 0..nc {
            let val = match self.w.x.value(a) {
                Some(v) => v,
                None => continue,
            };
            let _ = val;
            let intr = a < self.w.x.n_cal_p;
            let is_t = self.w.x.icols.iter().any(|x| x.0 == a && x.1 >= 15);
            let h = if intr { 1e-3 / self.rx_diag(a).max(1e-12) } else if is_t { 1e-8 } else { 1e-6 };
            let mut ds = vec![0.0; n];
            ds[a] = h;
            self.w.calx_step(&ds);
            let (_, g1) = self.linearize(lam);
            self.w.calx_set(&saved);
            ds[a] = -h;
            self.w.calx_step(&ds);
            let (_, g2) = self.linearize(lam);
            self.w.calx_set(&saved);
            let num = (g1 - g2) / (2.0 * h);
            let col = h0.column(a);
            let e = (&num - col).norm() / col.norm().max(crate::prec!(1e-300, 1e-30));
            let k = if intr { 0 } else { 1 };
            self.st.sys_chk[k] = self.st.sys_chk[k].max(f64::from(e));
        }
    }
    /// what the prior of a calibration column was given as information (1 / sigma), from the walk matrix's scale
    fn rx_diag(&self, a: usize) -> Real {
        self.w.x.sg0.get(a).map(|s| 1.0 / s).unwrap_or(1.0)
    }
}

/// The blocks i0 i1 i2 gm am td ta of CAL: their columns, priors (`sg`) and walks (`rw`) appended; the raw samples.
/// `have`: the calibration columns made so far (the extrinsics). Err(exit code).
pub fn setup(e: &mut crate::brk::Brk, s: &str, sg: &mut Vec<Real>, rw: &mut Vec<Real>, sim: bool) -> Result<(), i32> {
    use srif_models::priors as pr;
    let aria = env("PHARIA", 0.0) > 0.0;
    // (the names of the extrinsics columns)
    {
        let w = &mut e.w;
        w.x.names = vec![String::new(); w.n_cal];
        for k in 0..crate::MAXCAM {
            for a in 0..3 {
                if w.cal_col[k] >= 0 {
                    w.x.names[w.cal_col[k] as usize + a] = format!("r{}.{}", k, a);
                }
                if w.cal_t[k] >= 0 {
                    w.x.names[w.cal_t[k] as usize + a] = format!("t{}.{}", k, a);
                }
            }
        }
    }
    // ---- intrinsics
    let want_i: Vec<usize> = (0..e.w.tm.n.max(3).min(crate::MAXCAM)).filter(|k| s.contains(&format!("i{}", k))).collect();
    if !want_i.is_empty() {
        if sim {
            e.w.x.kcam = sim_kcam();
        } else {
            let path = match env_str("PHCAL") {
                Some(p) => p,
                None => {
                    eprintln!("CAL: the camera intrinsics (i0, i1) need the factory models (PHCAL)");
                    return Err(1);
                }
            };
            e.w.x.kcam = match read_kcam(&path, aria) {
                Some(k) => k,
                None => {
                    eprintln!("CAL: cannot read the camera models of {}", path);
                    return Err(1);
                }
            };
        }
        // (timing.rs) the factory models of the cameras 2 .. of the rig (the K line of their calibration files)
        for k in 2..e.w.tm.n {
            if !sim && e.w.tm.c[k].kprm.len() == 16 {
                e.w.x.kcam[k] = KCam::from_aria_cal(&e.w.tm.c[k].kprm).ok();
            } else if !sim && e.w.tm.c[k].kbprm.len() == 8 {
                e.w.x.kcam[k] = KCam::new(CameraModel::KannalaBrandtK3, &e.w.tm.c[k].kbprm).ok();
            }
        }
        let model = match e.w.x.kcam[want_i[0]].as_ref() {
            Some(k) => k.model(),
            None => {
                eprintln!("CAL: no model for camera {}", want_i[0]);
                return Err(1);
            }
        };
        let (np, nall) = (model.num_projection_params(), model.num_params());
        let sel = env_str("CALINT").unwrap_or_else(|| "all".into());
        let idx: Vec<usize> = match sel.as_str() {
            "f" => (0..np - 2).collect(),
            "fc" => (0..np).collect(),
            "all" => (0..nall).collect(),
            other => {
                let mut v: Vec<usize> = num_list(other).iter().map(|x| *x as usize).filter(|i| *i < nall).collect();
                v.sort();
                v.dedup();
                v
            }
        };
        if idx.is_empty() {
            eprintln!("CALINT: f, fc, all or a list of parameter indices (below {})", nall);
            return Err(1);
        }
        e.w.x.nk = idx.len();
        e.w.x.at_pred = env("CALINTAT", 1.0) > 0.0;
        for (q, i) in idx.iter().enumerate() {
            e.w.x.kidx[q] = *i;
        }
        let pn = model.param_names();
        for &k in &want_i {
            if e.w.x.kcam[k].as_ref().map(|c| c.model()) != Some(model) {
                eprintln!("CAL: camera {} has no model, or another model than camera {}", k, want_i[0]);
                return Err(1);
            }
            let (ps, pw) = (pr::camera_prior_sigma(e.w.x.kcam[k].as_ref().unwrap()), pr::camera_walk(e.w.x.kcam[k].as_ref().unwrap()));
            e.w.x.cal_k[k] = e.w.k as i32;
            e.add_cols(idx.len());
            e.w.n_cal += idx.len();
            for &i in &idx {
                let proj = i < np;
                let (mut s0, mut w0) = if proj { (env("CALINP", ps[i] as Real), env("CALINPRW", pw[i] as Real)) } else { (env("CALIND", ps[i] as Real), env("CALINDRW", pw[i] as Real)) };
                if proj && i + 2 >= np {
                    // (CALINCP<k>, CALINCPRW<k>; unset = as the other projection parameters) prior sigma and walk of
                    // camera k's principal point alone, px and px / sqrt(s): one camera's held, or constant in time
                    s0 = env(&format!("CALINCP{}", k), s0);
                    w0 = env(&format!("CALINCPRW{}", k), w0);
                }
                sg.push(s0);
                rw.push(w0);
                e.w.x.names.push(format!("i{}.{}", k, pn[i]));
            }
        }
    }
    // ---- (timing.rs) time offset and readout time of each camera evaluated at the moved pose: CAL tokens oc<k>, ro<k>
    // (RGB=1: tc, ro = camera 2), or the letters o, u of CAM<k>_STATES; priors CAM<k>_OFFSIG (2), CAM<k>_ROSIG (0.5)
    // ms, walks CAM<k>_OFFRW, CAM<k>_RORW (1e-3) ms per sqrt(s) (RGB=1: RGBTDSIG, RGBROSIG, RGBTDRW, RGBRORW for its
    // camera 2). Local columns of the points, as the intrinsics; camera by camera, the offset before the readout.
    if e.w.tm.on {
        for c in 0..e.w.tm.n {
            if !e.w.tm.c[c].on {
                continue;
            }
            e.w.x.rs_ref[c] = e.w.tm.c[c].ref_v;
            let leg = e.w.tm.c[c].name == "RGB" && c == 2;
            e.w.x.rs_legacy[c] = leg;
            let st = crate::rig::cam_str(c, "STATES");
            let want = [st.as_ref().map_or(crate::rig::cal_tok_offset(s, c), |v| v.contains('o')), st.as_ref().map_or(crate::rig::cal_tok_readout(s, c), |v| v.contains('u'))];
            for j in 0..2 {
                if !want[j] {
                    continue;
                }
                if j == 1 && !e.w.tm.c[c].rolling {
                    eprintln!("CAL: camera {}: a readout time state for a global-shutter camera", c);
                    return Err(1);
                }
                let (key, rwk, lk, lrw, ds) = if j == 0 { ("OFFSIG", "OFFRW", "RGBTDSIG", "RGBTDRW", 2.0) } else { ("ROSIG", "RORW", "RGBROSIG", "RGBRORW", 0.5) };
                let sig = crate::rig::cam_num(c, key, if leg { env(lk, ds as Real) } else { ds as Real });
                let walk = crate::rig::cam_num(c, rwk, if leg { env(lrw, 1e-3) } else { 1e-3 });
                e.w.x.cal_rs[c][j] = e.w.k as i32;
                e.w.tm.c[c].col[j] = e.w.k as i32;
                e.add_cols(1);
                e.w.n_cal += 1;
                sg.push(1e-3 * sig);
                rw.push(1e-3 * walk);
                let nm = e.w.x.rs_name(c, j);
                e.w.x.names.push(nm);
            }
        }
    }
    e.w.x.n_cal_p = e.w.n_cal;
    e.w.x.reset_s = env("CALRESET", 0.0);
    // ---- IMU matrices and time offsets
    let (gm, am, td, ta) = (s.contains("gm"), s.contains("am"), s.contains("td"), s.contains("ta"));
    if gm {
        e.w.x.cal_gm = e.w.k as i32;
        e.add_cols(9);
        e.w.n_cal += 9;
        for j in 0..9 {
            let diag = j / 3 == j % 3;
            sg.push(if diag { env("CALGSC", env("CALSC", pr::GYRO_SCALE_PRIOR_SIGMA as Real)) } else { env("CALNO", pr::GYRO_NONORTH_PRIOR_SIGMA as Real) });
            rw.push(if diag { env("CALSCRW", pr::GYRO_SCALE_WALK as Real) } else { env("CALNORW", pr::GYRO_NONORTH_WALK as Real) });
            e.w.x.icols.push((e.w.x.cal_gm as usize + j, j));
            e.w.x.names.push(format!("g{}{}", j / 3, j % 3));
        }
    }
    if am {
        e.w.x.cal_am = e.w.k as i32;
        e.add_cols(6);
        e.w.n_cal += 6;
        for j in 0..6 {
            let diag = j < 3;
            sg.push(if diag { env("CALSC", pr::ACCEL_SCALE_PRIOR_SIGMA as Real) } else { env("CALNO", pr::ACCEL_NONORTH_PRIOR_SIGMA as Real) });
            rw.push(if diag { env("CALSCRW", pr::ACCEL_SCALE_WALK as Real) } else { env("CALNORW", pr::ACCEL_NONORTH_WALK as Real) });
            e.w.x.icols.push((e.w.x.cal_am as usize + j, 9 + j));
            e.w.x.names.push(format!("a{}{}", DA_RC[j].0, DA_RC[j].1));
        }
    }
    if td {
        e.w.x.cal_td = e.w.k as i32;
        e.add_cols(1);
        e.w.n_cal += 1;
        sg.push(env("CALTD", pr::TD_REF_IMU_PRIOR_SIGMA as Real));
        rw.push(env("CALTDRW", pr::TD_REF_IMU_WALK as Real));
        e.w.x.icols.push((e.w.x.cal_td as usize, 15));
        e.w.x.names.push("td".into());
    }
    if ta {
        e.w.x.cal_ta = e.w.k as i32;
        e.add_cols(1);
        e.w.n_cal += 1;
        sg.push(env("CALTA", pr::TD_GYRO_ACCEL_PRIOR_SIGMA as Real));
        rw.push(env("CALTARW", pr::TD_GYRO_ACCEL_WALK as Real));
        e.w.x.icols.push((e.w.x.cal_ta as usize, 16));
        e.w.x.names.push("ta".into());
    }
    // ---- the further fields of the RC model, one CAL token each: gs g2 ao gn an (PREINT=1 only)
    // priors CALGS (1e-3 rad/s per m/s^2), CALG2 (1e-4 rad/s per (m/s^2)^2), CALAO (0.01 m), CALGN (1e-3 per rad/s and
    // per (rad/s)^2), CALAN (1e-3 per m/s^2 and per (m/s^2)^2); walks CALGSRW, CALG2RW, CALAORW, CALGNRW, CALANRW
    // (default 0: constants); CALNLORD (2): orders of the non-linearities (x^2, x^3)
    {
        let toks: Vec<bool> = crate::pre::factor::EXT_BLOCKS.iter().map(|(n, _, _)| s.contains(n)).collect();
        if toks.iter().any(|&b| b) {
            if !crate::pre::on() {
                eprintln!("CAL: the fields gs g2 ao gn an act inside the RC pre-integrator: they need PREINT=1");
                return Err(1);
            }
            // (merge 2026-11-25) known defect: with ao open the gm / am columns (from the midpoint recursion) are wrong
            // (CHK=1: the Dg columns 33 % off; report/preintegration.md section 8 item 5): refused until it is fixed
            if toks[2] && (gm || am) {
                eprintln!("CAL: the accelerometer axes offsets (ao) cannot be opened together with gm or am yet: with ao the gm / am columns of the factor are wrong (report/preintegration.md section 8 item 5); open ao alone or with gs g2 gn an");
                return Err(1);
            }
            let ords = (env("CALNLORD", 2.0) as usize).clamp(1, 2);
            let prior = [("CALGS", 1e-3), ("CALG2", 1e-4), ("CALAO", 0.01), ("CALGN", 1e-3), ("CALAN", 1e-3)];
            let walk = ["CALGSRW", "CALG2RW", "CALAORW", "CALGNRW", "CALANRW"];
            let mut mask = 0usize;
            for (q, &(name, first, n)) in crate::pre::factor::EXT_BLOCKS.iter().enumerate() {
                if !toks[q] {
                    continue;
                }
                let n = if q >= 3 { 3 * ords } else { n };
                mask |= 1 << q;
                e.w.x.cal_ext[q] = e.w.k as i32;
                e.add_cols(n);
                e.w.n_cal += n;
                for k in 0..n {
                    sg.push(env(prior[q].0, prior[q].1 as Real));
                    rw.push(env(walk[q], 0.0));
                    e.w.x.icols.push((e.w.x.cal_ext[q] as usize + k, NIC0 + first + k));
                    e.w.x.names.push(format!("{}{}", name, k));
                }
            }
            crate::pre::factor::set_ext_mask(mask, ords);
            crate::pre::factor::set_ext(&e.w.x.v.ext);
        }
    }
    if (td || ta) && !e.w.x.raw_on {
        eprintln!("CAL: the time offsets (td, ta) need the raw inertial samples (IMURAW, or PHDIR with imu0/data.csv)");
        return Err(1);
    }
    if e.w.cfg.lift && (e.w.x.nk > 0 || e.w.x.imu_on()) {
        eprintln!("CAL: the camera intrinsics, the IMU matrices and the time offsets (i0 i1 gm am td ta) are not supported with lifted points (LIFT)");
        return Err(1);
    }
    Ok(())
}

/// Rows W (upper triangular) with W' W = C^-1 for the covariance C = diag(sd)^2 with the pairs (a, b, rho), a < b,
/// correlated; a column with sd <= 0 gets 1e12 (not allowed to move).
pub fn whiten_pairs(sd: &[Real], cpl: &[(usize, usize, Real)]) -> M {
    let n = sd.len();
    let mut w = M::zeros(n, n);
    for a in 0..n {
        w[(a, a)] = if sd[a] > 0.0 { 1.0 / sd[a] } else { 1e12 };
    }
    for &(a, b, rho) in cpl {
        if !(sd[a] > 0.0 && sd[b] > 0.0 && a < b) {
            continue;
        }
        let d = 1.0 - rho * rho;
        let (i00, i01, i11) = (1.0 / (sd[a] * sd[a] * d), -rho / (sd[a] * sd[b] * d), 1.0 / (sd[b] * sd[b] * d));
        let r00 = i00.sqrt();
        let r01 = i01 / r00;
        w[(a, a)] = r00;
        w[(a, b)] = r01;
        w[(b, b)] = (i11 - r01 * r01).sqrt();
    }
    w
}

/// Experiment switches of the thermal / start-up work (srif-cal). All off by default; with none of them set nothing
/// here changes the estimator. Called in `cal::setup` (priors `sg`, walks `rw` of all calibration columns).
///   CALMEAN=<file>   mean of states of this module over time: header "# t <name> ..." (names as in the STATELOG
///                    header: i0.f i1.f g00 g11 g22 a00 ... td ta), lines "t value ...". Priors and walks hold for
///                    (value - mean(t)); names that are not states of the run are ignored.
///   CALPIN=1         the states of this module stay at their mean for the whole run (prior sigma / 1000, no walk):
///                    with CALMEAN the feed-forward correction, with no state estimated.
///   CALOPEN=<s>      (CALOPEN0=<a>, 0.1) they start, or leave CALHOLD, with a x the prior sigma and receive the rest
///                    of the prior variance evenly over s seconds.
///   CALFCPL=<d>      the focal lengths of cameras 0 and 1 coupled: prior sigma d (px) of their difference, the walk
///                    correlated alike (CALFCPLRW=<px / sqrt(s)>: walk of the difference).
///   CALHOLDBG=<rad/s>, CALHOLDMAX=<s> (30), CALMEANHOLD=1, CALXCOV=1: README.md, section "Calibration start".
/// (INITIT, INITITS are read in config.rs.)
pub fn setup_start(e: &mut crate::brk::Brk, sg: &[Real], rw: &[Real]) -> Result<(), i32> {
    let nc = e.w.n_cal;
    e.w.x.mean_cur = vec![0.0; nc];
    e.w.x.xcov = env("CALXCOV", 0.0) > 0.0;
    e.w.x.t_cal_first = env("CALT0", 0.0) > 0.0;
    e.w.x.mean_wait = if env("CALMEANHOLD", 0.0) > 0.0 { env("CALHOLD", 0.0) } else { 0.0 };
    e.w.x.hold_bg = if env("CALHOLD", 0.0) > 0.0 { env("CALHOLDBG", 0.0) } else { 0.0 };
    e.w.x.hold_max = env("CALHOLDMAX", 30.0);
    if let Some(path) = env_str("CALMEAN") {
        let txt = match std::fs::read_to_string(&path) {
            Ok(t) => t,
            Err(_) => {
                eprintln!("CALMEAN: cannot read {}", path);
                return Err(1);
            }
        };
        let mut cols: Vec<Option<usize>> = Vec::new();
        let mut used: Vec<String> = Vec::new();
        for ln in txt.lines() {
            if let Some(h) = ln.strip_prefix('#') {
                let tk: Vec<&str> = h.split_whitespace().collect();
                if cols.is_empty() && tk.first() == Some(&"t") {
                    for name in &tk[1..] {
                        let a = (0..nc).find(|a| e.w.x.names[*a] == *name && e.w.x.value(*a).is_some());
                        cols.push(a);
                        if a.is_some() {
                            used.push(name.to_string());
                        }
                    }
                    e.w.x.mean_col = cols.iter().flatten().copied().collect();
                }
                continue;
            }
            let v: Vec<f64> = ln.split_whitespace().map_while(|t| t.parse::<f64>().ok()).collect();
            if cols.is_empty() || v.len() != cols.len() + 1 {
                continue;
            }
            if let Some(l) = e.w.x.mean_t.last() {
                if !(v[0] > *l) {
                    continue;
                }
            }
            e.w.x.mean_t.push(v[0]);
            e.w.x.mean_v.push(cols.iter().zip(&v[1..]).filter(|(c, _)| c.is_some()).map(|(_, x)| *x as Real).collect());
        }
        if e.w.x.mean_t.is_empty() {
            eprintln!("CALMEAN: no header '# t <names>' or no line in {}", path);
            return Err(1);
        }
        e.w.x.mean_on = !e.w.x.mean_col.is_empty();
        eprintln!("CALMEAN: {} lines from {} (t {} .. {}), columns used: {}", e.w.x.mean_t.len(), path, e.w.x.mean_t[0], e.w.x.mean_t.last().unwrap(), used.join(" "));
    }
    let hold = env("CALHOLD", 0.0);
    let open_s = env("CALOPEN", 0.0);
    let open_a = env("CALOPEN0", 0.1);
    let cpl_d = env("CALFCPL", 0.0);
    let pin = env("CALPIN", 0.0) > 0.0;
    if !(open_s > 0.0 || cpl_d > 0.0 || pin) {
        return Ok(());
    }
    // the columns these switches manage: the states of this module
    let own: Vec<bool> = (0..nc).map(|a| e.w.x.value(a).is_some()).collect();
    // coupled pairs: the focal lengths of cameras 0 and 1
    let mut pairs: Vec<(usize, usize)> = Vec::new();
    if cpl_d > 0.0 && e.w.x.cal_k[0] >= 0 && e.w.x.cal_k[1] >= 0 {
        for q in 0..e.w.x.nk {
            let (a, b) = (e.w.x.cal_k[0] as usize + q, e.w.x.cal_k[1] as usize + q);
            let n = &e.w.x.names[a];
            if n.ends_with(".f") || n.ends_with(".fx") || n.ends_with(".fy") {
                pairs.push((a, b));
            }
        }
    }
    let rho_of = |d: Real, sa: Real, sb: Real| -> Real { (1.0 - d * d / (2.0 * sa * sb)).clamp(0.0, 0.999999) };
    let cpl_p: Vec<(usize, usize, Real)> = pairs.iter().map(|&(a, b)| (a, b, rho_of(cpl_d, sg[a], sg[b]))).collect();
    let d_rw = env("CALFCPLRW", -1.0);
    let cpl_w: Vec<(usize, usize, Real)> = pairs.iter().zip(&cpl_p).map(|(&(a, b), p)| (a, b, if d_rw >= 0.0 && rw[a] > 0.0 && rw[b] > 0.0 { rho_of(d_rw, rw[a], rw[b]) } else { p.2 })).collect();
    // the prior they start with
    let s0: Real = if hold > 0.0 || pin { 1e-3 } else if open_s > 0.0 { open_a } else { 1.0 };
    let sd0: Vec<Real> = (0..nc).map(|a| s0 * sg[a]).collect();
    let w0 = whiten_pairs(&sd0, &cpl_p);
    for a in 0..nc {
        for b in 0..nc {
            if own[a] && own[b] {
                e.rx[(a, b)] = w0[(a, b)];
            }
        }
    }
    // the walk: correlated for the coupled pairs, none with CALPIN (the extrinsics keep theirs)
    if pin || !pairs.is_empty() {
        let sdw: Vec<Real> = (0..nc).map(|a| if pin { 0.0 } else { rw[a] }).collect();
        let ww = whiten_pairs(&sdw, &cpl_w);
        for a in 0..nc {
            for b in 0..nc {
                if own[a] && own[b] {
                    e.w.cal_w[(a, b)] = ww[(a, b)];
                }
            }
        }
    }
    if pin {
        if e.w.x.mean_wait > 0.0 {
            // (with CALMEANHOLD: the mean starts when the hold ends; nothing is widened then)
            e.w.x.pin_only = true;
            e.w.x.reset_s = hold;
        } else {
            e.w.x.reset_s = 0.0;
        }
        eprintln!("CALPIN: the states of calx.rs stay at their mean (sigma / 1000, no walk){}", if e.w.x.pin_only { ", from the end of the hold on" } else { "" });
        return Ok(());
    }
    // the variance they get when CALHOLD ends
    let s1: Real = if open_s > 0.0 { open_a } else { 1.0 };
    if hold > 0.0 {
        let sd1: Vec<Real> = (0..nc).map(|a| if own[a] { s1 * sg[a] } else { 0.0 }).collect();
        e.w.x.w_infl = whiten_pairs(&sd1, &cpl_p);
    }
    // the walk while they open: walk variance + (1 - a^2) prior variance / s per second
    if open_s > 0.0 {
        let f = (1.0 - open_a * open_a).max(0.0) / open_s;
        let sdo: Vec<Real> = (0..nc).map(|a| if own[a] { (rw[a] * rw[a] + f * sg[a] * sg[a]).sqrt() } else { 0.0 }).collect();
        let cpl_o: Vec<(usize, usize, Real)> = cpl_p.iter().zip(&cpl_w).map(|(p, w)| (p.0, p.1, ((w.2 * rw[p.0] * rw[p.1] + f * p.2 * sg[p.0] * sg[p.1]) / (sdo[p.0] * sdo[p.1])).clamp(0.0, 0.999999))).collect();
        let wo = whiten_pairs(&sdo, &cpl_o);
        let mut cw = e.w.cal_w.clone();
        for a in 0..nc {
            for b in 0..nc {
                if own[a] && own[b] {
                    cw[(a, b)] = wo[(a, b)];
                }
            }
        }
        e.w.x.w_open = cw;
        e.w.x.open_s = open_s;
        // (CALHOLDBG: the opening starts at the actual release, set then)
        e.w.x.open_from = if e.w.x.hold_bg > 0.0 { 1e30 } else { hold.max(0.0) };
    }
    eprintln!(
        "calibration start: hold {} s{}, open {} s from {} x sigma, focal lengths coupled {} px ({} pairs){}",
        g6(hold),
        "",
        g6(open_s),
        g6(s1),
        g6(cpl_d),
        pairs.len(),
        if e.w.cfg.init_it > 0 { format!(", {} iterations for {} s", e.w.cfg.init_it, g6(e.w.cfg.init_its)) } else { String::new() }
    );
    Ok(())
}

/// IMURAW (or, with td / ta in CAL, $PHDIR/imu0/data.csv): the raw samples and the time of every frame on their
/// clock. `stamp_s`, `stamp_f`: whole seconds and the rest of every frame time. Err(exit code).
pub fn load_raw(x: &mut CalX, cal: &str, stamp_s: &[i64], stamp_f: &[f64]) -> Result<(), i32> {
    let wanted = cal.contains("td") || cal.contains("ta");
    let path = match env_str("IMURAW") {
        // IMURAW=phdir: $PHDIR/imu0/data.csv (for the clip tests, which run several recordings)
        Some(p) if p == "phdir" => match env_str("PHDIR") {
            Some(d) => format!("{}/imu0/data.csv", d),
            None => {
                eprintln!("IMURAW=phdir: PHDIR is not set");
                return Err(1);
            }
        },
        Some(p) => p,
        None => match (wanted, env_str("PHDIR")) {
            (true, Some(d)) => format!("{}/imu0/data.csv", d),
            _ => return Ok(()),
        },
    };
    if stamp_s.is_empty() {
        return Ok(());
    }
    let origin = stamp_s[0];
    let mut raw = match read_raw(&path, origin) {
        Ok(r) => r,
        Err(m) => {
            eprintln!("IMURAW: {}", m);
            return Err(1);
        }
    };
    // (the first and the last sample held for 50 ms beyond the file: a time offset moves the window of the first or
    //  of the last frame past the samples by a fraction of a millisecond)
    let (first, last) = (raw[0], raw[raw.len() - 1]);
    let mut padded: Vec<ImuSample> = (1..=50).rev().map(|k| ImuSample { t: first.t - 1e-3 * k as f64, ..first }).collect();
    padded.append(&mut raw);
    padded.extend((1..=50).map(|k| ImuSample { t: last.t + 1e-3 * k as f64, ..last }));
    let raw = padded;
    x.fr_t = stamp_s.iter().zip(stamp_f).map(|(s, f)| (s - origin) as f64 + f).collect();
    eprintln!("IMURAW: {} samples from {} ({} .. {} s; frames {} .. {} s)", raw.len(), path, g6(raw[0].t), g6(raw[raw.len() - 1].t), g6(x.fr_t[0]), g6(*x.fr_t.last().unwrap()));
    x.raw = Arc::new(raw);
    x.raw_on = true;
    Ok(())
}

#[cfg(test)]
mod tests {
    use super::*;
    fn aria() -> CalX {
        let mut x = CalX::default();
        // (the left camera of a pair of Aria glasses)
        let k = [
            242.063130298, 318.806063307, 240.490070368, -0.0277656959374, 0.104661978063, -0.0752210023754, 0.0142486091331, 0.000849837046493, -0.000390872511726,
            0.000328355030879, 0.000291278569013, -0.00114683973422, -0.000284116150359, -0.000549597781897, -6.06459582718e-05,
        ];
        x.kcam[0] = Some(KCam::new(CameraModel::Fisheye624, &k).unwrap());
        x.nk = 15;
        for q in 0..15 {
            x.kidx[q] = q;
        }
        x
    }
    fn tumvi() -> CalX {
        let mut x = CalX::default();
        let k = [190.97847715128717, 190.9733070521226, 254.93170605935475, 256.8974428996504, 0.0034823894022493434, 0.0007150348452162257, -0.0020532361418706202, 0.00020293673591811182];
        x.kcam[0] = Some(KCam::new(CameraModel::KannalaBrandtK3, &k).unwrap());
        x.nk = 8;
        for q in 0..8 {
            x.kidx[q] = q;
        }
        x
    }
    /// The first-order model of a change of the intrinsics against the pixel unprojected again, over the field of
    /// view, for changes of the size of the priors (1 px, 1e-3): error in pixels. Also Gz against central differences.
    /// `cargo test --release -p srif -- --nocapture first_order`
    // (single precision: not run; the finite differences of these checks have steps of 1e-4 .. 1e-7 and a tolerance
    //  of 1e-6, which single precision cannot resolve; the models they check are in double, srif-models)
    #[test]
    #[cfg_attr(feature = "f32", ignore)]
    fn first_order_intrinsics() {
        for (name, x, f, cx, cy, rmax) in [("Aria Fisheye624", aria(), 242.06, 318.8, 240.5, 300.0), ("TUM-VI Kannala-Brandt", tumvi(), 190.98, 254.9, 256.9, 250.0)] {
            let ideal = Ideal { kb: true, sigma: 300.0 * 0.3 / f };
            let kc = x.kcam[0].clone().unwrap();
            let pn = kc.model().param_names();
            let np = kc.model().num_projection_params();
            // (pixels per unit of z: the ideal camera has the focal length f in pixels)
            let px = 0.3;
            let (mut worst, mut worst_fd) = (vec![0.0 as Real; x.nk], 0.0 as Real);
            let (mut worst_all, mut n) = (0.0 as Real, 0);
            let mut gz = [0.0; 2 * NKMAX];
            for iu in 0..33 {
                for iv in 0..33 {
                    let p = V2::new(cx + (iu as Real - 16.0) * rmax / 16.0, cy + (iv as Real - 16.0) * rmax / 16.0);
                    if (p - V2::new(cx, cy)).norm() > rmax {
                        continue;
                    }
                    let ray = match kc.unproject(&p.cast::<f64>()) {
                        Some(r) if r.z > 0.1 => r,
                        _ => continue,
                    };
                    let z0 = ideal.project(&V3::new((ray.x / ray.z) as Real, (ray.y / ray.z) as Real, 1.0), None);
                    assert!(x.gz(&ideal, 0, &z0, &mut gz));
                    n += 1;
                    let mut all = [0.0; NKMAX];
                    for q in 0..x.nk {
                        let s = if q < np { 1.0 } else { 1e-3 };
                        let mut kd = [0.0; NKMAX];
                        kd[q] = s;
                        all[q] = if q % 2 == 0 { s } else { -s };
                        let ze = x.z_exact(&ideal, 0, &z0, &kd).unwrap();
                        let zl = z0 + V2::new(gz[q], gz[x.nk + q]) * s;
                        worst[q] = worst[q].max(px * (ze - zl).norm());
                        // central difference with a small step
                        let h = 1e-4 * s;
                        kd[q] = h;
                        let zp = x.z_exact(&ideal, 0, &z0, &kd).unwrap();
                        kd[q] = -h;
                        let zm = x.z_exact(&ideal, 0, &z0, &kd).unwrap();
                        let fd = (zp - zm) / (2.0 * h);
                        let an = V2::new(gz[q], gz[x.nk + q]);
                        // (as the error, in pixels, of the shift of a change of the size of the prior)
                        worst_fd = worst_fd.max(px * s * (fd - an).norm());
                    }
                    // every parameter changed at once
                    let ze = x.z_exact(&ideal, 0, &z0, &all).unwrap();
                    let mut zl = z0;
                    for q in 0..x.nk {
                        zl += V2::new(gz[q], gz[x.nk + q]) * all[q];
                    }
                    worst_all = worst_all.max(px * (ze - zl).norm());
                }
            }
            println!("{}: {} pixels within {} px of the centre; Gz against central differences: {:.2e} px for a change of 1 px / 1e-3", name, n, rmax, worst_fd);
            println!("  largest error of the first-order model (px) for a change of 1 px / 1e-3 of one parameter:");
            for q in 0..x.nk {
                println!("    {:>3} {:.5}", pn[q], worst[q]);
            }
            println!("  all parameters changed together (signs alternating): {:.5} px", worst_all);
            assert!(worst_fd < crate::tol(1e-6));
            assert!(worst_all < 1.0);
        }
    }
    /// the sensitivity of the prediction to [Dg | Da | td | ta] against central differences
    #[test]
    #[cfg_attr(feature = "f32", ignore)]
    fn inertial_sensitivity() {
        let g = Inertial::new(9.81);
        // raw samples at 1 kHz of a smooth motion
        let raw: Vec<ImuSample> = (0..400)
            .map(|k| {
                let t = 1e-3 * k as f64 + 3e-5 * ((k * 7) % 5) as f64;
                ImuSample { t, gyro: nalgebra::Vector3::new(0.9 * (11.0 * t).sin(), -0.7 * (7.0 * t).cos(), 0.5 + 0.3 * (5.0 * t).sin()), accel: nalgebra::Vector3::new(2.0 * (9.0 * t).sin(), 9.7 + (6.0 * t).cos(), 1.5 * (4.0 * t).cos()) }
            })
            .collect();
        let mut x = CalX::default();
        x.raw = Arc::new(raw);
        x.raw_on = true;
        x.fr_t = vec![0.0503, 0.2507];
        x.cal_gm = 0;
        x.cal_am = 9;
        x.v.dg = M3::new(1e-3, -2e-3, 0.5e-3, 3e-3, -1e-3, 1e-3, -2e-3, 0.7e-3, 2e-3);
        x.v.da = M3::new(1e-3, 2e-3, -1e-3, 0.0, -2e-3, 3e-3, 0.0, 0.0, 1.5e-3);
        x.v.td = 2.3e-4;
        x.v.ta = -4.1e-4;
        let mut x0 = Nav::default();
        x0.r = exp_r(&V3::new(0.1, 0.2, -0.3));
        x0.v = V3::new(1.0, 0.5, -0.2);
        x0.ba = V3::new(0.01, -0.02, 0.03);
        x0.bg = V3::new(0.002, 0.001, -0.003);
        let pred = |x: &CalX| -> Nav {
            let (imu, _) = x.slice(0, 1);
            predict(&g, &x0, &x.comp(&imu), 0.0, 0.0, None)
        };
        let (imu, ds) = x.slice(0, 1);
        let i3 = M3::identity();
        let mut xp = Nav::default();
        let (phi, gc) = transition_cal(&g, &x0, &x.comp(&imu), &imu, &ds, &(i3 + x.v.dg), &(i3 + x.v.da), Some(&mut xp));
        assert!(boxminus(&xp, &pred(&x)).norm() < crate::tol(1e-13));
        assert!((phi - transition(&g, &x0, &x.comp(&imu), None)).norm() < crate::tol(1e-12));
        for j in 0..NIC {
            let h = if j < 15 { 1e-5 } else { 1e-7 };
            let (mut a, mut b) = (CalX::default(), CalX::default());
            for (y, s) in [(&mut a, 1.0), (&mut b, -1.0)] {
                y.raw = x.raw.clone();
                y.raw_on = true;
                y.fr_t = x.fr_t.clone();
                y.cal_gm = 0;
                y.cal_am = 9;
                y.v = x.v;
                y.v.imu_add(j, s * h);
            }
            let num = boxminus(&pred(&a), &pred(&b)) / (2.0 * h);
            let an = gc.column(j);
            assert!((num - an).norm() < crate::tol(2e-5) * (1.0 + an.norm()), "column {}: {} against {}", j, num.transpose(), an.transpose());
        }
    }
}
