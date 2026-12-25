//! `srif bridge <tracks.txt> <trajectory> <out>`: the gaps of a run of several segments (restarts after a divergence or
//! a loss of tracking, `<trajectory>.seg`) bridged with the filter's own inertial model, and the segments joined into
//! one trajectory in one world frame.
//!
//! **Setup.** The run's settings come from the environment exactly as for `srif real` (the run scripts give both the
//! same environment: `srif/bridge.sh`), and the same functions build the inertial model: `io::load_rig` (the frame
//! times, the inertial samples of every frame interval, the noise densities `sa`, `sg` of the tracks file times
//! NOISE / NA / NG, the bias walks BAW / BGW, gravity GRAVITY, the Earth's rate EARTH*), `timing::setup`,
//! `calx::load_raw` (IMURAW) and `cal::setup` (the calibration states of CAL). The images and the label maps are not
//! read. Every frame interval is integrated by `nav::predict` / `nav::transition` (which take the RC pre-integrator with
//! PREINT=1), with the samples compensated by `Win::imu_c` and, with raw samples, cut by `CalX::slice_at` at the time
//! offsets.
//!
//! **One bridge.** Frames k = 0 .. N: frame 0 is b (the previous segment's last kept pose, or BRGBBACK seconds before
//! it), frame N is c (BRGCDELAY seconds into the next segment), the frames between are the recording's frames. Known
//! exactly: the full state at b (position and heading of b are the reference); of the state at c, in the next
//! segment's own world, what does not depend on that world: the velocity in the body frame, the direction of gravity in
//! the body frame (two components), the two biases (11 constraints). The estimate is the most probable trajectory
//! given the samples, the filter's noise model and these exact end conditions: an iterated Kalman smoother with one
//! terminal, noise-free measurement. With the current trajectory xh (the first one predicted forward from b), per
//! interval f_k = predict(xh_k) with its covariance Q_k (noise densities and bias walks of the filter), Phi_k the
//! transition at xh_k, d_k = xh_{k+1} [-] f_k; forward m_{k+1} = Phi_k m_k - d_k, P_{k+1} = Phi_k P_k Phi_k' + Q_k from
//! m_0 = 0, P_0 = 0; at N the residual r = z - h(xh_N) - H m_N, S = H P_N H', lambda_N = H' S^-1 r; backward
//! lambda_k = Phi_k' lambda_{k+1}, delta_k = m_k + P_k lambda_k, xh_k <- xh_k [+] delta_k. Iterated until the largest
//! position change is below BRGTOL; P is never inverted. The algebra of the smoother is in double.
//!
//! **The calibration across the gap** (BRGCAL): the inertial calibration states of the run (CAL tokens gm am td ta and
//! the further RC fields) are read at b and at c from the calibration table of `srif smooth` (BRGCALTAB) and, per
//! frame interval, interpolated linearly in time at the interval's middle (`interp`), held at b's values (`hold`), or
//! not applied (`off`: the samples as the data file has them).
//!
//! **Placement.** The next segment and all later ones are rotated about the vertical and translated so that the
//! segment's pose at c is the bridge's pose at c; the segments are otherwise rigid. The lines of the gap carry the
//! bridge's states with 0 observations and 0 points (bridge-only); the lines of the next segment between its first
//! pose and c, and with BRGBBACK the previous segment's lines after b, carry the bridge's states and keep their
//! observation counts (replaced).
//!
//! **The barometer** (BRGBARO=<file> of lines `t pressure_Pa ...`): the height change from b to c of the standard
//! atmosphere, of the median pressures within BRGBAROWIN seconds of each end. The bridge is first solved without it
//! (its vertical displacement p_N.z - p_0.z, the world's z being up, and that displacement's posterior standard
//! deviation give the test: the innovation in standard deviations); then, unless BRGBAROUSE=0, once more with the
//! terminal measurement extended by one noisy row, p_N.z - p_0.z = dz_baro with standard deviation BRGBAROSD
//! (S = H P_N H' + R, R zero for the 11 exact rows); that solve gives the placement and the states.
//!
//! **Retries** (BRGCHI2, BRGRETRY): a solve whose nis exceeds BRGCHI2, or whose barometer's test is at least
//! BRGBAROFLAG standard deviations, is inconsistent (an end state is wrong, typically the previous segment's last
//! seconds); the gap is then solved again with b earlier and c later by the tries of BRGRETRY in order (`choose`), and
//! the first consistent one is used for everything; none: the base, flagged `fail`.
//!
//! **The position fixes** (BRGGPS=<file> of lines `t east north sigma`): the previous segment's stretch ending at b
//! (side A) and the next segment's stretch starting at c (side B) are each aligned to their fixes (a rotation about the
//! vertical and a translation, `align`); the two alignments give the horizontal displacement b -> c and the placement
//! yaw with a covariance (`relative`), independently of the inertial data. Tested against the solve without the
//! barometer and the fixes (gps_chi2, never a reason for a retry), and, unless BRGGPSUSE=0, applied as three noisy
//! rows of the final solve's terminal measurement (`pass_g`, `terminal_rows`). BRGBGSD > 0: in a final solve that
//! applies the fixes' prior the gyroscope biases of the two ends are estimates of that standard deviation instead of
//! exact (elsewhere they stay exact: without an outside reference for the placement the exact conditions are the
//! better assumption).
//!
//! **Segments left out** (BRGDROP=auto): the leading ones, a first segment shorter than BRGDROPLEAD (it ended within
//! the filter's start phase, the calibration's hold and opening, and has not settled) with the following ones that are
//! shorter than BRGDROPLEAD too, up to the first segment of at least BRGDROPLEAD; the joined trajectory then begins with
//! that segment as the input places it. Then the inner ones: after the first kept segment and before the last, shorter
//! than BRGDROPLEN.
//!
//! Output `<out>`: the joined trajectory, one line per frame from the first pose to the last, the format of
//! `io::traj_line` (lines not changed are copied as they are); `<out>.brg`: one line per bridge (`BRG_HEAD`); with
//! BRGBARO or BRGGPS also `<out>.cond`: per bridge the conditions beyond the exact end conditions (`COND_HEAD`).
use crate::Real;
use crate::calx::{CalVals, CalX};
use crate::config::{env_str, Config};
use crate::fmt::{g, g6, row};
use crate::mat::*;
use crate::nav::*;
use crate::points::Win;
use crate::pre::factor::NEXT;
use crate::restart::best_yaw;
use nalgebra::{SMatrix, SVector};

type M15d = SMatrix<f64, 15, 15>;
type V15d = SVector<f64, 15>;
type H11 = SMatrix<f64, 11, 15>;
type V11 = SVector<f64, 11>;
type M4d = SMatrix<f64, 4, 4>;
type V3d = nalgebra::Vector3<f64>;
type M3d = nalgebra::Matrix3<f64>;
type V2d = nalgebra::Vector2<f64>;
type M2d = nalgebra::Matrix2<f64>;

fn d15(m: &M15) -> M15d {
    M15d::from_fn(|i, j| f64::from(m[(i, j)]))
}
fn m3d(m: &M3) -> M3d {
    M3d::from_fn(|i, j| f64::from(m[(i, j)]))
}
fn v3d(v: &V3) -> V3d {
    V3d::new(f64::from(v.x), f64::from(v.y), f64::from(v.z))
}
/// `nav::boxminus` (a [-] b) in double: the rotation is the one nearest to Rb' Ra, so that a state against itself is
/// exactly zero also when its attitude matrix is not exactly orthogonal (single precision)
fn boxminus_d(a: &Nav, b: &Nav) -> V15d {
    let m = m3d(&b.r).transpose() * m3d(&a.r);
    let r = nalgebra::Rotation3::from_matrix_eps(&m, 1e-15, 50, nalgebra::Rotation3::identity());
    let mut d = V15d::zeros();
    d.fixed_rows_mut::<3>(0).copy_from(&v3d(&(a.p - b.p)));
    d.fixed_rows_mut::<3>(3).copy_from(&r.scaled_axis());
    d.fixed_rows_mut::<3>(6).copy_from(&v3d(&(a.v - b.v)));
    d.fixed_rows_mut::<3>(9).copy_from(&v3d(&(a.ba - b.ba)));
    d.fixed_rows_mut::<3>(12).copy_from(&v3d(&(a.bg - b.bg)));
    d
}
fn sk(v: &V3d) -> M3d {
    M3d::new(0.0, -v.z, v.y, v.z, 0.0, -v.x, -v.y, v.x, 0.0)
}

/// how the inertial calibration states are applied across a gap
#[derive(Clone, Copy, Debug, PartialEq)]
pub enum CalMode {
    /// linear in time between their values at b and at c
    Interp,
    /// b's values over the whole gap
    Hold,
    /// none (the samples as the data file has them)
    Off,
}
impl CalMode {
    pub fn name(&self) -> &'static str {
        match self {
            CalMode::Interp => "interp",
            CalMode::Hold => "hold",
            CalMode::Off => "off",
        }
    }
}

/// one frame interval of a bridge: the samples as the filter integrates them, and the further RC fields in force
pub struct Interval {
    pub imu: Vec<Imu>,
    pub ext: Option<[Real; NEXT]>,
}

/// the inertial calibration values a fraction `s` of the way from `a` to `b` (the states of `x.icols`; the rest as `a`)
pub fn lerp_cal(x: &CalX, a: &CalVals, b: &CalVals, s: f64) -> CalVals {
    let mut v = *a;
    for &(_, j) in &x.icols {
        v.imu_add(j, (s * f64::from(b.imu(j) - a.imu(j))) as Real);
    }
    v
}

/// The frame intervals between consecutive `nodes` (frame index, time): the samples of the frames in between (`imu[i]`:
/// from frame i - 1 to frame i; with raw samples, `CalX::slice_at` at the interval's time offsets), compensated with
/// the calibration values of the interval (`Win::imu_c`) at its middle as `mode` says.
pub fn intervals(w: &mut Win, imu: &[Vec<Imu>], nodes: &[(usize, f64)], vb: &CalVals, vc: &CalVals, mode: CalMode) -> Result<Vec<Interval>, String> {
    let (t0, t1) = (nodes[0].1, nodes[nodes.len() - 1].1);
    let span = t1 - t0;
    let keep = w.x.v;
    let mut out = Vec::with_capacity(nodes.len().saturating_sub(1));
    for p in nodes.windows(2) {
        let ((fa, ta), (fb, tb)) = (p[0], p[1]);
        if fb <= fa {
            w.x.v = keep;
            return Err(format!("frames out of order: {} then {}", fa, fb));
        }
        let s = if span > 0.0 { (0.5 * (ta + tb) - t0) / span } else { 0.0 };
        let v = match mode {
            CalMode::Off => CalVals::default(),
            CalMode::Hold => *vb,
            CalMode::Interp => lerp_cal(&w.x, vb, vc, s),
        };
        let raw: Vec<Imu> = if w.x.raw_on { w.x.slice_at(fa as i32, fb as i32, v.td, v.ta).0 } else { imu[fa + 1..=fb].concat() };
        let dt: f64 = raw.iter().map(|m| m.dt).sum();
        if raw.is_empty() || (dt - (tb - ta)).abs() > 0.05 {
            w.x.v = keep;
            return Err(format!("frames {} .. {} (t {} .. {}): the inertial samples cover {} s of {} s", fa, fb, g(ta, 12), g(tb, 12), g6(dt), g6(tb - ta)));
        }
        w.x.v = v;
        let c = w.imu_c(&raw).into_owned();
        out.push(Interval { imu: c, ext: if w.x.ext_on() { Some(v.ext) } else { None } });
    }
    w.x.v = keep;
    Ok(out)
}

fn set_ext(iv: &Interval) {
    if let Some(e) = &iv.ext {
        crate::pre::factor::set_ext(e);
    }
}

/// what is known at c (from the next segment's state there, in its own world): the velocity in the body frame, the
/// direction of gravity in the body frame with a basis of the plane orthogonal to it, the biases
pub struct Ends {
    pub vb: V3d,
    pub u: V3d,
    pub basis: [V3d; 2],
    pub ba: V3d,
    pub bg: V3d,
}
/// the rotation nearest to the attitude matrix, in double (in single precision a propagated attitude matrix is not
/// exactly orthogonal)
fn rot_d(m: &M3) -> M3d {
    nalgebra::Rotation3::from_matrix_eps(&m3d(m), 1e-15, 50, nalgebra::Rotation3::identity()).into_inner()
}
pub fn ends_of(x: &Nav) -> Ends {
    let r = rot_d(&x.r);
    let u = r.transpose() * V3d::new(0.0, 0.0, 1.0);
    let a = if u.x.abs() < 0.9 { V3d::new(1.0, 0.0, 0.0) } else { V3d::new(0.0, 1.0, 0.0) };
    let b1 = (a - u * a.dot(&u)).normalize();
    let b2 = u.cross(&b1);
    Ends { vb: r.transpose() * v3d(&x.v), u, basis: [b1, b2], ba: v3d(&x.ba), bg: v3d(&x.bg) }
}
/// z - h(x) of the 11 end conditions (body velocity 3, gravity direction 2, accelerometer bias 3, gyroscope bias 3)
/// and H, the Jacobian of h in the error coordinates of `nav::boxplus`
fn resid(x: &Nav, z: &Ends) -> (V11, H11) {
    let r = rot_d(&x.r);
    let vb = r.transpose() * v3d(&x.v);
    let u = r.transpose() * V3d::new(0.0, 0.0, 1.0);
    let mut res = V11::zeros();
    let mut h = H11::zeros();
    res.fixed_rows_mut::<3>(0).copy_from(&(z.vb - vb));
    h.fixed_view_mut::<3, 3>(0, 3).copy_from(&sk(&vb));
    h.fixed_view_mut::<3, 3>(0, 6).copy_from(&r.transpose());
    for a in 0..2 {
        res[3 + a] = -z.basis[a].dot(&u);
        h.fixed_view_mut::<1, 3>(3 + a, 3).copy_from(&(z.basis[a].transpose() * sk(&u)));
    }
    res.fixed_rows_mut::<3>(5).copy_from(&(z.ba - v3d(&x.ba)));
    res.fixed_rows_mut::<3>(8).copy_from(&(z.bg - v3d(&x.bg)));
    for a in 0..3 {
        h[(5 + a, 9 + a)] = 1.0;
        h[(8 + a, 12 + a)] = 1.0;
    }
    (res, h)
}
/// the size of the end conditions' misfit: body velocity (m/s), gravity direction (rad), biases
pub fn misfit(x: &Nav, z: &Ends) -> [f64; 4] {
    let (res, _) = resid(x, z);
    let u = rot_d(&x.r).transpose() * V3d::new(0.0, 0.0, 1.0);
    [res.fixed_rows::<3>(0).norm(), u.cross(&z.u).norm().atan2(u.dot(&z.u)), res.fixed_rows::<3>(5).norm(), res.fixed_rows::<3>(8).norm()]
}

/// the states predicted forward from `xb` over the intervals (the first trajectory of the iteration)
pub fn forward(w: &Win, xb: &Nav, iv: &[Interval]) -> Vec<Nav> {
    let mut x = Vec::with_capacity(iv.len() + 1);
    x.push(*xb);
    for (k, i) in iv.iter().enumerate() {
        set_ext(i);
        // the same call as the smoother's pass (with the covariance), so that its d_k is zero at this trajectory
        let mut q = M15::zeros();
        let n = predict(&w.g, &x[k], &i.imu, w.sa, w.sg, Some(&mut q));
        x.push(n);
    }
    x
}

/// The barometric condition of a bridge (BRGBARO): the vertical displacement from b to c, p_N.z - p_0.z (the world's z
/// is up: gravity is (0, 0, -g)), measured as `dz` with variance `var`; one more, noisy, row of the terminal
/// measurement
#[derive(Clone, Copy, Debug)]
pub struct Baro {
    pub dz: f64,
    pub var: f64,
}

/// one pass of the smoother at the trajectory `xh`
pub struct Pass {
    /// the correction of every state (error coordinates)
    pub delta: Vec<V15d>,
    /// r' S^-1 r (with the barometric row: of all 12 rows), and r = z - h(xh_N) - H m_N of the 11 end conditions
    pub chi2: f64,
    pub r: V11,
    /// the barometric row's r (NaN without it)
    pub rb: f64,
    /// the posterior covariance at c (error coordinates at xh_N) and of the placement: position (3) and heading
    /// (rotation about the world's vertical)
    pub pplus: M15d,
    pub cov4: M4d,
}

/// The terminal measurement of the smoother: rows H (D x 15) with z - h(xh_N) = `r0`, at the forward pass's m_N, P_N;
/// all rows exact except the last with variance `var_last` (S = H P_N H' + R, R zero but that one). Returns lambda_N,
/// r' S^-1 r, r and the posterior P_N - P_N H' S^-1 H P_N.
fn terminal<const D: usize>(h: &SMatrix<f64, D, 15>, r0: &SVector<f64, D>, var_last: Option<f64>, mn: &V15d, pn: &M15d) -> Result<(V15d, f64, SVector<f64, D>, M15d), String> {
    let r = r0 - h * mn;
    let s = h * pn * h.transpose();
    let mut s = 0.5 * (s + s.transpose());
    if let Some(v) = var_last {
        s[(D - 1, D - 1)] += v;
    }
    let ch = match s.cholesky() {
        Some(c) => c,
        None => return Err("the covariance of the end conditions at c is not positive definite (no noise or no bias walk?)".into()),
    };
    let sir = ch.solve(&r);
    let chi2 = r.dot(&sir);
    let lam: V15d = h.transpose() * sir;
    let hp = h * pn;
    let pplus = pn - hp.transpose() * ch.solve(&hp);
    Ok((lam, chi2, r, pplus))
}

pub fn pass(w: &Win, xh: &[Nav], iv: &[Interval], z: &Ends) -> Result<Pass, String> {
    pass_b(w, xh, iv, z, None)
}

/// The further conditions of the final solve (`solve_g`, `pass_g`): the barometric row, the three rows of the
/// position fixes' prior, and the gyroscope biases of the two ends as estimates (`bgsd` > 0: the initial covariance of
/// the gyroscope bias at b is bgsd^2 I instead of exact, and the three gyroscope-bias rows of the conditions at c are
/// noisy with R = bgsd^2 I; 0: both exact, as in `pass_b`)
#[derive(Clone, Copy, Debug, Default)]
pub struct Extra {
    pub baro: Option<Baro>,
    pub gps: Option<GpsCond>,
    pub bgsd: f64,
    /// (BRGENDV) the tilt, the velocity and the accelerometer bias of an end as estimates
    pub end: EndSd,
}

/// The state of a bridge's end as an estimate instead of exact (BRGENDV: an end that moves faster than a person
/// walks): standard deviations of the speed (m/s; of the velocity along its own direction: the filter's scale on a
/// vehicle), of the velocity in every direction (m/s), of the tilt (rad; the rotation about the two horizontal axes
/// of the world, the heading stays exact), of the accelerometer bias (m/s^2) and of the gyroscope bias (rad/s; the
/// larger of it and `Extra::bgsd` holds), each [at b, at c]; 0: exact. At b they are the initial covariance of the
/// forward pass (`prior_b`), at c the noise of the rows of the end conditions (`terminal_rows`: body velocity rows
/// 0 .. 3, gravity direction rows 3 .. 5, accelerometer bias rows 5 .. 8, gyroscope bias rows 8 .. 11).
#[derive(Clone, Copy, Debug, Default, PartialEq)]
pub struct EndSd {
    pub speed: [f64; 2],
    pub vel: [f64; 2],
    pub tilt: [f64; 2],
    pub ba: [f64; 2],
    pub bg: [f64; 2],
}
impl EndSd {
    pub fn any(&self) -> bool {
        (0..2).any(|i| self.est(i))
    }
    /// the end i (0: b, 1: c) is an estimate
    pub fn est(&self, i: usize) -> bool {
        self.speed[i] > 0.0 || self.vel[i] > 0.0 || self.tilt[i] > 0.0 || self.ba[i] > 0.0 || self.bg[i] > 0.0
    }
    /// the covariance of the end's velocity `v` (in any frame: `v` in that frame): vel^2 I + speed^2 v v' / |v|^2
    pub fn vel_cov(&self, i: usize, v: &V3d) -> M3d {
        let u = if v.norm() > 1e-9 { v.normalize() } else { V3d::zeros() };
        M3d::identity() * (self.vel[i] * self.vel[i]) + u * u.transpose() * (self.speed[i] * self.speed[i])
    }
}

/// The prior of the state at b of `pass_g`, centred on b's value `xb`, in the error coordinates at the current
/// trajectory's first state `x0`: the mean m_0 = xb [-] x0 on the components that are estimates (zero elsewhere) and
/// the covariance P_0: the gyroscope bias bgsd^2 I; with `ex.end` the tilt (R_b' diag(s^2, s^2, 0) R_b in the body's
/// error coordinates: a rotation about the world's horizontal axes), the velocity s^2 I and the accelerometer bias
/// s^2 I. Everything exact: both zero.
pub fn prior_b(xb: &Nav, x0: &Nav, ex: &Extra) -> (V15d, M15d) {
    let d = boxminus_d(xb, x0);
    let (mut m0, mut p0) = (V15d::zeros(), M15d::zeros());
    let mut blk = |i: usize, c: &M3d| {
        m0.fixed_rows_mut::<3>(i).copy_from(&d.fixed_rows::<3>(i));
        p0.fixed_view_mut::<3, 3>(i, i).copy_from(c);
    };
    if ex.end.tilt[0] > 0.0 {
        let r = rot_d(&xb.r);
        let s2 = ex.end.tilt[0] * ex.end.tilt[0];
        blk(3, &(r.transpose() * M3d::from_diagonal(&V3d::new(s2, s2, 0.0)) * r));
    }
    if ex.end.vel[0] > 0.0 || ex.end.speed[0] > 0.0 {
        blk(6, &ex.end.vel_cov(0, &v3d(&xb.v)));
    }
    if ex.end.ba[0] > 0.0 {
        blk(9, &(M3d::identity() * (ex.end.ba[0] * ex.end.ba[0])));
    }
    let sb = ex.bgsd.max(ex.end.bg[0]);
    if sb > 0.0 {
        blk(12, &(M3d::identity() * (sb * sb)));
    }
    (m0, p0)
}

/// The prior of the position fixes on a bridge (BRGGPS): z = (d_x, d_y, dpsi) with the dense covariance `s`. d is the
/// horizontal displacement b -> c, (p_N - p_0)_xy in the world of b (the previous segment's); dpsi is the placement
/// yaw (`placement_yaw`), the rotation about the vertical that takes the next segment's own world into the world of
/// b: the yaw_deg of the `.brg`, by which the next segment is turned. `rc`: the attitude at c in the next segment's own
/// world (the yaw's reference).
#[derive(Clone, Copy, Debug)]
pub struct GpsCond {
    pub z: V3d,
    pub s: M3d,
    pub rc: M3d,
}

/// The placement yaw: psi of the best fit Rz(psi) R_c ~ R_N (`restart::best_yaw`, in double): the rotation about the
/// vertical that takes the next segment's own world (where its attitude at c is R_c) into the bridge's world (where
/// the bridge's attitude at c is R_N)
pub fn placement_yaw(rn: &M3d, rc: &M3d) -> f64 {
    let d = rn * rc.transpose();
    (d[(1, 0)] - d[(0, 1)]).atan2(d[(0, 0)] + d[(1, 1)])
}
/// an angle in [-pi, pi)
pub fn wrap(a: f64) -> f64 {
    use std::f64::consts::PI;
    (a + PI).rem_euclid(2.0 * PI) - PI
}

/// The rows of the terminal measurement at xh_N with the further conditions `ex`: H (D x 15), z - h(xh_N), and R (D
/// x D). Rows 0 .. 11: the end conditions (`resid`; the gyroscope-bias rows 8 .. 11 noisy with bgsd^2 when bgsd > 0);
/// then the barometric row (z position at N, as in `pass_b`); then the fixes' three: (p_N - p_0)_x, (p_N - p_0)_y (x_0
/// has no position uncertainty, so their H is the position at N alone) and the placement yaw, whose H is the heading
/// projection of the attitude error that the placement's posterior uses (the third row of R_N: the error rotation in
/// the world frame is R_N dtheta), with the dense 3 x 3 R of the prior.
pub fn terminal_rows(xh: &[Nav], z: &Ends, ex: &Extra) -> (nalgebra::DMatrix<f64>, nalgebra::DVector<f64>, nalgebra::DMatrix<f64>) {
    let n = xh.len() - 1;
    let (r11, h11) = resid(&xh[n], z);
    let d = 11 + ex.baro.is_some() as usize + 3 * ex.gps.is_some() as usize;
    let mut h = nalgebra::DMatrix::<f64>::zeros(d, 15);
    h.view_mut((0, 0), (11, 15)).copy_from(&h11);
    let mut r = nalgebra::DVector::<f64>::zeros(d);
    r.rows_mut(0, 11).copy_from(&r11);
    let mut rr = nalgebra::DMatrix::<f64>::zeros(d, d);
    let sc = ex.bgsd.max(ex.end.bg[1]);
    if sc > 0.0 {
        for a in 0..3 {
            rr[(8 + a, 8 + a)] = sc * sc;
        }
    }
    // the end state at c as an estimate (BRGENDV): body velocity, gravity direction, accelerometer bias
    if ex.end.vel[1] > 0.0 || ex.end.speed[1] > 0.0 {
        rr.view_mut((0, 0), (3, 3)).copy_from(&ex.end.vel_cov(1, &z.vb));
    }
    for (a, sd) in [(3, ex.end.tilt[1]), (4, ex.end.tilt[1]), (5, ex.end.ba[1]), (6, ex.end.ba[1]), (7, ex.end.ba[1])] {
        if sd > 0.0 {
            rr[(a, a)] = sd * sd;
        }
    }
    let mut q = 11;
    if let Some(b) = ex.baro {
        h[(q, 2)] = 1.0;
        r[q] = b.dz - (f64::from(xh[n].p.z) - f64::from(xh[0].p.z));
        rr[(q, q)] = b.var;
        q += 1;
    }
    if let Some(gc) = ex.gps {
        let dp = v3d(&xh[n].p) - v3d(&xh[0].p);
        h[(q, 0)] = 1.0;
        h[(q + 1, 1)] = 1.0;
        r[q] = gc.z.x - dp.x;
        r[q + 1] = gc.z.y - dp.y;
        let rn = m3d(&xh[n].r);
        for a in 0..3 {
            h[(q + 2, 3 + a)] = rn[(2, a)];
        }
        r[q + 2] = wrap(gc.z.z - placement_yaw(&rot_d(&xh[n].r), &gc.rc));
        rr.view_mut((q, q), (3, 3)).copy_from(&gc.s);
    }
    (h, r, rr)
}

/// `pass_b` with the further conditions `ex` (`terminal_rows`): S = H P_N H' + R with the dense R, and with bgsd > 0 the
/// forward pass from the prior of the gyroscope bias at b, centred on b's value (`xb`): m_0 = xb [-] xh_0 on the
/// gyroscope bias (zero elsewhere), P_0 = diag(0, .., 0, bgsd^2 I) (delta_0 = m_0 + P_0 lambda_0 then moves b's
/// gyroscope bias; its position, attitude, velocity and accelerometer bias stay exact)
pub fn pass_g(w: &Win, xb: &Nav, xh: &[Nav], iv: &[Interval], z: &Ends, ex: &Extra) -> Result<Pass, String> {
    let n = iv.len();
    assert_eq!(xh.len(), n + 1);
    let mut phi: Vec<M15d> = Vec::with_capacity(n);
    let mut m: Vec<V15d> = Vec::with_capacity(n + 1);
    let mut p: Vec<M15d> = Vec::with_capacity(n + 1);
    let (m0, p0) = if ex.end.any() {
        prior_b(xb, &xh[0], ex)
    } else {
        let mut m0 = V15d::zeros();
        if ex.bgsd > 0.0 {
            m0.fixed_rows_mut::<3>(12).copy_from(&(v3d(&xb.bg) - v3d(&xh[0].bg)));
        }
        let mut p0 = M15d::zeros();
        for a in 12..15 {
            p0[(a, a)] = ex.bgsd * ex.bgsd;
        }
        (m0, p0)
    };
    m.push(m0);
    p.push(p0);
    for k in 0..n {
        set_ext(&iv[k]);
        let mut q = M15::zeros();
        let f = predict(&w.g, &xh[k], &iv[k].imu, w.sa, w.sg, Some(&mut q));
        let ph = d15(&transition(&w.g, &xh[k], &iv[k].imu, None));
        let dk = boxminus_d(&xh[k + 1], &f);
        let mk = ph * m[k] - dk;
        let pk = ph * p[k] * ph.transpose() + d15(&q);
        m.push(mk);
        p.push(0.5 * (pk + pk.transpose()));
        phi.push(ph);
    }
    let (h, r0, rr) = terminal_rows(xh, z, ex);
    let mn = nalgebra::DVector::<f64>::from_column_slice(m[n].as_slice());
    let pn = nalgebra::DMatrix::<f64>::from_column_slice(15, 15, p[n].as_slice());
    let r = &r0 - &h * &mn;
    let s = &h * &pn * h.transpose();
    let s = 0.5 * (&s + s.transpose()) + &rr;
    let ch = match s.cholesky() {
        Some(c) => c,
        None => return Err("the covariance of the conditions at c is not positive definite (no noise or no bias walk?)".into()),
    };
    let sir = ch.solve(&r);
    let chi2 = r.dot(&sir);
    let mut lam = V15d::from_column_slice((h.transpose() * &sir).as_slice());
    let hp = &h * &pn;
    let pplus = M15d::from_column_slice((&pn - hp.transpose() * ch.solve(&hp)).as_slice());
    let mut delta = vec![V15d::zeros(); n + 1];
    delta[n] = m[n] + p[n] * lam;
    for k in (0..n).rev() {
        lam = phi[k].transpose() * lam;
        delta[k] = m[k] + p[k] * lam;
    }
    let rn = m3d(&xh[n].r);
    let mut j = SMatrix::<f64, 4, 15>::zeros();
    for a in 0..3 {
        j[(a, a)] = 1.0;
        j[(3, 3 + a)] = rn[(2, a)];
    }
    let cov4 = j * pplus * j.transpose();
    let rb = if ex.baro.is_some() { r[11] } else { f64::NAN };
    Ok(Pass { delta, chi2, r: V11::from_column_slice(r.rows(0, 11).as_slice()), rb, pplus, cov4 })
}
/// `pass` with the barometric row (`baro`) appended to the 11 end conditions
pub fn pass_b(w: &Win, xh: &[Nav], iv: &[Interval], z: &Ends, baro: Option<Baro>) -> Result<Pass, String> {
    let n = iv.len();
    assert_eq!(xh.len(), n + 1);
    let mut phi: Vec<M15d> = Vec::with_capacity(n);
    let mut m: Vec<V15d> = Vec::with_capacity(n + 1);
    let mut p: Vec<M15d> = Vec::with_capacity(n + 1);
    m.push(V15d::zeros());
    p.push(M15d::zeros());
    for k in 0..n {
        set_ext(&iv[k]);
        let mut q = M15::zeros();
        let f = predict(&w.g, &xh[k], &iv[k].imu, w.sa, w.sg, Some(&mut q));
        let ph = d15(&transition(&w.g, &xh[k], &iv[k].imu, None));
        let dk = boxminus_d(&xh[k + 1], &f);
        let mk = ph * m[k] - dk;
        let pk = ph * p[k] * ph.transpose() + d15(&q);
        m.push(mk);
        p.push(0.5 * (pk + pk.transpose()));
        phi.push(ph);
    }
    let (r0, h) = resid(&xh[n], z);
    let (mut lam, chi2, r, rb, pplus) = match baro {
        None => {
            let (lam, chi2, r, pplus) = terminal::<11>(&h, &r0, None, &m[n], &p[n])?;
            (lam, chi2, r, f64::NAN, pplus)
        }
        Some(b) => {
            // the 12th row: dz - (p_N.z - p_0.z); x_0 is exact (P_0 = 0, delta_0 = 0), so the row's H is the z
            // position at N alone
            let mut h12 = SMatrix::<f64, 12, 15>::zeros();
            h12.fixed_rows_mut::<11>(0).copy_from(&h);
            h12[(11, 2)] = 1.0;
            let mut r12 = SVector::<f64, 12>::zeros();
            r12.fixed_rows_mut::<11>(0).copy_from(&r0);
            r12[11] = b.dz - (f64::from(xh[n].p.z) - f64::from(xh[0].p.z));
            let (lam, chi2, r, pplus) = terminal::<12>(&h12, &r12, Some(b.var), &m[n], &p[n])?;
            (lam, chi2, r.fixed_rows::<11>(0).into_owned(), r[11], pplus)
        }
    };
    let mut delta = vec![V15d::zeros(); n + 1];
    delta[n] = m[n] + p[n] * lam;
    for k in (0..n).rev() {
        lam = phi[k].transpose() * lam;
        delta[k] = m[k] + p[k] * lam;
    }
    let rn = m3d(&xh[n].r);
    let mut j = SMatrix::<f64, 4, 15>::zeros();
    for a in 0..3 {
        j[(a, a)] = 1.0;
        j[(3, 3 + a)] = rn[(2, a)];
    }
    let cov4 = j * pplus * j.transpose();
    Ok(Pass { delta, chi2, r, rb, pplus, cov4 })
}

/// the result of a bridge
pub struct Sol {
    /// the states written (iterate `out_iter`), the first iterate (the single linearized pass), the last one
    pub x: Vec<Nav>,
    pub x1: Vec<Nav>,
    pub xl: Vec<Nav>,
    pub out_iter: usize,
    pub iters: usize,
    pub converged: bool,
    /// the largest position change of each iteration
    pub steps: Vec<f64>,
    /// of the first iterate: r' S^-1 r (11 degrees of freedom) and the residual r
    pub chi2: f64,
    pub r1: V11,
    /// of the iterate written: the posterior covariance of the placement at c (position, heading)
    pub cov4: M4d,
}

/// The bridge from `xb` (exact) to the end conditions of `xc` over the intervals `iv`: iterations until the largest
/// position change is below `tol` (at most `max_iter`); the iterate `out_iter` is the one written (1: the single
/// linearized pass; more than the iterations made: the last).
pub fn solve(w: &Win, xb: &Nav, xc: &Nav, iv: &[Interval], out_iter: usize, max_iter: usize, tol: f64) -> Result<Sol, String> {
    solve_b(w, xb, xc, iv, out_iter, max_iter, tol, None)
}
/// `solve` with the barometric condition `baro`: the terminal measurement of every pass extended by its row
#[allow(clippy::too_many_arguments)]
pub fn solve_b(w: &Win, xb: &Nav, xc: &Nav, iv: &[Interval], out_iter: usize, max_iter: usize, tol: f64, baro: Option<Baro>) -> Result<Sol, String> {
    let z = ends_of(xc);
    solve_with(w, xb, iv, out_iter, max_iter, tol, &|xh: &[Nav]| pass_b(w, xh, iv, &z, baro))
}
/// `solve` with the further conditions `ex` (`pass_g`): the final solve with the barometer, the fixes' prior and the
/// gyroscope biases of the ends as estimates
#[allow(clippy::too_many_arguments)]
pub fn solve_g(w: &Win, xb: &Nav, xc: &Nav, iv: &[Interval], out_iter: usize, max_iter: usize, tol: f64, ex: &Extra) -> Result<Sol, String> {
    let z = ends_of(xc);
    solve_with(w, xb, iv, out_iter, max_iter, tol, &|xh: &[Nav]| pass_g(w, xb, xh, iv, &z, ex))
}
/// the iterations of a solve with the pass `pass` (at the current trajectory)
#[allow(clippy::too_many_arguments)]
fn solve_with(w: &Win, xb: &Nav, iv: &[Interval], out_iter: usize, max_iter: usize, tol: f64, pass: &dyn Fn(&[Nav]) -> Result<Pass, String>) -> Result<Sol, String> {
    let mut xh = forward(w, xb, iv);
    let (mut x1, mut xo): (Option<Vec<Nav>>, Option<(Vec<Nav>, M4d)>) = (None, None);
    let (mut chi2, mut r1) = (f64::NAN, V11::zeros());
    let mut steps = Vec::new();
    let mut converged = false;
    let mut last4 = M4d::zeros();
    let out_iter = out_iter.max(1);
    for it in 1..=max_iter.max(1) {
        let ps = pass(&xh)?;
        let mut big: f64 = 0.0;
        for (x, d) in xh.iter_mut().zip(&ps.delta) {
            big = big.max(d.fixed_rows::<3>(0).norm());
            let dr: [Real; 15] = std::array::from_fn(|i| d[i] as Real);
            *x = boxplus(x, &dr);
        }
        if !big.is_finite() {
            return Err(format!("iteration {}: the correction is not finite", it));
        }
        steps.push(big);
        if it == 1 {
            x1 = Some(xh.clone());
            chi2 = ps.chi2;
            r1 = ps.r;
        }
        if it == out_iter {
            xo = Some((xh.clone(), ps.cov4));
        }
        last4 = ps.cov4;
        if big < tol {
            converged = true;
            break;
        }
    }
    let iters = steps.len();
    let (x, cov4, out_iter) = match xo {
        Some((x, c)) => (x, c, out_iter),
        None => (xh.clone(), last4, iters),
    };
    Ok(Sol { x, x1: x1.unwrap(), xl: xh, out_iter, iters, converged, steps, chi2, r1, cov4 })
}

// ---- the calibration table of `srif smooth` (its 4th argument)

/// one segment's part of the table: the names of the calibration columns, per row the time and the 2 x columns
/// values (causal, smoothed)
pub struct CalPart {
    pub seg: usize,
    pub names: Vec<String>,
    pub rows: Vec<(f64, Vec<f64>)>,
}
pub struct CalTable {
    pub parts: Vec<CalPart>,
}
/// the table's text: parts after `# segment <k>` lines (none: one part, segment 0), a header `# prev t sub <name>:c
/// <name>:s ...`, rows `prev t sub <values>`
pub fn parse_cal_table(text: &str) -> Result<CalTable, String> {
    let mut parts: Vec<CalPart> = Vec::new();
    let mut seg = 0usize;
    let mut want_head = true;
    for (ln, line) in text.lines().enumerate() {
        let tok: Vec<&str> = line.split_whitespace().collect();
        if tok.is_empty() {
            continue;
        }
        if tok[0] == "#" && tok.get(1) == Some(&"segment") {
            seg = tok.get(2).and_then(|s| s.parse().ok()).ok_or_else(|| format!("line {}: {}", ln + 1, line))?;
            want_head = true;
            continue;
        }
        if tok[0] == "#" && tok.get(1) == Some(&"prev") {
            let names: Vec<String> = tok.iter().skip(4).take_while(|t| !t.starts_with('(')).filter_map(|t| t.strip_suffix(":c")).map(|s| s.to_string()).collect();
            parts.push(CalPart { seg, names, rows: Vec::new() });
            want_head = false;
            continue;
        }
        if tok[0].starts_with('#') {
            continue;
        }
        if want_head {
            return Err(format!("line {}: a row before the header of its part", ln + 1));
        }
        let part = parts.last_mut().unwrap();
        let v: Vec<f64> = tok.iter().map(|t| t.parse::<f64>().unwrap_or(f64::NAN)).collect();
        if v.len() != 3 + 2 * part.names.len() || !v[1].is_finite() {
            return Err(format!("line {}: {} fields, the header has {} columns", ln + 1, v.len(), part.names.len()));
        }
        part.rows.push((v[1], v[3..].to_vec()));
    }
    Ok(CalTable { parts })
}
impl CalTable {
    /// The inertial calibration values (the states of `x.icols`, by name) of segment `seg` at time `t`: per state the
    /// last row at or before t with a value (else the first after); `smoothed`: the smoothed column instead of the
    /// causal one. Also the time of the row taken for the first state, and the states the table does not hold.
    pub fn at(&self, x: &CalX, seg: usize, t: f64, smoothed: bool) -> Result<(CalVals, f64, Vec<String>), String> {
        let part = self.parts.iter().find(|p| p.seg == seg).ok_or_else(|| format!("no part of segment {} in the table", seg))?;
        let mut v = CalVals::default();
        let mut missing = Vec::new();
        let mut t_row = f64::NAN;
        for &(col, j) in &x.icols {
            let name = &x.names[col];
            let q = match part.names.iter().position(|n| n == name) {
                Some(q) => 2 * q + smoothed as usize,
                None => {
                    missing.push(name.clone());
                    continue;
                }
            };
            let ok = |r: &&(f64, Vec<f64>)| r.1[q].is_finite();
            let row = part.rows.iter().filter(|r| r.0 <= t + 1e-6).filter(ok).last().or_else(|| part.rows.iter().find(ok));
            match row {
                Some(r) => {
                    v.imu_add(j, r.1[q] as Real);
                    if t_row.is_nan() {
                        t_row = r.0;
                    }
                }
                None => missing.push(name.clone()),
            }
        }
        Ok((v, t_row, missing))
    }
}

// ---- the trajectory, its segments, the joined output

/// a line of the trajectory: t, p, q (w x y z), v, ba, bg, observations, points, gated, run time; its text while it
/// is unchanged
#[derive(Clone, Debug)]
struct Line {
    t: f64,
    p: V3d,
    q: [f64; 4],
    v: V3d,
    ba: V3d,
    bg: V3d,
    nobs: i64,
    npts: i64,
    ngate: i64,
    total: f64,
    text: Option<String>,
}
impl Line {
    fn parse(s: &str) -> Option<Line> {
        let tok: Vec<&str> = s.split_whitespace().collect();
        if tok.len() != 21 {
            return None;
        }
        let f: Vec<f64> = tok[..17].iter().map(|t| t.parse::<f64>().ok()).collect::<Option<Vec<f64>>>()?;
        let i: Vec<i64> = tok[17..20].iter().map(|t| t.parse::<i64>().ok()).collect::<Option<Vec<i64>>>()?;
        Some(Line {
            t: f[0],
            p: V3d::new(f[1], f[2], f[3]),
            q: [f[4], f[5], f[6], f[7]],
            v: V3d::new(f[8], f[9], f[10]),
            ba: V3d::new(f[11], f[12], f[13]),
            bg: V3d::new(f[14], f[15], f[16]),
            nobs: i[0],
            npts: i[1],
            ngate: i[2],
            total: tok[20].parse().ok()?,
            text: Some(s.to_string()),
        })
    }
    /// the state, its position relative to `p0`
    fn nav(&self, p0: &V3d) -> Nav {
        let rv = |v: &V3d| V3::new(v.x as Real, v.y as Real, v.z as Real);
        Nav { p: rv(&(self.p - p0)), v: rv(&self.v), ba: rv(&self.ba), bg: rv(&self.bg), r: quat_normalized_matrix(&self.q.map(|a| a as Real)) }
    }
    /// the state of a bridge (position relative to `p0`); the counters stay
    fn set(&mut self, x: &Nav, p0: &V3d) {
        self.p = p0 + v3d(&x.p);
        self.q = quat_of(&x.r).map(f64::from);
        self.v = v3d(&x.v);
        self.ba = v3d(&x.ba);
        self.bg = v3d(&x.bg);
        self.text = None;
    }
    /// rotated by `psi` about the vertical around `from` and put at `to`: p -> Rz (p - from) + to, v -> Rz v,
    /// R -> Rz R; the biases (body frame) stay
    fn move_yaw(&mut self, psi: f64, from: &V3d, to: &V3d) {
        let (s, c) = psi.sin_cos();
        let rz = M3d::new(c, -s, 0.0, s, c, 0.0, 0.0, 0.0, 1.0);
        self.p = rz * (self.p - from) + to;
        self.v = rz * self.v;
        let (ch, sh) = ((0.5 * psi).cos(), (0.5 * psi).sin());
        let [w, x, y, z] = self.q;
        self.q = [ch * w - sh * z, ch * x - sh * y, ch * y + sh * x, ch * z + sh * w];
        self.text = None;
    }
    /// as `io::traj_line` writes it
    fn fmt(&self) -> String {
        if let Some(t) = &self.text {
            return format!("{}\n", t);
        }
        format!(
            "{} {} {} {} {} {} {} {} {} {} {} {} {}\n",
            g(self.t, 12),
            row(self.p.as_slice(), 12),
            g(self.q[0], 12),
            g(self.q[1], 12),
            g(self.q[2], 12),
            g(self.q[3], 12),
            row(self.v.as_slice(), 12),
            row(self.ba.as_slice(), 12),
            row(self.bg.as_slice(), 12),
            self.nobs,
            self.npts,
            self.ngate,
            g(self.total, 12)
        )
    }
}

/// a segment of `<trajectory>.seg`: index, times of its first and last kept pose
#[derive(Clone, Copy, Debug)]
struct SegL {
    i: usize,
    t0: f64,
    t1: f64,
}
fn read_segs(path: &str) -> Result<Option<Vec<SegL>>, String> {
    let text = match std::fs::read_to_string(path) {
        Ok(t) => t,
        Err(_) => return Ok(None),
    };
    let mut out = Vec::new();
    for line in text.lines() {
        if line.starts_with('#') || line.trim().is_empty() {
            continue;
        }
        let tok: Vec<&str> = line.split_whitespace().collect();
        if tok.len() < 14 {
            return Err(format!("{}: a segment line of {} fields: {}", path, tok.len(), line));
        }
        let i = tok[0].parse().map_err(|_| format!("{}: segment index {}", path, tok[0]))?;
        let (t0, t1) = (tok[2].parse::<f64>().unwrap_or(f64::NAN), tok[4].parse::<f64>().unwrap_or(f64::NAN));
        if t0.is_finite() && t1.is_finite() {
            out.push(SegL { i, t0, t1 });
        } else {
            eprintln!("bridge: segment {} has no kept pose: left out", i);
        }
    }
    Ok(Some(out))
}

/// The segments left out (`BRGDROP`; their indices `i`, in order) and, of them, the leading ones: the run's first
/// segments up to the first one kept (nothing before them to tie them to: neither they nor the gap after them are
/// written). `auto`: the leading rule, then the inner rule. Leading: a first segment shorter than `droplead` (one
/// that ended within the filter's start phase, the calibration's hold and opening, has not settled), with the
/// segments after it that are shorter than `droplead` too, up to the first one of at least `droplead`, which is then
/// the first kept segment (the last segment is never left out by this rule; `droplead` 0: no leading rule; when no
/// segment reaches `droplead` all are kept by it, and the note says so). Inner: the segments after the first kept
/// one, before the last, shorter than `droplen`. Without a leading segment left out this is the inner rule alone.
fn left_out(segs: &[SegL], drop: &str, droplen: f64, droplead: f64) -> Result<(Vec<usize>, Vec<usize>, Option<String>), String> {
    let len = |s: &SegL| s.t1 - s.t0;
    let mut note = None;
    let dropped: Vec<usize> = match drop {
        "auto" => {
            let lead = if droplead > 0.0 && segs.len() > 1 && len(&segs[0]) < droplead {
                match segs.iter().position(|s| len(s) >= droplead) {
                    Some(q) => q,
                    None => {
                        let c: Vec<String> = segs.iter().map(|s| format!("{} ({} s)", s.i, g6(len(s)))).collect();
                        note = Some(format!("BRGDROP=auto: the leading candidates are segments {}; none reaches BRGDROPLEAD={} s, so the leading rule keeps them all", c.join(", "), g6(droplead)));
                        0
                    }
                }
            } else {
                0
            };
            segs.iter().enumerate().filter(|(k, s)| *k < lead || (*k > lead && *k + 1 < segs.len() && len(s) < droplen)).map(|(_, s)| s.i).collect()
        }
        "none" | "" => Vec::new(),
        l => l.split(',').map(|x| x.trim().parse::<usize>().map_err(|_| format!("BRGDROP={}: auto, none or segment indices", l))).collect::<Result<Vec<usize>, String>>()?,
    };
    let leading: Vec<usize> = segs.iter().take_while(|s| dropped.contains(&s.i)).map(|s| s.i).collect();
    Ok((dropped, leading, note))
}

/// the lines of the kept segments (all of them when the trajectory has one segment)
fn kept_lines(lines: Vec<Line>, n_segs: usize, kept: &[SegL]) -> Vec<Line> {
    if n_segs == 1 {
        lines
    } else {
        lines.into_iter().filter(|l| kept.iter().any(|s| l.t >= s.t0 - 1e-6 && l.t <= s.t1 + 1e-6)).collect()
    }
}

/// the index of the value of `ta` (increasing) nearest to t
fn nearest(ta: &[f64], t: f64) -> usize {
    let k = ta.partition_point(|&x| x < t);
    if k == 0 {
        0
    } else if k >= ta.len() {
        ta.len() - 1
    } else if ta[k] - t < t - ta[k - 1] {
        k
    } else {
        k - 1
    }
}

// ---- the barometer (BRGBARO)

/// the barometer file: lines `t_s pressure_Pa [temperature ...]` (t on the clock of the frames), sorted by time
pub fn read_baro(text: &str) -> Result<Vec<(f64, f64)>, String> {
    let mut v = Vec::new();
    for (ln, line) in text.lines().enumerate() {
        let tok: Vec<&str> = line.split_whitespace().collect();
        if tok.is_empty() || tok[0].starts_with('#') {
            continue;
        }
        let f = |i: usize| tok.get(i).and_then(|s| s.parse::<f64>().ok()).filter(|x| x.is_finite());
        match (f(0), f(1)) {
            (Some(t), Some(p)) => v.push((t, p)),
            _ => return Err(format!("line {}: not `t pressure`: {}", ln + 1, line)),
        }
    }
    v.sort_by(|a, b| a.0.total_cmp(&b.0));
    Ok(v)
}
/// the height of the standard atmosphere at pressure p (Pa), m (only differences are used)
pub fn baro_alt(p: f64) -> f64 {
    44330.0 * (1.0 - (p / 101325.0).powf(0.1903))
}
/// the fewest samples a window needs
pub const BARO_MIN: usize = 10;
/// The barometric height at t: of the median pressure of the samples within `win` seconds either side (the raw
/// pressure has pulses of a second or two); None when fewer than BARO_MIN samples lie there. Also the count.
pub fn baro_height(tab: &[(f64, f64)], t: f64, win: f64) -> (Option<f64>, usize) {
    let (i0, i1) = (tab.partition_point(|s| s.0 < t - win), tab.partition_point(|s| s.0 <= t + win));
    let mut p: Vec<f64> = tab[i0..i1.max(i0)].iter().map(|s| s.1).collect();
    let n = p.len();
    if n < BARO_MIN {
        return (None, n);
    }
    p.sort_by(|a, b| a.total_cmp(b));
    let med = if n % 2 == 1 { p[n / 2] } else { 0.5 * (p[n / 2 - 1] + p[n / 2]) };
    (Some(baro_alt(med)), n)
}
/// the fewest seconds of slow lines a fast end's reference needs (`baro_ref`)
pub const BARO_REF_MIN: f64 = 10.0;
/// The barometric height of an end that moves faster than a person walks (BRGBAROV): inside a vehicle the pressure
/// is the cabin's, not the open air's, so the end's own samples are not used. `lines`: the lines of the end's segment
/// on the end's side, from the end outward, each (t, z, speed), z in the segment's own world. Of the lines slower
/// than `vmax` within `look` seconds of the end, the nearest `nmax`: per line the offset of its barometric height
/// (`baro_height` with `win`) from its z; the end's height is its own z (`z_end`) plus the median of these offsets:
/// the barometer where the carrier was on foot, carried to the end by the segment's own height change. None when
/// fewer than `nmin` such lines have a barometric height. Also the count of the lines used, the time from the end
/// of the farthest one, and the height the segment carries: |z_end - the median z of the lines used| (m).
#[allow(clippy::too_many_arguments)]
pub fn baro_ref(tab: &[(f64, f64)], win: f64, lines: &mut dyn Iterator<Item = (f64, f64, f64)>, t_end: f64, z_end: f64, vmax: f64, nmax: usize, nmin: usize, look: f64) -> (Option<f64>, usize, f64, f64) {
    let mut off: Vec<f64> = Vec::new();
    let mut zs: Vec<f64> = Vec::new();
    let mut reach = 0.0f64;
    for (t, z, sp) in lines {
        if (t - t_end).abs() > look || off.len() >= nmax {
            break;
        }
        if sp < vmax {
            if let (Some(h), _) = baro_height(tab, t, win) {
                off.push(h - z);
                zs.push(z);
                reach = (t - t_end).abs();
            }
        }
    }
    let n = off.len();
    let median = |v: &mut Vec<f64>| {
        v.sort_by(|a, b| a.total_cmp(b));
        if n % 2 == 1 { v[n / 2] } else { 0.5 * (v[n / 2 - 1] + v[n / 2]) }
    };
    let carry = if n > 0 { (z_end - median(&mut zs)).abs() } else { 0.0 };
    if n < nmin.max(1) {
        return (None, n, reach, carry);
    }
    let med = median(&mut off);
    (Some(z_end + med), n, reach, carry)
}
/// (BRGBAROV) The barometric height a fast end takes and the variance it adds to the barometer's row. Two estimates
/// of the open-air height at the end: its own samples `hown`, taken inside the cabin (standard deviation `cab`,
/// BRGBAROCAB; 0: never used), and its segment's reference `href` (`baro_ref`), carried over `carry` metres of the
/// segment's own height change on the vehicle, where the filter's scale is poor (standard deviation `rel` x carry,
/// BRGBAROVREL). The one with the smaller variance is taken (the reference on a tie); None: neither exists. The
/// flag: the reference was taken.
pub fn baro_fast(hown: Option<f64>, href: Option<f64>, carry: f64, cab: f64, rel: f64) -> (Option<f64>, f64, bool) {
    let (vo, vr) = (cab * cab, (rel * carry) * (rel * carry));
    match (hown, href) {
        (Some(h), Some(_)) if cab > 0.0 && vo < vr => (Some(h), vo, false),
        (_, Some(h)) => (Some(h), vr, true),
        (Some(h), None) if cab > 0.0 => (Some(h), vo, false),
        _ => (None, 0.0, false),
    }
}

// ---- the position fixes of a satellite receiver (BRGGPS)

/// a fix: its time on the clock of the trajectory, its horizontal position (east, north) in a local metric frame (any
/// origin), its standard deviation per axis
#[derive(Clone, Copy, Debug)]
pub struct Fix {
    pub t: f64,
    pub e: f64,
    pub n: f64,
    pub sd: f64,
}
/// the file of the fixes: lines `t_s east_m north_m sigma_m` (`#` comments), sorted by time
pub fn read_gps(text: &str) -> Result<Vec<Fix>, String> {
    let mut v = Vec::new();
    for (ln, line) in text.lines().enumerate() {
        let tok: Vec<&str> = line.split_whitespace().collect();
        if tok.is_empty() || tok[0].starts_with('#') {
            continue;
        }
        let f = |i: usize| tok.get(i).and_then(|s| s.parse::<f64>().ok()).filter(|x| x.is_finite());
        match (f(0), f(1), f(2), f(3)) {
            (Some(t), Some(e), Some(n), Some(sd)) if sd > 0.0 => v.push(Fix { t, e, n, sd }),
            _ => return Err(format!("line {}: not `t east north sigma` (sigma positive): {}", ln + 1, line)),
        }
    }
    v.sort_by(|a, b| a.t.total_cmp(&b.t));
    Ok(v)
}

/// the options of the fixes (README.md, "The position fixes")
#[derive(Clone, Debug)]
pub struct GpsOpts {
    /// (BRGGPS) the file; None: no fixes, the output as without them
    pub file: Option<String>,
    /// (BRGGPSPATH, BRGGPSTMAX) a side's stretch ends after this many metres of path or seconds
    pub path: f64,
    pub tmax: f64,
    /// (BRGGPSMAXSD) fixes with a larger standard deviation are not used; (BRGGPSSTEP, BRGGPSDMIN) a fix used is at
    /// least this many seconds after the previous one used, and its trajectory position at least this many metres
    /// from that one's; (BRGGPSMIN) a side with fewer fixes gives no prior
    pub maxsd: f64,
    pub step: f64,
    pub dmin: f64,
    pub nmin: usize,
    /// (BRGGPSINFL) the fixes' standard deviations are multiplied by this (their errors are correlated in time)
    pub infl: f64,
    /// (BRGGPSUSE) the prior applied in the final solve (false: the test only); (BRGGPSFLAG) the flag's threshold on
    /// gps_chi2
    pub use_: bool,
    pub flag: f64,
}
impl Default for GpsOpts {
    fn default() -> Self {
        GpsOpts { file: None, path: 500.0, tmax: 900.0, maxsd: 9.5, step: 5.0, dmin: 2.0, nmin: 6, infl: 2.5, use_: true, flag: 13.8 }
    }
}
/// a side A does not reach into the filter's start phase: the first this many seconds of a segment
pub const GPS_START: f64 = 30.0;
/// the Huber threshold of the alignment (standard deviations) and its reweighting rounds
pub const GPS_HUBER: f64 = 2.5;
pub const GPS_ROUNDS: usize = 8;
/// a fix whose two neighbouring lines are more than this many seconds apart is not used
pub const GPS_HOLE: f64 = 0.5;

/// The stretch of a side: from line `j` outward (`dir` -1: back, +1: on) over lines not beyond `lim` (inclusive), up to
/// and including the first line where `path` metres (3D, line to line) are covered, and no line more than `tmax`
/// seconds from line j. Returns the first and last line (in increasing order) and the path covered; `lim` on the
/// wrong side of j: the stretch is line j alone.
pub fn stretch(t: &[f64], p: &[V3d], j: usize, dir: i32, lim: usize, path: f64, tmax: f64) -> (usize, usize, f64) {
    let mut k = j;
    let mut s = 0.0;
    loop {
        let nk = if dir < 0 {
            if k == 0 || k <= lim {
                break;
            }
            k - 1
        } else {
            if k + 1 >= t.len() || k >= lim {
                break;
            }
            k + 1
        };
        if (t[nk] - t[j]).abs() > tmax {
            break;
        }
        s += (p[nk] - p[k]).norm();
        k = nk;
        if s >= path {
            break;
        }
    }
    (j.min(k), j.max(k), s)
}

/// The fixes used in the stretch of lines `i0 ..= i1` (times `t`, positions `p` of the segment's own lines): standard
/// deviation at most `maxsd`; in time order, at least `step` seconds after the previous fix used and at least `dmin`
/// metres (3D, between the trajectory's positions at the two fixes) from it. The trajectory's position at a fix: linear
/// interpolation between the two lines around it (a fix whose two lines are more than GPS_HOLE seconds apart is not
/// used). Returns (index of the fix, the trajectory's position there).
#[allow(clippy::too_many_arguments)]
pub fn pick_fixes(fx: &[Fix], t: &[f64], p: &[V3d], i0: usize, i1: usize, maxsd: f64, step: f64, dmin: f64) -> Vec<(usize, V3d)> {
    let mut out: Vec<(usize, V3d)> = Vec::new();
    if i1 <= i0 {
        return out;
    }
    let (t0, t1) = (t[i0], t[i1]);
    let f0 = fx.partition_point(|f| f.t < t0);
    for (q, f) in fx.iter().enumerate().skip(f0) {
        if f.t > t1 {
            break;
        }
        if f.sd > maxsd {
            continue;
        }
        // the lines around the fix: t[k - 1] < t_f <= t[k] (k = i0 + 1 at the stretch's first line)
        let k = (i0 + 1 + t[i0 + 1..=i1].partition_point(|&x| x < f.t)).min(i1);
        let (ta, tb) = (t[k - 1], t[k]);
        if tb - ta > GPS_HOLE || tb <= ta {
            continue;
        }
        let s = ((f.t - ta) / (tb - ta)).clamp(0.0, 1.0);
        let pos = p[k - 1] + (p[k] - p[k - 1]) * s;
        if let Some(&(lq, lp)) = out.last() {
            if f.t - fx[lq].t < step - 1e-6 || (pos - lp).norm() < dmin {
                continue;
            }
        }
        out.push((q, pos));
    }
    out
}

/// the alignment of a side's stretch to its fixes
#[derive(Clone, Copy, Debug)]
pub struct Align {
    /// psi: the rotation about the vertical taking the segment's world into the fixes' frame; u: the fixes'-frame
    /// position of the junction pose; c: the covariance over (psi, u_x, u_y)
    pub psi: f64,
    pub u: V2d,
    pub c: M3d,
    /// fixes; rms distance of their trajectory positions from their mean (horizontal, m); rms residual (m); fixes the
    /// Huber weight took down
    pub n: usize,
    pub ext: f64,
    pub rms: f64,
    pub nhub: usize,
}
fn rz2(a: f64) -> M2d {
    let (s, c) = a.sin_cos();
    M2d::new(c, -s, s, c)
}
const E2: M2d = M2d::new(0.0, -1.0, 1.0, 0.0);
/// The alignment g_i = Rz(psi) a_i + u of the horizontal positions a_i (relative to the junction pose) to the fixes g_i
/// with standard deviations `sig` (already inflated): weighted least squares with Huber weights (GPS_HUBER standard
/// deviations of the residual's length, GPS_ROUNDS rounds of the closed-form weighted 2D Procrustes solution);
/// covariance over (psi, u_x, u_y): the inverse of sum_i w_i J_i' J_i, J_i = [Rz(psi) E a_i, I_2], w_i = 1 / sig_i^2
/// (no Huber factor). None: the normal matrix is singular.
pub fn align(a: &[V2d], g: &[V2d], sig: &[f64]) -> Option<Align> {
    let n = a.len();
    let mut hw = vec![1.0f64; n];
    let (mut psi, mut u) = (0.0f64, V2d::zeros());
    let mut nhub = 0;
    for _ in 0..GPS_ROUNDS {
        let w: Vec<f64> = (0..n).map(|i| hw[i] / (sig[i] * sig[i])).collect();
        let sw: f64 = w.iter().sum();
        let ca = (0..n).fold(V2d::zeros(), |s, i| s + a[i] * w[i]) / sw;
        let cb = (0..n).fold(V2d::zeros(), |s, i| s + g[i] * w[i]) / sw;
        let (mut sn, mut cs) = (0.0, 0.0);
        for i in 0..n {
            let (x, y) = (a[i] - ca, g[i] - cb);
            sn += w[i] * (x.x * y.y - x.y * y.x);
            cs += w[i] * x.dot(&y);
        }
        psi = sn.atan2(cs);
        u = cb - rz2(psi) * ca;
        nhub = 0;
        for i in 0..n {
            let q = (g[i] - (rz2(psi) * a[i] + u)).norm() / sig[i];
            hw[i] = if q > GPS_HUBER {
                nhub += 1;
                GPS_HUBER / q
            } else {
                1.0
            };
        }
    }
    let mut nm = M3d::zeros();
    for i in 0..n {
        let mut j = nalgebra::Matrix2x3::<f64>::zeros();
        j.fixed_view_mut::<2, 1>(0, 0).copy_from(&(rz2(psi) * E2 * a[i]));
        j[(0, 1)] = 1.0;
        j[(1, 2)] = 1.0;
        nm += j.transpose() * j / (sig[i] * sig[i]);
    }
    let c = nm.try_inverse()?;
    let ma = a.iter().fold(V2d::zeros(), |s, x| s + x) / n as f64;
    let ext = (a.iter().map(|x| (x - ma).norm_squared()).sum::<f64>() / n as f64).sqrt();
    let rms = ((0..n).map(|i| (g[i] - (rz2(psi) * a[i] + u)).norm_squared()).sum::<f64>() / n as f64).sqrt();
    Some(Align { psi, u, c: 0.5 * (c + c.transpose()), n, ext, rms, nhub })
}

/// The relative prior of a gap from the alignments of side A (junction b) and side B (junction c): d = Rz(-psi_A)
/// (u_B - u_A), the horizontal position of c minus that of b in A's world; dpsi = psi_B - psi_A (wrapped), the rotation
/// about the vertical that takes B's world into A's world. z = (d_x, d_y, dpsi), covariance J_A C_A J_A' + J_B C_B
/// J_B' with, over (psi, u_x, u_y), J_A = [[-E d, -Rz(-psi_A)], [-1, 0, 0]], J_B = [[0, Rz(-psi_A)], [1, 0, 0]].
/// Also J_A, J_B.
pub fn relative(a: &Align, b: &Align) -> (V3d, M3d, M3d, M3d) {
    let rm = rz2(-a.psi);
    let d = rm * (b.u - a.u);
    let z = V3d::new(d.x, d.y, wrap(b.psi - a.psi));
    let mut ja = M3d::zeros();
    let mut jb = M3d::zeros();
    ja.fixed_view_mut::<2, 1>(0, 0).copy_from(&(-(E2 * d)));
    ja.fixed_view_mut::<2, 2>(0, 1).copy_from(&(-rm));
    ja[(2, 0)] = -1.0;
    jb.fixed_view_mut::<2, 2>(0, 1).copy_from(&rm);
    jb[(2, 0)] = 1.0;
    let s = ja * a.c * ja.transpose() + jb * b.c * jb.transpose();
    (z, 0.5 * (s + s.transpose()), ja, jb)
}

/// one side of a gap: its stretch (lines, times, path) and its fixes' alignment (None: fewer than BRGGPSMIN fixes)
struct GpsSide {
    i0: usize,
    i1: usize,
    path: f64,
    n: usize,
    ext: f64,
    al: Option<Align>,
}
/// the side from the junction line `j` (`dir` -1: side A, back to `lim`; +1: side B, on to `lim`) of the segment's own
/// lines (times `t`, positions `p` as the input has them)
fn gps_side(fx: &[Fix], t: &[f64], p: &[V3d], j: usize, dir: i32, lim: usize, g: &GpsOpts) -> GpsSide {
    let (i0, i1, path) = stretch(t, p, j, dir, lim, g.path, g.tmax);
    let used = pick_fixes(fx, t, p, i0, i1, g.maxsd, g.step, g.dmin);
    let n = used.len();
    let mp = used.iter().fold(V2d::zeros(), |s, (_, x)| s + x.xy()) / (n.max(1) as f64);
    let ext = if n > 0 { (used.iter().map(|(_, x)| (x.xy() - mp).norm_squared()).sum::<f64>() / n as f64).sqrt() } else { f64::NAN };
    let al = if n >= g.nmin.max(2) {
        let a: Vec<V2d> = used.iter().map(|(_, x)| (x - p[j]).xy()).collect();
        let gg: Vec<V2d> = used.iter().map(|&(q, _)| V2d::new(fx[q].e, fx[q].n)).collect();
        let sig: Vec<f64> = used.iter().map(|&(q, _)| fx[q].sd * g.infl).collect();
        align(&a, &gg, &sig)
    } else {
        None
    };
    GpsSide { i0, i1, path, n, ext, al }
}

/// the options (environment keys; README.md, "Bridging")
pub struct Opts {
    pub cdelay: f64,
    pub bback: f64,
    pub drop: String,
    pub droplen: f64,
    /// (BRGDROPLEAD) leading segments shorter than this are left out (0: never)
    pub droplead: f64,
    pub cal: CalMode,
    pub caltab: Option<String>,
    pub smoothed: bool,
    pub iter: usize,
    pub max_iter: usize,
    pub tol: f64,
    pub seg: Option<String>,
    /// the barometer file (BRGBARO), its standard deviation of the height change (BRGBAROSD, m), the half-width of the
    /// median's window (BRGBAROWIN, s), applied or test only (BRGBAROUSE), the flag threshold (BRGBAROFLAG, standard
    /// deviations)
    pub baro: Option<String>,
    pub baro_sd: f64,
    pub baro_win: f64,
    pub baro_use: bool,
    pub baro_flag: f64,
    /// (BRGCHI2) the nis above which a solve is inconsistent (0: no test, no tries); (BRGRETRY) the tries of an
    /// inconsistent bridge: seconds added to BRGBBACK and to BRGCDELAY
    pub chi2max: f64,
    pub retry: Vec<(f64, f64)>,
    /// the position fixes (BRGGPS ...)
    pub gps: GpsOpts,
    /// (BRGBGSD, rad/s) the gyroscope biases of the two ends as estimates of this standard deviation in a final solve
    /// that applies the fixes' prior (elsewhere, and with 0: exact)
    pub bgsd: f64,
    /// the ends that move faster than a person walks (BRGBAROV, BRGENDV; off by default)
    pub veh: VehOpts,
}
/// The options for a bridge's end on a moving vehicle (all off by default).
/// BRGBAROV (m/s; 0: off): an end faster than this takes its barometric height from the slow lines of its segment
/// (`baro_ref`): up to BRGBAROREF seconds of lines slower than BRGBAROV within BRGBAROLOOK seconds of the end; or
/// from its own samples, whichever is the tighter estimate (`baro_fast`: BRGBAROCAB, the standard deviation of the
/// cabin's pressure offset as a height, m; BRGBAROVREL, the standard deviation of the segment's height change on
/// the vehicle as a fraction of it); what the end adds to the variance of the barometer's row.
/// BRGENDV (m/s; 0: off): when the solve with exact ends is inconsistent (its nis at least BRGENDNIS), the state of
/// an end faster than this is an estimate (`EndSd`) in every solve of the gap:
/// its speed with the standard deviation BRGENDVREL times the speed (0.05; the velocity along its own direction);
/// and, each exact by default, its velocity in every direction (BRGENDVABS, m/s), its tilt (BRGENDTILT, degrees) and
/// its accelerometer bias (BRGENDBA, m/s^2) and its gyroscope bias (BRGENDBG, rad/s).
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct VehOpts {
    pub baro_v: f64,
    pub baro_ref: f64,
    pub baro_look: f64,
    pub baro_cab: f64,
    pub baro_rel: f64,
    pub end_v: f64,
    /// (BRGENDNIS) the fast ends of a gap are estimates only when the solve with exact ends has a nis of at least
    /// this (the end conditions contradict the inertial data; default: the `check` threshold); 0: always
    pub end_nis: f64,
    pub end_tilt: f64,
    pub end_vabs: f64,
    pub end_vrel: f64,
    pub end_ba: f64,
    pub end_bg: f64,
}
impl Default for VehOpts {
    fn default() -> Self {
        VehOpts { baro_v: 0.0, baro_ref: 60.0, baro_look: 300.0, baro_cab: 1.5, baro_rel: 0.1, end_v: 0.0, end_nis: CHI2_11, end_tilt: 0.0, end_vabs: 0.0, end_vrel: 0.05, end_ba: 0.0, end_bg: 0.0 }
    }
}
impl VehOpts {
    /// the standard deviations of the two ends' states from their speeds (all zero: both exact)
    pub fn end_sd(&self, speed: [f64; 2]) -> EndSd {
        let mut e = EndSd::default();
        for i in 0..2 {
            if self.end_v > 0.0 && speed[i] > self.end_v {
                e.speed[i] = self.end_vrel * speed[i];
                e.vel[i] = self.end_vabs;
                e.tilt[i] = self.end_tilt.to_radians();
                e.ba[i] = self.end_ba;
                e.bg[i] = self.end_bg;
            }
        }
        e
    }
    fn line(&self) -> String {
        let mut s = String::new();
        if self.baro_v > 0.0 {
            s += &format!(" BRGBAROV={} BRGBAROREF={} BRGBAROLOOK={} BRGBAROCAB={} BRGBAROVREL={}", g6(self.baro_v), g6(self.baro_ref), g6(self.baro_look), g6(self.baro_cab), g6(self.baro_rel));
        }
        if self.end_v > 0.0 {
            s += &format!(" BRGENDV={} BRGENDNIS={} BRGENDVREL={} BRGENDVABS={} BRGENDTILT={} BRGENDBA={} BRGENDBG={}", g6(self.end_v), g6(self.end_nis), g6(self.end_vrel), g6(self.end_vabs), g6(self.end_tilt), g6(self.end_ba), g6(self.end_bg));
        }
        s
    }
}
fn envf(k: &str, d: f64) -> Result<f64, String> {
    match env_str(k) {
        None => Ok(d),
        Some(s) => s.trim().parse::<f64>().map_err(|_| format!("{}={}: not a number", k, s)),
    }
}
impl Opts {
    pub fn from_env() -> Result<Opts, String> {
        let cal = match env_str("BRGCAL").as_deref().map(str::trim) {
            None | Some("interp") => CalMode::Interp,
            Some("hold") => CalMode::Hold,
            Some("off") => CalMode::Off,
            Some(x) => return Err(format!("BRGCAL={}: interp, hold or off", x)),
        };
        let smoothed = match env_str("BRGCALCOL").as_deref().map(str::trim) {
            None | Some("c") => false,
            Some("s") => true,
            Some(x) => return Err(format!("BRGCALCOL={}: c (causal) or s (smoothed)", x)),
        };
        let iter = envf("BRGITER", 20.0)?;
        let max_iter = envf("BRGMAXIT", 20.0)?;
        if !(iter >= 1.0 && max_iter >= 1.0) {
            return Err("BRGITER, BRGMAXIT: at least 1".into());
        }
        let o = Opts {
            cdelay: envf("BRGCDELAY", 15.0)?,
            bback: envf("BRGBBACK", 0.0)?,
            drop: env_str("BRGDROP").unwrap_or_else(|| "auto".into()).trim().to_string(),
            droplen: envf("BRGDROPLEN", 120.0)?,
            droplead: envf("BRGDROPLEAD", 60.0)?,
            cal,
            caltab: env_str("BRGCALTAB").filter(|s| !s.is_empty()),
            smoothed,
            iter: iter as usize,
            max_iter: (max_iter as usize).max(iter as usize),
            tol: envf("BRGTOL", crate::prec!(1e-4, 1e-3))?,
            seg: env_str("BRGSEG").filter(|s| !s.is_empty()),
            baro: env_str("BRGBARO").filter(|s| !s.is_empty()),
            baro_sd: envf("BRGBAROSD", 1.0)?,
            baro_win: envf("BRGBAROWIN", 2.0)?,
            baro_use: match env_str("BRGBAROUSE").as_deref().map(str::trim) {
                None | Some("1") => true,
                Some("0") => false,
                Some(x) => return Err(format!("BRGBAROUSE={}: 1 (applied) or 0 (test only)", x)),
            },
            baro_flag: envf("BRGBAROFLAG", 5.0)?,
            chi2max: envf("BRGCHI2", 400.0)?,
            retry: parse_retry(&env_str("BRGRETRY").unwrap_or_else(|| "3,6,9,12".into()))?,
            gps: {
                let d = GpsOpts::default();
                let nmin = envf("BRGGPSMIN", d.nmin as f64)?;
                if !(nmin >= 2.0) {
                    return Err("BRGGPSMIN: at least 2".into());
                }
                GpsOpts {
                    file: env_str("BRGGPS").filter(|s| !s.is_empty()),
                    path: envf("BRGGPSPATH", d.path)?,
                    tmax: envf("BRGGPSTMAX", d.tmax)?,
                    maxsd: envf("BRGGPSMAXSD", d.maxsd)?,
                    step: envf("BRGGPSSTEP", d.step)?,
                    dmin: envf("BRGGPSDMIN", d.dmin)?,
                    nmin: nmin as usize,
                    infl: envf("BRGGPSINFL", d.infl)?,
                    use_: match env_str("BRGGPSUSE").as_deref().map(str::trim) {
                        None | Some("1") => true,
                        Some("0") => false,
                        Some(x) => return Err(format!("BRGGPSUSE={}: 1 (applied) or 0 (test only)", x)),
                    },
                    flag: envf("BRGGPSFLAG", d.flag)?,
                }
            },
            bgsd: envf("BRGBGSD", 0.0)?,
            veh: {
                let d = VehOpts::default();
                VehOpts {
                    baro_v: envf("BRGBAROV", d.baro_v)?,
                    baro_ref: envf("BRGBAROREF", d.baro_ref)?,
                    baro_look: envf("BRGBAROLOOK", d.baro_look)?,
                    baro_cab: envf("BRGBAROCAB", d.baro_cab)?,
                    baro_rel: envf("BRGBAROVREL", d.baro_rel)?,
                    end_v: envf("BRGENDV", d.end_v)?,
                    end_nis: envf("BRGENDNIS", d.end_nis)?,
                    end_tilt: envf("BRGENDTILT", d.end_tilt)?,
                    end_vabs: envf("BRGENDVABS", d.end_vabs)?,
                    end_vrel: envf("BRGENDVREL", d.end_vrel)?,
                    end_ba: envf("BRGENDBA", d.end_ba)?,
                    end_bg: envf("BRGENDBG", d.end_bg)?,
                }
            },
        };
        let vh = &o.veh;
        if !(vh.baro_v >= 0.0 && vh.baro_ref > 0.0 && vh.baro_look > 0.0 && vh.baro_cab >= 0.0 && vh.baro_rel >= 0.0) {
            return Err("BRGBAROV: not negative (0: off); BRGBAROREF, BRGBAROLOOK: positive; BRGBAROCAB, BRGBAROVREL: not negative".into());
        }
        if !(vh.end_nis >= 0.0) {
            return Err("BRGENDNIS: not negative (0: the fast ends are estimates whatever the exact solve's nis)".into());
        }
        if !(vh.end_v >= 0.0 && vh.end_tilt >= 0.0 && vh.end_vabs >= 0.0 && vh.end_vrel >= 0.0 && vh.end_ba >= 0.0 && vh.end_bg >= 0.0) {
            return Err("BRGENDV: not negative (0: off); BRGENDTILT, BRGENDVABS, BRGENDVREL, BRGENDBA, BRGENDBG: not negative (0: that part exact)".into());
        }
        let gp = &o.gps;
        if !(gp.path > 0.0 && gp.tmax > 0.0 && gp.maxsd > 0.0 && gp.step >= 0.0 && gp.dmin >= 0.0 && gp.infl > 0.0 && gp.flag > 0.0) {
            return Err("BRGGPSPATH, BRGGPSTMAX, BRGGPSMAXSD, BRGGPSINFL, BRGGPSFLAG: positive; BRGGPSSTEP, BRGGPSDMIN: not negative".into());
        }
        if !(o.bgsd >= 0.0) {
            return Err("BRGBGSD: not negative (0: the gyroscope biases of the ends exact)".into());
        }
        if !(o.cdelay >= 0.0 && o.bback >= 0.0 && o.droplead >= 0.0 && o.tol > 0.0) {
            return Err("BRGCDELAY, BRGBBACK, BRGDROPLEAD: not negative; BRGTOL: positive".into());
        }
        if !(o.baro_sd > 0.0 && o.baro_win > 0.0 && o.baro_flag > 0.0) {
            return Err("BRGBAROSD, BRGBAROWIN, BRGBAROFLAG: positive".into());
        }
        if !(o.chi2max >= 0.0) {
            return Err("BRGCHI2: not negative (0: no retries)".into());
        }
        Ok(o)
    }
    fn line(&self) -> String {
        let baro = match &self.baro {
            // (nothing without a barometer file: the line as before)
            None => String::new(),
            Some(f) => format!(" BRGBARO={} BRGBAROSD={} BRGBAROWIN={} BRGBAROUSE={} BRGBAROFLAG={}", f, g6(self.baro_sd), g6(self.baro_win), self.baro_use as i32, g6(self.baro_flag)),
        };
        let g = &self.gps;
        let gps = match &g.file {
            // (nothing without a file of fixes and BRGBGSD 0: the line as before)
            None if self.bgsd == 0.0 => String::new(),
            None => format!(" BRGBGSD={}", g6(self.bgsd)),
            Some(f) => format!(
                " BRGGPS={} BRGGPSPATH={} BRGGPSTMAX={} BRGGPSMAXSD={} BRGGPSSTEP={} BRGGPSDMIN={} BRGGPSMIN={} BRGGPSINFL={} BRGGPSUSE={} BRGGPSFLAG={} BRGBGSD={}",
                f,
                g6(g.path),
                g6(g.tmax),
                g6(g.maxsd),
                g6(g.step),
                g6(g.dmin),
                g.nmin,
                g6(g.infl),
                g.use_ as i32,
                g6(g.flag),
                g6(self.bgsd)
            ),
        };
        self.line0() + &baro + &gps + &self.veh.line()
    }
    fn line0(&self) -> String {
        format!(
            "BRGCDELAY={} BRGBBACK={} BRGDROP={} BRGDROPLEN={} BRGDROPLEAD={} BRGCAL={} BRGCALTAB={} BRGCALCOL={} BRGITER={} BRGMAXIT={} BRGTOL={} BRGCHI2={} BRGRETRY={}",
            g6(self.cdelay),
            g6(self.bback),
            self.drop,
            g6(self.droplen),
            g6(self.droplead),
            self.cal.name(),
            self.caltab.as_deref().unwrap_or("-"),
            if self.smoothed { "s" } else { "c" },
            self.iter,
            self.max_iter,
            g6(self.tol),
            g6(self.chi2max),
            retry_str(&self.retry)
        )
    }
}

/// what a run of the estimator is built from, as `srif real` builds it (main.rs), without the images and the label
/// maps: the window with the inertial model and the calibration states, the samples of every frame interval, the
/// frame times
pub struct Setup {
    pub e: crate::brk::Brk,
    pub imu: Vec<Vec<Imu>>,
    pub stamp: Vec<f64>,
}
pub fn setup(tracks: &str) -> Result<Setup, i32> {
    let rig = crate::rig::Rig::load(false, std::env::var("RIG").ok().filter(|s| !s.is_empty() && s != "none"))?;
    crate::rig::cal_tokens(&rig);
    let mut g_in = Inertial::new(crate::config::env("GRAVITY", 9.81));
    let r = crate::io::load_rig(&mut g_in, tracks, "-", Some(&rig))?;
    let crate::io::RealRun { d, stamp, all_obs, stamp_s, stamp_f, .. } = r;
    drop(all_obs);
    let mut d = d;
    crate::timing::pre_setup(&mut d, &rig)?;
    let mut e = crate::brk::Brk::new(&d, Config::from_env(), g_in);
    let cal_set = crate::cal::CalSet::from_env()?;
    crate::calx::load_raw(&mut e.w.x, &env_str("CAL").unwrap_or_default(), &stamp_s, &stamp_f)?;
    crate::timing::setup(&mut e, &d, &stamp, &rig, crate::io::read_kb(env_str("PHCAL")))?;
    crate::cal::setup(&mut e, &d, &cal_set, false)?;
    if e.w.x.mean_on {
        eprintln!("bridge: CALMEAN: the calibration table holds deviations from the thermal mean; not supported");
        return Err(1);
    }
    Ok(Setup { e, imu: d.imu, stamp })
}

/// the inertial model in use (printed)
pub fn settings_line(w: &Win) -> String {
    let gg = &w.g;
    let earth = if gg.earth_on {
        format!("gyroscope model rate (world) {:e} {:e} {:e} rad/s, Coriolis vector {:e} {:e} {:e} rad/s, derivatives {}", gg.earth_w.x, gg.earth_w.y, gg.earth_w.z, gg.earth_c.x, gg.earth_c.y, gg.earth_c.z, gg.earth_jac as i32)
    } else {
        "off".to_string()
    };
    let names: Vec<&str> = w.x.icols.iter().map(|&(c, _)| w.x.names[c].as_str()).collect();
    format!(
        "noise densities sa {} m/s2/sqrt(s), sg {} rad/s/sqrt(s); bias walks BAW {} m/s2/sqrt(s), BGW {} rad/s/sqrt(s); bias drift {} {}; gravity {} {} {} m/s2; Earth's rate: {}; pre-integrator: {}; samples: {}; inertial calibration states: {}",
        g(w.sa, 8),
        g(w.sg, 8),
        g(gg.ba_walk, 8),
        g(gg.bg_walk, 8),
        row(gg.ba_rate.as_slice(), 6),
        row(gg.bg_rate.as_slice(), 6),
        g(gg.grav.x, 8),
        g(gg.grav.y, 8),
        g(gg.grav.z, 8),
        earth,
        if crate::pre::on() { "RC (PREINT=1)" } else { "midpoint (nav::predict)" },
        if w.x.raw_on { "raw (IMURAW), cut at the time offsets" } else { "the frame intervals of the tracks file" },
        if names.is_empty() { "none".to_string() } else { names.join(" ") }
    )
}
fn cal_line(w: &Win, v: &CalVals) -> String {
    let s: Vec<String> = w.x.icols.iter().map(|&(c, j)| format!("{} {}", w.x.names[c], g6(v.imu(j)))).collect();
    if s.is_empty() {
        "-".into()
    } else {
        s.join(", ")
    }
}

/// what is written of a bridge
struct BrgRec {
    k: usize,
    tb: f64,
    tc0: f64,
    tc: f64,
    th: f64,
    l0: usize,
    n: usize,
    dh: f64,
    dz: f64,
    yaw: f64,
    sd: [f64; 4],
    corr: [f64; 6],
    chi2: f64,
    resv: f64,
    resg: f64,
    resba: f64,
    resbg: f64,
    replaced: usize,
    replaced_b: usize,
    dropped: Vec<usize>,
    iters: usize,
    out_iter: usize,
    converged: bool,
    d1: [f64; 4],
    tilt: f64,
    dv: f64,
    cal: String,
    baro: BaroRec,
    /// the retries: solves made (1: the base only), the seconds added to BRGBBACK and BRGCDELAY by the solve used, the
    /// base's nis and barometer test (NaN: none), the word `fail` (the solve used is inconsistent)
    tries: usize,
    retry_back: f64,
    retry_delay: f64,
    nis_base: f64,
    baro_base: f64,
    fail: bool,
    gps: GpsRec,
    /// for `<out>.cond`: the output's 0-based lines of b and c, the fixes' prior (z, S; None: no prior), the placement
    /// yaw of the written solve (rad)
    line_b: usize,
    line_c: usize,
    prior: Option<(V3d, M3d)>,
    yaw_rad: f64,
    /// the speeds at b and c (m/s) and the ends' standard deviations (BRGENDV; all zero: exact)
    speed: [f64; 2],
    end: EndSd,
    /// the nis of the solve with exact ends (the one BRGENDNIS is compared with)
    nis_exact: f64,
}

/// what is written of the fixes' part of a bridge
struct GpsRec {
    /// `-` (no file), `few` (a side with fewer than BRGGPSMIN fixes: no prior), `test` (BRGGPSUSE=0), `used`
    state: &'static str,
    /// fixes used per side (usize::MAX: no file), the extents of their trajectory positions (m)
    na: usize,
    nb: usize,
    ext: [f64; 2],
    /// the innovation against the solve without the barometer and the fixes: along, across (m), heading (deg); its chi2
    /// (the two position components); the prior's own standard deviations along, across (m), heading (deg)
    inn: [f64; 3],
    chi2: f64,
    sd: [f64; 3],
}
impl GpsRec {
    fn none() -> GpsRec {
        GpsRec { state: "-", na: usize::MAX, nb: usize::MAX, ext: [f64::NAN; 2], inn: [f64::NAN; 3], chi2: f64::NAN, sd: [f64::NAN; 3] }
    }
}
/// chi2 of 2 degrees of freedom exceeded with probability 0.001 (the default of BRGGPSFLAG)
pub const CHI2_2: f64 = 13.8;

/// what is written of the barometer's part of a bridge
struct BaroRec {
    /// `-` (no file), `few` (too few samples at an end), `test` (BRGBAROUSE=0), `used`
    state: &'static str,
    /// the barometric height change b -> c, the bridge's vertical displacement b -> c and its standard deviation
    /// (the solve without the barometer), the innovation, the innovation in standard deviations
    dz: f64,
    dz_bridge: f64,
    sd_z0: f64,
    innov: f64,
    innov_sd: f64,
    /// (BRGBAROV) per end [b, c] that is fast: the slow lines its reference used and their reach (s); None: the
    /// end's own samples
    refn: [Option<(usize, f64)>; 2],
    /// (BRGBAROV) per end [b, c]: a fast end on its own samples (`baro_fast`), and the height its reference carries
    own: [bool; 2],
    carry: [f64; 2],
    /// the standard deviation of the barometer's row (BRGBAROSD; with what the fast ends add)
    sd: f64,
}

/// chi2 of 11 degrees of freedom exceeded with probability 0.001
const CHI2_11: f64 = 31.26;

// ---- the retries of an inconsistent bridge (BRGCHI2, BRGRETRY)

/// what the decision sees of one solve of a gap (the base or a try)
#[derive(Clone, Copy, Debug)]
pub struct Test {
    /// chi2 of the 11 end conditions at the first iterate
    pub nis: f64,
    /// the barometer's innovation in standard deviations, when its test was made (a file, enough samples at both ends)
    pub baro_sd: Option<f64>,
}
/// a solve is inconsistent when its nis exceeds `chi2max` or the barometer disagrees by at least `baro_flag` standard
/// deviations; `chi2max` 0: never (the retries off)
pub fn inconsistent(t: &Test, chi2max: f64, baro_flag: f64) -> bool {
    chi2max > 0.0 && (t.nis > chi2max || t.baro_sd.is_some_and(|s| s.abs() >= baro_flag))
}
/// The solve of a gap that is used, of the solves in the order made (the base first, then the tries; None: a try that
/// could not be made): the first consistent one; none: the base, with the word `fail` for the flag
pub fn choose(c: &[Option<Test>], chi2max: f64, baro_flag: f64) -> (usize, Option<&'static str>) {
    match c.iter().position(|t| t.as_ref().is_some_and(|t| !inconsistent(t, chi2max, baro_flag))) {
        Some(i) => (i, None),
        None => (0, Some("fail")),
    }
}
/// BRGRETRY: the tries, comma-separated, each `back` or `back:delay` (seconds added to BRGBBACK and to BRGCDELAY; not
/// negative, not both zero); `none` or empty: no tries
pub fn parse_retry(s: &str) -> Result<Vec<(f64, f64)>, String> {
    let s = s.trim();
    if s.is_empty() || s == "none" {
        return Ok(Vec::new());
    }
    let num = |x: Option<&str>| x.map(str::trim).and_then(|x| x.parse::<f64>().ok()).filter(|x| x.is_finite() && *x >= 0.0);
    s.split(',')
        .map(|e| {
            let mut it = e.trim().splitn(2, ':');
            let back = num(it.next());
            let delay = match it.next() {
                None => Some(0.0),
                d => num(d),
            };
            match (back, delay) {
                (Some(b), Some(d)) if b > 0.0 || d > 0.0 => Ok((b, d)),
                _ => Err(format!("BRGRETRY={}: the try `{}` is not `back` or `back:delay` (seconds, not negative, not both zero; `none`: no tries)", s, e.trim())),
            }
        })
        .collect()
}
/// the tries as BRGRETRY writes them
fn retry_str(r: &[(f64, f64)]) -> String {
    if r.is_empty() {
        return "none".into();
    }
    r.iter().map(|&(b, d)| if d > 0.0 { format!("{}:{}", g6(b), g6(d)) } else { g6(b) }).collect::<Vec<_>>().join(",")
}

/// one solve of a gap (the base, or a try that moves b back by `back` and c on by `delay` seconds): its ends (line
/// indices `ib`, `ic`), the bridge's frames, the calibration, the intervals, the solve without the barometer and the
/// barometer's test (with its condition when it is to be applied)
struct Variant {
    back: f64,
    delay: f64,
    ib: usize,
    ic: usize,
    nodes: Vec<(usize, f64)>,
    xb: Nav,
    xc: Nav,
    pb: V3d,
    vb: CalVals,
    vc: CalVals,
    gmode: CalMode,
    iv: Vec<Interval>,
    sol0: Sol,
    br: BaroRec,
    bline: String,
    bcond: Option<Baro>,
    speed: [f64; 2],
    end: EndSd,
    nis_exact: f64,
}
impl Variant {
    fn test(&self) -> Test {
        Test { nis: self.sol0.chi2, baro_sd: Some(self.br.innov_sd).filter(|x| x.is_finite()) }
    }
}

pub const BRG_HEAD: &str = "# bridges of a joined trajectory (srif bridge): the gaps between segments estimated with the filter's inertial model, conditioned exactly on both ends
# gap: index; t_b: where the bridge starts (the previous segment's last kept pose t_h, or BRGBBACK seconds before it);
# t_c0: the next segment's first pose; t_c: where the bridge is conditioned (t_c0 + BRGCDELAY); line_first line_last:
# the 0-based lines of the joined trajectory that are bridge-only (the bridge's states, NO observations; line_last <
# line_first: none); n: their count; len_s: t_c0 - t_b; disp_h disp_z: displacement b -> c0 (m); yaw_deg: the rotation
# about the vertical applied to the next segment's own lines; sd_h sd_yaw_deg: posterior standard deviations of the
# placement at c (horizontal position, heading); nis: chi2 of the end conditions at the first iterate (11 degrees of
# freedom: body velocity 3, gravity direction 2, biases 6; large: an end is wrong); res_v (m/s) res_g (deg): the
# first iterate's residuals at c (body velocity, gravity direction); replaced: lines of the next segment between t_c0
# and t_c that keep their observations but carry the bridge's states; dropped: segments of the input left out inside
# the gap (- none); flag: ok, or check (nis >= 31.26, the 0.999 quantile), or noconv (the iterations did not converge);
# then: t_h; replaced_b: lines of the previous segment after t_b that keep their observations but carry the bridge's
# states; iters: iterations made; iter_out: the iterate written (1: the single linearized pass); d1_gap_m d1_gap_deg
# d1_c_m d1_c_deg: largest difference of position and heading between the first iterate and the last one, over the
# bridge's frames before c, and at c; sd_x sd_y sd_z (m) sd_psi_deg and the correlations c_xy c_xz c_xpsi c_yz c_ypsi
# c_zpsi: posterior of the placement at c; tilt_deg dv: what is left at c between the bridge and the moved segment
# (tilt, velocity m/s; zero when converged); res_ba res_bg: the first iterate's bias residuals at c; cal: how the
# inertial calibration states were applied (interp, hold, off; off! when the table had no values for an end);
# the barometer (BRGBARO): baro_dz: its height change t_b -> t_c (m, of the median pressures within BRGBAROWIN s);
# bridge_dz: the bridge's vertical displacement b -> c without the barometer; baro_innov: baro_dz - bridge_dz;
# baro_innov_sd: baro_innov / sqrt(sd_z0^2 + BRGBAROSD^2); baro: used (a condition of the bridge, sd BRGBAROSD), test
# (BRGBAROUSE=0: not applied), few (too few samples at an end: not applied), - (no file); sd_z0: sd_z without the
# barometer (sd_z: with it when used); the word baro in flag: |baro_innov_sd| >= BRGBAROFLAG. With BRGBARO the
# placement, the trajectory and every column but nis come from the solve with the barometer when it is used;
# the retries (BRGCHI2, BRGRETRY): a solve is inconsistent when nis > BRGCHI2 or |baro_innov_sd| >= BRGBAROFLAG; an
# inconsistent base is solved again with b moved back and c moved on by the tries, and the first consistent try is
# used (every column above, t_b and replaced_b included, is of the solve used; the word fail in flag: none consistent,
# the base used); tries: solves made (1: the base only); retry_back retry_delay: seconds added to BRGBBACK and to
# BRGCDELAY by the solve used (0 0: the base); nis_base baro_base: nis and baro_innov_sd of the base (- without the
# barometer's test);
# the position fixes (BRGGPS): each side's stretch (A: before t_b, B: after t_c) aligned to its fixes gives the
# horizontal displacement b -> c and the placement yaw (yaw_deg's rotation: the next segment's own world into the world
# of b); gps: used (three noisy conditions of the final solve), test (BRGGPSUSE=0: not applied), few (a side with fewer
# than BRGGPSMIN fixes: no prior), - (no file); gps_na gps_nb: fixes used per side; gps_ext_a gps_ext_b: rms distance
# of their trajectory positions from their mean (m); gps_along gps_across (m) gps_head (deg): the prior minus the solve
# without the barometer and the fixes, along and across that solve's horizontal displacement b -> c, and in yaw;
# gps_chi2: of the two position components (2 degrees of freedom; covariance: that solve's posterior plus the
# prior's); the word gps in flag: gps_chi2 >= BRGGPSFLAG; gps_sd_along gps_sd_across (m) gps_sd_head (deg): the prior's
# own standard deviations. The placement columns (yaw_deg, sd_*, c_*, ...) are of the final solve (with the fixes
# when used, and then with BRGBGSD the gyroscope biases of the ends as estimates)
# gap t_b t_c0 t_c line_first line_last n len_s disp_h disp_z yaw_deg sd_h sd_yaw_deg nis res_v res_g replaced dropped flag t_h replaced_b iters iter_out d1_gap_m d1_gap_deg d1_c_m d1_c_deg sd_x sd_y sd_z sd_psi_deg c_xy c_xz c_xpsi c_yz c_ypsi c_zpsi tilt_deg dv res_ba res_bg cal baro_dz bridge_dz baro_innov baro_innov_sd baro sd_z0 tries retry_back retry_delay nis_base baro_base gps gps_na gps_nb gps_ext_a gps_ext_b gps_along gps_across gps_head gps_chi2 gps_sd_along gps_sd_across gps_sd_head
";

/// the header of `<out>.cond` (written when BRGBARO or BRGGPS is given)
pub const COND_HEAD: &str = "# the conditions of the bridges of a joined trajectory (srif bridge) beyond the exact end conditions: the data each
# bridge is conditioned on, so that another estimator can set up the same conditions; one line per bridge (as in .brg)
# conventions: the trajectory's world has z up; positions in m, angles in rad, attitudes body -> world; a yaw psi is the
# rotation Rz(psi) = [cos psi, -sin psi, 0; sin psi, cos psi, 0; 0, 0, 1] about the vertical (positive counter-clockwise
# seen from above); the placement yaw of an attitude R_N against R_c is the psi of the best fit Rz(psi) R_c ~ R_N
# (atan2(D_yx - D_xy, D_xx + D_yy) of D = R_N R_c'); numbers with 12 significant digits, `-` where there is none
# gap: index; t_b t_c0 t_c: b (the previous segment's pose the bridge starts from), the next segment's first pose, c (the
# next segment's pose the bridge is conditioned on), as in .brg
# line_b line_c: the 0-based lines of the joined trajectory that hold the poses at t_b and t_c (of the solve used): on
# line_b the pose at b as the bridge takes it; on line_c the pose at c as the written solve places it (position: b's plus
# the bridge's displacement b -> c; attitude Rz(yaw_final) R_c, R_c the attitude at c defined under dpsi)
# baro: the barometer: used (applied), test (BRGBAROUSE=0: not applied), few (too few samples at an end: no measurement),
# - (no file); baro_dz: the measurement, the barometric height at t_c minus the one at t_b (m; each from the median
# pressure of the samples within BRGBAROWIN s); baro_sd: its standard deviation (BRGBAROSD, m); the condition: the
# bridge's vertical displacement p_z(c) - p_z(b) = baro_dz with standard deviation baro_sd
# gps: the position fixes' prior: used (three noisy conditions of the final solve), test (BRGGPSUSE=0: made, not applied),
# few (a side with fewer than BRGGPSMIN fixes: no prior), - (no file); with no prior the nine columns after it are -
# d_x d_y: the prior's horizontal position of c minus the one of b (m), in the world of b as the bridge works in it,
# which is the world the joined trajectory has the previous segment in (its lines up to line_b); the condition: the
# bridge's horizontal displacement p(c) - p(b) = (d_x, d_y)
# dpsi: the prior's placement yaw (rad, in [-pi, pi)): the rotation Rz(dpsi) that takes the next segment's world, as the
# bridge takes it, into the world of b; the next segment's world as the bridge takes it is its world in the input
# trajectory turned by the placement yaws of the earlier bridges (the sum of their yaw_final; for the first bridge the
# input's own world), and the attitude at c there is R_c = Rz(-yaw_final) R_line_c, R_line_c the attitude on line_c; the
# condition: the placement yaw of the bridge's attitude at c, R_N (world of b), against R_c = dpsi. The same rotation as
# yaw_final: dpsi - yaw_final is the prior's yaw against the written solve
# s_xx s_xy s_xpsi s_yy s_ypsi s_psipsi: the upper entries of the prior's covariance of (d_x, d_y, dpsi) (m^2, m^2, m rad,
# m^2, m rad, rad^2), as the final solve takes it (the fixes' standard deviations inflated by BRGGPSINFL)
# yaw_final: the placement yaw of the written solve (rad): of its attitude at c, R_N, against R_c; yaw_deg of .brg
# gap t_b t_c0 t_c line_b line_c baro baro_dz baro_sd gps d_x d_y dpsi s_xx s_xy s_xpsi s_yy s_ypsi s_psipsi yaw_final
";

/// `srif bridge <tracks.txt> <trajectory> <out>`
pub fn main(args: &[String]) -> i32 {
    if args.len() < 5 {
        eprintln!("usage: srif bridge <tracks.txt> <trajectory> <out> (options: BRGCDELAY BRGBBACK BRGDROP BRGDROPLEN BRGDROPLEAD BRGCAL BRGCALTAB BRGCALCOL BRGITER BRGMAXIT BRGTOL BRGSEG BRGBARO BRGBAROSD BRGBAROWIN BRGBAROUSE BRGBAROFLAG BRGCHI2 BRGRETRY BRGGPS BRGGPSPATH BRGGPSTMAX BRGGPSMAXSD BRGGPSSTEP BRGGPSDMIN BRGGPSMIN BRGGPSINFL BRGGPSUSE BRGGPSFLAG BRGBGSD; README.md)");
        return 2;
    }
    let (tracks, traj, out) = (&args[2], &args[3], &args[4]);
    // the keys of the run's own output files (logs, records): never opened here, so that nothing of the run is
    // overwritten
    let outs: Vec<String> = std::env::vars().map(|(k, _)| k).filter(|k| k.ends_with("LOG") || ["RTS", "FRAMETIMES", "SEMSAVE"].contains(&k.as_str())).collect();
    for k in outs {
        std::env::remove_var(k);
    }
    let o = match Opts::from_env() {
        Ok(o) => o,
        Err(e) => {
            eprintln!("bridge: {}", e);
            return 2;
        }
    };
    match run(tracks, traj, out, &o) {
        Ok(()) => 0,
        Err(c) => c,
    }
}

fn run(tracks: &str, traj: &str, out: &str, o: &Opts) -> Result<(), i32> {
    run_with(tracks, traj, out, o, &mut || setup(tracks))
}
/// `run` with the setup made by `mk` (when there is a gap to bridge)
fn run_with(tracks: &str, traj: &str, out: &str, o: &Opts, mk: &mut dyn FnMut() -> Result<Setup, i32>) -> Result<(), i32> {
    let fail = |m: String| -> i32 {
        eprintln!("bridge: {}", m);
        1
    };
    let text = std::fs::read_to_string(traj).map_err(|e| fail(format!("cannot read {}: {}", traj, e)))?;
    let mut lines: Vec<Line> = Vec::new();
    for (k, s) in text.lines().enumerate() {
        if s.trim().is_empty() || s.starts_with('#') {
            continue;
        }
        lines.push(Line::parse(s).ok_or_else(|| fail(format!("{}: line {} is not a trajectory line of 21 fields", traj, k + 1)))?);
    }
    let segf = o.seg.clone().unwrap_or_else(|| format!("{}.seg", traj));
    let segs = match read_segs(&segf).map_err(fail)? {
        Some(s) if !s.is_empty() => s,
        _ => vec![SegL { i: 0, t0: lines.first().map_or(0.0, |l| l.t), t1: lines.last().map_or(0.0, |l| l.t) }],
    };
    eprintln!("bridge: {}: {} lines, {} segments ({}); {}", traj, lines.len(), segs.len(), segf, o.line());
    // the segments left out
    let (dropped, leading, note) = left_out(&segs, &o.drop, o.droplen, o.droplead).map_err(fail)?;
    if let Some(m) = note {
        eprintln!("bridge: {}", m);
    }
    let kept: Vec<SegL> = segs.iter().filter(|s| !dropped.contains(&s.i)).copied().collect();
    // the leading segments left out: the joined trajectory begins with the first kept segment, in its own world
    let lead_line = match (leading.is_empty(), kept.first()) {
        (false, Some(k0)) => {
            let nl = lines.iter().filter(|l| l.t < k0.t0 - 1e-6).count();
            let sl = &segs[..leading.len()];
            let m = format!("leading segments left out: {} (t {} .. {}), {} lines not written", leading.iter().map(|x| x.to_string()).collect::<Vec<_>>().join(","), g(sl[0].t0, 12), g(sl[sl.len() - 1].t1, 12), nl);
            eprintln!("bridge: {}; the joined trajectory begins with segment {} (t {}), as placed in the input", m, k0.i, g(k0.t0, 12));
            Some(m)
        }
        _ => None,
    };
    let mut a: Vec<Line> = kept_lines(lines, segs.len(), &kept);
    let n_in = text.lines().filter(|s| !s.trim().is_empty() && !s.starts_with('#')).count();
    // the barometer
    let baro_tab = match &o.baro {
        None => None,
        Some(p) => {
            let t = std::fs::read_to_string(p).map_err(|e| fail(format!("BRGBARO {}: {}", p, e)))?;
            let v = read_baro(&t).map_err(|e| fail(format!("BRGBARO {}: {}", p, e)))?;
            eprintln!(
                "bridge: barometer {}: {} samples (t {} .. {}); height change of the median pressures within {} s of the ends, sd {} m, {}",
                p,
                v.len(),
                v.first().map_or(f64::NAN, |s| s.0),
                v.last().map_or(f64::NAN, |s| s.0),
                g6(o.baro_win),
                g6(o.baro_sd),
                if o.baro_use { "applied" } else { "test only (BRGBAROUSE=0)" }
            );
            Some(v)
        }
    };
    // the position fixes
    let gps_tab = match &o.gps.file {
        None => None,
        Some(p) => {
            let t = std::fs::read_to_string(p).map_err(|e| fail(format!("BRGGPS {}: {}", p, e)))?;
            let v = read_gps(&t).map_err(|e| fail(format!("BRGGPS {}: {}", p, e)))?;
            let g = &o.gps;
            eprintln!(
                "bridge: position fixes {}: {} (t {} .. {}); per side up to {} m of path or {} s, sd at most {} m, at least {} s and {} m apart, at least {} fixes, sd x {}; {}",
                p,
                v.len(),
                v.first().map_or(f64::NAN, |s| s.t),
                v.last().map_or(f64::NAN, |s| s.t),
                g6(g.path),
                g6(g.tmax),
                g6(g.maxsd),
                g6(g.step),
                g6(g.dmin),
                g.nmin,
                g6(g.infl),
                if g.use_ { "applied" } else { "test only (BRGGPSUSE=0)" }
            );
            Some(v)
        }
    };
    if o.bgsd > 0.0 {
        eprintln!(
            "bridge: the gyroscope biases of the bridges' ends as estimates of sd {} rad/s in a final solve that applies the fixes' prior (BRGBGSD; elsewhere exact){}",
            g6(o.bgsd),
            if o.gps.file.is_none() { ": no fixes (BRGGPS), so nowhere" } else if !o.gps.use_ { ": the fixes are a test only (BRGGPSUSE=0), so nowhere" } else { "" }
        );
    }
    if o.veh.baro_v > 0.0 {
        eprintln!(
            "bridge: an end faster than {} m/s (BRGBAROV) takes its barometric height from its segment's slow lines: the median offset of the barometer from the segment's height over the nearest {} s of lines slower than that within {} s of the end (BRGBAROREF, BRGBAROLOOK; at least {} s of them), with the sd {} x the height the segment carries from them to the end (BRGBAROVREL); or from its own samples with the cabin's sd {} m (BRGBAROCAB; 0: never), whichever sd is smaller; neither: the barometer not applied to that gap; the variances are added to the row's{}",
            g6(o.veh.baro_v),
            g6(o.veh.baro_ref),
            g6(o.veh.baro_look),
            g6(BARO_REF_MIN.min(o.veh.baro_ref)),
            g6(o.veh.baro_rel),
            g6(o.veh.baro_cab),
            if o.baro.is_none() { ": no barometer file (BRGBARO), so nowhere" } else { "" }
        );
    }
    if o.veh.end_v > 0.0 {
        eprintln!(
            "bridge: when a gap's solve with exact ends has a nis of at least {} (BRGENDNIS), the state of an end faster than {} m/s (BRGENDV) is an estimate in every solve of that gap: speed sd {} x the speed (BRGENDVREL; the velocity along its direction), velocity sd {} m/s in every direction (BRGENDVABS), tilt sd {} deg (BRGENDTILT), accelerometer bias sd {} m/s2 (BRGENDBA), gyroscope bias sd {} rad/s (BRGENDBG); 0: that part exact; the slower ends exact",
            g6(o.veh.end_nis),
            g6(o.veh.end_v),
            g6(o.veh.end_vrel),
            g6(o.veh.end_vabs),
            g6(o.veh.end_tilt),
            g6(o.veh.end_ba),
            g6(o.veh.end_bg)
        );
    }
    // the lines' positions as the input has them (every segment rigid in its own world), and the rotation about the
    // vertical that the placements so far have applied to the next segments (each placement turns all later lines)
    let p_in: Vec<V3d> = a.iter().map(|l| l.p).collect();
    let mut psi_sum = 0.0f64;
    let mut bridges: Vec<BrgRec> = Vec::new();
    let mut joined: Vec<Line> = Vec::new();
    let mut last = 0usize;
    if kept.len() > 1 {
        let mut su = mk()?;
        eprintln!("bridge: the filter's inertial model: {}", settings_line(&su.e.w));
        let mut mode = o.cal;
        let table = if mode != CalMode::Off && !su.e.w.x.icols.is_empty() {
            match &o.caltab {
                Some(p) => {
                    let t = std::fs::read_to_string(p).map_err(|e| fail(format!("BRGCALTAB {}: {}", p, e)))?;
                    let tab = parse_cal_table(&t).map_err(|e| fail(format!("BRGCALTAB {}: {}", p, e)))?;
                    eprintln!("bridge: calibration table {} ({} parts, column {}), applied: {}", p, tab.parts.len(), if o.smoothed { "smoothed" } else { "causal" }, mode.name());
                    Some(tab)
                }
                None => {
                    eprintln!("bridge: WARNING: BRGCAL={} without a calibration table (BRGCALTAB): the calibration states are not applied (as BRGCAL=off)", mode.name());
                    mode = CalMode::Off;
                    None
                }
            }
        } else {
            if mode != CalMode::Off {
                eprintln!("bridge: the run has no inertial calibration state: nothing to apply");
            }
            None
        };
        let ta: Vec<f64> = a.iter().map(|l| l.t).collect();
        // the lines' spacing (the median; for the count of lines of BRGBAROREF seconds)
        let dt_line = {
            let mut d: Vec<f64> = ta.windows(2).map(|p| p[1] - p[0]).filter(|x| *x > 0.0).collect();
            d.sort_by(|x, y| x.total_cmp(y));
            if d.is_empty() { 0.1 } else { d[d.len() / 2] }
        };
        let stamp = su.stamp.clone();
        let frame = |t: f64| -> Result<usize, String> {
            let f = nearest(&stamp, t);
            if (stamp[f] - t).abs() < 1e-4 {
                Ok(f)
            } else {
                Err(format!("no frame at t {} (nearest {})", g(t, 12), g(stamp[f], 12)))
            }
        };
        let mut prev_ic = 0usize;
        for k in 0..kept.len() - 1 {
            let (s0, s1) = (kept[k], kept[k + 1]);
            let ih = nearest(&ta, s0.t1);
            let is0 = nearest(&ta, s0.t0);
            let ic0 = nearest(&ta, s1.t0);
            // the recording's frames of the gap
            let (g0, g1) = (stamp.partition_point(|&x| x < ta[ih] + 1e-4), stamp.partition_point(|&x| x < ta[ic0] - 1e-4));
            let ng = g1.saturating_sub(g0);
            // the next bridge's start as its base places it (a try's c must not pass it)
            let ibn = if k + 2 < kept.len() {
                let ihn = nearest(&ta, s1.t1);
                Some(if o.bback > 0.0 { nearest(&ta, ta[ihn] - o.bback).max(ic0).min(ihn) } else { ihn })
            } else {
                None
            };
            // why a try cannot be made (None: it can)
            let why_not = |back: f64, delay: f64| -> Option<String> {
                if back > 0.0 {
                    let tb = ta[ih] - (o.bback + back);
                    if tb < s0.t0 + 1.0 {
                        return Some(format!("b at t {} would fall before the previous segment's first pose + 1 s (t {})", g(tb, 12), g(s0.t0 + 1.0, 12)));
                    }
                    if k > 0 && tb < ta[prev_ic] {
                        return Some(format!("b at t {} would fall before the previous bridge's conditioning pose (t {})", g(tb, 12), g(ta[prev_ic], 12)));
                    }
                }
                if delay > 0.0 {
                    let tc = s1.t0 + o.cdelay + delay;
                    if tc > s1.t1 {
                        return Some(format!("c at t {} would fall beyond the next segment's last pose (t {})", g(tc, 12), g(s1.t1, 12)));
                    }
                    if let Some(j) = ibn {
                        if nearest(&ta, tc).max(ic0) > j {
                            return Some(format!("c at t {} would fall beyond the next bridge's start (t {})", g(tc, 12), g(ta[j], 12)));
                        }
                    }
                }
                None
            };
            // one solve of the gap: b moved back by `back`, c on by `delay` seconds (the base: 0, 0)
            let mut variant = |back: f64, delay: f64| -> Result<Variant, String> {
                let label = if back > 0.0 || delay > 0.0 { format!(" (try back {} s, delay {} s)", g6(back), g6(delay)) } else { String::new() };
                let bb = o.bback + back;
                let ib = if bb > 0.0 { nearest(&ta, ta[ih] - bb).max(is0).max(prev_ic).min(ih) } else { ih };
                let tc = if delay > 0.0 { s1.t0 + o.cdelay + delay } else { (s1.t0 + o.cdelay).min(s1.t1 - 1.0) };
                let ic = nearest(&ta, tc).max(ic0);
                // the nodes: b and the previous segment's lines after it, the recording's frames of the gap, the
                // next segment's lines up to c
                let mut nodes: Vec<(usize, f64)> = Vec::new();
                for j in ib..=ih {
                    nodes.push((frame(ta[j])?, ta[j]));
                }
                for f in g0..g1.max(g0) {
                    nodes.push((f, stamp[f]));
                }
                for j in ic0..=ic {
                    nodes.push((frame(ta[j])?, ta[j]));
                }
                if nodes.windows(2).any(|p| p[1].0 <= p[0].0) {
                    return Err("the frames of the bridge are not increasing".into());
                }
                let pb = a[ib].p;
                let xb = a[ib].nav(&pb);
                let xc = a[ic].nav(&a[ic].p);
                // the calibration at b and c
                let (mut vb, mut vc, mut gmode) = (CalVals::default(), CalVals::default(), mode);
                if let Some(tab) = &table {
                    let w = &su.e.w;
                    let rb = tab.at(&w.x, s0.i, ta[ib], o.smoothed);
                    let rc = tab.at(&w.x, s1.i, ta[ic], o.smoothed);
                    match (rb, rc) {
                        (Ok((b, tb_, mb)), Ok((c, tc_, mc))) if mb.is_empty() && mc.is_empty() => {
                            if (tb_ - ta[ib]).abs() > 0.5 || (tc_ - ta[ic]).abs() > 0.5 {
                                eprintln!("bridge: gap {}{}: WARNING: the table's rows taken are {} s (b) and {} s (c) from the ends", k, label, g6(tb_ - ta[ib]), g6(tc_ - ta[ic]));
                            }
                            vb = b;
                            vc = c;
                        }
                        (rb, rc) => {
                            let why = |r: &Result<(CalVals, f64, Vec<String>), String>| match r {
                                Ok((_, _, m)) if m.is_empty() => "ok".to_string(),
                                Ok((_, _, m)) => format!("no values of {}", m.join(" ")),
                                Err(e) => e.clone(),
                            };
                            eprintln!("bridge: gap {}{}: WARNING: calibration table: b (segment {}): {}; c (segment {}): {}; this gap without calibration (off)", k, label, s0.i, why(&rb), s1.i, why(&rc));
                            gmode = CalMode::Off;
                        }
                    }
                }
                let iv = intervals(&mut su.e.w, &su.imu, &nodes, &vb, &vc, gmode)?;
                let n = nodes.len() - 1;
                // the solve without the barometer: nis, and the barometer's test
                // (BRGENDV) an end faster than a person walks: its state an estimate, in every solve of the gap
                let speed = [a[ib].v.norm(), a[ic].v.norm()];
                // only where the exact end conditions contradict the inertial data (the exact solve's nis at least
                // BRGENDNIS): a consistent gap keeps its exact ends, whatever their speed
                let mut end = o.veh.end_sd(speed);
                let sol_x = solve(&su.e.w, &xb, &xc, &iv, o.iter, o.max_iter, o.tol)?;
                let nis_exact = sol_x.chi2;
                let sol0 = if end.any() && nis_exact >= o.veh.end_nis {
                    solve_g(&su.e.w, &xb, &xc, &iv, o.iter, o.max_iter, o.tol, &Extra { end, ..Default::default() })?
                } else {
                    end = EndSd::default();
                    sol_x
                };
                let mut br = BaroRec { state: "-", dz: f64::NAN, dz_bridge: f64::NAN, sd_z0: f64::NAN, innov: f64::NAN, innov_sd: f64::NAN, refn: [None, None], own: [false; 2], carry: [0.0; 2], sd: o.baro_sd };
                let vh = &o.veh;
                let mut bline = String::new();
                let mut bcond = None;
                if let Some(tab) = &baro_tab {
                    let ((mut hb, nb), (mut hc, nc)) = (baro_height(tab, ta[ib], o.baro_win), baro_height(tab, ta[ic], o.baro_win));
                    // (BRGBAROV) a fast end: the barometer of its segment's slow lines, carried to the end by the
                    // segment's own height change (b: the previous segment's lines back from b, not before the
                    // previous bridge's c; c: the next segment's lines on from c, not beyond the next bridge's start)
                    // or its own samples, whichever is tighter (`baro_fast`); what the fast ends add to the row's variance
                    let ref_min = ((BARO_REF_MIN.min(vh.baro_ref) / dt_line).round() as usize).max(1);
                    let mut var_end = [0.0f64; 2];
                    if vh.baro_v > 0.0 {
                        let nmax = ((vh.baro_ref / dt_line).round() as usize).max(1);
                        if speed[0] > vh.baro_v {
                            let lo = if k > 0 { is0.max(prev_ic) } else { is0 };
                            let mut it = (lo..=ib).rev().map(|j| (ta[j], a[j].p.z, a[j].v.norm()));
                            let (h, nl, reach, carry) = baro_ref(tab, o.baro_win, &mut it, ta[ib], a[ib].p.z, vh.baro_v, nmax, ref_min, vh.baro_look);
                            let (h, var, isref) = baro_fast(hb, h, carry, vh.baro_cab, vh.baro_rel);
                            hb = h;
                            var_end[0] = var;
                            br.refn[0] = Some((nl, reach));
                            br.own[0] = h.is_some() && !isref;
                            br.carry[0] = carry;
                        }
                        if speed[1] > vh.baro_v {
                            let ihn = nearest(&ta, s1.t1);
                            let hi = ibn.map_or(ihn, |j| j.min(ihn));
                            let mut it = (ic..=hi.max(ic)).map(|j| (ta[j], a[j].p.z, a[j].v.norm()));
                            let (h, nl, reach, carry) = baro_ref(tab, o.baro_win, &mut it, ta[ic], a[ic].p.z, vh.baro_v, nmax, ref_min, vh.baro_look);
                            let (h, var, isref) = baro_fast(hc, h, carry, vh.baro_cab, vh.baro_rel);
                            hc = h;
                            var_end[1] = var;
                            br.refn[1] = Some((nl, reach));
                            br.own[1] = h.is_some() && !isref;
                            br.carry[1] = carry;
                        }
                    }
                    br.dz_bridge = f64::from(sol0.x[n].p.z) - f64::from(sol0.x[0].p.z);
                    br.sd_z0 = sol0.cov4[(2, 2)].max(0.0).sqrt();
                    if let (Some(hb), Some(hc)) = (hb, hc) {
                        // the row's variance: BRGBAROSD^2, and what the fast ends add (nothing without BRGBAROV)
                        let var = o.baro_sd * o.baro_sd + var_end[0] + var_end[1];
                        if var_end != [0.0; 2] {
                            br.sd = var.sqrt();
                        }
                        br.dz = hc - hb;
                        br.innov = br.dz - br.dz_bridge;
                        br.innov_sd = br.innov / (br.sd_z0 * br.sd_z0 + var).sqrt();
                        br.state = if o.baro_use { "used" } else { "test" };
                        if o.baro_use {
                            bcond = Some(Baro { dz: br.dz, var });
                        }
                    } else {
                        br.state = "few";
                    }
                    let refs = match br.refn {
                        [None, None] => String::new(),
                        r => {
                            let one = |w: &str, i: usize, x: Option<(usize, f64)>| match x {
                                None => format!("{} at {} m/s: its own samples", w, g6(speed[i])),
                                Some((nl, _)) if br.own[i] => format!(
                                    "{} at {} m/s (fast): its own samples with the cabin's sd {} m (BRGBAROCAB){}",
                                    w,
                                    g6(speed[i]),
                                    g6(vh.baro_cab),
                                    if nl < ref_min { "; too few slow lines of its segment for a reference".to_string() } else { format!("; the reference of {} slow lines would carry {} m of the segment's height: sd {} m (BRGBAROVREL)", nl, g6(br.carry[i]), g6(vh.baro_rel * br.carry[i])) }
                                ),
                                Some((nl, reach)) => format!(
                                    "{} at {} m/s (fast): the {} nearest lines of its segment slower than {} m/s, reaching {} s from it{}",
                                    w,
                                    g6(speed[i]),
                                    nl,
                                    g6(vh.baro_v),
                                    g6(reach),
                                    if nl < ref_min { " (too few: no height)".to_string() } else { format!(", carrying {} m of the segment's height: sd {} m (BRGBAROVREL)", g6(br.carry[i]), g6(vh.baro_rel * br.carry[i])) }
                                ),
                            };
                            format!("; BRGBAROV: {}; {}", one("b", 0, r[0]), one("c", 1, r[1]))
                        }
                    };
                    bline = format!(
                        "barometer ({}): samples within {} s of b {}, of c {}; height change b -> c {} m{}, the bridge's {} m (sd {} m), innovation {} m = {} sd",
                        br.state,
                        g6(o.baro_win),
                        nb,
                        nc,
                        g6(br.dz),
                        if var_end != [0.0; 2] { format!(" (sd {} m)", g6(br.sd)) } else { String::new() },
                        g6(br.dz_bridge),
                        g6(br.sd_z0),
                        g6(br.innov),
                        g6(br.innov_sd)
                    ) + &refs;
                }
                Ok(Variant { back, delay, ib, ic, nodes, xb, xc, pb, vb, vc, gmode, iv, sol0, br, bline, bcond, speed, end, nis_exact })
            };
            // the base; when it is inconsistent, the tries in order up to the first consistent one
            let base = variant(0.0, 0.0).map_err(|e| fail(format!("gap {}: {}", k, e)))?;
            let tb0 = base.test();
            let mut tests = vec![Some(tb0)];
            let mut made: Vec<Result<Variant, String>> = vec![Ok(base)];
            if inconsistent(&tb0, o.chi2max, o.baro_flag) {
                for &(back, delay) in &o.retry {
                    let v = match why_not(back, delay) {
                        Some(w) => Err(format!("skipped: {}", w)),
                        None => variant(back, delay).map_err(|e| format!("skipped: the solve failed: {}", e)),
                    };
                    let t = v.as_ref().ok().map(Variant::test);
                    tests.push(t);
                    made.push(v);
                    if t.is_some_and(|t| !inconsistent(&t, o.chi2max, o.baro_flag)) {
                        break;
                    }
                }
            }
            let (used, fail_w) = choose(&tests, o.chi2max, o.baro_flag);
            let n_solves = tests.iter().filter(|t| t.is_some()).count();
            if fail_w.is_some() || made.len() > 1 {
                let items: Vec<String> = made
                    .iter()
                    .enumerate()
                    .map(|(i, v)| {
                        let who = if i == 0 { "base".to_string() } else { format!("try {}", i) };
                        let (back, delay) = if i == 0 { (0.0, 0.0) } else { o.retry[i - 1] };
                        match v {
                            Err(e) => format!("{} (back {} s, delay {} s): {}", who, g6(back), g6(delay), e),
                            Ok(v) => {
                                let t = v.test();
                                format!(
                                    "{} (back {} s, delay {} s; b {}, c {}): nis {}, barometer {}: {}",
                                    who,
                                    g6(back),
                                    g6(delay),
                                    g(ta[v.ib], 12),
                                    g(ta[v.ic], 12),
                                    g6(t.nis),
                                    t.baro_sd.map_or("-".to_string(), |x| format!("{} sd", g6(x))),
                                    if inconsistent(&t, o.chi2max, o.baro_flag) { "inconsistent" } else { "consistent" }
                                )
                            }
                        }
                    })
                    .collect();
                let what = match (used, fail_w) {
                    (_, Some(_)) if o.retry.is_empty() => "the base (no tries, BRGRETRY=none; flag fail)".to_string(),
                    (_, Some(_)) => "the base (no try consistent; flag fail)".to_string(),
                    (i, None) => format!("try {}", i),
                };
                eprintln!("  gap {}: retry (BRGCHI2 {}, BRGBAROFLAG {}): {}; used: {}", k, g6(o.chi2max), g6(o.baro_flag), items.join("; "), what);
            }
            let Variant { back: rback, delay: rdelay, ib, ic, nodes, xb, xc, pb, vb, vc, gmode, iv, sol0, br, mut bline, bcond, speed, end, nis_exact } = match made.swap_remove(used) {
                Ok(v) => v,
                Err(_) => unreachable!("the solve used was made"),
            };
            drop(made);
            let n = nodes.len() - 1;
            let (nis, xn0, cov0) = (sol0.chi2, sol0.x[n], sol0.cov4);
            // the position fixes: the stretch of each side and its alignment, the relative prior, and its test against
            // the solve without the barometer and the fixes (sol0, of the variant used)
            let mut grec = GpsRec::none();
            let mut gcond: Option<GpsCond> = None;
            let mut gprior: Option<(V3d, M3d)> = None;
            let mut gline = String::new();
            if let Some(fx) = &gps_tab {
                let go = &o.gps;
                // side A: back from b, not before the segment's first pose + GPS_START nor before the previous
                // bridge's c; side B: on from c, not beyond the segment's last pose nor the next bridge's start (as its
                // base places it)
                let tla = if k > 0 { (s0.t0 + GPS_START).max(ta[prev_ic]) } else { s0.t0 + GPS_START };
                let la = ta.partition_point(|&x| x < tla - 1e-6);
                let ihn = nearest(&ta, s1.t1);
                let lb = ibn.map_or(ihn, |j| j.min(ihn));
                let sa = gps_side(fx, &ta, &p_in, ib, -1, la, go);
                let sb = gps_side(fx, &ta, &p_in, ic, 1, lb, go);
                grec.na = sa.n;
                grec.nb = sb.n;
                grec.ext = [sa.ext, sb.ext];
                let side = |w: &str, s: &GpsSide| {
                    format!(
                        "{} t {} .. {} ({} s, path {} m), {} fixes (extent {} m{})",
                        w,
                        g(ta[s.i0], 12),
                        g(ta[s.i1], 12),
                        g6(ta[s.i1] - ta[s.i0]),
                        g6(s.path),
                        s.n,
                        g6(s.ext),
                        s.al.map_or(String::new(), |a| format!(", rms residual {} m, {} down-weighted", g6(a.rms), a.nhub))
                    )
                };
                gline = format!("{}; {}", side("side A (before b):", &sa), side("side B (after c):", &sb));
                match (sa.al, sb.al) {
                    (Some(mut aa), Some(mut ab)) => {
                        // the alignments are of the input's lines; the bridge works in the worlds as the placements
                        // so far have turned them (both segments by psi_sum)
                        aa.psi -= psi_sum;
                        ab.psi -= psi_sum;
                        let (z, s, _, _) = relative(&aa, &ab);
                        let d0 = v3d(&xn0.p) - v3d(&sol0.x[0].p);
                        let psi0 = placement_yaw(&rot_d(&xn0.r), &rot_d(&xc.r));
                        let e = V2d::new(z.x - d0.x, z.y - d0.y);
                        let eh = wrap(z.z - psi0);
                        let un = if d0.xy().norm() > 1e-9 { d0.xy().normalize() } else { V2d::new(1.0, 0.0) };
                        let tm = M2d::new(un.x, un.y, -un.y, un.x);
                        let sxy = s.fixed_view::<2, 2>(0, 0).into_owned();
                        let c2 = cov0.fixed_view::<2, 2>(0, 0).into_owned() + sxy;
                        let chi2 = c2.try_inverse().map_or(f64::NAN, |ci| e.dot(&(ci * e)));
                        let ie = tm * e;
                        let s2 = tm * sxy * tm.transpose();
                        grec.inn = [ie.x, ie.y, eh.to_degrees()];
                        grec.chi2 = chi2;
                        grec.sd = [s2[(0, 0)].max(0.0).sqrt(), s2[(1, 1)].max(0.0).sqrt(), s[(2, 2)].max(0.0).sqrt().to_degrees()];
                        grec.state = if go.use_ { "used" } else { "test" };
                        gprior = Some((z, s));
                        if go.use_ {
                            gcond = Some(GpsCond { z, s, rc: rot_d(&xc.r) });
                        }
                        gline += &format!(
                            "; prior: displacement b -> c {} {} m, yaw {} deg (sd along {} m, across {} m, heading {} deg); the bridge without barometer and fixes: {} {} m, yaw {} deg (sd along {} m, across {} m, heading {} deg); innovation along {} m, across {} m, heading {} deg, chi2 {} (2 dof){}; {}",
                            g6(z.x),
                            g6(z.y),
                            g6(z.z.to_degrees()),
                            g6(grec.sd[0]),
                            g6(grec.sd[1]),
                            g6(grec.sd[2]),
                            g6(d0.x),
                            g6(d0.y),
                            g6(psi0.to_degrees()),
                            g6((tm * cov0.fixed_view::<2, 2>(0, 0) * tm.transpose())[(0, 0)].max(0.0).sqrt()),
                            g6((tm * cov0.fixed_view::<2, 2>(0, 0) * tm.transpose())[(1, 1)].max(0.0).sqrt()),
                            g6(cov0[(3, 3)].max(0.0).sqrt().to_degrees()),
                            g6(ie.x),
                            g6(ie.y),
                            g6(grec.inn[2]),
                            g6(chi2),
                            if chi2 >= go.flag { " FLAG gps" } else { "" },
                            if go.use_ { "applied" } else { "test only (BRGGPSUSE=0)" }
                        );
                    }
                    _ => {
                        grec.state = "few";
                        gline += &format!("; fewer than {} fixes on a side: no prior", go.nmin);
                    }
                }
            }
            // the final solve: with the barometer (as before), and with the fixes' prior applied (`solve_g`), then also
            // with the gyroscope biases of the ends as estimates (BRGBGSD; it accompanies an applied prior only: without
            // an outside reference for the placement the exact end conditions are the better assumption); without an
            // applied prior exactly the solve as before
            let gfin = gcond.is_some();
            let bgsd = if gfin { o.bgsd } else { 0.0 };
            let ex = Extra { baro: bcond, gps: gcond, bgsd, end };
            if !gfin && o.bgsd > 0.0 && gps_tab.is_some() {
                gline += "; BRGBGSD not applied (no prior applied): the gyroscope biases of the ends exact";
            }
            let sol = if gfin {
                solve_g(&su.e.w, &xb, &xc, &iv, o.iter, o.max_iter, o.tol, &ex).map_err(|e| fail(format!("gap {} (final solve with the barometer, the fixes, BRGBGSD): {}", k, e)))?
            } else if end.any() {
                match bcond {
                    None => sol0,
                    Some(_) => solve_g(&su.e.w, &xb, &xc, &iv, o.iter, o.max_iter, o.tol, &ex).map_err(|e| fail(format!("gap {} (with the barometer, an end an estimate): {}", k, e)))?,
                }
            } else {
                match bcond {
                    None => sol0,
                    Some(b) => solve_b(&su.e.w, &xb, &xc, &iv, o.iter, o.max_iter, o.tol, Some(b)).map_err(|e| fail(format!("gap {} (with the barometer): {}", k, e)))?,
                }
            };
            let xn = sol.x[n];
            if gfin {
                let dp = v3d(&(xn.p - xn0.p));
                let sdv = |c: &M4d| [c[(0, 0)].max(0.0).sqrt(), c[(1, 1)].max(0.0).sqrt(), c[(3, 3)].max(0.0).sqrt().to_degrees()];
                let (s0v, s1v) = (sdv(&cov0), sdv(&sol.cov4));
                let fl = format!(
                    "final solve (barometer {}, fixes {}, gyroscope biases of the ends {}): the placement at c moved by {} m horizontally, {} m vertically, {} deg in heading against the solve without them; sd x {} -> {} m, y {} -> {} m, heading {} -> {} deg; iterations {} ({})",
                    if bcond.is_some() { "used" } else { "not used" },
                    if gcond.is_some() { "used" } else { "not used" },
                    if bgsd > 0.0 { format!("loosened: estimates of sd {} rad/s (BRGBGSD)", g6(bgsd)) } else { "exact".to_string() },
                    g6(dp.x.hypot(dp.y)),
                    g6(dp.z),
                    g6(wrap(placement_yaw(&rot_d(&xn.r), &rot_d(&xc.r)) - placement_yaw(&rot_d(&xn0.r), &rot_d(&xc.r))).to_degrees()),
                    g6(s0v[0]),
                    g6(s1v[0]),
                    g6(s0v[1]),
                    g6(s1v[1]),
                    g6(s0v[2]),
                    g6(s1v[2]),
                    sol.iters,
                    if sol.converged { "converged" } else { "NOT converged" }
                );
                gline = if gline.is_empty() { fl } else { format!("{}; {}", gline, fl) };
            }
            if bcond.is_some() {
                let dp = v3d(&(xn.p - xn0.p));
                bline += &format!(
                    "; applied: vertical displacement b -> c {} m (sd {} m), the placement at c moved by {} m horizontally, {} m vertically, {} deg in heading; iterations {} ({})",
                    g6(f64::from(xn.p.z) - f64::from(sol.x[0].p.z)),
                    g6(sol.cov4[(2, 2)].max(0.0).sqrt()),
                    g6(dp.x.hypot(dp.y)),
                    g6(dp.z),
                    g6(f64::from(best_yaw(&xn.r, &xn0.r).0).to_degrees()),
                    sol.iters,
                    if sol.converged { "converged" } else { "NOT converged" }
                );
            }
            // placement: Rz(psi) R_c' = R_N
            let (psi, tilt) = best_yaw(&xn.r, &xc.r);
            let psi = f64::from(psi);
            psi_sum += psi;
            let (sn, cs) = psi.sin_cos();
            let rz = M3d::new(cs, -sn, 0.0, sn, cs, 0.0, 0.0, 0.0, 1.0);
            let dv = (rz * v3d(&xc.v) - v3d(&xn.v)).norm();
            let (p_from, p_to) = (a[ic].p, pb + v3d(&xn.p));
            for l in a[ic0..].iter_mut() {
                l.move_yaw(psi, &p_from, &p_to);
            }
            for j in ib + 1..=ih {
                a[j].set(&sol.x[j - ib], &pb);
            }
            let base = ih - ib + 1 + ng;
            for j in ic0..ic {
                a[j].set(&sol.x[base + j - ic0], &pb);
            }
            joined.extend(a[last..=ih].iter().cloned());
            let l0 = joined.len();
            for m in 0..ng {
                let (f, t) = nodes[ih - ib + 1 + m];
                debug_assert_eq!(f, g0 + m);
                let mut l = Line { t, p: V3d::zeros(), q: [1.0, 0.0, 0.0, 0.0], v: V3d::zeros(), ba: V3d::zeros(), bg: V3d::zeros(), nobs: 0, npts: 0, ngate: 0, total: a[ih].total, text: None };
                l.set(&sol.x[ih - ib + 1 + m], &pb);
                joined.push(l);
            }
            last = ic0;
            prev_ic = ic;
            // the first iterate against the last
            let mut d1 = [0.0f64; 4];
            for q in 1..=n {
                let dp = f64::from((sol.x1[q].p - sol.xl[q].p).norm());
                let dh = f64::from(best_yaw(&sol.x1[q].r, &sol.xl[q].r).0.abs()).to_degrees();
                let o2 = if q == n { 2 } else { 0 };
                d1[o2] = d1[o2].max(dp);
                d1[o2 + 1] = d1[o2 + 1].max(dh);
            }
            let c4 = sol.cov4;
            let sd: [f64; 4] = std::array::from_fn(|i| c4[(i, i)].max(0.0).sqrt());
            let cr = |i: usize, j: usize| if sd[i] > 0.0 && sd[j] > 0.0 { c4[(i, j)] / (sd[i] * sd[j]) } else { f64::NAN };
            // the first iterate's residuals at c: of the forward prediction from b (where the first pass is linearized)
            let z1 = ends_of(&xc);
            let fwd = forward(&su.e.w, &xb, &iv);
            let m0 = misfit(&fwd[n], &z1);
            let d = a[ic0].p - a[ib].p;
            let between: Vec<usize> = segs.iter().filter(|s| dropped.contains(&s.i) && s0.t1 < s.t0 && s.t0 < s1.t0).map(|s| s.i).collect();
            let rec = BrgRec {
                k,
                tb: ta[ib],
                tc0: ta[ic0],
                tc: ta[ic],
                th: ta[ih],
                l0,
                n: ng,
                dh: d.x.hypot(d.y),
                dz: d.z,
                yaw: psi.to_degrees(),
                sd: [sd[0], sd[1], sd[2], sd[3].to_degrees()],
                corr: [cr(0, 1), cr(0, 2), cr(0, 3), cr(1, 2), cr(1, 3), cr(2, 3)],
                chi2: nis,
                resv: m0[0],
                resg: m0[1].to_degrees(),
                resba: m0[2],
                resbg: m0[3],
                replaced: ic - ic0,
                replaced_b: ih - ib,
                dropped: between,
                iters: sol.iters,
                out_iter: sol.out_iter,
                converged: sol.converged,
                d1,
                tilt: f64::from(tilt).to_degrees(),
                dv,
                cal: format!("{}{}", gmode.name(), if gmode != mode { "!" } else { "" }),
                baro: br,
                tries: n_solves,
                retry_back: rback,
                retry_delay: rdelay,
                nis_base: tb0.nis,
                baro_base: tb0.baro_sd.unwrap_or(f64::NAN),
                fail: fail_w.is_some(),
                gps: grec,
                // b: of the previous segment's lines last..=ih just written; c: of the next segment's lines from ic0,
                // written after the bridge-only lines (by the next bridge or at the end)
                line_b: l0 - 1 - (ih - ib),
                line_c: l0 + ng + (ic - ic0),
                prior: gprior,
                yaw_rad: psi,
                speed,
                end,
                nis_exact,
            };
            let fin = misfit(&xn, &z1);
            eprintln!(
                "  gap {}: {} s (b {} = t_h - {} s, c0 {}, c {}), {} bridge-only lines ({}..{}), replaced {} before / {} after; displacement {} m (vertical {}), yaw {} deg; posterior sd at c: x y z {} {} {} m, heading {} deg; chi2 {} (11 dof), first-iterate residuals: v {} m/s, gravity {} deg, ba {}, bg {}; iterations {} ({}; position steps {}), written iterate {}; first iterate against the last: gap {} m {} deg, at c {} m {} deg; at c after the move: tilt {} deg, dv {} m/s; end conditions of the written iterate: v {} m/s, gravity {} deg, ba {}, bg {}; {}",
                k,
                g6(rec.tc0 - rec.tb),
                g(rec.tb, 12),
                g6(rec.th - rec.tb),
                g(rec.tc0, 12),
                g(rec.tc, 12),
                rec.n,
                rec.l0,
                rec.l0 as i64 + rec.n as i64 - 1,
                rec.replaced_b,
                rec.replaced,
                g6(rec.dh),
                g6(rec.dz),
                g6(rec.yaw),
                g6(rec.sd[0]),
                g6(rec.sd[1]),
                g6(rec.sd[2]),
                g6(rec.sd[3]),
                g6(rec.chi2),
                g6(rec.resv),
                g6(rec.resg),
                g6(rec.resba),
                g6(rec.resbg),
                rec.iters,
                if rec.converged { "converged" } else { "NOT converged" },
                sol.steps.iter().map(|s| g(*s, 3)).collect::<Vec<_>>().join(" "),
                rec.out_iter,
                g6(rec.d1[0]),
                g6(rec.d1[1]),
                g6(rec.d1[2]),
                g6(rec.d1[3]),
                g6(rec.tilt),
                g6(rec.dv),
                g6(fin[0]),
                g6(fin[1].to_degrees()),
                g6(fin[2]),
                g6(fin[3]),
                rec.cal
            );
            if o.veh.end_v > 0.0 {
                let one = |w: &str, i: usize| {
                    if end.est(i) {
                        format!("{} at {} m/s: an estimate (speed sd {} m/s, velocity sd {} m/s, tilt sd {} deg, accelerometer bias sd {} m/s2)", w, g6(speed[i]), g6(end.speed[i]), g6(end.vel[i]), g6(end.tilt[i].to_degrees()), g6(end.ba[i]))
                    } else {
                        format!("{} at {} m/s: exact", w, g6(speed[i]))
                    }
                };
                let moved = boxminus_d(&sol.x[0], &xb);
                eprintln!(
                    "  gap {}: ends (BRGENDV): the solve with exact ends has nis {} ({} BRGENDNIS {}); {}; {}; the state at b moved by tilt {} deg, velocity {} m/s, accelerometer bias {} m/s2",
                    k,
                    g6(nis_exact),
                    if nis_exact >= o.veh.end_nis { "inconsistent: at least" } else { "consistent: below" },
                    g6(o.veh.end_nis),
                    one("b", 0),
                    one("c", 1),
                    g6(moved.fixed_rows::<3>(3).norm().to_degrees()),
                    g6(moved.fixed_rows::<3>(6).norm()),
                    g6(moved.fixed_rows::<3>(9).norm())
                );
            }
            if !bline.is_empty() {
                eprintln!("  gap {}: {}", k, bline);
            }
            if !gline.is_empty() {
                eprintln!("  gap {}: {}{}", k, if gps_tab.is_some() { format!("position fixes ({}): ", rec.gps.state) } else { String::new() }, gline);
            }
            if gmode != CalMode::Off {
                eprintln!("  gap {}: calibration ({}) at b: {}", k, gmode.name(), cal_line(&su.e.w, &vb));
                eprintln!("  gap {}: calibration ({}) at c: {}", k, gmode.name(), cal_line(&su.e.w, &vc));
            }
            bridges.push(rec);
        }
    }
    joined.extend(a[last..].iter().cloned());
    // written
    let mut s = String::with_capacity(joined.len() * 260);
    for l in &joined {
        s.push_str(&l.fmt());
    }
    std::fs::write(out, s).map_err(|e| fail(format!("cannot write {}: {}", out, e)))?;
    let mut b = String::from(BRG_HEAD);
    b.push_str(&format!("# made by: srif bridge {} {} {} | {}\n", tracks, traj, out, o.line()));
    if let Some(m) = &lead_line {
        b.push_str(&format!("# {}\n", m));
    }
    // (BRGBAROV, BRGENDV) six more columns at the end of every row
    let veh_cols = o.veh.baro_v > 0.0 || o.veh.end_v > 0.0;
    if veh_cols {
        b.push_str("# with BRGBAROV or BRGENDV seven more columns: v_b v_c: the speeds at b and c (m/s); end_b end_c: exact, or est (BRGENDV: the\n# end's speed, and what else BRGENDVABS, BRGENDTILT, BRGENDBA, BRGENDBG name, are estimates in every solve of the gap; nis is then of that model);\n# baro_ref_b baro_ref_c: - (a slow end: its own barometer samples), cab (BRGBAROV: a fast end on its own samples, with the\n# cabin's sd), or the count of its segment's slow lines whose barometer is carried to the end (baro `few` when too few\n# and its own samples are not used); nis_exact: the nis of the solve with exact ends (BRGENDNIS)\n");
    }
    for r in &bridges {
        let flag0 = if !r.converged { "noconv" } else if r.chi2 < CHI2_11 { "ok" } else { "check" };
        let flag = match r.baro.innov_sd.abs() >= o.baro_flag {
            false => flag0.to_string(),
            true if flag0 == "ok" => "baro".to_string(),
            true => format!("{},baro", flag0),
        };
        // the word gps: the fixes' prior disagrees with the bridge (in place of ok, as baro)
        let flag = match (r.gps.chi2 >= o.gps.flag, flag.as_str()) {
            (false, _) => flag,
            (true, "ok") => "gps".to_string(),
            (true, _) => format!("{},gps", flag),
        };
        // the word fail: the solve used is inconsistent (in place of ok, as baro)
        let flag = match (r.fail, flag.as_str()) {
            (false, _) => flag,
            (true, "ok") => "fail".to_string(),
            (true, _) => format!("{},fail", flag),
        };
        let dr = if r.dropped.is_empty() { "-".to_string() } else { r.dropped.iter().map(|x| x.to_string()).collect::<Vec<_>>().join(",") };
        // the barometer's columns: `-` where there is no value
        let num = |x: f64, p: usize| if x.is_finite() { format!("{:.*}", p, x) } else { "-".to_string() };
        let bz = &r.baro;
        let bcols = format!("{} {} {} {} {} {}", num(bz.dz, 3), num(bz.dz_bridge, 3), num(bz.innov, 3), num(bz.innov_sd, 2), bz.state, num(bz.sd_z0, 4));
        // the fixes' columns (appended after the barometer's and the retries')
        let gz = &r.gps;
        let cnt = |n: usize| if n == usize::MAX { "-".to_string() } else { n.to_string() };
        let gcols = format!(
            "{} {} {} {} {} {} {} {} {} {} {} {}",
            gz.state,
            cnt(gz.na),
            cnt(gz.nb),
            num(gz.ext[0], 1),
            num(gz.ext[1], 1),
            num(gz.inn[0], 3),
            num(gz.inn[1], 3),
            num(gz.inn[2], 4),
            num(gz.chi2, 2),
            num(gz.sd[0], 3),
            num(gz.sd[1], 3),
            num(gz.sd[2], 4)
        );
        b.push_str(&format!(
            "{} {:.9} {:.9} {:.9} {} {} {} {:.3} {:.3} {:.3} {:.4} {:.3} {:.4} {:.2} {:.4} {:.4} {} {} {} {:.9} {} {} {} {:.4} {:.4} {:.4} {:.4} {:.4} {:.4} {:.4} {:.5} {:.4} {:.4} {:.4} {:.4} {:.4} {:.4} {:.2e} {:.2e} {:.4e} {:.4e} {} {} {} {} {} {:.2} {} {}\n",
            r.k,
            r.tb,
            r.tc0,
            r.tc,
            r.l0,
            r.l0 as i64 + r.n as i64 - 1,
            r.n,
            r.tc0 - r.tb,
            r.dh,
            r.dz,
            r.yaw,
            r.sd[0].hypot(r.sd[1]),
            r.sd[3],
            r.chi2,
            r.resv,
            r.resg,
            r.replaced,
            dr,
            flag,
            r.th,
            r.replaced_b,
            r.iters,
            r.out_iter,
            r.d1[0],
            r.d1[1],
            r.d1[2],
            r.d1[3],
            r.sd[0],
            r.sd[1],
            r.sd[2],
            r.sd[3],
            r.corr[0],
            r.corr[1],
            r.corr[2],
            r.corr[3],
            r.corr[4],
            r.corr[5],
            r.tilt,
            r.dv,
            r.resba,
            r.resbg,
            r.cal,
            bcols,
            r.tries,
            g6(r.retry_back),
            g6(r.retry_delay),
            r.nis_base,
            num(r.baro_base, 2),
            gcols
        ));
        if veh_cols {
            b.pop();
            let est = |i: usize| if r.end.est(i) { "est" } else { "exact" };
            let rf = |i: usize| r.baro.refn[i].map_or("-".to_string(), |(nl, _)| if r.baro.own[i] { "cab".to_string() } else { nl.to_string() });
            b.push_str(&format!(" {:.3} {:.3} {} {} {} {} {:.2}\n", r.speed[0], r.speed[1], est(0), est(1), rf(0), rf(1), r.nis_exact));
        }
    }
    let bp = format!("{}.brg", out);
    std::fs::write(&bp, b).map_err(|e| fail(format!("cannot write {}: {}", bp, e)))?;
    // the conditions beyond the exact end conditions, when there can be any
    if o.baro.is_some() || o.gps.file.is_some() {
        let mut c = String::from(COND_HEAD);
        c.push_str(&format!("# made by: srif bridge {} {} {} | {}\n", tracks, traj, out, o.line()));
        if o.veh.end_v > 0.0 {
            c.push_str("# BRGENDV: the end conditions of a gap with an end marked est in the .brg are not exact (that end's speed, and what else BRGENDVABS, BRGENDTILT, BRGENDBA, BRGENDBG name, are estimates)\n");
        }
        if o.veh.baro_v > 0.0 {
            c.push_str("# BRGBAROV: the barometric height of an end that the .brg names fast is made as that switch has it (the .brg names its source), and baro_sd holds what such an end adds (BRGBAROCAB, BRGBAROVREL)\n");
        }
        let num = |x: f64| if x.is_finite() { g(x, 12) } else { "-".to_string() };
        for r in &bridges {
            let at = |l: usize, t: f64| joined.get(l).is_some_and(|x| (x.t - t).abs() < 1e-6);
            if !at(r.line_b, r.tb) || !at(r.line_c, r.tc) {
                return Err(fail(format!("gap {}: the lines {} and {} do not hold t_b {} and t_c {}", r.k, r.line_b, r.line_c, g(r.tb, 12), g(r.tc, 12))));
            }
            let bz = if r.baro.dz.is_finite() { format!("{} {}", num(r.baro.dz), num(r.baro.sd)) } else { "- -".to_string() };
            let gz = match &r.prior {
                Some((z, s)) => format!(
                    "{} {} {} {} {} {} {} {} {}",
                    num(z.x),
                    num(z.y),
                    num(z.z),
                    num(s[(0, 0)]),
                    num(s[(0, 1)]),
                    num(s[(0, 2)]),
                    num(s[(1, 1)]),
                    num(s[(1, 2)]),
                    num(s[(2, 2)])
                ),
                None => vec!["-"; 9].join(" "),
            };
            c.push_str(&format!("{} {:.9} {:.9} {:.9} {} {} {} {} {} {} {}\n", r.k, r.tb, r.tc0, r.tc, r.line_b, r.line_c, r.baro.state, bz, r.gps.state, gz, num(r.yaw_rad)));
        }
        let cp = format!("{}.cond", out);
        std::fs::write(&cp, c).map_err(|e| fail(format!("cannot write {}: {}", cp, e)))?;
    }
    eprintln!(
        "bridge: {}: {} segments, {} left out{}, {} bridges; lines {} -> {} ({}, {})",
        traj,
        segs.len(),
        dropped.len(),
        if dropped.is_empty() { String::new() } else { format!(" ({})", dropped.iter().map(|x| x.to_string()).collect::<Vec<_>>().join(",")) },
        bridges.len(),
        n_in,
        joined.len(),
        out,
        bp
    );
    Ok(())
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::restart::Yaw;

    /// a smooth motion with turns: rates and specific forces of a carrier that turns about the vertical and sways,
    /// sampled at 1 kHz, 100 samples per frame (10 Hz); `imu[i]`: from frame i - 1 to frame i
    fn synth(n_fr: usize) -> (Vec<Vec<Imu>>, Vec<f64>) {
        let dt = 1e-3;
        let mut imu = vec![Vec::new()];
        let mut stamp = vec![100.0];
        for i in 1..=n_fr {
            let mut v = Vec::with_capacity(100);
            for s in 0..100 {
                let t = (i - 1) as f64 * 0.1 + (s as f64 + 0.5) * dt;
                let w = V3::new((0.05 * (0.7 * t).sin()) as Real, (0.04 * (0.5 * t).cos()) as Real, (0.5 * (0.3 * t).sin() + 0.1) as Real);
                let a = V3::new((0.4 * (0.9 * t).sin()) as Real, (0.3 * (0.6 * t).cos()) as Real, (9.806 + 0.2 * (1.3 * t).sin()) as Real);
                v.push(Imu { a, w, dt });
            }
            imu.push(v);
            stamp.push(100.0 + 0.1 * i as f64);
        }
        (imu, stamp)
    }
    fn win(sa: Real, sg: Real, earth: bool) -> Win {
        let mut g = Inertial::new(9.806);
        g.ba_walk = 8.6e-4;
        g.bg_walk = 2.2e-5;
        if earth {
            g.earth_on = true;
            g.earth_w = earth_vec(47.0, 0.0).1;
        }
        let mut w = Win::new(&crate::points::Data::default(), Config::from_env(), g);
        w.sa = sa;
        w.sg = sg;
        w
    }
    fn x0() -> Nav {
        Nav { p: V3::zeros(), v: V3::new(1.0, 0.5, 0.0), ba: V3::new(0.02, -0.01, 0.03), bg: V3::new(1e-3, -2e-3, 5e-4), r: exp_r(&V3::new(0.02, -0.03, 0.8)) }
    }
    fn truth(w: &Win, imu: &[Vec<Imu>], n: usize) -> Vec<Nav> {
        let mut x = vec![x0()];
        for k in 1..=n {
            let y = predict(&w.g, &x[k - 1], &imu[k], 0.0, 0.0, None);
            x.push(y);
        }
        x
    }
    fn nodes(stamp: &[f64], n: usize) -> Vec<(usize, f64)> {
        (0..=n).map(|k| (k, stamp[k])).collect()
    }

    /// (a) noise-free samples: the bridge is the true trajectory, and the placement recovers the far world's heading
    /// and translation
    #[test]
    fn bridge_exact_data() {
        let n = 200;
        let (imu, stamp) = synth(n);
        let mut w = win(7.8e-4, 1.7e-4, true);
        let tr = truth(&w, &imu, n);
        let (psi0, t0) = (1.1 as Real, V3::new(30.0, -12.0, 4.0));
        let xc = Yaw::new(psi0, t0).apply(&tr[n]);
        let iv = intervals(&mut w, &imu, &nodes(&stamp, n), &CalVals::default(), &CalVals::default(), CalMode::Interp).unwrap();
        let sol = solve(&w, &tr[0], &xc, &iv, 20, 20, crate::prec!(1e-6, 1e-3)).unwrap();
        assert!(sol.converged);
        let mut worst: f64 = 0.0;
        for k in 0..=n {
            worst = worst.max(f64::from(boxminus(&sol.x[k], &tr[k]).norm()));
        }
        let fw = forward(&w, &tr[0], &iv);
        let mut dmax: f64 = 0.0;
        for k in 0..n {
            let mut q = M15::zeros();
            let f = predict(&w.g, &fw[k], &iv[k].imu, w.sa, w.sg, Some(&mut q));
            dmax = dmax.max(boxminus_d(&fw[k + 1], &f).norm());
        }
        let (r0, _) = resid(&fw[n], &ends_of(&xc));
        eprintln!("exact data: d_k at the forward prediction up to {:e}; z - h there {:?}", dmax, r0.as_slice());
        let ep = (0..=n).map(|k| f64::from((sol.x[k].p - tr[k].p).norm())).fold(0.0, f64::max);
        eprintln!("exact data: largest error {:e} (position {:e} m), iterations {}, chi2 {:e}; end conditions of the forward prediction {:?}; residual {:?}", worst, ep, sol.iters, sol.chi2, misfit(&fw[n], &ends_of(&xc)), sol.r1.as_slice());
        assert!(worst < crate::prec!(1e-8, 1e-3), "{}", worst);
        let (psi, tilt) = best_yaw(&sol.x[n].r, &xc.r);
        let rz = crate::restart::rot_z(psi);
        let tau = sol.x[n].p - rz * xc.p;
        let dpsi = (f64::from(psi + psi0) + std::f64::consts::PI).rem_euclid(2.0 * std::f64::consts::PI) - std::f64::consts::PI;
        assert!(dpsi.abs() < crate::prec!(1e-9, 1e-4), "heading {}", dpsi);
        assert!(f64::from(tilt) < crate::prec!(1e-9, 1e-3));
        assert!(f64::from((tau + rz * t0).norm()) < crate::prec!(1e-8, 1e-3), "translation {:?}", tau);
        // a line moved by the placement: its attitude is Rz R
        let mut l = Line::parse("1 0 0 0 0.9 0.1 -0.2 0.37 1 2 3 0 0 0 0 0 0 5 6 7 8").unwrap();
        let r0 = m3d(&quat_normalized_matrix(&l.q.map(|a| a as Real)));
        l.move_yaw(0.7, &V3d::new(1.0, 2.0, 3.0), &V3d::new(-1.0, 0.0, 0.0));
        let rz = M3d::new(0.7f64.cos(), -0.7f64.sin(), 0.0, 0.7f64.sin(), 0.7f64.cos(), 0.0, 0.0, 0.0, 1.0);
        let nq = (l.q.iter().map(|a| a * a).sum::<f64>()).sqrt();
        let r1 = m3d(&quat_matrix(&l.q.map(|a| (a / nq) as Real)));
        assert!((r1 - rz * r0).norm() < crate::prec!(1e-12, 1e-5));
        assert!((l.p - V3d::new(-1.0, 0.0, 0.0) - rz * V3d::new(-1.0, -2.0, -3.0)).norm() < 1e-12);
    }

    /// (b) samples with white noise of the model's densities: after convergence the end conditions hold exactly, and
    /// the bridge is closer to the truth than the forward integration from b
    #[test]
    fn bridge_noisy_data() {
        let n = 200;
        let (imu, stamp) = synth(n);
        let (sa, sg) = (7.8e-4, 1.7e-4);
        let mut w = win(sa, sg, false);
        let tr = truth(&w, &imu, n);
        let (mut e_br, mut e_fw) = (0.0f64, 0.0f64);
        for seed in 1..=6 {
            let mut rng = crate::rng::Rng::new(seed);
            let noisy: Vec<Vec<Imu>> = imu
                .iter()
                .map(|f| {
                    f.iter()
                        .map(|m| {
                            let s = (1.0 / m.dt).sqrt() as Real;
                            Imu { a: m.a + rng.normal3() * (sa * s), w: m.w + rng.normal3() * (sg * s), dt: m.dt }
                        })
                        .collect()
                })
                .collect();
            let iv = intervals(&mut w, &noisy, &nodes(&stamp, n), &CalVals::default(), &CalVals::default(), CalMode::Off).unwrap();
            let sol = solve(&w, &tr[0], &tr[n], &iv, 20, 20, crate::prec!(1e-6, 1e-3)).unwrap();
            assert!(sol.converged, "seed {}: steps {:?}", seed, sol.steps);
            let mis = misfit(&sol.x[n], &ends_of(&tr[n]));
            assert!(mis[0] < crate::prec!(1e-9, 1e-4) && mis[1] < crate::prec!(1e-9, 1e-4) && mis[2] < crate::prec!(1e-12, 1e-5) && mis[3] < crate::prec!(1e-12, 1e-6), "seed {}: end conditions {:?}", seed, mis);
            assert!(boxminus(&sol.x[0], &tr[0]).norm() == 0.0);
            let fw = forward(&w, &tr[0], &iv);
            let (mut b, mut f) = (0.0f64, 0.0f64);
            for k in 0..=n {
                b += f64::from((sol.x[k].p - tr[k].p).norm_squared());
                f += f64::from((fw[k].p - tr[k].p).norm_squared());
            }
            let mid = n / 2;
            eprintln!("seed {}: rms position error bridge {:.4} m forward {:.4} m; mid-gap {:.4} against {:.4}; chi2 {:.2}, iterations {}", seed, (b / n as f64).sqrt(), (f / n as f64).sqrt(), (sol.x[mid].p - tr[mid].p).norm(), (fw[mid].p - tr[mid].p).norm(), sol.chi2, sol.iters);
            e_br += f64::from((sol.x[mid].p - tr[mid].p).norm_squared());
            e_fw += f64::from((fw[mid].p - tr[mid].p).norm_squared());
        }
        assert!(e_br < e_fw, "mid-gap: bridge {} forward {}", e_br.sqrt(), e_fw.sqrt());
    }

    /// (c) one pass equals the conditional mean of the same linear-Gaussian problem by dense algebra: x = T w - T d,
    /// w ~ N(0, blockdiag Q), conditioned on H x_N = z - h(xh_N); at the forward prediction and at a perturbed
    /// trajectory (d not zero); also with the barometric row (the measurement extended by e_z' x_N with variance R)
    #[test]
    fn bridge_pass_against_dense() {
        let n = 6;
        let (imu0, stamp) = synth(n);
        let imu: Vec<Vec<Imu>> = imu0.iter().map(|f| f.iter().step_by(10).map(|m| Imu { dt: 1e-2, ..*m }).collect()).collect();
        let mut w = win(5e-3, 2e-3, true);
        let tr = truth(&w, &imu, n);
        let xc = Yaw::new(0.3, V3::new(1.0, 2.0, 3.0)).apply(&boxplus(&tr[n], &[0.0, 0.0, 0.0, 0.01, -0.02, 0.005, 0.05, -0.02, 0.03, 1e-3, 2e-3, -1e-3, 1e-4, -2e-4, 3e-4]));
        let iv = intervals(&mut w, &imu, &nodes(&stamp, n), &CalVals::default(), &CalVals::default(), CalMode::Off).unwrap();
        let z = ends_of(&xc);
        let mut rng = crate::rng::Rng::new(7);
        let bar = Baro { dz: f64::from(tr[n].p.z - tr[0].p.z) + 0.7, var: 0.3 };
        for (perturbed, baro) in [(false, None), (true, None), (false, Some(bar)), (true, Some(bar))] {
            let mut xh = forward(&w, &tr[0], &iv);
            if perturbed {
                for x in xh.iter_mut().skip(1) {
                    let d: [Real; 15] = std::array::from_fn(|i| rng.n() * if i < 3 { 0.05 } else if i < 6 { 0.01 } else if i < 9 { 0.02 } else { 1e-3 });
                    *x = boxplus(x, &d);
                }
            }
            let ps = pass_b(&w, &xh, &iv, &z, baro).unwrap();
            // dense: Phi, Q, d per interval
            let (mut phi, mut q, mut dd) = (Vec::new(), Vec::new(), Vec::new());
            for k in 0..n {
                let mut c = M15::zeros();
                let f = predict(&w.g, &xh[k], &iv[k].imu, w.sa, w.sg, Some(&mut c));
                phi.push(d15(&transition(&w.g, &xh[k], &iv[k].imu, None)));
                q.push(d15(&c));
                dd.push(boxminus_d(&xh[k + 1], &f));
            }
            let nn = 15 * n;
            let mut t = nalgebra::DMatrix::<f64>::zeros(nn, nn);
            for i in 0..n {
                // block (i, j): x_{i+1} from w_j, j <= i: Phi_i ... Phi_{j+1}
                let mut acc = M15d::identity();
                for j in (0..=i).rev() {
                    t.view_mut((15 * i, 15 * j), (15, 15)).copy_from(&acc);
                    acc *= phi[j];
                }
            }
            let mut qb = nalgebra::DMatrix::<f64>::zeros(nn, nn);
            let mut dv = nalgebra::DVector::<f64>::zeros(nn);
            for k in 0..n {
                qb.view_mut((15 * k, 15 * k), (15, 15)).copy_from(&q[k]);
                dv.rows_mut(15 * k, 15).copy_from(&dd[k]);
            }
            let mu = -(&t * &dv);
            let sig = &t * &qb * t.transpose();
            let (r0, h) = resid(&xh[n], &z);
            let nm = if baro.is_some() { 12 } else { 11 };
            let mut am = nalgebra::DMatrix::<f64>::zeros(nm, nn);
            am.view_mut((0, 15 * (n - 1)), (11, 15)).copy_from(&h);
            let mut y = nalgebra::DVector::<f64>::zeros(nm);
            y.rows_mut(0, 11).copy_from(&r0);
            let mut s = &am * &sig * am.transpose();
            if let Some(b) = baro {
                am[(11, 15 * (n - 1) + 2)] = 1.0;
                y[11] = b.dz - f64::from(xh[n].p.z - xh[0].p.z);
                s = &am * &sig * am.transpose();
                s[(11, 11)] += b.var;
            }
            let innov = y - &am * &mu;
            let ex = &mu + &sig * am.transpose() * s.clone().lu().solve(&innov).unwrap();
            let mut worst: f64 = 0.0;
            let mut scale: f64 = 0.0;
            for k in 1..=n {
                let a = ex.rows(15 * (k - 1), 15);
                worst = worst.max((a - ps.delta[k]).norm());
                scale = scale.max(a.norm());
            }
            let chi2 = innov.dot(&s.clone().lu().solve(&innov).unwrap());
            eprintln!("pass against dense (perturbed {}, barometric row {}): largest difference {:e} of corrections up to {:e}; chi2 {} against {}", perturbed, baro.is_some(), worst, scale, ps.chi2, chi2);
            if baro.is_some() {
                // the posterior of the placement: the dense conditional covariance of x_N
                let k = 15 * (n - 1);
                let sn = sig.view((k, k), (15, 15)).into_owned();
                let an = am.columns(k, 15).into_owned();
                let post = &sn - &sn * an.transpose() * s.clone().lu().solve(&(&an * &sn)).unwrap();
                let dp = (0..15).flat_map(|i| (0..15).map(move |j| (i, j))).map(|(i, j)| (post[(i, j)] - ps.pplus[(i, j)]).abs()).fold(0.0, f64::max);
                eprintln!("  posterior at c against dense: largest difference {:e} (sd_z {})", dp, ps.cov4[(2, 2)].sqrt());
                assert!(dp < crate::prec!(1e-9, 1e-4) * post.amax().max(1.0), "{}", dp);
            }
            assert!(worst < crate::prec!(1e-9, 1e-3) * scale.max(1.0), "{} {}", worst, scale);
            assert!((chi2 - ps.chi2).abs() < crate::prec!(1e-8, 1e-2) * chi2.max(1.0));
            assert!(ps.delta[0].norm() == 0.0);
        }
    }

    /// (d) samples distorted by a gyroscope matrix that changes linearly in time across the gap: `interp` takes it
    /// out (the bridge is the truth), `hold` does not
    #[test]
    fn bridge_calibration_interpolated() {
        let n = 100;
        let (imu, stamp) = synth(n);
        let mut w = win(7.8e-4, 1.7e-4, false);
        w.x.cal_gm = 0;
        w.x.icols = (0..9).map(|j| (j, j)).collect();
        w.x.names = (0..9).map(|j| format!("g{}{}", j / 3, j % 3)).collect();
        let tr = truth(&w, &imu, n);
        let mut vb = CalVals::default();
        let mut vc = CalVals::default();
        vb.dg = M3::new(1.5e-3, -0.4e-3, 0.3e-3, 0.2e-3, 1.2e-3, -0.5e-3, 0.3e-3, 0.1e-3, -0.8e-3);
        vc.dg = M3::new(-1.0e-3, 0.6e-3, -0.2e-3, -0.3e-3, 3.0e-3, 0.4e-3, -0.6e-3, 0.5e-3, 1.4e-3);
        // the raw samples: the matrix of each frame interval is the one at its middle
        let (t0, t1) = (stamp[0], stamp[n]);
        let raw: Vec<Vec<Imu>> = (0..=n)
            .map(|i| {
                if i == 0 {
                    return Vec::new();
                }
                let s = (0.5 * (stamp[i - 1] + stamp[i]) - t0) / (t1 - t0);
                let dg = lerp_cal(&w.x, &vb, &vc, s).dg;
                let inv = (M3::identity() + dg).try_inverse().unwrap();
                imu[i].iter().map(|m| Imu { w: inv * m.w, ..*m }).collect()
            })
            .collect();
        let mut err = [0.0f64; 2];
        for (e, mode) in err.iter_mut().zip([CalMode::Interp, CalMode::Hold]) {
            let iv = intervals(&mut w, &raw, &nodes(&stamp, n), &vb, &vc, mode).unwrap();
            let sol = solve(&w, &tr[0], &tr[n], &iv, 20, 20, crate::prec!(1e-6, 1e-3)).unwrap();
            for k in 0..=n {
                *e = e.max(f64::from((sol.x[k].p - tr[k].p).norm()));
            }
        }
        // off with no state: the samples as given
        let iv = intervals(&mut w, &raw, &nodes(&stamp, n), &vb, &vc, CalMode::Off).unwrap();
        assert!(iv[3].imu.iter().zip(&raw[4]).all(|(a, b)| a.w == b.w && a.a == b.a));
        eprintln!("gyroscope matrix across the gap: largest position error interp {:e} m, hold {:e} m", err[0], err[1]);
        assert!(err[0] < crate::prec!(1e-8, 1e-3), "{}", err[0]);
        assert!(err[1] > 1e-3 && err[1] > 10.0 * err[0], "{}", err[1]);
    }

    #[test]
    fn bridge_cal_table() {
        let txt = "# segment 0\n# prev t sub g00:c g00:s i0.f:c i0.f:s   (entries of dense_delta: c causal (stored at the step), s smoothed)\n10 1.0 0 0.001 0.002 0.5 0.5\n11 1.1 0 0.003 0.004 nan nan\n# segment 2\n# prev t sub g00:c g00:s   (entries)\n50 5.0 0 -0.001 -0.002\n";
        let tab = parse_cal_table(txt).unwrap();
        assert_eq!(tab.parts.len(), 2);
        let mut x = CalX::default();
        x.cal_gm = 0;
        x.icols = (0..9).map(|j| (j, j)).collect();
        x.names = (0..9).map(|j| format!("g{}{}", j / 3, j % 3)).collect();
        let (v, t, miss) = tab.at(&x, 0, 1.05, false).unwrap();
        assert_eq!((t, v.dg[(0, 0)] as f64), (1.0, 0.001 as Real as f64));
        assert_eq!(miss.len(), 8);
        let (v, _, _) = tab.at(&x, 0, 2.0, true).unwrap();
        assert_eq!(v.dg[(0, 0)] as f64, 0.004 as Real as f64);
        let (v, _, _) = tab.at(&x, 2, 0.0, false).unwrap();
        assert_eq!(v.dg[(0, 0)] as f64, -0.001 as Real as f64);
        assert!(tab.at(&x, 1, 0.0, false).is_err());
    }

    /// (e) the barometric row on noise-free samples: a consistent height change does not move the bridge; an offset
    /// moves the vertical placement by the Kalman gain sd_z^2 / (sd_z^2 + R) times the innovation (first order) and
    /// leaves the 11 end conditions exact; a very large R gives the bridge without the barometer
    #[test]
    fn bridge_baro_condition() {
        let n = 200;
        let (imu, stamp) = synth(n);
        let mut w = win(7.8e-4, 1.7e-4, true);
        let tr = truth(&w, &imu, n);
        let xc = Yaw::new(0.4, V3::new(-7.0, 3.0, 2.5)).apply(&tr[n]);
        let iv = intervals(&mut w, &imu, &nodes(&stamp, n), &CalVals::default(), &CalVals::default(), CalMode::Off).unwrap();
        let tol = crate::prec!(1e-7, 1e-3);
        let sol0 = solve(&w, &tr[0], &xc, &iv, 20, 20, tol).unwrap();
        let dz = f64::from(tr[n].p.z - tr[0].p.z);
        let sd0 = sol0.cov4[(2, 2)].sqrt();
        let worst = |a: &Sol, b: &Sol| (0..=n).map(|k| f64::from(boxminus(&a.x[k], &b.x[k]).norm())).fold(0.0, f64::max);
        // consistent
        let solc = solve_b(&w, &tr[0], &xc, &iv, 20, 20, tol, Some(Baro { dz, var: 1.0 })).unwrap();
        let dc = worst(&solc, &sol0);
        // an offset of three standard deviations, R = sd_z^2 (gain 1/2)
        let (off, r) = (3.0 * sd0, sd0 * sd0);
        let solo = solve_b(&w, &tr[0], &xc, &iv, 20, 20, tol, Some(Baro { dz: dz + off, var: r })).unwrap();
        let shift = f64::from(solo.x[n].p.z - sol0.x[n].p.z);
        let want = sd0 * sd0 / (sd0 * sd0 + r) * off;
        let dh = f64::from((solo.x[n].p - sol0.x[n].p).xy().norm());
        let mis = misfit(&solo.x[n], &ends_of(&xc));
        // a very large R
        let soll = solve_b(&w, &tr[0], &xc, &iv, 20, 20, tol, Some(Baro { dz: dz + 100.0, var: 1e12 })).unwrap();
        let dl = worst(&soll, &sol0);
        eprintln!(
            "barometric row: sd_z without {:.4e} m; consistent: largest change {:e}; offset {:.4e} m: vertical shift {:.6e} m against the gain's {:.6e} (relative {:.2e}), horizontal {:.2e} m, sd_z after {:.4e} against {:.4e}, end conditions {:?}, iterations {}; R = 1e12: largest change {:e}",
            sd0,
            dc,
            off,
            shift,
            want,
            (shift - want).abs() / want,
            dh,
            solo.cov4[(2, 2)].sqrt(),
            (sd0 * sd0 * r / (sd0 * sd0 + r)).sqrt(),
            mis,
            solo.iters,
            dl
        );
        assert!(solc.converged && solo.converged && soll.converged);
        assert!(dc < crate::prec!(1e-8, 1e-3), "{}", dc);
        assert!((shift - want).abs() < crate::prec!(1e-2, 5e-2) * want, "{} {}", shift, want);
        assert!(mis[0] < crate::prec!(1e-9, 1e-4) && mis[1] < crate::prec!(1e-9, 1e-4) && mis[2] < crate::prec!(1e-12, 1e-5) && mis[3] < crate::prec!(1e-12, 1e-6), "end conditions {:?}", mis);
        assert!((solo.cov4[(2, 2)] - sd0 * sd0 * r / (sd0 * sd0 + r)).abs() < crate::prec!(1e-2, 5e-2) * sd0 * sd0);
        assert!(dl < crate::prec!(1e-8, 1e-3), "{}", dl);
    }

    /// the barometric height: the median of the window (robust to a pulse), its count, too few samples
    #[test]
    fn bridge_baro_height() {
        let txt = "# t p T\n".to_string() + &(0..100).map(|i| format!("{} {} 20.0\n", 10.0 + 0.1 * i as f64, if i == 52 { 99000.0 } else { 97000.0 + i as f64 })).collect::<String>();
        let tab = read_baro(&txt).unwrap();
        assert_eq!(tab.len(), 100);
        // t 15 +- 1: samples 40 .. 60 (21), the pulse at 52 is not the median
        let (h, n) = baro_height(&tab, 15.0, 1.0 + 1e-9);
        assert_eq!(n, 21);
        assert!((h.unwrap() - baro_alt(97050.0)).abs() < 1e-9);
        // 10 samples (even count): the mean of the middle two
        let (h, n) = baro_height(&tab, 10.0, 0.9 + 1e-9);
        assert_eq!(n, 10);
        assert!((h.unwrap() - baro_alt(97004.5)).abs() < 1e-9);
        assert_eq!(baro_height(&tab, 10.0, 0.8 + 1e-9), (None, 9));
        assert_eq!(baro_height(&tab, 50.0, 2.0).1, 0);
        // a metre is about 12 Pa near the ground
        let dzp = baro_alt(101325.0 - 12.0) - baro_alt(101325.0);
        assert!(dzp > 0.95 && dzp < 1.05, "{}", dzp);
        assert!(read_baro("1 x\n").is_err());
    }

    fn seg(i: usize, t0: f64, t1: f64) -> SegL {
        SegL { i, t0, t1 }
    }
    fn tline(t: f64) -> String {
        format!("{} {} 0 0 1 0 0 0 0 0 0 0 0 0 0 0 0 5 6 0 {}", g(t, 12), t, t)
    }

    /// leading segments: a first segment shorter than BRGDROPLEAD is left out with the gap after it, the output begins
    /// with the first kept segment's lines unchanged; a first segment of at least BRGDROPLEAD (though shorter than
    /// BRGDROPLEN) changes nothing: the inner rule alone, as before the leading rule
    #[test]
    fn bridge_leading_segments() {
        let (len, lead_len) = (120.0, 60.0);
        // three segments, the first 17 s long
        let segs = vec![seg(0, 10.0, 27.0), seg(1, 33.0, 400.0), seg(2, 420.0, 900.0)];
        let (d, lead, note) = left_out(&segs, "auto", len, lead_len).unwrap();
        assert_eq!((d, lead.clone(), note), (vec![0], vec![0], None));
        // BRGDROPLEAD=0: no leading rule
        assert_eq!(left_out(&segs, "auto", len, 0.0).unwrap(), (vec![], vec![], None));
        // a first segment above BRGDROPLEAD (87 s) and a short second one: the second is inner, as before
        let segs5 = vec![seg(0, 10.0, 97.0), seg(1, 100.0, 140.0), seg(2, 150.0, 900.0)];
        assert_eq!(left_out(&segs5, "auto", len, lead_len).unwrap(), (vec![1], vec![], None));
        // a short first one, then one of 90 s (at least BRGDROPLEAD, below BRGDROPLEN): that one is the first kept
        // segment, not an inner one (nothing kept before it)
        let segs6 = vec![seg(0, 10.0, 27.0), seg(1, 30.0, 120.0), seg(2, 130.0, 900.0)];
        assert_eq!(left_out(&segs6, "auto", len, lead_len).unwrap(), (vec![0], vec![0], None));
        let lines: Vec<Line> = (0..=900).map(|k| Line::parse(&tline(10.0 + k as f64)).unwrap()).collect();
        let kept: Vec<SegL> = segs.iter().filter(|s| !lead.contains(&s.i)).copied().collect();
        let a = kept_lines(lines.clone(), segs.len(), &kept);
        assert_eq!(a[0].t, 33.0);
        assert_eq!(a.len(), (400 - 33 + 1) + (900 - 420 + 1));
        assert!(a.iter().all(|l| l.fmt() == format!("{}\n", tline(l.t))));
        // the long first segment: today's rule (the short inner ones only)
        let segs2 = vec![seg(0, 10.0, 300.0), seg(1, 310.0, 330.0), seg(2, 340.0, 900.0)];
        assert_eq!(left_out(&segs2, "auto", len, lead_len).unwrap(), (vec![1], vec![], None));
        assert_eq!(left_out(&segs, "none", len, lead_len).unwrap(), (vec![], vec![], None));
        // a short first one followed by a short second one (40 s): both leading candidates, left out up to the first
        // segment of at least BRGDROPLEAD; the inner rule after it (segment 3); an explicit list naming segment 0
        let segs3 = vec![seg(0, 10.0, 27.0), seg(1, 30.0, 70.0), seg(2, 95.0, 400.0), seg(3, 410.0, 420.0), seg(4, 430.0, 900.0)];
        assert_eq!(left_out(&segs3, "auto", len, lead_len).unwrap(), (vec![0, 1, 3], vec![0, 1], None));
        assert_eq!(left_out(&segs3, "0,3", len, lead_len).unwrap(), (vec![0, 3], vec![0], None));
        // none reaches BRGDROPLEAD: all kept by the leading rule, with a note
        let segs4 = vec![seg(0, 10.0, 27.0), seg(1, 30.0, 50.0)];
        let (d, lead, note) = left_out(&segs4, "auto", len, lead_len).unwrap();
        assert!(d.is_empty() && lead.is_empty() && note.is_some());
        // the whole run on two segments (no bridge: nothing is set up): the output is the second segment's lines
        // (files next to the test binary, in the build's target directory)
        let dir = std::env::current_exe().unwrap().parent().unwrap().join(format!("srif_bridge_lead_{}", std::process::id()));
        std::fs::create_dir_all(&dir).unwrap();
        let tp = dir.join("traj.txt");
        let txt: String = (0..=390).map(|k| tline(10.0 + k as f64) + "\n").filter(|l| {
            let t: f64 = l.split_whitespace().next().unwrap().parse().unwrap();
            t <= 27.0 || t >= 33.0
        }).collect();
        std::fs::write(&tp, &txt).unwrap();
        let segtxt = "# seg ...\n0 0 10 17 27 0 0 0 0 - 18 0 0 lost 20 6 6 points\n1 23 33 390 400 1 0 0 0 0 368 0 0 end - - - -\n";
        std::fs::write(dir.join("traj.txt.seg"), segtxt).unwrap();
        let out = dir.join("joined.txt");
        let o = Opts { cdelay: 15.0, bback: 0.0, drop: "auto".into(), droplen: len, droplead: lead_len, cal: CalMode::Off, caltab: None, smoothed: false, iter: 20, max_iter: 20, tol: 1e-4, seg: None, baro: None, baro_sd: 1.0, baro_win: 2.0, baro_use: true, baro_flag: 5.0, chi2max: 400.0, retry: vec![(3.0, 0.0)], gps: GpsOpts::default(), bgsd: 0.0, veh: VehOpts::default() };
        run("unused", tp.to_str().unwrap(), out.to_str().unwrap(), &o).unwrap();
        let got = std::fs::read_to_string(&out).unwrap();
        let want: String = txt.lines().filter(|l| l.split_whitespace().next().unwrap().parse::<f64>().unwrap() >= 33.0).map(|l| format!("{}\n", l)).collect();
        assert_eq!(got, want);
        let brg = std::fs::read_to_string(dir.join("joined.txt.brg")).unwrap();
        assert!(brg.contains("# leading segments left out: 0 (t 10 .. 27), 18 lines not written\n"), "{}", brg);
        assert!(brg.lines().all(|l| l.starts_with('#')));
        // the long first segment (two segments, nothing left out) would need the bridge: its rule is checked above
        for f in ["traj.txt", "traj.txt.seg", "joined.txt", "joined.txt.brg"] {
            let _ = std::fs::remove_file(dir.join(f));
        }
        let _ = std::fs::remove_dir(&dir);
    }

    /// the retries' decision (`choose`) and the parsing of BRGRETRY
    #[test]
    fn bridge_retry_choice() {
        let t = |nis: f64, b: Option<f64>| Some(Test { nis, baro_sd: b });
        let (c, f) = (400.0, 5.0);
        // the base consistent: the base, no word
        assert_eq!(choose(&[t(120.0, Some(-2.0))], c, f), (0, None));
        // the first try consistent
        assert_eq!(choose(&[t(900.0, None), t(80.0, None)], c, f), (1, None));
        // the third try consistent, the second skipped
        assert_eq!(choose(&[t(900.0, Some(1.0)), t(500.0, Some(1.0)), None, t(60.0, Some(-4.9))], c, f), (3, None));
        // none consistent: the base, fail
        assert_eq!(choose(&[t(900.0, None), t(800.0, None), None, t(410.0, Some(0.0))], c, f), (0, Some("fail")));
        // inconsistent by the barometer alone
        let b = Test { nis: 114.0, baro_sd: Some(-6.8) };
        assert!(inconsistent(&b, c, f));
        assert_eq!(choose(&[Some(b), t(93.0, Some(-2.3))], c, f), (1, None));
        assert_eq!(choose(&[Some(b)], c, f), (0, Some("fail")));
        // the limits: |baro| = BRGBAROFLAG is inconsistent, nis = BRGCHI2 is not; no barometer test: nis alone
        assert!(inconsistent(&Test { nis: 1.0, baro_sd: Some(5.0) }, c, f));
        assert!(!inconsistent(&Test { nis: 400.0, baro_sd: Some(4.99) }, c, f));
        assert!(!inconsistent(&Test { nis: 399.0, baro_sd: None }, c, f));
        // BRGCHI2=0: everything consistent, the base
        assert!(!inconsistent(&Test { nis: 5000.0, baro_sd: Some(-20.0) }, 0.0, f));
        assert_eq!(choose(&[t(5000.0, Some(-20.0)), t(1.0, None)], 0.0, f), (0, None));
        // BRGRETRY
        assert_eq!(parse_retry("3,6,9,12").unwrap(), vec![(3.0, 0.0), (6.0, 0.0), (9.0, 0.0), (12.0, 0.0)]);
        assert_eq!(parse_retry(" 3, 4.5:10 ,0:5").unwrap(), vec![(3.0, 0.0), (4.5, 10.0), (0.0, 5.0)]);
        assert!(parse_retry("none").unwrap().is_empty() && parse_retry(" ").unwrap().is_empty());
        assert_eq!(retry_str(&parse_retry("3,4.5:10").unwrap()), "3,4.5:10");
        assert_eq!(retry_str(&[]), "none");
        for bad in ["3,,6", "x", "3:", "-3", "0", "0:0", "3:4:5", "3;6", "nan", "3:-1"] {
            let e = parse_retry(bad).unwrap_err();
            assert!(e.starts_with("BRGRETRY=") && e.contains("`back` or `back:delay`"), "{}: {}", bad, e);
        }
    }

    /// The retries through `run`: two segments of noise-free samples, the first one's velocity 1 m/s wrong over its
    /// last 2 s (as a filter going wrong before its segment ends), the second in a world turned and moved. The base
    /// bridge (from the first segment's last pose) is inconsistent; the try 3 s back starts from a correct state and is
    /// used: t_b, replaced_b and the replaced lines (the bridge's velocity, the observation counts kept) are the try's.
    /// A first try that cannot be made (b before the segment's start) is skipped. BRGCHI2=0: the base as before; no
    /// tries: the base with the word fail.
    #[test]
    fn bridge_retry_run() {
        let n = 600;
        let (imu, stamp) = synth(n);
        let w = win(7.8e-4, 1.7e-4, false);
        let tr = truth(&w, &imu, n);
        let line = |k: usize, x: &Nav| {
            let mut l = Line { t: stamp[k], p: V3d::zeros(), q: [1.0, 0.0, 0.0, 0.0], v: V3d::zeros(), ba: V3d::zeros(), bg: V3d::zeros(), nobs: 5, npts: 6, ngate: 0, total: stamp[k], text: None };
            l.set(x, &V3d::zeros());
            l.fmt()
        };
        // segment 0: frames 0 ..= 250 (t 100 .. 125), wrong from frame 231 (t 123.1); segment 1: frames 300 ..= 600
        // (t 130 .. 160)
        let yw = Yaw::new(0.9, V3::new(20.0, -5.0, 1.0));
        let mut txt = String::new();
        for k in 0..=250 {
            let mut x = tr[k];
            if k > 230 {
                x.v += V3::new(1.0, 0.0, 0.0);
            }
            txt += &line(k, &x);
        }
        for k in 300..=n {
            txt += &line(k, &yw.apply(&tr[k]));
        }
        let dir = std::env::current_exe().unwrap().parent().unwrap().join(format!("srif_bridge_retry_{}", std::process::id()));
        std::fs::create_dir_all(&dir).unwrap();
        let tp = dir.join("traj.txt");
        std::fs::write(&tp, &txt).unwrap();
        std::fs::write(dir.join("traj.txt.seg"), "# seg ...\n0 0 100 250 125 0 0 0 0 - 251 0 0 lost 20 6 6 points\n1 300 130 600 160 1 0 0 0 0 301 0 0 end - - - -\n").unwrap();
        let out = dir.join("joined.txt");
        let mut mk = || -> Result<Setup, i32> {
            let mut e = crate::brk::Brk::new(&crate::points::Data::default(), Config::from_env(), w.g);
            e.w.sa = w.sa;
            e.w.sg = w.sg;
            Ok(Setup { e, imu: imu.clone(), stamp: stamp.clone() })
        };
        let o = |chi2max: f64, retry: Vec<(f64, f64)>| Opts { cdelay: 2.0, bback: 0.0, drop: "auto".into(), droplen: 120.0, droplead: 0.0, cal: CalMode::Off, caltab: None, smoothed: false, iter: 20, max_iter: 20, tol: crate::prec!(1e-4, 1e-3), seg: None, baro: None, baro_sd: 1.0, baro_win: 2.0, baro_use: true, baro_flag: 5.0, chi2max, retry, gps: GpsOpts::default(), bgsd: 0.0, veh: VehOpts::default() };
        // the .brg's columns by name, and the joined trajectory's line at t
        let brg = || -> std::collections::HashMap<String, String> {
            let b = std::fs::read_to_string(dir.join("joined.txt.brg")).unwrap();
            let names: Vec<&str> = b.lines().rfind(|l| l.starts_with("# gap ")).unwrap()[2..].split_whitespace().collect();
            let rows: Vec<&str> = b.lines().filter(|l| !l.starts_with('#')).collect();
            assert_eq!(rows.len(), 1);
            let vals: Vec<&str> = rows[0].split_whitespace().collect();
            assert_eq!(names.len(), vals.len());
            names.iter().zip(&vals).map(|(a, b)| (a.to_string(), b.to_string())).collect()
        };
        let at = |t: f64| -> Line {
            let s = std::fs::read_to_string(&out).unwrap();
            s.lines().map(|l| Line::parse(l).unwrap()).find(|l| (l.t - t).abs() < 1e-6).unwrap()
        };
        let num = |m: &std::collections::HashMap<String, String>, k: &str| m[k].parse::<f64>().unwrap();
        let mut p = |o: &Opts| run_with("unused", tp.to_str().unwrap(), out.to_str().unwrap(), o, &mut mk).unwrap();
        // the default tries: the base inconsistent, the try 3 s back used
        p(&o(400.0, vec![(3.0, 0.0), (6.0, 0.0)]));
        let m = brg();
        eprintln!("retry: t_b {} replaced_b {} nis {} nis_base {} tries {} flag {}", m["t_b"], m["replaced_b"], m["nis"], m["nis_base"], m["tries"], m["flag"]);
        assert!(num(&m, "nis_base") > 400.0 && num(&m, "nis") < 1.0, "{:?}", m);
        assert!((num(&m, "t_b") - 122.0).abs() < 1e-6 && m["replaced_b"] == "30" && m["tries"] == "2", "{:?}", m);
        assert!(m["retry_back"] == "3" && m["retry_delay"] == "0" && m["baro_base"] == "-" && m["flag"] == "ok", "{:?}", m);
        // a replaced line: the bridge's velocity (the truth), the counts kept; b itself as it was
        let l = at(124.0);
        assert!((l.v - v3d(&tr[240].v)).norm() < crate::prec!(1e-6, 1e-3) && l.nobs == 5 && l.npts == 6, "{:?}", l);
        assert_eq!(at(122.0).fmt(), line(220, &tr[220]));
        let joined = std::fs::read_to_string(&out).unwrap();
        // a first try that cannot be made: skipped, not counted
        p(&o(400.0, vec![(30.0, 0.0), (3.0, 0.0)]));
        let m = brg();
        assert!(m["tries"] == "2" && m["retry_back"] == "3" && m["replaced_b"] == "30", "{:?}", m);
        assert_eq!(std::fs::read_to_string(&out).unwrap(), joined);
        // BRGCHI2=0: the base, no word
        p(&o(0.0, vec![(3.0, 0.0)]));
        let m = brg();
        assert!((num(&m, "t_b") - 125.0).abs() < 1e-6 && m["replaced_b"] == "0" && m["tries"] == "1" && m["flag"] == "check" && m["retry_back"] == "0", "{:?}", m);
        assert_eq!(m["nis"], m["nis_base"]);
        let base = std::fs::read_to_string(&out).unwrap();
        assert!((at(124.0).v - v3d(&tr[240].v)).norm() > 0.5);
        // no tries: the base, fail
        p(&o(400.0, vec![]));
        let m = brg();
        assert!((num(&m, "t_b") - 125.0).abs() < 1e-6 && m["tries"] == "1" && m["flag"] == "check,fail", "{:?}", m);
        assert_eq!(std::fs::read_to_string(&out).unwrap(), base);
        for f in ["traj.txt", "traj.txt.seg", "joined.txt", "joined.txt.brg"] {
            let _ = std::fs::remove_file(dir.join(f));
        }
        let _ = std::fs::remove_dir(&dir);
    }

    // ---- the position fixes (BRGGPS) and the gyroscope biases of the ends as estimates (BRGBGSD)

    /// the stretch of a side (path, time and line limits) and the fixes used of it (standard deviation, step, minimum
    /// distance, a hole in the lines)
    #[test]
    fn bridge_gps_stretch_and_fixes() {
        // lines every 0.1 s from 0 to 60 s, none in 12.1 .. 12.6 (a hole of 0.7 s); x at 1 m/s up to 30 s, still up
        // to 40 s, then y at 3 m/s
        let pos = |t: f64| if t <= 30.0 { V3d::new(t, 0.0, 0.0) } else if t <= 40.0 { V3d::new(30.0, 0.0, 0.0) } else { V3d::new(30.0, 3.0 * (t - 40.0), 0.0) };
        let t: Vec<f64> = (0..=600).filter(|k| !(121..=126).contains(k)).map(|k| k as f64 * 0.1).collect();
        let p: Vec<V3d> = t.iter().map(|&x| pos(x)).collect();
        let at = |x: f64| t.iter().position(|&y| (y - x).abs() < 1e-9).unwrap();
        let j = t.len() - 1;
        // back from 60 s: 50 m of path at 3 m/s end at 60 - 50/3 s (the first line at or beyond 50 m)
        let (i0, i1, s) = stretch(&t, &p, j, -1, 0, 50.0, 1000.0);
        assert_eq!(i1, j);
        assert!((t[i0] - 43.3).abs() < 1e-9 && (s - 50.1).abs() < 1e-6, "{} {}", t[i0], s);
        // the time limit; the line limit
        let (i0, _, s) = stretch(&t, &p, j, -1, 0, 500.0, 10.05);
        assert!((t[i0] - 50.0).abs() < 1e-9 && (s - 30.0).abs() < 1e-6, "{} {}", t[i0], s);
        let (i0, _, _) = stretch(&t, &p, j, -1, at(55.0), 500.0, 1000.0);
        assert_eq!(i0, at(55.0));
        // forward from 0 s: 19.95 m at 1 m/s (the first line at or beyond: 20 s)
        let (i0, i1, s) = stretch(&t, &p, 0, 1, j, 19.95, 1000.0);
        assert!(i0 == 0 && (t[i1] - 20.0).abs() < 1e-9 && (s - 20.0).abs() < 1e-6, "{} {}", t[i1], s);
        // through the still part: 10 s and no path
        let (i0, i1, s) = stretch(&t, &p, at(30.0), 1, j, 2.0, 1000.0);
        assert!(i0 == at(30.0) && (t[i1] - 40.7).abs() < 1e-9 && (s - 2.1).abs() < 1e-6, "{} {}", t[i1], s);
        // the limit on the wrong side: the junction alone
        assert_eq!(stretch(&t, &p, at(10.0), -1, at(20.0), 50.0, 100.0), (at(10.0), at(10.0), 0.0));
        assert_eq!(stretch(&t, &p, at(20.0), 1, at(10.0), 50.0, 100.0), (at(20.0), at(20.0), 0.0));
        // fixes every second (and one at 12.5 s, in the hole), sd 3 m but 12 m at 10 s
        let mut fx: Vec<Fix> = (0..=60).map(|k| Fix { t: k as f64, e: 0.0, n: 0.0, sd: if k == 10 { 12.0 } else { 3.0 } }).collect();
        fx.push(Fix { t: 12.5, e: 0.0, n: 0.0, sd: 1.0 });
        fx.sort_by(|a, b| a.t.total_cmp(&b.t));
        let used = pick_fixes(&fx, &t, &p, 0, j, 9.5, 5.0, 2.0);
        let ts: Vec<f64> = used.iter().map(|&(q, _)| fx[q].t).collect();
        // 10 s: sd too large; 12.5 s: in the hole; 36 .. 40 s: still (less than 2 m from 31 s); 60 s: 4 s after 56 s
        assert_eq!(ts, vec![0.0, 5.0, 11.0, 16.0, 21.0, 26.0, 31.0, 41.0, 46.0, 51.0, 56.0]);
        assert!(used.iter().all(|&(q, x)| (x - pos(fx[q].t)).norm() < 1e-9));
        // a fix between two lines: interpolated; the stretch's own lines only
        let fx2 = vec![Fix { t: 20.05, e: 0.0, n: 0.0, sd: 1.0 }, Fix { t: 59.0, e: 0.0, n: 0.0, sd: 1.0 }];
        let u2 = pick_fixes(&fx2, &t, &p, at(10.0), at(50.0), 9.5, 5.0, 2.0);
        assert_eq!(u2.len(), 1);
        assert!((u2[0].1 - V3d::new(20.05, 0.0, 0.0)).norm() < 1e-9);
        // the file
        let g = read_gps("# t e n sd\n2 10 20 3\n1 11 21 4.5\n").unwrap();
        assert!(g.len() == 2 && g[0].t == 1.0 && g[0].sd == 4.5 && g[1].n == 20.0);
        assert!(read_gps("1 2 3\n").is_err() && read_gps("1 2 3 0\n").is_err());
    }

    /// positions along a curve of about 100 m (relative to the junction at the origin)
    fn curve(n: usize) -> Vec<V2d> {
        (0..n).map(|i| {
            let s = i as f64 / (n - 1) as f64;
            V2d::new(-80.0 * s + 5.0 * (3.0 * s).sin(), 30.0 * s * s - 4.0 * s)
        }).collect()
    }

    /// the alignment: exact fixes give the rotation and the translation; its covariance against a Monte Carlo of white
    /// fixes of the stated standard deviation (inflation 1); an outlier taken down by the Huber weight
    #[test]
    fn bridge_gps_align() {
        let a = curve(30);
        let (psi, u) = (0.7f64, V2d::new(12.0, -5.0));
        let sig: Vec<f64> = (0..30).map(|i| 2.0 + 0.1 * (i % 7) as f64).collect();
        let g: Vec<V2d> = a.iter().map(|x| rz2(psi) * x + u).collect();
        let al = align(&a, &g, &sig).unwrap();
        assert!((al.psi - psi).abs() < 1e-12 && (al.u - u).norm() < 1e-10 && al.nhub == 0 && al.rms < 1e-10, "{:?}", al);
        // Monte Carlo
        let mut rng = crate::rng::Rng::new(11);
        let trials = 2000;
        let mut xs: Vec<V3d> = Vec::with_capacity(trials);
        for _ in 0..trials {
            let gn: Vec<V2d> = g.iter().zip(&sig).map(|(x, s)| x + V2d::new(f64::from(rng.n()), f64::from(rng.n())) * *s).collect();
            let b = align(&a, &gn, &sig).unwrap();
            xs.push(V3d::new(wrap(b.psi - psi), b.u.x - u.x, b.u.y - u.y));
        }
        let mean = xs.iter().fold(V3d::zeros(), |s, x| s + x) / trials as f64;
        let cov = xs.iter().fold(M3d::zeros(), |s, x| s + (x - mean) * (x - mean).transpose()) / (trials - 1) as f64;
        let sd_c: Vec<f64> = (0..3).map(|i| al.c[(i, i)].sqrt()).collect();
        let sd_m: Vec<f64> = (0..3).map(|i| cov[(i, i)].sqrt()).collect();
        let cr = |c: &M3d, i: usize, j: usize| c[(i, j)] / (c[(i, i)] * c[(j, j)]).sqrt();
        eprintln!("alignment: sd (psi deg, u_x, u_y) stated {:.4} {:.4} {:.4}, Monte Carlo {:.4} {:.4} {:.4}; correlations stated {:.3} {:.3} {:.3}, Monte Carlo {:.3} {:.3} {:.3}; mean {:?}", sd_c[0].to_degrees(), sd_c[1], sd_c[2], sd_m[0].to_degrees(), sd_m[1], sd_m[2], cr(&al.c, 0, 1), cr(&al.c, 0, 2), cr(&al.c, 1, 2), cr(&cov, 0, 1), cr(&cov, 0, 2), cr(&cov, 1, 2), mean.as_slice());
        // 2000 trials: the sample sd within about 1.6 % (1 sigma); the Huber weights cost a little efficiency
        for i in 0..3 {
            assert!((sd_m[i] / sd_c[i] - 1.0).abs() < 0.08, "sd {}: {} {}", i, sd_m[i], sd_c[i]);
            assert!(mean[i].abs() < 4.0 * sd_c[i] / (trials as f64).sqrt(), "mean {}: {}", i, mean[i]);
        }
        for (i, j) in [(0, 1), (0, 2), (1, 2)] {
            assert!((cr(&cov, i, j) - cr(&al.c, i, j)).abs() < 0.06, "correlation {} {}", i, j);
        }
        // an outlier of 50 standard deviations
        let mut go = g.clone();
        go[13] += V2d::new(100.0, -60.0);
        let b = align(&a, &go, &sig).unwrap();
        eprintln!("alignment with an outlier: psi off {:.2e} rad, u off {:.3} m, down-weighted {}", b.psi - psi, (b.u - u).norm(), b.nhub);
        assert!(b.nhub == 1 && (b.u - u).norm() < 0.3 * sig[13] && (b.psi - psi).abs() < 3.0 * sd_c[0]);
    }

    /// The relative prior on synthetic segments with a known placement: segment B's own world is turned by theta (and
    /// moved) against A's world, the fixes' frame by gamma against A's world. Then d is c - b in A's world and dpsi is
    /// theta, the placement yaw of the bridge (`placement_yaw` / `restart::best_yaw` of the attitude at c in A's world
    /// against B's world). Its Jacobians against central differences.
    #[test]
    fn bridge_gps_relative() {
        let (theta, tr) = (-0.8f64, V2d::new(30.0, -12.0));
        let (gamma, o) = (2.5f64, V2d::new(1000.0, -400.0));
        // side A: a curve ending at b (A's world); side B: a curve starting at c, its positions in B's world
        let pb = V2d::new(5.0, 7.0);
        let pc = V2d::new(60.0, -20.0);
        let sa: Vec<V2d> = curve(25).iter().map(|x| pb + x).collect();
        let sb_a: Vec<V2d> = curve(25).iter().map(|x| pc - rz2(1.0) * x).collect();
        // B's world: p_A = Rz(theta) p_B + tr
        let sb: Vec<V2d> = sb_a.iter().map(|x| rz2(-theta) * (x - tr)).collect();
        let pc_b = rz2(-theta) * (pc - tr);
        let gf = |x: &V2d| rz2(gamma) * x + o;
        let sig = vec![3.0; 25];
        let a = align(&sa.iter().map(|x| x - pb).collect::<Vec<_>>(), &sa.iter().map(gf).collect::<Vec<_>>(), &sig).unwrap();
        let b = align(&sb.iter().map(|x| x - pc_b).collect::<Vec<_>>(), &sb_a.iter().map(gf).collect::<Vec<_>>(), &sig).unwrap();
        let (z, s, ja, jb) = relative(&a, &b);
        eprintln!("relative prior: {:?} (want {:?} {})", z.as_slice(), (pc - pb).as_slice(), theta);
        assert!((z.xy() - (pc - pb)).norm() < 1e-9 && (z.z - theta).abs() < 1e-12);
        // the bridge's convention: an attitude at c in B's world, the same in A's world; the placement yaw is theta
        let rcb = exp_r(&V3::new(0.1, -0.05, 2.0));
        let rca = crate::restart::rot_z(theta as Real) * rcb;
        assert!((placement_yaw(&m3d(&rca), &m3d(&rcb)) - theta).abs() < crate::prec!(1e-12, 1e-6));
        assert!((f64::from(best_yaw(&rca, &rcb).0) - theta).abs() < crate::prec!(1e-12, 1e-6));
        // the covariance is J_A C_A J_A' + J_B C_B J_B'
        assert!((s - (ja * a.c * ja.transpose() + jb * b.c * jb.transpose())).norm() < 1e-12 * s.norm());
        // Jacobians: z as a function of (psi, u_x, u_y) of A, of B
        let h = 1e-6;
        let mut worst: f64 = 0.0;
        for side in 0..2 {
            for i in 0..3 {
                let mv = |e: f64| {
                    let (mut a2, mut b2) = (a, b);
                    let t = if side == 0 { &mut a2 } else { &mut b2 };
                    if i == 0 {
                        t.psi += e;
                    } else {
                        t.u[i - 1] += e;
                    }
                    relative(&a2, &b2).0
                };
                let num = (mv(h) - mv(-h)) / (2.0 * h);
                let an = if side == 0 { ja.column(i).into_owned() } else { jb.column(i).into_owned() };
                worst = worst.max((num - an).norm() / an.norm().max(1.0));
            }
        }
        eprintln!("relative prior: Jacobians against central differences, largest relative difference {:e}", worst);
        assert!(worst < 1e-7, "{}", worst);
    }

    /// (f) the extended terminal pass (11 end conditions, the gyroscope-bias rows noisy and a prior on the gyroscope
    /// bias at b off its value, the barometric row, the fixes' three rows with a dense R) equals the conditional mean of
    /// the same linear-Gaussian problem by dense algebra (x_0 now uncertain in its gyroscope bias); the rows of the
    /// fixes against central differences of h
    #[test]
    fn bridge_pass_g_against_dense() {
        let n = 6;
        let (imu0, stamp) = synth(n);
        let imu: Vec<Vec<Imu>> = imu0.iter().map(|f| f.iter().step_by(10).map(|m| Imu { dt: 1e-2, ..*m }).collect()).collect();
        let mut w = win(5e-3, 2e-3, true);
        let tr = truth(&w, &imu, n);
        let xc = Yaw::new(0.3, V3::new(1.0, 2.0, 3.0)).apply(&boxplus(&tr[n], &[0.0, 0.0, 0.0, 0.01, -0.02, 0.005, 0.05, -0.02, 0.03, 1e-3, 2e-3, -1e-3, 1e-4, -2e-4, 3e-4]));
        let iv = intervals(&mut w, &imu, &nodes(&stamp, n), &CalVals::default(), &CalVals::default(), CalMode::Off).unwrap();
        let z = ends_of(&xc);
        let mut rng = crate::rng::Rng::new(7);
        let dp = v3d(&(tr[n].p - tr[0].p));
        let sg = M3d::new(0.04, 0.01, 0.002, 0.01, 0.09, -0.003, 0.002, -0.003, 4e-4);
        let gc = GpsCond { z: V3d::new(dp.x + 0.3, dp.y - 0.2, -0.3 + 0.02), s: sg, rc: rot_d(&xc.r) };
        let bar = Baro { dz: dp.z + 0.7, var: 0.3 };
        let all = Extra { baro: Some(bar), gps: Some(gc), bgsd: 3e-4, ..Default::default() };
        // (BRGENDV) the ends as estimates: both ends with everything else; b's velocity and c's tilt alone
        let ends = EndSd { speed: [0.3, 0.15], tilt: [3e-3, 2e-3], vel: [0.2, 0.1], ba: [0.01, 0.02], bg: [6e-4, 1e-4] };
        let some = EndSd { speed: [0.2, 0.0], tilt: [0.0, 2e-3], vel: [0.0; 2], ba: [0.0; 2], bg: [0.0; 2] };
        // (BRGENDBG) the gyroscope biases of the two ends alone, each with its own sd
        let gyro = EndSd { bg: [3e-4, 5e-4], ..Default::default() };
        for (perturbed, ex) in [
            (false, all),
            (true, all),
            (true, Extra { baro: None, gps: Some(gc), bgsd: 0.0, ..Default::default() }),
            (true, Extra { baro: None, gps: None, bgsd: 2e-3, ..Default::default() }),
            (false, Extra { end: ends, ..all }),
            (true, Extra { end: ends, ..all }),
            (true, Extra { end: some, ..Default::default() }),
            (true, Extra { end: gyro, ..Default::default() }),
        ] {
            let mut xh = forward(&w, &tr[0], &iv);
            if perturbed {
                for x in xh.iter_mut().skip(1) {
                    let d: [Real; 15] = std::array::from_fn(|i| rng.n() * if i < 3 { 0.05 } else if i < 6 { 0.01 } else if i < 9 { 0.02 } else { 1e-3 });
                    *x = boxplus(x, &d);
                }
                if ex.bgsd.max(ex.end.bg[0]) > 0.0 {
                    // the current gyroscope bias at b off b's value (the prior's mean)
                    xh[0].bg += V3::new(2e-4, -1e-4, 3e-4);
                }
                // the same for the parts of b's state that are estimates (the tilt: about a horizontal axis)
                if ex.end.tilt[0] > 0.0 {
                    let th = rot_d(&xh[0].r).transpose() * V3d::new(2e-3, -1e-3, 0.0);
                    let mut d = [0.0 as Real; 15];
                    for a in 0..3 {
                        d[3 + a] = th[a] as Real;
                    }
                    xh[0] = boxplus(&xh[0], &d);
                }
                if ex.end.vel[0] > 0.0 || (ex.end.speed[0] > 0.0 && v3d(&tr[0].v).norm() > 1e-9) {
                    xh[0].v += V3::new(0.05, -0.1, 0.02);
                }
                if ex.end.ba[0] > 0.0 {
                    xh[0].ba += V3::new(3e-3, 1e-3, -2e-3);
                }
            }
            let ps = pass_g(&w, &tr[0], &xh, &iv, &z, &ex).unwrap();
            let (mut phi, mut q, mut dd) = (Vec::new(), Vec::new(), Vec::new());
            for k in 0..n {
                let mut c = M15::zeros();
                let f = predict(&w.g, &xh[k], &iv[k].imu, w.sa, w.sg, Some(&mut c));
                phi.push(d15(&transition(&w.g, &xh[k], &iv[k].imu, None)));
                q.push(d15(&c));
                dd.push(boxminus_d(&xh[k + 1], &f));
            }
            // x_0 .. x_n from nu = (e_0, w_0 .. w_{n-1}), e_0 ~ N(m_0, P_0), w_k ~ N(0, Q_k): x_{k+1} = Phi_k x_k + w_k - d_k
            let nn = 15 * (n + 1);
            let mut t = nalgebra::DMatrix::<f64>::zeros(nn, nn);
            for i in 0..=n {
                let mut acc = M15d::identity();
                for j in (0..=i).rev() {
                    t.view_mut((15 * i, 15 * j), (15, 15)).copy_from(&acc);
                    if j > 0 {
                        acc *= phi[j - 1];
                    }
                }
            }
            let mut qb = nalgebra::DMatrix::<f64>::zeros(nn, nn);
            let mut mnu = nalgebra::DVector::<f64>::zeros(nn);
            // the prior at b: `prior_b`; its parts checked here against what they are meant to be
            let (m0, p0) = prior_b(&tr[0], &xh[0], &ex);
            let rb = rot_d(&tr[0].r);
            let up = rb.transpose() * V3d::new(0.0, 0.0, 1.0);
            let pt = p0.fixed_view::<3, 3>(3, 3).into_owned();
            assert!((pt.trace() - 2.0 * ex.end.tilt[0].powi(2)).abs() < 1e-18 && (pt * up).norm() < 1e-18, "tilt prior {}", pt);
            // (the gyroscope bias: the larger of bgsd and the end's own)
            let (sgb, sgc) = (ex.bgsd.max(ex.end.bg[0]), ex.bgsd.max(ex.end.bg[1]));
            for (i, sd) in [(9, ex.end.ba[0]), (12, sgb)] {
                assert!((p0.fixed_view::<3, 3>(i, i).into_owned() - M3d::identity() * sd * sd).amax() == 0.0);
                assert!(sd > 0.0 || m0.fixed_rows::<3>(i).norm() == 0.0);
            }
            // the velocity: vel^2 in every direction and speed^2 more along the velocity of b
            let pv = p0.fixed_view::<3, 3>(6, 6).into_owned();
            // (a velocity of zero has no direction: no speed part)
            let vb0 = v3d(&tr[0].v);
            let (va, sp) = (ex.end.vel[0], if vb0.norm() > 1e-9 { ex.end.speed[0] } else { 0.0 });
            if vb0.norm() > 1e-9 {
                let vh = vb0.normalize();
                assert!(((vh.transpose() * pv * vh)[(0, 0)] - (va * va + sp * sp)).abs() < 1e-15, "velocity prior {}", pv);
            }
            assert!((pv.trace() - (3.0 * va * va + sp * sp)).abs() < 1e-15, "velocity prior {}", pv);
            assert!(va > 0.0 || ex.end.speed[0] > 0.0 || m0.fixed_rows::<3>(6).norm() == 0.0);
            assert!(p0.fixed_view::<3, 3>(0, 0).amax() == 0.0 && m0.fixed_rows::<3>(0).norm() == 0.0);
            if sgb > 0.0 {
                assert!((m0.fixed_rows::<3>(12) - (v3d(&tr[0].bg) - v3d(&xh[0].bg))).norm() == 0.0);
            }
            qb.view_mut((0, 0), (15, 15)).copy_from(&p0);
            mnu.rows_mut(0, 15).copy_from(&m0);
            for k in 0..n {
                qb.view_mut((15 * (k + 1), 15 * (k + 1)), (15, 15)).copy_from(&q[k]);
                mnu.rows_mut(15 * (k + 1), 15).copy_from(&(-dd[k]));
            }
            let mu = &t * &mnu;
            let sig = &t * &qb * t.transpose();
            let (h, r0, rr) = terminal_rows(&xh, &z, &ex);
            let nm = h.nrows();
            assert_eq!(nm, 11 + ex.baro.is_some() as usize + 3 * ex.gps.is_some() as usize);
            let mut am = nalgebra::DMatrix::<f64>::zeros(nm, nn);
            am.view_mut((0, 15 * n), (nm, 15)).copy_from(&h);
            let s = &am * &sig * am.transpose() + &rr;
            let innov = &r0 - &am * &mu;
            let ex_mean = &mu + &sig * am.transpose() * s.clone().lu().solve(&innov).unwrap();
            let (mut worst, mut scale) = (0.0f64, 0.0f64);
            for k in 0..=n {
                let a = ex_mean.rows(15 * k, 15);
                worst = worst.max((a - ps.delta[k]).norm());
                scale = scale.max(a.norm());
            }
            let chi2 = innov.dot(&s.clone().lu().solve(&innov).unwrap());
            let k = 15 * n;
            let sn = sig.view((k, k), (15, 15)).into_owned();
            let an = am.columns(k, 15).into_owned();
            let post = &sn - &sn * an.transpose() * s.clone().lu().solve(&(&an * &sn)).unwrap();
            let dpost = (0..15).flat_map(|i| (0..15).map(move |j| (i, j))).map(|(i, j)| (post[(i, j)] - ps.pplus[(i, j)]).abs()).fold(0.0, f64::max);
            eprintln!("extended pass against dense (perturbed {}, barometer {}, fixes {}, bgsd {}): largest difference {:e} of corrections up to {:e} (delta_0 {:e}); chi2 {} against {}; posterior {:e}", perturbed, ex.baro.is_some(), ex.gps.is_some(), ex.bgsd, worst, scale, ps.delta[0].norm(), ps.chi2, chi2, dpost);
            assert!(worst < crate::prec!(1e-9, 1e-3) * scale.max(1.0), "{} {}", worst, scale);
            assert!((chi2 - ps.chi2).abs() < crate::prec!(1e-8, 1e-2) * chi2.max(1.0));
            assert!(dpost < crate::prec!(1e-9, 1e-4) * post.amax().max(1.0), "{}", dpost);
            // of b's state only the parts that are estimates move (without BRGENDV: the gyroscope bias alone)
            for (i, sd) in [(0, 0.0), (3, ex.end.tilt[0]), (6, va.max(sp)), (9, ex.end.ba[0]), (12, sgb)] {
                assert_eq!(ps.delta[0].rows(i, 3).norm() > 0.0, sd > 0.0, "rows {}", i);
            }
            // the rows at c that are estimates: R's diagonal
            for (a, sd) in [(3, ex.end.tilt[1]), (4, ex.end.tilt[1]), (5, ex.end.ba[1]), (7, ex.end.ba[1]), (8, sgc), (10, sgc)] {
                assert!(rr[(a, a)] == sd * sd);
            }
            let rv = rr.view((0, 0), (3, 3)).into_owned();
            let spc = if z.vb.norm() > 1e-9 { ex.end.speed[1] } else { 0.0 };
            assert!((rv.trace() - (3.0 * ex.end.vel[1].powi(2) + spc * spc)).abs() < 1e-15, "velocity rows {}", rv);
        }
        // (BRGBAROV) the reference of a fast end: the barometer's offset from the segment's height over its slow lines
        {
            // the barometer: height 100 + 0.5 t in the open air; in the cabin (t > 60) 2 m lower
            let alt = |t: f64| 100.0 + 0.5 * t - if t > 60.0 { 2.0 } else { 0.0 };
            let tab: Vec<(f64, f64)> = (0..10000).map(|i| 0.01 * i as f64).map(|t| (t, 101325.0 * (1.0 - alt(t) / 44330.0).powf(1.0 / 0.1903))).collect();
            // the segment's lines: z = 7 + 0.5 t (its own world), slow up to t = 60, fast after
            let lines: Vec<(f64, f64, f64)> = (0..=800).map(|i| 0.1 * i as f64).map(|t| (t, 7.0 + 0.5 * t, if t > 60.0 { 8.0 } else { 1.0 })).collect();
            let (te, ze) = (80.0, 7.0 + 0.5 * 80.0);
            let (h, nl, reach, carry) = baro_ref(&tab, 0.5, &mut lines.iter().rev().copied(), te, ze, 2.5, 300, 100, 300.0);
            // the true open-air height at the end: 140; the end's own samples would say 138
            assert!((h.unwrap() - 140.0).abs() < 1e-2 && nl == 300 && (reach - 49.9).abs() < 1e-9, "{:?} {} {}", h, nl, reach);
            // the slow lines used: t = 30.1 .. 60, median z at t = 45.05; the end at t = 80: 17.475 m carried
            assert!((carry - 0.5 * (80.0 - 45.05)).abs() < 1e-9, "{}", carry);
            let own = baro_height(&tab, te, 0.5).0;
            assert!((own.unwrap() - 138.0).abs() < 1e-2);
            // too few slow lines within the look: no height
            let (h0, nl, _, _) = baro_ref(&tab, 0.5, &mut lines.iter().rev().copied(), te, ze, 2.5, 300, 100, 25.05);
            assert!(h0.is_none() && nl == 51, "{:?} {}", h0, nl);
            // (`baro_fast`) the tighter of the two: the reference while its carried height's sd is below the cabin's
            assert!(baro_fast(own, h, carry, 1.5, 0.05) == (h, (0.05 * carry) * (0.05 * carry), true));
            assert!(baro_fast(own, h, carry, 1.5, 0.1) == (own, 2.25, false));
            let (hh, vv, isref) = baro_fast(own, h, 14.0, 1.5, 0.1);
            assert!(hh == h && isref && (vv - 1.96).abs() < 1e-12);
            // no reference: the own samples with the cabin's sd; BRGBAROCAB = 0: the own samples never
            assert!(baro_fast(own, None, 0.0, 1.5, 0.1) == (own, 2.25, false) && baro_fast(None, h, carry, 1.5, 0.1).2);
            assert!(baro_fast(own, None, 0.0, 0.0, 0.1) == (None, 0.0, false) && baro_fast(own, h, carry, 0.0, 0.0) == (h, 0.0, true));
            assert!(baro_fast(None, None, 0.0, 1.5, 0.1).0.is_none());
        }
        // (BRGENDV) the ends' standard deviations from their speeds
        {
            let v = VehOpts { end_v: 2.5, end_tilt: 0.5, end_vabs: 0.3, end_vrel: 0.05, end_ba: 0.02, end_bg: 3e-4, ..VehOpts::default() };
            let e = v.end_sd([8.0, 1.0]);
            assert!(e.any() && e.est(0) && !e.est(1) && e.tilt == [0.5f64.to_radians(), 0.0] && e.speed == [0.4, 0.0] && e.vel == [0.3, 0.0] && e.ba == [0.02, 0.0] && e.bg == [3e-4, 0.0]);
            // by default the speed alone
            let e = VehOpts { end_v: 2.5, ..VehOpts::default() }.end_sd([8.0, 1.0]);
            assert!(e == EndSd { speed: [0.4, 0.0], ..EndSd::default() } && VehOpts::default().end_nis == CHI2_11);
            assert!(!VehOpts::default().end_sd([8.0, 9.0]).any() && !v.end_sd([2.5, 0.0]).any());
        }
        // the fixes' rows: H against central differences of h (r = z - h) at an x_N moved in position and turned about
        // the vertical against c (no tilt between them, as the gravity conditions make it at convergence: there the
        // heading projection is the yaw's exact derivative; with a tilt it is a first-order approximation)
        let mut xh = forward(&w, &tr[0], &iv);
        xh[n].p += V3::new(0.3, -0.2, 0.1);
        xh[n].r = crate::restart::rot_z(0.7) * xc.r;
        let ex = Extra { baro: None, gps: Some(gc), bgsd: 0.0, ..Default::default() };
        let (h, _, _) = terminal_rows(&xh, &z, &ex);
        let e = crate::prec!(1e-6, 1e-3);
        let mut worst: f64 = 0.0;
        for i in 0..6 {
            let rr = |s: f64| {
                let mut x = xh.clone();
                let mut d = [0.0 as Real; 15];
                d[i] = (s * e) as Real;
                x[n] = boxplus(&x[n], &d);
                terminal_rows(&x, &z, &ex).1
            };
            let num = -(rr(1.0) - rr(-1.0)) / (2.0 * e);
            for r in 11..14 {
                worst = worst.max((num[r] - h[(r, i)]).abs());
            }
        }
        eprintln!("the fixes' rows against central differences: largest difference {:e}", worst);
        assert!(worst < crate::prec!(1e-6, 2e-2), "{}", worst);
    }

    /// (g) the fixes' rows on noise-free samples: consistent values move nothing; an offset moves the placement (x, y,
    /// yaw) by the gain P (P + S)^-1 times the offset (first order) and leaves the 11 end conditions exact; BRGBGSD with
    /// the prior: a wider heading posterior, nothing moved on consistent ends, and a very small value gives the solve
    /// with the prior alone
    #[test]
    fn bridge_gps_condition() {
        let n = 200;
        let (imu, stamp) = synth(n);
        let mut w = win(7.8e-4, 1.7e-4, true);
        let tr = truth(&w, &imu, n);
        let psi0 = 0.4 as Real;
        let xc = Yaw::new(psi0, V3::new(-7.0, 3.0, 2.5)).apply(&tr[n]);
        let iv = intervals(&mut w, &imu, &nodes(&stamp, n), &CalVals::default(), &CalVals::default(), CalMode::Off).unwrap();
        let tol = crate::prec!(1e-7, 1e-3);
        let sol0 = solve(&w, &tr[0], &xc, &iv, 20, 20, tol).unwrap();
        let worst = |a: &Sol, b: &Sol| (0..=n).map(|k| f64::from(boxminus(&a.x[k], &b.x[k]).norm())).fold(0.0, f64::max);
        let rc = rot_d(&xc.r);
        let yaw = |s: &Sol| placement_yaw(&rot_d(&s.x[n].r), &rc);
        let dp = v3d(&(tr[n].p - tr[0].p));
        // the placement yaw of the truth: minus the world's turn
        let want_yaw = wrap(-f64::from(psi0));
        assert!((yaw(&sol0) - want_yaw).abs() < crate::prec!(1e-9, 1e-4));
        // the placement's posterior over (x, y, yaw)
        let ix = [0usize, 1, 3];
        let p3 = M3d::from_fn(|i, j| sol0.cov4[(ix[i], ix[j])]);
        let sd3: Vec<f64> = (0..3).map(|i| p3[(i, i)].sqrt()).collect();
        // consistent, S = P (gain 1/2)
        let gc = |off: V3d| GpsCond { z: V3d::new(dp.x, dp.y, want_yaw) + off, s: p3, rc };
        let solc = solve_g(&w, &tr[0], &xc, &iv, 20, 20, tol, &Extra { gps: Some(gc(V3d::zeros())), ..Default::default() }).unwrap();
        let dc = worst(&solc, &sol0);
        // an offset of three standard deviations in each
        let off = V3d::new(3.0 * sd3[0], -3.0 * sd3[1], 3.0 * sd3[2]);
        let solo = solve_g(&w, &tr[0], &xc, &iv, 20, 20, tol, &Extra { gps: Some(gc(off)), ..Default::default() }).unwrap();
        let mv = V3d::new(f64::from(solo.x[n].p.x - sol0.x[n].p.x), f64::from(solo.x[n].p.y - sol0.x[n].p.y), wrap(yaw(&solo) - yaw(&sol0)));
        let want = p3 * (p3 + p3).try_inverse().unwrap() * off;
        let rel = (0..3).map(|i| (mv[i] - want[i]).abs() / sd3[i]).fold(0.0, f64::max);
        let mis = misfit(&solo.x[n], &ends_of(&xc));
        let post = M3d::from_fn(|i, j| solo.cov4[(ix[i], ix[j])]);
        eprintln!(
            "fixes' rows: sd x y yaw without {:.3e} {:.3e} {:.3e}; consistent: largest change {:e}; offset {:?}: moved {:?} against the gain's {:?} (largest difference {:.2e} sd), posterior sd {:.3e} {:.3e} {:.3e} (P/2: {:.3e}), end conditions {:?}, iterations {}",
            sd3[0], sd3[1], sd3[2], dc, off.as_slice(), mv.as_slice(), want.as_slice(), rel, post[(0, 0)].sqrt(), post[(1, 1)].sqrt(), post[(2, 2)].sqrt(), (p3[(0, 0)] / 2.0).sqrt(), mis, solo.iters
        );
        assert!(solc.converged && solo.converged);
        assert!(dc < crate::prec!(1e-8, 1e-3), "{}", dc);
        assert!(rel < crate::prec!(2e-2, 0.2), "{}", rel);
        assert!(mis[0] < crate::prec!(1e-9, 1e-4) && mis[1] < crate::prec!(1e-9, 1e-4) && mis[2] < crate::prec!(1e-12, 1e-5) && mis[3] < crate::prec!(1e-12, 1e-6), "end conditions {:?}", mis);
        assert!((post - p3 / 2.0).norm() < crate::prec!(1e-2, 5e-2) * p3.norm());
        // the gyroscope biases of the ends as estimates, in a final solve with the prior applied (where `run` uses them):
        // a wider heading posterior than with the prior alone, nothing moved on consistent ends, a very small value
        // gives the solve with the prior alone
        let pc = Some(gc(V3d::zeros()));
        let solb = solve_g(&w, &tr[0], &xc, &iv, 20, 20, tol, &Extra { gps: pc, bgsd: 4e-4, ..Default::default() }).unwrap();
        let sols = solve_g(&w, &tr[0], &xc, &iv, 20, 20, tol, &Extra { gps: pc, bgsd: 1e-12, ..Default::default() }).unwrap();
        let (db, ds) = (worst(&solb, &solc), worst(&sols, &solc));
        let dcov = (sols.cov4 - solc.cov4).abs().max() / solc.cov4.abs().max();
        eprintln!("BRGBGSD with the prior: heading sd {:.4e} -> {:.4e} rad (4e-4), largest change {:e}; 1e-12: largest change {:e}, covariance relative {:e}", solc.cov4[(3, 3)].sqrt(), solb.cov4[(3, 3)].sqrt(), db, ds, dcov);
        assert!(solb.cov4[(3, 3)] > 1.2 * solc.cov4[(3, 3)]);
        assert!(db < crate::prec!(1e-8, 1e-3) && ds < crate::prec!(1e-8, 1e-3), "{} {}", db, ds);
        assert!(dcov < crate::prec!(1e-6, 1e-2), "{}", dcov);
    }

    /// The fixes through `run`: two segments of noise-free samples of a walk on a circle, the second in a world turned
    /// and moved, fixes of the truth in a frame turned by gamma. No file: the gps columns `-` and no option in the `# made by` line;
    /// BRGGPSUSE=0: the trajectory of no file, the test made (consistent fixes: innovation zero); fixes of side B moved
    /// by o_B and turned by delta about c: the innovation is Rz(-gamma) o_B along / across the bridge's displacement and
    /// delta in heading, and with the prior applied the placement moves towards it (the sign of the convention).
    /// BRGBGSD: with the prior applied a wider heading posterior; with no file, the test only, or a `few` gap the
    /// output of the run without it.
    #[test]
    fn bridge_gps_run() {
        // a walk on a circle of 40 m at 1.2 m/s, level, the samples of its motion with the biases of x0 (10 Hz frames,
        // 100 samples each); the truth is their integration
        let n = 1800;
        let (rad, sp) = (40.0f64, 1.2f64);
        let om = sp / rad;
        let x00 = x0();
        let mut imu = vec![Vec::new()];
        let mut stamp = vec![100.0];
        for i in 1..=n {
            // the specific force in the body frame (x along the path, y to the centre): v^2 / r to the centre and
            // gravity's reaction; the rate about the vertical
            let a = V3::new(0.0, (sp * om) as Real, 9.806) + x00.ba;
            let v: Vec<Imu> = (0..100).map(|_| Imu { a, w: V3::new(0.0, 0.0, om as Real) + x00.bg, dt: 1e-3 }).collect();
            imu.push(v);
            stamp.push(100.0 + 0.1 * i as f64);
        }
        let w = win(7.8e-4, 1.7e-4, false);
        let mut tr = vec![Nav { p: V3::new(rad as Real, 0.0, 0.0), v: V3::new(0.0, sp as Real, 0.0), ba: x00.ba, bg: x00.bg, r: crate::restart::rot_z(std::f64::consts::FRAC_PI_2 as Real) }];
        for k in 1..=n {
            let y = predict(&w.g, &tr[k - 1], &imu[k], 0.0, 0.0, None);
            tr.push(y);
        }
        let line = |k: usize, x: &Nav| {
            let mut l = Line { t: stamp[k], p: V3d::zeros(), q: [1.0, 0.0, 0.0, 0.0], v: V3d::zeros(), ba: V3d::zeros(), bg: V3d::zeros(), nobs: 5, npts: 6, ngate: 0, total: stamp[k], text: None };
            l.set(x, &V3d::zeros());
            l.fmt()
        };
        // segment 0: frames 0 ..= 900 (t 100 .. 190); segment 1: frames 950 ..= 1800 (t 195 .. 280), its own world
        let yw = Yaw::new(0.9, V3::new(20.0, -5.0, 1.0));
        let mut txt = String::new();
        for k in 0..=900 {
            txt += &line(k, &tr[k]);
        }
        for k in 950..=n {
            txt += &line(k, &yw.apply(&tr[k]));
        }
        let dir = std::env::current_exe().unwrap().parent().unwrap().join(format!("srif_bridge_gps_{}", std::process::id()));
        std::fs::create_dir_all(&dir).unwrap();
        let tp = dir.join("traj.txt");
        std::fs::write(&tp, &txt).unwrap();
        std::fs::write(dir.join("traj.txt.seg"), "# seg ...\n0 0 100 900 190 0 0 0 0 - 901 0 0 lost 20 6 6 points\n1 950 195 1800 280 1 0 0 0 0 851 0 0 end - - - -\n").unwrap();
        let out = dir.join("joined.txt");
        // the fixes: every second, the truth in a frame turned by gamma and moved; side B's moved by ob and turned by
        // delta about c's
        let (gamma, org) = (0.4f64, V2d::new(1000.0, 2000.0));
        let gf = |k: usize| rz2(gamma) * v3d(&tr[k].p).xy() + org;
        let kc = 970;
        let gfix = |ob: V2d, delta: f64| -> String {
            (0..=180)
                .map(|s| {
                    let k = 10 * s;
                    let q = if stamp[k] >= 195.0 - 1e-9 { rz2(delta) * (gf(k) - gf(kc)) + gf(kc) + ob } else { gf(k) };
                    format!("{} {} {} 0.002\n", g(stamp[k], 12), q.x, q.y)
                })
                .collect()
        };
        let gp = dir.join("fixes.gps");
        let mut mk = || -> Result<Setup, i32> {
            let mut e = crate::brk::Brk::new(&crate::points::Data::default(), Config::from_env(), w.g);
            e.w.sa = w.sa;
            e.w.sg = w.sg;
            Ok(Setup { e, imu: imu.clone(), stamp: stamp.clone() })
        };
        let o = |file: bool, use_: bool| Opts {
            cdelay: 2.0,
            bback: 0.0,
            drop: "auto".into(),
            droplen: 120.0,
            droplead: 0.0,
            cal: CalMode::Off,
            caltab: None,
            smoothed: false,
            iter: 20,
            max_iter: 20,
            tol: crate::prec!(1e-4, 1e-3),
            seg: None,
            baro: None,
            baro_sd: 1.0,
            baro_win: 2.0,
            baro_use: true,
            baro_flag: 5.0,
            chi2max: 400.0,
            retry: vec![],
            gps: GpsOpts { file: if file { Some(gp.to_str().unwrap().to_string()) } else { None }, use_, ..GpsOpts::default() },
            bgsd: 0.0,
            veh: VehOpts::default(),
        };
        type Row = std::collections::HashMap<String, String>;
        // the one row of a .brg or .cond by the names of its last `# gap ` line
        let table = |b: &str| -> Row {
            let names: Vec<&str> = b.lines().rfind(|l| l.starts_with("# gap ")).unwrap()[2..].split_whitespace().collect();
            let rows: Vec<&str> = b.lines().filter(|l| !l.starts_with('#')).collect();
            assert_eq!(rows.len(), 1);
            let vals: Vec<&str> = rows[0].split_whitespace().collect();
            assert_eq!(names.len(), vals.len());
            names.iter().zip(&vals).map(|(a, b)| (a.to_string(), b.to_string())).collect()
        };
        let brgf = || std::fs::read_to_string(dir.join("joined.txt.brg")).unwrap();
        let brg = || table(&brgf());
        let cp = dir.join("joined.txt.cond");
        let cond = || table(&std::fs::read_to_string(&cp).unwrap());
        let at = |t: f64| -> Line {
            let s = std::fs::read_to_string(&out).unwrap();
            s.lines().map(|l| Line::parse(l).unwrap()).find(|l| (l.t - t).abs() < 1e-6).unwrap()
        };
        let num = |m: &Row, k: &str| m[k].parse::<f64>().unwrap();
        // the .cond's row against the run: its lines hold t_b and t_c, yaw_final is the .brg's yaw_deg
        let cond_lines = |c: &Row| {
            let s = std::fs::read_to_string(&out).unwrap();
            let ls: Vec<&str> = s.lines().collect();
            for (l, t, want) in [("line_b", "t_b", 190.0), ("line_c", "t_c", 197.0)] {
                let x = Line::parse(ls[c[l].parse::<usize>().unwrap()]).unwrap();
                assert!((x.t - num(c, t)).abs() < 1e-9 && (x.t - want).abs() < 1e-9, "{:?}", c);
            }
            assert!((num(c, "yaw_final").to_degrees() - num(&brg(), "yaw_deg")).abs() < 6e-5, "{:?}", c);
        };
        // the prior as the run makes it, from the input and the fixes file (the first bridge: no earlier turn)
        let prior = || -> (V3d, M3d) {
            let ls: Vec<Line> = std::fs::read_to_string(&tp).unwrap().lines().map(|l| Line::parse(l).unwrap()).collect();
            let ta: Vec<f64> = ls.iter().map(|l| l.t).collect();
            let pin: Vec<V3d> = ls.iter().map(|l| l.p).collect();
            let fx = read_gps(&std::fs::read_to_string(&gp).unwrap()).unwrap();
            let go = o(true, true).gps;
            let la = ta.partition_point(|&x| x < 100.0 + GPS_START - 1e-6);
            let sa = gps_side(&fx, &ta, &pin, nearest(&ta, 190.0), -1, la, &go);
            let sb = gps_side(&fx, &ta, &pin, nearest(&ta, 197.0), 1, ta.len() - 1, &go);
            let (z, s, _, _) = relative(&sa.al.unwrap(), &sb.al.unwrap());
            (z, s)
        };
        // the .cond's prior columns: those values to their 12 printed digits
        let cond_prior = |c: &Row| {
            let (z, s) = prior();
            let want = [z.x, z.y, z.z, s[(0, 0)], s[(0, 1)], s[(0, 2)], s[(1, 1)], s[(1, 2)], s[(2, 2)]];
            for (k, w) in ["d_x", "d_y", "dpsi", "s_xx", "s_xy", "s_xpsi", "s_yy", "s_ypsi", "s_psipsi"].iter().zip(want) {
                assert!((num(c, k) - w).abs() <= 1e-10 * w.abs(), "{} {} {}", k, c[*k], w);
            }
        };
        let mut p = |o: &Opts| run_with("unused", tp.to_str().unwrap(), out.to_str().unwrap(), o, &mut mk).unwrap();
        // no file
        p(&o(false, true));
        assert!(!cp.exists());
        let m0 = brg();
        let base = std::fs::read_to_string(&out).unwrap();
        let gcols = ["gps", "gps_na", "gps_nb", "gps_ext_a", "gps_ext_b", "gps_along", "gps_across", "gps_head", "gps_chi2", "gps_sd_along", "gps_sd_across", "gps_sd_head"];
        assert!(gcols.iter().all(|k| m0[*k] == "-"), "{:?}", m0);
        let made = || brgf().lines().find(|l| l.starts_with("# made by")).unwrap().to_string();
        assert!(!made().contains("BRGGPS") && !made().contains("BRGBGSD"), "{}", made());
        let pc0 = at(197.0).p;
        // consistent fixes, test only: the trajectory as without them
        std::fs::write(&gp, gfix(V2d::zeros(), 0.0)).unwrap();
        p(&o(true, false));
        let m = brg();
        eprintln!("fixes, consistent, test: {:?}", gcols.iter().map(|k| format!("{} {}", k, m[*k])).collect::<Vec<_>>());
        assert_eq!(std::fs::read_to_string(&out).unwrap(), base);
        assert!(m["gps"] == "test" && num(&m, "gps_na") >= 10.0 && num(&m, "gps_nb") >= 14.0 && made().contains("BRGGPSUSE=0"), "{:?}", m);
        let ti = crate::prec!(2e-3, 5e-2);
        assert!(num(&m, "gps_along").abs() < ti && num(&m, "gps_across").abs() < ti && num(&m, "gps_head").abs() < crate::prec!(1e-3, 1e-2), "{:?}", m);
        // consistent fixes applied: nothing moves
        p(&o(true, true));
        let mu = brg();
        assert_eq!(mu["gps"], "used");
        assert!((at(197.0).p - pc0).norm() < crate::prec!(1e-4, 1e-2));
        // BRGBGSD only where the prior is applied: there a wider heading posterior; with no file, with the test only
        // and on a `few` gap the output of the run without it (the rows of the .brg too; only `# made by` differs)
        let rows = || brgf().lines().filter(|l| !l.starts_with('#')).map(|l| l.to_string()).collect::<Vec<_>>();
        let with_bg = |mut x: Opts| {
            x.bgsd = 4e-4;
            x
        };
        // (fixes of sd 0.05 m here, so that the prior does not pin the heading by itself)
        std::fs::write(&gp, gfix(V2d::zeros(), 0.0).replace(" 0.002\n", " 0.05\n")).unwrap();
        p(&o(true, true));
        let mu = brg();
        p(&with_bg(o(true, true)));
        let mb = brg();
        std::fs::write(&gp, gfix(V2d::zeros(), 0.0)).unwrap();
        eprintln!("BRGBGSD with the prior applied: heading sd {} -> {} deg, made by: {}", mu["sd_psi_deg"], mb["sd_psi_deg"], made().contains("BRGBGSD=0.0004"));
        assert!(num(&mb, "sd_psi_deg") > 1.2 * num(&mu, "sd_psi_deg") && made().contains("BRGBGSD=0.0004"), "{:?}", mb);
        let mut few = o(true, true);
        few.gps.nmin = 100;
        for (x, what) in [(o(false, true), "no file"), (o(true, false), "test only"), (few, "few")] {
            let mut x = x;
            let _ = std::fs::remove_file(&cp);
            p(&x);
            assert_eq!(cp.exists(), x.gps.file.is_some(), "{}", what);
            let (t0, r0) = (std::fs::read_to_string(&out).unwrap(), rows());
            x.bgsd = 4e-4;
            p(&x);
            assert_eq!(std::fs::read_to_string(&out).unwrap(), t0, "{}", what);
            assert_eq!(rows(), r0, "{}", what);
            assert_eq!(t0, base, "{}", what);
            eprintln!("BRGBGSD, {}: the output of the run without it (gps {})", what, brg()["gps"]);
        }
        // side B's fixes moved and turned
        let (ob, delta) = (V2d::new(3.0, -2.0), 2f64.to_radians());
        std::fs::write(&gp, gfix(ob, delta)).unwrap();
        p(&o(true, false));
        let m = brg();
        let d0 = (v3d(&tr[kc].p) - v3d(&tr[900].p)).xy().normalize();
        let e = rz2(-gamma) * ob;
        let want = [d0.dot(&e), d0.x * e.y - d0.y * e.x, delta.to_degrees()];
        eprintln!("fixes of side B moved and turned: innovation {} {} {} against {:?}; chi2 {}, flag {}", m["gps_along"], m["gps_across"], m["gps_head"], want, m["gps_chi2"], m["flag"]);
        assert!((num(&m, "gps_along") - want[0]).abs() < ti && (num(&m, "gps_across") - want[1]).abs() < ti && (num(&m, "gps_head") - want[2]).abs() < crate::prec!(1e-3, 1e-2), "{:?}", m);
        assert!(m["flag"].contains("gps"));
        assert_eq!(std::fs::read_to_string(&out).unwrap(), base);
        // the .cond of this run: the prior (test only) as made, and as the truth gives it: the displacement b -> c of
        // the truth plus side B's shift taken into the world of b, the yaw of segment 1's world back to b's plus the turn;
        // its covariance as the .brg's prior sd along, across the displacement and in heading
        let c = cond();
        eprintln!(".cond, fixes of side B moved and turned (test): {:?}", c);
        assert!(c["gps"] == "test" && c["baro"] == "-" && c["baro_dz"] == "-" && c["baro_sd"] == "-", "{:?}", c);
        cond_prior(&c);
        cond_lines(&c);
        let dt = (v3d(&tr[kc].p) - v3d(&tr[900].p)).xy() + e;
        assert!((num(&c, "d_x") - dt.x).abs() < ti && (num(&c, "d_y") - dt.y).abs() < ti, "{:?} {:?}", c, dt);
        assert!((num(&c, "dpsi") - wrap(delta - 0.9)).abs() < crate::prec!(2e-5, 2e-4), "{:?}", c);
        let s = M2d::new(num(&c, "s_xx"), num(&c, "s_xy"), num(&c, "s_xy"), num(&c, "s_yy"));
        let tm = M2d::new(d0.x, d0.y, -d0.y, d0.x);
        let s2 = tm * s * tm.transpose();
        assert!((s2[(0, 0)].sqrt() - num(&m, "gps_sd_along")).abs() < 6e-4 && (s2[(1, 1)].sqrt() - num(&m, "gps_sd_across")).abs() < 6e-4, "{:?}", s2);
        assert!((num(&c, "s_psipsi").sqrt().to_degrees() - num(&m, "gps_sd_head")).abs() < 6e-5, "{:?}", c);
        // applied (linear regime, small offsets): a shift of side B's fixes moves the position at c towards it, a turn
        // of them turns the placement towards it (the prior and the bridge are correlated through the heading, so each
        // moves the other a little too)
        let yaw0 = num(&m0, "yaw_deg");
        std::fs::write(&gp, gfix(ob * 0.1, 0.0)).unwrap();
        p(&o(true, true));
        let dpc = (at(197.0).p - pc0).xy();
        eprintln!("applied, side B shifted by {:?}: the position at c moved by {:?}", (ob * 0.1).as_slice(), dpc.as_slice());
        assert!(dpc.dot(&e) > 0.0 && dpc.norm() < 0.1 * e.norm(), "{:?}", dpc);
        let ds = 0.05f64.to_radians();
        std::fs::write(&gp, gfix(V2d::zeros(), ds)).unwrap();
        p(&o(true, true));
        let dyaw = num(&brg(), "yaw_deg") - yaw0;
        eprintln!("applied, side B turned by {} deg: the placement yaw moved by {} deg", ds.to_degrees(), dyaw);
        assert!(dyaw > 0.0 && (dyaw - ds.to_degrees()).abs() < ds.to_degrees(), "{}", dyaw);
        // with a barometer file (a step of 5 Pa between b and c) and the fixes, both applied; then the barometer alone
        let bf = dir.join("baro.txt");
        let bt: String = (0..=1800).map(|i| format!("{} {}\n", g(100.0 + 0.1 * i as f64, 12), if i < 930 { 101325.0 } else { 101320.0 })).collect();
        std::fs::write(&bf, bt).unwrap();
        std::fs::write(&gp, gfix(ob, delta)).unwrap();
        let mut x = o(true, true);
        x.baro = Some(bf.to_str().unwrap().to_string());
        p(&x);
        let c = cond();
        eprintln!(".cond, barometer and fixes applied: {:?}", c);
        let dzb = baro_alt(101320.0) - baro_alt(101325.0);
        assert!(c["baro"] == "used" && c["gps"] == "used" && (num(&c, "baro_dz") - dzb).abs() <= 1e-10 * dzb && num(&c, "baro_sd") == 1.0, "{:?}", c);
        cond_prior(&c);
        cond_lines(&c);
        x.gps.file = None;
        let _ = std::fs::remove_file(&cp);
        p(&x);
        let c = cond();
        eprintln!(".cond, the barometer alone: {:?}", c);
        assert!(c["baro"] == "used" && c["gps"] == "-" && (num(&c, "baro_dz") - dzb).abs() <= 1e-10 * dzb, "{:?}", c);
        assert!(["d_x", "d_y", "dpsi", "s_xx", "s_xy", "s_xpsi", "s_yy", "s_ypsi", "s_psipsi"].iter().all(|k| c[*k] == "-"), "{:?}", c);
        cond_lines(&c);
        for f in ["traj.txt", "traj.txt.seg", "joined.txt", "joined.txt.brg", "joined.txt.cond", "fixes.gps", "baro.txt"] {
            let _ = std::fs::remove_file(dir.join(f));
        }
        let _ = std::fs::remove_dir(&dir);
    }
}
