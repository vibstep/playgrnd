//! (PREINT=1) The RC pre-integrator as the filter's frame-to-frame inertial factor.
//!
//! `nav::predict` and `nav::transition` (and the transition of `calx::transition_cal`) call `predict` /
//! `transition` here when PREINT=1; with PREINT=0 (the default) nothing of this module runs and the crate computes
//! what `srif/core` computes.
//!
//! **What is integrated.** The filter hands every inertial factor the segments of its frame interval (`Imu`: a, w,
//! dt; the converter's or `CalX::slice`'s cuts at the sample and frame times, each with the linearly interpolated
//! signal at its middle, compensated with the IMU matrices when they are states). They are given to RC's
//! `compute_pre_integration` as "samples" stamped at the END of their segment, on a clock starting at the frame
//! interval's start: RC's zero-order hold over the interval ending at a sample then integrates each segment
//! with exactly its own value over exactly its own interval. So the time convention is the converter's (samples are
//! instantaneous values at stamp - factory offset, `report/exposure.md` 15), and what changes against `nav::predict`
//! is the integrator: a closed-form step for a constant rate and specific force over the segment (VI-BA's
//! `integrate`, series in theta) instead of the midpoint rule (rotation at the segment's middle for the specific
//! force), RC's composition and Jacobians, and its noise model (one variance per sample).
//! The ZOH-on-raw-samples convention of VI-BA is obtained with `PRESEG=zoh` (calx.rs: the segments then carry the
//! raw sample that ends them) and its time offsets with `PRETD` (ms, a shift of all sample times); see README.
//!
//! **The factor.** With dR, dv, dp the pre-integrated deltas (body frame of the first state, no gravity) at the
//! first state's biases: R1 = R0 dR, v1 = v0 + g T + R0 dv, p1 = p0 + v0 T + g T^2 / 2 + R0 dp, biases constant (plus
//! the deterministic drift of `Inertial`). Error coordinates as `nav`: (dp, dtheta, dv, dba, dbg), R <- R exp(dtheta);
//! RC's rotation errors are left perturbations, Exp(e) dR, so its rotation rows are mapped by dR'.
//! Noise: RC's 9 x 9 covariance of the deltas mapped to the second state, plus the bias walks on the bias
//! block (the cross terms of the walks with the motion over one interval are left out: 1e-6 rad against 5e-5 of the
//! gyro noise on 0.1 s).
//! **Earth's rotation** (EARTH*): the gyro reads R' earth_w more; it is taken as part of the gyro bias at the first
//! state's attitude (constant over the interval; the midpoint integrator takes it at each segment's start: the
//! difference is 7e-5 rad/s x the rotation in 0.1 s, 1e-6 rad), with its derivative by the attitude through the
//! bias columns; Coriolis -2 earth_c x v0 on v and p with the first state's velocity.
//! **f32**: the vendored code is f64; states and segments are converted at this boundary.
use super::defs::{Mat33, Mat99, Vec3};
use super::imu_types::{ImuCalibrationJacobianIndices, ImuCalibrationOptions, ImuMeasurement, ImuMeasurementModelParameters, ImuNoiseModelParameters};
use super::preintegration::motion_integral::RotVelPos;
use super::preintegration::pre_integration::{compute_pre_integration, integrate_measurements};
use crate::mat::*;
use crate::nav::{skew, Imu, Inertial, Nav};
use crate::Real;
use nalgebra::SMatrix;
use std::sync::OnceLock;

static ON: OnceLock<bool> = OnceLock::new();
/// PREINT > 0: the inertial factors use this module
pub fn on() -> bool {
    *ON.get_or_init(|| {
        let on = crate::config::env("PREINT", 0.0) > 0.0;
        if on {
            eprintln!("PREINT: inertial factors with the RC pre-integrator (src/pre)");
        }
        on
    })
}

fn v64(v: &V3) -> Vec3 {
    Vec3::new(v.x as f64, v.y as f64, v.z as f64)
}
fn vr(v: &Vec3) -> V3 {
    V3::new(v.x as Real, v.y as Real, v.z as Real)
}
fn m64(m: &M3) -> Mat33 {
    Mat33::from_fn(|i, j| m[(i, j)] as f64)
}
fn mr(m: &Mat33) -> M3 {
    M3::from_fn(|i, j| m[(i, j)] as Real)
}

/// the segments as RC samples (stamped at their end, ns from the interval start, a first sample 1 ms before
/// the start that RC needs as the "previous" one), the interval's end (ns) and length (s)
fn samples(imu: &[Imu]) -> (Vec<ImuMeasurement>, i64, f64) {
    let mut meas = Vec::with_capacity(imu.len() + 1);
    let first = &imu[0];
    meas.push(ImuMeasurement { timestamp_ns: -1_000_000, temperature_c: 0.0, accel_m_sec2: v64(&first.a), gyro_rad_sec: v64(&first.w) });
    let mut t = 0.0f64;
    let mut last = 0i64;
    for im in imu {
        t += im.dt;
        let ns = (t * 1e9).round() as i64;
        if ns <= last {
            continue;
        }
        last = ns;
        meas.push(ImuMeasurement { timestamp_ns: ns, temperature_c: 0.0, accel_m_sec2: v64(&im.a), gyro_rad_sec: v64(&im.w) });
    }
    (meas, last, t)
}

// ---- (CAL tokens gs g2 ao gn an) the further calibration fields of the port's measurement model as states.
// Values in RC's / VI-BA's parametrization and increment order (`compensate_jac::box_plus`):
//   gs  [0, 9)    gyro g-sensitivity G (3 x 3, column-major), rad/s per m/s^2: w -= G a_raw
//   g2  [9, 27)   gyro g^2-sensitivity (3 x 6, column-major) on (ax^2, ax ay, ax az, ay^2, ay az, az^2): w -= G2 sym(a)
//   ao  [27, 33)  accelerometer axes offsets (3 x 2, column-major), m: the y and z sensing axes' positions relative
//                 to the x axis' (the size effect: a += terms of ([w]x^2 + [dw/dt]x) offset)
//   gn  [33, 39)  gyro scale non-linearity, column k (3 per axis) = the coefficient of w^(k+2), up to 2 orders
//   an  [39, 45)  accelerometer scale non-linearity, likewise
// They act through the port's compensation of each sample (segment) and their Jacobians are the port's analytic
// calibration Jacobians of the pre-integrated deltas. The current values are held here (`set_ext`: the filter's
// calibration module writes them before every prediction); with none of the blocks on (`ext_mask` 0) nothing of
// this runs and the factor computes what it computed without them.
/// number of further calibration parameters
pub const NEXT: usize = 45;
/// (name, first index, number of parameters) of the blocks of the further fields
pub const EXT_BLOCKS: [(&str, usize, usize); 5] = [("gs", 0, 9), ("g2", 9, 18), ("ao", 27, 6), ("gn", 33, 6), ("an", 39, 6)];
static EXT: std::sync::RwLock<[f64; NEXT]> = std::sync::RwLock::new([0.0; NEXT]);
static EXT_MASK: std::sync::atomic::AtomicUsize = std::sync::atomic::AtomicUsize::new(0);
static EXT_ORDS: std::sync::atomic::AtomicUsize = std::sync::atomic::AtomicUsize::new(2);
/// the blocks that are states (bit b = EXT_BLOCKS[b]) and the number of non-linearity orders (1 or 2)
pub fn set_ext_mask(mask: usize, ords: usize) {
    EXT_MASK.store(mask, std::sync::atomic::Ordering::Relaxed);
    EXT_ORDS.store(ords.clamp(1, 2), std::sync::atomic::Ordering::Relaxed);
}
pub fn ext_mask() -> usize {
    EXT_MASK.load(std::sync::atomic::Ordering::Relaxed)
}
pub fn ext_ords() -> usize {
    EXT_ORDS.load(std::sync::atomic::Ordering::Relaxed)
}
/// the current values of the further fields
pub fn set_ext(v: &[Real]) {
    let mut e = EXT.write().unwrap();
    for (a, b) in e.iter_mut().zip(v) {
        *a = *b as f64;
    }
}
pub fn get_ext() -> [f64; NEXT] {
    *EXT.read().unwrap()
}
/// the model with the further fields at `e` (blocks of `mask`), and the estimation options of the port
fn ext_model(model: &mut ImuMeasurementModelParameters, e: &[f64; NEXT], mask: usize, ords: usize) -> ImuCalibrationOptions {
    use super::defs::{Mat32, Mat36};
    let on = |b: usize| mask & (1 << b) != 0;
    if on(0) {
        model.gyro_g_sensitivity_rad_sec_per_m_sec2 = Mat33::from_column_slice(&e[0..9]);
    }
    if on(1) {
        model.gyro_g2_sensitivity_rad_sec_per_m2_sec4 = Mat36::from_column_slice(&e[9..27]);
    }
    if on(2) {
        model.accel_axes_offset_m = Mat32::from_column_slice(&e[27..33]);
    }
    if on(3) || on(4) {
        model.ensure_non_linearity_orders(ords);
        for k in 0..ords {
            if on(3) {
                model.gyro_non_linearity.column_mut(k).copy_from(&Vec3::from_column_slice(&e[33 + 3 * k..36 + 3 * k]));
            }
            if on(4) {
                model.accel_non_linearity.column_mut(k).copy_from(&Vec3::from_column_slice(&e[39 + 3 * k..42 + 3 * k]));
            }
        }
    }
    let o = |b: usize| if on(b) { ords as u8 } else { 0 };
    ImuCalibrationOptions::with_options(true, true, false, false, false, false, on(0), on(1), on(2), o(3), o(4), false, false)
}

/// (simulation, SIMGS ...) the raw sample an IMU with the further fields `e` (all blocks, `ords` orders) gives for the
/// true rate `w`, specific force `a` and angular acceleration `wd`: the inverse of the port's compensation, by a fixed
/// point iteration (the fields are small)
pub fn distort(e: &[f64; NEXT], ords: usize, w: &Vec3, a: &Vec3, wd: &Vec3) -> (Vec3, Vec3) {
    use super::imu_types::SignalStatistics;
    let mut m = ImuMeasurementModelParameters::new();
    ext_model(&mut m, e, 31, ords);
    let (mut rw, mut ra) = (*w, *a);
    for _ in 0..8 {
        let (mut cw, mut ca) = (Vec3::zeros(), Vec3::zeros());
        m.get_compensated_imu_measurement(&SignalStatistics { average_signal: rw, rate: *wd }, &SignalStatistics { average_signal: ra, rate: Vec3::zeros() }, &mut cw, &mut ca);
        rw += w - cw;
        ra += a - ca;
    }
    (rw, ra)
}

/// the deltas, their bias Jacobians (9 x 3 by bg, by ba; RC's error coordinates) and covariance; with
/// further fields on, their Jacobians (9 x NEXT, zero for the blocks that are off)
struct Delta {
    rvp: RotVelPos,
    jbg: SMatrix<f64, 9, 3>,
    jba: SMatrix<f64, 9, 3>,
    cov: Mat99,
    jext: Option<Box<SMatrix<f64, 9, NEXT>>>,
}

/// the segment length that one variance per sample (RC's noise model) is taken at: sum(dt^2) / sum(dt), so that the
/// integrated noise is density^2 x T for the filter's unequal segments (cut at the sample and the frame times); the
/// longest segment, used before 2026-12-12, gave density^2 x sum(dt^2) / dt_max, about 5 % less on 0.1 s (found by
/// the VI-BA comparison of the two paths on R_11)
fn dt_noise(imu: &[Imu]) -> f64 {
    let (s1, s2) = imu.iter().fold((0.0f64, 0.0f64), |(a, b), x| (a + x.dt, b + x.dt * x.dt));
    if s1 > 0.0 { (s2 / s1).max(1e-6) } else { 1e-6 }
}
fn integrate(imu: &[Imu], ba: &Vec3, bg: &Vec3, sa: f64, sg: f64, jac: bool) -> Delta {
    let (meas, end, _t) = samples(imu);
    let mut model = ImuMeasurementModelParameters::new();
    model.gyro_bias_rad_sec = *bg;
    model.accel_bias_m_sec2 = *ba;
    let mask = ext_mask();
    if mask != 0 {
        return integrate_ext(&meas, end, imu, model, mask, sa, sg, jac);
    }
    if !jac {
        let rvp = integrate_measurements(&meas, &model, 0, end).unwrap_or_else(|e| panic!("PREINT: {} ({} samples, {} ns)", e, meas.len(), end));
        return Delta { rvp, jbg: SMatrix::zeros(), jba: SMatrix::zeros(), cov: Mat99::zeros(), jext: None };
    }
    let jind = ImuCalibrationJacobianIndices::from_options(&ImuCalibrationOptions::only_biases());
    let mut noise = ImuNoiseModelParameters::default();
    // one variance per sample: noise density^2 / the nominal segment length
    let dtn = dt_noise(imu);
    noise.gyro_sample_variance_rad2_sec2 = Vec3::repeat(sg * sg / dtn);
    noise.accel_sample_variance_m2_sec4 = Vec3::repeat(sa * sa / dtn);
    let p = compute_pre_integration(&jind, &meas, &model, &noise, 0, end).unwrap_or_else(|e| panic!("PREINT: {} ({} samples, {} ns)", e, meas.len(), end));
    let jbg = p.j.fixed_view::<9, 3>(0, jind.gyro_bias_idx() as usize).into_owned();
    let jba = p.j.fixed_view::<9, 3>(0, jind.accel_bias_idx() as usize).into_owned();
    Delta { rvp: p.rvp, jbg, jba, cov: p.rvp_cov, jext: None }
}

/// `integrate` with the further fields of `mask` at their current values
#[allow(clippy::too_many_arguments)]
fn integrate_ext(meas: &[ImuMeasurement], end: i64, imu: &[Imu], mut model: ImuMeasurementModelParameters, mask: usize, sa: f64, sg: f64, jac: bool) -> Delta {
    let e = get_ext();
    let ords = ext_ords();
    let opts = ext_model(&mut model, &e, mask, ords);
    let meas = meas.to_vec();
    if !jac {
        let rvp = integrate_measurements(&meas, &model, 0, end).unwrap_or_else(|er| panic!("PREINT: {} ({} samples, {} ns)", er, meas.len(), end));
        return Delta { rvp, jbg: SMatrix::zeros(), jba: SMatrix::zeros(), cov: Mat99::zeros(), jext: None };
    }
    let jind = ImuCalibrationJacobianIndices::from_options(&opts);
    let mut noise = ImuNoiseModelParameters::default();
    let dtn = dt_noise(imu);
    noise.gyro_sample_variance_rad2_sec2 = Vec3::repeat(sg * sg / dtn);
    noise.accel_sample_variance_m2_sec4 = Vec3::repeat(sa * sa / dtn);
    let p = compute_pre_integration(&jind, &meas, &model, &noise, 0, end).unwrap_or_else(|er| panic!("PREINT: {} ({} samples, {} ns)", er, meas.len(), end));
    let jbg = p.j.fixed_view::<9, 3>(0, jind.gyro_bias_idx() as usize).into_owned();
    let jba = p.j.fixed_view::<9, 3>(0, jind.accel_bias_idx() as usize).into_owned();
    let mut jx = Box::new(SMatrix::<f64, 9, NEXT>::zeros());
    let idx = [jind.gyro_g_sensitivity_idx(), jind.gyro_g2_sensitivity_idx(), jind.accel_axes_offset_idx(), jind.gyro_non_linearity_idx(), jind.accel_non_linearity_idx()];
    for (b, &(_, first, n)) in EXT_BLOCKS.iter().enumerate() {
        if mask & (1 << b) == 0 || idx[b] < 0 {
            continue;
        }
        let n = if b >= 3 { 3 * ords } else { n };
        for k in 0..n {
            jx.set_column(first + k, &p.j.column(idx[b] as usize + k));
        }
    }
    Delta { rvp: p.rvp, jbg, jba, cov: p.rvp_cov, jext: Some(jx) }
}

/// the columns of the predicted second state (error coordinates) on the further fields: RC's Jacobians of
/// the deltas mapped as the bias columns (rotation rows by dR', velocity and position rows by R0)
fn ext_columns(x: &Nav, d: &Delta) -> Option<Box<SMatrix<f64, 15, NEXT>>> {
    let j = d.jext.as_ref()?;
    let drt = d.rvp.r.matrix().transpose();
    let r0 = m64(&x.r);
    let mut out = Box::new(SMatrix::<f64, 15, NEXT>::zeros());
    out.fixed_view_mut::<3, NEXT>(0, 0).copy_from(&(r0 * j.fixed_view::<3, NEXT>(6, 0)));
    out.fixed_view_mut::<3, NEXT>(3, 0).copy_from(&(drt * j.fixed_view::<3, NEXT>(0, 0)));
    out.fixed_view_mut::<3, NEXT>(6, 0).copy_from(&(r0 * j.fixed_view::<3, NEXT>(3, 0)));
    Some(out)
}

/// (further fields on) `transition` and the columns of the prediction on the further fields (15 x NEXT)
pub fn transition_ext(g: &Inertial, x: &Nav, imu: &[Imu], xp: Option<&mut Nav>) -> (M15, SMatrix<Real, 15, NEXT>) {
    let mut ext = SMatrix::<Real, 15, NEXT>::zeros();
    let f = transition_impl(g, x, imu, xp, Some(&mut ext));
    (f, ext)
}

/// the gyro bias the pre-integration subtracts: the state's plus the Earth's rate in the body (EARTH)
fn bias_eff(g: &Inertial, x: &Nav) -> (V3, V3) {
    let eu = if g.earth_on { x.r.transpose() * g.earth_w } else { V3::zeros() };
    (x.bg + eu, eu)
}

fn propagate(g: &Inertial, x: &Nav, d: &RotVelPos, t: Real) -> Nav {
    let dr = mr(&d.r.matrix());
    let mut v = x.v + g.grav * t + x.r * vr(&d.d_v);
    let mut p = x.p + x.v * t + 0.5 * g.grav * t * t + x.r * vr(&d.d_p);
    if g.earth_on {
        let c = g.earth_c.cross(&x.v);
        v -= 2.0 * t * c;
        p -= t * t * c;
    }
    Nav { p, v, r: x.r * dr, ba: x.ba + g.ba_rate * t, bg: x.bg + g.bg_rate * t }
}

/// `nav::predict` with the RC pre-integrator
pub fn predict(g: &Inertial, x: &Nav, imu: &[Imu], sa: Real, sg: Real, cov: Option<&mut M15>) -> Nav {
    if imu.is_empty() {
        if let Some(c) = cov {
            *c = M15::zeros();
        }
        return *x;
    }
    let t: f64 = imu.iter().map(|m| m.dt).sum();
    let (bge, _) = bias_eff(g, x);
    let want = cov.is_some();
    let d = integrate(imu, &v64(&x.ba), &v64(&bge), sa as f64, sg as f64, want);
    let x1 = propagate(g, x, &d.rvp, t as Real);
    if let Some(c) = cov {
        // (dp, dtheta, dv) of the second state from RC's (e_R, e_v, e_p)
        let dr = d.rvp.r.matrix();
        let r0 = m64(&x.r);
        let mut m = SMatrix::<f64, 15, 9>::zeros();
        m.fixed_view_mut::<3, 3>(0, 6).copy_from(&r0);
        m.fixed_view_mut::<3, 3>(3, 0).copy_from(&dr.transpose());
        m.fixed_view_mut::<3, 3>(6, 3).copy_from(&r0);
        let mut q = m * d.cov * m.transpose();
        for i in 0..3 {
            q[(9 + i, 9 + i)] += (g.ba_walk_of(i) as f64).powi(2) * t;
            q[(12 + i, 12 + i)] += (g.bg_walk as f64).powi(2) * t;
        }
        *c = M15::from_fn(|i, j| q[(i, j)] as Real);
    }
    x1
}

/// `nav::transition` with the RC pre-integrator: d (predicted second state) / d (first state) in the error
/// coordinates; the prediction in `xp`
pub fn transition(g: &Inertial, x: &Nav, imu: &[Imu], xp: Option<&mut Nav>) -> M15 {
    transition_impl(g, x, imu, xp, None)
}
fn transition_impl(g: &Inertial, x: &Nav, imu: &[Imu], xp: Option<&mut Nav>, ext: Option<&mut SMatrix<Real, 15, NEXT>>) -> M15 {
    if imu.is_empty() {
        if let Some(o) = xp {
            *o = *x;
        }
        return M15::identity();
    }
    let t: f64 = imu.iter().map(|m| m.dt).sum();
    let (bge, eu) = bias_eff(g, x);
    let d = integrate(imu, &v64(&x.ba), &v64(&bge), 0.0, 0.0, true);
    let x1 = propagate(g, x, &d.rvp, t as Real);
    let dr = d.rvp.r.matrix();
    let drt = dr.transpose();
    let r0 = m64(&x.r);
    let (dv, dp) = (d.rvp.d_v, d.rvp.d_p);
    let hat = |v: &Vec3| m64(&skew(&vr(v)));
    let mut f = SMatrix::<f64, 15, 15>::identity();
    let i3 = Mat33::identity();
    // position
    f.fixed_view_mut::<3, 3>(0, 3).copy_from(&(-r0 * hat(&dp)));
    f.fixed_view_mut::<3, 3>(0, 6).copy_from(&(t * i3));
    f.fixed_view_mut::<3, 3>(0, 9).copy_from(&(r0 * d.jba.fixed_view::<3, 3>(6, 0)));
    f.fixed_view_mut::<3, 3>(0, 12).copy_from(&(r0 * d.jbg.fixed_view::<3, 3>(6, 0)));
    // attitude
    f.fixed_view_mut::<3, 3>(3, 3).copy_from(&drt);
    f.fixed_view_mut::<3, 3>(3, 9).copy_from(&(drt * d.jba.fixed_view::<3, 3>(0, 0)));
    f.fixed_view_mut::<3, 3>(3, 12).copy_from(&(drt * d.jbg.fixed_view::<3, 3>(0, 0)));
    // velocity
    f.fixed_view_mut::<3, 3>(6, 3).copy_from(&(-r0 * hat(&dv)));
    f.fixed_view_mut::<3, 3>(6, 9).copy_from(&(r0 * d.jba.fixed_view::<3, 3>(3, 0)));
    f.fixed_view_mut::<3, 3>(6, 12).copy_from(&(r0 * d.jbg.fixed_view::<3, 3>(3, 0)));
    if g.earth_on && g.earth_jac {
        // the Earth's rate in the body depends on the attitude: d (R' w_e) / d theta = [R' w_e]x, through the gyro
        // bias columns; Coriolis on v and p with the first velocity
        let su = hat(&v64(&eu));
        for r in [0usize, 3, 6] {
            let b: Mat33 = f.fixed_view::<3, 3>(r, 12).into_owned();
            let a: Mat33 = f.fixed_view::<3, 3>(r, 3).into_owned();
            f.fixed_view_mut::<3, 3>(r, 3).copy_from(&(a + b * su));
        }
        let sc = hat(&v64(&g.earth_c));
        let a: Mat33 = f.fixed_view::<3, 3>(6, 6).into_owned();
        f.fixed_view_mut::<3, 3>(6, 6).copy_from(&(a - 2.0 * t * sc));
        let a: Mat33 = f.fixed_view::<3, 3>(0, 6).into_owned();
        f.fixed_view_mut::<3, 3>(0, 6).copy_from(&(a - t * t * sc));
    }
    if let Some(o) = xp {
        *o = x1;
    }
    if let (Some(out), Some(c)) = (ext, ext_columns(x, &d)) {
        *out = SMatrix::<Real, 15, NEXT>::from_fn(|i, j| c[(i, j)] as Real);
    }
    M15::from_fn(|i, j| f[(i, j)] as Real)
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::nav::{boxminus, boxplus, exp_r};
    /// the further fields are global: the tests of this module run one at a time, with the fields off unless set
    static LOCK: std::sync::Mutex<()> = std::sync::Mutex::new(());
    fn lock() -> std::sync::MutexGuard<'static, ()> {
        let g = LOCK.lock().unwrap_or_else(|e| e.into_inner());
        set_ext_mask(0, 2);
        set_ext(&[0.0; NEXT]);
        g
    }

    /// a rotating, accelerating motion sampled as the converter cuts it (segments of 1 ms, midpoint values), and
    /// the truth by a fine integration
    fn motion(n: usize, dt: f64) -> Vec<Imu> {
        (0..n)
            .map(|k| {
                let tm = (k as f64 + 0.5) * dt;
                let w = V3::new((0.8 * (3.0 * tm).sin()) as Real, (0.5 + 0.4 * tm) as Real, (-0.6 * (2.0 * tm).cos()) as Real);
                let a = V3::new((1.5 * (5.0 * tm).cos()) as Real, (0.3 + 2.0 * tm) as Real, (9.7 + 0.5 * (4.0 * tm).sin()) as Real);
                Imu { a, w, dt }
            })
            .collect()
    }
    fn state() -> Nav {
        let mut x = Nav::default();
        x.r = exp_r(&V3::new(0.1, 0.2, -0.3));
        x.v = V3::new(1.0, 0.5, -0.2);
        x.p = V3::new(0.3, -0.1, 2.0);
        x.ba = V3::new(0.02, -0.01, 0.03);
        x.bg = V3::new(0.001, -0.002, 0.0015);
        x
    }

    #[test]
    fn agrees_with_the_midpoint_integrator() {
        let _g = lock();
        let g = Inertial::new(9.81);
        let x = state();
        let imu = motion(100, 1e-3);
        let a = predict(&g, &x, &imu, 0.0, 0.0, None);
        let b = crate::nav::predict(&g, &x, &imu, 0.0, 0.0, None);
        let d = boxminus(&a, &b);
        eprintln!("PREINT against the midpoint rule on 0.1 s of 1 ms segments: dp {:.2e} m, dtheta {:.2e} rad, dv {:.2e} m/s", d.fixed_rows::<3>(0).norm(), d.fixed_rows::<3>(3).norm(), d.fixed_rows::<3>(6).norm());
        assert!(d.fixed_rows::<3>(3).norm() < crate::tol(1e-9) && d.fixed_rows::<3>(6).norm() < crate::tol(1e-5) && d.fixed_rows::<3>(0).norm() < crate::tol(1e-6));
    }

    #[test]
    fn transition_is_the_derivative_of_predict() {
        let _g = lock();
        let mut g = Inertial::new(9.81);
        for earth in [false, true] {
            g.earth_on = earth;
            g.earth_jac = earth;
            if earth {
                let (h, u) = crate::nav::earth_vec(47.0, 30.0);
                g.earth_w = h + u;
                g.earth_c = h + u;
            }
            let x = state();
            let imu = motion(100, 1e-3);
            let mut xp = Nav::default();
            let f = transition(&g, &x, &imu, Some(&mut xp));
            let x1 = predict(&g, &x, &imu, 0.0, 0.0, None);
            assert!(boxminus(&xp, &x1).norm() < 1e-12);
            let h = 1e-6;
            let mut num = M15::zeros();
            for j in 0..15 {
                let mut e = [0.0 as Real; 15];
                e[j] = h;
                let a = predict(&g, &boxplus(&x, &e), &imu, 0.0, 0.0, None);
                e[j] = -h;
                let b = predict(&g, &boxplus(&x, &e), &imu, 0.0, 0.0, None);
                num.set_column(j, &((boxminus(&a, &x1) - boxminus(&b, &x1)) / (2.0 * h)));
            }
            let err = (f - num).abs().max();
            eprintln!("PREINT transition against numerical derivatives (earth {}): max abs difference {:.2e}", earth, err);
            assert!(err < crate::tol(1e-5), "{}", err);
        }
    }

    /// The half-sample statement of report/exposure.md 15, numerically: instantaneous samples s_k = f(t_k) at 1 kHz of
    /// a rotating and accelerating motion. (a) our convention: segments with the linearly interpolated value at their
    /// middle (nav::predict); (b) RC's zero-order hold over the interval ENDING at the sample, stamps t_k;
    /// (c) the same with the stamps moved half a sample later. Truth: the midpoint rule on 10 us steps of f.
    #[test]
    fn half_sample_of_the_zero_order_hold() {
        let _g = lock();
        let w = |t: f64| Vec3::new(1.5 * (4.0 * t).sin(), 2.0 + 3.0 * t, -1.0 * (6.0 * t).cos());
        let a = |t: f64| Vec3::new(3.0 * (5.0 * t).cos(), 1.0 + 8.0 * t, 9.8 + 2.0 * (7.0 * t).sin());
        let (t0, t1, dts) = (0.0205, 0.1205, 1e-3);
        let seg = |ta: f64, tb: f64, n: usize| -> Vec<Imu> {
            let h = (tb - ta) / n as f64;
            (0..n).map(|k| { let m = ta + (k as f64 + 0.5) * h; Imu { a: vr(&a(m)), w: vr(&w(m)), dt: h } }).collect()
        };
        let g = Inertial::new(0.0);
        let x = Nav::default();
        let truth = crate::nav::predict(&g, &x, &seg(t0, t1, 10000), 0.0, 0.0, None);
        // raw samples at k ms
        let ks: Vec<f64> = (0..200).map(|k| k as f64 * dts).collect();
        // (a) the converter's segments: cut at the sample times, linear interpolation at each middle
        let mut cuts = vec![t0];
        cuts.extend(ks.iter().cloned().filter(|&t| t > t0 && t < t1));
        cuts.push(t1);
        let lin = |t: f64, f: &dyn Fn(f64) -> Vec3| { let k = (t / dts).floor(); let (ta, tb) = (k * dts, (k + 1.0) * dts); f(ta) + (f(tb) - f(ta)) * ((t - ta) / dts) };
        let sega: Vec<Imu> = cuts.windows(2).map(|c| { let m = 0.5 * (c[0] + c[1]); Imu { a: vr(&lin(m, &a)), w: vr(&lin(m, &w)), dt: c[1] - c[0] } }).collect();
        let xa = crate::nav::predict(&g, &x, &sega, 0.0, 0.0, None);
        // (b), (c) RC on the raw samples
        let zoh = |shift: f64| {
            let meas: Vec<ImuMeasurement> = ks.iter().map(|&t| ImuMeasurement { timestamp_ns: ((t + shift) * 1e9).round() as i64, temperature_c: 0.0, accel_m_sec2: a(t), gyro_rad_sec: w(t) }).collect();
            let m = ImuMeasurementModelParameters::new();
            let d = integrate_measurements(&meas, &m, (t0 * 1e9).round() as i64, (t1 * 1e9).round() as i64).unwrap();
            propagate(&g, &x, &d, (t1 - t0) as Real)
        };
        let (xb, xc) = (zoh(0.0), zoh(0.5 * dts));
        let err = |y: &Nav| { let d = boxminus(y, &truth); (d.fixed_rows::<3>(3).norm(), d.fixed_rows::<3>(6).norm()) };
        let (ea, eb, ec) = (err(&xa), err(&xb), err(&xc));
        // what a time shift of half a sample does to the rotation: about |w| x 0.5 ms
        eprintln!("half sample, 0.1 s at 1 kHz: rotation / velocity error: (a) midpoint segments {:.2e} rad / {:.2e} m/s, (b) ZOH at the stamps {:.2e} / {:.2e}, (c) ZOH half a sample later {:.2e} / {:.2e}", ea.0, ea.1, eb.0, eb.1, ec.0, ec.1);
        assert!(eb.0 > 10.0 * ec.0 && eb.0 > 10.0 * ea.0);
    }

    #[test]
    fn covariance_agrees_with_the_midpoint_integrator() {
        let _g = lock();
        let g = Inertial::new(9.81);
        let x = state();
        let imu = motion(100, 1e-3);
        let (sa, sg) = (7.8e-4, 1.7e-4);
        let mut ca = M15::zeros();
        let mut cb = M15::zeros();
        predict(&g, &x, &imu, sa, sg, Some(&mut ca));
        crate::nav::predict(&g, &x, &imu, sa, sg, Some(&mut cb));
        for (blk, name) in [(0usize, "p"), (3, "theta"), (6, "v"), (9, "ba"), (12, "bg")] {
            let a = ca.fixed_view::<3, 3>(blk, blk).trace();
            let b = cb.fixed_view::<3, 3>(blk, blk).trace();
            eprintln!("PREINT covariance trace {}: {:.4e} against {:.4e} (ratio {:.4})", name, a, b, a / b);
            assert!((a / b - 1.0).abs() < 0.05, "{} {} {}", name, a, b);
        }
    }

    /// the columns of the prediction on every further field (gs g2 ao gn an, two orders) against central differences
    /// of the prediction, at non-zero values of all of them
    #[test]
    fn ext_columns_are_derivatives() {
        let _g = lock();
        let g = Inertial::new(9.81);
        let x = state();
        let imu = motion(100, 1e-3);
        set_ext_mask(31, 2);
        let mut e0 = [0.0 as Real; NEXT];
        for (k, v) in e0.iter_mut().enumerate() {
            *v = 1e-4 * (((k * 7919) % 13) as Real - 6.0);
        }
        set_ext(&e0);
        let mut xp = Nav::default();
        let (_, cols) = transition_ext(&g, &x, &imu, Some(&mut xp));
        let x1 = predict(&g, &x, &imu, 0.0, 0.0, None);
        assert!(boxminus(&xp, &x1).norm() < 1e-12);
        let mut worst: [(Real, Real); 5] = [(0.0, 0.0); 5];
        for j in 0..NEXT {
            let h = 1e-6;
            let mut e = e0;
            e[j] += h;
            set_ext(&e);
            let a = predict(&g, &x, &imu, 0.0, 0.0, None);
            e[j] -= 2.0 * h;
            set_ext(&e);
            let b = predict(&g, &x, &imu, 0.0, 0.0, None);
            let num = (boxminus(&a, &x1) - boxminus(&b, &x1)) / (2.0 * h);
            let an = cols.column(j);
            let blk = EXT_BLOCKS.iter().rposition(|&(_, f, _)| j >= f).unwrap();
            let d = (num - an).norm();
            worst[blk].0 = worst[blk].0.max(d);
            worst[blk].1 = worst[blk].1.max(an.norm());
            assert!(d < crate::tol(1e-6) * (1.0 + an.norm()), "field {} column {}: {} against {}", EXT_BLOCKS[blk].0, j, num.transpose(), an.transpose());
        }
        for (b, w) in worst.iter().enumerate() {
            eprintln!("PREINT field {}: largest |analytic - numerical| {:.2e} (largest column norm {:.2e})", EXT_BLOCKS[b].0, w.0, w.1);
        }
        set_ext_mask(0, 2);
        set_ext(&[0.0; NEXT]);
    }
}
