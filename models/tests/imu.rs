//! Tests of the inertial model: identity calibration against `predict` of `sliding.cpp` (the C++ function itself
//! through tests/data/predict_ref.txt, and a port of it below), the cut of the sample stream against the
//! converter's, every Jacobian against central differences, the calibration model against VI-BA's own code, and
//! the meaning of the calibration and of the time offsets on a simulated motion.
//!
//! Run with `--nocapture` to see the measured errors.

mod common;

use common::{m3_row_major, random_calibration, read_records, rel_err, stencil, v3, Motion, Rng};
use nalgebra::{DMatrix, Matrix3, Rotation3, SMatrix, Unit, Vector3};
use srif_models::imu::*;
use srif_models::so3;

// ---------------------------------------------------------------------------------------------------------------
// port of predict() of sliding.cpp, the reference for the identity calibration

fn exp_r(w: &Vector3<f64>) -> Matrix3<f64> {
    // expR of core.hpp, through nalgebra's axis-angle rotation instead of the crate's own exponential
    let a = w.norm();
    if a < 1e-14 {
        Matrix3::identity()
    } else {
        Rotation3::from_axis_angle(&Unit::new_unchecked(w / a), a).into_inner()
    }
}

fn skew(v: &Vector3<f64>) -> Matrix3<f64> {
    Matrix3::new(0.0, -v.z, v.y, v.z, 0.0, -v.x, -v.y, v.x, 0.0)
}

fn jr(w: &Vector3<f64>) -> Matrix3<f64> {
    let a = w.norm();
    let s = skew(w);
    if a < 1e-5 {
        return Matrix3::identity() - 0.5 * s + s * s / 6.0;
    }
    Matrix3::identity() - (1.0 - a.cos()) / (a * a) * s + (a - a.sin()) / (a * a * a) * s * s
}

struct Globals {
    grav: Vector3<f64>,
    ba_walk: f64,
    bg_walk: f64,
    ba_rate: Vector3<f64>,
    bg_rate: Vector3<f64>,
}

/// `Nav predict(Nav x, const std::vector<Imu> &imu, double sa, double sg, M *cov)`, line by line.
fn predict_port(mut x: NavState, imu: &[(f64, Vector3<f64>, Vector3<f64>)], sa: f64, sg: f64, g: &Globals) -> (NavState, NavMatrix) {
    let mut cov = NavMatrix::zeros();
    let i3 = Matrix3::identity();
    for &(dt, im_w, im_a) in imu {
        let (w, a) = (im_w - x.bg, im_a - x.ba);
        let mid = x.r * exp_r(&(0.5 * w * dt));
        let aw = mid * a + g.grav;
        let mut f = NavMatrix::identity();
        f.fixed_view_mut::<3, 3>(0, 6).copy_from(&(dt * i3));
        f.fixed_view_mut::<3, 3>(0, 3).copy_from(&(-0.5 * dt * dt * mid * skew(&a) * exp_r(&(-0.5 * w * dt))));
        f.fixed_view_mut::<3, 3>(0, 9).copy_from(&(-0.5 * dt * dt * mid));
        f.fixed_view_mut::<3, 3>(6, 3).copy_from(&(-dt * mid * skew(&a) * exp_r(&(-0.5 * w * dt))));
        f.fixed_view_mut::<3, 3>(6, 9).copy_from(&(-dt * mid));
        f.fixed_view_mut::<3, 3>(3, 3).copy_from(&exp_r(&(-w * dt)));
        f.fixed_view_mut::<3, 3>(3, 12).copy_from(&(-dt * jr(&(w * dt))));
        f.fixed_view_mut::<3, 3>(6, 12).copy_from(&(0.5 * dt * dt * mid * skew(&a) * jr(&(0.5 * w * dt))));
        f.fixed_view_mut::<3, 3>(0, 12).copy_from(&(0.25 * dt * dt * dt * mid * skew(&a) * jr(&(0.5 * w * dt))));
        let mut ga = SMatrix::<f64, 15, 3>::zeros();
        let mut gg = SMatrix::<f64, 15, 3>::zeros();
        ga.fixed_view_mut::<3, 3>(0, 0).copy_from(&(0.5 * dt * dt * mid));
        ga.fixed_view_mut::<3, 3>(6, 0).copy_from(&(dt * mid));
        gg.fixed_view_mut::<3, 3>(3, 0).copy_from(&(dt * jr(&(w * dt))));
        gg.fixed_view_mut::<3, 3>(6, 0).copy_from(&(-0.5 * dt * dt * mid * skew(&a) * jr(&(0.5 * w * dt))));
        gg.fixed_view_mut::<3, 3>(0, 0).copy_from(&(-0.25 * dt * dt * dt * mid * skew(&a) * jr(&(0.5 * w * dt))));
        let mut q = (sa * sa / dt) * ga * ga.transpose() + (sg * sg / dt) * gg * gg.transpose();
        for i in 0..3 {
            q[(9 + i, 9 + i)] += g.ba_walk * g.ba_walk * dt;
            q[(12 + i, 12 + i)] += g.bg_walk * g.bg_walk * dt;
        }
        cov = f * cov * f.transpose() + q;
        x.p += x.v * dt + 0.5 * aw * dt * dt;
        x.v += aw * dt;
        x.r *= exp_r(&(w * dt));
        x.ba += g.ba_rate * dt;
        x.bg += g.bg_rate * dt;
    }
    (x, cov)
}

fn state_of(v: &[f64]) -> NavState {
    NavState { p: v3(v), r: m3_row_major(&v[3..]), v: v3(&v[12..]), ba: v3(&v[15..]), bg: v3(&v[18..]) }
}

/// Largest difference of two states over all their entries.
fn state_diff(a: &NavState, b: &NavState) -> f64 {
    (a.p - b.p).amax().max((a.r - b.r).amax()).max((a.v - b.v).amax()).max((a.ba - b.ba).amax()).max((a.bg - b.bg).amax())
}

/// Largest difference of two covariances relative to the standard deviations of their entries.
fn cov_diff(a: &NavMatrix, b: &NavMatrix) -> f64 {
    let mut worst: f64 = 0.0;
    for i in 0..15 {
        for j in 0..15 {
            let s = (b[(i, i)] * b[(j, j)]).sqrt();
            worst = worst.max((a[(i, j)] - b[(i, j)]).abs() / s);
        }
    }
    worst
}

#[test]
fn identity_calibration_reproduces_predict() {
    let rec = read_records("predict_ref.txt");
    let (mut worst_cpp, mut worst_port, mut worst_cov_cpp, mut worst_cov_port, mut worst_bm): (f64, f64, f64, f64, f64) =
        (0.0, 0.0, 0.0, 0.0, 0.0);
    let (mut cases, mut exact, mut drift_cases) = (0, 0, 0);
    let mut i = 0;
    while i < rec.len() {
        assert_eq!(rec[i].tag, "K");
        let k = &rec[i].v;
        let glob = Globals { grav: v3(&k[10..]), ba_walk: k[2], bg_walk: k[3], ba_rate: v3(&k[4..]), bg_rate: v3(&k[7..]) };
        let (sa, sg) = (k[0], k[1]);
        let x0 = state_of(&rec[i + 1].v);
        i += 2;
        let mut raw = Vec::new();
        while rec[i].tag == "S" {
            raw.push((rec[i].v[0], v3(&rec[i].v[1..]), v3(&rec[i].v[4..])));
            i += 1;
        }
        let y_ref = state_of(&rec[i].v);
        let cov_ref = NavMatrix::from_row_slice(&rec[i + 1].v);
        let d_ref = NavError::from_column_slice(&rec[i + 2].v);
        i += 3;

        let segs: Vec<ImuSegment> = raw.iter().map(|&(dt, w, a)| ImuSegment::new(dt, w, a)).collect();
        let opt = PropagationOptions {
            gravity: glob.grav,
            ba_rate: glob.ba_rate,
            bg_rate: glob.bg_rate,
            noise: Some(ImuNoise { sigma_a: sa, sigma_g: sg, ba_walk: glob.ba_walk, bg_walk: glob.bg_walk }),
            jacobians: true,
        };
        let pr = propagate(&x0, &segs, &ImuCalibration::identity(), &opt);
        // without Jacobians and covariance: the same state, bit for bit
        let plain = propagate(&x0, &segs, &ImuCalibration::identity(), &PropagationOptions { noise: None, jacobians: false, ..opt.clone() });
        assert_eq!(plain.state, pr.state);
        assert!((pr.duration - raw.iter().map(|s| s.0).sum::<f64>()).abs() < 1e-15);

        // against the C++ function
        let d = state_diff(&pr.state, &y_ref);
        worst_cpp = worst_cpp.max(d);
        exact += (d == 0.0) as usize;
        worst_cov_cpp = worst_cov_cpp.max(cov_diff(&pr.cov, &cov_ref));
        worst_bm = worst_bm.max((pr.state.boxminus(&x0) - d_ref).amax());
        // against the port
        let (y_port, cov_port) = predict_port(x0.clone(), &raw, sa, sg, &glob);
        worst_port = worst_port.max(state_diff(&pr.state, &y_port));
        worst_cov_port = worst_cov_port.max(cov_diff(&pr.cov, &cov_port));
        cases += 1;
        drift_cases += (glob.ba_rate.norm() > 0.0) as usize;
    }
    println!("predict (C++, sliding.cpp): {cases} intervals, worst state difference {worst_cpp:.2e} ({exact} bit-identical), covariance {worst_cov_cpp:.2e} (relative), boxminus {worst_bm:.2e}");
    println!("predict (port in the test): worst state difference {worst_port:.2e}, covariance {worst_cov_port:.2e} (relative)");
    assert!(cases == 12 && drift_cases == 2);
    // states are up to 10 m and 2 m/s: 1e-13 is rounding over up to 500 steps
    assert!(worst_cpp <= 1e-13, "{worst_cpp:e}");
    assert!(worst_port <= 1e-13, "{worst_port:e}");
    assert!(worst_cov_cpp <= 1e-10 && worst_cov_port <= 1e-10, "{worst_cov_cpp:e} {worst_cov_port:e}");
    assert!(worst_bm <= 1e-12, "{worst_bm:e}");
}

#[test]
fn slicing_reproduces_the_converter() {
    let rec = read_records("slice_ref.txt");
    let samples: Vec<ImuSample> =
        rec.iter().filter(|r| r.tag == "M").map(|r| ImuSample { t: r.v[0], gyro: v3(&r.v[1..]), accel: v3(&r.v[4..]) }).collect();
    assert_eq!(samples.len(), 700);
    let (mut frames, mut nseg, mut worst): (usize, usize, f64) = (0, 0, 0.0);
    let mut i = 0;
    while i < rec.len() {
        if rec[i].tag != "F" {
            i += 1;
            continue;
        }
        let (t0, t1) = (rec[i].v[0], rec[i].v[1]);
        i += 1;
        let segs = slice_samples(&samples, t0, t1, 0.0, 0.0).unwrap();
        let mut k = 0;
        while i < rec.len() && rec[i].tag == "G" {
            let (s, r) = (&segs[k], &rec[i].v);
            worst = worst.max((s.dt - r[0]).abs()).max((s.gyro - v3(&r[1..])).amax()).max((s.accel - v3(&r[4..])).amax());
            k += 1;
            i += 1;
        }
        assert_eq!(k, segs.len(), "number of segments of a frame");
        assert!((segs.iter().map(|s| s.dt).sum::<f64>() - (t1 - t0)).abs() < 1e-12);
        // only the first and the last step move with the reference time offset
        for (j, s) in segs.iter().enumerate() {
            let expect = if j == 0 { -1.0 } else if j + 1 == segs.len() { 1.0 } else { 0.0 };
            assert_eq!(s.dt_d_td, expect);
        }
        frames += 1;
        nseg += k;
    }
    println!("converter: {frames} frames, {nseg} segments, worst difference {worst:.2e}");
    assert_eq!(frames, 11);
    assert_eq!(worst, 0.0, "the segments are those of the converter, bit for bit");

    // not covered, not sorted
    let (first, last) = (samples[0].t, samples[samples.len() - 1].t);
    assert!(matches!(slice_samples(&samples, first - 0.01, first + 0.01, 0.0, 0.0), Err(ImuError::NotCovered { .. })));
    assert!(matches!(slice_samples(&samples, last - 0.01, last + 0.01, 0.0, 0.0), Err(ImuError::NotCovered { .. })));
    assert!(matches!(slice_samples(&samples, first + 0.01, first + 0.02, 0.0, 1.0), Err(ImuError::NotCovered { .. })));
    let mut bad = samples.clone();
    bad.swap(150, 151);
    assert_eq!(slice_samples(&bad, first + 0.1, first + 0.2, 0.0, 0.0), Err(ImuError::Unsorted));
    assert_eq!(slice_samples(&samples, first + 0.2, first + 0.1, 0.0, 0.0), Ok(Vec::new()));
}

/// Raw samples at 1 kHz (jittered) of a smooth random signal.
fn random_samples(rng: &mut Rng, n: usize) -> Vec<ImuSample> {
    let (w0, w1, a0, a1) = (rng.vec3(1.5), rng.vec3(2.0), Vector3::new(0.3, -0.2, 9.7) + rng.vec3(2.0), rng.vec3(6.0));
    let mut t = 100.0;
    (0..n)
        .map(|_| {
            t += 1e-3 * (1.0 + rng.sym(0.05));
            let s = t - 100.0;
            ImuSample {
                t,
                gyro: w0 + w1 * (23.0 * s).sin() + rng.vec3(2e-3),
                accel: a0 + a1 * (31.0 * s + 1.0).sin() + rng.vec3(2e-2),
            }
        })
        .collect()
}

fn random_state(rng: &mut Rng) -> NavState {
    NavState { p: rng.vec3(5.0), r: so3::exp(&rng.vec3(1.5)), v: rng.vec3(2.0), ba: rng.vec3(0.05), bg: rng.vec3(0.01) }
}

#[test]
fn jacobians_match_central_differences() {
    let mut rng = Rng(7);
    let mut worst = [0.0f64; 7];
    let names = ["previous state (p, theta, v)", "biases", "scales", "non-orthogonality", "td (reference to IMU)", "ta (gyro to accelerometer)", "time offsets, signals only"];
    for trial in 0..6 {
        let samples = random_samples(&mut rng, 400);
        let x0 = random_state(&mut rng);
        // trial 0: identity calibration; the others away from it, with offsets of a few milliseconds
        // (accelerometer offsets that keep its interpolation points, the middles of the gyro intervals shifted
        // by ta, at least 0.1 ms from the samples)
        let ta_ms = [0.0, -1.1, 0.3, -1.25, 1.2, -0.2][trial];
        let calib = if trial == 0 { ImuCalibration::identity() } else { random_calibration(&mut rng, 1e-3 * (3.3 + 0.4 * trial as f64), 1e-3 * ta_ms) };
        let t0 = samples[20].t + 0.37e-3;
        let t1 = t0 + if trial == 5 { 0.31 } else { 0.05013 };
        let opt = PropagationOptions {
            gravity: Vector3::new(0.1, -0.2, -9.8),
            ba_rate: if trial % 2 == 1 { rng.vec3(1e-2) } else { Vector3::zeros() },
            bg_rate: if trial % 2 == 1 { rng.vec3(1e-3) } else { Vector3::zeros() },
            noise: None,
            jacobians: true,
        };
        let pr = propagate_samples(&x0, &samples, t0, t1, &calib, &opt).unwrap();

        // by the previous state and the biases
        let mut fd = DMatrix::zeros(15, 15);
        for c in 0..15 {
            let mut e = NavError::zeros();
            e[c] = 1.0;
            let d = stencil(1e-3, |s| propagate_samples(&x0.boxplus(&(s * e)), &samples, t0, t1, &calib, &opt).unwrap().state.boxminus(&pr.state));
            fd.set_column(c, &d);
        }
        let an = DMatrix::from_fn(15, 15, |r, c| pr.phi[(r, c)]);
        worst[0] = worst[0].max(rel_err(&an.columns(0, 9).into_owned(), &fd.columns(0, 9).into_owned()));
        worst[1] = worst[1].max(rel_err(&an.columns(9, 6).into_owned(), &fd.columns(9, 6).into_owned()));

        // by every calibration parameter: the calibration is changed with its own box_plus and the samples are
        // cut again (the time offsets move the interval and the interpolation points). The prediction is only
        // piecewise smooth in the time offsets (linear interpolation): their step is small enough to stay
        // between the kinks, which the offsets of the trials keep at a distance.
        let mut fd = DMatrix::zeros(15, NUM_CALIB);
        for c in 0..NUM_CALIB {
            let moved = |s: f64| {
                let mut e = CalibVector::zeros();
                e[c] = s;
                let mut cal = calib.clone();
                cal.box_plus(&e);
                propagate_samples(&x0, &samples, t0, t1, &cal, &opt).unwrap().state.boxminus(&pr.state)
            };
            let d = if c >= TD_REF_IMU { (moved(1e-7) - moved(-1e-7)) / 2e-7 } else { stencil(1e-3, moved) };
            fd.set_column(c, &d);
        }
        let an = DMatrix::from_fn(15, NUM_CALIB, |r, c| pr.d_calib[(r, c)]);
        let blk = |from: usize, n: usize| rel_err(&an.columns(from, n).into_owned(), &fd.columns(from, n).into_owned());
        worst[2] = worst[2].max(blk(GYRO_SCALE, 6));
        worst[3] = worst[3].max(blk(GYRO_NONORTH, 9));
        worst[4] = worst[4].max(blk(TD_REF_IMU, 1));
        worst[5] = worst[5].max(blk(TD_GYRO_ACCEL, 1));

        // segments cut elsewhere carry no time-offset sensitivities: those columns are zero, the others unchanged
        let segs = slice_samples(&samples, t0, t1, calib.td(), calib.ta()).unwrap();
        let plain: Vec<ImuSegment> = segs.iter().map(|s| ImuSegment::new(s.dt, s.gyro, s.accel)).collect();
        let pp = propagate(&x0, &plain, &calib, &opt);
        assert_eq!(pp.state, pr.state);
        assert_eq!(pp.phi, pr.phi);
        assert_eq!(pp.d_calib.fixed_view::<15, 15>(0, 0), pr.d_calib.fixed_view::<15, 15>(0, 0));
        assert_eq!(pp.d_calib.fixed_view::<15, 2>(0, 15).amax(), 0.0);
        worst[6] = worst[6].max(pr.d_calib.fixed_view::<15, 2>(0, 15).amax());
    }
    for (n, w) in names.iter().zip(worst).take(6) {
        println!("propagation Jacobian by {n:<30} worst relative error {w:.2e}");
    }
    assert!(worst[6] > 1e-3, "the time-offset columns are not trivially zero");
    for (n, w) in names.iter().zip(worst).take(6) {
        assert!(w < 1e-6, "{n}: {w:e}");
    }
}

/// The covariance follows the raw noise through the calibration matrices.
#[test]
fn noise_goes_through_the_calibration() {
    let mut rng = Rng(11);
    let samples = random_samples(&mut rng, 200);
    let x0 = random_state(&mut rng);
    let (t0, t1) = (samples[10].t + 2e-4, samples[10].t + 0.0503);
    let noise = ImuNoise { sigma_a: 2.5e-3, sigma_g: 1.6e-4, ba_walk: 1e-4, bg_walk: 1e-5 };
    let opt = PropagationOptions { noise: Some(noise), ..Default::default() };
    let base = propagate_samples(&x0, &samples, t0, t1, &ImuCalibration::identity(), &opt).unwrap();
    assert!(base.cov.cholesky().is_some(), "positive definite: the filter inverts its factor");
    // a sensor that reads twice (gyro) and four times (accelerometer) too much, with the same noise on its
    // output: the same motion, the noise of the compensated signals divided by 2 and 4
    let scaled: Vec<ImuSample> = samples.iter().map(|s| ImuSample { t: s.t, gyro: 2.0 * s.gyro, accel: 4.0 * s.accel }).collect();
    let mut calib = ImuCalibration::identity();
    calib.gyro_scale = Vector3::repeat(2.0);
    calib.accel_scale = Vector3::repeat(4.0);
    let a = propagate_samples(&x0, &scaled, t0, t1, &calib, &opt).unwrap();
    let opt2 = PropagationOptions { noise: Some(ImuNoise { sigma_a: noise.sigma_a / 4.0, sigma_g: noise.sigma_g / 2.0, ..noise }), ..Default::default() };
    let b = propagate_samples(&x0, &samples, t0, t1, &ImuCalibration::identity(), &opt2).unwrap();
    assert!(state_diff(&a.state, &b.state) < 1e-12);
    assert!(cov_diff(&a.cov, &b.cov) < 1e-10);
    assert!(cov_diff(&a.cov, &base.cov) > 0.1);
}

/// The calibration model against VI-BA's own `boxPlus`, `boxMinus` and `getCompensatedImuMeasurementAndJac`.
#[test]
fn calibration_model_equals_viba() {
    let rec = read_records("viba_ref.txt");
    let (mut n, mut worst_state, mut worst_comp, mut worst_jac, mut worst_minus): (usize, f64, f64, f64, f64) = (0, 0.0, 0.0, 0.0, 0.0);
    for r in rec.iter().filter(|r| r.tag == "I") {
        let v = &r.v;
        let (c1, c2) = (&v[0..23], &v[23..46]);
        // VI-BA's error state: gyro bias, accelerometer bias, then the 17 entries of CalibVector
        let mut calib = ImuCalibration::identity();
        calib.box_plus(&CalibVector::from_column_slice(&c1[6..]));
        let first = calib.clone();
        calib.box_plus(&CalibVector::from_column_slice(&c2[6..]));
        let p = &v[46..];
        worst_state = worst_state
            .max((calib.gyro_scale - v3(p)).amax())
            .max((calib.accel_scale - v3(&p[3..])).amax())
            .max((calib.gyro_nonorth - m3_row_major(&p[6..])).amax())
            .max((calib.accel_nonorth - m3_row_major(&p[15..])).amax())
            .max((calib.dt_ref_accel - p[24]).abs())
            .max((calib.dt_ref_gyro - p[25]).abs());
        let (bg, ba) = (v3(&p[26..]), v3(&p[29..]));
        assert!((bg - (v3(c1) + v3(c2))).amax() < 1e-16 && (ba - (v3(&c1[3..]) + v3(&c2[3..]))).amax() < 1e-16);
        let m = &p[32..55];
        worst_minus = worst_minus.max((calib.box_minus(&first) - CalibVector::from_column_slice(&m[6..])).amax());
        let (wraw, araw) = (v3(&p[55..]), v3(&p[58..]));
        let (w, a, j) = calib.compensate_with_jacobian(&wraw, &araw);
        assert_eq!((w, a), calib.compensate(&wraw, &araw));
        worst_comp = worst_comp.max((w - bg - v3(&p[61..])).amax()).max((a - ba - v3(&p[64..])).amax());
        let jv = DMatrix::from_row_slice(6, 23, &p[67..67 + 138]);
        // VI-BA's Jacobian: minus identity by the biases, nothing by the time offsets, ours in between
        let mut bias = DMatrix::zeros(6, 6);
        bias.fill_diagonal(-1.0);
        assert_eq!(jv.columns(0, 6).into_owned(), bias);
        assert_eq!(jv.columns(21, 2).amax(), 0.0);
        let ours = DMatrix::from_fn(6, 15, |r, c| j[(r, c)]);
        worst_jac = worst_jac.max(rel_err(&jv.columns(6, 15).into_owned(), &ours));
        n += 1;
    }
    println!("VI-BA calibration model, {n} cases: boxPlus {worst_state:.2e}, boxMinus {worst_minus:.2e}, compensated signals {worst_comp:.2e}, Jacobian {worst_jac:.2e} (relative)");
    assert_eq!(n, 30);
    assert!(worst_state < 1e-14 && worst_minus < 1e-14 && worst_comp < 1e-13 && worst_jac < 1e-12);
}

#[test]
fn calibration_bookkeeping() {
    let mut rng = Rng(3);
    // box_minus undoes box_plus
    let base = random_calibration(&mut rng, 2e-3, -1e-3);
    let mut d = CalibVector::zeros();
    for i in 0..NUM_CALIB {
        d[i] = rng.sym(if i < 15 { 0.01 } else { 1e-3 });
    }
    let mut c = base.clone();
    c.box_plus(&d);
    assert!((c.box_minus(&base) - d).amax() < 1e-15);
    assert!((c.td() - (base.td() + d[TD_REF_IMU])).abs() < 1e-18);
    assert!((c.ta() - (base.ta() + d[TD_GYRO_ACCEL])).abs() < 1e-18);
    for r in 0..3 {
        assert!((c.gyro_nonorth.row(r).norm() - 1.0).abs() < 1e-15 && (c.accel_nonorth.row(r).norm() - 1.0).abs() < 1e-15);
    }
    assert_eq!((c.accel_nonorth[(1, 0)], c.accel_nonorth[(2, 0)], c.accel_nonorth[(2, 1)]), (0.0, 0.0, 0.0));

    // from the rectification matrices of a factory calibration (raw = M rectified + ..), and back
    let (mg, ma) = (c.gyro_matrix(), c.accel_matrix());
    let f = ImuCalibration::from_rectification(&mg, &ma, 4.1e-3, 3.1e-3).unwrap();
    assert!((f.gyro_matrix() - mg).amax() < 1e-15 && (f.accel_matrix() - ma).amax() < 1e-15);
    assert!((f.td() - 4.1e-3).abs() < 1e-18 && (f.ta() + 1e-3).abs() < 1e-17);
    let (w, a) = (rng.vec3(2.0), rng.vec3(10.0));
    let (wc, ac) = f.compensate(&(mg * w), &(ma * a));
    assert!((wc - w).amax() < 1e-14 && (ac - a).amax() < 1e-13);
    let mut lower = ma;
    lower[(2, 0)] = 1e-3;
    assert_eq!(ImuCalibration::from_rectification(&mg, &lower, 0.0, 0.0), Err(ImuError::BadMatrix));

    // the identity leaves the samples as they are, bit for bit
    assert_eq!(ImuCalibration::identity().compensate(&w, &a), (w, a));

    // masks
    let m = CalibMask::from_blocks(true, false, false, true, true, false);
    assert_eq!(m.indices(), vec![0, 1, 2, 12, 13, 14, 15]);
    assert_eq!(m.count(), 7);
    assert_eq!((CalibMask::all().count(), CalibMask::none().count()), (NUM_CALIB, 0));
    let jac = CalibJacobian::from_fn(|r, c| (r * 100 + c) as f64);
    let red = m.reduce(&jac);
    assert_eq!(red.shape(), (15, 7));
    assert_eq!(red[(4, 3)], 412.0);
    let full = m.expand(&[1.0, 2.0, 3.0, 4.0, 5.0, 6.0, 7.0]);
    assert_eq!((full[2], full[3], full[12], full[15], full[16]), (3.0, 0.0, 4.0, 7.0, 0.0));

    // boxplus / boxminus of the state
    let x = random_state(&mut rng);
    let mut e = NavError::zeros();
    for i in 0..15 {
        e[i] = rng.sym(0.3);
    }
    assert!((x.boxplus(&e).boxminus(&x) - e).amax() < 1e-14);
    // rotation logarithm near a half turn
    for ang in [3.0, std::f64::consts::PI - 1e-7, std::f64::consts::PI - 1e-10] {
        let w = Vector3::new(0.6, -0.48, 0.64) * ang;
        assert!((so3::log(&so3::exp(&w)) - w).amax() < 1e-6, "{ang}");
    }
    assert!((so3::jr_inv(&e.fixed_rows::<3>(3).into_owned()) * so3::jr(&e.fixed_rows::<3>(3).into_owned()) - Matrix3::identity()).amax() < 1e-14);
}

/// What the calibration and the two time offsets mean, on a simulated motion: an IMU with wrong scales, skewed
/// axes, biases and late stamps, read with the calibration that describes it, predicts the true motion; read
/// without, it does not. This fixes the signs: raw = S (true + bias), and a sample stamped t was taken at
/// t - dt_ref on the clock of the frames.
#[test]
fn calibration_and_time_offsets_recover_the_motion() {
    let mut rng = Rng(5);
    let m = Motion::new();
    let calib = random_calibration(&mut rng, 4.1e-3, -1.0e-3); // about Aria's factory offsets
    let (ba, bg) = (Vector3::new(0.05, -0.12, 0.04), Vector3::new(1.3e-3, 2e-4, -1.5e-3));
    let samples = m.samples(0.9, 1.5, 1000.0, &calib, &ba, &bg, &Matrix3::identity(), &Vector3::zeros(), &mut rng);
    let (t0, t1) = (1.0123, 1.2127);
    let truth = |t: f64| NavState { p: m.p(t), r: m.r(t), v: m.v(t), ba, bg };
    let opt = PropagationOptions { gravity: m.gravity, ..Default::default() };
    let err = |c: &ImuCalibration| {
        let y = propagate_samples(&truth(t0), &samples, t0, t1, c, &opt).unwrap().state;
        let d = y.boxminus(&truth(t1));
        (d.fixed_rows::<3>(0).norm(), d.fixed_rows::<3>(3).norm(), d.fixed_rows::<3>(6).norm())
    };
    let good = err(&calib);
    println!("simulated motion over 0.2 s, calibrated: position {:.2e} m, rotation {:.2e} rad, velocity {:.2e} m/s", good.0, good.1, good.2);
    assert!(good.0 < 2e-6 && good.1 < 2e-6 && good.2 < 2e-5, "{good:?}");
    // each part of the calibration matters: without it the prediction is off by much more
    let mut no_td = calib.clone();
    no_td.dt_ref_gyro -= 4.1e-3;
    no_td.dt_ref_accel -= 4.1e-3;
    let mut no_ta = calib.clone();
    no_ta.dt_ref_accel += 1.0e-3;
    let mut wrong_sign = calib.clone();
    wrong_sign.dt_ref_gyro -= 8.2e-3;
    wrong_sign.dt_ref_accel -= 8.2e-3;
    let mut no_matrix = ImuCalibration::identity();
    no_matrix.dt_ref_gyro = calib.dt_ref_gyro;
    no_matrix.dt_ref_accel = calib.dt_ref_accel;
    for (name, c) in [("no reference offset", &no_td), ("no gyro-accelerometer offset", &no_ta), ("offset of the wrong sign", &wrong_sign), ("no matrices", &no_matrix)] {
        let bad = err(c);
        println!("  {name:<30} position {:.2e} m, rotation {:.2e} rad, velocity {:.2e} m/s", bad.0, bad.1, bad.2);
        assert!(bad.0 > 20.0 * good.0 && bad.2 > 20.0 * good.2, "{name}: {bad:?}");
    }
    // the gyro rate at a frame
    let w = rate_at(&samples, t1, &calib, &bg).unwrap();
    assert!((w - m.omega(t1)).norm() < 1e-5);
    assert!(rate_at(&samples, 5.0, &calib, &bg).is_err());
}
