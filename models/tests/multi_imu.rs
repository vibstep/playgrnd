//! Tests of the second-IMU factor on synthetic data: a device with two IMUs of different rates, calibrations and
//! time offsets moves along an analytic trajectory; the factor vanishes at the truth and its Jacobians match
//! central differences.
//!
//! Run with `--nocapture` to see the measured errors.

mod common;

use common::{random_calibration, rel_err, stencil, Motion, Rng};
use nalgebra::{DMatrix, Matrix3, SMatrix, SVector, Vector3};
use srif_models::imu::{slice_samples, CalibVector, ImuNoise, ImuSample, NavState, PropagationOptions, NUM_CALIB, TD_REF_IMU};
use srif_models::multi_imu::{omega_prior, second_imu_factor, ImuExtrinsics, SecondImu, SecondImuFactor};
use srif_models::{priors, so3};

struct Scene {
    m: Motion,
    imu: SecondImu,
    samples: Vec<ImuSample>,
    t0: f64,
    t1: f64,
    opt: PropagationOptions,
}

/// The device of the tests: second IMU 13 cm to the side, turned by about 10 degrees, 800 Hz (Aria's imu-left),
/// its own scales, axes, biases and time offsets.
fn scene() -> Scene {
    let mut rng = Rng(21);
    let m = Motion::new();
    let imu = SecondImu {
        calib: random_calibration(&mut rng, 2.9e-3, -0.7e-3),
        ba: Vector3::new(-0.04, 0.09, 0.02),
        bg: Vector3::new(-2e-3, 1e-3, 5e-4),
        extrinsics: ImuExtrinsics { r: so3::exp(&Vector3::new(0.12, -0.1, 0.07)), t: Vector3::new(0.01, -0.13, 0.002) },
    };
    let samples = m.samples(0.4, 0.8, priors::IMU_LEFT_RATE, &imu.calib, &imu.ba, &imu.bg, &imu.extrinsics.r, &imu.extrinsics.t, &mut rng);
    let opt = PropagationOptions { gravity: m.gravity, noise: Some(priors::imu_noise(true)), ..Default::default() };
    Scene { m, imu, samples, t0: 0.5031, t1: 0.6534, opt }
}

impl Scene {
    fn body(&self, t: f64) -> NavState {
        // the biases of the body state are the body IMU's: the factor must not use them
        NavState { p: self.m.p(t), r: self.m.r(t), v: self.m.v(t), ba: Vector3::repeat(7.0), bg: Vector3::repeat(-7.0) }
    }

    fn factor(&self, a: &NavState, wa: &Vector3<f64>, b: &NavState, wb: &Vector3<f64>, imu: &SecondImu) -> SecondImuFactor {
        let segs = slice_samples(&self.samples, self.t0, self.t1, imu.calib.td(), imu.calib.ta()).unwrap();
        second_imu_factor(a, wa, b, wb, imu, &segs, &self.opt)
    }
}

fn parts(r: &SVector<f64, 9>) -> (f64, f64, f64) {
    (r.fixed_rows::<3>(0).norm(), r.fixed_rows::<3>(3).norm(), r.fixed_rows::<3>(6).norm())
}

#[test]
fn factor_vanishes_at_the_truth() {
    let s = scene();
    let (a, b) = (s.body(s.t0), s.body(s.t1));
    let (wa, wb) = (s.m.omega(s.t0), s.m.omega(s.t1));
    let f = s.factor(&a, &wa, &b, &wb, &s.imu);
    let good = parts(&f.residual);
    println!("second IMU over 0.15 s at the truth: position {:.2e} m, rotation {:.2e} rad, velocity {:.2e} m/s", good.0, good.1, good.2);
    assert!(good.0 < 2e-6 && good.1 < 2e-6 && good.2 < 2e-5, "{good:?}");

    // whitened, the residual at the truth is far below one sigma, and a wrong model is far above
    let l = f.sqrt_information().unwrap();
    assert!(((l * f.cov * l.transpose()) - SMatrix::<f64, 9, 9>::identity()).amax() < 1e-8);
    println!("  whitened: {:.3}", (l * f.residual).norm());
    assert!((l * f.residual).norm() < 0.3);
    let mut far = s.imu.clone();
    far.extrinsics.t += Vector3::new(0.0, 0.03, 0.0); // the lever arm 3 cm off
    let mut turned = s.imu.clone();
    turned.extrinsics.r *= so3::exp(&Vector3::new(0.0, 0.0, 0.02)); // the IMU turned by 1 degree
    let mut biased = s.imu.clone();
    biased.bg += Vector3::new(0.01, 0.0, 0.0);
    let mut late = s.imu.clone();
    late.calib.box_plus(&{
        let mut d = CalibVector::zeros();
        d[TD_REF_IMU] = 3e-3;
        d
    });
    for (name, imu) in [("lever arm 3 cm off", &far), ("turned by 1 degree", &turned), ("gyro bias 0.01 rad/s off", &biased), ("stamps 3 ms off", &late)] {
        let fb = s.factor(&a, &wa, &b, &wb, imu);
        let w = (fb.sqrt_information().unwrap() * fb.residual).norm();
        println!("  {name:<26} whitened residual {w:.1}");
        assert!(w > 5.0, "{name}: {w}");
    }
    // the rate of the body matters through the lever arm: without it the velocity of the IMU's frame is wrong
    let none = s.factor(&a, &Vector3::zeros(), &b, &Vector3::zeros(), &s.imu);
    assert!(parts(&none.residual).2 > 1e3 * good.2);
}

#[test]
fn jacobians_match_central_differences() {
    let s = scene();
    let mut rng = Rng(22);
    // away from the truth, so that the residual (its rotation part in particular) is not small
    let pert = |x: &NavState, rng: &mut Rng| {
        let mut e = SVector::<f64, 15>::zeros();
        for i in 0..9 {
            e[i] = rng.sym(if (3..6).contains(&i) { 0.2 } else { 0.05 });
        }
        x.boxplus(&e)
    };
    let (a, b) = (pert(&s.body(s.t0), &mut rng), pert(&s.body(s.t1), &mut rng));
    let (wa, wb) = (s.m.omega(s.t0) + rng.vec3(0.1), s.m.omega(s.t1) + rng.vec3(0.1));
    let f = s.factor(&a, &wa, &b, &wb, &s.imu);
    assert!(parts(&f.residual).1 > 0.05);
    let h = 1e-3;
    let res = |a: &NavState, wa: &Vector3<f64>, b: &NavState, wb: &Vector3<f64>, imu: &SecondImu| s.factor(a, wa, b, wb, imu).residual;
    // fourth-order differences with step h; plain central differences for the small steps of the time offsets,
    // in which the factor is only piecewise smooth
    let fd = |n: usize, h: f64, eval: &dyn Fn(usize, f64) -> SVector<f64, 9>| {
        let mut j = DMatrix::zeros(9, n);
        for c in 0..n {
            let d = if h < 1e-5 { (eval(c, h) - eval(c, -h)) / (2.0 * h) } else { stencil(h, |s| eval(c, s)) };
            j.set_column(c, &d);
        }
        j
    };
    let unit15 = |c: usize, h: f64| {
        let mut e = SVector::<f64, 15>::zeros();
        e[c] = h;
        e
    };
    let unit3 = |c: usize, h: f64| {
        let mut e = Vector3::zeros();
        e[c] = h;
        e
    };
    let dm = |m: &dyn Fn(usize, usize) -> f64, n: usize| DMatrix::from_fn(9, n, m);
    let mut report = Vec::new();
    report.push(("body state, earlier frame", rel_err(&dm(&|r, c| f.d_body_a[(r, c)], 9), &fd(9, h, &|c, h| res(&a.boxplus(&unit15(c, h)), &wa, &b, &wb, &s.imu)))));
    report.push(("body state, later frame", rel_err(&dm(&|r, c| f.d_body_b[(r, c)], 9), &fd(9, h, &|c, h| res(&a, &wa, &b.boxplus(&unit15(c, h)), &wb, &s.imu)))));
    report.push(("body rate, earlier frame", rel_err(&dm(&|r, c| f.d_omega_a[(r, c)], 3), &fd(3, h, &|c, h| res(&a, &(wa + unit3(c, h)), &b, &wb, &s.imu)))));
    report.push(("body rate, later frame", rel_err(&dm(&|r, c| f.d_omega_b[(r, c)], 3), &fd(3, h, &|c, h| res(&a, &wa, &b, &(wb + unit3(c, h)), &s.imu)))));
    report.push((
        "pose of the IMU in the body",
        rel_err(
            &dm(&|r, c| f.d_extrinsics[(r, c)], 6),
            &fd(6, h, &|c, h| {
                let mut imu = s.imu.clone();
                let mut e = SVector::<f64, 6>::zeros();
                e[c] = h;
                imu.extrinsics.box_plus(&e);
                res(&a, &wa, &b, &wb, &imu)
            }),
        ),
    ));
    report.push((
        "biases of the IMU",
        rel_err(
            &dm(&|r, c| f.d_bias[(r, c)], 6),
            &fd(6, h, &|c, h| {
                let mut imu = s.imu.clone();
                if c < 3 {
                    imu.ba[c] += h;
                } else {
                    imu.bg[c - 3] += h;
                }
                res(&a, &wa, &b, &wb, &imu)
            }),
        ),
    ));
    let cal = |from: usize, n: usize, h: f64| {
        rel_err(
            &DMatrix::from_fn(9, n, |r, c| f.d_calib[(r, from + c)]),
            &fd(n, h, &|c, h| {
                let mut imu = s.imu.clone();
                let mut e = CalibVector::zeros();
                e[from + c] = h;
                imu.calib.box_plus(&e);
                res(&a, &wa, &b, &wb, &imu)
            }),
        )
    };
    report.push(("scales and non-orthogonality", cal(0, 15, h)));
    report.push(("time offsets", cal(15, NUM_CALIB - 15, 1e-7)));
    for (name, e) in &report {
        println!("second-IMU factor Jacobian by {name:<30} worst relative error {e:.2e}");
    }
    for (name, e) in &report {
        assert!(*e < 1e-6, "{name}: {e:e}");
    }
    // the biases of the body state are not used
    let mut a2 = a.clone();
    a2.ba = Vector3::zeros();
    a2.bg = Vector3::zeros();
    assert_eq!(res(&a2, &wa, &b, &wb, &s.imu), f.residual);
}

#[test]
fn extrinsics_and_omega_prior() {
    let mut rng = Rng(23);
    let e = ImuExtrinsics { r: so3::exp(&rng.vec3(0.5)), t: rng.vec3(0.1) };
    // VI-BA's T_Imu_BodyImu and back
    let (r_ib, t_ib) = e.to_t_imu_body();
    let x_imu = rng.vec3(1.0);
    assert!((r_ib * (e.r * x_imu + e.t) + t_ib - x_imu).amax() < 1e-15);
    let back = ImuExtrinsics::from_t_imu_body(&r_ib, &t_ib);
    assert!((back.r - e.r).amax() < 1e-15 && (back.t - e.t).amax() < 1e-15);
    // box_minus undoes box_plus
    let mut d = SVector::<f64, 6>::zeros();
    for i in 0..6 {
        d[i] = rng.sym(0.1);
    }
    let mut moved = e.clone();
    moved.box_plus(&d);
    assert!((moved.box_minus(&e) - d).amax() < 1e-14);
    assert_eq!(ImuExtrinsics::identity().box_minus(&ImuExtrinsics::identity()).amax(), 0.0);
    // VI-BA's left-multiplicative error (upsilon, omega) of T_Imu_BodyImu is (dphi, dt) = (-omega, -R_e upsilon)
    // to first order
    let (ups, om) = (rng.vec3(1e-6), rng.vec3(1e-6));
    let (r2, t2) = (so3::exp(&om) * r_ib, so3::exp(&om) * t_ib + ups);
    let d2 = ImuExtrinsics::from_t_imu_body(&r2, &t2).box_minus(&e);
    assert!((d2.fixed_rows::<3>(0) + om).amax() < 1e-11 && (d2.fixed_rows::<3>(3) + e.r * ups).amax() < 1e-11);

    // the prior on the body rate: zero when the IMU's gyro, turned into the body, is the rate; Jacobians
    let (w, wi) = (rng.vec3(2.0), rng.vec3(2.0));
    let sigma = priors::OMEGA_PRIOR_SIGMA;
    let (res, jw, je) = omega_prior(&w, &wi, &e.r, sigma);
    assert!(omega_prior(&(e.r * wi), &wi, &e.r, sigma).0.amax() < 1e-15);
    assert_eq!(omega_prior(&w, &w, &Matrix3::identity(), sigma).0.amax(), 0.0);
    let h = 1e-6;
    for c in 0..3 {
        let mut u = Vector3::zeros();
        u[c] = h;
        let fd = (omega_prior(&(w + u), &wi, &e.r, sigma).0 - omega_prior(&(w - u), &wi, &e.r, sigma).0) / (2.0 * h);
        assert!((fd - jw.column(c)).amax() < 1e-8);
        let fd = (omega_prior(&w, &wi, &(e.r * so3::exp(&u)), sigma).0 - omega_prior(&w, &wi, &(e.r * so3::exp(&(-u))), sigma).0) / (2.0 * h);
        assert!((fd - je.column(c)).amax() < 1e-8);
    }
    assert!((res * sigma - (w - e.r * wi)).amax() < 1e-15);

    // noise of the two Aria IMUs as VI-BA has it
    let (right, left): (ImuNoise, ImuNoise) = (priors::imu_noise(false), priors::imu_noise(true));
    assert!(left.sigma_a > right.sigma_a && left.sigma_g > right.sigma_g);
}
