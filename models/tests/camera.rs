//! Tests of the camera models: Jacobians against central differences over the whole field of view, the inverse,
//! and equality with the two C++ references (the estimator's `photo::KB` and VI-BA's own projection code; the
//! reference values are in tests/data, written by tests/cpp/run.sh).
//!
//! Run with `--nocapture` to see the measured errors.

mod common;

use common::{read_records, rel_err, stencil, Record};
use nalgebra::{DMatrix, Vector2, Vector3};
use srif_models::camera::{Camera, CameraModel, CameraTiming};

/// One camera of each model: the Aria and TUM-VI calibrations in use where the model is theirs, typical values
/// otherwise; with the largest angle from the axis that the tests cover.
fn cameras() -> Vec<(Camera, f64)> {
    let rec = read_records("photo_ref.txt");
    let mut out = Vec::new();
    for r in rec.iter().filter(|r| r.tag == "C") {
        if r.words[0] == "aria" {
            let cam = Camera::from_aria_cal(&r.v).unwrap();
            out.push((Camera::new(CameraModel::Fisheye62, &cam.params()[..11]).unwrap(), 1.45));
            out.push((cam, 1.45)); // the field-of-view limit of photo.hpp for Aria
        } else {
            out.push((Camera::new(CameraModel::KannalaBrandtK3, &r.v).unwrap(), 1.75)); // photo.hpp: beyond 90 degrees
        }
    }
    let c = |m, p: &[f64], th| (Camera::new(m, p).unwrap(), th);
    out.push(c(CameraModel::Linear, &[500.0, 510.0, 320.0, 240.0], 1.4));
    out.push(c(CameraModel::Spherical, &[240.0, 241.0, 320.0, 240.0], 1.9));
    let radtan = [458.654, 457.296, 367.215, 248.375, -0.28340811, 0.07395907, 0.00019359, 1.76187114e-05, 0.002];
    out.push(c(CameraModel::PinholeRadTan, &radtan[..8], 1.0));
    out.push(c(CameraModel::PinholeRadTanK3, &radtan, 1.0));
    out.push(c(CameraModel::DoubleSphere, &[349.7, 349.8, 365.9, 249.3, -0.2706, 0.5899], 1.7));
    out.push(c(CameraModel::ExtendedUnified, &[460.76, 459.4, 365.8, 249.3, 0.5903, 1.127], 1.5));
    out.push(c(CameraModel::Unified, &[460.0, 459.0, 366.0, 249.0, 0.6], 1.7));
    out
}

/// Points over the field of view: on the axis, then rings up to and including the edge `th_max`.
fn field(th_max: f64) -> Vec<Vector3<f64>> {
    let mut pts = vec![Vector3::new(0.0, 0.0, 1.0), Vector3::new(0.0, 0.0, 4.2)];
    let rings = 48;
    for i in 1..=rings {
        let th = th_max * i as f64 / rings as f64;
        for j in 0..10 {
            let ph = 0.1 + 2.0 * std::f64::consts::PI * (j as f64 + 0.37 * i as f64) / 10.0;
            let d = [0.4, 1.0, 7.3][(i + j) % 3];
            pts.push(d * Vector3::new(th.sin() * ph.cos(), th.sin() * ph.sin(), th.cos()));
        }
    }
    pts
}

#[test]
fn jacobians_match_central_differences() {
    let mut worst_all: f64 = 0.0;
    for (cam, th_max) in cameras() {
        let n = cam.num_params();
        let (mut worst_q, mut worst_k): (f64, f64) = (0.0, 0.0);
        for q in field(th_max) {
            let pr = cam.project_with_jacobians(&q).expect("inside the field of view");
            assert_eq!(pr.pixel, cam.project(&q).unwrap(), "project and project_with_jacobians differ");
            // by the point
            let h = 1e-4 * q.norm();
            let mut fd = DMatrix::zeros(2, 3);
            for c in 0..3 {
                let mut e = Vector3::zeros();
                e[c] = 1.0;
                fd.set_column(c, &stencil(h, |s| cam.project(&(q + s * e)).unwrap()));
            }
            let an = DMatrix::from_fn(2, 3, |r, c| pr.d_point[(r, c)]);
            worst_q = worst_q.max(rel_err(&an, &fd));
            // by every intrinsic parameter
            let mut fd = DMatrix::zeros(2, n);
            for c in 0..n {
                let h = 1e-3 * cam.params()[c].abs().max(1.0);
                let d = stencil(h, |s| {
                    let mut moved = cam.clone();
                    moved.params_mut()[c] += s;
                    moved.project(&q).unwrap()
                });
                fd.set_column(c, &d);
            }
            let an = DMatrix::from_fn(2, n, |r, c| pr.d_params[(r, c)]);
            worst_k = worst_k.max(rel_err(&an, &fd));
            for c in n..srif_models::camera::MAX_PARAMS {
                assert_eq!(pr.d_params.column(c).amax(), 0.0);
            }
        }
        println!(
            "{:<24} up to {:5.1} deg: worst relative Jacobian error  point {:.2e}  intrinsics {:.2e}",
            cam.model().name(),
            th_max.to_degrees(),
            worst_q,
            worst_k
        );
        assert!(worst_q < 1e-6 && worst_k < 1e-6, "{:?}: {worst_q:e} {worst_k:e}", cam.model());
        worst_all = worst_all.max(worst_q).max(worst_k);
    }
    println!("worst relative Jacobian error over all models: {worst_all:.2e}");
}

#[test]
fn unproject_inverts_project() {
    for (cam, th_max) in cameras() {
        let mut worst: f64 = 0.0;
        for q in field(th_max) {
            let b = q.normalize();
            let px = cam.project(&q).unwrap();
            let back = cam.unproject(&px).unwrap_or_else(|| panic!("{:?}: no bearing for {px:?}", cam.model()));
            worst = worst.max((back - b).norm());
            assert!((back.norm() - 1.0).abs() < 1e-14);
        }
        println!("{:<24} worst |unproject(project(x)) - x| = {:.2e}", cam.model().name(), worst);
        assert!(worst < 1e-11, "{:?}: {worst:e}", cam.model());
    }
}

/// Equality with the estimator's C++ camera on random points, for the Aria and TUM-VI calibration files.
#[test]
fn equals_photo_hpp() {
    let rec = read_records("photo_ref.txt");
    let mut cam: Option<Camera> = None;
    let (mut worst_p, mut worst_j, mut worst_u): (f64, f64, f64) = (0.0, 0.0, 0.0);
    let (mut np, mut nj, mut nu, mut exact) = (0, 0, 0, 0);
    for r in &rec {
        match r.tag.as_str() {
            "C" => {
                cam = Some(if r.words[0] == "aria" {
                    Camera::from_aria_cal(&r.v).unwrap()
                } else {
                    Camera::new(CameraModel::KannalaBrandtK3, &r.v).unwrap()
                })
            }
            "P" => {
                let px = cam.as_ref().unwrap().project(&common::v3(&r.v)).unwrap();
                let d = (px - Vector2::new(r.v[3], r.v[4])).amax();
                worst_p = worst_p.max(d);
                np += 1;
                exact += (d == 0.0) as usize;
            }
            "J" => {
                let pr = cam.as_ref().unwrap().project_with_jacobians(&common::v3(&r.v)).unwrap();
                worst_p = worst_p.max((pr.pixel - Vector2::new(r.v[3], r.v[4])).amax());
                // relative to the size of the entry's column, as in the finite-difference test
                let an = DMatrix::from_fn(2, 3, |i, j| pr.d_point[(i, j)]);
                let rf = DMatrix::from_fn(2, 3, |i, j| r.v[5 + 3 * i + j]);
                worst_j = worst_j.max(rel_err(&rf, &an));
                let an = DMatrix::from_fn(2, 15, |i, j| pr.d_params[(i, j)]);
                let rf = DMatrix::from_fn(2, 15, |i, j| r.v[11 + 15 * i + j]);
                worst_j = worst_j.max(rel_err(&rf, &an));
                nj += 1;
            }
            "U" => {
                let b = cam.as_ref().unwrap().unproject(&Vector2::new(r.v[0], r.v[1])).unwrap();
                worst_u = worst_u.max((b - common::v3(&r.v[2..])).amax());
                nu += 1;
            }
            _ => panic!("unknown record {}", r.tag),
        }
    }
    println!("photo.hpp: {np} projections, worst pixel difference {worst_p:.2e} px ({exact} bit-identical)");
    println!("photo.hpp: {nj} Jacobians (Aria), worst relative difference {worst_j:.2e}");
    println!("photo.hpp: {nu} unprojections, worst bearing difference {worst_u:.2e}");
    assert!(np == 2400 && nj == 120 && nu == 800);
    assert!(worst_p <= 1e-12, "{worst_p:e}");
    assert!(worst_j <= 1e-12, "{worst_j:e}");
    assert!(worst_u <= 1e-12, "{worst_u:e}");
}

fn model_of(r: &Record) -> Camera {
    let m = CameraModel::from_name(&r.words[0]).unwrap_or_else(|| panic!("model {}", r.words[0]));
    let n = r.v[1] as usize;
    assert_eq!(n, m.num_params(), "{m:?}");
    Camera::new(m, &r.v[2..2 + n]).unwrap()
}

/// Equality with VI-BA's own code for every model it instantiates: pixel, both Jacobians (parameter order
/// included) and the direction of the unprojected ray.
#[test]
fn equals_viba() {
    let rec = read_records("viba_ref.txt");
    let mut cam: Option<(Camera, bool)> = None;
    let mut seen = Vec::new();
    let (mut worst_p, mut worst_j, mut worst_u): (f64, f64, f64) = (0.0, 0.0, 0.0);
    for r in &rec {
        match r.tag.as_str() {
            "M" => {
                let c = model_of(r);
                seen.push(c.model());
                cam = Some((c, r.v[0] != 0.0));
            }
            "P" => {
                let (c, has_jac) = cam.as_ref().unwrap();
                let n = c.num_params();
                let pr = c.project_with_jacobians(&common::v3(&r.v)).unwrap();
                let dp = (pr.pixel - Vector2::new(r.v[3], r.v[4])).amax();
                worst_p = worst_p.max(dp);
                assert!(dp <= 1e-11, "{:?}: pixel differs by {dp:e}", c.model());
                if *has_jac {
                    let an = DMatrix::from_fn(2, 3, |i, j| pr.d_point[(i, j)]);
                    let rf = DMatrix::from_fn(2, 3, |i, j| r.v[5 + 3 * i + j]);
                    let e1 = rel_err(&rf, &an);
                    let an = DMatrix::from_fn(2, n, |i, j| pr.d_params[(i, j)]);
                    let rf = DMatrix::from_fn(2, n, |i, j| r.v[11 + n * i + j]);
                    let e2 = rel_err(&rf, &an);
                    assert!(e1 <= 1e-10 && e2 <= 1e-10, "{:?}: Jacobians differ by {e1:e} {e2:e}", c.model());
                    worst_j = worst_j.max(e1).max(e2);
                }
                let ray = common::v3(&r.v[11 + 2 * n..]).normalize();
                let b = c.unproject(&Vector2::new(r.v[3], r.v[4])).unwrap();
                let du = (b - ray).amax();
                assert!(du <= 1e-9, "{:?}: bearing differs by {du:e}", c.model());
                worst_u = worst_u.max(du);
            }
            "I" => {}
            _ => panic!("unknown record {}", r.tag),
        }
    }
    assert_eq!(seen, CameraModel::ALL.to_vec(), "every model of VI-BA, in its order");
    println!("VI-BA: worst pixel difference {worst_p:.2e} px, Jacobians {worst_j:.2e} (relative), bearing {worst_u:.2e}");
}

#[test]
fn parameter_bookkeeping() {
    for m in CameraModel::ALL {
        assert_eq!(m.num_params(), m.num_projection_params() + m.num_distortion_params());
        assert_eq!(CameraModel::from_name(m.name()), Some(m));
        assert!(Camera::new(m, &vec![1.0; m.num_params() + 1]).is_err());
    }
    assert_eq!(CameraModel::Fisheye624.num_params(), 15);
    assert_eq!(CameraModel::from_name("kb4"), Some(CameraModel::KannalaBrandtK3));
    assert_eq!(CameraModel::from_name("Fisheye624"), Some(CameraModel::Fisheye624));
    assert_eq!(CameraModel::from_name("nothing"), None);

    // the estimated set: Aria camera with focal length, principal point and the first radial coefficient
    let (mut cam, _) = cameras().into_iter().find(|(c, _)| c.model() == CameraModel::Fisheye624).unwrap();
    assert_eq!(cam.num_estimated(), 0);
    cam.set_estimated(&[true, true, true, true]);
    assert_eq!(cam.estimated_indices(), vec![0, 1, 2, 3]);
    let q = Vector3::new(0.3, -0.2, 1.0);
    let pr = cam.project_with_jacobians(&q).unwrap();
    let red = cam.reduce(&pr.d_params);
    assert_eq!(red.shape(), (2, 4));
    assert_eq!(red[(1, 3)], pr.d_params[(1, 3)]);
    // an increment of the estimated parameters moves the pixel as the reduced Jacobian says
    let reference = cam.clone();
    let delta = [0.01, -0.02, 0.03, 1e-5];
    cam.box_plus(&delta);
    assert_eq!(cam.box_minus(&reference).len(), 4);
    for (a, b) in cam.box_minus(&reference).iter().zip(delta) {
        assert!((a - b).abs() < 1e-12);
    }
    let moved = cam.project(&q).unwrap() - pr.pixel;
    let lin = &red * nalgebra::DVector::from_column_slice(&delta);
    assert!((moved - Vector2::new(lin[0], lin[1])).amax() < 1e-7); // (second order in the increments)
    cam.set_all_estimated(true);
    assert_eq!(cam.num_estimated(), 15);
    cam.set_all_estimated(false);
    assert_eq!(cam.num_estimated(), 0);

    // outside the domain
    let lin = Camera::new(CameraModel::Linear, &[500.0, 500.0, 320.0, 240.0]).unwrap();
    assert!(lin.project(&Vector3::new(0.1, 0.1, -1.0)).is_none());
    assert!(reference.project(&Vector3::new(0.0, 0.0, -1.0)).is_none());

    // exposure timing: VI-BA's formula
    let t = CameraTiming { readout_time: 0.016, time_offset: 0.002 };
    let (dt, d) = t.shift(120.0, 480.0);
    assert!((dt - (0.016 * (120.0 / 480.0 - 0.5) - 0.002)).abs() < 1e-18);
    assert_eq!(d, [-0.25, -1.0]);
}
