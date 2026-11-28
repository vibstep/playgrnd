//! Shared by the integration tests: a deterministic random generator, the error measure of the Jacobian checks,
//! the reader of the C++ reference files (tests/data, written by tests/cpp/run.sh) and a synthetic device motion.
#![allow(dead_code)]

use nalgebra::{DMatrix, Matrix3, SVector, Vector3};
use srif_models::imu::{ImuCalibration, ImuSample};
use srif_models::so3;

/// splitmix64 (the generator of the C++ harnesses).
pub struct Rng(pub u64);

impl Rng {
    /// Uniform in [0, 1).
    pub fn uniform(&mut self) -> f64 {
        self.0 = self.0.wrapping_add(0x9E3779B97F4A7C15);
        let mut z = self.0;
        z = (z ^ (z >> 30)).wrapping_mul(0xBF58476D1CE4E5B9);
        z = (z ^ (z >> 27)).wrapping_mul(0x94D049BB133111EB);
        z ^= z >> 31;
        (z >> 11) as f64 * (1.0 / 9007199254740992.0)
    }

    /// Uniform in [-s, s].
    pub fn sym(&mut self, s: f64) -> f64 {
        s * (2.0 * self.uniform() - 1.0)
    }

    /// Vector with entries uniform in [-s, s].
    pub fn vec3(&mut self, s: f64) -> Vector3<f64> {
        Vector3::new(self.sym(s), self.sym(s), self.sym(s))
    }
}

/// Relative error of an analytic Jacobian against a finite-difference one: the largest, over the columns, of
/// `|analytic - numeric|_max / max(|analytic column|_max, 1e-3 |analytic|_max)`. Each column (one variable) is
/// judged on its own scale; columns that are more than a thousand times smaller than the largest are judged
/// against that floor, where the finite differences have no relative accuracy left.
pub fn rel_err(analytic: &DMatrix<f64>, numeric: &DMatrix<f64>) -> f64 {
    assert_eq!(analytic.shape(), numeric.shape());
    let floor = 1e-3 * analytic.amax();
    let mut worst: f64 = 0.0;
    for c in 0..analytic.ncols() {
        let scale = analytic.column(c).amax().max(floor);
        let diff = (analytic.column(c) - numeric.column(c)).amax();
        if scale > 0.0 {
            worst = worst.max(diff / scale);
        } else {
            assert_eq!(diff, 0.0, "a zero Jacobian with a non-zero finite difference");
        }
    }
    worst
}

/// Central difference of fourth order (five-point stencil) of `f` at zero. With a step around 1e-3 on smooth
/// functions of order one its truncation and rounding errors are both near 1e-12, so that the comparison measures
/// the analytic Jacobian and not the finite difference.
pub fn stencil<const N: usize>(h: f64, f: impl Fn(f64) -> SVector<f64, N>) -> SVector<f64, N> {
    (8.0 * (f(h) - f(-h)) - (f(2.0 * h) - f(-2.0 * h))) / (12.0 * h)
}

/// The records of a reference file: (tag, numbers) per line; words that are not numbers are kept aside.
pub struct Record {
    pub tag: String,
    pub words: Vec<String>,
    pub v: Vec<f64>,
}

pub fn read_records(name: &str) -> Vec<Record> {
    let path = format!("{}/tests/data/{}", env!("CARGO_MANIFEST_DIR"), name);
    let text = std::fs::read_to_string(&path).unwrap_or_else(|e| panic!("{path}: {e} (run tests/cpp/run.sh)"));
    text.lines()
        .filter(|l| !l.trim().is_empty())
        .map(|l| {
            let mut it = l.split_whitespace();
            let tag = it.next().unwrap().to_string();
            let mut words = Vec::new();
            let mut v = Vec::new();
            for w in it {
                match w.parse::<f64>() {
                    Ok(x) => v.push(x),
                    Err(_) => words.push(w.to_string()),
                }
            }
            Record { tag, words, v }
        })
        .collect()
}

pub fn v3(s: &[f64]) -> Vector3<f64> {
    Vector3::new(s[0], s[1], s[2])
}

pub fn m3_row_major(s: &[f64]) -> Matrix3<f64> {
    Matrix3::new(s[0], s[1], s[2], s[3], s[4], s[5], s[6], s[7], s[8])
}

/// A smooth analytic motion of a device: position and orientation as sums of sinusoids (rates up to about
/// 2.5 rad/s, accelerations up to about 6 m/s^2).
pub struct Motion {
    pub gravity: Vector3<f64>,
}

impl Motion {
    pub fn new() -> Motion {
        Motion { gravity: Vector3::new(0.0, 0.0, -9.81) }
    }

    pub fn p(&self, t: f64) -> Vector3<f64> {
        Vector3::new(1.0 * (2.1 * t).sin(), 0.8 * (1.7 * t).cos(), 0.3 * (3.1 * t + 0.5).sin())
    }

    pub fn v(&self, t: f64) -> Vector3<f64> {
        Vector3::new(2.1 * (2.1 * t).cos(), -0.8 * 1.7 * (1.7 * t).sin(), 0.3 * 3.1 * (3.1 * t + 0.5).cos())
    }

    pub fn a(&self, t: f64) -> Vector3<f64> {
        Vector3::new(
            -2.1 * 2.1 * (2.1 * t).sin(),
            -0.8 * 1.7 * 1.7 * (1.7 * t).cos(),
            -0.3 * 3.1 * 3.1 * (3.1 * t + 0.5).sin(),
        )
    }

    /// Rotation world from body.
    pub fn r(&self, t: f64) -> Matrix3<f64> {
        so3::exp(&Vector3::new(0.3 * (3.9 * t).sin(), 0.4 * (2.7 * t + 0.3).cos(), 0.5 * (2.1 * t + 1.0).sin()))
    }

    /// Angular rate in body axes (central difference of the rotation, error about 1e-9 rad/s).
    pub fn omega(&self, t: f64) -> Vector3<f64> {
        let h = 1e-5;
        so3::log(&(self.r(t - h).transpose() * self.r(t + h))) / (2.0 * h)
    }

    pub fn omega_dot(&self, t: f64) -> Vector3<f64> {
        let h = 1e-4;
        (self.omega(t + h) - self.omega(t - h)) / (2.0 * h)
    }

    /// True rate and specific force of an IMU mounted at `r_e`, `l` in the body (`x_body = r_e x_imu + l`), in
    /// its own axes.
    pub fn imu_truth(&self, t: f64, r_e: &Matrix3<f64>, l: &Vector3<f64>) -> (Vector3<f64>, Vector3<f64>) {
        let (r, w) = (self.r(t), self.omega(t));
        let acc = self.a(t) + r * (self.omega_dot(t).cross(l) + w.cross(&w.cross(l)));
        (r_e.transpose() * w, r_e.transpose() * r.transpose() * (acc - self.gravity))
    }

    /// Raw samples of such an IMU with the given calibration and biases, stamped `from + k / rate` (with a small
    /// jitter): VI-BA's model, raw = S (true + bias), the gyro value of a sample stamped `s` taken at
    /// `s - dt_ref_gyro` and the accelerometer's at `s - dt_ref_accel`.
    #[allow(clippy::too_many_arguments)]
    pub fn samples(
        &self,
        from: f64,
        to: f64,
        rate: f64,
        calib: &ImuCalibration,
        ba: &Vector3<f64>,
        bg: &Vector3<f64>,
        r_e: &Matrix3<f64>,
        l: &Vector3<f64>,
        rng: &mut Rng,
    ) -> Vec<ImuSample> {
        let (sg, sa) = (calib.gyro_matrix(), calib.accel_matrix());
        let mut out = Vec::new();
        let mut s = from;
        while s < to {
            let (w, _) = self.imu_truth(s - calib.dt_ref_gyro, r_e, l);
            let (_, f) = self.imu_truth(s - calib.dt_ref_accel, r_e, l);
            out.push(ImuSample { t: s, gyro: sg * (w + bg), accel: sa * (f + ba) });
            s += (1.0 + rng.sym(0.03)) / rate;
        }
        out
    }
}

/// A calibration away from the identity: scales within 3 %, non-orthogonality within 0.02, the given offsets.
pub fn random_calibration(rng: &mut Rng, td: f64, ta: f64) -> ImuCalibration {
    use srif_models::imu::{CalibVector, TD_GYRO_ACCEL, TD_REF_IMU};
    let mut d = CalibVector::zeros();
    for i in 0..6 {
        d[i] = rng.sym(0.03);
    }
    for i in 6..15 {
        d[i] = rng.sym(0.02);
    }
    d[TD_REF_IMU] = td;
    d[TD_GYRO_ACCEL] = ta;
    let mut c = ImuCalibration::identity();
    c.box_plus(&d);
    c
}
