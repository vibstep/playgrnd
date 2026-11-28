//! Camera projection models with Jacobians by the point and by every intrinsic parameter.
//!
//! The models, their parameter order and their formulas are those of the bundle adjuster VI-BA
//! (`lib/calibration/CameraProjection.h` and `lib/calibration/projections/*.h`, themselves derived from
//! projectaria_tools):
//!
//! | model | parameters |
//! |---|---|
//! | `Linear` | fx, fy, cx, cy |
//! | `Spherical` | fx, fy, cx, cy |
//! | `KannalaBrandtK3` | fx, fy, cx, cy, k0, k1, k2, k3 |
//! | `Fisheye624` (Aria "FisheyeRadTanThinPrism") | f, cx, cy, k0..k5, p0, p1, s0..s3 |
//! | `Fisheye62` | f, cx, cy, k0..k5, p0, p1 |
//! | `PinholeRadTan` | fx, fy, cx, cy, k1, k2, p1, p2 |
//! | `PinholeRadTanK3` | fx, fy, cx, cy, k1, k2, p1, p2, k3 |
//! | `DoubleSphere` | fx, fy, cx, cy, xi, alpha |
//! | `ExtendedUnified` | fx, fy, cx, cy, alpha, beta |
//! | `Unified` | fx, fy, cx, cy, alpha |
//!
//! Conventions: the point is given in the camera frame, z along the optical axis; only its direction matters (a
//! bearing or a metric point give the same pixel). Pixel (0, 0) is the centre of the top-left pixel.
//!
//! Differences from VI-BA, all outside the region where both are defined:
//! - the fisheye models (`Spherical`, `KannalaBrandtK3`, `Fisheye624`, `Fisheye62`) take the angle from the axis as
//!   `atan2(|xy|, z)`, as the estimator's `photo.hpp` does. VI-BA's Fisheye624 uses `atan(|xy| / z)`, which is the
//!   same for z > 0 and mirrors the point through the centre for z < 0; here the projection continues smoothly
//!   beyond 90 degrees instead.
//! - `unproject` returns a unit bearing (VI-BA returns an un-normalized ray with z = 1, which cannot represent
//!   directions at or beyond 90 degrees from the axis).
//! - `Spherical` has Jacobians (VI-BA throws when they are requested).
//! - No image-size or field-of-view check is made: the caller applies its own limit (VI-BA's visual factor refuses
//!   z < 1e-6 for every model; here only the models that divide by z do).

use nalgebra::{DMatrix, Matrix2, Matrix2x3, SMatrix, Vector2, Vector3};

/// Largest number of intrinsic parameters of any model (Fisheye624).
pub const MAX_PARAMS: usize = 15;

/// Jacobian of the pixel by the intrinsic parameters, in the model's parameter order; columns beyond
/// `num_params()` are zero.
pub type ParamJacobian = SMatrix<f64, 2, MAX_PARAMS>;

/// Iteration limit of the Newton solves of `unproject` (VI-BA: `CameraNewtonsMethod::kMaxIterations`).
const NEWTON_MAX_ITER: usize = 50;
/// A Newton solve stops when its step falls below this (VI-BA stops at 1e-7 and relies on the quadratic
/// convergence of that last step; one more iteration is taken here).
const NEWTON_STEP_TOL: f64 = 1e-12;
/// Perspective models refuse points with z below this (VI-BA: `CameraModelParam::project`).
const MIN_Z: f64 = 1e-6;

/// The projection models of VI-BA (`calibration::CameraProjection::ModelType`).
#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash)]
pub enum CameraModel {
    /// Pinhole: `u = fx x / z + cx`.
    Linear,
    /// Equidistant without distortion: `u = fx theta x / |xy| + cx`.
    Spherical,
    /// Kannala-Brandt with four coefficients: `r_d = theta (1 + k0 theta^2 + .. + k3 theta^8)`.
    KannalaBrandtK3,
    /// Aria fisheye: six radial coefficients, tangential (p0, p1) and thin-prism (s0..s3) terms, one focal length.
    Fisheye624,
    /// As `Fisheye624` without the thin-prism terms.
    Fisheye62,
    /// Pinhole with radial-tangential (Brown-Conrady) distortion, coefficient order of OpenCV: k1, k2, p1, p2.
    PinholeRadTan,
    /// The same with a third radial coefficient: k1, k2, p1, p2, k3.
    PinholeRadTanK3,
    /// Double sphere (Usenko et al. 2018).
    DoubleSphere,
    /// Extended unified camera model.
    ExtendedUnified,
    /// Unified camera model, Basalt's parametrization.
    Unified,
}

impl CameraModel {
    /// Every model, in VI-BA's order.
    pub const ALL: [CameraModel; 10] = [
        CameraModel::Linear,
        CameraModel::Spherical,
        CameraModel::KannalaBrandtK3,
        CameraModel::Fisheye624,
        CameraModel::Fisheye62,
        CameraModel::PinholeRadTan,
        CameraModel::PinholeRadTanK3,
        CameraModel::DoubleSphere,
        CameraModel::ExtendedUnified,
        CameraModel::Unified,
    ];

    /// Number of intrinsic parameters.
    pub fn num_params(self) -> usize {
        self.param_names().len()
    }

    /// Number of projection parameters (focal lengths and principal point): 3 for the single-focal Aria models,
    /// 4 otherwise. They come first in the parameter vector.
    pub fn num_projection_params(self) -> usize {
        match self {
            CameraModel::Fisheye624 | CameraModel::Fisheye62 => 3,
            _ => 4,
        }
    }

    /// Number of distortion parameters (everything after the projection parameters).
    pub fn num_distortion_params(self) -> usize {
        self.num_params() - self.num_projection_params()
    }

    /// Names of the parameters, in order.
    pub fn param_names(self) -> &'static [&'static str] {
        match self {
            CameraModel::Linear | CameraModel::Spherical => &["fx", "fy", "cx", "cy"],
            CameraModel::KannalaBrandtK3 => &["fx", "fy", "cx", "cy", "k0", "k1", "k2", "k3"],
            CameraModel::Fisheye624 => &[
                "f", "cx", "cy", "k0", "k1", "k2", "k3", "k4", "k5", "p0", "p1", "s0", "s1", "s2", "s3",
            ],
            CameraModel::Fisheye62 => &["f", "cx", "cy", "k0", "k1", "k2", "k3", "k4", "k5", "p0", "p1"],
            CameraModel::PinholeRadTan => &["fx", "fy", "cx", "cy", "k1", "k2", "p1", "p2"],
            CameraModel::PinholeRadTanK3 => &["fx", "fy", "cx", "cy", "k1", "k2", "p1", "p2", "k3"],
            CameraModel::DoubleSphere => &["fx", "fy", "cx", "cy", "xi", "alpha"],
            CameraModel::ExtendedUnified => &["fx", "fy", "cx", "cy", "alpha", "beta"],
            CameraModel::Unified => &["fx", "fy", "cx", "cy", "alpha"],
        }
    }

    /// Name used in calibration files (VI-BA `modelTypeToString`).
    pub fn name(self) -> &'static str {
        match self {
            CameraModel::Linear => "Linear",
            CameraModel::Spherical => "Spherical",
            CameraModel::KannalaBrandtK3 => "KannalaBrandtK3",
            CameraModel::Fisheye624 => "FisheyeRadTanThinPrism",
            CameraModel::Fisheye62 => "Fisheye62",
            CameraModel::PinholeRadTan => "PinholeRadTan",
            CameraModel::PinholeRadTanK3 => "PinholeRadTanK3",
            CameraModel::DoubleSphere => "DoubleSphere",
            CameraModel::ExtendedUnified => "ExtendedUnified",
            CameraModel::Unified => "Unified",
        }
    }

    /// Model of a name, case-insensitive, with the aliases VI-BA accepts (`modelTypeFromString`).
    pub fn from_name(name: &str) -> Option<CameraModel> {
        let key = name.to_ascii_lowercase();
        for m in CameraModel::ALL {
            if m.name().to_ascii_lowercase() == key {
                return Some(m);
            }
        }
        Some(match key.as_str() {
            "fisheye624" => CameraModel::Fisheye624,
            "pinhole" => CameraModel::Linear,
            "kannalabrandt" | "kannalabrandt4" | "kb4" | "equidistant" => CameraModel::KannalaBrandtK3,
            "radtan" | "pinholeradtan4" => CameraModel::PinholeRadTan,
            "pinholeradtan5" => CameraModel::PinholeRadTanK3,
            "ds" => CameraModel::DoubleSphere,
            "eucm" => CameraModel::ExtendedUnified,
            "ucm" => CameraModel::Unified,
            _ => return None,
        })
    }
}

/// Why a camera could not be built.
#[derive(Clone, Debug, PartialEq, Eq)]
pub enum CameraError {
    /// The parameter slice does not have the length the model needs.
    ParamCount { model: CameraModel, expected: usize, got: usize },
}

impl std::fmt::Display for CameraError {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        match self {
            CameraError::ParamCount { model, expected, got } => {
                write!(f, "camera model {} expects {} parameters, got {}", model.name(), expected, got)
            }
        }
    }
}

impl std::error::Error for CameraError {}

/// A pixel with its Jacobians.
#[derive(Clone, Debug, PartialEq)]
pub struct Projection {
    /// The pixel.
    pub pixel: Vector2<f64>,
    /// Jacobian of the pixel by the camera-frame point.
    pub d_point: Matrix2x3<f64>,
    /// Jacobian of the pixel by all intrinsic parameters (see [`ParamJacobian`]).
    pub d_params: ParamJacobian,
}

/// A camera: a model, its parameter vector and the set of parameters that are estimated.
///
/// The filter holds this type without knowing the model. The estimated set only affects [`Camera::reduce`],
/// [`Camera::box_plus`] and [`Camera::box_minus`]; by default no parameter is estimated.
#[derive(Clone, Debug, PartialEq)]
pub struct Camera {
    model: CameraModel,
    params: [f64; MAX_PARAMS],
    estimated: u32,
}

impl Camera {
    /// Camera of the given model; `params` in the model's order (see the module table).
    pub fn new(model: CameraModel, params: &[f64]) -> Result<Camera, CameraError> {
        let n = model.num_params();
        if params.len() != n {
            return Err(CameraError::ParamCount { model, expected: n, got: params.len() });
        }
        let mut p = [0.0; MAX_PARAMS];
        p[..n].copy_from_slice(params);
        Ok(Camera { model, params: p, estimated: 0 })
    }

    /// Aria camera from a line of the estimator's `aria_cal.txt`: `fx fy cx cy k0..k5 p0 p1 s0..s3` (16 numbers,
    /// fx = fy; fy is dropped).
    pub fn from_aria_cal(v: &[f64]) -> Result<Camera, CameraError> {
        if v.len() != 16 {
            return Err(CameraError::ParamCount { model: CameraModel::Fisheye624, expected: 16, got: v.len() });
        }
        let mut p = [0.0; MAX_PARAMS];
        p[0] = v[0];
        p[1..].copy_from_slice(&v[2..]);
        Camera::new(CameraModel::Fisheye624, &p)
    }

    /// The model.
    pub fn model(&self) -> CameraModel {
        self.model
    }

    /// Number of intrinsic parameters.
    pub fn num_params(&self) -> usize {
        self.model.num_params()
    }

    /// The parameter vector.
    pub fn params(&self) -> &[f64] {
        &self.params[..self.num_params()]
    }

    /// The parameter vector, writable.
    pub fn params_mut(&mut self) -> &mut [f64] {
        let n = self.num_params();
        &mut self.params[..n]
    }

    /// Pixel of a camera-frame point; `None` where the model is not defined (z < 1e-6 for the models that divide
    /// by z, a non-positive denominator for the unified family, the backward axis for the fisheye models).
    pub fn project(&self, point: &Vector3<f64>) -> Option<Vector2<f64>> {
        eval(self.model, &self.params, point, false).map(|e| e.pixel)
    }

    /// Pixel with its Jacobians by the point and by all intrinsic parameters (analytic). Same pixel, bit for bit,
    /// as [`Camera::project`].
    pub fn project_with_jacobians(&self, point: &Vector3<f64>) -> Option<Projection> {
        eval(self.model, &self.params, point, true)
    }

    /// Unit bearing of a pixel. Newton iterations where the model has no closed-form inverse, as in the references;
    /// `None` when they do not converge or the pixel is outside the domain of the model.
    pub fn unproject(&self, pixel: &Vector2<f64>) -> Option<Vector3<f64>> {
        unproject(self.model, &self.params, pixel)
    }

    /// Chooses the estimated parameters: `mask[i]` for parameter `i` (a shorter mask leaves the rest fixed).
    pub fn set_estimated(&mut self, mask: &[bool]) {
        self.estimated = 0;
        for (i, &m) in mask.iter().enumerate().take(self.num_params()) {
            if m {
                self.estimated |= 1 << i;
            }
        }
    }

    /// Estimates every parameter (VI-BA's behaviour) or none.
    pub fn set_all_estimated(&mut self, on: bool) {
        self.estimated = if on { (1u32 << self.num_params()) - 1 } else { 0 };
    }

    /// Whether parameter `i` is estimated.
    pub fn is_estimated(&self, i: usize) -> bool {
        i < self.num_params() && self.estimated & (1 << i) != 0
    }

    /// Number of estimated parameters.
    pub fn num_estimated(&self) -> usize {
        self.estimated.count_ones() as usize
    }

    /// Indices of the estimated parameters, increasing: the columns of the reduced Jacobian.
    pub fn estimated_indices(&self) -> Vec<usize> {
        (0..self.num_params()).filter(|&i| self.is_estimated(i)).collect()
    }

    /// The columns of a full parameter Jacobian that belong to estimated parameters (2 x `num_estimated()`).
    pub fn reduce(&self, d_params: &ParamJacobian) -> DMatrix<f64> {
        let idx = self.estimated_indices();
        let mut out = DMatrix::zeros(2, idx.len());
        for (c, &i) in idx.iter().enumerate() {
            out[(0, c)] = d_params[(0, i)];
            out[(1, c)] = d_params[(1, i)];
        }
        out
    }

    /// Adds `delta` (one entry per estimated parameter, in the order of `estimated_indices()`) to the parameters.
    /// The parameters are plain additive increments, as in VI-BA.
    pub fn box_plus(&mut self, delta: &[f64]) {
        assert_eq!(delta.len(), self.num_estimated(), "one increment per estimated parameter");
        for (c, i) in self.estimated_indices().into_iter().enumerate() {
            self.params[i] += delta[c];
        }
    }

    /// Difference to `reference` over the estimated parameters: what `box_plus` needs to get from `reference` to
    /// `self`.
    pub fn box_minus(&self, reference: &Camera) -> Vec<f64> {
        assert_eq!(self.model, reference.model, "cameras of different models");
        self.estimated_indices().into_iter().map(|i| self.params[i] - reference.params[i]).collect()
    }
}

/// Exposure timing of a camera relative to the timestamp of its frame (VI-BA: `CameraModelParam`, the two optional
/// extra parameters after the intrinsics, used by `RollingShutterVisualFactor`).
///
/// A pixel in image row `row` is exposed at `frame time + shift(row)`,
/// `shift = readout_time (row / image_height - 0.5) - time_offset`; the pose used for its residual is the body
/// pose at that time. Both are zero and not estimated for the global-shutter Aria SLAM cameras (VI-BA defaults
/// `estimateReadoutTime = estimateTimeOffset = false`).
#[derive(Clone, Copy, Debug, PartialEq, Default)]
pub struct CameraTiming {
    /// Rolling-shutter readout time of the whole image (s).
    pub readout_time: f64,
    /// Time offset device-camera (s): the image stamped `t` was exposed at `t - time_offset`.
    pub time_offset: f64,
}

impl CameraTiming {
    /// Time shift of an image row (s) and its derivatives by `(readout_time, time_offset)`.
    pub fn shift(&self, row: f64, image_height: f64) -> (f64, [f64; 2]) {
        let factor = row / image_height - 0.5;
        (self.readout_time * factor - self.time_offset, [factor, -1.0])
    }
}

// ---------------------------------------------------------------------------------------------------------------
// projection

/// `theta (1 + sum k_i theta^(2i+2))` and its derivative by theta.
fn rad_poly(th: f64, k: &[f64]) -> (f64, f64) {
    let t2 = th * th;
    let (mut a, mut da, mut p) = (1.0, 1.0, t2);
    for (i, &ki) in k.iter().enumerate() {
        a += ki * p;
        da += (2 * i + 3) as f64 * ki * p;
        p *= t2;
    }
    (th * a, da)
}

/// Radial (equidistant) part shared by the fisheye models: `xr = r_d(theta) (x, y) / |xy|`.
struct Radial {
    xr: Vector2<f64>,
    /// unit vector (x, y) / |xy|
    e: Vector2<f64>,
    th: f64,
    /// d xr / d point (only filled when requested)
    d_point: Matrix2x3<f64>,
}

fn radial(q: &Vector3<f64>, k: &[f64], jac: bool) -> Option<Radial> {
    let r = q.x.hypot(q.y);
    let th = r.atan2(q.z);
    let (rd, drd) = rad_poly(th, k);
    let mut d_point = Matrix2x3::zeros();
    if r > 1e-12 {
        let s = rd / r;
        let e = Vector2::new(q.x / r, q.y / r);
        if jac {
            let n2 = r * r + q.z * q.z;
            let ee = e * e.transpose();
            let dxy = s * (Matrix2::identity() - ee) + (drd * q.z / n2) * ee;
            d_point.fixed_view_mut::<2, 2>(0, 0).copy_from(&dxy);
            d_point.set_column(2, &(-(drd * r / n2) * e));
        }
        Some(Radial { xr: Vector2::new(s * q.x, s * q.y), e, th, d_point })
    } else {
        // on the axis: r_d / r -> 1 / z in front of the camera; behind it the direction is undefined
        if q.z <= 0.0 {
            return None;
        }
        let s = 1.0 / q.z;
        if jac {
            d_point[(0, 0)] = s;
            d_point[(1, 1)] = s;
        }
        Some(Radial { xr: Vector2::new(s * q.x, s * q.y), e: Vector2::new(1.0, 0.0), th, d_point })
    }
}

/// Tangential and thin-prism distortion of the Aria models: `u = xr + 2 (xr.p) xr + |xr|^2 p + (s0 r2 + s1 r4,
/// s2 r2 + s3 r4)`, with its Jacobian by `xr`.
fn tan_prism(xr: &Vector2<f64>, p: &[f64], s: &[f64]) -> (Vector2<f64>, Matrix2<f64>) {
    let (x, y) = (xr.x, xr.y);
    let r2 = x * x + y * y;
    let r4 = r2 * r2;
    let tp = 2.0 * (x * p[0] + y * p[1]);
    let (s0, s1, s2, s3) = if s.is_empty() { (0.0, 0.0, 0.0, 0.0) } else { (s[0], s[1], s[2], s[3]) };
    let u = Vector2::new(
        x + tp * x + r2 * p[0] + s0 * r2 + s1 * r4,
        y + tp * y + r2 * p[1] + s2 * r2 + s3 * r4,
    );
    let off = 2.0 * (x * p[1] + y * p[0]);
    let t1 = 2.0 * (s0 + 2.0 * s1 * r2);
    let t2 = 2.0 * (s2 + 2.0 * s3 * r2);
    let j = Matrix2::new(
        1.0 + 6.0 * x * p[0] + 2.0 * y * p[1] + x * t1,
        off + y * t1,
        off + x * t2,
        1.0 + 6.0 * y * p[1] + 2.0 * x * p[0] + y * t2,
    );
    (u, j)
}

/// Radial-tangential distortion of the pinhole models and its Jacobian by (a, b).
fn rad_tan(a: f64, b: f64, k1: f64, k2: f64, p1: f64, p2: f64, k3: f64) -> (Vector2<f64>, Matrix2<f64>) {
    let r2 = a * a + b * b;
    let radial = 1.0 + r2 * (k1 + r2 * (k2 + r2 * k3));
    let d = Vector2::new(
        a * radial + 2.0 * p1 * a * b + p2 * (r2 + 2.0 * a * a),
        b * radial + p1 * (r2 + 2.0 * b * b) + 2.0 * p2 * a * b,
    );
    let dr = k1 + r2 * (2.0 * k2 + 3.0 * k3 * r2);
    let cross = 2.0 * a * b * dr + 2.0 * p1 * a + 2.0 * p2 * b;
    let j = Matrix2::new(
        radial + 2.0 * a * a * dr + 2.0 * p1 * b + 6.0 * p2 * a,
        cross,
        cross,
        radial + 2.0 * b * b * dr + 6.0 * p1 * b + 2.0 * p2 * a,
    );
    (d, j)
}

fn eval(model: CameraModel, k: &[f64; MAX_PARAMS], q: &Vector3<f64>, jac: bool) -> Option<Projection> {
    let mut dq = Matrix2x3::zeros();
    let mut dk = ParamJacobian::zeros();
    let pixel;
    match model {
        CameraModel::Linear => {
            if q.z < MIN_Z {
                return None;
            }
            let zi = 1.0 / q.z;
            let (a, b) = (q.x * zi, q.y * zi);
            pixel = Vector2::new(k[0] * a + k[2], k[1] * b + k[3]);
            if jac {
                dq = Matrix2x3::new(k[0] * zi, 0.0, -k[0] * a * zi, 0.0, k[1] * zi, -k[1] * b * zi);
                dk[(0, 0)] = a;
                dk[(1, 1)] = b;
                dk[(0, 2)] = 1.0;
                dk[(1, 3)] = 1.0;
            }
        }
        CameraModel::Spherical | CameraModel::KannalaBrandtK3 => {
            let nk = if model == CameraModel::Spherical { 0 } else { 4 };
            let rr = radial(q, &k[4..4 + nk], jac)?;
            pixel = Vector2::new(k[0] * rr.xr.x + k[2], k[1] * rr.xr.y + k[3]);
            if jac {
                dq = Matrix2::new(k[0], 0.0, 0.0, k[1]) * rr.d_point;
                dk[(0, 0)] = rr.xr.x;
                dk[(1, 1)] = rr.xr.y;
                dk[(0, 2)] = 1.0;
                dk[(1, 3)] = 1.0;
                let mut p = rr.th * rr.th * rr.th;
                for i in 0..nk {
                    dk[(0, 4 + i)] = k[0] * rr.e.x * p;
                    dk[(1, 4 + i)] = k[1] * rr.e.y * p;
                    p *= rr.th * rr.th;
                }
            }
        }
        CameraModel::Fisheye624 | CameraModel::Fisheye62 => {
            let ns = if model == CameraModel::Fisheye624 { 4 } else { 0 };
            let f = k[0];
            let rr = radial(q, &k[3..9], jac)?;
            let (u, jd) = tan_prism(&rr.xr, &k[9..11], &k[11..11 + ns]);
            pixel = Vector2::new(f * u.x + k[1], f * u.y + k[2]);
            if jac {
                dq = f * jd * rr.d_point;
                dk.set_column(0, &u);
                dk[(0, 1)] = 1.0;
                dk[(1, 2)] = 1.0;
                let t = f * (jd * rr.e);
                let mut p = rr.th * rr.th * rr.th;
                for i in 0..6 {
                    dk.set_column(3 + i, &(p * t));
                    p *= rr.th * rr.th;
                }
                let r2 = rr.xr.norm_squared();
                let dp = f * (2.0 * rr.xr * rr.xr.transpose() + r2 * Matrix2::identity());
                dk.fixed_view_mut::<2, 2>(0, 9).copy_from(&dp);
                if ns == 4 {
                    dk[(0, 11)] = f * r2;
                    dk[(0, 12)] = f * r2 * r2;
                    dk[(1, 13)] = f * r2;
                    dk[(1, 14)] = f * r2 * r2;
                }
            }
        }
        CameraModel::PinholeRadTan | CameraModel::PinholeRadTanK3 => {
            if q.z < MIN_Z {
                return None;
            }
            let k3 = if model == CameraModel::PinholeRadTanK3 { k[8] } else { 0.0 };
            let (fx, fy) = (k[0], k[1]);
            let zi = 1.0 / q.z;
            let (a, b) = (q.x * zi, q.y * zi);
            let (d, jd) = rad_tan(a, b, k[4], k[5], k[6], k[7], k3);
            pixel = Vector2::new(fx * d.x + k[2], fy * d.y + k[3]);
            if jac {
                let jab = Matrix2x3::new(zi, 0.0, -a * zi, 0.0, zi, -b * zi);
                dq = Matrix2::new(fx, 0.0, 0.0, fy) * jd * jab;
                let r2 = a * a + b * b;
                let r4 = r2 * r2;
                dk[(0, 0)] = d.x;
                dk[(1, 1)] = d.y;
                dk[(0, 2)] = 1.0;
                dk[(1, 3)] = 1.0;
                dk[(0, 4)] = fx * a * r2;
                dk[(1, 4)] = fy * b * r2;
                dk[(0, 5)] = fx * a * r4;
                dk[(1, 5)] = fy * b * r4;
                dk[(0, 6)] = fx * 2.0 * a * b;
                dk[(1, 6)] = fy * (r2 + 2.0 * b * b);
                dk[(0, 7)] = fx * (r2 + 2.0 * a * a);
                dk[(1, 7)] = fy * 2.0 * a * b;
                if model == CameraModel::PinholeRadTanK3 {
                    dk[(0, 8)] = fx * a * r4 * r2;
                    dk[(1, 8)] = fy * b * r4 * r2;
                }
            }
        }
        CameraModel::DoubleSphere | CameraModel::ExtendedUnified | CameraModel::Unified => {
            // u = fx x / den + cx with a model-specific denominator; dden_dq by the point, dden_dm by the model
            // parameters after fx, fy, cx, cy
            let xy2 = q.x * q.x + q.y * q.y;
            let den;
            let mut dden_dq = [0.0; 3];
            let mut dden_dm = [0.0; 2];
            let nm;
            match model {
                CameraModel::DoubleSphere => {
                    let (xi, alpha) = (k[4], k[5]);
                    let d1 = (xy2 + q.z * q.z).sqrt();
                    let zeta = xi * d1 + q.z;
                    let d2 = (xy2 + zeta * zeta).sqrt();
                    den = alpha * d2 + (1.0 - alpha) * zeta;
                    nm = 2;
                    if jac {
                        let dzeta = [xi / d1 * q.x, xi / d1 * q.y, xi / d1 * q.z + 1.0];
                        let dd2 = [zeta / d2 * dzeta[0] + q.x / d2, zeta / d2 * dzeta[1] + q.y / d2, zeta / d2 * dzeta[2]];
                        for i in 0..3 {
                            dden_dq[i] = alpha * dd2[i] + (1.0 - alpha) * dzeta[i];
                        }
                        dden_dm = [alpha * zeta * d1 / d2 + (1.0 - alpha) * d1, d2 - zeta];
                    }
                }
                CameraModel::ExtendedUnified => {
                    let (alpha, beta) = (k[4], k[5]);
                    let d = (beta * xy2 + q.z * q.z).sqrt();
                    den = alpha * d + (1.0 - alpha) * q.z;
                    nm = 2;
                    if jac {
                        dden_dq = [alpha * beta * q.x / d, alpha * beta * q.y / d, alpha * q.z / d + (1.0 - alpha)];
                        dden_dm = [d - q.z, alpha * xy2 / (2.0 * d)];
                    }
                }
                _ => {
                    let alpha = k[4];
                    let d = (xy2 + q.z * q.z).sqrt();
                    den = alpha * d + (1.0 - alpha) * q.z;
                    nm = 1;
                    if jac {
                        dden_dq = [alpha / d * q.x, alpha / d * q.y, alpha / d * q.z + (1.0 - alpha)];
                        dden_dm = [d - q.z, 0.0];
                    }
                }
            }
            if den.is_nan() || den <= 0.0 {
                return None;
            }
            let (fx, fy) = (k[0], k[1]);
            let di = 1.0 / den;
            let (mx, my) = (q.x * di, q.y * di);
            pixel = Vector2::new(fx * mx + k[2], fy * my + k[3]);
            if jac {
                dq = Matrix2x3::new(
                    fx * (di - mx * di * dden_dq[0]),
                    -fx * mx * di * dden_dq[1],
                    -fx * mx * di * dden_dq[2],
                    -fy * my * di * dden_dq[0],
                    fy * (di - my * di * dden_dq[1]),
                    -fy * my * di * dden_dq[2],
                );
                dk[(0, 0)] = mx;
                dk[(1, 1)] = my;
                dk[(0, 2)] = 1.0;
                dk[(1, 3)] = 1.0;
                for i in 0..nm {
                    dk[(0, 4 + i)] = -fx * mx * di * dden_dm[i];
                    dk[(1, 4 + i)] = -fy * my * di * dden_dm[i];
                }
            }
        }
    }
    Some(Projection { pixel, d_point: dq, d_params: dk })
}

// ---------------------------------------------------------------------------------------------------------------
// unprojection

/// Solves `r_d(theta) = rd` for theta by Newton's method from `theta = rd`.
fn solve_theta(rd: f64, k: &[f64]) -> Option<f64> {
    let mut th = rd;
    for _ in 0..NEWTON_MAX_ITER {
        let (f, d) = rad_poly(th, k);
        if d.is_nan() || d <= 1e-9 {
            return None; // the radial polynomial is not monotonic there
        }
        let step = (f - rd) / d;
        th -= step;
        if step.abs() < NEWTON_STEP_TOL {
            return (0.0..=std::f64::consts::PI).contains(&th).then_some(th);
        }
        th = th.clamp(0.0, std::f64::consts::PI);
    }
    None
}

/// Unit bearing at angle `theta` from the axis, in the image direction `xr`.
fn bearing(th: f64, xr: &Vector2<f64>, rd: f64) -> Vector3<f64> {
    let (s, c) = th.sin_cos();
    Vector3::new(s * xr.x / rd, s * xr.y / rd, c)
}

fn unproject(model: CameraModel, k: &[f64; MAX_PARAMS], px: &Vector2<f64>) -> Option<Vector3<f64>> {
    let out = match model {
        CameraModel::Linear => Vector3::new((px.x - k[2]) / k[0], (px.y - k[3]) / k[1], 1.0).normalize(),
        CameraModel::Spherical | CameraModel::KannalaBrandtK3 => {
            let nk = if model == CameraModel::Spherical { 0 } else { 4 };
            let xr = Vector2::new((px.x - k[2]) / k[0], (px.y - k[3]) / k[1]);
            let rd = xr.norm();
            if rd < 1e-12 {
                return Some(Vector3::new(xr.x, xr.y, 1.0).normalize());
            }
            bearing(solve_theta(rd, &k[4..4 + nk])?, &xr, rd)
        }
        CameraModel::Fisheye624 | CameraModel::Fisheye62 => {
            let ns = if model == CameraModel::Fisheye624 { 4 } else { 0 };
            let u = Vector2::new((px.x - k[1]) / k[0], (px.y - k[2]) / k[0]);
            // Newton on the tangential and thin-prism part, from xr = u
            let mut xr = u;
            let mut done = false;
            for _ in 0..NEWTON_MAX_ITER {
                let (est, j) = tan_prism(&xr, &k[9..11], &k[11..11 + ns]);
                let step = j.try_inverse()? * (u - est);
                xr += step;
                if step.norm_squared() < NEWTON_STEP_TOL * NEWTON_STEP_TOL {
                    done = true;
                    break;
                }
            }
            if !done {
                return None;
            }
            let rd = xr.norm();
            if rd < 1e-12 {
                return Some(Vector3::new(xr.x, xr.y, 1.0).normalize());
            }
            bearing(solve_theta(rd, &k[3..9])?, &xr, rd)
        }
        CameraModel::PinholeRadTan | CameraModel::PinholeRadTanK3 => {
            let k3 = if model == CameraModel::PinholeRadTanK3 { k[8] } else { 0.0 };
            let target = Vector2::new((px.x - k[2]) / k[0], (px.y - k[3]) / k[1]);
            let mut ab = target;
            let mut done = false;
            for _ in 0..NEWTON_MAX_ITER {
                let (d, j) = rad_tan(ab.x, ab.y, k[4], k[5], k[6], k[7], k3);
                let step = j.try_inverse()? * (d - target);
                ab -= step;
                if step.norm_squared() < NEWTON_STEP_TOL * NEWTON_STEP_TOL {
                    done = true;
                    break;
                }
            }
            if !done {
                return None;
            }
            Vector3::new(ab.x, ab.y, 1.0).normalize()
        }
        CameraModel::DoubleSphere => {
            let (xi, alpha) = (k[4], k[5]);
            let (mx, my) = ((px.x - k[2]) / k[0], (px.y - k[3]) / k[1]);
            let r2 = mx * mx + my * my;
            let mz = (1.0 - alpha * alpha * r2) / (alpha * (1.0 - (2.0 * alpha - 1.0) * r2).sqrt() + 1.0 - alpha);
            let mz2 = mz * mz;
            let s = (mz * xi + (mz2 + (1.0 - xi * xi) * r2).sqrt()) / (mz2 + r2);
            Vector3::new(s * mx, s * my, s * mz - xi).normalize()
        }
        CameraModel::ExtendedUnified => {
            let (alpha, beta) = (k[4], k[5]);
            let (mx, my) = ((px.x - k[2]) / k[0], (px.y - k[3]) / k[1]);
            let r2 = mx * mx + my * my;
            let mz = (1.0 - beta * alpha * alpha * r2)
                / (alpha * (1.0 - (2.0 * alpha - 1.0) * beta * r2).sqrt() + (1.0 - alpha));
            Vector3::new(mx, my, mz).normalize()
        }
        CameraModel::Unified => {
            // Mei's form: (X, Y) = (x, y) / (z + xi |p|), X = (1 - alpha) mx
            let alpha = k[4];
            let xi = alpha / (1.0 - alpha);
            let x = (1.0 - alpha) * (px.x - k[2]) / k[0];
            let y = (1.0 - alpha) * (px.y - k[3]) / k[1];
            let r2 = x * x + y * y;
            let s = (xi + (1.0 + (1.0 - xi * xi) * r2).sqrt()) / (1.0 + r2);
            Vector3::new(s * x, s * y, s - xi).normalize()
        }
    };
    (out.x.is_finite() && out.y.is_finite() && out.z.is_finite()).then_some(out)
}
