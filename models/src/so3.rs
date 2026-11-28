//! Rotation helpers shared by the inertial models.
//!
//! Conventions (those of the estimator, `sliding.cpp`): a rotation is a 3x3 matrix, its error is a rotation vector
//! applied on the right, `R <- R exp(theta)`.

use nalgebra::{Matrix3, Vector3};

/// Cross-product matrix: `skew(v) x = v x x`.
pub fn skew(v: &Vector3<f64>) -> Matrix3<f64> {
    Matrix3::new(0.0, -v.z, v.y, v.z, 0.0, -v.x, -v.y, v.x, 0.0)
}

/// Rotation matrix of the rotation vector `w`.
///
/// Same arithmetic as the estimator's `expR` (Eigen's `AngleAxisd(a, w / a).toRotationMatrix()`, identity below
/// 1e-14 rad), so that a propagation with identity calibration reproduces the C++ one to rounding.
pub fn exp(w: &Vector3<f64>) -> Matrix3<f64> {
    let a = w.norm();
    if a < 1e-14 {
        return Matrix3::identity();
    }
    let axis = w / a;
    let (s, c) = a.sin_cos();
    let sin_axis = s * axis;
    let cos1_axis = (1.0 - c) * axis;
    let mut r = Matrix3::zeros();
    let mut tmp = cos1_axis.x * axis.y;
    r[(0, 1)] = tmp - sin_axis.z;
    r[(1, 0)] = tmp + sin_axis.z;
    tmp = cos1_axis.x * axis.z;
    r[(0, 2)] = tmp + sin_axis.y;
    r[(2, 0)] = tmp - sin_axis.y;
    tmp = cos1_axis.y * axis.z;
    r[(1, 2)] = tmp - sin_axis.x;
    r[(2, 1)] = tmp + sin_axis.x;
    r[(0, 0)] = cos1_axis.x * axis.x + c;
    r[(1, 1)] = cos1_axis.y * axis.y + c;
    r[(2, 2)] = cos1_axis.z * axis.z + c;
    r
}

/// Rotation vector of a rotation matrix (angle in `[0, pi]`).
pub fn log(r: &Matrix3<f64>) -> Vector3<f64> {
    let v = Vector3::new(r[(2, 1)] - r[(1, 2)], r[(0, 2)] - r[(2, 0)], r[(1, 0)] - r[(0, 1)]);
    let s2 = v.norm(); // 2 sin(angle)
    let c2 = r[(0, 0)] + r[(1, 1)] + r[(2, 2)] - 1.0; // 2 cos(angle)
    let angle = s2.atan2(c2);
    if angle < 1e-7 {
        // v / 2 (1 + angle^2 / 6)
        return v * (0.5 + angle * angle / 12.0);
    }
    if std::f64::consts::PI - angle > 1e-5 {
        return v * (angle / s2);
    }
    // near a half turn the antisymmetric part vanishes: axis from the symmetric part, R + I = 2 n n' (+ small)
    let b = r + Matrix3::identity();
    let mut k = 0;
    for i in 1..3 {
        if b[(i, i)] > b[(k, k)] {
            k = i;
        }
    }
    let mut n: Vector3<f64> = b.column(k).into_owned();
    n /= n.norm();
    if n.dot(&v) < 0.0 {
        n = -n;
    }
    n * angle
}

/// Right Jacobian of the exponential: `exp(w + d) = exp(w) exp(jr(w) d)` to first order.
/// (Series below 1e-5 rad, as the estimator's `jr`.)
pub fn jr(w: &Vector3<f64>) -> Matrix3<f64> {
    let a = w.norm();
    let s = skew(w);
    if a < 1e-5 {
        return Matrix3::identity() - 0.5 * s + s * s / 6.0;
    }
    Matrix3::identity() - (1.0 - a.cos()) / (a * a) * s + (a - a.sin()) / (a * a * a) * s * s
}

/// Inverse of the right Jacobian: `log(exp(w) exp(d)) = w + jr_inv(w) d` to first order.
pub fn jr_inv(w: &Vector3<f64>) -> Matrix3<f64> {
    let a = w.norm();
    let s = skew(w);
    let c = if a < 1e-4 {
        1.0 / 12.0 + a * a / 720.0
    } else {
        1.0 / (a * a) - (1.0 + a.cos()) / (2.0 * a * a.sin())
    };
    Matrix3::identity() + 0.5 * s + c * s * s
}
