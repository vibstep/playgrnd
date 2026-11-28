// SPDX-License-Identifier: MIT
// Copyright (c) 2026 Vibslop

use nalgebra::{Matrix3, Quaternion, UnitQuaternion, Vector3};
use std::ops::Mul;

/// SO(3) - Special Orthogonal group representing 3D rotations
/// Internally represented as a unit quaternion for numerical stability
#[derive(Debug, Clone, Copy)]
pub struct SO3<T> {
    quat: UnitQuaternion<T>,
}

impl<T: nalgebra::RealField + Copy> SO3<T> {
    /// Create SO3 from a unit quaternion
    pub fn from_quaternion(quat: UnitQuaternion<T>) -> Self {
        Self { quat }
    }

    /// Create SO3 from a rotation matrix
    pub fn from_matrix(matrix: Matrix3<T>) -> Self {
        Self {
            quat: UnitQuaternion::from_matrix(&matrix),
        }
    }

    /// Create identity rotation
    pub fn identity() -> Self {
        Self {
            quat: UnitQuaternion::identity(),
        }
    }

    /// Create SO3 from Euler angles (roll, pitch, yaw) in radians.
    ///
    /// Uses ZYX convention: R = Rz(yaw) * Ry(pitch) * Rx(roll)
    pub fn from_euler_angles(roll: T, pitch: T, yaw: T) -> Self {
        let quat = UnitQuaternion::from_euler_angles(roll, pitch, yaw);
        Self { quat }
    }

    /// Exponential map: so(3) -> SO(3)
    /// Maps a 3D vector (axis-angle representation) to a rotation
    pub fn exp(omega: Vector3<T>) -> Self {
        let theta_sq = omega.norm_squared();
        let theta = theta_sq.sqrt();

        let _two = T::from_f64(2.0).unwrap();
        let half = T::from_f64(0.5).unwrap();

        if theta < T::from_f64(1e-8).unwrap() {
            // Small angle: use first-order approximation
            // q ≈ [1, ω/2] for small ω
            let half_omega = omega * half;
            let quat = Quaternion::new(T::one(), half_omega[0], half_omega[1], half_omega[2]);
            Self {
                quat: UnitQuaternion::new_normalize(quat),
            }
        } else {
            // Standard exponential map
            let half_theta = theta * half;
            let sin_half_theta = half_theta.sin();
            let cos_half_theta = half_theta.cos();

            let axis = omega / theta;
            let quat = Quaternion::new(
                cos_half_theta,
                axis[0] * sin_half_theta,
                axis[1] * sin_half_theta,
                axis[2] * sin_half_theta,
            );

            Self {
                quat: UnitQuaternion::new_normalize(quat),
            }
        }
    }

    /// Logarithm map: SO(3) -> so(3)
    /// Maps a rotation to its axis-angle representation
    pub fn log(&self) -> Vector3<T> {
        let quat = self.quat.quaternion();
        let w = quat.w;
        let vec = quat.imag();

        let two = T::from_f64(2.0).unwrap();

        let vec_norm = vec.norm();

        if vec_norm < T::from_f64(1e-10).unwrap() {
            // Near identity rotation
            return vec * two;
        }

        // Recover angle from quaternion
        // q = [cos(θ/2), sin(θ/2) * axis]
        let half_theta = vec_norm.atan2(w);
        let theta = two * half_theta;

        // Return axis-angle
        vec * (theta / vec_norm)
    }

    /// Get the rotation as a quaternion
    pub fn quaternion(&self) -> &UnitQuaternion<T> {
        &self.quat
    }

    /// Get the rotation matrix (3x3)
    pub fn matrix(&self) -> Matrix3<T> {
        self.quat.to_rotation_matrix().into_inner()
    }

    /// Transform a 3D vector by this rotation
    pub fn transform(&self, v: Vector3<T>) -> Vector3<T> {
        self.quat * v
    }

    /// Compute the inverse rotation
    pub fn inverse(&self) -> Self {
        Self {
            quat: self.quat.inverse(),
        }
    }

    /// Left Jacobian of SO(3).
    ///
    /// The left Jacobian J_l relates perturbations in the tangent space:
    ///   exp((φ + δφ)^) ≈ exp((J_l * δφ)^) * exp(φ^)
    ///
    /// Equivalently: log(exp(φ + δ) * exp(φ)⁻¹) ≈ J_l * δ
    ///
    /// Formula: J = sin(φ)/φ * I + (1 - sin(φ)/φ) * a*aᵀ + (1 - cos(φ))/φ * a^
    /// where φ = |ω|, a = ω/φ
    ///
    /// Reference: Barfoot, "State Estimation for Robotics" (2017), Appendix A
    pub fn left_jacobian(omega: &Vector3<T>) -> Matrix3<T> {
        let theta_sq = omega.norm_squared();
        let theta = theta_sq.sqrt();

        let two = T::from_f64(2.0).unwrap();
        let six = T::from_f64(6.0).unwrap();
        let twentyfour = T::from_f64(24.0).unwrap();
        let onetwenty = T::from_f64(120.0).unwrap();

        let (a, b) = if theta < T::from_f64(1e-8).unwrap() {
            // Small angle: Taylor series
            // (1 - cos(θ))/θ² ≈ 1/2 - θ²/24 + θ⁴/720
            // (θ - sin(θ))/θ³ ≈ 1/6 - θ²/120 + θ⁴/5040
            let theta_pow4 = theta_sq * theta_sq;
            (
                T::one() / two - theta_sq / twentyfour + theta_pow4 / T::from_f64(720.0).unwrap(),
                T::one() / six - theta_sq / onetwenty,
            )
        } else {
            (
                (T::one() - theta.cos()) / theta_sq,
                (theta - theta.sin()) / (theta_sq * theta),
            )
        };

        let omega_hat = hat(omega);
        let omega_hat_sq = &omega_hat * &omega_hat;

        Matrix3::identity() + omega_hat * a + omega_hat_sq * b
    }

    /// Adjoint representation of SO(3).
    ///
    /// For SO(3), the adjoint representation maps tangent vectors (angular velocities)
    /// to tangent vectors: Ad_R(ω) = R * ω
    ///
    /// The adjoint matrix is simply the rotation matrix itself:
    ///   Ad_R = R (as a 3x3 matrix)
    ///
    /// This satisfies the key property:
    ///   R * exp(ω) * R⁻¹ = exp(Ad_R * ω)
    ///
    /// And the product property:
    ///   Ad_{R1 * R2} = Ad_{R1} * Ad_{R2}
    ///
    /// # Returns
    /// 3x3 rotation matrix (the adjoint representation)
    pub fn adjoint(&self) -> Matrix3<T> {
        self.matrix()
    }

    /// Inverse of the left Jacobian of SO(3).
    ///
    /// J_l⁻¹ = φ/2 * cot(φ/2) * I + (1 - φ/2 * cot(φ/2)) * a*aᵀ - φ/2 * a^
    /// where φ = |ω|, a = ω/φ
    ///
    /// Reference: Barfoot, "State Estimation for Robotics" (2017), Appendix A
    pub fn left_jacobian_inverse(omega: &Vector3<T>) -> Matrix3<T> {
        let theta_sq = omega.norm_squared();
        let theta = theta_sq.sqrt();

        let two = T::from_f64(2.0).unwrap();
        let twelve = T::from_f64(12.0).unwrap();

        let half_theta = theta / two;

        let (a, b) = if theta < T::from_f64(1e-8).unwrap() {
            // Small angle approximation
            // θ/2 * cot(θ/2) ≈ 1 - θ²/12
            (T::one() / twelve, -T::one() / two)
        } else {
            let cot_half = half_theta.cos() / half_theta.sin();
            (
                (T::one() - half_theta * cot_half) / theta_sq,
                -T::one() / two,
            )
        };

        let omega_hat = hat(omega);
        let omega_hat_sq = &omega_hat * &omega_hat;

        Matrix3::identity() + omega_hat * b + omega_hat_sq * a
    }
}

impl<T: nalgebra::RealField + Copy> Mul<SO3<T>> for SO3<T> {
    type Output = SO3<T>;

    fn mul(self, rhs: SO3<T>) -> Self::Output {
        SO3 {
            quat: self.quat * rhs.quat,
        }
    }
}

impl<T: nalgebra::RealField + Copy> Mul<&SO3<T>> for SO3<T> {
    type Output = SO3<T>;

    fn mul(self, rhs: &SO3<T>) -> Self::Output {
        SO3 {
            quat: self.quat * rhs.quat,
        }
    }
}

impl<T: nalgebra::RealField + Copy> Mul<SO3<T>> for &SO3<T> {
    type Output = SO3<T>;

    fn mul(self, rhs: SO3<T>) -> Self::Output {
        SO3 {
            quat: self.quat * rhs.quat,
        }
    }
}

/// Skew-symmetric matrix operator (hat): R³ -> so(3)
/// Converts a 3D vector to its corresponding skew-symmetric matrix.
/// For v = [v1, v2, v3]^T, returns the matrix such that hat(v) * u = v × u
pub(crate) fn hat<T: nalgebra::RealField + Copy>(v: &Vector3<T>) -> Matrix3<T> {
    Matrix3::new(
        T::zero(),
        -v[2],
        v[1],
        v[2],
        T::zero(),
        -v[0],
        -v[1],
        v[0],
        T::zero(),
    )
}

#[cfg(all(test, feature = "rc_tests"))]
mod tests {
    use super::*;
    use rand::{Rng, SeedableRng};
    use rand::rngs::StdRng;
    use rand_distr::StandardNormal;

    fn assert_matrix_eq(a: &Matrix3<f64>, b: &Matrix3<f64>, eps: f64) {
        let diff = (a - b).norm();
        assert!(diff < eps, "assertion failed: diff = {}", diff);
    }

    fn assert_vec_eq(a: &Vector3<f64>, b: &Vector3<f64>, eps: f64) {
        let diff = (a - b).norm();
        assert!(diff < eps, "assertion failed: diff = {}", diff);
    }

    fn assert_scalar_eq(a: f64, b: f64, eps: f64) {
        let diff = (a - b).abs();
        assert!(diff < eps, "assertion failed: diff = {}", diff);
    }

    fn random_vec3<R: Rng>(rng: &mut R, scale: f64) -> Vector3<f64> {
        Vector3::from_fn(|_, _| rng.sample::<f64, _>(StandardNormal) * scale)
    }

    #[test]
    fn test_exp_log_identity() {
        let omega = Vector3::<f64>::zeros();
        let r = SO3::exp(omega);
        assert_matrix_eq(&r.matrix(), &Matrix3::identity(), 1e-10);

        let omega_back = r.log();
        assert_vec_eq(&omega_back, &Vector3::zeros(), 1e-10);
    }

    #[test]
    fn test_exp_log_roundtrip() {
        let mut rng = StdRng::seed_from_u64(42);

        for _ in 0..100 {
            let omega = random_vec3(&mut rng, 1.0);

            // Ensure we don't wrap around
            let omega = if omega.norm() > std::f64::consts::PI {
                omega.normalize() * std::f64::consts::PI * 0.9
            } else {
                omega
            };

            let r = SO3::exp(omega);
            let omega_back = r.log();

            assert_vec_eq(&omega, &omega_back, 1e-8);
        }
    }

    #[test]
    fn test_inverse() {
        let mut rng = StdRng::seed_from_u64(42);

        for _ in 0..100 {
            let omega = random_vec3(&mut rng, 1.0);
            let r = SO3::exp(omega);
            let r_inv = r.inverse();

            let identity = r * r_inv;
            assert_matrix_eq(&identity.matrix(), &Matrix3::identity(), 1e-10);
        }
    }

    #[test]
    fn test_multiplication() {
        let mut rng = StdRng::seed_from_u64(42);

        for _ in 0..100 {
            let omega1 = random_vec3(&mut rng, 1.0);
            let omega2 = random_vec3(&mut rng, 1.0);

            let r1 = SO3::exp(omega1);
            let r2 = SO3::exp(omega2);
            let r3 = r1 * r2;

            // Check that quaternion multiplication works correctly
            let expected = (r1.quat * r2.quat).to_rotation_matrix().into_inner();
            assert_matrix_eq(&r3.matrix(), &expected, 1e-10);
        }
    }

    #[test]
    fn test_transform() {
        let mut rng = StdRng::seed_from_u64(42);

        for _ in 0..100 {
            let omega = random_vec3(&mut rng, 1.0);
            let v = random_vec3(&mut rng, 1.0);

            let r = SO3::exp(omega);
            let v_rotated = r.transform(v);

            // Check that rotation preserves norm
            assert_scalar_eq(v_rotated.norm(), v.norm(), 1e-10);

            // Check consistency with matrix multiplication
            let expected = r.matrix() * v;
            assert_vec_eq(&v_rotated, &expected, 1e-10);
        }
    }

    #[test]
    fn test_matrix_conversion() {
        let mut rng = StdRng::seed_from_u64(42);

        for _ in 0..100 {
            let omega = random_vec3(&mut rng, 1.0);
            let r = SO3::exp(omega);

            // Convert to matrix and back
            let mat = r.matrix();
            let r_back = SO3::from_matrix(mat);

            // Check that we get the same rotation
            let v = random_vec3(&mut rng, 1.0);
            let v1 = r.transform(v);
            let v2 = r_back.transform(v);

            assert_vec_eq(&v1, &v2, 1e-10);
        }
    }

    #[test]
    fn test_left_jacobian() {
        let mut rng = StdRng::seed_from_u64(42);

        for _ in 0..100 {
            let omega = random_vec3(&mut rng, 1.0);
            let delta = random_vec3(&mut rng, 0.001);

            let r1 = SO3::exp(omega);
            let r2 = SO3::exp(omega + delta);

            let jl = SO3::<f64>::left_jacobian(&omega);
            let predicted_delta = r2 * r1.inverse();
            let predicted_omega = predicted_delta.log();

            let approximated = jl * delta;

            assert_vec_eq(&predicted_omega, &approximated, 1e-5);
        }
    }

    #[test]
    fn test_left_jacobian_inverse() {
        let mut rng = StdRng::seed_from_u64(42);

        for _ in 0..100 {
            let omega = random_vec3(&mut rng, 1.0);

            let jl = SO3::<f64>::left_jacobian(&omega);
            let jl_inv = SO3::<f64>::left_jacobian_inverse(&omega);

            let identity = jl * jl_inv;
            assert_matrix_eq(&identity, &Matrix3::identity(), 1e-8);
        }
    }

    #[test]
    fn test_small_angles() {
        // Test that small angle approximations work correctly
        let small_omega = Vector3::new(1e-10, 2e-10, -1e-10);

        let r = SO3::exp(small_omega);
        let omega_back = r.log();
        assert_vec_eq(&small_omega, &omega_back, 1e-12);

        let jl = SO3::<f64>::left_jacobian(&small_omega);
        let jl_inv = SO3::<f64>::left_jacobian_inverse(&small_omega);
        assert_matrix_eq(&(jl * jl_inv), &Matrix3::identity(), 1e-10);
    }

    #[test]
    fn test_large_angles() {
        // Test near π rotation (gimbal lock region)
        let omega = Vector3::new(3.14, 0.0, 0.0);

        let r = SO3::exp(omega);
        let omega_back = r.log();

        // For large angles, we expect some numerical error
        assert_vec_eq(&omega, &omega_back, 1e-6);
    }

    #[test]
    fn test_adjoint_conjugation() {
        // Test the key property: R * exp(ω) * R⁻¹ = exp(Ad_R * ω)
        let mut rng = StdRng::seed_from_u64(42);

        for _ in 0..100 {
            let omega_r = random_vec3(&mut rng, 1.0);
            let omega = random_vec3(&mut rng, 0.5);

            let r = SO3::exp(omega_r);
            let ad_r = r.adjoint();

            // Left side: R * exp(ω) * R⁻¹
            let exp_omega = SO3::exp(omega);
            let left_side = r * exp_omega * r.inverse();

            // Right side: exp(Ad_R * ω)
            let transformed_omega = ad_r * omega;
            let right_side = SO3::exp(transformed_omega);

            // Compare rotation matrices
            assert_matrix_eq(&left_side.matrix(), &right_side.matrix(), 1e-10);
        }
    }

    #[test]
    fn test_adjoint_product_property() {
        // Test Ad_{R1 * R2} = Ad_{R1} * Ad_{R2}
        let mut rng = StdRng::seed_from_u64(42);

        for _ in 0..100 {
            let omega1 = random_vec3(&mut rng, 1.0);
            let omega2 = random_vec3(&mut rng, 1.0);

            let r1 = SO3::exp(omega1);
            let r2 = SO3::exp(omega2);

            // Left side: Ad_{R1 * R2}
            let r12 = r1 * r2;
            let ad_r12 = r12.adjoint();

            // Right side: Ad_{R1} * Ad_{R2}
            let ad_r1 = r1.adjoint();
            let ad_r2 = r2.adjoint();
            let ad_product = ad_r1 * ad_r2;

            assert_matrix_eq(&ad_r12, &ad_product, 1e-10);
        }
    }

    #[test]
    fn test_adjoint_is_rotation_matrix() {
        // For SO(3), the adjoint is the rotation matrix itself
        let mut rng = StdRng::seed_from_u64(42);

        for _ in 0..100 {
            let omega = random_vec3(&mut rng, 1.0);
            let r = SO3::exp(omega);

            let ad = r.adjoint();
            let rot_mat = r.matrix();

            assert_matrix_eq(&ad, &rot_mat, 1e-10);
        }
    }
}
