// SPDX-License-Identifier: MIT
// Copyright (c) 2026 Vibslop

use nalgebra::{
    ArrayStorage, DMatrix, DVector, Dyn, Matrix, Matrix2, Matrix2x3, Matrix2x6, Matrix3,
    Matrix3x2, Matrix3x6, Matrix6x3, VecStorage, Vector2, Vector3, Vector6, U1, U3, U6, U9,
};
// (CHANGES.md 1: SE3 not vendored)
use crate::pre::lie::SO3 as SO3Generic;

// --- Type Aliases (for brevity and consistency) ---
pub type Vec2 = Vector2<f64>;
pub type Vec3 = Vector3<f64>;
pub type Vec6 = Vector6<f64>;
pub type Vec9 = Matrix<f64, U9, U1, ArrayStorage<f64, 9, 1>>;
pub type VecX = DVector<f64>;
pub type Mat22 = Matrix2<f64>;
pub type Mat23 = Matrix2x3<f64>;
pub type Mat26 = Matrix2x6<f64>;
pub type Mat33 = Matrix3<f64>;
pub type Mat32 = Matrix3x2<f64>;
pub type Mat63 = Matrix6x3<f64>;
pub type Mat36 = Matrix3x6<f64>;
pub type Mat66 = Matrix<f64, U6, U6, ArrayStorage<f64, 6, 6>>;
pub type MatX6 = Matrix<f64, Dyn, U6, VecStorage<f64, Dyn, U6>>;
pub type Mat3X = Matrix<f64, U3, Dyn, VecStorage<f64, U3, Dyn>>;
pub type Mat6X = Matrix<f64, U6, Dyn, VecStorage<f64, U6, Dyn>>;
pub type Mat69 = Matrix<f64, U6, U9, ArrayStorage<f64, 6, 9>>;
pub type Mat96 = Matrix<f64, U9, U6, ArrayStorage<f64, 9, 6>>;
pub type Mat93 = Matrix<f64, U9, U3, ArrayStorage<f64, 9, 3>>;
pub type Mat39 = Matrix<f64, U3, U9, ArrayStorage<f64, 3, 9>>;
pub type Mat99 = Matrix<f64, U9, U9, ArrayStorage<f64, 9, 9>>;
pub type MatX9 = Matrix<f64, Dyn, U9, VecStorage<f64, Dyn, U9>>;
pub type Mat9X = Matrix<f64, U9, Dyn, VecStorage<f64, U9, Dyn>>;
pub type MatX = DMatrix<f64>;
pub type SO3 = SO3Generic<f64>;

/// Skew-symmetric matrix (hat operator)
#[rustfmt::skip]
pub fn hat(v: &Vec3) -> Mat33 {
    Mat33::new(
        0.0, -v[2], v[1],
        v[2], 0.0, -v[0],
        -v[1], v[0], 0.0,
    )
}

/// Computes the symmetric power vector for G2-sensitivity
#[rustfmt::skip]
pub fn sym_pow(v: &Vec3) -> Vec6 {
    Vec6::new(
        v.x * v.x, v.x * v.y, v.x * v.z, v.y * v.y, v.y * v.z, v.z * v.z,
    )
}

/// Computes the Jacobian of sym_pow
#[rustfmt::skip]
pub fn d_sym_pow(v: &Vec3) -> Mat63 {
    Mat63::new(
        2. * v.x, 0.0,     0.0,
        v.y,     v.x,     0.0,
        v.z,     0.0,     v.x,
        0.0,     2. * v.y, 0.0,
        0.0,     v.z,     v.y,
        0.0,     0.0,     2. * v.z,
    )
}
