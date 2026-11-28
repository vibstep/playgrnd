// SPDX-License-Identifier: MIT
// Copyright (c) 2026 Vibslop

use crate::pre::defs::*;

// --- Data Structure ---
#[derive(Clone, Debug)]
pub struct RotVelPos {
    // Rotation3<f64> is SO(3)
    pub r: SO3,
    pub d_v: Vec3,
    pub d_p: Vec3,
    pub dt_sec: f64,
}

/// Obtain a delta vector from two RotVelPos params
pub fn box_minus(a: &RotVelPos, b: &RotVelPos) -> Vec9 {
    let mut retv = Vec9::zeros();
    let r_delta: SO3 = a.r * b.r.inverse();
    let log_r: Vec3 = r_delta.log();

    // Copy/assign blocks of the fixed-size vector
    retv.fixed_view_mut::<3, 1>(0, 0).copy_from(&log_r);
    retv.fixed_view_mut::<3, 1>(3, 0)
        .copy_from(&(a.d_v - b.d_v));
    retv.fixed_view_mut::<3, 1>(6, 0)
        .copy_from(&(a.d_p - b.d_p));
    retv
}

/// Apply a delta vector to a RotVelPos param
pub fn box_plus(b: &RotVelPos, delta: &Vec9) -> RotVelPos {
    RotVelPos {
        // Exp maps the Lie algebra (Vec3) to the Lie group SO(3)
        r: SO3::exp(delta.fixed_rows::<3>(0).into_owned()) * b.r,
        d_v: delta.fixed_rows::<3>(3) + b.d_v,
        d_p: delta.fixed_rows::<3>(6) + b.d_p,
        dt_sec: b.dt_sec,
    }
}

/// Combine two RotVelPos over two subsequent time windows into one.
pub fn combine(a: &RotVelPos, b: &RotVelPos) -> RotVelPos {
    let r = a.r * b.r;
    let d_v = a.d_v + a.r.transform(b.d_v);
    let d_p = a.d_p + a.d_v * b.dt_sec + a.r.transform(b.d_p);
    RotVelPos {
        r,
        d_v,
        d_p,
        dt_sec: a.dt_sec + b.dt_sec,
    }
}

/// Combine, and jacobians of combination.
pub fn combine_jacs(
    a: &RotVelPos,
    b: &RotVelPos,
    a_jac: &Mat9X,
    b_jac: &Mat9X,
    c_jac: &mut Mat9X,
) -> RotVelPos {
    let ar_bv = a.r.transform(b.d_v);
    let ar_bp = a.r.transform(b.d_p);
    let r = a.r * b.r;
    let d_v = a.d_v + ar_bv;
    let d_p = a.d_p + a.d_v * b.dt_sec + ar_bp;

    // The rotation matrix is extracted using .matrix()
    let ar_mat = a.r.matrix();

    let a_jac_top = a_jac.fixed_rows::<3>(0);
    let b_jac_top = b_jac.fixed_rows::<3>(0);
    c_jac.fill(0.0);
    c_jac
        .fixed_rows_mut::<3>(0)
        .copy_from(&(a_jac_top + ar_mat * b_jac_top));

    let a_jac_mid = a_jac.fixed_rows::<3>(3);
    let b_jac_mid = b_jac.fixed_rows::<3>(3);
    c_jac
        .fixed_rows_mut::<3>(3)
        .copy_from(&(a_jac_mid + hat(&(-ar_bv)) * a_jac_top + ar_mat * b_jac_mid));

    let a_jac_bot = a_jac.fixed_rows::<3>(6);
    let b_jac_bot = b_jac.fixed_rows::<3>(6);
    c_jac.fixed_rows_mut::<3>(6).copy_from(
        &(a_jac_bot + a_jac_mid * b.dt_sec + hat(&(-ar_bp)) * a_jac_top + ar_mat * b_jac_bot),
    );

    RotVelPos {
        r,
        d_v,
        d_p,
        dt_sec: a.dt_sec + b.dt_sec,
    }
}

// Factorials, for convenience
const F2: f64 = 2.0;
const F3: f64 = 6.0;
const F4: f64 = 24.0;
const F5: f64 = 120.0;
const F6: f64 = 720.0;
const F7: f64 = 5040.0;
const F8: f64 = 40320.0;
const F9: f64 = 362880.0;
const F10: f64 = 3628800.0;

/// Integrate gyro/accel signal over a time window.
pub fn integrate(
    gyro_rad_sec: &Vec3,
    accel_m_sec2: &Vec3,
    dt_sec: f64,
    param_jac: Option<&mut Mat96>,
) -> RotVelPos {
    let omega = gyro_rad_sec * dt_sec;
    let upsilon = accel_m_sec2 * dt_sec;

    // Rotation3::exp performs the exponential map
    let r = SO3::exp(omega);

    let th2 = omega.norm_squared();
    let th = th2.sqrt();
    let th4 = th2 * th2;

    let (c1, c2, c3, d1, d2, d3);

    if th < 1e-3 {
        // Power series approximations
        c1 = (1.0 / F2) - (th2 / F4) + (th4 / F6);
        c2 = (1.0 / F3) - (th2 / F5) + (th4 / F7);
        c3 = (1.0 / F4) - (th2 / F6) + (th4 / F8);
        if param_jac.is_some() {
            // Corrected signs compared to original C++ source
            d1 = -(2.0 / F4) + th2 * (4.0 / F6) - th4 * (6.0 / F8);
            d2 = -(2.0 / F5) + th2 * (4.0 / F7) - th4 * (6.0 / F9);
            d3 = -(2.0 / F6) + th2 * (4.0 / F8) - th4 * (6.0 / F10);
        } else {
            d1 = 0.0;
            d2 = 0.0;
            d3 = 0.0;
        }
    } else {
        // Exact forms
        let th_inv = 1.0 / th;
        let s_th_d_th = th.sin() * th_inv;
        let m_c_th_d_th2 = (1.0 - th.cos()) / th2;
        c1 = m_c_th_d_th2;
        c2 = (1.0 - s_th_d_th) / th2;
        c3 = (0.5 - m_c_th_d_th2) / th2;
        if param_jac.is_some() {
            d1 = (s_th_d_th - 2.0 * m_c_th_d_th2) / th2;
            d2 = (m_c_th_d_th2 - 3.0 * c2) / th2;
            d3 = (-1.0 - s_th_d_th + 4.0 * m_c_th_d_th2) / th4;
        } else {
            d1 = 0.0;
            d2 = 0.0;
            d3 = 0.0;
        }
    }

    let omega_mat = hat(&omega);
    let omega_sq = omega_mat * omega_mat;

    // v = [1 + k2(th) * (Omega/th) + (1-k1(th)) * (Omega_sq / th2)] * upsilon
    let u2v = Mat33::identity() + omega_mat * c1 + omega_sq * c2;
    let d_v = u2v * upsilon;

    // v = [th + k2(th)*th * (Omega/th) + (1-k1(th))*th * (Omega_sq / th2)]
    //         * (accelMSec2 * (dtSec/th))
    // p = int v(Theta) (dTheta/dTime) dTime
    let u2p = Mat33::identity() * 0.5 + omega_mat * c2 + omega_sq * c3;
    let d_p = u2p * (upsilon * dt_sec);

    if let Some(jac) = param_jac {
        jac.fill(0.0);

        // J_R/J_gyro = U2V * dtSec
        jac.fixed_view_mut::<3, 3>(0, 0).copy_from(&(u2v * dt_sec));

        let dw_x_u_dw = hat(&(-upsilon)) * dt_sec;
        let dw_x_w_x_u_dw = hat(&(-omega.cross(&upsilon))) * dt_sec + omega_mat * dw_x_u_dw;

        // Derivatives w.r.t. gyro (the complicated part)
        // J_V/J_gyro
        let v_d1 = (omega_mat * d1 + omega_sq * d2) * upsilon;
        let jv_1 = (v_d1 * omega.transpose()) * dt_sec;
        let jv_2 = c1 * dw_x_u_dw + c2 * dw_x_w_x_u_dw;
        jac.fixed_view_mut::<3, 3>(3, 0).copy_from(&(jv_1 + jv_2));

        // J_P/J_gyro
        let p_d1 = (omega_mat * d2 + omega_sq * d3) * (upsilon * dt_sec);
        let jp_1 = (p_d1 * omega.transpose()) * dt_sec;
        let jp_2 = (c2 * dw_x_u_dw + c3 * dw_x_w_x_u_dw) * dt_sec;
        jac.fixed_view_mut::<3, 3>(6, 0).copy_from(&(jp_1 + jp_2));

        // J_V/J_accel = U2V * dtSec
        jac.fixed_view_mut::<3, 3>(3, 3).copy_from(&(u2v * dt_sec));

        // J_P/J_accel = U2P * dtSec * dtSec
        jac.fixed_view_mut::<3, 3>(6, 3)
            .copy_from(&(u2p * dt_sec * dt_sec));
    }

    RotVelPos {
        r,
        d_v,
        d_p,
        dt_sec,
    }
}

// --- Tests ---

#[cfg(all(test, feature = "rc_tests"))]
mod tests {
    use super::*;
    use std::f64::consts::PI;
    use rand::{Rng, SeedableRng};
    use rand::rngs::StdRng;
    use rand_distr::StandardNormal;

    // Helper function equivalent to C++ `randVec<T>`
    fn random_vec3<R: Rng>(rng: &mut R, stddev: f64) -> Vec3 {
        Vec3::from_fn(|_, _| rng.sample::<f64, _>(StandardNormal) * stddev)
    }
    fn random_vec9<R: Rng>(rng: &mut R, stddev: f64) -> Vec9 {
        Vec9::from_fn(|_, _| rng.sample::<f64, _>(StandardNormal) * stddev)
    }

    // Numeric Jacobian calculation, equivalent to C++ `integrateNumJac`
    fn integrate_num_jac(gyro_rad_sec: &Vec3, accel_m_sec2: &Vec3, dt_sec: f64) -> Mat96 {
        const EPS: f64 = 1e-7;
        let a = integrate(gyro_rad_sec, accel_m_sec2, dt_sec, None);
        let mut retv = Mat96::zeros();

        for i in 0..6 {
            let mut gyro_rad_sec_p = *gyro_rad_sec;
            let mut accel_m_sec2_p = *accel_m_sec2;

            // Perturb input
            if i < 3 {
                gyro_rad_sec_p[i] += EPS;
            } else {
                accel_m_sec2_p[i - 3] += EPS;
            }

            let b = integrate(&gyro_rad_sec_p, &accel_m_sec2_p, dt_sec, None);

            // (boxMinus(b, a) / EPS).template head<9>()
            let delta = box_minus(&b, &a) / EPS;
            retv.column_mut(i).copy_from(&delta.fixed_rows::<9>(0));
        }
        retv
    }

    #[test]
    fn box_ops() {
        use rand::SeedableRng;
        let mut rng = rand::rngs::StdRng::seed_from_u64(42); // std::mt19937 gen(42)

        for _ in 0..100 {
            let gyro = random_vec3(&mut rng, 1.0);
            let accel = random_vec3(&mut rng, 1.0);
            let c = integrate(&gyro, &accel, 1.0, None);

            let mut delta = random_vec9(&mut rng, 1.0);

            // don't wrap around (preventing angle > PI)
            if delta.fixed_rows::<3>(0).norm() > PI * 3.0 / 4.0 {
                delta.fixed_rows_mut::<3>(0).normalize_mut();
                delta.fixed_rows_mut::<3>(0).scale_mut(PI * 3.0 / 4.0);
            }

            let cmp_dl = box_minus(&box_plus(&c, &delta), &c);

            // EXPECT_NEAR((cmpDl - delta).norm(), 0.0, 1e-10);
            assert!(
                (cmp_dl - delta).norm() < 1e-10,
                "Box ops inverse failed: diff {}",
                (cmp_dl - delta).norm()
            );
        }
    }

    #[test]
    fn combine() {
        use rand::SeedableRng;
        let mut rng: StdRng = StdRng::seed_from_u64(42);

        for _ in 0..100 {
            let gyro = random_vec3(&mut rng, 1.0);
            let accel = random_vec3(&mut rng, 1.0);
            // std::uniform_real_distribution<>(0.1, 0.9)(gen)
            let t1 = rng.gen_range(0.1..0.9);

            let a = integrate(&gyro, &accel, t1, None);
            let b = integrate(&gyro, &accel, 1.0 - t1, None);
            let d = super::combine(&a, &b);
            let c = integrate(&gyro, &accel, 1.0, None);

            let err = box_minus(&d, &c);

            // EXPECT_NEAR(err.norm(), 0.0, 1e-10);
            assert!(err.norm() < 1e-10, "Combine failed: err {}", err.norm());
        }
    }

    #[test]
    fn small_steps() {
        let mut rng = StdRng::seed_from_u64(42);

        for _ in 0..100 {
            let gyro = random_vec3(&mut rng, 1.0);
            let accel = random_vec3(&mut rng, 1.0);
            const STEPS: i32 = 10000;

            let step = integrate(&gyro, &accel, 1.0 / STEPS as f64, None);
            let mut acc = step.clone();
            for _ in 1..STEPS {
                acc = super::combine(&acc, &step);
            }
            let c = integrate(&gyro, &accel, 1.0, None);

            let err2 = box_minus(&acc, &c);

            // EXPECT_NEAR(err2.norm(), 0.0, 1e-10);
            assert!(
                err2.norm() < 1e-10,
                "Small steps failed: err {}",
                err2.norm()
            );
        }
    }

    #[test]
    fn jacobian() {
        use rand::SeedableRng;
        let mut rng = rand::rngs::StdRng::seed_from_u64(42);

        for _ in 0..100 {
            let gyro = random_vec3(&mut rng, 1.0);
            let accel = random_vec3(&mut rng, 1.0);
            let t1 = rng.gen_range(0.1..0.9);

            let num_j = integrate_num_jac(&gyro, &accel, t1);
            let mut an_j = Mat96::zeros();
            integrate(&gyro, &accel, t1, Some(&mut an_j));

            let delta_j = &num_j - &an_j;

            // EXPECT_NEAR(deltaJ.norm(), 0.0, 1e-7);
            assert!(
                delta_j.norm() < 1e-7,
                "Jacobian failed: err {}",
                delta_j.norm()
            );
        }
    }

    #[test]
    fn combine_jacobian() {
        use rand::SeedableRng;
        let mut rng = rand::rngs::StdRng::seed_from_u64(42);

        // Jacobians in C++ are Mat9X, so in Rust they should be Mat9X (DMatrix<f64>).
        // For combine tests, they are initialized as Mat96 but then used as Mat9X
        // since Mat96 can be represented by a Mat9X in a simple way.
        let dynamic_cols = 6;

        for _ in 0..100 {
            let gyro = random_vec3(&mut rng, 1.0);
            let accel = random_vec3(&mut rng, 1.0);
            let t1 = rng.gen_range(0.1..0.9);

            let mut a_j_mat96 = Mat96::zeros();
            let a = integrate(&gyro, &accel, t1, Some(&mut a_j_mat96));
            let mut a_j = Mat9X::zeros(6);
            a_j.copy_from(&a_j_mat96);

            let mut b_j_mat96 = Mat96::zeros();
            let b = integrate(&gyro, &accel, 1.0 - t1, Some(&mut b_j_mat96));
            let mut b_j = Mat9X::zeros(6);
            b_j.copy_from(&b_j_mat96);

            let mut c_j_mat96 = Mat96::zeros();
            integrate(&gyro, &accel, 1.0, Some(&mut c_j_mat96));
            let mut c_j = Mat9X::zeros(6);
            c_j.copy_from(&c_j_mat96);

            let mut d_j = Mat9X::zeros(dynamic_cols);

            // cJac, aJac, bJac in C++ are Mat9X
            combine_jacs(&a, &b, &a_j, &b_j, &mut d_j);

            let delta_j = &c_j - &d_j;

            // EXPECT_NEAR((cJ - dJ).norm(), 0.0, 1e-10);
            assert!(
                delta_j.norm() < 1e-10,
                "Combine Jacobian failed: err {}",
                delta_j.norm()
            );
        }
    }
}
