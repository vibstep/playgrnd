// SPDX-License-Identifier: MIT
// Copyright (c) 2026 Vibslop

use crate::pre::defs::*;
use crate::pre::imu_types::{
    ImuCalibrationJacobianIndices, ImuMeasurementModelParameters, SignalStatistics,
};

// --- Helper for column-major flattening (used in boxMinus) ---
/*trait MatToVectorExt {
    fn column_slice_to_vector(&self) -> DMatrix<f64>;
}

impl MatToVectorExt for Mat33 {
    fn column_slice_to_vector(&self) -> DMatrix<f64> {
        DMatrix::from_column_slice(9, 1, self.as_slice())
    }
}
impl MatToVectorExt for Mat36 {
    fn column_slice_to_vector(&self) -> DMatrix<f64> {
        DMatrix::from_column_slice(18, 1, self.as_slice())
    }
}*/

// --- boxPlus: apply a correction to the state (aka boxPlus) ---
/*fn mat33_off_diag(v: nalgebra::MatrixView<'_, f64, U6, U1>) -> Mat33 {
    Mat33::new(0.0, v[0], v[1], v[2], 0.0, v[3], v[4], v[5], 0.0)
}*/

pub fn box_plus(
    p: &mut ImuMeasurementModelParameters,
    jac_ind: &ImuCalibrationJacobianIndices,
    correction: &VecX,
) -> Result<(), &'static str> {
    if correction.nrows() != jac_ind.error_state_size() {
        return Err("boxPlus: incorrect Jacobian size");
    }

    // Bias
    if jac_ind.gyro_bias_idx() >= 0 {
        p.gyro_bias_rad_sec += correction.fixed_rows::<3>(jac_ind.gyro_bias_idx() as usize);
    }

    if jac_ind.accel_bias_idx() >= 0 {
        p.accel_bias_m_sec2 += correction.fixed_rows::<3>(jac_ind.accel_bias_idx() as usize);
    }

    // Scaling
    if jac_ind.gyro_scale_idx() >= 0 {
        let mut inv_scale = p.gyro_scale_vec.map(|e| 1.0 / e);
        inv_scale += correction.fixed_rows::<3>(jac_ind.gyro_scale_idx() as usize);
        p.gyro_scale_vec = inv_scale.map(|e| 1.0 / e);
    }

    if jac_ind.accel_scale_idx() >= 0 {
        let mut inv_scale = p.accel_scale_vec.map(|e| 1.0 / e);
        inv_scale += correction.fixed_rows::<3>(jac_ind.accel_scale_idx() as usize);
        p.accel_scale_vec = inv_scale.map(|e| 1.0 / e);
    }

    // NonOrthogonality
    if jac_ind.gyro_non_orth_idx() >= 0 {
        let segment = correction.fixed_rows::<6>(jac_ind.gyro_non_orth_idx() as usize);
        let v01 = p.gyro_non_orth[(0, 1)] + segment[0];
        let v02 = p.gyro_non_orth[(0, 2)] + segment[1];
        let v10 = p.gyro_non_orth[(1, 0)] + segment[2];
        let v12 = p.gyro_non_orth[(1, 2)] + segment[3];
        let v20 = p.gyro_non_orth[(2, 0)] + segment[4];
        let v21 = p.gyro_non_orth[(2, 1)] + segment[5];

        p.gyro_non_orth[(0, 0)] = (1.0 - v01 * v01 - v02 * v02).sqrt();
        p.gyro_non_orth[(0, 1)] = v01;
        p.gyro_non_orth[(0, 2)] = v02;

        p.gyro_non_orth[(1, 0)] = v10;
        p.gyro_non_orth[(1, 1)] = (1.0 - v10 * v10 - v12 * v12).sqrt();
        p.gyro_non_orth[(1, 2)] = v12;

        p.gyro_non_orth[(2, 0)] = v20;
        p.gyro_non_orth[(2, 1)] = v21;
        p.gyro_non_orth[(2, 2)] = (1.0 - v20 * v20 - v21 * v21).sqrt();
    }

    if jac_ind.accel_non_orth_idx() >= 0 {
        let segment = correction.fixed_rows::<3>(jac_ind.accel_non_orth_idx() as usize);
        let v01 = p.accel_non_orth[(0, 1)] + segment[0];
        let v02 = p.accel_non_orth[(0, 2)] + segment[1];
        let v12 = p.accel_non_orth[(1, 2)] + segment[2];

        p.accel_non_orth[(0, 0)] = (1.0 - v01 * v01 - v02 * v02).sqrt();
        p.accel_non_orth[(0, 1)] = v01;
        p.accel_non_orth[(0, 2)] = v02;

        p.accel_non_orth[(1, 1)] = (1.0 - v12 * v12).sqrt();
        p.accel_non_orth[(1, 2)] = v12;
    }

    // G-Sensitivity (9 dof, Mat33)
    if jac_ind.gyro_g_sensitivity_idx() >= 0 {
        let segment = correction.fixed_rows::<9>(jac_ind.gyro_g_sensitivity_idx() as usize);
        p.gyro_g_sensitivity_rad_sec_per_m_sec2 += Mat33::from_column_slice(segment.as_slice());
    }

    // G2-Sensitivity (18 dof, Mat36)
    if jac_ind.gyro_g2_sensitivity_idx() >= 0 {
        let segment = correction.fixed_rows::<18>(jac_ind.gyro_g2_sensitivity_idx() as usize);
        p.gyro_g2_sensitivity_rad_sec_per_m2_sec4 += Mat36::from_column_slice(segment.as_slice());
    }

    // Accel Axes Offset (6 dof, Mat32)
    if jac_ind.accel_axes_offset_idx() >= 0 {
        let segment = correction.fixed_rows::<6>(jac_ind.accel_axes_offset_idx() as usize);
        p.accel_axes_offset_m += Mat32::from_column_slice(segment.as_slice());
    }

    // Non-Linearity (3 dof per order)
    if jac_ind.gyro_non_linearity_idx() >= 0 {
        let ords = jac_ind.gyro_non_linearity_ords() as usize;
        p.ensure_non_linearity_orders(ords);
        let idx = jac_ind.gyro_non_linearity_idx() as usize;
        for k in 0..ords {
            let segment = correction.fixed_rows::<3>(idx + 3 * k);
            let mut col = p.gyro_non_linearity.column_mut(k);
            col += segment;
        }
    }

    if jac_ind.accel_non_linearity_idx() >= 0 {
        let ords = jac_ind.accel_non_linearity_ords() as usize;
        p.ensure_non_linearity_orders(ords);
        let idx = jac_ind.accel_non_linearity_idx() as usize;
        for k in 0..ords {
            let segment = correction.fixed_rows::<3>(idx + 3 * k);
            let mut col = p.accel_non_linearity.column_mut(k);
            col += segment;
        }
    }

    // Time Offsets (1 dof)
    if jac_ind.reference_imu_time_offset_idx() >= 0 {
        let dt = correction[jac_ind.reference_imu_time_offset_idx() as usize];
        p.dt_reference_gyro_sec += dt;
        p.dt_reference_accel_sec += dt;
    }
    if jac_ind.gyro_accel_time_offset_idx() >= 0 {
        p.dt_reference_accel_sec += correction[jac_ind.gyro_accel_time_offset_idx() as usize];
    }

    Ok(())
}

// --- boxMinus: compute the residual to another state (aka boxMinus) ---
/*
pub fn box_minus(
    p: &ImuMeasurementModelParameters,
    ref_model_params: &ImuMeasurementModelParameters,
    jac_ind: &ImuCalibrationJacobianIndices,
    res: &mut VecX,
) -> Result<(), &'static str> {
    if res.nrows() != jac_ind.get_error_state_size() {
        return Err("boxMinus: incorrect Jacobian size");
    }

    let res_vec = res.column_mut(0);

    let mut apply_vec_n = |idx_fn: fn(&ImuCalibrationJacobianIndices) -> i32,
                           size: usize,
                           field: &DMatrix<f64>,
                           ref_field: &DMatrix<f64>| {
        if idx_fn(jac_ind) >= 0 {
            let start = idx_fn(jac_ind) as usize;
            res_vec
                .rows_mut(start, size)
                .copy_from(&(field - ref_field));
        }
    };

    // Biases
    apply_vec_n(
        ImuCalibrationJacobianIndices::gyro_bias_idx,
        3,
        &p.gyro_bias_rad_sec.fixed_view::<3, 1>(0, 0).into_owned(),
        &ref_model_params
            .gyro_bias_rad_sec
            .fixed_view::<3, 1>(0, 0)
            .into_owned(),
    );
    apply_vec_n(
        ImuCalibrationJacobianIndices::accel_bias_idx,
        3,
        &p.accel_bias_m_sec2.fixed_view::<3, 1>(0, 0).into_owned(),
        &ref_model_params
            .accel_bias_m_sec2
            .fixed_view::<3, 1>(0, 0)
            .into_owned(),
    );

    // Scales (inverse parametrization)
    let mut apply_scale =
        |idx_fn: fn(&ImuCalibrationJacobianIndices) -> i32, field: &Vec3, ref_field: &Vec3| {
            if idx_fn(jac_ind) >= 0 {
                let start = idx_fn(jac_ind) as usize;
                let inv_scale = field.map(|e| 1.0 / e);
                let ref_inv_scale = ref_field.map(|e| 1.0 / e);
                res_vec
                    .fixed_rows_mut::<3>(start)
                    .copy_from(&(inv_scale - ref_inv_scale));
            }
        };
    apply_scale(
        ImuCalibrationJacobianIndices::gyro_scale_idx,
        &p.gyro_scale_vec,
        &ref_model_params.gyro_scale_vec,
    );
    apply_scale(
        ImuCalibrationJacobianIndices::accel_scale_idx,
        &p.accel_scale_vec,
        &ref_model_params.accel_scale_vec,
    );

    // NonOrthogonality (mapping matrix diff to vector)
    if jac_ind.gyro_non_orth_idx() >= 0 {
        let start = jac_ind.gyro_non_orth_idx() as usize;
        let diff = p.gyro_non_orth - ref_model_params.gyro_non_orth;

        let mut diff_vec = Vec6::zeros();
        diff_vec[0] = diff[(0, 1)]; // 0, 1
        diff_vec[1] = diff[(0, 2)]; // 0, 2
        diff_vec[2] = diff[(1, 0)]; // 1, 0
        diff_vec[3] = diff[(1, 2)]; // 1, 2
        diff_vec[4] = diff[(2, 0)]; // 2, 0
        diff_vec[5] = diff[(2, 1)]; // 2, 1

        res_vec.fixed_rows_mut::<6>(start).copy_from(&diff_vec);
    }

    if jac_ind.accel_non_orth_idx() >= 0 {
        let start = jac_ind.accel_non_orth_idx() as usize;
        let diff = p.accel_non_orth - ref_model_params.accel_non_orth;
        let diff_vec = Vec3::new(diff[(0, 1)], diff[(0, 2)], diff[(1, 2)]);
        res_vec.fixed_rows_mut::<3>(start).copy_from(&diff_vec);
    }

    // G-Sensitivity (9 dof)
    if jac_ind.gyro_g_sensitivity_idx() >= 0 {
        let start = jac_ind.gyro_g_sensitivity_idx() as usize;
        let diff = p.gyro_g_sensitivity_rad_sec_per_m_sec2
            - ref_model_params.gyro_g_sensitivity_rad_sec_per_m_sec2;
        res_vec
            .fixed_rows_mut::<9>(start)
            .copy_from(&diff.column_slice_to_vector());
    }

    // G2-Sensitivity (18 dof)
    if jac_ind.gyro_g2_sensitivity_idx() >= 0 {
        let start = jac_ind.gyro_g2_sensitivity_idx() as usize;
        let diff = p.gyro_g2_sensitivity_rad_sec_per_m2_sec4
            - ref_model_params.gyro_g2_sensitivity_rad_sec_per_m2_sec4;
        res_vec
            .fixed_rows_mut::<18>(start)
            .copy_from(&diff.column_slice_to_vector());
    }

    // Accel Axes Offset (6 dof: 3x3 columns 1 and 2)
    if jac_ind.accel_axes_offset_idx() >= 0 {
        let start = jac_ind.accel_axes_offset_idx() as usize;
        let diff = p.accel_axes_offset_m - ref_model_params.accel_axes_offset_m;
        let mut diff_vec = Vec6::zeros();
        diff_vec.fixed_rows_mut::<3>(0).copy_from(&diff.column(1));
        diff_vec.fixed_rows_mut::<3>(3).copy_from(&diff.column(2));
        res_vec.fixed_rows_mut::<6>(start).copy_from(&diff_vec);
    }

    // Non-Linearity (6 dof)
    apply_vec_n(
        ImuCalibrationJacobianIndices::gyro_non_linearity_idx,
        6,
        &p.gyro_non_linearity.fixed_view::<6, 1>(0, 0).into_owned(),
        &ref_model_params
            .gyro_non_linearity
            .fixed_view::<6, 1>(0, 0)
            .into_owned(),
    );
    apply_vec_n(
        ImuCalibrationJacobianIndices::accel_non_linearity_idx,
        6,
        &p.accel_non_linearity.fixed_view::<6, 1>(0, 0).into_owned(),
        &ref_model_params
            .accel_non_linearity
            .fixed_view::<6, 1>(0, 0)
            .into_owned(),
    );

    // Time Offsets (1 dof)
    if jac_ind.reference_imu_time_offset_idx() >= 0 {
        res_vec[jac_ind.reference_imu_time_offset_idx() as usize] =
            p.dt_reference_accel_sec - ref_model_params.dt_reference_accel_sec;
    }
    if jac_ind.gyro_accel_time_offset_idx() >= 0 {
        res_vec[jac_ind.gyro_accel_time_offset_idx() as usize] =
            p.dt_reference_gyro_sec - ref_model_params.dt_reference_gyro_sec;
    }

    Ok(())
}*/

/// Computes the compensated (undistorted) IMU measurement and the Jacobians of this measurement
/// with respect to the calibration parameters and the raw measurements.
#[allow(clippy::too_many_arguments, clippy::shadow_unrelated)]
pub fn get_compensated_imu_measurement_and_jac(
    p: &ImuMeasurementModelParameters,
    raw_gyro_rad_sec: &SignalStatistics,
    raw_accel_m_sec2: &SignalStatistics,
    compensated_gyro_rad_sec: &mut Vec3,
    compensated_accel_m_sec2: &mut Vec3,
    jac_ind: &ImuCalibrationJacobianIndices,
    calib_jac: &mut Mat6X, // 6 x N (N = error_state_size)
    meas_jac: &mut Mat66,  // 6 x 6 (w.r.t [d_raw_gyro, d_raw_accel])
) -> Result<(), &'static str> {
    if calib_jac.ncols() != jac_ind.error_state_size() as usize {
        return Err("get_compensated_imu_measurement_and_jac: incorrect Jacobian size");
    }
    calib_jac.fill(0.0);

    // Get inverse and scale matrices
    let accel_scale_inv_vec = p.accel_scale_vec.map(|x| 1.0 / x);
    let accel_non_orth_inv = p
        .accel_non_orth
        .try_inverse()
        .ok_or("Accel non-orth matrix is singular")?;
    let accel_scale_mat = accel_non_orth_inv * Mat33::from_diagonal(&accel_scale_inv_vec);

    let gyro_scale_inv_vec = p.gyro_scale_vec.map(|x| 1.0 / x);
    let gyro_non_orth_inv = p
        .gyro_non_orth
        .try_inverse()
        .ok_or("Gyro non-orth matrix is singular")?;
    let gyro_scale_mat = gyro_non_orth_inv * Mat33::from_diagonal(&gyro_scale_inv_vec);

    // --- 1. Gyro Non-Linearity Compensation ---
    // Compensation uses ALL available orders; Jacobian uses only up to jac_ind.gyro_non_linearity_ords()
    let mut linr_gyro = raw_gyro_rad_sec.average_signal;
    let mut d_linr_gyro_d_raw_gyro_diag = Vec3::repeat(1.0);
    let gyro_nl_ncols = p.gyro_non_linearity.ncols();
    let gyro_nl_jac_ords = jac_ind.gyro_non_linearity_ords() as usize;
    if gyro_nl_ncols > 0 || gyro_nl_jac_ords > 0 {
        // Precompute powers: power[k] = x^(k+2) for k=0..max_order-1
        let max_gyro_ords = gyro_nl_ncols.max(gyro_nl_jac_ords);
        let mut gyro_powers = vec![Vec3::zeros(); max_gyro_ords];
        gyro_powers[0] = linr_gyro.component_mul(&linr_gyro); // x^2
        for k in 1..max_gyro_ords {
            gyro_powers[k] = gyro_powers[k - 1].component_mul(&linr_gyro); // x^(k+2)
        }

        // Apply compensation for ALL available orders
        for k in 0..gyro_nl_ncols {
            linr_gyro += p.gyro_non_linearity.column(k).component_mul(&gyro_powers[k]);
        }

        // Compute Jacobian for only the orders we're estimating
        if jac_ind.gyro_non_linearity_idx() >= 0 {
            let idx = jac_ind.gyro_non_linearity_idx() as usize;
            for k in 0..gyro_nl_jac_ords {
                calib_jac
                    .fixed_view_mut::<3, 3>(0, idx + 3 * k)
                    .copy_from(&(gyro_scale_mat * Mat33::from_diagonal(&gyro_powers[k])));
            }
        }

        // d(linr_gyro)/d(raw_gyro) diagonal: 1 + sum_k((k+2) * coeff_k * x^(k+1))
        // Note: must use original raw signal, not the modified linr_gyro
        for k in 0..gyro_nl_ncols {
            let power_km1 = if k == 0 {
                raw_gyro_rad_sec.average_signal  // x^1
            } else {
                gyro_powers[k - 1]  // x^(k+1)
            };
            d_linr_gyro_d_raw_gyro_diag +=
                (k + 2) as f64 * p.gyro_non_linearity.column(k).component_mul(&power_km1);
        }
    }

    // --- 2. Accel Non-Linearity Compensation ---
    // Compensation uses ALL available orders; Jacobian uses only up to jac_ind.accel_non_linearity_ords()
    let mut linr_accel = raw_accel_m_sec2.average_signal;
    let mut d_linr_accel_d_raw_accel_diag = Vec3::repeat(1.0);
    let accel_nl_ncols = p.accel_non_linearity.ncols();
    let accel_nl_jac_ords = jac_ind.accel_non_linearity_ords() as usize;
    if accel_nl_ncols > 0 || accel_nl_jac_ords > 0 {
        // Precompute powers: power[k] = x^(k+2) for k=0..max_order-1
        let max_accel_ords = accel_nl_ncols.max(accel_nl_jac_ords);
        let mut accel_powers = vec![Vec3::zeros(); max_accel_ords];
        accel_powers[0] = linr_accel.component_mul(&linr_accel); // x^2
        for k in 1..max_accel_ords {
            accel_powers[k] = accel_powers[k - 1].component_mul(&linr_accel); // x^(k+2)
        }

        // Apply compensation for ALL available orders
        for k in 0..accel_nl_ncols {
            linr_accel += p.accel_non_linearity.column(k).component_mul(&accel_powers[k]);
        }

        // Compute Jacobian for only the orders we're estimating
        if jac_ind.accel_non_linearity_idx() >= 0 {
            let idx = jac_ind.accel_non_linearity_idx() as usize;
            for k in 0..accel_nl_jac_ords {
                calib_jac
                    .fixed_view_mut::<3, 3>(3, idx + 3 * k)
                    .copy_from(&(accel_scale_mat * Mat33::from_diagonal(&accel_powers[k])));
            }
        }

        // d(linr_accel)/d(raw_accel) diagonal: 1 + sum_k((k+2) * coeff_k * x^(k+1))
        // Note: must use original raw signal, not the modified linr_accel
        for k in 0..accel_nl_ncols {
            let power_km1 = if k == 0 {
                raw_accel_m_sec2.average_signal  // x^1
            } else {
                accel_powers[k - 1]  // x^(k+1)
            };
            d_linr_accel_d_raw_accel_diag +=
                (k + 2) as f64 * p.accel_non_linearity.column(k).component_mul(&power_km1);
        }
    }

    // --- 3. Gyro Scale/Non-Orthogonality Jacobians ---
    if jac_ind.gyro_scale_idx() >= 0 {
        let idx = jac_ind.gyro_scale_idx() as usize;
        calib_jac
            .fixed_view_mut::<3, 3>(0, idx)
            .copy_from(&(gyro_non_orth_inv * Mat33::from_diagonal(&linr_gyro)));
    }

    // Scaled gyo measurement
    let scaled_gyro = gyro_scale_mat * linr_gyro;

    if jac_ind.gyro_non_orth_idx() >= 0 {
        const K_ROWS: [usize; 6] = [0, 0, 1, 1, 2, 2];
        const K_COLS: [usize; 6] = [1, 2, 0, 2, 0, 1];
        let idx = jac_ind.gyro_non_orth_idx() as usize;

        for i in 0..6 {
            let r = K_ROWS[i];
            let c = K_COLS[i];

            let dnrr_dpi = -p.gyro_non_orth[(r, c)] / p.gyro_non_orth[(r, r)];
            let jac_col =
                -gyro_non_orth_inv.column(r) * (scaled_gyro[r] * dnrr_dpi + scaled_gyro[c]);

            calib_jac
                .fixed_view_mut::<3, 1>(0, idx + i)
                .copy_from(&jac_col);
        }
    }
    let d_gyro_d_raw_gyro = gyro_scale_mat * Mat33::from_diagonal(&d_linr_gyro_d_raw_gyro_diag);

    // --- 4. Apply Bias, G- and G2-sensitivity ---
    let raw_accel_sym_pow = sym_pow(&raw_accel_m_sec2.average_signal);
    *compensated_gyro_rad_sec = scaled_gyro
        - p.gyro_g_sensitivity_rad_sec_per_m_sec2 * raw_accel_m_sec2.average_signal
        - p.gyro_g2_sensitivity_rad_sec_per_m2_sec4 * raw_accel_sym_pow
        - p.gyro_bias_rad_sec;

    // --- 5. Gyro Measurement Jacobians (meas_jac), wrt raw Gyro/Accel ---
    let d_gyro_d_raw_accel = -p.gyro_g_sensitivity_rad_sec_per_m_sec2
        - p.gyro_g2_sensitivity_rad_sec_per_m2_sec4 * d_sym_pow(&raw_accel_m_sec2.average_signal);
    meas_jac
        .fixed_view_mut::<3, 3>(0, 0)
        .copy_from(&d_gyro_d_raw_gyro);
    meas_jac
        .fixed_view_mut::<3, 3>(0, 3)
        .copy_from(&d_gyro_d_raw_accel);

    // --- 6. Gyro Calibration Jacobians (w.r.t. G-Sens, G2-Sens, Bias) ---
    if jac_ind.gyro_g_sensitivity_idx() >= 0 {
        let idx = jac_ind.gyro_g_sensitivity_idx() as usize;
        for c in 0..3 {
            calib_jac
                .fixed_view_mut::<3, 3>(0, idx + 3 * c)
                .fill_diagonal(-raw_accel_m_sec2.average_signal[c]);
        }
    }

    if jac_ind.gyro_g2_sensitivity_idx() >= 0 {
        let idx = jac_ind.gyro_g2_sensitivity_idx() as usize;
        for c in 0..6 {
            calib_jac
                .fixed_view_mut::<3, 3>(0, idx + 3 * c)
                .fill_diagonal(-raw_accel_sym_pow[c]);
        }
    }

    if jac_ind.gyro_bias_idx() >= 0 {
        let idx = jac_ind.gyro_bias_idx() as usize;
        calib_jac.fixed_view_mut::<3, 3>(0, idx).fill_diagonal(-1.0);
    }

    // --- 7. Accel Scale Jacobian ---
    if jac_ind.accel_scale_idx() >= 0 {
        let idx = jac_ind.accel_scale_idx() as usize;
        calib_jac
            .fixed_view_mut::<3, 3>(3, idx)
            .copy_from(&(accel_non_orth_inv * Mat33::from_diagonal(&linr_accel)));
    }

    // --- 8. Axes Offset, get centered accel and compute Jacobians ---
    let mut centr_accel = linr_accel;
    let mut scaled_accel_add_d_non_orth2 = Vec3::zeros();
    let d_scaled_accel_d_raw_accel =
        accel_scale_mat * Mat33::from_diagonal(&d_linr_accel_d_raw_accel_diag);

    if p.accel_axes_offset_m.iter().any(|&x| x != 0.0) || jac_ind.accel_axes_offset_idx() >= 0 {
        // We use raw angular acceleration, as an approximation
        let omega_hat = hat(compensated_gyro_rad_sec);
        let omega_matrix = omega_hat * omega_hat + hat(&raw_gyro_rad_sec.rate);

        let off0 = p.accel_axes_offset_m.column(0);
        let off1 = p.accel_axes_offset_m.column(1);
        let v0 = omega_matrix * off0; // true accel applied at axis Y
        let v1 = omega_matrix * off1; // true accel applied at axis Z
        centr_accel[1] -= p.accel_scale_vec[1] * p.accel_non_orth.row(1).transpose().dot(&v0);
        centr_accel[2] -= p.accel_scale_vec[2] * p.accel_non_orth.row(2).transpose().dot(&v1);

        if jac_ind.accel_non_orth_idx() >= 0 {
            scaled_accel_add_d_non_orth2 = v0;
        }

        if jac_ind.accel_axes_offset_idx() >= 0 {
            let idx = jac_ind.accel_axes_offset_idx() as usize;
            calib_jac.fixed_view_mut::<3, 3>(3, idx).copy_from(
                &(-accel_non_orth_inv.column(1) * (p.accel_non_orth.row(1) * omega_matrix)),
            );
            calib_jac.fixed_view_mut::<3, 3>(3, idx + 3).copy_from(
                &(-accel_non_orth_inv.column(2) * (p.accel_non_orth.row(2) * omega_matrix)),
            );
        }

        // Jacobian of Axes Offset compensation w.r.t. compensated gyro
        // Dv/Dgyro: The expression is complex, a simpler SO3::hat(a)*b is -(SO3::hat(b)*a)
        let d_v0_d_gyro = hat(&(-omega_hat * off0)) + omega_hat * hat(&(-off0));
        let d_v1_d_gyro = hat(&(-omega_hat * off1)) + omega_hat * hat(&(-off1));

        let mut d_centr_accel_d_gyro = Mat33::zeros();
        d_centr_accel_d_gyro
            .row_mut(1)
            .copy_from(&(-p.accel_non_orth.row(1) * d_v0_d_gyro));
        d_centr_accel_d_gyro
            .row_mut(2)
            .copy_from(&(-p.accel_non_orth.row(2) * d_v1_d_gyro));

        // dependence of compensate accel on compensated gyro
        let d_accel_d_gyro = accel_non_orth_inv * d_centr_accel_d_gyro;

        // since compensated gyro depends on selected calibrations, compose those with
        // `d_accel_d_gyro` to obtained the dependence of compensated accel
        if jac_ind.gyro_bias_idx() >= 0 {
            let idx = jac_ind.gyro_bias_idx() as usize;
            let d_gaccel_d_gyro_bias = d_accel_d_gyro * calib_jac.fixed_view::<3, 3>(0, idx);
            calib_jac
                .fixed_view_mut::<3, 3>(3, idx)
                .copy_from(&d_gaccel_d_gyro_bias);
        }
        if jac_ind.gyro_scale_idx() >= 0 {
            let idx = jac_ind.gyro_scale_idx() as usize;
            let d_gaccel_d_gyro_scale = d_accel_d_gyro * calib_jac.fixed_view::<3, 3>(0, idx);
            calib_jac
                .fixed_view_mut::<3, 3>(3, idx)
                .copy_from(&d_gaccel_d_gyro_scale);
        }
        if jac_ind.gyro_non_orth_idx() >= 0 {
            let idx = jac_ind.gyro_non_orth_idx() as usize;
            let d_gaccel_d_gyro_non_orth = d_accel_d_gyro * calib_jac.fixed_view::<3, 6>(0, idx);
            calib_jac
                .fixed_view_mut::<3, 6>(3, idx)
                .copy_from(&d_gaccel_d_gyro_non_orth);
        }
        if jac_ind.gyro_g_sensitivity_idx() >= 0 {
            let idx = jac_ind.gyro_g_sensitivity_idx() as usize;
            let d_gaccel_d_gyro_g_sens = d_accel_d_gyro * calib_jac.fixed_view::<3, 9>(0, idx);
            calib_jac
                .fixed_view_mut::<3, 9>(3, idx)
                .copy_from(&d_gaccel_d_gyro_g_sens);
        }
        if jac_ind.gyro_g2_sensitivity_idx() >= 0 {
            let idx = jac_ind.gyro_g2_sensitivity_idx() as usize;
            let d_gaccel_d_gyro_g2_sens = d_accel_d_gyro * calib_jac.fixed_view::<3, 18>(0, idx);
            calib_jac
                .fixed_view_mut::<3, 18>(3, idx)
                .copy_from(&d_gaccel_d_gyro_g2_sens);
        }
        if jac_ind.gyro_non_linearity_idx() >= 0 {
            let idx = jac_ind.gyro_non_linearity_idx() as usize;
            let n_dof = 3 * jac_ind.gyro_non_linearity_ords() as usize;
            let d_gaccel_d_gyro_non_lin = d_accel_d_gyro * calib_jac.view((0, idx), (3, n_dof));
            calib_jac
                .view_mut((3, idx), (3, n_dof))
                .copy_from(&d_gaccel_d_gyro_non_lin);
        }

        // Propagate gyro measurement Jacobian to accel
        meas_jac
            .fixed_view_mut::<3, 3>(3, 0)
            .copy_from(&(d_accel_d_gyro * d_gyro_d_raw_gyro));
        meas_jac
            .fixed_view_mut::<3, 3>(3, 3)
            .copy_from(&(d_scaled_accel_d_raw_accel + d_accel_d_gyro * d_gyro_d_raw_accel));
    } else {
        meas_jac.fixed_view_mut::<3, 3>(3, 0).fill(0.0);
        meas_jac
            .fixed_view_mut::<3, 3>(3, 3)
            .copy_from(&d_scaled_accel_d_raw_accel);
    }

    // --- 9. Final Scaled Accel and Accel Non-Orth Jacobian ---
    let scaled_accel = accel_scale_mat * centr_accel;

    if jac_ind.accel_non_orth_idx() >= 0 {
        const K_ROWS: [usize; 3] = [0, 0, 1];
        const K_COLS: [usize; 3] = [1, 2, 2];
        let idx = jac_ind.accel_non_orth_idx() as usize;

        for i in 0..3 {
            let r = K_ROWS[i];
            let c = K_COLS[i];

            let mut s = scaled_accel;
            if i == 2 {
                s += scaled_accel_add_d_non_orth2;
            }
            let dnrr_dpi = -p.accel_non_orth[(r, c)] / p.accel_non_orth[(r, r)];
            let jac_col = -accel_non_orth_inv.column(r) * (s[r] * dnrr_dpi + s[c]);

            calib_jac
                .fixed_view_mut::<3, 1>(3, idx + i)
                .copy_from(&jac_col);
        }
    }

    // --- 10. Compensated Accel Measurement and Bias Jacobian ---
    *compensated_accel_m_sec2 = scaled_accel - p.accel_bias_m_sec2;

    if jac_ind.accel_bias_idx() >= 0 {
        let idx = jac_ind.accel_bias_idx() as usize;
        calib_jac
            .fixed_view_mut::<3, 3>(3, idx)
            .copy_from(&(-Mat33::identity()));
    }

    Ok(())
}

#[cfg(all(test, feature = "rc_tests"))]
mod tests {
    use crate::pre::defs::*;
    use crate::pre::imu_types::*;
    use crate::pre::preintegration::compensate_jac::*;
    use crate::pre::preintegration::imu_utils::*;
    // use rand::distributions::{Distribution, StandardNormal, Normal};
    use rand::{Rng, SeedableRng};
    use rand::rngs::StdRng;
    use rand_distr::StandardNormal; // thread_rng

    // Numeric Jacobian implementation (from TestCompensateJac.cpp)
    fn get_compensated_imu_measurement_and_numeric_jac(
        imu_params: &ImuMeasurementModelParameters,
        raw_gyro_rad_sec: &SignalStatistics,
        raw_accel_m_sec2: &SignalStatistics,
        compensated_gyro_rad_sec: &mut Vec3,
        compensated_accel_m_sec2: &mut Vec3,
        jac_ind: &ImuCalibrationJacobianIndices,
        calib_jac: &mut Mat6X,
        meas_jac: &mut Mat66,
    ) {
        const EPS: f64 = 5e-9;
        let e_state_size = jac_ind.error_state_size();

        // Compute nominal value
        imu_params.get_compensated_imu_measurement(
            raw_gyro_rad_sec,
            raw_accel_m_sec2,
            compensated_gyro_rad_sec,
            compensated_accel_m_sec2,
        );

        // ------------------------------------
        // 1. Calib Jacobian (Numeric)
        // ------------------------------------
        for i in 0..e_state_size {
            let mut delta = VecX::zeros(e_state_size);

            // Plus step
            delta[(i, 0)] = EPS;
            let mut imu_params_p = imu_params.clone();
            box_plus(&mut imu_params_p, jac_ind, &delta).unwrap();
            let mut comp_g_p = Vec3::zeros();
            let mut comp_a_p = Vec3::zeros();
            imu_params_p.get_compensated_imu_measurement(
                raw_gyro_rad_sec,
                raw_accel_m_sec2,
                &mut comp_g_p,
                &mut comp_a_p,
            );
            let meas_p = Vec6::new(
                comp_g_p[0],
                comp_g_p[1],
                comp_g_p[2],
                comp_a_p[0],
                comp_a_p[1],
                comp_a_p[2],
            );

            // Minus step
            delta[(i, 0)] = -EPS;
            let mut imu_params_m = imu_params.clone();
            box_plus(&mut imu_params_m, jac_ind, &delta).unwrap();
            let mut comp_g_m = Vec3::zeros();
            let mut comp_a_m = Vec3::zeros();
            imu_params_m.get_compensated_imu_measurement(
                raw_gyro_rad_sec,
                raw_accel_m_sec2,
                &mut comp_g_m,
                &mut comp_a_m,
            );
            let meas_m = Vec6::new(
                comp_g_m[0],
                comp_g_m[1],
                comp_g_m[2],
                comp_a_m[0],
                comp_a_m[1],
                comp_a_m[2],
            );

            // Jacobian column
            let jac_col = (meas_p - meas_m) / (2.0 * EPS);
            calib_jac.column_mut(i).copy_from(&jac_col);
        }

        // ------------------------------------
        // 2. Measurement Jacobian (Numeric)
        // ------------------------------------
        for i in 0..6 {
            // columns for raw gyro/accel (3 for gyro, 3 for accel)
            let mut raw_p_gyro = raw_gyro_rad_sec.average_signal;
            let mut raw_p_accel = raw_accel_m_sec2.average_signal;
            let mut raw_m_gyro = raw_gyro_rad_sec.average_signal;
            let mut raw_m_accel = raw_accel_m_sec2.average_signal;

            if i < 3 {
                // Gyro columns
                raw_p_gyro[i] += EPS;
                raw_m_gyro[i] -= EPS;
            } else {
                // Accel columns
                raw_p_accel[i - 3] += EPS;
                raw_m_accel[i - 3] -= EPS;
            }

            // Plus step
            let mut comp_g_p = Vec3::zeros();
            let mut comp_a_p = Vec3::zeros();
            let raw_sig_p_gyro = SignalStatistics {
                average_signal: raw_p_gyro,
                rate: raw_gyro_rad_sec.rate,
            };
            let raw_sig_p_accel = SignalStatistics {
                average_signal: raw_p_accel,
                rate: raw_accel_m_sec2.rate,
            };
            imu_params.get_compensated_imu_measurement(
                &raw_sig_p_gyro,
                &raw_sig_p_accel,
                &mut comp_g_p,
                &mut comp_a_p,
            );
            let meas_p = Vec6::new(
                comp_g_p[0],
                comp_g_p[1],
                comp_g_p[2],
                comp_a_p[0],
                comp_a_p[1],
                comp_a_p[2],
            );

            // Minus step
            let mut comp_g_m = Vec3::zeros();
            let mut comp_a_m = Vec3::zeros();
            let raw_sig_m_gyro = SignalStatistics {
                average_signal: raw_m_gyro,
                rate: raw_gyro_rad_sec.rate,
            };
            let raw_sig_m_accel = SignalStatistics {
                average_signal: raw_m_accel,
                rate: raw_accel_m_sec2.rate,
            };
            imu_params.get_compensated_imu_measurement(
                &raw_sig_m_gyro,
                &raw_sig_m_accel,
                &mut comp_g_m,
                &mut comp_a_m,
            );
            let meas_m = Vec6::new(
                comp_g_m[0],
                comp_g_m[1],
                comp_g_m[2],
                comp_a_m[0],
                comp_a_m[1],
                comp_a_m[2],
            );

            // Jacobian column
            let jac_col = (meas_p - meas_m) / (2.0 * EPS);
            meas_jac.column_mut(i).copy_from(&jac_col);
        }
    }

    fn random_vec3<R: Rng>(rng: &mut R, stddev: f64) -> Vec3 {
        Vec3::from_fn(|_, _| rng.sample::<f64, _>(StandardNormal) * stddev)
    }

    // Test helper to generate random parameters
    fn random_params<R: Rng>(
        rng: &mut R,
        stddev: f64,
        jac_ind: &ImuCalibrationJacobianIndices,
    ) -> ImuMeasurementModelParameters {
        let mut p = factory_imu_params();
        let delta = VecX::from_fn(jac_ind.error_state_size(), |_, _| {
            rng.sample::<f64, _>(StandardNormal) * stddev
        });
        box_plus(&mut p, &jac_ind, &delta).unwrap();
        p
    }

    /// Helper function to test Jacobians with configurable non-linearity orders
    fn test_jacobians_with_nonlinearity_orders(
        nl_ords: u8,
        num_tests: usize,
        seed: u64,
        tolerance: f64,
    ) {
        let mut rng = StdRng::seed_from_u64(seed);

        // Create options with specified non-linearity orders
        let est_opts = ImuCalibrationOptions::with_options(
            true, true, true, true, true, true, true, true, true,
            nl_ords, nl_ords, true, true,
        );
        let jac_ind = ImuCalibrationJacobianIndices::from_options(&est_opts);
        let e_state_size = jac_ind.error_state_size();
        let mut calib_jac_max_delta = Mat6X::zeros(e_state_size);
        let mut meas_jac_max_delta = Mat66::zeros();

        // Loop over selected estimation options combinations
        for _ in 0..num_tests {
            let p = random_params(&mut rng, 0.05, &jac_ind);

            let raw_gyro_rad_sec = SignalStatistics {
                average_signal: random_vec3(&mut rng, 1.0),
                rate: random_vec3(&mut rng, 1.0),
            };
            let raw_accel_m_sec2 = SignalStatistics {
                average_signal: random_vec3(&mut rng, 1.0),
                rate: random_vec3(&mut rng, 1.0),
            };

            let mut compensated_gyro_rad_sec = Vec3::zeros();
            let mut compensated_accel_m_sec2 = Vec3::zeros();

            let mut num_calib_jac = Mat6X::zeros(e_state_size);
            let mut num_meas_jac = Mat66::zeros();

            get_compensated_imu_measurement_and_numeric_jac(
                &p,
                &raw_gyro_rad_sec,
                &raw_accel_m_sec2,
                &mut compensated_gyro_rad_sec,
                &mut compensated_accel_m_sec2,
                &jac_ind,
                &mut num_calib_jac,
                &mut num_meas_jac,
            );

            let mut anl_calib_jac = Mat6X::zeros(e_state_size);
            let mut anl_meas_jac = Mat66::zeros();
            let mut comp_g_alt = Vec3::zeros();
            let mut comp_a_alt = Vec3::zeros();

            get_compensated_imu_measurement_and_jac(
                &p,
                &raw_gyro_rad_sec,
                &raw_accel_m_sec2,
                &mut comp_g_alt,
                &mut comp_a_alt,
                &jac_ind,
                &mut anl_calib_jac,
                &mut anl_meas_jac,
            )
            .unwrap();

            // Check measurements
            assert!((compensated_gyro_rad_sec - comp_g_alt).norm() < 1e-5);
            assert!((compensated_accel_m_sec2 - comp_a_alt).norm() < 1e-5);

            // Update max deltas for Jacobians
            calib_jac_max_delta
                .view_mut((0, 0), (6, e_state_size))
                .zip_apply(
                    &((&num_calib_jac - &anl_calib_jac)
                        .abs()
                        .view((0, 0), (6, e_state_size))),
                    |a, b| *a = a.max(b),
                );

            meas_jac_max_delta
                .zip_apply(&(&num_meas_jac - &anl_meas_jac).abs(), |a, b| *a = a.max(b));
        }

        // Print deltas
        let arrival_ranges = vec![("gyro".to_string(), 0, 3), ("accel".to_string(), 3, 3)];

        println!(
            "Imu Calib Jacobian Delta (nl_ords={}, max of {} tests):\n{}",
            nl_ords,
            num_tests,
            printable_imu_calib_jac_delta(
                calib_jac_max_delta.as_view(),
                &jac_ind,
                &arrival_ranges,
                tolerance
            )
        );

        println!(
            "Imu Meas Jacobian Delta (nl_ords={}, max of {} tests):\n{}",
            nl_ords,
            num_tests,
            printable_imu_meas_jac_delta(&meas_jac_max_delta, &arrival_ranges, tolerance)
        );

        // Assert max deltas are within tolerance
        let calib_max = calib_jac_max_delta.abs().max();
        let meas_max = meas_jac_max_delta.abs().max();
        assert!(
            calib_max < tolerance,
            "Calib Jacobian max delta {} exceeds tolerance {} for nl_ords={}",
            calib_max, tolerance, nl_ords
        );
        assert!(
            meas_max < tolerance,
            "Meas Jacobian max delta {} exceeds tolerance {} for nl_ords={}",
            meas_max, tolerance, nl_ords
        );
    }

    #[test]
    fn test_compensated_jac_against_numeric() {
        // Original test with nl_ords=2 (x^2 and x^3 terms)
        test_jacobians_with_nonlinearity_orders(2, 20, 42, 1.5e-6);
    }

    #[test]
    fn test_compensated_jac_nl_ords_3() {
        // Test with nl_ords=3 (x^2, x^3, x^4 terms)
        test_jacobians_with_nonlinearity_orders(3, 20, 43, 1.5e-6);
    }

    #[test]
    fn test_compensated_jac_nl_ords_4() {
        // Test with nl_ords=4 (x^2, x^3, x^4, x^5 terms)
        test_jacobians_with_nonlinearity_orders(4, 20, 44, 1.5e-6);
    }

    #[test]
    fn test_compensated_jac_nl_ords_0() {
        // Test with nl_ords=0 (no non-linearity)
        test_jacobians_with_nonlinearity_orders(0, 20, 45, 1.5e-6);
    }
}
