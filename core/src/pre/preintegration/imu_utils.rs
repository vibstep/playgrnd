// SPDX-License-Identifier: MIT
// Copyright (c) 2026 Vibslop

use crate::pre::defs::*;

use crate::pre::imu_types::{ImuCalibrationJacobianIndices, ImuMeasurementModelParameters};
use std::fmt::Write;

/// Apply normalization as after `boxPlus`, enforcing constraints.
pub fn normalize_imu_params(p: &mut ImuMeasurementModelParameters) {
    // Gyro Non-Orthogonality: enforce unit row norms
    let g01 = p.gyro_non_orth[(0, 1)];
    let g02 = p.gyro_non_orth[(0, 2)];
    let g10 = p.gyro_non_orth[(1, 0)];
    let g12 = p.gyro_non_orth[(1, 2)];
    let g20 = p.gyro_non_orth[(2, 0)];
    let g21 = p.gyro_non_orth[(2, 1)];
    p.gyro_non_orth[(0, 0)] = (1.0 - g01 * g01 - g02 * g02).sqrt();
    p.gyro_non_orth[(1, 1)] = (1.0 - g10 * g10 - g12 * g12).sqrt();
    p.gyro_non_orth[(2, 2)] = (1.0 - g20 * g20 - g21 * g21).sqrt();

    // Accel Non-Orthogonality: enforce unit row norms and zero lower triangle
    let a01 = p.accel_non_orth[(0, 1)];
    let a02 = p.accel_non_orth[(0, 2)];
    let a12 = p.accel_non_orth[(1, 2)];
    p.accel_non_orth[(0, 0)] = (1.0 - a01 * a01 - a02 * a02).sqrt();
    p.accel_non_orth[(1, 1)] = (1.0 - a12 * a12).sqrt();
    p.accel_non_orth[(2, 2)] = 1.0;
    p.accel_non_orth[(1, 0)] = 0.0;
    p.accel_non_orth[(2, 0)] = 0.0;
    p.accel_non_orth[(2, 1)] = 0.0;
}

/// Return a factory calibration value.
pub fn factory_imu_params() -> ImuMeasurementModelParameters {
    let mut p = ImuMeasurementModelParameters::new();

    p.gyro_bias_rad_sec = Vec3::new(
        0.001339819049462676,
        0.0001755904668243602,
        -0.001454736455343664,
    );
    p.accel_bias_m_sec2 = Vec3::new(
        -0.03137952834367752,
        -0.1199406236410141,
        0.04399538785219193,
    );
    p.gyro_scale_vec = Vec3::new(0.9975922107696533, 0.9992708563804626, 1.002429008483887);
    p.accel_scale_vec = Vec3::new(1.00313138961792, 0.9989509582519531, 1.00210428237915);
    p.accel_non_orth[(0, 1)] = 1.941762820933945e-05;
    p.accel_non_orth[(0, 2)] = -0.000217802997212857;
    p.accel_non_orth[(1, 2)] = -0.002304504392668605;
    p.gyro_non_orth[(0, 1)] = -0.003904011566191912;
    p.gyro_non_orth[(0, 2)] = 4.595328937284648e-05;
    p.gyro_non_orth[(1, 0)] = 0.003785371780395508;
    p.gyro_non_orth[(1, 2)] = -0.001455615041777492;
    p.gyro_non_orth[(2, 0)] = 0.0010240338742733;
    p.gyro_non_orth[(2, 1)] = 0.003811037633568048;
    p.dt_reference_accel_sec = 0.002755688270553946;
    p.dt_reference_gyro_sec = 0.004112016409635544;

    normalize_imu_params(&mut p);
    p
}

use nalgebra::{Dyn, MatrixView};

/// Returns printable string with calib jacobian blocks delta.
pub fn printable_imu_calib_jac_delta(
    j: MatrixView<'_, f64, Dyn, Dyn>,
    jac_ind: &ImuCalibrationJacobianIndices,
    arrival_ranges: &[(String, usize, usize)], // (name, start_row, num_rows)
    epsilon_check: f64,
) -> String {
    let mut ss = String::new();
    let ok = "\x1b[32mOK\x1b[0m"; // ANSI green
    let fail = "\x1b[31mFAIL\x1b[0m"; // ANSI red

    for (name, start_row, num_rows) in arrival_ranges {
        writeln!(
            &mut ss,
            "\n-- Blocks for range '{}' (rows {}..{}) --",
            name,
            start_row,
            start_row + num_rows - 1
        )
        .unwrap();

        let mut show_field = |field_name: &str, start_col: i32, dofs: usize| {
            if start_col < 0 {
                return;
            }

            let start_col = start_col as usize;

            let block = j.view((*start_row, start_col), (*num_rows, dofs));
            let max_delta = block.iter().map(|v| v.abs()).fold(0.0, f64::max);

            let status = if max_delta < epsilon_check { ok } else { fail };

            writeln!(
                &mut ss,
                " [{}] |d({})/d({})| ͚ = {:.7e}",
                status, name, field_name, max_delta
            )
            .unwrap();
        };

        show_field("gyroBias", jac_ind.gyro_bias_idx(), 3);
        show_field("accelBias", jac_ind.accel_bias_idx(), 3);
        show_field("gyroScale", jac_ind.gyro_scale_idx(), 3);
        show_field("accelScale", jac_ind.accel_scale_idx(), 3);
        show_field("gyroNonOrth", jac_ind.gyro_non_orth_idx(), 6);
        show_field("accelNonOrth", jac_ind.accel_non_orth_idx(), 3);
        show_field("gyroGSensitivity", jac_ind.gyro_g_sensitivity_idx(), 9);
        show_field("gyroG2Sensitivity", jac_ind.gyro_g2_sensitivity_idx(), 18);
        show_field("accelAxesOffset", jac_ind.accel_axes_offset_idx(), 6);
        show_field("gyroNonLinearity", jac_ind.gyro_non_linearity_idx(), 3 * jac_ind.gyro_non_linearity_ords() as usize);
        show_field("accelNonLinearity", jac_ind.accel_non_linearity_idx(), 3 * jac_ind.accel_non_linearity_ords() as usize);
        show_field("refImuTOffset", jac_ind.reference_imu_time_offset_idx(), 1);
        show_field("gyroAccelTOffset", jac_ind.gyro_accel_time_offset_idx(), 1);
    }

    ss
}

/// Returns printable string with measurement jacobian blocks delta.
pub fn printable_imu_meas_jac_delta(
    j: &Mat66,
    arrival_ranges: &[(String, usize, usize)], // (name, start_row, num_rows)
    epsilon_check: f64,
) -> String {
    let mut ss = String::new();
    let ok = "\x1b[32mOK\x1b[0m";
    let fail = "\x1b[31mFAIL\x1b[0m";

    // The columns of the 6x6 measurement Jacobian are: [d_raw_gyro (3), d_raw_accel (3)]
    let col_ranges = vec![("dGyro", 0, 3), ("dAccel", 3, 3)];

    for (range_name, start_row, num_rows) in arrival_ranges {
        writeln!(
            &mut ss,
            "\n-- Blocks for range '{}' (rows {}..{}) --",
            range_name,
            start_row,
            start_row + num_rows - 1
        )
        .unwrap();

        for (col_name, start_col, num_cols) in &col_ranges {
            let block = j.view((*start_row, *start_col), (*num_rows, *num_cols));
            let max_delta = block.iter().map(|v| v.abs()).fold(0.0, f64::max);

            let status = if max_delta < epsilon_check { ok } else { fail };

            writeln!(
                &mut ss,
                " [{}] |d({})/d({})| ͚ = {:.7e}",
                status, range_name, col_name, max_delta
            )
            .unwrap();
        }
    }
    ss
}
