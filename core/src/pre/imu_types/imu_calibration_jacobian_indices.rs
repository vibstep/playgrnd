// SPDX-License-Identifier: MIT
// Copyright (c) 2026 Vibslop

use crate::pre::imu_types::ImuCalibrationOptions;

/// Structure which stores the indices of the different Imu Calibration Variables in the Jacobian. -1
/// values correspond to unused variables.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct ImuCalibrationJacobianIndices {
    // Max columns of the jacobian.

    gyro_bias_idx: i32,
    accel_bias_idx: i32,
    gyro_scale_idx: i32,
    accel_scale_idx: i32,
    gyro_non_orth_idx: i32,
    accel_non_orth_idx: i32,
    gyro_g_sensitivity_idx: i32,
    gyro_g2_sensitivity_idx: i32,
    accel_axes_offset_idx: i32,
    gyro_non_linearity_idx: i32,
    gyro_non_linearity_ords: u8,
    accel_non_linearity_idx: i32,
    accel_non_linearity_ords: u8,
    reference_imu_time_offset_idx: i32,
    gyro_accel_time_offset_idx: i32,

    error_state_size: usize,
}

impl Default for ImuCalibrationJacobianIndices {
    fn default() -> Self {
        Self {
            gyro_bias_idx: -1,
            accel_bias_idx: -1,
            gyro_scale_idx: -1,
            accel_scale_idx: -1,
            gyro_non_orth_idx: -1,
            accel_non_orth_idx: -1,
            gyro_g_sensitivity_idx: -1,
            gyro_g2_sensitivity_idx: -1,
            accel_axes_offset_idx: -1,
            gyro_non_linearity_idx: -1,
            gyro_non_linearity_ords: 0,
            accel_non_linearity_idx: -1,
            accel_non_linearity_ords: 0,
            reference_imu_time_offset_idx: -1,
            gyro_accel_time_offset_idx: -1,
            error_state_size: 0,
        }
    }
}

impl ImuCalibrationJacobianIndices {
    pub const K_MAX_CALIBRATION_STATE_SIZE: usize = 68;

    pub fn from_options(estimation_options: &ImuCalibrationOptions) -> Self {
        let mut indices = ImuCalibrationJacobianIndices::default();
        indices.compute_indices(estimation_options);
        indices
    }

    /// Computes the indices for the Jacobians given the ImuCalibrationOptions.
    pub fn compute_indices(&mut self, estimation_options: &ImuCalibrationOptions) {
        let mut running_idx: i32 = 0;

        macro_rules! compute_index {
            ($option:expr, $idx_field:ident, $size:expr) => {
                if $option {
                    self.$idx_field = running_idx;
                    running_idx += $size;
                } else {
                    self.$idx_field = -1;
                }
            };
        }

        compute_index!(estimation_options.gyro_bias, gyro_bias_idx, 3);
        compute_index!(estimation_options.accel_bias, accel_bias_idx, 3);
        compute_index!(estimation_options.gyro_scale, gyro_scale_idx, 3);
        compute_index!(estimation_options.accel_scale, accel_scale_idx, 3);
        compute_index!(estimation_options.gyro_non_orth, gyro_non_orth_idx, 6);
        compute_index!(estimation_options.accel_non_orth, accel_non_orth_idx, 3);
        compute_index!(estimation_options.gyro_g_sensitivity, gyro_g_sensitivity_idx, 9);
        compute_index!(estimation_options.gyro_g2_sensitivity, gyro_g2_sensitivity_idx, 18);
        compute_index!(estimation_options.accel_axes_offset, accel_axes_offset_idx, 6);

        // Gyro non-linearity: 3 DOF per order
        self.gyro_non_linearity_ords = estimation_options.gyro_non_linearity_ords;
        if estimation_options.gyro_non_linearity_ords > 0 {
            self.gyro_non_linearity_idx = running_idx;
            running_idx += 3 * estimation_options.gyro_non_linearity_ords as i32;
        } else {
            self.gyro_non_linearity_idx = -1;
        }

        // Accel non-linearity: 3 DOF per order
        self.accel_non_linearity_ords = estimation_options.accel_non_linearity_ords;
        if estimation_options.accel_non_linearity_ords > 0 {
            self.accel_non_linearity_idx = running_idx;
            running_idx += 3 * estimation_options.accel_non_linearity_ords as i32;
        } else {
            self.accel_non_linearity_idx = -1;
        }

        compute_index!(estimation_options.reference_imu_time_offset, reference_imu_time_offset_idx, 1);
        compute_index!(estimation_options.gyro_accel_time_offset, gyro_accel_time_offset_idx, 1);

        self.error_state_size = running_idx as usize;
    }

    /// Recreeate the estimation options that these Jacobian indices were constructed from.
    pub fn get_estimation_options(&self) -> ImuCalibrationOptions {
        ImuCalibrationOptions::with_options(
            self.accel_bias_idx() >= 0,
            self.gyro_bias_idx() >= 0,
            self.accel_scale_idx() >= 0,
            self.gyro_scale_idx() >= 0,
            self.gyro_non_orth_idx() >= 0,
            self.accel_non_orth_idx() >= 0,
            self.gyro_g_sensitivity_idx() >= 0,
            self.gyro_g2_sensitivity_idx() >= 0,
            self.accel_axes_offset_idx() >= 0,
            self.gyro_non_linearity_ords,
            self.accel_non_linearity_ords,
            self.reference_imu_time_offset_idx() >= 0,
            self.gyro_accel_time_offset_idx() >= 0,
        )
    }

    // Accessors
    pub fn gyro_bias_idx(&self) -> i32 { self.gyro_bias_idx }
    pub fn accel_bias_idx(&self) -> i32 { self.accel_bias_idx }
    pub fn gyro_scale_idx(&self) -> i32 { self.gyro_scale_idx }
    pub fn accel_scale_idx(&self) -> i32 { self.accel_scale_idx }
    pub fn gyro_non_orth_idx(&self) -> i32 { self.gyro_non_orth_idx }
    pub fn accel_non_orth_idx(&self) -> i32 { self.accel_non_orth_idx }
    pub fn gyro_g_sensitivity_idx(&self) -> i32 { self.gyro_g_sensitivity_idx }
    pub fn gyro_g2_sensitivity_idx(&self) -> i32 { self.gyro_g2_sensitivity_idx }
    pub fn accel_axes_offset_idx(&self) -> i32 { self.accel_axes_offset_idx }
    pub fn gyro_non_linearity_idx(&self) -> i32 { self.gyro_non_linearity_idx }
    pub fn gyro_non_linearity_ords(&self) -> u8 { self.gyro_non_linearity_ords }
    pub fn accel_non_linearity_idx(&self) -> i32 { self.accel_non_linearity_idx }
    pub fn accel_non_linearity_ords(&self) -> u8 { self.accel_non_linearity_ords }
    pub fn reference_imu_time_offset_idx(&self) -> i32 { self.reference_imu_time_offset_idx }
    pub fn gyro_accel_time_offset_idx(&self) -> i32 { self.gyro_accel_time_offset_idx }
    pub fn error_state_size(&self) -> usize { self.error_state_size }
}