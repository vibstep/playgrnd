// SPDX-License-Identifier: MIT
// Copyright (c) 2026 Vibslop

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct ImuCalibrationOptions {
    pub accel_bias: bool,
    pub gyro_bias: bool,
    pub accel_scale: bool,
    pub gyro_scale: bool,
    pub gyro_non_orth: bool,
    pub accel_non_orth: bool,
    pub gyro_g_sensitivity: bool,
    pub gyro_g2_sensitivity: bool,
    pub accel_axes_offset: bool,
    /// Number of non-linearity orders to estimate for gyro (0=disabled, each order adds 3 DOF)
    /// Order k corresponds to coefficient for x^(k+1), so ords=2 means x^2 and x^3 terms.
    pub gyro_non_linearity_ords: u8,
    /// Number of non-linearity orders to estimate for accel (0=disabled, each order adds 3 DOF)
    pub accel_non_linearity_ords: u8,
    pub reference_imu_time_offset: bool,
    pub gyro_accel_time_offset: bool,
}

impl Default for ImuCalibrationOptions {
    fn default() -> Self {
        Self {
            accel_bias: false,
            gyro_bias: false,
            accel_scale: false,
            gyro_scale: false,
            gyro_non_orth: false,
            accel_non_orth: false,
            gyro_g_sensitivity: false,
            gyro_g2_sensitivity: false,
            accel_axes_offset: false,
            gyro_non_linearity_ords: 0,
            accel_non_linearity_ords: 0,
            reference_imu_time_offset: false,
            gyro_accel_time_offset: false,
        }
    }
}

impl ImuCalibrationOptions {
    /// total number of estimation option combinations (used for tests): 2^13 (correction from 2^8)
    pub const K_NUM_TOTAL_COMBINATIONS: usize = 8192; 

    pub fn new_all(option: bool) -> Self {
        let nl_ords = if option { 2 } else { 0 };
        Self {
            accel_bias: option,
            gyro_bias: option,
            accel_scale: option,
            gyro_scale: option,
            gyro_non_orth: option,
            accel_non_orth: option,
            gyro_g_sensitivity: option,
            gyro_g2_sensitivity: option,
            accel_axes_offset: option,
            gyro_non_linearity_ords: nl_ords,
            accel_non_linearity_ords: nl_ords,
            reference_imu_time_offset: option,
            gyro_accel_time_offset: option,
        }
    }

    // Constructor corresponding to the C++ version's parameterized constructor
    pub fn with_options(
        accel_b: bool,
        gyro_b: bool,
        accel_sc: bool,
        gyro_sc: bool,
        gyro_non_o: bool,
        accel_non_o: bool,
        gyro_g_sens: bool,
        gyro_g2_sens: bool,
        accel_axes_of: bool,
        gyro_nonl_ords: u8,
        accel_nonl_ords: u8,
        ref_imu_time_offset: bool,
        gyro_accel_time_offset: bool,
    ) -> Self {
        Self {
            accel_bias: accel_b,
            gyro_bias: gyro_b,
            accel_scale: accel_sc,
            gyro_scale: gyro_sc,
            gyro_non_orth: gyro_non_o,
            accel_non_orth: accel_non_o,
            gyro_g_sensitivity: gyro_g_sens,
            gyro_g2_sensitivity: gyro_g2_sens,
            accel_axes_offset: accel_axes_of,
            gyro_non_linearity_ords: gyro_nonl_ords,
            accel_non_linearity_ords: accel_nonl_ords,
            reference_imu_time_offset: ref_imu_time_offset,
            gyro_accel_time_offset: gyro_accel_time_offset,
        }
    }

    /// returns ImuCalibrationOptions with the complementary (opposite) settings
    pub fn complementary(&self) -> Self {
        Self::with_options(
            !self.accel_bias,
            !self.gyro_bias,
            !self.accel_scale,
            !self.gyro_scale,
            !self.gyro_non_orth,
            !self.accel_non_orth,
            !self.gyro_g_sensitivity,
            !self.gyro_g2_sensitivity,
            !self.accel_axes_offset,
            if self.gyro_non_linearity_ords == 0 { 2 } else { 0 },
            if self.accel_non_linearity_ords == 0 { 2 } else { 0 },
            !self.reference_imu_time_offset,
            !self.gyro_accel_time_offset,
        )
    }

    /// helper function used for tests
    pub fn only_biases() -> Self {
        Self::with_options(
            true, true, false, false, false, false, false, false, false, 0, 0, false, false,
        )
    }

    /// helper function used for tests
    pub fn all_except_time_offsets() -> Self {
        Self::with_options(
            true, true, true, true, true, true, true, true, true, 2, 2, false, false,
        )
    }

    /// Helper function for sweeping through all estimation options for testing.
    pub fn get_test_estimation_options(i: usize) -> Self {
        Self::with_options(
            (i / 1) % 2 != 0,
            (i / 2) % 2 != 0,
            (i / 4) % 2 != 0,
            (i / 8) % 2 != 0,
            (i / 16) % 2 != 0,
            (i / 32) % 2 != 0,
            (i / 64) % 2 != 0,
            (i / 128) % 2 != 0,
            (i / 256) % 2 != 0,                            // 9th bit
            if (i / 512) % 2 != 0 { 2 } else { 0 },        // 10th bit -> gyro_non_linearity_ords
            if (i / 1024) % 2 != 0 { 2 } else { 0 },       // 11th bit -> accel_non_linearity_ords
            (i / 2048) % 2 != 0,                           // 12th bit
            (i / 4096) % 2 != 0,                           // 13th bit
        )
    }

    /// Helper function to get the error state size for a given option
    pub fn error_state_size(&self) -> usize {
        let mut error_state_size = 0;

        error_state_size += if self.gyro_bias { 3 } else { 0 };
        error_state_size += if self.accel_bias { 3 } else { 0 };
        error_state_size += if self.gyro_scale { 3 } else { 0 };
        error_state_size += if self.accel_scale { 3 } else { 0 };
        error_state_size += if self.gyro_non_orth { 6 } else { 0 };
        error_state_size += if self.accel_non_orth { 3 } else { 0 };
        error_state_size += if self.gyro_g_sensitivity { 9 } else { 0 };
        error_state_size += if self.gyro_g2_sensitivity { 18 } else { 0 };
        error_state_size += if self.accel_axes_offset { 6 } else { 0 };
        error_state_size += 3 * self.gyro_non_linearity_ords as usize;
        error_state_size += 3 * self.accel_non_linearity_ords as usize;
        error_state_size += if self.reference_imu_time_offset { 1 } else { 0 };
        error_state_size += if self.gyro_accel_time_offset { 1 } else { 0 };

        error_state_size
    }
}