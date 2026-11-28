// SPDX-License-Identifier: MIT
// Copyright (c) 2026 Vibslop

use crate::pre::defs::*;

// Assuming SignalStatistics is defined as follows (see below for full definition)
use crate::pre::imu_types::SignalStatistics;

/// IMU model parameters. All parameters describe how a true acceleration/angular velocity is
/// distorted into the measured reading.
/// "true" = "compensated" = "undistorted"
/// "measured" = "raw" = "distorted"
///
/// a_measured = get_accel_scale_mat() * (a_true + accel_bias_m_sec2)
/// w_measured = get_gyro_scale_mat() * (w_true + gyro_bias_rad_sec)
#[derive(Debug, Clone)]
pub struct ImuMeasurementModelParameters {
    /// The scale of each of the gyro axes.
    pub gyro_scale_vec: Vec3,

    /// The scale of each of the accel axes.
    pub accel_scale_vec: Vec3,

    /// Additive bias, m/sec^2 in the rectified (aka compensated, calibrated) accel frame.
    pub accel_bias_m_sec2: Vec3,

    /// Additive bias, rad/sec in the rectified gyro frame.
    pub gyro_bias_rad_sec: Vec3,

    /// NonOrthogonality of accel axes. Each row of the matrix must be unit norm. This is upper
    /// triangular.
    pub accel_non_orth: Mat33,

    /// NonOrthogonality of gyro axes. Each row of the matrix must be unit norm.
    pub gyro_non_orth: Mat33,

    /// G-sensitivity
    pub gyro_g_sensitivity_rad_sec_per_m_sec2: Mat33,

    /// G2-sensitivity
    pub gyro_g2_sensitivity_rad_sec_per_m2_sec4: Mat36,

    /// offset of acceleration axes
    pub accel_axes_offset_m: Mat32,

    /// Nonlinearity for gyro: 3 rows x N columns, where column k contains coefficients for x^(k+2).
    /// E.g., with 2 columns: col 0 = coefficients for x^2, col 1 = coefficients for x^3.
    pub gyro_non_linearity: Mat3X,

    /// Nonlinearity for accel: 3 rows x N columns, same structure as gyro_non_linearity.
    pub accel_non_linearity: Mat3X,

    /// The time offsets of the recorded timestamps.
    pub dt_reference_accel_sec: f64,
    pub dt_reference_gyro_sec: f64,
}

impl Default for ImuMeasurementModelParameters {
    fn default() -> Self {
        Self::new()
    }
}

impl ImuMeasurementModelParameters {
    pub fn new() -> Self {
        let mut params = ImuMeasurementModelParameters {
            gyro_scale_vec: Vec3::zeros(),
            accel_scale_vec: Vec3::zeros(),
            accel_bias_m_sec2: Vec3::zeros(),
            gyro_bias_rad_sec: Vec3::zeros(),
            accel_non_orth: Mat33::identity(),
            gyro_non_orth: Mat33::identity(),
            gyro_g_sensitivity_rad_sec_per_m_sec2: Mat33::zeros(),
            gyro_g2_sensitivity_rad_sec_per_m2_sec4: Mat36::zeros(),
            accel_axes_offset_m: Mat32::zeros(),
            gyro_non_linearity: Mat3X::zeros(0),
            accel_non_linearity: Mat3X::zeros(0),
            dt_reference_accel_sec: 0.0,
            dt_reference_gyro_sec: 0.0,
        };
        params.reset();
        params
    }

    pub fn reset(&mut self) {
        // default values
        self.gyro_non_orth = Mat33::identity();
        self.accel_non_orth = Mat33::identity();

        self.accel_bias_m_sec2 = Vec3::zeros();
        self.gyro_bias_rad_sec = Vec3::zeros();

        // (CHANGES.md 2: VI-BA sets the scales to 1 here; the port had zeros)
        self.gyro_scale_vec = Vec3::repeat(1.0);
        self.accel_scale_vec = Vec3::repeat(1.0);

        self.dt_reference_accel_sec = 0.0;
        self.dt_reference_gyro_sec = 0.0;

        self.gyro_g_sensitivity_rad_sec_per_m_sec2 = Mat33::zeros();
        self.gyro_g2_sensitivity_rad_sec_per_m2_sec4 = Mat36::zeros();
        self.accel_axes_offset_m = Mat32::zeros();
        // Keep the number of columns but zero the values
        self.gyro_non_linearity.fill(0.0);
        self.accel_non_linearity.fill(0.0);
    }

    /// These return the linear 'distortion' matrices.
    pub fn get_accel_scale_mat(&self) -> Mat33 {
        Mat33::from_diagonal(&self.accel_scale_vec) * self.accel_non_orth
    }

    /// These return the linear 'distortion' matrices.
    pub fn get_gyro_scale_mat(&self) -> Mat33 {
        Mat33::from_diagonal(&self.gyro_scale_vec) * self.gyro_non_orth
    }

    /// Compensates the raw IMU measurements.
    pub fn get_compensated_imu_measurement(
        &self,
        raw_gyro_rad_sec: &SignalStatistics,
        raw_accel_m_sec2: &SignalStatistics,
        compensated_gyro_rad_sec: &mut Vec3,
        compensated_accel_m_sec2: &mut Vec3,
    ) {
        let accel_scale_inv_vec = self.accel_scale_vec.map(|e| 1.0 / e);
        let accel_non_orth_inv = self.accel_non_orth.try_inverse().unwrap();
        let accel_scale_mat = accel_non_orth_inv * Mat33::from_diagonal(&accel_scale_inv_vec);

        let gyro_scale_inv_vec = self.gyro_scale_vec.map(|e| 1.0 / e);
        let gyro_non_orth_inv = self.gyro_non_orth.try_inverse().unwrap();
        let gyro_scale_mat = gyro_non_orth_inv * Mat33::from_diagonal(&gyro_scale_inv_vec);

        let mut gyro_linear = raw_gyro_rad_sec.average_signal;
        if self.gyro_non_linearity.ncols() > 0 {
            // Start with raw signal, then apply polynomial: sum_k(coeff_k * x^(k+2))
            let mut gyro_power = gyro_linear.component_mul(&gyro_linear); // x^2
            for k in 0..self.gyro_non_linearity.ncols() {
                gyro_linear += self.gyro_non_linearity.column(k).component_mul(&gyro_power);
                gyro_power = gyro_power.component_mul(&raw_gyro_rad_sec.average_signal); // x^(k+3)
            }
        }

        let mut accel_linear = raw_accel_m_sec2.average_signal;
        if self.accel_non_linearity.ncols() > 0 {
            let mut accel_power = accel_linear.component_mul(&accel_linear); // x^2
            for k in 0..self.accel_non_linearity.ncols() {
                accel_linear += self.accel_non_linearity.column(k).component_mul(&accel_power);
                accel_power = accel_power.component_mul(&raw_accel_m_sec2.average_signal);
            }
        }

        let scaled_gyro = gyro_scale_mat * gyro_linear;

        // compensated gyro first
        let a_meas = raw_accel_m_sec2.average_signal;
        let sym_pow_vec = sym_pow(&a_meas);

        *compensated_gyro_rad_sec = scaled_gyro
            - self.gyro_g_sensitivity_rad_sec_per_m_sec2 * a_meas
            - self.gyro_g2_sensitivity_rad_sec_per_m2_sec4 * sym_pow_vec
            - self.gyro_bias_rad_sec;

        // start with the raw signal
        let mut temp_accel = accel_linear;

        // compensate for the axes offset, if nonzero
        if self.accel_axes_offset_m.iter().any(|&x| x != 0.0) {
            // the crossproduct matrix of omega (compensated_gyro_rad_sec)
            let omega_hat = hat(&compensated_gyro_rad_sec);

            // We use raw angular acceleration, for approximation (raw_gyro_rad_sec.rate)
            let omega_matrix = omega_hat * omega_hat + hat(&raw_gyro_rad_sec.rate);

            let v0: Vec3 = omega_matrix * self.accel_axes_offset_m.column(0);
            let v1: Vec3 = omega_matrix * self.accel_axes_offset_m.column(1);

            temp_accel[1] -=
                self.accel_scale_vec[1] * self.accel_non_orth.row(1).dot(&v0.transpose());
            temp_accel[2] -=
                self.accel_scale_vec[2] * self.accel_non_orth.row(2).dot(&v1.transpose());
        }

        *compensated_accel_m_sec2 = accel_scale_mat * temp_accel - self.accel_bias_m_sec2;
    }

    /// Ensure non-linearity matrices have at least `min_ords` columns. If they have fewer,
    /// resize to `min_ords` columns, zero-padding the new columns.
    pub fn ensure_non_linearity_orders(&mut self, min_ords: usize) {
        if self.gyro_non_linearity.ncols() < min_ords {
            let mut new_mat = Mat3X::zeros(min_ords);
            for c in 0..self.gyro_non_linearity.ncols() {
                new_mat.column_mut(c).copy_from(&self.gyro_non_linearity.column(c));
            }
            self.gyro_non_linearity = new_mat;
        }
        if self.accel_non_linearity.ncols() < min_ords {
            let mut new_mat = Mat3X::zeros(min_ords);
            for c in 0..self.accel_non_linearity.ncols() {
                new_mat.column_mut(c).copy_from(&self.accel_non_linearity.column(c));
            }
            self.accel_non_linearity = new_mat;
        }
    }

    /// Set the distortion matrices. accelScaleMat must be upper triangular.
    pub fn set_scale_matrices(
        &mut self,
        gyro_scale_mat: &Mat33,
        accel_scale_mat: &Mat33,
    ) -> Result<(), &'static str> {
        const KEPSILON: f64 = 1e-14;

        for i in 0..3 {
            self.gyro_scale_vec[i] = gyro_scale_mat.row(i).norm();
            self.gyro_non_orth
                .set_row(i, &gyro_scale_mat.row(i).normalize());

            self.accel_scale_vec[i] = accel_scale_mat.row(i).norm();
            self.accel_non_orth
                .set_row(i, &accel_scale_mat.row(i).normalize());
        }

        // make sure the accel nonorthogonality is upper triangular
        if self.accel_non_orth[(1, 0)].abs() > KEPSILON
            || self.accel_non_orth[(2, 0)].abs() > KEPSILON
            || self.accel_non_orth[(2, 1)].abs() > KEPSILON
        {
            return Err(
                "ImuMeasurementModelParameters::setScaleMatrices: accel should be upper triangular",
            );
        }
        Ok(())
    }
}
