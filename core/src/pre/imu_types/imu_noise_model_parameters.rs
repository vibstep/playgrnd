// SPDX-License-Identifier: MIT
// Copyright (c) 2026 Vibslop

use nalgebra::{Vector3, Vector6};

// Type aliases for nalgebra types
type Vec3 = Vector3<f64>;
type Vec6 = Vector6<f64>;

#[derive(Debug, Clone)]
pub struct ImuNoiseModelParameters {
    // Initial bias standard deviations: accel, bias
    pub accel_bias_turnon_std_m_sec2: Vec3,
    pub gyro_bias_turnon_std_rad_sec: Vec3,

    // Initial scale standard deviations: accel, bias
    pub accel_scale_turnon_std: Vec3,
    pub gyro_scale_turnon_std: Vec3,

    // Initial nonorthogonality standard deviations: accel, bias
    pub accel_non_orth_turnon_std: Vec3,
    pub gyro_non_orth_turnon_std: Vec6,

    // the initial time offset uncertainty
    pub gyro_accel_time_offset_turnon_std_sec: f64,
    pub ref_imu_time_offset_turnon_std_sec: f64,

    // the uncertainty of the imu-imu transform
    pub imu_body_imu_turnon_pos_std_m: Vec3,
    pub imu_body_imu_turnon_rot_std_rad: Vec3,

    // ---------------------------------------------------------
    // Time - dependent changes in the biases and scale factors
    // ---------------------------------------------------------
    // bias random walk variance accumulated per unit time.
    pub gyro_bias_random_walk_var_rad2_sec2_per_sec: Vec3,
    pub accel_bias_random_walk_var_m2_sec4_per_sec: Vec3,

    // scale random walk variance accumulated per unit time.
    pub accel_scale_random_walk_var_per_sec: Vec3,
    pub gyro_scale_random_walk_var_per_sec: Vec3,

    // nonorthogonality random walk variance accumulated per unit time.
    pub accel_non_orth_random_walk_var_per_sec: Vec3,
    pub gyro_non_orth_random_walk_w_var_per_sec: Vec6,

    // time offset random walks variance accumulated per unit time.
    pub ref_imu_time_offset_random_walk_var_sec2_per_sec: f64,
    pub gyro_accel_time_offset_random_walk_var_sec2_per_sec: f64,

    // sample variance of the accel measurements noise.
    pub accel_sample_variance_m2_sec4: Vec3,
    // sample variance of the gyro measurement noise.
    pub gyro_sample_variance_rad2_sec2: Vec3,

    // imu-imu transform random walk noise
    pub imu_body_imu_pos_random_walk_var_m2_per_sec: Vec3,
    pub imu_body_imu_rot_random_walk_var_rad2_per_sec: Vec3,
}

impl Default for ImuNoiseModelParameters {
    fn default() -> Self {
        let mut params = ImuNoiseModelParameters {
            accel_bias_turnon_std_m_sec2: Vec3::zeros(),
            gyro_bias_turnon_std_rad_sec: Vec3::zeros(),
            accel_scale_turnon_std: Vec3::zeros(),
            gyro_scale_turnon_std: Vec3::zeros(),
            accel_non_orth_turnon_std: Vec3::zeros(),
            gyro_non_orth_turnon_std: Vec6::zeros(),
            gyro_accel_time_offset_turnon_std_sec: 0.0,
            ref_imu_time_offset_turnon_std_sec: 0.0,
            imu_body_imu_turnon_pos_std_m: Vec3::zeros(),
            imu_body_imu_turnon_rot_std_rad: Vec3::zeros(),
            gyro_bias_random_walk_var_rad2_sec2_per_sec: Vec3::zeros(),
            accel_bias_random_walk_var_m2_sec4_per_sec: Vec3::zeros(),
            accel_scale_random_walk_var_per_sec: Vec3::zeros(),
            gyro_scale_random_walk_var_per_sec: Vec3::zeros(),
            accel_non_orth_random_walk_var_per_sec: Vec3::zeros(),
            gyro_non_orth_random_walk_w_var_per_sec: Vec6::zeros(),
            ref_imu_time_offset_random_walk_var_sec2_per_sec: 0.0,
            gyro_accel_time_offset_random_walk_var_sec2_per_sec: 0.0,
            accel_sample_variance_m2_sec4: Vec3::zeros(),
            gyro_sample_variance_rad2_sec2: Vec3::zeros(),
            imu_body_imu_pos_random_walk_var_m2_per_sec: Vec3::zeros(),
            imu_body_imu_rot_random_walk_var_rad2_per_sec: Vec3::zeros(),
        };
        params.reset();
        params
    }
}

impl ImuNoiseModelParameters {
    pub fn reset(&mut self) {
        // PI constant for calculations
        const PI: f64 = std::f64::consts::PI;

        // values fitting Aria glasses (right-imu for accel)
        self.accel_sample_variance_m2_sec4.fill(6.6297049e-3);
        self.gyro_sample_variance_rad2_sec2.fill(2.7415568e-05);

        // bias (turn-on std and random walk)
        self.accel_bias_turnon_std_m_sec2.fill(0.03);
        self.gyro_bias_turnon_std_rad_sec.fill(0.5 * PI / 180.0);
        self.accel_bias_random_walk_var_m2_sec4_per_sec.fill(1e-8);
        self.gyro_bias_random_walk_var_rad2_sec2_per_sec.fill(1e-10);

        // scale (turn-on std and random walk)
        self.accel_scale_turnon_std.fill(1e-3);
        self.gyro_scale_turnon_std.fill(1e-3);
        self.accel_scale_random_walk_var_per_sec.fill(1e-10);
        self.gyro_scale_random_walk_var_per_sec.fill(1e-10);

        // non-orth (turn-on std and random walk)
        self.accel_non_orth_turnon_std.fill(0.2 * PI / 180.0);
        self.gyro_non_orth_turnon_std.fill(0.2 * PI / 180.0);
        self.accel_non_orth_random_walk_var_per_sec.fill(1e-12);
        self.gyro_non_orth_random_walk_w_var_per_sec.fill(1e-12);

        // time offsets (turn-on std and random walk)
        self.gyro_accel_time_offset_turnon_std_sec = 0.001;
        self.ref_imu_time_offset_turnon_std_sec = 0.001;
        self.gyro_accel_time_offset_random_walk_var_sec2_per_sec = 1e-10;
        self.ref_imu_time_offset_random_walk_var_sec2_per_sec = 1e-10;

        // imu-to-imu transform (turn-on std and random walk)
        self.imu_body_imu_turnon_pos_std_m.fill(0.001);
        self.imu_body_imu_turnon_rot_std_rad.fill(0.2 * PI / 180.0);
        self.imu_body_imu_pos_random_walk_var_m2_per_sec.fill(1e-10);
        self.imu_body_imu_rot_random_walk_var_rad2_per_sec.fill(1e-10 * PI / 180.0);
    }
}