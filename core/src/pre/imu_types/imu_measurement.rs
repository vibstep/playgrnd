// SPDX-License-Identifier: MIT
// Copyright (c) 2026 Vibslop

use nalgebra::Vector3;
use std::vec::Vec;

// Type alias for nalgebra vector
type Vec3 = Vector3<f64>;

#[derive(Debug, Clone, Copy)]
pub struct ImuMeasurement {
    pub timestamp_ns: i64,
    pub temperature_c: f64,
    pub accel_m_sec2: Vec3,
    pub gyro_rad_sec: Vec3,
}

pub type ImuMeasurements = Vec<ImuMeasurement>;