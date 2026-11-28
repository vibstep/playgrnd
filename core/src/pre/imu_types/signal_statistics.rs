// SPDX-License-Identifier: MIT
// Copyright (c) 2026 Vibslop

use nalgebra::Vector3;

// Type alias for nalgebra vector
type Vec3 = Vector3<f64>;

#[derive(Debug, Clone, Copy)]
pub struct SignalStatistics {
    /// The average signal value.
    pub average_signal: Vec3,

    /// The rate of change (temporal derivative) of the signal.
    pub rate: Vec3,
}