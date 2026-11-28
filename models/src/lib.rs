//! Sensor models of a visual-inertial system, for the square-root filter of this workspace.
//!
//! - [`camera`]: the projection models of the bundle adjuster VI-BA (pinhole, Kannala-Brandt, Aria's
//!   FisheyeRadTanThinPrism and the others it instantiates) behind one type, with Jacobians of the pixel by the
//!   point and by every intrinsic parameter.
//! - [`imu`]: VI-BA's IMU calibration model (scale and non-orthogonality matrices, biases, the two time offsets)
//!   and a propagation between two image times from raw samples, with Jacobians by the previous state, the biases
//!   and every calibration parameter. With identity calibration it is `predict` of the C++ estimator.
//! - [`multi_imu`]: a second IMU on the same device, as VI-BA models it.
//! - [`priors`]: VI-BA's prior sigmas, random walks and noise densities on Aria, with the C++ estimator's values
//!   where they differ.
//! - [`so3`]: the few rotation helpers the above share.
//!
//! Plain `f64`, no `unsafe`, no dependency on the estimator.

#![forbid(unsafe_code)]

pub mod camera;
pub mod imu;
pub mod multi_imu;
pub mod priors;
pub mod so3;
