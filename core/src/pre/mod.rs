//! (PREINT) The IMU pre-integration of RC (a Rust port of VI-BA's `lib/motion/preintegration`), vendored
//! from the read-only clone `~/vio_ref/RC` (a library by the same author, MIT licence; the SPDX headers of the
//! files are kept). Every change against the original is listed
//! in `CHANGES.md` of this folder. `factor.rs` (ours) makes it the frame-to-frame inertial factor of the filter.
#![allow(dead_code, clippy::all)]
pub mod defs;
pub mod factor;
pub mod imu_types;
pub mod lie;
pub mod preintegration;
pub use factor::on;
