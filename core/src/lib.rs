//! srif: the "bracket" square-root information estimator, port of brk.cpp (see ../README.md and BRACKET.md).

/// The scalar type of the computation: f64, or f32 when the crate is built with the feature `f32` (README.md, "Single
/// precision": what stays in double whatever this is).
#[cfg(not(feature = "f32"))]
pub type Real = f64;
#[cfg(feature = "f32")]
pub type Real = f32;
/// the mathematical constants of `Real`
#[cfg(not(feature = "f32"))]
pub use std::f64::consts;
#[cfg(feature = "f32")]
pub use std::f32::consts;
/// is the scalar type single precision
pub const SINGLE: bool = cfg!(feature = "f32");

/// `prec!(d, s)`: a threshold or regularization constant that assumes the precision: the literal `d` in double, `s`
/// in single (README.md lists them). Expands to the literal itself, so the double build is unchanged.
#[cfg(not(feature = "f32"))]
#[macro_export]
macro_rules! prec {
    ($d:expr, $s:expr) => {
        $d
    };
}
#[cfg(feature = "f32")]
#[macro_export]
macro_rules! prec {
    ($d:expr, $s:expr) => {
        $s
    };
}

/// a tolerance of the tests and self-checks given for double precision, as the same multiple of the machine epsilon
/// of `Real` (in single precision 5.4e8 times larger)
pub fn tol(d: f64) -> Real {
    if SINGLE {
        (d * (f32::EPSILON as f64 / f64::EPSILON)) as Real
    } else {
        d as Real
    }
}

/// the largest number of cameras of a rig (rig.rs)
pub use rig::MAXCAM;
/// `srif bridge`: the gaps of a run of several segments bridged with the filter's inertial model
pub mod bridge;
pub mod brk;
pub mod cal;
pub mod calx;
pub mod cam;
pub mod config;
/// (CONS) consider states: calibration columns used with their uncertainty but not updated
pub mod cons;
pub mod elim;
/// `srif evalmodel`: the filter's cost terms evaluated offline on a stored trajectory and calibration path
pub mod evalmodel;
pub mod fmt;
pub mod gauge;
/// (GATELOG) the log of the observations the newest-frame gate judges
pub mod gatelog;
/// (HEALTHLOG) the per-frame log of the newest frame's correction against its inertial prediction and of its gate
pub mod healthlog;
pub mod inglog8;
pub mod gpu;
pub mod hist;
pub mod hold;
/// (PLACE) place rigs: causal ties across a revisit from the rig's own pixels
pub mod place;
/// (LIVESIFT) the SIFT tracker with place rigs beside the filter: its rows made in process, on the filter's estimate
pub mod livesift;
pub mod histsim;
#[cfg(feature = "cuda")]
pub mod dstore;
#[cfg(feature = "cuda")]
pub mod gsolve;
#[cfg(feature = "cuda")]
pub mod gslide;
pub mod io;
pub mod kern;
/// (KFSHARP) keyframes at sharp frames
pub mod kfsharp;
pub mod obs4;
pub mod latents;
pub mod lift;
pub mod linearize;
pub mod mat;
pub mod mr;
pub mod nav;
pub mod optimize;
pub mod photo;
pub mod pls;
/// (PREINT) the RC pre-integrator, vendored (src/pre/CHANGES.md), as the inertial factor
pub mod pre;
pub mod points;
pub mod prof;
pub mod qr;
/// restarts of a run (VIASN, DIVV), the late-start warning (STARTWARN) and the trajectory across segments
pub mod restart;
pub mod rng;
pub mod rs;
/// (RTS) backward smoothing, forward side: the conditionals of the leaving frames and keyrigs as records
pub mod rts;
/// the rig: N cameras from configuration (rig files, CAM<k>_* keys)
pub mod rig;
/// the observation-time path of every camera: offsets, rolling shutters, the motion table of a frame
pub mod timing;
pub mod selftest;
pub mod sim;
pub mod slide;
/// (RTS) backward smoothing, backward side: `srif smooth`
pub mod smooth;
pub mod start;
pub mod stats;
/// (VIZREC) the record of a run for the viewer (srif-viz): a hook that only reads
pub mod viz;
