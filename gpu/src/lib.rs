//! srif-gpu: CUDA kernels of the srif system and safe wrappers around them.
//!
//! - `rt`: the runtime as the rest uses it: `init`, `Stream`, `Event`, device buffers `DBuf<T>`, pinned host
//!   buffers `HBuf<T>` (all freed on drop). Errors are `GpuError` (the CUDA error string).
//! - one module per user of the kernels (`track`: the corner tracker; `photo`: the front end of the estimator;
//!   `est`: the estimator's solve and slide).
//!
//! All kernels are compiled with `-fmad=false` (no contraction of a * b + c): the integer and single-precision image
//! kernels give the same bits as the Rust code, which never contracts; double-precision kernels that want fused
//! multiply-add say so with `fma()`.
/// The scalar type of the estimator and front-end kernels (cuda/real.h): f64, or f32 with the feature `f32`
#[cfg(not(feature = "f32"))]
pub type Real = f64;
#[cfg(feature = "f32")]
pub type Real = f32;

pub mod est;
pub mod ffi;
pub mod photo;
pub mod rt;
pub mod track;

pub use rt::*;
