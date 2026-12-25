//! srif-sift: SIFT features, their matching and a strictly causal tracker with place rigs.
//!
//!   sift.rs      the extractor: scale space, extrema, orientations, descriptors (root-SIFT), with the dark-image
//!                adaptation of the tracker it replaces
//!   matcher.rs   two images: nearest descriptors (ratio, mutual, distance), then the matches consistent with one
//!                essential matrix (five matches in random samples, refitted)
//!   tracker.rs   the tracker: backward matches over fixed lags, identifiers that are never merged, place rigs made by
//!                path and turn of the pose it is given, thinned with age, revisits searched against the standing
//!                place rigs only, the vehicle rule; its rows "O", "K", "D" per rig
//!   prof.rs      stage times of the extractor and the matcher for the estimator's PROF report
//!   sift_ref.rs  (tests) the extractor as first written: the reference of the bit comparisons
//!   aria.rs      the fisheye model of the Aria grey cameras (for the tool and the tests)
//!
//! The library knows nothing of the estimator: it is given images (or features), times and poses, and returns rows.
//! The estimator's module `livesift.rs` (crate srif) runs it beside the filter, on the filter's own estimate, and
//! hands the rows to the place rigs. The binary `srif-sift` (feature `vrs`) runs it alone on a recording with a
//! stored trajectory in the place of the filter's estimate. Everything is deterministic: no result depends on the
//! number of threads or on their timing.
pub mod aria;
mod five;
pub mod matcher;
pub mod prof;
pub mod sift;
#[cfg(test)]
mod sift_ref;
pub mod tracker;

pub use matcher::{ImgFeat, Link, MatchOpts};
pub use sift::{extract, Feats, SiftOpts};
pub use tracker::{image_part, ImagePart, Pose, RigOut, Row, TrackOpts, Tracker};

/// the row sigma (pixels) of a feature of size `size`: a + b * size
#[inline]
pub fn row_sigma(sig: (f64, f64), size: f32) -> f64 {
    sig.0 + sig.1 * f64::from(size)
}
