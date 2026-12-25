//! Stage times of the extractor and the matcher, for the estimator's PROF report. Off until `enable()` is called
//! (then every `Tic` reads the clock twice); nothing of the results depends on it.
//!
//! The stages of the extractor (`x:`) are wall times inside one call of `extract` (an image), summed over the
//! calls: two images are extracted side by side, so their sum is up to twice the time the pair takes. The stages of
//! the matcher (`m:`) are times of the thread that works on a pair, summed over the pairs (pairs run side by side).
use std::sync::atomic::{AtomicBool, AtomicU64, Ordering};
use std::time::Instant;

pub const X_ALL: usize = 0;
pub const X_BASE: usize = 1;
pub const X_PYR: usize = 2;
pub const X_DOG: usize = 3;
pub const X_EXT: usize = 4;
pub const X_ORI: usize = 5;
pub const X_DESC: usize = 6;
pub const M_PAIR: usize = 7;
pub const M_PROD: usize = 8;
pub const M_SCAN: usize = 9;
pub const M_CONS: usize = 10;
pub const M_FIVE: usize = 11;
pub const M_COUNT: usize = 12;
pub const M_REFIT: usize = 13;
const N: usize = 14;
const NAMES: [&str; N] = [
    "x:extract (an image)",
    "x:base (doubled image, first blur)",
    "x:pyramid (blurs)",
    "x:dog",
    "x:extrema",
    "x:orientations",
    "x:descriptors",
    "m:pair (a pair of images)",
    "m:products",
    "m:nearest",
    "m:consensus",
    "m:five (inside consensus)",
    "m:count (inside consensus)",
    "m:refit (inside consensus)",
];

static ON: AtomicBool = AtomicBool::new(false);
#[allow(clippy::declare_interior_mutable_const)]
const ZERO: AtomicU64 = AtomicU64::new(0);
static NS: [AtomicU64; N] = [ZERO; N];
static CNT: [AtomicU64; N] = [ZERO; N];

pub fn enable() {
    ON.store(true, Ordering::Relaxed);
}

/// the time from here to the end of the scope is added to stage `s`
pub struct Tic {
    s: usize,
    t: Option<Instant>,
}
impl Tic {
    #[inline]
    pub fn new(s: usize) -> Tic {
        Tic { s, t: if ON.load(Ordering::Relaxed) { Some(Instant::now()) } else { None } }
    }
}
impl Drop for Tic {
    #[inline]
    fn drop(&mut self) {
        if let Some(t) = self.t {
            NS[self.s].fetch_add(t.elapsed().as_nanos() as u64, Ordering::Relaxed);
            CNT[self.s].fetch_add(1, Ordering::Relaxed);
        }
    }
}

/// the clock, when the stage times are on
#[inline]
pub fn now() -> Option<Instant> {
    if ON.load(Ordering::Relaxed) {
        Some(Instant::now())
    } else {
        None
    }
}
/// nanoseconds from a to b (0 when the stage times are off)
#[inline]
pub fn ns(a: Option<Instant>, b: Option<Instant>) -> u64 {
    match (a, b) {
        (Some(a), Some(b)) => b.duration_since(a).as_nanos() as u64,
        _ => 0,
    }
}
/// one call of stage `s` that took `ns` nanoseconds (for a stage timed in pieces)
pub fn add(s: usize, ns: u64) {
    if ON.load(Ordering::Relaxed) {
        NS[s].fetch_add(ns, Ordering::Relaxed);
        CNT[s].fetch_add(1, Ordering::Relaxed);
    }
}

/// (stage, seconds, calls) of every stage used
pub fn totals() -> Vec<(&'static str, f64, u64)> {
    (0..N).filter(|i| CNT[*i].load(Ordering::Relaxed) > 0).map(|i| (NAMES[i], NS[i].load(Ordering::Relaxed) as f64 * 1e-9, CNT[i].load(Ordering::Relaxed))).collect()
}
