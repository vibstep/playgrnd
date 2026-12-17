//! The gate log. Off by default: nothing here runs unless GATELOG is set, and the estimate never depends on it.
//!   GATELOG=<file>  one record of 12 f32 (little endian) per observation of the newest frame that the newest-frame
//!                   gate (GATEMODE=1, optimize.rs) judges; observations it skips (points on probation, points of
//!                   historical keyrigs outside their gate window) are not written:
//!                   0 frame id, 1 point id (as f32, as the alignment log: exact below 2^24), 2 camera,
//!                   3 age (frame id minus `Pt::born`, the frame in which the estimator created the point),
//!                   4 raw observations of the point now (`refs.len()`), 5 rows of the point (`a.nrows()`),
//!                   6, 7 the whitened residual the gate judges (x, y), 8, 9 the residual without the direction
//!                   weight w (project(q) - z) (equal to 6, 7 for an observation without a matrix; PHW2GATE=1: 6, 7
//!                   are these), NaN when the point is behind the camera,
//!                   10 outcome: 0 kept, 1 gated (its own residual above the gate), 2 removed with its point (its own
//!                   residual passed, another observation of the point in this frame was gated),
//!                   11 kind: 0 photometric point, 1 corner track of the tracks file, 2 matcher point (MR), 3 a
//!                   photometric point hosted by a historical keyrig, 4 a corner track hosted by a historical keyrig
//! The records come in the order of the frame's observations (deterministic).
use crate::config::env_str;
use std::io::Write;
use std::sync::atomic::{AtomicI64, Ordering::Relaxed};
use std::sync::{Mutex, OnceLock};

static LOG: Mutex<Option<std::io::BufWriter<std::fs::File>>> = Mutex::new(None);
static ON: OnceLock<bool> = OnceLock::new();
static N: AtomicI64 = AtomicI64::new(0);

/// is the log on (opened at the first call)
pub fn on() -> bool {
    *ON.get_or_init(|| match env_str("GATELOG") {
        Some(p) => {
            *LOG.lock().unwrap() = std::fs::File::create(&p).ok().map(std::io::BufWriter::new);
            let ok = LOG.lock().unwrap().is_some();
            eprintln!("GATELOG: log of the newest-frame gate {} ({})", p, if ok { "open" } else { "NOT opened" });
            ok
        }
        None => false,
    })
}

/// the records of one frame
pub fn write(recs: &[[f32; 12]]) {
    if recs.is_empty() {
        return;
    }
    let mut buf = Vec::with_capacity(48 * recs.len());
    for r in recs {
        for v in r {
            buf.extend_from_slice(&v.to_le_bytes());
        }
    }
    if let Some(l) = LOG.lock().unwrap().as_mut() {
        let _ = l.write_all(&buf);
    }
    N.fetch_add(recs.len() as i64, Relaxed);
}

/// flush and one line (end of the run): records written, points and observations the newest-frame gate removed
pub fn done(gate_pts: i64, gate_obs: i64) {
    if !on() {
        return;
    }
    if let Some(l) = LOG.lock().unwrap().as_mut() {
        let _ = l.flush();
    }
    eprintln!("  GATELOG: records {}; the newest-frame gate removed {} points ({} observations)", N.load(Relaxed), gate_pts, gate_obs);
}
