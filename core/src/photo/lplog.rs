//! The alignment log of the low-light plan (report/low_light_plan.md, steps W0 and B1). Off by default:
//! nothing here runs unless LPALOG is set, and the estimate never depends on it.
//!   LPALOG=<file>, LPALOGN (5)  every LPALOGN-th frame, one record of 20 f32 (little endian) per call of the
//!                       photometric observation (`View::obs`) whose alignment ran (accepted or not):
//!                       frame, point id, camera, host camera, frame of creation of the point (its template's frame),
//!                       outcome (0 accepted, 1 off the image / no estimator coordinates, 2 correlation test,
//!                       3 moved too far, 4 no information), counted (1: the call is the point's counted one in its
//!                       host camera), zncc, rms of the residual (template units), the alignment's gradient matrix at
//!                       level 0 h00 h01 h11 (template units^2 / px^2, the floor already subtracted: align.rs), pixel
//!                       x y (level 0, raw image), template contrast (sd of the 5x5 level-0 template, sqrt units),
//!                       distance from the prediction (px), and the Jacobian of the estimator coordinates by the raw
//!                       pixel J00 J01 J10 J11 (central differences of `to_est`, 0.5 px; NaN where it fails)
//! The records of one frame come in the order of the parallel tracking (not deterministic); the content is.
use crate::config::{env, env_str};
use std::io::Write;
use std::sync::{Mutex, OnceLock};

static LOG: Mutex<Option<std::io::BufWriter<std::fs::File>>> = Mutex::new(None);
static ON: OnceLock<(bool, i32)> = OnceLock::new();

/// (on, every n-th frame)
pub fn on() -> (bool, i32) {
    *ON.get_or_init(|| match env_str("LPALOG") {
        Some(p) => {
            let n = (env("LPALOGN", 5.0) as i32).max(1);
            *LOG.lock().unwrap() = std::fs::File::create(&p).ok().map(std::io::BufWriter::new);
            let ok = LOG.lock().unwrap().is_some();
            eprintln!("LPALOG: alignment log {} every {} frames ({})", p, n, if ok { "open" } else { "NOT opened" });
            (ok, n)
        }
        None => (false, 1),
    })
}

/// true when frame `fid` is logged
pub fn wants(fid: i32) -> bool {
    let (o, n) = on();
    o && fid % n == 0
}

pub fn write(rec: &[f32; 20]) {
    let mut buf = [0u8; 80];
    for (k, v) in rec.iter().enumerate() {
        buf[4 * k..4 * k + 4].copy_from_slice(&v.to_le_bytes());
    }
    if let Some(l) = LOG.lock().unwrap().as_mut() {
        let _ = l.write_all(&buf);
    }
}

/// flush (end of the run)
pub fn done() {
    if let Some(l) = LOG.lock().unwrap().as_mut() {
        let _ = l.flush();
    }
}
