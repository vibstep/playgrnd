//! The health log. Off by default: nothing here runs unless HEALTHLOG is set, and the estimate never depends on it.
//!   HEALTHLOG=<file>  one text line per solved frame (from the frame the filter starts at), written after the frame's
//!                     solve (and the repeated solve after the newest-frame gate), with a header of '#' lines:
//!                     frame id, time stamp (s);
//!                     the correction of the newest frame against its inertial prediction: x_pred(k) is the state of
//!                     frame k-1 as it stood after the solve of frame k-1, propagated to frame k by `predict` with the
//!                     samples and the inertial model of the estimator (biases of that state, the calibration of the
//!                     samples `imu_c`, the Earth's rate); it is the value the estimator gives the new frame before its
//!                     solve (`add_frame`), computed again here only when the state of frame k-1 has changed between
//!                     its solve and the prediction (counted at the end). x_post(k): the state after the solve.
//!                     dth (3, deg): world-frame rotation vector with R_post = Exp(dth) R_pred; its tilt (deg, the angle
//!                     between z and Exp(dth) z) and its yaw (deg, signed, the twist of Exp(dth) about the world z,
//!                     counter-clockwise seen from above: Exp(dth) = S Rz(yaw) with S about a horizontal axis);
//!                     dv = v_post - v_pred (3, m/s), dp = p_post - p_pred (3, m), dba = ba_post(k) - ba(k-1), dbg
//!                     likewise (3 + 3; the states of frame k-1 after its solve); NaN on the first solved frame of a
//!                     start (frame k-1 was not solved);
//!                     |v_post| (m/s);
//!                     the newest-frame gate of this frame (GATEMODE=1; the quantities of GATELOG, gatelog.rs: the
//!                     whitened residual the gate judges, before the gate): observations judged, median of |r| (over
//!                     those with a residual; NaN behind the camera), share gated (outcome 1 or 2); the same three for
//!                     the corner tracks (kinds 1 and 4) and for the points older than 50 frames (age as GATELOG).
//!                     NaN for an empty class (n = 0);
//!                     the geometry of the points of the newest frame (`geom`; 16 columns): the points with an
//!                     observation in the newest frame after its gate (an observation the gate rejected has left the
//!                     frame), age (frame id - the frame the estimator created the point in, `Pt::born`, as GATELOG)
//!                     at least HLAGE (10) frames, and a depth (`Pt::tri`: its inverse distance initialized by the
//!                     depth search or the start, or rows in the solve: the test the residuals before the solve use),
//!                     whatever their kind (photometric, corner track, matcher, historical keyrig); their position in
//!                     the body frame of the newest frame's state after its solve, at the current estimates of the point
//!                     and its host (`Win::pt_body_rho`; the stamp of the frame, the moved pose of timing.rs not
//!                     applied): n_all; n_fin, those with rho >= HLRHO (0.01 1/m, closer than 100 m); n_bad, those with
//!                     rho <= 0 or not finite (n_all - n_fin - n_bad: far); over the finite ones: quartiles of the
//!                     distance d = |X| (m; linear interpolation); the square roots of the eigenvalues of the
//!                     covariance (1/n) of their positions about their mean, s1 >= s2 >= s3 (m), and of their unit
//!                     bearings X / |X|, b1 >= b2 >= b3; the angle (deg, 0..90) between the first principal axis of
//!                     the positions and the velocity in the body frame (NaN below 0.05 m/s), and between that axis
//!                     and the mean bearing; n_st and the median distance d_st of the finite points observed in two
//!                     or more cameras of the newest frame. Spreads and angles NaN when n_fin < 5, a median or a
//!                     quartile NaN for an empty set.
//!                     A restart (VIASN, DIVV, TRKLOST, TRKPTS; restart.rs) appends a line
//!                     "# restart at frame <i> (<rule>)": the file is written once per process and kept across restarts.
//! The gate statistics (`Frame::gate`) are also computed when TRKLOST is on (the tracking-lost rule, restart.rs,
//! reads them), with or without the log; n_fin alone (`n_fin`, the same count as `geom`'s) when TRKPTS is on.
use crate::config::env_str;
use crate::fmt::g;
use crate::mat::*;
use crate::nav::*;
use std::io::Write;
use std::sync::atomic::{AtomicI64, Ordering::Relaxed};
use std::sync::{Mutex, OnceLock};

static LOG: Mutex<Option<std::io::BufWriter<std::fs::File>>> = Mutex::new(None);
static ON: OnceLock<bool> = OnceLock::new();
static STATS: OnceLock<bool> = OnceLock::new();
/// lines written, predictions computed again (the state of frame k-1 changed after its solve)
static N: AtomicI64 = AtomicI64::new(0);
static N_AGAIN: AtomicI64 = AtomicI64::new(0);
/// (geometry) HLAGE, HLRHO
static GEOM: OnceLock<(i32, f64)> = OnceLock::new();
fn geom_cfg() -> (i32, f64) {
    *GEOM.get_or_init(|| {
        let f = |k: &str, d: f64| env_str(k).map_or(d, |v| crate::fmt::atof(&v));
        (f("HLAGE", 10.0) as i32, f("HLRHO", 0.01))
    })
}
/// the number of geometry columns (`geom`)
pub const NGEOM: usize = 16;

/// the age above which a point counts as old (frames)
pub const OLD_AGE: i32 = 50;

/// What the estimator keeps for the log between and within frames (`Brk::hl`; made again with the estimator)
#[derive(Clone, Copy, Default)]
pub struct Frame {
    /// the last solved frame: its id and its state after its solve
    pub prev: Option<(i32, Nav)>,
    /// of the newest frame: the state of the previous frame after its solve and the inertial prediction from it
    pub pred: Option<(Nav, Nav)>,
    /// of the newest frame: the gate statistics (`gate_stats`)
    pub gate: [f64; 9],
    /// of the newest frame: the newest-frame gate ran (false: `gate` is `no_gate`)
    pub gate_ran: bool,
}

/// is the log on (opened, with its header, at the first call)
pub fn on() -> bool {
    *ON.get_or_init(|| match env_str("HEALTHLOG") {
        Some(p) => {
            *LOG.lock().unwrap() = std::fs::File::create(&p).ok().map(std::io::BufWriter::new);
            let ok = LOG.lock().unwrap().is_some();
            eprintln!("HEALTHLOG: per-frame health log {} ({})", p, if ok { "open" } else { "NOT opened" });
            if let Some(l) = LOG.lock().unwrap().as_mut() {
                let _ = writeln!(
                    l,
                    "# HEALTHLOG: R_post = Exp(dth) R_pred, dth world-frame rotation vector (deg); tilt = angle(z, Exp(dth) z) (deg); \
                     yaw = signed twist of Exp(dth) about world z (deg, Exp(dth) = S Rz(yaw), S about a horizontal axis); \
                     pred = state of frame k-1 after its solve propagated by the estimator's inertial model; d* = post - pred (world), \
                     dba/dbg = post(k) - post(k-1); speed = |v_post| (m/s); gate: n judged, median |r| (whitened), share gated \
                     (outcome 1 or 2) for all, corner tracks (kinds 1, 4) and points older than {} frames",
                    OLD_AGE
                );
                let (age, rho) = geom_cfg();
                let _ = writeln!(
                    l,
                    "# geometry: points with an observation kept in the newest frame after its gate, age = frame id - frame the \
                     estimator created the point in >= {} frames, with a depth (triangulated / depth-searched, or rows in the solve), \
                     any kind; X = position in the body frame of the newest frame after its solve; n_all; n_fin: rho >= {} 1/m; \
                     n_bad: rho <= 0 or not finite; over the finite: quartiles of |X| (m), sqrt eigenvalues of the covariance (1/n) \
                     of X (s1..s3, m) and of X/|X| (b1..b3), angle (deg) of the first axis of X to the body-frame velocity (NaN \
                     below 0.05 m/s) and to the mean bearing; n_st, d_st: finite points seen by two or more cameras in this frame, \
                     their median |X|; NaN for spreads and angles when n_fin < 5",
                    age,
                    g(rho, 6)
                );
                let _ = writeln!(
                    l,
                    "# frame t dth_x dth_y dth_z tilt yaw dv_x dv_y dv_z dp_x dp_y dp_z dba_x dba_y dba_z dbg_x dbg_y dbg_z speed \
                     n med gshare n_corner med_corner gshare_corner n_old med_old gshare_old \
                     n_all n_fin n_bad d_q25 d_med d_q75 s1 s2 s3 b1 b2 b3 ang_v ang_bear n_st d_st"
                );
            }
            ok
        }
        None => false,
    })
}

/// are the gate statistics of the newest frame computed (`Frame::gate`): with the log, or for TRKLOST (restart.rs)
pub fn stats_on() -> bool {
    on() || *STATS.get_or_init(|| env_str("TRKLOST").map_or(false, |v| crate::fmt::atof(&v) > 0.0))
}

/// the prediction of a new frame was computed again (not the estimator's own initial value)
pub fn count_again() {
    N_AGAIN.fetch_add(1, Relaxed);
}

/// The tilt and the yaw of a world-frame rotation vector (degrees): R = Exp(dth) = S Rz(yaw) (swing-twist about the
/// world z: S turns about a horizontal axis); tilt = angle between z and R z (the angle of S), yaw in (-180, 180].
pub fn tilt_yaw(dth: &V3) -> (f64, f64) {
    let r = exp_r(dth);
    let q = quat_of(&r);
    let (w, z) = (f64::from(q[0]), f64::from(q[3]));
    let tilt = f64::from(r[(2, 2)]).clamp(-1.0, 1.0).acos().to_degrees();
    // (the twist's quaternion (w, 0, 0, z) up to its norm; q and -q give the same angle modulo 360)
    let mut yaw = if w == 0.0 && z == 0.0 { 0.0 } else { 2.0 * z.atan2(w) };
    if yaw > std::f64::consts::PI {
        yaw -= 2.0 * std::f64::consts::PI;
    } else if yaw <= -std::f64::consts::PI {
        yaw += 2.0 * std::f64::consts::PI;
    }
    (tilt, yaw.to_degrees())
}

/// The gate statistics of one frame from (|r| (NaN without a residual), gated (outcome 1 or 2), corner track, age):
/// [n, median |r|, share gated] for all, the corner tracks, the points older than `OLD_AGE`; NaN for an empty class.
pub fn gate_stats(obs: &[(f64, bool, bool, i32)]) -> [f64; 9] {
    let mut out = [f64::NAN; 9];
    let classes: [&dyn Fn(&(f64, bool, bool, i32)) -> bool; 3] = [&|_| true, &|o| o.2, &|o| o.3 > OLD_AGE];
    for (c, sel) in classes.iter().enumerate() {
        let mut r: Vec<f64> = Vec::new();
        let (mut n, mut ng) = (0usize, 0usize);
        for o in obs.iter().filter(|o| sel(o)) {
            n += 1;
            ng += o.1 as usize;
            if o.0.is_finite() {
                r.push(o.0);
            }
        }
        out[3 * c] = n as f64;
        if n > 0 {
            out[3 * c + 1] = median(&mut r);
            out[3 * c + 2] = ng as f64 / n as f64;
        }
    }
    out
}

fn median(v: &mut [f64]) -> f64 {
    if v.is_empty() {
        return f64::NAN;
    }
    v.sort_by(|a, b| a.partial_cmp(b).unwrap());
    let m = v.len() / 2;
    if v.len() % 2 == 1 {
        v[m]
    } else {
        0.5 * (v[m - 1] + v[m])
    }
}

/// the gate statistics of a frame the gate did not run in
pub fn no_gate() -> [f64; 9] {
    let mut s = [f64::NAN; 9];
    s[0] = 0.0;
    s[3] = 0.0;
    s[6] = 0.0;
    s
}

/// The principal spreads of a set of 3-vectors: the square roots of the eigenvalues of their covariance about their
/// mean (divided by n), largest first, and the unit eigenvector of the largest; None for fewer than 2 vectors.
pub fn spread(v: &[[f64; 3]]) -> Option<([f64; 3], [f64; 3])> {
    if v.len() < 2 {
        return None;
    }
    let n = v.len() as f64;
    let mut m = [0.0; 3];
    for x in v {
        for k in 0..3 {
            m[k] += x[k] / n;
        }
    }
    let mut c = nalgebra::Matrix3::<f64>::zeros();
    for x in v {
        let d = nalgebra::Vector3::new(x[0] - m[0], x[1] - m[1], x[2] - m[2]);
        c += d * d.transpose() / n;
    }
    let es = nalgebra::SymmetricEigen::new(c);
    let mut idx = [0usize, 1, 2];
    idx.sort_by(|&a, &b| es.eigenvalues[b].partial_cmp(&es.eigenvalues[a]).unwrap_or(std::cmp::Ordering::Equal));
    let s = [es.eigenvalues[idx[0]].max(0.0).sqrt(), es.eigenvalues[idx[1]].max(0.0).sqrt(), es.eigenvalues[idx[2]].max(0.0).sqrt()];
    let a = es.eigenvectors.column(idx[0]);
    Some((s, [a[0], a[1], a[2]]))
}

/// the value at fraction `q` (0..1) of sorted values, linear interpolation; NaN when empty
fn quant(v: &[f64], q: f64) -> f64 {
    if v.is_empty() {
        return f64::NAN;
    }
    let x = q * (v.len() - 1) as f64;
    let (i, fr) = (x.floor() as usize, x - x.floor());
    if i + 1 < v.len() {
        v[i] * (1.0 - fr) + v[i + 1] * fr
    } else {
        v[i]
    }
}

/// the angle (deg, 0..90) between the axis `a` (unit, either sign) and the direction `d`; NaN when |d| is 0
fn axis_angle(a: &[f64; 3], d: &[f64; 3]) -> f64 {
    let nd = (d[0] * d[0] + d[1] * d[1] + d[2] * d[2]).sqrt();
    if !(nd > 0.0) {
        return f64::NAN;
    }
    ((a[0] * d[0] + a[1] * d[1] + a[2] * d[2]).abs() / nd).min(1.0).acos().to_degrees()
}

/// how a point of the newest frame enters the geometry columns (`geom`, `n_fin`)
enum PtGeo {
    /// not counted: younger than HLAGE frames, or no depth
    Skip,
    /// n_bad: an inverse distance at most 0 or not finite (or a position that is not finite)
    Bad,
    /// farther than 1 / HLRHO
    Far,
    /// n_fin: its position in the body frame of the newest frame and its distance
    Fin([f64; 3], f64),
}

/// the class of point `p` in the newest frame `h` (state `x`), with the minimum age and inverse distance
fn pt_geo(w: &crate::points::Win, h_id: i32, x: &Nav, p: &crate::points::Pt, min_age: i32, rho_min: f64) -> PtGeo {
    if h_id - p.born < min_age || !(p.tri || p.a.nrows() > 0) {
        return PtGeo::Skip;
    }
    let rho = f64::from(p.f[2]);
    let b = w.pt_body_rho(x, p);
    let b = [f64::from(b[0]), f64::from(b[1]), f64::from(b[2])];
    if !(rho > 0.0) || !rho.is_finite() || !b.iter().all(|v| v.is_finite()) {
        return PtGeo::Bad;
    }
    if rho < rho_min {
        return PtGeo::Far;
    }
    let xb = [b[0] / rho, b[1] / rho, b[2] / rho];
    let dist = (xb[0] * xb[0] + xb[1] * xb[1] + xb[2] * xb[2]).sqrt();
    if !(dist > 0.0) {
        return PtGeo::Bad;
    }
    PtGeo::Fin(xb, dist)
}

/// n_fin of the newest frame (column 31 of the log; `geom`'s second value) alone: the points with an observation in the
/// newest frame, at least HLAGE frames old, with a depth and an inverse distance of at least HLRHO. Used by the
/// tracking-lost rule TRKPTS (restart.rs) with or without the log.
pub fn n_fin(w: &crate::points::Win, pt: &std::collections::BTreeMap<i32, crate::points::Pt>) -> usize {
    let Some(h) = w.fr.back() else { return 0 };
    let (min_age, rho_min) = geom_cfg();
    let mut ids: Vec<i32> = h.obs.iter().map(|o| o.id).collect();
    ids.sort_unstable();
    ids.dedup();
    ids.iter().filter(|id| pt.get(id).map_or(false, |p| matches!(pt_geo(w, h.id, &h.x, p, min_age, rho_min), PtGeo::Fin(..)))).count()
}

/// The geometry columns of the newest frame (module documentation): one pass over its observations.
pub fn geom(w: &crate::points::Win, pt: &std::collections::BTreeMap<i32, crate::points::Pt>) -> [f64; NGEOM] {
    let mut out = [f64::NAN; NGEOM];
    let Some(h) = w.fr.back() else { return out };
    let (min_age, rho_min) = geom_cfg();
    // the cameras that observe each point in this frame (the observations of a point may not be adjacent)
    let mut cams: std::collections::BTreeMap<i32, u32> = std::collections::BTreeMap::new();
    for o in &h.obs {
        *cams.entry(o.id).or_insert(0) |= 1u32 << o.cam.min(31);
    }
    let x = &h.x;
    let (mut n_all, mut n_bad) = (0usize, 0usize);
    let mut pos: Vec<[f64; 3]> = Vec::new();
    let mut bear: Vec<[f64; 3]> = Vec::new();
    let mut d: Vec<f64> = Vec::new();
    let mut d_st: Vec<f64> = Vec::new();
    for (id, cm) in cams.iter() {
        let Some(p) = pt.get(id) else { continue };
        let (xb, dist) = match pt_geo(w, h.id, x, p, min_age, rho_min) {
            PtGeo::Skip => continue,
            PtGeo::Bad => {
                n_all += 1;
                n_bad += 1;
                continue;
            }
            PtGeo::Far => {
                n_all += 1;
                continue;
            }
            PtGeo::Fin(xb, dist) => {
                n_all += 1;
                (xb, dist)
            }
        };
        pos.push(xb);
        bear.push([xb[0] / dist, xb[1] / dist, xb[2] / dist]);
        d.push(dist);
        if cm.count_ones() >= 2 {
            d_st.push(dist);
        }
    }
    let n_fin = pos.len();
    out[0] = n_all as f64;
    out[1] = n_fin as f64;
    out[2] = n_bad as f64;
    d.sort_by(|a, b| a.partial_cmp(b).unwrap());
    out[3] = quant(&d, 0.25);
    out[4] = quant(&d, 0.5);
    out[5] = quant(&d, 0.75);
    if n_fin >= 5 {
        if let (Some((s, a)), Some((sb, _))) = (spread(&pos), spread(&bear)) {
            out[6..9].copy_from_slice(&s);
            out[9..12].copy_from_slice(&sb);
            let vb = x.r.transpose() * x.v;
            if f64::from(vb.norm()) >= 0.05 {
                out[12] = axis_angle(&a, &[f64::from(vb[0]), f64::from(vb[1]), f64::from(vb[2])]);
            }
            let mut mb = [0.0; 3];
            for u in &bear {
                for k in 0..3 {
                    mb[k] += u[k];
                }
            }
            out[13] = axis_angle(&a, &mb);
        }
    }
    out[14] = d_st.len() as f64;
    d_st.sort_by(|a, b| a.partial_cmp(b).unwrap());
    out[15] = quant(&d_st, 0.5);
    out
}

/// the line of a solved frame: frame id, time, the corrections against `hl.pred` (NaN without one), |v|, the gate,
/// the geometry (`geom`)
pub fn line(id: usize, t: f64, hl: &Frame, post: &Nav, geo: &[f64; NGEOM]) {
    let mut c = [f64::NAN; 17];
    if let Some((prev, pred)) = hl.pred {
        let dth = log_r(&(post.r * pred.r.transpose()));
        let (tilt, yaw) = tilt_yaw(&dth);
        for k in 0..3 {
            c[k] = f64::from(dth[k]).to_degrees();
            c[5 + k] = f64::from(post.v[k] - pred.v[k]);
            c[8 + k] = f64::from(post.p[k] - pred.p[k]);
            c[11 + k] = f64::from(post.ba[k] - prev.ba[k]);
            c[14 + k] = f64::from(post.bg[k] - prev.bg[k]);
        }
        c[3] = tilt;
        c[4] = yaw;
    }
    let mut s = format!("{} {}", id, g(t, 12));
    for v in c.iter() {
        s.push(' ');
        s.push_str(&g(*v, 7));
    }
    s.push(' ');
    s.push_str(&g(post.v.norm(), 7));
    for v in hl.gate.iter() {
        s.push(' ');
        s.push_str(&g(*v, 6));
    }
    for v in geo.iter() {
        s.push(' ');
        s.push_str(&g(*v, 6));
    }
    if let Some(l) = LOG.lock().unwrap().as_mut() {
        let _ = writeln!(l, "{}", s);
    }
    N.fetch_add(1, Relaxed);
}

/// a restart of the run (VIASN, DIVV, TRKLOST, TRKPTS): one comment line; the file goes on
pub fn restart(i: usize, why: &str) {
    if !on() {
        return;
    }
    if let Some(l) = LOG.lock().unwrap().as_mut() {
        let _ = writeln!(l, "# restart at frame {} ({})", i, why);
        let _ = l.flush();
    }
}

/// flush and one line (end of the run): lines written, predictions computed again
pub fn done() {
    if !on() {
        return;
    }
    if let Some(l) = LOG.lock().unwrap().as_mut() {
        let _ = l.flush();
    }
    eprintln!(
        "  HEALTHLOG: lines {}; predictions computed again because the state of the previous frame changed after its solve: {}",
        N.load(Relaxed),
        N_AGAIN.load(Relaxed)
    );
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::Real;

    fn close(a: f64, b: f64, tol: f64) -> bool {
        (a - b).abs() <= tol
    }

    #[test]
    fn tilt_yaw_split() {
        let tol = if std::mem::size_of::<Real>() == 4 { 1e-3 } else { 1e-9 };
        let a: f64 = 0.3;
        // about z: all yaw
        let (t, y) = tilt_yaw(&V3::new(0.0, 0.0, a as Real));
        assert!(close(t, 0.0, tol) && close(y, a.to_degrees(), tol), "{} {}", t, y);
        let (t, y) = tilt_yaw(&V3::new(0.0, 0.0, -a as Real));
        assert!(close(t, 0.0, tol) && close(y, -a.to_degrees(), tol), "{} {}", t, y);
        // about a horizontal axis: all tilt
        let (t, y) = tilt_yaw(&V3::new(a as Real, 0.0, 0.0));
        assert!(close(t, a.to_degrees(), tol) && close(y, 0.0, tol), "{} {}", t, y);
        let (t, y) = tilt_yaw(&(V3::new(1.0, -2.0, 0.0).normalize() * a as Real));
        assert!(close(t, a.to_degrees(), tol) && close(y, 0.0, tol), "{} {}", t, y);
        // S Rz(yaw): a swing about a horizontal axis after a twist about z
        let b: f64 = 0.1;
        let r = exp_r(&V3::new(0.0, b as Real, 0.0)) * exp_r(&V3::new(0.0, 0.0, a as Real));
        let (t, y) = tilt_yaw(&log_r(&r));
        assert!(close(t, b.to_degrees(), tol) && close(y, a.to_degrees(), tol), "{} {}", t, y);
        // near a half turn about z: the sign of the yaw follows the rotation vector
        let (t, y) = tilt_yaw(&V3::new(0.0, 0.0, 3.0));
        assert!(close(t, 0.0, tol) && close(y, 3.0f64.to_degrees(), 1e3 * tol), "{} {}", t, y);
    }

    #[test]
    fn spread_axes() {
        // (+-a, 0, 0), (0, +-b, 0) about (1, 2, 3): covariance diag(a^2 / 2, b^2 / 2, 0)
        let (a, b) = (4.0, 2.0);
        let c = [1.0, 2.0, 3.0];
        let v = [[c[0] + a, c[1], c[2]], [c[0] - a, c[1], c[2]], [c[0], c[1] + b, c[2]], [c[0], c[1] - b, c[2]]];
        let (s, ax) = spread(&v).unwrap();
        assert!(close(s[0], a / 2f64.sqrt(), 1e-12) && close(s[1], b / 2f64.sqrt(), 1e-12) && s[2].abs() < 1e-7, "{:?}", s);
        assert!(close(ax[0].abs(), 1.0, 1e-12));
        // a rotated line: one spread, the axis along it, the others 0
        let dir = [1.0 / 3f64.sqrt(); 3];
        let v: Vec<[f64; 3]> = (0..11).map(|k| {
            let t = k as f64 - 5.0;
            [t * dir[0] + 7.0, t * dir[1], t * dir[2] - 1.0]
        }).collect();
        let (s, ax) = spread(&v).unwrap();
        // the variance of -5 ..= 5 (1/n): 10
        assert!(close(s[0], 10f64.sqrt(), 1e-9) && s[1] < 1e-6 && s[2] < 1e-6, "{:?}", s);
        assert!(close(axis_angle(&ax, &dir), 0.0, 1e-4));
        assert!(close(axis_angle(&ax, &[-1.0, -1.0, -1.0]), 0.0, 1e-4));
        assert!(close(axis_angle(&[1.0, 0.0, 0.0], &[0.0, 0.0, 2.0]), 90.0, 1e-9));
        assert!(spread(&v[..1]).is_none());
        // quantiles with linear interpolation
        assert!(close(quant(&[1.0, 2.0, 3.0, 4.0], 0.5), 2.5, 1e-12) && close(quant(&[1.0, 2.0, 3.0, 4.0], 0.25), 1.75, 1e-12));
        assert!(quant(&[], 0.5).is_nan());
    }

    #[test]
    fn gate_stats_classes() {
        // (|r|, gated, corner, age)
        let obs = [(1.0, false, true, 10), (3.0, true, false, 60), (f64::NAN, true, true, 70), (2.0, false, false, 5)];
        let s = gate_stats(&obs);
        assert_eq!(s[0], 4.0);
        assert!(close(s[1], 2.0, 1e-12));
        assert!(close(s[2], 0.5, 1e-12));
        assert_eq!(s[3], 2.0);
        assert!(close(s[4], 1.0, 1e-12));
        assert!(close(s[5], 0.5, 1e-12));
        assert_eq!(s[6], 2.0);
        assert!(close(s[7], 3.0, 1e-12));
        assert!(close(s[8], 1.0, 1e-12));
        let e = gate_stats(&[]);
        assert_eq!(e[0], 0.0);
        assert!(e[1].is_nan() && e[2].is_nan());
    }
}
