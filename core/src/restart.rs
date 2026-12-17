//! Restarts of a run and the trajectory they leave. `main.rs` runs the estimator from a first frame to the end; a
//! restart builds a new estimator from a later frame (new alignment, new grace time) and keeps what this module
//! holds: the trajectory file, the poses not yet written, the segments made so far. Everything here is off by
//! default; with the switches unset the trajectory is written as it is made, line by line.
//!
//!   VIASN=s, VIASNV (4 m/s), VIASNK (0: no limit)   the start's safety net: within s seconds of the filter's start a
//!       speed above VIASNV restarts the run from that frame and drops what the segment wrote (the trajectory then
//!       begins later). Repeated until a start holds; VIASNK > 0 bounds the restarts of one segment.
//!   STARTWARN=s (10; 0: off)   when the start that holds gives a first pose more than s seconds after the run's
//!       first frame (frame 0, or START), a banner of three lines "WARNING: ..." on stderr: how late the trajectory
//!       begins and how many restarts the start took. Printed once the start can no longer be undone (the VIASN
//!       window has passed, or the run ended), so never for a start that is then discarded.
//!   DIVV=v (0: off)   restart after a divergence, at any time: after the VIASN window of the segment (at any time
//!       without VIASN), a filter speed above v m/s or a non-finite state at frame i ends the segment. Its last
//!       healthy frame h is the last frame before i with a speed of at most DIVOK (DIVV / 2), moved DIVBACK (5) s
//!       earlier; never before the segment's first pose and never more than DIVHOLD (60) s before i. The poses
//!       after h are removed; the run starts again from frame i (at most DIVK (50) times; then the old stop at
//!       |p| > 1e5 is the last resort). While DIVV is on the last DIVHOLD seconds of trajectory lines (and all lines
//!       of a segment whose VIASN window is open) are held back, so that they can still be removed.
//!   TRKLOST=share (0: off), TRKMIN (20), TRKWIN (5 s), TRKSTART (5 s), TRKSN (15 s), TRKBACK (1 s)   tracking lost,
//!       a test that does not look at the speed. Per solved frame q = the share of the corner tracks the newest-frame
//!       gate rejected (at least TRKMIN of them judged), else the share of all judged observations rejected (at least
//!       TRKMIN judged), else 1 (nothing to judge); frames in which the gate did not run are left out. Tracking is
//!       lost at frame i when the median of q over the frames of the last TRKWIN seconds exceeds the share; the
//!       window must lie after the first TRKSTART seconds from the frame the filter started at in the segment and
//!       its frames must span at least 80 % of TRKWIN. Within TRKSN seconds of that start the start was not held: it
//!       is discarded as a VIASN restart discards it (bounded by VIASNK as those are). Later the segment ends as at a
//!       DIVV divergence, except for h: the frame TRKBACK seconds before the window's first frame (never before the
//!       segment's first pose); restarts counted against DIVK with DIVV's. Lines are held back for the longer of
//!       DIVHOLD (with DIVV) and TRKWIN + TRKBACK + 1 s, and all lines of a segment for its first TRKSN seconds.
//!   TRKPTS=N (0: off), TRKPTSWIN (3 s)   tracking lost, a second criterion: too few well-tracked points at a
//!       finite distance. Per solved frame n_fin = the points kept in the newest frame (after its gate), at least
//!       HLAGE (10) frames old, with a depth and a valid inverse distance of at least HLRHO (0.01 1/m) (the health
//!       log's n_fin, `healthlog::n_fin`; computed only when the rule is on, with or without the log). Tracking is
//!       lost at frame i when n_fin < N at every solved frame of the last TRKPTSWIN seconds; the window obeys the
//!       conventions of TRKLOST (after the first TRKSTART seconds from the filter's start in the segment, its frames
//!       spanning at least 80 % of TRKPTSWIN), and what follows a declaration is that of TRKLOST (TRKSN, VIASNK and
//!       DIVK bounds), except for h after a loss mid-run. TRKPTSOK=M (3 x TRKPTS; at least TRKPTS), TRKPTSLOOK (10 s;
//!       0: no look-back): from the window's first frame the rule walks back over the segment's solved frames while
//!       n_fin < M, at most TRKPTSLOOK seconds and never before the frame the filter started at; the earliest frame
//!       reached, L, is the first frame of the low stretch (the window's first frame when the frame before it is at
//!       or above M), and h is the frame TRKBACK seconds before L (`trk_pts_low_start`, `trk_choose_h`). The
//!       declaration itself does not change. It does not need the gate. TRKLOST and TRKPTS can be on alone or
//!       together (TRKMIN, TRKWIN belong to TRKLOST; TRKSTART, TRKSN, TRKBACK are shared). Lines are held back for
//!       the longer of DIVHOLD (with DIVV) and W + TRKBACK + 1 s, W the longest reach of the rules that are on
//!       (TRKWIN; TRKPTSWIN + TRKPTSLOOK), so that h is always still held; were it not, h would be the oldest pose
//!       of the segment still held.
//!       The rules are tested in this order at a frame: VIASN, DIVV, TRKLOST, TRKPTS; the first that fires acts.
//!
//! The splice: a new segment is written in the frame of the trajectory so far, by a rotation about the vertical and a
//! translation, constant for the segment. Its first pose is put at the position of the pose at h (the motion during
//! the gap is unknown); its heading is that of the attitude at h carried over the gap with the gyroscope samples
//! (less the gyroscope bias at h; with the Earth's rate on, less that too). Both world frames are gravity aligned, so
//! the yaw and the translation are the only free quantities; the tilt the two attitudes disagree by is logged (a
//! fresh start's first attitude can be a few degrees off in tilt; the yaw found is little affected by it).
//! The per-run files made again at every restart (STATELOG, FRAMETIMES, and the other logs opened by `run_from`) cover
//! the last segment only. The records of RTS are made again too, but a restart after a divergence or a loss keeps
//! those of the segment it ends as `<records>.seg<k>`, with the segment's map (`Yaw`) at full precision (rts.rs), so
//! that `srif smooth` smooths every segment. The observation log (OBSLOG) goes on across such a restart: it is cut
//! back to the end of the ended segment's last kept frame h (`photo::obs_log_cut`) and the next segment continues it,
//! also after a discarded start of its own (cut back to the same length); a discarded start of the first segment
//! makes it again, as before. HEALTHLOG, GATELOG and LPALOG are opened once per process and log every attempt.
//!
//! The segment file `<trajectory>.seg` (written when DIVV, TRKLOST or TRKPTS is on, or when a late start was warned
//! about): a comment header, one line `# start ...` and one line per segment. A segment that ends by either
//! tracking-lost rule has the end `lost`; with TRKPTS on every segment line has a 14th column `lost_by` after `gap_s`
//! (`share`, `points`, or `-` for the other ends), and the `# start` line counts the start's restarts per rule. With
//! TRKPTS off the file is as it was before the rule existed.
//!
//! The speed tests assume a walking carrier (a healthy filter stays well below VIASNV and DIVV); they are not suited
//! to a platform that moves fast (a vehicle), where the thresholds would have to be chosen for its speeds or the
//! rules left off.
use crate::config::env;
use crate::fmt::{g, g6, row};
use crate::io::traj_line;
use crate::mat::*;
use crate::nav::*;
use crate::Real;
use std::collections::VecDeque;
use std::io::Write;

/// one trajectory line before it is formatted: frame, time, state, the counters of the line
#[derive(Clone, Copy)]
pub struct Rec {
    pub fi: usize,
    pub t: f64,
    pub x: Nav,
    pub nobs: usize,
    pub npts: usize,
    pub ngate: i64,
    pub total: f64,
}

/// the rotation about the vertical (z) by `psi`
pub fn rot_z(psi: Real) -> M3 {
    let (s, c) = (psi.sin(), psi.cos());
    M3::new(c, -s, 0.0, s, c, 0.0, 0.0, 0.0, 1.0)
}

/// the map of a segment's world into the frame of the trajectory: x -> (Rz(psi) x, Rz(psi) R, ...) + tau
#[derive(Clone, Copy, Debug)]
pub struct Yaw {
    pub psi: Real,
    pub tau: V3,
    rz: M3,
    ident: bool,
}
impl Yaw {
    pub fn identity() -> Self {
        Yaw { psi: 0.0, tau: V3::zeros(), rz: M3::identity(), ident: true }
    }
    pub fn new(psi: Real, tau: V3) -> Self {
        Yaw { psi, tau, rz: rot_z(psi), ident: false }
    }
    /// the identity (the segment keeps its own world)
    pub fn is_identity(&self) -> bool {
        self.ident
    }
    /// position, velocity and attitude moved; the biases are in the body frame and stay
    pub fn apply(&self, x: &Nav) -> Nav {
        if self.ident {
            return *x;
        }
        Nav { p: self.rz * x.p + self.tau, v: self.rz * x.v, ba: x.ba, bg: x.bg, r: self.rz * x.r }
    }
    /// `self` after `inner` (first `inner`, then `self`)
    pub fn compose(&self, inner: &Yaw) -> Yaw {
        if inner.ident {
            return *self;
        }
        if self.ident {
            return *inner;
        }
        Yaw::new(self.psi + inner.psi, self.rz * inner.tau + self.tau)
    }
}

/// the attitude `r0` (body -> world) of frame `from` carried to frame `to` with the gyroscope samples of the frames
/// from + 1 ..= to (`imu[k]`: the samples between frame k - 1 and frame k), less the bias `bg`; `earth`: the Earth's
/// rate vector in that world frame, subtracted as the gyroscope model does (None: not used)
pub fn propagate_att(r0: &M3, bg: &V3, earth: Option<&V3>, imu: &[Vec<Imu>], from: usize, to: usize) -> M3 {
    let mut r = *r0;
    for pk in imu.iter().take(to + 1).skip(from + 1) {
        for im in pk {
            let mut w = im.w - bg;
            if let Some(e) = earth {
                w -= r.transpose() * e;
            }
            r *= exp_r(&(w * im.dt as Real));
        }
    }
    r
}

/// the rotation about the vertical that brings `r_new` closest to `r_ref` (both body -> world, z up): the angle psi
/// with Rz(psi) r_new nearest to r_ref (largest trace of Rz' r_ref r_new'), and the angle of the rotation left
/// (the disagreement of the tilts)
pub fn best_yaw(r_ref: &M3, r_new: &M3) -> (Real, Real) {
    let d = r_ref * r_new.transpose();
    let psi = (d[(1, 0)] - d[(0, 1)]).atan2(d[(0, 0)] + d[(1, 1)]);
    let rest = log_r(&(rot_z(-psi) * d)).norm();
    (psi, rest)
}

/// the splice of a new segment: `anchor` the pose at h in the trajectory's frame, `r_prop` the attitude at h carried
/// to the new segment's first frame (same frame), `x_new` the new segment's first pose in its own world. Returns the
/// map of the new segment and the tilt disagreement (rad).
pub fn splice(anchor: &Nav, r_prop: &M3, x_new: &Nav) -> (Yaw, Real) {
    let (psi, rest) = best_yaw(r_prop, &x_new.r);
    let rz = rot_z(psi);
    (Yaw::new(psi, anchor.p - rz * x_new.p), rest)
}

/// why the last healthy frame is where it is
#[derive(Clone, Copy, Debug, PartialEq)]
pub enum HWhy {
    /// the last frame at most DIVOK (index `j` of the records), moved DIVBACK seconds earlier
    Back { j: usize },
    /// that rule went before the segment's first pose (index `j`), or no frame was at most DIVOK (`j` None)
    First { j: Option<usize> },
    /// the rule went back more than DIVHOLD seconds before i
    Hold,
}

/// The last healthy frame. `recs`: (frame, time, speed) of the segment's poses still held, in order, all before
/// frame i; `first`: (frame, time) of the segment's first pose; `t_i`: time of frame i. Returns the index into
/// `recs` and the reason (None: no pose held).
pub fn choose_h(recs: &[(usize, f64, Real)], first: (usize, f64), t_i: f64, ok: Real, back: f64, hold: f64) -> Option<(usize, HWhy)> {
    if recs.is_empty() {
        return None;
    }
    let lim = t_i - hold;
    let first_idx = recs.iter().position(|r| r.0 == first.0);
    let j = recs.iter().rposition(|r| r.2 <= ok);
    let (cand, why) = match j {
        Some(j) => {
            let target = recs[j].1 - back;
            if target <= first.1 {
                (first_idx, HWhy::First { j: Some(j) })
            } else {
                (recs.iter().rposition(|r| r.1 <= target), HWhy::Back { j })
            }
        }
        None => (first_idx, HWhy::First { j: None }),
    };
    match cand {
        Some(c) if recs[c].1 >= lim => Some((c, why)),
        _ => Some((recs.iter().position(|r| r.1 >= lim).unwrap_or(recs.len() - 1), HWhy::Hold)),
    }
}

/// DIVV and its companions
#[derive(Clone, Copy, Debug)]
pub struct DivCfg {
    pub v: Real,
    pub ok: Real,
    pub back: f64,
    pub hold: f64,
    pub k: usize,
}
impl DivCfg {
    pub fn from_env() -> Option<DivCfg> {
        let v = env("DIVV", 0.0);
        if !(v > 0.0) {
            return None;
        }
        Some(DivCfg {
            v,
            ok: env("DIVOK", v / 2.0),
            back: f64::from(env("DIVBACK", 5.0)).max(0.0),
            hold: f64::from(env("DIVHOLD", 60.0)).max(0.0),
            k: env("DIVK", 50.0).max(0.0) as usize,
        })
    }
}

/// TRKLOST, TRKPTS and their companions (see the module documentation); present when either rule is on
#[derive(Clone, Copy, Debug)]
pub struct TrkCfg {
    /// (TRKLOST) the median share above which tracking is lost (0: the rule is off)
    pub share: f64,
    /// observations judged that make a share (TRKMIN)
    pub min: f64,
    /// (TRKLOST) window (s)
    pub win: f64,
    /// (TRKPTS) the count of well-tracked points at a finite distance below which a frame counts as lost (0: the
    /// rule is off), and its window (s, TRKPTSWIN)
    pub pts: f64,
    pub pts_win: f64,
    /// (TRKPTS) a loss mid-run: the level n_fin must reach to end the low stretch looked back over (TRKPTSOK, at
    /// least `pts`), and how far back from the window's first frame (s, TRKPTSLOOK; 0: no look-back)
    pub pts_ok: f64,
    pub pts_look: f64,
    /// delay from the filter's start, start window, step back (s)
    pub start: f64,
    pub sn: f64,
    pub back: f64,
    /// restarts allowed (DIVK, shared with DIVV)
    pub k: usize,
}
impl TrkCfg {
    pub fn from_env() -> Option<TrkCfg> {
        let f = |k: &str, d: f64| std::env::var(k).ok().map_or(d, |v| crate::fmt::atof(&v));
        let share = f("TRKLOST", 0.0);
        let pts = f("TRKPTS", 0.0);
        let (share_on, pts_on) = (share > 0.0, pts > 0.0);
        if !share_on && !pts_on {
            return None;
        }
        Some(TrkCfg {
            share: if share_on { share } else { 0.0 },
            min: f("TRKMIN", 20.0).max(1.0),
            win: f("TRKWIN", 5.0).max(0.0),
            pts: if pts_on { pts } else { 0.0 },
            pts_win: f("TRKPTSWIN", 3.0).max(0.0),
            pts_ok: f("TRKPTSOK", 3.0 * pts).max(pts),
            pts_look: f("TRKPTSLOOK", 10.0).max(0.0),
            start: f("TRKSTART", 5.0).max(0.0),
            sn: f("TRKSN", 15.0).max(0.0),
            back: f("TRKBACK", 1.0).max(0.0),
            k: f("DIVK", 50.0).max(0.0) as usize,
        })
    }
    /// is the share rule (TRKLOST) on, the points rule (TRKPTS)
    pub fn share_on(&self) -> bool {
        self.share > 0.0
    }
    pub fn pts_on(&self) -> bool {
        self.pts > 0.0
    }
    /// the name of the rules that are on, for the summary: TRKLOST, TRKPTS or TRKLOST+TRKPTS
    pub fn tag(&self) -> &'static str {
        match (self.share_on(), self.pts_on()) {
            (true, true) => "TRKLOST+TRKPTS",
            (false, true) => "TRKPTS",
            _ => "TRKLOST",
        }
    }
    /// the seconds of trajectory lines held back for a loss: the longer reach of the rules that are on (TRKLOST its
    /// window; TRKPTS its window and its look-back), the step back, one second to spare
    pub fn hold(&self) -> f64 {
        let w = if self.share_on() { self.win } else { 0.0 };
        let wp = if self.pts_on() { self.pts_win + self.pts_look } else { 0.0 };
        w.max(wp) + self.back + 1.0
    }
    /// (TRKPTS) the seconds of n_fin values kept: the window, the look-back, one second to spare
    pub fn pts_keep(&self) -> f64 {
        self.pts_win + self.pts_look + 1.0
    }
}

/// which tracking-lost rule declared a loss
#[derive(Clone, Copy, Debug, PartialEq)]
pub enum TrkRule {
    /// TRKLOST: the median share of rejected tracks
    Share,
    /// TRKPTS: too few well-tracked points at a finite distance
    Pts,
}
impl TrkRule {
    /// the switch's name (log lines, health log)
    pub fn name(&self) -> &'static str {
        match self {
            TrkRule::Share => "TRKLOST",
            TrkRule::Pts => "TRKPTS",
        }
    }
    /// the word of the segment file
    pub fn word(&self) -> &'static str {
        match self {
            TrkRule::Share => "share",
            TrkRule::Pts => "points",
        }
    }
    /// what the declaration's value is, for the log lines
    pub fn what(&self) -> &'static str {
        match self {
            TrkRule::Share => "median share",
            TrkRule::Pts => "largest n_fin",
        }
    }
}

/// TRKLOST: the value of a frame from its gate statistics (`healthlog::gate_stats`: n, median, share for all, the
/// corner tracks, the old points): the corner tracks' share gated when at least `min` of them were judged, else the
/// share of all when at least `min` were judged, else 1
pub fn trk_q(gate: &[f64; 9], min: f64) -> f64 {
    let min = min.max(1.0);
    if gate[3] >= min {
        gate[5]
    } else if gate[0] >= min {
        gate[2]
    } else {
        1.0
    }
}

/// a loss found by `trk_test` or `trk_pts_test`: the rule, its value (TRKLOST: the window's median of q; TRKPTS: the
/// window's largest n_fin), the window's first frame (frame, time), its frames, and the frame h is placed from
/// (frame, time): the window's first frame, or (TRKPTS, a loss mid-run) the first frame of the low stretch found by
/// `trk_pts_low_start`
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct TrkDecl {
    pub rule: TrkRule,
    pub val: f64,
    pub w0: (usize, f64),
    pub n: usize,
    pub low0: (usize, f64),
}

/// the frames of the last `win` seconds at the newest frame of `fr` (frames with t > t_i - win), when they count: the
/// window lies after the first `start` seconds from `t_on` and its frames span at least 80 % of `win`
fn trk_window<'a>(fr: &'a [(usize, f64, f64)], t_on: f64, win: f64, start: f64) -> Option<&'a [(usize, f64, f64)]> {
    let &(_, t_i, _) = fr.last()?;
    if t_i - win < t_on + start - 1e-6 {
        return None;
    }
    let j = fr.iter().position(|r| r.1 > t_i - win + 1e-6)?;
    let w = &fr[j..];
    if w[w.len() - 1].1 - w[0].1 < 0.8 * win - 1e-6 {
        return None;
    }
    Some(w)
}

/// TRKLOST at the newest frame of `fr` ((frame, time, q) of the segment's solved frames with a gate, in order, the
/// newest last; older frames may be missing): the window is the frames with t > t_i - win; it counts only when
/// t_i - win >= t_on + start (`t_on`: the time of the frame the filter started at) and its frames span at least 80 %
/// of `win`; the loss when its median of q exceeds `share`
pub fn trk_test(fr: &[(usize, f64, f64)], t_on: f64, c: &TrkCfg) -> Option<TrkDecl> {
    let w = trk_window(fr, t_on, c.win, c.start)?;
    let mut q: Vec<f64> = w.iter().map(|r| r.2).collect();
    q.sort_by(|a, b| a.partial_cmp(b).unwrap_or(std::cmp::Ordering::Equal));
    let m = q.len() / 2;
    let med = if q.len() % 2 == 1 { q[m] } else { 0.5 * (q[m - 1] + q[m]) };
    if med > c.share {
        Some(TrkDecl { rule: TrkRule::Share, val: med, w0: (w[0].0, w[0].1), n: w.len(), low0: (w[0].0, w[0].1) })
    } else {
        None
    }
}

/// TRKPTS at the newest frame of `fr` ((frame, time, n_fin) of the segment's solved frames, in order, the newest last;
/// older frames may be missing): the window is the frames with t > t_i - pts_win, under the conditions of `trk_test`
/// (after the first `start` seconds from `t_on`, its frames spanning at least 80 % of `pts_win`); the loss when n_fin
/// is below `pts` in every frame of the window
pub fn trk_pts_test(fr: &[(usize, f64, f64)], t_on: f64, c: &TrkCfg) -> Option<TrkDecl> {
    let w = trk_window(fr, t_on, c.pts_win, c.start)?;
    if w.iter().all(|r| r.2 < c.pts) {
        let mx = w.iter().fold(f64::NEG_INFINITY, |m, r| m.max(r.2));
        Some(TrkDecl { rule: TrkRule::Pts, val: mx, w0: (w[0].0, w[0].1), n: w.len(), low0: (w[0].0, w[0].1) })
    } else {
        None
    }
}

/// TRKPTS, a loss mid-run: the first frame L of the low stretch that ends in the window. From the window's first frame
/// `w0` back over the frames of `fr` ((frame, time, n_fin) of the segment's solved frames, in order) while n_fin is
/// below `ok` (TRKPTSOK), never to a frame more than `look` seconds (TRKPTSLOOK) before `w0` nor before `t_on` (the
/// frame the filter started at in the segment). Returns L (frame, time); `w0` itself when the frame before it is at
/// or above `ok`, when `look` is 0, or when `w0` is not in `fr`.
pub fn trk_pts_low_start(fr: &[(usize, f64, f64)], w0: (usize, f64), t_on: f64, ok: f64, look: f64) -> (usize, f64) {
    let Some(mut j) = fr.iter().position(|r| r.0 == w0.0) else { return w0 };
    while j > 0 {
        let r = fr[j - 1];
        if !(r.2 < ok) || r.1 < w0.1 - look - 1e-6 || r.1 < t_on - 1e-6 {
            break;
        }
        j -= 1;
    }
    (fr[j].0, fr[j].1)
}

/// TRKLOST: is a loss declared at time `t_i` the start not held (within `sn` seconds of the filter's start `t_on`)
pub fn trk_start_not_held(t_i: f64, t_on: f64, sn: f64) -> bool {
    t_i - t_on <= sn + 1e-6
}

/// TRKLOST, TRKPTS, a loss mid-run: the last kept frame h, the last record at or before `back` seconds before the
/// window's first frame (time `t_w0`; TRKPTS: the first frame of the low stretch); the segment's first pose when that goes before it. `recs`: (frame, time) of the
/// segment's poses still held, in order; `first`: (frame, time) of its first pose. Returns the index into `recs` and
/// whether it is the first pose (or the oldest pose held, when the first is no longer held); None: no pose held.
pub fn trk_choose_h(recs: &[(usize, f64)], first: (usize, f64), t_w0: f64, back: f64) -> Option<(usize, bool)> {
    if recs.is_empty() {
        return None;
    }
    let target = t_w0 - back;
    if target <= first.1 + 1e-6 {
        return Some((recs.iter().position(|r| r.0 == first.0).unwrap_or(0), true));
    }
    match recs.iter().rposition(|r| r.1 <= target + 1e-6) {
        Some(k) => Some((k, false)),
        None => Some((0, true)),
    }
}

/// how a segment ended
#[derive(Clone, Copy, Debug)]
pub enum End {
    Running,
    /// a divergence at frame i (time t), speed v, the state finite or not
    Div { i: usize, t: f64, v: Real, finite: bool },
    /// (TRKLOST, TRKPTS) tracking lost at frame i (time t): the rule and its value (the window's median share of
    /// rejected tracks, or its largest n_fin)
    Lost { i: usize, t: f64, val: f64, rule: TrkRule },
    /// the end of the data
    Data,
    /// the old stop (|p| > 1e5 or a non-finite position) at this frame
    Stop(usize),
}

/// one segment of the trajectory
#[derive(Clone, Copy, Debug)]
pub struct Seg {
    pub first: Option<(usize, f64)>,
    pub last: Option<(usize, f64)>,
    pub xf: Yaw,
    /// the tilt disagreement at the splice (rad)
    pub tilt: Option<Real>,
    pub end: End,
    /// seconds from the last kept pose to the next segment's first pose
    pub gap: Option<f64>,
    pub kept: usize,
    pub removed: usize,
    /// restarts of the start made in this segment (VIASN, TRKLOST / TRKPTS start not held)
    pub sn: usize,
}
impl Seg {
    fn new() -> Self {
        Seg { first: None, last: None, xf: Yaw::identity(), tilt: None, end: End::Running, gap: None, kept: 0, removed: 0, sn: 0 }
    }
}

struct Entry {
    seg: usize,
    fi: usize,
    t: f64,
    speed: Real,
    x: Nav,
    line: String,
}

struct Anchor {
    fi: usize,
    t: f64,
    x: Nav,
    /// the yaw of the segment the anchor belongs to (the Earth's rate vector of its world, turned into the frame of
    /// the trajectory)
    psi: Real,
}

/// the trajectory across the restarts of a run (see the module documentation)
pub struct Traj {
    pub out: Option<std::io::BufWriter<std::fs::File>>,
    pub path: String,
    pub div: Option<DivCfg>,
    /// TRKLOST, TRKPTS (Some when either is on)
    pub trk: Option<TrkCfg>,
    /// TRKLOST and TRKPTS declarations: starts not held (all segments), losses mid-run; of them by TRKPTS
    pub trk_sn: usize,
    pub trk_lost: usize,
    pub pts_sn: usize,
    pub pts_lost: usize,
    pub segs: Vec<Seg>,
    /// divergence restarts made
    pub restarts: usize,
    /// (frame, time) of the run's first frame
    pub run_first: (usize, f64),
    /// restarts before the start that holds: from the grace time (VIAT), from the safety net (VIASN)
    pub start_rebase: usize,
    pub start_sn: usize,
    /// of `start_sn`: those made by TRKLOST or TRKPTS (start not held); of them by TRKPTS
    pub start_trk: usize,
    pub start_pts: usize,
    /// STARTWARN seconds (0: off)
    pub warn_s: f64,
    warn_done: bool,
    warned: bool,
    /// the DIVK limit was logged
    pub spent_logged: bool,
    /// poses dropped by VIASN restarts of segments after the first (the first segment's go with the file)
    dropped: usize,
    tail: VecDeque<Entry>,
    anchor: Option<Anchor>,
    xf: Option<Yaw>,
}

impl Traj {
    pub fn from_env() -> Self {
        Traj {
            out: None,
            path: String::new(),
            div: DivCfg::from_env(),
            trk: TrkCfg::from_env(),
            trk_sn: 0,
            trk_lost: 0,
            pts_sn: 0,
            pts_lost: 0,
            segs: vec![Seg::new()],
            restarts: 0,
            run_first: (0, 0.0),
            start_rebase: 0,
            start_sn: 0,
            start_trk: 0,
            start_pts: 0,
            warn_s: f64::from(env("STARTWARN", 10.0)),
            warn_done: false,
            warned: false,
            spent_logged: false,
            dropped: 0,
            tail: VecDeque::new(),
            anchor: None,
            xf: None,
        }
    }

    /// the index of the current segment
    pub fn seg(&self) -> usize {
        self.segs.len() - 1
    }

    /// are trajectory lines held back (DIVV or TRKLOST), and for how many seconds
    pub fn holding(&self) -> bool {
        self.div.is_some() || self.trk.is_some()
    }
    fn hold_s(&self) -> f64 {
        self.div.map_or(0.0, |d| d.hold).max(self.trk.map_or(0.0, |t| t.hold()))
    }

    fn write(&mut self, s: &str) {
        if let Some(o) = self.out.as_mut() {
            let _ = o.write_all(s.as_bytes());
        }
    }

    /// a trajectory line: written at once (DIVV and TRKLOST off), or held back in the frame of the trajectory; the
    /// first line of a segment after a divergence or a loss makes the splice
    pub fn emit(&mut self, r: Rec, imu: &[Vec<Imu>], gi: &Inertial) {
        if self.out.is_none() {
            return;
        }
        let s = self.seg();
        if !self.holding() {
            self.write(&traj_line(r.t, &r.x, r.nobs, r.npts, r.ngate, r.total));
        } else {
            let xf = match self.xf {
                Some(xf) => xf,
                None => {
                    let xf = self.make_splice(&r, imu, gi);
                    self.xf = Some(xf);
                    xf
                }
            };
            let x = xf.apply(&r.x);
            let line = traj_line(r.t, &x, r.nobs, r.npts, r.ngate, r.total);
            self.tail.push_back(Entry { seg: s, fi: r.fi, t: r.t, speed: r.x.v.norm(), x, line });
        }
        let cur = &mut self.segs[s];
        cur.first.get_or_insert((r.fi, r.t));
        cur.last = Some((r.fi, r.t));
        cur.kept += 1;
    }

    fn make_splice(&mut self, r: &Rec, imu: &[Vec<Imu>], gi: &Inertial) -> Yaw {
        let s = self.seg();
        let (a_fi, a_t, a_x, a_psi) = match &self.anchor {
            None => return Yaw::identity(),
            Some(a) => (a.fi, a.t, a.x, a.psi),
        };
        let earth = if gi.earth_on { Some(rot_z(a_psi) * gi.earth_w) } else { None };
        let r_prop = propagate_att(&a_x.r, &a_x.bg, earth.as_ref(), imu, a_fi, r.fi);
        let (xf, tilt) = splice(&a_x, &r_prop, &r.x);
        let gap = r.t - a_t;
        self.segs[s].xf = xf;
        self.segs[s].tilt = Some(tilt);
        if s > 0 {
            self.segs[s - 1].gap = Some(gap);
        }
        eprintln!(
            "DIV: segment {} begins at frame {} (t {}), {} s after the last kept pose (frame {}); spliced: yaw {} deg, translation {} m (its first pose put at the kept pose: the motion in the gap is unknown); heading carried over the gap by the gyroscope; tilt disagreement {} deg{}",
            s,
            r.fi,
            g(r.t, 12),
            g6(gap),
            a_fi,
            g6(xf.psi.to_degrees()),
            row(xf.tau.as_slice(), 6),
            g6(tilt.to_degrees()),
            if tilt.to_degrees() > 3.0 { " (more than 3 deg: the attitude at the last healthy frame or the new segment's first attitude is off)" } else { "" }
        );
        xf
    }

    /// after a frame: (DIVV, TRKLOST) the held lines older than the hold time are written, those of the current
    /// segment only when its start windows (VIASN, TRKSN) have passed (`open`); (STARTWARN) the start is judged once
    /// it can no longer be undone
    pub fn after_frame(&mut self, t_now: f64, open: bool) {
        if self.holding() {
            let hold = self.hold_s();
            let cur = self.seg();
            while let Some(e) = self.tail.front() {
                if !(e.t < t_now - hold) || (e.seg == cur && !open) {
                    break;
                }
                let e = self.tail.pop_front().unwrap();
                self.write(&e.line);
            }
        }
        if open {
            self.start_check();
        }
    }

    /// STARTWARN: the banner, when the first segment's first pose is late
    fn start_check(&mut self) {
        if self.warn_done || self.seg() != 0 {
            return;
        }
        let Some((fi, t)) = self.segs[0].first else { return };
        self.warn_done = true;
        let late = t - self.run_first.1;
        if self.warn_s > 0.0 && late > self.warn_s {
            self.warned = true;
            let n = self.start_rebase + self.start_sn;
            eprintln!("WARNING: ================ LATE START ================");
            eprintln!(
                "WARNING: the trajectory begins {} s after the run's first frame (frame {}): its first pose is frame {} (t {}); the start took {} restart{} (grace time VIAT: {}, safety net VIASN: {}{})",
                g6(late),
                self.run_first.0,
                fi,
                g(t, 12),
                n,
                if n == 1 { "" } else { "s" },
                self.start_rebase,
                self.start_sn - self.start_trk,
                self.start_trk_text(", tracking lost ", ": ")
            );
            eprintln!("WARNING: there is no pose before that time (STARTWARN={})", g6(self.warn_s));
        }
    }

    /// the first segment's start restarts by the tracking-lost rules for the banner and the segment file: "" when
    /// neither rule is on; `pre` TRKLOST<sep>n when only TRKLOST is on (as before TRKPTS); otherwise the TRKLOST and the
    /// TRKPTS counts of the rules that are on
    fn start_trk_text(&self, pre: &str, sep: &str) -> String {
        let Some(tc) = self.trk else { return String::new() };
        let mut v: Vec<String> = Vec::new();
        if tc.share_on() {
            v.push(format!("TRKLOST{}{}", sep, self.start_trk - self.start_pts));
        }
        if tc.pts_on() {
            v.push(format!("TRKPTS{}{}", sep, self.start_pts));
        }
        format!("{}{}", pre, v.join(", "))
    }

    /// a VIASN restart (`by` None) or a start not held by a tracking-lost rule: the current segment's lines are
    /// dropped (those of earlier segments stay)
    pub fn restart_segment(&mut self, by: Option<TrkRule>) {
        let s = self.seg();
        let by_trk = by.is_some();
        let by_pts = by == Some(TrkRule::Pts);
        if by_trk {
            self.trk_sn += 1;
            self.pts_sn += by_pts as usize;
        }
        if s == 0 {
            self.start_sn += 1;
            self.start_trk += by_trk as usize;
            self.start_pts += by_pts as usize;
        } else {
            self.dropped += self.segs[s].kept;
        }
        self.tail.retain(|e| e.seg != s);
        let sn = self.segs[s].sn + 1;
        self.segs[s] = Seg::new();
        self.segs[s].sn = sn;
        self.xf = None;
    }

    /// a divergence at frame i: the last healthy frame, the poses after it removed, a new segment
    pub fn diverge(&mut self, i: usize, t_i: f64, v: Real, finite: bool) {
        let dc = self.div.expect("DIVV");
        // (STARTWARN) the first segment's start held (its VIASN window has passed)
        self.start_check();
        let s = self.seg();
        let recs: Vec<(usize, f64, Real)> = self.tail.iter().filter(|e| e.seg == s).map(|e| (e.fi, e.t, e.speed)).collect();
        let what = if finite { format!("|v| {} m/s", g6(v)) } else { "a non-finite state".to_string() };
        let first = self.segs[s].first;
        match first.and_then(|f| choose_h(&recs, f, t_i, dc.ok, dc.back, dc.hold)) {
            Some((k, why)) => {
                let (hf, ht) = (recs[k].0, recs[k].1);
                let removed = self.cut(s, hf, ht);
                let why_s = match why {
                    HWhy::Back { j } => format!("last frame at |v| <= {} m/s: frame {} (|v| {}), {} s earlier: frame {}", g6(dc.ok), recs[j].0, g6(recs[j].2), g6(dc.back), hf),
                    HWhy::First { j: Some(j) } => format!("last frame at |v| <= {} m/s: frame {}, {} s earlier is before the segment's first pose: frame {}", g6(dc.ok), recs[j].0, g6(dc.back), hf),
                    HWhy::First { j: None } => format!("no frame of the segment at |v| <= {} m/s: its first pose, frame {}", g6(dc.ok), hf),
                    HWhy::Hold => format!("the rule goes back more than DIVHOLD {} s: frame {} ({} s before frame {})", g6(dc.hold), hf, g6(t_i - ht), i),
                };
                eprintln!(
                    "DIV: {} at frame {} (t {}, segment {}): divergence. Last healthy frame {} (t {}; {}); {} poses after it removed; restart {} of at most {} from frame {}",
                    what,
                    i,
                    g(t_i, 12),
                    s,
                    hf,
                    g(ht, 12),
                    why_s,
                    removed,
                    self.restarts + 1,
                    dc.k,
                    i
                );
            }
            None => {
                eprintln!(
                    "DIV: {} at frame {} (t {}, segment {}): divergence; the segment has no pose held, nothing kept from it (the next segment is spliced at {}); restart {} of at most {} from frame {}",
                    what,
                    i,
                    g(t_i, 12),
                    s,
                    self.anchor.as_ref().map_or("nothing: it keeps its own frame".to_string(), |a| format!("frame {}", a.fi)),
                    self.restarts + 1,
                    dc.k,
                    i
                );
            }
        }
        self.segs[s].end = End::Div { i, t: t_i, v, finite };
        self.segs.push(Seg::new());
        self.xf = None;
        self.restarts += 1;
    }

    /// the current segment `s` ends at its held pose `hf` (time `ht`): the poses after it removed (returns how many),
    /// the pose at h the anchor of the next segment's splice
    fn cut(&mut self, s: usize, hf: usize, ht: f64) -> usize {
        let before = self.tail.len();
        self.tail.retain(|e| e.seg != s || e.fi <= hf);
        let removed = before - self.tail.len();
        let x = self.tail.iter().rev().find(|e| e.seg == s && e.fi == hf).map(|e| e.x).unwrap();
        self.anchor = Some(Anchor { fi: hf, t: ht, x, psi: self.segs[s].xf.psi });
        let cur = &mut self.segs[s];
        cur.last = Some((hf, ht));
        cur.kept -= removed;
        cur.removed = removed;
        removed
    }

    /// (TRKLOST, TRKPTS) tracking lost mid-run at frame i: h `back` seconds before the window's first frame (TRKPTS:
    /// before the first frame of the low stretch, `d.low0`), the poses after it removed, a new segment
    pub fn lose(&mut self, i: usize, t_i: f64, d: &TrkDecl) {
        let tc = self.trk.expect("TRKLOST or TRKPTS");
        // (STARTWARN) the first segment's start held
        self.start_check();
        let s = self.seg();
        let recs: Vec<(usize, f64)> = self.tail.iter().filter(|e| e.seg == s).map(|e| (e.fi, e.t)).collect();
        let (name, what) = (d.rule.name(), d.rule.what());
        // (TRKPTS) the low stretch: where it begins, and h placed from there
        let (low, from) = match d.rule {
            TrkRule::Pts => (format!("; n_fin below {} since frame {} (t {})", g6(tc.pts_ok), d.low0.0, g(d.low0.1, 12)), "the low stretch's first frame"),
            TrkRule::Share => (String::new(), "the window's first frame"),
        };
        match self.segs[s].first.and_then(|f| trk_choose_h(&recs, f, d.low0.1, tc.back)) {
            Some((k, at_first)) => {
                let (hf, ht) = recs[k];
                let removed = self.cut(s, hf, ht);
                eprintln!(
                    "{}: frame {} (t {}, segment {}): tracking lost mid-run, {} {} over the {} frames from frame {} (t {}){}; last kept frame h {} (t {}; {}); {} poses after it removed; restart {} of at most {} from frame {}",
                    name,
                    i,
                    g(t_i, 12),
                    s,
                    what,
                    g6(d.val),
                    d.n,
                    d.w0.0,
                    g(d.w0.1, 12),
                    low,
                    hf,
                    g(ht, 12),
                    if at_first { "the step back goes before the segment's first pose held: that pose".to_string() } else { format!("{} s before {}", g6(tc.back), from) },
                    removed,
                    self.restarts + 1,
                    tc.k,
                    i
                );
            }
            None => {
                eprintln!(
                    "{}: frame {} (t {}, segment {}): tracking lost mid-run, {} {} over the {} frames from frame {}{}; the segment has no pose held, nothing kept from it (the next segment is spliced at {}); restart {} of at most {} from frame {}",
                    name,
                    i,
                    g(t_i, 12),
                    s,
                    what,
                    g6(d.val),
                    d.n,
                    d.w0.0,
                    low,
                    self.anchor.as_ref().map_or("nothing: it keeps its own frame".to_string(), |a| format!("frame {}", a.fi)),
                    self.restarts + 1,
                    tc.k,
                    i
                );
            }
        }
        self.segs[s].end = End::Lost { i, t: t_i, val: d.val, rule: d.rule };
        self.segs.push(Seg::new());
        self.xf = None;
        self.restarts += 1;
        self.trk_lost += 1;
        self.pts_lost += (d.rule == TrkRule::Pts) as usize;
    }

    /// the end of the run: the held lines, the STARTWARN check, the segment file, the summary
    pub fn finish(&mut self, end: End) {
        let s = self.seg();
        self.segs[s].end = end;
        while let Some(e) = self.tail.pop_front() {
            self.write(&e.line);
        }
        if let Some(o) = self.out.as_mut() {
            let _ = o.flush();
        }
        self.start_check();
        if !self.holding() && !self.warned {
            return;
        }
        if self.out.is_some() {
            let p = format!("{}.seg", self.path);
            if let Err(e) = std::fs::write(&p, self.seg_file()) {
                eprintln!("cannot write {}: {}", p, e);
            }
        }
        if self.div.is_some() {
            let kept: usize = self.segs.iter().map(|s| s.kept).sum();
            let removed: usize = self.segs.iter().map(|s| s.removed).sum();
            let gap: f64 = self.segs.iter().filter_map(|s| s.gap).sum();
            eprintln!(
                "DIV: done: {} segments ({} divergence restarts), poses kept {}, poses removed {} (after the last healthy frames), poses dropped by VIASN restarts after the first segment {}, total gap {} s",
                self.segs.len(),
                self.restarts,
                kept,
                removed,
                self.dropped,
                g6(gap)
            );
        }
        if let Some(tc) = self.trk {
            let kept: usize = self.segs.iter().map(|s| s.kept).sum();
            let removed: usize = self.segs.iter().map(|s| s.removed).sum();
            let gap: f64 = self.segs.iter().filter_map(|s| s.gap).sum::<f64>() + 0.0;
            // (both rules on: the split by rule)
            let split = if tc.share_on() && tc.pts_on() {
                format!(
                    " (TRKLOST: {} and {}, TRKPTS: {} and {})",
                    self.trk_sn - self.pts_sn,
                    self.trk_lost - self.pts_lost,
                    self.pts_sn,
                    self.pts_lost
                )
            } else {
                String::new()
            };
            eprintln!(
                "{}: done: {} declarations: starts not held {}, losses mid-run {}{}; {} segments ({} restarts after a divergence or a loss), poses kept {}, poses removed {}, total gap {} s",
                tc.tag(),
                self.trk_sn + self.trk_lost,
                self.trk_sn,
                self.trk_lost,
                split,
                self.segs.len(),
                self.restarts,
                kept,
                removed,
                g6(gap)
            );
        }
    }

    /// the text of the segment file
    pub fn seg_file(&self) -> String {
        let mut o = String::new();
        o += "# segments of the trajectory (srif: DIVV restarts after a divergence, TRKLOST restarts after a loss of\n";
        o += "#   tracking, STARTWARN). Columns:\n";
        o += "#   seg first_frame first_t last_frame last_t yaw_deg tx ty tz tilt_deg kept removed viasn end div_frame div_speed gap_s\n";
        o += "# seg: index; first/last: the segment's first and last kept pose (last: the last healthy frame h, or the end);\n";
        o += "# yaw_deg, tx ty tz: the rotation about the vertical and the translation from the segment's own world into the\n";
        o += "#   trajectory's frame; its first pose is put at the position of the previous segment's last pose (the motion in\n";
        o += "#   the gap is unknown) and its heading follows the gyroscope over the gap; tilt_deg: the tilt the two attitudes\n";
        o += "#   disagreed by at the splice; kept, removed: poses kept, poses removed after h; viasn: restarts of its start\n";
        o += "#   in it (VIASN, and TRKLOST starts not held);\n";
        o += "# end: div (divergence at div_frame with speed div_speed, nan: non-finite state), lost (TRKLOST: tracking lost\n";
        o += "#   at div_frame; div_speed holds the window's median share of rejected tracks, not a speed), end (end of\n";
        o += "#   data), stop (the |p| > 1e5 stop); gap_s: seconds from the last pose to the next segment's first pose;\n";
        o += "#   '-': none\n";
        // (TRKPTS on) one more column at the end of every segment line: the rule of an end 'lost'
        let pts_on = self.trk.map_or(false, |tc| tc.pts_on());
        if pts_on {
            o += "# lost_by (TRKPTS on: a 14th column after gap_s): the rule that declared an end 'lost': share (TRKLOST),\n";
            o += "#   points (TRKPTS: div_speed then holds the window's largest count of well-tracked points at a finite\n";
            o += "#   distance, n_fin, not a speed); '-' for the other ends\n";
        }
        let n = self.start_rebase + self.start_sn;
        // the restarts of the start by the tracking-lost rules (without TRKPTS: as before it, "TRKLOST n")
        let trk_txt = if pts_on { self.start_trk_text(", ", " ") } else { format!(", TRKLOST {}", self.start_trk) };
        match self.segs[0].first {
            Some((fi, t)) => {
                o += &format!(
                    "# start: frame {} t {} {} s after the run's first frame (frame {}), {} restarts before it (VIAT {}, VIASN {}{})\n",
                    fi,
                    g(t, 12),
                    g6(t - self.run_first.1),
                    self.run_first.0,
                    n,
                    self.start_rebase,
                    self.start_sn - self.start_trk,
                    trk_txt
                )
            }
            None => o += &format!("# start: no pose written, {} restarts (VIAT {}, VIASN {}{})\n", n, self.start_rebase, self.start_sn - self.start_trk, trk_txt),
        }
        let opt = |x: Option<(usize, f64)>| x.map_or("- -".to_string(), |(f, t)| format!("{} {}", f, g(t, 12)));
        for (k, s) in self.segs.iter().enumerate() {
            let (end, df, dv) = match s.end {
                End::Div { i, v, finite, .. } => ("div", i.to_string(), if finite { g6(v) } else { "nan".to_string() }),
                End::Lost { i, val, .. } => ("lost", i.to_string(), g6(val)),
                End::Data | End::Running => ("end", "-".to_string(), "-".to_string()),
                End::Stop(i) => ("stop", i.to_string(), "-".to_string()),
            };
            let by = match (pts_on, s.end) {
                (false, _) => String::new(),
                (true, End::Lost { rule, .. }) => format!(" {}", rule.word()),
                (true, _) => " -".to_string(),
            };
            o += &format!(
                "{} {} {} {} {} {} {} {} {} {} {} {} {}{}\n",
                k,
                opt(s.first),
                opt(s.last),
                g6(s.xf.psi.to_degrees()),
                row(s.xf.tau.as_slice(), 9),
                s.tilt.map_or("-".to_string(), |a| g6(a.to_degrees())),
                s.kept,
                s.removed,
                s.sn,
                end,
                df,
                dv,
                s.gap.map_or("-".to_string(), |x| g6(x)),
                by
            );
        }
        o
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    fn close(a: Real, b: Real, tol: Real) -> bool {
        (a - b).abs() <= tol
    }

    #[test]
    fn restart_choose_h() {
        // 8 Hz (exact times), frames 100 .. 199 (t = frame / 8); speed 1 until frame 160, then rising by 0.25 a frame
        let recs: Vec<(usize, f64, Real)> = (100..200).map(|f| (f, f as f64 / 8.0, if f < 160 { 1.0 } else { 1.0 + 0.25 * (f - 159) as Real })).collect();
        let first = (100, 12.5);
        let t_i = 25.0;
        // last frame at <= 3 m/s: frame 167 (t 20.875); 5 s earlier: t 15.875, frame 127
        let (k, why) = choose_h(&recs, first, t_i, 3.0, 5.0, 60.0).unwrap();
        assert_eq!(recs[k].0, 127);
        assert_eq!(why, HWhy::Back { j: 67 });
        // moved back too far (9 s: t 11.875): the segment's first pose
        let (k, why) = choose_h(&recs, first, t_i, 3.0, 9.0, 60.0).unwrap();
        assert_eq!(recs[k].0, 100);
        assert_eq!(why, HWhy::First { j: Some(67) });
        // never more than DIVHOLD before i: t >= 25 - 6 = 19 -> frame 152
        let (k, why) = choose_h(&recs, first, t_i, 3.0, 5.0, 6.0).unwrap();
        assert_eq!(recs[k].0, 152);
        assert_eq!(why, HWhy::Hold);
        // no frame at most DIVOK: the first pose
        let (k, why) = choose_h(&recs, first, t_i, 0.5, 5.0, 60.0).unwrap();
        assert_eq!(recs[k].0, 100);
        assert_eq!(why, HWhy::First { j: None });
        // the first pose no longer held (written): the rule would go before the records -> DIVHOLD
        let (k, why) = choose_h(&recs[50..], first, t_i, 0.5, 5.0, 6.0).unwrap();
        assert_eq!(recs[50 + k].0, 152);
        assert_eq!(why, HWhy::Hold);
        assert!(choose_h(&[], first, t_i, 3.0, 5.0, 60.0).is_none());
    }

    fn trk_cfg() -> TrkCfg {
        TrkCfg { share: 0.6, min: 20.0, win: 5.0, pts: 0.0, pts_win: 3.0, pts_ok: 0.0, pts_look: 0.0, start: 5.0, sn: 15.0, back: 1.0, k: 50 }
    }

    #[test]
    fn restart_trk_q() {
        // [n, med, share] for all, the corner tracks, the old points
        let nan = f64::NAN;
        // enough corner tracks: their share
        assert_eq!(trk_q(&[100.0, 1.0, 0.2, 30.0, 2.0, 0.8, 0.0, nan, nan], 20.0), 0.8);
        // too few corner tracks, enough of all: the share of all
        assert_eq!(trk_q(&[100.0, 1.0, 0.2, 19.0, 2.0, 0.8, 0.0, nan, nan], 20.0), 0.2);
        // nothing to judge: 1
        assert_eq!(trk_q(&[10.0, 1.0, 0.2, 5.0, 2.0, 0.8, 0.0, nan, nan], 20.0), 1.0);
        assert_eq!(trk_q(&[0.0, nan, nan, 0.0, nan, nan, 0.0, nan, nan], 20.0), 1.0);
        // TRKMIN 0 is taken as 1 (an empty class has no share)
        assert_eq!(trk_q(&[0.0, nan, nan, 0.0, nan, nan, 0.0, nan, nan], 0.0), 1.0);
    }

    #[test]
    fn restart_trk_window() {
        let c = trk_cfg();
        // 10 Hz from frame 20 (t 2.0, the filter's start); q 0.9 throughout (lost from the start)
        let fr: Vec<(usize, f64, f64)> = (20..200).map(|f| (f, f as f64 / 10.0, 0.9)).collect();
        let t_on = 2.0;
        // the earliest declaration: TRKSTART + TRKWIN after the start, frame 120; not at 119
        let first = (20..200).find(|&k| trk_test(&fr[..k - 20 + 1], t_on, &c).is_some()).unwrap();
        assert_eq!(first, 120);
        let d = trk_test(&fr[..101], t_on, &c).unwrap();
        // the window: frames 71 ..= 120 (t > 12 - 5), 50 frames
        assert_eq!(d, TrkDecl { rule: TrkRule::Share, val: 0.9, w0: (71, 7.1), n: 50, low0: (71, 7.1) });
        // case a at frame 120 (10 s after the start), and up to 15 s; case b after
        assert!(trk_start_not_held(12.0, t_on, c.sn));
        assert!(trk_start_not_held(17.0, t_on, c.sn));
        assert!(!trk_start_not_held(17.1, t_on, c.sn));
        // the median, not the mean: 26 frames of 0.1 and 24 of 1 in the window: median 0.1, no loss; 25 and 25: the
        // mean of the two middle values 0.55, below 0.6; 24 and 26: 1
        let mk = |n_low: usize| -> Vec<(usize, f64, f64)> { (71..=120).enumerate().map(|(j, f)| (f, f as f64 / 10.0, if j < n_low { 0.1 } else { 1.0 })).collect() };
        assert!(trk_test(&mk(26), t_on, &c).is_none());
        assert!(trk_test(&mk(25), t_on, &c).is_none());
        assert_eq!(trk_test(&mk(24), t_on, &c).unwrap().val, 1.0);
        // exactly the share: not more than it
        let eq: Vec<(usize, f64, f64)> = (71..=120).map(|f| (f, f as f64 / 10.0, 0.6)).collect();
        assert!(trk_test(&eq, t_on, &c).is_none());
        // frames missing: the window's frames must span 80 % of TRKWIN (4 s); frames 71 ..= 80 missing: span from
        // 8.1 to 12.0 = 3.9 s
        let gap: Vec<(usize, f64, f64)> = fr[..101].iter().filter(|r| r.0 <= 70 || r.0 > 80).copied().collect();
        assert!(trk_test(&gap, t_on, &c).is_none());
        let gap: Vec<(usize, f64, f64)> = fr[..101].iter().filter(|r| r.0 <= 70 || r.0 > 79).copied().collect();
        assert_eq!(trk_test(&gap, t_on, &c).unwrap().w0.0, 80);
        // healthy frames (q 0.3) before a loss mid-run at frame 150: the median passes 0.6 when more than half of
        // the window is lost (frame 175: frames 126 ..= 175, 26 of them lost)
        let mid: Vec<(usize, f64, f64)> = (20..300).map(|f| (f, f as f64 / 10.0, if f < 150 { 0.3 } else { 0.9 })).collect();
        let at = (20..300).find(|&k| trk_test(&mid[..k - 20 + 1], t_on, &c).is_some()).unwrap();
        assert_eq!(at, 175);
        let d = trk_test(&mid[..at - 20 + 1], t_on, &c).unwrap();
        assert_eq!(d.w0.0, 126);
        assert!(!trk_start_not_held(17.5, t_on, c.sn));
    }

    #[test]
    fn restart_trk_pts_window() {
        let c = TrkCfg { share: 0.0, pts: 10.0, ..trk_cfg() };
        assert!(!c.share_on() && c.pts_on() && c.tag() == "TRKPTS");
        // 10 Hz from frame 20 (t 2.0, the filter's start); n_fin 3 throughout (lost from the start)
        let t_on = 2.0;
        let fr: Vec<(usize, f64, f64)> = (20..200).map(|f| (f, f as f64 / 10.0, 3.0)).collect();
        let upto = |v: &[(usize, f64, f64)], f: usize| -> Vec<(usize, f64, f64)> { v.iter().filter(|r| r.0 <= f).copied().collect() };
        // the earliest declaration: TRKSTART + TRKPTSWIN after the start, frame 100; not at 99
        let first = (20..200).find(|&k| trk_pts_test(&upto(&fr, k), t_on, &c).is_some()).unwrap();
        assert_eq!(first, 100);
        // the window: frames 71 ..= 100 (t > 10 - 3), 30 frames; the value its largest n_fin
        assert_eq!(trk_pts_test(&upto(&fr, 100), t_on, &c).unwrap(), TrkDecl { rule: TrkRule::Pts, val: 3.0, w0: (71, 7.1), n: 30, low0: (71, 7.1) });
        // every frame of the window must be below the count: one frame at it (10, not below) holds the declaration
        // back until it has left the window (frame 120: frames 91 ..= 120); one frame below it (9) does not
        let one = |v: f64| -> Vec<(usize, f64, f64)> { fr.iter().map(|r| (r.0, r.1, if r.0 == 90 { v } else { r.2 })).collect() };
        let at = (20..200).find(|&k| trk_pts_test(&upto(&one(10.0), k), t_on, &c).is_some()).unwrap();
        assert_eq!(at, 120);
        assert_eq!(trk_pts_test(&upto(&one(10.0), 120), t_on, &c).unwrap().w0.0, 91);
        let d = trk_pts_test(&upto(&one(9.0), 100), t_on, &c).unwrap();
        assert_eq!((d.val, d.w0.0), (9.0, 71));
        // frames missing: the window's frames must span 80 % of TRKPTSWIN (2.4 s); frames 71 ..= 76 missing: span
        // from 7.7 to 10.0 = 2.3 s; frames 71 ..= 75 missing: 2.4 s, the window from frame 76
        let gap: Vec<(usize, f64, f64)> = upto(&fr, 100).into_iter().filter(|r| r.0 <= 70 || r.0 > 76).collect();
        assert!(trk_pts_test(&gap, t_on, &c).is_none());
        let gap: Vec<(usize, f64, f64)> = upto(&fr, 100).into_iter().filter(|r| r.0 <= 70 || r.0 > 75).collect();
        assert_eq!(trk_pts_test(&gap, t_on, &c).unwrap().w0.0, 76);
        // healthy frames (n_fin 50) before a loss mid-run at frame 150 (n_fin 2): declared when the whole window is
        // lost, frame 179 (frames 150 ..= 179), not at 178; h 1 s before the window's first frame (frame 140)
        let mid: Vec<(usize, f64, f64)> = (20..300).map(|f| (f, f as f64 / 10.0, if f < 150 { 50.0 } else { 2.0 })).collect();
        let at = (20..300).find(|&k| trk_pts_test(&upto(&mid, k), t_on, &c).is_some()).unwrap();
        assert_eq!(at, 179);
        let d = trk_pts_test(&upto(&mid, at), t_on, &c).unwrap();
        assert_eq!((d.w0.0, d.n, d.val), (150, 30, 2.0));
        assert!(!trk_start_not_held(17.9, t_on, c.sn));
        let recs: Vec<(usize, f64)> = mid.iter().filter(|r| r.0 >= 100 && r.0 < at).map(|r| (r.0, r.1)).collect();
        let (k, at_first) = trk_choose_h(&recs, (100, 10.0), d.w0.1, c.back).unwrap();
        assert_eq!((recs[k].0, at_first), (140, false));
        // the share rule is not affected by the counts, nor the points rule by the shares: the share rule off gives
        // nothing on lost shares, the points rule nothing on healthy counts
        let lost_q: Vec<(usize, f64, f64)> = (20..=120).map(|f| (f, f as f64 / 10.0, 0.9)).collect();
        assert!(trk_test(&lost_q, t_on, &trk_cfg()).is_some());
        let healthy: Vec<(usize, f64, f64)> = (20..=120).map(|f| (f, f as f64 / 10.0, 50.0)).collect();
        assert!(trk_pts_test(&healthy, t_on, &c).is_none());
        // the hold time covers the longer window of the rules that are on, the step back and one second
        assert_eq!(trk_cfg().hold(), 7.0);
        assert_eq!(c.hold(), 5.0);
        assert_eq!(TrkCfg { pts: 10.0, ..trk_cfg() }.hold(), 7.0);
        assert_eq!(TrkCfg { pts: 10.0, pts_win: 8.0, ..trk_cfg() }.hold(), 10.0);
        assert_eq!(TrkCfg { pts: 10.0, ..trk_cfg() }.tag(), "TRKLOST+TRKPTS");
        assert_eq!(trk_cfg().tag(), "TRKLOST");
    }

    #[test]
    fn restart_trk_pts_look_back() {
        // 10 Hz, frames 600 ..= 769 (t = frame / 10), the filter's start at frame 600 (t 60); n_fin 50, then a fall with
        // a few frames at or above the declaration's level (10) but below the look-back's (30), declared at frame 769
        // with the window from frame 740
        let n = |f: usize| -> f64 {
            match f {
                705 => 61.0,
                706 => 27.0,
                707 => 21.0,
                708 => 28.0,
                709 => 41.0,
                710 => 44.0,
                711 => 42.0,
                712 => 38.0,
                713 => 26.0,
                714 => 9.0,
                715 => 10.0,
                716..=733 => 5.0,
                734 => 11.0,
                735 => 10.0,
                736 => 9.0,
                737 => 12.0,
                738 | 739 => 15.0,
                740.. => 4.0,
                _ => 50.0,
            }
        };
        let fr: Vec<(usize, f64, f64)> = (600..=769).map(|f| (f, f as f64 / 10.0, n(f))).collect();
        let c = TrkCfg { share: 0.0, pts: 10.0, pts_ok: 30.0, pts_look: 10.0, ..trk_cfg() };
        let d = trk_pts_test(&fr, 60.0, &c).unwrap();
        assert_eq!((d.w0.0, d.low0.0), (740, 740));
        // back over the frames below 30: the low stretch begins at frame 713 (frame 712: 38); h 1 s before it
        let l = trk_pts_low_start(&fr, d.w0, 60.0, c.pts_ok, c.pts_look);
        assert_eq!(l, (713, 71.3));
        let recs: Vec<(usize, f64)> = fr.iter().map(|r| (r.0, r.1)).collect();
        let (k, at_first) = trk_choose_h(&recs, (600, 60.0), l.1, c.back).unwrap();
        assert_eq!((recs[k].0, at_first), (703, false));
        // capped by TRKPTSLOOK: 2 s before frame 740, frame 720
        assert_eq!(trk_pts_low_start(&fr, d.w0, 60.0, 30.0, 2.0).0, 720);
        // capped by the filter's start in the segment (t 72.5, frame 725)
        assert_eq!(trk_pts_low_start(&fr, d.w0, 72.5, 30.0, 10.0).0, 725);
        // L = w0: the frame before it at or above the level (TRKPTSOK = TRKPTS = 10: frame 739 has 15); no look-back
        // (TRKPTSLOOK 0); w0 not among the frames
        assert_eq!(trk_pts_low_start(&fr, d.w0, 60.0, 10.0, 10.0), (740, 74.0));
        assert_eq!(trk_pts_low_start(&fr, d.w0, 60.0, 30.0, 0.0), (740, 74.0));
        assert_eq!(trk_pts_low_start(&fr[150..], (700, 70.0), 60.0, 30.0, 10.0), (700, 70.0));
        // the frames kept and the lines held cover the window, the look-back, the step back
        assert_eq!(c.pts_keep(), 14.0);
        assert_eq!(c.hold(), 15.0);
        assert_eq!(TrkCfg { pts: 10.0, pts_look: 10.0, ..trk_cfg() }.hold(), 15.0);
    }

    #[test]
    fn restart_trk_choose_h() {
        // held poses of a segment: frames 100 ..= 199 at 10 Hz; its first pose frame 100 (t 10)
        let recs: Vec<(usize, f64)> = (100..200).map(|f| (f, f as f64 / 10.0)).collect();
        let first = (100, 10.0);
        // the window's first frame 150 (t 15): h 1 s before it, frame 140
        assert_eq!(trk_choose_h(&recs, first, 15.0, 1.0), Some((40, false)));
        // the step back before the segment's first pose: that pose
        assert_eq!(trk_choose_h(&recs, first, 10.5, 1.0), Some((0, true)));
        // no step back: the window's first frame itself
        assert_eq!(trk_choose_h(&recs, first, 15.0, 0.0), Some((50, false)));
        // the first pose no longer held and the target before the poses held: the oldest pose held
        assert_eq!(trk_choose_h(&recs[30..], first, 12.0, 1.0), Some((0, true)));
        assert!(trk_choose_h(&[], first, 15.0, 1.0).is_none());
    }

    #[test]
    fn restart_yaw_splice() {
        // a pose in a gravity-aligned world, and the same pose in a world turned by 0.7 rad about z and shifted
        let r = exp_r(&V3::new(0.1, -0.2, 1.3));
        let x = Nav { p: V3::new(1.0, 2.0, 3.0), v: V3::new(0.5, -0.3, 0.1), ba: V3::new(0.01, 0.0, 0.0), bg: V3::new(0.0, 0.001, 0.0), r };
        let a = Yaw::new(0.7, V3::new(-4.0, 5.0, 0.5));
        let xa = a.apply(&x);
        // (single precision: a few roundings of values of order 1 (angles, rotation entries, speeds; measured up to
        // 9e-8) and of positions up to about 10 (ulp 1e-6); about 8 epsilon of each scale)
        let (e1, ep) = (crate::prec!(1e-12, 1e-6), crate::prec!(1e-12, 1e-5));
        let e9 = crate::prec!(1e-9, 1e-6);
        assert!(close(xa.v.norm(), x.v.norm(), e1) && xa.bg == x.bg && xa.ba == x.ba);
        assert!(close(xa.p.z, x.p.z + 0.5, ep));
        // the yaw between the two attitudes is found back, with no tilt left
        let (psi, rest) = best_yaw(&xa.r, &x.r);
        assert!(close(psi, 0.7, e1) && rest < e9, "{} {}", psi, rest);
        // a splice onto an anchor: first pose at the anchor's position, attitude at the anchor's heading
        let anchor = Nav { p: V3::new(10.0, -3.0, 1.0), ..Nav::default() };
        let (xf, tilt) = splice(&anchor, &xa.r, &x);
        let y = xf.apply(&x);
        assert!((y.p - anchor.p).norm() < ep && (y.r - xa.r).norm() < e1 && tilt < e9);
        // a tilt of 2 deg in the reference: the yaw is still found, the tilt is reported
        let tilt_r = exp_r(&V3::new(2f64.to_radians() as Real, 0.0, 0.0)) * xa.r;
        let (psi, rest) = best_yaw(&tilt_r, &x.r);
        assert!(close(psi, 0.7, 2e-3) && close(rest.to_degrees(), 2.0, 0.05), "{} {}", psi, rest.to_degrees());
        // composition: b after a equals applying a then b
        let b = Yaw::new(-0.3, V3::new(1.0, 1.0, -2.0));
        let (c, ab) = (b.compose(&a), b.apply(&a.apply(&x)));
        let cx = c.apply(&x);
        assert!((cx.p - ab.p).norm() < ep && (cx.r - ab.r).norm() < e1 && (cx.v - ab.v).norm() < e1);
        // the identity changes nothing, bit for bit
        let i = Yaw::identity().apply(&x);
        assert!(i.p == x.p && i.r == x.r && i.v == x.v);
    }

    #[test]
    fn restart_gyro_propagation() {
        // frames every 0.1 s, 10 samples each at 100 Hz; a constant body rate plus a gyro bias
        let rate = V3::new(0.2, -0.1, 0.5);
        let bg = V3::new(0.01, 0.02, -0.03);
        let imu: Vec<Vec<Imu>> = (0..30).map(|_| (0..10).map(|_| Imu { a: V3::zeros(), w: rate + bg, dt: 0.01 }).collect()).collect();
        let r0 = exp_r(&V3::new(0.3, 0.1, -1.0));
        // from frame 5 to frame 25: 2 s
        let r = propagate_att(&r0, &bg, None, &imu, 5, 25);
        let want = r0 * exp_r(&(rate * 2.0));
        // (single precision: the 200 products of the propagation each round the attitude by about an epsilon and the
        // errors add up (no re-orthonormalization; measured 8.6e-6, the matrix 1.7e-5 from orthogonal); bound:
        // 200 steps x 2 epsilon)
        assert!((r - want).norm() < crate::prec!(1e-9, 5e-5), "{}", (r - want).norm());
        // nothing between a frame and itself
        assert!((propagate_att(&r0, &bg, None, &imu, 7, 7) - r0).norm() == 0.0);
        // the Earth's rate: a gyroscope that reads only it (plus the bias) leaves the attitude in place
        let earth = V3::new(3e-5, 0.0, 6e-5);
        let imu_e: Vec<Vec<Imu>> = (0..30).map(|_| (0..10).map(|_| Imu { a: V3::zeros(), w: r0.transpose() * earth + bg, dt: 0.01 }).collect()).collect();
        let re = propagate_att(&r0, &bg, Some(&earth), &imu_e, 0, 29);
        assert!((re - r0).norm() < 1e-12);
    }
}
