//! The viewer's hook. Off by default: nothing here runs unless VIZREC is set, and the estimate never depends on it.
//!   VIZREC=<file>   the record of the run for the viewer (the program `srif-viz`, ../../viz): per frame the window's
//!                   poses, the camera extrinsics, the keyrigs, the observations of the newest frame as pixels with
//!                   their kind, and every point of the estimator with the standard deviation of its inverse distance;
//!                   restarts and the segment table as they happen; the place rigs with their key pixels when they
//!                   are made, and every tie point (a feature of the newest frame found in a place rig) with its
//!                   pixels in the rig. The format is `srif_viz::format`. The file can
//!                   be read while it grows.
//!   VIZPTS=<n>      the points only in every nth frame (default 1: every frame)
//!   VIZMARG=<n>     in every nth frame (default 5; 0: never) the standard deviation of every active point's inverse
//!                   distance with the frames FREE (the marginal one; `Pt::sr`, published with every point, is the
//!                   one with the frames fixed). It is sr_m^2 = Minv[2,2] + z' H^-1 z, the formula of MATMARG
//!                   (optimize.rs), from the last linearization of the frame's last solve: H the system of the
//!                   frames, z = U Minv e_3 put on the columns of that system. The frame loop copies H and the
//!                   solve's buffers (a few megabytes); a second thread of this file inverts H and writes the
//!                   values as a message of their own, some frames later. When that thread is still busy with an
//!                   earlier frame the copy is dropped (the next due frame brings another).
//!   VIZRES=0        no residuals of the kept observations (default 1: the residual each kept observation ends the
//!                   frame with, one evaluation of the observation model per observation in the frame loop)
//!   VIZNAME=<text>  the name the viewer shows (default "live"); the record holds no path
//!   VIZCAMS=<name,...>  the cameras' names in the page (default: by the rig)
//!   VIZROT=<deg>    how far the viewer turns the images clockwise to show them upright (default: 90 for the cameras
//!                   of the Project Aria model, which store their images turned, else 0)
//!
//! What the frame loop does: it copies (`gate`, in the newest-frame gate: the observations it removes; `tie` and
//! `rig`, where a tie point and a place rig are made; `marg_sys` and `marg_points` in the solve, when the marginal
//! is due; `frame_begin`, after the solve and before the slide; `frame_end`, after the frame's trajectory line). The copies go to a thread of this file through a bounded queue with a send that does
//! not wait: when the queue is full (a slow disk) the frame's message is dropped and counted, and the next one
//! carries the flag "messages were dropped before this one". The thread projects the observations to pixels (as the
//! observation log's thread does), builds the message, compresses and writes it.
//!
//! Nothing here writes a field of the estimator: every function takes `&Brk`.
use crate::brk::Brk;
use crate::cam::{Camera, Kb};
use crate::config::env_str;
use crate::nav::Nav;
use crate::points::{Pt, Win};
use std::collections::BTreeSet;
use crate::restart::{End, Traj};
use crate::mat::{M3, V2, V3};
use crate::Real;
use srif_viz::format as vf;
use std::sync::mpsc::{Receiver, SyncSender, TrySendError};
use std::sync::{Mutex, OnceLock};

static ON: OnceLock<bool> = OnceLock::new();
static HOOK: Mutex<Option<Hook>> = Mutex::new(None);

/// messages waiting for the thread at most
const QUEUE: usize = 32;
/// how long the end of the run waits for the thread
const DONE_WAIT: std::time::Duration = std::time::Duration::from_secs(10);

/// is the record on (opened at the first call)
pub fn on() -> bool {
    *ON.get_or_init(|| match env_str("VIZREC") {
        Some(p) => {
            let ok = match std::fs::File::create(&p) {
                Ok(f) => {
                    let (tx, rx) = std::sync::mpsc::sync_channel::<Msg>(QUEUE);
                    let (back_tx, back) = std::sync::mpsc::channel::<Box<Raw>>();
                    // (the marginal: copies to its thread, at most one waiting; the copies come back to be used again)
                    let (mtx, mrx) = std::sync::mpsc::sync_channel::<Box<RawMarg>>(1);
                    let (mback_tx, mback) = std::sync::mpsc::channel::<Box<RawMarg>>();
                    let (tx2, mback2) = (tx.clone(), mback_tx.clone());
                    let _ = std::thread::Builder::new().name("viz-marg".into()).spawn(move || marg_thread(mrx, mback2, tx2));
                    let thr = std::thread::Builder::new().name("viz".into()).spawn(move || writer(rx, back_tx, f, mtx, mback_tx)).ok();
                    let marg_every = env_str("VIZMARG").and_then(|v| v.trim().parse::<usize>().ok()).unwrap_or(5);
                    let every = env_str("VIZPTS").and_then(|v| v.trim().parse::<usize>().ok()).unwrap_or(1).max(1);
                    let res = env_str("VIZRES").map_or(true, |v| v.trim() != "0");
                    let ok = thr.is_some();
                    *HOOK.lock().unwrap() = Some(Hook { tx, back, thr, pend: None, late: Default::default(), gated: Vec::new(), ties: Vec::new(), marg: None, mback, marg_every, models: false, gap: false, dropped: 0, sent: 0, gate0: 0, every, res });
                    ok
                }
                Err(_) => false,
            };
            eprintln!("VIZREC: record for the viewer {} ({}){}", p, if ok { "open" } else { "NOT opened" }, if ok { "; view it with: srif-viz serve <this file> --vrs <recording> (or --png <folder with cam<k>/data>)" } else { "" });
            ok
        }
        None => false,
    })
}

struct Hook {
    tx: SyncSender<Msg>,
    /// the messages the thread is done with: their vectors are used again
    back: Receiver<Box<Raw>>,
    thr: Option<std::thread::JoinHandle<(u64, u64)>>,
    /// the frame taken by `frame_begin`, until `frame_end`
    pend: Option<Box<Raw>>,
    /// notices (restarts, segment tables) that found the queue full: sent before anything else
    late: std::collections::VecDeque<Msg>,
    /// the observations the newest-frame gate removed in the frame being made (`gate`), until `frame_begin`
    gated: Vec<RawOb>,
    /// the tie points made in the frame being made (`tie`), until `frame_begin`
    ties: Vec<RawTie>,
    /// (VIZMARG) the copy for the marginal of the frame being made (`marg_sys`, `marg_points`), until `frame_begin`;
    /// the copies the thread is done with; every how many frames (0: never)
    marg: Option<Box<RawMarg>>,
    mback: Receiver<Box<RawMarg>>,
    marg_every: usize,
    /// the camera models have been sent for this start
    models: bool,
    gap: bool,
    dropped: u32,
    sent: u32,
    /// the estimator's count of gated observations at the last frame
    gate0: i64,
    every: usize,
    /// (VIZRES) the residuals of the kept observations are evaluated
    res: bool,
}

/// what the thread needs to turn an observation into a pixel
struct Models {
    kb: [Kb; 2],
    kbf: Vec<Kb>,
    cam: Camera,
    n_cam: usize,
}

#[derive(Clone, Copy)]
struct RawFr {
    id: i32,
    flags: u32,
    t: f64,
    x: Nav,
}
#[derive(Clone, Copy)]
struct RawRig {
    slot: i32,
    frame: i32,
    flags: u32,
    npts: u32,
    p: V3,
    r: M3,
}
#[derive(Clone, Copy)]
struct RawOb {
    id: i32,
    cam: u8,
    kind: u8,
    state: u8,
    flags: u8,
    /// as measured (ideal coordinates), and the prediction minus it (not a number: none)
    z: V2,
    r: V2,
}
#[derive(Clone, Copy)]
struct RawPt {
    id: i32,
    kind: u8,
    flags: u8,
    nobs: u16,
    host: i32,
    born: i32,
    ca: V3,
    dir: V3,
    rho: Real,
    sr: Real,
}

/// a tie point: its identifier, the place rig's frame, its pixel(s) in the rig as ideal coordinates
#[derive(Clone, Copy)]
struct RawTie {
    id: i32,
    rig_frame: i32,
    cam: u8,
    cam2: u8,
    z: V2,
    z2: V2,
    file_id: i32,
}
/// a place rig as it is made: its pose and its key pixels (identifier, camera, ideal coordinates)
struct RawPlace {
    slot: i32,
    frame: i32,
    p: V3,
    r: M3,
    px: Vec<(i32, u8, V2)>,
}

/// What the marginal needs of a solve (optimize.rs MATMARG; the layout of linearize.rs): the system of the frames
/// (n x n, column major) and, per active point in the order of the solve, its identifier, the third column of its
/// Minv, its prior rows and local columns with their places, and its U.
#[derive(Default)]
struct RawMarg {
    frame: i32,
    ok: bool,
    n: usize,
    h: Vec<Real>,
    ids: Vec<i32>,
    mc: Vec<[Real; 3]>,
    m: Vec<usize>,
    zo: Vec<usize>,
    nl: Vec<usize>,
    uo: Vec<usize>,
    go: Vec<usize>,
    /// groups of local columns: first column in the point's own order, in the full system, count
    grp: Vec<[usize; 3]>,
    kc: usize,
    rmap: Vec<usize>,
    ct: Vec<Real>,
    u: Vec<Real>,
}

/// one frame as the frame loop copies it
#[derive(Default)]
struct Raw {
    frame: u32,
    t: f64,
    seg: u32,
    solved: bool,
    /// the filter started at this frame and the trajectory takes the start-up window's frames too (no VIAT)
    fill: bool,
    nobs: u32,
    npts: u32,
    ngate: u32,
    img: [i64; crate::MAXCAM],
    n_cam: usize,
    fr: Vec<RawFr>,
    cams: Vec<(M3, V3)>,
    rigs: Vec<RawRig>,
    obs: Vec<RawOb>,
    pts: Vec<RawPt>,
    has_pts: bool,
    ties: Vec<RawTie>,
    marg: Option<Box<RawMarg>>,
    timing: [f32; 3],
    xf: (f64, [f64; 3]),
    dropped: u32,
}

enum Msg {
    Models(Box<Models>),
    Frame(Box<Raw>, bool),
    Place(Box<RawPlace>),
    Marg(u32, Vec<(i32, f32)>),
    Restart(u32, &'static str, Vec<vf::Seg>),
    Segs(u32, Vec<vf::Seg>),
    End(u32),
}

/// the kind of a point, from its identifier. The order keeps the look-ups few: the matcher's table is asked only
/// when the matcher is on, and the points of the front end (most of them) have the identifiers from `id0` up, above
/// every identifier of a tracks file or of the feature tracker (livesift.rs), so the place rigs' table is asked for
/// the others only.
fn kind_of(e: &Brk, id: i32) -> u8 {
    if e.mr.is_pt(id) {
        vf::kind::MATCH
    } else if id >= e.ph.id0 {
        vf::kind::PHOTO
    } else if e.place.is_pt(id) {
        vf::kind::TIE
    } else {
        vf::kind::CORNER
    }
}

/// the camera centre and the chart of a point in the world now: its position is `ca + rw (u, v, 1) / rho`
/// (the same cases as `photo::ph_world`)
fn anchor(w: &Win, p: &Pt) -> (V3, M3) {
    let xh: Option<&Nav> = if p.hh >= 0 {
        w.hist.rigs.get(p.hh as usize).map(|r| &r.fr.x)
    } else if w.cfg.host && p.hi >= 0 && (p.hi as usize) < w.fr.len() && w.fr[p.hi as usize].id == p.host {
        Some(&w.fr[p.hi as usize].x)
    } else {
        None
    };
    match xh {
        Some(x) => (x.p + x.r * w.tc[p.hcam.min(crate::MAXCAM - 1)], if p.moved || w.cfg.body_chart || p.bc { x.r * p.ra } else { p.ra }),
        None => (p.ca, p.ra),
    }
}

/// the capture time of the frame's images in nanoseconds: from the image's name (<t_ns>.png) when that is a time
/// near the frame's (the camera's own clock can be some milliseconds from the estimator's), else from the stamp
/// (images named by a counter: the viewer finds the file through the recording's list of images)
fn frame_ns(e: &Brk, i: usize, t: f64) -> i64 {
    let stamp = (t * 1e9).round() as i64;
    let named = e.ph.file.get(i).and_then(|f| f.strip_suffix(".png").unwrap_or(f).parse::<i64>().ok());
    named.filter(|n| (n - stamp).abs() < 500_000_000).unwrap_or(stamp)
}

/// the flags of an observation of point `id` (`p`, when the estimator still has it) in the newest frame `hid`;
/// `gone`: the gate removed the observation (only then can its track have been dropped in this frame)
fn ob_flags(e: &Brk, p: Option<&Pt>, id: i32, hid: i32, gone: bool) -> u8 {
    let mut fl = 0;
    if let Some(p) = p {
        if p.born == hid {
            fl |= vf::obs::NEW;
        }
        if !p.adm {
            fl |= vf::obs::PROBATION;
        }
        if p.hh >= 0 {
            fl |= vf::obs::KEYRIG;
        }
        if !p.tri {
            fl |= vf::obs::NO_DEPTH;
        }
    }
    if !e.ph.re_now.is_empty() && e.ph.re_now.contains(&id) {
        fl |= vf::obs::AGAIN;
    }
    if !e.strikes.is_empty() && e.strikes.get(&id).is_some_and(|&s| s > 0) {
        fl |= vf::obs::STRUCK;
    }
    if gone && e.dead.contains(&id) {
        fl |= vf::obs::DEAD;
    }
    fl
}

/// the prediction minus the measurement of an observation, in ideal coordinates (the residual without its weights)
fn plain_res(w: &Win, x: &Nav, o: &crate::points::Ob, p: &Pt) -> Option<V2> {
    let r = w.obs_r(x, &o.no_m(), p, &p.f)?;
    if o.w > 0.0 && r[0].is_finite() && r[1].is_finite() {
        Some(r / o.w)
    } else {
        None
    }
}

/// The newest-frame gate (optimize.rs) has judged the newest frame: `judged` holds, per observation it judged, its
/// index in the frame and whether its own residual passed; `bad` the points it removes with all their observations
/// of this frame, `aux_drop` the single rows it removes. Called before anything is removed; only the removed
/// observations are copied (the kept ones are read in `frame_begin`).
pub fn gate(e: &Brk, judged: &[(u32, bool)], bad: &BTreeSet<i32>, aux_drop: &BTreeSet<(i32, usize)>) {
    let mut g = HOOK.lock().unwrap();
    let Some(hk) = g.as_mut() else { return };
    let w = &e.w;
    let Some(h) = w.fr.back() else { return };
    hk.gated.clear();
    for &(oi, ok) in judged {
        let Some(o) = h.obs.get(oi as usize) else { continue };
        if !(bad.contains(&o.id) || aux_drop.contains(&(o.id, o.cam))) {
            continue;
        }
        let r = e.pt.get(&o.id).and_then(|p| plain_res(w, &h.x, o, p));
        let state = match (ok, r.is_some()) {
            (true, _) => vf::state::WITH_POINT,
            (false, true) => vf::state::GATED,
            (false, false) => vf::state::BEHIND,
        };
        // (the flags are set in `frame_begin`: the strikes are counted after this call)
        hk.gated.push(RawOb { id: o.id, cam: o.cam.min(255) as u8, kind: kind_of(e, o.id), state, flags: 0, z: w.x.z0(h, o), r: r.unwrap_or(V2::repeat(Real::NAN)) });
    }
}

/// (place.rs) A tie point was made in the frame being added: the feature `id` of the new frame is the pixel `z` of
/// camera `cam` of the place rig that was frame `rig_frame` (`second`: its pixel in the rig's other camera, when the
/// point was made from both).
pub fn tie(id: i32, rig_frame: i32, cam: usize, z: V2, second: Option<(usize, V2)>, file_id: i32) {
    let mut g = HOOK.lock().unwrap();
    let Some(hk) = g.as_mut() else { return };
    let (cam2, z2) = second.map_or((255, V2::zeros()), |(c, z)| (c.min(254) as u8, z));
    hk.ties.push(RawTie { id, rig_frame, cam: cam.min(254) as u8, cam2, z, z2, file_id });
}

/// (place.rs) The keyrig `slot` was made a place rig and has taken its key pixels.
pub fn rig(e: &Brk, slot: usize) {
    let mut g = HOOK.lock().unwrap();
    let Some(hk) = g.as_mut() else { return };
    let Some(r) = e.w.hist.rigs.get(slot) else { return };
    let px: Vec<(i32, u8, V2)> = r.px.iter().flat_map(|(id, v)| v.iter().map(|o| (*id, o.cam.min(255) as u8, o.z))).collect();
    // (not a notice: a full queue loses it, the ties still show without the rig's other pixels)
    let _ = hk.tx.try_send(Msg::Place(Box::new(RawPlace { slot: slot as i32, frame: r.fr.id, p: r.fr.x.p, r: r.fr.x.r, px })));
}

/// (optimize.rs `solve`) is the marginal due for the frame being added?
pub fn marg_due(frame: i32) -> bool {
    let g = HOOK.lock().unwrap();
    g.as_ref().is_some_and(|hk| hk.marg_every > 0 && frame >= 0 && frame as usize % hk.marg_every == 0)
}

/// What the marginal cost, for the line at the end of the run: nanoseconds of the copies in the frame loop, values
/// written (messages), nanoseconds of the computation on its thread, the size of the last system.
static MARG_COST: [std::sync::atomic::AtomicU64; 4] = [const { std::sync::atomic::AtomicU64::new(0) }; 4];

fn cost_add(k: usize, t0: std::time::Instant) {
    MARG_COST[k].fetch_add(t0.elapsed().as_nanos() as u64, std::sync::atomic::Ordering::Relaxed);
}

/// (optimize.rs `solve`, after a linearization) the system of the frames, n x n column major. The last one of the
/// frame stays.
pub fn marg_sys(h: &[Real], n: usize) {
    let t0 = std::time::Instant::now();
    let mut g = HOOK.lock().unwrap();
    let Some(hk) = g.as_mut() else { return };
    let mut r = hk.marg.take().or_else(|| hk.mback.try_recv().ok()).unwrap_or_default();
    r.ok = false;
    r.n = n;
    r.h.clear();
    if h.len() == n * n {
        r.h.extend_from_slice(h);
    }
    hk.marg = Some(r);
    cost_add(0, t0);
}

/// (optimize.rs `solve`, at its end) what the last linearization left for the points: their Minv, the layout and U.
/// Sizes that do not fit together (a solve on the device, a layout that is not that of the active set) leave the
/// copy unused.
pub fn marg_points(e: &Brk) {
    let t0 = std::time::Instant::now();
    let mut g = HOOK.lock().unwrap();
    let Some(hk) = g.as_mut() else { return };
    let Some(r) = hk.marg.as_mut() else { return };
    r.ok = false;
    let (lay, buf) = (&e.sv.lay, &e.sv.buf);
    let np = lay.perm.len();
    let fits = r.h.len() == r.n * r.n && lay.n == r.n && lay.m.len() >= np && lay.nl.len() >= np && lay.zo.len() > np && lay.uo.len() > np && lay.go.len() > np && buf.u.len() >= lay.uo[np] && lay.grp.len() >= lay.go[np] && lay.ct.len() >= lay.kc * lay.zo[np] && lay.rmap.len() >= lay.kc;
    if !fits {
        return;
    }
    // the active points in the order of the solve (`Brk::solve_pts`)
    let act: Vec<(i32, &Pt)> = e.pt.iter().filter(|(_, p)| p.act).map(|(id, p)| (*id, p)).collect();
    if act.len() != np || lay.perm.iter().any(|&i| i >= np) {
        return;
    }
    r.ids.clear();
    r.mc.clear();
    for &i in &lay.perm {
        let (id, p) = act[i];
        r.ids.push(id);
        r.mc.push([p.minv[(0, 2)], p.minv[(1, 2)], p.minv[(2, 2)]]);
    }
    let cp = |d: &mut Vec<usize>, s: &[usize]| {
        d.clear();
        d.extend_from_slice(s);
    };
    cp(&mut r.m, &lay.m[..np]);
    cp(&mut r.nl, &lay.nl[..np]);
    cp(&mut r.zo, &lay.zo[..=np]);
    cp(&mut r.uo, &lay.uo[..=np]);
    cp(&mut r.go, &lay.go[..=np]);
    cp(&mut r.rmap, &lay.rmap[..lay.kc]);
    r.grp.clear();
    r.grp.extend(lay.grp[..lay.go[np]].iter().map(|g| [g.lo, g.fo, g.n]));
    r.kc = lay.kc;
    r.ct.clear();
    r.ct.extend_from_slice(&lay.ct[..lay.kc * lay.zo[np]]);
    r.u.clear();
    r.u.extend_from_slice(&buf.u[..lay.uo[np]]);
    r.frame = e.w.fr.back().map_or(-1, |f| f.id);
    r.ok = true;
    cost_add(0, t0);
}

/// The marginal standard deviation of the inverse distance of every point of a copy; None when the copy does not
/// fit together or the system is not positive definite. Every index is checked: this runs on a thread whose fault
/// would end the run.
fn marginal(r: &RawMarg) -> Option<Vec<(i32, f32)>> {
    let n = r.n;
    let np = r.ids.len();
    if !r.ok || n == 0 || r.h.len() != n * n || r.mc.len() != np || r.m.len() != np || r.nl.len() != np || r.zo.len() != np + 1 || r.uo.len() != np + 1 || r.go.len() != np + 1 || r.rmap.len() != r.kc {
        return None;
    }
    // (the lower triangle is the one the estimator's factorization reads)
    let mut h = nalgebra::DMatrix::<f64>::from_fn(n, n, |i, j| f64::from(if i >= j { r.h[j * n + i] } else { r.h[i * n + j] }));
    for a in 0..n {
        h[(a, a)] += 1e-9;
    }
    if h.iter().any(|x| !x.is_finite()) {
        return None;
    }
    let hi = nalgebra::linalg::Cholesky::new(h)?.inverse();
    let mut out = Vec::with_capacity(np);
    let (mut idx, mut val): (Vec<usize>, Vec<f64>) = (Vec::new(), Vec::new());
    let mut zc = vec![0.0f64; r.kc];
    for a in 0..np {
        let (m, nq) = (r.m[a], r.m[a] + r.nl[a]);
        let u = r.u.get(r.uo[a]..r.uo[a + 1])?;
        if u.len() < 3 * nq {
            return None;
        }
        let mc = r.mc[a];
        // the columns of the system through which the frames move the inverse distance: z = U Minv e_3
        let uq = |i: usize| f64::from(u[i]) * f64::from(mc[0]) + f64::from(u[nq + i]) * f64::from(mc[1]) + f64::from(u[2 * nq + i]) * f64::from(mc[2]);
        idx.clear();
        val.clear();
        if m > 0 {
            zc.iter_mut().for_each(|x| *x = 0.0);
            for i in 0..m {
                let ct = r.ct.get(r.kc * (r.zo[a] + i)..r.kc * (r.zo[a] + i + 1))?;
                let ui = uq(i);
                for (z, &c) in zc.iter_mut().zip(ct) {
                    *z += ui * f64::from(c);
                }
            }
            for (k, &z) in zc.iter().enumerate() {
                if z != 0.0 {
                    idx.push(r.rmap[k]);
                    val.push(z);
                }
            }
        }
        for g in r.grp.get(r.go[a]..r.go[a + 1])? {
            for q in 0..g[2] {
                if m + g[0] + q >= nq {
                    return None;
                }
                idx.push(g[1] + q);
                val.push(uq(m + g[0] + q));
            }
        }
        if idx.iter().any(|&c| c >= n) {
            return None;
        }
        // z' H^-1 z over the columns z has, each pair once (H^-1 is symmetric)
        let his = hi.as_slice();
        let mut q = 0.0;
        for (j, &cj) in idx.iter().enumerate() {
            let col = &his[cj * n..(cj + 1) * n];
            let mut t = 0.0;
            for (&ci, &v) in idx[..j].iter().zip(&val[..j]) {
                t += col[ci] * v;
            }
            q += val[j] * (2.0 * t + col[cj] * val[j]);
        }
        let var = f64::from(mc[2]) + q;
        if var.is_finite() {
            out.push((r.ids[a], var.max(0.0).sqrt() as f32));
        }
    }
    Some(out)
}

/// The thread of the marginal: one copy at a time; the values go to the writer as a message, the copy back.
fn marg_thread(rx: Receiver<Box<RawMarg>>, back: std::sync::mpsc::Sender<Box<RawMarg>>, tx: SyncSender<Msg>) {
    for r in rx {
        let t0 = std::time::Instant::now();
        let v = marginal(&r);
        cost_add(2, t0);
        MARG_COST[3].store(r.n as u64, std::sync::atomic::Ordering::Relaxed);
        if v.is_some() {
            MARG_COST[1].fetch_add(1, std::sync::atomic::Ordering::Relaxed);
        }
        let frame = r.frame.max(0) as u32;
        let _ = back.send(r);
        if let Some(v) = v {
            if tx.send(Msg::Marg(frame, v)).is_err() {
                return;
            }
        }
    }
}

/// The newest frame after its solve, before the slide: everything is copied here.
pub fn frame_begin(e: &Brk, i: usize, t: f64) {
    let mut g = HOOK.lock().unwrap();
    let Some(hk) = g.as_mut() else { return };
    let w = &e.w;
    let Some(h) = w.fr.back() else { return };
    let n_cam = if w.tm.n > 0 { w.tm.n.min(crate::MAXCAM) } else { 2 };
    if !hk.models && e.ph.kb_ok {
        // (the full-size models of the cameras 2 ..: as the observation log takes them)
        let kbf: Vec<Kb> = (0..crate::MAXCAM).map(|c| if c < e.ph.kbf.len() && e.ph.kbf[c].fx > 0.0 { e.ph.kbf[c] } else { w.tm.c.get(c).and_then(|ct| ct.kb).unwrap_or_default() }).collect();
        hk.models = hk.tx.try_send(Msg::Models(Box::new(Models { kb: e.ph.kb, kbf, cam: w.cam, n_cam }))).is_ok();
    }
    let mut raw = hk.pend.take().or_else(|| hk.back.try_recv().ok()).unwrap_or_default();
    // (a copy for the marginal that was never sent: it serves again)
    if let (Some(m), true) = (raw.marg.take(), hk.marg.is_none()) {
        hk.marg = Some(m);
    }
    if hk.marg.as_ref().is_some_and(|r| r.ok && r.frame == h.id) {
        raw.marg = hk.marg.take();
    }
    raw.frame = i as u32;
    raw.t = t;
    raw.solved = e.via_state != 0;
    raw.fill = e.via_state == 1 && !(w.cfg.via_t > 0.0);
    raw.nobs = h.obs.len() as u32;
    raw.npts = e.pt.len() as u32;
    // (the estimator's count runs over the whole start: this frame's share)
    let ng = e.st.n_gate;
    raw.ngate = if ng >= hk.gate0 { (ng - hk.gate0) as u32 } else { ng.max(0) as u32 };
    hk.gate0 = ng;
    raw.n_cam = n_cam;
    let t_ns = frame_ns(e, i, t);
    raw.img = [-1; crate::MAXCAM];
    for c in 0..n_cam {
        // (timing.rs: the stamp of the camera's image minus the frame's; an empty table: taken with the frame)
        let dt = match w.tm.c.get(c) {
            Some(ct) if !ct.dt.is_empty() => ct.dt.get(h.id.max(0) as usize).copied().unwrap_or(f64::NAN),
            _ => 0.0,
        };
        if dt.is_finite() {
            raw.img[c] = t_ns + (dt * 1e9).round() as i64;
        }
    }
    raw.fr.clear();
    for f in &w.fr {
        let mut fl = 0;
        if f.kf {
            fl |= vf::frame::KEYFRAME;
        }
        if f.blk {
            fl |= vf::frame::BLOCK;
        }
        if f.id == h.id {
            fl |= vf::frame::NEWEST;
        }
        raw.fr.push(RawFr { id: f.id, flags: fl, t: f.t, x: f.x });
    }
    raw.cams.clear();
    for c in 0..n_cam {
        raw.cams.push((w.rc[c], w.tc[c]));
    }
    raw.rigs.clear();
    for (k, r) in w.hist.rigs.iter().enumerate() {
        if r.alive {
            raw.rigs.push(RawRig { slot: k as i32, frame: r.fr.id, flags: vf::rig::ALIVE | if r.place { vf::rig::PLACE } else { 0 }, npts: r.npts as u32, p: r.fr.x.p, r: r.fr.x.r });
        }
    }
    raw.obs.clear();
    let res = hk.res && raw.solved;
    for ob in &h.obs {
        let p = e.pt.get(&ob.id);
        // (the residual the observation ends the frame with; a point on probation or without depth has none)
        let r = if res { p.filter(|p| p.tri && p.adm).and_then(|p| plain_res(w, &h.x, ob, p)) } else { None };
        // (the pixel that was measured, as the observation log has it)
        raw.obs.push(RawOb { id: ob.id, cam: ob.cam.min(255) as u8, kind: kind_of(e, ob.id), state: vf::state::USED, flags: ob_flags(e, p, ob.id, h.id, false), z: w.x.z0(h, ob), r: r.unwrap_or(V2::repeat(Real::NAN)) });
    }
    raw.ties.clear();
    raw.ties.append(&mut hk.ties);
    // the observations the gate removed in this frame
    for mut o in hk.gated.drain(..) {
        o.flags = ob_flags(e, e.pt.get(&o.id), o.id, h.id, true);
        raw.obs.push(o);
    }
    raw.pts.clear();
    raw.has_pts = (i % hk.every) == 0;
    if raw.has_pts {
        let newest = w.fr.len() - 1;
        for (&id, p) in &e.pt {
            let (ca, rw) = anchor(w, p);
            let mut fl = 0;
            if p.act {
                fl |= vf::pt::ACTIVE;
            }
            if p.tri {
                fl |= vf::pt::TRI;
            }
            if p.adm {
                fl |= vf::pt::ADMITTED;
            }
            if p.hh >= 0 {
                fl |= vf::pt::KEYRIG;
            }
            if p.keep {
                fl |= vf::pt::KEPT;
            }
            if p.born == h.id {
                fl |= vf::pt::NEW;
            }
            if p.refs.iter().any(|r| r.fi == newest) {
                fl |= vf::pt::SEEN;
            }
            if id >= e.ph.id0 && e.ph.pp.get(&id).is_some_and(|q| q.dorm) {
                fl |= vf::pt::DORMANT;
            }
            let host = if p.hh >= 0 { w.hist.rigs.get(p.hh as usize).map_or(-1, |r| r.fr.id) } else if w.cfg.host { p.host } else { -1 };
            // (a point without observations now is not a variable of the solves: `f` is its value when it last was)
            raw.pts.push(RawPt { id, kind: kind_of(e, id), flags: fl, nobs: p.refs.len().min(65535) as u16, host, born: p.born, ca, dir: rw * V3::new(p.f[0], p.f[1], 1.0), rho: p.f[2], sr: p.sr });
        }
    }
    hk.pend = Some(raw);
}

/// The frame's times (ms) and the segment it belongs to, after its trajectory line: the message is sent.
pub fn frame_end(t_solve: f64, t_slide: f64, t_all: f64, traj: &Traj) {
    let mut g = HOOK.lock().unwrap();
    let Some(hk) = g.as_mut() else { return };
    let Some(mut raw) = hk.pend.take() else { return };
    raw.timing = [t_solve as f32, t_slide as f32, t_all as f32];
    let s = traj.seg();
    raw.seg = s as u32;
    let xf = &traj.segs[s].xf;
    raw.xf = (f64::from(xf.psi), [f64::from(xf.tau[0]), f64::from(xf.tau[1]), f64::from(xf.tau[2])]);
    raw.dropped = hk.dropped;
    hk.flush_late();
    if !hk.late.is_empty() {
        // (a notice is still waiting: the order of the record is kept, this frame is dropped)
        hk.dropped += 1;
        hk.gap = true;
        hk.pend = Some(raw);
        return;
    }
    match hk.tx.try_send(Msg::Frame(raw, hk.gap)) {
        Ok(()) => {
            hk.gap = false;
            hk.sent += 1;
        }
        Err(TrySendError::Full(Msg::Frame(raw, _))) => {
            hk.dropped += 1;
            hk.gap = true;
            // (its vectors serve the next frame)
            hk.pend = Some(raw);
        }
        Err(_) => {}
    }
}

impl Hook {
    /// the notices that found the queue full, in their order, as far as the queue takes them now
    fn flush_late(&mut self) {
        while let Some(m) = self.late.pop_front() {
            match self.tx.try_send(m) {
                Ok(()) => {}
                Err(TrySendError::Full(m)) => {
                    self.late.push_front(m);
                    break;
                }
                Err(TrySendError::Disconnected(_)) => {}
            }
        }
    }
    /// a notice: sent without waiting, kept for later when the queue is full
    fn notice(&mut self, m: Msg) {
        self.late.push_back(m);
        self.flush_late();
    }
}

fn table(traj: &Traj) -> Vec<vf::Seg> {
    traj.segs
        .iter()
        .enumerate()
        .map(|(k, s)| vf::Seg {
            seg: k as u32,
            first: s.first.map_or(-1, |x| x.0 as i32),
            last: s.last.map_or(-1, |x| x.0 as i32),
            end: match s.end {
                End::Running => vf::seg_end::RUNNING,
                End::Div { .. } => vf::seg_end::DIVERGED,
                End::Lost { .. } => vf::seg_end::LOST,
                End::Data => vf::seg_end::DATA,
                End::Stop(_) => vf::seg_end::STOP,
            },
            kept: s.kept as u32,
            removed: s.removed as u32,
            psi: f64::from(s.xf.psi),
            tau: [f64::from(s.xf.tau[0]), f64::from(s.xf.tau[1]), f64::from(s.xf.tau[2])],
        })
        .collect()
}

/// A restart at frame `i` by the rule `name`, after the trajectory took note of it (`traj` holds the new segment,
/// or the same count of segments when the start of the current one was discarded).
pub fn restart(i: usize, name: &'static str, traj: &Traj) {
    let mut g = HOOK.lock().unwrap();
    let Some(hk) = g.as_mut() else { return };
    // (the estimator is made again: its camera models are sent again, its counters start again)
    hk.models = false;
    hk.gate0 = 0;
    hk.gated.clear();
    hk.ties.clear();
    if let Some(r) = hk.marg.as_mut() {
        r.ok = false;
    }
    let segs = table(traj);
    hk.notice(Msg::Restart(i as u32, name, segs));
}

/// The end of the run: the segment table, the end mark, and one line. This is the one call that waits for the
/// thread, and not for long: a thread that does not come to the end of its queue within `DONE_WAIT` (a write that
/// hangs) is left behind, and the record then has no end mark.
pub fn done(last: usize, traj: &Traj) {
    if !on() {
        return;
    }
    let hk = HOOK.lock().unwrap().take();
    let Some(mut hk) = hk else { return };
    let t0 = std::time::Instant::now();
    let mut late: std::collections::VecDeque<Msg> = hk.late.drain(..).collect();
    late.push_back(Msg::Segs(last as u32, table(traj)));
    late.push_back(Msg::End(last as u32));
    while let Some(m) = late.pop_front() {
        match hk.tx.try_send(m) {
            Ok(()) => {}
            Err(TrySendError::Full(m)) if t0.elapsed() < DONE_WAIT => {
                late.push_front(m);
                std::thread::sleep(std::time::Duration::from_millis(5));
            }
            Err(_) => break,
        }
    }
    let Hook { tx, thr, sent, dropped, .. } = hk;
    drop(tx);
    let mut res = None;
    if let Some(h) = thr {
        while !h.is_finished() && t0.elapsed() < DONE_WAIT {
            std::thread::sleep(std::time::Duration::from_millis(5));
        }
        if h.is_finished() {
            res = h.join().ok();
        }
    }
    let c: Vec<u64> = MARG_COST.iter().map(|x| x.load(std::sync::atomic::Ordering::Relaxed)).collect();
    if c[1] > 0 {
        eprintln!("  VIZREC: marginal uncertainty {} times; each: copies in the frame loop {:.2} ms, computation on its own thread {:.1} ms (the last system: {} columns)", c[1], c[0] as f64 / 1e6 / c[1] as f64, c[2] as f64 / 1e6 / c[1] as f64, c[3]);
    }
    match res {
        Some((n, bytes)) => eprintln!("  VIZREC: frames published {} (written {}), dropped because the queue was full {}; {:.1} MB", sent, n, dropped, bytes as f64 / 1e6),
        None => eprintln!("  VIZREC: frames published {}, dropped because the queue was full {}; the writing did not end within {} s: the record is cut short", sent, dropped, DONE_WAIT.as_secs()),
    }
}

// ------------------------------------------------------------------------------------------- the thread

fn f3(v: &V3) -> [f32; 3] {
    [v[0] as f32, v[1] as f32, v[2] as f32]
}
fn d3(v: &V3) -> [f64; 3] {
    [f64::from(v[0]), f64::from(v[1]), f64::from(v[2])]
}
/// the quaternion (w x y z) of a rotation matrix
fn quat(r: &M3) -> [f32; 4] {
    let m = |a: usize, b: usize| f64::from(r[(a, b)]);
    let tr = m(0, 0) + m(1, 1) + m(2, 2);
    let q = if tr > 0.0 {
        let s = (tr + 1.0).sqrt() * 2.0;
        [0.25 * s, (m(2, 1) - m(1, 2)) / s, (m(0, 2) - m(2, 0)) / s, (m(1, 0) - m(0, 1)) / s]
    } else if m(0, 0) > m(1, 1) && m(0, 0) > m(2, 2) {
        let s = (1.0 + m(0, 0) - m(1, 1) - m(2, 2)).max(0.0).sqrt() * 2.0;
        [(m(2, 1) - m(1, 2)) / s, 0.25 * s, (m(0, 1) + m(1, 0)) / s, (m(0, 2) + m(2, 0)) / s]
    } else if m(1, 1) > m(2, 2) {
        let s = (1.0 + m(1, 1) - m(0, 0) - m(2, 2)).max(0.0).sqrt() * 2.0;
        [(m(0, 2) - m(2, 0)) / s, (m(0, 1) + m(1, 0)) / s, 0.25 * s, (m(1, 2) + m(2, 1)) / s]
    } else {
        let s = (1.0 + m(2, 2) - m(0, 0) - m(1, 1)).max(0.0).sqrt() * 2.0;
        [(m(1, 0) - m(0, 1)) / s, (m(0, 2) + m(2, 0)) / s, (m(1, 2) + m(2, 1)) / s, 0.25 * s]
    };
    [q[0] as f32, q[1] as f32, q[2] as f32, q[3] as f32]
}

fn header(md: Option<&Models>, n_cam: usize) -> String {
    let name: String = env_str("VIZNAME").unwrap_or_else(|| "live".to_string()).chars().filter(|c| !c.is_control() && *c != '=').collect();
    let aria = md.is_some_and(|m| m.kb[0].aria);
    let rot: Vec<i32> = env_str("VIZROT").map(|v| v.split(',').filter_map(|x| x.trim().parse().ok()).collect()).unwrap_or_default();
    let names: Vec<String> = env_str("VIZCAMS").map(|v| v.split(',').map(|x| x.trim().chars().filter(|c| !c.is_control() && *c != '=').collect()).collect()).unwrap_or_default();
    let mut s = format!("name={}\nsource=live\ncams={}\n", name, n_cam);
    for c in 0..n_cam {
        let nm = match (names.get(c).filter(|x| !x.is_empty()), aria, c, n_cam) {
            (Some(x), ..) => x.clone(),
            (None, true, 0, _) => "grey left".to_string(),
            (None, true, 1, _) => "grey right".to_string(),
            (None, true, 2, _) => "colour".to_string(),
            (None, false, 0, 2) => "left".to_string(),
            (None, false, 1, 2) => "right".to_string(),
            _ => format!("camera {}", c),
        };
        let r = rot.get(c).or(rot.last()).copied().unwrap_or(if aria { 90 } else { 0 });
        s.push_str(&format!("cam{}.name={}\ncam{}.rot={}\n", c, nm, c, r));
        // (the colour camera of the glasses: its pane is not shown until asked for)
        if aria && c >= 2 {
            s.push_str(&format!("cam{}.hide=1\n", c));
        }
    }
    s
}

/// the pixel of ideal coordinates in camera `c` (the full-size image of the cameras 2 ..), as the observation log
fn pixel(md: &Models, c: usize, z: &V2) -> Option<[f32; 2]> {
    let q = md.cam.unproject(z);
    let (px, ok) = if c < 2 { md.kb[c].proj(&q) } else if c < md.kbf.len() && md.kbf[c].fx > 0.0 { md.kbf[c].proj(&q) } else { (V2::zeros(), false) };
    if ok {
        Some([px.x as f32, px.y as f32])
    } else {
        None
    }
}

/// the payload of a tie message (None: nothing to write)
fn build_ties(b: &mut vf::Buf, ties: &[RawTie], md: Option<&Models>) -> bool {
    let Some(md) = md else { return false };
    b.clear();
    let at = b.begin(vf::sec::TIE, vf::size::TIE);
    let mut n = 0;
    for t in ties {
        let Some(px) = pixel(md, t.cam as usize, &t.z) else { continue };
        let p2 = if t.cam2 != 255 { pixel(md, t.cam2 as usize, &t.z2) } else { None };
        vf::Tie { id: t.id, rig_frame: t.rig_frame, cam: t.cam, cam2: if p2.is_some() { t.cam2 } else { 255 }, px, px2: p2.unwrap_or([f32::NAN; 2]), file_id: t.file_id }.put(b);
        n += 1;
    }
    b.end(at);
    n > 0
}

/// the payload of a place-rig message: the rig and its key pixels
fn build_place(b: &mut vf::Buf, r: &RawPlace, md: Option<&Models>) {
    b.clear();
    let at = b.begin(vf::sec::KEYRIG, vf::size::KEYRIG);
    vf::Keyrig { slot: r.slot, frame: r.frame, flags: vf::rig::ALIVE | vf::rig::PLACE | vf::rig::ADOPTED, npts: r.px.len() as u32, p: d3(&r.p), q: quat(&r.r) }.put(b);
    b.end(at);
    if let Some(md) = md {
        let at = b.begin(vf::sec::OBS, vf::size::OBS);
        for (id, c, z) in &r.px {
            if let Some(px) = pixel(md, *c as usize, z) {
                vf::Obs { id: *id, cam: *c, kind: vf::kind::TIE, state: vf::state::UNUSED, flags: 0, px, r: [f32::NAN; 2] }.put(b);
            }
        }
        b.end(at);
    }
}

fn put_segs(b: &mut vf::Buf, segs: &[vf::Seg]) {
    let at = b.begin(vf::sec::SEG, vf::size::SEG);
    for s in segs {
        s.put(b);
    }
    b.end(at);
}

/// the payload of a frame message
fn build(b: &mut vf::Buf, raw: &Raw, md: Option<&Models>) {
    b.clear();
    let origin = raw.fr.iter().find(|f| f.flags & vf::frame::NEWEST != 0).or(raw.fr.last()).map_or(V3::zeros(), |f| f.x.p);
    vf::Head { t: raw.t, origin: d3(&origin), seg: raw.seg, nobs: raw.nobs, npts: raw.npts, ngate: raw.ngate, flags: if raw.solved { vf::head::SOLVED } else { 0 } | if raw.fill { vf::head::FILL } else { 0 } }.put(b);
    let at = b.begin(vf::sec::IMG, vf::size::IMG);
    for c in 0..raw.n_cam.min(crate::MAXCAM) {
        if raw.img[c] >= 0 {
            b.u32(c as u32);
            b.u32(0);
            b.i64(raw.img[c]);
        }
    }
    b.end(at);
    let at = b.begin(vf::sec::FRAME, vf::size::FRAME);
    for f in &raw.fr {
        vf::Frame { id: f.id, flags: f.flags, t: f.t, p: d3(&f.x.p), q: quat(&f.x.r), v: f3(&f.x.v), ba: f3(&f.x.ba), bg: f3(&f.x.bg) }.put(b);
    }
    b.end(at);
    let at = b.begin(vf::sec::CAM, vf::size::CAM);
    for (c, (r, t)) in raw.cams.iter().enumerate() {
        b.u32(c as u32);
        b.f32s(&quat(r));
        b.f32s(&f3(t));
    }
    b.end(at);
    if !raw.rigs.is_empty() {
        let at = b.begin(vf::sec::KEYRIG, vf::size::KEYRIG);
        for r in &raw.rigs {
            vf::Keyrig { slot: r.slot, frame: r.frame, flags: r.flags, npts: r.npts, p: d3(&r.p), q: quat(&r.r) }.put(b);
        }
        b.end(at);
    }
    if let Some(md) = md {
        let at = b.begin(vf::sec::OBS, vf::size::OBS);
        for o in &raw.obs {
            let c = o.cam as usize;
            if let Some(px) = pixel(md, c, &o.z) {
                // (the residual in pixels: the prediction's pixel minus the measured one)
                let mut r = [f32::NAN; 2];
                if o.r[0].is_finite() && o.r[1].is_finite() {
                    if let Some(p2) = pixel(md, c, &(o.z + o.r)) {
                        r = [p2[0] - px[0], p2[1] - px[1]];
                    }
                }
                vf::Obs { id: o.id, cam: o.cam, kind: o.kind, state: o.state, flags: o.flags, px, r }.put(b);
            }
        }
        b.end(at);
    }
    if raw.has_pts {
        let at = b.begin(vf::sec::POINT, vf::size::POINT);
        for p in &raw.pts {
            vf::Point { id: p.id, kind: p.kind, flags: p.flags, nobs: p.nobs, host: p.host, born: p.born, anchor: f3(&(p.ca - origin)), dir: f3(&p.dir), rho: p.rho as f32, sr: p.sr as f32 }.put(b);
        }
        b.end(at);
    }
    let at = b.begin(vf::sec::SEGXF, vf::size::SEGXF);
    b.f64(raw.xf.0);
    b.f64s(&raw.xf.1);
    b.end(at);
    let at = b.begin(vf::sec::TIMING, vf::size::TIMING);
    b.f32s(&raw.timing);
    b.u32(raw.dropped);
    b.end(at);
}

/// The thread: messages in the order received. Returns the frames written and the bytes of their payloads before
/// compression. A write that fails is not tried again (the run goes on without the record).
fn writer(rx: Receiver<Msg>, back: std::sync::mpsc::Sender<Box<Raw>>, file: std::fs::File, mtx: SyncSender<Box<RawMarg>>, mback: std::sync::mpsc::Sender<Box<RawMarg>>) -> (u64, u64) {
    let mut file = Some(std::io::BufWriter::new(file));
    let mut w: Option<vf::Writer<std::io::BufWriter<std::fs::File>>> = None;
    let mut md: Option<Box<Models>> = None;
    let mut b = vf::Buf::new();
    let (mut n, mut bytes) = (0u64, 0u64);
    let mut bad = false;
    for m in rx {
        if let Msg::Models(x) = m {
            md = Some(x);
            continue;
        }
        if w.is_none() && !bad {
            // (the header at the first message: the camera models are known by then when there are any)
            let n_cam = match &m {
                Msg::Frame(raw, _) => raw.n_cam,
                _ => md.as_ref().map_or(2, |x| x.n_cam),
            };
            match file.take().map(|f| vf::Writer::new(f, &header(md.as_deref(), n_cam))) {
                Some(Ok(x)) => w = Some(x),
                _ => bad = true,
            }
        }
        let (ty, flags, frame) = match &m {
            Msg::Frame(raw, gap) => {
                build(&mut b, raw, md.as_deref());
                (vf::msg::FRAME, if *gap { vf::GAP } else { 0 }, raw.frame)
            }
            Msg::Restart(i, name, segs) => {
                b.clear();
                put_segs(&mut b, segs);
                b.text(name);
                (vf::msg::RESTART, 0, *i)
            }
            Msg::Segs(i, segs) => {
                b.clear();
                put_segs(&mut b, segs);
                (vf::msg::SEGS, 0, *i)
            }
            Msg::End(i) => {
                b.clear();
                (vf::msg::END, 0, *i)
            }
            Msg::Place(r) => {
                build_place(&mut b, r, md.as_deref());
                (vf::msg::RIG, 0, r.frame.max(0) as u32)
            }
            Msg::Marg(i, v) => {
                b.clear();
                let at = b.begin(vf::sec::MARG, vf::size::MARG);
                for (id, sr) in v {
                    b.i32(*id);
                    b.f32(*sr);
                }
                b.end(at);
                (vf::msg::MARG, 0, *i)
            }
            Msg::Models(_) => continue,
        };
        if let (Some(wr), false) = (w.as_mut(), bad) {
            // (flushed after every message: the viewer follows the file)
            if wr.message(ty, flags, frame, &b.0).and_then(|_| wr.flush()).is_err() {
                bad = true;
                eprintln!("VIZREC: a write failed at frame {}: the record ends there (the run goes on)", frame);
            } else if ty == vf::msg::FRAME {
                n += 1;
                bytes += b.0.len() as u64;
            }
        }
        if matches!(m, Msg::End(_)) {
            // (the thread of the marginal holds a sender of this queue: the end mark ends the record, not the
            // queue running empty)
            break;
        }
        if let Msg::Frame(mut raw, _) = m {
            // the copy for the marginal goes to its thread; when that is busy, back to be used again
            if let Some(mg) = raw.marg.take() {
                if let Err(TrySendError::Full(mg)) | Err(TrySendError::Disconnected(mg)) = mtx.try_send(mg) {
                    let _ = mback.send(mg);
                }
            }
            // the tie points made in this frame: a message of their own, after the frame's
            if !raw.ties.is_empty() && build_ties(&mut b, &raw.ties, md.as_deref()) {
                if let (Some(wr), false) = (w.as_mut(), bad) {
                    bad = wr.message(vf::msg::TIE, 0, raw.frame, &b.0).and_then(|_| wr.flush()).is_err();
                }
            }
            let _ = back.send(raw);
        }
    }
    (n, bytes)
}

#[cfg(test)]
mod tests {
    use super::*;

    /// A copy made by hand: 6 columns, two points. The value is Minv[2,2] + z' H^-1 z with z put together from the
    /// prior rows (through CT and its column map) and from the groups of local columns, as MATMARG does it.
    #[test]
    fn marginal_is_the_formula() {
        let n = 6;
        // H: symmetric positive definite; only its lower triangle is given (the upper holds rubbish)
        let mut hd = nalgebra::DMatrix::<f64>::from_fn(n, n, |i, j| 0.3 / (1.0 + (i as f64 - j as f64).abs()) + if i == j { 2.0 + 0.1 * i as f64 } else { 0.0 });
        hd = &hd * hd.transpose();
        let mut h = vec![0.0 as Real; n * n];
        for j in 0..n {
            for i in 0..n {
                h[j * n + i] = if i >= j { hd[(i, j)] as Real } else { 1e9 };
            }
        }
        // point 0: one prior row on the dense columns {0, 2} (kc = 2), one group of 2 local columns at column 3
        // point 1: no prior row, one group of 3 local columns at column 3
        let (kc, rmap) = (2usize, vec![0usize, 2]);
        let ct: Vec<Real> = vec![0.5, -1.5];
        let u0: Vec<Real> = vec![0.2, -0.4, 0.7, 1.1, 0.3, -0.6, 0.9, -0.2, 0.5]; // (1 + 2) x 3, column major
        let u1: Vec<Real> = vec![0.4, 0.1, -0.3, -0.8, 0.6, 0.2, 0.05, -0.7, 0.35]; // 3 x 3
        let (mc0, mc1): ([Real; 3], [Real; 3]) = ([0.01, -0.02, 0.04], [0.003, 0.001, 0.09]);
        let mut u = u0.clone();
        u.extend_from_slice(&u1);
        let r = RawMarg { frame: 7, ok: true, n, h, ids: vec![11, 22], mc: vec![mc0, mc1], m: vec![1, 0], zo: vec![0, 1, 1], nl: vec![2, 3], uo: vec![0, 9, 18], go: vec![0, 1, 2], grp: vec![[0, 3, 2], [0, 3, 3]], kc, rmap, ct: ct.clone(), u };
        let got = marginal(&r).expect("a value");
        // the same by plain dense algebra
        let hi = (hd.clone() + nalgebra::DMatrix::<f64>::identity(n, n) * 1e-9).try_inverse().unwrap();
        let want = |uu: &[Real], mc: [Real; 3], m: usize, nl: usize, fo: usize| -> f64 {
            let nq = m + nl;
            let uq = |i: usize| uu[i] as f64 * mc[0] as f64 + uu[nq + i] as f64 * mc[1] as f64 + uu[2 * nq + i] as f64 * mc[2] as f64;
            let mut z = nalgebra::DVector::<f64>::zeros(n);
            for i in 0..m {
                z[0] += uq(i) * ct[0] as f64;
                z[2] += uq(i) * ct[1] as f64;
            }
            for q in 0..nl {
                z[fo + q] += uq(m + q);
            }
            (mc[2] as f64 + (z.transpose() * &hi * &z)[(0, 0)]).sqrt()
        };
        let (w0, w1) = (want(&u0, mc0, 1, 2, 3), want(&u1, mc1, 0, 3, 3));
        assert_eq!(got.len(), 2);
        assert_eq!((got[0].0, got[1].0), (11, 22));
        assert!((got[0].1 as f64 - w0).abs() < 1e-5 * w0, "{} {}", got[0].1, w0);
        assert!((got[1].1 as f64 - w1).abs() < 1e-5 * w1, "{} {}", got[1].1, w1);
        // never below the conditional one
        assert!(got[0].1 as f64 >= (mc0[2] as f64).sqrt() && got[1].1 as f64 >= (mc1[2] as f64).sqrt());
        // a copy whose sizes do not fit gives nothing (and no fault)
        let mut bad = RawMarg { ok: true, n, h: vec![1.0; n * n], ids: vec![1], mc: vec![[0.0, 0.0, 1.0]], m: vec![4], zo: vec![0, 4], nl: vec![0], uo: vec![0, 3], go: vec![0, 0], ..Default::default() };
        bad.u = vec![0.0; 3];
        assert!(marginal(&bad).is_none());
    }

    #[test]
    fn quat_is_the_rotation() {
        // a rotation about a skew axis: the quaternion turns a vector as the matrix does
        for &(ax, ang) in &[([0.3, -0.5, 0.8], 0.7), ([1.0, 0.1, 0.0], 3.0), ([0.0, 1.0, 0.2], -2.9), ([0.1, 0.2, 1.0], 3.1)] {
            let n = ((ax[0] * ax[0] + ax[1] * ax[1] + ax[2] * ax[2]) as f64).sqrt();
            let a = V3::new((ax[0] / n) as Real, (ax[1] / n) as Real, (ax[2] / n) as Real);
            let (s, c) = ((ang as Real).sin(), (ang as Real).cos());
            let k = M3::new(0.0, -a[2], a[1], a[2], 0.0, -a[0], -a[1], a[0], 0.0);
            let r = M3::identity() + k * s + k * k * (1.0 - c);
            let q = quat(&r);
            let v = V3::new(0.3, -1.1, 0.6);
            let want = r * v;
            // v' = v + 2 w (u x v) + 2 u x (u x v)
            let u = V3::new(q[1] as Real, q[2] as Real, q[3] as Real);
            let got = v + u.cross(&v) * (2.0 * q[0] as Real) + u.cross(&u.cross(&v)) * 2.0;
            assert!((got - want).norm() < 1e-5, "{:?} {:?}", got, want);
        }
    }
}
