//! Input and output of the `real` and `dump` modes: the tracks file (inertial samples, frame times, corner tracks),
//! the observation log (pixels, converted here to the whitened ideal coordinates the estimator works with), the
//! oracle gating, the trajectory file.
//!
//!   tracks file    "S focal", "E / E1 <9 numbers of Rc, row by row> <tc>" (extrinsics of camera 0 / 1), "C ncam",
//!                  "I p q(wxyz) v ba bg" (initial state), "N sa sg" (noise densities), then per frame
//!                  "F t ni no", ni lines "dt w a", no lines "id [cam] x y" (normalized image coordinates);
//!                  after a frame's block, lines "O id [cam] x y sigma": further observations of that frame with a
//!                  noise of their own (sigma in pixels; the rows of the block have SIGPX)
//!   observations   lines "frame id cam px py kind" (OBSLOG of fast.cpp); "-": the corner tracks of the tracks file
//!
//! Environment: MAXF, KB, NOISE, NA, NG, SIGPX, OSIG, PHCAL, PHARIA, PHRADTAN, PHTHMAX, WCORN, WPH, WMAP, KINDS, GAPMAX,
//! GATEORACLE, GATEORACLEEXT, GATEORACLETHR, POS0, TILT0, YAW0, VEL0, BA0, BG0, BAW, BGW.
use crate::Real;
use crate::cam::Kb;
use crate::config::{env, env_str};
use crate::fmt::{g, g6, row};
use crate::mat::*;
use crate::nav::*;
use crate::points::*;
use crate::qr::{FullPivLu3, Ldlt};
use rayon::prelude::*;
use std::collections::{BTreeMap, HashSet};
use std::io::Write;

/// what a run on recorded data is made from
pub struct RealRun {
    pub d: Data,
    pub stamp: Vec<f64>,
    pub all_obs: Vec<Vec<Ob>>,
    pub last_fr: Vec<i32>,
    /// the frame times as written: whole seconds, and the rest (a time of 1.5e9 s holds 2e-7 s as one number)
    pub stamp_s: Vec<i64>,
    pub stamp_f: Vec<f64>,
    /// (HOLD, hold.rs; PLACE, place.rs) per identifier: the track has rows from "O" (or "K") lines (empty without
    /// HOLD and PLACE)
    pub hold_ok: Vec<bool>,
    /// (PLACE, place.rs) per frame: its "K" rows (the features of a place frame), and the place frames its "D" lines
    /// retire (both empty without PLACE)
    pub k_rows: Vec<Vec<crate::place::KRow>>,
    pub drops: Vec<Vec<i32>>,
    /// (PLACE) per identifier in use: the identifier as the tracks file writes it (for the tie log; empty without
    /// PLACE)
    pub file_id: Vec<i32>,
}

/// whole seconds and the rest of a time written in decimal
fn split_stamp(tw: &str, ts: f64) -> (i64, f64) {
    if let Some((a, b)) = tw.split_once('.') {
        if let (Ok(s), Ok(f)) = (a.parse::<i64>(), format!("0.{}", b).parse::<f64>()) {
            if s >= 0 && !a.starts_with('-') {
                return (s, f);
            }
        }
    }
    (ts.floor() as i64, ts - ts.floor())
}

/// a stream of whitespace-separated tokens (`in >> x`); a failed read ends the stream
struct Tok<'a> {
    it: std::str::SplitAsciiWhitespace<'a>,
    bad: bool,
}
impl<'a> Tok<'a> {
    fn new(s: &'a str) -> Self {
        Tok { it: s.split_ascii_whitespace(), bad: false }
    }
    fn word(&mut self) -> Option<&'a str> {
        if self.bad {
            return None;
        }
        let t = self.it.next();
        if t.is_none() {
            self.bad = true;
        }
        t
    }
    /// a number as written (double), for time steps
    fn fd(&mut self) -> f64 {
        match self.word().map(|t| t.parse::<f64>()) {
            Some(Ok(v)) => v,
            _ => {
                self.bad = true;
                0.0
            }
        }
    }
    /// a number (parsed in double, then taken as `Real`)
    fn f(&mut self) -> Real {
        match self.word().map(|t| t.parse::<f64>()) {
            Some(Ok(v)) => v as Real,
            _ => {
                self.bad = true;
                0.0
            }
        }
    }
    fn i(&mut self) -> i32 {
        match self.word().map(|t| t.parse::<i32>()) {
            Some(Ok(v)) => v,
            _ => {
                self.bad = true;
                0
            }
        }
    }
}

pub fn read_kb(path: Option<String>) -> Option<[Kb; 2]> {
    let txt = std::fs::read_to_string(path?).ok()?;
    let mut t = Tok::new(&txt);
    let mut kb = [Kb::default(); 2];
    for k in kb.iter_mut() {
        if env("PHARIA", 0.0) > 0.0 {
            k.aria = true;
            k.fx = t.f();
            k.fy = t.f();
            k.cx = t.f();
            k.cy = t.f();
            for i in 0..6 {
                k.ak[i] = t.f();
            }
            for i in 0..2 {
                k.ap[i] = t.f();
            }
            for i in 0..4 {
                k.as_[i] = t.f();
            }
            k.k = [0.0; 4];
            k.th_max = env("PHTHMAX", 1.45);
        } else {
            k.fx = t.f();
            k.fy = t.f();
            k.cx = t.f();
            k.cy = t.f();
            for i in 0..4 {
                k.k[i] = t.f();
            }
            // (PHRADTAN=1: the numbers are k1 k2 p1 p2 k3 of the pinhole model with radial-tangential distortion)
            if env("PHRADTAN", 0.0) > 0.0 {
                k.radtan = true;
                k.ak[0] = t.f();
                k.th_max = k.radtan_limit(env("PHTHMAX", 1.45));
            }
        }
    }
    Some(kb)
}

/// Reads the tracks file and the observations. Err(exit code) as brk.cpp returns it.
pub fn load(g: &mut Inertial, tracks: &str, obs_arg: &str) -> Result<RealRun, i32> {
    load_rig(g, tracks, obs_arg, None)
}

/// `load` with the rig (rig.rs): an observation log may hold the observations of every camera of the rig (cameras 2 ..
/// in pixels of their full-size images, with their calibration files' models; their weight the front end's)
pub fn load_rig(g: &mut Inertial, tracks: &str, obs_arg: &str, rig: Option<&crate::rig::Rig>) -> Result<RealRun, i32> {
    let txt = match std::fs::read(tracks) {
        Ok(b) => String::from_utf8_lossy(&b).into_owned(),
        Err(_) => {
            eprintln!("cannot read {}", tracks);
            return Err(1);
        }
    };
    let mut d = Data::default();
    let mut stamp: Vec<f64> = Vec::new();
    let (mut stamp_s, mut stamp_f): (Vec<i64>, Vec<f64>) = (Vec::new(), Vec::new());
    let mut focal = 460.0;
    let mut ncam = 1;
    let max_f = env("MAXF", 1e9) as i32 as usize;
    let own = obs_arg == "-";
    let sigpx = env("SIGPX", 1.0);
    d.cam.kb = env("KB", 0.0) > 0.0;
    let mut file_obs: Vec<Vec<Ob>> = Vec::new();
    // ("O" lines) a factor on their sigmas; whether the last "F" block was kept (MAXF); rows read, sum of sigmas
    let osig = env("OSIG", 1.0);
    let mut f_kept = false;
    let (mut n_o, mut s_o) = (0i64, 0.0f64);
    // (HOLD, hold.rs; PLACE, place.rs) the identifiers of the "O" lines (and of the "K" lines)
    let place_on = env("PLACE", 0.0) > 0.0;
    let hold_on = env("HOLD", 0.0) > 0.0 || place_on;
    let mut o_ids: HashSet<i32> = HashSet::new();
    // (PLACE) per kept frame: its "K" rows (identifiers as written), the frames its "D" lines name
    let mut file_k: Vec<Vec<crate::place::KRow>> = Vec::new();
    let mut file_d: Vec<Vec<i32>> = Vec::new();
    let mut t = Tok::new(&txt);
    while let Some(tag) = t.word() {
        match tag {
            "S" => focal = t.f(),
            "E" | "E1" => {
                let c = (tag == "E1") as usize;
                for i in 0..3 {
                    for j in 0..3 {
                        d.rc[c][(i, j)] = t.f();
                    }
                }
                for i in 0..3 {
                    d.tc[c][i] = t.f();
                }
            }
            "C" => ncam = t.i(),
            "I" => {
                let x = &mut d.initial;
                for i in 0..3 {
                    x.p[i] = t.f();
                }
                let q = [t.f(), t.f(), t.f(), t.f()];
                for i in 0..3 {
                    x.v[i] = t.f();
                }
                for i in 0..3 {
                    x.ba[i] = t.f();
                }
                for i in 0..3 {
                    x.bg[i] = t.f();
                }
                x.r = quat_normalized_matrix(&q);
            }
            "N" => {
                d.sa = t.f();
                d.sg = t.f();
                d.sa *= env("NOISE", 1.0) * env("NA", 1.0);
                d.sg *= env("NOISE", 1.0) * env("NG", 1.0);
            }
            "F" => {
                let tw = t.word().unwrap_or("");
                let ts = match tw.parse::<f64>() {
                    Ok(v) => v,
                    Err(_) => {
                        t.bad = true;
                        0.0
                    }
                };
                let ni = t.i().max(0) as usize;
                let no = t.i().max(0) as usize;
                let mut pk = vec![Imu::default(); ni];
                for im in pk.iter_mut() {
                    im.dt = t.fd();
                    for i in 0..3 {
                        im.w[i] = t.f();
                    }
                    for i in 0..3 {
                        im.a[i] = t.f();
                    }
                }
                d.cam.sigma = 300.0 * sigpx / focal;
                let mut ob = Vec::with_capacity(no);
                for _ in 0..no {
                    let mut o = Ob { id: 0, cam: 0, z: V2::zeros(), w: 1.0, gi: crate::calx::NOGZ, pi: crate::pls::NOPLS, rf: crate::timing::NORS, fid: -1, wm: None };
                    o.id = t.i();
                    if ncam > 1 {
                        o.cam = t.i().max(0) as usize;
                    }
                    let (z0, z1) = (t.f(), t.f());
                    o.z = if d.cam.kb { d.cam.project(&V3::new(z0, z1, 1.0), None) } else { V2::new(z0, z1) * focal / sigpx };
                    ob.push(o);
                }
                if t.bad {
                    break;
                }
                f_kept = stamp.len() < max_f;
                if f_kept {
                    let (s, f) = split_stamp(tw, ts);
                    stamp_s.push(s);
                    stamp_f.push(f);
                    stamp.push(ts);
                    d.imu.push(pk);
                    file_obs.push(ob);
                    if place_on {
                        file_k.push(Vec::new());
                        file_d.push(Vec::new());
                    }
                }
            }
            "K" if place_on => {
                // (PLACE, place.rs) a feature of the frame of the last "F" block, which is thereby a place frame:
                // "K id cam x y sigma", read as an "O" line
                let id = t.i();
                let cam = if ncam > 1 { t.i().max(0) as usize } else { 0 };
                let (z0, z1) = (t.f(), t.f());
                let sig = t.f();
                if t.bad {
                    break;
                }
                let z = if d.cam.kb { d.cam.project(&V3::new(z0, z1, 1.0), None) } else { V2::new(z0, z1) * focal / sigpx };
                let w = if sig > 0.0 { sigpx / (sig * osig) } else { 1.0 };
                if f_kept {
                    o_ids.insert(id);
                    if let Some(v) = file_k.last_mut() {
                        v.push(crate::place::KRow { id, cam, z, w });
                    }
                }
            }
            "D" if place_on => {
                // (PLACE) "D frame": the place rig made at that frame is retired from the frame of the last "F" block on
                let fr = t.i();
                if t.bad {
                    break;
                }
                if f_kept {
                    if let Some(v) = file_d.last_mut() {
                        v.push(fr);
                    }
                }
            }
            "O" => {
                // an observation of the frame of the last "F" block with a noise of its own: "O id cam x y sigma"
                // (cam only in a file of several cameras; x y as the rows of the block; sigma in pixels, where the
                // rows of the block have SIGPX; 0 or less: SIGPX). For tracks of another front end merged into the
                // file. OSIG: a factor on these sigmas. The weight is the row's `w` (as a matcher row's, mr.rs), so
                // the Huber threshold and the gates judge the row in its own sigma.
                let mut o = Ob { id: 0, cam: 0, z: V2::zeros(), w: 1.0, gi: crate::calx::NOGZ, pi: crate::pls::NOPLS, rf: crate::timing::NORS, fid: -1, wm: None };
                o.id = t.i();
                if ncam > 1 {
                    o.cam = t.i().max(0) as usize;
                }
                let (z0, z1) = (t.f(), t.f());
                let sig = t.f();
                if t.bad {
                    break;
                }
                o.z = if d.cam.kb { d.cam.project(&V3::new(z0, z1, 1.0), None) } else { V2::new(z0, z1) * focal / sigpx };
                if sig > 0.0 {
                    o.w = sigpx / (sig * osig);
                }
                if f_kept {
                    if hold_on {
                        o_ids.insert(o.id);
                    }
                    if let Some(v) = file_obs.last_mut() {
                        v.push(o);
                        n_o += 1;
                        s_o += f64::from(sigpx / o.w);
                    }
                }
            }
            _ => {}
        }
    }
    drop(txt);
    d.cam.sigma = 300.0 * sigpx / focal;
    if n_o > 0 {
        eprintln!("brk: {} rows with a sigma of their own (\"O\" lines; OSIG {}): mean sigma {:.3} px, SIGPX {}", n_o, osig, s_o / n_o as f64, sigpx);
    }
    let nt = stamp.len();
    gyro_inject(&mut d, &stamp)?;
    let mut raw_obs: Vec<Vec<Ob>> = vec![Vec::new(); nt];
    if own {
        raw_obs = file_obs;
    } else {
        if env("PHW2", 0.0) > 0.0 {
            // (PHW2) the log holds pixels, not the alignments' Hessians: its observations could only get the scalar
            eprintln!("PHW2=1: an observation file holds no alignment Hessians (the 2x2 weights of photo/align.rs w2_rel); not supported with a replay");
            return Err(1);
        }
        let kb = match read_kb(env_str("PHCAL")) {
            Some(k) => k,
            None => {
                eprintln!("PHCAL (camera calibration of the pixel observations) not readable");
                return Err(1);
            }
        };
        let otxt = match std::fs::read(obs_arg) {
            Ok(b) => String::from_utf8_lossy(&b).into_owned(),
            Err(_) => {
                eprintln!("cannot read {}", obs_arg);
                return Err(1);
            }
        };
        let wk = [env("WCORN", 1.0), env("WPH", 1.0), env("WMAP", 1.0)];
        // (rig.rs) the cameras 2 .. of the rig: their models and the weight factors of their observations
        let ncam_log = rig.map_or(2, |r| r.n.max(2));
        let kbx: Vec<Option<(Kb, Real)>> = (0..ncam_log).map(|k| if k < 2 { None } else { rig.and_then(|r| crate::timing::replay_model(r, k, kb[0].fx)) }).collect();
        // bit mask of the kinds used (1 corners, 2 photometric, 4 landmarks seen again)
        let use_kind = env("KINDS", 7.0) as i32;
        let mut seen: HashSet<(i32, i32, i32)> = HashSet::new();
        // (a line: "frame id cam px py kind", and whatever follows the kind: logs since the square root of the
        // alignment's Hessian is written have three more numbers, which the replay does not use)
        for line in otxt.lines() {
            if line.trim().is_empty() {
                continue;
            }
            let mut t = Tok::new(line);
            let (fi, id, cam) = (t.i(), t.i(), t.i());
            let (px, py) = (t.f(), t.f());
            let kind = t.i();
            if t.bad {
                break;
            }
            if fi < 0 || fi as usize >= nt || cam < 0 || cam as usize >= ncam_log || kind < 0 || kind > 2 || (use_kind >> kind) & 1 == 0 {
                continue;
            }
            if !seen.insert((fi, id, cam)) {
                continue;
            }
            let ray = if cam < 2 {
                kb[cam as usize].unproj(&V2::new(px, py))
            } else {
                match kbx[cam as usize] {
                    Some((k, _)) => k.unproj(&V2::new(px, py)),
                    None => continue,
                }
            };
            if !(ray.z > 0.05 * ray.norm()) {
                continue;
            }
            let z = d.cam.project(&V3::new(ray.x / ray.z, ray.y / ray.z, 1.0), None);
            let wc = if cam < 2 { 1.0 } else { kbx[cam as usize].map_or(1.0, |x| x.1) };
            raw_obs[fi as usize].push(Ob { id, cam: cam as usize, z, w: if cam < 2 { wk[kind as usize] } else { wk[kind as usize] * wc }, gi: crate::calx::NOGZ, pi: crate::pls::NOPLS, rf: crate::timing::NORS, fid: -1, wm: None });
        }
    }
    if env("ONECAM", 0.0) > 0.0 {
        // ONECAM=1: only the observations of camera 0 are used (mono-inertial runs from two-camera inputs; with the
        // photometric front end also PHCAMS=1 PHSTEREO=0 PHXFOLLOW=0, so that it makes none in the other camera)
        let mut dropped = 0;
        for v in raw_obs.iter_mut() {
            let n = v.len();
            v.retain(|o| o.cam == 0);
            dropped += n - v.len();
        }
        eprintln!("brk: ONECAM, {} observations of other cameras dropped", dropped);
    }
    // a track seen again after more than GAPMAX frames is a new point
    let gap_max = env("GAPMAX", 30.0) as i32;
    let mut cur: BTreeMap<i32, (i32, i32)> = BTreeMap::new(); // original id -> (id in use, last frame)
    let mut next_id = 0i32;
    let mut nobs = 0i64;
    let mut last_fr: Vec<i32> = Vec::new();
    let mut hold_ok: Vec<bool> = Vec::new();
    let mut file_id: Vec<i32> = Vec::new();
    let mut all_obs: Vec<Vec<Ob>> = vec![Vec::new(); nt];
    for i in 0..nt {
        for o in &raw_obs[i] {
            let mut o = *o;
            let fresh = match cur.get(&o.id) {
                None => true,
                // (PLACE, place.rs: the identifiers of "O" and "K" rows are never split, a tie spans any gap)
                Some(e) => i as i32 - e.1 > gap_max && !(place_on && o_ids.contains(&o.id)),
            };
            if fresh {
                cur.insert(o.id, (next_id, i as i32));
                next_id += 1;
                last_fr.push(i as i32);
                if hold_on {
                    hold_ok.push(o_ids.contains(&o.id));
                }
                if place_on {
                    file_id.push(o.id);
                }
            }
            let e = cur.get_mut(&o.id).unwrap();
            e.1 = i as i32;
            o.id = e.0;
            last_fr[o.id as usize] = i as i32;
            all_obs[i].push(o);
            nobs += 1;
        }
        if place_on && i < file_k.len() {
            // (PLACE) the "K" rows of the frame take the identifiers of the reader, as its observations do
            for k in file_k[i].iter_mut() {
                if !cur.contains_key(&k.id) {
                    cur.insert(k.id, (next_id, i as i32));
                    next_id += 1;
                    last_fr.push(i as i32);
                    hold_ok.push(true);
                    file_id.push(k.id);
                }
                let e = cur.get_mut(&k.id).unwrap();
                e.1 = i as i32;
                k.id = e.0;
            }
        }
    }
    file_k.resize(nt, Vec::new());
    file_d.resize(nt, Vec::new());
    if !place_on {
        file_k.clear();
        file_d.clear();
    }
    eprintln!("brk: {} frames, {} observations of {} points", nt, nobs, next_id);
    if let Some(gv) = env_str("GATEORACLE") {
        gate_oracle(&d, &gv, nt, next_id as usize, nobs, &mut all_obs, &mut last_fr)?;
    }
    // (START=n) the run starts at frame n of the tracks file: attitude from the accelerometer and gyro
    // around that frame (as the tracker's init-att for the first frame), position and velocity zero
    let start = (env("START", 0.0) as i32).max(0) as usize;
    if start > 0 && start < d.imu.len() {
        d.initial.r = crate::start::att_at(&d.imu, start, 1.0, 1.0);
        d.initial.p = V3::zeros();
        d.initial.v = V3::zeros();
    }
    // (diagnostic) the initial state of the tracks header replaced from the environment: INITV="vx,vy,vz"
    // (m/s, world), INITQ="w,x,y,z", INITBA, INITBG (three numbers each); INITVB="x,y,z": the velocity given in the
    // body frame of the start (rotated with the initial attitude in use)
    {
        let nums = |k: &str| -> Option<Vec<Real>> {
            let v: Vec<Real> = env_str(k)?.split(',').filter_map(|t| t.trim().parse::<f64>().ok()).map(|x| x as Real).collect();
            Some(v)
        };
        if let Some(q) = nums("INITQ").filter(|v| v.len() == 4) {
            d.initial.r = quat_normalized_matrix(&[q[0], q[1], q[2], q[3]]);
        }
        if let Some(v) = nums("INITV").filter(|v| v.len() == 3) {
            d.initial.v = V3::new(v[0], v[1], v[2]);
        }
        if let Some(v) = nums("INITVB").filter(|v| v.len() == 3) {
            d.initial.v = d.initial.r * V3::new(v[0], v[1], v[2]);
        }
        if let Some(v) = nums("INITBA").filter(|v| v.len() == 3) {
            d.initial.ba = V3::new(v[0], v[1], v[2]);
        }
        if let Some(v) = nums("INITBG").filter(|v| v.len() == 3) {
            d.initial.bg = V3::new(v[0], v[1], v[2]);
        }
    }
    // prior of the first state
    let sq = |x: Real| x * x;
    d.p0 = M::zeros(15, 15);
    let (mut tilt, mut v0) = (env("TILT0", 0.02), env("VEL0", 0.02));
    // (STILL=1) the zero-velocity prior VEL0 and the tilt prior TILT0 only when the inertial samples of the
    // first STILLWIN seconds show no motion; otherwise VEL0M (2 m/s) and TILT0M (0.05 rad): start.rs
    if env("STILL", 0.0) > 0.0 {
        let (still, gmax, asd) = crate::start::still_test(&d.imu[start.min(d.imu.len())..], env("STILLWIN", 0.5) as f64, env("STILLG", 0.2), env("STILLA", 0.3));
        if !still {
            tilt = env("TILT0M", 0.05);
            v0 = env("VEL0M", 2.0);
        }
        eprintln!("STILL: largest angular rate {} rad/s, accelerometer sd {} m/s2 -> {}: VEL0 {} TILT0 {}", g6(gmax), g6(asd), if still { "still" } else { "moving" }, g6(v0), g6(tilt));
    }
    let sw = M3::from_diagonal(&V3::new(tilt * tilt, tilt * tilt, sq(env("YAW0", 1e-4))));
    set_s(&mut d.p0, 3, 3, &(d.initial.r.transpose() * sw * d.initial.r));
    for i in 0..3 {
        d.p0[(i, i)] = sq(env("POS0", 1e-3));
        d.p0[(6 + i, 6 + i)] = v0 * v0;
        d.p0[(9 + i, 9 + i)] = sq(env("BA0", 0.1));
        d.p0[(12 + i, 12 + i)] = sq(env("BG0", 0.003));
    }
    g.ba_walk = env("BAW", 0.002);
    g.ba_walk_z = env("BAWZ", -1.0);
    g.bg_walk = env("BGW", 0.0002);
    earth_setup(g);
    Ok(RealRun { d, stamp, all_obs, last_fr, stamp_s, stamp_f, hold_ok, k_rows: file_k, drops: file_d, file_id })
}

fn env_v3(k: &str) -> Option<V3> {
    let v: Vec<f64> = env_str(k)?.split(',').filter_map(|t| t.trim().parse::<f64>().ok()).collect();
    if v.len() == 3 { Some(V3::new(v[0] as Real, v[1] as Real, v[2] as Real)) } else { None }
}

/// The Earth's rotation in the inertial model, off by default (`Inertial::earth_*`, used in
/// `nav::predict`, `nav::transition`, `calx::transition_cal`):
///   EARTHLAT=<deg>     latitude; switches the model on with the vertical component (rate x sin(lat) about world z)
///   EARTHNORTH=<deg>   direction of true north in the world frame, from world x towards world y; adds the horizontal
///                      component (rate x cos(lat) along north)
///   EARTHV=0, EARTHH=0 leave the vertical / the horizontal component out of the gyroscope model
///   EARTHCOR=<c>       Coriolis acceleration -2 c w_E x v (0: off, 1: on); w_E the full vector when EARTHNORTH is
///                      given, the vertical part otherwise, whatever EARTHV / EARTHH say
///   EARTHSCALE=<s>     factor on the vector of the gyroscope model (1); EARTHFLIP=1: the sign of the Earth's rate
///                      reversed in both terms (control)
///   EARTHW="x,y,z"     a rate in the world frame (rad/s) added to the vector of the gyroscope model as it is (to
///                      compensate a synthetic rate, GINJW); works without EARTHLAT
///   EARTHJAC=1         the derivatives of the two terms by the attitude and the velocity in the transition
pub fn earth_setup(g: &mut Inertial) {
    let lat = env_str("EARTHLAT").and_then(|s| s.trim().parse::<f64>().ok());
    let extra = env_v3("EARTHW");
    if lat.is_none() && extra.is_none() {
        return;
    }
    let north = env_str("EARTHNORTH").and_then(|s| s.trim().parse::<f64>().ok());
    let (h, v) = match lat {
        Some(l) => earth_vec(l, north.unwrap_or(0.0)),
        None => (V3::zeros(), V3::zeros()),
    };
    let h = if north.is_some() { h } else { V3::zeros() };
    let flip: Real = if env("EARTHFLIP", 0.0) > 0.0 { -1.0 } else { 1.0 };
    let mut w = V3::zeros();
    if env("EARTHV", 1.0) > 0.0 {
        w += v;
    }
    if env("EARTHH", 1.0) > 0.0 {
        w += h;
    }
    w *= env("EARTHSCALE", 1.0) * flip;
    if let Some(x) = extra {
        w += x;
    }
    let c = (v + h) * (env("EARTHCOR", 0.0) * flip);
    g.earth_w = w;
    g.earth_c = c;
    g.earth_on = w != V3::zeros() || c != V3::zeros();
    g.earth_jac = env("EARTHJAC", 0.0) > 0.0;
    eprintln!("EARTH: latitude {:?} north {:?} deg; gyroscope model rate (world) {:e} {:e} {:e} rad/s, Coriolis vector {:e} {:e} {:e} rad/s, derivatives {}", lat, north, w.x, w.y, w.z, c.x, c.y, c.z, g.earth_jac as i32);
}

/// (experiment of the transfer measurement) a synthetic rate added to the gyroscope samples of the tracks
/// file when it is read (the file is not touched; not applied to IMURAW samples):
///   GINJW="x,y,z"   a rate that is constant in the WORLD frame of a reference (rad/s): every sample gets
///                   R_ref(t)' W, R_ref the reference attitude (body to world) at the middle of the sample
///   GINJATT=<file>  the reference attitudes, lines "t[s] qw qx qy qz" in increasing time (slerp between lines, the
///                   first / last line held outside)
///   GINJB="x,y,z"   a rate that is constant in the BODY frame (rad/s): what a bias is
fn gyro_inject(d: &mut Data, stamp: &[f64]) -> Result<(), i32> {
    let (wv, bv) = (env_v3("GINJW"), env_v3("GINJB"));
    if wv.is_none() && bv.is_none() {
        return Ok(());
    }
    let mut att: Vec<(f64, [f64; 4])> = Vec::new();
    if wv.is_some() {
        let path = match env_str("GINJATT") {
            Some(p) => p,
            None => {
                eprintln!("GINJW needs GINJATT (reference attitudes)");
                return Err(1);
            }
        };
        let txt = std::fs::read_to_string(&path).unwrap_or_default();
        for ln in txt.lines() {
            let v: Vec<f64> = ln.split_whitespace().take(5).map_while(|t| t.parse::<f64>().ok()).collect();
            if v.len() == 5 {
                att.push((v[0], [v[1], v[2], v[3], v[4]]));
            }
        }
        if att.len() < 2 {
            eprintln!("GINJATT: {} holds no attitudes", path);
            return Err(1);
        }
    }
    let at = |t: f64| -> M3 {
        let k = att.partition_point(|e| e.0 <= t);
        let q = if k == 0 {
            att[0].1
        } else if k >= att.len() {
            att[att.len() - 1].1
        } else {
            let (a, b) = (&att[k - 1], &att[k]);
            let u = (t - a.0) / (b.0 - a.0).max(1e-12);
            let mut qb = b.1;
            let mut dot = a.1[0] * qb[0] + a.1[1] * qb[1] + a.1[2] * qb[2] + a.1[3] * qb[3];
            if dot < 0.0 {
                dot = -dot;
                for x in qb.iter_mut() {
                    *x = -*x;
                }
            }
            let (s0, s1) = if dot > 0.999999 {
                (1.0 - u, u)
            } else {
                let th = dot.min(1.0).acos();
                (((1.0 - u) * th).sin() / th.sin(), (u * th).sin() / th.sin())
            };
            [s0 * a.1[0] + s1 * qb[0], s0 * a.1[1] + s1 * qb[1], s0 * a.1[2] + s1 * qb[2], s0 * a.1[3] + s1 * qb[3]]
        };
        quat_normalized_matrix(&[q[0] as Real, q[1] as Real, q[2] as Real, q[3] as Real])
    };
    let (mut n, mut outside) = (0usize, 0usize);
    for i in 1..stamp.len().min(d.imu.len()) {
        let seg: f64 = d.imu[i].iter().map(|m| m.dt).sum();
        let mut t = stamp[i] - seg;
        for im in d.imu[i].iter_mut() {
            let tm = t + 0.5 * im.dt;
            if let Some(w) = wv {
                if tm < att[0].0 || tm > att[att.len() - 1].0 {
                    outside += 1;
                }
                im.w += at(tm).transpose() * w;
            }
            if let Some(b) = bv {
                im.w += b;
            }
            t += im.dt;
            n += 1;
        }
    }
    eprintln!("GINJ: synthetic gyroscope rate added to {} samples: world-fixed {:?}, body-fixed {:?} rad/s; {} reference attitudes, {} samples outside their time range", n, wv.map(|v| [v.x, v.y, v.z]), bv.map(|v| [v.x, v.y, v.z]), att.len(), outside);
    Ok(())
}

/// GATEORACLE=<trajectory, one row per frame: t p(3) qw qx qy qz ...> (test): the outliers are decided beforehand with
/// a reference trajectory. Every point is triangulated from all its observations with the reference poses
/// (extrinsics: factory, or per frame from GATEORACLEEXT, rows t th0 ta0 th1 ta1); an observation whose residual
/// exceeds GATEORACLETHR (3.5) is removed.
fn gate_oracle(d: &Data, gv: &str, nt: usize, next_id: usize, nobs: i64, all_obs: &mut [Vec<Ob>], last_fr: &mut [i32]) -> Result<(), i32> {
    let mut refs: Vec<Nav> = Vec::new();
    let txt = std::fs::read_to_string(gv).unwrap_or_default();
    for ln in txt.lines() {
        let v: Vec<f64> = ln.split_whitespace().take(8).map_while(|t| t.parse::<f64>().ok()).collect();
        let v: Vec<Real> = v.iter().map(|&x| x as Real).collect();
        if v.len() == 8 {
            let mut x = Nav::default();
            x.p = V3::new(v[1], v[2], v[3]);
            x.r = quat_normalized_matrix(&[v[4], v[5], v[6], v[7]]);
            refs.push(x);
        }
    }
    if refs.len() < nt {
        eprintln!("GATEORACLE: {} poses for {} frames", refs.len(), nt);
        return Err(1);
    }
    let mut e_r: Vec<[M3; 2]> = vec![[d.rc[0], d.rc[1]]; nt];
    let mut e_t: Vec<[V3; 2]> = vec![[d.tc[0], d.tc[1]]; nt];
    if let Some(ev) = env_str("GATEORACLEEXT") {
        let txt = std::fs::read_to_string(ev).unwrap_or_default();
        let mut i = 0;
        for ln in txt.lines() {
            if i >= nt {
                break;
            }
            let r: Vec<f64> = ln.split_whitespace().take(13).map_while(|t| t.parse::<f64>().ok()).collect();
            let r: Vec<Real> = r.iter().map(|&x| x as Real).collect();
            if r.len() < 13 {
                continue;
            }
            for k in 0..2 {
                e_r[i][k] = d.rc[k] * exp_r(&V3::new(r[1 + 6 * k], r[2 + 6 * k], r[3 + 6 * k]));
                e_t[i][k] = d.tc[k] + V3::new(r[4 + 6 * k], r[5 + 6 * k], r[6 + 6 * k]);
            }
            i += 1;
        }
    }
    let thr = env("GATEORACLETHR", 3.5);
    let mut by_id: Vec<Vec<(usize, usize)>> = vec![Vec::new(); next_id]; // (frame, index in the frame)
    for i in 0..nt {
        for k in 0..all_obs[i].len() {
            by_id[all_obs[i][k].id as usize].push((i, k));
        }
    }
    let obs_ref: &[Vec<Ob>] = all_obs;
    let work = |id: usize| -> Vec<(usize, usize)> {
        let ob = &by_id[id];
        let n = ob.len();
        if n < 3 {
            return Vec::new();
        }
        let mut usev = vec![true; n];
        let mut res = vec![0.0; n];
        let resid = |x: &V3, k: usize| -> Option<V2> {
            let i = ob[k].0;
            let o = &obs_ref[i][ob[k].1];
            let q = e_r[i][o.cam].transpose() * (refs[i].r.transpose() * (x - refs[i].p) - e_t[i][o.cam]);
            if !(q.z > 1e-4 * q.norm()) {
                return None;
            }
            Some(d.cam.project(&q, None) - o.z)
        };
        for round in 0..3 {
            let mut a = M3::zeros();
            let (mut b, mut ws, mut c0) = (V3::zeros(), V3::zeros(), V3::zeros());
            let mut nu = 0;
            for k in 0..n {
                if !usev[k] {
                    continue;
                }
                let i = ob[k].0;
                let o = &obs_ref[i][ob[k].1];
                let c = refs[i].p + refs[i].r * e_t[i][o.cam];
                let w = (refs[i].r * e_r[i][o.cam] * d.cam.unproject(&o.z)).normalize();
                let pw = M3::identity() - w * w.transpose();
                a += pw;
                b += pw * c;
                ws += w;
                if nu == 0 {
                    c0 = c;
                }
                nu += 1;
            }
            if nu < 2 {
                break;
            }
            let lu = FullPivLu3::new(&a);
            let mut p = if lu.rcond() > 1e-7 { lu.solve(&b) } else { c0 + 1e3 * ws.normalize() };
            for _ in 0..6 {
                // Gauss-Newton on the reprojection error, Huber weights
                let mut h = M3::zeros();
                let mut gr = V3::zeros();
                for k in 0..n {
                    if !usev[k] {
                        continue;
                    }
                    let r = match resid(&p, k) {
                        Some(r) => r,
                        None => continue,
                    };
                    let mut j = M23::zeros();
                    let hh = 1e-4 * (p - c0).norm().max(1.0);
                    let mut ok = true;
                    let mut rp = V2::zeros(); // (as the C++: a failed evaluation leaves the last value)
                    for ax in 0..3 {
                        let mut e = V3::zeros();
                        e[ax] = hh;
                        if ok {
                            match resid(&(p + e), k) {
                                Some(v) => rp = v,
                                None => ok = false,
                            }
                        }
                        j.set_column(ax, &((rp - r) / hh));
                    }
                    if !ok {
                        continue;
                    }
                    let w = if r.norm() > 1.5 { 1.5 / r.norm() } else { 1.0 };
                    h += w * j.transpose() * j;
                    gr += w * j.transpose() * r;
                }
                let add = crate::prec!(1e-9, 1e-5) * (h[(0, 0)] + h[(1, 1)] + h[(2, 2)]) + 1e-30;
                for ax in 0..3 {
                    h[(ax, ax)] += add;
                }
                let dp = Ldlt::new3(&h).solve3(&(-gr));
                if !(dp[0].is_finite() && dp[1].is_finite() && dp[2].is_finite()) {
                    break;
                }
                p += dp;
            }
            let mut any = false;
            for k in 0..n {
                res[k] = match resid(&p, k) {
                    Some(r) => r.norm(),
                    None => 1e9,
                };
                if usev[k] && res[k] > thr && round < 2 {
                    usev[k] = false;
                    any = true;
                }
            }
            if !any {
                // (the last estimate decides: an observation dropped on the way may come back)
                for k in 0..n {
                    usev[k] = res[k] <= thr;
                }
                break;
            }
        }
        (0..n).filter(|&k| !usev[k]).map(|k| ob[k]).collect()
    };
    let removed: Vec<Vec<(usize, usize)>> = (0..next_id).into_par_iter().with_min_len(64).map(work).collect();
    let mut bad: Vec<Vec<bool>> = all_obs.iter().map(|v| vec![false; v.len()]).collect();
    let mut nbad = 0i64;
    for v in &removed {
        for &(i, k) in v {
            bad[i][k] = true;
            nbad += 1;
        }
    }
    for x in last_fr.iter_mut() {
        *x = -1;
    }
    for i in 0..nt {
        let mut keep = Vec::new();
        for k in 0..all_obs[i].len() {
            if !bad[i][k] {
                keep.push(all_obs[i][k]);
                last_fr[all_obs[i][k].id as usize] = i as i32;
            }
        }
        all_obs[i] = keep;
    }
    eprintln!("GATEORACLE: {} of {} observations removed ({} %), threshold {}", nbad, nobs, g6(100.0 * nbad as Real / nobs.max(1) as Real), g6(thr));
    Ok(())
}

/// `dump`: the same observations as a tracks file (normalized image coordinates), for fast.cpp with PHOTO=0
pub fn dump(run: &RealRun, tracks: &str, to: &str) -> std::io::Result<()> {
    let txt = String::from_utf8_lossy(&std::fs::read(tracks)?).into_owned();
    let mut o2 = std::io::BufWriter::new(std::fs::File::create(to)?);
    for ln in txt.lines() {
        if ln.starts_with("F ") {
            break;
        }
        if !ln.starts_with("C ") {
            writeln!(o2, "{}", ln)?;
        }
    }
    writeln!(o2, "C 2")?;
    let d = &run.d;
    for i in 0..run.stamp.len() {
        writeln!(o2, "F {} {} {}", g(run.stamp[i], 15), d.imu[i].len(), run.all_obs[i].len())?;
        for im in &d.imu[i] {
            writeln!(o2, "{} {} {}", g(im.dt, 15), row(im.w.as_slice(), 15), row(im.a.as_slice(), 15))?;
        }
        for o in &run.all_obs[i] {
            let m = d.cam.unproject(&o.z);
            writeln!(o2, "{} {} {} {}", o.id, o.cam, g(m.x / m.z, 15), g(m.y / m.z, 15))?;
        }
    }
    o2.flush()
}

/// one line of the trajectory file: t p q(wxyz) v ba bg, observations of the frame, points, gated, time so far (ms)
pub fn traj_line(t: f64, x: &Nav, nobs: usize, npts: usize, n_gate: i64, total: f64) -> String {
    let q = quat_of(&x.r);
    format!(
        "{} {} {} {} {} {} {} {} {} {} {} {} {}\n",
        g(t, 12),
        row(x.p.as_slice(), 12),
        g(q[0], 12),
        g(q[1], 12),
        g(q[2], 12),
        g(q[3], 12),
        row(x.v.as_slice(), 12),
        row(x.ba.as_slice(), 12),
        row(x.bg.as_slice(), 12),
        nobs,
        npts,
        n_gate,
        g(total, 12)
    )
}
