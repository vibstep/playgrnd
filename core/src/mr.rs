//! Matcher rigs and matcher observations: the reduced oracle of report/low_light_plan.md (section 1, return
//! pairs only, no chain pairs). Off by default: nothing here runs unless MR=1, and then only on the frames of the
//! match file.
//!
//! The match file (`MRSRC=file:<path>`, made off line by out/jobs/lp_mrfile.py from LoMa matches) holds
//!   Q <frame>                                        a query frame (the schedule: fixed by frame number)
//!   S <frame> <n>, n lines  i0 x0 y0 i1 x1 y1 c      the stereo matches of a query frame (key point i0 of camera 0,
//!                                                    i1 of camera 1, raw pixels of the two images, confidence)
//!   P <partner> <query> <cp> <cq> <n>, n lines  ip xp yp iq xq yq c   matches between camera cp of the partner
//!                                                    query frame and camera cq of the query frame
//! Pixels as LoMa gives them (raw fisheye image, first pixel centre at 0, 0), unprojected with the front end's
//! factory model (PHCAL) and taken to estimator coordinates as the front end does (`to_est`).
//!
//!   matcher rigs      a query frame is made a keyframe and, when it leaves, a historical keyrig (`HistRig::mr`)
//!                     unless a matcher rig of its cell stands (HISTRAD, HISTCELL); matcher rigs do not count among
//!                     the HISTN keyrigs, are not removed for having no points, and are at most MRN (the oldest one
//!                     not being observed goes first); HISTAGE / HISTFAR apply
//!   partners          at a query frame C: among the standing matcher rigs that the file pairs with C, those within
//!                     MRRAD m of C, at least MRGAPMIN s older and with mean optical axes within MRANG deg (the
//!                     filter's own poses); the MRHISTN nearest in viewing direction
//!   gates             per match: the ray seen in C within MRGATE px of the segment the partner's ray maps to for
//!                     distances 0.3 m to infinity (filter's poses, current extrinsics); per camera pair at least
//!                     MRMINH gate inliers and a share MRRATIO of the matches; then at most MRMAXP of them, spread
//!                     over a 6 x 4 grid of C's image, by confidence
//!   points            a matched key point of the partner rig that has no point yet becomes a point hosted in the rig
//!                     (its body chart; `Win::hist_anchor_px`): rows on the point and the camera extrinsics from its
//!                     pixel, and from the pixel of its stereo match in the other camera of the rig when the file has
//!                     one within MRSTGATE px of its epipolar curve (MRSTEREO=1); otherwise its inverse distance has a
//!                     prior of relative sd MRRHOSD around the two-view value of the match at the filter's poses. Its
//!                     identifier comes from the front end's allocator (`last_fr`, held at i32::MAX while the rig
//!                     stands); a key point matched again by a later query observes the same point. MRPHPTS=1: the
//!                     rig also keeps the photometric points of its frame as an ordinary keyrig does (default 0: none)
//!   observations      the match's pixel in C, weight SIGPX / MRSIG, attached to C at its own frame (delay 0: the
//!                     matches are taken as available at the query frame, the ceiling of a matcher thread); gated
//!                     after the solve like any observation (no HISTGATE exemption)
//!   MRLOG=<file>      one line per query
use crate::brk::Brk;
use crate::config::{env, env_str};
use crate::fmt::g6;
use crate::mat::*;
use crate::points::*;
use crate::Real;
use std::collections::{BTreeSet, HashMap};
use std::io::Write;

#[derive(Clone, Copy, Debug)]
pub struct MrMatch {
    pub ip: u32,
    pub up: V2,
    pub iq: u32,
    pub uq: V2,
    pub c: f32,
}

#[derive(Clone, Debug, Default)]
pub struct MrPair {
    pub cp: usize,
    pub cq: usize,
    pub m: Vec<MrMatch>,
}

#[derive(Clone, Copy, Debug, Default)]
pub struct MrOpts {
    pub on: bool,
    pub n: usize,
    pub rad: Real,
    pub gap_min: f64,
    pub ang: Real,
    pub histn: usize,
    pub gate: Real,
    pub min_h: usize,
    pub ratio: Real,
    pub max_p: usize,
    pub sig: Real,
    pub rho_sd: Real,
    pub stereo: bool,
    pub st_gate: Real,
    pub w: Real,
    pub ph_pts: bool,
}

#[derive(Clone, Debug, Default)]
pub struct MrStats {
    pub queries: i64,
    pub with_partner: i64,
    pub missing: i64,
    pub pairs_tried: i64,
    pub pairs_ok: i64,
    pub offered: i64,
    pub gate_in: i64,
    pub obs: i64,
    pub new_pts: i64,
    pub new_stereo: i64,
    pub anchor_fail: i64,
    pub reobs: i64,
    pub rigs_adopted: i64,
    /// (the gate after the solve) matcher observations judged, sum of their squared whitened residuals, gated
    pub judged: i64,
    pub res2: f64,
    pub gated: i64,
}

/// (TRKLOG, MRAUTO) an exponentially smoothed value over time: time constant `tau` s; the first value is taken as is
#[derive(Clone, Copy, Debug, Default)]
pub struct Ema {
    pub v: f64,
    pub ok: bool,
    pub t: f64,
}
impl Ema {
    pub fn update(&mut self, x: f64, t: f64, tau: f64) {
        if !self.ok || !(tau > 0.0) {
            self.v = x;
            self.ok = true;
        } else {
            let a = 1.0 - (-(t - self.t).max(0.0) / tau).exp();
            self.v += a * (x - self.v);
        }
        self.t = t;
    }
}

/// (MRAUTO) the switch with hysteresis: off -> on when the value is below `thr`, on -> off when it is above
/// `hys` x `thr`
pub fn mr_hyst(on: bool, v: f64, thr: f64, hys: f64) -> bool {
    if on {
        !(v > hys * thr)
    } else {
        v < thr
    }
}

/// (TRKLOG, MRAUTO) the track-length statistic and the switch of the matcher rigs on it. Per frame (`trk_frame`, from
/// `add_frame` after the front end, before `mr_deliver`): the mean age (frame id minus the front end's frame of
/// creation `PPt::born`, 0 for a point made in this frame) of the front end's photometric points observed in the
/// frame as delivered by the front end (before the solve and its gate), per camera 0 / 1 (a point once per camera
/// that observes it) and over both (a point once); left out: points found again in this frame (`re_now`: dormant
/// points, keyrig points), the auxiliary cameras, matcher points; a point found again earlier and tracked since
/// counts with its age since creation. Corner tracks (ids below the front end's `id0`, the tracks file): the mean
/// age since their first observation in a frame, a point once (reported only, not used by the switch). Each value is
/// smoothed (`Ema`, MRAUTOTAU) from MRAUTOTAU s after its first value on; the switch acts on the smoothed value over
/// both cameras (`mr_hyst`), not active while there is none.
#[derive(Clone, Debug, Default)]
pub struct Trk {
    /// statistic computed (TRKLOG > 0, or MRAUTO > 0 with MR=1)
    pub on: bool,
    pub log_n: i32,
    /// MRAUTO (frames; 0: the rigs are always active), MRAUTOTAU (s), MRAUTOHYS, MRAUTORIG
    pub thr: f64,
    pub tau: f64,
    pub hys: f64,
    pub keep_rigs: bool,
    /// smoothed: camera 0, camera 1, both, corners; the values of the last frame and their counts
    pub ema: [Ema; 4],
    pub last: [f64; 4],
    pub cnt: [usize; 4],
    pub t0: Option<f64>,
    /// the time of the first value of each (the smoothing starts `tau` s later)
    pub first: [Option<f64>; 4],
    /// the switch (the smoothed value over both cameras)
    pub active: bool,
    /// (MRAUTORIG=1) a query frame whose deliveries are suspended
    pub susp_fr: i32,
    /// corner track -> (first frame, last frame)
    corner: HashMap<i32, (i32, i32)>,
    /// frames active / not active, switched on / off, query frames with deliveries suspended (MRAUTORIG=1) /
    /// dropped from the schedule (MRAUTORIG=0)
    pub n_on: i64,
    pub n_off: i64,
    pub sw_on: i64,
    pub sw_off: i64,
    pub n_susp: i64,
    pub n_drop: i64,
    /// sum and count of the per-frame values (camera 0, 1, both, corners)
    pub sum: [f64; 4],
    pub nfr: [i64; 4],
}

#[derive(Default)]
pub struct Mr {
    pub o: MrOpts,
    /// (TRKLOG, MRAUTO) the track-length statistic and the switch
    pub trk: Trk,
    pub queries: BTreeSet<i32>,
    /// frame -> per camera: key index -> (pixel, key index in the other camera, pixel there)
    stereo: HashMap<i32, [HashMap<u32, (V2, u32, V2)>; 2]>,
    /// (partner, query) -> camera pairs
    pairs: HashMap<(i32, i32), Vec<MrPair>>,
    /// query -> partners in the file
    cands: HashMap<i32, Vec<i32>>,
    /// the matcher points, and (partner frame, camera, key index) -> point
    pub pts: BTreeSet<i32>,
    /// (hist_wants -> hist_adopt) the frame about to become a matcher rig, -1: none
    pub pending: i32,
    ptmap: HashMap<(i32, u8, u32), i32>,
    pub st: MrStats,
    log: Option<std::io::BufWriter<std::fs::File>>,
}

impl Mr {
    #[inline]
    pub fn is_query(&self, fid: i32) -> bool {
        self.o.on && self.queries.contains(&fid)
    }
    #[inline]
    pub fn is_pt(&self, id: i32) -> bool {
        self.o.on && self.pts.contains(&id)
    }
    fn read(&mut self, path: &str) -> Result<(), String> {
        let txt = std::fs::read_to_string(path).map_err(|e| format!("{}: {}", path, e))?;
        let mut it = txt.lines();
        let num = |s: Option<&str>| -> Result<f64, String> { s.ok_or("short line")?.parse::<f64>().map_err(|e| e.to_string()) };
        while let Some(line) = it.next() {
            let mut w = line.split_whitespace();
            match w.next() {
                Some("Q") => {
                    self.queries.insert(num(w.next())? as i32);
                }
                Some("S") => {
                    let f = num(w.next())? as i32;
                    let n = num(w.next())? as usize;
                    let mut s: [HashMap<u32, (V2, u32, V2)>; 2] = [HashMap::new(), HashMap::new()];
                    for _ in 0..n {
                        let l = it.next().ok_or("truncated S block")?;
                        let v: Vec<f64> = l.split_whitespace().map(|x| x.parse::<f64>().unwrap_or(f64::NAN)).collect();
                        if v.len() < 6 {
                            return Err("bad S line".into());
                        }
                        let (i0, u0, i1, u1) = (v[0] as u32, V2::new(v[1] as Real, v[2] as Real), v[3] as u32, V2::new(v[4] as Real, v[5] as Real));
                        s[0].insert(i0, (u0, i1, u1));
                        s[1].insert(i1, (u1, i0, u0));
                    }
                    self.stereo.insert(f, s);
                }
                Some("P") => {
                    let pf = num(w.next())? as i32;
                    let qf = num(w.next())? as i32;
                    let cp = num(w.next())? as usize;
                    let cq = num(w.next())? as usize;
                    let n = num(w.next())? as usize;
                    let mut m = Vec::with_capacity(n);
                    for _ in 0..n {
                        let l = it.next().ok_or("truncated P block")?;
                        let v: Vec<f64> = l.split_whitespace().map(|x| x.parse::<f64>().unwrap_or(f64::NAN)).collect();
                        if v.len() < 7 {
                            return Err("bad P line".into());
                        }
                        m.push(MrMatch { ip: v[0] as u32, up: V2::new(v[1] as Real, v[2] as Real), iq: v[3] as u32, uq: V2::new(v[4] as Real, v[5] as Real), c: v[6] as f32 });
                    }
                    self.pairs.entry((pf, qf)).or_default().push(MrPair { cp, cq, m });
                    let c = self.cands.entry(qf).or_default();
                    if !c.contains(&pf) {
                        c.push(pf);
                    }
                }
                Some(_) | None => {}
            }
        }
        Ok(())
    }
    pub fn logln(&mut self, s: String) {
        if let Some(l) = self.log.as_mut() {
            let _ = writeln!(l, "{}", s);
        }
    }
}

/// error of a match (px, at focal `fx`): the ray `rb` seen in camera B against the segment the ray `ra` of camera A
/// maps to for inverse distances 0 .. 1 / 0.3 m (p_B = R p_A + t); the inverse distance along `ra` at the best place
pub fn seg_err(ra: &V3, rb: &V3, r: &M3, t: &V3, fx: Real) -> (Real, Real) {
    const RHOMAX: Real = 1.0 / 0.3;
    let u = r * ra;
    let tn = t.norm();
    let mut rho: Real = 0.0;
    if tn >= 1e-4 {
        let (ut, tt) = (u.dot(t), tn * tn);
        let (bu, bt) = (rb.dot(&u), rb.dot(t));
        let mut det = tt - ut * ut;
        if det.abs() < 1e-12 {
            det = 1e-12;
        }
        let al = (bu * tt - bt * ut) / det;
        let be = (bt - bu * ut) / det;
        rho = if al > 1e-9 { be / al.max(1e-9) } else if be > 0.0 { RHOMAX } else { 0.0 };
        rho = rho.max(0.0).min(RHOMAX);
    }
    let v = (u + rho * t).normalize();
    (v.dot(rb).max(-1.0).min(1.0).acos() * fx, rho)
}

impl Brk {
    /// MR=1: options and the match file (from main, after `hist_setup`)
    pub fn mr_setup(&mut self) -> Result<(), i32> {
        let mut o = MrOpts { on: env("MR", 0.0) > 0.0, ..Default::default() };
        {
            // (TRKLOG, MRAUTO) the track-length statistic and the switch of the matcher rigs
            let t = &mut self.mr.trk;
            t.log_n = env("TRKLOG", 0.0) as i32;
            t.thr = f64::from(env("MRAUTO", 0.0)).max(0.0);
            t.tau = f64::from(env("MRAUTOTAU", 5.0));
            t.hys = f64::from(env("MRAUTOHYS", 1.2));
            t.keep_rigs = env("MRAUTORIG", 1.0) > 0.0;
            t.susp_fr = i32::MIN;
            if t.thr > 0.0 && !o.on {
                eprintln!("MRAUTO: without MR=1 it does nothing");
                t.thr = 0.0;
            }
            t.on = t.log_n > 0 || t.thr > 0.0;
            if t.thr > 0.0 {
                eprintln!(
                    "MRAUTO: matcher rigs active while the mean age of the photometric points (smoothed over {} s) is below {} frames, off again above {} frames; while not active: {}",
                    g6(t.tau as Real),
                    g6(t.thr as Real),
                    g6((t.hys * t.thr) as Real),
                    if t.keep_rigs { "query frames still become matcher rigs, deliveries suspended (MRAUTORIG=1)" } else { "query frames are not queries (MRAUTORIG=0)" }
                );
            }
        }
        if !o.on {
            return Ok(());
        }
        if !self.hist_on() {
            eprintln!("MR needs HIST=1 (matcher rigs are historical keyrigs)");
            return Err(1);
        }
        if self.w.hist.o.rehost {
            eprintln!("MR=1 is not supported with HISTREHOST=1");
            return Err(1);
        }
        o.n = env("MRN", 8.0) as usize;
        o.rad = env("MRRAD", 5.0);
        o.gap_min = f64::from(env("MRGAPMIN", 8.0));
        o.ang = env("MRANG", 60.0);
        o.histn = env("MRHISTN", 1.0) as usize;
        o.gate = env("MRGATE", 3.0);
        o.min_h = env("MRMINH", 50.0) as usize;
        o.ratio = env("MRRATIO", 0.3);
        o.max_p = env("MRMAXP", 150.0) as usize;
        o.sig = env("MRSIG", 0.9);
        o.rho_sd = env("MRRHOSD", 1.0);
        o.stereo = env("MRSTEREO", 1.0) > 0.0;
        o.st_gate = env("MRSTGATE", 2.0);
        o.w = env("SIGPX", 1.0) / o.sig;
        o.ph_pts = env("MRPHPTS", 0.0) > 0.0;
        let src = env_str("MRSRC").unwrap_or_default();
        let path = match src.strip_prefix("file:") {
            Some(p) => p.to_string(),
            None => {
                eprintln!("MR: MRSRC=file:<path> is needed (got {:?})", src);
                return Err(1);
            }
        };
        self.mr.o = o;
        self.mr.pending = -1;
        if let Err(e) = self.mr.read(&path) {
            eprintln!("MR: cannot read the match file: {}", e);
            return Err(1);
        }
        self.mr.log = env_str("MRLOG").and_then(|v| std::fs::File::create(v).ok()).map(std::io::BufWriter::new);
        let np: usize = self.mr.pairs.values().map(|v| v.iter().map(|p| p.m.len()).sum::<usize>()).sum();
        eprintln!(
            "MR: matcher rigs (at most {}), reduced oracle from {}: {} query frames, {} with stereo, {} partner pairs ({} matches); partners within {} m, {} s older, axes within {} deg, {} per query; gate {} px, >= {} inliers and {} of the matches, at most {} per camera pair; sigma {} px (weight {}), stereo {} ({} px), inverse distance sd {} x",
            o.n,
            path,
            self.mr.queries.len(),
            self.mr.stereo.len(),
            self.mr.pairs.len(),
            np,
            g6(o.rad),
            g6(o.gap_min as Real),
            g6(o.ang),
            o.histn,
            g6(o.gate),
            o.min_h,
            g6(o.ratio),
            o.max_p,
            g6(o.sig),
            g6(o.w),
            o.stereo as i32,
            g6(o.st_gate),
            g6(o.rho_sd)
        );
        Ok(())
    }

    /// estimator coordinates of a raw pixel of camera c (as the front end's `to_est`); None: no usable ray
    fn mr_est(&self, c: usize, px: &V2) -> Option<(V2, V3)> {
        let ray = self.ph.kb[c].unproj(px);
        if !(ray.z > 0.05 * ray.norm()) || !ray.iter().all(|v| v.is_finite()) {
            return None;
        }
        Some((self.w.cam.project(&V3::new(ray.x / ray.z, ray.y / ray.z, 1.0), None), ray.normalize()))
    }

    /// mean optical axis (world) of the two cameras at pose x
    fn mr_axis(&self, x: &crate::nav::Nav) -> V3 {
        let ez = V3::new(0.0, 0.0, 1.0);
        (x.r * (self.w.rc[0] * ez + self.w.rc[1] * ez)).normalize()
    }

    /// (from `add_frame`, after the front end) the matches of the query frame f with its partner rigs, as
    /// observations in f of points hosted in the rigs (made here when new)
    pub fn mr_deliver(&mut self, f: &Fr, obs: &mut Vec<Ob>) {
        if !self.mr.is_query(f.id) {
            return;
        }
        if self.mr.trk.susp_fr == f.id {
            // (MRAUTO, MRAUTORIG=1) not active: the query frame stays a matcher rig, nothing is delivered
            self.mr.trk.n_susp += 1;
            return;
        }
        let _t = crate::prof::Tic::new("a:mr");
        self.mr.st.queries += 1;
        let o = self.mr.o;
        let cands = self.mr.cands.get(&f.id).cloned().unwrap_or_default();
        let ax_q = self.mr_axis(&f.x);
        // standing matcher rigs that pass the rule, in or not in the file
        let mut want: Vec<(Real, usize)> = Vec::new();
        for (s, r) in self.w.hist.rigs.iter().enumerate() {
            if !r.alive || !r.mr {
                continue;
            }
            let ang = ax_q.dot(&self.mr_axis(&r.fr.x)).max(-1.0).min(1.0).acos().to_degrees();
            if (r.fr.x.p - f.x.p).norm() < o.rad && f.t - r.fr.t >= o.gap_min && ang < o.ang {
                if cands.contains(&r.fr.id) {
                    want.push((ang, s));
                } else {
                    self.mr.st.missing += 1;
                }
            }
        }
        want.sort_by(|a, b| a.0.partial_cmp(&b.0).unwrap_or(std::cmp::Ordering::Equal).then(a.1.cmp(&b.1)));
        want.truncate(o.histn);
        if want.is_empty() {
            self.mr.logln(format!("query {} t {} partners in file {} chosen none", f.id, crate::fmt::g(f.t, 12), cands.len()));
            return;
        }
        self.mr.st.with_partner += 1;
        let dl = self.w.dense_delta();
        let rho_def = self.w.cfg.rho0;
        let mut seen_c: BTreeSet<(i32, usize)> = BTreeSet::new();
        for (ang, slot) in want {
            let (pid, xp) = (self.w.hist.rigs[slot].fr.id, self.w.hist.rigs[slot].fr.x);
            let pairs = self.mr.pairs.get(&(pid, f.id)).cloned().unwrap_or_default();
            let mut line = format!("query {} t {} partner {} slot {} axes {} deg dist {} m:", f.id, crate::fmt::g(f.t, 12), pid, slot, g6(ang), g6((xp.p - f.x.p).norm()));
            for pr in &pairs {
                self.mr.st.pairs_tried += 1;
                let (cp, cq) = (pr.cp, pr.cq);
                // camera cp at the rig -> camera cq at the query
                let (rwp, rwq) = (xp.r * self.w.rc[cp], f.x.r * self.w.rc[cq]);
                let (op, oq) = (xp.p + xp.r * self.w.tc[cp], f.x.p + f.x.r * self.w.tc[cq]);
                let (rr, tt) = (rwq.transpose() * rwp, rwq.transpose() * (op - oq));
                let fx = self.ph.kb[cq].fx;
                let mut inl: Vec<(usize, V2, V3, V2, Real)> = Vec::new(); // (match, z_p, ray_p, z_q, rho)
                for (k, m) in pr.m.iter().enumerate() {
                    let (Some((zp, rp)), Some((zq, rq))) = (self.mr_est(cp, &m.up), self.mr_est(cq, &m.uq)) else {
                        continue;
                    };
                    let (e, rho) = seg_err(&rp, &rq, &rr, &tt, fx);
                    if e < o.gate {
                        inl.push((k, zp, rp, zq, rho));
                    }
                }
                self.mr.st.offered += pr.m.len() as i64;
                let ok = inl.len() >= o.min_h && (inl.len() as Real) >= o.ratio * pr.m.len() as Real;
                line.push_str(&format!(" {}{} {}/{}", cp, cq, inl.len(), pr.m.len()));
                if !ok {
                    continue;
                }
                self.mr.st.pairs_ok += 1;
                self.mr.st.gate_in += inl.len() as i64;
                // spread: 6 x 4 cells of the query image, by confidence, round robin
                let (wi, hi) = (2.0 * self.ph.kb[cq].cx + 1.0, 2.0 * self.ph.kb[cq].cy + 1.0);
                let mut cells: Vec<Vec<(f32, usize)>> = vec![Vec::new(); 24];
                for (j, (k, ..)) in inl.iter().enumerate() {
                    let u = pr.m[*k].uq;
                    let cx = ((u.x / wi * 6.0).floor() as i64).max(0).min(5) as usize;
                    let cy = ((u.y / hi * 4.0).floor() as i64).max(0).min(3) as usize;
                    cells[cy * 6 + cx].push((pr.m[*k].c, j));
                }
                for c in cells.iter_mut() {
                    c.sort_by(|a, b| b.0.partial_cmp(&a.0).unwrap_or(std::cmp::Ordering::Equal).then(a.1.cmp(&b.1)));
                }
                let mut pick: Vec<usize> = Vec::new();
                let mut round = 0;
                while pick.len() < o.max_p {
                    let mut any = false;
                    for c in &cells {
                        if round < c.len() && pick.len() < o.max_p {
                            pick.push(c[round].1);
                            any = true;
                        }
                    }
                    if !any {
                        break;
                    }
                    round += 1;
                }
                let (mut n_new, mut n_re, mut n_st) = (0, 0, 0);
                for j in pick {
                    let (k, zp, rp, zq, rho2) = inl[j];
                    let m = pr.m[k];
                    let key = (pid, cp as u8, m.ip);
                    let mut id = -1;
                    if let Some(&q) = self.mr.ptmap.get(&key) {
                        if self.pt.get(&q).map_or(false, |p| p.hh == slot as i32) {
                            id = q;
                        }
                    }
                    if id < 0 {
                        // a new point hosted in the rig, from the rig's own pixels
                        let mut obs_p = vec![Ob { id: 0, cam: cp, z: zp, w: o.w, gi: crate::calx::NOGZ, pi: crate::pls::NOPLS, rf: crate::timing::NORS, fid: pid, wm: None }];
                        let mut rho0 = if rho2 > 1e-3 && rho2 < 1.0 / 0.31 { rho2 } else { rho_def };
                        if o.stereo {
                            if let Some(&(_, i2, u2)) = self.mr.stereo.get(&pid).and_then(|s| s[cp].get(&m.ip)) {
                                let c2 = 1 - cp;
                                if let Some((z2, r2)) = self.mr_est(c2, &u2) {
                                    let rs = self.w.rc[c2].transpose() * self.w.rc[cp];
                                    let ts = self.w.rc[c2].transpose() * (self.w.tc[cp] - self.w.tc[c2]);
                                    let (e, rs_rho) = seg_err(&rp, &r2, &rs, &ts, self.ph.kb[c2].fx);
                                    let _ = i2;
                                    if e < o.st_gate {
                                        obs_p.push(Ob { id: 0, cam: c2, z: z2, w: o.w, gi: crate::calx::NOGZ, pi: crate::pls::NOPLS, rf: crate::timing::NORS, fid: pid, wm: None });
                                        if rs_rho > 1e-3 && rs_rho < 1.0 / 0.31 {
                                            rho0 = rs_rho;
                                        }
                                    }
                                }
                            }
                        }
                        rho0 = self.w.cfg.rho_min.max(self.w.cfg.rho_max.min(rho0));
                        let mut p = if obs_p.len() == 2 { self.w.hist_anchor_px(slot, &obs_p, rho0, o.rho_sd, true, &dl) } else { None };
                        let stereo = p.is_some();
                        if p.is_none() {
                            obs_p.truncate(1);
                            p = self.w.hist_anchor_px(slot, &obs_p, rho0, o.rho_sd, false, &dl);
                        }
                        let Some(mut p) = p else {
                            self.mr.st.anchor_fail += 1;
                            continue;
                        };
                        p.seen = f.id;
                        p.born = f.id;
                        id = self.last_fr.len() as i32;
                        self.last_fr.push(i32::MAX);
                        self.pt.insert(id, p);
                        self.mr.ptmap.insert(key, id);
                        self.mr.pts.insert(id);
                        self.mr.st.new_pts += 1;
                        self.mr.st.new_stereo += stereo as i64;
                        n_new += 1;
                        n_st += stereo as i32;
                    } else {
                        self.mr.st.reobs += 1;
                        n_re += 1;
                    }
                    if !seen_c.insert((id, cq)) {
                        continue;
                    }
                    obs.push(Ob { id, cam: cq, z: zq, w: o.w, gi: crate::calx::NOGZ, pi: crate::pls::NOPLS, rf: crate::timing::NORS, fid: -1, wm: None });
                    self.mr.st.obs += 1;
                }
                line.push_str(&format!(" (new {} stereo {} again {})", n_new, n_st, n_re));
            }
            self.mr.logln(line);
        }
    }

    /// (TRKLOG, MRAUTO; from `add_frame` after the front end, before `mr_deliver`) the track-length statistic of the
    /// frame f (`obs`: its observations so far, corner tracks and the front end's) and the switch of the matcher rigs
    pub fn trk_frame(&mut self, f: &Fr, obs: &[Ob]) {
        let (id0, mode) = (self.ph.id0, self.ph.mode);
        let (pp, re_now) = (&self.ph.pp, &self.ph.re_now);
        let t = &mut self.mr.trk;
        let t0 = *t.t0.get_or_insert(f.t);
        let (mut s, mut n) = ([0.0f64; 4], [0usize; 4]);
        let mut both: Vec<(i32, i32)> = Vec::new();
        let mut corn: Vec<i32> = Vec::new();
        for ob in obs {
            if mode == 0 || ob.id < id0 {
                corn.push(ob.id);
                continue;
            }
            if ob.cam >= 2 || re_now.contains(&ob.id) {
                continue;
            }
            if let Some(q) = pp.get(&ob.id) {
                let age = f.id - q.born;
                s[ob.cam] += f64::from(age);
                n[ob.cam] += 1;
                both.push((ob.id, age));
            }
        }
        both.sort_unstable();
        both.dedup_by_key(|a| a.0);
        for &(_, a) in &both {
            s[2] += f64::from(a);
        }
        n[2] = both.len();
        corn.sort_unstable();
        corn.dedup();
        for &id in &corn {
            let e = t.corner.entry(id).or_insert((f.id, f.id));
            e.1 = f.id;
            s[3] += f64::from(f.id - e.0);
        }
        n[3] = corn.len();
        if f.id % 200 == 0 {
            let fid = f.id;
            t.corner.retain(|_, e| fid - e.1 <= 100);
        }
        for k in 0..4 {
            t.cnt[k] = n[k];
            if n[k] > 0 {
                t.last[k] = s[k] / n[k] as f64;
                // (warm-up) at the first frames every point is young: the smoothing starts MRAUTOTAU s after the
                // first value (until then no smoothed value, the rigs not active)
                let t1 = *t.first[k].get_or_insert(f.t);
                if f.t - t1 >= t.tau {
                    t.ema[k].update(t.last[k], f.t, t.tau);
                }
                t.sum[k] += t.last[k];
                t.nfr[k] += 1;
            } else {
                t.last[k] = f64::NAN;
            }
        }
        t.susp_fr = i32::MIN;
        if t.thr > 0.0 {
            // (until the statistic has a value the rigs are not active)
            let was = t.active;
            if t.ema[2].ok {
                t.active = mr_hyst(t.active, t.ema[2].v, t.thr, t.hys);
            }
            t.sw_on += (!was && t.active) as i64;
            t.sw_off += (was && !t.active) as i64;
            if t.active {
                t.n_on += 1;
            } else {
                t.n_off += 1;
            }
            if !t.active && self.mr.o.on && self.mr.queries.contains(&f.id) {
                if t.keep_rigs {
                    t.susp_fr = f.id;
                } else {
                    // (MRAUTORIG=0) the frame is no query at all: not a forced keyframe, no matcher rig, no delivery
                    // (`is_query` is first asked for f after this point: slide, hist_wants, mr_deliver)
                    self.mr.queries.remove(&f.id);
                    t.n_drop += 1;
                }
            }
        }
        if t.log_n > 0 && f.id % t.log_n == 0 {
            let st = if t.thr > 0.0 {
                (t.active as i32).to_string()
            } else if self.mr.o.on {
                "1".to_string()
            } else {
                "-".to_string()
            };
            let v = |x: f64| if x.is_finite() { format!("{:.3}", x) } else { "nan".to_string() };
            let e = |m: &Ema| if m.ok { format!("{:.3}", m.v) } else { "nan".to_string() };
            eprintln!(
                "TRK {} t {:.3} cam0 {} {} cam1 {} {} both {} {} corner {} {} smooth {} {} {} {} mr {}",
                f.id,
                f.t - t0,
                v(t.last[0]),
                n[0],
                v(t.last[1]),
                n[1],
                v(t.last[2]),
                n[2],
                v(t.last[3]),
                n[3],
                e(&t.ema[0]),
                e(&t.ema[1]),
                e(&t.ema[2]),
                e(&t.ema[3]),
                st
            );
        }
    }

    /// the final log line
    pub fn mr_report(&mut self) {
        {
            let t = &self.mr.trk;
            if t.on {
                let m = |k: usize| g6((t.sum[k] / t.nfr[k].max(1) as f64) as Real);
                eprintln!(
                    "  TRK: mean age of the photometric points observed in a frame (frames; mean over {} frames): camera 0 {}, camera 1 {}, both {}; corner tracks {} ({} frames)",
                    t.nfr[2],
                    m(0),
                    m(1),
                    m(2),
                    m(3),
                    t.nfr[3]
                );
            }
            if t.thr > 0.0 {
                eprintln!(
                    "  MRAUTO: threshold {} frames (smoothing {} s, off above {}), MRAUTORIG={}: frames active {} not active {} (active {} %), switched on {} off {}, query frames with deliveries suspended {}, dropped from the schedule {}",
                    g6(t.thr as Real),
                    g6(t.tau as Real),
                    g6((t.hys * t.thr) as Real),
                    t.keep_rigs as i32,
                    t.n_on,
                    t.n_off,
                    g6((100.0 * t.n_on as f64 / (t.n_on + t.n_off).max(1) as f64) as Real),
                    t.sw_on,
                    t.sw_off,
                    t.n_susp,
                    t.n_drop
                );
            }
        }
        if !self.mr.o.on {
            return;
        }
        let s = &self.mr.st;
        eprintln!(
            "  MR: query frames {} (with a partner {}; partners wanted but not in the file {}), camera pairs tried {} accepted {}, matches offered {} gate inliers {}, observations {}, points made {} (stereo {}, anchoring failed {}), key points observed again {}, matcher rigs adopted {}",
            s.queries, s.with_partner, s.missing, s.pairs_tried, s.pairs_ok, s.offered, s.gate_in, s.obs, s.new_pts, s.new_stereo, s.anchor_fail, s.reobs, s.rigs_adopted
        );
        eprintln!(
            "  MR: after the solve: matcher observations judged {}, gated {} ({} %), rms of their whitened residuals {} (per axis {})",
            s.judged,
            s.gated,
            g6(100.0 * s.gated as Real / (s.judged.max(1)) as Real),
            g6((s.res2 / s.judged.max(1) as f64).sqrt() as Real),
            g6((s.res2 / (2 * s.judged.max(1)) as f64).sqrt() as Real)
        );
        if let Some(l) = self.mr.log.as_mut() {
            let _ = l.flush();
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn ema_first_value_and_time_constant() {
        let mut e = Ema::default();
        e.update(10.0, 100.0, 5.0);
        assert!(e.ok && e.v == 10.0);
        // after one time constant the step is 1 - 1/e of the difference
        e.update(0.0, 105.0, 5.0);
        assert!((e.v - 10.0 * (-1.0f64).exp()).abs() < 1e-12);
        // no time: no change; time backwards: no change
        let v = e.v;
        e.update(50.0, 105.0, 5.0);
        assert!(e.v == v);
        e.update(50.0, 90.0, 5.0);
        assert!(e.v == v);
        // tau 0: the value itself
        e.update(3.0, 91.0, 0.0);
        assert!(e.v == 3.0);
        // a constant input stays
        let mut c = Ema::default();
        for k in 0..100 {
            c.update(4.0, f64::from(k) * 0.1, 5.0);
        }
        assert!((c.v - 4.0).abs() < 1e-12);
    }

    #[test]
    fn hysteresis() {
        let (thr, hys) = (6.0, 1.2);
        // off: on only below the threshold
        assert!(!mr_hyst(false, 6.0, thr, hys));
        assert!(mr_hyst(false, 5.99, thr, hys));
        // on: stays on up to 1.2 x the threshold, off above
        assert!(mr_hyst(true, 7.0, thr, hys));
        assert!(mr_hyst(true, 7.19, thr, hys));
        assert!(!mr_hyst(true, 7.21, thr, hys));
        // (exactly at the bound: on stays on)
        assert!(mr_hyst(true, 1.5 * 4.0, 4.0, 1.5));
        // a sequence: 8 7 5.5 6.5 7.1 7.5 6.5 5.9
        let mut on = false;
        let mut seq = Vec::new();
        for v in [8.0, 7.0, 5.5, 6.5, 7.1, 7.5, 6.5, 5.9] {
            on = mr_hyst(on, v, thr, hys);
            seq.push(on);
        }
        assert_eq!(seq, vec![false, false, true, true, true, false, false, true]);
        // ratio 1: a plain threshold
        assert!(!mr_hyst(true, 6.01, thr, 1.0));
        assert!(mr_hyst(true, 6.0, thr, 1.0));
    }
}
