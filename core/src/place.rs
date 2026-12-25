//! Place rigs (PLACE=1, 2; off in the binary, PLACE=2 in the Aria profile): ties across a revisit that use the past only.
//!
//! A track of another front end (the "O" rows of the tracks file, e.g. SIFT) may be seen again minutes later. The
//! estimator cannot keep every point that might return (hold.rs counts what that would take), and it does not need
//! to: what ties the present to the past is the old RIG, not the old point. So the past is kept as a sparse set of
//! historical keyrigs ("place rigs": 6 pose scalars each in the dense block, hist.rs), and a point is made only at
//! the moment a row of the present says that it saw a feature of such a rig, from the rig's own pixel of that
//! feature (`Win::hist_anchor_px`, as the matcher rigs of mr.rs make their points). Nothing dormant is carried.
//!
//! The tracks file (written by a tracker that looks backwards only) says which frames are place frames and what
//! they saw, after the frame's block:
//!   K id cam x y sigma   a feature of this frame, which is thereby a place frame (every feature of the frame, with
//!                        or without a track; coordinates and sigma as an "O" row)
//!   D frame              the place rig made at that frame (index of its "F" block, from 0) is retired from here on
//!
//!   place frame       forced to be a keyframe; when it leaves the window it becomes a historical keyrig flagged
//!                     `HistRig::place`, with its K pixels (`HistRig::px`) and none of the frame's other points. Its
//!                     K pixels are the rig's alone: an "O" row of the same frame and identifier is not used as an
//!                     observation, so no pixel is counted twice.
//!   lifetime          a place rig is exempt from HISTAGE, HISTFAR, HISTN and the rule on keyrigs without points. It
//!                     goes when a "D" line names it, or as the oldest one beyond PLACEN (in both cases once none of
//!                     its points is being observed). PLACEWAIT=1 (off by default): a rig that a "D" line named and
//!                     that waits for its points does not count towards PLACEN. (Without it such a rig, which is
//!                     about to go, costs the OLDEST place rig its place, which the tracker still holds and thins
//!                     last; with it the count is above PLACEN while a rig waits.)
//!   tie               an "O" row of the newest frame whose identifier has no live point and is a K pixel of a
//!                     standing place rig at least PLACEGAP seconds older (the newest such rig; PLACEOLD=1, off by
//!                     default: the oldest, so that a track that runs through several place rigs ties the present
//!                     to the earliest of them that still stands; PLACEOLD=2: the same host, the groups below
//!                     counted on the newest such rig as without the switch): once at least
//!                     PLACEMIN identifiers of the frame point to the same rig (counting that rig's points that are
//!                     being observed), each makes a point hosted in the rig, in a chart fixed to its body: bearing
//!                     from the rig's pixel; inverse distance from the rig's two cameras when both saw the feature
//!                     (PLACESTEREO), else a prior of relative sd PLACERHOSD around the two-view value of rig pixel
//!                     and row at the present poses. The row is then an ordinary observation of a point of a keyrig:
//!                     a raw factor on (newest frame, rig pose, point). Candidates of a group that is too small are
//!                     not used in that frame.
//!   gate              such a point is exempt from the newest-frame gate for PLACEGATE frames after it is made
//!                     (0: never gated, negative: no exemption), as HISTGATE does for the points of keyrigs: after a
//!                     loop the disagreement with the prediction is the information.
//!   when it is lost   it goes like any point without observations (its rows are finished); HOLD (hold.rs) with a
//!                     short HOLDT bridges detection gaps. A later row of the same identifier makes a new point from
//!                     the rig's pixel.
//!   PLACE=2           only tie rows are used: every other "O" row is dropped (the filter is the one without the
//!                     "O" rows, plus the ties). PLACE=1: the other "O" rows are ordinary observations.
//!   the reader        with PLACE the identifiers of "O" and "K" rows are never split by GAPMAX, and `last_fr` is
//!                     the newest frame seen so far (as with HOLD): nothing of the file's future is used.
//!
//! What it approximates: the rig-side pixel has no intrinsics columns and no row-time shift (as mr.rs), and it is
//! the pixel as the factory model made it unless PLACEINTR=1 (off by default) moves it to the intrinsics estimated
//! when the point is made, and PLACEPLS=1 (off by default) gives it the parasitic-light shift of its frame when the
//! rig is made (found 2026-12-24: with the focal estimate 0.9 px above the factory value the two ends of
//! a tie disagree by 0.5 px in the mean where the rig's pixels lie on one side of the image); the points
//! of one rig are independent given the rig's pose; a feature seen by one camera of the rig starts from a depth that
//! the present poses give.
//! PLACELOG=<file>: one line per frame that makes points. With OBSUSE=<file> (the use log, photo/mod.rs) the tie
//! log <file>.tie is written: one line per point made, with the tracks file's identifier and the rig's pixel(s) used.
use crate::brk::Brk;
use crate::config::{env, env_str};
use crate::fmt::g6;
use crate::mat::*;
use crate::points::*;
use crate::Real;
use std::collections::{BTreeMap, BTreeSet, HashMap};
use std::io::Write;

/// a "K" row: a feature of a place frame (identifier of the reader, camera, whitened image point, weight)
#[derive(Clone, Copy, Debug)]
pub struct KRow {
    pub id: i32,
    pub cam: usize,
    pub z: V2,
    pub w: Real,
}

#[derive(Default)]
pub struct PlaceStats {
    pub frames: i64,
    pub adopted: i64,
    pub not_adopted: i64,
    pub k_px: i64,
    pub retired: i64,
    pub capped: i64,
    pub reserved: i64,
    pub dropped: i64,
    pub cand: i64,
    pub small: i64,
    pub fail: i64,
    pub new_pts: i64,
    pub new_stereo: i64,
    pub again: i64,
    pub obs: i64,
    pub fr_tie: i64,
    pub age_sum: f64,
    pub age_max: f64,
    /// points made by the age of their rig: under 30 s, 30 to 120 s, beyond
    pub by_age: [i64; 3],
    pub sum_rigs: i64,
    pub max_rigs: usize,
    pub n_fr: i64,
}

#[derive(Default)]
pub struct Place {
    pub on: bool,
    pub mode: i32,
    /// per identifier of the reader: it comes from "O" or "K" rows
    pub ok: Vec<bool>,
    /// per frame of the file: its "K" rows; the place frames its "D" lines retire
    pub k_rows: Vec<Vec<KRow>>,
    pub drops: Vec<Vec<i32>>,
    /// per identifier: the identifier as the tracks file writes it (io.rs; for the tie log)
    pub file_id: Vec<i32>,
    pub n_max: usize,
    /// PLACEWAIT: a retired rig that waits for its points does not count towards `n_max`
    pub wait_free: bool,
    pub gap: f64,
    /// PLACEOLD: a tie's point is hosted in the OLDEST standing place rig that holds its identifier (default: the newest
    /// one at least `gap` older)
    /// (2: the same host, but the groups of PLACEMIN are counted on the newest such rig, as without the switch)
    pub host_old: u8,
    pub min_n: usize,
    /// PLACEINTR: the rig's pixel of a new point is moved to the current intrinsics (as every observation of a frame is)
    pub intr: bool,
    /// PLACEPLS: the rig's pixels get the parasitic-light shift of their frame (pls.rs) when the rig is made, as the
    /// observations of a frame do
    pub pls: bool,
    pub gate: i32,
    pub rho_sd: Real,
    pub stereo: bool,
    /// (hist_wants -> hist_adopt) the frame about to become a place rig, -1: none
    pub pending: i32,
    /// place frames retired by a "D" line
    pub retired: BTreeSet<i32>,
    /// identifier -> the standing place rigs that hold it (slot, frame of the rig), oldest first
    by_id: HashMap<i32, Vec<(usize, i32)>>,
    /// the points hosted in place rigs (made here, alive)
    pub pts: BTreeSet<i32>,
    /// (rig frame, identifier) of every point made, to count the pixels used again
    made: BTreeSet<(i32, i32)>,
    pub st: PlaceStats,
    log: Option<std::io::BufWriter<std::fs::File>>,
}

impl Place {
    /// from the environment and the reader (`ok`, `k_rows`, `drops`: empty without PLACE)
    pub fn setup(ok: Vec<bool>, k_rows: Vec<Vec<KRow>>, drops: Vec<Vec<i32>>) -> Place {
        let mode = env("PLACE", 0.0) as i32;
        if mode <= 0 {
            return Place { pending: -1, ..Default::default() };
        }
        let p = Place {
            on: true,
            mode,
            ok,
            k_rows,
            drops,
            n_max: env("PLACEN", 32.0).max(0.0) as usize,
            wait_free: env("PLACEWAIT", 0.0) > 0.0,
            gap: f64::from(env("PLACEGAP", 30.0)),
            host_old: (env("PLACEOLD", 0.0).max(0.0) as u8).min(2),
            min_n: env("PLACEMIN", 8.0).max(1.0) as usize,
            intr: env("PLACEINTR", 0.0) > 0.0,
            pls: env("PLACEPLS", 0.0) > 0.0,
            gate: env("PLACEGATE", 20.0) as i32,
            rho_sd: env("PLACERHOSD", 1.0),
            stereo: env("PLACESTEREO", 1.0) > 0.0,
            pending: -1,
            log: env_str("PLACELOG").and_then(|v| std::fs::File::create(v).ok()).map(std::io::BufWriter::new),
            ..Default::default()
        };
        let nk: usize = p.k_rows.iter().map(|v| v.len()).sum();
        eprintln!(
            "PLACE: {} place frames in the tracks file ({} \"K\" rows, {} \"D\" lines), at most {} place rigs (PLACEN); a tie needs a rig at least {} s older (PLACEGAP) and {} identifiers of the frame on one rig (PLACEMIN); inverse-distance prior {} x (PLACERHOSD), stereo {}; gate exemption {} frames (PLACEGATE); {}",
            p.k_rows.iter().filter(|v| !v.is_empty()).count(),
            nk,
            p.drops.iter().map(|v| v.len()).sum::<usize>(),
            p.n_max,
            g6(p.gap as Real),
            p.min_n,
            g6(p.rho_sd),
            p.stereo as i32,
            p.gate,
            if p.mode >= 2 { "PLACE=2: only tie rows are used, the other \"O\" rows are dropped" } else { "PLACE=1: the other \"O\" rows are ordinary observations" }
        );
        if p.host_old > 0 {
            eprintln!(
                "PLACE: a tie's point is hosted in the oldest standing place rig that holds its identifier, not the newest one at least PLACEGAP older (PLACEOLD={}: {})",
                p.host_old,
                if p.host_old >= 2 { "the PLACEMIN groups are counted on the newest such rig, as without the switch" } else { "the PLACEMIN groups are counted on the host" }
            );
        }
        if p.intr {
            eprintln!("PLACE: the rig's pixel of a new point is moved to the current intrinsics, as the observations of a frame are (PLACEINTR=1); without it the pixel stays as the factory model made it");
        }
        if p.pls {
            eprintln!("PLACE: the pixels of a place rig get the parasitic-light shift of their frame when the rig is made, rotation part only (PLACEPLS=1; nothing without PLS)");
        }
        if p.wait_free {
            eprintln!("PLACE: a place rig retired by a \"D\" line that waits for its points does not count towards PLACEN (PLACEWAIT=1)");
        }
        p
    }
    /// frame `fid` of the file is a place frame
    #[inline]
    pub fn is_frame(&self, fid: i32) -> bool {
        self.on && fid >= 0 && (fid as usize) < self.k_rows.len() && !self.k_rows[fid as usize].is_empty()
    }
    /// the point `id` is hosted in a place rig
    #[inline]
    pub fn is_pt(&self, id: i32) -> bool {
        self.on && self.pts.contains(&id)
    }
    #[inline]
    fn is_o(&self, id: i32) -> bool {
        id >= 0 && (id as usize) < self.ok.len() && self.ok[id as usize]
    }
    fn logln(&mut self, s: String) {
        if let Some(l) = self.log.as_mut() {
            let _ = writeln!(l, "{}", s);
        }
    }
}

/// (unit-testable) which place rigs go when more than `n_max` stand: the oldest first. `rigs`: (time, slot) of the
/// standing place rigs; returns the slots to retire
pub(crate) fn over_cap(rigs: &[(f64, usize)], n_max: usize) -> Vec<usize> {
    let mut v: Vec<(f64, usize)> = rigs.to_vec();
    v.sort_by(|a, b| a.0.partial_cmp(&b.0).unwrap_or(std::cmp::Ordering::Equal).then(a.1.cmp(&b.1)));
    let over = v.len().saturating_sub(n_max);
    v[..over].iter().map(|x| x.1).collect()
}

/// (unit-testable) the standing place rigs that count towards the cap: `rigs` (time, slot, a "D" line retired it and
/// it waits for its points); with `wait_free` the waiting ones do not count
pub(crate) fn cap_counted(rigs: &[(f64, usize, bool)], wait_free: bool) -> Vec<(f64, usize)> {
    rigs.iter().filter(|r| !(wait_free && r.2)).map(|r| (r.0, r.1)).collect()
}

/// (unit-testable) the groups of tie candidates that may make points: `cand` (slot, identifier) of the frame, one per
/// identifier; `live[slot]` the points of that rig being observed; a group counts with at least `min_n` of both
pub(crate) fn groups_ok(cand: &[(usize, i32)], live: &BTreeMap<usize, usize>, min_n: usize) -> BTreeSet<usize> {
    let mut n: BTreeMap<usize, usize> = BTreeMap::new();
    for (s, _) in cand {
        *n.entry(*s).or_insert(0) += 1;
    }
    n.into_iter().filter(|(s, c)| c + live.get(s).copied().unwrap_or(0) >= min_n).map(|(s, _)| s).collect()
}

impl Brk {
    /// PLACE needs the historical keyrigs (from main, after `hist_setup`)
    pub fn place_check(&self) -> Result<(), i32> {
        if !self.place.on {
            return Ok(());
        }
        if !self.hist_on() {
            eprintln!("PLACE needs HIST=1 (place rigs are historical keyrigs)");
            return Err(1);
        }
        if self.w.hist.o.rehost {
            eprintln!("PLACE is not supported with HISTREHOST=1");
            return Err(1);
        }
        if self.w.cfg.eager {
            eprintln!("PLACE: EAGER needs to know where a track ends; not with PLACE");
            return Err(1);
        }
        Ok(())
    }
    /// the newest standing place rig that holds `id` and is at least PLACEGAP older than t (PLACEOLD=1: the oldest)
    fn place_rig_of(&self, id: i32, t: f64) -> Option<usize> {
        self.place_rig_by(id, t, self.place.host_old > 0)
    }
    /// the oldest (`oldest`) or the newest standing place rig that holds `id` and is at least PLACEGAP older than t
    fn place_rig_by(&self, id: i32, t: f64, oldest: bool) -> Option<usize> {
        let v = self.place.by_id.get(&id)?;
        let ok = |&&(s, fid): &&(usize, i32)| {
            let r = &self.w.hist.rigs[s];
            r.alive && r.place && r.fr.id == fid && t - r.fr.t >= self.place.gap
        };
        if oldest {
            v.iter().find(ok).map(|x| x.0)
        } else {
            v.iter().rev().find(ok).map(|x| x.0)
        }
    }
    /// (from `hist_adopt`) the keyrig `slot` was made of a place frame: it takes the frame's K pixels
    pub fn place_adopted(&mut self, slot: usize) {
        let fid = self.w.hist.rigs[slot].fr.id;
        let rows = std::mem::take(&mut self.place.k_rows[fid as usize]);
        // (the frame stays a place frame for `is_frame`: one row is put back below)
        let mut px: BTreeMap<i32, Vec<Ob>> = BTreeMap::new();
        // (PLACEPLS) the shift of pls.rs for a pixel of this frame, at the state the frame leaves with; the point has
        // no depth yet: the rotation part (as a frame's observation of a point without one)
        let shift = self.place.pls && self.w.pls.on;
        let tab = if shift && self.w.pls.int > 0 { self.w.pls_tab(fid, &self.w.hist.rigs[slot].fr.x) } else { crate::rs::RsTab::default() };
        let (mut n_sh, mut c_sum, mut c_max) = (0i64, 0.0f64, 0.0f64);
        for k in &rows {
            let e = px.entry(k.id).or_default();
            if e.iter().any(|o| o.cam == k.cam) {
                continue;
            }
            let mut z = k.z;
            if shift && self.w.pls.cams[k.cam] {
                let f = &self.w.hist.rigs[slot].fr;
                let o = Ob { id: k.id, cam: k.cam, z: k.z, w: k.w, gi: crate::calx::NOGZ, pi: crate::pls::NOPLS, rf: crate::timing::NORS, fid, wm: None };
                let en = self.w.pls_entry(k.cam, &k.z, k.w);
                let (c, _, _, _, _) = self.w.pls_eval(f, &f.x, &tab, &o, &en, None);
                if c[0].is_finite() && c[1].is_finite() {
                    z -= c;
                    let cn = f64::from(c.norm() * self.w.pls.px_z);
                    n_sh += 1;
                    c_sum += cn;
                    c_max = c_max.max(cn);
                }
            }
            e.push(Ob { id: 0, cam: k.cam, z, w: k.w, gi: crate::calx::NOGZ, pi: crate::pls::NOPLS, rf: crate::timing::NORS, fid, wm: None });
        }
        if shift {
            self.place.logln(format!("rig {} slot {}: {} pixels shifted (PLACEPLS), mean {} px, largest {} px", fid, slot, n_sh, g6((c_sum / (n_sh.max(1) as f64)) as Real), g6(c_max as Real)));
        }
        for id in px.keys() {
            self.place.by_id.entry(*id).or_default().push((slot, fid));
        }
        self.place.st.adopted += 1;
        self.place.st.k_px += px.values().map(|v| v.len() as i64).sum::<i64>();
        self.place.k_rows[fid as usize] = rows.into_iter().take(1).collect();
        self.w.hist.rigs[slot].px = px;
        if crate::viz::on() {
            // (VIZREC) the place rig and its key pixels for the viewer (read only)
            crate::viz::rig(self, slot);
        }
    }
    /// (from `hist_drop`) the place rig `slot` goes: its pixels and its entries in the table
    pub fn place_dropped(&mut self, slot: usize) {
        let fid = self.w.hist.rigs[slot].fr.id;
        let px = std::mem::take(&mut self.w.hist.rigs[slot].px);
        for id in px.keys() {
            if let Some(v) = self.place.by_id.get_mut(id) {
                v.retain(|x| *x != (slot, fid));
                if v.is_empty() {
                    self.place.by_id.remove(id);
                }
            }
        }
        self.w.hist.rigs[slot].place = false;
    }
    /// (from `hist_manage`) the place rigs that go now: those a "D" line retired, then the oldest beyond PLACEN. A rig
    /// whose points are being observed waits (its points and their rows on the frames would go with it).
    pub fn place_retire(&mut self) {
        if !self.place.on {
            return;
        }
        let mut busy: BTreeSet<usize> = BTreeSet::new();
        for p in self.pt.values() {
            if p.hh >= 0 && !p.refs.is_empty() {
                busy.insert(p.hh as usize);
            }
        }
        let gone: Vec<usize> = self.w.hist.rigs.iter().enumerate().filter(|(s, r)| r.alive && r.place && !busy.contains(s) && self.place.retired.contains(&r.fr.id)).map(|(s, _)| s).collect();
        for s in gone {
            self.hist_drop(s, 3);
            self.place.st.retired += 1;
        }
        let rigs: Vec<(f64, usize, bool)> = self.w.hist.rigs.iter().enumerate().filter(|(_, r)| r.alive && r.place).map(|(s, r)| (r.fr.t, s, self.place.retired.contains(&r.fr.id))).collect();
        for s in over_cap(&cap_counted(&rigs, self.place.wait_free), self.place.n_max) {
            if busy.contains(&s) {
                continue;
            }
            self.hist_drop(s, 3);
            self.place.st.capped += 1;
        }
        let n = self.w.hist.rigs.iter().filter(|r| r.alive && r.place).count();
        let st = &mut self.place.st;
        st.sum_rigs += n as i64;
        st.max_rigs = st.max_rigs.max(n);
        st.n_fr += 1;
    }
    /// (from `add_frame`, after the front end) the "O" rows of the new frame f: the rows of a place frame's own K
    /// pixels are taken out, the rows that tie f to a place rig make their points, and with PLACE=2 every other
    /// "O" row without a live point is dropped
    pub fn place_intake(&mut self, f: &Fr, obs: &mut Vec<Ob>) {
        if !self.place.on {
            return;
        }
        let _t = crate::prof::Tic::new("a:place");
        let fid = f.id;
        if fid >= 0 && (fid as usize) < self.place.drops.len() {
            let d = std::mem::take(&mut self.place.drops[fid as usize]);
            self.place.retired.extend(d);
        }
        {
            let pt = &self.pt;
            self.place.pts.retain(|id| pt.contains_key(id));
        }
        let kset: BTreeSet<i32> = if self.place.is_frame(fid) {
            self.place.st.frames += 1;
            self.place.k_rows[fid as usize].iter().map(|k| k.id).collect()
        } else {
            BTreeSet::new()
        };
        let mode2 = self.place.mode >= 2;
        let mut keep = vec![true; obs.len()];
        // tie candidates: identifier -> rig; the rows of each
        let mut cslot: BTreeMap<i32, usize> = BTreeMap::new();
        let (mut n_res, mut n_drop) = (0i64, 0i64);
        for (j, o) in obs.iter().enumerate() {
            if !self.place.is_o(o.id) {
                continue;
            }
            if kset.contains(&o.id) {
                keep[j] = false;
                n_res += 1;
                continue;
            }
            if self.pt.contains_key(&o.id) {
                // a live point (ordinary, or hosted in a rig): an observation of it
                self.place.st.obs += self.place.pts.contains(&o.id) as i64;
                continue;
            }
            if let Some(s) = cslot.get(&o.id).copied().or_else(|| self.place_rig_of(o.id, f.t)) {
                cslot.insert(o.id, s);
            } else if mode2 {
                keep[j] = false;
                n_drop += 1;
            }
        }
        self.place.st.reserved += n_res;
        self.place.st.cand += cslot.len() as i64;
        if !cslot.is_empty() {
            // the rig on which an identifier is counted for PLACEMIN: its host, or (PLACEOLD=2) the newest eligible rig
            let by_newest = self.place.host_old >= 2;
            let gslot: BTreeMap<i32, usize> = if by_newest { cslot.iter().map(|(id, s)| (*id, self.place_rig_by(*id, f.t, false).unwrap_or(*s))).collect() } else { BTreeMap::new() };
            let mut live: BTreeMap<usize, usize> = BTreeMap::new();
            for id in &self.place.pts {
                if let Some(p) = self.pt.get(id) {
                    if p.hh >= 0 && !p.refs.is_empty() {
                        let s = if by_newest { self.place_rig_by(*id, f.t, false).unwrap_or(p.hh as usize) } else { p.hh as usize };
                        *live.entry(s).or_insert(0) += 1;
                    }
                }
            }
            let cand: Vec<(usize, i32)> = cslot.iter().map(|(id, s)| (if by_newest { gslot[id] } else { *s }, *id)).collect();
            let good = groups_ok(&cand, &live, self.place.min_n);
            let dl = self.w.dense_delta();
            let rho_def = self.w.cfg.rho0;
            let (rho_sd, stereo_on) = (self.place.rho_sd, self.place.stereo);
            // per rig: candidates, made (two cameras, one camera), failed
            let mut per: BTreeMap<usize, [i64; 5]> = BTreeMap::new();
            let mut made: BTreeSet<i32> = BTreeSet::new();
            for (id, slot) in cslot.iter() {
                let e = per.entry(*slot).or_insert([0; 5]);
                e[0] += 1;
                if !good.contains(if by_newest { &gslot[id] } else { slot }) {
                    e[4] += 1;
                    continue;
                }
                let rig = &self.w.hist.rigs[*slot];
                let Some(px) = rig.px.get(id) else { continue };
                // (PLACEINTR) the rig's pixels were made with the factory model; the rows of the frames are at the
                // current intrinsics: without the shift the two ends of a tie use two focal lengths
                let px_now: Vec<Ob>;
                let px: &[Ob] = if self.place.intr {
                    px_now = px
                        .iter()
                        .map(|o| {
                            let mut o = o.clone();
                            o.z = self.w.x.shift_now(&self.w.cam, o.cam, &o.z);
                            o
                        })
                        .collect();
                    &px_now
                } else {
                    px
                };
                let xp = rig.fr.x;
                // the first row of the identifier in this frame, for the two-view inverse distance
                let Some(o) = obs.iter().find(|o| o.id == *id) else { continue };
                let cp = px[0].cam;
                let rp = self.w.cam.unproject(&px[0].z).normalize();
                let rq = self.w.cam.unproject(&o.z).normalize();
                let (rwp, rwq) = (xp.r * self.w.rc[cp], f.x.r * self.w.rc[o.cam]);
                let (op, oq) = (xp.p + xp.r * self.w.tc[cp], f.x.p + f.x.r * self.w.tc[o.cam]);
                let (_, rho2) = crate::mr::seg_err(&rp, &rq, &(rwq.transpose() * rwp), &(rwq.transpose() * (op - oq)), 1.0);
                let mut rho0 = if rho2 > 1e-3 && rho2 < 1.0 / 0.31 { rho2 } else { rho_def };
                let mut p: Option<Pt> = None;
                let mut st2 = false;
                if stereo_on && px.len() >= 2 && px[1].cam != cp {
                    let c2 = px[1].cam;
                    let r2 = self.w.cam.unproject(&px[1].z).normalize();
                    let rs = self.w.rc[c2].transpose() * self.w.rc[cp];
                    let ts = self.w.rc[c2].transpose() * (self.w.tc[cp] - self.w.tc[c2]);
                    let (_, rs_rho) = crate::mr::seg_err(&rp, &r2, &rs, &ts, 1.0);
                    let r0 = if rs_rho > 1e-3 && rs_rho < 1.0 / 0.31 { rs_rho } else { rho0 };
                    let r0 = self.w.cfg.rho_min.max(self.w.cfg.rho_max.min(r0));
                    p = self.w.hist_anchor_px(*slot, &px[..2], r0, rho_sd, true, &dl);
                    st2 = p.is_some();
                }
                if p.is_none() {
                    rho0 = self.w.cfg.rho_min.max(self.w.cfg.rho_max.min(rho0));
                    p = self.w.hist_anchor_px(*slot, &px[..1], rho0, rho_sd, false, &dl);
                }
                let Some(mut p) = p else {
                    e[3] += 1;
                    continue;
                };
                p.seen = fid;
                p.born = fid;
                let age = f.t - rig.fr.t;
                let rfid = rig.fr.id;
                if crate::photo::obs_use_on() {
                    // (OBSUSE, the tie log: what a batch needs to make this point again, see photo/mod.rs)
                    let c2 = if st2 { px[1].cam as i32 } else { -1 };
                    let fi = self.place.file_id.get(*id as usize).copied().unwrap_or(-1);
                    crate::photo::obs_tie_write(&format!("{} {} {} {} {} {}", fid, id, fi, rfid, cp, c2));
                }
                if crate::viz::on() {
                    // (VIZREC) the tie for the viewer: the pixels of the feature in the place rig (read only)
                    let fi = self.place.file_id.get(*id as usize).copied().unwrap_or(-1);
                    crate::viz::tie(*id, rfid, cp, px[0].z, if st2 { Some((px[1].cam, px[1].z)) } else { None }, fi);
                }
                self.pt.insert(*id, p);
                made.insert(*id);
                e[if st2 { 1 } else { 2 }] += 1;
                let st = &mut self.place.st;
                st.new_pts += 1;
                st.new_stereo += st2 as i64;
                st.age_sum += age;
                st.age_max = st.age_max.max(age);
                st.by_age[if age < 30.0 { 0 } else if age < 120.0 { 1 } else { 2 }] += 1;
                if !self.place.made.insert((rfid, *id)) {
                    self.place.st.again += 1;
                }
            }
            for id in &made {
                // (a new point under an identifier that may have died earlier: its record starts again)
                self.dead.remove(id);
                self.strikes.remove(id);
                self.fstrikes.remove(id);
                self.heal.remove(id);
                self.place.pts.insert(*id);
            }
            // the rows of the candidates that made no point are not used in this frame
            for (j, o) in obs.iter().enumerate() {
                if keep[j] && cslot.contains_key(&o.id) {
                    if made.contains(&o.id) {
                        self.place.st.obs += 1;
                    } else {
                        keep[j] = false;
                    }
                }
            }
            let mut line = format!("frame {} t {}:", fid, crate::fmt::g(f.t, 12));
            for (s, e) in &per {
                let r = &self.w.hist.rigs[*s];
                line.push_str(&format!(" rig {} slot {} age {} dist {} cand {} live {} made {}+{} failed {}{}", r.fr.id, s, g6((f.t - r.fr.t) as Real), g6((r.fr.x.p - f.x.p).norm()), e[0], live.get(s).copied().unwrap_or(0), e[1], e[2], e[3], if e[4] < e[0] { "" } else { " (too few)" }));
                self.place.st.small += e[4];
                self.place.st.fail += e[3];
            }
            if !made.is_empty() {
                self.place.st.fr_tie += 1;
            }
            self.place.logln(line);
        }
        self.place.st.dropped += n_drop;
        if keep.iter().any(|k| !*k) {
            let mut j = 0;
            obs.retain(|_| {
                j += 1;
                keep[j - 1]
            });
        }
    }
    /// the final log line
    pub fn place_report(&mut self) {
        if !self.place.on {
            return;
        }
        let st = &self.place.st;
        eprintln!(
            "  PLACE: place frames {} (became place rigs {}, {} pixels; retired by the file {}, by PLACEN {}), standing per slide mean {} max {}; \"O\" rows of a place frame's own pixels not used {}, rows dropped by PLACE=2 {}; tie candidates {} (in groups too small {}, anchoring failed {}), points made {} (from two cameras {}; the same rig pixel again {}), by the rig's age: under 30 s {}, 30-120 s {}, beyond {} (mean {} s, largest {} s); frames that made points {}, observations of points of place rigs {}",
            st.frames,
            st.adopted,
            st.k_px,
            st.retired,
            st.capped,
            g6((st.sum_rigs as f64 / st.n_fr.max(1) as f64) as Real),
            st.max_rigs,
            st.reserved,
            st.dropped,
            st.cand,
            st.small,
            st.fail,
            st.new_pts,
            st.new_stereo,
            st.again,
            st.by_age[0],
            st.by_age[1],
            st.by_age[2],
            g6((st.age_sum / st.new_pts.max(1) as f64) as Real),
            g6(st.age_max as Real),
            st.fr_tie,
            st.obs
        );
        if let Some(l) = self.place.log.as_mut() {
            let _ = l.flush();
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    #[test]
    fn cap_takes_the_oldest() {
        let rigs = vec![(5.0, 0), (1.0, 3), (9.0, 1), (3.0, 2)];
        assert!(over_cap(&rigs, 4).is_empty());
        assert!(over_cap(&rigs, 9).is_empty());
        assert_eq!(over_cap(&rigs, 2), vec![3, 2]);
        assert_eq!(over_cap(&rigs, 0), vec![3, 2, 0, 1]);
        assert!(over_cap(&[], 0).is_empty());
    }
    #[test]
    fn a_waiting_rig_and_the_cap() {
        // three place rigs, at most two; the one of t = 5 was retired by a "D" line and waits for its points
        let rigs = vec![(5.0, 0, true), (1.0, 3, false), (9.0, 1, false)];
        // as the tree does it: all three count, the oldest (slot 3) goes
        assert_eq!(over_cap(&cap_counted(&rigs, false), 2), vec![3]);
        // PLACEWAIT: the waiting one does not count, nobody goes
        assert!(over_cap(&cap_counted(&rigs, true), 2).is_empty());
        // and with a third rig that is not waiting the oldest goes as before
        let rigs = vec![(5.0, 0, false), (1.0, 3, false), (9.0, 1, false)];
        assert_eq!(over_cap(&cap_counted(&rigs, true), 2), vec![3]);
    }
    #[test]
    fn groups_need_the_minimum() {
        let cand = vec![(0, 10), (0, 11), (0, 12), (2, 20), (2, 21), (5, 30)];
        let mut live: BTreeMap<usize, usize> = BTreeMap::new();
        // three candidates on rig 0: enough at 3, not at 4
        assert_eq!(groups_ok(&cand, &live, 3).into_iter().collect::<Vec<_>>(), vec![0]);
        assert!(groups_ok(&cand, &live, 4).is_empty());
        // the points of a rig that are being observed count with its candidates
        live.insert(5, 3);
        live.insert(2, 1);
        assert_eq!(groups_ok(&cand, &live, 4).into_iter().collect::<Vec<_>>(), vec![5]);
        assert_eq!(groups_ok(&cand, &live, 3).into_iter().collect::<Vec<_>>(), vec![0, 2, 5]);
        // a rig with live points and no candidate makes nothing
        live.insert(7, 9);
        assert!(!groups_ok(&cand, &live, 1).contains(&7));
    }
    #[test]
    fn place_frames_and_identifiers() {
        let k = KRow { id: 2, cam: 0, z: V2::zeros(), w: 1.0 };
        let p = Place { on: true, ok: vec![false, false, true], k_rows: vec![vec![], vec![k], vec![]], ..Default::default() };
        assert!(!p.is_frame(0) && p.is_frame(1) && !p.is_frame(2) && !p.is_frame(3) && !p.is_frame(-1));
        assert!(p.is_o(2) && !p.is_o(1) && !p.is_o(3) && !p.is_o(-1));
        let off = Place { ok: vec![true], k_rows: vec![vec![k]], ..Default::default() };
        assert!(!off.is_frame(0) && !off.is_pt(0));
    }
}
