//! The strictly causal tracker with place rigs: what it decides about rig k uses only the images of rigs <= k and
//! the poses it has been given up to rig k. (The rules are those of an earlier prototype; what differs
//! is said at "differences".)
//!
//!   rigs            the two grey images of a frame, every `step`-th frame of the run (the caller's business: here a
//!                   rig has a number k, a frame and a time). Their features: `sift.rs`, with the unit ray of each.
//!   image part      (`image_part`: needs no pose and nothing of the tracker's state but the features of older rigs,
//!                   so it may be computed ahead, on another thread) the backward matches of rig k: the same camera
//!                   `lags` rigs back, the crossed pairs with rig k - 1, the stereo pair of rig k (`matcher.rs`).
//!   place rigs      rig k is a place rig when the pose has moved `pd` metres (path length) or turned `pa` radians
//!                   since the last place rig; none in the first `pstart` seconds after the first pose. At most `pn`
//!                   stand; beyond that the one with the smallest (path distance between its two neighbours) /
//!                   (path length since it + `ps0`) is retired, never the newest: sparser with age. After more than
//!                   `pose_gap` seconds without a pose, and when the caller says that the estimator started again
//!                   (`restart`), every standing place rig is retired.
//!   lattice rule    (`thin` = 1; off by default) the thinning above compares a place rig with its neighbours, so
//!                   one retirement changes the scores of two others, and near-ties of the score are decided by
//!                   centimetres of the pose: two runs of one recording end with different standing rigs. Here a
//!                   place rig's rank depends on nothing but its own time: its level is that of the coarsest tick
//!                   of the clock (multiples of `lt0` 2^l seconds) passed since the place rig before it (the first
//!                   after a start: the highest), and beyond `pn` the rig with the smallest
//!                   2^(`lg` level) / max(`la0`, age in s) goes, never the newest: about one rig per tick of level l
//!                   up to an age that grows as 2^(`lg` l), the same for every run. `ladmit` (default with the
//!                   rule): a rig that would rank below every standing one is not made a place rig at all (the
//!                   place rule asks again at the next rig), so place frames are made at the ticks that will last
//!                   and not every `pd` metres. `lnear`, `lboost`: a rig within `lnear` m of the present position
//!                   counts `lboost` levels higher (0: off). `lsync` (-1: off): only the first rig after a tick
//!                   of that level or a coarser one can be a place rig (the first after a start is exempt), so
//!                   that the place frames fall on the clock and not on the rig at which the place rule fired
//!                   (otherwise, until `pn` stand and the admission begins, they follow the path).
//!   vehicle rule    no place rig while the speed was above `vmax` within the last `vhold` seconds; speed at T =
//!                   |p(T) - p(T - `vwin`)| / time, over poses without a break (a gap over `vgap`, a restart).
//!                   (On a vehicle every frame is a new place, and a place frame costs the filter its points there.)
//!   revisits        every `rev`-th rig with a pose: the standing place rigs more than `minage` s older within `rad`
//!                   m, nearest first, at most `ncand`; the camera pairs with axes within `ang` rad; the matching
//!                   rule with the revisit's inlier count. No other old image is ever matched, so the tracker keeps
//!                   the features of the last max(`lags`) rigs and of the standing place rigs, nothing else.
//!                   `cand_ang` (off by default): the `ncand` are counted AFTER the angle test, so a place rig that
//!                   is near but seen from another side does not use up a candidate. `ncand_old` (0): besides them
//!                   the nearest rig(s) more than `oldage` s older, if not among them already (younger, nearer rigs
//!                   do not crowd out a return to an old place). `rev_old` (off by default): a feature that matches
//!                   in more than one of the revisited rigs takes the identifier of the oldest rig's match, not of
//!                   the match with the smallest descriptor distance (which favours the rig seen most alike, the
//!                   youngest).
//!   identifiers     a feature of rig k takes the identifier of its best backward match (revisit first, then stereo
//!                   partner, then the shortest lag; the descriptor distance breaks ties), at most one feature per
//!                   identifier and image; identifiers are never merged and never changed afterwards. Every feature
//!                   of a place rig has an identifier (a new one if it had no match).
//!   rows            "O": a feature of rig k whose identifier has at least 2 observations at rig k (`ties_only`: only
//!                   those whose identifier is a pixel of a standing place rig at least `minage` s older, the rows a
//!                   filter that uses ties alone can use). "K": every feature of a place rig. "D": a place rig is
//!                   retired at this rig.
//!
//! Differences from the prototype, on purpose: the vehicle rule is part of the place rule (there a filter over
//! the finished rows: a refused place still counted as a standing one); the pose of a standing place rig may be
//! renewed by the caller (`set_place_pose`: the filter's current estimate of the rig instead of the estimate made
//! when the rig was passed); `restart` also starts the `pstart` wait again.
use crate::matcher::{match_pair, pair_seed, ImgFeat, Link, MatchOpts};
use rayon::prelude::*;
use std::collections::{BTreeMap, HashMap, HashSet, VecDeque};
use std::sync::Arc;

pub type M3 = [[f64; 3]; 3];
pub type Feat2 = [Arc<ImgFeat>; 2];

#[derive(Clone, Debug)]
pub struct TrackOpts {
    pub lags: Vec<usize>,
    pub rev: usize,
    pub pd: f64,
    pub pa: f64,
    pub pn: usize,
    pub ps0: f64,
    pub minage: f64,
    pub rad: f64,
    pub ncand: usize,
    /// the candidates are counted after the view-angle test
    pub cand_ang: bool,
    /// a feature that matches in several revisited place rigs takes the identifier of the OLDEST rig's match (default:
    /// of the match with the smallest descriptor distance)
    pub rev_old: bool,
    /// besides the `ncand`: this many of the nearest rigs more than `oldage` s older
    pub ncand_old: usize,
    pub oldage: f64,
    pub pstart: f64,
    pub ang: f64,
    pub pose_gap: f64,
    /// vehicle rule (`vmax` <= 0: none)
    pub vmax: f64,
    pub vwin: f64,
    pub vhold: f64,
    pub vgap: f64,
    pub ties_only: bool,
    /// thinning: 0 by path spacing over age (`ps0`), 1 the lattice rule
    pub thin: u8,
    /// lattice rule: the finest tick (s), the age up to which a rig's rank does not fall (s), the exponent of the
    /// levels, the radius (m) and the levels of the bonus for rigs near the present position, admission
    pub lt0: f64,
    pub la0: f64,
    pub lg: f64,
    pub lnear: f64,
    pub lboost: f64,
    pub ladmit: bool,
    /// lattice rule: only the first rig after a tick of at least this level can be a place rig (-1: any rig)
    pub lsync: i32,
    pub m: MatchOpts,
}
/// the highest level of the lattice rule (the first place rig after a start)
pub const LAT_LMAX: i32 = 12;
impl Default for TrackOpts {
    fn default() -> Self {
        TrackOpts {
            lags: vec![1, 2, 3, 5, 10, 20, 40, 80, 160],
            rev: 1,
            pd: 3.0,
            pa: 0.6,
            pn: 32,
            ps0: 100.0,
            minage: 30.0,
            rad: 25.0,
            ncand: 2,
            cand_ang: false,
            rev_old: false,
            ncand_old: 0,
            oldage: 120.0,
            pstart: 5.0,
            ang: 0.8,
            pose_gap: 2.0,
            vmax: 2.0,
            vwin: 1.0,
            vhold: 60.0,
            vgap: 0.5,
            ties_only: true,
            thin: 0,
            lt0: 2.0,
            la0: 45.0,
            lg: 1.5,
            lnear: 0.0,
            lboost: 0.0,
            ladmit: true,
            lsync: -1,
            m: MatchOpts::default(),
        }
    }
}

/// position and attitude (body to world) of the device
#[derive(Clone, Copy, Debug)]
pub struct Pose {
    pub p: [f64; 3],
    pub r: M3,
}

/// the matches of one pair of images of rig k: the older image (rig, camera), the camera of rig k, the priority of
/// the pair (the lag in rigs; 1 for the crossed pairs; -0.5 the stereo pair of rig k, camera 0 -> 1; -1 a revisit)
#[derive(Clone, Debug)]
pub struct PairM {
    pub a_rig: usize,
    pub a_cam: u8,
    pub b_cam: u8,
    pub pri: f32,
    pub links: Vec<Link>,
}

/// what a rig needs before its poses: features and backward matches
pub struct ImagePart {
    pub k: usize,
    pub feat: Feat2,
    pub pairs: Vec<PairM>,
}

/// the pairs of rig k: (older rig, its camera, camera of rig k, priority)
pub fn lag_pairs(k: usize, lags: &[usize]) -> Vec<(usize, u8, u8, f32)> {
    let mut v = Vec::new();
    for c in 0..2u8 {
        for d in lags {
            if k >= *d {
                v.push((k - d, c, c, *d as f32));
            }
        }
    }
    if k >= 1 {
        v.push((k - 1, 1, 0, 1.0));
        v.push((k - 1, 0, 1, 1.0));
    }
    v.push((k, 0, 1, -0.5));
    v
}

/// The image part of rig k: its backward matches against the rigs of `older` (those the tracker still holds,
/// `Tracker::older_for`). A pure function of the features, computed in parallel over the pairs.
pub fn image_part(k: usize, feat: Feat2, older: &[(usize, Feat2)], o: &TrackOpts) -> ImagePart {
    let todo: Vec<(usize, u8, u8, f32)> = lag_pairs(k, &o.lags).into_iter().filter(|p| p.0 == k || older.iter().any(|x| x.0 == p.0)).collect();
    let pairs: Vec<PairM> = todo
        .par_iter()
        .map(|&(a_rig, a_cam, b_cam, pri)| {
            let fa: &ImgFeat = if a_rig == k { &feat[a_cam as usize] } else { &older.iter().find(|x| x.0 == a_rig).unwrap().1[a_cam as usize] };
            let links = match_pair(fa, &feat[b_cam as usize], false, pair_seed(2 * a_rig as u64 + u64::from(a_cam), 2 * k as u64 + u64::from(b_cam)), &o.m);
            PairM { a_rig, a_cam, b_cam, pri, links }
        })
        .collect();
    ImagePart { k, feat, pairs }
}

/// a row for the filter: the tracker's identifier, camera, feature of the image, pixel, size; (an "O" row) its
/// identifier is a pixel of a standing place rig at least `minage` older
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Row {
    pub id: i64,
    pub cam: u8,
    pub feat: u16,
    pub x: f32,
    pub y: f32,
    pub size: f32,
    pub tie: bool,
}

/// the rows of a rig; `d`: the frames of the place rigs retired at it
#[derive(Clone, Debug, Default, PartialEq)]
pub struct RigOut {
    pub o: Vec<Row>,
    pub k: Vec<Row>,
    pub d: Vec<i32>,
    pub is_place: bool,
}

#[derive(Clone, Debug, Default)]
pub struct TrackStats {
    pub rigs: u64,
    pub feats: u64,
    pub rigs_pose: u64,
    /// per lag (same camera): pairs, accepted, links
    pub lag: BTreeMap<usize, [u64; 3]>,
    pub cross: [u64; 3],
    pub stereo: [u64; 3],
    pub rev: [u64; 3],
    pub places: u64,
    pub retired: u64,
    pub resets: u64,
    pub veh_refused: u64,
    /// (lattice rule) rigs the place rule chose that were not admitted
    pub lat_refused: u64,
    /// (lattice rule, `lsync`) rigs the place rule chose that were not the first after a tick
    pub lat_offtick: u64,
    pub o_all: u64,
    pub o_tie: u64,
    pub k_rows: u64,
    /// "O" rows after a gap of more than 30 s of their identifier
    pub o_gap30: u64,
}

/// a place rig for the log: rig, frame, time, path length there, the rig it was retired at (-1: standing), its level
/// (lattice rule; 0 without)
#[derive(Clone, Copy, Debug)]
pub struct PlaceLog {
    pub k: usize,
    pub frame: i32,
    pub t: f64,
    pub s: f64,
    pub retired_at: i64,
    pub lev: i32,
}

/// a revisit pair for the log: rig, place rig, camera, camera of the place rig, inliers (0: refused), distance,
/// angle between the two cameras' axes, age of the place rig
#[derive(Clone, Copy, Debug)]
pub struct RevLog {
    pub k: usize,
    pub place: usize,
    pub cam: u8,
    pub cam_place: u8,
    pub inl: usize,
    pub dist: f64,
    pub ang: f64,
    pub age: f64,
}

struct RigRec {
    frame: i32,
    t: f64,
    feat: Feat2,
    ids: [Vec<i64>; 2],
    pose: Option<Pose>,
    spath: f64,
    /// (a place rig, lattice rule) its level
    lev: i32,
}

pub struct Tracker {
    pub o: TrackOpts,
    rigs: BTreeMap<usize, RigRec>,
    last_k: Option<usize>,
    next_id: i64,
    /// per identifier: observations so far; time of its last "O" row (NaN: none)
    cnt: Vec<u32>,
    last_w: Vec<f64>,
    /// identifier -> the standing place rigs that hold it
    kheld: HashMap<i64, Vec<usize>>,
    /// standing place rigs, oldest first
    places: Vec<usize>,
    last_place: Option<usize>,
    /// the time of the rig before (lattice rule, `lsync`)
    last_t: Option<f64>,
    spath: f64,
    prev: Option<(usize, Option<[f64; 3]>)>,
    t_first_pose: Option<f64>,
    last_pose_t: Option<f64>,
    /// vehicle rule: the poses of the last `vwin` seconds (time, position, first of a run), the time of the newest,
    /// the next pose starts a run, the last time the speed was above `vmax`
    vpos: VecDeque<(f64, [f64; 3], bool)>,
    v_t: f64,
    v_break: bool,
    last_fast: Option<f64>,
    pub st: TrackStats,
    pub place_log: Vec<PlaceLog>,
    place_at: HashMap<usize, usize>,
    pub rev_log: Vec<RevLog>,
}

fn dist3(a: &[f64; 3], b: &[f64; 3]) -> f64 {
    ((a[0] - b[0]).powi(2) + (a[1] - b[1]).powi(2) + (a[2] - b[2]).powi(2)).sqrt()
}
/// (lattice rule) the level of the coarsest tick (multiples of `t0` 2^l) in (a, b]; -1: none
pub fn lat_level_between(a: f64, b: f64, t0: f64) -> i32 {
    let mut lev = -1;
    for l in 0..=LAT_LMAX {
        let w = t0 * f64::from(1u32 << l);
        if (b / w).floor() > (a / w).floor() {
            lev = l;
        } else {
            break;
        }
    }
    lev
}
pub fn mul3(a: &M3, b: &M3) -> M3 {
    let mut c = [[0.0; 3]; 3];
    for i in 0..3 {
        for j in 0..3 {
            c[i][j] = a[i][0] * b[0][j] + a[i][1] * b[1][j] + a[i][2] * b[2][j];
        }
    }
    c
}
/// the angle of the rotation a' b
pub fn rot_angle(a: &M3, b: &M3) -> f64 {
    let mut tr = 0.0;
    for i in 0..3 {
        for j in 0..3 {
            tr += a[i][j] * b[i][j];
        }
    }
    ((tr - 1.0) / 2.0).clamp(-1.0, 1.0).acos()
}

impl Tracker {
    pub fn new(o: TrackOpts) -> Tracker {
        Tracker {
            o,
            rigs: BTreeMap::new(),
            last_k: None,
            next_id: 0,
            cnt: Vec::new(),
            last_w: Vec::new(),
            kheld: HashMap::new(),
            places: Vec::new(),
            last_place: None,
            last_t: None,
            spath: 0.0,
            prev: None,
            t_first_pose: None,
            last_pose_t: None,
            vpos: VecDeque::new(),
            v_t: 0.0,
            v_break: true,
            last_fast: None,
            st: TrackStats::default(),
            place_log: Vec::new(),
            place_at: HashMap::new(),
            rev_log: Vec::new(),
        }
    }
    fn max_lag(&self) -> usize {
        self.o.lags.iter().cloned().max().unwrap_or(0)
    }
    fn new_id(&mut self, count: u32) -> i64 {
        let id = self.next_id;
        self.next_id += 1;
        self.cnt.push(count);
        self.last_w.push(f64::NAN);
        id
    }
    /// identifiers made so far
    pub fn n_ids(&self) -> i64 {
        self.next_id
    }
    /// the newest rig the tracker has taken
    pub fn last_rig(&self) -> Option<usize> {
        self.last_k
    }
    /// rigs whose features are kept (the lag window and the standing place rigs)
    pub fn n_kept(&self) -> usize {
        self.rigs.len()
    }
    /// the features of the rigs that the image part of rig k is matched against
    pub fn older_for(&self, k: usize) -> Vec<(usize, Feat2)> {
        let mut v: Vec<(usize, Feat2)> = Vec::new();
        for d in &self.o.lags {
            if k >= *d && !v.iter().any(|x| x.0 == k - d) {
                if let Some(r) = self.rigs.get(&(k - d)) {
                    v.push((k - d, r.feat.clone()));
                }
            }
        }
        v
    }
    /// the frames of the standing place rigs, oldest first
    pub fn standing(&self) -> Vec<i32> {
        self.places.iter().filter_map(|j| self.rigs.get(j).map(|r| r.frame)).collect()
    }
    /// the pose of the standing place rig made at `frame`, renewed (the estimator's current estimate of that rig)
    pub fn set_place_pose(&mut self, frame: i32, pose: Pose) {
        for j in &self.places {
            if let Some(r) = self.rigs.get_mut(j) {
                if r.frame == frame {
                    r.pose = Some(pose);
                    return;
                }
            }
        }
    }
    /// A pose of the device at time t (every frame, rig or not; None: no pose at that frame), for the vehicle rule
    pub fn note_pose(&mut self, t: f64, p: Option<[f64; 3]>) {
        let Some(p) = p else { return };
        let brk = self.v_break || self.vpos.back().map_or(true, |b| t - b.0 > self.o.vgap);
        self.v_break = false;
        self.vpos.push_back((t, p, brk));
        self.v_t = t;
        // one pose at or before t - vwin is kept, the older ones go
        while self.vpos.len() >= 2 && self.vpos[1].0 <= t - self.o.vwin {
            self.vpos.pop_front();
        }
        if self.o.vmax > 0.0 {
            if let Some(v) = self.speed() {
                if v > self.o.vmax {
                    self.last_fast = Some(t);
                }
            }
        }
    }
    /// speed at the newest pose: over the poses back to the last one at or before `vwin` earlier; None when there is
    /// none, or when a run of poses starts in between
    fn speed(&self) -> Option<f64> {
        let n = self.vpos.len();
        if n < 2 {
            return None;
        }
        let (t, p, _) = self.vpos[n - 1];
        let (t0, p0, _) = self.vpos[0];
        if t0 > t - self.o.vwin || self.vpos.iter().skip(1).any(|x| x.2) || !(t > t0) {
            return None;
        }
        Some(dist3(&p, &p0) / (t - t0))
    }
    /// the vehicle rule holds at the newest pose
    pub fn vehicle_hold(&self) -> bool {
        self.o.vmax > 0.0 && self.last_fast.map_or(false, |lf| self.v_t - lf <= self.o.vhold)
    }
    /// a pose at time t that is not a rig's (a frame the caller runs again after `restart`): the `pstart` wait
    /// counts from the first pose
    pub fn mark_pose(&mut self, t: f64) {
        if self.t_first_pose.is_none() {
            self.t_first_pose = Some(t);
        }
    }
    fn retire(&mut self, j: usize, at: i64) {
        self.places.retain(|x| *x != j);
        if let Some(r) = self.rigs.get(&j) {
            for c in 0..2 {
                for id in &r.ids[c] {
                    if *id < 0 {
                        continue;
                    }
                    if let Some(v) = self.kheld.get_mut(id) {
                        v.retain(|x| *x != j);
                        if v.is_empty() {
                            self.kheld.remove(id);
                        }
                    }
                }
            }
        }
        if let Some(i) = self.place_at.get(&j) {
            self.place_log[*i].retired_at = at;
        }
        if self.last_place == Some(j) {
            self.last_place = None;
        }
        self.st.retired += 1;
    }
    /// every standing place rig is retired; returns their frames. `again`: the estimator started again: the poses
    /// to come are in another frame of reference (path, speed window and the `pstart` wait start again)
    pub fn restart(&mut self, again: bool) -> Vec<i32> {
        let fr = self.standing();
        let at = self.last_k.map_or(-1, |k| k as i64);
        if !self.places.is_empty() {
            self.st.resets += 1;
        }
        for j in self.places.clone() {
            self.retire(j, at);
        }
        self.last_place = None;
        if again {
            self.prev = None;
            self.t_first_pose = None;
            self.last_pose_t = None;
            self.v_break = true;
            self.vpos.clear();
        }
        self.prune();
        fr
    }
    /// (lattice rule) the level of a place rig made at time t: the coarsest tick passed since the last place rig
    /// (-1: none); `LAT_LMAX` for the first after a start
    fn lat_level(&self, t: f64) -> i32 {
        let Some(t0) = self.last_place.and_then(|j| self.rigs.get(&j)).map(|r| r.t) else { return LAT_LMAX };
        lat_level_between(t0, t, self.o.lt0)
    }
    /// (lattice rule) the rank of a rig of level `lev` made at `t0`, at time t; `near`: within `lnear` of the
    /// present position
    fn lat_rank(&self, lev: i32, t0: f64, t: f64, near: bool) -> f64 {
        let l = f64::from(lev) + if near { self.o.lboost } else { 0.0 };
        (self.o.lg * l).exp2() / (t - t0).max(self.o.la0)
    }
    /// (lattice rule) the rank of the standing place rig j at time t, the device at `p`
    fn lat_rank_of(&self, j: usize, t: f64, p: Option<&[f64; 3]>) -> f64 {
        let Some(r) = self.rigs.get(&j) else { return 0.0 };
        let near = self.o.lnear > 0.0 && matches!((p, r.pose.as_ref()), (Some(p), Some(q)) if dist3(p, &q.p) < self.o.lnear);
        self.lat_rank(r.lev, r.t, t, near)
    }
    /// (lattice rule) the place rigs to retire while more than `pn` stand: the lowest rank first (of equals the
    /// oldest), never the newest
    fn thin_lat(&self, t: f64, p: Option<&[f64; 3]>) -> Vec<usize> {
        let mut pl = self.places.clone();
        let mut gone = Vec::new();
        while pl.len() > self.o.pn && pl.len() >= 3 {
            let (mut best, mut bi) = (f64::MAX, usize::MAX);
            for i in 0..pl.len() - 1 {
                let sc = self.lat_rank_of(pl[i], t, p);
                if bi == usize::MAX || sc < best {
                    best = sc;
                    bi = i;
                }
            }
            gone.push(pl.remove(bi));
        }
        gone
    }
    /// the place rigs to retire while more than `pn` stand
    fn thin(&self) -> Vec<usize> {
        let mut pl = self.places.clone();
        let mut gone = Vec::new();
        let sp = |j: usize| self.rigs.get(&j).map_or(0.0, |r| r.spath);
        let s_now = pl.last().map_or(0.0, |j| sp(*j));
        while pl.len() > self.o.pn && pl.len() >= 3 {
            let (mut best, mut bi) = (f64::MAX, usize::MAX);
            for i in 0..pl.len() - 1 {
                let lo = if i > 0 { sp(pl[i - 1]) } else { sp(pl[i]) - (sp(pl[i + 1]) - sp(pl[i])) };
                let sc = (sp(pl[i + 1]) - lo) / (s_now - sp(pl[i]) + self.o.ps0);
                if bi == usize::MAX || sc < best {
                    best = sc;
                    bi = i;
                }
            }
            gone.push(pl.remove(bi));
        }
        gone
    }
    /// the rigs that nothing will be matched against any more are dropped
    fn prune(&mut self) {
        let Some(k) = self.last_k else { return };
        let keep_from = (k + 1).saturating_sub(self.max_lag());
        let old: Vec<usize> = self.rigs.range(..keep_from).map(|(j, _)| *j).filter(|j| !self.places.contains(j)).collect();
        for j in old {
            self.rigs.remove(&j);
        }
    }

    /// the counters as text, for the logs
    pub fn summary(&self) -> String {
        let st = &self.st;
        let per = |a: u64, b: u64| if b > 0 { a as f64 / b as f64 } else { 0.0 };
        let mut s = format!("  rigs {} ({} with a pose), features {} ({:.1} per image), identifiers {}\n", st.rigs, st.rigs_pose, st.feats, per(st.feats, 2 * st.rigs), self.next_id);
        s += "  backward matches: pairs tried, accepted, links (per accepted pair)\n";
        let mut tot = [0u64; 3];
        let line = |name: String, e: &[u64; 3], tot: &mut [u64; 3]| {
            for i in 0..3 {
                tot[i] += e[i];
            }
            format!("    {:<12} {:>8} {:>8} {:>10} ({:.1})\n", name, e[0], e[1], e[2], per(e[2], e[1]))
        };
        for (d, e) in &st.lag {
            s += &line(format!("lag {}", d), e, &mut tot);
        }
        s += &line("crossed".to_string(), &st.cross, &mut tot);
        s += &line("stereo".to_string(), &st.stereo, &mut tot);
        let all = tot;
        s += &line("all".to_string(), &all, &mut [0; 3]);
        s += &line("revisits".to_string(), &st.rev, &mut [0; 3]);
        s += &format!(
            "  place rigs made {}, retired {}, standing {}; times all were given up {}; rigs refused by the vehicle rule {}\n",
            st.places,
            st.retired,
            self.places.len(),
            st.resets,
            st.veh_refused
        );
        if self.o.thin == 1 {
            s += &format!(
                "  lattice rule (tick {} s, flat to {} s, exponent {}, near {} m + {} levels, admission {}): rigs the place rule chose that were not admitted {}\n",
                self.o.lt0, self.o.la0, self.o.lg, self.o.lnear, self.o.lboost, self.o.ladmit as u8, st.lat_refused
            );
            if self.o.lsync >= 0 {
                s += &format!(
                    "  lattice rule: place frames only at the first rig after a tick of level {} or coarser; rigs the place rule chose that were off the ticks {}\n",
                    self.o.lsync, st.lat_offtick
                );
            }
        }
        s += &format!("  rows: \"O\" {} of which ties {} ({} after a gap of more than 30 s of their identifier), \"K\" {}\n", st.o_all, st.o_tie, st.o_gap30, st.k_rows);
        s
    }

    /// Rig k (numbers must increase; a rig at or before the last one is refused with empty rows): its image part,
    /// its frame and time, the pose of the device there if there is one, the cameras' rotations in the body.
    pub fn step(&mut self, ip: ImagePart, frame: i32, t: f64, pose: Option<Pose>, cam_r: &[M3; 2]) -> RigOut {
        let k = ip.k;
        let mut out = RigOut::default();
        if self.last_k.map_or(false, |l| k <= l) {
            return out;
        }
        let o = self.o.clone();
        let t_prev = self.last_t.replace(t);
        // ---- path length
        if let (Some((pk, Some(pp))), Some(px)) = (self.prev, pose.as_ref()) {
            if pk + 1 == k {
                self.spath += dist3(&pp, &px.p);
            }
        }
        self.prev = Some((k, pose.map(|x| x.p)));
        self.st.rigs += 1;
        self.st.rigs_pose += pose.is_some() as u64;
        self.st.feats += (ip.feat[0].n() + ip.feat[1].n()) as u64;
        // ---- the backward matches; statistics
        let mut res: Vec<PairM> = Vec::new();
        let mut stereo: Vec<Link> = Vec::new();
        for p in ip.pairs {
            let e = if p.pri < 0.0 {
                &mut self.st.stereo
            } else if p.a_cam != p.b_cam {
                &mut self.st.cross
            } else {
                self.st.lag.entry(k - p.a_rig).or_insert([0; 3])
            };
            e[0] += 1;
            e[1] += !p.links.is_empty() as u64;
            e[2] += p.links.len() as u64;
            if p.pri < 0.0 {
                stereo = p.links;
            } else {
                res.push(p);
            }
        }
        // ---- revisits: against the standing place rigs only
        if let (true, Some(px)) = (o.rev > 0 && k % o.rev.max(1) == 0, pose.as_ref()) {
            let mut cand: Vec<(f64, usize)> = Vec::new();
            for j in &self.places {
                if let Some(r) = self.rigs.get(j) {
                    if let Some(pj) = r.pose.as_ref() {
                        let d = dist3(&px.p, &pj.p);
                        if t - r.t > o.minage && d < o.rad {
                            cand.push((d, *j));
                        }
                    }
                }
            }
            cand.sort_by(|a, b| a.0.partial_cmp(&b.0).unwrap_or(std::cmp::Ordering::Equal));
            // (place rig, its camera, camera of rig k, distance, angle, age)
            let mut jobs: Vec<(usize, u8, u8, f64, f64, f64)> = Vec::new();
            // the nearest `ncand` (with `cand_ang`: of those with a camera pair within the angle), and the nearest
            // `ncand_old` more than `oldage` older where the former hold fewer
            let (mut n_near, mut n_old) = (0usize, 0usize);
            for (d, j) in &cand {
                let r = &self.rigs[j];
                let old = t - r.t > o.oldage;
                let as_near = n_near < o.ncand;
                if !as_near && !(old && n_old < o.ncand_old) {
                    if n_old >= o.ncand_old {
                        break;
                    }
                    continue;
                }
                let pj = r.pose.as_ref().unwrap();
                let n0 = jobs.len();
                for c in 0..2u8 {
                    for c2 in 0..2u8 {
                        let ang = rot_angle(&mul3(&px.r, &cam_r[c as usize]), &mul3(&pj.r, &cam_r[c2 as usize]));
                        if ang < o.ang {
                            jobs.push((*j, c2, c, *d, ang, t - r.t));
                        }
                    }
                }
                if jobs.len() > n0 || !o.cand_ang {
                    n_near += as_near as usize;
                    n_old += old as usize;
                }
            }
            let rigs = &self.rigs;
            let feat = &ip.feat;
            let found: Vec<Vec<Link>> = jobs
                .par_iter()
                .map(|&(j, c2, c, _, _, _)| match_pair(&rigs[&j].feat[c2 as usize], &feat[c as usize], true, pair_seed(2 * j as u64 + u64::from(c2), 2 * k as u64 + u64::from(c)), &o.m))
                .collect();
            for ((j, c2, c, d, ang, age), links) in jobs.into_iter().zip(found) {
                self.st.rev[0] += 1;
                self.st.rev[1] += !links.is_empty() as u64;
                self.st.rev[2] += links.len() as u64;
                self.rev_log.push(RevLog { k, place: j, cam: c, cam_place: c2, inl: links.len(), dist: d, ang, age });
                if !links.is_empty() {
                    // (`rev_old`: an older rig's pair first; ages are far below 1e6 s, so every revisit stays below -1
                    // and above -2: ahead of the stereo pair and the lags)
                    let pri = if o.rev_old { -1.0 - (age.max(0.0).min(999_000.0) * 1e-6) as f32 } else { -1.0 };
                    res.push(PairM { a_rig: j, a_cam: c2, b_cam: c, pri, links });
                }
            }
        }
        // ---- identifiers: each new feature takes the best candidate whose identifier is free in its image; a
        // better claim wins and the loser goes on to its next candidate
        let mut ids: [Vec<i64>; 2] = [vec![-1; ip.feat[0].n()], vec![-1; ip.feat[1].n()]];
        let kk = 2 * k as u64;
        for c in 0..2usize {
            let nf = ip.feat[c].n();
            // candidates per new feature: (priority, distance, older image, older feature), best first
            let mut cands: Vec<Vec<(f32, f32, u64, u16)>> = vec![Vec::new(); nf];
            for p in &res {
                if p.b_cam as usize != c {
                    continue;
                }
                let akey = 2 * p.a_rig as u64 + u64::from(p.a_cam);
                for l in &p.links {
                    cands[l.b as usize].push((p.pri, l.d, akey, l.a));
                }
            }
            if c == 1 {
                for l in &stereo {
                    cands[l.b as usize].push((-0.5, l.d, kk, l.a));
                }
            }
            for v in cands.iter_mut() {
                v.sort_by(|a, b| a.partial_cmp(b).unwrap_or(std::cmp::Ordering::Equal));
            }
            let mut order: Vec<(f32, f32, usize)> = (0..nf).filter(|fb| !cands[*fb].is_empty()).map(|fb| (cands[fb][0].0, cands[fb][0].1, fb)).collect();
            order.sort_by(|a, b| a.partial_cmp(b).unwrap_or(std::cmp::Ordering::Equal));
            let mut queue: Vec<usize> = order.iter().map(|x| x.2).collect();
            let mut pos = vec![0usize; nf];
            let mut taken: HashMap<i64, usize> = HashMap::new();
            let mut qi = 0;
            while qi < queue.len() {
                let fb = queue[qi];
                qi += 1;
                while pos[fb] < cands[fb].len() {
                    let (pri, dist, akey, fa) = cands[fb][pos[fb]];
                    let (arig, acam, fa) = ((akey / 2) as usize, (akey % 2) as usize, fa as usize);
                    let mut id = if arig == k { ids[acam][fa] } else { self.rigs.get(&arig).map_or(-1, |r| r.ids[acam][fa]) };
                    if arig == k && id < 0 {
                        // (a stereo partner without an identifier: nothing to inherit)
                        pos[fb] += 1;
                        continue;
                    }
                    if id < 0 {
                        id = self.new_id(1);
                        if let Some(r) = self.rigs.get_mut(&arig) {
                            r.ids[acam][fa] = id;
                        }
                    }
                    if let Some(&other) = taken.get(&id) {
                        let oc = cands[other][pos[other]];
                        if (pri, dist) < (oc.0, oc.1) {
                            taken.insert(id, fb);
                            ids[c][fb] = id;
                            ids[c][other] = -1;
                            pos[other] += 1;
                            queue.push(other);
                            break;
                        }
                        pos[fb] += 1;
                        continue;
                    }
                    taken.insert(id, fb);
                    ids[c][fb] = id;
                    break;
                }
            }
            if c == 1 {
                // a feature of camera 0 without an identifier whose stereo partner has one that is free in camera 0
                let mut have0: HashSet<i64> = ids[0].iter().filter(|x| **x >= 0).cloned().collect();
                for l in &stereo {
                    let id = ids[1][l.b as usize];
                    if ids[0][l.a as usize] < 0 && id >= 0 && !have0.contains(&id) {
                        ids[0][l.a as usize] = id;
                        have0.insert(id);
                    }
                }
            }
        }
        // stereo pairs of which neither has an identifier: a new one for both
        for l in &stereo {
            if ids[0][l.a as usize] < 0 && ids[1][l.b as usize] < 0 {
                let id = self.new_id(0);
                ids[0][l.a as usize] = id;
                ids[1][l.b as usize] = id;
            }
        }
        // ---- poses again after a gap: the standing place rigs are given up
        self.last_k = Some(k);
        if pose.is_some() {
            if self.last_pose_t.map_or(false, |lp| t - lp > o.pose_gap) && !self.places.is_empty() {
                let fr = self.standing();
                self.st.resets += 1;
                for j in self.places.clone() {
                    self.retire(j, k as i64);
                }
                out.d.extend(fr);
            }
            self.last_pose_t = Some(t);
            if self.t_first_pose.is_none() {
                self.t_first_pose = Some(t);
            }
        }
        // ---- a place rig?
        let mut is_place = false;
        if let (Some(px), Some(t0)) = (pose.as_ref(), self.t_first_pose) {
            if t - t0 >= o.pstart {
                is_place = match self.last_place.and_then(|j| self.rigs.get(&j)) {
                    None => true,
                    Some(lp) => self.spath - lp.spath >= o.pd || lp.pose.as_ref().map_or(true, |q| rot_angle(&q.r, &px.r) >= o.pa),
                };
            }
        }
        if is_place && self.vehicle_hold() {
            self.st.veh_refused += 1;
            is_place = false;
        }
        // (lattice rule) the level of the rig; with admission a rig that would rank below every standing one is
        // not made (the place rule asks again at the next rig)
        let mut lev = 0;
        if is_place && o.thin == 1 && o.lsync >= 0 {
            // (`lsync`) only the first rig after a tick; the first place rig after a start is exempt
            let first = self.last_place.and_then(|j| self.rigs.get(&j)).is_none();
            if !first && t_prev.map_or(false, |tp| lat_level_between(tp, t, o.lt0) < o.lsync) {
                self.st.lat_offtick += 1;
                is_place = false;
            }
        }
        if is_place && o.thin == 1 {
            lev = self.lat_level(t);
            if o.ladmit && self.places.len() >= o.pn {
                let p_now = pose.as_ref().map(|x| &x.p);
                let low = self.places.iter().map(|j| self.lat_rank_of(*j, t, p_now)).fold(f64::MAX, f64::min);
                if !(self.lat_rank(lev, t, t, o.lnear > 0.0) > low) {
                    self.st.lat_refused += 1;
                    is_place = false;
                }
            }
        }
        if is_place {
            for c in 0..2 {
                for fb in 0..ids[c].len() {
                    if ids[c][fb] < 0 {
                        ids[c][fb] = self.new_id(0);
                    }
                }
            }
        }
        // ---- counts and rows
        for c in 0..2 {
            for id in &ids[c] {
                if *id >= 0 {
                    self.cnt[*id as usize] += 1;
                }
            }
        }
        for c in 0..2usize {
            let f = &ip.feat[c];
            for fb in 0..ids[c].len() {
                let id = ids[c][fb];
                if id < 0 {
                    continue;
                }
                let mut row = Row { id, cam: c as u8, feat: fb as u16, x: f.xy[fb][0], y: f.xy[fb][1], size: f.size[fb], tie: false };
                if is_place {
                    out.k.push(row);
                    self.kheld.entry(id).or_default().push(k);
                }
                if self.cnt[id as usize] >= 2 {
                    let lw = self.last_w[id as usize];
                    if lw.is_finite() && t - lw > 30.0 {
                        self.st.o_gap30 += 1;
                    }
                    self.last_w[id as usize] = t;
                    row.tie = self.kheld.get(&id).map_or(false, |v| v.iter().rev().any(|j| *j != k && self.places.contains(j) && self.rigs.get(j).map_or(false, |r| t - r.t >= o.minage)));
                    self.st.o_all += 1;
                    self.st.o_tie += row.tie as u64;
                    if row.tie || !o.ties_only {
                        out.o.push(row);
                    }
                }
            }
        }
        self.st.k_rows += out.k.len() as u64;
        self.rigs.insert(k, RigRec { frame, t, feat: ip.feat, ids, pose, spath: self.spath, lev });
        // ---- the new place rig; thinning
        if is_place {
            self.st.places += 1;
            self.last_place = Some(k);
            self.places.push(k);
            self.place_at.insert(k, self.place_log.len());
            self.place_log.push(PlaceLog { k, frame, t, s: self.spath, retired_at: -1, lev });
            let gone = if o.thin == 1 { self.thin_lat(t, pose.as_ref().map(|x| &x.p)) } else { self.thin() };
            for j in gone {
                if let Some(r) = self.rigs.get(&j) {
                    out.d.push(r.frame);
                }
                self.retire(j, k as i64);
            }
        }
        out.is_place = is_place;
        self.prune();
        out
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::sift::DESC;

    fn rnd(seed: u64) -> impl FnMut() -> f64 {
        let mut s = seed.wrapping_mul(0x9E37_79B9_7F4A_7C15) | 1;
        move || {
            s ^= s << 13;
            s ^= s >> 7;
            s ^= s << 17;
            (s >> 11) as f64 / (1u64 << 53) as f64
        }
    }
    fn rz(a: f64) -> M3 {
        [[a.cos(), -a.sin(), 0.0], [a.sin(), a.cos(), 0.0], [0.0, 0.0, 1.0]]
    }
    fn tr(a: &M3) -> M3 {
        let mut c = [[0.0; 3]; 3];
        for i in 0..3 {
            for j in 0..3 {
                c[i][j] = a[j][i];
            }
        }
        c
    }
    fn mv(a: &M3, x: &[f64; 3]) -> [f64; 3] {
        [a[0][0] * x[0] + a[0][1] * x[1] + a[0][2] * x[2], a[1][0] * x[0] + a[1][1] * x[1] + a[1][2] * x[2], a[2][0] * x[0] + a[2][1] * x[1] + a[2][2] * x[2]]
    }

    /// a walk round a circle of radius 10 m among landmarks with descriptors: the features of both cameras of rig
    /// k, its pose, the cameras' rotations in the body
    struct World {
        lm: Vec<[f64; 3]>,
        desc: Vec<Vec<f32>>,
        cam_r: [M3; 2],
        cam_t: [[f64; 3]; 2],
        speed: f64,
    }
    impl World {
        fn new(n: usize, speed: f64) -> World {
            let mut r = rnd(17);
            let mut lm = Vec::new();
            let mut desc = Vec::new();
            for _ in 0..n {
                let (rad, a) = (4.0 + 12.0 * r(), 6.283185307179586 * r());
                lm.push([rad * a.cos(), rad * a.sin(), -1.5 + 4.0 * r()]);
                let v: Vec<f64> = (0..DESC).map(|_| r() * r()).collect();
                let nn = v.iter().map(|x| x * x).sum::<f64>().sqrt();
                desc.push(v.iter().map(|x| (x / nn) as f32).collect());
            }
            // camera axes in the body (x forward, y left, z up): z forward, x right, y down; turned out by 0.25 rad
            let base: M3 = [[0.0, 0.0, 1.0], [-1.0, 0.0, 0.0], [0.0, -1.0, 0.0]];
            World { lm, desc, cam_r: [mul3(&rz(0.25), &base), mul3(&rz(-0.25), &base)], cam_t: [[0.0, 0.05, 0.0], [0.0, -0.05, 0.0]], speed }
        }
        fn pose(&self, t: f64) -> Pose {
            let phi = self.speed * t / 10.0;
            Pose { p: [10.0 * phi.cos(), 10.0 * phi.sin(), 0.0], r: rz(phi + std::f64::consts::FRAC_PI_2) }
        }
        fn feats(&self, t: f64) -> Feat2 {
            let px = self.pose(t);
            let one = |c: usize| -> Arc<ImgFeat> {
                let mut f = ImgFeat::default();
                for (i, x) in self.lm.iter().enumerate() {
                    let b = mv(&tr(&px.r), &[x[0] - px.p[0], x[1] - px.p[1], x[2] - px.p[2]]);
                    let q = mv(&tr(&self.cam_r[c]), &[b[0] - self.cam_t[c][0], b[1] - self.cam_t[c][1], b[2] - self.cam_t[c][2]]);
                    let n = (q[0] * q[0] + q[1] * q[1] + q[2] * q[2]).sqrt();
                    if q[2] < 0.5 || n > 12.0 || (q[0] / q[2]).abs() > 1.0 || (q[1] / q[2]).abs() > 0.8 {
                        continue;
                    }
                    f.xy.push([(320.0 + 240.0 * q[0] / q[2]) as f32, (240.0 + 240.0 * q[1] / q[2]) as f32]);
                    f.size.push(2.0 + (i % 5) as f32);
                    f.ray.push([(q[0] / n) as f32, (q[1] / n) as f32, (q[2] / n) as f32]);
                    f.desc.extend(&self.desc[i]);
                }
                Arc::new(f)
            };
            [one(0), one(1)]
        }
    }

    fn run(w: &World, n: usize, o: &TrackOpts, restart_at: Option<usize>) -> (Tracker, Vec<RigOut>) {
        let mut trk = Tracker::new(o.clone());
        let mut outs = Vec::new();
        for k in 0..n {
            let t = 100.0 + 0.2 * k as f64;
            if restart_at == Some(k) {
                trk.restart(true);
            }
            let ip = image_part(k, w.feats(t), &trk.older_for(k), o);
            let px = w.pose(t);
            trk.note_pose(t - 0.1, Some(w.pose(t - 0.1).p));
            trk.note_pose(t, Some(px.p));
            outs.push(trk.step(ip, 2 * k as i32, t, Some(px), &w.cam_r));
        }
        (trk, outs)
    }

    #[test]
    fn pairs_of_a_rig() {
        let p = lag_pairs(5, &[1, 2, 3, 5, 10]);
        // both cameras at lags 1, 2, 3, 5; the two crossed pairs; the stereo pair
        assert_eq!(p.len(), 8 + 2 + 1);
        assert_eq!(p[0], (4, 0, 0, 1.0));
        assert_eq!(p[3], (0, 0, 0, 5.0));
        assert_eq!(p[8], (4, 1, 0, 1.0));
        assert_eq!(p[9], (4, 0, 1, 1.0));
        assert_eq!(p[10], (5, 0, 1, -0.5));
        assert_eq!(lag_pairs(0, &[1, 2]), vec![(0, 0, 1, -0.5)]);
    }

    #[test]
    fn walk_round_a_loop() {
        // 1.2 m/s round a circle of 62.8 m: a lap takes 52 s (262 rigs); 2 laps. (Place rigs at equal spacing are
        // retired oldest first, so the 32 that stand cover more than a lap.)
        let w = World::new(1200, 1.2);
        let o = TrackOpts { lags: vec![1, 2, 3, 5, 10, 20], ..Default::default() };
        let n = 520;
        let (trk, outs) = run(&w, n, &o, None);
        let st = &trk.st;
        assert!(st.feats / st.rigs / 2 > 40, "{} features per image", st.feats / st.rigs / 2);
        // lag 1 always matches; the stereo pair too
        assert!(st.lag[&1][1] as usize >= 2 * (n - 1) - 4, "lag-1 pairs accepted: {:?}", st.lag[&1]);
        assert!(st.stereo[1] as usize >= n - 2);
        // place rigs: none in the first 5 s, then one per 3 m of the 100 m walked
        let places: Vec<usize> = outs.iter().enumerate().filter(|(_, r)| r.is_place).map(|(k, _)| k).collect();
        assert!(places[0] == 25 || places[0] == 26, "first place rig at rig {}", places[0]);
        assert!(places.len() >= 36 && places.len() <= 41, "{} place rigs", places.len());
        assert!(places.windows(2).all(|p| p[1] - p[0] >= 12 && p[1] - p[0] <= 14));
        // at most 32 stand; every retirement is announced once, by the frame of a place rig made earlier
        assert_eq!(trk.standing().len(), 32);
        let d: Vec<i32> = outs.iter().flat_map(|r| r.d.clone()).collect();
        assert_eq!(d.len(), places.len() - 32);
        let mut dd = d.clone();
        dd.sort();
        dd.dedup();
        assert_eq!(dd.len(), d.len());
        assert!(d.iter().all(|f| places.contains(&((*f / 2) as usize))));
        // the newest place rig is never the one retired at its own rig
        for (k, r) in outs.iter().enumerate() {
            assert!(!r.d.contains(&(2 * k as i32)));
        }
        // every feature of a place rig has a "K" row; an identifier at most once per image
        for (k, r) in outs.iter().enumerate() {
            if r.is_place {
                let t = 100.0 + 0.2 * k as f64;
                let f = w.feats(t);
                assert_eq!(r.k.len(), f[0].n() + f[1].n());
            } else {
                assert!(r.k.is_empty());
            }
            for rows in [&r.o, &r.k] {
                let mut s: Vec<(i64, u8)> = rows.iter().map(|x| (x.id, x.cam)).collect();
                let n0 = s.len();
                s.sort();
                s.dedup();
                assert_eq!(s.len(), n0);
            }
        }
        // revisits: found in the second lap; their rows are ties, and a tie's identifier is a "K" identifier of a
        // place rig at least 30 s older that still stands
        assert!(st.rev[1] > 5, "revisit pairs accepted: {:?}", st.rev);
        let n_tie: usize = outs.iter().map(|r| r.o.len()).sum();
        assert!(n_tie > 100, "{} tie rows", n_tie);
        let mut kset: HashMap<i64, Vec<usize>> = HashMap::new();
        let mut retired: HashMap<usize, usize> = HashMap::new();
        for (k, r) in outs.iter().enumerate() {
            for f in &r.d {
                retired.insert((*f / 2) as usize, k);
            }
            for row in &r.o {
                assert!(row.tie);
                let holders = kset.get(&row.id).expect("a tie row whose identifier no place rig holds");
                assert!(holders.iter().any(|j| 0.2 * (k - j) as f64 >= 30.0 && retired.get(j).map_or(true, |at| *at >= k)));
            }
            for row in &r.k {
                kset.entry(row.id).or_default().push(k);
            }
        }
        assert!(outs[..175].iter().all(|r| r.o.is_empty()), "a tie before any place rig is 30 s old");
        // only the lag window and the standing place rigs are kept
        assert!(trk.n_kept() <= 20 + 1 + 32, "{} rigs kept", trk.n_kept());
        // the same input, the same rows
        let (_, again) = run(&w, n, &o, None);
        assert!(outs == again);
        // all the "O" rows: more of them, and the ties among them are the rows above
        let (trk2, all) = run(&w, n, &TrackOpts { ties_only: false, ..o.clone() }, None);
        assert_eq!(trk2.st.o_tie as usize, n_tie);
        assert!(all.iter().map(|r| r.o.len()).sum::<usize>() > n_tie);
        for (a, b) in outs.iter().zip(&all) {
            let ties: Vec<Row> = b.o.iter().filter(|x| x.tie).cloned().collect();
            assert!(a.o == ties && a.k == b.k && a.d == b.d);
        }
    }

    #[test]
    fn a_restart_gives_up_the_place_rigs() {
        let w = World::new(1200, 1.2);
        let o = TrackOpts { lags: vec![1, 2, 3, 5, 10, 20], ..Default::default() };
        // the estimator starts again at rig 380 (in the second lap, which starts at rig 262): no tie to a place rig
        // of before
        let (trk, outs) = run(&w, 520, &o, Some(380));
        assert_eq!(trk.st.resets, 1);
        // (ties were being made before; after the restart none until a place rig of after it is 30 s old)
        assert!(outs[..380].iter().any(|r| !r.o.is_empty()));
        assert!(outs[380..].iter().all(|r| r.o.is_empty()));
        // no place rig in the 5 s after the restart, then again
        assert!(outs[380..405].iter().all(|r| !r.is_place));
        assert!(outs[405].is_place || outs[406].is_place);
    }

    #[test]
    fn no_place_rig_on_a_vehicle() {
        // 3 m/s for 20 s: no place rig; with the rule off, one per 3 m
        let w = World::new(1200, 3.0);
        let o = TrackOpts { lags: vec![1, 2, 3], vhold: 8.0, ..Default::default() };
        let (trk, outs) = run(&w, 100, &o, None);
        assert!(outs.iter().all(|r| !r.is_place));
        assert!(trk.st.veh_refused > 50);
        let (_, outs) = run(&w, 100, &TrackOpts { vmax: 0.0, ..o }, None);
        assert!(outs.iter().filter(|r| r.is_place).count() >= 10);
    }

    #[test]
    fn speed_needs_an_unbroken_second() {
        let mut t = Tracker::new(TrackOpts::default());
        // 2.5 m/s, a pose every 0.1 s: no speed in the first second, fast after it
        for i in 0..10 {
            t.note_pose(i as f64 * 0.1, Some([0.25 * i as f64, 0.0, 0.0]));
            assert!(t.speed().is_none());
        }
        t.note_pose(1.0, Some([2.5, 0.0, 0.0]));
        assert!((t.speed().unwrap() - 2.5).abs() < 1e-9);
        assert!(t.vehicle_hold());
        // slow from here on: the hold lasts 60 s after the last fast pose
        let mut x = 2.5;
        let mut last_hold = 0.0;
        for i in 11..800 {
            x += 0.1;
            let tt = i as f64 * 0.1;
            t.note_pose(tt, Some([x, 0.0, 0.0]));
            if t.vehicle_hold() {
                last_hold = tt;
            }
        }
        assert!(last_hold > 60.9 && last_hold < 62.1, "the hold ended at {}", last_hold);
        // a gap of the poses: no speed across it
        t.note_pose(100.0, Some([500.0, 0.0, 0.0]));
        assert!(t.speed().is_none());
        t.note_pose(100.5, Some([501.0, 0.0, 0.0]));
        assert!(t.speed().is_none());
    }

    #[test]
    fn thinning_keeps_the_count() {
        // place rigs every 3 m of the walk, at most 6: at equal spacing the oldest goes (the score is the distance
        // between the neighbours over the age), so the six newest stand
        let w = World::new(400, 1.2);
        let o = TrackOpts { pn: 6, lags: vec![1], rev: 0, ..Default::default() };
        let (trk, outs) = run(&w, 400, &o, None);
        let s: Vec<f64> = trk.places.iter().map(|j| trk.rigs[j].spath).collect();
        assert_eq!(s.len(), 6);
        let gaps: Vec<f64> = s.windows(2).map(|p| p[1] - p[0]).collect();
        assert!(gaps.iter().all(|g| *g > 2.9 && *g < 3.4), "gaps {:?}", gaps);
        let made = outs.iter().filter(|r| r.is_place).count();
        assert_eq!(outs.iter().map(|r| r.d.len()).sum::<usize>(), made - 6);
        // two place rigs close together (a turn): one of the pair goes before the oldest of all (the one whose
        // neighbours are nearer: here the second, 10 m between its neighbours against 11 m for the first)
        let mut t2 = Tracker::new(TrackOpts { pn: 3, ..Default::default() });
        let f = || -> Feat2 { [Arc::new(ImgFeat::default()), Arc::new(ImgFeat::default())] };
        for (k, sp) in [(0usize, 0.0), (1, 10.0), (2, 11.0), (3, 20.0)] {
            t2.rigs.insert(k, RigRec { frame: 2 * k as i32, t: k as f64, feat: f(), ids: [Vec::new(), Vec::new()], pose: None, spath: sp, lev: 0 });
            t2.places.push(k);
        }
        assert_eq!(t2.thin(), vec![2]);
    }

    #[test]
    fn the_better_claim_takes_the_identifier() {
        // two features of the new image match the same old feature: the nearer one takes its identifier, the other
        // falls back to its second candidate
        let mut trk = Tracker::new(TrackOpts { lags: vec![1, 2, 3], rev: 0, ..Default::default() });
        let f = |n: usize| -> Feat2 {
            let one = || Arc::new(ImgFeat { xy: vec![[1.0, 2.0]; n], size: vec![2.0; n], ray: vec![[0.0, 0.0, 1.0]; n], desc: vec![0.0; n * DESC], ..Default::default() });
            [one(), one()]
        };
        let cam = [[[1.0, 0.0, 0.0], [0.0, 1.0, 0.0], [0.0, 0.0, 1.0]]; 2];
        let l = |a: u16, b: u16, d: f32| Link { a, b, d };
        trk.step(ImagePart { k: 0, feat: f(3), pairs: vec![] }, 0, 0.0, None, &cam);
        trk.step(ImagePart { k: 1, feat: f(3), pairs: vec![PairM { a_rig: 0, a_cam: 0, b_cam: 0, pri: 1.0, links: vec![l(0, 0, 0.1)] }] }, 2, 0.2, None, &cam);
        // rig 2, camera 0: features 0 and 1 both match feature 0 of rig 1 (distances 0.3 and 0.2); feature 0 also
        // matches feature 1 of rig 0 at lag 2
        let pairs = vec![
            PairM { a_rig: 1, a_cam: 0, b_cam: 0, pri: 1.0, links: vec![l(0, 0, 0.3), l(0, 1, 0.2)] },
            PairM { a_rig: 0, a_cam: 0, b_cam: 0, pri: 2.0, links: vec![l(1, 0, 0.05)] },
        ];
        let out = trk.step(ImagePart { k: 2, feat: f(3), pairs }, 4, 0.4, None, &cam);
        let id_of = |k: usize, fb: usize| trk.rigs[&k].ids[0][fb];
        assert_eq!(id_of(2, 1), id_of(1, 0));
        assert_eq!(id_of(1, 0), id_of(0, 0));
        assert_eq!(id_of(2, 0), id_of(0, 1));
        assert!(id_of(2, 0) >= 0 && id_of(2, 0) != id_of(2, 1));
        assert_eq!(id_of(2, 2), -1);
        // rows: with all rows asked for, the identifier seen three times and the one seen twice
        assert!(out.o.is_empty());
        let mut all = Tracker::new(TrackOpts { lags: vec![1], rev: 0, ties_only: false, ..Default::default() });
        all.step(ImagePart { k: 0, feat: f(2), pairs: vec![] }, 0, 0.0, None, &cam);
        let out = all.step(ImagePart { k: 1, feat: f(2), pairs: vec![PairM { a_rig: 0, a_cam: 1, b_cam: 1, pri: 1.0, links: vec![l(1, 0, 0.1)] }] }, 2, 0.2, None, &cam);
        assert_eq!(out.o.len(), 1);
        assert_eq!((out.o[0].cam, out.o[0].feat, out.o[0].tie), (1, 0, false));
        // a rig out of order is refused
        assert!(all.step(ImagePart { k: 1, feat: f(2), pairs: vec![] }, 2, 0.2, None, &cam) == RigOut::default());
    }

    #[test]
    fn levels_of_the_lattice() {
        // ticks every 2 s: (0.5, 1.9] holds none; (1.9, 2.1] the tick 2 (level 0); (3.9, 4.1] the tick 4 (level 1);
        // (7, 9] the tick 8 (level 2); a long interval takes the coarsest tick in it
        assert_eq!(lat_level_between(0.5, 1.9, 2.0), -1);
        assert_eq!(lat_level_between(1.9, 2.1, 2.0), 0);
        assert_eq!(lat_level_between(3.9, 4.1, 2.0), 1);
        assert_eq!(lat_level_between(7.0, 9.0, 2.0), 2);
        assert_eq!(lat_level_between(9.0, 33.0, 2.0), 4);
        assert_eq!(lat_level_between(100.0, 100.0, 2.0), -1);
        assert_eq!(lat_level_between(0.0, 1.0e9, 2.0), LAT_LMAX);
        // the level of a time does not depend on where the interval starts, as long as the tick is inside
        for a in [60.1, 61.0, 63.9] {
            assert_eq!(lat_level_between(a, 64.05, 2.0), 5);
        }
    }

    #[test]
    fn the_lattice_rule_keeps_the_count_and_the_coarse_ticks() {
        // a walk of 400 rigs (80 s) with at most 6 place rigs: the first place rig (the highest level) stands to
        // the end, at most 6 stand, every retirement is announced once
        let w = World::new(400, 1.2);
        let o = TrackOpts { pn: 6, lags: vec![1], rev: 0, thin: 1, ladmit: false, ..Default::default() };
        let (trk, outs) = run(&w, 400, &o, None);
        assert_eq!(trk.places.len(), 6);
        let made: Vec<usize> = outs.iter().enumerate().filter(|(_, r)| r.is_place).map(|(k, _)| k).collect();
        assert_eq!(trk.places[0], made[0]);
        assert_eq!(trk.rigs[&made[0]].lev, LAT_LMAX);
        assert_eq!(outs.iter().map(|r| r.d.len()).sum::<usize>(), made.len() - 6);
        for (k, r) in outs.iter().enumerate() {
            assert!(!r.d.contains(&(2 * k as i32)));
        }
        // the same place frames as with the rule of the tree (the place rule is the same; only who goes differs)
        let (_, outs0) = run(&w, 400, &TrackOpts { thin: 0, ..o.clone() }, None);
        let made0: Vec<usize> = outs0.iter().enumerate().filter(|(_, r)| r.is_place).map(|(k, _)| k).collect();
        assert_eq!(made, made0);
        // every standing rig but the two newest has a level of at least 1 (a tick of 4 s), while rigs of level 0
        // or less were made and are gone
        let lev: Vec<i32> = trk.places.iter().map(|j| trk.rigs[j].lev).collect();
        assert!(lev[..4].iter().all(|l| *l >= 1), "levels of the standing rigs {:?}", lev);
        assert!(trk.place_log.iter().any(|p| p.lev <= 0));
        // with admission: fewer place frames, never more than 6 standing, and a rig that is made is not the lowest
        let (trk2, outs2) = run(&w, 400, &TrackOpts { ladmit: true, ..o.clone() }, None);
        let made2 = outs2.iter().filter(|r| r.is_place).count();
        assert!(made2 < made.len() && made2 >= 6, "{} place rigs with admission, {} without", made2, made.len());
        assert_eq!(trk2.places.len(), 6);
        assert!(trk2.st.lat_refused > 0);
        assert_eq!(trk2.places[0], made[0]);
    }

    #[test]
    fn the_lattice_rule_does_not_follow_small_changes_of_the_path() {
        // the same walk with the poses moved by a few centimetres (another run of the same recording): the lattice
        // rule with admission makes and keeps the same place rigs (a place frame is made at the first rig after a
        // tick that will last, and the place rule's 3 m have long been walked by then)
        let w = World::new(300, 1.2);
        let o = TrackOpts { pn: 8, lags: vec![1], rev: 0, thin: 1, ..Default::default() };
        let go = |eps: f64| -> Vec<usize> {
            let mut trk = Tracker::new(o.clone());
            for k in 0..600 {
                let t = 100.0 + 0.2 * k as f64;
                let ip = image_part(k, w.feats(t), &trk.older_for(k), &o);
                let mut px = w.pose(t);
                // a slow offset along x and y, a few centimetres
                px.p[0] += eps * (0.05 * t).sin();
                px.p[1] += eps * (0.031 * t).cos();
                trk.note_pose(t, Some(px.p));
                trk.step(ip, 2 * k as i32, t, Some(px), &w.cam_r);
            }
            trk.places.clone()
        };
        let (a, b) = (go(0.0), go(0.05));
        assert_eq!(a.len(), 8);
        let same = a.iter().filter(|j| b.contains(j)).count();
        assert!(same >= 7, "standing place rigs {:?} and {:?}", a, b);
    }

    #[test]
    fn place_frames_on_the_clock() {
        // `lsync` 0: every place rig but the first is the first rig after a 2 s tick, wherever the place rule
        // fired, so the same walk with the poses moved by a few centimetres makes the same place frames
        let w = World::new(300, 1.2);
        let o = TrackOpts { pn: 8, lags: vec![1], rev: 0, thin: 1, lsync: 0, ..Default::default() };
        let go = |eps: f64| -> (Vec<usize>, Vec<usize>, u64) {
            let mut trk = Tracker::new(o.clone());
            for k in 0..600 {
                let t = 100.0 + 0.2 * k as f64;
                let ip = image_part(k, w.feats(t), &trk.older_for(k), &o);
                let mut px = w.pose(t);
                px.p[0] += eps * (0.05 * t).sin();
                px.p[1] += eps * (0.031 * t).cos();
                trk.note_pose(t, Some(px.p));
                trk.step(ip, 2 * k as i32, t, Some(px), &w.cam_r);
            }
            (trk.place_log.iter().map(|p| p.k).collect(), trk.places.clone(), trk.st.lat_offtick)
        };
        let (made, standing, off) = go(0.0);
        assert!(made.len() > 8 && standing.len() == 8 && off > 0, "{} place frames, {} standing, {} off the ticks", made.len(), standing.len(), off);
        for k in &made[1..] {
            let (t0, t1) = (100.0 + 0.2 * (*k - 1) as f64, 100.0 + 0.2 * *k as f64);
            assert!(lat_level_between(t0, t1, 2.0) >= 0, "place rig {} is not the first after a tick", k);
        }
        let (made2, standing2, _) = go(0.05);
        assert_eq!(made, made2);
        assert_eq!(standing, standing2);
    }

    #[test]
    fn candidates_after_the_angle_test() {
        // three place rigs stand 2, 4 and 6 m from the device, all old enough; the two nearest look the other way
        // (the device has turned round), the third looks where the device looks. The rule of the tree takes the two
        // nearest and matches nothing; with `cand_ang` the third is matched.
        let cam = [[[1.0, 0.0, 0.0], [0.0, 1.0, 0.0], [0.0, 0.0, 1.0]]; 2];
        let f = |n: usize| -> Feat2 {
            let one = || Arc::new(ImgFeat { xy: vec![[1.0, 2.0]; n], size: vec![2.0; n], ray: vec![[0.0, 0.0, 1.0]; n], desc: vec![0.0; n * DESC], ..Default::default() });
            [one(), one()]
        };
        let tried = |o: &TrackOpts, ages: [f64; 3]| -> Vec<usize> {
            let mut trk = Tracker::new(o.clone());
            for (j, (x, turn, age)) in [(2.0, 3.0, ages[0]), (4.0, 3.0, ages[1]), (6.0, 0.1, ages[2])].into_iter().enumerate() {
                trk.rigs.insert(j, RigRec { frame: 2 * j as i32, t: 1000.0 - age, feat: f(3), ids: [vec![-1; 3], vec![-1; 3]], pose: Some(Pose { p: [x, 0.0, 0.0], r: rz(turn) }), spath: 0.0, lev: 0 });
                trk.places.push(j);
            }
            trk.last_k = Some(9);
            trk.step(ImagePart { k: 10, feat: f(3), pairs: vec![] }, 20, 1000.0, Some(Pose { p: [0.0, 0.0, 0.0], r: rz(0.0) }), &cam);
            let mut v: Vec<usize> = trk.rev_log.iter().map(|r| r.place).collect();
            v.dedup();
            v
        };
        let young = [40.0, 50.0, 60.0];
        let o = TrackOpts { lags: vec![1], pstart: 1.0e9, ..Default::default() };
        assert!(tried(&o, young).is_empty());
        assert_eq!(tried(&TrackOpts { cand_ang: true, ..o.clone() }, young), vec![2]);
        // one candidate only: the nearest that passes
        assert_eq!(tried(&TrackOpts { cand_ang: true, ncand: 1, ..o.clone() }, young), vec![2]);
        // the old one besides the nearest two: the third is 300 s old and is tried although it is the third
        assert_eq!(tried(&TrackOpts { ncand_old: 1, ..o.clone() }, [40.0, 50.0, 300.0]), vec![2]);
        assert!(tried(&TrackOpts { ncand_old: 1, ..o.clone() }, young).is_empty());
        // an old rig among the nearest two already: no further one is added
        let all_seen = |o: &TrackOpts| -> Vec<usize> {
            let mut trk = Tracker::new(o.clone());
            for (j, (x, age)) in [(2.0, 300.0), (4.0, 50.0), (6.0, 400.0)].into_iter().enumerate() {
                trk.rigs.insert(j, RigRec { frame: 2 * j as i32, t: 1000.0 - age, feat: f(3), ids: [vec![-1; 3], vec![-1; 3]], pose: Some(Pose { p: [x, 0.0, 0.0], r: rz(0.1) }), spath: 0.0, lev: 0 });
                trk.places.push(j);
            }
            trk.last_k = Some(9);
            trk.step(ImagePart { k: 10, feat: f(3), pairs: vec![] }, 20, 1000.0, Some(Pose { p: [0.0, 0.0, 0.0], r: rz(0.0) }), &cam);
            let mut v: Vec<usize> = trk.rev_log.iter().map(|r| r.place).collect();
            v.dedup();
            v
        };
        assert_eq!(all_seen(&o), vec![0, 1]);
        assert_eq!(all_seen(&TrackOpts { ncand_old: 1, cand_ang: true, ..o.clone() }), vec![0, 1]);
        assert_eq!(all_seen(&TrackOpts { ncand_old: 2, cand_ang: true, ..o.clone() }), vec![0, 1, 2]);
    }
}
