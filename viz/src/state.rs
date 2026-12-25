//! What the viewer keeps of a record: where each frame's message is, the trajectory (the pose each frame had when it
//! was the newest one), the map (the points that left the estimator, frozen at their last value), segments, ties and
//! reference trajectories. Built by reading the record's messages in order; a record that grows is read on.
//!
//! Everything is kept in the segment's own world and brought into the frame of the trajectory when it is served
//! (`Xf`): the splice of a segment after a restart is known only some frames into the segment.
//! Positions go to the page in "scene" coordinates: the frame of the trajectory minus the first pose's position,
//! in single precision.
use srif_viz::format::*;
use std::collections::{HashMap, HashSet};
use std::io::{Read, Seek};

/// the map of a segment's world into the frame of the trajectory
#[derive(Clone, Copy, Debug)]
pub struct Xf {
    pub psi: f64,
    pub tau: [f64; 3],
}
impl Xf {
    pub const ID: Xf = Xf { psi: 0.0, tau: [0.0; 3] };
    pub fn rot(&self, v: [f64; 3]) -> [f64; 3] {
        let (s, c) = self.psi.sin_cos();
        [c * v[0] - s * v[1], s * v[0] + c * v[1], v[2]]
    }
    pub fn apply(&self, p: [f64; 3]) -> [f64; 3] {
        let r = self.rot(p);
        [r[0] + self.tau[0], r[1] + self.tau[1], r[2] + self.tau[2]]
    }
    /// a body-to-world quaternion (w x y z) turned with the segment
    pub fn rot_q(&self, q: [f32; 4]) -> [f32; 4] {
        if self.psi == 0.0 {
            return q;
        }
        let (s, c) = ((0.5 * self.psi).sin() as f32, (0.5 * self.psi).cos() as f32);
        // (c, 0, 0, s) * q
        [c * q[0] - s * q[3], c * q[1] - s * q[2], c * q[2] + s * q[1], c * q[3] + s * q[0]]
    }
}

#[derive(Clone, Copy, Default)]
pub struct TrajEnt {
    pub valid: bool,
    /// the pose the frame had when it was the newest one (what the trajectory file holds); otherwise a later
    /// estimate of it from the window (the frames before the filter started)
    pub causal: bool,
    pub seg: u32,
    pub flags: u32,
    pub t: f64,
    pub p: [f64; 3],
    pub q: [f32; 4],
}

#[derive(Clone, Copy)]
pub struct MapPt {
    pub p: [f64; 3],
    pub rel: f32,
    pub kind: u8,
    pub flags: u8,
    pub seg: u32,
    /// the frame at which it was last in the estimator
    pub frame: u32,
}

struct LivePt {
    p: [f64; 3],
    rel: f32,
    kind: u8,
    flags: u8,
    seg: u32,
    frame: u32,
    depth: bool,
}

#[derive(Default)]
pub struct State {
    pub header: String,
    /// the frame number of entry 0 of the per-frame tables
    pub id0: i32,
    pub frames: Vec<Option<MsgHead>>,
    pub img_t: Vec<[i64; 3]>,
    pub timing: Vec<[f32; 3]>,
    pub traj: Vec<TrajEnt>,
    pub map: Vec<MapPt>,
    live: HashMap<i32, LivePt>,
    pub xf: Vec<Xf>,
    pub segs: Vec<Seg>,
    pub ties: Vec<(u32, Tie)>,
    pub refs: Vec<(String, Vec<[f64; 3]>)>,
    /// (serve --gt) the ground truth, its fit to the trajectory, and a count that grows when the fit changes
    pub gt: Option<crate::gt::Gt>,
    pub gt_fit: Option<crate::gt::Fit>,
    pub gt_ver: u32,
    pub restarts: Vec<(u32, String)>,
    /// the place rigs by the frame they were: where the message with their key pixels is
    pub rigs: HashMap<i32, MsgHead>,
    /// the messages with the marginal depth uncertainty, in order of their frames
    pub marg: Vec<MsgHead>,
    pub origin: Option<[f64; 3]>,
    pub first: i32,
    pub last: i32,
    pub n_frames: usize,
    pub ended: bool,
    pub gaps: u32,
    pub dropped: u32,
    pub off: u64,
    pub t0: f64,
    /// counts up whenever something other than the newest frames changed (segments, a restart, references)
    pub rev: u32,
    /// the frame from which the trajectory changed since `rev` was last raised by a restart
    pub loading: bool,
    /// the map takes a point only when the standard deviation of its inverse distance over the inverse distance is
    /// at most this (0: no limit), and only the first point in a cell of this size in metres (0: every point)
    pub map_rel: f32,
    pub map_cell: f64,
    cells: HashSet<(u32, i32, i32, i32)>,
    /// points that left the estimator and were not taken into the map: depth too uncertain, cell taken
    pub map_skipped: [u64; 2],
}

/// points nearer than this inverse distance are directions, not places: they do not go into the map
pub const RHO_FAR: f32 = 0.01;

impl State {
    pub fn new(header: String, off: u64) -> State {
        State { header, off, first: -1, last: -1, id0: -1, loading: true, ..Default::default() }
    }

    fn slot(&mut self, id: i32) -> Option<usize> {
        if id < 0 {
            return None;
        }
        if self.id0 < 0 {
            self.id0 = id;
        }
        if id < self.id0 {
            // (a frame before the first one seen: the tables grow at the front; rare)
            let n = (self.id0 - id) as usize;
            self.frames.splice(0..0, std::iter::repeat(None).take(n));
            self.img_t.splice(0..0, std::iter::repeat([-1i64; 3]).take(n));
            self.timing.splice(0..0, std::iter::repeat([f32::NAN; 3]).take(n));
            self.traj.splice(0..0, std::iter::repeat(TrajEnt::default()).take(n));
            self.id0 = id;
        }
        let k = (id - self.id0) as usize;
        if k >= (1 << 24) {
            return None;
        }
        if k >= self.frames.len() {
            self.frames.resize(k + 1, None);
            self.img_t.resize(k + 1, [-1; 3]);
            self.timing.resize(k + 1, [f32::NAN; 3]);
            self.traj.resize(k + 1, TrajEnt::default());
        }
        Some(k)
    }

    fn cell_of(&self, p: &MapPt) -> (u32, i32, i32, i32) {
        let c = self.map_cell;
        (p.seg, (p.p[0] / c).floor() as i32, (p.p[1] / c).floor() as i32, (p.p[2] / c).floor() as i32)
    }

    /// a point that left the estimator, into the map (or not: see `map_rel`, `map_cell`)
    fn freeze(&mut self, p: MapPt) {
        if !p.p.iter().all(|x| x.is_finite()) {
            return;
        }
        if self.map_rel > 0.0 && !(p.rel <= self.map_rel) {
            self.map_skipped[0] += 1;
            return;
        }
        if self.map_cell > 0.0 && !self.cells.insert(self.cell_of(&p)) {
            self.map_skipped[1] += 1;
            return;
        }
        self.map.push(p);
    }

    pub fn xf_of(&self, seg: u32) -> Xf {
        self.xf.get(seg as usize).copied().unwrap_or(Xf::ID)
    }

    /// a position of a segment's world in scene coordinates
    pub fn scene(&self, seg: u32, p: [f64; 3]) -> [f32; 3] {
        let o = self.origin.unwrap_or([0.0; 3]);
        let w = self.xf_of(seg).apply(p);
        [(w[0] - o[0]) as f32, (w[1] - o[1]) as f32, (w[2] - o[2]) as f32]
    }

    /// One message of the record, in file order.
    pub fn ingest<R: Read + Seek>(&mut self, r: &mut R, m: &MsgHead) {
        if m.flags & GAP != 0 {
            self.gaps += 1;
        }
        match m.ty {
            msg::FRAME => {
                let Ok(p) = payload(r, m) else { return };
                self.frame(m, &p);
            }
            msg::TIMING => {
                let Ok(p) = payload(r, m) else { return };
                if let (Some(s), Some(k)) = (find(&p, sec::TIMING).filter(|s| s.entry >= size::TIMING && s.count > 0), self.slot(m.frame as i32)) {
                    self.timing[k] = [rf32(s.data, 0), rf32(s.data, 4), rf32(s.data, 8)];
                    self.dropped = ru32(s.data, 12);
                }
            }
            msg::SEGS | msg::RESTART => {
                let Ok(p) = payload(r, m) else { return };
                let before = self.segs.len();
                if let Some(s) = find(&p, sec::SEG).filter(|s| s.entry >= size::SEG) {
                    self.segs = s.entries().map(Seg::get).collect();
                }
                if m.ty == msg::RESTART {
                    let name = find(&p, sec::TEXT).map(|s| s.text()).unwrap_or_default();
                    self.restart(m.frame, before);
                    self.restarts.push((m.frame, name));
                }
                self.rev += 1;
            }
            msg::TIE => {
                let Ok(p) = payload(r, m) else { return };
                if let Some(s) = find(&p, sec::TIE).filter(|s| s.entry >= size::TIE) {
                    for e in s.entries() {
                        self.ties.push((m.frame, Tie::get(e)));
                    }
                }
            }
            msg::MARG => self.marg.push(*m),
            msg::RIG => {
                self.rigs.insert(m.frame as i32, *m);
            }
            msg::REFTRAJ => {
                let Ok(p) = payload(r, m) else { return };
                let name = find(&p, sec::TEXT).map(|s| s.text()).unwrap_or_default();
                if let Some(s) = find(&p, sec::REF).filter(|s| s.entry >= size::REF) {
                    self.refs.push((name, s.entries().map(|e| rf64x3(e, 8)).collect()));
                    self.rev += 1;
                }
            }
            msg::END => self.ended = true,
            _ => {}
        }
    }

    /// A restart at `frame`. The segment table of the message is already in `segs`; `before`: its length until now.
    /// More segments: the segment that ended keeps its poses up to its last kept frame, what came after is removed.
    /// As many: the start of the current segment was discarded, everything it published goes.
    fn restart(&mut self, _frame: u32, before: usize) {
        let n = self.segs.len();
        if n == 0 {
            return;
        }
        let (seg, keep_to) = if n > before.max(1) {
            // the ended segment is the one before the new, running one
            let s = self.segs[n - 2];
            (s.seg, s.last)
        } else {
            (self.segs[n - 1].seg, -1)
        };
        for (k, e) in self.traj.iter_mut().enumerate() {
            if e.valid && e.seg == seg && (k as i32 + self.id0) > keep_to {
                e.valid = false;
            }
        }
        self.map.retain(|p| !(p.seg == seg && p.frame as i32 > keep_to));
        if self.map_cell > 0.0 {
            self.cells = self.map.iter().map(|p| self.cell_of(p)).collect();
        }
        // the points of the estimator that ended: those last refreshed up to the kept frame stay as map points
        let live = std::mem::take(&mut self.live);
        for (_, p) in live {
            if p.depth && p.seg == seg && (p.frame as i32) <= keep_to {
                self.freeze(MapPt { p: p.p, rel: p.rel, kind: p.kind, flags: p.flags, seg: p.seg, frame: p.frame });
            }
        }
    }

    fn frame(&mut self, m: &MsgHead, p: &[u8]) {
        let id = m.frame as i32;
        let Some(k) = self.slot(id) else { return };
        let Some(h) = find(p, sec::HEAD).filter(|s| s.entry >= size::HEAD && s.count > 0).map(|s| Head::get(s.data)) else { return };
        if self.frames[k].is_none() {
            self.n_frames += 1;
        }
        self.frames[k] = Some(*m);
        if self.first < 0 || id < self.first {
            self.first = id;
            self.t0 = h.t;
        }
        self.last = self.last.max(id);
        for s in Sections(p) {
            match s.tag {
                sec::IMG if s.entry >= size::IMG => {
                    for e in s.entries() {
                        let c = ru32(e, 0) as usize;
                        if c < 3 {
                            self.img_t[k][c] = ri64(e, 8);
                        }
                    }
                }
                sec::SEGXF if s.entry >= size::SEGXF && s.count > 0 => {
                    let x = Xf { psi: rf64(s.data, 0), tau: rf64x3(s.data, 8) };
                    let i = h.seg as usize;
                    if i < 4096 {
                        if self.xf.len() <= i {
                            self.xf.resize(i + 1, Xf::ID);
                        }
                        if self.xf[i].psi != x.psi || self.xf[i].tau != x.tau {
                            self.xf[i] = x;
                            self.rev += 1;
                        }
                    }
                }
                sec::FRAME if s.entry >= size::FRAME && h.flags & head::SOLVED != 0 => {
                    // (before the filter has started the window holds no estimate)
                    for e in s.entries() {
                        let f = Frame::get(e);
                        if !f.p.iter().all(|x| x.is_finite()) {
                            continue;
                        }
                        let Some(j) = self.slot(f.id) else { continue };
                        if self.origin.is_none() {
                            self.origin = Some(self.xf_of(h.seg).apply(f.p));
                        }
                        // the trajectory is causal: a frame keeps the pose it had when it was the newest one. The
                        // frames of the start-up window take the window's estimate when the filter starts, where the
                        // run's trajectory does so too (`head::FILL`)
                        let causal = f.flags & frame::NEWEST != 0;
                        let old = self.traj[j];
                        if causal || (h.flags & head::FILL != 0 && !(old.valid && old.causal && old.seg == h.seg)) {
                            self.traj[j] = TrajEnt { valid: true, causal, seg: h.seg, flags: f.flags, t: f.t, p: f.p, q: f.q };
                        }
                    }
                }
                sec::TIMING if s.entry >= size::TIMING && s.count > 0 => {
                    self.timing[k] = [rf32(s.data, 0), rf32(s.data, 4), rf32(s.data, 8)];
                    self.dropped = ru32(s.data, 12);
                }
                sec::POINT if s.entry >= size::POINT => {
                    for e in s.entries() {
                        let q = Point::get(e);
                        let depth = q.flags & pt::TRI != 0 && q.rho >= RHO_FAR && q.rho.is_finite();
                        let w = if depth {
                            let r = 1.0 / q.rho as f64;
                            [h.origin[0] + q.anchor[0] as f64 + q.dir[0] as f64 * r, h.origin[1] + q.anchor[1] as f64 + q.dir[1] as f64 * r, h.origin[2] + q.anchor[2] as f64 + q.dir[2] as f64 * r]
                        } else {
                            [0.0; 3]
                        };
                        self.live.insert(q.id, LivePt { p: w, rel: if depth { q.sr / q.rho } else { f32::NAN }, kind: q.kind, flags: q.flags, seg: h.seg, frame: m.frame, depth });
                    }
                    // the points that are no longer published have left the estimator: frozen into the map
                    let mut gone: Vec<MapPt> = Vec::new();
                    self.live.retain(|_, q| {
                        if q.frame == m.frame {
                            return true;
                        }
                        if q.depth {
                            gone.push(MapPt { p: q.p, rel: q.rel, kind: q.kind, flags: q.flags, seg: q.seg, frame: q.frame });
                        }
                        false
                    });
                    // (in the order of the frames they were last seen in: the page draws the map up to a frame)
                    gone.sort_by_key(|p| p.frame);
                    for p in gone {
                        self.freeze(p);
                    }
                }
                _ => {}
            }
        }
    }
}
