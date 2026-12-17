//! Backward smoothing, backward side: `srif smooth <records> <causal trajectory> <out> [<calibration table>]` (the
//! records are written by the estimator with `RTS=<file>`, rts.rs; design: report/consider_rts_design.md of the
//! estimator directory, 3.3 and 8.2).
//!
//! The records are read from the last to the first. The final record gives the values of the frames and keyrigs at
//! the end of the run; for every record before it, `dr` is the smoothed value of each variable of its R minus its
//! value at the capture (`Nav64::minus`, the tangent of `nav::boxminus`; for a calibration column as RTSCAL says,
//! below), and the smoothed state of what left is `state [+] (e0 + S dr)` (`Nav64::plus`, as `nav::boxplus`). A frame
//! adopted as a keyrig takes its velocity and biases from its own record and its pose from the keyrig's smoothed
//! pose. No relinearization.
//!
//! The calibration (RTSCAL, default 0):
//!   0  no correction: `dr` of a calibration column is zero;
//!   1  the final calibration carried back as a constant: final entry of `dense_delta` minus the stored one;
//!   2  the walk smoothed (the calibration records of `cal_walk` and of the release of the safe start): the smoothed
//!      calibration of the epochs from the final record back to the last calibration record read is `c*`; a
//!      calibration record gives the epochs before it `stored + e0 + S dr` (dr of the new copy `c* - stored`);
//!      frame, adoption and keyrig records use `c* - stored`. A column flagged as artificial phase (under the safe
//!      start's hold or opening) is carried back unchanged, and the other columns of that record are taken from its
//!      second conditional (given R and the flagged columns at their carried values);
//!   3  the walk smoothed everywhere as recorded (the filter's model taken literally).
//! A calibration record without a conditional carries the calibration back unchanged (counted).
//!
//! The output has one line per line of the causal trajectory, in the format of `io::traj_line`: the smoothed state
//! where a frame has a record with a conditional (or is in the final window), the causal line otherwise. The
//! optional 4th argument: one line per calibration record (prev epoch, time, step; per calibration column the stored
//! (causal) entry of `dense_delta` and the smoothed one; nan for a column not in the record).
//!
//! A run of several segments (`<causal trajectory>.seg` with more than one segment line; rts.rs, restart.rs): each
//! segment k is smoothed with its own records, `<records>.seg<k>` for an ended segment and `<records>` for the last,
//! and its smoothed states are mapped into the trajectory's frame by the segment's map as the run applied it (the kind
//! 6 record; `restart::Yaw::apply` in `Real`, so a state equal to the causal one gives the causal line) and written on
//! the lines of the segment's time range (first to last kept pose) only. An ended segment's records go on past its
//! last kept frame h up to the frame of the declaration and have no final record: its pass is cut (`run_cut`,
//! `find_cut`) at the record with which h left the window or was adopted as a keyrig, the records after it are
//! ignored, and the pass starts there as if the run had ended at that record's capture (`Smoother::seed`: every
//! variable of its R at its stored value, h at `state [+] e0`). Without a conditional of h's own, it starts from the
//! frame record with a conditional of the latest frame before h. RTSCAL 1 to 3 take the cut record's calibration as
//! the final one (columns not in its R, the considered ones, are never used). A missing `<records>.seg<k>`, or one
//! without the segment's map, leaves the segment causal. With one segment the pass and its output are as before.
use crate::rts::{self, CalRecord, Final, Nav64, RVar, Rec, Record, SegXf, KIND_ADOPT, KIND_KEYRIG, SUB_RELEASE, VK_CAL, VK_FRAME};
use std::collections::BTreeMap;

/// a line of the calibration table: prev epoch, time, step, the columns, their stored and smoothed entries
#[derive(Clone, Debug)]
pub struct CalRow {
    pub prev: i32,
    pub t: f64,
    pub sub: u32,
    pub cols: Vec<u32>,
    pub stored: Vec<f64>,
    pub smoothed: Vec<f64>,
}

/// The backward recursion over the records (fed from the last to the first).
pub struct Smoother {
    /// RTSCAL (0 .. 3, above)
    pub mode: u8,
    /// the smoothed value of every frame and keyrig seen so far, and whether it comes from a record with a
    /// conditional (or the final record); a record without one leaves the state the frame had when it left
    pub frames: BTreeMap<i32, (Nav64, bool)>,
    pub keyrigs: BTreeMap<i32, (Nav64, bool)>,
    /// the final `dense_delta` of the calibration columns
    pub cal: Vec<f64>,
    /// (RTSCAL 2, 3) the smoothed calibration of the epochs up to `cal_lo`, the `prev` of the calibration record read
    /// last (None: the epochs of the final record), back to the calibration record before it
    pub calv: Vec<f64>,
    pub cal_lo: Option<i32>,
    /// the names of the calibration columns (from the record file)
    pub names: Vec<String>,
    /// the frames with a smoothed state: identifier -> (time, state)
    pub out: BTreeMap<i32, (f64, Nav64)>,
    /// keep a `CalRow` per calibration record (the table)
    pub keep_cal: bool,
    pub cal_rows: Vec<CalRow>,
    /// records with and without a conditional; variables of R without a smoothed value (taken as not moved)
    pub n_valid: usize,
    pub n_invalid: usize,
    pub n_missing: usize,
    pub n_final: usize,
    /// calibration records: read, of the release; smoothed; carried back for lack of a valid record; with a flagged
    /// column (RTSCAL 2), flagged columns carried; frame records whose epoch is after the `prev` of the calibration
    /// record read last (an order that should not occur)
    pub n_cal: usize,
    pub n_cal_release: usize,
    pub n_cal_valid: usize,
    pub n_cal_carried: usize,
    pub n_cal_flag_recs: usize,
    pub n_cal_flag_cols: usize,
    pub flagged: Vec<bool>,
    pub n_epoch_bad: usize,
    /// (a run of several segments) the map of the segment's world into the trajectory's frame (kind 6 record)
    pub xf: Option<SegXf>,
    /// (an ended segment) starts from a cut record (`seed`)
    pub n_seed: usize,
}

/// dr of the variables of R: frames and keyrigs their smoothed value minus the stored one (none: zero, counted in
/// `missing`), calibration columns `cal[j] - stored` (`cal` None: zero)
fn dr_of(frames: &BTreeMap<i32, (Nav64, bool)>, keyrigs: &BTreeMap<i32, (Nav64, bool)>, rvars: &[RVar], cal: Option<&[f64]>, missing: &mut usize) -> Vec<f64> {
    let mut dr: Vec<f64> = Vec::with_capacity(rts::nrc_of(rvars));
    for v in rvars {
        if v.kind == VK_CAL {
            for (q, &j) in v.comps.iter().enumerate() {
                // (a column without a value: NaN in the start of an ended segment, `Smoother::seed`)
                let d = match (cal.and_then(|c| c.get(j as usize)), v.vals.get(q)) {
                    (Some(&c), Some(&s)) if !c.is_nan() => c - s,
                    _ => 0.0,
                };
                dr.push(d);
            }
            continue;
        }
        let sm = if v.kind == VK_FRAME { frames.get(&v.id).map(|x| x.0) } else { keyrigs.get(&v.id).map(|x| x.0) };
        match sm {
            Some(x) => {
                let d = x.minus(&v.nav);
                for &c in &v.comps {
                    dr.push(d[c as usize]);
                }
            }
            None => {
                *missing += 1;
                for _ in &v.comps {
                    dr.push(0.0);
                }
            }
        }
    }
    dr
}
/// `init` + row i of a row-major matrix with `x.len()` columns times `x`, summed in this order (the order of the
/// first version: smoothed values of RTSCAL 0 and 1 bit for bit as then)
fn row_dot(init: f64, s: &[f64], i: usize, x: &[f64]) -> f64 {
    let n = x.len();
    let mut y = init;
    for (a, b) in s[i * n..(i + 1) * n].iter().zip(x.iter()) {
        y += a * b;
    }
    y
}

impl Smoother {
    pub fn new(mode: u8) -> Self {
        Smoother {
            mode,
            frames: BTreeMap::new(),
            keyrigs: BTreeMap::new(),
            cal: Vec::new(),
            calv: Vec::new(),
            cal_lo: None,
            names: Vec::new(),
            out: BTreeMap::new(),
            keep_cal: false,
            cal_rows: Vec::new(),
            n_valid: 0,
            n_invalid: 0,
            n_missing: 0,
            n_final: 0,
            n_cal: 0,
            n_cal_release: 0,
            n_cal_valid: 0,
            n_cal_carried: 0,
            n_cal_flag_recs: 0,
            n_cal_flag_cols: 0,
            flagged: Vec::new(),
            n_epoch_bad: 0,
            xf: None,
            n_seed: 0,
        }
    }
    pub fn apply(&mut self, r: &Rec) {
        match r {
            Rec::Final(f) => self.start(f),
            Rec::Frame(rec) => self.step(rec),
            Rec::Cal(c) => self.cal_step(c),
            Rec::Names(n) => self.names = n.clone(),
            Rec::Xf(x) => self.xf = Some(*x),
        }
    }
    /// The start of the backward pass of an ended segment at its cut record `rec` (a frame record with a
    /// conditional), as if the run had ended at the record's capture: every variable of its R takes the value stored
    /// in the R list (frames, keyrigs, calibration entries: the role of the final record; a frame of R whose time is in
    /// `times` gets that value as its smoothed state), then the record itself is applied with dr = 0 (its frame takes
    /// `state [+] e0`). Calibration columns not in the R list (the considered ones, which no record conditions on) are
    /// NaN.
    pub fn seed(&mut self, rec: &Record, times: &BTreeMap<i32, f64>) {
        self.n_seed += 1;
        let ncal = rec.rvars.iter().filter(|v| v.kind == VK_CAL).flat_map(|v| v.comps.iter()).map(|&j| j as usize + 1).max().unwrap_or(0);
        let mut cal = vec![f64::NAN; ncal];
        for v in &rec.rvars {
            match v.kind {
                VK_CAL => {
                    for (q, &j) in v.comps.iter().enumerate() {
                        if let Some(&x) = v.vals.get(q) {
                            cal[j as usize] = x;
                        }
                    }
                }
                VK_FRAME => {
                    self.frames.insert(v.id, (v.nav, true));
                    if let Some(&t) = times.get(&v.id) {
                        self.out.insert(v.id, (t, v.nav));
                    }
                }
                _ => {
                    self.keyrigs.insert(v.id, (v.nav, true));
                }
            }
        }
        self.cal = cal.clone();
        self.calv = cal;
        self.cal_lo = None;
        self.step(rec);
    }
    fn start(&mut self, f: &Final) {
        self.n_final += 1;
        for &(id, t, x) in &f.frames {
            self.frames.insert(id, (x, true));
            self.out.insert(id, (t, x));
        }
        for &(id, _, x) in &f.keyrigs {
            self.keyrigs.insert(id, (x, true));
        }
        self.cal = f.cal.clone();
        self.calv = f.cal.clone();
        self.cal_lo = None;
    }
    /// e0 + S dr of a record with a conditional, at its components (zero elsewhere)
    fn delta(&mut self, rec: &Record) -> [f64; 15] {
        let cal: Option<&[f64]> = match self.mode {
            0 => None,
            1 => Some(&self.cal),
            _ => Some(&self.calv),
        };
        if self.mode >= 2 {
            // (the calibration record read last gives the epochs up to its `prev`: a frame record read after it must
            // be of one of them)
            if let Some(lo) = self.cal_lo {
                if rec.epoch > lo {
                    self.n_epoch_bad += 1;
                }
            }
        }
        let dr = dr_of(&self.frames, &self.keyrigs, &rec.rvars, cal, &mut self.n_missing);
        let mut d15 = [0.0f64; 15];
        for (i, &c) in rec.ecomps.iter().enumerate() {
            d15[c as usize] = row_dot(rec.e0[i], &rec.s, i, &dr);
        }
        d15
    }
    /// one record of a frame or keyrig, backwards
    pub fn step(&mut self, rec: &Record) {
        let ne = rec.ecomps.len();
        let ok = rec.valid && ne > 0 && rec.e0.len() == ne && rec.s.len() == ne * rec.nrc() && rec.ecomps.iter().all(|&c| c < 15);
        if !ok {
            // no conditional: the state at leaving goes to the records before (their variable of R), the frame keeps
            // its causal line
            self.n_invalid += 1;
            if rec.kind == KIND_KEYRIG {
                self.keyrigs.insert(rec.id, (rec.state, false));
            } else {
                let mut x = rec.state;
                if rec.kind == KIND_ADOPT {
                    if let Some(&(k, _)) = self.keyrigs.get(&rec.id) {
                        x.p = k.p;
                        x.r = k.r;
                    }
                }
                self.frames.insert(rec.id, (x, false));
            }
            return;
        }
        self.n_valid += 1;
        let d = self.delta(rec);
        let x = rec.state.plus(&d);
        if rec.kind == KIND_KEYRIG {
            self.keyrigs.insert(rec.id, (x, true));
        } else if rec.kind == KIND_ADOPT {
            // velocity and biases from this record; the pose is the keyrig's (from its record or the final one)
            let (y, good) = match self.keyrigs.get(&rec.id) {
                Some(&(k, good)) => {
                    let mut y = x;
                    y.p = k.p;
                    y.r = k.r;
                    (y, good)
                }
                None => (x, false),
            };
            self.frames.insert(rec.id, (y, good));
            if good {
                self.out.insert(rec.id, (rec.t, y));
            }
        } else {
            self.frames.insert(rec.id, (x, true));
            self.out.insert(rec.id, (rec.t, x));
        }
    }
    /// one calibration record, backwards (RTSCAL 2, 3: `calv` becomes the calibration of the epochs before it)
    pub fn cal_step(&mut self, c: &CalRecord) {
        self.n_cal += 1;
        if c.sub == SUB_RELEASE {
            self.n_cal_release += 1;
        }
        let ne = c.cols.len();
        let nc = self.calv.len();
        if self.flagged.len() < nc {
            self.flagged.resize(nc, false);
        }
        let nf = c.n_flagged();
        let shape = ne > 0 && c.vals.len() == ne && c.flags.len() == ne && c.cols.iter().all(|&j| (j as usize) < nc);
        let ok = shape && c.valid && c.e0.len() == ne && c.s.len() == ne * c.nrc() && c.e02.len() == c.cols2.len() && c.s2.len() == c.cols2.len() * (c.nrc() + nf);
        if self.mode >= 2 {
            if !ok {
                // (an epoch without a valid record: carried back unchanged)
                self.n_cal_carried += 1;
            } else {
                self.n_cal_valid += 1;
                let dr = dr_of(&self.frames, &self.keyrigs, &c.rvars, Some(&self.calv), &mut self.n_missing);
                let mut new = self.calv.clone();
                for (i, &j) in c.cols.iter().enumerate() {
                    new[j as usize] = c.vals[i] + row_dot(c.e0[i], &c.s, i, &dr);
                }
                if self.mode == 2 && nf > 0 {
                    // the artificial phase: the flagged columns carried back unchanged, the others given them
                    self.n_cal_flag_recs += 1;
                    let mut dr2 = dr.clone();
                    for (i, &j) in c.cols.iter().enumerate() {
                        if c.flags[i] {
                            new[j as usize] = self.calv[j as usize];
                            dr2.push(self.calv[j as usize] - c.vals[i]);
                            self.n_cal_flag_cols += 1;
                            self.flagged[j as usize] = true;
                        }
                    }
                    for (u, &j) in c.cols2.iter().enumerate() {
                        let i = c.cols.iter().position(|&q| q == j).unwrap();
                        new[j as usize] = c.vals[i] + row_dot(c.e02[u], &c.s2, u, &dr2);
                    }
                }
                self.calv = new;
            }
        }
        if self.keep_cal && shape {
            let smoothed: Vec<f64> = c
                .cols
                .iter()
                .enumerate()
                .map(|(i, &j)| match self.mode {
                    0 => c.vals[i],
                    1 => self.cal[j as usize],
                    _ => self.calv[j as usize],
                })
                .collect();
            self.cal_rows.push(CalRow { prev: c.prev, t: c.t, sub: c.sub, cols: c.cols.clone(), stored: c.vals.clone(), smoothed });
        }
        self.cal_lo = Some(c.prev);
    }
}

/// a causal trajectory line with the state replaced (the other fields as they are), or None when the line is not
/// one of `io::traj_line`
fn smoothed_line(tok: &[&str], t: f64, x: &Nav64) -> Option<String> {
    if tok.len() != 21 {
        return None;
    }
    let nobs: usize = tok[17].parse().ok()?;
    let npts: usize = tok[18].parse().ok()?;
    let n_gate: i64 = tok[19].parse().ok()?;
    let total: f64 = tok[20].parse().ok()?;
    Some(crate::io::traj_line(t, &x.to_nav(), nobs, npts, n_gate, total))
}

/// the calibration table (4th argument of `srif smooth`), in file order
fn cal_table(sm: &Smoother) -> String {
    let nc = sm.cal.len();
    let name = |j: usize| sm.names.get(j).cloned().unwrap_or_else(|| format!("c{}", j));
    let mut o = String::from("# prev t sub");
    for j in 0..nc {
        o.push_str(&format!(" {}:c {}:s", name(j), name(j)));
    }
    o.push_str(&format!("   (RTSCAL {}; entries of dense_delta: c causal (stored at the step), s smoothed)\n", sm.mode));
    for r in sm.cal_rows.iter().rev() {
        o.push_str(&format!("{} {} {}", r.prev, crate::fmt::g(r.t, 15), r.sub));
        for j in 0..nc {
            match r.cols.iter().position(|&q| q as usize == j) {
                Some(i) => o.push_str(&format!(" {} {}", crate::fmt::g(r.stored[i], 10), crate::fmt::g(r.smoothed[i], 10))),
                None => o.push_str(" nan nan"),
            }
        }
        o.push('\n');
    }
    o
}

// ---- runs of several segments

/// what the backward pass of an ended segment needs of a record before reading it in full
#[derive(Clone, Copy, Debug)]
pub struct Head {
    pub kind: u32,
    pub id: i32,
    pub t: f64,
    pub valid: bool,
    pub epoch: i32,
}
/// where the backward pass of an ended segment starts
#[derive(Clone, Copy, Debug)]
pub struct Cut {
    /// the cut record's position in the file (0: the first record) and its frame, time, epoch
    pub pos: usize,
    pub id: i32,
    pub t: f64,
    pub epoch: i32,
    /// the record of frame h itself (false: h's record has no conditional or is missing, the last valid frame record
    /// before h in time is taken)
    pub own: bool,
    /// h's record was found without a conditional
    pub h_invalid: bool,
    /// records after the cut, ignored
    pub ignored: usize,
}
/// The cut of an ended segment whose last kept frame h has time `t_h` (matched as the trajectory prints a time, 12
/// digits): the record with which h left the window or was adopted as a keyrig (`heads` in file order) when it has a
/// conditional; else the frame record with a conditional of the latest frame before h. None: no such record.
pub fn find_cut(heads: &[Head], t_h: f64) -> Option<Cut> {
    let key = crate::fmt::g(t_h, 12);
    let leaves = |h: &Head| h.kind == rts::KIND_LEAVE || h.kind == KIND_ADOPT;
    let own = heads.iter().rposition(|h| leaves(h) && crate::fmt::g(h.t, 12) == key);
    let (pos, is_own) = match own {
        Some(p) if heads[p].valid => (p, true),
        _ => {
            let mut best: Option<usize> = None;
            for (p, h) in heads.iter().enumerate() {
                if leaves(h) && h.valid && h.t < t_h && best.map_or(true, |b| h.t >= heads[b].t) {
                    best = Some(p);
                }
            }
            (best?, false)
        }
    };
    let h = heads[pos];
    Some(Cut { pos, id: h.id, t: h.t, epoch: h.epoch, own: is_own, h_invalid: own.is_some() && !is_own, ignored: heads.len() - 1 - pos })
}
/// The backward pass of an ended segment over its record file `r`: an index pass (the records' heads, the frame times,
/// the segment's map), the cut (`find_cut`), then the records from the cut back to the first, the cut record by
/// `Smoother::seed`, every record after it ignored. None for the cut: no record to start from (nothing smoothed).
pub fn run_cut<R: std::io::Read + std::io::Seek>(r: &mut R, mode: u8, keep_cal: bool, t_h: f64) -> Result<(Smoother, Option<Cut>, usize), String> {
    let mut heads: Vec<Head> = Vec::new();
    let mut times: BTreeMap<i32, f64> = BTreeMap::new();
    let mut xf: Option<SegXf> = None;
    let n = rts::read_rev(r, |rec| match rec {
        Rec::Frame(x) => {
            times.entry(x.id).or_insert(x.t);
            heads.push(Head { kind: x.kind, id: x.id, t: x.t, valid: x.valid, epoch: x.epoch });
        }
        Rec::Xf(x) => {
            xf = Some(x);
            heads.push(Head { kind: rts::KIND_XF, id: -1, t: f64::NAN, valid: false, epoch: -1 });
        }
        Rec::Final(f) => {
            for &(id, t, _) in &f.frames {
                times.entry(id).or_insert(t);
            }
            heads.push(Head { kind: rts::KIND_FINAL, id: -1, t: f64::NAN, valid: false, epoch: -1 });
        }
        Rec::Cal(c) => heads.push(Head { kind: rts::KIND_CAL, id: -1, t: c.t, valid: c.valid, epoch: c.prev }),
        Rec::Names(_) => heads.push(Head { kind: rts::KIND_NAMES, id: -1, t: f64::NAN, valid: false, epoch: -1 }),
    })?;
    heads.reverse();
    let mut sm = Smoother::new(mode);
    sm.keep_cal = keep_cal;
    sm.xf = xf;
    let cut = match find_cut(&heads, t_h) {
        Some(c) => c,
        None => return Ok((sm, None, n)),
    };
    let mut j = 0usize;
    r.seek(std::io::SeekFrom::Start(0)).map_err(|e| e.to_string())?;
    rts::read_rev(r, |rec| {
        let pos = n - 1 - j;
        j += 1;
        if pos > cut.pos {
            return;
        }
        match (&rec, pos == cut.pos) {
            (Rec::Frame(x), true) => sm.seed(x, &times),
            (Rec::Xf(_), _) => {}
            _ => sm.apply(&rec),
        }
    })?;
    Ok((sm, Some(cut), n))
}

/// a segment line of `<trajectory>.seg`: index, first and last kept pose (frame, time as printed), yaw (deg) and
/// translation as printed
#[derive(Clone, Debug)]
struct SegLine {
    seg: usize,
    first: Option<(i64, String)>,
    last: Option<(i64, String)>,
    yaw_deg: f64,
    tau: [f64; 3],
}
/// the segment lines of the segment file (None: no file)
fn read_seg_file(path: &str) -> Option<Result<Vec<SegLine>, String>> {
    let text = std::fs::read_to_string(path).ok()?;
    let mut out = Vec::new();
    for line in text.lines() {
        if line.starts_with('#') || line.trim().is_empty() {
            continue;
        }
        let tok: Vec<&str> = line.split_whitespace().collect();
        if tok.len() < 14 {
            return Some(Err(format!("{}: a segment line of {} fields: {}", path, tok.len(), line)));
        }
        let pose = |f: &str, t: &str| -> Option<(i64, String)> { f.parse::<i64>().ok().map(|f| (f, t.to_string())) };
        let num = |s: &str| s.parse::<f64>().unwrap_or(f64::NAN);
        out.push(SegLine {
            seg: match tok[0].parse() {
                Ok(k) => k,
                Err(_) => return Some(Err(format!("{}: segment index {}", path, tok[0]))),
            },
            first: pose(tok[1], tok[2]),
            last: pose(tok[3], tok[4]),
            yaw_deg: num(tok[5]),
            tau: [num(tok[6]), num(tok[7]), num(tok[8])],
        });
    }
    for (k, s) in out.iter().enumerate() {
        if s.seg != k {
            return Some(Err(format!("{}: segment {} on line {} of the segments", path, s.seg, k)));
        }
    }
    Some(Ok(out))
}

/// one segment's smoothed states for the lines of its time range [t0, t1]
struct SegOut {
    t0: f64,
    t1: f64,
    by_t: BTreeMap<String, (f64, Nav64)>,
    yaw: crate::restart::Yaw,
    lines_sm: usize,
    lines_causal: usize,
}

/// `srif smooth` on a run of several segments (`<causal trajectory>.seg` with more than one segment): every segment
/// with its own records (`<records>.seg<k>` for the ended ones, `<records>` for the last), its smoothed states mapped
/// into the trajectory's frame by the segment's map as the run applied it (kind 6 record)
fn main_segments(args: &[String], mode: u8, segs: &[SegLine]) -> i32 {
    let last = segs.len() - 1;
    let keep_cal = args.len() > 5;
    let mut outs: Vec<SegOut> = Vec::new();
    let mut table = String::new();
    let (mut tot_rec, mut tot_valid, mut tot_invalid, mut tot_missing) = (0usize, 0usize, 0usize, 0usize);
    eprintln!("smooth: {} segments ({}.seg); RTSCAL {}", segs.len(), args[3], mode);
    for s in segs {
        let k = s.seg;
        let (Some(first), Some(lastp)) = (s.first.clone(), s.last.clone()) else {
            eprintln!("smooth: segment {}: no pose kept, nothing to smooth", k);
            continue;
        };
        let (t0, t1) = (first.1.parse::<f64>().unwrap_or(f64::NAN), lastp.1.parse::<f64>().unwrap_or(f64::NAN));
        let path = if k == last { args[2].clone() } else { rts::seg_file_name(&args[2], k) };
        let mut f = match std::fs::File::open(&path) {
            Ok(f) => f,
            Err(e) => {
                eprintln!("smooth: segment {}: cannot open {} ({}): the segment stays causal", k, path, e);
                continue;
            }
        };
        let res = if k == last {
            let mut sm = Smoother::new(mode);
            sm.keep_cal = keep_cal;
            rts::read_rev(&mut f, |r| sm.apply(&r)).map(|n| (sm, None, n))
        } else {
            run_cut(&mut f, mode, keep_cal, t1)
        };
        let (sm, cut, nrec) = match res {
            Ok(x) => x,
            Err(e) => {
                eprintln!("smooth: segment {}: {}: {}: the segment stays causal", k, path, e);
                continue;
            }
        };
        // the segment's map: exactly as the run applied it (the segment file prints it rounded)
        let yaw = match sm.xf {
            Some(x) if x.seg as usize == k => {
                let dpsi = x.psi.to_degrees() - s.yaw_deg;
                let dtau = ((x.tau[0] - s.tau[0]).powi(2) + (x.tau[1] - s.tau[1]).powi(2) + (x.tau[2] - s.tau[2]).powi(2)).sqrt();
                eprintln!(
                    "smooth: segment {}: map {} (the segment file's rounded values differ by {} deg in yaw, {} m in translation)",
                    k,
                    if x.ident { "identity".to_string() } else { format!("yaw {} deg, translation {} {} {} m", crate::fmt::g(x.psi.to_degrees(), 17), crate::fmt::g(x.tau[0], 17), crate::fmt::g(x.tau[1], 17), crate::fmt::g(x.tau[2], 17)) },
                    crate::fmt::g6(dpsi),
                    crate::fmt::g6(dtau)
                );
                x.yaw()
            }
            Some(x) => {
                eprintln!("smooth: segment {}: {} holds the map of segment {}: the segment stays causal", k, path, x.seg);
                continue;
            }
            // (the first segment keeps its own world: no map needed)
            None if k == 0 => crate::restart::Yaw::identity(),
            None => {
                eprintln!("smooth: segment {}: {} holds no map of the segment's world (records of an earlier binary?): the segment stays causal", k, path);
                continue;
            }
        };
        match (&cut, k == last) {
            (_, true) => {
                if sm.n_final == 0 {
                    eprintln!("smooth: segment {}: {} has no final record (a run that did not end?): the variables still present at its end are taken as not moved", k, path);
                }
            }
            (None, false) => {
                eprintln!("smooth: segment {}: {} has no frame record with a conditional at or before its last kept frame {} (t {}): the segment stays causal", k, path, lastp.0, lastp.1);
                continue;
            }
            (Some(c), false) => {
                if c.own && i64::from(c.id) != lastp.0 {
                    eprintln!("smooth: segment {}: the record at the time of the last kept frame is of frame {}, the segment file says {}", k, c.id, lastp.0);
                }
                if !c.own {
                    eprintln!(
                        "smooth: segment {}: the record of its last kept frame {} (t {}) {}: the pass starts from the last frame record with a conditional before it, frame {} (t {}); the frames in between keep their causal lines unless they were variables of that record",
                        k,
                        lastp.0,
                        lastp.1,
                        if c.h_invalid { "has no conditional" } else { "is missing" },
                        c.id,
                        crate::fmt::g(c.t, 12)
                    );
                }
            }
        }
        if keep_cal {
            table.push_str(&format!("# segment {}\n", k));
            table.push_str(&cal_table(&sm));
        }
        let by_t: BTreeMap<String, (f64, Nav64)> = sm.out.values().map(|&(t, x)| (crate::fmt::g(t, 12), (t, x))).collect();
        eprintln!(
            "smooth: segment {}: {} records ({} with a conditional, {} without, final {}{}), variables without a smoothed value {}, smoothed states {}",
            k,
            nrec,
            sm.n_valid,
            sm.n_invalid,
            sm.n_final,
            match &cut {
                Some(c) => format!(
                    "; cut at the record of frame {} (t {}, epoch {}{}), {} records after it ignored",
                    c.id,
                    crate::fmt::g(c.t, 12),
                    c.epoch,
                    if c.own { ", the last kept frame" } else { "" },
                    c.ignored
                ),
                None => String::new(),
            },
            sm.n_missing,
            by_t.len()
        );
        tot_rec += nrec;
        tot_valid += sm.n_valid;
        tot_invalid += sm.n_invalid;
        tot_missing += sm.n_missing;
        outs.push(SegOut { t0, t1, by_t, yaw, lines_sm: 0, lines_causal: 0 });
    }
    let text = match std::fs::read_to_string(&args[3]) {
        Ok(t) => t,
        Err(e) => {
            eprintln!("smooth: cannot read {}: {}", args[3], e);
            return 1;
        }
    };
    let mut o = String::with_capacity(text.len() + 1024);
    let (mut n_sm, mut n_causal, mut n_outside) = (0usize, 0usize, 0usize);
    for line in text.lines() {
        let tok: Vec<&str> = line.split_whitespace().collect();
        let tl = tok.first().and_then(|t0| t0.parse::<f64>().ok());
        let seg = tl.and_then(|tl| outs.iter_mut().find(|s| s.t0 <= tl && tl <= s.t1));
        let s = match (seg, tok.first()) {
            (Some(sg), Some(t0)) => {
                let l = sg.by_t.get(*t0).and_then(|&(t, x)| smoothed_line_xf(&tok, t, &x, &sg.yaw));
                match l {
                    Some(_) => sg.lines_sm += 1,
                    None => sg.lines_causal += 1,
                }
                l
            }
            _ => {
                n_outside += 1;
                None
            }
        };
        match s {
            Some(l) => {
                o.push_str(&l);
                n_sm += 1;
            }
            None => {
                o.push_str(line);
                o.push('\n');
                n_causal += 1;
            }
        }
    }
    if let Err(e) = std::fs::write(&args[4], o) {
        eprintln!("smooth: cannot write {}: {}", args[4], e);
        return 1;
    }
    if keep_cal {
        if let Err(e) = std::fs::write(&args[5], table) {
            eprintln!("smooth: cannot write {}: {}", args[5], e);
            return 1;
        }
    }
    let per: Vec<String> = outs.iter().map(|s| format!("{}/{}", s.lines_sm, s.lines_causal)).collect();
    eprintln!(
        "smooth: {} records in {} files ({} with a conditional, {} without), variables without a smoothed value {}, RTSCAL {}; lines smoothed {}, causal {} (per segment smoothed/causal: {}; outside every segment {})",
        tot_rec,
        outs.len(),
        tot_valid,
        tot_invalid,
        tot_missing,
        mode,
        n_sm,
        n_causal,
        per.join(" "),
        n_outside
    );
    0
}

/// `smoothed_line` with the state mapped into the trajectory's frame first (`Yaw::apply` in `Real`, as the run)
fn smoothed_line_xf(tok: &[&str], t: f64, x: &Nav64, yaw: &crate::restart::Yaw) -> Option<String> {
    if tok.len() != 21 {
        return None;
    }
    let nobs: usize = tok[17].parse().ok()?;
    let npts: usize = tok[18].parse().ok()?;
    let n_gate: i64 = tok[19].parse().ok()?;
    let total: f64 = tok[20].parse().ok()?;
    Some(crate::io::traj_line(t, &yaw.apply(&x.to_nav()), nobs, npts, n_gate, total))
}

/// `srif smooth <records> <causal trajectory> <out> [<calibration table>]`; RTSCAL=0 .. 3 (default 0)
pub fn main(args: &[String]) -> i32 {
    if args.len() < 5 {
        eprintln!("usage: srif smooth <records (RTS=<file> of a run)> <causal trajectory> <out> [<calibration table>]");
        return 2;
    }
    let m = crate::config::env("RTSCAL", 0.0);
    if !(m == 0.0 || m == 1.0 || m == 2.0 || m == 3.0) {
        eprintln!("smooth: RTSCAL={} (0: no calibration correction, 1: the final calibration as a constant, 2: the walk smoothed with the safe start's phase carried, 3: the walk smoothed as recorded)", m);
        return 2;
    }
    let mode = m as u8;
    // (a run of several segments: each with its own records)
    match read_seg_file(&format!("{}.seg", args[3])) {
        Some(Ok(segs)) if segs.len() > 1 => return main_segments(args, mode, &segs),
        Some(Err(e)) => {
            eprintln!("smooth: {}", e);
            return 1;
        }
        _ => {}
    }
    let mut f = match std::fs::File::open(&args[2]) {
        Ok(f) => f,
        Err(e) => {
            eprintln!("smooth: cannot open {}: {}", args[2], e);
            return 1;
        }
    };
    let mut sm = Smoother::new(mode);
    sm.keep_cal = args.len() > 5;
    let nrec = match rts::read_rev(&mut f, |r| sm.apply(&r)) {
        Ok(n) => n,
        Err(e) => {
            eprintln!("smooth: {}: {}", args[2], e);
            return 1;
        }
    };
    if sm.n_final == 0 {
        eprintln!("smooth: {} has no final record (a run that did not end?): the variables still present at its end are taken as not moved", args[2]);
    }
    let text = match std::fs::read_to_string(&args[3]) {
        Ok(t) => t,
        Err(e) => {
            eprintln!("smooth: cannot read {}: {}", args[3], e);
            return 1;
        }
    };
    // the smoothed states by the time as the trajectory writes it (the frame times are the stamps the lines have)
    let by_t: BTreeMap<String, (f64, Nav64)> = sm.out.values().map(|&(t, x)| (crate::fmt::g(t, 12), (t, x))).collect();
    let mut o = String::with_capacity(text.len() + 1024);
    let (mut n_sm, mut n_causal) = (0usize, 0usize);
    for line in text.lines() {
        let tok: Vec<&str> = line.split_whitespace().collect();
        let s = match tok.first().and_then(|t0| by_t.get(*t0)) {
            Some(&(t, x)) => smoothed_line(&tok, t, &x),
            None => None,
        };
        match s {
            Some(l) => {
                o.push_str(&l);
                n_sm += 1;
            }
            None => {
                o.push_str(line);
                o.push('\n');
                n_causal += 1;
            }
        }
    }
    if let Err(e) = std::fs::write(&args[4], o) {
        eprintln!("smooth: cannot write {}: {}", args[4], e);
        return 1;
    }
    if sm.keep_cal {
        if let Err(e) = std::fs::write(&args[5], cal_table(&sm)) {
            eprintln!("smooth: cannot write {}: {}", args[5], e);
            return 1;
        }
    }
    eprintln!(
        "smooth: {} records ({} with a conditional, {} without, final {}), variables without a smoothed value {}, RTSCAL {}; lines smoothed {}, causal {} (of the smoothed states {} found no line)",
        nrec,
        sm.n_valid,
        sm.n_invalid,
        sm.n_final,
        sm.n_missing,
        mode,
        n_sm,
        n_causal,
        by_t.len().saturating_sub(n_sm)
    );
    let fl: Vec<String> = sm.flagged.iter().enumerate().filter(|x| *x.1).map(|(j, _)| sm.names.get(j).cloned().unwrap_or_else(|| format!("c{}", j))).collect();
    eprintln!(
        "smooth: calibration records {} (release {}){}",
        sm.n_cal,
        sm.n_cal_release,
        if mode >= 2 {
            format!(
                ": epochs smoothed {}, carried back for lack of a valid record {}; artificial phase (RTSCAL 2): {} records, {} columns carried ({}); frame records out of epoch order {}",
                sm.n_cal_valid,
                sm.n_cal_carried,
                sm.n_cal_flag_recs,
                sm.n_cal_flag_cols,
                if fl.is_empty() { "-".to_string() } else { fl.join(" ") },
                sm.n_epoch_bad
            )
        } else {
            " not used (RTSCAL 0, 1)".to_string()
        }
    );
    0
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::rts::{conditional, RVar, KIND_CAL, KIND_FINAL, KIND_LEAVE, SUB_WALK};
    use nalgebra::{DMatrix, DVector, Matrix3, Vector3};
    fn rnd(s: &mut u64) -> f64 {
        *s = s.wrapping_mul(6364136223846793005).wrapping_add(1442695040888963407);
        ((*s >> 11) as f64) / ((1u64 << 53) as f64) - 0.5
    }
    fn spd(s: &mut u64, n: usize) -> DMatrix<f64> {
        let a = DMatrix::<f64>::from_fn(n, n, |_, _| rnd(&mut *s));
        a.transpose() * &a + DMatrix::<f64>::identity(n, n) * 0.5
    }
    fn spd3(s: &mut u64) -> Matrix3<f64> {
        let a = Matrix3::from_fn(|_, _| rnd(&mut *s));
        a.transpose() * a + Matrix3::identity() * 0.5
    }
    fn v3(s: &mut u64) -> Vector3<f64> {
        Vector3::new(rnd(s), rnd(s), rnd(s))
    }
    fn vn(s: &mut u64, n: usize) -> DVector<f64> {
        DVector::from_iterator(n, (0..n).map(|_| rnd(s)))
    }
    fn at(p: &Vector3<f64>) -> Nav64 {
        Nav64 { p: *p, ..Default::default() }
    }
    fn put(h: &mut DMatrix<f64>, r: usize, c: usize, b: &Matrix3<f64>) {
        for i in 0..3 {
            for j in 0..3 {
                h[(r + i, c + j)] += b[(i, j)];
            }
        }
    }
    /// add block b (any size) at (r, c)
    fn putd(h: &mut DMatrix<f64>, r: usize, c: usize, b: &DMatrix<f64>) {
        for i in 0..b.nrows() {
            for j in 0..b.ncols() {
                h[(r + i, c + j)] += b[(i, j)];
            }
        }
    }
    fn pick(h: &DMatrix<f64>, a: &[usize], b: &[usize]) -> DMatrix<f64> {
        DMatrix::from_fn(a.len(), b.len(), |i, j| h[(a[i], b[j])])
    }
    fn pickv(g: &DVector<f64>, a: &[usize]) -> DVector<f64> {
        DVector::from_iterator(a.len(), a.iter().map(|&i| g[i]))
    }
    /// the quadratic (absolute form 0.5 y' H y + h' y) with the columns `out` eliminated: (H, h) on the others
    fn marg(h: &DMatrix<f64>, hv: &DVector<f64>, out: &[usize]) -> (DMatrix<f64>, DVector<f64>, Vec<usize>) {
        let keep: Vec<usize> = (0..h.nrows()).filter(|c| !out.contains(c)).collect();
        let hi = pick(h, out, out).try_inverse().unwrap();
        let x = pick(h, &keep, out) * hi;
        (pick(h, &keep, &keep) - &x * pick(h, out, &keep), pickv(hv, &keep) - &x * pickv(hv, out), keep)
    }
    fn srow(sm: &DMatrix<f64>) -> Vec<f64> {
        let mut v = Vec::new();
        for i in 0..sm.nrows() {
            for j in 0..sm.ncols() {
                v.push(sm[(i, j)]);
            }
        }
        v
    }
    /// A random walk of 3-vectors with a prior on the first and measurements of every one, run forward as a filter
    /// with a window of two states that writes a record of the older one (its conditional from `rts::conditional`,
    /// the linearization points away from the solution) before marginalizing it, and backward with the smoother
    /// through the file format: equal to the batch least-squares solution (M empty).
    #[test]
    fn chain_equals_batch() {
        let mut s = 11u64;
        let tn = 12usize;
        let w = spd3(&mut s);
        let q: Vec<Matrix3<f64>> = (0..tn).map(|_| spd3(&mut s)).collect();
        let z: Vec<Vector3<f64>> = (0..tn).map(|k| v3(&mut s) + Vector3::new(0.3 * k as f64, 0.0, 0.0)).collect();
        let lam0 = spd3(&mut s);
        let m0 = v3(&mut s);
        let xbar: Vec<Vector3<f64>> = (0..tn).map(|_| 2.0 * v3(&mut s)).collect();
        // batch: cost 0.5 x' H x + h' x
        let nn = 3 * tn;
        let mut hb = DMatrix::<f64>::zeros(nn, nn);
        let mut hv = DVector::<f64>::zeros(nn);
        put(&mut hb, 0, 0, &lam0);
        let l0m = -(lam0 * m0);
        for i in 0..3 {
            hv[i] += l0m[i];
        }
        for k in 0..tn {
            put(&mut hb, 3 * k, 3 * k, &q[k]);
            let qz = -(q[k] * z[k]);
            for i in 0..3 {
                hv[3 * k + i] += qz[i];
            }
            if k > 0 {
                put(&mut hb, 3 * (k - 1), 3 * (k - 1), &w);
                put(&mut hb, 3 * k, 3 * k, &w);
                put(&mut hb, 3 * (k - 1), 3 * k, &(-w));
                put(&mut hb, 3 * k, 3 * (k - 1), &(-w));
            }
        }
        let xb = hb.clone().try_inverse().unwrap() * (-hv.clone());
        // forward: the information on the newest state (absolute form, 0.5 x' L x + eta' x)
        let mut file: Vec<u8> = Vec::new();
        rts::write_header(&mut file).unwrap();
        let mut lam = lam0 + q[0];
        let mut eta = -(lam0 * m0) - q[0] * z[0];
        for k in 1..tn {
            let mut h = DMatrix::<f64>::zeros(6, 6);
            put(&mut h, 0, 0, &(lam + w));
            put(&mut h, 0, 3, &(-w));
            put(&mut h, 3, 0, &(-w));
            put(&mut h, 3, 3, &(w + q[k]));
            let hz = -(q[k] * z[k]);
            let hh = DVector::from_iterator(6, (0..6).map(|i| if i < 3 { eta[i] } else { hz[i - 3] }));
            let xk = DVector::from_iterator(6, (0..6).map(|i| if i < 3 { xbar[k - 1][i] } else { xbar[k][i - 3] }));
            let g = &h * &xk + &hh;
            let (e0, sm) = conditional(&h, &g, &[0, 1, 2], &[3, 4, 5], &[]).unwrap();
            let rec = Record {
                kind: KIND_LEAVE,
                id: (k - 1) as i32,
                epoch: k as i32,
                t: 0.1 * (k - 1) as f64,
                valid: true,
                ecomps: vec![0, 1, 2],
                state: at(&xbar[k - 1]),
                e0: e0.iter().copied().collect(),
                rvars: vec![RVar { kind: VK_FRAME, id: k as i32, comps: vec![0, 1, 2], nav: at(&xbar[k]), vals: vec![] }],
                s: srow(&sm),
            };
            rts::write_rec(&mut file, KIND_LEAVE, &rec.encode()).unwrap();
            // the older state marginalized (exact for a quadratic)
            let hee = Matrix3::from_fn(|i, j| h[(i, j)]);
            let her = Matrix3::from_fn(|i, j| h[(i, 3 + j)]);
            let hrr = Matrix3::from_fn(|i, j| h[(3 + i, 3 + j)]);
            let hi = hee.try_inverse().unwrap();
            let he = Vector3::new(hh[0], hh[1], hh[2]);
            lam = hrr - her.transpose() * hi * her;
            eta = hz - her.transpose() * hi * he;
        }
        let xl = -(lam.try_inverse().unwrap() * eta);
        let fin = Final { frames: vec![((tn - 1) as i32, 0.1 * (tn - 1) as f64, at(&xl))], keyrigs: vec![], cal: vec![] };
        rts::write_rec(&mut file, KIND_FINAL, &fin.encode()).unwrap();
        for mode in [0u8, 1, 3] {
            let mut sm = Smoother::new(mode);
            let n = rts::read_rev(&mut std::io::Cursor::new(file.clone()), |r| sm.apply(&r)).unwrap();
            assert_eq!(n, tn);
            assert_eq!((sm.n_valid, sm.n_invalid, sm.n_missing, sm.n_final), (tn - 1, 0, 0, 1));
            for k in 0..tn {
                let x = sm.out[&(k as i32)].1;
                for i in 0..3 {
                    let b = xb[3 * k + i];
                    assert!((x.p[i] - b).abs() < 1e-6 * (1.0 + b.abs()), "state {} component {}: smoothed {} batch {}", k, i, x.p[i], b);
                }
                assert_eq!(x.r, Matrix3::identity());
            }
        }
    }

    /// The chain of `chain_equals_batch` with the values of R in each record at the filter's estimate at the capture
    /// (as in the estimator, where the capture is at the solve's final estimates; the left states stay away from the
    /// solution): the record file, the batch solution of the first n states with the measurements of those states
    /// only (`batch(n)`), and the filter's estimate of x_k at step k
    struct CutChain {
        file: Vec<u8>,
        tn: usize,
        batch: Box<dyn Fn(usize) -> DVector<f64>>,
        filt: Vec<Vector3<f64>>,
    }
    fn cut_chain(invalid: Option<usize>) -> CutChain {
        let mut s = 31u64;
        let tn = 12usize;
        let w = spd3(&mut s);
        let q: Vec<Matrix3<f64>> = (0..tn).map(|_| spd3(&mut s)).collect();
        let z: Vec<Vector3<f64>> = (0..tn).map(|k| v3(&mut s) + Vector3::new(0.3 * k as f64, 0.0, 0.0)).collect();
        let lam0 = spd3(&mut s);
        let m0 = v3(&mut s);
        let xbar: Vec<Vector3<f64>> = (0..tn).map(|_| 2.0 * v3(&mut s)).collect();
        let (wb, qb, zb) = (w, q.clone(), z.clone());
        let batch = move |n: usize| -> DVector<f64> {
            let nn = 3 * n;
            let mut hb = DMatrix::<f64>::zeros(nn, nn);
            let mut hv = DVector::<f64>::zeros(nn);
            put(&mut hb, 0, 0, &lam0);
            let l0m = -(lam0 * m0);
            for i in 0..3 {
                hv[i] += l0m[i];
            }
            for k in 0..n {
                put(&mut hb, 3 * k, 3 * k, &qb[k]);
                let qz = -(qb[k] * zb[k]);
                for i in 0..3 {
                    hv[3 * k + i] += qz[i];
                }
                if k > 0 {
                    put(&mut hb, 3 * (k - 1), 3 * (k - 1), &wb);
                    put(&mut hb, 3 * k, 3 * k, &wb);
                    put(&mut hb, 3 * (k - 1), 3 * k, &(-wb));
                    put(&mut hb, 3 * k, 3 * (k - 1), &(-wb));
                }
            }
            hb.try_inverse().unwrap() * (-hv)
        };
        let mut file: Vec<u8> = Vec::new();
        rts::write_header(&mut file).unwrap();
        let mut lam = lam0 + q[0];
        let mut eta = -(lam0 * m0) - q[0] * z[0];
        let mut filt = vec![-(lam.try_inverse().unwrap() * eta)];
        for k in 1..tn {
            let mut h = DMatrix::<f64>::zeros(6, 6);
            put(&mut h, 0, 0, &(lam + w));
            put(&mut h, 0, 3, &(-w));
            put(&mut h, 3, 0, &(-w));
            put(&mut h, 3, 3, &(w + q[k]));
            let hz = -(q[k] * z[k]);
            let hh = DVector::from_iterator(6, (0..6).map(|i| if i < 3 { eta[i] } else { hz[i - 3] }));
            // the estimate of x_k at this step (the minimum over both states)
            let hee = Matrix3::from_fn(|i, j| h[(i, j)]);
            let her = Matrix3::from_fn(|i, j| h[(i, 3 + j)]);
            let hrr = Matrix3::from_fn(|i, j| h[(3 + i, 3 + j)]);
            let hi = hee.try_inverse().unwrap();
            let he = Vector3::new(hh[0], hh[1], hh[2]);
            let lam_k = hrr - her.transpose() * hi * her;
            let eta_k = hz - her.transpose() * hi * he;
            let xk = -(lam_k.try_inverse().unwrap() * eta_k);
            filt.push(xk);
            let lin = DVector::from_iterator(6, (0..6).map(|i| if i < 3 { xbar[k - 1][i] } else { xk[i - 3] }));
            let g = &h * &lin + &hh;
            let (e0, sm) = conditional(&h, &g, &[0, 1, 2], &[3, 4, 5], &[]).unwrap();
            let valid = invalid != Some(k - 1);
            let rec = Record {
                kind: KIND_LEAVE,
                id: (k - 1) as i32,
                epoch: k as i32,
                t: 0.1 * (k - 1) as f64,
                valid,
                ecomps: vec![0, 1, 2],
                state: at(&xbar[k - 1]),
                e0: if valid { e0.iter().copied().collect() } else { vec![] },
                rvars: if valid { vec![RVar { kind: VK_FRAME, id: k as i32, comps: vec![0, 1, 2], nav: at(&xk), vals: vec![] }] } else { vec![] },
                s: if valid { srow(&sm) } else { vec![] },
            };
            rts::write_rec(&mut file, KIND_LEAVE, &rec.encode()).unwrap();
            lam = lam_k;
            eta = eta_k;
        }
        let fin = Final { frames: vec![((tn - 1) as i32, 0.1 * (tn - 1) as f64, at(&filt[tn - 1]))], keyrigs: vec![], cal: vec![] };
        rts::write_rec(&mut file, rts::KIND_FINAL, &fin.encode()).unwrap();
        CutChain { file, tn, batch: Box::new(batch), filt }
    }
    /// An ended segment: the pass cut at the record of frame m (made at the capture of step m + 1) equals the batch
    /// least-squares solution of the problem the filter knew at that capture (states and measurements 0 .. m + 1), and
    /// equals, bit for bit, the existing pass over the records up to it closed by a final record of the values at that
    /// capture; the records after the cut are ignored. Then the fallbacks: frame m's record without a conditional,
    /// and a time of h without a record of its own, both start from the frame record of the frame before.
    #[test]
    fn cut_equals_batch_at_capture() {
        let ch = cut_chain(None);
        let tn = ch.tn;
        for m in [0usize, 4, 7, tn - 2] {
            let (sm, cut, n) = run_cut(&mut std::io::Cursor::new(ch.file.clone()), 0, false, 0.1 * m as f64).unwrap();
            assert_eq!(n, tn);
            let cut = cut.unwrap();
            assert_eq!((cut.id, cut.epoch, cut.own, cut.h_invalid, cut.ignored), (m as i32, (m + 1) as i32, true, false, tn - 1 - m));
            assert_eq!((sm.n_valid, sm.n_invalid, sm.n_missing, sm.n_final, sm.n_seed), (m + 1, 0, 0, 0, 1));
            let xb = (ch.batch)(m + 2);
            // the states 0 .. m smoothed, m + 1 its value at the capture (in the out map: its time is in the file)
            assert_eq!(sm.out.len(), m + 2);
            for k in 0..=m + 1 {
                let x = sm.out[&(k as i32)].1;
                for i in 0..3 {
                    let b = xb[3 * k + i];
                    assert!((x.p[i] - b).abs() < 1e-6 * (1.0 + b.abs()), "cut {} state {} component {}: smoothed {} batch {}", m, k, i, x.p[i], b);
                }
            }
            // the existing pass over the records up to the cut and a final record of the values at the capture
            let mut part: Vec<u8> = Vec::new();
            let mut pos = 0usize;
            rts::write_header(&mut part).unwrap();
            let mut recs: Vec<Record> = Vec::new();
            rts::read_rev(&mut std::io::Cursor::new(ch.file.clone()), |r| {
                if let Rec::Frame(x) = r {
                    recs.push(x);
                }
            })
            .unwrap();
            recs.reverse();
            for r in recs.iter().filter(|r| r.id as usize <= m) {
                rts::write_rec(&mut part, KIND_LEAVE, &r.encode()).unwrap();
                pos += 1;
            }
            assert_eq!(pos, m + 1);
            let fin = Final { frames: vec![((m + 1) as i32, 0.1 * (m + 1) as f64, at(&ch.filt[m + 1]))], keyrigs: vec![], cal: vec![] };
            rts::write_rec(&mut part, rts::KIND_FINAL, &fin.encode()).unwrap();
            let mut sf = Smoother::new(0);
            rts::read_rev(&mut std::io::Cursor::new(part), |r| sf.apply(&r)).unwrap();
            assert_eq!(sf.out.len(), sm.out.len());
            for (id, (t, x)) in &sf.out {
                let (t2, y) = sm.out[id];
                assert_eq!((*t, x.p, x.r, x.v), (t2, y.p, y.r, y.v), "cut {} state {}", m, id);
            }
        }
        // frame 5's record without a conditional: the pass starts from frame 4's record (its capture: step 5)
        let ch = cut_chain(Some(5));
        let (sm, cut, _) = run_cut(&mut std::io::Cursor::new(ch.file.clone()), 0, false, 0.5).unwrap();
        let cut = cut.unwrap();
        assert_eq!((cut.id, cut.own, cut.h_invalid, cut.ignored), (4, false, true, tn - 1 - 4));
        let xb = (ch.batch)(6);
        for k in 0..=5 {
            let x = sm.out[&(k as i32)].1;
            assert!((x.p - Vector3::new(xb[3 * k], xb[3 * k + 1], xb[3 * k + 2])).amax() < 1e-6 * (1.0 + xb.amax()), "fallback state {}", k);
        }
        // no record at the time of h (between frames 6 and 7): the record of frame 6
        let ch = cut_chain(None);
        let (_, cut, _) = run_cut(&mut std::io::Cursor::new(ch.file.clone()), 0, false, 0.65).unwrap();
        let cut = cut.unwrap();
        assert_eq!((cut.id, cut.own, cut.h_invalid), (6, false, false));
        // nothing at or before h: no cut
        let (_, cut, _) = run_cut(&mut std::io::Cursor::new(ch.file.clone()), 0, false, -1.0).unwrap();
        assert!(cut.is_none());
    }

    /// what the forward pass of `cal_chain` leaves: the record file, the batch solution ([c_0 .. c_T-1 | x_0 ..
    /// x_T-1]), and per calibration step k (1 ..) its quadratic in the deviations (H, g) over [c_old (2), x_k-1 (3),
    /// c_new (2)] with the linearization point
    struct CalChain {
        file: Vec<u8>,
        batch: DVector<f64>,
        tn: usize,
        steps: Vec<(DMatrix<f64>, DVector<f64>, DVector<f64>)>,
    }
    /// A random walk of 3-vectors x_k (the frames) and a random-walking parameter c_k (2 calibration columns) that
    /// enters every measurement (z_k = x_k + B c_k + noise), priors on x_0 and c_0. Forward as a filter whose memory
    /// holds [c, x_newest]: per step a calibration record (the old copy of c given the new copy and the frame, as
    /// `rts_cal`), then the frame record of x_k-1 (given x_k and c, as a capture). `flag(k, j)`: the flag of column j
    /// of the calibration record of step k (the second conditional is written for mixed flags, as `rts_cal`).
    /// Linearization points away from the solution, and different between the records (as in the estimator, where
    /// the solve moves the values between the calibration step and the capture).
    fn cal_chain(flag: &dyn Fn(usize, usize) -> bool) -> CalChain {
        let mut s = 23u64;
        let tn = 14usize;
        let w = spd(&mut s, 3);
        let wc = spd(&mut s, 2) * 4.0;
        let bm = DMatrix::<f64>::from_fn(3, 2, |_, _| 2.0 * rnd(&mut s));
        let q: Vec<DMatrix<f64>> = (0..tn).map(|_| spd(&mut s, 3)).collect();
        let z: Vec<DVector<f64>> = (0..tn).map(|k| vn(&mut s, 3) + DVector::from_vec(vec![0.3 * k as f64, 0.0, 0.0])).collect();
        let (lam0, m0) = (spd(&mut s, 3), vn(&mut s, 3));
        let (lc0, mc0) = (spd(&mut s, 2), vn(&mut s, 2));
        // linearization points: frames in the frame records, frames in the calibration records, the calibration
        // per epoch in the frame records (cb) and in the calibration records (cb of the epoch before)
        let xbar: Vec<DVector<f64>> = (0..tn).map(|_| vn(&mut s, 3) * 2.0).collect();
        let xa: Vec<DVector<f64>> = (0..tn).map(|_| vn(&mut s, 3) * 2.0).collect();
        let cb: Vec<DVector<f64>> = (0..tn).map(|_| vn(&mut s, 2)).collect();
        // the measurement factor of epoch k on [c (2), x (3)]: 0.5 (x + B c - z)' Q (x + B c - z)
        let meas = |k: usize| -> (DMatrix<f64>, DVector<f64>) {
            let mut j = DMatrix::<f64>::zeros(3, 5);
            for i in 0..3 {
                for a in 0..2 {
                    j[(i, a)] = bm[(i, a)];
                }
                j[(i, 2 + i)] = 1.0;
            }
            (j.transpose() * &q[k] * &j, -(j.transpose() * &q[k] * &z[k]))
        };
        // batch on [c_0 .. c_T-1 (2 each) | x_0 .. x_T-1 (3 each)]
        let nn = 5 * tn;
        let (ci, xi) = (|k: usize| 2 * k, |k: usize| 2 * tn + 3 * k);
        let mut hb = DMatrix::<f64>::zeros(nn, nn);
        let mut hv = DVector::<f64>::zeros(nn);
        putd(&mut hb, xi(0), xi(0), &lam0);
        let a = -(&lam0 * &m0);
        for i in 0..3 {
            hv[xi(0) + i] += a[i];
        }
        putd(&mut hb, ci(0), ci(0), &lc0);
        let a = -(&lc0 * &mc0);
        for i in 0..2 {
            hv[ci(0) + i] += a[i];
        }
        for k in 0..tn {
            let (hm, gm) = meas(k);
            let idx: Vec<usize> = vec![ci(k), ci(k) + 1, xi(k), xi(k) + 1, xi(k) + 2];
            for (i, &p) in idx.iter().enumerate() {
                hv[p] += gm[i];
                for (j, &r) in idx.iter().enumerate() {
                    hb[(p, r)] += hm[(i, j)];
                }
            }
            if k > 0 {
                putd(&mut hb, xi(k - 1), xi(k - 1), &w);
                putd(&mut hb, xi(k), xi(k), &w);
                putd(&mut hb, xi(k - 1), xi(k), &(-&w));
                putd(&mut hb, xi(k), xi(k - 1), &(-&w));
                putd(&mut hb, ci(k - 1), ci(k - 1), &wc);
                putd(&mut hb, ci(k), ci(k), &wc);
                putd(&mut hb, ci(k - 1), ci(k), &(-&wc));
                putd(&mut hb, ci(k), ci(k - 1), &(-&wc));
            }
        }
        let batch = hb.clone().try_inverse().unwrap() * (-hv.clone());
        // forward: memory on [c (2), x_newest (3)], absolute form
        let mut file: Vec<u8> = Vec::new();
        rts::write_header(&mut file).unwrap();
        rts::write_rec(&mut file, rts::KIND_NAMES, &rts::encode_names(&["ca".to_string(), "cb".to_string()])).unwrap();
        let (hm, gm) = meas(0);
        let mut l = hm;
        let mut eta = gm;
        putd(&mut l, 0, 0, &lc0);
        putd(&mut l, 2, 2, &lam0);
        let a = -(&lc0 * &mc0);
        let b = -(&lam0 * &m0);
        for i in 0..2 {
            eta[i] += a[i];
        }
        for i in 0..3 {
            eta[2 + i] += b[i];
        }
        let mut steps = Vec::new();
        for k in 1..tn {
            // the calibration step: [c_old (0, 1), x_k-1 (2 .. 4), c_new (5, 6)]
            let mut h = DMatrix::<f64>::zeros(7, 7);
            putd(&mut h, 0, 0, &l);
            putd(&mut h, 0, 0, &wc);
            putd(&mut h, 5, 5, &wc);
            putd(&mut h, 0, 5, &(-&wc));
            putd(&mut h, 5, 0, &(-&wc));
            let hh = DVector::from_iterator(7, (0..7).map(|i| if i < 5 { eta[i] } else { 0.0 }));
            let ub = DVector::from_iterator(7, (0..7).map(|i| if i < 2 { cb[k - 1][i] } else if i < 5 { xa[k - 1][i - 2] } else { cb[k - 1][i - 5] }));
            let g = &h * &ub + &hh;
            let fl: Vec<bool> = (0..2).map(|j| flag(k, j)).collect();
            let r: Vec<usize> = vec![2, 3, 4, 5, 6];
            let (e0, sm) = conditional(&h, &g, &[0, 1], &r, &[]).unwrap();
            let mut rec = CalRecord {
                prev: (k - 1) as i32,
                t: 0.1 * (k - 1) as f64,
                sub: SUB_WALK,
                valid: true,
                cols: vec![0, 1],
                vals: vec![cb[k - 1][0], cb[k - 1][1]],
                flags: fl.clone(),
                e0: e0.iter().copied().collect(),
                rvars: vec![
                    RVar { kind: VK_FRAME, id: (k - 1) as i32, comps: vec![0, 1, 2], nav: at(&Vector3::new(xa[k - 1][0], xa[k - 1][1], xa[k - 1][2])), vals: vec![] },
                    RVar { kind: VK_CAL, id: -1, comps: vec![0, 1], nav: Nav64::default(), vals: vec![cb[k - 1][0], cb[k - 1][1]] },
                ],
                s: srow(&sm),
                ..Default::default()
            };
            if fl[0] != fl[1] {
                let (u, f) = if fl[0] { (1usize, 0usize) } else { (0, 1) };
                let mut r2 = r.clone();
                r2.push(f);
                let (e02, s2) = conditional(&h, &g, &[u], &r2, &[]).unwrap();
                rec.cols2 = vec![u as u32];
                rec.e02 = e02.iter().copied().collect();
                rec.s2 = srow(&s2);
            }
            rts::write_rec(&mut file, KIND_CAL, &rec.encode()).unwrap();
            steps.push((h.clone(), g.clone(), ub.clone()));
            // the old copy eliminated: memory on [x_k-1, c_new] -> reordered to [c, x_k-1]
            let (h2, g2, _) = marg(&h, &hh, &[0, 1]);
            let ord = [3usize, 4, 0, 1, 2];
            l = pick(&h2, &ord, &ord);
            eta = pickv(&g2, &ord);
            // the frame step: [c (0, 1), x_k-1 (2 .. 4), x_k (5 .. 7)]
            let mut h = DMatrix::<f64>::zeros(8, 8);
            putd(&mut h, 0, 0, &l);
            putd(&mut h, 2, 2, &w);
            putd(&mut h, 5, 5, &w);
            putd(&mut h, 2, 5, &(-&w));
            putd(&mut h, 5, 2, &(-&w));
            let (hm, gm) = meas(k);
            let idx = [0usize, 1, 5, 6, 7];
            let mut hh = DVector::<f64>::zeros(8);
            for i in 0..5 {
                hh[i] += eta[i];
            }
            for (i, &p) in idx.iter().enumerate() {
                hh[p] += gm[i];
                for (j, &r) in idx.iter().enumerate() {
                    h[(p, r)] += hm[(i, j)];
                }
            }
            let ub = DVector::from_iterator(8, (0..8).map(|i| if i < 2 { cb[k][i] } else if i < 5 { xbar[k - 1][i - 2] } else { xbar[k][i - 5] }));
            let g = &h * &ub + &hh;
            let (e0, sm) = conditional(&h, &g, &[2, 3, 4], &[5, 6, 7, 0, 1], &[]).unwrap();
            let rec = Record {
                kind: KIND_LEAVE,
                id: (k - 1) as i32,
                epoch: k as i32,
                t: 0.1 * (k - 1) as f64,
                valid: true,
                ecomps: vec![0, 1, 2],
                state: at(&Vector3::new(xbar[k - 1][0], xbar[k - 1][1], xbar[k - 1][2])),
                e0: e0.iter().copied().collect(),
                rvars: vec![
                    RVar { kind: VK_FRAME, id: k as i32, comps: vec![0, 1, 2], nav: at(&Vector3::new(xbar[k][0], xbar[k][1], xbar[k][2])), vals: vec![] },
                    RVar { kind: VK_CAL, id: -1, comps: vec![0, 1], nav: Nav64::default(), vals: vec![cb[k][0], cb[k][1]] },
                ],
                s: srow(&sm),
            };
            rts::write_rec(&mut file, KIND_LEAVE, &rec.encode()).unwrap();
            // x_k-1 eliminated: memory on [c, x_k]
            let (h2, g2, _) = marg(&h, &hh, &[2, 3, 4]);
            l = h2;
            eta = g2;
        }
        let y = -(l.clone().try_inverse().unwrap() * &eta);
        let fin = Final { frames: vec![((tn - 1) as i32, 0.1 * (tn - 1) as f64, at(&Vector3::new(y[2], y[3], y[4])))], keyrigs: vec![], cal: vec![y[0], y[1]] };
        rts::write_rec(&mut file, KIND_FINAL, &fin.encode()).unwrap();
        CalChain { file, batch, tn, steps }
    }
    fn run(ch: &CalChain, mode: u8) -> Smoother {
        let mut sm = Smoother::new(mode);
        sm.keep_cal = true;
        let n = rts::read_rev(&mut std::io::Cursor::new(ch.file.clone()), |r| sm.apply(&r)).unwrap();
        assert_eq!(n, 2 * (ch.tn - 1) + 2);
        assert_eq!(sm.names, vec!["ca".to_string(), "cb".to_string()]);
        sm
    }
    /// the smoothed calibration of epoch k: from the calibration record of the step after it, the final one for the
    /// last epoch
    fn cal_at(sm: &Smoother, k: usize, tn: usize) -> Vec<f64> {
        if k + 1 == tn {
            return sm.cal.clone();
        }
        let r = sm.cal_rows.iter().find(|r| r.prev == k as i32).unwrap();
        r.smoothed.clone()
    }
    /// design 8.3: the chain with a random-walking parameter, forward with frame and calibration records, backward
    /// with RTSCAL=3: equal to the batch least-squares solution with the walk factors (M empty). RTSCAL=2 without a
    /// flag is the same; RTSCAL=0 and 1 are not.
    #[test]
    fn cal_chain_equals_batch() {
        let ch = cal_chain(&|_, _| false);
        let tn = ch.tn;
        for mode in [3u8, 2] {
            let sm = run(&ch, mode);
            assert_eq!((sm.n_valid, sm.n_invalid, sm.n_missing, sm.n_final), (tn - 1, 0, 0, 1));
            assert_eq!((sm.n_cal, sm.n_cal_valid, sm.n_cal_carried, sm.n_cal_flag_cols, sm.n_epoch_bad), (tn - 1, tn - 1, 0, 0, 0));
            for k in 0..tn {
                let x = sm.out[&(k as i32)].1;
                let c = cal_at(&sm, k, tn);
                for i in 0..3 {
                    let b = ch.batch[2 * tn + 3 * k + i];
                    assert!((x.p[i] - b).abs() < 1e-8 * (1.0 + b.abs()), "mode {} state {} component {}: smoothed {} batch {}", mode, k, i, x.p[i], b);
                }
                for j in 0..2 {
                    let b = ch.batch[2 * k + j];
                    assert!((c[j] - b).abs() < 1e-8 * (1.0 + b.abs()), "mode {} calibration {} column {}: smoothed {} batch {}", mode, k, j, c[j], b);
                }
            }
        }
        // without the walk smoothed the frames are not the batch solution
        for mode in [0u8, 1] {
            let sm = run(&ch, mode);
            let worst = (0..tn - 1).map(|k| (sm.out[&(k as i32)].1.p[0] - ch.batch[2 * tn + 3 * k]).abs()).fold(0.0, f64::max);
            assert!(worst > 1e-4, "mode {}: the frames equal the batch solution ({})", mode, worst);
        }
    }
    /// RTSCAL=2 through an artificial phase: columns flagged in the first steps are carried back unchanged (both
    /// flagged: steps 1 .. 3; column 0 alone: steps 4 .. 6, where column 1 is the minimum of the step's quadratic with
    /// column 0 at its carried value and R at the smoothed values); RTSCAL=3 ignores the flags
    #[test]
    fn cal_chain_artificial_phase() {
        let ch = cal_chain(&|k, j| k <= 3 || (k <= 6 && j == 0));
        let tn = ch.tn;
        let s3 = run(&ch, 3);
        let free = cal_chain(&|_, _| false);
        let f3 = run(&free, 3);
        for k in 0..tn {
            let (a, b) = (cal_at(&s3, k, tn), cal_at(&f3, k, tn));
            assert!((a[0] - b[0]).abs() + (a[1] - b[1]).abs() < 1e-12, "RTSCAL=3 depends on the flags at epoch {}", k);
        }
        let sm = run(&ch, 2);
        assert_eq!((sm.n_cal_flag_recs, sm.n_cal_flag_cols), (6, 9));
        assert_eq!(sm.flagged, vec![true, true]);
        // epochs 0 .. 2 (records of steps 1 .. 3): both columns equal to those of epoch 3
        let c3 = cal_at(&sm, 3, tn);
        for k in 0..3 {
            let c = cal_at(&sm, k, tn);
            assert_eq!(c, c3, "epoch {}", k);
        }
        // epochs 3 .. 5 (steps 4 .. 6): column 0 carried from the epoch after, column 1 the conditional minimum
        for k in 4..=6 {
            let (cold, cnew) = (cal_at(&sm, k - 1, tn), cal_at(&sm, k, tn));
            assert_eq!(cold[0], cnew[0], "column 0 at epoch {}", k - 1);
            let (h, g, ub) = &ch.steps[k - 1];
            let x = sm.frames[&((k - 1) as i32)].0.p;
            // deviations of everything but column 1 of the old copy
            let mut d = DVector::<f64>::zeros(7);
            d[0] = cold[0] - ub[0];
            for i in 0..3 {
                d[2 + i] = x[i] - ub[2 + i];
            }
            for j in 0..2 {
                d[5 + j] = cnew[j] - ub[5 + j];
            }
            // minimum over d[1] of 0.5 d' H d + g' d (EPS as in `conditional`)
            let mut rest = g[1];
            for j in 0..7 {
                if j != 1 {
                    rest += h[(1, j)] * d[j];
                }
            }
            let want = ub[1] - rest / (h[(1, 1)] + rts::EPS);
            assert!((cold[1] - want).abs() < 1e-9 * (1.0 + want.abs()), "column 1 at epoch {}: {} against {}", k - 1, cold[1], want);
        }
        // after the phase: the same recursion as RTSCAL=3 from the same values (epochs 6 ..)
        for k in 6..tn {
            let (a, b) = (cal_at(&sm, k, tn), cal_at(&s3, k, tn));
            assert!((a[0] - b[0]).abs() + (a[1] - b[1]).abs() < 1e-12, "epoch {}: {:?} against {:?}", k, a, b);
        }
    }
}
