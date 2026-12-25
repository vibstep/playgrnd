//! The SIFT tracker beside the filter (LIVESIFT=1; off in the binary, on in the Aria profile): the rows "O", "K", "D" that otherwise come from
//! the tracks file (written beforehand by a tracker that had a stored run for its poses) are made in process, frame
//! by frame, from the images of the frame and the filter's own estimate, and handed to the place rigs (place.rs).
//!
//! The tracker itself is the crate srif-sift (features, matching, identifiers, place rule, revisits, vehicle rule;
//! `srif_sift::tracker`), which knows nothing of the filter. This module is the glue:
//!
//!   rigs            every LIVESIFTSTEP-th frame of the run (2), the two grey images, read where the front end reads
//!                   its images (`photo::img::read_raw_cam`: the PNG files or the recording of PHVRS), unprojected
//!                   with the front end's camera models (PHCAL).
//!   the estimate    what the tracker is told about the motion is the state PREDICTED for the new frame (`f.x` of
//!                   `add_frame`, before the frame's own update), and only once the filter has started (the
//!                   alignment is done): position and attitude at each rig for the place rule and the choice of
//!                   revisit candidates, the position at every frame for the vehicle rule (speed over the last
//!                   second). LIVESIFTRIGPOSE=1 (default): a place rig that stands in the filter is looked for at the
//!                   filter's current estimate of it (the historical keyrig's pose); 0: where it was when it was made.
//!   the rows        handed over in `add_frame` before the front end runs, as the reader hands over the rows of the
//!                   file: "O" rows join the frame's observations (weight SIGPX / (OSIG sigma), sigma = a + b *
//!                   feature size, LIVESIFTSIG), "K" rows and "D" lines go to `Place::k_rows` / `Place::drops` of the
//!                   frame. With PLACE=2 only the tie rows are made ("O" rows whose identifier is a pixel of a
//!                   standing place rig at least 30 s older: the rows PLACE=2 can use); with PLACE=1 every "O" row
//!                   (LIVESIFTROWS=ties / all overrides).
//!   identifiers     the tracker's identifiers take filter identifiers from a block reserved below the front end's
//!                   first one (`Photo::id0`), so every rule that tells a track of the file from a photometric point
//!                   treats them as the rows of a file. An identifier is given on the first row handed over.
//!                   LIVESIFTIDS=<n>: the size of the block (default: 2 * 1024 per rig of the run).
//!   restarts        when the run starts again (`run_from` once more: VIASN, DIVV, TRKLOST, TRKPTS, BAJUMP), the filter
//!                   has no place rigs any more and its poses are in another frame: the tracker gives up its standing
//!                   place rigs and its path, keeps its identifiers and the features of the last rigs. Frames the
//!                   new start runs through again are not tracked again (with all rows: their "O" rows are handed
//!                   over again; no place rig is made of them).
//!   determinism     the part of a rig that needs no pose (reading the images, the features, the backward matches)
//!                   is started on a thread of its own when the previous rig is done and JOINED when its frame
//!                   comes: the result is the one a synchronous computation gives (LIVESIFTPRE=0), whatever the
//!                   threads do. LIVESIFTTHREADS=<n>: the threads of the tracker's own pool (default: as many as the
//!                   estimator's).
//!   scheduling      the tracker has two frames' time for a rig and the filter has none to spare: LIVESIFTNICE=<n>
//!                   gives the tracker's threads that nice value, LIVESIFTCPUS=<list> (6,7,14,15 or 6-7,14-15)
//!                   keeps them on those logical processors (Linux; no number depends on either).
//!   simulated delay LIVESIFTDELAY=d (frames, default 0): what a tie needs first is the association of a feature
//!                   with a pixel of a place rig, and a live tracker reports it late. With d > 0 an "O" row is
//!                   handed over only when its identifier has had rows for at least d frames without a break (a
//!                   break: more than one rig without a row): every tie starts d frames late. The rows held back are
//!                   lost, not handed over late (the filter has no late insertion into an older frame of the
//!                   window), and "K" / "D" rows are not delayed (they matter 30 s later at the earliest).
//!   LIVESIFTOPT     the tracker's parameters, "name=value,...": nfeat 900, rev 1, pd 3, pa 0.6, pn 32, ps0 100,
//!                   minage 30, rad 25, ncand 2, pstart 5, ang 0.8, vmax 2 (0: no vehicle rule), vhold 60, solver 5
//!                   (8: the linear solution), iters 200 (2000 with solver 8), lags 1:2:3:5:10:20:40:80:160;
//!                   thin 0 (1: the lattice rule for the place rigs, tracker.rs) with lt0 2, la0 45, lg 1.5,
//!                   lnear 0, lboost 0, ladmit 1, lsync -1; candang 0 (1: the ncand revisit candidates are counted
//!                   after the view-angle test), ncandold 0 (besides them the nearest rigs more than oldage 120 s
//!                   older), revold 0 (1: among the revisited rigs a feature takes the identifier of the oldest
//!                   rig's match).
//!   LIVESIFTLOG=<file>  the rows handed over, as lines of a tracks file ("F frame t", then "O" / "K" / "D").
//!
//! Needs PLACE=1 or 2, HIST=1, the photometric front end's image source (PHOTO, PHDIR or PHVRS, PHCAL).
use crate::brk::Brk;
use crate::cam::Kb;
use crate::config::{env, env_str};
use crate::fmt::g6;
use crate::mat::*;
use crate::place::KRow;
use crate::points::*;
use crate::Real;
use rayon::prelude::*;
use srif_sift::tracker::{image_part, Feat2, ImagePart, Pose, RigOut, TrackOpts, Tracker};
use srif_sift::{extract, row_sigma, ImgFeat, SiftOpts};
use std::collections::{HashMap, VecDeque};
use std::io::Write;
use std::sync::{Arc, Mutex};
use std::time::Instant;

/// the first identifier of the tracker's rows as a tracks file would write them (the tie log, LIVESIFTLOG)
const FILE_ID0: i64 = 30_000_000;

/// the block of filter identifiers of the tracker's rows
pub(crate) struct Ids {
    pub id0: i32,
    pub n: i32,
    next: i32,
    /// tracker identifier -> filter identifier, -1: none yet
    map: Vec<i32>,
}
impl Ids {
    pub fn new(id0: i32, n: i32) -> Ids {
        Ids { id0, n, next: 0, map: Vec::new() }
    }
    /// the filter identifier of the tracker's `tid` (given now if it has none; None: the block is full), and
    /// whether it was given now
    pub fn get(&mut self, tid: i64) -> Option<(i32, bool)> {
        let t = usize::try_from(tid).ok()?;
        if t >= self.map.len() {
            self.map.resize(t + 1, -1);
        }
        if self.map[t] >= 0 {
            return Some((self.map[t], false));
        }
        if self.next >= self.n {
            return None;
        }
        self.map[t] = self.id0 + self.next;
        self.next += 1;
        Some((self.map[t], true))
    }
    pub fn used(&self) -> i32 {
        self.next
    }
    /// (tracker identifier, filter identifier) of every identifier given
    fn given(&self) -> impl Iterator<Item = (i64, i32)> + '_ {
        self.map.iter().enumerate().filter(|(_, f)| **f >= 0).map(|(t, f)| (t as i64, *f))
    }
}

/// (LIVESIFTDELAY) per identifier the run of its rows: (first frame, newest frame)
#[derive(Default)]
pub(crate) struct Runs {
    run: HashMap<i64, (i32, i32)>,
}
impl Runs {
    /// a row of `tid` at frame `fid`: handed over when the run it belongs to began at least `delay` frames
    /// earlier; a run breaks when more than `gap` frames pass without a row
    pub fn ok(&mut self, tid: i64, fid: i32, delay: i32, gap: i32) -> bool {
        let e = self.run.entry(tid).or_insert((fid, fid));
        if fid - e.1 > gap {
            e.0 = fid;
        }
        e.1 = fid;
        fid - e.0 >= delay
    }
    fn prune(&mut self, fid: i32, gap: i32) {
        self.run.retain(|_, e| fid - e.1 <= gap);
    }
}

/// an image of the source as 8-bit values (`fmt` of `img::decode_png_raw`: 1 8-bit, 2 / 3 16-bit in the machine's /
/// big-endian order)
pub(crate) fn to8(fmt: usize, b: Vec<u8>) -> Option<Vec<u8>> {
    let c = |v: u16| ((f64::from(v) / 257.0).round().clamp(0.0, 255.0)) as u8;
    match fmt {
        1 => Some(b),
        2 => Some(b.chunks_exact(2).map(|q| c(u16::from_ne_bytes([q[0], q[1]]))).collect()),
        3 => Some(b.chunks_exact(2).map(|q| c(u16::from_be_bytes([q[0], q[1]]))).collect()),
        _ => None,
    }
}

/// where the images come from, and the cameras
struct Src {
    dir: String,
    files: Vec<String>,
    kb: [Kb; 2],
}

struct Opts {
    step: usize,
    delay: i32,
    pre: bool,
    rows_all: bool,
    sig: (f64, f64),
    rig_pose: bool,
}

#[derive(Default)]
struct Counts {
    frames: u64,
    rigs: u64,
    no_img: u64,
    again: u64,
    restarts: u64,
    o: u64,
    k: u64,
    d: u64,
    held: u64,
    no_ray: u64,
    no_id: u64,
    pre_used: u64,
    pre_dropped: u64,
    place_fr: u64,
}

/// seconds: reading the images, features, backward matches (the three on the tracker's thread when LIVESIFTPRE=1),
/// waiting for that thread, the rig's step (revisits, identifiers, rows), everything inside `deliver`
#[derive(Default)]
struct Times {
    read: f64,
    sift: f64,
    matching: f64,
    wait: f64,
    step: f64,
    deliver: f64,
}

struct Pending {
    fid: i32,
    h: std::thread::JoinHandle<Option<(ImagePart, [f64; 3])>>,
}

struct Live {
    o: Opts,
    sift: SiftOpts,
    trk: Tracker,
    pool: Arc<rayon::ThreadPool>,
    /// (LIVESIFTCPUS, LIVESIFTNICE) where and how the tracker's threads are scheduled
    sched: Arc<(Vec<usize>, i32)>,
    src: Option<Arc<Src>>,
    nt: usize,
    pending: Option<Pending>,
    /// the newest frame the tracker has taken
    last_fid: i32,
    ids: Ids,
    runs: Runs,
    /// (all rows) the "O" rows of the last rigs, for the frames a new start runs through again
    recent: VecDeque<(i32, Vec<Ob>)>,
    cn: Counts,
    tm: Times,
    log: Option<std::io::BufWriter<std::fs::File>>,
}

static LIVE: Mutex<Option<Live>> = Mutex::new(None);

fn track_opts(o: &mut TrackOpts, so: &mut SiftOpts, txt: &str) -> Result<(), String> {
    for kv in txt.split(',').filter(|s| !s.trim().is_empty()) {
        let (k, v) = kv.split_once('=').ok_or_else(|| format!("LIVESIFTOPT: \"{}\" is not name=value", kv))?;
        let (k, v) = (k.trim(), v.trim());
        if k == "lags" {
            o.lags = v.split(':').map(|x| x.parse::<usize>().map_err(|_| format!("LIVESIFTOPT: lags \"{}\"", v))).collect::<Result<Vec<usize>, String>>()?;
            if o.lags.is_empty() || o.lags.contains(&0) {
                return Err(format!("LIVESIFTOPT: lags \"{}\"", v));
            }
            continue;
        }
        let x: f64 = v.parse().map_err(|_| format!("LIVESIFTOPT: {} \"{}\" is not a number", k, v))?;
        match k {
            "nfeat" => so.nfeatures = (x.max(16.0) as usize).min(so.cap),
            "up" => so.upsample = x != 0.0,
            "rev" => o.rev = x.max(0.0) as usize,
            "pd" => o.pd = x,
            "pa" => o.pa = x,
            "pn" => o.pn = x.max(1.0) as usize,
            "ps0" => o.ps0 = x,
            "minage" => o.minage = x,
            "rad" => o.rad = x,
            "ncand" => o.ncand = x.max(0.0) as usize,
            "candang" => o.cand_ang = x > 0.0,
            "revold" => o.rev_old = x > 0.0,
            "ncandold" => o.ncand_old = x.max(0.0) as usize,
            "oldage" => o.oldage = x,
            "pstart" => o.pstart = x,
            "ang" => o.ang = x,
            "vmax" => o.vmax = x,
            "vhold" => o.vhold = x,
            "thin" => o.thin = if x == 1.0 { 1 } else { 0 },
            "lt0" => o.lt0 = if x > 0.0 { x } else { return Err(format!("LIVESIFTOPT: lt0 \"{}\"", v)) },
            "la0" => o.la0 = if x > 0.0 { x } else { return Err(format!("LIVESIFTOPT: la0 \"{}\"", v)) },
            "lg" => o.lg = x,
            "lnear" => o.lnear = x,
            "lboost" => o.lboost = x,
            "ladmit" => o.ladmit = x > 0.0,
            "lsync" => o.lsync = x as i32,
            "iters" => o.m.iters = x.max(0.0) as usize,
            "solver" => o.m.solver = if x == 8.0 { 8 } else { 5 },
            _ => return Err(format!("LIVESIFTOPT: no parameter \"{}\"", k)),
        }
    }
    Ok(())
}

fn pose_of(x: &crate::nav::Nav) -> Pose {
    let mut r = [[0.0f64; 3]; 3];
    for i in 0..3 {
        for j in 0..3 {
            r[i][j] = x.r[(i, j)] as f64;
        }
    }
    Pose { p: [x.p.x as f64, x.p.y as f64, x.p.z as f64], r }
}

/// The part of rig `k` (frame `fid`) that needs no pose: images, features, backward matches against `older`; with
/// the seconds of the three. None: an image is missing.
/// "6,7,14,15" or "6-7,14-15": the logical processors of LIVESIFTCPUS (and of CPUS, main.rs)
pub fn cpu_list(txt: &str) -> Result<Vec<usize>, String> {
    let mut v = Vec::new();
    for part in txt.split(',').map(str::trim).filter(|p| !p.is_empty()) {
        let (a, b) = part.split_once('-').unwrap_or((part, part));
        match (a.trim().parse::<usize>(), b.trim().parse::<usize>()) {
            (Ok(a), Ok(b)) if a <= b && b < 1024 => v.extend(a..=b),
            _ => return Err(format!("LIVESIFTCPUS={}: a list of logical processors such as 6,7,14,15 or 6-7,14-15", txt)),
        }
    }
    if v.is_empty() {
        return Err(format!("LIVESIFTCPUS={}: no processor named", txt));
    }
    Ok(v)
}

/// The calling thread stays on the logical processors `cpus` (none: wherever it is put) and takes the nice value
/// `nice` (0: as it is). Scheduling only: no number depends on it; a refusal of the system is ignored.
#[cfg(target_os = "linux")]
pub fn sched_self(cpus: &[usize], nice: i32) {
    extern "C" {
        fn sched_setaffinity(pid: i32, cpusetsize: usize, mask: *const u64) -> i32;
        fn setpriority(which: i32, who: u32, prio: i32) -> i32;
    }
    if !cpus.is_empty() {
        let mut mask = [0u64; 16];
        for c in cpus {
            mask[c / 64] |= 1u64 << (c % 64);
        }
        // (safety: a mask of 16 x 8 bytes that lives over the call; pid 0 is the calling thread)
        unsafe { sched_setaffinity(0, std::mem::size_of_val(&mask), mask.as_ptr()) };
    }
    if nice != 0 {
        // (safety: plain numbers; on Linux "process" 0 is the calling thread, which has a nice value of its own)
        unsafe { setpriority(0, 0, nice) };
    }
}
#[cfg(not(target_os = "linux"))]
pub fn sched_self(_cpus: &[usize], _nice: i32) {}

fn work(src: &Src, pool: &rayon::ThreadPool, so: &SiftOpts, to: &TrackOpts, fid: i32, k: usize, older: Vec<(usize, Feat2)>) -> Option<(ImagePart, [f64; 3])> {
    let file = src.files.get(usize::try_from(fid).ok()?).filter(|f| !f.is_empty())?;
    let t0 = Instant::now();
    let mut im: Vec<(usize, usize, Vec<u8>)> = Vec::with_capacity(2);
    for c in 0..2 {
        let (w, h, fmt, b) = crate::photo::img::read_raw_cam(&src.dir, c, file)?;
        let px = to8(fmt, b)?;
        if px.len() != w * h {
            return None;
        }
        im.push((w, h, px));
    }
    let t1 = Instant::now();
    let feat: Vec<Arc<ImgFeat>> = pool.install(|| {
        im.par_iter()
            .enumerate()
            .map(|(c, (w, h, px))| {
                let kb = src.kb[c];
                Arc::new(ImgFeat::from_feats(extract(px, *w, *h, so), |x, y| {
                    // (a pixel the model does not invert, far in a corner: no ray, and `from_feats` leaves the
                    // feature out, as it does one too far from the axis)
                    let r = kb.unproj(&V2::new(x as Real, y as Real));
                    if r.x.is_finite() && r.y.is_finite() && r.z > 1e-3 {
                        [r.x as f32, r.y as f32, r.z as f32]
                    } else {
                        [0.0, 0.0, 0.0]
                    }
                }))
            })
            .collect()
    });
    let t2 = Instant::now();
    let ip = pool.install(|| image_part(k, [feat[0].clone(), feat[1].clone()], &older, to));
    let t3 = Instant::now();
    Some((ip, [(t1 - t0).as_secs_f64(), (t2 - t1).as_secs_f64(), (t3 - t2).as_secs_f64()]))
}

impl Live {
    /// the image part of rig k: the one started ahead (joined), or computed here
    fn image_part_of(&mut self, fid: i32, k: usize) -> Option<ImagePart> {
        let src = self.src.clone()?;
        let mut got: Option<Option<(ImagePart, [f64; 3])>> = None;
        if let Some(p) = self.pending.take() {
            let t0 = Instant::now();
            let r = p.h.join().ok().flatten();
            self.tm.wait += t0.elapsed().as_secs_f64();
            if p.fid == fid {
                self.cn.pre_used += 1;
                got = Some(r);
            } else {
                // (made for a frame the run did not come to: a new start went elsewhere)
                self.cn.pre_dropped += 1;
            }
        }
        let r = match got {
            Some(r) => r,
            None => {
                let older = self.trk.older_for(k);
                let t0 = Instant::now();
                let r = work(&src, &self.pool, &self.sift, &self.trk.o, fid, k, older);
                self.tm.wait += t0.elapsed().as_secs_f64();
                r
            }
        };
        let (ip, t) = r?;
        self.tm.read += t[0];
        self.tm.sift += t[1];
        self.tm.matching += t[2];
        Some(ip)
    }
    /// the image part of the rig of frame `fid` is started on a thread of its own
    fn start_ahead(&mut self, fid: i32) {
        if !self.o.pre || self.pending.is_some() || fid < 0 || fid as usize >= self.nt {
            return;
        }
        let Some(src) = self.src.clone() else { return };
        let k = fid as usize / self.o.step;
        let older = self.trk.older_for(k);
        let (pool, so, to, sched) = (self.pool.clone(), self.sift, self.trk.o.clone(), self.sched.clone());
        let h = std::thread::Builder::new().name("livesift".to_string()).spawn(move || {
            sched_self(&sched.0, sched.1);
            work(&src, &pool, &so, &to, fid, k, older)
        });
        self.pending = h.ok().map(|h| Pending { fid, h });
    }
}

/// From main, at every start of the run, after the reader's tracks are in place and before the front end's setup
/// (which takes its first identifier after the last one here). Err: the exit code.
pub fn setup(e: &mut Brk, nt: usize) -> Result<(), i32> {
    e.live_on = false;
    if env("LIVESIFT", 0.0) <= 0.0 {
        return Ok(());
    }
    if !e.place.on {
        eprintln!("LIVESIFT needs PLACE=1 or 2 (its rows go to the place rigs, place.rs)");
        return Err(1);
    }
    let mut g = LIVE.lock().unwrap();
    let id0 = e.last_fr.len() as i32;
    if g.is_none() {
        let step = (env("LIVESIFTSTEP", 2.0) as usize).max(1);
        let mut sift = SiftOpts::default();
        let mut to = TrackOpts::default();
        if let Some(v) = env_str("LIVESIFTOPT") {
            if let Err(m) = track_opts(&mut to, &mut sift, &v) {
                eprintln!("{}", m);
                return Err(1);
            }
        }
        let rows_all = match env_str("LIVESIFTROWS").as_deref() {
            Some("all") => true,
            Some("ties") => false,
            None | Some("") => e.place.mode < 2,
            Some(x) => {
                eprintln!("LIVESIFTROWS={}: ties or all", x);
                return Err(1);
            }
        };
        to.ties_only = !rows_all;
        let sig = match env_str("LIVESIFTSIG") {
            None => (0.225, 0.036),
            Some(v) => match v.split_once(',').and_then(|(a, b)| Some((a.trim().parse::<f64>().ok()?, b.trim().parse::<f64>().ok()?))) {
                Some(s) => s,
                None => {
                    eprintln!("LIVESIFTSIG={}: two numbers a,b (sigma = a + b * feature size, pixels)", v);
                    return Err(1);
                }
            },
        };
        if crate::prof::enabled() {
            srif_sift::prof::enable();
        }
        let nth = match env("LIVESIFTTHREADS", 0.0) as usize {
            0 => rayon::current_num_threads(),
            n => n,
        };
        let sched = match env_str("LIVESIFTCPUS").map(|v| cpu_list(&v)) {
            Some(Err(m)) => {
                eprintln!("{}", m);
                return Err(1);
            }
            Some(Ok(c)) => Arc::new((c, env("LIVESIFTNICE", 0.0) as i32)),
            None => Arc::new((Vec::new(), env("LIVESIFTNICE", 0.0) as i32)),
        };
        let sc = sched.clone();
        let pool = match rayon::ThreadPoolBuilder::new().num_threads(nth).thread_name(|i| format!("livesift-{}", i)).start_handler(move |_| sched_self(&sc.0, sc.1)).build() {
            Ok(p) => Arc::new(p),
            Err(m) => {
                eprintln!("LIVESIFT: no thread pool: {}", m);
                return Err(1);
            }
        };
        let n_ids = match env("LIVESIFTIDS", 0.0) as i64 {
            0 => ((nt / step + 2) * 2 * sift.cap) as i64,
            n => n,
        }
        .clamp(1, i64::from(i32::MAX - id0 - 1) / 2) as i32;
        let o = Opts { step, delay: (env("LIVESIFTDELAY", 0.0) as i32).max(0), pre: env("LIVESIFTPRE", 1.0) > 0.0, rows_all, sig, rig_pose: env("LIVESIFTRIGPOSE", 1.0) > 0.0 };
        eprintln!(
            "LIVESIFT: the SIFT tracker beside the filter: a rig every {} frames, {} features per image, lags {:?} rigs; place rigs every {} m or {} rad (none in the first {} s), at most {} (thinned with age, S0 {} m); revisits every {} rig(s) against the standing place rigs more than {} s older within {} m, at most {} (poses of the place rigs: {}); vehicle rule {}; rows: {}, sigma {} + {} x size px; {} identifiers reserved from {}; image part {} on {} threads; simulated delay {} frames (LIVESIFTDELAY)",
            step,
            sift.nfeatures,
            to.lags,
            to.pd,
            to.pa,
            to.pstart,
            to.pn,
            to.ps0,
            to.rev,
            to.minage,
            to.rad,
            to.ncand,
            if o.rig_pose { "the filter's current estimate" } else { "as estimated when made" },
            if to.vmax > 0.0 { format!("above {} m/s, held {} s", to.vmax, to.vhold) } else { "off".to_string() },
            if rows_all { "every \"O\" row" } else { "the ties only" },
            sig.0,
            sig.1,
            n_ids,
            id0,
            if o.pre { "started ahead on a thread of its own and joined (LIVESIFTPRE=1)" } else { "in the frame loop (LIVESIFTPRE=0)" },
            nth,
            o.delay
        );
        if to.rev_old {
            eprintln!("LIVESIFT: a feature that matches in several revisited place rigs takes the identifier of the oldest rig's match (LIVESIFTOPT revold=1)");
        }
        if !sift.upsample {
            eprintln!("LIVESIFT: features of the image itself, not of the image at twice its size (LIVESIFTOPT up=0)");
        }
        if !sched.0.is_empty() || sched.1 != 0 {
            eprintln!("LIVESIFT: the tracker's threads on the logical processors {:?} (empty: any), nice value {}", sched.0, sched.1);
        }
        if to.thin == 1 {
            eprintln!(
                "LIVESIFT: place rigs by the lattice rule (LIVESIFTOPT thin=1): tick {} s, rank flat to {} s, exponent {}, near {} m + {} levels, admission {}, place frames at the ticks of level {} or coarser (-1: at any rig)",
                to.lt0, to.la0, to.lg, to.lnear, to.lboost, to.ladmit as u8, to.lsync
            );
        }
        let log = env_str("LIVESIFTLOG").and_then(|p| std::fs::File::create(p).ok()).map(std::io::BufWriter::new);
        *g = Some(Live {
            o,
            sift,
            trk: Tracker::new(to),
            pool,
            sched,
            src: None,
            nt,
            pending: None,
            last_fid: -1,
            ids: Ids::new(id0, n_ids),
            runs: Runs::default(),
            recent: VecDeque::new(),
            cn: Counts::default(),
            tm: Times::default(),
            log,
        });
    } else {
        // the run starts again: the filter's place rigs are gone and its poses are in a new frame
        let l = g.as_mut().unwrap();
        l.cn.restarts += 1;
        l.trk.restart(true);
        l.runs = Runs::default();
        if l.ids.id0 != id0 {
            eprintln!("LIVESIFT: the reader's identifiers changed between two starts ({} -> {})", l.ids.id0, id0);
            return Err(1);
        }
    }
    let l = g.as_mut().unwrap();
    // the block of identifiers: tracks of the file for every rule ("O" rows: never split, they may be tied and held)
    let n = (id0 + l.ids.n) as usize;
    e.last_fr.resize(n, -1);
    e.place.ok.resize(id0 as usize, false);
    e.place.ok.resize(n, true);
    e.place.file_id.resize(n, -1);
    for (tid, fid) in l.ids.given() {
        e.place.file_id[fid as usize] = (FILE_ID0 + tid) as i32;
    }
    if e.hold.on {
        e.hold.ok.resize(id0 as usize, false);
        e.hold.ok.resize(n, true);
    }
    if e.place.k_rows.len() < nt {
        e.place.k_rows.resize(nt, Vec::new());
    }
    if e.place.drops.len() < nt {
        e.place.drops.resize(nt, Vec::new());
    }
    e.live_on = true;
    Ok(())
}

/// From main, after the front end's setup: the images and the cameras must be there
pub fn check(e: &Brk) -> bool {
    if !e.live_on {
        return true;
    }
    if !e.ph.kb_ok || e.ph.file.is_empty() {
        eprintln!("LIVESIFT needs the front end's images and cameras (PHOTO=1 or 2 with PHDIR or PHVRS, PHCAL)");
        return false;
    }
    let mut g = LIVE.lock().unwrap();
    if let Some(l) = g.as_mut() {
        if l.src.is_none() {
            l.src = Some(Arc::new(Src { dir: e.ph.dir.clone(), files: e.ph.file.clone(), kb: e.ph.kb }));
        }
    }
    true
}

/// What the module hands the filter at a frame. (More can be added here: the fields are what `feed` knows to place.)
#[derive(Default)]
pub struct Feed {
    /// observations of the frame, identifiers of the reserved block
    pub o: Vec<Ob>,
    /// the features of the frame as a place frame
    pub k: Vec<KRow>,
    /// place frames retired from this frame on
    pub d: Vec<i32>,
}

impl Brk {
    /// the rows of a frame join the filter as the rows of the tracks file do: observations with `last_fr` kept
    /// (HOLD, PLACE: the newest frame seen so far), the place frame's features and the retirements for `place_intake`
    pub fn live_feed(&mut self, fid: i32, feed: Feed, obs: &mut Vec<Ob>) {
        for o in &feed.o {
            if o.id >= 0 && (o.id as usize) < self.last_fr.len() && !self.dead.contains(&o.id) {
                self.last_fr[o.id as usize] = fid;
            }
        }
        obs.extend(feed.o);
        if fid >= 0 && (fid as usize) < self.place.k_rows.len() {
            if !feed.k.is_empty() {
                self.place.k_rows[fid as usize] = feed.k;
            }
            if (fid as usize) < self.place.drops.len() {
                self.place.drops[fid as usize].extend(feed.d);
            }
        }
    }
}

fn ob_of(e: &Brk, kb: &Kb, id: i32, cam: usize, x: f32, y: f32, w: Real) -> Option<Ob> {
    // (as the reader: the ray (x, y, 1) of the pixel through the estimator's camera)
    let r = kb.unproj(&V2::new(x as Real, y as Real));
    if !(r.z > 1e-3) {
        return None;
    }
    let z = e.w.cam.project(&V3::new(r.x / r.z, r.y / r.z, 1.0), None);
    Some(Ob { id, cam, z, w, gi: crate::calx::NOGZ, pi: crate::pls::NOPLS, rf: crate::timing::NORS, fid: -1, wm: None })
}

/// From `add_frame`, with the new frame's predicted state: the tracker takes the frame (a rig: its images) and its
/// rows are handed to the filter.
pub fn deliver(e: &mut Brk, f: &Fr, obs: &mut Vec<Ob>) {
    let _t = crate::prof::Tic::new("a:livesift");
    let t_in = Instant::now();
    let mut g = LIVE.lock().unwrap();
    let Some(l) = g.as_mut() else { return };
    let fid = f.id;
    l.cn.frames += 1;
    let pose = if e.via_state != 0 { Some(pose_of(&f.x)) } else { None };
    l.trk.note_pose(f.t, pose.map(|p| p.p));
    if fid < 0 || fid as usize % l.o.step != 0 {
        l.tm.deliver += t_in.elapsed().as_secs_f64();
        return;
    }
    if fid <= l.last_fid {
        // a frame the tracker has had (the run started again before it)
        l.cn.again += 1;
        if pose.is_some() {
            l.trk.mark_pose(f.t);
        }
        if let Some((_, rows)) = l.recent.iter().find(|x| x.0 == fid) {
            let feed = Feed { o: rows.clone(), ..Default::default() };
            l.cn.o += feed.o.len() as u64;
            e.live_feed(fid, feed, obs);
        }
        l.tm.deliver += t_in.elapsed().as_secs_f64();
        return;
    }
    let k = fid as usize / l.o.step;
    if l.o.rig_pose {
        for r in &e.w.hist.rigs {
            if r.alive && r.place {
                l.trk.set_place_pose(r.fr.id, pose_of(&r.fr.x));
            }
        }
    }
    l.last_fid = fid;
    let Some(ip) = l.image_part_of(fid, k) else {
        l.cn.no_img += 1;
        l.start_ahead(fid + l.o.step as i32);
        l.tm.deliver += t_in.elapsed().as_secs_f64();
        return;
    };
    l.cn.rigs += 1;
    let mut cam_r = [[[0.0f64; 3]; 3]; 2];
    for c in 0..2 {
        for i in 0..3 {
            for j in 0..3 {
                cam_r[c][i][j] = e.w.rc[c][(i, j)] as f64;
            }
        }
    }
    let t0 = Instant::now();
    let pool = l.pool.clone();
    let trk = &mut l.trk;
    let out: RigOut = pool.install(|| trk.step(ip, fid, f.t, pose, &cam_r));
    l.tm.step += t0.elapsed().as_secs_f64();
    // ---- the rows for the filter
    let kb = l.src.as_ref().map(|s| s.kb).unwrap_or(e.ph.kb);
    let (sigpx, osig) = (env("SIGPX", 1.0), env("OSIG", 1.0));
    let gap = 2 * l.o.step as i32;
    let mut feed = Feed::default();
    let mut lines: Vec<String> = Vec::new();
    let want_log = l.log.is_some();
    for (is_k, rows) in [(false, &out.o), (true, &out.k)] {
        for r in rows.iter() {
            if !is_k && l.o.delay > 0 && !l.runs.ok(r.id, fid, l.o.delay, gap) {
                l.cn.held += 1;
                continue;
            }
            let Some((id, new)) = l.ids.get(r.id) else {
                l.cn.no_id += 1;
                continue;
            };
            if new {
                if let Some(x) = e.place.file_id.get_mut(id as usize) {
                    *x = (FILE_ID0 + r.id) as i32;
                }
            }
            let sig = row_sigma(l.o.sig, r.size);
            let w = sigpx / (sig as Real * osig);
            let Some(o) = ob_of(e, &kb[r.cam as usize], id, r.cam as usize, r.x, r.y, w) else {
                l.cn.no_ray += 1;
                continue;
            };
            if want_log {
                let u = kb[r.cam as usize].unproj(&V2::new(r.x as Real, r.y as Real));
                lines.push(format!("{} {} {} {:.7} {:.7} {:.4}", if is_k { "K" } else { "O" }, FILE_ID0 + r.id, r.cam, u.x / u.z, u.y / u.z, sig));
            }
            if is_k {
                feed.k.push(KRow { id, cam: o.cam, z: o.z, w: o.w });
            } else {
                feed.o.push(o);
            }
        }
    }
    feed.d = out.d.clone();
    l.cn.o += feed.o.len() as u64;
    l.cn.k += feed.k.len() as u64;
    l.cn.d += feed.d.len() as u64;
    l.cn.place_fr += !feed.k.is_empty() as u64;
    if let Some(lg) = l.log.as_mut() {
        if !(lines.is_empty() && feed.d.is_empty()) {
            let _ = writeln!(lg, "F {} {}", fid, crate::fmt::g(f.t, 12));
            for s in &lines {
                let _ = writeln!(lg, "{}", s);
            }
            for d in &feed.d {
                let _ = writeln!(lg, "D {}", d);
            }
        }
    }
    if l.o.rows_all {
        l.recent.push_back((fid, feed.o.clone()));
        while l.recent.len() > 256 {
            l.recent.pop_front();
        }
    }
    if l.o.delay > 0 && k % 512 == 0 {
        l.runs.prune(fid, gap);
    }
    e.live_feed(fid, feed, obs);
    // the next rig's images are worked on while the filter solves this frame and the next
    l.start_ahead(fid + l.o.step as i32);
    l.tm.deliver += t_in.elapsed().as_secs_f64();
}

/// From main, at the end of the run: what the tracker did and what it cost
pub fn report() {
    let mut g = LIVE.lock().unwrap();
    let Some(l) = g.as_mut() else { return };
    if let Some(p) = l.pending.take() {
        let _ = p.h.join();
    }
    if let Some(lg) = l.log.as_mut() {
        let _ = lg.flush();
    }
    let (c, t) = (&l.cn, &l.tm);
    let nr = c.rigs.max(1) as f64;
    let nf = c.frames.max(1) as f64;
    eprintln!(
        "LIVESIFT: {} frames, {} rigs tracked ({} without images, {} run through again after one of {} new starts); rows handed to the filter: \"O\" {}, \"K\" {} of {} place frames, \"D\" {}; held back by the simulated delay {}, without a ray {}, without an identifier (LIVESIFTIDS) {}; identifiers used {} of {}",
        c.frames,
        c.rigs,
        c.no_img,
        c.again,
        c.restarts,
        c.o,
        c.k,
        c.place_fr,
        c.d,
        c.held,
        c.no_ray,
        c.no_id,
        l.ids.used(),
        l.ids.n
    );
    eprint!("{}", l.trk.summary());
    eprintln!(
        "  time per rig (ms): images {}, features {}, backward matches {}, revisits and rows {}; the tracker's work per frame of the run {} ms; the frame loop was held {} ms per frame ({} ms of it waiting for the image part: {} of {} rigs had theirs started ahead, {} started ahead were not used)",
        g6((1e3 * t.read / nr) as Real),
        g6((1e3 * t.sift / nr) as Real),
        g6((1e3 * t.matching / nr) as Real),
        g6((1e3 * t.step / nr) as Real),
        g6((1e3 * (t.read + t.sift + t.matching + t.step) / nf) as Real),
        g6((1e3 * t.deliver / nf) as Real),
        g6((1e3 * t.wait / nf) as Real),
        c.pre_used,
        c.rigs + c.no_img,
        c.pre_dropped
    );
    // PROF: the stages inside the extractor (per image; two images side by side) and the matcher (per pair, the
    // working thread's time; pairs side by side), as milliseconds per rig
    let st = srif_sift::prof::totals();
    if !st.is_empty() {
        eprintln!("  PROF, the tracker's stages (ms per rig, summed over the images / the pairs worked side by side; calls):");
        for (name, s, n) in st {
            eprintln!("    {:38} {:9.3}  {}", name, 1e3 * s / nr, n);
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn identifiers_from_the_block() {
        let mut ids = Ids::new(1000, 3);
        assert_eq!(ids.get(7), Some((1000, true)));
        assert_eq!(ids.get(2), Some((1001, true)));
        assert_eq!(ids.get(7), Some((1000, false)));
        assert_eq!(ids.get(50), Some((1002, true)));
        // the block is full: no identifier for a new one, the old ones stay
        assert_eq!(ids.get(51), None);
        assert_eq!(ids.get(2), Some((1001, false)));
        assert_eq!(ids.get(-1), None);
        assert_eq!(ids.used(), 3);
        let mut g: Vec<(i64, i32)> = ids.given().collect();
        g.sort();
        assert_eq!(g, vec![(2, 1001), (7, 1000), (50, 1002)]);
    }

    #[test]
    fn a_tie_starts_late_with_the_delay() {
        // rows every 2 frames from frame 10; delay 5 frames: handed over from frame 16 (6 frames after the first)
        let mut r = Runs::default();
        let got: Vec<bool> = (0..6).map(|i| r.ok(3, 10 + 2 * i, 5, 4)).collect();
        assert_eq!(got, vec![false, false, false, true, true, true]);
        // one rig missed: the run goes on; more: it starts again
        assert!(r.ok(3, 24, 5, 4));
        assert!(!r.ok(3, 30, 5, 4));
        assert!(!r.ok(3, 32, 5, 4));
        assert!(r.ok(3, 36, 5, 4));
        // no delay: every row
        assert!(r.ok(9, 100, 0, 4));
        // both cameras of a frame
        assert!(!r.ok(4, 50, 2, 4) && !r.ok(4, 50, 2, 4) && r.ok(4, 52, 2, 4) && r.ok(4, 52, 2, 4));
        r.prune(200, 4);
        assert!(r.run.is_empty());
    }

    #[test]
    fn images_as_8_bit_values() {
        assert_eq!(to8(1, vec![0, 7, 255]), Some(vec![0, 7, 255]));
        let v: Vec<u8> = [0u16, 257, 65535, 300].iter().flat_map(|x| x.to_ne_bytes()).collect();
        assert_eq!(to8(2, v), Some(vec![0, 1, 255, 1]));
        let v: Vec<u8> = [514u16, 65535].iter().flat_map(|x| x.to_be_bytes()).collect();
        assert_eq!(to8(3, v), Some(vec![2, 255]));
        assert_eq!(to8(4, vec![1]), None);
    }

    #[test]
    fn the_processors_of_the_tracker_from_text() {
        assert_eq!(cpu_list("6,7,14,15").unwrap(), vec![6, 7, 14, 15]);
        assert_eq!(cpu_list(" 6-7, 14-15 ").unwrap(), vec![6, 7, 14, 15]);
        assert!(cpu_list("").is_err() && cpu_list("7-6").is_err() && cpu_list("a").is_err() && cpu_list("3-").is_err());
    }

    #[test]
    fn the_tracker_parameters_from_text() {
        let (mut o, mut s) = (TrackOpts::default(), SiftOpts::default());
        assert!(track_opts(&mut o, &mut s, "pn=16, rad=40,lags=1:2:4,nfeat=500,vmax=0").is_ok());
        assert_eq!((o.pn, o.rad, o.lags.clone(), s.nfeatures, o.vmax), (16, 40.0, vec![1, 2, 4], 500, 0.0));
        assert!(track_opts(&mut o, &mut s, "pm=1").is_err());
        assert!(track_opts(&mut o, &mut s, "pn").is_err());
        assert!(track_opts(&mut o, &mut s, "lags=1:0").is_err());
        assert!(track_opts(&mut o, &mut s, "").is_ok());
        // the lattice rule: off unless asked for
        assert_eq!((o.thin, o.ladmit), (0, true));
        assert!(track_opts(&mut o, &mut s, "thin=1,lg=2,la0=60,ladmit=0").is_ok());
        assert_eq!((o.thin, o.lg, o.la0, o.lt0, o.ladmit), (1, 2.0, 60.0, 2.0, false));
        assert!(track_opts(&mut o, &mut s, "lt0=0").is_err());
        assert_eq!(o.lsync, -1);
        assert!(track_opts(&mut o, &mut s, "lsync=0").is_ok());
        assert_eq!(o.lsync, 0);
        assert_eq!((o.cand_ang, o.ncand_old, o.oldage), (false, 0, 120.0));
        assert!(track_opts(&mut o, &mut s, "candang=1,ncandold=1,oldage=90").is_ok());
        assert_eq!((o.cand_ang, o.ncand_old, o.oldage), (true, 1, 90.0));
    }
}
