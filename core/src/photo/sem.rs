//! (SEMMASK) Semantic masks: points on masked classes are dropped.
//!
//! A file written by a separate tool holds, for some frames and for each of the two cameras, a low-resolution label
//! map of the raw image. Format: one ASCII header line `SEMMASK1 <cell> <W> <H> <ncam>\n` (cell: size of a cell in
//! raw-image pixels; W, H: cells per row and per column; ncam: cameras), then records to the end of the file, each
//! one: frame time stamp in ns (u64, little-endian; the clock of the frame times of the tracks file), camera index
//! (u8), W * H class ids (u8, row-major: cell (i, j) covers raw pixels x in [j cell, (j + 1) cell), y in
//! [i cell, (i + 1) cell)). Records in non-decreasing time; a camera may be missing for a frame. Class ids: 0 other,
//! 1 sky, 2 person, 3 animal, 4 vehicle, 5 vegetation, 6 water; an unknown id counts as 0.
//!
//! A frame matches a record of camera c when the times agree within 5 ms. At such a frame (`sem_frame`, called by
//! `add_frame` after the front end's hook, before the solve) every point with an observation of camera c in a cell of
//! a killed class (SEMKILL, default 1,2,3) is dropped: it becomes `dead` (no observation of it joins a frame again),
//! its observations leave every frame of the window, the front end forgets its track (`Photo::drop_pt`), and a point
//! kept for re-acquisition or hosted by a historical keyrig is removed, as `hist_manage` removes a keyrig's point
//! whose template is gone. The front end refuses the new-point candidates of that frame and camera in killed cells
//! (track.rs).
//!
//! (SEMSHORT=<classes>, SEMSHORTAGE=<n>, default 10) Short tracks on the classes listed instead of none; those classes
//! are never killed (also when SEMKILL lists them) and their candidates are not refused.
//!   Label: at a frame with a record of camera c (inside `photoTrack`, after the live points are aligned and the far cap
//!   applied, before the new points), a live point with an observation of c in a cell of a listed class is labelled
//!   "short"; a labelled point whose observations of the matched cameras are all in cells of other classes loses the
//!   label. The new points of such a frame are judged the same way after they are made. Labels persist between map
//!   frames. Photometric points and the corner tracks of the tracks file are labelled (not matcher points).
//!   Cut: at every frame the front end runs, a labelled point observed in it whose track spans n frames (frames from the
//!   frame of its first observation by the front end, probation included, to this one: `fid - born + 1 >= n`) is cut:
//!   this frame's observation is its last. At the start of the next frame (`short_pre`, before the front end) it ends as
//!   a track the front end loses there ends: the template goes (`drop_pt`, `last_fr` = the cut frame), and its id
//!   becomes `dead`, so that no observation of it joins a frame again. Its observations in the window are untouched.
//!   A labelled point is never made dormant (kept for re-acquisition or a keyrig): lost, its template goes.
//!   Successor: in the cut frame, a new point (new id) is made at the raw pixel of the cut point's first observation of
//!   the frame, in that camera, from this frame's image, by the checks of a new-point candidate (template, position,
//!   stereo search) without the cell occupancy, the per-cell choice, the corner test, the far / mono caps and the
//!   number wanted; it is labelled. Its observations (and its stereo match) join this frame with those of the cut point.
//!   (`short_stat`, after each solved frame) the observations of a followed point that are in the solve (admitted
//!   points' raw observations) are collected until its last one has left the window: what a cut track gave.
//!
//! (SEMSKYRHO=<rho>, SEMSKYAGE=<n>, default 20) Only far points of the sky class are dropped. With SEMSKYRHO set and
//! class 1 (sky) killed, a point observed at a map frame in a sky cell (and in no cell of another killed class, which
//! drops it as before) is "judged" and dropped (as above) only if (a) the estimator has it (`Brk::pt`), (b) its age
//! `fid - born >= n`, born as SEMSHORT has it (photometric point: `PPt::born`, the frame of its first observation by
//! the front end, probation included; corner track: `Pt::born`, the frame of its first observation that joined a
//! frame), and (c) `|Pt::f[2]| <= rho` (1/m). `f = (u, v, rho)` is the point in its chart: (u, v) the normalized
//! coordinates and rho the inverse depth along the optical axis of the anchor camera (`Pt::ra`, `Pt::ca`: the camera of
//! its first observation that joined a frame, at that frame's state; the host frame's camera with HOST=1, the keyrig's
//! with HIST); world point = ca + ra (u, v, 1) / rho. Otherwise it stays an ordinary point. Candidates in sky cells are
//! then not refused. The other killed classes are unchanged. Not together with SEMSHORT on class 1.
//!
//! (SEMSKYIN=<px>, with SEMSKYRHO; px >= 0) The inside of the sky is dropped outright, its edge judged. When the maps
//! are read (`Sem::split_sky`), every sky cell of every record is split: it is INSIDE when every cell whose rectangle
//! lies within px raw pixels of its own (Euclidean distance between the two rectangles; 0 for cells sharing an edge or
//! a corner) is sky as well. Cells outside the grid and cells of the dark rim of the image (centre more than `RIM_R` =
//! 300 px from the middle of the grid, which the mask tool writes as class 0) do not count as another class. A point
//! observed at a map frame in an inside sky cell is dropped as a killed class is (counted apart; a cell of another
//! killed class wins the count), new-point candidates in inside sky cells are refused; a point in an edge sky cell
//! (and in no inside or other killed cell) is judged as SEMSKYRHO has it, candidates there are not refused. Class 1
//! must be in SEMKILL.
//!
//! (SEMDELAY=<n>, n frames per map; 0 or unset: off) A label-map network that runs beside the estimator and needs n
//! frames per image: the record of the k-th camera (k = 0, 1, in file order) of a map frame F is applied at frame
//! F + (k + 1) n; nothing is known of F's labels before. At F (`sem_delayed`, in place of the judgement) the raw pixel
//! of every observation the record would judge (cameras with a record; photometric points, corner tracks, points on
//! probation, the points made in F; not dead, not matcher points) is kept with its point id. At the first frame G at or
//! after its due frame the record is applied: the kept observations of its camera of points still alive (not dead;
//! held by the estimator or the front end, or a corner track with observations to come) are judged as at a map frame
//! (killed class, inside sky, far-only edge sky with the point's state and age at G), and the points to drop are
//! dropped at G as above. Points born after F are not judged by it. No candidate is refused; the points made in F that the map drops
//! are counted apart. A map frame is forgotten once all its records are applied; records due after the last frame are
//! never applied. Not with SEMSHORT.
//!
//! (SEMSTART=<n>, n >= 0; unset: off) No action while the filter starts. The filter has started at frame S, its first
//! solved frame (with VIA the frame of the alignment, without it the first frame); `add_frame` tells the rule after
//! the alignment of S, so the hook of S itself runs before the start (`Sem::filter_solved`; a restart of the run
//! begins with a new estimator and a new rule). A map frame F is acted on only when, at the hook of F, the filter has
//! started (S < F) and F >= S + n (`start_acts`; n = 0 and n = 1 are the same rule); every other map frame is skipped:
//! no point is dropped or judged (no class, no far-only sky), no candidate is refused, no SEMSHORT label is given or
//! removed, no SEMLOG line is written, and with SEMDELAY or SEMLIVE no observation is kept, so that its records are
//! never applied. The decision is made at F in every mode (from a file without or with SEMDELAY, live), the same one
//! in each. Live: a map frame skipped is not submitted (no images, no request: the frames submitted are those of the
//! file mode, and with SEMSAVE only their records are saved). The end adds the frame S and the map frames skipped
//! with their records (live: the records not requested); a skipped frame is not among the frames matched.
//!
//! (SEMLIVE=<command>; SEMEVERY=<n>, default 20; SEMSAVE=<file>) Label maps computed while the estimator runs, by a
//! label-map server in a child process (`sh -c <command>`, e.g. tools/sem_server.py). Not with SEMMASK, not with
//! SEMSHORT. The rule's switches (SEMKILL, SEMSKYRHO, SEMSKYAGE, SEMSKYIN, SEMDELAY, SEMSTART, SEMLOG) act on its
//! records as on a file's; the inside of the sky (`split_sky`) is found per record when it arrives. One worker thread (sem_live.rs)
//! owns the child's stdin and stdout; the estimator sends it requests and receives the records through two channels.
//! At set-up the child is started and its header line (the file's) awaited: a malformed header, or a child that ends
//! before it, stops the run.
//!   Protocol (little-endian): request: u64 time (ns, the frame's), u8 camera, u16 width, u16 height, then width *
//!   height bytes, the raw 8-bit image (row-major, the sensor's raw orientation); reply: one record exactly as in the
//!   file (u64 time, u8 camera, W * H class ids). EOF on its stdin ends the child.
//!   Map frames: the frames whose index is a multiple of n (`fid % n == 0`; with SEMSTART those it does not skip). At a
//!   map frame (`sem_frame`) the
//!   observations its records will judge are kept as SEMDELAY keeps them, and the images of camera 0, then camera 1,
//!   are submitted: the front end's images of the frame (its level-0 intensities turned back into the 8-bit values)
//!   when it ran on this frame, else the images read from the image source (a frame without images is not submitted).
//!   Applying, deterministic (SEMDELAY=n > 0): the record of the k-th camera of map frame F is applied exactly at frame
//!   F + (k + 1) n, as from a file with SEMDELAY: a record that came earlier is held until then, one that has not come
//!   is waited for there (blocking). No map frame is skipped: at a map frame whose previous map has not all come, the
//!   estimator waits for it first. With the same maps the output equals that of SEMMASK=<file> SEMDELAY=n.
//!   Applying, asynchronous (SEMDELAY unset or 0): at every frame the records that have come are applied (to the kept
//!   observations of their map frame, with the points' state of that frame); a map frame at which the previous map is
//!   still being computed is skipped. The output depends on the timing: not reproducible run to run.
//!   No candidate is refused in either mode. SEMSAVE=<file>: every record received (those that come after the last
//!   frame included) is also written to a file of the SEMMASK format, in arrival order (= time order), so that a
//!   recording's maps can be computed once and reused with SEMMASK; flushed at the end.
//!   A child that stops serving mid-run (its output closed, a record that does not answer its request): one message;
//!   the rule stops acting (the pending map frames are forgotten), the run goes on. At the end of the run, and when the
//!   estimator stops early, the child's stdin is closed and the child waited for (after an error, killed if it has not
//!   exited within 5 s).
//!   The end adds `SEMLIVE: ...`: map frames submitted, skipped while busy, without images; records received (of them
//!   after the last frame); latency of a record, submit to arrival (wall clock, ms; frames from the map frame to the
//!   frame at which it was taken in), mean and largest; waits of the deterministic mode and the time waited; whether
//!   the child stopped mid-run; the child's exit status.
//!
//! (SEMLOG=<file>, diagnostic; no effect on the estimate) at every map frame, before any point is dropped, one text line
//! per observation of camera 0 or 1 in the new frame's `obs` of a point that is not dead (all classes), 15 columns:
//!   fid id cam x y class known rho rows age kind stereo parallax baseline fate
//! x, y: the raw pixel (as SEMMASK takes it; NaN when it does not project); class 0 ..= 6 (-1: no record of this camera
//! at this frame, or no pixel); known: the estimator has the point (0/1); rho: `Pt::f[2]` (0 when unknown); rows: rows
//! of the point (`Pt::a`, 0 when unknown); age: fid - born (as above; 0 for a point without either); kind: 0 photometric
//! point of the front end, 1 corner track, 2 matcher point; stereo: `PPt::stereo` (0/1; -1 when not a front-end point);
//! parallax (deg) and baseline (m), measured, for a photometric point whose template was never renewed (`PPt::tf < 0`;
//! else NaN, as for other kinds): the angle between the host bearing in the world (`PPt::rh * PPt::ray[0]`) and the
//! bearing of this observation in the world (the new frame's predicted state and the camera's extrinsics applied to the
//! unprojected observation), and the component perpendicular to the host bearing of the vector from the host camera
//! position `PPt::ph` to this observation's camera position; fate: 0 kept, 1 dropped (a killed class), 2 dropped as
//! far by SEMSKYRHO, 3 dropped as inside sky (SEMSKYIN). With SEMDELAY the lines of a record are written when it is
//! applied, one per kept observation of its camera of a point still alive then (as above), with 16 columns: fid is
//! the frame where the map is applied, x, y the raw pixel of the map frame, class from the record, known, rho, rows,
//! age, kind, stereo at fid, parallax and baseline NaN, fate, and a 16th column: the map frame.
//!
//! Without SEMMASK or SEMLIVE the rule's switches (SEMKILL, SEMSKYRHO, SEMSKYAGE, SEMSKYIN, SEMDELAY, SEMSTART) have no
//! effect;
//! one line says so (a device profile may set them for runs that give a label map). SEMSHORT and SEMLOG stop the run
//! without a label map, SEMEVERY and SEMSAVE without SEMLIVE.
use super::sem_live::{Live, Msg, Plan, Rec, Req};
use super::Photo;
use crate::brk::Brk;
use crate::mat::{V2, V3};
use crate::nav::Nav;
use crate::points::{Ob, Pt, Win};
use std::collections::{BTreeMap, BTreeSet};

/// number of class ids known (0 ..= 6); an unknown id is class 0
pub const NCLS: usize = 7;
/// largest time difference of a frame and a record (ns)
pub const TOL_NS: i64 = 5_000_000;
const NAMES: [&str; NCLS] = ["other", "sky", "person", "animal", "vehicle", "vegetation", "water"];

/// The label maps of a recording and the switch's state
#[derive(Debug, Default)]
pub struct Sem {
    /// cell size (raw-image pixels), cells per row and per column, cameras
    pub cell: usize,
    pub w: usize,
    pub h: usize,
    pub ncam: usize,
    /// records: time (ns), camera, class ids (w * h, row-major), in non-decreasing time
    pub t: Vec<i64>,
    pub cam: Vec<u8>,
    pub lab: Vec<Vec<u8>>,
    /// killed classes (SEMKILL)
    pub kill: [bool; NCLS],
    /// frames with at least one record; points dropped by class: with rows, without rows; candidates refused
    pub n_frames: i64,
    pub drop_rows: [i64; NCLS],
    pub drop_norows: [i64; NCLS],
    pub cand_refused: i64,
    /// (SEMSHORT) short tracks
    pub short: Short,
    /// (SEMSKYRHO) far points of the sky class only
    pub sky: Sky,
    /// (SEMSKYIN) per record, the inside sky cells (bit k of word k / 64: cell k, row-major); empty when off
    pub inside: Vec<Vec<u64>>,
    /// (SEMDELAY) delayed label maps
    pub delay: Delay,
    /// (SEMSTART) no action while the filter starts
    pub start: Start,
    /// (SEMLOG=<file>, diagnostic) the observations of the map frames (format at the head of the file)
    pub log: Option<std::sync::Arc<std::sync::Mutex<std::io::BufWriter<std::fs::File>>>>,
    /// (SEMLIVE) the live source of the records (None: the records of SEMMASK's file)
    pub live: Option<Box<Src>>,
}

/// (SEMLIVE) a record not yet received, in `Pend::recs`
const NOT_YET: usize = usize::MAX;

/// (SEMLIVE) the live source: the child and its worker, the switches, the requests in flight, the counts
#[derive(Debug)]
pub struct Src {
    pub live: Live,
    /// map frames every n frames (SEMEVERY); deterministic mode (SEMDELAY > 0); the child still serves
    pub every: i32,
    pub det: bool,
    pub alive: bool,
    /// requests not answered yet, in order: map frame, camera, time (ns), when submitted
    pub fly: std::collections::VecDeque<(i32, u8, u64, std::time::Instant)>,
    /// (SEMSAVE) path, writer
    pub save: Option<(String, std::io::BufWriter<std::fs::File>)>,
    /// time to the header line (s)
    pub t_hdr: f64,
    /// map frames submitted, skipped (busy), without images; images of the front end, read from the source
    pub n_sub: i64,
    pub n_skip: i64,
    pub n_noimg: i64,
    pub n_img_fe: i64,
    pub n_img_rd: i64,
    /// records received, of them after the last frame
    pub n_recv: i64,
    pub n_recv_end: i64,
    /// latency of the records taken in during the run: wall clock (ms) sum and largest, frames sum and largest
    pub lat_ms: f64,
    pub lat_ms_max: f64,
    pub lat_fr: i64,
    pub lat_fr_max: i32,
    /// (deterministic) frames at which the estimator waited for a record, time waited (s)
    pub n_wait: i64,
    pub t_wait: f64,
    /// the child stopped serving: at frame, why; map frames forgotten then
    pub died: Option<(i32, String)>,
    pub n_lost: i64,
}

/// (SEMDELAY) an observation of a map frame kept until the record of its camera is applied: point, camera, raw
/// pixel, made in that frame (a new point of the front end)
#[derive(Clone, Copy, Debug)]
pub struct Rem {
    pub id: i32,
    pub cam: u8,
    pub x: f64,
    pub y: f64,
    pub new: bool,
}

/// (SEMDELAY) a map frame whose records are not all applied: the frame, its records (record, camera, frame at which
/// it is applied, applied), the observations kept. (SEMLIVE) record `NOT_YET`: not received yet
#[derive(Clone, Debug, Default)]
pub struct Pend {
    pub f: i32,
    pub recs: Vec<(usize, usize, i32, bool)>,
    pub obs: Vec<Rem>,
}

/// (SEMDELAY=<n>) the switch's state and counts
#[derive(Clone, Debug, Default)]
pub struct Delay {
    /// frames per label map (0: off)
    pub n: i32,
    /// the map frames with records not yet applied, oldest first
    pub pend: std::collections::VecDeque<Pend>,
    /// records applied; observations kept; points dropped when a record was applied, of them made at its map frame;
    /// kept observations of points already dead, or gone (neither the estimator nor the front end has them and no
    /// later observation will come) when the record was applied
    pub n_applied: i64,
    pub n_kept_obs: i64,
    pub n_drop: i64,
    pub n_drop_new: i64,
    pub n_dead: i64,
    pub n_gone: i64,
    /// most map frames pending at once
    pub max_pend: usize,
}

/// (SEMSTART=<n>) the switch's state and counts
#[derive(Clone, Debug)]
pub struct Start {
    /// frames after the filter's start before a map frame is acted on (-1: off)
    pub n: i32,
    /// the frame the filter started at: its first solved frame (-1: not yet; set by `add_frame` after that frame's
    /// alignment, i.e. after the hook of that frame)
    pub s: i32,
    /// map frames skipped; their records (in the live mode: the records not requested)
    pub n_skip: i64,
    pub n_skip_rec: i64,
}

impl Default for Start {
    fn default() -> Start {
        Start { n: -1, s: -1, n_skip: 0, n_skip_rec: 0 }
    }
}

/// (SEMSTART) the label-map rule acts on map frame `f`, the filter having started at frame `s` (-1: not yet) and
/// SEMSTART being `n` (-1: off): always when off; else only when the filter started at a frame before `f` (the hook
/// of a frame runs before its alignment) and `f >= s + n`
pub fn start_acts(f: i32, s: i32, n: i32) -> bool {
    n < 0 || (s >= 0 && s < f && f >= s + n)
}

impl Sem {
    /// (SEMSTART) the rule acts on map frame `f` (see `start_acts`)
    #[inline]
    pub fn acts(&self, f: i32) -> bool {
        start_acts(f, self.start.s, self.start.n)
    }
    /// (SEMSTART; add_frame, at every solved frame `fid`) the filter has started: its first solved frame kept
    pub fn filter_solved(&mut self, fid: i32) {
        if self.start.s < 0 {
            self.start.s = fid;
        }
    }
    /// (SEMSTART) map frame skipped, with `nrec` records
    fn skip_start(&mut self, nrec: usize) {
        self.start.n_skip += 1;
        self.start.n_skip_rec += nrec as i64;
    }
}

/// (SEMSKYRHO, SEMSKYAGE) the rule and its counts
#[derive(Clone, Debug, Default)]
pub struct Sky {
    pub on: bool,
    /// largest |inverse distance| (1/m) of a point dropped; smallest age (frames)
    pub rho: f64,
    pub age: i32,
    /// sky points judged; dropped as far; kept: near (|rho| above the limit), too young, unknown to the estimator
    pub n_judged: i64,
    pub n_far: i64,
    pub n_near: i64,
    pub n_young: i64,
    pub n_unknown: i64,
    /// (SEMSKYIN=<px>) the inside of the sky is dropped outright: on, distance (raw pixels)
    pub in_on: bool,
    pub in_px: f64,
    /// sky cells of all records, of them inside; points dropped as inside sky with rows, without rows; candidates
    /// refused in inside sky cells
    pub n_cells: i64,
    pub n_cells_in: i64,
    pub n_in_rows: i64,
    pub n_in_norows: i64,
    pub cand_in: i64,
}

/// class id of the sky
pub const SKY: usize = 1;
/// (SEMSKYIN) the mark of a point dropped as inside sky in the maps of the points to drop (not a class id)
const INSIDE: usize = NCLS;
/// (SEMSKYIN) radius (raw pixels) around the image centre outside which a cell is the dark rim of the image
pub const RIM_R: f64 = 300.0;

/// (SEMSHORT) a point followed for the statistic of the observations a cut track gave: the frame of its first
/// observation, the cut frame (-1: not cut), made as a successor, its observations seen in the solve (frame, camera)
#[derive(Clone, Debug, Default)]
pub struct Trk {
    pub born: i32,
    pub cut: i32,
    pub succ: bool,
    pub seen: Vec<(i32, u8)>,
}

/// (SEMSHORT) the switch's state and counts
#[derive(Clone, Debug, Default)]
pub struct Short {
    pub on: bool,
    /// classes with short tracks; frames a track may span (SEMSHORTAGE)
    pub cls: [bool; NCLS],
    pub age: i32,
    /// the labelled points
    pub lab: BTreeSet<i32>,
    /// cut in the last frame the front end ran: (id, cut frame), ended by `short_pre`
    pub pend: Vec<(i32, i32)>,
    /// points followed for the statistic
    pub trk: BTreeMap<i32, Trk>,
    /// labels given (to points without one; successors not counted), removed at a map frame, removed because the point
    /// ended before its cut (lost, dropped, dead)
    pub n_lab: i64,
    pub n_unlab: i64,
    pub n_ended: i64,
    /// tracks cut: photometric points, corner tracks; of them with a keyrig state (hosted by a keyrig, re-hosted, kept)
    pub n_cut: [i64; 2],
    pub n_cut_hist: i64,
    /// successors started, not started (template or position check), started though not corner-like (PHCORN)
    pub n_succ: i64,
    pub n_succ_fail: i64,
    pub n_succ_corn: i64,
    /// labelled points lost by the front end that would have been made dormant
    pub n_nodorm: i64,
    /// cut tracks finished (all observations out of the window): [all, successors]; their observations in the solve
    /// (sum), the frames of those (sum); frames spanned (sum, all); count of tracks by frames with observations in the
    /// solve (0 ..= 63, the last: more)
    pub fin_n: [i64; 2],
    pub fin_obs: [i64; 2],
    pub fin_frm: [i64; 2],
    pub fin_frames: i64,
    pub fin_hist: Vec<i64>,
    /// (SEMSHORTLOG=<file>, diagnostic) one line per event: `L f id` labelled, `U f id` label removed at a map frame,
    /// `E f id` labelled point ended before its cut, `C f id born` cut, `S f id old cam x y` successor started (raw
    /// pixel), `F f old` successor not started; f the frame
    pub log: Option<std::sync::Arc<std::sync::Mutex<std::io::BufWriter<std::fs::File>>>>,
}

impl Short {
    /// SEMSHORT=<list>, SEMSHORTAGE=<n>
    pub fn set(&mut self, list: &str, age: i32) -> Result<(), String> {
        self.cls = [false; NCLS];
        for v in list.split(',').map(str::trim).filter(|v| !v.is_empty()) {
            match v.parse::<usize>() {
                Ok(k) if k < NCLS => self.cls[k] = true,
                _ => return Err(format!("SEMSHORT: '{}' is not a class id (0 ..= {})", v, NCLS - 1)),
            }
        }
        if !self.cls.iter().any(|&b| b) {
            return Err(format!("SEMSHORT: '{}' lists no class", list));
        }
        if age < 2 {
            return Err(format!("SEMSHORTAGE: {} frames (at least 2)", age));
        }
        self.age = age;
        self.on = true;
        Ok(())
    }
    /// a track first observed in frame `born` is cut in frame `fid`
    #[inline]
    pub fn due(&self, fid: i32, born: i32) -> bool {
        fid - born + 1 >= self.age
    }
    /// the labels at a map frame: `oc` the (id, class) of the observations of the cameras with a record. A point with
    /// one observation in a listed class gets the label, one with all of them in other classes loses it. Returns the
    /// ids labelled now (without a label before) and those that lost it.
    pub fn label(&mut self, oc: &[(i32, usize)]) -> (Vec<i32>, Vec<i32>) {
        let mut v: BTreeMap<i32, bool> = BTreeMap::new();
        for &(id, k) in oc {
            let e = v.entry(id).or_insert(false);
            *e = *e || self.cls[k];
        }
        let (mut add, mut rem) = (Vec::new(), Vec::new());
        for (id, s) in v {
            if s {
                if self.lab.insert(id) {
                    add.push(id);
                }
            } else if self.lab.remove(&id) {
                rem.push(id);
            }
        }
        (add, rem)
    }
    /// (SEMSHORTLOG) a line
    fn lg(&self, a: std::fmt::Arguments) {
        if let Some(l) = self.log.as_ref() {
            use std::io::Write;
            if let Ok(mut f) = l.lock() {
                let _ = f.write_fmt(a);
                let _ = f.write_all(b"\n");
            }
        }
    }
    fn names(&self) -> String {
        (0..NCLS).filter(|&k| self.cls[k]).map(|k| format!("{} {}", k, NAMES[k])).collect::<Vec<_>>().join(", ")
    }
}

impl Sem {
    /// The file's contents; Err: what is wrong with it
    pub fn parse(b: &[u8]) -> Result<Sem, String> {
        let nl = b.iter().position(|&c| c == b'\n').ok_or("no header line")?;
        let hdr = std::str::from_utf8(&b[..nl]).map_err(|_| "header is not ASCII".to_string())?;
        let tok: Vec<&str> = hdr.split_ascii_whitespace().collect();
        if tok.len() != 5 || tok[0] != "SEMMASK1" {
            return Err(format!("bad header '{}' (expected 'SEMMASK1 <cell> <W> <H> <ncam>')", hdr));
        }
        let num = |s: &str| s.parse::<usize>().map_err(|_| format!("bad header '{}': '{}' is not a positive integer", hdr, s));
        let (cell, w, h, ncam) = (num(tok[1])?, num(tok[2])?, num(tok[3])?, num(tok[4])?);
        if cell == 0 || w == 0 || h == 0 || !(1..=2).contains(&ncam) {
            return Err(format!("bad header '{}': cell, W, H must be positive, ncam 1 or 2", hdr));
        }
        let n = w * h;
        let rec = 9 + n;
        let mut s = Sem { cell, w, h, ncam, ..Default::default() };
        let mut pos = nl + 1;
        while pos < b.len() {
            if b.len() - pos < rec {
                return Err(format!("truncated record at byte {} ({} bytes left, a record has {})", pos, b.len() - pos, rec));
            }
            let mut tb = [0u8; 8];
            tb.copy_from_slice(&b[pos..pos + 8]);
            let tn = u64::from_le_bytes(tb);
            let c = b[pos + 8];
            if c as usize >= ncam {
                return Err(format!("record {} at byte {}: camera {} (the header says {} cameras)", s.t.len(), pos, c, ncam));
            }
            if tn > i64::MAX as u64 {
                return Err(format!("record {} at byte {}: time stamp {} out of range", s.t.len(), pos, tn));
            }
            let tn = tn as i64;
            if let Some(&last) = s.t.last() {
                if tn < last {
                    return Err(format!("record {} at byte {}: time {} ns before the previous record's {} ns (records must be in increasing time)", s.t.len(), pos, tn, last));
                }
            }
            s.t.push(tn);
            s.cam.push(c);
            s.lab.push(b[pos + 9..pos + rec].to_vec());
            pos += rec;
        }
        Ok(s)
    }
    /// SEMKILL: a comma-separated list of class ids (0 ..= 6)
    pub fn set_kill(&mut self, list: &str) -> Result<(), String> {
        self.kill = [false; NCLS];
        for v in list.split(',').map(str::trim).filter(|v| !v.is_empty()) {
            match v.parse::<usize>() {
                Ok(k) if k < NCLS => self.kill[k] = true,
                _ => return Err(format!("SEMKILL: '{}' is not a class id (0 ..= {})", v, NCLS - 1)),
            }
        }
        Ok(())
    }
    /// the record of camera c for a frame at time t (s): the nearest one within 5 ms (the first on a tie)
    pub fn find(&self, t: f64, c: usize) -> Option<usize> {
        let tn = (t * 1e9).round() as i64;
        let mut k = self.t.partition_point(|&x| x < tn - TOL_NS);
        let mut best: Option<(i64, usize)> = None;
        while k < self.t.len() && self.t[k] <= tn + TOL_NS {
            let d = (self.t[k] - tn).abs();
            if self.cam[k] as usize == c && best.map_or(true, |(bd, _)| d < bd) {
                best = Some((d, k));
            }
            k += 1;
        }
        best.map(|(_, k)| k)
    }
    /// the class of record r at the raw pixel (x, y): the cell that holds it; a pixel outside the map belongs to the
    /// nearest border cell (an unknown id is 0)
    pub fn class_at(&self, r: usize, x: f64, y: f64) -> usize {
        cls(self.lab[r][self.cell_at(x, y)])
    }
    /// the cell (row-major index) that holds the raw pixel (x, y); a pixel outside the map: the nearest border cell
    fn cell_at(&self, x: f64, y: f64) -> usize {
        let cl = |v: f64, n: usize| -> usize {
            let k = (v / self.cell as f64).floor();
            if k >= 0.0 {
                (k as usize).min(n - 1)
            } else {
                0
            }
        };
        cl(y, self.h) * self.w + cl(x, self.w)
    }
    /// (SEMSKYIN) the cell of record r that holds the raw pixel (x, y) is an inside sky cell (false when off)
    pub fn inside_at(&self, r: usize, x: f64, y: f64) -> bool {
        match self.inside.get(r) {
            Some(b) => {
                let k = self.cell_at(x, y);
                b[k / 64] >> (k % 64) & 1 == 1
            }
            None => false,
        }
    }
    /// (SEMSKYIN=<px>) the inside sky cells of every record: a sky cell is inside when every cell whose rectangle lies
    /// within px raw pixels of its own (Euclidean distance between the rectangles, 0 for cells sharing an edge or a
    /// corner) is sky as well; cells outside the grid and cells of the dark rim (centre more than `RIM_R` from the
    /// image centre, the middle of the grid) do not count as another class
    pub fn split_sky(&mut self, px: f64) {
        let (off, rim) = self.sky_geom(px);
        let (mut ns, mut ni) = (0i64, 0i64);
        let all: Vec<(Vec<u64>, i64, i64)> = self.lab.iter().map(|l| self.sky_split(l, &off, &rim)).collect();
        self.inside = Vec::with_capacity(self.lab.len());
        for (b, n, i) in all {
            ns += n;
            ni += i;
            self.inside.push(b);
        }
        self.sky.n_cells = ns;
        self.sky.n_cells_in = ni;
    }
    /// (SEMSKYIN, SEMLIVE) `split_sky` of the last record, added to the counts
    pub fn split_sky_last(&mut self, px: f64) {
        let (off, rim) = self.sky_geom(px);
        let (b, n, i) = self.sky_split(self.lab.last().unwrap(), &off, &rim);
        self.sky.n_cells += n;
        self.sky.n_cells_in += i;
        self.inside.push(b);
    }
    /// (split_sky) the offsets (rows, columns) of the cells within px of a cell; the cells of the dark rim
    fn sky_geom(&self, px: f64) -> (Vec<(i64, i64)>, Vec<bool>) {
        let (w, h, c) = (self.w, self.h, self.cell as f64);
        // (|d| cells apart: a gap of (|d| - 1) cells)
        let gap = |d: i64| if d == 0 { 0.0 } else { (d.abs() - 1) as f64 * c };
        let m = (px / c).floor() as i64 + 1;
        let mut off: Vec<(i64, i64)> = Vec::new();
        for di in -m..=m {
            for dj in -m..=m {
                if (di, dj) != (0, 0) && gap(dj).hypot(gap(di)) <= px {
                    off.push((di, dj));
                }
            }
        }
        let (cx, cy) = (w as f64 * c / 2.0, h as f64 * c / 2.0);
        let rim: Vec<bool> = (0..w * h).map(|k| ((((k % w) as f64 + 0.5) * c - cx).hypot(((k / w) as f64 + 0.5) * c - cy)) > RIM_R).collect();
        (off, rim)
    }
    /// (split_sky) the inside sky cells of the class ids `l`: the bits, sky cells, of them inside
    fn sky_split(&self, l: &[u8], off: &[(i64, i64)], rim: &[bool]) -> (Vec<u64>, i64, i64) {
        let (w, h) = (self.w, self.h);
        let (mut ns, mut ni) = (0i64, 0i64);
        let mut b = vec![0u64; (w * h + 63) / 64];
        for k in 0..w * h {
            if cls(l[k]) != SKY {
                continue;
            }
            ns += 1;
            let (i, j) = ((k / w) as i64, (k % w) as i64);
            let ins = off.iter().all(|&(di, dj)| {
                let (i2, j2) = (i + di, j + dj);
                if i2 < 0 || j2 < 0 || i2 >= h as i64 || j2 >= w as i64 {
                    return true;
                }
                let k2 = i2 as usize * w + j2 as usize;
                rim[k2] || cls(l[k2]) == SKY
            });
            if ins {
                b[k / 64] |= 1u64 << (k % 64);
                ni += 1;
            }
        }
        (b, ns, ni)
    }
    /// the killed class at a raw pixel of record r (None: not killed or a pixel that is not a number)
    pub fn killed_at(&self, r: usize, x: f64, y: f64) -> Option<usize> {
        if !(x.is_finite() && y.is_finite()) {
            return None;
        }
        let k = self.class_at(r, x, y);
        if self.kill[k] {
            Some(k)
        } else {
            None
        }
    }
    /// a new-point candidate at a raw pixel of record r is refused: a killed class, but not the sky with SEMSKYRHO
    /// except an inside sky cell (SEMSKYIN)
    pub fn refused_at(&self, r: usize, x: f64, y: f64) -> bool {
        self.refusal(r, x, y) != 0
    }
    /// the reason a candidate at a raw pixel of record r is refused: 0 not refused, 1 a killed class, 2 (SEMSKYIN) an
    /// inside sky cell
    pub fn refusal(&self, r: usize, x: f64, y: f64) -> u8 {
        match self.killed_at(r, x, y) {
            Some(k) if self.sky.on && k == SKY => {
                if self.inside_at(r, x, y) {
                    2
                } else {
                    0
                }
            }
            Some(_) => 1,
            None => 0,
        }
    }
    /// the killed classes, for the log lines
    pub fn kill_names(&self) -> String {
        (0..NCLS).filter(|&k| self.kill[k]).map(|k| format!("{} {}", k, NAMES[k])).collect::<Vec<_>>().join(", ")
    }
}

/// a class id of a file: an unknown id is 0
#[inline]
fn cls(v: u8) -> usize {
    if (v as usize) < NCLS {
        v as usize
    } else {
        0
    }
}

/// the switches of the rule that have no effect without a label map
const RULE_KEYS: [&str; 6] = ["SEMKILL", "SEMSKYRHO", "SEMSKYAGE", "SEMSKYIN", "SEMDELAY", "SEMSTART"];

/// (no SEMMASK) one line when switches of the rule are set: the rule is inactive
pub(super) fn inactive_note() {
    let set: Vec<&str> = RULE_KEYS.iter().copied().filter(|n| crate::config::env_str(n).map_or(false, |v| !v.is_empty())).collect();
    if !set.is_empty() {
        eprintln!("SEMMASK: no label map given: the label-map rule is inactive ({} set, no effect)", set.join(", "));
    }
}

/// (photo_setup) SEMMASK=<file>, SEMKILL=<list>: the maps read; Err: the message the run stops with
pub(super) fn setup(ph: &mut Photo) -> Result<(), String> {
    let short = crate::config::env_str("SEMSHORT").filter(|v| !v.is_empty());
    let skyrho = crate::config::env_str("SEMSKYRHO").filter(|v| !v.is_empty());
    let semlog = crate::config::env_str("SEMLOG").filter(|v| !v.is_empty());
    let skyin = crate::config::env_str("SEMSKYIN").filter(|v| !v.is_empty());
    // (SEMLIVE) the live source of the label maps
    let live = crate::config::env_str("SEMLIVE").filter(|v| !v.is_empty());
    if live.is_none() {
        for n in ["SEMEVERY", "SEMSAVE"] {
            if crate::config::env_str(n).map_or(false, |v| !v.is_empty()) {
                return Err(format!("{}: needs SEMLIVE (the live label maps)", n));
            }
        }
    }
    let path = match crate::config::env_str("SEMMASK") {
        Some(p) if !p.is_empty() => {
            if live.is_some() {
                return Err("SEMMASK and SEMLIVE: two sources of label maps; set one of them".to_string());
            }
            p
        }
        _ if live.is_some() => String::new(),
        _ => {
            for (v, n) in [(short.is_some(), "SEMSHORT"), (semlog.is_some(), "SEMLOG")] {
                if v {
                    return Err(format!("{}: needs the label maps of SEMMASK", n));
                }
            }
            inactive_note();
            return Ok(());
        }
    };
    let src = if live.is_some() { "SEMLIVE" } else { "SEMMASK" };
    if ph.mode == 0 {
        return Err(format!("{}: needs the photometric front end (PHOTO=1, 2)", src));
    }
    if !ph.kb_ok {
        return Err(format!("{}: needs the camera calibration of the front end (PHCAL)", src));
    }
    let mut s = if live.is_some() {
        if short.is_some() {
            return Err("SEMLIVE and SEMSHORT: the short tracks are labelled at the map frame itself; set one of them".to_string());
        }
        Sem::default()
    } else {
        let b = std::fs::read(&path).map_err(|e| format!("SEMMASK: cannot read {}: {}", path, e))?;
        Sem::parse(&b).map_err(|e| format!("SEMMASK: {}: {}", path, e))?
    };
    s.set_kill(&crate::config::env_str("SEMKILL").unwrap_or_else(|| "1,2,3".to_string()))?;
    // (SEMSKYRHO) far sky points only
    if let Some(v) = skyrho.as_ref() {
        let rho = v.trim().parse::<f64>().ok().filter(|x| x.is_finite() && *x >= 0.0).ok_or_else(|| format!("SEMSKYRHO: '{}' is not a number >= 0", v))?;
        let age = crate::config::env_str("SEMSKYAGE").map_or(Ok(20), |v| v.trim().parse::<i32>().map_err(|_| format!("SEMSKYAGE: '{}' is not an integer", v)))?;
        if age < 0 {
            return Err(format!("SEMSKYAGE: {} frames (at least 0)", age));
        }
        s.sky = Sky { on: true, rho, age, ..Default::default() };
    }
    // (SEMSKYIN) the inside of the sky dropped outright
    if let Some(v) = skyin.as_ref() {
        if !s.sky.on {
            return Err("SEMSKYIN: needs SEMSKYRHO (the edge of the sky is judged as far or near)".to_string());
        }
        let px = v.trim().parse::<f64>().ok().filter(|x| x.is_finite() && *x >= 0.0).ok_or_else(|| format!("SEMSKYIN: '{}' is not a number >= 0", v))?;
        s.sky.in_on = true;
        s.sky.in_px = px;
        s.split_sky(px);
    }
    // (SEMDELAY) the maps arrive n frames per map late
    if let Some(v) = crate::config::env_str("SEMDELAY").filter(|v| !v.is_empty()) {
        s.delay.n = v.trim().parse::<i32>().ok().filter(|n| *n >= 0).ok_or_else(|| format!("SEMDELAY: '{}' is not an integer >= 0", v))?;
        if s.delay.n > 0 && short.is_some() {
            return Err("SEMDELAY and SEMSHORT: the short tracks are labelled at the map frame itself; set one of them".to_string());
        }
    }
    // (SEMSTART) no action while the filter starts
    if let Some(v) = crate::config::env_str("SEMSTART").filter(|v| !v.is_empty()) {
        s.start.n = v.trim().parse::<i32>().ok().filter(|n| *n >= 0).ok_or_else(|| format!("SEMSTART: '{}' is not an integer >= 0", v))?;
    }
    if let Some(p) = semlog.as_ref() {
        let f = std::fs::File::create(p).map_err(|e| format!("SEMLOG: cannot write {}: {}", p, e))?;
        s.log = Some(std::sync::Arc::new(std::sync::Mutex::new(std::io::BufWriter::new(f))));
    }
    // (SEMSHORT) its classes are not killed
    let mut won = Vec::new();
    if let Some(list) = short.as_ref() {
        let age = crate::config::env_str("SEMSHORTAGE").map_or(Ok(10), |v| v.trim().parse::<i32>().map_err(|_| format!("SEMSHORTAGE: '{}' is not an integer", v)))?;
        s.short.set(list, age)?;
        if s.sky.on && s.short.cls[SKY] {
            return Err("SEMSKYRHO and SEMSHORT on class 1 (sky): two rules for one class; set one of them".to_string());
        }
        if let Some(p) = crate::config::env_str("SEMSHORTLOG").filter(|v| !v.is_empty()) {
            let f = std::fs::File::create(&p).map_err(|e| format!("SEMSHORTLOG: cannot write {}: {}", p, e))?;
            s.short.log = Some(std::sync::Arc::new(std::sync::Mutex::new(std::io::BufWriter::new(f))));
        }
        for k in 0..NCLS {
            if s.short.cls[k] && s.kill[k] {
                s.kill[k] = false;
                won.push(NAMES[k]);
            }
        }
    }
    if let Some(cmd) = live.as_ref() {
        live_setup(&mut s, cmd)?;
    } else {
        eprintln!(
            "SEMMASK: {} records of {} x {} cells of {} px ({} cameras) from {}; at a frame within {} ms of a record of a camera, the points observed by it in a cell of the classes {} are dropped (rows or not) and the new-point candidates there refused",
            s.t.len(),
            s.w,
            s.h,
            s.cell,
            s.ncam,
            path,
            TOL_NS / 1_000_000,
            s.kill_names()
        );
    }
    if s.short.on {
        eprintln!(
            "SEMSHORT: on the classes {} only short tracks: a point labelled at a map frame (an observation in such a cell) is cut when its track spans {} frames (from the frame of its first observation by the front end, probation included), and a successor is started at its pixel in the cut frame; never made dormant; these classes are not killed{} and their candidates not refused",
            s.short.names(),
            s.short.age,
            if won.is_empty() { String::new() } else { format!(" (SEMSHORT wins over SEMKILL for: {})", won.join(", ")) }
        );
    }
    if s.sky.on {
        eprintln!(
            "SEMSKYRHO: on: a point in a sky cell is dropped only if the estimator has it, its age (frames since its first observation) is at least {} (SEMSKYAGE) and its |inverse distance| at most {} 1/m; else kept; sky candidates not refused{}",
            s.sky.age,
            crate::fmt::g6(s.sky.rho),
            if s.kill[SKY] { "" } else { " (class 1 is not in SEMKILL: no effect)" }
        );
    }
    if s.sky.in_on && s.live.is_some() {
        eprintln!(
            "SEMSKYIN: on: a sky cell with only sky cells within {} px (cells outside the grid and of the image rim beyond {} px from the centre not counted) is inside the sky: points observed there are dropped; the other sky cells (the edge) as SEMSKYRHO; the cells of each live map are split when it arrives (counts at the end)",
            crate::fmt::g6(s.sky.in_px),
            RIM_R
        );
    } else if s.sky.in_on {
        eprintln!(
            "SEMSKYIN: on: a sky cell with only sky cells within {} px (cells outside the grid and of the image rim beyond {} px from the centre not counted) is inside the sky: points observed there are dropped and candidates there refused; the other sky cells (the edge) as SEMSKYRHO; inside {} of {} sky cells ({} %)",
            crate::fmt::g6(s.sky.in_px),
            RIM_R,
            s.sky.n_cells_in,
            s.sky.n_cells,
            crate::fmt::g6(100.0 * s.sky.n_cells_in as f64 / s.sky.n_cells.max(1) as f64)
        );
    }
    if s.delay.n > 0 {
        eprintln!(
            "SEMDELAY: on: the label map of the k-th camera (k = 0, 1 in file order) of a map frame F is applied at frame F + (k + 1) {}: the observations of F are kept until then and judged with the points' state of that frame; no candidate refused",
            s.delay.n
        );
    }
    if s.start.n >= 0 {
        eprintln!(
            "SEMSTART: on: a map frame F is acted on only when the filter has started at a frame S before F (its first solved frame) and F >= S + {}; the other map frames are skipped (nothing dropped, judged, refused or kept{})",
            s.start.n,
            if s.live.is_some() { ", no images submitted" } else { "" }
        );
    }
    if let Some(p) = semlog.as_ref() {
        eprintln!("SEMLOG: the observations of the map frames to {}{}", p, if s.delay.n > 0 { " (written when a map is applied)" } else { "" });
    }
    ph.sem = Some(Box::new(s));
    Ok(())
}

impl Photo {
    /// (SEMSHORT) a labelled point
    #[inline]
    pub(super) fn short_has(&self, id: i32) -> bool {
        self.sem.as_ref().map_or(false, |s| s.short.on && s.short.lab.contains(&id))
    }
    /// (SEMSHORT) the switch is on
    #[inline]
    pub(super) fn short_on(&self) -> bool {
        self.sem.as_ref().map_or(false, |s| s.short.on)
    }
    /// (SEMSHORT, map frame) the (id, class) of the observations in `obs` of the cameras with a record at time t: of
    /// photometric points of the front end and corner tracks, not dead
    fn short_classes(&self, w: &Win, dead: &BTreeSet<i32>, t: f64, obs: &[Ob]) -> Vec<(i32, usize)> {
        let s = self.sem.as_ref().unwrap();
        let rec: Vec<Option<usize>> = (0..2).map(|c| if c < s.ncam { s.find(t, c) } else { None }).collect();
        if rec.iter().all(|r| r.is_none()) {
            return Vec::new();
        }
        let mut oc = Vec::new();
        for ob in obs {
            if ob.cam >= 2 || dead.contains(&ob.id) || !(ob.id < self.id0 || self.pp.contains_key(&ob.id)) {
                continue;
            }
            let r = match rec[ob.cam] {
                Some(r) => r,
                None => continue,
            };
            let (px, ok) = self.kb[ob.cam].proj(&w.cam.unproject(&ob.z));
            if !ok || !(px.x.is_finite() && px.y.is_finite()) {
                continue;
            }
            oc.push((ob.id, s.class_at(r, f64::from(px.x), f64::from(px.y))));
        }
        oc
    }
    /// (SEMSHORT; photoTrack, after the live points and the far cap, before the new points of frame `fid` at time t)
    /// labels of a map frame, the cuts of this frame; the places of their successors (cut id, camera, raw pixel), in id
    /// order
    pub(super) fn short_cuts(&mut self, w: &Win, pt: &BTreeMap<i32, Pt>, dead: &BTreeSet<i32>, last_fr: &[i32], fid: i32, t: f64, obs: &[Ob]) -> Vec<(i32, usize, V2)> {
        // (SEMSTART) no labels at a map frame skipped
        let oc = if self.sem.as_ref().unwrap().acts(fid) { self.short_classes(w, dead, t, obs) } else { Vec::new() };
        let id0 = self.id0;
        // the frame of the first observation: of the front end for its points, of the estimator for a corner track
        let born = |pp: &BTreeMap<i32, super::PPt>, id: i32| -> i32 {
            if id >= id0 {
                pp.get(&id).map_or(fid, |q| q.born)
            } else {
                pt.get(&id).map_or(fid, |p| p.born)
            }
        };
        let pp = &self.pp;
        let s = &mut self.sem.as_mut().unwrap().short;
        if !oc.is_empty() {
            let (add, rem) = s.label(&oc);
            s.n_lab += add.len() as i64;
            s.n_unlab += rem.len() as i64;
            for id in add {
                s.lg(format_args!("L {} {}", fid, id));
                s.trk.entry(id).or_insert(Trk { born: born(pp, id), cut: -1, succ: false, seen: Vec::new() });
            }
            for id in rem {
                s.lg(format_args!("U {} {}", fid, id));
                if s.trk.get(&id).map_or(false, |k| k.cut < 0) {
                    s.trk.remove(&id);
                }
            }
        }
        // labels of points that ended (lost, dropped, dead; a corner track past its last frame)
        let alive = |id: i32| -> bool { !dead.contains(&id) && if id >= id0 { pp.get(&id).map_or(false, |q| !q.dorm) } else { (id as usize) < last_fr.len() && last_fr[id as usize] >= fid } };
        let gone: Vec<i32> = s.lab.iter().copied().filter(|&id| !alive(id)).collect();
        for id in gone {
            s.lab.remove(&id);
            s.n_ended += 1;
            s.lg(format_args!("E {} {}", fid, id));
            if s.trk.get(&id).map_or(false, |k| k.cut < 0) {
                s.trk.remove(&id);
            }
        }
        // the cuts: the first observation of a labelled point in this frame (its tracking camera)
        let mut done: BTreeSet<i32> = BTreeSet::new();
        let mut out: Vec<(i32, usize, V2)> = Vec::new();
        for ob in obs {
            if ob.cam >= 2 || done.contains(&ob.id) || !s.lab.contains(&ob.id) || dead.contains(&ob.id) {
                continue;
            }
            done.insert(ob.id);
            let b = born(pp, ob.id);
            if !s.due(fid, b) {
                continue;
            }
            let (px, ok) = self.kb[ob.cam].proj(&w.cam.unproject(&ob.z));
            s.lab.remove(&ob.id);
            s.pend.push((ob.id, fid));
            s.n_cut[(ob.id < id0) as usize] += 1;
            s.n_cut_hist += pt.get(&ob.id).map_or(false, |p| p.keep || p.anch || p.bc || p.hh >= 0 || p.rk >= 0) as i64;
            let k = s.trk.entry(ob.id).or_insert(Trk { born: b, cut: -1, succ: false, seen: Vec::new() });
            k.cut = fid;
            s.lg(format_args!("C {} {} {}", fid, ob.id, b));
            if ok && px.x.is_finite() && px.y.is_finite() {
                out.push((ob.id, ob.cam, px));
            } else {
                s.n_succ_fail += 1;
                s.lg(format_args!("F {} {}", fid, ob.id));
            }
        }
        out.sort_by_key(|x| x.0);
        out
    }
    /// (SEMSHORT) the successor of point `old` started in frame `fid` (its id, camera, pixel), or one that could not be
    pub(super) fn short_succ(&mut self, id: Option<i32>, old: i32, fid: i32, cam: usize, u: &V2, not_corner: bool) {
        let s = &mut self.sem.as_mut().unwrap().short;
        match id {
            Some(id) => {
                s.n_succ += 1;
                s.n_succ_corn += not_corner as i64;
                s.lab.insert(id);
                s.trk.insert(id, Trk { born: fid, cut: -1, succ: true, seen: Vec::new() });
                s.lg(format_args!("S {} {} {} {} {:.3} {:.3}", fid, id, old, cam, u.x, u.y));
            }
            None => {
                s.n_succ_fail += 1;
                s.lg(format_args!("F {} {}", fid, old));
            }
        }
    }
    /// (SEMSHORT; photoTrack, at its end) the labels of the new points of a map frame (`obs_new`: their observations)
    pub(super) fn short_label_new(&mut self, w: &Win, dead: &BTreeSet<i32>, fid: i32, t: f64, obs_new: &[Ob]) {
        if !self.sem.as_ref().unwrap().acts(fid) {
            return;
        }
        let oc = self.short_classes(w, dead, t, obs_new);
        if oc.is_empty() {
            return;
        }
        let s = &mut self.sem.as_mut().unwrap().short;
        let (add, rem) = s.label(&oc);
        s.n_unlab += rem.len() as i64;
        for id in add {
            // (a successor keeps its label and its entry)
            if !s.trk.contains_key(&id) {
                s.n_lab += 1;
                s.lg(format_args!("L {} {}", fid, id));
                s.trk.insert(id, Trk { born: fid, cut: -1, succ: false, seen: Vec::new() });
            }
        }
        for id in rem {
            s.lg(format_args!("U {} {}", fid, id));
            if s.trk.get(&id).map_or(false, |k| k.cut < 0) {
                s.trk.remove(&id);
            }
        }
    }
}

/// HOOK (SEMSHORT; add_frame, before the front end's hook): the points cut in the last frame the front end ran end as a
/// track the front end loses ends (template gone, `last_fr` the cut frame) and become dead
pub fn short_pre(e: &mut Brk) {
    let pend = match e.ph.sem.as_mut() {
        Some(s) if s.short.on && !s.short.pend.is_empty() => std::mem::take(&mut s.short.pend),
        _ => return,
    };
    for (id, fc) in pend {
        if id >= e.ph.id0 {
            e.ph.drop_pt(&mut e.last_fr, id);
        } else if (id as usize) < e.last_fr.len() && e.last_fr[id as usize] > fc {
            e.last_fr[id as usize] = fc;
        }
        e.dead.insert(id);
    }
}

/// HOOK (SEMSHORT; add_frame, after the solve and the gate of a solved frame): the observations of the followed points
/// that are in the solve; a cut track whose observations have all left the window is finished
pub fn short_stat(e: &mut Brk) {
    let back = match e.w.fr.back() {
        Some(f) => f.id,
        None => return,
    };
    let s = match e.ph.sem.as_mut() {
        Some(s) if s.short.on => &mut s.short,
        _ => return,
    };
    let fr = &e.w.fr;
    let mut fin: Vec<i32> = Vec::new();
    for (id, k) in s.trk.iter_mut() {
        let p = e.pt.get(id);
        if let Some(p) = p {
            for rf in &p.refs {
                let x = (fr[rf.fi].id, fr[rf.fi].obs[rf.oi].cam as u8);
                if let Err(i) = k.seen.binary_search(&x) {
                    k.seen.insert(i, x);
                }
            }
        }
        if k.cut >= 0 && back > k.cut && p.map_or(true, |p| p.refs.is_empty()) {
            fin.push(*id);
        }
    }
    for id in fin {
        let k = s.trk.remove(&id).unwrap();
        short_fin(s, &k);
    }
}

fn short_fin(s: &mut Short, k: &Trk) {
    if s.fin_hist.is_empty() {
        s.fin_hist = vec![0; 64];
    }
    let n = k.seen.len() as i64;
    let mut nf = 0i64;
    for (i, x) in k.seen.iter().enumerate() {
        nf += (i == 0 || k.seen[i - 1].0 != x.0) as i64;
    }
    for j in 0..1 + k.succ as usize {
        s.fin_n[j] += 1;
        s.fin_obs[j] += n;
        s.fin_frm[j] += nf;
    }
    s.fin_frames += i64::from(k.cut - k.born + 1);
    s.fin_hist[(nf as usize).min(63)] += 1;
}

/// the frame of a point's first observation, as SEMSHORT has it: of the front end for its points (probation
/// included), of the estimator for a corner track; `fid` when neither has it
fn sem_born(e: &Brk, fid: i32, id: i32) -> i32 {
    if id >= e.ph.id0 {
        e.ph.pp.get(&id).map_or(fid, |q| q.born)
    } else {
        e.pt.get(&id).map_or(fid, |p| p.born)
    }
}

/// (SEMLOG) one line per observation of camera 0 or 1 in `obs` of a point that is not dead (format at the head of the
/// file); `kill` the points to be dropped, `far` those of them dropped as far sky points
fn sem_log(e: &Brk, fid: i32, x: &Nav, rec: &[Option<usize>], obs: &[Ob], kill: &BTreeMap<i32, usize>, far: &BTreeSet<i32>) {
    use std::fmt::Write as _;
    let s = e.ph.sem.as_ref().unwrap();
    let w = &e.w;
    let mut out = String::new();
    for ob in obs {
        if ob.cam >= 2 || e.dead.contains(&ob.id) {
            continue;
        }
        let (px, ok) = e.ph.kb[ob.cam].proj(&w.cam.unproject(&ob.z));
        let (pxx, pxy) = if ok { (f64::from(px.x), f64::from(px.y)) } else { (f64::NAN, f64::NAN) };
        let cls: i32 = match rec[ob.cam] {
            Some(r) if ok && pxx.is_finite() && pxy.is_finite() => s.class_at(r, pxx, pxy) as i32,
            _ => -1,
        };
        let p = e.pt.get(&ob.id);
        let kind = if e.mr.is_pt(ob.id) {
            2
        } else if ob.id >= e.ph.id0 {
            0
        } else {
            1
        };
        let q = if kind == 0 { e.ph.pp.get(&ob.id) } else { None };
        let (mut par, mut base) = (f64::NAN, f64::NAN);
        if let Some(q) = q.filter(|q| q.tf < 0) {
            let bh = q.rh * q.ray[0];
            let bo = x.r * (w.rc[ob.cam] * w.cam.unproject(&ob.z));
            let (nh, no) = (bh.norm(), bo.norm());
            if nh > 0.0 && no > 0.0 {
                let (bh, bo): (V3, V3) = (bh / nh, bo / no);
                par = f64::from(bh.cross(&bo).norm()).atan2(f64::from(bh.dot(&bo))).to_degrees();
                let d: V3 = x.p + x.r * w.tc[ob.cam] - q.ph;
                base = f64::from((d - bh * d.dot(&bh)).norm());
            }
        }
        let fate = if far.contains(&ob.id) {
            2
        } else {
            match kill.get(&ob.id) {
                Some(&INSIDE) => 3,
                Some(_) => 1,
                None => 0,
            }
        };
        let _ = writeln!(
            out,
            "{} {} {} {:.3} {:.3} {} {} {:.6e} {} {} {} {} {:.5} {:.5} {}",
            fid,
            ob.id,
            ob.cam,
            pxx,
            pxy,
            cls,
            p.is_some() as i32,
            p.map_or(0.0, |p| f64::from(p.f[2])),
            p.map_or(0, |p| p.a.nrows()),
            fid - sem_born(e, fid, ob.id),
            kind,
            q.map_or(-1, |q| q.stereo as i32),
            par,
            base,
            fate
        );
    }
    if let Some(l) = s.log.as_ref() {
        use std::io::Write;
        if let Ok(mut f) = l.lock() {
            let _ = f.write_all(out.as_bytes());
        }
    }
}

/// the observations of `obs` a label map judges, with the record of their camera: (id, camera, record, raw pixel x,
/// y); cameras 0 and 1 with a record, points not dead and not matcher points, observations that project (the raw
/// pixel of the measurement, as the observation log has it)
fn judged_obs(e: &Brk, rec: &[Option<usize>], obs: &[Ob]) -> Vec<(i32, usize, usize, f64, f64)> {
    let mut v = Vec::new();
    for ob in obs {
        // (a point dropped already, here or by the gate: a corner track's observations keep coming in `obs` and are
        // refused when they join the frame)
        if ob.cam >= 2 || e.dead.contains(&ob.id) || e.mr.is_pt(ob.id) {
            continue;
        }
        let r = match rec[ob.cam] {
            Some(r) => r,
            None => continue,
        };
        let (px, ok) = e.ph.kb[ob.cam].proj(&e.w.cam.unproject(&ob.z));
        if !ok {
            continue;
        }
        v.push((ob.id, ob.cam, r, f64::from(px.x), f64::from(px.y)));
    }
    v
}

/// The judgement of observations (id, record, raw pixel x, y) at frame `fid`: the points to drop with the class of
/// their first observation in a killed cell (`INSIDE`: dropped as inside sky, SEMSKYIN, when no observation is in a
/// cell of another killed class); the far sky points among them (SEMSKYRHO); the counts of the sky points judged,
/// [judged, far, near, young, unknown]
fn judge(e: &Brk, fid: i32, items: &[(i32, usize, f64, f64)]) -> (BTreeMap<i32, usize>, BTreeSet<i32>, [i64; 5]) {
    let s = e.ph.sem.as_ref().unwrap();
    // (SEMSKYRHO) the sky is judged, not killed outright
    let sky_on = s.sky.on && s.kill[SKY];
    // the points to drop and the class of their first observation in a killed cell; (SEMSKYRHO) the points with an
    // observation in a sky cell: (SEMSKYIN) inside, at the edge
    let mut kill: BTreeMap<i32, usize> = BTreeMap::new();
    let mut skyc: BTreeSet<i32> = BTreeSet::new();
    let mut insc: BTreeSet<i32> = BTreeSet::new();
    for &(id, r, x, y) in items {
        if kill.contains_key(&id) {
            continue;
        }
        if let Some(k) = s.killed_at(r, x, y) {
            if sky_on && k == SKY {
                if s.inside_at(r, x, y) {
                    insc.insert(id);
                } else {
                    skyc.insert(id);
                }
            } else {
                kill.insert(id, k);
            }
        }
    }
    for &id in &insc {
        kill.entry(id).or_insert(INSIDE);
    }
    // (SEMSKYRHO) the sky points not dropped otherwise: dropped only when known, old enough and far
    let mut far: BTreeSet<i32> = BTreeSet::new();
    let mut nsky = [0i64; 5];
    if sky_on {
        for &id in &skyc {
            if kill.contains_key(&id) {
                continue;
            }
            nsky[0] += 1;
            match e.pt.get(&id) {
                None => nsky[4] += 1,
                Some(p) => {
                    if fid - sem_born(e, fid, id) < s.sky.age {
                        nsky[3] += 1;
                    } else if f64::from(p.f[2]).abs() > s.sky.rho {
                        nsky[2] += 1;
                    } else {
                        nsky[1] += 1;
                        far.insert(id);
                    }
                }
            }
        }
        for &id in &far {
            kill.insert(id, SKY);
        }
    }
    (kill, far, nsky)
}

/// the counts of a judgement: sky points judged and their fates; points dropped by class (with rows or without)
fn count(e: &mut Brk, kill: &BTreeMap<i32, usize>, nsky: &[i64; 5]) {
    let s = e.ph.sem.as_mut().unwrap();
    if s.sky.on && s.kill[SKY] {
        s.sky.n_judged += nsky[0];
        s.sky.n_far += nsky[1];
        s.sky.n_near += nsky[2];
        s.sky.n_young += nsky[3];
        s.sky.n_unknown += nsky[4];
    }
    for (id, &k) in kill {
        let rows = e.pt.get(id).map_or(false, |p| p.a.nrows() > 0);
        match (k == INSIDE, rows) {
            (true, true) => s.sky.n_in_rows += 1,
            (true, false) => s.sky.n_in_norows += 1,
            (false, true) => s.drop_rows[k] += 1,
            (false, false) => s.drop_norows[k] += 1,
        }
    }
}

/// the points of `kill` are dropped at frame `fid` (see the head of the file): `obs` (the new frame's) and the frames
/// of the window lose their observations
fn drop_now(e: &mut Brk, fid: i32, kill: &BTreeMap<i32, usize>, obs: &mut Vec<Ob>) {
    obs.retain(|o| !kill.contains_key(&o.id));
    // the observations of the window
    for g in e.w.fr.iter_mut() {
        g.obs.retain(|o| !kill.contains_key(&o.id));
        g.ids.retain(|id| !kill.contains_key(id));
    }
    for (&id, _) in kill {
        e.dead.insert(id);
        // the front end: the template and the track's state go; nothing more comes (an observation of this frame
        // was taken away)
        if let Some(q) = e.ph.pp.get_mut(&id) {
            if q.seen >= fid {
                q.seen = fid - 1;
            }
        }
        e.ph.drop_pt(&mut e.last_fr, id);
        if (id as usize) < e.last_fr.len() && e.last_fr[id as usize] >= fid {
            e.last_fr[id as usize] = fid - 1;
        }
        // the estimator: an ordinary point goes at the next slide (no observations, nothing to come, not kept); one
        // kept to be found again, anchored, held by a keyrig or re-hosted (HIST) is removed now, so that it is never
        // adopted or kept
        let hist_state = e.pt.get(&id).map_or(false, |p| p.keep || p.anch || p.bc || p.hh >= 0 || p.rk >= 0);
        if hist_state {
            let _p = e.pt.remove(&id);
            #[cfg(feature = "cuda")]
            if let (Some(p), Some(ds)) = (_p.as_ref(), e.ds.as_mut()) {
                ds.release(p.slot);
            }
        } else if let Some(p) = e.pt.get_mut(&id) {
            p.keep = false;
        }
    }
    // (PHRENEW) the template renewals of this frame
    e.ph.rn.now.retain(|x| !kill.contains_key(&x.0));
    e.build_refs();
}

/// (SEMDELAY, SEMLOG) the lines of a record applied at frame `fid` (format at the head of the file): `kept`, the kept
/// observations of its camera of map frame `f0` of the points still alive, with the pixel of `f0`, the state of `fid`
fn sem_log_delayed(e: &Brk, fid: i32, f0: i32, r: usize, kept: &[Rem], kill: &BTreeMap<i32, usize>, far: &BTreeSet<i32>) {
    use std::fmt::Write as _;
    let s = e.ph.sem.as_ref().unwrap();
    let mut out = String::new();
    for o in kept {
        if e.dead.contains(&o.id) {
            continue;
        }
        let p = e.pt.get(&o.id);
        let kind = if e.mr.is_pt(o.id) {
            2
        } else if o.id >= e.ph.id0 {
            0
        } else {
            1
        };
        let q = if kind == 0 { e.ph.pp.get(&o.id) } else { None };
        let fate = if far.contains(&o.id) {
            2
        } else {
            match kill.get(&o.id) {
                Some(&INSIDE) => 3,
                Some(_) => 1,
                None => 0,
            }
        };
        let _ = writeln!(
            out,
            "{} {} {} {:.3} {:.3} {} {} {:.6e} {} {} {} {} NaN NaN {} {}",
            fid,
            o.id,
            o.cam,
            o.x,
            o.y,
            s.class_at(r, o.x, o.y),
            p.is_some() as i32,
            p.map_or(0.0, |p| f64::from(p.f[2])),
            p.map_or(0, |p| p.a.nrows()),
            fid - sem_born(e, fid, o.id),
            kind,
            q.map_or(-1, |q| q.stereo as i32),
            fate,
            f0
        );
    }
    if let Some(l) = s.log.as_ref() {
        use std::io::Write;
        if let Ok(mut f) = l.lock() {
            let _ = f.write_all(out.as_bytes());
        }
    }
}

/// (SEMDELAY) the records `rec` (by camera) of map frame `fid` in file order, the k-th applied at fid + (k + 1) n:
/// (record, camera, frame at which it is applied, applied = false)
fn schedule(fid: i32, n: i32, rec: &[Option<usize>]) -> Vec<(usize, usize, i32, bool)> {
    let mut rs: Vec<(usize, usize)> = rec.iter().enumerate().filter_map(|(c, r)| r.map(|r| (r, c))).collect();
    rs.sort_unstable();
    rs.iter().enumerate().map(|(k, &(r, c))| (r, c, fid + (k as i32 + 1) * n, false)).collect()
}

/// (SEMDELAY; sem_frame) at a map frame, the observations its records will judge are kept; the records due at frame
/// `fid` are applied (`apply_ready`)
fn sem_delayed(e: &mut Brk, fid: i32, t: f64, obs: &mut Vec<Ob>) {
    let s = e.ph.sem.as_ref().unwrap();
    let rec: Vec<Option<usize>> = (0..2).map(|c| if c < s.ncam { s.find(t, c) } else { None }).collect();
    if rec.iter().any(|r| r.is_some()) && !s.acts(fid) {
        // (SEMSTART) a map frame skipped: nothing kept, its records never applied
        let nrec = rec.iter().filter(|r| r.is_some()).count();
        e.ph.sem.as_mut().unwrap().skip_start(nrec);
    } else if rec.iter().any(|r| r.is_some()) {
        let recs = schedule(fid, s.delay.n, &rec);
        let id0 = e.ph.id0;
        let kept: Vec<Rem> = judged_obs(e, &rec, obs)
            .into_iter()
            .map(|(id, c, _, x, y)| Rem { id, cam: c as u8, x, y, new: id >= id0 && e.ph.pp.get(&id).map_or(false, |q| q.born == fid) })
            .collect();
        let s = e.ph.sem.as_mut().unwrap();
        s.n_frames += 1;
        s.delay.n_kept_obs += kept.len() as i64;
        s.delay.pend.push_back(Pend { f: fid, recs, obs: kept });
        s.delay.max_pend = s.delay.max_pend.max(s.delay.pend.len());
    }
    apply_ready(e, fid, obs, false);
}

/// (SEMDELAY, SEMLIVE) the records of the pending map frames that are ready at frame `fid` are applied: received, not
/// applied, and due (`any_time`: as soon as received, the asynchronous SEMLIVE): the kept observations of their camera
/// judged as `sem_frame` judges a frame's, with the points' state at `fid`, and the points to drop dropped now
fn apply_ready(e: &mut Brk, fid: i32, obs: &mut Vec<Ob>, any_time: bool) {
    let ready = |x: &(usize, usize, i32, bool)| !x.3 && x.0 != NOT_YET && (any_time || x.2 <= fid);
    let s = e.ph.sem.as_mut().unwrap();
    if !s.delay.pend.iter().any(|p| p.recs.iter().any(ready)) {
        return;
    }
    let mut pend = std::mem::take(&mut s.delay.pend);
    let id0 = e.ph.id0;
    for p in pend.iter_mut() {
        for k in 0..p.recs.len() {
            if !ready(&p.recs[k]) {
                continue;
            }
            let (r, c, _, _) = p.recs[k];
            p.recs[k].3 = true;
            // the kept observations of this camera of points that can still be dropped: not dead, and held by the
            // estimator or the front end, or a corner track with observations to come
            let mut dead: BTreeSet<i32> = BTreeSet::new();
            let mut gone: BTreeSet<i32> = BTreeSet::new();
            let mut items: Vec<(i32, usize, f64, f64)> = Vec::new();
            let mut kept: Vec<Rem> = Vec::new();
            for o in p.obs.iter().filter(|o| o.cam as usize == c) {
                if e.dead.contains(&o.id) {
                    dead.insert(o.id);
                } else if !(e.pt.contains_key(&o.id) || e.ph.pp.contains_key(&o.id) || (o.id < id0 && (o.id as usize) < e.last_fr.len() && e.last_fr[o.id as usize] >= fid)) {
                    gone.insert(o.id);
                } else {
                    items.push((o.id, r, o.x, o.y));
                    kept.push(*o);
                }
            }
            let (kill, far, nsky) = judge(e, fid, &items);
            if e.ph.sem.as_ref().unwrap().log.is_some() {
                sem_log_delayed(e, fid, p.f, r, &kept, &kill, &far);
            }
            count(e, &kill, &nsky);
            let s = e.ph.sem.as_mut().unwrap();
            s.delay.n_applied += 1;
            s.delay.n_dead += dead.len() as i64;
            s.delay.n_gone += gone.len() as i64;
            s.delay.n_drop += kill.len() as i64;
            s.delay.n_drop_new += kept.iter().filter(|o| o.new && kill.contains_key(&o.id)).map(|o| o.id).collect::<BTreeSet<i32>>().len() as i64;
            if !kill.is_empty() {
                drop_now(e, fid, &kill, obs);
            }
        }
    }
    // (a map frame leaves once all its records are applied)
    pend.retain(|p| p.recs.iter().any(|x| !x.3));
    e.ph.sem.as_mut().unwrap().delay.pend = pend;
}

/// (SEMLIVE; setup) the child started and its header awaited (blocking); the grid, the source, SEMSAVE; the start line.
/// On an error return the source is dropped: the child's stdin is closed and the child waited for.
fn live_setup(s: &mut Sem, cmd: &str) -> Result<(), String> {
    let every = match crate::config::env_str("SEMEVERY").filter(|v| !v.is_empty()) {
        Some(v) => v.trim().parse::<i32>().ok().filter(|n| *n >= 1).ok_or_else(|| format!("SEMEVERY: '{}' is not an integer >= 1", v))?,
        None => 20,
    };
    // (SEMSAVE: created before the child is started, so that a path that cannot be written stops the run at once)
    let mut save = match crate::config::env_str("SEMSAVE").filter(|v| !v.is_empty()) {
        Some(p) => {
            let f = std::fs::File::create(&p).map_err(|e| format!("SEMSAVE: cannot write {}: {}", p, e))?;
            Some((p, std::io::BufWriter::new(f)))
        }
        None => None,
    };
    let t0 = std::time::Instant::now();
    let live = Live::start(cmd).map_err(|e| format!("SEMLIVE: {}", e))?;
    let (cell, w, h, ncam) = match live.recv() {
        Ok(Msg::Hdr(c, w, h, n)) => (c, w, h, n),
        Ok(Msg::End(why)) => return Err(format!("SEMLIVE: '{}': {}", cmd, why)),
        Ok(Msg::Rec(_)) => return Err(format!("SEMLIVE: '{}': a record before the header", cmd)),
        Err(_) => return Err(format!("SEMLIVE: '{}': the worker ended before the header", cmd)),
    };
    let t_hdr = t0.elapsed().as_secs_f64();
    (s.cell, s.w, s.h, s.ncam) = (cell, w, h, ncam);
    if let Some((p, f)) = save.as_mut() {
        use std::io::Write;
        f.write_all(format!("SEMMASK1 {} {} {} {}\n", cell, w, h, ncam).as_bytes()).map_err(|e| format!("SEMSAVE: cannot write {}: {}", p, e))?;
    }
    let det = s.delay.n > 0;
    eprintln!(
        "SEMLIVE: '{}': ready after {} s, maps of {} x {} cells of {} px ({} cameras); map frames every {} frames (SEMEVERY), the images of cameras 0, 1 submitted; {}; the points observed in a cell of the classes {} are dropped (rows or not); no candidate refused{}",
        cmd,
        crate::fmt::g6(t_hdr),
        w,
        h,
        cell,
        ncam,
        every,
        if det {
            format!("deterministic: the record of the k-th camera of map frame F applied at F + (k + 1) {} (waited for if late; no map frame skipped)", s.delay.n)
        } else {
            "asynchronous: the records applied when they arrive, a map frame skipped while the previous map is being computed (not reproducible run to run)".to_string()
        },
        s.kill_names(),
        save.as_ref().map_or(String::new(), |(p, _)| format!("; the records saved to {} (SEMSAVE)", p))
    );
    s.live = Some(Box::new(Src {
        live,
        every,
        det,
        alive: true,
        fly: std::collections::VecDeque::new(),
        save,
        t_hdr,
        n_sub: 0,
        n_skip: 0,
        n_noimg: 0,
        n_img_fe: 0,
        n_img_rd: 0,
        n_recv: 0,
        n_recv_end: 0,
        lat_ms: 0.0,
        lat_ms_max: 0.0,
        lat_fr: 0,
        lat_fr_max: 0,
        n_wait: 0,
        t_wait: 0.0,
        died: None,
        n_lost: 0,
    }));
    Ok(())
}

/// (SEMLIVE) the child stops serving at frame `fid` (i32::MAX: after the last frame): one message; the pending map
/// frames are forgotten, nothing more is submitted
fn live_dead(s: &mut Sem, fid: i32, why: String) {
    let lost = s.delay.pend.len() as i64;
    let src = s.live.as_mut().unwrap();
    if !src.alive {
        return;
    }
    src.alive = false;
    src.fly.clear();
    if fid == i32::MAX {
        eprintln!("SEMLIVE: the label-map process stopped serving after the last frame: {}", why);
    } else {
        src.n_lost = lost;
        eprintln!("SEMLIVE: the label-map process stopped serving at frame {}: {}; the label-map rule stops acting ({} map frames pending forgotten), the run goes on", fid, why, lost);
    }
    src.died = Some((fid, why));
    if fid != i32::MAX {
        s.delay.pend.clear();
    }
}

/// (SEMLIVE) a message of the worker taken in at frame `fid` (i32::MAX: after the last frame; such a record is saved
/// and counted only). None: the worker's channel closed.
fn live_take(s: &mut Sem, m: Option<Msg>, fid: i32) {
    let r: Rec = match m {
        Some(Msg::Rec(r)) => r,
        Some(Msg::End(why)) => return live_dead(s, fid, why),
        Some(Msg::Hdr(..)) => return live_dead(s, fid, "a second header line".to_string()),
        None => return live_dead(s, fid, "the worker thread ended".to_string()),
    };
    let src = s.live.as_mut().unwrap();
    // (the worker has checked the record's time and camera against its request; the requests are answered in order)
    let (f0, c0, _, ts) = match src.fly.pop_front() {
        Some(x) => x,
        None => return live_dead(s, fid, "a record without a request".to_string()),
    };
    src.n_recv += 1;
    if let Some((p, f)) = src.save.as_mut() {
        use std::io::Write;
        if let Err(e) = f.write_all(&super::sem_live::encode_rec(&r)) {
            eprintln!("SEMSAVE: cannot write {}: {} (no more records saved)", p, e);
            src.save = None;
        }
    }
    if fid == i32::MAX {
        src.n_recv_end += 1;
        return;
    }
    let ms = ts.elapsed().as_secs_f64() * 1e3;
    src.lat_ms += ms;
    src.lat_ms_max = src.lat_ms_max.max(ms);
    src.lat_fr += i64::from(fid - f0);
    src.lat_fr_max = src.lat_fr_max.max(fid - f0);
    let in_px = s.sky.in_px;
    s.t.push(r.t_ns as i64);
    s.cam.push(r.cam);
    s.lab.push(r.lab);
    if s.sky.in_on {
        s.split_sky_last(in_px);
    }
    let k = s.t.len() - 1;
    if let Some(p) = s.delay.pend.iter_mut().find(|p| p.f == f0) {
        if let Some(x) = p.recs.iter_mut().find(|x| x.1 == c0 as usize && x.0 == NOT_YET) {
            x.0 = k;
        }
    }
}

/// (SEMLIVE) the messages that have arrived, taken in at frame `fid`
fn live_poll(s: &mut Sem, fid: i32) {
    loop {
        let m = match s.live.as_ref().unwrap().live.try_recv() {
            Ok(m) => Some(m),
            Err(std::sync::mpsc::TryRecvError::Empty) => return,
            Err(std::sync::mpsc::TryRecvError::Disconnected) => None,
        };
        let end = m.is_none();
        live_take(s, m, fid);
        if end {
            return;
        }
    }
}

/// (SEMLIVE, deterministic) at frame `fid` the messages are taken in, blocking, until `done` or the child is gone (a
/// wait, counted with its time)
fn live_wait(s: &mut Sem, fid: i32, done: impl Fn(&Sem) -> bool) {
    let go = |s: &Sem| {
        let src = s.live.as_ref().unwrap();
        src.alive && !src.fly.is_empty() && !done(s)
    };
    if !go(s) {
        return;
    }
    let t0 = std::time::Instant::now();
    while go(s) {
        let m = s.live.as_ref().unwrap().live.recv().ok();
        live_take(s, m, fid);
    }
    let src = s.live.as_mut().unwrap();
    src.n_wait += 1;
    src.t_wait += t0.elapsed().as_secs_f64();
}

/// (SEMLIVE) the 8-bit images of cameras 0 .. ncam of frame `fid` (width, height, pixels, from the front end): the
/// front end's images when it ran on this frame (its level-0 intensities turned back into the 8-bit values of the
/// source: `img::load_cam` makes 257 v / 256, or with PHGAMMA sqrt(257 v)), else read from the image source (16-bit
/// files: the nearest 8-bit value); None when a camera has no image
fn live_images(ph: &Photo, fid: i32, ncam: usize) -> Option<Vec<(u16, u16, Vec<u8>, bool)>> {
    let to8 = |v16: f64| (v16 / 257.0).round().clamp(0.0, 255.0) as u8;
    let mut v = Vec::with_capacity(ncam);
    for c in 0..ncam {
        let (w, h, px, fe) = if ph.have && ph.cur_fid[c] == fid && !ph.cur[c].is_empty() {
            let im = &ph.cur[c][0];
            let px: Vec<u8> = if ph.o.gamma { im.d.iter().map(|&d| to8(f64::from(d) * f64::from(d))).collect() } else { im.d.iter().map(|&d| to8(f64::from(d) * 256.0)).collect() };
            (im.w, im.h, px, true)
        } else {
            let file = ph.file.get(usize::try_from(fid).ok()?).filter(|f| !f.is_empty())?;
            let (w, h, fmt, b) = super::img::read_raw_cam(&ph.dir, c, file)?;
            let px: Vec<u8> = match fmt {
                1 => b,
                2 => b.chunks_exact(2).map(|q| to8(f64::from(u16::from_ne_bytes([q[0], q[1]])))).collect(),
                3 => b.chunks_exact(2).map(|q| to8(f64::from(u16::from_be_bytes([q[0], q[1]])))).collect(),
                _ => return None,
            };
            (w, h, px, false)
        };
        if w > usize::from(u16::MAX) || h > usize::from(u16::MAX) || px.len() != w * h {
            return None;
        }
        v.push((w as u16, h as u16, px, fe));
    }
    Some(v)
}

/// (SEMLIVE) at map frame `fid`: the observations its records will judge kept (as `sem_delayed` keeps them), the
/// images submitted
fn live_submit(e: &mut Brk, fid: i32, t: f64, obs: &[Ob]) {
    let s = e.ph.sem.as_ref().unwrap();
    if !s.live.as_ref().unwrap().alive {
        return;
    }
    let ncam = s.ncam.min(2);
    let (det, n) = (s.live.as_ref().unwrap().det, s.delay.n);
    let imgs = match live_images(&e.ph, fid, ncam) {
        Some(v) => v,
        None => {
            e.ph.sem.as_mut().unwrap().live.as_mut().unwrap().n_noimg += 1;
            return;
        }
    };
    let rec: Vec<Option<usize>> = (0..2).map(|c| if c < ncam { Some(NOT_YET) } else { None }).collect();
    let id0 = e.ph.id0;
    let kept: Vec<Rem> = judged_obs(e, &rec, obs)
        .into_iter()
        .map(|(id, c, _, x, y)| Rem { id, cam: c as u8, x, y, new: id >= id0 && e.ph.pp.get(&id).map_or(false, |q| q.born == fid) })
        .collect();
    let recs: Vec<(usize, usize, i32, bool)> = (0..ncam).map(|k| (NOT_YET, k, if det { fid + (k as i32 + 1) * n } else { fid }, false)).collect();
    // (the time as `find` rounds it)
    let tn = (t * 1e9).round() as u64;
    let s = e.ph.sem.as_mut().unwrap();
    s.n_frames += 1;
    s.delay.n_kept_obs += kept.len() as i64;
    s.delay.pend.push_back(Pend { f: fid, recs, obs: kept });
    s.delay.max_pend = s.delay.max_pend.max(s.delay.pend.len());
    let src = s.live.as_mut().unwrap();
    src.n_sub += 1;
    for (c, (w, h, px, fe)) in imgs.into_iter().enumerate() {
        if fe {
            src.n_img_fe += 1;
        } else {
            src.n_img_rd += 1;
        }
        src.fly.push_back((fid, c as u8, tn, std::time::Instant::now()));
        // (a worker that is gone has sent its last message; it is taken in at the next poll)
        let _ = src.live.send(Req { t_ns: tn, cam: c as u8, w, h, px });
    }
}

/// (SEMLIVE; sem_frame) the records that have arrived taken in; at a map frame the images submitted (or the frame
/// skipped, asynchronous, or the previous map waited for, deterministic); (deterministic) the records due at `fid`
/// waited for; the ready records applied
fn sem_live(e: &mut Brk, fid: i32, t: f64, obs: &mut Vec<Ob>) {
    let s = e.ph.sem.as_mut().unwrap();
    live_poll(s, fid);
    let (every, det, alive, busy) = {
        let x = s.live.as_ref().unwrap();
        (x.every, x.det, x.alive, !x.fly.is_empty())
    };
    let mut plan = super::sem_live::decide(fid, every, busy, det, alive);
    if plan != Plan::None && !s.acts(fid) {
        // (SEMSTART) a map frame skipped: no images submitted, nothing kept (the same decision as from a file)
        let nrec = s.ncam.min(2);
        s.skip_start(nrec);
        plan = Plan::None;
    }
    match plan {
        Plan::None => {}
        Plan::Skip => s.live.as_mut().unwrap().n_skip += 1,
        Plan::Submit => live_submit(e, fid, t, obs),
        Plan::WaitSubmit => {
            live_wait(s, fid, |s| s.live.as_ref().unwrap().fly.is_empty());
            live_submit(e, fid, t, obs);
        }
    }
    if det {
        let s = e.ph.sem.as_mut().unwrap();
        live_wait(s, fid, |s| !s.delay.pend.iter().any(|p| p.recs.iter().any(|x| !x.3 && x.2 <= fid && x.0 == NOT_YET)));
    }
    apply_ready(e, fid, obs, !det);
}

/// (photo_done; SEMLIVE) the end of the run: the child's stdin closed and the child waited for (the requests in
/// flight are answered first), the records still on their way taken in (saved and counted, not applied); SEMSAVE
/// flushed
pub(super) fn finish(ph: &mut Photo) {
    let s = match ph.sem.as_mut() {
        Some(s) if s.live.is_some() => s,
        _ => return,
    };
    s.live.as_mut().unwrap().live.finish();
    while let Ok(m) = s.live.as_ref().unwrap().live.try_recv() {
        live_take(s, Some(m), i32::MAX);
    }
    if let Some((p, f)) = s.live.as_mut().unwrap().save.as_mut() {
        use std::io::Write;
        if let Err(e) = f.flush() {
            eprintln!("SEMSAVE: cannot write {}: {}", p, e);
        }
    }
}

/// HOOK (add_frame, after the front end's observations of the new frame `fid` at time `t`, before it joins the
/// window and before its solve): the points with an observation in `obs` in a killed cell of a matching record are
/// dropped (see the head of the file). `obs` loses their observations. `x`: the new frame's (predicted) state, for SEMLOG.
pub fn sem_frame(e: &mut Brk, fid: i32, t: f64, x: &Nav, obs: &mut Vec<Ob>) {
    let s = match e.ph.sem.as_ref() {
        Some(s) => s,
        None => return,
    };
    if s.live.is_some() {
        sem_live(e, fid, t, obs);
        return;
    }
    if s.delay.n > 0 {
        sem_delayed(e, fid, t, obs);
        return;
    }
    let rec: Vec<Option<usize>> = (0..2).map(|c| if c < s.ncam { s.find(t, c) } else { None }).collect();
    if rec.iter().all(|r| r.is_none()) {
        return;
    }
    if !s.acts(fid) {
        // (SEMSTART) a map frame skipped (its candidates were not refused either, track.rs)
        let nrec = rec.iter().filter(|r| r.is_some()).count();
        e.ph.sem.as_mut().unwrap().skip_start(nrec);
        return;
    }
    let items: Vec<(i32, usize, f64, f64)> = judged_obs(e, &rec, obs).into_iter().map(|(id, _, r, x, y)| (id, r, x, y)).collect();
    let (kill, far, nsky) = judge(e, fid, &items);
    // (SEMLOG) the observations of this frame, before any point is dropped
    if s.log.is_some() {
        sem_log(e, fid, x, &rec, obs, &kill, &far);
    }
    e.ph.sem.as_mut().unwrap().n_frames += 1;
    count(e, &kill, &nsky);
    if kill.is_empty() {
        return;
    }
    drop_now(e, fid, &kill, obs);
}

/// (photo_done) the switch's line
pub(super) fn report(ph: &Photo) {
    if let Some(s) = ph.sem.as_ref() {
        let per = |v: &[i64; NCLS]| (0..NCLS).filter(|&k| s.kill[k]).map(|k| format!("{} {}", NAMES[k], v[k])).collect::<Vec<_>>().join(", ");
        eprintln!(
            "SEMMASK: records read {}, frames matched {}; points dropped with rows {} ({}), without rows {} ({}); candidates refused {}",
            s.t.len(),
            s.n_frames,
            s.drop_rows.iter().sum::<i64>(),
            per(&s.drop_rows),
            s.drop_norows.iter().sum::<i64>(),
            per(&s.drop_norows),
            s.cand_refused
        );
        if s.sky.on {
            eprintln!(
                "SEMMASK: (SEMSKYRHO {}, SEMSKYAGE {}) sky points judged {}: dropped as far {}, kept because near (|rho| above the limit) {}, kept because too young {}, kept because unknown to the estimator {}",
                crate::fmt::g6(s.sky.rho),
                s.sky.age,
                s.sky.n_judged,
                s.sky.n_far,
                s.sky.n_near,
                s.sky.n_young,
                s.sky.n_unknown
            );
        }
        if let Some(src) = s.live.as_ref() {
            let nr = (src.n_recv - src.n_recv_end).max(1) as f64;
            eprintln!(
                "SEMLIVE: map frames every {} frames: submitted {} (images of the front end {}, read from the source {}), skipped while the previous map was being computed {}, without images {}; records received {} (after the last frame {}); latency of a record (submit to arrival, wall clock) mean {} ms, largest {} ms; in frames mean {}, largest {}; {}; {}; child {}",
                src.every,
                src.n_sub,
                src.n_img_fe,
                src.n_img_rd,
                src.n_skip,
                src.n_noimg,
                src.n_recv,
                src.n_recv_end,
                crate::fmt::g6(src.lat_ms / nr),
                crate::fmt::g6(src.lat_ms_max),
                crate::fmt::g6(src.lat_fr as f64 / nr),
                src.lat_fr_max,
                if src.det { format!("deterministic (SEMDELAY {}): waits {}, time waited {} s", s.delay.n, src.n_wait, crate::fmt::g6(src.t_wait)) } else { "asynchronous".to_string() },
                match src.died.as_ref() {
                    None => "served to the end".to_string(),
                    Some((f, w)) if *f == i32::MAX => format!("stopped serving after the last frame ({})", w),
                    Some((f, w)) => format!("stopped serving at frame {} ({} map frames forgotten): {}", f, src.n_lost, w),
                },
                if src.live.status.is_empty() { "not waited for yet" } else { src.live.status.as_str() }
            );
        }
        if s.delay.n > 0 || s.live.is_some() {
            let left: usize = s.delay.pend.iter().map(|p| p.recs.iter().filter(|x| !x.3).count()).sum();
            eprintln!(
                "SEMMASK: ({}) records applied {}, due after the end (never applied) {}; observations kept {}; points dropped when a record was applied {} (of them made at its map frame {}); kept points already dead {}, gone {}; most map frames pending at once {}; no candidate refused",
                if s.delay.n > 0 { format!("SEMDELAY {}", s.delay.n) } else { "SEMLIVE, asynchronous".to_string() },
                s.delay.n_applied,
                left,
                s.delay.n_kept_obs,
                s.delay.n_drop,
                s.delay.n_drop_new,
                s.delay.n_dead,
                s.delay.n_gone,
                s.delay.max_pend
            );
        }
        if s.start.n >= 0 {
            eprintln!(
                "SEMMASK: (SEMSTART {}) the filter started at frame {}; map frames skipped {} (records {}{}; not among the frames matched)",
                s.start.n,
                if s.start.s >= 0 { s.start.s.to_string() } else { "(never)".to_string() },
                s.start.n_skip,
                s.start.n_skip_rec,
                if s.live.is_some() { " not requested" } else { "" }
            );
        }
        if s.sky.in_on {
            eprintln!(
                "SEMMASK: (SEMSKYIN {} px) sky cells inside {} of {} ({} %); points dropped as inside sky {} (with rows {}, without rows {}); edge sky points judged {}: far {}, near {}, young {}, unknown {}; candidates refused in inside sky cells {}",
                crate::fmt::g6(s.sky.in_px),
                s.sky.n_cells_in,
                s.sky.n_cells,
                crate::fmt::g6(100.0 * s.sky.n_cells_in as f64 / s.sky.n_cells.max(1) as f64),
                s.sky.n_in_rows + s.sky.n_in_norows,
                s.sky.n_in_rows,
                s.sky.n_in_norows,
                s.sky.n_judged,
                s.sky.n_far,
                s.sky.n_near,
                s.sky.n_young,
                s.sky.n_unknown,
                s.sky.cand_in
            );
        }
        if let Some(l) = s.log.as_ref() {
            use std::io::Write;
            if let Ok(mut f) = l.lock() {
                let _ = f.flush();
            }
        }
        if s.short.on {
            if let Some(l) = s.short.log.as_ref() {
                use std::io::Write;
                if let Ok(mut f) = l.lock() {
                    let _ = f.flush();
                }
            }
            // (the cut tracks whose observations are still in the window count with what they gave so far)
            let mut sh = s.short.clone();
            let open: Vec<Trk> = sh.trk.values().filter(|k| k.cut >= 0).cloned().collect();
            for k in &open {
                short_fin(&mut sh, k);
            }
            let mean = |a: i64, b: i64| crate::fmt::g6(a as f64 / b.max(1) as f64);
            let h = if sh.fin_hist.is_empty() { vec![0i64; 64] } else { sh.fin_hist.clone() };
            let hb = |a: usize, b: usize| if a > 63 { 0 } else { h[a..=b.min(63)].iter().sum::<i64>() };
            let a = sh.age as usize;
            eprintln!(
                "SEMSHORT: classes {}, tracks cut at {} frames: labels given {}, removed at map frames {}, labelled points ended before their cut {} (of them lost and not made dormant {}); tracks cut {} (photometric {}, corner tracks {}; with a keyrig state {}); successors started {} (not corner-like {}), not started {}; per cut track ({}, {} still in the window at the end): frames spanned {}, observations in the solve {} in {} frames (successor tracks, {}: {} in {} frames); cut tracks by frames in the solve: 0 {}, 1-{} {}, {}-{} {}, more {}",
                sh.names(),
                sh.age,
                sh.n_lab,
                sh.n_unlab,
                sh.n_ended,
                sh.n_nodorm,
                sh.n_cut[0] + sh.n_cut[1],
                sh.n_cut[0],
                sh.n_cut[1],
                sh.n_cut_hist,
                sh.n_succ,
                sh.n_succ_corn,
                sh.n_succ_fail,
                sh.fin_n[0],
                open.len(),
                mean(sh.fin_frames, sh.fin_n[0]),
                mean(sh.fin_obs[0], sh.fin_n[0]),
                mean(sh.fin_frm[0], sh.fin_n[0]),
                sh.fin_n[1],
                mean(sh.fin_obs[1], sh.fin_n[1]),
                mean(sh.fin_frm[1], sh.fin_n[1]),
                h[0],
                a - 1,
                hb(1, a - 1),
                a,
                a + 20,
                hb(a, a + 20),
                if a + 21 <= 63 { hb(a + 21, 63) } else { 0 }
            );
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    fn file(hdr: &str, recs: &[(u64, u8, Vec<u8>)]) -> Vec<u8> {
        let mut b = hdr.as_bytes().to_vec();
        for (t, c, l) in recs {
            b.extend_from_slice(&t.to_le_bytes());
            b.push(*c);
            b.extend_from_slice(l);
        }
        b
    }

    #[test]
    fn parse_good_bad_truncated() {
        let (w, h) = (4usize, 3usize);
        let l0: Vec<u8> = (0..(w * h) as u8).collect();
        let l1 = vec![1u8; w * h];
        let b = file("SEMMASK1 8 4 3 2\n", &[(1_000_000_000, 0, l0.clone()), (1_000_000_000, 1, l1.clone()), (3_000_000_000, 0, l1.clone())]);
        let s = Sem::parse(&b).unwrap();
        assert_eq!((s.cell, s.w, s.h, s.ncam), (8, 4, 3, 2));
        assert_eq!(s.t, vec![1_000_000_000, 1_000_000_000, 3_000_000_000]);
        assert_eq!(s.cam, vec![0, 1, 0]);
        assert_eq!(s.lab[0], l0);
        assert_eq!(s.lab[2], l1);
        // header only: no records
        assert_eq!(Sem::parse(b"SEMMASK1 8 80 60 2\n").unwrap().t.len(), 0);
        // bad headers
        for hb in ["SEMMASK2 8 4 3 2\n", "SEMMASK1 8 4 3\n", "SEMMASK1 0 4 3 2\n", "SEMMASK1 8 4 3 3\n", "SEMMASK1 8 x 3 2\n", "SEMMASK1 8 4 3 2"] {
            assert!(Sem::parse(hb.as_bytes()).is_err(), "{:?}", hb);
        }
        // truncated record
        let mut t = b.clone();
        t.truncate(b.len() - 1);
        let e = Sem::parse(&t).unwrap_err();
        assert!(e.contains("truncated"), "{}", e);
        // a camera the header does not have; time going back
        assert!(Sem::parse(&file("SEMMASK1 8 4 3 1\n", &[(1, 1, l0.clone())])).is_err());
        assert!(Sem::parse(&file("SEMMASK1 8 4 3 2\n", &[(5, 0, l0.clone()), (4, 1, l0.clone())])).is_err());
    }

    #[test]
    fn cell_lookup_at_the_borders() {
        // 80 x 60 cells of 8 px over a 640 x 480 image; class = 1 on column 0, 2 on column 79, 3 on row 59, 6 + 9 = 15
        // (unknown) at the cell (0, 1)
        let (w, h) = (80usize, 60usize);
        let mut l = vec![0u8; w * h];
        for i in 0..h {
            l[i * w] = 1;
            l[i * w + w - 1] = 2;
        }
        for j in 1..w - 1 {
            l[(h - 1) * w + j] = 3;
        }
        l[1] = 15;
        let mut s = Sem::parse(&file("SEMMASK1 8 80 60 2\n", &[(0, 0, l)])).unwrap();
        assert_eq!(s.class_at(0, 0.0, 0.0), 1);
        assert_eq!(s.class_at(0, 7.999, 100.0), 1);
        assert_eq!(s.class_at(0, 8.0, 100.0), 0);
        assert_eq!(s.class_at(0, -0.4, 100.0), 1);
        assert_eq!(s.class_at(0, 632.0, 100.0), 2);
        assert_eq!(s.class_at(0, 639.9, 100.0), 2);
        assert_eq!(s.class_at(0, 640.3, 100.0), 2);
        assert_eq!(s.class_at(0, 631.99, 100.0), 0);
        assert_eq!(s.class_at(0, 300.0, 479.9), 3);
        assert_eq!(s.class_at(0, 300.0, 472.0), 3);
        assert_eq!(s.class_at(0, 300.0, 471.99), 0);
        assert_eq!(s.class_at(0, 300.0, 481.0), 3);
        // corners: column 0 wins at (0, 479) (its own value); the unknown id is class 0
        assert_eq!(s.class_at(0, 0.0, 479.0), 1);
        assert_eq!(s.class_at(0, 639.0, 479.0), 2);
        assert_eq!(s.class_at(0, 10.0, 3.0), 0);
        s.set_kill("1, 3").unwrap();
        assert_eq!(s.killed_at(0, 1.0, 50.0), Some(1));
        assert_eq!(s.killed_at(0, 639.0, 50.0), None);
        assert_eq!(s.killed_at(0, 300.0, 479.0), Some(3));
        assert_eq!(s.killed_at(0, f64::NAN, 50.0), None);
        // (SEMSKYRHO) candidates in sky cells are not refused, those of other killed classes still are
        assert!(s.refused_at(0, 1.0, 50.0) && s.refused_at(0, 300.0, 479.0) && !s.refused_at(0, 639.0, 50.0));
        s.sky.on = true;
        assert!(!s.refused_at(0, 1.0, 50.0) && s.refused_at(0, 300.0, 479.0));
        s.sky.on = false;
        assert!(s.set_kill("1,7").is_err());
        assert!(s.set_kill("a").is_err());
    }

    #[test]
    fn inside_sky_cells() {
        // 8 x 6 cells of 4 px, all sky but cell (2, 4) (vegetation); within 4 px: the 5 x 5 cells around a cell
        // without its 4 corners (two cells apart along both axes: 4 px and 4 px, 5.66 px)
        let (w, h) = (8usize, 6usize);
        let mut l = vec![1u8; w * h];
        l[2 * w + 4] = 5;
        let mut s = Sem::parse(&file("SEMMASK1 4 8 6 1\n", &[(0, 0, l.clone())])).unwrap();
        s.set_kill("1").unwrap();
        s.sky.on = true;
        s.split_sky(4.0);
        assert_eq!((s.sky.n_cells, s.sky.n_cells_in), (47, 47 - 20));
        let at = |i: usize, j: usize| (j as f64 * 4.0 + 1.0, i as f64 * 4.0 + 1.0);
        let ins = |s: &Sem, i: usize, j: usize| {
            let (x, y) = at(i, j);
            s.inside_at(0, x, y)
        };
        assert!(!ins(&s, 2, 4)); // not sky
        assert!(!ins(&s, 0, 3) && !ins(&s, 4, 5) && !ins(&s, 2, 2) && !ins(&s, 3, 5));
        // two cells apart along both axes (a corner of the 5 x 5), three apart along one
        assert!(ins(&s, 0, 2) && ins(&s, 4, 6) && ins(&s, 0, 6) && ins(&s, 4, 2));
        assert!(ins(&s, 0, 0) && ins(&s, 5, 4) && ins(&s, 2, 7) && ins(&s, 2, 1));
        // the candidates: inside refused (2), edge not (sky judged), other classes as before
        let (x, y) = at(0, 0);
        assert_eq!(s.refusal(0, x, y), 2);
        let (x, y) = at(2, 2);
        assert_eq!(s.refusal(0, x, y), 0);
        assert!(!s.refused_at(0, x, y));
        // px = 0: the 8 neighbours only
        s.split_sky(0.0);
        assert_eq!(s.sky.n_cells_in, 47 - 8);
        // an unknown id is another class
        let mut l2 = vec![1u8; w * h];
        l2[0] = 15;
        let mut s2 = Sem::parse(&file("SEMMASK1 4 8 6 1\n", &[(0, 0, l2)])).unwrap();
        s2.split_sky(0.0);
        assert_eq!(s2.sky.n_cells_in, 47 - 3);
        // the rim of a 640 x 480 image (class 0 beyond 300 px from the centre) is not another class: every sky cell of
        // the disc is inside but those within 10 px of the vegetation cell (40, 80)
        let (w, h) = (160usize, 120usize);
        let mut l3 = vec![0u8; w * h];
        for k in 0..w * h {
            let (x, y) = (((k % w) as f64 + 0.5) * 4.0, ((k / w) as f64 + 0.5) * 4.0);
            if (x - 320.0).hypot(y - 240.0) <= RIM_R {
                l3[k] = 1;
            }
        }
        l3[40 * w + 80] = 5;
        let mut s3 = Sem::parse(&file("SEMMASK1 4 160 120 1\n", &[(0, 0, l3)])).unwrap();
        s3.split_sky(10.0);
        // within 10 px: 3 cells apart along one axis (gap 8 px), (2, 2) apart (5.66 px), not (3, 2) (8.94 px: yes),
        // (3, 3) (11.3 px: no): 7 x 7 - 4 corners - 1
        assert_eq!(s3.sky.n_cells - s3.sky.n_cells_in, 44);
    }

    #[test]
    fn inside_sky_per_record() {
        // (SEMLIVE) each record split when it arrives: the bits and counts of `split_sky` over all records
        let (w, h) = (8usize, 6usize);
        let mut l0 = vec![1u8; w * h];
        l0[2 * w + 4] = 5;
        let mut l1 = vec![0u8; w * h];
        for v in l1.iter_mut().take(20) {
            *v = 1;
        }
        let mut a = Sem::parse(&file("SEMMASK1 4 8 6 2\n", &[(0, 0, l0.clone()), (0, 1, l1.clone())])).unwrap();
        a.split_sky(4.0);
        let mut b = Sem { cell: 4, w, h, ncam: 2, ..Default::default() };
        for (c, l) in [(0u8, l0), (1, l1)] {
            b.t.push(0);
            b.cam.push(c);
            b.lab.push(l);
            b.split_sky_last(4.0);
        }
        assert_eq!(a.inside, b.inside);
        assert_eq!((a.sky.n_cells, a.sky.n_cells_in), (b.sky.n_cells, b.sky.n_cells_in));
        assert!(a.sky.n_cells_in > 0);
    }

    #[test]
    fn delay_schedule() {
        // records of both cameras, camera 0 first in the file; camera 1 first; one camera only
        assert_eq!(schedule(100, 3, &[Some(10), Some(11)]), vec![(10, 0, 103, false), (11, 1, 106, false)]);
        assert_eq!(schedule(100, 14, &[Some(12), Some(11)]), vec![(11, 1, 114, false), (12, 0, 128, false)]);
        assert_eq!(schedule(7, 5, &[None, Some(4)]), vec![(4, 1, 12, false)]);
        assert!(schedule(7, 5, &[None, None]).is_empty());
    }

    #[test]
    fn start_decision() {
        // off: every map frame, started or not
        assert!(start_acts(0, -1, -1) && start_acts(20, 10, -1) && start_acts(0, 0, -1));
        // not started yet: none
        for n in [0, 1, 10] {
            assert!(!start_acts(0, -1, n) && !start_acts(40, -1, n));
        }
        // started at 10: from 10 + n on, never at or before the start frame itself
        assert!(!start_acts(0, 10, 10) && !start_acts(19, 10, 10) && start_acts(20, 10, 10) && start_acts(40, 10, 10));
        assert!(!start_acts(10, 10, 0) && start_acts(11, 10, 0) && start_acts(20, 10, 0));
        assert!(!start_acts(20, 10, 11) && start_acts(21, 10, 11));
        // n = 0 and n = 1 are the same rule
        for f in 0..50 {
            for s in -1..30 {
                assert_eq!(start_acts(f, s, 0), start_acts(f, s, 1), "{} {}", f, s);
            }
        }
        // the state: off by default; the first solved frame is kept
        let mut s = Sem::default();
        assert_eq!((s.start.n, s.start.s), (-1, -1));
        assert!(s.acts(0));
        s.start.n = 10;
        assert!(!s.acts(0) && !s.acts(20));
        s.filter_solved(10);
        s.filter_solved(11);
        assert_eq!(s.start.s, 10);
        assert!(!s.acts(0) && s.acts(20) && s.acts(40));
        s.skip_start(2);
        s.skip_start(1);
        assert_eq!((s.start.n_skip, s.start.n_skip_rec), (2, 3));
    }

    #[test]
    fn short_parse_and_age() {
        let mut s = Short::default();
        assert!(!s.on);
        s.set("1", 10).unwrap();
        assert!(s.on && s.cls[1] && !s.cls[0] && s.age == 10);
        s.set(" 1, 6 ,", 20).unwrap();
        assert!(s.cls[1] && s.cls[6] && !s.cls[2] && s.age == 20);
        assert!(s.set("7", 10).is_err());
        assert!(s.set("x", 10).is_err());
        assert!(s.set(",", 10).is_err());
        assert!(s.set("1", 1).is_err());
        // a track first observed in frame 100 spans 10 frames in frame 109: cut there, not before
        s.set("1", 10).unwrap();
        assert!(!s.due(108, 100));
        assert!(s.due(109, 100));
        assert!(s.due(130, 100));
        s.set("1", 2).unwrap();
        assert!(!s.due(100, 100) && s.due(101, 100));
    }

    #[test]
    fn short_labels() {
        let mut s = Short::default();
        s.set("1", 10).unwrap();
        // 5: sky in camera 0; 6: other in camera 0, sky in camera 1; 7: vegetation only; 8: person only
        let (a, r) = s.label(&[(5, 1), (6, 0), (6, 1), (7, 5), (8, 2)]);
        assert_eq!(a, vec![5, 6]);
        assert!(r.is_empty());
        assert_eq!(s.lab.iter().copied().collect::<Vec<_>>(), vec![5, 6]);
        // again in the sky: no new label; 6 now only in other cells: loses it; 9 not observed: keeps none; 5 not
        // observed at this map frame: keeps its label
        let (a, r) = s.label(&[(6, 0), (6, 4), (7, 1)]);
        assert_eq!(a, vec![7]);
        assert_eq!(r, vec![6]);
        assert_eq!(s.lab.iter().copied().collect::<Vec<_>>(), vec![5, 7]);
        // two classes listed
        let mut s2 = Short::default();
        s2.set("1,6", 10).unwrap();
        let (a, _) = s2.label(&[(1, 6), (2, 1), (3, 0)]);
        assert_eq!(a, vec![1, 2]);
    }

    #[test]
    fn short_finished_tracks() {
        let mut s = Short::default();
        s.set("1", 10).unwrap();
        // a successor seen in frames 10 (two cameras), 11, 12; an original seen in none
        short_fin(&mut s, &Trk { born: 10, cut: 19, succ: true, seen: vec![(10, 0), (10, 1), (11, 0), (12, 0)] });
        short_fin(&mut s, &Trk { born: 0, cut: 19, succ: false, seen: Vec::new() });
        assert_eq!(s.fin_n, [2, 1]);
        assert_eq!(s.fin_obs, [4, 4]);
        assert_eq!(s.fin_frm, [3, 3]);
        assert_eq!(s.fin_frames, 10 + 20);
        assert_eq!(s.fin_hist[0], 1);
        assert_eq!(s.fin_hist[3], 1);
    }

    #[test]
    fn time_matching() {
        let n = 4usize;
        let l = vec![0u8; n];
        // frames 10 Hz from 83.670811337 s; records for cam 0 and 1 at frame 0, cam 0 only at frame 20 (+3 ms),
        // cam 1 at frame 40 (-6 ms: no match)
        let t0: u64 = 83_670_811_337;
        let recs = vec![(t0, 0u8, l.clone()), (t0, 1, l.clone()), (t0 + 2_000_000_000 + 3_000_000, 0, l.clone()), (t0 + 4_000_000_000 - 6_000_000, 1, l.clone())];
        let s = Sem::parse(&file("SEMMASK1 8 2 2 2\n", &recs)).unwrap();
        let ft = |k: usize| 83.670811337 + 0.1 * k as f64;
        assert_eq!(s.find(ft(0), 0), Some(0));
        assert_eq!(s.find(ft(0), 1), Some(1));
        assert_eq!(s.find(ft(1), 0), None);
        assert_eq!(s.find(ft(20), 0), Some(2));
        assert_eq!(s.find(ft(20), 1), None);
        assert_eq!(s.find(ft(40), 1), None);
        assert_eq!(s.find(ft(40), 0), None);
        // within 5 ms on both sides, the nearest of two
        assert_eq!(s.find(83.670811337 + 0.0049, 0), Some(0));
        assert_eq!(s.find(83.670811337 - 0.0049, 1), Some(1));
        assert_eq!(s.find(83.670811337 + 0.0051, 0), None);
        let s2 = Sem::parse(&file("SEMMASK1 8 2 2 1\n", &[(1_000_000_000, 0, l.clone()), (1_004_000_000, 0, l.clone())])).unwrap();
        assert_eq!(s2.find(1.003, 0), Some(1));
        assert_eq!(s2.find(1.001, 0), Some(0));
        assert_eq!(s2.find(0.996, 0), Some(0));
    }
}
