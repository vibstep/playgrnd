//! The "bracket" square-root information estimator (port of brk.cpp; see BRACKET.md).
//!
//!   window        [keyframes (at most NKF) | the newest NR frames]. All of them are variables of one bundle
//!                 adjustment, re-solved at every frame.
//!   raw factors   every observation and every inertial factor starts as a raw factor, relinearized at each iteration.
//!   linear block  a square-root information factor on the dense variables [calibration | latents | frames (15 each)]
//!                 plus one small block per point ("SCHUR" points: rows [R_kk | C_k | d_k], coupled to the dense
//!                 variables only, never to each other). It is a factor of the same bundle adjustment: quadratic in
//!                 (current value - linearization point) of the frames and of the points, which stay variables.
//!   linearization an observation becomes rows of the block when a frame that holds it is eliminated: all the
//!                 observations of that point in the frames older than the newest NR (INGALL=1) or only those of the
//!                 leaving frame (INGALL=0). Jacobians at the linearization points of frame and point (FEJ=1), residual
//!                 at the current estimates. What is left of the rows after eliminating the point goes to the dense
//!                 block. An inertial factor becomes rows when one of its frames is eliminated.
//!   keyframes     the oldest is eliminated when there are more than NKF: its scalars are eliminated one by one, or
//!                 (LAT=r) become latents, of which the r that couple most to the points are kept (SEL: the metric).
//!   non-keyframes when one leaves the newest NR: DROPNK=1 dropped with its observations (as fast.cpp); NKIMU=1 its
//!                 observations of mature points are linearized, its two inertial factors too, and it is eliminated
//!                 like a keyframe; default: its pose is eliminated from its visual rows alone and its inertial
//!                 factors are merged into one raw factor.
//!   elimination   of a dense scalar that points depend on (POL): see elim.rs.
//!   calibration   camera extrinsics (CAL = r0 t0 r1 t1) with a factory prior and a random walk; CALFEM<k>: the full
//!                 6x6 prior and walk of camera k from the deformation modes of the glasses frame (cal.rs).
//!
//! The struct is split so that the per-point work can run in parallel: `w` (the window: frames, calibration,
//! switches) is only read there, `pt` (the points) is what changes.
use crate::Real;
use crate::config::Config;
use crate::lift::LiftCache;
use crate::linearize::Solve;
use crate::mat::*;
use crate::nav::Inertial;
use crate::photo::Photo;
use crate::points::*;
use crate::stats::Stats;
use std::collections::{BTreeMap, BTreeSet};

pub struct Brk {
    pub w: Win,
    pub pt: BTreeMap<i32, Pt>,
    /// dense block: rows Rx delta = dx, delta = [calibration | latents | block frames] minus linearization points
    pub rx: M,
    pub dx: V,
    /// last frame in which each id is observed (the photometric front end owns the entries of its points)
    pub last_fr: Vec<i32>,
    pub init_done: bool,
    /// (INITSTEP) the size of the raw window while it shrinks from the start-up window to NR (0: NR)
    pub nr_now: usize,
    /// (within a slide) the lists of raw observations are those `build_refs` would make: a frame was just removed
    /// and they followed
    pub refs_fresh: bool,
    pub last_kf_id: i32,
    pub last_kf_ids: Vec<i32>,
    pub st: Stats,
    pub lc: LiftCache,
    /// (GATEMODE=1) number of times each track was gated; tracks dropped
    pub strikes: BTreeMap<i32, i32>,
    /// (GATETAPER) the strikes of each point as the sum of its amounts (one minus the smallest taper weight of its
    /// rows in a frame)
    pub fstrikes: BTreeMap<i32, Real>,
    /// (STRIKEHEAL, STRIKELEAK) of a point with strikes: the frames in a row in which the newest-frame gate judged and
    /// kept it
    pub heal: BTreeMap<i32, i32>,
    pub dead: BTreeSet<i32>,
    /// (during a solve) Rx' Rx, and the Rx it was made from
    pub hpri: M,
    pub hpri_of: M,
    /// (GPUMIX) the same in double (upper triangle, K x K column-major)
    pub hpri64: Vec<f64>,
    pub hpri64_of: M,
    /// (PHTEPIU) the covariance of the newest frame's 15 states is kept from the system of the first step of every
    /// solve (`pred_cov`, of the frame `pred_cov_id`): 15 more right-hand sides of the factorization the step uses
    pub pred_cov_on: bool,
    pub pred_cov: M,
    pub pred_cov_id: i32,
    pub want_cov: bool,
    /// (want_cov) covariance of the newest frame's 15 states after the solve
    pub cov_new: M,
    /// covariance of the calibration columns after the solve (when asked: `want_cal_cov`)
    pub want_cal_cov: bool,
    pub cal_cov: M,
    /// RESCORR (diagnostic, calx.rs)
    pub rc: crate::calx::ResCorr,
    /// the photometric front end (stub for now: photo/mod.rs)
    pub ph: Photo,
    /// (MR=1) matcher rigs and matcher observations (mr.rs)
    pub mr: crate::mr::Mr,
    /// (KFSHARP) keyframes at sharp frames (kfsharp.rs)
    pub kfs: crate::kfsharp::KfSharp,
    /// (CONS) consider states: the considered calibration columns and the counts of the bracket around a slide
    /// (cons.rs)
    pub cons: crate::cons::Cons,
    /// (RTS) backward smoothing: the record file and the normal equations of the last solve (rts.rs)
    pub rts: crate::rts::Rts,
    /// (VINIT) the initial velocity was estimated
    pub vinit_done: bool,
    /// (VIA) 0: not yet (no solve before it), 1: done or given up at this frame (the first one solved),
    /// 2: earlier;
    /// the next frame count at which it is tried
    pub via_state: u8,
    pub via_next: usize,
    /// (VIAT) this start is the last one the grace time allows (set by main; true without VIAT); the alignment
    /// was refused at the last attempt of a start that is not the last: main starts again from a later frame
    pub via_final: bool,
    pub via_rebase: bool,
    /// (VIARULE) the velocity of the last refused but usable candidate at the frame the next start
    /// begins with, in the body frame (main passes it on as VIACARRY)
    pub via_carry: Option<crate::mat::V3>,
    /// (VIARULE=2) the plausible candidates refused earlier from this first frame: attempt frame, v0
    /// (world), tilt change, scale test (chosen from at the end of the grace time)
    pub via_pool: Vec<(i32, crate::mat::V3, crate::mat::V2, f64)>,
    /// (VIAHAND, start.rs `Hand`) the velocity that the segment lost before this start hands over, when it says
    /// that the device moves faster than a person walks (set by main; None: the start as without VIAHAND)
    pub via_hand: Option<crate::start::Hand>,
    /// (RESTPH, start.rs `rest_hold_on`) 0: off or not a start at rest; 1: the start was at rest and the device has
    /// not moved since (no photometric points); 2: released. `rest_t`: time of the frame the filter started at rest
    pub rest_ph: u8,
    pub rest_t: f64,
    /// (HEALTHLOG, healthlog.rs) the last solved frame's state, the newest frame's prediction and gate statistics (a
    /// diagnostic: nothing of the estimate reads it)
    pub hl: crate::healthlog::Frame,
    /// buffers kept between calls (no state)
    pub scratch: Scratch,
    /// (during a solve) the layout of the active points and the buffers of the linearization
    pub sv: Solve,
    /// (GPURES) the rows of the points on the device (dstore.rs)
    #[cfg(feature = "cuda")]
    pub ds: Option<Box<crate::dstore::DStore>>,
    /// (HOLD, hold.rs) causal holding of the points of "O" rows across gaps
    pub hold: crate::hold::Hold,
    /// (PLACE, place.rs) place rigs: causal ties of "O" rows across a revisit
    pub place: crate::place::Place,
    /// (HOLD, PLACE) `last_fr` of a track of the file is the newest frame it was seen in so far, not its last frame
    /// in the file: a track seen in the newest frame is taken to go on (`lf_lim`)
    pub causal: bool,
    /// (LIVESIFT, livesift.rs) the SIFT tracker runs beside the filter and hands its rows to `add_frame`
    pub live_on: bool,
    /// (GPURES=2) the dense block before the latent rotation (the check of the whitening)
    #[cfg(feature = "cuda")]
    pub rx_before_rot: M,
}

/// Buffers that the estimator reuses from call to call, so that the large ones are not allocated at every frame.
#[derive(Default)]
pub struct Scratch {
    /// small store of `elim_scalars`: per coupled point its rows on the eliminated columns, and T, S
    pub elim_rows: Vec<Real>,
    /// table of `build_refs`: id of a point (minus the smallest) -> its position in the order of the ids
    pub slot: Vec<u32>,
}

impl Brk {
    pub fn new(d: &Data, cfg: Config, g: Inertial) -> Brk {
        Brk {
            w: Win::new(d, cfg, g),
            pt: BTreeMap::new(),
            rx: M::zeros(0, 0),
            dx: V::zeros(0),
            last_fr: Vec::new(),
            init_done: false,
            nr_now: 0,
            refs_fresh: false,
            last_kf_id: -1,
            last_kf_ids: Vec::new(),
            st: Stats::default(),
            lc: LiftCache::default(),
            strikes: BTreeMap::new(),
            fstrikes: BTreeMap::new(),
            heal: BTreeMap::new(),
            dead: BTreeSet::new(),
            hpri: M::zeros(0, 0),
            hpri_of: M::zeros(0, 0),
            hpri64: Vec::new(),
            hpri64_of: M::zeros(0, 0),
            pred_cov_on: false,
            pred_cov: M::zeros(0, 0),
            pred_cov_id: i32::MIN,
            want_cov: false,
            cov_new: M::zeros(0, 0),
            want_cal_cov: false,
            cal_cov: M::zeros(0, 0),
            hold: Default::default(),
            place: Default::default(),
            causal: false,
            live_on: false,
            rc: crate::calx::ResCorr { on: crate::config::env("RESCORR", 0.0) > 0.0, ..Default::default() },
            ph: Photo::default(),
            mr: Default::default(),
            kfs: Default::default(),
            cons: Default::default(),
            rts: Default::default(),
            vinit_done: false,
            via_state: if cfg.via > 0 { 0 } else { 2 },
            via_next: cfg.via + 1,
            via_final: true,
            via_rebase: false,
            via_carry: None,
            via_pool: Vec::new(),
            via_hand: None,
            rest_ph: 0,
            rest_t: 0.0,
            hl: Default::default(),
            scratch: Scratch::default(),
            sv: Solve::default(),
            #[cfg(feature = "cuda")]
            ds: None,
            #[cfg(feature = "cuda")]
            rx_before_rot: M::zeros(0, 0),
        }
    }
    /// (without the cuda feature there is no store on the device)
    #[cfg(not(feature = "cuda"))]
    pub fn ds_on(&self) -> bool {
        false
    }
    #[cfg(not(feature = "cuda"))]
    pub fn ds_act(&self) -> bool {
        false
    }
    /// the number of newest frames whose observations stay raw (NR; more while the start-up window is slid: INITSTEP)
    pub fn nr(&self) -> usize {
        if self.nr_now > 0 {
            self.nr_now
        } else {
            self.w.cfg.nr
        }
    }
    /// the points of the active set (those with raw observations, and the lifted ones with rows), in the order of
    /// their identifiers
    pub fn act_mut(pt: &mut BTreeMap<i32, Pt>) -> Vec<&mut Pt> {
        pt.values_mut().filter(|p| p.act).collect()
    }
    /// the points with these identifiers (increasing), in that order
    pub fn select_mut<'a>(pt: &'a mut BTreeMap<i32, Pt>, ids: &[i32]) -> Vec<&'a mut Pt> {
        debug_assert!(ids.windows(2).all(|x| x[0] < x[1]));
        let mut out = Vec::with_capacity(ids.len());
        let mut k = 0;
        if ids.is_empty() {
            return out;
        }
        for (id, p) in pt.range_mut(ids[0]..=ids[ids.len() - 1]) {
            while k < ids.len() && ids[k] < *id {
                k += 1;
            }
            if k < ids.len() && ids[k] == *id {
                out.push(p);
                k += 1;
            }
        }
        assert_eq!(out.len(), ids.len(), "point not found");
        out
    }
}
