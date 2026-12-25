//! Every switch of the estimator, read once from the environment (same names and defaults as brk.cpp; a value is
//! parsed with `atof`, so anything that is not a number counts as 0). See BRACKET.md for what each one is for.
use crate::Real;
use crate::fmt::atof;

pub fn env(k: &str, dflt: Real) -> Real {
    match std::env::var(k) {
        Ok(v) => atof(&v) as Real,
        Err(_) => dflt,
    }
}
pub fn env_str(k: &str) -> Option<String> {
    std::env::var(k).ok()
}
pub fn env_set(k: &str) -> bool {
    std::env::var_os(k).is_some()
}

#[derive(Clone, Copy, Debug)]
pub struct Config {
    // ---- window
    /// NR (5): the newest frames, whose observations stay raw factors
    pub nr: usize,
    /// NKF (7): keyframes kept (the oldest is eliminated when there are more)
    pub nkf: usize,
    /// NINIT (20): frames before the first slide
    pub ninit: usize,
    /// KFTHR (.7), KFGAP (10): a frame is a keyframe when it shares less than this fraction of the last keyframe's
    /// points, or after this many frames
    pub kf_thr: Real,
    pub kf_gap: i32,
    /// DROPNK=1: a non-keyframe is dropped with its observations (as fast.cpp)
    pub drop_nk: bool,
    /// NKIMU=1: a non-keyframe goes like a keyframe: its observations of mature points and its two inertial factors
    /// are linearized and its 15 scalars eliminated (default: its pose is eliminated from its visual rows alone and
    /// its inertial factors are merged into one raw factor)
    pub nk_imu: bool,
    /// EARLY=1: every observation on a frame older than the newest NR is linearized as soon as its point is mature
    pub early: bool,
    /// NKHOLD (10): (EARLY) a non-keyframe with raw observations left is eliminated this many frames after it left NR
    pub nk_hold: i32,
    /// EAGER=1: a track that has ended is linearized as soon as all its frames are old (classical MSCKF)
    pub eager: bool,
    /// INGALL (1): all the observations of a point in the old frames are linearized together; 0: only those of the
    /// frame that leaves
    pub ing_all: bool,
    /// MATSIG (.2): a point is mature when its inverse distance is known to this fraction of itself (frames fixed)
    pub mat_sig: Real,
    /// MATMARG=1: the maturity test uses the uncertainty of the inverse distance with the frames free
    pub mat_marg: bool,
    // ---- solve
    /// ITERS (8): Gauss-Newton iterations per solve at most
    pub iters: usize,
    /// HUBER (1.5): Huber threshold of the raw observations (whitened units); 0: none
    pub huber: Real,
    /// GATE (0): residual above which an observation is not linearized / is removed after the solve
    pub gate: Real,
    /// GATEMODE (0): 1 = as fast.cpp, only the newest frame is gated and a track gated STRIKES times is dropped
    pub gate_mode: i32,
    /// STRIKES (3)
    pub max_strikes: i32,
    /// GATE2=x (0: off), GATE2AGE=n (20): an observation of a point whose age (the observation's frame id minus the
    /// frame id in which the estimator created the point, `Pt::born`) is at least n is judged by the gate x instead
    /// of GATE (the newest-frame gate of GATEMODE=1 outside the INITGATE seconds, the gate of GATEMODE=0 and the gate
    /// of the linearization, `ingest_ob`)
    pub gate2: Real,
    pub gate2_age: i32,
    /// PHW2GATE=1 (with PHW2=1): the gates judge an observation that carries a direction weight by its residual
    /// without the matrix, w (project(q) - z); the rows, the Huber weight and the solve keep w M (project(q) - z)
    pub w2_gate: bool,
    /// SIG2=f (0: off), SIG2AGE=n (20): an observation of a photometric point (not a corner track of the tracks file,
    /// not a matcher point) whose age when it is made (as GATE2) is at least n has its weight `w` divided by f when it
    /// joins its frame (sigma times f); the observation that creates the point and those of younger points keep theirs
    pub sig2: Real,
    pub sig2_age: i32,
    /// STRIKEYOUNG=n (0: off; GATEMODE=1): a point whose age (as GATE2) is below n frames when the newest-frame gate
    /// gives it a strike is dropped at that strike (`Brk::dead`), whatever STRIKES is
    pub strike_young: i32,
    /// STRIKEHEAL=k (0: off; GATEMODE=1): a point with strikes that the newest-frame gate judged and kept in k
    /// consecutive frames in which it judged it has its strike count set back to 0 (a strike starts the run again;
    /// frames in which it is not judged do not count)
    pub strike_heal: i32,
    /// STRIKELEAK=k (0: off; GATEMODE=1; not with STRIKEHEAL): as STRIKEHEAL, but at k such frames the strike count
    /// goes down by one and the run starts again from 0 (a strike starts the run again)
    pub strike_leak: i32,
    /// SIGSTRIKE=f (0: off; GATEMODE=1): an observation of a photometric point (as SIG2) whose point has at least one
    /// strike when the observation joins its frame has its weight `w` divided by f (with SIG2 both factors apply)
    pub sig_strike: Real,
    /// RHO0 (.1): inverse distance of a new point before its depth is initialized
    pub rho0: Real,
    /// bounds of the inverse distance (not switches)
    pub rho_min: Real,
    pub rho_max: Real,
    /// TOLABS (1e-3), TOLREL (1e-5): the solve stops when the cost decreases by less
    pub tol_abs: Real,
    pub tol_rel: Real,
    /// LAM0 (1e-10): damping floor
    pub lam0: Real,
    /// FEJ (1): Jacobians of the rows at the linearization points of frame and point (0: at the current estimates).
    /// FEJ=2 (lifted points: the hybrid): what does not depend on the gauge (global position and rotation about
    /// gravity) is taken at the current estimates, namely the link map between host and observer, the lifted vector
    /// and the point; the columns on the poses of the frames and the inertial factors are taken at the linearization
    /// points of the frames. For points that are not lifted FEJ=2 is FEJ=1. The parts of a lifted row, one switch
    /// each (default: 1 with FEJ=1, 0 with FEJ=0; with FEJ=2 as said):
    pub fej: bool,
    /// FEJMAP: the link map host -> observer of a lifted row from the linearization points of the two frames
    pub fej_map: bool,
    /// FEJELL: the host state in the lifted vector of a row (the point where the projection is linearized) and in
    /// the part of the host's columns that the lifted vector accounts for (`ell_e`) at its linearization point
    pub fej_ell: bool,
    /// FEJPT: the point of a lifted row at its linearization point (its first estimate, carried through the transports)
    pub fej_pt: bool,
    /// FEJOBS: the columns of a lifted row on the poses of observer and host (Jacobians of the geometric model) at
    /// the linearization points of the two frames
    pub fej_obs: bool,
    /// FEJIMU: the Jacobians of an inertial factor that becomes rows at the linearization points of its two frames
    pub fej_imu: bool,
    /// FEJ=3 (FEJOC=1; lifted points): every Jacobian at the current estimates, then corrected by the smallest
    /// change that makes it vanish along the rotation about gravity taken at the linearization points of the frames
    /// it involves (a rank-one projection per row; the translations need none). Applied to the rows of lifted
    /// points, to the columns of a transport on the two hosts, and to the inertial factors that become rows.
    pub fej_oc: bool,
    /// FEJOCMAX (0.01): (FEJ=3) a projection that would change a Jacobian by more than this fraction of its norm is
    /// not made (the linearization point of a frame is then far from its estimate, the direction projected out is
    /// far from the one the measurement does not see, and the change would not be a small one); 0: no limit
    pub oc_max: Real,
    /// RELIN (0): the linearization point of a frame is moved to its current estimate before new rows are made:
    /// 1 = the frame that leaves, 2 = all the frames of the block
    pub relin: i32,
    // ---- elimination
    /// POL (0): what the points that depend on an eliminated dense scalar get: 0 a copy of its row scaled by
    /// sqrt(1/n) each; 3 weights proportional to the coupling; 4 to its square; 1 full copies (over-confident);
    /// 2 the scalar taken as known given the rest of the dense block
    pub pol: i32,
    /// LAT (0): latent dense variables kept of the eliminated frames
    pub rmax: usize,
    /// SEL (0): metric of the latent selection (0 sigmas of each point, 1 information, 2 displacement of the point)
    pub sel: i32,
    /// SELBASE (.2), SELRHO (1): baseline and inverse-distance scale of SEL=2
    pub sel_base: Real,
    pub sel_rho: Real,
    // ---- points
    /// HOST=1: the origin of a point is the camera of a host frame at its current estimate (forced by LIFT)
    pub host: bool,
    /// REHOST=1 (diagnostic): every point moves to each new keyframe at once
    pub rehost_every: bool,
    /// LIFT: 1 = lifted points from the first time their host leaves, 2 = from their first row
    pub lift: bool,
    pub lift_all: bool,
    /// BODYCHART=1 (diagnostic): the chart of every non-lifted point turns with its host
    pub body_chart: bool,
    /// LHOST=1: a transported point goes to the oldest keyframe left, not the newest
    pub lift_oldest: bool,
    /// LBACK (1): a lifted point no longer observed goes back to the non-lifted form
    pub lift_back: bool,
    /// LROW (1): rows of a lifted point through the inertial link host-observer (0: with the two poses)
    pub lift_row: bool,
    /// LFEJ (default FEJ): where the transport is linearized: 0 at the current estimates; 1 at the linearization
    /// points of the two hosts and of the point; 2 (the hybrid) the map between the lifted vectors and the point at
    /// the current estimates, the columns on the states of the two hosts at their linearization points; 3 (with
    /// FEJ=3) at the current estimates, the columns on the two hosts projected (see FEJOC)
    pub lift_fej: i32,
    /// LOGRHO=1: the rows of a non-lifted point are written on the logarithm of its inverse distance
    pub log_rho: bool,
    pub rho_log_min: Real,
    // ---- checks and diagnostics
    /// CHK=1: self-checks (Jacobians against finite differences, transport map against geometry, ...)
    pub chk: bool,
    /// GAUGE=1: gauge diagnostics (gauge.rs): the derivative of every new row and of the whole stored block along
    /// the global translations and the rotation about gravity, printed at the end ("GAUGE ..."); GAUGE=n > 1: also a
    /// line every n frames ("GAUGEF ...")
    pub gauge: i32,
    /// DBGIT (-1), DBGITN (3): per-iteration log of the solves of these frames
    pub dbg_it: i32,
    pub dbg_it_n: i32,
    /// LIFTDBG (set): log of every host change
    pub lift_dbg: bool,
    /// SCALEDIAG (1): (simulation) false scale information of the new rows
    pub scale_diag: bool,
    /// CALROTRW as brk.cpp stores it in `calWalkSig` (not used further)
    pub cal_walk_sig: Real,
    /// PROB=k (0): a point that has no rows yet takes part in the solve (and can give rows) only once its raw
    /// observations span k frames, or (PROBST, default 1) once two cameras saw it in the same frame
    pub prob: i32,
    pub prob_stereo: bool,
    // ---- approximations for speed (off by default: they change the result)
    /// ELIMMAX=n (0: no limit): at most n frames are eliminated per slide. When the keyframe changes, the frames
    /// that waited behind the old one go with it in the same slide (ten of them, typically: the longest slide by
    /// far); with this they go n per slide, over the following frames, and stay in the window meanwhile.
    pub elim_max: usize,
    /// GATEMIN=n (0): (GATEMODE=1) after the gate has removed observations of the newest frame the solve is repeated
    /// only if it removed more than n of them (default: whenever it removed any, which is at almost every frame; the
    /// observations removed are gone either way, and the next frame's solve starts from there)
    pub gate_min: usize,
    /// GATEAUX=1 (0): (GATEMODE=1) a row of an auxiliary camera (camera 2 and up) that fails the newest-frame gate is
    /// removed alone, without a strike, when another row of its point passed in that frame and no row of a primary
    /// camera failed; else (and by default) the point loses all its rows of the frame and takes a strike
    pub gate_aux: bool,
    /// GATEAUX=2: as GATEAUX=1, and the point of a row removed alone takes the strike (its other rows of the frame
    /// stay)
    pub gate_aux_strike: bool,
    /// GATEAUXTE=ms (0: off; with GATEAUX): GATEAUX only for a row from an image of its camera exposed longer than
    /// that; a failed row from an image exposed at or under it is gated as without GATEAUX (its point loses all its
    /// rows of the frame and takes a strike). An image whose exposure is not known counts as exposed longer.
    /// Held in s (`gate_aux_alone`).
    pub gate_aux_te: f64,
    /// GATETAPER=d (0: off; GATEMODE=1 with GATE and HUBER, GATE (1 - d) at or above HUBER): the gate as a weight
    /// that falls smoothly from 1 to 0 over the residuals from GATE (1 - d) to GATE (1 + d), in place of the cut at
    /// GATE (`tap_at`). The weight multiplies a raw row (after the Huber weight) at every linearization, from the
    /// residual at the linearization point, for the frames the newest-frame gate has judged, and at its ingestion.
    /// The newest-frame gate then removes a row alone, where its weight is zero (the point's other rows stay); a
    /// point's strikes grow by one minus the smallest weight of its rows in the frame and its rows fade over its last
    /// strike (`strike_w`); the solve of the frame is always repeated once (with the hard gate: when the gate removed
    /// something). Not with GATE2, STRIKEYOUNG, STRIKEHEAL, STRIKELEAK, SIGSTRIKE, INITGATE.
    pub gate_taper: Real,
    /// INITSTEP=s (0: off): the first slide comes after NINIT frames, with every frame older than the newest NR
    /// leaving the raw window at once (15 frames: by far the longest slide of a run). With this the raw window
    /// shrinks from NINIT to NR by s frames per slide: s + 1 frames leave it per slide until it has caught up.
    pub init_step: usize,
    // ---- how the work is done (same estimator: for comparison and timing)
    /// ELIMSEQ=1: dense scalars are eliminated one by one, a pass over the points each (default: `elim_scalars`,
    /// one pass for all the scalars of a frame)
    pub elim_seq: bool,
    /// ROWCHUNKS=0 (diagnostic): the rows that join the dense block are stacked under it as they are, in one
    /// factorization (default: chunks of rows are first reduced to triangles, in parallel)
    pub rows_chunks: bool,
    /// ELIMSTEPS=1: `elim_scalars` makes one pass over the points per scalar (default: it first tries all the
    /// scalars in one pass, see elim.rs)
    pub elim_steps: bool,
    /// ELIMCHK=1: every elimination is done both ways from the same state and the results are compared (the Gram
    /// matrices of the dense block and of every point's rows, which do not depend on the signs of the rows); the
    /// largest relative differences are printed with the stage times (PROF=1). The run goes on with the sequential one
    /// (ELIMCHK=2: with the other).
    pub elim_chk: i32,
    // ---- the start (all off by default: start.rs)
    /// STDIAG=n (diagnostic): one line per frame for the first n frames ("STD ...": the window, the points, the parts
    /// of the cost, the first frame against its prior)
    pub st_diag: i32,
    /// INITIT=n, INITITS=s (3): n Gauss-Newton iterations per solve at most during the first s seconds (0: ITERS)
    pub init_it: usize,
    pub init_its: Real,
    /// INITGATE=x (0: off): (GATEMODE=1) during the first INITITS seconds the observations of the newest frame are
    /// gated at x instead of GATE; negative: not gated at all
    pub init_gate: Real,
    /// VINIT=n (0: off): the velocity of the first frame is estimated from the observations, in the next n frames, of
    /// the points that two cameras saw in the first frame (start.rs `vel_init`); VINITMIN (10) observations that fit
    /// at least, VINITSD (0.3 m/s) largest standard deviation accepted
    pub v_init: i32,
    pub v_init_min: usize,
    pub v_init_sd: Real,
    /// PHSTART=s (0: off): the photometric front end makes and follows points only from s seconds after the start;
    /// before, the estimator has the corner tracks alone (observations that do not depend on its state)
    pub ph_start: Real,
    /// VIA=k (0: off): visual-inertial alignment of the first k + 1 frames (start.rs `via`): no solve, no gate and no
    /// photometric front end before frame k; there the velocity and the tilt of the first frame are found from the
    /// tracks and the inertial samples, the frames are set from them and the estimator goes on from there.
    /// VIASD (0.5 m/s): largest standard deviation of the velocity accepted (else tried again every VIASTEP (5)
    /// frames up to VIAMAX (19) frames, then given up: the run goes on as without VIA)
    pub via: usize,
    pub via_sd: Real,
    pub via_step: usize,
    pub via_max: usize,
    /// VIAT=s (0: off): grace time of the start. An alignment refused at every attempt from one first frame is
    /// tried again from a first frame VIABASE (10) frames later, while the last attempt from there still ends
    /// within s seconds of the original first frame; no pose is written before the first solved frame
    pub via_t: Real,
    pub via_base: usize,
}

impl Config {
    pub fn from_env() -> Config {
        let fej_mode = env("FEJ", 1.0) as i32;
        let fej = fej_mode > 0;
        // (the parts of a lifted row: all at the linearization points with FEJ=1, none with FEJ=0, the gauge-dependent
        //  ones with FEJ=2)
        let (all, dep) = (if fej_mode == 1 { 1.0 } else { 0.0 }, if fej_mode == 1 || fej_mode == 2 { 1.0 } else { 0.0 });
        let lift = env("LIFT", 0.0) > 0.0;
        Config {
            nr: env("NR", 5.0) as i32 as usize,
            nkf: env("NKF", 7.0) as i32 as usize,
            ninit: env("NINIT", 20.0) as i32 as usize,
            iters: env("ITERS", 8.0) as i32 as usize,
            pol: env("POL", 0.0) as i32,
            huber: env("HUBER", 1.5),
            gate: env("GATE", 0.0),
            kf_thr: env("KFTHR", 0.7),
            kf_gap: env("KFGAP", 10.0) as i32,
            rho0: env("RHO0", 0.1),
            rho_min: -0.02,
            rho_max: 20.0,
            tol_abs: env("TOLABS", 1e-3),
            tol_rel: env("TOLREL", 1e-5),
            fej,
            fej_map: env("FEJMAP", all) > 0.0,
            fej_ell: env("FEJELL", all) > 0.0,
            fej_pt: env("FEJPT", all) > 0.0,
            fej_obs: env("FEJOBS", dep) > 0.0,
            fej_imu: env("FEJIMU", dep) > 0.0,
            fej_oc: env("FEJOC", if fej_mode == 3 { 1.0 } else { 0.0 }) > 0.0,
            oc_max: env("FEJOCMAX", 0.01),
            gauge: env("GAUGE", 0.0) as i32,
            chk: env("CHK", 0.0) > 0.0,
            drop_nk: env("DROPNK", 0.0) > 0.0,
            lam0: env("LAM0", 1e-10),
            host: env("HOST", 0.0) > 0.0 || lift,
            rehost_every: env("REHOST", 0.0) > 0.0,
            early: env("EARLY", 0.0) > 0.0,
            nk_hold: env("NKHOLD", 10.0) as i32,
            relin: env("RELIN", 0.0) as i32,
            nk_imu: env("NKIMU", 0.0) > 0.0,
            cal_walk_sig: 1e-3 * env("CALROTRW", 3.16e-3),
            gate_mode: env("GATEMODE", 0.0) as i32,
            max_strikes: env("STRIKES", 3.0) as i32,
            gate2: env("GATE2", 0.0),
            gate2_age: env("GATE2AGE", 20.0) as i32,
            w2_gate: env("PHW2GATE", 0.0) > 0.0,
            sig2: env("SIG2", 0.0),
            sig2_age: env("SIG2AGE", 20.0) as i32,
            strike_young: env("STRIKEYOUNG", 0.0) as i32,
            strike_heal: env("STRIKEHEAL", 0.0) as i32,
            strike_leak: env("STRIKELEAK", 0.0) as i32,
            sig_strike: env("SIGSTRIKE", 0.0),
            rmax: env("LAT", 0.0) as i32 as usize,
            sel: env("SEL", 0.0) as i32,
            sel_base: env("SELBASE", 0.2),
            sel_rho: env("SELRHO", 1.0),
            eager: env("EAGER", 0.0) > 0.0,
            ing_all: env("INGALL", 1.0) > 0.0,
            mat_sig: env("MATSIG", 0.2),
            mat_marg: env("MATMARG", 0.0) > 0.0,
            dbg_it: env("DBGIT", -1.0) as i32,
            dbg_it_n: env("DBGITN", 3.0) as i32,
            lift,
            lift_all: env("LIFT", 0.0) > 1.0,
            body_chart: env("BODYCHART", 0.0) > 0.0,
            lift_oldest: env("LHOST", 0.0) > 0.0,
            lift_back: env("LBACK", 1.0) > 0.0,
            lift_row: env("LROW", 1.0) > 0.0,
            lift_fej: env("LFEJ", fej_mode.clamp(0, 3) as Real) as i32,
            log_rho: env("LOGRHO", 0.0) > 0.0,
            rho_log_min: 1e-3,
            lift_dbg: env_set("LIFTDBG"),
            scale_diag: env("SCALEDIAG", 1.0) > 0.0,
            prob: env("PROB", 0.0) as i32,
            prob_stereo: env("PROBST", 1.0) > 0.0,
            elim_max: env("ELIMMAX", 0.0) as i32 as usize,
            gate_min: env("GATEMIN", 0.0) as i32 as usize,
            gate_aux: env("GATEAUX", 0.0) > 0.0,
            gate_aux_strike: env("GATEAUX", 0.0) >= 2.0,
            gate_aux_te: 1e-3 * f64::from(env("GATEAUXTE", 0.0)),
            gate_taper: env("GATETAPER", 0.0),
            init_step: env("INITSTEP", 0.0) as i32 as usize,
            elim_seq: env("ELIMSEQ", 0.0) > 0.0,
            rows_chunks: env("ROWCHUNKS", 1.0) > 0.0,
            elim_steps: env("ELIMSTEPS", 0.0) > 0.0,
            elim_chk: env("ELIMCHK", 0.0) as i32,
            st_diag: env("STDIAG", 0.0) as i32,
            init_it: env("INITIT", 0.0) as i32 as usize,
            init_its: env("INITITS", 3.0),
            init_gate: env("INITGATE", 0.0),
            v_init: env("VINIT", 0.0) as i32,
            v_init_min: env("VINITMIN", 10.0) as i32 as usize,
            v_init_sd: env("VINITSD", 0.3),
            ph_start: env("PHSTART", 0.0),
            via: env("VIA", 0.0) as i32 as usize,
            via_sd: env("VIASD", 0.5),
            via_step: (env("VIASTEP", 5.0) as i32).max(1) as usize,
            via_max: env("VIAMAX", 19.0) as i32 as usize,
            via_t: env("VIAT", 0.0),
            via_base: (env("VIABASE", 10.0) as i32).max(1) as usize,
        }
    }
    /// (GATE2) the gate of an observation of age `age` (frames since its point was created) where the gate is `g`
    #[inline]
    pub fn gate_at(&self, g: Real, age: i32) -> Real {
        if self.gate2 > 0.0 && age >= self.gate2_age {
            self.gate2
        } else {
            g
        }
    }
    /// (SIG2) the divisor of the weight of an observation of a photometric point of age `age` (None: unchanged)
    #[inline]
    pub fn sig2_at(&self, age: i32) -> Option<Real> {
        if self.sig2 > 0.0 && age >= self.sig2_age {
            Some(self.sig2)
        } else {
            None
        }
    }
    /// (GATEMODE=1) a point with `s` strikes (this one included) and of age `age` at this strike is dropped: STRIKES,
    /// and (STRIKEYOUNG) a young point at its strike
    #[inline]
    pub fn strike_out(&self, s: i32, age: i32) -> bool {
        s >= self.max_strikes || (self.strike_young > 0 && age < self.strike_young)
    }
    /// (STRIKELEAK) a point with `s` strikes judged and kept once more, after a run of `r` such frames: the new run
    /// and strike count (at STRIKELEAK frames one strike less and the run from 0)
    #[inline]
    pub fn leak_step(&self, r: i32, s: i32) -> (i32, i32) {
        if r + 1 >= self.strike_leak {
            (0, s - 1)
        } else {
            (r + 1, s)
        }
    }
    /// (GATEAUX, GATEAUXTE) a failed row of an auxiliary camera from an image with the exposure `te` (s; NaN: not
    /// known) may go alone: always with GATEAUXTE off, else when `te` is over GATEAUXTE or not known
    #[inline]
    pub fn gate_aux_alone(&self, te: f64) -> bool {
        !(self.gate_aux_te > 0.0) || !(te <= self.gate_aux_te)
    }
    /// (GATETAPER) the weight of a row whose residual has the norm `n` against the gate `g`: 1 up to g (1 - d), 0 from
    /// g (1 + d), 1 - x^2 (3 - 2 x) in between (x the fraction of the zone; continuous with its first derivative).
    /// A residual that is not a number has the weight 0.
    #[inline]
    pub fn tap_at(&self, n: Real, g: Real) -> Real {
        let d = self.gate_taper;
        let x = (n / g - (1.0 - d)) / (2.0 * d);
        if x <= 0.0 {
            1.0
        } else if x < 1.0 {
            1.0 - x * x * (3.0 - 2.0 * x)
        } else {
            0.0
        }
    }
    /// (GATETAPER) the weight of the rows of a point with `s` strikes: 1 up to STRIKES - 1, falling to 0 at STRIKES
    /// (where the point is dropped) as `tap_at` falls over its zone
    #[inline]
    pub fn strike_w(&self, s: Real) -> Real {
        let x = s - (self.max_strikes - 1) as Real;
        if x <= 0.0 {
            1.0
        } else if x < 1.0 {
            1.0 - x * x * (3.0 - 2.0 * x)
        } else {
            0.0
        }
    }
    /// (SIGSTRIKE) the divisor of the weight of an observation of a photometric point with `s` strikes (None:
    /// unchanged)
    #[inline]
    pub fn sig_strike_at(&self, s: i32) -> Option<Real> {
        if self.sig_strike > 0.0 && s > 0 {
            Some(self.sig_strike)
        } else {
            None
        }
    }
    /// the values the members of `Brk` have before `main` sets them from the environment (what the self-test runs with)
    pub fn defaults() -> Config {
        Config {
            nr: 5,
            nkf: 7,
            ninit: 20,
            iters: 8,
            pol: 0,
            huber: 1.5,
            gate: 0.0,
            kf_thr: 0.7,
            kf_gap: 10,
            rho0: 0.1,
            rho_min: -0.02,
            rho_max: 20.0,
            tol_abs: 1e-3,
            tol_rel: 1e-6,
            fej: true,
            fej_map: true,
            fej_ell: true,
            fej_pt: true,
            fej_obs: true,
            fej_imu: true,
            fej_oc: false,
            oc_max: 0.01,
            gauge: 0,
            chk: false,
            drop_nk: false,
            lam0: 1e-10,
            host: false,
            rehost_every: false,
            early: false,
            nk_hold: 10,
            relin: 0,
            nk_imu: false,
            cal_walk_sig: 0.0,
            gate_mode: 0,
            max_strikes: 3,
            gate2: 0.0,
            gate2_age: 20,
            w2_gate: false,
            sig2: 0.0,
            sig2_age: 20,
            strike_young: 0,
            strike_heal: 0,
            strike_leak: 0,
            sig_strike: 0.0,
            rmax: 0,
            sel: 0,
            sel_base: 0.2,
            sel_rho: 1.0,
            eager: false,
            ing_all: true,
            mat_sig: 0.2,
            mat_marg: false,
            dbg_it: -1,
            dbg_it_n: 3,
            lift: false,
            lift_all: false,
            body_chart: false,
            lift_oldest: false,
            lift_back: true,
            lift_row: true,
            lift_fej: 1,
            log_rho: false,
            rho_log_min: 1e-3,
            lift_dbg: false,
            scale_diag: false,
            prob: 0,
            prob_stereo: true,
            elim_max: 0,
            gate_min: 0,
            gate_aux: false,
            gate_aux_strike: false,
            gate_aux_te: 0.0,
            gate_taper: 0.0,
            init_step: 0,
            elim_seq: false,
            rows_chunks: true,
            elim_steps: false,
            elim_chk: 0,
            st_diag: 0,
            init_it: 0,
            init_its: 3.0,
            init_gate: 0.0,
            v_init: 0,
            v_init_min: 10,
            v_init_sd: 0.3,
            ph_start: 0.0,
            via: 0,
            via_sd: 0.5,
            via_step: 5,
            via_max: 19,
            via_t: 0.0,
            via_base: 10,
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    /// (GATE2, SIG2) off by default; at and above the age the second value, below it the first
    #[test]
    fn gate2_sig2_by_age() {
        let mut c = Config::defaults();
        assert_eq!(c.gate_at(3.5, 1000), 3.5);
        assert_eq!(c.sig2_at(1000), None);
        c.gate2 = 5.0;
        c.gate2_age = 20;
        c.sig2 = 1.5;
        c.sig2_age = 10;
        assert_eq!(c.gate_at(3.5, 19), 3.5);
        assert_eq!(c.gate_at(3.5, 20), 5.0);
        assert_eq!(c.gate_at(3.5, 0), 3.5);
        assert_eq!(c.sig2_at(9), None);
        assert_eq!(c.sig2_at(10), Some(1.5));
    }
    /// (STRIKES, STRIKEYOUNG, SIGSTRIKE) off: STRIKES alone; on: a young point goes at its strike, the factor from
    /// one strike on
    #[test]
    fn strikes_young_sig() {
        let mut c = Config::defaults();
        assert!(!c.strike_out(1, 0));
        assert!(!c.strike_out(2, 1000));
        assert!(c.strike_out(3, 0));
        assert_eq!(c.sig_strike_at(5), None);
        c.strike_young = 10;
        c.sig_strike = 1.5;
        assert!(c.strike_out(1, 9));
        assert!(!c.strike_out(1, 10));
        assert!(!c.strike_out(2, 50));
        assert!(c.strike_out(3, 50));
        assert_eq!(c.sig_strike_at(0), None);
        assert_eq!(c.sig_strike_at(1), Some(1.5));
    }
    /// (STRIKELEAK) one strike less every k kept frames, the run from 0 after each
    #[test]
    fn strike_leak_steps() {
        let mut c = Config::defaults();
        c.strike_leak = 3;
        let (mut r, mut s) = (0, 2);
        let mut seen = Vec::new();
        for _ in 0..6 {
            (r, s) = c.leak_step(r, s);
            seen.push((r, s));
        }
        assert_eq!(seen, vec![(1, 2), (2, 2), (0, 1), (1, 1), (2, 1), (0, 0)]);
    }
    /// (GATEAUXTE) off: every row may go alone; on: only over the threshold, or with the exposure not known
    #[test]
    fn gate_aux_te_threshold() {
        let mut c = Config::defaults();
        assert_eq!(c.gate_aux_te, 0.0);
        assert!(c.gate_aux_alone(1e-3));
        assert!(c.gate_aux_alone(0.0));
        assert!(c.gate_aux_alone(f64::NAN));
        c.gate_aux_te = 5e-3;
        assert!(c.gate_aux_alone(6e-3));
        assert!(!c.gate_aux_alone(5e-3));
        assert!(!c.gate_aux_alone(1e-3));
        assert!(!c.gate_aux_alone(0.0));
        assert!(c.gate_aux_alone(f64::NAN));
    }
}
