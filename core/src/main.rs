//! srif: the "bracket" square-root information estimator (port of brk.cpp; see BRACKET.md).
//!
//!   srif real <tracks.txt> <observations | -> <out.txt>     observations: lines "frame id cam px py kind" (OBSLOG of
//!                                                           fast.cpp); "-": the corner tracks of the tracks file
//!   srif dump <tracks.txt> <observations> <out tracks.txt>  the same observations as a tracks file for fast.cpp
//!   srif sim <seed> <T> <N> <L> [near|mid|far]              simulated data (sliding.cpp), errors and NEES
//!   srif selftest                                           the elimination against dense algebra
//!   srif smooth <records> <causal trajectory> <out>         backward smoothing of a run made with RTS=<records>
//!   srif bridge <tracks.txt> <trajectory> <out>             the gaps of a run of several segments bridged (bridge.rs)
//!   srif bajump <trajectory> [<segment file>]               the rule BAJUMP on a trajectory file (restart.rs)
use srif::Real;
use srif::brk::Brk;
use srif::cal::{self, CalSet};
use srif::config::{env, env_set, env_str, Config};
use srif::fmt::{atoi, g, g6, row};
use srif::mat::*;
use srif::nav::*;
use srif::points::*;
use srif::qr::Ldlt;
use srif::{io, photo, prof, selftest, sim};
use std::io::Write;
use std::sync::Arc;
use std::time::Instant;

fn main() {
    // (rig.rs) RIG=<name | file>: the rig file's keys into the environment, before anything reads it
    match srif::rig::apply_file() {
        Ok(Some(s)) => eprintln!("RIG: {}", s),
        Ok(None) => {}
        Err(c) => std::process::exit(c),
    }
    // CPUS=<list>: the logical processors of the estimator's threads (set before any thread is made, so every one
    // takes it; the tracker's threads then take theirs, LIVESIFTCPUS). Scheduling only: no number depends on it.
    if let Some(v) = env_str("CPUS") {
        match srif::livesift::cpu_list(&v) {
            Ok(c) => {
                srif::livesift::sched_self(&c, 0);
                eprintln!("CPUS: the estimator's threads on the logical processors {:?}", c);
            }
            Err(m) => {
                eprintln!("CPUS (as LIVESIFTCPUS): {}", m);
                std::process::exit(1);
            }
        }
    }
    // the parallel loops use as many threads as the OpenMP ones of brk.cpp would
    if let Some(v) = env_str("OMP_NUM_THREADS") {
        let n = atoi(&v);
        if n > 0 {
            rayon::ThreadPoolBuilder::new().num_threads(n as usize).build_global().ok();
        }
    }
    let code = run();
    prof::report();
    std::process::exit(code);
}

/// what `run_from` returns, plus the frame to start again from, when the alignment asks for a later
/// first frame (VIAT), when the start ran away (VIASN) or after a divergence (DIVV)
const RESTART_CODE: i32 = 1 << 24;

/// what crosses a restart of `run_from` (restart.rs)
struct Carry {
    /// (VIAT) the first frame of the first attempt of this start: the grace time counts from it
    origin: usize,
    /// (VIASN) restarts made by the safety net in the current segment
    sn_n: i32,
    /// the trajectory file, the lines held back, the segments
    traj: srif::restart::Traj,
    /// (OBSLOG) the length of the observation log kept by the restarts that kept a segment: every start of the next
    /// segment continues the log from there (0: the log is made again, as in the first segment)
    obs_keep: u64,
}

fn run() -> i32 {
    let mut attempt = 0;
    let mut c = Carry { origin: usize::MAX, sn_n: 0, traj: srif::restart::Traj::from_env(), obs_keep: 0 };
    loop {
        let code = run_from(attempt, &mut c);
        if code < RESTART_CODE {
            return code;
        }
        attempt += 1;
        std::env::set_var("START", (code - RESTART_CODE).to_string());
    }
}

fn run_from(attempt: i32, c: &mut Carry) -> i32 {
    let args: Vec<String> = std::env::args().collect();
    let argc = args.len();
    let mode = if argc > 1 { args[1].as_str() } else { "" };
    // (histsim.rs) `spin <seed> <T> <N>`: the simulation of turns made in place; then as `sim`
    let spin = mode == "spin";
    let mode = if spin { "sim" } else { mode };
    if mode == "selftest" {
        return selftest::selftest();
    }
    // (smooth.rs) the backward pass over the records of a run made with RTS=<file>
    if mode == "smooth" {
        return srif::smooth::main(&args);
    }
    // (bridge.rs) the gaps of a run of several segments bridged with the filter's inertial model
    if mode == "bridge" {
        return srif::bridge::main(&args);
    }
    // (evalmodel.rs) the filter's cost terms evaluated offline on a stored trajectory and calibration path
    if mode == "evalmodel" {
        return srif::evalmodel::main(&args);
    }
    // (restart.rs) the rule BAJUMP (a jump of the accelerometer bias) applied to a trajectory file
    if mode == "bajump" {
        return srif::restart::bajump_main(&args);
    }
    // (rig.rs) the cameras of the rig: from the CAM<k>_* keys, else from today's switches; the states a rig file
    // asks for (CAM<k>_STATES) go into CAL as tokens
    let rig = match srif::rig::Rig::load(mode == "sim" || mode == "spin", std::env::var("RIG").ok().filter(|s| !s.is_empty() && s != "none")) {
        Ok(r) => r,
        Err(c) => return c,
    };
    if attempt == 0 {
        srif::rig::cal_tokens(&rig);
    }
    let mut g_in = Inertial::new(env("GRAVITY", 9.81));
    let d: Data;
    let stamp: Vec<f64>;
    let all_obs: Vec<Vec<Ob>>;
    let last_fr: Vec<i32>;
    let mut hold_ok: Vec<bool> = Vec::new();
    let mut place_in: (Vec<Vec<srif::place::KRow>>, Vec<Vec<i32>>) = (Vec::new(), Vec::new());
    let mut place_ids: Vec<i32> = Vec::new();
    let (stamp_s, stamp_f): (Vec<i64>, Vec<f64>);
    let mut sim_raw = Vec::new();
    let mut sim_truth: Option<srif::calx::CalVals> = None;
    let mut spin_truth: Option<srif::histsim::SpinTruth> = None;
    if mode == "sim" && (argc >= 6 || (spin && argc >= 5)) {
        let r = if spin {
            // (merge 2026-11-25) the simulated further IMU fields of the RC model (SIMGS .. SIMAN, sim.rs)
            // are made by `sim::make` only; the spin simulation would silently ignore them
            if ["SIMGS", "SIMG2", "SIMAO", "SIMGN", "SIMAN"].iter().any(|n| std::env::var_os(n).is_some()) {
                eprintln!("spin: SIMGS SIMG2 SIMAO SIMGN SIMAN (simulated further IMU fields) are made by the mode sim only, not by spin");
                return 1;
            }
            let (r, st) = srif::histsim::make(&mut g_in, atoi(&args[2]), atoi(&args[3]).max(0) as usize, atoi(&args[4]).max(0) as usize);
            spin_truth = Some(st);
            r
        } else {
            let (seed, t, np, l) = (atoi(&args[2]), atoi(&args[3]), atoi(&args[4]), atoi(&args[5]));
            sim::make(&mut g_in, seed, t.max(0) as usize, np.max(0) as usize, l.max(0) as usize, if argc > 6 { &args[6] } else { "mid" })
        };
        d = r.d;
        stamp = r.stamp;
        all_obs = r.all_obs;
        last_fr = r.last_fr;
        stamp_s = vec![0; stamp.len()];
        stamp_f = stamp.clone();
        sim_raw = r.raw;
        sim_truth = Some(r.truth_cal);
    } else if (mode == "real" || mode == "dump") && argc >= 5 {
        let r = match io::load_rig(&mut g_in, &args[2], &args[3], Some(&rig)) {
            Ok(r) => r,
            Err(c) => return c,
        };
        if mode == "dump" {
            if let Err(e) = io::dump(&r, &args[2], &args[4]) {
                eprintln!("cannot write {}: {}", args[4], e);
                return 1;
            }
            return 0;
        }
        // (timing.rs) the extrinsics of the cameras 2 .. of the rig (their calibration files)
        let mut rd = r.d;
        if let Err(c) = srif::timing::pre_setup(&mut rd, &rig) {
            return c;
        }
        d = rd;
        stamp = r.stamp;
        all_obs = r.all_obs;
        last_fr = r.last_fr;
        hold_ok = r.hold_ok;
        place_in = (r.k_rows, r.drops);
        place_ids = r.file_id;
        stamp_s = r.stamp_s;
        stamp_f = r.stamp_f;
        // the trajectory file: made again at every restart of the first segment (what it held is dropped); the
        // segments after a divergence (DIVV) append to it
        if c.traj.seg() == 0 {
            c.traj.out = None;
            c.traj.out = std::fs::File::create(&args[4]).ok().map(std::io::BufWriter::new);
            c.traj.path = args[4].clone();
        }
    } else {
        eprintln!("usage: brk real <tracks.txt> <observations|-> <out.txt> | brk sim <seed> <T> <N> <L> [near|mid|far] | brk selftest | srif smooth <records> <causal trajectory> <out> | srif bridge <tracks.txt> <trajectory> <out> | srif bajump <trajectory> [<segment file>]");
        return 2;
    }
    let d = Arc::new(d);
    let cfg = Config::from_env();
    // (GPU=1: the device is initialized here, not in the first frame)
    let _ = srif::gpu::on();
    let mut e = Brk::new(&d, cfg, g_in);
    e.last_fr = last_fr;
    // (HOLD, hold.rs) nothing of the file's future: the last frame of each track is the newest one seen so far
    // (PLACE, place.rs) the same, and the place frames of the tracks file
    e.place = srif::place::Place::setup(hold_ok.clone(), place_in.0, place_in.1);
    e.place.file_id = place_ids;
    e.hold = srif::hold::Hold::setup(hold_ok);
    e.causal = e.hold.on || e.place.on;
    if e.causal {
        if cfg.eager {
            eprintln!("HOLD, PLACE: EAGER needs to know where a track ends; not with HOLD or PLACE");
            return 1;
        }
        for x in e.last_fr.iter_mut() {
            *x = -1;
        }
    }
    if cfg.log_rho && cfg.lift {
        eprintln!("LOGRHO is for non-lifted points");
        return 1;
    }
    // (LIVESIFT, livesift.rs) the SIFT tracker beside the filter: its identifiers are reserved after the reader's
    // (before the front end takes its first one)
    if mode == "real" {
        if let Err(c) = srif::livesift::setup(&mut e, stamp.len()) {
            return c;
        }
    }
    // (PHW2GATE, GATE2, SIG2) the gates and the weights by the age of the point
    if cfg.w2_gate && !(env("PHW2", 0.0) > 0.0) {
        eprintln!("PHW2GATE=1: only with PHW2=1 (it judges the observations that carry a direction weight)");
        return 1;
    }
    if (cfg.w2_gate || cfg.gate2 > 0.0 || cfg.sig2 > 0.0) && srif::gpu::on() {
        eprintln!("PHW2GATE, GATE2, SIG2: not with GPU=1 (the GPU paths gate and weight the observations by GATE and the scalar weight)");
        return 1;
    }
    if cfg.sig2 < 0.0 || cfg.gate2 < 0.0 {
        eprintln!("SIG2, GATE2: positive (0: off)");
        return 1;
    }
    // (STRIKEYOUNG, STRIKEHEAL, STRIKELEAK, SIGSTRIKE) the strikes of the newest-frame gate
    if cfg.strike_young < 0 || cfg.strike_heal < 0 || cfg.strike_leak < 0 || cfg.sig_strike < 0.0 {
        eprintln!("STRIKEYOUNG, STRIKEHEAL, STRIKELEAK, SIGSTRIKE: positive (0: off)");
        return 1;
    }
    if (cfg.strike_young > 0 || cfg.strike_heal > 0 || cfg.strike_leak > 0 || cfg.sig_strike > 0.0) && cfg.gate_mode != 1 {
        eprintln!("STRIKEYOUNG, STRIKEHEAL, STRIKELEAK, SIGSTRIKE: only with GATEMODE=1 (the strikes of the newest-frame gate)");
        return 1;
    }
    if cfg.strike_leak > 0 && cfg.strike_heal > 0 {
        eprintln!("STRIKELEAK: not with STRIKEHEAL");
        return 1;
    }
    // (GATEAUXTE) the exposure condition of GATEAUX
    if cfg.gate_aux_te < 0.0 {
        eprintln!("GATEAUXTE: positive (ms; 0: off)");
        return 1;
    }
    if cfg.gate_aux_te > 0.0 && !cfg.gate_aux {
        eprintln!("GATEAUXTE: only with GATEAUX (it limits GATEAUX to the images exposed longer than GATEAUXTE)");
        return 1;
    }
    // (GATETAPER) the gate as a weight: needs the newest-frame gate and a zone above the Huber threshold
    if cfg.gate_taper != 0.0 {
        let ok = cfg.gate_taper > 0.0 && cfg.gate_taper < 1.0 && cfg.gate_mode == 1 && cfg.gate > 0.0 && cfg.huber > 0.0 && cfg.gate * (1.0 - cfg.gate_taper) >= cfg.huber;
        let free = cfg.gate2 == 0.0 && cfg.strike_young == 0 && cfg.strike_heal == 0 && cfg.strike_leak == 0 && cfg.sig_strike == 0.0 && cfg.init_gate == 0.0;
        if !ok || !free {
            eprintln!("GATETAPER: between 0 and 1, with GATEMODE=1, GATE and HUBER, GATE (1 - GATETAPER) at or above HUBER; not with GATE2, STRIKEYOUNG, STRIKEHEAL, STRIKELEAK, SIGSTRIKE, INITGATE");
            return 1;
        }
        eprintln!("GATETAPER {}: the gate is a weight falling from 1 at the residual {} to 0 at {} (rows of the judged frames at every linearization and at their ingestion; a row at zero leaves alone; strikes by amounts; the solve of a frame always repeated once)", cfg.gate_taper, cfg.gate * (1.0 - cfg.gate_taper), cfg.gate * (1.0 + cfg.gate_taper));
    }
    if cfg.sig_strike > 0.0 && srif::gpu::on() {
        eprintln!("SIGSTRIKE: not with GPU=1 (as SIG2)");
        return 1;
    }
    if attempt == 0 {
        if cfg.w2_gate {
            eprintln!("PHW2GATE: the gates judge an observation with a direction weight by its residual without the matrix, w (project(q) - z); the rows, the Huber weight and the solve keep w M (project(q) - z)");
        }
        if cfg.gate2 > 0.0 {
            eprintln!("GATE2: an observation of a point of age {} frames or more is gated at {} instead of GATE {} (newest-frame gate outside the INITGATE seconds, gate of the linearization)", cfg.gate2_age, g6(cfg.gate2), g6(cfg.gate));
        }
        if cfg.sig2 > 0.0 {
            eprintln!("SIG2: an observation of a photometric point of age {} frames or more when it is made has its sigma multiplied by {} (its weight divided)", cfg.sig2_age, g6(cfg.sig2));
        }
        if cfg.strike_young > 0 {
            eprintln!("STRIKEYOUNG: a point younger than {} frames at a strike of the newest-frame gate is dropped at that strike (STRIKES {} for the others)", cfg.strike_young, cfg.max_strikes);
        }
        if cfg.strike_heal > 0 {
            eprintln!("STRIKEHEAL: a point judged and kept by the newest-frame gate in {} consecutive frames in which it is judged has its strike count set back to 0", cfg.strike_heal);
        }
        if cfg.strike_leak > 0 {
            eprintln!("STRIKELEAK: a point judged and kept by the newest-frame gate in {} consecutive frames in which it is judged has its strike count lowered by one (the run then starts again)", cfg.strike_leak);
        }
        if cfg.sig_strike > 0.0 {
            eprintln!("SIGSTRIKE: an observation of a photometric point with a strike when it is made has its sigma multiplied by {} (its weight divided)", g6(cfg.sig_strike));
        }
        if cfg.gate_aux_te > 0.0 {
            eprintln!("GATEAUXTE {} ms: GATEAUX only for a failed row of an auxiliary camera from an image exposed longer than that (or of unknown exposure); at or under it the point is gated as without GATEAUX", g6(1e3 * cfg.gate_aux_te));
        }
    }
    if mode == "sim" && cfg.scale_diag {
        e.w.truth = Some(d.clone());
    }
    let cal_set = match CalSet::from_env() {
        Ok(c) => c,
        Err(c) => return c,
    };
    // the raw inertial samples (IMURAW; SIMFINE in the simulation), before the calibration blocks that need them
    if mode == "sim" {
        if !sim_raw.is_empty() {
            e.w.x.raw = Arc::new(std::mem::take(&mut sim_raw));
            e.w.x.raw_on = true;
            e.w.x.fr_t = stamp.clone();
        }
    } else if let Err(c) = srif::calx::load_raw(&mut e.w.x, &env_str("CAL").unwrap_or_default(), &stamp_s, &stamp_f) {
        return c;
    }
    // (timing.rs) the time models of the cameras (before the calibration blocks: their states)
    if let Err(c) = if mode == "sim" { srif::timing::setup_sim(&mut e, &d, stamp.len(), &rig) } else { srif::timing::setup(&mut e, &d, &stamp, &rig, io::read_kb(env_str("PHCAL"))) } {
        return c;
    }
    if let Err(c) = cal::setup(&mut e, &d, &cal_set, mode == "sim") {
        return c;
    }
    // (HIST) historical keyrigs
    if let Err(c) = e.hist_setup() {
        return c;
    }
    // (MR=1) matcher rigs, the reduced oracle's match file
    if let Err(c) = e.place_check() {
        return c;
    }
    if let Err(c) = e.mr_setup() {
        return c;
    }
    // (RTS=<file>, rts.rs) the records of the backward smoothing (the file is made again at every restart; a restart
    // after a divergence or a loss keeps the ended segment's records first, `rts_end_segment`)
    if let Err(c) = e.rts_setup(attempt == 0) {
        return c;
    }
    let mut spin_log = srif::histsim::SpinLog::new(spin_truth.as_ref());
    // the states of calx.rs: their standard deviations are computed every CALCOVN-th frame (default 100) and at the
    // last one
    let calx_on = e.w.x.nk > 0 || e.w.x.imu_on() || e.w.x.rs_on();
    let cal_cov_n = (env("CALCOVN", 100.0) as i32).max(1) as usize;
    let mut cal_sd = vec![0.0 as Real; e.w.n_cal];
    let cal_impose = !cal_set.is_empty() && e.w.n_cal == 0;
    // per frame: t, theta0 tau0 theta1 tau1 (deviations from the factory extrinsics), ba, bg
    let mut state_log = env_str("STATELOG").and_then(|v| std::fs::File::create(v).ok()).map(std::io::BufWriter::new);
    if let (Some(sl), true) = (state_log.as_mut(), calx_on) {
        // with states of calx.rs: their values follow (in the order of their columns), then the standard deviations
        // of all the calibration columns (as of the last frame they were computed at)
        let nm = &e.w.x.names;
        let vals: Vec<&str> = (0..e.w.n_cal).filter(|a| e.w.x.value(*a).is_some()).map(|a| nm[a].as_str()).collect();
        let _ = writeln!(sl, "# t th0(3) ta0(3) th1(3) ta1(3) ba(3) bg(3) | {} | sd: {}", vals.join(" "), nm.join(" "));
    }
    // ---- hook of the photometric front end (OBSLOG: continued from what the restarts that kept a segment left)
    e.ph.obs_base = c.obs_keep;
    if mode == "real" && !photo::photo_setup(&mut e, &stamp) {
        return 1;
    }
    if !srif::livesift::check(&e) {
        return 1;
    }
    // (PLS, pls.rs) the parasitic-light row time: exposures, gyroscope rates at the frames
    if mode == "real" {
        if let Err(c) = srif::pls::setup(&mut e, &d, &stamp) {
            return c;
        }
    }
    // (KFSHARP, kfsharp.rs) keyframes at sharp frames: the smear's inputs were loaded by pls.rs
    if let Err(c) = e.kfs_setup(mode == "real", stamp.len()) {
        return c;
    }
    // (timing.rs) the residual statistics are those of the front end's points
    e.w.tm.id0 = if mode == "real" { e.ph.id0 } else { 0 };
    e.want_cov = mode == "sim";
    // (GPURES: the rows of the points on the device)
    #[cfg(feature = "cuda")]
    e.ds_setup();
    let t_frames = stamp.len();
    let mut total = 0.0;
    // (the accumulations of the simulation statistics are in double whatever the precision of the computation)
    let (mut se, mut nees) = ([0.0f64; 4], [0.0f64; 2]);
    let (mut se_s, mut nees_s) = (0.0f64, 0.0f64);
    let (mut se_y, mut nees_y) = (0.0f64, 0.0f64);
    let mut nn = 0;
    let sim_dbg = env_set("SIMDBG");
    let sim_dbg_n = env("SIMDBGN", 20.0) as i32;
    // per-frame wall times (FRAMETIMES=<file>: one line per frame "frame solve slide all K points" and then
    // "stage=ms" for every stage that ran in the frame; times in ms)
    let mut ftimes = prof::FrameTimes::default();
    let mut ftimes_log = env_str("FRAMETIMES").and_then(|v| std::fs::File::create(v).ok()).map(std::io::BufWriter::new);
    let mut stage_before: std::collections::BTreeMap<&'static str, f64> = std::collections::BTreeMap::new();
    // (START) the first frame of this run; the trajectory lines are held back until the frames before the
    // first one can be filled in, and while the alignment is pending (VIA)
    let start = if mode == "real" { ((env("START", 0.0) as i32).max(0) as usize).min(t_frames.saturating_sub(1)) } else { 0 };
    let mut held: Vec<srif::restart::Rec> = Vec::new();
    // (VIAT: nothing is filled in backwards; nor after a divergence, DIVV: the gap stays empty)
    let mut fill_done = start == 0 || cfg.via_t > 0.0 || c.traj.seg() > 0;
    if c.origin == usize::MAX {
        c.origin = start;
    }
    if attempt == 0 && t_frames > 0 {
        // (STARTWARN) the run's first frame
        c.traj.run_first = (start, stamp[start]);
    }
    if cfg.via > 0 && cfg.via_t > 0.0 && t_frames > 0 {
        // is this the last start the grace time allows? (the last attempt of the next one would end beyond it)
        let lim = cfg.via_max.min(cfg.ninit.max(1));
        let mut la = cfg.via;
        while la + 1 + cfg.via_step <= lim {
            la += cfg.via_step;
        }
        let end_next = (start + cfg.via_base + la).min(t_frames - 1);
        e.via_final = start + cfg.via_base + la >= t_frames || stamp[end_next] - stamp[c.origin] > f64::from(cfg.via_t) + 1e-3;
    }
    // (VIAHAND=s, off by default) after a loss of tracking mid-run the lost segment hands its last kept state to the
    // starts of the next s seconds: dead-reckoned to this start's first frame it gives the body velocity with a
    // standard deviation that grows with the time since (VIAHANDV0, VIAHANDA); when that says faster than a person
    // walks (|v| - 2 sd above VIAVMAX) the start uses it (start.rs `Hand`) and the safety net allows that speed
    let hand_t = f64::from(env("VIAHAND", 0.0));
    if hand_t > 0.0 && attempt == 0 {
        eprintln!(
            "VIAHAND: for {} s after a loss of tracking mid-run (TRKLOST, TRKPTS) the lost segment's last kept state, dead-reckoned to a start's first frame, gives the body velocity with sd sqrt({}^2 + ({} x seconds since)^2) m/s (VIAHANDV0, VIAHANDA); when |v| - 2 sd exceeds VIAVMAX {} m/s (faster than a person walks) that start is never at rest, takes candidates up to |v| + 2 sd fast and within 3 sd + {} |v| of it (VIAHANDREL), takes it at the end of the grace time, and VIASN's speed limit is raised by |v| + 2 sd",
            g6(hand_t),
            g6(env("VIAHANDV0", 0.3)),
            g6(env("VIAHANDA", 0.03)),
            g6(env("VIAVMAX", 3.0)),
            g6(env("VIAHANDREL", 0.2))
        );
    }
    if hand_t > 0.0 && cfg.via > 0 && t_frames > 0 {
        if let Some((hf, ht, xh)) = c.traj.hand() {
            let dt = stamp[start] - ht;
            if start > hf && dt <= hand_t {
                let x = srif::restart::dead_reckon(&e.w.g, &xh, &d.imu, hf, start);
                let vb = x.r.transpose() * x.v;
                let sa = env("VIAHANDA", 0.03) * (dt as Real);
                let sd = (env("VIAHANDV0", 0.3).powi(2) + sa * sa).sqrt();
                let fast = vb.norm() - 2.0 * sd > env("VIAVMAX", 3.0);
                eprintln!(
                    "VIAHAND: start at frame {} (t {}), {} s after the last kept pose (frame {}): dead-reckoned body velocity {} {} {} (|v| {} m/s, sd {} m/s): {}",
                    start,
                    g(stamp[start], 12),
                    g6(dt),
                    hf,
                    g6(vb[0]),
                    g6(vb[1]),
                    g6(vb[2]),
                    g6(vb.norm()),
                    g6(sd),
                    if fast { "faster than a person walks, handed to the start" } else { "not faster than a person walks, the start as without it" }
                );
                if fast && vb.norm().is_finite() {
                    e.via_hand = Some(srif::start::Hand { vb, sd });
                }
            }
        }
    }
    if attempt > 0 || start > 0 {
        eprintln!("START: attempt {} from frame {} (t {})", attempt, start, g(stamp[start], 12));
    }
    // (VIASN) the safety net (off by default): seconds after the filter's start, speed, restarts allowed in a
    // segment (0: no limit), restarts made (Carry), time of the filter's start
    let sn_t = f64::from(env("VIASN", 0.0));
    let sn_v = env("VIASNV", 4.0) + e.via_hand.map_or(0.0, |h| h.vb.norm() + 2.0 * h.sd);
    let sn_k = env("VIASNK", 0.0) as i32;
    let sn_n = c.sn_n;
    let mut sn_on: Option<f64> = None;
    // (DIVV, restart.rs) the restart after a divergence; the frame of the old stop
    let div = c.traj.div;
    // (TRKLOST, TRKPTS, restart.rs) tracking lost: the frame the filter started at in this segment, (frame, time, q)
    // of its solved frames with a gate (the last TRKWIN seconds and a little more), (frame, time, n_fin) of its
    // solved frames (the last TRKPTSWIN seconds and a little more), a spent limit already logged
    let trk = c.traj.trk;
    let mut trk_on: Option<(usize, f64)> = None;
    let mut trk_fr: std::collections::VecDeque<(usize, f64, f64)> = std::collections::VecDeque::new();
    let mut pts_fr: std::collections::VecDeque<(usize, f64, f64)> = std::collections::VecDeque::new();
    let mut trk_spent = false;
    if let (Some(tc), 0, true) = (trk, attempt, trk.map_or(false, |tc| tc.share_on())) {
        if cfg.gate_mode != 1 || !(cfg.gate > 0.0) {
            eprintln!("TRKLOST: needs the newest-frame gate (GATEMODE=1, GATE > 0): it reads the gate's share of rejected tracks");
            return 1;
        }
        eprintln!(
            "TRKLOST: tracking lost when the median over the last {} s (TRKWIN) of q exceeds {} (q per solved frame: the share of the corner tracks the newest-frame gate rejects when at least {} (TRKMIN) were judged, else that of all observations judged when at least {}, else 1); the window after the first {} s (TRKSTART) from the frame the filter started at; within {} s (TRKSN) of it the start is discarded (limit VIASNK {}), later the segment ends {} s (TRKBACK) before the window's first frame and the run restarts from the frame of the declaration (limit DIVK {}, shared with DIVV); tested after VIASN and DIVV",
            g6(tc.win),
            g6(tc.share),
            g6(tc.min),
            g6(tc.min),
            g6(tc.start),
            g6(tc.sn),
            if sn_k > 0 { sn_k.to_string() } else { "0: none".to_string() },
            g6(tc.back),
            tc.k
        );
    }
    if let (Some(tc), 0, true) = (trk, attempt, trk.map_or(false, |tc| tc.pts_on())) {
        eprintln!(
            "TRKPTS: tracking lost when n_fin < {} at every solved frame of the last {} s (TRKPTSWIN) (n_fin: the points kept in the newest frame, at least HLAGE frames old, with an inverse distance of at least HLRHO, the health log's column 31); the window after the first {} s (TRKSTART) from the frame the filter started at; within {} s (TRKSN) of it the start is discarded (limit VIASNK {}), later the segment ends {} s (TRKBACK) before the first frame of the low stretch (from the window's first frame back while n_fin < {} (TRKPTSOK), at most {} s (TRKPTSLOOK)) and the run restarts from the frame of the declaration (limit DIVK {}, shared with DIVV); tested after VIASN, DIVV{}{}",
            g6(tc.pts),
            g6(tc.pts_win),
            g6(tc.start),
            g6(tc.sn),
            if sn_k > 0 { sn_k.to_string() } else { "0: none".to_string() },
            g6(tc.back),
            g6(tc.pts_ok),
            g6(tc.pts_look),
            tc.k,
            if tc.share_on() { " and TRKLOST" } else { "" },
            if tc.pts_win_run > 0.0 { format!("; TRKPTSWINRUN {} s: at a frame later than TRKSN after the filter's start (a loss mid-run) the window is the last {} s instead of TRKPTSWIN", g6(tc.pts_win_run), g6(tc.pts_win_run)) } else { String::new() }
        );
    }
    // (BAJUMP, restart.rs) a jump of the accelerometer bias: the time of the frame the filter started at in this
    // segment; the counts of lines from the frame spacing of the recording (once)
    let mut baj_on: Option<f64> = None;
    if let (Some(bc), 0) = (c.traj.baj, attempt) {
        let n = bc.frames(srif::restart::frame_spacing(&stamp));
        c.traj.baj_n = Some(n);
        let others: Vec<&str> = [(div.is_some(), "DIVV"), (trk.map_or(false, |tc| tc.share_on()), "TRKLOST"), (trk.map_or(false, |tc| tc.pts_on()), "TRKPTS")].iter().filter(|x| x.0).map(|x| x.1).collect();
        eprintln!(
            "BAJUMP: a jump of the accelerometer bias when d > {} m/s^2 (d: the distance of a trajectory line's accelerometer bias, as written, from the per-axis median of the segment's lines from {} s (BAJWIN) to {} s (BAJLAG) before it: at the frame spacing {} s the {} lines from {} to {} lines before); tested at the lines later than {} s (BAJSTART) after the frame the filter started at; the segment ends {} s (BAJBACK, {} lines) before L, the last line with d < {} (BAJLO) within {} s (BAJLOOK, {} lines) before the alarm, and the run restarts from the frame of the declaration (limit DIVK {}, shared with DIVV); tested after VIASN{}{}, at the frame's trajectory line",
            g6(bc.jump),
            g6(bc.win),
            g6(bc.lag),
            g6(n.dt),
            n.nw - n.nl,
            n.nw,
            n.nl + 1,
            g6(bc.start),
            g6(bc.back),
            n.back,
            g6(bc.lo),
            g6(bc.look),
            n.look,
            bc.k,
            if others.is_empty() { "" } else { ", " },
            others.join(", ")
        );
    }
    let mut stopped: Option<usize> = None;
    for i in start..t_frames {
        let t0 = Instant::now();
        let _tmpre = srif::prof::Tic::new("m:pre");
        if cal_impose {
            CalSet::apply(&mut e, &d, &cal_set.at(stamp[i]), false);
        }
        e.want_cal_cov = (calx_on || env("VERGCOV", 0.0) > 0.0) && (i % cal_cov_n == 0 || i + 1 == t_frames);
        if e.causal {
            for o in &all_obs[i] {
                // (a track cut by a label map stays cut: `last_fr` is its cut frame, photo/sem.rs)
                if e.dead.contains(&o.id) {
                    continue;
                }
                if o.id >= 0 && (o.id as usize) < e.last_fr.len() {
                    e.last_fr[o.id as usize] = i as i32;
                }
            }
        }
        drop(_tmpre);
        e.add_frame(i as i32, stamp[i], &d.imu[i], &all_obs[i]);
        let _tmmid = srif::prof::Tic::new("m:mid");
        if e.via_state != 0 && srif::healthlog::on() {
            // (HEALTHLOG) the line of a solved frame; its state after the solve is the next frame's starting point
            let x = e.w.fr.back().unwrap().x;
            let geo = srif::healthlog::geom(&e.w, &e.pt);
            srif::healthlog::line(i, stamp[i], &e.hl, &x, &geo);
            e.hl.prev = Some((i as i32, x));
        }
        if e.via_rebase {
            // (VIAT) no alignment from this first frame: start again VIABASE frames later
            let next = (start + cfg.via_base).min(t_frames - 1);
            // (VIARULE) the refused candidate's velocity at that frame goes with it
            if srif::config::env("VIARULE", 0.0) > 0.0 {
                match e.via_carry {
                    Some(v) => std::env::set_var("VIACARRY", format!("{:e},{:e},{:e}", v[0], v[1], v[2])),
                    None => std::env::remove_var("VIACARRY"),
                }
            }
            eprintln!("VIA: no alignment from frame {} ({} s after the first start); starting again from frame {}", start, g6(stamp[start] - stamp[c.origin]), next);
            if c.traj.seg() == 0 {
                c.traj.start_rebase += 1;
            }
            if srif::viz::on() {
                srif::viz::restart(i, "VIA", &c.traj);
            }
            return RESTART_CODE + next as i32;
        }
        if sn_t > 0.0 && e.via_state != 0 && i > start {
            // (VIASN=s) the safety net: within s seconds of the filter's start a speed above VIASNV
            // (4 m/s; a walking carrier) means a wrong start: the run starts again from this frame (a new grace time
            // from here; what this segment wrote is dropped: the trajectory then begins later), until a start holds
            // (at most VIASNK times in a segment when VIASNK > 0)
            let t_on = *sn_on.get_or_insert(stamp[i]);
            let v = e.w.fr.back().unwrap().x.v.norm();
            if stamp[i] - t_on <= sn_t && !(v <= sn_v) && (sn_k <= 0 || sn_n < sn_k) && i + 1 < t_frames {
                std::env::remove_var("VIACARRY");
                c.sn_n += 1;
                c.origin = usize::MAX;
                c.traj.restart_segment(None);
                let lim = if sn_k > 0 { format!("of at most {}", sn_k) } else { "of the segment; no limit".to_string() };
                eprintln!("VIASN: |v| {} m/s at frame {} ({} s after the filter started): implausible, starting again from frame {} (restart {} {})", g6(v), i, g6(stamp[i] - t_on), i, sn_n + 1, lim);
                srif::healthlog::restart(i, "VIASN");
                if srif::viz::on() {
                    srif::viz::restart(i, "VIASN", &c.traj);
                }
                return RESTART_CODE + i as i32;
            }
        }
        // (VIASN) its window has passed (or there is none): the start can no longer be undone
        let sn_open = sn_t <= 0.0 || sn_on.map_or(false, |t_on| stamp[i] - t_on > sn_t);
        if let (Some(dc), true) = (div, e.via_state != 0 && i > start && sn_open) {
            // (DIVV) a divergence: speed above DIVV or a non-finite state; the segment ends at its last healthy frame
            // and the run starts again from this frame (restart.rs)
            let xb = e.w.fr.back().unwrap().x;
            let v = xb.v.norm();
            let finite = xb.p.iter().chain(xb.v.iter()).chain(xb.r.iter()).all(|a| a.is_finite());
            if !(v <= dc.v) || !finite {
                if c.traj.restarts < dc.k && i + 1 < t_frames {
                    c.traj.diverge(i, stamp[i], v, finite);
                    let k = c.traj.seg() - 1;
                    e.rts_end_segment(k, &c.traj.segs[k].xf);
                    if let Some(n) = photo::obs_log_cut(&mut e, c.traj.segs[k].last.map(|x| x.0 as i32)) {
                        c.obs_keep = n;
                    }
                    std::env::remove_var("VIACARRY");
                    c.origin = usize::MAX;
                    c.sn_n = 0;
                    srif::healthlog::restart(i, "DIVV");
                    if srif::viz::on() {
                        srif::viz::restart(i, "DIVV", &c.traj);
                    }
                    return RESTART_CODE + i as i32;
                } else if !c.traj.spent_logged && i + 1 < t_frames {
                    c.traj.spent_logged = true;
                    eprintln!("DIV: |v| {} m/s at frame {}: the DIVK {} restarts are used up; the run goes on (the stop at |p| > 1e5 remains)", g6(v), i, dc.k);
                }
            }
        }
        if let (Some(tc), true) = (trk, e.via_state != 0) {
            // (TRKLOST) tracking lost: the median over the last TRKWIN seconds of the share of rejected tracks;
            // (TRKPTS) n_fin below TRKPTS at every solved frame of the last TRKPTSWIN seconds. TRKLOST is tested
            // first; the first that fires acts
            let t_on = trk_on.get_or_insert((i, stamp[i])).1;
            let mut decl = None;
            if tc.share_on() {
                if e.hl.gate_ran {
                    trk_fr.push_back((i, stamp[i], srif::restart::trk_q(&e.hl.gate, tc.min)));
                }
                while trk_fr.front().map_or(false, |r| r.1 < stamp[i] - tc.win - 1.0) {
                    trk_fr.pop_front();
                }
                if trk_fr.back().map_or(false, |r| r.0 == i) {
                    decl = srif::restart::trk_test(trk_fr.make_contiguous(), t_on, &tc);
                }
            }
            if tc.pts_on() {
                pts_fr.push_back((i, stamp[i], srif::healthlog::n_fin(&e.w, &e.pt) as f64));
                // (the window and the look-back of a loss mid-run, and one second)
                while pts_fr.front().map_or(false, |r| r.1 < stamp[i] - tc.pts_keep()) {
                    pts_fr.pop_front();
                }
                if decl.is_none() {
                    decl = srif::restart::trk_pts_test(pts_fr.make_contiguous(), t_on, &tc);
                }
            }
            if let (Some(d), true) = (decl, i + 1 < t_frames) {
                let on = trk_on.unwrap().0;
                let (name, what) = (d.rule.name(), d.rule.what());
                if srif::restart::trk_start_not_held(stamp[i], t_on, tc.sn) {
                    // (a) the start was not held: discarded as a VIASN restart discards it
                    if sn_k <= 0 || sn_n < sn_k {
                        std::env::remove_var("VIACARRY");
                        c.sn_n += 1;
                        c.origin = usize::MAX;
                        c.traj.restart_segment(Some(d.rule));
                        let lim = if sn_k > 0 { format!("of at most {} (VIASNK)", sn_k) } else { "of the segment; no limit".to_string() };
                        eprintln!(
                            "{}: frame {} (t {}, {} s after the filter started at frame {}): start not held, {} {} over the {} frames from frame {}; starting again from frame {} (restart {} {})",
                            name,
                            i,
                            g(stamp[i], 12),
                            g6(stamp[i] - t_on),
                            on,
                            what,
                            g6(d.val),
                            d.n,
                            d.w0.0,
                            i,
                            sn_n + 1,
                            lim
                        );
                        srif::healthlog::restart(i, name);
                        if srif::viz::on() {
                            srif::viz::restart(i, name, &c.traj);
                        }
                        return RESTART_CODE + i as i32;
                    } else if !trk_spent {
                        trk_spent = true;
                        eprintln!("{}: frame {}: start not held ({} {}), but the VIASNK {} restarts of the segment are used up; the start stands", name, i, what, g6(d.val), sn_k);
                    }
                } else if c.traj.restarts < tc.k {
                    // (b) lost mid-run: the segment ends TRKBACK seconds before the window (TRKPTS: before the first
                    // frame of the low stretch, looked back for from the window's first frame), the run starts again
                    // here
                    let mut d = d;
                    if d.rule == srif::restart::TrkRule::Pts {
                        d.low0 = srif::restart::trk_pts_low_start(pts_fr.make_contiguous(), d.w0, t_on, tc.pts_ok, tc.pts_look);
                    }
                    c.traj.lose(i, stamp[i], &d);
                    let k = c.traj.seg() - 1;
                    e.rts_end_segment(k, &c.traj.segs[k].xf);
                    if let Some(n) = photo::obs_log_cut(&mut e, c.traj.segs[k].last.map(|x| x.0 as i32)) {
                        c.obs_keep = n;
                    }
                    std::env::remove_var("VIACARRY");
                    c.origin = usize::MAX;
                    c.sn_n = 0;
                    srif::healthlog::restart(i, name);
                    if srif::viz::on() {
                        srif::viz::restart(i, name, &c.traj);
                    }
                    return RESTART_CODE + i as i32;
                } else if !c.traj.spent_logged {
                    c.traj.spent_logged = true;
                    eprintln!("{}: frame {}: tracking lost ({} {}), but the DIVK {} restarts are used up; the run goes on", name, i, what, g6(d.val), tc.k);
                }
            }
        }
        if e.want_cal_cov && e.cal_cov.nrows() == e.w.n_cal {
            for (a, s) in cal_sd.iter_mut().enumerate() {
                *s = e.cal_cov[(a, a)].max(0.0).sqrt();
            }
        }
        drop(_tmmid);
        // ---- hook of the photometric front end
        {
            let _t = srif::prof::Tic::new("m:after");
            photo::photo_after(&mut e);
        }
        let _tmstat = srif::prof::Tic::new("m:stat");
        // (PLSLOG, diagnostic)
        e.pls_log_frame();
        // (timing.rs) statistics
        e.rs_count();
        drop(_tmstat);
        if srif::viz::on() {
            // (VIZREC) the frame as the viewer shows it: after the solve, before the slide removes anything
            let _t = srif::prof::Tic::new("m:viz");
            srif::viz::frame_begin(&e, i, stamp[i]);
        }
        let x = e.w.fr.back().unwrap().x;
        let (nobs, npts) = (e.w.fr.back().unwrap().obs.len(), e.pt.len());
        let cov = e.cov_new.clone();
        let t_solve = t0.elapsed().as_secs_f64() * 1e3;
        e.slide();
        let t_slide = t0.elapsed().as_secs_f64() * 1e3 - t_solve;
        if let Some(st) = spin_truth.as_ref() {
            spin_log.frame(&e, st, i, &x, &d.truth[i], &cal_sd);
        }
        if cfg.gauge > 0 {
            e.gauge_sys();
        }
        if let Some(sl) = state_log.as_mut() {
            let mut s = g(stamp[i], 10);
            for k in 0..2 {
                s.push(' ');
                s.push_str(&row(e.w.cal_delta(k).as_slice(), 10));
                s.push(' ');
                s.push_str(&row((e.w.tc[k] - e.w.tc0[k]).as_slice(), 10));
            }
            if calx_on {
                let vals: Vec<Real> = (0..e.w.n_cal).filter_map(|a| e.w.x.value(a)).collect();
                let _ = writeln!(sl, "{} {} {} {} {}", s, row(x.ba.as_slice(), 10), row(x.bg.as_slice(), 10), row(&vals, 10), row(&cal_sd, 6));
            } else {
                let _ = writeln!(sl, "{} {} {}", s, row(x.ba.as_slice(), 10), row(x.bg.as_slice(), 10));
            }
        }
        let t_all = t0.elapsed().as_secs_f64() * 1e3;
        total += t_all;
        ftimes.push(t_solve, t_slide, t_all);
        if let Some(fl) = ftimes_log.as_mut() {
            let mut stages = String::new();
            for (name, tot) in prof::totals() {
                let before = stage_before.insert(name, tot).unwrap_or(0.0);
                if tot > before {
                    stages.push_str(&format!(" {}={:.3}", name, 1e3 * (tot - before)));
                }
            }
            let _ = writeln!(fl, "{} {:.4} {:.4} {:.4} {} {}{}", i, t_solve, t_slide, t_all, e.w.k, npts, stages);
        }
        if c.traj.out.is_some() {
            use srif::restart::Rec;
            let line = Rec { fi: i, t: stamp[i], x, nobs, npts, ngate: e.st.n_gate, total };
            if !fill_done && (i + 1 >= start + cfg.ninit || i + 1 == t_frames) {
                // (START) the frames before the first one, backwards from its estimate now (the start-up window)
                fill_done = true;
                if e.w.fr[0].id == start as i32 {
                    let xs = srif::start::back_fill(&e.w.g, &d.imu, start, &e.w.fr[0].x);
                    for (k, xk) in xs.iter().enumerate() {
                        c.traj.emit(Rec { fi: k, t: stamp[k], x: *xk, nobs: 0, npts: 0, ngate: 0, total: 0.0 }, &d.imu, &e.w.g);
                    }
                }
            }
            if e.via_state == 1 && cfg.via_t > 0.0 {
                // (VIAT) the trajectory starts at the first solved frame
                held.clear();
                eprintln!("VIA: the filter starts at frame {} ({} s after the first start)", i, g6(stamp[i] - stamp[c.origin]));
            } else if e.via_state == 1 {
                // (VIA) the frames before the alignment: their lines again, from the states it left in the window
                for (hl, f) in held.iter_mut().rev().zip(e.w.fr.iter().rev().skip(1)) {
                    *hl = Rec { fi: f.id.max(0) as usize, t: f.t, x: f.x, nobs: 0, npts: 0, ngate: 0, total: 0.0 };
                }
            }
            if !fill_done || e.via_state == 0 {
                held.push(line);
            } else {
                for l in held.drain(..) {
                    c.traj.emit(l, &d.imu, &e.w.g);
                }
                c.traj.emit(line, &d.imu, &e.w.g);
            }
        }
        if srif::viz::on() {
            // (VIZREC) the frame's message leaves: with its times and the segment its trajectory line went to
            srif::viz::frame_end(t_solve, t_slide, t_all, &c.traj);
        }
        if let (Some(bc), true) = (c.traj.baj, e.via_state != 0) {
            // (BAJUMP) a jump of the accelerometer bias, tested at the lines this frame gave the trajectory (after the
            // frame was solved and its line made, after the rules above): the segment ends BAJBACK seconds before the
            // last line of normal d and the run starts again from this frame, as after a loss of tracking mid-run
            let t_on = *baj_on.get_or_insert(stamp[i]);
            if let Some(d) = c.traj.baj_test(t_on) {
                if i + 1 < t_frames && c.traj.restarts < bc.k {
                    c.traj.baj_lose(i, stamp[i], &d);
                    let k = c.traj.seg() - 1;
                    e.rts_end_segment(k, &c.traj.segs[k].xf);
                    if let Some(n) = photo::obs_log_cut(&mut e, c.traj.segs[k].last.map(|x| x.0 as i32)) {
                        c.obs_keep = n;
                    }
                    std::env::remove_var("VIACARRY");
                    c.origin = usize::MAX;
                    c.sn_n = 0;
                    srif::healthlog::restart(i, "BAJUMP");
                    if srif::viz::on() {
                        srif::viz::restart(i, "BAJUMP", &c.traj);
                    }
                    return RESTART_CODE + i as i32;
                } else if i + 1 < t_frames && !c.traj.spent_logged {
                    c.traj.spent_logged = true;
                    let (af, at) = c.traj.baj_line(d.a);
                    eprintln!("BAJUMP: frame {}: accelerometer-bias jump (d {} at frame {}, t {}), but the DIVK {} restarts are used up; the run goes on", i, g6(d.d), af, g(at, 12), bc.k);
                }
            }
        }
        // (DIVV, TRKLOST, TRKPTS, BAJUMP) the held lines older than the hold time are written; (STARTWARN) the start is judged
        // once it holds: after the VIASN window and (TRKLOST, TRKPTS) the TRKSN window
        let trk_open = trk.map_or(true, |tc| trk_on.map_or(false, |(_, t)| stamp[i] - t > tc.sn));
        c.traj.after_frame(stamp[i], sn_open && trk_open);
        if mode == "sim" && sim_dbg && i < 20 && i as i32 % sim_dbg_n == 0 {
            // (SIMDBG: the first frames too, outside the statistics)
            let er = boxminus(&d.truth[i], &x);
            let cp = M3::from_fn(|a, b| cov[(a, b)]);
            let ca = M3::from_fn(|a, b| cov[(3 + a, 3 + b)]);
            eprintln!(
                "sim frame {} |dp| {} sigma {} |dth| {} sigma {} pts {} K {}",
                i,
                g6(V3::new(er[0], er[1], er[2]).norm()),
                g6((cp[(0, 0)] + cp[(1, 1)] + cp[(2, 2)]).sqrt()),
                g6(V3::new(er[3], er[4], er[5]).norm()),
                g6((ca[(0, 0)] + ca[(1, 1)] + ca[(2, 2)]).sqrt()),
                npts,
                e.w.k
            );
        }
        if mode == "sim" && i >= 20 {
            let er = boxminus(&d.truth[i], &x);
            let (ep, ea, ev) = (V3::new(er[0], er[1], er[2]), V3::new(er[3], er[4], er[5]), V3::new(er[6], er[7], er[8]));
            se[0] += f64::from(ep.norm_squared());
            se[1] += f64::from(ea.norm_squared());
            se[2] += f64::from(ev.norm_squared());
            let cp = M3::from_fn(|a, b| cov[(a, b)]);
            let ca = M3::from_fn(|a, b| cov[(3 + a, 3 + b)]);
            nees[0] += f64::from(ep.dot(&Ldlt::new3(&cp).solve3(&ep)));
            nees[1] += f64::from(ea.dot(&Ldlt::new3(&ca).solve3(&ea)));
            {
                // the rotation about gravity (the unobservable one): error and what the filter claims of it
                let u = x.r.transpose() * V3::new(0.0, 0.0, 1.0);
                let ey = u.dot(&ea);
                se_y += f64::from(ey * ey);
                nees_y += f64::from(ey * ey / u.dot(&(ca * u)).max(srif::prec!(1e-300, 1e-30)));
            }
            {
                // the scale, read from the speed: relative error of the speed along the true velocity, and what the
                // filter claims of it
                let vt = d.truth[i].v;
                let cv = M3::from_fn(|a, b| cov[(6 + a, 6 + b)]);
                let es = -ev.dot(&vt) / vt.norm_squared();
                let vs = vt.dot(&(cv * vt)) / (vt.norm_squared() * vt.norm_squared());
                se_s += f64::from(es * es);
                nees_s += f64::from(es * es / vs.max(srif::prec!(1e-300, 1e-30)));
            }
            nn += 1;
            if sim_dbg && i as i32 % sim_dbg_n == 0 {
                eprintln!(
                    "sim frame {} |dp| {} sigma {} |dth| {} sigma {} pts {} K {}",
                    i,
                    g6(ep.norm()),
                    g6((cp[(0, 0)] + cp[(1, 1)] + cp[(2, 2)]).sqrt()),
                    g6(ea.norm()),
                    g6((ca[(0, 0)] + ca[(1, 1)] + ca[(2, 2)]).sqrt()),
                    npts,
                    e.w.k
                );
            }
        }
        if i % 200 == 0 {
            eprintln!(
                "brk frame {}/{} |p| {} |v| {} points {} K {} ms/frame {} iters/frame {}",
                i,
                t_frames,
                g6(x.p.norm()),
                g6(x.v.norm()),
                npts,
                e.w.k,
                g6(total / (i + 1) as f64),
                g6(e.st.n_iter as f64 / (i + 1) as f64)
            );
        }
        if !x.p.norm().is_finite() || x.p.norm() > 1e5 {
            eprintln!("brk diverged at frame {}", i);
            stopped = Some(i);
            break;
        }
    }
    for l in held.drain(..) {
        c.traj.emit(l, &d.imu, &e.w.g);
    }
    // the held lines, the file flushed, (STARTWARN) the banner if still due, (DIVV) the segment file and the summary
    c.traj.finish(match stopped {
        Some(i) => srif::restart::End::Stop(i),
        None => srif::restart::End::Data,
    });
    // (RTS) the final record: the frames and keyrigs still present, the calibration (the file is flushed here: the
    // process ends with `exit`, which runs no destructor); after a restart that kept a segment, the last segment's
    // map before it
    let last = c.traj.seg();
    e.rts_final(if last > 0 { Some((last, &c.traj.segs[last].xf)) } else { None });
    // (HEALTHLOG) flushed, one line
    srif::healthlog::done();
    // (VIZREC) the segment table and the end mark; flushed, one line
    srif::viz::done(stopped.unwrap_or(t_frames.saturating_sub(1)), &c.traj);
    if let Some(sl) = state_log.as_mut() {
        let _ = sl.flush();
    }
    let st = &e.st;
    let c = &e.w.cfg;
    let tf = t_frames.max(1) as f64;
    eprintln!(
        "brk done: NR {} NKF {} POL {}, {} ms/frame, {} iterations/frame (rejected steps {}), keyframes {}, non-keyframes {}, observations ingested {} (rows to the dense block {}), points linearized {}, observations of immature points dropped with their non-keyframe {}, gated {}, behind the camera {}",
        c.nr,
        c.nkf,
        c.pol,
        g6(total / tf),
        g6(st.n_iter as f64 / tf),
        st.n_rej,
        st.n_kf,
        st.n_non_kf,
        st.n_ing,
        st.n_ing_rows,
        st.n_proc,
        st.n_drop_imm,
        st.n_gate,
        st.n_behind
    );
    eprintln!("{}", ftimes.line());
    if let Some(fl) = ftimes_log.as_mut() {
        let _ = fl.flush();
    }
    for k in 0..2 {
        eprintln!(
            "  eliminations of {} scalars: {}, coupled points per scalar {}, mean coupling s {}, mean retained fraction w/(w+s) {}, weighted by the coupling {}, share of the points in the information on the scalar {}",
            if k == 1 { "keyframe" } else { "non-keyframe" },
            st.pass_n[k],
            g6(st.ret_n[k] as f64 / st.pass_n[k].max(1) as f64),
            g6(st.coup_sum[k] / st.ret_n[k].max(1) as f64),
            g6(st.ret_sum[k] / st.ret_n[k].max(1) as f64),
            g6(st.ret_w[k] / st.coup_sum[k].max(1e-300)),
            g6(st.share_sum[k] / st.pass_n[k].max(1) as f64)
        );
    }
    let na = st.n_obs_all.max(1) as f64;
    eprintln!(
        "  observations given {}: linearized into the block {} ({} %), gated {} ({} %), of tracks dropped after {} gates {} ({} %), lost with a non-keyframe (point immature) {} ({} %)",
        st.n_obs_all,
        st.n_ing,
        g6(100.0 * st.n_ing as f64 / na),
        st.n_gate,
        g6(100.0 * st.n_gate as f64 / na),
        c.max_strikes,
        st.n_obs_dead,
        g6(100.0 * st.n_obs_dead as f64 / na),
        st.n_drop_imm,
        g6(100.0 * st.n_drop_imm as f64 / na)
    );
    if c.gate2 > 0.0 {
        eprintln!(
            "  GATE2: gate {} from age {}: newest-frame gate: judged {} gated {} ({} %); gate of the linearization: judged {} gated {} ({} %)",
            g6(c.gate2),
            c.gate2_age,
            st.g2[0],
            st.g2[1],
            g6(100.0 * st.g2[1] as f64 / st.g2[0].max(1) as f64),
            st.g2i[0],
            st.g2i[1],
            g6(100.0 * st.g2i[1] as f64 / st.g2i[0].max(1) as f64)
        );
    }
    if c.sig2 > 0.0 {
        eprintln!("  SIG2: sigma times {} from age {}: observations given the factor {} ({} % of the observations given)", g6(c.sig2), c.sig2_age, st.n_sig2, g6(100.0 * st.n_sig2 as f64 / na));
    }
    if c.strike_young > 0 {
        eprintln!("  STRIKEYOUNG: below age {}: points dropped at a strike that STRIKES would have kept {}", c.strike_young, st.n_young);
    }
    if c.strike_heal > 0 {
        eprintln!("  STRIKEHEAL: after {} frames judged and kept: strike counts set back to 0 {}", c.strike_heal, st.n_heal);
    }
    if c.strike_leak > 0 {
        eprintln!("  STRIKELEAK: after {} frames judged and kept: strike counts lowered by one {}", c.strike_leak, st.n_leak);
    }
    if c.gate_aux {
        if c.gate_aux_strike {
            eprintln!("  GATEAUX=2: rows of an auxiliary camera removed alone by the newest-frame gate {}; strikes to their points {}", st.n_gate_aux, st.n_gate_aux_strike);
        } else {
            eprintln!("  GATEAUX: rows of an auxiliary camera removed alone by the newest-frame gate (no strike) {}", st.n_gate_aux);
        }
        if c.gate_aux_te > 0.0 {
            eprintln!("  GATEAUXTE {} ms: failed rows of an auxiliary camera from an image exposed at or under it, gated as without GATEAUX {}", g6(1e3 * c.gate_aux_te), st.n_gate_aux_short);
        }
    }
    if c.gate_taper > 0.0 {
        eprintln!(
            "  GATETAPER {}: newest-frame gate, rows in the zone (residual {} to {}) {}, rows at zero weight (removed) {}, points dropped by their strikes {}",
            c.gate_taper,
            c.gate * (1.0 - c.gate_taper),
            c.gate * (1.0 + c.gate_taper),
            st.n_tap[0],
            st.n_tap[1],
            st.n_tap[2]
        );
    }
    if c.sig_strike > 0.0 {
        eprintln!("  SIGSTRIKE: sigma times {}: observations given the factor {} ({} % of the observations given)", g6(c.sig_strike), st.n_sigs, g6(100.0 * st.n_sigs as f64 / na));
    }
    if c.lift {
        eprintln!(
            "  lifted points: transports {}, points finished {}, taken back to the non-lifted form {}, lifted in place {} (CHK: transport map against geometry {}, its derivative on the point against finite differences {}, observation rows against the model (FEJ=0) {}, residual kept on the way back {}, time spanned by the inertial samples between hosts off by {} s, residual of a row through the inertial link against the geometric one {})",
            st.n_transport,
            st.n_finish,
            st.n_unlift,
            st.n_to_lifted,
            g6(st.lift_chk[0]),
            g6(st.lift_chk[1]),
            g6(st.lift_chk_row),
            g6(st.lift_chk_back),
            g6(st.lift_chk_t),
            g6(st.lift_chk_q)
        );
    }
    if c.fej_oc {
        eprintln!(
            "  FEJ=3: projections made (rows of points, inertial factors, transports) {} {} {}, left out (change above FEJOCMAX {}) {} {} {}",
            st.n_oc[0], st.n_oc[1], st.n_oc[2], g6(c.oc_max), st.n_oc_skip[0], st.n_oc_skip[1], st.n_oc_skip[2]
        );
    }
    if c.gauge > 0 {
        e.gauge_report();
    }
    e.hist_report();
    e.hold_report();
    e.place_report();
    if e.live_on {
        srif::livesift::report();
    }
    e.mr_report();
    e.kfs_report();
    let c = &e.w.cfg;
    let st = &e.st;
    if c.rmax > 0 {
        eprintln!("  latents {} (selection {}), share of the coupling kept {}", e.w.n_lat, c.sel, g6(if st.lat_all > 0.0 { st.lat_kept / st.lat_all } else { 1.0 }));
    }
    let w = &e.w;
    if w.cal_col[0] >= 0 || w.cal_col[1] >= 0 {
        eprintln!("  camera rotations (mrad): cam0 {} cam1 {}", row((1e3 * w.cal_delta(0)).as_slice(), 6), row((1e3 * w.cal_delta(1)).as_slice(), 6));
    }
    if c.chk && (w.cal_t[0] >= 0 || w.cal_t[1] >= 0) {
        eprintln!("  CHK: columns on the camera positions against finite differences (FEJ=0) {}", g6(st.cal_chk_t));
    }
    if w.cal_t[0] >= 0 || w.cal_t[1] >= 0 {
        eprintln!("  camera positions (mm): cam0 {} cam1 {}", row((1e3 * (w.tc[0] - w.tc0[0])).as_slice(), 6), row((1e3 * (w.tc[1] - w.tc0[1])).as_slice(), 6));
    }
    if e.rc.on {
        eprintln!("{}", e.rc.line());
    }
    if calx_on || e.w.x.raw_on {
        srif::calx::report(&e, &cal_sd, if mode == "sim" { sim_truth.as_ref() } else { None });
    }
    if mode == "real" {
        // ---- hook of the photometric front end
        photo::photo_done(&mut e);
        srif::photo::lplog::done();
        srif::gatelog::done(e.st.n_gate_new, e.st.n_gate_new_obs);
        e.pls_done();
    }
    // (timing.rs) the cameras at the moved pose
    e.rs_done();
    if let Some(st) = spin_truth.as_ref() {
        spin_log.done(&e, st, &cal_sd);
    }
    if mode == "sim" {
        let st = &e.st;
        let c = &e.w.cfg;
        let nnf = nn as f64;
        let (ga, g2) = (st.sc_ga, st.sc_g2);
        println!(
            "sim POL {} NR {} NKF {}: rmse position {} m, attitude {} mrad, velocity {} m/s; NEES position {} attitude {} (3 if consistent); {} ms/frame; scale (speed) rms {} % chi2 {} (1 if consistent); false scale information per observation {} true {} mismatch mean {} % spread {} %; yaw rms {} mrad chi2 {}",
            c.pol,
            c.nr,
            c.nkf,
            g6((se[0] / nnf).sqrt()),
            g6(1e3 * (se[1] / nnf).sqrt()),
            g6((se[2] / nnf).sqrt()),
            g6(nees[0] / nnf),
            g6(nees[1] / nnf),
            g6(total / t_frames as f64),
            g6(100.0 * (se_s / nnf).sqrt()),
            g6(nees_s / nnf),
            g6(if st.sc_n != 0 { st.sc_false / st.sc_n as f64 } else { 0.0 }),
            g6(if st.sc_n != 0 { st.sc_true / st.sc_n as f64 } else { 0.0 }),
            g6(if g2 > 0.0 { 100.0 * ga / g2 } else { 0.0 }),
            g6(if g2 > 0.0 { 100.0 * (st.sc_ga2 / g2 - (ga / g2) * (ga / g2)).max(0.0).sqrt() } else { 0.0 }),
            g6(1e3 * (se_y / nnf).sqrt()),
            g6(nees_y / nnf)
        );
    }
    0
}
