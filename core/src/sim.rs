//! Simulated data (`simulate` of sliding.cpp) and the observations the `sim` mode draws from it (main of brk.cpp).
//! The random numbers are drawn as the C++ binary draws them (rng.rs), in the same order, including the order in
//! which gcc evaluates the arguments of a constructor (last argument first).
//!
//! Environment: KB, IMUSCALE (1), STEPS (10: inertial samples of 10 ms per frame), EXCITE (1: scale of the
//! accelerations of the trajectory), SPEED (1.5), FREQ (1), DEPTH_LO / DEPTH_HI, SIMPX (1: noise of the
//! observations, in whitened units of the simulation's camera), SIMSTEREO (0: baseline of a second, parallel camera).
//!
//! Calibration errors (for the states of calx.rs):
//!   SIMROT=k     the angular rate of the trajectory multiplied by k (`simulateRot` of brk.cpp: the body turns by
//!                k x (.04, .025, .03) rad/s, so that the IMU matrices are observable); with k != 1 the points are
//!                where the camera looks when they are created, at any height
//!   SIMGM=<9 numbers, 1e-3: Dg row-major>, SIMAM=<6: Da diagonal, (0,1), (0,2), (1,2)>: the simulated IMU has these
//!                matrices: its samples are (I + D)^-1 x (true signal + bias + noise)
//!   SIMK0, SIMK1, SIMK2=<numbers>: the true intrinsics of camera k minus the factory ones, in the order of the
//!                parameters of the model (f cx cy k0..k5 p0 p1 s0..s3 of the Aria model with the focal length 300 of
//!                the simulation's camera, `calx::sim_kcam`): the observation is the pixel of the true model
//!                unprojected with the factory model
//!   SIMFINE=n    raw inertial samples every 10 / n ms (stamped, as an IMURAW file), the truth integrated from them
//!                with the estimator's own rule, the segments of the frames cut from them; needed by
//!   SIMTD, SIMTA=<ms>: the stamps of the samples are late by td, and the accelerometer's values by a further ta
use crate::Real;
use crate::calx::{num_list, sim_kcam, CalVals, DA_RC, NOGZ};
use crate::config::{env, env_str};
use crate::fmt::atof;
use crate::mat::*;
use crate::nav::*;
use crate::points::*;
use crate::rng::{Mt19937, Normal, Rng};
use srif_models::imu::{slice_samples, ImuSample};
use crate::consts::PI;

/// rate and acceleration (world) of the simulated trajectory at time t
fn signals(t: Real, rot: Real, excite: Real, fq: Real) -> (V3, V3) {
    let w = rot * V3::new(0.04 * (0.45 * t).sin(), 0.025 * (0.65 * t).cos(), 0.03 * (0.55 * t).sin());
    let aw = excite * V3::new(0.12 * (1.6 * fq * t).sin(), 0.08 * (1.2 * fq * t).cos(), 0.03 * (2.0 * fq * t).sin());
    (w, aw)
}

/// `fine` > 0: the trajectory from raw samples every 10 / fine ms (returned, stamped; see the head of the file).
#[allow(clippy::too_many_arguments)]
pub fn simulate(g: &Inertial, seed: i32, t_frames: usize, n: usize, l: usize, kb: bool, cond: &str, imu_scale: Real, steps: usize, excite: Real, rot: Real, fine: usize, td: Real, ta: Real) -> (Data, Vec<ImuSample>) {
    let mut d = Data::default();
    d.cam.kb = kb;
    d.cam.sigma = 1.0;
    d.sa = 0.0035 * imu_scale;
    d.sg = 0.0002 * imu_scale;
    // cameras 0 .. 2 (the C++'s three); SIMNCAM=n (3): further cameras 3: backwards, 4, 5: sideways, 6, 7: up / down
    // at 45 deg (all with the same ideal camera; the points of track k are made for camera k % n)
    let rcs = [
        M3::identity(),
        exp_r(&V3::new(-PI / 2.0, 0.0, 0.0)),
        exp_r(&V3::new(PI / 2.0, 0.0, 0.0)),
        exp_r(&V3::new(0.0, PI, 0.0)),
        exp_r(&V3::new(0.0, PI / 2.0, 0.0)),
        exp_r(&V3::new(0.0, -PI / 2.0, 0.0)),
        exp_r(&V3::new(-PI / 4.0, 0.0, 0.0)),
        exp_r(&V3::new(PI / 4.0, 0.0, 0.0)),
    ];
    let tcs = [
        V3::new(0.0, 0.0, 0.25),
        V3::new(0.0, 0.25, 0.0),
        V3::new(0.0, -0.25, 0.0),
        V3::new(0.0, 0.0, -0.25),
        V3::new(0.25, 0.0, 0.0),
        V3::new(-0.25, 0.0, 0.0),
        V3::new(0.0, 0.18, 0.18),
        V3::new(0.0, -0.18, 0.18),
    ];
    d.rc = std::array::from_fn(|c| rcs[c % 8]);
    d.tc = std::array::from_fn(|c| tcs[c % 8]);
    let ncs = (env("SIMNCAM", 3.0) as usize).clamp(1, crate::MAXCAM);
    let mut rng = Rng::new(seed);
    let mut x = Nav::default();
    x.p = V3::new(0.0, 0.0, 1.5);
    x.v = V3::new(env_str("SPEED").map(|s| atof(&s) as Real).unwrap_or(1.5), 0.0, 0.0);
    let fq = env_str("FREQ").map(|s| atof(&s) as Real).unwrap_or(1.0); // maneuver frequency scale
    x.r = exp_r(&V3::new(0.0, PI / 2.0, 0.0));
    // (time steps and stamps in double whatever `Real` is; dtr: the step as `Real`)
    let dt: f64 = 0.01;
    let dtr = dt as Real;
    let mut raw: Vec<ImuSample> = Vec::new();
    if fine > 0 {
        // Raw samples at the times t_k = (k - m) h: the true rate and specific force there plus bias and noise.
        // The truth is what the estimator's `predict` integrates from the noise-free, bias-free samples cut at the
        // sample times (the signal between two samples is their mean).
        let h = dt / fine as f64;
        let hr = h as Real;
        let per = steps * fine;
        let m = 5 * fine; // (50 ms of samples before the first frame and after the last)
        let nst = 2 * m + (t_frames.max(1) - 1) * per;
        let tk = |k: usize| (k as f64 - m as f64) * h;
        let (mut wc, mut ac): (Vec<V3>, Vec<V3>) = (Vec::with_capacity(nst + 1), Vec::with_capacity(nst + 1));
        let mut gn: Vec<(V3, V3)> = Vec::with_capacity(nst + 1);
        for k in 0..=nst {
            let (w0, aw0) = signals(tk(k) as Real, rot, excite, fq);
            let a0 = x.r.transpose() * (aw0 - g.grav);
            wc.push(w0 + x.bg);
            ac.push(a0 + x.ba);
            gn.push((d.sg / hr.sqrt() * rng.normal3(), d.sa / hr.sqrt() * rng.normal3()));
            if k >= m && (k - m) % per == 0 && (k - m) / per < t_frames {
                d.truth.push(x);
            }
            if k == nst {
                break;
            }
            let (w1, aw1) = signals(tk(k + 1) as Real, rot, excite, fq);
            let wm = 0.5 * (w0 + w1);
            let r1 = x.r * exp_r(&(wm * hr));
            let a1 = r1.transpose() * (aw1 - g.grav);
            let am = 0.5 * (a0 + a1);
            let mid = x.r * exp_r(&(0.5 * wm * hr));
            let aws = mid * am + g.grav;
            x.p += x.v * hr + 0.5 * aws * hr * hr;
            x.v += aws * hr;
            x.r = r1;
            x.ba += 0.002 * hr.sqrt() * rng.normal3();
            x.bg += 0.0002 * hr.sqrt() * rng.normal3();
        }
        // the stamps are late by td; the accelerometer's value at a stamp is the signal ta earlier
        for k in 0..=nst {
            let u = (k as Real - ta / hr).max(0.0).min(nst as Real);
            let i = (u.floor() as usize).min(nst - 1);
            let fr = u - i as Real;
            let a = (1.0 - fr) * ac[i] + fr * ac[i + 1];
            raw.push(ImuSample { t: tk(k) + td as f64, gyro: (wc[k] + gn[k].0).cast::<f64>(), accel: (a + gn[k].1).cast::<f64>() });
        }
        // the segments of the frames, as a tracks file holds them: cut at zero offsets
        for frame in 0..t_frames {
            let mut packet = Vec::new();
            if frame > 0 {
                let s = slice_samples(&raw, dt * (steps * (frame - 1)) as f64, dt * (steps * frame) as f64, 0.0, 0.0).expect("simulated samples cover the frames");
                packet = s.iter().map(|x| Imu { a: x.accel.cast::<Real>(), w: x.gyro.cast::<Real>(), dt: x.dt }).collect();
            }
            d.imu.push(packet);
        }
    } else {
        for frame in 0..t_frames {
            let mut packet = Vec::new();
            if frame > 0 {
                for step in 0..steps {
                    let t = (((frame - 1) * steps + step) as f64 * dt) as Real;
                    let w = rot * V3::new(0.04 * (0.45 * t).sin(), 0.025 * (0.65 * t).cos(), 0.03 * (0.55 * t).sin());
                    let aw = excite * V3::new(0.12 * (1.6 * fq * t).sin(), 0.08 * (1.2 * fq * t).cos(), 0.03 * (2.0 * fq * t).sin());
                    let mid = x.r * exp_r(&(0.5 * w * dtr));
                    let mut im = Imu { dt, ..Default::default() };
                    im.w = w + x.bg + d.sg / dtr.sqrt() * rng.normal3();
                    im.a = mid.transpose() * (aw - g.grav) + x.ba + d.sa / dtr.sqrt() * rng.normal3();
                    packet.push(im);
                    x.p += x.v * dtr + 0.5 * aw * dtr * dtr;
                    x.v += aw * dtr;
                    x.r *= exp_r(&(w * dtr));
                    x.ba += 0.002 * dtr.sqrt() * rng.normal3();
                    x.bg += 0.0002 * dtr.sqrt() * rng.normal3();
                }
            }
            d.truth.push(x);
            d.imu.push(packet);
        }
    }
    d.obs = vec![Vec::new(); t_frames];
    let (mut lo, mut hi) = match cond {
        "near" => (4.0, 10.0),
        "far" => (40.0, 120.0),
        _ => (8.0, 40.0),
    };
    if let Some(v) = env_str("DEPTH_LO") {
        lo = atof(&v) as Real;
        hi = atof(&env_str("DEPTH_HI").unwrap_or_default()) as Real;
    }
    for k in 0..n {
        let cam = k % ncs;
        let mut start = 0usize;
        let mut len = 1 + rng.uniform(0.0, l as Real) as i32 as usize; // staggered first track
        while start < t_frames {
            len = len.min(t_frames - start);
            let mut p = V3::zeros();
            loop {
                let mut found = false;
                let mut tries = 0;
                while tries < 20000 && !found {
                    let dep = rng.uniform(lo.ln(), hi.ln()).exp();
                    let v = &d.truth[start];
                    // (the arguments of the constructor of `local` are evaluated from the last one)
                    let ly = rng.uniform(-0.45, 0.45) * dep;
                    let lx = rng.uniform(-0.1, 0.1) * dep;
                    let local = V3::new(lx, ly, dep);
                    p = v.p + v.r * d.tc[cam] + v.r * d.rc[cam] * local;
                    if rot == 1.0 {
                        p.z = rng.uniform(0.1, 4.0);
                    }
                    found = true;
                    for i in start..start + len {
                        let vv = &d.truth[i];
                        let q = d.rc[cam].transpose() * (vv.r.transpose() * (p - vv.p) - d.tc[cam]);
                        if (q.x * q.x + q.y * q.y).sqrt().atan2(q.z) > (if kb { 1.25 } else { 1.04 }) {
                            found = false;
                        }
                    }
                    tries += 1;
                }
                if found {
                    break;
                }
                len = (len / 2).max(1); // cannot stay visible: shorten
            }
            let id = d.tracks.len();
            d.tracks.push(TrackT { cam, start, len, p });
            for i in start..start + len {
                let vv = &d.truth[i];
                let q = d.rc[cam].transpose() * (vv.r.transpose() * (p - vv.p) - d.tc[cam]);
                let z = d.cam.project(&q, None);
                let (n0, n1) = (rng.n(), rng.n());
                d.obs[i].push((id, z + V2::new(n0, n1)));
            }
            start += len;
            len = l;
        }
    }
    // Position and yaw are gauge: start them at truth with a tight prior.
    d.initial = d.truth[0];
    let mut tilt = 0.01 * rng.normal3();
    tilt[2] = 0.0;
    d.initial.r = exp_r(&tilt) * d.initial.r;
    d.initial.v += 0.15 * rng.normal3();
    d.p0 = M::zeros(15, 15);
    for i in 0..3 {
        d.p0[(i, i)] = 1e-6;
        d.p0[(6 + i, 6 + i)] = 0.15 * 0.15;
        d.p0[(9 + i, 9 + i)] = 0.08 * 0.08;
        d.p0[(12 + i, 12 + i)] = 0.01 * 0.01;
    }
    let mut sw = M3::from_diagonal(&V3::new(1e-4, 1e-4, 1e-8));
    if let Some(v) = env_str("P0GAUGE") {
        // (diagnostic) a loose prior on the gauge: position and rotation about gravity of the first frame known to
        // this sigma (m, rad) only, so that what the filter holds on them later is its own doing
        let s = atof(&v) as Real;
        for i in 0..3 {
            d.p0[(i, i)] = s * s;
        }
        sw[(2, 2)] = s * s;
    }
    set_s(&mut d.p0, 3, 3, &(d.initial.r.transpose() * sw * d.initial.r));
    (d, raw)
}

/// What the `sim` mode runs on: the simulated data, the frame times, the observations per frame (drawn again with the
/// noise SIMPX) and the last frame of every track.
pub struct SimRun {
    pub d: Data,
    pub stamp: Vec<f64>,
    pub all_obs: Vec<Vec<Ob>>,
    pub last_fr: Vec<i32>,
    /// (SIMFINE) the raw inertial samples
    pub raw: Vec<ImuSample>,
    /// the calibration errors given to the simulated sensors (what the states of calx.rs should find)
    pub truth_cal: CalVals,
}

/// SIMGM, SIMAM (numbers separated by commas or blanks, in 1e-3); Err: a list of the wrong length
pub fn sim_matrices() -> Result<(M3, M3), String> {
    let (mut dg, mut da) = (M3::zeros(), M3::zeros());
    if let Some(v) = env_str("SIMGM") {
        let n = num_list(&v);
        if n.len() != 9 {
            return Err("SIMGM: 9 numbers expected".into());
        }
        for j in 0..9 {
            dg[(j / 3, j % 3)] = 1e-3 * n[j];
        }
    }
    if let Some(v) = env_str("SIMAM") {
        let n = num_list(&v);
        if n.len() != 6 {
            return Err("SIMAM: 6 numbers expected".into());
        }
        for j in 0..6 {
            da[DA_RC[j]] = 1e-3 * n[j];
        }
    }
    Ok((dg, da))
}

pub fn make(g: &mut Inertial, seed: i32, t_frames: usize, np: usize, l: usize, cond: &str) -> SimRun {
    let steps = env("STEPS", 10.0);
    let mut truth_cal = CalVals::default();
    truth_cal.td = 1e-3 * env("SIMTD", 0.0);
    truth_cal.ta = 1e-3 * env("SIMTA", 0.0);
    let fine = env("SIMFINE", 0.0) as i32 as usize;
    if fine == 0 && (truth_cal.td != 0.0 || truth_cal.ta != 0.0) {
        eprintln!("SIMTD, SIMTA need the raw samples (SIMFINE)");
        std::process::exit(1);
    }
    let (mut d, mut raw) = simulate(g, seed, t_frames, np, l, env("KB", 0.0) > 0.0, cond, env("IMUSCALE", 1.0), steps as i32 as usize, env("EXCITE", 1.0), env("SIMROT", 1.0), fine, truth_cal.td, truth_cal.ta);
    g.ba_walk = 0.002;
    g.bg_walk = 0.0002;
    match sim_matrices() {
        Ok((dg, da)) => {
            truth_cal.dg = dg;
            truth_cal.da = da;
            if dg != M3::zeros() || da != M3::zeros() {
                let (ig, ia) = ((M3::identity() + dg).try_inverse().unwrap(), (M3::identity() + da).try_inverse().unwrap());
                for pk in d.imu.iter_mut() {
                    for im in pk.iter_mut() {
                        im.w = ig * im.w;
                        im.a = ia * im.a;
                    }
                }
                let (ig, ia) = (ig.cast::<f64>(), ia.cast::<f64>());
                for s in raw.iter_mut() {
                    s.gyro = ig * s.gyro;
                    s.accel = ia * s.accel;
                }
            }
        }
        Err(m) => {
            eprintln!("{}", m);
            std::process::exit(1);
        }
    }
    // SIMGS, SIMG2, SIMAO, SIMGN, SIMAN=<numbers>: the simulated IMU has these further fields of the RC
    // model (pre::factor: units and order there; non-linearities with CALNLORD orders): its samples are the inverse
    // of the port's compensation of the true signal (angular acceleration from the neighbouring samples)
    {
        let mut ext = [0.0f64; crate::pre::factor::NEXT];
        let mut any = false;
        for (q, (name, first, n)) in crate::pre::factor::EXT_BLOCKS.iter().enumerate() {
            let _ = q;
            if let Some(v) = env_str(&format!("SIM{}", name.to_uppercase())) {
                for (i, x) in num_list(&v).iter().enumerate().take(*n) {
                    ext[first + i] = *x as f64;
                    truth_cal.ext[first + i] = *x;
                    any = any || *x != 0.0;
                }
            }
        }
        if any {
            let ords = (env("CALNLORD", 2.0) as usize).clamp(1, 2);
            let n = raw.len();
            let orig: Vec<(f64, nalgebra::Vector3<f64>, nalgebra::Vector3<f64>)> = raw.iter().map(|s| (s.t, s.gyro, s.accel)).collect();
            for i in 0..n {
                let (i0, i1) = (i.saturating_sub(1), (i + 1).min(n - 1));
                let wd = if i1 > i0 { (orig[i1].1 - orig[i0].1) / (orig[i1].0 - orig[i0].0) } else { nalgebra::Vector3::zeros() };
                let (rw, ra) = crate::pre::factor::distort(&ext, ords, &orig[i].1, &orig[i].2, &wd);
                raw[i].gyro = rw;
                raw[i].accel = ra;
            }
            for pk in d.imu.iter_mut() {
                for im in pk.iter_mut() {
                    let (rw, ra) = crate::pre::factor::distort(&ext, ords, &im.w.cast::<f64>(), &im.a.cast::<f64>(), &nalgebra::Vector3::zeros());
                    im.w = rw.cast::<Real>();
                    im.a = ra.cast::<Real>();
                }
            }
            eprintln!("SIMEXT: the simulated IMU has further fields (RC model) {:?}", ext.iter().enumerate().filter(|(_, x)| **x != 0.0).collect::<Vec<_>>());
        }
    }
    // SIMK<c>: the true intrinsics of camera c minus the factory ones
    let kc0 = sim_kcam();
    let mut kct = kc0.clone();
    let mut kon = [false; crate::MAXCAM];
    for c in 0..crate::MAXCAM {
        if let Some(v) = env_str(&format!("SIMK{}", c)) {
            let kt = kct[c].as_mut().unwrap();
            for (i, x) in num_list(&v).iter().enumerate().take(kt.num_params()) {
                truth_cal.kd[c][i] = *x;
                kt.params_mut()[i] += *x as f64;
                kon[c] = kon[c] || *x != 0.0;
            }
        }
    }
    let mut all_obs: Vec<Vec<Ob>> = vec![Vec::new(); t_frames];
    let mut last_fr = vec![-1i32; d.tracks.len()];
    // pixel noise of the simulation (its own is 1): the observations are drawn again
    let sim_px = env("SIMPX", 1.0);
    let mut gen = Mt19937::new((1000 + seed) as u32);
    let mut nd = Normal::new();
    d.cam.sigma = sim_px;
    // SIMSTEREO=b: only the points of camera 0 are used, and each is also seen by a second camera parallel to it at
    // the baseline b (metres): a stereo rig, where the simulation otherwise has three cameras that share no point
    let stb = env("SIMSTEREO", 0.0);
    if stb > 0.0 {
        d.rc[1] = d.rc[0];
        d.tc[1] = d.tc[0] + d.rc[0] * V3::new(stb, 0.0, 0.0);
    }
    // (RGB, timing.rs) SIMRGB=1: camera 2 is a rolling-shutter camera with its own stamps. Its image is stamped SIMRGBDT
    // ms after the frame (0), the stamp is late by SIMRGBTD ms (0: the time offset), the rows are read over SIMRGBRO
    // ms (5; rows along the second image coordinate, `rsc::sim_row_frac`): the observation is made from the true
    // pose at  frame time + SIMRGBDT - SIMRGBTD + (row fraction) x SIMRGBRO. SIMCAM=<c>: only the points of camera c.
    // (timing.rs) General: camera c's image is stamped SIMCAM<c>_DT ms after the frame, the stamp is late by
    // SIMCAM<c>_TD ms, a rolling shutter (SIMCAM<c>_ROLL=1; default: CAM<c>_SHUTTER) reads its rows over SIMCAM<c>_RO
    // ms; the camera is simulated with its time when one of these is set (camera 2 with SIMRGB=1: SIMRGB*).
    let simrgb = env("SIMRGB", 0.0) > 0.0;
    let only_cam = env("SIMCAM", -1.0) as i32;
    // per camera: (timed, dt, td, ro, rolling)
    let mut stime = [(false, 0.0 as Real, 0.0 as Real, 0.0 as Real, false); crate::MAXCAM];
    for (c, st) in stime.iter_mut().enumerate() {
        if simrgb && c == 2 {
            *st = (true, 1e-3 * env("SIMRGBDT", 0.0), 1e-3 * env("SIMRGBTD", 0.0), 1e-3 * env("SIMRGBRO", 5.0), true);
        } else if ["DT", "TD", "RO", "ROLL"].iter().any(|k| env_str(&format!("SIMCAM{}_{}", c, k)).is_some()) {
            let roll = env(&format!("SIMCAM{}_ROLL", c), if crate::rig::cam_str(c, "SHUTTER").as_deref() == Some("rolling") { 1.0 } else { 0.0 }) > 0.0;
            *st = (true, 1e-3 * env(&format!("SIMCAM{}_DT", c), 0.0), 1e-3 * env(&format!("SIMCAM{}_TD", c), 0.0), if roll { 1e-3 * env(&format!("SIMCAM{}_RO", c), 5.0) } else { 0.0 }, roll);
        }
        if st.0 {
            if fine > 0 {
                eprintln!("SIM: cameras with their own times (SIMRGB, SIMCAM<c>_*) not with SIMFINE");
                std::process::exit(1);
            }
            truth_cal.rs[c] = [st.2, if st.4 { st.3 } else { 1e-3 * 5.0 }];
        }
    }
    let (sim_steps, sim_rot, sim_exc) = (steps as i32 as usize, env("SIMROT", 1.0), env("EXCITE", 1.0));
    let sim_fq = env_str("FREQ").map(|s| atof(&s) as Real).unwrap_or(1.0);
    // the true state tau seconds after frame i (the trajectory of `simulate`: constant rate and acceleration over
    // each 10 ms step)
    let truth_at = |truth: &[Nav], i: usize, tau: Real| -> Nav {
        let mut x = truth[i];
        let (mut rem, mut k) = (tau.abs(), 0usize);
        while rem > 0.0 {
            let dd = rem.min(0.01);
            if tau > 0.0 {
                let (w, aw) = signals(((i * sim_steps + k) as f64 * 0.01) as Real, sim_rot, sim_exc, sim_fq);
                x.p += x.v * dd + 0.5 * aw * dd * dd;
                x.v += aw * dd;
                x.r *= exp_r(&(w * dd));
            } else {
                // (back from the end of the step before)
                let (w, aw) = signals((((i * sim_steps) as f64 - (k + 1) as f64) * 0.01) as Real, sim_rot, sim_exc, sim_fq);
                x.p += -x.v * dd + 0.5 * aw * dd * dd;
                x.v -= aw * dd;
                x.r *= exp_r(&(-w * dd));
            }
            rem -= dd;
            k += 1;
        }
        x
    };
    let mut stamp = Vec::new();
    // (V2(nd(gen), nd(gen)): the second coordinate is drawn first)
    let mut noise = |gen: &mut Mt19937| {
        let y = nd.draw(gen);
        let x = nd.draw(gen);
        V2::new(x as Real, y as Real)
    };
    // the observation of a camera whose intrinsics are not the factory ones: the pixel of the true model, unprojected
    // with the factory model (None: outside one of the models)
    let cam = d.cam;
    let remap = |c: usize, z: V2| -> Option<V2> {
        if !kon[c] {
            return Some(z);
        }
        // (the camera models of srif-models are in double)
        let px = kct[c].as_ref().unwrap().project(&cam.unproject(&z).cast::<f64>())?;
        let ray = kc0[c].as_ref().unwrap().unproject(&px)?;
        if !(ray.z > 1e-6) {
            return None;
        }
        Some(cam.project(&V3::new((ray.x / ray.z) as Real, (ray.y / ray.z) as Real, 1.0), None))
    };
    for i in 0..t_frames {
        stamp.push(0.01 * steps as f64 * i as f64);
        for o in &d.obs[i] {
            let tr = &d.tracks[o.0];
            if stb > 0.0 && tr.cam != 0 {
                continue;
            }
            if only_cam >= 0 && tr.cam as i32 != only_cam {
                continue;
            }
            let vv = &d.truth[i];
            let mut b = Ob { id: o.0 as i32, cam: tr.cam, z: o.1, w: 1.0, gi: NOGZ, pi: crate::pls::NOPLS, rf: crate::timing::NORS, fid: -1, wm: None };
            let mut q = d.rc[b.cam].transpose() * (vv.r.transpose() * (tr.p - vv.p) - d.tc[b.cam]);
            let (timed, rs_dt, rs_td, rs_ro, _) = stime[tr.cam];
            if timed {
                // the true pose at the time of the row the point falls on (the row depends on the pose: iterated)
                let (mut rf, mut tau) = (0.0 as Real, 0.0 as Real);
                for _ in 0..4 {
                    tau = rs_dt - rs_td + rf * rs_ro;
                    let xt = truth_at(&d.truth, i, tau);
                    q = d.rc[b.cam].transpose() * (xt.r.transpose() * (tr.p - xt.p) - d.tc[b.cam]);
                    if !(q.z > 0.2 * q.norm()) {
                        break;
                    }
                    rf = crate::timing::sim_row_frac(&d.cam.project(&q, None), d.cam.sigma);
                }
                // (no inertial samples before the first frame or after the last one)
                if !(q.z > 0.2 * q.norm()) || (i == 0 && tau < 0.0) || (i + 1 == t_frames && tau > 0.0) {
                    continue;
                }
            }
            b.z = d.cam.project(&q, None) + noise(&mut gen);
            if timed {
                // (the row of the measured pixel)
                b.rf = crate::timing::sim_row_frac(&b.z, d.cam.sigma);
            }
            if let Some(z) = remap(b.cam, b.z) {
                b.z = z;
                all_obs[i].push(b);
                last_fr[o.0] = i as i32;
            }
            if stb > 0.0 {
                let q = d.rc[1].transpose() * (vv.r.transpose() * (tr.p - vv.p) - d.tc[1]);
                if q.z > 0.3 * q.norm() {
                    b.cam = 1;
                    b.z = d.cam.project(&q, None) + noise(&mut gen);
                    if let Some(z) = remap(1, b.z) {
                        b.z = z;
                        all_obs[i].push(b);
                    }
                }
            }
        }
    }
    for (c, &(timed, rs_dt, rs_td, _, _)) in stime.iter().enumerate() {
        if !timed {
            continue;
        }
        // the true trajectory over the stamp offset: what ignoring it costs an estimator that sees only this camera
        // (its states are then those of the body at the image's time)
        let dt = rs_dt - rs_td;
        let (mut sp, mut sa, mut sv, mut sw, mut n) = (0.0f64, 0.0f64, 0.0f64, 0.0f64, 0usize);
        for i in 1..t_frames.saturating_sub(1) {
            let x = &d.truth[i];
            let y = truth_at(&d.truth, i, dt);
            sp += f64::from((y.p - x.p).norm_squared());
            sa += f64::from(crate::nav::log_r(&(x.r.transpose() * y.r)).norm_squared());
            sv += f64::from(x.v.norm_squared());
            let (w, _) = signals(((i * sim_steps) as f64 * 0.01) as Real, sim_rot, sim_exc, sim_fq);
            sw += f64::from(w.norm_squared());
            n += 1;
        }
        let nn = n.max(1) as f64;
        eprintln!(
            "{} truth: over the image time {} ms: rms displacement {} m, rms rotation {} mrad; rms speed {} m/s, rms rate {} rad/s",
            if simrgb && c == 2 { "SIMRGB".to_string() } else { format!("SIMCAM{}", c) },
            crate::fmt::g6(1e3 * dt),
            crate::fmt::g6((sp / nn).sqrt() as Real),
            crate::fmt::g6((1e3 * (sa / nn).sqrt()) as Real),
            crate::fmt::g6((sv / nn).sqrt() as Real),
            crate::fmt::g6((sw / nn).sqrt() as Real)
        );
    }
    SimRun { d, stamp, all_obs, last_fr, raw, truth_cal }
}
