//! Simulation of turns made in place (`srif spin <seed> <T frames> <N points>`), for the historical keyrigs
//! (hist.rs): a head-worn stereo rig that stands, walks and turns about the vertical in a field of fixed points, with
//! an IMU whose gyroscope has a scale error (SIMGM, as the `sim` mode). The run is then that of the `sim` mode.
//!
//! Body frame as in sim.rs: z forward (the optical axis of camera 0), x down, y to the side; world z up. A rotation
//! about the vertical is a rotation about the body's x axis: Dg(0,0) is the gyroscope scale about the vertical.
//!
//! Environment:
//!   SPIN       the schedule, a list of segments separated by commas: `s<sec>` stand, `w<sec>` walk (SPINV m/s, the
//!              heading wanders), `t<deg>:<sec>` turn by that angle (signed, about the vertical) in that time, the head
//!              SPINR metres in front of the axis. Repeated until the T frames are filled.
//!              Default: s3,w10,s2,t360:8,s3,w6,s2,t360:8,s2,t-360:8,s3
//!   SPINID     what a point seen again after it was out of view looks like to the estimator:
//!              0 a new point (no re-acquisition); 1 the same identifier, known in advance to come back (the
//!              estimator keeps its block and changes its host as the window moves: the existing mechanism of
//!              tracks with gaps); 2 the same identifier, not known in advance (the point is removed when it is lost
//!              unless HIST keeps it)
//!   SPINFIND   (1) share of the returns that are recognized (the others are new points)
//!   SPINLEN    (0: off) mean length in frames of a track while its point is in view: tracks break at random and go
//!              on as new points
//!   SPINFOV    (1.2 rad) half angle of the cameras; SPINDMIN, SPINDMAX (1, 20 m) distances at which a point is seen
//!   SPINAREA   (25 m) half side of the square of points around the mean position; heights -1.5 .. 4 m
//!   SIMSTEREO  (0.14 m) baseline of camera 1, parallel to camera 0, to its side; SIMPX (0.4) observation noise in
//!              pixels of the 300 px camera of the simulation
//!   SPINSA, SPINSG, SPINBAW, SPINBGW  noise densities and bias walks of the IMU (0.0035, 0.0002, 8.6e-4, 2.2e-5)
//!   SPINLOG    file: one line per frame (see `SpinLog::frame`)
use crate::brk::Brk;
use crate::calx::{CalVals, NOGZ};
use crate::config::{env, env_str};
use crate::consts::PI;
use crate::fmt::g6;
use crate::mat::*;
use crate::nav::*;
use crate::points::*;
use crate::rng::{Mt19937, Normal, Rng};
use crate::sim::SimRun;
use crate::Real;
use std::io::Write;

/// what the estimates are judged against
pub struct SpinTruth {
    /// accumulated heading of the design at every frame (rad)
    pub psi: Vec<Real>,
    /// the turns: first frame, last frame, angle (rad)
    pub turns: Vec<(usize, usize, Real)>,
    /// the true Dg
    pub dg: M3,
}

#[derive(Clone, Copy)]
struct Seg {
    kind: u8,
    dur: Real,
    ang: Real,
}

fn schedule(s: &str) -> Vec<Seg> {
    let mut v = Vec::new();
    for tok in s.split(',') {
        let tok = tok.trim();
        if tok.is_empty() {
            continue;
        }
        let (k, rest) = tok.split_at(1);
        let num = |x: &str| crate::fmt::atof(x) as Real;
        match k {
            "s" => v.push(Seg { kind: 0, dur: num(rest), ang: 0.0 }),
            "w" => v.push(Seg { kind: 1, dur: num(rest), ang: 0.0 }),
            "t" => {
                let mut it = rest.split(':');
                let a = num(it.next().unwrap_or("360"));
                let d = num(it.next().unwrap_or("8"));
                v.push(Seg { kind: 2, dur: d, ang: a * PI / 180.0 });
            }
            _ => {
                eprintln!("SPIN: unknown segment {}", tok);
                std::process::exit(1);
            }
        }
    }
    if v.is_empty() || v.iter().any(|s| !(s.dur > 0.0)) {
        eprintln!("SPIN: empty schedule or a segment without duration");
        std::process::exit(1);
    }
    v
}

fn smooth(x: Real) -> Real {
    let x = x.max(0.0).min(1.0);
    x * x * x * (10.0 - 15.0 * x + 6.0 * x * x)
}

pub fn make(g: &mut Inertial, seed: i32, t_frames: usize, np: usize) -> (SimRun, SpinTruth) {
    let segs = schedule(&env_str("SPIN").unwrap_or_else(|| "s3,w10,s2,t360:8,s3,w6,s2,t360:8,s2,t-360:8,s3".into()));
    let steps = 10usize;
    let dt: f64 = 0.01;
    let dtr = dt as Real;
    let v0 = env("SPINV", 1.2);
    let r_head = env("SPINR", 0.12);
    let fov = env("SPINFOV", 1.2);
    let (dmin, dmax) = (env("SPINDMIN", 1.0), env("SPINDMAX", 20.0));
    let mut d = Data::default();
    d.cam.kb = env("KB", 1.0) > 0.0;
    d.cam.sigma = 1.0;
    d.sa = env("SPINSA", 0.0035);
    d.sg = env("SPINSG", 0.0002);
    g.ba_walk = env("SPINBAW", 8.6e-4);
    g.bg_walk = env("SPINBGW", 2.2e-5);
    let stb = env("SIMSTEREO", 0.14);
    d.rc = [M3::identity(); crate::MAXCAM];
    d.tc = [V3::zeros(); crate::MAXCAM];
    d.tc[0] = V3::new(0.0, -0.5 * stb, 0.05);
    d.tc[1] = V3::new(0.0, 0.5 * stb, 0.05);
    // ---- the design on a grid of 1 ms: heading, speed, position of the axis
    let sub = 10usize;
    let h = dtr / sub as Real;
    let nst = (t_frames.max(1) - 1) * steps; // inertial steps
    let ng = nst * sub + 4 * sub;
    let mut psi = vec![0.0 as Real; ng + 1];
    let mut cx = vec![V3::zeros(); ng + 1];
    let mut spd = vec![0.0 as Real; ng + 1];
    let mut turns: Vec<(usize, usize, Real)> = Vec::new();
    {
        // rates on the grid
        let mut rate = vec![0.0 as Real; ng + 1];
        let (mut si, mut t0) = (0usize, 0.0 as Real);
        let mut k = 0usize;
        while k <= ng {
            let t = k as Real * h;
            while t >= t0 + segs[si % segs.len()].dur {
                t0 += segs[si % segs.len()].dur;
                si += 1;
            }
            let sg = segs[si % segs.len()];
            let tau = t - t0;
            match sg.kind {
                1 => {
                    spd[k] = v0 * smooth(tau / 1.5) * smooth((sg.dur - tau) / 1.5);
                    rate[k] = 0.12 * (0.7 * t).sin() * spd[k] / v0.max(1e-6);
                }
                2 => {
                    rate[k] = sg.ang / sg.dur * (1.0 - (2.0 * PI * tau / sg.dur).cos());
                    if tau == 0.0 || (k > 0 && (t - h) < t0) {
                        let f0 = (t0 / (dtr * steps as Real)).ceil() as usize;
                        let f1 = ((t0 + sg.dur) / (dtr * steps as Real)).floor() as usize;
                        if f1 < t_frames && !turns.iter().any(|x| x.0 == f0) {
                            turns.push((f0, f1, sg.ang));
                        }
                    }
                }
                _ => {}
            }
            k += 1;
        }
        for k in 0..ng {
            psi[k + 1] = psi[k] + 0.5 * (rate[k] + rate[k + 1]) * h;
            let (va, vb) = (spd[k] * V3::new(psi[k].cos(), psi[k].sin(), 0.0), spd[k + 1] * V3::new(psi[k + 1].cos(), psi[k + 1].sin(), 0.0));
            cx[k + 1] = cx[k] + 0.5 * (va + vb) * h;
        }
    }
    let r0 = exp_r(&V3::new(0.0, PI / 2.0, 0.0));
    let att = |k: usize| -> M3 {
        let t = k as Real * h;
        let w = spd[k] / v0.max(1e-6);
        // small tilts of the head (more while walking)
        let tilt = V3::new(0.0, 0.03 * (0.9 * t + 0.3).sin() + 0.02 * w * (11.3 * t).sin(), 0.025 * (0.6 * t + 1.1).sin() + 0.02 * w * (5.65 * t).sin());
        exp_r(&V3::new(0.0, 0.0, psi[k])) * r0 * exp_r(&tilt)
    };
    let pos = |k: usize| -> V3 {
        let t = k as Real * h;
        let w = spd[k] / v0.max(1e-6);
        cx[k] + r_head * V3::new(psi[k].cos(), psi[k].sin(), 0.0) + V3::new(0.015 * (0.8 * t).sin(), 0.015 * (0.5 * t + 0.7).sin(), 1.6 + 0.02 * w * (11.3 * t).sin() + 0.005 * (1.3 * t).sin())
    };
    // ---- the samples and the truth they integrate to
    let mut rng = Rng::new(seed);
    let mut x = Nav::default();
    x.p = pos(0);
    x.r = att(0);
    x.v = (pos(1) - pos(0)) / h;
    d.truth.push(x);
    d.imu.push(Vec::new());
    let mut psi_f = vec![psi[0]];
    for frame in 1..t_frames {
        let mut packet = Vec::with_capacity(steps);
        for step in 0..steps {
            let k = ((frame - 1) * steps + step) * sub;
            // rate: the body rate that takes the design's attitude from the start to the end of the step
            let w = log_r(&(att(k).transpose() * att(k + sub))) / dtr;
            // acceleration of the design at the middle of the step
            let km = k + sub / 2;
            let aw = if km >= 2 { (pos(km + 2) - 2.0 * pos(km) + pos(km - 2)) / (4.0 * h * h) } else { (pos(km + 4) - 2.0 * pos(km + 2) + pos(km)) / (4.0 * h * h) };
            let mid = x.r * exp_r(&(0.5 * w * dtr));
            let mut im = Imu { dt, ..Default::default() };
            im.w = w + x.bg + d.sg / dtr.sqrt() * rng.normal3();
            im.a = mid.transpose() * (aw - g.grav) + x.ba + d.sa / dtr.sqrt() * rng.normal3();
            packet.push(im);
            x.p += x.v * dtr + 0.5 * aw * dtr * dtr;
            x.v += aw * dtr;
            x.r *= exp_r(&(w * dtr));
            x.ba += g.ba_walk * dtr.sqrt() * rng.normal3();
            x.bg += g.bg_walk * dtr.sqrt() * rng.normal3();
        }
        d.truth.push(x);
        d.imu.push(packet);
        psi_f.push(psi[frame * steps * sub]);
    }
    // ---- the gyroscope and accelerometer matrices of the simulated IMU (SIMGM, SIMAM)
    let mut truth_cal = CalVals::default();
    match crate::sim::sim_matrices() {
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
            }
        }
        Err(m) => {
            eprintln!("{}", m);
            std::process::exit(1);
        }
    }
    // ---- the points: uniform in a square around the mean position
    let area = env("SPINAREA", 25.0);
    let mut mean = V3::zeros();
    for t in &d.truth {
        mean += t.p / t_frames.max(1) as Real;
    }
    let mut pts: Vec<V3> = Vec::with_capacity(np);
    for _ in 0..np {
        let z = rng.uniform(-1.5, 4.0);
        let y = rng.uniform(-area, area);
        let xx = rng.uniform(-area, area);
        pts.push(V3::new(mean.x + xx, mean.y + y, z));
    }
    let sees = |c: usize, v: &Nav, p: &V3| -> Option<V3> {
        let q = d.rc[c].transpose() * (v.r.transpose() * (p - v.p) - d.tc[c]);
        let n = q.norm();
        if n > dmin && n < dmax && (q.x * q.x + q.y * q.y).sqrt().atan2(q.z) < fov {
            Some(q)
        } else {
            None
        }
    };
    // ---- tracks and observations
    let id_mode = env("SPINID", 2.0) as i32;
    let find = env("SPINFIND", 1.0);
    let mean_len = env("SPINLEN", 0.0);
    let sim_px = env("SIMPX", 0.4);
    d.cam.sigma = sim_px;
    let mut gen = Mt19937::new((1000 + seed) as u32);
    let mut nd = Normal::new();
    let mut noise = |gen: &mut Mt19937| {
        let y = nd.draw(gen);
        let x = nd.draw(gen);
        V2::new(x as Real, y as Real)
    };
    // SIMK<c>: the true intrinsics of camera c minus the factory ones (sim.rs): the observation is the pixel of the
    // true model unprojected with the factory model
    let kc0 = crate::calx::sim_kcam();
    let mut kct = kc0.clone();
    let mut kon = [false; crate::MAXCAM];
    for c in 0..3 {
        if let Some(v) = env_str(&format!("SIMK{}", c)) {
            let kt = kct[c].as_mut().unwrap();
            for (i, x) in crate::calx::num_list(&v).iter().enumerate().take(kt.num_params()) {
                truth_cal.kd[c][i] = *x;
                kt.params_mut()[i] += *x as f64;
                kon[c] = kon[c] || *x != 0.0;
            }
        }
    }
    let cam = d.cam;
    let remap = |c: usize, z: V2| -> Option<V2> {
        if !kon[c] {
            return Some(z);
        }
        let px = kct[c].as_ref().unwrap().project(&cam.unproject(&z).cast::<f64>())?;
        let ray = kc0[c].as_ref().unwrap().unproject(&px)?;
        if !(ray.z > 1e-6) {
            return None;
        }
        Some(cam.project(&V3::new((ray.x / ray.z) as Real, (ray.y / ray.z) as Real, 1.0), None))
    };
    let mut all_obs: Vec<Vec<Ob>> = vec![Vec::new(); t_frames];
    let mut last_fr: Vec<i32> = Vec::new();
    let (mut n_ret, mut n_rec) = (0, 0);
    for p in &pts {
        let mut base: i32 = -1; // the identifier of the point's first track
        let mut cur: i32 = -1;
        let mut first_done = false;
        for i in 0..t_frames {
            let v = &d.truth[i];
            let q0 = match sees(0, v, p) {
                Some(q) => q,
                None => {
                    if cur >= 0 {
                        first_done = true;
                    }
                    cur = -1;
                    continue;
                }
            };
            let broke = cur >= 0 && mean_len > 0.0 && rng.uniform(0.0, 1.0) < 1.0 / mean_len;
            if cur < 0 || broke {
                // a new track: the point's own identifier when it comes back into view and is recognized
                let back = cur < 0 && base >= 0;
                if back {
                    n_ret += 1;
                }
                if back && id_mode > 0 && rng.uniform(0.0, 1.0) < find {
                    cur = base;
                    n_rec += 1;
                } else {
                    cur = d.tracks.len() as i32;
                    d.tracks.push(TrackT { cam: 0, start: i, len: 0, p: *p });
                    last_fr.push(-1);
                    if base < 0 {
                        base = cur;
                    }
                }
            }
            let c = cur as usize;
            d.tracks[c].len += 1;
            // (SPINID=2: the estimator does not know that the point comes back: its last frame is that of its
            //  first time in view)
            if !(id_mode == 2 && cur == base && first_done) {
                last_fr[c] = i as i32;
            }
            let mut b = Ob { id: cur, cam: 0, z: d.cam.project(&q0, None) + noise(&mut gen), w: 1.0, gi: NOGZ, pi: crate::pls::NOPLS, rf: crate::timing::NORS, fid: -1, wm: None };
            if let Some(z) = remap(0, b.z) {
                b.z = z;
                all_obs[i].push(b);
            }
            if stb > 0.0 {
                if let Some(q1) = sees(1, v, p) {
                    b.cam = 1;
                    b.z = d.cam.project(&q1, None) + noise(&mut gen);
                    if let Some(z) = remap(1, b.z) {
                        b.z = z;
                        all_obs[i].push(b);
                    }
                }
            }
        }
    }
    let mean_obs = all_obs.iter().map(|o| o.len()).sum::<usize>() as f64 / t_frames.max(1) as f64;
    eprintln!(
        "spin: {} frames, {} points, {} tracks, {} observations per frame; returns into view {} (recognized {}), SPINID {}; turns {}",
        t_frames,
        np,
        d.tracks.len(),
        g6(mean_obs),
        n_ret,
        n_rec,
        id_mode,
        turns.iter().map(|t| format!("{}..{} {} deg", t.0, t.1, g6(t.2 * 180.0 / PI))).collect::<Vec<_>>().join(", ")
    );
    // ---- the first state and its prior (as sim.rs: position and yaw are gauge, tight)
    d.initial = d.truth[0];
    let mut tilt = 0.01 * rng.normal3();
    tilt[2] = 0.0;
    d.initial.r = exp_r(&tilt) * d.initial.r;
    d.initial.v += 0.05 * rng.normal3();
    d.p0 = M::zeros(15, 15);
    for i in 0..3 {
        d.p0[(i, i)] = 1e-6;
        d.p0[(6 + i, 6 + i)] = 0.05 * 0.05;
        d.p0[(9 + i, 9 + i)] = 0.08 * 0.08;
        d.p0[(12 + i, 12 + i)] = 0.01 * 0.01;
    }
    let sw = M3::from_diagonal(&V3::new(1e-4, 1e-4, 1e-8));
    set_s(&mut d.p0, 3, 3, &(d.initial.r.transpose() * sw * d.initial.r));
    let stamp: Vec<f64> = (0..t_frames).map(|i| dt * steps as f64 * i as f64).collect();
    d.obs = vec![Vec::new(); t_frames];
    let st = SpinTruth { psi: psi_f, turns, dg: truth_cal.dg };
    (SimRun { d, stamp, all_obs, last_fr, raw: Vec::new(), truth_cal }, st)
}

/// The per-frame log of a `spin` run and its summary.
pub struct SpinLog {
    log: Option<std::io::BufWriter<std::fs::File>>,
    /// per frame: heading error (rad, estimate minus truth about the vertical), scale estimate, its sd, position error
    rows: Vec<[f64; 5]>,
}
impl SpinLog {
    pub fn new(st: Option<&SpinTruth>) -> Self {
        let mut log = if st.is_some() { env_str("SPINLOG").and_then(|v| std::fs::File::create(v).ok()).map(std::io::BufWriter::new) } else { None };
        if let Some(l) = log.as_mut() {
            let _ = writeln!(l, "# frame t heading_true_deg heading_err_mrad pos_err_m scale_vert_est_1e-3 scale_vert_sd_1e-3 scale_vert_true_1e-3 bg_vert_err_1e-5 keyrigs points_of_keyrigs K tilt_err_mrad");
        }
        SpinLog { log, rows: Vec::new() }
    }
    /// the gyroscope scale about the vertical (the body's x axis): estimate and standard deviation
    fn scale(e: &Brk, cal_sd: &[Real]) -> (f64, f64) {
        let c = e.w.x.cal_gm;
        if c < 0 {
            return (0.0, 0.0);
        }
        (f64::from(e.w.x.v.dg[(0, 0)]), cal_sd.get(c as usize).map(|v| f64::from(*v)).unwrap_or(0.0))
    }
    pub fn frame(&mut self, e: &Brk, st: &SpinTruth, i: usize, x: &Nav, truth: &Nav, cal_sd: &[Real]) {
        // attitude error as a rotation in the world: R_est = exp(err) R_true
        let err = log_r(&(x.r * truth.r.transpose()));
        let (s, sd) = SpinLog::scale(e, cal_sd);
        let pe = f64::from((x.p - truth.p).norm());
        let tilt = f64::from((err.x * err.x + err.y * err.y).sqrt());
        self.rows.push([f64::from(err.z), s, sd, pe, tilt]);
        if let Some(l) = self.log.as_mut() {
            let nk = e.w.hist.n_alive();
            let nph = e.pt.values().filter(|p| p.hh >= 0).count();
            let _ = writeln!(
                l,
                "{} {:.2} {:.3} {:.4} {:.4} {:.4} {:.4} {:.4} {:.3} {} {} {} {:.4}",
                i,
                0.1 * i as f64,
                f64::from(st.psi[i]) * 180.0 / std::f64::consts::PI,
                1e3 * f64::from(err.z),
                pe,
                1e3 * s,
                1e3 * sd,
                1e3 * f64::from(st.dg[(0, 0)]),
                1e5 * f64::from(x.bg.x - truth.bg.x),
                nk,
                nph,
                e.w.k,
                1e3 * tilt
            );
        }
    }
    pub fn done(&mut self, e: &Brk, st: &SpinTruth, cal_sd: &[Real]) {
        if let Some(l) = self.log.as_mut() {
            let _ = l.flush();
        }
        let n = self.rows.len();
        if n == 0 {
            return;
        }
        let tru = 1e3 * f64::from(st.dg[(0, 0)]);
        let mut s = String::new();
        for (k, t) in st.turns.iter().enumerate() {
            // (2 s after the turn; the heading error across the turn: after minus before)
            let (a, b) = (t.0.saturating_sub(5).min(n - 1), (t.1 + 20).min(n - 1));
            s.push_str(&format!(
                " | turn {} ({} deg, frames {}..{}): heading error across it {} mrad, scale after it {} (sd {})",
                k + 1,
                g6(f64::from(t.2) * 180.0 / std::f64::consts::PI),
                t.0,
                t.1,
                g6(1e3 * (self.rows[b][0] - self.rows[a][0])),
                g6(1e3 * self.rows[b][1]),
                g6(1e3 * self.rows[b][2])
            ));
        }
        let (se, sd) = SpinLog::scale(e, cal_sd);
        let rms = |c: usize| -> f64 {
            let v: Vec<f64> = self.rows.iter().skip(100).map(|r| r[c] * r[c]).collect();
            (v.iter().sum::<f64>() / v.len().max(1) as f64).sqrt()
        };
        println!(
            "spin: gyroscope scale about the vertical (1e-3) truth {} estimate {} sd {} error {} ({} sd); heading error at the end {} mrad, position error {} m; from frame 100: tilt rms {} mrad heading rms {} mrad position rms {} m{}",
            g6(tru),
            g6(1e3 * se),
            g6(1e3 * sd),
            g6(1e3 * se - tru),
            g6(if sd > 0.0 { (1e3 * se - tru) / (1e3 * sd) } else { 0.0 }),
            g6(1e3 * self.rows[n - 1][0]),
            g6(self.rows[n - 1][3]),
            g6(1e3 * rms(4)),
            g6(1e3 * rms(0)),
            g6(rms(3)),
            s
        );
    }
}
