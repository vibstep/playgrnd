//! Calibration: the camera extrinsics as dense variables.
//!
//! Extrinsics as dense variables with a factory prior and a random walk: CAL = any of r0 t0 r1 t1 (rotation, position
//! of camera k in the body; Rc = Rc0 exp(theta), tc = tc0 + tau). Diagonal priors CALROT (mrad; CALROT1 for camera 1),
//! CALTR (mm), walks CALROTRW (mrad per sqrt(s)), CALTRRW (mm per sqrt(s)); defaults as fast.cpp. CALFEM<k>=<file>
//! (needs r<k>t<k>): full 6x6 prior and walk covariances of [theta; tau] of camera k, as written by
//! tools/fem_prior.py from the deformation modes of the glasses frame (cal/fem_cam0.txt: the left camera across the
//! bridge; cal/fem_cam1.txt: the right camera, on the same part as the IMU).
//! CALSET=<file> (lines: t th0 ta0 th1 ta1, 13 numbers; one line = constant): extrinsics taken from the file. Without
//! CAL they are imposed at every frame (interpolated in time); with CAL the first line replaces the factory values.
//! STATELOG=<file>: per frame t, theta0 tau0 theta1 tau1 (deviations from the factory extrinsics), ba, bg.
use crate::Real;
use crate::brk::Brk;
use crate::config::{env, env_str};
use crate::fmt::{atof, row};
use crate::mat::*;
use crate::nav::exp_r;
use crate::points::Data;
use crate::prof::Tic;
use crate::qr::*;

/// numbers of a text line (as `while (ss >> x)`: up to the first token that is not a number)
fn numbers(ln: &str) -> Vec<f64> {
    let mut v = Vec::new();
    for t in ln.split_whitespace() {
        match t.parse::<f64>() {
            Ok(x) => v.push(x),
            Err(_) => {
                // (a stream reads a numeric prefix and then fails)
                let x = atof(t);
                if t.starts_with(|c: char| c.is_ascii_digit() || c == '-' || c == '+' || c == '.') && (x != 0.0 || t.starts_with('0')) {
                    v.push(x);
                }
                break;
            }
        }
    }
    v
}

/// the lines of CALSET
#[derive(Default)]
pub struct CalSet {
    /// (as read: in double)
    pub rows: Vec<Vec<f64>>,
}
impl CalSet {
    /// Err(exit code) when the file holds no usable line
    pub fn from_env() -> Result<CalSet, i32> {
        let mut cs = CalSet::default();
        if let Some(v) = env_str("CALSET") {
            let txt = std::fs::read_to_string(&v).unwrap_or_default();
            for ln in txt.lines() {
                if ln.is_empty() || ln.starts_with('#') {
                    continue;
                }
                let r = numbers(ln);
                if r.len() == 13 {
                    cs.rows.push(r);
                }
            }
            if cs.rows.is_empty() {
                eprintln!("CALSET: no line of 13 numbers in {}", v);
                return Err(1);
            }
            eprintln!("CALSET: {} lines from {}", cs.rows.len(), v);
        }
        Ok(cs)
    }
    pub fn is_empty(&self) -> bool {
        self.rows.is_empty()
    }
    /// the line at time t (interpolated)
    pub fn at(&self, t: f64) -> Vec<Real> {
        let cs = &self.rows;
        let mut r = cs[0].clone();
        if cs.len() > 1 {
            let mut k = 1;
            while k + 1 < cs.len() && cs[k][0] < t {
                k += 1;
            }
            let a = ((t - cs[k - 1][0]) / (cs[k][0] - cs[k - 1][0]).max(1e-9)).min(1.0).max(0.0);
            for j in 0..13 {
                r[j] = (1.0 - a) * cs[k - 1][j] + a * cs[k][j];
            }
        }
        r.iter().map(|&x| x as Real).collect()
    }
    /// extrinsics from a line: as new factory values (prior) or as the current values
    pub fn apply(e: &mut Brk, d: &Data, r: &[Real], prior: bool) {
        for k in 0..2 {
            let th = V3::new(r[1 + 6 * k], r[2 + 6 * k], r[3 + 6 * k]);
            let ta = V3::new(r[4 + 6 * k], r[5 + 6 * k], r[6 + 6 * k]);
            if prior {
                e.w.rc[k] = d.rc[k] * exp_r(&th);
                e.w.rc0[k] = e.w.rc[k];
                e.w.tc[k] = d.tc[k] + ta;
                e.w.tc0[k] = e.w.tc[k];
            } else {
                e.w.rc[k] = e.w.rc0[k] * exp_r(&th);
                e.w.tc[k] = e.w.tc0[k] + ta;
            }
        }
    }
}

/// CAL, CALFEM0/1 (and the first line of CALSET as factory values): the calibration variables, their priors and walks.
/// Err(exit code) on a configuration that brk.cpp refuses.
pub fn setup(e: &mut Brk, d: &Data, cal_set: &CalSet, sim: bool) -> Result<(), i32> {
    let s = match env_str("CAL") {
        Some(s) => s,
        // (CONS without CAL is refused there)
        None => return crate::cons::setup(e),
    };
    let (mut sg, mut rw) = (Vec::new(), Vec::new());
    // the extrinsics of every camera of the rig (r<k> t<k>; with RGB=1: r2 t2 of its RGB camera). Priors: cameras
    // 0, 1 CALROT (CALROT1), CALTR; cameras 2 ..: CALROT2 (5 mrad), CALTR2 (1 mm); CAM<k>_ROTSIG / CAM<k>_TRSIG override
    let ncal = if e.w.tm.on || e.w.tm.n > 3 || crate::rig::any_cam_key() { e.w.tm.n } else { e.w.tm.n.min(2) };
    for k in 0..ncal {
        for tr in 0..2 {
            let key = format!("{}{}", if tr == 1 { "t" } else { "r" }, k);
            if s.contains(&key) {
                if tr == 1 {
                    e.w.cal_t[k] = e.w.k as i32;
                } else {
                    e.w.cal_col[k] = e.w.k as i32;
                }
                e.add_cols(3);
                e.w.n_cal += 3;
                for _ in 0..3 {
                    let dflt = if k >= 2 {
                        if tr == 1 {
                            env("CALTR2", 1.0)
                        } else {
                            env("CALROT2", 5.0)
                        }
                    } else if tr == 1 {
                        env("CALTR", 0.4)
                    } else if k == 1 {
                        env("CALROT1", env("CALROT", 3.49))
                    } else {
                        env("CALROT", 3.49)
                    };
                    sg.push(1e-3 * crate::rig::cam_num(k, if tr == 1 { "TRSIG" } else { "ROTSIG" }, dflt));
                    // (CALROTRW<k>, experimental, cross-camera study of 2026-12-14: the rotation walk of one camera's
                    // extrinsics, e.g. a slow relative rotation of the frame's two halves: the body IMU is on the
                    // right camera's side, so the bending is in cameras 0 and 2; unset: the common CALROTRW, bit for
                    // bit)
                    let rot_rw = env(&format!("CALROTRW{}", k), env("CALROTRW", 3.16e-3));
                    rw.push(if tr == 1 { 1e-3 * env("CALTRRW", 1.75e-2) } else { 1e-3 * rot_rw });
                }
            }
        }
    }
    // the blocks behind the extrinsics: camera intrinsics, IMU matrices, time offsets (calx.rs)
    crate::calx::setup(e, &s, &mut sg, &mut rw, sim)?;
    e.w.x.sg0 = sg.clone();
    e.w.x.rw0 = rw.clone();
    let nc = e.w.n_cal;
    e.w.cal_w = M::zeros(nc, nc);
    for a in 0..nc {
        e.rx[(a, a)] = 1.0 / sg[a];
        e.w.cal_w[(a, a)] = if rw[a] > 0.0 { 1.0 / rw[a] } else { 1e12 };
    }
    // CALHOLD=<s> (0: off): the states of calx.rs stay at their factory values (prior sigma / 1000) for the first s
    // seconds, then get the uncertainty of their priors (as CALRESET): the start of a recording is not theirs to fit
    let hold = env("CALHOLD", 0.0);
    if hold > 0.0 {
        for a in 0..nc {
            if e.w.x.value(a).is_some() {
                e.rx[(a, a)] = 1e3 / sg[a];
            }
        }
        e.w.x.reset_s = hold;
    }
    // (srif-cal) the calibration start: CALMEAN, CALPIN, CALOPEN, CALFCPL, CALHOLDBG, CALMEANHOLD, CALXCOV (calx.rs)
    crate::calx::setup_start(e, &sg, &rw)?;
    for k in 0..2 {
        let v = match env_str(if k == 1 { "CALFEM1" } else { "CALFEM0" }) {
            Some(v) => v,
            None => continue,
        };
        if e.w.cal_col[k] < 0 || e.w.cal_t[k] != e.w.cal_col[k] + 3 {
            eprintln!("CALFEM{} needs r{}t{} in CAL", k, k, k);
            return Err(1);
        }
        let txt = std::fs::read_to_string(&v).unwrap_or_default();
        let mut num = Vec::new();
        for ln in txt.lines() {
            if ln.is_empty() || ln.starts_with('#') {
                continue;
            }
            num.extend(numbers(ln));
        }
        if num.len() != 72 {
            eprintln!("CALFEM{}: {} does not hold two 6x6 matrices", k, v);
            return Err(1);
        }
        let (mut p, mut q) = (M::zeros(6, 6), M::zeros(6, 6));
        for j in 0..36 {
            p[(j / 6, j % 6)] = num[j] as Real;
            q[(j / 6, j % 6)] = num[36 + j] as Real;
        }
        let c = e.w.cal_col[k] as usize;
        set_blk(&mut e.rx, c, c, &whiten(&p)); // rows L^-1 c ~ N(0, I)
        set_blk(&mut e.w.cal_w, c, c, &whiten(&q));
        let ps: Vec<Real> = (0..6).map(|i| 1e3 * p[(i, i)].sqrt()).collect();
        let qs: Vec<Real> = (0..6).map(|i| 1e6 * q[(i, i)].sqrt()).collect();
        eprintln!("CALFEM{}: prior sigma (mrad, mm) {} | walk (urad, um per sqrt(s)) {}", k, row(&ps, 6), row(&qs, 6));
    }
    if e.w.cfg.lift && (e.w.cal_t[0] >= 0 || e.w.cal_t[1] >= 0) {
        eprintln!("CAL: the camera positions (t0, t1) are not supported with lifted points (LIFT)");
        return Err(1);
    }
    if !cal_set.is_empty() {
        CalSet::apply(e, d, &cal_set.rows[0].iter().map(|&x| x as Real).collect::<Vec<Real>>(), true);
    }
    // (CONS, cons.rs) which of these columns are considered states
    crate::cons::setup(e)?;
    Ok(())
}

impl Brk {
    /// Random walk of the calibration (first nCal dense columns): a new copy c' with rows calW (c' - c) / sqrt(dt), the
    /// old copy eliminated from the dense rows (exact). calW is diagonal (1 / sigma per sqrt(second)) or, for a camera
    /// with CALFEM, the inverse square root of the 6x6 walk covariance of its extrinsics. The point blocks keep their
    /// columns, now on c' (the walk over a point's life is far below what the point knows of c).
    pub fn cal_walk(&mut self, dt: Real) {
        let _t = Tic::new("b:calwalk");
        let (nc, k) = (self.w.n_cal, self.w.k);
        if nc == 0 || self.w.cal_w.nrows() != nc || !(dt > 0.0) {
            return;
        }
        let _t1 = Tic::new("b:cw:stack");
        let mut s = M::zeros(k + nc, k + nc + 1); // columns [c | c' | rest | rhs]
        set_blk_from(&mut s, 0, 0, &self.rx, 0, 0, k, nc);
        set_blk_from(&mut s, 0, 2 * nc, &self.rx, 0, nc, k, k - nc);
        s.view_mut((0, k + nc), (k, 1)).copy_from(&self.dx);
        let sq = dt.sqrt();
        // (CALOPEN) while the states of calx.rs open up, their walk rows are those of `w_open`
        let cw = if self.w.x.open_now && self.w.x.w_open.nrows() == nc { &self.w.x.w_open } else { &self.w.cal_w };
        for j in 0..nc {
            for i in 0..nc {
                let v = cw[(i, j)];
                s[(k + i, j)] = -v / sq;
                s[(k + i, nc + j)] = v / sq;
            }
        }
        drop(_t1);
        // (RTS, rts.rs) the calibration record of this step: the old copy given the new one and the rest
        if self.rts.on {
            self.rts_cal(&s, crate::rts::SUB_WALK);
        }
        if crate::inglog8::on() {
            self.ing8_cal(0, dt as f64, &M::from_fn(nc, nc, |i, j| s[(k + i, nc + j)]));
        }
        let _t2 = Tic::new("b:cw:qr1");
        let piv = partial_qr(&mut s, nc, crate::prec!(1e-11, 1e-5));
        drop(_t2);
        let _t3 = Tic::new("b:cw:qr2");
        let mut r = blk(&s, piv, nc, k + nc - piv, k + 1);
        tri_qr_in_place(&mut r);
        drop(_t3);
        let _t4 = Tic::new("b:cw:out");
        self.rx = M::zeros(k, k);
        self.dx = V::zeros(k);
        let rr = r.nrows().min(k);
        set_blk_from(&mut self.rx, 0, 0, &r, 0, 0, rr, k);
        for i in 0..rr {
            self.dx[i] = r[(i, k)];
        }
    }
}
