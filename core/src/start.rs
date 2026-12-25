//! The start of a run: diagnostics of the first frames and the switches of the start procedure. Everything
//! here is off by default; with the switches off the estimator computes what it computes without them.
//!
//!   STDIAG=n     (diagnostic, changes nothing) one line "STD ..." per frame for the first n frames
//!   INITIT=n, INITITS=s (3)   n Gauss-Newton iterations per solve at most during the first s seconds (config.rs)
//!   INITGATE=x   (GATEMODE=1) the gate of the newest frame during the first INITITS seconds (negative: none)
//!   VINIT=n      the velocity of the first frame from the points with a stereo depth there (`vel_init`), tried at
//!                each of the next n frames until it succeeds; the prior of the first frame is centred on it
//!   PHSTART=s    the photometric front end starts s seconds after the run (corner tracks alone before)
//!   VIA=k        visual-inertial alignment of the first k + 1 frames (`via`): no solve, no gate and no photometric
//!                front end before; velocity and tilt of the first frame from the tracks and the inertial samples
//!   VIAT=s       grace time of the start (with VIA): when the alignment is refused at every attempt from one first
//!                frame the run starts again VIABASE (10) frames later, while that still ends within s seconds of
//!                the original first frame (main.rs); no pose is written before the first solved frame
//!   VIASN, STARTWARN, DIVV   the restarts of a start that runs away, the late-start warning and the restart after
//!                a divergence (main.rs, restart.rs)
//!   STILL=1      the prior of the first state by a stillness test on the first inertial samples (`still_test`; io.rs):
//!                still: VEL0, TILT0 as given; moving (or not clearly still): VEL0M (2 m/s), TILT0M (0.05 rad).
//!                STILLWIN (0.5 s), STILLG (0.2 rad/s: largest angular rate), STILLA (0.3 m/s2: standard deviation of
//!                the accelerometer vector)
//!   INITV, INITVB, INITQ, INITBA, INITBG   (diagnostic, io.rs) parts of the initial state from the environment
//!   START=n      the run starts at frame n of the tracks file (attitude from the inertial samples around it: `att_at`);
//!                the frames before it get poses by inertial integration backwards (`back_fill`) from the estimate
//!                that frame n has when the start-up window is full (trajectory lines with 0 observations)
use crate::brk::Brk;
use crate::fmt::g6;
use crate::mat::*;
use crate::nav::*;
use rayon::prelude::*;
use crate::points::*;
use crate::Real;

impl Brk {
    /// STDIAG: the state of the window after the solve (and the gate) of the newest frame. Reads only.
    pub fn start_diag(&self) {
        let w = &self.w;
        let cfg = &w.cfg;
        let back = w.fr.back().unwrap();
        let nraw = w.fr.iter().filter(|f| !f.blk).count();
        let (mut n_all, mut n_act, mut n_prob, mut n_rows, mut n_st, mut n_new_adm) = (0, 0, 0, 0, 0, 0);
        let mut rho: Vec<Real> = Vec::new();
        let (mut vis, mut n_obs, mut n_big, mut n_hub, mut n_behind) = (0.0f64, 0, 0, 0, 0);
        let (mut vis_new, mut n_new) = (0.0f64, 0);
        let nf = w.fr.len();
        for p in self.pt.values() {
            n_all += 1;
            if cfg.prob > 0 && !p.adm {
                n_prob += 1;
            }
            if p.a.nrows() > 0 {
                n_rows += 1;
            }
            if !p.act {
                continue;
            }
            n_act += 1;
            rho.push(p.f[2]);
            let mut last = usize::MAX;
            let mut st = false;
            let mut first_fi = usize::MAX;
            for rf in &p.refs {
                if rf.fi == last {
                    st = true;
                }
                last = rf.fi;
                first_fi = first_fi.min(rf.fi);
                let f = &w.fr[rf.fi];
                match w.obs_r(&f.x, &f.obs[rf.oi], p, &p.f) {
                    Some(r) => {
                        let n = r.norm();
                        vis += f64::from(w.hub(n));
                        n_big += (n > 3.5) as usize;
                        n_hub += (n > cfg.huber) as usize;
                        if rf.fi + 1 == nf {
                            vis_new += f64::from(n * n);
                            n_new += 1;
                        }
                    }
                    None => n_behind += 1,
                }
                n_obs += 1;
            }
            n_st += st as usize;
            // (admitted within the last three frames and without rows: the newcomers of the solve)
            if p.a.nrows() == 0 && first_fi != usize::MAX && nf - first_fi <= 3 {
                n_new_adm += 1;
            }
        }
        rho.sort_by(|a, b| a.partial_cmp(b).unwrap());
        let q = |f: f64| if rho.is_empty() { 0.0 } else { rho[((rho.len() - 1) as f64 * f) as usize] };
        let dl = w.dense_delta();
        let c_dense = f64::from(0.5 * (&self.rx * &dl - &self.dx).norm_squared());
        let (mut c_imu, mut imu_max, mut imu_new) = (0.0f64, 0.0f64, 0.0f64);
        for i in 1..nf {
            if w.fr[i].imu.is_empty() {
                continue;
            }
            let c = f64::from(0.5 * w.imu_res(&w.fr[i - 1], &w.fr[i]).norm_squared());
            c_imu += c;
            imu_max = imu_max.max(c);
            if i + 1 == nf {
                imu_new = c;
            }
        }
        // the first frame against its prior (while it is in the window)
        let f0 = &w.fr[0];
        let first = if f0.t == w.x.t_first {
            let d = boxminus(&f0.x, &w.initial);
            let linv = crate::qr::whiten(&w.p0);
            let dv = V::from_column_slice(d.as_slice());
            let chi2 = (&linv * &dv).norm_squared();
            // tilt: the part of the rotation that moves the vertical
            let up0 = w.initial.r.transpose() * V3::new(0.0, 0.0, 1.0);
            let up1 = f0.x.r.transpose() * V3::new(0.0, 0.0, 1.0);
            let tilt = up0.dot(&up1).clamp(-1.0, 1.0).acos().to_degrees();
            format!(
                "x0: chi2 {} tilt {} dv {} dba {} dbg {}",
                g6(chi2),
                g6(tilt),
                g6(V3::new(d[6], d[7], d[8]).norm()),
                g6(V3::new(d[9], d[10], d[11]).norm()),
                g6(V3::new(d[12], d[13], d[14]).norm())
            )
        } else {
            "x0: gone".to_string()
        };
        eprintln!(
            "STD f {} t {} win {} raw {} K {} | pts {} act {} prob {} rows {} stereo {} newcomers {} rho q10 {} med {} q90 {} | cost dense {} imu {} (max {} newest {}) vis {} nobs {} >huber {} >3.5 {} behind {} newest rms {} | {} | new: v {} ba {} bg {} | rej {} gate {} it {}",
            back.id,
            g6(back.t - w.x.t_first),
            nf,
            nraw,
            w.k,
            n_all,
            n_act,
            n_prob,
            n_rows,
            n_st,
            n_new_adm,
            g6(q(0.1)),
            g6(q(0.5)),
            g6(q(0.9)),
            g6(c_dense),
            g6(c_imu),
            g6(imu_max),
            g6(imu_new),
            g6(vis),
            n_obs,
            n_hub,
            n_big,
            n_behind,
            g6(if n_new > 0 { (vis_new / n_new as f64).sqrt() } else { 0.0 }),
            first,
            g6(back.x.v.norm()),
            g6(back.x.ba.norm()),
            g6(back.x.bg.norm()),
            self.st.n_rej,
            self.st.n_gate,
            self.st.n_iter
        );
    }
}

/// STILL: the inertial samples of the first `win` seconds after the start (the packets of the frames that follow the
/// first one): still when the largest angular rate is below `g_max` and the standard deviation of the accelerometer
/// vector (root of the summed variances of its components) is below `a_sd`. Returns (still, largest rate, sd).
/// (VIAHAND) What a segment lost mid-run hands to the starts after it: its last kept state dead-reckoned by the
/// inertial samples to the start's first frame gives the velocity in the body frame `vb` (m/s) with the standard
/// deviation `sd` (it grows with the time since that state). main gives it to the start only when it says that the
/// device moves faster than a person walks (|vb| - 2 sd above VIAVMAX): on a vehicle the start's own tests (no
/// start faster than a person, VIAVMAX; little parallax and quiet samples mean rest) do not hold, and a start in the
/// frame of the vehicle's inside must not be taken. With it the start
///   - is never 'at rest' (the alignment goes on, and at the end of the grace time `via_fallback` takes `vb`);
///   - accepts a candidate up to |vb| + 2 sd fast instead of VIAVMAX;
///   - accepts or keeps a candidate only if its body velocity lies within 3 sd + VIAHANDREL (0.2) x |vb| of `vb`.
#[derive(Clone, Copy, Debug)]
pub struct Hand {
    pub vb: V3,
    pub sd: Real,
}

pub fn still_test(imu: &[Vec<Imu>], win: f64, g_max: Real, a_sd: Real) -> (bool, Real, Real) {
    let mut t = 0.0f64;
    let (mut gm, mut n) = (0.0 as Real, 0usize);
    let (mut s1, mut s2) = (V3::zeros(), V3::zeros());
    'all: for pk in imu.iter().skip(1) {
        for im in pk {
            if t >= win {
                break 'all;
            }
            gm = gm.max(im.w.norm());
            s1 += im.a;
            s2 += im.a.component_mul(&im.a);
            n += 1;
            t += im.dt;
        }
    }
    if n < 10 {
        return (false, gm, 0.0);
    }
    let nf = n as Real;
    let var = s2 / nf - (s1 / nf).component_mul(&(s1 / nf));
    let sd = (var[0] + var[1] + var[2]).max(0.0).sqrt();
    (gm < g_max && sd < a_sd, gm, sd)
}

/// the rotation body -> world (z up) that puts the specific force `am` on the vertical; the heading as the tracker
/// chooses it (klt.rs `att_from_acc`)
pub fn att_from_acc(am: &V3) -> M3 {
    let zb = am.normalize();
    let mut xb = V3::new(0.0, 1.0, 0.0).cross(&zb);
    if !(xb.norm() > 0.1) {
        xb = V3::new(1.0, 0.0, 0.0).cross(&zb);
    }
    let xb = xb.normalize();
    let yb = zb.cross(&xb);
    M3::from_rows(&[xb.transpose(), yb.transpose(), zb.transpose()])
}

/// START: the attitude at frame `n` from the accelerometer samples of [-before, +after] seconds around it, each
/// rotated into the body frame of frame n with the gyro (the tracker's init-att; `imu[i]`: the samples between frame
/// i - 1 and frame i)
pub fn att_at(imu: &[Vec<Imu>], n: usize, before: f64, after: f64) -> M3 {
    let mut sum = V3::zeros();
    let mut cnt = 0usize;
    let mut r = M3::identity(); // body(t) -> body(frame n), forward in time
    let mut t = 0.0f64;
    'fw: for pk in imu.iter().skip(n + 1) {
        for im in pk {
            if t >= after {
                break 'fw;
            }
            sum += r * im.a;
            cnt += 1;
            r *= exp_r(&(im.w * im.dt as Real));
            t += im.dt;
        }
    }
    r = M3::identity();
    t = 0.0;
    'bw: for k in (1..=n.min(imu.len().saturating_sub(1))).rev() {
        for im in imu[k].iter().rev() {
            if t >= before {
                break 'bw;
            }
            r *= exp_r(&(-im.w * im.dt as Real));
            sum += r * im.a;
            cnt += 1;
            t += im.dt;
        }
    }
    if cnt == 0 || !(sum.norm() > 0.0) {
        return M3::identity();
    }
    att_from_acc(&(sum / cnt as Real))
}

/// START: the states of the frames before frame `n` by inertial integration backwards from the state `x` of frame n
/// (the exact inverse of `predict`, sample by sample, biases constant): element i is the state of frame i, i < n.
pub fn back_fill(g: &Inertial, imu: &[Vec<Imu>], n: usize, x: &Nav) -> Vec<Nav> {
    let mut out = vec![*x; n];
    let mut x = *x;
    for k in (1..=n).rev() {
        for im in imu[k].iter().rev() {
            let dt = im.dt as Real;
            let (w, a) = (im.w - x.bg, im.a - x.ba);
            let r0 = x.r * exp_r(&(-w * dt));
            let mid = r0 * exp_r(&(0.5 * w * dt));
            let aw = mid * a + g.grav;
            let v0 = x.v - aw * dt;
            x.p -= v0 * dt + 0.5 * aw * dt * dt;
            x.v = v0;
            x.r = r0;
        }
        out[k - 1] = x;
    }
    out
}

impl Brk {
    /// VINIT: the velocity of the first frame from the points that two cameras saw in it (their distance is known
    /// from that frame alone) and their observations in the frames since. The frames after the first were predicted
    /// from it with the inertial samples; a change dv of its velocity moves frame j by dv (t_j - t_0), attitudes and
    /// the points stay: three unknowns, Gauss-Newton with the Huber weights of the solve from dv = 0. Accepted when at
    /// least VINITMIN observations fit (residual below 3.5) and they are more than half, and the standard deviation
    /// of dv is below VINITSD in every direction. Then every frame of the window is moved, and the first frame's
    /// linearization point too (its prior is now centred on the new velocity, with the same covariance).
    pub fn vel_init(&mut self) -> bool {
        let w = &self.w;
        let t0 = w.fr[0].t;
        let id0 = w.fr[0].id;
        let mut items: Vec<(usize, usize, &Pt)> = Vec::new();
        for p in self.pt.values() {
            if !p.act || !p.tri || p.a.nrows() > 0 || p.host != id0 {
                continue;
            }
            if p.refs.iter().filter(|r| r.fi == 0).count() < 2 {
                continue;
            }
            for rf in &p.refs {
                if rf.fi >= 1 {
                    items.push((rf.fi, rf.oi, p));
                }
            }
        }
        let back_id = w.fr.back().unwrap().id;
        if items.len() < w.cfg.v_init_min {
            eprintln!("VINIT frame {}: {} observations of stereo points: not tried", back_id, items.len());
            return false;
        }
        let hub = w.cfg.huber;
        let eval = |dv: &V3, hg: Option<&mut (M3, V3)>| -> (f64, usize) {
            let mut c = 0.0f64;
            let mut n_in = 0usize;
            let (mut h, mut g) = (M3::zeros(), V3::zeros());
            let mut jac = ObsJac::zeros();
            let want = hg.is_some();
            for (fi, oi, p) in &items {
                let f = &w.fr[*fi];
                let dt = (f.t - t0) as Real;
                let mut x = f.x;
                x.p += dv * dt;
                let r = match w.obs_res(&x, &f.obs[*oi], p, &p.f, false, if want { JX } else { 0 }, Some(&mut jac)) {
                    Some(r) => r,
                    None => {
                        c += f64::from(w.hub(10.0));
                        continue;
                    }
                };
                let n = r.norm();
                c += f64::from(w.hub(n));
                n_in += (n <= 3.5) as usize;
                if want {
                    let wgt = if hub > 0.0 && n > hub { hub / n } else { 1.0 };
                    let j: nalgebra::SMatrix<Real, 2, 3> = jac.jx.fixed_view::<2, 3>(0, 0) * dt;
                    h += wgt * j.transpose() * j;
                    g += wgt * j.transpose() * r;
                }
            }
            if let Some(o) = hg {
                *o = (h, g);
            }
            (c, n_in)
        };
        let mut dv = V3::zeros();
        let (c_start, n_start) = eval(&dv, None);
        let mut c_now = c_start;
        let mut h_last = M3::zeros();
        for _ in 0..20 {
            let mut hg = (M3::zeros(), V3::zeros());
            eval(&dv, Some(&mut hg));
            h_last = hg.0;
            let hd = hg.0 + M3::identity() * 1e-9;
            let step = match hd.try_inverse() {
                Some(hi) => -(hi * hg.1),
                None => break,
            };
            // (backtracking on the robust cost)
            let mut a = 1.0;
            let mut ok = false;
            for _ in 0..6 {
                let (c, _) = eval(&(dv + step * a), None);
                if c < c_now {
                    dv += step * a;
                    c_now = c;
                    ok = true;
                    break;
                }
                a *= 0.5;
            }
            if !ok || (step * a).norm() < 1e-4 {
                break;
            }
        }
        let (_, n_in) = eval(&dv, None);
        let sd = match (h_last + M3::identity() * 1e-12).try_inverse() {
            Some(c) => c.symmetric_eigenvalues().max().max(0.0).sqrt(),
            None => Real::INFINITY,
        };
        let good = n_in >= w.cfg.v_init_min && 2 * n_in > items.len() && sd < w.cfg.v_init_sd && dv.norm().is_finite();
        eprintln!(
            "VINIT frame {}: {} observations of stereo points, fitting before {} after {}, cost {} -> {}, dv {} {} {} (|dv| {} m/s, sd {}): {}",
            back_id,
            items.len(),
            n_start,
            n_in,
            g6(c_start),
            g6(c_now),
            g6(dv[0]),
            g6(dv[1]),
            g6(dv[2]),
            g6(dv.norm()),
            g6(sd),
            if good { "accepted" } else { "refused" }
        );
        if !good {
            return false;
        }
        for f in self.w.fr.iter_mut() {
            let dt = (f.t - t0) as Real;
            f.x.v += dv;
            f.x.p += dv * dt;
        }
        self.w.fr[0].lin.v += dv;
        true
    }
}

/// VIA: a track at its best inverse distance for the present frames, its observations in the frames up to `fmax`
/// only: the Huber cost of the solve (no cap per observation: a wrong velocity must keep its gradient), from a
/// search over the inverse distance (`grid`) or from the present value, then Gauss-Newton on it. The inverse
/// distance is left in the point. A track whose cost exceeds that of 1000 sigma per observation counts that much
/// and no more (`capped`). With `res`: the residuals, two numbers per observation up to `fmax` (zeros behind the camera).
fn via_depth(w: &Win, p: &mut Pt, fmax: usize, grid: bool, res: Option<&mut Vec<Real>>) -> (f64, bool) {
    let hub = w.cfg.huber;
    let behind = w.hub(40.0);
    let eval = |p: &Pt, rho: Real, gh: Option<&mut (Real, Real)>| -> Real {
        let mut c = 0.0;
        let want = gh.is_some();
        let (mut gs, mut hs) = (0.0, 0.0);
        let mut jac = ObsJac::zeros();
        for rf in &p.refs {
            if rf.fi > fmax {
                continue;
            }
            let f = &w.fr[rf.fi];
            match w.obs_res(&f.x, &f.obs[rf.oi], p, &V3::new(p.f[0], p.f[1], rho), false, if want { JF } else { 0 }, Some(&mut jac)) {
                Some(r) => {
                    let n = r.norm();
                    c += w.hub(n);
                    if want {
                        let wg = if hub > 0.0 && n > hub { hub / n } else { 1.0 };
                        let j2 = V2::new(jac.jf[(0, 2)], jac.jf[(1, 2)]);
                        gs += wg * j2.dot(&r);
                        hs += wg * j2.norm_squared();
                    }
                }
                None => c += behind,
            }
        }
        if let Some(o) = gh {
            *o = (gs, hs);
        }
        c
    };
    let mut rb = p.f[2];
    let mut best = eval(p, rb, None);
    if grid {
        let mut rho = 0.003;
        while rho < 8.0 {
            let c = eval(p, rho, None);
            if c < best {
                best = c;
                rb = rho;
            }
            rho *= 1.35;
        }
    }
    for _ in 0..5 {
        let mut gh = (0.0, 0.0);
        eval(p, rb, Some(&mut gh));
        if !(gh.1 > crate::prec!(1e-12, 1e-6)) {
            break;
        }
        let rn = (1e-3 as Real).max(w.cfg.rho_max.min(rb - gh.0 / gh.1));
        let c = eval(p, rn, None);
        if c >= best {
            break;
        }
        best = c;
        rb = rn;
    }
    p.f[2] = rb;
    // (the cap of a whole track: 1000 sigma per observation, i.e. none in practice: with a cap at 40 sigma the tracks
    //  that a tilt error of 3 degrees moves by 30 px after one second had no weight, and the tilt did not move)
    let n_obs = p.refs.iter().filter(|r| r.fi <= fmax).count();
    let cap = n_obs as Real * w.hub(1000.0);
    if let Some(out) = res {
        for rf in &p.refs {
            if rf.fi > fmax {
                continue;
            }
            let f = &w.fr[rf.fi];
            match w.obs_r(&f.x, &f.obs[rf.oi], p, &p.f) {
                Some(r) => {
                    out.push(r[0]);
                    out.push(r[1]);
                }
                None => {
                    out.push(0.0);
                    out.push(0.0);
                }
            }
        }
    }
    (f64::from(best.min(cap)), best >= cap)
}

impl Brk {
    /// VIA: the frames of the window from the state of the first one: velocity `v0`, the header's attitude turned
    /// by the small rotation (tau_x, tau_y, 0) in the world, the rest as the header; every later frame predicted
    /// from the one before with its inertial samples.
    fn via_set(&mut self, v0: &V3, tau: &V2) {
        let mut x = self.w.initial;
        x.r = exp_r(&V3::new(tau[0], tau[1], 0.0)) * x.r;
        x.v = *v0;
        self.w.fr[0].x = x;
        for j in 1..self.w.fr.len() {
            let prev = self.w.fr[j - 1].x;
            let xj = predict(&self.w.g, &prev, &self.w.imu_c(&self.w.fr[j].imu), 0.0, 0.0, None);
            self.w.fr[j].x = xj;
        }
        // the chart of every point without rows turns with its host: its direction was fixed in the world when it
        // was made, from the attitude its host had then (a tilt change would otherwise cost 4 px per mrad)
        let w = &self.w;
        for p in self.pt.values_mut() {
            if p.a.nrows() == 0 && p.hi >= 0 && (p.hi as usize) < w.fr.len() {
                let h = &w.fr[p.hi as usize].x;
                p.ra = h.r * w.rc[p.hcam];
                p.ca = h.p + h.r * w.tc[p.hcam];
            }
        }
    }
    /// VIA: the cost of the tracks `ids` for the present frames (observations up to frame `fmax`), every track at
    /// its best inverse distance; with `res` the residuals and, per residual, whether its track counts (not capped)
    fn via_cost(&mut self, ids: &[i32], fmax: usize, grid: bool, res: Option<&mut (Vec<Real>, Vec<bool>)>) -> f64 {
        let w = &self.w;
        let mut ps = Brk::select_mut(&mut self.pt, ids);
        match res {
            None => ps.par_iter_mut().with_min_len(8).map(|p| via_depth(w, p, fmax, grid, None).0).sum::<f64>(),
            Some(out) => {
                let v: Vec<(f64, bool, Vec<Real>)> = ps
                    .par_iter_mut()
                    .with_min_len(8)
                    .map(|p| {
                        let mut r = Vec::new();
                        let (c, capped) = via_depth(w, p, fmax, grid, Some(&mut r));
                        (c, capped, r)
                    })
                    .collect();
                out.0.clear();
                out.1.clear();
                let mut c = 0.0;
                for (ci, capped, r) in v {
                    c += ci;
                    out.1.extend(std::iter::repeat(!capped).take(r.len()));
                    out.0.extend_from_slice(&r);
                }
                c
            }
        }
    }
    /// VIA: Gauss-Newton on the entries k0..np of th = (v0, tilt) (np = 3: v0 only; k0 = 3: tilt only) for the tracks `ids` and the observations up to
    /// frame `fmax`: numerical Jacobian of the residuals at their re-fitted distances, Huber weights fixed during an
    /// iteration, a step kept only if the cost decreases. Returns the cost, the iterations, the covariance.
    fn via_gn(&mut self, ids: &[i32], fmax: usize, th: &mut [Real; 5], k0: usize, np: usize, dbg: bool) -> (f64, usize, nalgebra::SMatrix<Real, 5, 5>) {
        let hub = self.w.cfg.huber;
        let set = |e: &mut Brk, th: &[Real; 5]| e.via_set(&V3::new(th[0], th[1], th[2]), &V2::new(th[3], th[4]));
        // (last stage) priors: the tilt of the header is right to VIATILT0 (0.05 rad), the speed is VIAVEL0 (2 m/s)
        // at most or so: when nothing accelerates, scale and tilt trade against each other and these decide
        let (wv, wt_) = if np == 5 {
            (1.0 / (crate::config::env("VIAVEL0", 2.0) as f64).powi(2), 1.0 / (crate::config::env("VIATILT0", 0.05) as f64).powi(2))
        } else {
            (0.0, 0.0)
        };
        let pen = |th: &[Real; 5]| -> f64 {
            0.5 * wv * f64::from(th[0] * th[0] + th[1] * th[1] + th[2] * th[2]) + 0.5 * wt_ * f64::from(th[3] * th[3] + th[4] * th[4])
        };
        set(self, th);
        let mut r0 = (Vec::new(), Vec::new());
        let mut c_now = self.via_cost(ids, fmax, true, Some(&mut r0)) + pen(th);
        let hs = [0.01, 0.01, 0.01, 1e-3, 1e-3];
        let mut cov = nalgebra::SMatrix::<Real, 5, 5>::identity() * 1e6;
        let mut n_it = 0;
        for _ in 0..25 {
            n_it += 1;
            let keep: Vec<V3> = Brk::select_mut(&mut self.pt, ids).iter().map(|p| p.f).collect();
            let m = r0.0.len();
            // weights of the iteration: Huber on the norm of each observation's residual, zero for capped tracks
            let mut wt = vec![0.0 as Real; m];
            for i in (0..m).step_by(2) {
                let n = (r0.0[i] * r0.0[i] + r0.0[i + 1] * r0.0[i + 1]).sqrt();
                let wg = if !r0.1[i] {
                    0.0
                } else if hub > 0.0 && n > hub {
                    hub / n
                } else {
                    1.0
                };
                wt[i] = wg;
                wt[i + 1] = wg;
            }
            let mut jt = vec![vec![0.0 as Real; m]; 5];
            for k in k0..np {
                let mut t2 = *th;
                t2[k] += hs[k];
                set(self, &t2);
                let mut r1 = (Vec::new(), Vec::new());
                self.via_cost(ids, fmax, false, Some(&mut r1));
                for i in 0..m.min(r1.0.len()) {
                    jt[k][i] = (r1.0[i] - r0.0[i]) / hs[k];
                }
                for (p, f) in Brk::select_mut(&mut self.pt, ids).into_iter().zip(&keep) {
                    p.f = *f;
                }
            }
            let mut h = nalgebra::SMatrix::<Real, 5, 5>::identity();
            let mut g = nalgebra::SVector::<Real, 5>::zeros();
            for a in k0..np {
                for b in a..np {
                    let mut s = 0.0;
                    for i in 0..m {
                        s += wt[i] * jt[a][i] * jt[b][i];
                    }
                    h[(a, b)] = s;
                    h[(b, a)] = s;
                }
                let mut s = 0.0;
                for i in 0..m {
                    s += wt[i] * jt[a][i] * r0.0[i];
                }
                g[a] = s;
            }
            if np == 5 {
                for a in k0..3 {
                    h[(a, a)] += wv as Real;
                    g[a] += wv as Real * th[a];
                }
                for a in 3..5 {
                    h[(a, a)] += wt_ as Real;
                    g[a] += wt_ as Real * th[a];
                }
            }
            for a in k0..np {
                h[(a, a)] += 1e-6;
            }
            let step = match h.try_inverse() {
                Some(hi) => {
                    cov = hi;
                    -(hi * g)
                }
                None => break,
            };
            let mut al = 1.0;
            let mut moved = false;
            for _ in 0..6 {
                let mut t2 = *th;
                for k in k0..np {
                    t2[k] += al * step[k];
                }
                set(self, &t2);
                let mut r1 = (Vec::new(), Vec::new());
                let c = self.via_cost(ids, fmax, false, Some(&mut r1)) + pen(&t2);
                if c < c_now && r1.0.len() == m {
                    *th = t2;
                    c_now = c;
                    r0 = r1;
                    moved = true;
                    break;
                }
                for (p, f) in Brk::select_mut(&mut self.pt, ids).into_iter().zip(&keep) {
                    p.f = *f;
                }
                al *= 0.4;
            }
            if dbg {
                eprintln!("VIADBG   gn fmax {} it {} cost {} th {} {} {} tilt {} {} step {} x {}", fmax, n_it, g6(c_now), g6(th[0]), g6(th[1]), g6(th[2]), g6(th[3]), g6(th[4]), g6(step.norm()), g6(if moved { al } else { 0.0 }));
            }
            if !moved || (al * step).norm() < 1e-3 {
                break;
            }
        }
        set(self, th);
        (c_now, n_it, cov)
    }
    /// VIA: visual-inertial alignment of the first frames. Nothing was solved yet: the frames of the window are the
    /// first one (the header's state) and its inertial predictions. Given the velocity v0 and the tilt of the first
    /// frame the inertial samples give every frame, and every track its best distance: the cost of the tracks is a
    /// function of five numbers.
    ///   1. direction: the observations of the first frames (0.4 s: the scale does not matter yet, a tilt error
    ///      neither): at rest and 1 m/s in 26 directions, then Gauss-Newton on v0 from the best;
    ///   2. speed and tilt: all the frames; candidates = speeds along that direction (and at rest) x tilt changes
    ///      of the header up to 9 degrees, on a subset of the tracks; then Gauss-Newton on v0 and tilt from the
    ///      best candidate at rest and from the best of all (the one from rest is kept unless the other is better
    ///      by VIAOCC, 5 %), with priors on speed (VIAVEL0, 2 m/s) and tilt change (VIATILT0, 0.05 rad).
    /// Refused when the scale is not determined (VIASCALE, 20 %: the cost at 0.6 and 1.6 times the speed, tilt
    /// optimized again, is not that much worse), unless this is the last attempt (`last`).
    /// Given up for good when the solution uses too little parallax (VIAPAR, 0.03 rad: median over the tracks of
    /// inverse distance times camera displacement): the run then starts at rest as without VIA.
    /// Accepted when the tracks fit (VIAFIT, 6: median over the tracks of the rms residual per observation, in
    /// sigmas; the corner tracks give 3 at the true state); then the frames are left at the result, the points at their distances, and the linearization point
    /// of the first frame's velocity (the centre of its prior) at v0. Otherwise everything is put back.
    pub fn via(&mut self, last: bool) -> bool {
        let t_all = std::time::Instant::now();
        let dbg = crate::config::env_set("VIADBG");
        self.build_refs_f(false);
        let nf = self.w.fr.len();
        let back_id = self.w.fr.back().unwrap().id;
        let f_a = 4.min(nf - 1);
        // tracks with observations in three frames or more (ids_a: within the first frames)
        let (mut ids, mut ids_a): (Vec<i32>, Vec<i32>) = (Vec::new(), Vec::new());
        for (id, p) in self.pt.iter() {
            if p.a.nrows() > 0 || p.refs.len() < 3 {
                continue;
            }
            let (mut n, mut na, mut last) = (0, 0, usize::MAX);
            for rf in &p.refs {
                if rf.fi != last {
                    n += 1;
                    na += (rf.fi <= f_a) as usize;
                    last = rf.fi;
                }
            }
            if n >= 3 {
                ids.push(*id);
            }
            if na >= 3 {
                ids_a.push(*id);
            }
        }
        let saved_x: Vec<Nav> = self.w.fr.iter().map(|f| f.x).collect();
        let saved_f: Vec<(V3, M3, V3)> = self.pt.values().map(|p| (p.f, p.ra, p.ca)).collect();
        let give_up = |e: &mut Brk, why: &str| -> bool {
            for (f, x) in e.w.fr.iter_mut().zip(&saved_x) {
                f.x = *x;
            }
            for (p, s) in e.pt.values_mut().zip(&saved_f) {
                p.f = s.0;
                p.ra = s.1;
                p.ca = s.2;
            }
            e.build_refs();
            eprintln!("VIA frame {} ({} frames, {} tracks): {}", back_id, nf, ids.len(), why);
            false
        };
        if ids.len() < 20 || ids_a.len() < 20 {
            if last && crate::config::env("VIARULE", 0.0) > 0.0 {
                // the grace time is over: the fallback of the new rule
                give_up(self, "too few tracks");
                let quiet = self.via_inertial().1 < crate::config::env("VIAQUIET", 1.2);
                return self.via_fallback(&ids, quiet, back_id);
            }
            return give_up(self, "too few tracks");
        }
        // 1. direction, from the first frames
        let zero2 = V2::zeros();
        if dbg {
            // (the header's own velocity: with INITVB / INITQ the truth)
            let vh = self.w.initial.v;
            self.via_set(&vh, &zero2);
            let ca = self.via_cost(&ids_a, f_a, true, None);
            let cb = self.via_cost(&ids, nf - 1, true, None);
            eprintln!("VIADBG cost at the header's state (|v| {}): first frames {} all frames {}", g6(vh.norm()), g6(ca), g6(cb));
        }
        self.via_set(&V3::zeros(), &zero2);
        let c_rest_a = self.via_cost(&ids_a, f_a, true, None);
        let (mut best_c, mut best_v) = (c_rest_a, V3::zeros());
        for a in -1i32..=1 {
            for b in -1i32..=1 {
                for c in -1i32..=1 {
                    if a == 0 && b == 0 && c == 0 {
                        continue;
                    }
                    let v = V3::new(a as Real, b as Real, c as Real).normalize();
                    self.via_set(&v, &zero2);
                    let cst = self.via_cost(&ids_a, f_a, true, None);
                    if cst < best_c {
                        best_c = cst;
                        best_v = v;
                    }
                }
            }
        }
        let mut th = [best_v[0], best_v[1], best_v[2], 0.0, 0.0];
        let (c_a, _, _) = self.via_gn(&ids_a, f_a, &mut th, 0, 3, dbg);
        let v_a = V3::new(th[0], th[1], th[2]);
        if dbg {
            eprintln!("VIADBG stage 1: {} tracks, frames 0..{}: cost at rest {} best candidate {} ({} {} {}) after GN {}: v {} {} {}", ids_a.len(), f_a, g6(c_rest_a), g6(best_c), g6(best_v[0]), g6(best_v[1]), g6(best_v[2]), g6(c_a), g6(v_a[0]), g6(v_a[1]), g6(v_a[2]));
        }
        // 2. speed and tilt: all frames; candidates = speeds along the direction (0: at rest) x tilt changes of the
        //    header (0, and 4, 8 degrees in 6 directions), on at most about 60 of the tracks
        let fm = nf - 1;
        self.via_set(&V3::zeros(), &zero2);
        let c_rest = self.via_cost(&ids, fm, true, None);
        let ids_s: Vec<i32> = ids.iter().step_by(ids.len() / 60 + 1).copied().collect();
        let mut tilts: Vec<V2> = vec![V2::zeros()];
        for mag in [4.0f64, 8.0] {
            for k in 0..6 {
                let az = std::f64::consts::FRAC_PI_3 * k as f64;
                tilts.push(V2::new((mag.to_radians() * az.cos()) as Real, (mag.to_radians() * az.sin()) as Real));
            }
        }
        let mut speeds: Vec<Real> = vec![0.0];
        let d = if v_a.norm() > 1e-3 { v_a.normalize() } else { V3::zeros() };
        if v_a.norm() > 1e-3 {
            speeds.extend_from_slice(&[0.15, 0.4, 0.8, 1.2, 1.6, 2.0, 2.6]);
            speeds.push(v_a.norm());
        }
        // (best at rest, best of all)
        let (mut br, mut bc): ((f64, V2), (f64, V3, V2)) = ((f64::INFINITY, zero2), (f64::INFINITY, V3::zeros(), zero2));
        for tau in &tilts {
            for sp in &speeds {
                let v = d * *sp;
                self.via_set(&v, tau);
                let cst = self.via_cost(&ids_s, fm, true, None);
                if *sp == 0.0 && cst < br.0 {
                    br = (cst, *tau);
                }
                if cst < bc.0 {
                    bc = (cst, v, *tau);
                }
            }
        }
        let best_c = bc.0;
        if dbg {
            eprintln!("VIADBG stage 2: {} candidates on {} tracks: best at rest cost {} tilt {} {}; best of all cost {} speed {} tilt {} {}", tilts.len() * speeds.len(), ids_s.len(), g6(br.0), g6(br.1[0]), g6(br.1[1]), g6(bc.0), g6(bc.1.norm()), g6(bc.2[0]), g6(bc.2[1]));
        }
        // Gauss-Newton from the best candidate at rest and from the best of all; the one from rest is kept unless
        // the other is better by VIAOCC (5 %)
        let mut th_r = [0.0, 0.0, 0.0, br.1[0], br.1[1]];
        let (c_r, n_r, cov_r) = self.via_gn(&ids, fm, &mut th_r, 0, 5, dbg);
        let mut th = [bc.1[0], bc.1[1], bc.1[2], bc.2[0], bc.2[1]];
        let (mut c_fin, mut n_it, mut cov) = (c_r, n_r, cov_r);
        let mut from_rest = true;
        if bc.1.norm() > 0.0 {
            let (c_c, n_c, cov_c) = self.via_gn(&ids, fm, &mut th, 0, 5, dbg);
            if c_c < c_r * (1.0 - f64::from(crate::config::env("VIAOCC", 0.05))) {
                c_fin = c_c;
                n_it = n_c;
                cov = cov_c;
                from_rest = false;
            }
            if dbg {
                eprintln!("VIADBG last stage: from rest cost {} |v| {}; from the candidate cost {} |v| {}", g6(c_r), g6(V3::new(th_r[0], th_r[1], th_r[2]).norm()), g6(c_c), g6(V3::new(th[0], th[1], th[2]).norm()));
            }
        }
        if from_rest {
            th = th_r;
        }
        // the scale test: other speeds along the same direction, the tilt optimized again: is the cost any worse?
        let mut scale_ratio = f64::INFINITY;
        for round in 0..3 {
            scale_ratio = f64::INFINITY;
            let v0 = V3::new(th[0], th[1], th[2]);
            let alts: Vec<V3> = if v0.norm() > 0.1 {
                vec![v0 * 0.6, v0 * 1.6]
            } else if d.norm() > 0.0 {
                vec![d * 0.5]
            } else {
                Vec::new()
            };
            let mut better: Option<(f64, [Real; 5])> = None;
            for va in alts {
                let mut t2 = [va[0], va[1], va[2], th[3], th[4]];
                let (c_alt, _, _) = self.via_gn(&ids, fm, &mut t2, 3, 5, false);
                scale_ratio = scale_ratio.min(c_alt / c_fin.max(1e-9));
                if dbg {
                    eprintln!("VIADBG scale test: speed {} cost {} (solution {})", g6(va.norm()), g6(c_alt), g6(c_fin));
                }
                if c_alt < c_fin && better.map_or(true, |b| c_alt < b.0) {
                    better = Some((c_alt, t2));
                }
            }
            // (another speed fits better: the minimization had not ended; on from there)
            match better {
                Some((_, t2)) if round < 2 => {
                    th = t2;
                    let (c2, n2, cov2) = self.via_gn(&ids, fm, &mut th, 0, 5, dbg);
                    c_fin = c2;
                    n_it += n2;
                    cov = cov2;
                }
                _ => break,
            }
        }
        // (VIADIAG / VIARULE) what the new rule decides with, computed before the frames are set to the
        // solution: the cost at zero velocity with the tilt optimized (the hypothesis 'at rest', which 'cost at
        // rest' is not: that one keeps the header's tilt), the inertial samples of the frames (largest angular
        // rate, sd of the accelerometer vector), the tracks seen by both cameras
        let rule = crate::config::env("VIARULE", 0.0) > 0.0;
        let diag = crate::config::env_set("VIADIAG");
        let (mut c_rest2, mut g_max, mut a_sd, mut n_stereo) = (f64::NAN, 0.0 as Real, 0.0 as Real, 0usize);
        if diag {
            let mut t2 = [0.0, 0.0, 0.0, br.1[0], br.1[1]];
            let (c2, _, _) = self.via_gn(&ids, fm, &mut t2, 3, 5, false);
            c_rest2 = c2;
            let w = &self.w;
            for p in Brk::select_mut(&mut self.pt, &ids) {
                let c0 = w.fr[p.refs[0].fi].obs[p.refs[0].oi].cam;
                n_stereo += p.refs.iter().any(|rf| w.fr[rf.fi].obs[rf.oi].cam != c0) as usize;
            }
        }
        if diag || rule {
            let (g, a) = self.via_inertial();
            g_max = g;
            a_sd = a;
        }
        self.via_set(&V3::new(th[0], th[1], th[2]), &V2::new(th[3], th[4]));
        self.via_cost(&ids, fm, true, None);
        // the fit: per track the rms residual per observation; their median
        let mut r = (Vec::new(), Vec::new());
        self.via_cost(&ids, fm, false, Some(&mut r));
        let mut fit: Vec<Real> = Vec::new();
        {
            let ps = Brk::select_mut(&mut self.pt, &ids);
            let mut k = 0;
            for p in ps {
                let n = p.refs.len();
                let mut s = 0.0;
                for i in 0..2 * n {
                    s += r.0[k + i] * r.0[k + i];
                }
                k += 2 * n;
                fit.push((s / n.max(1) as Real).sqrt());
            }
        }
        fit.sort_by(|a, b| a.partial_cmp(b).unwrap());
        let fit_med = fit[fit.len() / 2];
        let cv = nalgebra::SMatrix::<Real, 3, 3>::from_fn(|a, b| cov[(a, b)]);
        let sd = cv.symmetric_eigenvalues().max().max(0.0).sqrt();
        let v0 = V3::new(th[0], th[1], th[2]);
        let r0m = self.w.fr[0].x.r;
        let (vb, ub) = (r0m.transpose() * v0, r0m.transpose() * V3::new(0.0, 0.0, 1.0));
        let msg = format!(
            "cost at rest {} best candidate {} final {} ({}), v0 {} {} {} (|v0| {} m/s, formal sd {}), tilt change {} deg, fit {} sigma (median track), {} iterations, {} ms; body: v {} {} {} up {} {} {}",
            g6(c_rest),
            g6(best_c),
            g6(c_fin),
            if from_rest { "from rest" } else { "from the candidate" },
            g6(v0[0]),
            g6(v0[1]),
            g6(v0[2]),
            g6(v0.norm()),
            g6(sd),
            g6((th[3] * th[3] + th[4] * th[4]).sqrt().to_degrees()),
            g6(fit_med),
            n_it,
            g6(t_all.elapsed().as_secs_f64() * 1e3),
            g6(vb[0]),
            g6(vb[1]),
            g6(vb[2]),
            g6(ub[0]),
            g6(ub[1]),
            g6(ub[2])
        );
        // the parallax the solution uses: per track its inverse distance times the distance between the cameras of
        // its first and last frame; the median over the tracks (rad)
        let mut par: Vec<Real> = Vec::new();
        {
            let w = &self.w;
            for p in Brk::select_mut(&mut self.pt, &ids) {
                let (a, b) = (p.refs[0].fi, p.refs[p.refs.len() - 1].fi);
                par.push(p.f[2].max(0.0) * (w.fr[b].x.p - w.fr[a].x.p).norm());
            }
        }
        par.sort_by(|a, b| a.partial_cmp(b).unwrap());
        let par_med = par[par.len() / 2];
        let msg = format!("{}; parallax {} rad (median track)", msg, g6(par_med));
        let msg = if diag {
            format!("{}; rest2 {} gmax {} asd {} stereo {}", msg, g6(c_rest2), g6(g_max), g6(a_sd), n_stereo)
        } else if rule {
            format!("{}; gmax {} asd {}", msg, g6(g_max), g6(a_sd))
        } else {
            msg
        };
        if rule {
            // (VIARULE=1) the decision of report/startup.md section 10:
            //   at rest      little parallax AND (the fit itself is slow, below VIARESTV, OR the inertial samples
            //                are quiet, accelerometer sd below VIAQUIET): exactly the old start at rest
            //   accepted     the tracks fit, parallax, the scale determined, the tilt change below VIATILTMAX
            //   otherwise    refused while the grace time lasts (the candidate's velocity kept for the next first
            //                frame, VIACARRY); at its end the candidate is taken if its tracks fit and it has
            //                parallax, else the carried one, else zero velocity; whatever is taken gets a velocity
            //                prior as wide as its scale uncertainty (via_prior)
            let env = crate::config::env;
            let v0n = v0.norm();
            let msg = format!("{}; scale test {}", msg, g6(scale_ratio));
            let par_lim = env("VIAPAR", 0.03);
            let quiet = a_sd < env("VIAQUIET", 1.2);
            // (VIAHAND) the lost segment says the device moves faster than a person walks
            let hand = self.via_hand;
            if hand.is_none() && par_med < par_lim && (!v0n.is_finite() || v0n < env("VIARESTV", 0.3) || quiet) {
                give_up(self, &format!("no parallax, start at rest: {}", msg));
                self.via_state = 1;
                self.rest_hold_on();
                return false;
            }
            let tilt_deg = (th[3] * th[3] + th[4] * th[4]).sqrt().to_degrees();
            let tilt_ok = tilt_deg <= env("VIATILTMAX", 6.0);
            let scale_ok = scale_ratio >= 1.0 + f64::from(env("VIASCALE", 0.2));
            let v_hand = hand.map_or(0.0, |h| h.vb.norm() + 2.0 * h.sd);
            // (no candidate faster than 10 m/s, unless the bound on the start's speed is set above that: a vehicle)
            let usable = fit_med < env("VIAFIT", 6.0) && v0n.is_finite() && v0n <= v_hand.max(10.0).max(env("VIAVMAX", 3.0)) && par_med < 1.0;
            // (VIARULE=2) no start faster than a walking person's head moves (VIAVMAX, 3 m/s): a faster
            // solution is the scale-tilt valley of far points, not a speed
            let rule2 = env("VIARULE", 0.0) >= 2.0;
            let speed_ok = !rule2 || v0n <= env("VIAVMAX", 3.0).max(v_hand);
            // (VIAHAND) the candidate's body velocity against the handed-over one
            let hand_ok = hand.map_or(true, |h| (vb - h.vb).norm() <= 3.0 * h.sd + env("VIAHANDREL", 0.2) * h.vb.norm());
            let speed_ok = speed_ok && hand_ok;
            let msg = match hand {
                None => msg,
                Some(h) => format!("{}; VIAHAND: handed-over body velocity {} {} {} (sd {}), the candidate {} from it: {}", msg, g6(h.vb[0]), g6(h.vb[1]), g6(h.vb[2]), g6(h.sd), g6((vb - h.vb).norm()), if hand_ok { "consistent" } else { "not consistent" }),
            };
            let det = usable && par_med >= par_lim && scale_ok && tilt_ok && speed_ok;
            // (v7) a candidate without parallax is never taken: its velocity is not determined by the tracks
            let low_par = par_med < par_lim;
            // (VIARULE=2) plausible: everything the acceptance test asks for except the scale; only such a candidate
            // is taken at the end of the grace time, kept for it, or carried to the next first frame
            let plausible = usable && !low_par && tilt_ok && speed_ok;
            let take_last = if rule2 { last && plausible } else { last && usable && !low_par };
            if det || take_last {
                // relative sd of the speed from the scale test (measured law: VIAREL / (ratio - 1), at most
                // VIARELMAX)
                let rel_max = env("VIARELMAX", 0.5);
                let rel = ((f64::from(env("VIAREL", 0.025)) / (scale_ratio - 1.0).max(1e-6)) as Real).min(rel_max);
                for p in Brk::select_mut(&mut self.pt, &ids) {
                    p.tri = true;
                }
                self.w.fr[0].lin.v = v0;
                self.build_refs();
                let (sa, sx) = self.via_prior(&v0, rel * v0n, 0.0);
                eprintln!("VIA frame {} ({} frames, {} tracks): {}: {}; prior sd along {} across {}", back_id, nf, ids.len(), if det { "accepted" } else { "taken at the end of the grace time" }, msg, g6(sa), g6(sx));
                return true;
            }
            if !rule2 {
                self.via_carry = None;
            }
            if (if rule2 { plausible } else { usable && !low_par }) && nf > self.w.cfg.via_base {
                // (the candidate's velocity at the frame the next start begins with, in the body frame; VIARULE=2:
                //  an implausible later attempt does not erase a plausible earlier one)
                let x = &self.w.fr[self.w.cfg.via_base].x;
                self.via_carry = Some(x.r.transpose() * x.v);
            }
            if rule2 && plausible {
                self.via_pool.push((back_id, v0, V2::new(th[3], th[4]), scale_ratio));
            }
            let why = if !usable {
                "refused"
            } else if low_par {
                "refused (no parallax, not at rest)"
            } else if !speed_ok {
                "refused (speed)"
            } else if scale_ok && !tilt_ok {
                "refused (tilt change)"
            } else if rule2 && !tilt_ok {
                "refused (tilt change, scale not determined)"
            } else {
                "refused (scale not determined)"
            };
            give_up(self, &format!("{}: {}", why, msg));
            if !last {
                return false;
            }
            if rule2 {
                // (VIARULE=2) the end of the grace time and the last candidate is not plausible: the plausible
                // candidates refused earlier from this first frame, latest first, each judged again on all the
                // frames of the present window (its tracks must fit, VIAFIT, with parallax, VIAPAR); the first that
                // passes is taken, with the prior of its own scale test
                let pool = std::mem::take(&mut self.via_pool);
                for (fr_c, v_c, tau_c, sc_c) in pool.iter().rev() {
                    self.via_set(v_c, tau_c);
                    self.via_cost(&ids, fm, true, None);
                    let (fit_c, par_c) = self.via_fit_par(&ids, fm);
                    let ok = fit_c < env("VIAFIT", 6.0) && par_c >= par_lim && par_c < 1.0;
                    let what = format!(
                        "the candidate of the attempt at frame {} (|v0| {} m/s, tilt change {} deg, scale test {}) on frames up to {}: fit {} sigma, parallax {} rad",
                        fr_c,
                        g6(v_c.norm()),
                        g6((tau_c[0] * tau_c[0] + tau_c[1] * tau_c[1]).sqrt().to_degrees()),
                        g6(*sc_c),
                        back_id,
                        g6(fit_c),
                        g6(par_c)
                    );
                    if !ok {
                        give_up(self, &format!("end of the grace time, earlier candidate not taken: {}", what));
                        continue;
                    }
                    let rel_max = env("VIARELMAX", 0.5);
                    let rel = ((f64::from(env("VIAREL", 0.025)) / (sc_c - 1.0).max(1e-6)) as Real).min(rel_max);
                    for p in Brk::select_mut(&mut self.pt, &ids) {
                        p.tri = true;
                    }
                    self.w.fr[0].lin.v = *v_c;
                    self.build_refs();
                    let (sa, sx) = self.via_prior(v_c, rel * v_c.norm(), 0.0);
                    eprintln!("VIA frame {} ({} frames, {} tracks): taken at the end of the grace time (earlier candidate): {}; prior sd along {} across {}", back_id, nf, ids.len(), what, g6(sa), g6(sx));
                    return true;
                }
            }
            return self.via_fallback(&ids, quiet, back_id);
        }
        if par_med < crate::config::env("VIAPAR", 0.03) {
            // (too little translation against the distances: nothing to align, and nothing more to wait for)
            give_up(self, &format!("no parallax, start at rest: {}", msg));
            self.via_state = 1;
            self.rest_hold_on();
            return false;
        }
        let msg = format!("{}; scale test {}", msg, g6(scale_ratio));
        if !(fit_med < crate::config::env("VIAFIT", 6.0)) || !v0.norm().is_finite() || v0.norm() > 10.0 {
            return give_up(self, &format!("refused: {}", msg));
        }
        if scale_ratio < 1.0 + f64::from(crate::config::env("VIASCALE", 0.2)) {
            if !last {
                return give_up(self, &format!("refused (scale not determined): {}", msg));
            }
            // (no more frames to wait for; there is parallax, so a start at rest would be wrong for sure)
            eprintln!("VIA frame {}: scale not determined, taken all the same (last attempt)", back_id);
        }
        for p in Brk::select_mut(&mut self.pt, &ids) {
            p.tri = true;
        }
        self.w.fr[0].lin.v = v0;
        self.build_refs();
        eprintln!("VIA frame {} ({} frames, {} tracks): accepted: {}", back_id, nf, ids.len(), msg);
        true
    }
    /// (VIARULE=2) the fit (median over the tracks of the rms residual per observation, sigmas) and the
    /// parallax (median over the tracks of inverse distance times the distance between the cameras of its first and
    /// last frame, rad) of the present frames and distances: the numbers `via` computes for its own solution
    fn via_fit_par(&mut self, ids: &[i32], fm: usize) -> (Real, Real) {
        let mut r = (Vec::new(), Vec::new());
        self.via_cost(ids, fm, false, Some(&mut r));
        let mut fit: Vec<Real> = Vec::new();
        let mut par: Vec<Real> = Vec::new();
        let w = &self.w;
        let ps = Brk::select_mut(&mut self.pt, ids);
        let mut k = 0;
        for p in ps {
            let n = p.refs.iter().filter(|rf| rf.fi <= fm).count();
            let mut s = 0.0;
            for i in 0..2 * n {
                s += r.0[k + i] * r.0[k + i];
            }
            k += 2 * n;
            fit.push((s / n.max(1) as Real).sqrt());
            let (a, b) = (p.refs[0].fi, p.refs[p.refs.len() - 1].fi);
            par.push(p.f[2].max(0.0) * (w.fr[b].x.p - w.fr[a].x.p).norm());
        }
        if fit.is_empty() {
            return (Real::INFINITY, 0.0);
        }
        fit.sort_by(|a, b| a.partial_cmp(b).unwrap());
        par.sort_by(|a, b| a.partial_cmp(b).unwrap());
        (fit[fit.len() / 2], par[par.len() / 2])
    }
    /// the inertial samples of the frames of the window: largest angular rate (rad/s), standard deviation
    /// of the accelerometer vector (m/s2; `still_test` over all of them)
    fn via_inertial(&self) -> (Real, Real) {
        let segs: Vec<Vec<Imu>> = self.w.fr.iter().map(|f| f.imu.clone()).collect();
        let (_, g, a) = still_test(&segs, 1e9, 0.0, 0.0);
        (g, a)
    }
    /// (VIARULE) the velocity prior of the first frame made as wide as the alignment's uncertainty: sd
    /// `sa` along `v`, `sx` across it, neither below the prior's own sd (VEL0). The prior was written into the
    /// square-root block when the first frame was added and nothing has touched it since (nothing is solved while
    /// the alignment is pending): it is written again from the changed covariance; if the block is not as built,
    /// nothing is changed. Returns the sd in force.
    fn via_prior(&mut self, v: &V3, sa: Real, sx: Real) -> (Real, Real) {
        let vel0 = self.w.p0[(6, 6)].max(0.0).sqrt();
        let (sa, sx) = (sa.max(vel0), sx.max(vel0));
        if !(sa > vel0 || sx > vel0) || !sa.is_finite() || !sx.is_finite() {
            return (vel0, vel0);
        }
        let col = self.w.fr[0].col;
        let k = self.rx.nrows();
        let old = crate::qr::whiten(&self.w.p0);
        let info_old = old.transpose() * &old;
        // the block as it is now: only the prior (nothing was solved or marginalized)?
        let mut ok = col + 15 <= k && self.dx.nrows() == k;
        let mut scale: Real = 0.0;
        let (mut n_cpl, mut max_cpl, mut max_rhs, mut max_inf) = (0usize, 0.0 as Real, 0.0 as Real, 0.0 as Real);
        if ok {
            for i in 0..k {
                for j in 0..15 {
                    let inside = i >= col && i < col + 15;
                    if !inside && (self.rx[(i, col + j)] != 0.0 || self.rx[(col + j, i)] != 0.0) {
                        n_cpl += 1;
                        max_cpl = max_cpl.max(self.rx[(i, col + j)].abs()).max(self.rx[(col + j, i)].abs());
                    }
                }
            }
            let blk = M::from_fn(15, 15, |i, j| self.rx[(col + i, col + j)]);
            // (rounding residue of a re-triangularization is no coupling)
            ok &= max_cpl <= crate::tol(1e-9) * blk.amax();
            let info = blk.transpose() * &blk;
            for i in 0..15 {
                ok &= self.dx[col + i] == 0.0;
                max_rhs = max_rhs.max(self.dx[col + i].abs());
                for j in 0..15 {
                    scale = scale.max(info_old[(i, j)].abs());
                }
            }
            for i in 0..15 {
                for j in 0..15 {
                    // (relative to the two diagonal entries: the block holds 1e-3 m and 0.1 rad/s priors side by side)
                    let tol = crate::tol(1e-9) * (info_old[(i, i)] * info_old[(j, j)]).sqrt();
                    ok &= (info[(i, j)] - info_old[(i, j)]).abs() <= tol;
                    max_inf = max_inf.max((info[(i, j)] - info_old[(i, j)]).abs() / (info_old[(i, i)] * info_old[(j, j)]).sqrt());
                }
            }
        }
        if !ok || !(scale > 0.0) {
            eprintln!("VIA: the prior block of the first frame is not the prior alone: velocity prior left as it is (columns {}..{} of {}; entries coupling it with other columns {}, largest {}; largest right-hand side {}; largest relative difference of the information {})", col, col + 15, k, n_cpl, g6(max_cpl), g6(max_rhs), g6(max_inf));
            return (vel0, vel0);
        }
        let d = if v.norm() > 1e-6 { v / v.norm() } else { V3::zeros() };
        for i in 0..3 {
            for j in 0..3 {
                self.w.p0[(6 + i, 6 + j)] = (if i == j { sx * sx } else { 0.0 }) + d[i] * d[j] * (sa * sa - sx * sx);
            }
        }
        let linv = crate::qr::whiten(&self.w.p0);
        let upper = crate::kern::is_upper(self.rx.as_slice(), k.max(1), k);
        if upper {
            // (an upper triangular factor of the same information, so that the block stays triangular)
            let info = linv.transpose() * &linv;
            let u = crate::qr::llt_lower(&info).transpose();
            set_blk(&mut self.rx, col, col, &u);
        } else {
            set_blk(&mut self.rx, col, col, &linv);
        }
        (sa, sx)
    }
    /// (RESTPH=1) the filter starts at rest: the photometric front end makes and follows no points
    /// until the inertial samples show that the device moves (`rest_hold_step`). A point made without motion has no
    /// parallax to fix its distance (and at night hardly a stereo match: 3 % of the new points on sequence_4_2), and
    /// on sequence_4_2 such points made during the 2.5 s of rest after the start are what the divergence needs
    /// (report/lowlight/nightfix_study/nt_status.txt). Nothing else changes: the corner tracks are used as before.
    pub fn rest_hold_on(&mut self) {
        if crate::config::env("RESTPH", 0.0) > 0.0 && self.rest_ph == 0 {
            self.rest_ph = 1;
            self.rest_t = self.w.fr.back().map(|f| f.t).unwrap_or(0.0);
            eprintln!("RESTPH: start at rest at t {}: no photometric points until the device moves", crate::fmt::g6(self.rest_t));
        }
    }
    /// (RESTPH) the hold ends at the first frame whose inertial samples (those since the previous frame) show
    /// motion: the largest angular rate, less the frame's gyroscope bias, above RESTW (0.25 rad/s) or the sd of the
    /// accelerometer vector above RESTA (0.5 m/s2); or after RESTMAX (10) seconds. Values of sequence_4_2's start: at
    /// rest 0.04-0.14 rad/s and 0.05-0.22 m/s2 per frame, the first moving frames 0.27-0.6 rad/s. True: still held.
    pub fn rest_hold_step(&mut self, imu: &[crate::nav::Imu], bg: &crate::mat::V3, t: f64) -> bool {
        if self.rest_ph != 1 {
            return false;
        }
        let env = crate::config::env;
        let (mut gm, mut n) = (0.0 as Real, 0usize);
        let (mut s1, mut s2) = (crate::mat::V3::zeros(), crate::mat::V3::zeros());
        for im in imu {
            gm = gm.max((im.w - bg).norm());
            s1 += im.a;
            s2 += im.a.component_mul(&im.a);
            n += 1;
        }
        let sd = if n >= 2 {
            let nf = n as Real;
            let var = s2 / nf - (s1 / nf).component_mul(&(s1 / nf));
            (var[0] + var[1] + var[2]).max(0.0).sqrt()
        } else {
            0.0
        };
        let moving = gm > env("RESTW", 0.25) || sd > env("RESTA", 0.5);
        if moving || t - self.rest_t > f64::from(env("RESTMAX", 10.0)) {
            self.rest_ph = 2;
            eprintln!("RESTPH: released at t {} ({} s after the start; largest rate {} rad/s, accelerometer sd {} m/s2)", crate::fmt::g6(t), crate::fmt::g6(t - self.rest_t), crate::fmt::g6(gm), crate::fmt::g6(sd));
            return false;
        }
        true
    }
    /// (VIARULE) the end of the grace time without a usable alignment (the frames are back at the
    /// header's state): the velocity of the previous first frame's candidate if there was one (VIACARRY: body
    /// frame, set by main at the new start), with the widest prior; else, when the inertial samples are quiet, the
    /// old start at rest; else zero velocity with the prior sd VIAWIDE0 (1 m/s). Returns true when a velocity was
    /// set (as an accepted alignment), false for a start at zero velocity (via_state set).
    fn via_fallback(&mut self, ids: &[i32], quiet: bool, back_id: i32) -> bool {
        let env = crate::config::env;
        let carried: Option<V3> = crate::config::env_str("VIACARRY").and_then(|s| {
            let v: Vec<f64> = s.split(',').filter_map(|t| t.trim().parse::<f64>().ok()).collect();
            if v.len() == 3 { Some(V3::new(v[0] as Real, v[1] as Real, v[2] as Real)) } else { None }
        });
        // (VIAHAND) the velocity handed over by the lost segment goes before the carried candidate
        if let Some(h) = self.via_hand {
            let v0 = self.w.fr[0].x.r * h.vb;
            self.via_set(&v0, &V2::zeros());
            if !ids.is_empty() {
                let fm = self.w.fr.len() - 1;
                self.via_cost(ids, fm, true, None);
                for p in Brk::select_mut(&mut self.pt, ids) {
                    p.tri = true;
                }
            }
            self.w.fr[0].lin.v = v0;
            self.build_refs();
            let (sa, sx) = self.via_prior(&v0, h.sd, h.sd);
            eprintln!("VIA frame {}: no usable alignment at the end of the grace time: the velocity handed over by the lost segment (VIAHAND), v0 {} {} {} (|v0| {} m/s); prior sd along {} across {}", back_id, g6(v0[0]), g6(v0[1]), g6(v0[2]), g6(v0.norm()), g6(sa), g6(sx));
            return true;
        }
        if let Some(vb) = carried {
            let v0 = self.w.fr[0].x.r * vb;
            self.via_set(&v0, &V2::zeros());
            if !ids.is_empty() {
                let fm = self.w.fr.len() - 1;
                self.via_cost(ids, fm, true, None);
                for p in Brk::select_mut(&mut self.pt, ids) {
                    p.tri = true;
                }
            }
            self.w.fr[0].lin.v = v0;
            self.build_refs();
            let s = env("VIARELMAX", 0.5) * v0.norm();
            let (sa, sx) = self.via_prior(&v0, s, s);
            eprintln!("VIA frame {}: no usable alignment at the end of the grace time: the velocity of the previous first frame's candidate, v0 {} {} {} (|v0| {} m/s); prior sd along {} across {}", back_id, g6(v0[0]), g6(v0[1]), g6(v0[2]), g6(v0.norm()), g6(sa), g6(sx));
            return true;
        }
        if quiet {
            eprintln!("VIA frame {}: no usable alignment at the end of the grace time, inertial samples quiet: start at rest", back_id);
            self.rest_hold_on();
        } else {
            let w0 = env("VIAWIDE0", 1.0);
            let (sa, _) = self.via_prior(&V3::zeros(), w0, w0);
            eprintln!("VIA frame {}: no usable alignment at the end of the grace time: zero velocity with prior sd {}", back_id, g6(sa));
        }
        self.via_state = 1;
        false
    }
}
