//! The solve at every frame: Gauss-Newton on the bundle adjustment (raw factors + linear block), the depth of new
//! points, the new frame and the gating of its observations.
use crate::Real;
use crate::brk::Brk;
use crate::fmt::g6;
use crate::kern::{gemm_tn, gram_upper, is_upper};
use crate::linearize::Solve;
use rayon::prelude::*;
use crate::mat::*;
use crate::nav::*;
use crate::points::*;
use crate::prof::Tic;
use crate::qr::{whiten, FullPivLu3, Ldlt};
use std::collections::BTreeSet;

impl Brk {
    pub fn optimize(&mut self) {
        self.build_refs();
        self.solve();
    }
    /// `optimize` when the lists of raw observations are up to date (`build_refs` was just called)
    pub fn solve(&mut self) {
        // (CONS, cons.rs) the values of the considered calibration columns, put back after the iteration loop (None
        // when CONS is off)
        let cons_keep = self.cons_save();
        // (PLS) the shifts of the raw observations at the current estimates (fixed during the solve)
        self.pls_refresh();
        // (timing.rs) the motion tables of the frames at the current estimates (fixed during the solve)
        {
            let _trs = Tic::new("b:rsref");
            self.rs_refresh();
        }
        let _to = Tic::new("b:optimize");
        let _tp = Tic::new("b:opt:prep");
        let cfg = self.w.cfg;
        let k = self.w.k;
        // Rx'Rx: kept while the dense block is the one it was made from (the two solves of a frame)
        let _tgram = Tic::new("b:opt:gram");
        if self.hpri_of != self.rx {
            self.hpri = M::zeros(k, k);
            if is_upper(self.rx.as_slice(), k.max(1), k) {
                gram_upper(k, self.rx.as_slice(), self.hpri.as_mut_slice());
            } else {
                gemm_tn(k, k, k, 1.0, self.rx.as_slice(), k.max(1), self.rx.as_slice(), k.max(1), 0.0, self.hpri.as_mut_slice(), k.max(1));
                for j in 0..k {
                    for i in j + 1..k {
                        self.hpri[(j, i)] = self.hpri[(i, j)];
                    }
                }
            }
            self.hpri_of = self.rx.clone();
        }
        if crate::prof::enabled() {
            let (mut na, mut nrow, mut nm, mut nref, mut ndorm, mut nall) = (0, 0, 0, 0, 0, 0);
            for p in self.pt.values() {
                nall += 1;
                if p.act {
                    na += 1;
                    nrow += (p.a.nrows() > 0) as usize;
                    nm += p.a.nrows();
                    nref += p.refs.len();
                } else if p.a.nrows() > 0 {
                    ndorm += 1;
                }
            }
            crate::prof::count("opt: points", nall as Real);
            crate::prof::count("opt: active points", na as Real);
            crate::prof::count("opt: active points with rows", nrow as Real);
            crate::prof::count("opt: prior rows of active points", nm as Real);
            crate::prof::count("opt: raw observations", nref as Real);
            crate::prof::count("opt: points with rows not active", ndorm as Real);
            crate::prof::count("opt: K", k as Real);
            crate::prof::count("opt: N", self.w.n as Real);
            crate::prof::count("opt: frames", self.w.fr.len() as Real);
        }
        drop(_tgram);
        {
            let _tl = Tic::new("b:opt:layout");
            self.layout();
        }
        // Gauss-Newton steps, damped only after a step was refused: a damping proportional to each variable's own
        // stiffness (Marquardt) all but stops the collective directions that are weak while every frame in them is stiff
        // (scale, drift of the whole window), and the solve then ends far from the minimum along them.
        drop(_tp);
        let mut lam = cfg.lam0;
        self.st.n_opt += 1;
        let n = self.w.n;
        // (RTSSTEP=1, rts.rs) the system of the last iteration for the smoother's capture, in place of a
        // linearization of its own at the end; not with considered columns (their values are put back after the
        // loop, the step is not the one taken)
        let rts_step = self.rts.on && self.rts.step && cons_keep.is_none();
        let mut rts_sys: Option<(M, V)> = None;
        // (VIZREC, viz.rs) the viewer's marginal depth uncertainty is due in this frame: the system of each
        // linearization is copied (the last one stays), and after the loop what it left for the points (read only)
        let vmarg = crate::viz::on() && crate::viz::marg_due(self.w.fr.back().map_or(-1, |f| f.id));
        // (INITIT) more iterations per solve during the first seconds
        let iters = match self.w.fr.back() {
            Some(f) if cfg.init_it > 0 && f.t - self.w.x.t_first < f64::from(cfg.init_its) => cfg.init_it,
            _ => cfg.iters,
        };
        for it in 0..iters {
            if cfg.chk && it == 0 && (self.w.x.nk > 0 || self.w.x.imu_on() || self.w.x.rs_on()) && self.w.fr.back().map(|f| f.id % 50 == 25).unwrap_or(false) {
                self.sys_check(lam);
            }
            // (the cost at the present estimates comes with the linearization)
            let (h, g) = self.linearize(lam);
            if rts_step {
                // (RTSSTEP=1) the system at the present estimates; moved below when the step is taken
                rts_sys = Some((h.clone(), g.clone()));
            }
            if vmarg {
                crate::viz::marg_sys(h.as_slice(), n);
            }
            if cfg.dbg_it == -2 && !(all_finite(&g) && h.iter().all(|x| x.is_finite())) {
                // (DBGIT=-2: where the normal equations are not finite)
                let bad: Vec<usize> = (0..g.len()).filter(|&a| !g[a].is_finite() || !h[(a, a)].is_finite()).collect();
                let np = self.pt.values().filter(|p| p.act && !(p.minv.iter().all(|x| x.is_finite()) && p.bp.iter().all(|x| x.is_finite()))).count();
                eprintln!("DBGNAN frame {} columns {:?} (K {}) cost {} points with non-finite Minv/bp {}", self.w.fr.back().map(|f| f.id).unwrap_or(-1), &bad[..bad.len().min(12)], k, g6(self.sv.buf.cost), np);
            }
            let mut c0 = self.sv.buf.cost;
            let mut hd = h.clone();
            // damping (after a refused step) only on the frames not yet in the linear block
            for a in k..n {
                hd[(a, a)] += lam * h[(a, a)];
            }
            for a in 0..n {
                hd[(a, a)] += crate::prec!(1e-9, 1e-5);
            }
            // (GPUMIX: the system in double, damped the same way, for the step)
            #[cfg(feature = "cuda")]
            let sys64 = self.sv.buf.h64.take().map(|(mut h64, g64)| {
                for a in 0..n {
                    let d = h64[a * n + a];
                    h64[a * n + a] += if a >= k { lam as f64 * d } else { 0.0 } + crate::prec!(1e-9, 1e-5) as f64;
                }
                (h64, g64)
            });
            if self.want_cal_cov && it == 0 && self.w.n_cal > 0 {
                // covariance of the calibration columns given everything in the window, from the system the first
                // step is taken with (a diagnostic: nothing of the solve depends on it)
                let nc = self.w.n_cal;
                let mut e = M::zeros(n, nc);
                for a in 0..nc {
                    e[(a, a)] = 1.0;
                }
                #[cfg(not(feature = "f32"))]
                let sol = Ldlt::new(&hd).solve(&e);
                #[cfg(feature = "f32")]
                let sol = crate::qr::d64::solve_dense(&hd, &e);
                self.cal_cov = blk(&sol, 0, 0, nc, nc);
                #[cfg(not(feature = "f32"))]
                if crate::config::env("VERGCOV", 0.0) > 0.0 && self.w.cal_col[0] >= 0 && self.w.cal_col[1] >= 0 {
                    // (VERGCOV, diagnostic) what the window knows of the stereo vergence (rotation of camera 1 against
                    // camera 0 about the camera's y) and of the scale (the newest frame's speed along its velocity),
                    // and how the two are tied
                    let ob = *self.w.off.last().unwrap();
                    let (c0, c1) = (self.w.cal_col[0] as usize + 1, self.w.cal_col[1] as usize + 1);
                    let mut e2 = M::zeros(n, 6);
                    for a in 0..6 {
                        e2[(ob + 6 + a, a)] = 1.0;
                    }
                    let s2 = Ldlt::new(&hd).solve(&e2);
                    if let Some(f) = self.w.fr.back() {
                        let vn = f.x.v.norm();
                        let u = f.x.v / vn.max(1e-9);
                        let pv = (sol[(c0, c0)] + sol[(c1, c1)] - 2.0 * sol[(c1, c0)]).max(0.0);
                        let (mut ps, mut c) = (0.0, 0.0);
                        for a in 0..3 {
                            for b in 0..3 {
                                ps += u[a] * u[b] * s2[(ob + 6 + a, b)];
                            }
                            c += u[a] * (sol[(ob + 6 + a, c1)] - sol[(ob + 6 + a, c0)]);
                        }
                        let ps = ps.max(0.0);
                        eprintln!(
                            "VERGCOV t {} vergence sd {} mrad | speed {} sd {} | corr {:.3} | ba sd {} {} {} | th0y sd {} th1y sd {} mrad",
                            g6(f.t),
                            g6(1e3 * pv.sqrt()),
                            g6(vn),
                            g6(ps.sqrt()),
                            c / (pv * ps).max(1e-300).sqrt(),
                            g6(s2[(ob + 9, 3)].max(0.0).sqrt()),
                            g6(s2[(ob + 10, 4)].max(0.0).sqrt()),
                            g6(s2[(ob + 11, 5)].max(0.0).sqrt()),
                            g6(1e3 * sol[(c0, c0)].max(0.0).sqrt()),
                            g6(1e3 * sol[(c1, c1)].max(0.0).sqrt())
                        );
                    }
                }
                #[cfg(not(feature = "f32"))]
                if self.w.x.xcov {
                    // (CALXCOV, diagnostic) correlation of the states of calx.rs with the newest frame's position,
                    // attitude, velocity, biases, and with the other calibration columns
                    let ob = *self.w.off.last().unwrap();
                    let mut e2 = M::zeros(n, 15);
                    for a in 0..15 {
                        e2[(ob + a, a)] = 1.0;
                    }
                    let s2 = Ldlt::new(&hd).solve(&e2);
                    let id = self.w.fr.back().map(|f| f.id).unwrap_or(-1);
                    for c in 0..nc {
                        if self.w.x.value(c).is_none() {
                            continue;
                        }
                        let sc = sol[(c, c)].max(0.0).sqrt();
                        let mut s = format!("CALXCOV frame {} {} value {} sd {} | frame p th v ba bg:", id, self.w.x.names[c], g6(self.w.x.value(c).unwrap()), g6(sc));
                        for a in 0..15 {
                            let d = (sol[(c, c)] * s2[(ob + a, a)]).max(1e-300).sqrt();
                            s.push_str(&format!("{}{:.2}", if a % 3 == 0 { " | " } else { " " }, sol[(ob + a, c)] / d));
                        }
                        s.push_str(" | cal:");
                        for b in 0..nc {
                            if b != c {
                                let d = (sol[(c, c)] * sol[(b, b)]).max(1e-300).sqrt();
                                s.push_str(&format!(" {} {:.2}", self.w.x.names[b], sol[(b, c)] / d));
                            }
                        }
                        eprintln!("{}", s);
                    }
                }
            }
            let dxs = {
                #[cfg(feature = "cuda")]
                if let Some((h64, g64)) = sys64.as_ref() {
                    let _t = Tic::new("b:solve");
                    let ng: Vec<f64> = g64.iter().map(|x| -x).collect();
                    #[cfg(feature = "f32")]
                    let x = V::from_iterator(n, crate::qr::d64::solve_dense64(n, h64, &ng).into_iter().map(|x| x as Real));
                    // (double: the system is the Real one)
                    #[cfg(not(feature = "f32"))]
                    let x = Ldlt::new(&M::from_iterator(n, n, h64.iter().map(|&v| v as Real))).solve_vec(&V::from_iterator(n, ng.iter().map(|&v| v as Real)));
                    x
                } else {
                    // (GPUCHOL=1: the dense solve on the device by Cholesky; the CPU's Ldlt if it fails)
                    match self.dense_solve_gpu(&hd, &(-&g)) {
                        Some(x) => x,
                        None => {
                            let _t = Tic::new("b:solve");
                            #[cfg(not(feature = "f32"))]
                            let x = Ldlt::new(&hd).solve_vec(&(-&g));
                            #[cfg(feature = "f32")]
                            let x = crate::qr::d64::solve_dense_vec(&hd, &(-&g));
                            x
                        }
                    }
                }
                #[cfg(not(feature = "cuda"))]
                {
                    let _t = Tic::new("b:solve");
                    #[cfg(not(feature = "f32"))]
                    let x = {
                        let fac = Ldlt::new(&hd);
                        if self.pred_cov_on && it == 0 {
                            // (PHTEPIU) covariance of the newest frame's states given everything in the window, at
                            // the estimates the solve starts from (nothing of the solve depends on it)
                            if let (Some(&ob), Some(id)) = (self.w.off.last(), self.w.fr.back().map(|f| f.id)) {
                                let mut e2 = M::zeros(n, 15);
                                for a in 0..15 {
                                    e2[(ob + a, a)] = 1.0;
                                }
                                self.pred_cov = blk(&fac.solve(&e2), ob, 0, 15, 15);
                                self.pred_cov_id = id;
                            }
                        }
                        fac.solve_vec(&(-&g))
                    };
                    #[cfg(feature = "f32")]
                    let x = crate::qr::d64::solve_dense_vec(&hd, &(-&g));
                    x
                }
            };
            if !all_finite(&dxs) {
                lam *= 10.0;
                continue;
            }
            if -g.dot(&dxs) < 2.0 * cfg.tol_abs {
                // (the decrease the step predicts for the frames; the points follow)
                break;
            }
            // save, apply
            let _ta = Tic::new("b:opt:apply");
            let sx: Vec<Nav> = self.w.fr.iter().map(|f| f.x).collect();
            let (s_rc, s_tc) = (self.w.rc, self.w.tc);
            let s_calx = self.w.x.v;
            let s_lat = self.w.lat_val.clone();
            // (HIST) the poses of the historical keyrigs
            let s_hist = if self.w.n_hc > 0 { self.w.hist.save() } else { Vec::new() };
            if self.w.n_hc > 0 {
                self.w.hist.step(dxs.as_slice());
            }
            if self.w.n_lat > 0 {
                let (nc, nl) = (self.w.n_cal + self.w.n_hc, self.w.n_lat);
                for a in 0..nl {
                    self.w.lat_val[a] += dxs[nc + a];
                }
            }
            let ds = dxs.as_slice();
            for i in 0..self.w.fr.len() {
                let o = self.w.off[i];
                self.w.fr[i].x = boxplus(&self.w.fr[i].x, &ds[o..o + 15]);
            }
            for c in 0..crate::MAXCAM {
                if self.w.cal_col[c] >= 0 {
                    self.w.rc[c] *= exp_r(&v3(&dxs, self.w.cal_col[c] as usize));
                }
                if self.w.cal_t[c] >= 0 {
                    self.w.tc[c] += v3(&dxs, self.w.cal_t[c] as usize);
                }
            }
            // (also with the time states of a camera alone, timing.rs)
            if self.w.x.nk > 0 || self.w.x.imu_on() || self.w.x.rs_on() {
                self.w.calx_step(ds);
            }
            let sf: Vec<V3> = self.pt.values().filter(|p| p.act).map(|p| p.f).collect();
            #[cfg(feature = "cuda")]
            let on_gpu = self.gpu_solve_on();
            #[cfg(not(feature = "cuda"))]
            let on_gpu = false;
            #[cfg(feature = "cuda")]
            if on_gpu {
                // (GPU: the points follow on the device; their old values, in the order of the identifiers, in sf)
                if crate::gpu::check() {
                    self.points_follow_checked(ds);
                } else {
                    self.points_follow_gpu(ds);
                }
            }
            if !on_gpu {
                self.prior_delta(ds); // (C dx in `cdl`: the next cost sets it again)
            }
            let mut act = Brk::solve_pts(&mut self.pt, &self.sv.lay.perm);
            let sf: Vec<V3> = {
                // (the old values in the order of the solve, as `act`)
                let mut v = vec![V3::zeros(); sf.len()];
                for (a, &i) in self.sv.lay.perm.iter().enumerate() {
                    v[a] = sf[i];
                }
                v
            };
            if !on_gpu {
                // the points follow: dp = -Minv (bp + U' dq), dq = [C dx (the markers of the prior rows) | dx of the
                // local columns]
                let Solve { lay, buf, .. } = &self.sv;
                let cdx = &buf.cdl;
                act.par_iter_mut().enumerate().with_min_len(64).for_each(|(a, p)| {
                    let (m, nq) = (lay.m[a], lay.m[a] + lay.nl[a]);
                    let u = &buf.u[lay.uo[a]..lay.uo[a + 1]];
                    let mut ud = V3::zeros();
                    for c in 0..3 {
                        let uc = &u[c * nq..(c + 1) * nq];
                        let mut t = 0.0;
                        for i in 0..m {
                            t += uc[i] * cdx[lay.zo[a] + i];
                        }
                        for g in &lay.grp[lay.go[a]..lay.go[a + 1]] {
                            for q in 0..g.n {
                                t += uc[m + g.lo + q] * ds[g.fo + q];
                            }
                        }
                        ud[c] = t;
                    }
                    p.f -= p.minv * (p.bp + ud);
                    p.f[2] = cfg.rho_min.max(cfg.rho_max.min(p.f[2]));
                });
            }
            drop(act);
            drop(_ta);
            let c1 = self.cost();
            self.st.n_iter += 1;
            let mut act = Brk::solve_pts(&mut self.pt, &self.sv.lay.perm);
            let back_id = self.w.fr.back().map(|f| f.id).unwrap_or(-1);
            if cfg.dbg_it >= 0 && !self.w.fr.is_empty() && back_id >= cfg.dbg_it && back_id < cfg.dbg_it + cfg.dbg_it_n {
                let mut dpm = 0.0;
                let mut kmax: Option<usize> = None;
                for (kk, p) in act.iter().enumerate() {
                    if (p.f - sf[kk]).norm() > dpm {
                        dpm = (p.f - sf[kk]).norm();
                        kmax = Some(kk);
                    }
                }
                eprintln!(
                    "DBGIT frame {} it {} lam {} cost {} -> {} predicted decrease (frames) {} |dx| {} max |dpoint| {} (refs {} rows {} rho {} -> {}) N {} points {}",
                    back_id,
                    it,
                    g6(lam),
                    g6(c0),
                    g6(c1),
                    g6(-0.5 * g.dot(&dxs)),
                    g6(dxs.norm()),
                    g6(dpm),
                    kmax.map(|kk| act[kk].refs.len()).unwrap_or(0),
                    kmax.map(|kk| act[kk].a.nrows()).unwrap_or(0),
                    g6(kmax.map(|kk| sf[kk][2]).unwrap_or(0.0)),
                    g6(kmax.map(|kk| act[kk].f[2]).unwrap_or(0.0)),
                    n,
                    act.len()
                );
                let ia = dxs.iamax();
                eprintln!("DBGIT   largest |dx| at column {} ({}; K {} cal {} latents {}) value {}", ia, g6(dxs[ia]), self.w.k, self.w.n_cal, self.w.n_lat, g6(hd[(ia, ia)]));
            }
            if c1 < c0 && c1.is_finite() {
                if let Some((hs, gs)) = rts_sys.as_mut() {
                    // (RTSSTEP=1) the step is taken: to first order the gradient at the new estimates is g + H dx
                    // (what the damping and the diagonal term of the solve leave of it), H is kept
                    gs.gemv(1.0, &*hs, &dxs, 1.0);
                }
                let dec = c0 - c1;
                c0 = c1;
                lam = (lam * 0.1).max(cfg.lam0);
                if dec < f64::from(cfg.tol_abs) || dec < f64::from(cfg.tol_rel) * c0 {
                    break;
                }
            } else {
                for (i, f) in self.w.fr.iter_mut().enumerate() {
                    f.x = sx[i];
                }
                self.w.rc = s_rc;
                self.w.tc = s_tc;
                self.w.calx_set(&s_calx);
                self.w.lat_val = s_lat;
                if self.w.n_hc > 0 {
                    self.w.hist.restore(&s_hist);
                }
                for (kk, p) in act.iter_mut().enumerate() {
                    p.f = sf[kk];
                }
                lam = (lam * 100.0).max(1e-6);
                self.st.n_rej += 1;
                if lam > 1e6 {
                    break;
                }
            }
        }
        // (CONS, cons.rs) the considered calibration columns get back the values they had before the solve (they were
        // free in it: the other variables keep the step of the Schmidt gain)
        self.cons_put_back(cons_keep);
        // (RTS, rts.rs) the normal equations at the estimates the solve ends with, for the records of the frames that
        // leave in the next slide: after the consider values are put back (CONS), before the diagnostics below
        if self.rts.on {
            self.rts.sys = rts_sys;
            if self.rts.defer {
                // (the first solve of `add_frame`: decided there after the gate, `rts_capture_pending`)
                self.rts.pending = true;
            } else {
                self.rts_capture();
            }
        }
        if vmarg {
            crate::viz::marg_points(self);
        }
        if cfg.mat_marg && self.pt.values().any(|p| p.act) {
            // the uncertainty of each inverse distance with the frames free: what the maturity test reads
            let (mut h, _g) = self.linearize(0.0);
            for a in 0..n {
                h[(a, a)] += crate::prec!(1e-9, 1e-5);
            }
            let hi = Ldlt::new(&h).solve(&M::identity(n, n));
            let Solve { lay, buf, .. } = &self.sv;
            for (a, p) in Brk::solve_pts(&mut self.pt, &lay.perm).into_iter().enumerate() {
                let (m, nq) = (lay.m[a], lay.m[a] + lay.nl[a]);
                let u = &buf.u[lay.uo[a]..lay.uo[a + 1]];
                let mc: V3 = p.minv.column(2).into_owned();
                // z: the columns of the full system through which the frames move the inverse distance, U Minv e_3
                let uq = |i: usize| u[i] * mc[0] + u[nq + i] * mc[1] + u[2 * nq + i] * mc[2];
                let mut z = V::zeros(n);
                for i in 0..m {
                    let (ct, ui) = (&lay.ct[lay.kc * (lay.zo[a] + i)..lay.kc * (lay.zo[a] + i + 1)], uq(i));
                    for (r, &c) in lay.rmap.iter().enumerate() {
                        z[c] += ui * ct[r];
                    }
                }
                for g in &lay.grp[lay.go[a]..lay.go[a + 1]] {
                    for q in 0..g.n {
                        z[g.fo + q] += uq(m + g.lo + q);
                    }
                }
                p.sr = (p.minv[(2, 2)] + z.dot(&(&hi * &z))).max(0.0).sqrt();
            }
        }
        if cfg.gauge > 0 {
            // (diagnostic: the normal equations at the estimates the solve ended at; what the linearization leaves in
            //  the points is put back)
            let sv: Vec<(M3, V3, Real, Real)> = self.pt.values().map(|p| (p.minv, p.bp, p.sr, p.c0)).collect();
            let (h, _g) = self.linearize(0.0);
            for (p, s) in self.pt.values_mut().zip(sv) {
                p.minv = s.0;
                p.bp = s.1;
                p.sr = s.2;
                p.c0 = s.3;
            }
            self.gauge_solve(&h);
        }
        if self.want_cov {
            let (mut h, _g) = self.linearize(0.0);
            for a in 0..n {
                h[(a, a)] += crate::prec!(1e-12, 1e-6);
            }
            let ob = *self.w.off.last().unwrap();
            let mut e = M::zeros(n, 15);
            for a in 0..15 {
                e[(ob + a, a)] = 1.0;
            }
            #[cfg(not(feature = "f32"))]
            {
                self.cov_new = blk(&Ldlt::new(&h).solve(&e), ob, 0, 15, 15);
            }
            #[cfg(feature = "f32")]
            {
                // (single precision: this diagnostic covariance, from the normal equations, is solved in double, as
                //  the step)
                self.cov_new = blk(&crate::qr::d64::solve_dense(&h, &e), ob, 0, 15, 15);
            }
        }

    }
    /// depth of a new point from its first observations: search over the inverse distance, then Gauss-Newton on it
    pub fn init_depth(w: &Win, p: &mut Pt) {
        let eval = |p: &Pt, rho: Real, gh: Option<&mut (Real, Real)>| -> Real {
            let mut c = 0.0;
            let want = gh.is_some();
            let (mut gs, mut hs) = (0.0, 0.0);
            let mut jac = ObsJac::zeros();
            for rf in &p.refs {
                let f = &w.fr[rf.fi];
                let r = match w.obs_res(&f.x, &f.obs[rf.oi], p, &V3::new(p.f[0], p.f[1], rho), false, if want { JF } else { 0 }, Some(&mut jac)) {
                    Some(r) => r,
                    None => {
                        c += 100.0;
                        continue;
                    }
                };
                c += r.norm_squared().min(1e4);
                if want {
                    let j2 = V2::new(jac.jf[(0, 2)], jac.jf[(1, 2)]);
                    gs += j2.dot(&r);
                    hs += j2.norm_squared();
                }
            }
            if let Some(o) = gh {
                *o = (gs, hs);
            }
            c
        };
        let mut best: Real = crate::prec!(1e300, 1e30);
        let mut rb = w.cfg.rho0;
        let mut rho = 0.003;
        while rho < 8.0 {
            let c = eval(p, rho, None);
            if c < best {
                best = c;
                rb = rho;
            }
            rho *= 1.25;
        }
        for _ in 0..6 {
            let mut gh = (0.0, 0.0);
            eval(p, rb, Some(&mut gh));
            let (gs, hs) = gh;
            if !(hs > crate::prec!(1e-12, 1e-6)) {
                break;
            }
            let rn = (1e-3 as Real).max(w.cfg.rho_max.min(rb - gs / hs));
            if eval(p, rn, None) > eval(p, rb, None) {
                break;
            }
            rb = rn;
        }
        p.f[2] = rb;
        p.tri = true;
    }
    /// A new frame: predicted from the last one with its inertial samples, its observations added as raw factors, the
    /// bundle adjustment solved, the observations of the newest frame gated.
    pub fn add_frame(&mut self, id: i32, t: f64, imu: &[Imu], obs_in: &[Ob]) {
        let _tpre = Tic::new("a:pre");
        self.build_refs(); // (which points have raw observations left, after the last slide)
        // (GPURES: what the values of the points without raw observations need of their rows, from the device)
        #[cfg(feature = "cuda")]
        self.ds_values();
        let mut f = Fr { id, t, ..Default::default() };
        if self.w.fr.is_empty() {
            self.w.x.t_first = t;
            // (srif-next) the clock of the calibration start: from the first frame; with VIA it is moved on to the
            // first solved frame (below)
            self.w.x.t_cal = t;
            // (CALMEAN) the states start at their mean
            let _ = self.w.calx_mean_to(t);
            f.x = self.w.initial;
            f.lin = self.w.initial;
            f.blk = true;
            f.col = self.w.k;
            self.add_cols(15);
            let linv = whiten(&self.w.p0);
            set_blk(&mut self.rx, f.col, f.col, &linv);
        } else {
            f.imu = imu.to_vec();
            if self.w.x.raw_on {
                // (IMURAW) the segments from the previous frame, cut from the raw samples at the current time offsets
                let (im, ds) = self.w.x.slice(self.w.fr.back().unwrap().id, id);
                if self.w.cfg.chk {
                    self.st.raw_check(imu, &im);
                }
                f.imu = im;
                f.ds = ds;
            }
            if self.w.cfg.lift {
                f.imu_raw = f.imu.clone();
            }
            let mut dtf = 0.0f64;
            for im in imu {
                dtf += im.dt;
            }
            // (srif-next, VIA) while the alignment is pending nothing is solved: the clock of the calibration start
            // stands at the newest frame, so that it starts at the first solved frame (the frame of the alignment);
            // CALT0=1: it counts from the first frame all the same (the variant measured against it, README.md)
            if self.via_state == 0 && !self.w.x.t_cal_first {
                self.w.x.t_cal = t;
            }
            // (CALOPEN) the states of calx.rs receive prior variance while they open; (CALMEAN) they follow their mean
            self.w.x.open_now = self.w.x.open_s > 0.0 && {
                let el = t - self.w.x.t_cal;
                el >= f64::from(self.w.x.open_from) && el < f64::from(self.w.x.open_from + self.w.x.open_s)
            };
            if let Some(ds) = self.w.calx_mean_to(t) {
                self.reref_points(&ds);
            }
            self.cal_walk(dtf as Real);
            // (CALHOLDBG) the hold lasts until the gyroscope bias of the solved frames has settled (srif-next: only
            // solved frames are judged; the frames of a pending alignment are predictions)
            let settled = if self.w.x.hold_bg > 0.0 && !self.w.x.reset_done {
                if self.via_state == 0 {
                    false
                } else {
                    let (tp, bg) = self.w.fr.back().map(|f| (f.t, f.x.bg)).unwrap();
                    self.w.x.bg_settled(tp, &bg) || t - self.w.x.t_cal >= f64::from(self.w.x.hold_max)
                }
            } else {
                true
            };
            if settled && self.w.x.hold_bg > 0.0 && !self.w.x.reset_done && t - self.w.x.t_cal >= f64::from(self.w.x.reset_s) {
                self.w.x.open_from = (t - self.w.x.t_cal) as Real;
            }
            if settled && self.w.x.reset_s > 0.0 && !self.w.x.reset_done && t - self.w.x.t_cal >= f64::from(self.w.x.reset_s) {
                // (CALRESET) the states of calx.rs go back to the uncertainty of their priors
                if !self.w.x.pin_only {
                    self.cal_inflate();
                }
                self.w.x.reset_done = true;
                eprintln!("CALRESET: frame {} (t {} s)", id, crate::fmt::g6(t - self.w.x.t_cal));
            }
            let mut cov = M15::zeros();
            f.x = if self.w.x.raw_on || self.w.x.comp_on() {
                predict(&self.w.g, &self.w.fr.back().unwrap().x, &self.w.imu_c(&f.imu), self.w.sa, self.w.sg, Some(&mut cov))
            } else {
                predict(&self.w.g, &self.w.fr.back().unwrap().x, imu, self.w.sa, self.w.sg, Some(&mut cov))
            };
            f.linv = M15::from_column_slice(whiten(&dynm(&cov)).as_slice());
            if crate::healthlog::on() {
                // (HEALTHLOG) the prediction from the previous frame's state after its solve: the value just made when
                // that state is unchanged since (bit for bit), else the same propagation from the kept state
                let b = self.w.fr.back().unwrap();
                self.hl.pred = match self.hl.prev {
                    Some((pid, px)) if pid == b.id => {
                        let same = px.p == b.x.p && px.v == b.x.v && px.ba == b.x.ba && px.bg == b.x.bg && px.r == b.x.r;
                        if same {
                            Some((px, f.x))
                        } else {
                            crate::healthlog::count_again();
                            let xp = if self.w.x.raw_on || self.w.x.comp_on() {
                                predict(&self.w.g, &px, &self.w.imu_c(&f.imu), self.w.sa, self.w.sg, None)
                            } else {
                                predict(&self.w.g, &px, imu, self.w.sa, self.w.sg, None)
                            };
                            Some((px, xp))
                        }
                    }
                    _ => None,
                };
            }
        }
        if crate::healthlog::stats_on() {
            // (HEALTHLOG, TRKLOST) the gate statistics of this frame, until the gate gives them
            self.hl.gate = crate::healthlog::no_gate();
            self.hl.gate_ran = false;
            if self.w.fr.is_empty() {
                self.hl.pred = None;
            }
        }
        if self.w.tm.on && self.w.tm.has_any(id) {
            // (timing.rs) the body's motion around the new frame's stamp, from its predicted state (for the front end
            // and for the residuals taken before the solve)
            let tab = self.w.frame_tab(id, &f.x);
            self.w.tm.tab.insert(id, tab);
        }
        drop(_tpre);
        let mut obs: Vec<Ob> = obs_in.to_vec();
        // (LIVESIFT, livesift.rs) the rows of the SIFT tracker beside the filter, made of this frame's images and the
        // predicted state: they join the frame as the "O", "K", "D" rows of the tracks file do
        if self.live_on {
            crate::livesift::deliver(self, &f, &mut obs);
        }
        // ---- hook of the photometric front end: tracked and new points of this frame, from the predicted state
        // (PHSTART: not during the first seconds)
        // (RESTPH, start.rs) not while the device is still at rest after a start at rest
        let rest_hold = self.rest_ph == 1 && self.rest_hold_step(&f.imu, &f.x.bg, t);
        let _tsem = Tic::new("a:sem");
        // (SEMSHORT, photo/sem.rs) the tracks cut in the last frame the front end ran end here, as lost tracks end
        if self.ph.sem.is_some() {
            crate::photo::sem::short_pre(self);
        }
        drop(_tsem);
        if self.ph.mode != 0 && self.via_state != 0 && !rest_hold && !(self.w.cfg.ph_start > 0.0 && t - self.w.x.t_first < f64::from(self.w.cfg.ph_start)) {
            crate::photo::photo_track(self, &f, &mut obs);
        }
        // (SEMMASK, photo/sem.rs) at a frame with a label map: the points observed in cells of killed classes are
        // dropped, before the frame joins the window and is solved
        let _tsem = Tic::new("a:sem");
        if self.ph.sem.is_some() {
            crate::photo::sem::sem_frame(self, id, t, &f.x, &mut obs);
        }
        drop(_tsem);
        let _tin = Tic::new("a:obsin");
        // (TRKLOG, MRAUTO; mr.rs) the track-length statistic of this frame and the switch of the matcher rigs
        if self.mr.trk.on {
            self.trk_frame(&f, &obs);
        }
        // (MR=1) the matches of a query frame with its partner rigs (mr.rs)
        if self.mr.o.on && self.via_state != 0 {
            self.mr_deliver(&f, &mut obs);
        }
        // (PLACE, place.rs) the "O" rows that tie this frame to a place rig make their points
        if self.place.on {
            self.place_intake(&f, &mut obs);
        }
        self.st.n_obs_all += obs.len() as i64;
        if self.w.hist.o.gap_min > 0 {
            // (HISTGAPMIN) a point of a keyrig is observed again only after that many frames out of view
            let (pt, gm) = (&self.pt, self.w.hist.o.gap_min);
            obs.retain(|o| match pt.get(&o.id) {
                Some(p) if (p.hh >= 0 || p.rk >= 0) && p.refs.is_empty() => id - p.seen >= gm,
                _ => true,
            });
        }
        let w_cam1 = crate::config::env("W1", 1.0);
        for o in &obs {
            if !self.dead.contains(&o.id) {
                // (timing.rs) the frame an observation belongs to; an observation at the moved pose gets its row if it
                // has none, and is refused when its time is outside its camera's window
                let mut ob = *o;
                ob.fid = id;
                if self.w.cfg.sig2 > 0.0 && o.id >= self.ph.id0 && !self.mr.is_pt(o.id) {
                    // (SIG2) an observation of a photometric point that is old when it is made: its sigma times SIG2
                    if let Some(f2) = self.pt.get(&o.id).and_then(|p| self.w.cfg.sig2_at(id - p.born)) {
                        ob.w /= f2;
                        self.st.n_sig2 += 1;
                    }
                }
                if self.w.cfg.sig_strike > 0.0 && o.id >= self.ph.id0 && !self.mr.is_pt(o.id) {
                    // (SIGSTRIKE) an observation of a photometric point that has a strike: its sigma times SIGSTRIKE
                    if let Some(fs) = self.strikes.get(&o.id).and_then(|&s| self.w.cfg.sig_strike_at(s)) {
                        ob.w /= fs;
                        self.st.n_sigs += 1;
                    }
                }
                // (W1, experiment) weight factor of the observations in camera 1: the error of a stereo match
                // repeats from frame to frame, and rows of weight 1 count it as new every time
                if ob.cam == 1 {
                    ob.w *= w_cam1;
                }
                if self.w.tm.on && self.w.tm.c[ob.cam].on && !self.w.tm_join(&mut ob, id) {
                    self.w.tm.c[ob.cam].refused += 1;
                    continue;
                }
                f.obs.push(ob);
            } else {
                self.st.n_obs_dead += 1;
            }
        }
        if self.w.x.nk > 0 {
            // (camera intrinsics as states) what an observation needs of the factory model; shifted to their values
            // Gz at the predicted observation of a point that has a distance (else at the measured one)
            // (one observation does not depend on another: computed side by side, gathered in their order)
            let (w, pt, fx) = (&self.w, &self.pt, &f.x);
            let at: Vec<V2> = f
                .obs
                .par_iter()
                .with_min_len(32)
                .map(|o| match pt.get(&o.id) {
                    // (PHW2: the residual over w is project(q) - z without the matrix)
                    Some(p) if w.x.at_pred && (p.tri || p.a.nrows() > 0) => match w.obs_res(fx, &o.no_m(), p, &p.f, false, 0, None) {
                        Some(r) if r.norm() < 30.0 * o.w => o.z + r / o.w,
                        _ => o.z,
                    },
                    _ => o.z,
                })
                .collect();
            self.w.x.intr_new(&self.w.cam, &mut f, &at);
        }
        // (PLS, pls.rs) the row time of every observation: its entry, and its first shift from the predicted state
        if self.w.pls.on {
            if self.w.pls.rho_t > 0.0 {
                // (PLSRHOT) rotation only during the first seconds
                self.w.pls.no_trans = t - self.w.x.t_first < self.w.pls.rho_t;
            }
            let (w, pt) = (&mut self.w, &self.pt);
            w.pls_new(&mut f, pt);
        }
        drop(_tin);
        let _tpts = Tic::new("a:pts");
        f.ids = f.obs.iter().map(|o| o.id).collect();
        f.ids.sort();
        f.ids.dedup();
        self.w.fr.push_back(f);
        let cfg = self.w.cfg;
        let dl = self.w.dense_delta();
        // (HIST) points of historical keyrigs found again in this frame: (identifier, residual at the prediction)
        let mut hist_again: Vec<(i32, Option<V2>)> = Vec::new();
        let mut hist_nobs = 0;
        // (HISTREHOST) re-hosted kept points found again in this frame (identifier, gap in frames), observations of them
        let mut rk_again: Vec<(i32, i32)> = Vec::new();
        let mut rk_nobs = 0;
        {
            let w = &self.w;
            let nf = w.fr.len();
            let g = w.fr.back().unwrap();
            for o in &g.obs {
                match self.pt.get_mut(&o.id) {
                    None => {
                        let mut p = Pt { ra: g.x.r * w.rc[o.cam], ca: g.x.p + g.x.r * w.tc[o.cam], ..Default::default() };
                        if w.tm.is(o) && w.tm.c[o.cam].chart {
                            // (timing.rs) first seen by a camera at the moved pose: the chart is the camera's attitude at
                            // the row time of the observation (the direction measured is a direction of that frame; the
                            // origin stays the camera's nominal position at the frame's stamp)
                            if let Some(e) = w.rs_eff(&g.x, o, &w.tc) {
                                p.ra = g.x.r * e.rc;
                            }
                        }
                        p.host = g.id;
                        p.born = g.id;
                        p.hcam = o.cam;
                        p.hi = if cfg.host { nf as i32 - 1 } else { -1 };
                        let m = w.cam.unproject(&o.z);
                        p.f = V3::new(m.x / m.z, m.y / m.z, cfg.rho0);
                        p.lin = p.f;
                        if cfg.body_chart {
                            // (diagnostic) chart in the body frame of the host, centred on the observed direction
                            p.ra = Win::chart_for(&(w.rc[o.cam] * m));
                            p.f = V3::new(0.0, 0.0, cfg.rho0);
                            p.lin = p.f;
                        }
                        self.pt.insert(o.id, p);
                    }
                    Some(p) => {
                        if let (true, Some((rk, rhs))) = (!(cfg.lift && p.moved) && p.refs.is_empty(), w.rows3(p, &dl)) {
                            // seen again after a gap: its value from its rows
                            let lu = FullPivLu3::new(&rk);
                            if lu.rcond() > crate::prec!(1e-9, 1e-5) {
                                let mut dv = lu.solve(&rhs);
                                if p.logr {
                                    dv[2] = p.lin[2] * ((dv[2] / p.lin[2]).exp() - 1.0);
                                }
                                p.f = p.lin + dv;
                                p.f[2] = cfg.rho_min.max(cfg.rho_max.min(p.f[2]));
                            }
                        }
                        if p.hh >= 0 {
                            hist_nobs += 1;
                            if p.refs.is_empty() && !hist_again.iter().any(|x| x.0 == o.id) {
                                hist_again.push((o.id, w.obs_res(&g.x, o, p, &p.f, false, 0, None)));
                            }
                        }
                        if p.rk >= 0 || p.rkf {
                            rk_nobs += 1;
                            if p.rk >= 0 && p.refs.is_empty() && !rk_again.iter().any(|x| x.0 == o.id) {
                                rk_again.push((o.id, id - p.seen));
                                p.rkf = true;
                            }
                        }
                    }
                }
            }
        }
        if hist_nobs > 0 {
            self.w.hist.st.n_reobs += hist_nobs;
            for (pid, r) in hist_again {
                self.hist_seen_again(pid, id, r);
            }
        }
        if rk_nobs > 0 {
            let st = &mut self.w.hist.st;
            st.rk_obs += rk_nobs;
            st.rk_found += rk_again.len() as i64;
            st.rk_gap += rk_again.iter().map(|x| i64::from(x.1)).sum::<i64>();
        }
        drop(_tpts);
        let _ti = Tic::new("b:initdepth");
        if cfg.prob > 0 {
            // points on probation: triangulated from all their observations at every frame
            self.build_refs_f(false);
            let w = &self.w;
            let mut ps: Vec<&mut Pt> = self.pt.values_mut().filter(|p| !p.adm && p.a.nrows() == 0 && p.refs.len() >= 2).collect();
            ps.par_iter_mut().with_min_len(4).for_each(|p| Brk::init_depth(w, p));
        }
        self.build_refs();
        {
            let w = &self.w;
            let mut ps: Vec<&mut Pt> = self.pt.values_mut().filter(|p| p.act && !p.tri && p.a.nrows() == 0 && p.refs.len() >= 2).collect();
            ps.par_iter_mut().with_min_len(4).for_each(|p| Brk::init_depth(w, p));
        }
        drop(_ti);
        // (VIA) no solve before the alignment of the first frames; at its frame the alignment, then the
        // solve from the states it leaves
        if self.via_state == 1 {
            self.via_state = 2;
        }
        if self.via_state == 0 {
            if self.w.fr.len() >= self.via_next {
                let last_here = self.w.fr.len() + cfg.via_step > cfg.via_max.min(cfg.ninit.max(1));
                if self.via(last_here && self.via_final) {
                    self.via_state = 1;
                } else if self.via_state != 0 {
                    // (given up inside: no parallax)
                } else if last_here && !self.via_final {
                    // (VIAT) nothing from this first frame: main starts again from a later one
                    self.via_rebase = true;
                } else if last_here {
                    // (1: this frame is the first one solved, as after an alignment)
                    eprintln!("VIA: given up at frame {}", id);
                    self.via_state = 1;
                } else {
                    self.via_next = self.w.fr.len() + cfg.via_step;
                }
            }
            if self.via_state == 0 {
                // (nothing is estimated yet: the frame stays as predicted, its observations are not judged)
                if cfg.st_diag > 0 && id < cfg.st_diag {
                    self.start_diag();
                }
                return;
            }
        }
        // (SEMSTART, photo/sem.rs) the filter has started: the label-map rule learns its first solved frame (the frame
        // of the alignment with VIA, else the first frame)
        if let Some(s) = self.ph.sem.as_mut() {
            s.filter_solved(id);
        }
        // (VINIT) the velocity of the first frame from its stereo points, before the first solves
        if cfg.v_init > 0 && !self.vinit_done && self.w.fr.len() >= 2 && self.w.fr.len() <= 1 + cfg.v_init as usize && self.w.fr[0].t == self.w.x.t_first {
            self.vinit_done = self.vel_init();
        }
        // (INITGATE) another gate (or none) for the newest frame during the first seconds
        let in_init = cfg.init_gate != 0.0 && t - self.w.x.t_first < f64::from(cfg.init_its);
        let gate1 = if in_init { cfg.init_gate.max(0.0) } else { cfg.gate };
        // (RTS, rts.rs) when the gate below removes observations the solve is repeated, and the capture at the end of
        // the first solve (a whole linearization) is replaced by the second one's before anything reads it. So the
        // first solve leaves its capture pending, and the gate makes it only when no second solve follows, at a place
        // where the estimator's state is still the one the solve ended with. (Not with the diagnostics that
        // linearize again after the capture inside `solve`.)
        self.rts.defer = self.rts.on && gate1 > 0.0 && cfg.gate_mode == 1 && !cfg.mat_marg && cfg.gauge == 0 && !self.want_cov;
        self.solve();
        self.rts.defer = false;
        if gate1 > 0.0 && cfg.gate_mode == 1 {
            // as fast.cpp: only the newest frame is gated; a track gated maxStrikes times is dropped
            let _tg = Tic::new("a:gate");
            let w = &self.w;
            let h = w.fr.back().unwrap();
            let mut bad: BTreeSet<i32> = BTreeSet::new();
            // matcher observations judged here: count, sum of squared whitened residuals, gated
            let (mut mr_n, mut mr_r2, mut mr_g) = (0i64, 0.0f64, 0i64);
            // (PHW2GATE, GATE2) counts; (GATELOG) the records of this frame
            let (mut w2g, mut g2) = ([0i64; 4], [0i64; 2]);
            let glog = crate::gatelog::on();
            let mut recs: Vec<[f32; 12]> = Vec::new();
            // (VIZREC, viz.rs) per judged observation: its index in the frame, its own residual passed
            let vlog = crate::viz::on();
            let mut vrec: Vec<(u32, bool)> = Vec::new();
            // (HEALTHLOG, TRKLOST) per judged observation: |r| (NaN without a residual), point, corner track, age
            let hlog = crate::healthlog::stats_on();
            let mut hrec: Vec<(f64, i32, bool, i32)> = Vec::new();
            // (STRIKEHEAL) the points with strikes judged in this frame; (STRIKELEAK) the same
            let mut jd: BTreeSet<i32> = BTreeSet::new();
            let mut jl: BTreeSet<i32> = BTreeSet::new();
            // (GATEAUX) the failed rows of auxiliary cameras; the points with a row that passed
            let mut aux_bad: Vec<(i32, usize)> = Vec::new();
            let mut aux_pass: BTreeSet<i32> = BTreeSet::new();
            // (GATEAUXTE) per camera: a failed row may go alone by GATEAUX (the exposure of the camera's image of the
            // newest frame, timing.rs `CamT::te` by frame id as the point gate's BLURTE, over GATEAUXTE or not known;
            // all true with GATEAUXTE off); the count of failed rows of auxiliary cameras gated as without GATEAUX
            let aux_long: [bool; crate::MAXCAM] = std::array::from_fn(|c| cfg.gate_aux_alone(w.tm.c.get(c).and_then(|ct| ct.te.get(h.id as usize)).copied().unwrap_or(f64::NAN)));
            let mut n_aux_short = 0i64;
            // (GATETAPER) the taper in place of the cut: a row fails where its weight is zero and goes alone; the
            // strike amount of each point (one minus the smallest weight of its rows); the points with a failed row;
            // rows in the zone, rows at zero
            let tap = cfg.gate_taper > 0.0;
            let mut amt: std::collections::BTreeMap<i32, Real> = std::collections::BTreeMap::new();
            let mut badp: BTreeSet<i32> = BTreeSet::new();
            let (mut tap_z, mut tap_0) = (0i64, 0i64);
            for (oi, o) in h.obs.iter().enumerate() {
                let p = &self.pt[&o.id];
                if cfg.prob > 0 && !p.adm {
                    // (on probation: not in the solve, not judged)
                    continue;
                }
                // (PLACE: a point of a place rig has its own exemption, PLACEGATE)
                let hg = if self.place.is_pt(o.id) { self.place.gate } else { w.hist.o.gate };
                if p.hh >= 0 && !self.mr.is_pt(o.id) && (hg == 0 || h.id - p.re_fr < hg) {
                    continue;
                }
                let age = h.id - p.born;
                // (GATE2) the gate of an old point (not during the INITGATE seconds)
                let gt = if in_init { gate1 } else { cfg.gate_at(gate1, age) };
                let rw = w.obs_r(&h.x, o, p, &p.f);
                // (PHW2GATE, GATELOG) the residual without the direction weight
                let ri = if o.wm.is_some() && (cfg.w2_gate || glog) { w.obs_r(&h.x, &o.no_m(), p, &p.f) } else { rw };
                let rr = if cfg.w2_gate { ri } else { rw };
                let ok = if tap {
                    let tw = cfg.tap_at(rr.map_or(Real::INFINITY, |r| r.norm()), gt);
                    if tw < 1.0 {
                        let e = amt.entry(o.id).or_insert(0.0);
                        if 1.0 - tw > *e {
                            *e = 1.0 - tw;
                        }
                        tap_z += (tw > 0.0) as i64;
                        tap_0 += !(tw > 0.0) as i64;
                    }
                    tw > 0.0
                } else {
                    match rr {
                        Some(r) => r.norm() <= gt,
                        None => false,
                    }
                };
                if cfg.w2_gate && o.wm.is_some() {
                    let okw = rw.map_or(false, |r| r.norm() <= gt);
                    w2g[0] += 1;
                    w2g[1] += !ok as i64;
                    w2g[2] += (!ok && okw) as i64;
                    w2g[3] += (ok && !okw) as i64;
                }
                if !in_init && cfg.gate2 > 0.0 && age >= cfg.gate2_age {
                    g2[0] += 1;
                    g2[1] += !ok as i64;
                }
                if self.mr.o.on && self.mr.is_pt(o.id) {
                    mr_n += 1;
                    mr_r2 += rr.map_or(0.0, |r| f64::from(r.norm_squared()));
                    mr_g += !ok as i64;
                }
                if !ok {
                    if tap || (cfg.gate_aux && o.cam >= 2 && aux_long[o.cam]) {
                        aux_bad.push((o.id, o.cam));
                    } else {
                        n_aux_short += (cfg.gate_aux && o.cam >= 2) as i64;
                        bad.insert(o.id);
                    }
                } else if cfg.gate_aux {
                    aux_pass.insert(o.id);
                }
                if cfg.strike_heal > 0 && self.strikes.get(&o.id).map_or(false, |&s| s > 0) {
                    jd.insert(o.id);
                }
                if cfg.strike_leak > 0 && self.strikes.get(&o.id).map_or(false, |&s| s > 0) {
                    jl.insert(o.id);
                }
                if vlog {
                    vrec.push((oi as u32, ok));
                }
                if hlog {
                    // (kinds 1 and 4 of GATELOG: the tracks file's corner tracks)
                    let corner = !self.mr.is_pt(o.id) && o.id < self.ph.id0;
                    hrec.push((rr.map_or(f64::NAN, |r| f64::from(r.norm())), o.id, corner, age));
                }
                if glog {
                    let kind = if self.mr.is_pt(o.id) {
                        2
                    } else if o.id >= self.ph.id0 {
                        if p.hh >= 0 { 3 } else { 0 }
                    } else if p.hh >= 0 {
                        4
                    } else {
                        1
                    };
                    let (a, b) = (rr.unwrap_or(V2::repeat(Real::NAN)), ri.unwrap_or(V2::repeat(Real::NAN)));
                    recs.push([
                        h.id as f32,
                        o.id as f32,
                        o.cam as f32,
                        age as f32,
                        p.refs.len() as f32,
                        p.a.nrows() as f32,
                        a[0] as f32,
                        a[1] as f32,
                        b[0] as f32,
                        b[1] as f32,
                        !ok as i32 as f32,
                        kind as f32,
                    ]);
                }
            }
            // (GATEAUX) a failed row of an auxiliary camera goes alone, without a strike, when another row of its
            // point passed in this frame and none of a primary camera failed; else the point is gated as without it
            // (GATEAUX=2) the row goes alone as well, and its point takes the strike
            let mut aux_drop: BTreeSet<(i32, usize)> = BTreeSet::new();
            let mut aux_strike: BTreeSet<i32> = BTreeSet::new();
            for (id, cam) in aux_bad {
                if tap {
                    aux_drop.insert((id, cam));
                    badp.insert(id);
                    continue;
                }
                if bad.contains(&id) {
                    continue;
                }
                if aux_pass.contains(&id) {
                    aux_drop.insert((id, cam));
                    if cfg.gate_aux_strike {
                        aux_strike.insert(id);
                    }
                } else {
                    bad.insert(id);
                }
            }
            // (RTS) the capture the solve left pending: nothing but local lists was written since the solve ended.
            // `again`: the condition of the second solve below (GATETAPER: always; else observations removed, more
            // than GATEMIN)
            {
                let again = tap || ((!bad.is_empty() || !aux_drop.is_empty()) && bad.len() + aux_drop.len() > cfg.gate_min);
                self.rts_capture_pending(again);
            }
            if mr_n > 0 {
                self.mr.st.judged += mr_n;
                self.mr.st.res2 += mr_r2;
                self.mr.st.gated += mr_g;
            }
            // (GATETAPER: the points with a failed row, for the logs and the health statistics; none of their other rows
            // is removed)
            let badv: &BTreeSet<i32> = if tap { &badp } else { &bad };
            if vlog {
                // (VIZREC) the observations about to be removed, copied before they go (read only)
                crate::viz::gate(self, &vrec, &bad, &aux_drop);
            }
            if glog {
                // (an observation that passed, of a point gated in this frame, goes with it: outcome 2)
                for r in recs.iter_mut() {
                    if r[10] == 0.0 && badv.contains(&(r[1] as i32)) {
                        r[10] = 2.0;
                    }
                }
                crate::gatelog::write(&recs);
            }
            if hlog {
                // (HEALTHLOG) gated: outcome 1 or 2 of GATELOG (its point is in `bad`)
                let ob: Vec<(f64, bool, bool, i32)> = hrec.iter().map(|&(r, pid, c, a)| (r, badv.contains(&pid), c, a)).collect();
                self.hl.gate = crate::healthlog::gate_stats(&ob);
                self.hl.gate_ran = true;
            }
            for k in 0..4 {
                self.st.w2g[k] += w2g[k];
            }
            self.st.g2[0] += g2[0];
            self.st.g2[1] += g2[1];
            self.st.n_gate_aux_short += n_aux_short;
            // (STRIKEHEAL) judged and kept: one more frame in the run; at STRIKEHEAL frames the strikes are forgiven
            for id in jd.iter().filter(|id| !bad.contains(id) && !aux_strike.contains(id)) {
                let r = self.heal.entry(*id).or_insert(0);
                *r += 1;
                if *r >= cfg.strike_heal {
                    self.heal.remove(id);
                    self.strikes.insert(*id, 0);
                    self.st.n_heal += 1;
                }
            }
            // (STRIKELEAK) judged and kept: one more frame in the run; at STRIKELEAK frames one strike less
            for id in jl.iter().filter(|id| !bad.contains(id) && !aux_strike.contains(id)) {
                let (r, s) = cfg.leak_step(self.heal.get(id).copied().unwrap_or(0), self.strikes[id]);
                if r == 0 {
                    self.heal.remove(id);
                    self.strikes.insert(*id, s);
                    self.st.n_leak += 1;
                } else {
                    self.heal.insert(*id, r);
                }
            }
            if tap {
                // (GATETAPER) the rows at zero weight leave; the strikes grow by the amounts and the rows of a point
                // fade over its last strike; the frame is judged: its rows carry the taper from now on, and its solve is
                // repeated once, whatever was removed
                let hid = self.w.fr.back().unwrap().id;
                if !aux_drop.is_empty() {
                    self.w.fr.back_mut().unwrap().obs.retain(|o| !aux_drop.contains(&(o.id, o.cam)));
                }
                self.st.n_tap[0] += tap_z;
                self.st.n_tap[1] += tap_0;
                self.st.n_gate += aux_drop.len() as i64;
                for (id, a) in &amt {
                    let s = self.fstrikes.entry(*id).or_insert(0.0);
                    *s += *a;
                    let s = *s;
                    if s >= cfg.max_strikes as Real {
                        self.dead.insert(*id);
                        self.st.n_tap[2] += 1;
                    }
                    if let Some(p) = self.pt.get_mut(id) {
                        p.tw = cfg.strike_w(s);
                    }
                }
                self.w.tap_from = hid + 1;
                drop(_tg);
                self.optimize();
            } else if !bad.is_empty() || !aux_drop.is_empty() {
                let nb = self.w.fr.back().unwrap().obs.len();
                self.w.fr.back_mut().unwrap().obs.retain(|o| !bad.contains(&o.id) && !aux_drop.contains(&(o.id, o.cam)));
                self.st.n_gate_aux += aux_drop.len() as i64;
                self.st.n_gate_new += bad.len() as i64;
                self.st.n_gate_new_obs += (nb - self.w.fr.back().unwrap().obs.len()) as i64;
                let hid = self.w.fr.back().unwrap().id;
                self.st.n_gate_aux_strike += aux_strike.len() as i64;
                // (the two sets have no point in common; `aux_strike` is empty without GATEAUX=2)
                for id in bad.iter().chain(aux_strike.iter()) {
                    let s = self.strikes.entry(*id).or_insert(0);
                    *s += 1;
                    // (STRIKEYOUNG) a point younger than that goes at its strike
                    let age = if cfg.strike_young > 0 { hid - self.pt[id].born } else { i32::MAX };
                    if cfg.strike_out(*s, age) {
                        self.st.n_young += (*s < cfg.max_strikes) as i64;
                        self.dead.insert(*id);
                    }
                    // (STRIKEHEAL, STRIKELEAK) a strike starts the run again
                    if cfg.strike_heal > 0 || cfg.strike_leak > 0 {
                        self.heal.remove(id);
                    }
                }
                self.st.n_gate += bad.len() as i64;
                drop(_tg);
                // (GATEMIN: the solve is repeated only when more observations than that were removed)
                if bad.len() + aux_drop.len() > cfg.gate_min {
                    self.optimize();
                } else {
                    self.build_refs();
                }
            }
        } else if cfg.gate > 0.0 && cfg.gate_mode != 1 {
            // observations that do not fit after the solve are removed
            let (w, pt) = (&self.w, &self.pt);
            let keep: Vec<Vec<bool>> = w
                .fr
                .iter()
                .map(|h| {
                    h.obs
                        .iter()
                        .map(|o| {
                            let p = &pt[&o.id];
                            if cfg.prob > 0 && !p.adm {
                                return true;
                            }
                            // (PHW2GATE: without the direction weight; GATE2: the gate of an old point)
                            match w.obs_r(&h.x, &if cfg.w2_gate { o.no_m() } else { *o }, p, &p.f) {
                                Some(r) => r.norm() <= cfg.gate_at(cfg.gate, h.id - p.born),
                                None => false,
                            }
                        })
                        .collect()
                })
                .collect();
            for (h, kp) in self.w.fr.iter_mut().zip(keep) {
                let mut i = 0;
                h.obs.retain(|_| {
                    i += 1;
                    kp[i - 1]
                });
                self.st.n_gate += kp.iter().filter(|x| !**x).count() as i64;
            }
        }
        let _tpost = Tic::new("a:post");
        // (SEMSHORT, photo/sem.rs) the observations of the followed short tracks that are in the solve
        if self.ph.sem.is_some() {
            crate::photo::sem::short_stat(self);
        }
        if self.rc.on {
            // (diagnostic) the residuals the newest frame ends with
            let w = &self.w;
            let h = w.fr.back().unwrap();
            for o in &h.obs {
                let p = &self.pt[&o.id];
                if (cfg.prob > 0 && !p.adm) || !p.act {
                    continue;
                }
                if let Some(r) = w.obs_r(&h.x, &o.no_m(), p, &p.f) {
                    self.rc.add(h.id, o.id, o.cam, r / o.w.max(crate::prec!(1e-300, 1e-30)));
                }
            }
            self.rc.prune(h.id);
        }
        // (STDIAG) one line on the state of the window
        if cfg.st_diag > 0 && id < cfg.st_diag {
            self.start_diag();
        }
    }
}
