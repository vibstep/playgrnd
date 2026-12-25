//! The window slides: classification of the frames, linearization of observations into the block, change of host,
//! elimination of frames.
//!
//! Observations are linearized point by point, as late as possible (MSCKF-style). The window is [keyframes (at most
//! NKF) | the newest NR frames]. Every observation stays a raw factor of the bundle adjustment until a frame that
//! holds it is about to be eliminated; then all the observations of that point in the frames older than the newest NR
//! are linearized together, at one estimate of the point, and the point goes on as a SCHUR point if its track
//! continues. A frame gets its dense columns (and its linearization point) when it leaves the newest NR; the Jacobians
//! of every row are taken at the linearization points of its frame and of its point, the residual at the current
//! estimates.
use crate::Real;
use crate::brk::Brk;
use crate::lift::LiftCache;
use crate::mat::*;
use crate::nav::*;
use crate::points::*;
use crate::prof::Tic;
use crate::qr::partial_qr;
use crate::stats::Stats;
use rayon::prelude::*;
use std::collections::BTreeMap;

/// (OBSUSE, photo/mod.rs) the use log's code of an observation offered to `ingest_ob`: 1 linearized, 2 gated,
/// 3 behind the camera (the GPU path of the linearization, feature `cuda`, writes no use log)
fn use_code(ok: bool, gated: bool, behind: bool) -> u8 {
    if ok {
        1
    } else if gated {
        2
    } else if behind {
        3
    } else {
        0
    }
}

impl Win {
    /// The observation `o` of frame fi becomes two rows of the block of point p. False: not used (behind the camera,
    /// or gated).
    pub fn ingest_ob(&self, lc: &mut LiftCache, st: &mut Stats, fi: usize, o: &Ob, p: &mut Pt, dl: &V) -> bool {
        let cfg = &self.cfg;
        let (fej, k, ld) = (cfg.fej, self.k, self.ld);
        let f = &self.fr[fi];
        let cal = self.cal_col[o.cam] >= 0;
        if p.a.nrows() == 0 {
            let pf = p.f;
            self.set_lin(p, &pf);
        }
        if p.anch && p.bc && p.a.nrows() == 3 {
            // (HIST) an anchored point: its rows are on the point alone, and (HISTRELIN) its linearization point
            // (the keyrig's own triangulation) moves to its present estimate before its first new rows are made
            if self.hist.o.relin {
                let dev = self.pdev(p, &p.f);
                let pf = p.f;
                for i in 0..3 {
                    p.d[i] -= p.a[(i, 0)] * dev[0] + p.a[(i, 1)] * dev[1] + p.a[(i, 2)] * dev[2];
                }
                self.set_lin(p, &pf);
            }
            p.anch = false;
        }
        if cfg.lift_all && !p.moved {
            // LIFT=2: every point that has rows is lifted
            self.to_lifted(st, p, dl);
        }
        let m = p.a.nrows();
        let hf = self.host_fr(p);
        let same = hf.is_some() && p.hi as usize == fi; // the host is the observer
        let lf = cfg.lift && p.moved;
        // where the columns on the poses of the two frames, and the point in them, are taken (lifted rows: FEJOBS,
        // FEJPT; FEJ=2: the poses at their linearization points, the point at its current estimate)
        let (fo, fp) = if lf { (cfg.fej_obs, cfg.fej_pt) } else { (fej, fej) };
        let mut jac = ObsJac::zeros();
        let want = JF | JX | if cal { JC } else { 0 } | if hf.is_some() { JH } else { 0 } | if lf { GL } else { 0 };
        let r = match self.obs_r(&f.x, o, p, &p.f) {
            Some(r) => r,
            None => {
                st.n_behind += 1;
                return false;
            }
        };
        let r2 = match self.obs_res(if fo { &f.lin } else { &f.x }, o, p, if fp { &p.lin } else { &p.f }, fo, want, Some(&mut jac)) {
            Some(r) => r,
            None => {
                st.n_behind += 1;
                return false;
            }
        };
        let n = r.norm();
        // (INGLOG) one line per observation judged here: what the filter froze (photo/mod.rs `ing_write`)
        let ilog = crate::photo::ing_on();
        let ing_line = |code: u8, sw: Real| -> String {
            let (pc, pd) = if o.pi != crate::pls::NOPLS { let e = &f.pls[o.pi as usize]; (e.c, e.d) } else { (V2::zeros(), 0.0) };
            let tau = if self.tm.is(o) { self.tm.tau(o.cam, &self.x.v.rs[o.cam], f.id, o.rf) } else { pd };
            let hid = hf.map_or(-1, |h| h.id);
            let newest = self.fr.back().map_or(-1, |x| x.id);
            let g = |x: Real| format!("{:.6e}", f64::from(x));
            let mut s = format!(
                "{} {} {} {} {} {} {} {} {} {} {} {} {} {} {} {} {} {} {}",
                f.id, o.id, o.cam, code, newest, g(r2[0]), g(r2[1]), g(r[0]), g(r[1]), g(n), g(sw), g(pc[0]), g(pc[1]),
                g(tau * 1e3), g(p.lin[2]), g(p.f[2]), g(p.sr), p.hcam, hid
            );
            for i in 0..2 {
                for j in 3..6 {
                    s.push(' ');
                    s.push_str(&g(jac.jx[(i, j)]));
                }
            }
            for i in 0..2 {
                for j in 3..6 {
                    s.push(' ');
                    s.push_str(&g(if hf.is_some() { jac.jh[(i, j)] } else { 0.0 }));
                }
            }
            s
        };
        if cfg.gate > 0.0 {
            // (PHW2GATE: judged without the direction weight; GATE2: the gate of an old point)
            let ng = if cfg.w2_gate && o.wm.is_some() { self.obs_r(&f.x, &o.no_m(), p, &p.f).map_or(Real::INFINITY, |r| r.norm()) } else { n };
            let old = cfg.gate2 > 0.0 && f.id - p.born >= cfg.gate2_age;
            if old {
                st.g2i[0] += 1;
            }
            // (GATETAPER) gated where the taper weight is zero, or the point's strike weight
            let out = if cfg.gate_taper > 0.0 { !(cfg.tap_at(ng, cfg.gate) * p.tw > 0.0) } else { ng > cfg.gate_at(cfg.gate, f.id - p.born) };
            if out {
                st.g2i[1] += old as i64;
                st.n_gate += 1;
                if ilog {
                    st.ilog.push(ing_line(2, Real::NAN));
                }
                return false;
            }
        }
        let sw = if cfg.huber > 0.0 && n > cfg.huber { (cfg.huber / n).sqrt() } else { 1.0 };
        // (GATETAPER) the row enters the prior with the taper weight of its residual here and its point's strike weight
        let sw = if cfg.gate_taper > 0.0 { sw * cfg.tap_at(n, cfg.gate) * p.tw } else { sw };
        if ilog {
            st.ilog.push(ing_line(1, sw));
        }
        let (jf, mut jx, jc, jh) = (jac.jf, jac.jx, jac.jc, jac.jh);
        let mut gl = jac.gl;
        let mut kh = M2x15::zeros(); // on the host's 15 scalars
        if hf.is_some() {
            kh.fixed_view_mut::<2, 6>(0, 0).copy_from(&jh);
        }
        if lf && cfg.lift_row {
            // LROW=1: the row through the inertial link between host and observer. The lifted vector in the observer is
            // l_j ~ M l_h, M from the preintegration between the two, so the observed direction is linear in l_h: the
            // displacement between the two frames enters as rho x (velocity, gravity, bias of the host), not as a
            // difference of two positions multiplied by an inverse distance fixed at its value of today. What the geometry
            // says beyond that (the poses of the two frames, to first order) is in Jx and Kh.
            let hfr = hf.unwrap();
            let xh = if cfg.fej_ell && hfr.blk { &hfr.lin } else { &hfr.x };
            let fe = if cfg.fej_pt { p.lin } else { p.f };
            let rct = self.rc[o.cam].transpose();
            let mut q4 = M::zeros(3, 13);
            set_s(&mut q4, 0, 0, &rct);
            set_s(&mut q4, 0, 3, &(-rct * self.tc[o.cam]));
            let qm = if same { q4 } else { &q4 * self.row_map(lc, p.hi as usize, fi) };
            let qv = &qm * self.ell_at(xh, &p.ra, p.hcam, &fe);
            let q = V3::new(qv[0], qv[1], qv[2]);
            let mut pi = M23::zeros();
            let rm = o.wres(self.cam.project(&q, Some(&mut pi)) - o.z);
            o.wjac(&mut pi);
            let gld = dynm(&pi) * &qm;
            gl = M2x13::from_column_slice(gld.as_slice());
            if cfg.chk && cfg.fej_map == cfg.fej_ell {
                // (against the geometric model at the states the map and the lifted vector are taken at)
                let xj = if cfg.fej_map { &f.lin } else { &f.x };
                if let Some(rg) = self.obs_res_at(xj, o, p, &fe, Some(xh), &self.tc, 0, None) {
                    st.lift_chk_q = st.lift_chk_q.max(f64::from((rm - rg).norm()));
                }
            }
            let ge = &gld * if cfg.fej_oc { self.ell_e_h(hfr, fe[2]) } else { self.ell_e(xh, fe[2]) };
            kh -= M2x15::from_column_slice(ge.as_slice());
        }
        if lf && cfg.fej_oc && !same {
            // FEJ=3: the row's Jacobians on the two frames (those of the geometric model: the stored columns of the
            // host plus what the lifted vector gives at the current estimates) are made to vanish along the rotation
            // about gravity taken at the linearization points of the two frames, by the smallest change
            let hfr = hf.unwrap();
            let ge = dynm(&gl) * self.ell_e_h(hfr, p.f[2]);
            let jt = kh + M2x15::from_column_slice(ge.as_slice());
            // (the centre of the rotation midway between the two frames: the direction is then orthogonal to the
            //  translations, along which the row vanishes already, and the change leaves that as it is)
            let (xjl, xhl) = (if f.blk { &f.lin } else { &f.x }, if hfr.blk { &hfr.lin } else { &hfr.x });
            let c = 0.5 * (xjl.p + xhl.p);
            let nh = crate::gauge::yaw_dir(xhl, &c);
            let nj = crate::gauge::yaw_dir(xjl, &c).fixed_rows::<6>(0).into_owned();
            let nn = nj.norm_squared() + nh.norm_squared();
            let g: V2 = (jx * nj + jt * nh) / nn;
            if st.oc_ok(0, g.norm() * nn.sqrt(), (jx.norm_squared() + jt.norm_squared()).sqrt(), cfg.oc_max) {
                jx -= g * nj.transpose();
                kh -= g * nh.transpose();
            }
        }
        if cfg.chk && lf && !(fo || fp || cfg.fej_map || cfg.fej_ell || cfg.fej_oc) {
            // the row against the observation model under a small change of point, observer and host
            let hfr = hf.unwrap();
            let sv = hfr.x;
            let mut eh = [0.0; 15];
            for e in eh.iter_mut() {
                *e = 1e-4 * st.random();
            }
            let mut ej = eh;
            if !same {
                for e in ej.iter_mut() {
                    *e = 1e-4 * st.random();
                }
            }
            let dfp = 1e-4 * V3::new(st.random(), st.random(), st.random());
            let l0 = self.ell(p, &p.f);
            let hmx = boxplus(&sv, &eh);
            let xj = if same { hmx } else { boxplus(&f.x, &ej) };
            let rp = self.obs_res_at(&xj, o, p, &(p.f + dfp), Some(&hmx), &self.tc, 0, None);
            let l1 = self.ell_at(&hmx, &p.ra, p.hcam, &(p.f + dfp));
            let dl13 = l1 - l0;
            let glv = dynm(&gl) * dl13;
            let ej6 = nalgebra::SVector::<Real, 6>::from_column_slice(&ej[..6]);
            let pred = r + V2::new(glv[0], glv[1]) + jx * ej6 + kh * V15::from_column_slice(&eh);
            if let Some(rp) = rp {
                if (rp - r).norm() > 0.0 {
                    st.lift_chk_row = st.lift_chk_row.max(f64::from((rp - pred).norm() / (rp - r).norm()));
                }
            }
        }
        let mut jd = jf; // on the deviation of the point's parameters as the rows use it
        if !lf {
            let s = self.pdev_j(p, if fej { p.lin[2] } else { p.f[2] });
            jd[(0, 2)] /= s;
            jd[(1, 2)] /= s;
        }
        if cfg.gauge > 0 {
            self.gauge_row(&mut st.ga, f, hf, p, lf, &jd, &gl, &jx, &jh, &kh);
        }
        if let (Some(td), Some(hfr)) = (self.truth.as_ref(), hf) {
            // (simulation) Derivative of the row along a change of scale of the true scene about the host's camera
            // (positions and velocities times e^s, inverse distances times e^-s), against that of the observation itself
            // (zero but for the lever arms of the cameras). The square of the difference is information on the scale that
            // the row holds and the observation does not.
            let (tj, th) = (td.truth[f.id as usize], td.truth[hfr.id as usize]);
            let ch = th.p + th.r * self.tc[p.hcam];
            let pw = td.tracks[o.id as usize].p;
            let uu = p.ra.transpose() * (if p.moved || cfg.body_chart { th.r.transpose() * (pw - ch) } else { pw - ch });
            if uu.z > 1e-6 {
                let ft = V3::new(uu.x / uu.z, uu.y / uu.z, 1.0 / uu.z);
                let (dpj, dph) = (tj.p - ch, th.p - ch);
                let mut khv = V15::zeros();
                khv.fixed_rows_mut::<3>(0).copy_from(&dph);
                khv.fixed_rows_mut::<3>(6).copy_from(&th.v);
                let jxp: M23 = jx.fixed_view::<2, 3>(0, 0).into_owned();
                let jd2 = V2::new(jd[(0, 2)], jd[(1, 2)]);
                let dlin: V2 = if lf {
                    let mut dl13 = self.ell_s(&th, &p.ra, p.hcam) * V3::new(0.0, 0.0, -ft[2]);
                    for a in 4..7 {
                        dl13[a] = 0.0; // (rho v_b does not change)
                    }
                    let g = dynm(&gl) * dl13;
                    V2::new(g[0], g[1]) + jxp * dpj + kh * khv
                } else {
                    jd2 * (-ft[2] * self.pdev_j(p, ft[2])) + jxp * dpj + kh * khv
                };
                let mut rr = [V2::zeros(); 2];
                let mut ok = true;
                for sgn in 0..2 {
                    let es = (if sgn == 1 { -1e-4 as Real } else { 1e-4 }).exp();
                    let (mut xj, mut xh) = (tj, th);
                    xj.p = ch + es * dpj;
                    xh.p = ch + es * dph;
                    if same {
                        xj = xh;
                    }
                    match self.obs_res_at(&xj, o, p, &V3::new(ft[0], ft[1], ft[2] / es), Some(&xh), &self.tc, 0, None) {
                        Some(v) => rr[sgn] = v,
                        None => ok = false,
                    }
                }
                if ok {
                    let dtrue = (rr[0] - rr[1]) / 2e-4;
                    st.sc_false += f64::from(sw * sw * (dlin - dtrue).norm_squared());
                    st.sc_true += f64::from(sw * sw * dtrue.norm_squared());
                    st.sc_n += 1;
                    // The same as a mismatch of scale: the row's sensitivity to the depth of the point is g (its change for a
                    // unit relative change of the inverse distance); the false derivative is g times a relative mismatch a
                    // between the scale the row was linearized at and the true one. A mismatch common to all rows is only the
                    // scale error of the estimate; its spread from row to row is what the rows hold falsely against each other.
                    let gs: V2 = if lf {
                        let g = dynm(&gl) * (self.ell_s(&th, &p.ra, p.hcam) * V3::new(0.0, 0.0, ft[2]));
                        V2::new(g[0], g[1])
                    } else {
                        jd2 * (ft[2] * self.pdev_j(p, ft[2]))
                    };
                    let g2 = sw * sw * gs.norm_squared();
                    if g2 > 0.0 {
                        let a = (gs.dot(&(dlin - dtrue)) / gs.norm_squared()).min(1.0).max(-1.0);
                        st.sc_g2 += f64::from(g2);
                        st.sc_ga += f64::from(g2 * a);
                        st.sc_ga2 += f64::from(g2 * a * a);
                    }
                }
            }
        }
        let df = boxminus(&f.x, &f.lin);
        let df6 = df.fixed_rows::<6>(0).into_owned();
        let mut a2 = M::zeros(m + 2, ld + k);
        let mut d2 = V::zeros(m + 2);
        if m > 0 {
            set_blk(&mut a2, 0, 0, &p.a);
            d2.rows_mut(0, m).copy_from(&p.d);
        }
        if lf {
            set_s(&mut a2, m, 0, &(sw * gl));
        } else {
            set_s(&mut a2, m, 0, &(sw * jd));
        }
        set_s(&mut a2, m, ld + f.col, &(sw * jx));
        // (an observation at the moved pose, timing.rs: the frame's velocity and its camera's two time states)
        let mut rs_rhs = V2::zeros();
        // (INGLOG6) the parts of the row as entered, for the binary record at the end
        let i6 = crate::photo::ing6_on();
        let (mut i6_jv, mut i6_jto, mut i6_jth) = (M23::zeros(), M23::zeros(), M23::zeros());
        let (mut i6_rsj, mut i6_rsd, mut i6_rsf) = ([V2::zeros(); 2], [0.0 as Real; 2], [0.0 as Real; 2]);
        let (mut i6_jk, mut i6_dk) = ([[0.0 as Real; 4]; 2], [0.0 as Real; 4]);
        let mut i6_zs = V2::zeros();
        if jac.rs {
            if self.tm.c[o.cam].jv {
                set_s(&mut a2, m, ld + f.col + 6, &(sw * jac.jv));
                rs_rhs += jac.jv * df.fixed_rows::<3>(6).into_owned();
                i6_jv = jac.jv;
            }
            for (k, (col, j)) in self.rs_time_cols(o, &jac.jt).iter().enumerate() {
                if *col >= 0 {
                    a2[(m, ld + *col as usize)] = sw * j[0];
                    a2[(m + 1, ld + *col as usize)] = sw * j[1];
                    rs_rhs += j * (self.x.v.rs[o.cam][k] - self.x.rs_ref[o.cam][k]);
                    i6_rsj[k] = *j;
                    i6_rsd[k] = self.x.v.rs[o.cam][k] - self.x.rs_ref[o.cam][k];
                    i6_rsf[k] = 1.0;
                }
            }
        }
        let on_point: V2 = if lf {
            let g = dynm(&gl) * self.ell(p, &p.f);
            V2::new(g[0], g[1])
        } else {
            jd * self.pdev(p, &p.f)
        };
        let mut rhs: V2 = on_point + jx * df6 - r;
        if jac.rs {
            rhs += rs_rhs;
        }
        if let Some(hfr) = hf {
            add_s(&mut a2, m, ld + hfr.col, &(sw * kh));
            rhs += kh * boxminus(&hfr.x, &hfr.lin);
        }
        if cal {
            set_s(&mut a2, m, ld + self.cal_col[o.cam] as usize, &(sw * jc));
            rhs += jc * self.cal_delta(o.cam);
        }
        let jx3: M23 = jx.fixed_view::<2, 3>(0, 0).into_owned();
        let jh3: M23 = jh.fixed_view::<2, 3>(0, 0).into_owned();
        if cfg.chk && !fej && (self.cal_t[o.cam] >= 0 || (hf.is_some() && self.cal_t[p.hcam] >= 0)) {
            // the columns on the camera positions against finite differences
            for which in 0..2 {
                let c = if which == 1 { p.hcam } else { o.cam };
                if self.cal_t[c] < 0 || (which == 1 && hf.is_none()) {
                    continue;
                }
                let jt: M23 = if which == 1 { jh3 * hf.unwrap().x.r } else { jx3 * f.x.r };
                let mut jn = M23::zeros();
                let sv = self.tc[c];
                for a in 0..3 {
                    let mut e = V3::zeros();
                    e[a] = 1e-6;
                    let mut tcp = self.tc;
                    tcp[c] = sv + e;
                    let xh = hf.map(|h| &h.x);
                    let rp = self.obs_res_at(&f.x, o, p, &p.f, xh, &tcp, 0, None).unwrap_or_else(V2::zeros);
                    tcp[c] = sv - e;
                    let rm = self.obs_res_at(&f.x, o, p, &p.f, xh, &tcp, 0, None).unwrap_or_else(V2::zeros);
                    jn.set_column(a, &((rp - rm) / 2e-6));
                }
                // (same camera for both: the finite difference holds the sum of the two)
                let jref: M23 = if c == o.cam && c == p.hcam && hf.is_some() { jx3 * f.x.r + jh3 * hf.unwrap().x.r } else { jt };
                // (relative to the column on the observer's position)
                st.cal_chk_t = st.cal_chk_t.max(f64::from((jn - jref).norm() / jx3.norm().max(1e-9)));
            }
        }
        // camera positions in the body: of the observing camera, and of the host's camera (the origin of the point)
        if self.cal_t[o.cam] >= 0 {
            // (the position of a camera at the moved pose acts through the moved body: timing.rs)
            let jt: M23 = if jac.rs { jac.jtc } else { jx3 * (if fej { &f.lin } else { &f.x }).r };
            add_s(&mut a2, m, ld + self.cal_t[o.cam] as usize, &(sw * jt));
            rhs += jt * (self.tc[o.cam] - self.tc0[o.cam]);
            i6_jto = jt;
        }
        if let Some(hfr) = hf {
            if self.cal_t[p.hcam] >= 0 {
                let jt: M23 = jh3 * (if fej && hfr.blk { &hfr.lin } else { &hfr.x }).r;
                add_s(&mut a2, m, ld + self.cal_t[p.hcam] as usize, &(sw * jt));
                rhs += jt * (self.tc[p.hcam] - self.tc0[p.hcam]);
                i6_jth = jt;
            }
        }
        if self.x.nk > 0 && o.gi != crate::calx::NOGZ && self.x.cal_k[o.cam] >= 0 {
            // camera intrinsics: -w Gz, the same at every estimate; the residual was taken at the current ones
            let (nk, ck) = (self.x.nk, ld + self.x.cal_k[o.cam] as usize);
            let (mut g0, mut g1) = self.x.gz_rows(f, o);
            if cfg.chk {
                self.intr_check(st, o, f);
            }
            // (CALINTAT) Gz at the observation as the linearization points predict it; the residual with the
            // observation shifted by this Gz
            let mut gn = [0.0 as Real; 2 * crate::calx::NKMAX];
            // (PHW2: the predicted observation from the residual without the matrix)
            let r2u = if o.wm.is_some() { self.obs_res(if fo { &f.lin } else { &f.x }, &o.no_m(), p, if fp { &p.lin } else { &p.f }, fo, 0, None).unwrap_or(r2) } else { r2 };
            if self.x.at_pred && o.w > 0.0 && self.x.gz(&self.cam, o.cam, &(o.z + r2u / o.w), &mut gn) {
                let (a, b) = gn.split_at(nk);
                let mut zs = self.x.z0(f, o);
                for q in 0..nk {
                    let v = self.x.v.kd[o.cam][self.x.kidx[q]];
                    zs[0] += a[q] * v;
                    zs[1] += b[q] * v;
                }
                if o.pi != crate::pls::NOPLS {
                    // (PLS: `o.z` holds the shift of pls.rs, `z0` does not)
                    zs -= f.pls[o.pi as usize].c;
                }
                rhs += o.wres(zs - o.z);
                i6_zs = o.wres(zs - o.z);
                g0 = a;
                g1 = &b[..nk];
            }
            for q in 0..nk {
                let (j0, j1) = o.wcol_neg(g0[q], g1[q]);
                a2[(m, ck + q)] = sw * j0;
                a2[(m + 1, ck + q)] = sw * j1;
                // (the column stands for value - mean: CALMEAN)
                let v = self.x.dev_kd(o.cam, q);
                rhs[0] += j0 * v;
                rhs[1] += j1 * v;
                if q < 4 {
                    i6_jk[0][q] = j0;
                    i6_jk[1][q] = j1;
                    i6_dk[q] = v;
                }
            }
        }
        d2[m] = sw * rhs[0];
        d2[m + 1] = sw * rhs[1];
        if i6 {
            // (INGLOG6) one binary record per row entered (photo/mod.rs `ing6_on`: the layout)
            let mut b: Vec<u8> = Vec::with_capacity(700);
            let pi = |b: &mut Vec<u8>, v: i32| b.extend_from_slice(&v.to_le_bytes());
            let pd = |b: &mut Vec<u8>, v: Real| b.extend_from_slice(&f64::from(v).to_le_bytes());
            let pf = |b: &mut Vec<u8>, v: Real| b.extend_from_slice(&(f64::from(v) as f32).to_le_bytes());
            // (the deviations of the rhs: boxminus(x, lin) of both frames, whatever the Jacobians were taken at)
            let xo_l = &f.lin;
            let (hx, hl) = match hf {
                Some(h) => (h.x, h.lin),
                None => (crate::nav::Nav::default(), crate::nav::Nav::default()),
            };
            let ca = match hf {
                Some(h) => self.host_cam(h, p.hcam, false),
                None => p.ca,
            };
            for v in [f.id, o.id, o.cam as i32, 1, self.fr.back().map_or(-1, |x| x.id), hf.map_or(-1, |h| h.id), p.hcam as i32, self.x.nk as i32] {
                pi(&mut b, v);
            }
            for v3 in [f.x.p, xo_l.p, hx.p, hl.p, ca] {
                for i in 0..3 {
                    pd(&mut b, v3[i]);
                }
            }
            for v in [sw, r[0], r[1], r2[0], r2[1], d2[m], d2[m + 1]] {
                pf(&mut b, v);
            }
            for v3 in [p.f, p.lin] {
                for i in 0..3 {
                    pf(&mut b, v3[i]);
                }
            }
            for i in 0..3 {
                for j in 0..3 {
                    pf(&mut b, p.ra[(i, j)]);
                }
            }
            for (k, x) in [&f.x, xo_l].iter().enumerate() {
                for v in crate::nav::quat_of(&x.r) {
                    pf(&mut b, v);
                }
                if k == 1 {
                    for i in 0..3 {
                        pf(&mut b, f.x.v[i]);
                    }
                    for i in 0..3 {
                        pf(&mut b, xo_l.v[i]);
                    }
                }
            }
            for x in [&hx, &hl] {
                for v in crate::nav::quat_of(&x.r) {
                    pf(&mut b, v);
                }
            }
            let kh6: M26 = kh.fixed_view::<2, 6>(0, 0).into_owned();
            let jc_l = if cal { jc } else { M23::zeros() };
            for i in 0..2 {
                for j in 0..3 {
                    pf(&mut b, jd[(i, j)]);
                }
            }
            for i in 0..2 {
                for j in 0..6 {
                    pf(&mut b, jx[(i, j)]);
                }
            }
            for i in 0..2 {
                for j in 0..3 {
                    pf(&mut b, i6_jv[(i, j)]);
                }
            }
            for i in 0..2 {
                for j in 0..6 {
                    pf(&mut b, kh6[(i, j)]);
                }
            }
            for mj in [&jc_l, &i6_jto, &i6_jth] {
                for i in 0..2 {
                    for j in 0..3 {
                        pf(&mut b, mj[(i, j)]);
                    }
                }
            }
            let hc = p.hcam;
            for v3 in [self.cal_delta(o.cam), self.cal_delta(hc), self.tc[o.cam], self.tc0[o.cam], self.tc[hc], self.tc0[hc]] {
                for i in 0..3 {
                    pf(&mut b, v3[i]);
                }
            }
            for i in 0..2 {
                for q in 0..4 {
                    pf(&mut b, i6_jk[i][q]);
                }
            }
            for q in 0..4 {
                pf(&mut b, i6_dk[q]);
            }
            for k in 0..2 {
                pf(&mut b, i6_rsj[k][0]);
                pf(&mut b, i6_rsj[k][1]);
            }
            for k in 0..2 {
                pf(&mut b, i6_rsd[k]);
            }
            for k in 0..2 {
                pf(&mut b, i6_rsf[k]);
            }
            // (the chart turns with the host: obs_res_at's `body`; lifted / found-again flags)
            let body = (p.moved || cfg.body_chart || p.bc) && hf.is_some();
            pf(&mut b, if body { 1.0 } else { 0.0 });
            pf(&mut b, if lf { 1.0 } else { 0.0 });
            // (CALINTAT) the observation as the linearization points predict the intrinsics' Gz: rhs += wres(zs - z)
            pf(&mut b, i6_zs[0]);
            pf(&mut b, i6_zs[1]);
            st.ibin.extend_from_slice(&b);
        }
        p.a = a2;
        p.d = d2;
        st.n_ing += 1;
        true
    }
    /// A point changes host (its host is about to be eliminated): exact for its value; its rows are re-expressed in the
    /// new parameters, with the Jacobians of the change at the linearization points, and keep their residual.
    pub fn rehost(&self, lc: &mut LiftCache, st: &mut Stats, p: &mut Pt, hn: usize, dl: &V) {
        let cfg = &self.cfg;
        if cfg.lift && (p.moved || (p.a.nrows() > 0 && (!p.refs.is_empty() || !cfg.lift_back))) {
            // (lifted: a point that has rows and is being observed)
            self.rehost_lift(lc, st, p, hn, dl);
            return;
        }
        let (fej, k, ld) = (cfg.fej, self.k, self.ld);
        let (ho, hf) = (&self.fr[p.hi as usize], &self.fr[hn]);
        let dcl = self.host_cam(ho, p.hcam, fej) - self.host_cam(hf, p.hcam, fej);
        let dcc = self.host_cam(ho, p.hcam, false) - self.host_cam(hf, p.hcam, false);
        let mut rn = p.ra;
        {
            let y = p.ra * V3::new(p.f[0], p.f[1], 1.0) + p.f[2] * dcc;
            let yl = p.ra.transpose() * y;
            if !(yl.z > 0.7 * yl.norm()) {
                // seen from the new origin the point is far off the chart's axis: new chart
                let z = y.normalize();
                let c0: V3 = p.ra.column(0).into_owned();
                let c1: V3 = p.ra.column(1).into_owned();
                let mut xa = c0 - z * z.dot(&c0);
                if xa.norm() < 1e-3 {
                    xa = c1 - z * z.dot(&c1);
                }
                xa = xa.normalize();
                rn.set_column(0, &xa);
                rn.set_column(1, &z.cross(&xa));
                rn.set_column(2, &z);
            }
        }
        let fnn = Win::move_origin(&p.ra, &rn, &p.f, &dcc);
        let m = p.a.nrows();
        if m > 0 {
            let fnl = Win::move_origin(&p.ra, &rn, &p.lin, &dcl);
            // old parameters as a function of the new ones and of dc
            let (mut pf, mut pc) = (M::zeros(3, 3), M::zeros(3, 3));
            for a in 0..3 {
                let h = crate::prec!(1e-6, 4e-3);
                let mut e = V3::zeros();
                e[a] = h;
                let d1 = (Win::move_origin(&rn, &p.ra, &(fnl + e), &(-dcl)) - Win::move_origin(&rn, &p.ra, &(fnl - e), &(-dcl))) / (2.0 * h);
                let d2 = (Win::move_origin(&rn, &p.ra, &fnl, &(-(dcl + e))) - Win::move_origin(&rn, &p.ra, &fnl, &(-(dcl - e)))) / (2.0 * h);
                for i in 0..3 {
                    pf[(i, a)] = d1[i];
                    pc[(i, a)] = d2[i];
                }
            }
            let ap = cols(&p.a, 0, 3);
            let eold = &ap * self.pdev(p, &p.f) + p.a.columns(ld, k) * dl - &p.d;
            let tcs = skew(&self.tc[p.hcam]);
            let jcf = |h: &Fr| -> M {
                let x = if fej && h.blk { &h.lin } else { &h.x };
                let mut j = M::zeros(3, 6);
                set_s(&mut j, 0, 0, &M3::identity());
                set_s(&mut j, 0, 3, &(-x.r * tcs));
                j
            };
            let g = &ap * pc;
            add_blk(&mut p.a, 0, ld + ho.col, &(&g * jcf(ho)));
            sub_blk(&mut p.a, 0, ld + hf.col, &(&g * jcf(hf)));
            if self.cal_t[p.hcam] >= 0 {
                // (the two origins differ by (R_old - R_new) x the camera position in the body)
                let dr = (if fej && ho.blk { &ho.lin } else { &ho.x }).r - (if fej && hf.blk { &hf.lin } else { &hf.x }).r;
                add_blk(&mut p.a, 0, ld + self.cal_t[p.hcam] as usize, &(&g * dynm(&dr)));
            }
            set_blk(&mut p.a, 0, 0, &(&ap * pf));
            // (the Jacobians of the change are taken at the linearization points, where both forms of the deviation agree)
            self.set_lin(p, &fnl);
            p.d = p.a.columns(0, 3) * self.pdev(p, &fnn) + p.a.columns(ld, k) * dl - eold;
        }
        p.f = fnn;
        p.ra = rn;
        p.host = hf.id;
        p.hi = hn as i32;
        p.ca = self.host_cam(hf, p.hcam, false);
        st.n_rehost += 1;
    }
}

impl Win {
    /// `rehost` of a point with rows whose rows are on the device (GPURES=1, not lifted): the point's own quantities
    /// change here as in `rehost`; what its rows need (see k_store_rehost) is returned: [pf (3 x 3) | C old host
    /// (3 x 6) | C new host (3 x 6) | C camera position (3 x 3) | deviation before (3) | after (3)] (row-major), and the
    /// first columns of the old host, the new host, the camera position (-1: none)
    pub fn rehost_geo(&self, p: &mut Pt, hn: usize) -> ([Real; 60], [i32; 3]) {
        let fej = self.cfg.fej;
        let (ho, hf) = (&self.fr[p.hi as usize], &self.fr[hn]);
        let dcl = self.host_cam(ho, p.hcam, fej) - self.host_cam(hf, p.hcam, fej);
        let dcc = self.host_cam(ho, p.hcam, false) - self.host_cam(hf, p.hcam, false);
        let mut rn = p.ra;
        {
            let y = p.ra * V3::new(p.f[0], p.f[1], 1.0) + p.f[2] * dcc;
            let yl = p.ra.transpose() * y;
            if !(yl.z > 0.7 * yl.norm()) {
                let z = y.normalize();
                let c0: V3 = p.ra.column(0).into_owned();
                let c1: V3 = p.ra.column(1).into_owned();
                let mut xa = c0 - z * z.dot(&c0);
                if xa.norm() < 1e-3 {
                    xa = c1 - z * z.dot(&c1);
                }
                xa = xa.normalize();
                rn.set_column(0, &xa);
                rn.set_column(1, &z.cross(&xa));
                rn.set_column(2, &z);
            }
        }
        let fnn = Win::move_origin(&p.ra, &rn, &p.f, &dcc);
        let fnl = Win::move_origin(&p.ra, &rn, &p.lin, &dcl);
        let (mut pf, mut pc) = (M3::zeros(), M3::zeros());
        for a in 0..3 {
            let h = crate::prec!(1e-6, 4e-3);
            let mut e = V3::zeros();
            e[a] = h;
            let d1 = (Win::move_origin(&rn, &p.ra, &(fnl + e), &(-dcl)) - Win::move_origin(&rn, &p.ra, &(fnl - e), &(-dcl))) / (2.0 * h);
            let d2 = (Win::move_origin(&rn, &p.ra, &fnl, &(-(dcl + e))) - Win::move_origin(&rn, &p.ra, &fnl, &(-(dcl - e)))) / (2.0 * h);
            for i in 0..3 {
                pf[(i, a)] = d1[i];
                pc[(i, a)] = d2[i];
            }
        }
        let tcs = skew(&self.tc[p.hcam]);
        let jcf = |h: &Fr| -> nalgebra::SMatrix<Real, 3, 6> {
            let x = if fej && h.blk { &h.lin } else { &h.x };
            let mut j = nalgebra::SMatrix::<Real, 3, 6>::zeros();
            j.fixed_view_mut::<3, 3>(0, 0).copy_from(&M3::identity());
            j.fixed_view_mut::<3, 3>(0, 3).copy_from(&(-x.r * tcs));
            j
        };
        let (co, cf) = (pc * jcf(ho), pc * jcf(hf));
        let mut out = [0.0 as Real; 60];
        for i in 0..3 {
            for j in 0..3 {
                out[3 * i + j] = pf[(i, j)];
            }
            for j in 0..6 {
                out[9 + 6 * i + j] = co[(i, j)];
                out[27 + 6 * i + j] = cf[(i, j)];
            }
        }
        let mut tcol = -1;
        if self.cal_t[p.hcam] >= 0 {
            let dr = (if fej && ho.blk { &ho.lin } else { &ho.x }).r - (if fej && hf.blk { &hf.lin } else { &hf.x }).r;
            let ct = pc * dr;
            for i in 0..3 {
                for j in 0..3 {
                    out[45 + 3 * i + j] = ct[(i, j)];
                }
            }
            tcol = self.cal_t[p.hcam];
        }
        let dold = self.pdev(p, &p.f);
        let cols = [ho.col as i32, hf.col as i32, tcol];
        self.set_lin(p, &fnl);
        let dnew = self.pdev(p, &fnn);
        out[54..57].copy_from_slice(dold.as_slice());
        out[57..60].copy_from_slice(dnew.as_slice());
        p.f = fnn;
        p.ra = rn;
        p.host = hf.id;
        p.hi = hn as i32;
        p.ca = self.host_cam(hf, p.hcam, false);
        (out, cols)
    }
}

/// (slide) the point goes: nothing raw left and nothing to come (`last_fr` of the newest frame `back_id` or earlier),
/// or nothing at all; not one kept for a keyrig (HIST). The caller also spares a point the front end holds in its
/// retry window (PHRETRY, `Photo::is_rt`).
pub(crate) fn gone_pt(p: &Pt, last_fr: &[i32], id: i32, back_id: i32) -> bool {
    p.refs.is_empty() && !p.keep && (p.a.nrows() == 0 || last_fr[id as usize] <= back_id)
}

impl Brk {
    /// the frame up to which `last_fr` of the track `id` means that nothing is to come, at the newest frame
    /// `back_id`: `back_id` itself when `last_fr` is the track's last frame in the file. With `causal` (HOLD, PLACE)
    /// `last_fr` of a track of the file is the newest frame it was seen in so far, and a track seen in the newest
    /// frame is taken to go on: `back_id` - 1. (For a track without gaps this is the rule of the file, one frame
    /// late at the track's end. The front end's points set `last_fr` themselves and are not concerned.)
    #[inline]
    pub(crate) fn lf_lim(&self, id: i32, back_id: i32) -> i32 {
        if self.causal && id < self.ph.id0 {
            back_id - 1
        } else {
            back_id
        }
    }
    /// a frame gets its dense columns and its linearization point
    pub fn ensure_blk(&mut self, fi: usize) {
        if self.w.fr[fi].blk {
            return;
        }
        let k = self.w.k;
        let f = &mut self.w.fr[fi];
        f.blk = true;
        f.col = k;
        f.lin = f.x;
        self.add_cols(15);
    }
    /// which points have raw observations, the active set, the indices of the hosts, the layout of the solve
    pub fn build_refs(&mut self) {
        self.build_refs_f(true);
    }
    /// PROB=k: a point that has no rows yet takes part in the solve (and can give rows) only once its raw observations
    /// span k frames, or (PROBST=1) once two cameras saw it in the same frame. A point that the front end creates and
    /// loses within a frame or two (exposure transient, moving object) then never enters. Until it is admitted it has
    /// no raw observations as far as the estimator is concerned (they stay on their frames and leave with them); its
    /// distance is triangulated at every frame (add_frame) for the front end's prediction. `filter` = false: the
    /// observations of the points on probation are listed too.
    pub fn build_refs_f(&mut self, filter: bool) {
        let _t = Tic::new("b:refs");
        {
            // (the points in the order of their ids and a table from the id to the position: one tree search per
            //  observation costs more than everything else here; with ids spread too far apart, the searches)
            let base = self.pt.keys().next().copied().unwrap_or(0) as i64;
            let span = (self.pt.keys().next_back().copied().unwrap_or(0) as i64 - base + 1) as usize;
            let dense = span <= 64 * self.pt.len() + 4096;
            let mut ps: Vec<&mut Pt> = Vec::with_capacity(self.pt.len());
            let tab = &mut self.scratch.slot;
            tab.clear();
            if dense {
                tab.resize(span, u32::MAX);
            }
            for (id, p) in self.pt.iter_mut() {
                p.refs.clear();
                if dense {
                    tab[(*id as i64 - base) as usize] = ps.len() as u32;
                    ps.push(p);
                }
            }
            if dense {
                for (fi, f) in self.w.fr.iter().enumerate() {
                    for (oi, o) in f.obs.iter().enumerate() {
                        let x = o.id as i64 - base;
                        let s = if x >= 0 && (x as usize) < span { tab[x as usize] } else { u32::MAX };
                        assert!(s != u32::MAX, "observation of a point that does not exist");
                        ps[s as usize].refs.push(Ref { fi, oi });
                    }
                }
            } else {
                drop(ps);
                for (fi, f) in self.w.fr.iter().enumerate() {
                    for (oi, o) in f.obs.iter().enumerate() {
                        self.pt.get_mut(&o.id).expect("observation of a point that does not exist").refs.push(Ref { fi, oi });
                    }
                }
            }
        }
        let (prob, prob_stereo) = (self.w.cfg.prob, self.w.cfg.prob_stereo);
        if prob > 0 && filter {
            for p in self.pt.values_mut() {
                if p.adm || p.refs.is_empty() {
                    continue;
                }
                let (mut nf, mut last, mut st) = (0, usize::MAX, false);
                for rf in &p.refs {
                    // (ordered by frame: two in one frame are two cameras)
                    if rf.fi != last {
                        nf += 1;
                        last = rf.fi;
                    } else {
                        st = true;
                    }
                }
                if p.a.nrows() > 0 || nf >= prob || (st && prob_stereo) {
                    p.adm = true;
                    self.st.n_adm += 1;
                } else {
                    p.refs.clear();
                }
            }
        }
        // (lifted and transported: the rows of a point not observed now still say something of the dense variables)
        let lift = self.w.cfg.lift;
        for p in self.pt.values_mut() {
            p.act = !p.refs.is_empty() || (lift && p.moved && p.a.nrows() > 0);
        }
        self.window_layout();
    }
    /// the indices of the hosts, the layout of the solve (first column of every frame, number of columns)
    fn window_layout(&mut self) {
        if self.w.cfg.host {
            let mut idx: BTreeMap<i32, i32> = BTreeMap::new();
            for (i, f) in self.w.fr.iter().enumerate() {
                idx.insert(f.id, i as i32);
            }
            for p in self.pt.values_mut() {
                p.hi = *idx.get(&p.host).unwrap_or(&-1);
            }
        }
        let w = &mut self.w;
        w.off.resize(w.fr.len(), 0);
        let mut nr = 0;
        for i in 0..w.fr.len() {
            w.off[i] = if w.fr[i].blk {
                w.fr[i].col
            } else {
                nr += 1;
                w.k + 15 * (nr - 1)
            };
        }
        w.n = w.k + 15 * nr;
    }
    /// observations marked as used (id < 0) leave their frames
    pub fn purge(&mut self) {
        for f in self.w.fr.iter_mut() {
            f.obs.retain(|o| o.id >= 0);
        }
        self.build_refs();
    }
    /// The raw observations of these points in the frames 0..old_max become rows (call after build_refs()).
    /// INGALL=0 (or only_that): only the observations of the frame `only` are linearized, the others stay raw.
    pub fn process_points(&mut self, ids: &[i32], old_max: i64, only: Option<usize>, only_that: bool) {
        if self.w.cfg.host {
            for id in ids {
                let hi = self.pt[id].hi;
                if hi >= 0 {
                    self.ensure_blk(hi as usize);
                }
            }
        }
        let _t = Tic::new("b:process");
        self.lc.row_map.clear();
        let dl = if self.w.cfg.lift { self.w.dense_delta() } else { V::zeros(0) };
        let ing_all = self.w.cfg.ing_all;
        let _ti = Tic::new("b:proc:ingest");
        let wanted = |rf: &Ref| rf.fi as i64 <= old_max && ((ing_all && !only_that) || only.is_none() || Some(rf.fi) == only);
        // (GPURES: the rows on the device; checked: from the same state as the host's, compared after it)
        #[cfg(feature = "cuda")]
        #[allow(unused_mut)]
        let mut pm_dev: Option<crate::dstore::Ingested> = None;
        #[allow(unused_mut)]
        let mut host_was = false;
        #[cfg(feature = "cuda")]
        if self.ds_act() {
            match self.ds_process(ids, &wanted) {
                Some((ing, used, cnt)) if self.ds_on() => {
                    self.st.n_behind += cnt[0];
                    self.st.n_gate += cnt[1];
                    self.st.n_ing += cnt[2];
                    self.st.n_proc += ids.len() as i64;
                    for rf in used {
                        self.w.fr[rf.fi].obs[rf.oi].id = -1;
                    }
                    drop(_ti);
                    if ing.rows > 0 {
                        // (the rows the points gave up, as a triangle with their Gram matrix)
                        let pm = ing.rows();
                        self.ingest_rows(&pm);
                        self.st.n_ing_rows += ing.rows as i64 - pm.nrows() as i64;
                    }
                    if ids.is_empty() && !self.w.fr.iter().any(|f| f.obs.iter().any(|o| o.id < 0)) {
                        return;
                    }
                    self.purge();
                    return;
                }
                Some((ing, _, _)) => pm_dev = Some(ing),
                None => host_was = self.ds_host_begin(),
            }
        }
        if !self.w.cfg.lift && !self.w.cfg.chk && self.w.truth.is_none() && self.w.cfg.gauge == 0 {
            // The points are independent of each other: in parallel, each task with its own counters (of an
            // observation only "behind the camera", "gated", "linearized" are counted here); the observations used
            // are marked afterwards. (The lifted points share the maps between frames, the checks draw from one
            // generator and the simulation's diagnostics are sums whose order shows in the last digit: those go one
            // by one, below.)
            let w = &self.w;
            let uon = crate::photo::obs_use_on();
            let mut ps = Brk::select_mut(&mut self.pt, ids);
            let res: Vec<(Stats, Vec<Ref>, Vec<(i32, i32, usize, u8)>)> = ps
                .par_iter_mut()
                .with_min_len(8)
                .map(|p| {
                    let p: &mut Pt = p;
                    let (mut st, mut lc, mut used, mut uv) = (Stats::default(), LiftCache::default(), Vec::new(), Vec::new());
                    for ri in 0..p.refs.len() {
                        let rf = p.refs[ri];
                        if wanted(&rf) {
                            let o = w.fr[rf.fi].obs[rf.oi];
                            let (g0, b0) = (st.n_gate, st.n_behind);
                            let ok = w.ingest_ob(&mut lc, &mut st, rf.fi, &o, p, &dl);
                            if uon {
                                uv.push((w.fr[rf.fi].id, o.id, o.cam, use_code(ok, st.n_gate > g0, st.n_behind > b0)));
                            }
                            used.push(rf);
                        }
                    }
                    (st, used, uv)
                })
                .collect();
            drop(ps);
            for (st, used, uv) in res {
                crate::photo::obs_use_write(&uv);
                crate::photo::ing_write(&st.ilog);
                crate::photo::ing6_write(&st.ibin);
                self.st.n_behind += st.n_behind;
                self.st.n_gate += st.n_gate;
                self.st.n_ing += st.n_ing;
                self.st.g2i[0] += st.g2i[0];
                self.st.g2i[1] += st.g2i[1];
                for rf in used {
                    self.w.fr[rf.fi].obs[rf.oi].id = -1;
                }
                self.st.n_proc += 1;
            }
        } else {
            for id in ids {
                let p = self.pt.get_mut(id).expect("point");
                for ri in 0..p.refs.len() {
                    let rf = p.refs[ri];
                    if wanted(&rf) {
                        let o = self.w.fr[rf.fi].obs[rf.oi];
                        let (g0, b0) = (self.st.n_gate, self.st.n_behind);
                        let ok = self.w.ingest_ob(&mut self.lc, &mut self.st, rf.fi, &o, p, &dl);
                        if crate::photo::obs_use_on() {
                            let c = use_code(ok, self.st.n_gate > g0, self.st.n_behind > b0);
                            crate::photo::obs_use_write(&[(self.w.fr[rf.fi].id, o.id, o.cam, c)]);
                        }
                        if !self.st.ilog.is_empty() {
                            crate::photo::ing_write(&std::mem::take(&mut self.st.ilog));
                        }
                        if !self.st.ibin.is_empty() {
                            crate::photo::ing6_write(&std::mem::take(&mut self.st.ibin));
                        }
                        self.w.fr[rf.fi].obs[rf.oi].id = -1;
                    }
                }
                self.st.n_proc += 1;
            }
        }
        drop(_ti);
        let pm = self.reduce_blocks_pm(ids, 3);
        #[cfg(feature = "cuda")]
        if let Some(pd) = pm_dev {
            // (checked: the rows to the dense block, by their Gram matrices, and the triangle made from the device's;
            //  then the points' rows)
            let gh = pm.map(|x| x as f64).tr_mul(&pm.map(|x| x as f64));
            let gs = gh.amax().max(1e-300);
            crate::prof::count("res: chk ingest rows to the dense block (Gram, rel.)", ((&gh - &pd.g).amax() / gs) as Real);
            let t = pd.rows().map(|x| x as f64);
            crate::prof::count("res: chk ingest triangle of the rows to the dense block (Gram, rel.)", ((&gh - t.tr_mul(&t)).amax() / gs) as Real);
            if pm.nrows() != pd.rows {
                crate::prof::count("res: chk ingest, row counts differ", 1.0);
            }
            self.ds_check("res: chk ingest");
        }
        self.ingest_rows(&pm);
        self.ds_host_end(host_was);
        if ids.is_empty() && !self.w.fr.iter().any(|f| f.obs.iter().any(|o| o.id < 0)) {
            // (no observation was used or dropped: the lists of the last build_refs stand)
            return;
        }
        self.purge();
    }
    /// One QR per point on its own columns: the rows left without them go to the dense block (points with more than
    /// min_rows rows). This is the per-point reduction of the linear block; `ingest_rows` is the accumulation.
    pub fn reduce_blocks(&mut self, ids: &[i32], min_rows: usize) {
        let pm = self.reduce_blocks_pm(ids, min_rows);
        self.ingest_rows(&pm);
    }
    /// `reduce_blocks` without the ingestion: the rows for the dense block
    pub fn reduce_blocks_pm(&mut self, ids: &[i32], min_rows: usize) -> M {
        let (k, ld) = (self.w.k, self.w.ld);
        let _tr = Tic::new("b:proc:reduce");
        let mut ps = Brk::select_mut(&mut self.pt, ids);
        let pend: Vec<M> = ps
            .par_iter_mut()
            .with_min_len(8)
            .map(|p| {
                let p: &mut Pt = p;
                let m = p.a.nrows();
                if m <= min_rows {
                    return M::zeros(0, 0);
                }
                let mut t = M::zeros(m, ld + k + 1);
                set_blk(&mut t, 0, 0, &p.a);
                t.view_mut((0, ld + k), (m, 1)).copy_from(&p.d);
                let piv = partial_qr(&mut t, ld, crate::prec!(1e-11, 1e-5));
                p.a = blk(&t, 0, 0, piv, ld + k);
                p.d = V::from_fn(piv, |i, _| t[(i, ld + k)]);
                blk(&t, piv, ld, m - piv, k + 1)
            })
            .collect();
        drop(ps);
        drop(_tr);
        let mut np = 0;
        for q in &pend {
            np += q.nrows();
        }
        let mut pm = M::zeros(np, k + 1);
        np = 0;
        for q in &pend {
            if q.nrows() > 0 {
                set_blk(&mut pm, np, 0, q);
                np += q.nrows();
            }
        }
        pm
    }
    /// RELIN: the linearization point of a frame is moved to its current estimate (the rows that involve it are
    /// re-expressed exactly) before new rows are made.
    pub fn recenter(&mut self, fi: usize) {
        let f = &mut self.w.fr[fi];
        if !f.blk {
            return;
        }
        let dlt = boxminus(&f.x, &f.lin);
        let ld = self.w.ld;
        self.dx -= self.rx.columns(f.col, 15) * dlt;
        for p in self.pt.values_mut() {
            if p.a.nrows() > 0 {
                p.d -= p.a.columns(ld + f.col, 15) * dlt;
            }
        }
        f.lin = f.x;
    }
    /// the points hosted in frame fi move to another host: the newest keyframe (the oldest one left, if asked)
    pub fn rehost_all(&mut self, fi: usize, oldest: bool) {
        self.rehost_all_h(fi, oldest, false)
    }
    /// `stay` (HIST): the points kept without observations do not move (their host becomes a historical keyrig)
    pub fn rehost_all_h(&mut self, fi: usize, oldest: bool, stay: bool) {
        if !self.w.cfg.host {
            return;
        }
        let nr = self.nr();
        let nf = self.w.fr.len();
        let mut ht: i64 = -1;
        let mut i = 0;
        while i + nr < nf {
            if i != fi && self.w.fr[i].kf && !(oldest && ht >= 0) {
                ht = i as i64;
            }
            i += 1;
        }
        if ht < 0 {
            ht = if fi + 1 < nf { fi as i64 + 1 } else { fi as i64 - 1 };
        }
        let ht = ht as usize;
        let _t = Tic::new("b:rehost");
        let mut any = false;
        for p in self.pt.values() {
            any = any || (p.hi == fi as i32 && p.a.nrows() > 0);
        }
        if any {
            self.ensure_blk(ht);
            self.ensure_blk(fi);
        }
        let dl = self.w.dense_delta();
        let mut moved = Vec::new();
        // (GPURES: the rows of the points that move come to the host for it, and go back)
        #[allow(unused_variables)]
        let rh_ids: Vec<i32> = if self.ds_act() { self.pt.iter().filter(|(_, p)| p.hi == fi as i32 && p.slot >= 0 && p.a.nrows() > 0).map(|(id, _)| *id).collect() } else { Vec::new() };
        #[cfg(feature = "cuda")]
        if self.ds_on() && !crate::config::env_set("RESPULL") {
            // (the rows change on the device: the host computes per point what they need)
            let w = &self.w;
            let mut ps: Vec<&mut Pt> = self.pt.values_mut().filter(|p| p.hi == fi as i32).collect();
            let geo: Vec<Option<(i32, [Real; 60], [i32; 3])>> = ps
                .par_iter_mut()
                .with_min_len(8)
                .map(|p| {
                    if p.slot >= 0 && p.a.nrows() > 0 {
                        let s = p.slot;
                        let (g, c) = w.rehost_geo(p, ht);
                        Some((s, g, c))
                    } else {
                        w.rehost(&mut LiftCache::default(), &mut Stats::default(), p, ht, &dl);
                        None
                    }
                })
                .collect();
            self.st.n_rehost += ps.len() as i64;
            drop(ps);
            let mut ip = Vec::new();
            let mut rp = Vec::new();
            for (s, g, c) in geo.into_iter().flatten() {
                ip.extend_from_slice(&[s, c[0], c[1], c[2]]);
                rp.extend_from_slice(&g);
            }
            self.ds_rehost(&ip, &rp, &dl);
            return;
        }
        #[cfg(feature = "cuda")]
        if self.ds_on() {
            self.ds_pull(&rh_ids);
        }
        if !self.w.cfg.lift {
            // (the points are independent of each other, and a change of host counts nothing but itself)
            let w = &self.w;
            let mut ps: Vec<&mut Pt> = self.pt.values_mut().filter(|p| p.hi == fi as i32 && !(stay && (p.bc || p.anch))).collect();
            ps.par_iter_mut().with_min_len(8).for_each(|p| w.rehost(&mut LiftCache::default(), &mut Stats::default(), p, ht, &dl));
            self.st.n_rehost += ps.len() as i64;
            drop(ps);
            #[cfg(feature = "cuda")]
            if self.ds_act() {
                self.ds_push(&rh_ids);
            }
        } else {
            for (id, p) in self.pt.iter_mut() {
                if p.hi == fi as i32 {
                    if p.a.nrows() > 0 {
                        moved.push(*id);
                    }
                    self.w.rehost(&mut self.lc, &mut self.st, p, ht, &dl);
                }
            }
        }
        if self.w.cfg.lift_dbg {
            let mut nh = 0;
            for p in self.pt.values() {
                nh += (p.hi == ht as i32) as i32;
            }
            eprintln!(
                "LIFTDBG frame {}: host {}{} -> {}, points with rows moved {}, now hosted there {}",
                self.w.fr.back().unwrap().id,
                self.w.fr[fi].id,
                if self.w.fr[fi].kf { " (keyframe)" } else { "" },
                self.w.fr[ht].id,
                moved.len(),
                nh
            );
        }
        if self.w.cfg.lift && !moved.is_empty() {
            // (the rows a transport leaves without the point go to the dense block)
            self.reduce_blocks(&moved, 0);
        }
    }
    /// (the inertial samples across the frame stay with the next one: the transport needs them)
    pub fn erase_frame(&mut self, fi: usize) {
        if self.w.cfg.lift && fi > 0 && fi + 1 < self.w.fr.len() {
            let mut v = self.w.fr[fi].imu_raw.clone();
            v.extend_from_slice(&self.w.fr[fi + 1].imu_raw);
            self.w.fr[fi + 1].imu_raw = v;
        }
        self.w.fr.remove(fi);
        // The lists of raw observations follow (they were made by `build_refs` since the last change of the
        // observations): the observations left on the frame go, the frames behind it move up. What `build_refs`
        // would make now, without looking every observation up again: no point gains an observation, so none is
        // admitted (PROB). (Lifted points: their place in the active set depends on more; the lists are rebuilt.)
        if !self.w.cfg.lift {
            for p in self.pt.values_mut() {
                if !p.refs.is_empty() {
                    p.refs.retain(|r| r.fi != fi);
                    for r in p.refs.iter_mut() {
                        if r.fi > fi {
                            r.fi -= 1;
                        }
                    }
                    p.act = !p.refs.is_empty();
                }
            }
            self.refs_fresh = true;
        }
    }
    /// the inertial factor between two consecutive frames becomes rows of the dense block (if it is still raw)
    fn ingest_imu(&mut self, gi: usize, hi: usize) {
        if self.w.fr[hi].imu.is_empty() {
            return;
        }
        self.ensure_blk(gi);
        self.ensure_blk(hi);
        let _t = Tic::new("b:imu");
        let k = self.w.k;
        let (g, h) = (&self.w.fr[gi], &self.w.fr[hi]);
        let mut jc = crate::calx::MIC::zeros();
        let (mut j, r) = if self.w.x.imu_on() {
            let (j, r, c) = self.w.imu_lin_c(&g.x, h, &h.x);
            jc = c;
            if self.w.cfg.chk {
                self.w.imu_check(&mut self.st, g, h);
            }
            (j, r)
        } else {
            self.w.imu_lin(&g.x, h, &h.x)
        };
        if self.w.cfg.fej_imu {
            // Jacobians at the linearization points of the two frames, residual at the current estimates
            if self.w.x.imu_on() {
                // (and at the current calibration)
                let (j2, _, c2) = self.w.imu_lin_c(&g.lin, h, &h.lin);
                j = j2;
                jc = c2;
            } else {
                j = self.w.imu_lin(&g.lin, h, &h.lin).0;
            }
        }
        let mut jl: M15 = j.fixed_view::<15, 15>(0, 0).into_owned();
        let mut jr_: M15 = j.fixed_view::<15, 15>(0, 15).into_owned();
        if self.w.cfg.fej_oc {
            // FEJ=3: made to vanish along the rotation about gravity at the linearization points of the two frames
            // (centre midway between the two frames: see `ingest_ob`)
            let c = 0.5 * (g.lin.p + h.lin.p);
            let (ng, nh) = (crate::gauge::yaw_dir(&g.lin, &c), crate::gauge::yaw_dir(&h.lin, &c));
            let nn = ng.norm_squared() + nh.norm_squared();
            let gv: V15 = (jl * ng + jr_ * nh) / nn;
            if self.st.oc_ok(1, gv.norm() * nn.sqrt(), (jl.norm_squared() + jr_.norm_squared()).sqrt(), self.w.cfg.oc_max) {
                jl -= gv * ng.transpose();
                jr_ -= gv * nh.transpose();
            }
        }
        if self.w.cfg.gauge > 0 {
            self.w.gauge_imu(&mut self.st.ga, g, h, &jl, &jr_);
        }
        let mut p = M::zeros(15, k + 1);
        set_s(&mut p, 0, g.col, &jl);
        set_s(&mut p, 0, h.col, &jr_);
        let mut rhs: V15 = jl * boxminus(&g.x, &g.lin) + jr_ * boxminus(&h.x, &h.lin) - r;
        for &(col, q) in &self.w.x.icols {
            let jq: V15 = jc.column(q).into_owned();
            set_s(&mut p, 0, col, &jq);
            rhs += jq * self.w.x.dev_imu(col, q);
        }
        set_s(&mut p, 0, k, &rhs);
        if crate::inglog8::on() {
            // (INGLOG8) the residual at the linearization points too, for the record
            let r_lin = if self.w.x.imu_on() { self.w.imu_lin_c(&g.lin, h, &h.lin).1 } else { self.w.imu_lin(&g.lin, h, &h.lin).1 };
            self.ing8_imu(gi, hi, &r, &r_lin, &rhs, &jl, &jr_, &jc);
        }
        self.ingest_rows(&p);
        self.w.fr[hi].imu.clear();
    }
    /// the 15 scalars of frame fi leave the dense block: latents (LAT), or eliminated with the policy POL
    fn elim_states(&mut self, fi: usize, kind: usize) {
        if self.w.cfg.rmax > 0 {
            self.to_latents(fi);
            self.erase_frame(fi);
            self.compress_latents();
        } else {
            let col = self.w.fr[fi].col;
            if self.w.cfg.pol == 2 {
                self.elim_block_known(col, 15, kind);
            } else {
                // velocity and biases first: no point depends on them, the elimination is exact
                let order: Vec<usize> = (col + 6..col + 15).chain(col..col + 6).collect();
                self.elim_scalars(&order, kind);
            }
            self.erase_frame(fi);
        }
    }
    pub fn elim_frame(&mut self, fi: usize, is_kf: bool) {
        if std::mem::take(&mut self.refs_fresh) {
            // (the frame before this one was just eliminated and the lists followed: `erase_frame`)
            self.window_layout();
        } else {
            self.build_refs();
        }
        let cfg = self.w.cfg.clone();
        if cfg.relin == 1 {
            self.recenter(fi);
        } else if cfg.relin == 2 {
            for i in 0..self.w.fr.len() {
                self.recenter(i);
            }
        }
        // (HIST) a keyframe that leaves: does it become a historical keyrig? If not, its kept points move to the
        // keyrig of its cell or go
        let to_hist = is_kf && self.hist_on() && self.hist_wants(fi);
        // a matcher rig takes none of the frame's photometric points unless MRPHPTS=1: they go as for a
        // keyframe that is not adopted (the matcher observations are then the only difference to its points)
        // (PLACE, place.rs) a place rig takes none of them either: its points are made from its "K" pixels
        let take_pts = to_hist && !(self.mr.o.on && self.mr.pending == self.w.fr[fi].id && !self.mr.o.ph_pts) && !(self.place.on && self.place.pending == self.w.fr[fi].id);
        if is_kf && self.hist_on() && self.w.fr[fi].kf {
            self.hist_orphans(fi, take_pts);
        }
        self.rehost_all_h(fi, cfg.lift && cfg.lift_oldest && is_kf, take_pts);
        let old_max = self.w.fr.len() as i64 - 1 - self.nr() as i64;
        let mut ids: Vec<i32> = self.w.fr[fi].obs.iter().map(|o| o.id).collect();
        ids.sort();
        ids.dedup();
        let mut proc = Vec::new();
        for id in ids {
            let p = &self.pt[&id];
            if !is_kf && (cfg.drop_nk || !self.w.mature(p)) {
                // a non-keyframe's observation of a point not yet mature is not used
                for rf in &p.refs {
                    if rf.fi == fi {
                        self.w.fr[fi].obs[rf.oi].id = -1;
                        self.st.n_drop_imm += 1;
                    }
                }
                continue;
            }
            proc.push(id);
        }
        // (a non-keyframe that leaves takes only its own observations with it)
        self.process_points(&proc, old_max, Some(fi), !is_kf);
        if !is_kf && cfg.nk_imu && !cfg.drop_nk {
            // NKIMU=1: a non-keyframe goes like a keyframe, by exact means for the dense block: its two inertial factors
            // are linearized and its 15 scalars eliminated (or made latents); the frames before and after it stay tied by
            // the rows this leaves. Its observations of mature points have just been linearized.
            self.ingest_imu(fi - 1, fi);
            self.ingest_imu(fi, fi + 1);
            // (RTS, rts.rs) the record of the frame: its 15 scalars leave
            if self.rts.on {
                self.rts_frame(fi, false);
            }
            self.elim_states(fi, 0);
            self.st.n_non_kf += 1;
            return;
        }
        if is_kf {
            // (fi = 0) its inertial factor to the next frame is linearized, then its 15 scalars go
            self.ingest_imu(0, 1);
            if to_hist {
                // (RTS, rts.rs) the record of the frame: its velocity and biases leave, its pose stays as a keyrig
                if self.rts.on {
                    self.rts_frame(0, true);
                }
                self.hist_adopt(0);
            } else {
                // (RTS, rts.rs) the record of the frame: its 15 scalars leave
                if self.rts.on {
                    self.rts_frame(0, false);
                }
                self.elim_states(0, 1);
            }
        } else {
            // (RTS, rts.rs) the record of the frame: its 15 scalars leave (its pose by its visual rows, its velocity and
            // biases with its merged inertial factors). (RTS, open) the design names only `elim_states` and
            // `hist_adopt`; this path also eliminates every scalar of the frame from the dense block, so it gets
            // the same record (without it most frames of a run, the non-keyframes, would keep their causal state)
            if self.rts.on {
                self.rts_frame(fi, false);
            }
            // its pose goes by its visual rows; its two inertial factors become one over the merged samples
            let mut merged = self.w.fr[fi].imu.clone();
            merged.extend_from_slice(&self.w.fr[fi + 1].imu);
            let mut merged_ds = self.w.fr[fi].ds.clone();
            merged_ds.extend_from_slice(&self.w.fr[fi + 1].ds);
            self.w.fr[fi + 1].ds = merged_ds;
            let prev = self.w.fr[fi - 1].x;
            let linv = self.w.linv_of(&merged, &prev);
            let nx = &mut self.w.fr[fi + 1];
            nx.imu = merged;
            nx.linv = linv;
            let col = self.w.fr[fi].col;
            if amax(&cols(&self.rx, col + 6, 9)) == 0.0 {
                self.elim_free(col + 6, 9);
                self.elim_scalars(&(col..col + 6).collect::<Vec<usize>>(), 0);
            } else {
                let order: Vec<usize> = (col + 6..col + 15).chain(col..col + 6).collect();
                self.elim_scalars(&order, 0);
            }
            self.erase_frame(fi);
            self.st.n_non_kf += 1;
        }
    }
    pub fn slide(&mut self) {
        let _ts = Tic::new("b:slide");
        // (CONS, cons.rs) the marginal of the calibration columns before anything is ingested (None when CONS is off)
        let cons_snap = self.cons_snapshot();
        // (PLS) the shifts of the raw observations at the estimates the solve left
        self.pls_refresh();
        // (timing.rs) the motion tables of the frames at the estimates the solve left
        self.rs_refresh();
        self.refs_fresh = false;
        let cfg = self.w.cfg.clone();
        if !self.init_done {
            if self.w.fr.len() <= cfg.nr.max(cfg.ninit) {
                // (CONS) every exit of the slide closes the bracket
                self.cons_rewrite(cons_snap);
                return;
            }
            self.init_done = true;
            if cfg.init_step > 0 {
                self.nr_now = (self.w.fr.len() - 1).saturating_sub(cfg.init_step).max(cfg.nr);
            }
        } else if self.nr_now > cfg.nr {
            self.nr_now = self.nr_now.saturating_sub(cfg.init_step).max(cfg.nr);
        }
        let nr = self.nr();
        // (at the first slide many frames leave the newest NR at once, and with few keyframes some are eliminated before
        //  the others are classified: every one of them gets its columns first, since their observations are linearized)
        let mut i = 0;
        while i + nr < self.w.fr.len() {
            self.ensure_blk(i);
            i += 1;
        }
        loop {
            let mut fi = None;
            let mut i = 0;
            while i + nr < self.w.fr.len() {
                if !self.w.fr[i].cls {
                    fi = Some(i);
                    break;
                }
                i += 1;
            }
            let fi = match fi {
                Some(f) => f,
                None => break,
            };
            self.w.fr[fi].cls = true;
            self.ensure_blk(fi);
            let fid = self.w.fr[fi].id;
            let first = self.last_kf_id < 0;
            let mut kf = first;
            if !kf {
                let mut common = 0usize;
                for id in &self.w.fr[fi].ids {
                    common += self.last_kf_ids.binary_search(id).is_ok() as usize;
                }
                kf = (common as Real) < cfg.kf_thr * self.last_kf_ids.len() as Real || fid - self.last_kf_id >= cfg.kf_gap;
            }
            // a query frame of the match file is a keyframe (it is to become a matcher rig)
            let query = self.mr.is_query(fid);
            // (KFSHARP, kfsharp.rs) a keyframe also at the first sharp frame after the gap; KFSHARPONLY: the ordinary
            // rule's keyframe not at a smeared frame (never the first keyframe, never a query frame)
            if self.kfs.on {
                kf = self.kfs_judge(fi, kf, first, query);
            }
            // (PLACE, place.rs) a place frame of the tracks file is a keyframe (it is to become a place rig)
            kf = kf || query || self.place.is_frame(fid);
            if kf {
                self.w.fr[fi].kf = true;
                self.last_kf_id = fid;
                self.last_kf_ids = self.w.fr[fi].ids.clone();
                self.st.n_kf += 1;
                // (HIST) the kept points of the older keyframes are anchored before anything is eliminated; the
                // observations of the new keyframe are kept for the same use when it leaves
                if self.hist_on() {
                    self.hist_anchor_all(fi);
                    self.w.fr[fi].kobs = self.w.fr[fi].obs.clone();
                    if self.w.tm.on {
                        // (timing.rs) a keyrig has no velocity and no inertial samples: the observations at the moved
                        // pose are not kept for its anchors (their entries become unusable: no ray)
                        let rs = &self.w.tm;
                        for o in self.w.fr[fi].kobs.iter_mut() {
                            if rs.is(o) {
                                o.id = -1;
                            }
                        }
                    }
                    let f = &self.w.fr[fi];
                    let kc: Vec<V2> = f.obs.iter().map(|o| if o.pi == crate::pls::NOPLS || (o.pi as usize) >= f.pls.len() { V2::zeros() } else { f.pls[o.pi as usize].c }).collect();
                    self.w.fr[fi].kc = kc;
                }
                if cfg.host && cfg.rehost_every {
                    // (diagnostic) every point moves to the new keyframe at once, not when its host leaves
                    self.build_refs();
                    let nf = self.w.fr.len();
                    let sel = |p: &Pt| p.hi >= 0 && p.hi as usize != fi && p.hi as usize + nr < nf;
                    let his: Vec<usize> = self.pt.values().filter(|p| sel(p)).map(|p| p.hi as usize).collect();
                    for hi in his {
                        self.ensure_blk(hi);
                    }
                    let dl = self.w.dense_delta();
                    for p in self.pt.values_mut() {
                        if sel(p) {
                            self.w.rehost(&mut self.lc, &mut self.st, p, fi, &dl);
                        }
                    }
                }
                let mut nk = self.w.fr.iter().filter(|f| f.kf).count();
                while cfg.elim_max == 0 && nk > cfg.nkf {
                    self.elim_frame(0, true);
                    nk -= 1;
                    // (EARLY) non-keyframes still waiting behind it go with it
                    while self.w.fr[0].cls && !self.w.fr[0].kf {
                        self.elim_frame(0, true);
                    }
                }
            } else {
                if cfg.lift {
                    // a non-keyframe hosts nothing: its new points (no rows yet) move to the newest keyframe at once
                    self.build_refs();
                    self.rehost_all(fi, false);
                }
                if !cfg.early {
                    self.elim_frame(fi, false);
                }
            }
        }
        // ELIMMAX: the same eliminations at the front of the window (the keyframes beyond NKF, the non-keyframes that
        // waited behind them), a few per slide: what is not done now is done at the next slides
        let mut budget = if cfg.elim_max > 0 { cfg.elim_max } else { usize::MAX };
        while cfg.elim_max > 0 && budget > 0 && self.w.fr.len() > nr + 1 {
            let nk = self.w.fr.iter().filter(|f| f.kf).count();
            if !(nk > cfg.nkf || (self.w.fr[0].cls && !self.w.fr[0].kf)) {
                break;
            }
            self.elim_frame(0, true);
            budget -= 1;
        }
        if cfg.early {
            // EARLY=1: every observation on a frame older than the newest NR is linearized as soon as its point is mature
            // (at once with MATSIG large): keyframes and non-keyframes alike. A non-keyframe is eliminated when nothing raw
            // is left on it, or NKHOLD frames after it left the newest NR (what is still raw on it is then lost).
            self.build_refs();
            let old_max = self.w.fr.len() as i64 - 1 - nr as i64;
            let mut ids = Vec::new();
            for (id, p) in self.pt.iter() {
                if !self.w.mature(p) {
                    continue;
                }
                for rf in &p.refs {
                    if rf.fi as i64 <= old_max {
                        ids.push(*id);
                        break;
                    }
                }
            }
            if !ids.is_empty() {
                self.process_points(&ids, old_max, None, false);
            }
            loop {
                let mut fi = None;
                let back_id = self.w.fr.back().unwrap().id;
                let mut i = 1;
                while i + nr < self.w.fr.len() {
                    let f = &self.w.fr[i];
                    if f.cls && !f.kf && (f.obs.is_empty() || back_id - f.id > nr as i32 + cfg.nk_hold) {
                        fi = Some(i);
                        break;
                    }
                    i += 1;
                }
                match fi {
                    Some(f) if budget > 0 => {
                        self.elim_frame(f, false);
                        budget -= 1;
                    }
                    _ => break,
                }
            }
        }
        if cfg.eager || cfg.prob <= 0 {
            // (with PROB the lists are made again just below, with the observations of the points on probation;
            //  the admissions this pass would make are made by the next one, at the start of the next frame, from
            //  the same lists)
            self.build_refs();
        }
        if cfg.eager {
            // tracks that have ended and whose observations are all in old frames
            let old_max = self.w.fr.len() as i64 - 1 - nr as i64;
            let mut ids = Vec::new();
            if old_max >= 0 {
                let lim = self.w.fr[old_max as usize].id;
                for (id, p) in self.pt.iter() {
                    if !p.refs.is_empty() && self.last_fr[*id as usize] <= lim {
                        ids.push(*id);
                    }
                }
            }
            if !ids.is_empty() {
                self.process_points(&ids, old_max, None, false);
            }
        }
        if cfg.prob > 0 {
            // (a point on probation lives as long as it has observations on the frames)
            self.build_refs_f(false);
        }
        // (HIST) the points kept to be observed again
        self.hist_mark();
        let _tg = Tic::new("b:gone");
        let mut fin: Vec<M> = Vec::new();
        let dlf = if cfg.lift { self.w.dense_delta() } else { V::zeros(0) };
        // nothing raw left and nothing to come (or nothing at all): the point goes
        let back_id = self.w.fr.back().unwrap().id;
        // (HOLD, hold.rs) the points held across a gap by the causal rule (empty without the switch)
        let spare = self.hold_spare();
        let gone: Vec<i32> = self
            .pt
            .iter()
            .filter(|(id, p)| gone_pt(p, &self.last_fr, **id, self.lf_lim(**id, back_id)) && !self.ph.is_rt(**id) && !spare.contains(*id))
            .map(|(id, _)| *id)
            .collect();
        for id in gone {
            let p = self.pt.remove(&id).unwrap();
            #[cfg(feature = "cuda")]
            if let Some(ds) = self.ds.as_mut() {
                ds.release(p.slot);
            }
            if cfg.lift {
                if let Some(out) = self.w.finish_rows(&p, &dlf) {
                    fin.push(out);
                    self.st.n_finish += 1;
                }
            }
        }
        if cfg.lift && cfg.lift_back {
            for p in self.pt.values_mut() {
                if p.moved && p.refs.is_empty() && p.a.nrows() > 0 {
                    let out = self.w.unlift(&mut self.st, p, &dlf);
                    if out.nrows() > 0 {
                        fin.push(out);
                    }
                }
            }
        }
        if !fin.is_empty() {
            let k = self.w.k;
            let mut np = 0;
            for q in &fin {
                np += q.nrows();
            }
            let mut pm = M::zeros(np, k + 1);
            np = 0;
            for q in &fin {
                set_blk(&mut pm, np, 0, q);
                np += q.nrows();
            }
            self.ingest_rows(&pm);
            self.build_refs();
        }
        drop(_tg);
        // (HIST) thinning of the historical keyrigs
        self.hist_manage();
        // (CONS, cons.rs) what this slide taught the memory about the considered columns is taken out again
        self.cons_rewrite(cons_snap);
    }
}
