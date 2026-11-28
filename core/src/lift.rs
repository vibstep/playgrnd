//! Lifted points (LIFT=1, 2), as in fast.cpp, for the points that outlive their host.
//!
//! A point is non-lifted (frozen chart, three parameters, rows as with HOST=1) as long as its host frame is in the
//! window. When the host is eliminated a point that has rows becomes lifted and is transported to the newest keyframe
//! (LHOST=1: the oldest one left). Its chart Ra is from then on fixed in the body frame of its host and its rows are
//! on the lifted vector
//!     l = [x_b, rho, rho v_b, rho g_b, rho b_a]      x_b = Ra (u, v, 1) + rho t_c  (rho x position in the host body),
//! v_b, g_b: velocity and gravity of the host in its body frame, b_a its accelerometer bias; l is evaluated at the
//! current estimates in every solve. The transport is l_old = T l_new + K [d_old; d_new] + c, T from the inertial
//! preintegration between the two hosts (exact in rho and in the new host's velocity, gravity direction and
//! accelerometer bias; first order, K, in everything else); a later observation of a lifted point is a row on
//! (x_b, rho) with pose columns of host and observer. A frame classified as a non-keyframe hosts nothing: its new
//! points (no rows yet) move to the newest keyframe at once.
//!
//! Where the Jacobians are taken (FEJ; config.rs has the switches one by one). The lifted vector and the maps
//! between the lifted vectors of two frames depend on nothing that a translation of everything or a rotation of
//! everything about gravity changes; the columns of a row on the states of the frames do, through the direction of
//! that rotation in the error coordinates of a frame, (e_z x p, R' e_z, e_z x v), which follows the estimates.
//!   FEJ=0  everything at the current estimates (with RELIN=2): the mode the lifted rows were made for.
//!   FEJ=1  everything at the linearization points of the frames and of the point.
//!   FEJ=2  maps, lifted vector and point at the current estimates; the columns on the frames (rows: Jacobians of
//!          the geometric model; transport: K) at the linearization points of the frames.
//!   FEJ=3  everything at the current estimates, then the columns on the frames (rows, transport K, inertial
//!          factors) and the Jacobian of the lifted vector on its host (`ell_e_h`) are made to vanish along the
//!          rotation about gravity taken at the linearization points, by the smallest change; the way back to three
//!          parameters is linearized at the host's linearization point. The stored block then holds no information
//!          on the heading that the measurements did not give (gauge.rs measures it).
use crate::Real;
use crate::mat::*;
use crate::nav::*;
use crate::points::*;
use crate::qr::partial_qr;
use crate::stats::Stats;
use std::collections::BTreeMap;

/// what is kept between calls: the maps between lifted vectors of two frames
pub struct LiftCache {
    /// l_j proportional to (this matrix) l_h for two frames, from the inertial link between them, at the states the
    /// Jacobians are taken at (kept for one pass over the points)
    pub row_map: BTreeMap<(usize, usize), M>,
    /// l_old proportional to Mt l_new for the last pair of hosts asked for (frame identifiers and the newest frame)
    pub lift_mt: M,
    pub lift_key: [i32; 3],
}
impl Default for LiftCache {
    fn default() -> Self {
        LiftCache { row_map: BTreeMap::new(), lift_mt: M::zeros(0, 0), lift_key: [-1; 3] }
    }
}

fn inverse(m: M) -> M {
    let n = m.nrows();
    m.try_inverse().unwrap_or_else(|| M::from_element(n, n, Real::NAN))
}

/// l_older = Tlin l_newer (before the normalization of the chart), from the link between two frames (fast.cpp)
pub fn tlin_of(lk: &Link) -> M {
    let mut tl = M::identity(13, 13);
    let jva: M3 = lk.j.fixed_view::<3, 3>(3, 0).into_owned();
    let jpa: M3 = lk.j.fixed_view::<3, 3>(6, 0).into_owned();
    let t = lk.t as Real;
    set_s(&mut tl, 0, 0, &lk.dr);
    set_s(&mut tl, 0, 3, &((lk.dp - jpa * lk.ba) - t * (lk.dv - jva * lk.ba)));
    set_s(&mut tl, 0, 4, &(t * lk.dr));
    set_s(&mut tl, 0, 7, &(-0.5 * t * t * lk.dr));
    set_s(&mut tl, 0, 10, &(jpa - t * jva));
    set_s(&mut tl, 4, 3, &(-(lk.dv - jva * lk.ba)));
    set_s(&mut tl, 4, 4, &lk.dr);
    set_s(&mut tl, 4, 7, &(-t * lk.dr));
    set_s(&mut tl, 4, 10, &(-jva));
    set_s(&mut tl, 7, 7, &lk.dr);
    set_s(&mut tl, 10, 3, &lk.dba);
    tl
}

impl Win {
    /// the lifted vector of a point with parameters f in the host state xh (chart Rb in the host body, camera cam)
    pub fn ell_at(&self, xh: &Nav, rb: &M3, cam: usize, f: &V3) -> V {
        let rt = xh.r.transpose();
        let a = rb * V3::new(f[0], f[1], 1.0) + f[2] * self.tc[cam];
        let b = f[2] * (rt * xh.v);
        let c = f[2] * (rt * self.g.grav);
        let d = f[2] * xh.ba;
        V::from_vec(vec![a.x, a.y, a.z, f[2], b.x, b.y, b.z, c.x, c.y, c.z, d.x, d.y, d.z])
    }
    pub fn ell(&self, p: &Pt, f: &V3) -> V {
        self.ell_at(&self.fr[p.hi as usize].x, &p.ra, p.hcam, f)
    }
    /// d l / d (u, v, rho): l is affine in them
    pub fn ell_s(&self, xh: &Nav, rb: &M3, cam: usize) -> M {
        let mut s = M::zeros(13, 3);
        let rt = xh.r.transpose();
        for i in 0..3 {
            s[(i, 0)] = rb[(i, 0)];
            s[(i, 1)] = rb[(i, 1)];
        }
        let (v, gb) = (rt * xh.v, rt * self.g.grav);
        let c2 = [self.tc[cam].x, self.tc[cam].y, self.tc[cam].z, 1.0, v.x, v.y, v.z, gb.x, gb.y, gb.z, xh.ba.x, xh.ba.y, xh.ba.z];
        for i in 0..13 {
            s[(i, 2)] = c2[i];
        }
        s
    }
    /// d l / d (host error state)
    pub fn ell_e(&self, xh: &Nav, rho: Real) -> M {
        let mut e = M::zeros(13, 15);
        let rt = xh.r.transpose();
        set_s(&mut e, 4, 3, &(rho * skew(&(rt * xh.v))));
        set_s(&mut e, 4, 6, &(rho * rt));
        set_s(&mut e, 7, 3, &(rho * skew(&(rt * self.g.grav))));
        set_s(&mut e, 10, 9, &(rho * M3::identity()));
        e
    }
    /// d l / d (host error state) as the estimator uses it everywhere (rows, transport, solve, the way back to three
    /// parameters): `ell_e` at the current estimate of the host; with FEJ=3 made to vanish along the rotation about
    /// gravity taken at the host's linearization point (attitude R_lin' e_z, velocity e_z x v_lin), by the smallest
    /// change. The lifted vector itself does not change under that rotation applied at the current estimate; with
    /// this its derivative does not see the rotation applied at the linearization point either, which is the
    /// direction the stored columns of the frames are made blind to.
    pub fn ell_e_h(&self, h: &Fr, rho: Real) -> M {
        let mut e = self.ell_e(&h.x, rho);
        if self.cfg.fej_oc && h.blk {
            let n = dynm(&crate::gauge::yaw_dir(&h.lin, &h.lin.p));
            let g = (&e * &n) / n.norm_squared();
            e -= g * n.transpose();
        }
        e
    }
    /// l_j proportional to (this matrix) l_h for the frames ih (host) and ij, from the inertial link between them
    pub fn row_map<'a>(&self, lc: &'a mut LiftCache, ih: usize, ij: usize) -> &'a M {
        let fej = self.cfg.fej_map;
        lc.row_map.entry((ih, ij)).or_insert_with(|| {
            let (h, j) = (&self.fr[ih], &self.fr[ij]);
            let xh = if fej && h.blk { &h.lin } else { &h.x };
            let xj = if fej && j.blk { &j.lin } else { &j.x };
            if ih < ij {
                inverse(tlin_of(&make_link(&self.g, xh, xj, &self.imu_between(ih, ij))))
            } else {
                tlin_of(&make_link(&self.g, xj, xh, &self.imu_between(ij, ih)))
            }
        })
    }
    /// l_old proportional to Mt l_new, for the hosts fr[io] and fr[inn] at the states the Jacobians are taken at
    pub fn host_map(&self, lc: &mut LiftCache, st: &mut Stats, io: usize, inn: usize) -> M {
        let key = [self.fr[io].id, self.fr[inn].id, self.fr.back().unwrap().id];
        if key == lc.lift_key {
            return lc.lift_mt.clone();
        }
        let (ho, hf) = (&self.fr[io], &self.fr[inn]);
        // (LFEJ=1: at the linearization points of the two hosts; 0, 2, 3: at the current estimates, the map depends
        //  only on the state of one host relative to the other)
        let lf = self.cfg.lift_fej == 1;
        let xo = if lf && ho.blk { &ho.lin } else { &ho.x };
        let xn = if lf && hf.blk { &hf.lin } else { &hf.x };
        if self.cfg.chk {
            // the inertial samples kept between the two hosts span the time between them
            let mut t = 0.0;
            for im in self.imu_between(io.min(inn), io.max(inn)) {
                t += im.dt;
            }
            st.lift_chk_t = st.lift_chk_t.max(f64::from((t - (hf.t - ho.t).abs()).abs()));
        }
        lc.lift_mt = if io < inn {
            tlin_of(&make_link(&self.g, xo, xn, &self.imu_between(io, inn)))
        } else {
            inverse(tlin_of(&make_link(&self.g, xn, xo, &self.imu_between(inn, io))))
        };
        lc.lift_key = key;
        lc.lift_mt.clone()
    }
    /// A point in the non-lifted form (chart frozen in the world, rows on its three parameters) takes the lifted form in
    /// its host: the chart becomes that chart seen from the host (at the attitude xo the Jacobians are taken at, where
    /// the parameters are the same in both), fixed in the host's body. Its rows A_f (f_w - lin) become rows on the
    /// lifted vector, f_w = Q l exactly at xo.R, with a column on the host's attitude (what the rows are about is the
    /// direction in the world, which the body chart now turns with). The residual of the rows is kept.
    pub fn to_lifted(&self, st: &mut Stats, p: &mut Pt, dl: &V) {
        let ho = &self.fr[p.hi as usize];
        let (cam, m, k) = (p.hcam, p.a.nrows(), self.k);
        let xo = if self.cfg.lift_fej > 0 && ho.blk { &ho.lin } else { &ho.x };
        let rw = p.ra;
        let rbo = xo.r.transpose() * rw;
        let foc = Win::to_chart(&rbo, &(ho.x.r.transpose() * (rw * V3::new(p.f[0], p.f[1], 1.0))), p.f[2]);
        // (FEJ=3: the rows being converted are those of a point in the non-lifted form, with first-estimate Jacobians)
        let fol = if self.cfg.lift_fej == 1 || self.cfg.lift_fej == 3 { p.lin } else { foc };
        if m > 0 {
            let af = cols(&p.a, 0, 3);
            let eold = &af * self.pdev(p, &p.f) + p.a.columns(self.ld, k) * dl - &p.d;
            let mut q = M::zeros(3, 13);
            for a in 0..2 {
                let c = rbo.column(a);
                for i in 0..3 {
                    q[(a, i)] = c[i];
                }
                q[(a, 3)] = -c.dot(&self.tc[cam]);
            }
            q[(2, 3)] = 1.0;
            let mut pt3 = M::zeros(3, 3);
            let mb = V3::new(fol[0], fol[1], 1.0);
            // (central differences: step 1e-6 in double, 4e-3 in single precision)
            let hd: Real = crate::prec!(1e-6, 4e-3);
            for a in 0..3 {
                let mut e = V3::zeros();
                e[a] = hd;
                let d = (Win::to_chart(&rw, &(xo.r * exp_r(&e) * (rbo * mb)), fol[2]) - Win::to_chart(&rw, &(xo.r * exp_r(&(-e)) * (rbo * mb)), fol[2])) / crate::prec!(2e-6, 2.0 * hd);
                for i in 0..3 {
                    pt3[(i, a)] = d[i];
                }
            }
            add_blk(&mut p.a, 0, 13 + ho.col + 3, &(&af * pt3));
            set_blk(&mut p.a, 0, 0, &(&af * q));
            p.d = p.a.columns(0, 13) * self.ell_at(&ho.x, &rbo, cam, &foc) + p.a.columns(self.ld, k) * dl - eold;
        }
        p.ra = rbo;
        p.f = foc;
        p.lin = fol;
        p.moved = true;
        st.n_to_lifted += 1;
    }
    /// A lifted point is transported to the host fr[hn] (see the head of the file).
    pub fn rehost_lift(&self, lc: &mut LiftCache, st: &mut Stats, p: &mut Pt, hn: usize, dl: &V) {
        if !p.moved {
            self.to_lifted(st, p, dl);
        }
        let io = p.hi as usize;
        let (ho, hf) = (&self.fr[io], &self.fr[hn]);
        let (cam, m, k) = (p.hcam, p.a.nrows(), self.k);
        // Where the Jacobians are taken. LFEJ=1: everything at the linearization points. LFEJ=2 (the hybrid): the map
        // T between the lifted vectors and the point at the current estimates (they depend on the state of one host
        // relative to the other, and on nothing that a global translation or a rotation about gravity changes); the
        // columns K on the states of the two hosts at their linearization points.
        let lfej = self.cfg.lift_fej == 1;
        let kfej = self.cfg.lift_fej == 1 || self.cfg.lift_fej == 2;
        let xo = if lfej && ho.blk { ho.lin } else { ho.x };
        let xn = if lfej && hf.blk { hf.lin } else { hf.x };
        let xok = if kfej && ho.blk { ho.lin } else { ho.x };
        let xnk = if kfej && hf.blk { hf.lin } else { hf.x };
        // the body chart in the old host; parameters now (fOc) and where the Jacobians are taken (fOl)
        let rbo = p.ra;
        let foc = p.f;
        let fol = if lfej { p.lin } else { p.f };
        let mut eold = V::zeros(0);
        let mut al = M::zeros(0, 0);
        if m > 0 {
            al = cols(&p.a, 0, 13);
            eold = &al * self.ell_at(&ho.x, &rbo, cam, &p.f) + p.a.columns(self.ld, k) * dl - &p.d;
        }
        let tcc = self.tc[cam];
        // rho x (vector from the new host's camera to the point), in the new host's body axes
        let mv = |a: &Nav, b: &Nav, f: &V3| -> V3 {
            let xo_ = rbo * V3::new(f[0], f[1], 1.0) + f[2] * tcc;
            b.r.transpose() * (a.r * xo_ + f[2] * (a.p - b.p)) - f[2] * tcc
        };
        let c = mv(&ho.x, &hf.x, &foc);
        let rbn = Win::chart_for(&c); // the chart is centred on the point again
        let fnn = Win::to_chart(&rbn, &c, foc[2]);
        if m > 0 {
            let fnl = if lfej { Win::to_chart(&rbn, &mv(&xo, &xn, &fol), fol[2]) } else { fnn };
            // the lifted vector in the old host (old chart) of the point with parameters fN in the new host: geometry only
            let lam = |a: &Nav, b: &Nav, f_n: &V3| -> V {
                let xn_ = rbn * V3::new(f_n[0], f_n[1], 1.0) + f_n[2] * tcc;
                let co = a.r.transpose() * (b.r * xn_ + f_n[2] * (b.p - a.p)) - f_n[2] * tcc;
                self.ell_at(a, &rbo, cam, &Win::to_chart(&rbo, &co, f_n[2]))
            };
            let mt = self.host_map(lc, st, io, hn);
            let l1 = self.ell_at(&xn, &rbn, cam, &fnl);
            let uu = &mt * &l1;
            // chart-z of the direction
            let z = rbo.column(2);
            let mut tau = V::zeros(13); // (as a column; used as a row)
            for j in 0..13 {
                tau[j] = z[0] * (mt[(0, j)] - tcc[0] * mt[(3, j)]) + z[1] * (mt[(1, j)] - tcc[1] * mt[(3, j)]) + z[2] * (mt[(2, j)] - tcc[2] * mt[(3, j)]);
            }
            let sc = tau.dot(&l1);
            let mut that = &mt / sc;
            that -= (&uu / sc) * (&tau / sc).transpose(); // first-order change of the normalization with l_new
            let mut kk = M::zeros(13, 30);
            let h = crate::prec!(1e-6, 4e-3);
            for j in 0..15 {
                let mut e = [0.0; 15];
                e[j] = h;
                let mut em = [0.0; 15];
                em[j] = -h;
                let d0 = (lam(&boxplus(&xok, &e), &xnk, &fnl) - lam(&boxplus(&xok, &em), &xnk, &fnl)) / (2.0 * h);
                let d1 = (lam(&xok, &boxplus(&xnk, &e), &fnl) - lam(&xok, &boxplus(&xnk, &em), &fnl)) / (2.0 * h);
                kk.column_mut(j).copy_from(&d0);
                kk.column_mut(15 + j).copy_from(&d1);
            }
            if self.cfg.lift_fej == 3 {
                // FEJ=3: the columns on the two hosts (taken at the current estimates) are made to vanish along the
                // rotation about gravity at the linearization points of the two hosts, by the smallest change
                let (xol, xnl) = (if ho.blk { &ho.lin } else { &ho.x }, if hf.blk { &hf.lin } else { &hf.x });
                let mut nv = V::zeros(30);
                let c = 0.5 * (xol.p + xnl.p); // (orthogonal to the translations: see `ingest_ob`)
                nv.fixed_rows_mut::<15>(0).copy_from(&crate::gauge::yaw_dir(xol, &c));
                nv.fixed_rows_mut::<15>(15).copy_from(&crate::gauge::yaw_dir(xnl, &c));
                let g = (&kk * &nv) / nv.norm_squared();
                if st.oc_ok(2, g.norm() * nv.norm(), kk.norm(), self.cfg.oc_max) {
                    kk -= g * nv.transpose();
                }
            }
            let te = &that * if self.cfg.fej_oc { self.ell_e_h(hf, fnl[2]) } else { self.ell_e(&xn, fnl[2]) };
            sub_blk(&mut kk, 0, 15, &te);
            if self.cfg.chk {
                // the map against the geometry, and its derivative on the point against finite differences
                let l0 = lam(&xo, &xn, &fnl);
                st.lift_chk[0] = st.lift_chk[0].max(f64::from((&l0 - &uu / sc).norm() / l0.norm()));
                let s = self.ell_s(&xn, &rbn, cam);
                let mut dn = M::zeros(13, 3);
                for a in 0..3 {
                    let mut e = V3::zeros();
                    e[a] = 1e-6;
                    let d = (lam(&xo, &xn, &(fnl + e)) - lam(&xo, &xn, &(fnl - e))) / 2e-6;
                    dn.column_mut(a).copy_from(&d);
                }
                st.lift_chk[1] = st.lift_chk[1].max(f64::from((&dn - &that * s).norm() / dn.norm()));
            }
            add_blk(&mut p.a, 0, 13 + ho.col, &(&al * kk.columns(0, 15)));
            add_blk(&mut p.a, 0, 13 + hf.col, &(&al * kk.columns(15, 15)));
            set_blk(&mut p.a, 0, 0, &(&al * that));
            // the residual of the rows is kept
            p.d = p.a.columns(0, 13) * self.ell_at(&hf.x, &rbn, cam, &fnn) + p.a.columns(self.ld, k) * dl - eold;
            p.lin = fnl;
            st.n_transport += 1;
        } else {
            p.lin = fnn;
        }
        p.moved = true;
        p.f = fnn;
        p.ra = rbn;
        p.host = hf.id;
        p.hi = hn as i32;
        st.n_rehost += 1;
    }
    /// (lifted) A transported point that is no longer observed goes back to the non-lifted form (LBACK=1): its rows are
    /// linearized in its three parameters, the chart is frozen in the world again (the direction then no longer turns
    /// with the host: a column on the host's attitude says so), three rows stay and the others go to the dense block
    /// (returned as rows [dense (K) | rhs]). It costs nothing while it waits to be seen again, and is not transported
    /// from host to host meanwhile.
    pub fn unlift(&self, st: &mut Stats, p: &mut Pt, dl: &V) -> M {
        let h = &self.fr[p.hi as usize];
        let (m, k, ld) = (p.a.nrows(), self.k, self.ld);
        let al = cols(&p.a, 0, 13);
        let t0 = cols(&p.a, ld, k);
        let d0 = p.d.clone();
        let rb = p.ra;
        // FEJ=3: the change of chart is linearized at the host's linearization point (the world chart is the body
        // chart at that attitude, where the parameters are the same in both; the column on the host's attitude is
        // taken there), so that the rows keep vanishing along the rotation about gravity at the linearization points
        // with the point following. The parameters in the world chart are those of the direction as it is now.
        let oc = self.cfg.fej_oc && h.blk;
        let rr = if oc { h.lin.r } else { h.x.r };
        let rw = rr * rb;
        let fb = p.f;
        let fw = if oc { Win::to_chart(&rb, &(rr.transpose() * (h.x.r * (rb * V3::new(fb[0], fb[1], 1.0)))), fb[2]) } else { fb };
        let a_s = &al * self.ell_s(&h.x, &rb, p.hcam);
        let mut ah = &al * self.ell_e_h(h, p.f[2]); // on the host's 15 scalars
        // d (parameters in the body chart) / d (host attitude), the direction in the world held
        let mut pb = M::zeros(3, 3);
        let mw = rw * V3::new(p.f[0], p.f[1], 1.0);
        let hd: Real = crate::prec!(1e-6, 4e-3);
        for a in 0..3 {
            let mut e = V3::zeros();
            e[a] = hd;
            let d = (Win::to_chart(&rb, &((rr * exp_r(&e)).transpose() * mw), p.f[2]) - Win::to_chart(&rb, &((rr * exp_r(&(-e))).transpose() * mw), p.f[2])) / crate::prec!(2e-6, 2.0 * hd);
            for i in 0..3 {
                pb[(i, a)] = d[i];
            }
        }
        add_blk(&mut ah, 0, 3, &(&a_s * pb));
        let mut t = M::zeros(m, 3 + k + 1);
        set_blk(&mut t, 0, 0, &a_s);
        set_blk(&mut t, 0, 3, &t0);
        add_blk(&mut t, 0, 3 + h.col, &ah);
        // (the residual of the rows is kept; the deviation of the point from its linearization point is fw - fb)
        let dfw = fw - fb;
        let rhs = &p.d - &al * self.ell_at(&h.x, &rb, p.hcam, &p.f) + &ah * dl.rows(h.col, 15) + &a_s * V::from_column_slice(dfw.as_slice());
        t.column_mut(3 + k).copy_from(&rhs);
        let piv = partial_qr(&mut t, 3, crate::prec!(1e-11, 1e-5));
        p.a = M::zeros(piv, ld + k);
        set_blk_from(&mut p.a, 0, 0, &t, 0, 0, piv, 3);
        set_blk_from(&mut p.a, 0, ld, &t, 0, 3, piv, k);
        p.d = V::from_fn(piv, |i, _| t[(i, 3 + k)]);
        p.lin = fb;
        p.f = fw;
        p.ra = rw;
        p.ca = h.x.p + h.x.r * self.tc[p.hcam];
        p.moved = false;
        let out = blk(&t, piv, 3, m - piv, k + 1);
        if self.cfg.chk {
            // the rows have the same residual norm at the current estimates before and after
            let e0 = (&al * self.ell_at(&h.x, &rb, p.hcam, &fb) + &t0 * dl - &d0).norm();
            let e1 = ((p.a.columns(0, 3) * V::from_column_slice(dfw.as_slice()) + p.a.columns(ld, k) * dl - &p.d).norm_squared() + (out.columns(0, k) * dl - out.column(k)).norm_squared()).sqrt();
            st.lift_chk_back = st.lift_chk_back.max(f64::from((e1 - e0).abs() / e0.max(1e-12)));
        }
        st.n_unlift += 1;
        out
    }
    /// (lifted) a point that leaves for good: its rows are linearized in its three parameters, which are eliminated;
    /// what they say of the dense variables is returned as rows [dense (K) | rhs]
    pub fn finish_rows(&self, p: &Pt, dl: &V) -> Option<M> {
        let (m, k, ld) = (p.a.nrows(), self.k, self.ld);
        if m <= 3 || !p.moved {
            // (not transported: at most three rows, affine in its three parameters, which satisfy them)
            return None;
        }
        let h = self.host_of(p);
        let al = cols(&p.a, 0, 13);
        let mut t = M::zeros(m, 3 + k + 1);
        set_blk(&mut t, 0, 0, &(&al * self.ell_s(&h.x, &p.ra, p.hcam)));
        set_blk_from(&mut t, 0, 3, &p.a, 0, ld, m, k);
        let ae = &al * self.ell_e_h(h, p.f[2]);
        add_blk(&mut t, 0, 3 + h.col, &ae);
        let rhs = &p.d - &al * self.ell_at(&h.x, &p.ra, p.hcam, &p.f) + &ae * dl.rows(h.col, 15);
        t.column_mut(3 + k).copy_from(&rhs);
        let piv = partial_qr(&mut t, 3, crate::prec!(1e-11, 1e-5));
        let out = blk(&t, piv, 3, m - piv, k + 1);
        if out.nrows() > 0 {
            Some(out)
        } else {
            None
        }
    }
}
