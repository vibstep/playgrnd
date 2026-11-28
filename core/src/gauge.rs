//! GAUGE=1: gauge diagnostics (nothing here changes the estimate).
//!
//! The observations and the inertial factors do not see a translation of everything, nor a rotation of everything
//! about gravity (frame positions, attitudes and velocities, with the points following). A linearized factor keeps
//! that only if its derivative along these four directions is zero at the states it is read at; what it holds there
//! is information that no measurement gave. Three measures:
//!
//!  `gauge_row`   every new row of a point, when it is made (`ingest_ob`): its derivative along the translations and
//!                along the rotation about gravity, relative to its sensitivity to the position / attitude of the
//!                observer alone. For the rotation, at two sets of states: the current estimates and the linearization
//!                points of the frames; and in two parts: A, the columns on the two poses (Jacobians of the geometric
//!                model) with, for a point whose chart is fixed in the world, the point's columns; B (lifted rows),
//!                what the lifted vector adds on the host's columns at the current estimates minus what was subtracted
//!                for it when the row was made.
//!  `gauge_sys`   after every slide, the whole stored block (dense rows and the rows of all the points) as a function
//!                of the states: the derivative of its residuals along the four directions (finite differences of the
//!                transformation itself, applied to the frames and to the points whose chart is fixed in the world; a
//!                lifted point does not change), with the latents free. Q = G'G (4 x 4) is the information the block
//!                holds on the gauge. With exact eliminations Q can only decrease from what the initial prior holds:
//!                every increase is information from the linearization. Printed as "stiffness" (square root of the
//!                information: 1 / sigma): of the position (mean of the three translations) and of the rotation about
//!                gravity with the translations free (which does not depend on the centre of the rotation); at the
//!                current estimates and with the frames at their linearization points; and the sum of the increases
//!                from frame to frame ("leak"). Also the smallest eigenvalues of the information of the block on its
//!                frames (points, latents and calibration eliminated at the current estimates) and how many of them
//!                are below 1 (a sigma above 1 m or 1 rad): the dimension of the null space when the initial prior is
//!                loose (simulation: P0GAUGE=<sigma>).
//!  `gauge_solve` the same for the normal equations of the last solve of a frame (block and raw factors, the points
//!                eliminated there, the latents and the calibration free).
use crate::Real;
use crate::brk::Brk;
use crate::mat::*;
use crate::nav::*;
use crate::points::*;
use crate::qr::{partial_qr, sym_eigen, Ldlt};

/// what the diagnostics accumulate over a run
#[derive(Clone, Debug, Default)]
pub struct GaugeStats {
    // rows: sums of squares
    pub n_rows: i64,
    pub t2: Real,
    pub tp2: Real,
    pub th2: Real,
    /// [A cur, B cur, total cur, A lin, B lin, total lin]
    pub y2: [Real; 6],
    /// how far the linearization points are from the estimates when a row is made (sums of squares): displacement
    /// host -> observer (difference, value), host attitude, host velocity (difference, value), host position
    pub lin_d: [Real; 6],
    // inertial factors that become rows: sums of squares [translations, rotation at cur, at lin, attitude columns]
    pub n_imu: i64,
    pub imu2: [Real; 4],
    /// (FEJ=3) what the projection changes, relative to the norm of the Jacobian it is applied to: [rows of points,
    /// inertial factors, transports]: largest since the last line printed, largest of the run, sum, number
    pub pj_now: [Real; 3],
    pub pj_max: [Real; 3],
    pub pj_sum: [Real; 3],
    pub pj_n: [Real; 3],
    /// the host from its linearization point to its estimate when a row is made, largest since the last line
    /// printed: rotation about gravity, tilt, velocity, displacement to the observer
    pub gap_now: [Real; 4],
    // system, at [current estimates, linearization points]: last values and sums of the increases of the information
    pub n_sys: i64,
    pub s_pos: [Real; 2],
    pub s_yaw: [Real; 2],
    pub q_pos_prev: [Real; 2],
    pub q_yaw_prev: [Real; 2],
    pub leak_pos: [Real; 2],
    pub leak_yaw: [Real; 2],
    /// sum over the frames of the number of eigenvalues below 1, the smallest six of the last frame
    pub null_sum: Real,
    pub ev: [Real; 6],
    // solve: last values, sums of the increases
    pub n_solve: i64,
    pub so_pos: Real,
    pub so_yaw: Real,
    pub so_prev: [Real; 2],
    pub so_leak: [Real; 2],
}

const EZ: V3 = V3::new(0.0, 0.0, 1.0);

impl GaugeStats {
    /// (FEJ=3) a projection changed a Jacobian of norm `nj` by `dj` (kind: 0 rows of a point, 1 inertial factor,
    /// 2 transport)
    pub fn proj(&mut self, kind: usize, dj: Real, nj: Real) {
        let r = if nj > 0.0 { dj / nj } else { 0.0 };
        self.pj_now[kind] = self.pj_now[kind].max(r);
        self.pj_max[kind] = self.pj_max[kind].max(r);
        self.pj_sum[kind] += r;
        self.pj_n[kind] += 1.0;
    }
}

/// the direction of the rotation about gravity (centre c) in the 15 error coordinates of a frame
pub fn yaw_dir(x: &Nav, c: &V3) -> V15 {
    let mut n = V15::zeros();
    n.fixed_rows_mut::<3>(0).copy_from(&EZ.cross(&(x.p - c)));
    n.fixed_rows_mut::<3>(3).copy_from(&(x.r.transpose() * EZ));
    n.fixed_rows_mut::<3>(6).copy_from(&EZ.cross(&x.v));
    n
}

impl Win {
    /// derivative of the parameters of a point whose chart is fixed in the world along the rotation about gravity
    fn pt_yaw(&self, p: &Pt, f: &V3) -> V3 {
        let m = p.ra * V3::new(f[0], f[1], 1.0);
        let h = 1e-6;
        let fp = Win::to_chart(&p.ra, &(exp_r(&(h * EZ)) * m), f[2]);
        let fm = Win::to_chart(&p.ra, &(exp_r(&(-h * EZ)) * m), f[2]);
        (fp - fm) / (2.0 * h)
    }
    /// A new row of a point (two rows; `ingest_ob`): `jd` on the point (non-lifted: on its deviation), `gl` on the
    /// lifted vector, `jx` on the observer's pose, `jh` the geometric Jacobian on the host's pose, `kh` the row on the
    /// host's 15 scalars as stored (lifted: jh minus what the lifted vector accounts for).
    #[allow(clippy::too_many_arguments)]
    pub fn gauge_row(&self, ga: &mut GaugeStats, f: &Fr, hf: Option<&Fr>, p: &Pt, lf: bool, jd: &M23, gl: &M2x13, jx: &M26, jh: &M26, kh: &M2x15) {
        let hfr = match hf {
            Some(h) => h,
            None => return,
        };
        let jxp: M23 = jx.fixed_view::<2, 3>(0, 0).into_owned();
        let khp: M23 = kh.fixed_view::<2, 3>(0, 0).into_owned();
        ga.n_rows += 1;
        ga.t2 += (jxp + khp).norm_squared();
        ga.tp2 += jxp.norm_squared();
        ga.th2 += jx.fixed_view::<2, 3>(0, 3).norm_squared();
        if hfr.blk && f.blk {
            let (dc, dl) = (f.x.p - hfr.x.p, f.lin.p - hfr.lin.p);
            ga.lin_d[0] += (dc - dl).norm_squared();
            ga.lin_d[1] += dc.norm_squared();
            ga.lin_d[2] += log_r(&(hfr.lin.r.transpose() * hfr.x.r)).norm_squared();
            ga.lin_d[3] += (hfr.x.v - hfr.lin.v).norm_squared();
            ga.lin_d[4] += hfr.x.v.norm_squared();
            ga.lin_d[5] += (hfr.x.p - hfr.lin.p).norm_squared();
            let dth = log_r(&(hfr.lin.r.transpose() * hfr.x.r));
            let u = hfr.lin.r.transpose() * EZ;
            let yaw = dth.dot(&u);
            ga.gap_now[0] = ga.gap_now[0].max(yaw.abs());
            ga.gap_now[1] = ga.gap_now[1].max((dth - yaw * u).norm());
            ga.gap_now[2] = ga.gap_now[2].max((hfr.x.v - hfr.lin.v).norm());
            ga.gap_now[3] = ga.gap_now[3].max((dc - dl).norm());
        }
        // what was subtracted from the host's columns for the lifted vector
        let mut jh15 = M2x15::zeros();
        jh15.fixed_view_mut::<2, 6>(0, 0).copy_from(jh);
        let ge = jh15 - kh;
        for s in 0..2 {
            let lin = s == 1;
            let xj = if lin && f.blk { &f.lin } else { &f.x };
            let xh = if lin && hfr.blk { &hfr.lin } else { &hfr.x };
            let c = xh.p;
            let (nj, nh) = (yaw_dir(xj, &c), yaw_dir(xh, &c));
            let nj6 = nj.fixed_rows::<6>(0).into_owned();
            let mut a: V2 = jx * nj6 + jh15 * nh;
            let mut b = V2::zeros();
            if lf {
                // the lifted vector in the solve: its Jacobian on the host at the current estimates
                let cur = dynm(gl) * self.ell_e_h(hfr, p.f[2]) * dynm(&nh);
                b = V2::new(cur[0], cur[1]) - ge * nh;
            } else if !self.cfg.body_chart {
                let fq = if lin { &p.lin } else { &p.f };
                let mut df = self.pt_yaw(p, fq);
                df[2] *= self.pdev_j(p, fq[2]);
                a += jd * df;
            }
            ga.y2[3 * s] += a.norm_squared();
            ga.y2[3 * s + 1] += b.norm_squared();
            ga.y2[3 * s + 2] += (a + b).norm_squared();
        }
    }
}

impl Win {
    /// An inertial factor that becomes rows (`ingest_imu`): Jacobians `jl`, `jr` on the frames g and h.
    pub fn gauge_imu(&self, ga: &mut GaugeStats, g: &Fr, h: &Fr, jl: &M15, jr: &M15) {
        ga.n_imu += 1;
        ga.imu2[0] += (jl.fixed_view::<15, 3>(0, 0) + jr.fixed_view::<15, 3>(0, 0)).norm_squared();
        ga.imu2[3] += jr.fixed_view::<15, 3>(0, 3).norm_squared();
        for s in 0..2 {
            let (xg, xh) = if s == 1 { (&g.lin, &h.lin) } else { (&g.x, &h.x) };
            let c = xg.p;
            ga.imu2[1 + s] += (jl * yaw_dir(xg, &c) + jr * yaw_dir(xh, &c)).norm_squared();
        }
    }
}

impl Brk {
    /// residuals of the stored block at the present states: the dense rows, then the rows of every point
    fn prior_res(&self) -> V {
        let w = &self.w;
        let (k, ld) = (w.k, w.ld);
        let dl = w.dense_delta();
        let mut out: Vec<Real> = Vec::new();
        out.extend((&self.rx * &dl - &self.dx).iter());
        for p in self.pt.values() {
            if p.a.nrows() == 0 {
                continue;
            }
            let on = if w.cfg.lift && p.moved { p.a.columns(0, ld) * w.ell(p, &p.f) } else { p.a.columns(0, 3) * w.pdev(p, &p.f) };
            out.extend((on + p.a.columns(ld, k) * &dl - &p.d).iter());
        }
        V::from_vec(out)
    }
    /// everything translated along axis k (k < 3) or rotated about gravity (k = 3; centre c) by eps
    fn gauge_apply(&mut self, k: usize, eps: Real, c: &V3) {
        let rz = exp_r(&(eps * EZ));
        for f in self.w.fr.iter_mut() {
            if k < 3 {
                f.x.p[k] += eps;
            } else {
                f.x.p = c + rz * (f.x.p - c);
                f.x.v = rz * f.x.v;
                f.x.r = rz * f.x.r;
            }
        }
        if k == 3 && !self.w.cfg.body_chart {
            let lift = self.w.cfg.lift;
            for p in self.pt.values_mut() {
                if p.a.nrows() > 0 && !(lift && p.moved) {
                    p.f = Win::to_chart(&p.ra, &(rz * (p.ra * V3::new(p.f[0], p.f[1], 1.0))), p.f[2]);
                }
            }
        }
    }
    /// G: derivative of the residuals of the block along the four directions, the latents free; returns G'G
    fn gauge_q(&mut self) -> nalgebra::Matrix4<Real> {
        let sx: Vec<Nav> = self.w.fr.iter().map(|f| f.x).collect();
        let sf: Vec<V3> = self.pt.values().map(|p| p.f).collect();
        let c = self.w.fr.iter().rev().find(|f| f.blk).map(|f| f.x.p).unwrap_or_else(V3::zeros);
        let (nl, nc, ld) = (self.w.n_lat, self.w.n_cal, self.w.ld);
        let mut cols: Vec<V> = Vec::new();
        for k in 0..4 {
            let eps = if k < 3 { 1e-4 } else { 1e-5 };
            let mut e = [V::zeros(0), V::zeros(0)];
            for (s, sg) in [1.0, -1.0].iter().enumerate() {
                self.gauge_apply(k, sg * eps, &c);
                e[s] = self.prior_res();
                for (f, x) in self.w.fr.iter_mut().zip(&sx) {
                    f.x = *x;
                }
                for (p, f) in self.pt.values_mut().zip(&sf) {
                    p.f = *f;
                }
            }
            cols.push((&e[0] - &e[1]) / (2.0 * eps));
        }
        let m = cols[0].len();
        let mut t = M::zeros(m, nl + 4);
        if nl > 0 {
            // the columns of the latents
            let kr = self.rx.nrows();
            set_blk_from(&mut t, 0, 0, &self.rx, 0, nc, kr, nl);
            let mut r = kr;
            for p in self.pt.values() {
                let mp = p.a.nrows();
                if mp > 0 {
                    set_blk_from(&mut t, r, 0, &p.a, 0, ld + nc, mp, nl);
                    r += mp;
                }
            }
        }
        for k in 0..4 {
            t.column_mut(nl + k).copy_from(&cols[k]);
        }
        let piv = if nl > 0 { partial_qr(&mut t, nl, crate::prec!(1e-12, 1e-5)) } else { 0 };
        let g = blk(&t, piv, nl, m - piv, 4);
        let q = g.tr_mul(&g);
        nalgebra::Matrix4::from_fn(|i, j| q[(i, j)])
    }
    /// (stiffness of the position, of the rotation about gravity with the translations free) from G'G
    fn gauge_pair(q: &nalgebra::Matrix4<Real>) -> (Real, Real) {
        let qtt = M3::from_fn(|i, j| q[(i, j)]);
        let qty = V3::new(q[(0, 3)], q[(1, 3)], q[(2, 3)]);
        let tr = qtt.trace();
        let mut reg = qtt;
        for i in 0..3 {
            reg[(i, i)] += crate::prec!(1e-12, 1e-6) * tr + crate::prec!(1e-300, 1e-30);
        }
        let y = q[(3, 3)] - qty.dot(&Ldlt::new3(&reg).solve3(&qty));
        (tr / 3.0, y.max(0.0))
    }
    /// after a slide: the gauge information of the stored block (see the head of the file)
    pub fn gauge_sys(&mut self) {
        if !self.w.cfg.host || self.w.k == 0 {
            return;
        }
        // (the indices of the hosts are those of the window as it is)
        for p in self.pt.values() {
            if p.a.nrows() > 0 && (p.hi < 0 || self.w.fr[p.hi as usize].id != p.host) {
                return;
            }
        }
        let first = self.st.ga.n_sys == 0;
        for s in 0..2 {
            let sx: Vec<Nav> = self.w.fr.iter().map(|f| f.x).collect();
            if s == 1 {
                for f in self.w.fr.iter_mut() {
                    if f.blk {
                        f.x = f.lin;
                    }
                }
            }
            let q = self.gauge_q();
            for (f, x) in self.w.fr.iter_mut().zip(&sx) {
                f.x = *x;
            }
            let (qp, qy) = Brk::gauge_pair(&q);
            let ga = &mut self.st.ga;
            if !first {
                ga.leak_pos[s] += (qp - ga.q_pos_prev[s]).max(0.0);
                ga.leak_yaw[s] += (qy - ga.q_yaw_prev[s]).max(0.0);
            }
            ga.q_pos_prev[s] = qp;
            ga.q_yaw_prev[s] = qy;
            ga.s_pos[s] = qp.sqrt();
            ga.s_yaw[s] = qy.sqrt();
        }
        // the information of the block on its frames, everything else eliminated at the current estimates
        let w = &self.w;
        let (k, ld, ncl) = (w.k, w.ld, w.n_cal + w.n_lat);
        let mut rows: Vec<M> = vec![self.rx.clone()];
        for p in self.pt.values() {
            let m = p.a.nrows();
            if m == 0 {
                continue;
            }
            let mut t = M::zeros(m, 3 + k);
            set_blk_from(&mut t, 0, 3, &p.a, 0, ld, m, k);
            if w.cfg.lift && p.moved {
                let h = &w.fr[p.hi as usize];
                let al = cols(&p.a, 0, ld);
                set_blk(&mut t, 0, 0, &(&al * w.ell_s(&h.x, &p.ra, p.hcam)));
                add_blk(&mut t, 0, 3 + h.col, &(&al * w.ell_e_h(h, p.f[2])));
            } else {
                set_blk_from(&mut t, 0, 0, &p.a, 0, 0, m, 3);
                let s = w.pdev_j(p, p.f[2]);
                for i in 0..m {
                    t[(i, 2)] *= s;
                }
            }
            let piv = partial_qr(&mut t, 3, crate::prec!(1e-11, 1e-5));
            if m > piv {
                rows.push(blk(&t, piv, 3, m - piv, k));
            }
        }
        let nr: usize = rows.iter().map(|r| r.nrows()).sum();
        let mut s = M::zeros(nr, k);
        let mut r0 = 0;
        for r in &rows {
            set_blk(&mut s, r0, 0, r);
            r0 += r.nrows();
        }
        let piv = if ncl > 0 { partial_qr(&mut s, ncl, crate::prec!(1e-12, 1e-5)) } else { 0 };
        let rf = blk(&s, piv, ncl, nr - piv, k - ncl);
        let (ev, _) = sym_eigen(&rf.tr_mul(&rf));
        let ga = &mut self.st.ga;
        ga.null_sum += ev.iter().filter(|x| **x < 1.0).count() as Real;
        for i in 0..6 {
            ga.ev[i] = if i < ev.len() { ev[i] } else { 0.0 };
        }
        ga.n_sys += 1;
        let n = self.w.cfg.gauge;
        let id = self.w.fr.back().map(|f| f.id).unwrap_or(0);
        if n > 1 && id % n == 0 {
            let ga = &mut self.st.ga;
            eprintln!(
                "GAUGEF frame {} block: pos {:.4e} yaw {:.4e} (at lin: {:.4e} {:.4e}) solve: pos {:.4e} yaw {:.4e} ev {:.3e} {:.3e} {:.3e} {:.3e} {:.3e} {:.3e} host lin->now: yaw {:.2e} tilt {:.2e} rad vel {:.2e} m/s displacement {:.2e} m; projection changes (relative): rows {:.2e} inertial {:.2e} transport {:.2e}",
                id, ga.s_pos[0], ga.s_yaw[0], ga.s_pos[1], ga.s_yaw[1], ga.so_pos, ga.so_yaw, ga.ev[0], ga.ev[1], ga.ev[2], ga.ev[3], ga.ev[4], ga.ev[5],
                ga.gap_now[0], ga.gap_now[1], ga.gap_now[2], ga.gap_now[3], ga.pj_now[0], ga.pj_now[1], ga.pj_now[2]
            );
            ga.gap_now = [0.0; 4];
            ga.pj_now = [0.0; 3];
        }
    }
    /// at the end of a solve: the gauge information of its normal equations H (N x N: [dense | raw frames]), the
    /// latents and the calibration free
    pub fn gauge_solve(&mut self, h: &M) {
        let w = &self.w;
        let (n, ncl) = (w.n, w.n_cal + w.n_lat);
        if h.nrows() != n || w.fr.is_empty() {
            return;
        }
        let c = w.fr.back().unwrap().x.p;
        let mut nm = M::zeros(n, 4);
        for (i, f) in w.fr.iter().enumerate() {
            let o = w.off[i];
            for a in 0..3 {
                nm[(o + a, a)] = 1.0;
            }
            let y = yaw_dir(&f.x, &c);
            for a in 0..15 {
                nm[(o + a, 3)] = y[a];
            }
        }
        let hn = h * &nm;
        let mut q = nm.tr_mul(&hn);
        if ncl > 0 {
            let mut hll = blk(h, 0, 0, ncl, ncl);
            for a in 0..ncl {
                hll[(a, a)] += crate::prec!(1e-12, 1e-6) * hll[(a, a)] + crate::prec!(1e-300, 1e-30);
            }
            let hl = blk(&hn, 0, 0, ncl, 4);
            q -= hl.tr_mul(&Ldlt::new(&hll).solve(&hl));
        }
        let (qp, qy) = Brk::gauge_pair(&nalgebra::Matrix4::from_fn(|i, j| q[(i, j)]));
        let ga = &mut self.st.ga;
        if ga.n_solve > 0 {
            ga.so_leak[0] += (qp - ga.so_prev[0]).max(0.0);
            ga.so_leak[1] += (qy - ga.so_prev[1]).max(0.0);
        }
        ga.so_prev = [qp, qy];
        ga.so_pos = qp.max(0.0).sqrt();
        ga.so_yaw = qy.sqrt();
        ga.n_solve += 1;
    }
    /// the line printed at the end of a run
    pub fn gauge_report(&self) {
        let ga = &self.st.ga;
        let r = |a: Real, b: Real| if b > 0.0 { (a / b).sqrt() } else { 0.0 };
        eprintln!(
            "GAUGE lin: dDisp {:.3e} of {:.3e} m, host att {:.3e} rad vel {:.3e} of {:.3e} m/s pos {:.3e} m imu {} trans {:.3e} yaw_cur {:.3e} yaw_lin {:.3e} rows {} trans {:.3e} yawA_cur {:.3e} yawB_cur {:.3e} yaw_cur {:.3e} yawA_lin {:.3e} yawB_lin {:.3e} yaw_lin {:.3e} block: pos {:.4e} yaw {:.4e} leak_pos {:.4e} leak_yaw {:.4e} at_lin: pos {:.4e} yaw {:.4e} leak_pos {:.4e} leak_yaw {:.4e} solve: pos {:.4e} yaw {:.4e} leak_pos {:.4e} leak_yaw {:.4e} null {:.3} ev {:.3e} {:.3e} {:.3e} {:.3e} {:.3e} {:.3e} projection: rows mean {:.3e} max {:.3e} inertial mean {:.3e} max {:.3e} transport mean {:.3e} max {:.3e}",
            r(ga.lin_d[0], ga.n_rows as Real),
            r(ga.lin_d[1], ga.n_rows as Real),
            r(ga.lin_d[2], ga.n_rows as Real),
            r(ga.lin_d[3], ga.n_rows as Real),
            r(ga.lin_d[4], ga.n_rows as Real),
            r(ga.lin_d[5], ga.n_rows as Real),
            ga.n_imu,
            r(ga.imu2[0], ga.imu2[3]),
            r(ga.imu2[1], ga.imu2[3]),
            r(ga.imu2[2], ga.imu2[3]),
            ga.n_rows,
            r(ga.t2, ga.tp2),
            r(ga.y2[0], ga.th2),
            r(ga.y2[1], ga.th2),
            r(ga.y2[2], ga.th2),
            r(ga.y2[3], ga.th2),
            r(ga.y2[4], ga.th2),
            r(ga.y2[5], ga.th2),
            ga.s_pos[0],
            ga.s_yaw[0],
            ga.leak_pos[0].sqrt(),
            ga.leak_yaw[0].sqrt(),
            ga.s_pos[1],
            ga.s_yaw[1],
            ga.leak_pos[1].sqrt(),
            ga.leak_yaw[1].sqrt(),
            ga.so_pos,
            ga.so_yaw,
            ga.so_leak[0].sqrt(),
            ga.so_leak[1].sqrt(),
            ga.null_sum / (ga.n_sys.max(1) as Real),
            ga.ev[0],
            ga.ev[1],
            ga.ev[2],
            ga.ev[3],
            ga.ev[4],
            ga.ev[5],
            ga.pj_sum[0] / ga.pj_n[0].max(1.0),
            ga.pj_max[0],
            ga.pj_sum[1] / ga.pj_n[1].max(1.0),
            ga.pj_max[1],
            ga.pj_sum[2] / ga.pj_n[2].max(1.0),
            ga.pj_max[2]
        );
    }
}
