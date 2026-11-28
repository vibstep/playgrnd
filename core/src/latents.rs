//! Latents: what is kept of the eliminated keyframes (fast.cpp's device; "compressed ghosts" of the review).
//!
//! The 15 scalars of a keyframe that leaves are not eliminated but become latent dense variables (columns nc ..
//! nc+nLat-1; linear variables with a value, no state behind them). When there are more than rmax, they are whitened
//! (unit information from all the rows that involve them, everything else fixed), rotated to the principal directions
//! of their coupling to the points, and only the weakest ones are eliminated, with the policy POL.
//!   SEL=0  coupling measured in sigmas of each point            T_k = G_k
//!   SEL=1  in information (what fast.cpp uses, SQRANK=1)        T_k = R_kk' G_k
//!   SEL=2  displacement of the point in bearing (rad) and inverse distance x baseline (docs/latent_selection_metric.md)
use crate::Real;
use crate::brk::Brk;
use crate::kern::{gemm, gemm_tn, qr_blocked, QrWs};
use crate::mat::*;
use crate::nav::boxminus;
use crate::points::Pt;
use crate::prof::Tic;
use crate::qr::*;
use rayon::prelude::*;

impl Brk {
    /// the dense columns in a new order: order[new] = old
    pub fn permute_cols(&mut self, order: &[usize]) {
        let (k, ld) = (self.w.k, self.w.ld);
        let mut r2 = M::zeros(self.rx.nrows(), k);
        for a in 0..k {
            set_blk_from(&mut r2, 0, a, &self.rx, 0, order[a], self.rx.nrows(), 1);
        }
        self.rx = r2;
        for p in self.pt.values_mut() {
            let m = p.a.nrows();
            if m == 0 {
                continue;
            }
            let mut a2 = p.a.clone();
            for a in 0..k {
                set_blk_from(&mut a2, 0, ld + a, &p.a, 0, ld + order[a], m, 1);
            }
            p.a = a2;
        }
        let mut inv = vec![0usize; k];
        for a in 0..k {
            inv[order[a]] = a;
        }
        for f in self.w.fr.iter_mut() {
            if f.blk {
                f.col = inv[f.col];
            }
        }
        for c in 0..crate::MAXCAM {
            if self.w.cal_col[c] >= 0 {
                self.w.cal_col[c] = inv[self.w.cal_col[c] as usize] as i32;
            }
            if self.w.cal_t[c] >= 0 {
                self.w.cal_t[c] = inv[self.w.cal_t[c] as usize] as i32;
            }
        }
    }
    /// the 15 scalars of frame fi become latents (its columns are contiguous; they move behind the present latents)
    pub fn to_latents(&mut self, fi: usize) {
        let _t = Tic::new("b:lat:perm");
        let (n_cal, n_lat, ld) = (self.w.n_cal + self.w.n_hc, self.w.n_lat, self.w.ld);
        let gcol = self.w.fr[fi].col;
        let dst = n_cal + n_lat;
        assert!(self.w.fr[fi].blk && gcol >= dst);
        let dg = boxminus(&self.w.fr[fi].x, &self.w.fr[fi].lin);
        // the columns dst .. gcol+15 turn by 15 places (the same layout as `permute_cols` with the frame's columns
        // moved to dst), in place
        let kr = self.rx.nrows();
        self.rx.as_mut_slice()[dst * kr..(gcol + 15) * kr].rotate_right(15 * kr);
        #[cfg(feature = "cuda")]
        if self.ds_act() {
            let k = self.w.k;
            let map: Vec<i32> = (0..k).map(|x| if x < dst || x >= gcol + 15 { x as i32 } else if x < dst + 15 { (gcol + x - dst) as i32 } else { (x - 15) as i32 }).collect();
            self.ds_map_dense(&map);
        }
        if !self.ds_on() {
            for p in self.pt.values_mut() {
                let m = p.a.nrows();
                if m > 0 {
                    p.a.as_mut_slice()[(ld + dst) * m..(ld + gcol + 15) * m].rotate_right(15 * m);
                }
            }
        }
        #[cfg(feature = "cuda")]
        if self.ds_act() && !self.ds_on() {
            self.ds_check("res: chk to_latents");
        }
        for f in self.w.fr.iter_mut() {
            if f.blk {
                if f.col == gcol {
                    f.col = dst;
                } else if f.col >= dst && f.col < gcol {
                    f.col += 15;
                }
            }
        }
        let mut lv = V::zeros(n_lat + 15);
        lv.rows_mut(0, n_lat).copy_from(&self.w.lat_val);
        lv.rows_mut(n_lat, 15).copy_from(&dg);
        self.w.lat_val = lv;
        self.w.n_lat += 15;
    }
    /// More than rmax latents: the weakest directions are eliminated (see the head of the file).
    ///
    /// The work over the points is done on fixed chunks of points (the result does not depend on the number of
    /// threads), each chunk as one tall matrix [latent columns of the rows of its points]:
    ///   whitening   the triangular factor of [dense block; all the points; 1e-6 I] on the latent columns is that of
    ///               [dense block; the triangular factors of the chunks; 1e-6 I] (a factor is unique up to the signs
    ///               of its rows, and the whitened coordinates do not depend on them);
    ///   selection   (SEL=0) G = (chunk) Rall^-1 with one triangular solve along the columns, G'G as one product;
    ///   rotation    of the latent columns of every point, in place.
    /// Rows of points that have nothing on the latents are left out (they are zero rows of all of this).
    pub fn compress_latents(&mut self) {
        let _t = Tic::new("b:latents");
        let (rmax, sel, pol) = (self.w.cfg.rmax, self.w.cfg.sel, self.w.cfg.pol);
        if self.w.n_lat <= rmax {
            return;
        }
        #[cfg(feature = "cuda")]
        if self.ds_on() {
            self.compress_latents_dev();
            return;
        }
        let (c0, l, k, ld) = (self.w.n_cal + self.w.n_hc, self.w.n_lat, self.w.k, self.w.ld);
        #[cfg(feature = "cuda")]
        let g_dev = if self.ds_act() {
            let slots = self.ds_used();
            Some(self.ds.as_mut().unwrap().gram(&slots, ld + c0, l))
        } else {
            None
        };
        let w = &self.w;
        let mut ps: Vec<&mut Pt> = self.pt.values_mut().filter(|p| p.a.nrows() > 0).collect();
        crate::prof::count("latents: points with rows", ps.len() as Real);
        crate::prof::count("latents: K", k as Real);
        const PC: usize = 96;
        // the latent columns of the rows of a chunk of points, as one matrix (rows x l, column by column)
        let gather = |c: &[&mut Pt], buf: &mut Vec<Real>| -> usize {
            let mut rows = 0;
            for p in c.iter() {
                let m = p.a.nrows();
                if amax_slice(&p.a.as_slice()[(ld + c0) * m..(ld + c0 + l) * m]) > 0.0 {
                    rows += m;
                }
            }
            buf.clear();
            buf.resize(rows * l, 0.0);
            let mut o = 0;
            for p in c.iter() {
                let m = p.a.nrows();
                let blk = &p.a.as_slice()[(ld + c0) * m..(ld + c0 + l) * m];
                if amax_slice(blk) > 0.0 {
                    for j in 0..l {
                        buf[j * rows + o..j * rows + o + m].copy_from_slice(&blk[j * m..(j + 1) * m]);
                    }
                    o += m;
                }
            }
            rows
        };
        // ---- whitening: Rall
        let _tq = Tic::new("b:lat:qr");
        let tops: Vec<(Vec<Real>, usize, usize)> = ps
            .par_chunks(PC)
            .map(|c| {
                let mut buf = Vec::new();
                let rows = gather(c, &mut buf);
                qr_blocked(&mut buf, rows.max(1), rows, l, l, &mut QrWs::default());
                (buf, rows, rows.min(l))
            })
            .collect();
        let nrow = k + tops.iter().map(|t| t.2).sum::<usize>() + l;
        crate::prof::count("latents: rows of the points", tops.iter().map(|t| t.1).sum::<usize>() as Real);
        let mut s = M::zeros(nrow, l);
        set_blk_from(&mut s, 0, 0, &self.rx, 0, c0, k, l);
        let mut o = k;
        {
            let sd = s.as_mut_slice();
            for (buf, rows, top) in tops.iter() {
                for j in 0..l {
                    sd[j * nrow + o..j * nrow + o + top].copy_from_slice(&buf[j * rows..j * rows + top]);
                }
                o += top;
            }
        }
        drop(tops);
        for a in 0..l {
            s[(nrow - l + a, a)] = 1e-6;
        }
        qr_blocked(s.as_mut_slice(), nrow, nrow, l, l, &mut QrWs::default());
        let rall = blk(&s, 0, 0, l, l);
        drop(s);
        drop(_tq);
        // ---- selection: the coupling of the whitened latents to the points
        let _ts = Tic::new("b:lat:sel");
        let mut mm = M::zeros(l, l);
        if sel == 0 {
            let rall_ref = &rall;
            let parts: Vec<Vec<Real>> = ps
                .par_chunks(PC)
                .map(|c| {
                    let mut buf = Vec::new();
                    let rows = gather(c, &mut buf);
                    let mut g = vec![0.0; l * l];
                    if rows > 0 {
                        upper_solve_right_in_place(rall_ref, &mut buf, rows);
                        gemm_tn(l, rows, l, 1.0, &buf, rows, &buf, rows, 0.0, &mut g, l);
                    }
                    g
                })
                .collect();
            for g in &parts {
                axpy(mm.as_mut_slice(), 1.0, g);
            }
        } else {
            let (sel_rho, sel_base) = (w.cfg.sel_rho, w.cfg.sel_base);
            let tt: Vec<M> = ps
                .par_iter()
                .with_min_len(8)
                .map(|p| {
                    let p: &Pt = p;
                    let g = upper_solve_right(&rall, &cols(&p.a, ld + c0, l));
                    let t = if sel == 1 {
                        p.a.columns(0, ld).transpose() * g
                    } else {
                        let a_s = if w.cfg.lift && p.moved { p.a.columns(0, ld) * w.ell_s(&w.host_of(p).x, &p.ra, p.hcam) } else { cols(&p.a, 0, 3) };
                        let hh = a_s.transpose() * &a_s;
                        let mut h = M3::from_column_slice(hh.as_slice());
                        h[(0, 0)] += 1e-6;
                        h[(1, 1)] += 1e-6;
                        h[(2, 2)] += 1.0 / (sel_rho * sel_rho);
                        let mut t = Ldlt::new3(&h).solve(&(a_s.transpose() * g));
                        for c in 0..t.ncols() {
                            t[(2, c)] *= sel_base;
                        }
                        t
                    };
                    t.transpose() * &t
                })
                .collect();
            for t in &tt {
                mm += t;
            }
        }
        drop(_ts);
        let _te = Tic::new("b:lat:eig");
        let (eva, eve) = sym_eigen(&mm);
        if w.cfg.dbg_it == -2 {
            // (DBGIT=-2) the whitening and the coupling matrix of the latent selection
            let dmin = (0..l).map(|a| rall[(a, a)].abs()).fold(Real::INFINITY, |a: Real, b| a.min(b));
            let dmax = (0..l).map(|a| rall[(a, a)].abs()).fold(0.0 as Real, |a: Real, b| a.max(b));
            eprintln!(
                "DBGLAT l {} rall diag [{}, {}] finite {} mm max {} finite {} eig [{}, {}]",
                l,
                crate::fmt::g6(dmin),
                crate::fmt::g6(dmax),
                rall.iter().all(|x| x.is_finite()),
                crate::fmt::g6(mm.amax()),
                mm.iter().all(|x| x.is_finite()),
                crate::fmt::g6(eva.min()),
                crate::fmt::g6(eva.max())
            );
        }
        drop(_te);
        let _tr = Tic::new("b:lat:rot");
        // strongest first
        let mut wm = M::zeros(l, l);
        let mut ev = V::zeros(l);
        for a in 0..l {
            ev[a] = eva[l - 1 - a];
            set_blk_from(&mut wm, 0, a, &eve, 0, l - 1 - a, l, 1);
        }
        let mut all = 0.0;
        let mut kept = 0.0;
        for a in 0..l {
            all += ev[a].max(0.0);
        }
        for a in 0..rmax {
            kept += ev[a].max(0.0);
        }
        self.st.lat_all += f64::from(all);
        self.st.lat_kept += f64::from(kept);
        // lat = X y with X = Rall^-1 W
        let x = upper_solve(&rall, &wm);
        #[cfg(feature = "cuda")]
        if g_dev.is_some() {
            self.rx_before_rot = self.rx.clone();
        }
        let mut rl = M::zeros(k, l);
        gemm(k, l, l, 1.0, &self.rx.as_slice()[c0 * k..], k, x.as_slice(), l, 0.0, rl.as_mut_slice(), k);
        set_blk(&mut self.rx, 0, c0, &rl);
        // (the rows of X one after the other: a row of a point's latent columns times X is a sum of them)
        let xt = x.transpose();
        let xr = xt.as_slice();
        ps.par_iter_mut().with_min_len(32).for_each_init(
            || vec![0.0 as Real; l],
            |tmp, p| {
                let m = p.a.nrows();
                let blk = &mut p.a.as_mut_slice()[(ld + c0) * m..(ld + c0 + l) * m];
                if !(amax_slice(blk) > 0.0) {
                    return;
                }
                for i in 0..m {
                    for x in tmp.iter_mut() {
                        *x = 0.0;
                    }
                    for q in 0..l {
                        let a = blk[q * m + i];
                        if a != 0.0 {
                            axpy(tmp, a, &xr[q * l..(q + 1) * l]);
                        }
                    }
                    for j in 0..l {
                        blk[j * m + i] = tmp[j];
                    }
                }
            },
        );
        drop(ps);
        drop(_tr);
        #[cfg(feature = "cuda")]
        if let Some(g) = g_dev {
            // (checked: the whitening from the device's Gram matrix against the host's factor; the device's rows
            //  rotated by the host's X)
            let rxl = nalgebra::DMatrix::<f64>::from_fn(k, l, |i, j| self.rx_before_rot[(i, c0 + j)] as f64);
            let mut hall = rxl.tr_mul(&rxl) + &g;
            for a in 0..l {
                hall[(a, a)] += 1e-12;
            }
            let rh = rall.map(|x| x as f64);
            let hh = rh.tr_mul(&rh);
            crate::prof::count("res: chk latents whitening (Rall'Rall, rel.)", ((&hh - &hall).amax() / hall.amax().max(1e-300)) as Real);
            let slots = self.ds_used();
            self.ds.as_mut().unwrap().rot(&slots, ld + c0, l, &x);
            self.ds_check("res: chk latents rotation");
        }
        self.w.lat_val = wm.transpose() * (&rall * &self.w.lat_val);
        if pol == 2 {
            self.elim_block_known(c0 + rmax, l - rmax, 1);
        } else {
            self.elim_scalars(&(c0 + rmax..c0 + l).collect::<Vec<usize>>(), 1);
        }
        self.w.lat_val = V::from_fn(rmax, |i, _| self.w.lat_val[i]);
        self.w.n_lat = rmax;
    }
}
