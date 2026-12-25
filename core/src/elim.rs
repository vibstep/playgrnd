//! The dense block and the elimination of its variables.
//!
//! Elimination of a dense scalar that points depend on (POL): 0 a copy of its row scaled by sqrt(1/n) is rotated
//! through each of the n coupled points (Weighted_Point_Marginalization_Recipe.md; conservative); 3 the same with
//! weights proportional to the coupling (4: to its square); 1 full copies (over-confident); 2 the scalar taken as
//! known given the rest of the dense block (what fast.cpp does with its dropped directions).
use crate::Real;
use crate::brk::Brk;
use crate::kern::{is_upper, qr_add_rows, qr_blocked_par, qr_blocked_rows, QrWs};
use crate::mat::*;
use crate::points::Pt;
use crate::prof::Tic;
use crate::qr::*;
use rayon::prelude::*;

impl Brk {
    /// n new dense columns at the end
    pub fn add_cols(&mut self, n: usize) {
        let _t = Tic::new("b:addcols");
        let k = self.w.k;
        let mut r2 = M::zeros(k + n, k + n);
        set_blk(&mut r2, 0, 0, &self.rx);
        self.rx = r2;
        let mut d2 = V::zeros(k + n);
        d2.rows_mut(0, k).copy_from(&self.dx);
        self.dx = d2;
        let ld = self.w.ld;
        #[cfg(feature = "cuda")]
        if let Some(ds) = self.ds.as_mut() {
            // (the store: the columns behind K are zero already)
            ds.ensure_cap(k + n);
            if ds.on {
                self.w.k += n;
                return;
            }
        }
        let mut ps: Vec<&mut Pt> = self.pt.values_mut().filter(|p| p.a.nrows() > 0).collect();
        ps.par_iter_mut().with_min_len(64).for_each(|p| {
            let m = p.a.nrows();
            let mut d: Vec<Real> = std::mem::replace(&mut p.a, M::zeros(0, 0)).data.into();
            d.resize(m * (ld + k + n), 0.0);
            p.a = M::from_vec(m, ld + k + n, d);
        });
        self.w.k += n;
    }
    /// rows [dense (K) | rhs] join the dense block
    pub fn ingest_rows(&mut self, p: &M) {
        let _t = Tic::new("b:rows");
        if p.nrows() == 0 {
            return;
        }
        if crate::inglog8::on() {
            // (INGLOG8) the dense block before the first rows enter
            self.ing8_snapshot();
        }
        let (k, np) = (self.w.k, p.nrows());
        if np <= 96 && is_upper(self.rx.as_slice(), k.max(1), k) {
            crate::prof::count("rows: np (added to the triangle)", np as Real);
            // few rows under a triangular block: each reflection involves one of its rows and the new ones
            let mut r = M::zeros(k, k + 1);
            set_blk(&mut r, 0, 0, &self.rx);
            r.view_mut((0, k), (k, 1)).copy_from(&self.dx);
            let mut q = p.clone();
            qr_add_rows(r.as_mut_slice(), k.max(1), k, k + 1, q.as_mut_slice(), np, np);
            self.rx = blk(&r, 0, 0, k, k);
            self.dx = V::from_fn(k, |i, _| r[(i, k)]);
        } else {
            // the triangular factor of the stack (the reflection of the right-hand side column is not needed).
            // Many more rows than columns: fixed chunks of rows (at least 3 K each; the last one takes the rest) are
            // first reduced to their triangles, in parallel; the stack is then the block and those triangles. The
            // chunks depend on the sizes only, so the result does not depend on the number of threads.
            let c = (3 * k).max(256);
            let nc = if k > 0 && self.w.cfg.rows_chunks { np / c } else { 0 };
            crate::prof::count(if nc >= 2 { "rows: np (chunks)" } else { "rows: np (one stack)" }, np as Real);
            let _tc = Tic::new("b:rows:chunks");
            let tri: Vec<Vec<Real>> = if nc >= 2 {
                let pd = p.as_slice();
                (0..nc)
                    .into_par_iter()
                    .map(|i| {
                        let (r0, r1) = (i * c, if i + 1 == nc { np } else { (i + 1) * c });
                        let m = r1 - r0;
                        let mut b = vec![0.0; m * (k + 1)];
                        for j in 0..k + 1 {
                            b[j * m..(j + 1) * m].copy_from_slice(&pd[j * np + r0..j * np + r1]);
                        }
                        // (the columns behind a panel updated in parallel parts, inside the parallel chunks: with two
                        //  chunks and more threads than that the other threads have work; the same numbers as
                        //  `qr_blocked`, a column of the update does not depend on the columns updated with it)
                        qr_blocked_par(&mut b, m, m, k + 1, k, &mut QrWs::default());
                        // (the triangle and the right-hand side: K rows)
                        let mut t = vec![0.0; k * (k + 1)];
                        for j in 0..k + 1 {
                            let n = (j + 1).min(k);
                            t[j * k..j * k + n].copy_from_slice(&b[j * m..j * m + n]);
                        }
                        t
                    })
                    .collect()
            } else {
                Vec::new()
            };
            drop(_tc);
            let _ts = Tic::new("b:rows:stack");
            let ns = if nc >= 2 { nc * k } else { np };
            let mut s = M::zeros(k + ns, k + 1);
            set_blk(&mut s, 0, 0, &self.rx);
            s.view_mut((0, k), (k, 1)).copy_from(&self.dx);
            if nc >= 2 {
                let sd = s.as_mut_slice();
                for (i, t) in tri.iter().enumerate() {
                    for j in 0..k + 1 {
                        let o = j * (k + ns) + k + i * k;
                        sd[o..o + k].copy_from_slice(&t[j * k..(j + 1) * k]);
                    }
                }
            } else {
                set_blk(&mut s, k, 0, p);
            }
            // (the block on top is triangular as a rule, and so are the chunks' triangles: under the panel of the
            //  columns j0..j1 the rows j1..K of each are zero, and `qr_blocked_rows` leaves them out; the same numbers.
            //  Where the block is not triangular the kernel finds the hint wrong and takes all the rows.)
            let (ms, ntri) = (k + ns, if nc >= 2 { nc } else { 0 });
            let hint = move |j0: usize, j1: usize, out: &mut Vec<(usize, usize)>| {
                if j1 >= k {
                    out.push((j0, ms));
                } else if ntri == 0 {
                    out.push((j0, j1));
                    out.push((k, ms));
                } else {
                    out.push((j0, j1));
                    for i in 0..ntri {
                        out.push((k + i * k, k + i * k + j1));
                    }
                }
            };
            qr_blocked_rows(s.as_mut_slice(), k + ns, k + ns, k + 1, k, &mut QrWs::default(), true, &hint);
            self.rx = blk(&s, 0, 0, k, k);
            self.dx = V::from_fn(k, |i, _| s[(i, k)]);
        }
        self.st.n_ing_rows += np as i64;
    }
    /// Dense columns j..j+n-1 that nothing depends on any more (no point has an entry there): removed, exactly.
    pub fn elim_free(&mut self, j: usize, n: usize) {
        if crate::inglog8::on() {
            self.ing8_elim(&(j..j + n).collect::<Vec<usize>>(), 0, 2);
        }
        let k = self.w.k;
        // the columns removed may still carry rows (information on them and on the others): exact marginalization
        let mut t = M::zeros(k, k + 1); // [removed (n) | left of them (j) | right of them | rhs]
        set_blk_from(&mut t, 0, 0, &self.rx, 0, j, k, n);
        set_blk_from(&mut t, 0, n, &self.rx, 0, 0, k, j);
        set_blk_from(&mut t, 0, n + j, &self.rx, 0, j + n, k, k - n - j);
        t.view_mut((0, k), (k, 1)).copy_from(&self.dx);
        let piv = partial_qr(&mut t, n, crate::prec!(1e-11, 1e-5));
        let mut r = blk(&t, piv, n, k - piv, k - n + 1);
        tri_qr_in_place(&mut r);
        self.rx = M::zeros(k - n, k - n);
        self.dx = V::zeros(k - n);
        let rr = r.nrows().min(k - n);
        set_blk_from(&mut self.rx, 0, 0, &r, 0, 0, rr, k - n);
        for i in 0..rr {
            self.dx[i] = r[(i, k - n)];
        }
        let ld = self.w.ld;
        #[cfg(feature = "cuda")]
        if self.ds_act() {
            let map: Vec<i32> = (0..k - n).map(|x| if x < j { x as i32 } else { (x + n) as i32 }).collect();
            self.ds_map_dense(&map);
        }
        if !self.ds_on() {
            for p in self.pt.values_mut() {
                if p.a.nrows() > 0 {
                    remove_cols(&mut p.a, ld + j, n);
                }
            }
        }
        for _ in 0..n {
            self.w.shift_cols(j);
        }
        #[cfg(feature = "cuda")]
        if self.ds_act() && !self.ds_on() {
            self.ds_check("res: chk elim_free");
        }
    }
    /// (GPURES=1) a host path that needs the rows: they come to the host, which is the master until `ds_host_end`
    pub fn ds_host_begin(&mut self) -> bool {
        #[cfg(feature = "cuda")]
        if self.ds_on() {
            self.ds_pull_all();
            self.ds.as_mut().unwrap().on = false;
            crate::prof::count("res: host paths with the rows (all rows moved)", 1.0);
            return true;
        }
        false
    }
    pub fn ds_host_end(&mut self, was: bool) {
        #[cfg(feature = "cuda")]
        if was {
            self.ds.as_mut().unwrap().on = true;
            self.ds_push_all();
        }
        let _ = was;
    }
    /// Dense scalar j eliminated; the points that depend on it get a weighted copy of its row (see the head of the
    /// file). kind: 0 a scalar of a non-keyframe, 1 of a keyframe (statistics).
    pub fn elim_scalar(&mut self, j: usize, kind: usize) {
        self.elim_scalars(&[j], kind);
    }
    /// The dense scalars `ecols` (columns of the present layout) eliminated one after the other in the order given,
    /// each as `elim_scalar_seq` does it.
    ///
    /// (1) Dense block: the rows that hold the eliminated scalars are the first rows of the triangular factor with
    /// those columns in front, in the order of elimination (a triangular factor is unique up to the signs of its
    /// rows); the rest of that factor is the dense block that is left. One triangularization instead of one per
    /// scalar.
    /// (2) Points: the row of scalar t is rotated into the rows of each coupled point with one reflection, which
    /// involves that point alone; its weight depends on the other points only through the number of points coupled
    /// to scalar t at that moment. So there is one parallel pass over the points per scalar, in which every coupled
    /// point takes its copy and says whether it is coupled to the next scalar.
    /// (3) A reflection is decided by the entries of the point's rows on the eliminated columns alone, and what it
    /// does to a row is to replace it by a combination of the rows of the point and of the dense row. So the passes
    /// work on a small store: per point its rows on the eliminated columns and on its own columns, carried through
    /// the reflections exactly as the sequential elimination does, and the coefficients of that combination (T on
    /// its rows before the elimination, S on the dense rows). The rows themselves are formed once, at the end, as
    /// T (rows) + S (dense rows): one pass over the long rows instead of one per scalar.
    /// (4) The numbers of coupled points are first taken from the rows as they are before the elimination; with
    /// them every point goes through all the scalars by itself (its part of the small store stays in the cache),
    /// checking at each scalar that the test of the sequential elimination says what was assumed. If a point finds
    /// otherwise nothing of that pass is kept, and (2) is done as said: a pass per scalar, counting as it goes
    /// (ELIMSTEPS=1: always).
    /// If the dense block holds nothing of one of the scalars the sequential elimination is used (it decides scalar
    /// by scalar what to do). POL 0, 1, 2; POL 3, 4 (weights from the couplings of all the points): sequential.
    pub fn elim_scalars(&mut self, ecols: &[usize], kind: usize) {
        let ne = ecols.len();
        if ne == 0 {
            return;
        }
        if crate::inglog8::on() {
            self.ing8_elim(ecols, kind, 0);
        }
        let pol = self.w.cfg.pol;
        if self.w.cfg.elim_chk > 0 && (0..=2).contains(&pol) {
            self.elim_scalars_checked(ecols, kind);
            return;
        }
        if !(0..=2).contains(&pol) || self.w.cfg.elim_seq || !self.elim_scalars_block(ecols, kind) {
            // one by one: the column of scalar t in the layout of that moment
            let was = self.ds_host_begin();
            for t in 0..ne {
                let cur = ecols[t] - ecols[..t].iter().filter(|&&e| e < ecols[t]).count();
                self.elim_scalar_seq(cur, kind);
            }
            self.ds_host_end(was);
            #[cfg(feature = "cuda")]
            if self.ds_act() && !self.ds_on() {
                // (checked: the device follows the host's rows)
                self.ds_check("res: chk resync after a sequential elimination");
            }
        }
    }
    /// ELIMCHK: both ways from the same state, compared; the sequential result stays.
    fn elim_scalars_checked(&mut self, ecols: &[usize], kind: usize) {
        // the Gram matrix of [rows | rhs] (it does not depend on the signs or on a rotation of the rows)
        let gram = |a: &M, d: &V| -> M {
            let mut t = M::zeros(a.nrows(), a.ncols() + 1);
            set_blk(&mut t, 0, 0, a);
            t.view_mut((0, a.ncols()), (a.nrows(), 1)).copy_from(d);
            t.tr_mul(&t)
        };
        let snap_dense = (self.rx.clone(), self.dx.clone());
        let snap_pts: Vec<(i32, M, V)> = self.pt.iter().filter(|(_, p)| p.a.nrows() > 0).map(|(id, p)| (*id, p.a.clone(), p.d.clone())).collect();
        let snap_st = self.st.clone();
        let snap_w = (self.w.k, self.w.fr.iter().map(|f| f.col).collect::<Vec<usize>>(), self.w.cal_col, self.w.cal_t);
        let ok = self.elim_scalars_block(ecols, kind);
        let blk_dense = gram(&self.rx, &self.dx);
        let blk_pts: Vec<M> = snap_pts.iter().map(|(id, _, _)| gram(&self.pt[id].a, &self.pt[id].d)).collect();
        let blk_st = self.st.clone();
        // back to the state before
        let restore = |e: &mut Brk| {
            e.rx = snap_dense.0.clone();
            e.dx = snap_dense.1.clone();
            for (id, a, d) in snap_pts.iter() {
                let p = e.pt.get_mut(id).unwrap();
                p.a = a.clone();
                p.d = d.clone();
            }
            e.st = snap_st.clone();
            e.w.k = snap_w.0;
            for (f, c) in e.w.fr.iter_mut().zip(snap_w.1.iter()) {
                f.col = *c;
            }
            e.w.cal_col = snap_w.2;
            e.w.cal_t = snap_w.3;
        };
        if ok {
            restore(self);
        }
        crate::prof::count("elimchk: one pass refused", if ok { 0.0 } else { 1.0 });
        if !ok {
            for t in 0..ecols.len() {
                let cur = ecols[t] - ecols[..t].iter().filter(|&&e| e < ecols[t]).count();
                self.elim_scalar_seq(cur, kind);
            }
            return;
        }
        for t in 0..ecols.len() {
            let cur = ecols[t] - ecols[..t].iter().filter(|&&e| e < ecols[t]).count();
            self.elim_scalar_seq(cur, kind);
        }
        let seq_dense = gram(&self.rx, &self.dx);
        crate::prof::count("elimchk: dense block, relative difference of the Gram matrix", (&blk_dense - &seq_dense).norm() / seq_dense.norm().max(crate::prec!(1e-300, 1e-30)));
        let mut worst = 0.0 as Real;
        for ((id, _, _), gb) in snap_pts.iter().zip(blk_pts.iter()) {
            let p = &self.pt[id];
            let gs = gram(&p.a, &p.d);
            let e = if gs.shape() == gb.shape() { (gb - &gs).norm() / gs.norm().max(crate::prec!(1e-300, 1e-30)) } else { Real::INFINITY };
            worst = worst.max(e);
        }
        crate::prof::count("elimchk: points, largest relative difference of the Gram matrix of a point's rows", worst);
        let (a, b) = (&blk_st, &self.st);
        let mut ds = 0.0 as Real;
        for k in 0..2 {
            ds = ds.max((a.ret_sum[k] - b.ret_sum[k]).abs() as Real).max(((a.coup_sum[k] - b.coup_sum[k]).abs() / b.coup_sum[k].abs().max(1e-300)) as Real);
            ds = ds.max(((a.ret_w[k] - b.ret_w[k]).abs() / b.ret_w[k].abs().max(1e-300)) as Real).max((a.share_sum[k] - b.share_sum[k]).abs() as Real);
            ds = ds.max((a.ret_n[k] - b.ret_n[k]).abs() as Real).max((a.pass_n[k] - b.pass_n[k]).abs() as Real);
        }
        crate::prof::count("elimchk: statistics, largest difference", ds);
        if self.w.cfg.elim_chk == 2 {
            restore(self);
            self.elim_scalars_block(ecols, kind);
        }
    }
    /// `elim_scalars` with the reflections applied at the end; false (and nothing changed) when the dense block holds
    /// nothing of one of the scalars: the sequential elimination then decides, scalar by scalar.
    fn elim_scalars_block(&mut self, ecols: &[usize], kind: usize) -> bool {
        let _t = Tic::new("b:elim");
        let ne = ecols.len();
        let (k, ld, pol) = (self.w.k, self.w.ld, self.w.cfg.pol);
        let mut is_e = vec![false; k];
        for &e in ecols {
            assert!(!is_e[e], "elim_scalars: a column twice");
            is_e[e] = true;
        }
        let others: Vec<usize> = (0..k).filter(|&c| !is_e[c]).collect();
        // ---- dense block: [eliminated (in order) | the others | rhs]
        let mut s = M::zeros(k, k + 1);
        for (t, &e) in ecols.iter().enumerate() {
            set_blk_from(&mut s, 0, t, &self.rx, 0, e, k, 1);
        }
        for (a, &o) in others.iter().enumerate() {
            set_blk_from(&mut s, 0, ne + a, &self.rx, 0, o, k, 1);
        }
        s.view_mut((0, k), (k, 1)).copy_from(&self.dx);
        {
            let _t = Tic::new("b:elim:dense");
            crate::prof::count("elim: scalars of a block elimination", ne as Real);
            // (the dense block being triangular, the stack is zero below row max(j, E) in column j, E the last of
            //  the eliminated columns, and stays so while the columns before j are reduced: the rows from
            //  max(j1, E + 1) on are zero under the panel j0..j1, and `qr_blocked_rows` leaves them out; the same
            //  numbers. Where the block is not triangular the kernel finds the hint wrong and takes all the rows.)
            let emax = ecols.iter().copied().max().unwrap_or(0);
            let hint = move |j0: usize, j1: usize, out: &mut Vec<(usize, usize)>| out.push((j0, j1.max(emax + 1).min(k)));
            qr_blocked_rows(s.as_mut_slice(), k, k, k + 1, k, &mut QrWs::default(), true, &hint);
        }
        // every scalar must be held by the dense block (the sequential test, on the factor left at its turn)
        let mut sc = vec![0.0 as Real; k + 1];
        for i in (0..k).rev() {
            let mut rm = 0.0 as Real;
            for c in i..=k {
                rm = rm.max(s[(i, c)].abs());
            }
            sc[i] = rm.max(sc[i + 1]);
        }
        for t in 0..ne {
            if !(s[(t, t)].abs() > crate::prec!(1e-13, 1e-6) * sc[t]) {
                return false;
            }
        }
        // ---- the points with rows; the first scalar each one is coupled to (from its rows as they are)
        let known_pol = self.ph.known_pol;
        #[allow(unused_mut, unused_variables)]
        let mut dev_void = false;
        #[cfg(feature = "cuda")]
        if self.ds_act() {
            // (GPURES: the pass on the device's rows; checked: from the same state as the host's, compared below)
            let r = self.ds_elim(&s, ecols, &is_e, known_pol);
            if self.ds_on() {
                return match r {
                    Some((stat, nt)) => {
                        self.elim_finish(&s, ecols, kind, &stat, &nt);
                        true
                    }
                    None => false,
                };
            }
            dev_void = r.is_none();
        }
        #[cfg(feature = "cuda")]
        let ds_act = self.ds_act();
        let mut ps: Vec<&mut Pt> = Vec::new();
        let mut psk: Vec<bool> = Vec::new(); // (front end) kept to be found again
        for (id, p) in self.pt.iter_mut() {
            if p.a.nrows() > 0 {
                psk.push(known_pol && self.ph.is_dorm(*id));
                ps.push(p);
            }
        }
        #[cfg(feature = "cuda")]
        if crate::gpu::stage("slide") && ne <= 64 && !self.w.cfg.elim_steps && !ds_act {
            // (GPU: the census and the one pass over the coupled points on the device; None: void, the CPU below)
            if let Some((stat, nt)) = crate::gslide::elim_points(&mut ps, &psk, ecols, &is_e, k, ld, pol, known_pol, &s) {
                drop(ps);
                self.elim_finish(&s, ecols, kind, &stat, &nt);
                return true;
            }
        }
        let is_e_ref = &is_e;
        let _tc = Tic::new("b:elim:census");
        let t1: Vec<(usize, Real, u64)> = ps.par_iter().with_min_len(64).map(|p| first_coupled(&p.a, ld, ecols, is_e_ref)).collect();
        drop(_tc);
        let _ts = Tic::new("b:elim:steps");
        // ---- the small store: per coupled point, m rows on [eliminated (in order) | point (LD) | T (m) | S (ne)]
        let mut wp: Vec<WPt> = Vec::new();
        let mut cp: Vec<&mut Pt> = Vec::new(); // the points coupled to some scalar
        let mut rest: Vec<&mut Pt> = Vec::new(); // the others: the columns go, nothing else
        let mut total = 0;
        for (i, p) in ps.into_iter().enumerate() {
            if t1[i].0 < ne {
                let m = p.a.nrows();
                wp.push(WPt { off: total, m, base: 0, ub: 0.0, a0: t1[i].1, cpl: true, t1: t1[i].0, known: psk[i], alone: t1[i].2 });
                total += m * (2 * ne + ld + m);
                cp.push(p);
            } else {
                rest.push(p);
            }
        }
        let mut wr = std::mem::take(&mut self.scratch.elim_rows);
        wr.clear();
        wr.resize(total, 0.0);
        let mut stat = vec![(-1.0 as Real, 0.0 as Real); wp.len() * ne]; // (retained fraction, coupling) per point and scalar
        let mut nt = vec![0usize; ne];
        // the dense rows of the eliminated scalars on the columns that stay, row by row: [point (LD): zero | other
        // dense | rhs]; their largest entries (rhs excluded)
        let nco = ld + k - ne;
        let mut rrows = vec![0.0 as Real; ne * (nco + 1)];
        let mut rsmax = vec![0.0 as Real; ne];
        for t in 0..ne {
            for c in ne..=k {
                rrows[t * (nco + 1) + ld + c - ne] = s[(t, c)];
                if c < k {
                    rsmax[t] = rsmax[t].max(s[(t, c)].abs());
                }
            }
        }
        {
            // fixed chunks of points, each with its part of the store
            const CH: usize = 32;
            let mut chunks: Vec<(&mut [WPt], &mut [Real], &mut [(Real, Real)], &mut [&mut Pt])> = Vec::new();
            let (mut wp_rest, mut wr_rest, mut st_rest, mut cp_rest) = (&mut wp[..], &mut wr[..], &mut stat[..], &mut cp[..]);
            while !wp_rest.is_empty() {
                let n = CH.min(wp_rest.len());
                let (a, b) = wp_rest.split_at_mut(n);
                let base = a[0].off;
                let len: usize = a.iter().map(|p| p.m * (2 * ne + ld + p.m)).sum();
                for p in a.iter_mut() {
                    p.off -= base;
                }
                let (c, d) = wr_rest.split_at_mut(len);
                let (e, f) = st_rest.split_at_mut(n * ne);
                let (g, h) = cp_rest.split_at_mut(n);
                chunks.push((a, c, e, g));
                wp_rest = b;
                wr_rest = d;
                st_rest = f;
                cp_rest = h;
            }
            // per scalar, once the number n of points coupled to it is known (nk of them take it as known): the
            // weight of a point's copy of the dense row; on the eliminated columns, the dense row times the square
            // root of the weight (the copy), and divided by the entry of the scalar (for a point that takes the
            // scalar as known); the largest entries of the two over all the columns alive (rhs excluded)
            let mut tab_s = vec![0.0 as Real; ne * ne];
            let mut tab_f = vec![0.0 as Real; ne * ne];
            let mut par = vec![(0.0 as Real, 0.0 as Real, 0.0 as Real, 0.0 as Real); ne]; // (weight, its square root, fmax, rmax)
            let s_ref = &s;
            let fill = |tab_s: &mut [Real], tab_f: &mut [Real], par: &mut [(Real, Real, Real, Real)], t: usize, n: usize, nk: usize| {
                let mut wk = 1.0;
                if pol == 0 {
                    let w = 1.0 / n as Real;
                    wk = w;
                    if known_pol {
                        // (the sum of the weights of the points that do not take it as known, as it is summed
                        //  point by point)
                        let mut sl = 0.0;
                        for _ in 0..n - nk {
                            sl += w;
                        }
                        wk = if !(sl > 0.0) { 0.0 } else { w / sl };
                    }
                }
                let (sw, rvv) = (wk.sqrt(), s_ref[(t, t)]);
                let (mut fmax, mut rmax) = (0.0 as Real, 0.0 as Real);
                for c in t..=k {
                    let v = s_ref[(t, c)];
                    if c < ne {
                        tab_s[t * ne + c] = sw * v;
                        tab_f[t * ne + c] = -(v / rvv);
                    }
                    if c > t && c < k {
                        fmax = fmax.max((v / rvv).abs());
                        rmax = rmax.max((sw * v).abs());
                    }
                }
                par[t] = (wk, sw, fmax, rmax);
            };
            let (rrows_ref, rsmax_ref) = (&rrows, &rsmax);
            fn job_of<'a>(tab_s: &'a [Real], tab_f: &'a [Real], par: &[(Real, Real, Real, Real)], t: usize, base: &StepJob<'a>) -> StepJob<'a> {
                let ne = base.ne;
                StepJob { t, wk: par[t].0, sw: par[t].1, fmax: par[t].2, rmax: par[t].3, srow: &tab_s[t * ne..(t + 1) * ne], frow: &tab_f[t * ne..(t + 1) * ne], ..*base }
            }
            let base_job = StepJob { t: ne, ne, ld, nco, pol, wk: 0.0, sw: 0.0, rvv: 0.0, srow: &[], frow: &[], fmax: 0.0, rmax: 0.0, rrows: rrows_ref, rsmax: rsmax_ref, is_e: is_e_ref };
            init_store(&mut chunks, ecols, ld);
            // ---- All the scalars in one pass over the points, each point through all of them while it is in the
            // cache: the weights need the number of points coupled to each scalar, which is taken from the rows as
            // they are (a point's rows hold the scalar or they do not, and the reflections of the scalars before
            // seldom change that); every point checks it on the way, with the test of the sequential elimination.
            // If one finds otherwise the pass is void, and the scalars are taken one by one, counting as they go.
            let mut done = false;
            if ne <= 64 && !self.w.cfg.elim_steps {
                for t in 0..ne {
                    let (mut n, mut nk) = (0, 0);
                    for (pts, _, _, _) in chunks.iter() {
                        for p in pts.iter() {
                            if p.alone >> t & 1 == 1 {
                                n += 1;
                                nk += p.known as usize;
                            }
                        }
                    }
                    nt[t] = n;
                    fill(&mut tab_s, &mut tab_f, &mut par, t, n, nk);
                }
                let jobs: Vec<StepJob> = (0..ne).map(|t| StepJob { rvv: s_ref[(t, t)], ..job_of(&tab_s, &tab_f, &par, t, &base_job) }).collect();
                let (jobs, bad) = (&jobs, std::sync::atomic::AtomicBool::new(false));
                chunks.par_iter_mut().for_each_init(StepWs::default, |ws, (pts, wr, st, src)| {
                    for (pi, p) in pts.iter_mut().enumerate() {
                        if bad.load(std::sync::atomic::Ordering::Relaxed) {
                            return;
                        }
                        let nc = 2 * ne + ld + p.m;
                        let rows = &mut wr[p.off..p.off + p.m * nc];
                        for t in p.t1..ne {
                            if p.cpl != (p.alone >> t & 1 == 1) {
                                bad.store(true, std::sync::atomic::Ordering::Relaxed);
                                return;
                            }
                            jobs[t].point(ws, rows, p, &mut st[pi * ne..(pi + 1) * ne], &*src[pi]);
                        }
                    }
                });
                done = !bad.load(std::sync::atomic::Ordering::Relaxed);
                crate::prof::count("elim: one pass void", if done { 0.0 } else { 1.0 });
                if !done {
                    init_store(&mut chunks, ecols, ld);
                }
            }
            // ---- scalar by scalar: the number of coupled points gives the weight, then every coupled point takes its
            // copy of the dense row and says whether it is coupled to the next scalar
            if !done {
                for t in 0..ne {
                    let (mut n, mut nk) = (0, 0);
                    for (pts, _, _, _) in chunks.iter() {
                        for p in pts.iter() {
                            if p.t1 <= t && p.cpl {
                                n += 1;
                                nk += p.known as usize;
                            }
                        }
                    }
                    nt[t] = n;
                    fill(&mut tab_s, &mut tab_f, &mut par, t, n, nk);
                    let job = StepJob { rvv: s_ref[(t, t)], ..job_of(&tab_s, &tab_f, &par, t, &base_job) };
                    chunks.par_iter_mut().for_each_init(StepWs::default, |ws, (pts, wr, st, src)| {
                        for (pi, p) in pts.iter_mut().enumerate() {
                            if p.t1 <= t {
                                let nc = 2 * ne + ld + p.m;
                                job.point(ws, &mut wr[p.off..p.off + p.m * nc], p, &mut st[pi * ne..(pi + 1) * ne], &*src[pi]);
                            }
                        }
                    });
                }
            }
            drop(_ts);
            let _tf = Tic::new("b:elim:final");
            // ---- the new rows of every point, T (its rows) + S (the dense rows), where the old ones were
            let job = &base_job;
            chunks.par_iter_mut().for_each_init(StepWs::default, |ws, (pts, wr, _, dst)| {
                for (p, dst) in pts.iter().zip(dst.iter_mut()) {
                    let m = p.m;
                    let nc = 2 * ne + ld + m;
                    job.combine(ws, &wr[p.off..p.off + m * nc], p, &**dst);
                    let mut ad: Vec<Real> = std::mem::replace(&mut dst.a, M::zeros(0, 0)).data.into();
                    ad.truncate(m * nco);
                    for i in 0..m {
                        let row = &ws.out[i * (nco + 1)..(i + 1) * (nco + 1)];
                        for c in 0..nco {
                            ad[c * m + i] = row[c];
                        }
                        dst.d[i] = row[nco];
                    }
                    dst.a = M::from_vec(m, nco, ad);
                }
            });
        }
        drop(cp);
        let _tr = Tic::new("b:elim:rest");
        rest.par_iter_mut().with_min_len(64).for_each(|p| remove_col_set(&mut p.a, ld, is_e_ref));
        drop(rest);
        drop(_tr);
        self.scratch.elim_rows = wr;
        self.elim_finish(&s, ecols, kind, &stat, &nt);
        #[cfg(feature = "cuda")]
        if self.ds_act() {
            if dev_void {
                crate::prof::count("res: chk elim void on the device only", 1.0);
            }
            self.ds_check("res: chk elim");
        }
        true
    }
    /// The end of `elim_scalars_block`: the statistics (per coupled point and scalar: retained fraction, coupling;
    /// the number of points coupled to each scalar) and the dense block that is left.
    pub(crate) fn elim_finish(&mut self, s: &M, ecols: &[usize], kind: usize, stat: &[(Real, Real)], nt: &[usize]) {
        let (ne, k) = (ecols.len(), self.w.k);
        // ---- the statistics, in the order of the sequential elimination
        let st = &mut self.st;
        let np = stat.len() / ne;
        for t in 0..ne {
            let mut stt = 0.0;
            for pi in 0..np {
                let (ret, coup) = stat[pi * ne + t];
                if ret >= 0.0 {
                    st.ret_sum[kind] += f64::from(ret);
                    st.coup_sum[kind] += f64::from(coup);
                    st.ret_w[kind] += f64::from(ret * coup);
                }
            }
            for pi in 0..np {
                if stat[pi * ne + t].0 >= 0.0 {
                    stt += stat[pi * ne + t].1;
                }
            }
            st.share_sum[kind] += f64::from(stt / (1.0 + stt)); // share of the points in the information on this scalar
            st.ret_n[kind] += nt[t] as i64;
            st.pass_n[kind] += 1;
            crate::prof::count("elim: coupled points", nt[t] as Real);
        }
        // ---- the dense block that is left
        self.rx = blk(&s, ne, ne, k - ne, k - ne);
        self.dx = V::from_fn(k - ne, |i, _| s[(ne + i, k)]);
        for t in 0..ne {
            let cur = ecols[t] - ecols[..t].iter().filter(|&&e| e < ecols[t]).count();
            self.w.shift_cols(cur);
        }
    }
    /// One dense scalar eliminated, the points one pass (the reference for `elim_scalars`; POL 3, 4).
    pub fn elim_scalar_seq(&mut self, j: usize, kind: usize) {
        let _t = Tic::new("b:elim");
        let (k, ld, pol) = (self.w.k, self.w.ld, self.w.cfg.pol);
        let mut s = M::zeros(k, k + 1);
        set_blk_from(&mut s, 0, 0, &self.rx, 0, j, k, 1);
        set_blk_from(&mut s, 0, 1, &self.rx, 0, 0, k, j);
        set_blk_from(&mut s, 0, 1 + j, &self.rx, 0, j + 1, k, k - 1 - j);
        s.view_mut((0, k), (k, 1)).copy_from(&self.dx);
        {
            let _t = Tic::new("b:elim:dense");
            tri_qr_in_place(&mut s); // K x (K+1)
        }
        let r = s;
        let sc = amax(&r);
        let has = r[(0, 0)].abs() > crate::prec!(1e-13, 1e-6) * sc;
        let mut rowv = vec![0.0; k + 1];
        if has {
            for (c, x) in rowv.iter_mut().enumerate() {
                *x = r[(0, c)];
            }
        }
        let rvv = rowv[0];
        let known_pol = self.ph.known_pol;
        let mut cp: Vec<&mut Pt> = Vec::new();
        let mut cpk: Vec<bool> = Vec::new(); // (front end) kept to be found again
        for (id, p) in self.pt.iter_mut() {
            if p.a.nrows() == 0 {
                continue;
            }
            if amax_slice(col_slice(&p.a, ld + j)) > crate::prec!(1e-13, 1e-10) * amax(&p.a) {
                cpk.push(known_pol && self.ph.is_dorm(*id));
                cp.push(p);
            } else {
                remove_col(&mut p.a, ld + j);
            }
        }
        let n = cp.len();
        crate::prof::count("elim: coupled points", n as Real);
        let mut w = vec![1.0; n];
        if pol == 0 {
            for x in w.iter_mut() {
                *x = 1.0 / n as Real;
            }
        } else if pol == 3 || pol == 4 {
            // 4: in proportion to the squared coupling, which loses the least information
            let mut sum = 0.0;
            for i in 0..n {
                let c2 = sq_norm(col_slice(&cp[i].a, ld + j));
                w[i] = if pol == 4 { c2 } else { c2.sqrt() };
                sum += w[i];
            }
            for x in w.iter_mut() {
                *x /= sum;
            }
        }
        if known_pol && (pol == 0 || pol == 3 || pol == 4) {
            let mut sl = 0.0;
            for i in 0..n {
                sl += if cpk[i] { 0.0 } else { w[i] };
            }
            for i in 0..n {
                w[i] = if cpk[i] || !(sl > 0.0) { 0.0 } else { w[i] / sl };
            }
        }
        let rowv = &rowv;
        let rc: Vec<(Real, Real)> = cp
            .par_iter_mut()
            .zip(w.par_iter())
            .zip(cpk.par_iter())
            .with_min_len(8)
            .map(|((p, &wk), &known)| {
                let p: &mut Pt = p;
                let m = p.a.nrows();
                let c = col(&p.a, ld + j);
                let (mut ret, mut coup) = (0.0, 0.0);
                if has {
                    coup = c.norm_squared() / (rvv * rvv);
                    ret = if pol == 2 || known { 1.0 } else { wk / (wk + coup) };
                }
                if (pol == 2 || known) && has {
                    remove_col(&mut p.a, ld + j);
                    let pr = p.a.nrows();
                    let ad = p.a.as_mut_slice();
                    for cc in 0..k - 1 {
                        let f = rowv[1 + cc] / rvv;
                        axpy(&mut ad[(ld + cc) * pr..(ld + cc + 1) * pr], -f, c.as_slice());
                    }
                    let f = rowv[k] / rvv;
                    axpy(p.d.as_mut_slice(), -f, c.as_slice());
                    return (ret, coup);
                }
                let sw = wk.sqrt();
                // columns [v | point (LD) | dense without v (K-1) | rhs]
                let mut l = M::zeros(m + 1, k + ld + 1);
                l.view_mut((0, 0), (m, 1)).copy_from(&c);
                set_blk_from(&mut l, 0, 1, &p.a, 0, 0, m, ld);
                set_blk_from(&mut l, 0, 1 + ld, &p.a, 0, ld, m, j);
                set_blk_from(&mut l, 0, 1 + ld + j, &p.a, 0, ld + j + 1, m, k - 1 - j);
                l.view_mut((0, k + ld), (m, 1)).copy_from(&p.d);
                l[(m, 0)] = sw * rvv;
                for cc in 0..k - 1 {
                    l[(m, 1 + ld + cc)] = sw * rowv[1 + cc];
                }
                l[(m, k + ld)] = sw * rowv[k];
                partial_qr(&mut l, 1, 0.0);
                p.a = blk(&l, 1, 1, m, k - 1 + ld);
                p.d = V::from_fn(m, |i, _| l[(1 + i, k + ld)]);
                (ret, coup)
            })
            .collect();
        let st = &mut self.st;
        for &(ret, coup) in &rc {
            st.ret_sum[kind] += f64::from(ret);
            st.coup_sum[kind] += f64::from(coup);
            st.ret_w[kind] += f64::from(ret * coup);
        }
        {
            let mut stt = 0.0;
            for &(_, coup) in &rc {
                stt += coup;
            }
            st.share_sum[kind] += f64::from(stt / (1.0 + stt)); // share of the points in the information on this scalar
        }
        st.ret_n[kind] += n as i64;
        st.pass_n[kind] += 1;
        if has {
            self.rx = blk(&r, 1, 1, k - 1, k - 1);
            self.dx = V::from_fn(k - 1, |i, _| r[(1 + i, k)]);
        } else {
            // nothing in the dense block says anything about v: its column goes, the rows stay
            let r2 = tri_qr(&blk(&r, 0, 1, k, k));
            self.rx = blk(&r2, 0, 0, k - 1, k - 1);
            self.dx = V::from_fn(k - 1, |i, _| r2[(i, k - 1)]);
        }
        self.w.shift_cols(j);
    }
    /// n dense columns from j eliminated at once, all taken as known given the rest of the dense block (POL=2). The same
    /// as n passes of elim_scalar (the conditional mean given the rest is the same whichever way it is reached), with one
    /// triangularization and one pass over the points.
    pub fn elim_block_known(&mut self, j: usize, n: usize, kind: usize) {
        if crate::inglog8::on() {
            self.ing8_elim(&(j..j + n).collect::<Vec<usize>>(), kind, 1);
        }
        let was = self.ds_host_begin();
        self.elim_block_known_host(j, n, kind);
        self.ds_host_end(was);
        #[cfg(feature = "cuda")]
        if self.ds_act() && !self.ds_on() {
            self.ds_check("res: chk resync after elim_block_known");
        }
    }
    fn elim_block_known_host(&mut self, j: usize, n: usize, kind: usize) {
        let _t = Tic::new("b:elimblock");
        let (k, ld) = (self.w.k, self.w.ld);
        let mut s = M::zeros(k, k + 1);
        set_blk_from(&mut s, 0, 0, &self.rx, 0, j, k, n);
        set_blk_from(&mut s, 0, n, &self.rx, 0, 0, k, j);
        set_blk_from(&mut s, 0, n + j, &self.rx, 0, j + n, k, k - n - j);
        s.view_mut((0, k), (k, 1)).copy_from(&self.dx);
        tri_qr_in_place(&mut s);
        let r = s;
        let sc = amax(&r);
        let mut full = true;
        for a in 0..n {
            full = full && r[(a, a)].abs() > crate::prec!(1e-11, 1e-5) * sc;
        }
        if !full {
            // some of them are not determined by the dense block: one by one, with the care that takes
            for _ in 0..n {
                self.elim_scalar(j, kind);
            }
            return;
        }
        // v = f0 - F x_r
        let r11 = blk(&r, 0, 0, n, n);
        let f = upper_solve(&r11, &blk(&r, 0, n, n, k - n));
        let f0 = upper_solve(&r11, &blk(&r, 0, k, n, 1));
        let mut ps: Vec<&mut Pt> = self.pt.values_mut().filter(|p| p.a.nrows() > 0).collect();
        let np = ps.len();
        ps.par_iter_mut().with_min_len(16).for_each(|p| {
            let p: &mut Pt = p;
            let c = cols(&p.a, ld + j, n);
            remove_cols(&mut p.a, ld + j, n);
            if amax(&c) > 0.0 {
                let cf = &c * &f;
                sub_blk(&mut p.a, 0, ld, &cf);
                p.d -= &c * &f0;
            }
        });
        let st = &mut self.st;
        st.ret_n[kind] += (np * n) as i64;
        st.ret_sum[kind] += f64::from((np * n) as Real);
        st.pass_n[kind] += n as i64;
        self.rx = blk(&r, n, n, k - n, k - n);
        self.dx = V::from_fn(k - n, |i, _| r[(n + i, k)]);
        for _ in 0..n {
            self.w.shift_cols(j);
        }
    }
}

/// The first of the scalars `ecols` that the rows `a` of a point not yet touched by the elimination are coupled to
/// (`ecols.len()`: none), by the test of the sequential elimination: the largest entry of the scalar's column
/// against that of the rows as they are at that moment, the columns of the scalars before it removed. Also the
/// largest entry of the rows on the columns that stay, and (bit t) the outcome of that test for every scalar t.
fn first_coupled(a: &M, ld: usize, ecols: &[usize], is_e: &[bool]) -> (usize, Real, u64) {
    let m = a.nrows();
    let d = a.as_slice();
    let ne = ecols.len();
    // (the columns that stay, in runs of consecutive columns)
    let mut rest = amax_slice(&d[..ld * m]);
    let (k, mut c) = (is_e.len(), 0);
    while c < k {
        if is_e[c] {
            c += 1;
            continue;
        }
        let c1 = (c..k).find(|&x| is_e[x]).unwrap_or(k);
        rest = rest.max(amax_slice(&d[(ld + c) * m..(ld + c1) * m]));
        c = c1;
    }
    let (mut live, mut first, mut alone) = (rest, ne, 0u64);
    for t in (0..ne).rev() {
        let ce = amax_slice(&d[(ld + ecols[t]) * m..(ld + ecols[t] + 1) * m]);
        live = live.max(ce);
        if ce > crate::prec!(1e-13, 1e-10) * live {
            first = t;
            if t < 64 {
                alone |= 1 << t;
            }
        }
    }
    (first, rest, alone)
}

/// the dense columns flagged in `gone` removed from the rows of a point
pub(crate) fn remove_col_set(a: &mut M, ld: usize, gone: &[bool]) {
    let m = a.nrows();
    let mut d: Vec<Real> = std::mem::replace(a, M::zeros(0, 0)).data.into();
    let mut w = ld * m;
    for (c, &g) in gone.iter().enumerate() {
        if !g {
            if w != (ld + c) * m {
                d.copy_within((ld + c) * m..(ld + c + 1) * m, w);
            }
            w += m;
        }
    }
    d.truncate(w);
    *a = M::from_vec(m, w / m.max(1), d);
}

/// A point in the small store of `elim_scalars`: m rows on the columns [eliminated (ne) | point (LD) | T (m) | S (ne)].
/// The first two parts are the entries of its rows on those columns, carried through the reflections; T and S say
/// what its rows are on all the other columns: T (its rows before the elimination) + S (the dense rows of the
/// eliminated scalars).
struct WPt {
    /// its rows in the store; the row that is first in the order of the rows
    off: usize,
    m: usize,
    base: usize,
    /// an upper bound of the largest entry of its rows (on the columns alive, rhs excluded)
    ub: Real,
    /// the largest entry of its rows, before the elimination, on the columns that stay
    a0: Real,
    /// coupled to the scalar whose turn it is
    cpl: bool,
    /// the first scalar it is coupled to
    t1: usize,
    /// (front end) kept to be found again: takes a scalar as known
    known: bool,
    /// bit t: its rows as they are before the elimination hold scalar t (the test of the sequential elimination on
    /// those rows, the columns of the scalars before t removed)
    alone: u64,
}
/// One scalar of `elim_scalars`: what the pass over the points reads.
#[derive(Clone, Copy)]
struct StepJob<'a> {
    t: usize,
    ne: usize,
    ld: usize,
    /// columns of a point's rows after the elimination (LD + the dense columns that stay)
    nco: usize,
    pol: i32,
    /// the weight of a point's copy of the dense row, its square root; the entry of the scalar in that row
    wk: Real,
    sw: Real,
    rvv: Real,
    /// on the eliminated columns: the dense row times the square root of the weight; minus the dense row divided by
    /// the entry of the scalar. The largest entries of the two on all the columns alive (rhs excluded).
    srow: &'a [Real],
    frow: &'a [Real],
    fmax: Real,
    rmax: Real,
    /// the dense rows of all the eliminated scalars on the columns that stay [point: zero | other dense | rhs], row
    /// by row; their largest entries (rhs excluded)
    rrows: &'a [Real],
    rsmax: &'a [Real],
    is_e: &'a [bool],
}
/// scratch of one thread
#[derive(Default)]
struct StepWs {
    v: Vec<Real>,
    w: Vec<Real>,
    acc: Vec<Real>,
    app: Vec<Real>,
    src: Vec<Real>,
    out: Vec<Real>,
}
impl StepJob<'_> {
    /// One point at scalar t: if it is coupled to it, it takes it out of its rows (`st`: retained fraction and
    /// coupling); then it says whether it is coupled to scalar t + 1: the test of the sequential elimination, the
    /// largest entry of the scalar's column (which the store holds) against the largest entry of the rows as they
    /// are then. That one is not held; an upper bound decides "coupled", a lower bound (the columns the store holds)
    /// "not coupled", and between the two the rows are formed (`combine`).
    fn point(&self, ws: &mut StepWs, rows: &mut [Real], p: &mut WPt, st: &mut [(Real, Real)], pt: &Pt) {
        let (t, ne, ld, m) = (self.t, self.ne, self.ld, p.m);
        let nc = 2 * ne + ld + m;
        if p.cpl {
            st[t] = self.apply(ws, rows, p);
        }
        if t + 1 >= ne {
            return;
        }
        let t2 = t + 1;
        let (mut ca, mut e_live, mut lb, mut ubt) = (0.0 as Real, 0.0 as Real, 0.0 as Real, 0.0 as Real);
        for i in 0..m {
            ca = ca.max(rows[i * nc + t2].abs());
        }
        p.cpl = ca > crate::prec!(1e-13, 1e-10) * p.ub;
        if p.cpl {
            return;
        }
        for i in 0..m {
            let row = &rows[i * nc..(i + 1) * nc];
            e_live = e_live.max(amax_slice(&row[t2..ne]));
            lb = lb.max(amax_slice(&row[ne..ne + ld]));
            // |row| <= |T| (largest entry of its rows before) + |S| (largest entries of the dense rows)
            let mut b = 0.0;
            for j in 0..m {
                b += row[ne + ld + j].abs() * p.a0;
            }
            for s in 0..=t {
                b += row[ne + ld + m + s].abs() * self.rsmax[s];
            }
            ubt = ubt.max(b);
        }
        let ubt = e_live.max(ubt * (1.0 + crate::prec!(1e-9, 1e-5)));
        let lb = lb.max(e_live);
        p.ub = ubt;
        if ca > crate::prec!(1e-13, 1e-10) * ubt {
            p.cpl = true;
        } else if ca > crate::prec!(1e-13, 1e-10) * lb {
            // (the bounds do not decide: the test itself)
            self.combine(ws, rows, p, pt);
            let mut ex = e_live;
            for i in 0..m {
                ex = ex.max(amax_slice(&ws.out[i * (self.nco + 1)..i * (self.nco + 1) + self.nco]));
            }
            p.ub = ex;
            p.cpl = ca > crate::prec!(1e-13, 1e-10) * ex;
        }
    }
    /// The rows of a point coupled to scalar t (in the small store): (retained fraction, coupling). On the columns
    /// the store holds the arithmetic is that of `elim_scalar_seq`, operation by operation; the row a reflection
    /// drops (the first) is replaced in place by the one it adds (the last), `base` being the first row in the order
    /// of the rows. The copy of the dense row is, on the columns of the store, its entries on the eliminated
    /// columns and a one (times the square root of the weight) in its column of S.
    fn apply(&self, ws: &mut StepWs, rows: &mut [Real], p: &mut WPt) -> (Real, Real) {
        let (t, ne, ld, m) = (self.t, self.ne, self.ld, p.m);
        let nc = 2 * ne + ld + m;
        let st_col = ne + ld + m + t;
        let StepWs { v, w, acc, app, .. } = ws;
        // where the rows are, in their order
        assert!(m <= 16);
        let mut ph = [0usize; 16];
        for (i, x) in ph.iter_mut().enumerate().take(m) {
            *x = ((p.base + i) % m) * nc;
        }
        v.clear();
        for i in 0..m {
            v.push(rows[ph[i] + t]);
        }
        let ca = amax_slice(v);
        let mut c2 = 0.0;
        for x in v.iter() {
            c2 += x * x;
        }
        let coup = c2 / (self.rvv * self.rvv);
        if self.pol == 2 || p.known {
            // the scalar taken as known given the rest of the dense block
            let f = &self.frow[t + 1..ne];
            for i in 0..m {
                axpy(&mut rows[ph[i] + t + 1..ph[i] + ne], v[i], f);
                rows[ph[i] + st_col] += -(v[i] / self.rvv);
            }
            p.ub = (p.ub + self.fmax * ca) * (1.0 + crate::prec!(1e-9, 1e-5));
            return (1.0, coup);
        }
        // The copy of the dense row on the columns of the store: its entries on the eliminated columns, zero on the
        // point's columns and on T, and its own column of S. The columns of S of the scalars to come are zero in
        // every row and stay so: the reflection works on the columns t+1 .. its column of S.
        // (`app` is zero outside the eliminated columns, where this writes, and the column of S, set back below)
        if app.len() < nc {
            app.resize(nc, 0.0);
        }
        app[t..ne].copy_from_slice(&self.srow[t..ne]);
        app[st_col] = self.sw;
        let sr: &[Real] = app;
        // the reflection of `partial_qr` on the column [c; sqrt(w) r_vv] of the stack [rows of the point; copy]
        v.push(sr[t]);
        let nrm = sq_norm(v).sqrt();
        let mut kk = 0.0;
        if nrm > 0.0 {
            let alpha = if v[0] > 0.0 { -nrm } else { nrm };
            v[0] -= alpha;
            let vn2 = sq_norm(v);
            if vn2 > 0.0 {
                kk = 2.0 / vn2;
            }
        }
        let (c0, c1, l) = (t + 1, st_col + 1, m + 1);
        let wd = c1 - c0;
        w.clear();
        w.resize(wd, 0.0);
        {
            // w = kk (v . x) for every column x of the stack, summed in the order of `mat::dot`
            let rows_ref: &[Real] = rows;
            let row = |i: usize| -> &[Real] {
                if i < m {
                    &rows_ref[ph[i] + c0..ph[i] + c1]
                } else {
                    &sr[c0..c1]
                }
            };
            if l == 4 {
                let (x0, x1, x2, x3) = (row(0), row(1), row(2), row(3));
                let (v0, v1, v2, v3) = (v[0], v[1], v[2], v[3]);
                for c in 0..wd {
                    w[c] = kk * ((v0 * x0[c] + v1 * x1[c]) + (v2 * x2[c] + v3 * x3[c]));
                }
            } else {
                let nch = l / 4;
                if nch > 0 {
                    acc.clear();
                    acc.resize(4 * wd, 0.0);
                    for ch in 0..nch {
                        for q in 0..4 {
                            let (vi, x) = (v[4 * ch + q], row(4 * ch + q));
                            let aq = &mut acc[q * wd..(q + 1) * wd];
                            for c in 0..wd {
                                aq[c] += vi * x[c];
                            }
                        }
                    }
                    for c in 0..wd {
                        w[c] = (acc[c] + acc[wd + c]) + (acc[2 * wd + c] + acc[3 * wd + c]);
                    }
                }
                for i in 4 * nch..l {
                    let (vi, x) = (v[i], row(i));
                    for c in 0..wd {
                        w[c] += vi * x[c];
                    }
                }
                for x in w.iter_mut() {
                    *x *= kk;
                }
            }
        }
        // rows 1.. of the stack stay (x - w v_i); the first is dropped, the copy takes its place
        for i in 1..m {
            let vi = v[i];
            let r = &mut rows[ph[i] + c0..ph[i] + c1];
            for c in 0..wd {
                r[c] += -w[c] * vi;
            }
        }
        let vm = v[m];
        let r = &mut rows[ph[0] + c0..ph[0] + c1];
        for c in 0..wd {
            r[c] = sr[c0 + c] + -w[c] * vm;
        }
        app[st_col] = 0.0;
        p.base = (p.base + 1) % m;
        p.ub = (m as Real * p.ub * p.ub + self.rmax * self.rmax).sqrt() * (1.0 + crate::prec!(1e-9, 1e-5));
        (self.wk / (self.wk + coup), coup)
    }
    /// The rows of a point as they are now, on the columns that stay [point (LD) | dense | rhs]: T (its rows before
    /// the elimination, read from `pt`) + S (the dense rows), row by row in the order of the rows, into `ws.out`.
    fn combine(&self, ws: &mut StepWs, rows: &[Real], p: &WPt, pt: &Pt) {
        let (ne, ld, m) = (self.ne, self.ld, p.m);
        let (nc, w1) = (2 * ne + ld + m, self.nco + 1);
        let StepWs { src, out, .. } = ws;
        let a = pt.a.as_slice();
        src.clear();
        src.resize(m * w1, 0.0);
        for j in 0..m {
            let row = &mut src[j * w1..(j + 1) * w1];
            for c in 0..ld {
                row[c] = a[c * m + j];
            }
            let mut x = ld;
            for (c, &e) in self.is_e.iter().enumerate() {
                if !e {
                    row[x] = a[(ld + c) * m + j];
                    x += 1;
                }
            }
            row[self.nco] = pt.d[j];
        }
        out.clear();
        out.resize(m * w1, 0.0);
        for i in 0..m {
            let pr = &rows[((p.base + i) % m) * nc..((p.base + i) % m + 1) * nc];
            let o = &mut out[i * w1..(i + 1) * w1];
            for j in 0..m {
                let c = pr[ne + ld + j];
                if c != 0.0 {
                    axpy(o, c, &src[j * w1..(j + 1) * w1]);
                }
            }
            for s in 0..ne {
                let c = pr[ne + ld + m + s];
                if c != 0.0 {
                    axpy(o, c, &self.rrows[s * w1..(s + 1) * w1]);
                }
            }
        }
    }
}

/// The small store at the start: the rows of every coupled point on the eliminated columns and on its own, T =
/// identity, S = 0; nothing in the statistics.
#[allow(clippy::type_complexity)]
fn init_store(chunks: &mut [(&mut [WPt], &mut [Real], &mut [(Real, Real)], &mut [&mut Pt])], ecols: &[usize], ld: usize) {
    let ne = ecols.len();
    chunks.par_iter_mut().for_each(|(pts, wr, st, src)| {
        wr.fill(0.0);
        st.fill((-1.0, 0.0));
        for (p, src) in pts.iter_mut().zip(src.iter()) {
            let src: &Pt = src;
            let (m, a) = (p.m, src.a.as_slice());
            let nc = 2 * ne + ld + m;
            let rows = &mut wr[p.off..p.off + m * nc];
            let mut ub = p.a0;
            for i in 0..m {
                let row = &mut rows[i * nc..(i + 1) * nc];
                for (t, &e) in ecols.iter().enumerate() {
                    row[t] = a[(ld + e) * m + i];
                }
                for c in 0..ld {
                    row[ne + c] = a[c * m + i];
                }
                row[ne + ld + i] = 1.0;
                ub = ub.max(amax_slice(&row[p.t1..ne]));
            }
            p.ub = ub;
            p.base = 0;
            p.cpl = true;
        }
    });
}
