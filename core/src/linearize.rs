//! Cost and normal equations of the bundle adjustment over the raw frames, the block frames, the calibration and the
//! points.
//!
//! A point involves, through its raw observations, only the calibration and the poses of the frames that see it (its
//! "local" columns, some tens); through its prior rows it involves all the dense columns, but only as combinations
//! of those (at most LD) rows. So the point is eliminated on a small matrix whose columns are
//! [point (3) | one marker per prior row (m) | local columns | residual]; what is left, [Y | Bl | e], stands for the
//! rows Y C + Bl of the full problem (C: the dense part of the prior rows), and their normal equations are added
//! piece by piece. The work is in three steps, kept apart on purpose:
//!   `layout`   once per solve: which columns each active point involves, where its results go, and the dense part of
//!              all the prior rows as one matrix CT (K x M, a column per prior row). Nothing here changes between the
//!              iterations of a solve. The points of the solve are put in the order of their "class" (the set of
//!              their local columns: which frames see them), so that points of the same class follow each other.
//!   `reduce`   one point (in parallel over fixed chunks of points, no allocation): its rows and raw observations
//!              reduced to the small system. The local block and gradient are added, term by term, to a small
//!              accumulator of the class (it stays in the first-level cache; it goes to the chunk's own accumulator
//!              when the class changes); the pieces that involve the prior rows are written as columns of three tall
//!              matrices:
//!                XCt (NLC x M)  cross terms prior rows x local columns
//!                W   (K x M)    CT times the block the elimination leaves on the markers of the point
//!                gy  (M)        gradient on the markers
//!   products   H[dense, local] = CT XCt', H[dense, dense] += lower(W CT'), g[dense] += CT gy: three matrix
//!              products for all the points together, the lower triangle only (the solver reads nothing else).
//! The local columns of all the points live in a compact index space (NLC columns: the calibration and the pose of
//! every frame of the window, in the order of the full columns), so that a chunk accumulates into NLC x NLC.
//! Results do not depend on the number of threads: the chunks are fixed and summed in order, and every product is one
//! call (or a fixed split) of a single-threaded kernel.
use crate::Real;
use crate::brk::Brk;
use crate::kern::{gemm_nt, gemv_add, gemv_t, lower_rows_nt};
use crate::mat::*;
use crate::obs4::{model4, set_m4, set_v4, In4, Out4, Pt4, F4, V4, Z4};
use crate::points::*;
use crate::prof::Tic;
use crate::qr::Ldlt3;
use rayon::prelude::*;
use std::collections::BTreeMap;

/// points per chunk of the parallel loops (fixed: the sums over chunks are made in order)
const PC: usize = 64;

/// a group of consecutive local columns of a point
#[derive(Clone, Copy, Debug, Default)]
pub struct Grp {
    /// first column in the point's own order, in the compact space of the local columns, in the full system
    pub lo: usize,
    pub co: usize,
    pub fo: usize,
    pub n: usize,
}

/// What a solve keeps about its active points, in the order of the solve (`Brk::solve_pts`); set by `Brk::layout`.
#[derive(Default)]
pub struct Layout {
    pub k: usize,
    pub n: usize,
    pub np: usize,
    /// the order of the solve: for each of its points, the index in the active set (which is ordered by identifier);
    /// the class of each point (points with the same groups of local columns), non-decreasing
    pub perm: Vec<usize>,
    pub cls: Vec<usize>,
    /// compact local columns: their full columns (increasing)
    pub nlc: usize,
    pub lmap: Vec<usize>,
    /// per point: prior rows, first prior row (np + 1), local columns, offset of its U (np + 1)
    pub m: Vec<usize>,
    pub zo: Vec<usize>,
    pub nl: Vec<usize>,
    pub uo: Vec<usize>,
    /// per point: its groups of local columns (np + 1 offsets into `grp`), ordered by column
    pub go: Vec<usize>,
    pub grp: Vec<Grp>,
    /// per point: offset of its observations in `rfo` (np + 1); per observation: the local column of the observer's pose
    pub ro: Vec<usize>,
    pub rfo: Vec<usize>,
    /// per point: local column of the host's pose, of the host's velocity and accelerometer bias (lifted); -1: none
    pub ho: Vec<i64>,
    pub hv: Vec<i64>,
    /// the dense part of the prior rows of all the active points, KC x M (a column per row), on the KC dense columns
    /// that some prior row holds (`rmap`, increasing; the other dense columns are zero rows of every product with CT)
    pub kc: usize,
    pub rmap: Vec<usize>,
    pub ct: Vec<Real>,
    /// largest m + local columns of a point
    pub nq_max: usize,
}

/// What a linearization leaves for the step of the points, and the buffers of its products (kept between calls).
#[derive(Default)]
pub struct LinBuf {
    /// per point: U (m + local columns) x 3, what gives the point from the frames: dp = -Minv (bp + U' dq)
    pub u: Vec<Real>,
    xct: Vec<Real>,
    w: Vec<Real>,
    gy: Vec<Real>,
    hl: Vec<Real>,
    gl: Vec<Real>,
    x: Vec<Real>,
    cf: CamFrames,
    /// the dense deviation (or step) on the dense columns of CT
    pub dlc: Vec<Real>,
    /// the cost at the estimates of the last linearization (what `cost` returns there)
    /// (in double whatever `Real` is: the step is accepted on a difference of two such sums)
    pub cost: f64,
    /// C (current value - linearization point of the dense variables), per prior row
    pub cdl: Vec<Real>,
    /// (GPU solve, mixed precision: GPUMIX) the normal equations of the last linearization in double (n x n
    /// column-major, the gradient), taken by `optimize` for the step
    pub h64: Option<(Vec<f64>, Vec<f64>)>,
}

/// the layout and the buffers of the solve
#[derive(Default)]
pub struct Solve {
    pub lay: Layout,
    pub buf: LinBuf,
    /// (GPU=1) the device side of the solve (gsolve.rs)
    #[cfg(feature = "cuda")]
    pub g: Option<Box<crate::gsolve::GSolve>>,
}

/// scratch of one thread of `reduce`
#[derive(Default)]
struct Arena {
    /// the block of the small system on the markers: (m + local columns) x m, lower part
    hm: Vec<Real>,
    gm: Vec<Real>,
    /// U Minv
    um: Vec<Real>,
    /// the local block (nl x nl, lower triangle) and gradient of the class of points being reduced
    ch: Vec<Real>,
    cg: Vec<Real>,
}

/// the part of the buffers a chunk of points writes
struct Chunk<'a, 'b> {
    /// index of its first point
    a0: usize,
    pts: &'a mut [&'b mut Pt],
    u: &'a mut [Real],
    xct: &'a mut [Real],
    w: &'a mut [Real],
    gy: &'a mut [Real],
    hl: &'a mut [Real],
    gl: &'a mut [Real],
}

impl Brk {
    /// The layout of the solve: call after `build_refs`, before `cost` and `linearize`.
    pub fn layout(&mut self) {
        // (GPURES=1: the prior rows are on the device; CT is gathered there, on all the dense columns)
        let store_on = self.ds_on();
        let w = &self.w;
        let lay = &mut self.sv.lay;
        // (the calibration columns that observations involve: the camera's; the IMU's are behind them)
        let (k, ld, n_cal, lift) = (w.k, w.ld, w.x.n_cal_p, w.cfg.lift);
        let nf = w.fr.len();
        lay.k = k;
        lay.n = w.n;
        // compact local columns: the calibration, the pose of every frame (lifted: its velocity and biases too)
        let mut blocks: Vec<(usize, usize)> = Vec::with_capacity(2 * nf + 1);
        if n_cal > 0 {
            blocks.push((0, n_cal));
        }
        // (timing.rs: with a camera whose observations have columns on the velocity, `full`, the velocity of a frame is
        // a local column too)
        let rsw = w.tm.jv_any;
        for i in 0..nf {
            blocks.push((w.off[i], if lift { 12 } else if rsw { 9 } else { 6 }));
        }
        // (HIST) the poses of the historical keyrigs that host an active point
        if w.n_hc > 0 {
            for p in self.pt.values() {
                if p.act && p.hh >= 0 && !blocks.contains(&(w.host_off(p), 6)) {
                    blocks.push((w.host_off(p), 6));
                }
            }
        }
        blocks.sort();
        lay.lmap.clear();
        let mut cof = vec![0usize; w.n + 1]; // compact column of a full column
        for &(f, n) in &blocks {
            for a in 0..n {
                cof[f + a] = lay.lmap.len();
                lay.lmap.push(f + a);
            }
        }
        lay.nlc = lay.lmap.len();
        for v in [&mut lay.m, &mut lay.zo, &mut lay.nl, &mut lay.uo, &mut lay.go, &mut lay.ro, &mut lay.rfo, &mut lay.perm, &mut lay.cls] {
            v.clear();
        }
        lay.grp.clear();
        lay.ho.clear();
        lay.hv.clear();
        lay.zo.push(0);
        lay.uo.push(0);
        lay.go.push(0);
        lay.ro.push(0);
        lay.nq_max = 0;
        // the groups of local columns of every active point (ordered by column), and its class
        let acts: Vec<&Pt> = self.pt.values().filter(|p| p.act).collect();
        let np = acts.len();
        let mut tg: Vec<Grp> = Vec::with_capacity(8 * np);
        let mut tgo: Vec<usize> = Vec::with_capacity(np + 1);
        let mut tcls: Vec<usize> = Vec::with_capacity(np);
        let mut classes: Vec<(u64, usize, usize)> = Vec::new(); // (key, first group, number of groups) of the first point
        tgo.push(0);
        for p in &acts {
            let g0 = tg.len();
            let add = |tg: &mut Vec<Grp>, fo: usize, n: usize| {
                if !tg[g0..].iter().any(|g| g.fo == fo) {
                    tg.push(Grp { lo: 0, co: cof[fo], fo, n });
                }
            };
            if n_cal > 0 {
                add(&mut tg, 0, n_cal);
            }
            for rf in &p.refs {
                // (timing.rs: pose and velocity of a frame that sees the point with a `full` camera)
                let n = if rsw && p.refs.iter().any(|r2| r2.fi == rf.fi && w.tm.is(&w.fr[r2.fi].obs[r2.oi]) && w.tm.c[w.fr[r2.fi].obs[r2.oi].cam].jv) { 9 } else { 6 };
                add(&mut tg, w.off[rf.fi], n);
            }
            if w.hosted(p) {
                add(&mut tg, w.host_off(p), 6);
            }
            if lift && p.moved && p.a.nrows() > 0 {
                add(&mut tg, w.off[p.hi as usize] + 6, 6);
            }
            tg[g0..].sort_by_key(|g| g.co);
            let (mut nl, mut key) = (0, 0xcbf29ce484222325u64);
            for g in tg[g0..].iter_mut() {
                g.lo = nl;
                nl += g.n;
                key = (key ^ g.co as u64).wrapping_mul(0x100000001b3);
            }
            let ng = tg.len() - g0;
            let same = |c: &(u64, usize, usize)| c.0 == key && c.2 == ng && tg[c.1..c.1 + c.2].iter().zip(tg[g0..].iter()).all(|(x, y)| x.co == y.co && x.n == y.n);
            let ci = match classes.iter().position(same) {
                Some(ci) => ci,
                None => {
                    classes.push((key, g0, tg.len() - g0));
                    classes.len() - 1
                }
            };
            tcls.push(ci);
            tgo.push(tg.len());
        }
        crate::prof::count("opt: classes of points (same local columns)", classes.len() as Real);
        lay.perm.extend(0..np);
        lay.perm.sort_by_key(|&i| (tcls[i], i));
        let (mut zo, mut uo) = (0, 0);
        for &i in &lay.perm {
            let p = acts[i];
            let m = p.a.nrows();
            let gs = &tg[tgo[i]..tgo[i + 1]];
            let nl: usize = gs.iter().map(|g| g.n).sum();
            let lo_of = |fo: usize| gs.iter().find(|g| g.fo == fo).unwrap().lo;
            for rf in &p.refs {
                lay.rfo.push(lo_of(w.off[rf.fi]));
            }
            let hosted = w.hosted(p);
            let lifted = lift && p.moved && m > 0;
            lay.ho.push(if hosted { lo_of(w.host_off(p)) as i64 } else { -1 });
            lay.hv.push(if lifted { lo_of(w.off[p.hi as usize] + 6) as i64 } else { -1 });
            lay.grp.extend_from_slice(gs);
            lay.cls.push(tcls[i]);
            lay.m.push(m);
            lay.nl.push(nl);
            zo += m;
            uo += 3 * (m + nl);
            lay.zo.push(zo);
            lay.uo.push(uo);
            lay.go.push(lay.grp.len());
            lay.ro.push(lay.rfo.len());
            lay.nq_max = lay.nq_max.max(m + nl);
        }
        lay.np = np;
        if store_on {
            lay.kc = k;
            lay.rmap = (0..k).collect();
            lay.ct.clear();
            crate::prof::count("opt: dense columns held by the prior rows of the active points", k as Real);
            self.sv.buf.cdl.clear();
            self.sv.buf.cdl.resize(zo, 0.0);
            #[cfg(feature = "cuda")]
            self.layout_gpu();
            return;
        }
        // CT: the dense part of every prior row as a column, on the dense columns that some prior row holds
        // (both passes over the rows of the points in parallel: they are what takes the time here)
        let (perm, ms) = (&lay.perm, &lay.m);
        let acts_ref = &acts;
        let held: Vec<bool> = (0..np)
            .into_par_iter()
            .with_min_len(64)
            .fold(
                || vec![false; k],
                |mut held, a| {
                    let m = ms[a];
                    if m > 0 {
                        let ad = &acts_ref[perm[a]].a.as_slice()[ld * m..];
                        for (c, h) in held.iter_mut().enumerate() {
                            *h = *h || ad[c * m..(c + 1) * m].iter().any(|x| *x != 0.0);
                        }
                    }
                    held
                },
            )
            .reduce(
                || vec![false; k],
                |mut x, y| {
                    for (a, b) in x.iter_mut().zip(y) {
                        *a = *a || b;
                    }
                    x
                },
            );
        let rmap: Vec<usize> = (0..k).filter(|&c| held[c]).collect();
        let kc = rmap.len();
        crate::prof::count("opt: dense columns held by the prior rows of the active points", kc as Real);
        // (the point and the row within it of every prior row)
        let mut rowpt: Vec<(u32, u32)> = Vec::with_capacity(zo);
        for (a, &m) in ms.iter().enumerate() {
            for i in 0..m {
                rowpt.push((a as u32, i as u32));
            }
        }
        lay.ct.clear();
        lay.ct.resize(kc * zo, 0.0);
        if kc > 0 {
            let (rowpt, rmap) = (&rowpt, &rmap);
            lay.ct.par_chunks_mut(kc).enumerate().with_min_len(256).for_each(|(r, col)| {
                let (a, i) = (rowpt[r].0 as usize, rowpt[r].1 as usize);
                let (ad, m) = (acts_ref[perm[a]].a.as_slice(), ms[a]);
                for (x, &c) in col.iter_mut().zip(rmap.iter()) {
                    *x = ad[(ld + c) * m + i];
                }
            });
        }
        if crate::prof::enabled() && kc > 0 && zo > 0 {
            // (PROF) how full CT is: the share of its entries that are not zero, and the runs of nonzero entries of a row
            let (mut nz, mut runs) = (0usize, 0usize);
            for col in lay.ct.chunks(kc) {
                let mut inrun = false;
                for x in col {
                    let b = *x != 0.0;
                    nz += b as usize;
                    runs += (b && !inrun) as usize;
                    inrun = b;
                }
            }
            crate::prof::count("opt: CT share of nonzero entries", nz as Real / (kc * zo) as Real);
            crate::prof::count("opt: CT runs of nonzero entries per prior row", runs as Real / zo as Real);
            crate::prof::count("opt: prior rows (all active points)", zo as Real);
        }
        lay.kc = kc;
        lay.rmap = rmap;
        self.sv.buf.cdl.clear();
        self.sv.buf.cdl.resize(zo, 0.0);
        #[cfg(feature = "cuda")]
        self.layout_gpu();
    }
    /// the active points in the order of the solve (`perm` of the layout)
    pub fn solve_pts<'a>(pt: &'a mut BTreeMap<i32, Pt>, perm: &[usize]) -> Vec<&'a mut Pt> {
        let mut slots: Vec<Option<&'a mut Pt>> = pt.values_mut().filter(|p| p.act).map(Some).collect();
        assert_eq!(slots.len(), perm.len(), "the layout is not that of the active set");
        perm.iter().map(|&i| slots[i].take().unwrap()).collect()
    }
}

/// The local block and gradient of a class of points (`ch`: nl x nl, lower triangle; `cg`), accumulated over the
/// points of the class in a chunk, added to the accumulator of the chunk (compact columns, lower triangle: the groups
/// are in the order of the columns). `a`: a point of the class.
fn flush_class(lay: &Layout, a: usize, ch: &[Real], cg: &[Real], hl: &mut [Real], gl: &mut [Real]) {
    let (nl, nlc) = (lay.nl[a], lay.nlc);
    let grp = &lay.grp[lay.go[a]..lay.go[a + 1]];
    for (gb, b) in grp.iter().enumerate() {
        for q in 0..b.n {
            gl[b.co + q] += cg[b.lo + q];
        }
        for g2 in &grp[gb..] {
            for r in 0..b.n {
                // column (b, r): rows of the group g2 (from the diagonal down when it is the same group)
                let q0 = if g2.co == b.co { r } else { 0 };
                let src = &ch[(b.lo + r) * nl + g2.lo + q0..(b.lo + r) * nl + g2.lo + g2.n];
                let dst = &mut hl[(b.co + r) * nlc + g2.co + q0..(b.co + r) * nlc + g2.co + g2.n];
                for (d, s) in dst.iter_mut().zip(src) {
                    *d += *s;
                }
            }
        }
    }
}

/// d[q] += j[0][q] a + j[1][q] b for the n first entries (n = 6 or 3 are compiled with the length known; the sum of
/// every entry is the same expression whatever the length)
#[inline(always)]
fn rank2(d: &mut [Real], n: usize, j: &[[Real; 6]; 2], a: Real, b: Real) {
    #[inline(always)]
    fn fixed<const N: usize>(d: &mut [Real], j: &[[Real; 6]; 2], a: Real, b: Real) {
        let d: &mut [Real; N] = (&mut d[..N]).try_into().unwrap();
        for q in 0..N {
            d[q] += j[0][q] * a + j[1][q] * b;
        }
    }
    match n {
        6 => fixed::<6>(d, j, a, b),
        3 => fixed::<3>(d, j, a, b),
        _ => {
            for q in 0..n {
                d[q] += j[0][q] * a + j[1][q] * b;
            }
        }
    }
}

/// h -= x0 a0 + x1 a1 + x2 a2 (slices of the same length)
#[inline]
fn sub3(h: &mut [Real], x0: &[Real], x1: &[Real], x2: &[Real], a0: Real, a1: Real, a2: Real) {
    let n = h.len();
    let (x0, x1, x2) = (&x0[..n], &x1[..n], &x2[..n]);
    for i in 0..n {
        h[i] -= x0[i] * a0 + x1[i] * a1 + x2[i] * a2;
    }
}

/// What the observation model of `reduce` needs of the frames and cameras, computed once per linearization:
/// Rc' R' for every frame and camera (the rotation from the world to the camera), Rc' and Rc' tc for every camera.
#[derive(Default)]
pub struct CamFrames {
    a: Vec<M3>,
    rct: [M3; crate::MAXCAM],
    tcc: [V3; crate::MAXCAM],
    /// cameras per frame in `a` (the rig's, at least 3)
    nc: usize,
}
impl CamFrames {
    fn set(&mut self, w: &Win) {
        self.nc = w.tm.n.max(3);
        for c in 0..self.nc {
            self.rct[c] = w.rc[c].transpose();
            self.tcc[c] = self.rct[c] * w.tc[c];
        }
        self.a.clear();
        for f in &w.fr {
            let xrt = f.x.r.transpose();
            for c in 0..self.nc {
                self.a.push(self.rct[c] * xrt);
            }
        }
    }
}

/// a block of consecutive local columns of an observation: its first column (in the point's order) and the two rows
/// of the Jacobian on them
#[derive(Clone, Copy)]
struct ObsBlk {
    o: usize,
    n: usize,
    j: [[Real; 6]; 2],
}
/// the blocks of one observation (at most five; eight with a camera at the moved pose, timing.rs); blocks on the same
/// columns are summed
struct ObsBlks {
    n: usize,
    b: [ObsBlk; 8],
}
impl ObsBlks {
    fn new() -> Self {
        ObsBlks { n: 0, b: [ObsBlk { o: 0, n: 0, j: [[0.0; 6]; 2] }; 8] }
    }
    #[inline]
    fn add(&mut self, o: usize, n: usize, r0: &[Real], r1: &[Real]) {
        for b in self.b[..self.n].iter_mut() {
            if b.o == o {
                for q in 0..n {
                    b.j[0][q] += r0[q];
                    b.j[1][q] += r1[q];
                }
                return;
            }
        }
        let b = &mut self.b[self.n];
        b.o = o;
        b.n = n;
        b.j = [[0.0; 6]; 2];
        b.j[0][..n].copy_from_slice(&r0[..n]);
        b.j[1][..n].copy_from_slice(&r1[..n]);
        self.n += 1;
    }
}
/// row i of a 2x3 matrix
#[inline]
fn row3(m: &M23, i: usize) -> V3 {
    V3::new(m[(i, 0)], m[(i, 1)], m[(i, 2)])
}

impl Win {
    /// The point in the camera of an observation (times rho), for a point whose chart is fixed in the world:
    /// q = A Ra (u, v, 1) + rho e, e = A d - Rc' tc (see `obs_blocks`); A Ra and e are returned too.
    #[inline]
    fn obs_q(&self, cf: &CamFrames, fi: usize, o: &Ob, p: &Pt, hosted: bool) -> (M3, V3, V3) {
        let x = &self.fr[fi].x;
        let a = &cf.a[cf.nc * fi + o.cam];
        let ca = if hosted {
            let h = self.host_x(p);
            h.p + h.r * self.tc[p.hcam]
        } else {
            p.ca
        };
        let ara = a * p.ra;
        let (g0, g1, g2): (V3, V3, V3) = (ara.column(0).into_owned(), ara.column(1).into_owned(), ara.column(2).into_owned());
        let e = a * (ca - x.p) - cf.tcc[o.cam];
        let q = (g0 * p.f[0] + g1 * p.f[1] + g2) + p.f[2] * e;
        (ara, e, q)
    }
    /// The residual of an observation as `obs_blocks` computes it (None: behind the camera).
    #[inline]
    fn obs_fast_r(&self, cf: &CamFrames, fi: usize, o: &Ob, p: &Pt, hosted: bool) -> Option<V2> {
        let (_, _, q) = self.obs_q(cf, fi, o, p, hosted);
        if !(q.z > 1e-4 * q.norm()) {
            return None;
        }
        Some(o.wres(self.cam.project(&q, None) - o.z))
    }
    /// One raw observation of a point whose chart is fixed in the world, for `reduce`: the residual, the Jacobian on
    /// the point, and the blocks on the local columns (pose of the observer at `lo`, of the host at `lh`, rotation and
    /// position of the observing camera, position of the host's camera), all times the Huber weight. The model of
    /// `obs_res_at` with the products shared between its parts: with A = Rc' R' (world to camera), d = origin of the
    /// point - position of the frame, the point in the camera is q = A Ra (u, v, 1) + rho (A d - Rc' tc), linear in
    /// (u, v, rho) with coefficients [A Ra_1, A Ra_2, A d - Rc' tc]. None: behind the camera.
    /// The fourth value: the norm of the residual before the Huber weight.
    #[allow(clippy::too_many_arguments)]
    #[inline]
    fn obs_blocks(&self, cf: &CamFrames, fi: usize, o: &Ob, p: &Pt, lo: usize, lh: Option<usize>, bl: &mut ObsBlks) -> Option<(V2, M23, Real)> {

        let rho = p.f[2];
        let a = &cf.a[cf.nc * fi + o.cam];
        let hx = lh.map(|_| self.host_x(p));
        let (ara, e, q) = self.obs_q(cf, fi, o, p, lh.is_some());
        if !(q.z > 1e-4 * q.norm()) {
            return None;
        }
        let mut pi = M23::zeros();
        let mut r = o.wres(self.cam.project(&q, Some(&mut pi)) - o.z);
        o.wjac(&mut pi);
        let n = r.norm();
        let sw = if self.cfg.huber > 0.0 && n > self.cfg.huber { (self.cfg.huber / n).sqrt() } else { 1.0 };
        pi *= sw;
        r *= sw;
        let mut d = ara;
        d.set_column(2, &e);
        let jf = pi * d;
        // on the pose of the observer: position -rho pi A, attitude pi Rc' [b]x with b = rho x (the point in the body)
        let pr = pi * cf.rct[o.cam];
        let pa = pi * a;
        let b = self.rc[o.cam] * (q + rho * cf.tcc[o.cam]);
        let (p0, p1) = (row3(&pa, 0), row3(&pa, 1));
        let (c0, c1) = (row3(&pr, 0).cross(&b), row3(&pr, 1).cross(&b));
        bl.n = 0;
        bl.add(lo, 6, &[-rho * p0.x, -rho * p0.y, -rho * p0.z, c0.x, c0.y, c0.z], &[-rho * p1.x, -rho * p1.y, -rho * p1.z, c1.x, c1.y, c1.z]);
        // on the pose of the host: position rho pi A, attitude -pi A Rh [rho tc]x
        let mut pah = M23::zeros();
        if let (Some(lh), Some(h)) = (lh, hx) {
            pah = pa * h.r;
            let lever = rho * self.tc[p.hcam];
            let (h0, h1) = (lever.cross(&row3(&pah, 0)), lever.cross(&row3(&pah, 1)));
            bl.add(lh, 6, &[rho * p0.x, rho * p0.y, rho * p0.z, h0.x, h0.y, h0.z], &[rho * p1.x, rho * p1.y, rho * p1.z, h1.x, h1.y, h1.z]);
        }
        // on the rotation of the observing camera: pi [q]x
        if self.cal_col[o.cam] >= 0 {
            let (k0, k1) = (row3(&pi, 0).cross(&q), row3(&pi, 1).cross(&q));
            bl.add(self.cal_col[o.cam] as usize, 3, k0.as_slice(), k1.as_slice());
        }
        // on the position of the observing camera in the body: (-rho pi A) R = -rho pi Rc'; of the host's camera
        // (the origin of the point): (rho pi A) Rh
        if self.cal_t[o.cam] >= 0 {
            bl.add(self.cal_t[o.cam] as usize, 3, (-rho * row3(&pr, 0)).as_slice(), (-rho * row3(&pr, 1)).as_slice());
        }
        if lh.is_some() && self.cal_t[p.hcam] >= 0 {
            bl.add(self.cal_t[p.hcam] as usize, 3, (rho * row3(&pah, 0)).as_slice(), (rho * row3(&pah, 1)).as_slice());
        }
        Some((r, jf, n))
    }
    /// `obs_blocks` for up to four observations of a point at a time (obs4.rs; fewer than four: the last one fills
    /// the lanes left). `jac` = false: only what the cost needs.
    #[inline]
    fn obs4(&self, cf: &CamFrames, p: &Pt, hosted: bool, refs: &[Ref], jac: bool, out: &mut Out4) {
        let mut i4 = In4::new();
        // (PHW2) the direction weights of the lanes, when one of them has one (the others: the identity)
        let mut wm = [F4([1.0; 4]), Z4, Z4, F4([1.0; 4])];
        let mut any_m = false;
        for l in 0..4 {
            let rf = refs[l.min(refs.len() - 1)];
            let o = &self.fr[rf.fi].obs[rf.oi];
            if let Some(m) = &o.wm {
                any_m = true;
                wm[0].0[l] = m[(0, 0)];
                wm[1].0[l] = m[(0, 1)];
                wm[2].0[l] = m[(1, 0)];
                wm[3].0[l] = m[(1, 1)];
            }
            set_m4(&mut i4.a, l, &cf.a[cf.nc * rf.fi + o.cam]);
            set_m4(&mut i4.rct, l, &cf.rct[o.cam]);
            set_m4(&mut i4.rc, l, &self.rc[o.cam]);
            set_v4(&mut i4.xp, l, &self.fr[rf.fi].x.p);
            set_v4(&mut i4.tcc, l, &cf.tcc[o.cam]);
            i4.w.0[l] = o.w;
            i4.z[0].0[l] = o.z[0];
            i4.z[1].0[l] = o.z[1];
        }
        if any_m {
            i4.m = Some(wm);
        }
        let p4 = if hosted {
            let h = self.host_x(p);
            Pt4 { ra: &p.ra, f: &p.f, ca: h.p + h.r * self.tc[p.hcam], host: Some((&h.r, p.f[2] * self.tc[p.hcam])) }
        } else {
            Pt4 { ra: &p.ra, f: &p.f, ca: p.ca, host: None }
        };
        model4(&i4, &p4, self.cam.sigma, self.cfg.huber, jac, out);
    }
    /// lane l of `obs4` as `obs_blocks` returns it
    #[allow(clippy::too_many_arguments)]
    #[inline]
    fn obs4_get(&self, v: &Out4, l: usize, o: &Ob, p: &Pt, lo: usize, lh: Option<usize>, bl: &mut ObsBlks) -> Option<(V2, M23, Real)> {
        if v.behind[l] {
            return None;
        }
        let row = |x: &[F4; 6]| [x[0].0[l], x[1].0[l], x[2].0[l], x[3].0[l], x[4].0[l], x[5].0[l]];
        let r3 = |x: &V4| [x[0].0[l], x[1].0[l], x[2].0[l]];
        bl.n = 0;
        bl.add(lo, 6, &row(&v.po[0]), &row(&v.po[1]));
        if let Some(lh) = lh {
            bl.add(lh, 6, &row(&v.ph[0]), &row(&v.ph[1]));
        }
        if self.cal_col[o.cam] >= 0 {
            bl.add(self.cal_col[o.cam] as usize, 3, &r3(&v.kr[0]), &r3(&v.kr[1]));
        }
        if self.cal_t[o.cam] >= 0 {
            bl.add(self.cal_t[o.cam] as usize, 3, &r3(&v.kt[0]), &r3(&v.kt[1]));
        }
        if lh.is_some() && self.cal_t[p.hcam] >= 0 {
            bl.add(self.cal_t[p.hcam] as usize, 3, &r3(&v.kh[0]), &r3(&v.kh[1]));
        }
        let jf = M23::new(v.jf[0][0].0[l], v.jf[0][1].0[l], v.jf[0][2].0[l], v.jf[1][0].0[l], v.jf[1][1].0[l], v.jf[1][2].0[l]);
        Some((V2::new(v.r[0].0[l], v.r[1].0[l]), jf, v.n.0[l]))
    }
    /// The same from `obs_res` (any chart: the lifted points, BODYCHART).
    #[inline]
    fn obs_blocks_gen(&self, fi: usize, o: &Ob, p: &Pt, lo: usize, lh: Option<usize>, bl: &mut ObsBlks) -> Option<(V2, M23, Real)> {
        let f = &self.fr[fi];
        let cal = self.cal_col[o.cam] >= 0;
        let want = JF | JX | if cal { JC } else { 0 } | if lh.is_some() { JH } else { 0 };
        let mut jac = ObsJac::zeros();
        let mut r = self.obs_res(&f.x, o, p, &p.f, false, want, Some(&mut jac))?;
        let n = r.norm();
        let sw = if self.cfg.huber > 0.0 && n > self.cfg.huber { (self.cfg.huber / n).sqrt() } else { 1.0 };
        let jf = jac.jf * sw;
        let jx = jac.jx * sw;
        r *= sw;
        let rows6 = |j: &M26| -> ([Real; 6], [Real; 6]) { (std::array::from_fn(|q| j[(0, q)]), std::array::from_fn(|q| j[(1, q)])) };
        let rows3 = |j: &M23| -> ([Real; 3], [Real; 3]) { (std::array::from_fn(|q| j[(0, q)]), std::array::from_fn(|q| j[(1, q)])) };
        bl.n = 0;
        let (r0, r1) = rows6(&jx);
        bl.add(lo, 6, &r0, &r1);
        let mut jh = M26::zeros();
        if let Some(h) = lh {
            jh = jac.jh * sw;
            let (r0, r1) = rows6(&jh);
            bl.add(h, 6, &r0, &r1);
        }
        if cal {
            let (r0, r1) = rows3(&(sw * jac.jc));
            bl.add(self.cal_col[o.cam] as usize, 3, &r0, &r1);
        }
        if self.cal_t[o.cam] >= 0 {
            if jac.rs {
                // (the camera's position in the body acts through the moved body: timing.rs)
                let (r0, r1) = rows3(&(sw * jac.jtc));
                bl.add(self.cal_t[o.cam] as usize, 3, &r0, &r1);
            } else {
                let jx3: M23 = jx.fixed_view::<2, 3>(0, 0).into_owned();
                let (r0, r1) = rows3(&(jx3 * f.x.r));
                bl.add(self.cal_t[o.cam] as usize, 3, &r0, &r1);
            }
        }
        if lh.is_some() && self.cal_t[p.hcam] >= 0 {
            let jh3: M23 = jh.fixed_view::<2, 3>(0, 0).into_owned();
            let (r0, r1) = rows3(&(jh3 * self.host_x(p).r));
            bl.add(self.cal_t[p.hcam] as usize, 3, &r0, &r1);
        }
        if jac.rs {
            // (timing.rs) the frame's velocity (the three local columns behind its pose), the camera's time offset and
            // readout time
            if self.tm.c[o.cam].jv {
                let (r0, r1) = rows3(&(sw * jac.jv));
                bl.add(lo + 6, 3, &r0, &r1);
            }
            for (col, j) in self.rs_time_cols(o, &jac.jt) {
                if col >= 0 {
                    bl.add(col as usize, 1, &[sw * j[0]], &[sw * j[1]]);
                }
            }
        }
        Some((r, jf, n))
    }
    /// One point: its rows and raw observations reduced to the small system on [markers | local columns] with the
    /// point eliminated (damping `lam` on the point), and what that leaves written where the layout says (see the
    /// head of the file). In the point: what gives it back from the frames (`minv`, `bp`; U in `u`) and the deviation
    /// of its inverse distance with the frames fixed (`sr`). `cdl`: C (dense deviation) for its prior rows.
    ///
    /// The block local x local of the small system is not formed per point: its terms are added to the accumulator of
    /// the point's class (`ch`, `cg` of the arena: local columns, lower triangle). What is kept per point is the
    /// block on the markers (all rows x m, `hm`) and U.
    #[allow(clippy::too_many_arguments)]
    fn reduce(&self, lay: &Layout, cf: &CamFrames, a: usize, p: &mut Pt, cdl: &[Real], lam: Real, ar: &mut Arena, u: &mut [Real], xct: &mut [Real], wz: &mut [Real], gy: &mut [Real]) {
        let (ld, k, nlc) = (self.ld, lay.kc, lay.nlc);
        // (the cost of the point's rows and observations at the present estimates, as `cost` computes it)
        let mut c0 = 0.0;
        let (m, nl) = (lay.m[a], lay.nl[a]);
        let nq = m + nl;
        let grp = &lay.grp[lay.go[a]..lay.go[a + 1]];
        let rfo = &lay.rfo[lay.ro[a]..lay.ro[a + 1]];
        let ho: Option<usize> = if lay.ho[a] >= 0 { Some(lay.ho[a] as usize) } else { None };
        // normal equations of the point's rows on [point (3) | q], q = [one marker per prior row (m) | local columns]
        let Arena { hm, gm, um, ch, cg } = ar;
        hm.clear();
        hm.resize(nq * m, 0.0);
        gm.clear();
        gm.resize(m, 0.0);
        for x in u.iter_mut() {
            *x = 0.0;
        }
        let mut hpp = M3::zeros();
        let mut bp = V3::zeros();
        let ad = p.a.as_slice();
        if lay.hv[a] >= 0 {
            // (lifted) rows R l(host, point) + C dx - d: Jacobians R S on the point, R E on the host's attitude,
            // velocity, bias
            let hv = lay.hv[a] as usize;
            let xh = &self.fr[p.hi as usize].x;
            let rl = cols(&p.a, 0, ld);
            let ep = &rl * self.ell(p, &p.f) + V::from_column_slice(cdl) - &p.d;
            let jl = &rl * self.ell_s(xh, &p.ra, p.hcam);
            let re = &rl * self.ell_e_h(&self.fr[p.hi as usize], p.f[2]);
            let (xr, xv) = (cols(&re, 3, 3), cols(&re, 6, 6));
            let jtj = jl.tr_mul(&jl);
            hpp += M3::from_column_slice(jtj.as_slice());
            let jte = jl.tr_mul(&ep);
            bp += V3::new(jte[0], jte[1], jte[2]);
            c0 += 0.5 * ep.norm_squared();
            // (local columns of the host's attitude and of its velocity and bias; the second group follows the first)
            let (lr, lv) = (ho.unwrap() + 3, hv);
            debug_assert!(lv > lr);
            let (ur, uv) = (xr.tr_mul(&jl), xv.tr_mul(&jl));
            let (hrr, hvv, hvr) = (xr.tr_mul(&xr), xv.tr_mul(&xv), xv.tr_mul(&xr));
            let (gr, gv) = (xr.tr_mul(&ep), xv.tr_mul(&ep));
            for c in 0..3 {
                for i in 0..m {
                    u[c * nq + i] = jl[(i, c)];
                }
                for i in 0..3 {
                    u[c * nq + m + lr + i] += ur[(i, c)];
                }
                for i in 0..6 {
                    u[c * nq + m + lv + i] += uv[(i, c)];
                }
            }
            for i in 0..m {
                hm[i * nq + i] = 1.0;
                gm[i] = ep[i];
                for b in 0..3 {
                    hm[i * nq + m + lr + b] += xr[(i, b)];
                }
                for b in 0..6 {
                    hm[i * nq + m + lv + b] += xv[(i, b)];
                }
            }
            for c in 0..3 {
                for r in 0..3 {
                    ch[(lr + c) * nl + lr + r] += hrr[(r, c)];
                }
                for r in 0..6 {
                    ch[(lr + c) * nl + lv + r] += hvr[(r, c)];
                }
                cg[lr + c] += gr[c];
            }
            for c in 0..6 {
                for r in 0..6 {
                    ch[(lv + c) * nl + lv + r] += hvv[(r, c)];
                }
                cg[lv + c] += gv[c];
            }
        } else if m > 0 {
            // rows R dev(point) + C dx - d, Jacobian R on (u, v, rho) (the third column times d dev / d rho)
            let dev = self.pdev(p, &p.f);
            let s = self.pdev_j(p, p.f[2]);
            let mut rp = [[0.0 as Real; 3]; 16];
            assert!(m <= 16);
            for i in 0..m {
                let e = (ad[i] * dev[0] + ad[m + i] * dev[1] + ad[2 * m + i] * dev[2]) + cdl[i] - p.d[i];
                rp[i] = [ad[i], ad[m + i], ad[2 * m + i] * s];
                hm[i * nq + i] = 1.0;
                gm[i] = e;
            }
            let mut t = 0.0;
            for e in gm.iter() {
                t += e * e;
            }
            c0 += 0.5 * t;
            for c in 0..3 {
                for b in 0..3 {
                    let mut t = 0.0;
                    for r in rp.iter().take(m) {
                        t += r[b] * r[c];
                    }
                    hpp[(b, c)] += t;
                }
                let mut t = 0.0;
                for i in 0..m {
                    t += rp[i][c] * gm[i];
                    u[c * nq + i] = rp[i][c];
                }
                bp[c] += t;
            }
        }
        // the raw observations
        let fast = !((p.moved || self.cfg.body_chart || p.bc) && ho.is_some());
        let mut bl = ObsBlks::new();
        // (four observations at a time with vector instructions; SIMD=0, or a point on the camera axis: one by one)
        let use4 = fast && self.cam.kb && crate::mat::simd();
        let mut o4 = Out4::new();
        // (camera intrinsics as states: their columns of an observation, calx.rs)
        let nk = self.x.nk;
        let mut wk = [0.0 as Real; 2 * crate::calx::NKMAX];
        for (i, rf) in p.refs.iter().enumerate() {
            let o = &self.fr[rf.fi].obs[rf.oi];
            if use4 && i % 4 == 0 {
                self.obs4(cf, p, ho.is_some(), &p.refs[i..p.refs.len().min(i + 4)], true, &mut o4);
            }
            // (an observation at the moved pose, timing.rs: the general path)
            let rsob = self.tm.is(o);
            let got = if use4 && !o4.axis[i % 4] && !rsob {
                self.obs4_get(&o4, i % 4, o, p, rfo[i], ho, &mut bl)
            } else if fast && !rsob {
                self.obs_blocks(cf, rf.fi, o, p, rfo[i], ho, &mut bl)
            } else {
                self.obs_blocks_gen(rf.fi, o, p, rfo[i], ho, &mut bl)
            };
            let (mut r, mut jf, n) = match got {
                Some(x) => x,
                None => {
                    c0 += self.hub(10.0);
                    continue;
                }
            };
            // (GATETAPER) the taper weight of the row at this residual and the strike weight of its point: exactly 1
            // without the switch
            let fid = self.fr[rf.fi].id;
            let tf = self.tap_row(fid, n, p.tw);
            if tf != 1.0 {
                r *= tf;
                jf *= tf;
                for bx in bl.b[..bl.n].iter_mut() {
                    for q in 0..bx.n {
                        bx.j[0][q] *= tf;
                        bx.j[1][q] *= tf;
                    }
                }
            }
            c0 += self.loss(fid, n, p.tw);
            hpp += jf.transpose() * jf;
            bp += jf.transpose() * r;
            // (the blocks have 6 or 3 columns: `rank2` with the length known is straight vector code)
            for x in 0..bl.n {
                let bx = &bl.b[x];
                let (oa, na) = (bx.o, bx.n);
                for c in 0..3 {
                    rank2(&mut u[c * nq + m + oa..], na, &bx.j, jf[(0, c)], jf[(1, c)]);
                }
                rank2(&mut cg[oa..], na, &bx.j, r[0], r[1]);
                // Ja' Jb for the blocks at or before this one (the lower triangle; the block on itself whole)
                for by in bl.b[..bl.n].iter() {
                    if by.o > oa {
                        continue;
                    }
                    for b in 0..by.n {
                        rank2(&mut ch[(by.o + b) * nl + oa..], na, &bx.j, by.j[0][b], by.j[1][b]);
                    }
                }
            }
            if nk > 0 && o.gi != crate::calx::NOGZ && self.x.cal_k[o.cam] >= 0 {
                // the block on the intrinsics of the observing camera, -w Gz (times the Huber weight): as the blocks
                // above, with its own width
                let sw = if self.cfg.huber > 0.0 && n > self.cfg.huber { (self.cfg.huber / n).sqrt() } else { 1.0 };
                let (g0, g1) = self.x.gz_rows(&self.fr[rf.fi], o);
                let s = if tf != 1.0 { -o.w * sw * tf } else { -o.w * sw };
                match &o.wm {
                    None => {
                        for q in 0..nk {
                            wk[q] = s * g0[q];
                            wk[nk + q] = s * g1[q];
                        }
                    }
                    Some(mw) => {
                        // (PHW2) -w M Gz
                        for q in 0..nk {
                            let v = mw * V2::new(g0[q], g1[q]);
                            wk[q] = s * v[0];
                            wk[nk + q] = s * v[1];
                        }
                    }
                }
                let (j0, j1) = (&wk[..nk], &wk[nk..2 * nk]);
                let ok = self.x.cal_k[o.cam] as usize;
                for c in 0..3 {
                    let (a0, a1) = (jf[(0, c)], jf[(1, c)]);
                    let uc = &mut u[c * nq + m + ok..c * nq + m + ok + nk];
                    for q in 0..nk {
                        uc[q] += j0[q] * a0 + j1[q] * a1;
                    }
                }
                for q in 0..nk {
                    cg[ok + q] += j0[q] * r[0] + j1[q] * r[1];
                }
                for b in 0..nk {
                    let (b0, b1) = (j0[b], j1[b]);
                    let col = &mut ch[(ok + b) * nl + ok..(ok + b) * nl + ok + nk];
                    for q in b..nk {
                        col[q] += j0[q] * b0 + j1[q] * b1;
                    }
                }
                for bx in bl.b[..bl.n].iter() {
                    if bx.o > ok {
                        // (rows of the block, columns of the intrinsics)
                        for b in 0..nk {
                            rank2(&mut ch[(ok + b) * nl + bx.o..], bx.n, &bx.j, j0[b], j1[b]);
                        }
                    } else {
                        for b in 0..bx.n {
                            let (b0, b1) = (bx.j[0][b], bx.j[1][b]);
                            let col = &mut ch[(bx.o + b) * nl + ok..(bx.o + b) * nl + ok + nk];
                            for q in 0..nk {
                                col[q] += j0[q] * b0 + j1[q] * b1;
                            }
                        }
                    }
                }
            }
        }
        for c in 0..3 {
            hpp[(c, c)] += lam * hpp[(c, c)] + crate::prec!(1e-12, 1e-6);
        }
        let mi = Ldlt3::new(&hpp).inverse3();
        p.minv = mi;
        p.bp = bp;
        p.c0 = c0;
        p.sr = mi[(2, 2)].max(0.0).sqrt();
        // the point eliminated: (block on q) -= U Minv U' (lower triangle), gradient -= U Minv bp
        um.clear();
        um.resize(3 * nq, 0.0);
        {
            let (u0, rest) = u.split_at(nq);
            let (u1, u2) = rest.split_at(nq);
            for c in 0..3 {
                let (m0, m1, m2) = (mi[(0, c)], mi[(1, c)], mi[(2, c)]);
                let umc = &mut um[c * nq..(c + 1) * nq];
                for i in 0..nq {
                    umc[i] = u0[i] * m0 + u1[i] * m1 + u2[i] * m2;
                }
            }
        }
        let (um0, rest) = um.split_at(nq);
        let (um1, um2) = rest.split_at(nq);
        // (the columns of the markers)
        for j in 0..m {
            sub3(&mut hm[j * nq + j..(j + 1) * nq], &um0[j..], &um1[j..], &um2[j..], u[j], u[nq + j], u[2 * nq + j]);
            gm[j] -= um0[j] * bp[0] + um1[j] * bp[1] + um2[j] * bp[2];
        }
        // (the local columns, from the diagonal down, into the accumulator of the class)
        for j in 0..nl {
            let q = m + j;
            sub3(&mut ch[j * nl + j..(j + 1) * nl], &um0[q..], &um1[q..], &um2[q..], u[q], u[nq + q], u[2 * nq + q]);
            cg[j] -= um0[q] * bp[0] + um1[q] * bp[1] + um2[q] * bp[2];
        }
        // ---- the pieces on the prior rows: gradient on the markers, cross terms, and CT times the block on the
        // markers (I - R Minv R': positive semidefinite, small when the prior dominates)
        if m > 0 {
            let ct = &lay.ct[k * lay.zo[a]..k * lay.zo[a + 1]];
            for b in 0..m {
                gy[b] = gm[b];
                let xb = &mut xct[b * nlc..(b + 1) * nlc];
                for g in grp {
                    xb[g.co..g.co + g.n].copy_from_slice(&hm[b * nq + m + g.lo..b * nq + m + g.lo + g.n]);
                }
                let wb = &mut wz[b * k..(b + 1) * k];
                for c in 0..m {
                    // (the block is symmetric: its lower triangle is what was computed)
                    let s = if c >= b { hm[b * nq + c] } else { hm[c * nq + b] };
                    let cc = &ct[c * k..(c + 1) * k];
                    if c == 0 {
                        for (x, y) in wb.iter_mut().zip(cc) {
                            *x = s * y;
                        }
                    } else {
                        axpy(wb, s, cc);
                    }
                }
            }
        }
    }
}

impl Brk {
    /// C dl for the prior rows of the active points (dl: the deviation of the dense variables from their
    /// linearization points, or a step of the dense variables), into `buf.cdl`
    pub fn prior_delta(&mut self, dl: &[Real]) {
        let Solve { lay, buf, .. } = &mut self.sv;
        let mrows = lay.zo[lay.np];
        buf.dlc.clear();
        buf.dlc.extend(lay.rmap.iter().map(|&c| dl[c]));
        if lay.kc == 0 {
            // (no prior row holds a dense column)
            buf.cdl.fill(0.0);
        } else {
            gemv_t(lay.kc, mrows, &lay.ct, lay.kc, &buf.dlc, &mut buf.cdl);
        }
    }
    pub fn cost(&mut self) -> f64 {
        #[cfg(feature = "cuda")]
        if self.gpu_solve_on() {
            return if crate::gpu::check() { self.cost_checked() } else { self.cost_gpu() };
        }
        let _t = Tic::new("b:cost");
        let dl = self.w.dense_delta();
        self.prior_delta(dl.as_slice());
        self.sv.buf.cf.set(&self.w);
        let w = &self.w;
        let mut c = f64::from(0.5 * (&self.rx * &dl - &self.dx).norm_squared());
        // (the inertial factors: each one is an integration over its samples; in parallel, summed in order)
        let fi: Vec<usize> = (1..w.fr.len()).filter(|&i| !w.fr[i].imu.is_empty()).collect();
        let ci: Vec<Real> = fi.par_iter().map(|&i| 0.5 * w.imu_res(&w.fr[i - 1], &w.fr[i]).norm_squared()).collect();
        for x in ci {
            c += f64::from(x);
        }
        let (lift, ld) = (w.cfg.lift, w.ld);
        let (lay, cdl, cf) = (&self.sv.lay, &self.sv.buf.cdl, &self.sv.buf.cf);
        let mut act = Brk::solve_pts(&mut self.pt, &lay.perm);
        act.par_iter_mut().enumerate().with_min_len(16).for_each(|(a, p)| {
            let p: &mut Pt = p;
            let m = p.a.nrows();
            let cd = &cdl[lay.zo[a]..lay.zo[a + 1]];
            let mut s = 0.0;
            if m > 0 && lift && p.moved {
                let on_point = p.a.columns(0, ld) * w.ell(p, &p.f);
                s += 0.5 * (on_point + V::from_column_slice(cd) - &p.d).norm_squared();
            } else if m > 0 {
                let (ad, dev) = (p.a.as_slice(), w.pdev(p, &p.f));
                let mut t = 0.0;
                for i in 0..m {
                    let e = (ad[i] * dev[0] + ad[m + i] * dev[1] + ad[2 * m + i] * dev[2]) + cd[i] - p.d[i];
                    t += e * e;
                }
                s += 0.5 * t;
            }
            // (the residual as `reduce` computes it, so that the cost is the same number here and there)
            let hosted = lay.ho[a] >= 0;
            let fast = !((p.moved || w.cfg.body_chart || p.bc) && hosted);
            let use4 = fast && w.cam.kb && crate::mat::simd();
            let mut o4 = Out4::new();
            for (i, rf) in p.refs.iter().enumerate() {
                let f = &w.fr[rf.fi];
                if use4 && i % 4 == 0 {
                    w.obs4(cf, p, hosted, &p.refs[i..p.refs.len().min(i + 4)], false, &mut o4);
                }
                let rsob = w.tm.is(&f.obs[rf.oi]);
                let n = if use4 && !o4.axis[i % 4] && !rsob {
                    if o4.behind[i % 4] {
                        None
                    } else {
                        Some(o4.n.0[i % 4])
                    }
                } else {
                    let r = if fast && !rsob { w.obs_fast_r(cf, rf.fi, &f.obs[rf.oi], p, hosted) } else { w.obs_r(&f.x, &f.obs[rf.oi], p, &p.f) };
                    r.map(|r| r.norm())
                };
                s += match n {
                    Some(n) => w.loss(f.id, n, p.tw),
                    None => w.hub(10.0),
                };
            }
            p.c0 = s;
        });
        // (summed in the order of the identifiers)
        drop(act);
        for p in self.pt.values().filter(|p| p.act) {
            c += f64::from(p.c0);
        }
        c
    }
    /// Normal equations H dx = -g of the bundle adjustment at the current estimates, on the N columns
    /// [dense (K) | raw frames (15 each)], the points eliminated (damping `lam` on the points). H is symmetric (its
    /// lower triangle is computed and mirrored). The cost at these estimates is left in `sv.buf.cost` (the residuals
    /// are computed here anyway; it is the number `cost` returns).
    pub fn linearize(&mut self, lam: Real) -> (M, V) {
        #[cfg(feature = "cuda")]
        if self.gpu_solve_on() {
            return if crate::gpu::check() { self.linearize_checked(lam) } else { self.linearize_gpu(lam) };
        }
        let _t = Tic::new("b:linearize");
        let dl = self.w.dense_delta();
        self.prior_delta(dl.as_slice());
        let w = &self.w;
        let (n, k) = (w.n, w.k);
        let mut h = M::zeros(n, n);
        let mut g = V::zeros(n);
        set_blk(&mut h, 0, 0, &self.hpri);
        let rd = &self.rx * &dl - &self.dx;
        let mut cost = f64::from(0.5 * rd.norm_squared());
        let g0 = self.rx.tr_mul(&rd);
        g.rows_mut(0, k).copy_from(&g0);
        let _ti = Tic::new("b:lin:imu");
        // (each factor is an integration over its samples: in parallel, added in order)
        let fi: Vec<usize> = (1..w.fr.len()).filter(|&i| !w.fr[i].imu.is_empty()).collect();
        let mut jcs: Vec<crate::calx::MIC> = Vec::new();
        let lin: Vec<(M15x30, V15)> = if w.x.imu_on() {
            // (with the columns on the IMU matrices and time offsets)
            let l3: Vec<(M15x30, V15, crate::calx::MIC)> = fi.par_iter().map(|&i| w.imu_lin_c(&w.fr[i - 1].x, &w.fr[i], &w.fr[i].x)).collect();
            jcs = l3.iter().map(|x| x.2).collect();
            l3.into_iter().map(|x| (x.0, x.1)).collect()
        } else {
            fi.par_iter().map(|&i| w.imu_lin(&w.fr[i - 1].x, &w.fr[i], &w.fr[i].x)).collect()
        };
        for (n_f, &i) in fi.iter().enumerate() {
            if jcs.is_empty() {
                break;
            }
            // the columns of the factor on the inertial calibration (dense columns in front of the frames: the lower
            // triangle is rows of the frames, columns of the calibration)
            let (j, r) = &lin[n_f];
            let jc = &jcs[n_f];
            let (a, b) = (w.off[i - 1], w.off[i]);
            let jtj = j.transpose() * jc; // 30 x 17
            let jcr = jc.transpose() * r;
            let jcc = jc.transpose() * jc;
            for &(col, q) in &w.x.icols {
                for (ro, rb) in [(a, 0), (b, 15)] {
                    for x in 0..15 {
                        h[(ro + x, col)] += jtj[(rb + x, q)];
                        h[(col, ro + x)] += jtj[(rb + x, q)];
                    }
                }
                g[col] += jcr[q];
                for &(col2, q2) in &w.x.icols {
                    h[(col2, col)] += jcc[(q2, q)];
                }
            }
        }
        for (&i, (j, r)) in fi.iter().zip(lin.iter()) {
            {
                // (the residual of the linearization is the one `imu_res` computes: the same prediction)
                cost += f64::from(0.5 * r.norm_squared());
                let (a, b) = (w.off[i - 1], w.off[i]);
                let jj = j.transpose() * j;
                let jr_ = j.transpose() * r;
                for (ro, rb) in [(a, 0), (b, 15)] {
                    for (co, cb) in [(a, 0), (b, 15)] {
                        for c in 0..15 {
                            for q in 0..15 {
                                h[(ro + q, co + c)] += jj[(rb + q, cb + c)];
                            }
                        }
                    }
                    for q in 0..15 {
                        g[ro + q] += jr_[rb + q];
                    }
                }
            }
        }
        drop(_ti);
        let Solve { lay, buf, .. } = &mut self.sv;
        let lay: &Layout = lay;
        let (np, nlc, mrows) = (lay.np, lay.nlc, lay.zo[lay.np]);
        let nch = (np + PC - 1) / PC;
        let kc = lay.kc;
        let LinBuf { u, xct, w: wz, gy, hl, gl, x, cdl, cf, cost: cost_out, .. } = buf;
        cf.set(w);
        let cf: &CamFrames = cf;
        let mut act = Brk::solve_pts(&mut self.pt, &lay.perm);
        {
            let _t2 = Tic::new("b:lin:points");
            // (every entry of these is written by the chunk that owns it: no need to clear them here)
            u.resize(lay.uo[np], 0.0);
            xct.resize(nlc * mrows, 0.0);
            wz.resize(kc * mrows, 0.0);
            gy.resize(mrows, 0.0);
            hl.resize(nch * nlc * nlc, 0.0);
            gl.resize(nch * nlc, 0.0);
            // the chunks, each with its part of the buffers
            let mut chunks: Vec<Chunk> = Vec::with_capacity(nch);
            let (mut pts, mut ur, mut xr, mut wr, mut gr, mut hr, mut glr) = (&mut act[..], &mut u[..], &mut xct[..], &mut wz[..], &mut gy[..], &mut hl[..], &mut gl[..]);
            for c in 0..nch {
                let (a0, a1) = (c * PC, np.min((c + 1) * PC));
                let rows = lay.zo[a1] - lay.zo[a0];
                let (p0, p1) = pts.split_at_mut(a1 - a0);
                let (u0, u1) = ur.split_at_mut(lay.uo[a1] - lay.uo[a0]);
                let (x0, x1) = xr.split_at_mut(nlc * rows);
                let (w0, w1) = wr.split_at_mut(kc * rows);
                let (g0, g1) = gr.split_at_mut(rows);
                let (h0, h1) = hr.split_at_mut(nlc * nlc);
                let (l0, l1) = glr.split_at_mut(nlc);
                chunks.push(Chunk { a0, pts: p0, u: u0, xct: x0, w: w0, gy: g0, hl: h0, gl: l0 });
                pts = p1;
                ur = u1;
                xr = x1;
                wr = w1;
                gr = g1;
                hr = h1;
                glr = l1;
            }
            let cdl: &[Real] = cdl;
            chunks.into_par_iter().for_each_init(Arena::default, |ar, ch| {
                let Chunk { a0, pts, u, xct, w: wz, gy, hl, gl } = ch;
                let (zb, ub) = (lay.zo[a0], lay.uo[a0]);
                hl.fill(0.0);
                gl.fill(0.0);
                xct.fill(0.0);
                // (the class accumulator goes to the chunk's when the class changes)
                let mut open: Option<usize> = None;
                for (i, p) in pts.iter_mut().enumerate() {
                    let a = a0 + i;
                    if open.map(|b| lay.cls[b] != lay.cls[a]).unwrap_or(true) {
                        if let Some(b) = open {
                            flush_class(lay, b, &ar.ch, &ar.cg, hl, gl);
                        }
                        open = Some(a);
                        ar.ch.clear();
                        ar.ch.resize(lay.nl[a] * lay.nl[a], 0.0);
                        ar.cg.clear();
                        ar.cg.resize(lay.nl[a], 0.0);
                    }
                    let (z0, z1) = (lay.zo[a] - zb, lay.zo[a + 1] - zb);
                    w.reduce(
                        lay,
                        cf,
                        a,
                        p,
                        &cdl[lay.zo[a]..lay.zo[a + 1]],
                        lam,
                        ar,
                        &mut u[lay.uo[a] - ub..lay.uo[a + 1] - ub],
                        &mut xct[nlc * z0..nlc * z1],
                        &mut wz[kc * z0..kc * z1],
                        &mut gy[z0..z1],
                    );
                }
                if let Some(b) = open {
                    flush_class(lay, b, &ar.ch, &ar.cg, hl, gl);
                }
            });
        }
        drop(act);
        for p in self.pt.values().filter(|p| p.act) {
            cost += f64::from(p.c0);
        }
        *cost_out = cost;
        let (hd, gd) = (h.as_mut_slice(), g.as_mut_slice());
        {
            let _t3 = Tic::new("b:lin:scatter");
            // the local blocks: the chunks summed in order, then to their columns (lower triangle)
            for c in 1..nch {
                let (first, rest) = hl.split_at_mut(nlc * nlc);
                axpy(first, 1.0, &rest[(c - 1) * nlc * nlc..c * nlc * nlc]);
                let (first, rest) = gl.split_at_mut(nlc);
                axpy(first, 1.0, &rest[(c - 1) * nlc..c * nlc]);
            }
            if nch > 0 {
                for j in 0..nlc {
                    let fj = lay.lmap[j];
                    gd[fj] += gl[j];
                    for i in j..nlc {
                        hd[fj * n + lay.lmap[i]] += hl[j * nlc + i];
                    }
                }
            }
            // the cross terms dense columns x local columns, CT XCt', and the gradient on the dense columns, CT gy
            // (on the dense columns of CT: `rmap`)
            x.clear();
            x.resize(kc * nlc, 0.0);
            if mrows > 0 && kc > 0 {
                let ct: &[Real] = &lay.ct;
                let xs = &mut x[..];
                let xct: &[Real] = xct;
                // (fixed quarters of the local columns, in parallel: each is one call of the kernel)
                let qn = (nlc + 3) / 4;
                xs.par_chunks_mut(kc * qn.max(1)).enumerate().for_each(|(q, xq)| gemm_nt(kc, mrows, xq.len() / kc, 1.0, ct, kc, &xct[q * qn..], nlc, 0.0, xq, kc));
                let mut gk = vec![0.0; kc];
                gemv_add(kc, mrows, ct, kc, gy, &mut gk);
                for (r, &c) in lay.rmap.iter().enumerate() {
                    gd[c] += gk[r];
                }
                for j in 0..nlc {
                    let fj = lay.lmap[j];
                    let xj = &x[j * kc..(j + 1) * kc];
                    for (r, &c) in lay.rmap.iter().enumerate() {
                        let v = xj[r];
                        if fj > c {
                            hd[c * n + fj] += v;
                        } else if fj < c {
                            hd[fj * n + c] += v;
                        } else {
                            hd[c * n + c] += 2.0 * v;
                        }
                    }
                }
            }
        }
        {
            let _t4 = Tic::new("b:lin:rank");
            // C' (Y'Y) C = W CT', its lower triangle, in fixed bands of rows
            if mrows > 0 && kc > 0 {
                let ct: &[Real] = &lay.ct;
                let wz: &[Real] = wz;
                // (bands of about the same area of the triangle: twelve, so that six or eight threads all have work,
                //  four for a smaller K, one for a small K; an entry does not depend on the band it is computed in)
                let nb = if kc >= 192 { 12 } else if kc >= 64 { 4 } else { 1 };
                let edge = |b: usize| if b >= nb { kc } else { (kc as Real * (b as Real / nb as Real).sqrt()).round() as usize };
                let bands: Vec<Vec<Real>> = (0..nb)
                    .into_par_iter()
                    .map(|b| {
                        let (i0, i1) = (edge(b), edge(b + 1));
                        let mut c = vec![0.0; (i1 - i0) * kc];
                        lower_rows_nt(kc, mrows, wz, kc, ct, kc, i0, i1, &mut c);
                        c
                    })
                    .collect();
                for (b, c) in bands.iter().enumerate() {
                    let (i0, i1) = (edge(b), edge(b + 1));
                    for j in 0..i1 {
                        let cj = lay.rmap[j] * n;
                        for i in i0.max(j)..i1 {
                            hd[cj + lay.rmap[i]] += c[j * (i1 - i0) + i - i0];
                        }
                    }
                }
            }
            // the upper triangle from the lower one (by tiles: the entries written, a column apart each, stay in the
            // cache with the ones read)
            const TB: usize = 32;
            let mut jb = 0;
            while jb < n {
                let je = (jb + TB).min(n);
                let mut ib = jb;
                while ib < n {
                    let ie = (ib + TB).min(n);
                    for j in jb..je {
                        for i in ib.max(j + 1)..ie {
                            hd[i * n + j] = hd[j * n + i];
                        }
                    }
                    ib = ie;
                }
                jb = je;
            }
        }
        (h, g)
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::config::Config;
    use crate::nav::{exp_r, Inertial};
    fn rnd(s: &mut u64) -> Real {
        *s = s.wrapping_mul(6364136223846793005).wrapping_add(1442695040888963407);
        ((*s >> 11) as Real) / ((1u64 << 53) as Real) - 0.5
    }
    /// the observation model of `reduce` against `obs_res`: residual, Jacobian on the point, blocks
    #[test]
    fn observation_blocks() {
        let mut s = 7u64;
        let mut v3 = |sc: Real| V3::new(sc * rnd(&mut s), sc * rnd(&mut s), sc * rnd(&mut s));
        for case in 0..8 {
            let mut cfg = Config::defaults();
            cfg.host = case % 2 == 1;
            let d = Data::default();
            let mut w = Win::new(&d, cfg, Inertial::new(9.81));
            w.cam.kb = case % 4 >= 2;
            w.cam.sigma = 0.3;
            for c in 0..2 {
                w.rc[c] = exp_r(&v3(0.3));
                w.tc[c] = v3(0.1);
            }
            if case >= 4 {
                w.cal_col = [0, 6, -1, -1, -1, -1, -1, -1];
                w.cal_t = [3, 9, -1, -1, -1, -1, -1, -1];
                w.n_cal = 12;
            }
            for i in 0..3 {
                let mut f = Fr { id: i, ..Default::default() };
                f.x.r = exp_r(&v3(0.2));
                f.x.p = v3(0.2);
                w.fr.push_back(f);
            }
            let mut p = Pt { ra: exp_r(&v3(0.2)), ca: v3(0.1), hcam: 1, hi: if cfg.host { 1 } else { -1 }, ..Default::default() };
            p.f = V3::new(0.05, -0.08, 0.3);
            let mut cf = CamFrames::default();
            cf.set(&w);
            for fi in 0..3 {
                for cm in 0..4 {
                    // (cm 2, 3: cameras 0, 1 with a direction weight, PHW2)
                    let cam = cm % 2;
                    let zz = v3(10.0);
                    let wm = if cm >= 2 { Some(Wm2::new(0.9, 0.35, -0.2, 0.15)) } else { None };
                    let o = Ob { id: 0, cam, z: V2::new(zz.x, zz.y), w: 1.3, gi: crate::calx::NOGZ, pi: crate::pls::NOPLS, rf: crate::timing::NORS, fid: -1, wm };
                    let lh = if cfg.host { Some(18) } else { None };
                    let lo = 12 + 6 * fi;
                    let lo = if cfg.host && fi == 1 { 18 } else { lo };
                    let (mut b1, mut b2) = (ObsBlks::new(), ObsBlks::new());
                    let (r1, j1, n1) = w.obs_blocks(&cf, fi, &o, &p, lo, lh, &mut b1).expect("in front");
                    let (r2, j2, n2) = w.obs_blocks_gen(fi, &o, &p, lo, lh, &mut b2).expect("in front");
                    assert!((n1 - n2).abs() < crate::tol(1e-11) * (1.0 + n2));
                    let rr = w.obs_fast_r(&cf, fi, &o, &p, lh.is_some()).unwrap();
                    assert_eq!(rr.norm(), n1);
                    assert!((r1 - r2).norm() < crate::tol(1e-11) * (1.0 + r2.norm()), "residual {} {}", r1, r2);
                    assert!((j1 - j2).norm() < crate::tol(1e-11) * (1.0 + j2.norm()), "jf");
                    assert_eq!(b1.n, b2.n);
                    for x in 0..b1.n {
                        assert_eq!((b1.b[x].o, b1.b[x].n), (b2.b[x].o, b2.b[x].n));
                        for i in 0..2 {
                            for q in 0..b1.b[x].n {
                                let (u, v) = (b1.b[x].j[i][q], b2.b[x].j[i][q]);
                                assert!((u - v).abs() < crate::tol(1e-10) * (1.0 + v.abs()), "case {} frame {} cam {} block {} ({}, {}): {} {}", case, fi, cam, x, i, q, u, v);
                            }
                        }
                    }
                    if w.cam.kb {
                        // four at a time: every lane (they hold the same observation here) gives the scalar model to
                        // rounding, and the norm for the cost is the same number with and without the Jacobians
                        w.fr[fi].obs.push(o);
                        let rf = [Ref { fi, oi: w.fr[fi].obs.len() - 1 }];
                        let (mut o4, mut o4c) = (Out4::new(), Out4::new());
                        w.obs4(&cf, &p, lh.is_some(), &rf, true, &mut o4);
                        w.obs4(&cf, &p, lh.is_some(), &rf, false, &mut o4c);
                        for l in 0..4 {
                            let mut b3 = ObsBlks::new();
                            let (r3, j3, n3) = w.obs4_get(&o4, l, &o, &p, lo, lh, &mut b3).expect("in front");
                            assert!(!o4.axis[l] && n3.to_bits() == o4c.n.0[l].to_bits());
                            assert!((n1 - n3).abs() < crate::tol(1e-12) * (1.0 + n1) && (r1 - r3).norm() < crate::tol(1e-12) * (1.0 + r1.norm()), "lane {}: {} {}", l, r1, r3);
                            assert!((j1 - j3).norm() < crate::tol(1e-12) * (1.0 + j1.norm()), "jf of lane {}", l);
                            assert_eq!(b1.n, b3.n);
                            for x in 0..b1.n {
                                assert_eq!((b1.b[x].o, b1.b[x].n), (b3.b[x].o, b3.b[x].n));
                                for i in 0..2 {
                                    for q in 0..b1.b[x].n {
                                        let (u, v) = (b1.b[x].j[i][q], b3.b[x].j[i][q]);
                                        assert!((u - v).abs() < crate::tol(1e-12) * (1.0 + u.abs()), "case {} frame {} cam {} lane {} block {} ({}, {}): {} {}", case, fi, cam, l, x, i, q, u, v);
                                    }
                                }
                            }
                        }
                        if cm >= 2 {
                            // (PHW2) lanes with and without a direction weight in one group of four: each lane as the
                            // scalar model of its own observation
                            let o0 = o.no_m();
                            w.fr[fi].obs.push(o0);
                            let n0 = w.fr[fi].obs.len();
                            let rf = [Ref { fi, oi: n0 - 1 }, Ref { fi, oi: n0 - 2 }];
                            let mut o4 = Out4::new();
                            w.obs4(&cf, &p, lh.is_some(), &rf, true, &mut o4);
                            for (l, ol) in [o0, o, o, o].iter().enumerate() {
                                let mut b0 = ObsBlks::new();
                                let (r0, j0, n0) = w.obs_blocks(&cf, fi, ol, &p, lo, lh, &mut b0).expect("in front");
                                let mut b3 = ObsBlks::new();
                                let (r3, j3, n3) = w.obs4_get(&o4, l, ol, &p, lo, lh, &mut b3).expect("in front");
                                assert!((n0 - n3).abs() < crate::tol(1e-12) * (1.0 + n0) && (r0 - r3).norm() < crate::tol(1e-12) * (1.0 + r0.norm()), "mixed lane {}: {} {}", l, r0, r3);
                                assert!((j0 - j3).norm() < crate::tol(1e-12) * (1.0 + j0.norm()), "jf of mixed lane {}", l);
                                for x in 0..b0.n {
                                    for i in 0..2 {
                                        for q in 0..b0.b[x].n {
                                            let (u, v) = (b0.b[x].j[i][q], b3.b[x].j[i][q]);
                                            assert!((u - v).abs() < crate::tol(1e-12) * (1.0 + u.abs()), "mixed lane {} block {}: {} {}", l, x, u, v);
                                        }
                                    }
                                }
                            }
                            // (with M: not the scalar observation's residual)
                            let (rs, _, _) = w.obs_blocks(&cf, fi, &o0, &p, lo, lh, &mut ObsBlks::new()).expect("in front");
                            assert!((rs - r1).norm() > 1e-6 * (1.0 + rs.norm()));
                        }
                    }
                }
            }
        }
    }
}
