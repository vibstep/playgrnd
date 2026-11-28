//! The point store resident on the device (GPU=1 with GPURES=1; kernels in ../gpu/cuda/est_store.cu and the store
//! variants of est_slide.cu). The rows of every point that has rows live on the device across frames (a slot per
//! point, `Pt::slot`); the host keeps of them only their number (`Pt::a` is an m x 0 shell, `Pt::d` empty: any host
//! code that would read the values fails at once instead of computing with stale numbers). The operations of the
//! slide on the rows run on the device: new rows from observations and their reduction (`ds_process`), new dense
//! columns (free: the columns behind K are kept zero), columns moved or removed (`map_cols`), the latents (Gram
//! matrix of their columns in double, rotation), the elimination of dense scalars (census, the one pass, the new rows
//! written in place). What comes to the host: the rows that leave the points for the dense block (its factorization
//! stays on the host), the counts of rows, the census of an elimination, the Gram matrix of the latent columns, the
//! rows of the few points whose host frame leaves (`rehost` runs on the host for them) and, for the points whose
//! value comes from their rows, those rows' 3 x 3 part. The solve takes its tables from the store (`gather`).
//!
//! GPURES=2 (verification): the host stays the master and every device operation runs as well, from the same state;
//! after each operation the device rows are compared with the host rows (largest difference relative to the largest
//! entry of the row, rows compared up to their sign; PROF=1 prints them as "PROFN res: ..."), then the device is set
//! to the host rows again, so that each operation is checked from the same start.
//!
//! Eligible configurations (else the host paths run): KB camera, points not lifted, no BODYCHART, MATMARG, LOGRHO,
//! RELIN, CHK, GAUGE, REHOST, states of calx.rs, covariance (simulation), GPUCHK; SEL=0; POL 0-2; the GPU solve.
use crate::Real;
use crate::brk::Brk;
use crate::mat::*;
use crate::nav::boxminus;
use crate::points::*;
use crate::prof::Tic;
use srif_gpu::{check, DBuf, Event, GpuError, HBuf, Stream};
use std::os::raw::{c_int, c_void};

extern "C" {
    fn gp_store_map_cols(a: *mut Real, m: *const i32, w: c_int, slots: *const i32, ns: c_int, map: *const i32, s: *mut c_void) -> c_int;
    fn gp_store_gram(a: *const Real, m: *const i32, w: c_int, slots: *const i32, ns: c_int, c0: c_int, l: c_int, p: *mut f64, out: *mut f64, s: *mut c_void) -> c_int;
    fn gp_store_gram_blocks(ns: c_int) -> c_int;
    fn gp_store_rot(a: *mut Real, m: *const i32, w: c_int, slots: *const i32, ns: c_int, c0: c_int, l: c_int, x: *const Real, s: *mut c_void) -> c_int;
    fn gp_store_gather(a: *const Real, m: *const i32, w: c_int, ld: c_int, k: c_int, slots: *const i32, zo: *const i32, np: c_int, rp: *mut Real, ct: *mut Real, s: *mut c_void) -> c_int;
    fn gp_store_get(a: *const Real, w: c_int, slots: *const i32, ns: c_int, out: *mut Real, s: *mut c_void) -> c_int;
    fn gp_store_put(a: *mut Real, m: *mut i32, w: c_int, slots: *const i32, ms: *const i32, ns: c_int, inp: *const Real, s: *mut c_void) -> c_int;
    fn gp_store_widen(a0: *const Real, w0: c_int, a1: *mut Real, w1: c_int, ld: c_int, k: c_int, nslot: c_int, s: *mut c_void) -> c_int;
    fn gp_store_ingest(g: *const IngArgs, s: *mut c_void) -> c_int;
    fn gp_store_values(a: *const Real, w: c_int, ld: c_int, k: c_int, slots: *const i32, ns: c_int, dl: *const Real, out: *mut Real, s: *mut c_void) -> c_int;
    fn gp_ing_sizes() -> c_int;
    fn gp_gram_dense_blocks(np: c_int, n: c_int) -> c_int;
    fn gp_store_rehost(a: *mut Real, m: *const i32, w: c_int, ld: c_int, k: c_int, np: c_int, ip: *const i32, rp: *const Real, dl: *const Real, s: *mut c_void) -> c_int;
    fn gp_gram_pend(pend: *const Real, ip: *const i32, out: *const i32, np: c_int, maxrows: c_int, n: c_int, off: *mut i32, cnt: *mut i32, comp: *mut Real, part: *mut f64, res: *mut f64, s: *mut c_void) -> c_int;
}

// table layouts of k_ingest (est_store.cu)
const FS_N: usize = 39;
const FT_N: usize = 2 * FS_N + 6;
const IW_N: usize = 94;
const II_N: usize = 10;
const IP_N: usize = 8;
const RP_N: usize = 18;
const IO_N: usize = 5;
/// observations of one point that one ingestion handles (more: the host path for that point)
const ING_MAXOBS: usize = 64;

#[repr(C)]
struct IngArgs {
    np: c_int,
    pad: c_int,
    ip: *const i32,
    rp: *const Real,
    oi: *const i32,
    of: *const Real,
    ft: *const Real,
    fi: *const i32,
    wc: *const Real,
    wi: *const i32,
    a: *mut Real,
    m: *mut i32,
    scr: *mut Real,
    pend: *mut Real,
    out: *mut i32,
}

fn fatal(e: GpuError) -> ! {
    eprintln!("GPU store: {}", e);
    std::process::exit(3);
}
trait OrDie<T> {
    fn or_die(self) -> T;
}
impl<T> OrDie<T> for Result<T, GpuError> {
    fn or_die(self) -> T {
        match self {
            Ok(v) => v,
            Err(e) => fatal(e),
        }
    }
}
fn ck(code: c_int, what: &str) {
    check(code, what).or_die();
}

/// the device side of the store
pub struct DStore {
    pub s: Stream,
    /// recorded after the last operation on the store (the solve's stream waits on it)
    pub ev: Event,
    /// the device is the master of the rows (GPURES=1); else (GPURES=2) the host is, and the device is checked
    pub on: bool,
    pub ld: usize,
    pub kcap: usize,
    pub w: usize,
    pub nslot: usize,
    free: Vec<i32>,
    pub a: DBuf<Real>,
    pub m: DBuf<i32>,
    // scratch on the device
    di: [DBuf<i32>; 4],
    dr: [DBuf<Real>; 7],
    dgp: DBuf<f64>,
    dgo: DBuf<f64>,
    /// (ingestion) results per point, offsets of the rows given up
    dout: DBuf<i32>,
    doff: DBuf<i32>,
    // pinned host buffers
    hi: [HBuf<i32>; 3],
    hr: [HBuf<Real>; 4],
    hg: HBuf<f64>,
}

impl DStore {
    pub fn new(ld: usize, k: usize, on: bool) -> DStore {
        assert_eq!(unsafe { gp_ing_sizes() } as usize, std::mem::size_of::<IngArgs>(), "IngArgs layout");
        let s = Stream::new().or_die();
        let ev = Event::new().or_die();
        let mut d = DStore {
            s,
            ev,
            on,
            ld,
            kcap: 0,
            w: 0,
            nslot: 0,
            free: Vec::new(),
            a: DBuf::new(),
            m: DBuf::new(),
            di: Default::default(),
            dr: Default::default(),
            dgp: DBuf::new(),
            dgo: DBuf::new(),
            dout: DBuf::new(),
            doff: DBuf::new(),
            hi: Default::default(),
            hr: Default::default(),
            hg: HBuf::default(),
        };
        d.ensure_cap(k);
        d.grow_slots(1024);
        d
    }
    fn h(&self) -> *mut c_void {
        self.s.handle()
    }
    /// room for K dense columns (the store is widened when K passes its capacity)
    pub fn ensure_cap(&mut self, k: usize) {
        if k <= self.kcap {
            return;
        }
        let kcap = ((k + 48).max(128) + 31) / 32 * 32;
        let w = self.ld + kcap + 1;
        let mut a = DBuf::<Real>::new();
        a.resize((3 * w * self.nslot).max(1)).or_die();
        if self.nslot > 0 {
            ck(unsafe { gp_store_widen(self.a.ptr(), self.w as c_int, a.mut_ptr(), w as c_int, self.ld as c_int, self.kcap as c_int, self.nslot as c_int, self.h()) }, "store widen");
        }
        self.s.sync().or_die();
        self.a = a;
        self.kcap = kcap;
        self.w = w;
        crate::prof::count("res: store capacity (dense columns)", kcap as Real);
    }
    fn grow_slots(&mut self, n: usize) {
        if n <= self.nslot {
            return;
        }
        let n = n.max(2 * self.nslot);
        let mut a = DBuf::<Real>::new();
        a.resize(3 * self.w * n).or_die();
        a.zero(0, 3 * self.w * n, &self.s).or_die();
        if self.nslot > 0 {
            a.copy_from(0, &self.a, 0, 3 * self.w * self.nslot, &self.s).or_die();
        }
        let mut m = DBuf::<i32>::new();
        m.resize(n).or_die();
        m.zero(0, n, &self.s).or_die();
        if self.nslot > 0 {
            m.copy_from(0, &self.m, 0, self.nslot, &self.s).or_die();
        }
        self.s.sync().or_die();
        for q in (self.nslot..n).rev() {
            self.free.push(q as i32);
        }
        self.a = a;
        self.m = m;
        self.nslot = n;
    }
    pub fn alloc(&mut self) -> i32 {
        if self.free.is_empty() {
            self.grow_slots(self.nslot + 1);
        }
        self.free.pop().unwrap()
    }
    pub fn release(&mut self, s: i32) {
        if s >= 0 {
            self.free.push(s);
        }
    }
    fn up_i(&mut self, b: usize, v: &[i32]) -> *const i32 {
        let d = &mut self.di[b];
        d.resize(v.len().max(1)).or_die();
        if !v.is_empty() {
            d.upload_at(0, v, &self.s).or_die();
        }
        d.ptr()
    }
    fn up_r(&mut self, b: usize, v: &[Real]) -> *const Real {
        let d = &mut self.dr[b];
        d.resize(v.len().max(1)).or_die();
        if !v.is_empty() {
            d.upload_at(0, v, &self.s).or_die();
        }
        d.ptr()
    }
    /// new[x] = old[map[x]] (-1: zero) on the columns before the rhs, for the rows in use of the slots
    pub fn map_cols(&mut self, slots: &[i32], map: &[i32]) {
        debug_assert_eq!(map.len(), self.w - 1);
        let ps = self.up_i(0, slots);
        let pm = self.up_i(1, map);
        ck(unsafe { gp_store_map_cols(self.a.mut_ptr(), self.m.ptr(), self.w as c_int, ps, slots.len() as c_int, pm, self.h()) }, "store map");
        self.ev.record(&self.s).or_die();
    }
    /// the identity map of the columns
    pub fn ident(&self) -> Vec<i32> {
        (0..self.w as i32 - 1).collect()
    }
    /// the rows of the slots (3 rows of W per slot, row-major), and their numbers of rows
    pub fn get(&mut self, slots: &[i32]) -> (Vec<Real>, Vec<i32>) {
        let n = slots.len();
        let w = self.w;
        if n == 0 {
            return (Vec::new(), Vec::new());
        }
        let ps = self.up_i(0, slots);
        self.dr[0].resize(3 * w * n).or_die();
        ck(unsafe { gp_store_get(self.a.ptr(), w as c_int, ps, n as c_int, self.dr[0].mut_ptr(), self.h()) }, "store get");
        self.hr[0].resize(3 * w * n).or_die();
        self.dr[0].download_at(0, &mut self.hr[0][..3 * w * n], &self.s).or_die();
        let mut ms = vec![0i32; self.nslot];
        self.m.download_at(0, &mut ms, &self.s).or_die();
        self.s.sync().or_die();
        (self.hr[0][..3 * w * n].to_vec(), slots.iter().map(|&s| ms[s as usize]).collect())
    }
    /// rows of the slots (as `get` gives them) and their numbers of rows into the store
    pub fn put(&mut self, slots: &[i32], ms: &[i32], data: &[Real]) {
        let n = slots.len();
        if n == 0 {
            return;
        }
        let ps = self.up_i(0, slots);
        let pm = self.up_i(1, ms);
        let pd = self.up_r(0, data);
        ck(unsafe { gp_store_put(self.a.mut_ptr(), self.m.mut_ptr(), self.w as c_int, ps, pm, n as c_int, pd, self.h()) }, "store put");
        self.ev.record(&self.s).or_die();
        self.s.sync().or_die();
    }
    /// the Gram matrix (double, symmetric) of the columns c0 .. c0+l-1 (store columns) over the rows in use
    pub fn gram(&mut self, slots: &[i32], c0: usize, l: usize) -> nalgebra::DMatrix<f64> {
        let ps = self.up_i(0, slots);
        let nb = unsafe { gp_store_gram_blocks(slots.len() as c_int) } as usize;
        self.dgp.resize((nb * l * l).max(1)).or_die();
        self.dgo.resize(l * l).or_die();
        ck(unsafe { gp_store_gram(self.a.ptr(), self.m.ptr(), self.w as c_int, ps, slots.len() as c_int, c0 as c_int, l as c_int, self.dgp.mut_ptr(), self.dgo.mut_ptr(), self.h()) }, "store gram");
        self.hg.resize(l * l).or_die();
        self.dgo.download_at(0, &mut self.hg[..l * l], &self.s).or_die();
        self.s.sync().or_die();
        let g = &self.hg;
        nalgebra::DMatrix::<f64>::from_fn(l, l, |i, j| if j <= i { g[i * l + j] } else { g[j * l + i] })
    }
    /// the columns c0 .. c0+l-1 of the rows in use times X (l x l)
    pub fn rot(&mut self, slots: &[i32], c0: usize, l: usize, x: &M) {
        let mut xr = vec![0.0 as Real; l * l];
        for q in 0..l {
            for j in 0..l {
                xr[q * l + j] = x[(q, j)];
            }
        }
        let ps = self.up_i(0, slots);
        let px = self.up_r(0, &xr);
        ck(unsafe { gp_store_rot(self.a.mut_ptr(), self.m.ptr(), self.w as c_int, ps, slots.len() as c_int, c0 as c_int, l as c_int, px, self.h()) }, "store rot");
        self.ev.record(&self.s).or_die();
    }
    /// the solve's tables from the store into rp (4 per prior row) and ct (K per prior row), device buffers, on the
    /// stream `st` (which waits for the store's last operation)
    #[allow(clippy::too_many_arguments)]
    pub fn gather(&mut self, slots: &[i32], zo: &[i32], k: usize, rp: &mut DBuf<Real>, ct: &mut DBuf<Real>, st: &Stream) {
        let ps = self.up_i(2, slots);
        let pz = self.up_i(3, zo);
        self.ev.record(&self.s).or_die();
        st.wait(&self.ev).or_die();
        ck(unsafe { gp_store_gather(self.a.ptr(), self.m.ptr(), self.w as c_int, self.ld as c_int, k as c_int, ps, pz, slots.len() as c_int, rp.mut_ptr(), ct.mut_ptr(), st.handle()) }, "store gather");
        // (the store is not changed before the solve has read it: the next change waits for the solve's stream)
    }
}

/// What an ingestion gives up to the dense block: the Gram matrix ([dense | rhs]' [dense | rhs], double) of the rows
/// the points gave up, and their number
pub struct Ingested {
    pub g: nalgebra::DMatrix<f64>,
    pub rows: usize,
}
impl Ingested {
    /// rows with the same Gram matrix: its upper triangular factor (semidefinite Cholesky in double: a pivot that is
    /// zero, or rounding of the entry it comes from, gives a zero row)
    pub fn rows(&self) -> M {
        let g = &self.g;
        let n = g.nrows();
        let mut r = nalgebra::DMatrix::<f64>::zeros(n, n);
        for j in 0..n {
            let mut d = g[(j, j)];
            for i in 0..j {
                d -= r[(i, j)] * r[(i, j)];
            }
            if !(g[(j, j)] > 0.0) || !(d > 1e-13 * g[(j, j)]) {
                continue;
            }
            let rjj = d.sqrt();
            r[(j, j)] = rjj;
            for c in j + 1..n {
                let mut s = g[(j, c)];
                for i in 0..j {
                    s -= r[(i, j)] * r[(i, c)];
                }
                r[(j, c)] = s / rjj;
            }
        }
        let keep: Vec<usize> = (0..n).filter(|&j| r[(j, j)] != 0.0).collect();
        M::from_fn(keep.len(), n, |i, j| r[(keep[i], j)] as Real)
    }
}

/// the frame table of k_ingest for frame f: [x part | lin part | boxminus(x, lin)[0..6]]
fn frame_tab(w: &Win, f: &Fr, o: &mut [Real]) {
    for (part, x) in [(0usize, &f.x), (FS_N, &f.lin)] {
        let xrt = x.r.transpose();
        for c in 0..3 {
            let a = w.rc[c].transpose() * xrt;
            for i in 0..3 {
                for j in 0..3 {
                    o[part + 9 * c + 3 * i + j] = a[(i, j)];
                }
            }
        }
        o[part + 27..part + 30].copy_from_slice(x.p.as_slice());
        o[part + 30..part + 39].copy_from_slice(x.r.as_slice());
    }
    let df = boxminus(&f.x, &f.lin);
    o[2 * FS_N..2 * FS_N + 6].copy_from_slice(&df.as_slice()[..6]);
}

impl Brk {
    /// the store, when the device is the master of the rows
    pub fn ds_on(&self) -> bool {
        self.ds.as_ref().map_or(false, |d| d.on)
    }
    /// the store is active (master or checked)
    pub fn ds_act(&self) -> bool {
        self.ds.is_some()
    }
    /// GPURES: can this configuration keep the rows on the device (see the head of the file)
    pub fn ds_setup(&mut self) {
        // (default with the GPU solve and slide: GPURES=1; GPURES=0 the rows on the host, as before)
        let mode = crate::config::env("GPURES", 1.0) as i32;
        if mode <= 0 || !crate::gpu::stage("solve") || !crate::gpu::stage("slide") {
            return;
        }
        let c = &self.w.cfg;
        let ok = self.w.cam.kb
            && !c.lift
            && !c.body_chart
            && !c.mat_marg
            && !c.log_rho
            && c.relin == 0
            && !c.chk
            && c.gauge == 0
            && !c.rehost_every
            && c.sel == 0
            && (0..=2).contains(&c.pol)
            && self.w.x.nk == 0
            && !self.w.x.imu_on()
            && !self.want_cov
            && self.w.truth.is_none()
            && !crate::gpu::check()
            && self.w.ld == 3;
        if !ok {
            eprintln!("GPURES: this configuration keeps the rows on the host (see dstore.rs)");
            return;
        }
        self.ds = Some(Box::new(DStore::new(self.w.ld, self.w.k.max(64), mode == 1)));
        eprintln!("GPURES={}: the rows of the points {} on the device", mode, if mode == 1 { "live" } else { "are checked" });
    }
    /// slots of the points with rows (in the order of the identifiers)
    pub fn ds_used(&self) -> Vec<i32> {
        self.pt.values().filter(|p| p.slot >= 0 && p.a.nrows() > 0).map(|p| p.slot).collect()
    }
    /// a point without rows gives its slot back
    pub fn ds_release(&mut self, p: &mut Pt) {
        if let Some(ds) = self.ds.as_mut() {
            ds.release(p.slot);
        }
        p.slot = -1;
    }
    /// the rows of these points from the device into the host (`Pt::a`, `Pt::d` with their values)
    pub fn ds_pull(&mut self, ids: &[i32]) {
        let (k, ld) = (self.w.k, self.w.ld);
        let ds = self.ds.as_mut().unwrap();
        let w = ds.w;
        let slots: Vec<i32> = ids.iter().map(|id| self.pt[id].slot).filter(|&s| s >= 0).collect();
        let (data, ms) = ds.get(&slots);
        let mut q = 0;
        for id in ids {
            let p = self.pt.get_mut(id).unwrap();
            if p.slot < 0 {
                continue;
            }
            let m = ms[q] as usize;
            let b = &data[q * 3 * w..(q + 1) * 3 * w];
            p.a = M::from_fn(m, ld + k, |r, c| b[r * w + c]);
            p.d = V::from_fn(m, |r, _| b[r * w + w - 1]);
            q += 1;
        }
    }
    /// the rows of these points (with their values on the host) to the device; on the master device the host keeps
    /// the shells again. A point without rows gives its slot back; one with rows and no slot gets one.
    pub fn ds_push(&mut self, ids: &[i32]) {
        let (k, ld) = (self.w.k, self.w.ld);
        let on = self.ds_on();
        let mut slots = Vec::new();
        let mut ms = Vec::new();
        let mut data: Vec<Real> = Vec::new();
        let ds = self.ds.as_mut().unwrap();
        ds.ensure_cap(k);
        let w = ds.w;
        for id in ids {
            let p = self.pt.get_mut(id).unwrap();
            let m = p.a.nrows();
            if m == 0 {
                ds.release(p.slot);
                p.slot = -1;
                continue;
            }
            assert!(m <= 3 && p.a.ncols() == ld + k, "ds_push: rows of a point not reduced ({} x {})", m, p.a.ncols());
            if p.slot < 0 {
                p.slot = ds.alloc();
            }
            let o = data.len();
            data.resize(o + 3 * w, 0.0);
            for r in 0..m {
                for c in 0..ld + k {
                    data[o + r * w + c] = p.a[(r, c)];
                }
                data[o + r * w + w - 1] = p.d[r];
            }
            slots.push(p.slot);
            ms.push(m as i32);
            if on {
                p.a = M::zeros(m, 0);
                p.d = V::zeros(0);
            }
        }
        ds.put(&slots, &ms, &data);
    }
    pub fn ds_pull_all(&mut self) {
        let ids: Vec<i32> = self.pt.iter().filter(|(_, p)| p.slot >= 0 && p.a.nrows() > 0).map(|(id, _)| *id).collect();
        self.ds_pull(&ids);
    }
    pub fn ds_push_all(&mut self) {
        let ids: Vec<i32> = self.pt.iter().filter(|(_, p)| p.slot >= 0 || p.a.nrows() > 0).map(|(id, _)| *id).collect();
        self.ds_push(&ids);
    }
    /// (GPURES=2) the device rows of all the points with rows against the host's, then the device set to the host's
    pub fn ds_check(&mut self, tag: &'static str) {
        let (k, ld) = (self.w.k, self.w.ld);
        let ids: Vec<i32> = self.pt.iter().filter(|(_, p)| p.slot >= 0 && p.a.nrows() > 0).map(|(id, _)| *id).collect();
        let slots: Vec<i32> = ids.iter().map(|id| self.pt[id].slot).collect();
        let ds = self.ds.as_mut().unwrap();
        let w = ds.w;
        let (data, ms) = ds.get(&slots);
        let (mut worst, mut nbad) = (0.0 as Real, 0usize);
        for (q, id) in ids.iter().enumerate() {
            let p = &self.pt[id];
            let m = p.a.nrows();
            if ms[q] as usize != m {
                nbad += 1;
                continue;
            }
            let b = &data[q * 3 * w..(q + 1) * 3 * w];
            for r in 0..m {
                let hv: Vec<Real> = (0..ld + k).map(|c| p.a[(r, c)]).chain(std::iter::once(p.d[r])).collect();
                let dv: Vec<Real> = (0..ld + k).map(|c| b[r * w + c]).chain(std::iter::once(b[r * w + w - 1])).collect();
                let dot: Real = hv.iter().zip(&dv).map(|(x, y)| x * y).sum();
                let sg = if dot < 0.0 { -1.0 } else { 1.0 };
                let scale = hv.iter().fold(0.0 as Real, |a, x| a.max(x.abs())).max(crate::prec!(1e-300, 1e-30));
                let e = hv.iter().zip(&dv).fold(0.0 as Real, |a, (x, y)| a.max((x - sg * y).abs())) / scale;
                worst = worst.max(e);
            }
            // (and the columns behind K: zero)
            for r in 0..m {
                for c in ld + k..w - 1 {
                    if b[r * w + c] != 0.0 {
                        nbad += 1;
                    }
                }
            }
        }
        crate::prof::count(tag, worst);
        if nbad > 0 {
            crate::prof::count("res: chk points whose row count or tail differs", nbad as Real);
        }
        self.ds_push_all();
    }

    /// The dense columns move: new[x] = old[map[x]] on the dense columns (map over K entries, -1: zero; the
    /// columns behind it are zero)
    pub fn ds_map_dense(&mut self, map: &[i32]) {
        let ld = self.w.ld;
        let slots = self.ds_used();
        let ds = self.ds.as_mut().unwrap();
        let mut mp = ds.ident();
        for x in ld..mp.len() {
            mp[x] = -1;
        }
        for (x, &o) in map.iter().enumerate() {
            mp[ld + x] = if o >= 0 { ld as i32 + o } else { -1 };
        }
        ds.map_cols(&slots, &mp);
    }

    /// the rows of the points that change host (`Win::rehost_geo` gave per point [slot, columns] and the 60 numbers)
    pub fn ds_rehost(&mut self, ip: &[i32], rp: &[Real], dl: &V) {
        let n = ip.len() / 4;
        if n == 0 {
            return;
        }
        let (k, ld) = (self.w.k, self.w.ld);
        let ds = self.ds.as_mut().unwrap();
        let pi = ds.up_i(0, ip);
        let pr = ds.up_r(0, rp);
        let pd = ds.up_r(1, dl.as_slice());
        ck(unsafe { gp_store_rehost(ds.a.mut_ptr(), ds.m.ptr(), ds.w as c_int, ld as c_int, k as c_int, n as c_int, pi, pr, pd, ds.h()) }, "store rehost");
        ds.ev.record(&ds.s).or_die();
    }
    /// The values of the points whose value comes from their rows (no raw observations, 3 rows): their 3 x 3 part and
    /// d - C dl, into `Pt::rkv` (master device; the host computes them from its rows otherwise)
    pub fn ds_values(&mut self) {
        for p in self.pt.values_mut() {
            p.rkv_ok = false;
        }
        if !self.ds_on() {
            return;
        }
        let _t = Tic::new("g:res:values");
        let (k, ld) = (self.w.k, self.w.ld);
        let ids: Vec<i32> = self.pt.iter().filter(|(_, p)| p.refs.is_empty() && p.a.nrows() == 3 && p.slot >= 0).map(|(id, _)| *id).collect();
        if ids.is_empty() {
            return;
        }
        let slots: Vec<i32> = ids.iter().map(|id| self.pt[id].slot).collect();
        let dl = self.w.dense_delta();
        let ds = self.ds.as_mut().unwrap();
        let ps = ds.up_i(0, &slots);
        let pd = ds.up_r(0, dl.as_slice());
        let n = slots.len();
        ds.dr[1].resize(12 * n).or_die();
        ck(unsafe { gp_store_values(ds.a.ptr(), ds.w as c_int, ld as c_int, k as c_int, ps, n as c_int, pd, ds.dr[1].mut_ptr(), ds.h()) }, "store values");
        ds.hr[1].resize(12 * n).or_die();
        ds.dr[1].download_at(0, &mut ds.hr[1][..12 * n], &ds.s).or_die();
        ds.s.sync().or_die();
        for (q, id) in ids.iter().enumerate() {
            let p = self.pt.get_mut(id).unwrap();
            p.rkv.copy_from_slice(&ds.hr[1][12 * q..12 * q + 12]);
            p.rkv_ok = true;
        }
    }

    /// `process_points` on the device for these points (call after `ensure_blk` of their hosts): the wanted raw
    /// observations become rows (residual at the estimates, Jacobians at the linearization points), each point is
    /// reduced on its columns, and the rows it gives up are returned ([dense | rhs], in the order of the points) for
    /// the dense block. The observations used are marked (id -1) by the caller's rule: here every wanted one.
    /// Returns None when a point has more wanted observations than one ingestion takes (the host path then runs).
    pub fn ds_process(&mut self, ids: &[i32], wanted: &dyn Fn(&Ref) -> bool) -> Option<(Ingested, Vec<Ref>, [i64; 3])> {
        let _t = Tic::new("g:res:ingest");
        let (k, ld) = (self.w.k, self.w.ld);
        let cfg = self.w.cfg;
        // the jobs
        let mut ip: Vec<i32> = Vec::with_capacity(IP_N * ids.len());
        let mut rp: Vec<Real> = Vec::with_capacity(RP_N * ids.len());
        let (mut oi, mut of): (Vec<i32>, Vec<Real>) = (Vec::new(), Vec::new());
        let mut used: Vec<Ref> = Vec::new();
        let mut jobs: Vec<i32> = Vec::new(); // ids of the points with observations
        let (mut scr, mut pend) = (0usize, 0usize);
        for id in ids {
            let p = &self.pt[id];
            let o0 = oi.len() / 2;
            let mut n = 0;
            for rf in &p.refs {
                if wanted(rf) {
                    let o = &self.w.fr[rf.fi].obs[rf.oi];
                    oi.extend_from_slice(&[rf.fi as i32, o.cam as i32]);
                    of.extend_from_slice(&[o.z[0], o.z[1], o.w]);
                    used.push(*rf);
                    n += 1;
                }
            }
            if n == 0 {
                continue;
            }
            if n > ING_MAXOBS {
                return None;
            }
            jobs.push(*id);
            let m0 = p.a.nrows();
            ip.extend_from_slice(&[-1, m0 as i32, o0 as i32, (o0 + n) as i32, p.hi, p.hcam as i32, scr as i32, pend as i32]);
            scr += m0 + 2 * n;
            pend += m0 + 2 * n;
        }
        // slots and linearization points of the points that get their first rows
        for (q, id) in jobs.iter().enumerate() {
            let p = self.pt.get_mut(id).unwrap();
            if p.a.nrows() == 0 {
                let pf = p.f;
                self.w.set_lin(p, &pf);
            }
            if p.slot < 0 {
                p.slot = self.ds.as_mut().unwrap().alloc();
            }
            ip[IP_N * q] = p.slot;
            rp.extend_from_slice(p.f.as_slice());
            rp.extend_from_slice(p.lin.as_slice());
            rp.extend_from_slice(p.ra.as_slice());
            rp.extend_from_slice(p.ca.as_slice());
        }
        let np = jobs.len();
        if np == 0 {
            return Some((Ingested { g: nalgebra::DMatrix::<f64>::zeros(k + 1, k + 1), rows: 0 }, used, [0; 3]));
        }
        // frames and window
        let w = &self.w;
        let nf = w.fr.len();
        let mut ft = vec![0.0 as Real; FT_N * nf];
        let mut fi = vec![0i32; 2 * nf];
        for (i, f) in w.fr.iter().enumerate() {
            frame_tab(w, f, &mut ft[FT_N * i..FT_N * (i + 1)]);
            fi[2 * i] = f.col as i32;
            fi[2 * i + 1] = f.blk as i32;
        }
        let mut wc = [0.0 as Real; IW_N];
        for c in 0..3 {
            let rct = w.rc[c].transpose();
            let tcc = rct * w.tc[c];
            let cd = w.cal_delta(c);
            for i in 0..3 {
                for j in 0..3 {
                    wc[9 * c + 3 * i + j] = rct[(i, j)];
                    wc[36 + 9 * c + 3 * i + j] = w.rc[c][(i, j)];
                }
                wc[27 + 3 * c + i] = tcc[i];
                wc[63 + 3 * c + i] = w.tc[c][i];
                wc[72 + 3 * c + i] = cd[i];
                wc[81 + 3 * c + i] = w.tc[c][i] - w.tc0[c][i];
            }
        }
        wc[90] = w.cam.sigma;
        wc[91] = cfg.gate;
        wc[92] = cfg.huber;
        wc[93] = crate::prec!(1e-11, 1e-5);
        let ds = self.ds.as_mut().unwrap();
        ds.ensure_cap(k);
        let wi = [w.cal_col[0], w.cal_col[1], w.cal_col[2], w.cal_t[0], w.cal_t[1], w.cal_t[2], cfg.fej as i32, ld as i32, k as i32, ds.w as i32];
        debug_assert_eq!(wi.len(), II_N);
        let wd = ds.w;
        let pip = ds.up_i(0, &ip);
        let poi = ds.up_i(1, &oi);
        let pfi = ds.up_i(2, &fi);
        let pwi = ds.up_i(3, &wi);
        let prp = ds.up_r(0, &rp);
        let pof = ds.up_r(1, &of);
        let pft = ds.up_r(2, &ft);
        let pwc = ds.up_r(3, &wc);
        ds.dr[4].resize((scr * wd).max(1)).or_die();
        ds.dr[5].resize((pend * (k + 1)).max(1)).or_die();
        ds.dout.resize(IO_N * np).or_die();
        let args = IngArgs {
            np: np as c_int,
            pad: 0,
            ip: pip,
            rp: prp,
            oi: poi,
            of: pof,
            ft: pft,
            fi: pfi,
            wc: pwc,
            wi: pwi,
            a: ds.a.mut_ptr(),
            m: ds.m.mut_ptr(),
            scr: ds.dr[4].mut_ptr(),
            pend: ds.dr[5].mut_ptr(),
            out: ds.dout.mut_ptr(),
        };
        ck(unsafe { gp_store_ingest(&args, ds.h()) }, "store ingest");
        ds.ev.record(&ds.s).or_die();
        // the rows given up, as their Gram matrix (double)
        let n1 = k + 1;
        let nb = unsafe { gp_gram_dense_blocks(pend as c_int, n1 as c_int) } as usize;
        ds.dgp.resize((nb * n1 * n1).max(1)).or_die();
        ds.dgo.resize(n1 * n1).or_die();
        ds.doff.resize(np + 1).or_die();
        ds.dr[6].resize((pend * n1).max(1)).or_die();
        ck(unsafe { gp_gram_pend(ds.dr[5].ptr(), pip, ds.dout.ptr(), np as c_int, pend as c_int, n1 as c_int, ds.doff.mut_ptr(), ds.doff.mut_ptr().add(np), ds.dr[6].mut_ptr(), ds.dgp.mut_ptr(), ds.dgo.mut_ptr(), ds.h()) }, "store gram (dense rows)");
        ds.hi[0].resize(IO_N * np).or_die();
        ds.dout.download_at(0, &mut ds.hi[0][..IO_N * np], &ds.s).or_die();
        ds.hg.resize(n1 * n1).or_die();
        ds.dgo.download_at(0, &mut ds.hg[..n1 * n1], &ds.s).or_die();
        {
            let _tw = Tic::new("g:res:wait");
            ds.s.sync().or_die();
        }
        let hg = &ds.hg;
        let gm = nalgebra::DMatrix::<f64>::from_fn(n1, n1, |i, j| if j <= i { hg[i * n1 + j] } else { hg[j * n1 + i] });
        // results: counters, row counts
        let mut np_rows = 0usize;
        for q in 0..np {
            np_rows += ds.hi[0][IO_N * q + 4] as usize;
        }
        let on = ds.on;
        let mut freed = Vec::new();
        let mut cnt = [0i64; 3];
        for (q, id) in jobs.iter().enumerate() {
            let o = &ds.hi[0][IO_N * q..IO_N * (q + 1)];
            cnt[0] += o[1] as i64;
            cnt[1] += o[2] as i64;
            cnt[2] += o[3] as i64;
            let m = o[0] as usize;
            let p = self.pt.get_mut(id).unwrap();
            if on {
                p.a = M::zeros(m, 0);
                p.d = V::zeros(0);
            }
            if m == 0 && on {
                freed.push(p.slot);
                p.slot = -1;
            }
        }
        for s in freed {
            ds.release(s);
        }
        Some((Ingested { g: gm, rows: np_rows }, used, cnt))
    }

    /// The latents on the device (`compress_latents` with the rows on the device): the whitening and the coupling of
    /// the latents to the points both come from the Gram matrix G of the points' rows on the latent columns (in
    /// double): Rall' Rall = Rx_l' Rx_l + G + 1e-12 I (Rall: the triangular factor of [dense block; points; 1e-6 I] on
    /// those columns, up to the signs of its rows, which change nothing below) and, for SEL=0, the coupling
    /// Rall^-T G Rall^-1. Then as on the host: eigenvectors, X = Rall^-1 W, the dense block and the rows of the points
    /// rotated (the points on the device), and the weakest directions eliminated.
    pub fn compress_latents_dev(&mut self) {
        let (rmax, pol) = (self.w.cfg.rmax, self.w.cfg.pol);
        let (c0, l, k, ld) = (self.w.n_cal, self.w.n_lat, self.w.k, self.w.ld);
        let _tq = Tic::new("b:lat:qr");
        let slots = self.ds_used();
        let g = self.ds.as_mut().unwrap().gram(&slots, ld + c0, l);
        let rxl = nalgebra::DMatrix::<f64>::from_fn(k, l, |i, j| self.rx[(i, c0 + j)] as f64);
        let mut hall = rxl.tr_mul(&rxl) + &g;
        for a in 0..l {
            hall[(a, a)] += 1e-12;
        }
        let rall = match nalgebra::Cholesky::new(hall) {
            Some(c) => c.l().transpose(),
            None => {
                // (not positive definite in double: the host path, from the rows)
                drop(_tq);
                self.ds_pull_all();
                self.ds.as_mut().unwrap().on = false;
                self.compress_latents();
                self.ds.as_mut().unwrap().on = true;
                self.ds_push_all();
                crate::prof::count("res: latents on the host (whitening not positive definite)", 1.0);
                return;
            }
        };
        drop(_tq);
        let _ts = Tic::new("b:lat:sel");
        // MM = Rall^-T G Rall^-1
        let c = rall.tr_solve_upper_triangular(&g).unwrap();
        let mm = rall.tr_solve_upper_triangular(&c.transpose()).unwrap();
        let mm = 0.5 * (&mm + mm.transpose());
        drop(_ts);
        let _te = Tic::new("b:lat:eig");
        let es = nalgebra::SymmetricEigen::new(mm);
        let mut idx: Vec<usize> = (0..l).collect();
        idx.sort_by(|&i, &j| es.eigenvalues[j].partial_cmp(&es.eigenvalues[i]).unwrap_or(std::cmp::Ordering::Equal));
        drop(_te);
        let _tr = Tic::new("b:lat:rot");
        // strongest first
        let mut wm = nalgebra::DMatrix::<f64>::zeros(l, l);
        let (mut all, mut kept) = (0.0f64, 0.0f64);
        for (a, &i) in idx.iter().enumerate() {
            wm.column_mut(a).copy_from(&es.eigenvectors.column(i));
            all += es.eigenvalues[i].max(0.0);
            if a < rmax {
                kept += es.eigenvalues[i].max(0.0);
            }
        }
        self.st.lat_all += all;
        self.st.lat_kept += kept;
        let x = rall.solve_upper_triangular(&wm).unwrap();
        let rl = rxl * &x;
        for i in 0..k {
            for j in 0..l {
                self.rx[(i, c0 + j)] = rl[(i, j)] as Real;
            }
        }
        let xr = M::from_fn(l, l, |i, j| x[(i, j)] as Real);
        self.ds.as_mut().unwrap().rot(&slots, ld + c0, l, &xr);
        let lv = nalgebra::DVector::<f64>::from_fn(l, |i, _| self.w.lat_val[i] as f64);
        let lvn = wm.transpose() * (&rall * lv);
        self.w.lat_val = V::from_fn(l, |i, _| lvn[i] as Real);
        drop(_tr);
        if pol == 2 {
            self.elim_block_known(c0 + rmax, l - rmax, 1);
        } else {
            self.elim_scalars(&(c0 + rmax..c0 + l).collect::<Vec<usize>>(), 1);
        }
        self.w.lat_val = V::from_fn(rmax, |i, _| self.w.lat_val[i]);
        self.w.n_lat = rmax;
    }

    /// `elim_scalars_block` for the points (census, the one pass, the new rows in place) with the rows on the device;
    /// `s` the dense block triangularized with the eliminated columns in front. None: the pass is void (nothing
    /// changed).
    pub fn ds_elim(&mut self, s: &M, ecols: &[usize], is_e: &[bool], known_pol: bool) -> Option<(Vec<(Real, Real)>, Vec<usize>)> {
        let (k, ld, pol) = (self.w.k, self.w.ld, self.w.cfg.pol);
        let mut slots = Vec::new();
        let mut psk = Vec::new();
        for (id, p) in self.pt.iter() {
            if p.slot >= 0 && p.a.nrows() > 0 {
                slots.push(p.slot);
                psk.push(known_pol && self.ph.is_dorm(*id));
            }
        }
        let ds = self.ds.as_mut().unwrap();
        crate::gslide::elim_store(ds, &slots, &psk, ecols, is_e, k, ld, pol, known_pol, s)
    }
}
