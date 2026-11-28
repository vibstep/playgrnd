//! The solve on the GPU (GPU=1, stage "solve"; kernels in ../gpu/cuda/est_solve.cu): `linearize`, `cost` and the
//! step of the points of `optimize` for the active points. What stays on the CPU: the layout (which columns a point
//! involves; the matrix CT is built there and uploaded once per solve), the inertial factors (their integrations run
//! while the device works), the scatter of the downloaded pieces into H, the dense solve (Ldlt: the factorization of
//! the CPU, so that the step is computed the same way; `GPUCHOL=1`: cuSOLVER Cholesky on the device instead, an
//! experiment), the bookkeeping.
//!
//! Per solve: upload of the tables (points, prior rows, observations, CT); per linearization or cost: upload of the
//! estimates (frames, points, the dense deviation), kernels, download of what the CPU needs (H's pieces, per point
//! Minv, bp, cost, sigma of rho; after a step the new points). Conditions (else the CPU solve runs): KB camera, no
//! lifted points, no BODYCHART, no MATMARG, no covariance wanted, no states of calx.rs (CAL i0 i1 gm am td ta).
use crate::Real;
use crate::brk::Brk;
/// bytes of a scalar (the transfer counters)
const RB: f64 = std::mem::size_of::<Real>() as f64;
use crate::linearize::Solve;
use crate::mat::*;
use crate::points::*;
use crate::prof::Tic;
use rayon::prelude::*;
use srif_gpu::est::{self, Blas, Solver, Tabs, FR_N, PF_N, PI_N, PO_N, WC_N};
use srif_gpu::{DBuf, Event, HBuf, Stream};

#[derive(Default)]
struct HostTabs {
    pi: Vec<i32>,
    pf: Vec<Real>,
    rp: Vec<Real>,
    grp: Vec<i32>,
    oi: Vec<i32>,
    of: Vec<Real>,
    cls: Vec<i32>,
    cho: Vec<i32>,
    cmap: Vec<i32>,
    /// (GPURES=1) the slots of the points with prior rows, in the order of the solve, and their first prior row
    gslot: Vec<i32>,
    gzo: Vec<i32>,
}

/// device state of the solve
pub struct GSolve {
    s: Stream,
    blas: Blas,
    solver: Option<Solver>,
    ev: [Event; 4],
    /// the layout of this solve is on the device and the solve is eligible
    pub ok: bool,
    np: usize,
    kc: usize,
    nlc: usize,
    mrows: usize,
    ncls: usize,
    nlmax: usize,
    nf: usize,
    /// GPUBLAS=1: the two tall products by cuBLAS (gemm, syrkx) instead of the split kernel
    cublas_products: bool,
    pws: DBuf<Real>,
    h: HostTabs,
    // tables
    pi: DBuf<i32>,
    pf: DBuf<Real>,
    f: DBuf<Real>,
    rp: DBuf<Real>,
    grp: DBuf<i32>,
    oi: DBuf<i32>,
    of: DBuf<Real>,
    fr: DBuf<Real>,
    wc: DBuf<Real>,
    wi: DBuf<i32>,
    ct: DBuf<Real>,
    cdl: DBuf<Real>,
    dlc: DBuf<Real>,
    cls: DBuf<i32>,
    cho: DBuf<i32>,
    cmap: DBuf<i32>,
    // results
    u: DBuf<Real>,
    po: DBuf<Real>,
    lh: DBuf<Real>,
    lg: DBuf<Real>,
    hm: DBuf<Real>,
    xct: DBuf<Real>,
    wz: DBuf<Real>,
    gy: DBuf<Real>,
    ch: DBuf<Real>,
    cg: DBuf<Real>,
    hl: DBuf<Real>,
    gl: DBuf<Real>,
    x: DBuf<Real>,
    hw: DBuf<Real>,
    gk: DBuf<Real>,
    c0: DBuf<Real>,
    ds: DBuf<Real>,
    // pinned host copies
    hf: HBuf<Real>,
    hfr: HBuf<Real>,
    hdl: HBuf<Real>,
    hpo: HBuf<Real>,
    hhl: HBuf<Real>,
    hgl: HBuf<Real>,
    hx: HBuf<Real>,
    hhw: HBuf<Real>,
    hgk: HBuf<Real>,
    hc0: HBuf<Real>,
    // (GPUCHOL) the system on the device
    hsys: DBuf<Real>,
    bsys: DBuf<Real>,
    hh: HBuf<Real>,
    /// bytes moved per direction and milliseconds of the device spent in transfers (events)
    pub up_bytes: f64,
    pub down_bytes: f64,
}

/// GPUMIX (default 1 in single precision, 0 in double): the normal equations of the GPU solve accumulated in double
pub fn mixed() -> bool {
    static X: std::sync::OnceLock<bool> = std::sync::OnceLock::new();
    *X.get_or_init(|| crate::config::env("GPUMIX", if crate::SINGLE { 1.0 } else { 0.0 }) > 0.0)
}

fn gerr(e: srif_gpu::GpuError) -> ! {
    eprintln!("GPU solve: {}", e);
    std::process::exit(3);
}

/// ms between two recorded events, added to stage `name` of the profile (device time)
fn ev_add(a: &Event, b: &Event, name: &'static str) {
    if crate::prof::enabled() {
        if let Ok(ms) = b.since(a) {
            crate::prof::add(name, ms as f64 * 1e-3);
        }
    }
}

impl GSolve {
    pub fn new() -> GSolve {
        let s = Stream::new().unwrap_or_else(|e| gerr(e));
        let blas = Blas::new(&s).unwrap_or_else(|e| gerr(e));
        let solver = if crate::config::env_set("GPUCHOL") { Some(Solver::new(&s).unwrap_or_else(|e| gerr(e))) } else { None };
        let ev = [Event::new().unwrap(), Event::new().unwrap(), Event::new().unwrap(), Event::new().unwrap()];
        GSolve {
            s,
            blas,
            solver,
            ev,
            ok: false,
            np: 0,
            kc: 0,
            nlc: 0,
            mrows: 0,
            ncls: 0,
            nlmax: 0,
            nf: 0,
            cublas_products: crate::config::env_set("GPUBLAS"),
            pws: DBuf::new(),
            h: HostTabs::default(),
            pi: DBuf::new(),
            pf: DBuf::new(),
            f: DBuf::new(),
            rp: DBuf::new(),
            grp: DBuf::new(),
            oi: DBuf::new(),
            of: DBuf::new(),
            fr: DBuf::new(),
            wc: DBuf::new(),
            wi: DBuf::new(),
            ct: DBuf::new(),
            cdl: DBuf::new(),
            dlc: DBuf::new(),
            cls: DBuf::new(),
            cho: DBuf::new(),
            cmap: DBuf::new(),
            u: DBuf::new(),
            po: DBuf::new(),
            lh: DBuf::new(),
            lg: DBuf::new(),
            hm: DBuf::new(),
            xct: DBuf::new(),
            wz: DBuf::new(),
            gy: DBuf::new(),
            ch: DBuf::new(),
            cg: DBuf::new(),
            hl: DBuf::new(),
            gl: DBuf::new(),
            x: DBuf::new(),
            hw: DBuf::new(),
            gk: DBuf::new(),
            c0: DBuf::new(),
            ds: DBuf::new(),
            hf: HBuf::default(),
            hfr: HBuf::default(),
            hdl: HBuf::default(),
            hpo: HBuf::default(),
            hhl: HBuf::default(),
            hgl: HBuf::default(),
            hx: HBuf::default(),
            hhw: HBuf::default(),
            hgk: HBuf::default(),
            hc0: HBuf::default(),
            hsys: DBuf::new(),
            bsys: DBuf::new(),
            hh: HBuf::default(),
            up_bytes: 0.0,
            down_bytes: 0.0,
        }
    }
    fn tabs(&self) -> Tabs {
        Tabs {
            np: self.np as i32,
            kc: self.kc as i32,
            nlc: self.nlc as i32,
            nf: self.nf as i32,
            pi: self.pi.ptr(),
            pf: self.pf.ptr(),
            f: self.f.ptr(),
            rp: self.rp.ptr(),
            grp: self.grp.ptr(),
            oi: self.oi.ptr(),
            of: self.of.ptr(),
            fr: self.fr.ptr(),
            wc: self.wc.ptr(),
            wi: self.wi.ptr(),
            ct: self.ct.ptr(),
            cdl: self.cdl.ptr(),
        }
    }
    /// cdl = CT' dlc on the device (dlc in `hdl`, uploaded here)
    fn prior_delta(&mut self) -> Result<(), srif_gpu::GpuError> {
        self.cdl.resize(self.mrows.max(1))?;
        if self.kc == 0 || self.mrows == 0 {
            return self.cdl.zero(0, self.mrows.max(1), &self.s);
        }
        self.dlc.resize(self.kc)?;
        self.dlc.upload_at(0, &self.hdl[..self.kc], &self.s)?;
        self.up_bytes += RB * self.kc as f64;
        // (`kern::gemv_t` of the CPU, operation by operation)
        unsafe { est::gemv_t_cpu(self.kc, self.mrows, self.ct.ptr(), self.kc, self.dlc.ptr(), self.cdl.mut_ptr(), crate::mat::simd(), &self.s) }
    }
}

impl Brk {
    /// can the GPU solve this problem (see the head of the file)
    fn gpu_solve_eligible(&self) -> bool {
        let c = &self.w.cfg;
        // (the states of calx.rs: camera intrinsics, IMU matrices and time offsets are not on the device)
        if !self.w.cam.kb || c.lift || c.body_chart || c.mat_marg || self.want_cov || self.w.x.nk > 0 || self.w.x.imu_on() {
            return false;
        }
        let lay = &self.sv.lay;
        lay.hv.iter().all(|&h| h < 0)
    }

    /// After `layout`: the tables of the solve to the device (GPU=1, stage "solve").
    pub fn layout_gpu(&mut self) {
        if !crate::gpu::stage("solve") {
            return;
        }
        let eligible = self.gpu_solve_eligible();
        if self.sv.g.is_none() {
            self.sv.g = Some(Box::new(GSolve::new()));
        }
        let _t = Tic::new("g:solve:tables");
        let Solve { lay, g, .. } = &mut self.sv;
        let g: &mut GSolve = g.as_mut().unwrap();
        g.ok = false;
        crate::prof::count("gpu: solves on the device", eligible as i32 as Real);
        if !eligible {
            return;
        }
        let (np, kc, nlc) = (lay.np, lay.kc, lay.nlc);
        let mrows = lay.zo[np];
        g.np = np;
        g.kc = kc;
        g.nlc = nlc;
        g.mrows = mrows;
        g.nf = self.w.fr.len();
        // host tables, in the order of the solve
        let h = &mut g.h;
        h.pi.clear();
        h.pf.clear();
        h.rp.clear();
        h.grp.clear();
        h.oi.clear();
        h.of.clear();
        h.cls.clear();
        h.cho.clear();
        h.cmap.clear();
        h.gslot.clear();
        h.gzo.clear();
        let store_on = self.ds.as_ref().map_or(false, |d| d.on);
        let w = &self.w;
        let act = {
            let mut slots: Vec<Option<&Pt>> = self.pt.values().filter(|p| p.act).map(Some).collect();
            lay.perm.iter().map(|&i| slots[i].take().unwrap()).collect::<Vec<&Pt>>()
        };
        let (mut lho, mut lgo, mut hmo) = (0usize, 0usize, 0usize);
        let mut nobs = 0usize;
        for (a, p) in act.iter().enumerate() {
            let (m, nl) = (lay.m[a], lay.nl[a]);
            let nq = m + nl;
            let ro0 = nobs;
            for (i, rf) in p.refs.iter().enumerate() {
                let o = &w.fr[rf.fi].obs[rf.oi];
                h.oi.extend_from_slice(&[rf.fi as i32, o.cam as i32, lay.rfo[lay.ro[a] + i] as i32]);
                h.of.extend_from_slice(&[o.z[0], o.z[1], o.w]);
            }
            nobs += p.refs.len();
            h.pi.extend_from_slice(&[
                m as i32,
                lay.zo[a] as i32,
                nl as i32,
                lay.uo[a] as i32,
                lay.go[a] as i32,
                lay.go[a + 1] as i32,
                ro0 as i32,
                nobs as i32,
                lay.ho[a] as i32,
                p.hi,
                p.hcam as i32,
                p.logr as i32,
                lho as i32,
                lgo as i32,
                hmo as i32,
            ]);
            lho += nl * nl;
            lgo += nl;
            hmo += nq * m;
            h.pf.extend_from_slice(p.ra.as_slice());
            h.pf.extend_from_slice(p.ca.as_slice());
            h.pf.extend_from_slice(p.lin.as_slice());
            h.pf.push(0.0);
            if store_on {
                if m > 0 {
                    h.gslot.push(p.slot);
                    h.gzo.push(lay.zo[a] as i32);
                }
            } else {
                let ad = p.a.as_slice();
                for i in 0..m {
                    h.rp.extend_from_slice(&[ad[i], ad[m + i], ad[2 * m + i], p.d[i]]);
                }
            }
        }
        debug_assert_eq!(h.pi.len(), PI_N * np);
        debug_assert_eq!(h.pf.len(), PF_N * np);
        for gr in &lay.grp {
            h.grp.extend_from_slice(&[gr.lo as i32, gr.co as i32, gr.n as i32, gr.fo as i32]);
        }
        // the classes: runs of points with the same class (consecutive in the order of the solve), their slots
        let (mut cho, mut cgo) = (0usize, 0usize);
        let mut a = 0;
        while a < np {
            let mut b = a + 1;
            while b < np && lay.cls[b] == lay.cls[a] {
                b += 1;
            }
            let nl = lay.nl[a];
            h.cls.extend_from_slice(&[a as i32, b as i32]);
            h.cho.extend_from_slice(&[cho as i32, cgo as i32]);
            let c0 = h.cmap.len();
            h.cmap.resize(c0 + nlc, -1);
            for gr in &lay.grp[lay.go[a]..lay.go[a + 1]] {
                for q in 0..gr.n {
                    h.cmap[c0 + gr.co + q] = (gr.lo + q) as i32;
                }
            }
            cho += nl * nl;
            cgo += nl;
            a = b;
        }
        g.ncls = h.cls.len() / 2;
        g.nlmax = lay.nl.iter().copied().max().unwrap_or(0);
        drop(act);
        let r = (|| -> Result<(), srif_gpu::GpuError> {
            let s = &g.s;
            g.ev[0].record(s)?;
            g.pi.upload(&g.h.pi, s)?;
            g.pf.upload(&g.h.pf, s)?;
            g.rp.resize((4 * mrows).max(4))?;
            if !store_on {
                g.rp.upload_at(0, &g.h.rp, s)?;
            }
            g.grp.upload(&g.h.grp, s)?;
            g.oi.resize(g.h.oi.len().max(3))?;
            g.oi.upload_at(0, &g.h.oi, s)?;
            g.of.resize(g.h.of.len().max(3))?;
            g.of.upload_at(0, &g.h.of, s)?;
            g.cls.upload(&g.h.cls, s)?;
            g.cho.upload(&g.h.cho, s)?;
            g.cmap.resize(g.h.cmap.len().max(1))?;
            g.cmap.upload_at(0, &g.h.cmap, s)?;
            g.ct.resize((kc * mrows).max(1))?;
            if !store_on {
                g.ct.upload_at(0, &lay.ct, s)?;
            }
            g.ev[1].record(s)?;
            g.up_bytes += 4.0 * (g.h.pi.len() + g.h.grp.len() + g.h.oi.len() + g.h.cls.len() + g.h.cho.len() + g.h.cmap.len()) as f64 + RB * (g.h.pf.len() + g.h.rp.len() + g.h.of.len() + lay.ct.len()) as f64;
            // the result buffers of this layout
            g.u.resize(lay.uo[np].max(1))?;
            g.po.resize((PO_N * np).max(1))?;
            g.lh.resize(lho.max(1))?;
            g.lg.resize(lgo.max(1))?;
            g.hm.resize(hmo.max(1))?;
            g.xct.resize((nlc * mrows).max(1))?;
            g.wz.resize((kc * mrows).max(1))?;
            g.gy.resize(mrows.max(1))?;
            g.ch.resize(cho.max(1))?;
            g.cg.resize(cgo.max(1))?;
            g.hl.resize((nlc * nlc).max(1))?;
            g.gl.resize(nlc.max(1))?;
            g.x.resize((kc * nlc).max(1))?;
            g.hw.resize((kc * kc).max(1))?;
            g.gk.resize(kc.max(1))?;
            g.c0.resize(np.max(1))?;
            g.f.resize((3 * np).max(1))?;
            g.hf.resize(3 * np)?;
            g.hpo.resize(PO_N * np)?;
            g.hc0.resize(np)?;
            g.hhl.resize(nlc * nlc)?;
            g.hgl.resize(nlc)?;
            g.hx.resize(kc * nlc)?;
            g.hhw.resize(kc * kc)?;
            g.hgk.resize(kc)?;
            g.wi.resize(6)?;
            g.wc.resize(WC_N)?;
            Ok(())
        })();
        if let Err(e) = r {
            gerr(e);
        }
        if store_on {
            // the prior rows of the solve from the store
            let ds = self.ds.as_mut().unwrap();
            ds.gather(&g.h.gslot, &g.h.gzo, kc, &mut g.rp, &mut g.ct, &g.s);
        }
        g.ok = true;
    }

    /// the estimates the kernels read: frames, window constants, points (in the order of the solve), the dense
    /// deviation (`dl`, full K) as C dl on the device
    fn gpu_upload_state(&mut self, dl: &[Real], lam: Real) {
        let w = &self.w;
        let Solve { lay, g, .. } = &mut self.sv;
        let g: &mut GSolve = g.as_mut().unwrap();
        g.nf = w.fr.len();
        // frames: A = Rc' R' per camera (row-major), position, attitude (column-major); as CamFrames::set computes A
        let rct: [M3; 3] = [w.rc[0].transpose(), w.rc[1].transpose(), w.rc[2].transpose()];
        let tcc: [V3; 3] = [rct[0] * w.tc[0], rct[1] * w.tc[1], rct[2] * w.tc[2]];
        let mut wc = [0.0 as Real; WC_N];
        for c in 0..3 {
            for i in 0..3 {
                for j in 0..3 {
                    wc[9 * c + 3 * i + j] = rct[c][(i, j)];
                    wc[36 + 9 * c + 3 * i + j] = w.rc[c][(i, j)];
                }
                wc[27 + 3 * c + i] = tcc[c][i];
                wc[63 + 3 * c + i] = w.tc[c][i];
            }
        }
        wc[72] = w.cam.sigma;
        wc[73] = w.cfg.huber;
        wc[74] = lam;
        let wi = [w.cal_col[0], w.cal_col[1], w.cal_col[2], w.cal_t[0], w.cal_t[1], w.cal_t[2]];
        let r = (|| -> Result<(), srif_gpu::GpuError> {
            g.hfr.resize(FR_N * g.nf)?;
            for (fi, f) in w.fr.iter().enumerate() {
                let xrt = f.x.r.transpose();
                let o = &mut g.hfr[FR_N * fi..FR_N * (fi + 1)];
                for c in 0..3 {
                    let a = rct[c] * xrt;
                    for i in 0..3 {
                        for j in 0..3 {
                            o[9 * c + 3 * i + j] = a[(i, j)];
                        }
                    }
                }
                o[27..30].copy_from_slice(f.x.p.as_slice());
                o[30..39].copy_from_slice(f.x.r.as_slice());
            }
            // the points
            let mut a = 0;
            let mut slots: Vec<Option<&Pt>> = self.pt.values().filter(|p| p.act).map(Some).collect();
            for &i in &lay.perm {
                let p = slots[i].take().unwrap();
                g.hf[3 * a..3 * a + 3].copy_from_slice(p.f.as_slice());
                a += 1;
            }
            g.hdl.resize(lay.kc.max(1))?;
            for (r, &c) in lay.rmap.iter().enumerate() {
                g.hdl[r] = dl[c];
            }
            let s = &g.s;
            g.ev[0].record(s)?;
            g.fr.resize((FR_N * g.nf).max(1))?;
            g.fr.upload_at(0, &g.hfr, s)?;
            g.wc.upload_at(0, &wc, s)?;
            g.wi.upload_at(0, &wi, s)?;
            g.f.upload_at(0, &g.hf, s)?;
            g.up_bytes += RB * (g.hfr.len() + WC_N + g.hf.len()) as f64 + 3.0 * RB;
            g.prior_delta()?;
            g.ev[1].record(&g.s)?;
            Ok(())
        })();
        if let Err(e) = r {
            gerr(e);
        }
    }

    /// `linearize` on the device (see linearize.rs; the same H and g to rounding)
    pub fn linearize_gpu(&mut self, lam: Real) -> (M, V) {
        let _t = Tic::new("b:linearize");
        let dl = self.w.dense_delta();
        {
            let _tu = Tic::new("g:solve:up");
            self.gpu_upload_state(dl.as_slice(), lam);
        }
        // the kernels and the downloads, asynchronous
        {
            let _tk = Tic::new("g:solve:launch");
            let Solve { lay, g, .. } = &mut self.sv;
            let g: &mut GSolve = g.as_mut().unwrap();
            ev_add(&g.ev[0], &g.ev[1], "g:dev:up");
            let (np, kc, nlc, mrows) = (g.np, g.kc, g.nlc, g.mrows);
            let r = (|| -> Result<(), srif_gpu::GpuError> {
                let s = &g.s;
                g.xct.zero(0, nlc * mrows, s)?;
                let t = g.tabs();
                est::reduce(&t, &mut g.u, &mut g.po, &mut g.lh, &mut g.lg, &mut g.hm, &mut g.xct, &mut g.wz, &mut g.gy, lay.nq_max, s)?;
                est::class_sums(g.ncls, nlc, &g.cls, &g.pi, &g.grp, &g.lh, &g.lg, &mut g.ch, &mut g.cg, &g.cho, &mut g.hl, &mut g.gl, Some(&g.cmap), g.nlmax, s)?;
                if kc > 0 && mrows > 0 {
                    unsafe {
                        if g.cublas_products {
                            g.blas.gemm_nt(kc, nlc, mrows, 1.0, g.ct.ptr(), kc, g.xct.ptr(), nlc, 0.0, g.x.mut_ptr(), kc)?;
                            g.blas.syrkx_lower(kc, mrows, 1.0, g.wz.ptr(), kc, g.ct.ptr(), kc, 0.0, g.hw.mut_ptr(), kc)?;
                        } else {
                            g.pws.resize(est::tall_ws(kc, nlc.max(kc), mrows))?;
                            est::tall_nt(kc, nlc, mrows, g.ct.ptr(), kc, g.xct.ptr(), nlc, g.x.mut_ptr(), kc, &mut g.pws, s)?;
                            est::tall_nt_lower(kc, mrows, g.wz.ptr(), kc, g.ct.ptr(), kc, g.hw.mut_ptr(), kc, &mut g.pws, s)?;
                        }
                        // (GPUORDER=1: the CPU's summation order, one thread per entry)
                        if crate::config::env_set("GPUORDER") {
                            est::gemv_cpu(kc, mrows, g.ct.ptr(), kc, g.gy.ptr(), g.gk.mut_ptr(), s)?;
                        } else {
                            est::gemv_par(kc, mrows, g.ct.ptr(), kc, g.gy.ptr(), g.gk.mut_ptr(), s)?;
                        }
                    }
                }
                g.ev[2].record(s)?;
                g.po.download_at(0, &mut g.hpo[..PO_N * np], s)?;
                g.hl.download_at(0, &mut g.hhl[..nlc * nlc], s)?;
                g.gl.download_at(0, &mut g.hgl[..nlc], s)?;
                if kc > 0 && mrows > 0 {
                    g.x.download_at(0, &mut g.hx[..kc * nlc], s)?;
                    g.hw.download_at(0, &mut g.hhw[..kc * kc], s)?;
                    g.gk.download_at(0, &mut g.hgk[..kc], s)?;
                }
                g.ev[3].record(s)?;
                g.down_bytes += RB * (PO_N * np + nlc * nlc + nlc + kc * nlc + kc * kc + kc) as f64;
                Ok(())
            })();
            if let Err(e) = r {
                gerr(e);
            }
            let _ = lay;
        }
        // meanwhile on the CPU: the dense prior and the inertial factors (as linearize.rs)
        if mixed() {
            return self.linearize_gpu_mixed(&dl);
        }
        let w = &self.w;
        let (n, k) = (w.n, w.k);
        let mut h = M::zeros(n, n);
        let mut g = V::zeros(n);
        set_blk(&mut h, 0, 0, &self.hpri);
        let rd = &self.rx * &dl - &self.dx;
        let mut cost = f64::from(0.5 * rd.norm_squared());
        let g0 = self.rx.tr_mul(&rd);
        g.rows_mut(0, k).copy_from(&g0);
        {
            let _ti = Tic::new("b:lin:imu");
            let fi: Vec<usize> = (1..w.fr.len()).filter(|&i| !w.fr[i].imu.is_empty()).collect();
            let lin: Vec<(M15x30, V15)> = fi.par_iter().map(|&i| w.imu_lin(&w.fr[i - 1].x, &w.fr[i], &w.fr[i].x)).collect();
            for (&i, (j, r)) in fi.iter().zip(lin.iter()) {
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
        let Solve { lay, g: gs, buf } = &mut self.sv;
        let gs: &mut GSolve = gs.as_mut().unwrap();
        {
            let _tw = Tic::new("g:solve:wait");
            if let Err(e) = gs.s.sync() {
                gerr(e);
            }
        }
        ev_add(&gs.ev[1], &gs.ev[2], "g:dev:solve");
        ev_add(&gs.ev[2], &gs.ev[3], "g:dev:down");
        let _ts = Tic::new("b:lin:scatter");
        // per point: Minv, bp, cost, sigma of rho
        {
            let mut a = 0;
            let mut slots: Vec<Option<&mut Pt>> = self.pt.values_mut().filter(|p| p.act).map(Some).collect();
            for &i in &lay.perm {
                let p = slots[i].take().unwrap();
                let o = &gs.hpo[PO_N * a..PO_N * (a + 1)];
                p.minv = M3::from_column_slice(&o[0..9]);
                p.bp = V3::new(o[9], o[10], o[11]);
                p.c0 = o[12];
                p.sr = o[13];
                a += 1;
            }
        }
        for p in self.pt.values().filter(|p| p.act) {
            cost += f64::from(p.c0);
        }
        buf.cost = cost;
        let (nlc, kc) = (lay.nlc, lay.kc);
        let (hd, gd) = (h.as_mut_slice(), g.as_mut_slice());
        if lay.np > 0 {
            for j in 0..nlc {
                let fj = lay.lmap[j];
                gd[fj] += gs.hgl[j];
                for i in j..nlc {
                    hd[fj * n + lay.lmap[i]] += gs.hhl[j * nlc + i];
                }
            }
        }
        if lay.zo[lay.np] > 0 && kc > 0 {
            for (r, &c) in lay.rmap.iter().enumerate() {
                gd[c] += gs.hgk[r];
            }
            for j in 0..nlc {
                let fj = lay.lmap[j];
                let xj = &gs.hx[j * kc..(j + 1) * kc];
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
            for j in 0..kc {
                let cj = lay.rmap[j] * n;
                for i in j..kc {
                    hd[cj + lay.rmap[i]] += gs.hhw[j * kc + i];
                }
            }
        }
        for j in 0..n {
            for i in j + 1..n {
                hd[i * n + j] = hd[j * n + i];
            }
        }
        (h, g)
    }

    /// The rest of `linearize_gpu` with the normal equations accumulated in double (GPUMIX): the prior's R'R and
    /// gradient, the inertial factors' J'J and J'r from their (single-precision) Jacobians, and the sums of the device's
    /// pieces are formed in double; the system is kept in double for the step (`LinBuf::h64`) and returned in `Real`
    /// for the rest. The per-point work on the device stays in the precision of the build.
    fn linearize_gpu_mixed(&mut self, dl: &V) -> (M, V) {
        let w = &self.w;
        let (n, k) = (w.n, w.k);
        let mut h = vec![0.0f64; n * n];
        let mut g = vec![0.0f64; n];
        // the prior: Rx'Rx (upper triangle) and Rx' (Rx dl - dx) in double (kept while Rx is the same)
        let kk = self.rx.nrows();
        if self.hpri64_of != self.rx {
            let r: Vec<f64> = self.rx.as_slice().iter().map(|&x| x as f64).collect();
            let mut hp = vec![0.0f64; k * k];
            for j in 0..k {
                for i in 0..=j {
                    let (ci, cj) = (&r[i * kk..(i + 1) * kk], &r[j * kk..(j + 1) * kk]);
                    let mut s = 0.0;
                    for q in 0..kk {
                        s += ci[q] * cj[q];
                    }
                    hp[j * k + i] = s;
                }
            }
            self.hpri64 = hp;
            self.hpri64_of = self.rx.clone();
        }
        for j in 0..k {
            for i in 0..=j {
                h[j * n + i] = self.hpri64[j * k + i];
            }
        }
        let mut rd = vec![0.0f64; kk];
        for (i, v) in rd.iter_mut().enumerate() {
            let mut s = -(self.dx[i] as f64);
            for c in 0..k {
                s += self.rx[(i, c)] as f64 * dl[c] as f64;
            }
            *v = s;
        }
        let mut cost: f64 = 0.5 * rd.iter().map(|x| x * x).sum::<f64>();
        for c in 0..k {
            let mut s = 0.0;
            for i in 0..kk {
                s += self.rx[(i, c)] as f64 * rd[i];
            }
            g[c] = s;
        }
        {
            let _ti = Tic::new("b:lin:imu");
            let fi: Vec<usize> = (1..w.fr.len()).filter(|&i| !w.fr[i].imu.is_empty()).collect();
            let lin: Vec<(M15x30, V15)> = fi.par_iter().map(|&i| w.imu_lin(&w.fr[i - 1].x, &w.fr[i], &w.fr[i].x)).collect();
            for (&i, (j, r)) in fi.iter().zip(lin.iter()) {
                cost += f64::from(0.5 * r.norm_squared());
                let (a, b) = (w.off[i - 1], w.off[i]);
                let jd = j.map(|x| x as f64);
                let rdd = r.map(|x| x as f64);
                let jj = jd.transpose() * jd;
                let jr_ = jd.transpose() * rdd;
                for (ro, rb) in [(a, 0), (b, 15)] {
                    for (co, cb) in [(a, 0), (b, 15)] {
                        for c in 0..15 {
                            for q in 0..15 {
                                // (upper triangle: row <= column)
                                if ro + q <= co + c {
                                    h[(co + c) * n + ro + q] += jj[(rb + q, cb + c)];
                                }
                            }
                        }
                    }
                    for q in 0..15 {
                        g[ro + q] += jr_[rb + q];
                    }
                }
            }
        }
        let Solve { lay, g: gs, buf } = &mut self.sv;
        let gs: &mut GSolve = gs.as_mut().unwrap();
        {
            let _tw = Tic::new("g:solve:wait");
            if let Err(e) = gs.s.sync() {
                gerr(e);
            }
        }
        ev_add(&gs.ev[1], &gs.ev[2], "g:dev:solve");
        ev_add(&gs.ev[2], &gs.ev[3], "g:dev:down");
        let _ts = Tic::new("b:lin:scatter");
        {
            let mut a = 0;
            let mut slots: Vec<Option<&mut Pt>> = self.pt.values_mut().filter(|p| p.act).map(Some).collect();
            for &i in &lay.perm {
                let p = slots[i].take().unwrap();
                let o = &gs.hpo[PO_N * a..PO_N * (a + 1)];
                p.minv = M3::from_column_slice(&o[0..9]);
                p.bp = V3::new(o[9], o[10], o[11]);
                p.c0 = o[12];
                p.sr = o[13];
                a += 1;
            }
        }
        for p in self.pt.values().filter(|p| p.act) {
            cost += f64::from(p.c0);
        }
        buf.cost = cost;
        // the device's pieces (upper triangle of the column-major system: entry (row, col), row <= col, at col n + row)
        let (nlc, kc) = (lay.nlc, lay.kc);
        let up = |h: &mut [f64], r: usize, c: usize, v: f64| {
            if r <= c {
                h[c * n + r] += v;
            } else {
                h[r * n + c] += v;
            }
        };
        if lay.np > 0 {
            for j in 0..nlc {
                let fj = lay.lmap[j];
                g[fj] += gs.hgl[j] as f64;
                for i in j..nlc {
                    up(&mut h, fj, lay.lmap[i], gs.hhl[j * nlc + i] as f64);
                }
            }
        }
        if lay.zo[lay.np] > 0 && kc > 0 {
            for (r, &c) in lay.rmap.iter().enumerate() {
                g[c] += gs.hgk[r] as f64;
            }
            for j in 0..nlc {
                let fj = lay.lmap[j];
                let xj = &gs.hx[j * kc..(j + 1) * kc];
                for (r, &c) in lay.rmap.iter().enumerate() {
                    let v = xj[r] as f64;
                    if fj == c {
                        up(&mut h, c, c, 2.0 * v);
                    } else {
                        up(&mut h, fj, c, v);
                    }
                }
            }
            for j in 0..kc {
                let cj = lay.rmap[j];
                for i in j..kc {
                    up(&mut h, cj, lay.rmap[i], gs.hhw[j * kc + i] as f64);
                }
            }
        }
        // symmetric, and in Real for the callers
        for c in 0..n {
            for r in c + 1..n {
                h[c * n + r] = h[r * n + c];
            }
        }
        let hr = M::from_vec(n, n, h.iter().map(|&x| x as Real).collect());
        let gr = V::from_iterator(n, g.iter().map(|&x| x as Real));
        buf.h64 = Some((h, g));
        (hr, gr)
    }

    /// `cost` on the device: the points' part; the dense prior and the inertial factors on the CPU meanwhile
    pub fn cost_gpu(&mut self) -> f64 {
        let _t = Tic::new("b:cost");
        let dl = self.w.dense_delta();
        {
            let _tu = Tic::new("g:solve:up");
            self.gpu_upload_state(dl.as_slice(), 0.0);
        }
        {
            let g: &mut GSolve = self.sv.g.as_mut().unwrap();
            let np = g.np;
            let r = (|| -> Result<(), srif_gpu::GpuError> {
                let t = g.tabs();
                est::cost(&t, &mut g.c0, &g.s)?;
                g.c0.download_at(0, &mut g.hc0[..np], &g.s)?;
                g.down_bytes += RB * np as f64;
                Ok(())
            })();
            if let Err(e) = r {
                gerr(e);
            }
        }
        let w = &self.w;
        let mut c = f64::from(0.5 * (&self.rx * &dl - &self.dx).norm_squared());
        let fi: Vec<usize> = (1..w.fr.len()).filter(|&i| !w.fr[i].imu.is_empty()).collect();
        let ci: Vec<Real> = fi.par_iter().map(|&i| 0.5 * w.imu_res(&w.fr[i - 1], &w.fr[i]).norm_squared()).collect();
        for x in ci {
            c += f64::from(x);
        }
        let Solve { lay, g, .. } = &mut self.sv;
        let g: &mut GSolve = g.as_mut().unwrap();
        {
            let _tw = Tic::new("g:solve:wait");
            if let Err(e) = g.s.sync() {
                gerr(e);
            }
        }
        let mut slots: Vec<Option<&mut Pt>> = self.pt.values_mut().filter(|p| p.act).map(Some).collect();
        for (a, &i) in lay.perm.iter().enumerate() {
            slots[i].take().unwrap().c0 = g.hc0[a];
        }
        drop(slots);
        for p in self.pt.values().filter(|p| p.act) {
            c += f64::from(p.c0);
        }
        c
    }

    /// The points follow a step `ds` of the dense and frame variables (optimize.rs), on the device; the new points
    /// are downloaded into `pt`.
    pub fn points_follow_gpu(&mut self, ds: &[Real]) {
        let _t = Tic::new("g:solve:points");
        let (rmin, rmax) = (self.w.cfg.rho_min, self.w.cfg.rho_max);
        let Solve { lay, g, .. } = &mut self.sv;
        let g: &mut GSolve = g.as_mut().unwrap();
        let np = g.np;
        let r = (|| -> Result<(), srif_gpu::GpuError> {
            g.hdl.resize(lay.kc.max(1))?;
            for (r, &c) in lay.rmap.iter().enumerate() {
                g.hdl[r] = ds[c];
            }
            g.prior_delta()?;
            g.ds.upload(ds, &g.s)?;
            g.up_bytes += RB * ds.len() as f64;
            est::points_step(np, &g.pi, &g.grp, &g.u, &g.po, &g.cdl, &g.ds, rmin, rmax, &mut g.f, &g.s)?;
            g.f.download_at(0, &mut g.hf[..3 * np], &g.s)?;
            g.down_bytes += 3.0 * RB * np as f64;
            g.s.sync()
        })();
        if let Err(e) = r {
            gerr(e);
        }
        let mut slots: Vec<Option<&mut Pt>> = self.pt.values_mut().filter(|p| p.act).map(Some).collect();
        for (a, &i) in lay.perm.iter().enumerate() {
            let p = slots[i].take().unwrap();
            p.f = V3::new(g.hf[3 * a], g.hf[3 * a + 1], g.hf[3 * a + 2]);
        }
    }

    /// (GPUCHOL=1) the dense solve H dx = b on the device by Cholesky (cuSOLVER); None: not positive definite (the
    /// caller then solves on the CPU)
    pub fn dense_solve_gpu(&mut self, h: &M, b: &V) -> Option<V> {
        let g: &mut GSolve = self.sv.g.as_mut()?;
        g.solver.as_ref()?;
        let _t = Tic::new("g:solve:chol");
        let n = h.nrows();
        let r = (|| -> Result<Option<V>, srif_gpu::GpuError> {
            g.hh.resize(n * n + n + 1)?;
            g.hh[..n * n].copy_from_slice(h.as_slice());
            g.hh[n * n..n * n + n].copy_from_slice(b.as_slice());
            g.hsys.resize(n * n)?;
            g.bsys.resize(n)?;
            g.hsys.upload_at(0, &g.hh[..n * n], &g.s)?;
            g.bsys.upload_at(0, &g.hh[n * n..n * n + n], &g.s)?;
            let sol = g.solver.as_mut().unwrap();
            sol.chol_solve(n, &mut g.hsys, &mut g.bsys, 1)?;
            let mut info = [0i32; 1];
            sol.info_buf().download_at(0, &mut info, &g.s)?;
            g.bsys.download_at(0, &mut g.hh[n * n..n * n + n], &g.s)?;
            g.s.sync()?;
            if info[0] != 0 {
                return Ok(None);
            }
            Ok(Some(V::from_column_slice(&g.hh[n * n..n * n + n])))
        })();
        match r {
            Ok(v) => v,
            Err(e) => gerr(e),
        }
    }

    /// GPUCHK: the CPU linearization, then the GPU one on the same state; the largest differences relative to the
    /// largest entry are counted (H, g, cost, per point Minv and bp)
    pub fn linearize_checked(&mut self, lam: Real) -> (M, V) {
        self.sv.g.as_mut().unwrap().ok = false;
        let (hc, gc) = self.linearize(lam);
        let costc = self.sv.buf.cost;
        let pc: Vec<(M3, V3, Real, Real)> = self.pt.values().filter(|p| p.act).map(|p| (p.minv, p.bp, p.c0, p.sr)).collect();
        self.sv.g.as_mut().unwrap().ok = true;
        let (hg, gg) = self.linearize_gpu(lam);
        let rel = |a: &[Real], b: &[Real]| -> Real {
            let mut d = 0.0 as Real;
            let mut s = 0.0 as Real;
            for (x, y) in a.iter().zip(b) {
                d = d.max((x - y).abs());
                s = s.max(y.abs());
            }
            if s > 0.0 { d / s } else { d }
        };
        crate::prof::count("chk: solve H (max rel. to max |H|)", rel(hg.as_slice(), hc.as_slice()));
        crate::prof::count("chk: solve g (max rel. to max |g|)", rel(gg.as_slice(), gc.as_slice()));
        crate::prof::count("chk: solve cost (rel.)", ((self.sv.buf.cost - costc) / costc.abs().max(1e-300)).abs());
        let (mut dm, mut db) = (0.0 as Real, 0.0 as Real);
        for (p, c) in self.pt.values().filter(|p| p.act).zip(&pc) {
            dm = dm.max(rel(p.minv.as_slice(), c.0.as_slice()));
            db = db.max(rel(p.bp.as_slice(), c.1.as_slice()));
        }
        crate::prof::count("chk: solve Minv per point (max rel.)", dm);
        crate::prof::count("chk: solve bp per point (max rel.)", db);
        (hg, gg)
    }
    /// GPUCHK: the cost both ways
    pub fn cost_checked(&mut self) -> f64 {
        self.sv.g.as_mut().unwrap().ok = false;
        let cc = self.cost();
        self.sv.g.as_mut().unwrap().ok = true;
        let cg = self.cost_gpu();
        crate::prof::count("chk: cost (rel.)", ((cg - cc) / cc.abs().max(1e-300)).abs());
        cg
    }
    /// GPUCHK: the step of the points as the CPU makes it (from the buffers of the CPU linearization that
    /// `linearize_checked` ran), against the device's
    pub fn points_follow_checked(&mut self, ds: &[Real]) {
        let f0: Vec<V3> = self.pt.values().filter(|p| p.act).map(|p| p.f).collect();
        self.points_follow_gpu(ds);
        let fg: Vec<V3> = self.pt.values().filter(|p| p.act).map(|p| p.f).collect();
        // the CPU form (optimize.rs), on the old values
        for (p, f) in self.pt.values_mut().filter(|p| p.act).zip(&f0) {
            p.f = *f;
        }
        self.prior_delta(ds);
        let cfg = self.w.cfg;
        let mut act = Brk::solve_pts(&mut self.pt, &self.sv.lay.perm);
        let Solve { lay, buf, .. } = &self.sv;
        for (a, p) in act.iter_mut().enumerate() {
            let (m, nq) = (lay.m[a], lay.m[a] + lay.nl[a]);
            let u = &buf.u[lay.uo[a]..lay.uo[a + 1]];
            let mut ud = V3::zeros();
            for c in 0..3 {
                let uc = &u[c * nq..(c + 1) * nq];
                let mut t = 0.0;
                for i in 0..m {
                    t += uc[i] * buf.cdl[lay.zo[a] + i];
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
        }
        drop(act);
        let mut d = 0.0 as Real;
        for (p, g) in self.pt.values_mut().filter(|p| p.act).zip(&fg) {
            d = d.max((p.f - g).amax() / p.f.amax().max(crate::prec!(1e-300, 1e-30)));
            p.f = *g;
        }
        crate::prof::count("chk: points step (max rel.)", d);
    }

    /// the GPU runs this solve (layout uploaded, eligible)
    pub fn gpu_solve_on(&self) -> bool {
        self.sv.g.as_ref().map_or(false, |g| g.ok)
    }
}
