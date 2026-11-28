//! The elimination of dense scalars on the GPU (GPU=1, stage "slide"; kernels in ../gpu/cuda/est_slide.cu): the
//! census of the points with rows and the one pass of all the scalars over the coupled points of `elim_scalars_block`
//! (elim.rs), with the CPU's arithmetic (the new rows are the same bits). The host keeps the points: their rows are
//! uploaded at every elimination and the new ones downloaded (the transfers are what this stage costs; see
//! gpu/README.md). What stays on the CPU: the triangularization of the dense block (k x k, one call), the weights of
//! the scalars (they need the census), the points not coupled to any scalar (their columns are removed), the
//! statistics. If the one pass is void (a point's coupling differs from the census) nothing is changed and the CPU
//! elimination runs.
use crate::Real;
use crate::mat::*;
use crate::points::Pt;
use crate::prof::Tic;
use srif_gpu::{check, DBuf, Event, GpuError, HBuf, Stream};
use std::cell::RefCell;
use std::os::raw::{c_int, c_void};

#[repr(C)]
struct ElimArgs {
    ne: c_int,
    ld: c_int,
    k: c_int,
    nco: c_int,
    pol: c_int,
    npts: c_int,
    ncp: c_int,
    pad: c_int,
    a: *const Real,
    d: *const Real,
    aoff: *const i64,
    doff: *const i32,
    m: *const i32,
    t1: *mut i32,
    a0: *mut Real,
    alone: *mut u64,
    ecols: *const i32,
    is_e: *const i32,
    keep: *const i32,
    cp: *const i32,
    known: *const i32,
    tab_s: *const Real,
    tab_f: *const Real,
    par: *const Real,
    rvv: *const Real,
    rrows: *const Real,
    rsmax: *const Real,
    store: *mut Real,
    soff: *const i64,
    out: *mut Real,
    ooff: *const i64,
    stat: *mut Real,
    bad: *mut i32,
}

extern "C" {
    fn gp_elim_census_s(e: *const ElimArgs, slots: *const i32, s: *mut c_void) -> c_int;
    fn gp_es_run(e: *const ElimArgs, slots: *const i32, wp: *mut c_void, s_rows: *const Real, known_pol: c_int, nt: *mut i32, a: *mut Real, warp: c_int, s: *mut c_void) -> c_int;
    fn gp_es_wp_size() -> c_int;
    fn gp_es_smax(ne: c_int, ld: c_int) -> c_int;
    fn gp_elim_sizes() -> c_int;
    fn gp_elim_census(e: *const ElimArgs, s: *mut c_void) -> c_int;
    fn gp_elim_points(e: *const ElimArgs, s: *mut c_void) -> c_int;
}

#[derive(Default)]
struct Dev {
    a: DBuf<Real>,
    d: DBuf<Real>,
    aoff: DBuf<i64>,
    doff: DBuf<i32>,
    m: DBuf<i32>,
    t1: DBuf<i32>,
    a0: DBuf<Real>,
    alone: DBuf<u64>,
    ecols: DBuf<i32>,
    is_e: DBuf<i32>,
    keep: DBuf<i32>,
    cp: DBuf<i32>,
    known: DBuf<i32>,
    tabs: DBuf<Real>,
    store: DBuf<Real>,
    soff: DBuf<i64>,
    out: DBuf<Real>,
    ooff: DBuf<i64>,
    stat: DBuf<Real>,
    bad: DBuf<i32>,
    /// (resident store) per point the state of the scalar-by-scalar passes; the counts per scalar
    wp: DBuf<f64>,
    nt: DBuf<i32>,
    // pinned staging
    ha: HBuf<Real>,
    hd: HBuf<Real>,
    hout: HBuf<Real>,
    hstat: HBuf<Real>,
}

struct GSlide {
    s: Stream,
    ev: [Event; 4],
    dv: Dev,
}

thread_local! {
    static G: RefCell<Option<GSlide>> = const { RefCell::new(None) };
}

fn ev_add(a: &Event, b: &Event, name: &'static str) {
    if crate::prof::enabled() {
        if let Ok(ms) = b.since(a) {
            crate::prof::add(name, ms as f64 * 1e-3);
        }
    }
}

/// The census and the one pass of `elim_scalars_block` on the device for the points `ps` (all the points with rows,
/// in the order of the identifiers; `psk`: kept to be found again), the dense block `s` already triangularized with
/// the eliminated columns in front. Returns per coupled point (in the order of `ps`) and scalar the statistics, and
/// the number of points coupled to each scalar; the rows of the points are replaced. None: the pass is void, nothing
/// changed.
#[allow(clippy::too_many_arguments)]
pub fn elim_points(ps: &mut [&mut Pt], psk: &[bool], ecols: &[usize], is_e: &[bool], k: usize, ld: usize, pol: i32, known_pol: bool, s: &M) -> Option<(Vec<(Real, Real)>, Vec<usize>)> {
    G.with(|g| {
        let mut g = g.borrow_mut();
        if g.is_none() {
            assert_eq!(unsafe { gp_elim_sizes() } as usize, std::mem::size_of::<ElimArgs>(), "ElimArgs layout");
            let s = Stream::new().unwrap_or_else(|e| fatal(e));
            let ev = [Event::new().unwrap(), Event::new().unwrap(), Event::new().unwrap(), Event::new().unwrap()];
            *g = Some(GSlide { s, ev, dv: Dev::default() });
        }
        let g = g.as_mut().unwrap();
        match run(g, ps, psk, ecols, is_e, k, ld, pol, known_pol, s) {
            Ok(r) => r,
            Err(e) => fatal(e),
        }
    })
}

fn fatal(e: GpuError) -> ! {
    eprintln!("GPU slide: {}", e);
    std::process::exit(3);
}

/// The census and the one pass of `elim_scalars_block` with the rows in the resident store (dstore.rs): `slots` the
/// slots of all the points with rows (in the order of the identifiers). The coupled points get their new rows in
/// place, the others lose the eliminated columns. None: the pass is void, the store is as it was.
#[allow(clippy::too_many_arguments)]
pub fn elim_store(ds: &mut crate::dstore::DStore, slots: &[i32], psk: &[bool], ecols: &[usize], is_e: &[bool], k: usize, ld: usize, pol: i32, known_pol: bool, s: &M) -> Option<(Vec<(Real, Real)>, Vec<usize>)> {
    G.with(|g| {
        let mut g = g.borrow_mut();
        if g.is_none() {
            assert_eq!(unsafe { gp_elim_sizes() } as usize, std::mem::size_of::<ElimArgs>(), "ElimArgs layout");
            let s = Stream::new().unwrap_or_else(|e| fatal(e));
            let ev = [Event::new().unwrap(), Event::new().unwrap(), Event::new().unwrap(), Event::new().unwrap()];
            *g = Some(GSlide { s, ev, dv: Dev::default() });
        }
        let g = g.as_mut().unwrap();
        match run_store(g, ds, slots, psk, ecols, is_e, k, ld, pol, known_pol, s) {
            Ok(r) => r,
            Err(e) => fatal(e),
        }
    })
}

/// ESWARP=0: the elimination on the store with one thread per point (the CPU's operation order) instead of one warp
fn es_warp() -> bool {
    static W: std::sync::OnceLock<bool> = std::sync::OnceLock::new();
    *W.get_or_init(|| crate::config::env("ESWARP", 1.0) > 0.0)
}

#[allow(clippy::too_many_arguments)]
fn run_store(g: &mut GSlide, ds: &mut crate::dstore::DStore, slots: &[i32], psk: &[bool], ecols: &[usize], is_e: &[bool], k: usize, ld: usize, pol: i32, known_pol: bool, s: &M) -> Result<Option<(Vec<(Real, Real)>, Vec<usize>)>, GpuError> {
    let _t = Tic::new("g:elim");
    let ne = ecols.len();
    let nco = ld + k - ne;
    let w1 = nco + 1;
    let npts = slots.len();
    if npts == 0 {
        return Ok(Some((Vec::new(), vec![0; ne])));
    }
    // (the store's stream: the operations on the rows stay in order)
    let st = &ds.s;
    let dv = &mut g.dv;
    let wd = ds.w;
    let ec: Vec<i32> = ecols.iter().map(|&c| c as i32).collect();
    let ie: Vec<i32> = is_e.iter().map(|&b| b as i32).collect();
    let keep: Vec<i32> = (0..k).filter(|&c| !is_e[c]).map(|c| c as i32).collect();
    let known: Vec<i32> = psk.iter().map(|&b| b as i32).collect();
    dv.ecols.upload(&ec, st)?;
    dv.is_e.upload(&ie, st)?;
    dv.keep.resize(keep.len().max(1))?;
    dv.keep.upload_at(0, &keep, st)?;
    dv.m.resize(npts)?;
    dv.m.upload_at(0, slots, st)?;
    dv.known.resize(npts)?;
    dv.known.upload_at(0, &known, st)?;
    dv.t1.resize(npts)?;
    dv.a0.resize(npts)?;
    dv.alone.resize(npts)?;
    // tables: tab_s | tab_f | par (filled on the device, scalar by scalar) | rvv | rrows | rsmax | S (the rows of
    // the eliminated scalars, ne x (k + 1))
    let mut rrows = vec![0.0 as Real; ne * w1];
    let mut rsmax = vec![0.0 as Real; ne];
    for t in 0..ne {
        for c in ne..=k {
            rrows[t * w1 + ld + c - ne] = s[(t, c)];
            if c < k {
                rsmax[t] = rsmax[t].max(s[(t, c)].abs());
            }
        }
    }
    let rvv: Vec<Real> = (0..ne).map(|t| s[(t, t)]).collect();
    let o_rvv = 2 * ne * ne + 4 * ne;
    let o_rr = o_rvv + ne;
    let o_rs = o_rr + ne * w1;
    let o_s = o_rs + ne;
    let mut tabs = vec![0.0 as Real; o_s + ne * (k + 1)];
    tabs[o_rvv..o_rr].copy_from_slice(&rvv);
    tabs[o_rr..o_rs].copy_from_slice(&rrows);
    tabs[o_rs..o_s].copy_from_slice(&rsmax);
    for t in 0..ne {
        for c in 0..=k {
            tabs[o_s + t * (k + 1) + c] = s[(t, c)];
        }
    }
    dv.tabs.upload(&tabs, st)?;
    let smax = unsafe { gp_es_smax(ne as c_int, ld as c_int) } as usize;
    dv.store.resize(npts * smax)?;
    dv.out.resize(npts * 3 * w1)?;
    dv.stat.resize(2 * ne * npts)?;
    let wpsz = unsafe { gp_es_wp_size() } as usize;
    dv.wp.resize((npts * wpsz + 7) / 8)?;
    dv.nt.resize(ne)?;
    let tb = dv.tabs.ptr();
    let args = unsafe {
        ElimArgs {
            ne: ne as c_int,
            ld: ld as c_int,
            k: k as c_int,
            nco: nco as c_int,
            pol,
            npts: npts as c_int,
            ncp: 0,
            pad: wd as c_int,
            a: ds.a.ptr(),
            d: std::ptr::null(),
            aoff: std::ptr::null(),
            doff: std::ptr::null(),
            m: ds.m.ptr(),
            t1: dv.t1.mut_ptr(),
            a0: dv.a0.mut_ptr(),
            alone: dv.alone.mut_ptr(),
            ecols: dv.ecols.ptr(),
            is_e: dv.is_e.ptr(),
            keep: dv.keep.ptr(),
            cp: std::ptr::null(),
            known: dv.known.ptr(),
            tab_s: tb,
            tab_f: tb.add(ne * ne),
            par: tb.add(2 * ne * ne),
            rvv: tb.add(o_rvv),
            rrows: tb.add(o_rr),
            rsmax: tb.add(o_rs),
            store: dv.store.mut_ptr(),
            soff: std::ptr::null(),
            out: dv.out.mut_ptr(),
            ooff: std::ptr::null(),
            stat: dv.stat.mut_ptr(),
            bad: std::ptr::null_mut(),
        }
    };
    check(unsafe { gp_elim_census_s(&args, dv.m.ptr(), st.handle()) }, "elim census (store)")?;
    let r = unsafe { gp_es_run(&args, dv.m.ptr(), dv.wp.mut_ptr() as *mut c_void, tb.add(o_s), known_pol as c_int, dv.nt.mut_ptr(), ds.a.mut_ptr(), es_warp() as c_int, st.handle()) };
    if r == 1 {
        return Ok(None);
    }
    check(r, "elim steps (store)")?;
    ds.ev.record(st)?;
    dv.hstat.resize(2 * ne * npts)?;
    dv.stat.download_at(0, &mut dv.hstat[..2 * ne * npts], st)?;
    let mut nt32 = vec![0i32; ne];
    dv.nt.download_at(0, &mut nt32, st)?;
    {
        let _tw = Tic::new("g:elim:wait");
        st.sync()?;
    }
    let stat: Vec<(Real, Real)> = (0..npts * ne).map(|j| (dv.hstat[2 * j], dv.hstat[2 * j + 1])).collect();
    Ok(Some((stat, nt32.iter().map(|&x| x as usize).collect())))
}

#[allow(clippy::too_many_arguments)]
fn run(g: &mut GSlide, ps: &mut [&mut Pt], psk: &[bool], ecols: &[usize], is_e: &[bool], k: usize, ld: usize, pol: i32, known_pol: bool, s: &M) -> Result<Option<(Vec<(Real, Real)>, Vec<usize>)>, GpuError> {
    let _t = Tic::new("g:elim");
    let ne = ecols.len();
    let nco = ld + k - ne;
    let w1 = nco + 1;
    let npts = ps.len();
    let st = &g.s;
    let dv = &mut g.dv;
    // ---- the rows of all the points
    let (mut aoff, mut doff, mut ms) = (Vec::with_capacity(npts), Vec::with_capacity(npts), Vec::with_capacity(npts));
    let (mut na, mut nd) = (0usize, 0usize);
    for p in ps.iter() {
        aoff.push(na as i64);
        doff.push(nd as i32);
        ms.push(p.a.nrows() as i32);
        na += p.a.len();
        nd += p.d.len();
    }
    {
        let _tu = Tic::new("g:elim:up");
        dv.ha.resize(na)?;
        dv.hd.resize(nd)?;
        for (i, p) in ps.iter().enumerate() {
            dv.ha[aoff[i] as usize..aoff[i] as usize + p.a.len()].copy_from_slice(p.a.as_slice());
            dv.hd[doff[i] as usize..doff[i] as usize + p.d.len()].copy_from_slice(p.d.as_slice());
        }
        g.ev[0].record(st)?;
        dv.a.resize(na.max(1))?;
        dv.a.upload_at(0, &dv.ha, st)?;
        dv.d.resize(nd.max(1))?;
        dv.d.upload_at(0, &dv.hd, st)?;
        dv.aoff.upload(&aoff, st)?;
        dv.doff.upload(&doff, st)?;
        dv.m.upload(&ms, st)?;
        let ec: Vec<i32> = ecols.iter().map(|&c| c as i32).collect();
        let ie: Vec<i32> = is_e.iter().map(|&b| b as i32).collect();
        let keep: Vec<i32> = (0..k).filter(|&c| !is_e[c]).map(|c| c as i32).collect();
        dv.ecols.upload(&ec, st)?;
        dv.is_e.upload(&ie, st)?;
        dv.keep.resize(keep.len().max(1))?;
        dv.keep.upload_at(0, &keep, st)?;
        g.ev[1].record(st)?;
        crate::prof::count("gpu: elim bytes up (rows)", (std::mem::size_of::<Real>() * (na + nd)) as f64);
    }
    dv.t1.resize(npts.max(1))?;
    dv.a0.resize(npts.max(1))?;
    dv.alone.resize(npts.max(1))?;
    let mut args = ElimArgs {
        ne: ne as c_int,
        ld: ld as c_int,
        k: k as c_int,
        nco: nco as c_int,
        pol,
        npts: npts as c_int,
        ncp: 0,
        pad: 0,
        a: dv.a.ptr(),
        d: dv.d.ptr(),
        aoff: dv.aoff.ptr(),
        doff: dv.doff.ptr(),
        m: dv.m.ptr(),
        t1: dv.t1.mut_ptr(),
        a0: dv.a0.mut_ptr(),
        alone: dv.alone.mut_ptr(),
        ecols: dv.ecols.ptr(),
        is_e: dv.is_e.ptr(),
        keep: dv.keep.ptr(),
        cp: std::ptr::null(),
        known: std::ptr::null(),
        tab_s: std::ptr::null(),
        tab_f: std::ptr::null(),
        par: std::ptr::null(),
        rvv: std::ptr::null(),
        rrows: std::ptr::null(),
        rsmax: std::ptr::null(),
        store: std::ptr::null_mut(),
        soff: std::ptr::null(),
        out: std::ptr::null_mut(),
        ooff: std::ptr::null(),
        stat: std::ptr::null_mut(),
        bad: std::ptr::null_mut(),
    };
    check(unsafe { gp_elim_census(&args, st.handle()) }, "elim census")?;
    let (mut t1, mut a0, mut alone) = (vec![0i32; npts], vec![0 as Real; npts], vec![0u64; npts]);
    if npts > 0 {
        dv.t1.download_at(0, &mut t1, st)?;
        dv.a0.download_at(0, &mut a0, st)?;
        dv.alone.download_at(0, &mut alone, st)?;
    }
    {
        let _tw = Tic::new("g:elim:wait");
        st.sync()?;
    }
    ev_add(&g.ev[0], &g.ev[1], "g:dev:elim:up");
    // ---- the coupled points, the counts, the tables of the scalars (as elim.rs `fill`)
    let cp: Vec<usize> = (0..npts).filter(|&i| (t1[i] as usize) < ne).collect();
    let known: Vec<i32> = cp.iter().map(|&i| psk[i] as i32).collect();
    let mut nt = vec![0usize; ne];
    let (mut tab_s, mut tab_f, mut par) = (vec![0.0 as Real; ne * ne], vec![0.0 as Real; ne * ne], vec![0.0 as Real; 4 * ne]);
    for t in 0..ne {
        let (mut n, mut nk) = (0usize, 0usize);
        for (q, &i) in cp.iter().enumerate() {
            if alone[i] >> t & 1 == 1 {
                n += 1;
                nk += known[q] as usize;
            }
        }
        nt[t] = n;
        let mut wk = 1.0;
        if pol == 0 {
            let w = 1.0 / n as Real;
            wk = w;
            if known_pol {
                let mut sl = 0.0;
                for _ in 0..n - nk {
                    sl += w;
                }
                wk = if !(sl > 0.0) { 0.0 } else { w / sl };
            }
        }
        let (sw, rvv) = (wk.sqrt(), s[(t, t)]);
        let (mut fmax, mut rmax) = (0.0 as Real, 0.0 as Real);
        for c in t..=k {
            let v = s[(t, c)];
            if c < ne {
                tab_s[t * ne + c] = sw * v;
                tab_f[t * ne + c] = -(v / rvv);
            }
            if c > t && c < k {
                fmax = fmax.max((v / rvv).abs());
                rmax = rmax.max((sw * v).abs());
            }
        }
        par[4 * t..4 * t + 4].copy_from_slice(&[wk, sw, fmax, rmax]);
    }
    let mut rrows = vec![0.0 as Real; ne * w1];
    let mut rsmax = vec![0.0 as Real; ne];
    for t in 0..ne {
        for c in ne..=k {
            rrows[t * w1 + ld + c - ne] = s[(t, c)];
            if c < k {
                rsmax[t] = rsmax[t].max(s[(t, c)].abs());
            }
        }
    }
    let rvv: Vec<Real> = (0..ne).map(|t| s[(t, t)]).collect();
    // one buffer for the tables: tab_s | tab_f | par | rvv | rrows | rsmax
    let mut tabs = Vec::with_capacity(2 * ne * ne + 4 * ne + ne + ne * w1 + ne);
    for v in [&tab_s, &tab_f, &par, &rvv, &rrows, &rsmax] {
        tabs.extend_from_slice(v);
    }
    let ncp = cp.len();
    let (mut soff, mut ooff) = (Vec::with_capacity(ncp), Vec::with_capacity(ncp));
    let (mut ns, mut no) = (0usize, 0usize);
    for &i in &cp {
        let m = ms[i] as usize;
        soff.push(ns as i64);
        ooff.push(no as i64);
        ns += m * (2 * ne + ld + m);
        no += m * w1;
    }
    g.ev[2].record(st)?;
    dv.tabs.upload(&tabs, st)?;
    let cpi: Vec<i32> = cp.iter().map(|&i| i as i32).collect();
    dv.cp.resize(ncp.max(1))?;
    dv.cp.upload_at(0, &cpi, st)?;
    dv.known.resize(ncp.max(1))?;
    dv.known.upload_at(0, &known, st)?;
    dv.soff.resize(ncp.max(1))?;
    dv.soff.upload_at(0, &soff, st)?;
    dv.ooff.resize(ncp.max(1))?;
    dv.ooff.upload_at(0, &ooff, st)?;
    dv.store.resize(ns.max(1))?;
    dv.out.resize(no.max(1))?;
    dv.stat.resize((2 * ne * ncp).max(1))?;
    dv.bad.resize(1)?;
    dv.bad.zero(0, 1, st)?;
    let tb = dv.tabs.ptr();
    args.ncp = ncp as c_int;
    args.cp = dv.cp.ptr();
    args.known = dv.known.ptr();
    unsafe {
        args.tab_s = tb;
        args.tab_f = tb.add(ne * ne);
        args.par = tb.add(2 * ne * ne);
        args.rvv = tb.add(2 * ne * ne + 4 * ne);
        args.rrows = tb.add(2 * ne * ne + 5 * ne);
        args.rsmax = tb.add(2 * ne * ne + 5 * ne + ne * w1);
    }
    args.store = dv.store.mut_ptr();
    args.soff = dv.soff.ptr();
    args.out = dv.out.mut_ptr();
    args.ooff = dv.ooff.ptr();
    args.stat = dv.stat.mut_ptr();
    args.bad = dv.bad.mut_ptr();
    let r = unsafe { gp_elim_points(&args, st.handle()) };
    if r == 1 {
        // (sizes beyond what the kernel holds: the CPU elimination)
        return Ok(None);
    }
    check(r, "elim points")?;
    let mut bad = [0i32; 1];
    dv.bad.download_at(0, &mut bad, st)?;
    dv.hout.resize(no)?;
    dv.hstat.resize(2 * ne * ncp)?;
    dv.out.download_at(0, &mut dv.hout[..no], st)?;
    dv.stat.download_at(0, &mut dv.hstat[..2 * ne * ncp], st)?;
    g.ev[3].record(st)?;
    {
        let _tw = Tic::new("g:elim:wait");
        st.sync()?;
    }
    ev_add(&g.ev[2], &g.ev[3], "g:dev:elim:points");
    crate::prof::count("gpu: elim bytes down (rows)", (std::mem::size_of::<Real>() * no) as f64);
    if bad[0] != 0 {
        crate::prof::count("gpu: elim one pass void", 1.0);
        return Ok(None);
    }
    // ---- the new rows of the coupled points; the others lose the eliminated columns
    let _tf = Tic::new("g:elim:rows");
    let mut is_cp = vec![false; npts];
    for (q, &i) in cp.iter().enumerate() {
        is_cp[i] = true;
        let p = &mut ps[i];
        let m = ms[i] as usize;
        let o = &dv.hout[ooff[q] as usize..ooff[q] as usize + m * w1];
        let mut ad = vec![0.0 as Real; m * nco];
        for r in 0..m {
            for c in 0..nco {
                ad[c * m + r] = o[r * w1 + c];
            }
            p.d[r] = o[r * w1 + nco];
        }
        p.a = M::from_vec(m, nco, ad);
    }
    for (i, p) in ps.iter_mut().enumerate() {
        if !is_cp[i] {
            crate::elim::remove_col_set(&mut p.a, ld, is_e);
        }
    }
    let stat: Vec<(Real, Real)> = (0..ncp * ne).map(|j| (dv.hstat[2 * j], dv.hstat[2 * j + 1])).collect();
    Ok(Some((stat, nt)))
}
