//! The kernels of the corner tracker (cuda/track.cu) and their wrappers: histogram equalization, the padded
//! pyramid with Scharr derivatives (`DevPyr`), the minimum-eigenvalue corner response, bilinear remap, and
//! pyramidal Lucas-Kanade for a batch of searches (`LkBatch`). Each kernel gives the same bits as the function of
//! srif-track it replaces (tests/track.rs compares them on real images).
//!
//! Device memory of images and pyramids comes from a pool (`PBuf`): a buffer dropped goes to a pending list and is
//! handed out again only after `pool_recycle()`, which the caller invokes at a point where all work queued so far
//! has completed (e.g. after synchronizing every stream). So a pyramid dropped while a kernel may still read it is
//! never overwritten, and no cudaFree (which synchronizes the device) happens during a run.
use crate::ffi::Handle;
use crate::rt::*;
use std::os::raw::{c_int, c_void};
use std::sync::Mutex;

pub const MAXLEV: usize = 6;
pub const MAXWIN: usize = 31;

extern "C" {
    fn gp_trk_equalize(src: *const u8, dst: *mut u8, n: c_int, hist: *mut i32, s: Handle) -> c_int;
    fn gp_trk_pyrdown(src: *const u8, w: c_int, h: c_int, dst: *mut u8, s: Handle) -> c_int;
    fn gp_trk_pad(src: *const u8, w: c_int, h: c_int, b: c_int, stride: c_int, img: *mut u8, dx: *mut i16, dy: *mut i16, deriv: c_int, s: Handle) -> c_int;
    fn gp_trk_min_eig(src: *const u8, w: c_int, h: c_int, block: c_int, k0: f32, k1: f32, prod: *mut f32, rows: *mut f64, out: *mut f32, s: Handle) -> c_int;
    fn gp_trk_remap(src: *const u8, sw: c_int, sh: c_int, mapx: *const f32, mapy: *const f32, n: c_int, dst: *mut u8, s: Handle) -> c_int;
    fn gp_trk_lk(tab: *const c_void, jobs: *const c_void, out: *mut c_void, n: c_int, win: c_int, max_iter: c_int, eps: f32, min_eig: f32, s: Handle) -> c_int;
    fn gp_trk_sizes(v: *mut c_int) -> c_int;
    fn gp_trk_cand(eig: *const f32, mask: *const u8, w: c_int, h: c_int, quality: f64, mx: *mut i32, count: *mut i32, out: *mut c_void, cap: c_int, s: Handle) -> c_int;
}

// ---------------------------------------------------------------- structures shared with the kernels

/// one padded level on the device (device pointers)
#[repr(C)]
#[derive(Clone, Copy)]
pub struct TLevel {
    pub img: *const u8,
    pub dx: *const i16,
    pub dy: *const i16,
    pub w: i32,
    pub h: i32,
    pub b: i32,
    pub stride: i32,
}

/// a pyramid as the search kernel reads it
#[repr(C)]
#[derive(Clone, Copy)]
pub struct TPyr {
    pub lv: [TLevel; MAXLEV],
    pub nlev: i32,
    pad: [i32; 3],
}

impl Default for TPyr {
    fn default() -> Self {
        let l = TLevel { img: std::ptr::null(), dx: std::ptr::null(), dy: std::ptr::null(), w: 0, h: 0, b: 0, stride: 0 };
        TPyr { lv: [l; MAXLEV], nlev: 0, pad: [0; 3] }
    }
}

/// One job of the search kernel (indices into the pyramid table): A = lk(P -> Q, p), B = lk(Q -> P, A); with
/// r >= 0 also C = lk(R -> Q, refp, start A), D = lk(Q -> R, C, start refp).
#[repr(C)]
#[derive(Clone, Copy, Default, Debug)]
pub struct TJob {
    pub pi: i32,
    pub qi: i32,
    pub ri: i32,
    pad: i32,
    pub p: [f32; 2],
    pub refp: [f32; 2],
}

impl TJob {
    pub fn new(pi: i32, qi: i32, ri: i32, p: [f32; 2], refp: [f32; 2]) -> TJob {
        TJob { pi, qi, ri, pad: 0, p, refp }
    }
}

/// results of a job: places and statuses of the searches A, B, C, D (C, D zero without R)
#[repr(C)]
#[derive(Clone, Copy, Default, Debug)]
pub struct TOut {
    pub a: [f32; 2],
    pub b: [f32; 2],
    pub c: [f32; 2],
    pub d: [f32; 2],
    pub sa: i32,
    pub sb: i32,
    pub sc: i32,
    pub sd: i32,
}

/// (sizes of TLevel, TPyr, TJob, TOut as the CUDA compiler lays them out, as Rust does)
pub fn struct_sizes() -> ([i32; 4], [usize; 4]) {
    let mut v = [0i32; 4];
    unsafe { gp_trk_sizes(v.as_mut_ptr()) };
    (v, [std::mem::size_of::<TLevel>(), std::mem::size_of::<TPyr>(), std::mem::size_of::<TJob>(), std::mem::size_of::<TOut>()])
}

// ---------------------------------------------------------------- device memory pool

struct Pool {
    free: Vec<DBuf<u8>>,
    pending: Vec<DBuf<u8>>,
    bytes: usize,
}

static POOL: Mutex<Pool> = Mutex::new(Pool { free: Vec::new(), pending: Vec::new(), bytes: 0 });

/// A device byte buffer from the pool (see the module comment).
pub struct PBuf {
    b: Option<DBuf<u8>>,
}

impl PBuf {
    /// a buffer of at least n bytes (a free one of the pool if one fits, else a new allocation)
    pub fn get(n: usize) -> Result<PBuf> {
        let mut p = POOL.lock().unwrap();
        // the smallest free buffer that is large enough
        let mut best: Option<usize> = None;
        for (i, b) in p.free.iter().enumerate() {
            if b.bytes() >= n && best.map_or(true, |j| b.bytes() < p.free[j].bytes()) {
                best = Some(i);
            }
        }
        let mut b = match best {
            Some(i) => p.free.swap_remove(i),
            None => {
                let b = DBuf::<u8>::with_len(n)?;
                p.bytes += b.bytes();
                b
            }
        };
        drop(p);
        b.resize(n)?;
        Ok(PBuf { b: Some(b) })
    }
    pub fn len(&self) -> usize {
        self.b.as_ref().unwrap().len()
    }
    pub fn is_empty(&self) -> bool {
        self.len() == 0
    }
    pub fn buf(&self) -> &DBuf<u8> {
        self.b.as_ref().unwrap()
    }
    pub fn buf_mut(&mut self) -> &mut DBuf<u8> {
        self.b.as_mut().unwrap()
    }
    pub fn ptr(&self) -> *const u8 {
        self.buf().ptr()
    }
    pub fn mut_ptr(&mut self) -> *mut u8 {
        self.buf_mut().mut_ptr()
    }
}

impl Drop for PBuf {
    fn drop(&mut self) {
        if let Some(b) = self.b.take() {
            if let Ok(mut p) = POOL.lock() {
                p.pending.push(b);
            }
        }
    }
}

/// Makes the buffers dropped so far available again. Call only when no queued work can still use them.
pub fn pool_recycle() {
    let mut p = POOL.lock().unwrap();
    let mut v = std::mem::take(&mut p.pending);
    p.free.append(&mut v);
}

/// bytes of device memory held by the pool (in use, pending and free)
pub fn pool_bytes() -> usize {
    POOL.lock().unwrap().bytes
}

// ---------------------------------------------------------------- transfer timing

/// Device time of host-device copies, measured with events around each copy (only when enabled).
#[derive(Default)]
pub struct XferTimer {
    ev: Vec<Event>,
    used: usize,
    pairs: Vec<(usize, usize)>,
    pub bytes: usize,
}

impl XferTimer {
    fn ev(&mut self) -> Result<usize> {
        if self.used == self.ev.len() {
            self.ev.push(Event::new()?);
        }
        self.used += 1;
        Ok(self.used - 1)
    }
    /// event before a copy
    pub fn begin(&mut self, s: &Stream) -> Result<usize> {
        let i = self.ev()?;
        self.ev[i].record(s)?;
        Ok(i)
    }
    /// event after it
    pub fn end(&mut self, i0: usize, bytes: usize, s: &Stream) -> Result<()> {
        let i = self.ev()?;
        self.ev[i].record(s)?;
        self.pairs.push((i0, i));
        self.bytes += bytes;
        Ok(())
    }
    /// milliseconds of all copies since the last call (their stream must have been synchronized), and reset
    pub fn take_ms(&mut self) -> Result<f64> {
        let mut t = 0.0;
        for &(a, b) in &self.pairs {
            t += self.ev[b].since(&self.ev[a])? as f64;
        }
        self.pairs.clear();
        self.used = 0;
        Ok(t)
    }
}

/// asynchronous upload (timed if `tm` is given)
pub fn h2d<T: Copy>(dst: &mut DBuf<T>, off: usize, src: &[T], s: &Stream, tm: Option<&mut XferTimer>) -> Result<()> {
    match tm {
        Some(t) => {
            let i = t.begin(s)?;
            dst.upload_at(off, src, s)?;
            t.end(i, std::mem::size_of_val(src), s)
        }
        None => dst.upload_at(off, src, s),
    }
}

/// asynchronous download (timed if `tm` is given)
pub fn d2h<T: Copy>(src: &DBuf<T>, off: usize, dst: &mut [T], s: &Stream, tm: Option<&mut XferTimer>) -> Result<()> {
    match tm {
        Some(t) => {
            let i = t.begin(s)?;
            let n = std::mem::size_of_val(dst);
            src.download_at(off, dst, s)?;
            t.end(i, n, s)
        }
        None => src.download_at(off, dst, s),
    }
}

// ---------------------------------------------------------------- image operations

/// cv::equalizeHist of the w*h image at `src` into `dst` (both device buffers of at least n bytes);
/// `hist`: work array (256 ints).
pub fn equalize(src: &DBuf<u8>, dst: &mut DBuf<u8>, n: usize, hist: &mut DBuf<i32>, s: &Stream) -> Result<()> {
    assert!(src.len() >= n && dst.len() >= n);
    if hist.len() < 256 {
        hist.resize(256)?;
    }
    check(unsafe { gp_trk_equalize(src.ptr(), dst.mut_ptr(), n as c_int, hist.mut_ptr(), s.handle()) }, "equalize")
}

/// sizes of the levels of a pyramid as srif_track::img::Pyr::build makes them
pub fn pyr_levels(w: usize, h: usize, win: usize, max_level: usize) -> Vec<(usize, usize)> {
    let mut v = vec![(w, h)];
    let (mut cw, mut ch) = (w, h);
    for _ in 0..max_level {
        if (cw + 1) / 2 <= win || (ch + 1) / 2 <= win {
            break;
        }
        cw = (cw + 1) / 2;
        ch = (ch + 1) / 2;
        v.push((cw, ch));
    }
    v
}

fn align(n: usize) -> usize {
    (n + 255) & !255
}

/// A pyramid on the device: levels padded by `b` = window pixels (image reflected into the border), with Scharr
/// derivatives, as srif_track::img::Pyr. One pool buffer holds all levels (and the unpadded smaller images).
pub struct DevPyr {
    buf: PBuf,
    pub desc: TPyr,
    pub w: usize,
    pub h: usize,
    /// byte offsets of (img, dx, dy) per level in `buf`
    off: Vec<(usize, usize, usize)>,
}
unsafe impl Send for DevPyr {}
unsafe impl Sync for DevPyr {}

impl DevPyr {
    /// Builds the pyramid of the w*h image at device address `src` (as Pyr::build(g, win, max_level, deriv)).
    pub fn build(src: &DBuf<u8>, w: usize, h: usize, win: usize, max_level: usize, deriv: bool, s: &Stream) -> Result<DevPyr> {
        assert!(src.len() >= w * h && w >= 2 && h >= 2);
        let lv = pyr_levels(w, h, win, max_level);
        assert!(lv.len() <= MAXLEV, "too many pyramid levels for the GPU path");
        let b = win;
        let mut off = Vec::new();
        let mut tmp = Vec::new();
        let mut n = 0usize;
        for &(lw, lh) in &lv {
            let a = (lw + 2 * b) * (lh + 2 * b);
            let oi = n;
            n = align(n + a);
            let (ox, oy) = if deriv {
                let ox = n;
                n = align(n + 2 * a);
                let oy = n;
                n = align(n + 2 * a);
                (ox, oy)
            } else {
                (0, 0)
            };
            off.push((oi, ox, oy));
        }
        for &(lw, lh) in &lv[1..] {
            tmp.push(n);
            n = align(n + lw * lh);
        }
        let mut buf = PBuf::get(n)?;
        let base = buf.mut_ptr();
        let mut desc = TPyr::default();
        desc.nlev = lv.len() as i32;
        for (l, &(lw, lh)) in lv.iter().enumerate() {
            let stride = lw + 2 * b;
            let (oi, ox, oy) = off[l];
            let lsrc: *const u8 = if l == 0 {
                src.ptr()
            } else {
                let (pw, ph) = lv[l - 1];
                let psrc: *const u8 = if l == 1 { src.ptr() } else { unsafe { base.add(tmp[l - 2]) } };
                let dst = unsafe { base.add(tmp[l - 1]) };
                check(unsafe { gp_trk_pyrdown(psrc, pw as c_int, ph as c_int, dst, s.handle()) }, "pyrdown")?;
                dst
            };
            let (img, dx, dy) = unsafe {
                (base.add(oi), if deriv { base.add(ox) as *mut i16 } else { std::ptr::null_mut() }, if deriv { base.add(oy) as *mut i16 } else { std::ptr::null_mut() })
            };
            check(
                unsafe { gp_trk_pad(lsrc, lw as c_int, lh as c_int, b as c_int, stride as c_int, img, dx, dy, deriv as c_int, s.handle()) },
                "pad level",
            )?;
            desc.lv[l] = TLevel { img, dx, dy, w: lw as i32, h: lh as i32, b: b as i32, stride: stride as i32 };
        }
        Ok(DevPyr { buf, desc, w, h, off })
    }
    pub fn nlev(&self) -> usize {
        self.desc.nlev as usize
    }
    pub fn bytes(&self) -> usize {
        self.buf.len()
    }
    /// level l to the host: (w, h, b, stride, padded image, dx, dy) (synchronizes the stream; for tests)
    pub fn level_host(&self, l: usize, s: &Stream) -> Result<(usize, usize, usize, usize, Vec<u8>, Vec<i16>, Vec<i16>)> {
        let d = &self.desc.lv[l];
        let a = d.stride as usize * (d.h + 2 * d.b) as usize;
        let mut img = vec![0u8; a];
        self.buf.buf().download_at(self.off[l].0, &mut img, s)?;
        let (mut dx, mut dy) = (Vec::new(), Vec::new());
        if !d.dx.is_null() {
            let mut bx = vec![0u8; 2 * a];
            let mut by = vec![0u8; 2 * a];
            self.buf.buf().download_at(self.off[l].1, &mut bx, s)?;
            self.buf.buf().download_at(self.off[l].2, &mut by, s)?;
            s.sync()?;
            dx = bx.chunks_exact(2).map(|c| i16::from_ne_bytes([c[0], c[1]])).collect();
            dy = by.chunks_exact(2).map(|c| i16::from_ne_bytes([c[0], c[1]])).collect();
        }
        s.sync()?;
        Ok((d.w as usize, d.h as usize, d.b as usize, d.stride as usize, img, dx, dy))
    }
}

/// work arrays of the corner response
#[derive(Default)]
pub struct EigWork {
    prod: DBuf<f32>,
    rows: DBuf<f64>,
}

impl EigWork {
    pub fn bytes(&self) -> usize {
        self.prod.bytes() + self.rows.bytes()
    }
}

/// cv::cornerMinEigenVal(img, block, 3) as srif_track::corners::min_eigen_val: `out` gets w*h floats.
pub fn min_eigen(src: &DBuf<u8>, w: usize, h: usize, block: usize, out: &mut DBuf<f32>, work: &mut EigWork, s: &Stream) -> Result<()> {
    assert!(w >= 2 && h >= 2 && block % 2 == 1 && block / 2 < w && block / 2 < h && src.len() >= w * h);
    let scale = 1.0f64 / (4.0 * block as f64 * 255.0);
    let k1 = scale as f32;
    let k0 = (2.0 * scale) as f32;
    let n = w * h;
    if out.len() < n {
        out.resize(n)?;
    }
    if work.prod.len() < 3 * n {
        work.prod.resize(3 * n)?;
    }
    if work.rows.len() < 3 * n {
        work.rows.resize(3 * n)?;
    }
    check(
        unsafe { gp_trk_min_eig(src.ptr(), w as c_int, h as c_int, block as c_int, k0, k1, work.prod.mut_ptr(), work.rows.mut_ptr(), out.mut_ptr(), s.handle()) },
        "min_eig",
    )
}

/// Work arrays and pinned buffers of `corner_candidates`.
#[derive(Default)]
pub struct CandWork {
    mask_h: HBuf<u8>,
    mask: DBuf<u8>,
    ints: DBuf<i32>,
    ints_h: HBuf<i32>,
    out: DBuf<[u32; 2]>,
    out_h: HBuf<[u32; 2]>,
}

/// pairs downloaded with the count (more need a second copy)
const CAND_FIRST: usize = 8192;

/// The candidates of srif_track::corners::good_features_eig(eig, w, h, _, quality, _, mask): (response, pixel index)
/// of the local maxima above quality x the largest response under the mask, in no particular order (the host
/// sorts them in `select_corners`). `eig`: the device response (from `min_eigen`, same stream). Synchronizes.
pub fn corner_candidates(eig: &DBuf<f32>, w: usize, h: usize, mask: &[u8], quality: f64, work: &mut CandWork, s: &Stream, tm: Option<&mut XferTimer>) -> Result<Vec<(f32, u32)>> {
    let n = w * h;
    assert!(mask.len() == n && eig.len() >= n);
    let mut tm = tm;
    work.mask_h.resize(n)?;
    work.mask_h.copy_from_slice(mask);
    if work.mask.len() < n {
        work.mask.resize(n)?;
    }
    h2d(&mut work.mask, 0, &work.mask_h[..n], s, tm.as_deref_mut())?;
    if work.ints.len() < 2 {
        work.ints.resize(2)?;
    }
    if work.out.len() < n {
        work.out.resize(n)?;
    }
    let ip = work.ints.mut_ptr();
    check(
        unsafe { gp_trk_cand(eig.ptr(), work.mask.ptr(), w as c_int, h as c_int, quality, ip, ip.add(1), work.out.mut_ptr() as *mut c_void, n as c_int, s.handle()) },
        "corner candidates",
    )?;
    work.ints_h.resize(2)?;
    let first = CAND_FIRST.min(n);
    work.out_h.resize(n)?;
    d2h(&work.ints, 0, &mut work.ints_h[..2], s, tm.as_deref_mut())?;
    d2h(&work.out, 0, &mut work.out_h[..first], s, tm.as_deref_mut())?;
    s.sync()?;
    let cnt = (work.ints_h[1].max(0) as usize).min(n);
    if cnt > first {
        d2h(&work.out, first, &mut work.out_h[first..cnt], s, tm.as_deref_mut())?;
        s.sync()?;
    }
    Ok(work.out_h[..cnt].iter().map(|p| (f32::from_bits(p[0]), p[1])).collect())
}

/// cv::remap(src, mapx, mapy, INTER_LINEAR, BORDER_CONSTANT 0) as srif_track::img::remap_linear: `dst` gets the
/// n = mapx.len() pixels.
pub fn remap(src: &DBuf<u8>, sw: usize, sh: usize, mapx: &DBuf<f32>, mapy: &DBuf<f32>, dst: &mut DBuf<u8>, s: &Stream) -> Result<()> {
    let n = mapx.len();
    assert!(mapy.len() == n && src.len() >= sw * sh);
    if dst.len() < n {
        dst.resize(n)?;
    }
    check(unsafe { gp_trk_remap(src.ptr(), sw as c_int, sh as c_int, mapx.ptr(), mapy.ptr(), n as c_int, dst.mut_ptr(), s.handle()) }, "remap")
}

// ---------------------------------------------------------------- Lucas-Kanade batch

/// parameters of the search (srif_track::lk::LkParams)
#[derive(Clone, Copy, Debug)]
pub struct LkPrm {
    pub win: usize,
    pub max_iter: usize,
    pub eps: f32,
    pub min_eig: f32,
}

/// A batch of searches: the pyramid table and the jobs go up in one copy, one kernel launch, the results come down
/// in one copy. Buffers are kept between batches.
#[derive(Default)]
pub struct LkBatch {
    hin: HBuf<u8>,
    din: DBuf<u8>,
    hout: HBuf<TOut>,
    dout: DBuf<TOut>,
    n: usize,
}

impl LkBatch {
    /// queues the batch (asynchronous: the results are valid after the stream's sync)
    pub fn launch(&mut self, tab: &[TPyr], jobs: &[TJob], prm: &LkPrm, s: &Stream, tm: Option<&mut XferTimer>) -> Result<()> {
        assert!(prm.win <= MAXWIN);
        self.n = jobs.len();
        if jobs.is_empty() {
            return Ok(());
        }
        for j in jobs {
            assert!(j.pi >= 0 && (j.pi as usize) < tab.len() && j.qi >= 0 && (j.qi as usize) < tab.len() && j.ri < tab.len() as i32);
        }
        let tb = std::mem::size_of_val(tab);
        let jo = align(tb);
        let nb = jo + std::mem::size_of_val(jobs);
        self.hin.resize(nb)?;
        unsafe {
            std::ptr::copy_nonoverlapping(tab.as_ptr() as *const u8, self.hin.as_mut_ptr(), tb);
            std::ptr::copy_nonoverlapping(jobs.as_ptr() as *const u8, self.hin.as_mut_ptr().add(jo), std::mem::size_of_val(jobs));
        }
        if self.din.len() < nb {
            self.din.resize(nb)?;
        }
        self.hout.resize(jobs.len())?;
        if self.dout.len() < jobs.len() {
            self.dout.resize(jobs.len())?;
        }
        let mut tm = tm;
        h2d(&mut self.din, 0, &self.hin[..nb], s, tm.as_deref_mut())?;
        let base = self.din.ptr();
        check(
            unsafe {
                gp_trk_lk(
                    base as *const c_void,
                    base.add(jo) as *const c_void,
                    self.dout.mut_ptr() as *mut c_void,
                    jobs.len() as c_int,
                    prm.win as c_int,
                    prm.max_iter as c_int,
                    prm.eps,
                    prm.min_eig,
                    s.handle(),
                )
            },
            "lk",
        )?;
        let n = jobs.len();
        d2h(&self.dout, 0, &mut self.hout[..n], s, tm)
    }
    /// the results of the last batch (after the stream's sync)
    pub fn results(&self) -> &[TOut] {
        &self.hout[..self.n]
    }
    /// launch, sync, results
    pub fn run(&mut self, tab: &[TPyr], jobs: &[TJob], prm: &LkPrm, s: &Stream, tm: Option<&mut XferTimer>) -> Result<&[TOut]> {
        self.launch(tab, jobs, prm, s, tm)?;
        s.sync()?;
        Ok(self.results())
    }
}
