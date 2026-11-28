//! The kernels of the photometric front end (cuda/photo.cu) and their wrappers: conversion of a decoded image and
//! its pyramid, the candidate pixels of the cells (`cell_best`), templates kept on the device (`Front` slots), and
//! one launch for the alignments of many points (`Job`: plain alignment, trace of a point of unknown depth along an
//! epipolar curve, stereo search of a new point, template + corner test + stereo search of a new point). Each kernel
//! gives the same bits as the function of the estimator's (srif) `photo` module it replaces (tests/photo.rs compares them on
//! real images).
//!
//! What stays on the host: the camera models (predictions, warps, the places of the epipolar searches), and every
//! decision after an alignment (thresholds, bookkeeping).
use crate::Real;
use crate::ffi::Handle;
use crate::rt::*;
use std::os::raw::{c_int, c_void};

/// largest pattern (samples) and number of pyramid levels the kernels take
pub const NMAX: usize = 64;
pub const LMAX: usize = 6;
/// places of a search at most (the host gives at most 200)
pub const PMAX: usize = 207;

extern "C" {
    fn gp_ph_sizes(job: *mut c_int, res: *mut c_int, par: *mut c_int, cand: *mut c_int, linq: *mut c_int, linr: *mut c_int) -> c_int;
    fn gp_ph_conv(src: *const c_void, bpp: c_int, gamma: c_int, dst: *mut f32, npx: c_int, s: Handle) -> c_int;
    fn gp_ph_half(src: *const f32, sw: c_int, dst: *mut f32, tw: c_int, th: c_int, s: Handle) -> c_int;
    fn gp_ph_cells(d: *const f32, mask: *const u8, w: c_int, h: c_int, cell: c_int, add: Real, border: c_int, bt: c_int, g2: *mut f32, count: *mut c_int, thr: *mut f32, out: *mut c_void, s: Handle) -> c_int;
    fn gp_ph_jobs(p: *const Par, jobs: *const c_void, places: *const c_void, res: *mut c_void, nplain: c_int, nsearch: c_int, s: Handle) -> c_int;
    fn gp_ph_pre_sizes(q: *mut c_int, r: *mut c_int, c: *mut c_int) -> c_int;
    fn gp_ph_newgeo_sizes(q: *mut c_int, r: *mut c_int, p: *mut c_int) -> c_int;
    fn gp_ph_newgeo(q: *const c_void, nq: c_int, cams: *const c_void, par: *const NewPar, jobs: *mut c_void, places: *mut c_void, out: *mut c_void, s: Handle) -> c_int;
    fn gp_ph_pre(q: *const c_void, nq: c_int, cams: *const c_void, xs: *const Real, max_r: Real, rho_max: Real, lev: c_int, phd: Real, jobs: *mut c_void, places: *mut c_void, out: *mut c_void, s: Handle) -> c_int;
    fn gp_ph_lin_test(p: *const Par, q: *const c_void, r: *mut c_void, samp: *mut f32, nq: c_int, s: Handle) -> c_int;
    fn gp_ph_samp_test(d: *const f32, w: c_int, h: c_int, pos: *const Real, out: *mut f32, np: c_int, s: Handle) -> c_int;
    fn gp_ph_eig2_test(h: *const Real, out: *mut Real, nh: c_int, s: Handle) -> c_int;
}

// ---------------------------------------------------------------- structures shared with the kernels

#[repr(C)]
#[derive(Clone, Copy)]
pub struct PImg {
    pub d: *mut f32,
    pub w: i32,
    pub h: i32,
}

/// parameters of a launch (PhPar of photo.cu)
#[repr(C)]
#[derive(Clone, Copy)]
pub struct Par {
    pub py: [[PImg; LMAX]; 2],
    pub tmpl: *mut f32,
    pub tval: *mut i32,
    pub npyr: i32,
    pub r: i32,
    pub n: i32,
    pub simd: i32,
    pub sml: i32,
    pub nslot: i32,
    pub floor_g: Real,
    pub su: Real,
    pub sz: Real,
    pub corn: Real,
}

/// job modes
pub const ALIGN: i32 = 0;
pub const TRACE: i32 = 1;
pub const STEREO: i32 = 2;
pub const NEWPT: i32 = 3;

/// One job (PhJob): modes ALIGN (alignment of the template of `slot` in camera `cam` from p, levels `lev` down),
/// TRACE (the places scored, and the prediction p; the best place when clearly better and not ambiguous becomes
/// the start, at level 0; then the alignment), STEREO (the best place of the search, if any and not ambiguous, is
/// the start of an alignment at level 0), NEWPT (template of `slot` from camera `scam` at pixel p; corner test
/// when flags & 1; when the template passes and flags & 2, the search and alignment of STEREO in camera `cam`).
/// `a`: warp of the pattern, row major; `thr`: score above which the coarser levels are averaged in (PHSML).
#[repr(C)]
#[derive(Clone, Copy, Default, Debug)]
pub struct Job {
    pub a: [Real; 4],
    pub p: [Real; 2],
    pub thr: Real,
    pub slot: i32,
    pub cam: i32,
    pub lev: i32,
    pub mode: i32,
    pub np: i32,
    pub p0: i32,
    pub scam: i32,
    pub flags: i32,
}

/// Result of a job (PhRes)
#[repr(C)]
#[derive(Clone, Copy, Default, Debug)]
pub struct Res {
    /// aligned position (level 0)
    pub p: [Real; 2],
    /// start of the alignment (TRACE: the prediction after the trace; STEREO: the best place)
    pub st: [Real; 2],
    /// AlignOut.h, row major
    pub h: [Real; 4],
    pub zncc: Real,
    pub rms: Real,
    /// the alignment gave a result
    pub ok: i32,
    /// TRACE: 1 moved to the best place, 0 not; STEREO: 0 match, 1 none, 2 ambiguous; -1 no search
    pub srch: i32,
    /// NEWPT: 0 no template (or the corner linearization failed), 1 not corner-like, 3 passed
    pub tcode: i32,
    pad: i32,
}

/// (device pre) a camera: intrinsics (Kannala-Brandt k, or Aria Fisheye624 ak, ap, as_ with aria = 1), Rc' (row-major),
/// the camera position in the body
#[repr(C)]
#[derive(Clone, Copy, Default, Debug)]
pub struct CamM {
    pub fx: Real,
    pub fy: Real,
    pub cx: Real,
    pub cy: Real,
    pub ak: [Real; 6],
    pub ap: [Real; 2],
    pub as_: [Real; 4],
    pub k: [Real; 4],
    pub th_max: Real,
    pub rct: [Real; 9],
    pub tc: [Real; 3],
    pub aria: i32,
    pub pad: i32,
}
/// (device pre) a request: the point (pw, w), its host camera (rh column-major, ph), the rays of its template, the
/// score threshold of the job, the camera, whether the epipolar trace is searched, the template slot
#[repr(C)]
#[derive(Clone, Copy, Default, Debug)]
pub struct PreQ {
    pub pw: [Real; 3],
    pub w: Real,
    pub rh: [Real; 9],
    pub ph: [Real; 3],
    pub ray: [Real; 9],
    pub thr: Real,
    pub c: i32,
    pub trace: i32,
    pub slot: i32,
    pub pad: i32,
}
/// (device pre) its outcome: prediction, warp (row-major), st 0 ok or 1 + the reason it is lost, places of the trace
#[repr(C)]
#[derive(Clone, Copy, Default, Debug)]
pub struct PreR {
    pub pred: [Real; 2],
    pub a: [Real; 4],
    pub st: i32,
    pub np: i32,
}
/// (device geometry of new points) a candidate: its pixel and template slot
#[repr(C)]
#[derive(Clone, Copy, Default, Debug)]
pub struct NewQ {
    pub u: [Real; 2],
    pub slot: i32,
    pub pad: i32,
}
/// (device geometry of new points) per candidate: the three rays, the estimator coordinates, the stereo warp
/// (row-major), ok (horizon and estimator coordinates passed), st (0 no stereo search asked, 1 searched, 2 + k: not
/// searched, reason k), the places of the search
#[repr(C)]
#[derive(Clone, Copy, Default, Debug)]
pub struct NewR {
    pub ray: [Real; 9],
    pub z: [Real; 2],
    pub i2: [Real; 4],
    pub ok: i32,
    pub st: i32,
    pub np: i32,
    pub pad: i32,
}
/// (device geometry of new points) the frame attitude (column-major), the horizon test, the estimator's camera
#[repr(C)]
#[derive(Clone, Copy, Default, Debug)]
pub struct NewPar {
    pub xr: [Real; 9],
    pub hor_sin: Real,
    pub sigma: Real,
    pub rho_max: Real,
    pub thr: Real,
    pub phd: Real,
    pub hc: i32,
    pub hor_on: i32,
    pub stereo: i32,
    pub swarp: i32,
    pub corn: i32,
    pub kbe: i32,
}

/// places per job on the device (PH_PMAX of photo.cu)
const PMAX_DEV: usize = 208;

/// a cell's best pixel (g2 = 0: none)
#[repr(C)]
#[derive(Clone, Copy, Default, Debug, PartialEq)]
pub struct Cand {
    pub x: i32,
    pub y: i32,
    pub g2: f32,
}

/// (tests) a linearization at a place: level `lev` of camera `cam`, template level `lev` of `slot`
#[repr(C)]
#[derive(Clone, Copy, Default, Debug)]
pub struct LinQ {
    pub a: [Real; 4],
    pub p: [Real; 2],
    pub cam: i32,
    pub lev: i32,
    pub slot: i32,
    pub pad: i32,
}
#[repr(C)]
#[derive(Clone, Copy, Default, Debug)]
pub struct LinR {
    pub h00: Real,
    pub h10: Real,
    pub h11: Real,
    pub b0: Real,
    pub b1: Real,
    pub zncc: Real,
    pub rms: Real,
    pub ok: i32,
    pub pad: i32,
}

/// sizes of PhJob, PhRes, PhPar, PhCand, PhLinQ, PhLinR as the CUDA compiler lays them out, and as Rust does
pub fn struct_sizes() -> ([i32; 6], [usize; 6]) {
    let mut v = [0i32; 6];
    unsafe { gp_ph_sizes(&mut v[0], &mut v[1], &mut v[2], &mut v[3], &mut v[4], &mut v[5]) };
    (
        v,
        [
            std::mem::size_of::<Job>(),
            std::mem::size_of::<Res>(),
            std::mem::size_of::<Par>(),
            std::mem::size_of::<Cand>(),
            std::mem::size_of::<LinQ>(),
            std::mem::size_of::<LinR>(),
        ],
    )
}

/// switches of the alignment that the kernels read
#[derive(Clone, Copy, Debug)]
pub struct Opts {
    /// sums as lin_sums_avx2 (true) or as the scalar form
    pub simd: bool,
    pub sml: i32,
    pub floor_g: Real,
    pub su: Real,
    pub sz: Real,
    pub corn: Real,
}

/// Device-side state of the front end: the pyramids of the newest frame (two cameras), the per-camera circle masks
/// and cell candidates, the template store (slots), the buffers of the job launches.
pub struct Front {
    pub s: Stream,
    pub npyr: usize,
    pub r: i32,
    pub n: usize,
    pub o: Opts,
    pyr: [Vec<DBuf<f32>>; 2],
    /// (w, h) of each level, per camera (empty: no image yet)
    pub dims: [Vec<(usize, usize)>; 2],
    hraw: [HBuf<u8>; 2],
    raw: [DBuf<u8>; 2],
    mask: [DBuf<u8>; 2],
    mask_dims: [(usize, usize); 2],
    g2: [DBuf<f32>; 2],
    rcount: [DBuf<i32>; 2],
    rthr: [DBuf<f32>; 2],
    cells: [DBuf<Cand>; 2],
    hcells: [HBuf<Cand>; 2],
    ncells: [usize; 2],
    tmpl: DBuf<f32>,
    tval: DBuf<i32>,
    nslot: usize,
    free: Vec<i32>,
    jobs: DBuf<Job>,
    hjobs: HBuf<Job>,
    places: DBuf<[Real; 2]>,
    hplaces: HBuf<[Real; 2]>,
    res: DBuf<Res>,
    hres: HBuf<Res>,
    preq: DBuf<PreQ>,
    hpreq: HBuf<PreQ>,
    precam: DBuf<CamM>,
    prexs: DBuf<Real>,
    preo: DBuf<PreR>,
    hpreo: HBuf<PreR>,
    newq: DBuf<NewQ>,
    hnewq: HBuf<NewQ>,
    newo: DBuf<NewR>,
    hnewo: HBuf<NewR>,
    /// order of the jobs on the device (plain ones first): device index -> caller's index
    perm: Vec<usize>,
    nplain: usize,
    nsearch: usize,
    nplaces: usize,
}

impl Front {
    /// `npyr`: pyramid levels (PHLEV + 1); `r`: pattern radius (PHR)
    pub fn new(npyr: usize, r: i32, o: Opts) -> Result<Front> {
        let (c, rs) = struct_sizes();
        for k in 0..6 {
            if c[k] as usize != rs[k] {
                return Err(GpuError(format!("photo: structure {} has {} bytes in CUDA, {} in Rust", k, c[k], rs[k])));
            }
        }
        let n = ((2 * r + 1) * (2 * r + 1)) as usize;
        if npyr == 0 || npyr > LMAX || n > NMAX || r < 0 {
            return Err(GpuError(format!("photo: {} pyramid levels / pattern radius {} not supported by the kernels (at most {} levels, radius 3)", npyr, r, LMAX)));
        }
        Ok(Front {
            s: Stream::new()?,
            npyr,
            r,
            n,
            o,
            pyr: Default::default(),
            dims: Default::default(),
            hraw: Default::default(),
            raw: Default::default(),
            mask: Default::default(),
            mask_dims: [(0, 0); 2],
            g2: Default::default(),
            rcount: Default::default(),
            rthr: Default::default(),
            cells: Default::default(),
            hcells: Default::default(),
            ncells: [0; 2],
            tmpl: DBuf::new(),
            tval: DBuf::new(),
            nslot: 0,
            free: Vec::new(),
            jobs: DBuf::new(),
            hjobs: HBuf::default(),
            places: DBuf::new(),
            hplaces: HBuf::default(),
            res: DBuf::new(),
            hres: HBuf::default(),
            preq: DBuf::new(),
            hpreq: HBuf::default(),
            precam: DBuf::new(),
            prexs: DBuf::new(),
            preo: DBuf::new(),
            hpreo: HBuf::default(),
            newq: DBuf::new(),
            hnewq: HBuf::default(),
            newo: DBuf::new(),
            hnewo: HBuf::default(),
            perm: Vec::new(),
            nplain: 0,
            nsearch: 0,
            nplaces: 0,
        })
    }

    /// bytes of device memory held
    pub fn bytes(&self) -> usize {
        let mut b = self.tmpl.bytes() + self.tval.bytes() + self.jobs.bytes() + self.places.bytes() + self.res.bytes();
        for c in 0..2 {
            b += self.pyr[c].iter().map(|x| x.bytes()).sum::<usize>();
            b += self.raw[c].bytes() + self.mask[c].bytes() + self.g2[c].bytes() + self.rcount[c].bytes() + self.rthr[c].bytes() + self.cells[c].bytes();
        }
        b
    }

    pub fn sync(&self) -> Result<()> {
        self.s.sync()
    }

    /// Copies a decoded image of camera c (w x h, format `bpp` = 1: 8-bit values v standing for 257 v; 2: 16-bit
    /// values, native byte order; 3: 16-bit values, big-endian) into pinned memory and queues its upload. Then
    /// `build_pyr` (same format) converts it.
    pub fn upload_image(&mut self, c: usize, w: usize, h: usize, bpp: usize, data: &[u8]) -> Result<()> {
        self.stage_image(c, w, h, bpp, data)?;
        self.send_image(c)
    }
    /// `upload_image` in two steps: the copy into pinned memory, and the queueing of the transfer
    pub fn stage_image(&mut self, c: usize, w: usize, h: usize, bpp: usize, data: &[u8]) -> Result<()> {
        assert!((1..=3).contains(&bpp));
        assert_eq!(data.len(), w * h * if bpp == 1 { 1 } else { 2 });
        self.hraw[c].resize(data.len())?;
        self.hraw[c].copy_from_slice(data);
        if self.raw[c].len() < data.len() {
            self.raw[c].resize(data.len())?;
        }
        Ok(())
    }
    pub fn send_image(&mut self, c: usize) -> Result<()> {
        let n = self.hraw[c].len();
        self.raw[c].upload_at(0, &self.hraw[c][..n], &self.s)
    }

    /// Queues the conversion of the uploaded image of camera c (gamma: square root of the 16-bit value, otherwise
    /// value / 256) and its pyramid (2x2 means), as photo::img::load + pyramid.
    pub fn build_pyr(&mut self, c: usize, w: usize, h: usize, bpp: usize, gamma: bool) -> Result<()> {
        let mut dims = vec![(w, h)];
        for _ in 1..self.npyr {
            let (pw, ph) = *dims.last().unwrap();
            dims.push((pw / 2, ph / 2));
        }
        if self.pyr[c].len() != self.npyr {
            self.pyr[c] = (0..self.npyr).map(|_| DBuf::new()).collect();
        }
        for (l, &(lw, lh)) in dims.iter().enumerate() {
            if self.pyr[c][l].len() != lw * lh {
                self.pyr[c][l].resize(lw * lh)?;
            }
        }
        self.dims[c] = dims;
        check(unsafe { gp_ph_conv(self.raw[c].ptr() as *const c_void, bpp as c_int, gamma as c_int, self.pyr[c][0].mut_ptr(), (w * h) as c_int, self.s.handle()) }, "photo conv")?;
        for l in 1..self.npyr {
            let (sw, _) = self.dims[c][l - 1];
            let (tw, th) = self.dims[c][l];
            let src = self.pyr[c][l - 1].ptr();
            check(unsafe { gp_ph_half(src, sw as c_int, self.pyr[c][l].mut_ptr(), tw as c_int, th as c_int, self.s.handle()) }, "photo half")?;
        }
        Ok(())
    }

    /// the circle mask of camera c (1: inside the image circle; w x h), uploaded when its size changed or `force`
    pub fn has_mask(&self, c: usize, w: usize, h: usize) -> bool {
        self.mask_dims[c] == (w, h)
    }
    pub fn set_mask(&mut self, c: usize, w: usize, h: usize, m: &[u8]) -> Result<()> {
        assert_eq!(m.len(), w * h);
        self.mask[c].upload(m, &self.s)?;
        self.s.sync()?;
        self.mask_dims[c] = (w, h);
        Ok(())
    }

    /// Queues cell_best of level 0 of camera c (then `cells_download`, a sync, and `cells`).
    pub fn cells_launch(&mut self, c: usize, cell: i32, add: Real, border: i32, bt: i32) -> Result<()> {
        let (w, h) = self.dims[c][0];
        assert_eq!(self.mask_dims[c], (w, h), "photo: no mask for the image size");
        let nb = if bt > 0 {
            let bw = (w as i32 + bt - 1) / bt;
            (bw * ((h as i32 + bt - 1) / bt)) as usize
        } else {
            0
        };
        let nc = (((w as i32 + cell - 1) / cell) * ((h as i32 + cell - 1) / cell)) as usize;
        if self.g2[c].len() < w * h {
            self.g2[c].resize(w * h)?;
        }
        if self.rcount[c].len() < 1 + nb {
            self.rcount[c].resize(1 + nb)?;
            self.rthr[c].resize(1 + nb)?;
        }
        if self.cells[c].len() < nc {
            self.cells[c].resize(nc)?;
        }
        self.hcells[c].resize(nc)?;
        self.ncells[c] = nc;
        check(
            unsafe {
                gp_ph_cells(
                    self.pyr[c][0].ptr(),
                    self.mask[c].ptr(),
                    w as c_int,
                    h as c_int,
                    cell,
                    add,
                    border,
                    bt,
                    self.g2[c].mut_ptr(),
                    self.rcount[c].mut_ptr(),
                    self.rthr[c].mut_ptr(),
                    self.cells[c].mut_ptr() as *mut c_void,
                    self.s.handle(),
                )
            },
            "photo cells",
        )
    }
    /// queues the download of the cells of camera c
    pub fn cells_download(&mut self, c: usize) -> Result<()> {
        let n = self.ncells[c];
        self.cells[c].download_at(0, &mut self.hcells[c][..n], &self.s)
    }
    /// the cells of the last `cells_launch` of camera c (valid after a sync)
    pub fn cells(&self, c: usize) -> &[Cand] {
        &self.hcells[c][..self.ncells[c]]
    }

    // ---- templates

    /// a free slot of the template store (the store grows, keeping its contents; queued on the stream)
    pub fn slot_alloc(&mut self) -> Result<i32> {
        if let Some(s) = self.free.pop() {
            return Ok(s);
        }
        if self.nslot * self.npyr * self.n >= self.tmpl.len() {
            let ns = (self.nslot * 2).max(1024);
            let mut t2: DBuf<f32> = DBuf::with_len(ns * self.npyr * self.n)?;
            let mut v2: DBuf<i32> = DBuf::with_len(ns * self.npyr)?;
            if self.nslot > 0 {
                t2.copy_from(0, &self.tmpl, 0, self.nslot * self.npyr * self.n, &self.s)?;
                v2.copy_from(0, &self.tval, 0, self.nslot * self.npyr, &self.s)?;
            }
            // (the old buffers are freed after the copies: cudaFree waits for the device)
            self.s.sync()?;
            self.tmpl = t2;
            self.tval = v2;
        }
        self.nslot += 1;
        Ok(self.nslot as i32 - 1)
    }
    pub fn slot_free(&mut self, s: i32) {
        if s >= 0 {
            self.free.push(s);
        }
    }
    /// slots in use
    pub fn slots_used(&self) -> usize {
        self.nslot - self.free.len()
    }

    /// (tests) writes a template (levels; an empty level is marked missing) into slot s
    pub fn tmpl_put(&mut self, s: i32, t: &[Vec<f32>]) -> Result<()> {
        let s = s as usize;
        let mut v = vec![0f32; self.npyr * self.n];
        let mut ok = vec![0i32; self.npyr];
        for l in 0..self.npyr.min(t.len()) {
            if t[l].len() == self.n {
                v[l * self.n..(l + 1) * self.n].copy_from_slice(&t[l]);
                ok[l] = 1;
            }
        }
        self.tmpl.upload_at(s * self.npyr * self.n, &v, &self.s)?;
        self.tval.upload_at(s * self.npyr, &ok, &self.s)?;
        self.s.sync()
    }
    /// (tests) the template of slot s (missing levels empty)
    pub fn tmpl_get(&self, s: i32) -> Result<Vec<Vec<f32>>> {
        let s = s as usize;
        let mut v = vec![0f32; self.npyr * self.n];
        let mut ok = vec![0i32; self.npyr];
        self.tmpl.download_at(s * self.npyr * self.n, &mut v, &self.s)?;
        self.tval.download_at(s * self.npyr, &mut ok, &self.s)?;
        self.s.sync()?;
        Ok((0..self.npyr).map(|l| if ok[l] != 0 { v[l * self.n..(l + 1) * self.n].to_vec() } else { Vec::new() }).collect())
    }
    /// (tests) level l of camera c
    pub fn pyr_get(&self, c: usize, l: usize) -> Result<Vec<f32>> {
        let v = self.pyr[c][l].to_vec(&self.s)?;
        Ok(v)
    }

    fn par(&mut self) -> Par {
        let e = PImg { d: std::ptr::null_mut(), w: 0, h: 0 };
        let mut py = [[e; LMAX]; 2];
        for c in 0..2 {
            for l in 0..self.pyr[c].len().min(self.dims[c].len()) {
                py[c][l] = PImg { d: self.pyr[c][l].mut_ptr(), w: self.dims[c][l].0 as i32, h: self.dims[c][l].1 as i32 };
            }
        }
        Par {
            py,
            tmpl: self.tmpl.mut_ptr(),
            tval: self.tval.mut_ptr(),
            npyr: self.npyr as i32,
            r: self.r,
            n: self.n as i32,
            simd: self.o.simd as i32,
            sml: self.o.sml,
            nslot: self.nslot as i32,
            floor_g: self.o.floor_g,
            su: self.o.su,
            sz: self.o.sz,
            corn: self.o.corn,
        }
    }

    // ---- jobs

    /// Copies the jobs (plain alignments first on the device) and the places into pinned memory and queues their
    /// upload. Every slot and camera a job names must have its template / image queued before.
    pub fn jobs_upload(&mut self, jobs: &[Job], places: &[[Real; 2]]) -> Result<()> {
        self.jobs_stage(jobs, places)?;
        self.jobs_send()
    }
    /// `jobs_upload` in two steps: into pinned memory (and the device buffers sized), and the queueing of the transfer
    pub fn jobs_stage(&mut self, jobs: &[Job], places: &[[Real; 2]]) -> Result<()> {
        self.perm.clear();
        for (i, j) in jobs.iter().enumerate() {
            assert!(j.slot >= 0 && (j.slot as usize) < self.nslot, "photo job: slot {} not allocated", j.slot);
            assert!(j.np >= 0 && j.np as usize <= PMAX && j.p0 >= 0 && (j.p0 + j.np) as usize <= places.len());
            if j.mode == ALIGN {
                self.perm.push(i);
            }
        }
        self.nplain = self.perm.len();
        for (i, j) in jobs.iter().enumerate() {
            if j.mode != ALIGN {
                self.perm.push(i);
            }
        }
        self.nsearch = jobs.len() - self.nplain;
        let n = jobs.len();
        self.hjobs.resize(n.max(1))?;
        for (k, &i) in self.perm.iter().enumerate() {
            self.hjobs[k] = jobs[i];
        }
        let np = places.len();
        self.hplaces.resize(np.max(1))?;
        self.hplaces[..np].copy_from_slice(places);
        if self.jobs.len() < n.max(1) {
            self.jobs.resize(n.max(1))?;
        }
        if self.places.len() < np.max(1) {
            self.places.resize(np.max(1))?;
        }
        if self.res.len() < n.max(1) {
            self.res.resize(n.max(1))?;
        }
        self.nplaces = np;
        Ok(())
    }
    pub fn jobs_send(&mut self) -> Result<()> {
        let (n, np) = (self.nplain + self.nsearch, self.nplaces);
        self.jobs.upload_at(0, &self.hjobs[..n], &self.s)?;
        self.places.upload_at(0, &self.hplaces[..np], &self.s)
    }
    /// The live points' jobs made on the device (`ph_pre_k`): the requests (plain ones first, `nplain` of them),
    /// the two cameras, the frame (attitude column-major, position); queues the upload, the making of the jobs, the
    /// alignments and the downloads of their results and of the requests' outcomes (`pre_results` after a sync;
    /// `jobs_results` in the order of the requests)
    #[allow(clippy::too_many_arguments)]
    pub fn pre_jobs(&mut self, reqs: &[PreQ], nplain: usize, cams: &[CamM; 2], xs: &[Real; 12], max_r: Real, rho_max: Real, lev: i32, phd: Real) -> Result<()> {
        let (mut a, mut b, mut c) = (0, 0, 0);
        unsafe { gp_ph_pre_sizes(&mut a, &mut b, &mut c) };
        assert_eq!((a as usize, b as usize, c as usize), (std::mem::size_of::<PreQ>(), std::mem::size_of::<PreR>(), std::mem::size_of::<CamM>()), "photo pre: structure layouts");
        let n = reqs.len();
        self.perm.clear();
        self.perm.extend(0..n);
        self.nplain = nplain;
        self.nsearch = n - nplain;
        self.nplaces = n * PMAX_DEV;
        if n == 0 {
            return Ok(());
        }
        self.hpreq.resize(n)?;
        self.hpreq[..n].copy_from_slice(reqs);
        if self.preq.len() < n {
            self.preq.resize(n)?;
        }
        if self.preo.len() < n {
            self.preo.resize(n)?;
        }
        if self.jobs.len() < n {
            self.jobs.resize(n)?;
        }
        if self.res.len() < n {
            self.res.resize(n)?;
        }
        if self.places.len() < n * PMAX_DEV {
            self.places.resize(n * PMAX_DEV)?;
        }
        self.precam.resize(2)?;
        self.prexs.resize(12)?;
        self.preq.upload_at(0, &self.hpreq[..n], &self.s)?;
        self.precam.upload_at(0, cams, &self.s)?;
        self.prexs.upload_at(0, xs, &self.s)?;
        check(
            unsafe { gp_ph_pre(self.preq.ptr() as *const c_void, n as c_int, self.precam.ptr() as *const c_void, self.prexs.ptr(), max_r, rho_max, lev, phd, self.jobs.mut_ptr() as *mut c_void, self.places.mut_ptr() as *mut c_void, self.preo.mut_ptr() as *mut c_void, self.s.handle()) },
            "photo pre",
        )?;
        self.jobs_launch()?;
        self.jobs_download()?;
        self.hpreo.resize(n)?;
        self.preo.download_at(0, &mut self.hpreo[..n], &self.s)
    }
    /// The jobs of a batch of new-point candidates made on the device (`ph_newgeo_k`: rays, horizon, estimator
    /// coordinates, stereo warp and places), then the jobs (templates, corner tests, stereo searches) and the downloads
    /// of their results and of the geometry (`newgeo_results` after a sync; `jobs_results` in the order of `reqs`)
    pub fn newgeo_jobs(&mut self, reqs: &[NewQ], cams: &[CamM; 2], par: &NewPar) -> Result<()> {
        let (mut a, mut b, mut c) = (0, 0, 0);
        unsafe { gp_ph_newgeo_sizes(&mut a, &mut b, &mut c) };
        assert_eq!((a as usize, b as usize, c as usize), (std::mem::size_of::<NewQ>(), std::mem::size_of::<NewR>(), std::mem::size_of::<NewPar>()), "photo newgeo: structure layouts");
        let n = reqs.len();
        self.perm.clear();
        self.perm.extend(0..n);
        self.nplain = 0;
        self.nsearch = n;
        self.nplaces = n * PMAX_DEV;
        if n == 0 {
            return Ok(());
        }
        for r in reqs {
            assert!(r.slot >= 0 && (r.slot as usize) < self.nslot, "photo newgeo: slot {} not allocated", r.slot);
        }
        self.hnewq.resize(n)?;
        self.hnewq[..n].copy_from_slice(reqs);
        if self.newq.len() < n {
            self.newq.resize(n)?;
        }
        if self.newo.len() < n {
            self.newo.resize(n)?;
        }
        if self.jobs.len() < n {
            self.jobs.resize(n)?;
        }
        if self.res.len() < n {
            self.res.resize(n)?;
        }
        if self.places.len() < n * PMAX_DEV {
            self.places.resize(n * PMAX_DEV)?;
        }
        self.precam.resize(2)?;
        self.newq.upload_at(0, &self.hnewq[..n], &self.s)?;
        self.precam.upload_at(0, cams, &self.s)?;
        check(
            unsafe { gp_ph_newgeo(self.newq.ptr() as *const c_void, n as c_int, self.precam.ptr() as *const c_void, par, self.jobs.mut_ptr() as *mut c_void, self.places.mut_ptr() as *mut c_void, self.newo.mut_ptr() as *mut c_void, self.s.handle()) },
            "photo newgeo",
        )?;
        self.jobs_launch()?;
        self.jobs_download()?;
        self.hnewo.resize(n)?;
        self.newo.download_at(0, &mut self.hnewo[..n], &self.s)
    }
    /// the geometry of the candidates of `newgeo_jobs` (after a sync)
    pub fn newgeo_results(&self) -> &[NewR] {
        &self.hnewo[..self.nsearch]
    }
    /// the outcomes of the requests of `pre_jobs` (after a sync)
    pub fn pre_results(&self) -> &[PreR] {
        &self.hpreo[..self.nplain + self.nsearch]
    }
    /// queues the launch of the uploaded jobs
    pub fn jobs_launch(&mut self) -> Result<()> {
        let p = self.par();
        check(
            unsafe { gp_ph_jobs(&p, self.jobs.ptr() as *const c_void, self.places.ptr() as *const c_void, self.res.mut_ptr() as *mut c_void, self.nplain as c_int, self.nsearch as c_int, self.s.handle()) },
            "photo jobs",
        )
    }
    /// queues the download of the results
    pub fn jobs_download(&mut self) -> Result<()> {
        let n = self.nplain + self.nsearch;
        self.hres.resize(n.max(1))?;
        self.res.download_at(0, &mut self.hres[..n], &self.s)
    }
    /// the results in the order of the jobs given to `jobs_upload` (after a sync)
    pub fn jobs_results(&self) -> Vec<Res> {
        let n = self.nplain + self.nsearch;
        let mut out = vec![Res::default(); n];
        for (k, &i) in self.perm.iter().enumerate() {
            out[i] = self.hres[k];
        }
        out
    }
    /// upload, launch, download, sync
    pub fn run_jobs(&mut self, jobs: &[Job], places: &[[Real; 2]]) -> Result<Vec<Res>> {
        self.jobs_upload(jobs, places)?;
        self.jobs_launch()?;
        self.jobs_download()?;
        self.s.sync()?;
        Ok(self.jobs_results())
    }

    // ---- tests

    /// linearizations (and the samples: 3 n floats per query, values, gx, gy) at the queries
    pub fn lin_test(&mut self, q: &[LinQ]) -> Result<(Vec<LinR>, Vec<f32>)> {
        let mut dq: DBuf<LinQ> = DBuf::new();
        dq.upload(q, &self.s)?;
        let mut dr: DBuf<LinR> = DBuf::with_len(q.len().max(1))?;
        let mut ds: DBuf<f32> = DBuf::with_len((3 * self.n * q.len()).max(1))?;
        let p = self.par();
        check(unsafe { gp_ph_lin_test(&p, dq.ptr() as *const c_void, dr.mut_ptr() as *mut c_void, ds.mut_ptr(), q.len() as c_int, self.s.handle()) }, "photo lin test")?;
        let mut r = dr.to_vec(&self.s)?;
        r.truncate(q.len());
        let mut sm = ds.to_vec(&self.s)?;
        sm.truncate(3 * self.n * q.len());
        Ok((r, sm))
    }
    /// Img::samp at positions of level l of camera c: (v, gx, gy) per position
    pub fn samp_test(&self, c: usize, l: usize, pos: &[[Real; 2]]) -> Result<Vec<f32>> {
        let mut dp: DBuf<[Real; 2]> = DBuf::new();
        dp.upload(pos, &self.s)?;
        let mut d: DBuf<f32> = DBuf::with_len((3 * pos.len()).max(1))?;
        let (w, h) = self.dims[c][l];
        check(unsafe { gp_ph_samp_test(self.pyr[c][l].ptr(), w as c_int, h as c_int, dp.ptr() as *const Real, d.mut_ptr(), pos.len() as c_int, self.s.handle()) }, "photo samp test")?;
        let mut v = d.to_vec(&self.s)?;
        v.truncate(3 * pos.len());
        Ok(v)
    }
}

/// (tests) eig2 of the lower triangles (m00, m10, m11): (lam0, lam1, v00, v01, v10, v11) each
pub fn eig2_test(h: &[[Real; 3]], s: &Stream) -> Result<Vec<[Real; 6]>> {
    let mut dh: DBuf<[Real; 3]> = DBuf::new();
    dh.upload(h, s)?;
    let mut d: DBuf<[Real; 6]> = DBuf::with_len(h.len().max(1))?;
    check(unsafe { gp_ph_eig2_test(dh.ptr() as *const Real, d.mut_ptr() as *mut Real, h.len() as c_int, s.handle()) }, "photo eig2 test")?;
    let mut v = d.to_vec(s)?;
    v.truncate(h.len());
    Ok(v)
}
