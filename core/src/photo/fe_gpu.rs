//! The GPU path of the front end (GPU=1 with the stage `photo`, see crate::gpu): the image work on the device, the
//! logic on the host, the same results as the CPU path (kernels in ../gpu/cuda/photo.cu give the bits of the CPU
//! functions; tests in ../gpu/tests/photo.rs).
//!
//! - load: the PNG files are decoded on the host (in the background with PHPRE, as the CPU path does) and the raw
//!   8- or 16-bit samples go up; conversion (gamma), pyramid and the cell candidates (`cell_best`, with the circle
//!   mask of the camera computed once on the host with the CPU's hypot) are computed on the device; the cells come
//!   down.
//! - live points: the host computes, per point, what `View::obs` computes before the alignment (prediction, warp,
//!   the places of the epipolar trace) for the host camera and, when the CPU path may need it, the other camera
//!   (stereo observation or cross-camera following); all alignments of the frame are one launch (the trace's search
//!   and decision run inside it); the host then takes the results in exactly the order and under the conditions of
//!   the CPU loop (`obs_post`), so counters and observations are the CPU path's. The alignment in the other camera is
//!   computed for every point that may need it (it has no side effects when it is not used).
//! - new points: per batch of candidates (the batches of the CPU path), the host computes rays, the estimator
//!   coordinates and the places of the stereo search; one launch makes the templates (into device slots), the
//!   corner test, the stereo search and its alignment; the host takes the results in the CPU's order.
//! - templates stay on the device: a point owns a slot (`PPt::slot`) from creation until `drop_pt`; `PPt::t` is
//!   empty on this path.
//! Not on this path (refused at setup): REACQ (the search for lost points reads the pyramids on the host) and PHRELIN.
//!
//! Timers (PROF=1, FRAMETIMES): the stages of the CPU path (p:photo, p:photo:load, p:photo:track, p:photo:new) and,
//! within them, host wall times of the GPU work: p:gpu:up (staging into pinned memory, queueing the upload and, for
//! the jobs, waiting for it), p:gpu:kern (launch and wait; p:gpu:kern:track / p:gpu:kern:new by stage), p:gpu:down
//! (download and wait), p:gpu:wait (waiting for the image work of `load`, which is queued without waiting and
//! overlaps the host's preparation of the live points), p:gpu:jobs (packing the jobs). The device times of the
//! transfers and kernels (CUDA events) are summed per frame and printed by photo_done ("photo GPU device time").
use crate::Real;
use super::align::{sqrt_info, M2};
use super::cand::Cand;
use super::track::{Nc, Tr, View};
use super::{Cnt, PPt, Photo, PHD};
use crate::gpu::dev::photo as gp;
use crate::mat::*;
use crate::nav::Nav;
use crate::points::{Fr, Ob, Win};
use crate::prof::Tic;
use rayon::prelude::*;

/// decoded image of one camera: (w, h, bytes per sample, samples)
pub(crate) type Raw = (usize, usize, usize, Vec<u8>);

pub(crate) struct PhGpu {
    pub fr: gp::Front,
    /// largest number of template slots in use, launches, jobs
    pub max_slots: usize,
    pub launches: i64,
    pub jobs: i64,
    pub mem_peak: usize,
    /// events around the parts of the work queued (device times)
    ev: Vec<gp_rt::Event>,
    /// the image work of the frame is queued and not waited for yet
    pending_load: bool,
    /// device times (ms) of the current frame: uploads, kernels of the load, of the live points, of the new points,
    /// downloads; and per frame
    dev: [f64; 5],
    dev_frames: Vec<[f64; 5]>,
}
use crate::gpu::dev as gp_rt;

fn fatal(e: crate::gpu::dev::GpuError) -> ! {
    eprintln!("GPU (photo): {}", e);
    std::process::exit(3);
}
trait OrDie<T> {
    fn or_die(self) -> T;
}
impl<T> OrDie<T> for crate::gpu::dev::Result<T> {
    fn or_die(self) -> T {
        match self {
            Ok(v) => v,
            Err(e) => fatal(e),
        }
    }
}

impl PhGpu {
    pub fn new(ph: &Photo) -> Result<PhGpu, String> {
        let o = &ph.o;
        if o.reacq != 0 || o.relin > 0 {
            return Err("REACQ and PHRELIN are not on the GPU path of the front end (run without GPU=1 or with GPUSTAGES without photo)".into());
        }
        if o.rt_n > 0 {
            return Err("PHRETRY is not on the GPU path of the front end (run without GPU=1 or with GPUSTAGES without photo)".into());
        }
        let opts = gp::Opts { simd: crate::mat::simd(), sml: o.sml, floor_g: o.floor, su: o.su, sz: o.sz, corn: o.corn };
        let fr = gp::Front::new(o.lev as usize + 1, ph.pat.r, opts).map_err(|e| e.to_string())?;
        let ev = (0..4).map(|_| gp_rt::Event::new()).collect::<Result<Vec<_>, _>>().map_err(|e| e.to_string())?;
        Ok(PhGpu { fr, max_slots: 0, launches: 0, jobs: 0, mem_peak: 0, ev, pending_load: false, dev: [0.0; 5], dev_frames: Vec::new() })
    }

    fn rec(&self, i: usize) {
        self.ev[i].record(&self.fr.s).or_die();
    }
    /// device times between the four events (all completed): up, kernel, down into dev[0], dev[k], dev[4]
    fn take_dev(&mut self, k: usize) {
        let t = |a: usize, b: usize| self.ev[b].since(&self.ev[a]).or_die() as f64;
        let (up, kern, down) = (t(0, 1), t(1, 2), t(2, 3));
        self.dev[0] += up;
        self.dev[k] += kern;
        self.dev[4] += down;
    }

    /// runs the jobs: upload, launch, download, each synchronized and timed on the host (p:gpu:up, p:gpu:kern with
    /// `kname` within it, p:gpu:down) and on the device (events; dev[k] for the kernel)
    fn run(&mut self, jobs: &[gp::Job], places: &[[Real; 2]], kname: &'static str, k: usize) -> Vec<gp::Res> {
        if jobs.is_empty() {
            return Vec::new();
        }
        self.wait_load();
        self.launches += 1;
        self.jobs += jobs.len() as i64;
        {
            let _t = Tic::new("p:gpu:up");
            self.fr.jobs_stage(jobs, places).or_die();
            self.rec(0);
            self.fr.jobs_send().or_die();
            self.rec(1);
            self.fr.sync().or_die();
        }
        {
            let _t = Tic::new("p:gpu:kern");
            let _t2 = Tic::new(kname);
            self.fr.jobs_launch().or_die();
            self.rec(2);
            self.fr.sync().or_die();
        }
        let _t = Tic::new("p:gpu:down");
        self.fr.jobs_download().or_die();
        self.rec(3);
        self.fr.sync().or_die();
        self.take_dev(k);
        self.fr.jobs_results()
    }

    /// The images of a frame: queues the upload, the pyramids, the cell candidates of the host cameras and their
    /// download, without waiting (the host prepares the alignments of the live points meanwhile; `wait_load` waits,
    /// under p:gpu:wait). p:gpu:up here: staging into pinned memory and queueing.
    pub fn load(&mut self, raw: &[Option<Raw>; 2], n_img: usize, ph_o: &super::Opts, kb: &[crate::cam::Kb; 2]) {
        self.wait_load();
        if self.launches > 0 || !self.dev_frames.is_empty() {
            self.dev_frames.push(self.dev);
        }
        self.dev = [0.0; 5];
        for c in 0..(ph_o.cams.max(0) as usize).min(n_img) {
            let (w, h, _, _) = raw[c].as_ref().unwrap();
            if !self.fr.has_mask(c, *w, *h) {
                // the circle of cell_best, with the CPU's hypot (once per camera)
                let mut m = vec![0u8; w * h];
                for y in 0..*h {
                    for x in 0..*w {
                        m[y * w + x] = ((x as Real - kb[c].cx).hypot(y as Real - kb[c].cy) < ph_o.max_r) as u8;
                    }
                }
                self.fr.set_mask(c, *w, *h, &m).or_die();
            }
        }
        {
            let _t = Tic::new("p:gpu:up");
            for c in 0..n_img {
                let (w, h, bpp, d) = raw[c].as_ref().unwrap();
                self.fr.stage_image(c, *w, *h, *bpp, d).or_die();
            }
            self.rec(0);
            for c in 0..n_img {
                self.fr.send_image(c).or_die();
            }
            self.rec(1);
        }
        for c in 0..n_img {
            let (w, h, bpp, _) = raw[c].as_ref().unwrap();
            self.fr.build_pyr(c, *w, *h, *bpp, ph_o.gamma).or_die();
        }
        for c in 0..(ph_o.cams.max(0) as usize).min(n_img) {
            self.fr.cells_launch(c, ph_o.cell, ph_o.grad, 14, ph_o.block_thr).or_die();
        }
        self.rec(2);
        for c in 0..(ph_o.cams.max(0) as usize).min(n_img) {
            self.fr.cells_download(c).or_die();
        }
        self.rec(3);
        self.pending_load = true;
    }

    /// waits for the image work queued by `load` (p:gpu:wait)
    pub fn wait_load(&mut self) {
        if !self.pending_load {
            return;
        }
        let _t = Tic::new("p:gpu:wait");
        self.fr.sync().or_die();
        self.pending_load = false;
        self.take_dev(1);
    }

    /// the cells of camera c (waits for `load`)
    pub fn cells(&mut self, c: usize) -> Vec<Cand> {
        self.wait_load();
        self.fr.cells(c).iter().map(|q| Cand { x: q.x, y: q.y, g2: q.g2 }).collect()
    }

    /// (w, h) of level 0 of camera c
    pub fn dims(&self, c: usize) -> (usize, usize) {
        self.fr.dims[c][0]
    }

    fn note_mem(&mut self) {
        self.max_slots = self.max_slots.max(self.fr.slots_used());
        self.mem_peak = self.mem_peak.max(self.fr.bytes());
    }
}

/// what `View::obs` computes before the alignment
pub(crate) struct Pre {
    pred: V2,
    a: M2,
    lev: i32,
    trace: bool,
    places: Vec<V2>,
}

impl<'a> View<'a> {
    /// `obs` up to the alignment (same checks, same counts)
    #[allow(clippy::too_many_arguments)]
    fn obs_pre(&self, x: &Nav, fid: i32, pt: &PPt, pw: &V3, w: Real, c: usize, count: bool, cn: &mut Cnt) -> Result<Pre, usize> {
        let o = self.o;
        let cnt = count && c == pt.hc;
        macro_rules! lost {
            ($k:expr) => {{
                if cnt {
                    cn.why[$k] += 1;
                }
                return Err($k);
            }};
        }
        let pred = match self.proj(x, c, pw, w) {
            Some(p) => p,
            None => lost!(0),
        };
        let a = match self.warp(pt, x, c, pw, w) {
            Some(a) => a,
            None => lost!(0),
        };
        if (pred.x - self.kb[c].cx).hypot(pred.y - self.kb[c].cy) > o.max_r + 10.0 || o.mask.on(c, pred.x, pred.y) {
            lost!(1);
        }
        let mut places = Vec::new();
        let trace = c == pt.hc && o.trace > 0 && !pt.stereo && fid - pt.born <= o.trace;
        if trace {
            let mut rho = 0.0 as Real;
            let mut k = 0;
            while k < 200 && rho <= o.rho_max {
                let px = match self.proj(x, c, &(pt.rh * pt.ray[0] + rho * pt.ph), rho) {
                    Some(q) => q,
                    None => break,
                };
                let px2 = match self.proj(x, c, &(pt.rh * pt.ray[0] + (rho + 1e-3) * pt.ph), rho + 1e-3) {
                    Some(q) => q,
                    None => break,
                };
                places.push(px);
                rho += 0.75 * 1e-3 / (px2 - px).norm().max(1e-6);
                k += 1;
            }
        }
        Ok(Pre { pred, a, lev: o.lev, trace, places })
    }

    /// `obs` after the alignment, from the result of its job
    #[allow(clippy::too_many_arguments)]
    fn obs_post(&self, pre: &Pre, r: &gp::Res, id: i32, pt: &PPt, c: usize, count: bool, cn: &mut Cnt) -> Result<(Ob, V2), usize> {
        let o = self.o;
        let cnt = count && c == pt.hc;
        macro_rules! lost {
            ($k:expr) => {{
                if cnt {
                    cn.why[$k] += 1;
                }
                return Err($k);
            }};
        }
        let mut pred = pre.pred;
        if pre.trace && r.srch == 1 {
            pred = V2::new(r.st[0], r.st[1]);
            cn.traced += 1;
        }
        if r.ok == 0 {
            lost!(1);
        }
        let p = V2::new(r.p[0], r.p[1]);
        let h = M2::new(r.h[0], r.h[1], r.h[2], r.h[3]);
        if r.zncc < o.z {
            lost!(2);
        }
        if (p - pred).norm() > o.max_d {
            lost!(3);
        }
        if sqrt_info(&h, o.sig, o.min).norm() < 1e-3 {
            lost!(4);
        }
        let z = match self.to_est(&p, c) {
            Some(z) => z,
            None => lost!(1),
        };
        Ok((Ob { id, cam: c, z, w: o.w, gi: crate::calx::NOGZ, pi: crate::pls::NOPLS, rf: crate::timing::NORS, fid: -1, wm: None }, p))
    }

    /// `stereo_init` up to the search: the warp of the patch in the other camera and the places of the search; Err:
    /// the outcome (counted by the caller when the candidate gets that far)
    fn stereo_pre(&self, pt: &PPt) -> Result<(M2, Vec<V2>), usize> {
        let o = self.o;
        let (hc, oc) = (pt.hc, 1 - pt.hc);
        let (rc, tc) = (&self.w.rc, &self.w.tc);
        let r10 = rc[oc].transpose() * rc[hc];
        let t10 = rc[oc].transpose() * (tc[hc] - tc[oc]);
        let mut i2 = M2::identity();
        if o.swarp {
            let mut q = [V2::zeros(); 3];
            for j in 0..3 {
                let (px, ok) = self.kb[oc].proj(&(r10 * pt.ray[j]));
                if !ok {
                    return Err(1);
                }
                q[j] = px;
            }
            let c0 = (q[1] - q[0]) / PHD;
            let c1 = (q[2] - q[0]) / PHD;
            i2 = M2::new(c0.x, c1.x, c0.y, c1.y);
            let det = i2.determinant();
            if !(det > 0.25 && det < 4.0 && i2.norm() < 3.0) {
                return Err(1);
            }
        }
        let mut places = Vec::new();
        let mut rho = 0.0 as Real;
        let mut k = 0;
        while k < 200 && rho <= o.rho_max {
            let (px, ok) = self.kb[oc].proj(&(r10 * pt.ray[0] + rho * t10));
            if !ok {
                break;
            }
            let (px2, ok2) = self.kb[oc].proj(&(r10 * pt.ray[0] + (rho + 1e-3) * t10));
            if !ok2 {
                break;
            }
            places.push(px);
            rho += 0.75 * 1e-3 / (px2 - px).norm().max(1e-6);
            k += 1;
        }
        Ok((i2, places))
    }

    /// `stereo_init` after the search and the alignment, from the job's result (outcome counted in cn.si)
    fn stereo_post(&self, pt: &PPt, r: &gp::Res, cn: &mut Cnt) -> Option<(Ob, Real)> {
        let o = self.o;
        let (hc, oc) = (pt.hc, 1 - pt.hc);
        let (rc, _tc) = (&self.w.rc, &self.w.tc);
        let r10 = rc[oc].transpose() * rc[hc];
        macro_rules! si {
            ($k:expr) => {{
                cn.si[$k] += 1;
                return None;
            }};
        }
        match r.srch {
            1 => si!(1),
            2 => si!(2),
            _ => {}
        }
        let best = V2::new(r.st[0], r.st[1]);
        if r.ok == 0 {
            si!(3);
        }
        let p = V2::new(r.p[0], r.p[1]);
        if r.zncc < o.z || (p - best).norm() > 2.0 {
            si!(3);
        }
        if sqrt_info(&M2::new(r.h[0], r.h[1], r.h[2], r.h[3]), o.sig, o.min).norm() < 1e-3 {
            si!(4);
        }
        let z = match self.to_est(&p, oc) {
            Some(z) => z,
            None => si!(3),
        };
        cn.si[0] += 1;
        let (pinf, ok) = self.kb[oc].proj(&(r10 * pt.ray[0]));
        let disp = if ok { (p - pinf).norm() } else { 0.0 };
        Some((Ob { id: -1, cam: oc, z, w: o.w, gi: crate::calx::NOGZ, pi: crate::pls::NOPLS, rf: crate::timing::NORS, fid: -1, wm: None }, disp))
    }
}

fn job_of(pre: &Pre, slot: i32, c: usize, thr: Real, places: &mut Vec<[Real; 2]>) -> gp::Job {
    let j = gp::Job {
        a: [pre.a[(0, 0)], pre.a[(0, 1)], pre.a[(1, 0)], pre.a[(1, 1)]],
        p: [pre.pred.x, pre.pred.y],
        thr,
        slot,
        cam: c as i32,
        lev: pre.lev,
        mode: if pre.trace { gp::TRACE } else { gp::ALIGN },
        np: pre.places.len() as i32,
        p0: places.len() as i32,
        scam: c as i32,
        flags: 0,
    };
    places.extend(pre.places.iter().map(|v| [v.x, v.y]));
    j
}

/// The alignment of the live points of a frame (replaces the parallel loop of `track` that calls `View::obs`;
/// fills the same fields of every `Tr`).
pub(crate) fn track_points(g: &mut PhGpu, v: &View, x: &Nav, fid: i32, tr: &mut [Tr], qs: &[&PPt], n_img: usize) {
    if pre_on_device() {
        return track_points_dev(g, v, x, fid, tr, qs, n_img);
    }
    let o = v.o;
    let tpre = Tic::new("p:trk:pre");
    // before the alignments (as obs, per point; in parallel)
    let pres: Vec<(Option<Result<Pre, usize>>, Option<Result<Pre, usize>>)> = tr
        .par_iter_mut()
        .zip(qs.par_iter())
        .with_min_len(8)
        .map(|(t, &q)| {
            assert!(t.st != 5, "photo GPU path: dormant points (REACQ) are not supported");
            if t.st != 2 {
                return (None, None);
            }
            let hc = q.hc;
            let h = v.obs_pre(x, fid, q, &t.p, t.w, hc, true, &mut t.cn);
            // (the other camera: no counts, no trace)
            let need = n_img > 1 && (o.stereo != 0 || (o.xfollow && t.known));
            let oth = if need { Some(v.obs_pre(x, fid, q, &t.p, t.w, 1 - hc, true, &mut Cnt::default())) } else { None };
            (Some(h), oth)
        })
        .collect();
    let mut jobs = Vec::new();
    let mut places: Vec<[Real; 2]> = Vec::new();
    let mut ji = vec![[usize::MAX; 2]; tr.len()];
    {
        let _t = Tic::new("p:gpu:jobs");
        for (k, (h, oth)) in pres.iter().enumerate() {
            let q = qs[k];
            if let Some(Ok(pre)) = h {
                ji[k][0] = jobs.len();
                jobs.push(job_of(pre, q.slot, q.hc, o.z - 0.3, &mut places));
            }
            if let Some(Ok(pre)) = oth {
                ji[k][1] = jobs.len();
                jobs.push(job_of(pre, q.slot, 1 - q.hc, o.z - 0.3, &mut places));
            }
        }
    }
    drop(tpre);
    let res = g.run(&jobs, &places, "p:gpu:kern:track", 2);
    let _tpost = Tic::new("p:trk:post");
    // after the alignments: the decisions of the CPU loop, in its order
    tr.par_iter_mut().zip(qs.par_iter()).zip(pres.par_iter().zip(ji.par_iter())).with_min_len(8).for_each(|((t, &q), ((h, oth), ji))| {
        if t.st != 2 {
            return;
        }
        let hc = q.hc;
        t.pc = hc;
        let id = t.id;
        let post = |pre: &Option<Result<Pre, usize>>, j: usize, c: usize, cn: &mut Cnt| -> Result<(Ob, V2), usize> {
            match pre.as_ref().expect("photo GPU path: an alignment the CPU path needs was not computed") {
                Err(k) => Err(*k),
                Ok(pre) => v.obs_post(pre, &res[j], id, q, c, true, cn),
            }
        };
        let mut cn = t.cn;
        match post(h, ji[0], hc, &mut cn) {
            Err(_) => {
                t.st = 4;
                if o.xfollow && n_img > 1 && t.known {
                    if let Ok((ob, px)) = post(oth, ji[1], 1 - hc, &mut cn) {
                        t.obs.push(ob);
                        t.px = px;
                        t.st = 3;
                        t.pc = 1 - hc;
                        t.xcam += 1;
                    }
                }
            }
            Ok((ob, px)) => {
                t.obs.push(ob);
                t.px = px;
                t.st = 3;
                if o.stereo != 0 {
                    if let Ok((ob, _)) = post(oth, ji[1], 1 - hc, &mut cn) {
                        t.obs.push(ob);
                        t.st1 = true;
                    }
                }
            }
        }
        t.cn = cn;
    });
}

/// PHPRE=1: what `obs` computes before the alignment (predictions, warps, epipolar traces) and the geometry of the
/// new-point candidates are computed on the device (`ph_pre_k`, `ph_newgeo_k`: another rounding of the camera models);
/// PHPRE=0 on the host (the CPU path's numbers, bit for bit). Default 1 in single precision, 0 in double (the camera
/// models in double, with this card's transcendental functions in double, cost more than the host's work)
fn pre_on_device() -> bool {
    static P: std::sync::OnceLock<bool> = std::sync::OnceLock::new();
    *P.get_or_init(|| crate::config::env("PHPRE", if crate::SINGLE { 1.0 } else { 0.0 }) > 0.0)
}

/// the two cameras as the device kernels take them
fn cams_of(v: &View) -> [gp::CamM; 2] {
    let mut cams = [gp::CamM::default(); 2];
    for (c, cm) in cams.iter_mut().enumerate() {
        let kb = &v.kb[c];
        cm.fx = kb.fx;
        cm.fy = kb.fy;
        cm.cx = kb.cx;
        cm.cy = kb.cy;
        cm.ak = kb.ak;
        cm.ap = kb.ap;
        cm.as_ = kb.as_;
        cm.k = kb.k;
        cm.th_max = kb.th_max;
        cm.aria = kb.aria as i32;
        let rct = v.w.rc[c].transpose();
        for i in 0..3 {
            for j in 0..3 {
                cm.rct[3 * i + j] = rct[(i, j)];
            }
            cm.tc[i] = v.w.tc[c][i];
        }
    }
    cams
}

/// `new_batch` with the geometry of the candidates computed on the device (`ph_newgeo_k`): one launch for the
/// geometry and the jobs, one for the jobs, one wait; the host then takes the outcomes as `new_batch` does
fn new_batch_dev(g: &mut PhGpu, v: &View, x: &Nav, w: &Win, f: &Fr, hc: usize, cands: &[Cand]) -> Vec<Nc> {
    let o = v.o;
    let tgeo = Tic::new("p:new:geo");
    let mut reqs = Vec::with_capacity(cands.len());
    for c in cands {
        let slot = g.fr.slot_alloc().or_die();
        reqs.push(gp::NewQ { u: [c.x as Real, c.y as Real], slot, pad: 0 });
    }
    let cams = cams_of(v);
    let mut par = gp::NewPar {
        hor_sin: (o.hor_el * crate::consts::PI / 180.0).sin(),
        sigma: w.cam.sigma,
        rho_max: o.rho_max,
        thr: o.sz - 0.3,
        phd: PHD,
        hc: hc as i32,
        hor_on: (o.hor_el > -90.0) as i32,
        stereo: (o.stereo != 0) as i32,
        swarp: o.swarp as i32,
        corn: (o.corn > 0.0) as i32,
        kbe: w.cam.kb as i32,
        ..Default::default()
    };
    par.xr.copy_from_slice(x.r.as_slice());
    g.note_mem();
    drop(tgeo);
    g.wait_load();
    let (res, geo): (Vec<gp::Res>, Vec<gp::NewR>) = {
        let _t = Tic::new("p:gpu:kern");
        let _t2 = Tic::new("p:gpu:kern:new");
        g.launches += 1;
        g.jobs += reqs.len() as i64;
        g.rec(0);
        g.rec(1);
        g.fr.newgeo_jobs(&reqs, &cams, &par).or_die();
        g.rec(2);
        g.rec(3);
        g.fr.sync().or_die();
        g.take_dev(3);
        (g.fr.jobs_results(), g.fr.newgeo_results().to_vec())
    };
    g.note_mem();
    let _tpost = Tic::new("p:new:post");
    let (rh, ph) = (x.r * w.rc[hc], x.p + x.r * w.tc[hc]);
    (0..cands.len())
        .into_par_iter()
        .with_min_len(2)
        .map(|k| {
            let (c, r, gk) = (&cands[k], &res[k], &geo[k]);
            let mut q = PPt::default();
            q.u = V2::new(c.x as Real, c.y as Real);
            q.hc = hc;
            q.slot = reqs[k].slot;
            q.ray[0] = V3::new(gk.ray[0], gk.ray[1], gk.ray[2]);
            if gk.ok != 0 {
                q.ray[1] = V3::new(gk.ray[3], gk.ray[4], gk.ray[5]);
                q.ray[2] = V3::new(gk.ray[6], gk.ray[7], gk.ray[8]);
                q.rh = rh;
                q.ph = ph;
                q.born = f.id;
                q.seen = f.id;
            }
            let mut nc = Nc { q, st: 0, so: None, z: V2::new(gk.z[0], gk.z[1]), cn: Cnt::default(), so2: None, bl: Real::NAN, blx: 255 };
            if r.tcode == 0 {
                return nc;
            }
            if r.tcode == 1 {
                nc.st = 1;
                return nc;
            }
            if gk.ok == 0 {
                return nc;
            }
            let mut disp = 0.0;
            if o.stereo != 0 {
                let so = if gk.st >= 2 {
                    nc.cn.si[(gk.st - 2) as usize] += 1;
                    None
                } else {
                    v.stereo_post(&nc.q, r, &mut nc.cn)
                };
                if let Some((ob, d)) = so {
                    nc.so = Some(ob);
                    disp = d;
                    nc.q.stereo = true;
                }
            }
            let q = &mut nc.q;
            q.cls = if q.stereo {
                if disp >= o.near_d {
                    0
                } else {
                    1
                }
            } else {
                2
            };
            nc.st = 3;
            nc
        })
        .collect()
}

/// `track_points` with the predictions, warps and epipolar traces computed on the device: the host makes one request
/// per point and camera (the host camera; the other one where the CPU path may need it), one launch makes the jobs and
/// a second the alignments, and the host takes the outcomes as the CPU loop does
fn track_points_dev(g: &mut PhGpu, v: &View, x: &Nav, fid: i32, tr: &mut [Tr], qs: &[&PPt], n_img: usize) {
    let o = v.o;
    let tpre = Tic::new("p:trk:pre");
    let (mut plain, mut trace): (Vec<gp::PreQ>, Vec<gp::PreQ>) = (Vec::new(), Vec::new());
    // per point and camera (host, other): (index in its list, traced)
    let mut map = vec![[(usize::MAX, false); 2]; tr.len()];
    for (k, t) in tr.iter().enumerate() {
        assert!(t.st != 5, "photo GPU path: dormant points (REACQ) are not supported");
        if t.st != 2 {
            continue;
        }
        let q = qs[k];
        let need = n_img > 1 && (o.stereo != 0 || (o.xfollow && t.known));
        for which in 0..2 {
            if which == 1 && !need {
                break;
            }
            let c = if which == 0 { q.hc } else { 1 - q.hc };
            let tr_ = c == q.hc && o.trace > 0 && !q.stereo && fid - q.born <= o.trace;
            let mut r = gp::PreQ { pw: [t.p.x, t.p.y, t.p.z], w: t.w, thr: o.z - 0.3, c: c as i32, trace: tr_ as i32, slot: q.slot, ..Default::default() };
            r.rh.copy_from_slice(q.rh.as_slice());
            r.ph = [q.ph.x, q.ph.y, q.ph.z];
            for j in 0..3 {
                r.ray[3 * j..3 * j + 3].copy_from_slice(q.ray[j].as_slice());
            }
            let l = if tr_ { &mut trace } else { &mut plain };
            map[k][which] = (l.len(), tr_);
            l.push(r);
        }
    }
    let nplain = plain.len();
    plain.extend_from_slice(&trace);
    let reqs = plain;
    let cams = cams_of(v);
    let mut xs = [0.0 as Real; 12];
    xs[..9].copy_from_slice(x.r.as_slice());
    xs[9..].copy_from_slice(x.p.as_slice());
    drop(tpre);
    g.wait_load();
    let (res, pre): (Vec<gp::Res>, Vec<gp::PreR>) = {
        let _t = Tic::new("p:gpu:kern");
        let _t2 = Tic::new("p:gpu:kern:track");
        g.launches += 1;
        g.jobs += reqs.len() as i64;
        g.rec(0);
        g.rec(1);
        g.fr.pre_jobs(&reqs, nplain, &cams, &xs, o.max_r, o.rho_max, o.lev, PHD).or_die();
        g.rec(2);
        g.rec(3);
        g.fr.sync().or_die();
        g.take_dev(2);
        (g.fr.jobs_results(), g.fr.pre_results().to_vec())
    };
    let _tpost = Tic::new("p:trk:post");
    let idx = |m: (usize, bool)| if m.1 { nplain + m.0 } else { m.0 };
    tr.par_iter_mut().zip(qs.par_iter()).zip(map.par_iter()).with_min_len(8).for_each(|((t, &q), mp)| {
        if t.st != 2 {
            return;
        }
        let hc = q.hc;
        t.pc = hc;
        let id = t.id;
        let post = |m: (usize, bool), c: usize, cn: &mut Cnt| -> Result<(Ob, V2), usize> {
            assert!(m.0 != usize::MAX, "photo GPU path: an alignment the CPU path needs was not computed");
            let i = idx(m);
            let p = &pre[i];
            if p.st != 0 {
                let k = (p.st - 1) as usize;
                if c == q.hc {
                    cn.why[k] += 1;
                }
                return Err(k);
            }
            // (PHMASK) the test of `obs_pre` that the device does not make: a point predicted onto the vehicle is not
            // followed in this image
            if o.mask.on(c, p.pred[0], p.pred[1]) {
                if c == q.hc {
                    cn.why[1] += 1;
                }
                return Err(1);
            }
            let pr = Pre { pred: V2::new(p.pred[0], p.pred[1]), a: M2::new(p.a[0], p.a[1], p.a[2], p.a[3]), lev: o.lev, trace: m.1, places: Vec::new() };
            v.obs_post(&pr, &res[i], id, q, c, true, cn)
        };
        let mut cn = t.cn;
        match post(mp[0], hc, &mut cn) {
            Err(_) => {
                t.st = 4;
                if o.xfollow && n_img > 1 && t.known {
                    if let Ok((ob, px)) = post(mp[1], 1 - hc, &mut cn) {
                        t.obs.push(ob);
                        t.px = px;
                        t.st = 3;
                        t.pc = 1 - hc;
                        t.xcam += 1;
                    }
                }
            }
            Ok((ob, px)) => {
                t.obs.push(ob);
                t.px = px;
                t.st = 3;
                if o.stereo != 0 {
                    if let Ok((ob, _)) = post(mp[1], 1 - hc, &mut cn) {
                        t.obs.push(ob);
                        t.st1 = true;
                    }
                }
            }
        }
        t.cn = cn;
    });
}

/// The checks of a batch of new-point candidates of host camera hc (replaces the parallel map of `track`; the same
/// `Nc` per candidate). Every candidate gets a template slot; the caller frees the slots of those it does not keep.
pub(crate) fn new_batch(g: &mut PhGpu, v: &View, x: &Nav, w: &Win, f: &Fr, hc: usize, cands: &[Cand]) -> Vec<Nc> {
    if pre_on_device() {
        return new_batch_dev(g, v, x, w, f, hc, cands);
    }
    let o = v.o;
    struct Geo {
        q: PPt,
        z: V2,
        ok: bool,
        st: Option<Result<(M2, Vec<V2>), usize>>,
    }
    let tgeo = Tic::new("p:new:geo");
    // the host-side geometry of every candidate (rays, horizon, estimator coordinates, the stereo search's places)
    let geo: Vec<Geo> = cands
        .par_iter()
        .with_min_len(2)
        .map(|c| {
            let mut q = PPt::default();
            q.u = V2::new(c.x as Real, c.y as Real);
            q.hc = hc;
            let mut ge = Geo { q, z: V2::zeros(), ok: false, st: None };
            let q = &mut ge.q;
            q.ray[0] = v.kb[hc].unproj(&q.u);
            if o.hor_el > -90.0 {
                let dw = x.r * (w.rc[hc] * q.ray[0]);
                if dw.z > (o.hor_el * crate::consts::PI / 180.0).sin() * dw.norm() {
                    return ge;
                }
            }
            match v.to_est(&q.u, hc) {
                Some(z) => ge.z = z,
                None => return ge,
            }
            q.ray[1] = v.kb[hc].unproj(&(q.u + V2::new(PHD, 0.0)));
            q.ray[2] = v.kb[hc].unproj(&(q.u + V2::new(0.0, PHD)));
            q.rh = x.r * w.rc[hc];
            q.ph = x.p + x.r * w.tc[hc];
            q.born = f.id;
            q.seen = f.id;
            if o.stereo != 0 {
                ge.st = Some(v.stereo_pre(q));
            }
            ge.ok = true;
            ge
        })
        .collect();
    let mut jobs = Vec::with_capacity(cands.len());
    let mut places: Vec<[Real; 2]> = Vec::new();
    let mut slots = Vec::with_capacity(cands.len());
    {
        let _t = Tic::new("p:gpu:jobs");
        for ge in &geo {
            let slot = g.fr.slot_alloc().or_die();
            slots.push(slot);
            let mut j = gp::Job { a: [1.0, 0.0, 0.0, 1.0], p: [ge.q.u.x, ge.q.u.y], thr: o.sz - 0.3, slot, cam: (1 - hc) as i32, scam: hc as i32, lev: 0, mode: gp::NEWPT, flags: (o.corn > 0.0) as i32, np: 0, p0: 0 };
            if ge.ok {
                if let Some(Ok((i2, pl))) = &ge.st {
                    j.a = [i2[(0, 0)], i2[(0, 1)], i2[(1, 0)], i2[(1, 1)]];
                    j.flags |= 2;
                    j.np = pl.len() as i32;
                    j.p0 = places.len() as i32;
                    places.extend(pl.iter().map(|v| [v.x, v.y]));
                }
            }
            jobs.push(j);
        }
    }
    g.note_mem();
    drop(tgeo);
    let res = g.run(&jobs, &places, "p:gpu:kern:new", 3);
    g.note_mem();
    let _tpost = Tic::new("p:new:post");
    geo.into_par_iter()
        .zip(res.par_iter())
        .zip(slots.par_iter())
        .with_min_len(2)
        .map(|((ge, r), &slot)| {
            let mut nc = Nc { q: ge.q, st: 0, so: None, z: ge.z, cn: Cnt::default(), so2: None, bl: Real::NAN, blx: 255 };
            nc.q.slot = slot;
            if r.tcode == 0 {
                return nc;
            }
            if r.tcode == 1 {
                nc.st = 1;
                return nc;
            }
            if !ge.ok {
                return nc;
            }
            let mut disp = 0.0;
            if o.stereo != 0 {
                let so = match ge.st.as_ref().unwrap() {
                    Err(k) => {
                        nc.cn.si[*k] += 1;
                        None
                    }
                    Ok(_) => v.stereo_post(&nc.q, r, &mut nc.cn),
                };
                if let Some((ob, d)) = so {
                    nc.so = Some(ob);
                    disp = d;
                    nc.q.stereo = true;
                }
            }
            let q = &mut nc.q;
            q.cls = if q.stereo {
                if disp >= o.near_d {
                    0
                } else {
                    1
                }
            } else {
                2
            };
            nc.st = 3;
            nc
        })
        .collect()
}

/// a PNG file of camera c as raw samples (None: not readable)
fn read_raw(dir: &str, c: usize, file: &str) -> Option<Raw> {
    super::img::read_raw_cam(dir, c, file)
}

impl Photo {
    /// The images of frame f on the GPU path (the part of `track` under p:photo:load): decoded on the host (taken
    /// from the background task of the previous frame when there is one, and the next frame's started, as the CPU
    /// path), uploaded, pyramids and cells on the device. rd_ok[c]: camera c could be read.
    pub(crate) fn load_gpu(&mut self, f: &Fr, n_img: usize, rd_ok: &mut [bool; 2]) {
        let o = self.o;
        let fidx = f.id as usize;
        let nt = rayon::current_num_threads();
        let mut raw: [Option<Raw>; 2] = [None, None];
        if self.pre.is_some() && self.pre_id == f.id {
            let mut r = self.pre.take().unwrap().join().expect("the image thread failed");
            for c in 0..n_img {
                raw[c] = r.raw[c].take();
            }
        } else {
            if let Some(h) = self.pre.take() {
                let _ = h.join();
            }
            let (dir, file) = (&self.dir, &self.file[fidx]);
            let ld = |c: usize| read_raw(dir, c, file);
            let (p0, p1) = if n_img > 1 && nt > 1 { rayon::join(|| ld(0), || ld(1)) } else { (ld(0), if n_img > 1 { ld(1) } else { None }) };
            raw = [p0, p1];
        }
        if o.prefetch && fidx + 1 < self.file.len() && !self.file[fidx + 1].is_empty() {
            self.pre_id = f.id + 1;
            let (dir, file) = (self.dir.clone(), self.file[fidx + 1].clone());
            self.pre = Some(std::thread::spawn(move || {
                let mut r = super::PhPre::default();
                for c in 0..n_img {
                    r.raw[c] = read_raw(&dir, c, &file);
                    r.ok[c] = r.raw[c].is_some();
                }
                r
            }));
        }
        let mut ok = true;
        for c in 0..n_img {
            if raw[c].is_none() {
                rd_ok[c] = false;
                ok = false;
            }
        }
        if ok {
            let kb = self.kb;
            self.gpu.as_mut().unwrap().load(&raw, n_img, &o, &kb);
        }
    }

    /// summary line of photo_done
    pub(crate) fn gpu_summary(&self) {
        if let Some(g) = self.gpu.as_ref() {
            let (free, total) = crate::gpu::dev::mem_info().unwrap_or((0, 0));
            eprintln!(
                "  photo GPU: {} launches of {} jobs; template slots in use at most {}; device memory of the front end {:.1} MB (peak), of the process/device now {} MB used of {} MB",
                g.launches,
                g.jobs,
                g.max_slots,
                g.mem_peak as f64 / 1048576.0,
                (total - free) >> 20,
                total >> 20
            );
            // device times per frame (events): mean median p95 max
            let mut fr = g.dev_frames.clone();
            fr.push(g.dev);
            let names = ["uploads", "kernels of the load (conversion, pyramid, cells)", "kernels of the live points", "kernels of the new points", "downloads"];
            let mut line = String::from("  photo GPU device time per frame (ms, mean/median/p95/max):");
            for (k, name) in names.iter().enumerate() {
                let v: Vec<f64> = fr.iter().map(|d| d[k]).collect();
                let (mean, med, p95, max, _) = crate::prof::FrameTimes::stats(&v);
                line.push_str(&format!(" {} {:.3}/{:.3}/{:.3}/{:.3};", name, mean, med, p95, max));
            }
            eprintln!("{}", line);
        }
    }
}
