//! The GPU path of the tracker (feature `cuda`, option `--gpu`): device state of the image preparation (`Prep`:
//! upload of the decoded images, equalization, pyramids, download of the equalized image for cornerSubPix) and of
//! each tracker (`TGpu`: Lucas-Kanade batches, corner response, the --aria remap and its pyramid). The kernels are
//! those of srif-gpu (gpu/src/track.rs) and give the same bits as the CPU functions, so the tracks are the same.
use crate::img::Gray;
use crate::klt::Frame;
use crate::lk::LkParams;
use srif_gpu::track::{self as gt, CandWork, DevPyr, EigWork, LkBatch, LkPrm, PBuf, TJob, TOut, TPyr, XferTimer};
use srif_gpu::{DBuf, HBuf, Stream};
use std::sync::Arc;

pub fn e(x: srif_gpu::GpuError) -> String {
    x.to_string()
}

/// The device copy of one decoded image: equalized, with its pyramid if it is tracked (or matched directly).
pub struct GFrame {
    pub eq: PBuf,
    pub w: usize,
    pub h: usize,
    pub pyr: Option<Arc<DevPyr>>,
}

/// Device memory in use: (used now, used right after the context was created), bytes.
pub fn mem_used() -> (usize, usize) {
    let (f, t) = srif_gpu::mem_info().unwrap_or((0, 0));
    (t - f, *BASE.get().unwrap_or(&0))
}

static BASE: std::sync::OnceLock<usize> = std::sync::OnceLock::new();

/// Creates the context (once); returns a description of the device.
pub fn init() -> Result<String, String> {
    let d = srif_gpu::init(0).map_err(e)?;
    let _ = BASE.set(d.total - d.free);
    Ok(format!("{} (cc {}), {} of {} MB free", d.name, d.cc, d.free >> 20, d.total >> 20))
}

/// Image preparation: one stream, pinned staging buffers per image of a frame (reused, the stream is synchronized
/// at the end of every `frames` call).
pub struct Prep {
    s: Stream,
    stage: Vec<HBuf<u8>>,
    down: Vec<HBuf<u8>>,
    raw: Vec<DBuf<u8>>,
    hist: DBuf<i32>,
    pub tm: Option<XferTimer>,
}

impl Prep {
    pub fn new(timing: bool) -> Result<Prep, String> {
        Ok(Prep { s: Stream::new().map_err(e)?, stage: Vec::new(), down: Vec::new(), raw: Vec::new(), hist: DBuf::new(), tm: if timing { Some(XferTimer::default()) } else { None } })
    }

    /// Decoded images (key, raw image, with pyramid, equalized copy wanted on the host) -> frames.
    pub fn frames<K>(&mut self, items: Vec<(K, Gray, bool, bool)>, win: usize, levels: usize) -> Result<Vec<(K, Frame)>, String> {
        let n_im = items.len();
        while self.stage.len() < n_im {
            self.stage.push(HBuf::default());
            self.down.push(HBuf::default());
            self.raw.push(DBuf::new());
        }
        let mut g: Vec<GFrame> = Vec::with_capacity(n_im);
        for (i, (_, raw, pyr, host)) in items.iter().enumerate() {
            let n = raw.w * raw.h;
            self.stage[i].resize(n).map_err(e)?;
            self.stage[i][..n].copy_from_slice(&raw.d);
            self.raw[i].resize(n).map_err(e)?;
            gt::h2d(&mut self.raw[i], 0, &self.stage[i][..n], &self.s, self.tm.as_mut()).map_err(e)?;
            let mut eq = PBuf::get(n).map_err(e)?;
            gt::equalize(&self.raw[i], eq.buf_mut(), n, &mut self.hist, &self.s).map_err(e)?;
            if *host {
                self.down[i].resize(n).map_err(e)?;
                gt::d2h(eq.buf(), 0, &mut self.down[i][..n], &self.s, self.tm.as_mut()).map_err(e)?;
            }
            let p = if *pyr { Some(Arc::new(DevPyr::build(eq.buf(), raw.w, raw.h, win, levels, true, &self.s).map_err(e)?)) } else { None };
            g.push(GFrame { eq, w: raw.w, h: raw.h, pyr: p });
        }
        self.s.sync().map_err(e)?;
        let mut out = Vec::with_capacity(n_im);
        for (i, ((k, raw, _, host), gf)) in items.into_iter().zip(g).enumerate() {
            let n = raw.w * raw.h;
            // the equalized image on the host only where cornerSubPix needs it (the tracked images)
            let d = if host { self.down[i][..n].to_vec() } else { Vec::new() };
            out.push((k, Frame { img: Gray { w: raw.w, h: raw.h, d }, pyr: None, g: Some(Arc::new(gf)) }));
        }
        Ok(out)
    }

    /// milliseconds of host-device copies since the last call (timing on)
    pub fn xfer_ms(&mut self) -> f64 {
        self.tm.as_mut().map_or(0.0, |t| t.take_ms().unwrap_or(f64::NAN))
    }
}

/// The device state of one tracker.
pub struct TGpu {
    s: Stream,
    lk: LkBatch,
    prm: LkPrm,
    eig: DBuf<f32>,
    eig_h: HBuf<f32>,
    eig_n: usize,
    work: EigWork,
    cand: CandWork,
    /// corner candidates found on the device (default), or the whole response downloaded and searched on the host
    /// (SRIF_TRACK_EIG_HOST=1, for comparison)
    pub cand_dev: bool,
    warp: Option<(DBuf<f32>, DBuf<f32>)>,
    wimg: DBuf<u8>,
    wpyr: Option<DevPyr>,
    pub tm: Option<XferTimer>,
}

impl TGpu {
    /// `warp`: the --aria maps of the second camera (uploaded once)
    pub fn new(warp: Option<(&[f32], &[f32])>, p: &LkParams, timing: bool) -> Result<TGpu, String> {
        let s = Stream::new().map_err(e)?;
        let warp = match warp {
            Some((x, y)) => {
                let (mut dx, mut dy) = (DBuf::new(), DBuf::new());
                dx.upload(x, &s).map_err(e)?;
                dy.upload(y, &s).map_err(e)?;
                s.sync().map_err(e)?;
                Some((dx, dy))
            }
            None => None,
        };
        Ok(TGpu {
            s,
            lk: LkBatch::default(),
            prm: LkPrm { win: p.win, max_iter: p.max_iter, eps: p.eps, min_eig: p.min_eig },
            eig: DBuf::new(),
            eig_h: HBuf::default(),
            eig_n: 0,
            work: EigWork::default(),
            cand: CandWork::default(),
            cand_dev: std::env::var("SRIF_TRACK_EIG_HOST").map_or(true, |v| v != "1"),
            warp,
            wimg: DBuf::new(),
            wpyr: None,
            tm: if timing { Some(XferTimer::default()) } else { None },
        })
    }

    /// one batch of searches (pyramid table, jobs): launch, wait, results
    pub fn search(&mut self, tab: &[TPyr], jobs: &[TJob]) -> Result<Vec<TOut>, String> {
        if jobs.is_empty() {
            return Ok(vec![]);
        }
        Ok(self.lk.run(tab, jobs, &self.prm, &self.s, self.tm.as_mut()).map_err(e)?.to_vec())
    }

    /// starts the corner response of `f` (block 5), and its download unless the candidates are found on the device
    pub fn eig_start(&mut self, f: &GFrame) -> Result<(), String> {
        let n = f.w * f.h;
        gt::min_eigen(f.eq.buf(), f.w, f.h, 5, &mut self.eig, &mut self.work, &self.s).map_err(e)?;
        self.eig_n = n;
        if !self.cand_dev {
            self.eig_h.resize(n).map_err(e)?;
            gt::d2h(&self.eig, 0, &mut self.eig_h[..n], &self.s, self.tm.as_mut()).map_err(e)?;
        }
        Ok(())
    }

    /// waits for the downloaded response (cand_dev false)
    pub fn eig_wait(&mut self) -> Result<&[f32], String> {
        self.s.sync().map_err(e)?;
        Ok(&self.eig_h[..self.eig_n])
    }

    /// the candidates of good_features_eig (quality, mask) on the device (after eig_start; cand_dev true)
    pub fn candidates(&mut self, w: usize, h: usize, mask: &[u8], quality: f64) -> Result<Vec<(f32, u32)>, String> {
        gt::corner_candidates(&self.eig, w, h, mask, quality, &mut self.cand, &self.s, self.tm.as_mut()).map_err(e)
    }

    /// --aria: the other camera's image drawn through the warp maps (w x h) and its pyramid
    pub fn warp_pyr(&mut self, other: &GFrame, w: usize, h: usize, levels: usize) -> Result<&DevPyr, String> {
        let (mx, my) = self.warp.as_ref().ok_or("no warp maps")?;
        assert_eq!(mx.len(), w * h);
        gt::remap(other.eq.buf(), other.w, other.h, mx, my, &mut self.wimg, &self.s).map_err(e)?;
        self.wpyr = None;
        self.wpyr = Some(DevPyr::build(&self.wimg, w, h, self.prm.win, levels, true, &self.s).map_err(e)?);
        Ok(self.wpyr.as_ref().unwrap())
    }

    /// the pyramid of an image that has none yet (kept until the next call)
    pub fn pyr_of(&mut self, f: &GFrame, levels: usize) -> Result<&DevPyr, String> {
        self.wpyr = None;
        self.wpyr = Some(DevPyr::build(f.eq.buf(), f.w, f.h, self.prm.win, levels, true, &self.s).map_err(e)?);
        Ok(self.wpyr.as_ref().unwrap())
    }

    pub fn xfer_ms(&mut self) -> f64 {
        self.tm.as_mut().map_or(0.0, |t| t.take_ms().unwrap_or(f64::NAN))
    }
}
