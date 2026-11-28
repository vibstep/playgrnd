//! The GPU parts of `Tracker::step` (feature `cuda`, option `--gpu`; a child module of klt): all searches of a
//! frame in one batch (one warp per track: frame-to-frame both ways, anchor both ways), the corner response on the
//! device with the selection and cornerSubPix on the host, and the cross-camera searches in one batch.
use super::*;
use crate::gpu::TGpu;
use srif_gpu::track::{DevPyr, TJob, TPyr};

type XRes = Vec<([f32; 2], bool, [f32; 2], bool)>;

impl Tracker {
    /// The tracking searches of all tracks (as the CPU path: `track_one` decides with the results). The anchor
    /// searches are done for every track whose anchor the CPU path would consult if its forward search succeeds;
    /// they start at the forward result, as on the CPU, and are ignored when the forward search failed.
    pub(super) fn search_gpu(&mut self, prev: &Arc<DevPyr>, cur: &Arc<DevPyr>, ki: i64, w: usize, h: usize) -> Result<Vec<(Track, u8, u8, f32, bool)>, String> {
        let (fb, anchor) = (self.o.fb as f32, self.o.anchor as f32);
        let (cu, cv, maxr) = (self.cam.cu as f32, self.cam.cv as f32, self.o.maxr as f32);
        let mut tab: Vec<TPyr> = vec![prev.desc, cur.desc];
        let mut aidx: HashMap<i64, i32> = HashMap::new();
        let mut jobs = Vec::with_capacity(self.tr.len());
        for tk in &self.tr {
            let ri = if anchor > 0.0 && tk.refk != ki - 1 {
                match aidx.get(&tk.refk) {
                    Some(&i) => i,
                    None => {
                        let PyrH::Gpu(a) = self.anchors.get(&tk.refk).ok_or("anchor image missing")? else {
                            return Err("host anchor pyramid on the GPU path".into());
                        };
                        tab.push(a.desc);
                        let i = (tab.len() - 1) as i32;
                        aidx.insert(tk.refk, i);
                        i
                    }
                }
            } else {
                -1
            };
            jobs.push(TJob::new(0, 1, ri, tk.p, tk.refp));
        }
        let out = self.gpu.as_mut().ok_or("no device state")?.search(&tab, &jobs)?;
        Ok(self
            .tr
            .iter()
            .zip(&out)
            .map(|(tk, o)| track_one(*tk, ki, w, h, fb, anchor, cu, cv, maxr, || ((o.a, o.sa != 0), (o.b, o.sb != 0)), |_| ((o.c, o.sc != 0), (o.d, o.sd != 0))))
            .collect())
    }

    /// `detect` with the corner response and the candidates (local maxima above the threshold) found on the device;
    /// the detection mask is drawn on the host meanwhile; the selection by distance (select_corners) and cornerSubPix
    /// run on the host with the same code.
    pub(super) fn detect_gpu(&mut self, fr: &Frame, n: usize) -> Result<Vec<[f32; 2]>, String> {
        if n == 0 {
            return Ok(vec![]);
        }
        let gf = fr.g.as_ref().ok_or("frame without device image")?;
        let im = &fr.img;
        if im.d.len() != im.w * im.h {
            return Err("tracked image without its equalized copy on the host".into());
        }
        self.gpu.as_mut().ok_or("no device state")?.eig_start(gf)?;
        let pts: Vec<[f32; 2]> = self.tr.iter().map(|t| t.p).collect();
        let mask = corners::detect_mask(im.w, im.h, 10, self.cam.cu, self.cam.cv, self.o.maxr, &pts, self.o.mindist);
        let md = self.o.mindist as f64;
        let g = self.gpu.as_mut().unwrap();
        let mut c = if g.cand_dev {
            let cand = g.candidates(im.w, im.h, &mask, 0.01)?;
            corners::select_corners(cand, im.w, im.h, n, md)
        } else {
            corners::good_features_eig(g.eig_wait()?, im.w, im.h, n, 0.01, md, &mask)
        };
        corners::corner_subpix(im, &mut c, 3, 20, 0.01);
        Ok(c)
    }
}

/// --aria cross-camera search: the other image remapped on the device, its pyramid, the searches of `pts` there and
/// back (as lk_point(cur, p1, p) and lk_point(p1, cur, q1) of the CPU path).
pub(super) fn cross_warp(g: &mut TGpu, cur: &Arc<DevPyr>, of: &Frame, pts: &[[f32; 2]], w: usize, h: usize) -> Result<XRes, String> {
    let og = of.g.as_ref().ok_or("other image without device copy")?;
    let p1 = g.warp_pyr(og, w, h, LEVELS)?.desc;
    let tab = [cur.desc, p1];
    let jobs: Vec<TJob> = pts.iter().map(|&p| TJob::new(0, 1, -1, p, [0.0; 2])).collect();
    let out = g.search(&tab, &jobs)?;
    Ok(out.iter().map(|o| (o.a, o.sa != 0, o.b, o.sb != 0)).collect())
}

/// cross-camera search on the other image as it is (TUM-VI)
pub(super) fn cross_direct(g: &mut TGpu, cur: &Arc<DevPyr>, of: &Frame, pts: &[[f32; 2]]) -> Result<XRes, String> {
    let og = of.g.as_ref().ok_or("other image without device copy")?;
    let p1 = match &og.pyr {
        Some(p) => p.desc,
        None => g.pyr_of(og, LEVELS)?.desc,
    };
    let tab = [cur.desc, p1];
    let jobs: Vec<TJob> = pts.iter().map(|&p| TJob::new(0, 1, -1, p, [0.0; 2])).collect();
    let out = g.search(&tab, &jobs)?;
    Ok(out.iter().map(|o| (o.a, o.sa != 0, o.b, o.sb != 0)).collect())
}
