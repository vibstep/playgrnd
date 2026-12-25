//! The corner tracker: klt_frontend.py for the options in use (see README.md). One `Tracker` per tracked camera;
//! `run` drives any number of them through the recording in one pass, decoding each image once.
use crate::cam::*;
use crate::corners;
use crate::epi;
use crate::img::{self, Gray, Pyr};
use crate::lk::{lk_point, LkParams};
use crate::util::{self, g, Imu};
use rayon::prelude::*;
use std::collections::HashMap;
use std::fmt::Write as FW;
use std::io::Write;
use std::path::{Path, PathBuf};
use std::sync::Arc;

#[derive(Clone)]
pub struct Opts {
    pub mav0: PathBuf,
    pub out: PathBuf,
    pub step: usize,
    pub nfeat: usize,
    pub mindist: i32,
    pub t0: f64,
    pub dur: f64,
    pub stereo: bool,
    pub tumvi: bool,
    pub aria: bool,
    /// EuRoC layout with the pinhole model and radial-tangential distortion (cam<k>/sensor.yaml: intrinsics,
    /// distortion_coefficients, T_BS)
    pub euroc: bool,
    pub zero_bg: bool,
    pub maxr: f64,
    pub angular: f64,
    pub fb: f64,
    pub anchor: f64,
    pub cam: String,
    pub cam2: Option<String>,
    /// start of the RANSAC generator of the epipolar test; 0 = OpenCV's fixed one (what the Python tracker runs with)
    pub seed: u64,
    /// largest distance (px) of a cross-camera match from its epipolar line (1.5)
    pub xepi: f64,
    /// images of the cross-camera calibration before the tracking (0: none)
    pub xcal: usize,
    /// the cross-camera calibration from what has been seen so far (`XLive`)
    pub xlive: bool,
    /// mask files of the tracked and of the second camera (`mask.rs`: 0 = the vehicle, no corner there); a .txt
    /// file is a list of masks with the times from which they hold (`mask::make_live`)
    pub mask: [Option<PathBuf>; 2],
    /// equalization, pyramids, corner response, searches and remap on the GPU (feature `cuda`; the same tracks)
    pub gpu: bool,
}

impl Default for Opts {
    fn default() -> Opts {
        Opts {
            mav0: PathBuf::new(),
            out: PathBuf::new(),
            step: 2,
            nfeat: 100,
            mindist: 30,
            t0: f64::NAN,
            dur: 1e9,
            stereo: false,
            tumvi: false,
            aria: false,
            euroc: false,
            zero_bg: false,
            maxr: 1e9,
            angular: 0.0,
            fb: 1.0,
            anchor: 0.0,
            cam: "cam0".into(),
            cam2: None,
            seed: 0,
            xepi: 1.5,
            xcal: 0,
            xlive: false,
            mask: [None, None],
            gpu: false,
        }
    }
}

/// A pyramid with derivatives, on the host or (GPU path) on the device.
#[derive(Clone)]
enum PyrH {
    Cpu(Arc<Pyr>),
    #[cfg(feature = "cuda")]
    Gpu(Arc<srif_gpu::track::DevPyr>),
}

impl PyrH {
    #[inline]
    fn cpu(&self) -> &Arc<Pyr> {
        match self {
            PyrH::Cpu(p) => p,
            #[cfg(feature = "cuda")]
            PyrH::Gpu(_) => panic!("a device pyramid where a host one is needed"),
        }
    }
    #[inline]
    #[allow(unreachable_patterns)]
    fn is_cpu(&self) -> bool {
        match self {
            PyrH::Cpu(_) => true,
            _ => false,
        }
    }
}

struct Stereo {
    cam1: Cam,
    t_bc1: M4,
    r10: M3,
    ess: M3,
    dir: String,
    frames: Vec<(f64, String)>,
    // --aria: the second camera drawn as the first would see it from the second one's place (pure rotation)
    warp: Option<(Vec<f32>, Vec<f32>, Vec<bool>)>,
}

#[derive(Clone, Copy)]
struct Track {
    id: i64,
    p: [f32; 2],
    refk: i64,
    refp: [f32; 2],
}

#[derive(Default)]
struct Stats {
    lk: u64,
    fb: u64,
    border: u64,
    ransac: u64,
    epipolar: u64,
    n_in: u64,
    anch: u64,
    reanch: u64,
    corr: f64,
    far: u64,
    nst: u64,
    xst: [u64; 4],
    /// (direct cross-camera matching) tracks tried, matched both ways, inside the second image; the signed distances
    /// (px) of those matches from their epipolar lines
    xdn: [u64; 3],
    xd: Vec<f32>,
    /// tracks ended and cross-camera matches refused on the mask
    masked: [u64; 2],
    written: Vec<usize>,
}

pub struct Tracker {
    pub o: Opts,
    cam: Cam,
    st: Option<Stereo>,
    imu: Arc<Imu>,
    pub frames: Vec<(f64, String)>,
    out: std::io::BufWriter<std::fs::File>,
    pub log: String,
    tr: Vec<Track>,
    nid: i64,
    prev: Option<PyrH>,
    anchors: HashMap<i64, PyrH>,
    tprev: Option<f64>,
    lens: HashMap<i64, u32>,
    s: Stats,
    /// `--mask`: per camera, 0 where the vehicle is (empty: no mask), and the image width
    mask: [Vec<u8>; 2],
    mask_w: usize,
    /// masks that come while the recording runs (time from which each holds, file), and the next one of each camera
    mask_tl: [Vec<(f64, PathBuf)>; 2],
    mask_i: [usize; 2],
    /// `--xcal-live`
    xl: Option<XLive>,
    lkp: LkParams,
    /// seconds spent: frame-to-frame and anchor search, detection, cross-camera matching, the rest of a written frame
    pub tm: [f64; 4],
    /// the device state (GPU path, created by `run`)
    #[cfg(feature = "cuda")]
    gpu: Option<crate::gpu::TGpu>,
}

/// One decoded image of the pass: equalized, with its pyramid if it is tracked. GPU path: `pyr` is None and `g`
/// holds the device image and pyramid; `img` is the equalized image downloaded for cornerSubPix (empty `d` for an
/// image that is only matched across cameras).
pub struct Frame {
    pub img: Gray,
    pub pyr: Option<Arc<Pyr>>,
    #[cfg(feature = "cuda")]
    pub g: Option<Arc<crate::gpu::GFrame>>,
}

/// The decision about one track once its searches are done (the CPU and the GPU path share it): `fwd` gives the
/// frame-to-frame search and the search back, `anc` (called only when the anchor is consulted) the anchor search
/// started at the forward result and the search back.
#[inline(always)]
#[allow(clippy::too_many_arguments)]
fn track_one(
    mut tk: Track,
    ki: i64,
    w: usize,
    h: usize,
    fb: f32,
    anchor: f32,
    cu: f32,
    cv: f32,
    maxr: f32,
    fwd: impl FnOnce() -> (([f32; 2], bool), ([f32; 2], bool)),
    anc: impl FnOnce([f32; 2]) -> (([f32; 2], bool), ([f32; 2], bool)),
) -> (Track, u8, u8, f32, bool) {
    let ((mut p1, s1), (p0, s2)) = fwd();
    let mut loss = 0u8;
    if !(s1 && s2) {
        loss = 1;
    } else if !(norm32(p0, tk.p) < fb) {
        loss = 2;
    } else if !(p1[0] > 15.0 && p1[0] < w as f32 - 15.0 && p1[1] > 15.0 && p1[1] < h as f32 - 15.0 && (p1[0] - cu).hypot(p1[1] - cv) < maxr) {
        loss = 3;
    }
    let (mut ac, mut corr, mut far) = (0u8, 0f32, false);
    if loss == 0 && anchor > 0.0 && tk.refk != ki - 1 {
        let ((q, a1), (b, a2)) = anc(p1);
        let back = a1 && a2 && norm32(b, tk.refp) < fb;
        let d = norm32(q, p1);
        if back && d < anchor {
            ac = 1;
            corr = d;
            p1 = q;
        } else {
            ac = 2;
            far = back;
            tk.refk = -1; // appearance changed too much: re-anchor on this image
        }
    }
    tk.p = p1;
    (tk, loss, ac, corr, far)
}

#[cfg(feature = "cuda")]
#[path = "klt_gpu.rs"]
mod klt_gpu;

const LEVELS: usize = 3;

/// Diagnostic, CPU path: `SRIF_TRACK_DBG=<file>` logs every track's searches in every image (lines `T k id p p1 s1
/// p0 s2 refk q a1 b a2 good final okb ok`, `E k epi`, `D k id p`; the format of an instrumented klt_frontend.py).
/// The searches are repeated for the log; the tracks do not change.
fn dbg_out() -> Option<&'static std::sync::Mutex<std::fs::File>> {
    static D: std::sync::OnceLock<Option<std::sync::Mutex<std::fs::File>>> = std::sync::OnceLock::new();
    D.get_or_init(|| std::env::var_os("SRIF_TRACK_DBG").map(|p| std::sync::Mutex::new(std::fs::File::create(p).expect("SRIF_TRACK_DBG"))))
        .as_ref()
}

/// exp of a rotation vector
fn rot_exp(d: [f64; 3]) -> M3 {
    let th2 = d[0] * d[0] + d[1] * d[1] + d[2] * d[2];
    let th = th2.sqrt();
    let (a, b) = if th < 1e-6 { (1.0 - th2 / 6.0, 0.5 - th2 / 24.0) } else { (th.sin() / th, (1.0 - th.cos()) / th2) };
    let k = [[0.0, -d[2], d[1]], [d[2], 0.0, -d[0]], [-d[1], d[0], 0.0]];
    let k2 = mat3_mul(&k, &k);
    let mut r = [[0.0; 3]; 3];
    for i in 0..3 {
        for j in 0..3 {
            r[i][j] = (i == j) as u8 as f64 + a * k[i][j] + b * k2[i][j];
        }
    }
    r
}

/// inverse of a symmetric positive definite 3 x 3 matrix (adjugate)
fn inv3(a: &M3) -> Option<M3> {
    let c = |i: usize, j: usize| a[(i + 1) % 3][(j + 1) % 3] * a[(i + 2) % 3][(j + 2) % 3] - a[(i + 1) % 3][(j + 2) % 3] * a[(i + 2) % 3][(j + 1) % 3];
    let det = a[0][0] * c(0, 0) + a[0][1] * c(0, 1) + a[0][2] * c(0, 2);
    if !(det.abs() > 1e-300) {
        return None;
    }
    let mut r = [[0.0; 3]; 3];
    for i in 0..3 {
        for j in 0..3 {
            r[j][i] = c(i, j) / det;
        }
    }
    Some(r)
}

/// `--xcal n` (with `--tumvi --stereo`): the rotation of the second camera against the first one, refined before the
/// tracking. Corners of n images of the first camera, spread over the whole recording, are searched in the second
/// camera's image of the same time (forwards and back, as the cross-camera matching of the tracking does); the small
/// rotation of the second camera that brings the matches onto their epipolar planes is fitted (Gauss-Newton, Huber
/// at 1 px, a prior of 20 mrad that only keeps the fit defined) and put into the second camera's extrinsics: the `E1`
/// line of the tracks file, the epipolar gate of the tracking. The baseline and the first camera stay as calibrated.
/// A rig whose cameras have moved against each other since its calibration (UZH-FPV's forward-looking rig: 6 mrad,
/// 2 px, so that the gate of 1.5 px refuses nine matches in ten) is repaired by this; the rotation about the
/// vertical image axis (the vergence, which sets the depth of a stereo point) is the least determined part, see the
/// formal sigmas of the log line, and is left to the estimator's calibration states (`CAL=..r1`).
#[allow(clippy::too_many_arguments)]
fn xcal(o: &Opts, m: &Path, cam: &Cam, cams: &[(f64, String)], t_bc: &M4, st: &mut Stereo, vmask: &[Vec<u8>; 2], mask_w: usize, log: &mut String) {
    let n = o.xcal.min(cams.len());
    let lkp = LkParams::default21();
    let fu = 0.5 * (cam.fu + cam.fv);
    let idx: Vec<usize> = (0..n).map(|i| ((i as f64 + 0.5) * cams.len() as f64 / n as f64) as usize).collect();
    let cam1 = &st.cam1;
    let (frames1, dir1) = (&st.frames, &st.dir);
    // the matches as unit rays of the two cameras
    let rays: Vec<([f64; 3], [f64; 3])> = idx
        .par_iter()
        .map(|&k| {
            let f = &cams[k];
            let i = frames1.partition_point(|c| c.0 < f.0);
            let mut best = (f64::INFINITY, 0);
            for c in i.saturating_sub(1)..(i + 1).min(frames1.len()) {
                let d = (frames1[c].0 - f.0).abs();
                if d < best.0 {
                    best = (d, c);
                }
            }
            let mut v = Vec::new();
            if !(best.0 < 2e-3) {
                return v;
            }
            let (a, b) = match (img::load_image(m, &o.cam, &f.1), img::load_image(m, dir1, &frames1[best.1].1)) {
                (Ok(a), Ok(b)) => (img::equalize_hist(&a), img::equalize_hist(&b)),
                _ => return v,
            };
            let (pa, pb) = (Pyr::build(&a, lkp.win, LEVELS, true), Pyr::build(&b, lkp.win, LEVELS, true));
            let mut mask = corners::detect_mask(a.w, a.h, 10, cam.cu, cam.cv, o.maxr, &[], o.mindist);
            and_mask(&mut mask, &vmask[0]);
            let mut c = corners::good_features(&a, o.nfeat, 0.01, o.mindist as f64, &mask, 5);
            corners::corner_subpix(&a, &mut c, 3, 20, 0.01);
            let (w1, h1) = (b.w as f32, b.h as f32);
            for p in c {
                let (q1, s1) = lk_point(&pa, &pb, p, None, &lkp);
                let (q0, s2) = lk_point(&pb, &pa, q1, None, &lkp);
                if !(s1 && s2 && norm32(q0, p) < 1.0) || on_mask(&vmask[1], mask_w, q1) {
                    continue;
                }
                if !(q1[0] > 15.0 && q1[0] < w1 - 15.0 && q1[1] > 15.0 && q1[1] < h1 - 15.0 && (q1[0] as f64 - cam1.cu).hypot(q1[1] as f64 - cam1.cv) < o.maxr) {
                    continue;
                }
                let u0 = cam.undist([p[0] as f64, p[1] as f64]);
                let u1 = cam1.undist([q1[0] as f64, q1[1] as f64]);
                v.push((unit([u0[0], u0[1], 1.0]), unit([u1[0], u1[1], 1.0])));
            }
            v
        })
        .flatten()
        .collect();
    let chain = |t_bc1: &M4| -> (M3, M3) {
        let t10 = mat4_mul(&mat4_inv(t_bc1), t_bc);
        let r10 = rot_of(&t10);
        let sk = [[0.0, -t10[2][3], t10[1][3]], [t10[2][3], 0.0, -t10[0][3]], [-t10[1][3], t10[0][3], 0.0]];
        (r10, mat3_mul(&sk, &r10))
    };
    // distance (px) of every match from its epipolar plane, and its derivative by a rotation of the second camera
    let resid = |ess: &M3| -> Vec<(f64, [f64; 3])> {
        rays.iter()
            .map(|(b0, b1)| {
                let l = unit(mat3_vec(ess, b0));
                let j = cross(*b1, l);
                (fu * (l[0] * b1[0] + l[1] * b1[1] + l[2] * b1[2]), [fu * j[0], fu * j[1], fu * j[2]])
            })
            .collect()
    };
    // quartiles, share within 1.5 px, median distance
    let summary = |r: &[(f64, [f64; 3])]| -> ([f64; 3], f64, f64) {
        let mut d: Vec<f64> = r.iter().map(|x| x.0).collect();
        d.sort_by(|a, b| a.partial_cmp(b).unwrap());
        let q = |f: f64| if d.is_empty() { f64::NAN } else { d[((d.len() - 1) as f64 * f) as usize] };
        let mut ab: Vec<f64> = d.iter().map(|x| x.abs()).collect();
        ab.sort_by(|a, b| a.partial_cmp(b).unwrap());
        ([q(0.25), q(0.5), q(0.75)], 100.0 * d.iter().filter(|x| x.abs() < 1.5).count() as f64 / d.len().max(1) as f64, if ab.is_empty() { f64::NAN } else { ab[ab.len() / 2] })
    };
    let (q0, in0, med0) = summary(&resid(&st.ess));
    if rays.len() < 300 {
        writeln!(log, "cross-camera calibration: {} matches in {} images, too few; the calibrated rotation is kept", rays.len(), n).unwrap();
        return;
    }
    const PRIOR: f64 = XPRIOR;
    let mut t1 = st.t_bc1;
    let mut tot = [0.0f64; 3];
    let mut cov = [[0.0; 3]; 3];
    for _ in 0..8 {
        let r = resid(&chain(&t1).1);
        let mut a = [[0.0; 3]; 3];
        let mut g = [0.0; 3];
        for (e, j) in &r {
            let w = if e.abs() > 1.0 { 1.0 / e.abs() } else { 1.0 };
            for x in 0..3 {
                g[x] -= w * j[x] * e;
                for y in 0..3 {
                    a[x][y] += w * j[x] * j[y];
                }
            }
        }
        for x in 0..3 {
            a[x][x] += PRIOR;
            g[x] -= PRIOR * tot[x];
        }
        let Some(ai) = inv3(&a) else { break };
        let d = mat3_vec(&ai, &g);
        cov = ai;
        let rd = rot_exp(d);
        let mut step = [[0.0; 4]; 4];
        for x in 0..3 {
            for y in 0..3 {
                step[x][y] = rd[x][y];
            }
        }
        step[3][3] = 1.0;
        t1 = mat4_mul(&t1, &step);
        for x in 0..3 {
            tot[x] += d[x];
        }
    }
    let (r10, ess) = chain(&t1);
    let r = resid(&ess);
    let (q1, in1, med1) = summary(&r);
    // formal sigmas from the spread of the residuals (1.4826 MAD)
    let mut ad: Vec<f64> = r.iter().map(|x| (x.0 - q1[1]).abs()).collect();
    ad.sort_by(|a, b| a.partial_cmp(b).unwrap());
    let sr = 1.4826 * ad[ad.len() / 2];
    let sd = [1e3 * sr * cov[0][0].sqrt(), 1e3 * sr * cov[1][1].sqrt(), 1e3 * sr * cov[2][2].sqrt()];
    let norm = (tot[0] * tot[0] + tot[1] * tot[1] + tot[2] * tot[2]).sqrt();
    let ok = norm < 0.05 && med1 <= med0;
    writeln!(
        log,
        "cross-camera calibration: {} matches in {} images; second camera rotated by {:.2} {:.2} {:.2} mrad (formal sigma {:.2} {:.2} {:.2}){}; distance from the epipolar line (px): quartiles {:.2} {:.2} {:.2}, within 1.5 px {:.0} % -> quartiles {:.2} {:.2} {:.2}, within 1.5 px {:.0} %",
        rays.len(),
        n,
        1e3 * tot[0],
        1e3 * tot[1],
        1e3 * tot[2],
        sd[0],
        sd[1],
        sd[2],
        if ok { "" } else { ", refused (the calibrated rotation is kept)" },
        q0[0],
        q0[1],
        q0[2],
        in0,
        q1[0],
        q1[1],
        q1[2],
        in1
    )
    .unwrap();
    if ok {
        st.t_bc1 = t1;
        st.r10 = r10;
        st.ess = ess;
    }
}

/// (0.5 px)^2 / (20 mrad)^2: the prior that keeps the fit of the second camera's rotation defined, in the units of a
/// match of weight 1 (`xcal`, `XLive`)
const XPRIOR: f64 = 0.25 / (0.02 * 0.02);

/// `--xcal-live`: the rotation of the second camera against the first one from the cross-camera matches seen so
/// far, the causal form of `xcal`. The header of the tracks file keeps the extrinsics as calibrated (what the
/// estimator starts from; its own extrinsics states do the rest), the estimate only places the gate.
///
/// A match that passed the search forwards and back is a row of the fit of `xcal` (distance from the epipolar plane,
/// linear in the small rotation `d` around the header's extrinsics). The rows of a frame are taken when the image
/// has moved since the last frame whose rows were taken (median displacement of the tracks above `XL_MOVE` px): a
/// vehicle at rest shows the same matches, right or wrong, in every frame. The last `XL_ROWS` rows taken are kept,
/// and after every such frame the rotation is fitted to them, from the calibration, with the prior of 20 mrad and
/// Tukey's weight: a row farther than `XL_FAR` px (8, 6, then 4) from its epipolar plane has none. A fit is
/// accepted when at least `XL_LEAST` of its rows are within the gate's 1.5 px, they are `XL_SHARE` of the rows
/// within 4 px (a cluster, not a spread), and the rotation is below 50 mrad.
///
/// One such fit sees a second or two of flight. Its rotation about the baseline is good to a fraction of a mrad, the
/// other two axes are not: they follow whatever the matches of that stretch have in common (a floor seen from near
/// gives false matches that agree with each other), by 10 mrad and more. The rotation that places the gate is
/// therefore the median, axis by axis, of all the fits accepted so far, from the `XL_FITS`-th one on (before that
/// the gate is the calibration's), and the gate is wider by three sigma of what that leaves open at the match,
/// with the scatter of the accepted fits (1.48 times their median distance from the median) as the sigma of an
/// axis.
struct XLive {
    rows: std::collections::VecDeque<(f64, [f64; 3])>,
    /// rows taken so far, frames that gave them, written frames
    seen: u64,
    used: usize,
    frames: usize,
    /// the places of the tracks in the last frame whose rows were taken
    last: std::collections::HashMap<i64, [f32; 2]>,
    /// the fits accepted, each axis in ascending order
    fits: [Vec<f64>; 3],
    /// their median and scatter (rad): the estimate, used when `ok`
    d: [f64; 3],
    sig: [f64; 3],
    ok: bool,
    /// frames gated with an estimate; the first of them and the estimate then (mrad)
    gated: usize,
    first: Option<(usize, [f64; 3])>,
}

const XL_ROWS: usize = 2000;
const XL_MOVE: f32 = 5.0;
const XL_LEAST: usize = 300;
const XL_SHARE: f64 = 0.8;
const XL_FITS: usize = 10;
const XL_FAR: [f64; 3] = [8.0, 6.0, 4.0];

impl XLive {
    fn new() -> XLive {
        XLive {
            rows: std::collections::VecDeque::new(),
            seen: 0,
            used: 0,
            frames: 0,
            last: std::collections::HashMap::new(),
            fits: [Vec::new(), Vec::new(), Vec::new()],
            d: [0.0; 3],
            sig: [0.0; 3],
            ok: false,
            gated: 0,
            first: None,
        }
    }

    /// distance (px) of a match from its epipolar plane at the header's extrinsics and its derivative by the rotation
    fn row(ess: &M3, fu: f64, b0: [f64; 3], b1: [f64; 3]) -> (f64, [f64; 3]) {
        let l = unit(mat3_vec(ess, &b0));
        let j = cross(b1, l);
        (fu * (l[0] * b1[0] + l[1] * b1[1] + l[2] * b1[2]), [fu * j[0], fu * j[1], fu * j[2]])
    }

    /// has the image moved since the last frame whose rows were taken (`tracks`: id and place now)
    fn moved(&self, tracks: &[(i64, [f32; 2])]) -> bool {
        let mut disp: Vec<f32> = tracks.iter().filter_map(|(id, p)| self.last.get(id).map(|q| norm32(*p, *q))).collect();
        if disp.len() < 10 {
            return true;
        }
        disp.sort_by(|a, b| a.partial_cmp(b).unwrap());
        disp[disp.len() / 2] > XL_MOVE
    }

    /// A written frame: its tracks and the rows of its cross-camera matches. Before the gate of the frame.
    fn frame(&mut self, tracks: &[(i64, [f32; 2])], rows: &[(f64, [f64; 3])]) {
        self.frames += 1;
        if !rows.is_empty() && self.moved(tracks) {
            self.rows.extend(rows.iter().cloned());
            while self.rows.len() > XL_ROWS {
                self.rows.pop_front();
            }
            self.seen += rows.len() as u64;
            self.used += 1;
            self.last = tracks.iter().cloned().collect();
            self.fit();
        }
        if self.ok {
            self.gated += 1;
            if self.first.is_none() {
                self.first = Some((self.frames, [1e3 * self.d[0], 1e3 * self.d[1], 1e3 * self.d[2]]));
            }
        }
    }

    fn fit(&mut self) {
        let at = |d: &[f64; 3], r: &(f64, [f64; 3])| r.0 + r.1[0] * d[0] + r.1[1] * d[1] + r.1[2] * d[2];
        // from the calibration every time: no fit of before can hold this one
        let mut d = [0.0; 3];
        for it in 0..XL_FAR.len() + 3 {
            let c = XL_FAR[it.min(XL_FAR.len() - 1)];
            let mut a = [[0.0; 3]; 3];
            let mut g = [0.0; 3];
            for r in &self.rows {
                let e = at(&d, r) / c;
                if e.abs() >= 1.0 {
                    continue;
                }
                let w = (1.0 - e * e) * (1.0 - e * e);
                for x in 0..3 {
                    g[x] -= w * r.1[x] * r.0;
                    for y in 0..3 {
                        a[x][y] += w * r.1[x] * r.1[y];
                    }
                }
            }
            for x in 0..3 {
                a[x][x] += XPRIOR;
            }
            let Some(ci) = inv3(&a) else { return };
            d = mat3_vec(&ci, &g);
        }
        let far = XL_FAR[XL_FAR.len() - 1];
        let near = self.rows.iter().filter(|r| at(&d, r).abs() < far).count();
        let close = self.rows.iter().filter(|r| at(&d, r).abs() < 1.5).count();
        let norm = (d[0] * d[0] + d[1] * d[1] + d[2] * d[2]).sqrt();
        if !(close >= XL_LEAST && close as f64 >= XL_SHARE * near as f64 && norm < 0.05) {
            return;
        }
        let med = |v: &[f64]| if v.len() % 2 == 1 { v[v.len() / 2] } else { 0.5 * (v[v.len() / 2 - 1] + v[v.len() / 2]) };
        for x in 0..3 {
            let v = &mut self.fits[x];
            let k = v.partition_point(|&a| a < d[x]);
            v.insert(k, d[x]);
            let m = med(v);
            let mut dev: Vec<f64> = v.iter().map(|a| (a - m).abs()).collect();
            dev.sort_by(|a, b| a.partial_cmp(b).unwrap());
            self.d[x] = m;
            self.sig[x] = 1.4826 * med(&dev);
        }
        self.ok = self.fits[0].len() >= XL_FITS;
    }

    /// distance (px) of a match from its epipolar plane, and the gate it has to pass
    fn gate(&self, e0: f64, j: &[f64; 3], xepi: f64) -> (f64, f64) {
        if !self.ok {
            return (e0, xepi);
        }
        let e = e0 + j[0] * self.d[0] + j[1] * self.d[1] + j[2] * self.d[2];
        let var: f64 = (0..3).map(|x| j[x] * j[x] * self.sig[x] * self.sig[x]).sum();
        (e, (xepi * xepi + 9.0 * var).sqrt())
    }
}

/// a detection mask and the vehicle's mask (empty: none)
fn and_mask(m: &mut [u8], v: &[u8]) {
    if v.len() == m.len() {
        for i in 0..m.len() {
            if v[i] == 0 {
                m[i] = 0;
            }
        }
    }
}

/// is the pixel on the vehicle (mask of width w; empty: no)
fn on_mask(v: &[u8], w: usize, p: [f32; 2]) -> bool {
    if v.is_empty() {
        return false;
    }
    let (x, y) = (p[0].round().max(0.0) as usize, p[1].round().max(0.0) as usize);
    x < w && y * w + x < v.len() && v[y * w + x] == 0
}

#[inline]
fn norm32(a: [f32; 2], b: [f32; 2]) -> f32 {
    let (dx, dy) = (a[0] - b[0], a[1] - b[1]);
    (dx * dx + dy * dy).sqrt()
}

fn unit(v: [f64; 3]) -> [f64; 3] {
    let n = (v[0] * v[0] + v[1] * v[1] + v[2] * v[2]).sqrt();
    [v[0] / n, v[1] / n, v[2] / n]
}

fn cross(a: [f64; 3], b: [f64; 3]) -> [f64; 3] {
    [a[1] * b[2] - a[2] * b[1], a[2] * b[0] - a[0] * b[2], a[0] * b[1] - a[1] * b[0]]
}

fn rot_of(t: &M4) -> M3 {
    [[t[0][0], t[0][1], t[0][2]], [t[1][0], t[1][1], t[1][2]], [t[2][0], t[2][1], t[2][2]]]
}

fn to_m4(v: &[f64]) -> Result<M4, String> {
    if v.len() != 16 {
        return Err("a 4x4 matrix needs 16 numbers".into());
    }
    let mut m = [[0.0; 4]; 4];
    for i in 0..16 {
        m[i / 4][i % 4] = v[i];
    }
    Ok(m)
}

fn rows_m4(rows: &[Vec<f64>]) -> Result<M4, String> {
    if rows.len() < 4 || rows[..4].iter().any(|r| r.len() != 4) {
        return Err("T_cam_imu: 4 rows of 4 numbers expected".into());
    }
    let mut m = [[0.0; 4]; 4];
    for i in 0..4 {
        for j in 0..4 {
            m[i][j] = rows[i][j];
        }
    }
    Ok(m)
}

fn read(p: &Path) -> Result<String, String> {
    std::fs::read_to_string(p).map_err(|e| format!("{}: {}", p.display(), e))
}

fn ext_line(t: &M4) -> String {
    let mut v = Vec::new();
    for i in 0..3 {
        for j in 0..3 {
            v.push(g(t[i][j], 12));
        }
    }
    for i in 0..3 {
        v.push(g(t[i][3], 12));
    }
    v.join(" ")
}

/// gravity direction -> attitude quaternion (w x y z), world z up, yaw 0 (shared with init-att)
pub fn att_from_acc(am: [f64; 3]) -> ([f64; 4], [f64; 3]) {
    let zb = unit(am);
    let mut xb = cross([0.0, 1.0, 0.0], zb);
    if !((xb[0] * xb[0] + xb[1] * xb[1] + xb[2] * xb[2]).sqrt() > 0.1) {
        xb = cross([1.0, 0.0, 0.0], zb);
    }
    let xb = unit(xb);
    let yb = cross(zb, xb);
    let r = [xb, yb, zb];
    let qw = (1.0 + r[0][0] + r[1][1] + r[2][2]).max(0.0).sqrt() / 2.0;
    let q = if qw > 1e-6 { [qw, (r[2][1] - r[1][2]) / (4.0 * qw), (r[0][2] - r[2][0]) / (4.0 * qw), (r[1][0] - r[0][1]) / (4.0 * qw)] } else { [1.0, 0.0, 0.0, 0.0] };
    (q, zb)
}

impl Tracker {
    pub fn new(o: &Opts, imu_cache: &mut HashMap<PathBuf, Arc<Imu>>) -> Result<Tracker, String> {
        let o = o.clone();
        if !o.aria && !o.tumvi && !o.euroc {
            return Err("give --aria, --tumvi or --euroc (the camera model)".into());
        }
        if o.t0.is_nan() {
            return Err("--t0 is required (the search of a static segment is not ported)".into());
        }
        let m = &o.mav0;
        let cam2 = o.cam2.clone().unwrap_or_else(|| if o.cam == "cam1" { "cam0".into() } else { "cam1".into() });
        let model = if o.aria { Model::Aria } else if o.euroc { Model::RadTan } else { Model::Kb };
        // (the key of the distortion coefficients in cam<k>/sensor.yaml)
        let dkey = if o.euroc { "distortion_coefficients" } else { "aria_params" };
        let (cam, t_bc, iy, c1text);
        if o.tumvi {
            let all = read(&m.join("../dso/camchain.yaml"))?;
            let mut parts = all.splitn(2, "cam1:");
            let cy = parts.next().unwrap().to_string();
            c1text = parts.next().unwrap_or("").to_string();
            let k = util::yaml_list(&cy, "intrinsics")?;
            let d = util::yaml_list(&cy, "distortion_coeffs")?;
            cam = Cam { model, fu: k[0], fv: k[1], cu: k[2], cv: k[3], d };
            let sec = cy.split("T_cam_imu:").nth(1).ok_or("camchain.yaml: no T_cam_imu")?.split("cam_overlaps").next().unwrap();
            t_bc = mat4_inv(&rows_m4(&util::yaml_rows(sec))?);
            iy = read(&m.join("../dso/imu_config.yaml"))?.lines().filter(|l| !l.trim().starts_with('#')).collect::<Vec<_>>().join("\n");
        } else {
            let cy = read(&m.join(&o.cam).join("sensor.yaml"))?;
            let k = util::yaml_list(&cy, "intrinsics")?;
            let d = util::yaml_list(&cy, dkey)?;
            cam = Cam { model, fu: k[0], fv: k[1], cu: k[2], cv: k[3], d };
            t_bc = to_m4(&util::yaml_list(&cy, "data")?)?;
            iy = read(&m.join("imu0/sensor.yaml"))?;
            c1text = String::new();
        }
        let gn = util::yaml_num(&iy, "gyroscope_noise_density")?;
        let an = util::yaml_num(&iy, "accelerometer_noise_density")?;
        let ip = m.join("imu0/data.csv");
        let imu = match imu_cache.get(&ip) {
            Some(i) => i.clone(),
            None => {
                let i = Arc::new(util::read_imu(&ip)?);
                imu_cache.insert(ip.clone(), i.clone());
                i
            }
        };
        let cams = util::read_cam_csv(&m.join(&o.cam).join("data.csv"))?;
        if cams.is_empty() || imu.t.len() < 2 {
            return Err("no images or no IMU samples".into());
        }
        let tc0 = cams[0].0;
        let mut log = String::new();
        let mut t0 = o.t0;
        if t0 < 0.0 {
            // the quietest second among the first -t0 seconds
            let n2 = imu.t.len().min(2000);
            let mut df: Vec<f64> = (1..n2).map(|i| imu.t[i] - imu.t[i - 1]).collect();
            df.sort_by(|a, b| a.partial_cmp(b).unwrap());
            let med = if df.len() % 2 == 1 { df[df.len() / 2] } else { 0.5 * (df[df.len() / 2 - 1] + df[df.len() / 2]) };
            let rate = 1.0 / med;
            let win = if rate < 400.0 { 200 } else { rate.round_ties_even() as usize };
            let wst = (win / 10).max(1);
            let stdmax = |i: usize, c0: usize| -> f64 {
                let mut best = 0f64;
                for c in c0..c0 + 3 {
                    let mut s = 0.0;
                    for r in &imu.d[i..i + win] {
                        s += r[c];
                    }
                    let mean = s / win as f64;
                    let mut v = 0.0;
                    for r in &imu.d[i..i + win] {
                        v += (r[c] - mean) * (r[c] - mean);
                    }
                    best = best.max((v / win as f64).sqrt());
                }
                best
            };
            let mut best: Option<(f64, f64)> = None;
            let mut i = 0;
            while i + win < imu.t.len() {
                let ts = imu.t[i];
                if tc0 + 1.0 <= ts + 1.0 && ts + 1.0 <= tc0 - t0 {
                    let sc = stdmax(i, 0) / 0.05 + stdmax(i, 3) / 0.3;
                    if best.map_or(true, |b| sc < b.0) {
                        best = Some((sc, ts + 1.0 - tc0));
                    }
                }
                if ts + 1.0 > tc0 - t0 {
                    break;
                }
                i += wst;
            }
            t0 = best.ok_or("no IMU window in the first seconds")?.1;
            writeln!(log, "quietest second ends at {:.2} s", t0).unwrap();
        }
        let t_start = tc0 + t0;
        let t_static0 = t_start - 1.0;
        let lo = t_static0.max(t_start - 2.0);
        let mut sel: Vec<usize> = (0..imu.t.len()).filter(|&i| imu.t[i] >= lo && imu.t[i] <= t_start).collect();
        if sel.len() < 20 {
            sel = (0..imu.t.len()).filter(|&i| imu.t[i] >= t_start - 0.2 && imu.t[i] <= t_start + 0.2).collect();
        }
        if sel.is_empty() {
            return Err("no IMU samples at the start".into());
        }
        let mut sum = [0f64; 6];
        for &i in &sel {
            for c in 0..6 {
                sum[c] += imu.d[i][c];
            }
        }
        let n = sel.len() as f64;
        let am = [sum[3] / n, sum[4] / n, sum[5] / n];
        let z = if o.zero_bg { 0.0 } else { 1.0 };
        let bg = [sum[0] / n * z, sum[1] / n * z, sum[2] / n * z];
        writeln!(
            log,
            "static accel mean [{:.8} {:.8} {:.8}] norm {} gyro mean (bias) [{} {} {}] samples {}",
            am[0],
            am[1],
            am[2],
            (am[0] * am[0] + am[1] * am[1] + am[2] * am[2]).sqrt(),
            g(bg[0], 8),
            g(bg[1], 8),
            g(bg[2], 8),
            sel.len()
        )
        .unwrap();
        let (q, _) = att_from_acc(am);

        let mut st = None;
        if o.stereo {
            let (cam1, t_bc1, dir);
            if o.tumvi {
                let k = util::yaml_list(&c1text, "intrinsics")?;
                let d = util::yaml_list(&c1text, "distortion_coeffs")?;
                cam1 = Cam { model, fu: k[0], fv: k[1], cu: k[2], cv: k[3], d };
                let sec = c1text.split("T_cam_imu:").nth(1).ok_or("camchain.yaml: no T_cam_imu of cam1")?.split("T_cn_cnm1").next().unwrap();
                t_bc1 = mat4_inv(&rows_m4(&util::yaml_rows(sec))?);
                dir = "cam1".to_string();
            } else {
                let c1 = read(&m.join(&cam2).join("sensor.yaml"))?;
                let k = util::yaml_list(&c1, "intrinsics")?;
                let d = util::yaml_list(&c1, dkey)?;
                cam1 = Cam { model, fu: k[0], fv: k[1], cu: k[2], cv: k[3], d };
                t_bc1 = to_m4(&util::yaml_list(&c1, "data")?)?;
                dir = cam2.clone();
            }
            let t10 = mat4_mul(&mat4_inv(&t_bc1), &t_bc);
            let r10 = rot_of(&t10);
            let sk = [[0.0, -t10[2][3], t10[1][3]], [t10[2][3], 0.0, -t10[0][3]], [-t10[1][3], t10[0][3], 0.0]];
            let ess = mat3_mul(&sk, &r10);
            let frames = util::read_cam_csv(&m.join(&dir).join("data.csv"))?;
            let mut warp = None;
            if o.aria {
                let im = img::load_image(m, &o.cam, &cams[0].1)?;
                let (w, h) = (im.w, im.h);
                let res: Vec<(f32, f32, bool)> = (0..w * h)
                    .into_par_iter()
                    .map(|i| {
                        let (gx, gy) = ((i % w) as f64, (i / w) as f64);
                        let nn = cam.aria_unproj([gx, gy]);
                        let r1 = mat3_vec(&r10, &[nn[0], nn[1], 1.0]);
                        let p1 = cam1.aria_proj(r1);
                        let nr = (r1[0] * r1[0] + r1[1] * r1[1] + r1[2] * r1[2]).sqrt();
                        let ok = r1[2] > 0.15 * nr
                            && (gx - cam.cu).hypot(gy - cam.cv) < o.maxr
                            && (p1[0] - cam1.cu).hypot(p1[1] - cam1.cv) < o.maxr
                            && p1[0] > 15.0
                            && p1[0] < w as f64 - 16.0
                            && p1[1] > 15.0
                            && p1[1] < h as f64 - 16.0;
                        if ok {
                            (p1[0] as f32, p1[1] as f32, true)
                        } else {
                            (-1.0, -1.0, false)
                        }
                    })
                    .collect();
                let share = res.iter().filter(|r| r.2).count() as f64 / res.len() as f64;
                writeln!(log, "second camera rotated onto the first: {:.0} % of the image is seen by both (at infinity)", 100.0 * share).unwrap();
                warp = Some((res.iter().map(|r| r.0).collect(), res.iter().map(|r| r.1).collect(), res.iter().map(|r| r.2).collect()));
            }
            st = Some(Stereo { cam1, t_bc1, r10, ess, dir, frames, warp });
        }
        let mut mask: [Vec<u8>; 2] = [Vec::new(), Vec::new()];
        let mut mask_tl: [Vec<(f64, PathBuf)>; 2] = [Vec::new(), Vec::new()];
        let (mut mask_w, mut mask_h) = (0, 0);
        if o.mask.iter().any(|p| p.is_some()) {
            if o.gpu || o.aria {
                return Err("--mask: only with --tumvi on the CPU path".into());
            }
            let im = img::load_image(m, &o.cam, &cams.first().ok_or("no images")?.1)?;
            mask_w = im.w;
            mask_h = im.h;
            for c in 0..2 {
                match &o.mask[c] {
                    Some(p) if crate::mask::is_list(p) => {
                        mask_tl[c] = crate::mask::load_list(p)?;
                        writeln!(log, "masks of camera {}: {}, {} while the recording runs", c, p.display(), mask_tl[c].len()).unwrap();
                    }
                    Some(p) => {
                        mask[c] = crate::mask::load(p, im.w, im.h)?;
                        writeln!(log, "mask of camera {}: {} ({:.1} % of the image)", c, p.display(), 100.0 * mask[c].iter().filter(|&&v| v == 0).count() as f64 / mask[c].len() as f64).unwrap();
                    }
                    None => {}
                }
            }
        }
        if o.xlive && o.xcal > 0 {
            return Err("--xcal-live and --xcal: one of the two".into());
        }
        if o.xcal > 0 {
            // (the fit looks at the whole recording: of a list of masks it takes the last, the one of all the images)
            let mut xmask = mask.clone();
            for c in 0..2 {
                if let Some((_, p)) = mask_tl[c].last() {
                    xmask[c] = crate::mask::load(p, mask_w, mask_h)?;
                }
            }
            match st.as_mut() {
                Some(s) if o.tumvi => xcal(&o, m, &cam, &cams, &t_bc, s, &xmask, mask_w, &mut log),
                _ => return Err("--xcal needs --tumvi --stereo (the direct cross-camera matching)".into()),
            }
        }
        let mut xl = None;
        if o.xlive {
            if !(st.is_some() && o.tumvi && !o.gpu) {
                return Err("--xcal-live needs --tumvi --stereo on the CPU path (the direct cross-camera matching)".into());
            }
            xl = Some(XLive::new());
        }
        let frames: Vec<(f64, String)> = cams.iter().filter(|c| t_start <= c.0 && c.0 <= t_start + o.dur).cloned().collect();
        let f = std::fs::File::create(&o.out).map_err(|e| format!("{}: {}", o.out.display(), e))?;
        let mut out = std::io::BufWriter::with_capacity(1 << 20, f);
        let mut hd = String::new();
        writeln!(hd, "S {:.6}", 0.5 * (cam.fu + cam.fv)).unwrap();
        writeln!(hd, "E {}", ext_line(&t_bc)).unwrap();
        writeln!(hd, "I 0 0 0 {} {} {} {} 0 0 0 0 0 0 {} {} {}", g(q[0], 12), g(q[1], 12), g(q[2], 12), g(q[3], 12), g(bg[0], 10), g(bg[1], 10), g(bg[2], 10)).unwrap();
        writeln!(hd, "N {} {}", g(an, 6), g(gn, 6)).unwrap();
        if let Some(s) = &st {
            writeln!(hd, "E1 {}\nC 2", ext_line(&s.t_bc1)).unwrap();
        }
        out.write_all(hd.as_bytes()).map_err(|e| e.to_string())?;
        Ok(Tracker {
            o,
            cam,
            st,
            imu,
            frames,
            out,
            log,
            tr: Vec::new(),
            nid: 0,
            prev: None,
            anchors: HashMap::new(),
            tprev: None,
            lens: HashMap::new(),
            s: Stats::default(),
            mask,
            mask_w,
            mask_tl,
            mask_i: [0, 0],
            xl,
            lkp: LkParams::default21(),
            tm: [0.0; 4],
            #[cfg(feature = "cuda")]
            gpu: None,
        })
    }

    /// (camera folder, file) of the image tracked at frame k
    pub fn need_main(&self, k: usize) -> Option<(String, String)> {
        self.frames.get(k).map(|f| (self.o.cam.clone(), f.1.clone()))
    }

    /// (camera folder, file) of the other camera's image used at frame k, if any
    pub fn need_other(&self, k: usize) -> Option<(String, String)> {
        let st = self.st.as_ref()?;
        let f = self.frames.get(k)?;
        if k % self.o.step != 0 || st.frames.is_empty() {
            return None;
        }
        // the image nearest in time (the first one of equal distance, as numpy.argmin); the list is in time order
        let i = st.frames.partition_point(|c| c.0 < f.0);
        let mut j = 0;
        let mut best = f64::INFINITY;
        for c in i.saturating_sub(1)..(i + 1).min(st.frames.len()) {
            let d = (st.frames[c].0 - f.0).abs();
            if d < best {
                best = d;
                j = c;
            }
        }
        if best < 2e-3 {
            Some((st.dir.clone(), st.frames[j].1.clone()))
        } else {
            None
        }
    }

    /// the pyramid of a tracked image (host, or device on the GPU path)
    fn handle(fr: &Frame) -> Result<PyrH, String> {
        #[cfg(feature = "cuda")]
        if let Some(g) = &fr.g {
            return g.pyr.clone().map(PyrH::Gpu).ok_or_else(|| "tracked image without pyramid".to_string());
        }
        fr.pyr.clone().map(PyrH::Cpu).ok_or_else(|| "tracked image without pyramid".to_string())
    }

    fn detect(&self, im: &Gray, n: usize) -> Vec<[f32; 2]> {
        if n == 0 {
            return vec![];
        }
        let pts: Vec<[f32; 2]> = self.tr.iter().map(|t| t.p).collect();
        let mut mask = corners::detect_mask(im.w, im.h, 10, self.cam.cu, self.cam.cv, self.o.maxr, &pts, self.o.mindist);
        and_mask(&mut mask, &self.mask[0]);
        let mut c = corners::good_features(im, n, 0.01, self.o.mindist as f64, &mask, 5);
        corners::corner_subpix(im, &mut c, 3, 20, 0.01);
        c
    }

    /// One image: `fr` the tracked camera's (with pyramid), `other` the second camera's if this frame is written.
    pub fn step(&mut self, k: usize, fr: &Frame, other: Option<&Frame>) -> Result<(), String> {
        let (t, _) = self.frames[k].clone();
        let im = &fr.img;
        let cur = Self::handle(fr)?;
        let (w, h) = (im.w, im.h);
        let ki = k as i64;
        // (masks that come while the recording runs) those whose time has come
        for c in 0..2 {
            while self.mask_i[c] < self.mask_tl[c].len() && self.mask_tl[c][self.mask_i[c]].0 <= t + 1e-6 {
                self.mask[c] = crate::mask::load(&self.mask_tl[c][self.mask_i[c]].1, w, h)?;
                self.mask_i[c] += 1;
            }
        }
        let mut clock = std::time::Instant::now();
        let mut lap = |tm: &mut [f64; 4], i: usize| {
            tm[i] += clock.elapsed().as_secs_f64();
            clock = std::time::Instant::now();
        };
        if let (Some(prev), false) = (self.prev.clone(), self.tr.is_empty()) {
            let (fb, anchor) = (self.o.fb as f32, self.o.anchor as f32);
            let (cu, cv, maxr) = (self.cam.cu as f32, self.cam.cv as f32, self.o.maxr as f32);
            let lkp = self.lkp;
            // per track: frame-to-frame search both ways, then the anchor patch both ways
            #[allow(unreachable_patterns)]
            let res: Vec<(Track, u8, u8, f32, bool)> = match (&prev, &cur) {
                (PyrH::Cpu(prev), PyrH::Cpu(cur)) => {
                    let anchors = &self.anchors;
                    self.tr
                        .par_iter()
                        .map(|tk| {
                            track_one(
                                *tk,
                                ki,
                                w,
                                h,
                                fb,
                                anchor,
                                cu,
                                cv,
                                maxr,
                                || {
                                    let (p1, s1) = lk_point(prev, cur, tk.p, None, &lkp);
                                    let (p0, s2) = lk_point(cur, prev, p1, None, &lkp);
                                    ((p1, s1), (p0, s2))
                                },
                                |p1| {
                                    let ap = anchors[&tk.refk].cpu();
                                    let (q, a1) = lk_point(ap, cur, tk.refp, Some(p1), &lkp);
                                    let (b, a2) = lk_point(cur, ap, q, Some(tk.refp), &lkp);
                                    ((q, a1), (b, a2))
                                },
                            )
                        })
                        .collect()
                }
                #[cfg(feature = "cuda")]
                (PyrH::Gpu(prev), PyrH::Gpu(cur)) => self.search_gpu(prev, cur, ki, w, h)?,
                _ => return Err("host and device pyramids mixed".into()),
            };
            let mut ok: Vec<bool> = Vec::with_capacity(res.len());
            for r in &res {
                match r.1 {
                    1 => self.s.lk += 1,
                    2 => self.s.fb += 1,
                    3 => self.s.border += 1,
                    _ => {}
                }
                match r.2 {
                    1 => {
                        self.s.anch += 1;
                        self.s.corr += r.3 as f64;
                    }
                    2 => self.s.reanch += 1,
                    _ => {}
                }
                self.s.far += r.4 as u64;
                let on = r.1 == 0 && on_mask(&self.mask[0], self.mask_w, r.0.p);
                self.s.masked[0] += on as u64;
                ok.push(r.1 == 0 && !on);
            }
            self.s.n_in += res.len() as u64;
            // epipolar test, only when there is real image motion
            let idx: Vec<usize> = (0..res.len()).filter(|&i| ok[i]).collect();
            let mut dbg_epi = false;
            if idx.len() >= 20 {
                let mut disp: Vec<f32> = idx.iter().map(|&i| norm32(res[i].0.p, self.tr[i].p)).collect();
                disp.sort_by(|a, b| a.partial_cmp(b).unwrap());
                let n = disp.len();
                let med = if n % 2 == 1 { disp[n / 2] } else { (disp[n / 2 - 1] + disp[n / 2]) / 2.0 };
                if med > 2.0 {
                    let u0: Vec<[f64; 2]> = idx.iter().map(|&i| self.cam.undist([self.tr[i].p[0] as f64, self.tr[i].p[1] as f64])).collect();
                    let u1: Vec<[f64; 2]> = idx.iter().map(|&i| self.cam.undist([res[i].0.p[0] as f64, res[i].0.p[1] as f64])).collect();
                    let m0: Vec<[f32; 2]> = u0.iter().map(|u| [u[0] as f32, u[1] as f32]).collect();
                    let m1: Vec<[f32; 2]> = u1.iter().map(|u| [u[0] as f32, u[1] as f32]).collect();
                    if let Some((f, inl)) = epi::find_fundamental_ransac_seed(&m0, &m1, 2.0 / self.cam.fu, 0.999, self.o.seed) {
                        dbg_epi = true;
                        if self.o.angular != 0.0 {
                            // fisheye: judge by the angle to the epipolar plane
                            let lim = self.o.angular / self.cam.fu;
                            for (j, &i) in idx.iter().enumerate() {
                                let b0 = unit([u0[j][0], u0[j][1], 1.0]);
                                let b1 = unit([u1[j][0], u1[j][1], 1.0]);
                                let l = mat3_vec(&f, &b0);
                                let ang = (b1[0] * l[0] + b1[1] * l[1] + b1[2] * l[2]).abs() / ((l[0] * l[0] + l[1] * l[1] + l[2] * l[2]).sqrt() + 1e-12);
                                if ang > lim {
                                    ok[i] = false;
                                    self.s.epipolar += 1;
                                }
                            }
                        } else {
                            for (j, &i) in idx.iter().enumerate() {
                                if !inl[j] {
                                    ok[i] = false;
                                    self.s.ransac += 1;
                                }
                            }
                        }
                    }
                }
            }
            if let (Some(d), PyrH::Cpu(pv), PyrH::Cpu(cc)) = (dbg_out(), &prev, &cur) {
                let mut s = String::new();
                for (i, tk) in self.tr.iter().enumerate() {
                    let (p1, s1) = lk_point(pv, cc, tk.p, None, &lkp);
                    let (p0, s2) = lk_point(cc, pv, p1, None, &lkp);
                    let an = if res[i].1 == 0 && anchor > 0.0 && tk.refk != ki - 1 {
                        let (q, a1) = lk_point(self.anchors[&tk.refk].cpu(), cc, tk.refp, Some(p1), &lkp);
                        let (b, a2) = lk_point(cc, self.anchors[&tk.refk].cpu(), q, Some(tk.refp), &lkp);
                        let good = a1 && a2 && norm32(b, tk.refp) < fb && norm32(q, p1) < anchor;
                        format!("{} {} {} {} {} {} {} {}", tk.refk, q[0], q[1], a1 as u8, b[0], b[1], a2 as u8, good as u8)
                    } else {
                        format!("{} - - - - - - -", tk.refk)
                    };
                    let f = res[i].0.p;
                    writeln!(s, "T {} {} {} {} {} {} {} {} {} {} {} {} {} {} {}", k, tk.id, tk.p[0], tk.p[1], p1[0], p1[1], s1 as u8, p0[0], p0[1], s2 as u8, an, f[0], f[1], (res[i].1 == 0) as u8, ok[i] as u8).unwrap();
                }
                writeln!(s, "E {} {}", k, dbg_epi as u8).unwrap();
                d.lock().unwrap().write_all(s.as_bytes()).map_err(|e| e.to_string())?;
            }
            let mut tr = Vec::with_capacity(res.len());
            for (i, r) in res.iter().enumerate() {
                if ok[i] {
                    let mut tk = r.0;
                    if self.o.anchor > 0.0 && tk.refk < 0 {
                        tk.refk = ki;
                        tk.refp = tk.p;
                    }
                    tr.push(tk);
                }
            }
            self.tr = tr;
        }
        lap(&mut self.tm, 0);
        if self.tr.len() < self.o.nfeat {
            #[cfg(feature = "cuda")]
            let new = if self.gpu.is_some() { self.detect_gpu(fr, self.o.nfeat - self.tr.len())? } else { self.detect(im, self.o.nfeat - self.tr.len()) };
            #[cfg(not(feature = "cuda"))]
            let new = self.detect(im, self.o.nfeat - self.tr.len());
            if let Some(d) = dbg_out() {
                let mut s = String::new();
                for (j, p) in new.iter().enumerate() {
                    writeln!(s, "D {} {} {} {}", k, self.nid + j as i64, p[0], p[1]).unwrap();
                }
                d.lock().unwrap().write_all(s.as_bytes()).map_err(|e| e.to_string())?;
            }
            for p in new {
                self.tr.push(Track { id: self.nid, p, refk: ki, refp: p });
                self.nid += 1;
            }
        }
        if self.o.anchor > 0.0 {
            if self.tr.iter().any(|t| t.refk == ki) {
                self.anchors.insert(ki, cur.clone());
            }
            let used: std::collections::HashSet<i64> = self.tr.iter().map(|t| t.refk).collect();
            self.anchors.retain(|k, _| used.contains(k));
        }
        self.prev = Some(cur.clone());
        lap(&mut self.tm, 1);
        if k % self.o.step != 0 {
            return Ok(());
        }
        // ---- a written frame
        let un: Vec<[f64; 2]> = self.tr.iter().map(|tk| self.cam.undist([tk.p[0] as f64, tk.p[1] as f64])).collect();
        let mut pk: Vec<[f64; 7]> = Vec::new();
        if let Some(tp) = self.tprev {
            // trapezoid segments of the raw IMU stream clipped to [tprev, t]
            let ti = &self.imu.t;
            let j0 = util::upper_bound(ti, tp).saturating_sub(1);
            let j1 = util::lower_bound(ti, t).min(ti.len() - 1);
            for j in j0..j1 {
                let (ta, tb) = (ti[j].max(tp), ti[j + 1].min(t));
                if tb - ta > 1e-9 {
                    let wa = (0.5 * (ta + tb) - ti[j]) / (ti[j + 1] - ti[j]);
                    let mut r = [0f64; 7];
                    r[0] = tb - ta;
                    for c in 0..6 {
                        r[c + 1] = (1.0 - wa) * self.imu.d[j][c] + wa * self.imu.d[j + 1][c];
                    }
                    pk.push(r);
                }
            }
        }
        let mut right: Vec<(i64, [f64; 2])> = Vec::new();
        lap(&mut self.tm, 3);
        if let (Some(st), Some(of), false) = (&self.st, other, self.tr.is_empty()) {
            let lkp = self.lkp;
            let fu = self.cam.fu;
            if let Some((wx, wy, wok)) = &st.warp {
                // (GPU path: the remap is done on the device, below)
                let w1 = if cur.is_cpu() { Some(img::remap_linear(&of.img, wx, wy, w, h)) } else { None };
                let at = |p: [f32; 2]| -> bool {
                    let xi = (p[0].round_ties_even() as i64).clamp(0, w as i64 - 1) as usize;
                    let yi = (p[1].round_ties_even() as i64).clamp(0, h as i64 - 1) as usize;
                    wok[yi * w + xi]
                };
                let cand: Vec<usize> = (0..self.tr.len()).filter(|&i| at(self.tr[i].p)).collect();
                if !cand.is_empty() {
                    #[allow(unreachable_patterns)]
                    let res: Vec<([f32; 2], bool, [f32; 2], bool)> = match (&cur, &w1) {
                        (PyrH::Cpu(cur), Some(w1)) => {
                            let p1 = Pyr::build(w1, lkp.win, LEVELS, true);
                            cand.par_iter()
                                .map(|&i| {
                                    let (q1, s1) = lk_point(cur, &p1, self.tr[i].p, None, &lkp);
                                    let (q0, s2) = lk_point(&p1, cur, q1, None, &lkp);
                                    (q1, s1, q0, s2)
                                })
                                .collect()
                        }
                        #[cfg(feature = "cuda")]
                        (PyrH::Gpu(cur), None) => {
                            let pts: Vec<[f32; 2]> = cand.iter().map(|&i| self.tr[i].p).collect();
                            klt_gpu::cross_warp(self.gpu.as_mut().ok_or("no device state")?, cur, of, &pts, w, h)?
                        }
                        _ => return Err("host and device pyramids mixed".into()),
                    };
                    self.s.xst[0] += cand.len() as u64;
                    for (&i, &(q1, s1, q0, s2)) in cand.iter().zip(&res) {
                        if !(s1 && s2) {
                            continue;
                        }
                        self.s.xst[1] += 1;
                        if !(norm32(q0, self.tr[i].p) < 1.0) {
                            continue;
                        }
                        self.s.xst[2] += 1;
                        if !(at(q1) && q1[0] > 10.0 && q1[0] < w as f32 - 10.0 && q1[1] > 10.0 && q1[1] < h as f32 - 10.0) {
                            continue;
                        }
                        // the matched place as a ray of the second camera
                        let n1 = self.cam.undist([q1[0] as f64, q1[1] as f64]);
                        let r1 = mat3_vec(&st.r10, &[n1[0], n1[1], 1.0]);
                        if !(r1[2] > 0.1) {
                            continue;
                        }
                        let b0 = unit([un[i][0], un[i][1], 1.0]);
                        let b1 = unit(r1);
                        let l = mat3_vec(&st.ess, &b0);
                        if !((b1[0] * l[0] + b1[1] * l[1] + b1[2] * l[2]).abs() / ((l[0] * l[0] + l[1] * l[1] + l[2] * l[2]).sqrt() + 1e-12) < 1.5 / fu) {
                            continue;
                        }
                        self.s.xst[3] += 1;
                        right.push((self.tr[i].id, [r1[0] / r1[2], r1[1] / r1[2]]));
                    }
                }
            } else {
                #[allow(unreachable_patterns)]
                let res: Vec<([f32; 2], bool, [f32; 2], bool)> = match &cur {
                    PyrH::Cpu(cur) => {
                        let p1 = match &of.pyr {
                            Some(p) => p.clone(),
                            None => Arc::new(Pyr::build(&of.img, lkp.win, LEVELS, true)),
                        };
                        self.tr
                            .par_iter()
                            .map(|tk| {
                                let (q1, s1) = lk_point(cur, &p1, tk.p, None, &lkp);
                                let (q0, s2) = lk_point(&p1, cur, q1, None, &lkp);
                                (q1, s1, q0, s2)
                            })
                            .collect()
                    }
                    #[cfg(feature = "cuda")]
                    PyrH::Gpu(cur) => {
                        let pts: Vec<[f32; 2]> = self.tr.iter().map(|tk| tk.p).collect();
                        klt_gpu::cross_direct(self.gpu.as_mut().ok_or("no device state")?, cur, of, &pts)?
                    }
                };
                let (w1, h1) = (of.img.w as f32, of.img.h as f32);
                self.s.xdn[0] += res.len() as u64;
                // (--xcal-live) the matches of this frame: track, place in the second camera, row of the fit
                let mut rows: Vec<(usize, [f64; 2], f64, [f64; 3])> = Vec::new();
                let fa = 0.5 * (self.cam.fu + self.cam.fv);
                for (i, &(q1, s1, q0, s2)) in res.iter().enumerate() {
                    if !(s1 && s2 && norm32(q0, self.tr[i].p) < 1.0) {
                        continue;
                    }
                    self.s.xdn[1] += 1;
                    if !(q1[0] > 15.0 && q1[0] < w1 - 15.0 && q1[1] > 15.0 && q1[1] < h1 - 15.0 && (q1[0] as f64 - st.cam1.cu).hypot(q1[1] as f64 - st.cam1.cv) < self.o.maxr) {
                        continue;
                    }
                    self.s.xdn[2] += 1;
                    if on_mask(&self.mask[1], self.mask_w, q1) {
                        self.s.masked[1] += 1;
                        continue;
                    }
                    let u1 = st.cam1.undist([q1[0] as f64, q1[1] as f64]);
                    if self.xl.is_some() {
                        let (e0, j) = XLive::row(&st.ess, fa, unit([un[i][0], un[i][1], 1.0]), unit([u1[0], u1[1], 1.0]));
                        rows.push((i, u1, e0, j));
                        continue;
                    }
                    // epipolar line in the second camera (normalized coordinates)
                    let l = mat3_vec(&st.ess, &[un[i][0], un[i][1], 1.0]);
                    let de = (u1[0] * l[0] + u1[1] * l[1] + l[2]) / (l[0].hypot(l[1]) + 1e-12);
                    self.s.xd.push((de * fu) as f32);
                    if !(de.abs() < self.o.xepi / fu) {
                        continue;
                    }
                    right.push((self.tr[i].id, u1));
                }
                if let Some(xl) = self.xl.as_mut() {
                    let places: Vec<(i64, [f32; 2])> = self.tr.iter().map(|t| (t.id, t.p)).collect();
                    let fit: Vec<(f64, [f64; 3])> = rows.iter().map(|r| (r.2, r.3)).collect();
                    xl.frame(&places, &fit);
                    for (i, u1, e0, j) in rows {
                        let (e, gate) = xl.gate(e0, &j, self.o.xepi);
                        self.s.xd.push(e as f32);
                        if e.abs() < gate {
                            right.push((self.tr[i].id, u1));
                        }
                    }
                }
            }
        }
        lap(&mut self.tm, 2);
        self.s.nst += right.len() as u64;
        let cs = if self.o.stereo { "0 " } else { "" };
        let mut buf = String::with_capacity(64 * (pk.len() + self.tr.len() + right.len() + 1));
        writeln!(buf, "F {:.9} {} {}", t, pk.len(), self.tr.len() + right.len()).unwrap();
        for r in &pk {
            for (c, v) in r.iter().enumerate() {
                if c > 0 {
                    buf.push(' ');
                }
                buf.push_str(&g(*v, 10));
            }
            buf.push('\n');
        }
        for (tk, u) in self.tr.iter().zip(&un) {
            writeln!(buf, "{} {}{:.8} {:.8}", tk.id, cs, u[0], u[1]).unwrap();
            *self.lens.entry(tk.id).or_insert(0) += 1;
        }
        for (id, u) in &right {
            writeln!(buf, "{} 1 {:.8} {:.8}", id, u[0], u[1]).unwrap();
        }
        self.out.write_all(buf.as_bytes()).map_err(|e| e.to_string())?;
        self.tprev = Some(t);
        self.s.written.push(self.tr.len());
        lap(&mut self.tm, 3);
        Ok(())
    }

    /// Closes the file and completes the log (the summary lines of the Python tracker).
    pub fn finish(&mut self) -> Result<(), String> {
        self.out.flush().map_err(|e| e.to_string())?;
        let s = &self.s;
        let mut l: Vec<f64> = self.lens.values().map(|&v| v as f64).collect();
        l.sort_by(|a, b| a.partial_cmp(b).unwrap());
        let pct = |q: f64| -> f64 {
            if l.is_empty() {
                return f64::NAN;
            }
            let x = q * (l.len() - 1) as f64;
            let i = x.floor() as usize;
            let f = x - i as f64;
            if i + 1 < l.len() {
                l[i] + f * (l[i + 1] - l[i])
            } else {
                l[i]
            }
        };
        let nw = s.written.len().max(1) as f64;
        writeln!(
            self.log,
            "{} frames written, {:.0} tracks/frame, {} tracks, length median {:.0} mean {:.1} p90 {:.0} max {:.0} frames",
            s.written.len(),
            s.written.iter().sum::<usize>() as f64 / nw,
            l.len(),
            pct(0.5),
            l.iter().sum::<f64>() / l.len().max(1) as f64,
            pct(0.9),
            l.last().copied().unwrap_or(0.0)
        )
        .unwrap();
        writeln!(self.log, "track losses {{'lk': {}, 'fb': {}, 'border': {}, 'ransac': {}, 'in': {}, 'epipolar': {}}}", s.lk, s.fb, s.border, s.ransac, s.n_in, s.epipolar).unwrap();
        if self.o.anchor > 0.0 {
            let tot = (s.anch + s.reanch).max(1) as f64;
            writeln!(self.log, "anchor matches {}, re-anchored {} ({:.1}%), mean correction {:.3} px", s.anch, s.reanch, 100.0 * s.reanch as f64 / tot, s.corr / s.anch.max(1) as f64).unwrap();
            writeln!(self.log, "anchor found but farther than {} px from the track: {} (--anchor-far reanchor: tracks ended 0)", g(self.o.anchor, 6), s.far).unwrap();
        }
        if self.o.stereo {
            writeln!(self.log, "stereo: {:.0} right-camera matches per frame", s.nst as f64 / nw).unwrap();
        }
        if !self.mask[0].is_empty() || !self.mask[1].is_empty() {
            writeln!(self.log, "mask: {} tracks ended on the vehicle, {} cross-camera matches refused on it", s.masked[0], s.masked[1]).unwrap();
        }
        if let Some(xl) = &self.xl {
            let m = |v: [f64; 3]| format!("{:.2} {:.2} {:.2}", 1e3 * v[0], 1e3 * v[1], 1e3 * v[2]);
            let used = match xl.first {
                Some((n, d)) => format!("used from frame {} on ({:.2} {:.2} {:.2} mrad then), in {} frames; at the end {} mrad, scatter of the fits {}", n, d[0], d[1], d[2], xl.gated, m(xl.d), m(xl.sig)),
                None => "never used".to_string(),
            };
            writeln!(self.log, "cross-camera calibration, live: {} matches of {} frames with image motion ({} written), {} fits accepted; {}", xl.seen, xl.used, xl.frames, xl.fits[0].len(), used).unwrap();
        }
        if s.xdn[0] > 0 {
            let mut d = s.xd.clone();
            d.sort_by(|a, b| a.partial_cmp(b).unwrap());
            let q = |f: f64| if d.is_empty() { f32::NAN } else { d[((d.len() - 1) as f64 * f) as usize] };
            let within = |r: f32| 100.0 * d.iter().filter(|x| x.abs() < r).count() as f64 / d.len().max(1) as f64;
            writeln!(
                self.log,
                "cross-camera matching: {} tracks, matched both ways {}, inside the second image {}; distance from the epipolar line (px): quartiles {:.2} {:.2} {:.2}, within 1.5 px {:.0} %, 3 px {:.0} %, 6 px {:.0} % (gate {} px)",
                s.xdn[0],
                s.xdn[1],
                s.xdn[2],
                q(0.25),
                q(0.5),
                q(0.75),
                within(1.5),
                within(3.0),
                within(6.0),
                g(self.o.xepi, 6)
            )
            .unwrap();
        }
        if s.xst[0] > 0 {
            writeln!(self.log, "cross-camera matching: {} candidates, tracked both ways {}, forward-backward ok {}, epipolar ok {}", s.xst[0], s.xst[1], s.xst[2], s.xst[3]).unwrap();
        }
        Ok(())
    }
}

/// One image decoded, equalized, with its pyramid if `pyr`; also the seconds of the decoding and of the rest.
fn load_frame(root: &Path, cam: &str, name: &str, pyr: bool, must: bool) -> Result<(Option<Frame>, [f64; 2]), String> {
    let (raw, td) = decode(root, cam, name, must)?;
    match raw {
        Some(raw) => {
            let c = std::time::Instant::now();
            let eq = img::equalize_hist(&raw);
            let py = if pyr { Some(Arc::new(Pyr::build(&eq, 21, LEVELS, true))) } else { None };
            let fr = Frame {
                img: eq,
                pyr: py,
                #[cfg(feature = "cuda")]
                g: None,
            };
            Ok((Some(fr), [td, c.elapsed().as_secs_f64()]))
        }
        None => Ok((None, [td, 0.0])),
    }
}

/// The PNG of an image (None if it is missing and not `must`), and the seconds it took.
fn decode(root: &Path, cam: &str, name: &str, must: bool) -> Result<(Option<Gray>, f64), String> {
    let c = std::time::Instant::now();
    match img::load_image(root, cam, name) {
        Ok(raw) => Ok((Some(raw), c.elapsed().as_secs_f64())),
        Err(e) => {
            if must {
                Err(e)
            } else {
                Ok((None, c.elapsed().as_secs_f64()))
            }
        }
    }
}

type Key = (PathBuf, String, String);

#[cfg(feature = "cuda")]
type Prep = crate::gpu::Prep;
#[cfg(not(feature = "cuda"))]
type Prep = ();

/// GPU path: images decoded here (in parallel), then equalized, with pyramids, on the device. Returns the frames
/// and (seconds of decoding summed over the images, wall seconds of the device part, milliseconds of copies).
#[cfg(feature = "cuda")]
fn load_gpu(v: Vec<(Key, bool, bool)>, prep: &mut Prep) -> Result<(HashMap<Key, Frame>, [f64; 3]), String> {
    let r: Result<Vec<(Key, bool, bool, Option<Gray>, f64)>, String> =
        v.into_par_iter().map(|(key, pyr, must)| decode(&key.0, &key.1, &key.2, must).map(|(g, t)| (key, pyr, must, g, t))).collect();
    let r = r?;
    let td: f64 = r.iter().map(|x| x.4).sum();
    let c = std::time::Instant::now();
    // the equalized image comes back to the host for the tracked images (cornerSubPix)
    let items: Vec<(Key, Gray, bool, bool)> = r.into_iter().filter_map(|(key, pyr, must, g, _)| g.map(|g| (key, g, pyr, must))).collect();
    let fr = prep.frames(items, 21, LEVELS)?;
    let tp = c.elapsed().as_secs_f64();
    Ok((fr.into_iter().collect(), [td, tp, prep.xfer_ms()]))
}

#[cfg(not(feature = "cuda"))]
fn load_gpu(_v: Vec<(Key, bool, bool)>, _prep: &mut Prep) -> Result<(HashMap<Key, Frame>, [f64; 3]), String> {
    Err("srif-track was built without the cuda feature (cargo build --features cuda)".into())
}

/// Per-frame times in ms (`run_timed` with a timing file): iteration wall time, tracking (wall), loading of the
/// next images (wall), PNG decoding (summed over images), equalization + pyramids (CPU: summed; GPU: wall of the
/// device part), and the stages of `step` summed over the trackers: search, detection, cross-camera, writing;
/// host-device copies (device time, GPU path), device memory in use (MB, GPU path).
const TIMING_HEADER: &str = "# k wall track load decode prep search detect cross write xfer mem_mb nimg";

/// Drives the trackers through their recordings in one pass: frame k of all of them together, every image decoded
/// once (the image one tracker follows is the stereo partner of the other), the next images decoded while the
/// current ones are tracked. Returns seconds of wall time, the number of tracked images, and the seconds spent
/// decoding (PNG, equalization, pyramid; it runs beside the tracking).
pub fn run(trackers: &mut [Tracker]) -> Result<(f64, usize, f64), String> {
    let (a, b, c, _) = run_timed(trackers, None)?;
    Ok((a, b, c))
}

/// `run`, with per-frame times written to `timing` if given (see TIMING_HEADER), and a summary of the GPU path
/// (device, memory, copies; empty on the CPU path without timing). The tracks are the same with or without timing.
pub fn run_timed(trackers: &mut [Tracker], timing: Option<&Path>) -> Result<(f64, usize, f64, String), String> {
    let t_begin = std::time::Instant::now();
    let nmax = trackers.iter().map(|t| t.frames.len()).max().unwrap_or(0);
    let use_gpu = trackers.iter().any(|t| t.o.gpu);
    if use_gpu && !trackers.iter().all(|t| t.o.gpu) {
        return Err("--gpu must be given for all trackers of a pass".into());
    }
    let mut summary = String::new();
    #[allow(unused_mut)]
    let mut prep: Option<Prep> = None;
    #[cfg(not(feature = "cuda"))]
    if use_gpu {
        return Err("--gpu: srif-track was built without the cuda feature (cargo build --features cuda)".into());
    }
    #[cfg(feature = "cuda")]
    if use_gpu {
        let d = crate::gpu::init()?;
        writeln!(summary, "GPU: {}", d).unwrap();
        for t in trackers.iter_mut() {
            let warp = t.st.as_ref().and_then(|s| s.warp.as_ref()).map(|(x, y, _)| (x.as_slice(), y.as_slice()));
            t.gpu = Some(crate::gpu::TGpu::new(warp, &t.lkp, timing.is_some())?);
        }
        prep = Some(crate::gpu::Prep::new(timing.is_some())?);
    }
    let needs = |trs: &[Tracker], k: usize| -> Vec<(Key, bool, bool)> {
        // (image, with pyramid, must exist)
        let mut v: Vec<(Key, bool, bool)> = Vec::new();
        let mut add = |key: Key, pyr: bool, must: bool| {
            if let Some(e) = v.iter_mut().find(|e| e.0 == key) {
                e.1 |= pyr;
                e.2 |= must;
            } else {
                v.push((key, pyr, must));
            }
        };
        for t in trs {
            if let Some((c, n)) = t.need_main(k) {
                add((t.o.mav0.clone(), c, n), true, true);
            }
            if let Some((c, n)) = t.need_other(k) {
                // matched as it is (not redrawn through the first camera): its pyramid can be built with the decoding
                let direct = t.st.as_ref().map_or(false, |s| s.warp.is_none());
                add((t.o.mav0.clone(), c, n), direct, false);
            }
        }
        v
    };
    // (frames, [decoding s, equalization + pyramid s, copies ms])
    let load = |v: Vec<(Key, bool, bool)>, prep: Option<&mut Prep>| -> Result<(HashMap<Key, Frame>, [f64; 3]), String> {
        if let Some(p) = prep {
            return load_gpu(v, p);
        }
        let r: Result<Vec<(Key, Option<Frame>, [f64; 2])>, String> =
            v.into_par_iter().map(|(key, pyr, must)| load_frame(&key.0, &key.1, &key.2, pyr, must).map(|(f, t)| (key, f, t))).collect();
        let r = r?;
        let tm = [r.iter().map(|x| x.2[0]).sum(), r.iter().map(|x| x.2[1]).sum(), 0.0];
        Ok((r.into_iter().filter_map(|(k, f, _)| f.map(|f| (k, f))).collect(), tm))
    };
    let mut cur = load(needs(trackers, 0), prep.as_mut())?.0;
    let mut nimg = 0;
    let mut tload = 0.0;
    let mut tlines = String::new();
    let (mut xfer_tot, mut mem_peak) = (0.0f64, 0usize);
    if timing.is_some() {
        tlines.push_str(TIMING_HEADER);
        tlines.push('\n');
    }
    for k in 0..nmax {
        let c_iter = std::time::Instant::now();
        let tm0: Vec<[f64; 4]> = trackers.iter().map(|t| t.tm).collect();
        let nx = if k + 1 < nmax { needs(trackers, k + 1) } else { vec![] };
        let prep_r = prep.as_mut();
        let (a, b) = rayon::join(
            || -> (Result<usize, String>, f64) {
                let c = std::time::Instant::now();
                let r: Result<Vec<usize>, String> = trackers
                    .par_iter_mut()
                    .map(|t| {
                        let Some((c, n)) = t.need_main(k) else { return Ok(0) };
                        let fr = cur.get(&(t.o.mav0.clone(), c, n)).ok_or("image not loaded")?;
                        let ot = t.need_other(k).and_then(|(c, n)| cur.get(&(t.o.mav0.clone(), c, n)));
                        t.step(k, fr, ot)?;
                        Ok(1)
                    })
                    .collect();
                (r.map(|v| v.iter().sum()), c.elapsed().as_secs_f64())
            },
            || {
                let c = std::time::Instant::now();
                let r = load(nx, prep_r);
                (r, c.elapsed().as_secs_f64())
            },
        );
        let ni = a.0?;
        nimg += ni;
        let (frames, ltm) = b.0?;
        cur = frames;
        tload += b.1;
        #[cfg(feature = "cuda")]
        if use_gpu {
            // every stream has been synchronized: the device buffers dropped so far can be handed out again
            srif_gpu::track::pool_recycle();
        }
        if timing.is_some() {
            let mut st = [0f64; 4];
            for (t, t0) in trackers.iter().zip(&tm0) {
                for i in 0..4 {
                    st[i] += t.tm[i] - t0[i];
                }
            }
            #[allow(unused_mut)]
            let (mut xfer, mut mem) = (ltm[2], 0usize);
            #[cfg(feature = "cuda")]
            if use_gpu {
                for t in trackers.iter_mut() {
                    xfer += t.gpu.as_mut().map_or(0.0, |g| g.xfer_ms());
                }
                mem = crate::gpu::mem_used().0;
            }
            xfer_tot += xfer;
            mem_peak = mem_peak.max(mem);
            writeln!(
                tlines,
                "{} {:.4} {:.4} {:.4} {:.4} {:.4} {:.4} {:.4} {:.4} {:.4} {:.4} {:.1} {}",
                k,
                1e3 * c_iter.elapsed().as_secs_f64(),
                1e3 * a.1,
                1e3 * b.1,
                1e3 * ltm[0],
                1e3 * ltm[1],
                1e3 * st[0],
                1e3 * st[1],
                1e3 * st[2],
                1e3 * st[3],
                xfer,
                mem as f64 / 1048576.0,
                ni
            )
            .unwrap();
        }
    }
    for t in trackers.iter_mut() {
        t.finish()?;
    }
    if let Some(p) = timing {
        std::fs::write(p, &tlines).map_err(|e| format!("{}: {}", p.display(), e))?;
        if use_gpu {
            writeln!(summary, "GPU: host-device copies {:.1} ms in all ({:.3} ms per tracked image)", xfer_tot, xfer_tot / nimg.max(1) as f64).unwrap();
        }
    }
    #[cfg(feature = "cuda")]
    if use_gpu {
        let (now, base) = crate::gpu::mem_used();
        writeln!(
            summary,
            "GPU: device memory in use {:.0} MB after the context was created, {:.0} MB at the end{}; pool of images and pyramids {:.0} MB",
            base as f64 / 1048576.0,
            now as f64 / 1048576.0,
            if timing.is_some() { format!(", {:.0} MB at most (sampled per frame)", mem_peak as f64 / 1048576.0) } else { String::new() },
            srif_gpu::track::pool_bytes() as f64 / 1048576.0
        )
        .unwrap();
    }
    Ok((t_begin.elapsed().as_secs_f64(), nimg, tload, summary))
}

#[cfg(test)]
mod tests {
    use super::*;

    /// `XLive` finds the rotation that was put between the header's extrinsics and the matches, uses it once enough
    /// of them have been seen, does not let a vehicle at rest repeat its matches, and keeps its estimate through
    /// matches that agree on nothing.
    #[test]
    fn xlive_finds_the_rotation() {
        let fu = 280.0;
        // header: second camera 8 cm beside the first, same attitude
        let t10 = [-0.08, 0.0, 0.0];
        let ess = [[0.0, -t10[2], t10[1]], [t10[2], 0.0, -t10[0]], [-t10[1], t10[0], 0.0]];
        let d_true = [4e-3, -2e-3, 1e-3];
        let rt = rot_exp([-d_true[0], -d_true[1], -d_true[2]]);
        let mut s = 12345u64;
        let mut rnd = move || {
            s = s.wrapping_mul(6364136223846793005).wrapping_add(1442695040888963407);
            ((s >> 33) as f64) / (1u64 << 31) as f64
        };
        // points all over the field of view at 1 to 30 m; `off`: px of error across the epipolar plane, up to
        let mut rows_of = |n: usize, d: &M3, off: f64| -> Vec<(f64, [f64; 3])> {
            (0..n)
                .map(|_| {
                    let z = 1.0 + 29.0 * rnd();
                    let x0 = [z * (1.6 * rnd() - 0.8), z * (1.2 * rnd() - 0.6), z];
                    let x1 = mat3_vec(d, &[x0[0] + t10[0], x0[1] + t10[1], x0[2] + t10[2]]);
                    let (e0, j) = XLive::row(&ess, fu, unit(x0), unit(x1));
                    (e0 + off * (2.0 * rnd() - 1.0), j)
                })
                .collect()
        };
        let places = |k: usize| -> Vec<(i64, [f32; 2])> { (0..40).map(|i| (i as i64, [10.0 * i as f32 + 8.0 * k as f32, 100.0])).collect() };
        let mut xl = XLive::new();
        // at rest: 200 frames of the same matches
        let rest = rows_of(50, &rt, 0.0);
        for _ in 0..200 {
            xl.frame(&places(0), &rest);
        }
        assert_eq!((xl.used, xl.seen), (1, 50), "a vehicle at rest gives its matches once");
        assert!(!xl.ok);
        assert_eq!(xl.gate(1.0, &[fu, 0.0, 0.0], 1.5), (1.0, 1.5), "without an estimate the gate is the calibration's");
        // in motion
        let mut all = Vec::new();
        for k in 1..=40 {
            let r = rows_of(50, &rt, 0.3);
            xl.frame(&places(k), &r);
            assert_eq!(xl.ok, k >= 14, "used from the tenth fit accepted on, the first one with 300 matches (frame {k})");
            all.extend(r);
        }
        for x in 0..3 {
            assert!((xl.d[x] - d_true[x]).abs() < 2e-4, "axis {x}: {} against {}", xl.d[x], d_true[x]);
        }
        let worst = all.iter().map(|(e0, j)| xl.gate(*e0, j, 1.5).0.abs()).fold(0.0, f64::max);
        assert!(worst < 0.5, "matches {worst} px from their epipolar planes at the estimate");
        let (_, g1) = xl.gate(all[0].0, &all[0].1, 1.5);
        assert!(g1 < 1.6, "the gate with fits that agree: {g1}");
        // matches spread over 6 px either way: no fit of them is accepted, the estimate stays
        // (the first of these frames still share the 2000 rows with the good ones)
        for k in 41..=100 {
            xl.frame(&places(k), &rows_of(50, &rt, 6.0));
        }
        let (d, n) = (xl.d, xl.fits[0].len());
        for k in 101..=140 {
            xl.frame(&places(k), &rows_of(50, &rt, 6.0));
        }
        assert_eq!(xl.rows.len(), XL_ROWS);
        assert!(xl.fits[0].len() == n && xl.d == d && xl.ok, "{} fits accepted after {}", xl.fits[0].len(), n);
        for x in 0..3 {
            assert!((xl.d[x] - d_true[x]).abs() < 5e-4, "axis {x} after the spread: {} against {}", xl.d[x], d_true[x]);
        }
    }
}
