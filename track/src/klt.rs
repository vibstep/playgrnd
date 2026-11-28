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
    pub zero_bg: bool,
    pub maxr: f64,
    pub angular: f64,
    pub fb: f64,
    pub anchor: f64,
    pub cam: String,
    pub cam2: Option<String>,
    /// start of the RANSAC generator of the epipolar test; 0 = OpenCV's fixed one (what the Python tracker runs with)
    pub seed: u64,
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
            zero_bg: false,
            maxr: 1e9,
            angular: 0.0,
            fb: 1.0,
            anchor: 0.0,
            cam: "cam0".into(),
            cam2: None,
            seed: 0,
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
        if !o.aria && !o.tumvi {
            return Err("give --aria or --tumvi (the radial-tangential model of the Python tracker is not ported)".into());
        }
        if o.t0.is_nan() {
            return Err("--t0 is required (the search of a static segment is not ported)".into());
        }
        let m = &o.mav0;
        let cam2 = o.cam2.clone().unwrap_or_else(|| if o.cam == "cam1" { "cam0".into() } else { "cam1".into() });
        let model = if o.aria { Model::Aria } else { Model::Kb };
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
            let d = util::yaml_list(&cy, "aria_params")?;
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
                let d = util::yaml_list(&c1, "aria_params")?;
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
        let mask = corners::detect_mask(im.w, im.h, 10, self.cam.cu, self.cam.cv, self.o.maxr, &pts, self.o.mindist);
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
                ok.push(r.1 == 0);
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
                for (i, &(q1, s1, q0, s2)) in res.iter().enumerate() {
                    if !(s1 && s2 && norm32(q0, self.tr[i].p) < 1.0) {
                        continue;
                    }
                    if !(q1[0] > 15.0 && q1[0] < w1 - 15.0 && q1[1] > 15.0 && q1[1] < h1 - 15.0 && (q1[0] as f64 - st.cam1.cu).hypot(q1[1] as f64 - st.cam1.cv) < self.o.maxr) {
                        continue;
                    }
                    let u1 = st.cam1.undist([q1[0] as f64, q1[1] as f64]);
                    // epipolar line in the second camera (normalized coordinates)
                    let l = mat3_vec(&st.ess, &[un[i][0], un[i][1], 1.0]);
                    if !((u1[0] * l[0] + u1[1] * l[1] + l[2]).abs() / (l[0].hypot(l[1]) + 1e-12) < 1.5 / fu) {
                        continue;
                    }
                    right.push((self.tr[i].id, u1));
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
