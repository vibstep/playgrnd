//! Photometric front end of the bracket estimator (port of brk_photo.inc and of the image side of photo.hpp).
//! PHOTO=1: in addition to the corner tracks of the tracks file, 2: instead of them.
//!
//! A point is created on a gradient pixel of the newest image of a camera, keeps an intensity template from that
//! image, and in every later frame its template is aligned on intensity starting from where the estimator predicts
//! it (state of the new frame after the inertial prediction, current estimate of the point). The aligned position is
//! an ordinary observation `Ob { id, cam, z, w }` of the estimator, with scalar weight PHW (PHW2=1: and the 2x2
//! direction weight `Ob::wm` from the alignment's Hessian, track.rs `View::w2`). The point itself is an
//! ordinary point of the estimator (created by `add_frame` at its first observation, depth by `init_depth` from its
//! stereo pair or from its second frame); gating and strikes are the estimator's (GATEMODE=1): a track it drops
//! (`dead`) or a point it erases ends here too.
//!
//! The estimator calls four hooks, at the same places as brk.cpp:
//!   `photo_setup`  options, calibration, image list                        (main, once; false: stop)
//!   `photo_track`  observations of the new frame: live points, new points  (add_frame, after the prediction;
//!                                                                           called only when `Photo::mode` != 0)
//!   `photo_after`  realignment after the solve (PHRELIN=1), sky (SKYEL), observation log (OBSLOG)
//!                                                                          (main, after add_frame)
//!   `photo_done`   statistics                                              (main, at the end)
//! and reads `Photo::known_pol` / `Photo::is_dorm` in `elim_scalar` (REKNOWN).
//!
//! The estimator keeps a point that has rows as long as `last_fr[id]` says more observations may come: the front end
//! owns that entry for its points (i32::MAX while the template is tracked, the last frame seen once it is dropped,
//! last frame seen + GAPMAX for a point kept to be found again, REACQ). PHRETRY leaves `last_fr` as it is; a point in
//! its retry window is held by the estimator's removal test (`Photo::is_rt`, slide.rs `gone_pt`; track.rs `rt_lost`).
//!
//! Modules: `img` (images, PNG, pyramid), `align` (templates, alignment, 2x2 eigen-decomposition as Eigen), `cand`
//! (candidate pixels), `track` (the per-frame work: `photoObs`, `phStereoInit`, `photoTrack`, `photoReacquire`,
//! `photoRealign`), `sem` (SEMMASK: points on masked semantic classes dropped; its hook `sem_frame` is called by
//! `add_frame` after `photo_track`), `sem_live` (SEMLIVE: the label-map server's child process and worker thread), this file (state, options, hooks). What it uses of the estimator: `Brk::w` (frames `fr`,
//! extrinsics `rc`, `tc` at their current estimates, camera model `cam`, switches `cfg`, `k`, `ld`, `dense_delta`,
//! `mature`), `Brk::pt` (`f`, `lin`, `a`, `d`, `refs`, `host`, `hi`, `hcam`, `ra`, `ca`, `moved`), `Brk::dead`,
//! `Brk::last_fr`, `Brk::build_refs`, `Brk::optimize`. The intrinsics are the factory ones of PHCAL, fixed.
use crate::Real;
pub mod align;
pub mod cand;
#[cfg(feature = "cuda")]
mod fe_gpu;
pub mod img;
pub mod lplog;
pub mod renew;
pub mod sem;
pub mod sem_live;
mod track;

use crate::brk::Brk;
use crate::cam::Kb;
use crate::config::{env, env_str};
use crate::fmt::{atof, g6};
use crate::mat::*;
use crate::nav::Nav;
use crate::points::{Fr, Ob, Pt, Win};
use crate::qr::FullPivLu3;
use align::Pattern;
use img::Img;
use std::collections::{BTreeMap, BTreeSet};
use std::io::Write;

/// distance (pixels) of the two extra rays of a point, from which the warp of its patch is computed
pub(crate) const PHD: Real = 2.0;

/// PHMASK=<png>[,<png>]: per primary camera an 8-bit grey image of the size of the camera's images, 0 where the
/// camera sees the vehicle itself (a drone's frame; `srif-track mask` makes the files). No point is made on such a
/// pixel and a point predicted onto one is not followed in that image. Empty: no mask. (The files are read once and
/// kept for the life of the process, so that the switches stay a plain copyable value.)
/// A file `.txt` is the list of `srif-track mask --live`, lines "time file": the masks as they are known while the
/// recording runs, each used for the frames from its time on (`Photo::mask_at`); before the first one there is none.
#[derive(Clone, Copy)]
pub struct Mask {
    pub d: [&'static [u8]; 2],
    pub w: usize,
}

impl std::fmt::Debug for Mask {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        write!(f, "Mask({} and {} pixels, width {})", self.d[0].len(), self.d[1].len(), self.w)
    }
}

impl Mask {
    /// is the pixel of camera c on the vehicle
    #[inline]
    pub fn on(&self, c: usize, x: Real, y: Real) -> bool {
        if c >= 2 || self.d[c].is_empty() || !(x >= 0.0 && y >= 0.0) {
            return false;
        }
        let (xi, yi) = (x.round() as usize, y.round() as usize);
        xi < self.w && yi * self.w + xi < self.d[c].len() && self.d[c][yi * self.w + xi] == 0
    }
}

/// A mask file: its width and its pixels, kept for the life of the process (`w0`: the width it must have, 0 any).
fn read_mask(f: &str, w0: usize) -> Option<(usize, &'static [u8])> {
    match std::fs::read(f).ok().and_then(|b| img::decode_png_raw(&b)) {
        Some((w, h, 1, d)) if d.len() == w * h && (w0 == 0 || w0 == w) => Some((w, Box::leak(d.into_boxed_slice()))),
        _ => None,
    }
}

/// The list of `srif-track mask --live`: lines "<time> <file>" in time order, a file without a folder of its own
/// being next to the list ('#' lines and empty ones skipped).
fn mask_list(f: &str) -> Result<Vec<(f64, String)>, String> {
    let txt = std::fs::read_to_string(f).map_err(|e| format!("cannot read the list {}: {}", f, e))?;
    let dir = std::path::Path::new(f).parent().unwrap_or(std::path::Path::new("."));
    let mut v = Vec::new();
    for l in txt.lines().map(|l| l.trim()).filter(|l| !l.starts_with('#') && !l.is_empty()) {
        match l.split_once(char::is_whitespace).and_then(|(t, n)| Some((t.parse::<f64>().ok()?, n.trim()))) {
            Some((t, n)) if t.is_finite() && !n.is_empty() => v.push((t, dir.join(n).to_string_lossy().into_owned())),
            _ => return Err(format!("{}: not a line \"time file\": {}", f, l)),
        }
    }
    if v.windows(2).any(|a| a[1].0 < a[0].0) {
        return Err(format!("{}: the times are not in order", f));
    }
    Ok(v)
}

impl Photo {
    /// (PHMASK with a list) the masks whose time has come at a frame of time `t`
    pub(crate) fn mask_at(&mut self, t: f64) {
        for c in 0..2 {
            while self.mask_i[c] < self.mask_tl[c].len() && self.mask_tl[c][self.mask_i[c]].0 <= t + 1e-6 {
                let f = &self.mask_tl[c][self.mask_i[c]].1;
                match read_mask(f, self.o.mask.w) {
                    Some((w, d)) => {
                        eprintln!("photo: mask of camera {} from {:.3} s on: {} ({:.1} % of the image is the vehicle)", c, t, f, 100.0 * d.iter().filter(|&&v| v == 0).count() as f64 / d.len() as f64);
                        self.o.mask.d[c] = d;
                        self.o.mask.w = w;
                    }
                    None => eprintln!("PHMASK: {} is not an 8-bit grey PNG (of the width of the other camera's mask); the mask before it stays", f),
                }
                self.mask_i[c] += 1;
            }
        }
    }
}

/// The switches of the front end (environment; names and defaults of brk_photo.inc, see `photo_setup`)
#[derive(Clone, Copy, Debug)]
pub struct Opts {
    /// PHMASK: the vehicle in the images
    pub mask: Mask,
    /// PHXBLUR (0): cross-blurred alignment at level 0 when the host's and the target's smear segments
    /// differ by more than PHXBMIN (0.75 px); PHXBM (5) margin of the stored patch (px), PHXBN (9) samples along a
    /// segment at most (one every 0.5 px); the smear: the rotation of the frame over the exposure (pls.rs FrSh).
    /// `xblur`: on in any mode; `xb_mode` 1 (PHXBLUR=1): template x target segment against image x host segment;
    /// 2 (PHXBLUR=2): only the extras of the smallest common blur (align.rs `xblur_extra`); 3 (PHXBLUR=3): only the
    /// extras of the linear common blur (align.rs `xblur_linear`), scaled by `xb_k` (PHXBK, 1; in (0, 1]); 0: off
    pub xblur: bool,
    pub xb_mode: u8,
    pub xb_k: Real,
    pub xb_min: Real,
    pub xb_m: i32,
    pub xb_n: usize,
    /// (PHXBCONV) 1: a cross-blurred alignment that ran into the limit on its steps is not taken; 2: the damped
    /// iteration (a step only when the rms residual gets lower, `align_xblur_damped`), always taken
    pub xb_conv: u8,
    /// PHN (600): points wanted (per host camera with PHCAMS=2)
    pub n: i32,
    /// PHLEV (2): pyramid levels above the image
    pub lev: i32,
    /// PHCELL (10): cell of the grid of new points (one tracked point per cell)
    pub cell: i32,
    /// PHSTEREO (1): the other camera's observation at creation and in every later frame
    pub stereo: i32,
    /// PHCAMS (1): host cameras of new points
    pub cams: i32,
    /// PHTRACE (5): frames during which a point without stereo match is searched along its epipolar curve
    pub trace: i32,
    /// PHSML (0): coarser pyramid levels averaged into the score of a place of an epipolar search
    pub sml: i32,
    /// PHBLOCK (0): size of the blocks of the per-block gradient threshold (0: one threshold for the image)
    pub block_thr: i32,
    /// PHRELIN (0): realignment of the newest frame's observations after its solve, and a second solve
    pub relin: i32,
    /// SKYAGE (3)
    pub sky_age: i32,
    /// PHXFOLLOW (0): a point lost in its host camera is looked for in the other one
    pub xfollow: bool,
    /// PHGAMMA (1): square root of the intensities
    pub gamma: bool,
    /// PHSWARP (default PHARIA): the patch is warped for the stereo search (cameras rotated against each other)
    pub swarp: bool,
    /// PHPRE (1 with more than one thread): the next frame's images are decoded in the background
    pub prefetch: bool,
    /// PHSIG (10), PHMIN (.15): intensity sigma and floor of the position sigma, for the information test
    pub sig: Real,
    pub min: Real,
    /// PHZ (.75): lowest correlation of an accepted alignment
    pub z: Real,
    /// PHMAXD (8): largest distance of the aligned position from the prediction
    pub max_d: Real,
    /// PHFLOOR (4): gradient noise subtracted from the eigenvalues of the Hessian
    pub floor: Real,
    /// PHGRAD (7): candidates are above the median gradient + this
    pub grad: Real,
    /// PHMAXR (230): radius of the image circle
    pub max_r: Real,
    /// largest inverse distance of the epipolar searches (not a switch)
    pub rho_max: Real,
    /// PHW (1): weight of a photometric observation
    pub w: Real,
    /// PHW2 (0): every observation made by a patch alignment gets the direction weight M = A F A^-1 of its patch
    /// (`Ob::wm`, align.rs `w2_rel`) on top of the scalar weight; PHW2SIG (PHSIG) intensity sigma and PHW2MIN (SIGPX)
    /// floor of the position sigma (px) of F
    pub w2: bool,
    pub w2_sig: Real,
    pub w2_min: Real,
    /// PHBLURW=k (0: off; needs the smear's inputs, PHXBLUR): an observation of a grey camera made by a patch alignment
    /// gets a direction weight for its motion blur (`Ob::wm`, on top of PHW2's): along the smear segment of its pixel
    /// (the body's rotation over the exposure, b px long) the weight is 1 / sqrt(1 + (k b)^2), across it 1
    /// (track.rs `View::blur_wm`)
    pub blur_w: Real,
    /// PHDCX<c>, PHDCY<c> (0, 0; experimental): a constant shift of camera c's measured pixels, given in the
    /// camera's full-size pixels, taken out on the way to the estimator (track.rs `to_est`): a static decentering of
    /// the factory model as the camera's own rows show it (the tracking itself is not touched). Stored in the front
    /// end's pixels of the camera (an auxiliary camera's level). Zero: the code before.
    pub dc: [V2; crate::MAXCAM],
    /// PHSZ (.9), PHSU (.1): correlation of a stereo match at creation; margin of an ambiguous one
    pub sz: Real,
    pub su: Real,
    /// PHEPI (0: off; px): the other camera's observation of a live point is taken from the epipolar curve of the
    /// point's host-camera pixel in the same frame (track.rs `obs_epi`): the alignment starts on the curve and an
    /// alignment that ends farther than this from it is not taken
    pub epi: Real,
    /// PHTEPI (0: off; px): the host camera's observation of a point whose depth is still uncertain is taken from the
    /// segment of its epipolar curve in the new frame (track.rs `obs_tepi`): the curve of the point as its inverse
    /// distance runs over the estimator's value +- PHTEPIK (3) standard deviations (`Pt::sr`; the whole range
    /// 0 .. rho_max while there is none), fattened by PHTEPI px for the uncertainty of the frame's predicted pose.
    /// For points that are not mature, or at most PHTEPIAGE (10) frames old.
    pub tepi: Real,
    pub tepi_k: Real,
    pub tepi_age: i32,
    /// PHTEPIU (3; 0: the fixed width PHTEPI): the width of the band around the segment follows the estimator's
    /// uncertainty of the predicted pose: sqrt(PHTEPI^2 + (PHTEPIU s)^2) px, s the largest standard deviation of the
    /// point's predicted place under the error of the pose of the new frame relative to the last one
    /// (`pred_pose_cov`: velocity, tilt and biases of the last frame over the interval). PHTEPI is then the part the
    /// estimator does not know: the noise of the alignment and what the models leave out. While there is no
    /// covariance of the last frame (the first frames after a start) nothing is refused.
    pub tepi_u: Real,
    /// PHCORN (0): corner-like points only (ratio of the eigenvalues of the patch Hessian)
    pub corn: Real,
    /// PHCANDCORN (0): the candidate of a cell is the pixel of largest corner response (smaller eigenvalue of the
    /// structure tensor over the template's window) among those above the gradient threshold (cand.rs)
    pub cand_corn: bool,
    /// PHFAR (1), PHMONO (1): largest share of far points and of points of unknown depth
    pub far_frac: Real,
    pub mono_frac: Real,
    /// PHNEARD (.5): stereo disparity (pixels) from which a new point is near
    pub near_d: Real,
    /// HOREL (-100): no new points above this elevation (degrees)
    pub hor_el: Real,
    /// SKYEL (-100), SKYRHO (.02): far points above this elevation are dropped (also with PHOTO=0)
    pub sky_el: Real,
    pub sky_rho: Real,
    /// REACQ (0): lost points kept and looked for again: bit 1 by a search with a consensus offset, bit 2 by the
    /// plain alignment from the predicted place
    pub reacq: i32,
    /// GAPMAX (30): frames a lost point is kept
    pub gap_max: i32,
    /// REAGE (20), REAGE2 (3): frames lost before the search / before the plain alignment
    pub re_min_age: i32,
    pub re_min_age2: i32,
    /// REN (150): candidates per camera; REVOTES (6); REMAX (3000): points kept at most
    pub re_n: i32,
    pub re_min_votes: i32,
    pub re_max: i32,
    /// RER (24): radius of the search (pixels); REANG (35): largest change of the viewing direction (degrees)
    pub re_r: Real,
    pub re_ang: Real,
    /// REW (1): weight of the observation of a point found again
    pub re_w: Real,
    /// PHRETRY (0: off): a point lost by the front end (with rows in the estimator) is tried again by the plain
    /// alignment from its predicted place (host camera, then the other one; the normal limits of a tracked point) in
    /// each of the next `rt_n` frames, whatever the keyrig conditions; accepted only within PHRETRYD (2.5) px of the
    /// prediction, no consensus test; its observation has the weight PHRETRYW (PHW). The estimator keeps the point
    /// through the window (`last_fr`); after it, if not found, all is as without the switch
    pub rt_n: i32,
    pub rt_d: Real,
    pub rt_w: Real,
    /// (rig.rs) the auxiliary cameras (2 ..; `CAM<k>_FE=aux`; the RGB camera of RGB=1 is one): their options by camera
    /// index, and the list of them in order
    pub aux: [AuxO; crate::MAXCAM],
    pub naux: usize,
    pub auxc: [usize; crate::MAXCAM],
}

/// The options of an auxiliary camera k of the front end (keys CAM<k>_*; RGB* for the RGB camera of RGB=1)
#[derive(Clone, Copy, Debug)]
pub struct AuxO {
    /// USE (RGBUSE, 3): bit 1: the points of the primary cameras are followed into its image; bit 2: points are made
    /// on its image (template there), with their observations in the primary cameras
    pub use_: i32,
    /// N (RGBN, PHN): points wanted with a template of its image; LEV (RGBLEV, 1): the image is used at 1 / 2^lev of
    /// its size; weight of an observation in it: PHW x W (RGBW, 1) x (focal length of the image as used / that of
    /// camera 0), i.e. W = 1: the noise of a primary observation, in pixels of the image as used
    pub n: i32,
    pub lev: i32,
    pub w: Real,
    /// radius of the image circle (pixels of the image as used): MAXR (RGBMAXR; pixels at full size; default the valid
    /// radius of the calibration - 60)
    pub max_r: Real,
    /// DEC (RGBDEC, 1): (JPEG streams) the luminance plane decoded at the reduced size; 0: the reference decoding
    pub fast: bool,
    /// HOST (RGBHOST, 0): where the estimator hosts a point made on its image (the camera of its first observation):
    /// 0 the anchor camera (its observation there is required); 1 this camera (the anchor observation still
    /// required); 2 this camera, no anchor observation required
    pub host: i32,
    /// TRY (RGBTRY, 0: no limit): candidates of its image tried per frame at most
    pub try_: i32,
    /// ANCHOR (0): the primary camera that must see a point made on this camera (the estimator hosts it there);
    /// PARTNER (1; -1: none): the other primary camera, searched for the distance
    pub anchor: usize,
    pub partner: i32,
    /// BLURP (RGBBLURP, 0: off): a point whose predicted blur in its image (px of the image as used) is longer is not
    /// aligned there in that frame (track.rs `blur_gate`)
    pub blurp: Real,
    /// BLURTE (RGBBLURTE ms, 0: none; s here): the point gate lets every point pass in an image whose exposure is at or
    /// under that
    pub blurte: Real,
}
impl Default for AuxO {
    fn default() -> Self {
        AuxO { use_: 0, n: 0, lev: 1, w: 1.0, max_r: 300.0, fast: true, host: 0, try_: 0, anchor: 0, partner: 1, blurp: 0.0, blurte: 0.0 }
    }
}
impl Default for Opts {
    fn default() -> Self {
        Opts {
            xblur: false,
            xb_mode: 0,
            xb_k: 1.0,
            xb_min: 0.75,
            xb_m: 5,
            xb_n: 9,
            xb_conv: 0,
            n: 600,
            lev: 2,
            cell: 10,
            stereo: 1,
            cams: 1,
            trace: 5,
            sml: 0,
            block_thr: 0,
            relin: 0,
            sky_age: 3,
            xfollow: false,
            gamma: true,
            swarp: false,
            prefetch: false,
            sig: 10.0,
            min: 0.15,
            z: 0.75,
            max_d: 8.0,
            floor: 4.0,
            grad: 7.0,
            mask: Mask { d: [&[], &[]], w: 0 },
            max_r: 230.0,
            rho_max: 4.0,
            w: 1.0,
            w2: false,
            w2_sig: 10.0,
            w2_min: 0.3,
            blur_w: 0.0,
            dc: [V2::zeros(); crate::MAXCAM],
            sz: 0.9,
            su: 0.1,
            epi: 0.0,
            tepi: 0.0,
            tepi_k: 3.0,
            tepi_age: 10,
            tepi_u: 3.0,
            corn: 0.0,
            cand_corn: false,
            far_frac: 1.0,
            mono_frac: 1.0,
            near_d: 0.5,
            hor_el: -100.0,
            sky_el: -100.0,
            sky_rho: 0.02,
            reacq: 0,
            gap_max: 30,
            re_min_age: 20,
            re_min_age2: 3,
            re_n: 150,
            re_min_votes: 6,
            re_max: 3000,
            re_r: 24.0,
            re_ang: 35.0,
            re_w: 1.0,
            rt_n: 0,
            rt_d: 2.5,
            rt_w: 1.0,
            aux: [AuxO::default(); crate::MAXCAM],
            naux: 0,
            auxc: [0; crate::MAXCAM],
        }
    }
}

/// A point of the front end. "Host" below is the template's view: the frame of creation, or (PHRENEW, renew.rs) the
/// frame its template was last taken in; the point of the estimator is not affected by either.
#[derive(Clone, Debug)]
pub struct PPt {
    /// host pixel
    pub u: V2,
    /// host camera pose in the world (estimate when created, refreshed after the first solve)
    pub rh: M3,
    pub ph: V3,
    /// unit rays of u, u + (D, 0), u + (0, D)
    pub ray: [V3; 3],
    /// template, one per pyramid level (empty where the patch left the image)
    pub t: Vec<Vec<f32>>,
    /// frame of creation, last frame with an observation
    pub born: i32,
    pub seen: i32,
    /// (PHRENEW) frame the template was taken in (-1: `born`, never renewed; `tpl_fr`), renewals
    pub tf: i32,
    pub nr: i32,
    pub stereo: bool,
    /// at creation: 0 near (stereo disparity), 1 far (stereo, no disparity), 2 unknown (no stereo match)
    pub cls: usize,
    /// host camera
    pub hc: usize,
    /// lost, kept by the estimator (REACQ): searched for again
    pub dorm: bool,
    pub lost_fr: i32,
    /// (dormant) distance from the host camera when it was lost
    pub hd: Real,
    /// GPU path: the template's slot in the device store (-1: none; `t` is empty then)
    pub slot: i32,
    /// (PLS, pls.rs) time of the host pixel's row against the stamp of its image (s; 0: model not used)
    pub dh: Real,
    /// (PHXBLUR) the level-0 patch with margin around the host pixel (align.rs `make_patch`; empty: none)
    /// and the host image's smear segment there (pixels: the image motion over the exposure; PHRENEW: set also
    /// without PHXBLUR, NaN where unknown)
    pub tm: Vec<f32>,
    pub vh: V2,
    /// (PHRETRY) dormant in its retry window (the estimator's `last_fr` extended to `lost_fr` + PHRETRY); found by the
    /// retry so far
    pub rt: bool,
    pub nrt: i32,
    /// (HISTID) a dormant point of a keyrig: its pending identification with a live point (track.rs `id_step`)
    pub idp: IdPend,
}

/// (HISTID) the pending identification of a dormant point of a keyrig (A) with a live point (B): B's identifier (-1:
/// none), the camera, consecutive frames in which the pair passed, the last of them, the offset (aligned - predicted
/// pixel of A, px) at the first of them
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct IdPend {
    pub b: i32,
    pub c: usize,
    pub n: i32,
    pub fr: i32,
    pub off0: V2,
}
impl IdPend {
    pub const NONE: IdPend = IdPend { b: -1, c: 0, n: 0, fr: -1, off0: V2::new(0.0, 0.0) };
}
impl Default for IdPend {
    fn default() -> Self {
        IdPend::NONE
    }
}
impl Default for PPt {
    fn default() -> Self {
        PPt {
            u: V2::zeros(),
            rh: M3::identity(),
            ph: V3::zeros(),
            ray: [V3::zeros(); 3],
            t: Vec::new(),
            born: 0,
            seen: 0,
            tf: -1,
            nr: 0,
            stereo: false,
            cls: 2,
            hc: 0,
            dorm: false,
            lost_fr: -1,
            hd: 0.0,
            slot: -1,
            dh: 0.0,
            tm: Vec::new(),
            vh: V2::zeros(),
            rt: false,
            nrt: 0,
            idp: IdPend::NONE,
        }
    }
}
impl PPt {
    /// the frame the template was taken in (the frame of creation unless PHRENEW renewed it)
    #[inline]
    pub fn tpl_fr(&self) -> i32 {
        if self.tf >= 0 {
            self.tf
        } else {
            self.born
        }
    }
}

/// images of the next frame, decoded in the background while the current frame is being solved
#[derive(Default)]
pub(crate) struct PhPre {
    pub pyr: [Vec<Img>; 2],
    pub ok: [bool; 2],
    pub have_best: bool,
    pub best: Vec<cand::Cand>,
    pub best1: Vec<cand::Cand>,
    /// GPU path: the decoded samples (w, h, sample format, samples), not converted (img::decode_png_raw)
    #[cfg_attr(not(feature = "cuda"), allow(dead_code))]
    pub raw: [Option<(usize, usize, usize, Vec<u8>)>; 2],
    /// (auxiliary cameras, by camera index) the pyramids of the next frame's images, their per-cell candidates, the
    /// decoding times (s)
    pub pyra: Vec<Vec<Img>>,
    pub oka: [bool; crate::MAXCAM],
    pub besta: Vec<Vec<cand::Cand>>,
    pub ta: [f64; crate::MAXCAM],
}

/// counters that the parallel loops of the C++ increment atomically: kept per item here and summed afterwards
#[derive(Clone, Copy, Debug, Default)]
pub(crate) struct Cnt {
    /// lost: projection/warp, off image, zncc, moved too far, no information (, gated or gone)
    pub why: [i64; 6],
    /// stereo search at creation: ok, weak match, ambiguous, alignment failed, no information
    pub si: [i64; 5],
    pub traced: i64,
}

#[derive(Default)]
pub struct Photo {
    /// (HIST) points of keyrigs: aligned, accepted by the consensus, frames with a consensus; sum of the median
    /// offsets from the prediction (px)
    pub hk_stat: [i64; 3],
    pub hk_off: f64,
    /// (HISTREHOST) re-hosted kept points: tries (point-frames), aligned, accepted by the consensus of their group,
    /// groups with a consensus
    pub hr_stat: [i64; 4],
    /// (HISTID) identification of dormant points of keyrigs with live points: pairs considered, alignments started at
    /// a live point's pixel, accepted by appearance, pairs that reached the persistence, of those whose live point
    /// went to another point of a keyrig in the same frame, identified (accepted by the consensus), live points
    /// retired, refused by the consensus: too few finds in the frame, off the median; sum of the offsets of the
    /// identified finds from the prediction (px). Pairs and alignments are counted per frame.
    pub hi_stat: [i64; 9],
    pub hi_off: f64,
    /// (HISTID) alignments at a live point's pixel refused: by the alignment's tests (projection/warp, off image or
    /// failed, zncc, moved too far, no information), ended farther than HISTIDD from the live point's pixel
    pub hi_fail: [i64; 6],
    /// (HIST) finds of points of keyrigs accepted by the consensus, by frames since the loss (track.rs `id_gap_bin`):
    /// 0 by plain alignment, 1 by identification (HISTID)
    pub hi_gap: [[i64; 6]; 2],
    /// (HISTFINDLOG) one line per point of a keyrig aligned in a frame (track.rs, the consensus)
    pub(crate) hk_log: Option<std::io::BufWriter<std::fs::File>>,
    /// (HISTNMIN2, HISTNBR) finds accepted in frames without a consensus: by the small median, by the neighbours
    pub hk_few: [i64; 2],
    /// (HISTIDLOG) one line per identification
    pub(crate) hi_log: Option<std::io::BufWriter<std::fs::File>>,
    /// PHOTO: 0 off, 1 in addition to the corner tracks of the tracks file, 2 instead of them
    pub mode: i32,
    /// REKNOWN=1: a point kept only to be found again takes no share of the row of an eliminated dense scalar (POL=0,
    /// 3, 4 give every coupled point a share, and the thousands of kept points would take most of it from the points
    /// being observed): for it the scalar is taken as known given the rest of the dense block
    pub known_pol: bool,
    /// ids from here on are photometric points
    pub id0: i32,
    /// observations the frames ended with: corners, photometric, of points found again
    pub obs_out: [i64; 3],
    /// (PHW2) of the photometric ones (and of points found again), those with a direction weight; the weak rho of
    /// those (the smaller eigenvalue of M, which is similar to F): summed, and in the bins of track.rs `w2_bin`
    pub w2e_n: i64,
    pub w2e_sum: f64,
    pub w2e_hist: Vec<i64>,
    pub o: Opts,
    /// (PHRENEW, renew.rs) renewing the templates: switches, the frame's alignments, counts
    pub rn: renew::Renew,
    /// (PHMASK with a list) per camera the masks to come, (time from which it holds, file), and the next one
    pub(crate) mask_tl: [Vec<(f64, String)>; 2],
    pub(crate) mask_i: [usize; 2],
    pub(crate) dir: String,
    /// image file of each frame ("" none)
    pub(crate) file: Vec<String>,
    pub pp: BTreeMap<i32, PPt>,
    /// points found again in the newest frame (kind 2 in the log)
    pub(crate) re_now: BTreeSet<i32>,
    pub(crate) obs_log: Option<std::io::BufWriter<std::fs::File>>,
    /// (OBSLOG) the file, and the length it is cut back to and continued from (main.rs, before `photo_setup`: 0 in
    /// the first segment of a run, the file is made again as before; after a restart that kept a segment, the length
    /// `obs_log_cut` left)
    pub(crate) obs_path: String,
    pub obs_base: u64,
    /// the writer thread of the observation log (started at the first frame with observations): the lines are
    /// formatted there (the projections to pixels and the printing cost about 1 ms per frame)
    pub(crate) obs_thr: Option<ObsLogThread>,
    pub kb: [Kb; 2],
    pub kb_ok: bool,
    pub(crate) pat: Pattern,
    /// pyramids of the newest frame
    pub(crate) cur: [Vec<Img>; 2],
    /// (SEMLIVE, sem.rs) the frame whose image each of `cur` holds (valid while `have`)
    pub(crate) cur_fid: [i32; 2],
    pub(crate) pre: Option<std::thread::JoinHandle<PhPre>>,
    pub(crate) pre_id: i32,
    /// the newest frame has images
    pub(crate) have: bool,
    /// GPU path of the front end (GPU=1, stage photo): device state
    #[cfg(feature = "cuda")]
    pub(crate) gpu: Option<Box<fe_gpu::PhGpu>>,
    // ---- statistics
    /// tracked, lost, new, stereo at creation, stereo later, frames
    pub stat: [i64; 6],
    /// lost: projection/warp, off image, zncc, moved too far, no information, gated or gone
    pub why: [i64; 6],
    /// stereo search at creation: ok, weak match, ambiguous, alignment failed, no information
    pub si: [i64; 5],
    pub traced: i64,
    pub xcam: i64,
    pub skip: [i64; 2],
    pub corn_skip: i64,
    pub sky_n: i64,
    pub realigned: i64,
    pub no_img: i64,
    /// REACQ=2: tried, found, in the other camera
    pub re_stat2: [i64; 3],
    /// (auxiliary cameras, by camera index; entries 0, 1 unused) the model at the size its image is used at, and at
    /// full size (the observation log); the pyramid of the newest frame's image (`havea`); the record of the stream
    /// that goes with each frame; (PNG streams) the image file of each record
    pub kba: Vec<Kb>,
    pub kbf: Vec<Kb>,
    pub(crate) cura: Vec<Vec<Img>>,
    pub(crate) havea: [bool; crate::MAXCAM],
    pub(crate) idxa: Vec<Vec<i32>>,
    pub(crate) srca: Vec<String>,
    pub(crate) filea: Vec<Vec<String>>,
    /// frames with an image; observations of primary points followed into it; points made on it; such points
    /// tracked (sum over the frames); their observations in its image, in the primary cameras; candidates tried
    /// ... of which: not corner-like, not found in the anchor image, refused by the caps on far / mono points
    /// ... and (before the tries): candidates outside the field of view of the anchor camera
    pub stata: [[i64; 11]; crate::MAXCAM],
    /// (BLURP; RGBBLURP) the point gate, by camera: alignments in its image considered (blur predicted) and skipped by
    /// case (followed primary point, point made on it, new candidate: [2 case], [2 case + 1]); not predicted: the point
    /// does not project there [6], no exposure or the interval outside the motion table [7]; the predicted blurs (px)
    pub blp: [[i64; 8]; crate::MAXCAM],
    pub blv: Vec<Vec<f32>>,
    /// (BLURLOG; RGBBLURLOG) the per-frame log, by camera
    pub(crate) bl_log: Vec<Option<std::io::BufWriter<std::fs::File>>>,
    /// decoding and pyramid time of its images (s)
    pub ta: [f64; crate::MAXCAM],
    /// made dormant, candidates, with a peak, frames with consensus, found again, frames, dormant dropped (cap), in
    /// the other camera
    pub re_stat: [i64; 8],
    /// (PHRETRY) lost points entering the retry window, lost points that do not qualify (no rows in the estimator, or
    /// no position), tries (point-frames), alignments accepted (the normal tests), refused by the distance limit, found,
    /// found in the other camera, points found more than once, windows ended without a find; found by frames since the
    /// loss: 1, 2, 3-4, 5-8, more
    pub rt_stat: [i64; 9],
    pub rt_age: [i64; 5],
    /// (SEMMASK, sem.rs) the semantic label maps: points on killed classes are dropped
    pub sem: Option<Box<sem::Sem>>,
}

impl Photo {
    /// (auxiliary camera c) the record of its stream that goes with frame `fidx` (-1: none); a camera without records
    /// (triggered with the frames) has an image whenever the frame has one
    pub(crate) fn aux_rec(&self, c: usize, fidx: usize) -> i32 {
        if self.idxa[c].is_empty() {
            if fidx < self.file.len() && !self.file[fidx].is_empty() {
                fidx as i32
            } else {
                -1
            }
        } else {
            self.idxa[c].get(fidx).copied().unwrap_or(-1)
        }
    }
    /// (auxiliary camera c, PNG stream) the file of its image of frame `fidx` ("" none)
    pub(crate) fn aux_file(&self, c: usize, fidx: usize) -> String {
        let dir = match self.srca[c].strip_prefix("png:") {
            Some(d) => d,
            None => return String::new(),
        };
        if self.idxa[c].is_empty() {
            return self.file.get(fidx).map_or(String::new(), |f| format!("{}/{}", dir, f));
        }
        let i = self.aux_rec(c, fidx);
        if i >= 0 {
            self.filea[c].get(i as usize).cloned().unwrap_or_default()
        } else {
            String::new()
        }
    }
    /// lost, kept by the estimator to be searched for again (REACQ)
    pub fn is_dorm(&self, id: i32) -> bool {
        self.pp.get(&id).map_or(false, |q| q.dorm)
    }
    /// (PHRETRY) lost, in its retry window: the estimator does not let it go (slide.rs `gone_pt`)
    pub fn is_rt(&self, id: i32) -> bool {
        self.o.rt_n > 0 && self.pp.get(&id).map_or(false, |q| q.dorm && q.rt)
    }
    pub(crate) fn add(&mut self, c: &Cnt) {
        for k in 0..6 {
            self.why[k] += c.why[k];
        }
        for k in 0..5 {
            self.si[k] += c.si[k];
        }
        self.traced += c.traced;
    }
    /// the template goes; the estimator may let the point go
    pub(crate) fn drop_pt(&mut self, last_fr: &mut [i32], id: i32) {
        if let Some(q) = self.pp.remove(&id) {
            if (id as usize) < last_fr.len() {
                last_fr[id as usize] = q.seen;
            }
            if self.rn.on {
                self.rn.end(&q);
            }
            self.free_slot(q.slot);
        }
    }
    /// the GPU path of the front end is on (GPU=1, stage photo)
    pub(crate) fn on_gpu(&self) -> bool {
        #[cfg(feature = "cuda")]
        return self.gpu.is_some();
        #[cfg(not(feature = "cuda"))]
        false
    }
    /// (GPU path) the template slot of a point goes back to the device store; nothing otherwise
    pub(crate) fn free_slot(&mut self, _slot: i32) {
        #[cfg(feature = "cuda")]
        if let Some(g) = self.gpu.as_mut() {
            g.fr.slot_free(_slot);
        }
    }
}

/// homogeneous world position (P / w) of a point with parameters f, as `obs_res` has it
pub(crate) fn ph_world(w: &Win, p: &Pt, f: &V3) -> (V3, Real) {
    let xh: Option<&Nav> = if p.hh >= 0 {
        // (HIST) hosted in a historical keyrig
        Some(&w.hist.rigs[p.hh as usize].fr.x)
    } else if w.cfg.host && p.hi >= 0 && (p.hi as usize) < w.fr.len() && w.fr[p.hi as usize].id == p.host {
        Some(&w.fr[p.hi as usize].x)
    } else {
        None
    };
    let ca = match xh {
        Some(x) => x.p + x.r * w.tc[p.hcam],
        None => p.ca,
    };
    let rw = match xh {
        Some(x) if p.moved || w.cfg.body_chart || p.bc => x.r * p.ra,
        _ => p.ra,
    };
    (rw * V3::new(f[0], f[1], 1.0) + f[2] * ca, f[2])
}

/// (PHTEPI) the centre of the point's host camera in the world as `ph_world` takes it: the homogeneous position of
/// the point with its inverse distance changed by d is `ph_world` + d (this centre, 1)
pub(crate) fn ph_anchor(w: &Win, p: &Pt) -> V3 {
    if p.hh >= 0 {
        let x = &w.hist.rigs[p.hh as usize].fr.x;
        x.p + x.r * w.tc[p.hcam]
    } else if w.cfg.host && p.hi >= 0 && (p.hi as usize) < w.fr.len() && w.fr[p.hi as usize].id == p.host {
        let x = &w.fr[p.hi as usize].x;
        x.p + x.r * w.tc[p.hcam]
    } else {
        p.ca
    }
}

/// current parameters of a point: one that is not being observed (no raw observation, three rows) is not a variable
/// of the solves, its value is the one its rows give (as `add_frame` does when it is seen again)
pub(crate) fn ph_value(w: &Win, p: &Pt, dl: &V) -> V3 {
    if let (true, Some((rk, rv))) = (!(w.cfg.lift && p.moved) && p.refs.is_empty(), w.rows3(p, dl)) {
        let lu = FullPivLu3::new(&rk);
        if lu.rcond() > crate::prec!(1e-9, 1e-5) {
            let mut f = p.lin + lu.solve(&rv);
            f[2] = w.cfg.rho_min.max(w.cfg.rho_max.min(f[2]));
            return f;
        }
    }
    p.f
}

fn read_cal(path: &str, aria: bool, radtan: bool, th_max: Real) -> Option<[Kb; 2]> {
    let txt = std::fs::read_to_string(path).ok()?;
    let mut it = txt.split_ascii_whitespace().map(|t| t.parse::<f64>().ok());
    let mut next = || -> Option<Real> { it.next()?.map(|x| x as Real) };
    let mut kb = [Kb::default(); 2];
    for k in kb.iter_mut() {
        k.fx = next()?;
        k.fy = next()?;
        k.cx = next()?;
        k.cy = next()?;
        if aria {
            // Project Aria fisheye model: fx fy cx cy k0..k5 p0 p1 s0..s3 per camera
            k.aria = true;
            for i in 0..6 {
                k.ak[i] = next()?;
            }
            for i in 0..2 {
                k.ap[i] = next()?;
            }
            for i in 0..4 {
                k.as_[i] = next()?;
            }
            k.k = [0.0; 4];
            k.th_max = th_max;
        } else {
            for i in 0..4 {
                k.k[i] = next()?;
            }
            if radtan {
                // pinhole with radial-tangential distortion: fx fy cx cy k1 k2 p1 p2 k3 per camera
                k.radtan = true;
                k.ak[0] = next()?;
                k.th_max = k.radtan_limit(th_max);
            }
        }
    }
    Some(kb)
}

/// HOOK (main, once). False: the run stops (exit code 1).
pub fn photo_setup(e: &mut Brk, stamp: &[f64]) -> bool {
    let ph = &mut e.ph;
    ph.id0 = e.last_fr.len() as i32;
    // (PHID0=<id>, replays of a stored observation log: there `last_fr` covers every id of the log, so without this
    // every row counts as a corner track for the rules that tell the kinds apart by the id: the row-time model's
    // smear length, the label-map rules, the photometric gates. Give the first photometric id of the log.)
    if let Some(v) = env_str("PHID0") {
        ph.id0 = crate::fmt::atof(&v) as i32;
    }
    ph.mode = env("PHOTO", 0.0) as i32;
    ph.pre_id = -1;
    if let Some(p) = env_str("OBSLOG") {
        // (the lines carry the square root of the alignment's Hessian: the table of the alignments is kept)
        if p != "/dev/null" {
            OBS_H_ON.store(true, std::sync::atomic::Ordering::Relaxed);
        }
        ph.obs_log = if ph.obs_base == 0 {
            std::fs::File::create(&p).ok().map(std::io::BufWriter::new)
        } else {
            // (a segment after a restart that kept the one before: the log continues from what that restart kept;
            // what a discarded start of this segment wrote is cut off)
            use std::io::Seek;
            std::fs::OpenOptions::new()
                .write(true)
                .open(&p)
                .and_then(|mut f| {
                    f.set_len(ph.obs_base)?;
                    f.seek(std::io::SeekFrom::Start(ph.obs_base))?;
                    Ok(f)
                })
                .ok()
                .map(std::io::BufWriter::new)
        };
        ph.obs_path = p;
    }
    if let Some(p) = env_str("OBSUSE") {
        obs_use_start(&p, ph.obs_base);
    }
    if let Some(p) = env_str("INGLOG") {
        ing_start(&p, ph.obs_base);
    }
    if let Some(p) = env_str("INGLOG6") {
        if ph.obs_base > 0 {
            eprintln!("INGLOG6: a later segment of a restarted run: the records continue the same file (no markers)");
        }
        ing6_start(&p);
    }
    if let Some(p) = env_str("INGLOG8") {
        crate::inglog8::start(&p);
    }
    let o = &mut ph.o;
    o.sky_el = env("SKYEL", -100.0);
    o.sky_rho = env("SKYRHO", 0.02);
    o.sky_age = env("SKYAGE", 3.0) as i32;
    if let Some(p) = env_str("PHCAL") {
        if let Some(kb) = read_cal(&p, env("PHARIA", 0.0) > 0.0, env("PHRADTAN", 0.0) > 0.0, env("PHTHMAX", 1.45)) {
            ph.kb = kb;
            ph.kb_ok = true;
        }
    }
    // (PHBLURW) the direction weight of the motion blur of the grey cameras
    o.blur_w = env("PHBLURW", 0.0).max(0.0);
    if o.blur_w > 0.0 {
        eprintln!("PHBLURW {}: an observation of a grey camera made by a patch alignment is weighted by 1 / sqrt(1 + ({} b)^2) along the smear segment of its pixel (the body's rotation over the exposure, b px), 1 across it; an observation without a smear (no exposure, PHXBLUR off) keeps its weight", g6(o.blur_w), g6(o.blur_w));
    }
    // (PHW2) the direction weights of the alignments
    o.w2 = env("PHW2", 0.0) > 0.0;
    if o.w2 && ph.mode == 0 {
        eprintln!("PHW2=1: the direction weights come from the patch alignments of the photometric front end (PHOTO=1, 2)");
        return false;
    }
    if ph.mode == 0 {
        for n in ["SEMMASK", "SEMLIVE"] {
            if env_str(n).map_or(false, |p| !p.is_empty()) {
                eprintln!("{}: needs the photometric front end (PHOTO=1, 2)", n);
                return false;
            }
        }
        for n in ["SEMSHORT", "SEMLOG", "SEMEVERY", "SEMSAVE"] {
            if env_str(n).map_or(false, |p| !p.is_empty()) {
                eprintln!("{}: needs label maps (SEMMASK or SEMLIVE) and the photometric front end (PHOTO=1, 2)", n);
                return false;
            }
        }
        sem::inactive_note();
        return true;
    }
    let dir = env_str("PHDIR");
    if !ph.kb_ok || dir.is_none() {
        eprintln!("PHOTO: PHCAL (camera calibration) not readable or PHDIR (images) not set");
        return false;
    }
    let threads = rayon::current_num_threads();
    o.n = env("PHN", 600.0) as i32;
    o.lev = env("PHLEV", 2.0) as i32;
    o.cell = env("PHCELL", 10.0) as i32;
    o.relin = env("PHRELIN", 0.0) as i32;
    o.stereo = env("PHSTEREO", 1.0) as i32;
    o.cams = env("PHCAMS", 1.0) as i32;
    o.xfollow = env("PHXFOLLOW", 0.0) > 0.0;
    o.swarp = env("PHSWARP", env("PHARIA", 0.0)) > 0.0;
    o.sig = env("PHSIG", 10.0);
    o.min = env("PHMIN", 0.15);
    o.z = env("PHZ", 0.75);
    o.max_d = env("PHMAXD", 8.0);
    o.floor = env("PHFLOOR", 4.0);
    o.grad = env("PHGRAD", 7.0);
    o.max_r = env("PHMAXR", 230.0);
    if let Some(p) = env_str("PHMASK") {
        for (c, f) in p.split(',').take(2).enumerate() {
            if f.is_empty() {
                continue;
            }
            if f.ends_with(".txt") {
                match mask_list(f) {
                    Ok(l) => ph.mask_tl[c] = l,
                    Err(e) => {
                        eprintln!("PHMASK: {}", e);
                        return false;
                    }
                }
                eprintln!("photo: masks of camera {}: {}, {} while the recording runs", c, f, ph.mask_tl[c].len());
                continue;
            }
            match read_mask(f, o.mask.w) {
                Some((w, d)) => {
                    eprintln!("photo: mask of camera {}: {} ({:.1} % of the image is the vehicle)", c, f, 100.0 * d.iter().filter(|&&v| v == 0).count() as f64 / d.len() as f64);
                    o.mask.d[c] = d;
                    o.mask.w = w;
                }
                None => {
                    eprintln!("PHMASK: {} is not an 8-bit grey PNG (of the width of the other camera's mask)", f);
                    return false;
                }
            }
        }
    }
    ph.pat.set(env("PHR", 2.0) as i32);
    o.gamma = env("PHGAMMA", 1.0) > 0.0;
    o.trace = env("PHTRACE", 5.0) as i32;
    o.sml = env("PHSML", 0.0) as i32;
    o.corn = env("PHCORN", 0.0);
    o.cand_corn = env("PHCANDCORN", 0.0) > 0.0;
    // (PHCANDCORN, cand.rs) the window of the corner response: the template's (PHR)
    cand::set_cand_corn(if o.cand_corn { ph.pat.r.max(1) } else { 0 });
    o.far_frac = env("PHFAR", 1.0);
    o.mono_frac = env("PHMONO", 1.0);
    o.near_d = env("PHNEARD", 0.5);
    o.sz = env("PHSZ", 0.9);
    o.su = env("PHSU", 0.1);
    o.epi = env("PHEPI", 0.0);
    o.tepi = env("PHTEPI", 0.0);
    o.tepi_k = env("PHTEPIK", 3.0);
    o.tepi_age = env("PHTEPIAGE", 10.0) as i32;
    o.tepi_u = env("PHTEPIU", 3.0).max(0.0);
    o.block_thr = env("PHBLOCK", 0.0) as i32;
    o.hor_el = env("HOREL", -100.0);
    o.w = env("PHW", 1.0);
    o.w2_sig = env("PHW2SIG", o.sig);
    o.w2_min = env("PHW2MIN", env("SIGPX", 0.3));
    for k in 0..crate::MAXCAM {
        o.dc[k] = V2::new(env(&format!("PHDCX{}", k), 0.0), env(&format!("PHDCY{}", k), 0.0));
        if o.dc[k] != V2::zeros() {
            eprintln!("photo: constant shift of camera {}'s measured pixels taken out: {} {} full-size px (PHDCX{} PHDCY{}, experimental)", k, g6(o.dc[k].x), g6(o.dc[k].y), k, k);
        }
    }
    if o.w2 {
        if crate::gpu::on() {
            // (the GPU front end makes its observations with the scalar weight, and the GPU solve and residual store
            // carry (z, w) per observation: neither knows the matrix)
            eprintln!("PHW2=1: not with GPU=1 (the GPU front end, solve and residual store carry the scalar weight only)");
            return false;
        }
        track::w2_reset();
        if !(o.w2_sig > 0.0 && o.w2_min > 0.0) {
            eprintln!("PHW2=1: PHW2SIG and PHW2MIN must be positive");
            return false;
        }
        eprintln!(
            "PHW2: the observations made by patch alignments weighted by M = A F A^-1 (F: square-root information of the patch relative to its floor, intensity sigma {}, floor {} px; A = dz / dpixel); the observation where a template is cut keeps the scalar weight",
            g6(o.w2_sig),
            g6(o.w2_min)
        );
    }
    let xbv = env("PHXBLUR", 0.0);
    o.xblur = xbv > 0.0;
    // (PHXBLUR=2, open) 2 is the smallest common blur; (PHXBLUR=3, open) 3 the linear common blur; any other positive
    // value is mode 1, as before modes 2 and 3 existed
    o.xb_mode = if !o.xblur { 0 } else if xbv == 2.0 { 2 } else if xbv == 3.0 { 3 } else { 1 };
    o.xb_k = env("PHXBK", 1.0);
    if !(o.xb_k > 0.0 && o.xb_k <= 1.0) {
        eprintln!("PHXBK={}: must be in (0, 1]", o.xb_k);
        return false;
    }
    o.xb_min = env("PHXBMIN", 0.75);
    o.xb_m = env("PHXBM", 5.0) as i32;
    o.xb_n = (env("PHXBN", 9.0) as usize).max(1);
    o.xb_conv = env("PHXBCONV", 0.0) as u8;
    if o.xb_conv > 2 {
        eprintln!("PHXBCONV={}: 0, 1 (a cross-blurred alignment at the limit on its steps is not taken) or 2 (damped iteration)", o.xb_conv);
        return false;
    }
    if o.xblur {
        let what = if o.xb_mode == 2 {
            "mode 2: the template and the image smeared only with the extras of the smallest common blur".to_string()
        } else if o.xb_mode == 3 {
            format!("mode 3: the template and the image smeared only with the extras of the linear common blur, scaled by PHXBK {}", g6(o.xb_k))
        } else {
            "mode 1: the template smeared with the target's segment, the image with the host's".to_string()
        };
        eprintln!("PHXBLUR: cross-blurred alignment at level 0 ({}) when the two smear segments differ by more than {} px (patch margin {} px, at most {} samples per segment)", what, o.xb_min, o.xb_m, o.xb_n);
    }
    o.prefetch = env("PHPRE", if threads > 1 { 1.0 } else { 0.0 }) > 0.0;
    o.reacq = env("REACQ", 0.0) as i32;
    if e.w.hist.o.on && o.reacq == 0 {
        // (HIST) the templates of lost points are kept; the points of keyrigs are looked for by plain alignment
        o.reacq = 2;
    }
    // (rig.rs) the auxiliary cameras of the front end (CAM<k>_FE=aux; the RGB camera with RGB=1): options
    // CAM<k>_USE N LEV DEC HOST TRY THMAX MAXR W ANCHOR PARTNER (RGB=1: RGBUSE ..)
    ph.kba = vec![Kb::default(); crate::MAXCAM];
    ph.kbf = vec![Kb::default(); crate::MAXCAM];
    ph.cura = vec![Vec::new(); crate::MAXCAM];
    ph.idxa = vec![Vec::new(); crate::MAXCAM];
    ph.srca = vec![String::new(); crate::MAXCAM];
    ph.filea = vec![Vec::new(); crate::MAXCAM];
    ph.blv = vec![Vec::new(); crate::MAXCAM];
    ph.bl_log = (0..crate::MAXCAM).map(|_| None).collect();
    for k in 2..e.w.tm.n {
        let r = &e.w.tm.c[k];
        if r.fe != crate::rig::FeRole::Aux {
            continue;
        }
        let kf0 = match r.kb {
            Some(kb) => kb,
            None => {
                eprintln!("photo: camera {}: no pixel model (CAM{}_CAL: a K or B line)", k, k);
                return false;
            }
        };
        let leg = r.name == "RGB";
        let ge = |key: &str, lk: &str, d: Real| crate::rig::cam_num(k, key, if leg { env(lk, d) } else { d });
        let a = &mut o.aux[k];
        a.use_ = ge("USE", "RGBUSE", 3.0) as i32;
        a.n = ge("N", "RGBN", o.n as Real) as i32;
        a.lev = (ge("LEV", "RGBLEV", 1.0) as i32).clamp(0, 3);
        a.fast = ge("DEC", "RGBDEC", 1.0) > 0.0;
        a.host = ge("HOST", "RGBHOST", 0.0) as i32;
        a.try_ = ge("TRY", "RGBTRY", 0.0) as i32;
        a.anchor = crate::rig::cam_num(k, "ANCHOR", 0.0) as usize;
        a.partner = crate::rig::cam_num(k, "PARTNER", 1.0) as i32;
        if a.anchor > 1 || a.partner > 1 || a.partner == a.anchor as i32 {
            eprintln!("photo: camera {}: CAM{}_ANCHOR / CAM{}_PARTNER are primary cameras (0, 1), different", k, k, k);
            return false;
        }
        // (BLURP; RGBBLURP: timing.rs checked it and widened the motion tables) the point gate; (BLURLOG) its log
        a.blurp = r.blurp as Real;
        a.blurte = r.blurte as Real;
        if a.blurp > 0.0 && a.blurte > 0.0 {
            eprintln!("photo: {}: BLURTE {} ms: the point gate lets every point pass in an image with an exposure at or under that", r.name, g6(1e3 * a.blurte));
        }
        if a.blurp > 0.0 {
            eprintln!(
                "photo: {}: {} {} px: a point is not aligned in its image when the motion of its projection over the exposure of its row (the body at the row time -/+ half the exposure, the point's current distance; a new candidate: at infinity, again with the distance of the partner camera's search) is longer",
                r.name,
                if leg { "RGBBLURP".to_string() } else { format!("CAM{}_BLURP", k) },
                g6(a.blurp)
            );
        }
        if let Some(p) = r.blurlog.as_ref() {
            // (a later segment of a restarted run continues the file)
            let f = if ph.obs_base == 0 { std::fs::File::create(p) } else { std::fs::OpenOptions::new().append(true).open(p) };
            match f {
                Ok(f) => {
                    let mut l = std::io::BufWriter::new(f);
                    if ph.obs_base == 0 {
                        let _ = writeln!(
                            l,
                            "# frame, frame stamp (s), image stamp (s), exposure (ms), predicted rotational smear (px of the image as used, mrad; largest of top/centre/bottom rows), dropped by the frame gate (0/1), point gate: alignments considered, skipped, predicted blur p10 p50 p90 (px; NaN: none)"
                        );
                    }
                    ph.bl_log[k] = Some(l);
                }
                Err(er) => {
                    eprintln!("photo: {}: cannot write the blur log {}: {}", r.name, p, er);
                    return false;
                }
            }
        }
        let s = (2.0 as Real).powi(a.lev);
        let mut kf = kf0;
        if kf.aria {
            // (the model is used up to the angle of the image circle, where the radial polynomial still grows)
            let (mut th, mut ok) = (0.0 as Real, true);
            while ok && th < 1.5 {
                let mut d = 0.0;
                let rad = kf.aria_rad(th + 0.005, Some(&mut d));
                ok = d > 0.05 && kf.fx * rad < r.radius;
                if ok {
                    th += 0.005;
                }
            }
            kf.th_max = ge("THMAX", "RGBTHMAX", th);
        }
        ph.kbf[k] = kf;
        let mut kl = kf;
        kl.fx /= s;
        kl.fy /= s;
        kl.cx = (kf.cx + 0.5) / s - 0.5;
        kl.cy = (kf.cy + 0.5) / s - 0.5;
        ph.kba[k] = kl;
        // (PHDC) the shift in the pixels of the camera's level
        o.dc[k] /= s;
        a.max_r = ge("MAXR", "RGBMAXR", r.radius - 60.0) / s;
        a.w = ge("W", "RGBW", 1.0) * kl.fx / ph.kb[0].fx.max(1e-9);
        ph.idxa[k] = r.idx.clone();
        // the image source: the RGB stream of PHVRS (JPEG), or PNG files: <dir>/<t_ns>.png of the records, or (a
        // camera triggered with the frames) <dir>/<the frame's file name>
        let src = r.stream.clone();
        if let Some(dir) = src.strip_prefix("png:") {
            if let Some(rp) = r.records.as_ref() {
                let txt = std::fs::read_to_string(rp).unwrap_or_default();
                ph.filea[k] = txt.lines().filter(|l| !l.starts_with('#') && !l.is_empty()).map(|l| format!("{}/{}.png", dir, l.split(',').next().unwrap_or("").trim())).collect();
            }
        } else if src != "vrs:rgb" {
            eprintln!("photo: camera {}: CAM{}_STREAM={} (vrs:rgb, png:<dir>)", k, k, src);
            return false;
        }
        ph.srca[k] = src;
        o.auxc[o.naux] = k;
        o.naux += 1;
        let a = o.aux[k];
        if leg {
            eprintln!(
                "photo: RGB camera: use {} (1 SLAM points followed into it, 2 points made on it; hosted by the estimator in {}), image at 1/{} ({} px focal length, circle {} px, field of view to {} deg), {} points wanted, weight {} x PHW, decoding {}",
                a.use_,
                ["the left SLAM camera", "the RGB camera", "the RGB camera, no SLAM observation required"][a.host.clamp(0, 2) as usize],
                g6(s),
                g6(kl.fx),
                g6(a.max_r),
                g6(kf.th_max * 180.0 / crate::consts::PI),
                a.n,
                g6(a.w),
                if a.fast { "luminance at the reduced size" } else { "reference" }
            );
        } else {
            eprintln!(
                "photo: camera {} ({}): auxiliary, use {} (1 primary points followed into it, 2 points made on it; anchor camera {}, partner {}, host {}), image {} at 1/{} ({} px focal length, circle {} px), {} points wanted, weight {} x PHW",
                k,
                r.name,
                a.use_,
                a.anchor,
                a.partner,
                a.host,
                ph.srca[k],
                g6(s),
                g6(kl.fx),
                g6(a.max_r),
                a.n,
                g6(a.w)
            );
        }
        // (timing.rs DIAG; RGBDIAG) the scale of its residual statistics, the plain weight of its observations
        e.w.tm.c[k].blur_px = env("SIGPX", 1.0) * kl.fx / ph.kb[0].fx.max(1e-9);
        e.w.tm.c[k].w_plain = o.w * a.w;
    }
    o.gap_max = env("GAPMAX", 30.0) as i32;
    o.re_min_age = env("REAGE", 20.0) as i32;
    o.re_min_age2 = env("REAGE2", 3.0) as i32;
    o.re_n = env("REN", 150.0) as i32;
    o.re_r = env("RER", 24.0);
    o.re_ang = env("REANG", 35.0);
    o.re_w = env("REW", 1.0);
    o.rt_n = env("PHRETRY", 0.0) as i32;
    o.rt_d = env("PHRETRYD", 2.5);
    o.rt_w = env("PHRETRYW", o.w);
    if o.rt_n < 0 {
        eprintln!("PHRETRY: the number of frames must be 0 (off) or positive");
        return false;
    }
    if o.rt_n > 0 {
        eprintln!(
            "PHRETRY: a lost point with rows in the estimator is tried again by plain alignment from its prediction (host camera, then the other one; normal limits, within {} px of the prediction, no consensus test) in each of the next {} frames, weight {}; kept by the estimator through the window",
            g6(o.rt_d),
            o.rt_n,
            g6(o.rt_w)
        );
    }
    o.re_max = env("REMAX", 3000.0) as i32;
    o.re_min_votes = env("REVOTES", 6.0) as i32;
    ph.known_pol = env("REKNOWN", 0.0) > 0.0;
    ph.dir = dir.unwrap();
    // PHVRS: the images from the Aria recording (img::source_init)
    match img::source_init() {
        Ok(Some(p)) => eprintln!("photo: images from {}", p),
        Ok(None) => {}
        Err(e) => {
            eprintln!("photo: {}", e);
            return false;
        }
    }
    #[cfg(feature = "cuda")]
    if crate::gpu::stage("photo") {
        match fe_gpu::PhGpu::new(ph) {
            Ok(g) => ph.gpu = Some(Box::new(g)),
            Err(e) => {
                eprintln!("photo: {}", e);
                return false;
            }
        }
        eprintln!("photo: front end on the GPU (sums of the linearizations as {})", if crate::mat::simd() { "lin_sums_avx2" } else { "the scalar form" });
    }
    // (PHCANDCORN, cand.rs) the GPU path computes the cells on the device with the strongest gradient
    if ph.o.cand_corn {
        if ph.on_gpu() {
            eprintln!("PHCANDCORN: not with the front end on the GPU (its cell candidates are computed on the device with the strongest gradient)");
            return false;
        }
        eprintln!("PHCANDCORN: the candidate of a cell is its pixel of largest corner response (smaller eigenvalue of the structure tensor over {} x {} pixels) above the gradient threshold", 2 * ph.pat.r + 1, 2 * ph.pat.r + 1);
    }
    // (PHALIGNIT, PHALIGNTOL, align.rs `stop`) the stop rule of the alignments of the CPU front end
    if align::stop() != (12, 0.01) {
        if ph.on_gpu() {
            eprintln!("PHALIGNIT / PHALIGNTOL: not with the front end on the GPU (its alignments run on the device)");
            return false;
        }
        eprintln!("PHALIGNIT / PHALIGNTOL: an alignment takes at most {} steps and ends at the first step under {} px (12 and 0.01 without the switches)", align::stop().0, align::stop().1);
    }
    // (PHALIGNDAMP, align.rs `align_damped`) the damped iteration for the alignments of the CPU front end
    if align::damp() {
        if ph.on_gpu() || align::sat_thr().is_some() {
            eprintln!("PHALIGNDAMP: not with the front end on the GPU nor with PHSATMASK");
            return false;
        }
        eprintln!("PHALIGNDAMP: a step of an alignment is taken only when the rms residual gets lower (else halved, to the stop tolerance)");
    }
    // (PHSATMASK, align.rs `sat_thr`) saturated samples left out of every alignment of the CPU front end
    if let Some(thr) = align::sat_thr() {
        if ph.on_gpu() {
            eprintln!("PHSATMASK: not with the front end on the GPU (its alignments are summed on the device)");
            return false;
        }
        if !ph.o.gamma {
            eprintln!("PHSATMASK: needs the square-root images (PHGAMMA=1)");
            return false;
        }
        if img::hp_sigma() > 0.0 {
            eprintln!("PHSATMASK: not with PHHP (the high-passed images are not intensities)");
            return false;
        }
        eprintln!(
            "PHSATMASK={}: a pattern sample is left out of the alignment cost when the template or the image value is at least {} (square-root units), at every level and in every camera; fewer than half kept: no alignment",
            g6(thr * thr / 257.0),
            g6(thr)
        );
    }
    // (SEMMASK, sem.rs) points on masked semantic classes dropped; the candidates are refused on the CPU path only
    for n in ["SEMMASK", "SEMLIVE"] {
        if env_str(n).map_or(false, |p| !p.is_empty()) && ph.on_gpu() {
            eprintln!("{}: not with the front end on the GPU (its new-point candidates and images are on the device)", n);
            return false;
        }
    }
    if let Err(m) = sem::setup(ph) {
        eprintln!("{}", m);
        return false;
    }
    // (PHRENEW, renew.rs) renewing the templates; the exposures and gyroscope rates are loaded by pls::setup
    ph.rn = renew::Renew::setup();
    if ph.rn.on {
        if ph.on_gpu() {
            eprintln!("PHRENEW: not with the front end on the GPU (its templates live on the device)");
            return false;
        }
        let r = &ph.rn;
        eprintln!(
            "PHRENEW: templates renewed after the solve: correlation at least {}, at least {} frames old, and smear shorter by {} px (0: off), or older than {} frames (0: off), or a singular value of the warp outside 1/{} .. {} (0: off), without a longer smear; log every {} frames (0: none)",
            g6(r.z), r.min, g6(r.sm), r.age, g6(r.warp), g6(r.warp), r.log
        );
    }
    if e.w.hist.o.on {
        ph.hk_log = env_str("HISTFINDLOG").and_then(|v| std::fs::File::create(v).ok()).map(std::io::BufWriter::new);
    }
    // (HISTID, hist.rs) the identification of points of keyrigs with live points: alignments on the CPU only
    if e.w.hist.o.id {
        if ph.on_gpu() {
            eprintln!("HISTID: not with the front end on the GPU (its alignments of points of keyrigs are not done there)");
            return false;
        }
        ph.hi_log = env_str("HISTIDLOG").and_then(|v| std::fs::File::create(v).ok()).map(std::io::BufWriter::new);
    }
    // the image of each frame: the nearest time stamp of cam0/data.csv, within 2 ms
    let mut files: Vec<(f64, String)> = Vec::new();
    if let Ok(b) = std::fs::read(format!("{}/cam0/data.csv", ph.dir)) {
        let csv = String::from_utf8_lossy(&b);
        for line in csv.split('\n') {
            if line.is_empty() || line.starts_with('#') {
                continue;
            }
            let (ts, name) = match line.find(',') {
                Some(k) => (&line[..k], &line[k + 1..]),
                None => (line, line),
            };
            files.push((atof(ts) * 1e-9, name.trim_end_matches(|c| c == '\r' || c == ' ').to_string()));
        }
    }
    let mut j = 0usize;
    let mut found = 0;
    for &t in stamp {
        while j + 1 < files.len() && (files[j + 1].0 - t).abs() <= (files[j].0 - t).abs() {
            j += 1;
        }
        let ok = !files.is_empty() && (files[j].0 - t).abs() < 2e-3;
        ph.file.push(if ok { files[j].1.clone() } else { String::new() });
        found += ok as i32;
    }
    let o = &ph.o;
    eprintln!(
        "photo: {} of {} frames have an image; mode {}, {} points in each of {} host camera(s), stereo {}, cross-camera following {}, realign {}, found again {}",
        found,
        stamp.len(),
        ph.mode,
        o.n,
        o.cams,
        o.stereo,
        o.xfollow as i32,
        o.relin,
        o.reacq
    );
    found > 0
}

/// (PHTEPIU) Covariance of the error of the predicted pose of the new frame `f` RELATIVE to the newest frame of the
/// window (state x, time T earlier), from the covariance S of that frame's 15 states the last solve left
/// (`Brk::pred_cov`). The error of the frame's place in the world is shared with the points around it and moves
/// nothing in the image; what moves the prediction is the error of the motion over the interval, in the body of the
/// last frame
///     translation   T d(R'v) + T^2 / 2 (d(R'g) - d ba),   d(R'u) = R' du + [R'u]x d theta
///     rotation      -T d bg
/// (the inertial noise over one interval is far below these). A rotation of the whole state about the vertical
/// changes neither R'v nor R'g, so the heading the estimator cannot know does not enter. Returned in the coordinates
/// of `boxplus` on the new frame: [position (world) | rotation (its body)].
pub(crate) fn pred_pose_cov(e: &Brk, f: &Fr) -> Option<nalgebra::SMatrix<Real, 6, 6>> {
    let l = e.w.fr.back()?;
    if e.pred_cov_id != l.id || e.pred_cov.nrows() != 15 || e.pred_cov.ncols() != 15 {
        return None;
    }
    let t = (f.t - l.t) as Real;
    if !(t > 0.0 && t < 1.0) {
        return None;
    }
    let rt = l.x.r.transpose();
    let (vb, gb) = (rt * l.x.v, rt * e.w.g.grav);
    let mut a = nalgebra::SMatrix::<Real, 6, 15>::zeros();
    a.fixed_view_mut::<3, 3>(0, 3).copy_from(&(crate::nav::skew(&vb) * t + crate::nav::skew(&gb) * (0.5 * t * t)));
    a.fixed_view_mut::<3, 3>(0, 6).copy_from(&(rt * t));
    a.fixed_view_mut::<3, 3>(0, 9).copy_from(&(M3::identity() * (-0.5 * t * t)));
    a.fixed_view_mut::<3, 3>(3, 12).copy_from(&(M3::identity() * (-t)));
    let mut g = nalgebra::SMatrix::<Real, 6, 6>::zeros();
    g.fixed_view_mut::<3, 3>(0, 0).copy_from(&l.x.r);
    g.fixed_view_mut::<3, 3>(3, 3).copy_from(&(f.x.r.transpose() * l.x.r));
    let s = M15::from_iterator(e.pred_cov.iter().cloned());
    let ga = g * a;
    let c = ga * s * ga.transpose();
    if c.iter().all(|x| x.is_finite()) {
        Some(c)
    } else {
        None
    }
}

/// HOOK (add_frame, after the prediction of the new frame `f`, which is not in the window yet): the photometric
/// observations of the frame are appended to `obs` (PHOTO=2: replace it).
pub fn photo_track(e: &mut Brk, f: &Fr, obs: &mut Vec<Ob>) {
    // (PHTEPIU) the solves keep the newest frame's covariance from now on; what the last one left gives the
    // uncertainty of this frame's predicted pose
    e.pred_cov_on = e.ph.mode != 0 && e.ph.o.tepi > 0.0 && e.ph.o.tepi_u > 0.0;
    e.w.pred_pc = if e.pred_cov_on { pred_pose_cov(e, f) } else { None };
    let Brk { w, pt, dead, last_fr, ph, .. } = e;
    ph.track(w, pt, dead, last_fr, f, obs);
}

/// HOOK (main, after add_frame: solve and gating of the newest frame are done, before slide)
pub fn photo_after(e: &mut Brk) {
    if e.w.fr.is_empty() {
        return;
    }
    if e.ph.mode != 0 && e.ph.have {
        if e.ph.o.relin > 0 && e.w.fr.len() > 1 && track::realign(e) {
            e.optimize();
        }
        // the host camera of the new points, at the solved pose
        let w = &e.w;
        let h = w.fr.back().unwrap();
        // (PLS) the frame's motion around its stamp at the solved state
        let sh = w.pls_frsh(h);
        for q in e.ph.pp.values_mut() {
            // (the template's view: the frame of creation here; a template renewed in this frame (PHRENEW) is renewed
            // below, at the solved state)
            if q.tpl_fr() == h.id {
                q.rh = h.x.r * w.rc[q.hc];
                q.ph = h.x.p + h.x.r * w.tc[q.hc];
                if q.hc >= 2 {
                    // (an auxiliary camera) at the row time of the host pixel, with the motion table of the solved state
                    if let Some(rv) = w.rs_view(h, q.hc, 0) {
                        let xs = rv.nav(&h.x, q.dh);
                        q.rh = xs.r * w.rc[q.hc];
                        q.ph = xs.p + xs.r * w.tc[q.hc];
                    }
                    continue;
                }
                if let (true, Some(sh)) = (q.dh != 0.0, sh.as_ref()) {
                    // (PLS) at the row time of the host pixel
                    let xs = sh.nav(&h.x, q.dh);
                    q.rh = xs.r * w.rc[q.hc];
                    q.ph = xs.p + xs.r * w.tc[q.hc];
                }
            }
        }
    }
    let o = e.ph.o;
    if o.sky_el > -90.0 && e.w.fr.len() > 2 {
        // sky: far points above the horizon. Clouds move, and as points at infinity they would steer the rotation.
        // (how many frames saw a point is needed only for the candidates: points of the newest frame without rows
        //  and with a small inverse distance; counted for those alone)
        let mut cand: Vec<i32> = Vec::new();
        for ob in &e.w.fr.back().unwrap().obs {
            if let Some(p) = e.pt.get(&ob.id) {
                if p.a.nrows() == 0 && p.f[2].abs() <= o.sky_rho {
                    cand.push(ob.id);
                }
            }
        }
        cand.sort_unstable();
        cand.dedup();
        let mut ncnt = vec![0i32; cand.len()];
        if !cand.is_empty() {
            for g in &e.w.fr {
                for ob in &g.obs {
                    if let Ok(i) = cand.binary_search(&ob.id) {
                        ncnt[i] += 1;
                    }
                }
            }
        }
        let nseen = |id: i32| -> i32 { cand.binary_search(&id).map(|i| ncnt[i]).unwrap_or(0) };
        let mut sky: BTreeSet<i32> = BTreeSet::new();
        let sl = (o.sky_el * crate::consts::PI / 180.0).sin();
        for ob in &e.w.fr.back().unwrap().obs {
            let p = match e.pt.get(&ob.id) {
                Some(p) => p,
                None => continue,
            };
            if sky.contains(&ob.id) {
                continue;
            }
            if !(p.a.nrows() > 0 || nseen(ob.id) >= o.sky_age) || p.f[2].abs() > o.sky_rho {
                continue;
            }
            // its direction from the origin of its chart
            let (pw, _) = ph_world(&e.w, p, &V3::new(p.f[0], p.f[1], 0.0));
            if pw.z > sl * pw.norm() {
                sky.insert(ob.id);
            }
        }
        if !sky.is_empty() {
            for g in e.w.fr.iter_mut() {
                g.obs.retain(|ob| !sky.contains(&ob.id));
            }
            for &id in &sky {
                e.dead.insert(id);
            }
            e.ph.sky_n += sky.len() as i64;
            e.build_refs();
        }
    }
    if e.ph.rn.on && e.ph.mode != 0 && e.ph.have {
        // (PHRENEW) templates taken again from this frame, at the solved state (renew.rs)
        renew::after(e);
    }
    let Brk { w, ph, .. } = e;
    let h = w.fr.back().unwrap();
    if ph.kb_ok && ph.obs_thr.is_none() {
        if let Some(log) = ph.obs_log.take() {
            // (the full-size models of the cameras 2 ..: the front end's, else (front end off: a replay) the calibration file's)
            let kbf: Vec<Kb> = (0..crate::MAXCAM).map(|c| if c < ph.kbf.len() && ph.kbf[c].fx > 0.0 { ph.kbf[c] } else { w.tm.c[c].kb.unwrap_or_default() }).collect();
            ph.obs_thr = Some(ObsLogThread::start(log, ph.obs_base, ph.kb, kbf, w.cam));
        }
    }
    let mut lines: Vec<(i32, usize, V2, u8, [f64; 3])> = Vec::with_capacity(h.obs.len());
    // (OBSLOG) the Hessians of this frame's alignments (the table starts again with the next frame)
    let hon = obs_h_on();
    let hmap = if hon { OBS_H.lock().unwrap().take().unwrap_or_default() } else { Default::default() };
    for ob in &h.obs {
        let kind = if ob.id < ph.id0 {
            0
        } else if ph.re_now.contains(&ob.id) {
            2
        } else {
            1
        };
        ph.obs_out[kind] += 1;
        if let Some(m) = &ob.wm {
            // (PHW2) the weak rho: the smaller eigenvalue of M = A F A^-1 (real: M is similar to the symmetric F)
            let (tr, det) = (m[(0, 0)] + m[(1, 1)], m[(0, 0)] * m[(1, 1)] - m[(0, 1)] * m[(1, 0)]);
            let r = 0.5 * tr - (0.25 * tr * tr - det).max(0.0).sqrt();
            if ph.w2e_hist.is_empty() {
                ph.w2e_hist = vec![0; 1001];
            }
            ph.w2e_n += 1;
            ph.w2e_sum += f64::from(r);
            ph.w2e_hist[track::w2_bin(r)] += 1;
        }
        // one line per observation the frame ends with: frame id camera pixel kind (as OBSLOG of fast.cpp)
        // (the pixel that was measured: with the camera intrinsics as states `ob.z` is shifted)
        let z0 = w.x.z0(h, ob);
        let mut hh = [0.0f64; 3];
        if hon && kind != 0 {
            hh = obs_h_get(&hmap, ob.cam, &z0);
            let c = ob.cam;
            if c >= 2 && c < ph.kbf.len() && c < ph.kba.len() && ph.kbf[c].fx > 0.0 && ph.kba[c].fx > 0.0 {
                // (an auxiliary camera: the alignment ran in its image at the front end's level, the log's pixels
                // are those of the full-size image; s = d(front-end pixel) / d(full-size pixel))
                let s = f64::from(ph.kba[c].fx) / f64::from(ph.kbf[c].fx);
                for v in hh.iter_mut() {
                    *v *= s * s;
                }
            }
            hh = obs_h_root(&hh);
        }
        lines.push((ob.id, ob.cam, z0, kind as u8, hh));
    }
    if let Some(t) = ph.obs_thr.as_ref() {
        t.send(h.id, lines);
    }
}

/// a writer that counts the bytes it passes on
struct Counted<W: Write> {
    w: W,
    n: u64,
}
impl<W: Write> Write for Counted<W> {
    fn write(&mut self, b: &[u8]) -> std::io::Result<usize> {
        let k = self.w.write(b)?;
        self.n += k as u64;
        Ok(k)
    }
    fn flush(&mut self) -> std::io::Result<()> {
        self.w.flush()
    }
}
/// The observation log written by a thread of its own: per frame the observations (id, camera, measured whitened
/// coordinates, kind) are sent; the thread projects them to pixels and prints the lines, in the order received. It
/// returns the file offset at which each frame's lines begin (for `obs_log_cut`).
pub(crate) struct ObsLogThread {
    tx: Option<std::sync::mpsc::Sender<(i32, Vec<(i32, usize, V2, u8, [f64; 3])>)>>,
    h: Option<std::thread::JoinHandle<Vec<(i32, u64)>>>,
    /// (after `finish`) the frames and the offsets their lines begin at
    marks: Vec<(i32, u64)>,
}
impl ObsLogThread {
    fn start(log: std::io::BufWriter<std::fs::File>, base: u64, kb: [Kb; 2], kbf: Vec<Kb>, cam: crate::cam::Camera) -> ObsLogThread {
        let (tx, rx) = std::sync::mpsc::channel::<(i32, Vec<(i32, usize, V2, u8, [f64; 3])>)>();
        let h = std::thread::spawn(move || {
            let mut log = Counted { w: log, n: base };
            let mut marks: Vec<(i32, u64)> = Vec::new();
            // OBSLOGFULL=1: the pixels with all their digits (Rust's shortest representation that reads back as the
            // same f64) instead of 4 decimals; the rest of the line as always
            let full = env_str("OBSLOGFULL").is_some_and(|v| v != "0");
            // three more columns: r00 r01 r11, the square root of the alignment's Hessian ("0 0 0": no alignment)
            for (fid, v) in rx {
                marks.push((fid, log.n));
                for (id, c, z, kind, hh) in v {
                    let hs = if hh == [0.0; 3] {
                        " 0 0 0".to_string()
                    } else {
                        format!(" {:.5e} {:.5e} {:.5e}", hh[0], hh[1], hh[2])
                    };
                    // (an auxiliary camera: pixels of its image at full size; the same format for every camera index)
                    let (px, ok) = if c < 2 { kb[c].proj(&cam.unproject(&z)) } else if c < kbf.len() && kbf[c].fx > 0.0 { kbf[c].proj(&cam.unproject(&z)) } else { (V2::zeros(), false) };
                    if ok && full {
                        let _ = writeln!(log, "{} {} {} {} {} {}{}", fid, id, c, f64::from(px.x), f64::from(px.y), kind, hs);
                    } else if ok {
                        let _ = writeln!(log, "{} {} {} {:.4} {:.4} {}{}", fid, id, c, px.x, px.y, kind, hs);
                    }
                }
            }
            let _ = log.flush();
            marks
        });
        ObsLogThread { tx: Some(tx), h: Some(h), marks: Vec::new() }
    }
    fn send(&self, fid: i32, v: Vec<(i32, usize, V2, u8, [f64; 3])>) {
        if let Some(tx) = self.tx.as_ref() {
            let _ = tx.send((fid, v));
        }
    }
    /// all lines written, the file flushed
    fn finish(&mut self) {
        self.tx = None;
        if let Some(h) = self.h.take() {
            if let Ok(m) = h.join() {
                self.marks = m;
            }
        }
    }
}

/// (OBSLOG) Every line of the observation log ends with three numbers after the kind: `r00 r01 r11`, the
/// upper-triangular R with R'R = H, H the symmetric 2x2 Gauss-Newton Hessian of the photometric alignment that
/// measured the observation (`AlignOut::h`, align.rs: at level 0, per unit intensity variance, the gradient-noise
/// floor subtracted from its eigenvalues; the input of `sqrt_info` and `w2_rel`), in the pixel axes (x, y) of the
/// image the line's pixel is in: for the two primary cameras the image of the alignment, for an auxiliary camera
/// its full-size image (R times the front end's reduction of that image, as the pixel). No intensity sigma and no
/// floor on the position sigma are applied: the square-root information of the pixel is R / sigma_i, to be floored
/// by the reader. A Hessian without information in one direction (an edge) gives r11 = 0. "0 0 0": an observation
/// without an alignment (a row of the tracks file, the observation of a new point in the frame of its template, a
/// replayed log's row, the GPU front end): no information on its shape, the reader takes its constant sigma.
/// The Hessians wait in a table from the alignment to the end of the frame, keyed by camera and the measured
/// coordinates (1e-4 of the whitened unit); nothing of the estimator reads it.
static OBS_H_ON: std::sync::atomic::AtomicBool = std::sync::atomic::AtomicBool::new(false);
type ObsHMap = std::collections::HashMap<(usize, i64, i64), [f64; 3]>;
static OBS_H: std::sync::Mutex<Option<ObsHMap>> = std::sync::Mutex::new(None);
/// the table of the alignments' Hessians is kept (an observation log is written)
#[inline]
pub(crate) fn obs_h_on() -> bool {
    OBS_H_ON.load(std::sync::atomic::Ordering::Relaxed)
}
fn obs_h_key(z: &V2) -> (i64, i64) {
    ((f64::from(z.x) * 1e4).round() as i64, (f64::from(z.y) * 1e4).round() as i64)
}
/// (OBSLOG) the Hessian `h` of the alignment that measured `z` in camera c (of two at the same place: the one with
/// the larger trace, whatever the order they come in)
pub(crate) fn obs_h_put(c: usize, z: &V2, h: &align::M2) {
    let (a, b) = obs_h_key(z);
    let v = [f64::from(h[(0, 0)]), f64::from(h[(0, 1)]), f64::from(h[(1, 1)])];
    let mut g = OBS_H.lock().unwrap();
    let e = g.get_or_insert_with(ObsHMap::default).entry((c, a, b)).or_insert(v);
    if v[0] + v[2] > e[0] + e[2] {
        *e = v;
    }
}
/// (h00, h01, h11) of a symmetric positive semi-definite H -> (r00, r01, r11) of the upper-triangular R with
/// R'R = H; a pivot that is not positive is taken as 0 (its row of R is zero); never NaN
pub(crate) fn obs_h_root(h: &[f64; 3]) -> [f64; 3] {
    if !(h[0].is_finite() && h[1].is_finite() && h[2].is_finite()) {
        return [0.0; 3];
    }
    if h[0] > 0.0 {
        let r00 = h[0].sqrt();
        let r01 = h[1] / r00;
        [r00, r01, (h[2] - r01 * r01).max(0.0).sqrt()]
    } else {
        [0.0, 0.0, h[2].max(0.0).sqrt()]
    }
}
fn obs_h_get(m: &ObsHMap, c: usize, z: &V2) -> [f64; 3] {
    let (a, b) = obs_h_key(z);
    for da in [0, -1, 1] {
        for db in [0, -1, 1] {
            if let Some(v) = m.get(&(c, a + da, b + db)) {
                return *v;
            }
        }
    }
    [0.0; 3]
}
/// (OBSUSE=<file>) the use log: what became of each observation of the observation log (OBSLOG), one line
/// `frame id camera code` per observation when its fate is decided: 1 linearized into the block (its rows entered the
/// filter's information), 2 refused at linearization by the gate, 3 refused at linearization (behind the camera),
/// 4 still a raw factor of the window when the run ended (it entered the last solves only). An observation of the
/// log without a line here never entered the block (point never admitted, track struck out or removed by the label
/// maps, immature point on a leaving non-keyframe, ...). Markers mirror the observation log's cuts: `S <base>` at every
/// start (the lines since the last `C` belong to a discarded start when another `S` follows), `C <h>` when a restart
/// keeps the ended segment up to frame h (-1: none of this start's frames; the lines of later frames go). Writing it
/// changes nothing in the estimate. Process-wide (a restart makes a new `Brk`), flushed at the end of the run.
static OBS_USE: std::sync::Mutex<Option<std::io::BufWriter<std::fs::File>>> = std::sync::Mutex::new(None);
static OBS_USE_ON: std::sync::atomic::AtomicBool = std::sync::atomic::AtomicBool::new(false);
/// (OBSUSE with PLACE, place.rs) the tie log `<OBSUSE file>.tie`: one line per point made in a place rig,
/// `frame id file_id rig_frame cam cam2`: the frame whose row made the point; its identifier in the use log (the
/// reader's); the identifier of the same track in the tracks file ("O" and "K" rows); the place frame that hosts it
/// (index of its "F" block); the rig camera whose "K" pixel gives the bearing (the first "K" row of that identifier
/// and camera in the place frame's block); the rig's second camera when its "K" pixel gave the inverse distance, else
/// -1. The use log's lines of that identifier from that frame on, until the next tie line of the identifier, are the
/// point's observations (pixel and sigma: the "O" row of that frame, file identifier and camera in the tracks file).
/// The markers `S` and `C` are those of the use log.
static OBS_TIE: std::sync::Mutex<Option<std::io::BufWriter<std::fs::File>>> = std::sync::Mutex::new(None);
/// a line to the tie log
pub fn obs_tie_write(s: &str) {
    if let Some(w) = OBS_TIE.lock().unwrap().as_mut() {
        let _ = writeln!(w, "{}", s);
    }
}
/// the use log is written
pub fn obs_use_on() -> bool {
    OBS_USE_ON.load(std::sync::atomic::Ordering::Relaxed)
}
fn obs_use_start(path: &str, base: u64) {
    let mut g = OBS_USE.lock().unwrap();
    if g.is_none() {
        match std::fs::File::create(path) {
            Ok(f) => {
                *g = Some(std::io::BufWriter::with_capacity(1 << 20, f));
                OBS_USE_ON.store(true, std::sync::atomic::Ordering::Relaxed);
            }
            Err(err) => eprintln!("OBSUSE: cannot create {}: {}", path, err),
        }
        if g.is_some() && crate::config::env("PLACE", 0.0) > 0.0 {
            let tp = format!("{}.tie", path);
            match std::fs::File::create(&tp) {
                Ok(f) => *OBS_TIE.lock().unwrap() = Some(std::io::BufWriter::new(f)),
                Err(err) => eprintln!("OBSUSE: cannot create {}: {}", tp, err),
            }
        }
    }
    if let Some(w) = g.as_mut() {
        let _ = writeln!(w, "S {}", base);
    }
    drop(g);
    obs_tie_write(&format!("S {}", base));
}
/// lines (frame, point id, camera, code) to the use log
pub fn obs_use_write(v: &[(i32, i32, usize, u8)]) {
    if v.is_empty() || !obs_use_on() {
        return;
    }
    if let Some(w) = OBS_USE.lock().unwrap().as_mut() {
        for &(f, id, c, k) in v {
            let _ = writeln!(w, "{} {} {} {}", f, id, c, k);
        }
    }
}
fn obs_use_mark(s: &str) {
    if let Some(w) = OBS_USE.lock().unwrap().as_mut() {
        let _ = writeln!(w, "{}", s);
    }
    obs_tie_write(s);
}
static ING_LOG: std::sync::Mutex<Option<std::io::BufWriter<std::fs::File>>> = std::sync::Mutex::new(None);
static ING_ON: std::sync::atomic::AtomicBool = std::sync::atomic::AtomicBool::new(false);
/// (INGLOG=<file>) the ingestion log is written: one line per observation judged by `ingest_ob` (slide.rs), linearized
/// (code 1) or gated (code 2), with what the filter froze: frame id camera code newest_frame | r0 (2, the row's residual
/// at its linearization point, whitened: sigma units) | r (2, at the current estimates, what the Huber weight and the gate
/// judge) |r| sw (Huber factor of the row, NaN when gated) | PLS shift c (2, in z units = SIGPX pixels at the image
/// centre) | time of the row against the stamp (ms: PLS d, or the RGB row time) | rho_lin rho sd(rho) host_cam
/// host_frame | the row's Jacobian on the observer's attitude (2 x 3, row-major) | on the host's attitude (2 x 3; 0
/// without host). Markers `S <base>` and `C <h>` as the use log. Writing it changes nothing in the estimate.
pub fn ing_on() -> bool {
    ING_ON.load(std::sync::atomic::Ordering::Relaxed)
}
fn ing_start(path: &str, base: u64) {
    let mut g = ING_LOG.lock().unwrap();
    if g.is_none() {
        match std::fs::File::create(path) {
            Ok(f) => {
                *g = Some(std::io::BufWriter::with_capacity(1 << 22, f));
                ING_ON.store(true, std::sync::atomic::Ordering::Relaxed);
            }
            Err(err) => eprintln!("INGLOG: cannot create {}: {}", path, err),
        }
    }
    if let Some(w) = g.as_mut() {
        let _ = writeln!(w, "S {}", base);
    }
}
/// lines to the ingestion log
pub fn ing_write(v: &[String]) {
    if v.is_empty() || !ing_on() {
        return;
    }
    if let Some(w) = ING_LOG.lock().unwrap().as_mut() {
        for s in v {
            let _ = writeln!(w, "{}", s);
        }
    }
}
static ING6_LOG: std::sync::Mutex<Option<std::io::BufWriter<std::fs::File>>> = std::sync::Mutex::new(None);
static ING6_ON: std::sync::atomic::AtomicBool = std::sync::atomic::AtomicBool::new(false);
/// (INGLOG6=<file>) the binary ingestion log: one record of 712 bytes (little-endian) per row entered by `ingest_ob`
/// (slide.rs; code 1), what the frozen row is: e(dev) = sw (r + J (dev - dev_now)), dev the deviations the row's
/// columns are on (frames: boxminus(x, lin) = (p - p_lin, log(R_lin' R), v - v_lin); point: f - lin; camera rotation:
/// log(Rc0' Rc); camera position: tc - tc0; intrinsics: value - mean; time states: value - reference), J unweighted
/// by sw, at the linearization points (FEJ), and the row entered = sw (J dev - (J dev_now - r + zs)) = sw J dev - d
/// (zs: CALINTAT, the observation's shift to the intrinsics' Gz at the prediction; r - zs is the residual the row is on).
///   i32 x 8   frame id, point id, camera, code (1), newest frame id, host frame id (-1), host camera, nk
///   f64 x 15  observer p (now), observer p (lin), host p (now), host p (lin), point origin (the host camera now)
///   f32 x 140 sw, r (2, at the current estimates), r at the linearization points (2), d (2, entered rhs);
///             point f (3: u v rho), lin (3), chart ra (9, row-major); observer q now (4: w x y z), q lin (4),
///             v now (3), v lin (3); host q now (4), q lin (4); J: point (2x3, on f - lin), observer pose (2x6:
///             position, attitude), observer velocity (2x3, RGB rolling shutter), host pose (2x6), observing camera
///             rotation (2x3), observing camera position (2x3), host camera position (2x3) (all row-major);
///             cal_delta of the observing and of the host camera (3 + 3), tc obs (3), tc0 obs (3), tc host (3),
///             tc0 host (3); intrinsics J (2 x 4, first nk used; as entered: -w Gz) and their deviations (4); time
///             states J (2 x 2: per state its 2 entries) and deviations (2) and present flags (2); body chart flag,
///             lifted flag; zs (2)
/// Writing it changes nothing in the estimate.
pub fn ing6_on() -> bool {
    ING6_ON.load(std::sync::atomic::Ordering::Relaxed)
}
fn ing6_start(path: &str) {
    let mut g = ING6_LOG.lock().unwrap();
    if g.is_none() {
        match std::fs::File::create(path) {
            Ok(f) => {
                *g = Some(std::io::BufWriter::with_capacity(1 << 22, f));
                ING6_ON.store(true, std::sync::atomic::Ordering::Relaxed);
            }
            Err(err) => eprintln!("INGLOG6: cannot create {}: {}", path, err),
        }
    }
}
/// records to the binary ingestion log
pub fn ing6_write(b: &[u8]) {
    if b.is_empty() || !ing6_on() {
        return;
    }
    if b.len() % 712 != 0 {
        eprintln!("INGLOG6: a record of {} bytes, not a multiple of 712", b.len());
    }
    if let Some(w) = ING6_LOG.lock().unwrap().as_mut() {
        let _ = w.write_all(b);
    }
}
fn ing_mark(s: &str) {
    if let Some(w) = ING_LOG.lock().unwrap().as_mut() {
        let _ = writeln!(w, "{}", s);
    }
}
/// (end of the run) the observations still raw in the window (code 4), then the file flushed
fn obs_use_end(e: &Brk) {
    if let Some(w) = ING_LOG.lock().unwrap().as_mut() {
        let _ = w.flush();
    }
    if let Some(w) = ING6_LOG.lock().unwrap().as_mut() {
        let _ = w.flush();
    }
    crate::inglog8::flush();
    if !obs_use_on() {
        return;
    }
    let mut v = Vec::new();
    for f in &e.w.fr {
        for o in &f.obs {
            if o.id >= 0 {
                v.push((f.id, o.id, o.cam, 4u8));
            }
        }
    }
    obs_use_write(&v);
    if let Some(w) = OBS_USE.lock().unwrap().as_mut() {
        let _ = w.flush();
    }
    if let Some(w) = OBS_TIE.lock().unwrap().as_mut() {
        let _ = w.flush();
    }
}

/// HOOK (main, a restart after a divergence or a loss of tracking that keeps the ended segment, OBSLOG): the log is
/// completed and cut back to the end of frame `h`, the segment's last kept frame (None: no pose kept, every line of
/// this start is cut); the lines of the frames after it (up to the declaration) go. Returns the length left, from
/// which the next segment continues the log (`obs_base`); None without OBSLOG.
pub fn obs_log_cut(e: &mut Brk, h: Option<i32>) -> Option<u64> {
    if obs_use_on() {
        obs_use_mark(&format!("C {}", h.unwrap_or(-1)));
    }
    if ing_on() {
        ing_mark(&format!("C {}", h.unwrap_or(-1)));
    }
    let ph = &mut e.ph;
    // (not a regular file, e.g. /dev/null: made again at every start, as before)
    if ph.obs_path.is_empty() || !std::fs::metadata(&ph.obs_path).map_or(false, |m| m.is_file()) {
        return None;
    }
    if let Some(mut log) = ph.obs_log.take() {
        // (the writer thread never started: nothing was written)
        let _ = log.flush();
    }
    let marks = match ph.obs_thr.take() {
        Some(mut t) => {
            t.finish();
            std::mem::take(&mut t.marks)
        }
        None => Vec::new(),
    };
    let len = match marks.iter().find(|m| h.map_or(true, |h| m.0 > h)) {
        Some(&(_, off)) => off,
        None => match std::fs::metadata(&ph.obs_path) {
            Ok(m) => m.len(),
            Err(_) => ph.obs_base,
        },
    };
    match std::fs::OpenOptions::new().write(true).open(&ph.obs_path).and_then(|f| f.set_len(len)) {
        Ok(()) => Some(len),
        Err(err) => {
            eprintln!("OBSLOG: cannot cut {} back to {} bytes: {}", ph.obs_path, len, err);
            Some(len)
        }
    }
}
impl Drop for ObsLogThread {
    fn drop(&mut self) {
        self.finish();
    }
}

/// HOOK (main, at the end of a `real` run)
pub fn photo_done(e: &mut Brk) {
    obs_use_end(e);
    let ph = &mut e.ph;
    if let Some(mut log) = ph.obs_log.take() {
        let _ = log.flush();
    }
    if let Some(mut t) = ph.obs_thr.take() {
        t.finish();
    }
    if let Some(h) = ph.pre.take() {
        let _ = h.join();
    }
    eprintln!("  observations the frames ended with: corners {}, photometric {}, of points found again {}", ph.obs_out[0], ph.obs_out[1], ph.obs_out[2]);
    sem::finish(ph);
    sem::report(ph);
    {
        let (n0, nc) = (align::AL0[0].load(std::sync::atomic::Ordering::Relaxed), align::AL0[1].load(std::sync::atomic::Ordering::Relaxed));
        if n0 > 0 {
            eprintln!("  alignments (CPU, finest level run): {}; ended there by the limit on the steps {} ({:.1} %){}", n0, nc, 100.0 * nc as f64 / n0 as f64, if align::damp() { "; PHALIGNDAMP" } else { "" });
        }
    }
    if ph.mode != 0 && ph.o.tepi > 0.0 {
        let ld = |c: &std::sync::atomic::AtomicU64| c.load(std::sync::atomic::Ordering::Relaxed);
        let (n, on, res, off, lost) = (ld(&track::TEPI[0]), ld(&track::TEPI[1]), ld(&track::TEPI[2]), ld(&track::TEPI[3]), ld(&track::TEPI[4]));
        let pc = |k: u64| g6(100.0 * k as Real / n.max(1) as Real);
        eprintln!(
            "  PHTEPI {} px, {} sd, age {}: host-camera observations of points with uncertain depth {}: the free alignment ended on the segment {} ({} %), off it and found by the search along the segment {} ({} %), off it and not found {} ({} %), not aligned at all {} ({} %); of them with a depth sd {} %, mean length of the segment {} px",
            g6(ph.o.tepi), g6(ph.o.tepi_k), ph.o.tepi_age, n, on, pc(on), res, pc(res), off, pc(off), lost, pc(lost), pc(ld(&track::TEPI[5])), g6(1e-3 * ld(&track::TEPI[6]) as Real / n.max(1) as Real)
        );
        if ph.o.tepi_u > 0.0 {
            let (nu, su, mu, wu) = (ld(&track::TEPIU[0]), ld(&track::TEPIU[1]), ld(&track::TEPIU[2]), ld(&track::TEPIU[3]));
            eprintln!(
                "  PHTEPIU {}: the width of the band follows the uncertainty of the predicted pose for {} of them ({} %): mean {} px, largest {} px, above twice PHTEPI {} %; without a covariance of the last frame, not tested: {} ({} %)",
                g6(ph.o.tepi_u), nu, pc(nu), g6(1e-3 * su as Real / nu.max(1) as Real), g6(1e-3 * mu as Real), g6(100.0 * wu as Real / nu.max(1) as Real), ld(&track::TEPIU[4]), pc(ld(&track::TEPIU[4]))
            );
        }
        let (m, d, d2) = (ld(&track::TEPI[7]), ld(&track::TEPI[8]), ld(&track::TEPI[9]));
        eprintln!(
            "  PHTEPI: the other points (mature, older), free alignment as before: {} observations, distance of the aligned place from the prediction mean {} px, above {} px {} %",
            m, g6(1e-3 * d as Real / m.max(1) as Real), g6(ph.o.tepi), g6(100.0 * d2 as Real / m.max(1) as Real)
        );
    }
    if ph.mode != 0 && ph.o.epi > 0.0 {
        let ld = |c: &std::sync::atomic::AtomicU64| c.load(std::sync::atomic::Ordering::Relaxed);
        let (n, off, lost, d) = (ld(&track::EPI_N), ld(&track::EPI_OFF), ld(&track::EPI_LOST), ld(&track::EPI_D));
        eprintln!(
            "  PHEPI {} px: other-camera observations asked on the epipolar curve of the host pixel {}; taken {}, not aligned {}, ended off the curve {} ({} %); mean distance of the taken ones from the curve {} px",
            g6(ph.o.epi),
            n,
            n - off - lost,
            lost,
            off,
            g6(100.0 * off as Real / n.max(1) as Real),
            g6(1e-3 * d as Real / (n - off - lost).max(1) as Real)
        );
    }
    if ph.mode != 0 && ph.o.xblur {
        let (t, k) = (track::XB_TRY.load(std::sync::atomic::Ordering::Relaxed), track::XB_OK.load(std::sync::atomic::Ordering::Relaxed));
        eprintln!(
            "  PHXBLUR: cross-blurred alignments that ran into the limit on their steps {} ({}); linearizations {}, halvings of a step {}",
            track::XB_NC.load(std::sync::atomic::Ordering::Relaxed),
            match ph.o.xb_conv {
                1 => "PHXBCONV=1: not taken, the plain alignment stays",
                2 => "PHXBCONV=2: damped iteration, taken",
                _ => "taken as they ended",
            },
            track::XB_NL.load(std::sync::atomic::Ordering::Relaxed),
            track::XB_BACK.load(std::sync::atomic::Ordering::Relaxed)
        );
        if ph.o.xb_mode == 2 || ph.o.xb_mode == 3 {
            let sk = track::XB_SKIP.load(std::sync::atomic::Ordering::Relaxed);
            let run = t - sk;
            let ml = |i: usize| if run > 0 { track::XB_LEN[i].load(std::sync::atomic::Ordering::Relaxed) as f64 * 1e-6 / run as f64 } else { 0.0 };
            let md = if ph.o.xb_mode == 3 { format!("mode 3, PHXBK {}", g6(ph.o.xb_k)) } else { "mode 2".to_string() };
            eprintln!(
                "  PHXBLUR ({}): cross-blurred alignments {} (tried {}: the two smears differed by more than PHXBMIN; skipped {}: both extras below 0.05 px); over the {} run, mean extra segment of the template {} px and of the image {} px (target pixels), against the host's segment {} px and the target's {} px (mode 1's)",
                md, k, t, sk, run, g6(ml(0)), g6(ml(1)), g6(ml(2)), g6(ml(3))
            );
        } else {
            eprintln!("  PHXBLUR: cross-blurred alignments {} (tried {}: the two smears differed by more than PHXBMIN)", k, t);
        }
    }
    if ph.mode == 0 {
        return;
    }
    if ph.o.w2 {
        // (PHW2) the direction weights: of the alignments made, and of the observations the frames ended with
        use std::sync::atomic::Ordering::Relaxed;
        let med = |h: &[i64], n: i64| -> f64 {
            // (the bin of the middle one, at its centre; bin 1000 is rho = 1)
            let mut c = 0i64;
            for (b, &k) in h.iter().enumerate() {
                c += k;
                if 2 * c >= n {
                    return if b == 1000 { 1.0 } else { (b as f64 + 0.5) * 1e-3 };
                }
            }
            f64::NAN
        };
        let below = |h: &[i64], b: usize| -> i64 { h[..b].iter().sum() };
        let hm: Vec<i64> = track::W2_HIST.iter().map(|x| x.load(Relaxed) as i64).collect();
        let (n, nm, nerr) = (track::W2_N[0].load(Relaxed) as i64, track::W2_N[1].load(Relaxed) as i64, track::W2_N[2].load(Relaxed) as i64);
        let pc = |a: i64, b: i64| g6((100.0 * a as f64 / b.max(1) as f64) as Real);
        eprintln!(
            "  PHW2: alignments weighted {} (lost, dz/dpixel not available: {}), given a matrix {} ({} %); weak-direction rho over all: mean {}, median {}, below 0.5 {} %, below 0.1 {} %",
            n,
            nerr,
            nm,
            pc(nm, n),
            g6((track::W2_SUM.load(Relaxed) as f64 * 1e-9 / n.max(1) as f64) as Real),
            g6(med(&hm, n) as Real),
            pc(below(&hm, 500), n),
            pc(below(&hm, 100), n)
        );
        let he = if ph.w2e_hist.is_empty() { vec![0i64; 1001] } else { ph.w2e_hist.clone() };
        let ne = ph.w2e_n;
        let nph = ph.obs_out[1] + ph.obs_out[2];
        eprintln!(
            "  PHW2: observations the frames ended with given a matrix {} of {} photometric ({} %); their weak-direction rho: mean {}, median {}, below 0.5 {} %, below 0.1 {} % (of those with a matrix)",
            ne,
            nph,
            pc(ne, nph),
            g6((ph.w2e_sum / ne.max(1) as f64) as Real),
            g6(med(&he, ne) as Real),
            pc(below(&he, 500), ne),
            pc(below(&he, 100), ne)
        );
        if e.w.cfg.w2_gate {
            let g = &e.st.w2g;
            eprintln!(
                "  PHW2: newest-frame gate on the residual without the matrix (PHW2GATE): observations with a matrix judged {}, gated {} ({} %), of those passed by the weighted residual {}; passed, gated by the weighted residual {}",
                g[0],
                g[1],
                pc(g[1], g[0]),
                g[2],
                g[3]
            );
        }
    }
    if ph.rn.on {
        // (PHRENEW) the points still held count as ended here
        let mut rn = std::mem::take(&mut ph.rn);
        for q in ph.pp.values() {
            rn.end(q);
        }
        eprintln!(
            "  PHRENEW: templates renewed {} (smear shorter {}, old {}, warped {}); points renewed at least once {}; renewals per point that lived more than 10 frames {} ({} points)",
            rn.n[0] + rn.n[1] + rn.n[2],
            rn.n[0],
            rn.n[1],
            rn.n[2],
            rn.ended[2],
            g6(rn.ended[1] as Real / rn.ended[0].max(1) as Real),
            rn.ended[0]
        );
        ph.rn = rn;
    }
    for &c in &ph.o.auxc[..ph.o.naux] {
        let r = &ph.stata[c];
        let nf = r[0].max(1) as Real;
        let leg = e.w.tm.c[c].name == "RGB";
        eprintln!(
            "  photo {}: frames with an image {}; per such frame: observations of SLAM points followed into it {}, points made on it {} (candidates tried {}), such points tracked {} (their observations in the {} image {}, in the SLAM cameras {}); decoding and pyramid {} ms per image",
            if leg { "RGB".to_string() } else { format!("camera {}", c) },
            r[0],
            g6(r[1] as Real / nf),
            g6(r[2] as Real / nf),
            format!("{}: not corner-like {}, not found in the left SLAM image {}, over the far / mono caps {}; candidates dropped before, outside the left SLAM camera's view {}", g6(r[6] as Real / nf), g6(r[7] as Real / nf), g6(r[8] as Real / nf), g6(r[9] as Real / nf), g6(r[10] as Real / nf)),
            g6(r[3] as Real / nf),
            if leg { "RGB".to_string() } else { format!("camera {}", c) },
            g6(r[4] as Real / nf),
            g6(r[5] as Real / nf),
            g6((1e3 * ph.ta[c] / r[0].max(1) as f64) as Real)
        );
        if let Some(Some(mut l)) = ph.bl_log.get_mut(c).map(|l| l.take()) {
            let _ = l.flush();
        }
        if ph.o.aux[c].blurp > 0.0 {
            // (BLURP; RGBBLURP) the point gate
            let b = &ph.blp[c];
            let (nc, ns) = (b[0] + b[2] + b[4], b[1] + b[3] + b[5]);
            let pc = |a: i64, n: i64| g6((100.0 * a as f64 / n.max(1) as f64) as Real);
            let v = &mut ph.blv[c];
            v.sort_by(|a, b| a.partial_cmp(b).unwrap());
            eprintln!(
                "  photo {}: {} {} px: alignments in its image considered {} (SLAM points followed into it {}, points made on it {}, new candidates {}), skipped by the point gate {} ({} %; followed {} ({} %), made on it {} ({} %), new candidates {} ({} %)); not predicted (aligned as without the gate): the point does not project {}, outside the motion table or no exposure {}; predicted blur p10 {} p50 {} p90 {} px",
                if leg { "RGB".to_string() } else { format!("camera {}", c) },
                if leg { "RGBBLURP".to_string() } else { format!("CAM{}_BLURP", c) },
                g6(ph.o.aux[c].blurp),
                nc,
                b[0],
                b[2],
                b[4],
                ns,
                pc(ns, nc),
                b[1],
                pc(b[1], b[0]),
                b[3],
                pc(b[3], b[2]),
                b[5],
                pc(b[5], b[4]),
                b[6],
                b[7],
                g6(crate::timing::blur_pct(v, 0.1) as Real),
                g6(crate::timing::blur_pct(v, 0.5) as Real),
                g6(crate::timing::blur_pct(v, 0.9) as Real)
            );
        }
    }
    #[cfg(feature = "cuda")]
    ph.gpu_summary();
    let s = &ph.stat;
    let nf = s[5].max(1) as Real;
    eprintln!(
        "  photo: frames {} (without image {}), per frame tracked {} new {} lost {}, stereo at creation {} later {}, followed into the other camera {}, sky {}, realigned {}, found again by search {}, by plain alignment {}",
        s[5],
        ph.no_img,
        g6(s[0] as Real / nf),
        g6(s[2] as Real / nf),
        g6(s[1] as Real / nf),
        g6(s[3] as Real / s[2].max(1) as Real),
        g6(s[4] as Real / s[0].max(1) as Real),
        ph.xcam,
        ph.sky_n,
        ph.realigned,
        ph.re_stat[4],
        ph.re_stat2[1]
    );
    if ph.o.rt_n > 0 {
        let r = &ph.rt_stat;
        let a = &ph.rt_age;
        eprintln!(
            "  photo: PHRETRY={}: lost points entering the retry window {} (lost without rows or position, not qualifying {}), tries {}, alignments accepted {}, refused by the distance limit {}, found {} (after 1 frame {}, 2 {}, 3-4 {}, 5-8 {}, more {}; in the other camera {}), points found more than once {}, windows ended without a find {}",
            ph.o.rt_n, r[0], r[1], r[2], r[3], r[4], r[5], a[0], a[1], a[2], a[3], a[4], r[6], r[7], r[8]
        );
    }
}

#[cfg(test)]
mod obs_h_tests {
    use super::obs_h_root;
    /// the observation log's square root of an alignment's Hessian: R'R = H, an edge gives r11 = 0, never NaN
    #[test]
    fn hessian_root() {
        let back = |r: &[f64; 3]| [r[0] * r[0], r[0] * r[1], r[1] * r[1] + r[2] * r[2]];
        let h = [4.0e4, -1.2e3, 9.0e2];
        let b = back(&obs_h_root(&h));
        for j in 0..3 {
            assert!((b[j] - h[j]).abs() <= 1e-9 * h[0], "{:?} {:?}", b, h);
        }
        // an edge (rank one), and the same with the rounding on the wrong side
        assert_eq!(obs_h_root(&[4.0, 2.0, 1.0]), [2.0, 1.0, 0.0]);
        let r = obs_h_root(&[4.0, 2.0, 1.0 - 1e-12]);
        assert!(r[2] == 0.0 && r.iter().all(|v| v.is_finite()));
        // no information at all, no information along x, not a number
        assert_eq!(obs_h_root(&[0.0, 0.0, 0.0]), [0.0; 3]);
        assert_eq!(obs_h_root(&[0.0, 0.0, 9.0]), [0.0, 0.0, 3.0]);
        assert_eq!(obs_h_root(&[f64::NAN, 0.0, 1.0]), [0.0; 3]);
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    fn write_png(path: &std::path::Path, w: u32, h: u32, d: &[u8]) {
        let mut e = png::Encoder::new(std::io::BufWriter::new(std::fs::File::create(path).unwrap()), w, h);
        e.set_color(png::ColorType::Grayscale);
        e.set_depth(png::BitDepth::Eight);
        e.write_header().unwrap().write_image_data(d).unwrap();
    }

    #[test]
    fn masks_of_a_list_come_at_their_times() {
        let dir = std::env::temp_dir().join(format!("srif_phmask_{}", std::process::id()));
        std::fs::create_dir_all(&dir).unwrap();
        // images of 4 x 3: the first mask hides the left column, the second the top row
        let left: Vec<u8> = (0..12).map(|i| if i % 4 == 0 { 0 } else { 255 }).collect();
        let top: Vec<u8> = (0..12).map(|i| if i < 4 { 0 } else { 255 }).collect();
        write_png(&dir.join("m_000.png"), 4, 3, &left);
        write_png(&dir.join("m_001.png"), 4, 3, &top);
        let list = dir.join("m.txt");
        let name = list.to_str().unwrap();
        std::fs::write(&list, "# time file\n10.5 m_000.png\n12.25 m_001.png\n").unwrap();
        let l = mask_list(name).unwrap();
        assert_eq!((l.len(), l[0].0, l[1].0), (2, 10.5, 12.25));
        let mut ph = Photo::default();
        ph.mask_tl[0] = l;
        ph.mask_at(10.0);
        assert!(!ph.o.mask.on(0, 0.0, 1.0), "no mask before the first");
        ph.mask_at(10.5);
        assert!(ph.o.mask.on(0, 0.0, 1.0) && !ph.o.mask.on(0, 1.0, 0.0));
        assert!(!ph.o.mask.on(1, 0.0, 1.0), "the other camera has none");
        ph.mask_at(11.0);
        assert!(ph.o.mask.on(0, 0.0, 1.0), "it stays until the next one");
        ph.mask_at(13.0);
        assert!(!ph.o.mask.on(0, 0.0, 1.0) && ph.o.mask.on(0, 1.0, 0.0));
        std::fs::write(&list, "12.25 m_001.png\n10.5 m_000.png\n").unwrap();
        assert!(mask_list(name).is_err(), "times out of order");
        std::fs::write(&list, "10.5\n").unwrap();
        assert!(mask_list(name).is_err(), "a time without a file");
        std::fs::remove_dir_all(&dir).unwrap();
    }
}
