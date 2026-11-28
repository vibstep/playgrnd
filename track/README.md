# srif-track

The corner tracker of the estimator as a standalone Rust program: a port of `klt_frontend.py` (Python + OpenCV),
`tools/lamaria_merge.py` and `tools/init_att.py`, for the option paths in use. No OpenCV; crates: `png`, `rayon`.
It writes the same tracks file (header `S E I N [E1 C]`, then per frame `F t n_imu n_obs`, IMU lines, `id [cam] x y`).
(The Python scripts named here are in the estimator directory `experiments/msckf_curvature_cpp/causal/sliding_marg/real`
of the repository this folder comes from; nothing of them is needed.) The run scripts call it through `srif/tracks.sh
[seq ...]`, with the options below.

    srif-track lamaria <raw dir> <prefix> <t0>     # tracks.sh (t0 0.3): both cameras in one pass, merge, init-att
                                                   #   -> <prefix>c0.txt c1.txt 2.txt 2ns.txt, c0.klt.log c1.klt.log
    srif-track klt <mav0> <out.txt> --tumvi --stereo --t0 -4 --zero-bg --maxr 230 --mindist 22 --angular 2.5 --anchor 3
                                                   # the TUM-VI `anc` tracks (tracks.sh)
    srif-track merge <a> <b> <out> [--noshared]    # lamaria_merge.py
    srif-track init-att <raw> <in> <out> [--before 1] [--after 1]      # init_att.py
    srif-track bench <a.png> <b.png>               # time of each primitive on an image pair

`--vrs <file.vrs>` (klt, lamaria; build with `--features vrs`): the images of cam0/cam1 from the Aria recording
instead of the PNG files (`img::load_image`; Meta's VRS library, the same pixels: ../vrs/README.md); the other files
of the folder are still read. `--threads n` (default 4); an existing output file is an error unless `--overwrite` is given. `lamaria` takes the
tracker options after the three arguments (they replace the defaults of the shell script) and `--no-initatt`
(= `INITATT=0`). `--seed n` (diagnostic) starts the RANSAC of the epipolar test elsewhere than OpenCV does: another,
equally valid set of tracks, to see how much a result downstream depends on the particular set.

## What is ported

| module | replaces |
|---|---|
| `img.rs` | `imread` (8-bit grey; 16-bit grey -> high byte), `equalizeHist`, `pyrDown`, the padded pyramid and Scharr derivatives of `buildOpticalFlowPyramid` / `calcOpticalFlowPyrLK`, `remap` (bilinear, constant border) |
| `corners.rs` | `goodFeaturesToTrack` (min-eigenvalue response, block 5, quality, minimum distance, mask), `cornerSubPix`, the mask drawn with `rectangle` / `circle` |
| `lk.rs` | `calcOpticalFlowPyrLK` per point: window 21, 3 levels above the image, (30, 0.01), initial flow, status |
| `epi.rs` | `findFundamentalMat(FM_RANSAC)`: 7-point samples with OpenCV's generator and seed, `solveCubic`, adaptive iteration count |
| `cam.rs` | Aria FisheyeRadTanThinPrism projection / unprojection, `cv2.fisheye.undistortPoints` (Kannala-Brandt) |
| `klt.rs` | the tracker loop: frame-to-frame search both ways, anchor re-matching (`--anchor`), epipolar test (`--angular`, or the RANSAC inlier mask without it), detection, cross-camera matches (`--stereo`: rotated second camera for `--aria`, direct for `--tumvi`), IMU packets, the file |
| `tools.rs` | `lamaria_merge.py`, `init_att.py` |
| `gpu.rs`, `klt_gpu.rs` | (feature `cuda`) the GPU path, see below |

Options of `klt_frontend.py` kept (same names): `--aria --tumvi --stereo --cam --cam2 --t0 --dur --zero-bg --maxr
--mindist --nfeat --step --angular --anchor --fb`. Not ported: the radial-tangential (EuRoC) model, the search of a
static segment (no `--t0`), `--harris --fisheye --snap --snapwin --reacq* --xgain --overlap --ovdist --overlap-base
--gyro --lkwin --lklevels --quality --blocksize --reacq2* --anchor-far --epi2* --xfollow* --probation --mincon
--xzncc* --xdmin`, and colour or palette PNGs.

## How close to OpenCV

Integer operations are the same numbers (decoding, equalization, pyramid, remap as OpenCV 5 computes it, mask,
selected corners on the test images). Lucas-Kanade sums the window in exact integers where OpenCV sums in single
precision: positions agree to about 1e-4 px per search. Header, frame times and IMU lines are byte-identical to
the Python files; the observations are not (the differences grow along a track, and a track lost one frame earlier
changes which corner is detected next).

Checked operation by operation on TUM-VI outdoors1 (120 s) and outdoors4 (60 s), 2026-11-23: every search, epipolar
test and detection of a Rust run done again by OpenCV on the same inputs (scripts `real/out/jobs/td_replay.py`,
`td_epi.py`, `td_detect.py`, on logs of `SRIF_TRACK_DBG`, below, and of `td_klt_dbg.py`, an instrumented copy of
klt_frontend.py):
- Lucas-Kanade (frame to frame, back, anchor, anchor back; 430 000 searches): median difference 0, p99 1e-4 to 1e-3
  px; 0.07-0.2 % differ by more than 0.01 px, as many as OpenCV differs from itself when its inputs move by 1e-5 px
  (one float step): searches that do not converge (window on an edge or a flat patch, anchor patch changed).
- detection: the same integer corners in every image; cornerSubPix differs in about 1 % of the images (one corner),
  again where OpenCV itself jumps by 0.1-3 px if its start moves by 1e-4 px (no convergence in 20 iterations).
- undistortion: the written coordinates equal cv2.fisheye.undistortPoints to the printed digits.
- epipolar RANSAC: a porting difference, fixed: the null space of the 7-point system was a Gauss-Jordan basis; OpenCV
  takes the last rows of its SVD, which completes the row space with two fixed vectors (its RNG seeded 0x12345678).
  The basis orders the up to three solutions of a sample, and between solutions with the same inlier count the
  first is kept, so the port chose another matrix in about one image in 500 (outdoors1: 4 of 2126 images, 7 track
  decisions). `epi.rs` now builds OpenCV's basis; 0 images differ on both sequences.

What remains is not a difference of the port but the tracker's sensitivity: in long tracks a 1e-5 px change flips
an anchor decision (|b - refp| < fb, |q - p1| < anchor) or an epipolar decision (the RANSAC sample sequence
depends on the whole track set), after which the two tracks follow different anchor images. The Python tracker
against itself with each frame-to-frame result moved by up to 1e-5 px (`TD_PERT=1e-5`) gives the same picture as
Python against Rust (outdoors4, 60 s: rms 1.37 px / p99 2.3 px against 0.60 / 1.6; outdoors1, 120 s: 1.29-1.31 /
1.7-2.0 against 1.29 / 2.3; about 69 % of the differences above 0.5 px occur while the two follow different anchor
images, in both comparisons). Downstream (estimator, outdoors1 ATE): Rust tracks 3.94 m mean over 10 runs (3.52-4.41),
the stored Python tracks and two option variants 3.19 m over 4 (2.79-3.64), the Python tracker with 1e-5 px
perturbations 3.67 m over 3 (3.55-3.83): most of the earlier gap was which equally valid track set was drawn.

Diagnostic: `SRIF_TRACK_DBG=<file>` (CPU path) logs every track's searches and decisions in every image (lines `T k
id p p1 s1 p0 s2 refk q a1 b a2 good final okb ok`, `E k epi`, `D k id p`; the searches are repeated for the log,
the tracks do not change).

## Speed

One pass over the recording, both cameras in one process, each image decoded once; the next images are decoded
while the current ones are tracked; the search is threaded over the tracks (rayon) and its two window loops have
an AVX2 version selected at run time (bit-identical to the plain loops). Pyramids with derivatives are built once
per image and shared by all searches (OpenCV rebuilds them in every call). Measured 2026-11-23 on a machine loaded
by other jobs (load 30 on 16 threads), R_01_easy: 18 ms of CPU per image against 75-84 ms for the Python tracker;
16 ms of wall time per image per camera with 4 threads (9 ms at load 17). Memory: about 0.5 GB for an Aria
recording (up to 100 anchor images per camera are kept with their derivatives).

## GPU path (`--features cuda`, `--gpu`)

    CUDA_HOME=/usr/local/cuda-13.5 srif/build.sh build --release -p srif-track --features cuda
    srif-track lamaria <raw> <prefix> 0.3 --gpu [--timing frames.tim]

Built with the feature (crate srif-gpu, kernels in `gpu/cuda/track.cu`, wrappers in `gpu/src/track.rs`), `--gpu`
moves the image work to the device and writes **the same tracks, byte for byte** (every kernel reproduces the
integer and floating-point operations of the CPU code in the same order, without contraction). Without `--gpu`, or
without the feature, the CPU path is unchanged. Per frame:

- host: PNG decoding (in parallel, the next images while the current ones are tracked), one upload per image;
- device: histogram equalization, the padded pyramid with Scharr derivatives (kept on the device as long as the
  CPU path keeps it: previous image, anchor images; device memory from a pool, no allocation during the pass);
- device: all searches of a frame in one launch, one warp per track: frame-to-frame forward and back, and the
  anchor search both ways started at the forward result (computed for every track that has an anchor; the host
  uses them only where the CPU path would have made them); results come back in one copy;
- device: corner response and its candidates (local maxima above the threshold, under the mask drawn on the host);
  host: the selection by distance and cornerSubPix (on the equalized image copied back with the upload);
- device: cross-camera searches in one launch (`--aria`: the remap and its pyramid on the device too);
- host: decisions, epipolar test, undistortion, writing (shared code with the CPU path).

`--timing <file>` writes per-frame times of the stages (both paths; does not change the tracks); the GPU path also
reports the device time of the host-device copies and the device memory. `SRIF_TRACK_EIG_HOST=1` downloads the whole
corner response and selects on the host instead (slower; for comparison). Tests: `srif/build.sh test --release -p
srif-gpu --test track` compares each kernel with the CPU function on LaMAria and TUM-VI images (exact equality).

## Tests

`cargo test -p srif-track -- --nocapture` compares the primitives with values computed by OpenCV. The reference
values and the four test images are written by `tests/gen_ref.py` (run it with the Python that has OpenCV;
about 11 MB in `tests/data` and `tests/ref`, regenerable).
