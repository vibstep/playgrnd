# srif: the bracket estimator in Rust (`srif/core`, package and binary `srif`)

A visual-inertial estimator: a square-root information filter over a sliding window of frames, with the points
eliminated per solve (Schur complement), keyframes and latent directions in a dense block, and a photometric front end
next to the corner tracks. It reads the tracks file of `srif/track` (inertial samples and corner tracks per frame) and,
for the front end, the images (PNG folders, or the Aria `.vrs` recording); it writes one pose line per frame.

Since 2026-11-27 this crate is the consolidation of the estimator and its experiment copies
(`docs/reports/CONSOLIDATION.md`; the copies are in git under the tag `srif-copies-2026-11-27`). Its verification
against the binaries it replaces: `docs/reports/one_crate.md`. Design overview: `srif/docs/DESIGN.md`; building,
running and evaluating: `srif/README.md`. "The estimator directory" below is
`experiments/msckf_curvature_cpp/causal/sliding_marg/real` of the repository this folder comes from (the frozen
binaries `build/srif_u*`, the C++ code `brk.cpp`); it is not part of `srif/`.

## The default

**The default is what `srif/run.sh <tag> <seq>` runs with this binary and no further switch**: run.sh's reference
configuration (sensor noise, 1 keyframe + 30 latents, host-relative points with first-estimate Jacobians, the start
alignment `VIA=10 VIAT=5 VIAFIT=5` with start rule `VIARULE=2`, the photometric front end `PHOTO=1`) plus, on a LaMAria
recording, the Aria profile `srif/profiles/aria.env` (calibration states with their safe start, the parasitic-light
row time where the recording has exposures, the Earth's vertical rate, historical keyrigs). On TUM-VI no profile is
added. Frozen binaries in `build/` of the estimator directory: `srif_u7` is this crate as consolidated (2026-11-27);
`srif_u8` adds the cross-blurred alignment without the row-time model and the rig fallback of `aria_rgb.rig` (step
B2 of `docs/reports/one_crate.md`). With that configuration, and with every switch below off, both compute what `srif_u6`
(the default before the consolidation) computes, bit for bit (trajectory, observation log, log lines). Everything described below as a switch is off unless
it says otherwise.

## Build, test, run

    TARGET=vrs srif/build.sh build --release -p srif -p srif-track -p srif-vrs -p srif-eval --features srif/vrs,srif-track/vrs
                                                  # the default binaries of the run scripts: target/vrs/release/srif,
                                                  # srif-track, srif-vrs, srif-eval (srif/run.sh, tracks.sh, get_lamaria.sh)
    TARGET=vrs srif/build.sh test --release -p srif --features vrs --lib          # unit tests
    TARGET=m32 srif/build.sh build --release -p srif --features f32,vrs           # single precision
    CUDA_HOME=/usr/local/cuda-13.5 TARGET=mcuda srif/build.sh build --release -p srif --features cuda,vrs   # + GPU
    srif/regress.sh [quick|full]                                                  # the regression suite
    srif/run.sh <tag> <seq> [PROFILE=aria_rgb] [BIN=<binary>] [ENV=val ...]       # one recording

`srif/build.sh` runs cargo inside the memory guard (`srif/tools/memguard.sh`). Feature `vrs`:
images from the `.vrs` recording (`PHVRS=<file>`, set by run.sh when the PNG folders are empty or `VRS=1`; Meta's VRS
library, `srif/vrs/README.md`); `f32`: the computation in single precision; `cuda`: the GPU paths (`GPU=1`; kernels and
documentation in `srif/gpu`).

Command line (the run scripts call `real`):

    srif real <tracks.txt> <observation log | -> <out.txt>   # a recording; an observation log replaces the front end
    srif sim <seed> <T> <N> <L> [near|mid|far]                # simulation
    srif spin <seed> <frames> <points>                        # simulation of turns in place (historical keyrigs)
    srif dump <tracks.txt> <observations> <out tracks.txt>
    srif selftest

Threads: `OMP_NUM_THREADS` (the rayon pool). Results do not depend on the number of threads (fixed chunks, fixed
summation order). The run's log (stderr) ends with the counters, the calibration states with their sigmas, and "time
per frame (ms)"; `PROF=1` adds the time of every stage, `FRAMETIMES=<file>` one line per frame.

Profiles (`srif/profiles/`, applied by `srif/run_profile.sh`, which run.sh calls on a LaMAria recording):

| profile | what it adds to run.sh |
|---|---|
| `aria` | (default on LaMAria) calibration states `CAL=r0t0r1t1i0i1gm` with their safe start, the parasitic-light row time (`PLS=1 ...`, only where `cam0/expo.csv` and `cam1/expo.csv` exist), the Earth's vertical rate (`EARTHLAT` from `aria_latitude.txt`), historical keyrigs `HIST=1 HISTGATE=20` |
| `aria_rgb` | `aria` plus the RGB camera in its recommended setting: `RGB=1 RGBUSE=3 RGBTRY=100 RGBTEMAX=10`, `CAL` + `r2t2i2`, time offset `RGBTD=-2.5` ms and readout `RGBRO=5` ms fixed, the stream's 10 Hz, side data from the `.vrs` (`VRS=1`) |
| `tumvi` | nothing |
| `aria_v1` | the profile before 2026-11-26 (with `VIARULE=1` and `build/srif_u5`: the default of that time) |

## Switches

Environment variables, read once at the start (`config.rs` and the setup function of each part). The table holds the
switches of the features of this README; the many tuning switches of the solver and the front end keep the names
and defaults of the C++ estimator (`brk.cpp`, `BRACKET.md`) and are listed in `config.rs` and `photo/mod.rs`
(`Opts`). "Default" is the binary's value when the variable is not set; run.sh and the profiles set some of them (the
default above).

| switch | default | what it does |
|---|---|---|
| **start** | | |
| `VIA=k` | 0 | align the first k + 1 frames (velocity and tilt from the corner tracks and the inertial samples) before the first solve; run.sh: 10 |
| `VIAT=s`, `VIAFIT`, `VIASTEP`, `VIAMAX`, `VIABASE` | 0, 6, 5, 19, 10 | grace time: refused alignments start again from a later first frame within s seconds (run.sh: `VIAT=5 VIAFIT=5`); fit threshold (sigma); frames between attempts; last attempt; frames to the next first frame |
| `VIARULE` | 0 | 1: start at rest only with little parallax and a second sign of standing; 2: also a speed bound `VIAVMAX` (3 m/s) and the plausible candidates kept for the end of the grace time (run.sh: 2) |
| `VIASN=s`, `VIASNV`, `VIASNK` | 0, 4, 2 | safety net: a speed above `VIASNV` m/s within s seconds of the start restarts the run, at most `VIASNK` times |
| `RESTPH=1`, `RESTW`, `RESTA`, `RESTMAX` | 0, 0.25, 0.5, 10 | after a start at rest, the photometric front end makes and follows no point until the inertial samples of a frame show motion: rate above `RESTW` rad/s or accelerometer sd above `RESTA` m/s2, or `RESTMAX` s have passed |
| `START=n`, `PHSTART=s`, `INITIT`, `INITITS`, `INITGATE` | 0 | first frame of the run; front end only after s seconds; fewer iterations and another gate during the first seconds |
| **calibration states** | | |
| `CAL=<tokens>` | (run.sh: `r0t0r1t1`) | states: `r<k> t<k>` camera k's rotation / position, `i<k>` its intrinsics (`CALINT`), `gm` `am` the gyroscope / accelerometer matrices, `td` `ta` time offsets of the samples, `oc<k> ro<k>` camera k's time offset / readout (`tc ro`: camera 2); `PREINT` adds `gs g2 ao gn an` |
| `CALINT`, `CALINP`, `CALGSC`, `CALNO`, ... | all, 1 px, 1e-3, 3.49e-3 | which intrinsics; priors and walks of every block (VI-BA's, `srif-models::priors`) |
| `CALHOLD=s`, `CALHOLDBG`, `CALOPEN=s`, `CALFCPL`, `CALMEAN=<file>`, `CALRESET` | 0 | the safe start: states held at the factory values for at least s seconds and until the gyro bias settles, then opened over s seconds; the two focal lengths coupled; a thermal mean; a reset of the states |
| `STATELOG=<file>`, `CALCOVN`, `CHK=1`, `RESCORR=1` | - | per-frame state log; how often the sigmas are computed (100); derivative checks; residual correlation diagnostic |
| **inertial model** | | |
| `EARTHLAT=<deg>`, `EARTHNORTH`, `EARTHCOR`, ... | - | the Earth's rotation in the gyroscope model (vertical component from the latitude; horizontal with north; Coriolis) |
| `PREINT=1`, `PRESEG=zoh`, `PRETD`, `IMURAW` | 0 | the RC pre-integrator as the inertial factor; zero-order-hold segments; a time shift of the samples; raw samples (needed by `td ta` and `PRESEG`) |
| **cameras and observation time** | | |
| `RIG=<name or file>`, `RIGDIR=<dir>` | none | a rig file (`rigs/aria.rig`, `aria_rgb.rig`, `tumvi.rig`, `sim_c4.rig`, built into the binary; with `RIGDIR` read from `<dir>/<name>.rig`; or a path): `KEY=value` lines put into the environment unless already set. Without it the rig is built from the switches below and computes the same numbers |
| `RIG_NCAM`, `CAM<k>_*` | 2 (3 with `RGB=1`) | per camera k: `CAL STREAM RECORDS LEAD STEP TEMAX SHUTTER READOUT OFFSET TIME TMODEL PLS EXPO WIN STATES ROTSIG TRSIG OFFSIG OFFRW ROSIG RORW CHART FE DIAG` and, for an auxiliary camera of the front end, `USE N LEV W DEC HOST TRY MAXR THMAX ANCHOR PARTNER` (section "The rig") |
| `PLS=1`, `PLSEPS`, `PLST0`, `PLSINT`, `PLSSMEAR`, ... | 0 | the parasitic-light row time of the Aria SLAM cameras: each observation taken at the time its row's ghost image makes it (needs `$PHDIR/cam<k>/expo.csv`) |
| `PLSALL=1` | 0 | the parasitic-light evaluation for every camera, as the RGB copy `core_rgb` did (in git under the tag srif-copies-2026-11-27; only for comparisons with its binaries, `out/jobs/rg_bin`) |
| **RGB camera** | | |
| `RGB=1` | 0 | the Aria RGB camera as camera 2: rolling shutter, its own stamps, observations at the moved pose; images from `PHVRS` |
| `RGBCAL=<file>`, `RGBCSV=<file>` | from `PHVRS` | its calibration (lines K E S T) and the records of its stream; when not given they are made from the `.vrs` (`srif_vrs::rgb`) |
| `RGBTD`, `RGBRO` | T line (0), 5 | time offset and readout (ms; the profile: -2.5, 5) |
| `RGBTEMAX=<ms>` | 0 (no bound) | images exposed longer are not used; when every image is too long (night) the camera stays configured without observations |
| `RGBUSE`, `RGBTRY`, `RGBN`, `RGBLEV`, `RGBW`, `RGBHOST`, `RGBSTEP`, `RGBLEAD`, `RGBMODEL`, `RGBJV`, `RGBCHART` | 3, 0, `PHN`, 1, 1, 0, 1, 5, 2, 1, 1 | front end use (1 follow points into it, 2 make points on it), candidates per frame, points wanted, image level, weight, host, every k-th image, lead (ms), time model, velocity columns, chart |
| `RGBDIAG=1` | 0 | one log line: the RGB residuals of the newest frames by motion blur (no effect on the estimate) |
| **front end** | | |
| `PHOTO` | 0 | 1: photometric points next to the corner tracks (run.sh: 1); 2: instead of them |
| `OBSLOG=<file>` | - | the observation log (every observation of every frame; replayable) |
| `PHXBLUR=1`, `PHXBMIN`, `PHXBM`, `PHXBN` | 0, 0.75 px, 5 px, 9 | cross-blurred alignment at level 0: the template smeared with the target image's motion blur against the image smeared with the host's, when the two differ by more than `PHXBMIN`; margin of the stored patch; samples per blur segment |
| `LPALOG=<file>`, `LPALOGN` | -, 5 | alignment log: 20 f32 per photometric alignment of every n-th frame (no effect on the estimate) |
| `REACQ`, `PHRELIN`, `PHN`, `PHCAMS`, ... | (C++ defaults) | search for lost points, realignment, points wanted, cameras (`photo/mod.rs` `Opts`) |
| **historical keyrigs and matcher rigs** | | |
| `HIST=1`, `HISTN`, `HISTCELL`, `HISTRAD`, `HISTGATE`, ... | 0, 8, 45, 2, 0 | historical keyrigs: an eliminated keyframe keeps its pose as a dense variable and the points it hosted, which can be observed again (the profile: `HIST=1 HISTGATE=20`) |
| `MR=1`, `MRSRC=file:<path>` | 0 | matcher rigs and matcher observations from a match file (needs `HIST=1`) |
| `MRN`, `MRRAD`, `MRGAPMIN`, `MRANG`, `MRHISTN` | 8, 5 m, 8 s, 60 deg, 1 | most matcher rigs; partner rigs: within, older than, viewing direction within, how many per query |
| `MRGATE`, `MRMINH`, `MRRATIO`, `MRMAXP` | 3 px, 50, 0.3, 150 | gates of the matches of a camera pair |
| `MRSIG`, `MRSTEREO`, `MRSTGATE`, `MRRHOSD`, `MRPHPTS`, `MRLOG` | 0.9 px, 1, 2 px, 1, 0, - | noise of a matcher observation; depth of a rig point from the rig's stereo match; prior of its inverse distance otherwise; the rig keeps its photometric points; log |
| **lifted points** | | |
| `LIFT`, `FEJ`, `LROW`, `RELIN`, `GAUGE`, `ONECAM` | 0, 0, ... | lifted points and where their Jacobians are taken; gauge diagnostics; one camera only |
| **computation** | | |
| `GPU=1`, `GPUSTAGES`, `GPURES`, `GPUMIX`, `PHPRE` | 0 | (feature `cuda`) the front end, solve and slide on the device |
| `SIMD=0`, `ROWCHUNKS=0`, `ELIMSEQ=1` | on | the scalar forms of the vector paths; one factorization of a stack of rows; sequential elimination (other rounding) |
| `NKHOLD`, `ELIMMAX`, `INITSTEP`, `GATEMIN` | 10, -, -, - | spread the work of the slide over the frames (run.sh: `NKHOLD=1 ELIMMAX=2 INITSTEP=1`) |

## The estimator

Port of `brk.cpp` (estimator directory) with the same model, command line, switches and output files; the work is
organized differently (results agree with the C++ to rounding). The window holds the newest frames raw; older frames
are eliminated into a dense block that keeps the keyframes, the calibration states, the latent directions (`LAT`) and
the historical keyrigs. A solve linearizes every active point once (`linearize.rs`: `layout` once per solve, `reduce`
per point, then three matrix products for all points); the slide adds the rows of leaving frames to the block
(`slide.rs`, `elim.rs`, `latents.rs`). Vector instructions (AVX2, FMA, found at run time) are used by the matrix
products, long dot products and the four-lane observation model (`obs4.rs`); `SIMD=0` gives the scalar forms.
Everything that runs in parallel is split into fixed chunks and summed in a fixed order.

| module | what |
|---|---|
| `main.rs`, `config.rs`, `brk.rs`, `io.rs` | modes and the frame loop; the switches; the estimator's state; tracks file, observation log, trajectory lines |
| `points.rs`, `cam.rs`, `nav.rs` | observations, frames, points, the observation function; camera models; inertial prediction and transition |
| `linearize.rs`, `obs4.rs`, `optimize.rs` | the solve; four observations at a time; `add_frame` with the gate |
| `slide.rs`, `elim.rs`, `latents.rs`, `kern.rs`, `qr.rs`, `mat.rs` | the slide, elimination of dense scalars, latents, dense kernels and factorizations |
| `cal.rs`, `calx.rs` | camera extrinsics; calibration states beyond them |
| `start.rs` | start alignment, start rules, the start fix at rest |
| `pls.rs`, `rs.rs`, `timing.rs`, `rig.rs` | parasitic-light row time; the motion table around a frame's stamp; the observation time of every camera; the rig |
| `hist.rs`, `histsim.rs`, `mr.rs` | historical keyrigs and their simulation; matcher rigs |
| `pre/` | the RC pre-integrator (vendored, `pre/CHANGES.md`) and its factor |
| `lift.rs`, `gauge.rs` | lifted points; gauge diagnostics |
| `sim.rs`, `rng.rs`, `selftest.rs` | simulation; the C++'s random generator; selftest |
| `photo/` | the front end: `mod.rs` options and hooks, `track.rs` tracking and new points, `align.rs` alignment, `img.rs` images, `cand.rs` candidates, `lplog.rs` alignment log, `fe_gpu.rs` its GPU path |
| `gpu.rs`, `gsolve.rs`, `gslide.rs`, `dstore.rs` | (feature `cuda`) the GPU switch, solve, slide and the rows resident on the device |

## Photometric front end (`photo/`)

Port of `brk_photo.inc` with the image primitives of `photo.hpp`. Points are made on a grid of candidates in the two
SLAM cameras (`PHCAMS=2`), their distance from a stereo search along the epipolar curve (`PHSTEREO`), followed by the
alignment of a 5 x 5 template from the predicted place, with a correlation test; lost points can be looked for again
(`REACQ`, and with `HIST` the points of the keyrigs). Same switches and observation log as the C++. Design:
`docs/reports/frontend.md`.

**Cross-blurred alignment** (`PHXBLUR=1`; `align.rs` `align_xblur`). At night the image of a point is smeared by the
motion during the exposure, differently in the host image (where the template was taken) and in the target image.
With the switch, when the two smear segments differ by more than `PHXBMIN`, the level-0 alignment compares the
template smeared with the target's kernel against the image smeared with the host's kernel, so both sides carry the
same blur. The kernels are the image motion of the frame's rotation over the exposure (`pls.rs` `smear_seg`: the
gyroscope rate at the stamp less the bias, the exposure of the image). They need only the exposures and the
gyroscope: with the parasitic-light model on (`PLS`) they come from its data; with it off, `PHXBLUR=1` loads the
exposures (`$PHDIR/cam<k>/expo.csv` or `CAM<k>_EXPO`) and the gyroscope rates for itself and nothing else of the model
acts. The start line `PHXBLUR: smear data ...` says which; without any exposure of cameras 0 and 1 (TUM-VI as run
today, or a LaMAria folder without `expo.csv`, where the profile drops the `PLS*` keys) the run stops at start with
a message. The end of the log counts the cross-blurred alignments (`PHXBLUR: cross-blurred alignments ...`).
(TUM-VI's exposures are in the dataset's `dso/cam<k>/times.txt`; converted to `t_ns,exposure_s` lines they could be
given as `CAM<k>_EXPO`: not done.) The template's patch with margin and the host's smear are kept when a point is made. Measured:
night +3.4 points of the official score on the two night training recordings, day +1.7 / +0.2
(`docs/reports/low_light_execution.md`); not the default.

**Alignment log** (`LPALOG=<file>`, `LPALOGN=n`; `photo/lplog.rs`): every n-th frame, 20 little-endian f32 per
alignment that ran (frame, point, camera, host camera, frame of creation, outcome, zncc, rms, gradient matrix, pixel,
template contrast, distance from the prediction, the Jacobian of the estimator coordinates by the pixel). A
diagnostic: the estimate does not depend on it.

## Start (`start.rs`)

**Alignment** (`VIA`, `VIAT`, `VIAFIT`): nothing is solved for the first k frames; at frame k the velocity and tilt of
the first frame are fitted to the corner tracks and the inertial samples; a refused alignment is tried again a few
frames later, and with the grace time from a later first frame (no pose is written before the filter starts).
**Start rules** (`VIARULE`): rule 1 starts at rest only with little parallax and a slow fit or a quiet accelerometer;
rule 2 adds a speed bound and keeps the plausible candidates for the end of the grace time. `VIASN` is a safety net
that restarts a run whose speed runs away right after the start. Report: `docs/reports/startup.md`.

**Start fix at rest** (`RESTPH=1`). When the filter starts at rest (no parallax, or a quiet accelerometer at the end
of the grace time), the photometric front end makes and follows no point until a frame's inertial samples show
motion (largest rate less the gyro bias above `RESTW`, or accelerometer sd above `RESTA`), at most `RESTMAX` s. Points
made while the device stands still have no parallax for their distance; on sequence_4_2 (night, 2.5 s of rest after
the start) such points made the run diverge, and with the fix it runs to the end. The corner tracks are used as
before. Log lines `RESTPH: start at rest ...` and `RESTPH: released at ...`. Not the default; the start test with it
off and on is in `docs/reports/one_crate.md`.

## Calibration states (`calx.rs`, `cal.rs`)

Behind the camera extrinsics, the dense block can hold the intrinsics of each camera (as a shift of the observation:
`z(K0 + dK) = z(K0) + Gz dK`, `Gz` taken at the predicted position), the gyroscope and accelerometer matrices, the
time offsets of the samples, and for timed cameras their time offset and readout. Each has VI-BA's prior and random
walk. The safe start (`CALHOLD`, `CALHOLDBG`, `CALOPEN`, `CALFCPL`) holds them at the factory values for the first
seconds and opens them gradually; without it a start can run away when the gyroscope matrix is a state. The run's log
ends with every state, its sigma and its largest correlations; `STATELOG` logs them per frame. Note: the sigmas are
several times too small on real data, because the residuals are correlated from frame to frame (`RESCORR=1`). Reports:
`docs/reports/calibration_thermal.md`; not with lifted points.

## Inertial model

**The Earth's rotation** (`EARTHLAT` and `EARTH*`; `nav.rs`): the world frame is fixed to the Earth; the gyroscope
model subtracts the Earth's rate (vertical component from the latitude; the horizontal one when north is given) and
the Coriolis term can be added. The profile uses the vertical component (`docs/reports/earth_rotation.md`).

**RC pre-integrator** (`PREINT=1`; `pre/`): VI-BA's pre-integration (closed-form steps, Jacobians, all
calibration parameters of the measurement model) as the inertial factor between frames, with the further IMU fields
`gs g2 ao gn an` as optional states. Combinations refused: `ao` with `gm` or `am`. Report: `docs/reports/preintegration.md`.

## Historical keyrigs (`hist.rs`, `HIST=1`)

When the keyframe of the window is eliminated, its pose can stay as a dense variable (a keyrig, at most `HISTN`, one
per cell of viewing direction and place) together with the points it hosted, held in a chart fixed to its body. A
point observed again (by its identifier, or found by the front end's search from the predicted place) becomes an
observation between the new frame, the point and the keyrig: after a turn made in place it ties the frames after the
turn to the keyrig before it. Re-acquired points are exempt from the residual gate for `HISTGATE` frames. The
simulation mode `spin` exercises it. Report: `docs/reports/reacquisition.md`. Not with lifted points or on the GPU.

## Matcher rigs and matcher observations (`mr.rs`, `MR=1`)

The way to give the filter a correspondence it did not track itself ("this pixel of a frame 13 s ago and this pixel now
show the same scene point"). Input: a match file (`MRSRC=file:<path>`; nothing in the code is specific to the matcher
that wrote it): lines `Q <frame>` (query frames), `S <frame> <n>` (stereo matches of a query frame), `P <partner>
<query> <cp> <cq> <n>` (matches between two query frames), pixels of the raw images.

- **Matcher rig**: a query frame is made a keyframe and, when it leaves the window, a historical keyrig marked as a
  matcher rig (one per cell; at most `MRN`; they do not count among the `HISTN` keyrigs). By default it keeps none of
  its frame's photometric points (`MRPHPTS=1`: it does).
- **Point from a pixel**: a matched key point of a partner rig becomes a point hosted in the rig, its depth from the
  rig's stereo match where the file has one within `MRSTGATE` px of the epipolar curve, else with a prior of relative
  sd `MRRHOSD` (`hist.rs` `hist_anchor_px`).
- **Matcher observation**: the matching pixel of the query frame, an ordinary observation of weight `SIGPX / MRSIG`,
  gated before (`MRGATE`, `MRMINH`, `MRRATIO`, `MRMAXP`) and after the solve like any other (no `HISTGATE` exemption).
  Its weight is a scalar, as for every observation.

**Known gaps** (to be revisited; `docs/parked.md` section B2):
- the matches are taken as available at the query frame: zero delivery delay (the ceiling of a matcher thread);
- the rig-side rows of a point made from a rig's pixels have no intrinsics columns and no parasitic-light shift;
- the GPU paths do not know the matcher points;
- matcher observations are written as kind 1 in the observation log.

Last measured (LoMa returns only): night +2.7 (inside the run-to-run spread), day -2.5 / -4.9: not the default
(`docs/reports/low_light_execution.md`).

## The rig and the observation time (`rig.rs`, `timing.rs`)

The cameras are a rig of up to `MAXCAM` = 8, described by configuration: per camera its calibration (Aria
Fisheye624 or Kannala-Brandt), extrinsics, image stream, the records of a stream not triggered with the frames,
shutter (global or rolling, either row direction), readout, time offset, time model, the window of its observation
times, and for each of extrinsics, intrinsics, time offset and readout whether it is a state. A rig file
(`RIG=<name>`: `rigs/<name>.rig`, built into the binary, or `<RIGDIR>/<name>.rig` with `RIGDIR` set; or `RIG=<path>`) is `KEY=value` lines put into the environment unless already set, so any
key can be overridden for one run; `$VAR` is expanded, `${VAR:-default}` with a default when VAR is unset or empty
(`aria_rgb.rig`: `CAM2_CAL=${RGBCAL:-vrs:rgb}`, `CAM2_RECORDS=${RGBCSV:-vrs:rgb}`: the side files when given, else
the `.vrs`). Without a rig file the rig is built from the plain switches
(`PHCAMS`, `PHCAL`, `PLS*`, `RGB*`, `CAL`) and computes the same numbers.

Every observation's time against its frame's stamp is

    tau = (stamp_c - stamp_frame) - offset_c + (row / H - 1/2) readout_c   (+ the parasitic-light term)

evaluated through one motion table per frame (`Win::frame_tab`, `rs.rs`: the inertial samples integrated backwards and
forwards from the stamp over the union of the cameras' windows). Per camera `CAM<k>_TIME`: `stamp` (at the frame's
stamp), `shift` (the measurement shifted by the displacement over tau, no time columns: the parasitic-light model),
`pose` (the residual at the moved pose, with columns on the pose, extrinsics and time states) or `full` (also on the
frame's velocity). A time outside its camera's window is refused when it joins and makes the residual unusable when a
state moves it there (line `TIMING:` at the end, which also counts evaluations beyond the inertial samples at the
ends of a recording).

Per camera k (`CAM<k>_`): `NAME`; `CAL` (`phcal:<line>` of `PHCAL`, a file with lines `K` or `B`, `E`, `S`, `T`, or
`vrs:rgb`: the RGB camera's text made from `PHVRS`); `STREAM` (`slam`, `vrs:rgb`, `png:<dir>`); `RECORDS` (`t_ns,
exposure_s,gain` lines, or `vrs:rgb`), `LEAD` (ms), `STEP` (every k-th record), `TEMAX` (ms: records exposed longer
are not used); `SHUTTER`; `READOUT`, `OFFSET` (ms); `TIME`; `TMODEL`; `PLS`, `EXPO`; `WIN` (min,max ms or `auto`);
`STATES` (letters r t i o u) with `ROTSIG TRSIG OFFSIG OFFRW ROSIG RORW`; `CHART`; `FE` (`slam`: cameras 0 and 1,
`aux`: a camera that follows points of the pair and makes its own, with `USE N LEV W DEC HOST TRY MAXR THMAX ANCHOR
PARTNER`, `none`); `DIAG` (its residuals by motion blur). The simulation: `SIMNCAM` cameras, `SIMCAM<k>_DT TD RO
ROLL`. Report: `docs/reports/general_rig.md`.

Not general yet: more than two primary cameras (stereo, cross-follow and re-acquisition are written for the pair);
cameras 0 and 1 from calibration files of their own; the GPU paths with more than three cameras, a moved-pose camera
or an auxiliary camera (refused); lifted points with a moved-pose camera (refused); a time state in the `shift` form;
per-camera blur weights.

## The RGB camera (`RGB=1`)

The Aria RGB camera (1408 x 1408 JPEG at 10 Hz, rolling shutter, its own stamps) as camera 2 of the rig: an
auxiliary camera of the front end (`RGBUSE` 1: points of the SLAM cameras followed into it; 2: points made on it and
observed in both SLAM cameras) and a `full` camera of the estimator (each observation at the frame's state moved to
its row time). What row y shows is taken at `t = stamp - RGBTD + (y / H - 1/2) RGBRO`; the stamp marks the first row,
the centre row is 2.5 ms after it (the images' own measurement, on both pairs of glasses), so `RGBTD=-2.5`; the factory
calibration in the `.vrs` says 0. Its extrinsics and focal length must be states (`CAL` + `r2t2i2`; without them RGB
hurts).

Side data: the calibration (`RGBCAL`) and the stream's records (`RGBCSV`) are read from files when given, else made
from the recording `PHVRS` by `srif_vrs::rgb` (the factory calibration JSON rescaled to the recorded image, and the
records of camera-rgb: byte for byte the files of the Python scripts `rg_cal.py`, `rg_meta.py`); `srif-vrs rgb-side
<file.vrs> <prefix>` writes them. Images exposed longer than `RGBTEMAX` ms are not used: at night every image is
(the camera then stays configured without observations, its states keep their priors), by day 0-6 %.

Recommended setting (profile `aria_rgb`; `docs/reports/rgb_camera.md` section 9): better on set 1 than without RGB, five
study recordings 88.6 against 84.9, about +80 % time per frame. Not the default. Not on the GPU, not with lifted points.

## Single precision, GPU, `.vrs`

`--features f32` makes `Real` f32 (also in the GPU kernels); time stamps, file parsing and formatting, the random
generator, the camera models of `srif-models`, the total cost of a solve, the dense step's factorization and the
symmetric eigen-decomposition stay in double; tolerances that assume the precision are written `prec!(double,
single)`. `--features cuda` with `GPU=1`: the front end, solve and slide on the device (`srif/gpu/README.md`); the
front end on the device reproduces the CPU's bits with `PHPRE=0`. `--features vrs`: images from the `.vrs` with Meta's
VRS library, pixel- and trajectory-identical to the PNG folders (`srif/vrs/README.md`).

## Tests

- Unit tests (`cargo test --lib`, above): Jacobians against central differences (observation, timed cameras,
  keyrigs, points made from a rig's pixels, inertial and calibration columns), the vector paths against the scalar
  ones, the cross-blurred alignment, the rig's tokens.
- `srif selftest`.
- The regression suite `srif/regress.sh [quick|full]` (unit tests of every crate in both precisions, 300-frame runs
  of R_01_easy in many configurations against stored references, among them the default itself (run.sh with the Aria
  profile on R_01_easy, run.sh on TUM-VI room1), simulations, thread independence, the GPU against
  the CPU; references `srif/regress/*.ref`).
