# srif: a visual-inertial estimator

`srif` estimates the trajectory of a stereo camera rig with an IMU, frame by frame (causal). It is a fixed-lag
smoother in square-root information form: the newest frames are solved as a small bundle adjustment, older frames
are eliminated into a dense block, and points are never coupled to each other. A photometric front end runs next to
a corner tracker. It runs on TUM-VI, on EuRoC (and other recordings in its layout, e.g. KITTI raw drives), on
LaMAria (Aria glasses) recordings, reading LaMAria's `.vrs` files directly, on the UZH-FPV drone racing dataset,
on flight recordings with the scene 40 to 100 m away (the FGI Masala drone data set), and on recordings of four more
data sets through a converter.
This folder holds everything needed to build it, fetch a recording, run it and evaluate the result.

## Baselines

This is baseline **6.2** (2026-12-25). A plain `srif/run.sh <tag> <seq>` on a LaMAria recording runs it. Over n.5, the
last published baseline, the profile `aria` adds:

- **the RGB camera** of the glasses as a third camera, with a limited use at night: images exposed up to 15 ms, but in
  the long exposures only the points whose predicted motion blur is at most 1.5 px;
- **ties across a revisit**, from the past only: a SIFT tracker written in Rust ([sift/](sift/README.md)) runs inside
  the filter, remembers up to 32 earlier places as rigs of six dense columns each, and ties the present to them when
  their features are seen again, minutes later. It works from the images; no separate tool or file is needed. The
  pixels of these rigs are treated like those of the frames (`PLACEINTR=1 PLACEPLS=1`: estimated intrinsics,
  parasitic-light shift);
- **a fix for a start at rest** (`RESTPH=1`): no photometric points until the device moves;
- **label maps applied late** (`SEMDELAY=3`) where they are given, as from a network that runs beside the filter.

What a recording lacks is left out, and one line of the run says so: without its `.vrs` file a run has no RGB camera
(the ties stay), without label maps (`SRIF_SEM`, below) the label-map rule is inactive and the elevation sky rule takes
its place. TUM-VI runs as before, without a profile. `PROFILE=aria_v3` is the default of n.5.

New beside the filter: scripts for more data sets (EuRoC, KITTI, UZH-FPV, FGI Masala, and a
converter for Monado SLAM, TUM rolling shutter, GrandTour and 4Seasons; section "Data sets") and a
viewer (section "Viewer").

Earlier baselines:

- n.5 (2026-12-09): n.4 with one more restart rule (`BAJUMP=0.12`, a jump of the accelerometer bias: a filter that
  follows the inside of a moving vehicle), one way of smoothing (the calibration jointly with its walk), and a bridge
  that checks itself (barometer `BRGBARO`, short first segment `BRGDROPLEAD`, retries `BRGCHI2`, `BRGRETRY`).
- n.4 (2026-12-08): the n.3 filter unchanged; a backward-smoothed trajectory next to the instantaneous one for every
  run, also across restarts; the segments of a run that restarts joined by `srif bridge`.
- n.3 (2026-12-06): start fixes in the Aria profile (`SEMSTART=20`, `VIASN=10`, the elevation sky rule kept without
  label maps) and the tracking-lost rule `TRKPTS=10`; restarts with spliced segments.
- n.2 (2026-12-05): the consolidated Aria profile: linear cross-blurred alignment, the elevation sky rule off, the
  label-map rule (maps from a file or computed live); the profile before kept as `aria_v2`.
- n.1 (2026-11-28): the first version; its Aria profile (calibration states with their safe start, parasitic-light
  row time, the Earth's vertical rate, historical keyrigs) is now `aria_v2`.

The official scores on the training recordings are in "Numbers to expect" below, per baseline (one run is one draw: see
there). Changes per baseline:
[CHANGELOG.md](CHANGELOG.md).

## Prerequisites

- Linux on x86-64 (developed on Ubuntu 26.04; the build uses `-C target-cpu=native`, `.cargo/config.toml`).
- The Rust toolchain (rustup, stable; tested with 1.99.1) in `~/.cargo/bin` (or `$CARGO_HOME/bin`). The first build
  downloads the crates from crates.io (versions pinned by `Cargo.lock`).
- `gcc`/`g++`, `curl`, `tar`, GNU coreutils. `systemd` (user session) for the memory guard, optional (below).
- For LaMAria only: Meta's VRS library, built once by `vrs/build_vrs.sh` (no root, about 10 minutes, 20 MB). It needs
  these Ubuntu packages, installed by root once:

      sudo apt install pkg-config libboost-dev liblz4-dev libzstd-dev libxxhash-dev libturbojpeg0-dev libjpeg-dev \
        libpng-dev rapidjson-dev libeigen3-dev libfmt-dev cmake ninja-build g++

  It downloads two pinned source archives from GitHub (VRS and Facebook Ocean, checked by sha256) into
  `VRS_PREFIX` (default `~/vio_ref/vrs_src`). Details: [vrs/README.md](vrs/README.md).
- No Python is needed to build, to run or to evaluate on TUM-VI, LaMAria and UZH-FPV (the SIFT tracker is part of the
  estimator). `python3`, standard library only, prepares EuRoC, KITTI and Masala recordings (`get_euroc.sh`,
  `get_kitti.sh`, `get_masala.sh`, `tools/rig_convert.py`; its GrandTour kind also needs numpy, numcodecs and Pillow); the official LaMAria score uses the benchmark's own Python code (section
  "Official score"). `unzip` for EuRoC, KITTI and UZH-FPV.
- CUDA: optional and parked (feature `cuda`, [gpu/README.md](gpu/README.md)); the default does not use it.

## Build

The commands of this page are written from the directory that contains this folder, with the folder named `srif`
(`git clone <url> srif`). From inside the folder drop the prefix (`./run.sh ...`); every script finds its own place.

    srif/vrs/build_vrs.sh                       # once, for LaMAria (VRS library into VRS_PREFIX)
    TARGET=vrs srif/build.sh build --release -p srif -p srif-track -p srif-vrs -p srif-eval --features srif/vrs,srif-track/vrs

This makes `srif/target/vrs/release/{srif,srif-track,srif-vrs,srif-eval}`, the binaries every script takes (72 s
with 2 jobs on an 8-core desktop, 0.4 GB of build files; `JOBS=<n>` compiler jobs, default 4). For TUM-VI and
UZH-FPV, without the VRS library:

    TARGET=vrs srif/build.sh build --release -p srif -p srif-track -p srif-eval

`build.sh` runs cargo inside the memory guard; `TARGET=<name>` builds into `target/<name>`. Other builds (single
precision, GPU, unit tests): [core/README.md](core/README.md).

## Quick start

TUM-VI room1 (1.6 GB download):

    srif/get_tumvi.sh room1                     # into <data>/tumvi/dataset-room1_512_16
    srif/tracks.sh room1                        # corner tracks: <work>/tracks/tumvi/room1anc_st.txt
    srif/run.sh mytest room1                    # estimator + error: <work>/out/room1_mytest.{txt,log,sum,obs}

LaMAria R_01_easy (0.9 GB download):

    srif/get_lamaria.sh R_01_easy               # .vrs, calibration, ground truth; srif-vrs prep -> <data>/lamaria/R_01_easy/raw
    srif/tracks.sh R_01_easy                    # <work>/tracks/lamaria/R_01_easyrsY2.txt
    srif/run.sh mytest R_01_easy                # with the Aria profile: <work>/out/R_01_easy_mytest.{txt,log,sum,rpe,obs}

EuRoC V1_01_easy (1.1 GB download):

    srif/get_euroc.sh V1_01_easy                # into <data>/euroc/V1_01_easy/mav0
    srif/tracks.sh V1_01_easy                   # <work>/tracks/euroc/V1_01_easy_st.txt and _cal.txt (camera models)
    srif/run.sh mytest V1_01_easy               # <work>/out/V1_01_easy_mytest.{txt,log,sum,obs}

`<data>` is `~/data` and `<work>` is `srif/work` unless set otherwise (section "Settings"). `run.sh` prints one line
with the result; the trajectory `<seq>_<tag>.txt` has one line per frame: `t p(3) q(w x y z) v(3) ba(3) bg(3)
observations points gated cumulative-ms`, the pose of the IMU in the world (z up).

## Data sets

The estimator is developed, tuned and scored on LaMAria. TUM-VI is its second test bed, with `run.sh`'s settings and no
profile. The other sets have scripts that take a recording from its source to a trajectory; how far each was taken
is said below. `mytest` is any tag.

| data set | the whole way for one recording | how far it was taken |
|---|---|---|
| LaMAria | `srif/eval_lamaria.sh R_01_easy` | tuned on its training recordings; scores in "Numbers to expect" |
| TUM-VI | `srif/eval_tumvi.sh room1` | run from a fresh download; room1 in "Numbers to expect" |
| EuRoC | `srif/get_euroc.sh MH_03_medium && srif/tracks.sh MH_03_medium && srif/run.sh mytest MH_03_medium` | run from a fresh download; no tuning, no table of results |
| KITTI raw | `srif/get_kitti.sh 2011_09_30_drive_0027 && srif/tracks.sh kitti_2011_09_30_0027 && srif/run.sh mytest kitti_2011_09_30_0027 VIA=0 VEL0=20` | a first trial (below) |
| UZH-FPV | `srif/eval_uzhfpv.sh outdoor` | settings chosen on the sixteen sequences with public ground truth, results on the same sixteen: [docs/reports/uzhfpv.md](docs/reports/uzhfpv.md) |
| FGI Masala | `srif/eval_masala.sh 60_4` | settings chosen on three flights, results on the same three: [docs/reports/uzhfpv_flight_summary.md](docs/reports/uzhfpv_flight_summary.md) |
| Monado SLAM, TUM rolling shutter, GrandTour, 4Seasons | fetched and unpacked by hand, then `srif/tools/rig_convert.py` (next section) | tried on one or two recordings each; no tuning, no table of results |

Each step can be run alone: `get_<set>.sh` fetches and converts, `tracks.sh` makes the corner tracks, `run.sh` runs the
estimator and prints the error against the set's ground truth. `VIZ=1` on `run.sh` makes the record for the viewer.

- **EuRoC.** Any recording in EuRoC layout with pinhole cameras (radial-tangential distortion in
  `cam<k>/sensor.yaml`) put into `<data>/euroc/<name>/mav0` runs the same way.
- **KITTI** (`<date>_drive_<id>` of the raw data, written in EuRoC layout as `kitti_<date>_<id>`) is a first trial, not a
  tuned setup. The drives begin with the car under way, which the start of the estimator was not made for: `run.sh`
  lets the start's alignment take a car's speed (`VIAVMAX=60 VIAFIT=10`), which holds on a drive that begins at a
  steady speed (2011_09_26_drive_0001: 0.27 m over 40 m). A drive that begins while the car accelerates is refused
  by the alignment and then started at rest, and runs away; there `VIA=0 VEL0=20` (no alignment, a wide prior on the
  first speed) held (2011_09_30_drive_0027, 690 m: 2.4 m), with other widths of the prior it did not. A start made
  for a vehicle with a stereo pair is not written.
- **UZH-FPV.** `get_uzhfpv.sh` downloads a sequence and its rig's calibration and converts them; `run.sh` adds
  `profiles/uzhfpv.env`. The code of this baseline gave the figures below on sequences that were already converted;
  the download was not run again with it.
- **FGI Masala.** The files are taken by hand from the data set's page into `<data>/masala/dl/` (`get_masala.sh` says
  which, and converts them). The code of this baseline was run on recordings that were already converted.

## Other stereo-inertial data sets

`srif/tools/rig_convert.py <kind> <unpacked source> <data>/flight/<name> [KEY=value ...]` writes a recording of another
data set in the layout of a flight recording, which `tracks.sh`, `run.sh` and `view.sh` then take as it is. The
download and the unpacking are done by hand (each data set has its own page and terms). Kinds, each tried on one
recording (two for Monado), with no tuning and no table of results here:

    srif/tools/rig_convert.py monado <recording>/mav0 <data>/flight/<name> CAL=<calibration.json>   # Monado SLAM (a headset)
    srif/tools/rig_convert.py tumrs <dataset-seqN> <data>/flight/<name>         # TUM rolling shutter (SWAP=1: the rolling-
                                                                                # shutter camera as camera 0)
    srif/tools/rig_convert.py grandtour <mission> <data>/flight/<name>          # GrandTour (a legged robot; needs numpy,
                                                                                # numcodecs and Pillow; IMU=<topic>, GT=<topic>)
    srif/tools/rig_convert.py fourseasons <recording> <data>/flight/<name> CAL=<calibration folder> MASK=1   # 4Seasons (a car)
    srif/tracks.sh <name> && srif/run.sh mytest <name> VIZ=1 && srif/view.sh mytest <name>

`MASK=1` makes `tracks.sh` find the vehicle's own parts in the images (`srif-track mask`), and neither the corners nor
the photometric points are taken there; the masks come from the whole recording, so such a run is not strictly causal.
Of GrandTour's inertial units only three gave a usable run. The second camera of the TUM rolling-shutter set needs its
shutter stated: `CAM1_SHUTTER=rolling CAM1_HEIGHT=1024 CAM1_TIME=pose CAM1_READOUT=30.18 CAM1_STATES=rtou` as arguments
of `run.sh`. The header of the script lists the other settings.

## Viewer

`srif-viz` shows a run in a browser, while it is made or afterwards: the images with the points the estimator follows and
what became of each observation, the cloud of points with the uncertainty of their distances, the trajectory beside a
ground truth where there is one, the window and the place rigs.

    TARGET=vrs srif/build.sh build --release -p srif -p srif-viz --features srif/vrs,srif-viz/vrs
    srif/run.sh mytest R_01_easy VIZ=1 &        # the run, with the record <out>/R_01_easy_mytest.viz
    srif/view.sh mytest R_01_easy               # then open http://127.0.0.1:8808/

`view.sh` finds the images of every recording kind above; the page is served to this machine only. `VIZREC=<file>` is
the estimator's own switch behind `VIZ=1`; the estimate is the same bit for bit with and without it. For recordings
without `.vrs` the build needs neither feature. All options, the page and the record format:
[viz/README.md](viz/README.md).

## Ready-to-run evaluations

    srif/eval_tumvi.sh [seq ...]                # default room1
    srif/eval_lamaria.sh [seq ...]              # default R_01_easy
    srif/eval_uzhfpv.sh [seq|outdoor|indoor|all|test ...]   # default outdoor: the four outdoor sequences with
                                                # public ground truth; all: the sixteen that have it
    srif/eval_uzhfpv.sh all CAUSAL=0            # the same with the stereo calibration, the masks, the first and the
                                                # last frame taken from the whole recording
                                                # (KEY=value arguments go to tracks.sh and run.sh)
    srif/eval_masala.sh [rec ...]               # default 40_4 60_4 100_4: three flights of the FGI Masala data set
                                                # (its files are taken by hand: get_masala.sh)

Each does everything for one recording: download it when missing, prepare it, make the tracks when missing, run the
estimator with the right setup (LaMAria: the Aria profile `profiles/aria.env`, baseline 6.2; UZH-FPV: `profiles/uzhfpv.env`;
TUM-VI: none) and print the result.
Trailing `ENV=val` arguments go to `run.sh` (e.g. `MAXF=600` for the first 600 frames). `TAG=<tag>` names the outputs
(default `rel`).

What they print:

- `srif-eval ate`: frames, path length, the position error (rms, m) after an SE3, a yaw-only and a Sim3 alignment to
  the ground truth (TUM-VI: the motion capture; LaMAria: the pseudo ground truth `pgt.txt`), the Sim3 scale, the
  drift at the end after aligning the start, the run time and the gated observations;
- LaMAria: the error per 5 s window (`srif-eval rpe`: rms position error over 5 s windows in m and in % of the
  distance travelled, the scale error, the rotation error, the number of windows);
- UZH-FPV: the leader board's measure (`srif-eval fpv`: mean relative translation error in % and rotation error in
  deg/m over sub-trajectories of 40 to 120 m, as rpg_trajectory_evaluation computes them), per sequence and over
  all of them; results and the comparison with the leader board: [docs/reports/uzhfpv.md](docs/reports/uzhfpv.md);
- LaMAria recordings with control points (R_11_5cp, R_12_10cp, R_13_15cp and the training `sequence_*`): the official
  control-point score when the scorer is installed, else a line saying how to install it.

Numbers to expect (measured with baseline n.1 from an empty data directory on 2026-11-27, full length, 4 threads, AMD
Ryzen 7 3700X with other jobs on 12 of its 16 threads; TUM-VI has no profile, and for LaMAria this is
`PROFILE=aria_v2`):

| recording | poses | ATE se3 | Sim3 scale | drift at the end | error per 5 s | time per frame |
|---|---|---|---|---|---|---|
| TUM-VI room1 | 1354 | 0.030 m | 1.007 | 0.073 m | | 31 ms |
| LaMAria R_01_easy | 1436 | 0.051 m | 1.000 | 0.146 m | 0.018 m (0.33 %) | 55 ms |

The runs are deterministic: the same machine and toolchain give these numbers to the last digit; another CPU or
compiler changes the rounding, and the numbers move a little.

**UZH-FPV** (runs of 2026-12-03): the sixteen sequences with public ground truth, one profile, nothing taken from
later than the frame at hand, in the leader board's measure (relative error over sub-trajectories of 40 to 120 m,
mean over the samples):

| sequences | ground-truth path | translation | rotation |
|---|---|---|---|
| outdoor (outdoor_forward_1, _3, _5, outdoor_45_1) | 1179 m | 0.434 % | 0.0101 deg/m |
| indoor, forward rig (indoor_forward_3, _5, _6, _7, _9, _10) | 1109 m | 0.524 % | 0.0189 deg/m |
| indoor, 45 degree rig (indoor_45_2, _4, _9, _12, _13, _14) | 987 m | 0.373 % | 0.0164 deg/m |
| all sixteen | 3275 m | 0.445 % | 0.0154 deg/m |

The leader board's two best entries have 0.375 % / 0.017 deg/m and 0.457 % / 0.018 deg/m over its own six sequences
(which have no public ground truth), the third 0.628 % / 0.019 deg/m; per sequence, what the comparison is worth,
and what the dataset needed (the sensor's inertial noise in place of the dataset's file, a stereo
self-calibration, masks of the drone's frame, the cameras' principal points as states, a walk of its own for the
accelerometer's vertical bias): [docs/reports/uzhfpv.md](docs/reports/uzhfpv.md). Every setting and every piece of
code the data set added, what the other data sets see of it, and the commands that give these figures again:
[docs/reports/uzhfpv_changes.md](docs/reports/uzhfpv_changes.md).

For those figures the stereo self-calibration, the masks, and the first and last frame of a run come from the
images and inertial samples up to the frame at hand ([docs/reports/uzhfpv.md](docs/reports/uzhfpv.md), section 6).
`CAUSAL=0` (runs of 2026-12-02) finds each of them from the whole recording before it is tracked: 0.448 % /
0.0154 deg/m over the sixteen (outdoor 0.425 % / 0.0101, indoor forward 0.535 % / 0.0195, indoor 45 degrees
0.376 % / 0.0158). The measurements of the report's sections 3 to 5 were made that way.

**Flight recordings** (runs of 2026-12-03): three flights of the FGI Masala drone data set, the stereo pair
looking down from 40, 60 and 100 m at 4 m/s, each from its first ground-truth pose to its end:

| recording | poses | path | ATE se3 | Sim3 scale |
|---|---|---|---|---|
| masala_40_4 | 3478 | 716 m | 0.917 m | 1.004 |
| masala_60_4 | 4996 | 972 m | 0.967 m | 1.002 |
| masala_100_4 | 5026 | 1054 m | 1.704 m | 0.983 |

What the recordings needed (clocks rebuilt from the bags' arrival times, a measured time offset of the images, the
sensor's inertial noise in place of the data set's file, the cameras' rotations as states and not their positions),
the settings tried, the scale of the 100 m flight, and everything the UZH-FPV and flight work added
with the commands that give each result again: [docs/reports/uzhfpv_flight_summary.md](docs/reports/uzhfpv_flight_summary.md).

**Official score on the LaMAria training recordings, baseline 6.2.** Full length: `run.sh` with its default
profile and label maps computed beforehand (`SRIF_SEM=<dir>`); `a / b` are two runs that differ only in rounding
(`ROWCHUNKS=0` in the second). "Instantaneous" is the trajectory the run writes, "smoothed" the output of
`srif smooth` on its records.

| recording | instantaneous a / b | smoothed a / b |
|---|---|---|
| R_11_5cp | 100.0 / 100.0 | 99.8 / 100.0 |
| R_12_10cp | 96.0 / 91.6 | 96.1 / 92.5 |
| R_13_15cp | 86.1 / 85.0 | 85.6 / 84.4 |
| sequence_1_19 | 93.6 / 92.5 | 94.4 / 92.9 |
| sequence_1_20 | 97.5 / 98.0 | 97.4 / 97.8 |
| sequence_2_11 | 92.0 / 92.3 | 93.2 / 93.5 |
| sequence_2_12 | 60.1 / 65.8 | 59.2 / 65.7 |
| sequence_3_17 | 88.6 / 88.4 | 88.6 / 88.8 |
| sequence_3_18 | 95.0 / 90.6 | 94.6 / 90.8 |
| sequence_4_10 (night) | 89.6 / 83.4 | 90.3 / 83.6 |
| sequence_4_11 (night) | 81.5 / 78.8 | 81.7 / 79.9 |
| sequence_5_11 | 88.7 / 92.1 | 87.4 / 91.5 |
| sequence_5_12 (*) | 67.7 / 73.6 | 68.5 / 75.7 |
| mean over the 13 | 87.4 / 87.1 | 87.4 / 87.5 |

Mean of the two samples: 87.25 instantaneous, 87.46 smoothed.

(*) with the labels of its last control points corrected. Aligned on the control points seen before them, the tag
listed as 8473 in the recording's control-point file lands on the surveyed point 8474, the one listed as 8474 on 8475,
and the one listed as 8475 on no surveyed point; the same is seen with SLAM Dunk's batch trajectory. The score here
gives 8473 the surveyed coordinates of 8474 and 8474 those of 8475, and leaves 8475 out. With the file as it is, the
filter and SLAM Dunk's batch result both score between 5 and 10 on this recording.

One run is one draw: runs of one configuration that differ only in rounding scatter by 3 to 8 points on a single
recording ([docs/tried.md](docs/tried.md), items 61 and 64), here and in the tables below. Means over recordings, or
over several rounding samples, carry a comparison; a single cell does not. The tables below have 11 recordings, without
sequence_5_11 and 5_12.

**Official score on the LaMAria training recordings, baseline n.5.** Full length, one run each. "Default" is
`run.sh` with the profile of n.5, today's `PROFILE=aria_v3`, and label maps computed beforehand for every 20th frame and applied late as from a
network beside the estimator (`SRIF_SEM=<dir> SRIF_SEMDELAY=3`; section "Settings"). "RGB" is the same run with the RGB camera's keys of
`profiles/aria_rgb.env` added on the command line (`CAL=r0t0r1t1i0i1gmr2t2i2 RGB=1 RGBUSE=3 RGBTRY=100 RGBTEMAX=10
RGBTD=-2.5 RGBRO=5 VRS=1`; `PROFILE=aria_rgb` itself is the profile of n.1 with the RGB camera).
"Instantaneous" is the trajectory the run writes, "smoothed" the output of `srif smooth` on its records
(`RTS=<file>`). None of these runs restarts, so no bridge is involved. SLAM Dunk batch: as in the table of n.1
below.

| recording | default, instantaneous | default, smoothed | RGB, instantaneous | RGB, smoothed | SLAM Dunk batch |
|---|---:|---:|---:|---:|---:|
| R_11_5cp | 99.4 | 99.5 | 100.0 | 99.8 | 97.0 |
| R_12_10cp | 73.1 | 73.6 | 93.6 | 93.4 | 82.1 |
| R_13_15cp | 86.4 | 86.6 | 92.9 | 92.1 | 90.7 |
| sequence_1_19 | 96.2 | 96.8 | 92.6 | 93.8 | 94.5 |
| sequence_1_20 | 80.5 | 80.7 | 96.6 | 96.3 | 91.1 |
| sequence_2_11 | 79.9 | 79.4 | 87.5 | 87.6 | 95.0 |
| sequence_2_12 | 66.2 | 67.0 | 65.5 | 65.6 | 72.8 |
| sequence_3_17 | 81.4 | 82.2 | 86.3 | 87.0 | 87.4 |
| sequence_3_18 | 92.5 | 92.8 | 92.7 | 92.0 | 88.5 |
| sequence_4_10 (night) | 87.9 | 89.0 | 82.6 | 83.1 | 90.6 |
| sequence_4_11 (night) | 79.7 | 80.2 | 81.4 | 81.5 | 93.6 |
| mean over the 11 | 83.9 | 84.3 | 88.3 | 88.4 | 89.4 |

How to read it:

- One run per cell, and one run's score moves with the rounding alone, by 1-2 points on some recordings and by 3 to 8
  on others ([docs/tried.md](docs/tried.md), "How to read the numbers" and items 61, 64): the means carry the comparison, single recordings
  only where the difference is well beyond that.
- Against n.1 (the table below; means of its two samples, 81.9 default and 85.1 RGB): the default is at 83.9 and the
  RGB run at 88.3; the runs of n.1 had no label maps. The RGB run is about 1 point below SLAM Dunk's batch in the
  mean; the gap sits in four recordings, the two night ones, sequence_2_11 and sequence_2_12.
- RGB against the default: +4.1 in the mean (smoothed), carried by R_12_10cp (+19.8), sequence_1_20 (+15.6),
  sequence_2_11 (+8.2), R_13_15cp (+5.5) and sequence_3_17 (+4.8). At night the RGB camera is effectively off (its
  images exposed longer than 10 ms are skipped), and the differences on the two night recordings (-5.9, +1.3) are
  within the run-to-run spread seen there (the two samples of n.1 differ by up to 7.9).
- Smoothing adds 0.4 (default) and 0.1 (RGB) in the mean: on recordings without a restart it changes the score
  little.
- sequence_5_11, not in the table: RGB run 88.0 instantaneous, 87.5 smoothed.

**Official score on the LaMAria training recordings, baseline n.1** (runs of 2026-11-27). Full length, the released estimator;
`a / b` are two runs that differ only in rounding (`ROWCHUNKS=0` in the second). "Default" is the default of n.1, today's `PROFILE=aria_v2`; "RGB"
is `PROFILE=aria_rgb` (RGB images exposed longer than 10 ms are skipped, which at night is nearly all of them:
sequence_4_10 used 0 of 14202, sequence_4_11 81 of 11268). The last two columns are our own runs of the external
system SLAM Dunk on the same recordings: its offline batch result and its causal filter (before its loop pose
graph).

| recording | default a / b | RGB a / b | SLAM Dunk batch | SLAM Dunk filter |
|---|---|---|---:|---:|
| R_11_5cp | 96.6 / 96.5 | 98.8 / 97.6 | 97.0 | 45.3 |
| R_12_10cp | 77.4 / 72.5 | 87.7 / 87.5 | 82.1 | 24.7 |
| R_13_15cp | 80.9 / 80.6 | 89.5 / 89.4 | 90.7 | 31.8 |
| sequence_1_19 | 93.4 / 95.9 | 94.2 / 93.9 | 94.5 | 44.2 |
| sequence_1_20 | 63.1 / 65.6 | 86.3 / 82.3 | 91.1 | 34.1 |
| sequence_2_11 | 89.6 / 94.8 | 93.6 / 94.9 | 95.0 | 19.0 |
| sequence_2_12 | 57.4 / 62.3 | 52.5 / 50.8 | 72.8 | 34.0 |
| sequence_3_17 | 83.2 / 79.5 | 85.6 / 84.0 | 87.4 | 25.3 |
| sequence_3_18 | 89.4 / 89.5 | 86.8 / 88.1 | 88.5 | 26.2 |
| sequence_4_10 (night) | 81.1 / 89.0 | 83.0 / 81.7 | 90.6 | 26.2 |
| sequence_4_11 (night) | 79.8 / 83.0 | 85.2 / 79.2 | 93.6 | 25.7 |
| mean over the 11 | 81.1 / 82.7 | 85.7 / 84.5 | 89.4 | 30.6 |

How to read it:

- The score moves by 1-2 points (up to 5, more at night) between runs that differ only in rounding
  ([docs/tried.md](docs/tried.md), "How to read the numbers"): compare distributions, not single runs. Here the two
  samples of one configuration differ by 0.1 to 7.9 points.
- RGB against the default (means of the two samples): 85.1 against 81.9 over the 11 recordings. The gain sits on
  three recordings where both RGB samples are far above both default samples: sequence_1_20 (+20.0), R_12_10cp
  (+12.6), R_13_15cp (+8.7). One recording loses beyond the spread: sequence_2_12 (-8.2). On the other seven the
  difference is at most 3.5 points, the size of the run-to-run spread. RGB costs 54-80 % more time per frame by day
  (59-70 ms against 37-41 ms) and 6-16 % at night.
- Night, cross-blurred alignment (`PHXBLUR=1`) and the parasitic-light model (`PLS=0` switches it off), same two
  samples:

  | | sequence_4_10 | sequence_4_11 |
  |---|---|---|
  | default | 81.1 / 89.0 | 79.8 / 83.0 |
  | `PLS=0` | 88.6 / 85.5 | 83.9 / 84.0 |
  | `PLS=0 PHXBLUR=1` | 89.0 / 88.3 | 75.4 / 85.9 |
  | `PHXBLUR=1` | 87.7 / 90.0 | 85.7 / 83.1 |

  No configuration separates from the night spread in the score. In the front end the cross-blurred alignment cuts
  the correlation losses by about 20 % and adds about 22 tracked points per frame, with the model on or off.
- The start fix `RESTPH=1` changes nothing on these 11 recordings (none of their starts is held at rest for more
  than 0.1 s). Its purpose is a start at rest in the dark, where the default can diverge and the fix runs to the end.
- All runs of this table used the tracks files made on 2026-11-23 by an earlier version of the tracker. Today's
  tracker gives different tracks (on R_01_easy a quarter of the observations differ), so a fresh checkout will not
  reproduce these numbers exactly; whether the scores move beyond the spread is not measured yet.
- Results do not depend on the number of threads.

## Official score

The LaMAria benchmark scores a trajectory by the surveyed control points (tags) seen in the recording: the tags are
triangulated from their detections with the estimated poses and the factory calibration, a similarity transform to
the survey is fitted, and each tag's horizontal error gives 0-20 points (5 cm 20, 20 cm 18, 50 cm 15, 1 m 12, 2 m 8,
5 m 4, 10 m 0); the score is their mean in %. Public control points exist for the training recordings R_11_5cp,
R_12_10cp, R_13_15cp and sequence_1_19, 1_20, 2_11, 2_12, 3_17, 3_18, 4_10, 4_11, 5_11, 5_12; the benchmark's
leaderboard scores the test recordings. The scorer is the benchmark's code, not part of this folder:

    git clone https://github.com/cvg/lamaria.git ~/vio_ref/lamaria_official/src
    python3 -m venv ~/vio_ref/lamaria_official/venv
    ~/vio_ref/lamaria_official/venv/bin/python -m pip install -r ~/vio_ref/lamaria_official/src/requirements.txt
    ~/vio_ref/lamaria_official/venv/bin/python -m pip install -e ~/vio_ref/lamaria_official/src

(other places: `LAMARIA_SRC=<checkout>`, `LAMARIA_PY=<its python>`). Per recording it needs, in
`<data>/lamaria/<seq>/`: `control_points.json` (the benchmark's `ground_truth/sparse/<seq>.json`),
`aria_calibration.json` (`aria_calibrations/training/<seq>.json`) and `pgt.txt`
(`ground_truth/pseudo_dense/<seq>.txt`); `get_lamaria.sh` fetches all three. Then:

    srif/score.sh <tag> [seq ...]               # default: the eleven training recordings above without 5_11, 5_12

prints per recording `score %`, `CP@1m %` (share of tags within 1 m), the pose recall at 1 m and 5 m against the
pseudo ground truth, the benchmark's ATE (m, Sim3 to the pseudo ground truth), poses used and left out, and the mean
score; results are kept in `<out>/<seq>_<tag>.score`. Our wrapper `tools/lamaria_score.py` only converts the
trajectory (time stamps to the image times, a pose for every image between estimates) and calls the benchmark's
`evaluate_wrt_control_points`, `evaluate_wrt_pgt` and the function of the benchmark's ATE.

## Settings

Environment variables; the scripts read them through `tools/paths.sh`.

| setting | default | what |
|---|---|---|
| `SRIF_DATA` | `~/data` | data root: `lamaria/<seq>/` (prepared recording), `lamaria/dl/<seq>/<seq>.vrs`, `tumvi/dataset-<seq>_512_16/`, `uzhfpv/<seq>/`, `flight/<seq>/` (flight recordings; `masala/dl/`: the files of the Masala data set) |
| `SRIF_WORK` | `srif/work` | work root: `tracks/lamaria/`, `tracks/tumvi/`, `tracks/uzhfpv/`, `tracks/flight/`, `out/` |
| `SRIF_OUT` | `$SRIF_WORK/out` | run outputs `<seq>_<tag>.{txt,log,sum,rpe,obs,score}` |
| `SRIF_BINDIR` | `srif/target/vrs/release` | the binaries; per run also `BIN=<estimator>`, `EVAL=<srif-eval>`, `TRACKER=<srif-track>` |
| `OMP_NUM_THREADS` | 4 | estimator threads (results do not depend on it) |
| `LIVESIFTTHREADS` | 3 | threads of the SIFT tracker beside the estimator (results do not depend on it; fewer only make a run slower) |
| `THREADS` | 4 | tracker threads (`tracks.sh`), regression suite threads and compiler jobs |
| `JOBS` | 4 | compiler jobs of `build.sh` (`vrs/build_vrs.sh`: 2) |
| `MEMMAX` | half of the RAM | memory guard: limit (MB) of all guarded commands together |
| `MEMCAP` | 6000; 12000 with `LIVESIFT=1` | virtual memory cap (MB) of one estimator run: a limit on address space, not memory a run needs (a run of the default was seen at about 2 GB resident, 2.7 GB virtual) |
| `PROFILE` | `aria` on LaMAria, `uzhfpv` on UZH-FPV, none on TUM-VI | device profile (`run.sh ... PROFILE=<name>`): `aria` (baseline 6.2), `aria_v3` (n.5), `aria_v2`, `aria_v1` (earlier Aria profiles), `aria_rgb` (`aria_v2` + the RGB camera), `uzhfpv`, `tumvi` (empty), `none` (run.sh's settings alone), or a `.env` file |
| `SRIF_SEM`, `SRIF_SEMDELAY`, `SRIF_SEMLIVE` | - | label maps of the profile runs: `SEMMASK=<SRIF_SEM>/<seq>.sem` when that file exists, `SEMDELAY=<SRIF_SEMDELAY>` (else the profile's 3), `SEMLIVE=<SRIF_SEMLIVE>` when no label-map file is given (section "Label maps" below) |
| `VRS_PREFIX` | `~/vio_ref/vrs_src` | the VRS library (build and `vrs/build_vrs.sh`) |
| `LAMARIA_SRC`, `LAMARIA_PY` | `~/vio_ref/lamaria_official/{src,venv/bin/python}` | the official scorer |
| `CARGO_HOME` | `~/.cargo` | the Rust toolchain |

**Memory guard** (`tools/memguard.sh`): every build, tracker and estimator run goes into the systemd user slice
`viojobs.slice` with a hard limit `MEMMAX` for all of them together (no swap), and gets `oom_score_adj` 1000, so a run
gone wrong is killed instead of the machine. Without a systemd user session only the `oom_score_adj` part applies
and a warning is printed; everything else works the same.

**Profiles** (`profiles/*.env`, applied by `run_profile.sh`): `KEY=value` lines added after `run.sh`'s settings.
`aria_v3`, the default of n.5: calibration states with their safe start, the parasitic-light row time and the linear cross-blurred alignment
(both where the recording has exposures), the Earth's vertical rate, historical keyrigs, the parameters of the
label-map rule (people, animals and water dropped; the inside of the sky dropped, its edge only for far points; no
action until 20 frames after the filter has started, `SEMSTART`), which act only when a label map is given, the
elevation sky rule off where a label map is given (without one `run.sh`'s elevation rule stays: `RP_NEEDS_SEM`),
the start's safety net (`VIASN=10`: a start whose speed runs away within 10 s is discarded and tried again), and the
tracking-lost rule (`TRKPTS=10`: when fewer than 10 well-tracked points at a finite distance are kept over 3 s, a
start not held is discarded and tried again, later the segment ends and the run restarts; the segments are listed in
`<trajectory>.seg`), and the accelerometer-bias jump rule (`BAJUMP=0.12`: an abrupt change of the accelerometer
bias against its median of the preceding seconds ends the segment shortly before the change and the run restarts, as
after a loss of tracking). `aria`, the default, adds to it:

- the RGB camera (`RGB=1`, its extrinsics and focal length as states), read from the `.vrs` recording; images exposed
  longer than 10 ms, that is at night, only up to 15 ms and only for points with a predicted blur of at most 1.5 px
  (`RGBTEMAX`, `RGBBLURP`, `RGBBLURTE`), and a failed RGB row there costs its point nothing when a grey row passed
  (`GATEAUX`, `GATEAUXTE`). Dropped where there is no `.vrs` (`RP_NEEDS_VRS`); `RGB=0` switches it off;
- the fix of a start at rest (`RESTPH=1`);
- ties across a revisit (`PLACE=2 LIVESIFT=1 OSIG=1.45 GAPMAX=30000`): the SIFT tracker inside the filter and its place
  rigs, whose pixels are treated like those of the frames (`PLACEINTR=1 PLACEPLS=1`). `LIVESIFT=0 PLACE=0` switches the
  ties off. To give the rows in a tracks file instead: `LIVESIFT=0 TRACKS=<file>` (the lines `O`, `K`, `D`:
  `core/src/place.rs`);
- the label maps `SEMDELAY=3` frames per map late.

`aria_v2` and `aria_v1` are earlier versions of the Aria profile and `aria_rgb` is `aria_v2` with the RGB camera, kept
so that their runs stay reproducible. `uzhfpv`: the inertial noise of the Snapdragon Flight's sensor in place of the
dataset's file, the cameras' principal points as states, a walk of its own for the accelerometer's vertical bias. All
switches: [core/README.md](core/README.md); design: [docs/DESIGN.md](docs/DESIGN.md).

**Label maps** (`SEMMASK`; format in [core/README.md](core/README.md)) are written by a separate tool, one file per
recording. `run_profile.sh` takes them from the environment: with `SRIF_SEM=<dir>`, a run on `<seq>` gets
`SEMMASK=<dir>/<seq>.sem` when that file exists and the caller gives no `SEMMASK`; without the file the run goes on
without label maps (the profile's rule is then inactive and the elevation sky rule takes its place, one log line says so). The maps are
applied `SEMDELAY` frames per map late, as from a labelling network running beside the estimator: 3 in the profile,
`SRIF_SEMDELAY=<n>` or `SEMDELAY=<n>` for another delay. The scored runs of this page have label maps, except those of
n.1; a run without them is a different configuration.

The maps can also be computed while the estimator runs (`SEMLIVE=<command>`, core/README.md "Live label maps"): the
estimator starts the label-map server `tools/sem_server.py` as a child process, sends it the two camera images of every
20th frame (`SEMEVERY`) and applies the maps it returns. The server needs Python with numpy, onnxruntime (the GPU
build for CUDA; `SEM_PROVIDER=cpu` forces the CPU) and Pillow, and two model files named by the environment:
`SEM_MODEL`, the public DINOv2 ViT-L/14 backbone exported to ONNX (input 1 x 3 x 784 x 784, float16 weights, output
the normalized patch tokens), and `SEM_HEAD`, the public DINOv2 linear ADE20K segmentation head with its batch
normalization folded in, saved as `.npz` (the head comment of `tools/sem_server.py` gives the details). A small
wrapper script that sets the interpreter, its library path and the two variables and ends with
`exec python -I tools/sem_server.py` is the usual command. Computing a recording's maps once and reusing them:
`run.sh <tag> <seq> SEMLIVE=<wrapper> SEMDELAY=<n> SEMSAVE=<dir>/<seq>.sem` writes every map received to a file of the
`SEMMASK` format; later runs read it with `SRIF_SEM=<dir>` (or `SEMMASK=<dir>/<seq>.sem`) and `SEMDELAY=<n>`, and with
the same `SEMDELAY` give the same output as the live run (`SEMSTART=<n>`, which keeps the rule away from the filter's
start, also skips the submission of those map frames, so a file saved with it lacks their maps). Live runs: `SEMLIVE=<wrapper> SEMDELAY=<n>` applies each map
at a fixed frame and waits for a late one (reproducible); without `SEMDELAY` each map is applied when it arrives (not
reproducible run to run); the profile sets 3, so that needs an explicit `SEMDELAY=0`. `SRIF_SEMLIVE=<wrapper>` in the environment makes `run_profile.sh` add
`SEMLIVE=<wrapper>` when the caller gives neither `SEMMASK` nor `SEMLIVE` and `SRIF_SEM` gave no file. A server on
the GPU needs a larger virtual-memory cap than `run.sh`'s default (`MEMCAP=16000`).

**Rig files** (`core/rigs/*.rig`: `aria`, `aria_rgb`, `tumvi`, `sim_c4`) are built into the binary: `RIG=<name>`
needs no source tree; `RIGDIR=<dir>` reads `<dir>/<name>.rig` instead, `RIG=<path>` a file. The default uses none.

## Layout

| path | what |
|---|---|
| `run.sh`, `run_profile.sh` | one run: estimator (with the device profile) and evaluation |
| `get_tumvi.sh`, `get_lamaria.sh`, `get_euroc.sh`, `get_kitti.sh`, `get_uzhfpv.sh`, `get_masala.sh` | download (and for LaMAria, KITTI and UZH-FPV prepare) a recording; `get_masala.sh` converts a recording of the Masala data set from files taken by hand |
| `view.sh` | the viewer on a run made with `VIZ=1` (viz/README.md) |
| `tracks.sh` | the corner tracks of a recording (UZH-FPV: with the stereo self-calibration and the masks of the drone's frame, both from what has been seen so far; `CAUSAL=0`: from the whole recording) |
| `eval_tumvi.sh`, `eval_lamaria.sh`, `eval_uzhfpv.sh`, `eval_masala.sh` | the evaluations end to end |
| `batch.sh`, `score.sh` | many runs from a jobs file; the official score |
| `bridge.sh` | the segments of a run that restarted, joined (`srif bridge`, core/README.md) |
| `build.sh`, `regress.sh`, `regress/` | build; the regression suite and its stored references |
| `tools/` | `paths.sh` (settings), `memguard.sh`, `lamaria_score.py` (the scorer's wrapper), `sem_server.py` (the label-map server of `SEMLIVE`), `zip_member.py` (one member of a zip archive on a web server), `kitti_prep.py` (a KITTI raw drive in EuRoC layout), `uzhfpv_takeoff.awk` (take-off and landing from the inertial samples), `uzhfpv_submit.awk` (a trajectory in the leader board's format, with the images' stamps), `uzhfpv_pool.sh` (the leader board's measure of existing runs, pooled), `masala_convert.py` with `rosbag1.py` and `flight_lib.py` (a Masala bag in the layout of TUM-VI), `rig_convert.py` (recordings of four more data sets in the layout of a flight recording), `flight_td.py` (the time offset of the images from the tracks) |
| `calib/tumvi_kb.txt` | TUM-VI camera calibration (Kannala-Brandt, both cameras; the dataset's 512 x 512 calibration) |
| `profiles/` | device profiles, latitudes of the LaMAria recordings |
| `core/` | the estimator (`srif`), rig files |
| `viz/` | the viewer `srif-viz` and the format of its record ([viz/README.md](viz/README.md)) |
| `track/`, `eval/`, `vrs/`, `models/`, `gpu/` | tracker, evaluation, `.vrs` reader and `prep`, camera and IMU models, CUDA kernels |
| `sift/` | SIFT features, their matching and the causal tracker with place rigs that runs inside the filter (`LIVESIFT=1`, on in the profile `aria`; `sift/README.md`) |
| `docs/` | design overview, research log, parked ideas, reports ([docs/README.md](docs/README.md)) |
| `work/`, `target/` | (made by the scripts) tracks and outputs; build outputs |

## Tests

    srif/regress.sh [quick|full]                # ends with REGRESS PASS, FAIL or INCOMPLETE

Unit tests of every crate, the self-test, 300-frame runs against stored references (among them the default itself on
LaMAria R_01_easy and TUM-VI room1, and two earlier defaults), simulations, thread-count independence, the GPU against the CPU where a GPU is
present. It needs the recordings R_01_easy and room1 (`get_lamaria.sh R_01_easy`, `get_tumvi.sh room1`); their
tracks are stored with the references (`regress/tracks/`, the first 300 frames). Without a recording the runs on it
are skipped and it ends with `REGRESS INCOMPLETE`. The stored references are exact on the machine and toolchain they
were recorded with; elsewhere run `ROUNDING=1` (tolerances in the script's head).

## More

- [docs/README.md](docs/README.md): the parked ideas, the research log [docs/tried.md](docs/tried.md), the design
  overview [docs/DESIGN.md](docs/DESIGN.md), the reports.
- [core/README.md](core/README.md): the estimator's default and every switch; [track/README.md](track/README.md): the
  tracker and the tracks file; [vrs/README.md](vrs/README.md): `.vrs` reading and `srif-vrs prep`.
