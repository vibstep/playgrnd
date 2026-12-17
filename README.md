# srif: a visual-inertial estimator

`srif` estimates the trajectory of a stereo camera rig with an IMU, frame by frame (causal). It is a fixed-lag
smoother in square-root information form: the newest frames are solved as a small bundle adjustment, older frames
are eliminated into a dense block, and points are never coupled to each other. A photometric front end runs next to
a corner tracker. It runs on TUM-VI and on LaMAria (Aria glasses) recordings, reading LaMAria's `.vrs` files directly.
This folder holds everything needed to build it, fetch a recording, run it and evaluate the result.

## Baselines

This is baseline **n.5** (2026-12-09): n.4 with one more restart rule and a bridge that checks itself. Over n.4 the
profile `aria` ends a segment at a jump of the accelerometer bias (`BAJUMP=0.12`: a filter that follows the inside
of a moving vehicle); `srif smooth` has one way of smoothing, the calibration smoothed jointly with its walk; `srif
bridge` uses the barometric height change over a gap as a test and as one more condition (`BRGBARO`), leaves out a
short first segment (`BRGDROPLEAD`) and solves an inconsistent bridge again from earlier ends (`BRGCHI2`,
`BRGRETRY`). `srif-vrs dump-baro` reads the barometer.

Earlier baselines:

- n.4 (2026-12-08): the n.3 filter unchanged; a backward-smoothed trajectory next to the instantaneous one for every
  run, also across restarts; the segments of a run that restarts joined by `srif bridge`.
- n.3 (2026-12-06): start fixes in the Aria profile (`SEMSTART=20`, `VIASN=10`, the elevation sky rule kept without
  label maps) and the tracking-lost rule `TRKPTS=10`; restarts with spliced segments.
- n.2 (2026-12-05): the consolidated Aria profile: linear cross-blurred alignment, the elevation sky rule off, the
  label-map rule (maps from a file or computed live); the profile before kept as `aria_v2`.
- n.1 (2026-11-28): the first version; its Aria profile (calibration states with their safe start, parasitic-light
  row time, the Earth's vertical rate, historical keyrigs) is now `aria_v2`.

The official score of n.5 on the training recordings is in "Numbers to expect" below; the other measurements on
this page were made with n.1 (runs of 2026-11-27). Changes per baseline:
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
- No Python is needed to build, run or evaluate. Only the official LaMAria score uses the benchmark's own Python
  code (section "Official score").
- CUDA: optional and parked (feature `cuda`, [gpu/README.md](gpu/README.md)); the default does not use it.

## Build

The commands of this page are written from the directory that contains this folder, with the folder named `srif`
(`git clone <url> srif`). From inside the folder drop the prefix (`./run.sh ...`); every script finds its own place.

    srif/vrs/build_vrs.sh                       # once, for LaMAria (VRS library into VRS_PREFIX)
    TARGET=vrs srif/build.sh build --release -p srif -p srif-track -p srif-vrs -p srif-eval --features srif/vrs,srif-track/vrs

This makes `srif/target/vrs/release/{srif,srif-track,srif-vrs,srif-eval}`, the binaries every script takes (72 s
with 2 jobs on an 8-core desktop, 0.4 GB of build files; `JOBS=<n>` compiler jobs, default 4). For TUM-VI alone,
without the VRS library:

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

`<data>` is `~/data` and `<work>` is `srif/work` unless set otherwise (section "Settings"). `run.sh` prints one line
with the result; the trajectory `<seq>_<tag>.txt` has one line per frame: `t p(3) q(w x y z) v(3) ba(3) bg(3)
observations points gated cumulative-ms`, the pose of the IMU in the world (z up).

## Ready-to-run evaluations

    srif/eval_tumvi.sh [seq ...]                # default room1
    srif/eval_lamaria.sh [seq ...]              # default R_01_easy

Each does everything for one recording: download it when missing, prepare it, make the tracks when missing, run the
estimator with the right setup (LaMAria: the Aria profile `profiles/aria.env`; TUM-VI: none) and print the result.
Trailing `ENV=val` arguments go to `run.sh` (e.g. `MAXF=600` for the first 600 frames). `TAG=<tag>` names the outputs
(default `rel`).

What they print:

- `srif-eval ate`: frames, path length, the position error (rms, m) after an SE3, a yaw-only and a Sim3 alignment to
  the ground truth (TUM-VI: the motion capture; LaMAria: the pseudo ground truth `pgt.txt`), the Sim3 scale, the
  drift at the end after aligning the start, the run time and the gated observations;
- LaMAria: the error per 5 s window (`srif-eval rpe`: rms position error over 5 s windows in m and in % of the
  distance travelled, the scale error, the rotation error, the number of windows);
- LaMAria recordings with control points (R_11_5cp, R_12_10cp, R_13_15cp and the training `sequence_*`): the official
  control-point score when the scorer is installed, else a line saying how to install it.

Numbers to expect (measured with this folder from an empty data directory on 2026-11-27, full length, 4 threads, AMD
Ryzen 7 3700X with other jobs on 12 of its 16 threads):

| recording | poses | ATE se3 | Sim3 scale | drift at the end | error per 5 s | time per frame |
|---|---|---|---|---|---|---|
| TUM-VI room1 | 1354 | 0.030 m | 1.007 | 0.073 m | | 31 ms |
| LaMAria R_01_easy | 1436 | 0.051 m | 1.000 | 0.146 m | 0.018 m (0.33 %) | 55 ms |

The runs are deterministic: the same machine and toolchain give these numbers to the last digit; another CPU or
compiler changes the rounding, and the numbers move a little.

**Official score on the LaMAria training recordings, baseline n.5.** Full length, one run each. "Default" is
`run.sh` with the profile `aria` and label maps computed beforehand for every 20th frame and applied late as from a
network beside the estimator (`SRIF_SEM=<dir> SRIF_SEMDELAY=3`; section "Settings"). "RGB" is the same run with the RGB camera's keys of
`profiles/aria_rgb.env` added on the command line (`CAL=r0t0r1t1i0i1gmr2t2i2 RGB=1 RGBUSE=3 RGBTRY=100 RGBTEMAX=10
RGBTD=-2.5 RGBRO=5 VRS=1`; `PROFILE=aria_rgb` itself is still the profile of n.1 with the RGB camera).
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

- One run per cell, and one run's score moves by 1-2 points (up to 5, more at night) with the rounding alone
  ([docs/tried.md](docs/tried.md), "How to read the numbers"): the means carry the comparison, single recordings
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
`a / b` are two runs that differ only in rounding (`ROWCHUNKS=0` in the second). "Default" is plain `run.sh`; "RGB"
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
| `SRIF_DATA` | `~/data` | data root: `lamaria/<seq>/` (prepared recording), `lamaria/dl/<seq>/<seq>.vrs`, `tumvi/dataset-<seq>_512_16/` |
| `SRIF_WORK` | `srif/work` | work root: `tracks/lamaria/`, `tracks/tumvi/`, `out/` |
| `SRIF_OUT` | `$SRIF_WORK/out` | run outputs `<seq>_<tag>.{txt,log,sum,rpe,obs,score}` |
| `SRIF_BINDIR` | `srif/target/vrs/release` | the binaries; per run also `BIN=<estimator>`, `EVAL=<srif-eval>`, `TRACKER=<srif-track>` |
| `OMP_NUM_THREADS` | 4 | estimator threads (results do not depend on it) |
| `THREADS` | 4 | tracker threads (`tracks.sh`), regression suite threads and compiler jobs |
| `JOBS` | 4 | compiler jobs of `build.sh` (`vrs/build_vrs.sh`: 2) |
| `MEMMAX` | half of the RAM | memory guard: limit (MB) of all guarded commands together |
| `MEMCAP` | 6000 | virtual memory cap (MB) of one estimator run |
| `PROFILE` | `aria` on LaMAria, none on TUM-VI | device profile (`run.sh ... PROFILE=<name>`): `aria`, `aria_rgb` (+ the RGB camera, about 80 % more time per frame), `aria_v2`, `aria_v1` (earlier Aria profiles), `tumvi` (empty), `none` (run.sh's settings alone), or a `.env` file |
| `SRIF_SEM`, `SRIF_SEMDELAY`, `SRIF_SEMLIVE` | - | label maps of the profile runs: `SEMMASK=<SRIF_SEM>/<seq>.sem` when that file exists, `SEMDELAY=<SRIF_SEMDELAY>`, `SEMLIVE=<SRIF_SEMLIVE>` when no label-map file is given (section "Label maps" below) |
| `VRS_PREFIX` | `~/vio_ref/vrs_src` | the VRS library (build and `vrs/build_vrs.sh`) |
| `LAMARIA_SRC`, `LAMARIA_PY` | `~/vio_ref/lamaria_official/{src,venv/bin/python}` | the official scorer |
| `CARGO_HOME` | `~/.cargo` | the Rust toolchain |

**Memory guard** (`tools/memguard.sh`): every build, tracker and estimator run goes into the systemd user slice
`viojobs.slice` with a hard limit `MEMMAX` for all of them together (no swap), and gets `oom_score_adj` 1000, so a run
gone wrong is killed instead of the machine. Without a systemd user session only the `oom_score_adj` part applies
and a warning is printed; everything else works the same.

**Profiles** (`profiles/*.env`, applied by `run_profile.sh`): `KEY=value` lines added after `run.sh`'s settings.
`aria`: calibration states with their safe start, the parasitic-light row time and the linear cross-blurred alignment
(both where the recording has exposures), the Earth's vertical rate, historical keyrigs, the parameters of the
label-map rule (people, animals and water dropped; the inside of the sky dropped, its edge only for far points; no
action until 20 frames after the filter has started, `SEMSTART`), which act only when a label map is given, the
elevation sky rule off where a label map is given (without one `run.sh`'s elevation rule stays: `RP_NEEDS_SEM`),
the start's safety net (`VIASN=10`: a start whose speed runs away within 10 s is discarded and tried again), and the
tracking-lost rule (`TRKPTS=10`: when fewer than 10 well-tracked points at a finite distance are kept over 3 s, a
start not held is discarded and tried again, later the segment ends and the run restarts; the segments are listed in
`<trajectory>.seg`), and the accelerometer-bias jump rule (`BAJUMP=0.12`: an abrupt change of the accelerometer
bias against its median of the preceding seconds ends the segment shortly before the change and the run restarts, as
after a loss of tracking). `aria_v2` and `aria_v1` are earlier versions of the
Aria profile, kept so that their runs stay reproducible. The RGB camera profile (`PROFILE=aria_rgb`) remains an option
to enable on demand. All switches: [core/README.md](core/README.md); design: [docs/DESIGN.md](docs/DESIGN.md).

**Label maps** (`SEMMASK`; format in [core/README.md](core/README.md)) are written by a separate tool, one file per
recording. `run_profile.sh` takes them from the environment: with `SRIF_SEM=<dir>`, a run on `<seq>` gets
`SEMMASK=<dir>/<seq>.sem` when that file exists and the caller gives no `SEMMASK`; without the file the run goes on
without label maps (the profile's rule is then inactive and the elevation sky rule takes its place, one log line says so). `SRIF_SEMDELAY=<n>` adds
`SEMDELAY=<n>` (label maps applied n frames per map late, as from a labelling network running beside the estimator)
unless the caller gives `SEMDELAY`.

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
reproducible run to run). `SRIF_SEMLIVE=<wrapper>` in the environment makes `run_profile.sh` add
`SEMLIVE=<wrapper>` when the caller gives neither `SEMMASK` nor `SEMLIVE` and `SRIF_SEM` gave no file. A server on
the GPU needs a larger virtual-memory cap than `run.sh`'s default (`MEMCAP=16000`).

**Rig files** (`core/rigs/*.rig`: `aria`, `aria_rgb`, `tumvi`, `sim_c4`) are built into the binary: `RIG=<name>`
needs no source tree; `RIGDIR=<dir>` reads `<dir>/<name>.rig` instead, `RIG=<path>` a file. The default uses none.

## Layout

| path | what |
|---|---|
| `run.sh`, `run_profile.sh` | one run: estimator (with the device profile) and evaluation |
| `get_tumvi.sh`, `get_lamaria.sh` | download (and for LaMAria prepare) a recording |
| `tracks.sh` | the corner tracks of a recording |
| `eval_tumvi.sh`, `eval_lamaria.sh` | the evaluations end to end |
| `batch.sh`, `score.sh` | many runs from a jobs file; the official score |
| `bridge.sh` | the segments of a run that restarted, joined (`srif bridge`, core/README.md) |
| `build.sh`, `regress.sh`, `regress/` | build; the regression suite and its stored references |
| `tools/` | `paths.sh` (settings), `memguard.sh`, `lamaria_score.py` (the scorer's wrapper), `sem_server.py` (the label-map server of `SEMLIVE`) |
| `calib/tumvi_kb.txt` | TUM-VI camera calibration (Kannala-Brandt, both cameras; the dataset's 512 x 512 calibration) |
| `profiles/` | device profiles, latitudes of the LaMAria recordings |
| `core/` | the estimator (`srif`), rig files |
| `track/`, `eval/`, `vrs/`, `models/`, `gpu/` | tracker, evaluation, `.vrs` reader and `prep`, camera and IMU models, CUDA kernels |
| `docs/` | design overview, research log, parked ideas, reports ([docs/README.md](docs/README.md)) |
| `work/`, `target/` | (made by the scripts) tracks and outputs; build outputs |

## Tests

    srif/regress.sh [quick|full]                # ends with REGRESS PASS, FAIL or INCOMPLETE

Unit tests of every crate, the self-test, 300-frame runs against stored references (among them the default itself on
LaMAria R_01_easy and TUM-VI room1), simulations, thread-count independence, the GPU against the CPU where a GPU is
present. It needs the recordings R_01_easy and room1 (`get_lamaria.sh R_01_easy`, `get_tumvi.sh room1`); their
tracks are stored with the references (`regress/tracks/`, the first 300 frames). Without a recording the runs on it
are skipped and it ends with `REGRESS INCOMPLETE`. The stored references are exact on the machine and toolchain they
were recorded with; elsewhere run `ROUNDING=1` (tolerances in the script's head).

## More

- [docs/README.md](docs/README.md): the parked ideas, the research log [docs/tried.md](docs/tried.md), the design
  overview [docs/DESIGN.md](docs/DESIGN.md), the reports.
- [core/README.md](core/README.md): the estimator's default and every switch; [track/README.md](track/README.md): the
  tracker and the tracks file; [vrs/README.md](vrs/README.md): `.vrs` reading and `srif-vrs prep`.
